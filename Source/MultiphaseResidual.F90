!!! *** Copyright Notice ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy). All rights reserved.
!!!
!!! If you have questions about your rights to use or distribute this software, please contact
!!! Berkeley Lab's Innovation & Partnerships Office atIPO@lbl.gov.
!!!
!!! NOTICE. This Software was developed under funding from the U.S. Department of Energy and the U.S. Government
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public,
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
!!! subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved."
!!!
!!! Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
!!!
!!! (1) Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
!!!
!!! (2) Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer
!!! in the documentation and/or other materials provided with the distribution.
!!!
!!! (3) Neither the name of the University of California, Lawrence Berkeley National Laboratory, U.S. Dept. of Energy nor the names of
!!! its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
!!!
!!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING,
!!! BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
!!! SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
!!! DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
!!! OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
!!! LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
!!! THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!!!
!!! You are under no obligation whatsoever to provide any bug fixes, patches, or upgrades to the features, functionality or
!!! performance of the source code ("Enhancements") to anyone; however, if you choose to make your
!!! Enhancements available either publicly, or directly to Lawrence Berkeley National Laboratory, without
!!! imposing a separate written license agreement for such
!!! Enhancements, then you hereby grant the following license: a  non-exclusive, royalty-free perpetual license to install, use,
!!! modify, prepare derivative works, incorporate into other computer software, distribute, and sublicense such enhancements or
!!! derivative works thereof, in binary and source code form.

MODULE MultiphaseResidual

  USE crunchtype, ONLY: DP, I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Conservative component rows for the pressure-saturation-log(C_i)
  ! formulation. No PETSc calls, global arrays, species calculations,
  ! or timestep advancement. The calling assembly supplies the chemistry,
  ! phase equilibrium, and face rates evaluated at the current Newton state.
  !
  ! ALL component vectors use the original CrunchFlow primary-species
  ! stoichiometric basis, NOT elemental concentrations. Signed totals and
  ! fluxes (e.g. proton-component equivalents) are legitimate.
  !
  ! Units and conventions:
  !   T_w, T_g:   mol component / m**3 of respective phase
  !   M_mobile:   mol component / m**3 bulk medium
  !   M_stored:   mol component / m**3 bulk medium (nonmobile reservoirs)
  !   M_total:    M_mobile + M_stored
  !   R_transfer: mol component / m**3 bulk / s, POSITIVE into these reservoirs
  !   F_face:     mol component / s, positive Left -> Right
  !   F_out:      SUM outward face rates, mol component / s
  !   Q_external: integrated external source, mol component / s,
  !               positive injection, negative production
  !   R_cell:     mol component / s, positive net excess/consumption
  !
  ! Fixed spatial grid, backward Euler. Each internal face is calculated
  ! once and scattered with opposite signs. Geometry is already included
  ! in the face rates; never multiply those rates by area or cell volume.
  !
  ! Supply the ACCEPTED old inventory at its old porosity, saturation,
  ! density, and chemistry, not sn or sgasn multiplied by new state factors.
  ! For a fixed cell volume, changing porosity affects the inventory only.
  !
  ! IMPORTANT when connecting to current CrunchFlow:
  !  * Convert aqueous totals to phase-volume SI first. FxTopeGlobal uses
  !    xgram*ro*s except for special H2O; the exact solvent conversion and
  !    H2Oreacted handling require a separate audited chemistry adapter.
  !  * The existing mineral residual sumrct is ADDED to fxx, whereas
  !    R_transfer here is SUBTRACTED from R_cell. A positive mineral
  !    precipitation contribution to legacy fxx becomes negative transfer.
  !    Check units (including time conversion), stoichiometry, and
  !    aqueous-kinetic weighting at the integration boundary.
  !  * Do not simultaneously include a mineral in M_stored and include
  !    its exchange with the modeled reservoirs in R_transfer. Likewise
  !    equilibrium sorption/exchange may be in M_stored, OR represented
  !    by net transfer; count each process exactly once.
  !  * Aqueous/gas phase partitioning is internal and cancels in these
  !    combined component balances; it is NOT a separate source.
  !  * Additional chemical closures (ionic strength, water activity,
  !    surface potential, etc.) are assembled separately.
  !  * PhaseEquilibrium supplies the gas appearance/disappearance row.
  !    A remaining independent pressure/solvent/volume closure must be
  !    established by inspecting the H2O primary variable and the exact
  !    aqueous concentration convention. Do not simply append a duplicate
  !    water balance or a linear combination of all component balances.

  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseResidualOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseResidualInvalidSize = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseResidualInvalidState = 2

  PUBLIC :: EvaluateComponentInventory
  PUBLIC :: EvaluateComponentInventoryDifferential
  PUBLIC :: CombineComponentFaceRates
  PUBLIC :: ScatterInternalFaceRates
  PUBLIC :: EvaluateCellResidual
  PUBLIC :: EvaluateCellResidualDifferential

CONTAINS

  PURE LOGICAL FUNCTION ValidPoreState(Phi,Sg) RESULT(Valid)
    REAL(DP), INTENT(IN) :: Phi,Sg
    Valid = .FALSE.
    IF (.NOT. ALL(IEEE_IS_FINITE([Phi,Sg]))) RETURN
    IF (Phi < 0.0_DP .OR. Phi > 1.0_DP) RETURN
    IF (Sg < 0.0_DP .OR. Sg > 1.0_DP) RETURN
    Valid = .TRUE.
  END FUNCTION ValidPoreState

  PURE SUBROUTINE EvaluateComponentInventory(Phi,Sg,Tw,Tg,Stored,Mobile,Total,ierr)
    ! Same mobile-inventory expression as BulkMobileComponent in
    ! MultiphaseState. This standalone vector kernel has no dependency
    ! on the legacy global modules. Stored is on a bulk-volume basis.
    ! At Sg=0, Tg is a FINITE VIRTUAL gas total (from PhaseEquilibrium);
    ! its contribution to inventory is exactly zero.
    REAL(DP), INTENT(IN) :: Phi,Sg,Tw(:),Tg(:),Stored(:)
    REAL(DP), INTENT(OUT) :: Mobile(:),Total(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    Mobile = 0.0_DP
    Total = 0.0_DP
    n = SIZE(Tw)
    ierr = MultiphaseResidualInvalidSize
    IF (n == 0 .OR. SIZE(Tg) /= n .OR. SIZE(Stored) /= n .OR. &
        SIZE(Mobile) /= n .OR. SIZE(Total) /= n) RETURN
    ierr = MultiphaseResidualInvalidState
    IF (.NOT. ValidPoreState(Phi,Sg)) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(Tw))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(Tg))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(Stored))) RETURN

    Mobile = Phi*((1.0_DP-Sg)*Tw + Sg*Tg)
    Total = Mobile+Stored
    ierr = MultiphaseResidualOK
  END SUBROUTINE EvaluateComponentInventory

  PURE SUBROUTINE EvaluateComponentInventoryDifferential(Phi,Sg,Tw,Tg, &
      dPhi,dSg,dTw,dTg,dStored,dMobile,dTotal,ierr)

    ! Directional derivative. The upstream chemistry uses existing
    ! derivatives w.r.t. ln(C_i), and pressure/temperature/phase
    ! properties supply the additional chain-rule terms in dTw,dTg.
    !
    ! dTw and dTg must include derivatives of the conversion to mol/m**3
    ! phase, including density and relevant solvent mass factors.
    !
    ! Retain the explicit Phi*(Tg-Tw)*dSg contribution at Sg=0.
    ! The one-sided feasible derivative uses the virtual Tg, even though
    ! the gas inventory itself is then zero.

    REAL(DP), INTENT(IN) :: Phi,Sg,Tw(:),Tg(:),dPhi,dSg,dTw(:),dTg(:),dStored(:)
    REAL(DP), INTENT(OUT) :: dMobile(:),dTotal(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n
    REAL(DP) :: Sw

    dMobile = 0.0_DP
    dTotal = 0.0_DP
    n = SIZE(Tw)
    ierr = MultiphaseResidualInvalidSize
    IF (n == 0 .OR. SIZE(Tg) /= n .OR. SIZE(dTw) /= n .OR. &
        SIZE(dTg) /= n .OR. SIZE(dStored) /= n .OR. &
        SIZE(dMobile) /= n .OR. SIZE(dTotal) /= n) RETURN
    ierr = MultiphaseResidualInvalidState
    IF (.NOT. ValidPoreState(Phi,Sg)) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE([dPhi,dSg]))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(Tw)) .OR. .NOT. ALL(IEEE_IS_FINITE(Tg))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(dTw)) .OR. .NOT. ALL(IEEE_IS_FINITE(dTg))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(dStored))) RETURN

    Sw = 1.0_DP-Sg
    dMobile = dPhi*(Sw*Tw+Sg*Tg) + Phi*((Tg-Tw)*dSg+Sw*dTw+Sg*dTg)
    dTotal = dMobile+dStored
    ierr = MultiphaseResidualOK
  END SUBROUTINE EvaluateComponentInventoryDifferential

  PURE SUBROUTINE CombineComponentFaceRates(LiquidAdv,GasAdv,LiquidDiff,GasDiff,FaceRate,ierr)
    ! Each vector is already integrated [mol/s] and mapped to the same
    ! chemical component basis, including GasDiff (not gas species y).
    ! LiquidDiff may include mechanical dispersion. Zero for inactive
    ! terms. The same linear routine combines directional derivatives.
    REAL(DP), INTENT(IN) :: LiquidAdv(:),GasAdv(:),LiquidDiff(:),GasDiff(:)
    REAL(DP), INTENT(OUT) :: FaceRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    FaceRate = 0.0_DP
    n = SIZE(FaceRate)
    ierr = MultiphaseResidualInvalidSize
    IF (n == 0 .OR. SIZE(LiquidAdv) /= n .OR. SIZE(GasAdv) /= n .OR. &
        SIZE(LiquidDiff) /= n .OR. SIZE(GasDiff) /= n) RETURN
    ierr = MultiphaseResidualInvalidState
    IF (.NOT. ALL(IEEE_IS_FINITE(LiquidAdv)) .OR. .NOT. ALL(IEEE_IS_FINITE(GasAdv))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(LiquidDiff)) .OR. .NOT. ALL(IEEE_IS_FINITE(GasDiff))) RETURN

    FaceRate = LiquidAdv+GasAdv+LiquidDiff+GasDiff
    ierr = MultiphaseResidualOK
  END SUBROUTINE CombineComponentFaceRates

  PURE SUBROUTINE ScatterInternalFaceRates(FaceRate,LeftOut,RightOut,ierr)
    ! The caller zeroes both cell sums before starting a face sweep.
    ! On a boundary, add the single signed OUTWARD rate directly to
    ! the interior cell's sum. Prescribed sources should be included
    ! either there or in ExternalSource, but not both.
    REAL(DP), INTENT(IN) :: FaceRate(:)
    REAL(DP), INTENT(INOUT) :: LeftOut(:),RightOut(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    n = SIZE(FaceRate)
    ierr = MultiphaseResidualInvalidSize
    IF (n == 0 .OR. SIZE(LeftOut) /= n .OR. SIZE(RightOut) /= n) RETURN
    ierr = MultiphaseResidualInvalidState
    IF (.NOT. ALL(IEEE_IS_FINITE(FaceRate))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(LeftOut)) .OR. .NOT. ALL(IEEE_IS_FINITE(RightOut))) RETURN

    LeftOut = LeftOut+FaceRate
    RightOut = RightOut-FaceRate
    ierr = MultiphaseResidualOK
  END SUBROUTINE ScatterInternalFaceRates

  PURE SUBROUTINE EvaluateCellResidual(CellVolume,TimeStep,TotalNew,TotalOld, &
      OutwardRate,TransferRate,ExternalSource,Residual,ierr)

    REAL(DP), INTENT(IN) :: CellVolume,TimeStep
    REAL(DP), INTENT(IN) :: TotalNew(:),TotalOld(:),OutwardRate(:),TransferRate(:),ExternalSource(:)
    REAL(DP), INTENT(OUT) :: Residual(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    Residual = 0.0_DP
    n = SIZE(Residual)
    ierr = MultiphaseResidualInvalidSize
    IF (n == 0 .OR. SIZE(TotalNew) /= n .OR. SIZE(TotalOld) /= n .OR. &
        SIZE(OutwardRate) /= n .OR. SIZE(TransferRate) /= n .OR. SIZE(ExternalSource) /= n) RETURN
    ierr = MultiphaseResidualInvalidState
    IF (.NOT. ALL(IEEE_IS_FINITE([CellVolume,TimeStep]))) RETURN
    IF (CellVolume <= 0.0_DP .OR. TimeStep <= 0.0_DP) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(TotalNew)) .OR. .NOT. ALL(IEEE_IS_FINITE(TotalOld))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(OutwardRate)) .OR. .NOT. ALL(IEEE_IS_FINITE(TransferRate))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(ExternalSource))) RETURN

    Residual = CellVolume*((TotalNew-TotalOld)/TimeStep-TransferRate) + &
               OutwardRate-ExternalSource
    ierr = MultiphaseResidualOK
  END SUBROUTINE EvaluateCellResidual

  PURE SUBROUTINE EvaluateCellResidualDifferential(CellVolume,TimeStep,dTotalNew, &
      dOutwardRate,dTransferRate,dExternalSource,dResidual,ierr)
    ! Differential of the conservative row with FIXED accepted old
    ! inventory, bulk cell volume, and timestep. Source derivatives
    ! include e.g. composition-dependent extraction.
    REAL(DP), INTENT(IN) :: CellVolume,TimeStep
    REAL(DP), INTENT(IN) :: dTotalNew(:),dOutwardRate(:),dTransferRate(:),dExternalSource(:)
    REAL(DP), INTENT(OUT) :: dResidual(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    dResidual = 0.0_DP
    n = SIZE(dResidual)
    ierr = MultiphaseResidualInvalidSize
    IF (n == 0 .OR. SIZE(dTotalNew) /= n .OR. SIZE(dOutwardRate) /= n .OR. &
        SIZE(dTransferRate) /= n .OR. SIZE(dExternalSource) /= n) RETURN
    ierr = MultiphaseResidualInvalidState
    IF (.NOT. ALL(IEEE_IS_FINITE([CellVolume,TimeStep]))) RETURN
    IF (CellVolume <= 0.0_DP .OR. TimeStep <= 0.0_DP) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(dTotalNew)) .OR. .NOT. ALL(IEEE_IS_FINITE(dOutwardRate))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(dTransferRate)) .OR. .NOT. ALL(IEEE_IS_FINITE(dExternalSource))) RETURN

    dResidual = CellVolume*(dTotalNew/TimeStep-dTransferRate) + &
                dOutwardRate-dExternalSource
    ierr = MultiphaseResidualOK
  END SUBROUTINE EvaluateCellResidualDifferential

END MODULE MultiphaseResidual
