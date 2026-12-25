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

MODULE EnergyBalance
  USE crunchtype, ONLY: DP,I4B
  USE ThermalProperties, ONLY: PhaseThermalProperties,PhaseThermalDifferential, &
       RockThermalProperties,RockThermalDifferential
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,PhaseDarcyFlux,PhaseDarcyFluxDifferential, &
       EvaluatePhaseComponentAdvection,EvaluatePhaseComponentAdvectionDifferential,MultiphaseFluxOK
  USE MultiphaseDiffusion, ONLY: DiffusionFaceConductance,ComputeDiffusionConductance, &
       EvaluateDiffusiveRates,EvaluateDiffusiveRatesDifferential,MultiphaseDiffusionOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Conservative, fixed-grid energy kernels for local thermal equilibrium.
  ! One T [K] per cell, same for rock, liquid, gas.
  !
  ! Storage E [J/m**3 bulk]:
  !   E = (1-phi)*U_s + phi*((1-Sg)*U_w + Sg*U_g)
  !       with U_alpha = rho_alpha*u_alpha, u=h-p/rho.
  !   U_s per SOLID volume; U_w/U_g per PHASE volume.
  ! Face power F [W], positive from Left to Right:
  !   F = Qw*H_w,up + Qg*H_g,up + C_th*(T_L-T_R) + F_diff_h
  !       H_alpha=rho_alpha*h_alpha; Q_alpha Darcy volume RATE [m**3/s].
  !   C_th = A/(d_L/lambda_L+d_R/lambda_R), W/K.
  !   Use exactly the same phase upwind donors as the component fluxes.
  !   No additional porosity, saturation, area or density multiplier.
  !   Hydraulic closure DOES NOT imply thermal insulation.
  !
  ! Integrated backward-Euler residual [W]:
  !   R_E = V*(E_new-E_old)/dt + sum(outward face power)
  !           - V*Q_reaction - Q_external.
  !   Sources positive into cell; Q_reaction W/m**3 bulk, Q_external W.
  !   Q_reaction means only heat not already included in stored energy
  !   (e.g. when using sensible rather than full formation energies).
  !   Never add latent heat already represented by phase enthalpy offsets.
  !   Q_external includes enthalpy carried by mass sources/sinks.
  !   Either a boundary face or an integrated source, NOT both.
  !
  ! Diffusive enthalpy is an EXPLICIT input: sum molecular species
  ! fluxes times appropriate face partial molar enthalpies. A chemical
  ! component vector by itself does not determine this quantity. The
  ! upstream diffusion closure must use consistent reference-frame and
  ! solvent/counter-flux conventions. Set zero only when intentionally
  ! neglecting this energy transfer. Thermal dispersion, if used, may
  ! contribute to the normal bulk conductivity supplied by the caller.
  !
  ! Neglect kinetic and gravitational potential ENERGY and solid stress
  ! work; gravity in Darcy flow remains in the supplied fluxes. This is
  ! the thermal-energy approximation on a rigid bulk grid, not a full
  ! thermo-mechanical energy equation. No global state arrays modified.
  !
  ! Newton rows use actual physical units and J(equation,variable).
  ! For future thermal layout, append T after the existing isothermal
  ! block (preserving H2O/pressure, chemistry and Sg indices). These
  ! routines assemble the energy ROW for arbitrary Newton directions,
  ! including T. Existing validated component/phase Jacobian blocks
  ! will also need their temperature COLUMN before fully coupled use.
  ! No changes to PETSc, legacy state, or isothermal layout here.

  INTEGER(I4B), PARAMETER, PUBLIC :: EnergyBalanceOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: EnergyBalanceInvalidSize=1
  INTEGER(I4B), PARAMETER, PUBLIC :: EnergyBalanceInvalidState=2
  INTEGER(I4B), PARAMETER, PUBLIC :: EnergyBalanceKernelFailure=3

  TYPE, PUBLIC :: EnergyCellState
    REAL(DP) :: Porosity=0.0_DP,GasSaturation=0.0_DP,TemperatureK=0.0_DP
    TYPE(RockThermalProperties) :: Solid
    TYPE(PhaseThermalProperties) :: Liquid,Gas
    REAL(DP) :: NormalBulkConductivity=0.0_DP ! W/(m K), face-normal value
  END TYPE

  TYPE, PUBLIC :: EnergyCellDirection
    REAL(DP) :: dPorosity=0.0_DP,dGasSaturation=0.0_DP,dTemperatureK=0.0_DP
    TYPE(RockThermalDifferential) :: Solid
    TYPE(PhaseThermalDifferential) :: Liquid,Gas
    REAL(DP) :: dNormalBulkConductivity=0.0_DP
    REAL(DP) :: dReactionHeatDensity=0.0_DP ! W/m**3 bulk per direction
    REAL(DP) :: dExternalPower=0.0_DP      ! W per direction
  END TYPE

  TYPE, PUBLIC :: EnergyFaceRate
    REAL(DP) :: LiquidAdvection=0.0_DP,GasAdvection=0.0_DP
    REAL(DP) :: Conduction=0.0_DP,SpeciesDiffusion=0.0_DP
    REAL(DP) :: Total=0.0_DP
  END TYPE

  TYPE, PUBLIC :: EnergyFaceCache
    ! Retain actual base Darcy donors and harmonic thermal conductance.
    TYPE(PhaseDarcyFlux) :: LiquidFlux,GasFlux
    TYPE(DiffusionFaceConductance) :: ThermalConductance
    LOGICAL :: Ready=.FALSE.
  END TYPE

  TYPE, PUBLIC :: EnergyFaceDirection
    ! Differential of actual base face Darcy rates in one Newton column.
    TYPE(PhaseDarcyFluxDifferential) :: LiquidFlux,GasFlux
    REAL(DP) :: dSpeciesEnthalpyRate=0.0_DP  ! W per direction
  END TYPE

  PUBLIC :: EvaluateEnergyInventory,EvaluateEnergyInventoryDifferential
  PUBLIC :: PrepareEnergyFace,EvaluateEnergyFaceDifferential,ScatterEnergyFaceRate
  PUBLIC :: EvaluateEnergyCellResidual,EvaluateEnergyCellResidualDifferential
  PUBLIC :: BuildEnergyLocalJacobianRow,AddEnergyFaceJacobianRows
  PUBLIC :: EvaluateSpeciesEnthalpyRate,EvaluateSpeciesEnthalpyRateDifferential
  PUBLIC :: EvaluateMassSourceEnergy,EvaluateMassSourceEnergyDifferential
  PUBLIC :: EvaluateReactionHeating,EvaluateReactionHeatingDifferential

CONTAINS

  PURE LOGICAL FUNCTION ValidEnergyCell(Cell) RESULT(ok)
    TYPE(EnergyCellState), INTENT(IN) :: Cell
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE([Cell%Porosity,Cell%GasSaturation,Cell%TemperatureK, &
         Cell%Solid%InternalEnergyDensity,Cell%Liquid%InternalEnergyDensity, &
         Cell%Gas%InternalEnergyDensity,Cell%Liquid%EnthalpyDensity,Cell%Gas%EnthalpyDensity, &
         Cell%NormalBulkConductivity]))) RETURN
    IF (Cell%Porosity<0.0_DP .OR. Cell%Porosity>1.0_DP) RETURN
    IF (Cell%GasSaturation<0.0_DP .OR. Cell%GasSaturation>1.0_DP) RETURN
    IF (Cell%TemperatureK<=0.0_DP .OR. Cell%NormalBulkConductivity<0.0_DP) RETURN
    ! Signed energies are legitimate because energy references are arbitrary.
    ok=.TRUE.
  END FUNCTION

  PURE SUBROUTINE EvaluateEnergyInventory(Cell,EnergyDensity,ierr)
    TYPE(EnergyCellState), INTENT(IN) :: Cell
    REAL(DP), INTENT(OUT) :: EnergyDensity
    INTEGER(I4B), INTENT(OUT) :: ierr
    EnergyDensity=0.0_DP
    ierr=EnergyBalanceInvalidState
    IF (.NOT.ValidEnergyCell(Cell)) RETURN
    EnergyDensity=(1.0_DP-Cell%Porosity)*Cell%Solid%InternalEnergyDensity + &
        Cell%Porosity*((1.0_DP-Cell%GasSaturation)*Cell%Liquid%InternalEnergyDensity + &
                        Cell%GasSaturation*Cell%Gas%InternalEnergyDensity)
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateEnergyInventoryDifferential(Cell,D,dEnergyDensity,ierr)
    TYPE(EnergyCellState), INTENT(IN) :: Cell
    TYPE(EnergyCellDirection), INTENT(IN) :: D
    REAL(DP), INTENT(OUT) :: dEnergyDensity
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: Sw,Us,Uw,Ug
    dEnergyDensity=0.0_DP
    ierr=EnergyBalanceInvalidState
    IF (.NOT.ValidEnergyCell(Cell)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([D%dPorosity,D%dGasSaturation,D%Solid%dInternalEnergyDensity, &
        D%Liquid%dInternalEnergyDensity,D%Gas%dInternalEnergyDensity]))) RETURN
    Sw=1.0_DP-Cell%GasSaturation
    Us=Cell%Solid%InternalEnergyDensity
    Uw=Cell%Liquid%InternalEnergyDensity
    Ug=Cell%Gas%InternalEnergyDensity
    dEnergyDensity=(1.0_DP-Cell%Porosity)*D%Solid%dInternalEnergyDensity + &
        D%dPorosity*(Sw*Uw+Cell%GasSaturation*Ug-Us) + &
        Cell%Porosity*((Ug-Uw)*D%dGasSaturation+Sw*D%Liquid%dInternalEnergyDensity + &
                        Cell%GasSaturation*D%Gas%dInternalEnergyDensity)
    ! Retain (Ug-Uw)*dSg even at Sg=0; use the same virtual gas state
    ! as the mass residual for a feasible, one-sided appearance derivative.
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE PrepareEnergyFace(Geometry,Left,Right,LiquidFlux,GasFlux,SpeciesEnthalpyRate,Cache,Rate,ierr)
    ! Success requires phase rates and states from the SAME current face.
    ! Reuse validated scalar transport algebra using one-element vectors:
    ! EvaluatePhaseComponentAdvection applies Q*C_up regardless of units;
    ! here its concentration argument is volumetric ENTHALPY, J/m**3.
    ! DiffusionFaceConductance supplies exactly the same harmonic
    ! resistance formula needed for Fourier heat conduction.
    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    TYPE(EnergyCellState), INTENT(IN) :: Left,Right
    TYPE(PhaseDarcyFlux), INTENT(IN) :: LiquidFlux,GasFlux
    REAL(DP), INTENT(IN) :: SpeciesEnthalpyRate
    TYPE(EnergyFaceCache), INTENT(OUT) :: Cache
    TYPE(EnergyFaceRate), INTENT(OUT) :: Rate
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: w(1),g(1),q(1)
    INTEGER(I4B) :: code
    Cache=EnergyFaceCache()
    Rate=EnergyFaceRate()
    ierr=EnergyBalanceInvalidState
    IF (.NOT.ValidEnergyCell(Left) .OR. .NOT.ValidEnergyCell(Right)) RETURN
    IF (.NOT.IEEE_IS_FINITE(SpeciesEnthalpyRate)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([Geometry%Area,LiquidFlux%VolumeRate,GasFlux%VolumeRate]))) RETURN
    IF (Geometry%Area==0.0_DP) THEN
      IF (LiquidFlux%VolumeRate/=0.0_DP .OR. GasFlux%VolumeRate/=0.0_DP .OR. SpeciesEnthalpyRate/=0.0_DP) RETURN
    END IF
    ierr=EnergyBalanceKernelFailure
    CALL EvaluatePhaseComponentAdvection(LiquidFlux,[Left%Liquid%EnthalpyDensity], &
         [Right%Liquid%EnthalpyDensity],w,code)
    IF (code/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseComponentAdvection(GasFlux,[Left%Gas%EnthalpyDensity], &
         [Right%Gas%EnthalpyDensity],g,code)
    IF (code/=MultiphaseFluxOK) RETURN
    CALL ComputeDiffusionConductance(Geometry,Left%NormalBulkConductivity, &
         Right%NormalBulkConductivity,Cache%ThermalConductance,code)
    IF (code/=MultiphaseDiffusionOK) RETURN
    CALL EvaluateDiffusiveRates(Cache%ThermalConductance,[Left%TemperatureK],[Right%TemperatureK],q,code)
    IF (code/=MultiphaseDiffusionOK) RETURN
    Rate%LiquidAdvection=w(1)
    Rate%GasAdvection=g(1)
    Rate%Conduction=q(1)
    Rate%SpeciesDiffusion=SpeciesEnthalpyRate
    Rate%Total=w(1)+g(1)+q(1)+SpeciesEnthalpyRate
    Cache%LiquidFlux=LiquidFlux
    Cache%GasFlux=GasFlux
    Cache%Ready=.TRUE.
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateEnergyFaceDifferential(Left,Right,dLeft,dRight,Cache,FaceDirection,dRate,ierr)
    TYPE(EnergyCellState), INTENT(IN) :: Left,Right
    TYPE(EnergyCellDirection), INTENT(IN) :: dLeft,dRight
    TYPE(EnergyFaceCache), INTENT(IN) :: Cache
    TYPE(EnergyFaceDirection), INTENT(IN) :: FaceDirection
    TYPE(EnergyFaceRate), INTENT(OUT) :: dRate
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: dw(1),dg(1),dq(1)
    INTEGER(I4B) :: code
    dRate=EnergyFaceRate()
    ierr=EnergyBalanceInvalidState
    IF (.NOT.Cache%Ready) RETURN
    IF (.NOT.ValidEnergyCell(Left) .OR. .NOT.ValidEnergyCell(Right)) RETURN
    IF (.NOT.IEEE_IS_FINITE(FaceDirection%dSpeciesEnthalpyRate)) RETURN
    ierr=EnergyBalanceKernelFailure
    CALL EvaluatePhaseComponentAdvectionDifferential(Cache%LiquidFlux,FaceDirection%LiquidFlux, &
         [Left%Liquid%EnthalpyDensity],[Right%Liquid%EnthalpyDensity], &
         [dLeft%Liquid%dEnthalpyDensity],[dRight%Liquid%dEnthalpyDensity],dw,code)
    IF (code/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseComponentAdvectionDifferential(Cache%GasFlux,FaceDirection%GasFlux, &
         [Left%Gas%EnthalpyDensity],[Right%Gas%EnthalpyDensity], &
         [dLeft%Gas%dEnthalpyDensity],[dRight%Gas%dEnthalpyDensity],dg,code)
    IF (code/=MultiphaseFluxOK) RETURN
    CALL EvaluateDiffusiveRatesDifferential(Cache%ThermalConductance,[Left%TemperatureK],[Right%TemperatureK], &
         dLeft%dNormalBulkConductivity,dRight%dNormalBulkConductivity, &
         [dLeft%dTemperatureK],[dRight%dTemperatureK],dq,code)
    IF (code/=MultiphaseDiffusionOK) RETURN
    dRate%LiquidAdvection=dw(1)
    dRate%GasAdvection=dg(1)
    dRate%Conduction=dq(1)
    dRate%SpeciesDiffusion=FaceDirection%dSpeciesEnthalpyRate
    dRate%Total=dw(1)+dg(1)+dq(1)+dRate%SpeciesDiffusion
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE ScatterEnergyFaceRate(FaceRate,LeftOut,RightOut,ierr)
    REAL(DP), INTENT(IN) :: FaceRate
    REAL(DP), INTENT(INOUT) :: LeftOut,RightOut
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=EnergyBalanceInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([FaceRate,LeftOut,RightOut]))) RETURN
    LeftOut=LeftOut+FaceRate
    RightOut=RightOut-FaceRate
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateEnergyCellResidual(CellVolume,TimeStep,EnergyNew,EnergyOld, &
         OutwardPower,ReactionHeatDensity,ExternalPower,Residual,ierr)
    REAL(DP), INTENT(IN) :: CellVolume,TimeStep,EnergyNew,EnergyOld
    REAL(DP), INTENT(IN) :: OutwardPower,ReactionHeatDensity,ExternalPower
    REAL(DP), INTENT(OUT) :: Residual
    INTEGER(I4B), INTENT(OUT) :: ierr
    Residual=0.0_DP
    ierr=EnergyBalanceInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([CellVolume,TimeStep,EnergyNew,EnergyOld, &
         OutwardPower,ReactionHeatDensity,ExternalPower]))) RETURN
    IF (CellVolume<=0.0_DP .OR. TimeStep<=0.0_DP) RETURN
    Residual=CellVolume*((EnergyNew-EnergyOld)/TimeStep-ReactionHeatDensity)+OutwardPower-ExternalPower
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateEnergyCellResidualDifferential(CellVolume,TimeStep,dEnergyNew, &
         dOutwardPower,dReactionHeatDensity,dExternalPower,dResidual,ierr)
    REAL(DP), INTENT(IN) :: CellVolume,TimeStep,dEnergyNew
    REAL(DP), INTENT(IN) :: dOutwardPower,dReactionHeatDensity,dExternalPower
    REAL(DP), INTENT(OUT) :: dResidual
    INTEGER(I4B), INTENT(OUT) :: ierr
    ! Accepted old-time energy, grid cell volume and timestep fixed.
    CALL EvaluateEnergyCellResidual(CellVolume,TimeStep,dEnergyNew,0.0_DP, &
         dOutwardPower,dReactionHeatDensity,dExternalPower,dResidual,ierr)
  END SUBROUTINE

  PURE SUBROUTINE BuildEnergyLocalJacobianRow(Cell,Directions,CellVolume,TimeStep,Row,ierr)
    TYPE(EnergyCellState), INTENT(IN) :: Cell
    TYPE(EnergyCellDirection), INTENT(IN) :: Directions(:)
    REAL(DP), INTENT(IN) :: CellVolume,TimeStep
    REAL(DP), INTENT(OUT) :: Row(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: k
    REAL(DP) :: dEnergy
    Row=0.0_DP
    ierr=EnergyBalanceInvalidSize
    IF (SIZE(Row)==0 .OR. SIZE(Row)/=SIZE(Directions)) RETURN
    DO k=1,SIZE(Row)
      CALL EvaluateEnergyInventoryDifferential(Cell,Directions(k),dEnergy,ierr)
      IF (ierr/=EnergyBalanceOK) RETURN
      CALL EvaluateEnergyCellResidualDifferential(CellVolume,TimeStep,dEnergy,0.0_DP, &
           Directions(k)%dReactionHeatDensity,Directions(k)%dExternalPower,Row(k),ierr)
      IF (ierr/=EnergyBalanceOK) RETURN
    END DO
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE AddEnergyFaceJacobianRows(Left,Right,LeftDirections,RightDirections,Cache, &
         LeftFaceDirections,RightFaceDirections,LL,LR,RL,RR,ierr)
    ! Four energy ROW blocks. LL and LR have rows in the Left equation;
    ! RL and RR have rows in the Right equation. Each is a vector of
    ! derivatives with respect to the full Newton block, including T.
    ! LeftFaceDirections(k) is the full face-flux derivative when just
    ! Left variable k changes; similarly for RightFaceDirections.
    ! Gives exact antisymmetry of internal face terms. No partial
    ! insertion on failure; four arrays should be distinct.
    TYPE(EnergyCellState), INTENT(IN) :: Left,Right
    TYPE(EnergyCellDirection), INTENT(IN) :: LeftDirections(:),RightDirections(:)
    TYPE(EnergyFaceCache), INTENT(IN) :: Cache
    TYPE(EnergyFaceDirection), INTENT(IN) :: LeftFaceDirections(:),RightFaceDirections(:)
    REAL(DP), INTENT(INOUT) :: LL(:),LR(:),RL(:),RR(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(EnergyCellDirection) :: zero
    TYPE(EnergyFaceRate) :: dRate
    REAL(DP) :: dFL(SIZE(LL)),dFR(SIZE(RR))
    INTEGER :: k
    ierr=EnergyBalanceInvalidSize
    IF (MIN(SIZE(LL),SIZE(RR))<1) RETURN
    IF (SIZE(LL)/=SIZE(RL) .OR. SIZE(LR)/=SIZE(RR)) RETURN
    IF (SIZE(LL)/=SIZE(LeftDirections) .OR. SIZE(LL)/=SIZE(LeftFaceDirections)) RETURN
    IF (SIZE(RR)/=SIZE(RightDirections) .OR. SIZE(RR)/=SIZE(RightFaceDirections)) RETURN
    zero=EnergyCellDirection()
    DO k=1,SIZE(LL)
      CALL EvaluateEnergyFaceDifferential(Left,Right,LeftDirections(k),zero,Cache,LeftFaceDirections(k),dRate,ierr)
      IF (ierr/=EnergyBalanceOK) RETURN
      dFL(k)=dRate%Total
    END DO
    DO k=1,SIZE(RR)
      CALL EvaluateEnergyFaceDifferential(Left,Right,zero,RightDirections(k),Cache,RightFaceDirections(k),dRate,ierr)
      IF (ierr/=EnergyBalanceOK) RETURN
      dFR(k)=dRate%Total
    END DO
    LL=LL+dFL
    RL=RL-dFL
    LR=LR+dFR
    RR=RR-dFR
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateSpeciesEnthalpyRate(SpeciesMolarRate,PartialEnthalpy,Power,ierr)
    ! mol/s molecular species times J/mol same species, face-oriented.
    ! For ideal gas h_j(T_face); for nonideal aqueous/gas partial molar h.
    ! Reference states and any compensating solvent molecular flux must
    ! be consistent with the separate component transport calculation.
    REAL(DP), INTENT(IN) :: SpeciesMolarRate(:),PartialEnthalpy(:)
    REAL(DP), INTENT(OUT) :: Power
    INTEGER(I4B), INTENT(OUT) :: ierr
    Power=0.0_DP
    ierr=EnergyBalanceInvalidSize
    IF (SIZE(SpeciesMolarRate)/=SIZE(PartialEnthalpy)) RETURN
    ierr=EnergyBalanceInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(SpeciesMolarRate)) .OR. .NOT.ALL(IEEE_IS_FINITE(PartialEnthalpy))) RETURN
    Power=DOT_PRODUCT(SpeciesMolarRate,PartialEnthalpy)
    ierr=EnergyBalanceOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateSpeciesEnthalpyRateDifferential(SpeciesMolarRate,PartialEnthalpy, &
         dSpeciesMolarRate,dPartialEnthalpy,dPower,ierr)
    REAL(DP), INTENT(IN) :: SpeciesMolarRate(:),PartialEnthalpy(:),dSpeciesMolarRate(:),dPartialEnthalpy(:)
    REAL(DP), INTENT(OUT) :: dPower
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: term1,term2
    dPower=0.0_DP
    IF (SIZE(dSpeciesMolarRate)/=SIZE(SpeciesMolarRate) .OR. SIZE(dPartialEnthalpy)/=SIZE(PartialEnthalpy)) THEN
      ierr=EnergyBalanceInvalidSize
      RETURN
    END IF
    CALL EvaluateSpeciesEnthalpyRate(dSpeciesMolarRate,PartialEnthalpy,term1,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    CALL EvaluateSpeciesEnthalpyRate(SpeciesMolarRate,dPartialEnthalpy,term2,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    dPower=term1+term2
  END SUBROUTINE

  PURE SUBROUTINE EvaluateMassSourceEnergy(MassRate,SpecificEnthalpy,OtherHeatPower,Power,ierr)
    ! Signed phase mass rates [kg/s] into a cell; h [J/kg] of injected
    ! phase for inflow and LOCAL extracting phase for outflow.
    ! OtherHeatPower can be prescribed heating/cooling [W].
    REAL(DP), INTENT(IN) :: MassRate(:),SpecificEnthalpy(:),OtherHeatPower
    REAL(DP), INTENT(OUT) :: Power
    INTEGER(I4B), INTENT(OUT) :: ierr
    Power=0.0_DP
    ierr=EnergyBalanceInvalidState
    IF (.NOT.IEEE_IS_FINITE(OtherHeatPower)) RETURN
    ! Identical dot-product algebra, but kg/s and J/kg instead of mol.
    CALL EvaluateSpeciesEnthalpyRate(MassRate,SpecificEnthalpy,Power,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    Power=Power+OtherHeatPower
  END SUBROUTINE

  PURE SUBROUTINE EvaluateMassSourceEnergyDifferential(MassRate,SpecificEnthalpy,dMassRate,dSpecificEnthalpy, &
         dOtherHeatPower,dPower,ierr)
    REAL(DP), INTENT(IN) :: MassRate(:),SpecificEnthalpy(:),dMassRate(:),dSpecificEnthalpy(:),dOtherHeatPower
    REAL(DP), INTENT(OUT) :: dPower
    INTEGER(I4B), INTENT(OUT) :: ierr
    dPower=0.0_DP
    ierr=EnergyBalanceInvalidState
    IF (.NOT.IEEE_IS_FINITE(dOtherHeatPower)) RETURN
    CALL EvaluateSpeciesEnthalpyRateDifferential(MassRate,SpecificEnthalpy,dMassRate,dSpecificEnthalpy,dPower,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    dPower=dPower+dOtherHeatPower
  END SUBROUTINE

  PURE SUBROUTINE EvaluateReactionHeating(ExtentRate,ReactionEnthalpy,HeatDensity,ierr)
    ! Forward reaction extent rate [mol reaction/(m**3 bulk s)];
    ! Delta_r H [J/mol reaction], negative for an exothermic reaction.
    ! Q=-SUM(rate*Delta_r H) gives positive heating for forward exothermic.
    ! Use ONLY missing reaction heat relative to the stored-energy model.
    ! Legacy rmin signs and units must be converted by the caller.
    REAL(DP), INTENT(IN) :: ExtentRate(:),ReactionEnthalpy(:)
    REAL(DP), INTENT(OUT) :: HeatDensity
    INTEGER(I4B), INTENT(OUT) :: ierr
    CALL EvaluateSpeciesEnthalpyRate(ExtentRate,ReactionEnthalpy,HeatDensity,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    HeatDensity=-HeatDensity
  END SUBROUTINE

  PURE SUBROUTINE EvaluateReactionHeatingDifferential(ExtentRate,ReactionEnthalpy,dExtentRate,dReactionEnthalpy, &
         dHeatDensity,ierr)
    REAL(DP), INTENT(IN) :: ExtentRate(:),ReactionEnthalpy(:),dExtentRate(:),dReactionEnthalpy(:)
    REAL(DP), INTENT(OUT) :: dHeatDensity
    INTEGER(I4B), INTENT(OUT) :: ierr
    CALL EvaluateSpeciesEnthalpyRateDifferential(ExtentRate,ReactionEnthalpy,dExtentRate,dReactionEnthalpy,dHeatDensity,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    dHeatDensity=-dHeatDensity
  END SUBROUTINE
END MODULE EnergyBalance
