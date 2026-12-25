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

MODULE PhaseEquilibrium

  USE crunchtype, ONLY: DP, I4B
  USE GasMixtureEOS, ONLY: GasEOSIdeal, GasEOSOK, GasMixtureProperties, &
      GasMixtureDifferential, EvaluateGasMixtureEOS, EvaluateGasEOSDirectionalDerivative
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! First implementation: one aqueous phase (always present) and at
  ! most one ideal mixed gas phase, with local gas-aqueous equilibrium.
  ! No gas-specific primary variable, mini-Newton iteration, phase
  ! switching of chemical unknowns, or modification of legacy storage.
  !
  ! Chemical basis and mass action follow gases.F90/totgas.F90:
  !   L_j = keqgas_j + SUM_i(mugas(j,i)*ln(a_i))
  !   L_j = ln(f_j^eq / 1 bar).
  ! keqgas is the SIGNED NATURAL LOG quantity already stored by CrunchFlow,
  ! not a raw database log10(K) or an independently signed dissolution K.
  ! Primary activities come from the existing aqueous chemistry.
  !
  ! GasPressurePa is the ABSOLUTE mechanical pressure, including the
  ! capillary contribution, supplied by the caller. No pressure datum
  ! adjustment or capillary law is performed here. Temperature is in K.
  !
  ! Newton unknowns remain p_w, S_g, ln(C_i), plus existing chemistry
  ! closures (water activity, ionic strength, etc.). Temperature can
  ! later become an additional unknown. Gas composition is eliminated
  ! locally. All component quantities use the existing chemical basis.
  !
  ! IMPORTANT: use this ideal stability criterion ONLY with GasEOSIdeal.
  ! Adding a nonideal EOS by itself does not generalize phase equilibrium.
  ! A mixture stability/partitioning calculation must be added for PR.

  REAL(DP), PARAMETER, PUBLIC :: GasFugacityReferencePa = 1.0E5_DP
  REAL(DP), PARAMETER :: CompositionTolerance = 1.0E-10_DP

  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseEquilibriumOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseEquilibriumUnsupported = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseEquilibriumInvalidSize = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseEquilibriumInvalidState = 3
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseEquilibriumEOSFailure = 4
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseEquilibriumNumericRange = 5

  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseConstraintUnset = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseConstraintSaturation = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseConstraintPressure = 2

  TYPE, PUBLIC :: PhaseEquilibriumResult
    REAL(DP) :: LnBubblePressureRatio = 0.0_DP ! ln(p_bubble / 1 bar)
    REAL(DP) :: LogPressureGap = 0.0_DP        ! ln(p_g / p_bubble)
    REAL(DP) :: ConstraintResidual = 0.0_DP    ! MIN(S_g, LogPressureGap)
    INTEGER(I4B) :: ActiveConstraint = PhaseConstraintUnset
    LOGICAL :: HasGas = .FALSE.                ! based on S_g, not active constraint
    TYPE(GasMixtureProperties) :: Gas = GasMixtureProperties()
  END TYPE PhaseEquilibriumResult

  TYPE, PUBLIC :: PhaseEquilibriumDifferential
    REAL(DP) :: dLnBubblePressureRatio = 0.0_DP
    REAL(DP) :: dLogPressureGap = 0.0_DP
    REAL(DP) :: dConstraintResidual = 0.0_DP
    TYPE(GasMixtureDifferential) :: Gas = GasMixtureDifferential()
  END TYPE PhaseEquilibriumDifferential

  PUBLIC :: BuildGasPrimaryLogActivities
  PUBLIC :: EvaluatePhaseEquilibrium
  PUBLIC :: EvaluatePhaseEquilibriumDifferential
  PUBLIC :: EvaluateIdealGasActivityJacobian
  PUBLIC :: LogFugacityToPa

CONTAINS

  PURE SUBROUTINE BuildGasPrimaryLogActivities(PrimaryLnConcentration, &
      PrimaryLnGamma, WaterActivityMask, PrimaryLnActivity, ierr)

    ! Match the existing gases.F90 convention:
    !   H2O/HHO special cases use the supplied lngamma alone;
    !   other components use sp + lngamma.
    ! The caller sets the mask using the legacy component labels, and
    ! must have updated lngamma, including water activity, beforehand.
    ! Do not multiply the H2O activity by its primary concentration.
    ! This same linear map can be used on differentials of sp and lngamma,
    ! with the appropriate water-activity and ionic-strength derivatives.

    REAL(DP), INTENT(IN) :: PrimaryLnConcentration(:), PrimaryLnGamma(:)
    LOGICAL, INTENT(IN) :: WaterActivityMask(:)
    REAL(DP), INTENT(OUT) :: PrimaryLnActivity(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,i

    PrimaryLnActivity = 0.0_DP
    ierr = PhaseEquilibriumInvalidSize
    n = SIZE(PrimaryLnConcentration)
    IF (n < 1 .OR. SIZE(PrimaryLnGamma) /= n .OR. &
        SIZE(WaterActivityMask) /= n .OR. SIZE(PrimaryLnActivity) /= n) RETURN
    ierr = PhaseEquilibriumInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(PrimaryLnGamma))) RETURN
    ! The concentration of a special water component is not used.
    DO i=1,n
      IF (WaterActivityMask(i)) CYCLE
      IF (.NOT.IEEE_IS_FINITE(PrimaryLnConcentration(i))) RETURN
    END DO
    DO i=1,n
      IF (WaterActivityMask(i)) THEN
        PrimaryLnActivity(i) = PrimaryLnGamma(i)
      ELSE
        PrimaryLnActivity(i) = PrimaryLnConcentration(i) + PrimaryLnGamma(i)
      END IF
    END DO
    ierr = PhaseEquilibriumOK

  END SUBROUTINE BuildGasPrimaryLogActivities


  PURE SUBROUTINE EvaluatePhaseEquilibrium(Model, GasPressurePa, SatGas, TemperatureK, &
      PrimaryLnActivity, LnKeqGas, GasStoichiometry, MolarMassKgMol, State, &
      LnEquilibriumFugacity, MoleFraction, EOSFugacityPa, SpeciesMolM3, ComponentMolM3, ierr)

    ! Use the ideal bubble pressure p_b = SUM(f_j^eq), represented in
    ! logarithmic form. Stable log-sum-exp handles very small redox gas
    ! fugacities and avoids overflow for trial supersaturation states.
    !
    ! Define G = ln(p_g / p_b). The complementarity conditions are
    ! S_g >= 0, G >= 0, S_g*G = 0, equivalently MIN(S_g,G) = 0.
    ! This dimensionless log pressure gap has the same sign/zero set
    ! as p_g - p_b; unlike a raw pressure difference it needs no fixed
    ! scaling pressure and does not require exponentiating p_b.
    !
    ! When S_g=0, G>0 is stable aqueous-only; G<0 drives gas appearance.
    ! When S_g>0, a converged state requires G=0.
    ! At S_g=G choose the saturation branch (one generalized derivative).
    ! The future nonlinear solver must enforce the saturation bounds
    ! and handle active-set changes with globalization as needed.
    !
    ! OFF the equilibrium manifold, the proposed mole fractions are
    ! y_j=f_j^eq/p_b, and EOS properties are evaluated at mechanical p_g.
    ! Thus EOSFugacityPa_j=y_j*p_g need not equal f_j^eq until G=0.
    ! This choice gives a normalized, mechanically consistent trial gas.
    !
    ! ComponentMolM3_i = SUM_j(mugas(j,i)*SpeciesMolM3_j).
    ! Species and component concentrations are PER GAS VOLUME even for
    ! S_g=0. They describe a virtual gas when no actual gas exists.
    ! Multiply by porosity*S_g for bulk gas inventory; never transport
    ! a virtual gas (gas mobility is zero when absent).
    ! Do not sum the component totals as if they were molecular species.

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: GasPressurePa, SatGas, TemperatureK
    REAL(DP), INTENT(IN) :: PrimaryLnActivity(:), LnKeqGas(:)
    REAL(DP), INTENT(IN) :: GasStoichiometry(:,:), MolarMassKgMol(:)
    TYPE(PhaseEquilibriumResult), INTENT(OUT) :: State
    REAL(DP), INTENT(OUT) :: LnEquilibriumFugacity(:), MoleFraction(:)
    REAL(DP), INTENT(OUT) :: EOSFugacityPa(:), SpeciesMolM3(:), ComponentMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr

    INTEGER :: ng,nc,j
    INTEGER(I4B) :: eosError
    REAL(DP) :: MaxLog, WeightSum, Offset, LnPhiWork(SIZE(LnKeqGas))

    State = PhaseEquilibriumResult()
    LnEquilibriumFugacity = 0.0_DP
    MoleFraction = 0.0_DP
    EOSFugacityPa = 0.0_DP
    SpeciesMolM3 = 0.0_DP
    ComponentMolM3 = 0.0_DP
    ierr = PhaseEquilibriumUnsupported
    IF (Model /= GasEOSIdeal) RETURN

    ng = SIZE(LnKeqGas)
    nc = SIZE(PrimaryLnActivity)
    ierr = PhaseEquilibriumInvalidSize
    IF (ng < 1 .OR. nc < 1 .OR. SIZE(GasStoichiometry,1) /= ng .OR. &
        SIZE(GasStoichiometry,2) /= nc .OR. SIZE(MolarMassKgMol) /= ng .OR. &
        SIZE(LnEquilibriumFugacity) /= ng .OR. SIZE(MoleFraction) /= ng .OR. &
        SIZE(EOSFugacityPa) /= ng .OR. SIZE(SpeciesMolM3) /= ng .OR. &
        SIZE(ComponentMolM3) /= nc) RETURN

    ierr = PhaseEquilibriumInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([GasPressurePa,SatGas,TemperatureK]))) RETURN
    IF (GasPressurePa <= 0.0_DP .OR. TemperatureK <= 0.0_DP) RETURN
    ! Complete aqueous dry-out is NOT supported; the material residual
    ! liquid saturation may impose a stricter upper bound in the solver.
    IF (SatGas < 0.0_DP .OR. SatGas >= 1.0_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(PrimaryLnActivity))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(LnKeqGas))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(GasStoichiometry))) RETURN

    ! Allow large finite logs (e.g. +/-1000), but reject absurd values
    ! before products of arbitrary input magnitudes can overflow.
    ierr = PhaseEquilibriumNumericRange
    IF (MAXVAL(ABS(PrimaryLnActivity)) > 1.0E100_DP .OR. &
        MAXVAL(ABS(LnKeqGas)) > 1.0E100_DP .OR. &
        MAXVAL(ABS(GasStoichiometry)) > 1.0E100_DP) RETURN
    LnEquilibriumFugacity = LnKeqGas + MATMUL(GasStoichiometry,PrimaryLnActivity)
    IF (.NOT.ALL(IEEE_IS_FINITE(LnEquilibriumFugacity))) RETURN

    MaxLog = MAXVAL(LnEquilibriumFugacity)
    DO j=1,ng
      Offset = LnEquilibriumFugacity(j)-MaxLog
      ! At least one weight is exactly 1; trace species below the normal
      ! floating-point range contribute zero without evaluating EXP there.
      IF (Offset >= LOG(TINY(1.0_DP))) MoleFraction(j) = EXP(Offset)
    END DO
    WeightSum = SUM(MoleFraction)
    MoleFraction = MoleFraction/WeightSum
    State%LnBubblePressureRatio = MaxLog + LOG(WeightSum)
    State%LogPressureGap = LOG(GasPressurePa)-LOG(GasFugacityReferencePa) &
                         - State%LnBubblePressureRatio

    CALL EvaluateGasMixtureEOS(Model,GasPressurePa,TemperatureK,MoleFraction, &
        MolarMassKgMol,State%Gas,LnPhiWork,EOSFugacityPa,SpeciesMolM3,eosError)
    ierr = PhaseEquilibriumEOSFailure
    IF (eosError /= GasEOSOK) RETURN

    ComponentMolM3 = MATMUL(TRANSPOSE(GasStoichiometry),SpeciesMolM3)

    State%HasGas = SatGas > 0.0_DP
    IF (SatGas <= State%LogPressureGap) THEN
      State%ActiveConstraint = PhaseConstraintSaturation
      State%ConstraintResidual = SatGas
    ELSE
      State%ActiveConstraint = PhaseConstraintPressure
      State%ConstraintResidual = State%LogPressureGap
    END IF
    ierr = PhaseEquilibriumOK

  END SUBROUTINE EvaluatePhaseEquilibrium


  PURE SUBROUTINE EvaluatePhaseEquilibriumDifferential(Model, GasPressurePa, TemperatureK, &
      GasStoichiometry, MolarMassKgMol, State, MoleFraction, dGasPressurePa, dTemperatureK, &
      dSatGas, dPrimaryLnActivity, dLnKeqGas, Differential, dLnEquilibriumFugacity, &
      dMoleFraction, dEOSFugacityPa, dSpeciesMolM3, dComponentMolM3, ierr)

    ! Directional derivative at the SAME base state returned by a
    ! successful EvaluatePhaseEquilibrium call. The caller supplies
    ! derivatives of aqueous activities and keqgas, including all
    ! pressure/temperature and chemical corrections as appropriate.
    ! dGasPressurePa includes the capillary derivative:
    !   dGasPressurePa = dLiquidPressurePa + dCapillaryPressurePa.
    ! Do not hold keqgas fixed if it depends on the perturbed variable.
    !
    ! Let L_j=ln(f_j^eq/f_ref), B=ln(p_b/f_ref). Then
    !   dL_j = dkeqgas_j + SUM_i(mugas(j,i)*dln(a_i))
    !   dB   = SUM_j(y_j*dL_j)
    !   dy_j = y_j*(dL_j-dB)
    !   dG   = d(p_g)/p_g-dB
    ! The MIN residual uses the selected branch; at a tie this is a
    ! generalized derivative, not a unique classical derivative.
    ! Gas storage/flux multipliers (porosity, saturation, etc.) are
    ! differentiated later in the residual/Jacobian assembly.

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: GasPressurePa, TemperatureK
    REAL(DP), INTENT(IN) :: GasStoichiometry(:,:), MolarMassKgMol(:), MoleFraction(:)
    TYPE(PhaseEquilibriumResult), INTENT(IN) :: State
    REAL(DP), INTENT(IN) :: dGasPressurePa, dTemperatureK, dSatGas
    REAL(DP), INTENT(IN) :: dPrimaryLnActivity(:), dLnKeqGas(:)
    TYPE(PhaseEquilibriumDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dLnEquilibriumFugacity(:), dMoleFraction(:)
    REAL(DP), INTENT(OUT) :: dEOSFugacityPa(:), dSpeciesMolM3(:), dComponentMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr

    INTEGER :: ng,nc
    INTEGER(I4B) :: eosError
    REAL(DP) :: dLnPhiWork(SIZE(MoleFraction))

    Differential = PhaseEquilibriumDifferential()
    dLnEquilibriumFugacity = 0.0_DP
    dMoleFraction = 0.0_DP
    dEOSFugacityPa = 0.0_DP
    dSpeciesMolM3 = 0.0_DP
    dComponentMolM3 = 0.0_DP
    ierr = PhaseEquilibriumUnsupported
    IF (Model /= GasEOSIdeal) RETURN

    ng = SIZE(MoleFraction)
    nc = SIZE(dPrimaryLnActivity)
    ierr = PhaseEquilibriumInvalidSize
    IF (ng < 1 .OR. nc < 1 .OR. SIZE(GasStoichiometry,1) /= ng .OR. &
        SIZE(GasStoichiometry,2) /= nc .OR. SIZE(MolarMassKgMol) /= ng .OR. &
        SIZE(dLnKeqGas) /= ng .OR. SIZE(dLnEquilibriumFugacity) /= ng .OR. &
        SIZE(dMoleFraction) /= ng .OR. SIZE(dEOSFugacityPa) /= ng .OR. &
        SIZE(dSpeciesMolM3) /= ng .OR. SIZE(dComponentMolM3) /= nc) RETURN

    ierr = PhaseEquilibriumInvalidState
    IF (State%ActiveConstraint /= PhaseConstraintSaturation .AND. &
        State%ActiveConstraint /= PhaseConstraintPressure) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([GasPressurePa,TemperatureK,dGasPressurePa, &
                                dTemperatureK,dSatGas]))) RETURN
    IF (GasPressurePa <= 0.0_DP .OR. TemperatureK <= 0.0_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(MoleFraction))) RETURN
    IF (ANY(MoleFraction < 0.0_DP) .OR. ANY(MoleFraction > 1.0_DP)) RETURN
    IF (ABS(SUM(MoleFraction)-1.0_DP) > CompositionTolerance) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dPrimaryLnActivity))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dLnKeqGas))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(GasStoichiometry))) RETURN
    ierr = PhaseEquilibriumNumericRange
    IF (MAXVAL(ABS(dPrimaryLnActivity)) > 1.0E100_DP .OR. &
        MAXVAL(ABS(dLnKeqGas)) > 1.0E100_DP .OR. &
        MAXVAL(ABS(GasStoichiometry)) > 1.0E100_DP) RETURN

    dLnEquilibriumFugacity = dLnKeqGas + MATMUL(GasStoichiometry,dPrimaryLnActivity)
    Differential%dLnBubblePressureRatio = DOT_PRODUCT(MoleFraction,dLnEquilibriumFugacity)
    dMoleFraction = MoleFraction*(dLnEquilibriumFugacity-Differential%dLnBubblePressureRatio)

    Differential%dLogPressureGap = dGasPressurePa/GasPressurePa - Differential%dLnBubblePressureRatio
    IF (State%ActiveConstraint == PhaseConstraintSaturation) THEN
      Differential%dConstraintResidual = dSatGas
    ELSE
      Differential%dConstraintResidual = Differential%dLogPressureGap
    END IF

    CALL EvaluateGasEOSDirectionalDerivative(Model,GasPressurePa,TemperatureK, &
        MoleFraction,MolarMassKgMol,dGasPressurePa,dTemperatureK,dMoleFraction, &
        Differential%Gas,dLnPhiWork,dEOSFugacityPa,dSpeciesMolM3,eosError)
    ierr = PhaseEquilibriumEOSFailure
    IF (eosError /= GasEOSOK) RETURN

    dComponentMolM3 = MATMUL(TRANSPOSE(GasStoichiometry),dSpeciesMolM3)
    ierr = PhaseEquilibriumOK

  END SUBROUTINE EvaluatePhaseEquilibriumDifferential


  PURE SUBROUTINE EvaluateIdealGasActivityJacobian(GasStoichiometry, MoleFraction, &
      SpeciesMolM3, dLnBubble_dLnActivity, GasJacobian, ierr)

    ! Efficient chemical block at fixed mechanical gas pressure, T and K.
    ! The first index is the differentiated variable k; second is the
    ! component i, matching fgas(k,i) in legacy jacgas.F90.
    !
    ! d ln(p_b)/d ln(a_k) = SUM_j(y_j*mugas(j,k)) = meanNu(k)
    ! d T_i^g/d ln(a_k) = SUM_j(c_j*mugas(j,k)*mugas(j,i))
    !                       - meanNu(k)*T_i^g
    !
    ! The first term is the legacy stoichiometric Jacobian. The second
    ! arises from normalization of gas mole fractions at fixed p_g.
    ! This is a derivative w.r.t. LOG ACTIVITY, not automatically
    ! w.r.t. every legacy Newton unknown (e.g., ln(I), ln(a_water)).
    ! Caller applies the chain rule and phase-volume weighting.
    ! Only call with values from the ideal EOS/phase-equilibrium model.

    REAL(DP), INTENT(IN) :: GasStoichiometry(:,:), MoleFraction(:), SpeciesMolM3(:)
    REAL(DP), INTENT(OUT) :: dLnBubble_dLnActivity(:), GasJacobian(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: Totals(SIZE(GasStoichiometry,2)), WeightedNu
    INTEGER :: ng,nc,i,k,j

    dLnBubble_dLnActivity = 0.0_DP
    GasJacobian = 0.0_DP
    ng = SIZE(GasStoichiometry,1)
    nc = SIZE(GasStoichiometry,2)
    ierr = PhaseEquilibriumInvalidSize
    IF (ng < 1 .OR. nc < 1 .OR. SIZE(MoleFraction) /= ng .OR. &
        SIZE(SpeciesMolM3) /= ng .OR. SIZE(dLnBubble_dLnActivity) /= nc .OR. &
        SIZE(GasJacobian,1) /= nc .OR. SIZE(GasJacobian,2) /= nc) RETURN
    ierr = PhaseEquilibriumInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(GasStoichiometry))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(MoleFraction))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(SpeciesMolM3))) RETURN
    IF (ANY(MoleFraction < 0.0_DP) .OR. ANY(MoleFraction > 1.0_DP)) RETURN
    IF (ABS(SUM(MoleFraction)-1.0_DP) > CompositionTolerance) RETURN
    IF (ANY(SpeciesMolM3 < 0.0_DP)) RETURN

    dLnBubble_dLnActivity = MATMUL(TRANSPOSE(GasStoichiometry),MoleFraction)
    Totals = MATMUL(TRANSPOSE(GasStoichiometry),SpeciesMolM3)
    DO i=1,nc
      DO j=1,ng
        IF (GasStoichiometry(j,i) == 0.0_DP) CYCLE
        WeightedNu = SpeciesMolM3(j)*GasStoichiometry(j,i)
        DO k=1,nc
          GasJacobian(k,i) = GasJacobian(k,i)+WeightedNu*GasStoichiometry(j,k)
        END DO
      END DO
      GasJacobian(:,i) = GasJacobian(:,i)-dLnBubble_dLnActivity*Totals(i)
    END DO
    ierr = PhaseEquilibriumOK

  END SUBROUTINE EvaluateIdealGasActivityJacobian


  PURE SUBROUTINE LogFugacityToPa(LnFugacityRatio, FugacityPa, ierr)

    ! Diagnostic conversion: use for f_j^eq or p_b, not for stability.
    ! Avoid overflow; underflow below the normal representable range
    ! produces zero. The log is the authoritative value at extremes.
    ! To convert the bubble pressure, supply a one-element array with
    ! State%LnBubblePressureRatio.

    REAL(DP), INTENT(IN) :: LnFugacityRatio(:)
    REAL(DP), INTENT(OUT) :: FugacityPa(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: LogPa
    INTEGER :: j

    FugacityPa = 0.0_DP
    ierr = PhaseEquilibriumInvalidSize
    IF (SIZE(FugacityPa) /= SIZE(LnFugacityRatio)) RETURN
    ierr = PhaseEquilibriumInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(LnFugacityRatio))) RETURN
    ierr = PhaseEquilibriumNumericRange
    IF (ANY(LnFugacityRatio >= LOG(HUGE(1.0_DP))-LOG(GasFugacityReferencePa)-1.0E-10_DP)) RETURN
    DO j=1,SIZE(FugacityPa)
      LogPa = LnFugacityRatio(j)+LOG(GasFugacityReferencePa)
      IF (LogPa >= LOG(TINY(1.0_DP))) FugacityPa(j) = EXP(LogPa)
    END DO
    ierr = PhaseEquilibriumOK

  END SUBROUTINE LogFugacityToPa

END MODULE PhaseEquilibrium
