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

MODULE MultiphaseCellReactions
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult
  USE MultiphaseReactionKinetics
  USE MultiphaseThermochemistry, ONLY: EvaluateEquilibriumConstants,EquilibriumMineral,ThermochemistryOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! First cell-level adapter for the verified non-isotopic mineral rate laws.
  ! No USE of legacy global arrays, no updates to the accepted state.
  !
  ! Rates > 0 precipitate, rates < 0 dissolve [mol / m3 bulk / s].
  ! Transfer = -transpose(mumin)*rates, including the H2O component.
  ! The mobile residual uses -Transfer; do not include these same minerals
  ! also in the stored-component term. Trial mineral volume fraction =
  ! old fraction + dt*MolarVolume*sum(rates of this physical mineral).
  ! All mechanisms of a physical mineral share ONE depletion limiter.
  !
  ! Caller maps database rows, surface-area selection, unit conversions,
  ! and old mineral fractions. A separate EquilibriumIndex permits the
  ! legacy keqmin(1,k) or cross-affinity logK mapping.
  ! BaseArea is the effective lagged area per bulk volume (m2/m3);
  ! optionally multiply by Sw**WettingExponent. Default exponent zero
  ! reproduces supplied area, without an extra saturation/porosity factor.
  ! Solid-dependent factors are lagged during Newton. Supply may be
  ! fixed/lagged or evaluated implicitly from the current aqueous totals.
  !
  ! Heat is an optional explicit reaction heat source consistent with the
  ! chosen sensible-energy reference convention. DeltaH is in J/mol of
  ! positive precipitation reaction (negative for exothermic precipitation).
  ! Do not count the same formation/reaction energy in both the storage
  ! terms and this source. Zero default means omitted, not a measured value.
  ! Porosity, permeability and rock sensible storage stay fixed in this
  ! stage. Commit trial mineral volumes only on acceptance of the timestep.
  ! Advanced isotope, biomass, nucleation, solid-solution/association,
  ! exchange/surface and independent aqueous kinetics are NOT mapped here.
  ! No automatic conversion of unsupported rate types to supported laws.
  !
  ! No per-cell allocation optimization yet. This is a verification adapter.

  INTEGER(I4B), PARAMETER, PUBLIC :: CellReactionsOK=0,CellReactionsInvalidInput=1
  INTEGER(I4B), PARAMETER, PUBLIC :: CellReactionsAllocationFailure=2,CellReactionsKernelFailure=3
  INTEGER(I4B), PARAMETER, PUBLIC :: FactorActivity=1,FactorSpeciesMolality=2
  INTEGER(I4B), PARAMETER, PUBLIC :: FactorComponentMolality=3,FactorOldMineralVolume=4,FactorFixed=5
  REAL(DP), PARAMETER :: HeatReferenceTemperature=298.15_DP

  TYPE, PUBLIC :: ReactionFactor
    INTEGER(I4B) :: Coordinate=FactorActivity,Index=0
    ! Exponent for a power term, or half-saturation/inhibition constant
    ! for a Monod/inhibition term. Concentration units must match.
    REAL(DP) :: Parameter=0.0_DP,FixedValue=0.0_DP
  END TYPE

  TYPE, PUBLIC :: CellMineralInventory
    REAL(DP) :: OldVolumeFraction=0.0_DP,MolarVolume=0.0_DP ! m3/mol
  END TYPE

  TYPE, PUBLIC :: CellMineralMechanism
    INTEGER(I4B) :: MineralIndex=0,EquilibriumIndex=0
    TYPE(MineralRateLaw) :: Law
    REAL(DP) :: BaseArea=0.0_DP,WettingExponent=0.0_DP
    ! Optional legacy piecewise area law. Both supplied areas are lagged
    ! within Newton; the branch is determined by the current affinity.
    LOGICAL :: UseUndersaturatedArea=.FALSE.,ZeroAreaUnlessSupersaturated=.FALSE.
    REAL(DP) :: UndersaturatedArea=0.0_DP
    LOGICAL :: SupplyAvailable=.FALSE.
    REAL(DP) :: SupplyLimit=0.0_DP ! mol/m2/s (lagged)
    REAL(DP) :: DeltaHRef=0.0_DP,DeltaCp=0.0_DP ! J/mol, J/mol/K of precipitation
    TYPE(ReactionFactor), ALLOCATABLE :: Power(:),Monod(:),Inhibit(:)
  END TYPE

  TYPE, PUBLIC :: CellReactionData
    LOGICAL :: UseEquilibriumFit=.FALSE.
    REAL(DP), ALLOCATABLE :: Stoich(:,:) ! (mechanism, component)
    REAL(DP), ALLOCATABLE :: Log10K(:),Fit(:,:) ! (equilibrium row, 5)
    TYPE(CellMineralInventory), ALLOCATABLE :: Mineral(:)
    TYPE(CellMineralMechanism), ALLOCATABLE :: Mechanism(:)
    ! Allocated mask selects current-state supply for eligible pathways.
    ! Units and component exclusions are identical to the lagged model.
    LOGICAL, ALLOCATABLE :: ImplicitSupplyMask(:)
    LOGICAL :: ImplicitSupplyBidirectional=.FALSE.
    REAL(DP) :: ImplicitSupplyDiffusivity=0.0_DP,ImplicitSupplyLength=0.0_DP
  END TYPE

  TYPE, PUBLIC :: CellReactionResult
    LOGICAL :: Ready=.FALSE.
    CHARACTER(64) :: FailedKernel=''
    INTEGER(I4B) :: KernelError=0,FailedMechanism=0,FailedMineral=0
    ! Raw before depletion, Rates after depletion; derivatives of each.
    REAL(DP), ALLOCATABLE :: LnK(:),dLnKdT(:),LnOmega(:),ReactiveArea(:),Prefactor(:),ReactionEnthalpy(:)
    REAL(DP), ALLOCATABLE :: RawRates(:),Rates(:),dRawRates(:,:),dRates(:,:)
    REAL(DP), ALLOCATABLE :: TrialVolumeFraction(:),dTrialVolumeFraction(:,:)
    LOGICAL, ALLOCATABLE :: Depleted(:),SupplyLimited(:)
    REAL(DP), ALLOCATABLE :: Transfer(:),dTransfer(:,:),dReactionHeat(:)
    REAL(DP) :: ReactionHeat=0.0_DP ! W/m3 bulk, positive heating
  END TYPE

  PUBLIC :: EvaluateCellReactions,AttachCellReactionDerivatives

CONTAINS

  PURE INTEGER FUNCTION FactorCount(F) RESULT(n)
    TYPE(ReactionFactor), ALLOCATABLE, INTENT(IN) :: F(:)
    n=0
    IF (ALLOCATED(F)) n=SIZE(F)
  END FUNCTION

  PURE SUBROUTINE EvaluateFactor(F,A,C,j,LogForm,value,derivative,ierr)
    TYPE(ReactionFactor), INTENT(IN) :: F
    TYPE(CellReactionData), INTENT(IN) :: A
    TYPE(CellChemistryResult), INTENT(IN) :: C
    INTEGER, INTENT(IN) :: j ! 0 for value only; otherwise actual Newton column
    LOGICAL, INTENT(IN) :: LogForm
    REAL(DP), INTENT(OUT) :: value,derivative
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: i,nc
    REAL(DP) :: loga,dloga
    ierr=CellReactionsInvalidInput
    value=0.0_DP
    derivative=0.0_DP
    i=F%Index
    nc=C%Layout%Isothermal%nComponent
    IF (.NOT.IEEE_IS_FINITE(F%Parameter)) RETURN

    SELECT CASE(F%Coordinate)
    CASE(FactorActivity)
      IF (i<1 .OR. i>SIZE(C%LnSpecies)) RETURN
      IF (i<=nc) THEN
        ! Includes water activity, NOT molality of the solvent.
        loga=C%LnPrimaryActivity(i)
        dloga=0.0_DP
        IF (j>0) dloga=C%dLnPrimaryActivity(i,j)
      ELSE
        loga=C%LnSpecies(i)+C%LnGamma(i)
        dloga=0.0_DP
        IF (j>0) dloga=C%dLnSpecies(i,j)+C%dLnGamma(i,j)
      END IF
      IF (.NOT.ALL(IEEE_IS_FINITE([loga,dloga]))) RETURN
      IF (LogForm) THEN
        value=loga
        derivative=dloga
      ELSE
        IF (loga>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
        IF (loga>=LOG(TINY(1.0_DP))) value=EXP(loga)
        derivative=value*dloga
      END IF
      ierr=CellReactionsOK
      RETURN
    CASE(FactorSpeciesMolality)
      IF (i<1 .OR. i>SIZE(C%SpeciesMolality)) RETURN
      value=C%SpeciesMolality(i)
      IF (j>0) derivative=C%dSpeciesMolality(i,j)
    CASE(FactorComponentMolality)
      IF (i<1 .OR. i>nc) RETURN
      value=C%ComponentMolality(i)
      IF (j>0) derivative=C%dComponentMolality(i,j)
    CASE(FactorOldMineralVolume)
      IF (i<1 .OR. i>SIZE(A%Mineral)) RETURN
      value=A%Mineral(i)%OldVolumeFraction
    CASE(FactorFixed)
      value=F%FixedValue
    CASE DEFAULT
      RETURN
    END SELECT

    IF (.NOT.ALL(IEEE_IS_FINITE([value,derivative]))) RETURN
    IF (value<0.0_DP) RETURN ! Do not silently take abs(signed component total).
    IF (LogForm) THEN
      IF (value<=0.0_DP) RETURN
      derivative=derivative/value
      value=LOG(value)
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE([value,derivative]))) RETURN
    ierr=CellReactionsOK
  END SUBROUTINE

  SUBROUTINE EvaluateMechanismPrefactor(A,M,C,j,Prefactor,dPrefactor,ierr,KnownPowerPrefactor)
    TYPE(CellReactionData), INTENT(IN) :: A
    TYPE(CellMineralMechanism), INTENT(IN) :: M
    TYPE(CellChemistryResult), INTENT(IN) :: C
    INTEGER, INTENT(IN) :: j
    REAL(DP), INTENT(OUT) :: Prefactor,dPrefactor
    INTEGER(I4B), INTENT(OUT) :: ierr
    ! Only for a power-only mechanism whose value evaluation succeeded
    ! at exactly this cell trial. Monod/inhibition keep the scalar product rule.
    REAL(DP), OPTIONAL, INTENT(IN) :: KnownPowerPrefactor
    REAL(DP) :: dLogPrefactor
    REAL(DP) :: lp(FactorCount(M%Power)),exponent(FactorCount(M%Power)),dlp(FactorCount(M%Power))
    REAL(DP) :: mc(FactorCount(M%Monod)),mk(FactorCount(M%Monod)),dmc(FactorCount(M%Monod))
    REAL(DP) :: ic(FactorCount(M%Inhibit)),ik(FactorCount(M%Inhibit)),dic(FactorCount(M%Inhibit))
    INTEGER :: k
    Prefactor=0.0_DP
    dPrefactor=0.0_DP
    DO k=1,SIZE(lp)
      CALL EvaluateFactor(M%Power(k),A,C,j,.TRUE.,lp(k),dlp(k),ierr)
      IF (ierr/=CellReactionsOK) RETURN
      exponent(k)=M%Power(k)%Parameter
    END DO
    IF (PRESENT(KnownPowerPrefactor)) THEN
      ierr=ReactionKineticsInvalidState
      IF (SIZE(mc)/=0 .OR. SIZE(ic)/=0) RETURN
      IF (.NOT.IEEE_IS_FINITE(KnownPowerPrefactor) .OR. KnownPowerPrefactor<0.0_DP) RETURN
      dLogPrefactor=DOT_PRODUCT(dlp,exponent)
      ierr=ReactionKineticsNumericRange
      IF (.NOT.IEEE_IS_FINITE(dLogPrefactor)) RETURN
      Prefactor=KnownPowerPrefactor
      dPrefactor=Prefactor*dLogPrefactor
      IF (.NOT.IEEE_IS_FINITE(dPrefactor)) RETURN
      ierr=ReactionKineticsOK
      RETURN
    END IF
    DO k=1,SIZE(mc)
      CALL EvaluateFactor(M%Monod(k),A,C,j,.FALSE.,mc(k),dmc(k),ierr)
      IF (ierr/=CellReactionsOK) RETURN
      mk(k)=M%Monod(k)%Parameter
    END DO
    DO k=1,SIZE(ic)
      CALL EvaluateFactor(M%Inhibit(k),A,C,j,.FALSE.,ic(k),dic(k),ierr)
      IF (ierr/=CellReactionsOK) RETURN
      ik(k)=M%Inhibit(k)%Parameter
    END DO
    CALL EvaluateKineticPrefactor(lp,exponent,dlp,mc,mk,dmc,ic,ik,dic,Prefactor,dPrefactor,ierr)
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidReactionData(A,C,dtSec,derivatives) RESULT(ok)
    TYPE(CellReactionData), INTENT(IN) :: A
    TYPE(CellChemistryResult), INTENT(IN) :: C
    REAL(DP), INTENT(IN) :: dtSec
    LOGICAL, INTENT(IN) :: derivatives
    INTEGER :: nc,neq,nr,nm,nk,k,ns
    ok=.FALSE.
    IF (.NOT.C%Ready .OR. .NOT.IEEE_IS_FINITE(dtSec)) RETURN
    IF (dtSec<=0.0_DP) RETURN
    nc=C%Layout%Isothermal%nComponent
    neq=C%Layout%nEquation
    IF (nc<1 .OR. neq<nc) RETURN
    IF (.NOT.ALLOCATED(C%LnPrimaryActivity) .OR. .NOT.ALLOCATED(C%LnSpecies) .OR. &
        .NOT.ALLOCATED(C%LnGamma) .OR. .NOT.ALLOCATED(C%SpeciesMolality) .OR. &
        .NOT.ALLOCATED(C%ComponentMolality)) RETURN
    ns=SIZE(C%LnSpecies)
    IF (ns<nc .OR. SIZE(C%LnPrimaryActivity)/=nc .OR. SIZE(C%ComponentMolality)/=nc .OR. &
        SIZE(C%LnGamma)/=ns .OR. SIZE(C%SpeciesMolality)/=ns) RETURN
    IF (derivatives) THEN
      IF (.NOT.ALLOCATED(C%dLnPrimaryActivity) .OR. .NOT.ALLOCATED(C%dLnSpecies) .OR. &
          .NOT.ALLOCATED(C%dLnGamma) .OR. .NOT.ALLOCATED(C%dSpeciesMolality) .OR. &
          .NOT.ALLOCATED(C%dComponentMolality) .OR. .NOT.ALLOCATED(C%Direction) .OR. &
          .NOT.ALLOCATED(C%EnergyDirection)) RETURN
      IF (ANY(SHAPE(C%dLnPrimaryActivity)/=[nc,neq]) .OR. ANY(SHAPE(C%dComponentMolality)/=[nc,neq]) .OR. &
          ANY(SHAPE(C%dLnSpecies)/=[ns,neq]) .OR. ANY(SHAPE(C%dLnGamma)/=[ns,neq]) .OR. &
          ANY(SHAPE(C%dSpeciesMolality)/=[ns,neq]) .OR. SIZE(C%Direction)/=neq .OR. SIZE(C%EnergyDirection)/=neq) RETURN
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE([C%Energy%TemperatureK,C%Flow%GasSaturation]))) RETURN
    IF (C%Energy%TemperatureK<=0.0_DP .OR. C%Flow%GasSaturation<0.0_DP .OR. C%Flow%GasSaturation>=1.0_DP) RETURN
    IF (.NOT.ALLOCATED(A%Mineral) .OR. .NOT.ALLOCATED(A%Mechanism) .OR. .NOT.ALLOCATED(A%Stoich) .OR. &
        .NOT.ALLOCATED(A%Log10K) .OR. .NOT.ALLOCATED(A%Fit)) RETURN
    nr=SIZE(A%Mechanism)
    nm=SIZE(A%Mineral)
    nk=SIZE(A%Log10K)
    IF (ANY(SHAPE(A%Stoich)/=[nr,nc]) .OR. ANY(SHAPE(A%Fit)/=[nk,5])) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(A%Stoich))) RETURN
    IF (A%ImplicitSupplyBidirectional .AND. .NOT.ALLOCATED(A%ImplicitSupplyMask)) RETURN
    IF (ALLOCATED(A%ImplicitSupplyMask)) THEN
      IF (SIZE(A%ImplicitSupplyMask)/=nc) RETURN
      k=C%Layout%Isothermal%Pressure
      IF (k<1 .OR. k>nc) RETURN
      IF (A%ImplicitSupplyMask(k)) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE([A%ImplicitSupplyDiffusivity,A%ImplicitSupplyLength]))) RETURN
      IF (A%ImplicitSupplyDiffusivity<0.0_DP .OR. A%ImplicitSupplyLength<=0.0_DP) RETURN
    END IF
    DO k=1,nm
      IF (.NOT.ALL(IEEE_IS_FINITE([A%Mineral(k)%OldVolumeFraction,A%Mineral(k)%MolarVolume]))) RETURN
      IF (A%Mineral(k)%OldVolumeFraction<0.0_DP .OR. A%Mineral(k)%OldVolumeFraction>1.0_DP .OR. &
          A%Mineral(k)%MolarVolume<=0.0_DP) RETURN
    END DO
    DO k=1,nr
      ASSOCIATE(M=>A%Mechanism(k))
        IF (M%MineralIndex<1 .OR. M%MineralIndex>nm .OR. M%EquilibriumIndex<1 .OR. M%EquilibriumIndex>nk) RETURN
        IF (.NOT.ALL(IEEE_IS_FINITE([M%BaseArea,M%WettingExponent,M%SupplyLimit, &
             M%DeltaHRef,M%DeltaCp,M%UndersaturatedArea]))) RETURN
        IF (MIN(M%BaseArea,M%WettingExponent,M%SupplyLimit,M%UndersaturatedArea)<0.0_DP) RETURN
      END ASSOCIATE
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE EvaluateCellReactions(A,C,dtSec,R,ierr,BuildDerivatives,UseOptimizedDerivatives)
    TYPE(CellReactionData), INTENT(IN) :: A
    TYPE(CellChemistryResult), INTENT(IN) :: C
    REAL(DP), INTENT(IN) :: dtSec
    TYPE(CellReactionResult), INTENT(OUT) :: R
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: BuildDerivatives
    ! General scalar derivative path retained for regression.
    LOGICAL, OPTIONAL, INTENT(IN) :: UseOptimizedDerivatives
    TYPE(MineralRateResult) :: rate
    INTEGER :: nc,neq,nr,nm,nk,k,j,m,lk,ng,allocError
    INTEGER(I4B) :: ilim
    REAL(DP) :: T,Sw,dT,dSw,dArea,dOmega,pref,dPref,newVF,dVF,heatCp,volumeScale
    REAL(DP) :: supply,supplySlope,dSupply
    INTEGER, PARAMETER :: colT=1,colSw=2,colArea=3,colOmega=4,colPref=5,colRate=6,colSupply=7
    REAL(DP), ALLOCATABLE :: directionWork(:,:)
    REAL(DP), ALLOCATABLE :: raw(:),dRaw(:),limited(:),dLimited(:),zero(:),unused(:)
    INTEGER, ALLOCATABLE :: idx(:)
    LOGICAL :: depleted,derivatives,optimized,powerOnly,emptyFactors,supplyAvailable,implicitSupply
    LOGICAL :: dissolutionSupply
    ierr=CellReactionsInvalidInput
    R%FailedKernel='reaction data or cell not ready'
    derivatives=.TRUE.
    IF (PRESENT(BuildDerivatives)) derivatives=BuildDerivatives
    optimized=derivatives
    IF (PRESENT(UseOptimizedDerivatives)) optimized=derivatives .AND. UseOptimizedDerivatives
    IF (.NOT.ValidReactionData(A,C,dtSec,derivatives)) RETURN
    nc=C%Layout%Isothermal%nComponent
    neq=MERGE(C%Layout%nEquation,0,derivatives)
    nr=SIZE(A%Mechanism)
    nm=SIZE(A%Mineral)
    nk=SIZE(A%Log10K)
    T=C%Energy%TemperatureK
    Sw=1.0_DP-C%Flow%GasSaturation
    ierr=CellReactionsAllocationFailure
    ALLOCATE(R%LnK(nk),R%dLnKdT(nk),R%LnOmega(nr),R%ReactiveArea(nr),R%Prefactor(nr),R%ReactionEnthalpy(nr), &
      R%RawRates(nr),R%Rates(nr),R%dRawRates(nr,neq),R%dRates(nr,neq),R%TrialVolumeFraction(nm), &
      R%dTrialVolumeFraction(nm,neq),R%Depleted(nm),R%SupplyLimited(nr), &
      R%Transfer(nc),R%dTransfer(nc,neq),R%dReactionHeat(neq),zero(nr),unused(nc),STAT=allocError)
    IF (allocError/=0) RETURN
    IF (optimized) THEN
      ALLOCATE(directionWork(neq,MERGE(7,6,ALLOCATED(A%ImplicitSupplyMask))),STAT=allocError)
      IF (allocError/=0) RETURN
      DO j=1,neq
        directionWork(j,colT)=C%EnergyDirection(j)%dTemperatureK
        directionWork(j,colSw)=-C%Direction(j)%dGasSaturation
      END DO
    END IF
    ierr=CellReactionsKernelFailure
    R%FailedKernel='mineral equilibrium constants'
    CALL EvaluateEquilibriumConstants(T,A%UseEquilibriumFit,A%Log10K,A%Fit,EquilibriumMineral,R%LnK,R%dLnKdT,R%KernelError)
    IF (R%KernelError/=ThermochemistryOK) RETURN

    DO k=1,nr
      R%FailedMechanism=k
      ASSOCIATE(Mech=>A%Mechanism(k))
        lk=Mech%EquilibriumIndex
        R%FailedMineral=Mech%MineralIndex
        R%FailedKernel='mineral saturation ratio'
        CALL MineralLogSaturation(A%Stoich(k,:),C%LnPrimaryActivity,R%LnK(lk),R%LnOmega(k),R%KernelError)
        IF (R%KernelError/=ReactionKineticsOK) RETURN
        R%ReactiveArea(k)=Mech%BaseArea*Sw**Mech%WettingExponent
        IF (Mech%UseUndersaturatedArea .AND. R%LnOmega(k)<0.0_DP) THEN
          R%ReactiveArea(k)=Mech%UndersaturatedArea*Sw**Mech%WettingExponent
        END IF
        ! Originally absent secondary minerals may dissolve after an
        ! accepted precipitation step. Test the accepted inventory, not
        ! an initialization-time Boolean alone; keep this branch fixed
        ! during Newton/line search and allow re-nucleation after depletion.
        IF (Mech%ZeroAreaUnlessSupersaturated .AND. R%LnOmega(k)<=0.0_DP .AND. &
            A%Mineral(Mech%MineralIndex)%OldVolumeFraction<=0.0_DP) R%ReactiveArea(k)=0.0_DP
        R%ReactionEnthalpy(k)=Mech%DeltaHRef+Mech%DeltaCp*(T-HeatReferenceTemperature)
        ! Legacy reactionTope skips the kinetic prefactor when surf=0.
        ! Inactive rates and derivatives are exactly zero, including at
        ! the zero-inventory equilibrium branch. Do not evaluate possibly
        ! singular concentration factors or very large affinities here.
        IF (R%ReactiveArea(k)==0.0_DP) THEN
          R%Prefactor(k)=1.0_DP
          R%RawRates(k)=0.0_DP
          R%dRawRates(k,:)=0.0_DP
          R%SupplyLimited(k)=.FALSE.
          CYCLE
        END IF
        R%FailedKernel='mineral kinetic prefactor'
        CALL EvaluateMechanismPrefactor(A,Mech,C,0,R%Prefactor(k),dPref,R%KernelError)
        IF (R%KernelError/=ReactionKineticsOK) RETURN
        supply=Mech%SupplyLimit
        supplyAvailable=Mech%SupplyAvailable
        supplySlope=0.0_DP
        ilim=0
        ! All supported TST affinities have the sign of ln(Omega).
        ! Direction-only laws still enforce their original inactive branch.
        dissolutionSupply=A%ImplicitSupplyBidirectional .AND. R%LnOmega(k)<0.0_DP
        implicitSupply=ALLOCATED(A%ImplicitSupplyMask) .AND. Mech%Law%UseDiffusionLimit .AND. &
            (ANY(Mech%Law%RateType==[RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation]) .OR. &
             (dissolutionSupply .AND. Mech%Law%RateType==RateDissolutionOnly))
        IF (implicitSupply) THEN
          R%FailedKernel='implicit mineral supply'
          IF (derivatives) THEN
            CALL EvaluateMineralSupplyLimit(C%ComponentMolality,A%Stoich(k,:),A%ImplicitSupplyDiffusivity, &
                 A%ImplicitSupplyLength,A%ImplicitSupplyMask,supply,ilim,R%KernelError,Slope=supplySlope, &
                 Reverse=dissolutionSupply)
          ELSE
            CALL EvaluateMineralSupplyLimit(C%ComponentMolality,A%Stoich(k,:),A%ImplicitSupplyDiffusivity, &
                 A%ImplicitSupplyLength,A%ImplicitSupplyMask,supply,ilim,R%KernelError,Reverse=dissolutionSupply)
          END IF
          IF (R%KernelError/=ReactionKineticsOK) RETURN
          supplyAvailable=ilim/=0
        END IF
        R%FailedKernel='mineral rate'
        CALL EvaluateMineralRate(Mech%Law,T,R%LnOmega(k),R%ReactiveArea(k),R%Prefactor(k), &
            supplyAvailable,supply,rate,R%KernelError,DissolutionSupply=dissolutionSupply)
        IF (R%KernelError/=ReactionKineticsOK) RETURN
        R%RawRates(k)=rate%BulkRate
        R%SupplyLimited(k)=rate%SupplyLimited
        IF (optimized) THEN
          ! Same per-direction physics. Cache the value-only prefactor
          ! and batch the final linear chain rule across directions.
          powerOnly=FactorCount(Mech%Monod)==0 .AND. FactorCount(Mech%Inhibit)==0
          emptyFactors=powerOnly .AND. FactorCount(Mech%Power)==0
          directionWork(:,colArea)=0.0_DP
          IF (Mech%WettingExponent>0.0_DP) THEN
            directionWork(:,colArea)=R%ReactiveArea(k)*Mech%WettingExponent*directionWork(:,colSw)/Sw
          END IF
          DO j=1,neq
            R%FailedKernel='mineral affinity derivative'
            CALL MineralLogSaturationDifferential(A%Stoich(k,:),C%dLnPrimaryActivity(:,j), &
                R%dLnKdT(lk)*directionWork(j,colT),directionWork(j,colOmega),R%KernelError)
            IF (R%KernelError/=ReactionKineticsOK) RETURN
            R%FailedKernel='mineral kinetic prefactor derivative'
            IF (emptyFactors) THEN
              directionWork(j,colPref)=0.0_DP
            ELSE IF (powerOnly) THEN
              CALL EvaluateMechanismPrefactor(A,Mech,C,j,pref,directionWork(j,colPref),R%KernelError, &
                  KnownPowerPrefactor=R%Prefactor(k))
              IF (R%KernelError/=ReactionKineticsOK) RETURN
            ELSE
              CALL EvaluateMechanismPrefactor(A,Mech,C,j,pref,directionWork(j,colPref),R%KernelError)
              IF (R%KernelError/=ReactionKineticsOK) RETURN
            END IF
          END DO
          R%FailedKernel='mineral rate derivative'
          IF (implicitSupply .AND. rate%SupplyLimited .AND. ilim/=0) THEN
            directionWork(:,colSupply)=supplySlope*C%dComponentMolality(ilim,:)
            CALL MineralRateDifferentialsLaggedSupply(rate,directionWork(:,colT),directionWork(:,colOmega), &
                directionWork(:,colArea),directionWork(:,colPref),directionWork(:,colRate),R%KernelError, &
                dSupply=directionWork(:,colSupply))
          ELSE
            CALL MineralRateDifferentialsLaggedSupply(rate,directionWork(:,colT),directionWork(:,colOmega), &
                directionWork(:,colArea),directionWork(:,colPref),directionWork(:,colRate),R%KernelError)
          END IF
          IF (R%KernelError/=ReactionKineticsOK) RETURN
          R%dRawRates(k,:)=directionWork(:,colRate)
        ELSE
          DO j=1,neq
            dT=C%EnergyDirection(j)%dTemperatureK
            dSw=-C%Direction(j)%dGasSaturation
            dArea=0.0_DP
            IF (Mech%WettingExponent>0.0_DP) dArea=R%ReactiveArea(k)*Mech%WettingExponent*dSw/Sw
            R%FailedKernel='mineral affinity derivative'
            CALL MineralLogSaturationDifferential(A%Stoich(k,:),C%dLnPrimaryActivity(:,j), &
                 R%dLnKdT(lk)*dT,dOmega,R%KernelError)
            IF (R%KernelError/=ReactionKineticsOK) RETURN
            R%FailedKernel='mineral kinetic prefactor derivative'
            CALL EvaluateMechanismPrefactor(A,Mech,C,j,pref,dPref,R%KernelError)
            IF (R%KernelError/=ReactionKineticsOK) RETURN
            R%FailedKernel='mineral rate derivative'
            dSupply=0.0_DP
            IF (implicitSupply .AND. rate%SupplyLimited .AND. ilim/=0) &
                dSupply=supplySlope*C%dComponentMolality(ilim,j)
            CALL MineralRateDifferential(rate,dT,dOmega,dArea,dPref,dSupply,R%dRawRates(k,j),R%KernelError)
            IF (R%KernelError/=ReactionKineticsOK) RETURN
          END DO
        END IF
      END ASSOCIATE
    END DO

    ! Group by physical mineral, independently of mechanism ordering.
    R%FailedMechanism=0
    R%Rates=R%RawRates
    R%dRates=R%dRawRates
    DO m=1,nm
      R%FailedMineral=m
      R%FailedKernel='grouped mineral depletion'
      idx=PACK([(k,k=1,nr)],A%Mechanism%MineralIndex==m)
      ng=SIZE(idx)
      R%TrialVolumeFraction(m)=A%Mineral(m)%OldVolumeFraction
      R%dTrialVolumeFraction(m,:)=0.0_DP
      R%Depleted(m)=.FALSE.
      IF (ng==0) CYCLE
      ALLOCATE(raw(ng),dRaw(ng),limited(ng),dLimited(ng),STAT=allocError)
      IF (allocError/=0) THEN
        ierr=CellReactionsAllocationFailure
        RETURN
      END IF
      raw=R%RawRates(idx)
      IF (optimized) THEN
        ! Establish the active set and value update ONCE per mineral.
        ! The limiter depends only on raw rates and accepted inventory.
        dRaw=0.0_DP
        CALL LimitMineralDissolution(A%Mineral(m)%OldVolumeFraction,A%Mineral(m)%MolarVolume,dtSec, &
            raw,dRaw,limited,dLimited,newVF,dVF,depleted,R%KernelError)
        IF (R%KernelError/=ReactionKineticsOK) RETURN
        R%Rates(idx)=limited
        R%TrialVolumeFraction(m)=newVF
        R%Depleted(m)=depleted
        IF (.NOT.depleted) THEN
          ! No rate clipping: dRates already equals dRawRates.
          volumeScale=A%Mineral(m)%MolarVolume*dtSec
          IF (ng==1) THEN
            R%dTrialVolumeFraction(m,:)=volumeScale*R%dRawRates(idx(1),:)
          ELSE
            DO j=1,neq
              R%dTrialVolumeFraction(m,j)=volumeScale*SUM(R%dRawRates(idx,j))
            END DO
          END IF
        ELSE
          ! Preserve the full scalar grouped depletion derivative for
          ! the nonsmooth active branch, including mixed pathways.
          DO j=1,neq
            dRaw=R%dRawRates(idx,j)
            CALL LimitMineralDissolution(A%Mineral(m)%OldVolumeFraction,A%Mineral(m)%MolarVolume,dtSec, &
                raw,dRaw,limited,dLimited,newVF,dVF,depleted,R%KernelError)
            IF (R%KernelError/=ReactionKineticsOK) RETURN
            R%dRates(idx,j)=dLimited
            R%dTrialVolumeFraction(m,j)=dVF
          END DO
        END IF
      ELSE
        ! Even without derivatives, run the same physical depletion limiter
        ! once with zero differential rates. Never skip its inventory update.
        DO j=1,MAX(1,neq)
          IF (derivatives) THEN
            dRaw=R%dRawRates(idx,j)
          ELSE
            dRaw=0.0_DP
          END IF
          CALL LimitMineralDissolution(A%Mineral(m)%OldVolumeFraction,A%Mineral(m)%MolarVolume,dtSec, &
               raw,dRaw,limited,dLimited,newVF,dVF,depleted,R%KernelError)
          IF (R%KernelError/=ReactionKineticsOK) RETURN
          ! idx contains unique mechanism indices.
          R%Rates(idx)=limited
          R%TrialVolumeFraction(m)=newVF
          IF (derivatives) THEN
            R%dRates(idx,j)=dLimited
            R%dTrialVolumeFraction(m,j)=dVF
          END IF
          R%Depleted(m)=depleted
        END DO
      END IF
      DEALLOCATE(raw,dRaw,limited,dLimited)
    END DO

    R%FailedMineral=0
    R%FailedKernel='mineral component transfer'
    zero=0.0_DP
    CALL BuildMineralComponentTransfer(A%Stoich,R%Rates,zero,R%Transfer,unused,R%KernelError)
    IF (R%KernelError/=ReactionKineticsOK) RETURN
    IF (optimized) THEN
      ! The preceding value call already validated stoichiometry/rates.
      ! Compute only the derivative transfer, with the same signed MATMUL.
      IF (.NOT.ALL(IEEE_IS_FINITE(R%dRates))) RETURN
      DO j=1,neq
        R%dTransfer(:,j)=-MATMUL(TRANSPOSE(A%Stoich),R%dRates(:,j))
      END DO
    ELSE
      DO j=1,neq
        CALL BuildMineralComponentTransfer(A%Stoich,R%Rates,R%dRates(:,j),unused,R%dTransfer(:,j),R%KernelError)
        IF (R%KernelError/=ReactionKineticsOK) RETURN
      END DO
    END IF
    R%FailedKernel='reaction heat and finite trial'
    R%ReactionHeat=-DOT_PRODUCT(R%ReactionEnthalpy,R%Rates)
    IF (optimized) THEN
      heatCp=DOT_PRODUCT(A%Mechanism%DeltaCp,R%Rates)
      DO j=1,neq
        R%dReactionHeat(j)=-DOT_PRODUCT(R%ReactionEnthalpy,R%dRates(:,j))-heatCp*directionWork(j,colT)
      END DO
    ELSE
      DO j=1,neq
        R%dReactionHeat(j)=-DOT_PRODUCT(R%ReactionEnthalpy,R%dRates(:,j))- &
             DOT_PRODUCT(A%Mechanism%DeltaCp,R%Rates)*C%EnergyDirection(j)%dTemperatureK
      END DO
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE(R%Transfer)) .OR. .NOT.ALL(IEEE_IS_FINITE(R%dTransfer)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(R%TrialVolumeFraction)) .OR. .NOT.ALL(IEEE_IS_FINITE(R%dTrialVolumeFraction)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(R%dRates)) .OR. .NOT.ALL(IEEE_IS_FINITE(R%Rates)) .OR. &
        .NOT.IEEE_IS_FINITE(R%ReactionHeat) .OR. .NOT.ALL(IEEE_IS_FINITE(R%dReactionHeat))) RETURN
    IF (ANY(R%TrialVolumeFraction<0.0_DP) .OR. ANY(R%TrialVolumeFraction>1.0_DP)) RETURN
    R%Ready=.TRUE.
    R%FailedKernel=''
    R%KernelError=0
    ierr=CellReactionsOK
  END SUBROUTINE

  SUBROUTINE AttachCellReactionDerivatives(C,R,ierr)
    ! Install only the mineral source derivatives for the existing Jacobian
    ! builder. Assign (not accumulate), so repeated calls are idempotent.
    ! Caller must use R%Transfer and R%ReactionHeat in the residual at the
    ! SAME current trial state and timestep. No modification on failure.
    TYPE(CellChemistryResult), INTENT(INOUT) :: C
    TYPE(CellReactionResult), INTENT(IN) :: R
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,neq,j
    ierr=CellReactionsInvalidInput
    IF (.NOT.C%Ready .OR. .NOT.R%Ready) RETURN
    nc=C%Layout%Isothermal%nComponent
    neq=C%Layout%nEquation
    IF (.NOT.ALLOCATED(C%Direction) .OR. .NOT.ALLOCATED(C%EnergyDirection) .OR. &
        .NOT.ALLOCATED(R%dTransfer) .OR. .NOT.ALLOCATED(R%dReactionHeat)) RETURN
    IF (SIZE(C%Direction)/=neq .OR. SIZE(C%EnergyDirection)/=neq .OR. &
        ANY(SHAPE(R%dTransfer)/=[nc,neq]) .OR. SIZE(R%dReactionHeat)/=neq) RETURN
    DO j=1,neq
      IF (.NOT.ALLOCATED(C%Direction(j)%dTransfer)) RETURN
      IF (SIZE(C%Direction(j)%dTransfer)/=nc) RETURN
    END DO
    IF (.NOT.ALL(IEEE_IS_FINITE(R%dTransfer)) .OR. .NOT.ALL(IEEE_IS_FINITE(R%dReactionHeat))) RETURN
    DO j=1,neq
      C%Direction(j)%dTransfer=R%dTransfer(:,j)
      C%EnergyDirection(j)%dReactionHeatDensity=R%dReactionHeat(j)
    END DO
    ierr=CellReactionsOK
  END SUBROUTINE
END MODULE MultiphaseCellReactions
