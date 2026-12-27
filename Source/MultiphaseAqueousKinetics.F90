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

MODULE MultiphaseAqueousKinetics
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult
  USE MultiphaseCellReactions, ONLY: CellReactionResult
  USE MultiphaseReactionKinetics, ONLY: EvaluateKineticPrefactor,ReactionKineticsOK, &
       KineticReferenceTemperatureK,KineticGasConstantKcal
  USE MultiphaseThermochemistry, ONLY: EvaluateEquilibriumConstants,EquilibriumMineral,ThermochemistryOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Cell adapter for legacy reactkin/jacrkin, separate from mineral rates.
  ! Aqueous reaction convention (legacy mukin/raq_tot):
  !   Q_i = +sum(mukin(ir,i)*bulk_rate(ir))
  !   residual contribution = -cell_volume*Q_i
  ! Rate type 1: 1-exp(lnIAP-lnK), power-law prefactors.
  ! Rate types 3 and 4: unit affinity, power-law prefactors (legacy).
  ! Rate type 2: unit affinity, signed Monod/inhibition prefactor.
  ! Rate type 8: 1-exp(lnIAP-lnK-BQ/(R*T)), signed Monod/inhibition,
  !   with explicitly supplied lagged biomass in mol/m3 bulk.
  ! Legacy direction_kin < 0 -> positive rate for types 2 and 8;
  !   direction_kin >= 0 -> negative rate.
  !
  ! Ordinary rate25 units: mol reaction/(kg WATER s).
  ! Biomass rate25 units: mol reaction/(mol biomass s).
  ! Convert legacy internal per-year rates ONCE at the mapping boundary.
  ! Use current phi*Sw*WaterBasis [kg water/m3 bulk] in the new backward-
  ! Euler residual, not the old/new saturation average from AssembleGlobal.
  ! Differentiate this entire conversion, including compressibility,
  ! water mass fraction, saturation and temperature. Biomass-normalized
  ! rates directly use mol biomass/m3 bulk (no second water conversion).
  ! Mineral inhibition uses OLD mineral moles per bulk volume divided by
  ! CURRENT water mass per bulk volume, including denominator derivatives.
  !
  ! Power terms use free-species molality or aqueous component total,
  ! not activity (unlike mineral power terms). Equilibrium affinity uses
  ! primary activities, including ln(a_w) for the water component.
  ! No exchange/surface sorbed inventory yet. If a legacy total includes
  ! sorbed mass, a later mapper must reject or explicitly implement it.
  ! Type 8 here is the NON-isotopic case: common/rare substrate competition
  ! and biomass growth/decay equations are not yet implemented.
  ! The metabolic lag multiplier and biomass amount are supplied from an
  ! accepted or prescribed history; no trial-state history update. Legacy
  ! metabolic-lag branch skips Arrhenius unless explicitly enabled here.
  ! BQ input is J/mol in the same reaction basis as the legacy quotient;
  ! convert kJ/mol and verify any electron-mole basis at the mapper.
  ! Optional temperature-dependent heat uses the sensible-energy convention
  ! of MultiphaseCellReactions; do not double count formation energy.
  ! Fixed porosity/permeability; no independent aqueous mineral inventory.
  ! Unsupported laws must be reported, not replaced with another law.

  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousKineticsOK=0,AqueousKineticsInvalidInput=1
  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousKineticsAllocationFailure=2,AqueousKineticsKernelFailure=3
  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousRateTST=1,AqueousRateMonod=2
  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousRatePower3=3,AqueousRatePower4=4,AqueousRateBiomass=8
  INTEGER(I4B), PARAMETER, PUBLIC :: AqFactorSpeciesMolality=1,AqFactorComponentMolality=2
  INTEGER(I4B), PARAMETER, PUBLIC :: AqFactorMineralMolality=3,AqFactorFixed=4
  REAL(DP), PARAMETER :: GasConstantJ=8.31446261815324_DP

  TYPE, PUBLIC :: AqueousRateFactor
    INTEGER(I4B) :: Coordinate=AqFactorSpeciesMolality,Index=0
    REAL(DP) :: Parameter=0.0_DP ! power exponent, Monod K or inhibition K
    ! For AqFactorMineralMolality, FixedValue = lagged mineral mol/m3 bulk.
    ! For AqFactorFixed, FixedValue has concentration units matching K.
    REAL(DP) :: FixedValue=0.0_DP
  END TYPE

  TYPE, PUBLIC :: AqueousRateMechanism
    REAL(DP) :: Rate25=0.0_DP,ActivationKcalMol=0.0_DP
    TYPE(AqueousRateFactor), ALLOCATABLE :: Power(:)
  END TYPE

  TYPE, PUBLIC :: AqueousKineticReaction
    INTEGER(I4B) :: RateType=AqueousRateTST,Direction=0
    REAL(DP), ALLOCATABLE :: Stoich(:)
    TYPE(AqueousRateMechanism), ALLOCATABLE :: Mechanism(:)
    TYPE(AqueousRateFactor), ALLOCATABLE :: Monod(:),Inhibit(:)
    LOGICAL :: UseEquilibriumFit=.FALSE.
    REAL(DP) :: Log10K=0.0_DP,Fit(5)=0.0_DP,EnergyThresholdJMol=0.0_DP
    REAL(DP) :: BiomassMolPerBulkM3=0.0_DP
    LOGICAL :: UseMetabolicLag=.FALSE.,ArrheniusWithLag=.FALSE.
    REAL(DP) :: MetabolicLagMultiplier=1.0_DP
    REAL(DP) :: DeltaHRef=0.0_DP,DeltaCp=0.0_DP ! J/mol, J/mol/K of positive aqueous rate
  END TYPE

  TYPE, PUBLIC :: AqueousKineticsResult
    LOGICAL :: Ready=.FALSE.
    CHARACTER(64) :: FailedKernel=''
    INTEGER(I4B) :: KernelError=0,FailedReaction=0,FailedMechanism=0
    REAL(DP) :: WaterMassPerBulkM3=0.0_DP,ReactionHeat=0.0_DP
    REAL(DP), ALLOCATABLE :: dWaterMass(:)
    REAL(DP), ALLOCATABLE :: LnOmega(:),Affinity(:),BulkRate(:),dBulkRate(:,:)
    REAL(DP), ALLOCATABLE :: Transfer(:),dTransfer(:,:),dReactionHeat(:)
  END TYPE

  TYPE, PUBLIC :: CombinedCellReactionSources
    LOGICAL :: Ready=.FALSE.
    REAL(DP) :: ReactionHeat=0.0_DP
    REAL(DP), ALLOCATABLE :: Transfer(:),dTransfer(:,:),dReactionHeat(:)
  END TYPE

  PUBLIC :: EvaluateAqueousKinetics,CombineCellReactionSources

CONTAINS

  PURE INTEGER FUNCTION CountFactors(f) RESULT(n)
    TYPE(AqueousRateFactor), ALLOCATABLE, INTENT(IN) :: f(:)
    n=0
    IF (ALLOCATED(f)) n=SIZE(f)
  END FUNCTION

  PURE SUBROUTINE FactorValue(f,c,j,W,dW,LogForm,v,dv,ierr)
    TYPE(AqueousRateFactor), INTENT(IN) :: f
    TYPE(CellChemistryResult), INTENT(IN) :: c
    INTEGER, INTENT(IN) :: j
    REAL(DP), INTENT(IN) :: W,dW
    LOGICAL, INTENT(IN) :: LogForm
    REAL(DP), INTENT(OUT) :: v,dv
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: i
    v=0.0_DP
    dv=0.0_DP
    ierr=AqueousKineticsInvalidInput
    IF (.NOT.IEEE_IS_FINITE(f%Parameter)) RETURN
    i=f%Index
    SELECT CASE(f%Coordinate)
    CASE(AqFactorSpeciesMolality)
      IF (i<1 .OR. i>SIZE(c%SpeciesMolality)) RETURN
      IF (LogForm) THEN
        ! Retain logarithm even for a trace species whose molality underflows.
        v=c%LnSpecies(i)
        IF (j>0) dv=c%dLnSpecies(i,j)
        IF (.NOT.ALL(IEEE_IS_FINITE([v,dv]))) RETURN
        ierr=AqueousKineticsOK
        RETURN
      END IF
      v=c%SpeciesMolality(i)
      IF (j>0) dv=c%dSpeciesMolality(i,j)
    CASE(AqFactorComponentMolality)
      IF (i<1 .OR. i>SIZE(c%ComponentMolality)) RETURN
      v=c%ComponentMolality(i)
      IF (j>0) dv=c%dComponentMolality(i,j)
    CASE(AqFactorMineralMolality)
      IF (.NOT.IEEE_IS_FINITE(f%FixedValue)) RETURN
      IF (f%FixedValue<0.0_DP .OR. W<=0.0_DP) RETURN
      v=f%FixedValue/W
      dv=-v*dW/W
    CASE(AqFactorFixed)
      v=f%FixedValue
    CASE DEFAULT
      RETURN
    END SELECT
    IF (.NOT.ALL(IEEE_IS_FINITE([v,dv]))) RETURN
    IF (v<0.0_DP) RETURN ! Signed component totals cannot be used as concentrations if negative.
    IF (LogForm) THEN
      IF (v<=0.0_DP) RETURN
      dv=dv/v
      v=LOG(v)
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE([v,dv]))) RETURN
    ierr=AqueousKineticsOK
  END SUBROUTINE

  SUBROUTINE Prefactor(Power,Monod,Inhibit,c,j,W,dW,pref,dPref,ierr)
    TYPE(AqueousRateFactor), ALLOCATABLE, INTENT(IN) :: Power(:),Monod(:),Inhibit(:)
    TYPE(CellChemistryResult), INTENT(IN) :: c
    INTEGER, INTENT(IN) :: j
    REAL(DP), INTENT(IN) :: W,dW
    REAL(DP), INTENT(OUT) :: pref,dPref
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: lp(CountFactors(Power)),ex(CountFactors(Power)),dlp(CountFactors(Power))
    REAL(DP) :: mc(CountFactors(Monod)),mk(CountFactors(Monod)),dmc(CountFactors(Monod))
    REAL(DP) :: ic(CountFactors(Inhibit)),ik(CountFactors(Inhibit)),dic(CountFactors(Inhibit))
    INTEGER :: k
    pref=0.0_DP
    dPref=0.0_DP
    DO k=1,SIZE(lp)
      CALL FactorValue(Power(k),c,j,W,dW,.TRUE.,lp(k),dlp(k),ierr)
      IF (ierr/=AqueousKineticsOK) RETURN
      ex(k)=Power(k)%Parameter
    END DO
    DO k=1,SIZE(mc)
      CALL FactorValue(Monod(k),c,j,W,dW,.FALSE.,mc(k),dmc(k),ierr)
      IF (ierr/=AqueousKineticsOK) RETURN
      mk(k)=Monod(k)%Parameter
    END DO
    DO k=1,SIZE(ic)
      CALL FactorValue(Inhibit(k),c,j,W,dW,.FALSE.,ic(k),dic(k),ierr)
      IF (ierr/=AqueousKineticsOK) RETURN
      ik(k)=Inhibit(k)%Parameter
    END DO
    CALL EvaluateKineticPrefactor(lp,ex,dlp,mc,mk,dmc,ic,ik,dic,pref,dPref,ierr)
  END SUBROUTINE

  PURE SUBROUTINE EvaluateAffinity(omega,affinity,dAdOmega,ierr)
    REAL(DP), INTENT(IN) :: omega
    REAL(DP), INTENT(OUT) :: affinity,dAdOmega
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=AqueousKineticsInvalidInput
    affinity=0.0_DP
    dAdOmega=0.0_DP
    IF (.NOT.IEEE_IS_FINITE(omega)) RETURN
    IF (omega>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
    IF (omega<LOG(TINY(1.0_DP))) THEN
      affinity=1.0_DP
    ELSE
      dAdOmega=-EXP(omega)
      IF (ABS(omega)<1.0E-4_DP) THEN
        affinity=-omega*(1.0_DP+omega*(0.5_DP+omega*(1.0_DP/6.0_DP+ &
                 omega*(1.0_DP/24.0_DP+omega/120.0_DP))))
      ELSE
        affinity=1.0_DP+dAdOmega
      END IF
    END IF
    ierr=AqueousKineticsOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidCell(c,derivatives) RESULT(ok)
    TYPE(CellChemistryResult), INTENT(IN) :: c
    LOGICAL, INTENT(IN) :: derivatives
    INTEGER :: nc,neq,ns
    ok=.FALSE.
    IF (.NOT.c%Ready) RETURN
    nc=c%Layout%Isothermal%nComponent
    neq=c%Layout%nEquation
    IF (nc<1 .OR. neq<nc) RETURN
    IF (.NOT.ALLOCATED(c%LnPrimaryActivity) .OR. .NOT.ALLOCATED(c%LnSpecies) .OR. &
        .NOT.ALLOCATED(c%SpeciesMolality) .OR. .NOT.ALLOCATED(c%ComponentMolality)) RETURN
    ns=SIZE(c%LnSpecies)
    IF (ns<nc .OR. SIZE(c%LnPrimaryActivity)/=nc .OR. SIZE(c%ComponentMolality)/=nc .OR. &
        SIZE(c%SpeciesMolality)/=ns) RETURN
    IF (derivatives) THEN
      IF (.NOT.ALLOCATED(c%dLnPrimaryActivity) .OR. .NOT.ALLOCATED(c%dLnSpecies) .OR. &
          .NOT.ALLOCATED(c%dSpeciesMolality) .OR. .NOT.ALLOCATED(c%dComponentMolality) .OR. &
          .NOT.ALLOCATED(c%Direction) .OR. .NOT.ALLOCATED(c%EnergyDirection)) RETURN
      IF (ANY(SHAPE(c%dLnSpecies)/=[ns,neq]) .OR. ANY(SHAPE(c%dSpeciesMolality)/=[ns,neq]) .OR. &
          ANY(SHAPE(c%dComponentMolality)/=[nc,neq]) .OR. ANY(SHAPE(c%dLnPrimaryActivity)/=[nc,neq]) .OR. &
          SIZE(c%Direction)/=neq .OR. SIZE(c%EnergyDirection)/=neq) RETURN
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE([c%Flow%Porosity,c%Flow%GasSaturation,c%Flow%WaterBasis,c%Energy%TemperatureK]))) RETURN
    IF (c%Flow%Porosity<=0.0_DP .OR. c%Flow%Porosity>1.0_DP .OR. c%Flow%GasSaturation<0.0_DP .OR. &
        c%Flow%GasSaturation>=1.0_DP .OR. c%Flow%WaterBasis<=0.0_DP .OR. c%Energy%TemperatureK<=0.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidReaction(a,nc) RESULT(ok)
    TYPE(AqueousKineticReaction), INTENT(IN) :: a
    INTEGER, INTENT(IN) :: nc
    INTEGER :: k
    LOGICAL :: monodLaw
    ok=.FALSE.
    IF (.NOT.ALLOCATED(a%Stoich) .OR. .NOT.ALLOCATED(a%Mechanism)) RETURN
    IF (SIZE(a%Stoich)/=nc .OR. SIZE(a%Mechanism)==0) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(a%Stoich))) RETURN
    IF (.NOT.ANY(a%RateType==[AqueousRateTST,AqueousRateMonod,AqueousRatePower3,AqueousRatePower4,AqueousRateBiomass])) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([a%EnergyThresholdJMol,a%BiomassMolPerBulkM3, &
        a%MetabolicLagMultiplier,a%DeltaHRef,a%DeltaCp]))) RETURN
    IF (a%BiomassMolPerBulkM3<0.0_DP .OR. &
        a%MetabolicLagMultiplier<0.0_DP .OR. a%MetabolicLagMultiplier>1.0_DP) RETURN
    IF (a%RateType/=AqueousRateBiomass) THEN
      IF (a%UseMetabolicLag .OR. a%ArrheniusWithLag .OR. a%BiomassMolPerBulkM3/=0.0_DP .OR. &
          a%EnergyThresholdJMol/=0.0_DP) RETURN
    END IF
    monodLaw=ANY(a%RateType==[AqueousRateMonod,AqueousRateBiomass])
    IF (.NOT.monodLaw) THEN
      IF (CountFactors(a%Monod)>0 .OR. CountFactors(a%Inhibit)>0) RETURN
    END IF
    DO k=1,SIZE(a%Mechanism)
      IF (.NOT.ALL(IEEE_IS_FINITE([a%Mechanism(k)%Rate25,a%Mechanism(k)%ActivationKcalMol]))) RETURN
      IF (a%Mechanism(k)%Rate25<0.0_DP) RETURN
      IF (monodLaw .AND. CountFactors(a%Mechanism(k)%Power)>0) RETURN
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE EvaluateAqueousKinetics(a,c,r,ierr,BuildDerivatives)
    TYPE(AqueousKineticReaction), INTENT(IN) :: a(:)
    TYPE(CellChemistryResult), INTENT(IN) :: c
    TYPE(AqueousKineticsResult), INTENT(OUT) :: r
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: BuildDerivatives
    INTEGER :: nc,neq,nr,i,k,j,allocError
    REAL(DP) :: T,Sw,W,scale,sgn,logk,k25,kval,act,dlkdT,pr,dPr,dAdOmega,enthalpy
    REAL(DP) :: lk(1),dLk(1),fit(1,5),domega,bulk,dBulk,dScale,dTemp
    REAL(DP), ALLOCATABLE :: dAff(:),dPref(:)
    LOGICAL :: hasAffinity,monodLaw,arrhenius,derivatives
    ierr=AqueousKineticsInvalidInput
    r%FailedKernel='cell chemistry state'
    derivatives=.TRUE.
    IF (PRESENT(BuildDerivatives)) derivatives=BuildDerivatives
    IF (.NOT.ValidCell(c,derivatives)) RETURN
    nc=c%Layout%Isothermal%nComponent
    neq=MERGE(c%Layout%nEquation,0,derivatives)
    nr=SIZE(a)
    T=c%Energy%TemperatureK
    Sw=1.0_DP-c%Flow%GasSaturation
    W=c%Flow%Porosity*Sw*c%Flow%WaterBasis
    IF (.NOT.IEEE_IS_FINITE(W) .OR. W<=0.0_DP) RETURN
    r%WaterMassPerBulkM3=W
    ierr=AqueousKineticsAllocationFailure
    ALLOCATE(r%dWaterMass(neq),r%LnOmega(nr),r%Affinity(nr),r%BulkRate(nr),r%dBulkRate(nr,neq), &
        r%Transfer(nc),r%dTransfer(nc,neq),r%dReactionHeat(neq),dAff(neq),dPref(neq),STAT=allocError)
    IF (allocError/=0) RETURN
    r%BulkRate=0.0_DP
    r%dBulkRate=0.0_DP
    r%LnOmega=0.0_DP
    r%Affinity=1.0_DP
    r%Transfer=0.0_DP
    r%dTransfer=0.0_DP
    r%ReactionHeat=0.0_DP
    r%dReactionHeat=0.0_DP
    DO j=1,neq
      ASSOCIATE(d=>c%Direction(j))
        r%dWaterMass(j)=d%dPorosity*Sw*c%Flow%WaterBasis + &
          c%Flow%Porosity*(Sw*d%dWaterBasis-c%Flow%WaterBasis*d%dGasSaturation)
      END ASSOCIATE
    END DO
    ierr=AqueousKineticsKernelFailure

    DO i=1,nr
      r%FailedReaction=i
      r%FailedMechanism=0
      r%FailedKernel='aqueous reaction data'
      IF (.NOT.ValidReaction(a(i),nc)) RETURN
      ASSOCIATE(reac=>a(i))
        hasAffinity=ANY(reac%RateType==[AqueousRateTST,AqueousRateBiomass])
        monodLaw=ANY(reac%RateType==[AqueousRateMonod,AqueousRateBiomass])
        scale=W
        sgn=1.0_DP
        IF (monodLaw .AND. reac%Direction>=0) sgn=-1.0_DP
        IF (reac%RateType==AqueousRateBiomass) THEN
          scale=reac%BiomassMolPerBulkM3
          IF (reac%UseMetabolicLag) scale=scale*reac%MetabolicLagMultiplier
        END IF
        arrhenius=.NOT.(reac%UseMetabolicLag .AND. .NOT.reac%ArrheniusWithLag)
        dAff=0.0_DP
        IF (hasAffinity) THEN
          r%FailedKernel='aqueous kinetic equilibrium constant'
          fit(1,:)=reac%Fit
          ! Positive ln(10)*log10K sign for the kinetic reaction quotient;
          ! EquilibriumMineral is only the existing positive-sign selector.
          CALL EvaluateEquilibriumConstants(T,reac%UseEquilibriumFit,[reac%Log10K],fit, &
             EquilibriumMineral,lk,dLk,r%KernelError)
          IF (r%KernelError/=ThermochemistryOK) RETURN
          r%LnOmega(i)=DOT_PRODUCT(reac%Stoich,c%LnPrimaryActivity)-lk(1)
          IF (reac%RateType==AqueousRateBiomass) r%LnOmega(i)=r%LnOmega(i)-reac%EnergyThresholdJMol/(GasConstantJ*T)
          r%FailedKernel='aqueous kinetic affinity'
          CALL EvaluateAffinity(r%LnOmega(i),r%Affinity(i),dAdOmega,r%KernelError)
          IF (r%KernelError/=AqueousKineticsOK) RETURN
          DO j=1,neq
            dTemp=c%EnergyDirection(j)%dTemperatureK
            domega=DOT_PRODUCT(reac%Stoich,c%dLnPrimaryActivity(:,j))-dLk(1)*dTemp
            IF (reac%RateType==AqueousRateBiomass) domega=domega+reac%EnergyThresholdJMol*dTemp/(GasConstantJ*T**2)
            dAff(j)=dAdOmega*domega
          END DO
        END IF

        DO k=1,SIZE(reac%Mechanism)
          r%FailedMechanism=k
          r%FailedKernel='aqueous kinetic prefactor'
          CALL Prefactor(reac%Mechanism(k)%Power,reac%Monod,reac%Inhibit,c,0,W,0.0_DP,pr,dPr,r%KernelError)
          IF (r%KernelError/=ReactionKineticsOK) RETURN
          DO j=1,neq
            CALL Prefactor(reac%Mechanism(k)%Power,reac%Monod,reac%Inhibit,c,j,W,r%dWaterMass(j), &
                 pr,dPref(j),r%KernelError)
            IF (r%KernelError/=ReactionKineticsOK) RETURN
          END DO

          r%FailedKernel='aqueous Arrhenius coefficient'
          act=0.0_DP
          IF (arrhenius) act=reac%Mechanism(k)%ActivationKcalMol/KineticGasConstantKcal
          dlkdT=act/T**2
          k25=reac%Mechanism(k)%Rate25
          kval=0.0_DP
          IF (k25>0.0_DP) THEN
            logk=LOG(k25)+act*(1.0_DP/KineticReferenceTemperatureK-1.0_DP/T)
            IF (logk>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
            IF (logk>=LOG(TINY(1.0_DP))) kval=EXP(logk)
          END IF

          bulk=scale*sgn*kval*pr*r%Affinity(i)
          r%BulkRate(i)=r%BulkRate(i)+bulk
          DO j=1,neq
            dTemp=c%EnergyDirection(j)%dTemperatureK
            dScale=r%dWaterMass(j)
            IF (reac%RateType==AqueousRateBiomass) dScale=0.0_DP
            dBulk=sgn*kval*(dScale*pr*r%Affinity(i)+scale*( &
                 dPref(j)*r%Affinity(i)+pr*dAff(j)+pr*r%Affinity(i)*dlkdT*dTemp))
            r%dBulkRate(i,j)=r%dBulkRate(i,j)+dBulk
          END DO
        END DO

        r%FailedKernel='aqueous component transfer and reaction heat'
        ! OPPOSITE stoichiometric sign from the mineral precipitation kernel.
        r%Transfer=r%Transfer+reac%Stoich*r%BulkRate(i)
        enthalpy=reac%DeltaHRef+reac%DeltaCp*(T-KineticReferenceTemperatureK)
        r%ReactionHeat=r%ReactionHeat-enthalpy*r%BulkRate(i)
        DO j=1,neq
          r%dTransfer(:,j)=r%dTransfer(:,j)+reac%Stoich*r%dBulkRate(i,j)
          r%dReactionHeat(j)=r%dReactionHeat(j)-enthalpy*r%dBulkRate(i,j)- &
               reac%DeltaCp*c%EnergyDirection(j)%dTemperatureK*r%BulkRate(i)
        END DO
      END ASSOCIATE
    END DO

    r%FailedKernel='finite aqueous rate and derivatives'
    IF (.NOT.ALL(IEEE_IS_FINITE(r%dWaterMass)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%BulkRate)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(r%dBulkRate)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Transfer)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(r%dTransfer)) .OR. .NOT.IEEE_IS_FINITE(r%ReactionHeat) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(r%dReactionHeat))) RETURN
    r%Ready=.TRUE.
    r%FailedKernel=''
    r%KernelError=0
    r%FailedReaction=0
    r%FailedMechanism=0
    ierr=AqueousKineticsOK
  END SUBROUTINE

  SUBROUTINE CombineCellReactionSources(c,m,a,s,ierr,BuildDerivatives)
    ! Call both evaluators at the SAME trial state. Combine their sources
    ! exactly once and install the corresponding Jacobian derivatives.
    ! Do not call the mineral-only attach routine after this operation.
    ! Either family can have a valid zero-reaction result.
    TYPE(CellChemistryResult), INTENT(INOUT) :: c
    TYPE(CellReactionResult), INTENT(IN) :: m
    TYPE(AqueousKineticsResult), INTENT(IN) :: a
    TYPE(CombinedCellReactionSources), INTENT(OUT) :: s
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: BuildDerivatives
    LOGICAL :: derivatives
    INTEGER :: nc,neq,j,allocError
    ierr=AqueousKineticsInvalidInput
    derivatives=.TRUE.
    IF (PRESENT(BuildDerivatives)) derivatives=BuildDerivatives
    IF (.NOT.ValidCell(c,derivatives) .OR. .NOT.m%Ready .OR. .NOT.a%Ready) RETURN
    nc=c%Layout%Isothermal%nComponent
    neq=MERGE(c%Layout%nEquation,0,derivatives)
    IF (.NOT.ALLOCATED(m%Transfer) .OR. .NOT.ALLOCATED(a%Transfer)) RETURN
    IF (SIZE(m%Transfer)/=nc .OR. SIZE(a%Transfer)/=nc) RETURN
    IF (derivatives) THEN
      IF (.NOT.ALLOCATED(m%dTransfer) .OR. .NOT.ALLOCATED(a%dTransfer) .OR. &
          .NOT.ALLOCATED(m%dReactionHeat) .OR. .NOT.ALLOCATED(a%dReactionHeat)) RETURN
      IF (ANY(SHAPE(m%dTransfer)/=[nc,neq]) .OR. ANY(SHAPE(a%dTransfer)/=[nc,neq]) .OR. &
          SIZE(m%dReactionHeat)/=neq .OR. SIZE(a%dReactionHeat)/=neq) RETURN
    END IF
    DO j=1,neq
      IF (.NOT.ALLOCATED(c%Direction(j)%dTransfer)) RETURN
      IF (SIZE(c%Direction(j)%dTransfer)/=nc) RETURN
    END DO
    ierr=AqueousKineticsAllocationFailure
    ALLOCATE(s%Transfer(nc),s%dTransfer(nc,neq),s%dReactionHeat(neq),STAT=allocError)
    IF (allocError/=0) RETURN
    s%Transfer=m%Transfer+a%Transfer
    s%ReactionHeat=m%ReactionHeat+a%ReactionHeat
    IF (derivatives) THEN
      s%dTransfer=m%dTransfer+a%dTransfer
      s%dReactionHeat=m%dReactionHeat+a%dReactionHeat
    END IF
    ierr=AqueousKineticsInvalidInput
    IF (.NOT.ALL(IEEE_IS_FINITE(s%Transfer)) .OR. .NOT.ALL(IEEE_IS_FINITE(s%dTransfer)) .OR. &
        .NOT.IEEE_IS_FINITE(s%ReactionHeat) .OR. .NOT.ALL(IEEE_IS_FINITE(s%dReactionHeat))) RETURN
    ! Assignment rather than increment is intentionally idempotent.
    DO j=1,neq
      c%Direction(j)%dTransfer=s%dTransfer(:,j)
      c%EnergyDirection(j)%dReactionHeatDensity=s%dReactionHeat(j)
    END DO
    s%Ready=.TRUE.
    ierr=AqueousKineticsOK
  END SUBROUTINE
END MODULE MultiphaseAqueousKinetics
