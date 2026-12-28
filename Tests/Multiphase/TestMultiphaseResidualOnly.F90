PROGRAM TestMultiphaseResidualOnly
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions
  USE MultiphaseAqueousKinetics
  USE MultiphaseReactionKinetics, ONLY: RateTST,RateMonod,RateTSTPassivation
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseThermalJacobian, ONLY: BuildThermalLocalJacobianBlock,ThermalJacobianOK
  USE MultiphaseAssembly
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,nr=5,nm=3
  REAL(DP), PARAMETER :: dtSec=12.0_DP,omega0(nr)=[-0.8_DP,0.8_DP,-1.3_DP,0.7_DP,0.6_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellReactionData) :: b,noMinerals
  TYPE(AqueousKineticReaction) :: aq(4),empty(0)
  TYPE(CellChemistryResult) :: c,v,ref
  TYPE(CellReactionResult) :: m,mv,badM,mref
  TYPE(AqueousKineticsResult) :: r,rv,badA,rref
  TYPE(CombinedCellReactionSources) :: s,sv,sref
  REAL(DP) :: x(neq),temp,tref,ln10,omegaAq
  REAL(DP) :: block(neq,neq),blockRef(neq,neq)
  INTEGER :: k,l,mineralIndex,scenario,phase,j
  INTEGER(I4B) :: ierr
  LOGICAL :: sawDepletion

  ! Manufactured database and reference coefficients; only for testing.
  ! Components H+, H2O, CO2(aq), O2(aq); secondary HCO3-, CO3--.
  ! Gas species CO2, H2O vapor, trace O2. Water slot intentionally not 1.
  a%WaterIndex=iw
  a%ActivityModel=ActivityHelgeson
  a%UseEquilibriumFit=.TRUE.
  a%UseDHFit=.TRUE.
  a%AqStoich=TRANSPOSE(RESHAPE([-1.0_DP,1.0_DP,1.0_DP,0.0_DP, &
                               -2.0_DP,1.0_DP,1.0_DP,0.0_DP],[nc,ns]))
  a%GasStoich=TRANSPOSE(RESHAPE([0.0_DP,0.0_DP,1.0_DP,0.0_DP, &
                                0.0_DP,1.0_DP,0.0_DP,0.0_DP, &
                                0.0_DP,0.0_DP,0.0_DP,1.0_DP],[nc,ng]))
  a%AqLog10K=[4.5_DP,8.0_DP]
  a%GasLog10K=[-0.3_DP,0.5_DP,0.5_DP]
  ALLOCATE(a%AqFit(ns,5),a%GasFit(ng,5))
  a%AqFit(1,:)=[0.2_DP,3.0_DP,1.0E-3_DP,30.0_DP,200.0_DP]
  a%AqFit(2,:)=[-0.1_DP,8.5_DP,2.0E-3_DP,-20.0_DP,110.0_DP]
  a%GasFit(1,:)=[0.1_DP,-0.7_DP,3.0E-4_DP,15.0_DP,100.0_DP]
  a%GasFit(2,:)=[0.04_DP,0.5_DP,1.0E-4_DP,5.0_DP,40.0_DP]
  a%GasFit(3,:)=[0.07_DP,0.1_DP,-2.0E-4_DP,-10.0_DP,80.0_DP]
  a%DHFit(1,:)=[0.49_DP,3.0E-4_DP,2.0E-6_DP,-1.0E-9_DP,2.0E-12_DP]
  a%DHFit(2,:)=[0.32_DP,2.0E-4_DP,-1.0E-6_DP,3.0E-9_DP,-1.0E-12_DP]
  a%DHFit(3,:)=[0.045_DP,1.0E-4_DP,1.0E-7_DP,2.0E-10_DP,1.0E-13_DP]
  a%DHConstant=a%DHFit(:,1)
  a%SpeciesWeight=[1.00794_DP,18.01528_DP,44.0095_DP,31.9988_DP,61.0168_DP,60.0089_DP]
  a%Charge=[1.0_DP,0.0_DP,0.0_DP,0.0_DP,-1.0_DP,-2.0_DP]
  a%IonSize=[9.0_DP,0.0_DP,0.0_DP,0.0_DP,4.0_DP,5.0_DP]
  a%SpeciesBdot=[0.04_DP,0.0_DP,0.0_DP,0.0_DP,0.06_DP,0.05_DP]
  a%SaltWeight=[0.5_DP,0.0_DP,0.2_DP,0.1_DP,1.0_DP,1.0_DP]
  a%WaterSoluteMask=[.TRUE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.,.TRUE.]
  a%GasMW=[0.0440095_DP,0.01801528_DP,0.0319988_DP]
  a%GasViscosityRef=[1.48E-5_DP,1.0E-5_DP,2.05E-5_DP]
  a%GasViscosityExponent=[0.8_DP,0.7_DP,0.7_DP]
  a%GasEnthalpyRef=[0.0_DP,44000.0_DP,0.0_DP]
  a%GasCp=[37.0_DP,34.0_DP,29.0_DP]
  a%GasConductivity=[0.018_DP,0.025_DP,0.027_DP]
  a%Porosity=0.27_DP
  a%NormalPermeability=1.0E-13_DP
  a%MolecularLiquid=1.0E-9_DP
  a%MolecularGas=2.0E-5_DP
  a%Capillary%ResidualLiquidSaturation=0.08_DP
  a%Capillary%AlphaPerPa=1.0E-4_DP
  a%Capillary%VanGenuchtenN=1.7_DP
  a%LiquidFlow%MassDensity=999.0_DP
  a%LiquidFlow%DynamicViscosity=9.0E-4_DP
  a%LiquidFlow%IsothermalCompressibility=4.5E-10_DP
  a%LiquidFlow%ThermalExpansion=2.8E-4_DP
  a%LiquidFlow%DensityLogMolalitySlope=0.02_DP
  a%LiquidFlow%ViscosityLogPressureSlope=1.0E-9_DP
  a%LiquidFlow%ViscosityLogTemperatureSlope=-0.015_DP
  a%LiquidFlow%ViscosityLogMolalitySlope=0.12_DP
  a%LiquidThermal%HeatCapacityJkgK=4180.0_DP
  a%LiquidThermal%EnthalpyMolalitySlope=120.0_DP
  a%LiquidThermal%ConductivityWmK=0.6_DP
  a%RockThermal%DensityKgM3=2680.0_DP
  a%RockThermal%HeatCapacityJkgK=850.0_DP
  a%RockThermal%ConductivityWmK=2.5_DP


  x=[-6.0_DP,2.0E5_DP,-3.0_DP,-160.0_DP,LOG(0.12_DP),LOG(0.96_DP),0.2_DP,333.15_DP]
  CALL EvaluateCellChemistry(a,x,c,ierr)
  CALL require(ierr==CellChemistryOK,'reference chemistry')
  tref=x(neq)
  ln10=LOG(10.0_DP)

  ! Two physical minerals, five interleaved mechanisms, and one inert solid.
  ! Manufactured signed component stoichiometry (not real mineral data).
  ! Both mineral families consume H2O on precipitation. Mineral 1 has two
  ! dissolution pathways and a weak precipitation pathway.
  ALLOCATE(b%Mineral(nm),b%Mechanism(nr),b%Stoich(nr,nc),b%Log10K(nr),b%Fit(nr,5))
  b%Mineral(1)=CellMineralInventory(0.03_DP,3.0E-5_DP)
  b%Mineral(2)=CellMineralInventory(0.02_DP,4.0E-5_DP)
  b%Mineral(3)=CellMineralInventory(0.10_DP,5.0E-5_DP)
  b%UseEquilibriumFit=.TRUE.
  b%Log10K=0.0_DP
  temp=x(neq)
  ln10=LOG(10.0_DP)
  DO k=1,nr
    mineralIndex=1+MOD(k+1,2)
    b%Mechanism(k)%MineralIndex=mineralIndex
    IF (mineralIndex==1) THEN
      b%Stoich(k,:)=[-0.5_DP,2.0_DP,1.0_DP,0.0_DP]
      b%Mechanism(k)%DeltaHRef=-35000.0_DP
      b%Mechanism(k)%DeltaCp=25.0_DP
    ELSE
      b%Stoich(k,:)=[0.0_DP,1.0_DP,0.5_DP,0.0_DP]
      b%Mechanism(k)%DeltaHRef=-65000.0_DP
      b%Mechanism(k)%DeltaCp=50.0_DP
    END IF
    ! Explicit equilibrium-row mapping (reordered rows).
    l=nr+1-k
    b%Mechanism(k)%EquilibriumIndex=l
    b%Fit(l,:)=[0.15_DP,0.0_DP,0.001_DP,10.0_DP,100.0_DP]
    b%Fit(l,2)=(DOT_PRODUCT(b%Stoich(k,:),c%LnPrimaryActivity)-omega0(k))/ln10- &
         b%Fit(l,1)*LOG(temp)-b%Fit(l,3)*temp-b%Fit(l,4)/temp-b%Fit(l,5)/temp**2
    b%Mechanism(k)%Law%ActivationKcalMol=10.0_DP
    b%Mechanism(k)%BaseArea=10.0_DP
  END DO
  b%Mechanism(1)%Law%Rate25=4.0E-4_DP
  b%Mechanism(1)%WettingExponent=1.3_DP
  b%Mechanism(1)%Power=[ReactionFactor(FactorActivity,iw,0.5_DP,0.0_DP), &
                        ReactionFactor(FactorComponentMolality,3,0.2_DP,0.0_DP)]
  b%Mechanism(2)%Law%Rate25=1.0E-3_DP
  b%Mechanism(2)%Law%UseDiffusionLimit=.TRUE.
  b%Mechanism(2)%SupplyAvailable=.TRUE.
  b%Mechanism(2)%SupplyLimit=2.0E-4_DP
  b%Mechanism(3)%Law%RateType=RateMonod
  b%Mechanism(3)%Law%Rate25=5.0E-4_DP
  b%Mechanism(3)%WettingExponent=0.7_DP
  b%Mechanism(3)%Monod=[ReactionFactor(FactorSpeciesMolality,3,0.02_DP,0.0_DP)]
  b%Mechanism(3)%Inhibit=[ReactionFactor(FactorSpeciesMolality,5,0.1_DP,0.0_DP)]
  b%Mechanism(4)%Law%RateType=RateTSTPassivation
  b%Mechanism(4)%Law%Rate25=5.0E-4_DP
  b%Mechanism(4)%Power=[ReactionFactor(FactorActivity,5,0.2_DP,0.0_DP)]
  b%Mechanism(4)%Inhibit=[ReactionFactor(FactorOldMineralVolume,1,0.05_DP,0.0_DP)]
  b%Mechanism(5)%Law%Rate25=1.0E-5_DP
  b%Mechanism(5)%BaseArea=5.0_DP

  ! Manufactured kinetic data, not physical reaction thermochemistry.
  ! First rate: reversible TST, two parallel mechanisms; free species and
  ! aqueous TOTAL (not activity) kinetic dependence. Water participates.
  aq(1)%RateType=AqueousRateTST
  aq(1)%Stoich=[1.0_DP,-2.0_DP,0.5_DP,0.0_DP]
  aq(1)%UseEquilibriumFit=.TRUE.
  aq(1)%Fit=[0.15_DP,0.0_DP,0.001_DP,10.0_DP,100.0_DP]
  omegaAq=-0.7_DP
  aq(1)%Fit(2)=(DOT_PRODUCT(aq(1)%Stoich,c%LnPrimaryActivity)-omegaAq)/ln10- &
       aq(1)%Fit(1)*LOG(tref)-aq(1)%Fit(3)*tref-aq(1)%Fit(4)/tref-aq(1)%Fit(5)/tref**2
  ALLOCATE(aq(1)%Mechanism(2))
  aq(1)%Mechanism(1)%Rate25=2.0E-5_DP
  aq(1)%Mechanism(1)%ActivationKcalMol=8.0_DP
  aq(1)%Mechanism(1)%Power=[AqueousRateFactor(AqFactorSpeciesMolality,1,0.25_DP,0.0_DP), &
                           AqueousRateFactor(AqFactorComponentMolality,3,0.3_DP,0.0_DP)]
  aq(1)%Mechanism(2)%Rate25=1.0E-5_DP
  aq(1)%Mechanism(2)%ActivationKcalMol=5.0_DP
  aq(1)%Mechanism(2)%Power=[AqueousRateFactor(AqFactorSpeciesMolality,5,0.2_DP,0.0_DP)]

  ! Simple Monod: direction=0 means negative rate. Mineral inhibition
  ! explicitly uses OLD mineral moles/current kg of water.
  aq(2)%RateType=AqueousRateMonod
  aq(2)%Stoich=[-0.5_DP,1.0_DP,1.0_DP,0.0_DP]
  ALLOCATE(aq(2)%Mechanism(2))
  aq(2)%Mechanism(1)%Rate25=4.0E-5_DP
  aq(2)%Mechanism(1)%ActivationKcalMol=6.0_DP
  aq(2)%Mechanism(2)%Rate25=2.0E-5_DP
  aq(2)%Monod=[AqueousRateFactor(AqFactorSpeciesMolality,3,0.02_DP,0.0_DP)]
  aq(2)%Inhibit=[AqueousRateFactor(AqFactorSpeciesMolality,5,0.2_DP,0.0_DP), &
                 AqueousRateFactor(AqFactorMineralMolality,0,2.0_DP,100.0_DP)]

  ! Types 3 and 4 use unity affinity. Constant type 3 isolates the
  ! water-mass conversion, type 4 includes a trace-species power term.
  aq(3)%RateType=AqueousRatePower3
  aq(3)%Stoich=[0.0_DP,-1.0_DP,1.0_DP,0.0_DP]
  ALLOCATE(aq(3)%Mechanism(1))
  aq(3)%Mechanism(1)%Rate25=2.0E-5_DP
  aq(4)%RateType=AqueousRatePower4
  aq(4)%Stoich=[0.5_DP,-1.0_DP,0.5_DP,0.0_DP]
  ALLOCATE(aq(4)%Mechanism(1))
  aq(4)%Mechanism(1)%Rate25=1.5E-5_DP
  aq(4)%Mechanism(1)%ActivationKcalMol=4.0_DP
  aq(4)%Mechanism(1)%Power=[AqueousRateFactor(AqFactorSpeciesMolality,4,0.01_DP,0.0_DP)]


  DO k=1,SIZE(aq)
    aq(k)%DeltaHRef=-10000.0_DP*k
    aq(k)%DeltaCp=20.0_DP*k
  END DO

  ALLOCATE(noMinerals%Mineral(0),noMinerals%Mechanism(0),noMinerals%Stoich(0,nc), &
           noMinerals%Log10K(0),noMinerals%Fit(0,5))
  sawDepletion=.FALSE.
  DO phase=1,2
    x(nc+3)=0.0_DP
    IF (phase==2) x(nc+3)=0.2_DP
    DO scenario=1,3
      b%Mineral(1)%OldVolumeFraction=0.03_DP
      IF (scenario==2) b%Mineral(1)%OldVolumeFraction=1.0E-7_DP
      CALL EvaluateCellChemistry(a,x,c,ierr)
      CALL require(ierr==CellChemistryOK .AND. c%Ready,'full chemistry')
      CALL EvaluateCellChemistry(a,x,ref,ierr,UseStructuredDirections=.FALSE.)
      CALL require(ierr==CellChemistryOK .AND. ref%Ready,'general directional reference chemistry')
      CALL require(ALL(c%dLnPrimaryActivity==ref%dLnPrimaryActivity),'structured activity derivatives')
      CALL require(ALL(c%dLnGamma==ref%dLnGamma),'structured activity coefficient derivatives')
      CALL require(ALL(c%dLnSpecies==ref%dLnSpecies),'structured log species derivatives')
      CALL require(ALL(c%dSpeciesMolality==ref%dSpeciesMolality),'structured species derivatives')
      CALL require(ALL(c%dComponentMolality==ref%dComponentMolality),'structured component derivatives')
      DO j=1,neq
        ASSOCIATE(d=>c%Direction(j),dr=>ref%Direction(j),e=>c%EnergyDirection(j),er=>ref%EnergyDirection(j))
          CALL require(ALL(d%dGasMoleFraction==dr%dGasMoleFraction),'structured gas composition derivatives')
          CALL require(ALL(d%dGasComponent==dr%dGasComponent),'structured gas component derivatives')
          CALL require(d%dGasMolarDensity==dr%dGasMolarDensity,'structured gas molar density derivative')
          CALL require(d%dPhaseResidual==dr%dPhaseResidual,'structured phase constraint derivative')
          CALL require(ALL([d%dGas%Fluid%dMassDensity,d%dGas%Fluid%dDynamicViscosity, &
              d%dGas%Fluid%dIsothermalCompressibility]==[dr%dGas%Fluid%dMassDensity,dr%dGas%Fluid%dDynamicViscosity, &
              dr%dGas%Fluid%dIsothermalCompressibility]),'structured gas flow derivatives')
          CALL require(ALL([e%Gas%dSpecificEnthalpy,e%Gas%dSpecificInternalEnergy,e%Gas%dSpecificHeatCapacityCp, &
              e%Gas%dEnthalpyDensity,e%Gas%dInternalEnergyDensity,e%Gas%dConductivity]== &
              [er%Gas%dSpecificEnthalpy,er%Gas%dSpecificInternalEnergy,er%Gas%dSpecificHeatCapacityCp, &
              er%Gas%dEnthalpyDensity,er%Gas%dInternalEnergyDensity,er%Gas%dConductivity]),'structured gas thermal derivatives')
          CALL require(ALL([e%Solid%dSpecificInternalEnergy,e%Solid%dInternalEnergyDensity,e%Solid%dHeatCapacityDensity, &
              e%Solid%dConductivity]==[er%Solid%dSpecificInternalEnergy,er%Solid%dInternalEnergyDensity, &
              er%Solid%dHeatCapacityDensity,er%Solid%dConductivity]),'structured rock thermal derivatives')
          CALL require(e%dNormalBulkConductivity==er%dNormalBulkConductivity,'structured conductivity derivative')
        END ASSOCIATE
      END DO
      CALL EvaluateCellChemistry(a,x,v,ierr,BuildDerivatives=.FALSE.)
      CALL require(ierr==CellChemistryOK .AND. v%Ready,'value-only chemistry')
      CALL require(SIZE(v%Direction)==0 .AND. SIZE(v%EnergyDirection)==0,'no Newton directions')
      CALL require(SIZE(v%dLnPrimaryActivity,2)==0 .AND. SIZE(v%dSpeciesMolality,2)==0,'no species derivative columns')
      CALL require(ALL(c%SpeciesMolality==v%SpeciesMolality),'identical species molality')
      CALL require(ALL(c%LnPrimaryActivity==v%LnPrimaryActivity),'identical primary activities')
      CALL require(ALL(c%MobileInventory==v%MobileInventory),'identical mobile component inventory')
      CALL require(ALL(c%Closure%Residual==v%Closure%Residual),'identical chemical closures')
      CALL require(c%Phase%ConstraintResidual==v%Phase%ConstraintResidual,'identical phase constraint')
      CALL require(c%EnergyDensity==v%EnergyDensity,'identical bulk energy')
      CALL require(ALL(c%Flow%LiquidComponent==v%Flow%LiquidComponent),'identical liquid component totals')
      CALL require(ALL(c%Flow%GasComponent==v%Flow%GasComponent),'identical gas component totals')
      IF (scenario==3) THEN
        CALL EvaluateCellReactions(noMinerals,ref,dtSec,mref,ierr)
        CALL require(ierr==CellReactionsOK,'reference mineral evaluation')
        CALL EvaluateAqueousKinetics(empty,ref,rref,ierr)
        CALL require(ierr==AqueousKineticsOK,'reference aqueous evaluation')
        CALL EvaluateCellReactions(noMinerals,c,dtSec,m,ierr)
        CALL require(ierr==CellReactionsOK,'empty full mineral evaluation')
        CALL EvaluateCellReactions(noMinerals,v,dtSec,mv,ierr,BuildDerivatives=.FALSE.)
        CALL require(ierr==CellReactionsOK,'empty value-only mineral evaluation')
        CALL EvaluateAqueousKinetics(empty,c,r,ierr)
        CALL require(ierr==AqueousKineticsOK,'empty full aqueous evaluation')
        CALL EvaluateAqueousKinetics(empty,v,rv,ierr,BuildDerivatives=.FALSE.)
        CALL require(ierr==AqueousKineticsOK,'empty value-only aqueous evaluation')
      ELSE
        CALL EvaluateCellReactions(b,ref,dtSec,mref,ierr)
        CALL require(ierr==CellReactionsOK,'reference mineral evaluation')
        CALL EvaluateAqueousKinetics(aq,ref,rref,ierr)
        CALL require(ierr==AqueousKineticsOK,'reference aqueous evaluation')
        CALL EvaluateCellReactions(b,c,dtSec,m,ierr)
        CALL require(ierr==CellReactionsOK,'full mineral evaluation')
        CALL EvaluateCellReactions(b,v,dtSec,mv,ierr,BuildDerivatives=.FALSE.)
        CALL require(ierr==CellReactionsOK,'value-only mineral evaluation')
        CALL EvaluateAqueousKinetics(aq,c,r,ierr)
        CALL require(ierr==AqueousKineticsOK,'full aqueous evaluation')
        CALL EvaluateAqueousKinetics(aq,v,rv,ierr,BuildDerivatives=.FALSE.)
        CALL require(ierr==AqueousKineticsOK,'value-only aqueous evaluation')
        sawDepletion=sawDepletion .OR. ANY(m%Depleted)
      END IF
      CALL require(ALL(m%RawRates==mv%RawRates) .AND. ALL(m%Rates==mv%Rates),'identical mineral rates')
      CALL require(ALL(m%TrialVolumeFraction==mv%TrialVolumeFraction),'identical mineral volume')
      CALL require(ALL(m%Depleted .EQV. mv%Depleted),'identical depletion flags')
      CALL require(ALL(m%SupplyLimited .EQV. mv%SupplyLimited),'identical supply-limit flags')
      CALL require(ALL(m%Transfer==mv%Transfer) .AND. m%ReactionHeat==mv%ReactionHeat,'identical mineral sources')
      CALL require(ALL(r%BulkRate==rv%BulkRate),'identical aqueous rates')
      CALL require(ALL(r%Transfer==rv%Transfer) .AND. r%ReactionHeat==rv%ReactionHeat,'identical aqueous sources')
      CALL require(SIZE(mv%dTransfer,2)==0 .AND. SIZE(rv%dTransfer,2)==0,'no kinetic derivative columns')
      CALL CombineCellReactionSources(c,m,r,s,ierr)
      CALL require(ierr==AqueousKineticsOK,'full combined sources')
      CALL require(ALL(m%dRawRates==mref%dRawRates) .AND. ALL(m%dRates==mref%dRates), &
          'structured mineral rate derivatives')
      CALL require(ALL(r%dBulkRate==rref%dBulkRate),'structured aqueous kinetic derivatives')
      CALL CombineCellReactionSources(ref,mref,rref,sref,ierr)
      CALL require(ierr==AqueousKineticsOK,'reference combined sources')
      CALL require(ALL(s%dTransfer==sref%dTransfer) .AND. ALL(s%dReactionHeat==sref%dReactionHeat), &
          'structured combined reaction derivatives')
      CALL BuildThermalLocalJacobianBlock(c%Layout,c%Flow,c%Direction,c%Energy,c%EnergyDirection, &
          1.0_DP,dtSec,block,ierr)
      CALL require(ierr==ThermalJacobianOK,'structured local Jacobian')
      CALL BuildThermalLocalJacobianBlock(ref%Layout,ref%Flow,ref%Direction,ref%Energy,ref%EnergyDirection, &
          1.0_DP,dtSec,blockRef,ierr)
      CALL require(ierr==ThermalJacobianOK,'general local Jacobian')
      ! Only the two closure reductions can change floating-point summation order.
      CALL require(ALL(block(:nc,:)==blockRef(:nc,:)) .AND. &
          ALL(block(nc+3:,:)==blockRef(nc+3:,:)),'identical component/phase/energy Jacobian rows')
      CALL require(ALL(ABS(block(nc+1:nc+2,:)-blockRef(nc+1:nc+2,:))<= &
          128.0_DP*EPSILON(1.0_DP)*MAX(1.0_DP,ABS(blockRef(nc+1:nc+2,:)))), &
          'closure Jacobian rows agree to rounding tolerance')
      CALL CombineCellReactionSources(v,mv,rv,sv,ierr,BuildDerivatives=.FALSE.)
      CALL require(ierr==AqueousKineticsOK,'value-only combined sources')
      CALL require(ALL(s%Transfer==sv%Transfer) .AND. s%ReactionHeat==sv%ReactionHeat,'identical combined sources')
      CALL require(SIZE(sv%dTransfer,2)==0,'no combined derivative columns')
      ! Accidental use of a value-only chemistry state for a derivative
      ! evaluation must fail safely, before indexing missing columns.
      CALL EvaluateCellReactions(b,v,dtSec,badM,ierr)
      CALL require(ierr==CellReactionsInvalidInput,'mineral derivative guard')
      CALL EvaluateAqueousKinetics(aq,v,badA,ierr)
      CALL require(ierr==AqueousKineticsInvalidInput,'aqueous derivative guard')
    END DO
  END DO
  CALL require(sawDepletion,'exercise actual mineral depletion')
  CALL testWorkspace()
  WRITE(*,'(A)') 'PASS: structured directions reproduce general cell chemistry, reaction and thermal Jacobian.'
  WRITE(*,'(A)') 'PASS: value-only chemistry, mineral depletion, aqueous kinetics, combined sources, absent gas and empty reactions.'
CONTAINS
  SUBROUTINE testWorkspace()
    TYPE(MultiphaseGrid) :: g,gSmall
    TYPE(MultiphaseAssemblyGraph) :: graph,graphSmall
    TYPE(MultiphaseAcceptedInventory) :: old,oldSmall
    TYPE(MultiphaseAssemblyWorkspace) :: w
    TYPE(MultiphaseAssemblyResult) :: fresh,reused
    REAL(DP) :: state(2*neq),invalid(2*neq),step
    INTEGER :: k,mode
    INTEGER(I4B) :: code
    LOGICAL :: jac
    ALLOCATE(g%Cell(2),g%Face(2),g%Reservoir(1))
    DO k=1,2
      g%Cell(k)%Chemistry=a
      g%Cell(k)%Volume=0.4_DP+0.1_DP*k
    END DO
    g%Cell(1)%Minerals=b
    g%Cell(1)%Aqueous=aq
    g%Cell(2)%Minerals=noMinerals
    g%Cell(2)%Aqueous=empty
    state(:neq)=x
    state(neq+1:)=x
    state(nc+3)=0.0_DP
    state(neq+nc+3)=0.2_DP
    g%Reservoir(1)%Chemistry=a
    g%Reservoir(1)%X=x
    g%Face(1)%Left=1
    g%Face(1)%Right=2
    g%Face(2)%Left=2
    g%Face(2)%Reservoir=1
    g%Face(1)%Geometry=DarcyFaceGeometry(0.2_DP,0.35_DP,0.45_DP,0.0_DP)
    g%Face(2)%Geometry=g%Face(1)%Geometry
    CALL InitializeMultiphaseAssemblyGraph(g,graph,code)
    CALL require(code==AssemblyOK,'workspace test graph')
    CALL CaptureMultiphaseInventory(g,state,old,code)
    CALL require(code==AssemblyOK,'workspace test old inventory')

    ! Two consecutive evaluations per mode actually reuse storage. Next,
    ! exercise mode changes in the SAME workspace and failure recovery,
    ! with a different X, dt, phase state, and reservoir on each trial.
    DO k=1,8
      mode=MOD((k-1)/2,2)
      jac=mode==0
      step=dtSec+REAL(k,DP)
      state(1)=state(1)+0.01_DP
      state(iw)=state(iw)+100.0_DP
      state(neq)=state(neq)+0.1_DP
      state(nc+3)=MERGE(0.0_DP,0.15_DP,MOD(k,2)==0)
      g%Reservoir(1)%X(3)=g%Reservoir(1)%X(3)+0.02_DP
      CALL AssembleMultiphase(g,graph,old,state,step,jac,fresh,code)
      CALL require(code==AssemblyOK,'fresh assembly')
      CALL AssembleMultiphase(g,graph,old,state,step,jac,reused,code,w)
      CALL require(code==AssemblyOK,'reused assembly')
      CALL compareAssembly(fresh,reused,jac)
      IF (k==3 .OR. k==5) THEN
        ! First cell valid, second invalid; cached state is partially
        ! updated on failure, but no successful result may escape.
        invalid=state
        invalid(neq+iw)=-1.0_DP
        CALL AssembleMultiphase(g,graph,old,invalid,step,jac,reused,code,w)
        CALL require(code/=AssemblyOK .AND. .NOT.reused%Ready,'workspace invalid trial rollback')
        CALL AssembleMultiphase(g,graph,old,state,step,jac,reused,code,w)
        CALL require(code==AssemblyOK,'recovered reusable workspace')
        CALL compareAssembly(fresh,reused,jac)
      END IF
    END DO

    ! Change cell/reservoir counts. Old buffers must be released locally.
    gSmall%Cell=g%Cell(:1)
    ALLOCATE(gSmall%Face(0))
    CALL InitializeMultiphaseAssemblyGraph(gSmall,graphSmall,code)
    CALL require(code==AssemblyOK,'resized workspace graph')
    CALL CaptureMultiphaseInventory(gSmall,state(:neq),oldSmall,code)
    CALL require(code==AssemblyOK,'resized workspace old inventory')
    CALL AssembleMultiphase(gSmall,graphSmall,oldSmall,state(:neq),dtSec,.TRUE.,fresh,code)
    CALL require(code==AssemblyOK,'resized fresh assembly')
    CALL AssembleMultiphase(gSmall,graphSmall,oldSmall,state(:neq),dtSec,.TRUE.,reused,code,w)
    CALL require(code==AssemblyOK,'resized reused assembly')
    CALL compareAssembly(fresh,reused,.TRUE.)
    WRITE(*,'(A)') 'PASS: reusable assembly storage, exact residual/Jacobian, mode changes, failure recovery and resizing.'
    CALL testSharedFaceDerivatives(g,graph,old,state)
    CALL testCellThreads(g,graph,old,state)
    CALL testFaceBatches(g,old,state)
  END SUBROUTINE

  SUBROUTINE testSharedFaceDerivatives(g0,graph,old,state0)
    TYPE(MultiphaseGrid), INTENT(IN) :: g0
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: old
    REAL(DP), INTENT(IN) :: state0(:)
    TYPE(MultiphaseGrid) :: g
    TYPE(MultiphaseAssemblyResult) :: shared,separate,threaded
    REAL(DP) :: state(SIZE(state0))
    INTEGER :: option,phase
    INTEGER(I4B) :: code

    g=g0
    state=state0
    ! Nontrace gas components for the multicomponent diffusion test.
    state(4)=-10.0_DP
    state(neq+4)=-9.7_DP
    g%Reservoir(1)%X(4)=-9.5_DP
    ! Manufactured diffusion and enthalpy coefficients, as in the
    ! existing species-diffusion assembly regression.
    g%Diffusion%IncludeActivityGradient=.TRUE.
    g%Diffusion%AqueousD=[9.3E-9_DP,0.0_DP,1.9E-9_DP,2.0E-9_DP,1.18E-9_DP,0.92E-9_DP]
    g%Diffusion%AqueousHRef=[-4000.0_DP,0.0_DP,7000.0_DP,-1000.0_DP,15000.0_DP,25000.0_DP]
    g%Diffusion%AqueousCp=[10.0_DP,75.0_DP,40.0_DP,29.0_DP,60.0_DP,60.0_DP]
    g%Diffusion%AqueousActivationOverR=2200.0_DP
    g%Diffusion%AqueousFormationFactor=1.3_DP
    g%Diffusion%GasBinaryD=RESHAPE([0.0_DP,1.5E-5_DP,2.3E-5_DP, &
         1.5E-5_DP,0.0_DP,2.6E-5_DP,2.3E-5_DP,2.6E-5_DP,0.0_DP],[ng,ng])
    DO option=0,4
      ! scalar diffusion without/with aqueous enthalpy, then species
      ! diffusion in both phases or in either phase on its own.
      g%Diffusion%UseAqueous=option==2 .OR. option==4
      g%Diffusion%UseGas=option==2 .OR. option==3
      IF (ALLOCATED(g%LiquidDiffusionHRef)) DEALLOCATE(g%LiquidDiffusionHRef,g%LiquidDiffusionCp)
      IF (option==1 .OR. option==3) THEN
        g%LiquidDiffusionHRef=[1000.0_DP,2000.0_DP,-3000.0_DP,1000.0_DP]
        g%LiquidDiffusionCp=[10.0_DP,20.0_DP,5.0_DP,3.0_DP]
      END IF
      DO phase=1,2
        state(nc+3)=MERGE(0.0_DP,0.17_DP,phase==1)
        state(iw)=state(neq+iw)+MERGE(2000.0_DP,-2000.0_DP,phase==1)
        state(neq)=state0(neq)+2.0_DP
        CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,shared,code,CellThreads=1,FaceThreads=1)
        CALL require(code==AssemblyOK,'shared face derivatives assembly')
        CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,separate,code,ShareFaceDerivatives=.FALSE.,CellThreads=1,FaceThreads=1)
        CALL require(code==AssemblyOK,'separate face derivatives reference assembly')
        CALL require(ALL(shared%Residual==separate%Residual),'shared face residual exactly unchanged')
        CALL require(ALL(shared%Block==separate%Block),'shared face Jacobian exactly unchanged')
        CALL compareAssembly(shared,separate,.TRUE.)
        CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,threaded,code,CellThreads=2,FaceThreads=2)
        CALL require(code==AssemblyOK,'parallel face derivatives assembly')
!$      CALL require(threaded%FaceThreadsUsed==2,'actual two-thread face team')
        CALL compareAssembly(shared,threaded,.TRUE.)
      END DO
    END DO
    WRITE(*,'(A)') 'PASS: shared Darcy and diffusion derivatives reproduce separate mass/energy Jacobians exactly.'
    WRITE(*,'(A)') 'PASS: parallel face Jacobian agrees exactly for scalar and species diffusion, gas-free and gas-bearing states.'
  END SUBROUTINE

  SUBROUTINE testCellThreads(g0,graph,old,state0)
    TYPE(MultiphaseGrid), INTENT(IN) :: g0
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: old
    REAL(DP), INTENT(IN) :: state0(:)
    TYPE(MultiphaseGrid) :: g
    TYPE(MultiphaseAssemblyResult) :: serial,threaded
    TYPE(MultiphaseAssemblyWorkspace) :: w1,w2
    REAL(DP) :: state(SIZE(state0)),invalid(SIZE(state0))
    INTEGER :: k,mode
    INTEGER(I4B) :: code,code2
    LOGICAL :: jac

    g=g0
    state=state0
    ! Give both cells independent prescribed boundaries as well as
    ! the existing internal/reservoir faces and different minerals.
    ALLOCATE(g%Cell(1)%Boundary(1),g%Cell(2)%Boundary(1))
    g%Cell(1)%Boundary(1)%LiquidRate=-1.0E-8_DP
    g%Cell(1)%Boundary(1)%HeatPower=4.0_DP
    g%Cell(2)%Boundary(1)%FixedTemperature=.TRUE.
    g%Cell(2)%Boundary(1)%TemperatureK=310.0_DP
    g%Cell(2)%Boundary(1)%AreaOverDistance=0.75_DP
    DO k=1,8
      mode=MOD((k-1)/2,2)
      jac=mode==0
      state(1)=state(1)+0.001_DP
      state(nc+3)=MERGE(0.0_DP,0.15_DP,MOD(k,2)==0)
      state(neq)=state(neq)+0.05_DP
      CALL AssembleMultiphase(g,graph,old,state,dtSec,jac,serial,code,w1,CellThreads=1,FaceThreads=1)
      CALL require(code==AssemblyOK .AND. serial%CellThreadsUsed==1,'one-thread assembly')
      CALL AssembleMultiphase(g,graph,old,state,dtSec,jac,threaded,code,w2,CellThreads=2,FaceThreads=1)
      CALL require(code==AssemblyOK,'two-thread assembly')
!$    CALL require(threaded%CellThreadsUsed==2,'actual two-thread team (OpenMP enabled)')
      CALL compareAssembly(serial,threaded,jac)
      IF (k==3 .OR. k==6) THEN
        invalid=state
        ! Both cells fail; deterministic lowest-index diagnostics.
        invalid(iw)=-1.0_DP
        invalid(neq+iw)=-2.0_DP
        CALL AssembleMultiphase(g,graph,old,invalid,dtSec,jac,serial,code,w1,CellThreads=1,FaceThreads=1)
        CALL AssembleMultiphase(g,graph,old,invalid,dtSec,jac,threaded,code2,w2,CellThreads=2,FaceThreads=1)
        CALL require(code/=AssemblyOK .AND. code==code2,'parallel failure code')
        CALL require(.NOT.serial%Ready .AND. .NOT.threaded%Ready,'parallel failure not committed')
        CALL require(serial%FailedCell==1 .AND. threaded%FailedCell==1,'deterministic first failed cell')
        CALL require(serial%KernelError==threaded%KernelError .AND. &
             serial%FailedKernel==threaded%FailedKernel,'parallel failure diagnostic')
        ! Reuse the same two workspaces after invalid states.
        CALL AssembleMultiphase(g,graph,old,state,dtSec,jac,serial,code,w1,CellThreads=1,FaceThreads=1)
        CALL require(code==AssemblyOK,'recovered serial workspace')
        CALL AssembleMultiphase(g,graph,old,state,dtSec,jac,threaded,code,w2,CellThreads=2,FaceThreads=1)
        CALL require(code==AssemblyOK,'recovered threaded workspace')
        CALL compareAssembly(serial,threaded,jac)
      END IF
    END DO
    WRITE(*,'(A)') 'PASS: cell threading, exact one/two-thread residuals and Jacobians, deterministic rollback.'
  END SUBROUTINE

  SUBROUTINE testFaceBatches(g0,old,state)
    TYPE(MultiphaseGrid), INTENT(IN) :: g0
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: old
    REAL(DP), INTENT(IN) :: state(:)
    INTEGER, PARAMETER :: nFaces=515 ! more than the production 512-face batch cap
    TYPE(MultiphaseGrid) :: g
    TYPE(MultiphaseAssemblyGraph) :: graph
    TYPE(MultiphaseAssemblyResult) :: serial,threaded
    TYPE(MultiphaseAssemblyWorkspace) :: w1,w2
    INTEGER :: f
    INTEGER(I4B) :: code,code2
    REAL(DP) :: area513,area515

    g=g0
    DEALLOCATE(g%Face)
    ALLOCATE(g%Face(nFaces))
    DO f=1,nFaces
      ! Intentionally repeated internal faces share the same sparse blocks.
      ! Include fixed reservoirs and reverse orientations to exercise scatter.
      IF (MOD(f,3)==0) THEN
        g%Face(f)=g0%Face(2)
      ELSE
        g%Face(f)=g0%Face(1)
        IF (MOD(f,2)==0) THEN
          g%Face(f)%Left=2
          g%Face(f)%Right=1
        END IF
      END IF
      g%Face(f)%Geometry%Area=g%Face(f)%Geometry%Area/REAL(nFaces,DP)
    END DO
    CALL InitializeMultiphaseAssemblyGraph(g,graph,code)
    CALL require(code==AssemblyOK,'duplicate faces graph')
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,serial,code,w1,CellThreads=1,FaceThreads=1)
    CALL require(code==AssemblyOK .AND. serial%FaceThreadsUsed==1,'original serial face assembly')
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,threaded,code,w2,CellThreads=2,FaceThreads=2)
    CALL require(code==AssemblyOK,'multi-batch parallel face assembly')
!$  CALL require(threaded%FaceThreadsUsed==2,'actual batched face team')
    CALL compareAssembly(serial,threaded,.TRUE.)

    ! Two invalid faces in the second batch: always report the first
    ! failure by global face index. Geometry errors occur after cell work.
    area513=g%Face(513)%Geometry%Area
    area515=g%Face(515)%Geometry%Area
    g%Face(513)%Geometry%Area=-1.0_DP
    g%Face(515)%Geometry%Area=-2.0_DP
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,serial,code,w1,CellThreads=1,FaceThreads=1)
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,threaded,code2,w2,CellThreads=2,FaceThreads=2)
    CALL require(code/=AssemblyOK .AND. code==code2,'parallel face failure code')
    CALL require(.NOT.serial%Ready .AND. .NOT.threaded%Ready,'parallel face failure not accepted')
    CALL require(serial%FailedFace==513 .AND. threaded%FailedFace==513,'deterministic first failed face')
    CALL require(serial%FailedKernel==threaded%FailedKernel .AND. &
         serial%KernelError==threaded%KernelError,'face failure diagnostic')
    g%Face(513)%Geometry%Area=area513
    g%Face(515)%Geometry%Area=area515
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,serial,code,w1,CellThreads=1,FaceThreads=1)
    CALL require(code==AssemblyOK,'recovered serial faces')
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.TRUE.,threaded,code,w2,CellThreads=2,FaceThreads=2)
    CALL require(code==AssemblyOK,'recovered parallel faces')
    CALL compareAssembly(serial,threaded,.TRUE.)
    ! Value-only path stays serial even if face threads are requested.
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.FALSE.,serial,code,w1,CellThreads=1,FaceThreads=1)
    CALL require(code==AssemblyOK,'serial value only')
    CALL AssembleMultiphase(g,graph,old,state,dtSec,.FALSE.,threaded,code,w2,CellThreads=2,FaceThreads=2)
    CALL require(code==AssemblyOK .AND. threaded%FaceThreadsUsed==1,'value-only faces remain serial')
    CALL compareAssembly(serial,threaded,.FALSE.)
    WRITE(*,'(A)') 'PASS: bounded face batches, duplicate CSR scatter, first-face diagnostics and failure recovery.'
  END SUBROUTINE

  SUBROUTINE compareAssembly(fresh,reused,jac)
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: fresh,reused
    LOGICAL, INTENT(IN) :: jac
    INTEGER :: k
    CALL require(fresh%Ready .AND. reused%Ready,'workspace result ready')
    CALL require(fresh%HasJacobian .EQV. reused%HasJacobian,'workspace mode')
    CALL require(ALL(fresh%Residual==reused%Residual),'workspace residual')
    IF (jac) THEN
      CALL require(ALL(fresh%Block==reused%Block),'workspace full sparse Jacobian')
    ELSE
      CALL require(.NOT.ALLOCATED(reused%Block),'workspace residual-only block absence')
    END IF
    CALL require(ALL(fresh%Current%Mobile==reused%Current%Mobile),'workspace mobile inventory')
    CALL require(ALL(fresh%Current%Energy==reused%Current%Energy),'workspace energy inventory')
    CALL require(ALL(fresh%Transfer==reused%Transfer),'workspace component source')
    CALL require(ALL(fresh%ReactionHeat==reused%ReactionHeat),'workspace reaction heat')
    CALL require(ALL(fresh%FaceComponent==reused%FaceComponent),'workspace face component flux')
    CALL require(ALL(fresh%FaceEnergy==reused%FaceEnergy),'workspace face energy flux')
    CALL require(ALL(fresh%BoundaryComponent==reused%BoundaryComponent),'workspace boundary component rate')
    CALL require(ALL(fresh%BoundaryPower==reused%BoundaryPower),'workspace boundary heat rate')
    DO k=1,SIZE(fresh%Minerals)
      CALL require(ALL(fresh%Minerals(k)%VolumeFraction==reused%Minerals(k)%VolumeFraction),'workspace mineral amount')
      CALL require(ALL(fresh%Minerals(k)%Depleted .EQV. reused%Minerals(k)%Depleted),'workspace depletion')
    END DO
  END SUBROUTINE

  SUBROUTINE require(ok,msg)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: msg
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//msg
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseResidualOnly
