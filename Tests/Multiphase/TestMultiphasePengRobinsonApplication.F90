PROGRAM TestMultiphasePengRobinsonApplication
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  USE GasMixtureEOS, ONLY: GasEOSIdeal,GasEOSPengRobinson,GasPRParameters,GasMixtureProperties, &
       GasMixtureDifferential,EvaluateGasMixtureEOS,EvaluateGasEOSDirectionalDerivative,GasEOSOK
  USE MultiphaseBoundaryConditions, ONLY: PhaseBoundaryFeed,BuildGasPressureBoundaryFeed,BoundaryOK
  USE MultiphaseFlux, ONLY: DarcyPhaseState
  USE InitializeMultiphaseMaterials, ONLY: GasMaterialSpecies,MultiphaseMaterialSpec,MultiphaseMaterialDiagnostic, &
       BuildLegacyMaterialTemplates,MaterialOK
  USE MultiphaseThermochemistry, ONLY: ActivityUnity,EvaluateIAPWS95WaterGas,ThermochemistryOK
  USE InitializeMultiphaseChemistry, ONLY: MultiphaseConditionSeed,InitialChemistryOptions, &
       InitialChemistryDiagnostic,InitializeCellCondition,InitChemistryOK
  USE MultiphaseThermalJacobian, ONLY: BuildThermalLocalJacobianBlock,ThermalJacobianOK
  USE MultiphaseResidual, ONLY: EvaluateCellResidual,MultiphaseResidualOK
  USE EnergyBalance, ONLY: EvaluateEnergyCellResidual,EnergyBalanceOK
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions,MultiphaseNewtonStatistics, &
       SolveMultiphaseNewton,SolveDenseNewtonStep,MultiphaseNewtonOK
  IMPLICIT NONE

  ! Closed rigid porous cell: pure liquid water and steam; no mass flux,
  ! chemistry sources, mineral reactions or mechanical boundary work.
  ! This is a kernel/Newton regression, not a calibrated steam EOS.
  INTEGER, PARAMETER :: nc=1,neq=5,iw=1,is=4,it=5
  REAL(DP), PARAMETER :: tref=423.15_DP,phi=0.4_DP,mw=0.0180153_DP, &
       vol=1.0_DP,dt=1.0_DP,heat=1.0E7_DP,hvap=38100.0_DP
  REAL(DP), PARAMETER :: cs(neq)=[5.0E5_DP,1.0_DP,1.0_DP,0.1_DP,10.0_DP], &
       rs(neq)=[1.0E4_DP,1.0_DP,1.0_DP,1.0_DP,1.0E7_DP], &
       lower(neq)=[1.0E4_DP,-100.0_DP,-1.0_DP,0.0_DP,400.0_DP], &
       upper(neq)=[2.0E6_DP,0.0_DP,1.0_DP,0.99_DP,450.0_DP], &
       cap(neq)=[2.5E5_DP,2.0_DP,0.1_DP,0.15_DP,10.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: old,c,initial,hot,cooled,virtual
  TYPE(MultiphaseNewtonOptions) :: opt
  TYPE(MultiphaseConditionSeed) :: seed
  TYPE(InitialChemistryOptions) :: initopt
  TYPE(InitialChemistryDiagnostic) :: initdiag
  TYPE(MultiphaseNewtonStatistics) :: stats
  REAL(DP) :: x(neq),x0(neq),v(neq),q,pg,pc,gas0,gash,gasf,r(neq)
  REAL(DP) :: liquid0,liquidh,liquidf,expected,err
  INTEGER(I4B) :: ierr

  a%WaterIndex=iw
  a%ActivityModel=ActivityUnity
  ALLOCATE(a%AqStoich(0,nc),a%AqLog10K(0),a%AqFit(0,5),a%GasStoich(1,nc),a%GasFit(1,5))
  a%GasStoich=1.0_DP
  ! Raw legacy database sign: log10 K for H2O(g) -> H2O(l).
  a%GasLog10K=[-0.6144_DP]
  a%GasFit=0.0_DP
  a%SpeciesWeight=[18.0153_DP]
  a%Charge=[0.0_DP]
  a%IonSize=[0.0_DP]
  a%SpeciesBdot=[0.0_DP]
  a%SaltWeight=[0.0_DP]
  a%WaterSoluteMask=[.FALSE.]
  a%GasMW=[mw]
  a%GasViscosityRef=[1.42E-5_DP]
  a%GasViscosityExponent=[0.7_DP]
  a%GasEnthalpyRef=[hvap]
  a%GasCp=[35.8_DP]
  a%GasConductivity=[0.0288_DP]
  a%GasReferenceTemperature=tref
  a%Porosity=phi
  a%NormalPermeability=1.0E-13_DP
  a%MolecularLiquid=1.0E-9_DP
  a%MolecularGas=5.0E-6_DP
  a%Capillary%ResidualLiquidSaturation=0.0_DP
  a%Capillary%AlphaPerPa=0.1_DP
  a%Capillary%VanGenuchtenN=2.0_DP
  a%LiquidFlow%PressurePa=4.7615872414914146E5_DP
  a%LiquidFlow%TemperatureK=tref
  a%LiquidFlow%MassDensity=917.0_DP
  a%LiquidFlow%DynamicViscosity=1.85E-4_DP
  a%LiquidFlow%IsothermalCompressibility=6.0E-10_DP
  a%LiquidFlow%ThermalExpansion=1.0E-3_DP
  a%LiquidThermal%EnthalpyJkg=0.0_DP
  a%LiquidThermal%HeatCapacityJkgK=4300.0_DP
  a%LiquidThermal%ConductivityWmK=0.68_DP
  a%RockThermal%TemperatureK=tref
  a%RockThermal%DensityKgM3=3000.0_DP
  a%RockThermal%HeatCapacityJkgK=850.0_DP
  a%RockThermal%ConductivityWmK=2.5_DP
  a%RockThermal%InternalEnergyJkg=0.0_DP

  ! Test the actual 93-bar database value separately from the steam curve.
  x=[9.3E6_DP,LOG(a%NeutralIonicStrength),0.0_DP,0.0_DP,tref]
  CALL evaluate(x,virtual)
  CALL require(.NOT.virtual%Phase%HasGas,'high-pressure pure liquid')
  CALL near(1.0E5_DP*EXP(virtual%LnEquilibriumFugacity(1)), &
       1.0E5_DP*10.0_DP**0.6144_DP,1.0E-12_DP,'93-bar database sign and fugacity')
  CALL near(virtual%MobileInventory(1),phi*virtual%Flow%LiquidComponent(1), &
       1.0E-12_DP,'no virtual water-vapor inventory')
  CALL require(virtual%Flow%Gas%RelativePermeability==0.0_DP,'no virtual gas mobility')

  CALL check_eos()
  ! Pressure-dependent water law plus independent PR gas fugacity and energy.
  a%IAPWSWaterGas=1
  a%GasEOSModel=GasEOSPengRobinson
  a%GasPR%CriticalTemperatureK=[647.096_DP]
  a%GasPR%CriticalPressurePa=[22.064E6_DP]
  a%GasPR%AcentricFactor=[0.3443_DP]
  CALL check_responses()
  CALL check_materials()
  CALL evaluate(x,virtual)
  CALL near(EXP(virtual%LnEquilibriumFugacity(1)),4.801243606875_DP,1.0E-9_DP,'93-bar IAPWS fugacity')
  CALL require(virtual%dLnWaterGasKdP>0.0_DP,'positive pressure derivative')
  CALL require(.NOT.virtual%Phase%HasGas,'no actual vapor in high pressure liquid')
  CALL near(virtual%MobileInventory(1),phi*virtual%Flow%LiquidComponent(1), &
       1.0E-12_DP,'no virtual water-vapor inventory with IAPWS')
  CALL check_mixture()

  ! PR vapor fugacity equals IAPWS liquid fugacity, not vapor pressure.
  seed%LnPrimaryMolality=[0.0_DP]
  seed%TemperatureK=tref
  seed%LiquidPressurePa=9.3E6_DP
  seed%GasSaturation=0.5_DP
  seed%IonicStrengthGuess=a%NeutralIonicStrength
  seed%WaterActivityGuess=1.0_DP
  seed%PressureFromBubble=.TRUE.
  initopt%PhaseTolerance=1.0E-11_DP
  CALL InitializeCellCondition(a,seed,initopt,x,initdiag,ierr)
  IF (ierr/=InitChemistryOK) WRITE(*,*) 'Initialization failed:',TRIM(initdiag%FailedStage),ierr,initdiag%KernelError
  CALL require(ierr==InitChemistryOK,'pressure-dependent bubble initialization')
  x0=x
  CALL evaluate(x,initial)
  pg=initial%Flow%Gas%PressureAbsPa
  CALL near(pg,470470.826906_DP,1.0E-8_DP,'IAPWS liquid + PR vapor coexistence pressure')
  CALL equilibrium(initial,x)
  gas0=gas_inventory(initial,x)
  liquid0=liquid_inventory(initial,x)
  CALL near(initial%MobileInventory(1),gas0+liquid0,1.0E-12_DP,'initial total water')
  CALL require(gas0>1.0_DP,'initial actual steam')
  CALL near(gas0,27.54915850001_DP,2.0E-6_DP,'independent initial steam inventory')
  CALL near(initial%Energy%Gas%EnthalpyDensity/initial%Phase%Gas%MolarDensity, &
       hvap+initial%Phase%Gas%ResidualMolarEnthalpyJMol,1.0E-12_DP,'ideal reference plus PR departure enthalpy')
  CALL near(initial%Energy%Gas%InternalEnergyDensity, &
       initial%Phase%Gas%MolarDensity*(hvap+initial%Phase%Gas%ResidualMolarEnthalpyJMol)- &
       initial%Flow%Gas%PressureAbsPa, &
       1.0E-12_DP,'steam internal energy includes pressure-volume term')
  WRITE(*,'(A,F14.6,A,F14.6)') 'Initial P_g (bar): ',pg/1.0E5_DP,' steam mol: ',gas0

  ! Heat a sealed cell with a known external energy input, then remove
  ! exactly that energy. Same inventory, phase and energy kernels and
  ! analytical local Jacobian as production; dense Newton verification.
  opt%ResidualTolerance=1.0E-12_DP
  opt%MaxIterations=40
  old=initial
  q=heat
  CALL advance('evaporation')
  CALL evaluate(x,hot)
  CALL equilibrium(hot,x)
  gash=gas_inventory(hot,x)
  liquidh=liquid_inventory(hot,x)
  CALL require(x(it)>tref+1.0_DP .AND. x(it)<tref+10.0_DP,'positive temperature response')
  CALL require(gash>gas0+0.1_DP,'heating evaporates water')
  CALL near(x(it),427.42063325_DP,2.0E-6_DP,'independent heated temperature')
  CALL near(x(is),0.49802214_DP,2.0E-6_DP,'independent heated saturation')
  CALL near(gash,30.4911382118_DP,2.0E-6_DP,'independent heated steam inventory')
  CALL require(liquidh<liquid0,'liquid water decreases')
  CALL near(liquid0-liquidh,gash-gas0,1.0E-7_DP,'equal and opposite internal transfer')
  CALL near(hot%MobileInventory(1),initial%MobileInventory(1),1.0E-11_DP,'heated water conservation')
  CALL near((hot%EnergyDensity-initial%EnergyDensity)*vol,heat,1.0E-10_DP,'heated energy conservation')
  WRITE(*,'(A,F14.6,A,F14.6,A,F14.6)') 'Heated temperature (K): ',x(it), &
       ' S_g: ',x(is),' steam mol: ',gash

  ! Isolated hold: q=0 must not generate spurious mass or energy.
  old=hot
  q=0.0_DP
  v=x
  CALL advance('adiabatic hold')
  CALL require(MAXVAL(ABS((x-v)/cs))<1.0E-10_DP,'stationary closed state unchanged')

  old=hot
  q=-heat
  CALL advance('condensation')
  CALL evaluate(x,cooled)
  CALL equilibrium(cooled,x)
  gasf=gas_inventory(cooled,x)
  liquidf=liquid_inventory(cooled,x)
  CALL require(gasf<gash-0.1_DP,'cooling condenses steam')
  CALL require(liquidf>liquidh,'liquid water restored')
  CALL near(liquidf-liquidh,gash-gasf,1.0E-7_DP,'condensation transfer')
  CALL near((cooled%EnergyDensity-hot%EnergyDensity)*vol,-heat,1.0E-10_DP,'cooled energy conservation')
  CALL near(cooled%MobileInventory(1),initial%MobileInventory(1),1.0E-11_DP,'closed-cycle water conservation')
  CALL near(cooled%EnergyDensity,initial%EnergyDensity,1.0E-9_DP,'zero net external heat')
  CALL require(MAXVAL(ABS((x-x0)/cs))<1.0E-8_DP,'cycle returns to initial state')
  WRITE(*,'(A,F14.6,A,F14.6)') 'Cooled temperature (K): ',x(it),' steam mol: ',gasf
  WRITE(*,'(A,ES15.7)') 'Cycle water defect (mol): ',(cooled%MobileInventory(1)-initial%MobileInventory(1))*vol
  WRITE(*,'(A,ES15.7)') 'Cycle energy defect (J): ',(cooled%EnergyDensity-initial%EnergyDensity)*vol
  WRITE(*,'(A)') 'PASS: PR + IAPWS vapor equilibrium and closed-cycle water and energy balances.'

CONTAINS
  SUBROUTINE check_responses()
    TYPE(GasMixtureProperties) :: props,plus,minus
    TYPE(GasMixtureDifferential) :: deriv
    TYPE(GasPRParameters) :: par
    REAL(DP) :: y(2),dy(2),mass(2),l(2),f(2),c(2),p,t,dpdir,dtdir,h
    INTEGER(I4B) :: status
    par%CriticalTemperatureK=[33.145_DP,647.096_DP]
    par%CriticalPressurePa=[1.2964E6_DP,22.064E6_DP]
    par%AcentricFactor=[-0.219_DP,0.3443_DP]
    par%BinaryInteraction=RESHAPE([0.0_DP,0.12_DP,0.12_DP,0.0_DP],[2,2])
    mass=[0.00201588_DP,0.01801528_DP]
    y=[0.95_DP,0.05_DP]
    p=9.3E6_DP; t=423.15_DP
    CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,p,t,y,mass,props,l,f,c,status,PRData=par)
    CALL require(status==GasEOSOK,'PR response state')
    CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,p,t,y,mass,1.0_DP,0.0_DP,[0.0_DP,0.0_DP], &
         deriv,l,f,c,status,PRData=par)
    CALL require(status==GasEOSOK,'PR fixed T derivative')
    CALL relative(props%PRIsothermalCompressibility,deriv%dMolarDensity/props%MolarDensity,1.0E-11_DP,'kappa')
    CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,p,t,y,mass,0.0_DP,1.0_DP,[0.0_DP,0.0_DP], &
         deriv,l,f,c,status,PRData=par)
    CALL require(status==GasEOSOK,'PR fixed P derivative')
    CALL relative(props%PRResidualMolarCpJMolK,deriv%dResidualMolarEnthalpyJMol,1.0E-11_DP,'Cp departure')
    dpdir=2.0E5_DP; dtdir=5.0_DP; dy=[0.02_DP,-0.02_DP]; h=1.0E-4_DP
    CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,p,t,y,mass,dpdir,dtdir,dy,deriv,l,f,c,status,PRData=par)
    CALL require(status==GasEOSOK,'PR directional response derivatives')
    CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,p+h*dpdir,t+h*dtdir,y+h*dy,mass,plus,l,f,c,status,PRData=par)
    CALL require(status==GasEOSOK,'PR response plus')
    CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,p-h*dpdir,t-h*dtdir,y-h*dy,mass,minus,l,f,c,status,PRData=par)
    CALL require(status==GasEOSOK,'PR response minus')
    CALL relative((plus%PRIsothermalCompressibility-minus%PRIsothermalCompressibility)/(2.0_DP*h), &
         deriv%dPRIsothermalCompressibility,1.0E-6_DP,'kappa direction')
    CALL relative((plus%PRResidualMolarCpJMolK-minus%PRResidualMolarCpJMolK)/(2.0_DP*h), &
         deriv%dPRResidualMolarCpJMolK,1.0E-6_DP,'Cp direction')
    WRITE(*,*) 'PASS PR compressibility, departure Cp and their derivatives'
  END SUBROUTINE

  SUBROUTINE check_materials()
    TYPE(GasMaterialSpecies) :: cat(1)
    TYPE(MultiphaseMaterialSpec) :: spec(1)
    TYPE(MultiphaseMaterialDiagnostic) :: diag
    TYPE(CellChemistryData), ALLOCATABLE :: result(:)
    INTEGER(I4B) :: status
    cat(1)%Name='H2O(g)'
    cat(1)%MolarMassGramMol=1000.0_DP*mw
    cat(1)%ViscosityRefPaS=a%GasViscosityRef(1)
    cat(1)%ViscosityExponent=a%GasViscosityExponent(1)
    cat(1)%EnthalpyRefJMol=hvap
    cat(1)%CpJMolK=a%GasCp(1)
    cat(1)%ConductivityWmK=a%GasConductivity(1)
    cat(1)%CriticalTemperatureK=a%GasPR%CriticalTemperatureK(1)
    cat(1)%CriticalPressurePa=a%GasPR%CriticalPressurePa(1)
    cat(1)%AcentricFactor=a%GasPR%AcentricFactor(1)
    cat(1)%UseIAPWS95=.TRUE.
    spec(1)%ReferencePorosity=phi
    spec(1)%ReferenceNormalK=a%NormalPermeability
    spec(1)%UseNormalizedRichards=.FALSE.
    spec(1)%PressureCapillary=a%Capillary
    spec(1)%RockThermal=a%RockThermal
    spec(1)%MolecularLiquid=a%MolecularLiquid
    spec(1)%MolecularGas=a%MolecularGas
    CALL BuildLegacyMaterialTemplates(a,['H2O(g)'],cat,tref,a%LiquidFlow,a%LiquidThermal,917.0_DP,spec,result,diag,status, &
         GasEOSPengRobinson)
    CALL require(status==MaterialOK,'PR material import: '//TRIM(diag%FailedStage))
    CALL require(CompatibleGasEOS(a,result(1)),'PR material mapping')
    cat(1)%CriticalPressurePa=-1.0_DP
    CALL BuildLegacyMaterialTemplates(a,['H2O(g)'],cat,tref,a%LiquidFlow,a%LiquidThermal,917.0_DP,spec,result,diag,status, &
         GasEOSPengRobinson)
    CALL require(status/=MaterialOK,'reject missing critical pressure')
    CALL BuildLegacyMaterialTemplates(a,['H2O(g)'],cat,tref,a%LiquidFlow,a%LiquidThermal,917.0_DP,spec,result,diag,status)
    CALL require(status==MaterialOK,'ideal remains default')
    CALL require(result(1)%GasEOSModel==GasEOSIdeal,'ideal model')
    CALL require(.NOT.CompatibleGasEOS(a,result(1)),'reject incompatible EOS')
    WRITE(*,*) 'PASS PR material selection, default ideal and missing-data guard'
  END SUBROUTINE

  SUBROUTINE check_feed(b)
    TYPE(CellChemistryData), INTENT(IN) :: b
    TYPE(PhaseBoundaryFeed) :: feed
    TYPE(DarcyPhaseState) :: donor
    TYPE(GasMixtureProperties) :: props
    REAL(DP) :: y(2),l(2),f(2),c(2),p
    INTEGER(I4B) :: status
    y=[0.05_DP,0.95_DP]; p=9.3E6_DP
    CALL BuildGasPressureBoundaryFeed(b,p,tref,y,feed,donor,status)
    CALL require(status==BoundaryOK,'PR independent gas boundary')
    CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,p,tref,y,b%GasMW,props,l,f,c,status,PRData=b%GasPR)
    CALL require(status==GasEOSOK,'PR boundary EOS reference')
    CALL relative(feed%GasMolarDensity,props%MolarDensity,1.0E-12_DP,'PR boundary molar density')
    CALL relative(donor%Fluid%IsothermalCompressibility,props%PRIsothermalCompressibility,1.0E-12_DP,'PR boundary kappa')
    CALL relative(feed%EnthalpyDensity,props%MolarDensity*(DOT_PRODUCT(y,b%GasEnthalpyRef)+ &
         props%ResidualMolarEnthalpyJMol),1.0E-12_DP,'PR boundary energy')
    WRITE(*,*) 'PASS PR gas boundary inventory, flow and enthalpy'
  END SUBROUTINE

  SUBROUTINE check_eos()
    ! Independent reference values from the validated full EOS bisection.
    REAL(DP), PARAMETER :: t(5)=[298.15_DP,423.15_DP,573.0_DP,423.15_DP,423.15_DP]
    REAL(DP), PARAMETER :: p(5)=[1.0E5_DP,9.3E6_DP,5.0E7_DP,4.5E5_DP,2.0E7_DP]
    REAL(DP), PARAMETER :: kref(5)=[-3.4523605423283_DP,1.5688749691228_DP,4.4183960122459_DP, &
         1.5195895003874_DP,1.6281181606127_DP]
    REAL(DP) :: k,kt,kp,plus,minus,d1,d2
    INTEGER :: i
    INTEGER(I4B) :: status
    DO i=1,5
      CALL EvaluateIAPWS95WaterGas(t(i),p(i),k,kt,kp,status)
      CALL require(status==ThermochemistryOK,'IAPWS runtime liquid root')
      CALL near(k,kref(i),1.0E-9_DP,'full EOS reference fugacity')
      CALL EvaluateIAPWS95WaterGas(t(i)+0.001_DP,p(i),plus,d1,d2,status)
      CALL require(status==ThermochemistryOK,'positive temperature perturbation')
      CALL EvaluateIAPWS95WaterGas(t(i)-0.001_DP,p(i),minus,d1,d2,status)
      CALL require(status==ThermochemistryOK,'negative temperature perturbation')
      CALL relative((plus-minus)/0.002_DP,kt,2.0E-6_DP,'fixed P temperature derivative')
      CALL EvaluateIAPWS95WaterGas(t(i),p(i)+200.0_DP,plus,d1,d2,status)
      CALL require(status==ThermochemistryOK,'positive pressure perturbation')
      CALL EvaluateIAPWS95WaterGas(t(i),p(i)-200.0_DP,minus,d1,d2,status)
      CALL require(status==ThermochemistryOK,'negative pressure perturbation')
      CALL relative((plus-minus)/400.0_DP,kp,2.0E-6_DP,'fixed T pressure derivative')
    END DO
    CALL EvaluateIAPWS95WaterGas(650.0_DP,9.3E6_DP,k,kt,kp,status)
    CALL require(status/=ThermochemistryOK,'reject unsupported supercritical T')
    CALL EvaluateIAPWS95WaterGas(423.15_DP,0.0_DP,k,kt,kp,status)
    CALL require(status/=ThermochemistryOK,'reject nonpositive Pw')
    WRITE(*,*) 'PASS IAPWS reference fugacities and analytical T/P derivatives'
  END SUBROUTINE

  SUBROUTINE check_mixture()
    TYPE(CellChemistryData) :: b
    TYPE(CellChemistryResult) :: z,zp,zm
    REAL(DP) :: u(6),up(6),um(6),h,fd(6),jac(6,6),rp(6),rm(6),allowance
    REAL(DP), PARAMETER :: steps(6)=[200.0_DP,0.001_DP,0.001_DP,0.001_DP,1.0E-6_DP,0.001_DP]
    INTEGER :: j,k
    INTEGER(I4B) :: status
    b=a
    DEALLOCATE(b%AqStoich,b%AqFit,b%GasStoich,b%GasFit)
    ALLOCATE(b%AqStoich(0,2),b%AqFit(0,5),b%GasStoich(2,2),b%GasFit(2,5))
    b%GasStoich=0.0_DP
    b%GasStoich(1,1)=1.0_DP
    b%GasStoich(2,2)=1.0_DP
    b%GasFit=0.0_DP
    b%GasLog10K=[-0.6144_DP,-LOG10(89000.0_DP)]
    b%SpeciesWeight=[18.0153_DP,2.0159_DP]
    b%Charge=[0.0_DP,0.0_DP]
    b%IonSize=[0.0_DP,0.0_DP]
    b%SpeciesBdot=[0.0_DP,0.0_DP]
    b%SaltWeight=[0.0_DP,0.0_DP]
    b%WaterSoluteMask=[.FALSE.,.TRUE.]
    b%GasMW=[0.0180153_DP,0.0020159_DP]
    b%GasViscosityRef=[1.42E-5_DP,1.12E-5_DP]
    b%GasViscosityExponent=[0.7_DP,0.7_DP]
    b%GasEnthalpyRef=[38100.0_DP,0.0_DP]
    b%GasCp=[35.8_DP,29.0_DP]
    b%GasConductivity=[0.0288_DP,0.22_DP]
    b%GasPR%CriticalTemperatureK=[647.096_DP,33.145_DP]
    b%GasPR%CriticalPressurePa=[22.064E6_DP,1.2964E6_DP]
    b%GasPR%AcentricFactor=[0.3443_DP,-0.219_DP]
    b%GasPR%BinaryInteraction=RESHAPE([0.0_DP,0.12_DP,0.12_DP,0.0_DP],[2,2])
    CALL check_feed(b)
    ! Two phase branch, pressure only enters the water constant.
    u=[9.3E6_DP,LOG(1.0E-3_DP),LOG(b%NeutralIonicStrength), &
       LOG(1.0_DP-0.017_DP*1.0E-3_DP),0.25_DP,tref]
    CALL EvaluateCellChemistry(b,u,z,status)
    CALL require(status==CellChemistryOK,'mixed gas IAPWS state')
    CALL near(z%LnGasK(2),LOG(89000.0_DP),1.0E-12_DP,'H2 database unchanged')
    CALL near(EXP(z%LnEquilibriumFugacity(1)),4.801243606875_DP*EXP(u(4)), &
         1.0E-9_DP,'water activity separate from pure water K')
    CALL BuildThermalLocalJacobianBlock(z%Layout,z%Flow,z%Direction,z%Energy,z%EnergyDirection, &
         1.0_DP,1.0_DP,jac,status)
    CALL require(status==ThermalJacobianOK,'mixed cell analytical Jacobian')
    DO j=1,6
      h=steps(j)
      up=u
      um=u
      up(j)=up(j)+h
      um(j)=um(j)-h
      CALL EvaluateCellChemistry(b,up,zp,status,BuildDerivatives=.FALSE.)
      CALL require(status==CellChemistryOK,'mixed residual plus perturbation')
      CALL EvaluateCellChemistry(b,um,zm,status,BuildDerivatives=.FALSE.)
      CALL require(status==CellChemistryOK,'mixed residual minus perturbation')
      rp(:2)=zp%MobileInventory
      rm(:2)=zm%MobileInventory
      rp(3:4)=zp%Closure%Residual
      rm(3:4)=zm%Closure%Residual
      rp(5)=zp%Phase%ConstraintResidual
      rm(5)=zm%Phase%ConstraintResidual
      rp(6)=zp%EnergyDensity
      rm(6)=zm%EnergyDensity
      fd=(rp-rm)/(2.0_DP*h)
      ! Allow the subtraction error of the actual inventory being
      ! differenced, rather than scaling every row by the water inventory.
      DO k=1,6
        allowance=MAX(5.0E-4_DP*ABS(jac(k,j))*h, &
             100.0_DP*EPSILON(1.0_DP)*MAX(ABS(rp(k)),ABS(rm(k)),1.0_DP))
        IF (ABS(fd(k)-jac(k,j))*h>allowance) THEN
          WRITE(*,*) 'Jacobian row/column, numerical, analytical:',k,j,fd(k),jac(k,j)
          CALL require(.FALSE.,'mixed cell mass/energy/phase Jacobian')
        END IF
      END DO
      IF (j==1 .OR. j==6) THEN
        CALL relative((zp%Flow%Gas%Fluid%IsothermalCompressibility-zm%Flow%Gas%Fluid%IsothermalCompressibility)/ &
             (2.0_DP*h),z%Direction(j)%dGas%Fluid%dIsothermalCompressibility,3.0E-4_DP,'compressibility derivative')
        CALL relative((zp%Energy%Gas%SpecificHeatCapacityCp-zm%Energy%Gas%SpecificHeatCapacityCp)/(2.0_DP*h), &
             z%EnergyDirection(j)%Gas%dSpecificHeatCapacityCp,3.0E-4_DP,'gas Cp derivative')
        CALL relative(fd(5),jac(5,j),2.0E-5_DP,'pressure or temperature phase row')
        DO k=1,2
          CALL relative((zp%Flow%GasMoleFraction(k)-zm%Flow%GasMoleFraction(k))/(2.0_DP*h), &
               z%Direction(j)%dGasMoleFraction(k),2.0E-5_DP,'mixed phase fraction derivative')
        END DO
      END IF
    END DO
    ! Inactive phase: candidate gas composition still evaluated, but not
    ! stored. The phase row stays on the existing saturation branch.
    u(2)=LOG(0.0005_DP)
    u(5)=0.0_DP
    CALL EvaluateCellChemistry(b,u,z,status)
    CALL require(status==CellChemistryOK .AND. .NOT.z%Phase%HasGas,'mixed virtual gas state')
    CALL require(z%Direction(1)%dPhaseResidual==0.0_DP,'inactive phase pressure derivative')
    CALL near(z%MobileInventory(1),b%Porosity*z%Flow%LiquidComponent(1),1.0E-12_DP,'no virtual gas storage')
    b%IAPWSWaterGas=0
    CALL EvaluateCellChemistry(b,u,z,status,ReuseStorage=.TRUE.)
    CALL require(status==CellChemistryOK,'legacy path restored')
    CALL require(z%dLnWaterGasKdP==0.0_DP,'no stale override pressure derivative')
    CALL near(z%LnGasK(1),0.6144_DP*LOG(10.0_DP),1.0E-12_DP,'legacy water DB unchanged')
    b%IAPWSWaterGas=2
    CALL EvaluateCellChemistry(b,u,z,status)
    CALL require(status/=CellChemistryOK,'reject water override on H2 gas stoichiometry')
    WRITE(*,*) 'PASS mixed gas and aqueous activity, phase Jacobian, virtual phase and override guards'
  END SUBROUTINE

  SUBROUTINE relative(value,target,tol,label)
    REAL(DP), INTENT(IN) :: value,target,tol
    CHARACTER(*), INTENT(IN) :: label
    IF (ABS(value-target)>tol*MAX(ABS(value),ABS(target),1.0E-20_DP)) THEN
      WRITE(*,*) 'Actual and expected:',value,target
      CALL require(.FALSE.,label)
    END IF
  END SUBROUTINE

  SUBROUTINE evaluate(w,z)
    REAL(DP), INTENT(IN) :: w(:)
    TYPE(CellChemistryResult), INTENT(OUT) :: z
    INTEGER(I4B) :: status
    CALL EvaluateCellChemistry(a,w,z,status)
    IF (status/=CellChemistryOK) THEN
      WRITE(*,*) 'Cell kernel: ',TRIM(z%FailedKernel),' status=',status,z%KernelError
      ERROR STOP 1
    END IF
    CALL require(z%Ready,'evaluated complete state')
  END SUBROUTINE

  SUBROUTINE residual(w,res,status)
    REAL(DP), INTENT(IN) :: w(:)
    REAL(DP), INTENT(OUT) :: res(:)
    INTEGER(I4B), INTENT(OUT) :: status
    CALL EvaluateCellChemistry(a,w,c,status)
    IF (status/=CellChemistryOK) RETURN
    CALL EvaluateCellResidual(vol,dt,c%MobileInventory,old%MobileInventory,[0.0_DP], &
         [0.0_DP],[0.0_DP],res(:nc),status)
    IF (status/=MultiphaseResidualOK) RETURN
    res(2:3)=c%Closure%Residual
    res(is)=c%Phase%ConstraintResidual
    CALL EvaluateEnergyCellResidual(vol,dt,c%EnergyDensity,old%EnergyDensity, &
         0.0_DP,0.0_DP,q/dt,res(it),status)
  END SUBROUTINE

  SUBROUTINE linear(w,scaled,rows,cols,d,status)
    REAL(DP), INTENT(IN) :: w(:),scaled(:),rows(:),cols(:)
    REAL(DP), INTENT(OUT) :: d(:)
    INTEGER(I4B), INTENT(OUT) :: status
    REAL(DP) :: jac(neq,neq)
    TYPE(CellChemistryResult) :: jacstate
    CALL EvaluateCellChemistry(a,w,jacstate,status)
    IF (status/=CellChemistryOK) RETURN
    CALL BuildThermalLocalJacobianBlock(jacstate%Layout,jacstate%Flow,jacstate%Direction, &
        jacstate%Energy,jacstate%EnergyDirection,vol,dt,jac,status)
    IF (status/=ThermalJacobianOK) RETURN
    CALL SolveDenseNewtonStep(jac,scaled,rows,cols,d,status)
  END SUBROUTINE

  SUBROUTINE advance(label)
    CHARACTER(*), INTENT(IN) :: label
    CALL SolveMultiphaseNewton(x,rs,cs,lower,upper,cap,opt,residual,linear,stats,ierr)
    WRITE(*,'(A,A,A,I0,A,ES14.6)') 'Step ',label,': Newton=',stats%Iterations, &
       ' residual=',stats%FinalScaledResidual
    CALL require(ierr==MultiphaseNewtonOK,'Newton '//label)
    CALL residual(x,r,ierr)
    CALL require(ierr==0 .AND. MAXVAL(ABS(r/rs))<1.0E-11_DP,'physical residual '//label)
  END SUBROUTINE

  SUBROUTINE equilibrium(z,w)
    TYPE(CellChemistryResult), INTENT(IN) :: z
    REAL(DP), INTENT(IN) :: w(:)
    REAL(DP) :: pfit
    CALL require(w(is)>0.0_DP .AND. z%Phase%HasGas,'two-phase state')
    pfit=1.0E5_DP*EXP(z%LnEquilibriumFugacity(1))
    CALL near(z%EOSFugacityPa(1),pfit,1.0E-10_DP,'PR vapor fugacity equilibrium')
    CALL near(z%Flow%GasMoleFraction(1),1.0_DP,1.0E-12_DP,'pure vapor mole fraction')
    CALL near(z%Flow%GasComponent(1),z%GasSpeciesMolM3(1),1.0E-12_DP,'gas water component mapping')
    CALL near(EXP(z%LnPrimaryActivity(1)),1.0_DP,1.0E-12_DP,'pure water activity')
  END SUBROUTINE

  REAL(DP) FUNCTION gas_inventory(z,w)
    TYPE(CellChemistryResult), INTENT(IN) :: z
    REAL(DP), INTENT(IN) :: w(:)
    gas_inventory=vol*phi*w(is)*z%GasSpeciesMolM3(1)
  END FUNCTION

  REAL(DP) FUNCTION liquid_inventory(z,w)
    TYPE(CellChemistryResult), INTENT(IN) :: z
    REAL(DP), INTENT(IN) :: w(:)
    liquid_inventory=vol*phi*(1.0_DP-w(is))*z%Flow%Liquid%Fluid%MassDensity/mw
  END FUNCTION

  SUBROUTINE near(value,target,tol,label)
    REAL(DP), INTENT(IN) :: value,target,tol
    CHARACTER(*), INTENT(IN) :: label
    IF (ABS(value-target)>tol*MAX(1.0_DP,ABS(target))) THEN
      WRITE(*,*) 'Actual and expected: ',value,target
      CALL require(.FALSE.,label)
    END IF
  END SUBROUTINE

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label
      ERROR STOP 2
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphasePengRobinsonApplication
