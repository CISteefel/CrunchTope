PROGRAM TestThermalProperties
  USE crunchtype, ONLY: DP,I4B
  USE ThermalProperties
  USE FluidProperties, ONLY: LiquidReferenceState,PhaseFlowProperties,LiquidPropertyPartials
  USE GasMixtureEOS, ONLY: GasEOSIdeal,GasEOSPengRobinson,GasEOSOK,GasConstantSI, &
       GasMixtureProperties,GasMixtureDifferential,EvaluateGasMixtureEOS,EvaluateGasEOSDirectionalDerivative
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: ng=5
  REAL(DP), PARAMETER :: pref=1.0E5_DP,tref=298.15_DP,epsFD=1.0E-5_DP
  REAL(DP), PARAMETER :: p=8.0E6_DP,t=423.15_DP,salt=0.20_DP
  REAL(DP), PARAMETER :: pressDir=2.0E6_DP,tempDir=12.0_DP,saltDir=0.30_DP
  ! Molecular order: H2O(g), CO2(g), CH4(g), H2S(g), H2(g).
  ! Illustrative reference data for verification, NOT a database.
  REAL(DP), PARAMETER :: mw(ng)=[0.01801528_DP,0.0440095_DP,0.0160425_DP,0.0340809_DP,0.00201588_DP]
  REAL(DP), PARAMETER :: href(ng)=[44000.0_DP,12000.0_DP,-8000.0_DP,6000.0_DP,1000.0_DP]
  REAL(DP), PARAMETER :: cpGas(ng)=[34.0_DP,38.0_DP,36.0_DP,35.0_DP,29.0_DP]
  REAL(DP), PARAMETER :: kGas(ng)=[0.024_DP,0.017_DP,0.034_DP,0.015_DP,0.180_DP]
  REAL(DP), PARAMETER :: y(ng)=[0.10_DP,0.35_DP,0.25_DP,0.10_DP,0.20_DP]
  REAL(DP), PARAMETER :: ydir(ng)=[0.015_DP,-0.020_DP,0.010_DP,-0.015_DP,0.010_DP]
  REAL(DP), PARAMETER :: gasP=3.0E5_DP,gasPDir=1.0E5_DP
  REAL(DP), PARAMETER :: phi=0.30_DP,sg=0.35_DP,phiDir=0.03_DP,sgDir=0.08_DP
  REAL(DP), PARAMETER :: rockK=2.8_DP,waterK=0.60_DP,mixtureK=0.04_DP
  REAL(DP), PARAMETER :: solidKDir=0.10_DP,waterKDir=-0.03_DP,gasKDir=0.005_DP

  TYPE(LiquidReferenceState) :: flowRef,constFlowRef
  TYPE(LiquidThermalReference) :: thermalRef
  TYPE(PhaseFlowProperties) :: flow,flowWork
  TYPE(LiquidPropertyPartials) :: flowPartials,flowWorkPartials
  TYPE(PhaseThermalProperties) :: props,plus,minus
  TYPE(PhaseThermalDifferential) :: directional
  TYPE(LiquidThermalPartials) :: partials,workPartials
  TYPE(GasMixtureProperties) :: eos
  TYPE(GasMixtureDifferential) :: deos
  TYPE(RockThermalReference) :: rockRef,rockPlusRef,rockMinusRef
  TYPE(RockThermalProperties) :: rock,rockPlus,rockMinus
  TYPE(RockThermalDifferential) :: dRock
  TYPE(EffectiveThermalConductivity) :: effective,kPlus,kMinus
  REAL(DP) :: lnPhi(ng),fugacity(ng),moles(ng),dLnPhi(ng),dFugacity(ng),dMoles(ng)
  REAL(DP) :: pureY(ng),actual,expected,ds
  INTEGER(I4B) :: ierr,model
  REAL(DP) :: maxScaledError

  maxScaledError=0.0_DP
  flowRef%PressurePa=pref
  flowRef%TemperatureK=tref
  flowRef%SaltMolality=0.0_DP
  flowRef%MassDensity=1000.0_DP
  flowRef%IsothermalCompressibility=4.4E-10_DP
  flowRef%ThermalExpansion=3.0E-4_DP
  flowRef%DensityLogMolalitySlope=0.025_DP
  thermalRef%EnthalpyJkg=0.0_DP
  thermalRef%HeatCapacityJkgK=4180.0_DP
  thermalRef%EnthalpyMolalitySlope=8000.0_DP
  thermalRef%ConductivityWmK=waterK

  ! Liquid: pressure work, thermodynamic pressure and temperature
  ! identities, and combined p/T/composition derivative of every field.
  CALL EvaluateLiquidThermalProperties(flowRef,thermalRef,p,t,salt,flow,flowPartials,props,partials,ierr)
  CALL ok(ierr,'liquid base')
  CALL close(props%SpecificEnthalpy-props%SpecificInternalEnergy,p/flow%MassDensity, &
       1.0E-10_DP,'liquid h-u')
  CALL close(props%EnthalpyDensity-props%InternalEnergyDensity,p,1.0E-10_DP,'liquid H-U')
  CALL close(partials%Pressure%dSpecificEnthalpy,(1.0_DP-t*flowRef%ThermalExpansion)/flow%MassDensity, &
       1.0E-12_DP,'liquid dh/dp')
  CALL close(partials%Temperature%dSpecificEnthalpy,props%SpecificHeatCapacityCp,1.0E-12_DP,'liquid dh/dT')
  directional=EvaluateLiquidThermalDifferential(partials,pressDir,tempDir,saltDir)
  CALL close(directional%dEnthalpyDensity-directional%dInternalEnergyDensity,pressDir, &
       1.0E-10_DP,'liquid differential pressure work')
  CALL EvaluateLiquidThermalProperties(flowRef,thermalRef,p+epsFD*pressDir,t+epsFD*tempDir, &
       salt+epsFD*saltDir,flowWork,flowWorkPartials,plus,workPartials,ierr)
  CALL ok(ierr,'liquid plus')
  CALL EvaluateLiquidThermalProperties(flowRef,thermalRef,p-epsFD*pressDir,t-epsFD*tempDir, &
       salt-epsFD*saltDir,flowWork,flowWorkPartials,minus,workPartials,ierr)
  CALL ok(ierr,'liquid minus')
  CALL compare(phase_direction(directional),(phase_values(plus)-phase_values(minus))/(2.0_DP*epsFD), &
       'liquid combined derivative')

  ! Exactly constant density: h changes with pressure, u does not.
  constFlowRef=flowRef
  constFlowRef%IsothermalCompressibility=0.0_DP
  constFlowRef%ThermalExpansion=0.0_DP
  constFlowRef%DensityLogMolalitySlope=0.0_DP
  CALL EvaluateLiquidThermalProperties(constFlowRef,thermalRef,3.0E5_DP,tref,0.0_DP, &
       flow,flowPartials,props,partials,ierr)
  CALL ok(ierr,'constant density limit')
  CALL close(props%SpecificEnthalpy,200.0_DP,1.0E-12_DP,'constant density h')
  CALL close(props%SpecificInternalEnergy,-100.0_DP,1.0E-12_DP,'constant density u')
  CALL close(partials%Pressure%dSpecificInternalEnergy,0.0_DP,1.0E-12_DP,'constant density du/dp')
  CALL close(partials%Pressure%dInternalEnergyDensity,0.0_DP,1.0E-12_DP,'constant density dU/dp')

  ! Reference pressure, nonzero compressibility: zero pressure integral.
  CALL EvaluateLiquidThermalProperties(flowRef,thermalRef,pref,tref,0.0_DP,flow,flowPartials,props,partials,ierr)
  CALL ok(ierr,'liquid reference state')
  CALL close(props%SpecificEnthalpy,0.0_DP,1.0E-12_DP,'reference h')

  ! Gas: use molecular species rather than component totals. Check EOS
  ! consistency, pressure work, reference enthalpy and full directional
  ! derivative through changing composition, pressure and temperature.
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,gasP,t,y,mw,eos,lnPhi,fugacity,moles,ierr)
  CALL check(ierr==GasEOSOK,'gas EOS')
  CALL EvaluateGasEOSDirectionalDerivative(GasEOSIdeal,gasP,t,y,mw,gasPDir,tempDir,ydir, &
       deos,dLnPhi,dFugacity,dMoles,ierr)
  CALL check(ierr==GasEOSOK,'gas EOS derivative')
  CALL EvaluateGasThermalDifferential(GasEOSIdeal,gasP,t,tref,y,mw,href,cpGas,kGas,eos,deos, &
       gasPDir,tempDir,ydir,props,directional,ierr)
  CALL ok(ierr,'gas base and derivative')
  CALL close(props%SpecificEnthalpy,DOT_PRODUCT(y,href+cpGas*(t-tref))/DOT_PRODUCT(y,mw), &
       1.0E-12_DP,'gas mixture enthalpy')
  CALL close(props%SpecificHeatCapacityCp,DOT_PRODUCT(y,cpGas)/DOT_PRODUCT(y,mw), &
       1.0E-12_DP,'gas cp')
  CALL close(props%SpecificEnthalpy-props%SpecificInternalEnergy,GasConstantSI*t/DOT_PRODUCT(y,mw), &
       1.0E-12_DP,'ideal gas h-u')
  CALL close(props%EnthalpyDensity-props%InternalEnergyDensity,gasP,1.0E-12_DP,'gas H-U')
  CALL close(directional%dEnthalpyDensity-directional%dInternalEnergyDensity,gasPDir, &
       1.0E-12_DP,'gas differential pressure work')
  CALL gas_value(gasP+epsFD*gasPDir,t+epsFD*tempDir,y+epsFD*ydir,plus)
  CALL gas_value(gasP-epsFD*gasPDir,t-epsFD*tempDir,y-epsFD*ydir,minus)
  CALL compare(phase_direction(directional),(phase_values(plus)-phase_values(minus))/(2.0_DP*epsFD), &
       'gas combined derivative')

  ! Pure water-vapor latent reference offset: liquid h_ref=0 J/kg at
  ! Tref and pref; vapor h_ref=44 kJ/mol by construction. This tests
  ! consistent reference conversion, not a saturation/boiling calculation.
  pureY=0.0_DP
  pureY(1)=1.0_DP
  CALL gas_value(pref,tref,pureY,props)
  CALL close(props%SpecificEnthalpy*mw(1),href(1),1.0E-12_DP,'water-vapor reference offset')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,gasP,t,y,mw,eos,lnPhi,fugacity,moles,ierr)
  CALL check(ierr==GasEOSOK,'gas EOS repeat')
  CALL EvaluateGasThermalProperties(GasEOSPengRobinson,gasP,t,tref,y,mw,href,cpGas,kGas,eos,props,ierr)
  CALL check(ierr==ThermalPropertiesUnsupported,'reject nonideal without departure enthalpy')
  CALL EvaluateGasThermalProperties(GasEOSIdeal,2.0_DP*gasP,t,tref,y,mw,href,cpGas,kGas,eos,props,ierr)
  CALL check(ierr==ThermalPropertiesInvalidState,'reject inconsistent density')

  ! Rock: per SOLID volume; verify temperature and changing reference
  ! properties, which can later come from a reactive mineral mixture.
  rockRef%TemperatureK=tref
  rockRef%DensityKgM3=2700.0_DP
  rockRef%InternalEnergyJkg=1000.0_DP
  rockRef%HeatCapacityJkgK=850.0_DP
  rockRef%ConductivityWmK=rockK
  CALL EvaluateRockThermalDifferential(rockRef,t,tempDir,15.0_DP,500.0_DP,5.0_DP,solidKDir, &
       rock,dRock,ierr)
  CALL ok(ierr,'rock base and differential')
  CALL close(rock%InternalEnergyDensity,2700.0_DP*(1000.0_DP+850.0_DP*(t-tref)), &
       1.0E-12_DP,'solid energy density')
  CALL close(rock%HeatCapacityDensity,2700.0_DP*850.0_DP,1.0E-12_DP,'solid heat capacity density')
  rockPlusRef=rockRef
  rockMinusRef=rockRef
  rockPlusRef%DensityKgM3=rockRef%DensityKgM3+epsFD*15.0_DP
  rockMinusRef%DensityKgM3=rockRef%DensityKgM3-epsFD*15.0_DP
  rockPlusRef%InternalEnergyJkg=rockRef%InternalEnergyJkg+epsFD*500.0_DP
  rockMinusRef%InternalEnergyJkg=rockRef%InternalEnergyJkg-epsFD*500.0_DP
  rockPlusRef%HeatCapacityJkgK=rockRef%HeatCapacityJkgK+epsFD*5.0_DP
  rockMinusRef%HeatCapacityJkgK=rockRef%HeatCapacityJkgK-epsFD*5.0_DP
  rockPlusRef%ConductivityWmK=rockRef%ConductivityWmK+epsFD*solidKDir
  rockMinusRef%ConductivityWmK=rockRef%ConductivityWmK-epsFD*solidKDir
  CALL EvaluateRockThermalProperties(rockPlusRef,t+epsFD*tempDir,rockPlus,ierr)
  CALL ok(ierr,'rock plus')
  CALL EvaluateRockThermalProperties(rockMinusRef,t-epsFD*tempDir,rockMinus,ierr)
  CALL ok(ierr,'rock minus')
  CALL compare([dRock%dSpecificInternalEnergy,dRock%dInternalEnergyDensity, &
       dRock%dHeatCapacityDensity,dRock%dConductivity], &
       (rock_values(rockPlus)-rock_values(rockMinus))/(2.0_DP*epsFD),'rock combined derivative')

  ! Effective thermal conductivity: both closures, endpoints and all
  ! five independent derivatives combined into one Newton direction.
  DO model=ThermalMixGeometric,ThermalMixArithmetic
    CALL EvaluateEffectiveThermalConductivity(model,phi,sg,rockK,waterK,mixtureK,effective,ierr)
    CALL ok(ierr,'conductivity base')
    IF (model==ThermalMixGeometric) THEN
      expected=rockK**(1.0_DP-phi)*waterK**(phi*(1.0_DP-sg))*mixtureK**(phi*sg)
    ELSE
      expected=(1.0_DP-phi)*rockK+phi*(1.0_DP-sg)*waterK+phi*sg*mixtureK
    END IF
    CALL close(effective%Conductivity,expected,1.0E-12_DP,'conductivity mean')
    CALL check(effective%dConductivity_dSaturation<0.0_DP,'drying reduces conductivity')
    actual=EvaluateConductivityDifferential(effective,phiDir,sgDir,solidKDir,waterKDir,gasKDir)
    CALL EvaluateEffectiveThermalConductivity(model,phi+epsFD*phiDir,sg+epsFD*sgDir, &
         rockK+epsFD*solidKDir,waterK+epsFD*waterKDir,mixtureK+epsFD*gasKDir,kPlus,ierr)
    CALL ok(ierr,'conductivity plus')
    CALL EvaluateEffectiveThermalConductivity(model,phi-epsFD*phiDir,sg-epsFD*sgDir, &
         rockK-epsFD*solidKDir,waterK-epsFD*waterKDir,mixtureK-epsFD*gasKDir,kMinus,ierr)
    CALL ok(ierr,'conductivity minus')
    CALL compare([actual],[(kPlus%Conductivity-kMinus%Conductivity)/(2.0_DP*epsFD)],'conductivity derivative')
    CALL EvaluateEffectiveThermalConductivity(model,phi,0.0_DP,rockK,waterK,mixtureK,effective,ierr)
    CALL ok(ierr,'gas-free conductivity')
    CALL close(effective%dConductivity_dGas,0.0_DP,1.0E-12_DP,'gas-free coefficient derivative')
    CALL EvaluateEffectiveThermalConductivity(model,phi,epsFD,rockK,waterK,mixtureK,kPlus,ierr)
    CALL ok(ierr,'gas-free one-sided perturbation')
    ds=(kPlus%Conductivity-effective%Conductivity)/epsFD
    CALL close(effective%dConductivity_dSaturation,ds,1.0E-5_DP,'one-sided gas appearance')
    CALL EvaluateEffectiveThermalConductivity(model,0.0_DP,sg,rockK,waterK,mixtureK,effective,ierr)
    CALL ok(ierr,'pure rock limit')
    CALL close(effective%Conductivity,rockK,1.0E-12_DP,'pure rock conductivity')
    CALL EvaluateEffectiveThermalConductivity(model,1.0_DP,0.0_DP,rockK,waterK,mixtureK,effective,ierr)
    CALL ok(ierr,'pure water limit')
    CALL close(effective%Conductivity,waterK,1.0E-12_DP,'pure water conductivity')
    CALL EvaluateEffectiveThermalConductivity(model,1.0_DP,1.0_DP,rockK,waterK,mixtureK,effective,ierr)
    CALL ok(ierr,'pure gas limit of conductivity kernel')
    CALL close(effective%Conductivity,mixtureK,1.0E-12_DP,'pure gas conductivity')
  END DO
  CALL EvaluateEffectiveThermalConductivity(ThermalMixGeometric,phi,-0.01_DP,rockK,waterK,mixtureK,effective,ierr)
  CALL check(ierr==ThermalPropertiesInvalidState,'invalid saturation rejected')

  WRITE(*,'(A,ES12.4)') 'Maximum scaled derivative discrepancy: ',maxScaledError
  WRITE(*,'(A)') 'PASS: liquid and gas energy identities, mixture enthalpy, rock storage, '// &
       'thermal conductivity and analytical derivatives.'

CONTAINS
  SUBROUTINE gas_value(pressure,temp,composition,value)
    REAL(DP), INTENT(IN) :: pressure,temp,composition(ng)
    TYPE(PhaseThermalProperties), INTENT(OUT) :: value
    TYPE(GasMixtureProperties) :: gasEOS
    REAL(DP) :: logs(ng),f(ng),c(ng)
    INTEGER(I4B) :: status
    CALL EvaluateGasMixtureEOS(GasEOSIdeal,pressure,temp,composition,mw,gasEOS,logs,f,c,status)
    CALL check(status==GasEOSOK,'gas perturbed EOS')
    CALL EvaluateGasThermalProperties(GasEOSIdeal,pressure,temp,tref,composition,mw,href,cpGas,kGas, &
         gasEOS,value,status)
    CALL ok(status,'gas thermal evaluation')
  END SUBROUTINE

  PURE FUNCTION phase_values(a) RESULT(v)
    TYPE(PhaseThermalProperties), INTENT(IN) :: a
    REAL(DP) :: v(6)
    v=[a%SpecificEnthalpy,a%SpecificInternalEnergy,a%SpecificHeatCapacityCp,a%EnthalpyDensity, &
         a%InternalEnergyDensity,a%Conductivity]
  END FUNCTION

  PURE FUNCTION phase_direction(a) RESULT(v)
    TYPE(PhaseThermalDifferential), INTENT(IN) :: a
    REAL(DP) :: v(6)
    v=[a%dSpecificEnthalpy,a%dSpecificInternalEnergy,a%dSpecificHeatCapacityCp,a%dEnthalpyDensity, &
         a%dInternalEnergyDensity,a%dConductivity]
  END FUNCTION

  PURE FUNCTION rock_values(a) RESULT(v)
    TYPE(RockThermalProperties), INTENT(IN) :: a
    REAL(DP) :: v(4)
    v=[a%SpecificInternalEnergy,a%InternalEnergyDensity,a%HeatCapacityDensity,a%Conductivity]
  END FUNCTION

  SUBROUTINE compare(analytic,numeric,label)
    REAL(DP), INTENT(IN) :: analytic(:),numeric(:)
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP) :: err(SIZE(analytic))
    err=ABS(analytic-numeric)/(1.0E-7_DP+2.0E-6_DP*MAX(ABS(analytic),ABS(numeric)))
    maxScaledError=MAX(maxScaledError,MAXVAL(err))
    IF (.NOT.ALL(err<=1.0_DP)) THEN
      WRITE(*,*) 'FAIL: ',label
      WRITE(*,*) 'Analytic: ',analytic
      WRITE(*,*) 'Numeric : ',numeric
      WRITE(*,*) 'Scaled discrepancies: ',err
      STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE close(a,b,tol,label)
    REAL(DP), INTENT(IN) :: a,b,tol
    CHARACTER(*), INTENT(IN) :: label
    IF (ABS(a-b)>tol*MAX(1.0_DP,ABS(a),ABS(b))) THEN
      WRITE(*,*) 'FAIL: ',label,' actual=',a,' expected=',b
      STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE ok(status,label)
    INTEGER(I4B), INTENT(IN) :: status
    CHARACTER(*), INTENT(IN) :: label
    IF (status/=ThermalPropertiesOK) THEN
      WRITE(*,*) 'FAIL: ',label,' status=',status
      STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.condition) THEN
      WRITE(*,*) 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestThermalProperties
