PROGRAM TestFluidProperties

  USE crunchtype, ONLY: DP,I4B
  USE GasMixtureEOS
  USE FluidProperties
  IMPLICIT NONE

  ! Reference coefficients and pure-gas viscosities are synthetic test
  ! data, NOT a recommended high-pressure geothermal parameterization.
  INTEGER, PARAMETER :: ng = 5
  REAL(DP), PARAMETER :: Pwater = 5.0E6_DP, Twater = 330.0_DP, Molality = 1.5_DP
  REAL(DP), PARAMETER :: deltaWaterPressure = 5.0E5_DP, deltaWaterTemp = 6.0_DP, deltaMolality = 0.1_DP
  REAL(DP), PARAMETER :: Pgas = 2.0E5_DP, Tgas = 350.0_DP, TgasRef = 300.0_DP
  REAL(DP), PARAMETER :: deltaGasPressure = 3.0E4_DP, deltaGasTemp = 5.0_DP
  REAL(DP), PARAMETER :: MW(ng) = [0.00201588_DP,0.0440095_DP,0.0340809_DP, &
                                    0.01604246_DP,0.01801528_DP]
  REAL(DP), PARAMETER :: Y(ng) = [0.15_DP,0.35_DP,0.10_DP,0.30_DP,0.10_DP]
  REAL(DP), PARAMETER :: deltaY(ng) = [0.03_DP,-0.02_DP,0.01_DP,-0.04_DP,0.02_DP]
  REAL(DP), PARAMETER :: MuRef(ng) = [8.9E-6_DP,1.5E-5_DP,1.2E-5_DP,1.1E-5_DP,9.7E-6_DP]
  REAL(DP), PARAMETER :: MuExponent(ng) = [0.70_DP,0.78_DP,0.75_DP,0.72_DP,0.90_DP]
  REAL(DP), PARAMETER :: h = 1.0E-4_DP
  TYPE(LiquidReferenceState) :: ref
  TYPE(PhaseFlowProperties) :: liquid,gas,plus,minus
  TYPE(LiquidPropertyPartials) :: partials,workPartials
  TYPE(PhaseFlowDifferential) :: liquidDiff,gasDiff
  TYPE(GasMixtureProperties) :: eos
  TYPE(GasMixtureDifferential) :: eosDiff
  REAL(DP) :: mu(ng),muSlope(ng),muPlus(ng),muMinus(ng),workSlope(ng)
  REAL(DP) :: lnPhi(ng),f(ng),c(ng),dLnPhi(ng),df(ng),dc(ng)
  REAL(DP) :: muMix,dMuMix,expectedRho,expectedMu,yPure(ng),dyBoundary(ng),muBoundary
  REAL(DP) :: molar(3)
  INTEGER(I4B) :: ierr

  ! Default regression model: constant rho and mu.
  CALL EvaluateLiquidProperties(ref,Pwater,Twater,Molality,liquid,partials,ierr)
  CALL check(ierr == FluidPropertiesOK,'legacy constant liquid model')
  CALL near(liquid%MassDensity,1000.0_DP,1.0E-12_DP,0.0_DP,'legacy liquid density')
  CALL near(liquid%DynamicViscosity,1.0E-3_DP,1.0E-12_DP,0.0_DP,'legacy liquid viscosity')
  CALL check(liquid%IsothermalCompressibility == 0.0_DP,'default incompressible liquid')
  liquidDiff = EvaluateLiquidFlowDifferential(partials,deltaWaterPressure,deltaWaterTemp,deltaMolality)
  CALL check(liquidDiff%dMassDensity == 0.0_DP .AND. &
      liquidDiff%dDynamicViscosity == 0.0_DP,'constant liquid derivative')

  ! Configurable locally compressible liquid.
  ref%MassDensity = 997.0_DP
  ref%DynamicViscosity = 8.90E-4_DP
  ref%IsothermalCompressibility = 4.5E-10_DP
  ref%ThermalExpansion = 2.5E-4_DP
  ref%DensityLogMolalitySlope = 0.015_DP
  ref%ViscosityLogPressureSlope = 1.0E-9_DP
  ref%ViscosityLogTemperatureSlope = -0.019_DP
  ref%ViscosityLogMolalitySlope = 0.05_DP
  CALL EvaluateLiquidProperties(ref,ref%PressurePa,ref%TemperatureK,ref%SaltMolality,liquid,partials,ierr)
  CALL check(ierr == FluidPropertiesOK,'liquid reference state')
  CALL near(liquid%MassDensity,ref%MassDensity,1.0E-12_DP,0.0_DP,'reference density')
  CALL near(liquid%DynamicViscosity,ref%DynamicViscosity,1.0E-12_DP,0.0_DP,'reference viscosity')

  CALL EvaluateLiquidProperties(ref,Pwater,Twater,Molality,liquid,partials,ierr)
  CALL check(ierr == FluidPropertiesOK,'variable liquid model')
  expectedRho = ref%MassDensity*EXP(ref%IsothermalCompressibility*(Pwater-ref%PressurePa) &
      -ref%ThermalExpansion*(Twater-ref%TemperatureK)+ref%DensityLogMolalitySlope*Molality)
  expectedMu = ref%DynamicViscosity*EXP(ref%ViscosityLogPressureSlope*(Pwater-ref%PressurePa) &
      +ref%ViscosityLogTemperatureSlope*(Twater-ref%TemperatureK)+ref%ViscosityLogMolalitySlope*Molality)
  CALL near(liquid%MassDensity,expectedRho,1.0E-12_DP,0.0_DP,'reference-law density')
  CALL near(liquid%DynamicViscosity,expectedMu,1.0E-12_DP,0.0_DP,'reference-law viscosity')
  CALL near(liquid%IsothermalCompressibility,ref%IsothermalCompressibility,1.0E-12_DP,0.0_DP, &
      'liquid compressibility')
  CALL near(partials%dDensity_dPressure,expectedRho*ref%IsothermalCompressibility,1.0E-12_DP,0.0_DP, &
      'liquid pressure derivative')
  CALL near(partials%dDensity_dTemperature,-expectedRho*ref%ThermalExpansion,1.0E-12_DP,0.0_DP, &
      'liquid temperature derivative')
  CALL near(partials%dDensity_dMolality,expectedRho*ref%DensityLogMolalitySlope,1.0E-12_DP,0.0_DP, &
      'liquid composition derivative')
  CALL near(partials%dViscosity_dPressure,expectedMu*ref%ViscosityLogPressureSlope,1.0E-12_DP,0.0_DP, &
      'liquid viscosity pressure derivative')
  CALL near(partials%dViscosity_dTemperature,expectedMu*ref%ViscosityLogTemperatureSlope,1.0E-12_DP,0.0_DP, &
      'liquid viscosity temperature derivative')
  CALL near(partials%dViscosity_dMolality,expectedMu*ref%ViscosityLogMolalitySlope,1.0E-12_DP,0.0_DP, &
      'liquid viscosity composition derivative')
  liquidDiff = EvaluateLiquidFlowDifferential(partials,deltaWaterPressure,deltaWaterTemp,deltaMolality)
  CALL EvaluateLiquidProperties(ref,Pwater+h*deltaWaterPressure,Twater+h*deltaWaterTemp, &
      Molality+h*deltaMolality,plus,workPartials,ierr)
  CALL check(ierr == FluidPropertiesOK,'forward liquid perturbation')
  CALL EvaluateLiquidProperties(ref,Pwater-h*deltaWaterPressure,Twater-h*deltaWaterTemp, &
      Molality-h*deltaMolality,minus,workPartials,ierr)
  CALL check(ierr == FluidPropertiesOK,'backward liquid perturbation')
  CALL near(liquidDiff%dMassDensity,(plus%MassDensity-minus%MassDensity)/(2*h),1.0E-7_DP,1.0E-9_DP, &
      'liquid directional density differential')
  CALL near(liquidDiff%dDynamicViscosity,(plus%DynamicViscosity-minus%DynamicViscosity)/(2*h), &
      1.0E-7_DP,1.0E-14_DP,'liquid directional viscosity differential')

  ! Generic pure-gas viscosity input: H2, CO2, H2S, CH4, H2O.
  CALL EvaluatePureGasViscosities(Tgas,TgasRef,MuRef,MuExponent,mu,muSlope,ierr)
  CALL check(ierr == FluidPropertiesOK,'pure-gas viscosity correlation')
  CALL near_vec(mu,MuRef*(Tgas/TgasRef)**MuExponent,1.0E-12_DP,0.0_DP,'pure-gas viscosity power law')
  CALL EvaluatePureGasViscosities(Tgas+h*deltaGasTemp,TgasRef,MuRef,MuExponent,muPlus,workSlope,ierr)
  CALL check(ierr == FluidPropertiesOK,'forward pure-gas perturbation')
  CALL EvaluatePureGasViscosities(Tgas-h*deltaGasTemp,TgasRef,MuRef,MuExponent,muMinus,workSlope,ierr)
  CALL check(ierr == FluidPropertiesOK,'backward pure-gas perturbation')
  CALL near_vec(muSlope*deltaGasTemp,(muPlus-muMinus)/(2*h),1.0E-7_DP,1.0E-15_DP, &
      'pure-gas viscosity temperature differential')

  CALL EvaluateWilkeGasViscosity(Y,MW,mu,muMix,ierr)
  CALL check(ierr == FluidPropertiesOK,'Wilke mixture')
  ! Independent application of the Wilke formula to the test data.
  CALL near(muMix,1.4952633508736315E-5_DP,1.0E-10_DP,0.0_DP,'mixed-gas viscosity reference')

  ! EOS remains the source of the gas density, not FluidProperties.
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,Pgas,Tgas,Y,MW,eos,lnPhi,f,c,ierr)
  CALL check(ierr == GasEOSOK,'gas equation of state')
  CALL EvaluateGasFlowProperties(GasEOSIdeal,Pgas,eos,Y,MW,mu,gas,ierr)
  CALL check(ierr == FluidPropertiesOK,'gas flow properties')
  CALL near(gas%MassDensity,eos%MassDensity,1.0E-12_DP,0.0_DP,'preserve EOS mass density')
  CALL near(gas%DynamicViscosity,muMix,1.0E-12_DP,0.0_DP,'preserve Wilke viscosity')
  CALL near(gas%IsothermalCompressibility,1.0_DP/Pgas,1.0E-12_DP,0.0_DP,'ideal gas compressibility')
  CALL EvaluateGasEOSDirectionalDerivative(GasEOSIdeal,Pgas,Tgas,Y,MW,deltaGasPressure, &
      deltaGasTemp,deltaY,eosDiff,dLnPhi,df,dc,ierr)
  CALL check(ierr == GasEOSOK,'EOS differential')
  CALL EvaluateGasFlowDifferential(GasEOSIdeal,Pgas,eosDiff,Y,MW,mu,deltaGasPressure,deltaY, &
      muSlope*deltaGasTemp,gasDiff,ierr)
  CALL check(ierr == FluidPropertiesOK,'gas flow differential')

  CALL EvaluateGasMixtureEOS(GasEOSIdeal,Pgas+h*deltaGasPressure,Tgas+h*deltaGasTemp, &
      Y+h*deltaY,MW,eos,lnPhi,f,c,ierr)
  CALL check(ierr == GasEOSOK,'forward EOS perturbation')
  CALL EvaluateGasFlowProperties(GasEOSIdeal,Pgas+h*deltaGasPressure,eos,Y+h*deltaY,MW,muPlus,plus,ierr)
  CALL check(ierr == FluidPropertiesOK,'forward gas flow perturbation')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,Pgas-h*deltaGasPressure,Tgas-h*deltaGasTemp, &
      Y-h*deltaY,MW,eos,lnPhi,f,c,ierr)
  CALL check(ierr == GasEOSOK,'backward EOS perturbation')
  CALL EvaluateGasFlowProperties(GasEOSIdeal,Pgas-h*deltaGasPressure,eos,Y-h*deltaY,MW,muMinus,minus,ierr)
  CALL check(ierr == FluidPropertiesOK,'backward gas flow perturbation')
  CALL near(gasDiff%dMassDensity,(plus%MassDensity-minus%MassDensity)/(2*h),1.0E-7_DP,1.0E-10_DP, &
      'gas density differential')
  CALL near(gasDiff%dDynamicViscosity,(plus%DynamicViscosity-minus%DynamicViscosity)/(2*h), &
      1.0E-7_DP,1.0E-15_DP,'mixed-gas viscosity differential')
  CALL near(gasDiff%dIsothermalCompressibility, &
      (plus%IsothermalCompressibility-minus%IsothermalCompressibility)/(2*h),1.0E-7_DP,1.0E-15_DP, &
      'gas compressibility differential')

  ! Pure gas limit and one-sided composition derivative at gas appearance.
  yPure = 0.0_DP
  yPure(2) = 1.0_DP
  CALL EvaluateWilkeGasViscosity(yPure,MW,mu,muMix,ierr)
  CALL check(ierr == FluidPropertiesOK,'pure CO2 limit')
  CALL near(muMix,mu(2),1.0E-12_DP,0.0_DP,'pure CO2 viscosity')
  CALL EvaluateWilkeGasViscosity([1.0_DP],MW(1:1),mu(1:1),muMix,ierr)
  CALL check(ierr == FluidPropertiesOK,'single-species H2')
  CALL near(muMix,mu(1),1.0E-12_DP,0.0_DP,'pure H2 viscosity')
  dyBoundary = 0.0_DP
  dyBoundary(1) = 1.0_DP
  dyBoundary(2) = -1.0_DP
  CALL EvaluateWilkeGasViscosityDifferential(yPure,MW,mu,dyBoundary,0.0_DP*mu,muMix,dMuMix,ierr)
  CALL check(ierr == FluidPropertiesOK,'pure-gas composition differential')
  CALL EvaluateWilkeGasViscosity(yPure+1.0E-6_DP*dyBoundary,MW,mu,muBoundary,ierr)
  CALL check(ierr == FluidPropertiesOK,'one-sided mole fraction perturbation')
  CALL near(dMuMix,(muBoundary-muMix)/1.0E-6_DP,1.0E-5_DP,1.0E-13_DP, &
      'appearance of a trace species in viscosity derivative')
  CALL EvaluateWilkeGasViscosity([0.2_DP,0.8_DP],[0.028_DP,0.028_DP], &
      [1.8E-5_DP,1.8E-5_DP],muMix,ierr)
  CALL check(ierr == FluidPropertiesOK,'identical-gas viscosity consistency')
  CALL near(muMix,1.8E-5_DP,1.0E-12_DP,0.0_DP,'identical-gas limit')

  ! No assumption that molality is molar concentration or that xgram = 1.
  CALL ConvertSoluteMolalityToMolarConcentration([0.01_DP,-0.02_DP,0.0_DP],980.0_DP,molar,ierr)
  CALL check(ierr == FluidPropertiesOK,'molar concentration basis conversion')
  CALL near_vec(molar,[9.8_DP,-19.6_DP,0.0_DP],1.0E-12_DP,0.0_DP,'signed chemical component totals')

  ! Invalid states and unsupported dense-fluid model.
  CALL EvaluateLiquidProperties(ref,-Pwater,Twater,Molality,liquid,partials,ierr)
  CALL check(ierr == FluidPropertiesInvalidState,'reject negative absolute pressure')
  CALL EvaluateLiquidProperties(ref,Pwater,Twater,-Molality,liquid,partials,ierr)
  CALL check(ierr == FluidPropertiesInvalidState,'reject negative salt coordinate')
  CALL EvaluatePureGasViscosities(Tgas,TgasRef,-MuRef,MuExponent,mu,muSlope,ierr)
  CALL check(ierr == FluidPropertiesInvalidState,'reject negative pure viscosity')
  CALL EvaluatePureGasViscosities(Tgas,TgasRef,MuRef,MuExponent,mu,muSlope,ierr)
  CALL check(ierr == FluidPropertiesOK,'restore gas viscosities for error cases')
  CALL EvaluateWilkeGasViscosity(0.9_DP*Y,MW,mu,muMix,ierr)
  CALL check(ierr == FluidPropertiesInvalidState,'reject unnormalized mixture')
  CALL EvaluateWilkeGasViscosityDifferential(Y,MW,mu,Y,0.0_DP*mu,muMix,dMuMix,ierr)
  CALL check(ierr == FluidPropertiesInvalidState,'reject non-tangent composition differential')
  CALL EvaluateGasFlowProperties(GasEOSPengRobinson,Pgas,eos,Y,MW,mu,gas,ierr)
  CALL check(ierr == FluidPropertiesUnsupported,'no fallback for unimplemented dense-fluid model')

  PRINT '(A)', 'PASS: liquid properties, gas mixture viscosity, analytic derivatives, and concentration units.'

CONTAINS

  SUBROUTINE check(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      PRINT '(A)', 'FAIL: '//message
      ERROR STOP 1
    END IF
  END SUBROUTINE check

  SUBROUTINE near(actual,expected,rtol,atol,message)
    REAL(DP), INTENT(IN) :: actual,expected,rtol,atol
    CHARACTER(*), INTENT(IN) :: message
    IF (ABS(actual-expected) > atol+rtol*ABS(expected)) THEN
      PRINT '(A,2ES24.15)', 'FAIL: '//message//' actual, expected: ',actual,expected
      ERROR STOP 1
    END IF
  END SUBROUTINE near

  SUBROUTINE near_vec(actual,expected,rtol,atol,message)
    REAL(DP), INTENT(IN) :: actual(:),expected(:),rtol,atol
    CHARACTER(*), INTENT(IN) :: message
    IF (ANY(ABS(actual-expected) > atol+rtol*ABS(expected))) THEN
      PRINT '(A,ES24.15)', 'FAIL: '//message//' max error: ',MAXVAL(ABS(actual-expected))
      ERROR STOP 1
    END IF
  END SUBROUTINE near_vec

END PROGRAM TestFluidProperties
