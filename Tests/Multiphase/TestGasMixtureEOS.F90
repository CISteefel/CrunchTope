PROGRAM TestGasMixtureEOS

  USE crunchtype, ONLY: DP, I4B
  USE GasMixtureEOS
  IMPLICIT NONE

  ! Species order is arbitrary: H2, CO2, H2S, CH4, H2O in this test.
  ! All molecular masses are illustrative kg/mol values.
  REAL(DP), PARAMETER :: MW(5) = [0.00201588_DP, 0.0440095_DP, &
      0.0340809_DP, 0.01604246_DP, 0.01801528_DP]
  REAL(DP), PARAMETER :: P = 9.3E6_DP, T = 423.15_DP
  REAL(DP), PARAMETER :: Y(5) = [0.15_DP, 0.35_DP, 0.10_DP, 0.30_DP, 0.10_DP]
  REAL(DP), PARAMETER :: dPressure = 2.0E5_DP, dTemperature = 10.0_DP
  REAL(DP), PARAMETER :: dY(5) = [0.03_DP, -0.02_DP, 0.01_DP, -0.04_DP, 0.02_DP]
  REAL(DP), PARAMETER :: h = 1.0E-4_DP
  TYPE(GasMixtureProperties) :: q, qp, qm
  TYPE(GasMixtureDifferential) :: dq
  REAL(DP) :: lnphi(5), f(5), c(5), lp(5), fp(5), cp(5), lm(5), fm(5), cm(5)
  REAL(DP) :: dl(5), df(5), dc(5), yPure(5), eta
  REAL(DP) :: l1(1), f1(1), c1(1)
  INTEGER(I4B) :: ierr

  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,Y,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSOK, 'mixed gas evaluation')
  eta = P/(GasConstantSI*T)
  CALL close(q%CompressibilityFactor,1.0_DP,1.0E-12_DP,'ideal Z')
  CALL close(q%MolarDensity,eta,1.0E-12_DP,'molar density')
  CALL close(q%MixtureMolarMass,DOT_PRODUCT(Y,MW),1.0E-12_DP,'molecular mass')
  CALL close(q%MassDensity,eta*DOT_PRODUCT(Y,MW),1.0E-12_DP,'mass density')
  CALL check(MAXVAL(ABS(lnphi)) == 0.0_DP,'ideal fugacity coefficients')
  CALL check(MAXVAL(ABS(f-P*Y)) <= 1.0E-12_DP*P,'species fugacities')
  CALL check(MAXVAL(ABS(c-eta*Y)) <= 1.0E-12_DP*eta,'species concentrations')
  CALL close(SUM(f),P,1.0E-12_DP,'ideal sum of fugacities')
  CALL close(SUM(c),eta,1.0E-12_DP,'gas-volume concentration closure')

  CALL EvaluateGasEOSDirectionalDerivative(GasEOSIdeal,P,T,Y,MW,dPressure,dTemperature,dY, &
      dq,dl,df,dc,ierr)
  CALL check(ierr == GasEOSOK,'directional derivative')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P+h*dPressure,T+h*dTemperature,Y+h*dY,MW,qp,lp,fp,cp,ierr)
  CALL check(ierr == GasEOSOK,'forward perturbed state')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P-h*dPressure,T-h*dTemperature,Y-h*dY,MW,qm,lm,fm,cm,ierr)
  CALL check(ierr == GasEOSOK,'backward perturbed state')

  CALL close(dq%dMolarDensity,(qp%MolarDensity-qm%MolarDensity)/(2*h), &
      1.0E-7_DP,'molar density differential')
  CALL close(dq%dMassDensity,(qp%MassDensity-qm%MassDensity)/(2*h), &
      1.0E-7_DP,'mass density differential')
  CALL close(dq%dMixtureMolarMass,(qp%MixtureMolarMass-qm%MixtureMolarMass)/(2*h), &
      1.0E-7_DP,'mixture molecular mass differential')
  CALL close(dq%dCompressibilityFactor,0.0_DP,1.0E-12_DP,'Z differential')
  CALL check(MAXVAL(ABS(dl)) == 0.0_DP,'fugacity coefficient differential')
  CALL check(MAXVAL(ABS(df-(fp-fm)/(2*h))) <= &
      1.0E-7_DP*MAX(1.0_DP,MAXVAL(ABS(df))), 'fugacity differentials')
  CALL check(MAXVAL(ABS(dc-(cp-cm)/(2*h))) <= &
      1.0E-7_DP*MAX(1.0_DP,MAXVAL(ABS(dc))), 'concentration differentials')
  CALL close(SUM(df),dPressure,1.0E-12_DP,'differential of pressure closure')
  CALL close(SUM(dc),dq%dMolarDensity,1.0E-12_DP,'differential of concentration closure')

  ! Pure gas with zero mole fractions is a valid limiting state.
  yPure = 0.0_DP
  yPure(2) = 1.0_DP
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,yPure,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSOK,'pure CO2 in five-species representation')
  CALL close(q%MassDensity,eta*MW(2),1.0E-12_DP,'pure CO2 density')
  CALL check(f(1) == 0.0_DP .AND. c(1) == 0.0_DP,'absent species exact zero')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,[1.0_DP],MW(1:1),q,l1,f1,c1,ierr)
  CALL check(ierr == GasEOSOK,'one-species mixture')
  CALL close(q%MassDensity,eta*MW(1),1.0E-12_DP,'pure H2 density')

  ! Invalid and unimplemented states must not silently use an ideal model.
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,P,T,Y,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSUnsupported,'unimplemented PR rejected')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,0.0_DP,T,Y,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSInvalidState,'zero pressure rejected')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,-T,Y,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSInvalidState,'negative temperature rejected')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,0.9_DP*Y,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSInvalidState,'unnormalized composition rejected')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,-Y,MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSInvalidState,'negative composition rejected')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,Y,-MW,q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSInvalidState,'negative molecular mass rejected')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,P,T,Y,MW(1:4),q,lnphi,f,c,ierr)
  CALL check(ierr == GasEOSInvalidSize,'incompatible molecular mass array rejected')
  CALL EvaluateGasEOSDirectionalDerivative(GasEOSIdeal,P,T,Y,MW,dPressure,dTemperature,Y, &
      dq,dl,df,dc,ierr)
  CALL check(ierr == GasEOSInvalidDirection,'non-tangent differential rejected')

  PRINT '(A)', 'PASS: ideal mixed gas, pure gas, analytic derivatives and invalid-state handling.'

CONTAINS

  SUBROUTINE check(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT. ok) THEN
      PRINT '(A)', 'FAIL: '//message
      ERROR STOP 1
    END IF
  END SUBROUTINE check

  SUBROUTINE close(actual,expected,tolerance,message)
    REAL(DP), INTENT(IN) :: actual,expected,tolerance
    CHARACTER(*), INTENT(IN) :: message
    IF (ABS(actual-expected) > tolerance*MAX(ABS(expected),1.0E-10_DP)) THEN
      PRINT '(A,2ES24.15)', 'FAIL: '//message//' actual, expected: ',actual,expected
      ERROR STOP 1
    END IF
  END SUBROUTINE close

END PROGRAM TestGasMixtureEOS
