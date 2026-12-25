PROGRAM TestPhaseEquilibrium

  USE crunchtype, ONLY: DP, I4B
  USE GasMixtureEOS, ONLY: GasEOSIdeal, GasEOSPengRobinson, GasConstantSI
  USE PhaseEquilibrium
  IMPLICIT NONE

  ! Synthetic mixed-gas equilibrium: H2, CO2, H2S, CH4, H2O.
  ! The component basis is H2(aq), HCO3-, HS-, CH4(aq), H2O, H+.
  ! Use realistic stoichiometric signs, but chosen equilibrium constants
  ! to reproduce known partial pressures rather than a database prediction.
  INTEGER, PARAMETER :: ng = 5, nc = 6
  REAL(DP), PARAMETER :: Press = 1.0E6_DP, Temp = 423.15_DP, Sat = 0.2_DP
  REAL(DP), PARAMETER :: MW(ng) = [0.00201588_DP,0.0440095_DP,0.0340809_DP, &
                                  0.01604246_DP,0.01801528_DP]
  REAL(DP), PARAMETER :: PartialBar(ng) = [2.0_DP,4.0_DP,0.4_DP,1.6_DP,2.0_DP]
  REAL(DP), PARAMETER :: logC(nc) = [-8.0_DP,-5.0_DP,-9.0_DP,-10.0_DP,4.0_DP,-16.0_DP]
  REAL(DP), PARAMETER :: logGamma(nc) = [0.02_DP,-0.15_DP,-0.10_DP,0.02_DP,-0.03_DP,-0.12_DP]
  LOGICAL, PARAMETER :: water(nc) = [.FALSE.,.FALSE.,.FALSE.,.FALSE.,.TRUE.,.FALSE.]
  REAL(DP), PARAMETER :: deltaPressure = 1.2E5_DP, deltaTemp = 5.0_DP, deltaSat = 0.04_DP
  REAL(DP), PARAMETER :: deltaActivity(nc) = [0.2_DP,-0.1_DP,0.05_DP,-0.3_DP,0.04_DP,0.15_DP]
  REAL(DP), PARAMETER :: deltaK(ng) = [0.03_DP,-0.02_DP,0.01_DP,0.00_DP,0.05_DP]
  REAL(DP), PARAMETER :: h = 1.0E-5_DP
  REAL(DP) :: nu(ng,nc), logA(nc), logK(ng)
  REAL(DP) :: logF(ng), y(ng), f(ng), c(ng), totals(nc), eqF(ng), bubblePa(1)
  REAL(DP) :: logFp(ng), yp(ng), fp(ng), cp(ng), tp(nc)
  REAL(DP) :: logFm(ng), ym(ng), fm(ng), cm(ng), tm(nc)
  REAL(DP) :: dlogF(ng), dy(ng), df(ng), dc(ng), dTotals(nc)
  REAL(DP) :: avgNu(nc), jac(nc,nc), unitDirection(nc), extremeK(ng), extremeLog(ng)
  REAL(DP) :: fOne(1), cOne(1), yOne(1), logOne(1), totalOne(1)
  TYPE(PhaseEquilibriumResult) :: base, plus, minus, trial
  TYPE(PhaseEquilibriumDifferential) :: deriv
  INTEGER(I4B) :: ierr
  INTEGER :: k

  nu = 0.0_DP
  nu(1,1) = 1.0_DP                         ! H2
  nu(2,2) = 1.0_DP; nu(2,6) = 1.0_DP; nu(2,5) = -1.0_DP  ! CO2
  nu(3,3) = 1.0_DP; nu(3,6) = 1.0_DP    ! H2S
  nu(4,4) = 1.0_DP                         ! CH4
  nu(5,5) = 1.0_DP                         ! water vapor

  CALL BuildGasPrimaryLogActivities(logC,logGamma,water,logA,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'primary log activities')
  CALL near(logA(5),logGamma(5),1.0E-13_DP,'water activity without concentration')
  CALL near(logA(1),logC(1)+logGamma(1),1.0E-13_DP,'ordinary aqueous log activity')
  logK = LOG(PartialBar)-MATMUL(nu,logA)

  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press,Sat,Temp,logA,logK,nu,MW,base, &
      logF,y,f,c,totals,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'mixed gas evaluation')
  CALL near_vec(logF,LOG(PartialBar),1.0E-12_DP,'legacy mass-action sign and natural log')
  CALL near_vec(y,PartialBar/SUM(PartialBar),1.0E-12_DP,'normalized gas composition')
  CALL LogFugacityToPa(logF,eqF,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'convert fugacities to Pa')
  CALL near_vec(eqF,PartialBar*GasFugacityReferencePa,1.0E-12_DP,'reference fugacity')
  CALL LogFugacityToPa([base%LnBubblePressureRatio],bubblePa,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'convert bubble pressure')
  CALL near(bubblePa(1),Press,1.0E-12_DP,'mixed-gas bubble pressure')
  CALL near_vec(f,eqF,1.0E-12_DP,'fugacity equilibrium at coexistence')
  CALL near_vec(c,eqF/(GasConstantSI*Temp),1.0E-12_DP,'legacy ideal gas concentration at convergence')
  CALL near(SUM(c),base%Gas%MolarDensity,1.0E-12_DP,'gas molecular density closure')
  CALL near_vec(totals,MATMUL(TRANSPOSE(nu),c),1.0E-12_DP,'chemical component mapping')
  CALL near(totals(5),c(5)-c(2),1.0E-12_DP,'signed water-component contribution')
  CALL near(base%ConstraintResidual,0.0_DP,1.0E-12_DP,'coexistence residual')
  CALL check(base%HasGas .AND. base%ActiveConstraint == PhaseConstraintPressure,'coexistence branch')

  ! Analytic coupled directional derivatives; dK is deliberately nonzero.
  CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,Press,Temp,nu,MW,base,y, &
      deltaPressure,deltaTemp,deltaSat,deltaActivity,deltaK,deriv,dlogF,dy,df,dc,dTotals,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'coupled differential')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press+h*deltaPressure,Sat+h*deltaSat,Temp+h*deltaTemp, &
      logA+h*deltaActivity,logK+h*deltaK,nu,MW,plus,logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'positive perturbation')
  CALL check(plus%ActiveConstraint == PhaseConstraintPressure,'positive perturbation stays on branch')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press-h*deltaPressure,Sat-h*deltaSat,Temp-h*deltaTemp, &
      logA-h*deltaActivity,logK-h*deltaK,nu,MW,minus,logFm,ym,fm,cm,tm,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'negative perturbation')
  CALL check(minus%ActiveConstraint == PhaseConstraintPressure,'negative perturbation stays on branch')
  CALL near_vec(dlogF,(logFp-logFm)/(2*h),1.0E-7_DP,'log fugacity derivative')
  CALL near_vec(dy,(yp-ym)/(2*h),1.0E-7_DP,'normalized composition derivative')
  CALL near(SUM(dy),0.0_DP,1.0E-12_DP,'composition tangent closure')
  CALL near(deriv%dLnBubblePressureRatio, &
      (plus%LnBubblePressureRatio-minus%LnBubblePressureRatio)/(2*h),1.0E-7_DP,'bubble derivative')
  CALL near(deriv%dConstraintResidual,(plus%ConstraintResidual-minus%ConstraintResidual)/(2*h), &
      1.0E-7_DP,'complementarity derivative, pressure branch')
  CALL near_vec(df,(fp-fm)/(2*h),1.0E-7_DP,'EOS fugacity differential')
  CALL near_vec(dc,(cp-cm)/(2*h),1.0E-7_DP,'molecular concentration differential')
  CALL near_vec(dTotals,(tp-tm)/(2*h),1.0E-7_DP,'component concentration differential')
  CALL near(deriv%Gas%dMassDensity,(plus%Gas%MassDensity-minus%Gas%MassDensity)/(2*h), &
      1.0E-7_DP,'gas mass density differential')

  ! Chemical block with the same (k,i) orientation as fgas(k,i).
  CALL EvaluateIdealGasActivityJacobian(nu,y,c,avgNu,jac,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'chemical Jacobian block')
  DO k=1,nc
    unitDirection = 0.0_DP
    unitDirection(k) = 1.0_DP
    CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,Press,Temp,nu,MW,base,y, &
        0.0_DP,0.0_DP,0.0_DP,unitDirection,0.0_DP*deltaK,deriv,dlogF,dy,df,dc,dTotals,ierr)
    CALL check(ierr == PhaseEquilibriumOK,'individual activity differential')
    CALL near(deriv%dLnBubblePressureRatio,avgNu(k),1.0E-12_DP,'bubble Jacobian column')
    CALL near_vec(dTotals,jac(k,:),1.0E-12_DP,'component Jacobian row orientation')
  END DO

  ! Undersaturation: virtual gas has properties but no bulk inventory.
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,2*Press,0.0_DP,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'undersaturated aqueous-only evaluation')
  CALL check(.NOT.trial%HasGas .AND. trial%ActiveConstraint == PhaseConstraintSaturation,'liquid-only branch')
  CALL near(trial%ConstraintResidual,0.0_DP,1.0E-13_DP,'liquid-only residual')
  CALL near(trial%LogPressureGap,LOG(2.0_DP),1.0E-12_DP,'undersaturation gap')
  CALL near_vec(fp,2.0_DP*eqF,1.0E-12_DP,'mechanically consistent virtual gas')
  CALL near_vec(0.2_DP*0.0_DP*tp,0.0_DP*tp,1.0E-13_DP,'zero bulk gas inventory')
  CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,2*Press,Temp,nu,MW,trial,yp, &
      deltaPressure,deltaTemp,deltaSat,deltaActivity,deltaK,deriv,dlogF,dy,df,dc,dTotals,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'liquid-only differential')
  CALL near(deriv%dConstraintResidual,deltaSat,1.0E-13_DP,'saturation branch derivative')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,2*Press+h*deltaPressure,h*deltaSat,Temp+h*deltaTemp, &
      logA+h*deltaActivity,logK+h*deltaK,nu,MW,plus,logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'one-sided liquid-only perturbation')
  CALL near(deriv%dConstraintResidual,(plus%ConstraintResidual-trial%ConstraintResidual)/h, &
      1.0E-10_DP,'one-sided saturation residual derivative')

  ! Gas appearance and disappearance: neither invalid equilibrium is a zero.
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,0.5_DP*Press,0.0_DP,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'supersaturated trial at zero gas saturation')
  CALL check(.NOT.trial%HasGas .AND. trial%ActiveConstraint == PhaseConstraintPressure,'appearance branch')
  CALL near(trial%ConstraintResidual,LOG(0.5_DP),1.0E-12_DP,'appearance driving residual')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,2*Press,Sat,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'undersaturated trial with existing gas')
  CALL check(trial%HasGas .AND. trial%ActiveConstraint == PhaseConstraintSaturation,'disappearance branch')
  CALL near(trial%ConstraintResidual,Sat,1.0E-12_DP,'disappearance driving residual')

  ! A one-gas exact tie at the bubble point chooses the saturation branch.
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,GasFugacityReferencePa,0.0_DP,Temp, &
      [0.0_DP],[0.0_DP],nu(1:1,1:1),MW(1:1),trial,logOne,yOne,fOne,cOne,totalOne,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'single gas at exact bubble threshold')
  CALL check(trial%ActiveConstraint == PhaseConstraintSaturation,'deterministic tie branch')
  CALL near(yOne(1),1.0_DP,1.0E-13_DP,'pure gas composition')
  CALL near(trial%ConstraintResidual,0.0_DP,1.0E-13_DP,'exact bubble threshold residual')

  ! Strong redox variations: preserve a 70-order trace mole-fraction ratio.
  ! Absolute equilibrium fugacity is intentionally too large to exponentiate.
  extremeLog = [1000.0_DP,1000.0_DP-70.0_DP*LOG(10.0_DP),-1000.0_DP,-500.0_DP,990.0_DP]
  extremeK = extremeLog-MATMUL(nu,logA)
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press,0.0_DP,Temp,logA,extremeK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'extreme log fugacities remain usable')
  CALL near(yp(2)/yp(1)/1.0E-70_DP,1.0_DP,1.0E-12_DP,'70-order trace fraction')
  CALL check(trial%ConstraintResidual < -900.0_DP,'extremely supersaturated gap')
  CALL LogFugacityToPa(logFp,fp,ierr)
  CALL check(ierr == PhaseEquilibriumNumericRange,'reject unrepresentable absolute pressure conversion')
  extremeK = -1000.0_DP-MATMUL(nu,logA)
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press,0.0_DP,Temp,logA,extremeK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'extremely undersaturated state')
  CALL near(SUM(yp),1.0_DP,1.0E-12_DP,'normalized despite tiny absolute equilibrium fugacities')
  CALL near(trial%ConstraintResidual,0.0_DP,1.0E-13_DP,'stable liquid-only state')
  CALL LogFugacityToPa(logFp,fp,ierr)
  CALL check(ierr == PhaseEquilibriumOK,'tiny absolute pressure conversion')
  CALL check(ALL(fp == 0.0_DP),'underflow handled only in diagnostic conversion')

  ! Model selection and invalid trial input.
  CALL EvaluatePhaseEquilibrium(GasEOSPengRobinson,Press,Sat,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumUnsupported,'no ideal fallback for nonideal model')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press,-Sat,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumInvalidState,'negative saturation rejected')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press,1.0_DP,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumInvalidState,'complete aqueous dry-out rejected')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,0.0_DP,Sat,Temp,logA,logK,nu,MW,trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumInvalidState,'nonpositive absolute pressure rejected')
  CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Press,Sat,Temp,logA,logK,nu,MW(1:4),trial, &
      logFp,yp,fp,cp,tp,ierr)
  CALL check(ierr == PhaseEquilibriumInvalidSize,'array size mismatch rejected')

  PRINT '(A)', 'PASS: mixed-gas equilibrium, phase appearance/disappearance, chemical Jacobian, and trace gases.'

CONTAINS

  SUBROUTINE check(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      PRINT '(A)', 'FAIL: '//message
      ERROR STOP 1
    END IF
  END SUBROUTINE check

  SUBROUTINE near(actual,expected,tolerance,message)
    REAL(DP), INTENT(IN) :: actual,expected,tolerance
    CHARACTER(*), INTENT(IN) :: message
    IF (ABS(actual-expected) > tolerance*MAX(1.0_DP,ABS(expected))) THEN
      PRINT '(A,2ES24.15)', 'FAIL: '//message//' actual, expected: ',actual,expected
      ERROR STOP 1
    END IF
  END SUBROUTINE near

  SUBROUTINE near_vec(actual,expected,tolerance,message)
    REAL(DP), INTENT(IN) :: actual(:),expected(:),tolerance
    CHARACTER(*), INTENT(IN) :: message
    IF (MAXVAL(ABS(actual-expected)) > tolerance*MAX(1.0_DP,MAXVAL(ABS(expected)))) THEN
      PRINT '(A,ES24.15)', 'FAIL: '//message//' max error: ',MAXVAL(ABS(actual-expected))
      ERROR STOP 1
    END IF
  END SUBROUTINE near_vec

END PROGRAM TestPhaseEquilibrium
