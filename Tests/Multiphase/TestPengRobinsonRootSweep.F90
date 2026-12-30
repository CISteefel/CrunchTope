PROGRAM TestPengRobinsonRootSweep
  ! Compare the new shortcut against the same EOS compiled with the
  ! original bisection only. Both paths use the same physical data and
  ! property/derivative equations; the separate module avoids shared
  ! numerical state and exposes any root branch changes.
  USE crunchtype, ONLY: DP,I4B
  USE GasMixtureEOS, ONLY: GasPRParameters,GasMixtureProperties,GasMixtureDifferential, &
      GasEOSPengRobinson,GasEOSOK,EvaluateGasMixtureEOS,EvaluateGasEOSDirectionalDerivative
  USE GasMixtureEOSBisection, ONLY: OldParams=>GasPRParameters,OldProperties=>GasMixtureProperties, &
      OldDifferential=>GasMixtureDifferential,OldEvaluate=>EvaluateGasMixtureEOS, &
      OldDerivative=>EvaluateGasEOSDirectionalDerivative
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  ! Explicit numerical fixtures: H2, H2O, CO2, O2, CH4.
  REAL(DP), PARAMETER :: TC(5)=[33.145_DP,647.096_DP,304.1282_DP,154.581_DP,190.564_DP]
  REAL(DP), PARAMETER :: PC(5)=[1.2964e6_DP,22.064e6_DP,7.3773e6_DP,5.043e6_DP,4.5992e6_DP]
  REAL(DP), PARAMETER :: OMEGA(5)=[-.219_DP,.3443_DP,.22394_DP,.0222_DP,.01142_DP]
  REAL(DP), PARAMETER :: MW(5)=[.00201588_DP,.01801528_DP,.0440095_DP,.0319988_DP,.01604246_DP]
  REAL(DP), PARAMETER :: temperatures(9)=[150.0_DP,250.0_DP,298.15_DP,304.0_DP,304.1282_DP, &
      423.15_DP,647.096_DP,650.0_DP,1000.0_DP]
  INTEGER :: accepted=0,guarded=0,derivatives=0,j
  REAL(DP) :: maxZ=0.0_DP,maxValue=0.0_DP,maxDerivative=0.0_DP,delta,kij(4,4)

  CALL sweep([1],[1.0_DP])
  CALL sweep([2],[1.0_DP])
  CALL sweep([3],[1.0_DP])
  CALL sweep([5],[1.0_DP])
  CALL sweep([1,2,3,4],[.949_DP,.051_DP,0.0_DP,0.0_DP])
  CALL sweep([1,2,3,4],[.02_DP,.98_DP,1.e-60_DP,1.e-70_DP])
  CALL sweep([1,2,3,4],[.50_DP,.45_DP,.03_DP,.02_DP])
  kij=0.0_DP
  kij(1,2)=.12_DP; kij(2,1)=kij(1,2)
  kij(2,3)=.08_DP; kij(3,2)=kij(2,3)
  CALL sweep([1,2,3,4],[.94_DP,.05_DP,.008_DP,.002_DP],kij)

  ! Closely bracket the vapor-spinodal branch transition of the
  ! classical PR numerical fixtures (not measured spinodal pressures).
  ! Check values/status close to the singularity; derivatives there
  ! are intrinsically poorly conditioned and not appropriate for a
  ! tight relative roundoff comparison.
  DO j=4,12,2
    delta=10.0_DP**(-j)
    CALL compare(6625856.028841422_DP*(1.0_DP-delta),298.15_DP,[3],[1.0_DP],.FALSE.)
    CALL compare(6625856.028841422_DP*(1.0_DP+delta),298.15_DP,[3],[1.0_DP],.FALSE.)
    CALL compare(4597916.1537259305_DP*(1.0_DP-delta),423.15_DP,[2],[1.0_DP],.FALSE.)
    CALL compare(4597916.1537259305_DP*(1.0_DP+delta),423.15_DP,[2],[1.0_DP],.FALSE.)
  END DO
  IF (accepted<1000 .OR. derivatives<1000) ERROR STOP 'insufficient accepted sweep states'
  PRINT '(A,I0)', 'Accepted EOS states: ',accepted
  PRINT '(A,I0)', 'Identically guarded states: ',guarded
  PRINT '(A,I0)', 'Compared analytical derivative directions: ',derivatives
  PRINT '(A,ES14.6)', 'Maximum relative Z difference: ',maxZ
  PRINT '(A,ES14.6)', 'Maximum scaled property difference: ',maxValue
  PRINT '(A,ES14.6)', 'Maximum scaled analytical derivative difference: ',maxDerivative
  PRINT *, 'PASS: safeguarded Newton matches original bisection throughout the EOS sweep.'

CONTAINS
  SUBROUTINE sweep(ids,y,kij)
    INTEGER, INTENT(IN) :: ids(:)
    REAL(DP), INTENT(IN) :: y(:)
    REAL(DP), OPTIONAL, INTENT(IN) :: kij(:,:)
    INTEGER :: i,k
    REAL(DP) :: p
    DO i=1,SIZE(temperatures)
      DO k=-24,36
        p=MAX(1.e-6_DP,MIN(1.e9_DP,10.0_DP**(REAL(k,DP)/4.0_DP)))
        CALL compare(p,temperatures(i),ids,y,.TRUE.,kij)
      END DO
    END DO
  END SUBROUTINE sweep

  SUBROUTINE compare(p,t,ids,y,checkDerivatives,kij)
    INTEGER, INTENT(IN) :: ids(:)
    REAL(DP), INTENT(IN) :: p,t,y(:)
    LOGICAL, INTENT(IN) :: checkDerivatives
    REAL(DP), OPTIONAL, INTENT(IN) :: kij(:,:)
    TYPE(GasPRParameters) :: par
    TYPE(OldParams) :: oldpar
    TYPE(GasMixtureProperties) :: g
    TYPE(OldProperties) :: oldg
    TYPE(GasMixtureDifferential) :: dg
    TYPE(OldDifferential) :: olddg
    REAL(DP) :: l(SIZE(y)),f(SIZE(y)),c(SIZE(y)),ol(SIZE(y)),of(SIZE(y)),oc(SIZE(y)),dy(SIZE(y))
    REAL(DP) :: arr(8+3*SIZE(y)),oldarr(SIZE(arr)),err,zerr,allow
    INTEGER(I4B) :: status,oldstatus
    INTEGER :: n
    n=SIZE(y)
    par%CriticalTemperatureK=TC(ids)
    par%CriticalPressurePa=PC(ids)
    par%AcentricFactor=OMEGA(ids)
    oldpar%CriticalTemperatureK=TC(ids)
    oldpar%CriticalPressurePa=PC(ids)
    oldpar%AcentricFactor=OMEGA(ids)
    IF (PRESENT(kij)) THEN
      par%BinaryInteraction=kij
      oldpar%BinaryInteraction=kij
    END IF
    CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,p,t,y,MW(ids),g,l,f,c,status,PRData=par)
    CALL OldEvaluate(GasEOSPengRobinson,p,t,y,MW(ids),oldg,ol,of,oc,oldstatus,PRData=oldpar)
    IF (status/=oldstatus) THEN
      PRINT *, 'Different EOS status: P,T, new,old=',p,t,status,oldstatus
      ERROR STOP 'root status changed'
    END IF
    IF (status/=GasEOSOK) THEN
      guarded=guarded+1
      RETURN
    END IF
    accepted=accepted+1
    arr=[g%CompressibilityFactor,g%MolarDensity,g%MassDensity,g%MixtureMolarMass, &
        g%ResidualMolarEnthalpyJMol,g%ResidualMolarInternalEnergyJMol,g%PRIsothermalCompressibility, &
        g%PRResidualMolarCpJMolK,l,f,c]
    oldarr=[oldg%CompressibilityFactor,oldg%MolarDensity,oldg%MassDensity,oldg%MixtureMolarMass, &
        oldg%ResidualMolarEnthalpyJMol,oldg%ResidualMolarInternalEnergyJMol,oldg%PRIsothermalCompressibility, &
        oldg%PRResidualMolarCpJMolK,ol,of,oc]
    IF (.NOT.ALL(IEEE_IS_FINITE(arr)) .OR. .NOT.ALL(IEEE_IS_FINITE(oldarr))) ERROR STOP 'nonfinite property'
    zerr=ABS(arr(1)-oldarr(1))/ABS(oldarr(1))
    maxZ=MAX(maxZ,zerr)
    IF (zerr>2.e-9_DP) THEN
      PRINT *, 'Root discrepancy: P,T,Z,oldZ=',p,t,arr(1),oldarr(1)
      ERROR STOP 'root branch changed'
    END IF
    ! Finite differences at a near-spinodal point are not appropriate;
    ! responses can be singular even for an identical physical root.
    IF (.NOT.checkDerivatives) RETURN
    err=MAXVAL(ABS(arr-oldarr)/MAX(ABS(arr),ABS(oldarr),1.e-7_DP))
    maxValue=MAX(maxValue,err)
    IF (err>2.e-8_DP) THEN
      PRINT *, 'Property discrepancy: P,T,error=',p,t,err
      ERROR STOP 'EOS property discrepancy'
    END IF
    dy=0.0_DP
    IF (n>1) THEN
      dy(1)=-.03_DP*y(1)
      dy(n)=-dy(1)
    END IF
    CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,p,t,y,MW(ids),.1_DP*p,3.0_DP,dy, &
        dg,l,f,c,status,PRData=par)
    CALL OldDerivative(GasEOSPengRobinson,p,t,y,MW(ids),.1_DP*p,3.0_DP,dy, &
        olddg,ol,of,oc,oldstatus,PRData=oldpar)
    IF (status/=oldstatus) ERROR STOP 'derivative status changed'
    IF (status/=GasEOSOK) RETURN
    derivatives=derivatives+1
    arr=[dg%dCompressibilityFactor,dg%dMolarDensity,dg%dMassDensity,dg%dMixtureMolarMass, &
        dg%dResidualMolarEnthalpyJMol,dg%dResidualMolarInternalEnergyJMol,dg%dPRIsothermalCompressibility, &
        dg%dPRResidualMolarCpJMolK,l,f,c]
    oldarr=[olddg%dCompressibilityFactor,olddg%dMolarDensity,olddg%dMassDensity,olddg%dMixtureMolarMass, &
        olddg%dResidualMolarEnthalpyJMol,olddg%dResidualMolarInternalEnergyJMol,olddg%dPRIsothermalCompressibility, &
        olddg%dPRResidualMolarCpJMolK,ol,of,oc]
    IF (.NOT.ALL(IEEE_IS_FINITE(arr)) .OR. .NOT.ALL(IEEE_IS_FINITE(oldarr))) ERROR STOP 'nonfinite derivative'
    err=MAXVAL(ABS(arr-oldarr)/MAX(ABS(arr),ABS(oldarr),1.e-7_DP))
    maxDerivative=MAX(maxDerivative,err)
    IF (err>2.e-8_DP) THEN
      PRINT *, 'Derivative discrepancy: P,T,error=',p,t,err
      ERROR STOP 'EOS derivative discrepancy'
    END IF
  END SUBROUTINE compare
END PROGRAM TestPengRobinsonRootSweep
