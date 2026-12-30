PROGRAM TestGasMixturePengRobinson
  USE crunchtype, ONLY: DP,I4B
  USE GasMixtureEOS
  IMPLICIT NONE
  ! These critical constants are explicit numerical fixtures; not a
  ! property table for production simulations. Test kij are illustrative.
  ! Order: H2, H2O, CO2, O2, N2, CH4, H2S.
  REAL(DP), PARAMETER :: TC(7)=[3.31450000000000031E+01_DP, 6.47096000000000004E+02_DP, 3.04128199999999993E+02_DP, &
       1.54580999999999989E+02_DP, 1.26191999999999993E+02_DP, 1.90563999999999993E+02_DP, &
       3.73100000000000023E+02_DP]
  REAL(DP), PARAMETER :: PC(7)=[1.29640000000000000E+06_DP, 2.20640000000000000E+07_DP, 7.37730000000000000E+06_DP, &
       5.04300000000000000E+06_DP, 3.39580000000000000E+06_DP, 4.59920000000000000E+06_DP, &
       9.00000000000000000E+06_DP]
  REAL(DP), PARAMETER :: OMEGA(7)=[-2.19000000000000000E-01_DP, 3.44299999999999995E-01_DP, 2.23940000000000000E-01_DP, &
       2.22000000000000010E-02_DP, 3.71999999999999970E-02_DP, 1.14199999999999996E-02_DP, &
       1.00000000000000006E-01_DP]
  REAL(DP), PARAMETER :: MW(7)=[2.01587999999999984E-03_DP, 1.80152800000000016E-02_DP, 4.40095000000000000E-02_DP, &
       3.19988000000000009E-02_DP, 2.80134000000000008E-02_DP, 1.60424600000000014E-02_DP, &
       3.40808999999999973E-02_DP]

  REAL(DP) :: maxReference=0.0_DP,maxDerivative=0.0_DP,maxIdentity=0.0_DP
  TYPE(GasPRParameters) :: par
  TYPE(GasMixtureProperties) :: prop,ideal
  TYPE(GasMixtureDifferential) :: dprop
  REAL(DP) :: y(2),l(2),f(2),c(2),dy(2),dl(2),df(2),dc(2),k4(4,4),k5(5,5)
  REAL(DP) :: l0(2),f0(2),c0(2)
  INTEGER(I4B) :: ierr
  CALL check_case('pure_water_vapor',4.76164500000000000E+05_DP,4.23149999999999977E+02_DP, &
       [1.00000000000000000E+00_DP], [2], &
       [9.70428836579736220E-01_DP, 1.39464858438701157E+02_DP, 2.51249847493356437E+00_DP, &
       1.80152800000000016E-02_DP, -2.86514980069441094E+02_DP, -1.82475795031121748E+02_DP, &
       -2.92135933451655311E-02_DP])
  CALL check_case('pure_CO2_3_roots',6.40000000000000000E+06_DP,2.98149999999999977E+02_DP, &
       [1.00000000000000000E+00_DP], [3], &
       [4.75527598098266946E-01_DP, 5.42919259620576759E+03_DP, 2.38936051562717751E+02_DP, &
       4.40095000000000000E-02_DP, -4.56496051379661913E+03_DP, -3.26481596626986902E+03_DP, &
       -4.01903305344762929E-01_DP])
  CALL check_case('pure_CO2_dense',8.00000000000000000E+06_DP,2.98149999999999977E+02_DP, &
       [1.00000000000000000E+00_DP], [3], &
       [1.97307548749259515E-01_DP, 1.63560069752292748E+04_DP, 7.19819688976352722E+02_DP, &
       4.40095000000000000E-02_DP, -1.02833710635272528E+04_DP, -8.29353096889045628E+03_DP, &
       -5.80902472272911918E-01_DP])
  CALL check_case('pure_H2',9.30000000000000000E+06_DP,4.23149999999999977E+02_DP, &
       [1.00000000000000000E+00_DP], [1], &
       [1.02848522374310924E+00_DP, 2.57013752016503440E+03_DP, 5.18108882415028926E+00_DP, &
       2.01587999999999984E-03_DP, 3.66952619873700456E+01_DP, -6.35232996481342198E+01_DP, &
       2.72868616361258663E-02_DP])
  CALL check_case('low_pressure',1.00000000000000000E+00_DP,2.98149999999999977E+02_DP, &
       [7.80000000000000027E-01_DP, 2.09999999999999992E-01_DP, 1.00000000000000002E-02_DP], [5, 4, 2], &
       [9.99999993786579666E-01_DP, 4.03395457957500395E-04_DP, 1.15977617341957032E-05_DP, &
       2.87503528000000001E-02_DP, -8.50635938165518745E-05_DP, -6.96607917990950068E-05_DP, &
       -4.50806215471273633E-09_DP, -9.19830626257568134E-09_DP, -7.65487708131122611E-08_DP])
  CALL check_case('wet_H2_kij0',9.30000000000000000E+06_DP,4.23149999999999977E+02_DP, &
       [9.49999999999999956E-01_DP, 5.00000000000000028E-02_DP, 0.00000000000000000E+00_DP, &
       0.00000000000000000E+00_DP], [1, 2, 3, 4], &
       [1.02031042399445115E+00_DP, 2.59072964493389418E+03_DP, 7.29510607068710648E+00_DP, &
       2.81584999999999995E-03_DP, -3.86658686567863086E+01_DP, -1.10123319624624102E+02_DP, &
       2.83127642129666623E-02_DP, -1.67644631266731736E-01_DP, -5.06346448702255300E-02_DP, &
       2.33580318269365709E-03_DP])
  k4=0.0_DP
  k4(1,2)=1.19999999999999996E-01_DP
  k4(2,1)=k4(1,2)
  k4(1,3)=-2.00000000000000004E-02_DP
  k4(3,1)=k4(1,3)
  k4(2,3)=8.00000000000000017E-02_DP
  k4(3,2)=k4(2,3)
  k4(3,4)=2.99999999999999989E-02_DP
  k4(4,3)=k4(3,4)
  CALL check_case('wet_H2_interactions',9.30000000000000000E+06_DP,4.23149999999999977E+02_DP, &
       [9.39999999999999947E-01_DP, 5.00000000000000028E-02_DP, 8.00000000000000017E-03_DP, &
       2.00000000000000004E-03_DP], [1, 2, 3, 4], &
       [1.02072825107017273E+00_DP, 2.58966915014461711E+03_DP, 8.31740822008039693E+00_DP, &
       3.21176480000000004E-03_DP, -3.76836938977166866E+01_DP, -1.10611171182315147E+02_DP, &
       2.85438171273779961E-02_DP, -1.49515069295257264E-01_DP, -5.28467472568317428E-02_DP, &
       8.50671688384057006E-04_DP],k4)
  k5=0.0_DP
  k5(1,3)=4.00000000000000008E-02_DP
  k5(3,1)=k5(1,3)
  k5(1,5)=1.19999999999999996E-01_DP
  k5(5,1)=k5(1,5)
  k5(2,5)=8.00000000000000017E-02_DP
  k5(5,2)=k5(2,5)
  k5(3,4)=-2.99999999999999989E-02_DP
  k5(4,3)=k5(3,4)
  CALL check_case('five_component',9.30000000000000000E+06_DP,4.23149999999999977E+02_DP, &
       [1.49999999999999994E-01_DP, 3.49999999999999978E-01_DP, 1.00000000000000006E-01_DP, &
       2.99999999999999989E-01_DP, 1.00000000000000006E-01_DP], [1, 3, 7, 6, 2], &
       [9.00207300592677062E-01_DP, 2.93637749964610566E+03_DP, 7.55473053026774863E+01_DP, &
       2.57280629999999989E-02_DP, -1.50806305468183359E+03_DP, -1.15696590738470377E+03_DP, &
       1.24357862500642763E-01_DP, -1.41765551238051624E-01_DP, -2.47333884794191716E-01_DP, &
       -3.58974294024609342E-02_DP, -4.23988946685782686E-01_DP],k5)

  ! Preserve the original ideal path, including no dependence on PR
  ! data and exactly zero residual caloric corrections.
  CALL make_params([1,2],par)
  y=[0.95_DP,0.05_DP]
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,9.3E6_DP,423.15_DP,y,MW(1:2),ideal,l0,f0,c0,ierr)
  CALL check(ierr==GasEOSOK,'ideal without PR data')
  CALL EvaluateGasMixtureEOS(GasEOSIdeal,9.3E6_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,PRData=par)
  CALL check(ierr==GasEOSOK,'ideal ignores PR data')
  CALL check(ALL(l==l0) .AND. ALL(f==f0) .AND. ALL(c==c0) .AND. &
       prop%MolarDensity==ideal%MolarDensity,'unchanged ideal outputs')
  CALL check(prop%ResidualMolarEnthalpyJMol==0.0_DP .AND. &
       prop%ResidualMolarInternalEnergyJMol==0.0_DP,'ideal residual energies zero')
  dy=[-0.02_DP,0.02_DP]
  CALL EvaluateGasEOSDirectionalDerivative(GasEOSIdeal,9.3E6_DP,423.15_DP,y,MW(1:2),1.0E5_DP,1.0_DP,dy, &
       dprop,dl,df,dc,ierr,PRData=par)
  CALL check(ierr==GasEOSOK,'ideal differential accepts unused PR data')
  CALL check(dprop%dResidualMolarEnthalpyJMol==0.0_DP .AND. &
       dprop%dResidualMolarInternalEnergyJMol==0.0_DP,'ideal residual-energy derivatives zero')

  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr)
  CALL check(ierr==GasEOSUnsupported,'PR without data must not fall back to ideal')
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,0.0_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'zero pressure rejected')
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,-1.0_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'negative temperature rejected')
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,0.9_DP*y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'unnormalized gas rejected')
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,[1.1_DP,-0.1_DP],MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'negative fraction rejected')
  CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,9.3E6_DP,423.15_DP,y,MW(1:2),1.0E5_DP,1.0_DP,y, &
       dprop,dl,df,dc,ierr,par)
  CALL check(ierr==GasEOSInvalidDirection,'non-tangent composition derivative rejected')
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,1.1E9_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSOutOfRange,'pressure outside numerical envelope')
  ALLOCATE(par%BinaryInteraction(2,2))
  par%BinaryInteraction=0.0_DP
  par%BinaryInteraction(1,2)=0.12_DP
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'asymmetric kij rejected')
  par%BinaryInteraction(2,1)=0.12_DP
  par%BinaryInteraction(1,1)=0.1_DP
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'nonzero kij diagonal rejected')
  par%BinaryInteraction=0.0_DP
  par%CriticalPressurePa(2)=-1.0_DP
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidState,'invalid critical pressure rejected')
  CALL make_params([1],par)
  CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP,y,MW(1:2),prop,l,f,c,ierr,par)
  CALL check(ierr==GasEOSInvalidSize,'parameter size mismatch rejected')
  WRITE(*,'(A,ES13.5)') 'Maximum reference scaled error: ',maxReference
  WRITE(*,'(A,ES13.5)') 'Maximum derivative error/allowance: ',maxDerivative
  WRITE(*,'(A,ES13.5)') 'Maximum thermodynamic closure error: ',maxIdentity
  WRITE(*,'(A)') 'PASS: PR vapor/dense roots, mixing, ideal limit, fugacity, departures and analytic derivatives.'

CONTAINS
  SUBROUTINE make_params(ids,pr)
    INTEGER, INTENT(IN) :: ids(:)
    TYPE(GasPRParameters), INTENT(OUT) :: pr
    pr%CriticalTemperatureK=TC(ids)
    pr%CriticalPressurePa=PC(ids)
    pr%AcentricFactor=OMEGA(ids)
  END SUBROUTINE make_params

  SUBROUTINE check_case(label,p,t,y,ids,ref,kij)
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP), INTENT(IN) :: p,t,y(:),ref(:)
    INTEGER, INTENT(IN) :: ids(:)
    REAL(DP), OPTIONAL, INTENT(IN) :: kij(:,:)
    TYPE(GasPRParameters) :: pr
    REAL(DP) :: mass(SIZE(y)),w(6+3*SIZE(y)),wr(6+3*SIZE(y))
    REAL(DP) :: dy(SIZE(y)),err
    REAL(DP) :: d(6+3*SIZE(y)),dPress,dt
    INTEGER :: n,j,first,last,zero
    n=SIZE(y)
    mass=MW(ids)
    CALL make_params(ids,pr)
    IF (PRESENT(kij)) pr%BinaryInteraction=kij
    CALL eval(pr,p,t,y,mass,w)
    wr(:6+n)=ref
    wr(7+n:6+2*n)=p*y*EXP(ref(7:6+n))
    wr(7+2*n:6+3*n)=ref(2)*y
    ! ln(phi) at dilute pressures can be of order 1e-9; retain absolute
    ! tolerances small enough to detect loss of the ideal limit.
    DO j=1,SIZE(w)
      err=ABS(w(j)-wr(j))/MAX(ABS(wr(j)),1.0E-7_DP)
      maxReference=MAX(maxReference,err)
      IF (err>2.0E-8_DP) THEN
        WRITE(*,*) TRIM(label),' reference index/actual/expected/error: ',j,w(j),wr(j),err
        CALL check(.FALSE.,'independent high-precision reference')
      END IF
    END DO
    WRITE(*,'(A,A,A,F12.8,A,ES14.6)') 'PASS ',TRIM(label),': Z=',w(1),' H^R (J/mol)=',w(5)

    ! Check P, T, composition and simultaneous directions separately.
    dy=0.0_DP
    CALL fd_check(pr,p,t,y,mass,p,0.0_DP,dy,w,.FALSE.)
    CALL derivative(pr,p,t,y,mass,p,0.0_DP,dy,d)
    CALL identity(DOT_PRODUCT(y,d(7:6+n))-(w(1)-1.0_DP),'Gibbs pressure identity')
    CALL fd_check(pr,p,t,y,mass,0.0_DP,t,dy,w,.FALSE.)
    CALL derivative(pr,p,t,y,mass,0.0_DP,t,dy,d)
    CALL identity(DOT_PRODUCT(y,d(7:6+n))+w(5)/(GasConstantSI*t),'Gibbs caloric identity')
    first=0
    last=0
    zero=0
    DO j=1,n
      IF (y(j)>0.0_DP) THEN
        IF (first==0) first=j
        last=j
      ELSE
        zero=j
      END IF
    END DO
    IF (first/=last) THEN
      dy(first)=-0.3_DP*MIN(y(first),y(last))
      dy(last)=-dy(first)
      CALL fd_check(pr,p,t,y,mass,0.0_DP,0.0_DP,dy,w,.FALSE.)
      CALL derivative(pr,p,t,y,mass,0.0_DP,0.0_DP,dy,d)
      CALL identity(DOT_PRODUCT(y,d(7:6+n)),'Gibbs-Duhem composition identity')
    END IF
    dPress=0.07_DP*p
    dt=7.0_DP
    CALL fd_check(pr,p,t,y,mass,dPress,dt,dy,w,.FALSE.)

    IF (zero>0) THEN
      ! One-sided insertion of an absent species. Its partial fugacity
      ! coefficient remains well-defined; its partial pressure is zero.
      dy=0.0_DP
      dy(first)=-0.01_DP
      dy(zero)=0.01_DP
      CALL check(w(6+n+zero)==0.0_DP .AND. w(6+2*n+zero)==0.0_DP,'absent gas exactly zero')
      CALL fd_check(pr,p,t,y,mass,0.0_DP,0.0_DP,dy,w,.TRUE.)
      CALL derivative(pr,p,t,y,mass,0.0_DP,0.0_DP,dy,d)
      CALL check(d(6+n+zero)>0.0_DP,'insertion partial fugacity derivative')
    END IF
    ! Explicit zero kij and omitted kij give identical values.
    IF (.NOT.PRESENT(kij)) THEN
      ALLOCATE(pr%BinaryInteraction(n,n))
      pr%BinaryInteraction=0.0_DP
      CALL eval(pr,p,t,y,mass,wr)
      CALL check(ALL(w==wr),'zero kij default identical to explicit zero')
    END IF
  END SUBROUTINE check_case

  SUBROUTINE eval(pr,p,t,y,mass,w)
    TYPE(GasPRParameters), INTENT(IN) :: pr
    REAL(DP), INTENT(IN) :: p,t,y(:),mass(:)
    REAL(DP), INTENT(OUT) :: w(:)
    TYPE(GasMixtureProperties) :: q
    REAL(DP) :: l(SIZE(y)),f(SIZE(y)),c(SIZE(y))
    INTEGER(I4B) :: status
    CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,p,t,y,mass,q,l,f,c,status,PRData=pr)
    IF (status/=GasEOSOK) WRITE(*,*) 'PR value status, P,T:',status,p,t
    CALL check(status==GasEOSOK,'PR value evaluation')
    w=[q%CompressibilityFactor,q%MolarDensity,q%MassDensity,q%MixtureMolarMass, &
       q%ResidualMolarEnthalpyJMol,q%ResidualMolarInternalEnergyJMol,l,f,c]
    CALL identity((SUM(c)-q%MolarDensity)/MAX(q%MolarDensity,1.0_DP),'species density closure')
    CALL identity((q%ResidualMolarEnthalpyJMol-q%ResidualMolarInternalEnergyJMol)/ &
       (GasConstantSI*t)-(q%CompressibilityFactor-1.0_DP),'residual H-U identity')
  END SUBROUTINE eval

  SUBROUTINE derivative(pr,p,t,y,mass,dPress,dt,dy,w)
    TYPE(GasPRParameters), INTENT(IN) :: pr
    REAL(DP), INTENT(IN) :: p,t,y(:),mass(:),dPress,dt,dy(:)
    REAL(DP), INTENT(OUT) :: w(:)
    TYPE(GasMixtureDifferential) :: dq
    REAL(DP) :: l(SIZE(y)),f(SIZE(y)),c(SIZE(y))
    INTEGER(I4B) :: status
    CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,p,t,y,mass,dPress,dt,dy,dq,l,f,c,status,PRData=pr)
    IF (status/=GasEOSOK) WRITE(*,*) 'PR derivative status, P,T:',status,p,t
    CALL check(status==GasEOSOK,'PR differential evaluation')
    w=[dq%dCompressibilityFactor,dq%dMolarDensity,dq%dMassDensity,dq%dMixtureMolarMass, &
       dq%dResidualMolarEnthalpyJMol,dq%dResidualMolarInternalEnergyJMol,l,f,c]
    CALL identity((SUM(c)-dq%dMolarDensity)/MAX(ABS(dq%dMolarDensity),1.0_DP),'differential density closure')
  END SUBROUTINE derivative

  SUBROUTINE fd_check(pr,p,t,y,mass,dPress,dt,dy,w,onesided)
    TYPE(GasPRParameters), INTENT(IN) :: pr
    REAL(DP), INTENT(IN) :: p,t,y(:),mass(:),dPress,dt,dy(:),w(:)
    LOGICAL, INTENT(IN) :: onesided
    REAL(DP) :: plus(SIZE(w)),minus(SIZE(w)),d(SIZE(w)),fd(SIZE(w)),h,allowance,err
    INTEGER :: j
    h=1.0E-5_DP
    CALL derivative(pr,p,t,y,mass,dPress,dt,dy,d)
    CALL eval(pr,p+h*dPress,t+h*dt,y+h*dy,mass,plus)
    IF (onesided) THEN
      ! Second-order forward difference at simplex boundary.
      CALL eval(pr,p+2.0_DP*h*dPress,t+2.0_DP*h*dt,y+2.0_DP*h*dy,mass,minus)
      fd=(-3.0_DP*w+4.0_DP*plus-minus)/(2.0_DP*h)
    ELSE
      CALL eval(pr,p-h*dPress,t-h*dt,y-h*dy,mass,minus)
      fd=(plus-minus)/(2.0_DP*h)
    END IF
    DO j=1,SIZE(w)
      allowance=3.0E-6_DP*MAX(ABS(d(j)),ABS(fd(j)))+1.0E-8_DP*MAX(ABS(w(j)),1.0_DP)
      err=ABS(d(j)-fd(j))/allowance
      maxDerivative=MAX(maxDerivative,err)
      IF (err>1.0_DP) THEN
        WRITE(*,*) 'FD index/P/T/analytic/numeric/error/allowance:',j,p,t,d(j),fd(j),err
        CALL check(.FALSE.,'directional derivative')
      END IF
    END DO
  END SUBROUTINE fd_check

  SUBROUTINE identity(err,label)
    REAL(DP), INTENT(IN) :: err
    CHARACTER(*), INTENT(IN) :: label
    maxIdentity=MAX(maxIdentity,ABS(err))
    IF (ABS(err)>2.0E-10_DP) THEN
      WRITE(*,*) 'Identity defect: ',err
      CALL check(.FALSE.,label)
    END IF
  END SUBROUTINE identity

  SUBROUTINE check(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 1
    END IF
  END SUBROUTINE check
END PROGRAM TestGasMixturePengRobinson
