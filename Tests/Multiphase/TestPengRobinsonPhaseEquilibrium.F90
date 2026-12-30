PROGRAM TestPengRobinsonPhaseEquilibrium
  USE crunchtype, ONLY: DP,I4B
  USE GasMixtureEOS
  USE PhaseEquilibrium
  USE MultiphaseThermochemistry, ONLY: EvaluateIAPWS95WaterGas
  IMPLICIT NONE
  CALL CheckCase("pure_water_at_93bar", 9.3000000000000000e+06_DP, 0.0000000000000000e+00_DP, 4.2314999999999998e+02_DP, &
    [1.5688749691228083e+00_DP], &
    RESHAPE([6.4709600000000000e+02_DP, 2.2064000000000000e+07_DP, 3.4429999999999999e-01_DP, &
      1.8015280000000002e-02_DP], [4,1]), &
    RESHAPE([0.0000000000000000e+00_DP], [1,1]), &
    9.6923271011755019e-01_DP, &
    [1.5992547961562178e+00_DP, 2.9333446969970387e+00_DP, 0.0000000000000000e+00_DP, 1.0000000000000000e+00_DP, &
      6.2453122458422917e-02_DP, 4.2325321111642719e+04_DP, 7.6250251091615485e+02_DP, 1.8015280000000002e-02_DP, &
      -3.9537232584912403e+04_DP, -3.6238694353988220e+04_DP, 4.8374947686446336e+05_DP, 4.2325321111642719e+04_DP])
  CALL CheckCase("wet_H2_trace", 9.3000000000000000e+06_DP, 4.0000000000000001e-03_DP, 4.2314999999999998e+02_DP, &
    [4.4773368144782069e+00_DP, 1.5688749691228083e+00_DP, -2.0000000000000000e+01_DP, -1.4000000000000000e+02_DP], &
    RESHAPE([3.3145000000000003e+01_DP, 1.2964000000000000e+06_DP, -2.1900000000000000e-01_DP, &
      2.0158799999999998e-03_DP, 6.4709600000000000e+02_DP, 2.2064000000000000e+07_DP, 3.4429999999999999e-01_DP, &
      1.8015280000000002e-02_DP, 3.0412819999999999e+02_DP, 7.3773000000000000e+06_DP, 2.2394000000000000e-01_DP, &
      4.4009500000000000e-02_DP, 1.5458099999999999e+02_DP, 5.0430000000000000e+06_DP, 2.2200000000000001e-02_DP, &
      3.1998800000000001e-02_DP], [4,4]), &
    RESHAPE([0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP], [4,4]), &
    1.0175261160139824e+00_DP, &
    [4.5136849232888716e+00_DP, 1.8914569864384667e-02_DP, 4.0000000000000001e-03_DP, 9.3735871460730724e-01_DP, &
      6.2641285368839353e-02_DP, 2.3853419284072615e-11_DP, 1.7299928860999229e-63_DP, 1.0179297838943671e+00_DP, &
      2.5967886039886243e+03_DP, 7.8373754296642000e+00_DP, 3.0181029821318996e-03_DP, -6.0869621592916630e+01_DP, &
      -1.2395135015976955e+02_DP, 8.9730792161756307e+06_DP, 4.8779423274887091e+05_DP, 2.0986787067382132e-04_DP, &
      1.6107429462003605e-56_DP, 2.4341224279416806e+03_DP, 1.6266617598500139e+02_DP, 6.1942287363042260e-08_DP, &
      4.4924258116056699e-60_DP])
  CALL CheckCase("wet_H2_with_kij", 9.3000000000000000e+06_DP, 4.0000000000000001e-03_DP, 4.2314999999999998e+02_DP, &
    [4.4773368144782069e+00_DP, 1.5688749691228083e+00_DP, -2.0000000000000000e+01_DP, -1.4000000000000000e+02_DP], &
    RESHAPE([3.3145000000000003e+01_DP, 1.2964000000000000e+06_DP, -2.1900000000000000e-01_DP, &
      2.0158799999999998e-03_DP, 6.4709600000000000e+02_DP, 2.2064000000000000e+07_DP, 3.4429999999999999e-01_DP, &
      1.8015280000000002e-02_DP, 3.0412819999999999e+02_DP, 7.3773000000000000e+06_DP, 2.2394000000000000e-01_DP, &
      4.4009500000000000e-02_DP, 1.5458099999999999e+02_DP, 5.0430000000000000e+06_DP, 2.2200000000000001e-02_DP, &
      3.1998800000000001e-02_DP], [4,4]), &
    RESHAPE([0.0000000000000000e+00_DP, 1.2000000000000000e-01_DP, -2.0000000000000000e-02_DP, &
      0.0000000000000000e+00_DP, 1.2000000000000000e-01_DP, 0.0000000000000000e+00_DP, 8.0000000000000002e-02_DP, &
      0.0000000000000000e+00_DP, -2.0000000000000000e-02_DP, 8.0000000000000002e-02_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP], [4,4]), &
    1.0189924923028186e+00_DP, &
    [4.5123625134410563e+00_DP, 2.0236979712199954e-02_DP, 4.0000000000000001e-03_DP, 9.3862662696609167e-01_DP, &
      6.1373373010033719e-02_DP, 2.3874598841623250e-11_DP, 1.7343959968410052e-63_DP, 1.0194507127856458e+00_DP, &
      2.5929144286481041e+03_DP, 7.7730833300803965e+00_DP, 2.9978171451393145e-03_DP, -4.7506877022609920e+01_DP, &
      -1.1593963625744938e+02_DP, 8.9853020015108697e+06_DP, 4.8854019722885214e+05_DP, 2.1013452061301033e-04_DP, &
      1.6128468955639699e-56_DP, 2.4337785241736806e+03_DP, 1.5913590441251856e+02_DP, 6.1904791814630238e-08_DP, &
      4.4971404051985539e-60_DP])
  CALL CheckCase("mixed_five_species", 8.0000000000000000e+06_DP, 8.0000000000000002e-02_DP, 4.5000000000000000e+02_DP, &
    [2.4849066497880004e+00_DP, 3.4011973816621555e+00_DP, 1.6094379124341003e+00_DP, 2.9957322735539909e+00_DP, &
      1.0986122886681098e+00_DP], &
    RESHAPE([3.3145000000000003e+01_DP, 1.2964000000000000e+06_DP, -2.1900000000000000e-01_DP, &
      2.0158799999999998e-03_DP, 3.0412819999999999e+02_DP, 7.3773000000000000e+06_DP, 2.2394000000000000e-01_DP, &
      4.4009500000000000e-02_DP, 3.7310000000000002e+02_DP, 9.0000000000000000e+06_DP, 1.0000000000000001e-01_DP, &
      3.4080899999999997e-02_DP, 1.9056399999999999e+02_DP, 4.5992000000000000e+06_DP, 1.1420000000000000e-02_DP, &
      1.6042460000000001e-02_DP, 6.4709600000000000e+02_DP, 2.2064000000000000e+07_DP, 3.4429999999999999e-01_DP, &
      1.8015280000000002e-02_DP], [4,5]), &
    RESHAPE([0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 4.0000000000000001e-02_DP, &
      0.0000000000000000e+00_DP, 1.2000000000000000e-01_DP, 0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, 8.0000000000000002e-02_DP, 4.0000000000000001e-02_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, -2.9999999999999999e-02_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP, -2.9999999999999999e-02_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 1.2000000000000000e-01_DP, 8.0000000000000002e-02_DP, 0.0000000000000000e+00_DP, &
      0.0000000000000000e+00_DP, 0.0000000000000000e+00_DP], [5,5]), &
    9.4485342225681612e-01_DP, &
    [4.3056401699537217e+00_DP, 7.6386464720159530e-02_DP, 7.6386464720159530e-02_DP, 1.5017665423628515e-01_DP, &
      4.4230393223403974e-01_DP, 7.8910504636488826e-02_DP, 2.7584187967576745e-01_DP, 5.2767029217418861e-02_DP, &
      9.4141042695964894e-01_DP, 2.2712465674137061e+03_DP, 6.3216625873029834e+01_DP, 2.7833449164004820e-02_DP, &
      -1.0702018916812331e+03_DP, -8.5098852499533200e+02_DP, 1.3031584973129353e+06_DP, 3.2171071420717603e+06_DP, &
      5.3330524598517804e+05_DP, 2.1561059844656512e+06_DP, 3.1715599598592456e+05_DP, 3.4108821043983767e+02_DP, &
      1.0045812878401472e+03_DP, 1.7922521278850860e+02_DP, 6.2650492236253137e+02_DP, 1.1984693398268132e+02_DP])
  CALL CheckSteam()
  CALL CheckGuards()
  PRINT *, 'PASS: PR bubble phase appearance/disappearance, independent reference values, analytical Jacobian and guards.'
CONTAINS
  SUBROUTINE Require(ok, msg)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: msg
    IF (.NOT.ok) THEN
      PRINT *, 'FAIL: ',msg
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE SetPR(par, props, kij)
    TYPE(GasPRParameters), INTENT(OUT) :: par
    REAL(DP), INTENT(IN) :: props(:,:), kij(:,:)
    par%CriticalTemperatureK=props(1,:)
    par%CriticalPressurePa=props(2,:)
    par%AcentricFactor=props(3,:)
    par%BinaryInteraction=kij
  END SUBROUTINE

  SUBROUTINE Eval(model,P,S,T,a,k,nu,mw,par,st,v,cache)
    INTEGER(I4B), INTENT(IN) :: model
    REAL(DP), INTENT(IN) :: P,S,T,a(:),k(:),nu(:,:),mw(:)
    TYPE(GasPRParameters), INTENT(IN) :: par
    TYPE(PhaseEquilibriumResult), INTENT(OUT) :: st
    REAL(DP), INTENT(OUT) :: v(:)
    LOGICAL, OPTIONAL, INTENT(IN) :: cache
    REAL(DP) :: l(SIZE(k)),y(SIZE(k)),f(SIZE(k)),c(SIZE(k)),b(SIZE(a))
    INTEGER(I4B) :: ierr
    CALL EvaluatePhaseEquilibrium(model,P,S,T,a,k,nu,mw,st,l,y,f,c,b,ierr,PRData=par,CachePRDerivatives=cache)
    IF (ierr/=PhaseEquilibriumOK) PRINT *, 'Phase error: ',ierr,P,S,T
    CALL Require(ierr==PhaseEquilibriumOK,'value evaluation')
    CALL Require(ABS(SUM(y)-1.0_DP)<1e-12_DP,'normalized mole fractions')
    CALL Require(MAXVAL(ABS(l-k-MATMUL(nu,a)))<1e-12_DP,'log mass action')
    CALL Require(st%HasGas .EQV. (S>0.0_DP),'gas state')
    v=[st%LnBubblePressureRatio,st%LogPressureGap,st%ConstraintResidual,y, &
       st%Gas%CompressibilityFactor,st%Gas%MolarDensity,st%Gas%MassDensity,st%Gas%MixtureMolarMass, &
       st%Gas%ResidualMolarEnthalpyJMol,st%Gas%ResidualMolarInternalEnergyJMol,f,c,b]
  END SUBROUTINE

  SUBROUTINE CheckDirectional(P,S,T,a,k,nu,mw,par,dSat)
    REAL(DP), INTENT(IN) :: P,S,T,a(:),k(:),nu(:,:),mw(:),dSat
    TYPE(GasPRParameters), INTENT(IN) :: par
    TYPE(PhaseEquilibriumResult) :: st,other
    TYPE(PhaseEquilibriumDifferential) :: d
    INTEGER :: n,nc,j
    INTEGER(I4B) :: ierr
    REAL(DP), PARAMETER :: h=1e-5_DP
    REAL(DP) :: dPress,dTemp,da(SIZE(a)),dk(SIZE(k)),dl(SIZE(k)),dy(SIZE(k)),df(SIZE(k)),dc(SIZE(k)),db(SIZE(a))
    REAL(DP) :: v(9+3*SIZE(k)+SIZE(a))
    REAL(DP) :: vp(SIZE(v)),vm(SIZE(v)),dv(SIZE(v)),fd(SIZE(v)),allow(SIZE(v))
    REAL(DP) :: uncached(SIZE(v)),cachedResponses(2),uncachedResponses(2),changedY(SIZE(k)),changedMW(SIZE(k))
    n=SIZE(k)
    nc=SIZE(a)
    dPress=.15_DP*P
    dTemp=7.0_DP
    DO j=1,nc
      da(j)=.09_DP*(-1.0_DP)**j
    END DO
    DO j=1,n
      dk(j)=.05_DP*j
    END DO
    CALL Eval(GasEOSPengRobinson,P,S,T,a,k,nu,mw,par,st,v)
    CALL EvaluatePhaseEquilibriumDifferential(GasEOSPengRobinson,P,T,nu,mw,st,v(4:3+n), &
      dPress,dTemp,dSat,da,dk,d,dl,dy,df,dc,db,ierr,PRData=par)
    CALL Require(ierr==PhaseEquilibriumOK,'directional evaluation')
    CALL Require(ABS(SUM(dy))<1e-12_DP,'mole-fraction differential sums to zero')
    CALL Require(MAXVAL(ABS(dl-dk-MATMUL(nu,da)))<1e-12_DP,'log activity chain rule')
    dv=[d%dLnBubblePressureRatio,d%dLogPressureGap,d%dConstraintResidual,dy, &
        d%Gas%dCompressibilityFactor,d%Gas%dMolarDensity,d%Gas%dMassDensity,d%Gas%dMixtureMolarMass, &
        d%Gas%dResidualMolarEnthalpyJMol,d%Gas%dResidualMolarInternalEnergyJMol,df,dc,db]
    CALL Require(ALLOCATED(st%PRMechanicalDerivativeState),'mechanical EOS state prepared')
    cachedResponses=[d%Gas%dPRIsothermalCompressibility,d%Gas%dPRResidualMolarCpJMolK]
    CALL Eval(GasEOSPengRobinson,P,S,T,a,k,nu,mw,par,other,uncached,.FALSE.)
    CALL Require(.NOT.ALLOCATED(other%PRMechanicalDerivativeState),'residual-only evaluation does not prepare cache')
    CALL Require(ALL(ABS(v-uncached)<=1e-11_DP*MAX(ABS(v),ABS(uncached),1e-10_DP)), &
        'cached versus uncached phase values')
    CALL EvaluatePhaseEquilibriumDifferential(GasEOSPengRobinson,P,T,nu,mw,other,uncached(4:3+n), &
      dPress,dTemp,dSat,da,dk,d,dl,dy,df,dc,db,ierr,PRData=par)
    CALL Require(ierr==PhaseEquilibriumOK,'uncached directional evaluation')
    uncached=[d%dLnBubblePressureRatio,d%dLogPressureGap,d%dConstraintResidual,dy, &
        d%Gas%dCompressibilityFactor,d%Gas%dMolarDensity,d%Gas%dMassDensity,d%Gas%dMixtureMolarMass, &
        d%Gas%dResidualMolarEnthalpyJMol,d%Gas%dResidualMolarInternalEnergyJMol,df,dc,db]
    uncachedResponses=[d%Gas%dPRIsothermalCompressibility,d%Gas%dPRResidualMolarCpJMolK]
    CALL Require(ALL(ABS(dv-uncached)<=1e-11_DP*MAX(ABS(dv),ABS(uncached),1e-10_DP)), &
        'cached versus uncached phase derivatives')
    CALL Require(ALL(ABS(cachedResponses-uncachedResponses)<= &
        1e-11_DP*MAX(ABS(cachedResponses),ABS(uncachedResponses),1e-10_DP)), &
        'cached versus uncached caloric and compressibility response derivatives')
    ! The EOS cache must refuse use at a changed P, T, composition or mass basis.
    CALL EvaluatePRPreparedDifferential(P+1.0_DP,T,v(4:3+n),mw,st%PRMechanicalDerivativeState, &
        dPress,dTemp,dy,d%Gas,dl,df,dc,ierr)
    CALL Require(ierr==GasEOSInvalidState,'reject stale mechanical pressure')
    CALL EvaluatePRPreparedDifferential(P,T+1.0_DP,v(4:3+n),mw,st%PRMechanicalDerivativeState, &
        dPress,dTemp,dy,d%Gas,dl,df,dc,ierr)
    CALL Require(ierr==GasEOSInvalidState,'reject stale temperature')
    changedMW=mw
    changedMW(1)=1.01_DP*mw(1)
    CALL EvaluatePRPreparedDifferential(P,T,v(4:3+n),changedMW,st%PRMechanicalDerivativeState, &
        dPress,dTemp,dy,d%Gas,dl,df,dc,ierr)
    CALL Require(ierr==GasEOSInvalidState,'reject stale molecular mass')
    IF (n>1) THEN
      changedY=v(4:3+n)
      changedY=0.99_DP*changedY
      changedY(MINLOC(changedY,DIM=1))=changedY(MINLOC(changedY,DIM=1))+0.01_DP
      CALL EvaluatePRPreparedDifferential(P,T,changedY,mw,st%PRMechanicalDerivativeState, &
          dPress,dTemp,dy,d%Gas,dl,df,dc,ierr)
      CALL Require(ierr==GasEOSInvalidState,'reject stale composition')
    END IF
    PRINT *, '  PASS: mechanical cache matches uncached residual and full analytical derivatives.'
    CALL Eval(GasEOSPengRobinson,P+h*dPress,S+h*dSat,T+h*dTemp,a+h*da,k+h*dk,nu,mw,par,other,vp)
    CALL Require(st%ActiveConstraint==other%ActiveConstraint,'FD stays on selected branch (+)')
    CALL Eval(GasEOSPengRobinson,P-h*dPress,S-h*dSat,T-h*dTemp,a-h*da,k-h*dk,nu,mw,par,other,vm)
    CALL Require(st%ActiveConstraint==other%ActiveConstraint,'FD stays on selected branch (-)')
    fd=(vp-vm)/(2*h)
    allow=4e-6_DP*MAX(ABS(fd),ABS(dv))+1e-8_DP*MAX(ABS(v),1.0_DP)
    PRINT '(A,ES12.4)', '  max directional error/allowance: ', MAXVAL(ABS(fd-dv)/allow)
    CALL Require(ALL(ABS(fd-dv)<=allow),'central difference of full phase/EOS/component Jacobian')
  END SUBROUTINE

  SUBROUTINE CheckBubbleCache(T,par,mw,st,y)
    REAL(DP), INTENT(IN) :: T,mw(:),y(:)
    TYPE(GasPRParameters), INTENT(IN) :: par
    TYPE(PhaseEquilibriumResult), INTENT(IN) :: st
    TYPE(GasMixtureDifferential) :: dg
    REAL(DP) :: J(SIZE(y),SIZE(y)),phiT(SIZE(y)),dy(SIZE(y)),dl(SIZE(y)),df(SIZE(y)),dc(SIZE(y)),pb
    REAL(DP) :: err
    INTEGER :: k,n
    INTEGER(I4B) :: ierr
    n=SIZE(y)
    pb=st%PRBubblePressurePa
    CALL Require(ALLOCATED(st%PRBubbleJacobian),'cached bubble Jacobian allocated')
    CALL Require(ALLOCATED(st%PRBubbleTemperatureDerivative),'cached temperature derivative allocated')
    CALL EvaluatePRLogPartialPressureJacobian(pb,T,y,mw,par,J,phiT,ierr)
    CALL Require(ierr==GasEOSOK,'batched derivative evaluation')
    err=0.0_DP
    DO k=1,n
      dy=-y*y(k)
      dy(k)=dy(k)+y(k)
      CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,pb,T,y,mw,pb*y(k),0.0_DP, &
          dy,dg,dl,df,dc,ierr,PRData=par)
      CALL Require(ierr==GasEOSOK,'original EOS direction')
      err=MAX(err,MAXVAL(ABS(J(:,k)-dl)/MAX(ABS(dl),1e-100_DP)))
      J(k,k)=J(k,k)+1.0_DP
    END DO
    dy=0.0_DP
    CALL EvaluateGasEOSDirectionalDerivative(GasEOSPengRobinson,pb,T,y,mw,0.0_DP,1.0_DP, &
        dy,dg,dl,df,dc,ierr,PRData=par)
    CALL Require(ierr==GasEOSOK,'original EOS T direction')
    err=MAX(err,MAXVAL(ABS(phiT-dl)/MAX(ABS(dl),1e-100_DP)))
    CALL Require(MAXVAL(ABS(J-st%PRBubbleJacobian))<1e-12_DP,'cached Jacobian matches fresh evaluation')
    CALL Require(MAXVAL(ABS(phiT-st%PRBubbleTemperatureDerivative))<1e-12_DP,'cached T derivative matches')
    PRINT '(A,ES12.4)', '  max cached/original fugacity derivative discrepancy: ',err
    CALL Require(err<1e-10_DP,'batched versus original EOS derivatives, including trace derivatives')
  END SUBROUTINE CheckBubbleCache

  SUBROUTINE CheckCase(name,P,S,T,l,props,kij,zb,ref)
    CHARACTER(*), INTENT(IN) :: name
    REAL(DP), INTENT(IN) :: P,S,T,l(:),props(:,:),kij(:,:),zb,ref(:)
    TYPE(GasPRParameters) :: par
    TYPE(PhaseEquilibriumResult) :: st
    REAL(DP) :: nu(SIZE(l),SIZE(l)+1),a(SIZE(l)+1),k(SIZE(l)),mw(SIZE(l))
    REAL(DP) :: v(9+3*SIZE(l)+SIZE(l)+1)
    REAL(DP) :: want(SIZE(v)),pb,err
    INTEGER :: j,n
    PRINT *, name
    n=SIZE(l)
    CALL SetPR(par,props,kij)
    mw=props(4,:)
    nu=0.0_DP
    DO j=1,n
      nu(j,j)=1.0_DP
      nu(j,n+1)=(-1.0_DP)**j*.25_DP
    END DO
    DO j=1,n+1
      a(j)=-.2_DP*j
    END DO
    k=l-MATMUL(nu,a)
    want=[ref,MATMUL(TRANSPOSE(nu),ref(10+2*n:9+3*n))]
    CALL Eval(GasEOSPengRobinson,P,S,T,a,k,nu,mw,par,st,v)
    err=MAXVAL(ABS(v-want)/MAX(ABS(want),1e-7_DP))
    PRINT '(A,ES12.4)', '  max scaled reference error: ',err
    CALL Require(err<2e-8_DP,'independent Gibbs-energy fugacity reference')
    CALL Require(MAXVAL(ABS(LOG(v(4:3+n))-LOG(ref(4:3+n))))<1e-8_DP,'trace mole fractions')
    CALL Require(ABS(st%PRBubbleZ-zb)<2e-9_DP,'bubble Z')
    CALL Require(st%PRBubbleResidual<=1e-11_DP,'bubble nonlinear residual')
    CALL Require(st%PRBubbleIterations<=6,'local bubble Newton count')
    pb=st%PRBubblePressurePa
    CALL CheckBubbleCache(T,par,mw,st,v(4:3+n))
    CALL Eval(GasEOSPengRobinson,1.1_DP*pb,0.0_DP,T,a,k,nu,mw,par,st,v)
    CALL Require(st%ActiveConstraint==PhaseConstraintSaturation .AND. st%ConstraintResidual==0.0_DP, &
      'stable gas-free state')
    CALL Eval(GasEOSPengRobinson,.9_DP*pb,0.0_DP,T,a,k,nu,mw,par,st,v)
    CALL Require(st%ActiveConstraint==PhaseConstraintPressure .AND. st%ConstraintResidual<0.0_DP, &
      'supersaturation drives phase appearance')
    CALL Eval(GasEOSPengRobinson,pb,.002_DP,T,a,k,nu,mw,par,st,v)
    CALL Require(ABS(st%ConstraintResidual)<1e-10_DP,'two-phase equilibrium')
    CALL Require(MAXVAL(ABS(LOG(v(10+n:9+2*n)/GasFugacityReferencePa)-l))<1e-9_DP,'equal fugacity on manifold')
    CALL Eval(GasEOSPengRobinson,1.1_DP*pb,.002_DP,T,a,k,nu,mw,par,st,v)
    CALL Require(st%ActiveConstraint==PhaseConstraintSaturation .AND. st%ConstraintResidual>0.0_DP, &
      'undersaturation drives phase disappearance')
    CALL CheckDirectional(.95_DP*pb,.002_DP,T,a,k,nu,mw,par,.0001_DP)
    CALL CheckDirectional(1.1_DP*pb,.002_DP,T,a,k,nu,mw,par,.0001_DP)
    IF (S==0.0_DP) CALL CheckDirectional(P,S,T,a,k,nu,mw,par,0.0_DP)
  END SUBROUTINE

  SUBROUTINE CheckSteam()
    ! Independent Python IAPWS-95 liquid fugacity + molar-Gibbs derivative PR vapor.
    ! Zero capillary pressure, a_w=1, T=150 C: P_g=P_l=P_b.
    TYPE(GasPRParameters) :: par
    TYPE(PhaseEquilibriumResult) :: st
    REAL(DP), PARAMETER :: T=423.15_DP, pref=470470.8739051331_DP
    REAL(DP) :: P,k(1),kt,kp, v(13),nu(1,1),mw(1),a(1)
    INTEGER(I4B) :: ierr
    INTEGER :: j
    CALL SetPR(par,RESHAPE([647.096_DP,22064000.0_DP,.3443_DP,.01801528_DP],[4,1]),RESHAPE([0.0_DP],[1,1]))
    ! Species constants must match the independent reference (see reference_peng_robinson.py).
    nu=1.0_DP
    mw=.01801528_DP
    a=0.0_DP
    P=4.76e5_DP
    DO j=1,12
      CALL EvaluateIAPWS95WaterGas(T,P,k(1),kt,kp,ierr)
      CALL Require(ierr==0,'IAPWS fugacity evaluation')
      CALL Eval(GasEOSPengRobinson,P,.5_DP,T,a,k,nu,mw,par,st,v)
      IF (ABS(st%LogPressureGap)<1e-12_DP) EXIT
      P=st%PRBubblePressurePa
    END DO
    PRINT '(A,F16.6)', '  IAPWS/PR zero-capillary steam pressure (Pa): ',P
    CALL Require(ABS(P-pref)<.1_DP .AND. ABS(st%LogPressureGap)<1e-10_DP,'IAPWS/PR steam coexistence')
  END SUBROUTINE

  SUBROUTINE CheckGuards()
    TYPE(GasPRParameters) :: par
    TYPE(PhaseEquilibriumResult) :: st
    REAL(DP) :: v(17),a(2),k(2),nu(2,2),mw(2),l(2),y(2),f(2),c(2),b(2)
    INTEGER(I4B) :: ierr
    CALL SetPR(par,RESHAPE([33.145_DP,1296400.0_DP,-.219_DP,.00201588_DP, &
                          154.581_DP,5043000.0_DP,.0222_DP,.0319988_DP],[4,2]),RESHAPE([0.0_DP,0.0_DP,0.0_DP,0.0_DP],[2,2]))
    mw=[.00201588_DP,.0319988_DP]
    nu=0
    nu(1,1)=1
    nu(2,2)=1
    a=0
    k=[-200.0_DP,-1000.0_DP]
    CALL Eval(GasEOSPengRobinson,1e5_DP,0.0_DP,423.15_DP,a,k,nu,mw,par,st,v)
    CALL Require(st%PRDiluteBubble .AND. ABS(v(1)+200.0_DP)<1e-12_DP .AND. v(5)==0.0_DP,'dilute log bubble')
    CALL CheckDirectional(1e5_DP,0.0_DP,423.15_DP,a,k,nu,mw,par,0.0_DP)
    CALL EvaluatePhaseEquilibrium(GasEOSPengRobinson,1e5_DP,0.0_DP,423.15_DP,a,k,nu,mw,st,l,y,f,c,b,ierr)
    CALL Require(ierr==PhaseEquilibriumUnsupported,'missing PR parameters')
    k=[1000.0_DP,0.0_DP]
    CALL EvaluatePhaseEquilibrium(GasEOSPengRobinson,1e5_DP,0.0_DP,423.15_DP,a,k,nu,mw,st,l,y,f,c,b,ierr,PRData=par)
    CALL Require(ierr==PhaseEquilibriumNumericRange,'extreme supersaturation guard')
    CALL Eval(GasEOSIdeal,1e5_DP,0.0_DP,423.15_DP,a,k,nu,mw,par,st,v)
    CALL Require(ABS(v(1)-1000.0_DP)<1e-12_DP .AND. v(6)==1.0_DP,'ideal backward compatibility')
  END SUBROUTINE
END PROGRAM
