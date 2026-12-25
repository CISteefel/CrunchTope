PROGRAM TestMultiphaseThermochemistry
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseThermochemistry
  USE MultiphaseAqueousChemistry
  USE PhaseEquilibrium
  USE GasMixtureEOS, ONLY: GasEOSIdeal
  IMPLICIT NONE

  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,n=nc+ns,iw=2
  REAL(DP), PARAMETER :: ln10=LOG(10.0_DP), h=1.0E-4_DP
  REAL(DP), PARAMETER :: weights(n)=[1.00794_DP,18.01528_DP,44.0095_DP, &
       31.9988_DP,61.0168_DP,60.0089_DP]
  REAL(DP), PARAMETER :: charge(n)=[1.0_DP,0.0_DP,0.0_DP,0.0_DP,-1.0_DP,-2.0_DP]
  REAL(DP), PARAMETER :: ionSize(n)=[9.0_DP,0.0_DP,0.0_DP,0.0_DP,4.0_DP,5.0_DP]
  REAL(DP), PARAMETER :: bdot(n)=[0.04_DP,0.0_DP,0.0_DP,0.0_DP,0.06_DP,0.05_DP]
  REAL(DP), PARAMETER :: mwGas(ng)=[0.0440095_DP,0.01801528_DP,0.0319988_DP]
  REAL(DP), PARAMETER :: dbAq(ns)=[4.5_DP,8.0_DP],dbGas(ng)=[-0.3_DP,0.5_DP,0.5_DP]
  REAL(DP), PARAMETER :: T0=333.15_DP,lnI0=LOG(0.12_DP),lnAw0=LOG(0.96_DP)
  REAL(DP), PARAMETER :: pg0=2.0E5_DP,sg0=0.1_DP,rho0=1010.0_DP
  REAL(DP), PARAMETER :: primary0(nc)=[-6.0_DP,pg0,-3.0_DP,-160.0_DP]
  REAL(DP) :: stoich(ns,nc),gasStoich(ng,nc),fitAq(ns,5),fitGas(ng,5),fitDH(3,5)
  REAL(DP) :: lnk(ns),dk(ns),pvals(3),pder(3),maxerr
  REAL(DP) :: dprim(nc),dtemp,dli,daw,dpg,dsg,drho,dlng(n),dla(nc),dlm(n),dm(n)
  REAL(DP) :: dcomp(nc),dbulk(nc),dlf(ng),dy(ng),df(ng),dg(ng),dgc(nc)
  REAL(DP) :: trialPrim(nc),analyticAq(ns)
  TYPE(AqueousComponentDifferential) :: aqDiff
  TYPE(PhaseEquilibriumDifferential) :: gasDiff
  INTEGER(I4B) :: ierr,model
  INTEGER :: k

  TYPE :: Cell
    REAL(DP) :: dh(3),dDH(3),ka(ns),dka(ns),kg(ng),dkg(ng)
    REAL(DP) :: lng(n),dgdI(n),dgdT(n),la(nc),lm(n),m(n)
    REAL(DP) :: comp(nc),diffComp(nc),bulk(nc)
    TYPE(AqueousComponentProperties) :: aq
    TYPE(PhaseEquilibriumResult) :: gas
    REAL(DP) :: lf(ng),y(ng),f(ng),gm(ng),gc(nc)
  END TYPE

  TYPE(Cell) :: base,plus,minus

  ! Synthetic coefficients deliberately exercise all fit terms. These are
  ! NOT a calibrated thermodynamic dataset or a carbonate equilibrium model.
  stoich(1,:)=[-1.0_DP,1.0_DP,1.0_DP,0.0_DP]
  stoich(2,:)=[-2.0_DP,1.0_DP,1.0_DP,0.0_DP]
  gasStoich=0.0_DP
  gasStoich(1,3)=1.0_DP
  gasStoich(2,iw)=1.0_DP
  gasStoich(3,4)=1.0_DP
  fitAq(1,:)=[0.2_DP,3.0_DP,1.0E-3_DP,30.0_DP,200.0_DP]
  fitAq(2,:)=[-0.1_DP,8.5_DP,2.0E-3_DP,-20.0_DP,110.0_DP]
  fitGas(1,:)=[0.1_DP,-0.7_DP,3.0E-4_DP,15.0_DP,100.0_DP]
  fitGas(2,:)=[0.04_DP,0.5_DP,1.0E-4_DP,5.0_DP,40.0_DP]
  fitGas(3,:)=[0.07_DP,0.1_DP,-2.0E-4_DP,-10.0_DP,80.0_DP]
  fitDH(1,:)=[0.49_DP,3.0E-4_DP,2.0E-6_DP,-1.0E-9_DP,2.0E-12_DP]
  fitDH(2,:)=[0.32_DP,2.0E-4_DP,-1.0E-6_DP,3.0E-9_DP,-1.0E-12_DP]
  fitDH(3,:)=[0.045_DP,1.0E-4_DP,1.0E-7_DP,2.0E-10_DP,1.0E-13_DP]
  maxerr=0.0_DP

  CALL EvaluateEquilibriumConstants(T0,.FALSE.,dbAq,fitAq,EquilibriumAqueousGasSurface,lnk,dk,ierr)
  CALL require(ierr==ThermochemistryOK,'constant aqueous logK')
  CALL close(lnk,-ln10*dbAq,'negative legacy aqueous sign')
  CALL close(dk,[0.0_DP,0.0_DP],'constant logK slope')
  CALL EvaluateEquilibriumConstants(T0,.TRUE.,dbAq,fitAq,EquilibriumMineral,lnk,dk,ierr)
  CALL require(ierr==ThermochemistryOK,'mineral fit')
  analyticAq=ln10*(fitAq(:,1)*LOG(T0)+fitAq(:,2)+fitAq(:,3)*T0+fitAq(:,4)/T0+fitAq(:,5)/T0**2)
  CALL close(lnk,analyticAq,'positive legacy mineral sign')
  CALL EvaluateDebyeHuckelParameters(T0,.FALSE.,fitDH(:,1),fitDH,pvals,pder,ierr)
  CALL require(ierr==ThermochemistryOK,'constant DH')
  CALL close(pvals,fitDH(:,1),'constant DH values')
  CALL close(pder,[0.0_DP,0.0_DP,0.0_DP],'constant DH slopes')
  CALL require(SelectActivityModel(0_I4B,.TRUE.,iw,ionSize)==ActivityUnity,'unity model selection')
  CALL require(SelectActivityModel(1_I4B,.FALSE.,iw,ionSize)==ActivityHelgeson,'Helgeson model selection')
  CALL require(SelectActivityModel(1_I4B,.TRUE.,iw,ionSize)==ActivityWateq,'WATEQ model selection')
  trialPrim=0.0_DP
  trialPrim(iw)=1.0_DP
  CALL require(SelectActivityModel(1_I4B,.TRUE.,iw,trialPrim)==ActivityDavies,'Davies skips water index')

  DO model=ActivityUnity,ActivityWateq
    CALL evaluate(model,T0,lnI0,lnAw0,primary0,pg0,sg0,rho0,base)
    CALL close(base%ka,-analyticAq,'aqueous fit value')
    CALL close([base%la(iw)],[lnAw0],'water activity is not molality times activity')
    CALL require(MINVAL(base%y(1:2))>0.05_DP,'two appreciable gas mole fractions')
    CALL close([base%m(iw)],[1000.0_DP/weights(iw)],'solvent reference')
    CALL require(ABS(base%m(4)/EXP(primary0(4))-1.0_DP)<1.0E-13_DP,'extremely dilute O2')
    CALL close(base%comp,base%m(1:nc)+MATMUL(TRANSPOSE(stoich),base%m(nc+1:n)),'component totals')
    CALL close([base%comp(iw)-base%diffComp(iw)],[base%m(iw)],'solvent excluded from diffusing total')
    IF (model==ActivityUnity) THEN
      CALL close(base%lng([1,3,4,5,6]),[0.0_DP,0.0_DP,0.0_DP,0.0_DP,0.0_DP],'unity solutes')
    ELSE
      CALL close([base%lng(3)],[0.1_DP*ln10*EXP(lnI0)],'neutral activity')
    END IF
    ! One direction for each independent variable, plus a mixed direction.
    ! Both the H2O primary placeholder and the mechanical pressure change
    ! in direction 2. Only mechanical P may influence the gas EOS directly.
    DO k=1,10
      dprim=0.0_DP
      dtemp=0.0_DP
      dli=0.0_DP
      daw=0.0_DP
      dpg=0.0_DP
      dsg=0.0_DP
      drho=0.0_DP
      IF (k<=nc) dprim(k)=0.3_DP
      IF (k==2) THEN
        dpg=5.0E4_DP
        dprim(iw)=dpg
      END IF
      IF (k==5) dtemp=12.0_DP
      IF (k==6) dli=0.4_DP
      IF (k==7) daw=0.18_DP
      IF (k==8) dsg=0.05_DP
      IF (k==9) drho=25.0_DP
      IF (k==10) THEN
        dprim=[0.1_DP,2.0E4_DP,-0.4_DP,0.7_DP]
        dpg=dprim(iw)
        dtemp=-15.0_DP
        dli=-0.25_DP
        daw=-0.2_DP
        dsg=0.03_DP
        drho=-12.0_DP
      END IF
      dlng=base%dgdI*dli+base%dgdT*dtemp
      dlng(iw)=daw
      CALL EvaluateSpeciationDifferential(iw,base%m,stoich,dprim,dlng,base%dka*dtemp,dla,dlm,dm,ierr)
      CALL require(ierr==ThermochemistryOK,'speciation differential')
      CALL require(dm(iw)==0.0_DP,'no independent free solvent derivative')
      CALL EvaluateAqueousComponentsDifferential(iw,base%aq,base%comp,weights,stoich,dm,drho,aqDiff,dcomp,dbulk,ierr)
      CALL require(ierr==AqueousChemistryOK,'aqueous component differential')
      CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,pg0,T0,gasStoich,mwGas,base%gas,base%y, &
            dpg,dtemp,dsg,dla,base%dkg*dtemp,gasDiff,dlf,dy,df,dg,dgc,ierr)
      CALL require(ierr==PhaseEquilibriumOK,'gas differential')
      CALL evaluate(model,T0+h*dtemp,lnI0+h*dli,lnAw0+h*daw,primary0+h*dprim, &
                    pg0+h*dpg,sg0+h*dsg,rho0+h*drho,plus)
      CALL evaluate(model,T0-h*dtemp,lnI0-h*dli,lnAw0-h*daw,primary0-h*dprim, &
                    pg0-h*dpg,sg0-h*dsg,rho0-h*drho,minus)
      CALL close(base%dka*dtemp,(plus%ka-minus%ka)/(2*h),'temperature-dependent aqueous K')
      CALL close(base%dkg*dtemp,(plus%kg-minus%kg)/(2*h),'temperature-dependent gas K')
      CALL close(base%dDH*dtemp,(plus%dh-minus%dh)/(2*h),'DH temperature fit')
      CALL close(dlng,(plus%lng-minus%lng)/(2*h),'activity derivative')
      CALL close(dla,(plus%la-minus%la)/(2*h),'primary log activity derivative')
      CALL close(dlm,(plus%lm-minus%lm)/(2*h),'secondary mass-action derivative')
      CALL close(dm,(plus%m-minus%m)/(2*h),'species molality derivative')
      CALL close(dcomp,(plus%comp-minus%comp)/(2*h),'component derivative')
      CALL close(dbulk,(plus%bulk-minus%bulk)/(2*h),'aqueous component mol/m3 derivative')
      CALL close([aqDiff%dWaterMassFraction],[(plus%aq%WaterMassFraction-minus%aq%WaterMassFraction)/(2*h)],'xgram derivative')
      CALL close(dlf,(plus%lf-minus%lf)/(2*h),'gas log fugacity derivative')
      CALL close(dy,(plus%y-minus%y)/(2*h),'mixed gas composition derivative')
      CALL close(df,(plus%f-minus%f)/(2*h),'mixed gas EOS fugacity derivative')
      CALL close(dg,(plus%gm-minus%gm)/(2*h),'gas species derivative')
      CALL close(dgc,(plus%gc-minus%gc)/(2*h),'gas component derivative')
      CALL close([gasDiff%dLogPressureGap],[(plus%gas%LogPressureGap-minus%gas%LogPressureGap)/(2*h)],'phase gap derivative')
      CALL close([gasDiff%dConstraintResidual], &
                 [(plus%gas%ConstraintResidual-minus%gas%ConstraintResidual)/(2*h)],'phase constraint derivative')
      IF (k==4 .OR. k==10) THEN
        CALL require(ABS(dm(4)/base%m(4)-dprim(4))<1.0E-12_DP,'trace O2 log derivative')
      END IF
    END DO
  END DO

  WRITE(*,'(A,ES12.4)') 'Maximum scaled derivative discrepancy: ',maxerr
  WRITE(*,'(A)') 'PASS: legacy equilibrium signs, thermal fits, activities, water and component totals, and mixed-gas derivatives.'

CONTAINS
  SUBROUTINE evaluate(mdl,temp,li,aw,prim,pg,sg,rho,c)
    INTEGER(I4B), INTENT(IN) :: mdl
    REAL(DP), INTENT(IN) :: temp,li,aw,prim(nc),pg,sg,rho
    TYPE(Cell), INTENT(OUT) :: c
    INTEGER(I4B) :: err
    CALL EvaluateEquilibriumConstants(temp,.TRUE.,dbAq,fitAq,EquilibriumAqueousGasSurface,c%ka,c%dka,err)
    CALL require(err==ThermochemistryOK,'aqueous logK')
    CALL EvaluateEquilibriumConstants(temp,.TRUE.,dbGas,fitGas,EquilibriumAqueousGasSurface,c%kg,c%dkg,err)
    CALL require(err==ThermochemistryOK,'gas logK')
    CALL EvaluateDebyeHuckelParameters(temp,.TRUE.,fitDH(:,1),fitDH,c%dh,c%dDH,err)
    CALL require(err==ThermochemistryOK,'Debye-Huckel fit')
    CALL EvaluateLogActivities(mdl,iw,EXP(li),aw,charge,ionSize,bdot,c%dh,c%dDH,c%lng,c%dgdI,c%dgdT,err)
    CALL require(err==ThermochemistryOK,'activities')
    CALL EvaluateAqueousSpeciation(iw,weights(iw),prim,c%lng,c%ka,stoich,c%la,c%lm,c%m,err)
    CALL require(err==ThermochemistryOK,'aqueous speciation')
    CALL EvaluateAqueousComponents(iw,c%m,weights,stoich,rho,c%aq,c%comp,c%diffComp,c%bulk,err)
    CALL require(err==AqueousChemistryOK,'aqueous component totals')
    CALL EvaluatePhaseEquilibrium(GasEOSIdeal,pg,sg,temp,c%la,c%kg,gasStoich,mwGas,c%gas, &
         c%lf,c%y,c%f,c%gm,c%gc,err)
    CALL require(err==PhaseEquilibriumOK,'mixed gas equilibrium')
  END SUBROUTINE

  SUBROUTINE require(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.condition) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE close(actual,expected,label)
    REAL(DP), INTENT(IN) :: actual(:),expected(:)
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP) :: discrepancy
    ! Mixed relative/absolute tolerance; explicit trace-species tests above.
    discrepancy=MAXVAL(ABS(actual-expected)/(2.0E-6_DP*MAX(1.0_DP,ABS(actual),ABS(expected))))
    maxerr=MAX(maxerr,discrepancy)
    IF (discrepancy>1.0_DP) THEN
      WRITE(*,'(A,ES14.5)') 'FAIL: '//label//' scaled discrepancy: ',discrepancy
      WRITE(*,*) 'actual  : ',actual
      WRITE(*,*) 'expected: ',expected
      ERROR STOP 2
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseThermochemistry
