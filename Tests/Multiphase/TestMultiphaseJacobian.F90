PROGRAM TestMultiphaseJacobian
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseJacobian
  USE MultiphaseResidual, ONLY: EvaluateComponentInventory,EvaluateCellResidual,MultiphaseResidualOK
  USE MultiphaseAqueousChemistry
  USE CapillaryProperties, ONLY: CapillaryParameterSet,EvaluateCapillaryProperties,CapillaryOK
  USE GasMixtureEOS, ONLY: GasEOSIdeal
  USE PhaseEquilibrium
  USE FluidProperties
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  IMPLICIT NONE
  INTEGER(I4B), PARAMETER :: nc=3,ng=2,neq=6
  REAL(DP), PARAMETER :: temp=298.15_DP,dtSec=20.0_DP
  REAL(DP), PARAMETER :: volumes(2)=[0.4_DP,0.8_DP]
  REAL(DP), PARAMETER :: oldInventory(nc,2)=RESHAPE([14000.0_DP,12.0_DP,-2.0_DP, &
       12000.0_DP,10.0_DP,-2.0_DP],[nc,2])
  REAL(DP) :: ul(neq),ur(neq),up(neq),um(neq),stepFD
  REAL(DP) :: rleft(neq),rright(neq),rplusL(neq),rplusR(neq),rminusL(neq),rminusR(neq)
  REAL(DP) :: ll(neq,neq),lr(neq,neq),rl(neq,neq),rr(neq,neq),localL(neq,neq),localR(neq,neq)
  REAL(DP) :: fd(neq),face(nc),gasStoich(ng,nc),aqStoich(1,nc),weights(nc+1),gasMW(ng),lnKeq(ng)
  REAL(DP) :: pureMu(ng)
  TYPE(MultiphaseBlockLayout) :: layout,legacyLayout
  TYPE(JacobianCellState) :: left,right,work
  TYPE(JacobianCellDirection) :: dLeft(neq),dRight(neq),dWork(neq)
  TYPE(JacobianFaceCache) :: cache
  TYPE(DarcyFaceGeometry) :: geo
  TYPE(CapillaryParameterSet) :: material
  TYPE(LiquidReferenceState) :: liquidRef
  INTEGER(I4B) :: ierr
  INTEGER :: k
  REAL(DP) :: maxScaledError

  CALL InitializeMultiphaseBlockLayout(nc,0_I4B,0_I4B,0_I4B,1_I4B,layout,ierr)
  CALL ok(ierr,'layout')
  CALL check(layout%nEquation==neq .AND. layout%Pressure==1 .AND. &
       layout%IonicStrength==4 .AND. layout%WaterActivity==5 .AND. layout%GasSaturation==6,'layout indices')
  CALL InitializeMultiphaseBlockLayout(10_I4B,2_I4B,3_I4B,1_I4B,7_I4B,legacyLayout,ierr)
  CALL ok(ierr,'legacy auxiliary layout')
  CALL check(legacyLayout%Pressure==7 .AND. legacyLayout%IonicStrength==17 .AND. legacyLayout%WaterActivity==18 .AND. &
       legacyLayout%GasSaturation==19,'pressure at original water index; legacy auxiliary positions unchanged')

  ! Manufactured aqueous basis H2O, CO2(aq), H+, secondary HCO3-.
  ! Simple analytic mass action/activity law, not a database model.
  aqStoich(1,:)=[1.0_DP,1.0_DP,-1.0_DP]
  weights(1:nc)=[18.01528_DP,44.0095_DP,1.00794_DP]
  weights(4)=DOT_PRODUCT(aqStoich(1,:),weights(1:nc))
  gasStoich(1,:)=[1.0_DP,0.0_DP,0.0_DP]
  gasStoich(2,:)=[0.0_DP,1.0_DP,0.0_DP]
  gasMW=0.001_DP*weights(1:2)
  lnKeq=LOG([0.02_DP,60.0_DP])
  pureMu=[1.0E-5_DP,1.5E-5_DP]

  material%ResidualLiquidSaturation=0.1_DP
  material%AlphaPerPa=2.0E-5_DP
  material%VanGenuchtenN=2.0_DP
  liquidRef%PressurePa=2.0E5_DP
  liquidRef%TemperatureK=temp
  liquidRef%SaltMolality=0.0_DP
  liquidRef%MassDensity=1000.0_DP
  liquidRef%IsothermalCompressibility=4.4E-10_DP
  liquidRef%DensityLogMolalitySlope=0.02_DP
  liquidRef%ViscosityLogMolalitySlope=0.03_DP
  geo=DarcyFaceGeometry(1.2_DP,0.12_DP,0.28_DP,-0.8_DP)

  ul=[2.1E5_DP,LOG(0.05_DP),LOG(0.01_DP),LOG(0.01_DP),LOG(0.98_DP),0.18_DP]
  ur=[2.0E5_DP,LOG(0.07_DP),LOG(0.02_DP),LOG(0.02_DP),LOG(0.97_DP),0.42_DP]
  CALL build_cell(ul,1,left,dLeft,rleft)
  CALL build_cell(ur,2,right,dRight,rright)
  CALL BuildLocalJacobianBlock(layout,left,dLeft,volumes(1),dtSec,ll,ierr)
  CALL ok(ierr,'left local block')
  CALL BuildLocalJacobianBlock(layout,right,dRight,volumes(2),dtSec,rr,ierr)
  CALL ok(ierr,'right local block')
  localL=ll
  localR=rr
  lr=0.0_DP
  rl=0.0_DP
  CALL PrepareJacobianFace(geo,left,right,gasStoich,cache,face,ierr)
  CALL ok(ierr,'face evaluation')
  CALL check(cache%LiquidFlux%VolumeRate*cache%GasFlux%VolumeRate<0.0_DP,'countercurrent phase flow')
  CALL AddInternalFaceJacobian(layout,left,right,dLeft,dRight,gasStoich,cache,ll,lr,rl,rr,ierr)
  CALL ok(ierr,'four face blocks')
  CALL check(ALL(lr(nc+1:neq,:)==0.0_DP) .AND. ALL(rl(nc+1:neq,:)==0.0_DP), &
       'no transport contribution in closure rows')
  CALL check(MAXVAL(ABS(ll-localL+rl))<1.0E-10_DP .AND. &
       MAXVAL(ABS(rr-localR+lr))<1.0E-10_DP,'conservative face derivatives')
  CALL check(ABS(ll(1,layout%Pressure))>0.0_DP .AND. ABS(ll(1,2))>0.0_DP, &
       'water row has pressure and solute coupling')
  CALL check(ABS(localL(neq,layout%Pressure))>0.0_DP,'two-phase pressure constraint derivative')

  ! Compare every column of all four blocks with a centered finite
  ! difference of the whole two-cell residual. Use a Pa step for
  ! pressure and dimensionless steps for log variables and saturation.
  maxScaledError=0.0_DP
  DO k=1,neq
    stepFD=1.0E-5_DP
    IF (k==layout%Pressure) stepFD=2.0_DP
    up=ul
    um=ul
    up(k)=up(k)+stepFD
    um(k)=um(k)-stepFD
    CALL full_residual(up,ur,rplusL,rplusR)
    CALL full_residual(um,ur,rminusL,rminusR)
    fd=(rplusL-rminusL)/(2*stepFD)
    CALL compare(ll(:,k),fd,'LL',k)
    fd=(rplusR-rminusR)/(2*stepFD)
    CALL compare(rl(:,k),fd,'RL',k)
    up=ur
    um=ur
    up(k)=up(k)+stepFD
    um(k)=um(k)-stepFD
    CALL full_residual(ul,up,rplusL,rplusR)
    CALL full_residual(ul,um,rminusL,rminusR)
    fd=(rplusL-rminusL)/(2*stepFD)
    CALL compare(lr(:,k),fd,'LR',k)
    fd=(rplusR-rminusR)/(2*stepFD)
    CALL compare(rr(:,k),fd,'RR',k)
  END DO

  ! Stable gas-free cell: active phase row is S_g=0 instead of log gap.
  ! Test feasible one-sided saturation derivative of LOCAL equations;
  ! no negative-saturation central perturbation across the bound.
  up=ul
  up(2)=LOG(1.0E-4_DP)
  up(neq)=0.0_DP
  CALL build_cell(up,1,work,dWork,rplusL)
  CALL BuildLocalJacobianBlock(layout,work,dWork,volumes(1),dtSec,localL,ierr)
  CALL ok(ierr,'gas-free local block')
  CALL check(localL(neq,neq)==1.0_DP .AND. ALL(localL(neq,1:neq-1)==0.0_DP),'gas-free phase row')
  um=up
  um(neq)=1.0E-7_DP
  CALL build_cell(um,1,work,dWork,rminusL)
  CALL compare(localL(:,neq),(rminusL-rplusL)/um(neq),'gas-free local',neq)

  WRITE(*,'(A,ES12.4)') 'Maximum scaled derivative discrepancy: ',maxScaledError
  WRITE(*,'(A)') 'PASS: water-index pressure layout, four analytical Jacobian blocks, '// &
       'conservative face derivatives and gas-free phase constraint.'

CONTAINS

  SUBROUTINE build_cell(u,id,state,dirs,residual)
    REAL(DP), INTENT(IN) :: u(neq)
    INTEGER, INTENT(IN) :: id
    TYPE(JacobianCellState), INTENT(OUT) :: state
    TYPE(JacobianCellDirection), INTENT(OUT) :: dirs(neq)
    REAL(DP), INTENT(OUT) :: residual(neq)
    REAL(DP) :: m(nc+1),dm(nc+1),tm(nc),diffm(nc),tw(nc),dtm(nc),dtw(nc)
    REAL(DP) :: act(nc),dAct(nc),y(ng),dy(ng),lnF(ng),f(ng),cg(ng),tg(nc)
    REAL(DP) :: dLnF(ng),dF(ng),dCg(ng),dTg(nc),zeroG(ng),zeroC(nc)
    REAL(DP) :: stored(nc),transfer(nc),external(nc),mobile(nc),total(nc)
    REAL(DP) :: pw,sg,pc,kw,kg,dpc,dkw,dkg,pg,salt,dsalt,dPress,dSat,dPg
    REAL(DP) :: phiBase,permBase,waterCheck,ionSum,withdraw
    TYPE(AqueousComponentProperties) :: aq
    TYPE(AqueousComponentDifferential) :: daq
    TYPE(PhaseEquilibriumResult) :: phase
    TYPE(PhaseEquilibriumDifferential) :: dPhase
    TYPE(LiquidPropertyPartials) :: partials
    INTEGER(I4B) :: status
    INTEGER :: j

    zeroG=0.0_DP
    zeroC=0.0_DP
    pw=u(1)
    sg=u(neq)
    CALL EvaluateWaterReferenceMolality(weights(1),m(1),status)
    CALL check(status==AqueousChemistryOK,'water molality')
    m(2:3)=EXP(u(2:3))
    m(4)=EXP(LOG(0.003_DP)+u(2)-u(3)+u(5)+0.05_DP*u(4))
    salt=m(2)+m(3)
    CALL EvaluateCapillaryProperties(sg,material,pc,kw,kg,dpc,dkw,dkg,status)
    CALL check(status==CapillaryOK,'capillary')
    pg=pw+pc
    state%Liquid%PressureAbsPa=pw
    state%Gas%PressureAbsPa=pg
    state%Liquid%RelativePermeability=kw
    state%Gas%RelativePermeability=kg
    CALL EvaluateLiquidProperties(liquidRef,pw,temp,salt,state%Liquid%Fluid,partials,status)
    CALL check(status==FluidPropertiesOK,'liquid properties')
    CALL EvaluateAqueousComponents(1_I4B,m,weights,aqStoich,state%Liquid%Fluid%MassDensity, &
         aq,tm,diffm,tw,status)
    CALL check(status==AqueousChemistryOK,'aqueous state')
    act=[u(5),u(2)+0.02_DP*u(4),u(3)+0.05_DP*u(4)]
    CALL EvaluatePhaseEquilibrium(GasEOSIdeal,pg,sg,temp,act,lnKeq,gasStoich,gasMW,phase,lnF,y,f,cg,tg,status)
    CALL check(status==PhaseEquilibriumOK,'phase state')
    CALL EvaluateGasFlowProperties(GasEOSIdeal,pg,phase%Gas,y,gasMW,pureMu,state%Gas%Fluid,status)
    CALL check(status==FluidPropertiesOK,'gas properties')

    phiBase=0.32_DP
    permBase=1.0E-13_DP
    IF (id==2) THEN
      phiBase=0.40_DP
      permBase=2.0E-13_DP
    END IF
    state%Porosity=phiBase+2.0E-9_DP*(pw-2.0E5_DP)+0.002_DP*m(2)
    state%GasSaturation=sg
    state%NormalPermeability=permBase*(state%Porosity/phiBase)**3
    state%WaterBasis=aq%WaterMassPerLiquidM3
    state%GasMolarDensity=phase%Gas%MolarDensity
    state%LiquidComponent=tw
    state%GasComponent=tg
    state%LiquidDiffusionCoordinate=diffm
    state%GasMoleFraction=y
    state%MolecularLiquid=1.0E-9_DP*(1.0_DP+0.1_DP*m(2))
    state%MolecularGas=2.0E-5_DP*(2.0E5_DP/pg)
    ! Local manufactured normal dispersion, testing additive coefficient
    ! and derivative. Actual velocity tensor is calculated separately.
    state%DispersionLiquid=1.0E-9_DP*(1.0_DP+sg)
    stored=[0.0_DP,0.5_DP*m(2),0.0_DP]
    transfer=[-0.02_DP*m(2),0.01_DP*m(4),-0.01_DP*m(4)]
    withdraw=1.0E-7_DP
    external=-withdraw*tw
    CALL EvaluateComponentInventory(state%Porosity,sg,tw,tg,stored,mobile,total,status)
    CALL check(status==MultiphaseResidualOK,'inventory')
    CALL EvaluateCellResidual(volumes(id),dtSec,total,oldInventory(:,id),zeroC,transfer,external, &
         residual(1:nc),status)
    CALL check(status==MultiphaseResidualOK,'local residual')
    ionSum=0.5_DP*(m(3)+m(4))
    waterCheck=1.0_DP-0.017_DP*SUM(m(2:4))
    residual(4)=LOG(ionSum)-u(4)
    residual(5)=LOG(waterCheck)-u(5)
    residual(6)=phase%ConstraintResidual

    DO j=1,neq
      CALL InitializeJacobianDirection(layout,ng,dirs(j),status)
      CALL ok(status,'direction allocation')
      dm=0.0_DP
      dAct=0.0_DP
      dPress=0.0_DP
      dSat=0.0_DP
      SELECT CASE(j)
      CASE(1)
        dPress=1.0_DP
      CASE(2)
        dm(2)=m(2)
        dm(4)=m(4)
        dAct(2)=1.0_DP
      CASE(3)
        dm(3)=m(3)
        dm(4)=-m(4)
        dAct(3)=1.0_DP
      CASE(4)
        dm(4)=0.05_DP*m(4)
        dAct(2:3)=[0.02_DP,0.05_DP]
      CASE(5)
        dm(4)=m(4)
        dAct(1)=1.0_DP
      CASE(6)
        dSat=1.0_DP
      END SELECT
      dPg=dPress+dpc*dSat
      dsalt=dm(2)+dm(3)
      ASSOCIATE(D=>dirs(j))
        D%dLiquid%dPressurePa=dPress
        D%dGas%dPressurePa=dPg
        D%dLiquid%dRelativePermeability=dkw*dSat
        D%dGas%dRelativePermeability=dkg*dSat
        D%dLiquid%Fluid=EvaluateLiquidFlowDifferential(partials,dPress,0.0_DP,dsalt)
        CALL EvaluateAqueousComponentsDifferential(1_I4B,aq,tm,weights,aqStoich,dm, &
             D%dLiquid%Fluid%dMassDensity,daq,dtm,dtw,status)
        CALL check(status==AqueousChemistryOK,'aqueous differential')
        CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,pg,temp,gasStoich,gasMW,phase,y, &
             dPg,0.0_DP,dSat,dAct,zeroG,dPhase,dLnF,dy,dF,dCg,dTg,status)
        CALL check(status==PhaseEquilibriumOK,'phase differential')
        CALL EvaluateGasFlowDifferential(GasEOSIdeal,pg,dPhase%Gas,y,gasMW,pureMu,dPg,dy,zeroG, &
             D%dGas%Fluid,status)
        CALL check(status==FluidPropertiesOK,'gas differential')
        D%dPorosity=2.0E-9_DP*dPress+0.002_DP*dm(2)
        D%dGasSaturation=dSat
        D%dNormalPermeability=3.0_DP*state%NormalPermeability*D%dPorosity/state%Porosity
        D%dWaterBasis=daq%dWaterMassPerLiquidM3
        D%dGasMolarDensity=dPhase%Gas%dMolarDensity
        D%dLiquidComponent=dtw
        D%dGasComponent=dTg
        D%dLiquidDiffusionCoordinate=dtm
        D%dGasMoleFraction=dy
        D%dMolecularLiquid=1.0E-10_DP*dm(2)
        D%dMolecularGas=-state%MolecularGas*dPg/pg
        D%dDispersionLiquid=1.0E-9_DP*dSat
        D%dStored=[0.0_DP,0.5_DP*dm(2),0.0_DP]
        D%dTransfer=[-0.02_DP*dm(2),0.01_DP*dm(4),-0.01_DP*dm(4)]
        D%dExternal=-withdraw*dtw
        D%dAuxiliaryResidual(1)=0.5_DP*(dm(3)+dm(4))/ionSum
        D%dAuxiliaryResidual(2)=-0.017_DP*SUM(dm(2:4))/waterCheck
        IF (j==4) D%dAuxiliaryResidual(1)=D%dAuxiliaryResidual(1)-1.0_DP
        IF (j==5) D%dAuxiliaryResidual(2)=D%dAuxiliaryResidual(2)-1.0_DP
        D%dPhaseResidual=dPhase%dConstraintResidual
      END ASSOCIATE
    END DO
  END SUBROUTINE build_cell

  SUBROUTINE full_residual(uL,uR,rL,rR)
    REAL(DP), INTENT(IN) :: uL(neq),uR(neq)
    REAL(DP), INTENT(OUT) :: rL(neq),rR(neq)
    TYPE(JacobianCellState) :: a,b
    TYPE(JacobianCellDirection) :: da(neq),db(neq)
    TYPE(JacobianFaceCache) :: fc
    INTEGER(I4B) :: status
    REAL(DP) :: rate(nc)
    CALL build_cell(uL,1,a,da,rL)
    CALL build_cell(uR,2,b,db,rR)
    CALL PrepareJacobianFace(geo,a,b,gasStoich,fc,rate,status)
    CALL ok(status,'perturbed face')
    rL(1:nc)=rL(1:nc)+rate
    rR(1:nc)=rR(1:nc)-rate
  END SUBROUTINE

  SUBROUTINE compare(analytic,numeric,label,column)
    REAL(DP), INTENT(IN) :: analytic(:),numeric(:)
    CHARACTER(*), INTENT(IN) :: label
    INTEGER, INTENT(IN) :: column
    REAL(DP) :: error(SIZE(analytic)),atol
    atol=5.0E-7_DP
    IF (column==layout%Pressure) atol=1.0E-9_DP
    error=ABS(analytic-numeric)/(atol+3.0E-5_DP*MAX(ABS(analytic),ABS(numeric)))
    maxScaledError=MAX(maxScaledError,MAXVAL(error))
    IF (.NOT.ALL(error<=1.0_DP)) THEN
      WRITE(*,*) 'FAIL: ',label,' column ',column
      WRITE(*,*) 'Analytic: ',analytic
      WRITE(*,*) 'Numeric : ',numeric
      WRITE(*,*) 'Scaled errors:',error
      STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE ok(status,label)
    INTEGER(I4B), INTENT(IN) :: status
    CHARACTER(*), INTENT(IN) :: label
    IF (status/=MultiphaseJacobianOK) THEN
      WRITE(*,*) 'FAIL: ',label,' status ',status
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
END PROGRAM TestMultiphaseJacobian
