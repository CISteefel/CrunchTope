PROGRAM TestSolveMultiphase
  USE crunchtype, ONLY: DP,I4B
  USE SolveMultiphase
  USE MultiphaseJacobian
  USE MultiphaseResidual, ONLY: EvaluateComponentInventory,EvaluateCellResidual,MultiphaseResidualOK
  USE MultiphaseAqueousChemistry
  USE CapillaryProperties, ONLY: CapillaryParameterSet,EvaluateCapillaryProperties,CapillaryOK
  USE GasMixtureEOS, ONLY: GasEOSIdeal
  USE PhaseEquilibrium
  USE FluidProperties
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: nc=2,ng=2,neq=5
  REAL(DP), PARAMETER :: temperatureK=298.15_DP,dtSec=20.0_DP
  REAL(DP), PARAMETER :: volumes(2)=[0.4_DP,0.8_DP]
  REAL(DP), PARAMETER :: phi0(2)=[0.32_DP,0.40_DP],perm(2)=[1.0E-13_DP,2.0E-13_DP]
  REAL(DP), PARAMETER :: phiCompress=2.0E-7_DP,pressureRef=2.0E5_DP
  REAL(DP), PARAMETER :: weights(nc)=[18.01528_DP,44.0095_DP],gasMW(ng)=0.001_DP*weights
  REAL(DP), PARAMETER :: pureMu(ng)=[1.0E-5_DP,1.5E-5_DP]
  REAL(DP), PARAMETER :: gasStoich(ng,nc)=RESHAPE([1.0_DP,0.0_DP,0.0_DP,1.0_DP],[ng,nc])
  REAL(DP), PARAMETER :: aqStoich(0,nc)=0.0_DP
  REAL(DP), PARAMETER :: zeroC(nc)=0.0_DP,zeroG(ng)=0.0_DP
  REAL(DP) :: lnKeq(ng),oldInventory(nc,2),source(nc,2)
  REAL(DP) :: dryLeft(neq),dryRight(neq),wetGas(neq),x1(1),unchanged(1),singular(2)
  TYPE(MultiphaseBlockLayout) :: layout,alternateLayout
  TYPE(CapillaryParameterSet) :: material
  TYPE(LiquidReferenceState) :: liquidRef
  TYPE(DarcyFaceGeometry) :: geo
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseNewtonStatistics) :: stats
  INTEGER(I4B) :: ierr
  INTEGER :: ncell

  CALL InitializeMultiphaseBlockLayout(nc,0_I4B,0_I4B,0_I4B,1_I4B,layout,ierr)
  CALL check(ierr==MultiphaseJacobianOK,'layout')
  CALL check(layout%nEquation==neq,'block size')
  lnKeq=LOG([0.02_DP,60.0_DP])
  material%ResidualLiquidSaturation=0.1_DP
  material%AlphaPerPa=2.0E-5_DP
  material%VanGenuchtenN=2.0_DP
  liquidRef%PressurePa=pressureRef
  liquidRef%TemperatureK=temperatureK
  liquidRef%MassDensity=1000.0_DP
  liquidRef%IsothermalCompressibility=4.4E-10_DP
  liquidRef%DensityLogMolalitySlope=0.02_DP
  liquidRef%ViscosityLogMolalitySlope=0.03_DP
  geo=DarcyFaceGeometry(1.2_DP,0.12_DP,0.28_DP,-0.8_DP)

  ! Manufactured isothermal H2O-CO2 cells with ideal water-vapor and CO2
  ! equilibrium. Effective pore compressibility is deliberately large
  ! to give a convenient pressure/saturation transition test. This is
  ! a numerical verification problem, not a calibrated rock or fluid.
  ! Source terms are manufactured once to attain independently chosen
  ! equilibrium states. All actual mass accumulation, phase constraints
  ! and (in two cells) face fluxes are evaluated by the production kernels.
  CALL make_target(2.2E5_DP,0.0_DP,0.019_DP,dryLeft)
  CALL make_target(2.0E5_DP,0.0_DP,0.012_DP,dryRight)
  CALL make_target(2.1E5_DP,0.02_DP,0.0_DP,wetGas)

  CALL run_case('one-cell gas appearance',dryLeft,wetGas,.TRUE.)
  CALL run_case('one-cell gas disappearance',wetGas,dryLeft,.FALSE.)
  CALL run_case('two-cell appearance/disappearance',[dryLeft,wetGas],[wetGas,dryRight],.FALSE.)
  CALL run_case('two-cell reverse transition',[wetGas,dryRight],[dryLeft,wetGas],.FALSE.)

  ! Verify pressure column is the original water index, not hardcoded 1.
  CALL InitializeMultiphaseBlockLayout(nc,0_I4B,0_I4B,0_I4B,2_I4B,alternateLayout,ierr)
  CALL check(ierr==MultiphaseJacobianOK,'alternate layout')
  BLOCK
    REAL(DP) :: c(neq),lo(neq),hi(neq),cap(neq)
    CALL InitializeMultiphaseNewtonControls(alternateLayout,[0.9_DP],1.0E5_DP,1.0E3_DP,c,lo,hi,cap,ierr)
    CALL check(ierr==MultiphaseNewtonOK,'alternate bounds')
    CALL check(c(1)==1.0_DP .AND. c(2)==1.0E5_DP .AND. lo(2)==1.0E3_DP .AND. &
         lo(5)==0.0_DP .AND. hi(5)==0.9_DP,'alternate water index and saturation bounds')
  END BLOCK

  ! A scalar cubic deliberately sends the first Newton trial outside
  ! a callback's valid domain. Backtracking must recover without changing
  ! the accepted state on rejection. This tests the generic driver.
  options=MultiphaseNewtonOptions()
  options%ResidualTolerance=1.0E-10_DP
  x1=[0.2_DP]
  CALL SolveMultiphaseNewton(x1,[1.0_DP],[1.0_DP],[0.0_DP],[10.0_DP],[10.0_DP], &
       options,cubic_residual,cubic_linear,stats,ierr)
  CALL check(ierr==MultiphaseNewtonOK,'cubic backtracking solve')
  CALL check(ABS(x1(1)-1.0_DP)<1.0E-9_DP,'cubic root')
  CALL check(stats%InvalidTrials>0 .AND. stats%RejectedTrials>0,'invalid trials rejected')

  ! A backend failure must not expose the last trial iterate to caller.
  x1=[0.2_DP]
  unchanged=x1
  CALL SolveMultiphaseNewton(x1,[1.0_DP],[1.0_DP],[0.0_DP],[10.0_DP],[10.0_DP], &
       options,cubic_residual,failed_linear,stats,ierr)
  CALL check(ierr==MultiphaseNewtonLinearFailure .AND. ALL(x1==unchanged),'linear failure rollback')
  CALL check(stats%LastCallbackError==42,'linear failure diagnostic')

  CALL SolveDenseNewtonStep(RESHAPE([1.0_DP,2.0_DP,1.0_DP,2.0_DP],[2,2]), &
       [1.0_DP,2.0_DP],[1.0_DP,1.0_DP],[1.0_DP,1.0_DP],singular,ierr)
  CALL check(ierr==DenseNewtonSingular,'singular matrix detected')
  WRITE(*,'(A)') 'PASS: coupled Newton convergence, phase transitions, pressure scaling, backtracking and failed-solve rollback.'

CONTAINS

  SUBROUTINE make_target(pressure,saturation,concentration,u)
    REAL(DP), INTENT(IN) :: pressure,saturation,concentration
    REAL(DP), INTENT(OUT) :: u(neq)
    REAL(DP) :: c,pc,kw,kg,dpc,dkw,dkg,pg
    INTEGER(I4B) :: status
    INTEGER :: j
    c=concentration
    IF (saturation>0.0_DP) THEN
      CALL EvaluateCapillaryProperties(saturation,material,pc,kw,kg,dpc,dkw,dkg,status)
      CALL check(status==CapillaryOK,'target capillary law')
      pg=pressure+pc
      ! f_H2O = .02*exp(-.017*c) bar; f_CO2 = 60*c bar.
      ! Solve p_g = f_H2O+f_CO2 for target c by contraction.
      c=(pg/1.0E5_DP-0.02_DP)/60.0_DP
      DO j=1,8
        c=(pg/1.0E5_DP-0.02_DP*EXP(-0.017_DP*c))/60.0_DP
      END DO
    END IF
    u=[pressure,LOG(c),LOG(0.01_DP),-0.017_DP*c,saturation]
  END SUBROUTINE

  SUBROUTINE run_case(label,initial,target,testRollback)
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP), INTENT(IN) :: initial(:),target(:)
    LOGICAL, INTENT(IN) :: testRollback
    REAL(DP) :: x(SIZE(initial)),r(SIZE(initial)),rows(SIZE(initial)),cols(SIZE(initial))
    REAL(DP) :: lower(SIZE(initial)),upper(SIZE(initial)),maxcor(SIZE(initial)),satupper(SIZE(initial)/neq)
    REAL(DP) :: inventory(nc),closure(neq-nc),err
    TYPE(JacobianCellState) :: cell
    TYPE(JacobianCellDirection) :: directions(neq)
    TYPE(MultiphaseNewtonOptions) :: opts
    TYPE(MultiphaseNewtonStatistics) :: result
    INTEGER(I4B) :: status
    INTEGER :: j,k

    ncell=SIZE(initial)/neq
    CALL check(ncell>=1 .AND. ncell<=2 .AND. SIZE(initial)==neq*ncell,'test problem size')
    CALL check(SIZE(target)==SIZE(initial),'target size')
    source=0.0_DP
    oldInventory=0.0_DP
    DO j=1,ncell
      k=(j-1)*neq
      CALL build_cell(initial(k+1:k+neq),j,cell,directions,inventory,closure,status)
      CALL check(status==0,'old inventory')
      oldInventory(:,j)=inventory
      rows(k+1:k+neq)=[500.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP]
    END DO

    ! Make the target meet conservation exactly by imposing constant
    ! integrated component rates (mol/s). Never modify these in Newton.
    CALL evaluate_residual(target,r,status)
    CALL check(status==0,'evaluate target')
    DO j=1,ncell
      k=(j-1)*neq
      CALL check(MAXVAL(ABS(r(k+nc+1:k+neq)))<1.0E-11_DP,'target satisfies equilibrium')
      source(:,j)=r(k+1:k+nc)
    END DO

    satupper=1.0_DP-material%ResidualLiquidSaturation
    CALL InitializeMultiphaseNewtonControls(layout,satupper,1.0E5_DP,1.0E3_DP, &
         cols,lower,upper,maxcor,status)
    CALL check(status==MultiphaseNewtonOK,'initialize controls')
    opts=MultiphaseNewtonOptions()
    opts%ResidualTolerance=1.0E-10_DP

    IF (testRollback) THEN
      x=initial
      opts%MaxIterations=1
      CALL SolveMultiphaseNewton(x,rows,cols,lower,upper,maxcor,opts,evaluate_residual, &
           evaluate_linear,result,status)
      CALL check(status==MultiphaseNewtonIterationLimit,'forced iteration limit')
      CALL check(ALL(x==initial),'rollback after accepted but unconverged Newton update')
      opts%MaxIterations=50
    END IF

    x=initial
    CALL SolveMultiphaseNewton(x,rows,cols,lower,upper,maxcor,opts,evaluate_residual, &
         evaluate_linear,result,status)
    IF (status/=MultiphaseNewtonOK) THEN
      WRITE(*,*) 'Solve failed: ',label,' status ',status,' iterations ',result%Iterations
      WRITE(*,*) 'Residual: ',result%FinalScaledResidual,' callback error ',result%LastCallbackError
      STOP 1
    END IF
    err=MAXVAL(ABS((x-target)/cols))
    CALL check(err<1.0E-6_DP,'recover target state')
    CALL check(ALL(x>=lower) .AND. ALL(x<=upper),'physical bounds')
    CALL evaluate_residual(x,r,status)
    CALL check(status==0,'evaluate converged state')
    CALL check(MAXVAL(ABS(r/rows))<=opts%ResidualTolerance,'actual scaled conservation and closure residual')
    WRITE(*,'(A,A,I0,A,ES11.3,A,ES11.3)') TRIM(label),': iterations=',result%Iterations, &
         ', max scaled residual=',result%FinalScaledResidual,', scaled state error=',err
  END SUBROUTINE

  SUBROUTINE build_cell(u,id,state,dirs,inventory,closure,status)
    REAL(DP), INTENT(IN) :: u(neq)
    INTEGER, INTENT(IN) :: id
    TYPE(JacobianCellState), INTENT(OUT) :: state
    TYPE(JacobianCellDirection), INTENT(OUT) :: dirs(neq)
    REAL(DP), INTENT(OUT) :: inventory(nc),closure(neq-nc)
    INTEGER(I4B), INTENT(OUT) :: status
    REAL(DP) :: m(nc),dm(nc),tm(nc),diffm(nc),tw(nc),dtm(nc),dtw(nc),mobile(nc)
    REAL(DP) :: act(nc),dAct(nc),y(ng),dy(ng),lnF(ng),f(ng),cg(ng),tg(nc)
    REAL(DP) :: dLnF(ng),dF(ng),dCg(ng),dTg(nc)
    REAL(DP) :: pw,sg,pc,kw,kg,dpc,dkw,dkg,pg,dPress,dSat,dPg
    TYPE(AqueousComponentProperties) :: aq
    TYPE(AqueousComponentDifferential) :: daq
    TYPE(PhaseEquilibriumResult) :: phase
    TYPE(PhaseEquilibriumDifferential) :: dPhase
    TYPE(LiquidPropertyPartials) :: partials
    INTEGER(I4B) :: code
    INTEGER :: j

    status=101
    pw=u(1)
    sg=u(neq)
    CALL EvaluateWaterReferenceMolality(weights(1),m(1),code)
    IF (code/=AqueousChemistryOK) RETURN
    m(2)=EXP(u(2))
    CALL EvaluateCapillaryProperties(sg,material,pc,kw,kg,dpc,dkw,dkg,code)
    IF (code/=CapillaryOK) RETURN
    pg=pw+pc
    state%Liquid%PressureAbsPa=pw
    state%Gas%PressureAbsPa=pg
    state%Liquid%RelativePermeability=kw
    state%Gas%RelativePermeability=kg
    ! Use CO2 molality as the argument of the reference property law
    ! solely to exercise composition-dependent density and viscosity.
    CALL EvaluateLiquidProperties(liquidRef,pw,temperatureK,m(2),state%Liquid%Fluid,partials,code)
    IF (code/=FluidPropertiesOK) RETURN
    CALL EvaluateAqueousComponents(1_I4B,m,weights,aqStoich,state%Liquid%Fluid%MassDensity, &
         aq,tm,diffm,tw,code)
    IF (code/=AqueousChemistryOK) RETURN
    act=[u(4),u(2)]
    CALL EvaluatePhaseEquilibrium(GasEOSIdeal,pg,sg,temperatureK,act,lnKeq,gasStoich,gasMW, &
         phase,lnF,y,f,cg,tg,code)
    IF (code/=PhaseEquilibriumOK) RETURN
    CALL EvaluateGasFlowProperties(GasEOSIdeal,pg,phase%Gas,y,gasMW,pureMu,state%Gas%Fluid,code)
    IF (code/=FluidPropertiesOK) RETURN

    status=102
    IF (ABS(phiCompress*(pw-pressureRef))>2.0_DP) RETURN
    state%Porosity=phi0(id)*EXP(phiCompress*(pw-pressureRef))
    IF (state%Porosity>=1.0_DP) RETURN
    state%GasSaturation=sg
    state%NormalPermeability=perm(id)
    state%WaterBasis=aq%WaterMassPerLiquidM3
    state%GasMolarDensity=phase%Gas%MolarDensity
    state%LiquidComponent=tw
    state%GasComponent=tg
    state%LiquidDiffusionCoordinate=diffm
    state%GasMoleFraction=y
    state%MolecularLiquid=1.0E-9_DP
    state%MolecularGas=2.0E-5_DP
    CALL EvaluateComponentInventory(state%Porosity,sg,tw,tg,zeroC,mobile,inventory,code)
    IF (code/=MultiphaseResidualOK) RETURN

    ! Simple manufactured ionic-strength and water-activity closures.
    closure=[LOG(0.01_DP)-u(3),-0.017_DP*m(2)-u(4),phase%ConstraintResidual]
    status=103
    DO j=1,neq
      CALL InitializeJacobianDirection(layout,ng,dirs(j),code)
      IF (code/=MultiphaseJacobianOK) RETURN
      dm=0.0_DP
      dAct=0.0_DP
      dPress=0.0_DP
      dSat=0.0_DP
      SELECT CASE(j)
      CASE(1)
        dPress=1.0_DP
      CASE(2)
        dm(2)=m(2)
        dAct(2)=1.0_DP
      CASE(4)
        dAct(1)=1.0_DP
      CASE(5)
        dSat=1.0_DP
      END SELECT
      dPg=dPress+dpc*dSat
      ASSOCIATE(D=>dirs(j))
        D%dLiquid%dPressurePa=dPress
        D%dGas%dPressurePa=dPg
        D%dLiquid%dRelativePermeability=dkw*dSat
        D%dGas%dRelativePermeability=dkg*dSat
        D%dLiquid%Fluid=EvaluateLiquidFlowDifferential(partials,dPress,0.0_DP,dm(2))
        CALL EvaluateAqueousComponentsDifferential(1_I4B,aq,tm,weights,aqStoich,dm, &
             D%dLiquid%Fluid%dMassDensity,daq,dtm,dtw,code)
        IF (code/=AqueousChemistryOK) RETURN
        CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,pg,temperatureK,gasStoich,gasMW,phase,y, &
             dPg,0.0_DP,dSat,dAct,zeroG,dPhase,dLnF,dy,dF,dCg,dTg,code)
        IF (code/=PhaseEquilibriumOK) RETURN
        CALL EvaluateGasFlowDifferential(GasEOSIdeal,pg,dPhase%Gas,y,gasMW,pureMu,dPg,dy,zeroG, &
             D%dGas%Fluid,code)
        IF (code/=FluidPropertiesOK) RETURN
        D%dPorosity=state%Porosity*phiCompress*dPress
        D%dGasSaturation=dSat
        D%dWaterBasis=daq%dWaterMassPerLiquidM3
        D%dGasMolarDensity=dPhase%Gas%dMolarDensity
        D%dLiquidComponent=dtw
        D%dGasComponent=dTg
        D%dLiquidDiffusionCoordinate=dtm
        D%dGasMoleFraction=dy
        IF (j==3) D%dAuxiliaryResidual(1)=-1.0_DP
        D%dAuxiliaryResidual(2)=-0.017_DP*dm(2)
        IF (j==4) D%dAuxiliaryResidual(2)=D%dAuxiliaryResidual(2)-1.0_DP
        D%dPhaseResidual=dPhase%dConstraintResidual
      END ASSOCIATE
    END DO
    status=0
  END SUBROUTINE

  SUBROUTINE assemble(x,r,status,jac)
    REAL(DP), INTENT(IN) :: x(:)
    REAL(DP), INTENT(OUT) :: r(:)
    INTEGER(I4B), INTENT(OUT) :: status
    REAL(DP), OPTIONAL, INTENT(OUT) :: jac(:,:)
    TYPE(JacobianCellState) :: cells(2)
    TYPE(JacobianCellDirection) :: dirs(neq,2)
    TYPE(JacobianFaceCache) :: cache
    REAL(DP) :: inventory(nc),closure(neq-nc),rate(nc)
    REAL(DP) :: JLL(neq,neq),JLR(neq,neq),JRL(neq,neq),JRR(neq,neq)
    INTEGER(I4B) :: code
    INTEGER :: j,k

    status=110
    r=0.0_DP
    IF (SIZE(x)/=ncell*neq .OR. SIZE(r)/=SIZE(x)) RETURN
    JLL=0.0_DP
    JLR=0.0_DP
    JRL=0.0_DP
    JRR=0.0_DP
    DO j=1,ncell
      k=(j-1)*neq
      CALL build_cell(x(k+1:k+neq),j,cells(j),dirs(:,j),inventory,closure,code)
      IF (code/=0) THEN
        status=code
        RETURN
      END IF
      CALL EvaluateCellResidual(volumes(j),dtSec,inventory,oldInventory(:,j),zeroC,zeroC, &
           source(:,j),r(k+1:k+nc),code)
      IF (code/=MultiphaseResidualOK) RETURN
      r(k+nc+1:k+neq)=closure
      IF (PRESENT(jac)) THEN
        IF (j==1) THEN
          CALL BuildLocalJacobianBlock(layout,cells(j),dirs(:,j),volumes(j),dtSec,JLL,code)
        ELSE
          CALL BuildLocalJacobianBlock(layout,cells(j),dirs(:,j),volumes(j),dtSec,JRR,code)
        END IF
        IF (code/=MultiphaseJacobianOK) RETURN
      END IF
    END DO
    IF (ncell==2) THEN
      CALL PrepareJacobianFace(geo,cells(1),cells(2),gasStoich,cache,rate,code)
      IF (code/=MultiphaseJacobianOK) RETURN
      r(1:nc)=r(1:nc)+rate
      r(neq+1:neq+nc)=r(neq+1:neq+nc)-rate
      IF (PRESENT(jac)) THEN
        CALL AddInternalFaceJacobian(layout,cells(1),cells(2),dirs(:,1),dirs(:,2),gasStoich,cache, &
             JLL,JLR,JRL,JRR,code)
        IF (code/=MultiphaseJacobianOK) RETURN
      END IF
    END IF
    IF (PRESENT(jac)) THEN
      jac(1:neq,1:neq)=JLL
      IF (ncell==2) THEN
        jac(1:neq,neq+1:2*neq)=JLR
        jac(neq+1:2*neq,1:neq)=JRL
        jac(neq+1:2*neq,neq+1:2*neq)=JRR
      END IF
    END IF
    status=0
  END SUBROUTINE

  SUBROUTINE evaluate_residual(x,r,status)
    REAL(DP), INTENT(IN) :: x(:)
    REAL(DP), INTENT(OUT) :: r(:)
    INTEGER(I4B), INTENT(OUT) :: status
    CALL assemble(x,r,status)
  END SUBROUTINE

  SUBROUTINE evaluate_linear(x,scaledR,rowScale,colScale,dScaled,status)
    REAL(DP), INTENT(IN) :: x(:),scaledR(:),rowScale(:),colScale(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    INTEGER(I4B), INTENT(OUT) :: status
    REAL(DP) :: jac(SIZE(x),SIZE(x)),r(SIZE(x))
    CALL assemble(x,r,status,jac)
    IF (status/=0) RETURN
    CALL SolveDenseNewtonStep(jac,scaledR,rowScale,colScale,dScaled,status)
  END SUBROUTINE

  SUBROUTINE cubic_residual(x,r,status)
    REAL(DP), INTENT(IN) :: x(:)
    REAL(DP), INTENT(OUT) :: r(:)
    INTEGER(I4B), INTENT(OUT) :: status
    r=0.0_DP
    status=9
    IF (x(1)>2.0_DP) RETURN
    r(1)=x(1)**3-1.0_DP
    status=0
  END SUBROUTINE

  SUBROUTINE cubic_linear(x,scaledR,rowScale,colScale,dScaled,status)
    REAL(DP), INTENT(IN) :: x(:),scaledR(:),rowScale(:),colScale(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    INTEGER(I4B), INTENT(OUT) :: status
    CALL SolveDenseNewtonStep(RESHAPE([3.0_DP*x(1)**2],[1,1]),scaledR,rowScale,colScale,dScaled,status)
  END SUBROUTINE

  SUBROUTINE failed_linear(x,scaledR,rowScale,colScale,dScaled,status)
    REAL(DP), INTENT(IN) :: x(:),scaledR(:),rowScale(:),colScale(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    INTEGER(I4B), INTENT(OUT) :: status
    dScaled=0.0_DP
    status=42
  END SUBROUTINE

  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.condition) THEN
      WRITE(*,*) 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestSolveMultiphase
