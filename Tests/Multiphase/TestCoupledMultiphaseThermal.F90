PROGRAM TestCoupledMultiphaseThermal
  USE crunchtype, ONLY: DP,I4B
  USE SolveMultiphase
  USE MultiphaseJacobian
  USE MultiphaseResidual, ONLY: EvaluateComponentInventory,EvaluateCellResidual,MultiphaseResidualOK
  USE MultiphaseAqueousChemistry
  USE CapillaryProperties, ONLY: CapillaryParameterSet,EvaluateCapillaryProperties,CapillaryOK
  USE GasMixtureEOS, ONLY: GasEOSIdeal
  USE PhaseEquilibrium
  USE FluidProperties
  USE MultiphaseFlux
  USE MultiphaseDiffusion
  USE ThermalProperties
  USE EnergyBalance
  USE MultiphaseThermalJacobian
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: nc=2,ng=2,neq=6,ns=5,nt=6
  REAL(DP), PARAMETER :: temperatureK=298.15_DP,dtSec=20.0_DP
  REAL(DP), PARAMETER :: volumes(2)=[0.4_DP,0.8_DP]
  REAL(DP), PARAMETER :: phi0(2)=[0.32_DP,0.40_DP],perm(2)=[1.0E-13_DP,2.0E-13_DP]
  REAL(DP), PARAMETER :: phiCompress=2.0E-7_DP,pressureRef=2.0E5_DP
  REAL(DP), PARAMETER :: weights(nc)=[18.01528_DP,44.0095_DP],gasMW(ng)=0.001_DP*weights
  REAL(DP), PARAMETER :: pureMu(ng)=[1.0E-5_DP,1.5E-5_DP]
  REAL(DP), PARAMETER :: gasStoich(ng,nc)=RESHAPE([1.0_DP,0.0_DP,0.0_DP,1.0_DP],[ng,nc])
  REAL(DP), PARAMETER :: aqStoich(0,nc)=0.0_DP
  REAL(DP), PARAMETER :: zeroC(nc)=0.0_DP,zeroG(ng)=0.0_DP
  REAL(DP), PARAMETER :: href(ng)=[44000.0_DP,8000.0_DP],gasCp(ng)=[34.0_DP,38.0_DP]
  REAL(DP), PARAMETER :: gasK(ng)=[0.024_DP,0.017_DP],keqSlope(ng)=[0.03_DP,-0.005_DP]
  REAL(DP) :: oldInventory(nc,2),source(nc,2),oldEnergy(2),heatSource(2)
  REAL(DP) :: dryLeft(neq),dryRight(neq),wetGas(neq),wetOther(neq)
  TYPE(MultiphaseThermalLayout) :: layout,alternateLayout
  TYPE(CapillaryParameterSet) :: material
  TYPE(LiquidReferenceState) :: liquidRef
  TYPE(LiquidThermalReference) :: thermalRef
  TYPE(RockThermalReference) :: rockRef
  TYPE(DarcyFaceGeometry) :: geo
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseNewtonStatistics) :: stats
  INTEGER(I4B) :: ierr
  INTEGER :: ncell

  CALL InitializeMultiphaseThermalLayout(nc,0_I4B,0_I4B,0_I4B,1_I4B,layout,ierr)
  CALL check(ierr==ThermalJacobianOK,'layout')
  CALL check(layout%nEquation==neq .AND. layout%Isothermal%GasSaturation==ns .AND. &
       layout%Temperature==nt .AND. layout%EnergyRow==nt,'block size and preserved indices')
  material%ResidualLiquidSaturation=0.1_DP
  material%AlphaPerPa=2.0E-5_DP
  material%VanGenuchtenN=2.0_DP
  liquidRef%PressurePa=pressureRef
  liquidRef%TemperatureK=temperatureK
  liquidRef%MassDensity=1000.0_DP
  liquidRef%IsothermalCompressibility=4.4E-10_DP
  liquidRef%DensityLogMolalitySlope=0.02_DP
  liquidRef%ThermalExpansion=3.0E-4_DP
  liquidRef%ViscosityLogTemperatureSlope=-0.02_DP
  thermalRef%HeatCapacityJkgK=4180.0_DP
  thermalRef%EnthalpyJkg=0.0_DP
  thermalRef%EnthalpyMolalitySlope=8000.0_DP
  thermalRef%ConductivityWmK=0.60_DP
  rockRef%TemperatureK=temperatureK
  rockRef%DensityKgM3=2700.0_DP
  rockRef%HeatCapacityJkgK=850.0_DP
  rockRef%InternalEnergyJkg=0.0_DP
  rockRef%ConductivityWmK=2.8_DP
  liquidRef%ViscosityLogMolalitySlope=0.03_DP
  geo=DarcyFaceGeometry(1.2_DP,0.12_DP,0.28_DP,-0.8_DP)

  ! Manufactured thermal H2O-CO2 test; simple ideal-gas chemistry and
  ! illustrative temperature slopes, not calibrated physical data.
  ! Effective pore compressibility is deliberately large to exercise
  ! phase transitions. Constant integrated component and net energy
  ! sources are manufactured once for each independently chosen target.
  ! No mineral kinetics, real EOS or legacy chemistry is exercised here.
  CALL make_target(2.2E5_DP,0.0_DP,0.019_DP,305.0_DP,dryLeft)
  CALL make_target(2.0E5_DP,0.0_DP,0.012_DP,310.0_DP,dryRight)
  CALL make_target(2.1E5_DP,0.02_DP,0.0_DP,320.0_DP,wetGas)
  CALL make_target(2.05E5_DP,0.03_DP,0.0_DP,315.0_DP,wetOther)
  CALL check_full_jacobian([wetGas,wetOther])
  CALL run_case('one-cell gas appearance with heating',dryLeft,wetGas,.TRUE.)
  CALL run_case('one-cell gas disappearance with cooling',wetGas,dryLeft,.FALSE.)
  CALL run_case('two-cell thermal appearance/disappearance',[dryLeft,wetGas],[wetGas,dryRight],.FALSE.)
  CALL run_case('two-cell reverse thermal transition',[wetGas,dryRight],[dryLeft,wetGas],.FALSE.)

  CALL InitializeMultiphaseThermalLayout(nc,0_I4B,0_I4B,0_I4B,2_I4B,alternateLayout,ierr)
  CALL check(ierr==ThermalJacobianOK,'alternate water index')
  BLOCK
    REAL(DP) :: c(neq),lo(neq),hi(neq),cap(neq)
    CALL InitializeThermalNewtonControls(alternateLayout,[0.9_DP],1.0E5_DP,1.0E3_DP, &
         100.0_DP,250.0_DP,1000.0_DP,20.0_DP,c,lo,hi,cap,ierr)
    CALL check(ierr==MultiphaseNewtonOK,'alternate bounds')
    CALL check(c(1)==1.0_DP .AND. c(2)==1.0E5_DP .AND. lo(2)==1.0E3_DP .AND. &
         lo(ns)==0.0_DP .AND. hi(ns)==0.9_DP .AND. c(nt)==100.0_DP .AND. &
         lo(nt)==250.0_DP .AND. cap(nt)==20.0_DP,'preserved pressure and saturation; temperature controls')
  END BLOCK
  WRITE(*,'(A)') 'PASS: fully coupled mass/phase/energy Jacobian and Newton solves with changing temperature.'

CONTAINS

  SUBROUTINE make_target(pressure,saturation,concentration,temp,u)
    REAL(DP), INTENT(IN) :: pressure,saturation,concentration,temp
    REAL(DP), INTENT(OUT) :: u(neq)
    REAL(DP) :: c,pc,kw,kg,dpc,dkw,dkg,pg,kEq(ng)
    INTEGER(I4B) :: status
    INTEGER :: j
    c=concentration
    kEq=EXP(LOG([0.02_DP,60.0_DP])+keqSlope*(temp-temperatureK))
    IF (saturation>0.0_DP) THEN
      CALL EvaluateCapillaryProperties(saturation,material,pc,kw,kg,dpc,dkw,dkg,status)
      CALL check(status==CapillaryOK,'target capillary law')
      pg=pressure+pc
      ! f_H2O = K(1,T)*exp(-.017*c) bar; f_CO2 = K(2,T)*c bar.
      ! Solve p_g = f_H2O+f_CO2 for target c by contraction.
      c=(pg/1.0E5_DP-kEq(1))/kEq(2)
      DO j=1,8
        c=(pg/1.0E5_DP-kEq(1)*EXP(-0.017_DP*c))/kEq(2)
      END DO
    END IF
    u=[pressure,LOG(c),LOG(0.01_DP),-0.017_DP*c,saturation,temp]
  END SUBROUTINE

  SUBROUTINE run_case(label,initial,target,testRollback)
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP), INTENT(IN) :: initial(:),target(:)
    LOGICAL, INTENT(IN) :: testRollback
    REAL(DP) :: x(SIZE(initial)),r(SIZE(initial)),rows(SIZE(initial)),cols(SIZE(initial))
    REAL(DP) :: lower(SIZE(initial)),upper(SIZE(initial)),maxcor(SIZE(initial)),satupper(SIZE(initial)/neq)
    REAL(DP) :: inventory(nc),closure(neq-nc-1),energy,err
    REAL(DP) :: massError(nc),energyError
    TYPE(JacobianCellState) :: cell
    TYPE(JacobianCellDirection) :: directions(neq)
    TYPE(EnergyCellState) :: E
    TYPE(EnergyCellDirection) :: ED(neq)
    TYPE(MultiphaseNewtonOptions) :: opts
    TYPE(MultiphaseNewtonStatistics) :: result
    INTEGER(I4B) :: status
    INTEGER :: j,k

    ncell=SIZE(initial)/neq
    CALL check(ncell>=1 .AND. ncell<=2 .AND. SIZE(initial)==neq*ncell,'test problem size')
    CALL check(SIZE(target)==SIZE(initial),'target size')
    source=0.0_DP
    oldInventory=0.0_DP
    oldEnergy=0.0_DP
    heatSource=0.0_DP
    DO j=1,ncell
      k=(j-1)*neq
      CALL build_cell(initial(k+1:k+neq),j,cell,directions,E,ED,inventory,closure,energy,status)
      CALL check(status==0,'old inventory')
      oldInventory(:,j)=inventory
      oldEnergy(j)=energy
      rows(k+1:k+neq)=[500.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0E7_DP]
    END DO

    ! Make the target meet conservation exactly by imposing constant
    ! integrated component rates (mol/s) and net power (W).
    ! Never modify these in Newton.
    CALL evaluate_residual(target,r,status)
    CALL check(status==0,'evaluate target')
    DO j=1,ncell
      k=(j-1)*neq
      CALL check(MAXVAL(ABS(r(k+nc+1:k+ns)))<1.0E-11_DP,'target satisfies equilibrium')
      source(:,j)=r(k+1:k+nc)
      heatSource(j)=r(k+nt)
    END DO

    satupper=1.0_DP-material%ResidualLiquidSaturation
    CALL InitializeThermalNewtonControls(layout,satupper,1.0E5_DP,1.0E3_DP, &
         100.0_DP,250.0_DP,1000.0_DP,20.0_DP, &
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
    ! Independently check global conservation over all cells. Internal
    ! face terms must cancel even when phases appear or disappear.
    massError=0.0_DP
    energyError=0.0_DP
    DO j=1,ncell
      k=(j-1)*neq
      CALL build_cell(x(k+1:k+neq),j,cell,directions,E,ED,inventory,closure,energy,status)
      CALL check(status==0,'converged inventory')
      massError=massError+volumes(j)*(inventory-oldInventory(:,j))/dtSec-source(:,j)
      energyError=energyError+volumes(j)*(energy-oldEnergy(j))/dtSec-heatSource(j)
    END DO
    CALL check(MAXVAL(ABS(massError/[500.0_DP,1.0_DP]))<=3.0_DP*opts%ResidualTolerance,'global component conservation')
    CALL check(ABS(energyError)/1.0E7_DP<=3.0_DP*opts%ResidualTolerance,'global energy conservation')
    WRITE(*,'(A,A,I0,A,ES11.3,A,ES11.3)') TRIM(label),': iterations=',result%Iterations, &
         ', max scaled residual=',result%FinalScaledResidual,', scaled state error=',err
  END SUBROUTINE

  SUBROUTINE build_cell(u,id,state,dirs,E,ED,inventory,closure,energy,status)
    REAL(DP), INTENT(IN) :: u(neq)
    INTEGER, INTENT(IN) :: id
    TYPE(JacobianCellState), INTENT(OUT) :: state
    TYPE(JacobianCellDirection), INTENT(OUT) :: dirs(neq)
    TYPE(EnergyCellState), INTENT(OUT) :: E
    TYPE(EnergyCellDirection), INTENT(OUT) :: ED(neq)
    REAL(DP), INTENT(OUT) :: inventory(nc),closure(neq-nc-1),energy
    INTEGER(I4B), INTENT(OUT) :: status
    REAL(DP) :: m(nc),dm(nc),tm(nc),diffm(nc),tw(nc),dtm(nc),dtw(nc),mobile(nc)
    REAL(DP) :: act(nc),dAct(nc),y(ng),dy(ng),lnF(ng),f(ng),cg(ng),tg(nc)
    REAL(DP) :: dLnF(ng),dF(ng),dCg(ng),dTg(nc)
    REAL(DP) :: pw,sg,temp,pc,kw,kg,dpc,dkw,dkg,pg,dPress,dSat,dPg,dTemp,lnKeq(ng)
    TYPE(AqueousComponentProperties) :: aq
    TYPE(AqueousComponentDifferential) :: daq
    TYPE(PhaseEquilibriumResult) :: phase
    TYPE(PhaseEquilibriumDifferential) :: dPhase
    TYPE(LiquidPropertyPartials) :: partials
    TYPE(LiquidThermalPartials) :: thermalPartials
    TYPE(EffectiveThermalConductivity) :: effective
    TYPE(PhaseThermalProperties) :: gasWork
    TYPE(RockThermalProperties) :: rockWork
    INTEGER(I4B) :: code
    INTEGER :: j

    status=101
    pw=u(1)
    sg=u(ns)
    temp=u(nt)
    lnKeq=LOG([0.02_DP,60.0_DP])+keqSlope*(temp-temperatureK)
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
    CALL EvaluateLiquidThermalProperties(liquidRef,thermalRef,pw,temp,m(2),state%Liquid%Fluid, &
         partials,E%Liquid,thermalPartials,code)
    IF (code/=ThermalPropertiesOK) RETURN
    CALL EvaluateAqueousComponents(1_I4B,m,weights,aqStoich,state%Liquid%Fluid%MassDensity, &
         aq,tm,diffm,tw,code)
    IF (code/=AqueousChemistryOK) RETURN
    act=[u(4),u(2)]
    CALL EvaluatePhaseEquilibrium(GasEOSIdeal,pg,sg,temp,act,lnKeq,gasStoich,gasMW, &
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
    E%Porosity=state%Porosity
    E%GasSaturation=state%GasSaturation
    E%TemperatureK=temp
    CALL EvaluateGasThermalProperties(GasEOSIdeal,pg,temp,temperatureK,y,gasMW,href,gasCp,gasK, &
         phase%Gas,E%Gas,code)
    IF (code/=ThermalPropertiesOK) RETURN
    CALL EvaluateRockThermalProperties(rockRef,temp,E%Solid,code)
    IF (code/=ThermalPropertiesOK) RETURN
    CALL EvaluateEffectiveThermalConductivity(ThermalMixGeometric,E%Porosity,sg, &
         E%Solid%Conductivity,E%Liquid%Conductivity,E%Gas%Conductivity,effective,code)
    IF (code/=ThermalPropertiesOK) RETURN
    E%NormalBulkConductivity=effective%Conductivity
    CALL EvaluateEnergyInventory(E,energy,code)
    IF (code/=EnergyBalanceOK) RETURN
    DO j=1,neq
      CALL InitializeJacobianDirection(layout%Isothermal,ng,dirs(j),code)
      IF (code/=MultiphaseJacobianOK) RETURN
      dm=0.0_DP
      dAct=0.0_DP
      dPress=0.0_DP
      dSat=0.0_DP
      dTemp=0.0_DP
      SELECT CASE(j)
      CASE(1)
        dPress=1.0_DP
      CASE(2)
        dm(2)=m(2)
        dAct(2)=1.0_DP
      CASE(4)
        dAct(1)=1.0_DP
      CASE(ns)
        dSat=1.0_DP
      CASE(nt)
        dTemp=1.0_DP
      END SELECT
      dPg=dPress+dpc*dSat
      ASSOCIATE(D=>dirs(j))
        D%dLiquid%dPressurePa=dPress
        D%dGas%dPressurePa=dPg
        D%dLiquid%dRelativePermeability=dkw*dSat
        D%dGas%dRelativePermeability=dkg*dSat
        D%dLiquid%Fluid=EvaluateLiquidFlowDifferential(partials,dPress,dTemp,dm(2))
        CALL EvaluateAqueousComponentsDifferential(1_I4B,aq,tm,weights,aqStoich,dm, &
             D%dLiquid%Fluid%dMassDensity,daq,dtm,dtw,code)
        IF (code/=AqueousChemistryOK) RETURN
        CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,pg,temp,gasStoich,gasMW,phase,y, &
             dPg,dTemp,dSat,dAct,keqSlope*dTemp,dPhase,dLnF,dy,dF,dCg,dTg,code)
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
        ED(j)%dPorosity=D%dPorosity
        ED(j)%dGasSaturation=dSat
        ED(j)%dTemperatureK=dTemp
        ED(j)%Liquid=EvaluateLiquidThermalDifferential(thermalPartials,dPress,dTemp,dm(2))
        CALL EvaluateGasThermalDifferential(GasEOSIdeal,pg,temp,temperatureK,y,gasMW,href,gasCp,gasK, &
             phase%Gas,dPhase%Gas,dPg,dTemp,dy,gasWork,ED(j)%Gas,code)
        IF (code/=ThermalPropertiesOK) RETURN
        CALL EvaluateRockThermalDifferential(rockRef,temp,dTemp,0.0_DP,0.0_DP,0.0_DP,0.0_DP, &
             rockWork,ED(j)%Solid,code)
        IF (code/=ThermalPropertiesOK) RETURN
        ED(j)%dNormalBulkConductivity=EvaluateConductivityDifferential(effective,D%dPorosity,dSat, &
             ED(j)%Solid%dConductivity,ED(j)%Liquid%dConductivity,ED(j)%Gas%dConductivity)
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
    TYPE(EnergyCellState) :: E(2)
    TYPE(EnergyCellDirection) :: ED(neq,2)
    TYPE(EnergyFaceCache) :: EC
    TYPE(EnergyFaceRate) :: energyRate
    TYPE(EnergyFaceDirection) :: FA(neq),FB(neq)
    REAL(DP) :: inventory(nc),closure(neq-nc-1),rate(nc),energy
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
      CALL build_cell(x(k+1:k+neq),j,cells(j),dirs(:,j),E(j),ED(:,j),inventory,closure,energy,code)
      IF (code/=0) THEN
        status=code
        RETURN
      END IF
      CALL EvaluateCellResidual(volumes(j),dtSec,inventory,oldInventory(:,j),zeroC,zeroC, &
           source(:,j),r(k+1:k+nc),code)
      IF (code/=MultiphaseResidualOK) RETURN
      r(k+nc+1:k+ns)=closure
      CALL EvaluateEnergyCellResidual(volumes(j),dtSec,energy,oldEnergy(j),0.0_DP,0.0_DP, &
           heatSource(j),r(k+nt),code)
      IF (code/=EnergyBalanceOK) RETURN
      IF (PRESENT(jac)) THEN
        IF (j==1) THEN
          CALL BuildThermalLocalJacobianBlock(layout,cells(j),dirs(:,j),E(j),ED(:,j),volumes(j),dtSec,JLL,code)
        ELSE
          CALL BuildThermalLocalJacobianBlock(layout,cells(j),dirs(:,j),E(j),ED(:,j),volumes(j),dtSec,JRR,code)
        END IF
        IF (code/=ThermalJacobianOK) RETURN
      END IF
    END DO
    IF (ncell==2) THEN
      CALL PrepareJacobianFace(geo,cells(1),cells(2),gasStoich,cache,rate,code)
      IF (code/=MultiphaseJacobianOK) RETURN
      r(1:nc)=r(1:nc)+rate
      r(neq+1:neq+nc)=r(neq+1:neq+nc)-rate
      CALL prepare_energy_face(cells(1),cells(2),dirs(:,1),dirs(:,2),E(1),E(2),ED(:,1),ED(:,2), &
           cache,EC,energyRate,FA,FB,code)
      IF (code/=0) RETURN
      r(nt)=r(nt)+energyRate%Total
      r(neq+nt)=r(neq+nt)-energyRate%Total
      IF (PRESENT(jac)) THEN
        CALL AddThermalInternalFaceJacobian(layout,cells(1),cells(2),dirs(:,1),dirs(:,2), &
             E(1),E(2),ED(:,1),ED(:,2),gasStoich,cache,EC,FA,FB,JLL,JLR,JRL,JRR,code)
        IF (code/=ThermalJacobianOK) RETURN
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

  ! Face energy uses exactly the mass-transport Darcy and gas diffusion
  ! caches, including their upwind donors. Aqueous diffusive enthalpy
  ! deliberately omitted; requires consistent partial molar enthalpies.
  SUBROUTINE prepare_energy_face(A,B,DA,DB,EA,EB,DEA,DEB,cache,EC,rate,FA,FB,status)
    TYPE(JacobianCellState), INTENT(IN) :: A,B
    TYPE(JacobianCellDirection), INTENT(IN) :: DA(neq),DB(neq)
    TYPE(EnergyCellState), INTENT(IN) :: EA,EB
    TYPE(EnergyCellDirection), INTENT(IN) :: DEA(neq),DEB(neq)
    TYPE(JacobianFaceCache), INTENT(IN) :: cache
    TYPE(EnergyFaceCache), INTENT(OUT) :: EC
    TYPE(EnergyFaceRate), INTENT(OUT) :: rate
    TYPE(EnergyFaceDirection), INTENT(OUT) :: FA(neq),FB(neq)
    INTEGER(I4B), INTENT(OUT) :: status
    TYPE(DarcyPhaseDifferential) :: zeroFlow
    REAL(DP) :: molRate(ng),h(ng),power,dMol(ng),dH(ng),dBA,dBB
    INTEGER :: k
    INTEGER(I4B) :: code
    status=120
    CALL EvaluateDiffusiveRates(cache%GasConductance,A%GasMoleFraction,B%GasMoleFraction,molRate,code)
    IF (code/=MultiphaseDiffusionOK) RETURN
    h=href+gasCp*(0.5_DP*(EA%TemperatureK+EB%TemperatureK)-temperatureK)
    CALL EvaluateSpeciesEnthalpyRate(molRate,h,power,code)
    IF (code/=EnergyBalanceOK) RETURN
    CALL PrepareEnergyFace(cache%Geometry,EA,EB,cache%LiquidFlux,cache%GasFlux,power,EC,rate,code)
    IF (code/=EnergyBalanceOK) RETURN
    zeroFlow=DarcyPhaseDifferential()
    DO k=1,neq
      CALL EvaluatePhaseDarcyFluxDifferential(cache%Geometry,cache%Trans,A%Liquid,B%Liquid, &
           DA(k)%dNormalPermeability,0.0_DP,DA(k)%dLiquid,zeroFlow,cache%LiquidFlux,FA(k)%LiquidFlux,code)
      IF (code/=MultiphaseFluxOK) RETURN
      CALL EvaluatePhaseDarcyFluxDifferential(cache%Geometry,cache%Trans,A%Gas,B%Gas, &
           DA(k)%dNormalPermeability,0.0_DP,DA(k)%dGas,zeroFlow,cache%GasFlux,FA(k)%GasFlux,code)
      IF (code/=MultiphaseFluxOK) RETURN
      CALL EvaluatePhaseDarcyFluxDifferential(cache%Geometry,cache%Trans,A%Liquid,B%Liquid, &
           0.0_DP,DB(k)%dNormalPermeability,zeroFlow,DB(k)%dLiquid,cache%LiquidFlux,FB(k)%LiquidFlux,code)
      IF (code/=MultiphaseFluxOK) RETURN
      CALL EvaluatePhaseDarcyFluxDifferential(cache%Geometry,cache%Trans,A%Gas,B%Gas, &
           0.0_DP,DB(k)%dNormalPermeability,zeroFlow,DB(k)%dGas,cache%GasFlux,FB(k)%GasFlux,code)
      IF (code/=MultiphaseFluxOK) RETURN
      ! Same gas basis-weighted conductance derivative as mass.
      dBA=A%GasMolarDensity*(cache%GasLeft%dCoefficient_dPorosity*DA(k)%dPorosity+ &
           cache%GasLeft%dCoefficient_dSaturation*DA(k)%dGasSaturation+ &
           cache%GasLeft%dCoefficient_dMolecular*DA(k)%dMolecularGas+DA(k)%dDispersionGas)+ &
           (cache%GasLeft%Coefficient+A%DispersionGas)*DA(k)%dGasMolarDensity
      dBB=B%GasMolarDensity*(cache%GasRight%dCoefficient_dPorosity*DB(k)%dPorosity+ &
           cache%GasRight%dCoefficient_dSaturation*DB(k)%dGasSaturation+ &
           cache%GasRight%dCoefficient_dMolecular*DB(k)%dMolecularGas+DB(k)%dDispersionGas)+ &
           (cache%GasRight%Coefficient+B%DispersionGas)*DB(k)%dGasMolarDensity
      CALL EvaluateDiffusiveRatesDifferential(cache%GasConductance,A%GasMoleFraction,B%GasMoleFraction, &
           dBA,0.0_DP,DA(k)%dGasMoleFraction,zeroG,dMol,code)
      IF (code/=MultiphaseDiffusionOK) RETURN
      dH=0.5_DP*gasCp*DEA(k)%dTemperatureK
      CALL EvaluateSpeciesEnthalpyRateDifferential(molRate,h,dMol,dH,FA(k)%dSpeciesEnthalpyRate,code)
      IF (code/=EnergyBalanceOK) RETURN
      CALL EvaluateDiffusiveRatesDifferential(cache%GasConductance,A%GasMoleFraction,B%GasMoleFraction, &
           0.0_DP,dBB,zeroG,DB(k)%dGasMoleFraction,dMol,code)
      IF (code/=MultiphaseDiffusionOK) RETURN
      dH=0.5_DP*gasCp*DEB(k)%dTemperatureK
      CALL EvaluateSpeciesEnthalpyRateDifferential(molRate,h,dMol,dH,FB(k)%dSpeciesEnthalpyRate,code)
      IF (code/=EnergyBalanceOK) RETURN
    END DO
    status=0
  END SUBROUTINE

  SUBROUTINE check_full_jacobian(x)
    REAL(DP), INTENT(IN) :: x(2*neq)
    REAL(DP) :: jac(2*neq,2*neq),r(2*neq),rp(2*neq),rm(2*neq),up(2*neq),um(2*neq)
    REAL(DP) :: atol(2*neq),numeric(2*neq),err(2*neq),stepFD,maxErr
    INTEGER :: k,j
    INTEGER(I4B) :: status
    ncell=2
    oldInventory=0.0_DP
    oldEnergy=0.0_DP
    source=0.0_DP
    heatSource=0.0_DP
    CALL assemble(x,r,status,jac)
    CALL check(status==0,'coupled Jacobian evaluation')
    CALL check(ABS(jac(1,nt))>1.0E-5_DP .AND. ABS(jac(ns,nt))>1.0E-5_DP, &
         'temperature column couples component and phase residual')
    CALL check(ABS(jac(nt,2))>1.0E-5_DP .AND. ABS(jac(nt,nt))>1.0_DP, &
         'energy row couples chemistry and temperature')
    maxErr=0.0_DP
    DO k=1,2*neq
      j=MOD(k-1,neq)+1
      stepFD=1.0E-5_DP
      atol=[1.0E-6_DP,1.0E-7_DP,1.0E-8_DP,1.0E-8_DP,1.0E-8_DP,2.0E-3_DP, &
            1.0E-6_DP,1.0E-7_DP,1.0E-8_DP,1.0E-8_DP,1.0E-8_DP,2.0E-3_DP]
      IF (j==1) THEN
        stepFD=2.0_DP
        atol=atol*0.01_DP
      END IF
      IF (j==nt) stepFD=1.0E-3_DP
      up=x
      um=x
      up(k)=up(k)+stepFD
      um(k)=um(k)-stepFD
      CALL evaluate_residual(up,rp,status)
      CALL check(status==0,'positive FD perturbation')
      CALL evaluate_residual(um,rm,status)
      CALL check(status==0,'negative FD perturbation')
      numeric=(rp-rm)/(2.0_DP*stepFD)
      err=ABS(jac(:,k)-numeric)/(atol+3.0E-5_DP*MAX(ABS(jac(:,k)),ABS(numeric)))
      maxErr=MAX(maxErr,MAXVAL(err))
      IF (ANY(err>1.0_DP)) THEN
        WRITE(*,*) 'FAIL: full thermal Jacobian column ',k
        WRITE(*,*) 'Analytic: ',jac(:,k)
        WRITE(*,*) 'Numeric:  ',numeric
        WRITE(*,*) 'Scaled discrepancies: ',err
        STOP 1
      END IF
    END DO
    WRITE(*,'(A,ES12.4)') 'Maximum scaled coupled Jacobian discrepancy: ',maxErr
  END SUBROUTINE

  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.condition) THEN
      WRITE(*,*) 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestCoupledMultiphaseThermal
