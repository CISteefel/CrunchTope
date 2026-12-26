#include <petsc/finclude/petscksp.h>
PROGRAM TestMultiphaseDriver
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE SolveMultiphase
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper
  USE MultiphaseDriver
  USE MultiphaseBoundaryConditions, ONLY: BuildGasBoundaryFeed,BoundaryOK
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseAqueousKinetics, ONLY: AqueousRatePower3
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE MultiphaseThermalJacobian, ONLY: InitializeThermalNewtonControls
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,ncell=3,nd=ncell*neq
  REAL(DP), PARAMETER :: dtSec=12.0_DP,endSec=18.0_DP
  REAL(DP), PARAMETER :: outputs(4)=[0.0_DP,12.0_DP,16.0_DP,18.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c
  TYPE(MultiphaseGrid) :: g,baseGrid,workGrid
  TYPE(MultiphaseAssemblyGraph) :: graph
  TYPE(MultiphaseAcceptedInventory) :: old
  TYPE(MultiphaseAssemblyResult) :: r,r2
  TYPE(MultiphaseInitialState) :: state,baseState
  TYPE(MultiphaseClock) :: clock,baseClock
  TYPE(MultiphaseTimeOptions) :: policy
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseDriverOptions) :: driverOptions
  TYPE(MultiphaseDriverReport) :: report
  TYPE(MultiphaseForcingEvent) :: events(3),invalidEvents(3),noEvents(0)
  REAL(DP) :: xOld(nd),target(nd),rowScale(nd),colScale(nd),lower(nd),upper(nd),maxCorrection(nd)
  REAL(DP) :: expectedExternal(nc+1),expectedBoundary(nc+1),current(nc+1)
  REAL(DP) :: initialMineral,seenTimes(4),firstMineral,firstState(nd)
  INTEGER :: i,j,k,o,off,seen
  INTEGER(I4B) :: ierr
  LOGICAL :: failObserver,checkSchedule
  PetscErrorCode :: petscstatus

  CALL PetscInitialize(petscstatus)
  CALL require(petscstatus==0,'PETSc initialize')
  ! Manufactured database and reference coefficients; only for testing.
  ! Components H+, H2O, CO2(aq), O2(aq); secondary HCO3-, CO3--.
  ! Gas species CO2, H2O vapor, trace O2. Water slot intentionally not 1.
  a%WaterIndex=iw
  a%ActivityModel=ActivityHelgeson
  a%UseEquilibriumFit=.TRUE.
  a%UseDHFit=.TRUE.
  a%AqStoich=TRANSPOSE(RESHAPE([-1.0_DP,1.0_DP,1.0_DP,0.0_DP, &
                               -2.0_DP,1.0_DP,1.0_DP,0.0_DP],[nc,ns]))
  a%GasStoich=TRANSPOSE(RESHAPE([0.0_DP,0.0_DP,1.0_DP,0.0_DP, &
                                0.0_DP,1.0_DP,0.0_DP,0.0_DP, &
                                0.0_DP,0.0_DP,0.0_DP,1.0_DP],[nc,ng]))
  a%AqLog10K=[4.5_DP,8.0_DP]
  a%GasLog10K=[-0.3_DP,0.5_DP,0.5_DP]
  ALLOCATE(a%AqFit(ns,5),a%GasFit(ng,5))
  a%AqFit(1,:)=[0.2_DP,3.0_DP,1.0E-3_DP,30.0_DP,200.0_DP]
  a%AqFit(2,:)=[-0.1_DP,8.5_DP,2.0E-3_DP,-20.0_DP,110.0_DP]
  a%GasFit(1,:)=[0.1_DP,-0.7_DP,3.0E-4_DP,15.0_DP,100.0_DP]
  a%GasFit(2,:)=[0.04_DP,0.5_DP,1.0E-4_DP,5.0_DP,40.0_DP]
  a%GasFit(3,:)=[0.07_DP,0.1_DP,-2.0E-4_DP,-10.0_DP,80.0_DP]
  a%DHFit(1,:)=[0.49_DP,3.0E-4_DP,2.0E-6_DP,-1.0E-9_DP,2.0E-12_DP]
  a%DHFit(2,:)=[0.32_DP,2.0E-4_DP,-1.0E-6_DP,3.0E-9_DP,-1.0E-12_DP]
  a%DHFit(3,:)=[0.045_DP,1.0E-4_DP,1.0E-7_DP,2.0E-10_DP,1.0E-13_DP]
  a%DHConstant=a%DHFit(:,1)
  a%SpeciesWeight=[1.00794_DP,18.01528_DP,44.0095_DP,31.9988_DP,61.0168_DP,60.0089_DP]
  a%Charge=[1.0_DP,0.0_DP,0.0_DP,0.0_DP,-1.0_DP,-2.0_DP]
  a%IonSize=[9.0_DP,0.0_DP,0.0_DP,0.0_DP,4.0_DP,5.0_DP]
  a%SpeciesBdot=[0.04_DP,0.0_DP,0.0_DP,0.0_DP,0.06_DP,0.05_DP]
  a%SaltWeight=[0.5_DP,0.0_DP,0.2_DP,0.1_DP,1.0_DP,1.0_DP]
  a%WaterSoluteMask=[.TRUE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.,.TRUE.]
  a%GasMW=[0.0440095_DP,0.01801528_DP,0.0319988_DP]
  a%GasViscosityRef=[1.48E-5_DP,1.0E-5_DP,2.05E-5_DP]
  a%GasViscosityExponent=[0.8_DP,0.7_DP,0.7_DP]
  a%GasEnthalpyRef=[0.0_DP,44000.0_DP,0.0_DP]
  a%GasCp=[37.0_DP,34.0_DP,29.0_DP]
  a%GasConductivity=[0.018_DP,0.025_DP,0.027_DP]
  a%Porosity=0.27_DP
  a%NormalPermeability=1.0E-13_DP
  a%MolecularLiquid=1.0E-9_DP
  a%MolecularGas=2.0E-5_DP
  a%Capillary%ResidualLiquidSaturation=0.08_DP
  a%Capillary%AlphaPerPa=1.0E-4_DP
  a%Capillary%VanGenuchtenN=1.7_DP
  a%LiquidFlow%MassDensity=999.0_DP
  a%LiquidFlow%DynamicViscosity=9.0E-4_DP
  a%LiquidFlow%IsothermalCompressibility=4.5E-10_DP
  a%LiquidFlow%ThermalExpansion=2.8E-4_DP
  a%LiquidFlow%DensityLogMolalitySlope=0.02_DP
  a%LiquidFlow%ViscosityLogPressureSlope=1.0E-9_DP
  a%LiquidFlow%ViscosityLogTemperatureSlope=-0.015_DP
  a%LiquidFlow%ViscosityLogMolalitySlope=0.12_DP
  a%LiquidThermal%HeatCapacityJkgK=4180.0_DP
  a%LiquidThermal%EnthalpyMolalitySlope=120.0_DP
  a%LiquidThermal%ConductivityWmK=0.6_DP
  a%RockThermal%DensityKgM3=2680.0_DP
  a%RockThermal%HeatCapacityJkgK=850.0_DP
  a%RockThermal%ConductivityWmK=2.5_DP


  a%GasFit(1,2)=-3.0_DP
  ALLOCATE(g%Cell(ncell),g%Face(4),g%Reservoir(1))
  DO i=1,ncell
    o=(i-1)*neq
    g%Cell(i)%Chemistry=a
    g%Cell(i)%Volume=0.4_DP+0.15_DP*i
    g%Cell(i)%Chemistry%Porosity=0.20_DP+0.035_DP*i
    g%Cell(i)%Chemistry%NormalPermeability=1.0E-13_DP*i
    ALLOCATE(g%Cell(i)%ExternalComponent(nc))
    g%Cell(i)%ExternalComponent=[0.005_DP,0.02_DP,0.01_DP,0.0003_DP]*i
    g%Cell(i)%ExternalPower=3.0_DP*i
    IF(i==1) THEN
      ALLOCATE(g%Cell(i)%Minerals%Mineral(1),g%Cell(i)%Minerals%Mechanism(1), &
        g%Cell(i)%Minerals%Stoich(1,nc),g%Cell(i)%Minerals%Log10K(1),g%Cell(i)%Minerals%Fit(1,5))
    ELSE
      ALLOCATE(g%Cell(i)%Minerals%Mineral(0),g%Cell(i)%Minerals%Mechanism(0), &
        g%Cell(i)%Minerals%Stoich(0,nc),g%Cell(i)%Minerals%Log10K(0),g%Cell(i)%Minerals%Fit(0,5))
    END IF
    IF(i==2) THEN
      ALLOCATE(g%Cell(i)%Aqueous(1))
    ELSE
      ALLOCATE(g%Cell(i)%Aqueous(0))
    END IF
    target(o+1:o+neq)=[-6.0_DP+0.08_DP*(i-1),2.0E5_DP,-3.0_DP-0.1_DP*(i-1), &
         -10.0_DP+0.2_DP*(i-1),LOG(0.12_DP),LOG(0.96_DP),0.18_DP+0.02_DP*(i-1),333.15_DP-3.0_DP*(i-1)]
    CALL equilibrate(g%Cell(i)%Chemistry,target(o+1:o+neq))
  END DO
  CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,target(:neq),c,ierr)
  CALL require(ierr==CellChemistryOK,'mineral reference')
  ASSOCIATE(b=>g%Cell(1)%Minerals)
    b%Mineral(1)=CellMineralInventory(0.03_DP,3.0E-5_DP)
    b%Stoich(1,:)=[0.0_DP,2.0_DP,1.0_DP,0.0_DP]
    b%Log10K(1)=(DOT_PRODUCT(b%Stoich(1,:),c%LnPrimaryActivity)-0.5_DP)/LOG(10.0_DP)
    b%Fit=0.0_DP
    b%Mechanism(1)%MineralIndex=1
    b%Mechanism(1)%EquilibriumIndex=1
    b%Mechanism(1)%Law%Rate25=1.0E-4_DP
    b%Mechanism(1)%Law%ActivationKcalMol=10.0_DP
    b%Mechanism(1)%BaseArea=12.0_DP
    b%Mechanism(1)%WettingExponent=0.7_DP
    b%Mechanism(1)%DeltaHRef=-35000.0_DP
  END ASSOCIATE
  ASSOCIATE(b=>g%Cell(2)%Aqueous(1))
    b%RateType=AqueousRatePower3
    b%Stoich=[0.0_DP,-1.0_DP,1.0_DP,0.0_DP]
    ALLOCATE(b%Mechanism(1))
    b%Mechanism(1)%Rate25=2.0E-5_DP
    b%DeltaHRef=15000.0_DP
  END ASSOCIATE

  g%Reservoir(1)%Chemistry=a
  g%Reservoir(1)%X=target(2*neq+1:3*neq)
  g%Reservoir(1)%X(3)=g%Reservoir(1)%X(3)-0.15_DP
  g%Reservoir(1)%X(neq)=g%Reservoir(1)%X(neq)-4.0_DP
  CALL equilibrate(a,g%Reservoir(1)%X)
  g%Face(1)%Left=1
  g%Face(1)%Right=2
  g%Face(2)%Left=2
  g%Face(2)%Right=3
  g%Face(3)%Left=2
  g%Face(3)%Right=1 ! duplicate neighbor in the reverse orientation
  g%Face(4)%Left=3
  g%Face(4)%Right=0
  g%Face(4)%Reservoir=1
  DO i=1,4
    g%Face(i)%Geometry=DarcyFaceGeometry(0.2_DP+0.05_DP*i,0.35_DP,0.45_DP,0.0_DP)
  END DO
  g%Face(2)%Geometry%GravityNormal=-9.81_DP
  g%Face(3)%NormalKLeft=1.5E-13_DP
  g%Face(3)%NormalKRight=2.5E-13_DP
  ! Test optional component heat weights with synthetic values.
  g%LiquidDiffusionHRef=[1000.0_DP,2000.0_DP,-3000.0_DP,1000.0_DP]
  g%LiquidDiffusionCp=[10.0_DP,20.0_DP,5.0_DP,3.0_DP]

  CALL InitializeMultiphaseAssemblyGraph(g,graph,ierr)
  CALL require(ierr==AssemblyOK .AND. graph%Ready,'initialize sparse graph')
  CALL require(graph%nBlock==7,'unique cell stencil, including duplicate faces')
  CALL require(ALL(graph%RowPointer==[1,3,6,8]),'CSR row pointers')
  CALL require(ALL(graph%ColumnCell==[1,2,1,2,3,2,3]),'CSR sorted columns')

  xOld=target
  DO i=1,ncell
    o=(i-1)*neq
    xOld(o+3)=xOld(o+3)+0.04_DP
    xOld(o+neq)=xOld(o+neq)-2.0_DP
    CALL equilibrate(g%Cell(i)%Chemistry,xOld(o+1:o+neq))
  END DO
  CALL CaptureMultiphaseInventory(g,xOld,old,ierr)
  CALL require(ierr==AssemblyOK .AND. old%Ready,'capture old-time storage')
  ! Initial forcing at t=0 will be activated only AFTER the initial snapshot.
  baseGrid=g
  CALL InitializeThermalNewtonControls(graph%Layout,[0.9_DP,0.9_DP,0.9_DP],1.0E6_DP,1000.0_DP, &
       15.0_DP,273.0_DP,1000.0_DP,30.0_DP,colScale,lower,upper,maxCorrection,ierr)
  CALL require(ierr==MultiphaseNewtonOK,'Newton controls')
  CALL AssembleMultiphase(g,graph,old,target,dtSec,.TRUE.,r,ierr)
  CALL require(ierr==AssemblyOK,'manufactured target assembly')
  DO i=1,ncell
    o=(i-1)*neq
    DO j=1,neq
      rowScale(o+j)=1.0E-12_DP
      DO k=graph%RowPointer(i),graph%RowPointer(i+1)-1
        off=(graph%ColumnCell(k)-1)*neq
        rowScale(o+j)=MAX(rowScale(o+j),MAXVAL(ABS(r%Block(j,:,k)*colScale(off+1:off+neq))))
      END DO
    END DO
    CALL require(MAXVAL(ABS(r%Residual(o+nc+1:o+nc+3)))<1.0E-11_DP,'target closures')
    g%Cell(i)%ExternalComponent=g%Cell(i)%ExternalComponent+r%Residual(o+1:o+nc)
    g%Cell(i)%ExternalPower=g%Cell(i)%ExternalPower+r%Residual(o+neq)
  END DO
  state%X=xOld
  state%Old=old
  state%Graph=graph
  state%Ready=.TRUE.
  options%ResidualTolerance=1.0E-10_DP
  baseState=state
  initialMineral=baseGrid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction
  firstMineral=r%Minerals(1)%VolumeFraction(1)

  events(1)%TimeSec=0.0_DP
  ALLOCATE(events(1)%Cell(ncell))
  DO i=1,ncell
    events(1)%Cell(i)%Cell=i
    events(1)%Cell(i)%ExternalComponent=g%Cell(i)%ExternalComponent
    events(1)%Cell(i)%SetExternalPower=.TRUE.
    events(1)%Cell(i)%ExternalPower=g%Cell(i)%ExternalPower
  END DO

  ! For the next interval, manufacture external rates that preserve
  ! the first target with its newly accepted mineral history. This
  ! second set of rates is independently known before running the driver.
  workGrid=g
  DO i=1,ncell
    workGrid%Cell(i)%Minerals%Mineral%OldVolumeFraction=r%Minerals(i)%VolumeFraction
  END DO
  CALL AssembleMultiphase(workGrid,graph,r%Current,target,3.0_DP,.FALSE.,r2,ierr)
  CALL require(ierr==AssemblyOK,'second forcing manufacture')
  events(2)%TimeSec=12.0_DP
  ALLOCATE(events(2)%Cell(ncell))
  DO i=1,ncell
    o=(i-1)*neq
    events(2)%Cell(i)%Cell=i
    events(2)%Cell(i)%ExternalComponent=workGrid%Cell(i)%ExternalComponent+r2%Residual(o+1:o+nc)
    events(2)%Cell(i)%SetExternalPower=.TRUE.
    events(2)%Cell(i)%ExternalPower=workGrid%Cell(i)%ExternalPower+r2%Residual(o+neq)
  END DO

  ! Non-output event at 15 s: switch on a small mixed-gas injection
  ! and an independent 50 W heat source, and change reservoir temperature.
  ! The topology remains identical for the entire run.
  events(3)%TimeSec=15.0_DP
  ALLOCATE(events(3)%Cell(1),events(3)%Reservoir(1))
  events(3)%Cell(1)%Cell=2
  ALLOCATE(events(3)%Cell(1)%Boundary(1))
  ASSOCIATE(b=>events(3)%Cell(1)%Boundary(1))
    b%GasRate=1.0E-7_DP
    b%HeatPower=50.0_DP
    CALL BuildGasBoundaryFeed(a,2.0E5_DP,320.0_DP,[0.8_DP,0.15_DP,0.05_DP],b%GasFeed,ierr)
    CALL require(ierr==BoundaryOK,'mixed gas feed')
    expectedBoundary(:nc)=3.0_DP*b%GasRate*b%GasFeed%Component
    expectedBoundary(nc+1)=3.0_DP*(b%GasRate*b%GasFeed%EnthalpyDensity+b%HeatPower)
  END ASSOCIATE
  events(3)%Reservoir(1)%Reservoir=1
  events(3)%Reservoir(1)%X=baseGrid%Reservoir(1)%X
  events(3)%Reservoir(1)%X(neq)=events(3)%Reservoir(1)%X(neq)-1.0_DP
  CALL equilibrate(a,events(3)%Reservoir(1)%X)

  expectedExternal=0.0_DP
  DO i=1,ncell
    expectedExternal=expectedExternal+12.0_DP*[events(1)%Cell(i)%ExternalComponent,events(1)%Cell(i)%ExternalPower]+ &
         6.0_DP*[events(2)%Cell(i)%ExternalComponent,events(2)%Cell(i)%ExternalPower]
  END DO
  policy%InitialDtSec=24.0_DP
  policy%MaximumDtSec=48.0_DP
  policy%MinimumDtSec=12.0_DP
  policy%FastIterations=8
  policy%SlowIterations=20
  CALL InitializeMultiphaseClock(0.0_DP,policy,baseClock,ierr)
  CALL require(ierr==TimeStepOK,'initialize clock')
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  failObserver=.FALSE.
  checkSchedule=.TRUE.
  seenTimes=-1.0_DP
  CALL run(outputs,events)
  CALL require(ierr==DriverOK .AND. report%Completed,'completed simulation')
  CALL require(clock%TimeSec==endSec .AND. report%LastAcceptedSec==endSec,'exact end time')
  CALL require(clock%AcceptedSteps==4 .AND. report%AcceptedSteps==4,'four steps: 12,3,1,2 s')
  CALL require(report%ForcingEvents==3,'three forcing events')
  CALL require(seen==4 .AND. report%OutputEvents==4 .AND. ALL(seenTimes==outputs),'four outputs, no duplicates')
  CALL require(MAXVAL(ABS((firstState-target)/colScale))<1.0E-5_DP,'first manufactured state recovered')
  CALL require(ABS(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction-firstMineral)>1.0E-10_DP,'mineral history advanced')
  CALL require(ALL(g%Reservoir(1)%X==events(3)%Reservoir(1)%X),'reservoir update applied')
  CALL require(g%Cell(1)%Chemistry%Porosity==baseGrid%Cell(1)%Chemistry%Porosity,'porosity remains lagged')
  CALL require(report%Balance%Ready,'budget ready')
  CALL require(MAXVAL(ABS(report%Balance%External-expectedExternal)/MAX(1.0_DP,ABS(expectedExternal)))<1.0E-12_DP, &
       'integrated prescribed external sources')
  CALL require(MAXVAL(ABS(report%Balance%PhaseBoundary-expectedBoundary)/MAX(1.0_DP,ABS(expectedBoundary)))<1.0E-12_DP, &
       'gas injection and heat integrated from exact forcing event')
  CALL require(ANY(ABS(report%Balance%Reservoir)>0.0_DP),'nonzero reservoir exchange')
  current=0.0_DP
  DO i=1,ncell
    current=current+g%Cell(i)%Volume*[state%Old%Mobile(:,i),state%Old%Energy(i)]
  END DO
  CALL require(ALL(current==report%Balance%Current),'accepted total component/energy amounts')
  CALL require(MAXVAL(report%Balance%RelativeDefect)<1.0E-8_DP,'domain-wide conservation')
  WRITE(*,'(A,4F8.2)') 'Output times (s): ',seenTimes
  WRITE(*,'(A,ES12.4)') 'Maximum cumulative scaled balance defect: ',MAXVAL(report%Balance%RelativeDefect)

  ! Invalid schedule rejected before mutation or any output.
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  checkSchedule=.FALSE.
  invalidEvents=events
  invalidEvents(2)%TimeSec=0.0_DP
  CALL run(outputs,invalidEvents)
  CALL require(ierr==DriverInvalid .AND. seen==0,'duplicate forcing times rejected')
  CALL require(ALL(state%X==baseState%X) .AND. clock%TimeSec==0.0_DP,'invalid schedule preserves initial state')
  CALL require(g%Cell(1)%ExternalPower==baseGrid%Cell(1)%ExternalPower,'invalid schedule preserves forcing')

  ! At a failed timestep the pending future event is not applied,
  ! the ledger is unchanged, and no unaccepted output is produced.
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  policy%MaxTemperatureChangeK=0.1_DP
  CALL run(outputs,events)
  CALL require(ierr==DriverStepFailure .AND. .NOT.report%Completed,'failed timestep propagated')
  CALL require(report%LastTimeStepStatus==TimeStepMinimum,'timestep floor reached')
  CALL require(report%AcceptedSteps==0 .AND. report%ForcingEvents==1 .AND. seen==1,'no advancement or future forcing')
  CALL require(ALL(state%X==baseState%X) .AND. clock%TimeSec==0.0_DP,'failed step preserves accepted state')
  CALL require(ALL(state%Old%Mobile==baseState%Old%Mobile) .AND. ALL(state%Old%Energy==baseState%Old%Energy), &
       'failed step preserves inventories')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==initialMineral,'failed step preserves mineral history')
  CALL require(ALL(report%Balance%Current==report%Balance%Initial) .AND. ALL(report%Balance%External==0.0_DP), &
       'failed step not added to budget')
  policy%MaxTemperatureChangeK=0.0_DP

  ! An output write failure on the first accepted (non-initial) output
  ! must not replay or undo the physical step. The next forcing is not applied.
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  failObserver=.TRUE.
  CALL run(outputs,events)
  CALL require(ierr==DriverOutputFailure .AND. report%CallbackStatus==99,'observer failure propagated')
  CALL require(clock%TimeSec==12.0_DP .AND. report%AcceptedSteps==1 .AND. report%ForcingEvents==1, &
       'accepted state retained across output failure')
  CALL require(report%Balance%Ready .AND. MAXVAL(report%Balance%RelativeDefect)<1.0E-8_DP,'accepted budget retained')
  failObserver=.FALSE.

  ! Stop after the first physical step, without applying the next
  ! forcing. Continue from the accepted clock with remaining events.
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  driverOptions%MaxAcceptedSteps=1
  CALL run(outputs,events)
  CALL require(ierr==DriverStepLimit .AND. clock%TimeSec==12.0_DP,'accepted step limit')
  CALL require(report%ForcingEvents==1 .AND. seen==2,'pending forcing not applied at step limit')
  driverOptions%MaxAcceptedSteps=1000000
  driverOptions%OutputInitial=.FALSE.
  seen=0
  CALL run(outputs(3:),events(2:))
  CALL require(ierr==DriverOK .AND. clock%TimeSec==18.0_DP,'continue from accepted clock')
  CALL require(report%StartSec==12.0_DP .AND. report%AcceptedSteps==3 .AND. clock%AcceptedSteps==4, &
       'continuation counters')
  CALL require(seen==2 .AND. ALL(seenTimes(:2)==outputs(3:)),'continuation output times')
  CALL require(report%ForcingEvents==2 .AND. MAXVAL(report%Balance%RelativeDefect)<1.0E-8_DP, &
       'continuation events and interval budget')
  driverOptions%OutputInitial=.TRUE.

  ! Invalid reservoir at same event as a valid source update. Reject
  ! the entire event before any change to the grid forcing.
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  invalidEvents=events
  ALLOCATE(invalidEvents(1)%Reservoir(1))
  invalidEvents(1)%Reservoir(1)%Reservoir=1
  invalidEvents(1)%Reservoir(1)%X=g%Reservoir(1)%X
  invalidEvents(1)%Reservoir(1)%X(iw)=-1.0_DP
  CALL run(outputs,invalidEvents)
  CALL require(ierr==DriverForcingFailure .AND. report%FailedEvent==1 .AND. report%FailedReservoir==1, &
       'invalid reservoir event rejected')
  CALL require(g%Cell(1)%ExternalPower==baseGrid%Cell(1)%ExternalPower .AND. &
       ALL(g%Reservoir(1)%X==baseGrid%Reservoir(1)%X),'no partial forcing update')

  ! Zero-duration run: deduplicate initial and final snapshot with no solve.
  g=baseGrid
  state=baseState
  clock=baseClock
  seen=0
  CALL RunMultiphaseSimulation(g,state,clock,0.0_DP,[0.0_DP],noEvents,policy,options, &
       rowScale,colScale,lower,upper,maxCorrection,driverOptions,report,ierr,observe)
  CALL require(ierr==DriverOK .AND. seen==1 .AND. report%AcceptedSteps==0,'zero-duration run')

  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')
  WRITE(*,'(A)') 'PASS: main simulation loop, output scheduling, forcing events, cumulative budgets and failure handling.'

CONTAINS
  SUBROUTINE run(times,schedule)
    REAL(DP), INTENT(IN) :: times(:)
    TYPE(MultiphaseForcingEvent), INTENT(IN) :: schedule(:)
    CALL RunMultiphaseSimulation(g,state,clock,endSec,times,schedule,policy,options, &
         rowScale,colScale,lower,upper,maxCorrection,driverOptions,report,ierr,observe)
    IF (ierr/=DriverOK) WRITE(*,*) 'Driver status:',ierr,' time:',clock%TimeSec, &
         ' status:',report%LastTimeStepStatus,' message:',TRIM(report%Message), &
         ' kernel:',TRIM(report%LastStep%LastSolve%FailedKernel)
  END SUBROUTINE

  SUBROUTINE observe(grid,accepted,stepClock,snapshot,acceptedStep,status)
    TYPE(MultiphaseGrid), INTENT(IN) :: grid
    TYPE(MultiphaseInitialState), INTENT(IN) :: accepted
    TYPE(MultiphaseClock), INTENT(IN) :: stepClock
    TYPE(MultiphaseDriverReport), INTENT(IN) :: snapshot
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: acceptedStep
    INTEGER(I4B), INTENT(OUT) :: status
    status=0
    IF (failObserver .AND. stepClock%TimeSec>0.0_DP) THEN
      status=99
      RETURN
    END IF
    seen=seen+1
    CALL require(seen<=SIZE(seenTimes),'too many output events')
    seenTimes(seen)=stepClock%TimeSec
    IF (stepClock%TimeSec==snapshot%StartSec) THEN
      CALL require(.NOT.acceptedStep%Ready,'initial snapshot has no preceding step flux')
    ELSE
      CALL require(acceptedStep%Ready .AND. acceptedStep%Current%Ready,'only accepted step flux at output')
      CALL require(ALL(acceptedStep%Current%Mobile==accepted%Old%Mobile),'output inventory matches last solve')
    END IF
    IF (.NOT.checkSchedule) RETURN
    CALL require(snapshot%Balance%Ready .AND. snapshot%LastAcceptedSec==stepClock%TimeSec,'output is an accepted state')
    CALL require(MAXVAL(snapshot%Balance%RelativeDefect)<1.0E-8_DP,'output budget')
    SELECT CASE(seen)
    CASE(1)
      CALL require(stepClock%TimeSec==0.0_DP .AND. snapshot%ForcingEvents==0,'initial output before first forcing')
      CALL require(grid%Cell(1)%ExternalPower==baseGrid%Cell(1)%ExternalPower,'initial previous forcing')
    CASE(2)
      CALL require(stepClock%TimeSec==12.0_DP .AND. snapshot%ForcingEvents==1,'coincident output before switch')
      CALL require(grid%Cell(1)%ExternalPower==events(1)%Cell(1)%ExternalPower,'old forcing at switch output')
      firstState=accepted%X
      CALL require(ABS(grid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction-firstMineral)<1.0E-8_DP,'first mineral state')
    CASE(3,4)
      CALL require(snapshot%ForcingEvents==3,'non-output forcing event applied')
      CALL require(ALLOCATED(grid%Cell(2)%Boundary),'new phase boundary')
      CALL require(grid%Cell(2)%Boundary(1)%GasRate==1.0E-7_DP,'switched gas rate')
      CALL require(ALL(grid%Reservoir(1)%X==events(3)%Reservoir(1)%X),'new reservoir at output')
    END SELECT
  END SUBROUTINE

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF(.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 2
    END IF
  END SUBROUTINE

  SUBROUTINE equilibrate(data,v)
    TYPE(CellChemistryData), INTENT(IN) :: data
    REAL(DP), INTENT(INOUT) :: v(:)
    TYPE(CellChemistryResult) :: s
    INTEGER(I4B) :: status
    INTEGER :: it
    DO it=1,50
      CALL EvaluateCellChemistry(data,v,s,status)
      CALL require(status==CellChemistryOK,'manufactured closure construction')
      v(nc+1)=LOG(s%Closure%CalculatedIonicStrength)
      v(nc+2)=LOG(s%Closure%CalculatedWaterActivity)
      IF(MAXVAL(ABS(s%Closure%Residual))<1.0E-13_DP) EXIT
    END DO
    v(iw)=1.0E5_DP*EXP(s%Phase%LnBubblePressureRatio)-s%CapillaryPressurePa
    CALL EvaluateCellChemistry(data,v,s,status)
    CALL require(status==CellChemistryOK,'equilibrated reference state')
    CALL require(MAXVAL(ABS(s%Closure%Residual))<1.0E-11_DP .AND. &
         ABS(s%Phase%ConstraintResidual)<1.0E-11_DP,'reference state chemical and phase closure')
  END SUBROUTINE
END PROGRAM TestMultiphaseDriver
