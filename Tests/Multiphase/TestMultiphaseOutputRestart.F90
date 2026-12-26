#include <petsc/finclude/petscksp.h>
PROGRAM TestMultiphaseOutputRestart
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT8
  USE MultiphaseAssembly
  USE SolveMultiphase
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper
  USE MultiphaseDriver
  USE MultiphaseOutput
  USE MultiphaseRestart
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
  CHARACTER(*), PARAMETER :: modelID='manufactured-test-model-v1'
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c
  TYPE(MultiphaseGrid) :: g,baseGrid,workGrid,referenceGrid,savedGrid
  TYPE(MultiphaseAssemblyGraph) :: graph
  TYPE(MultiphaseAcceptedInventory) :: old
  TYPE(MultiphaseAssemblyResult) :: r,r2
  TYPE(MultiphaseInitialState) :: state,baseState,referenceState,savedState,state12,state16
  TYPE(MultiphaseClock) :: clock,baseClock,referenceClock,savedClock,clock12,clock16
  TYPE(MultiphaseTimeOptions) :: policy
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseDriverOptions) :: driverOptions
  TYPE(MultiphaseDriverReport) :: report,referenceReport
  TYPE(MultiphaseForcingEvent) :: events(3),noEvents(0)
  TYPE(MultiphaseOutputMetadata) :: metadata
  TYPE(MultiphaseRestartHistory) :: history
  TYPE(MultiphaseBalance) :: merged,budget12,budget16
  REAL(DP) :: xOld(nd),target(nd),rowScale(nd),colScale(nd),lower(nd),upper(nd),maxCorrection(nd)
  REAL(DP) :: expectedExternal(nc+1),expectedBoundary(nc+1)
  REAL(DP) :: initialMineral,firstMineral,mineral12,mineral16,error
  INTEGER :: i,j,k,o,off,mode,probeUnit,u,ios,length,cellID,quantity,hasGas
  INTEGER(I4B) :: ierr
  CHARACTER(2048) :: line
  CHARACTER(64) :: label
  REAL(DP) :: t,values(7),gasValues(4)
  INTEGER(INT8), ALLOCATABLE :: bytes(:)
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
  metadata%ComponentName=[CHARACTER(64)::'H+','H2O','CO2(aq)','O2(aq)']
  metadata%AqueousName=[CHARACTER(64)::'H+','H2O','CO2(aq)','O2(aq)','HCO3-','CO3--']
  metadata%GasName=[CHARACTER(64)::'CO2(g)','H2O(g)','O2(g)']
  metadata%HydrogenIndex=1
  ALLOCATE(metadata%CellCenterM(3,ncell),metadata%MineralName(1,ncell))
  metadata%CellCenterM=0.0_DP
  metadata%CellCenterM(1,:)=[0.25_DP,0.75_DP,1.25_DP]
  metadata%MineralName='test_mineral'

  ! The reference run produces outputs and checkpoints at the driver's
  ! exact accepted times, before any coincident new forcing is applied.
  g=baseGrid
  state=baseState
  clock=baseClock
  mode=1
  OPEN(NEWUNIT=probeUnit,FILE='probe.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
  CALL require(ios==0,'open probe file')
  CALL run(outputs,events)
  CALL require(ierr==DriverOK .AND. report%Completed,'uninterrupted run')
  CLOSE(probeUnit,IOSTAT=ios)
  CALL require(ios==0,'close probe file')
  referenceGrid=g
  referenceState=state
  referenceClock=clock
  referenceReport=report

  ! Output record counts, initial flux means no step (not zero flow),
  ! cell/species ordering, and component inventory partition.
  CALL requireRows('mp_0-faces.tsv',0)
  CALL requireRows('mp_0-sources.tsv',0)
  CALL requireRows('mp_18-cells.tsv',ncell)
  CALL requireRows('mp_18-components.tsv',ncell*nc)
  CALL requireRows('mp_18-aqueous.tsv',ncell*(nc+ns))
  CALL requireRows('mp_18-gas.tsv',ncell*ng)
  CALL requireRows('mp_18-minerals.tsv',1)
  CALL requireRows('mp_18-faces.tsv',SIZE(g%Face)*(nc+1))
  CALL requireRows('mp_18-sources.tsv',ncell*(nc+1))
  CALL requireRows('mp_18-balance.tsv',nc+1)
  CALL requireRows('probe.tsv',SIZE(outputs)*nc)
  OPEN(NEWUNIT=u,FILE='mp_18-components.tsv',STATUS='OLD',ACTION='READ',IOSTAT=ios)
  CALL require(ios==0,'open component output')
  READ(u,'(A)',IOSTAT=ios) line
  CALL require(ios==0,'component header')
  DO i=1,ncell
    DO j=1,nc
      READ(u,'(A)',IOSTAT=ios) line
      CALL require(ios==0,'component row')
      READ(line,*,IOSTAT=ios) t,cellID,quantity,label,values
      CALL require(ios==0,'parse tabular component row')
      CALL require(t==18.0_DP .AND. cellID==i .AND. quantity==j,'component time and indexing')
      CALL require(TRIM(label)==TRIM(metadata%ComponentName(j)),'component label')
      CALL require(ABS(values(4)+values(5)-values(6))<1.0E-12_DP*MAX(1.0_DP,ABS(values(6))), &
           'phase bulk inventory sums to mobile total')
      CALL require(ABS(values(6)-state%Old%Mobile(j,i))<1.0E-12_DP*MAX(1.0_DP,ABS(values(6))), &
           'accepted stored total')
    END DO
  END DO
  CLOSE(u)

  ! Refuse to overwrite an existing good checkpoint.
  CALL WriteMultiphaseRestart('checkpoint16.bin',modelID,g,state,clock,report%Balance,ierr)
  CALL require(ierr==MPRestartIO,'checkpoint cannot be overwritten')

  ! Restore from BEFORE the forcing switch at 12 seconds. Include that
  ! coincident event in the resumed schedule, exclude the saved output.
  g=baseGrid
  state=baseState
  clock=baseClock
  CALL ReadMultiphaseRestart('checkpoint12.bin',modelID,g,state,clock,history,ierr)
  CALL require(ierr==MPRestartOK,'read checkpoint12')
  CALL require(ALL(state%X==state12%X) .AND. ALL(state%Old%Mobile==state12%Old%Mobile) .AND. &
       ALL(state%Old%Energy==state12%Old%Energy),'exact saved vector and inventories at 12 s')
  CALL require(clock%TimeSec==12.0_DP .AND. clock%NextDtSec==clock12%NextDtSec .AND. &
       clock%AcceptedSteps==clock12%AcceptedSteps,'exact saved clock at 12 s')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==mineral12,'exact mineral fraction at 12 s')
  CALL require(ALL(g%Cell(1)%ExternalComponent==events(1)%Cell(1)%ExternalComponent),'pre-switch forcing restored')
  CALL require(ALL(history%Balance%External==budget12%External),'saved budget at 12 s')
  mode=0
  driverOptions%OutputInitial=.FALSE.
  CALL run(outputs(3:),events(2:))
  CALL require(ierr==DriverOK .AND. report%Completed,'resumption from 12 s')
  CALL compareReference()

  ! Restore a later checkpoint with active gas injection and a changed
  ! reservoir. There are no future forcing events to replay.
  g=baseGrid
  state=baseState
  clock=baseClock
  CALL ReadMultiphaseRestart('checkpoint16.bin',modelID,g,state,clock,history,ierr)
  CALL require(ierr==MPRestartOK,'read checkpoint16')
  CALL require(ALL(state%X==state16%X) .AND. ALL(state%Old%Mobile==state16%Old%Mobile) .AND. &
       ALL(state%Old%Energy==state16%Old%Energy),'exact saved vector and inventories at 16 s')
  CALL require(clock%TimeSec==16.0_DP .AND. clock%NextDtSec==clock16%NextDtSec .AND. &
       clock%AcceptedSteps==clock16%AcceptedSteps,'exact saved clock at 16 s')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==mineral16,'exact mineral fraction at 16 s')
  CALL require(ALL(g%Reservoir(1)%X==events(3)%Reservoir(1)%X),'active reservoir restored')
  CALL require(ALLOCATED(g%Cell(2)%Boundary),'active boundary restored')
  CALL require(g%Cell(2)%Boundary(1)%GasRate==events(3)%Cell(1)%Boundary(1)%GasRate .AND. &
       g%Cell(2)%Boundary(1)%HeatPower==50.0_DP,'active injection and heat restored')
  CALL require(ALL(g%Cell(2)%Boundary(1)%GasFeed%Component==events(3)%Cell(1)%Boundary(1)%GasFeed%Component), &
       'feed component totals restored exactly')
  CALL require(ALL(history%Balance%External==budget16%External),'saved budget at 16 s')
  CALL run(outputs(4:),noEvents)
  CALL require(ierr==DriverOK .AND. report%Completed,'resumption from 16 s')
  CALL compareReference()

  ! A wrong identity, a geometry mismatch, truncation and a flipped
  ! byte must each be rejected without changing the accepted state.
  savedGrid=g
  savedState=state
  savedClock=clock
  CALL ReadMultiphaseRestart('checkpoint16.bin','different-model',g,state,clock,history,ierr)
  CALL require(ierr==MPRestartMismatch,'model identity mismatch')
  CALL unchanged()
  g%Cell(1)%Volume=g%Cell(1)%Volume*2.0_DP
  CALL ReadMultiphaseRestart('checkpoint16.bin',modelID,g,state,clock,history,ierr)
  CALL require(ierr==MPRestartMismatch,'geometry mismatch')
  CALL require(g%Cell(1)%Volume==savedGrid%Cell(1)%Volume*2.0_DP,'mismatch does not replace template geometry')
  g%Cell(1)%Volume=savedGrid%Cell(1)%Volume
  CALL unchanged()
  OPEN(NEWUNIT=u,FILE='checkpoint16.bin',ACCESS='STREAM',FORM='UNFORMATTED',STATUS='OLD',ACTION='READ',IOSTAT=ios)
  CALL require(ios==0,'open checkpoint byte test')
  INQUIRE(UNIT=u,SIZE=length,IOSTAT=ios)
  CALL require(ios==0 .AND. length>100,'checkpoint size')
  ALLOCATE(bytes(length))
  READ(u,IOSTAT=ios) bytes
  CALL require(ios==0,'read checkpoint bytes')
  CLOSE(u)
  OPEN(NEWUNIT=u,FILE='truncated.bin',ACCESS='STREAM',FORM='UNFORMATTED',STATUS='NEW',ACTION='WRITE')
  WRITE(u) bytes(:length-20)
  CLOSE(u)
  CALL ReadMultiphaseRestart('truncated.bin',modelID,g,state,clock,history,ierr)
  CALL require(ierr==MPRestartCorrupt,'truncated checkpoint detected')
  CALL unchanged()
  bytes(length/2)=IEOR(bytes(length/2),1_INT8)
  OPEN(NEWUNIT=u,FILE='corrupted.bin',ACCESS='STREAM',FORM='UNFORMATTED',STATUS='NEW',ACTION='WRITE')
  WRITE(u) bytes
  CLOSE(u)
  CALL ReadMultiphaseRestart('corrupted.bin',modelID,g,state,clock,history,ierr)
  CALL require(ierr==MPRestartCorrupt,'checksum detects bit flip')
  CALL unchanged()

  ! An absent gas phase is reported with finite candidate composition,
  ! zero gas-phase bulk inventory, and a false phase-presence flag.
  g=baseGrid
  state=baseState
  clock=baseClock
  state%X(nc+3)=0.0_DP
  state%X(iw)=state%X(iw)+1.0E5_DP
  CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,state%X(:neq),c,ierr)
  CALL require(ierr==CellChemistryOK .AND. .NOT.c%Phase%HasGas,'absent gas state')
  CALL require(ABS(c%Phase%ConstraintResidual)<1.0E-10_DP,'absent gas closure')
  CALL CaptureMultiphaseInventory(g,state%X,state%Old,ierr)
  CALL require(ierr==AssemblyOK,'capture absent gas inventory')
  driverOptions%OutputInitial=.TRUE.
  mode=2
  CALL RunMultiphaseSimulation(g,state,clock,0.0_DP,[0.0_DP],noEvents,policy,options, &
       rowScale,colScale,lower,upper,maxCorrection,driverOptions,report,ierr,observe)
  CALL require(ierr==DriverOK,'absent gas snapshot')
  OPEN(NEWUNIT=u,FILE='no_gas-gas.tsv',STATUS='OLD',ACTION='READ',IOSTAT=ios)
  CALL require(ios==0,'open absent gas output')
  READ(u,'(A)',IOSTAT=ios) line
  CALL require(ios==0,'gas header')
  DO j=1,ng
    READ(u,'(A)',IOSTAT=ios) line
    CALL require(ios==0,'gas row')
    READ(line,*,IOSTAT=ios) t,cellID,hasGas,quantity,label,gasValues
    CALL require(ios==0,'parse gas row')
    CALL require(cellID==1 .AND. hasGas==0 .AND. gasValues(4)==0.0_DP,'absent phase has zero bulk gas')
  END DO
  CLOSE(u)
  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')
  WRITE(*,'(A)') 'PASS: accepted-state output, probes, absent phase, exact restart, resumed budgets and corrupt-file rejection.'

CONTAINS
  SUBROUTINE run(times,schedule)
    REAL(DP), INTENT(IN) :: times(:)
    TYPE(MultiphaseForcingEvent), INTENT(IN) :: schedule(:)
    CALL RunMultiphaseSimulation(g,state,clock,endSec,times,schedule,policy,options, &
         rowScale,colScale,lower,upper,maxCorrection,driverOptions,report,ierr,observe)
    IF (ierr/=DriverOK) WRITE(*,*) 'Driver status:',ierr,' time:',clock%TimeSec,' message:',TRIM(report%Message), &
         ' callback:',report%CallbackStatus,' kernel:',TRIM(report%LastStep%LastSolve%FailedKernel)
  END SUBROUTINE

  SUBROUTINE observe(grid,accepted,stepClock,snapshot,acceptedStep,status)
    TYPE(MultiphaseGrid), INTENT(IN) :: grid
    TYPE(MultiphaseInitialState), INTENT(IN) :: accepted
    TYPE(MultiphaseClock), INTENT(IN) :: stepClock
    TYPE(MultiphaseDriverReport), INTENT(IN) :: snapshot
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: acceptedStep
    INTEGER(I4B), INTENT(OUT) :: status
    CHARACTER(32) :: prefix
    status=0
    IF (mode==0) RETURN
    IF (mode==2) THEN
      CALL WriteMultiphaseSnapshot('no_gas',grid,accepted,stepClock,metadata,snapshot%Balance,acceptedStep,status)
      RETURN
    END IF
    WRITE(prefix,'(A,I0)') 'mp_',NINT(stepClock%TimeSec)
    CALL WriteMultiphaseSnapshot(TRIM(prefix),grid,accepted,stepClock,metadata,snapshot%Balance,acceptedStep,status)
    IF (status/=MPOutputOK) RETURN
    CALL WriteMultiphaseProbeRows(probeUnit,grid,accepted,stepClock,metadata,[2],stepClock%TimeSec==0.0_DP,status)
    IF (status/=MPOutputOK) RETURN
    IF (stepClock%TimeSec==12.0_DP) THEN
      state12=accepted
      clock12=stepClock
      budget12=snapshot%Balance
      mineral12=grid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction
      CALL WriteMultiphaseRestart('checkpoint12.bin',modelID,grid,accepted,stepClock,snapshot%Balance,status)
    ELSE IF (stepClock%TimeSec==16.0_DP) THEN
      state16=accepted
      clock16=stepClock
      budget16=snapshot%Balance
      mineral16=grid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction
      CALL WriteMultiphaseRestart('checkpoint16.bin',modelID,grid,accepted,stepClock,snapshot%Balance,status)
    END IF
  END SUBROUTINE

  SUBROUTINE requireRows(path,expected)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER, INTENT(IN) :: expected
    INTEGER :: f,code,count
    CHARACTER(2048) :: record
    OPEN(NEWUNIT=f,FILE=path,STATUS='OLD',ACTION='READ',IOSTAT=code)
    CALL require(code==0,'open '//path)
    READ(f,'(A)',IOSTAT=code) record
    CALL require(code==0 .AND. INDEX(record,'time_s')==1,'header '//path)
    count=0
    DO
      READ(f,'(A)',IOSTAT=code) record
      IF (code<0) EXIT
      CALL require(code==0,'read '//path)
      count=count+1
    END DO
    CLOSE(f)
    CALL require(count==expected,'row count '//path)
  END SUBROUTINE

  SUBROUTINE compareReference()
    REAL(DP) :: err
    CALL require(clock%TimeSec==referenceClock%TimeSec .AND. clock%AcceptedSteps==referenceClock%AcceptedSteps .AND. &
         clock%RejectedAttempts==referenceClock%RejectedAttempts,'resumed accepted clock')
    err=MAXVAL(ABS((state%X-referenceState%X)/colScale))
    CALL require(err<1.0E-9_DP,'restart reproduces uninterrupted Newton state')
    CALL require(MAXVAL(ABS(state%Old%Mobile-referenceState%Old%Mobile)/MAX(1.0_DP,ABS(referenceState%Old%Mobile)))<1.0E-9_DP, &
         'resumed component storage')
    CALL require(MAXVAL(ABS(state%Old%Energy-referenceState%Old%Energy)/MAX(1.0_DP,ABS(referenceState%Old%Energy)))<1.0E-9_DP, &
         'resumed energy storage')
    CALL require(ABS(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction- &
         referenceGrid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction)<1.0E-10_DP,'resumed mineral inventory')
    CALL MergeMultiphaseRestartBalance(history,report%Balance,merged,ierr)
    CALL require(ierr==MPRestartOK,'merge restart ledger')
    CALL require(MAXVAL(ABS(merged%Current-referenceReport%Balance%Current)/MAX(1.0_DP,ABS(merged%Current)))<1.0E-9_DP, &
         'merged current ledger')
    CALL require(MAXVAL(ABS(merged%External-referenceReport%Balance%External)/MAX(1.0_DP,ABS(merged%External)))<1.0E-9_DP, &
         'merged external ledger')
    CALL require(MAXVAL(ABS(merged%PhaseBoundary-referenceReport%Balance%PhaseBoundary)/ &
         MAX(1.0_DP,ABS(merged%PhaseBoundary)))<1.0E-9_DP,'merged phase-boundary ledger')
    CALL require(MAXVAL(ABS(merged%Reaction-referenceReport%Balance%Reaction)/MAX(1.0_DP,ABS(merged%Reaction)))<1.0E-9_DP, &
         'merged reaction ledger')
    CALL require(MAXVAL(ABS(merged%Reservoir-referenceReport%Balance%Reservoir)/MAX(1.0_DP,ABS(merged%Reservoir)))<1.0E-9_DP, &
         'merged reservoir ledger')
    CALL require(MAXVAL(ABS(merged%Scale-referenceReport%Balance%Scale)/MAX(1.0_DP,merged%Scale))<1.0E-9_DP,'merged scale')
    CALL require(MAXVAL(merged%RelativeDefect)<1.0E-8_DP,'merged conservation')
    WRITE(*,'(A,F6.1,A,ES12.4,A,ES12.4)') 'Restart at ',history%TimeSec,' s: state error=',err, &
         ', cumulative defect=',MAXVAL(merged%RelativeDefect)
  END SUBROUTINE

  SUBROUTINE unchanged()
    CALL require(ALL(state%X==savedState%X) .AND. ALL(state%Old%Mobile==savedState%Old%Mobile) .AND. &
         ALL(state%Old%Energy==savedState%Old%Energy),'failed read leaves accepted arrays unchanged')
    CALL require(clock%TimeSec==savedClock%TimeSec .AND. clock%NextDtSec==savedClock%NextDtSec,'failed read leaves clock unchanged')
    CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==savedGrid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction, &
         'failed read leaves mineral history unchanged')
    CALL require(ALL(g%Reservoir(1)%X==savedGrid%Reservoir(1)%X),'failed read leaves reservoir unchanged')
    CALL require(history%TimeSec==16.0_DP,'failed read leaves previous restart history')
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
END PROGRAM TestMultiphaseOutputRestart
