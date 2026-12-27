#include <petsc/finclude/petscksp.h>
PROGRAM TestMultiphaseOutputRestart
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT8,INT64
  USE MultiphaseAssembly
  USE SolveMultiphase
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper
  USE MultiphaseDriver
  USE MultiphaseOutput
  USE MultiphaseRestart
  USE MultiphaseBoundaryConditions, ONLY: BuildGasBoundaryFeed,BoundaryOK, &
       BuildGasPressureBoundaryFeed,BuildLiquidPressureBoundaryFeed,PrescribedMultiphaseBoundary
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
  CALL verifyBubbleDiagnostics('mp_18-cells.tsv',g,state)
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
  CALL verifyBubbleDiagnostics('no_gas-cells.tsv',g,state)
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
  CALL verify_v1_restart()
  CALL verify_boundary_restart()
  CALL verify_temporal_restart()
  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')
  WRITE(*,'(A)') 'PASS: accepted-state output, probes, absent phase, exact restart, resumed budgets and corrupt-file rejection.'

CONTAINS
  SUBROUTINE verify_v1_restart()
    ! The checkpoint at 12 s precedes all prescribed phase-boundary
    ! records. Its payload is byte-for-byte version-1 compatible;
    ! change only the format integer and recompute the trailer hash.
    INTEGER(INT8), ALLOCATABLE :: bytes(:)
    INTEGER(INT64) :: n,hashPos,h,k
    INTEGER :: f,code,first
    TYPE(MultiphaseGrid) :: template
    TYPE(MultiphaseInitialState) :: loaded
    TYPE(MultiphaseClock) :: loadedClock
    TYPE(MultiphaseRestartHistory) :: loadedHistory
    OPEN(NEWUNIT=f,FILE='checkpoint12.bin',STATUS='OLD',ACCESS='STREAM',FORM='UNFORMATTED',IOSTAT=code)
    CALL require(code==0,'open legacy-format fixture source')
    INQUIRE(UNIT=f,SIZE=n,IOSTAT=code)
    CALL require(code==0 .AND. n>128_INT64,'legacy fixture size')
    ALLOCATE(bytes(n))
    READ(f,IOSTAT=code) bytes
    CALL require(code==0,'read legacy fixture source')
    CLOSE(f)
    first=LEN('CRUNCHFLOW_MULTIPHASE_RESTART')+1
    bytes(first:first+3)=TRANSFER(1_I4B,bytes(first:first+3))
    hashPos=n-LEN('CF_MP_COMPLETE')-8_INT64+1_INT64
    h=0_INT64
    DO k=1,hashPos-1
      h=MODULO(257_INT64*h+IAND(INT(bytes(k),INT64),255_INT64),2147483647_INT64)
    END DO
    bytes(hashPos:hashPos+7)=TRANSFER(h,bytes(hashPos:hashPos+7))
    OPEN(NEWUNIT=f,FILE='legacy_v1_no_boundary.bin',STATUS='NEW',ACCESS='STREAM',FORM='UNFORMATTED',IOSTAT=code)
    CALL require(code==0,'open version-1 checkpoint fixture')
    WRITE(f,IOSTAT=code) bytes
    CALL require(code==0,'write version-1 checkpoint fixture')
    CLOSE(f)
    template=baseGrid
    loaded=baseState
    loadedClock=baseClock
    CALL ReadMultiphaseRestart('legacy_v1_no_boundary.bin',modelID,template,loaded,loadedClock,loadedHistory,code)
    CALL require(code==MPRestartOK,'read compatible version-1 checkpoint')
    CALL require(ALL(loaded%X==state12%X) .AND. loadedClock%TimeSec==12.0_DP,'legacy state restored')
    IF (ALLOCATED(template%Cell(2)%Boundary)) DEALLOCATE(template%Cell(2)%Boundary)
    ALLOCATE(template%Cell(2)%Boundary(1))
    template%Cell(2)%Boundary(1)%GasPressure%PressurePa=101325.0_DP
    CALL ReadMultiphaseRestart('legacy_v1_no_boundary.bin',modelID,template,loaded,loadedClock,loadedHistory,code)
    CALL require(code==MPRestartMismatch,'version-1 checkpoint cannot erase new controls')
    CALL require(template%Cell(2)%Boundary(1)%GasPressure%PressurePa==101325.0_DP,'new pressure preserved on rejection')
    WRITE(*,'(A)') 'PASS: compatible version-1 checkpoint and rejection when new controls would be lost.'
  END SUBROUTINE verify_v1_restart

  SUBROUTINE verify_boundary_restart()
    ! Use the already validated accepted state at 18 s. Switching
    ! forcing at the checkpoint does not modify any stored inventory or
    ! accumulated mass/energy ledger. Exercise BOTH diffusion modes.
    TYPE(CellChemistryResult) :: owner,liquidExterior,gasExterior
    TYPE(MultiphaseAssemblyResult) :: before,after
    TYPE(MultiphaseGrid) :: template
    TYPE(MultiphaseInitialState) :: restartState,continuousState
    TYPE(MultiphaseClock) :: restartClock,continuousClock
    TYPE(MultiphaseTimeOptions) :: continuationPolicy
    TYPE(MultiphaseDriverOptions) :: continuationOptions
    TYPE(MultiphaseDriverReport) :: directReport,restartReport
    TYPE(MultiphaseRestartHistory) :: restarted
    REAL(DP) :: v(neq),wp,gp
    INTEGER(I4B) :: code
    INTEGER :: caseID
    CHARACTER(80) :: file,second
    DO caseID=1,2
      template=referenceGrid
      IF (ALLOCATED(template%Cell(2)%Boundary)) DEALLOCATE(template%Cell(2)%Boundary)
      ALLOCATE(template%Cell(2)%Boundary(2))
      CALL EvaluateCellChemistry(template%Cell(2)%Chemistry,referenceState%X(neq+1:2*neq),owner,code)
      CALL require(code==CellChemistryOK,'boundary restart owner')
      wp=owner%Flow%Liquid%PressureAbsPa
      gp=owner%Flow%Gas%PressureAbsPa
      v=target(neq+1:2*neq)
      v(3)=v(3)-0.3_DP
      v(neq)=v(neq)+5.0_DP
      CALL equilibrate(template%Cell(2)%Chemistry,v)
      CALL EvaluateCellChemistry(template%Cell(2)%Chemistry,v,liquidExterior,code)
      CALL require(code==CellChemistryOK,'boundary restart liquid condition')
      v(4)=v(4)+0.4_DP
      v(neq)=v(neq)+8.0_DP
      CALL equilibrate(template%Cell(2)%Chemistry,v)
      CALL EvaluateCellChemistry(template%Cell(2)%Chemistry,v,gasExterior,code)
      CALL require(code==CellChemistryOK,'boundary restart gas condition')

      ASSOCIATE(b=>template%Cell(2)%Boundary(1))
        b%PressureGeometry=DarcyFaceGeometry(0.17_DP,0.26_DP,0.0_DP,9.81_DP)
        b%PressureNormalK=1.3E-15_DP
        b%LiquidPressure%PressurePa=0.95_DP*wp
        b%LiquidPressure%OutflowOnly=.TRUE.
        b%GasPressure%PressurePa=1.05_DP*gp
        CALL BuildGasPressureBoundaryFeed(template%Cell(2)%Chemistry,b%GasPressure%PressurePa, &
             gasExterior%Energy%TemperatureK,gasExterior%Flow%GasMoleFraction,b%GasFeed,b%GasPressure%Donor,code)
        CALL require(code==BoundaryOK,'build pressure-controlled gas inlet')
        b%DiffusionGeometry=DarcyFaceGeometry(0.17_DP,0.26_DP,0.0_DP,0.0_DP)
        b%LiquidDiffusionState=liquidExterior
        b%GasDiffusionState=gasExterior
      END ASSOCIATE
      ASSOCIATE(b=>template%Cell(2)%Boundary(2))
        b%PressureGeometry=DarcyFaceGeometry(0.11_DP,0.43_DP,0.0_DP,0.0_DP)
        b%PressureNormalK=2.1E-15_DP
        b%LiquidPressure%PressurePa=1.05_DP*wp
        CALL BuildLiquidPressureBoundaryFeed(template%Cell(2)%Chemistry,liquidExterior,b%LiquidPressure%PressurePa, &
             b%LiquidFeed,b%LiquidPressure%Donor,code)
        CALL require(code==BoundaryOK,'build pressure-controlled liquid inlet')
        b%GasPressure%PressurePa=0.95_DP*gp
        b%GasPressure%OutflowOnly=.TRUE.
        ! A one-phase diffusion condition and an absent other condition.
        b%DiffusionGeometry=DarcyFaceGeometry(0.11_DP,0.43_DP,0.0_DP,0.0_DP)
        b%GasDiffusionState=gasExterior
      END ASSOCIATE

      IF (caseID==2) THEN
        ! Same reference values used by the established multicomponent
        ! unit tests. Species enthalpy replaces scalar aqueous enthalpy.
        DEALLOCATE(template%LiquidDiffusionHRef,template%LiquidDiffusionCp)
        template%Diffusion%UseAqueous=.TRUE.
        template%Diffusion%UseGas=.TRUE.
        template%Diffusion%IncludeActivityGradient=.TRUE.
        template%Diffusion%AqueousD=[9.3E-9_DP,0.0_DP,1.9E-9_DP,2.0E-9_DP,1.18E-9_DP,0.92E-9_DP]
        template%Diffusion%AqueousHRef=[-4000.0_DP,0.0_DP,7000.0_DP,-1000.0_DP,15000.0_DP,25000.0_DP]
        template%Diffusion%AqueousCp=[10.0_DP,75.0_DP,40.0_DP,29.0_DP,60.0_DP,60.0_DP]
        template%Diffusion%AqueousActivationOverR=2200.0_DP
        template%Diffusion%AqueousFormationFactor=1.3_DP
        template%Diffusion%GasBinaryD=RESHAPE([0.0_DP,1.5E-5_DP,2.3E-5_DP, &
             1.5E-5_DP,0.0_DP,1.8E-5_DP,2.3E-5_DP,1.8E-5_DP,0.0_DP],[ng,ng])
      END IF
      CALL AssembleMultiphase(template,referenceState%Graph,referenceState%Old,referenceState%X, &
           1.0_DP,.TRUE.,before,code)
      CALL require(code==AssemblyOK,'assemble pressure and diffusion before checkpoint')
      CALL require(MAXVAL(ABS(before%BoundaryComponent))>0.0_DP,'nonzero boundary rates')
      WRITE(file,'(A,I0,A)') 'boundary_checkpoint_',caseID,'.bin'
      WRITE(second,'(A,I0,A)') 'boundary_checkpoint_again_',caseID,'.bin'
      CALL WriteMultiphaseRestart(TRIM(file),modelID,template,referenceState,referenceClock,referenceReport%Balance,code)
      CALL require(code==MPRestartOK,'write pressure and diffusion checkpoint')

      ! Rebuild immutable model, then deliberately remove all current
      ! dynamic exterior forcing. The reader must restore the exact
      ! checkpoint, not borrow boundary data from the rebuilt grid.
      g=template
      DEALLOCATE(g%Cell(2)%Boundary)
      restartState=baseState
      restartClock=baseClock
      CALL ReadMultiphaseRestart(TRIM(file),modelID,g,restartState,restartClock,restarted,code)
      CALL require(code==MPRestartOK,'read pressure and diffusion checkpoint')
      CALL require(ALL(restartState%X==referenceState%X),'restored accepted Newton vector')
      CALL require(ALLOCATED(g%Cell(2)%Boundary),'restored boundary array')
      CALL require(SIZE(g%Cell(2)%Boundary)==2,'restored boundary count')
      CALL require(ALLOCATED(g%Cell(2)%Boundary(1)%LiquidDiffusionState),'liquid diffusion restored')
      CALL require(ALLOCATED(g%Cell(2)%Boundary(1)%GasDiffusionState),'gas diffusion restored')
      CALL require(.NOT.ALLOCATED(g%Cell(2)%Boundary(2)%LiquidDiffusionState),'absent diffusion condition preserved')
      CALL require(g%Cell(2)%Boundary(1)%LiquidPressure%OutflowOnly .AND. &
           g%Cell(2)%Boundary(2)%GasPressure%OutflowOnly,'one-way pressure flags restored')
      CALL require(ALL(g%Cell(2)%Boundary(1)%GasDiffusionState%Flow%GasMoleFraction== &
           gasExterior%Flow%GasMoleFraction),'exact frozen gas composition')
      CALL require(ALL(g%Cell(2)%Boundary(1)%LiquidDiffusionState%SpeciesMolality== &
           liquidExterior%SpeciesMolality),'exact frozen aqueous species')
      CALL AssembleMultiphase(g,restartState%Graph,restartState%Old,restartState%X,1.0_DP,.TRUE.,after,code)
      CALL require(code==AssemblyOK,'assemble after pressure and diffusion restart')
      CALL require(ALL(before%BoundaryComponent==after%BoundaryComponent),'exact boundary component rates')
      CALL require(ALL(before%BoundaryPower==after%BoundaryPower),'exact boundary energy rates')
      CALL require(ALL(before%Residual==after%Residual),'exact assembled residual')
      CALL require(ALL(before%Block==after%Block),'exact analytical sparse Jacobian')
      ! A second write from a restored compact donor proves that the
      ! restart reader did not leave unusable intermediate state.
      CALL WriteMultiphaseRestart(TRIM(second),modelID,g,restartState,restartClock,restarted%Balance,code)
      CALL require(code==MPRestartOK,'checkpoint a restored boundary')

      ! Advance the same immutable model with the same active forcing
      ! on both sides of the checkpoint. A short interval isolates the
      ! restart from unrelated long-time nonlinear difficulties.
      continuousState=referenceState
      continuousClock=referenceClock
      continuationPolicy=policy
      continuationPolicy%MinimumDtSec=1.0E-5_DP
      continuationPolicy%InitialDtSec=1.0_DP
      continuationPolicy%MaximumDtSec=2.0_DP
      continuationOptions=driverOptions
      continuationOptions%OutputInitial=.FALSE.
      CALL RunMultiphaseSimulation(template,continuousState,continuousClock,19.0_DP,[19.0_DP],noEvents, &
           continuationPolicy,options,rowScale,colScale,lower,upper,maxCorrection,continuationOptions,directReport,code)
      IF (code/=DriverOK) WRITE(*,*) 'Direct boundary continuation: ',TRIM(directReport%Message)
      CALL require(code==DriverOK .AND. directReport%Completed,'uninterrupted boundary continuation')
      CALL RunMultiphaseSimulation(g,restartState,restartClock,19.0_DP,[19.0_DP],noEvents, &
           continuationPolicy,options,rowScale,colScale,lower,upper,maxCorrection,continuationOptions,restartReport,code)
      IF (code/=DriverOK) WRITE(*,*) 'Restarted boundary continuation: ',TRIM(restartReport%Message)
      CALL require(code==DriverOK .AND. restartReport%Completed,'restarted boundary continuation')
      CALL require(MAXVAL(ABS((continuousState%X-restartState%X)/colScale))<1.0E-10_DP,'continued Newton state')
      CALL require(continuousClock%TimeSec==restartClock%TimeSec .AND. &
           continuousClock%AcceptedSteps==restartClock%AcceptedSteps .AND. &
           continuousClock%RejectedAttempts==restartClock%RejectedAttempts,'continued clock')
      CALL require(MAXVAL(ABS(directReport%Balance%PhaseBoundary-restartReport%Balance%PhaseBoundary)/ &
           MAX(1.0_DP,ABS(directReport%Balance%PhaseBoundary)))<1.0E-10_DP,'continued boundary ledger')
      CALL require(MAXVAL(restartReport%Balance%RelativeDefect)<1.0E-8_DP,'continued conservation')
      WRITE(*,'(A,I0,A)') 'PASS: boundary restart mode ',caseID, &
           ' (pressure donors, fixed diffusion, exact residual/Jacobian and continued integration).'
    END DO
  END SUBROUTINE verify_boundary_restart

  SUBROUTINE verifyBubbleDiagnostics(path,grid,accepted)
    CHARACTER(*), INTENT(IN) :: path
    TYPE(MultiphaseGrid), INTENT(IN) :: grid
    TYPE(MultiphaseInitialState), INTENT(IN) :: accepted
    TYPE(CellChemistryResult) :: cs
    INTEGER :: f,code,k,off,cellID,hasGas
    CHARACTER(2048) :: record
    ! 17 existing fields, pH, 3 coordinates, then the 3 new fields.
    REAL(DP) :: time,fields(24),pb,ratio
    OPEN(NEWUNIT=f,FILE=path,STATUS='OLD',ACTION='READ',IOSTAT=code)
    CALL require(code==0,'open bubble-pressure diagnostics')
    READ(f,'(A)',IOSTAT=code) record
    CALL require(code==0 .AND. INDEX(record,'bubble_pressure_Pa'//ACHAR(9)// &
         'bubble_to_gas_pressure_ratio'//ACHAR(9)//'log_pressure_gap')>0,'bubble-pressure header')
    DO k=1,SIZE(grid%Cell)
      READ(f,'(A)',IOSTAT=code) record
      CALL require(code==0,'bubble-pressure row')
      READ(record,*,IOSTAT=code) time,cellID,hasGas,fields
      CALL require(code==0 .AND. cellID==k,'bubble-pressure fields')
      off=(k-1)*neq
      CALL EvaluateCellChemistry(grid%Cell(k)%Chemistry,accepted%X(off+1:off+neq),cs,code)
      CALL require(code==CellChemistryOK,'evaluate accepted chemistry for bubble pressure')
      pb=1.0E5_DP*EXP(cs%Phase%LnBubblePressureRatio)
      ratio=EXP(-cs%Phase%LogPressureGap)
      CALL require(ABS(fields(22)-pb)<1.0E-12_DP*MAX(1.0_DP,pb),'equilibrium bubble pressure')
      CALL require(ABS(fields(23)-ratio)<1.0E-12_DP*MAX(1.0_DP,ratio),'bubble/mechanical pressure ratio')
      CALL require(ABS(fields(24)-cs%Phase%LogPressureGap)<1.0E-12_DP* &
           MAX(1.0_DP,ABS(cs%Phase%LogPressureGap)),'log pressure gap')
      IF (hasGas==0) THEN
        CALL require(fields(23)<=1.0_DP+1.0E-9_DP,'absent gas not supersaturated')
      ELSE
        CALL require(ABS(fields(23)-1.0_DP)<1.0E-8_DP,'present gas at bubble pressure')
      END IF
    END DO
    CLOSE(f)
  END SUBROUTINE verifyBubbleDiagnostics

  SUBROUTINE verify_temporal_restart()
    TYPE(MultiphaseGrid) :: liveGrid,loadedGrid
    TYPE(MultiphaseInitialState) :: liveState,loadedState
    TYPE(MultiphaseClock) :: liveClock,loadedClock
    TYPE(MultiphaseTimeOptions) :: tp
    TYPE(MultiphaseDriverOptions) :: dop
    TYPE(MultiphaseDriverReport) :: firstReport,liveReport,loadedReport
    TYPE(MultiphaseRestartHistory) :: saved
    INTEGER(I4B) :: code
    tp=policy
    tp%MinimumDtSec=1.0E-5_DP
    tp%InitialDtSec=0.25_DP
    tp%MaximumDtSec=0.5_DP
    tp%GrowthFactor=1.25_DP
    tp%TTol=0.01_DP
    tp%TTolMasterComponent=1
    tp%TTolPressure=0.01_DP
    tp%TTolSaturation=0.001_DP
    tp%TTolTemperature=0.001_DP
    dop=driverOptions
    dop%OutputInitial=.FALSE.
    liveGrid=referenceGrid
    liveState=referenceState
    liveClock=referenceClock
    liveClock%NextDtSec=tp%InitialDtSec
    CALL RunMultiphaseSimulation(liveGrid,liveState,liveClock,18.5_DP,[18.5_DP],noEvents, &
         tp,options,rowScale,colScale,lower,upper,maxCorrection,dop,firstReport,code)
    CALL require(code==DriverOK .AND. firstReport%Completed,'temporal checkpoint preparation')
    CALL require(ALLOCATED(liveClock%PreviousX),'adaptive temporal history ready')
    CALL require(firstReport%LastStep%TemporalHistoryUsed,'temporal controller used before checkpoint')
    CALL WriteMultiphaseRestart('temporal_v3.bin',modelID,liveGrid,liveState,liveClock,firstReport%Balance,code)
    CALL require(code==MPRestartOK,'write version-3 temporal checkpoint')
    loadedGrid=liveGrid
    loadedState=referenceState
    loadedClock=baseClock
    CALL ReadMultiphaseRestart('temporal_v3.bin',modelID,loadedGrid,loadedState,loadedClock,saved,code)
    CALL require(code==MPRestartOK,'read version-3 temporal checkpoint')
    CALL require(ALLOCATED(loadedClock%PreviousX),'history survives restart')
    CALL require(ALL(loadedClock%PreviousX==liveClock%PreviousX) .AND. &
         loadedClock%LastDtSec==liveClock%LastDtSec .AND. loadedClock%NextDtSec==liveClock%NextDtSec, &
         'exact stored temporal history')
    CALL RunMultiphaseSimulation(liveGrid,liveState,liveClock,19.0_DP,[19.0_DP],noEvents, &
         tp,options,rowScale,colScale,lower,upper,maxCorrection,dop,liveReport,code)
    CALL require(code==DriverOK .AND. liveReport%Completed,'direct temporal continuation')
    CALL RunMultiphaseSimulation(loadedGrid,loadedState,loadedClock,19.0_DP,[19.0_DP],noEvents, &
         tp,options,rowScale,colScale,lower,upper,maxCorrection,dop,loadedReport,code)
    CALL require(code==DriverOK .AND. loadedReport%Completed,'restarted temporal continuation')
    CALL require(MAXVAL(ABS((loadedState%X-liveState%X)/colScale))<1.0E-10_DP,'continued temporal restart state')
    CALL require(ALLOCATED(loadedClock%PreviousX) .AND. ALLOCATED(liveClock%PreviousX),'continued temporal history')
    CALL require(MAXVAL(ABS((loadedClock%PreviousX-liveClock%PreviousX)/colScale))<1.0E-10_DP .AND. &
         loadedClock%AcceptedSteps==liveClock%AcceptedSteps .AND. &
         loadedClock%RejectedAttempts==liveClock%RejectedAttempts .AND. &
         ABS(loadedClock%NextDtSec-liveClock%NextDtSec)<1.0E-10_DP,'continued temporal clock')
    WRITE(*,'(A)') 'PASS: version-3 temporal checkpoint preserves adaptive history and continuation.'
  END SUBROUTINE verify_temporal_restart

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
