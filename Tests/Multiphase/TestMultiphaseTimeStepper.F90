#include <petsc/finclude/petscksp.h>
PROGRAM TestMultiphaseTimeStepper
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MultiphaseGridSolver
  USE SolveMultiphase
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseAqueousKinetics, ONLY: AqueousRatePower3,AqueousRateBiomass
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE MultiphaseThermalJacobian, ONLY: InitializeThermalNewtonControls
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,ncell=3,nd=ncell*neq
  REAL(DP), PARAMETER :: dtSec=12.0_DP
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c
  TYPE(MultiphaseGrid) :: g,savedGrid
  TYPE(MultiphaseAssemblyGraph) :: graph
  TYPE(MultiphaseAcceptedInventory) :: old
  TYPE(MultiphaseAssemblyResult) :: r,final
  TYPE(MultiphaseInitialState) :: state,savedState
  TYPE(MultiphaseClock) :: clock,savedClock
  TYPE(MultiphaseTimeOptions) :: policy
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseTimeStatistics) :: stats
  REAL(DP) :: xOld(nd),target(nd),rowScale(nd),colScale(nd),lower(nd),upper(nd),maxCorrection(nd)
  REAL(DP) :: mineralOld,previousMineral,dtSmall,inventoryChange(nc),expectedChange(nc)
  REAL(DP) :: previousX(nd),limit,expected
  REAL(DP) :: energyChange,expectedEnergy
  INTEGER :: i,j,k,o,off
  INTEGER(I4B) :: ierr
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
  ! Manufacture external sources so the known target is an exact
  ! backward-Euler state after 12 seconds with the original mineral history.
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
  policy%InitialDtSec=30.0_DP
  policy%MaximumDtSec=48.0_DP
  policy%MinimumDtSec=12.0_DP
  policy%FastIterations=8
  policy%SlowIterations=20
  policy%MaxTemperatureChangeK=0.1_DP
  policy%TTol=0.001_DP
  policy%TTolMasterComponent=1
  CALL InitializeMultiphaseClock(0.0_DP,policy,clock,ierr)
  CALL require(ierr==TimeStepOK,'initialize clock')
  savedClock=clock
  savedState=state
  savedGrid=g
  mineralOld=g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction

  ! A physically converged 12 s trial must be rejected by the state-change
  ! policy (target is 2 K warmer); at the floor no retry is possible.
  CALL advance(dtSec)
  CALL require(ierr==TimeStepMinimum,'reject at minimum timestep')
  CALL require(stats%LastGridStatus==GridSolveOK .AND. stats%TemperatureChangeK>1.9_DP,'converged trial rejected')
  CALL require(stats%Attempts==1 .AND. stats%RejectedAttempts==1,'one rejected attempt')
  CALL require(.NOT.final%Ready .AND. .NOT.final%Current%Ready,'failed result not ready')
  CALL checkRollback()

  ! Repeat with an actual nonlinear-solver failure (one Newton iteration).
  policy%MaxTemperatureChangeK=0.0_DP
  options%MaxIterations=1
  CALL advance(dtSec)
  CALL require(ierr==TimeStepMinimum .AND. stats%LastGridStatus/=GridSolveOK,'nonlinear failure at floor')
  CALL checkRollback()
  options%MaxIterations=50

  ! Permit retry. The first trial again exceeds the allowable temperature
  ! change; a shorter timestep must be accepted without committing it.
  policy%MinimumDtSec=0.1875_DP
  policy%MaxTemperatureChangeK=1.5_DP
  CALL advance(dtSec)
  CALL require(ierr==TimeStepOK,'reduced timestep succeeds')
  CALL require(stats%Attempts>=2 .AND. stats%RejectedAttempts>=1,'retry after rejected trial')
  CALL require(clock%TimeSec<dtSec .AND. .NOT.stats%ReachedEvent,'short step did not overrun event')
  CALL require(stats%TemperatureChangeK<=policy%MaxTemperatureChangeK,'accepted change within limit')
  CALL require(clock%AcceptedSteps==1 .AND. clock%RejectedAttempts==stats%RejectedAttempts,'retry counters')
  CALL checkConservation(savedState%Old)
  WRITE(*,'(A,I0,A,F10.4)') 'Attempts before acceptance: ',stats%Attempts,', accepted seconds: ',clock%LastDtSec

  ! Restore the original fixture, allow the full output-time step.
  g=savedGrid
  state=savedState
  clock=savedClock
  policy%MinimumDtSec=12.0_DP
  policy%MaxTemperatureChangeK=0.0_DP
  CALL advance(dtSec)
  CALL require(ierr==TimeStepOK .AND. stats%ReachedEvent,'first exact output time')
  CALL require(clock%TimeSec==dtSec .AND. clock%LastDtSec==dtSec,'clip proposed 30 s step to 12 s')
  CALL require(stats%Attempts==1 .AND. clock%AcceptedSteps==1,'one accepted step')
  CALL require(MAXVAL(ABS((state%X-target)/colScale))<1.0E-5_DP,'manufactured target recovered')
  CALL require(clock%NextDtSec==30.0_DP,'fast output clip preserves pre-event proposal')
  CALL require(ALLOCATED(clock%PreviousX),'first accepted step seeds temporal history')
  CALL require(ALL(clock%PreviousX==savedState%X) .AND. .NOT.stats%TemporalHistoryUsed,'first step bootstrap')
  CALL require(ALL(state%Old%Mobile==final%Current%Mobile) .AND. ALL(state%Old%Energy==final%Current%Energy), &
       'new inventory committed')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==final%Minerals(1)%VolumeFraction(1), &
       'mineral volume committed')
  CALL require(ABS(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction-mineralOld)>1.0E-10_DP,'mineral evolved')
  CALL checkConservation(savedState%Old)

  ! A second output only 3 s away: allowed below the usual 12 s minimum.
  ! Rebalance external sources at the accepted state for a second known
  ! solution, but do not restore the previous mineral inventory.
  old=state%Old
  previousMineral=g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction
  dtSmall=3.0_DP
  previousX=state%X
  CALL AssembleMultiphase(g,graph,old,state%X,dtSmall,.FALSE.,r,ierr)
  CALL require(ierr==AssemblyOK,'second step manufacture')
  DO i=1,ncell
    o=(i-1)*neq
    g%Cell(i)%ExternalComponent=g%Cell(i)%ExternalComponent+r%Residual(o+1:o+nc)
    g%Cell(i)%ExternalPower=g%Cell(i)%ExternalPower+r%Residual(o+neq)
  END DO
  CALL advance(dtSec+dtSmall)
  CALL require(ierr==TimeStepOK .AND. stats%ReachedEvent,'sub-minimum event step')
  CALL require(clock%TimeSec==15.0_DP .AND. clock%LastDtSec==dtSmall,'exact second output time')
  CALL require(clock%AcceptedSteps==2 .AND. clock%NextDtSec>=policy%MinimumDtSec,'step growth remains bounded')
  CALL require(stats%TemporalHistoryUsed .AND. stats%TemporalDtSec>0.0_DP,'second accepted step estimates curvature')
  expected=policy%MaximumDtSec
  DO i=1,ncell
    o=(i-1)*neq+policy%TTolMasterComponent
    expected=MIN(expected,TemporalStepLimit(EXP(savedState%X(o)),EXP(previousX(o)),EXP(state%X(o)), &
         dtSec,dtSmall,policy%TTol,policy%TTolConcentrationFloor,policy%MaximumDtSec))
  END DO
  CALL require(ABS(stats%TemporalDtSec-expected)<=1.0E-10_DP*MAX(expected,1.0_DP), &
       'master molality curvature, minimum over grid cells')
  CALL require(ALL(clock%PreviousX==previousX),'history advances only after acceptance')
  CALL require(clock%NextDtSec<=MAX(policy%MinimumDtSec,stats%TemporalDtSec),'curvature limits next step')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==final%Minerals(1)%VolumeFraction(1), &
       'second mineral inventory committed')
  CALL require(ABS(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction-previousMineral)>1.0E-10_DP, &
       'second reaction uses updated mineral history')
  CALL checkConservation(old)
  CALL advance(15.0_DP)
  CALL require(ierr==TimeStepAtEvent .AND. stats%Attempts==0 .AND. clock%AcceptedSteps==2,'already at event')
  CALL require(g%Cell(1)%Chemistry%Porosity==savedGrid%Cell(1)%Chemistry%Porosity, &
       'porosity unchanged')

  ! Exact curvature of C(t)=1+t**2 at t=0,1,3. Legacy formula uses
  ! the last two concentrations (2,10) and y''=2.
  limit=TemporalStepLimit(1.0_DP,2.0_DP,10.0_DP,1.0_DP,2.0_DP,0.001_DP,1.0E-12_DP,20.0_DP)
  expected=SQRT(2.0_DP*0.8_DP*0.001_DP*12.0_DP/2.0_DP)
  CALL require(ABS(limit-expected)<1.0E-13_DP,'nonuniform legacy ttol criterion')
  CALL require(TemporalStepLimit(1.0_DP,2.0_DP,4.0_DP,1.0_DP,2.0_DP,0.001_DP,1.0E-12_DP,20.0_DP)== &
       20.0_DP,'linear history does not constrain timestep')
  CALL require(TemporalStepLimit(0.0_DP,0.0_DP,0.0_DP,1.0_DP,2.0_DP,0.001_DP,1.0_DP,20.0_DP)== &
       20.0_DP,'absent gas does not constrain timestep')
  limit=TemporalStepLimit(1.0E-30_DP,2.0E-30_DP,1.0E-29_DP,1.0_DP,2.0_DP,0.001_DP,1.0E-12_DP,20.0_DP)
  CALL require(limit==20.0_DP,'trace component protected by concentration floor')
  CALL ResetTemporalHistory(clock)
  CALL require(.NOT.ALLOCATED(clock%PreviousX),'forcing event can reset predictor')
  CALL testProposal()
  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')
  WRITE(*,'(A)') 'PASS: adaptive retry, rollback, exact output times, conservative accepted inventories and mineral history.'

CONTAINS
  SUBROUTINE testProposal()
    TYPE(MultiphaseTimeOptions) :: p
    TYPE(MultiphaseTimeStatistics) :: st
    REAL(DP), PARAMETER :: h=1.0E-3_DP
    p%MinimumDtSec=1.0E-6_DP
    p%MaximumDtSec=20.0_DP
    p%GrowthFactor=1.25_DP
    p%ReductionFactor=0.5_DP
    st%LastSolve%Newton%Iterations=2
    st%RejectedAttempts=0
    st%TemporalHistoryUsed=.FALSE.
    CALL require(NextStepProposal(p,5.0_DP,5.0_DP,.FALSE.,st)==6.25_DP,'ordinary fast-step growth')
    CALL require(NextStepProposal(p,5.0_DP,h,.TRUE.,st)==5.0_DP,'tiny reporting clip restores nominal proposal')
    CALL require(ABS(NextStepProposal(p,5.0_DP,h,.FALSE.,st)-h*p%GrowthFactor)<1.0E-15_DP, &
         'forcing event retains conservative step growth')
    CALL require(NextStepProposal(p,5.0_DP,4.9_DP,.TRUE.,st)==4.9_DP*p%GrowthFactor, &
         'near-nominal event step can grow normally')
    st%TemporalHistoryUsed=.TRUE.
    st%TemporalDtSec=0.25_DP
    CALL require(NextStepProposal(p,5.0_DP,h,.TRUE.,st)==0.25_DP,'ttol overrides restored proposal')
    st%TemporalHistoryUsed=.FALSE.
    st%RejectedAttempts=1
    CALL require(NextStepProposal(p,5.0_DP,h,.TRUE.,st)==h,'retry never restores failed proposal')
    st%RejectedAttempts=0
    st%LastSolve%Newton%Iterations=p%SlowIterations
    CALL require(NextStepProposal(p,5.0_DP,h,.TRUE.,st)==h*p%ReductionFactor, &
         'slow Newton convergence prevents restoration')
    st%LastSolve%Newton%Iterations=p%FastIterations+1
    CALL require(NextStepProposal(p,5.0_DP,h,.TRUE.,st)==h,'moderate solve holds the accepted step')
    st%LastSolve%Newton%Iterations=2
    CALL require(NextStepProposal(p,20.0_DP,20.0_DP,.FALSE.,st)==20.0_DP,'maximum timestep cap')
    WRITE(*,'(A)') 'PASS: output-event timestep recovery, retry/forcing safeguards, temporal and maximum caps.'
  END SUBROUTINE testProposal

  SUBROUTINE advance(event)
    REAL(DP), INTENT(IN) :: event
    CALL AdvanceMultiphaseTimeStep(g,state,clock,event,policy,options,rowScale,colScale, &
         lower,upper,maxCorrection,final,stats,ierr)
    IF (ierr/=TimeStepOK .AND. ierr/=TimeStepAtEvent) THEN
      WRITE(*,*) 'Step status:',ierr,' grid status:',stats%LastGridStatus,' attempts:',stats%Attempts, &
           ' dt:',stats%TriedDtSec,' reason:',TRIM(stats%LastRejection), &
           ' kernel:',TRIM(stats%LastSolve%FailedKernel),' residual:',stats%LastSolve%Newton%FinalScaledResidual
    END IF
  END SUBROUTINE

  SUBROUTINE checkRollback()
    CALL require(ALL(state%X==savedState%X),'failed step preserves X')
    CALL require(ALL(state%Old%Mobile==savedState%Old%Mobile) .AND. &
         ALL(state%Old%Energy==savedState%Old%Energy),'failed step preserves inventory')
    CALL require(clock%TimeSec==savedClock%TimeSec .AND. clock%NextDtSec==savedClock%NextDtSec .AND. &
         clock%AcceptedSteps==savedClock%AcceptedSteps .AND. clock%RejectedAttempts==savedClock%RejectedAttempts, &
         'failed step preserves clock')
    CALL require(.NOT.ALLOCATED(clock%PreviousX),'failed startup does not seed history')
    CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==mineralOld,'failed step preserves mineral')
  END SUBROUTINE

  SUBROUTINE checkConservation(previous)
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: previous
    REAL(DP) :: deltaTime,componentScale(nc),energyScale
    INTEGER :: q,f
    deltaTime=clock%LastDtSec
    inventoryChange=0.0_DP
    expectedChange=0.0_DP
    energyChange=0.0_DP
    expectedEnergy=0.0_DP
    componentScale=0.0_DP
    energyScale=0.0_DP
    DO q=1,ncell
      inventoryChange=inventoryChange+g%Cell(q)%Volume*(state%Old%Mobile(:,q)-previous%Mobile(:,q))
      energyChange=energyChange+g%Cell(q)%Volume*(state%Old%Energy(q)-previous%Energy(q))
      expectedChange=expectedChange+deltaTime*(g%Cell(q)%Volume*final%Transfer(:,q)+ &
           g%Cell(q)%ExternalComponent+final%BoundaryComponent(:,q))
      expectedEnergy=expectedEnergy+deltaTime*(g%Cell(q)%Volume*final%ReactionHeat(q)+ &
           g%Cell(q)%ExternalPower+final%BoundaryPower(q))
      componentScale=componentScale+rowScale((q-1)*neq+1:(q-1)*neq+nc)*deltaTime
      energyScale=energyScale+rowScale(q*neq)*deltaTime
    END DO
    DO f=1,SIZE(g%Face)
      IF (g%Face(f)%Right/=0) CYCLE
      expectedChange=expectedChange-deltaTime*final%FaceComponent(:,f)
      expectedEnergy=expectedEnergy-deltaTime*final%FaceEnergy(f)
    END DO
    CALL require(MAXVAL(ABS(inventoryChange-expectedChange)/MAX(1.0E-10_DP,componentScale))<1.0E-8_DP, &
         'integrated total-component conservation')
    CALL require(ABS(energyChange-expectedEnergy)/MAX(1.0E-10_DP,energyScale)<1.0E-8_DP,'integrated energy conservation')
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
END PROGRAM TestMultiphaseTimeStepper
