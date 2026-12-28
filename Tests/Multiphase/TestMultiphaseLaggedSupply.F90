#include <petsc/finclude/petscksp.h>
PROGRAM TestMultiphaseLaggedSupply
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MultiphaseGridSolver
  USE SolveMultiphase
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseReactionKinetics, ONLY: MineralRateLaw,MineralRateResult,EvaluateMineralRate,ReactionKineticsOK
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
  REAL(DP) :: energyChange,expectedEnergy,originalCap,nextCap
  INTEGER(I4B) :: cellError
  INTEGER :: i,j,k,o,off
  INTEGER(I4B) :: ierr
  PetscErrorCode :: petscstatus

  CALL checkSupplyLaw()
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
  state%X=xOld
  state%Old=old
  state%Graph=graph
  state%Ready=.TRUE.
  ! H+, solvent and O2 excluded; only dissolved carbon supplies this mineral.
  g%LaggedSupplyMask=[.FALSE.,.FALSE.,.TRUE.,.FALSE.]
  g%LaggedSupplyDiffusivity=1.0E-12_DP
  g%LaggedSupplyLength=1.0E-5_DP
  CALL RefreshLaggedMineralSupply(g,state,ierr,cellError)
  CALL require(ierr==TimeStepOK .AND. cellError==0,'initial accepted-state supply')
  originalCap=g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit
  CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,xOld(:neq),c,ierr)
  CALL require(ierr==CellChemistryOK,'accepted chemistry')
  CALL require(ABS(originalCap-1.0E-4_DP*c%ComponentMolality(3))<1.0E-12_DP*originalCap, &
       'cap is the accepted aqueous component molality times D/L and 1000')
  CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyAvailable,'active mineral supply')
  ! Test a bad later cell: no partially replaced caps when refresh fails.
  g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit=2.0_DP*originalCap
  DEALLOCATE(g%Cell(3)%Minerals%Stoich)
  CALL RefreshLaggedMineralSupply(g,state,ierr,cellError)
  CALL require(ierr/=TimeStepOK .AND. cellError==3,'invalid later cell is identified')
  CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==2.0_DP*originalCap,'atomic refresh')
  ALLOCATE(g%Cell(3)%Minerals%Stoich(0,nc))
  CALL RefreshLaggedMineralSupply(g,state,ierr,cellError)
  CALL require(ierr==TimeStepOK,'restore accepted-state cap')
  ! Manufacture external sources so the known target is an exact
  ! backward-Euler state after 12 seconds with the original mineral history.
  CALL InitializeThermalNewtonControls(graph%Layout,[0.9_DP,0.9_DP,0.9_DP],1.0E6_DP,1000.0_DP, &
       15.0_DP,273.0_DP,1000.0_DP,30.0_DP,colScale,lower,upper,maxCorrection,ierr)
  CALL require(ierr==MultiphaseNewtonOK,'Newton controls')
  CALL AssembleMultiphase(g,graph,old,target,dtSec,.TRUE.,r,ierr)
  CALL require(ierr==AssemblyOK,'manufactured target assembly')
  CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==originalCap,'trial chemistry does not refresh cap')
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
  policy%InitialDtSec=24.0_DP
  policy%MaximumDtSec=48.0_DP
  policy%MinimumDtSec=12.0_DP
  policy%FastIterations=8
  policy%SlowIterations=20
  policy%MaxTemperatureChangeK=0.1_DP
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
  CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==originalCap,'retry uses the same accepted cap')
  WRITE(*,'(A,I0,A,F10.4)') 'Attempts before acceptance: ',stats%Attempts,', accepted seconds: ',clock%LastDtSec

  ! Restore the original fixture, allow the full output-time step.
  g=savedGrid
  state=savedState
  clock=savedClock
  policy%MinimumDtSec=12.0_DP
  policy%MaxTemperatureChangeK=0.0_DP
  CALL advance(dtSec)
  CALL require(ierr==TimeStepOK .AND. stats%ReachedEvent,'first exact output time')
  CALL require(clock%TimeSec==dtSec .AND. clock%LastDtSec==dtSec,'clip proposed 24 s step to 12 s')
  CALL require(stats%Attempts==1 .AND. clock%AcceptedSteps==1,'one accepted step')
  CALL require(MAXVAL(ABS((state%X-target)/colScale))<1.0E-5_DP,'manufactured target recovered')
  CALL require(clock%NextDtSec==24.0_DP,'fast Newton increases proposed dt by two')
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
  CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==originalCap,'previous step used old cap')
  CALL RefreshLaggedMineralSupply(g,state,ierr,cellError)
  CALL require(ierr==TimeStepOK,'next accepted-state supply refresh')
  nextCap=g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit
  CALL require(ABS(nextCap-originalCap)>1.0E-6_DP*originalCap,'next accepted concentration changes supply')
  previousMineral=g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction
  dtSmall=3.0_DP
  CALL AssembleMultiphase(g,graph,old,state%X,dtSmall,.FALSE.,r,ierr)
  CALL require(ierr==AssemblyOK,'second step manufacture')
  DO i=1,ncell
    o=(i-1)*neq
    g%Cell(i)%ExternalComponent=g%Cell(i)%ExternalComponent+r%Residual(o+1:o+nc)
    g%Cell(i)%ExternalPower=g%Cell(i)%ExternalPower+r%Residual(o+neq)
  END DO
  ! Deliberately stale value: the time stepper must restore it from state%X.
  g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit=10.0_DP*nextCap
  CALL advance(dtSec+dtSmall)
  CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==nextCap,'advance refreshes from accepted state')
  CALL require(ierr==TimeStepOK .AND. stats%ReachedEvent,'sub-minimum event step')
  CALL require(clock%TimeSec==15.0_DP .AND. clock%LastDtSec==dtSmall,'exact second output time')
  CALL require(clock%AcceptedSteps==2 .AND. clock%NextDtSec>=policy%MinimumDtSec,'step growth remains bounded')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==final%Minerals(1)%VolumeFraction(1), &
       'second mineral inventory committed')
  CALL require(ABS(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction-previousMineral)>1.0E-10_DP, &
       'second reaction uses updated mineral history')
  CALL checkConservation(old)
  CALL advance(15.0_DP)
  CALL require(ierr==TimeStepAtEvent .AND. stats%Attempts==0 .AND. clock%AcceptedSteps==2,'already at event')
  CALL require(g%Cell(1)%Chemistry%Porosity==savedGrid%Cell(1)%Chemistry%Porosity, &
       'porosity unchanged')

  ! Repeat the manufactured conservative integration with the cap evaluated
  ! at the current iterate instead of the accepted state.
  g=savedGrid
  state=savedState
  clock=savedClock
  CALL ConfigureImplicitMineralSupply(g,state,ierr,cellError)
  CALL require(ierr==TimeStepOK .AND. cellError==0,'implicit supply mapping')
  CALL require(.NOT.ALLOCATED(g%LaggedSupplyMask),'implicit mode disables lagged refresh')
  CALL require(ALLOCATED(g%Cell(1)%Minerals%ImplicitSupplyMask),'implicit cell mask')
  CALL require(.NOT.g%Cell(1)%Minerals%ImplicitSupplyBidirectional,'default precipitation-only mode')
  CALL RefreshLaggedMineralSupply(g,state,ierr,cellError)
  CALL require(ierr==TimeStepOK .AND. g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==0.0_DP, &
       'lagged refresh leaves implicit configuration unchanged')
  CALL AssembleMultiphase(g,graph,state%Old,target,dtSec,.TRUE.,r,ierr)
  CALL require(ierr==AssemblyOK,'implicit target assembly')
  DO i=1,ncell
    o=(i-1)*neq
    g%Cell(i)%ExternalComponent=g%Cell(i)%ExternalComponent+r%Residual(o+1:o+nc)
    g%Cell(i)%ExternalPower=g%Cell(i)%ExternalPower+r%Residual(o+neq)
  END DO
  policy%MinimumDtSec=12.0_DP
  policy%MaxTemperatureChangeK=0.1_DP
  CALL advance(dtSec)
  CALL require(ierr==TimeStepMinimum,'implicit trial rejected at floor')
  CALL require(ALL(state%X==savedState%X),'implicit rejection preserves X')
  CALL require(ALL(state%Old%Mobile==savedState%Old%Mobile) .AND. &
       ALL(state%Old%Energy==savedState%Old%Energy),'implicit rejection preserves inventories')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==mineralOld,'implicit rejection preserves mineral')
  CALL require(clock%TimeSec==savedClock%TimeSec,'implicit rejection preserves time')
  policy%MaxTemperatureChangeK=0.0_DP
  CALL advance(dtSec)
  CALL require(ierr==TimeStepOK .AND. stats%ReachedEvent,'implicit exact output time')
  CALL require(MAXVAL(ABS((state%X-target)/colScale))<1.0E-5_DP,'implicit target recovered')
  CALL checkConservation(savedState%Old)
  PRINT *, 'PASS: implicit mineral diffusion supply, conservative grid integration and rollback.'
  g=savedGrid
  state=savedState
  CALL ConfigureImplicitMineralSupply(g,state,ierr,cellError,Bidirectional=.TRUE.)
  CALL require(ierr==TimeStepOK .AND. cellError==0,'bidirectional supply mapping')
  CALL require(.NOT.ALLOCATED(g%LaggedSupplyMask),'bidirectional mode disables lagged refresh')
  DO i=1,ncell
    CALL require(g%Cell(i)%Minerals%ImplicitSupplyBidirectional,'bidirectional mode reaches every cell')
  END DO
  PRINT *, 'PASS: opt-in bidirectional supply configuration.'

  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')
  WRITE(*,'(A)') 'PASS: legacy lagged diffusion supply, conservative solves, frozen retries and accepted-state refresh.'

CONTAINS
  SUBROUTINE checkSupplyLaw()
    REAL(DP), PARAMETER :: secyr=31536000.0_DP,diff=1.0E-10_DP,length=1.0E-5_DP
    REAL(DP) :: total(6),nu(6),cap,legacyCap,expected,ep,em,h
    LOGICAL :: mask(6)
    INTEGER(I4B) :: ilim,refIndex,code
    TYPE(MineralRateLaw) :: law
    TYPE(MineralRateResult) :: r,p,m
    ! H2O, H+, O2(aq), Ca, sulfate, an aqueous component released by precipitation.
    total=[55.5_DP,1.0E-20_DP,1.0E-70_DP,0.01_DP,0.002_DP,0.0_DP]
    nu=[1.0_DP,1.0_DP,1.0_DP,1.0_DP,2.0_DP,-1.0_DP]
    mask=[.FALSE.,.FALSE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.]
    CALL EvaluateLaggedSupplyLimit(total,nu,diff,length,mask,cap,ilim,code)
    CALL DiffusionRateMax(6,total,nu,diff*secyr,length,mask,legacyCap,refIndex)
    CALL require(code==TimeStepOK .AND. ilim==5 .AND. ilim==refIndex,'same limiting component as legacy')
    CALL require(ABS(cap-legacyCap/secyr)<1.0E-13_DP*cap,'SI supply matches legacy per-year supply')
    CALL require(ABS(cap-1.0E-5_DP)<1.0E-17_DP,'expected sulfate supply')
    law%UseDiffusionLimit=.TRUE.
    law%Rate25=1.0E-3_DP
    CALL EvaluateMineralRate(law,298.15_DP,2.0_DP,1.0_DP,1.0_DP,.TRUE.,cap,r,code)
    CALL require(code==ReactionKineticsOK .AND. r%SupplyLimited,'mixed precipitation rate')
    expected=r%SurfaceRate/(1.0_DP+r%SurfaceRate/cap)
    CALL require(ABS(r%BulkRate-expected)<1.0E-13_DP*expected,'legacy harmonic rate')
    h=1.0E-5_DP
    CALL EvaluateMineralRate(law,298.15_DP,2.0_DP+h,1.0_DP,1.0_DP,.TRUE.,cap,p,code)
    CALL require(code==ReactionKineticsOK,'positive FD trial')
    CALL EvaluateMineralRate(law,298.15_DP,2.0_DP-h,1.0_DP,1.0_DP,.TRUE.,cap,m,code)
    CALL require(code==ReactionKineticsOK,'negative FD trial')
    ep=(p%BulkRate-m%BulkRate)/(2.0_DP*h)
    CALL require(ABS(ep-r%dRatedLnOmega)<1.0E-6_DP*ABS(r%dRatedLnOmega),'fixed-cap analytical derivative')
    CALL EvaluateMineralRate(law,298.15_DP,-2.0_DP,1.0_DP,1.0_DP,.TRUE.,cap,r,code)
    CALL require(code==ReactionKineticsOK .AND. .NOT.r%SupplyLimited,'dissolution unaffected')
    CALL require(r%BulkRate==r%SurfaceRate,'dissolution remains surface controlled')
    total(5)=-1.0E-4_DP
    CALL EvaluateLaggedSupplyLimit(total,nu,diff,length,mask,cap,ilim,code)
    CALL require(code==TimeStepOK .AND. cap==0.0_DP .AND. ilim==5,'negative total clamps to zero')
    CALL EvaluateMineralRate(law,298.15_DP,2.0_DP,1.0_DP,1.0_DP,.TRUE.,cap,r,code)
    CALL require(code==ReactionKineticsOK .AND. r%BulkRate==0.0_DP,'zero supply prohibits precipitation')
    mask(4:5)=.FALSE.
    CALL EvaluateLaggedSupplyLimit(total,nu,diff,length,mask,cap,ilim,code)
    CALL require(code==TimeStepOK .AND. ilim==0,'no eligible components means no limiter')
    CALL EvaluateMineralRate(law,298.15_DP,2.0_DP,1.0_DP,1.0_DP,.FALSE.,cap,r,code)
    CALL require(code==ReactionKineticsOK .AND. r%BulkRate==r%SurfaceRate,'no eligible supply leaves TST unchanged')
    CALL EvaluateLaggedSupplyLimit(total,nu,diff,0.0_DP,mask,cap,ilim,code)
    CALL require(code/=TimeStepOK,'invalid film length rejected')
    WRITE(*,'(A)') 'PASS: legacy limiting component/rate in SI, precipitation-only mixing and fixed-supply derivative.'
  END SUBROUTINE checkSupplyLaw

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
    CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==mineralOld,'failed step preserves mineral')
    CALL require(g%Cell(1)%Minerals%Mechanism(1)%SupplyLimit==originalCap,'failed step preserves accepted supply')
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
END PROGRAM TestMultiphaseLaggedSupply
