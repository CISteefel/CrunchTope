#include <petsc/finclude/petscksp.h>
PROGRAM TestReactionDrivenGasAppearance
  ! Manufactured, closed, one-cell reaction/phase transition benchmark.
  ! A lumped finite solid reaction extent consumes 1 mol H2O and produces
  ! 1 mol H2 per mol of reaction. This is an analogue of the net redox
  ! transfer 3 FeO + H2O -> Fe3O4 + H2, NOT a calibrated mineral database,
  ! a separate FeO/magnetite mineral model, or a real H2 solubility fit.
  ! The two-component fluid basis is intentionally simple so the
  ! primary-water equation, reaction extent and phase transition can
  ! all be checked independently, with no manufactured external sources.
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseThermochemistry, ONLY: ActivityUnity
  USE MultiphaseReactionKinetics, ONLY: RateTST
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseThermalJacobian, ONLY: InitializeThermalNewtonControls
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions,MultiphaseNewtonOK
  USE MultiphaseTimeStepper
  USE MultiphaseDriver
  IMPLICIT NONE

  INTEGER, PARAMETER :: nc=2,iw=1,ih=2,neq=nc+4,nstep=20
  REAL(DP), PARAMETER :: dt=0.1_DP,endSec=REAL(nstep,DP)*dt
  REAL(DP), PARAMETER :: volume=1.0_DP,porosity=0.30_DP,p0=1.0E5_DP,t0=298.15_DP
  REAL(DP), PARAMETER :: h2Initial=8.0E-4_DP,vf0=0.03_DP,vm=3.0E-5_DP
  REAL(DP), PARAMETER :: stoich(nc)=[-1.0_DP,1.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c
  TYPE(MultiphaseGrid) :: g,baseGrid
  TYPE(MultiphaseInitialState) :: state,baseState
  TYPE(MultiphaseAssemblyResult) :: assembled
  TYPE(MultiphaseClock) :: clock
  TYPE(MultiphaseTimeOptions) :: policy
  TYPE(MultiphaseNewtonOptions) :: newton
  TYPE(MultiphaseDriverOptions) :: options
  TYPE(MultiphaseDriverReport) :: report
  TYPE(MultiphaseForcingEvent) :: events(0)
  REAL(DP) :: times(nstep+1),x0(neq),rowScale(neq),colScale(neq)
  REAL(DP) :: lower(neq),upper(neq),maxCorrection(neq)
  REAL(DP) :: initialMobile(nc),finalMobile(nc),extent,gasMoles,minPressure,firstGasTime,maxExtentError
  INTEGER :: i,j,k,scenario
  INTEGER(I4B) :: ierr
  LOGICAL :: reacted,seenGas,seenGasFreeStep
  PetscErrorCode :: petscstatus

  CALL PetscInitialize(petscstatus)
  CALL require(petscstatus==0,'PETSc initialization')
  a%WaterIndex=iw
  a%ActivityModel=ActivityUnity
  a%UseEquilibriumFit=.FALSE.
  a%UseDHFit=.FALSE.
  ALLOCATE(a%AqStoich(0,nc),a%AqLog10K(0),a%AqFit(0,5))
  ALLOCATE(a%GasStoich(1,nc),a%GasFit(1,5))
  a%GasStoich(1,:)=[0.0_DP,1.0_DP]
  ! Raw log10(K) = -3 makes equilibrium f_H2/(1 bar) = 1000*m_H2.
  ! Thus m_H2=8e-4 starts below bubble pressure at 1 bar.
  a%GasLog10K=[-3.0_DP]
  a%GasFit=0.0_DP
  a%SpeciesWeight=[18.01528_DP,2.01588_DP]
  a%Charge=[0.0_DP,0.0_DP]
  a%IonSize=[0.0_DP,0.0_DP]
  a%SpeciesBdot=[0.0_DP,0.0_DP]
  a%SaltWeight=[0.0_DP,0.0_DP]
  a%WaterSoluteMask=[.FALSE.,.TRUE.]
  a%GasMW=[0.00201588_DP]
  a%GasViscosityRef=[8.9E-6_DP]
  a%GasViscosityExponent=[0.7_DP]
  a%GasEnthalpyRef=[0.0_DP]
  a%GasCp=[28.8_DP]
  a%GasConductivity=[0.18_DP]
  a%Porosity=porosity
  a%NormalPermeability=1.0E-13_DP
  a%Capillary%ResidualLiquidSaturation=0.08_DP
  a%Capillary%AlphaPerPa=1.0E-4_DP
  a%Capillary%VanGenuchtenN=1.7_DP
  a%LiquidFlow%PressurePa=p0
  a%LiquidFlow%TemperatureK=t0
  a%LiquidFlow%MassDensity=997.05_DP
  a%LiquidFlow%DynamicViscosity=8.9E-4_DP
  a%LiquidFlow%IsothermalCompressibility=4.5E-10_DP
  a%LiquidFlow%ThermalExpansion=2.57E-4_DP
  a%LiquidThermal%EnthalpyJkg=0.0_DP
  a%LiquidThermal%HeatCapacityJkgK=4180.0_DP
  a%LiquidThermal%ConductivityWmK=0.6_DP
  a%RockThermal%TemperatureK=t0
  a%RockThermal%DensityKgM3=2650.0_DP
  a%RockThermal%HeatCapacityJkgK=800.0_DP
  a%RockThermal%ConductivityWmK=2.5_DP

  ! Deliberately closed, no faces, no reservoir, no imposed source,
  ! no aqueous kinetic mechanism, no mineral porosity feedback.
  ALLOCATE(g%Cell(1),g%Face(0),g%Reservoir(0))
  g%Cell(1)%Chemistry=a
  g%Cell(1)%Volume=volume
  ALLOCATE(g%Cell(1)%Aqueous(0))
  ALLOCATE(g%Cell(1)%ExternalComponent(nc))
  g%Cell(1)%ExternalComponent=0.0_DP
  ASSOCIATE(b=>g%Cell(1)%Minerals)
    ALLOCATE(b%Mineral(1),b%Mechanism(1),b%Stoich(1,nc),b%Log10K(1),b%Fit(1,5))
    b%Mineral(1)=CellMineralInventory(vf0,vm)
    b%Stoich(1,:)=stoich
    b%Log10K(1)=2.0_DP
    b%Fit=0.0_DP
    b%Mechanism(1)%MineralIndex=1
    b%Mechanism(1)%EquilibriumIndex=1
    b%Mechanism(1)%Law%RateType=RateTST
    b%Mechanism(1)%Law%Rate25=1.0E-2_DP
    b%Mechanism(1)%BaseArea=10.0_DP
    b%Mechanism(1)%WettingExponent=0.0_DP
    b%Mechanism(1)%DeltaHRef=0.0_DP
  END ASSOCIATE

  ! Pressure occupies the H2O primary position; H2 stays ln(molality).
  ! The neutral chemical model has an explicit reference ln(I).
  x0=[p0,LOG(h2Initial),LOG(a%NeutralIonicStrength), &
      LOG(1.0_DP-a%WaterActivityCoefficient*h2Initial),0.0_DP,t0]
  CALL EvaluateCellChemistry(a,x0,c,ierr)
  IF (ierr/=CellChemistryOK) WRITE(*,*) 'Initial kernel: ',TRIM(c%FailedKernel),c%KernelError
  CALL require(ierr==CellChemistryOK,'initial gas-free chemical state')
  CALL require(.NOT.c%Phase%HasGas .AND. c%Phase%LogPressureGap>0.1_DP,'initial undersaturation')
  CALL require(MAXVAL(ABS(c%Closure%Residual))<1.0E-12_DP,'initial aqueous closure')
  CALL InitializeMultiphaseAssemblyGraph(g,state%Graph,ierr)
  CALL require(ierr==AssemblyOK,'single-cell sparse graph')
  state%X=x0
  CALL CaptureMultiphaseInventory(g,state%X,state%Old,ierr)
  CALL require(ierr==AssemblyOK,'initial extensive inventory')
  state%Ready=.TRUE.
  initialMobile=volume*state%Old%Mobile(:,1)
  baseGrid=g
  baseState=state

  CALL InitializeThermalNewtonControls(state%Graph%Layout,[0.91_DP],1.0E5_DP,100.0_DP, &
       20.0_DP,273.0_DP,400.0_DP,20.0_DP,colScale,lower,upper,maxCorrection,ierr)
  CALL require(ierr==MultiphaseNewtonOK,'Newton control vectors')
  CALL AssembleMultiphase(g,state%Graph,state%Old,state%X,dt,.TRUE.,assembled,ierr)
  IF (ierr/=AssemblyOK) WRITE(*,*) 'Assembly: ',TRIM(assembled%FailedKernel),assembled%KernelError
  CALL require(ierr==AssemblyOK,'reactive starting Jacobian')
  CALL require(assembled%Transfer(iw,1)<0.0_DP .AND. assembled%Transfer(ih,1)>0.0_DP, &
       'active mineral consumes water and produces H2')
  DO j=1,neq
    rowScale(j)=MAX(1.0E-12_DP,MAXVAL(ABS(assembled%Block(j,:,1)*colScale)))
  END DO
  policy%InitialDtSec=dt
  policy%MinimumDtSec=1.0E-6_DP
  policy%MaximumDtSec=dt
  newton%ResidualTolerance=1.0E-11_DP
  newton%MaxIterations=60
  DO i=1,SIZE(times)
    times(i)=REAL(i-1,DP)*dt
  END DO

  ! Negative control: no kinetic surface area. Same starting state,
  ! solver, pressure, chemistry, phase constraints and time schedule.
  ! Then repeat with the active mineral reaction as the ONLY mass source.
  DO scenario=1,2
    g=baseGrid
    state=baseState
    reacted=scenario==2
    IF (.NOT.reacted) g%Cell(1)%Minerals%Mechanism(1)%BaseArea=0.0_DP
    CALL InitializeMultiphaseClock(0.0_DP,policy,clock,ierr)
    CALL require(ierr==TimeStepOK,'initial clock')
    seenGas=.FALSE.
    seenGasFreeStep=.FALSE.
    minPressure=p0
    firstGasTime=-1.0_DP
    maxExtentError=0.0_DP
    CALL RunMultiphaseSimulation(g,state,clock,endSec,times,events,policy,newton, &
         rowScale,colScale,lower,upper,maxCorrection,options,report,ierr,observe)
    IF (ierr/=DriverOK) THEN
      WRITE(*,*) 'Driver status:',ierr,' accepted time:',clock%TimeSec, &
           ' message:',TRIM(report%Message),' kernel:',TRIM(report%LastStep%LastSolve%FailedKernel), &
           ' rejection:',TRIM(report%LastStep%LastRejection)
      ASSOCIATE(ts=>report%LastStep,ns=>report%LastStep%LastSolve%Newton)
        WRITE(*,*) 'Timestep attempted (s):',ts%TriedDtSec,' attempts:',ts%Attempts, &
             ' rejected:',ts%RejectedAttempts,' grid status:',ts%LastGridStatus
        WRITE(*,*) 'Newton status:',ts%LastSolve%LastNewtonStatus,' assembly:',ts%LastSolve%LastAssemblyStatus, &
             ' PETSc:',ts%LastSolve%LastPETScStatus,' callback:',ns%LastCallbackError
        WRITE(*,*) 'Newton iterations:',ns%Iterations,' initial scaled residual:',ns%InitialScaledResidual, &
             ' final scaled residual:',ns%FinalScaledResidual,' rejected trials:',ns%RejectedTrials
      END ASSOCIATE
      CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,state%X,c,ierr)
      IF (ierr==CellChemistryOK) WRITE(*,*) 'Last accepted Pw (Pa), Sg, phase gap:', &
           state%X(iw),c%Flow%GasSaturation,c%Phase%LogPressureGap
      CALL require(.FALSE.,'completed closed integration')
    END IF
    CALL require(ierr==DriverOK .AND. report%Completed,'completed closed integration')
    CALL require(clock%TimeSec==endSec,'reached final time')
    CALL require(report%Balance%Ready,'complete accepted-state budget')
    CALL require(MAXVAL(report%Balance%RelativeDefect)<1.0E-8_DP,'global conservation')
    CALL require(ALL(report%Balance%External==0.0_DP) .AND. ALL(report%Balance%PhaseBoundary==0.0_DP) .AND. &
         ALL(report%Balance%Reservoir==0.0_DP),'no external mass or heat injection')
    CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,state%X,c,ierr)
    CALL require(ierr==CellChemistryOK,'final physical state')
    extent=volume*(vf0-g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction)/vm
    finalMobile=volume*state%Old%Mobile(:,1)
    IF (.NOT.reacted) THEN
      ! Decimal output intervals must not generate a roundoff-sized
      ! extra solve between scheduled events. This specifically checks
      ! the 0.5 -> 0.6 s event (and the full twenty-step calendar).
      CALL require(clock%AcceptedSteps==nstep .AND. clock%RejectedAttempts==0, &
           'decimal output schedule: exactly twenty accepted steps, no artificial tiny step')
      WRITE(*,'(A,I0)') 'PASS: roundoff-safe decimal output schedule, accepted steps = ',clock%AcceptedSteps
      CALL require(.NOT.seenGas .AND. seenGasFreeStep,'inert negative control stayed gas-free')
      CALL require(extent==0.0_DP .AND. ALL(report%Balance%Reaction==0.0_DP),'inactive mineral did not react')
      CALL require(MAXVAL(ABS(finalMobile-initialMobile))<1.0E-8_DP,'no mass drift without reaction')
      WRITE(*,'(A)') 'PASS: inactive mineral; no reaction, no gas appearance and no inventory change.'
    ELSE
      CALL require(seenGasFreeStep .AND. seenGas,'reaction crossed stable gas-free branch to gas-bearing branch')
      CALL require(c%Phase%HasGas .AND. c%Flow%GasSaturation>1.0E-7_DP,'final nonzero gas saturation')
      CALL require(extent>0.1_DP .AND. extent<0.21_DP,'finite positive manufactured reaction extent')
      CALL require(finalMobile(iw)<initialMobile(iw) .AND. finalMobile(ih)>initialMobile(ih),'water loss and H2 gain')
      CALL require(minPressure<p0-100.0_DP,'pressure responds to water consumption before gas appears')
      CALL require(MAXVAL(ABS(report%Balance%Reaction(:nc)-stoich*extent))<1.0E-8_DP,'mineral-to-mobile ledger')
      CALL require(MAXVAL(ABS(finalMobile-initialMobile-stoich*extent))<1.0E-5_DP,'absolute component conservation')
      CALL require(g%Cell(1)%Chemistry%Porosity==porosity,'porosity remains lagged')
      gasMoles=volume*porosity*c%Flow%GasSaturation*c%Flow%GasComponent(ih)
      CALL require(gasMoles>1.0E-6_DP,'positive H2 moles in gas phase')
      WRITE(*,'(A,F10.4,A)') 'First accepted gas-bearing output: ',firstGasTime,' s'
      WRITE(*,'(A,ES14.6,A)') 'Final H2 gas saturation: ',c%Flow%GasSaturation,' (fraction)'
      WRITE(*,'(A,ES14.6,A)') 'Water consumed: ',initialMobile(iw)-finalMobile(iw),' mol'
      WRITE(*,'(A,ES14.6,A)') 'H2 produced (all phases): ',finalMobile(ih)-initialMobile(ih),' mol'
      WRITE(*,'(A,ES14.6,A)') 'H2 in gas phase: ',gasMoles,' mol'
      WRITE(*,'(A,ES14.6,A)') 'Maximum per-output extent discrepancy: ',maxExtentError,' mol'
      WRITE(*,'(A,ES14.6)') 'Maximum relative conservation defect: ',MAXVAL(report%Balance%RelativeDefect)
      WRITE(*,'(A)') 'PASS: reaction-driven H2 gas appearance, H2O consumption, pressure response and solid/mobile conservation.'
    END IF
  END DO

  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')

CONTAINS

  SUBROUTINE observe(grid,accepted,stepClock,snapshot,acceptedStep,status)
    TYPE(MultiphaseGrid), INTENT(IN) :: grid
    TYPE(MultiphaseInitialState), INTENT(IN) :: accepted
    TYPE(MultiphaseClock), INTENT(IN) :: stepClock
    TYPE(MultiphaseDriverReport), INTENT(IN) :: snapshot
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: acceptedStep
    INTEGER(I4B), INTENT(OUT) :: status
    TYPE(CellChemistryResult) :: eval
    INTEGER(I4B) :: code
    REAL(DP) :: e,mobile(nc),err
    status=0
    CALL EvaluateCellChemistry(grid%Cell(1)%Chemistry,accepted%X,eval,code)
    CALL require(code==CellChemistryOK,'accepted output physical state')
    CALL require(ABS(eval%Phase%ConstraintResidual)<1.0E-8_DP,'accepted phase complementarity')
    CALL require(eval%Phase%LogPressureGap>=-1.0E-8_DP,'no accepted supersaturation without phase')
    IF (stepClock%TimeSec>0.0_DP) THEN
      IF (eval%Flow%GasSaturation>1.0E-8_DP) THEN
        IF (.NOT.seenGas) firstGasTime=stepClock%TimeSec
        seenGas=.TRUE.
      ELSE
        seenGasFreeStep=.TRUE.
        minPressure=MIN(minPressure,accepted%X(iw))
      END IF
      CALL require(acceptedStep%Ready,'accepted step available at output')
    END IF
    e=volume*(vf0-grid%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction)/vm
    mobile=volume*accepted%Old%Mobile(:,1)
    err=MAXVAL(ABS(mobile-initialMobile-stoich*e))
    maxExtentError=MAX(maxExtentError,err)
    CALL require(e>=0.0_DP .AND. err<1.0E-5_DP,'per-output solid/mobile component conservation')
    IF (snapshot%Balance%Ready) CALL require(MAXVAL(snapshot%Balance%RelativeDefect)<1.0E-8_DP,'output budget')
  END SUBROUTINE observe

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label
      ERROR STOP 1
    END IF
  END SUBROUTINE require
END PROGRAM TestReactionDrivenGasAppearance
