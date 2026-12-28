!!! *** Copyright Notice ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy). All rights reserved.
!!!
!!! If you have questions about your rights to use or distribute this software, please contact
!!! Berkeley Lab's Innovation & Partnerships Office atIPO@lbl.gov.
!!!
!!! NOTICE. This Software was developed under funding from the U.S. Department of Energy and the U.S. Government
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public,
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
!!! subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved."
!!!
!!! Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
!!!
!!! (1) Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
!!!
!!! (2) Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer
!!! in the documentation and/or other materials provided with the distribution.
!!!
!!! (3) Neither the name of the University of California, Lawrence Berkeley National Laboratory, U.S. Dept. of Energy nor the names of
!!! its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
!!!
!!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING,
!!! BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
!!! SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
!!! DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
!!! OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
!!! LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
!!! THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!!!
!!! You are under no obligation whatsoever to provide any bug fixes, patches, or upgrades to the features, functionality or
!!! performance of the source code ("Enhancements") to anyone; however, if you choose to make your
!!! Enhancements available either publicly, or directly to Lawrence Berkeley National Laboratory, without
!!! imposing a separate written license agreement for such
!!! Enhancements, then you hereby grant the following license: a  non-exclusive, royalty-free perpetual license to install, use,
!!! modify, prepare derivative works, incorporate into other computer software, distribute, and sublicense such enhancements or
!!! derivative works thereof, in binary and source code form.

#include <petsc/finclude/petscksp.h>
MODULE MultiphaseApplication
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyResult,MPPerfBegin,MPPerfReport
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions,MultiphaseNewtonOK
  USE MultiphaseThermalJacobian, ONLY: InitializeThermalNewtonControls
  USE MultiphaseTimeStepper, ONLY: MultiphaseClock,MultiphaseTimeOptions,InitializeMultiphaseClock,TimeStepOK, &
       TemporalControlsEnabled
  USE MultiphaseDriver, ONLY: RunMultiphaseSimulation,MultiphaseForcingEvent, &
       MultiphaseDriverOptions,MultiphaseDriverReport,MultiphaseBalance,DriverOK
  USE MultiphaseOutput, ONLY: MultiphaseOutputMetadata,WriteMultiphaseSnapshot, &
       WriteMultiphaseProbeRows,MPOutputOK
  USE MultiphaseRestart, ONLY: MultiphaseRestartHistory,WriteMultiphaseRestart, &
       MergeMultiphaseRestartBalance,MPRestartOK,ReadMultiphaseRestart
  IMPLICIT NONE
  PRIVATE

  ! One application entry point for an already initialized grid.
  ! Caller owns PETSc and the prepared grid, controls, and absolute-second
  ! schedules. For a restart, first restore that same prepared model with
  ! ReadMultiphaseRestart, then provide its history and remaining schedule.
  ! Keep events AT the checkpoint time (outputs precede forcing).
  ! Use a fresh output prefix for each invocation, including continuations.
  ! Files are never overwritten. Checkpoints are emitted after the snapshot
  ! and probe, and only for accepted states at scheduled output times.
  INTEGER(I4B), PARAMETER, PUBLIC :: ApplicationOK=DriverOK
  INTEGER(I4B), PARAMETER, PUBLIC :: ApplicationInvalid=100,ApplicationIO=101,ApplicationBalanceFailure=102

  TYPE, PUBLIC :: MultiphaseApplicationFiles
    CHARACTER(:), ALLOCATABLE :: Prefix
    CHARACTER(:), ALLOCATABLE :: ModelID
    LOGICAL :: WriteSnapshots=.TRUE.,WriteCheckpoints=.FALSE.
    INTEGER(I4B), ALLOCATABLE :: ProbeCells(:)
  END TYPE

  PUBLIC :: RunMultiphaseApplication,RunPreparedMultiphaseInput

CONTAINS

  ! Standalone live input adapter. The legacy reader supplies an already
  ! initialized model with explicit exterior boundaries. This entry owns
  ! PETSc exactly once, and does not invoke legacy Richards/Darcy stepping.
  ! The separate namelist uses absolute seconds, never legacy time units.
  SUBROUTINE RunPreparedMultiphaseInput(runFile,g,state,metadata,report,ierr)
    USE petscksp
    CHARACTER(*), INTENT(IN) :: runFile
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(MultiphaseOutputMetadata), INTENT(IN) :: metadata
    TYPE(MultiphaseDriverReport), INTENT(OUT) :: report
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseClock) :: clock
    TYPE(MultiphaseTimeOptions) :: policy
    TYPE(MultiphaseNewtonOptions) :: newton
    TYPE(MultiphaseDriverOptions) :: options
    TYPE(MultiphaseApplicationFiles) :: files
    TYPE(MultiphaseRestartHistory) :: history
    TYPE(MultiphaseForcingEvent) :: events(0)
    REAL(DP), ALLOCATABLE :: rowScale(:),columnScale(:),lower(:),upper(:),maxCorrection(:),sgUpper(:),outputs(:)
    REAL(DP) :: end_sec,initial_dt_sec,minimum_dt_sec,maximum_dt_sec,output_interval_sec
    REAL(DP) :: ttol,ttol_concentration_floor,ttol_pressure,ttol_saturation,ttol_temperature,growth_factor
    CHARACTER(64) :: master_component
    REAL(DP) :: pressure_scale_pa,minimum_pressure_pa,temperature_scale_k,minimum_temperature_k
    REAL(DP) :: maximum_temperature_k,temperature_step_k,residual_tolerance,balance_tolerance,t
    INTEGER(I4B) :: max_newton_iterations,max_accepted_steps,code,newton_stagnation_window
    REAL(DP) :: newton_stagnation_min_reduction
    LOGICAL :: newton_trace,newton_mineral_trace,newton_componentwise_damping,newton_legacy_chemical_caps
    CHARACTER(64) :: newton_log_cap_names(64),newton_selective_damping_component
    REAL(DP) :: newton_log_cap_values(64)
    INTEGER :: unit,ios,n,neq,nd,i,j,nout,nschedule,k,capSlot
    CHARACTER(1024) :: output_prefix,restart_file
    CHARACTER(128) :: model_id
    CHARACTER(256) :: message
    LOGICAL :: write_checkpoints
    PetscErrorCode :: petscstatus,finalStatus
    PetscMPIInt :: commSize
    NAMELIST /multiphase_run/ end_sec,initial_dt_sec,minimum_dt_sec,maximum_dt_sec, &
         ttol,master_component,ttol_concentration_floor,ttol_pressure,ttol_saturation,ttol_temperature,growth_factor, &
         output_interval_sec,output_prefix,write_checkpoints,model_id,restart_file, &
         pressure_scale_pa,minimum_pressure_pa,temperature_scale_k,minimum_temperature_k, &
         maximum_temperature_k,temperature_step_k,residual_tolerance,balance_tolerance,max_newton_iterations,max_accepted_steps, &
         newton_stagnation_window,newton_stagnation_min_reduction,newton_trace,newton_mineral_trace, &
         newton_componentwise_damping,newton_legacy_chemical_caps,newton_log_cap_names,newton_log_cap_values, &
         newton_selective_damping_component

    ierr=ApplicationInvalid
    report%Message='invalid prepared live model'
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready .OR. .NOT.ALLOCATED(g%Cell) .OR. &
         .NOT.ALLOCATED(state%X)) RETURN
    n=state%Graph%nCell
    neq=state%Graph%Layout%nEquation
    IF (n<1 .OR. neq<1) RETURN
    IF (n>HUGE(n)/neq) RETURN
    nd=n*neq
    IF (SIZE(g%Cell)/=n .OR. SIZE(state%X)/=nd) RETURN

    end_sec=-1.0_DP
    initial_dt_sec=1.0_DP
    minimum_dt_sec=1.0E-12_DP
    maximum_dt_sec=86400.0_DP
    ttol=0.0_DP
    master_component=''
    ttol_concentration_floor=1.0E-12_DP
    ttol_pressure=0.0_DP
    ttol_saturation=0.0_DP
    ttol_temperature=0.0_DP
    growth_factor=2.0_DP
    output_interval_sec=0.0_DP
    output_prefix='multiphase'
    restart_file=''
    model_id=''
    write_checkpoints=.FALSE.
    pressure_scale_pa=1.0E5_DP
    minimum_pressure_pa=1.0_DP
    temperature_scale_k=100.0_DP
    minimum_temperature_k=250.0_DP
    maximum_temperature_k=1000.0_DP
    temperature_step_k=25.0_DP
    residual_tolerance=1.0E-9_DP
    balance_tolerance=1.0E-6_DP
    max_newton_iterations=50
    newton_stagnation_window=0
    newton_stagnation_min_reduction=0.01_DP
    newton_trace=.FALSE.
    newton_mineral_trace=.FALSE.
    newton_componentwise_damping=.FALSE.
    newton_legacy_chemical_caps=.FALSE.
    newton_log_cap_names=''
    newton_selective_damping_component=''
    newton_log_cap_values=0.0_DP
    max_accepted_steps=1000000
    report%Message='cannot read multiphase run namelist'
    OPEN(NEWUNIT=unit,FILE=runFile,STATUS='OLD',ACTION='READ',IOSTAT=ios)
    IF (ios/=0) RETURN
    READ(unit,NML=multiphase_run,IOSTAT=ios,IOMSG=message)
    CLOSE(unit)
    IF (ios/=0) THEN
      report%Message='run namelist: '//TRIM(message)
      RETURN
    END IF
    report%Message='invalid multiphase run controls'
    IF (.NOT.ALL(IEEE_IS_FINITE([end_sec,initial_dt_sec,minimum_dt_sec,maximum_dt_sec,output_interval_sec, &
         pressure_scale_pa,minimum_pressure_pa,temperature_scale_k,minimum_temperature_k, &
         maximum_temperature_k,temperature_step_k,residual_tolerance,ttol,ttol_concentration_floor, &
         ttol_pressure,ttol_saturation,ttol_temperature,growth_factor,balance_tolerance]))) RETURN
    IF (end_sec<=0.0_DP .OR. end_sec>1.0E100_DP .OR. output_interval_sec<0.0_DP) RETURN
    IF (balance_tolerance<=0.0_DP .OR. balance_tolerance>=1.0_DP) RETURN
    IF (residual_tolerance<=0.0_DP .OR. residual_tolerance>=1.0_DP .OR. max_newton_iterations<1 .OR. &
         max_accepted_steps<1 .OR. LEN_TRIM(output_prefix)==0) RETURN
    IF (newton_stagnation_window/=0 .AND. &
         (newton_stagnation_window<2 .OR. newton_stagnation_window>max_newton_iterations)) RETURN
    IF (.NOT.IEEE_IS_FINITE(newton_stagnation_min_reduction)) RETURN
    IF (newton_stagnation_min_reduction<=0.0_DP .OR. newton_stagnation_min_reduction>=1.0_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(newton_log_cap_values))) RETURN
    IF (ANY(newton_log_cap_values<0.0_DP) .OR. ANY(newton_log_cap_values>1200.0_DP)) RETURN
    IF (ANY((LEN_TRIM(newton_log_cap_names)==0) .NEQV. (newton_log_cap_values==0.0_DP))) RETURN
    IF ((write_checkpoints .OR. LEN_TRIM(restart_file)>0) .AND. LEN_TRIM(model_id)==0) RETURN
    files%Prefix=TRIM(output_prefix)
    files%ModelID=TRIM(model_id)
    files%WriteCheckpoints=write_checkpoints
    policy%ProgressOutput=.TRUE.
    policy%InitialDtSec=initial_dt_sec
    policy%MinimumDtSec=minimum_dt_sec
    policy%MaximumDtSec=maximum_dt_sec
    policy%GrowthFactor=growth_factor
    policy%TTol=ttol
    policy%TTolConcentrationFloor=ttol_concentration_floor
    policy%TTolPressure=ttol_pressure
    policy%TTolSaturation=ttol_saturation
    policy%TTolTemperature=ttol_temperature
    IF (ttol>0.0_DP) THEN
      report%Message='ttol requires a named aqueous primary (master_component), not H2O'
      IF (.NOT.ALLOCATED(metadata%ComponentName)) RETURN
      IF (SIZE(metadata%ComponentName)/=state%Graph%Layout%Isothermal%nComponent) RETURN
      IF (LEN_TRIM(master_component)==0) THEN
        ! Default to the hydrogen primary if it exists, otherwise require
        ! an explicit name. Names are case-sensitive database identifiers.
        IF (metadata%HydrogenIndex<1 .OR. metadata%HydrogenIndex>SIZE(metadata%ComponentName)) RETURN
        master_component=metadata%ComponentName(metadata%HydrogenIndex)
      END IF
      DO i=1,SIZE(metadata%ComponentName)
        IF (TRIM(metadata%ComponentName(i))/=TRIM(master_component)) CYCLE
        IF (policy%TTolMasterComponent/=0) RETURN
        policy%TTolMasterComponent=i
      END DO
      IF (policy%TTolMasterComponent==0 .OR. &
          policy%TTolMasterComponent==state%Graph%Layout%Isothermal%Pressure) RETURN
    END IF
    report%Message='invalid multiphase time controls (including ttol/growth_factor)'
    options%MaxAcceptedSteps=max_accepted_steps
    newton%ResidualTolerance=residual_tolerance
    newton%AdaptiveRowScaling=.TRUE.
    newton%BalanceTolerance=balance_tolerance
    WRITE(*,*) 'Multiphase adaptive residual scaling enabled at each attempted timestep.'
    WRITE(*,*) 'Multiphase local/global step balance tolerance:',balance_tolerance
    newton%MaxIterations=max_newton_iterations
    newton%StagnationWindow=newton_stagnation_window
    newton%StagnationMinReduction=newton_stagnation_min_reduction
    newton%TraceNewton=newton_trace
    newton%TraceMinerals=newton_mineral_trace
    newton%TraceBlockSize=neq
    newton%ComponentwiseDamping=newton_componentwise_damping
    IF (newton%ComponentwiseDamping) WRITE(*,*) 'Multiphase Newton componentwise correction damping enabled.'
    IF (newton%StagnationWindow>0) WRITE(*,*) 'Multiphase Newton stagnation: window, minimum relative reduction:', &
         newton%StagnationWindow,newton%StagnationMinReduction
    IF (newton%TraceNewton) WRITE(*,*) 'Multiphase Newton iteration trace enabled; cell-major block size:',neq
    IF (newton%TraceMinerals) WRITE(*,*) 'Multiphase Newton mineral trial branch trace enabled.'
    CALL InitializeMultiphaseClock(0.0_DP,policy,clock,code)
    IF (code/=TimeStepOK) RETURN
    IF (LEN_TRIM(restart_file)>0) THEN
      report%Message='checkpoint incompatible or unreadable'
      CALL ReadMultiphaseRestart(TRIM(restart_file),files%ModelID,g,state,clock,history,code)
      IF (code/=MPRestartOK) RETURN
      WRITE(*,*) 'Restored multiphase checkpoint at (s):',clock%TimeSec
      IF (TemporalControlsEnabled(policy) .AND. .NOT.ALLOCATED(clock%PreviousX)) THEN
        clock%NextDtSec=MIN(clock%NextDtSec,policy%InitialDtSec)
        WRITE(*,*) 'Temporal controller: no saved history; bootstrap with initial timestep cap.'
      END IF
    END IF
    IF (TemporalControlsEnabled(policy)) THEN
      WRITE(*,*) 'Multiphase temporal tolerances (master, pressure, Sg, temperature):', &
           policy%TTol,policy%TTolPressure,policy%TTolSaturation,policy%TTolTemperature
      IF (policy%TTol>0.0_DP) WRITE(*,*) 'Multiphase master component: ',TRIM(master_component), &
           ' (slot ',policy%TTolMasterComponent,')'
    END IF
    WRITE(*,*) 'Multiphase timestep growth factor:',policy%GrowthFactor
    report%LastAcceptedSec=clock%TimeSec
    report%Message='end_sec must exceed the initial/checkpoint time'
    IF (end_sec<=clock%TimeSec) RETURN

    ! Output at positive multiples of the interval, strictly after the
    ! initial/checkpoint time and strictly before the absolute end time.
    ! The application driver emits the initial and final outputs itself.
    nschedule=0
    IF (output_interval_sec>0.0_DP) THEN
      report%Message='output schedule exceeds 100000 intervals'
      IF (end_sec/100000.0_DP>output_interval_sec) RETURN
      nschedule=INT(end_sec/output_interval_sec)
    END IF
    ALLOCATE(outputs(nschedule))
    nout=0
    DO j=1,nschedule
      t=REAL(j,DP)*output_interval_sec
      IF (t<=clock%TimeSec .OR. t>=end_sec) CYCLE
      ! Avoid a duplicate event separated by only floating-point roundoff.
      IF (ABS(t-clock%TimeSec)<=16.0_DP*SPACING(MAX(t,clock%TimeSec))) CYCLE
      IF (ABS(t-end_sec)<=16.0_DP*SPACING(end_sec)) CYCLE
      nout=nout+1
      outputs(nout)=t
    END DO
    ALLOCATE(rowScale(nd),columnScale(nd),lower(nd),upper(nd),maxCorrection(nd),sgUpper(n))
    DO i=1,n
      ! Keep a finite capillary pressure at the residual liquid endpoint.
      sgUpper(i)=(1.0_DP-g%Cell(i)%Chemistry%Capillary%ResidualLiquidSaturation)*(1.0_DP-1.0E-10_DP)
    END DO
    report%Message='invalid Newton bounds or initialized state outside bounds'
    CALL InitializeThermalNewtonControls(state%Graph%Layout,sgUpper,pressure_scale_pa,minimum_pressure_pa, &
         temperature_scale_k,minimum_temperature_k,maximum_temperature_k,temperature_step_k, &
         columnScale,lower,upper,maxCorrection,code)
    IF (code/=MultiphaseNewtonOK) RETURN
    IF (ANY(state%X<lower) .OR. ANY(state%X>upper)) RETURN

    ! Optional named chemical limits, independent of the damping mode.
    ! Only change log-molality slots: never change the pressure (H2O)
    ! or appended phase/thermal closure limits. Species not present
    ! in this model simply retain their existing generic bounds.
    IF (newton_legacy_chemical_caps) THEN
      report%Message='Newton chemical caps require component-name metadata'
      IF (.NOT.ALLOCATED(metadata%ComponentName)) RETURN
      IF (SIZE(metadata%ComponentName)/=state%Graph%Layout%Isothermal%nComponent) RETURN
      DO i=1,SIZE(metadata%ComponentName)
        IF (i==state%Graph%Layout%Isothermal%Pressure) CYCLE
        SELECT CASE(TRIM(metadata%ComponentName(i)))
        CASE('H+')
          maxCorrection(i:nd:neq)=1.0_DP
          WRITE(*,*) 'Multiphase Newton H+ log-molality correction cap: 1.0; slot',i
        CASE('O2(aq)')
          maxCorrection(i:nd:neq)=4.0_DP
          WRITE(*,*) 'Multiphase Newton O2(aq) log-molality correction cap: 4.0; slot',i
        END SELECT
      END DO
    END IF

    ! Explicit named overrides take precedence over the optional H+/O2
    ! presets. They are numerical step limits, not physical bounds.
    IF (ANY(LEN_TRIM(newton_log_cap_names)>0)) THEN
      report%Message='invalid or duplicate named primary Newton log cap'
      IF (.NOT.ALLOCATED(metadata%ComponentName)) RETURN
      IF (SIZE(metadata%ComponentName)/=state%Graph%Layout%Isothermal%nComponent) RETURN
      DO k=1,SIZE(newton_log_cap_names)
        IF (LEN_TRIM(newton_log_cap_names(k))==0) CYCLE
        IF (COUNT(newton_log_cap_names==newton_log_cap_names(k))/=1) RETURN
        capSlot=0
        DO i=1,SIZE(metadata%ComponentName)
          IF (TRIM(metadata%ComponentName(i))/=TRIM(newton_log_cap_names(k))) CYCLE
          IF (capSlot/=0) RETURN
          capSlot=i
        END DO
        IF (capSlot==0 .OR. capSlot==state%Graph%Layout%Isothermal%Pressure) RETURN
        maxCorrection(capSlot:nd:neq)=newton_log_cap_values(k)
        WRITE(*,*) 'Multiphase Newton named log-molality cap: ',TRIM(newton_log_cap_names(k)), &
             ' slot=',capSlot,' cap=',newton_log_cap_values(k)
      END DO
    END IF

    ! Resolve the selectively damped primary by name, not a hard-coded
    ! component index. The cap itself is supplied by the ordinary
    ! maxCorrection vector (including any explicit named log cap).
    IF (LEN_TRIM(newton_selective_damping_component)>0) THEN
      report%Message='invalid selective Newton damping component (or conflicting componentwise mode)'
      IF (newton%ComponentwiseDamping) RETURN
      IF (.NOT.ALLOCATED(metadata%ComponentName)) RETURN
      IF (SIZE(metadata%ComponentName)/=state%Graph%Layout%Isothermal%nComponent) RETURN
      capSlot=0
      DO i=1,SIZE(metadata%ComponentName)
        IF (TRIM(metadata%ComponentName(i))/=TRIM(newton_selective_damping_component)) CYCLE
        IF (capSlot/=0) RETURN
        capSlot=i
      END DO
      IF (capSlot==0 .OR. capSlot==state%Graph%Layout%Isothermal%Pressure) RETURN
      newton%SelectiveDampingSlot=capSlot
      newton%DampingBlockSize=neq
      WRITE(*,*) 'Multiphase Newton selective damping: ',TRIM(newton_selective_damping_component), &
           ' slot=',capSlot,' cap=',maxCorrection(capSlot)
    END IF

    ! The grid solver builds a fresh row scale from the actual attempted
    ! dt and accepted state (including retries and exact event clips).
    ! Keep a valid placeholder for the existing fixed-scale public API.
    rowScale=1.0_DP

    report%Message='PETSc initialization failed'
    CALL PetscInitialize(petscstatus)
    IF (petscstatus/=0) RETURN
    CALL MPI_Comm_size(PETSC_COMM_WORLD,commSize,petscstatus)
    IF (petscstatus/=0 .OR. commSize/=1) THEN
      report%Message='live multiphase driver currently requires one process'
      CALL PetscFinalize(finalStatus)
      RETURN
    END IF
    WRITE(*,*) 'Multiphase absolute end time (s):',end_sec
    IF (history%Ready) THEN
      CALL RunMultiphaseApplication(g,state,clock,end_sec,outputs(:nout),events,policy,newton, &
           rowScale,columnScale,lower,upper,maxCorrection,options,files,metadata,report,ierr,history)
    ELSE
      CALL RunMultiphaseApplication(g,state,clock,end_sec,outputs(:nout),events,policy,newton, &
           rowScale,columnScale,lower,upper,maxCorrection,options,files,metadata,report,ierr)
    END IF
    CALL PetscFinalize(finalStatus)
    IF (finalStatus/=0 .AND. ierr==ApplicationOK) THEN
      ierr=ApplicationInvalid
      report%Completed=.FALSE.
      report%Message='PETSc finalization failed'
    END IF
  END SUBROUTINE RunPreparedMultiphaseInput

  SUBROUTINE RunMultiphaseApplication(g,state,clock,endSec,outputs,events,policy,newton, &
       rowScale,columnScale,lower,upper,maxCorrection,driverOptions,files,metadata,report,ierr,history)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(MultiphaseClock), INTENT(INOUT) :: clock
    REAL(DP), INTENT(IN) :: endSec,outputs(:)
    TYPE(MultiphaseForcingEvent), INTENT(IN) :: events(:)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: policy
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: newton
    REAL(DP), INTENT(IN) :: rowScale(:),columnScale(:),lower(:),upper(:),maxCorrection(:)
    TYPE(MultiphaseDriverOptions), INTENT(IN) :: driverOptions
    TYPE(MultiphaseApplicationFiles), INTENT(IN) :: files
    TYPE(MultiphaseOutputMetadata), INTENT(IN) :: metadata
    TYPE(MultiphaseDriverReport), INTENT(OUT) :: report
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseRestartHistory), OPTIONAL, INTENT(IN) :: history
    TYPE(MultiphaseBalance) :: merged
    INTEGER :: probeUnit,ios
    INTEGER(I4B) :: code
    LOGICAL :: probeOpen,firstProbe
    CHARACTER(64) :: failedIO

    ierr=ApplicationInvalid
    report%Message='invalid application file or restart configuration'
    IF (.NOT.ALLOCATED(files%Prefix)) RETURN
    IF (LEN_TRIM(files%Prefix)==0) RETURN
    IF (files%WriteCheckpoints) THEN
      IF (.NOT.ALLOCATED(files%ModelID)) RETURN
      IF (LEN_TRIM(files%ModelID)==0 .OR. LEN_TRIM(files%ModelID)>128) RETURN
    END IF
    IF (PRESENT(history)) THEN
      IF (.NOT.history%Ready .OR. .NOT.history%Balance%Ready) RETURN
      IF (history%TimeSec/=clock%TimeSec) RETURN
      IF (.NOT.ALLOCATED(history%AbsoluteStorage)) RETURN
    END IF

    probeOpen=.FALSE.
    firstProbe=.TRUE.
    failedIO=''
    IF (ALLOCATED(files%ProbeCells)) THEN
      IF (SIZE(files%ProbeCells)>0) THEN
        IF (.NOT.ALLOCATED(g%Cell)) RETURN
        IF (ANY(files%ProbeCells<1) .OR. ANY(files%ProbeCells>SIZE(g%Cell))) RETURN
        OPEN(NEWUNIT=probeUnit,FILE=TRIM(files%Prefix)//'-probe.tsv',STATUS='NEW', &
             ACTION='WRITE',FORM='FORMATTED',IOSTAT=ios)
        IF (ios/=0) THEN
          ierr=ApplicationIO
          report%Message='cannot create new multiphase probe file'
          RETURN
        END IF
        probeOpen=.TRUE.
      END IF
    END IF

    CALL MPPerfBegin()
    CALL RunMultiphaseSimulation(g,state,clock,endSec,outputs,events,policy,newton, &
         rowScale,columnScale,lower,upper,maxCorrection,driverOptions,report,ierr,observe)
    CALL MPPerfReport()
    IF (LEN_TRIM(failedIO)>0) report%Message=TRIM(report%Message)//': '//TRIM(failedIO)

    IF (probeOpen) THEN
      CLOSE(probeUnit,IOSTAT=ios)
      IF (ios/=0 .AND. ierr==ApplicationOK) THEN
        ierr=ApplicationIO
        report%Completed=.FALSE.
        report%Message='failed closing multiphase probe file'
      END IF
    END IF

    ! Keep output, checkpoint and returned ledger cumulative across runs.
    ! Other report counters remain interval-specific; clock counters are
    ! cumulative. Preserve a valid accepted budget even on a solver failure.
    IF (PRESENT(history)) THEN
      IF (report%Balance%Ready) THEN
        CALL MergeMultiphaseRestartBalance(history,report%Balance,merged,code)
        IF (code==MPRestartOK) THEN
          report%Balance=merged
        ELSE
          report%Balance%Ready=.FALSE.
          IF (ierr==ApplicationOK) THEN
            ierr=ApplicationBalanceFailure
            report%Completed=.FALSE.
            report%Message='cannot merge accepted continuation budget'
          END IF
        END IF
      END IF
    END IF

  CONTAINS

    SUBROUTINE observe(grid,accepted,stepClock,snapshot,acceptedStep,status)
      TYPE(MultiphaseGrid), INTENT(IN) :: grid
      TYPE(MultiphaseInitialState), INTENT(IN) :: accepted
      TYPE(MultiphaseClock), INTENT(IN) :: stepClock
      TYPE(MultiphaseDriverReport), INTENT(IN) :: snapshot
      TYPE(MultiphaseAssemblyResult), INTENT(IN) :: acceptedStep
      INTEGER(I4B), INTENT(OUT) :: status
      TYPE(MultiphaseBalance) :: cumulative
      CHARACTER(32) :: stepLabel
      CHARACTER(:), ALLOCATABLE :: prefix

      status=0
      cumulative=snapshot%Balance
      IF (PRESENT(history)) THEN
        failedIO='restart balance'
        CALL MergeMultiphaseRestartBalance(history,snapshot%Balance,cumulative,status)
        IF (status/=MPRestartOK) RETURN
      END IF
      WRITE(stepLabel,'(I0)') stepClock%AcceptedSteps
      ! Accepted step index, not a rounded real time: very short timesteps
      ! and irregular output times cannot collide within one invocation.
      prefix=TRIM(files%Prefix)//'-step-'//TRIM(stepLabel)
      IF (files%WriteSnapshots) THEN
        failedIO='snapshot'
        CALL WriteMultiphaseSnapshot(prefix,grid,accepted,stepClock,metadata,cumulative,acceptedStep,status)
        IF (status/=MPOutputOK) RETURN
      END IF
      IF (probeOpen) THEN
        failedIO='probe'
        CALL WriteMultiphaseProbeRows(probeUnit,grid,accepted,stepClock,metadata,files%ProbeCells,firstProbe,status)
        IF (status/=MPOutputOK) RETURN
        firstProbe=.FALSE.
      END IF
      IF (files%WriteCheckpoints) THEN
        failedIO='checkpoint'
        CALL WriteMultiphaseRestart(prefix//'.restart',files%ModelID,grid,accepted,stepClock,cumulative,status)
        IF (status/=MPRestartOK) RETURN
      END IF
      failedIO=''
    END SUBROUTINE observe
  END SUBROUTINE RunMultiphaseApplication
END MODULE MultiphaseApplication
