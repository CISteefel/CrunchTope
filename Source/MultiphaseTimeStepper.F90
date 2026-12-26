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

MODULE MultiphaseTimeStepper
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MultiphaseGridSolver
  USE MultiphasePETSc, ONLY: MultiphasePETScOK,MultiphasePETScNotConverged,MultiphasePETScResidualFailure
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions,MultiphaseNewtonInvalidInput,MultiphaseNewtonAllocationFailure
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Backward-Euler time integration; all times are seconds.
  ! The caller sets the next event (output, boundary change or end time).
  ! After acceptance, the driver may update time-dependent boundary data.
  ! During retries the grid, sources and material data remain frozen.
  ! Only accepted steps update X, mobile/energy storage, mineral inventory
  ! and clock. Porosity, permeability and reactive area are still lagged.
  ! Iteration-count and optional state-change controls are heuristics,
  ! NOT a local truncation error estimator. PETSc ownership stays with caller.

  INTEGER(I4B), PARAMETER, PUBLIC :: TimeStepOK=0,TimeStepAtEvent=1,TimeStepInvalid=2
  INTEGER(I4B), PARAMETER, PUBLIC :: TimeStepMinimum=3,TimeStepRetryLimit=4,TimeStepFatal=5

  TYPE, PUBLIC :: MultiphaseTimeOptions
    REAL(DP) :: InitialDtSec=1.0_DP,MinimumDtSec=1.0E-12_DP,MaximumDtSec=86400.0_DP
    REAL(DP) :: GrowthFactor=2.0_DP,ReductionFactor=0.5_DP
    INTEGER(I4B) :: FastIterations=4,SlowIterations=12,MaxRetries=12
    ! Zero disables each optional accepted-state change limit.
    REAL(DP) :: MaxGasSaturationChange=0.0_DP,MaxTemperatureChangeK=0.0_DP
    REAL(DP) :: MaxRelativePressureChange=0.0_DP,MaxLogComponentChange=0.0_DP
  END TYPE

  TYPE, PUBLIC :: MultiphaseClock
    LOGICAL :: Ready=.FALSE.
    REAL(DP) :: TimeSec=0.0_DP,NextDtSec=0.0_DP,LastDtSec=0.0_DP
    INTEGER(I4B) :: AcceptedSteps=0,RejectedAttempts=0
  END TYPE

  TYPE, PUBLIC :: MultiphaseTimeStatistics
    INTEGER(I4B) :: Attempts=0,RejectedAttempts=0,LastGridStatus=0
    REAL(DP) :: TriedDtSec=0.0_DP,AcceptedDtSec=0.0_DP
    REAL(DP) :: GasSaturationChange=0.0_DP,TemperatureChangeK=0.0_DP
    REAL(DP) :: RelativePressureChange=0.0_DP,LogComponentChange=0.0_DP
    LOGICAL :: ReachedEvent=.FALSE.
    CHARACTER(96) :: LastRejection=''
    TYPE(MultiphaseGridSolveStatistics) :: LastSolve
  END TYPE

  PUBLIC :: InitializeMultiphaseClock,AdvanceMultiphaseTimeStep

CONTAINS

  PURE LOGICAL FUNCTION ValidOptions(o) RESULT(ok)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE([o%InitialDtSec,o%MinimumDtSec,o%MaximumDtSec, &
         o%GrowthFactor,o%ReductionFactor,o%MaxGasSaturationChange,o%MaxTemperatureChangeK, &
         o%MaxRelativePressureChange,o%MaxLogComponentChange]))) RETURN
    IF (o%MinimumDtSec<1.0E-100_DP .OR. o%MaximumDtSec>1.0E100_DP) RETURN
    IF (o%InitialDtSec<o%MinimumDtSec .OR. o%InitialDtSec>o%MaximumDtSec) RETURN
    IF (o%GrowthFactor<1.0_DP .OR. o%GrowthFactor>2.0_DP) RETURN
    IF (o%ReductionFactor<0.01_DP .OR. o%ReductionFactor>0.9_DP) RETURN
    IF (o%FastIterations<0 .OR. o%SlowIterations<=o%FastIterations .OR. o%MaxRetries<0) RETURN
    IF (MIN(o%MaxGasSaturationChange,o%MaxTemperatureChangeK, &
         o%MaxRelativePressureChange,o%MaxLogComponentChange)<0.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE InitializeMultiphaseClock(StartSec,options,clock,ierr)
    REAL(DP), INTENT(IN) :: StartSec
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: options
    TYPE(MultiphaseClock), INTENT(OUT) :: clock
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=TimeStepInvalid
    IF (.NOT.ValidOptions(options) .OR. .NOT.IEEE_IS_FINITE(StartSec)) RETURN
    IF (StartSec<0.0_DP .OR. StartSec>1.0E100_DP) RETURN
    clock%Ready=.TRUE.
    clock%TimeSec=StartSec
    clock%NextDtSec=options%InitialDtSec
    ierr=TimeStepOK
  END SUBROUTINE

  LOGICAL FUNCTION ValidTrial(g,graph,r) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    INTEGER :: i,n,nc
    ok=.FALSE.
    n=graph%nCell
    nc=graph%Layout%Isothermal%nComponent
    IF (.NOT.r%Ready .OR. .NOT.r%Current%Ready) RETURN
    IF (.NOT.ALLOCATED(r%Current%Mobile) .OR. .NOT.ALLOCATED(r%Current%Energy) .OR. &
         .NOT.ALLOCATED(r%Minerals)) RETURN
    IF (ANY(SHAPE(r%Current%Mobile)/=[nc,n]) .OR. SIZE(r%Current%Energy)/=n .OR. SIZE(r%Minerals)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(r%Current%Mobile)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Current%Energy))) RETURN
    DO i=1,n
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mineral) .OR. .NOT.ALLOCATED(r%Minerals(i)%VolumeFraction)) RETURN
      IF (SIZE(g%Cell(i)%Minerals%Mineral)/=SIZE(r%Minerals(i)%VolumeFraction)) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(r%Minerals(i)%VolumeFraction))) RETURN
      IF (ANY(r%Minerals(i)%VolumeFraction<0.0_DP) .OR. ANY(r%Minerals(i)%VolumeFraction>1.0_DP)) RETURN
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE MeasureChanges(graph,x,y,s)
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    REAL(DP), INTENT(IN) :: x(:),y(:)
    TYPE(MultiphaseTimeStatistics), INTENT(INOUT) :: s
    INTEGER :: i,j,o,p,t,sg,nc
    p=graph%Layout%Isothermal%Pressure
    sg=graph%Layout%Isothermal%GasSaturation
    t=graph%Layout%Temperature
    nc=graph%Layout%Isothermal%nComponent
    s%GasSaturationChange=0.0_DP
    s%TemperatureChangeK=0.0_DP
    s%RelativePressureChange=0.0_DP
    s%LogComponentChange=0.0_DP
    DO i=1,graph%nCell
      o=(i-1)*graph%Layout%nEquation
      s%GasSaturationChange=MAX(s%GasSaturationChange,ABS(y(o+sg)-x(o+sg)))
      s%TemperatureChangeK=MAX(s%TemperatureChangeK,ABS(y(o+t)-x(o+t)))
      s%RelativePressureChange=MAX(s%RelativePressureChange,ABS(y(o+p)-x(o+p))/MAX(1.0_DP,ABS(x(o+p))))
      DO j=1,nc
        IF (j==p) CYCLE ! water component's unknown is pressure, not ln(C)
        s%LogComponentChange=MAX(s%LogComponentChange,ABS(y(o+j)-x(o+j)))
      END DO
    END DO
  END SUBROUTINE

  PURE LOGICAL FUNCTION ChangeAllowed(o,s) RESULT(ok)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    TYPE(MultiphaseTimeStatistics), INTENT(IN) :: s
    ok=.FALSE.
    IF (o%MaxGasSaturationChange>0.0_DP .AND. s%GasSaturationChange>o%MaxGasSaturationChange) RETURN
    IF (o%MaxTemperatureChangeK>0.0_DP .AND. s%TemperatureChangeK>o%MaxTemperatureChangeK) RETURN
    IF (o%MaxRelativePressureChange>0.0_DP .AND. s%RelativePressureChange>o%MaxRelativePressureChange) RETURN
    IF (o%MaxLogComponentChange>0.0_DP .AND. s%LogComponentChange>o%MaxLogComponentChange) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION FatalSolve(status,s) RESULT(fatal)
    INTEGER(I4B), INTENT(IN) :: status
    TYPE(MultiphaseGridSolveStatistics), INTENT(IN) :: s
    fatal=.TRUE.
    IF (status==GridSolveInvalid .OR. status==GridSolvePETScFailure) RETURN
    IF (s%LastNewtonStatus==MultiphaseNewtonInvalidInput .OR. &
         s%LastNewtonStatus==MultiphaseNewtonAllocationFailure) RETURN
    IF (s%LastAssemblyStatus==AssemblyInvalidInput .OR. s%LastAssemblyStatus==AssemblyUnsupported .OR. &
         s%LastAssemblyStatus==AssemblyAllocationFailure) RETURN
    IF (s%LastPETScStatus/=MultiphasePETScOK .AND. s%LastPETScStatus/=MultiphasePETScNotConverged .AND. &
         s%LastPETScStatus/=MultiphasePETScResidualFailure) RETURN
    fatal=.FALSE.
  END FUNCTION

  SUBROUTINE AdvanceMultiphaseTimeStep(g,state,clock,EventSec,options,newton,rowScale,columnScale, &
       lower,upper,maxCorrection,final,stats,ierr)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(MultiphaseClock), INTENT(INOUT) :: clock
    REAL(DP), INTENT(IN) :: EventSec
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: options
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: newton
    REAL(DP), INTENT(IN) :: rowScale(:),columnScale(:),lower(:),upper(:),maxCorrection(:)
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: final
    TYPE(MultiphaseTimeStatistics), INTENT(OUT) :: stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), ALLOCATABLE :: trialX(:)
    REAL(DP) :: remaining,dtSec,dtFloor,reduced,growth,newTime
    INTEGER :: n,neq,allocStatus,i

    ierr=TimeStepInvalid
    IF (.NOT.clock%Ready .OR. .NOT.state%Ready .OR. .NOT.state%Graph%Ready .OR. .NOT.state%Old%Ready) RETURN
    IF (.NOT.ValidOptions(options)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([EventSec,clock%TimeSec,clock%NextDtSec]))) RETURN
    IF (clock%TimeSec<0.0_DP .OR. EventSec<clock%TimeSec .OR. EventSec>1.0E100_DP .OR. clock%NextDtSec<=0.0_DP) RETURN
    IF (.NOT.ALLOCATED(state%X) .OR. .NOT.ALLOCATED(g%Cell)) RETURN
    n=state%Graph%nCell
    neq=state%Graph%Layout%nEquation
    IF (n<1 .OR. neq<1) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(g%Cell)/=n .OR. SIZE(state%X)/=n*neq) RETURN
    IF (ANY([SIZE(rowScale),SIZE(columnScale),SIZE(lower),SIZE(upper),SIZE(maxCorrection)]/=n*neq)) RETURN
    IF (state%Graph%Layout%Isothermal%Pressure<1 .OR. &
         state%Graph%Layout%Isothermal%Pressure>state%Graph%Layout%Isothermal%nComponent .OR. &
         state%Graph%Layout%Isothermal%nComponent>neq .OR. &
         state%Graph%Layout%Isothermal%GasSaturation<1 .OR. state%Graph%Layout%Isothermal%GasSaturation>neq .OR. &
         state%Graph%Layout%Temperature<1 .OR. state%Graph%Layout%Temperature>neq) RETURN
    IF (EventSec==clock%TimeSec) THEN
      ierr=TimeStepAtEvent
      stats%ReachedEvent=.TRUE.
      RETURN
    END IF
    remaining=EventSec-clock%TimeSec
    dtFloor=MIN(options%MinimumDtSec,remaining)
    dtSec=MIN(remaining,options%MaximumDtSec,MAX(dtFloor,clock%NextDtSec))
    ALLOCATE(trialX(SIZE(state%X)),STAT=allocStatus)
    IF (allocStatus/=0) THEN
      ierr=TimeStepFatal
      stats%LastRejection='cannot allocate trial state'
      RETURN
    END IF

    DO
      ! A sub-minimum event remainder is allowed exactly once. Do not
      ! retry below the ordinary floor to chase a failing output time.
      newTime=clock%TimeSec+dtSec
      IF (dtSec==remaining) newTime=EventSec
      IF (newTime<=clock%TimeSec) THEN
        ierr=TimeStepMinimum
        stats%LastRejection='timestep too small to advance floating-point clock'
        RETURN
      END IF
      trialX=state%X
      stats%Attempts=stats%Attempts+1
      stats%TriedDtSec=dtSec
      CALL SolveMultiphaseGrid(g,state%Graph,state%Old,trialX,dtSec,rowScale,columnScale, &
           lower,upper,maxCorrection,newton,final,stats%LastSolve,stats%LastGridStatus)
      IF (stats%LastGridStatus==GridSolveOK) THEN
        IF (.NOT.ValidTrial(g,state%Graph,final)) THEN
          stats%LastRejection='invalid returned inventory'
          ierr=TimeStepFatal
          EXIT
        END IF
        CALL MeasureChanges(state%Graph,state%X,trialX,stats)
        IF (ChangeAllowed(options,stats)) THEN
          ! Single acceptance point: no mutation of physical history above.
          DO i=1,n
            g%Cell(i)%Minerals%Mineral%OldVolumeFraction=final%Minerals(i)%VolumeFraction
          END DO
          state%X=trialX
          state%Old=final%Current
          clock%TimeSec=newTime
          clock%LastDtSec=dtSec
          clock%AcceptedSteps=clock%AcceptedSteps+1
          clock%RejectedAttempts=clock%RejectedAttempts+stats%RejectedAttempts
          growth=1.0_DP
          IF (stats%LastSolve%Newton%Iterations>=options%SlowIterations) THEN
            growth=options%ReductionFactor
          ELSE IF (stats%LastSolve%Newton%Iterations<=options%FastIterations .AND. stats%RejectedAttempts==0) THEN
            growth=options%GrowthFactor
          END IF
          clock%NextDtSec=MAX(options%MinimumDtSec,MIN(options%MaximumDtSec,dtSec*growth))
          stats%AcceptedDtSec=dtSec
          stats%ReachedEvent=(newTime==EventSec)
          ierr=TimeStepOK
          RETURN
        END IF
        stats%LastRejection='converged trial exceeds accepted-state change limit'
      ELSE
        stats%LastRejection='grid Newton/assembly solve failed'
        IF (FatalSolve(stats%LastGridStatus,stats%LastSolve)) THEN
          ierr=TimeStepFatal
          EXIT
        END IF
      END IF
      stats%RejectedAttempts=stats%RejectedAttempts+1
      IF (dtSec<=dtFloor) THEN
        ierr=TimeStepMinimum
        EXIT
      END IF
      IF (stats%RejectedAttempts>options%MaxRetries) THEN
        ierr=TimeStepRetryLimit
        EXIT
      END IF
      reduced=MAX(dtFloor,dtSec*options%ReductionFactor)
      IF (reduced>=dtSec) THEN
        ierr=TimeStepMinimum
        EXIT
      END IF
      dtSec=reduced
      final%Ready=.FALSE.
      final%Current%Ready=.FALSE.
    END DO
    ! Clock counters, material history and accepted state unchanged on failure.
    final%Ready=.FALSE.
    final%Current%Ready=.FALSE.
  END SUBROUTINE AdvanceMultiphaseTimeStep
END MODULE MultiphaseTimeStepper
