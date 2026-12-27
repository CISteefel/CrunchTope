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

MODULE MultiphaseDriver
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyResult
  USE MultiphaseBoundaryConditions, ONLY: PrescribedMultiphaseBoundary,EvaluateMultiphaseBoundary,BoundaryOK
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions
  USE MultiphaseTimeStepper
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Main loop for an explicitly prepared, initialized multiphase grid.
  ! All input times are absolute seconds, including on continuation.
  ! The driver neither reads input files nor writes output files; the
  ! optional read-only observer is called at scheduled output times.
  ! Caller owns PETSc initialization/finalization and Newton scales.
  !
  ! Forcing events are piecewise constant. At time t, report the accepted
  ! state from the preceding interval, then apply new forcing for [t,next).
  ! During retries the forcing is held fixed. Events can replace rates,
  ! feed compositions, wall controls and initialized reservoir states.
  ! Topology/material/history may NOT be changed by a forcing event.
  ! A change affecting a pressure-reservoir face must be represented in
  ! the existing graph; switching topology requires a different driver.
  !
  ! The budget accounts for MOBILE totals on the original chemical
  ! component basis. Mineral/aqueous reaction transfer is a source/sink,
  ! not included again in storage. Energy storage includes rock + fluids.
  ! Signed exchange with the exterior is positive into the domain.
  ! Internal face fluxes cancel; never count them as external inputs.

  INTEGER(I4B), PARAMETER, PUBLIC :: DriverOK=0,DriverInvalid=1,DriverStepFailure=2, &
       DriverForcingFailure=3,DriverOutputFailure=4,DriverStepLimit=5,DriverBudgetFailure=6

  TYPE, PUBLIC :: MultiphaseCellForcingUpdate
    INTEGER(I4B) :: Cell=0
    REAL(DP), ALLOCATABLE :: ExternalComponent(:) ! mol/s; allocated = replace, zero vector = clear
    LOGICAL :: SetExternalPower=.FALSE.
    REAL(DP) :: ExternalPower=0.0_DP ! W
    TYPE(PrescribedMultiphaseBoundary), ALLOCATABLE :: Boundary(:) ! allocated = replace, size 0 = clear
  END TYPE

  TYPE, PUBLIC :: MultiphaseReservoirUpdate
    INTEGER(I4B) :: Reservoir=0
    REAL(DP), ALLOCATABLE :: X(:) ! complete initialized pressure/log/Sg/T block
  END TYPE

  TYPE, PUBLIC :: MultiphaseForcingEvent
    REAL(DP) :: TimeSec=0.0_DP
    TYPE(MultiphaseCellForcingUpdate), ALLOCATABLE :: Cell(:)
    TYPE(MultiphaseReservoirUpdate), ALLOCATABLE :: Reservoir(:)
  END TYPE

  TYPE, PUBLIC :: MultiphaseDriverOptions
    LOGICAL :: OutputInitial=.TRUE.
    INTEGER(I4B) :: MaxAcceptedSteps=1000000
    ! Reservoir updates must already satisfy chemical and phase closures.
    REAL(DP) :: ReservoirClosureTolerance=1.0E-8_DP
  END TYPE

  TYPE, PUBLIC :: MultiphaseBalance
    LOGICAL :: Ready=.FALSE.
    INTEGER(I4B) :: nComponent=0
    ! Vector entries 1:nComponent are moles; last is joules.
    ! Every entry is kept separate, including the H2O component.
    REAL(DP), ALLOCATABLE :: Initial(:),Current(:),Reaction(:),External(:),PhaseBoundary(:),Reservoir(:)
    REAL(DP), ALLOCATABLE :: Defect(:),Scale(:),RelativeDefect(:)
    ! Scale = sum of absolute initial cell storage + cumulative absolute
    ! transfers/exchanges (per cell or exterior face, before cancellation).
    ! RelativeDefect = ABS(Defect)/MAX(Scale,ABS(Current),1e-30).
  END TYPE

  TYPE, PUBLIC :: MultiphaseDriverReport
    LOGICAL :: Completed=.FALSE.
    REAL(DP) :: StartSec=0.0_DP,EndSec=0.0_DP,LastAcceptedSec=0.0_DP
    INTEGER(I4B) :: AcceptedSteps=0,RejectedAttempts=0,OutputEvents=0,ForcingEvents=0
    INTEGER(I4B) :: LastTimeStepStatus=0,CallbackStatus=0,FailedEvent=0,FailedCell=0,FailedReservoir=0
    CHARACTER(128) :: Message=''
    TYPE(MultiphaseTimeStatistics) :: LastStep
    TYPE(MultiphaseBalance) :: Balance
  END TYPE

  ABSTRACT INTERFACE
    SUBROUTINE MultiphaseOutputObserver(g,state,clock,report,acceptedStep,ierr)
      IMPORT MultiphaseGrid,MultiphaseInitialState,MultiphaseClock,MultiphaseDriverReport,MultiphaseAssemblyResult,I4B
      TYPE(MultiphaseGrid), INTENT(IN) :: g
      TYPE(MultiphaseInitialState), INTENT(IN) :: state
      TYPE(MultiphaseClock), INTENT(IN) :: clock
      TYPE(MultiphaseDriverReport), INTENT(IN) :: report
      ! Last accepted residual/flux/reaction rates. Not ready at the
      ! initial snapshot of this invocation; never expose a failed trial.
      TYPE(MultiphaseAssemblyResult), INTENT(IN) :: acceptedStep
      INTEGER(I4B), INTENT(OUT) :: ierr ! zero = success
    END SUBROUTINE
  END INTERFACE

  PUBLIC :: RunMultiphaseSimulation,MultiphaseOutputObserver

CONTAINS

  PURE LOGICAL FUNCTION FiniteRange(a) RESULT(ok)
    REAL(DP), INTENT(IN) :: a(:)
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE(a))) RETURN
    IF (ANY(ABS(a)>1.0E100_DP)) RETURN
    ok=.TRUE.
  END FUNCTION

  LOGICAL FUNCTION ValidateRun(g,state,clock,endSec,outputs,events,options) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseClock), INTENT(IN) :: clock
    REAL(DP), INTENT(IN) :: endSec,outputs(:)
    TYPE(MultiphaseForcingEvent), INTENT(IN) :: events(:)
    TYPE(MultiphaseDriverOptions), INTENT(IN) :: options
    INTEGER :: n,nc,nr,neq,i,j,last,k
    ok=.FALSE.
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready .OR. .NOT.state%Old%Ready .OR. .NOT.clock%Ready) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face) .OR. .NOT.ALLOCATED(state%X)) RETURN
    IF (.NOT.ALLOCATED(state%Old%Mobile) .OR. .NOT.ALLOCATED(state%Old%Energy)) RETURN
    n=state%Graph%nCell
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    IF (n<1 .OR. nc<1 .OR. neq<nc+1) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(g%Cell)/=n .OR. SIZE(g%Face)/=state%Graph%nFace .OR. SIZE(state%X)/=n*neq) RETURN
    IF (SIZE(state%Old%Energy)/=n .OR. ANY(SHAPE(state%Old%Mobile)/=[nc,n])) RETURN
    IF (.NOT.FiniteRange(g%Cell%Volume)) RETURN
    IF (ANY(g%Cell%Volume<=0.0_DP) .OR. ANY(g%Cell%Volume>1.0E90_DP)) RETURN
    ! Accepted storage is finite; use a broad upper bound to protect
    ! the extensive-budget products, not as a constitutive constraint.
    IF (.NOT.FiniteRange(state%Old%Energy)) RETURN
    DO i=1,n
      IF (.NOT.FiniteRange(state%Old%Mobile(:,i))) RETURN
    END DO
    IF (.NOT.FiniteRange([clock%TimeSec,clock%NextDtSec,endSec,options%ReservoirClosureTolerance])) RETURN
    IF (clock%TimeSec<0.0_DP .OR. clock%NextDtSec<=0.0_DP .OR. endSec<clock%TimeSec) RETURN
    IF (options%MaxAcceptedSteps<1 .OR. options%ReservoirClosureTolerance<=0.0_DP) RETURN
    IF (.NOT.FiniteRange(outputs)) RETURN
    IF (ANY(outputs<clock%TimeSec) .OR. ANY(outputs>endSec)) RETURN
    DO i=2,SIZE(outputs)
      IF (outputs(i)<=outputs(i-1)) RETURN
    END DO
    nr=0
    IF (ALLOCATED(g%Reservoir)) nr=SIZE(g%Reservoir)
    DO i=1,SIZE(events)
      IF (.NOT.FiniteRange([events(i)%TimeSec])) RETURN
      IF (events(i)%TimeSec<clock%TimeSec .OR. events(i)%TimeSec>=endSec) RETURN
      IF (i>1) THEN
        IF (events(i)%TimeSec<=events(i-1)%TimeSec) RETURN
      END IF
      ! Records in an event must be sorted by strictly increasing index,
      ! so an update never touches a cell or reservoir twice.
      last=0
      IF (ALLOCATED(events(i)%Cell)) THEN
        DO j=1,SIZE(events(i)%Cell)
          ASSOCIATE(u=>events(i)%Cell(j))
            k=u%Cell
            IF (k<=last .OR. k>n) RETURN
            last=k
            IF (ALLOCATED(u%ExternalComponent)) THEN
              IF (SIZE(u%ExternalComponent)/=nc) RETURN
              IF (.NOT.FiniteRange(u%ExternalComponent)) RETURN
            END IF
            IF (u%SetExternalPower) THEN
              IF (.NOT.FiniteRange([u%ExternalPower])) RETURN
            END IF
          END ASSOCIATE
        END DO
      END IF
      last=0
      IF (ALLOCATED(events(i)%Reservoir)) THEN
        DO j=1,SIZE(events(i)%Reservoir)
          ASSOCIATE(u=>events(i)%Reservoir(j))
            k=u%Reservoir
            IF (k<=last .OR. k>nr) RETURN
            last=k
            IF (.NOT.ALLOCATED(u%X)) RETURN
            IF (SIZE(u%X)/=neq) RETURN
            IF (.NOT.FiniteRange(u%X)) RETURN
          END ASSOCIATE
        END DO
      END IF
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE ApplyEvent(g,state,event,tol,report,ierr)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseForcingEvent), INTENT(IN) :: event
    REAL(DP), INTENT(IN) :: tol
    TYPE(MultiphaseDriverReport), INTENT(INOUT) :: report
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryResult) :: c
    INTEGER :: j,k,b,off,nc,neq
    INTEGER(I4B) :: code
    REAL(DP) :: power,rate(state%Graph%Layout%Isothermal%nComponent)
    REAL(DP) :: dr(state%Graph%Layout%Isothermal%nComponent,state%Graph%Layout%nEquation)
    REAL(DP) :: dh(state%Graph%Layout%nEquation)
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    ierr=DriverForcingFailure
    report%FailedCell=0
    report%FailedReservoir=0
    ! Physically validate every replacement before applying any. These
    ! checks do not modify accepted state or grid. In particular, do not
    ! start a prescribed extraction of a currently absent phase.
    IF (ALLOCATED(event%Cell)) THEN
      DO j=1,SIZE(event%Cell)
        IF (.NOT.ALLOCATED(event%Cell(j)%Boundary)) CYCLE
        k=event%Cell(j)%Cell
        off=(k-1)*neq
        report%FailedCell=k
        CALL EvaluateCellChemistry(g%Cell(k)%Chemistry,state%X(off+1:off+neq),c,code)
        IF (code/=CellChemistryOK) THEN
          report%CallbackStatus=code
          report%Message='forcing event: cell chemistry evaluation failed'
          RETURN
        END IF
        DO b=1,SIZE(event%Cell(j)%Boundary)
          CALL EvaluateMultiphaseBoundary(event%Cell(j)%Boundary(b),c,.FALSE.,rate,power,dr,dh,code, &
               g%Cell(k)%Chemistry,g%Diffusion,g%LiquidDiffusionHRef,g%LiquidDiffusionCp,g%LiquidDiffusionTRef)
          IF (code/=BoundaryOK) THEN
            report%CallbackStatus=code
            report%Message='forcing event: prescribed boundary is invalid or phase unavailable'
            RETURN
          END IF
        END DO
      END DO
    END IF
    report%FailedCell=0
    IF (ALLOCATED(event%Reservoir)) THEN
      DO j=1,SIZE(event%Reservoir)
        k=event%Reservoir(j)%Reservoir
        report%FailedReservoir=k
        CALL EvaluateCellChemistry(g%Reservoir(k)%Chemistry,event%Reservoir(j)%X,c,code)
        IF (code/=CellChemistryOK) THEN
          report%CallbackStatus=code
          report%Message='forcing event: reservoir chemistry failed'
          RETURN
        END IF
        IF (MAXVAL(ABS(c%Closure%Residual))>tol .OR. ABS(c%Phase%ConstraintResidual)>tol) THEN
          report%Message='forcing event: reservoir state does not satisfy closures'
          RETURN
        END IF
      END DO
    END IF
    report%FailedReservoir=0
    IF (ALLOCATED(event%Cell)) THEN
      DO j=1,SIZE(event%Cell)
        ASSOCIATE(u=>event%Cell(j))
          k=u%Cell
          IF (ALLOCATED(u%ExternalComponent)) g%Cell(k)%ExternalComponent=u%ExternalComponent
          IF (u%SetExternalPower) g%Cell(k)%ExternalPower=u%ExternalPower
          IF (ALLOCATED(u%Boundary)) g%Cell(k)%Boundary=u%Boundary
        END ASSOCIATE
      END DO
    END IF
    IF (ALLOCATED(event%Reservoir)) THEN
      DO j=1,SIZE(event%Reservoir)
        k=event%Reservoir(j)%Reservoir
        g%Reservoir(k)%X=event%Reservoir(j)%X
      END DO
    END IF
    report%ForcingEvents=report%ForcingEvents+1
    ierr=DriverOK
  END SUBROUTINE

  SUBROUTINE InitializeBalance(g,state,b,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseBalance), INTENT(OUT) :: b
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,i,stat
    n=state%Graph%Layout%Isothermal%nComponent+1
    b%nComponent=n-1
    ierr=DriverBudgetFailure
    ALLOCATE(b%Initial(n),b%Current(n),b%Reaction(n),b%External(n),b%PhaseBoundary(n),b%Reservoir(n), &
         b%Defect(n),b%Scale(n),b%RelativeDefect(n),STAT=stat)
    IF (stat/=0) RETURN
    b%Initial=0.0_DP
    b%Scale=0.0_DP
    DO i=1,SIZE(g%Cell)
      b%Initial=b%Initial+g%Cell(i)%Volume*[state%Old%Mobile(:,i),state%Old%Energy(i)]
      b%Scale=b%Scale+g%Cell(i)%Volume*ABS([state%Old%Mobile(:,i),state%Old%Energy(i)])
    END DO
    b%Current=b%Initial
    b%Reaction=0.0_DP
    b%External=0.0_DP
    b%PhaseBoundary=0.0_DP
    b%Reservoir=0.0_DP
    b%Defect=0.0_DP
    b%RelativeDefect=0.0_DP
    b%Ready=.TRUE.
    ierr=DriverOK
  END SUBROUTINE

  SUBROUTINE AccumulateBalance(g,state,r,dt,b,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: dt
    TYPE(MultiphaseBalance), INTENT(INOUT) :: b
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseBalance) :: work
    INTEGER :: i,f,nc
    REAL(DP) :: v(b%nComponent+1)
    ierr=DriverBudgetFailure
    IF (.NOT.b%Ready .OR. .NOT.r%Ready) RETURN
    nc=b%nComponent
    work=b
    work%Current=0.0_DP
    DO i=1,SIZE(g%Cell)
      IF (.NOT.FiniteRange([state%Old%Mobile(:,i),state%Old%Energy(i)])) RETURN
      IF (.NOT.FiniteRange([r%Transfer(:,i),r%ReactionHeat(i)])) RETURN
      IF (.NOT.FiniteRange([r%BoundaryComponent(:,i),r%BoundaryPower(i)])) RETURN
      work%Current=work%Current+g%Cell(i)%Volume*[state%Old%Mobile(:,i),state%Old%Energy(i)]
      v=(g%Cell(i)%Volume*dt)*[r%Transfer(:,i),r%ReactionHeat(i)]
      work%Reaction=work%Reaction+v
      work%Scale=work%Scale+ABS(v)
      v=0.0_DP
      v(nc+1)=g%Cell(i)%ExternalPower
      IF (ALLOCATED(g%Cell(i)%ExternalComponent)) v(:nc)=g%Cell(i)%ExternalComponent
      IF (.NOT.FiniteRange(v)) RETURN
      v=dt*v
      work%External=work%External+v
      work%Scale=work%Scale+ABS(v)
      v=dt*[r%BoundaryComponent(:,i),r%BoundaryPower(i)]
      work%PhaseBoundary=work%PhaseBoundary+v
      work%Scale=work%Scale+ABS(v)
    END DO
    DO f=1,SIZE(g%Face)
      IF (g%Face(f)%Right/=0) CYCLE
      IF (.NOT.FiniteRange([r%FaceComponent(:,f),r%FaceEnergy(f)])) RETURN
      ! Assembly's reservoir face rates are outward from the left cell.
      v=-dt*[r%FaceComponent(:,f),r%FaceEnergy(f)]
      work%Reservoir=work%Reservoir+v
      work%Scale=work%Scale+ABS(v)
    END DO
    work%Defect=work%Current-work%Initial-work%Reaction-work%External-work%PhaseBoundary-work%Reservoir
    work%RelativeDefect=ABS(work%Defect)/MAX(work%Scale,ABS(work%Current),1.0E-30_DP)
    b=work
    ierr=DriverOK
  END SUBROUTINE

  SUBROUTINE RunMultiphaseSimulation(g,state,clock,EndSec,OutputTimes,events,policy,newton, &
       rowScale,columnScale,lower,upper,maxCorrection,options,report,ierr,observer)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(MultiphaseClock), INTENT(INOUT) :: clock
    REAL(DP), INTENT(IN) :: EndSec,OutputTimes(:)
    TYPE(MultiphaseForcingEvent), INTENT(IN) :: events(:)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: policy
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: newton
    REAL(DP), INTENT(IN) :: rowScale(:),columnScale(:),lower(:),upper(:),maxCorrection(:)
    TYPE(MultiphaseDriverOptions), INTENT(IN) :: options
    TYPE(MultiphaseDriverReport), INTENT(OUT) :: report
    INTEGER(I4B), INTENT(OUT) :: ierr
    PROCEDURE(MultiphaseOutputObserver), OPTIONAL :: observer
    TYPE(MultiphaseAssemblyResult) :: final
    TYPE(MultiphaseClock) :: checkedClock
    REAL(DP) :: nextEvent
    INTEGER :: nextOutput,nextForcing,n
    INTEGER(I4B) :: code
    LOGICAL :: writeOutput,preserveProposal

    ierr=DriverInvalid
    report%Message='invalid initialized grid, clock, output schedule or forcing schedule'
    IF (.NOT.ValidateRun(g,state,clock,EndSec,OutputTimes,events,options)) RETURN
    n=SIZE(state%X)
    report%Message='invalid Newton control vectors or time policy'
    IF (ANY([SIZE(rowScale),SIZE(columnScale),SIZE(lower),SIZE(upper),SIZE(maxCorrection)]/=n)) RETURN
    IF (.NOT.FiniteRange(rowScale) .OR. .NOT.FiniteRange(columnScale) .OR. .NOT.FiniteRange(maxCorrection) .OR. &
         .NOT.FiniteRange(lower) .OR. .NOT.FiniteRange(upper)) RETURN
    IF (ANY(rowScale<1.0E-100_DP) .OR. ANY(columnScale<1.0E-100_DP) .OR. ANY(maxCorrection<1.0E-100_DP)) RETURN
    IF (.NOT.FiniteRange(state%X)) RETURN
    IF (ANY(lower>upper) .OR. ANY(state%X<lower) .OR. ANY(state%X>upper)) RETURN
    CALL InitializeMultiphaseClock(clock%TimeSec,policy,checkedClock,code)
    IF (code/=TimeStepOK) RETURN
    report%StartSec=clock%TimeSec
    report%EndSec=EndSec
    report%LastAcceptedSec=clock%TimeSec
    CALL InitializeBalance(g,state,report%Balance,ierr)
    IF (ierr/=DriverOK) THEN
      report%Message='failed to initialize budget'
      RETURN
    END IF
    nextOutput=1
    nextForcing=1
    DO
      ! Handle all events at the accepted time, only once each. Output
      ! at the end time is automatic, even when not listed explicitly.
      writeOutput=(clock%TimeSec==report%StartSec .AND. options%OutputInitial) .OR. clock%TimeSec==EndSec
      IF (nextOutput<=SIZE(OutputTimes)) THEN
        IF (clock%TimeSec==OutputTimes(nextOutput)) THEN
          writeOutput=.TRUE.
          nextOutput=nextOutput+1
        END IF
      END IF
      IF (writeOutput) THEN
        IF (PRESENT(observer)) THEN
          CALL observer(g,state,clock,report,final,code)
          IF (code/=0) THEN
            report%CallbackStatus=code
            report%Message='output observer failed at accepted time'
            ierr=DriverOutputFailure
            RETURN
          END IF
        END IF
        report%OutputEvents=report%OutputEvents+1
      END IF
      IF (clock%TimeSec==EndSec) EXIT
      IF (report%AcceptedSteps>=options%MaxAcceptedSteps) THEN
        report%Message='maximum accepted-step count reached before final time'
        ierr=DriverStepLimit
        RETURN
      END IF
      IF (nextForcing<=SIZE(events)) THEN
        IF (clock%TimeSec==events(nextForcing)%TimeSec) THEN
          CALL ApplyEvent(g,state,events(nextForcing),options%ReservoirClosureTolerance,report,ierr)
          IF (ierr/=DriverOK) THEN
            report%FailedEvent=nextForcing
            RETURN
          END IF
          ! Curvature across a discontinuous boundary/rate change is not
          ! a smooth temporal error estimate. Bootstrap on the new forcing.
          IF (TemporalControlsEnabled(policy)) THEN
            CALL ResetTemporalHistory(clock)
            clock%NextDtSec=MIN(clock%NextDtSec,policy%InitialDtSec)
          END IF
          nextForcing=nextForcing+1
        END IF
      END IF
      nextEvent=EndSec
      IF (nextOutput<=SIZE(OutputTimes)) nextEvent=MIN(nextEvent,OutputTimes(nextOutput))
      preserveProposal=.TRUE.
      IF (nextForcing<=SIZE(events)) THEN
        ! An output/end-time clip may be recovered; a forcing change is
        ! a physical discontinuity, even when coincident with an output.
        IF (events(nextForcing)%TimeSec<=nextEvent) preserveProposal=.FALSE.
        nextEvent=MIN(nextEvent,events(nextForcing)%TimeSec)
      END IF
      IF (nextEvent<=clock%TimeSec) THEN
        report%Message='event scheduler did not advance'
        ierr=DriverInvalid
        RETURN
      END IF
      CALL AdvanceMultiphaseTimeStep(g,state,clock,nextEvent,policy,newton,rowScale,columnScale, &
           lower,upper,maxCorrection,final,report%LastStep,report%LastTimeStepStatus, &
           PreserveEventProposal=preserveProposal)
      report%RejectedAttempts=report%RejectedAttempts+report%LastStep%RejectedAttempts
      IF (report%LastTimeStepStatus/=TimeStepOK) THEN
        report%Message='timestep failed; last accepted state retained: '//TRIM(report%LastStep%LastRejection)
        ierr=DriverStepFailure
        RETURN
      END IF
      report%AcceptedSteps=report%AcceptedSteps+1
      report%LastAcceptedSec=clock%TimeSec
      CALL AccumulateBalance(g,state,final,clock%LastDtSec,report%Balance,ierr)
      IF (ierr/=DriverOK) THEN
        ! The physical step already committed. The ledger is not valid for
        ! this time; report the accepted state and stop, do not replay it.
        report%Balance%Ready=.FALSE.
        report%Message='accepted step completed but cumulative budget update failed'
        RETURN
      END IF
    END DO
    report%Completed=.TRUE.
    report%Message='multiphase simulation successfully completed'
    ierr=DriverOK
  END SUBROUTINE
END MODULE MultiphaseDriver
