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

MODULE MultiphaseApplication
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyResult
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions
  USE MultiphaseTimeStepper, ONLY: MultiphaseClock,MultiphaseTimeOptions
  USE MultiphaseDriver, ONLY: RunMultiphaseSimulation,MultiphaseForcingEvent, &
       MultiphaseDriverOptions,MultiphaseDriverReport,MultiphaseBalance,DriverOK
  USE MultiphaseOutput, ONLY: MultiphaseOutputMetadata,WriteMultiphaseSnapshot, &
       WriteMultiphaseProbeRows,MPOutputOK
  USE MultiphaseRestart, ONLY: MultiphaseRestartHistory,WriteMultiphaseRestart, &
       MergeMultiphaseRestartBalance,MPRestartOK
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

  PUBLIC :: RunMultiphaseApplication

CONTAINS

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

    CALL RunMultiphaseSimulation(g,state,clock,endSec,outputs,events,policy,newton, &
         rowScale,columnScale,lower,upper,maxCorrection,driverOptions,report,ierr,observe)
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
