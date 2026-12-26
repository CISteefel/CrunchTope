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

MODULE MultiphaseReaderCapture
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseLegacyInput, ONLY: LegacyConditionTable,LegacyInputDiagnostic, &
       CaptureParsedLegacyConditions,LegacyInputOK,LegacyInputInvalid,LegacyInputAllocation, &
       LegacyActivity,LegacyFreeSpecies
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! The application path needs the parsed CONDITION data after StartTope
  ! has deallocated its legacy temporary arrays. Preserve input targets
  ! independently of guesses, then let the new initializer solve them.
  ! No legacy global arrays are modified. This is not a fluid state.
  INTEGER(I4B), PARAMETER, PUBLIC :: ReaderCaptureIO=101

  TYPE, PUBLIC :: MultiphaseReaderData
    TYPE(LegacyConditionTable) :: Conditions
    CHARACTER(:), ALLOCATABLE :: ComponentName(:),ConditionName(:)
  END TYPE
  TYPE(MultiphaseReaderData), SAVE, PROTECTED, PUBLIC :: CapturedMultiphaseInput
  PUBLIC :: ResetMultiphaseReaderCapture,CaptureMultiphaseReaderInput,WriteMultiphaseReaderAudit

CONTAINS

  SUBROUTINE ResetMultiphaseReaderCapture()
    TYPE(MultiphaseReaderData) :: empty
    CapturedMultiphaseInput=empty
  END SUBROUTINE

  SUBROUTINE CaptureMultiphaseReaderInput(guess,ctot,kind,phase,inputUnits,gaspp,ph, &
       componentNames,conditionNames,unsupported,diagnostic,ierr)
    REAL(DP), INTENT(IN) :: guess(:,:),ctot(:,:),gaspp(:,:),ph(:)
    INTEGER(I4B), INTENT(IN) :: kind(:,:),inputUnits(:)
    CHARACTER(*), INTENT(IN) :: phase(:,:),componentNames(:),conditionNames(:)
    LOGICAL, INTENT(IN) :: unsupported
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseReaderData) :: work
    REAL(DP), ALLOCATABLE :: target(:,:)
    INTEGER :: nc,nco,i,j,ios

    ierr=LegacyInputInvalid
    diagnostic%FailedStage='reader capture dimensions'
    nc=SIZE(guess,1)
    nco=SIZE(guess,2)
    IF (nc<1 .OR. nco<1) RETURN
    IF (ANY(SHAPE(ctot)/=SHAPE(guess)) .OR. ANY(SHAPE(kind)/=SHAPE(guess)) .OR. &
        ANY(SHAPE(phase)/=SHAPE(guess)) .OR. ANY(SHAPE(gaspp)/=SHAPE(guess))) RETURN
    IF (SIZE(ph)/=nco .OR. SIZE(inputUnits)/=nco .OR. SIZE(componentNames)/=nc .OR. &
        SIZE(conditionNames)/=nco) RETURN

    ALLOCATE(target(nc,nco),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    target=0.0_DP
    ! read_concentration sets CTOT to the numeric value that precedes
    ! either "species" or "activity". GUESS is only the optional seed.
    ! read_pH instead records numeric pH in PH, with -500 as the sentinel
    ! used when H+ was specified directly. No logarithmic target is passed
    ! to the bridge: the H+ activity is dimensionless 10**(-pH).
    DO j=1,nco
      DO i=1,nc
        IF (kind(i,j)/=LegacyActivity .AND. kind(i,j)/=LegacyFreeSpecies) CYCLE
        diagnostic%Condition=j
        diagnostic%Component=i
        diagnostic%FailedStage='prescribed activity/free species target'
        IF (kind(i,j)==LegacyActivity .AND. &
            (TRIM(componentNames(i))=='H+' .OR. TRIM(componentNames(i))=='h+')) THEN
          IF (.NOT.IEEE_IS_FINITE(ph(j))) RETURN
          IF (ph(j)/=-500.0_DP) THEN
            IF (ABS(ph(j))>250.0_DP) RETURN
            target(i,j)=10.0_DP**(-ph(j))
            CYCLE
          END IF
        END IF
        target(i,j)=ctot(i,j)
      END DO
    END DO
    CALL CaptureParsedLegacyConditions(guess,ctot,kind,phase,inputUnits,target,gaspp, &
         unsupported,work%Conditions,diagnostic,ierr)
    IF (ierr/=LegacyInputOK) RETURN
    ALLOCATE(CHARACTER(LEN=LEN(componentNames)) :: work%ComponentName(nc),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    ALLOCATE(CHARACTER(LEN=LEN(conditionNames)) :: work%ConditionName(nco),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    work%ComponentName=componentNames
    work%ConditionName=conditionNames
    CapturedMultiphaseInput=work
  END SUBROUTINE

  SUBROUTINE WriteMultiphaseReaderAudit(path,ierr)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    INTEGER :: u,i,j,ios,cs
    ierr=LegacyInputInvalid
    IF (.NOT.CapturedMultiphaseInput%Conditions%Ready) RETURN
    ierr=ReaderCaptureIO
    OPEN(NEWUNIT=u,FILE=path,STATUS='NEW',ACTION='WRITE',FORM='FORMATTED',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'condition_index'//tab//'condition'//tab//'component_index'//tab//'component'//tab// &
         'constraint_kind'//tab//'guess'//tab//'target'//tab//'constraint_phase'
    IF (ios==0) THEN
      ASSOCIATE(s=>CapturedMultiphaseInput)
        DO j=1,SIZE(s%Conditions%Guess,2)
          DO i=1,SIZE(s%Conditions%Guess,1)
            WRITE(u,'(I0,A,A,A,I0,A,A,A,I0,A,ES25.16E3,A,ES25.16E3,A,A)',IOSTAT=ios) &
                 j,tab,TRIM(s%ConditionName(j)),tab,i,tab,TRIM(s%ComponentName(i)),tab, &
                 s%Conditions%Kind(i,j),tab,s%Conditions%Guess(i,j),tab,s%Conditions%Total(i,j),tab, &
                 TRIM(s%Conditions%Phase(i,j))
            IF (ios/=0) EXIT
          END DO
          IF (ios/=0) EXIT
        END DO
      END ASSOCIATE
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios==0 .AND. cs==0) ierr=LegacyInputOK
  END SUBROUTINE
END MODULE MultiphaseReaderCapture
