#include <petsc/finclude/petscksp.h>
PROGRAM TestMultiphasePCReuse
  USE crunchtype, ONLY: DP,I4B
  USE petscksp
  USE MultiphasePETSc
  IMPLICIT NONE
  TYPE(MultiphasePETScContext) :: ctx
  TYPE(MultiphasePETScStatistics) :: stats
  INTEGER(I4B) :: ierr
  INTEGER :: i,pass,npass
  REAL(DP) :: a(3),r(3),z(3),expected(3),rs(3),cs(3),block(1,1)
  CHARACTER(32) :: arg
  LOGICAL :: fallback,allow
  PetscErrorCode :: petscStatus
  pass=0
  CALL GET_COMMAND_ARGUMENT(1,arg)
  fallback=TRIM(arg)=='fallback'
  CALL PetscInitialize(petscStatus)
  CALL require(petscStatus==0,'PETSc init')
  CALL InitializeMultiphasePETSc(ctx,1_I4B,[1_I4B,2_I4B,3_I4B,4_I4B],[1_I4B,2_I4B,3_I4B],ierr)
  CALL require(ierr==MultiphasePETScOK,'context init')
  npass=7
  IF (fallback) npass=2
  DO pass=1,npass
    rs=1.0_DP
    cs=1.0_DP
    IF (pass==6) rs(1)=2.0_DP
    a=[2.0_DP,3.0_DP,4.0_DP]+REAL(pass-1,DP)*[0.1_DP,0.4_DP,0.9_DP]
    IF (fallback .AND. pass==2) a=[1.0_DP,8.0_DP,20.0_DP]
    expected=[0.3_DP,-0.7_DP,1.5_DP]
    r=-a*expected/rs
    CALL BeginMultiphasePETScAssembly(ctx,rs,cs,ierr)
    CALL require(ierr==MultiphasePETScOK,'begin')
    DO i=1,3
      block(1,1)=a(i)
      CALL AddMultiphasePETScBlock(ctx,INT(i,I4B),INT(i,I4B),block,ierr)
      CALL require(ierr==MultiphasePETScOK,'insert')
    END DO
    allow=pass/=7
    CALL SolveMultiphasePETScStep(ctx,r,z,stats,ierr,allowReuse=allow)
    CALL require(ierr==MultiphasePETScOK,'solve')
    CALL require(MAXVAL(ABS(z-expected))<1.0E-10_DP,'current matrix solution')
    CALL require(stats%TrueResidualNorm<1.0E-10_DP,'current matrix true residual')
    IF (fallback .AND. pass==2) THEN
      CALL require(stats%ReuseCalls==1 .AND. stats%FreshCalls==1,'failed reuse retries with fresh PC')
    ELSE IF (pass==2 .OR. pass==3 .OR. pass==5) THEN
      CALL require(stats%ReuseCalls==1 .AND. stats%FreshCalls==0,'reuse after successful fresh PC')
    ELSE
      CALL require(stats%FreshCalls==1 .AND. stats%ReuseCalls==0,'first/bounded/scale-change/disabled rebuild')
    END IF
  END DO
  CALL DestroyMultiphasePETSc(ctx,ierr)
  CALL require(ierr==MultiphasePETScOK,'destroy')
  CALL PetscFinalize(petscStatus)
  CALL require(petscStatus==0,'PETSc finalize')
  IF (fallback) THEN
    WRITE(*,*) 'PASS: failed reused PC retries with fresh PC on the unchanged current Jacobian.'
  ELSE
    WRITE(*,*) 'PASS: current Jacobian solve, bounded PC reuse, scale invalidation and disabled reference.'
  END IF
CONTAINS
  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label,' pass=',pass
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphasePCReuse
