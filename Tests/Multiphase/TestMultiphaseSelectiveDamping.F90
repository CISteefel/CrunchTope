PROGRAM TestMultiphaseSelectiveDamping
  USE crunchtype, ONLY: DP,I4B
  USE SolveMultiphase
  IMPLICIT NONE
  TYPE(MultiphaseNewtonOptions) :: opts
  TYPE(MultiphaseNewtonStatistics) :: stats
  REAL(DP) :: x(6),firstTrial(6),target(6)
  REAL(DP), PARAMETER :: eps=1.0E-12_DP
  INTEGER(I4B) :: ierr
  INTEGER :: evaluations
  LOGICAL :: forceAscent,permitConvergence

  ! Two cell blocks of three variables. The first log primary in each
  ! block has an almost vanishing derivative at x=0. Its raw corrections
  ! have opposite signs and magnitude 1e12. Other raw corrections are
  ! [4,2] and [-4,2], with all caps equal to 2.
  opts=MultiphaseNewtonOptions()
  forceAscent=.FALSE.
  permitConvergence=.TRUE.
  target=[1.0_DP,4.0_DP,2.0_DP,-1.0_DP,-4.0_DP,2.0_DP]
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonLineSearchFailure,'default global cap still rejects')
  CALL require(evaluations==1 .AND. ALL(x==0.0_DP),'default rollback')

  opts%SelectiveDampingSlot=1
  opts%DampingBlockSize=3
  opts%TraceNewton=.TRUE.
  opts%TraceBlockSize=3
  CALL solve()
  CALL require(ierr==MultiphaseNewtonOK,'hybrid method converges')
  ! Selected corrections first clipped to [+2,-2]. The remaining raw
  ! limiting correction is +/-4, so the global factor is 1/2 for ALL
  ! unknowns. Non-selected corrections preserve their ratios; this
  ! differs from clipping every variable individually.
  CALL require(ALL(firstTrial==[1.0_DP,2.0_DP,1.0_DP,-1.0_DP,-2.0_DP,1.0_DP]), &
       'selected slot clipped in both cells, other directions preserved')
  CALL checkRoot()

  ! With smaller non-selected corrections, the globally admissible
  ! clipped direction can overshoot. Merit backtracking must still run.
  target=[1.0_DP,1.0_DP,1.0_DP,-1.0_DP,-1.0_DP,1.0_DP]
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonOK,'hybrid line search converges')
  CALL require(ALL(firstTrial==[2.0_DP,1.0_DP,1.0_DP,-2.0_DP,-1.0_DP,1.0_DP]),'initial clipped trial')
  CALL require(stats%RejectedTrials>0,'overshoot rejected by merit check')
  CALL checkRoot()

  opts%TraceNewton=.FALSE.
  forceAscent=.TRUE.
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonLineSearchFailure,'non-descent direction rejected')
  CALL require(ALL(x==0.0_DP),'non-descent rollback')

  forceAscent=.FALSE.
  permitConvergence=.FALSE.
  CALL solve()
  CALL require(ierr/=MultiphaseNewtonOK .AND. ALL(x==0.0_DP),'physical acceptance cannot be bypassed')
  permitConvergence=.TRUE.

  opts%ComponentwiseDamping=.TRUE.
  CALL solve()
  CALL require(ierr==MultiphaseNewtonInvalidInput .AND. evaluations==0,'conflicting damping modes rejected')
  opts%ComponentwiseDamping=.FALSE.
  opts%DampingBlockSize=0
  CALL solve()
  CALL require(ierr==MultiphaseNewtonInvalidInput .AND. evaluations==0,'missing block size rejected')
  opts%DampingBlockSize=4
  CALL solve()
  CALL require(ierr==MultiphaseNewtonInvalidInput .AND. evaluations==0,'nonconforming block size rejected')
  opts%DampingBlockSize=3
  opts%SelectiveDampingSlot=4
  CALL solve()
  CALL require(ierr==MultiphaseNewtonInvalidInput .AND. evaluations==0,'out-of-block slot rejected')

  WRITE(*,'(A)') 'PASS: selective damping across cells, preserved other directions, global caps, line search, rollback and validation.'

CONTAINS
  SUBROUTINE solve()
    evaluations=0
    firstTrial=0.0_DP
    CALL SolveMultiphaseNewton(x,[1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP], &
         [1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP], &
         SPREAD(-10.0_DP,1,6),SPREAD(10.0_DP,1,6),SPREAD(2.0_DP,1,6), &
         opts,residual,linear,stats,ierr,physical)
  END SUBROUTINE
  SUBROUTINE residual(v,r,status)
    REAL(DP), INTENT(IN) :: v(:)
    REAL(DP), INTENT(OUT) :: r(:)
    INTEGER(I4B), INTENT(OUT) :: status
    evaluations=evaluations+1
    IF (evaluations==2) firstTrial=v
    r=v-target
    r(1)=v(1)**3+eps*v(1)-target(1)
    r(4)=v(4)**3+eps*v(4)-target(4)
    status=0
  END SUBROUTINE
  SUBROUTINE linear(v,r,rs,cs,d,status)
    REAL(DP), INTENT(IN) :: v(:),r(:),rs(:),cs(:)
    REAL(DP), INTENT(OUT) :: d(:)
    INTEGER(I4B), INTENT(OUT) :: status
    d=-r
    d(1)=-r(1)/(3.0_DP*v(1)**2+eps)
    d(4)=-r(4)/(3.0_DP*v(4)**2+eps)
    IF (forceAscent) d=-d
    status=0
  END SUBROUTINE
  LOGICAL FUNCTION physical()
    physical=permitConvergence
  END FUNCTION
  SUBROUTINE checkRoot()
    REAL(DP) :: r(6)
    INTEGER(I4B) :: code
    CALL residual(x,r,code)
    CALL require(MAXVAL(ABS(r))<=opts%ResidualTolerance,'converged residual')
  END SUBROUTINE
  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label,' status=',ierr,' iterations=',stats%Iterations
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM
