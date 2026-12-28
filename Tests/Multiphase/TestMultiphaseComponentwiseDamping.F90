PROGRAM TestMultiphaseComponentwiseDamping
  USE crunchtype, ONLY: DP,I4B
  USE SolveMultiphase
  IMPLICIT NONE
  TYPE(MultiphaseNewtonOptions) :: opts
  TYPE(MultiphaseNewtonStatistics) :: stats
  REAL(DP) :: x(2),firstTrial(2)
  REAL(DP), PARAMETER :: eps=1.0E-12_DP
  INTEGER(I4B) :: ierr
  INTEGER :: evaluations
  LOGICAL :: forceAscent,permitConvergence

  ! First row has a vanishing derivative at x=0, although its root is near 1.
  ! The exact first Newton correction is [1e12,1]; global cap 2 leaves
  ! alpha=2e-12, below the default minimum. The second row is well behaved.
  opts=MultiphaseNewtonOptions()
  forceAscent=.FALSE.
  permitConvergence=.TRUE.
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonLineSearchFailure,'default global cap still rejects')
  CALL require(evaluations==1 .AND. ALL(x==0.0_DP),'global failure rollback')

  opts%ComponentwiseDamping=.TRUE.
  opts%TraceNewton=.TRUE.
  opts%TraceBlockSize=2
  CALL solve()
  CALL require(ierr==MultiphaseNewtonOK,'componentwise clipped solve converges')
  CALL require(ALL(firstTrial==[2.0_DP,1.0_DP]),'only excessive correction clipped')
  CALL require(stats%RejectedTrials>=1,'backtracking still active')
  CALL require(ABS(x(1)**3+eps*x(1)-1.0_DP)<=opts%ResidualTolerance,'nonlinear root')
  CALL require(ABS(x(2)-1.0_DP)<=opts%ResidualTolerance,'second root')
  WRITE(*,*) 'Componentwise Newton iterations:',stats%Iterations,' backtracks:',stats%RejectedTrials

  ! Clipping is not guaranteed to produce descent. An ascent direction
  ! must fail and leave the caller's original state unchanged.
  opts%TraceNewton=.FALSE.
  forceAscent=.TRUE.
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonLineSearchFailure,'ascent direction rejected')
  CALL require(ALL(x==0.0_DP),'failed clipped solve rolls back')

  ! Algebraic convergence alone must not bypass the independent
  ! convergence callback used by the grid's physical balance safeguard.
  forceAscent=.FALSE.
  permitConvergence=.FALSE.
  x=0.0_DP
  CALL solve()
  CALL require(ierr/=MultiphaseNewtonOK,'physical convergence callback not bypassed')
  CALL require(ALL(x==0.0_DP),'failed physical convergence rolls back')
  WRITE(*,'(A)') 'PASS: unchanged global mode, independent clipping, merit line search, convergence callback and rollback.'

CONTAINS
  SUBROUTINE solve()
    evaluations=0
    firstTrial=0.0_DP
    CALL SolveMultiphaseNewton(x,[1.0_DP,1.0_DP],[1.0_DP,1.0_DP], &
         [-10.0_DP,-10.0_DP],[10.0_DP,10.0_DP],[2.0_DP,2.0_DP], &
         opts,residual,linear,stats,ierr,physical)
  END SUBROUTINE
  SUBROUTINE residual(v,r,status)
    REAL(DP), INTENT(IN) :: v(:)
    REAL(DP), INTENT(OUT) :: r(:)
    INTEGER(I4B), INTENT(OUT) :: status
    evaluations=evaluations+1
    IF (evaluations==2) firstTrial=v
    r=[v(1)**3+eps*v(1)-1.0_DP,v(2)-1.0_DP]
    status=0
  END SUBROUTINE
  SUBROUTINE linear(v,r,rs,cs,d,status)
    REAL(DP), INTENT(IN) :: v(:),r(:),rs(:),cs(:)
    REAL(DP), INTENT(OUT) :: d(:)
    INTEGER(I4B), INTENT(OUT) :: status
    d=[-r(1)/(3.0_DP*v(1)**2+eps),-r(2)]
    IF (forceAscent) d=-d
    status=0
  END SUBROUTINE
  LOGICAL FUNCTION physical()
    physical=permitConvergence
  END FUNCTION
  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label,' status=',ierr,' iterations=',stats%Iterations
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM
