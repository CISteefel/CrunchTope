PROGRAM TestMultiphaseNewtonStagnation
  USE crunchtype, ONLY: DP,I4B
  USE SolveMultiphase
  IMPLICIT NONE
  TYPE(MultiphaseNewtonOptions) :: opts
  TYPE(MultiphaseNewtonStatistics) :: stats
  REAL(DP) :: x(1),directionFactor
  INTEGER(I4B) :: ierr

  ! R=x-1. Deliberately inexact but descent-producing corrections.
  ! 0.02% residual reduction per accepted iteration passes Armijo but
  ! is plainly insufficient over a ten-iteration rolling window.
  opts=MultiphaseNewtonOptions()
  directionFactor=2.0E-4_DP
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonIterationLimit .AND. stats%Iterations==50,'default ceiling unchanged')
  CALL require(stats%RejectedTrials==0 .AND. x(1)==0.0_DP,'default failed solve rollback')

  opts%StagnationWindow=10
  opts%StagnationMinReduction=0.01_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonStagnation,'stagnation recognized')
  CALL require(stats%Iterations==10 .AND. stats%LinearSolves==10,'early failure at complete window')
  CALL require(stats%RejectedTrials==0 .AND. x(1)==0.0_DP,'stagnation is rejection, not convergence')

  ! A long but productive solve must not hit an arbitrary 15-20 step limit.
  directionFactor=0.25_DP
  opts%ResidualTolerance=1.0E-5_DP
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonOK .AND. stats%Iterations>20,'productive long solve allowed')
  CALL require(ABS(x(1)-1.0_DP)<=opts%ResidualTolerance,'productive root')
  WRITE(*,'(A,I0)') 'Productive converged iterations: ',stats%Iterations

  ! Even if a window has insufficient reduction, a fully converged
  ! iteration is accepted BEFORE the stagnation test.
  opts%StagnationWindow=2
  opts%StagnationMinReduction=0.5_DP
  opts%ResidualTolerance=0.7_DP
  opts%TraceNewton=.TRUE.
  opts%TraceBlockSize=1
  directionFactor=0.2_DP
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonOK .AND. stats%Iterations==2,'convergence precedes stagnation guard')

  opts%StagnationWindow=1
  x=0.0_DP
  CALL solve()
  CALL require(ierr==MultiphaseNewtonInvalidInput .AND. x(1)==0.0_DP,'invalid window rejected')
  WRITE(*,'(A)') 'PASS: default behavior, stagnation rejection and rollback, productive long solve, and convergence priority.'

CONTAINS
  SUBROUTINE solve()
    CALL SolveMultiphaseNewton(x,[1.0_DP],[1.0_DP],[-10.0_DP],[10.0_DP],[10.0_DP], &
         opts,residual,linear,stats,ierr)
  END SUBROUTINE
  SUBROUTINE residual(v,r,status)
    REAL(DP), INTENT(IN) :: v(:)
    REAL(DP), INTENT(OUT) :: r(:)
    INTEGER(I4B), INTENT(OUT) :: status
    r=v-1.0_DP
    status=0
  END SUBROUTINE
  SUBROUTINE linear(v,r,rs,cs,d,status)
    REAL(DP), INTENT(IN) :: v(:),r(:),rs(:),cs(:)
    REAL(DP), INTENT(OUT) :: d(:)
    INTEGER(I4B), INTENT(OUT) :: status
    d=-directionFactor*r
    status=0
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
