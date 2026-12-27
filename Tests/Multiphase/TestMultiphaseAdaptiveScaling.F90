! Regression for stale residual scales and independent integrated balance.
! The first case uses a manufactured scalar accumulation equation but the
! SAME block scale builder and Newton convergence hook as the grid solver.
PROGRAM TestMultiphaseAdaptiveScaling
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyGraph,MultiphaseAssemblyResult, &
       MultiphaseAcceptedInventory,AssemblyOK
  USE MultiphaseGridSolver, ONLY: BuildAttemptRowScale,CheckGridStepBalance,BuildAttemptRoundoff
  USE SolveMultiphase
  IMPLICIT NONE
  TYPE(MultiphaseGrid) :: g
  TYPE(MultiphaseAssemblyGraph) :: graph
  TYPE(MultiphaseAssemblyResult) :: r
  TYPE(MultiphaseAcceptedInventory) :: old
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseNewtonStatistics) :: stats
  REAL(DP), PARAMETER :: dt0=3.1536E-7_DP,dt1=315.36_DP,rate=0.01_DP,tol=1.0E-6_DP
  REAL(DP) :: dt,scale0(5),scale1(5),x(1),worst
  REAL(DP) :: thermalX(5),thermalAllowance(5),oldAllowance,defect,allowed,round
  REAL(DP), PARAMETER :: capacity=3.0E6_DP,Tref=298.15_DP
  INTEGER(I4B) :: code,cell,quantity
  LOGICAL :: ok

  graph%Ready=.TRUE.
  graph%nCell=1
  graph%nBlock=1
  graph%Layout%nEquation=5
  graph%Layout%Isothermal%nComponent=1
  graph%RowPointer=[1,2]
  graph%ColumnCell=[1]
  ALLOCATE(g%Cell(1),g%Face(0),r%Block(5,5,1))
  g%Cell(1)%Volume=1.0_DP
  ALLOCATE(g%Cell(1)%ExternalComponent(1))
  g%Cell(1)%ExternalComponent=rate
  r%Ready=.TRUE.
  r%HasJacobian=.TRUE.
  old%Ready=.TRUE.
  old%Mobile=RESHAPE([1.0_DP],[1,1])
  old%Energy=[0.0_DP]
  r%Current=old
  ALLOCATE(r%Transfer(1,1),r%ReactionHeat(1),r%BoundaryComponent(1,1),r%BoundaryPower(1))
  ALLOCATE(r%FaceComponent(1,0),r%FaceEnergy(0))
  r%Transfer=0.0_DP
  r%ReactionHeat=0.0_DP
  r%BoundaryComponent=0.0_DP
  r%BoundaryPower=0.0_DP
  r%Block=0.0_DP
  r%Block(1,1,1)=1.0_DP/dt0
  r%Block(2,2,1)=1.0_DP
  r%Block(3,3,1)=1.0_DP
  r%Block(4,4,1)=1.0_DP
  r%Block(5,5,1)=1.0_DP/dt0
  CALL BuildAttemptRowScale(graph,r,[1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP],scale0,code)
  CALL require(code==AssemblyOK,'initial scale')
  r%Block(1,1,1)=1.0_DP/dt1
  r%Block(5,5,1)=1.0_DP/dt1
  CALL BuildAttemptRowScale(graph,r,[1.0_DP,1.0_DP,1.0_DP,1.0_DP,1.0_DP],scale1,code)
  CALL require(code==AssemblyOK,'large-step scale')
  CALL require(ABS(scale0(1)/scale1(1)/1.0E9_DP-1.0_DP)<1.0E-14_DP,'nine-order growth')
  CALL require(ALL(scale1(2:4)==scale0(2:4)),'algebraic scales independent of dt')

  dt=dt1
  options%ResidualTolerance=1.0E-8_DP
  x=1.0_DP
  CALL SolveMultiphaseNewton(x,scale0(1:1),[1.0_DP],[0.0_DP],[100.0_DP],[100.0_DP], &
       options,residual,linear,stats,code)
  CALL require(code==MultiphaseNewtonOK .AND. stats%Iterations==0,'reproduce false convergence')
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(.NOT.ok .AND. quantity==1 .AND. worst>1000.0_DP,'stale state fails independent balance')
  PRINT '(A,ES12.4)','Stale scale false success, balance error/allowance = ',worst

  x=1.0_DP
  CALL SolveMultiphaseNewton(x,scale0(1:1),[1.0_DP],[0.0_DP],[100.0_DP],[100.0_DP], &
       options,residual,linear,stats,code,physical)
  CALL require(code==MultiphaseNewtonOK .AND. stats%Iterations>0,'physical guard prevents zero-iteration false success')
  CALL require(ABS(x(1)-(1.0_DP+rate*dt))<1.0E-12_DP,'physical guard corrected state')

  x=1.0_DP
  CALL SolveMultiphaseNewton(x,scale1(1:1),[1.0_DP],[0.0_DP],[100.0_DP],[100.0_DP], &
       options,residual,linear,stats,code,physical)
  CALL require(code==MultiphaseNewtonOK .AND. stats%Iterations>0,'adaptive scale solve')
  CALL require(ABS(x(1)-(1.0_DP+rate*dt))<1.0E-12_DP,'adaptive scale recovers exact inventory')
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(ok,'conserved final state')
  PRINT '(A,ES12.4)','Adaptive scale corrected inventory, balance error/allowance = ',worst

  ! If the independent check cannot be satisfied, the generic Newton
  ! driver must return failure and retain its caller's original state.
  x=1.0_DP
  CALL SolveMultiphaseNewton(x,scale1(1:1),[1.0_DP],[0.0_DP],[100.0_DP],[100.0_DP], &
       options,residual,linear,stats,code,never_converged)
  CALL require(code/=MultiphaseNewtonOK .AND. x(1)==1.0_DP,'guard failure rolls back state')

  ! Genuine stationary state still converges without a linear solve.
  g%Cell(1)%ExternalComponent=0.0_DP
  x=1.0_DP
  CALL SolveMultiphaseNewton(x,scale1(1:1),[1.0_DP],[0.0_DP],[100.0_DP],[100.0_DP], &
       options,residual,linear,stats,code,physical)
  CALL require(code==MultiphaseNewtonOK .AND. stats%Iterations==0,'true steady zero-iteration acceptance')

  ! Near a sensible-energy reference, U=0 does NOT mean that U is
  ! representable to an absolute error of 1e-10 J. An update in T of
  ! less than one spacing cannot be represented even if Newton solves
  ! the scaled linear system exactly. Keep the physical guard, but
  ! include the precision of the unknowns through the fresh Jacobian.
  thermalX=[1.0_DP,0.0_DP,0.0_DP,0.0_DP,Tref]
  dt=1.0E-12_DP
  r%Current=old
  g%Cell(1)%ExternalPower=1000.0_DP
  r%Block(1,1,1)=1.0_DP/dt
  r%Block(5,5,1)=capacity/dt
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(.NOT.ok .AND. quantity==2,'old energy roundoff floor rejects a sub-ulp temperature change')
  CALL BuildAttemptRoundoff(graph,r,thermalX,dt,thermalAllowance,code)
  CALL require(code==AssemblyOK .AND. thermalAllowance(5)>0.0_DP,'build small-step energy uncertainty')
  oldAllowance=thermalAllowance(5)
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity, &
       thermalAllowance,defect,allowed,round)
  CALL require(ok .AND. defect<=allowed,'unrepresentable energy update permitted')
  PRINT '(A,3ES12.4)','Thermal sub-ulp defect, allowed, roundoff (J): ',defect,allowed,round

  ! With a much larger dt, the same storage derivative has a 1/dt
  ! factor. Integrated representability allowance must not grow with
  ! dt. Real missing energy and chemical mass must still be rejected.
  dt=dt1
  r%Block(1,1,1)=1.0_DP/dt
  r%Block(5,5,1)=capacity/dt
  CALL BuildAttemptRoundoff(graph,r,thermalX,dt,thermalAllowance,code)
  CALL require(code==AssemblyOK,'build large-step energy uncertainty')
  CALL require(ABS(thermalAllowance(5)/oldAllowance-1.0_DP)<1.0E-14_DP,'thermal roundoff independent of dt')
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity,thermalAllowance)
  CALL require(.NOT.ok .AND. quantity==2,'resolvable missing energy rejected at large dt')
  g%Cell(1)%ExternalPower=0.0_DP
  g%Cell(1)%ExternalComponent=rate
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity,thermalAllowance)
  CALL require(.NOT.ok .AND. quantity==1,'large-step missing mass still rejected')
  PRINT '(A)','PASS: roundoff-aware thermal balance without relaxing resolvable mass or energy.'

  ! Two-cell closed grid: global change alone would miss the canceled
  ! local defects produced by freezing both cells with a nonzero face flux.
  DEALLOCATE(g%Cell,g%Face,r%Transfer,r%ReactionHeat,r%BoundaryComponent,r%BoundaryPower, &
       r%FaceComponent,r%FaceEnergy)
  graph%nCell=2
  ALLOCATE(g%Cell(2),g%Face(2))
  g%Cell(1)%Volume=1.0_DP
  g%Cell(2)%Volume=2.0_DP
  g%Face(1)%Left=1
  g%Face(1)%Right=2
  g%Face(2)%Left=2
  g%Face(2)%Right=0
  old%Mobile=RESHAPE([-2.0_DP,1.0_DP],[1,2])
  old%Energy=[10.0_DP,20.0_DP]
  r%Current=old
  ALLOCATE(r%Transfer(1,2),r%ReactionHeat(2),r%BoundaryComponent(1,2),r%BoundaryPower(2))
  ALLOCATE(r%FaceComponent(1,2),r%FaceEnergy(2))
  r%Transfer=0.0_DP
  r%ReactionHeat=0.0_DP
  r%BoundaryComponent=0.0_DP
  r%BoundaryPower=0.0_DP
  r%FaceComponent(1,:)=[0.5_DP,0.0_DP]
  r%FaceEnergy=[2.0_DP,0.0_DP]
  dt=1.0_DP
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(.NOT.ok .AND. cell>0,'local cancellation caught')
  r%Current%Mobile(1,:)=[-2.5_DP,1.25_DP]
  r%Current%Energy=[8.0_DP,21.0_DP]
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(ok,'signed component and energy transport conserved')

  ! Add reservoir outflow, inward zoned boundary, reaction and external.
  r%FaceComponent(1,2)=0.4_DP
  r%FaceEnergy(2)=1.0_DP
  r%BoundaryComponent(1,1)=0.3_DP
  r%BoundaryPower(1)=3.0_DP
  r%Transfer(1,2)=0.25_DP
  r%ReactionHeat(2)=1.5_DP
  g%Cell(2)%ExternalComponent=[0.2_DP]
  g%Cell(2)%ExternalPower=2.0_DP
  r%Current%Mobile(1,:)=[-2.2_DP,1.4_DP]
  r%Current%Energy=[11.0_DP,23.0_DP]
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(ok,'all source/face signs and unequal volumes verified')
  r%Current%Energy(2)=22.0_DP
  CALL CheckGridStepBalance(g,graph,old,r,dt,tol,ok,worst,cell,quantity)
  CALL require(.NOT.ok .AND. quantity==2,'energy defect caught')
  PRINT '(A)','PASS: nine-order adaptive scaling, guarded Newton, physical balance and true stationary acceptance.'

CONTAINS
  SUBROUTINE require(p,label)
    LOGICAL, INTENT(IN) :: p
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.p) THEN
      PRINT *, 'FAIL: ',label
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE residual(v,f,ierr)
    REAL(DP), INTENT(IN) :: v(:)
    REAL(DP), INTENT(OUT) :: f(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    r%Current%Mobile(1,1)=v(1)
    f(1)=(v(1)-old%Mobile(1,1))/dt-g%Cell(1)%ExternalComponent(1)
    ierr=0
  END SUBROUTINE

  SUBROUTINE linear(v,f,rs,cs,d,ierr)
    REAL(DP), INTENT(IN) :: v(:),f(:),rs(:),cs(:)
    REAL(DP), INTENT(OUT) :: d(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    d=-f*rs*dt/cs
    ierr=0
  END SUBROUTINE

  LOGICAL FUNCTION never_converged() RESULT(pass)
    pass=.FALSE.
  END FUNCTION

  LOGICAL FUNCTION physical() RESULT(pass)
    CALL CheckGridStepBalance(g,graph,old,r,dt,tol,pass,worst,cell,quantity)
  END FUNCTION
END PROGRAM TestMultiphaseAdaptiveScaling
