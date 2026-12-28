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

MODULE MultiphaseGridSolver
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MultiphasePETSc
  USE SolveMultiphase
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseCellReactions, ONLY: CellReactionResult,EvaluateCellReactions,CellReactionsOK
  USE MultiphaseAqueousKinetics, ONLY: AqueousKineticsResult,EvaluateAqueousKinetics,AqueousKineticsOK
  USE MultiphaseReactionKinetics, ONLY: EvaluateMineralSupplyLimit,ReactionKineticsOK, &
       RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation,RateDissolutionOnly
  USE MultiphaseResidual, ONLY: EvaluateComponentInventoryDifferential,MultiphaseResidualOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: MP_OUTPUT_UNIT=>OUTPUT_UNIT
  IMPLICIT NONE
  PRIVATE
  ! Bridge between the standalone finite-volume assembler and the
  ! validated Newton and PETSc kernels. Caller owns PetscInitialize and
  ! PetscFinalize. A context is reused across Newton iterations for a
  ! fixed graph, destroyed at the end. No dense matrix is allocated.
  ! Caller selects column scales and bounds. Grid row scales may be fixed
  ! by the caller or recomputed once per attempt (not during Newton).
  ! The caller commits the
  ! returned trial mineral fractions and accepted inventories only
  ! after a successful timestep. No legacy state is modified.
  INTEGER(I4B), PARAMETER, PUBLIC :: GridSolveOK=0,GridSolveInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: GridSolveAssemblyFailure=2,GridSolveNonlinearFailure=3,GridSolvePETScFailure=4

  TYPE, PUBLIC :: MultiphaseGridSolveStatistics
    TYPE(MultiphaseNewtonStatistics) :: Newton
    INTEGER(I4B) :: LastAssemblyStatus=0,LastPETScStatus=0,LastNewtonStatus=0
    INTEGER(I4B) :: KSPSolves=0,KSPIterations=0
    REAL(DP) :: MaxLinearResidual=0.0_DP
    LOGICAL :: BalanceChecked=.FALSE.,BalancePassed=.FALSE.
    ! Ratio of absolute integrated defect to its allowed error; <=1 passes.
    REAL(DP) :: BalanceRatio=0.0_DP
    REAL(DP) :: BalanceDefect=0.0_DP,BalanceAllowance=0.0_DP,BalanceRoundoff=0.0_DP
    INTEGER(I4B) :: BalanceCell=0,BalanceQuantity=0
    CHARACTER(96) :: FailedKernel=''
    INTEGER(I4B) :: FailedCell=0,FailedFace=0,FailedReservoir=0,KernelError=0
  END TYPE

  PUBLIC :: SolveAssembledPETScStep,SolveMultiphaseGrid,BuildAttemptRowScale,CheckGridStepBalance
  PUBLIC :: BuildAttemptRoundoff

CONTAINS

  SUBROUTINE BuildAttemptRowScale(graph,r,columnScale,rowScale,ierr)
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: columnScale(:)
    REAL(DP), INTENT(OUT) :: rowScale(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,neq,i,j,k,o,off
    ierr=AssemblyInvalidInput
    rowScale=0.0_DP
    IF (.NOT.graph%Ready .OR. .NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    IF (.NOT.ALLOCATED(graph%RowPointer) .OR. .NOT.ALLOCATED(graph%ColumnCell) .OR. .NOT.ALLOCATED(r%Block)) RETURN
    n=graph%nCell
    neq=graph%Layout%nEquation
    IF (n<1 .OR. neq<1) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(rowScale)/=n*neq .OR. SIZE(columnScale)/=n*neq) RETURN
    IF (ANY(SHAPE(r%Block)/=[neq,neq,graph%nBlock])) RETURN
    IF (SIZE(graph%RowPointer)/=n+1 .OR. SIZE(graph%ColumnCell)/=graph%nBlock) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(columnScale)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Block))) RETURN
    IF (ANY(columnScale<1.0E-100_DP) .OR. ANY(columnScale>1.0E100_DP)) RETURN
    IF (MAXVAL(ABS(r%Block))>1.0E100_DP) RETURN
    IF (graph%RowPointer(1)/=1 .OR. graph%RowPointer(n+1)/=graph%nBlock+1) RETURN
    IF (ANY(graph%ColumnCell<1) .OR. ANY(graph%ColumnCell>n)) RETURN
    DO i=1,n
      IF (graph%RowPointer(i)>=graph%RowPointer(i+1)) RETURN
      o=(i-1)*neq
      DO j=1,neq
        rowScale(o+j)=1.0E-12_DP
        DO k=graph%RowPointer(i),graph%RowPointer(i+1)-1
          off=(graph%ColumnCell(k)-1)*neq
          rowScale(o+j)=MAX(rowScale(o+j),MAXVAL(ABS(r%Block(j,:,k)*columnScale(off+1:off+neq))))
        END DO
      END DO
    END DO
    IF (.NOT.ALL(IEEE_IS_FINITE(rowScale))) RETURN
    IF (ANY(rowScale>1.0E100_DP)) RETURN
    ierr=AssemblyOK
  END SUBROUTINE BuildAttemptRowScale

  SUBROUTINE BuildAttemptRoundoff(graph,r,x,dtSec,allowance,ierr)
    ! Absolute uncertainty in an INTEGRATED residual arising from
    ! representability of the primary variables. Use the actual attempt
    ! Jacobian, including off-diagonal faces, not the old reference
    ! energy or row scales. Near T_ref the stored sensible energy may
    ! be tiny while dU/dT remains large. A few ulps in T can then be a
    ! much larger energy error than EPSILON*ABS(U).
    !
    ! The safety factor accounts for arithmetic and nonlinear evaluation
    ! roundoff; it is NOT a fractional error allowance on mass throughput.
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: x(:),dtSec
    REAL(DP), INTENT(OUT) :: allowance(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), PARAMETER :: safety=32.0_DP
    REAL(DP), ALLOCATABLE :: ulp(:)
    INTEGER :: n,neq,i,j,k,o,off,stat
    ierr=AssemblyInvalidInput
    allowance=0.0_DP
    IF (.NOT.graph%Ready .OR. .NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    IF (.NOT.ALLOCATED(graph%RowPointer) .OR. .NOT.ALLOCATED(graph%ColumnCell) .OR. .NOT.ALLOCATED(r%Block)) RETURN
    n=graph%nCell
    neq=graph%Layout%nEquation
    IF (n<1 .OR. neq<1) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(x)/=n*neq .OR. SIZE(allowance)/=n*neq) RETURN
    IF (ANY(SHAPE(r%Block)/=[neq,neq,graph%nBlock])) RETURN
    IF (SIZE(graph%RowPointer)/=n+1 .OR. SIZE(graph%ColumnCell)/=graph%nBlock) RETURN
    IF (graph%RowPointer(1)/=1 .OR. graph%RowPointer(n+1)/=graph%nBlock+1) RETURN
    IF (ANY(graph%ColumnCell<1) .OR. ANY(graph%ColumnCell>n)) RETURN
    IF (.NOT.IEEE_IS_FINITE(dtSec) .OR. .NOT.ALL(IEEE_IS_FINITE(x)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Block))) RETURN
    IF (dtSec<=0.0_DP .OR. dtSec>1.0E100_DP .OR. MAXVAL(ABS(x))>1.0E100_DP .OR. &
         MAXVAL(ABS(r%Block))>1.0E100_DP) RETURN
    ALLOCATE(ulp(SIZE(x)),STAT=stat)
    IF (stat/=0) THEN
      ierr=AssemblyAllocationFailure
      RETURN
    END IF
    ! Use absolute epsilon near zero (especially Sg=0), and actual
    ! representable spacing at nonzero pressure, log concentrations, T.
    ulp=MAX(SPACING(x),EPSILON(1.0_DP))
    DO i=1,n
      IF (graph%RowPointer(i)>=graph%RowPointer(i+1)) RETURN
      o=(i-1)*neq
      DO k=graph%RowPointer(i),graph%RowPointer(i+1)-1
        off=(graph%ColumnCell(k)-1)*neq
        DO j=1,neq
          allowance(o+j)=allowance(o+j)+SUM(ABS(r%Block(j,:,k))*ulp(off+1:off+neq))
        END DO
      END DO
    END DO
    allowance=(safety*dtSec)*allowance
    IF (.NOT.ALL(IEEE_IS_FINITE(allowance))) RETURN
    ierr=AssemblyOK
  END SUBROUTINE BuildAttemptRoundoff

  SUBROUTINE CheckGridStepBalance(g,graph,old,r,dtSec,tol,ok,worst,cell,quantity, &
       attemptRoundoff,defectAbs,allowanceAbs,roundoffAbs)
    ! Independent integrated backward-Euler storage budget. Rates have
    ! the same signs as the driver ledger: positive into the cell;
    ! FaceComponent and FaceEnergy are positive outward from Left.
    ! Use unsigned throughput rather than initial inventory for relative
    ! tolerance, with a separate roundoff allowance on stored inventory.
    ! This works with signed TOTAL COMPONENTS (e.g. H+), not elements.
    ! Local checks catch canceling errors; the global check excludes
    ! internal faces. Energy uses the identical accounting in joules.
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: old
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: dtSec,tol
    LOGICAL, INTENT(OUT) :: ok
    REAL(DP), INTENT(OUT) :: worst
    INTEGER(I4B), INTENT(OUT) :: cell,quantity
    REAL(DP), INTENT(IN), OPTIONAL :: attemptRoundoff(:)
    REAL(DP), INTENT(OUT), OPTIONAL :: defectAbs,allowanceAbs,roundoffAbs
    REAL(DP), PARAMETER :: roundoff=256.0_DP*EPSILON(1.0_DP)
    REAL(DP), PARAMETER :: componentFloor=1.0E-16_DP,energyFloor=1.0E-10_DP
    REAL(DP), ALLOCATABLE :: net(:,:),mag(:,:),globalNet(:),globalMag(:),globalChange(:),globalRound(:)
    REAL(DP), ALLOCATABLE :: v(:),delta(:),round(:),allowed(:),ratio(:)
    REAL(DP) :: vol
    INTEGER :: n,nc,nq,nf,i,f,l,rr,j,allocStatus,neq,off
    ok=.FALSE.
    worst=HUGE(1.0_DP)
    cell=0
    quantity=0
    IF (PRESENT(defectAbs)) defectAbs=0.0_DP
    IF (PRESENT(allowanceAbs)) allowanceAbs=0.0_DP
    IF (PRESENT(roundoffAbs)) roundoffAbs=0.0_DP
    IF (.NOT.graph%Ready .OR. .NOT.old%Ready .OR. .NOT.r%Ready .OR. .NOT.r%Current%Ready) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([dtSec,tol]))) RETURN
    IF (dtSec<=0.0_DP .OR. dtSec>1.0E100_DP .OR. tol<=0.0_DP .OR. tol>=1.0_DP) RETURN
    nc=graph%Layout%Isothermal%nComponent
    nq=nc+1
    n=graph%nCell
    IF (nc<1 .OR. n<1) RETURN
    neq=graph%Layout%nEquation
    IF (PRESENT(attemptRoundoff)) THEN
      IF (neq<=nc) RETURN
      IF (n>HUGE(n)/neq) RETURN
      IF (SIZE(attemptRoundoff)/=n*neq) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(attemptRoundoff))) RETURN
      IF (ANY(attemptRoundoff<0.0_DP)) RETURN
    END IF
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face)) RETURN
    IF (SIZE(g%Cell)/=n) RETURN
    nf=SIZE(g%Face)
    IF (.NOT.ALLOCATED(old%Mobile) .OR. .NOT.ALLOCATED(old%Energy) .OR. &
        .NOT.ALLOCATED(r%Current%Mobile) .OR. .NOT.ALLOCATED(r%Current%Energy) .OR. &
        .NOT.ALLOCATED(r%Transfer) .OR. .NOT.ALLOCATED(r%ReactionHeat) .OR. &
        .NOT.ALLOCATED(r%BoundaryComponent) .OR. .NOT.ALLOCATED(r%BoundaryPower) .OR. &
        .NOT.ALLOCATED(r%FaceComponent) .OR. .NOT.ALLOCATED(r%FaceEnergy)) RETURN
    IF (ANY(SHAPE(old%Mobile)/=[nc,n]) .OR. ANY(SHAPE(r%Current%Mobile)/=[nc,n]) .OR. &
        ANY(SHAPE(r%Transfer)/=[nc,n]) .OR. ANY(SHAPE(r%BoundaryComponent)/=[nc,n]) .OR. &
        SIZE(old%Energy)/=n .OR. SIZE(r%Current%Energy)/=n .OR. SIZE(r%ReactionHeat)/=n .OR. &
        SIZE(r%BoundaryPower)/=n .OR. ANY(SHAPE(r%FaceComponent)/=[nc,nf]) .OR. SIZE(r%FaceEnergy)/=nf) RETURN
    ALLOCATE(net(nq,n),mag(nq,n),globalNet(nq),globalMag(nq),globalChange(nq),globalRound(nq), &
         v(nq),delta(nq),round(nq),allowed(nq),ratio(nq),STAT=allocStatus)
    IF (allocStatus/=0) RETURN
    net=0.0_DP
    mag=0.0_DP
    DO i=1,n
      vol=g%Cell(i)%Volume
      IF (.NOT.IEEE_IS_FINITE(vol)) RETURN
      IF (vol<=0.0_DP) RETURN
      v=dtSec*vol*[r%Transfer(:,i),r%ReactionHeat(i)]
      net(:,i)=v
      mag(:,i)=ABS(v)
      v=0.0_DP
      IF (ALLOCATED(g%Cell(i)%ExternalComponent)) THEN
        IF (SIZE(g%Cell(i)%ExternalComponent)/=nc) RETURN
        v(:nc)=g%Cell(i)%ExternalComponent
      END IF
      v(nq)=g%Cell(i)%ExternalPower
      v=dtSec*v
      net(:,i)=net(:,i)+v
      mag(:,i)=mag(:,i)+ABS(v)
      v=dtSec*[r%BoundaryComponent(:,i),r%BoundaryPower(i)]
      net(:,i)=net(:,i)+v
      mag(:,i)=mag(:,i)+ABS(v)
    END DO
    globalNet=SUM(net,DIM=2)
    globalMag=SUM(mag,DIM=2)
    DO f=1,nf
      l=g%Face(f)%Left
      rr=g%Face(f)%Right
      IF (l<1 .OR. l>n .OR. rr<0 .OR. rr>n) RETURN
      v=dtSec*[r%FaceComponent(:,f),r%FaceEnergy(f)]
      net(:,l)=net(:,l)-v
      mag(:,l)=mag(:,l)+ABS(v)
      IF (rr>0) THEN
        net(:,rr)=net(:,rr)+v
        mag(:,rr)=mag(:,rr)+ABS(v)
      ELSE
        globalNet=globalNet-v
        globalMag=globalMag+ABS(v)
      END IF
    END DO
    globalChange=0.0_DP
    globalRound=0.0_DP
    worst=0.0_DP
    DO i=1,n
      vol=g%Cell(i)%Volume
      delta=vol*[r%Current%Mobile(:,i)-old%Mobile(:,i),r%Current%Energy(i)-old%Energy(i)]
      round=roundoff*vol*(ABS([r%Current%Mobile(:,i),r%Current%Energy(i)])+ABS([old%Mobile(:,i),old%Energy(i)]))
      round(:nc)=round(:nc)+vol*componentFloor
      round(nq)=round(nq)+vol*energyFloor
      IF (PRESENT(attemptRoundoff)) THEN
        off=(i-1)*neq
        round(:nc)=round(:nc)+attemptRoundoff(off+1:off+nc)
        ! Assembler orders energy as the final row of the thermal block.
        round(nq)=round(nq)+attemptRoundoff(off+neq)
      END IF
      allowed=tol*(ABS(delta)+mag(:,i))+round
      IF (.NOT.ALL(IEEE_IS_FINITE(allowed)) .OR. .NOT.ALL(IEEE_IS_FINITE(delta-net(:,i)))) THEN
        worst=HUGE(1.0_DP)
        RETURN
      END IF
      IF (ANY(allowed<=0.0_DP)) THEN
        worst=HUGE(1.0_DP)
        RETURN
      END IF
      ratio=ABS(delta-net(:,i))/allowed
      IF (.NOT.ALL(IEEE_IS_FINITE(ratio))) THEN
        worst=HUGE(1.0_DP)
        RETURN
      END IF
      j=MAXLOC(ratio,DIM=1)
      IF (ratio(j)>worst) THEN
        worst=ratio(j)
        quantity=j
        cell=i
        IF (PRESENT(defectAbs)) defectAbs=ABS(delta(j)-net(j,i))
        IF (PRESENT(allowanceAbs)) allowanceAbs=allowed(j)
        IF (PRESENT(roundoffAbs)) roundoffAbs=round(j)
      END IF
      globalChange=globalChange+delta
      globalRound=globalRound+round
    END DO
    ! Do not let large internal, canceling fluxes hide a global defect.
    allowed=tol*(ABS(globalChange)+globalMag)+globalRound
    IF (.NOT.ALL(IEEE_IS_FINITE(allowed)) .OR. .NOT.ALL(IEEE_IS_FINITE(globalChange-globalNet))) THEN
      worst=HUGE(1.0_DP)
      RETURN
    END IF
    IF (ANY(allowed<=0.0_DP)) THEN
      worst=HUGE(1.0_DP)
      RETURN
    END IF
    ratio=ABS(globalChange-globalNet)/allowed
    IF (.NOT.ALL(IEEE_IS_FINITE(ratio))) THEN
      worst=HUGE(1.0_DP)
      RETURN
    END IF
    j=MAXLOC(ratio,DIM=1)
    IF (ratio(j)>worst) THEN
      worst=ratio(j)
      quantity=j
      cell=0
      IF (PRESENT(defectAbs)) defectAbs=ABS(globalChange(j)-globalNet(j))
      IF (PRESENT(allowanceAbs)) allowanceAbs=allowed(j)
      IF (PRESENT(roundoffAbs)) roundoffAbs=globalRound(j)
    END IF
    ok=IEEE_IS_FINITE(worst) .AND. worst<=1.0_DP
  END SUBROUTINE CheckGridStepBalance

  SUBROUTINE SolveAssembledPETScStep(context,graph,r,rowScale,columnScale,dScaled,stats,ierr,allowReuse)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: context
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: rowScale(:),columnScale(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    TYPE(MultiphasePETScStatistics), INTENT(OUT) :: stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: allowReuse
    INTEGER :: n,neq,i,k
    REAL(DP) :: perfT
    dScaled=0.0_DP
    stats=MultiphasePETScStatistics()
    ierr=MultiphasePETScInvalidInput
    IF (.NOT.graph%Ready .OR. .NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    IF (.NOT.ALLOCATED(r%Residual) .OR. .NOT.ALLOCATED(r%Block)) RETURN
    IF (.NOT.ALLOCATED(graph%RowPointer) .OR. .NOT.ALLOCATED(graph%ColumnCell)) RETURN
    neq=graph%Layout%nEquation
    n=graph%nCell*neq
    IF (SIZE(r%Residual)/=n .OR. SIZE(dScaled)/=n .OR. SIZE(rowScale)/=n .OR. SIZE(columnScale)/=n) RETURN
    IF (ANY(SHAPE(r%Block)/=[neq,neq,graph%nBlock])) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(rowScale)) .OR. .NOT.ALL(IEEE_IS_FINITE(columnScale))) RETURN
    IF (ANY(rowScale<1.0E-100_DP) .OR. ANY(columnScale<1.0E-100_DP) .OR. &
        ANY(rowScale>1.0E100_DP) .OR. ANY(columnScale>1.0E100_DP)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(r%Residual))) RETURN
    IF (MAXVAL(ABS(r%Residual))>1.0E100_DP) RETURN
    perfT=MPPerfStart()
    CALL BeginMultiphasePETScAssembly(context,rowScale,columnScale,ierr)
    IF (ierr/=MultiphasePETScOK) THEN
      CALL MPPerfStop(MPPerfInsertion,perfT)
      RETURN
    END IF
    DO i=1,graph%nCell
      DO k=graph%RowPointer(i),graph%RowPointer(i+1)-1
        CALL AddMultiphasePETScBlock(context,INT(i,I4B),graph%ColumnCell(k),r%Block(:,:,k),ierr)
        IF (ierr/=MultiphasePETScOK) THEN
          CALL MPPerfStop(MPPerfInsertion,perfT)
          RETURN
        END IF
      END DO
    END DO
    CALL MPPerfStop(MPPerfInsertion,perfT)
    perfT=MPPerfStart()
    CALL SolveMultiphasePETScStep(context,r%Residual/rowScale,dScaled,stats,ierr,MPPerfOn(),allowReuse)
    CALL MPPerfStop(MPPerfPETScStep,perfT)
    IF (stats%ProfileMatFinal) CALL MPPerfRecord(MPPerfMatFinal,stats%MatFinalSeconds)
    IF (stats%ProfileKSP) THEN
      IF (stats%FreshCalls>0) THEN
        CALL MPPerfRecord(MPPerfKSP,stats%FreshSeconds)
        CALL MPPerfRecord(MPPerfPCFresh,stats%FreshSeconds)
      END IF
      IF (stats%ReuseCalls>0) THEN
        CALL MPPerfRecord(MPPerfKSP,stats%ReuseSeconds)
        CALL MPPerfRecord(MPPerfPCReuse,stats%ReuseSeconds)
      END IF
      IF (stats%FreshCalls>0 .AND. stats%ReuseCalls>0) CALL MPPerfRecord(MPPerfPCRetry,0.0_DP)
    END IF
  END SUBROUTINE

  SUBROUTINE SolveMultiphaseGrid(g,graph,old,x,dtSec,rowScale,columnScale,lower,upper,maxCorrection, &
       options,final,stats,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: old
    REAL(DP), INTENT(INOUT) :: x(:)
    REAL(DP), INTENT(IN) :: dtSec,rowScale(:),columnScale(:),lower(:),upper(:),maxCorrection(:)
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: options
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: final
    TYPE(MultiphaseGridSolveStatistics), INTENT(OUT) :: stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphasePETScContext) :: context
    TYPE(MultiphaseAssemblyResult) :: trial
    ! Allocate once per attempt and retain across its callbacks. Separate
    ! modes avoid reallocating the derivative buffers on every line search.
    TYPE(MultiphaseAssemblyWorkspace) :: residualWorkspace,jacobianWorkspace
    REAL(DP), ALLOCATABLE :: work(:),attemptScale(:),attemptRoundoff(:)
    INTEGER(I4B) :: code,cleanup
    INTEGER :: allocError
    LOGICAL :: initialAssembly,firstResidual,firstLinear,balanced,reuseEnabled
    LOGICAL, ALLOCATABLE :: priorGas(:),currentGas(:)
    ! Diagnostic history only. Never feed this back into rates or the Jacobian.
    LOGICAL, ALLOCATABLE :: tracePresent(:,:),traceDepleted(:,:)
    LOGICAL :: mineralTraceEnabled
    INTEGER :: traceEval
    CHARACTER(16) :: reuseEnvironment
    INTEGER :: envStatus,sgIndex,stride
    ! Opt-in diagnostic only, local to one grid attempt.
    INTEGER :: diagCell,diagComponent,diagIndex,diagIO,diagLinear
    LOGICAL :: diagLargePrinted
    CHARACTER(32) :: diagEnvironment
    REAL(DP) :: perfT

    stats=MultiphaseGridSolveStatistics()
    ierr=GridSolveInvalid
    IF (.NOT.graph%Ready .OR. .NOT.old%Ready) RETURN
    IF (.NOT.ALLOCATED(graph%RowPointer) .OR. .NOT.ALLOCATED(graph%ColumnCell)) RETURN
    IF (SIZE(x)/=graph%nCell*graph%Layout%nEquation) RETURN
    IF (SIZE(rowScale)/=SIZE(x) .OR. SIZE(columnScale)/=SIZE(x)) RETURN
    IF (.NOT.IEEE_IS_FINITE(options%BalanceTolerance)) RETURN
    IF (options%BalanceTolerance<0.0_DP .OR. options%BalanceTolerance>=1.0_DP) RETURN
    ALLOCATE(work(SIZE(x)),attemptScale(SIZE(x)),attemptRoundoff(SIZE(x)),STAT=allocError)
    IF (allocError/=0) RETURN
    work=x
    mineralTraceEnabled=options%TraceMinerals
    traceEval=0
    CALL GET_ENVIRONMENT_VARIABLE('CRUNCHFLOW_MP_PC_REUSE',reuseEnvironment,STATUS=envStatus)
    reuseEnabled=.FALSE.
    IF (envStatus==0) reuseEnabled=TRIM(reuseEnvironment)=='1'
    sgIndex=graph%Layout%Isothermal%GasSaturation
    stride=graph%Layout%nEquation
    diagCell=0
    diagComponent=0
    diagIndex=0
    diagLinear=0
    diagLargePrinted=.FALSE.
    CALL GET_ENVIRONMENT_VARIABLE('CRUNCHFLOW_MP_DIAG_CELL',diagEnvironment,STATUS=envStatus)
    IF (envStatus==0) THEN
      READ(diagEnvironment,*,IOSTAT=diagIO) diagCell
      IF (diagIO/=0) diagCell=0
    END IF
    CALL GET_ENVIRONMENT_VARIABLE('CRUNCHFLOW_MP_DIAG_COMPONENT',diagEnvironment,STATUS=envStatus)
    IF (envStatus==0) THEN
      READ(diagEnvironment,*,IOSTAT=diagIO) diagComponent
      IF (diagIO/=0) diagComponent=0
    END IF
    IF (diagCell>=1 .AND. diagCell<=graph%nCell .AND. diagComponent>=1 .AND. &
         diagComponent<=graph%Layout%Isothermal%nComponent) THEN
      diagIndex=(diagCell-1)*stride+diagComponent
    END IF
    IF (reuseEnabled) THEN
      IF (sgIndex<1 .OR. sgIndex>stride) RETURN
      ALLOCATE(priorGas(graph%nCell),currentGas(graph%nCell),STAT=allocError)
      IF (allocError/=0) RETURN
      priorGas=x(sgIndex:SIZE(x):stride)>0.0_DP
    END IF
    attemptScale=rowScale
    attemptRoundoff=0.0_DP
    initialAssembly=.FALSE.
    IF (options%AdaptiveRowScaling .OR. options%BalanceTolerance>0.0_DP) THEN
      ! This assembly is valid ONLY for this old state and actual dt.
      ! Reuse its residual and first Jacobian without a second assembly.
      perfT=MPPerfStart()
      CALL AssembleMultiphase(g,graph,old,work,dtSec,.TRUE.,trial,code,jacobianWorkspace)
      CALL MPPerfStop(MPPerfInitial,perfT)
      CALL RecordAssembly(trial,code)
      ierr=GridSolveAssemblyFailure
      IF (code/=AssemblyOK) RETURN
      IF (options%AdaptiveRowScaling) THEN
        perfT=MPPerfStart()
        CALL BuildAttemptRowScale(graph,trial,columnScale,attemptScale,code)
        CALL MPPerfStop(MPPerfScale,perfT)
        IF (code/=AssemblyOK) THEN
          stats%LastAssemblyStatus=code
          stats%FailedKernel='attempt row scale'
          RETURN
        END IF
      END IF
      IF (options%BalanceTolerance>0.0_DP) THEN
        perfT=MPPerfStart()
        CALL BuildAttemptRoundoff(graph,trial,work,dtSec,attemptRoundoff,code)
        CALL MPPerfStop(MPPerfRoundoff,perfT)
        IF (code/=AssemblyOK) THEN
          stats%LastAssemblyStatus=code
          stats%FailedKernel='attempt representability allowance'
          RETURN
        END IF
      END IF
      initialAssembly=.TRUE.
    END IF
    firstResidual=.TRUE.
    firstLinear=.TRUE.
    perfT=MPPerfStart()
    CALL InitializeMultiphasePETSc(context,graph%Layout%nEquation,graph%RowPointer,graph%ColumnCell,code)
    CALL MPPerfStop(MPPerfPETScCreate,perfT)
    stats%LastPETScStatus=code
    IF (code/=MultiphasePETScOK) THEN
      perfT=MPPerfStart()
      CALL DestroyMultiphasePETSc(context,cleanup)
      CALL MPPerfStop(MPPerfPETScDestroy,perfT)
      ierr=GridSolvePETScFailure
      RETURN
    END IF
    CALL SolveMultiphaseNewton(work,attemptScale,columnScale,lower,upper,maxCorrection,options, &
         ResidualCallback,LinearCallback,stats%Newton,code,PhysicalConvergence)
    stats%LastNewtonStatus=code
    ierr=GridSolveNonlinearFailure
    IF (code==MultiphaseNewtonOK) THEN
      perfT=MPPerfStart()
      CALL AssembleMultiphase(g,graph,old,work,dtSec,.FALSE.,final,code,residualWorkspace)
      CALL MPPerfStop(MPPerfFinal,perfT)
      CALL RecordAssembly(final,code)
      ierr=GridSolveAssemblyFailure
      IF (code==AssemblyOK) THEN
        ! Independently recheck the final assembly before returning any
        ! successful trial to the timestep commit point.
        balanced=.TRUE.
        IF (options%BalanceTolerance>0.0_DP) THEN
          CALL EvaluateBalance(final,balanced)
        END IF
        IF (balanced) THEN
          ierr=GridSolveOK
        ELSE
          ierr=GridSolveNonlinearFailure
          stats%FailedKernel='physical step mass/energy balance'
        END IF
      END IF
    END IF
    perfT=MPPerfStart()
    CALL DestroyMultiphasePETSc(context,cleanup)
    CALL MPPerfStop(MPPerfPETScDestroy,perfT)
    IF (cleanup/=MultiphasePETScOK) THEN
      stats%LastPETScStatus=cleanup
      ierr=GridSolvePETScFailure
    END IF
    IF (ierr==GridSolveOK) THEN
      x=work
    ELSE
      final%Ready=.FALSE.
      final%Current%Ready=.FALSE.
    END IF

  CONTAINS

    SUBROUTINE EvaluateBalance(r,ok)
      TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
      LOGICAL, INTENT(OUT) :: ok
      REAL(DP) :: balanceT
      balanceT=MPPerfStart()
      CALL CheckGridStepBalance(g,graph,old,r,dtSec,options%BalanceTolerance,ok, &
           stats%BalanceRatio,stats%BalanceCell,stats%BalanceQuantity,attemptRoundoff, &
           stats%BalanceDefect,stats%BalanceAllowance,stats%BalanceRoundoff)
      CALL MPPerfStop(MPPerfBalance,balanceT)
      stats%BalanceChecked=.TRUE.
      stats%BalancePassed=ok
    END SUBROUTINE

    LOGICAL FUNCTION PhysicalConvergence() RESULT(ok)
      ok=.TRUE.
      IF (options%BalanceTolerance>0.0_DP) CALL EvaluateBalance(trial,ok)
    END FUNCTION

    SUBROUTINE RecordAssembly(r,status)
      TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
      INTEGER(I4B), INTENT(IN) :: status
      stats%LastAssemblyStatus=status
      stats%FailedKernel=r%FailedKernel
      stats%KernelError=r%KernelError
      stats%FailedCell=r%FailedCell
      stats%FailedFace=r%FailedFace
      stats%FailedReservoir=r%FailedReservoir
    END SUBROUTINE

    SUBROUTINE ResidualCallback(v,R,status)
      REAL(DP), INTENT(IN) :: v(:)
      REAL(DP), INTENT(OUT) :: R(:)
      INTEGER(I4B), INTENT(OUT) :: status
      REAL(DP) :: residualT
      R=0.0_DP
      IF (initialAssembly .AND. firstResidual) THEN
        status=AssemblyOK
      ELSE
        residualT=MPPerfStart()
        CALL AssembleMultiphase(g,graph,old,v,dtSec,.FALSE.,trial,status,residualWorkspace)
        CALL MPPerfStop(MPPerfResidualCallback,residualT)
      END IF
      firstResidual=.FALSE.
      CALL RecordAssembly(trial,status)
      IF (status==AssemblyOK) R=trial%Residual
      IF (mineralTraceEnabled) THEN
        traceEval=traceEval+1
        IF (status==AssemblyOK) CALL TraceMineralTrial(trial)
      END IF
    END SUBROUTINE

    SUBROUTINE TraceMineralTrial(r)
      ! Observe every valid residual evaluation, including rejected line
      ! search trials. Compare with the preceding valid evaluated state.
      ! The first evaluation is compared with the accepted old inventory.
      ! Keep output bounded: global counts, first six switches, and all
      ! switches in the cell of the largest scaled residual.
      TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
      INTEGER :: i,j,nm,nmax,ios,changed,appearing,disappearing,limitedEmpty,limitedStock,row,worstCell
      REAL(DP) :: oldVF,newVF
      LOGICAL :: presentNow,limitedNow,initial
      initial=.NOT.ALLOCATED(tracePresent)
      IF (initial) THEN
        nmax=0
        DO i=1,graph%nCell
          nmax=MAX(nmax,SIZE(r%Minerals(i)%VolumeFraction))
        END DO
        ALLOCATE(tracePresent(nmax,graph%nCell),traceDepleted(nmax,graph%nCell),STAT=ios)
        IF (ios/=0) THEN
          mineralTraceEnabled=.FALSE.
          WRITE(MP_OUTPUT_UNIT,'(A)') 'MP MINERAL TRACE disabled: diagnostic allocation failed'
          RETURN
        END IF
        tracePresent=.FALSE.
        traceDepleted=.FALSE.
        DO i=1,graph%nCell
          nm=SIZE(r%Minerals(i)%VolumeFraction)
          DO j=1,nm
            tracePresent(j,i)=g%Cell(i)%Minerals%Mineral(j)%OldVolumeFraction>0.0_DP
          END DO
        END DO
      END IF
      row=MAXLOC(ABS(r%Residual/attemptScale),DIM=1)
      worstCell=(row-1)/stride+1
      changed=0
      appearing=0
      disappearing=0
      limitedEmpty=0
      limitedStock=0
      DO i=1,graph%nCell
        DO j=1,SIZE(r%Minerals(i)%VolumeFraction)
          oldVF=g%Cell(i)%Minerals%Mineral(j)%OldVolumeFraction
          newVF=r%Minerals(i)%VolumeFraction(j)
          presentNow=newVF>0.0_DP
          limitedNow=r%Minerals(i)%Depleted(j)
          IF (oldVF==0.0_DP .AND. presentNow) appearing=appearing+1
          IF (oldVF>0.0_DP .AND. .NOT.presentNow) disappearing=disappearing+1
          IF (limitedNow) THEN
            IF (oldVF>0.0_DP) THEN
              limitedStock=limitedStock+1
            ELSE
              limitedEmpty=limitedEmpty+1
            END IF
          END IF
          IF ((presentNow .NEQV. tracePresent(j,i)) .OR. (limitedNow .NEQV. traceDepleted(j,i))) THEN
            changed=changed+1
            IF (changed<=6 .OR. i==worstCell) THEN
              WRITE(MP_OUTPUT_UNIT,'(3(A,I0),2(A,ES18.10),4(A,L1))') &
                   'MP MINERAL SWITCH eval=',traceEval,' cell=',i,' mineral=',j, &
                   ' old_vf=',oldVF,' trial_vf=',newVF, &
                   ' prior_present=',tracePresent(j,i),' trial_present=',presentNow, &
                   ' prior_limited=',traceDepleted(j,i),' trial_limited=',limitedNow
            END IF
          END IF
          tracePresent(j,i)=presentNow
          traceDepleted(j,i)=limitedNow
        END DO
      END DO
      IF (initial .OR. changed>0) THEN
        WRITE(MP_OUTPUT_UNIT,'(7(A,I0))') &
             'MP MINERAL BRANCHES eval=',traceEval,' switches=',changed,' residual_cell=',worstCell, &
             ' appearing=',appearing,' disappearing=',disappearing,' limited_empty=',limitedEmpty, &
             ' limited_stock=',limitedStock
      END IF
    END SUBROUTINE

    SUBROUTINE LinearCallback(v,scaledR,rs,cs,dScaled,status)
      REAL(DP), INTENT(IN) :: v(:),scaledR(:),rs(:),cs(:)
      REAL(DP), INTENT(OUT) :: dScaled(:)
      INTEGER(I4B), INTENT(OUT) :: status
      TYPE(MultiphasePETScStatistics) :: ksp
      REAL(DP) :: jacT
      LOGICAL :: reuseThis
      dScaled=0.0_DP
      IF (initialAssembly .AND. firstLinear) THEN
        status=AssemblyOK
      ELSE
        jacT=MPPerfStart()
        CALL AssembleMultiphase(g,graph,old,v,dtSec,.TRUE.,trial,status,jacobianWorkspace)
        CALL MPPerfStop(MPPerfJacobianCallback,jacT)
      END IF
      firstLinear=.FALSE.
      CALL RecordAssembly(trial,status)
      IF (status/=AssemblyOK) RETURN
      ! Same current trial state, same residual used by Newton.
      IF (MAXVAL(ABS(trial%Residual/rs-scaledR)/MAX(1.0_DP,ABS(scaledR)))>1.0E-12_DP) THEN
        status=AssemblyKernelFailure
        stats%LastAssemblyStatus=status
        stats%FailedKernel='residual mismatch between residual and Jacobian callback'
        RETURN
      END IF
      reuseThis=.FALSE.
      IF (reuseEnabled) THEN
        currentGas=v(sgIndex:SIZE(v):stride)>0.0_DP
        ! Never reuse across a change in which cells contain gas.
        reuseThis=.NOT.ANY(currentGas .NEQV. priorGas)
      END IF
      CALL SolveAssembledPETScStep(context,graph,trial,rs,cs,dScaled,ksp,status,reuseThis)
      stats%LastPETScStatus=status
      stats%KSPSolves=stats%KSPSolves+ksp%FreshCalls+ksp%ReuseCalls
      stats%KSPIterations=stats%KSPIterations+ksp%Iterations
      IF (status/=MultiphasePETScOK) RETURN
      IF (reuseEnabled) priorGas=currentGas
      stats%MaxLinearResidual=MAX(stats%MaxLinearResidual,ksp%TrueResidualNorm)
      IF (diagIndex>0) THEN
        diagLinear=diagLinear+1
        ! First two successful linear solves expose frozen versus current caps.
        ! Also capture the first pathological correction in any later iteration.
        IF (diagLinear<=2 .OR. (.NOT.diagLargePrinted .AND. &
             ABS(cs(diagIndex)*dScaled(diagIndex))>=1.0E3_DP)) THEN
          CALL TraceComponentRow(v,rs,cs,dScaled,ksp%TrueResidualNorm)
          IF (ABS(cs(diagIndex)*dScaled(diagIndex))>=1.0E3_DP) diagLargePrinted=.TRUE.
        END IF
      END IF
    END SUBROUTINE

    SUBROUTINE TraceComponentRow(v,rs,cs,dScaled,kspNorm)
      ! Re-evaluate only the requested cell, at the exact state of the
      ! assembled Jacobian. No change to trial, old, rates, PC or damping.
      REAL(DP), INTENT(IN) :: v(:),rs(:),cs(:),dScaled(:),kspNorm
      TYPE(CellChemistryResult) :: c
      TYPE(CellReactionResult) :: m
      TYPE(AqueousKineticsResult) :: a
      INTEGER :: i,j,k,b,nc,off,nb,col,nd
      INTEGER(I4B) :: code,lim
      REAL(DP) :: vol,accum,faceOut,external,boundary,source,cap,candidate,nu
      REAL(DP) :: jacDiag,jacMax,jstep,dStore,dMin,dAq,rowError,entry
      REAL(DP) :: dMobile(graph%Layout%Isothermal%nComponent),dTotal(graph%Layout%Isothermal%nComponent)
      LOGICAL :: eligible,available,implicitMode,laggedMode,reverse
      i=diagCell
      j=diagComponent
      nc=graph%Layout%Isothermal%nComponent
      nd=graph%Layout%nEquation
      off=(i-1)*nd
      vol=g%Cell(i)%Volume
      implicitMode=ALLOCATED(g%Cell(i)%Minerals%ImplicitSupplyMask)
      laggedMode=ALLOCATED(g%LaggedSupplyMask)
      WRITE(MP_OUTPUT_UNIT,'(3(A,I0),2(A,L1),3(A,ES24.15E3))') &
           'MP COMPONENT BEGIN cell=',i,' component=',j,' linear=',diagLinear, &
           ' implicit_mask=',implicitMode,' lagged_mask=',laggedMode, &
           ' dt=',dtSec,' state=',v(diagIndex),' raw_delta=',cs(diagIndex)*dScaled(diagIndex)
      ! Use the already assembled balance rather than reconstructing the grid.
      accum=vol*(trial%Current%Mobile(j,i)-old%Mobile(j,i))/dtSec
      external=0.0_DP
      IF (ALLOCATED(g%Cell(i)%ExternalComponent)) external=g%Cell(i)%ExternalComponent(j)
      boundary=trial%BoundaryComponent(j,i)
      faceOut=0.0_DP
      DO k=1,graph%nFace
        IF (g%Face(k)%Left==i) faceOut=faceOut+trial%FaceComponent(j,k)
        IF (g%Face(k)%Right==i) faceOut=faceOut-trial%FaceComponent(j,k)
      END DO
      source=vol*trial%Transfer(j,i)
      WRITE(MP_OUTPUT_UNIT,'(7(A,ES24.15E3))') 'MP COMPONENT BALANCE old_mobile=',old%Mobile(j,i), &
           ' current_mobile=',trial%Current%Mobile(j,i),' accumulation=',accum,' outward=',faceOut, &
           ' reaction_in=',source,' external_in=',external,' boundary_in=',boundary
      ! Check the actual scaled linear equation J*d = -R for this row.
      jacDiag=trial%Block(j,j,graph%Diagonal(i))
      jacMax=0.0_DP
      jstep=0.0_DP
      DO b=graph%RowPointer(i),graph%RowPointer(i+1)-1
        col=(graph%ColumnCell(b)-1)*nd
        DO k=1,nd
          entry=trial%Block(j,k,b)*cs(col+k)/rs(diagIndex)
          jacMax=MAX(jacMax,ABS(entry))
          jstep=jstep+entry*dScaled(col+k)
        END DO
      END DO
      rowError=jstep+trial%Residual(diagIndex)/rs(diagIndex)
      WRITE(MP_OUTPUT_UNIT,'(8(A,ES24.15E3))') 'MP COMPONENT LINEAR residual=',trial%Residual(diagIndex), &
           ' row_scale=',rs(diagIndex),' scaled_R=',trial%Residual(diagIndex)/rs(diagIndex), &
           ' Jdiag=',jacDiag,' scaled_Jdiag=',jacDiag*cs(diagIndex)/rs(diagIndex), &
           ' scaled_Jrow_max=',jacMax,' scaled_Jd_plus_R=',rowError,' KSP_true_norm=',kspNorm
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,v(off+1:off+nd),c,code,BuildDerivatives=.TRUE.)
      IF (code/=CellChemistryOK) THEN
        WRITE(MP_OUTPUT_UNIT,'(A,I0)') 'MP COMPONENT DIAG chemistry_status=',code
        RETURN
      END IF
      CALL EvaluateCellReactions(g%Cell(i)%Minerals,c,dtSec,m,code,BuildDerivatives=.TRUE.)
      IF (code/=CellReactionsOK) THEN
        WRITE(MP_OUTPUT_UNIT,'(A,I0)') 'MP COMPONENT DIAG mineral_status=',code
        RETURN
      END IF
      CALL EvaluateAqueousKinetics(g%Cell(i)%Aqueous,c,a,code,BuildDerivatives=.TRUE.)
      IF (code/=AqueousKineticsOK) THEN
        WRITE(MP_OUTPUT_UNIT,'(A,I0)') 'MP COMPONENT DIAG aqueous_status=',code
        RETURN
      END IF
      WRITE(MP_OUTPUT_UNIT,'(7(A,ES24.15E3))') 'MP COMPONENT CHEMISTRY primary=',c%SpeciesMolality(j), &
           ' total=',c%ComponentMolality(j),' dtotal_dlnprimary=',c%dComponentMolality(j,j), &
           ' mineral_source=',vol*m%Transfer(j),' aqueous_source=',vol*a%Transfer(j), &
           ' mineral_dsource=',vol*m%dTransfer(j,j),' aqueous_dsource=',vol*a%dTransfer(j,j)
      ASSOCIATE(d=>c%Direction(j),f=>c%Flow)
        CALL EvaluateComponentInventoryDifferential(f%Porosity,f%GasSaturation,f%LiquidComponent,f%GasComponent, &
             d%dPorosity,d%dGasSaturation,d%dLiquidComponent,d%dGasComponent,d%dStored,dMobile,dTotal,code)
      END ASSOCIATE
      IF (code==MultiphaseResidualOK) THEN
        dStore=vol*dTotal(j)/dtSec
        dMin=-vol*m%dTransfer(j,j)
        dAq=-vol*a%dTransfer(j,j)
        WRITE(MP_OUTPUT_UNIT,'(4(A,ES24.15E3))') 'MP COMPONENT JPART storage=',dStore, &
             ' mineral=',dMin,' aqueous=',dAq,' transport_and_boundary=',jacDiag-dStore-dMin-dAq
      END IF
      DO k=1,SIZE(g%Cell(i)%Minerals%Mechanism)
        ASSOCIATE(md=>g%Cell(i)%Minerals,mech=>g%Cell(i)%Minerals%Mechanism(k))
          reverse=md%ImplicitSupplyBidirectional .AND. m%LnOmega(k)<0.0_DP
          eligible=mech%Law%UseDiffusionLimit .AND. (ANY(mech%Law%RateType== &
               [RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation]) .OR. &
               (reverse .AND. mech%Law%RateType==RateDissolutionOnly))
          available=mech%SupplyAvailable
          cap=mech%SupplyLimit
          candidate=0.0_DP
          lim=0
          code=ReactionKineticsOK
          IF (eligible .AND. implicitMode) THEN
            CALL EvaluateMineralSupplyLimit(c%ComponentMolality,md%Stoich(k,:),md%ImplicitSupplyDiffusivity, &
                 md%ImplicitSupplyLength,md%ImplicitSupplyMask,candidate,lim,code,Reverse=reverse)
            cap=candidate
            available=lim/=0 .AND. code==ReactionKineticsOK
          ELSE IF (eligible .AND. laggedMode) THEN
            CALL EvaluateMineralSupplyLimit(c%ComponentMolality,md%Stoich(k,:),g%LaggedSupplyDiffusivity, &
                 g%LaggedSupplyLength,g%LaggedSupplyMask,candidate,lim,code)
          END IF
          nu=md%Stoich(k,j)
          WRITE(MP_OUTPUT_UNIT,'(4(A,I0),4(A,L1),9(A,ES24.15E3))') 'MP COMPONENT MINERAL path=',k, &
               ' mineral=',mech%MineralIndex,' current_limiter=',lim,' cap_status=',code, &
               ' enabled=',eligible,' available=',available,' applied=',m%SupplyLimited(k),' reverse=',reverse, &
               ' nu=',nu,' lnOmega=',m%LnOmega(k),' area=',m%ReactiveArea(k),' cap_used=',cap, &
               ' cap_current=',candidate,' bulk_before_depletion=',m%RawRates(k),' bulk_rate=',m%Rates(k), &
               ' source=',-vol*nu*m%Rates(k),' dsource=',-vol*nu*m%dRates(k,j)
        END ASSOCIATE
      END DO
      DO k=1,SIZE(g%Cell(i)%Aqueous)
        nu=g%Cell(i)%Aqueous(k)%Stoich(j)
        IF (nu==0.0_DP) CYCLE
        WRITE(MP_OUTPUT_UNIT,'(A,I0,5(A,ES24.15E3))') 'MP COMPONENT AQUEOUS reaction=',k, &
             ' nu=',nu,' lnOmega=',a%LnOmega(k),' bulk_rate=',a%BulkRate(k), &
             ' source=',vol*nu*a%BulkRate(k),' dsource=',vol*nu*a%dBulkRate(k,j)
      END DO
      WRITE(MP_OUTPUT_UNIT,'(A)') 'MP COMPONENT END'
    END SUBROUTINE TraceComponentRow
  END SUBROUTINE SolveMultiphaseGrid
END MODULE MultiphaseGridSolver
