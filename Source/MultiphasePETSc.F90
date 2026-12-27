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

#include <petsc/finclude/petscksp.h>
MODULE MultiphasePETSc
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: int64
  USE petscksp
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Sequential, real double precision PETSc 3.26 adapter.
  ! PetscInitialize/PetscFinalize belong to the APPLICATION, not here.
  ! Each context owns a Mat, KSP and three vectors. Do not assign/copy
  ! a live context. Destroy it before PETSc finalization.
  !
  ! Fixed sparsity: RowPointer and ColumnCell describe BLOCK rows
  ! (one cell per block), using one-based Fortran CSR indices.
  ! Every row includes its diagonal; columns strictly increasing.
  ! Local accumulation and face blocks may be added independently.
  ! Matrix storage scales with the number of stencil blocks, NOT n**2.
  !
  ! Assembly accepts unscaled J(equation,unknown), including the energy
  ! row / T column if present. Blocks are packed in explicit row-major
  ! order to avoid implicit transposition between Fortran and PETSc.
  ! The linear solve is Dr^-1 J Dx * dz = -ScaledResidual, where
  ! ScaledResidual=Dr^-1 R. Return dz, not the physical correction Dx*dz.
  ! Same sign and scaling conventions as SolveDenseNewtonStep.
  !
  ! A failed solve never returns a partial correction. PETSc errors
  ! poison the context (destroy/reinitialize before reuse). Divergence
  ! or failure of the explicit residual test can be retried through a
  ! new Begin call. A rejected Add likewise requires rebuilding context.
  ! No chemistry state or timestep history is modified.

  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphasePETScOK=0, &
       MultiphasePETScInvalidInput=-1,MultiphasePETScInvalidState=-2, &
       MultiphasePETScAllocationFailure=-3,MultiphasePETScNotConverged=-4, &
       MultiphasePETScResidualFailure=-5
  REAL(DP), PARAMETER :: Wide=1.0E100_DP,Small=1.0E-100_DP
  REAL(DP), PARAMETER :: LinearRTol=1.0E-10_DP,LinearATol=1.0E-13_DP

  TYPE, PUBLIC :: MultiphasePETScContext
    PRIVATE
    Mat :: A
    KSP :: Krylov
    Vec :: X,B,Residual
    LOGICAL :: HasA=.FALSE.,HasKSP=.FALSE.,HasX=.FALSE.,HasB=.FALSE.,HasResidual=.FALSE.
    LOGICAL :: Ready=.FALSE.,Building=.FALSE.,Poisoned=.FALSE.
    INTEGER(I4B) :: BlockSize=0,nCell=0,nUnknown=0
    ! Only a successful solve establishes a reusable preconditioner.
    LOGICAL :: PCReady=.FALSE.
    INTEGER(I4B) :: PCReuses=0,LastFreshIterations=0
    INTEGER(I4B), ALLOCATABLE :: RowPointer(:),ColumnCell(:)
    PetscInt, ALLOCATABLE :: Indices(:)
    PetscScalar, ALLOCATABLE :: Values(:),Packed(:)
    REAL(DP), ALLOCATABLE :: RowScale(:),ColumnScale(:)
  END TYPE

  TYPE, PUBLIC :: MultiphasePETScStatistics
    INTEGER(I4B) :: ConvergenceReason=0,Iterations=0
    INTEGER(I4B) :: FreshCalls=0,ReuseCalls=0
    REAL(DP) :: FreshSeconds=0.0_DP,ReuseSeconds=0.0_DP
    REAL(DP) :: RHSNorm=0.0_DP,TrueResidualNorm=HUGE(1.0_DP)
    ! Diagnostic values populated only when the optional profile flag is set.
    LOGICAL :: ProfileMatFinal=.FALSE.,ProfileKSP=.FALSE.
    REAL(DP) :: MatFinalSeconds=0.0_DP,KSPSolveSeconds=0.0_DP
  END TYPE

  PUBLIC :: InitializeMultiphasePETSc,DestroyMultiphasePETSc
  PUBLIC :: BeginMultiphasePETScAssembly,AddMultiphasePETScBlock,SolveMultiphasePETScStep

CONTAINS

  SUBROUTINE InitializeMultiphasePETSc(C,BlockSize,RowPointer,ColumnCell,ierr)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: C
    INTEGER(I4B), INTENT(IN) :: BlockSize,RowPointer(:),ColumnCell(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    PetscInt :: bs,n,ir(1),jc(1)
    PetscInt, ALLOCATABLE :: nnz(:)
    PetscErrorCode :: code,cleanup
    PC :: preconditioner
    INTEGER :: nc,k,j,lo,hi,allocError

    ierr=MultiphasePETScInvalidState
    IF (C%HasA .OR. C%HasKSP .OR. C%HasX .OR. C%HasB .OR. C%HasResidual) RETURN
    IF (C%Ready .OR. C%Poisoned .OR. C%Building) RETURN
    ierr=MultiphasePETScInvalidInput
    nc=SIZE(RowPointer)-1
    IF (BlockSize<1 .OR. nc<1 .OR. SIZE(ColumnCell)<nc) RETURN
    IF (nc>HUGE(C%nUnknown)/BlockSize .OR. BlockSize>HUGE(C%nUnknown)/BlockSize) RETURN
    IF (SIZE(ColumnCell)==HUGE(C%nUnknown)) RETURN
    IF (RowPointer(1)/=1 .OR. RowPointer(nc+1)/=SIZE(ColumnCell)+1) RETURN
    IF (ANY(RowPointer<1) .OR. ANY(RowPointer>SIZE(ColumnCell)+1)) RETURN
    IF (ANY(ColumnCell<1) .OR. ANY(ColumnCell>nc)) RETURN
    DO k=1,nc
      lo=RowPointer(k)
      hi=RowPointer(k+1)-1
      IF (hi<lo) RETURN
      IF (.NOT.ANY(ColumnCell(lo:hi)==k)) RETURN
      DO j=lo+1,hi
        IF (ColumnCell(j)<=ColumnCell(j-1)) RETURN
      END DO
    END DO
    C%BlockSize=BlockSize
    C%nCell=nc
    C%nUnknown=nc*BlockSize
    bs=INT(BlockSize,PETSC_INT_KIND)
    n=INT(C%nUnknown,PETSC_INT_KIND)
    ALLOCATE(C%RowPointer(nc+1),C%ColumnCell(SIZE(ColumnCell)),C%Indices(n), &
         C%Values(n),C%Packed(bs*bs),C%RowScale(n),C%ColumnScale(n),nnz(nc),STAT=allocError)
    IF (allocError/=0) THEN
      ierr=MultiphasePETScAllocationFailure
      CALL DestroyMultiphasePETSc(C,cleanup)
      RETURN
    END IF
    C%RowPointer=RowPointer
    C%ColumnCell=ColumnCell
    C%Indices=[(INT(k-1,PETSC_INT_KIND),k=1,C%nUnknown)]
    DO k=1,nc
      nnz(k)=INT(RowPointer(k+1)-RowPointer(k),PETSC_INT_KIND)
    END DO

    ! Preallocate exact block-row capacities and establish the entire
    ! graph on the first assembly. Nonzero placeholder blocks ensure
    ! even initially inactive gas/energy couplings have storage.
    CALL MatCreateSeqBAIJ(PETSC_COMM_SELF,bs,n,n,0_PETSC_INT_KIND,nnz,C%A,code)
    IF (code/=0) GOTO 900
    C%HasA=.TRUE.
    CALL MatSetOption(C%A,MAT_ROW_ORIENTED,PETSC_TRUE,code)
    IF (code/=0) GOTO 900
    CALL MatSetOption(C%A,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE,code)
    IF (code/=0) GOTO 900
    C%Packed=1.0_DP
    DO k=1,nc
      ir(1)=INT(k-1,PETSC_INT_KIND)
      DO j=RowPointer(k),RowPointer(k+1)-1
        jc(1)=INT(ColumnCell(j)-1,PETSC_INT_KIND)
        CALL MatSetValuesBlocked(C%A,1_PETSC_INT_KIND,ir,1_PETSC_INT_KIND,jc,C%Packed,INSERT_VALUES,code)
        IF (code/=0) GOTO 900
      END DO
    END DO
    CALL MatAssemblyBegin(C%A,MAT_FINAL_ASSEMBLY,code)
    IF (code/=0) GOTO 900
    CALL MatAssemblyEnd(C%A,MAT_FINAL_ASSEMBLY,code)
    IF (code/=0) GOTO 900
    CALL MatSetOption(C%A,MAT_NEW_NONZERO_LOCATION_ERR,PETSC_TRUE,code)
    IF (code/=0) GOTO 900
    CALL MatZeroEntries(C%A,code)
    IF (code/=0) GOTO 900
    CALL MatCreateVecs(C%A,C%X,C%B,code)
    IF (code/=0) GOTO 900
    C%HasX=.TRUE.
    C%HasB=.TRUE.
    CALL VecDuplicate(C%B,C%Residual,code)
    IF (code/=0) GOTO 900
    C%HasResidual=.TRUE.
    CALL KSPCreate(PETSC_COMM_SELF,C%Krylov,code)
    IF (code/=0) GOTO 900
    C%HasKSP=.TRUE.
    CALL KSPSetOptionsPrefix(C%Krylov,'multiphase_',code)
    IF (code/=0) GOTO 900
    CALL KSPSetType(C%Krylov,KSPGMRES,code)
    IF (code/=0) GOTO 900
    CALL KSPGetPC(C%Krylov,preconditioner,code)
    IF (code/=0) GOTO 900
    CALL PCSetType(preconditioner,PCILU,code)
    IF (code/=0) GOTO 900
    ! Use right-preconditioned GMRES with an unpreconditioned
! residual convergence criterion.
CALL KSPSetPCSide(C%Krylov,PC_RIGHT,code)
IF (code/=0) GOTO 900

CALL KSPSetNormType(C%Krylov,KSP_NORM_UNPRECONDITIONED,code)
IF (code/=0) GOTO 900
    CALL KSPSetTolerances(C%Krylov,1.0E-12_DP,1.0E-14_DP,1.0E5_DP,1000_PETSC_INT_KIND,code)
    IF (code/=0) GOTO 900
    CALL KSPSetFromOptions(C%Krylov,code)
    IF (code/=0) GOTO 900
    ! Always propagate a failed linear solve to the Newton driver.
    CALL KSPSetErrorIfNotConverged(C%Krylov,PETSC_FALSE,code)
    IF (code/=0) GOTO 900
    C%Ready=.TRUE.
    ierr=MultiphasePETScOK
    RETURN
900 CONTINUE
    ierr=code
    CALL DestroyMultiphasePETSc(C,cleanup)
  END SUBROUTINE

  SUBROUTINE BeginMultiphasePETScAssembly(C,RowScale,ColumnScale,ierr)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: C
    REAL(DP), INTENT(IN) :: RowScale(:),ColumnScale(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=MultiphasePETScInvalidState
    IF (.NOT.C%Ready .OR. C%Poisoned .OR. C%Building) RETURN
    ierr=MultiphasePETScInvalidInput
    IF (SIZE(RowScale)/=C%nUnknown .OR. SIZE(ColumnScale)/=C%nUnknown) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(RowScale)) .OR. .NOT.ALL(IEEE_IS_FINITE(ColumnScale))) RETURN
    IF (ANY(RowScale<Small) .OR. ANY(ColumnScale<Small) .OR. &
         ANY(RowScale>Wide) .OR. ANY(ColumnScale>Wide)) RETURN
    CALL MatZeroEntries(C%A,ierr)
    IF (ierr/=0) THEN
      C%Poisoned=.TRUE.
      RETURN
    END IF
    IF (C%PCReady) THEN
      IF (ANY(C%RowScale/=RowScale) .OR. ANY(C%ColumnScale/=ColumnScale)) C%PCReady=.FALSE.
    END IF
    C%RowScale=RowScale
    C%ColumnScale=ColumnScale
    C%Building=.TRUE.
  END SUBROUTINE

  SUBROUTINE AddMultiphasePETScBlock(C,RowCell,ColumnCell,Block,ierr)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: C
    INTEGER(I4B), INTENT(IN) :: RowCell,ColumnCell
    REAL(DP), INTENT(IN) :: Block(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    PetscInt :: ir(1),jc(1)
    INTEGER :: i,j,bs,lo,hi,rs,cs,k
    REAL(DP) :: v
    ierr=MultiphasePETScInvalidState
    IF (.NOT.C%Ready .OR. C%Poisoned .OR. .NOT.C%Building) RETURN
    ! Until a successful insertion, treat the current assembly as
    ! unusable. Never allow a caller to solve after dropping a block.
    C%Poisoned=.TRUE.
    ierr=MultiphasePETScInvalidInput
    IF (MIN(RowCell,ColumnCell)<1 .OR. MAX(RowCell,ColumnCell)>C%nCell) RETURN
    bs=C%BlockSize
    IF (ANY(SHAPE(Block)/=[bs,bs])) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(Block))) RETURN
    IF (MAXVAL(ABS(Block))>Wide) RETURN
    lo=C%RowPointer(RowCell)
    hi=C%RowPointer(RowCell+1)-1
    IF (.NOT.ANY(C%ColumnCell(lo:hi)==ColumnCell)) RETURN
    rs=(RowCell-1)*bs
    cs=(ColumnCell-1)*bs
    k=0
    DO i=1,bs
      DO j=1,bs
        k=k+1
        v=Block(i,j)*C%ColumnScale(cs+j)/C%RowScale(rs+i)
        IF (.NOT.IEEE_IS_FINITE(v)) RETURN
        IF (ABS(v)>Wide) RETURN
        C%Packed(k)=v
      END DO
    END DO
    ir(1)=INT(RowCell-1,PETSC_INT_KIND)
    jc(1)=INT(ColumnCell-1,PETSC_INT_KIND)
    CALL MatSetValuesBlocked(C%A,1_PETSC_INT_KIND,ir,1_PETSC_INT_KIND,jc,C%Packed,ADD_VALUES,ierr)
    IF (ierr==0) C%Poisoned=.FALSE.
  END SUBROUTINE

  SUBROUTINE SolveMultiphasePETScStep(C,ScaledResidual,dScaled,Stats,ierr,profile,allowReuse)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: C
    REAL(DP), INTENT(IN) :: ScaledResidual(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    TYPE(MultiphasePETScStatistics), INTENT(OUT) :: Stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    KSPConvergedReason :: reason
    PetscInt :: n,its
    PetscReal :: normB,normR
    LOGICAL, OPTIONAL, INTENT(IN) :: profile,allowReuse
    LOGICAL :: timing,reuse,valid
    REAL(DP) :: elapsed
    INTEGER(int64) :: t0,t1,rate
    Stats=MultiphasePETScStatistics()
    timing=.FALSE.
    IF (PRESENT(profile)) timing=profile
    IF (timing) THEN
      CALL SYSTEM_CLOCK(COUNT_RATE=rate)
      timing=rate>0_int64
    END IF
    dScaled=0.0_DP
    ierr=MultiphasePETScInvalidState
    IF (.NOT.C%Ready .OR. C%Poisoned .OR. .NOT.C%Building) RETURN
    ierr=MultiphasePETScInvalidInput
    IF (SIZE(ScaledResidual)/=C%nUnknown .OR. SIZE(dScaled)/=C%nUnknown) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(ScaledResidual))) RETURN
    IF (MAXVAL(ABS(ScaledResidual))>Wide) RETURN
    n=INT(C%nUnknown,PETSC_INT_KIND)
    C%Poisoned=.TRUE.
    IF (timing) CALL SYSTEM_CLOCK(COUNT=t0)
    CALL MatAssemblyBegin(C%A,MAT_FINAL_ASSEMBLY,ierr)
    IF (ierr/=0) RETURN
    CALL MatAssemblyEnd(C%A,MAT_FINAL_ASSEMBLY,ierr)
    IF (timing) THEN
      CALL SYSTEM_CLOCK(COUNT=t1)
      Stats%MatFinalSeconds=REAL(t1-t0,DP)/REAL(rate,DP)
      Stats%ProfileMatFinal=.TRUE.
    END IF
    IF (ierr/=0) RETURN
    C%Building=.FALSE.
    C%Values=-ScaledResidual
    CALL VecSetValues(C%B,n,C%Indices,C%Values,INSERT_VALUES,ierr)
    IF (ierr/=0) RETURN
    CALL VecAssemblyBegin(C%B,ierr)
    IF (ierr/=0) RETURN
    CALL VecAssemblyEnd(C%B,ierr)
    IF (ierr/=0) RETURN
    reuse=.FALSE.
    IF (PRESENT(allowReuse)) THEN
      reuse=allowReuse .AND. C%PCReady .AND. C%PCReuses<2
    END IF
    ! Always solve with the CURRENT assembled A. Only the numerical PC
    ! may be lagged. Retry a failed reused solve once with a fresh PC.
    DO
      ! Re-register the current operator on a fresh retry as well, so
      ! PETSc performs matrix setup again rather than a new-RHS-only solve.
      CALL KSPSetOperators(C%Krylov,C%A,C%A,ierr)
      IF (ierr/=0) RETURN
      CALL VecSet(C%X,0.0_DP,ierr)
      IF (ierr/=0) RETURN
      IF (reuse) THEN
        CALL KSPSetReusePreconditioner(C%Krylov,PETSC_TRUE,ierr)
      ELSE
        CALL KSPSetReusePreconditioner(C%Krylov,PETSC_FALSE,ierr)
      END IF
      IF (ierr/=0) RETURN
      CALL KSPSetInitialGuessNonzero(C%Krylov,PETSC_FALSE,ierr)
      IF (ierr/=0) RETURN
      C%PCReady=.FALSE.
      IF (timing) CALL SYSTEM_CLOCK(COUNT=t0)
      CALL KSPSolve(C%Krylov,C%B,C%X,ierr)
      elapsed=0.0_DP
      IF (timing) THEN
        CALL SYSTEM_CLOCK(COUNT=t1)
        elapsed=REAL(t1-t0,DP)/REAL(rate,DP)
        Stats%KSPSolveSeconds=Stats%KSPSolveSeconds+elapsed
        Stats%ProfileKSP=.TRUE.
      END IF
      IF (reuse) THEN
        Stats%ReuseCalls=Stats%ReuseCalls+1
        Stats%ReuseSeconds=Stats%ReuseSeconds+elapsed
      ELSE
        Stats%FreshCalls=Stats%FreshCalls+1
        Stats%FreshSeconds=Stats%FreshSeconds+elapsed
      END IF
      IF (ierr/=0) RETURN ! PETSc API errors poison the context.
      CALL KSPGetConvergedReason(C%Krylov,reason,ierr)
      IF (ierr/=0) RETURN
      CALL KSPGetIterationNumber(C%Krylov,its,ierr)
      IF (ierr/=0) RETURN
      Stats%ConvergenceReason=reason%v
      Stats%Iterations=Stats%Iterations+INT(its,I4B)
      Stats%RHSNorm=0.0_DP
      Stats%TrueResidualNorm=HUGE(1.0_DP)
      ierr=MultiphasePETScNotConverged
      valid=reason%v>0
      IF (valid) THEN
        ! Independently check the current scaled equation, not a residual
        ! for the matrix used to build the old preconditioner.
        CALL MatMult(C%A,C%X,C%Residual,ierr)
        IF (ierr/=0) RETURN
        CALL VecAXPY(C%Residual,-1.0_DP,C%B,ierr)
        IF (ierr/=0) RETURN
        CALL VecNorm(C%Residual,NORM_INFINITY,normR,ierr)
        IF (ierr/=0) RETURN
        CALL VecNorm(C%B,NORM_INFINITY,normB,ierr)
        IF (ierr/=0) RETURN
        Stats%RHSNorm=normB
        Stats%TrueResidualNorm=normR
        ierr=MultiphasePETScResidualFailure
        valid=ALL(IEEE_IS_FINITE([Stats%RHSNorm,Stats%TrueResidualNorm]))
        IF (valid) valid=normR<=MAX(LinearATol,LinearRTol*normB)
        IF (valid) THEN
          CALL VecGetValues(C%X,n,C%Indices,C%Values,ierr)
          IF (ierr/=0) RETURN
          valid=ALL(IEEE_IS_FINITE(C%Values))
          IF (valid) valid=MAXVAL(ABS(C%Values))<=Wide
          ierr=MultiphasePETScResidualFailure
        END IF
      END IF
      IF (valid) EXIT
      IF (.NOT.reuse) THEN
        C%Poisoned=.FALSE.
        RETURN
      END IF
      reuse=.FALSE.
    END DO
    C%Poisoned=.FALSE.
    C%PCReady=.TRUE.
    IF (reuse) THEN
      C%PCReuses=C%PCReuses+1
      ! A successful but expensive reused solve triggers a fresh PC at
      ! the next Newton iteration. These are deliberately conservative
      ! initial tuning parameters, not changes to convergence tolerances.
      IF (REAL(its,DP)>MAX(2.0_DP*REAL(C%LastFreshIterations,DP), &
           REAL(C%LastFreshIterations,DP)+10.0_DP)) C%PCReady=.FALSE.
    ELSE
      C%PCReuses=0
      C%LastFreshIterations=INT(its,I4B)
    END IF
    dScaled=C%Values
    ierr=MultiphasePETScOK
  END SUBROUTINE

  SUBROUTINE DestroyMultiphasePETSc(C,ierr)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: C
    INTEGER(I4B), INTENT(OUT) :: ierr
    PetscErrorCode :: code
    ierr=0
    C%Ready=.FALSE.
    C%Building=.FALSE.
    C%PCReady=.FALSE.
    C%PCReuses=0
    C%LastFreshIterations=0
    ! Destroy KSP first, since it retains references to the operators.
    IF (C%HasKSP) THEN
      CALL KSPDestroy(C%Krylov,code)
      IF (code==0) C%HasKSP=.FALSE.
      IF (ierr==0) ierr=code
    END IF
    IF (C%HasResidual) THEN
      CALL VecDestroy(C%Residual,code)
      IF (code==0) C%HasResidual=.FALSE.
      IF (ierr==0) ierr=code
    END IF
    IF (C%HasX) THEN
      CALL VecDestroy(C%X,code)
      IF (code==0) C%HasX=.FALSE.
      IF (ierr==0) ierr=code
    END IF
    IF (C%HasB) THEN
      CALL VecDestroy(C%B,code)
      IF (code==0) C%HasB=.FALSE.
      IF (ierr==0) ierr=code
    END IF
    IF (C%HasA) THEN
      CALL MatDestroy(C%A,code)
      IF (code==0) C%HasA=.FALSE.
      IF (ierr==0) ierr=code
    END IF
    IF (ALLOCATED(C%RowPointer)) DEALLOCATE(C%RowPointer)
    IF (ALLOCATED(C%ColumnCell)) DEALLOCATE(C%ColumnCell)
    IF (ALLOCATED(C%Indices)) DEALLOCATE(C%Indices)
    IF (ALLOCATED(C%Values)) DEALLOCATE(C%Values)
    IF (ALLOCATED(C%Packed)) DEALLOCATE(C%Packed)
    IF (ALLOCATED(C%RowScale)) DEALLOCATE(C%RowScale)
    IF (ALLOCATED(C%ColumnScale)) DEALLOCATE(C%ColumnScale)
    C%BlockSize=0
    C%nCell=0
    C%nUnknown=0
    C%Poisoned=ierr/=0
  END SUBROUTINE
END MODULE MultiphasePETSc
