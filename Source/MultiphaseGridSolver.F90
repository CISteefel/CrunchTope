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
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE
  ! Bridge between the standalone finite-volume assembler and the
  ! validated Newton and PETSc kernels. Caller owns PetscInitialize and
  ! PetscFinalize. A context is reused across Newton iterations for a
  ! fixed graph, destroyed at the end. No dense matrix is allocated.
  ! Caller selects fixed row/column scales and bounds; commits the
  ! returned trial mineral fractions and accepted inventories only
  ! after a successful timestep. No legacy state is modified.
  INTEGER(I4B), PARAMETER, PUBLIC :: GridSolveOK=0,GridSolveInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: GridSolveAssemblyFailure=2,GridSolveNonlinearFailure=3,GridSolvePETScFailure=4

  TYPE, PUBLIC :: MultiphaseGridSolveStatistics
    TYPE(MultiphaseNewtonStatistics) :: Newton
    INTEGER(I4B) :: LastAssemblyStatus=0,LastPETScStatus=0,LastNewtonStatus=0
    INTEGER(I4B) :: KSPSolves=0,KSPIterations=0
    REAL(DP) :: MaxLinearResidual=0.0_DP
    CHARACTER(96) :: FailedKernel=''
    INTEGER(I4B) :: FailedCell=0,FailedFace=0,FailedReservoir=0,KernelError=0
  END TYPE

  PUBLIC :: SolveAssembledPETScStep,SolveMultiphaseGrid

CONTAINS

  SUBROUTINE SolveAssembledPETScStep(context,graph,r,rowScale,columnScale,dScaled,stats,ierr)
    TYPE(MultiphasePETScContext), INTENT(INOUT) :: context
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: rowScale(:),columnScale(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    TYPE(MultiphasePETScStatistics), INTENT(OUT) :: stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,neq,i,k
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
    CALL BeginMultiphasePETScAssembly(context,rowScale,columnScale,ierr)
    IF (ierr/=MultiphasePETScOK) RETURN
    DO i=1,graph%nCell
      DO k=graph%RowPointer(i),graph%RowPointer(i+1)-1
        CALL AddMultiphasePETScBlock(context,INT(i,I4B),graph%ColumnCell(k),r%Block(:,:,k),ierr)
        IF (ierr/=MultiphasePETScOK) RETURN
      END DO
    END DO
    CALL SolveMultiphasePETScStep(context,r%Residual/rowScale,dScaled,stats,ierr)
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
    REAL(DP), ALLOCATABLE :: work(:)
    INTEGER(I4B) :: code,cleanup
    INTEGER :: allocError

    stats=MultiphaseGridSolveStatistics()
    ierr=GridSolveInvalid
    IF (.NOT.graph%Ready .OR. .NOT.old%Ready) RETURN
    IF (.NOT.ALLOCATED(graph%RowPointer) .OR. .NOT.ALLOCATED(graph%ColumnCell)) RETURN
    IF (SIZE(x)/=graph%nCell*graph%Layout%nEquation) RETURN
    ALLOCATE(work(SIZE(x)),STAT=allocError)
    IF (allocError/=0) RETURN
    work=x
    CALL InitializeMultiphasePETSc(context,graph%Layout%nEquation,graph%RowPointer,graph%ColumnCell,code)
    stats%LastPETScStatus=code
    IF (code/=MultiphasePETScOK) THEN
      CALL DestroyMultiphasePETSc(context,cleanup)
      ierr=GridSolvePETScFailure
      RETURN
    END IF
    CALL SolveMultiphaseNewton(work,rowScale,columnScale,lower,upper,maxCorrection,options, &
         ResidualCallback,LinearCallback,stats%Newton,code)
    stats%LastNewtonStatus=code
    ierr=GridSolveNonlinearFailure
    IF (code==MultiphaseNewtonOK) THEN
      CALL AssembleMultiphase(g,graph,old,work,dtSec,.FALSE.,final,code)
      CALL RecordAssembly(final,code)
      ierr=GridSolveAssemblyFailure
      IF (code==AssemblyOK) ierr=GridSolveOK
    END IF
    CALL DestroyMultiphasePETSc(context,cleanup)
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
      R=0.0_DP
      CALL AssembleMultiphase(g,graph,old,v,dtSec,.FALSE.,trial,status)
      CALL RecordAssembly(trial,status)
      IF (status==AssemblyOK) R=trial%Residual
    END SUBROUTINE

    SUBROUTINE LinearCallback(v,scaledR,rs,cs,dScaled,status)
      REAL(DP), INTENT(IN) :: v(:),scaledR(:),rs(:),cs(:)
      REAL(DP), INTENT(OUT) :: dScaled(:)
      INTEGER(I4B), INTENT(OUT) :: status
      TYPE(MultiphasePETScStatistics) :: ksp
      dScaled=0.0_DP
      CALL AssembleMultiphase(g,graph,old,v,dtSec,.TRUE.,trial,status)
      CALL RecordAssembly(trial,status)
      IF (status/=AssemblyOK) RETURN
      ! Same current trial state, same residual used by Newton.
      IF (MAXVAL(ABS(trial%Residual/rs-scaledR)/MAX(1.0_DP,ABS(scaledR)))>1.0E-12_DP) THEN
        status=AssemblyKernelFailure
        stats%LastAssemblyStatus=status
        stats%FailedKernel='residual mismatch between residual and Jacobian callback'
        RETURN
      END IF
      CALL SolveAssembledPETScStep(context,graph,trial,rs,cs,dScaled,ksp,status)
      stats%LastPETScStatus=status
      IF (status/=MultiphasePETScOK) RETURN
      stats%KSPSolves=stats%KSPSolves+1
      stats%KSPIterations=stats%KSPIterations+ksp%Iterations
      stats%MaxLinearResidual=MAX(stats%MaxLinearResidual,ksp%TrueResidualNorm)
    END SUBROUTINE
  END SUBROUTINE SolveMultiphaseGrid
END MODULE MultiphaseGridSolver
