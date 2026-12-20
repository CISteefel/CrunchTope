!!! *** Copyright Notice ***
!!! �CrunchFlow�, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory 
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy).� All rights reserved.
!!!�
!!! If you have questions about your rights to use or distribute this software, please contact 
!!! Berkeley Lab's Innovation & Partnerships Office at��IPO@lbl.gov.
!!!�
!!! NOTICE.� This Software was developed under funding from the U.S. Department of Energy and the U.S. Government 
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting 
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public, 
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! �CrunchFlow�, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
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

!!!      ****************************************
    
SUBROUTINE CrunchPETScInitializeChemistry(nx,ny,nz,neqn,xvec,bvec,amatpetsc,userC,ierr)
USE crunchtype
USE solver, ONLY: xn,fxx

#include <petscversion.h>
#include <petsc/finclude/petsc.h>
USE petsc

IMPLICIT NONE

! External variables and arrays

INTEGER(I4B), INTENT(IN)         :: nx,ny,nz,neqn
PetscErrorCode, INTENT(IN OUT)   :: ierr
PetscFortranAddr, INTENT(IN OUT) :: userC(*)
Mat, INTENT(IN OUT)              :: amatpetsc
Vec, INTENT(IN OUT)              :: bvec,xvec

! Local PETSc variables

PetscInt :: petscBlockSize,np,linefil
PC       :: pc
KSP      :: ksp

petscBlockSize = neqn
np = petscBlockSize*nx*ny*nz

! Number of nonzero blocks per block row

IF (ny == 1 .AND. nz == 1) THEN       ! 1D problem (X direction)
  linefil = 3
ELSE IF (ny > 1 .AND. nz > 1) THEN    ! 3D problem
  linefil = 7
  WRITE(*,*)
  WRITE(*,*) ' 3D not yet allowed for GIMRT calculation'
  WRITE(*,*)
  CALL PetscFinalize(ierr)
  STOP
ELSE                                ! 2D problem
  linefil = 5
END IF

! Use uniform block-row preallocation (no per-row nnz array).
#if PETSC_VERSION_LT(3,22,0)
CALL MatCreateSeqBAIJ(PETSC_COMM_SELF,petscBlockSize,np,np,linefil,PETSC_NULL_INTEGER,amatpetsc,ierr)
#else
CALL MatCreateSeqBAIJ(PETSC_COMM_SELF,petscBlockSize,np,np,linefil,PETSC_NULL_INTEGER_ARRAY,amatpetsc,ierr)
#endif
CALL MatSetOption(amatpetsc,MAT_ROW_ORIENTED,PETSC_FALSE,ierr)

! Wrap CrunchFlow's existing arrays; they must remain allocated while used by PETSc.
CALL VecCreateSeqWithArray(PETSC_COMM_SELF,petscBlockSize,np,fxx,bvec,ierr)
CALL VecCreateSeqWithArray(PETSC_COMM_SELF,petscBlockSize,np,xn,xvec,ierr)

CALL KSPCreate(PETSC_COMM_SELF,ksp,ierr)
CALL KSPSetFromOptions(ksp,ierr)
CALL KSPGetPC(ksp,pc,ierr)

! Retain the existing context-array layout used by the other solver routines.
userC(1) = amatpetsc%v
userC(2) = bvec%v
userC(3) = xvec%v
userC(5) = pc%v
userC(6) = ksp%v

END SUBROUTINE CrunchPETScInitializeChemistry
