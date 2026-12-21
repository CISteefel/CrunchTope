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
    
SUBROUTINE CrunchPETScInitializeDiffusion(nx,ny,nz,xvecD,bvecD,amatD,userD,ierr)
USE crunchtype
USE solver, ONLY: XvecCrunchD,BvecCrunchD
USE transport, ONLY: aDD,bDD,cDD,dDD,eDD,fDD,gDD,hDD,iDD

#include <petscversion.h>
#include <petsc/finclude/petsc.h>
USE petsc

IMPLICIT NONE

! External variables and arrays

INTEGER(I4B), INTENT(IN)        :: nx,ny,nz
PetscErrorCode, INTENT(IN OUT)   :: ierr
PetscFortranAddr, INTENT(IN OUT) :: userD(*)
Mat, INTENT(IN OUT)              :: amatD
Vec, INTENT(IN OUT)              :: bvecD,xvecD

! Local PETSc variables

PetscInt :: nxyz,linefil
PetscInt, PARAMETER :: blockSize = 1
PC       :: pc
KSP      :: ksp

nxyz = INT(nx,KIND(nxyz))*ny*nz

! Any existing PETSc vectors using these arrays must have been destroyed
! before reallocating the backing storage.

IF (ALLOCATED(XvecCrunchD)) DEALLOCATE(XvecCrunchD)
ALLOCATE(XvecCrunchD(0:nxyz-1))

IF (ALLOCATED(BvecCrunchD)) DEALLOCATE(BvecCrunchD)
ALLOCATE(BvecCrunchD(0:nxyz-1))

! Uniform nonzero count per row

IF (ny == 1 .AND. nz == 1) THEN       ! 1D problem (X direction)
  linefil = 3
ELSE IF (ny > 1 .AND. nz > 1) THEN    ! 3D problem
  linefil = 7
ELSE                                ! 2D problem
  linefil = 5
END IF

#if PETSC_VERSION_LT(3,22,0)
CALL MatCreateSeqAIJ(PETSC_COMM_SELF,nxyz,nxyz,linefil,PETSC_NULL_INTEGER,amatD,ierr)
#else
CALL MatCreateSeqAIJ(PETSC_COMM_SELF,nxyz,nxyz,linefil,PETSC_NULL_INTEGER_ARRAY,amatD,ierr)
#endif
CALL MatSetOption(amatD,MAT_ROW_ORIENTED,PETSC_FALSE,ierr)

CALL VecCreateSeqWithArray(PETSC_COMM_SELF,blockSize,nxyz,BvecCrunchD,bvecD,ierr)
CALL VecCreateSeqWithArray(PETSC_COMM_SELF,blockSize,nxyz,XvecCrunchD,xvecD,ierr)

CALL KSPCreate(PETSC_COMM_SELF,ksp,ierr)
CALL KSPSetFromOptions(ksp,ierr)
CALL KSPGetPC(ksp,pc,ierr)

! Retain the existing context-array layout.

userD(1) = amatD%v
userD(2) = bvecD%v
userD(3) = xvecD%v
userD(5) = pc%v
userD(6) = ksp%v

! Allocate diffusion coefficient arrays using the existing grid logic.

IF (nx > 1 .AND. ny == 1 .AND. nz == 1) THEN            ! 1D case
  IF (ALLOCATED(aDD)) DEALLOCATE(aDD)
  ALLOCATE(aDD(nx,ny,nz))
  IF (ALLOCATED(bDD)) DEALLOCATE(bDD)
  ALLOCATE(bDD(nx,ny,nz))
  IF (ALLOCATED(cDD)) DEALLOCATE(cDD)
  ALLOCATE(cDD(nx,ny,nz))
ELSE IF (ny > 1 .AND. nz > 1) THEN     ! 3D case
  IF (ALLOCATED(aDD)) DEALLOCATE(aDD)
  ALLOCATE(aDD(nx,ny,nz))
  IF (ALLOCATED(bDD)) DEALLOCATE(bDD)
  ALLOCATE(bDD(nx,ny,nz))
  IF (ALLOCATED(cDD)) DEALLOCATE(cDD)
  ALLOCATE(cDD(nx,ny,nz))
  IF (ALLOCATED(dDD)) DEALLOCATE(dDD)
  ALLOCATE(dDD(nx,ny,nz))
  IF (ALLOCATED(eDD)) DEALLOCATE(eDD)
  ALLOCATE(eDD(nx,ny,nz))
  IF (ALLOCATED(fDD)) DEALLOCATE(fDD)
  ALLOCATE(fDD(nx,ny,nz))
  IF (ALLOCATED(gDD)) DEALLOCATE(gDD)
  ALLOCATE(gDD(nx,ny,nz))
  IF (ALLOCATED(hDD)) DEALLOCATE(hDD)
  ALLOCATE(hDD(nx,ny,nz))
  IF (ALLOCATED(iDD)) DEALLOCATE(iDD)
  ALLOCATE(iDD(nx,ny,nz))
ELSE
  IF (ny > 1 .AND. nz == 1) THEN
    IF (ALLOCATED(aDD)) DEALLOCATE(aDD)
    ALLOCATE(aDD(nx,ny,nz))
    IF (ALLOCATED(bDD)) DEALLOCATE(bDD)
    ALLOCATE(bDD(nx,ny,nz))
    IF (ALLOCATED(cDD)) DEALLOCATE(cDD)
    ALLOCATE(cDD(nx,ny,nz))
    IF (ALLOCATED(dDD)) DEALLOCATE(dDD)
    ALLOCATE(dDD(nx,ny,nz))
    IF (ALLOCATED(eDD)) DEALLOCATE(eDD)
    ALLOCATE(eDD(nx,ny,nz))
    IF (ALLOCATED(fDD)) DEALLOCATE(fDD)
    ALLOCATE(fDD(nx,ny,nz))
  ELSE
    IF (ALLOCATED(aDD)) DEALLOCATE(aDD)
    ALLOCATE(aDD(nx,ny,nz))
    IF (ALLOCATED(bDD)) DEALLOCATE(bDD)
    ALLOCATE(bDD(nx,ny,nz))
    IF (ALLOCATED(cDD)) DEALLOCATE(cDD)
    ALLOCATE(cDD(nx,ny,nz))
    IF (ALLOCATED(gDD)) DEALLOCATE(gDD)
    ALLOCATE(gDD(nx,ny,nz))
    IF (ALLOCATED(hDD)) DEALLOCATE(hDD)
    ALLOCATE(hDD(nx,ny,nz))
    IF (ALLOCATED(iDD)) DEALLOCATE(iDD)
    ALLOCATE(iDD(nx,ny,nz))
  END IF
END IF

END SUBROUTINE CrunchPETScInitializeDiffusion
