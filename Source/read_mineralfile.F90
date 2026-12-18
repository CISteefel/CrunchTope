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


SUBROUTINE read_mineralfile(nout,nx,ny,nz,readmineral,mineral_index,mineral_id,mineral_name,mineral_name_length,volfracfile,bsafile,lfile_volfrac,lfile_bsa,FileFormatType_volfrac,FileFormatType_bsa,readmin_ssa)
USE crunchtype
USE params
USE flow
USE strings
USE mineral
USE StringUtilities, ONLY: convan

IMPLICIT NONE

!  External variables and arrays

INTEGER(I4B), INTENT(IN)                                                               :: nout
INTEGER(I4B), INTENT(IN)                                                               :: nx
INTEGER(I4B), INTENT(IN)                                                               :: ny
INTEGER(I4B), INTENT(IN)                                                               :: nz
LOGICAL(LGT), INTENT(IN OUT)                                                           :: readmineral
INTEGER(I4B), INTENT(IN OUT)                                                           :: mineral_index
INTEGER(I4B),  INTENT(IN OUT)                                   :: mineral_id(50)
INTEGER(I4B),  INTENT(IN OUT)                                   :: lfile_volfrac(50)
INTEGER(I4B),  INTENT(IN OUT)                                  :: lfile_bsa(50)
CHARACTER (LEN=mls),  INTENT(IN OUT)                            :: mineral_name(50)
INTEGER(I4B),  INTENT(IN OUT)                             :: mineral_name_length(50)
CHARACTER (LEN=mls),  INTENT(IN OUT)                            :: volfracfile(50)
CHARACTER (LEN=mls),  INTENT(IN OUT)                            :: bsafile(50)
CHARACTER (LEN=mls),  INTENT(IN OUT)                           :: FileFormatType_volfrac(50)
CHARACTER (LEN=mls),  INTENT(IN OUT)                          :: FileFormatType_bsa(50)
INTEGER(I4B),  INTENT(IN OUT)                                   :: readmin_ssa(50)

!  Internal variables and arrays

INTEGER(I4B)                                                :: i
INTEGER(I4B)                                                :: id
INTEGER(I4B)                                                :: iff
INTEGER(I4B)                                                :: ids
INTEGER(I4B)                                                :: ls
INTEGER(I4B)                                                :: lzs
INTEGER(I4B)                                                :: mineralname_lzs
INTEGER(I4B)                                                :: nxyz
INTEGER(I4B)                                                :: nlen1
INTEGER(I4B)                                                :: lenformat
CHARACTER (LEN=mls)                                         :: mineralname
INTEGER(I4B)                                                :: dummyboolean
INTEGER(I4B)                                                :: tracer
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                     :: mineral_id_dum
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                     :: lfile_volfrac_dum
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                     :: lfile_bsa_dum
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                     :: mineralname_dum
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                     :: mineralname_lzs_dum
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                     :: volfracfile_dum
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                     :: bsafile_dum
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                     :: FileFormatType_volfrac_dum
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                     :: FileFormatType_bsa_dum
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                     :: readmin_ssa_dum
INTEGER(I4B)                                                :: dummy

nxyz = nx*ny*nz
!volfracfile = ' '
!bsafile = ' '
!mineral_index = 0
tracer = 0
dummy = size(umin)

IF (ALLOCATED(mineral_id_dum)) THEN
  DEALLOCATE(mineral_id_dum)
ENDIF
ALLOCATE(mineral_id_dum(50))

IF (ALLOCATED(mineralname_dum)) THEN
  DEALLOCATE(mineralname_dum)
ENDIF
ALLOCATE(mineralname_dum(50))

IF (ALLOCATED(mineralname_lzs_dum)) THEN
  DEALLOCATE(mineralname_lzs_dum)
ENDIF
ALLOCATE(mineralname_lzs_dum(50))

IF (ALLOCATED(volfracfile_dum)) THEN
  DEALLOCATE(volfracfile_dum)
ENDIF
ALLOCATE(volfracfile_dum(50))

IF (ALLOCATED(bsafile_dum)) THEN
  DEALLOCATE(bsafile_dum)
ENDIF
ALLOCATE(bsafile_dum(50))

IF (ALLOCATED(lfile_volfrac_dum)) THEN
  DEALLOCATE(lfile_volfrac_dum)
ENDIF
ALLOCATE(lfile_volfrac_dum(50))

IF (ALLOCATED(lfile_bsa_dum)) THEN
  DEALLOCATE(lfile_bsa_dum)
ENDIF
ALLOCATE(lfile_bsa_dum(50))

IF (ALLOCATED(FileFormatType_volfrac_dum)) THEN
  DEALLOCATE(FileFormatType_volfrac_dum)
ENDIF
ALLOCATE(FileFormatType_volfrac_dum(50))

IF (ALLOCATED(FileFormatType_bsa_dum)) THEN
  DEALLOCATE(FileFormatType_bsa_dum)
ENDIF
ALLOCATE(FileFormatType_bsa_dum(50))

IF (ALLOCATED(readmin_ssa_dum)) THEN
  DEALLOCATE(readmin_ssa_dum)
ENDIF
ALLOCATE(readmin_ssa_dum(50))

REWIND nout

10  READ(nout,'(a)',END=1000) zone
tracer = tracer + 1
nlen1 = LEN(zone)
!!CALL majuscules(zone,nlen1)
id = 1
iff = mls
CALL sschaine(zone,id,iff,ssch,ids,ls)

IF(ls /= 0) THEN
  lzs=ls
  CALL convan(ssch,lzs,res)
  
  IF (ssch == 'read_mineral_file' .OR. ssch =='read_mineral_dataset') THEN
  
  readmineral = .true.

!  Looking for a mineral name

    
!  Looking for mineral volume fraction file name
    
  id = ids + ls
  CALL sschaine(zone,id,iff,ssch,ids,ls)
  IF(ls /= 0) THEN
    lzs=ls
    CALL stringtype(ssch,lzs,res)
    mineralname = ssch
    mineralname_lzs = lzs
    
    i = 0
    DO WHILE (i /= size(umin))
    i = i+1
    IF (mineralname == umin(i)) THEN
    dummyboolean = 1
    exit
    ENDIF
    END DO
    IF (dummyboolean == 1) THEN
    mineral_index = mineral_index + 1
    mineral_id_dum(mineral_index) = i
    mineralname_dum(mineral_index) = mineralname
    mineralname_lzs_dum(mineral_index) = lzs
    dummyboolean = 0
    WRITE(*,*)
    WRITE(*,*) ' Mineral distribution of ', mineralname(1: mineralname_lzs), ' initialized from file.'
    WRITE(*,*)
    ELSE
    WRITE(*,*)
    WRITE(*,*) ' Could not find mineral ', mineralname(1: mineralname_lzs), ' specified in read_mineral_file...'
    WRITE(*,*)
    STOP
    ENDIF
  
    
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    IF(ls /= 0) THEN
      lzs=ls
      CALL stringtype(ssch,lzs,res)
      volfracfile_dum(mineral_index) = ssch
      lfile_volfrac_dum(mineral_index) = ls
  
!!  *****************************************************************
!!    Now, check for a file format for mineral volume fraction
      id = ids + ls
      CALL sschaine(zone,id,iff,ssch,ids,ls)
      lenformat = ls
      CALL majuscules(ssch,lenformat)
      IF (ls /= 0) THEN
        IF (ssch == 'singlecolumn') THEN
          FileFormatType_volfrac_dum(mineral_index) = 'SingleColumn'
        ELSE IF (ssch == 'continuousread') THEN
          FileFormatType_volfrac_dum(mineral_index) = 'ContinuousRead'
        ELSE IF (ssch == 'unformatted') THEN
          FileFormatType_volfrac_dum(mineral_index) = 'Unformatted' 
        ELSE IF (ssch == 'distanceplusvariable' .OR. ssch == 'fullform' .OR. ssch == 'full') THEN
          FileFormatType_volfrac_dum(mineral_index) = 'FullForm'    
        ELSE IF (ssch == 'singlefile3d') THEN
          FileFormatType_volfrac_dum(mineral_index) = 'SingleFile3D'
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' File format not recognized: ', ssch(1:lenformat)
          WRITE(*,*)
          READ(*,*)
          STOP
        ENDIf
      ELSE    !! No file format provided, so assume default
        FileFormatType_volfrac_dum(mineral_index) = 'SingleColumn'
      ENDIF

      !!  *****************************************************************
      !!    Now, check for a type of surface area

      id = ids + ls
      CALL sschaine(zone,id,iff,ssch,ids,ls)
      IF(ls /= 0) THEN
        lzs=ls
        CALL convan(ssch,lzs,res)
    
        IF (ssch == 'bsa' ) THEN
          readmin_ssa_dum(mineral_index) = 0
        ELSEIF (ssch == 'ssa' ) THEN
          readmin_ssa_dum(mineral_index) = 1
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' Surface area type not recognized: ', ssch(1:lenformat)
          WRITE(*,*)
          READ(*,*)
          STOP
        ENDIF   



!!  *****************************************************************

    !  Looking for mineral bsa file name
    
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    IF(ls /= 0) THEN
      lzs=ls
      CALL stringtype(ssch,lzs,res)
      bsafile_dum(mineral_index) = ssch
      lfile_bsa_dum(mineral_index) = ls

    !!  *****************************************************************
!!    Now, check for a file format for mineral bsa
      id = ids + ls
      CALL sschaine(zone,id,iff,ssch,ids,ls)
      lenformat = ls
      CALL majuscules(ssch,lenformat)
      IF (ls /= 0) THEN
        IF (ssch == 'singlecolumn') THEN
          FileFormatType_bsa_dum(mineral_index) = 'SingleColumn'
        ELSE IF (ssch == 'continuousread') THEN
          FileFormatType_bsa_dum(mineral_index) = 'ContinuousRead'
        ELSE IF (ssch == 'unformatted') THEN
          FileFormatType_bsa_dum(mineral_index) = 'Unformatted' 
        ELSE IF (ssch == 'distanceplusvariable' .OR. ssch == 'fullform' .OR. ssch == 'full') THEN
          FileFormatType_bsa_dum(mineral_index) = 'FullForm'    
        ELSE IF (ssch == 'singlefile3d') THEN
          FileFormatType_bsa_dum(mineral_index) = 'SingleFile3D'
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' File format not recognized: ', ssch(1:lenformat)
          WRITE(*,*)
          READ(*,*)
          STOP
        ENDIf
      ELSE    !! No file format provided, so assume default
        FileFormatType_bsa_dum(mineral_index) = 'SingleColumn'
      ENDIF

  mineral_id = mineral_id_dum
  volfracfile = volfracfile_dum
  lfile_volfrac = lfile_volfrac_dum
  FileFormatType_volfrac = FileFormatType_volfrac_dum
  bsafile = bsafile_dum
  lfile_bsa = lfile_bsa_dum
  FileFormatType_bsa = FileFormatType_bsa_dum
  mineral_name = mineralname_dum
  mineral_name_length = mineralname_lzs_dum
  readmin_ssa = readmin_ssa_dum

    

    ELSE
      WRITE(*,*)
      WRITE(*,*) ' No file name for mineral surface area for ', mineralname(1: mineralname_lzs),' in "read_mineral_file" in initial_condition section '
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF

  ELSE
    WRITE(*,*)
    WRITE(*,*) ' Information on mineral surface area for ', mineralname(1: mineralname_lzs),' in "read_mineral_file" not specified. '
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF




    ELSE
      WRITE(*,*)
      WRITE(*,*) ' No file name for volfrac for ', mineralname(1: mineralname_lzs),' in "read_mineral_file" in initial_condition section '
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    
  ELSE
  WRITE(*,*)
  WRITE(*,*) ' No information provided in "read_mineralfile" in initial_condition section '
  WRITE(*,*)
  READ(*,*)
  ENDIF  

  ELSE
    GO TO 10
  END IF
  GO TO 10

  
  
ELSE         ! No string found
  ! WRITE(*,*)
  ! WRITE(*,*) ' Information on VG alpha must be provided. '
  ! WRITE(*,*)
  ! READ(*,*)
  ! STOP
  GO TO 10
END IF



1000 RETURN
END SUBROUTINE read_mineralfile
