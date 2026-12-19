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

SUBROUTINE read_mineralfile(nout,nx,ny,nz,nrct,mineralFromFile)
USE crunchtype
USE params
USE flow
USE strings
USE mineral
USE StringUtilities, ONLY: convan
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
IMPLICIT NONE

INTEGER(I4B), INTENT(IN) :: nout, nx, ny, nz, nrct
LOGICAL(LGT), INTENT(OUT) :: mineralFromFile(nrct)

! Original mineral dataset option: Lucien Stolze, June 2023.
! Each input record describes ONE mineral. There is no need to keep
! separate arrays of mineral names, file names, file formats, or lengths.
INTEGER(I4B) :: min_id, i, id, iff, ids, ls, lzs, ios
INTEGER(I4B) :: jx, jy, jz
LOGICAL(LGT) :: input_is_ssa
CHARACTER(LEN=mls) :: min_name, vv_file, area_file
CHARACTER(LEN=mls) :: vv_format, area_format
CHARACTER(LEN=mls) :: record, token
CHARACTER(LEN=1) :: token_type
REAL(DP) :: mineral_density

! Temporary input field for one mineral. Its units depend on the file
! being read. The permanent array "area" is ALWAYS bulk surface area.
REAL(DP), ALLOCATABLE :: input_field(:,:,:)

mineralFromFile = .FALSE.

REWIND nout

read_records: DO
  READ(nout,'(a)',IOSTAT=ios) record
  IF (IS_IOSTAT_END(ios)) EXIT read_records
  IF (ios /= 0) ERROR STOP 'Error reading mineral distribution input'

  id = 1
  iff = mls
  CALL sschaine(record,id,iff,token,ids,ls)
  IF (ls == 0) CYCLE read_records

  lzs = ls
  CALL convan(token,lzs,token_type)
  IF (token /= 'read_mineral_file' .AND. token /= 'read_mineral_dataset') CYCLE read_records

  ! Mineral name and index among the minerals included in this run.
  CALL next_token()
  IF (ls == 0) ERROR STOP 'Missing mineral name in read_mineral_file'

  lzs = ls
  CALL stringtype(token,lzs,token_type)
  min_name = token

  min_id = 0
  DO i = 1,nrct
    IF (min_name == umin(i)) THEN
      min_id = i
      EXIT
    END IF
  END DO

  IF (min_id == 0) THEN
    WRITE(*,*) ' Mineral not found in this run: ', TRIM(min_name)
    ERROR STOP 'Invalid mineral in read_mineral_file'
  END IF

  IF (mineralFromFile(min_id)) THEN
    WRITE(*,*) ' Repeated mineral distribution record for ', TRIM(min_name)
    ERROR STOP 'Duplicate read_mineral_file record'
  END IF

  ! Volume fraction file and format.
  CALL next_token()
  IF (ls == 0) CALL missing_field('Volume fraction file name')
  lzs = ls
  CALL stringtype(token,lzs,token_type)
  vv_file = token

  ! The volume fraction format is optional. If the next token is SSA
  ! or BSA, it is the surface area type, and Values is the default format.
  CALL next_token()
  IF (ls == 0) CALL missing_field('Surface area type (SSA or BSA)')
  lzs = ls
  CALL majuscules(token,lzs)

  IF (token == 'ssa' .OR. token == 'bsa') THEN
    vv_format = 'Values'
  ELSE
    CALL parse_format(vv_format)
    CALL next_token()
    IF (ls == 0) CALL missing_field('Surface area type (SSA or BSA)')
  END IF

  ! Surface area input type:
  ! SSA = m2 mineral / g mineral
  ! BSA = m2 mineral / m3 bulk porous medium
  lzs = ls
  CALL convan(token,lzs,token_type)

  SELECT CASE (token)
  CASE ('ssa')
    input_is_ssa = .TRUE.
  CASE ('bsa')
    input_is_ssa = .FALSE.
  CASE DEFAULT
    WRITE(*,*) ' Unrecognized surface area type: ', TRIM(token)
    ERROR STOP 'Expected SSA or BSA in read_mineral_file'
  END SELECT

  ! Surface area file and its own (independent) format.
  CALL next_token()
  IF (ls == 0) CALL missing_field('Surface area file name')
  lzs = ls
  CALL stringtype(token,lzs,token_type)
  area_file = token

  CALL next_token()
  CALL parse_format(area_format)

  IF (.NOT. ALLOCATED(input_field)) ALLOCATE(input_field(nx,ny,nz))

  ! Volume fraction: m3 mineral / m3 bulk porous medium.
  CALL read_grid(vv_file,vv_format,input_field)
  IF (ANY(input_field > 1.0_DP)) THEN
    WRITE(*,*) ' Volume fraction exceeds one for ', TRIM(min_name)
    ERROR STOP 'Invalid mineral volume fraction'
  END IF

  volfx(min_id,1:nx,1:ny,1:nz) = input_field

  ! Read surface area without assigning SSA to the BSA array "area".
  CALL read_grid(area_file,area_format,input_field)

  ! wtmin is g/mol; volmol is m3 mineral/mol.
  ! Their ratio is mineral density in g/m3 mineral.
  IF (.NOT. ieee_is_finite(wtmin(min_id)) .OR. .NOT. ieee_is_finite(volmol(min_id))) THEN
    WRITE(*,*) ' Non-finite molecular weight or molar volume for ', TRIM(min_name)
    ERROR STOP 'Invalid mineral density'
  END IF
  IF (wtmin(min_id) <= 0.0_DP .OR. volmol(min_id) <= 0.0_DP) THEN
    WRITE(*,*) ' Invalid molecular weight or molar volume for ', TRIM(min_name)
    ERROR STOP 'Invalid mineral density'
  END IF
  mineral_density = wtmin(min_id)/volmol(min_id)

  IF (input_is_ssa) THEN

    ! Preserve the input SSA, including where a mineral is absent.
    ! BSA = volume fraction * SSA * mineral density.
    specificByGrid(min_id,1:nx,1:ny,1:nz) = input_field
    area(min_id,1:nx,1:ny,1:nz) = volfx(min_id,1:nx,1:ny,1:nz) * input_field * mineral_density

  ELSE

    ! Input is already BSA. Do NOT convert it to BSA a second time.
    area(min_id,1:nx,1:ny,1:nz) = input_field

    ! Recover SSA only where mineral volume is positive. At zero volume
    ! SSA is undefined from BSA; retain the condition-level SSA default.
    ! Directly specified nonzero BSA at zero mineral volume is preserved.
    DO jz = 1,nz
      DO jy = 1,ny
        DO jx = 1,nx
          IF (volfx(min_id,jx,jy,jz) > 0.0_DP) THEN
            specificByGrid(min_id,jx,jy,jz) = input_field(jx,jy,jz) / &
                                            (volfx(min_id,jx,jy,jz)*mineral_density)
          END IF
        END DO
      END DO
    END DO

  END IF

  ! Initial volume history must match the volume fraction just read.
  VolumeLastTimeStep(min_id,1:nx,1:ny,1:nz) = volfx(min_id,1:nx,1:ny,1:nz)
  mineralFromFile(min_id) = .TRUE.

  WRITE(*,*)
  WRITE(*,*) ' Mineral distribution of ', TRIM(min_name), ' initialized from file.'
  WRITE(*,*)

END DO read_records

IF (ALLOCATED(input_field)) DEALLOCATE(input_field)

CONTAINS

! Advance to the next token in the current input record.
SUBROUTINE next_token()
  id = ids + ls
  CALL sschaine(record,id,iff,token,ids,ls)
END SUBROUTINE next_token

! Both files accept the same two ASCII formats, independently of each
! other. Legacy format names are accepted as aliases.
SUBROUTINE parse_format(format_name)
  CHARACTER(LEN=mls), INTENT(OUT) :: format_name
  INTEGER(I4B) :: lenformat

  IF (ls == 0) THEN
    format_name = 'Values'
    RETURN
  END IF

  lenformat = ls
  CALL majuscules(token,lenformat)

  SELECT CASE (token)
  CASE ('values','singlecolumn','continuousread','singlefile3d')
    format_name = 'Values'
  CASE ('coordinates','distanceplusvariable','fullform','full')
    format_name = 'Coordinates'
  CASE ('unformatted')
    WRITE(*,*) ' Binary mineral distribution files are no longer supported.'
    WRITE(*,*) ' Convert the data to ASCII and use Values or Coordinates.'
    ERROR STOP 'Unformatted mineral distribution file format removed'
  CASE DEFAULT
    WRITE(*,*) ' File format not recognized: ', TRIM(token)
    WRITE(*,*) ' Supported ASCII formats: Values (default), Coordinates.'
    ERROR STOP 'Invalid mineral distribution file format'
  END SELECT
END SUBROUTINE parse_format

! Read one mineral field in ASCII. X varies fastest, then Y, then Z.
SUBROUTINE read_grid(file_name,file_format,field)
  CHARACTER(LEN=*), INTENT(IN) :: file_name, file_format
  REAL(DP), INTENT(OUT) :: field(nx,ny,nz)
  INTEGER(I4B) :: unit, status_io, ix, iy, iz
  REAL(DP) :: xdum, ydum, zdum
  CHARACTER(LEN=512) :: io_message

  OPEN(NEWUNIT=unit,FILE=TRIM(file_name),STATUS='OLD',ACTION='READ', &
       FORM='FORMATTED',IOSTAT=status_io,IOMSG=io_message)
  IF (status_io /= 0) CALL file_error('opening',file_name,io_message)

  ! Invalid sentinel also detects list-directed null or missing values.
  field = -1.0_DP

  SELECT CASE (file_format)

  CASE ('Values')
    ! One value per line or multiple whitespace-separated values per line.
    ! Fortran array order is X fastest, then Y, then Z.
    READ(unit,*,IOSTAT=status_io,IOMSG=io_message) field
    IF (status_io /= 0) CALL file_error('reading',file_name,io_message)

  CASE ('Coordinates')
    ! Retain the original FullForm convention: X, Y, Z, value.
    ! Coordinates are informational; the records must be in grid order.
    DO iz = 1,nz
      DO iy = 1,ny
        DO ix = 1,nx
          READ(unit,*,IOSTAT=status_io,IOMSG=io_message) xdum,ydum,zdum,field(ix,iy,iz)
          IF (status_io /= 0) CALL file_error('reading',file_name,io_message)
        END DO
      END DO
    END DO

  CASE DEFAULT
    ERROR STOP 'Invalid format passed to read_grid'
  END SELECT

  CLOSE(unit,IOSTAT=status_io,IOMSG=io_message)
  IF (status_io /= 0) CALL file_error('closing',file_name,io_message)

  IF (ANY(.NOT. ieee_is_finite(field)) .OR. ANY(field < 0.0_DP)) THEN
    WRITE(*,*) ' Missing, negative, or non-finite mineral data in ', TRIM(file_name)
    ERROR STOP 'Invalid mineral distribution data'
  END IF
END SUBROUTINE read_grid

SUBROUTINE missing_field(message)
  CHARACTER(LEN=*), INTENT(IN) :: message

  WRITE(*,*) ' Missing ', TRIM(message), ' for ', TRIM(min_name)
  ERROR STOP 'Incomplete read_mineral_file record'
END SUBROUTINE missing_field

SUBROUTINE file_error(operation,file_name,message)
  CHARACTER(LEN=*), INTENT(IN) :: operation, file_name, message

  WRITE(*,*) ' Error ', TRIM(operation), ' mineral file: ', TRIM(file_name)
  WRITE(*,*) ' Mineral: ', TRIM(min_name)
  WRITE(*,*) ' ', TRIM(message)
  ERROR STOP 'Mineral file I/O error'
END SUBROUTINE file_error

END SUBROUTINE read_mineralfile
