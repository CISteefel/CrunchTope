!!! *** Copyright Notice ***
!!! “CrunchFlow”, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory 
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved.
!!! 
!!! If you have questions about your rights to use or distribute this software, please contact 
!!! Berkeley Lab's Innovation & Partnerships Office at  IPO@lbl.gov.
!!! 
!!! NOTICE.  This Software was developed under funding from the U.S. Department of Energy and the U.S. Government 
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting 
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public, 
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! “CrunchFlow”, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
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


SUBROUTINE read_par(nout,lchar,parchar,parfind,realjunk,section)
  USE crunchtype, ONLY: I4B,DP
  USE params, ONLY: mls
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE

  INTEGER(I4B), INTENT(IN) :: nout
  INTEGER(I4B), INTENT(OUT) :: lchar
  CHARACTER(LEN=mls), INTENT(IN) :: parchar,section
  CHARACTER(LEN=mls), INTENT(IN OUT) :: parfind
  REAL(DP), INTENT(IN OUT) :: realjunk

  CHARACTER(LEN=mls) :: token,record
  INTEGER(I4B) :: lineno
  INTEGER :: ios
  REAL(DP) :: parsed

  ! nout is the block scratch unit produced by readblock/read_condition.
  ! Only the current block is searched. Absent keywords retain realjunk.
  CALL LegacyFindScalarInput(nout,parchar,section,parfind,lchar,token,lineno,record)
  IF (lchar == 0) RETURN

  ! Validate the entire token before a list-directed internal read. This
  ! excludes null values, repetition counts, slashes, NaN/Inf and suffixes.
  IF (.NOT. ValidRealLiteral(token)) THEN
    CALL LegacyScalarInputError(section,parchar,lineno,record,'Expected one finite numeric value')
  END IF

  READ(token,*,IOSTAT=ios) parsed
  IF (ios /= 0) THEN
    CALL LegacyScalarInputError(section,parchar,lineno,record,'Numeric conversion failed or value outside range')
  END IF
  IF (.NOT. IEEE_IS_FINITE(parsed)) THEN
    CALL LegacyScalarInputError(section,parchar,lineno,record,'Numeric value is not finite')
  END IF

  ! Do not silently turn an unrepresentably small nonzero input into zero.
  IF (parsed == 0.0_DP) THEN
    IF (NonzeroMantissa(token)) THEN
      CALL LegacyScalarInputError(section,parchar,lineno,record,'Nonzero numeric value underflowed to zero')
    END IF
  END IF
  realjunk = parsed

CONTAINS

  PURE LOGICAL FUNCTION ValidRealLiteral(s) RESULT(valid)
    CHARACTER(LEN=*), INTENT(IN) :: s
    INTEGER :: i,n,ndigits
    n = LEN_TRIM(s)
    i = 1
    valid = .FALSE.
    IF (n == 0) RETURN
    IF (INDEX('+-',s(i:i)) > 0) i = i+1

    ndigits = 0
    DO WHILE (i <= n)
      IF (INDEX('0123456789',s(i:i)) == 0) EXIT
      ndigits = ndigits+1
      i = i+1
    END DO
    IF (i <= n) THEN
      IF (s(i:i) == '.') THEN
        i = i+1
        DO WHILE (i <= n)
          IF (INDEX('0123456789',s(i:i)) == 0) EXIT
          ndigits = ndigits+1
          i = i+1
        END DO
      END IF
    END IF
    IF (ndigits == 0) RETURN

    IF (i <= n) THEN
      IF (INDEX('eEdD',s(i:i)) == 0) RETURN
      i = i+1
      IF (i <= n) THEN
        IF (INDEX('+-',s(i:i)) > 0) i = i+1
      END IF
      ndigits = 0
      DO WHILE (i <= n)
        IF (INDEX('0123456789',s(i:i)) == 0) EXIT
        ndigits = ndigits+1
        i = i+1
      END DO
      IF (ndigits == 0) RETURN
    END IF
    valid = (i == n+1)
  END FUNCTION ValidRealLiteral

  PURE LOGICAL FUNCTION NonzeroMantissa(s) RESULT(nonzero)
    CHARACTER(LEN=*), INTENT(IN) :: s
    INTEGER :: i
    nonzero = .FALSE.
    DO i = 1,LEN_TRIM(s)
      IF (INDEX('eEdD',s(i:i)) > 0) RETURN
      IF (INDEX('123456789',s(i:i)) > 0) THEN
        nonzero = .TRUE.
        RETURN
      END IF
    END DO
  END FUNCTION NonzeroMantissa

END SUBROUTINE read_par


! Shared external procedure for read_par and read_logical. Both files are
! already in the legacy build, so no new object or module is required.
SUBROUTINE LegacyFindScalarInput(nout,parchar,section,parfind,lchar,token,lineno,record)
  USE crunchtype, ONLY: I4B
  USE params, ONLY: mls
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: IOSTAT_END
  IMPLICIT NONE

  INTEGER(I4B), INTENT(IN) :: nout
  INTEGER(I4B), INTENT(OUT) :: lchar,lineno
  CHARACTER(LEN=mls), INTENT(IN) :: parchar,section
  CHARACTER(LEN=mls), INTENT(OUT) :: parfind,token,record
  CHARACTER(LEN=mls) :: line,key,wanted,cleaned,value
  CHARACTER(LEN=*), PARAMETER :: ws = ' '//ACHAR(9)//ACHAR(13)
  INTEGER :: ios,p,n,start,comment,iline,i

  parfind = ' '
  lchar = 0
  lineno = 0
  token = ' '
  record = ' '
  wanted = parchar
  CALL LegacyInputLowerCase(wanted)
  iline = 0

  REWIND(nout,IOSTAT=ios)
  IF (ios /= 0) CALL LegacyScalarInputError(section,parchar,0_I4B,' ','Cannot rewind input block')

  DO
    line = ' '
    READ(nout,'(a)',IOSTAT=ios) line
    IF (ios == IOSTAT_END) EXIT
    IF (ios /= 0) CALL LegacyScalarInputError(section,parchar,INT(iline+1,I4B),line,'Cannot read input block')
    iline = iline+1

    cleaned = line
    comment = SCAN(cleaned,'!#')
    IF (comment /= 0) cleaned(comment:) = ' '
    n = LEN_TRIM(cleaned)
    p = 1
    CALL SkipSpace()
    IF (p > n) CYCLE

    start = p
    DO WHILE (p <= n)
      IF (INDEX(ws//'=:',cleaned(p:p)) > 0) EXIT
      p = p+1
    END DO
    IF (p == start) CYCLE
    key = cleaned(start:p-1)
    CALL LegacyInputLowerCase(key)
    IF (key /= wanted) CYCLE

    IF (lineno /= 0) THEN
      CALL LegacyScalarInputError(section,parchar,INT(iline,I4B),line,'Duplicate keyword in input block')
    END IF
    CALL SkipSpace()
    ! Support the conventional whitespace syntax and one optional = or :.
    IF (p <= n) THEN
      IF (INDEX('=:',cleaned(p:p)) > 0) p = p+1
    END IF
    CALL SkipSpace()
    IF (p > n) CALL LegacyScalarInputError(section,parchar,INT(iline,I4B),line,'Missing value')

    start = p
    DO WHILE (p <= n)
      IF (INDEX(ws,cleaned(p:p)) > 0) EXIT
      p = p+1
    END DO
    value = cleaned(start:p-1)
    CALL SkipSpace()
    IF (p <= n) THEN
      CALL LegacyScalarInputError(section,parchar,INT(iline,I4B),line,'Expected one scalar value before comment')
    END IF

    token = value
    record = line
    lineno = INT(iline,I4B)
    lchar = INT(LEN_TRIM(parchar),I4B)
    parfind = parchar
    ! Scan the rest of this block for duplicate keys, but leave the unit
    ! positioned after the matching line on success, like the old reader.
  END DO

  IF (lineno /= 0) THEN
    REWIND(nout,IOSTAT=ios)
    IF (ios /= 0) CALL LegacyScalarInputError(section,parchar,lineno,record,'Cannot restore input position')
    DO i = 1,lineno
      READ(nout,'(a)',IOSTAT=ios) line
      IF (ios /= 0) CALL LegacyScalarInputError(section,parchar,lineno,record,'Cannot restore input position')
    END DO
  END IF

CONTAINS

  SUBROUTINE SkipSpace()
    DO WHILE (p <= n)
      IF (INDEX(ws,cleaned(p:p)) == 0) EXIT
      p = p+1
    END DO
  END SUBROUTINE SkipSpace

END SUBROUTINE LegacyFindScalarInput


PURE SUBROUTINE LegacyInputLowerCase(s)
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN OUT) :: s
  INTEGER :: i,k
  DO i = 1,LEN_TRIM(s)
    k = IACHAR(s(i:i))
    IF (k >= IACHAR('A') .AND. k <= IACHAR('Z')) s(i:i) = ACHAR(k+32)
  END DO
END SUBROUTINE LegacyInputLowerCase


SUBROUTINE LegacyScalarInputError(section,key,lineno,record,message)
  USE crunchtype, ONLY: I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: ERROR_UNIT
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: section,key,record,message
  INTEGER(I4B), INTENT(IN) :: lineno

  WRITE(ERROR_UNIT,'(A)') 'CrunchTope input error: '//TRIM(message)
  WRITE(ERROR_UNIT,'(A)') '  Block: '//TRIM(section)
  WRITE(ERROR_UNIT,'(A)') '  Keyword: '//TRIM(key)
  IF (lineno > 0) WRITE(ERROR_UNIT,'(A,I0)') '  Record within block: ',lineno
  WRITE(ERROR_UNIT,'(A)') '  Input: '//TRIM(record)
  ERROR STOP 1
END SUBROUTINE LegacyScalarInputError
