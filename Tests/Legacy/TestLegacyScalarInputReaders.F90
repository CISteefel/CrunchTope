PROGRAM TestLegacyScalarInputReaders
  USE crunchtype, ONLY: I4B,DP,LGT
  USE params, ONLY: mls
  IMPLICIT NONE

  INTEGER(I4B) :: u,v,lchar
  CHARACTER(LEN=mls) :: mode,section,key,found,line
  REAL(DP) :: number
  LOGICAL(LGT) :: flag

  CALL GET_COMMAND_ARGUMENT(1,mode)
  section = 'runtime'
  OPEN(NEWUNIT=u,STATUS='SCRATCH',FORM='FORMATTED',ACTION='READWRITE')
  IF (TRIM(mode) /= 'valid') THEN
    key = 'BidirectionalSupplyDiffusivity'
    SELECT CASE (TRIM(mode))
    CASE ('missing_real')
      WRITE(u,'(a)') TRIM(key)//' ! no value'
    CASE ('bad_real')
      WRITE(u,'(a)') TRIM(key)//' 1.2junk'
    CASE ('extra_real')
      WRITE(u,'(a)') TRIM(key)//' 1.0 2.0'
    CASE ('null_real')
      WRITE(u,'(a)') TRIM(key)//' /'
    CASE ('repeat_real')
      WRITE(u,'(a)') TRIM(key)//' 2*1.0'
    CASE ('nan_real')
      WRITE(u,'(a)') TRIM(key)//' NaN'
    CASE ('overflow_real')
      WRITE(u,'(a)') TRIM(key)//' 1e9999'
    CASE ('underflow_real')
      WRITE(u,'(a)') TRIM(key)//' 1e-9999'
    CASE ('incomplete_exponent')
      WRITE(u,'(a)') TRIM(key)//' 1e-'
    CASE ('duplicate_real')
      WRITE(u,'(a)') TRIM(key)//' 1e-10'
      WRITE(u,'(a)') 'bidirectionalsupplydiffusivity 1e-9'
    CASE ('missing_logical','bad_logical','extra_logical','duplicate_logical')
      key = 'UseBidirectionalDiffusionLimit'
      SELECT CASE (TRIM(mode))
      CASE ('missing_logical')
        WRITE(u,'(a)') TRIM(key)//' = ! no value'
      CASE ('bad_logical')
        WRITE(u,'(a)') TRIM(key)//' maybe'
      CASE ('extra_logical')
        WRITE(u,'(a)') TRIM(key)//' true false'
      CASE ('duplicate_logical')
        WRITE(u,'(a)') TRIM(key)//' true'
        WRITE(u,'(a)') 'usebidirectionaldiffusionlimit false'
      END SELECT
      flag = .FALSE.
      found = 'stale'
      CALL read_logical(u,lchar,key,found,flag)
      STOP 0  ! Failure modes must instead return an input error.
    CASE DEFAULT
      ERROR STOP 'Unknown test case'
    END SELECT
    number = 42.0_DP
    found = 'stale'
    CALL read_par(u,lchar,key,found,number,section)
    STOP 0
  END IF

  ! Simulate the current block scratch unit (mixed case, leading spaces,
  ! tabs, comments, blank lines, equals sign and colon separators).
  WRITE(u,'(a)') ''
  WRITE(u,'(a)') ACHAR(9)//'! comment'
  WRITE(u,'(a)') '  ! BidirectionalSupplyDiffusivity 9e99'
  WRITE(u,'(a)') 'UseDiffusionLimit FALSE'
  WRITE(u,'(a)') 'UseBidirectionalDiffusionLimitExtra true'
  WRITE(u,'(a)') ' USEBIDIRECTIONALDIFFUSIONLIMIT = YeS # comment'
  WRITE(u,'(a)') 'BidirectionalSupplyDiffusivity: 1.0D-10 ! SI'
  WRITE(u,'(a)') ' blength'//ACHAR(9)//'.00001'
  WRITE(u,'(a)') 'zero 0.0E0'
  WRITE(u,'(a)') 'negative -1.25e+02'
  WRITE(u,'(a)') 'signed +.5'
  WRITE(u,'(a)') 'trailing_decimal 2.'
  WRITE(u,'(a)') 'exponent 1.5E-09'
  WRITE(u,'(a)') 'dot_false .FALSE.'
  WRITE(u,'(a)') 'switch_on On'
  WRITE(u,'(a)') 'switch_off OFF'
  WRITE(u,'(a)') 'flag_no No'
  WRITE(u,'(a)') 'blank_saved   '

  key = 'not_present'
  number = 7.0_DP
  found = 'stale'
  CALL read_par(u,lchar,key,found,number,section)
  CALL require(found == ' ' .AND. lchar == 0 .AND. number == 7.0_DP,'absent numeric retains default')

  key = 'UseDiffusionLimit'
  flag = .TRUE.
  found = 'stale'
  CALL read_logical(u,lchar,key,found,flag)
  CALL require(found == key .AND. lchar == LEN_TRIM(key) .AND. .NOT. flag,'exact key and uppercase false')
  READ(u,'(a)') line
  CALL require(line == 'UseBidirectionalDiffusionLimitExtra true','file position retained')

  CALL check_logical('UseBidirectionalDiffusionLimit',.TRUE.)
  CALL check_logical('dot_false',.FALSE.)
  CALL check_logical('switch_on',.TRUE.)
  CALL check_logical('switch_off',.FALSE.)
  CALL check_logical('flag_no',.FALSE.)

  key = 'not_present'
  flag = .TRUE.
  found = 'stale'
  CALL read_logical(u,lchar,key,found,flag)
  CALL require(found == ' ' .AND. lchar == 0 .AND. flag,'absent logical retains default')

  CALL check_real('BidirectionalSupplyDiffusivity',1.0E-10_DP)
  CALL check_real('blength',1.0E-5_DP)
  CALL check_real('zero',0.0_DP)
  CALL check_real('negative',-125.0_DP)
  CALL check_real('signed',0.5_DP)
  CALL check_real('trailing_decimal',2.0_DP)
  CALL check_real('exponent',1.5E-9_DP)

  ! Another block has its own scratch unit, so its duplicate-named
  ! parameter must not affect the runtime block.
  OPEN(NEWUNIT=v,STATUS='SCRATCH',FORM='FORMATTED',ACTION='READWRITE')
  WRITE(v,'(a)') 'BidirectionalSupplyDiffusivity 8.0e-9'
  key = 'BidirectionalSupplyDiffusivity'
  section = 'transport'
  CALL read_par(v,lchar,key,found,number,section)
  CALL require(found == key .AND. ABS(number-8.0E-9_DP) <= 1.0E-23_DP,'separate block')
  CLOSE(v)
  section = 'runtime'
  CALL check_real('BidirectionalSupplyDiffusivity',1.0E-10_DP)

  CLOSE(u)
  WRITE(*,*) 'PASS: scalar input readers, defaults, exact matching, logical aliases, block scope, and file position.'

CONTAINS

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(LEN=*), INTENT(IN) :: label
    IF (.NOT. ok) THEN
      WRITE(*,*) 'FAIL: ',label
      ERROR STOP 1
    END IF
  END SUBROUTINE require

  SUBROUTINE check_real(name,expected)
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(DP), INTENT(IN) :: expected
    key = name
    number = -99.0_DP
    found = 'stale'
    CALL read_par(u,lchar,key,found,number,section)
    CALL require(found == key .AND. lchar == LEN_TRIM(key),'found '//name)
    CALL require(ABS(number-expected) <= 1.0E-14_DP*MAX(ABS(expected),1.0E-20_DP),name)
  END SUBROUTINE check_real

  SUBROUTINE check_logical(name,expected)
    CHARACTER(LEN=*), INTENT(IN) :: name
    LOGICAL(LGT), INTENT(IN) :: expected
    key = name
    found = 'stale'
    flag = .NOT. expected
    CALL read_logical(u,lchar,key,found,flag)
    CALL require(found == key .AND. lchar == LEN_TRIM(key),'found '//name)
    CALL require(flag .EQV. expected,name)
  END SUBROUTINE check_logical
END PROGRAM TestLegacyScalarInputReaders
