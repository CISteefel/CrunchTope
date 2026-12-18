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

!!!      ****************************************


SUBROUTINE read_minkin(nout,ncomp,nspec,nkin,ngas,data1,namrl,  &
ispeciate,igenericrates,nammin_tmp)
USE crunchtype
USE CrunchFunctions
USE params
USE concentration
USE mineral
USE strings
USE NanoCrystal

IMPLICIT NONE

INTERFACE
  SUBROUTINE convan(ssch,ls,res)
    USE crunchtype
    USE params
    CHARACTER (LEN=mls), INTENT(IN OUT) :: ssch
    CHARACTER (LEN=1), INTENT(OUT) :: res
    INTEGER(I4B), INTENT(IN OUT) :: ls
  END SUBROUTINE convan
END INTERFACE

!  External variables and arrays

INTEGER(I4B), INTENT(IN)                                    :: nout
INTEGER(I4B), INTENT(IN)                                    :: ncomp
INTEGER(I4B), INTENT(IN)                                    :: nspec
INTEGER(I4B), INTENT(OUT)                                   :: nkin
INTEGER(I4B), INTENT(IN)                                    :: ngas

INTEGER(I4B), INTENT(IN)                                    :: ispeciate
INTEGER(I4B), INTENT(IN)                                    :: igenericrates

CHARACTER (LEN=mls), DIMENSION(:), INTENT(IN OUT)           :: nammin_tmp
CHARACTER (LEN=mls), INTENT(IN)                             :: data1
CHARACTER (LEN=mls), DIMENSION(:), INTENT(IN OUT)           :: namrl

CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: workchar1

!  Internal variables and arrays


INTEGER(I4B)                                                :: id
INTEGER(I4B)                                                :: iff
INTEGER(I4B)                                                :: ids
INTEGER(I4B)                                                :: ls
INTEGER(I4B)                                                :: lzs
INTEGER(I4B)                                                :: n0
INTEGER(I4B)                                                :: mnrl
INTEGER(I4B)                                                :: npar
INTEGER(I4B)                                                :: nreac
INTEGER(I4B)                                                :: i
INTEGER(I4B)                                                :: k
INTEGER(I4B)                                                :: kmin
INTEGER(I4B)                                                :: lsave
INTEGER(I4B)                                                :: ik
INTEGER(I4B)                                                :: ndep
INTEGER(I4B)                                                :: monod
INTEGER(I4B)                                                :: ls_spec
INTEGER(I4B)                                                :: lss
INTEGER(I4B)                                                :: itot_tmp
INTEGER(I4B)                                                :: ls_monod
INTEGER(I4B)                                                :: ksp
INTEGER(I4B)                                                :: ls_inhibit
INTEGER(I4B)                                                :: np
INTEGER(I4B)                                                :: lslabel
INTEGER(I4B)                                                :: lenlabel
INTEGER(I4B)                                                :: kk
INTEGER(I4B)                                                :: llen
INTEGER(I4B)                                                :: ls_mineral

INTEGER(I4B)                                                :: dim1_size

REAL(DP)                                                    :: depend_tmp

LOGICAL(LGT)                                                :: SpeciesFound
LOGICAL(LGT)                                                :: MineralFound
LOGICAL(LGT)                                                :: AffinityFound

CHARACTER (LEN=mls)                                         :: dummy1
CHARACTER (LEN=mls)                                         :: dumstring
CHARACTER (LEN=mls)                                         :: tempmin
CHARACTER (LEN=mls)                                         :: namdum
CHARACTER (LEN=mls)                                         :: nam_depend
CHARACTER (LEN=mls)                                         :: nam_inhibit
CHARACTER (LEN=mls)                                         :: nam_monod
CHARACTER (LEN=mls)                                         :: templabel

CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: namspecies
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: NAME

REAL(DP), DIMENSION(:), ALLOCATABLE                         :: dep_tmp
REAL(DP), DIMENSION(:), ALLOCATABLE                         :: iuser

REAL(DP), DIMENSION(:), ALLOCATABLE                         :: rinhibit_tmp
REAL(DP), DIMENSION(:), ALLOCATABLE                         :: rpassivate_tmp
REAL(DP), DIMENSION(:), ALLOCATABLE                         :: halfsat_tmp

!REAL(DP), DIMENSION(:), ALLOCATABLE                         :: sto
!REAL(DP), DIMENSION(:,:), ALLOCATABLE                       :: ax
!REAL(DP), DIMENSION(:,:), ALLOCATABLE                       :: ainv
!REAL(DP), DIMENSION(:,:), ALLOCATABLE                       :: bx
!REAL(DP), DIMENSION(:,:), ALLOCATABLE                       :: yx
!REAL(DP), DIMENSION(:,:), ALLOCATABLE                       :: indx

character (len=mls)                                         :: biomass
integer(i4b)                                                :: ios, im, ib
integer(i4b),dimension(:),allocatable                       :: workint

namelist /BiomassDecay/                                        biomass


blk_initialization: BLOCK
  imonod = 0
  kmonod = 0

  JacobianNumerical = .FALSE.

  ALLOCATE(name(mpre))
  ALLOCATE(namspecies(50))
  ALLOCATE(dep_tmp(mpre))
  !!ALLOCATE(iuser(8))
  ALLOCATE(iuser(7))
  ALLOCATE(rinhibit_tmp(mcomp+mspec))
  ALLOCATE(rpassivate_tmp(mcomp+mspec))
  ALLOCATE(halfsat_tmp(mcomp+mspec))

  IF (ALLOCATED(namAssociate)) THEN
    DEALLOCATE(namAssociate)
    ALLOCATE(namAssociate(mrct))
  ELSE
    ALLOCATE(namAssociate(mrct))
  END IF

  IF (ALLOCATED(mintype)) THEN
    DEALLOCATE(mintype)
    ALLOCATE(mintype(MAX(nm,mrct)+50))
  ELSE
    ALLOCATE(mintype(MAX(nm,mrct)+50))
  END IF
  ! initialize to 0 (not biomass)
  mintype(:)=0

  !ALLOCATE(sto(50))
  !ALLOCATE(ax(mreact*mrct,mreact*mrct))
  !ALLOCATE(ainv(mreact*mrct,mreact*mrct))
  !ALLOCATE(bx(mreact*mrct,mreact*mrct))
  !ALLOCATE(yx(mreact*mrct))
  !ALLOCATE(indx(mreact*mrct))

  n0 = mreact*mrct
END BLOCK blk_initialization

OPEN(UNIT=18,FILE=data1,STATUS='old',err=334)
REWIND nout

mnrl = 0
nkin = 0
npar = 0
nreac = 0

LocalEquilibrium = .FALSE.

loop_input: DO
READ(nout,'(a)',END=300) zone

iuser = 0

id = 1
iff = mls
CALL sschaine(zone,id,iff,ssch,ids,ls)

IF (ls == 0) CYCLE loop_input

blk_mineral_index: BLOCK
  ! nkin counts unique minerals; kmin identifies the current mineral.
  kmin = 0
  DO k = 1,nkin
    IF (ssch == nammin_tmp(k)) THEN
      kmin = k
      EXIT
    END IF
  END DO

  IF (kmin == 0) THEN
    IF (nkin >= MIN(nm,SIZE(nammin_tmp),SIZE(namAssociate),SIZE(nreactmin))) THEN
      WRITE(*,*) ' Mineral capacity exceeded; requested count = ',nkin+1
      STOP
    END IF
    nkin = nkin + 1
    kmin = nkin
    nammin_tmp(kmin) = ssch
    namAssociate(kmin) = ' '
    nreactmin(kmin) = 0
  END IF

  npar = nreactmin(kmin) + 1
  IF (npar > mreact) THEN
    WRITE(*,*) ' Parameter "mreact" dimensioned too small'
    WRITE(*,*) ' Mineral = ',TRIM(nammin_tmp(kmin))
    WRITE(*,*) ' Number of parallel reactions = ',npar
    WRITE(*,*) ' Dimension for parallel reactions = ',mreact
    STOP
  END IF
  nreactmin(kmin) = npar
  np = npar
  lsave = ls
END BLOCK blk_mineral_index

! Preserve one namrl entry per input reaction, including parallel reactions.
IF (mnrl >= SIZE(namrl)) THEN
  WRITE(*,*) ' Reaction list capacity exceeded; requested count = ',mnrl+1
  STOP
END IF
mnrl = mnrl + 1
namrl(mnrl) = nammin_tmp(kmin)
IF (ispeciate == 1 .OR. igenericrates == 1) CYCLE loop_input

blk_input_options: BLOCK
  !  Look for various options
  !  Current options include:
  !        -label        if not present, assume default -- points to a database entry
  !        -rate         log rate, in mol/m**2/s
  !        -activation   temperature dependence, kcal/mole
  !        -dependence   far from equilibrium dependence
  !        -type         type of rate law, e.g. "tst", "monod", "irreversible"
  !        -monod_terms  dependence on species and its half-saturation constant
  !        -inhibition   inhibition by species and inhibition constant
  !!CIS(6/08/09)
  !!       -associate    link a particular mineral/mineral rate law to the volume fraction of another

  itot_min(:,npar,kmin) = 0
  itot_monod(:,npar,kmin) = 0
  itot_inhibit(:,npar,kmin) = 0
  depend(:,npar,kmin) = 0.0d0
  imonod(:,npar,kmin) = 0
  kmonod(:,npar,kmin) = 0
  halfsat(:,npar,kmin) = 0.0d0
  inhibit(:,npar,kmin) = 0
  rinhibit(:,npar,kmin) = 0.0d0
  nmonod(npar,kmin) = 0
  ninhibit(npar,kmin) = 0

  dummy1 = zone
  rlabel(npar,kmin) = 'default'
  crossaff(npar,kmin) = 'none'
  kcrossaff(npar,kmin) = 0
  ssa(npar,kmin) = 0.0

  ndep = 0
  monod = 0

  loop_options: DO
  id = ids + ls
  CALL sschaine(zone,id,iff,ssch,ids,ls)

  IF (ls == 0) THEN      !  End of line, now search database for mineral
    EXIT loop_options
  END IF

  SELECT CASE (ssch)
  CASE ('-label')
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    rlabel(npar,kmin) = ssch

  CASE ('-local_equilibrium', '-equilibrium', '-localequilibrium')
    LocalEquilibrium(kmin) = .TRUE.

  CASE ('-SSA', '-ssa')
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    lzs = ls
    CALL stringtype(ssch,lzs,res)
    IF (res == 'a') THEN
      WRITE(*,*)
      WRITE(*,*) ' "-SSA" should be followed by a number'
      WRITE(*,*) ' Mineral = ',namdum(1:lsave)
      WRITE(*,*) ' String = ',ssch(1:ls)
      WRITE(*,*)
      READ(*,*)
      STOP
    ELSE
      ssa(npar,kmin) = DNUM(ssch)
    END IF

  CASE ('-cross_affinity')
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    lzs = ls
    crossaff(npar,kmin) = ssch

  CASE ('-rate')
    iuser(1) = 1
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    lzs = ls
    CALL stringtype(ssch,lzs,res)
    IF (res == 'a') THEN
      WRITE(*,*)
      WRITE(*,*) ' "-rate" should be followed by a number'
      WRITE(*,*) ' Mineral = ',namdum(1:lsave)
      WRITE(*,*) ' String = ',ssch(1:ls)
      WRITE(*,*)
      READ(*,*)
      STOP

    ELSE
      rate0(npar,kmin) = DNUM(ssch)
      continue
    END IF

  CASE ('-activation')

    iuser(2) = 1
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    lzs = ls
    CALL stringtype(ssch,lzs,res)
    IF (res == 'a') THEN
      WRITE(*,*)
      WRITE(*,*) ' "Activation" should be followed by a number'
      WRITE(*,*) ' Mineral = ',namdum(1:lsave)
      WRITE(*,*) ' String = ',ssch(1:ls)
      WRITE(*,*)
      READ(*,*)
      STOP
    ELSE
      ea(npar,kmin) = DNUM(ssch)
    END IF

  CASE ('-dependence')

    iuser(3) = 1
    ndep = ndep + 1
    namdep_nyf(ndep,npar,kmin) = ' '
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    ls_spec = ls
    lzs=ls
    !          call convan(ssch,lzs,res)
    CALL stringtype(ssch,lzs,res)
    nam_depend = ssch
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    lzs=ls
    CALL stringtype(ssch,lzs,res)
    IF (res == 'a') THEN
      WRITE(*,*)
      WRITE(*,*) ' Looking for an exponent following species'
      WRITE(*,*) ' Dependence on species ',nam_depend(1:ls_spec)
      WRITE(*,*) ' Mineral = ',namdum(1:lsave)
      WRITE(*,*)
      READ(*,*)
      STOP
    ELSE
      depend_tmp = DNUM(ssch)
    END IF
    !  First, check to see if we are dealing with a total concentration
    dumstring = nam_depend
    CALL strip_total(nam_depend,itot_tmp)
    CALL stringlen(dumstring,lss)
    speciesfound = .false.
    DO i = 1,ncomp
      IF (ulab(i) == nam_depend) THEN
        idepend(ndep,npar,kmin) = i
        speciesfound = .true.
        namdep_nyf(ndep,npar,kmin) = 'found'
        depend(ndep,npar,kmin) = depend_tmp
        IF (itot_tmp == 1) THEN
          itot_min(ndep,npar,kmin) = 1
        END IF
      END IF
    END DO
    IF (speciesfound) THEN
      CONTINUE
    ELSE
      IF (itot_tmp == 1) THEN
        WRITE(*,*)
        WRITE(*,*) ' Cannot specify total concentration for other than'
        WRITE(*,*) ' primary species in rate law: ',dumstring(1:lss)
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF

      !  If species is not among primary species, search later from list of secondary aqueous,
      !     exchange, and surface complex species (exchange and surface complexes not yet read)

      namdep_nyf(ndep,npar,kmin) = nam_depend
      depend(ndep,npar,kmin) = depend_tmp

    END IF

  CASE ('-type')

    iuser(4) = 1
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    lzs = ls
    CALL convan(ssch,lzs,res)
    SELECT CASE (ssch)
    CASE ('tst')
      imintype(npar,kmin) = 1
    CASE ('monod')
      imintype(npar,kmin) = 2
    CASE ('monodbiomass')
      imintype(npar,kmin) = 8
    CASE ('biomassdecay')
      imintype(npar,kmin) = 9
    CASE ('nucleation')
      imintype(npar,kmin) = 10
    CASE ('irreversible')
      imintype(npar,kmin) = 3
    CASE ('ripening')
      imintype(npar,kmin) = 11
    CASE ('tst_inhibition')
      imintype(npar,kmin) = 12
    CASE ('tst_passivation')
      imintype(npar,kmin) = 13
    CASE DEFAULT
      imintype(npar,kmin) = 1
    END SELECT

  CASE ('-associate')

    iuser(7) = 1
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    ls_mineral = ls
    lzs=ls
    CALL stringtype(ssch,lzs,res)
    namAssociate(kmin) = ssch

  CASE ('-monod_term', '-monod_terms')
    iuser(5) = 1
    CALL read_input_pair('monod')

  CASE ('-inhibition')
    iuser(6) = 1
    CALL read_input_pair('inhibition')

  CASE ('-biomass')

    ! label this mineral as biomass
    id = ids + ls
    lzs=ls
    WRITE(*,*) ' Mineral = ',TRIM(nammin_tmp(kmin)),' is biomass.'
    WRITE(*,*) ' In the database, specify number of cells per mol of biomass in the molar volume field'
    mintype(kmin) = 1
  CASE DEFAULT
    CONTINUE
  END SELECT

  END DO loop_options

  ndepend(np,kmin) = ndep
END BLOCK blk_input_options

!    *********SEARCH FOR KINETIC MINERAL REACTION IN DATABASE**********

REWIND 18
dummy1 = ' '

!          First, find end of the minerals section

DO
READ(18,'(a)',END=557) dummy1
IF (dummy1 == 'Begin mineral kinetics') THEN
  READ(18,'(a)',END=557) dummy1
  EXIT
END IF
END DO

loop_database: DO
READ(18,'(a)',END=557) dummy1

IF (dummy1 == 'End of mineral kinetics') THEN
  dumstring = nammin_tmp(kmin)
  namdum = rlabel(np,kmin)
  CALL stringlen(namdum,lslabel)
  WRITE(*,*)
  WRITE(*,*) ' Kinetic mineral reaction not found in database'
  WRITE(*,*) ' Looking for ', dumstring(1:lsave)
  WRITE(*,*) ' Rate label = ',namdum(1:lslabel)
  WRITE(*,*) ' STOP'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF

tempmin = nammin_tmp(kmin)
id = 1
iff = mls
CALL sschaine(dummy1,id,iff,ssch,ids,ls)
lzs=ls
!      call convan(ssch,lzs,res)
CALL stringtype(ssch,lzs,res)
!      write(*,*) ls
!      write(*,*) ssch(1:ls)
!      write(*,*) tempmin(1:ls)
IF (ssch == tempmin) THEN
  READ(18,'(a)',END=557) dummy1
  id = 1
  iff = mls
  CALL sschaine(dummy1,id,iff,ssch,ids,ls)
  lzs=ls
  CALL convan(ssch,lzs,res)
  IF (ssch == 'label') THEN
    id = ids + ls
    CALL sschaine(dummy1,id,iff,ssch,ids,ls)
    IF (ssch /= '=') THEN
      CALL database_error(' Error in database reading "label" ')
    END IF
    id = ids + ls
    CALL sschaine(dummy1,id,iff,ssch,ids,ls)
    !          write(*,*) ' Mineral and label '
    !          write(*,*) tempmin
    !          write(*,*) ssch
    !          write(*,*)
    !          write(*,*)
    IF (ssch /= rlabel(np,kmin)) THEN
      CALL breakfind
      CYCLE loop_database
    END IF
    templabel = rlabel(np,kmin)
    CALL stringlen(templabel,lenlabel)

    blk_database_rate_type: BLOCK
      READ(18,'(a)',END=557) dummy1
      IF (iuser(4) == 0) THEN  ! No user input, so read
        id = 1
        iff = mls
        CALL sschaine(dummy1,id,iff,ssch,ids,ls)
        lzs=ls
        !!!      CALL convan(ssch,lzs,res)

        IF (ssch == 'type') THEN                              !! Read TYPE

          id = ids + ls
          CALL sschaine(dummy1,id,iff,ssch,ids,ls)
          IF (ssch == '=') THEN
            id = ids + ls
            CALL sschaine(dummy1,id,iff,ssch,ids,ls)
            SELECT CASE (ssch)
            CASE ('tst')
              imintype(npar,kmin) = 1
            CASE ('monod', 'Monod', 'MONOD')
              imintype(npar,kmin) = 2
            CASE ('nucleation')
              imintype(npar,kmin) = 10
            CASE ('irreversible', 'Irreversible')
              imintype(npar,kmin) = 3
            CASE ('PrecipitationOnly', 'Precipitationonly', 'precipitationonly')
              imintype(npar,kmin) = 4
            CASE ('DissolutionOnly', 'Dissolutiononly', 'dissolutiononly')
              imintype(npar,kmin) = 5
            CASE ('Forward', 'ForwardOnly', 'forwardonly')
              imintype(npar,kmin) = 6
            CASE ('Reverse', 'ReverseOnly', 'reverseonly')
              imintype(npar,kmin) = 7

              ! biomass
            CASE ('MonodBiomass', 'monodbiomass')
              imintype(npar,kmin) = 8
              ! biomass end

              ! sergi: biomass decay
            CASE ('BiomassDecay', 'biomassdecay')
              imintype(npar,kmin) = 9

              ! CIS: TST + inhibition term
            CASE ('TST_inhibition', 'tst_inhibition')
              imintype(npar,kmin) = 12

              ! CIS: TST + passivation term
            CASE ('TST_passivation', 'tst_passivation')
              imintype(npar,kmin) = 13

              ! sergi: biomass decay end
            CASE DEFAULT
              CALL database_error('Rate type not recognized in database')
            END SELECT
          ELSE
            CALL database_error(' Error in database: Rate "type" ')
          END IF

        ELSE
          CALL database_error('  Error in database: Rate "type"')
        END IF

      END IF                                                      ! If input by user, skip block above
    END BLOCK blk_database_rate_type

    blk_database_rate_constant: BLOCK
      READ(18,'(a)',END=557) dummy1
      IF (iuser(1) == 0) THEN ! No user input, so read
        id = 1
        iff = mls
        CALL sschaine(dummy1,id,iff,ssch,ids,ls)
        lzs=ls
        CALL convan(ssch,lzs,res)
        IF (ssch == 'rate(25c)') THEN                              !!  Read RATE
          id = ids + ls
          CALL sschaine(dummy1,id,iff,ssch,ids,ls)
          IF (ssch == '=') THEN
            id = ids + ls
            CALL sschaine(dummy1,id,iff,ssch,ids,ls)
            lzs = ls
            CALL stringtype(ssch,lzs,res)
            IF (res == 'a') THEN
              WRITE(*,*)
              WRITE(*,*) ' "Rate" should be followed by a number'
              WRITE(*,*) ' Mineral = ',namdum(1:lsave)
              WRITE(*,*) ' String = ',ssch(1:ls)
              WRITE(*,*)
              READ(*,*)
              STOP
            ELSE
              rate0(npar,kmin) = DNUM(ssch)
              continue
            END IF
          ELSE
            CALL database_error(' Error in database: Reaction "rate" ')
          END IF
        ELSE
          CALL database_error('  Error in database: Reaction "rate" ')
        END IF

      END IF                                                  ! If input by user, skip block above
    END BLOCK blk_database_rate_constant

    blk_database_activation: BLOCK
      READ(18,'(a)',END=557) dummy1
      IF (iuser(2) == 0) THEN ! No user input, so read
        id = 1
        iff = mls
        CALL sschaine(dummy1,id,iff,ssch,ids,ls)
        lzs=ls
        CALL convan(ssch,lzs,res)
        IF (ssch == 'activation') THEN                         !! Read ACTIVATION ENERGY
          id = ids + ls
          CALL sschaine(dummy1,id,iff,ssch,ids,ls)
          IF (ssch == '=') THEN
            id = ids + ls
            CALL sschaine(dummy1,id,iff,ssch,ids,ls)
            lzs = ls
            CALL stringtype(ssch,lzs,res)
            IF (res == 'a') THEN
              WRITE(*,*)
              WRITE(*,*) ' "Activation" should be followed by a number'
              WRITE(*,*) ' Mineral = ',namdum(1:lsave)
              WRITE(*,*) ' String = ',ssch(1:ls)
              WRITE(*,*)
              READ(*,*)
              STOP
            ELSE
              ea(np,kmin) = DNUM(ssch)
            END IF
          ELSE
            CALL database_error(' Error in database: Reaction "activation" ')
          END IF
        ELSE
          CALL database_error('  Error in database: Reaction "activation" ')
        END IF

      END IF                                                             !! If input by user, skip block above
    END BLOCK blk_database_activation

    SELECT CASE (imintype(np,kmin))
    CASE (2,8)
      READ(18,'(a)',END=557) dummy1
      IF (iuser(5) == 0) CALL read_pairs('monod')
      IF (imintype(np,kmin) == 2) THEN
        READ(18,'(a)',END=557) dummy1
        IF (iuser(6) == 0) CALL read_pairs('inhibition')
      END IF
    CASE (9)  ! First-order biomass decay

      blk_biomass_decay: BLOCK

        IF (.NOT. ALLOCATED(biomass_decay)) THEN
          ALLOCATE(biomass_decay(mreact,mrct))
          biomass_decay = 0
        END IF

        ! Read biomass decay namelist
        biomass = ' '
        READ(18,NML=BiomassDecay,IOSTAT=ios)

        IF (ios /= 0) THEN
          WRITE(*,*) ' Error reading BiomassDecay namelist'
          WRITE(*,*) ' Mineral: ',TRIM(nammin_tmp(kmin))
          WRITE(*,*) ' IOSTAT: ',ios
          STOP
        END IF

        ! Find biomass in the unique mineral list
        ib = 0
        do_biomass: DO im = 1,nkin
          IF (biomass == nammin_tmp(im)) THEN
            ib = im
            EXIT do_biomass
          END IF
        END DO do_biomass

        IF (ib == 0) THEN
          WRITE(*,*) ' Biomass not found: ',TRIM(biomass)
          WRITE(*,*) ' Decay reaction: ',TRIM(nammin_tmp(kmin))
          STOP
        END IF

        biomass_decay(np,kmin) = ib

      END BLOCK blk_biomass_decay

    CASE DEFAULT  ! Exponential species dependence

      READ(18,'(a)',END=557) dummy1
      IF (iuser(3) == 0) THEN ! No user input, so read
        id = 1
        iff = mls
        CALL sschaine(dummy1,id,iff,ssch,ids,ls)
        lzs=ls
        CALL convan(ssch,lzs,res)
        IF (ssch == 'dependence') THEN
          ndepend(np,kmin) = 0
          id = ids + ls
          CALL sschaine(dummy1,id,iff,ssch,ids,ls)

          IF (ssch == ':') THEN

            DO
              id = ids + ls

            !!   ***********************************************
            !!    Now read string right after ":"

            CALL sschaine(dummy1,id,iff,ssch,ids,ls)
            IF (ls == 0) EXIT
              IF (ssch == 'HyperbolicInhibition') THEN

                HyperbolicInhibition(np,kmin) = .TRUE.
                !!                id = ids + ls
                !!                CALL sschaine(dummy1,id,iff,ssch,ids,ls)
                !!                lzs = ls
                !!                CALL stringtype(ssch,lzs,res)

                id = ids + ls
                CALL sschaine(dummy1,id,iff,ssch,ids,ls)
                lzs = ls
                Kformation(np,kmin) = DNUM(ssch)

                id = ids + ls
                CALL sschaine(dummy1,id,iff,ssch,ids,ls)
                lzs = ls
                HyperbolicInhibitionName(np,kmin) = ssch

                id = ids + ls
                CALL sschaine(dummy1,id,iff,ssch,ids,ls)
                lzs = ls
                HyperbolicInhibitionDepend(np,kmin) = DNUM(ssch)

                !! Now read first the K-formation term, then the species name, then the exponential dependence
                !!                READ(18,*) Kformation(np,kmin),HyperbolicInhibitionName(np,kmin),HyperbolicInhibitionDepend(np,kmin)

                speciesfound = .false.
                DO i = 1,ncomp
                  IF (ulab(i) == HyperbolicInhibitionName(np,kmin)) THEN
                    speciesfound = .true.
                    HyperbolicInhibitionPointer(np,kmin) = i
                  END IF
                END DO
                IF (speciesfound) THEN
                  CONTINUE
                ELSE
                  WRITE(*,*)
                  WRITE(*,*) ' Primary species not found for HyperbolicInhibition term in Dependence'
                  WRITE(*,*) ' Looking for: ', HyperbolicInhibitionName(np,kmin)
                  WRITE(*,*)
                  READ(*,*)
                  STOP
                END IF



              ELSE      !!! This should be the non-Monod selection

                ndepend(np,kmin) = ndepend(np,kmin) + 1
                IF (ndepend(np,kmin) > mpre) THEN
                  WRITE(*,*)
                  WRITE(*,*) ' Redimension parameter "mpre" in params.inc'
                  WRITE(*,*) ' Mpre = ',mpre
                  WRITE(*,*) ' Ndepend = ',ndepend(np,kmin)
                  WRITE(*,*)
                  READ(*,*)
                  STOP
                END IF
                lzs = ls
                CALL stringtype(ssch,lzs,res)
                NAME(ndepend(np,kmin)) = ssch
                id = ids + ls
                CALL sschaine(dummy1,id,iff,ssch,ids,ls)
                lzs = ls
                CALL stringtype (ssch,lzs,res)
                IF (res == 'a') THEN
                  CALL database_error('  Error in database: Reaction "dependence" ')
                ELSE
                  dep_tmp(ndepend(np,kmin)) = DNUM(ssch)
                END IF



              END IF

            END DO

            DO kk = 1,ndepend(np,kmin)
              dumstring = NAME(kk)
              CALL strip_total(NAME(kk),itot_tmp)
              CALL stringlen(dumstring,lss)
              speciesfound = .false.
              DO i = 1,ncomp
                IF (ulab(i) == NAME(kk)) THEN
                  idepend(kk,np,kmin) = i
                  speciesfound = .true.
                  namdep_nyf(kk,np,kmin) = 'found'
                  depend(kk,np,kmin) = dep_tmp(kk)
                  IF (itot_tmp == 1) THEN
                    itot_min(kk,np,kmin) = 1
                  END IF
                END IF
              END DO
              IF (speciesfound) THEN
                CONTINUE
              ELSE
                IF (itot_tmp == 1) THEN
                  WRITE(*,*)
                  WRITE(*,*) ' Cannot specify total concentration for other than'
                  WRITE(*,*) ' primary species in rate law: ',dumstring(1:lss)
                  WRITE(*,*)
                  READ(*,*)
                  STOP
                END IF

                !  If species is not among primary species, search later from list of secondary aqueous,
                !     exchange, and surface complex species (exchange and surface complexes not yet read)

                namdep_nyf(kk,np,kmin) = NAME(kk)
                depend(kk,np,kmin) = dep_tmp(kk)

              END IF

              CONTINUE

            END DO    !  End of loop through "ndepend" species

          ELSE
            CALL database_error(' Error in database: Reaction "dependence" ')
          END IF

        ELSE
          CALL database_error('  Error in database: Reaction "dependence" ')
        END IF


      END IF                                  !!  User input, so skip block above

blk_affinity_parameters: BLOCK

  REAL(DP) :: exponents(3)
  INTEGER :: j

  READ(18,'(a)',END=557) dummy1
  CALL first_token()

  AffinityFound = (ssch == 'affinitydependence' .OR. &
                   ssch == 'affinitydependence:' .OR. &
                   ssch == 'affinitydependence=')

  IF (AffinityFound) THEN

    ! Allow both attached and separated delimiters.

    IF (ssch == 'affinitydependence') THEN

      CALL next_token()

      IF (ssch /= ':' .AND. ssch /= '=') THEN
        CALL database_error( &
          'Expected : or = after AffinityDependence')
      END IF

    END IF

    DO j = 1,3
      CALL next_token()
      exponents(j) = numeric_token()
    END DO

    AffinityDepend1(np,kmin) = exponents(1)
    AffinityDepend2(np,kmin) = exponents(2)
    AffinityDepend3(np,kmin) = exponents(3)

  ELSE IF (ANY(imintype(np,kmin) == [1,12,13])) THEN

    CALL database_error( &
      'Expected AffinityDependence after dependence')

  END IF

  IF (AffinityDepend3(np,kmin) /= 1.0d0) THEN
    CALL database_error('AffinityDepend3 not supported')
  END IF

END BLOCK blk_affinity_parameters
      
      SELECT CASE (imintype(np,kmin))
      CASE (12)
        READ(18,'(a)',END=557) dummy1
        IF (iuser(6) == 0) CALL read_pairs('inhibition')
      CASE (13)
        READ(18,'(a)',END=557) dummy1
        CALL read_pairs('passivation')
      END SELECT

    END SELECT

  ELSE            ! Mineral name not followed by "label"

    WRITE(*,*)
    WRITE(*,*) ' Error in database in "label" statement'
    WRITE(*,*) ' Mineral = ',tempmin(1:lsave)
    WRITE(*,*)
    READ(*,*)
    STOP

  END IF

ELSE

  !!!  write(*,*) tempmin
  CALL breakfind
  CYCLE loop_database

END IF

EXIT loop_database
END DO loop_database
END DO loop_input

300 CLOSE(UNIT=18,STATUS='keep')


2001 FORMAT(20(1X,f7.2))

blk_release_workspace: BLOCK
  DEALLOCATE(name)
  DEALLOCATE(namspecies)
  DEALLOCATE(dep_tmp)
  DEALLOCATE(iuseR)
  DEALLOCATE(rinhibit_tmp)
  DEALLOCATE(rpassivate_tmp)
  DEALLOCATE(halfsat_tmp)

  i = size(namAssociate,1)
  ALLOCATE(workchar1(i))
  workchar1 = namAssociate
  DEALLOCATE(namAssociate)
  ALLOCATE(namAssociate(nkin))
  IF(nkin /= 0) namAssociate(1:nkin) = workchar1(1:nkin)
  DEALLOCATE(workchar1)

  i = SIZE(mintype)
  ALLOCATE(workint(i))
  workint = mintype
  DEALLOCATE(mintype)
  ALLOCATE(mintype(nkin+50))
  IF (nkin > 0) mintype(1:nkin) = workint(1:nkin)
  mintype(nkin+1:) = 0
  DEALLOCATE(workint)
END BLOCK blk_release_workspace

!!  Check that the "associated" minerals are in the list

blk_mineral_associations: BLOCK
  IF (ALLOCATED(MineralID)) THEN
    DEALLOCATE(MineralID)
    ALLOCATE(MineralID(nkin))
  ELSE
    ALLOCATE(MineralID(nkin))
  END IF


  DO k = 1,nkin
    MineralFound = .FALSE.
    MineralID(k) = k
    IF (namAssociate(k) /= ' ') THEN         !! Check to make sure the mineral is in the list
      DO kk = 1,nkin
        IF (nammin_tmp(kk) == namAssociate(k)) THEN
          MineralFound = .TRUE.
          MineralID(k) = kk
        END IF
      END DO
      IF (MineralFound) THEN
        CONTINUE
      ELSE
        dumstring = namAssociate(k)
        CALL stringlen(dumstring,lss)
        tempmin = nammin_tmp(k)
        CALL stringlen(tempmin,lsave)
        WRITE(*,*)
        WRITE(*,*) ' Cannot find associated mineral for update of volume fraction '
        WRITE(*,*) ' Searching for mineral: ',dumstring(1:lss)
        WRITE(*,*) ' Associated with mineral: ', tempmin(1:lsave)
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF
    ELSE
      CONTINUE
    END IF
  END DO

  IF (ALLOCATED(MineralAssociate)) THEN
    DEALLOCATE(MineralAssociate)
    ALLOCATE(MineralAssociate(nkin))
  ELSE
    ALLOCATE(MineralAssociate(nkin))
  END IF

  DO k = 1,nkin
    IF (namAssociate(k) /= ' ') THEN
      MineralAssociate(k) = .TRUE.
    ELSE
      MineralAssociate(k) = .FALSE.
    END IF
  END DO
END BLOCK blk_mineral_associations

!DEALLOCATE(sto)
!DEALLOCATE(ax)
!DEALLOCATE(ainv)
!DEALLOCATE(bx)
!DEALLOCATE(yx)
!DEALLOCATE(indx)

RETURN

557 CALL database_error('Unexpected end of mineral kinetics database')
STOP

556 WRITE(*,*) ' Error in reading rate dependence in database'
WRITE(*,*) ' Mineral = ',tempmin(1:lsave)
WRITE(*,*) ' Label = ',templabel(1:lenlabel)
WRITE(*,*)
READ(*,*)
STOP
334 WRITE(*,*) ' Error in opening database file'
WRITE(*,*) ' Looking for: ',data1
WRITE(*,*)
READ(*,*)
STOP


CONTAINS

  SUBROUTINE database_error(message)
    CHARACTER(*), INTENT(IN) :: message
    WRITE(*,*) TRIM(message)
    WRITE(*,*) ' Mineral = ',TRIM(nammin_tmp(kmin))
    WRITE(*,*) ' Label = ',TRIM(rlabel(np,kmin))
    WRITE(*,*) ' Record = ',TRIM(dummy1)
    READ(*,*)
    STOP
  END SUBROUTINE database_error

  SUBROUTINE first_token()
    id = 1
    iff = mls
    CALL sschaine(dummy1,id,iff,ssch,ids,ls)
    lzs = ls
    IF (ls > 0) CALL convan(ssch,lzs,res)
  END SUBROUTINE first_token

  SUBROUTINE next_token()
    id = ids + ls
    CALL sschaine(dummy1,id,iff,ssch,ids,ls)
  END SUBROUTINE next_token

  FUNCTION numeric_token() RESULT(value)
    REAL(DP) :: value
    INTEGER :: status
    value = 0.0d0
    IF (ls == 0) CALL database_error('Missing numeric parameter')
    IF (VERIFY(TRIM(ssch),'0123456789+-.eEdD') /= 0) CALL database_error('Invalid numeric parameter')
    READ(ssch,*,IOSTAT=status) value
    IF (status /= 0) CALL database_error('Invalid numeric parameter')
  END FUNCTION numeric_token

  SUBROUTINE strip_total(species,flag)
    CHARACTER(*), INTENT(INOUT) :: species
    INTEGER(I4B), INTENT(OUT) :: flag
    flag = 0
    IF (species(1:4) == 'tot_') THEN
      species = species(5:)
      flag = 1
    END IF
  END SUBROUTINE strip_total

  FUNCTION species_index(species) RESULT(idx)
    CHARACTER(*), INTENT(IN) :: species
    INTEGER :: idx,j
    idx = 0
    DO j=1,ncomp+nspec
      IF (ulab(j) == species) THEN
        idx = j
        RETURN
      END IF
    END DO
  END FUNCTION species_index

  SUBROUTINE read_input_pair(kind)
    CHARACTER(*), INTENT(IN) :: kind
    CHARACTER(mls) :: species
    INTEGER :: count, capacity, status
    REAL(DP) :: value
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    IF (ls == 0) CALL database_error('Missing input species for '//kind)
    species = ssch
    id = ids + ls
    CALL sschaine(zone,id,iff,ssch,ids,ls)
    IF (ls == 0) CALL database_error('Missing input constant for '//kind)
    value = numeric_token()
    SELECT CASE (kind)
    CASE ('monod')
      count = nmonod(np,kmin) + 1
      capacity = MIN(mpre,SIZE(imonod,1),SIZE(kmonod,1),SIZE(halfsat,1),SIZE(itot_monod,1))
    CASE ('inhibition')
      count = ninhibit(np,kmin) + 1
      capacity = MIN(mpre,SIZE(inhibit,1),SIZE(rinhibit,1),SIZE(itot_inhibit,1))
    END SELECT
    IF (count > capacity) CALL database_error('Too many input '//kind//' terms')
    CALL store_kinetic_pair(kind,species,value,count)
    IF (kind == 'monod') THEN
      nmonod(np,kmin) = count
    ELSE
      ninhibit(np,kmin) = count
    END IF
  END SUBROUTINE read_input_pair

  SUBROUTINE store_kinetic_pair(kind,species,value,count)
    CHARACTER(*), INTENT(IN) :: kind
    CHARACTER(*), INTENT(INOUT) :: species
    REAL(DP), INTENT(IN) :: value
    INTEGER(I4B), INTENT(IN) :: count
    INTEGER(I4B) :: flag,idx
      CALL strip_total(species,flag)
      IF (kind == 'monod') THEN
        SELECT CASE (species)
        CASE ('self','Self','SELF')
          kmonod(count,np,kmin) = 1
          imonod(count,np,kmin) = 0
          halfsat(count,np,kmin) = value
          RETURN
        END SELECT
      END IF
      idx = species_index(species)
      IF (idx == 0) CALL database_error('Unknown species: '//TRIM(species))
      IF (flag == 1 .AND. idx > ncomp) CALL database_error('Total concentration requires primary species')
      SELECT CASE (kind)
      CASE ('monod')
        imonod(count,np,kmin) = idx
        halfsat(count,np,kmin) = value
        itot_monod(count,np,kmin) = flag
      CASE ('inhibition')
        inhibit(count,np,kmin) = idx
        rinhibit(count,np,kmin) = value
        itot_inhibit(count,np,kmin) = flag
      END SELECT
  END SUBROUTINE store_kinetic_pair

  SUBROUTINE read_pairs(kind)
    CHARACTER(*), INTENT(IN) :: kind
    CHARACTER(mls) :: species
    INTEGER(I4B) :: count,flag,idx,capacity
    REAL(DP) :: value
    CALL first_token()
    IF (kind == 'monod') THEN
      IF (ssch /= 'monod_term' .AND. ssch /= 'monod_terms') CALL database_error('Expected Monod terms')
      capacity = MIN(mpre,SIZE(imonod,1),SIZE(kmonod,1),SIZE(halfsat,1),SIZE(itot_monod,1))
    ELSE
      IF (ssch /= kind) CALL database_error('Expected '//kind)
      IF (kind == 'inhibition') THEN
        capacity = MIN(mpre,SIZE(inhibit,1),SIZE(rinhibit,1),SIZE(itot_inhibit,1))
      ELSE
        IF (.NOT. ALLOCATED(passivatename)) THEN
          ALLOCATE(passivatename(10,mreact,mrct))
          passivatename = ' '
        END IF
        capacity = MIN(10,SIZE(passivatename,1),SIZE(rpassivate,1))
      END IF
    END IF
    CALL next_token()
    IF (ssch /= ':') CALL database_error('Expected colon after '//kind)
    count = 0
    DO
      CALL next_token()
      IF (ls == 0) EXIT
      IF (count >= capacity) CALL database_error('Too many '//kind//' terms')
      count = count + 1
      species = ssch
      CALL next_token()
      value = numeric_token()
      IF (kind == 'passivation') THEN
        passivatename(count,np,kmin) = species
        rpassivate(count,np,kmin) = value
        CYCLE
      END IF
      CALL store_kinetic_pair(kind,species,value,count)
    END DO
    SELECT CASE (kind)
    CASE ('monod')
      nmonod(np,kmin) = count
    CASE ('inhibition')
      ninhibit(np,kmin) = count
    CASE ('passivation')
      npassivate(np,kmin) = count
    END SELECT
  END SUBROUTINE read_pairs

END SUBROUTINE read_minkin

