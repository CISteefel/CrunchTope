!!! *** Copyright Notice ***!!! *** Copyright Notice ***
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

SUBROUTINE jacmin(ncomp,nspec,nexchange,nsurf,nkin,nrct,jx,jy,jz,ikph,iko2,time,round)
  USE crunchtype, ONLY: DP,I4B
  IMPLICIT NONE
  INTEGER(I4B), INTENT(IN) :: ncomp,nspec,nexchange,nsurf,nkin,nrct,jx,jy,jz,ikph,iko2,round
  REAL(DP), INTENT(IN) :: time
  REAL(DP) :: cache_rdiffmax(0,nkin)
  INTEGER(I4B) :: cache_ilim(0,nkin)

  CALL jacmin_with_diffusion_cache(ncomp,nspec,nexchange,nsurf,nkin,nrct,jx,jy,jz,ikph,iko2,time,round, &
    0_I4B,cache_rdiffmax,cache_ilim)
END SUBROUTINE jacmin

SUBROUTINE jacmin_with_diffusion_cache(ncomp,nspec,nexchange,nsurf,nkin,nrct,jx,jy,jz,ikph,iko2,time,round, &
    cache_nrate,cache_rdiffmax,cache_ilim)
USE crunchtype
USE runtime
USE params
USE concentration
USE mineral
USE solver
USE medium
USE temperature
USE isotope
USE transport
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64, REAL64

IMPLICIT NONE

!********  INTERFACE BLOCKS  *************************


interface
  SUBROUTINE AffinityNumerical(ncomp,nrct,jx,jy,jz,np,k,sppTMP,AffinityTerm,time)
    USE crunchtype
    USE concentration, ONLY: gamma,sn,sppTMP10,ulab,ikh2o
    IMPLICIT NONE
    INTEGER(I4B), INTENT(IN)                                        :: ncomp
    INTEGER(I4B), INTENT(IN)                                        :: nrct
    INTEGER(I4B), INTENT(IN)                                        :: jx
    INTEGER(I4B), INTENT(IN)                                        :: jy
    INTEGER(I4B), INTENT(IN)                                        :: jz
    INTEGER(I4B), INTENT(IN)                                        :: np
    INTEGER(I4B), INTENT(IN)                                        :: k
    REAL(DP),DIMENSION(:),INTENT(IN)                                :: sppTMP
    REAL(DP), INTENT(OUT)                                           :: AffinityTerm
    REAL(DP), INTENT(IN)                                            :: time
  END SUBROUTINE AffinityNumerical
END interface


!********  END INTERFACE BLOCKS  *************************

!  External variables and arrays

INTEGER(I4B), INTENT(IN)                             :: ncomp
INTEGER(I4B), INTENT(IN)                             :: nspec
INTEGER(I4B), INTENT(IN)                             :: nexchange
INTEGER(I4B), INTENT(IN)                             :: nsurf
INTEGER(I4B), INTENT(IN)                             :: nkin
INTEGER(I4B), INTENT(IN)                             :: nrct
INTEGER(I4B), INTENT(IN)                             :: jx
INTEGER(I4B), INTENT(IN)                             :: jy
INTEGER(I4B), INTENT(IN)                             :: jz
INTEGER(I4B), INTENT(IN)                             :: ikph
INTEGER(I4B), INTENT(IN)                             :: iko2
REAL(DP), INTENT(IN)                                 :: time
INTEGER(I4B), INTENT(IN)                             :: round

!  Internal variables and arrays

REAL(DP)                                             :: tk
REAL(DP)                                             :: tkinv
REAL(DP)                                             :: reft
REAL(DP)                                             :: porfactor

REAL(DP)                                             :: AffinityTerm
REAL(DP)                                             :: AffinityJacobianTerm
REAL(DP)                                             :: perturb
REAL(DP)                                             :: termTMP
REAL(DP)                                             :: sign
REAL(DP)                                             :: term1
REAL(DP)                                             :: AffinityPowerFactor  ! Affinity Jacobian power, not TST log multiplier
REAL(DP)                                             :: snormTMP

INTEGER(I4B)                                         :: k
INTEGER(I4B)                                         :: np
INTEGER(I4B)                                         :: i
INTEGER(I4B)                                         :: i2
INTEGER(I4B)                                         :: is
INTEGER(I4B)                                         :: iss
INTEGER(I4B)                                         :: ix
INTEGER(I4B)                                         :: kk
INTEGER(I4B)                                         :: ksp

REAL(DP)                                             :: RateFactor
REAL(DP)                                             :: RateFactorTMP
REAL(DP)                                             :: CubicTerm
REAL(DP)                                             :: SilogCubic

REAL(DP)                                             :: CorrectedTerm
REAL(DP)                                             :: CheckDiff
REAL(DP)                                             :: Al
REAL(DP)                                             :: PartialSnorm

REAL(DP)                                             :: tmp1
REAL(DP)                                             :: tmp2
REAL(DP)                                             :: tmp3
REAL(DP)                                             :: tmp4

REAL(DP)                                             :: factor1
REAL(DP)                                             :: factor2
REAL(DP)                                             :: SaturationTerm
REAL(DP), PARAMETER                                  :: tiny=1.D-12
!!  For numerical derivatives
REAL(DP), DIMENSION(ncomp)                           :: jac_check

CHARACTER (LEN=5)                                    :: Dumstring

REAL(DP)                                             :: dependTMP
REAL(DP)                                             :: surftmp

INTEGER(I4B)                                                    :: kIsotopologue
INTEGER(I4B)                                                    :: Isotopologue
INTEGER(I4B)                                                    :: kMineralRare
INTEGER(I4B)                                                    :: kMineralCommon
INTEGER(I4B)                                                    :: iPrimaryRare
INTEGER(I4B)                                                    :: iPrimaryCommon

INTEGER(I4B)                                                    :: kIsotopologuePoint


REAL(DP)                                             :: DenomSquared
REAL(DP)                                             :: Denom
REAL(DP)                                             :: AffinityInitial

REAL(DP)                                             :: denominator
LOGICAL(LGT)                                         :: SetToAqueousMoleFraction


REAL(DP)                                             ::  termHyperbolic


REAL(DP)                                                        :: MoleFractionMineral

! biomass
INTEGER(I4B)                                                    :: ib, jj
! biomass end

!! Nucleation
REAL(DP)                                                        :: AffinityTMP
REAL(DP)                                                        :: sumiap
REAL(DP)                                                        :: silnTMP

REAL(DP)                                                        :: BtimesSigma

REAL(DP)                                                        :: NucleationExponentialTerm
REAL(DP)                                                        :: v_min
REAL(DP)                                                        :: checkNucleation
REAL(DP), PARAMETER                                             :: BoltzmannTerm=1.3806E-20
REAL(DP)                                                        :: NucleationTerm
REAL(DP)                                                        :: testSigma

REAL(DP)                                                        :: liqsat_fac, sat

REAL(DP)                                                        :: lnActivity
CHARACTER (LEN=3)                                               :: ulabPrint

INTEGER(I4B)                                         :: id

!!! Diffusion limitation of rate
INTEGER(I4B), INTENT(IN) :: cache_nrate
REAL(DP), INTENT(IN) :: cache_rdiffmax(cache_nrate,nkin)
INTEGER(I4B), INTENT(IN) :: cache_ilim(cache_nrate,nkin)
REAL(DP)             :: total(ncomp)
REAL(DP)             :: nu(ncomp)
REAL(DP)             :: diff,supply_coefficient
LOGICAL              :: limit_component(ncomp)
REAL(DP)             :: ks
REAL(DP)             :: rsurf
REAL(DP)             :: rdiffmax
REAL(DP)             :: supply_draw,supply_dtotal,rmixed
REAL(DP)             :: diffjacfactor
REAL(DP)             :: ratio
INTEGER(I4B)         :: ilim
!!! Diffusion limitation of rate

INTEGER(INT64) :: count_start, count_end, count_rate

REAL(REAL64), SAVE :: jacmin_wall_total = 0.0_REAL64
REAL(REAL64)       :: elapsed_time

blk_jacobian_initialize: BLOCK
  CALL SYSTEM_CLOCK(COUNT_RATE=count_rate)
  CALL SYSTEM_CLOCK(COUNT=count_start)

  !!!NoFractionationDissolution = .false.

  IF (UseDiffusionLimit .OR. UseBidirectionalDiffusionLimit) THEN
    limit_component = .TRUE.
    limit_component(1) = .FALSE.
    IF (ikph /= 0) limit_component(ikph) = .FALSE.
    IF (iko2 /= 0) limit_component(iko2) = .FALSE.


    IF (UseBidirectionalDiffusionLimit) THEN
      ! Convert mineral-scale SI diffusivity to the legacy annual rate units.
      ! Select total concentrations from the active Newton state, not sn.
      IF (ikh2o >= 1 .AND. ikh2o <= ncomp) limit_component(ikh2o) = .FALSE.
      supply_coefficient = LegacyBidirectionalSupplyCoefficient(BidirectionalSupplyDiffusivity, &
                                                                 BidirectionalSupplyLength)
      CALL LegacySupplyTotals(ncomp,nspec,jx,jy,jz,cache_nrate > 0,total)
    ELSE IF (idiffus == 0) THEN
      diff = dzero*EXP((activation/rgas)* &
         (tk25 - 1.0_DP/(273.15_DP + t(jx,jy,jz))))
    ELSE
      diff = dcoeff
    END IF

  END IF

  SetToAqueousMoleFraction = .FALSE.

  IF (JacobianNumerical) THEN

    write(*,*)
    write(*,*) ' Numerical Jacobian associated with Hellmann rate law no longer supported'
    write(*,*)
    stop

  END IF

  tk = t(jx,jy,jz) + 273.15D0
  tkinv = 1.0d0/tk
  reft = 1.0d0/298.15d0
  porfactor = (por(jx,jy,jz)/porin(jx,jy,jz))**(0.666666D0)
  !!porfactor = 1.0d0
  !!porfactor = por(jx,jy,jz)
  IF (DampRateInLowPorosity .AND. por(jx,jy,jz) < 0.001) THEN
    porfactor = porfactor*PorosityDamp
  END IF

  porfactor = 1.0d0

  IF (nIsotopeMineral > 0) THEN
    dMoleFractionAqueousCommon = 0.0d0
    dMoleFractionAqueousRare   = 0.0d0
  END IF
END BLOCK blk_jacobian_initialize

blk_isotope_aqueous_derivatives: BLOCK
  DO Isotopologue = 1,nIsotopePrimary
    iPrimaryRare = isotopeRare(Isotopologue)
    iPrimaryCommon = isotopeCommon(Isotopologue)
    Denom = ( sp10(iPrimaryRare,jx,jy,jz) + sp10(iPrimaryCommon,jx,jy,jz) )
    DenomSquared = Denom*Denom
    dMoleFractionAqueousRare(iPrimaryRare,isotopologue)   =        &
      sp10(iPrimaryRare,jx,jy,jz)*   (-sp10(iPrimaryRare,jx,jy,jz)/DenomSquared + 1.0d0/Denom)
    dMoleFractionAqueousCommon(iPrimaryCommon,isotopologue) =    &
      sp10(iPrimaryCommon,jx,jy,jz)* (-sp10(iPrimaryCommon,jx,jy,jz)/DenomSquared + 1.0d0/Denom)
    dMoleFractionAqueousRare(iPrimaryCommon,isotopologue)   =  sp10(iPrimaryCommon,jx,jy,jz)*   (-sp10(iPrimaryRare,jx,jy,jz)/DenomSquared)
    dMoleFractionAqueousCommon(iPrimaryRare,isotopologue)   =  sp10(iPrimaryRare,jx,jy,jz)*   (-sp10(iPrimaryCommon,jx,jy,jz)/DenomSquared)

  END DO
END BLOCK blk_isotope_aqueous_derivatives

jac_rmin = 0.0d0

DO k = 1,nkin

  blk_mineral_initialize: BLOCK
    IF (nisotopemineral > 0) THEN
      IF (kPointerIsotope(k)/= 0) THEN
        kIsotopologue  = kPointerIsotope(k)
        kMineralRare   = kIsotopeRare(kIsotopologue)
        KMineralCommon = kIsotopeCommon(kIsotopologue)
      END IF
    END IF

    checkSaturation = .FALSE.
    UseDissolutionOnly = .FALSE.
  END BLOCK blk_mineral_initialize

!!  IF (imintype(1,k) == 5 .AND. imintype(2,k) == 4 .AND. iterat >= 1) THEN
!!    checkSaturation = .TRUE.
!!  END IF
!!  IF (DABS(silog(1,k)) < 0.00001 .AND. checkSaturation) THEN
!!    UseDissolutionOnly = .TRUE.
!!  END IF


!!  Ivolume(k) == 1 means rate is set to just deplete current mineral volume fraction (so no Jacobian needed)
!!  Imintype(1,k) ==6 .OR. 7 means forwward and reverse irreversible, with surface area set constant to 1.0

  IF (ivolume(k) == 1 .OR. imintype(1,k) == 6 .OR. imintype(1,k) == 7) THEN

    jac_rmin(:,:,k) = 0.0d0

  ELSE   !! Case where Jacobian of mineral reactions are calculated (block above skips all computation of Jacobian)

    DO np = 1,nreactmin(k)

      IF (surf(np,k) == 0.0D0 .OR. imintype(np,k) == 9) CYCLE
      jac_pre(:,np) = 0.0d0
      jac_sat = 0.0d0

!***********  What surface area to use ************************

!!  Taken from reaction.F90

! ************* Saturation state dependence of rate ********

      blk_affinity_derivatives: BLOCK
        IF (si(np,k) >= 1.0d0) THEN
          sign = 1.0d0
        ELSE
          sign = -1.0d0
        END IF

  !!    If .NOT. biomass
        IF (imintype(np,k) /= 8) THEN

          IF (AffinityDepend1(np,k) == 1.0D0) THEN
            term1 = sign*DABS(snorm(np,k) - 1.0D0)
          ELSE
  !!!       Should be the general case, with nonlinear exponents on "snorm" term possible (calculated in reactionTope)
            term1 = sign*DABS(snorm(np,k) - 1.0D0)**(AffinityDepend1(np,k))
          END IF

          IF (imintype(np,k) == 5 .OR. UseDissolutionOnly) THEN                          !! Dissolution only

            AffinityTerm = MIN(0.0d0,term1)

  !!          END IF
          ELSE IF (imintype(np,k) == 4) THEN                               !! Precipitation only

            AffinityTerm = MAX(0.0d0,term1)

          ELSE IF (imintype(np,k) == 10) THEN                            !! Nucleation case

            v_min = 4.6629E-29

            IF (si(np,k) > 1.0) THEN

              checkNucleation = 16.0/3.0 * 3.1415 * v_min**2/(BoltzmannTerm**3 * Tk**3) *   &
                SigmaNucleation(np,k)**3 / siln(np,k)**2

              BtimesSigma = Bnucleation(np,k)*SigmaNucleation(np,k)*SigmaNucleation(np,k)*SigmaNucleation(np,k)
              NucleationTerm = checkNucleation
              NucleationExponentialTerm = DEXP(-checkNucleation)

              AffinityTerm = Azero25C(np,k)*NucleationExponentialTerm

            ELSE
              AffinityTerm = 0.0d0
            END IF
          ELSE
            AffinityTerm = term1
          END IF

          IF (imintype(np,k) == 3 .OR. imintype(np,k) == 2) THEN           !! Monod or irreversible
            AffinityTerm = sign
          END IF

          IF (imintype(np,k) /= 3 .AND. imintype(np,k) /= 2) THEN         !! Everything but Monod and irreversible

  !!        First do nucleation case (imintype = 10)

            IF (imintype(np,k) == 10) THEN

              IF (si(np,k) > 1.0d0) THEN
  !!!  **********  Numerical derivative **********************
  ! TODO_NUMERICAL: Review perturbed activity and inner-loop index.
                IF (nIsotopeMineral == 0 .AND. kcrossaff(np,k) == 0) THEN
                  ! d[A exp(-B/L**2)]/du = A exp(-B/L**2)*2B/L**3*dL/du
                  DO i = 1,ncomp
                    ulabPrint = ulab(i)
                    IF (ulabPrint == 'H2O' .OR. ulabPrint == 'HHO') CYCLE
                    jac_sat(i) = AffinityTerm*2.0d0*checkNucleation / siln(np,k) * &
                      decay_correct(i,k)*mumin(np,k,i)
                  END DO
                ELSE
                perturb = 1.0D-09
                sppTMP(:)   = sp(:,jx,jy,jz)
                sppTMP10(:) = sp10(:,jx,jy,jz)

                AffinityInitial = AffinityTerm
                DO i = 1,ncomp
                  sppTMP(i) = sppTMP(i) + perturb
                  sppTMP10(i) = DEXP(sppTMP(i))

                  sumiap = 0.0D0
                  DO i2 = 1,ncomp

                    ulabPrint = ulab(i2)
                    IF (ulabPrint(1:3) == 'H2O' .or. ulabPrint(1:3) == 'HHO') THEN
                      lnActivity = lngamma(i2,jx,jy,jz)
                    ELSE
                      lnActivity = sppTMP(i2) + lngamma(i2,jx,jy,jz)
                    END IF

                    sumiap = sumiap + mumin(1,k,i2)*lnActivity

                  END DO

                  silnTMP = (sumiap - keqmin(1,k,jx,jy,jz))

                  checkNucleation = 16.0/3.0 * 3.1415 * v_min**2/(BoltzmannTerm**3 * Tk**3) *   &
                    SigmaNucleation(np,k)**3 / silnTMP**2

                  NucleationTerm = checkNucleation
                  NucleationExponentialTerm = DEXP(-checkNucleation)
                  AffinityTMP = Azero25C(np,k)*NucleationExponentialTerm

                  jac_sat(i) = (AffinityTMP - AffinityInitial)/perturb
  !!!              jac_sat(i) = jac_check(i)
                  sppTMP(i) = sp(i,jx,jy,jz)
                  sppTMP10(i) = sp10(i,jx,jy,jz)
                END DO
                END IF
  !!!  *******************************************************
              ELSE
                jac_sat = 0.0d0
              END IF

  !!        Then strictly first order TST type rate laws:
            ELSE IF (AffinityDepend1(np,k) == 1.0d0 .AND. AffinityDepend2(np,k) == 1.0d0 .AND. AffinityDepend3(np,k) == 1.0d0) THEN

              IF (IsotopeMineralRare(k)) THEN

                jac_sat = 0.0d0

                DO i = 1,ncomp

                  jac_sat(i) = mumin(np,k,i)*si(np,k)

                END DO

                kIsotopologue  = kPointerIsotope(k)
                kMineralRare   = kIsotopeRare(kIsotopologue)
                KMineralCommon = kIsotopeCommon(kIsotopologue)
                isotopologue   = PointerToPrimaryIsotope(kIsotopologue)
                iPrimaryCommon = isotopeCommon(Isotopologue)
                iPrimaryRare   = isotopeRare(Isotopologue)

                IF (MineralAssociate(kMineralCommon)) THEN
                  kIsotopologuePoint = kPointerIsotope( MineralID(kMineralCommon) )
                ELSE
                  kIsotopologuePoint = kIsotopologue
                END IF

                IF (isotopeBackReactionOption(kIsotopologuePoint) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN


                  jac_sat(iPrimaryRare)   = jac_sat(iPrimaryRare) + si(np,k) *                                                       &
                    (-mumin(1,kMineralCommon,iPrimaryCommon))/MoleFractionAqueousRare(Isotopologue)          &
                    * dMoleFractionAqueousRare(iPrimaryRare,isotopologue)

                  jac_sat(iPrimaryCommon) = si(np,k) *                                                                               &
                    (-mumin(1,kMineralCommon,iPrimaryCommon))/MoleFractionAqueousRare(Isotopologue)          &
                    * dMoleFractionAqueousRare(iPrimaryCommon,isotopologue)

                ELSE

                  CONTINUE

                END IF

                IF (imintype(np,k) == 4 .AND. silog(np,k) < 0.0d0) THEN    !! Precipitation only
                  jac_sat = 0.0d0
                END IF

                IF (imintype(np,k) == 5 .AND. silog(np,k) > 0.0d0) THEN   !! Dissolution only
                  jac_sat = 0.0d0
                END IF

              ELSE IF (IsotopeMineralCommon(k)) THEN

                jac_sat = 0.0d0

                DO i = 1,ncomp

                  jac_sat(i) = mumin(np,k,i)*si(np,k)

                END DO

                kIsotopologue  = kPointerIsotope(k)
                kMineralRare   = kIsotopeRare(kIsotopologue)
                KMineralCommon = kIsotopeCommon(kIsotopologue)
                isotopologue   = PointerToPrimaryIsotope(kIsotopologue)
                iPrimaryCommon = isotopeCommon(Isotopologue)
                iPrimaryRare   = isotopeRare(Isotopologue)

                IF (MineralAssociate(kMineralCommon)) THEN
                  kIsotopologuePoint = kPointerIsotope( MineralID(kMineralCommon) )
                ELSE
                  kIsotopologuePoint = kIsotopologue
                END IF

                IF (isotopeBackReactionOption(kIsotopologuePoint) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN


                  jac_sat(iPrimaryCommon) = jac_sat(iPrimaryCommon) + si(np,k) *                                                &
                    (-mumin(1,kMineralCommon,iPrimaryCommon))/MoleFractionAqueousCommon(Isotopologue)   &
                    * dMoleFractionAqueousCommon(iPrimaryCommon,isotopologue)
                  jac_sat(iPrimaryRare)   = si(np,k) *                                                                          &
                    (-mumin(1,kMineralCommon,iPrimaryCommon))/MoleFractionAqueousCommon(Isotopologue)   &
                    * dMoleFractionAqueousCommon(iPrimaryRare,isotopologue)
                ELSE

                  CONTINUE

                END IF

                IF (imintype(np,k) == 4 .AND. silog(np,k) < 0.0d0) THEN    !! Precipitation only
                  jac_sat = 0.0d0
                END IF

                IF (imintype(np,k) == 5 .AND. silog(np,k) > 0.0d0) THEN   !! Dissolution only
                  jac_sat = 0.0d0
                END IF

              ELSE

                DO i = 1,ncomp

                  jac_sat(i) = mumin(np,k,i)*si(np,k)

                END DO

                IF (imintype(np,k) == 4 .AND. silog(np,k) < 0.0d0) THEN    !! Precipitation only
                  jac_sat = 0.0d0
                END IF

                IF (imintype(np,k) == 5 .AND. silog(np,k) > 0.0d0) THEN   !! Dissolution only
                  jac_sat = 0.0d0
                END IF

              END IF

            ELSE IF ( AffinityDepend1(np,k) /= 1.0d0 .AND. AffinityDepend2(np,k) == 1.0d0 .AND. AffinityDepend3(np,k) == 1.0d0) THEN

              SaturationTerm = (si(np,k) - 1.0d0)
              IF (saturationterm == 0.0d0) THEN
                AffinityPowerFactor = 0.0d0
              ELSE
                AffinityPowerFactor = (DABS(SaturationTerm))**(AffinityDepend1(np,k)-1.0d0)
              END IF

              DO i = 1,ncomp

                jac_sat(i) = mumin(np,k,i)*si(np,k)* AffinityDepend1(np,k)*AffinityDepend2(np,k) * AffinityPowerFactor

                IF (imintype(np,k) == 4 .AND. silog(np,k) < 0.0d0) THEN   !! Precipitation only
                  jac_sat(i) = 0.0d0
                END IF

                IF (imintype(np,k) == 5 .AND. silog(np,k) > 0.0d0) THEN   !! Dissolution only
                  jac_sat(i) = 0.0d0
                END IF

              END DO

  ! Unit outer exponent: no extra absolute saturation factor.
            ELSE IF ( AffinityDepend1(np,k) == 1.0d0 .AND. AffinityDepend2(np,k) /= 1.0d0 .AND. AffinityDepend3(np,k) == 1.0d0) THEN

              SaturationTerm = ( si(np,k)**AffinityDepend2(np,k) - 1.0d0 )
              AffinityPowerFactor = 1.0d0

              DO i = 1,ncomp

                jac_sat(i) = mumin(np,k,i)*si(np,k)* AffinityDepend1(np,k)*AffinityDepend2(np,k)*       &
                  ( si(np,k)**(AffinityDepend2(np,k)-1.0d0) ) * AffinityPowerFactor

                IF (imintype(np,k) == 4 .AND. silog(np,k) < 0.0d0) THEN   !! Precipitation only
                  jac_sat(i) = 0.0d0
                END IF

                IF (imintype(np,k) == 5 .AND. silog(np,k) > 0.0d0) THEN   !! Dissolution only
                  jac_sat(i) = 0.0d0
                END IF

              END DO

            ELSE IF ( (AffinityDepend1(np,k) /= 1.0d0 .OR. AffinityDepend2(np,k) /= 1.0d0) .AND. AffinityDepend3(np,k) == 1.0d0) THEN

              SaturationTerm = ( si(np,k)**AffinityDepend2(np,k) - 1.0d0 )
              IF (saturationterm == 0.0d0) THEN
                AffinityPowerFactor = 0.0d0
              ELSE
                AffinityPowerFactor = (DABS(SaturationTerm))**(AffinityDepend1(np,k)-1.0d0)

              END IF

              DO i = 1,ncomp

                jac_sat(i) = mumin(np,k,i)*si(np,k)* AffinityDepend1(np,k)*AffinityDepend2(np,k)*       &
                  ( si(np,k)**(AffinityDepend2(np,k)-1.0d0) ) * AffinityPowerFactor

                IF (imintype(np,k) == 4 .AND. silog(np,k) < 0.0d0) THEN   !! Precipitation only
                  jac_sat(i) = 0.0d0
                END IF

                IF (imintype(np,k) == 5 .AND. silog(np,k) > 0.0d0) THEN   !! Dissolution only
                  jac_sat(i) = 0.0d0
                END IF

              END DO

            ELSE          !!  Full numerical derivative

  !!  Numerical derivative for full Burch-Hellmann rate law (all exponents /= 1.0)
              IF (.NOT. JacobianNumerical) THEN
                write(*,*) ' Logical JacobianNumerical not turned to .TRUE., despite non-unitary exponents in mineral rate law'
                write(*,*)
                read(*,*)
                STOP
              END IF
              write(*,*)
              write(*,*) ' Hellmann rate law no longer supported'
              write(*,*)
              stop

            ENDIF

          END IF      !!! END of imintype(np,k) /= 2 or 3

        END IF        !!! END of imintype(np,k) /= 8

        IF (imintype(np,k) == 8) THEN
          jj = p_cat_min(k)
          AffinityTerm = 0.0D0
          jac_sat = 0.0D0
          IF ((si(np,k) > 1.0D0 .AND. direction_min(np,jj) == 1) .OR. &
              (si(np,k) < 1.0D0 .AND. direction_min(np,jj) == -1)) THEN
            AffinityTerm = sign*DABS(snorm(np,k)-1.0D0)
            DO i = 1,ncomp
              ulabPrint = ulab(i)
              IF (ulabPrint == 'H2O' .OR. ulabPrint == 'HHO') CYCLE
              jac_sat(i) = muminTMP(np,jj,i)*snorm(np,k)/chi_min(np,jj)
            END DO
          END IF
        END IF
      END BLOCK blk_affinity_derivatives
!   ! end biomass


!******** Far from equilibrium dependence of rate *********

!!    TST, irreversible, PrecipitationOnly, DissolutionOnly, TST-Inhibition
      blk_kinetic_derivatives: BLOCK
        SELECT CASE (imintype(np,k))
        CASE (1,3,4,5,10,12,13)

          DO kk = 1,ndepend(np,k)
            i = idepend(kk,np,k)
            IF (itot_min(kk,np,k) == 1) THEN    ! Dependence on total concentration
              IF (gimrt) THEN
                DO i2 = 1,ncomp
                  jac_pre(i2,np) = jac_pre(i2,np) + fjac(i2,i,jx,jy,jz)*depend(kk,np,k)* pre_rmin(np,k)/s(i,jx,jy,jz)
                END DO
              ELSE
                DO i2 = 1,ncomp
                  jac_pre(i2,np) = jac_pre(i2,np) + fjac_loc(i2,i)*depend(kk,np,k)* pre_rmin(np,k)/s(i,jx,jy,jz)
                END DO
              END IF
            ELSE
              IF (i <= ncomp) THEN   !  Primary species dependence
                jac_pre(i,np) = jac_pre(i,np) + pre_rmin(np,k)*depend(kk,np,k)
              ELSE                   !  Secondary species dependence
                ksp = i - ncomp
                DO i2 = 1,ncomp
                  jac_pre(i2,np) = jac_pre(i2,np) + pre_rmin(np,k)*depend(kk,np,k)*  &
                    muaq(ksp,i2)
                END DO
              END IF
            END IF
          END DO     !  End of of loop through aqueous species dependencies

          DO kk = 1,ndependex(np,k)
            ix = ixdepend(kk,np,k)
            DO i2 = 1,ncomp+nexchange
              jac_pre(i2,np) = jac_pre(i2,np) + pre_rmin(np,k)*dependex(kk,np,k)*  &
                muexc(ix,i2)
            END DO
          END DO     !  End of of loop through exchange species dependencies

          DO kk = 1,ndependsurf(np,k)
            is = isdepend(kk,np,k)
            dependTMP = dependsurf(kk,np,k)
            IF (is <= nsurf) THEN    !!  Primary surface complex dependence
              jac_pre(is+ncomp+nexchange,np) = jac_pre(is+ncomp+nexchange,np) + pre_rmin(np,k)*dependTMP
            ELSE
              iss = is - nsurf
              DO i2 = 1,ncomp+nsurf
                jac_pre(i2,np) = jac_pre(i2,np) + pre_rmin(np,k)*dependTMP*musurf(iss,i2)
              END DO
            END IF
          END DO

    !!  TST inhibition: differentiate the logarithm of each inhibition factor.
    !!  reaction uses term3 = SUM(LOG(K/(K+C))) and pre_rmin = EXP(term3).
    !!  Thus d(pre_rmin)/d(ln a_j) = -pre_rmin*C/(K+C)*d(ln C)/d(ln a_j).
    !!  No separate product accumulator (term2) is needed in the Jacobian.

          IF (imintype(np,k) == 12) THEN
            DO kk = 1,ninhibit(np,k)
              i = inhibit(kk,np,k)
              IF (i < 0) CYCLE  ! No aqueous derivative for mineral-dependent inhibition

              IF (itot_inhibit(kk,np,k) == 1) THEN
                factor1 = -pre_rmin(np,k) / &
                  (rinhibit(kk,np,k) + s(i,jx,jy,jz))
                DO i2 = 1,ncomp
                  IF (gimrt) THEN
                    jac_pre(i2,np) = jac_pre(i2,np) + factor1*fjac(i2,i,jx,jy,jz)
                  ELSE
                    jac_pre(i2,np) = jac_pre(i2,np) + factor1*fjac_loc(i2,i)
                  END IF
                END DO
              ELSE
                factor1 = -pre_rmin(np,k)*sp10(i,jx,jy,jz) / &
                  (rinhibit(kk,np,k) + sp10(i,jx,jy,jz))
                IF (i <= ncomp) THEN
                  jac_pre(i,np) = jac_pre(i,np) + factor1
                ELSE
                  ksp = i - ncomp
                  DO i2 = 1,ncomp
                    jac_pre(i2,np) = jac_pre(i2,np) + factor1*muaq(ksp,i2)
                  END DO
                END IF
              END IF
            END DO
          END IF

          !!! imintype = 13: passivation derivative is intentionally not yet included.
          !!! NOTE: This imintype = 13 rate term only depends on the volume fraction of the passivating mineral,
          !!! so it should not have a Jacobian entry (in contrast to inhibition on an aqueous species.

  ! Monod inhibition derivative included for type 2 below.
        CASE (2,8)
          blk_monod_product: BLOCK
            REAL(DP) :: jm_c, jm_k, jm_den, jm_f, jm_p
            REAL(DP) :: jm_dc(ncomp), jm_dp(ncomp), jm_df(ncomp)
            jm_p = 1.0D0
            jm_dp = 0.0D0
            DO kk = 1,nmonod(np,k)
              jm_k = halfsat(kk,np,k)
              jm_dc = 0.0D0
              i = imonod(kk,np,k)
              IF (i == 0 .AND. kmonod(kk,np,k) == 1) THEN
                jm_c = volfx(k,jx,jy,jz)/(volmol(k)*por(jx,jy,jz)*ro(jx,jy,jz)*satliq(jx,jy,jz))
              ELSE
                CALL jm_concentration(i,itot_monod(kk,np,k) == 1,jm_c,jm_dc)
              END IF
              jm_den = jm_c + jm_k
              jm_f = jm_c/jm_den
              jm_df = (jm_k/jm_den)*(jm_dc/jm_den)
              jm_dp = jm_f*jm_dp + jm_p*jm_df
              jm_p = jm_p*jm_f
            END DO
            IF (imintype(np,k) == 2) THEN
              DO kk = 1,ninhibit(np,k)
                i = inhibit(kk,np,k)
                CALL jm_concentration(i,itot_inhibit(kk,np,k) == 1,jm_c,jm_dc)
                jm_k = rinhibit(kk,np,k)
                jm_den = jm_c + jm_k
                jm_f = jm_k/jm_den
                jm_df = -jm_f*(jm_dc/jm_den)
                jm_dp = jm_f*jm_dp + jm_p*jm_df
                jm_p = jm_p*jm_f
              END DO
            END IF
            jac_pre(1:ncomp,np) = jm_dp
          END BLOCK blk_monod_product

        END SELECT
      END BLOCK blk_kinetic_derivatives

!!    Now the chain rule ---->

!!     DO i = 1,ncomp+nexchange+nsurf

      blk_rate_jacobian: BLOCK
        IF (imintype(np,k) == 8) THEN

  !!      pointer to biomass for current reaction
          jj = p_cat_min(k)
          ib = ibiomass_min(jj)

          DO i = 1,ncomp
            jac_rmin(i,np,k) =  surf(np,k)*actenergy(np,k)*rate0(np,k)*volfx(ib,jx,jy,jz)* &
              ( pre_rmin(np,k)*jac_sat(i) + jac_pre(i,np)*AffinityTerm  )
          END DO

  !!    biomass end

        ELSE

          IF (nIsotopeMineral > 0) THEN

            IF (IsotopeMineralCommon(k)) THEN
              kIsotopologue = kPointerIsotope(k)

              IF (MineralAssociate(kMineralCommon)) THEN
                kIsotopologuePoint = kPointerIsotope( MineralID(kMineralCommon) )
              ELSE
                kIsotopologuePoint = kIsotopologue
              END IF

              IF (isotopeBackReactionOption(kIsotopologuePoint) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue) ) THEN
                isotopologue = PointerToPrimaryIsotope(kIsotopologue)
                MoleFractionMineral = MoleFractionAqueousCommon(isotopologue)
                DO i = 1,ncomp
                  jac_rmin(i,np,k) =  surf(np,k)*actenergy(np,k)*rate0(np,k)* &
                    ( MoleFractionMineral*pre_rmin(np,k)*jac_sat(i) + MoleFractionMineral*jac_pre(i,np)*AffinityTerm  +  &
                    pre_rmin(np,k)*AffinityTerm*dMoleFractionAqueousCommon(i,isotopologue)  )
                END DO
              ELSE
                MoleFractionMineral = MoleFractionMineralCommon(kPointerIsotope(k))
                DO i = 1,ncomp
                  jac_rmin(i,np,k) =  MoleFractionMineral*surf(np,k)*actenergy(np,k)*rate0(np,k)* &
                    ( pre_rmin(np,k)*jac_sat(i) + jac_pre(i,np)*AffinityTerm )
                END DO
              END IF

            ELSE IF (IsotopeMineralRare(k)) THEN

              kIsotopologue = kPointerIsotope(k)

              IF (MineralAssociate(kMineralCommon)) THEN
                kIsotopologuePoint = kPointerIsotope( MineralID(kMineralCommon) )
              ELSE
                kIsotopologuePoint = kIsotopologue
              END IF

              IF (isotopeBackReactionOption(kIsotopologuePoint) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN

                isotopologue = PointerToPrimaryIsotope(kIsotopologue)
                MoleFractionMineral = MoleFractionAqueousRare(isotopologue)
  !!            Use the bulk surface area (common)
                surf(np,k) = surf(np,kIsotopeCommon(kIsotopologue))
                DO i = 1,ncomp
                  jac_rmin(i,np,k) =  surf(np,k)*actenergy(np,k)*rate0(np,k)* &
                    ( MoleFractionMineral*pre_rmin(np,k)*jac_sat(i) +   &
                    MoleFractionMineral*jac_pre(i,np)*AffinityTerm  +  &
                    pre_rmin(np,k)*AffinityTerm*dMoleFractionAqueousRare(i,isotopologue)  )
                END DO

              ELSE

                MoleFractionMineral = MoleFractionMineralRare(kPointerIsotope(k))
  !!            Use the bulk surface area (common)
                surf(np,k) = surf(np,kIsotopeCommon(kIsotopologue))
                KMineralCommon = kIsotopeCommon(kIsotopologue)

                IF (NoFractionationDissolution .and. IsotopeMineralRare(k) .and. si(np,k) < 1.0d0 ) THEN

                  DO i = 1,ncomp
                    jac_rmin(i,np,k) =  MoleFractionMineral*surf(np,k)*actenergy(np,k)*rate0(np,kMineralCommon)* &
                      ( pre_rmin(np,k)*jac_sat(i) + jac_pre(i,np)*AffinityTerm )
                  END DO
                ELSE
                  DO i = 1,ncomp
                    jac_rmin(i,np,k) =  MoleFractionMineral*surf(np,k)*actenergy(np,k)*rate0(np,k)* &
                      ( pre_rmin(np,k)*jac_sat(i) + jac_pre(i,np)*AffinityTerm )
                  END DO
                END IF

              END IF

            ELSE

              DO i = 1,ncomp
                jac_rmin(i,np,k) =  surf(np,k)*actenergy(np,k)*rate0(np,k)* &
                  ( pre_rmin(np,k)*jac_sat(i) + jac_pre(i,np)*AffinityTerm )
              END DO

            END IF

          ELSE    !! Non-isotope case

            blk_diffusion_jacobian: BLOCK
              DiffJacFactor = 1.0D0
              supply_dtotal = 0.0_DP

              IF (UseBidirectionalDiffusionLimit .AND. &
                  ANY(imintype(np,k) == [1, 4, 5, 12, 13])) THEN

                nu = mumin(np,k,1:ncomp)
                ks = rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)
                rsurf = ks*AffinityTerm
                CALL LegacyBidirectionalSupply(ncomp,total,nu,limit_component,supply_coefficient,rsurf, &
                  rmixed,supply_draw,supply_dtotal,ilim)
                DiffJacFactor = supply_draw

              ELSE IF (UseDiffusionLimit .AND. .NOT. UseBidirectionalDiffusionLimit .AND. &
                  silog(np,k) > 0.0D0 .AND. ANY(imintype(np,k) == [1, 4, 12, 13])) THEN

                ilim = -1
                IF (cache_nrate > 0) THEN
                  ilim = cache_ilim(np,k)
                  IF (ilim >= 0) rdiffmax = cache_rdiffmax(np,k)
                END IF
                IF (ilim < 0) THEN
                  DO i = 1,ncomp
                    nu(i) = mumin(np,k,i)
                    total(i) = sn(i,jx,jy,jz)
                  END DO
                  CALL DiffusionRateMax(ncomp,total,nu,diff,blength, &
                    limit_component,rdiffmax,ilim)
                END IF

                ks = rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)
                rsurf = ks*AffinityTerm

                ! The supply limit depends on sn, which is fixed during Newton iteration.
                IF (rsurf > 0.0D0 .AND. ilim /= 0) THEN
                  IF (rdiffmax <= 0.0D0) THEN
                    DiffJacFactor = 0.0D0
                  ELSE IF (rsurf <= rdiffmax) THEN
                    ratio = rsurf/rdiffmax
                    DiffJacFactor = 1.0D0/(1.0D0 + ratio)**2
                  ELSE
                    ratio = rdiffmax/rsurf
                    DiffJacFactor = (ratio/(1.0D0 + ratio))**2
                  END IF
                END IF

              END IF

              DO i = 1,ncomp
                jac_rmin(i,np,k) = surf(np,k)*actenergy(np,k)*rate0(np,k)* &
                  (pre_rmin(np,k)*jac_sat(i) + jac_pre(i,np)*AffinityTerm)*DiffJacFactor
              END DO

              ! The first term above is dR/dRsurf * dRsurf/dln(m).
              ! Add the implicit supply derivative using the same limiting
              ! component as the residual. fjac(i,ilim) is dC_ilim/dln(m_i).
              IF (supply_dtotal /= 0.0_DP) THEN
                DO i = 1,ncomp
                  jac_rmin(i,np,k) = jac_rmin(i,np,k) + &
                    surf(np,k)*supply_dtotal*fjac(i,ilim,jx,jy,jz)
                END DO
              END IF
            END BLOCK blk_diffusion_jacobian

          END IF

        END IF
      END BLOCK blk_rate_jacobian


    END DO    !! End of np loop through parallel reactions

  END IF      !! End of IF block for calculation of Jacobian

END DO        !! End of loop through minerals

blk_jacobian_timing: BLOCK
  CALL SYSTEM_CLOCK(COUNT=count_end)

  elapsed_time = REAL(count_end-count_start, DP) / &
    REAL(count_rate, DP)

  jacmin_wall_total = jacmin_wall_total + elapsed_time
END BLOCK blk_jacobian_timing


RETURN
CONTAINS
  SUBROUTINE jm_concentration(idx,is_total,val,dval)
    INTEGER(I4B), INTENT(IN) :: idx
    LOGICAL, INTENT(IN) :: is_total
    REAL(DP), INTENT(OUT) :: val,dval(ncomp)
    dval = 0.0D0
    IF (is_total) THEN
      val = s(idx,jx,jy,jz)
      IF (gimrt) THEN
        dval = fjac(1:ncomp,idx,jx,jy,jz)
      ELSE
        dval = fjac_loc(1:ncomp,idx)
      END IF
    ELSE
      val = sp10(idx,jx,jy,jz)
      IF (idx <= ncomp) THEN
        dval(idx) = val
      ELSE
        dval = val*muaq(idx-ncomp,1:ncomp)
      END IF
    END IF
  END SUBROUTINE jm_concentration
END SUBROUTINE jacmin_with_diffusion_cache
!  ***************************************************************
