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

SUBROUTINE reaction(ncomp,nkin,nrct,nspec,nexchange,nsurf,ndecay,jx,jy,jz,ikph,iko2,delt,time)
  USE crunchtype, ONLY: DP,I4B
  IMPLICIT NONE
  INTEGER(I4B), INTENT(IN) :: ncomp,nkin,nrct,nspec,nexchange,nsurf,ndecay,jx,jy,jz,ikph,iko2
  REAL(DP), INTENT(IN) :: delt,time
  REAL(DP) :: cache_rdiffmax(0,nkin)
  INTEGER(I4B) :: cache_ilim(0,nkin)

  CALL reaction_with_diffusion_cache(ncomp,nkin,nrct,nspec,nexchange,nsurf,ndecay,jx,jy,jz,ikph,iko2,delt,time, &
    0_I4B,cache_rdiffmax,cache_ilim)
END SUBROUTINE reaction

SUBROUTINE reaction_with_diffusion_cache(ncomp,nkin,nrct,nspec,nexchange,nsurf,ndecay,jx,jy,jz,ikph,iko2,delt,time, &
    cache_nrate,cache_rdiffmax,cache_ilim)
USE crunchtype
USE params
USE concentration
USE mineral
USE medium
USE temperature
USE runtime
USE NanoCrystal
USE isotope
USE transport
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64, REAL64

IMPLICIT NONE

INTEGER(I4B), INTENT(IN)                                        :: ncomp
INTEGER(I4B), INTENT(IN)                                        :: nkin
INTEGER(I4B), INTENT(IN)                                        :: nrct
INTEGER(I4B), INTENT(IN)                                        :: nspec
INTEGER(I4B), INTENT(IN)                                        :: nexchange
INTEGER(I4B), INTENT(IN)                                        :: nsurf
INTEGER(I4B), INTENT(IN)                                        :: ndecay
INTEGER(I4B), INTENT(IN)                                        :: jx
INTEGER(I4B), INTENT(IN)                                        :: jy
INTEGER(I4B), INTENT(IN)                                        :: jz
INTEGER(I4B), INTENT(IN)                                        :: ikpH
INTEGER(I4B), INTENT(IN)                                        :: iko2

REAL(DP), INTENT(IN)                                            :: delt
REAL(DP), INTENT(IN)                                            :: time

INTEGER(I4B), INTENT(IN) :: cache_nrate
REAL(DP), INTENT(OUT) :: cache_rdiffmax(cache_nrate,nkin)
INTEGER(I4B), INTENT(OUT) :: cache_ilim(cache_nrate,nkin)

!  Internal variables and arrays

REAL(DP)                                                        :: tk
REAL(DP)                                                        :: tkinv
REAL(DP)                                                        :: reft
REAL(DP)                                                        :: porfactor
REAL(DP)                                                        :: sumiap
REAL(DP)                                                        :: term2  ! Direct kinetic multiplier
REAL(DP)                                                        :: term3  ! Natural log of TST multiplier
REAL(DP)                                                        :: term1
REAL(DP)                                                        :: vcheck
REAL(DP)                                                        :: check
REAL(DP)                                                        :: checkmonod
REAL(DP)                                                        :: sign

INTEGER(I4B)                                                    :: k
INTEGER(I4B)                                                    :: np
INTEGER(I4B)                                                    :: i
INTEGER(I4B)                                                    :: is
INTEGER(I4B)                                                    :: kk
INTEGER(I4B)                                                    :: nex
INTEGER(I4B)                                                    :: ixx
INTEGER(I4B)                                                    :: l
INTEGER(I4B)                                                    :: kJapaneseGlassNoSilica

REAL(DP)                                                        :: RateFactor
REAL(DP)                                                        :: CubicTerm
REAL(DP)                                                        :: CorrectedTerm
REAL(DP)                                                        :: Al

REAL(DP)                                                        :: dependTMP
REAL(DP)                                                        :: surftmp
REAL(DP)                                                        :: MinConvert
REAL(DP)                                                        :: CheckRgas
REAL(DP)                                                        :: AffinityTerm

REAL(DP)                                                        :: Astar
REAL(DP)                                                        :: Bstar
REAL(DP)                                                        :: Sstar
REAL(DP)                                                        :: denominator

REAL(DP)                                                        :: TimeHours
REAL(DP)                                                        :: InhibitTerm



REAL(DP)                                                        :: MoleFractionMineral

INTEGER(I4B)                                                    :: kIsotopologue
INTEGER(I4B)                                                    :: Isotopologue
INTEGER(I4B)                                                    :: kMineralRare
INTEGER(I4B)                                                    :: kMineralCommon
INTEGER(I4B)                                                    :: kMineralRarePoint
INTEGER(I4B)                                                    :: kMineralCommonPoint
INTEGER(I4B)                                                    :: iPrimaryRare
INTEGER(I4B)                                                    :: iPrimaryCommon

INTEGER(I4B)                                                    :: kPoint

INTEGER(I4B)                                                    :: kIsotopologuePoint

REAL(DP)                                                        :: SaturationCloseToEquilibrium
REAL(DP)                                                        :: Term1RateConstant
REAL(DP)                                                        :: CheckRateAt1
REAL(DP)                                                        :: CheckRateAt2
REAL(DP)                                                        :: CallItEquilibrium

REAL(DP)                                                        :: CalciumCarbonateRatioEffect


REAL(DP)                                                        :: PoreFillFactor
REAL(DP)                                                        :: MineralVolumeSum
REAL(DP)                                                        :: PorosityFromSum
REAL(DP)                                                        :: NucleationExponentialTerm

! biomass
INTEGER(I4B)                                                    :: ib, jj
! end biomass


!! CrystalSizeDistribution
REAL(DP)                                                        :: SizeDepKeq
REAL(DP)                                                        :: AdjustKeq


!! Nucleation

REAL(DP)                                                        :: surfTotal
REAL(DP)                                                        :: BtimesSigma

REAL(DP)                                                        :: v_min
REAL(DP)                                                        :: checkNucleation
REAL(DP), PARAMETER                                             :: BoltzmannTerm=1.3806E-20
REAL(DP)                                                        :: NucleationTerm
REAL(DP)                                                        :: testSigma

REAL(DP)                                                        :: DecayTerm

REAL(DP)             :: lnActivity(ncomp)

CHARACTER (LEN=3)                                               :: ulabPrint
CHARACTER (LEN=10)                                               :: uMinPrint
REAL(DP)                                                        :: LoadingPressureEffect
REAL(DP)                                                        :: LogLoadingP
REAL(DP)                                                        :: StressPrint
REAL(DP)                                                        :: CheckSilog

!**********
!Specific to eastriver simulations (Lucien Stolze, June 2023)
REAL(DP)                                                        :: liqsat_fac
REAL(DP)                                                        :: attenuation_term
REAL(DP)                                                        :: sat
!**********

!!! Diffusion limitation of rate
REAL(DP)             :: total(ncomp)
REAL(DP)             :: nu(ncomp)
REAL(DP)             :: diff,supply_coefficient
LOGICAL              :: limit_component(ncomp)
REAL(DP)             :: ks
REAL(DP)             :: rsurf
REAL(DP)             :: rmixed
REAL(DP)             :: rdiffmax
REAL(DP)             :: supply_draw,supply_dtotal
INTEGER(I4B)         :: ilim

!!! Diffusion limitation of rate

INTEGER(INT64) :: count_start, count_end, count_rate

REAL(REAL64), SAVE :: reaction_wall_total = 0.0_REAL64
REAL(REAL64)       :: elapsed_time

blk_reaction_initialize: BLOCK
  CALL SYSTEM_CLOCK(COUNT_RATE=count_rate)
  CALL SYSTEM_CLOCK(COUNT=count_start)

  ! --- Your calculations ---

  rmin = 0.0d0
  ! A negative index marks a rate entry whose limit was not evaluated for this cell.
  cache_ilim = -1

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

  !!CSD    sigma(3) = 200.0/1000.0
  !!CSD    sigma(4) = 90.0/1000.0

  !  This routine calculates the reaction rates of the individual
  !  minerals.
  tk = t(jx,jy,jz) + 273.15D0
  tkinv = 1.0D0/tk
  reft = 1.0D0/298.15D0

  MineralVolumeSum = 0.0d0
  DO k = 1,nrct
    MineralVolumeSum = MineralVolumeSum + volfx(k,jx,jy,jz)
  END DO

  porfactor = (por(jx,jy,jz)/porin(jx,jy,jz))**(0.666666D0)
  !!porfactor = 1.0d0
  !!porfactor = por(jx,jy,jz)
  IF (DampRateInLowPorosity .AND. por(jx,jy,jz) < 0.001) THEN
    porfactor = porfactor*PorosityDamp
  END IF

  IF (nIsotopePrimary > 0) THEN
    UseAqueousMoleFraction = .FALSE.
  END IF
END BLOCK blk_reaction_initialize


!! For isotopes, calculate mole fractions based on aqueous geochemistry (for No Back Reaction case)

blk_isotope_mineral_fractions: BLOCK
  
  DO kIsotopologue = 1,nIsotopeMineral

  !! Points back to mineral number

    kMineralRare = kIsotopeRare(kIsotopologue)
    KMineralCommon = kIsotopeCommon(kIsotopologue)

  !!  Decay in a mineral, within a isotope system

  ! TODO_NUMERICAL: Review isotope decay fraction.
    IF (lambda(kIsotopologue) /= 0.0) THEN

  !! Should be in units of yr-1 to match the time step "delt" in years

      DecayTerm = volfx(kMineralRare,jx,jy,jz)*DEXP(-lambda(kIsotopologue)*delt)   !!! year^-1
      volfx(kMineralCommon,jx,jy,jz) = volfx(kMineralCommon,jx,jy,jz) + DecayTerm
      volfx(kMineralRare,jx,jy,jz)   = volfx(kMineralRare,jx,jy,jz)   - DecayTerm

    END IF

  !!  Check to make sure that both the rare and common minerals are associated with another mineral

    IF ( MineralAssociate(kMineralRare) .NEQV. MineralAssociate(kMineralCommon) ) THEN
      WRITE(*,*)
      WRITE(*,*) ' If Rare isotope mineral is associated with another phase, then so should the Common '
      WRITE(*,*)
      STOP
    END IF

    IF (MineralAssociate(kMineralRare)) THEN
      kMineralRarePoint = MineralID(kMineralRare)
    ELSE
      kMineralRarePoint = kMineralRare
    END IF
    IF (MineralAssociate(kMineralCommon)) THEN
      kMineralCommonPoint = MineralID(kMineralCommon)
    ELSE
      kMineralCommonPoint = kMineralCommon
    END IF

    IF (MineralAssociate(kMineralCommon)) THEN
      kIsotopologuePoint = kPointerIsotope( MineralID(kMineralCommon) )
    ELSE
      kIsotopologuePoint = kIsotopologue
    END IF

    isotopologue = PointerToPrimaryIsotope(kIsotopologue)
    iPrimaryCommon = isotopeCommon(Isotopologue)

    IF (IsotopeBackReactionOption(kIsotopologuePoint) == 'bulk' .OR. time < LagSurface/365.0) THEN

      denominator = volfx(kMineralRarePoint,jx,jy,jz) + volfx(kMineralCommonPoint,jx,jy,jz)


      IF (denominator == 0.0d0 .OR. time < LagSurface/365.0) THEN
        UseAqueousMoleFraction(kIsotopologue) = .TRUE.
      ELSE

  !!! Standard mole fraction gives activity of isotopologue in mineral

  !!!      Ion activity product = [Ca++] [CO3--]/activity_calcite
        MoleFractionMineralRare(kIsotopologue) = (volfx(kMineralRarePoint,jx,jy,jz)/denominator)
        MoleFractionMineralCommon(kIsotopologue) = (volfx(kMineralCommonPoint,jx,jy,jz)/denominator)

      END IF
    ELSE IF (IsotopeBackReactionOption(kIsotopologuePoint) == 'surface') THEN
      denominator = volsave(kMineralRarePoint,jx,jy,jz) + volsave(kMineralCommonPoint,jx,jy,jz)
      IF (denominator == 0.0d0 .OR. time<LagSurface/365.0) THEN
        UseAqueousMoleFraction(kIsotopologue) = .TRUE.
      ELSE
        MoleFractionMineralRare(kIsotopologue) = volsave(kMineralRarePoint,jx,jy,jz)/denominator
        MoleFractionMineralCommon(kIsotopologue) = volsave(kMineralCommonPoint,jx,jy,jz)/denominator
      END IF
    ELSE
      UseAqueousMoleFraction(kIsotopologue) = .TRUE.
    END IF

  END DO
END BLOCK blk_isotope_mineral_fractions

blk_isotope_aqueous_fractions: BLOCK
  
  DO Isotopologue = 1,nIsotopePrimary
    iPrimaryRare = isotopeRare(Isotopologue)
    iPrimaryCommon = isotopeCommon(Isotopologue)
    denominator = sp10(iPrimaryRare,jx,jy,jz) + sp10(iPrimaryCommon,jx,jy,jz)
    MoleFractionAqueousRare(Isotopologue) = (sp10(iPrimaryRare,jx,jy,jz)/denominator)
    MoleFractionAqueousCommon(Isotopologue) = (sp10(iPrimaryCommon,jx,jy,jz)/denominator)
  END DO
END BLOCK blk_isotope_aqueous_fractions

blk_rate_initialize: BLOCK
  decay_correct = 1.0D0
  snorm = 0.0d0
  ivolume = 0
  checkSaturation = .FALSE.
  UseDissolutionOnly = .FALSE.
END BLOCK blk_rate_initialize

! Primary log activities are shared by the mineral rate laws in this cell.
DO i = 1,ncomp
  ulabPrint = ulab(i)
  IF (ulabPrint == 'H2O' .OR. ulabPrint == 'HHO') THEN
    lnActivity(i) = lngamma(i,jx,jy,jz)
  ELSE
    lnActivity(i) = sp(i,jx,jy,jz) + lngamma(i,jx,jy,jz)
  END IF
END DO

DO k = 1,nkin

  blk_mineral_initialize: BLOCK
    checkSaturation = .FALSE.
    UseDissolutionOnly = .FALSE.

      IF (ContactPressureLogical) THEN
  !!!                                 MPa  *  MPa->Pa  * Vm (m^3/mol) /    (RT)
  !!!   LoadingPressureEffect = EXP( -200.0 * 1000000.0 * 0.00010645   / (8.314*Tk) )
  !!!               MPa * MPa -> Pa
  !!!    LoadingPressureEffect = EXP( -stress(jx,jy,jz) * 1000000.0 * 0.00010645   / (8.314*Tk) )
  !!!               MPa * MPa -> Pa
      StressPrint = stress(jx,jy,1)
      StressPrint = 0.d0
      LoadingPressureEffect = DEXP( -StressPrint * volmol(k) / (8.314D0*Tk) )
      !!! LogLoadingP = LOG(LoadingPressureEffect)
      LogLoadingP = 0.d0
      !!!write(*,*) k, LogLoadingP
      !!!write(*,*)
      !!!read(*,*)

    ELSE
      LogLoadingP = 0.0d0
    END IF

    dppt(k,jx,jy,jz) = 0.0D0
  END BLOCK blk_mineral_initialize

!!  **********  CrystalSizeDistribution  *********************************************
!!CSD  IF (CrystalSizeDistribution(k)) THEN
!!CSD    DO l = 1,nCSD
!!CSD      AdjustKeq = 2.0d0*sigma(k)*volmol(k)/(rgas*Tk)* (1.0d0/radius(l))
!!CSD      AdjustKeqLog(l,k) = DLOG(AdjustKeq)
!!CSD    END DO
!!CSD  END IF
!!  **********  End of CrystalSizeDistribution  **************************************

  DO np = 1,nreactmin(k)

    blk_temperature_dependence: BLOCK
      IF (t(jx,jy,jz) == 25.0D0) THEN
        actenergy(np,k) = 1.0D0
      ELSE
        actenergy(np,k) = DEXP( (ea(np,k)/rgasKCAL)*(reft-tkinv) )
        CheckRgas = rgasKCAL
      END IF
    END BLOCK blk_temperature_dependence

!!  Imintype = 1 --> TST
!!  Imintype = 2 --> Monod kinetics (NOTE: Should add the affinity term here)
!!  Imintype = 3 --> Irreversible kinetics
!!  Imintype = 4 --> Precipitation only, thermodynamic term
!!  Imintype = 5 --> Dissolution only, thermodynamic term
!!  Imintype = 6 --> Forward one-way, surface area = 1.0 while mineral is present
!!  Imintype = 7 --> Reverse one-way, surface area = 1.0 while mineral is present
!!  Imintype = 8 --> Microbially mediated monod with thermodynamic factor, and biomass
!!  Imintype = 9 --> biomass first order decay !!smr-2011-04-29
!!  Imintype = 10 -> Nucleation
!!  Imintype = 12 -> TST + inhibition
!!  Imintype = 13 -> TST + passivation

!!  Calculate thermodynamic term

    blk_thermodynamics: BLOCK
      IF (imintype(np,k) == 3 .OR. imintype(np,k) == 2) THEN  !! Simple Monod (Option 2 with no Ft) or Irreversible (Option 3)

        silog(np,k) = -500.0D0
        si(np,k) = 0.0D0

      ELSE   !!  Everything else but "simple Monod" (Option 2) and "Irreversible" (Option 3)

  !!    Cross-Affinity Case !! Case where an amorphous solid phase (e.g., borosilicate glass) is assigned solubility of another phase (Grambow)
        IF (kcrossaff(np,k) /= 0) THEN

          kk = kcrossaff(np,k)

          sumiap = 0.0D0
          DO i = 1,ncomp
            sumiap = sumiap + decay_correct(i,k)*mumin(np,k,i)*lnActivity(i)
          END DO

          silog(np,k) = (sumiap - keqmin(1,kk,jx,jy,jz))/clg
          siln(np,k) = clg*silog(np,k)

          si(np,k) = 10**(silog(np,k))

  !!  Biomass case
        ELSE IF (imintype(np,k) == 8) THEN             !! Microbially mediated, with thermodynamic factor Ft

          jj = p_cat_min(k)

          sumiap = 0.0D0
          DO i = 1,ncomp
            sumiap = sumiap + decay_correct(i,k)*mumin(np,k,i)*lnActivity(i)
          END DO

          silog(np,k) = (sumiap - keqminTMP(np,jj) - BQ_min(np,jj)/(rgas*Tk))/clg    !!  BQ in kJ/e-mole
          siln(np,k) = clg*silog(np,k)
          si(np,k) = 10**(silog(np,k))

  !!    Base Case
        ELSE

          sumiap = 0.0D0
          DO i = 1,ncomp
            sumiap = sumiap + decay_correct(i,k)*mumin(np,k,i)*lnActivity(i)
          END DO


  !!!     *******************************************************************
  !!      Start of isotope section

          IF (nIsotopeMineral > 0) THEN

  !!        Now modify the Ion Activity Product (Q) for the case of a solid solution (activity /= 1)

            IF (IsotopeMineralRare(k)) THEN

              kIsotopologue = kPointerIsotope(k)

              kMineralRare = kIsotopeRare(kIsotopologue)
              KMineralCommon = kIsotopeCommon(kIsotopologue)

              IF (MineralAssociate(kMineralRare)) THEN
                kMineralRarePoint = MineralID(kMineralRare)
              ELSE
                kMineralRarePoint = kMineralRare
              END IF
              IF (MineralAssociate(kMineralCommon)) THEN
                kMineralCommonPoint = MineralID(kMineralCommon)
              ELSE
                kMineralCommonPoint = kMineralCommon
              END IF

              isotopologue = PointerToPrimaryIsotope(kIsotopologue)
              iPrimaryCommon = isotopeCommon(Isotopologue)

  ! TODO_NUMERICAL: Review isotope index mapping.
              IF (isotopeBackReactionOption(kIsotopologue) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN
  !!!              MoleFractionMineral = MoleFractionAqueousRare(isotopologue)
                MoleFractionMineral = MoleFractionAqueousRare(Isotopologue)
              ELSE

                IF (MoleFractionMineralRare(kIsotopologue) == 0.0d0) THEN
                  MoleFractionMineral = 1.0d0
                ELSE
  !!!                MoleFractionMineral = MoleFractionMineralRare(isotopologue)
                  MoleFractionMineral = MoleFractionMineralRare(kIsotopologue)
                END IF
              END IF

              sumiap = sumiap - (mumin(1,kMineralCommon,iPrimaryCommon))*DLOG(MoleFractionMineral)

            ELSE IF (IsotopeMineralCommon(k)) THEN

              kIsotopologue = kPointerIsotope(k)

              kMineralRare = kIsotopeRare(kIsotopologue)
              KMineralCommon = kIsotopeCommon(kIsotopologue)
              isotopologue = PointerToPrimaryIsotope(kIsotopologue)
              iPrimaryCommon = isotopeCommon(Isotopologue)

              IF (isotopeBackReactionOption(kIsotopologue) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN

  !!!              MoleFractionMineral = MoleFractionAqueousCommon(isotopologue)
                MoleFractionMineral = MoleFractionAqueousCommon(Isotopologue)

              ELSE

                IF (MoleFractionMineralCommon(kIsotopologue) == 0.0d0) THEN
                  MoleFractionMineral = 1.0d0
                ELSE

   !!!               MoleFractionMineral = MoleFractionMineralCommon(isotopologue)
                  MoleFractionMineral = MoleFractionMineralCommon(kIsotopologue)

                END IF
              END IF

              sumiap = sumiap - (mumin(1,kMineralCommon,iPrimaryCommon))*DLOG(MoleFractionMineral)

            ELSE
              CONTINUE
            END IF

          END IF   !! Block where nIsotopeMineral > 0

  !!!     ******************* End of isotopes ***************************************************

  !!!     LogLoadingP is from the contact stress (read in from NMM, or set for the entire domain)

          CheckSilog = ( sumiap - keqmin(1,k,jx,jy,jz) )/clg
          !!!write(*,*) k, CheckSilog, LogLoadingP
          !!!write(*,*)
          !!!read(*,*)

          silog(np,k) = CheckSilog + LogLoadingP/clg

          silogGlobal(np,k,jx,jy,jz) = silog(np,k)
          siln(np,k)  = clg*silog(np,k)
          si(np,k)    = 10**(silog(np,k))

  !!CSD!!  **********  CrystalSizeDistribution  **********************************
  !!CSD        IF (CrystalSizeDistribution(k)) THEN
  !!CSD
  !!CSD!!        Cycle over crystal size distribution
  !!CSD
  !!CSD          DO l = 1,nCSD
  !!CSD            SizeDepKeq = keqmin(np,k,jx,jy,jz) + AdjustKeqLog(l,k)
  !!CSD            silogCrystalSize(l,np,k) =  (sumiap - SizeDepKeq)/clg
  !!CSD!!          Assumes half sphere--> 0.5 * 4*pi*r^2
  !!CSD            AreaCrystalSize(l,k) = NucleationScaleFactor*DFLOAT(nCrystal(l,k,jx,jy,jz)) * 2.0d0*pi*radius(l)*radius(l)
  !!CSD            siCrystalSize(l,np,k) = 10**(silogCrystalSize(l,np,k))
  !!CSD          END DO
  !!CSD
  !!CSD        END IF
  !!CSD!!  **********  CrystalSizeDistribution  *********************************************

  !!        IF (DABS(silog(np,k)) < 0.00001 .AND. checkSaturation) THEN
  !!          UseDissolutionOnly = .TRUE.
  !!        END IF

        END IF

      END IF
    END BLOCK blk_thermodynamics

!!!  *********************  End of thermodynamic calculation ********************************

!!!  *********************  Start of calculation of surface area  **************************

!!  Decide on the value of the reactive surface area depending on
!!  whether the mineral is under or super-saturated and whether
!!  it has a zero volume fraction.

!!  Reset the surface areas for minerals that are associated with other minerals
!!  "MineralID" is the pointer to the mineral number whose volume fraction is being tracked

    blk_surface_area: BLOCK
      INTEGER(I4B) :: local_area_mineral

      local_area_mineral = k
      IF (MineralAssociate(k)) THEN
        local_area_mineral = MineralID(k)
        IF (local_area_mineral >= k) THEN
          WRITE(*,*) ' Associated mineral should be earlier in mineral list'
          STOP
        END IF
        surf(np,k) = area(local_area_mineral,jx,jy,jz)   !!! points back to mineral earlier in list being tracked
 
      ELSE IF (iarea(k,jinit(jx,jy,jz)) == 0 .AND. volinByGrid(k,jx,jy,jz) == 0.0D0 .AND. &
               ANY(imintype(np,k) == [1,4,5,12,13])) THEN
        ! Use the input area when supersaturated or when mineral is present.
        IF (silog(np,k) > 0.0D0 .OR. volfx(k,jx,jy,jz) > 0.0D0) THEN
          surf(np,k) = areainByGrid(k,jx,jy,jz)
        ELSE
          surf(np,k) = 0.0D0
        END IF

      ELSE IF ( silog(np,k) >= 0.0D0 .AND. iarea(k,jinit(jx,jy,jz)) == 0       &
               .AND. volin(k,jinit(jx,jy,jz)) /= 0.0) THEN
        
        surf(np,k) = area(k,jx,jy,jz)
        
      ELSE IF (silog(np,k) >= 0.0D0 .AND. iarea(k,jinit(jx,jy,jz)) == 0 &
               .AND. volin(k,jinit(jx,jy,jz)) == 0.0D0) THEN
                 
        !!! surf(np,k) = area(k,jx,jy,jz)
        !!! IF (volfx(k,jx,jy,jz) <= 0.0D0) surf(np,k) = areainByGrid(k,jx,jy,jz)  
        surf(np,k) = areainByGrid(k,jx,jy,jz)
        
      ELSE
                 
        surf(np,k) = area(k,jx,jy,jz)
        IF (porfactor < 0.01d0) surf(np,k) = surf(np,k)*porfactor
        
      END IF

      ! Preserve the legacy rate-specific overrides.
      SELECT CASE (imintype(np,k))
      CASE (2,3)
        surf(np,k) = area(local_area_mineral,jx,jy,jz)
      CASE (6,7)
        surf(np,k) = area(k,jx,jy,jz)
      CASE (10)
        surf(np,k) = 1.0d0
      END SELECT
      
    END BLOCK blk_surface_area

!!!  *********************  End of calculation of surface area  **************************

    IF (ANY(imintype(np,k) == [2,8])) THEN
      DO kk = 1,nmonod(np,k)
        IF (imonod(kk,np,k) == 0 .AND. kmonod(kk,np,k) == 1) surf(np,k) = 1.0D0
      END DO
    END IF

    IF (surf(np,k) == 0.0D0) THEN

!!      rmin(np,k) = 0.0D0
!!      dppt(k,jx,jy,jz) = 0.0D0
      pre_rmin(np,k) = 1.0D0

    ELSE

      blk_kinetic_dependence: BLOCK
  !!    TST, irreversible, PrecipitationOnly, DissolutionOnly, TST-Inhibition
        SELECT CASE (imintype(np,k))
        CASE (1,3,4,5,10,12,13)

          term3 = 0.0D0
          DO kk = 1,ndepend(np,k)
            i = idepend(kk,np,k)

            IF (itot_min(kk,np,k) == 1) THEN
              term3 = term3 + depend(kk,np,k)*DLOG(s(i,jx,jy,jz))
            ELSE

              term3 = term3 + depend(kk,np,k)*(lngamma(i,jx,jy,jz)+sp(i,jx,jy,jz))

            END IF
          END DO

          DO kk = 1,ndependex(np,k)
            nex = ixdepend(kk,np,k)
            ixx = ixlink(nex)
            term3 = term3 + dependex(kk,np,k)*spex(nex+nexchange,jx,jy,jz)
          END DO
          DO kk = 1,ndependsurf(np,k)
            is = isdepend(kk,np,k)
            dependTMP = dependsurf(kk,np,k)
            IF (is <= nsurf) THEN
              term3 = term3 + dependsurf(kk,np,k)*spsurf(is,jx,jy,jz)
            ELSE
              term3 = term3 + dependTMP*DLOG(spsurf10(is,jx,jy,jz))
            END IF
          END DO

          IF (imintype(np,k) == 12) THEN           !!! Adding inhibition to TST

            DO kk = 1,ninhibit(np,k)
              i = inhibit(kk,np,k)
              IF (itot_inhibit(kk,np,k) == 1) THEN
                term3 = term3 + DLOG( rinhibit(kk,np,k)/(rinhibit(kk,np,k) + s(i,jx,jy,jz)) )
              ELSE
                term3 = term3 + DLOG(  rinhibit(kk,np,k)/(rinhibit(kk,np,k) + sp10(i,jx,jy,jz)) )
              END IF
            END DO

          END IF

          IF (imintype(np,k) == 13) THEN           !!! Adding passivation to TST

            DO kk = 1,npassivate(np,k)
              kPoint = passivate(kk,np,k)
              term3 = term3 + DLOG( rpassivate(kk,np,k)/(rpassivate(kk,np,k) + volfx(kPoint,jx,jy,jz)) )
            END DO

          END IF

          pre_rmin(np,k) = DEXP(term3)

  !!        ***** * Monod kinetics (without thermodynamic term)  **********

        CASE (2,8)
          IF (imintype(np,k) == 8) THEN
            jj = p_cat_min(k)

          END IF
          term2 = 1.0D0
          DO kk = 1,nmonod(np,k)
            IF (imonod(kk,np,k) == 0 .AND. kmonod(kk,np,k) == 1) THEN                !! Mineral Monod reaction depends on its own concentration
              surf(np,k) = 1.0d0                                                        !! Resets surface area to a constant 1
              MinConvert = volfx(k,jx,jy,jz)/(volmol(k)*por(jx,jy,jz)*ro(jx,jy,jz)*satliq(jx,jy,jz))  !! Converts mineral volume fraction to moles mineral per kg fluid (molality)
              checkmonod =  MinConvert/(MinConvert+halfsat(kk,np,k))
              term2 = term2 * checkmonod
            ELSE                                                                     !! Monod term depends on aqueous species
              i = imonod(kk,np,k)
              IF (itot_monod(kk,np,k) == 1) THEN
                checkmonod =  s(i,jx,jy,jz)/(s(i,jx,jy,jz)+halfsat(kk,np,k))
                term2 = term2 * checkmonod
              ELSE
                checkmonod =  sp10(i,jx,jy,jz)/(sp10(i,jx,jy,jz)+halfsat(kk,np,k))
                term2 = term2 * checkmonod
              END IF
            END IF
          END DO
          IF (imintype(np,k) == 2) THEN
            DO kk = 1,ninhibit(np,k)

              i = inhibit(kk,np,k)
              IF (itot_inhibit(kk,np,k) == 1) THEN
                term2 = term2 * rinhibit(kk,np,k)/(rinhibit(kk,np,k)+s(i,jx,jy,jz))
              ELSE
                term2 = term2 * rinhibit(kk,np,k)/(rinhibit(kk,np,k)+sp10(i,jx,jy,jz))
              END IF
            END DO
          END IF
          pre_rmin(np,k) = term2
        CASE (6,7)
          pre_rmin(np,k) = 1.0D0
        CASE (9)

          IF (east_river) then
            term2 = volfx(biomass_decay(np,k),jx,jy,jz)*(1/(1 + (bio_decay_KX/volfx(biomass_decay(np,k),jx,jy,jz))**10))
          ELSE
            term2 = volfx(biomass_decay(np,k),jx,jy,jz)
          ENDIF
  !!        term2 = term2/volmol(biomass_decay(np,k)) not applicable after volmol=1 for biomass
          pre_rmin(np,k) = term2

  !       note on units:
  !
  !       * concentration of biomass is in mol-biomass/m3
  !       * reaction rate constant is in 1/yr at this point
  !       * the bulk rate calculated below is in mol-reaction/m3-bulk/yr
  !       * this is a dissolution reaction where 1 mol-reaction = 1 mol-biomass

  ! sergi: first order biomass decay - may 2011


        CASE DEFAULT

          WRITE(*,*)
          WRITE(*,*) ' Rate formulation not recognized'
          WRITE(*,*) ' Imintype = ', imintype(np,k)
          WRITE(*,*) ' For mineral = ',umin(k)
          WRITE(*,*) ' Parallel rate law = ', np
          WRITE(*,*)
          READ(*,*)
          STOP

        END SELECT
      END BLOCK blk_kinetic_dependence

!***************** Dependence on mineral saturation state *************

      blk_affinity: BLOCK
        IF (si(np,k) > 1.0D0) THEN
          sign = 1.0D0
        ELSE
          sign = -1.0D0
        END IF

        IF (imintype(np,k) == 3 .OR. imintype(np,k) == 2) THEN     !!  Monod or irreversible

          snorm(np,k) = 0.0D0

  !!    biomass
        ELSE IF (imintype(np,k) == 8) THEN    !!  Monod, but with thermodynamic factor (Ft) a la Jin and Bethke

  !! added
          jj = p_cat_min(k)

  !!  Add in here the thermodynamic factor, F_T

  !!  Formulation assumes that Delta G is negative and that it goes forward, but we have written the ppt reaction with
  !!  the mineral on the left.  So invert the Q/Keq if supersaturated (sign will capture the direction)

          IF ( si(np,k) > 1.0d0) then

            if (direction_min(np,jj) == 1) THEN
              snorm(np,k) = (1.0d0/si(np,k))**(1.0d0/chi_min(np,jj))
            ELSE
              snorm(np,k) = 1.0d0
            END IF

          ELSE

            IF( direction_min(np,jj) == -1) THEN
              snorm(np,k) = si(np,k)**(1.0d0/chi_min(np,jj))
            ELSE
              snorm(np,k) = 1.0d0
            END IF

          END IF

          term1 = sign*DABS(snorm(np,k) - 1.0D0)

          IF (direction_min(np,jj) == 1) THEN               !! Precipitation only
            AffinityTerm = MAX(0.0d0,term1)
          ELSE                                         !! Dissolution only
            AffinityTerm = MIN(0.0d0,term1)
          ENDIF

  !!      end Monodbiomass

  ! sergi: first order biomass decay - may 2011

        ELSE IF (imintype(np,k) == 9) THEN

          term1 = -1.d0
          AffinityTerm = -1.0d0

  ! end sergi: first order biomass decay - may 2011

  !!!  ******** Nucleation option  *********************

        ELSE IF (imintype(np,k) == 10) THEN

          pre_rmin(np,k) = 0.0d0
          actenergy(np,k) = 0.0d0
          v_min = 4.6629E-29

  !!!        SigmaNucleation = 97.0
  !!!!        Bnucleation = 0.0009045710    !! 25C
  !!!        Bnucleation = 0.000480339      !! 95C
  !!!        Anucleation = 0.001

          IF (si(np,k) > 1.0) THEN

            checkNucleation = 16.0/3.0 * 3.1415 * v_min**2/(BoltzmannTerm**3 * Tk**3) *   &
              SigmaNucleation(np,k)**3 / siln(np,k)**2

            BtimesSigma = Bnucleation(np,k)*SigmaNucleation(np,k)*SigmaNucleation(np,k)*SigmaNucleation(np,k)
  !!!          NucleationTerm = BtimesSigma/( siln(np,k)*siln(np,k) )
  !!!          NucleationExponentialTerm = DEXP(-BtimesSigma/( siln(np,k)*siln(np,k) ) )
            NucleationTerm = checkNucleation
            NucleationExponentialTerm = DEXP(-checkNucleation)

            AffinityTerm = Azero25C(np,k)*NucleationExponentialTerm
            rate0(np,k) = 1.0d0
            actenergy(np,k) = 1.0d0
            pre_rmin(np,k) = 1.0d0

            IF (HomogeneousNucleation(np,k)) THEN
              surf(np,k) = 1.0d0

            ELSE
              IF (SumMineralSurfaceArea(np,k)) THEN
                surfTotal = 0.0d0
                do kk = 1,nrct
                  surfTotal = surfTotal + surf(np,kk)
                end do
                surf(np,k) = surfTotal
              ELSE
                kk = NucleationSurface(np,k)
                surf(np,k) = area(kk,jx,jy,jz)
              END IF
            END IF

          ELSE       !! Undersaturated case

            AffinityTerm = 0.0d0
            surf(np,k) = 0.0d0

          END IF

  !!!  ******** End of nucleation option  *********************

  !!!  ******** Ripening option  *********************

  !!!      ELSE IF (imintype(np,k) == 11) THEN    !! Ripening, assumed to be isochemical??

  !!!     Calcite1 --> Calcite2
  !!!     Hydromagnesite --> Magnesite

        ELSE

          IF (AffinityDepend2(np,k) == 1.0D0 .AND. AffinityDepend3(np,k) == 1.0d0) THEN
            snorm(np,k) = si(np,k)
          ELSE IF (AffinityDepend2(np,k) /= 1.0d0 .AND. AffinityDepend3(np,k) == 1.0d0) THEN
            snorm(np,k) = si(np,k)**AffinityDepend2(np,k)
          ELSE
            snorm(np,k) = DEXP(-AffinityDepend2(np,k)*(DABS(siln(np,k)))**AffinityDepend3(np,k) )
          END IF

        END IF    !! Sergi:  Need to move this down?

  ! Specialized affinity laws must not be overwritten.
        IF (imintype(np,k) /= 8 .AND. imintype(np,k) /= 9 .AND. imintype(np,k) /= 10) THEN
        IF (AffinityDepend1(np,k) == 1.0D0) THEN
          term1 = sign*DABS(snorm(np,k) - 1.0D0)
        ELSE
          term1 = sign*DABS(snorm(np,k) - 1.0D0)**(AffinityDepend1(np,k))
        END IF

        IF (imintype(np,k) == 5 .OR. UseDissolutionOnly) THEN                          !! Dissolution only
  !!        IF (UseDissolutionOnly) THEN
  !!          AffinityTerm = term1
  !!        ELSE
          AffinityTerm = MIN(0.0d0,term1)
  !!        END IF
        ELSE IF (imintype(np,k) == 4) THEN                               !! Precipitation only
          AffinityTerm = MAX(0.0d0,term1)
        ELSE IF (imintype(np,k) == 10) THEN
          CONTINUE
        ELSE

  !! General case, which uses (or not) the exponents in "snorm"
          AffinityTerm = term1

        END IF
        END IF
      END BLOCK blk_affinity

!************** End of dependence on mineral saturation state *************

! commented out        rmin(np,k) = surf(k)*rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)*AffinityTerm

!!    Biomass, with thermodynamic term, Ft
      blk_rate_assembly: BLOCK
        IF (imintype(np,k) == 8) THEN   !! MonodBiomass

  !       pointer to biomass for current reaction
          jj = p_cat_min(k)
  !       pointer to biomass for current reaction
          ib = ibiomass_min(jj)

          rmin(np,k) = surf(np,k)*rate0(np,k)*           &
            actenergy(np,k)*pre_rmin(np,k)*volfx(ib,jx,jy,jz)*AffinityTerm
  ! biomass end

        ELSE

          IF (nIsotopeMineral > 0) THEN

            IF (IsotopeMineralCommon(k)) THEN

              kIsotopologue = kPointerIsotope(k)
              kMineralRare = kIsotopeRare(kIsotopologue)
              KMineralCommon = kIsotopeCommon(kIsotopologue)
              isotopologue = PointerToPrimaryIsotope(kIsotopologue)
              iPrimaryCommon = isotopeCommon(Isotopologue)

              IF (isotopeBackReactionOption(kIsotopologue) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN
                isotopologue = PointerToPrimaryIsotope(kIsotopologue)
                MoleFractionMineral = MoleFractionAqueousCommon(isotopologue)
              ELSE
                MoleFractionMineral = MoleFractionMineralCommon(kPointerIsotope(k))
              END IF

            ELSE IF (IsotopeMineralRare(k)) THEN

              kIsotopologue = kPointerIsotope(k)
              kMineralRare = kIsotopeRare(kIsotopologue)
              KMineralCommon = kIsotopeCommon(kIsotopologue)
              isotopologue = PointerToPrimaryIsotope(kIsotopologue)
              iPrimaryCommon = isotopeCommon(Isotopologue)

              IF (isotopeBackReactionOption(kIsotopologue) == 'none' .OR. UseAqueousMoleFraction(kIsotopologue)) THEN
                isotopologue = PointerToPrimaryIsotope(kIsotopologue)
                MoleFractionMineral = MoleFractionAqueousRare(isotopologue)

  !!            Use the bulk surface area (common)
                surf(np,k) = surf(np,kIsotopeCommon(kIsotopologue))
              ELSE
                MoleFractionMineral = MoleFractionMineralRare(kPointerIsotope(k))
  !!            Use the bulk surface area (common)
                surf(np,k) = surf(np,kIsotopeCommon(kIsotopologue))
              END IF

            ELSE
              MoleFractionMineral = 1.0d0
            END IF

          ELSE
            MoleFractionMineral = 1.0d0
          END IF

          IF (Qingyun) THEN

            PorosityFromSum = 1.0d0 - MineralVolumeSum
            PoreFillFactor = (PorosityFromSum/PoreThreshold)**PoreFill
            IF (PoreFillFactor > 1.0d0) THEN
              PoreFillFactor = 1.0d0
            END IF
            IF (si(np,k) > 1.0d0) THEN   !!  This is the supersaturation, with SI > 1 supersaturated, SI < 1 undersaturated (Q/Keq)
              surf(np,k) = surf(np,k)*PoreFillFactor
            ELSE
              CONTINUE
            END IF

          END IF

          IF (nIsotopeMineral > 0) THEN

            IF (IsotopeMineralCommon(k) .or. IsotopeMineralRare(k)) THEN

              kIsotopologue = kPointerIsotope(k)
              KMineralCommon = kIsotopeCommon(kIsotopologue)

              IF (NoFractionationDissolution .and. IsotopeMineralRare(k) .and. si(np,k) < 1.0d0) THEN
                rmin(np,k) = MoleFractionMineral*surf(np,k)*rate0(np,kMineralCommon)*actenergy(np,k)*pre_rmin(np,k)*AffinityTerm
              ELSE
                rmin(np,k) = MoleFractionMineral*surf(np,k)*rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)*AffinityTerm
              END IF

            ELSE
              rmin(np,k) =   MoleFractionMineral*surf(np,k)*rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)*AffinityTerm

            END IF


          ELSE

            blk_diffusion_rate: BLOCK
              IF (UseBidirectionalDiffusionLimit .AND. &
                  ANY(imintype(np,k) == [1, 4, 5, 12, 13])) THEN

                nu = mumin(np,k,1:ncomp)
                ks = rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)
                rsurf = ks*AffinityTerm
                CALL LegacyBidirectionalSupply(ncomp,total,nu,limit_component,supply_coefficient,rsurf, &
                  rmixed,supply_draw,supply_dtotal,ilim)
                rmin(np,k) = MoleFractionMineral*surf(np,k)*rmixed

              ELSE IF (UseDiffusionLimit .AND. .NOT. UseBidirectionalDiffusionLimit .AND. &
                  silog(np,k) > 0.0D0 .AND. ANY(imintype(np,k) == [1, 4, 12, 13])) THEN

                DO i = 1,ncomp
                  nu(i) = mumin(np,k,i)
                  total(i) = sn(i,jx,jy,jz)
                END DO
                CALL DiffusionRateMax(ncomp,total,nu,diff,blength, &
                  limit_component,rdiffmax,ilim)
                IF (cache_nrate > 0) THEN
                  cache_rdiffmax(np,k) = rdiffmax
                  cache_ilim(np,k) = ilim
                END IF

                ks = rate0(np,k)*actenergy(np,k)*pre_rmin(np,k)
                rsurf = ks*AffinityTerm
                rmixed = rsurf

                IF (rsurf > 0.0D0 .AND. ilim /= 0) THEN
                  IF (rdiffmax <= 0.0D0) THEN
                    rmixed = 0.0D0
                  ELSE IF (rsurf <= rdiffmax) THEN
                    rmixed = rsurf/(1.0D0 + rsurf/rdiffmax)
                  ELSE
                    rmixed = rdiffmax/(1.0D0 + rdiffmax/rsurf)
                  END IF
                END IF

                rmin(np,k) = MoleFractionMineral*surf(np,k)*rmixed
              ELSE
                rmin(np,k) = MoleFractionMineral * surf(np,k) * &
                  rate0(np,k) * actenergy(np,k) * &
                  pre_rmin(np,k) * AffinityTerm
              END IF
            END BLOCK blk_diffusion_rate

          END IF      ! nIsotopeMineral > 0

        END IF        ! imintype(np,k) == 8 (MonodBiomass)
      END BLOCK blk_rate_assembly

    END IF          ! surf(np,k) == 0.0D0

    dppt(k,jx,jy,jz) = dppt(k,jx,jy,jz) + rmin(np,k)

  END DO            ! End of npth parallel reaction
  
  !--------------------------------------------------
  ! Temporary diagnostic for associated minerals
  !--------------------------------------------------
  blk_debug_association: BLOCK
    
    

  END BLOCK blk_debug_association

  blk_mineral_depletion: BLOCK
    !Check if volume fraction goes below zero:

    IF (umin(k)=='Biomass(s)_decay') THEN

    ELSE

      kPoint = k
      IF (MineralAssociate(k)) kPoint = MineralID(k)
      vcheck = volfx(kPoint,jx,jy,jz) + dppt(k,jx,jy,jz)*volmol(kPoint)*delt
      IF (vcheck < 0.0) THEN
        dppt(k,jx,jy,jz) = -volfx(kPoint,jx,jy,jz)/(volmol(kPoint)*delt)
        rmin(1,k) = dppt(k,jx,jy,jz)
        IF (nreactmin(k) > 1) THEN
          DO np = 2,nreactmin(k)
            rmin(np,k) = 0.0
          END DO
        END IF
        ivolume(k) = 1
      END IF

    ENDIF
  END BLOCK blk_mineral_depletion

END DO     !  End of kth mineral

blk_reaction_timing: BLOCK
  CALL SYSTEM_CLOCK(COUNT=count_end)

  elapsed_time = REAL(count_end-count_start, DP) / &
    REAL(count_rate, DP)

  reaction_wall_total = reaction_wall_total + elapsed_time
END BLOCK blk_reaction_timing

RETURN
END SUBROUTINE reaction_with_diffusion_cache
