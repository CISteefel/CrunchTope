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

    
MODULE runtime
  
  USE crunchtype
  USE params
  !!!USE concentration, ONLY: jinit
  USE concentration
  
  INTEGER(I4B)                                                :: iterat
  LOGICAL(LGT)                                                :: UseDissolutionOnly
  LOGICAL(LGT)                                                :: checkSaturation

  LOGICAL(LGT)                                                :: gimrt
  LOGICAL(LGT)                                                :: os3d
  LOGICAL(LGT)                                                :: petscon
  LOGICAL(LGT)                                                :: RunToSteady
  LOGICAL(LGT)                                                :: giambalvo
  LOGICAL(LGT)                                                :: KateMaher
  LOGICAL(LGT)                                                :: Inagaki
  LOGICAL(LGT)                                                :: Inagaki2
  LOGICAL(LGT)                                                :: HellmannRateLaw
  LOGICAL(LGT)                                                :: SilicaRateLaw
  LOGICAL(LGT)                                                :: BurchRateLaw
  LOGICAL(LGT)                                                :: OelkersRateLaw
  LOGICAL(LGT)                                                :: ReadMineralFile
  LOGICAL(LGT)                                                :: xtool
  LOGICAL(LGT)                                                :: tecplot
  LOGICAL(LGT)                                                :: visit
  LOGICAL(LGT)                                                :: originlab
  LOGICAL(LGT)                                                :: xmgr
  LOGICAL(LGT)                                                :: kaleidagraph
  LOGICAL(LGT)                                                :: nview
  LOGICAL(LGT)                                                :: AppendRestart
  LOGICAL(LGT)                                                :: Cylindrical
  LOGICAL(LGT)                                                :: Rectangular
  LOGICAL(LGT)                                                :: Spherical
  LOGICAL(LGT)                                                :: modflow
  LOGICAL(LGT)                                                :: os3dpetsc 
  LOGICAL(LGT)                                                :: RunningPest
  LOGICAL(LGT)                                                :: CreatePestInstructionFile
  LOGICAL(LGT)                                                :: MakeMovie
  LOGICAL(LGT)                                                :: HanfordStrontium
  LOGICAL(LGT)                                                :: H2Opresent
  LOGICAL(LGT)                                                :: JennyDruhan
  LOGICAL(LGT)                                                :: JennyFirstOrder
  LOGICAL(LGT)                                                :: Duan
  LOGICAL(LGT)                                                :: Duan2006
  LOGICAL(LGT)                                                :: UseBulkMineral
  LOGICAL(LGT)                                                :: Maggi
  LOGICAL(LGT)                                                :: DePaolo
  LOGICAL(LGT)                                                :: SetSurfaceAreaConstant
!!  LOGICAL(LGT)                                                :: UseAqueousMoleFraction
  LOGICAL(LGT)                                                :: ReadGeochemicalConditions
  LOGICAL(LGT)                                                :: ReadGautier
  LOGICAL(LGT)                                                :: Qingyun
  LOGICAL(LGT)                                                :: ForsteriteCapillary
  LOGICAL(LGT)                                                :: CylindricalDivideVolume
  LOGICAL(LGT)                                                :: Benchmark
  LOGICAL(LGT)                                                :: DampRateInLowPorosity
  LOGICAL(LGT)                                                :: FractureNetwork
  LOGICAL(LGT)                                                :: CubicLaw
  LOGICAL(LGT)                                                :: MontTerri
 
  LOGICAL(LGT)                                                :: Switcheroo
  LOGICAL(LGT)                                                :: ReadGridVolumes
  
  LOGICAL(LGT)                                                :: UseDiffusionLimit

  ! Source-level opt-in until these controls are exposed to the input reader.
  ! FALSE preserves the original precipitation-only, lagged UseDiffusionLimit.
  LOGICAL(LGT) :: UseBidirectionalDiffusionLimit = .FALSE.
  REAL(DP) :: BidirectionalSupplyDiffusivity = 1.0E-10_DP  ! m^2/s; independent of transport
  REAL(DP) :: BidirectionalSupplyLength = 1.0E-5_DP       ! m
  
  REAL(DP)                                                    :: PorosityDamp
  REAL(DP)                                                    :: OutputTimeScale
  REAL(DP)                                                    :: OutputDistanceScale
  REAL(DP)                                                    :: steadytol
  REAL(DP), DIMENSION(:), ALLOCATABLE                         :: prtint
  REAL(DP), DIMENSION(:), ALLOCATABLE                         :: OutputTime
  REAL(DP)                                                    :: voltol
  REAL(DP)                                                    :: LagSurface
  REAL(DP)                                                    :: ResidualTolerance


  REAL(DP)                                                    :: courfactor

  INTEGER(I4B)                                                :: irestart
  INTEGER(I4B)                                                :: ihindmarsh
  INTEGER(I4B)                                                :: nchem
  INTEGER(I4B)                                                :: irecharge
  INTEGER(I4B)                                                :: ScreenInterval
  INTEGER(I4B)                                                :: NumOutputTimes
  INTEGER(I4B)                                                :: OutputTimeCounter
  INTEGER(I4B)                                                :: ikTracer
  INTEGER(I4B)                                                :: ncounter

  CHARACTER (LEN=mls)                                         :: restartfile

  CHARACTER (LEN=mls)                                         :: SaveInputFileName
  CHARACTER (LEN=mls)                                         :: master
  CHARACTER (LEN=mls)                                         :: OutputTimeUnits
  CHARACTER (LEN=mls)                                         :: MODFLOWfile
  CHARACTER (LEN=mls)                                         :: DensityModule
  CHARACTER (LEN=mls)                                         :: RestartOutputFile
  CHARACTER (LEN=mls)                                         :: PestExchangeOutputFile
  CHARACTER (LEN=mls)                                         :: PestSurfaceOutputFile

  CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: InputFile
  CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: TimeSeriesFile
  CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: TimeSeriesUnits
  CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: TimeSeriesSpecies
  
  CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE              :: TimeSeriesMineralFile

  INTEGER(I4B), DIMENSION(:,:,:), ALLOCATABLE                   :: IntegerArray
  REAL(DP), DIMENSION(:,:,:), ALLOCATABLE                       :: RealArray
  REAL(DP), DIMENSION(:), ALLOCATABLE                           :: FlexibleArray 

  LOGICAL(LGT), DIMENSION(:), ALLOCATABLE                       :: SkipAdjust

  INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jxxBC_lo
  INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jyyBC_lo
  INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jzzBC_lo
  INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jxxBC_hi
  INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jyyBC_hi
  INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jzzBC_hi

  CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: BoundaryConditionName

  !! Addition of a walltime (Stolze Lucien June 2023)
  LOGICAL(LGT)                                                :: walltime
  REAL(DP)                                                    :: wall_t
  !! Disable mineralupdate during model spinup
  LOGICAL(LGT)                                   :: spinup ! Lucien Stolze 20220731
  LOGICAL(LGT)                                   :: biomassfixed ! Lucien Stolze 20220731
  LOGICAL(LGT)                                   :: TS_1year !Cyclic repetition of 1 year time series
  LOGICAL(LGT)                                   :: generate_velocity_vector !Generate velocity vector individually in output file for velocity read

CONTAINS

  PURE REAL(DP) FUNCTION LegacyBidirectionalSupplyCoefficient(diffusivity,length) RESULT(coefficient)
    ! Input D is in m^2/s; read98 converts intrinsic mineral rates to mol/m^2/yr.
    ! Convert both the time units and mol/kg-water ~= mol/L to mol/m^3.
    REAL(DP), INTENT(IN) :: diffusivity,length
    coefficient = (1000.0_DP*secyr)*diffusivity/length
  END FUNCTION LegacyBidirectionalSupplyCoefficient

  PURE LOGICAL FUNCTION ValidLegacyBidirectionalSupply(diffusivity,length)
    USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
    REAL(DP), INTENT(IN) :: diffusivity,length
    ValidLegacyBidirectionalSupply = .FALSE.
    IF (.NOT. ALL(IEEE_IS_FINITE([diffusivity,length]))) RETURN
    IF (diffusivity < 0.0_DP .OR. length <= 0.0_DP) RETURN
    IF (diffusivity > HUGE(1.0_DP)/(1000.0_DP*secyr)) RETURN
    IF (length < 1.0_DP) THEN
      IF ((1000.0_DP*secyr)*diffusivity > HUGE(1.0_DP)*length) RETURN
    END IF
    ValidLegacyBidirectionalSupply = .TRUE.
  END FUNCTION ValidLegacyBidirectionalSupply

  PURE SUBROUTINE LegacyBidirectionalSupply(nc,totals,stoich,mask,coefficient, &
                                           raw,mixed,dRaw,dTotal,ilim)
    ! Mineral stoichiometry is written in the dissolution direction.
    ! Positive raw rate = precipitation; negative raw rate = dissolution.
    ! coefficient = 1000*secyr*D/L for D in m^2/s; rates are per year.
    ! dTotal is d(mixed surface rate)/d(total of selected component).
    ! Choose the first minimum at ties and the inactive derivative at C <= 0.
    ! This kernel is shared by reaction and jacmin, including active-set selection.
    INTEGER(I4B), INTENT(IN) :: nc
    REAL(DP), INTENT(IN) :: totals(nc),stoich(nc),coefficient,raw
    LOGICAL, INTENT(IN) :: mask(nc)
    REAL(DP), INTENT(OUT) :: mixed,dRaw,dTotal
    INTEGER(I4B), INTENT(OUT) :: ilim
    INTEGER(I4B) :: j
    REAL(DP) :: direction,demand,cap,candidate,mag,ratio,dCap,product,logRate

    mixed = raw
    dRaw = 1.0_DP
    dTotal = 0.0_DP
    ilim = 0
    ! Retain the original TST derivative at exact equilibrium.
    IF (raw == 0.0_DP) RETURN
    direction = SIGN(1.0_DP,raw)
    cap = HUGE(1.0_DP)
    DO j = 1,nc
      demand = direction*stoich(j)
      IF (.NOT. mask(j) .OR. demand <= 0.0_DP) CYCLE
      IF (coefficient == 0.0_DP .OR. totals(j) <= 0.0_DP) THEN
        candidate = 0.0_DP
      ELSE
        ! Normal arithmetic, with a log-domain fallback only for extreme products.
        IF (totals(j) > 1.0_DP) THEN
          IF (coefficient > HUGE(1.0_DP)/totals(j)) THEN
            logRate = LOG(coefficient) + LOG(totals(j)) - LOG(demand)
            IF (logRate >= LOG(HUGE(1.0_DP))) CYCLE
            candidate = EXP(logRate)
          ELSE
            product = coefficient*totals(j)
            IF (demand < 1.0_DP) THEN
              IF (product > HUGE(1.0_DP)*demand) CYCLE
            END IF
            candidate = product/demand
          END IF
        ELSE
          product = coefficient*totals(j)
          IF (demand < 1.0_DP) THEN
            IF (product > HUGE(1.0_DP)*demand) CYCLE
          END IF
          candidate = product/demand
        END IF
      END IF
      IF (candidate < cap) THEN
        cap = candidate
        ilim = j
      END IF
    END DO
    ! No eligible aqueous reactant: the intrinsic rate is unchanged.
    IF (ilim == 0) RETURN

    mag = ABS(raw)
    IF (cap == 0.0_DP) THEN
      mixed = 0.0_DP
      dRaw = 0.0_DP
      dCap = 1.0_DP
    ELSE IF (mag <= cap) THEN
      ratio = mag/cap
      mixed = direction*mag/(1.0_DP + ratio)
      dRaw = 1.0_DP/(1.0_DP + ratio)**2
      dCap = (ratio/(1.0_DP + ratio))**2
    ELSE
      ratio = cap/mag
      mixed = direction*cap/(1.0_DP + ratio)
      dRaw = (ratio/(1.0_DP + ratio))**2
      dCap = 1.0_DP/(1.0_DP + ratio)**2
    END IF
    ! Chain rule through the current aqueous total (signed for dissolution).
    IF (totals(ilim) > 0.0_DP) THEN
      dTotal = direction*dCap*(coefficient/ABS(stoich(ilim)))
    END IF
  END SUBROUTINE LegacyBidirectionalSupply

  PURE SUBROUTINE LegacySupplyTotals(nc,ns,jx,jy,jz,assembled,totals)
    ! AssembleGlobal has already updated s and fjac. Standalone calls to
    ! reaction (including the final rate refresh and a rejected-step retry)
    ! may see an older s. In that case use the current sp10, in totconc order.
    INTEGER(I4B), INTENT(IN) :: nc,ns,jx,jy,jz
    LOGICAL, INTENT(IN) :: assembled
    REAL(DP), INTENT(OUT) :: totals(nc)
    INTEGER(I4B) :: ksp
    IF (assembled) THEN
      totals = s(1:nc,jx,jy,jz)
    ELSE
      totals = 0.0_DP
      DO ksp = 1,ns
        totals = totals + muaq(ksp,1:nc)*sp10(ksp+nc,jx,jy,jz)
      END DO
      totals = totals + sp10(1:nc,jx,jy,jz)
    END IF
  END SUBROUTINE LegacySupplyTotals

END MODULE runtime
