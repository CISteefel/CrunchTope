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

MODULE MultiphaseState

  ! First development version for the multiphase-thermal branch.
  ! Preserve existing CrunchFlow storage and use descriptive local names.
  ! An ONLY-list rename associates the new name with the original variable;
  ! it does not allocate another array or copy any data.
  !
  ! New global primary variables: liquid pressure and gas saturation.
  ! The aqueous chemical primary variables remain ln(C_i) in sp.
  ! Water activity and ionic strength retain their existing chemical closures.
  ! Temperature is prescribed initially and may become an unknown later.
  !
  ! Initial scope: one aqueous phase (always present) and at most one
  ! non-aqueous mobile phase with arbitrary molecular composition.
  ! This module does not implement phase equilibrium, an EOS, or a solver.

  USE crunchtype, ONLY: DP, I4B

  ! ---- Existing CrunchFlow storage (same arrays, clearer names) ----
  USE flow, ONLY: LiquidPressurePa => pres

  USE medium, ONLY: Porosity => por, PorosityOld => porOld

  USE temperature, ONLY: TemperatureC => t, TemperatureOldC => told, &
                         LiquidDensity => ro, LiquidDensityOld => roOld

  USE concentration, ONLY: LnAqueousSpecies => sp, &
                           LnAqueousSpeciesOld => spold, &
                           AqueousSpecies => sp10, &
                           AqueousComponentTotal => s, &
                           LegacyAqueousComponentTotalOld => sn, &
                           WaterMassFactor => xgram, &
                           WaterMassFactorOld => xgramOld, &
                           IonicStrength => sion, &
                           WaterActivity => gammawater, &
                           LnWaterActivity => lngammawater, &
                           GasStoichiometry => mugas, &
                           GasSpeciesName => namg

  ! Retain gas-related legacy arrays in concentration.F90. Do not treat
  ! GasPressureTotal as the new mechanical gas pressure (it is used by
  ! the legacy Duan calculations). Confirm the conventions of spgas,
  ! spgas10, sgas and the gas equilibrium constants in gases/totgas/jacgas
  ! before using them at the new thermodynamic interface.

  IMPLICIT NONE
  PRIVATE

  ! Public aliases for use in new routines. Prefer USE ..., ONLY: ...
  ! to avoid conflicts with legacy declarations or local variables.
  PUBLIC :: LiquidPressurePa, Porosity, PorosityOld
  PUBLIC :: TemperatureC, TemperatureOldC, LiquidDensity, LiquidDensityOld
  PUBLIC :: LnAqueousSpecies, LnAqueousSpeciesOld, AqueousSpecies
  PUBLIC :: AqueousComponentTotal, LegacyAqueousComponentTotalOld
  PUBLIC :: WaterMassFactor, WaterMassFactorOld, IonicStrength
  PUBLIC :: WaterActivity, LnWaterActivity, GasStoichiometry, GasSpeciesName

  ! ---- Unit and phase conventions ----
  ! Legacy pres is in the pressure scale used by Darcy flow (Pa).
  ! It may be gauge pressure or an otherwise referenced pressure:
  ! StartTope initializes pres to zero. Do not assume it is absolute.
  ! The caller must explicitly specify the pressure datum when allocating
  ! the multiphase state: 0 Pa if pres is already absolute, otherwise the
  ! appropriate absolute reference pressure. Verify the actual input
  ! conventions for each initialization/BC pathway before coupling.
  REAL(DP), PUBLIC, PROTECTED :: LiquidPressureReferencePa = 0.0_DP

  REAL(DP), PARAMETER, PUBLIC :: KelvinOffset = 273.15_DP

  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseUnset       = -1
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseLiquidOnly  =  0
  INTEGER(I4B), PARAMETER, PUBLIC :: PhaseLiquidGas   =  1

  ! PhaseUnset marks states not yet evaluated by PhaseEquilibrium.
  ! PhaseLiquidOnly also covers an incipient gas phase at the bubble
  ! point with S_g = 0; no gas mass is present in that case.
  LOGICAL, PUBLIC, PROTECTED :: MultiphaseStateAllocated = .FALSE.

  ! ---- New primary variable and accepted previous time level ----
  ! GasSaturation is the authoritative S_g for the new solver. Preserve
  ! very small S_g directly, rather than recovering it by subtracting
  ! nearly equal numbers. S_w = 1 - S_g is derived.
  !
  ! The legacy satliq/satliqOld remain available to existing chemistry
  ! and Richards routines. A later adapter must synchronize those arrays
  ! from the multiphase state before legacy evaluations. Do not allow
  ! the Richards solver to advance saturations independently in this mode.
  ! Verify the declaring module, bounds and initialization of satliq first.
  REAL(DP), ALLOCATABLE, PUBLIC :: GasSaturation(:,:,:)             ! dimensionless
  REAL(DP), ALLOCATABLE, PUBLIC :: GasSaturationOld(:,:,:)          ! accepted S_g
  REAL(DP), ALLOCATABLE, PUBLIC :: LiquidPressureOldPa(:,:,:)       ! same datum as pres

  ! ---- Derived constitutive state ----
  ! GasPressureAbsPa = LiquidPressurePa + LiquidPressureReferencePa
  !                    + CapillaryPressurePa.
  ! In a gas-free cell this is a trial/virtual pressure for the phase
  ! constraint, not the pressure of an existing gas inventory.
  REAL(DP), ALLOCATABLE, PUBLIC :: CapillaryPressurePa(:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: GasPressureAbsPa(:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: LiquidRelativePermeability(:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: GasRelativePermeability(:,:,:)
  INTEGER(I4B), ALLOCATABLE, PUBLIC :: GasPhaseStatus(:,:,:)

  REAL(DP), ALLOCATABLE, PUBLIC :: LiquidViscosity(:,:,:)           ! Pa s
  REAL(DP), ALLOCATABLE, PUBLIC :: GasViscosity(:,:,:)              ! Pa s
  REAL(DP), ALLOCATABLE, PUBLIC :: GasMassDensity(:,:,:)            ! kg/m^3 gas
  REAL(DP), ALLOCATABLE, PUBLIC :: GasMolarDensity(:,:,:)           ! mol/m^3 gas

  ! Gas molecular species index j follows namg, not the component index.
  ! At S_g=0, the mole fractions describe a hypothetical incipient gas;
  ! they must never be counted as an actual inventory or advective flux.
  REAL(DP), ALLOCATABLE, PUBLIC :: GasMoleFraction(:,:,:,:)         ! dimensionless
  REAL(DP), ALLOCATABLE, PUBLIC :: EquilibriumGasFugacityPa(:,:,:,:) ! aqueous-derived f_j

  ! ---- Conservative component inventories ----
  ! s and sn are legacy aqueous total CHEMICAL COMPONENT concentrations,
  ! not elemental concentrations. Their native concentration convention
  ! is preserved; sp and sp10 also include secondary species.
  !
  ! The existing aqueous residual in FxTopeGlobal uses products involving
  ! xgram, ro, satliq, por and s, with a special H2O treatment. The
  ! new unit-conversion routines must audit this before interpreting s
  ! as a phase-volume concentration. Do not equate molality and mol/m^3.
  !
  ! GasComponentTotal is a NEW SI quantity per m^3 of gas, calculated
  ! by mapping gas molecular concentrations to the existing component
  ! basis. It is distinct from the legacy sgas; no automatic conversion
  ! or assignment from sgas is made here.
  REAL(DP), ALLOCATABLE, PUBLIC :: GasComponentTotalMolM3(:,:,:,:)

  ! Bulk mobile component inventory at the current trial state and
  ! previous ACCEPTED timestep (mol/m^3 bulk porous medium).
  ! M_i = phi * ((1-S_g)*T_i^w + S_g*T_i^g)
  ! T_i^w and T_i^g must each be mol/m^3 of their own phase.
  ! Work in the existing chemical basis, not an elemental basis.
  ! Excludes solid/sorbed/exchanged inventories; these are accounted for
  ! separately and consistently in the conservation equations.
  ! Store the accepted inventory directly: sn may be modified by split
  ! transport operations and is not a complete coupled-state snapshot.
  REAL(DP), ALLOCATABLE, PUBLIC :: MobileComponentInventory(:,:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: MobileComponentInventoryOld(:,:,:,:)

  ! ---- Public procedures ----
  PUBLIC :: AllocateMultiphaseState, DeallocateMultiphaseState
  PUBLIC :: AbsoluteLiquidPressurePa, LiquidSaturation, TemperatureK
  PUBLIC :: BulkMobileComponent

  ! These are deliberately restricted to storage and algebraic helpers.
  ! The future nonlinear solver owns initialization, accepted timesteps,
  ! rollback of chemistry/porosity/phase state and synchronization of
  ! derived legacy variables. No solver state is advanced in this module.

CONTAINS

  SUBROUTINE AllocateMultiphaseState(nx,ny,nz,ncomp,ngas,ReferencePa,ierr)

    ! Allocate only new multiphase arrays. Legacy arrays must be allocated
    ! by the existing initialization path (not by this routine).
    ! Initial proposal: cell-centered new arrays have one ghost layer on
    ! all axes, with component/species index first as in concentration.F90.
    ! Review the existing per-array ghost bounds before binding to a
    ! legacy stencil or copying whole arrays. Interior indices are 1:N.
    !
    ! ierr = 0 on success, -1 on invalid sizes/reference, -2 when already
    ! allocated, otherwise the nonzero ALLOCATE status.

    INTEGER(I4B), INTENT(IN)  :: nx,ny,nz,ncomp,ngas
    REAL(DP),     INTENT(IN)  :: ReferencePa
    INTEGER(I4B), INTENT(OUT) :: ierr

    ierr = 0

    IF (MultiphaseStateAllocated) THEN
      ierr = -2
      RETURN
    END IF

    IF (MIN(nx,ny,nz,ncomp,ngas) < 1 .OR. ReferencePa < 0.0_DP) THEN
      ierr = -1
      RETURN
    END IF

    ALLOCATE(GasSaturation(0:nx+1,0:ny+1,0:nz+1), &
             GasSaturationOld(0:nx+1,0:ny+1,0:nz+1), &
             LiquidPressureOldPa(0:nx+1,0:ny+1,0:nz+1), &
             CapillaryPressurePa(0:nx+1,0:ny+1,0:nz+1), &
             GasPressureAbsPa(0:nx+1,0:ny+1,0:nz+1), &
             LiquidRelativePermeability(0:nx+1,0:ny+1,0:nz+1), &
             GasRelativePermeability(0:nx+1,0:ny+1,0:nz+1), &
             GasPhaseStatus(0:nx+1,0:ny+1,0:nz+1), &
             LiquidViscosity(0:nx+1,0:ny+1,0:nz+1), &
             GasViscosity(0:nx+1,0:ny+1,0:nz+1), &
             GasMassDensity(0:nx+1,0:ny+1,0:nz+1), &
             GasMolarDensity(0:nx+1,0:ny+1,0:nz+1), &
             GasMoleFraction(ngas,0:nx+1,0:ny+1,0:nz+1), &
             EquilibriumGasFugacityPa(ngas,0:nx+1,0:ny+1,0:nz+1), &
             GasComponentTotalMolM3(ncomp,0:nx+1,0:ny+1,0:nz+1), &
             MobileComponentInventory(ncomp,0:nx+1,0:ny+1,0:nz+1), &
             MobileComponentInventoryOld(ncomp,0:nx+1,0:ny+1,0:nz+1), &
             STAT=ierr)

    IF (ierr /= 0) THEN
      CALL DeallocateMultiphaseState()
      RETURN
    END IF

    ! These assignments initialize storage, NOT a physical initial state.
    ! A negative saturation and PhaseUnset intentionally indicate that
    ! the caller has not yet initialized/evaluated these cells.
    GasSaturation                 = -1.0_DP
    GasSaturationOld              = -1.0_DP
    GasPhaseStatus                = PhaseUnset
    LiquidPressureOldPa           = 0.0_DP
    CapillaryPressurePa           = 0.0_DP
    GasPressureAbsPa              = 0.0_DP
    LiquidRelativePermeability    = 0.0_DP
    GasRelativePermeability       = 0.0_DP
    LiquidViscosity              = 0.0_DP
    GasViscosity                 = 0.0_DP
    GasMassDensity               = 0.0_DP
    GasMolarDensity              = 0.0_DP
    GasMoleFraction              = 0.0_DP
    EquilibriumGasFugacityPa      = 0.0_DP
    GasComponentTotalMolM3        = 0.0_DP
    MobileComponentInventory     = 0.0_DP
    MobileComponentInventoryOld  = 0.0_DP

    LiquidPressureReferencePa = ReferencePa
    MultiphaseStateAllocated = .TRUE.

  END SUBROUTINE AllocateMultiphaseState


  SUBROUTINE DeallocateMultiphaseState()

    ! Leave existing flow, medium, temperature and concentration module
    ! arrays untouched. This can also clean up a partial allocation.
    IF (ALLOCATED(GasSaturation))                DEALLOCATE(GasSaturation)
    IF (ALLOCATED(GasSaturationOld))             DEALLOCATE(GasSaturationOld)
    IF (ALLOCATED(LiquidPressureOldPa))          DEALLOCATE(LiquidPressureOldPa)
    IF (ALLOCATED(CapillaryPressurePa))          DEALLOCATE(CapillaryPressurePa)
    IF (ALLOCATED(GasPressureAbsPa))             DEALLOCATE(GasPressureAbsPa)
    IF (ALLOCATED(LiquidRelativePermeability))   DEALLOCATE(LiquidRelativePermeability)
    IF (ALLOCATED(GasRelativePermeability))      DEALLOCATE(GasRelativePermeability)
    IF (ALLOCATED(GasPhaseStatus))               DEALLOCATE(GasPhaseStatus)
    IF (ALLOCATED(LiquidViscosity))              DEALLOCATE(LiquidViscosity)
    IF (ALLOCATED(GasViscosity))                 DEALLOCATE(GasViscosity)
    IF (ALLOCATED(GasMassDensity))               DEALLOCATE(GasMassDensity)
    IF (ALLOCATED(GasMolarDensity))              DEALLOCATE(GasMolarDensity)
    IF (ALLOCATED(GasMoleFraction))              DEALLOCATE(GasMoleFraction)
    IF (ALLOCATED(EquilibriumGasFugacityPa))     DEALLOCATE(EquilibriumGasFugacityPa)
    IF (ALLOCATED(GasComponentTotalMolM3))       DEALLOCATE(GasComponentTotalMolM3)
    IF (ALLOCATED(MobileComponentInventory))    DEALLOCATE(MobileComponentInventory)
    IF (ALLOCATED(MobileComponentInventoryOld)) DEALLOCATE(MobileComponentInventoryOld)

    LiquidPressureReferencePa = 0.0_DP
    MultiphaseStateAllocated = .FALSE.

  END SUBROUTINE DeallocateMultiphaseState


  PURE ELEMENTAL FUNCTION AbsoluteLiquidPressurePa(PressureValuePa,ReferencePa) RESULT(PressureAbsPa)
    REAL(DP), INTENT(IN) :: PressureValuePa,ReferencePa
    REAL(DP)             :: PressureAbsPa

    ! Supply the verified pressure reference explicitly. EOS callers
    ! must ensure the resulting fluid pressure is positive.
    PressureAbsPa = PressureValuePa + ReferencePa

  END FUNCTION AbsoluteLiquidPressurePa


  PURE ELEMENTAL FUNCTION LiquidSaturation(SatGas) RESULT(SatLiquid)
    REAL(DP), INTENT(IN) :: SatGas
    REAL(DP)             :: SatLiquid

    ! No clipping here: saturation admissibility and its derivatives
    ! belong in the nonlinear solver/phase constraint.
    SatLiquid = 1.0_DP - SatGas

  END FUNCTION LiquidSaturation


  PURE ELEMENTAL FUNCTION TemperatureK(TempC) RESULT(TempK)
    REAL(DP), INTENT(IN) :: TempC
    REAL(DP)             :: TempK

    TempK = TempC + KelvinOffset

  END FUNCTION TemperatureK


  PURE ELEMENTAL FUNCTION BulkMobileComponent(PoreFraction,SatGas,TotalLiquid,TotalGas) RESULT(Inventory)
    REAL(DP), INTENT(IN) :: PoreFraction,SatGas,TotalLiquid,TotalGas
    REAL(DP)             :: Inventory

    ! TotalLiquid and TotalGas are mol/m^3 of their respective phases.
    ! Inventory is mol/m^3 bulk; component totals may be signed.
    ! This is an inventory, not a concentration primary variable.
    ! The absent phase must not contribute, even if its trial properties
    ! have not been evaluated.
    IF (SatGas == 0.0_DP) THEN
      Inventory = PoreFraction*TotalLiquid
    ELSE
      Inventory = PoreFraction*((1.0_DP-SatGas)*TotalLiquid + SatGas*TotalGas)
    END IF

  END FUNCTION BulkMobileComponent

END MODULE MultiphaseState
