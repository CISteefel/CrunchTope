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

MODULE InitializeMultiphaseMaterials
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,ValidGasEOS
  USE CapillaryProperties, ONLY: CapillaryParameterSet,ConvertRichardsVGMParameters, &
       EvaluateCapillaryProperties,CapillaryOK
  USE FluidProperties, ONLY: LiquidReferenceState,PhaseFlowProperties,LiquidPropertyPartials, &
       EvaluatePureGasViscosities,FluidPropertiesOK
  USE ThermalProperties, ONLY: LiquidThermalReference,RockThermalReference,PhaseThermalProperties, &
       LiquidThermalPartials,RockThermalProperties,EffectiveThermalConductivity, &
       EvaluateLiquidThermalProperties,EvaluateRockThermalProperties,EvaluateEffectiveThermalConductivity, &
       ThermalPropertiesOK,ThermalMixGeometric
  USE GasMixtureEOS, ONLY: GasConstantSI,GasEOSIdeal,GasEOSPengRobinson,GasPRParameters
  IMPLICIT NONE
  PRIVATE

  ! Explicit material preparation BEFORE InitializeLegacyCartesianGrid.
  ! Chemistry already imported by ImportLegacyThermochemistry.
  ! Each spec represents a homogeneous constitutive material, independent
  ! of the initial chemical condition number. The grid mapper replaces
  ! reference porosity and normal K with actual cell porosity and raw K.
  ! Use separate specs when normalized VGM parameters differ spatially.
  !
  ! Legacy Richards parameters here are ALREADY normalized by StartTope:
  ! theta_r and theta_s are volumetric fractions, alpha is 1/m, n > 1.
  ! Use params: rho_water (legacy reference density) via explicit argument,
  ! not the local pressure-dependent fluid density. A direct pressure-
  ! based VGM record is also supported for new multiphase input.
  !
  ! The same liquid reference EOS and caloric model apply across all rock
  ! materials. Gas properties are mapped in exact namg order, never by
  ! component indices. Input molecular weights are g/mol; output kg/mol.
  ! The caller supplies consistent sensible/formation enthalpy references.
  ! No default geothermal correlations, latent heats, mineral heats,
  ! gas parameters or fitted material properties are manufactured here.
  ! Solid density and heat capacity are on SOLID basis, not bulk.
  ! Fixed porosity/permeability remain part of the first integration.
  !
  ! Optional common-D adapter converts legacy already-normalized m2/year
  ! to m2/s. It supports only common, isotropic MQ diffusion with constant
  ! molecular D and no legacy velocity-based dispersion. Species-specific
  ! diffusion has its own verified SpeciesDiffusionOptions interface.
  ! Preserve all existing readers and solvers; no legacy globals mutated.

  INTEGER(I4B), PARAMETER, PUBLIC :: MaterialOK=0,MaterialInvalid=1,MaterialUnsupported=2
  INTEGER(I4B), PARAMETER, PUBLIC :: MaterialMissingGas=3,MaterialKernelFailure=4,MaterialAllocation=5

  TYPE, PUBLIC :: GasMaterialSpecies
    CHARACTER(80) :: Name=''
    REAL(DP) :: MolarMassGramMol=0.0_DP
    REAL(DP) :: ViscosityRefPaS=0.0_DP,ViscosityExponent=0.0_DP
    REAL(DP) :: EnthalpyRefJMol=0.0_DP,CpJMolK=0.0_DP,ConductivityWmK=0.0_DP
    ! Optional in the H2O(g) &gas_reference record only.
    LOGICAL :: UseIAPWS95=.FALSE.
    REAL(DP) :: CriticalTemperatureK=-1.0_DP,CriticalPressurePa=-1.0_DP,AcentricFactor=-3.0_DP
  END TYPE

  TYPE, PUBLIC :: MultiphaseMaterialSpec
    REAL(DP) :: ReferencePorosity=0.0_DP,ReferenceNormalK=0.0_DP
    LOGICAL :: UseNormalizedRichards=.TRUE.
    REAL(DP) :: ThetaResidual=-1.0_DP,ThetaSaturated=-1.0_DP,AlphaPerMetre=-1.0_DP,VanGenuchtenN=-1.0_DP
    TYPE(CapillaryParameterSet) :: PressureCapillary
    TYPE(RockThermalReference) :: RockThermal
    INTEGER(I4B) :: ConductivityModel=ThermalMixGeometric
    REAL(DP) :: MolecularLiquid=-1.0_DP,MolecularGas=-1.0_DP ! SI, required; 0 disables
    REAL(DP) :: BulkLiquidDispersion=0.0_DP ! optional explicit lagged m2/s, NOT dispersivity in m
  END TYPE

  TYPE, PUBLIC :: MultiphaseMaterialDiagnostic
    CHARACTER(100) :: FailedStage=''
    INTEGER(I4B) :: Material=0,Gas=0,KernelError=0
  END TYPE

  PUBLIC :: ImportLegacyCommonDiffusion,BuildLegacyMaterialTemplates

CONTAINS

  SUBROUTINE ImportLegacyCommonDiffusion(diffusionMode,dcoeffPerYear,dzeroPerYear,activation,formation, &
       dgasPerYear,secondsPerYear,useMQ,constantGasD,alfl,alft,unsupportedTransport, &
       molecularLiquid,molecularGas,diagnostic,ierr)
    ! dcoeff/dzero/dgas are AFTER the StartTope unit conversion; secyr is
    ! the same as used in mineral and aqueous kinetic bridges.
    ! For coeff.F90: dstar = dcoeff/formation or
    ! dzero*exp(activation/R*(1/T25-1/T))/formation.
    ! This adapter maps only the constant case; no freezing of active
    ! temperature dependence. Do not confuse formation with MQ: the
    ! new kernels apply phi^(4/3) S^(10/3) exactly once.
    ! Gas coeff uses no aqueous formation factor. The caller confirms
    ! that constantGasD is valid (no legacy T-dependent gas correction).
    ! unsupportedTransport includes species-specific path, anisotropy,
    ! non-MQ tortuosity, or other unsupported transport options.
    INTEGER(I4B), INTENT(IN) :: diffusionMode
    REAL(DP), INTENT(IN) :: dcoeffPerYear,dzeroPerYear,activation,formation,dgasPerYear,secondsPerYear,alfl,alft
    LOGICAL, INTENT(IN) :: useMQ,constantGasD,unsupportedTransport
    REAL(DP), INTENT(INOUT) :: molecularLiquid,molecularGas
    TYPE(MultiphaseMaterialDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: d,liquid,gas

    ierr=MaterialInvalid
    diagnostic%FailedStage='legacy common diffusivity and time units'
    IF (.NOT.ALL(IEEE_IS_FINITE([dgasPerYear,secondsPerYear,alfl,alft]))) RETURN
    IF (dgasPerYear<0.0_DP .OR. secondsPerYear<1.0_DP .OR. MIN(alfl,alft)<0.0_DP) RETURN
    SELECT CASE(diffusionMode)
    CASE(0)
      d=dzeroPerYear
    CASE(1)
      d=dcoeffPerYear
    CASE DEFAULT
      ierr=MaterialUnsupported
      diagnostic%FailedStage='unknown legacy diffusion mode'
      RETURN
    END SELECT
    IF (.NOT.IEEE_IS_FINITE(d)) RETURN
    IF (d<0.0_DP) RETURN
    ierr=MaterialUnsupported
    diagnostic%FailedStage='unsupported transport, dispersion or direction-dependent tortuosity'
    IF (unsupportedTransport .OR. alfl/=0.0_DP .OR. alft/=0.0_DP) RETURN
    IF (d>0.0_DP .AND. .NOT.useMQ) RETURN
    IF (dgasPerYear>0.0_DP .AND. .NOT.constantGasD) THEN
      diagnostic%FailedStage='temperature-dependent gas diffusion needs a separate model'
      RETURN
    END IF
    IF (diffusionMode==0 .AND. d>0.0_DP) THEN
      ierr=MaterialInvalid
      IF (.NOT.IEEE_IS_FINITE(activation)) RETURN
      IF (activation/=0.0_DP) THEN
        ierr=MaterialUnsupported
        diagnostic%FailedStage='temperature-dependent liquid diffusion needs a separate model'
        RETURN
      END IF
    END IF
    ierr=MaterialInvalid
    diagnostic%FailedStage='legacy aqueous formation factor or converted diffusivity'
    liquid=0.0_DP
    IF (d>0.0_DP) THEN
      IF (.NOT.IEEE_IS_FINITE(formation)) RETURN
      IF (formation<=0.0_DP) RETURN
      ! Evaluate in logarithms to avoid overflow when a divisor is tiny.
      IF (LOG(d)-LOG(secondsPerYear)-LOG(formation)>LOG(HUGE(d))-1.0E-10_DP) RETURN
      liquid=EXP(LOG(d)-LOG(secondsPerYear)-LOG(formation))
    END IF
    gas=dgasPerYear/secondsPerYear
    IF (.NOT.ALL(IEEE_IS_FINITE([liquid,gas]))) RETURN
    molecularLiquid=liquid
    molecularGas=gas
    diagnostic=MultiphaseMaterialDiagnostic()
    ierr=MaterialOK
  END SUBROUTINE

  SUBROUTINE BuildLegacyMaterialTemplates(basis,gasNames,gasCatalog,gasReferenceTemperatureK, &
       liquidFlow,liquidThermal,richardsReferenceDensity,spec,materials,diagnostic,ierr,gasEOSModel,prBinaryInteraction)
    TYPE(CellChemistryData), INTENT(IN) :: basis
    CHARACTER(*), INTENT(IN) :: gasNames(:)
    TYPE(GasMaterialSpecies), INTENT(IN) :: gasCatalog(:)
    REAL(DP), INTENT(IN) :: gasReferenceTemperatureK,richardsReferenceDensity
    TYPE(LiquidReferenceState), INTENT(IN) :: liquidFlow
    TYPE(LiquidThermalReference), INTENT(IN) :: liquidThermal
    TYPE(MultiphaseMaterialSpec), INTENT(IN) :: spec(:)
    TYPE(CellChemistryData), ALLOCATABLE, INTENT(INOUT) :: materials(:)
    TYPE(MultiphaseMaterialDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B), OPTIONAL, INTENT(IN) :: gasEOSModel
    REAL(DP), OPTIONAL, INTENT(IN) :: prBinaryInteraction(:,:)
    TYPE(CellChemistryData), ALLOCATABLE :: work(:)
    TYPE(CellChemistryData) :: sharedBasis
    TYPE(PhaseFlowProperties) :: flow
    TYPE(LiquidPropertyPartials) :: flowPartials
    TYPE(PhaseThermalProperties) :: liquid
    TYPE(LiquidThermalPartials) :: thermalPartials
    TYPE(RockThermalProperties) :: rock
    TYPE(EffectiveThermalConductivity) :: conductivity
    REAL(DP), ALLOCATABLE :: gasMu(:),gasMuT(:)
    REAL(DP) :: pc,krw,krg,dpc,dkrw,dkrg,sg
    INTEGER :: ng,nc,m,i,j,k,matches,allocError
    INTEGER(I4B) :: status

    ierr=MaterialInvalid
    diagnostic%FailedStage='imported component basis, gas names or material dimensions'
    IF (.NOT.ALLOCATED(basis%AqStoich) .OR. .NOT.ALLOCATED(basis%GasStoich)) RETURN
    nc=SIZE(basis%AqStoich,2)
    ng=SIZE(basis%GasStoich,1)
    IF (nc<1 .OR. ng<1 .OR. SIZE(basis%GasStoich,2)/=nc .OR. SIZE(gasNames)/=ng) RETURN
    IF (basis%WaterIndex<1 .OR. basis%WaterIndex>nc .OR. SIZE(spec)<1) RETURN
    IF (.NOT.IEEE_IS_FINITE(gasReferenceTemperatureK)) RETURN
    IF (gasReferenceTemperatureK<=0.0_DP) RETURN
    sharedBasis=basis
    sharedBasis%IAPWSWaterGas=0
    sharedBasis%GasEOSModel=GasEOSIdeal
    sharedBasis%GasPR=GasPRParameters()
    IF (PRESENT(gasEOSModel)) sharedBasis%GasEOSModel=gasEOSModel
    diagnostic%FailedStage='gas EOS model and PR interaction matrix'
    IF (sharedBasis%GasEOSModel/=GasEOSIdeal .AND. sharedBasis%GasEOSModel/=GasEOSPengRobinson) RETURN
    IF (PRESENT(prBinaryInteraction)) THEN
      IF (ANY(SHAPE(prBinaryInteraction)/=[ng,ng])) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(prBinaryInteraction))) RETURN
      IF (sharedBasis%GasEOSModel==GasEOSIdeal .AND. ANY(prBinaryInteraction/=0.0_DP)) RETURN
    END IF
    IF (sharedBasis%GasEOSModel==GasEOSPengRobinson) THEN
      ALLOCATE(sharedBasis%GasPR%CriticalTemperatureK(ng),sharedBasis%GasPR%CriticalPressurePa(ng), &
           sharedBasis%GasPR%AcentricFactor(ng),sharedBasis%GasPR%BinaryInteraction(ng,ng),STAT=allocError)
      IF (allocError/=0) THEN
        ierr=MaterialAllocation
        RETURN
      END IF
      sharedBasis%GasPR%BinaryInteraction=0.0_DP
      IF (PRESENT(prBinaryInteraction)) sharedBasis%GasPR%BinaryInteraction=prBinaryInteraction
    END IF
    sharedBasis%LiquidFlow=liquidFlow
    sharedBasis%LiquidThermal=liquidThermal
    sharedBasis%GasReferenceTemperature=gasReferenceTemperatureK

    ! Replace only gas PHYSICAL metadata, not the database stoichiometry.
    IF (ALLOCATED(sharedBasis%GasMW)) DEALLOCATE(sharedBasis%GasMW)
    IF (ALLOCATED(sharedBasis%GasViscosityRef)) DEALLOCATE(sharedBasis%GasViscosityRef)
    IF (ALLOCATED(sharedBasis%GasViscosityExponent)) DEALLOCATE(sharedBasis%GasViscosityExponent)
    IF (ALLOCATED(sharedBasis%GasEnthalpyRef)) DEALLOCATE(sharedBasis%GasEnthalpyRef)
    IF (ALLOCATED(sharedBasis%GasCp)) DEALLOCATE(sharedBasis%GasCp)
    IF (ALLOCATED(sharedBasis%GasConductivity)) DEALLOCATE(sharedBasis%GasConductivity)
    ierr=MaterialAllocation
    ALLOCATE(sharedBasis%GasMW(ng),sharedBasis%GasViscosityRef(ng),sharedBasis%GasViscosityExponent(ng), &
         sharedBasis%GasEnthalpyRef(ng),sharedBasis%GasCp(ng),sharedBasis%GasConductivity(ng),gasMu(ng),gasMuT(ng), &
         work(SIZE(spec)),STAT=allocError)
    IF (allocError/=0) RETURN

    DO i=1,ng
      diagnostic%Gas=i
      ierr=MaterialInvalid
      diagnostic%FailedStage='empty or duplicate active gas name'
      IF (LEN_TRIM(gasNames(i))==0) RETURN
      DO j=1,i-1
        IF (TRIM(gasNames(j))==TRIM(gasNames(i))) RETURN
      END DO
      matches=0
      k=0
      DO j=1,SIZE(gasCatalog)
        IF (TRIM(gasCatalog(j)%Name)==TRIM(gasNames(i))) THEN
          k=j
          matches=matches+1
        END IF
      END DO
      IF (matches/=1) THEN
        diagnostic%FailedStage='missing or ambiguous molecular gas physical-property record'
        ierr=MaterialMissingGas
        RETURN
      END IF
      ASSOCIATE(p=>gasCatalog(k))
        diagnostic%FailedStage='invalid molecular gas physical/thermal properties'
        IF (.NOT.ALL(IEEE_IS_FINITE([p%MolarMassGramMol,p%ViscosityRefPaS,p%ViscosityExponent, &
             p%EnthalpyRefJMol,p%CpJMolK,p%ConductivityWmK]))) RETURN
        IF (MAXVAL(ABS([p%MolarMassGramMol,p%ViscosityRefPaS,p%ViscosityExponent, &
             p%EnthalpyRefJMol,p%CpJMolK,p%ConductivityWmK]))>1.0E20_DP) RETURN
        IF (p%MolarMassGramMol<1.0E-17_DP .OR. p%ViscosityRefPaS<1.0E-20_DP .OR. &
            p%CpJMolK<=GasConstantSI .OR. p%ConductivityWmK<1.0E-20_DP) RETURN
        IF (p%UseIAPWS95) THEN
          diagnostic%FailedStage='IAPWS95 option requires H2O(g) = H2O(l)'
          IF (TRIM(gasNames(i))/='H2O(g)' .OR. sharedBasis%IAPWSWaterGas/=0) RETURN
          IF (basis%GasStoich(i,basis%WaterIndex)/=1.0_DP) RETURN
          IF (ANY(basis%GasStoich(i,:basis%WaterIndex-1)/=0.0_DP)) RETURN
          IF (ANY(basis%GasStoich(i,basis%WaterIndex+1:)/=0.0_DP)) RETURN
          sharedBasis%IAPWSWaterGas=i
        END IF
        IF (sharedBasis%GasEOSModel==GasEOSPengRobinson) THEN
          sharedBasis%GasPR%CriticalTemperatureK(i)=p%CriticalTemperatureK
          sharedBasis%GasPR%CriticalPressurePa(i)=p%CriticalPressurePa
          sharedBasis%GasPR%AcentricFactor(i)=p%AcentricFactor
        END IF
        sharedBasis%GasMW(i)=1.0E-3_DP*p%MolarMassGramMol
        sharedBasis%GasViscosityRef(i)=p%ViscosityRefPaS
        sharedBasis%GasViscosityExponent(i)=p%ViscosityExponent
        sharedBasis%GasEnthalpyRef(i)=p%EnthalpyRefJMol
        sharedBasis%GasCp(i)=p%CpJMolK
        sharedBasis%GasConductivity(i)=p%ConductivityWmK
      END ASSOCIATE
    END DO

    diagnostic%Gas=0
    diagnostic%FailedStage='invalid or missing PR critical data or interaction coefficients'
    IF (.NOT.ValidGasEOS(sharedBasis)) RETURN
    ierr=MaterialKernelFailure
    diagnostic%FailedStage='gas viscosity at reference temperature'
    CALL EvaluatePureGasViscosities(gasReferenceTemperatureK,gasReferenceTemperatureK, &
         sharedBasis%GasViscosityRef,sharedBasis%GasViscosityExponent,gasMu,gasMuT,status)
    IF (status/=FluidPropertiesOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    diagnostic%FailedStage='liquid flow/thermal reference'
    CALL EvaluateLiquidThermalProperties(liquidFlow,liquidThermal,liquidFlow%PressurePa, &
         liquidFlow%TemperatureK,liquidFlow%SaltMolality,flow,flowPartials,liquid,thermalPartials,status)
    IF (status/=ThermalPropertiesOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF

    DO m=1,SIZE(spec)
      diagnostic%Material=m
      diagnostic%FailedStage='material porosity, permeability or SI transport coefficients'
      ierr=MaterialInvalid
      ASSOCIATE(p=>spec(m))
        IF (.NOT.ALL(IEEE_IS_FINITE([p%ReferencePorosity,p%ReferenceNormalK,p%MolecularLiquid, &
             p%MolecularGas,p%BulkLiquidDispersion]))) RETURN
        IF (p%ReferencePorosity<=0.0_DP .OR. p%ReferencePorosity>1.0_DP .OR. &
            MIN(p%ReferenceNormalK,p%MolecularLiquid,p%MolecularGas,p%BulkLiquidDispersion)<0.0_DP) RETURN
        IF (MAX(p%ReferenceNormalK,p%MolecularLiquid,p%MolecularGas,p%BulkLiquidDispersion)>1.0E20_DP) RETURN
        work(m)=sharedBasis
        work(m)%Porosity=p%ReferencePorosity
        work(m)%NormalPermeability=p%ReferenceNormalK
        work(m)%MolecularLiquid=p%MolecularLiquid
        work(m)%MolecularGas=p%MolecularGas
        work(m)%DispersionLiquid=p%BulkLiquidDispersion
        work(m)%DispersionGas=0.0_DP ! no lagged gas dispersion when phase absent
        work(m)%RockThermal=p%RockThermal
        work(m)%ConductivityModel=p%ConductivityModel

        ierr=MaterialKernelFailure
        diagnostic%FailedStage='normalize Richards VGM capillary parameter set'
        IF (p%UseNormalizedRichards) THEN
          CALL ConvertRichardsVGMParameters(p%ThetaResidual,p%ThetaSaturated,p%ReferencePorosity, &
               p%AlphaPerMetre,p%VanGenuchtenN,richardsReferenceDensity,work(m)%Capillary,status)
          IF (status/=CapillaryOK) THEN
            diagnostic%KernelError=status
            RETURN
          END IF
        ELSE
          work(m)%Capillary=p%PressureCapillary
        END IF
        diagnostic%FailedStage='evaluate capillary model at saturated reference'
        CALL EvaluateCapillaryProperties(0.0_DP,work(m)%Capillary,pc,krw,krg,dpc,dkrw,dkrg,status)
        IF (status/=CapillaryOK) THEN
          diagnostic%KernelError=status
          RETURN
        END IF
        sg=0.5_DP*(1.0_DP-work(m)%Capillary%ResidualLiquidSaturation)
        diagnostic%FailedStage='evaluate capillary model at two-phase reference'
        CALL EvaluateCapillaryProperties(sg,work(m)%Capillary,pc,krw,krg,dpc,dkrw,dkrg,status)
        IF (status/=CapillaryOK) THEN
          diagnostic%KernelError=status
          RETURN
        END IF
        diagnostic%FailedStage='solid thermal properties at reference temperature'
        CALL EvaluateRockThermalProperties(p%RockThermal,p%RockThermal%TemperatureK,rock,status)
        IF (status/=ThermalPropertiesOK) THEN
          diagnostic%KernelError=status
          RETURN
        END IF
        diagnostic%FailedStage='effective thermal conductivity model'
        CALL EvaluateEffectiveThermalConductivity(p%ConductivityModel,p%ReferencePorosity,sg, &
             rock%Conductivity,liquid%Conductivity,MINVAL(sharedBasis%GasConductivity),conductivity,status)
        IF (status/=ThermalPropertiesOK) THEN
          diagnostic%KernelError=status
          RETURN
        END IF
      END ASSOCIATE
    END DO
    CALL MOVE_ALLOC(work,materials)
    diagnostic=MultiphaseMaterialDiagnostic()
    ierr=MaterialOK
  END SUBROUTINE
END MODULE InitializeMultiphaseMaterials
