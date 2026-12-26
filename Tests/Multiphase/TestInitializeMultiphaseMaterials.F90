PROGRAM TestInitializeMultiphaseMaterials
  USE crunchtype, ONLY: DP,I4B
  USE InitializeMultiphaseMaterials
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE CapillaryProperties, ONLY: CapillaryParameterSet
  USE FluidProperties, ONLY: LiquidReferenceState
  USE ThermalProperties, ONLY: LiquidThermalReference,ThermalMixArithmetic
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,iw=2,neq=nc+4
  REAL(DP), PARAMETER :: secyrTest=31557600.0_DP,rhoReference=1000.0_DP,gravity=9.80665_DP
  CHARACTER(16), PARAMETER :: gasNames(ng)=[CHARACTER(16)::'CO2(g)','H2O(g)','O2(g)']
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryData), ALLOCATABLE :: materials(:)
  TYPE(CellChemistryResult) :: c
  TYPE(GasMaterialSpecies) :: gas(ng),badGas(ng)
  TYPE(MultiphaseMaterialSpec) :: spec(2),bad(2)
  TYPE(LiquidReferenceState) :: liquid
  TYPE(LiquidThermalReference) :: thermal
  TYPE(MultiphaseMaterialDiagnostic) :: d
  INTEGER(I4B) :: ierr
  INTEGER :: j
  REAL(DP) :: liquidD,gasD,x(neq),pcAlpha,savedPor,savedDensity

  ! The post-StartTope quantities are m2/year. Apply years-to-seconds
  ! and aqueous formation division ONCE. No porosity or saturation
  ! here, since the downstream diffusion kernel applies MQ.
  liquidD=-1.0_DP
  gasD=-1.0_DP
  CALL ImportLegacyCommonDiffusion(1_I4B,2.0E-9_DP*secyrTest,-999.0_DP,-999.0_DP,2.0_DP, &
       2.0E-5_DP*secyrTest,secyrTest,.TRUE.,.TRUE.,0.0_DP,0.0_DP,.FALSE.,liquidD,gasD,d,ierr)
  CALL require(ierr==MaterialOK,'constant legacy diffusivity conversion')
  CALL close(liquidD,1.0E-9_DP,'aqueous formation and year conversion')
  CALL close(gasD,2.0E-5_DP,'gas year conversion only')
  CALL ImportLegacyCommonDiffusion(0_I4B,-999.0_DP,2.0E-9_DP*secyrTest,0.0_DP,2.0_DP, &
       2.0E-5_DP*secyrTest,secyrTest,.TRUE.,.TRUE.,0.0_DP,0.0_DP,.FALSE.,liquidD,gasD,d,ierr)
  CALL require(ierr==MaterialOK,'zero activation diffusion case')
  CALL close(liquidD,1.0E-9_DP,'dzero selected')
  CALL ImportLegacyCommonDiffusion(0_I4B,0.0_DP,2.0E-9_DP*secyrTest,5.0_DP,2.0_DP, &
       2.0E-5_DP*secyrTest,secyrTest,.TRUE.,.TRUE.,0.0_DP,0.0_DP,.FALSE.,liquidD,gasD,d,ierr)
  CALL require(ierr==MaterialUnsupported,'active Arrhenius dependence not frozen')
  CALL ImportLegacyCommonDiffusion(1_I4B,2.0E-9_DP*secyrTest,0.0_DP,0.0_DP,2.0_DP, &
       2.0E-5_DP*secyrTest,secyrTest,.TRUE.,.TRUE.,1.0E-3_DP,0.0_DP,.FALSE.,liquidD,gasD,d,ierr)
  CALL require(ierr==MaterialUnsupported,'legacy dispersivity not a bulk diffusion coefficient')
  CALL ImportLegacyCommonDiffusion(1_I4B,2.0E-9_DP*secyrTest,0.0_DP,0.0_DP,2.0_DP, &
       2.0E-5_DP*secyrTest,secyrTest,.FALSE.,.TRUE.,0.0_DP,0.0_DP,.FALSE.,liquidD,gasD,d,ierr)
  CALL require(ierr==MaterialUnsupported,'non-MQ aqueous model rejected')
  CALL ImportLegacyCommonDiffusion(1_I4B,2.0E-9_DP*secyrTest,0.0_DP,0.0_DP,2.0_DP, &
       2.0E-5_DP*secyrTest,secyrTest,.TRUE.,.FALSE.,0.0_DP,0.0_DP,.FALSE.,liquidD,gasD,d,ierr)
  CALL require(ierr==MaterialUnsupported,'temperature-dependent gas model rejected')
  CALL close(liquidD,1.0E-9_DP,'diffusion rollback')
  CALL close(gasD,2.0E-5_DP,'gas diffusion rollback')

  ! Manufactured database and reference coefficients; only for testing.
  ! Components H+, H2O, CO2(aq), O2(aq); secondary HCO3-, CO3--.
  ! Gas species CO2, H2O vapor, trace O2. Water slot intentionally not 1.
  a%WaterIndex=iw
  a%ActivityModel=ActivityHelgeson
  a%UseEquilibriumFit=.TRUE.
  a%UseDHFit=.TRUE.
  a%AqStoich=TRANSPOSE(RESHAPE([-1.0_DP,1.0_DP,1.0_DP,0.0_DP, &
                               -2.0_DP,1.0_DP,1.0_DP,0.0_DP],[nc,ns]))
  a%GasStoich=TRANSPOSE(RESHAPE([0.0_DP,0.0_DP,1.0_DP,0.0_DP, &
                                0.0_DP,1.0_DP,0.0_DP,0.0_DP, &
                                0.0_DP,0.0_DP,0.0_DP,1.0_DP],[nc,ng]))
  a%AqLog10K=[4.5_DP,8.0_DP]
  a%GasLog10K=[-0.3_DP,0.5_DP,0.5_DP]
  ALLOCATE(a%AqFit(ns,5),a%GasFit(ng,5))
  a%AqFit(1,:)=[0.2_DP,3.0_DP,1.0E-3_DP,30.0_DP,200.0_DP]
  a%AqFit(2,:)=[-0.1_DP,8.5_DP,2.0E-3_DP,-20.0_DP,110.0_DP]
  a%GasFit(1,:)=[0.1_DP,-0.7_DP,3.0E-4_DP,15.0_DP,100.0_DP]
  a%GasFit(2,:)=[0.04_DP,0.5_DP,1.0E-4_DP,5.0_DP,40.0_DP]
  a%GasFit(3,:)=[0.07_DP,0.1_DP,-2.0E-4_DP,-10.0_DP,80.0_DP]
  a%DHFit(1,:)=[0.49_DP,3.0E-4_DP,2.0E-6_DP,-1.0E-9_DP,2.0E-12_DP]
  a%DHFit(2,:)=[0.32_DP,2.0E-4_DP,-1.0E-6_DP,3.0E-9_DP,-1.0E-12_DP]
  a%DHFit(3,:)=[0.045_DP,1.0E-4_DP,1.0E-7_DP,2.0E-10_DP,1.0E-13_DP]
  a%DHConstant=a%DHFit(:,1)
  a%SpeciesWeight=[1.00794_DP,18.01528_DP,44.0095_DP,31.9988_DP,61.0168_DP,60.0089_DP]
  a%Charge=[1.0_DP,0.0_DP,0.0_DP,0.0_DP,-1.0_DP,-2.0_DP]
  a%IonSize=[9.0_DP,0.0_DP,0.0_DP,0.0_DP,4.0_DP,5.0_DP]
  a%SpeciesBdot=[0.04_DP,0.0_DP,0.0_DP,0.0_DP,0.06_DP,0.05_DP]
  a%SaltWeight=[0.5_DP,0.0_DP,0.2_DP,0.1_DP,1.0_DP,1.0_DP]
  a%WaterSoluteMask=[.TRUE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.,.TRUE.]

  ! Explicit manufactured property references for verification only.
  ! Deliberately shuffle gas records relative to the database gas names.
  gas(1)=GasMaterialSpecies('O2(g)',31.9988_DP,2.05E-5_DP,0.7_DP,0.0_DP,29.0_DP,0.027_DP)
  gas(2)=GasMaterialSpecies('CO2(g)',44.0095_DP,1.48E-5_DP,0.8_DP,0.0_DP,37.0_DP,0.018_DP)
  gas(3)=GasMaterialSpecies('H2O(g)',18.01528_DP,1.0E-5_DP,0.7_DP,44000.0_DP,34.0_DP,0.025_DP)
  liquid%MassDensity=999.0_DP
  liquid%DynamicViscosity=9.0E-4_DP
  liquid%IsothermalCompressibility=4.5E-10_DP
  liquid%ThermalExpansion=2.8E-4_DP
  liquid%DensityLogMolalitySlope=0.02_DP
  liquid%ViscosityLogPressureSlope=1.0E-9_DP
  liquid%ViscosityLogTemperatureSlope=-0.015_DP
  liquid%ViscosityLogMolalitySlope=0.12_DP
  thermal%HeatCapacityJkgK=4180.0_DP
  thermal%EnthalpyMolalitySlope=120.0_DP
  thermal%ConductivityWmK=0.6_DP

  spec(1)%ReferencePorosity=0.27_DP
  spec(1)%ReferenceNormalK=1.0E-13_DP
  spec(1)%ThetaSaturated=spec(1)%ReferencePorosity
  spec(1)%ThetaResidual=0.08_DP*spec(1)%ThetaSaturated
  spec(1)%AlphaPerMetre=rhoReference*gravity*1.0E-4_DP
  spec(1)%VanGenuchtenN=1.7_DP
  spec(1)%MolecularLiquid=liquidD
  spec(1)%MolecularGas=gasD
  spec(1)%RockThermal%DensityKgM3=2680.0_DP
  spec(1)%RockThermal%HeatCapacityJkgK=850.0_DP
  spec(1)%RockThermal%ConductivityWmK=2.5_DP

  spec(2)=spec(1)
  spec(2)%UseNormalizedRichards=.FALSE.
  spec(2)%ReferencePorosity=0.35_DP
  spec(2)%ReferenceNormalK=2.0E-14_DP
  spec(2)%PressureCapillary=CapillaryParameterSet(0.12_DP,4.0E-5_DP,2.1_DP,100.0_DP)
  spec(2)%RockThermal%DensityKgM3=2550.0_DP
  spec(2)%RockThermal%HeatCapacityJkgK=920.0_DP
  spec(2)%RockThermal%ConductivityWmK=1.5_DP
  spec(2)%ConductivityModel=ThermalMixArithmetic

  CALL build(spec,gas)
  CALL require(ierr==MaterialOK,'build complete materials')
  CALL require(SIZE(materials)==2,'two heterogeneous materials')
  CALL require(ALL(materials(1)%AqStoich==a%AqStoich) .AND. &
       ALL(materials(2)%GasStoich==a%GasStoich),'original chemical basis preserved')
  CALL require(.NOT.ALLOCATED(a%GasMW),'legacy chemical basis not modified')
  CALL close(materials(1)%GasMW(1),0.0440095_DP,'CO2 molecular weight')
  CALL close(materials(1)%GasMW(2),0.01801528_DP,'water vapor molecular weight')
  CALL close(materials(1)%GasMW(3),0.0319988_DP,'O2 molecular weight')
  CALL close(materials(2)%GasEnthalpyRef(2),44000.0_DP,'gas enthalpy in chemical gas ordering')
  CALL close(materials(2)%GasCp(1),37.0_DP,'gas heat capacity')
  CALL close(materials(1)%Capillary%ResidualLiquidSaturation,0.08_DP,'theta_r/theta_s')
  CALL close(materials(1)%Capillary%AlphaPerPa,1.0E-4_DP,'head-to-pressure coefficient')
  CALL close(materials(2)%Capillary%EntryPressurePa,100.0_DP,'new pressure-based entry pressure')
  CALL close(materials(2)%RockThermal%DensityKgM3,2550.0_DP,'solid not bulk density')
  CALL close(materials(1)%MolecularLiquid,liquidD,'no second conversion of molecular D')

  ! Full constitutive evaluation, not just structural mapping.
  x=[-6.0_DP,2.0E5_DP,-3.0_DP,-160.0_DP,LOG(0.12_DP),LOG(0.96_DP),0.2_DP,333.15_DP]
  DO j=1,2
    CALL EvaluateCellChemistry(materials(j),x,c,ierr)
    IF (ierr/=CellChemistryOK) WRITE(*,*) 'Constitutive error: ',TRIM(c%FailedKernel),c%KernelError
    CALL require(ierr==CellChemistryOK .AND. c%Ready,'evaluate initialized material')
    CALL close(c%Flow%Porosity,spec(j)%ReferencePorosity,'porosity')
    CALL close(c%Energy%Solid%HeatCapacityDensity, &
         spec(j)%RockThermal%DensityKgM3*spec(j)%RockThermal%HeatCapacityJkgK,'solid volumetric heat capacity')
    CALL require(c%CapillaryPressurePa>0.0_DP,'gas-liquid pressure split')
    WRITE(*,'(A,I0,A,ES12.4,A,ES12.4)') 'Material ',j,': Pc [Pa]=',c%CapillaryPressurePa, &
         ', bulk energy [J/m3]=',c%EnergyDensity
  END DO

  ! Failure in a second material or gas record must not replace earlier
  ! valid templates. Missing/ambiguous gases are explicit errors.
  pcAlpha=materials(1)%Capillary%AlphaPerPa
  savedPor=materials(2)%Porosity
  savedDensity=materials(2)%RockThermal%DensityKgM3
  bad=spec
  bad(1)%ThetaSaturated=0.5_DP
  CALL build(bad,gas)
  CALL require(ierr==MaterialKernelFailure .AND. d%Material==1,'reject mismatched theta_s')
  bad=spec
  bad(2)%RockThermal%HeatCapacityJkgK=0.0_DP
  CALL build(bad,gas)
  CALL require(ierr==MaterialKernelFailure .AND. d%Material==2,'reject missing rock heat capacity')
  bad=spec
  bad(2)%MolecularLiquid=-1.0_DP
  CALL build(bad,gas)
  CALL require(ierr==MaterialInvalid .AND. d%Material==2,'require explicit molecular diffusivity')
  badGas=gas
  badGas(2)%Name='unknown'
  CALL build(spec,badGas)
  CALL require(ierr==MaterialMissingGas .AND. d%Gas==1,'missing gas rejected')
  badGas=gas
  badGas(1)%Name='CO2(g)'
  CALL build(spec,badGas)
  CALL require(ierr==MaterialMissingGas .AND. d%Gas==1,'duplicate gas record rejected')
  badGas=gas
  badGas(3)%CpJMolK=1.0_DP
  CALL build(spec,badGas)
  CALL require(ierr==MaterialInvalid .AND. d%Gas==2,'invalid gas cp')
  CALL close(materials(1)%Capillary%AlphaPerPa,pcAlpha,'rollback capillary')
  CALL close(materials(2)%Porosity,savedPor,'rollback porosity')
  CALL close(materials(2)%RockThermal%DensityKgM3,savedDensity,'rollback solid properties')

  WRITE(*,'(A)') 'PASS: SI diffusivities, gas name mapping, VGM conversion, heterogeneous thermal materials and rollback.'

CONTAINS
  SUBROUTINE build(s,g)
    TYPE(MultiphaseMaterialSpec), INTENT(IN) :: s(:)
    TYPE(GasMaterialSpecies), INTENT(IN) :: g(:)
    CALL BuildLegacyMaterialTemplates(a,gasNames,g,298.15_DP,liquid,thermal,rhoReference,s,materials,d,ierr)
  END SUBROUTINE

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label
      WRITE(*,*) 'Diagnostic: ',TRIM(d%FailedStage),d%Material,d%Gas,d%KernelError
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE close(actual,expected,label)
    REAL(DP), INTENT(IN) :: actual,expected
    CHARACTER(*), INTENT(IN) :: label
    CALL require(ABS(actual-expected)<=1.0E-11_DP*MAX(ABS(expected),1.0E-20_DP),label)
  END SUBROUTINE
END PROGRAM TestInitializeMultiphaseMaterials
