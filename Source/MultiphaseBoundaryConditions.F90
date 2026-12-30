MODULE MultiphaseBoundaryConditions
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,ValidGasEOS
  USE GasMixtureEOS, ONLY: GasMixtureProperties,GasEOSOK,EvaluateGasMixtureEOS
  USE ThermalProperties, ONLY: PhaseThermalProperties,ThermalPropertiesOK,EvaluateGasThermalProperties, &
       EvaluateLiquidThermalProperties,LiquidThermalPartials
  USE FluidProperties, ONLY: LiquidPropertyPartials,EvaluatePureGasViscosities,EvaluateGasFlowProperties,FluidPropertiesOK
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,DarcyPhaseState,DarcyPhaseDifferential,FaceTransmissibility, &
       PhaseDarcyFlux,PhaseDarcyFluxDifferential,MultiphaseFluxOK,FluxUpstreamLeft,FluxUpstreamRight, &
       ComputeFaceTransmissibility,EvaluatePhaseDarcyFlux,EvaluatePhaseDarcyFluxDifferential
  USE MultiphaseDiffusion, ONLY: BulkDiffusionProperties,EvaluateMillingtonQuirk,MultiphaseDiffusionOK
  USE MulticomponentDiffusion, ONLY: SpeciesDiffusionOptions,SpeciesDiffusionFace, &
       PrepareSpeciesDiffusionFace,SpeciesDiffusionFaceDirection,SpeciesDiffusionOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Rate-controlled faces/wells: positive INTO the computational cell.
  ! Integrated phase volume rates are m3/s at the donor state, NOT
  ! standard gas volume rates or Darcy velocities. Convert before entry.
  ! For an exterior face Q = inward Darcy velocity * area. No multiplying
  ! by porosity, saturation, permeability, or cell volume afterward.
  ! Injection uses fixed feed properties; extraction uses the current
  ! Newton cell state. Rates are fixed over one timestep. All component
  ! vectors use CrunchFlow's chemical component basis, including H2O.
  ! Components can have signed stoichiometric totals (e.g. proton).
  ! Heat is carried as phase enthalpy, not internal energy.
  ! Prescribed-rate fluid exchange has no implicit diffusive flux.
  ! Fixed temperature alone gives a conductive, hydraulically sealed wall.
  ! Per-phase pressure controls may share a face with a different phase's
  ! rate control; they use fixed, pure-phase donor mobility and cell upwind
  ! mobility for extraction. No cross-phase boundary capillary constraint.
  ! Do not also attach an old coupled-pressure reservoir on that same face.
  ! No well-index/BHP controls, phase-rate switching or rate limiting yet.

  INTEGER(I4B), PARAMETER, PUBLIC :: BoundaryOK=0,BoundaryInvalidInput=1, &
       BoundaryUnavailablePhase=2,BoundaryKernelFailure=3

  TYPE, PUBLIC :: PhaseBoundaryFeed
    REAL(DP), ALLOCATABLE :: Component(:) ! mol/m3 of donor phase
    REAL(DP) :: EnthalpyDensity=0.0_DP   ! J/m3 of donor phase
    REAL(DP) :: MassDensity=0.0_DP       ! kg/m3, for rate conversion
    REAL(DP) :: GasMolarDensity=0.0_DP   ! mol/m3, for gas rate conversion
    LOGICAL :: Ready=.FALSE.
  END TYPE

  TYPE, PUBLIC :: PhasePressureBoundary
    REAL(DP) :: PressurePa=0.0_DP ! zero = no pressure control; otherwise absolute Pa
    LOGICAL :: OutflowOnly=.FALSE.
    TYPE(DarcyPhaseState) :: Donor
  END TYPE

  TYPE, PUBLIC :: PrescribedMultiphaseBoundary
    REAL(DP) :: LiquidRate=0.0_DP,GasRate=0.0_DP ! m3/s
    TYPE(PhaseBoundaryFeed) :: LiquidFeed,GasFeed
    REAL(DP) :: HeatPower=0.0_DP ! W into cell, separate from advective energy
    LOGICAL :: FixedTemperature=.FALSE.
    REAL(DP) :: TemperatureK=0.0_DP
    REAL(DP) :: AreaOverDistance=0.0_DP ! m2/m; distance from cell center to wall
    TYPE(PhasePressureBoundary) :: LiquidPressure,GasPressure
    TYPE(DarcyFaceGeometry) :: PressureGeometry
    REAL(DP) :: PressureNormalK=0.0_DP
    ! Independent fixed exterior diffusion conditions. Unallocated means
    ! zero exchange for that phase, even at an advective pressure face.
    TYPE(CellChemistryResult), ALLOCATABLE :: LiquidDiffusionState,GasDiffusionState
    TYPE(DarcyFaceGeometry) :: DiffusionGeometry
  END TYPE

  PUBLIC :: CaptureLiquidBoundaryFeed,BuildGasBoundaryFeed,EvaluateMultiphaseBoundary
  PUBLIC :: BuildLiquidPressureBoundaryFeed,BuildGasPressureBoundaryFeed
CONTAINS

  PURE LOGICAL FUNCTION FiniteRange(a) RESULT(ok)
    REAL(DP), INTENT(IN) :: a(:)
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE(a))) RETURN
    ! Broad numerical safety bound; not a physical parameter constraint.
    IF (ANY(ABS(a)>1.0E90_DP)) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidFeed(feed,nc) RESULT(ok)
    TYPE(PhaseBoundaryFeed), INTENT(IN) :: feed
    INTEGER, INTENT(IN) :: nc
    ok=.FALSE.
    IF (.NOT.feed%Ready .OR. .NOT.ALLOCATED(feed%Component)) RETURN
    IF (SIZE(feed%Component)/=nc) RETURN
    IF (.NOT.FiniteRange(feed%Component)) RETURN
    IF (.NOT.FiniteRange([feed%EnthalpyDensity,feed%MassDensity,feed%GasMolarDensity])) RETURN
    IF (feed%MassDensity<=0.0_DP .OR. feed%GasMolarDensity<0.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE CaptureLiquidBoundaryFeed(state,feed,ierr)
    ! Use an initialized/speciated injection condition evaluated with the
    ! liquid EOS at the chosen supply pressure and temperature. The water
    ! mass correction and secondary-species totals are already included.
    TYPE(CellChemistryResult), INTENT(IN) :: state
    TYPE(PhaseBoundaryFeed), INTENT(OUT) :: feed
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=BoundaryInvalidInput
    IF (.NOT.state%Ready .OR. .NOT.ALLOCATED(state%Flow%LiquidComponent)) RETURN
    IF (.NOT.FiniteRange([state%Flow%GasSaturation,state%Energy%Liquid%EnthalpyDensity, &
         state%Flow%Liquid%Fluid%MassDensity])) RETURN
    IF (state%Flow%GasSaturation<0.0_DP .OR. state%Flow%GasSaturation>=1.0_DP) RETURN
    IF (state%Flow%Liquid%Fluid%MassDensity<=0.0_DP) RETURN
    IF (.NOT.FiniteRange(state%Flow%LiquidComponent)) RETURN
    IF (SIZE(state%Flow%LiquidComponent)<1) RETURN
    feed%Component=state%Flow%LiquidComponent
    feed%EnthalpyDensity=state%Energy%Liquid%EnthalpyDensity
    feed%MassDensity=state%Flow%Liquid%Fluid%MassDensity
    feed%Ready=.TRUE.
    ierr=BoundaryOK
  END SUBROUTINE

  SUBROUTINE BuildGasBoundaryFeed(data,pressurePa,temperatureK,y,feed,ierr,EOSOut)
    ! Gas species in the same order as data%GasStoich and data%GasMW.
    ! A pure gas (including exact zero fractions), or an arbitrary
    ! normalized mixture, may be injected independently of liquid equilibrium.
    ! Use the same EOS and caloric reference as the domain.
    TYPE(CellChemistryData), INTENT(IN) :: data
    REAL(DP), INTENT(IN) :: pressurePa,temperatureK,y(:)
    TYPE(PhaseBoundaryFeed), INTENT(OUT) :: feed
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(GasMixtureProperties), OPTIONAL, INTENT(OUT) :: EOSOut
    TYPE(GasMixtureProperties) :: eos
    TYPE(PhaseThermalProperties) :: thermal
    REAL(DP) :: lnPhi(SIZE(y)),fugacity(SIZE(y)),species(SIZE(y))
    INTEGER :: ng,nc
    INTEGER(I4B) :: status
    ierr=BoundaryInvalidInput
    ng=SIZE(y)
    IF (ng<1) RETURN
    IF (.NOT.ALLOCATED(data%GasStoich) .OR. .NOT.ALLOCATED(data%GasMW) .OR. &
        .NOT.ALLOCATED(data%GasEnthalpyRef) .OR. .NOT.ALLOCATED(data%GasCp) .OR. &
        .NOT.ALLOCATED(data%GasConductivity)) RETURN
    nc=SIZE(data%GasStoich,2)
    IF (nc<1 .OR. SIZE(data%GasStoich,1)/=ng) RETURN
    IF (data%WaterIndex<1 .OR. data%WaterIndex>nc) RETURN
    IF (.NOT.FiniteRange([pressurePa,temperatureK])) RETURN
    IF (.NOT.FiniteRange(y)) RETURN
    IF (.NOT.FiniteRange(RESHAPE(data%GasStoich,[ng*nc]))) RETURN
    IF (.NOT.ValidGasEOS(data)) RETURN
    CALL EvaluateGasMixtureEOS(data%GasEOSModel,pressurePa,temperatureK,y,data%GasMW, &
         eos,lnPhi,fugacity,species,status,PRData=data%GasPR)
    ierr=BoundaryKernelFailure
    IF (status/=GasEOSOK) RETURN
    CALL EvaluateGasThermalProperties(data%GasEOSModel,pressurePa,temperatureK,data%GasReferenceTemperature, &
         y,data%GasMW,data%GasEnthalpyRef,data%GasCp,data%GasConductivity,eos,thermal,status)
    IF (status/=ThermalPropertiesOK) RETURN
    IF (.NOT.FiniteRange(species)) RETURN
    feed%Component=MATMUL(TRANSPOSE(data%GasStoich),species)
    feed%EnthalpyDensity=thermal%EnthalpyDensity
    feed%MassDensity=eos%MassDensity
    feed%GasMolarDensity=eos%MolarDensity
    feed%Ready=.TRUE.
    IF (.NOT.ValidFeed(feed,nc)) THEN
      feed=PhaseBoundaryFeed()
      RETURN
    END IF
    IF (PRESENT(EOSOut)) EOSOut=eos
    ierr=BoundaryOK
  END SUBROUTINE

  SUBROUTINE BuildLiquidPressureBoundaryFeed(data,state,pressurePa,feed,donor,ierr)
    ! Freeze the named aqueous molalities and temperature. Evaluate liquid
    ! density, viscosity and enthalpy at the independently prescribed Pw.
    ! No gas phase or capillary constraint is imposed on this supply.
    TYPE(CellChemistryData), INTENT(IN) :: data
    TYPE(CellChemistryResult), INTENT(IN) :: state
    REAL(DP), INTENT(IN) :: pressurePa
    TYPE(PhaseBoundaryFeed), INTENT(OUT) :: feed
    TYPE(DarcyPhaseState), INTENT(OUT) :: donor
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LiquidPropertyPartials) :: fp
    TYPE(LiquidThermalPartials) :: tp
    TYPE(PhaseThermalProperties) :: thermal
    INTEGER(I4B) :: status
    donor=DarcyPhaseState()
    CALL CaptureLiquidBoundaryFeed(state,feed,ierr)
    IF (ierr/=BoundaryOK) RETURN
    CALL EvaluateLiquidThermalProperties(data%LiquidFlow,data%LiquidThermal,pressurePa, &
         state%Energy%TemperatureK,state%SaltMolality,donor%Fluid,fp,thermal,tp,status)
    ierr=BoundaryKernelFailure
    IF (status/=ThermalPropertiesOK) THEN
      feed=PhaseBoundaryFeed()
      RETURN
    END IF
    feed%Component=state%Flow%LiquidComponent*(donor%Fluid%MassDensity/state%Flow%Liquid%Fluid%MassDensity)
    feed%MassDensity=donor%Fluid%MassDensity
    feed%EnthalpyDensity=thermal%EnthalpyDensity
    donor%PressureAbsPa=pressurePa
    donor%RelativePermeability=1.0_DP ! pure liquid supply, independent of receiver saturation
    IF (.NOT.ValidFeed(feed,SIZE(feed%Component))) RETURN
    ierr=BoundaryOK
  END SUBROUTINE BuildLiquidPressureBoundaryFeed

  SUBROUTINE BuildGasPressureBoundaryFeed(data,pressurePa,temperatureK,y,feed,donor,ierr)
    ! Gas mixture, P and T independent of the liquid pressure/condition.
    TYPE(CellChemistryData), INTENT(IN) :: data
    REAL(DP), INTENT(IN) :: pressurePa,temperatureK,y(:)
    TYPE(PhaseBoundaryFeed), INTENT(OUT) :: feed
    TYPE(DarcyPhaseState), INTENT(OUT) :: donor
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(GasMixtureProperties) :: eos
    REAL(DP) :: mu(SIZE(y)),dmu(SIZE(y))
    INTEGER(I4B) :: status
    donor=DarcyPhaseState()
    CALL BuildGasBoundaryFeed(data,pressurePa,temperatureK,y,feed,ierr,EOSOut=eos)
    IF (ierr/=BoundaryOK) RETURN
    ierr=BoundaryKernelFailure
    IF (.NOT.ALLOCATED(data%GasViscosityRef) .OR. .NOT.ALLOCATED(data%GasViscosityExponent)) RETURN
    CALL EvaluatePureGasViscosities(temperatureK,data%GasReferenceTemperature,data%GasViscosityRef, &
         data%GasViscosityExponent,mu,dmu,status)
    IF (status/=FluidPropertiesOK) RETURN
    CALL EvaluateGasFlowProperties(data%GasEOSModel,pressurePa,eos,y,data%GasMW,mu,donor%Fluid,status)
    IF (status/=FluidPropertiesOK) RETURN
    donor%PressureAbsPa=pressurePa
    donor%RelativePermeability=1.0_DP ! mobile external gas, even for gas-free receiver
    ierr=BoundaryOK
  END SUBROUTINE BuildGasPressureBoundaryFeed

  SUBROUTINE AddPressurePhase(b,control,feed,c,isGas,buildJacobian,rate,power,dRate,dPower,ierr)
    ! Darcy convention is owner -> exterior; reverse sign exactly once
    ! for the boundary kernel's integrated INWARD convention. Exterior
    ! is at the face, with zero exterior half-distance. No ghost row.
    TYPE(PrescribedMultiphaseBoundary), INTENT(IN) :: b
    TYPE(PhasePressureBoundary), INTENT(IN) :: control
    TYPE(PhaseBoundaryFeed), INTENT(IN) :: feed
    TYPE(CellChemistryResult), INTENT(IN) :: c
    LOGICAL, INTENT(IN) :: isGas,buildJacobian
    REAL(DP), INTENT(INOUT) :: rate(:),power,dRate(:,:),dPower(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(DarcyPhaseState) :: owner,ext
    TYPE(DarcyPhaseDifferential) :: dc,zero
    TYPE(FaceTransmissibility) :: trans
    TYPE(PhaseDarcyFlux) :: flux
    TYPE(PhaseDarcyFluxDifferential) :: df
    REAL(DP) :: component(SIZE(rate)),h,dcmp(SIZE(rate)),dh
    INTEGER :: j,nc,neq
    INTEGER(I4B) :: status

    ierr=BoundaryInvalidInput
    nc=SIZE(rate)
    neq=SIZE(dPower)
    IF (.NOT.FiniteRange([control%PressurePa,b%PressureNormalK])) RETURN
    IF (control%PressurePa<=0.0_DP .OR. b%PressureNormalK<0.0_DP) RETURN
    IF (b%PressureGeometry%Area<=0.0_DP .OR. b%PressureGeometry%LeftDistance<=0.0_DP .OR. &
         b%PressureGeometry%RightDistance/=0.0_DP) RETURN
    IF (isGas) THEN
      owner=c%Flow%Gas
      component=c%Flow%GasComponent
      h=c%Energy%Gas%EnthalpyDensity
    ELSE
      owner=c%Flow%Liquid
      component=c%Flow%LiquidComponent
      h=c%Energy%Liquid%EnthalpyDensity
    END IF
    IF (control%OutflowOnly) THEN
      ! No feed required. Exterior density is immaterial at d_R=0.
      ! Zero exterior mobility acts as a one-way valve, not a forced
      ! extraction rate: closed on reverse drive or absent donor phase.
      IF (feed%Ready) RETURN
      ext=owner
      ext%PressureAbsPa=control%PressurePa
      ext%RelativePermeability=0.0_DP
    ELSE
      IF (.NOT.ValidFeed(feed,nc)) RETURN
      IF (isGas .AND. feed%GasMolarDensity<=0.0_DP) RETURN
      ext=control%Donor
      IF (ext%PressureAbsPa/=control%PressurePa .OR. ext%RelativePermeability/=1.0_DP) RETURN
      IF (ext%Fluid%MassDensity/=feed%MassDensity) RETURN
    END IF
    ierr=BoundaryKernelFailure
    CALL ComputeFaceTransmissibility(b%PressureGeometry,b%PressureNormalK,b%PressureNormalK,trans,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseDarcyFlux(b%PressureGeometry,trans,owner,ext,flux,status)
    IF (status/=MultiphaseFluxOK) RETURN
    IF (.NOT.trans%IsOpen) THEN
      ierr=BoundaryOK
      RETURN
    END IF
    IF (control%OutflowOnly .AND. flux%DrivingPressurePa<0.0_DP) THEN
      ierr=BoundaryOK
      RETURN
    END IF
    IF (flux%UpstreamSide==FluxUpstreamRight) THEN
      component=feed%Component
      h=feed%EnthalpyDensity
    END IF
    rate=rate-flux%VolumeRate*component
    power=power-flux%VolumeRate*h
    IF (buildJacobian) THEN
      zero=DarcyPhaseDifferential()
      DO j=1,neq
        IF (isGas) THEN
          dc=c%Direction(j)%dGas
        ELSE
          dc=c%Direction(j)%dLiquid
        END IF
        CALL EvaluatePhaseDarcyFluxDifferential(b%PressureGeometry,trans,owner,ext,0.0_DP,0.0_DP, &
             dc,zero,flux,df,status)
        IF (status/=MultiphaseFluxOK) RETURN
        dcmp=0.0_DP
        dh=0.0_DP
        IF (flux%UpstreamSide==FluxUpstreamLeft) THEN
          IF (isGas) THEN
            IF (.NOT.ALLOCATED(c%Direction(j)%dGasComponent)) RETURN
            IF (SIZE(c%Direction(j)%dGasComponent)/=nc) RETURN
            dcmp=c%Direction(j)%dGasComponent
            dh=c%EnergyDirection(j)%Gas%dEnthalpyDensity
          ELSE
            IF (.NOT.ALLOCATED(c%Direction(j)%dLiquidComponent)) RETURN
            IF (SIZE(c%Direction(j)%dLiquidComponent)/=nc) RETURN
            dcmp=c%Direction(j)%dLiquidComponent
            dh=c%EnergyDirection(j)%Liquid%dEnthalpyDensity
          END IF
        END IF
        dRate(:,j)=dRate(:,j)-df%dVolumeRate*component-flux%VolumeRate*dcmp
        dPower(j)=dPower(j)-df%dVolumeRate*h-flux%VolumeRate*dh
      END DO
    END IF
    ierr=BoundaryOK
  END SUBROUTINE AddPressurePhase

  SUBROUTINE AddDiffusivePhase(b,c,exterior,isGas,data,opt,buildJacobian,rate,power,dRate,dPower,ierr, &
       liquidHRef,liquidCp,liquidTRef)
    ! The fixed exterior is located at the physical face (d_R=0).
    ! Only the interior half-cell resistance contributes. No flow
    ! pressure, relative permeability or advective feed is implied.
    ! Use the same simplified or species-resolved diffusion mode as
    ! interior assembly. Convert outward molecular rates to inward
    ! sources once. The gas phase must be continuous at the owner.
    TYPE(PrescribedMultiphaseBoundary), INTENT(IN) :: b
    TYPE(CellChemistryResult), INTENT(IN) :: c,exterior
    LOGICAL, INTENT(IN) :: isGas,buildJacobian
    TYPE(CellChemistryData), INTENT(IN) :: data
    TYPE(SpeciesDiffusionOptions), INTENT(IN) :: opt
    REAL(DP), INTENT(INOUT) :: rate(:),power,dRate(:,:),dPower(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), OPTIONAL, INTENT(IN) :: liquidHRef(:),liquidCp(:),liquidTRef
    TYPE(SpeciesDiffusionOptions) :: localOpt
    TYPE(SpeciesDiffusionFace) :: f
    TYPE(BulkDiffusionProperties) :: mq
    REAL(DP) :: v(SIZE(rate)),heat,dv(SIZE(rate)),dh,areaOverDistance,sat,basis,molecular,disp, &
         dS,dBasis,dMolecular,dDisp,dBulk,conductance,dConductance,tface
    REAL(DP), ALLOCATABLE :: left(:),right(:),delta(:),jmol(:),dj(:),dleft(:),enth(:),cp(:)
    INTEGER :: j,nc,neq,n
    INTEGER(I4B) :: status

    ierr=BoundaryInvalidInput
    nc=SIZE(rate)
    neq=SIZE(dPower)
    IF (.NOT.exterior%Ready) RETURN
    IF (.NOT.FiniteRange([b%DiffusionGeometry%Area,b%DiffusionGeometry%LeftDistance, &
         b%DiffusionGeometry%RightDistance])) RETURN
    IF (b%DiffusionGeometry%Area<=0.0_DP .OR. b%DiffusionGeometry%LeftDistance<=0.0_DP .OR. &
         b%DiffusionGeometry%RightDistance/=0.0_DP) RETURN
    IF (isGas) THEN
      IF (exterior%Flow%GasSaturation<=0.0_DP) RETURN
      IF (c%Flow%GasSaturation<=0.0_DP) THEN
        ierr=BoundaryOK
        RETURN
      END IF
    ELSE
      IF (exterior%Flow%GasSaturation>=1.0_DP) RETURN
      IF (c%Flow%GasSaturation>=1.0_DP) THEN
        ierr=BoundaryOK
        RETURN
      END IF
    END IF

    localOpt=opt
    localOpt%UseAqueous=opt%UseAqueous .AND. .NOT.isGas
    localOpt%UseGas=opt%UseGas .AND. isGas
    IF (localOpt%UseAqueous .OR. localOpt%UseGas) THEN
      ierr=BoundaryKernelFailure
      CALL PrepareSpeciesDiffusionFace(localOpt,data,b%DiffusionGeometry,c,exterior,f,v,heat,status)
      IF (status/=SpeciesDiffusionOK) RETURN
      rate=rate-v
      power=power-heat
      IF (buildJacobian) THEN
        DO j=1,neq
          CALL SpeciesDiffusionFaceDirection(localOpt,data,c,exterior,f,j,0,dv,dh,status)
          IF (status/=SpeciesDiffusionOK) RETURN
          dRate(:,j)=dRate(:,j)-dv
          dPower(j)=dPower(j)-dh
        END DO
      END IF
      ierr=BoundaryOK
      RETURN
    END IF

    ! Simplified domain model: liquid components on solvent-fixed
    ! molality coordinate (no primary solvent Fick diffusion), gas
    ! molecular species on mole fraction. Gas molar sum is zero.
    ! Include any explicitly supplied normal dispersion as in the
    ! internal face kernel; no additional dispersion correlation here.
    IF (isGas) THEN
      IF (.NOT.ALLOCATED(c%Flow%GasMoleFraction) .OR. .NOT.ALLOCATED(exterior%Flow%GasMoleFraction)) RETURN
      IF (.NOT.ALLOCATED(data%GasStoich) .OR. .NOT.ALLOCATED(data%GasEnthalpyRef) .OR. &
          .NOT.ALLOCATED(data%GasCp)) RETURN
      n=SIZE(c%Flow%GasMoleFraction)
      IF (SIZE(exterior%Flow%GasMoleFraction)/=n .OR. ANY(SHAPE(data%GasStoich)/=[n,nc]) .OR. &
           SIZE(data%GasEnthalpyRef)/=n .OR. SIZE(data%GasCp)/=n) RETURN
      left=c%Flow%GasMoleFraction
      right=exterior%Flow%GasMoleFraction
      sat=c%Flow%GasSaturation
      basis=c%Flow%GasMolarDensity
      molecular=c%Flow%MolecularGas
      disp=c%Flow%DispersionGas
      tface=0.5_DP*(c%Energy%TemperatureK+exterior%Energy%TemperatureK)
      cp=data%GasCp
      enth=data%GasEnthalpyRef+cp*(tface-data%GasReferenceTemperature)
    ELSE
      IF (.NOT.ALLOCATED(c%Flow%LiquidDiffusionCoordinate) .OR. &
          .NOT.ALLOCATED(exterior%Flow%LiquidDiffusionCoordinate)) RETURN
      n=nc
      IF (SIZE(c%Flow%LiquidDiffusionCoordinate)/=n .OR. SIZE(exterior%Flow%LiquidDiffusionCoordinate)/=n) RETURN
      left=c%Flow%LiquidDiffusionCoordinate
      right=exterior%Flow%LiquidDiffusionCoordinate
      sat=1.0_DP-c%Flow%GasSaturation
      basis=c%Flow%WaterBasis
      molecular=c%Flow%MolecularLiquid
      disp=c%Flow%DispersionLiquid
      ALLOCATE(enth(n),cp(n))
      enth=0.0_DP
      cp=0.0_DP
      ! Match the existing scalar liquid model: no separate diffusive
      ! enthalpy unless a consistent component enthalpy table is supplied.
      IF (PRESENT(liquidHRef) .NEQV. PRESENT(liquidCp)) RETURN
      IF (PRESENT(liquidHRef)) THEN
        IF (.NOT.PRESENT(liquidTRef)) RETURN
        IF (SIZE(liquidHRef)/=n .OR. SIZE(liquidCp)/=n .OR. liquidTRef<=0.0_DP) RETURN
        tface=0.5_DP*(c%Energy%TemperatureK+exterior%Energy%TemperatureK)
        cp=liquidCp
        enth=liquidHRef+cp*(tface-liquidTRef)
      END IF
    END IF
    IF (.NOT.FiniteRange(left) .OR. .NOT.FiniteRange(right) .OR. .NOT.FiniteRange(enth) .OR. &
        .NOT.FiniteRange(cp) .OR. .NOT.FiniteRange([basis,molecular,disp])) RETURN
    IF (basis<=0.0_DP .OR. molecular<0.0_DP .OR. disp<0.0_DP) RETURN
    ierr=BoundaryKernelFailure
    CALL EvaluateMillingtonQuirk(c%Flow%Porosity,sat,molecular,mq,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    areaOverDistance=b%DiffusionGeometry%Area/b%DiffusionGeometry%LeftDistance
    conductance=areaOverDistance*basis*(mq%Coefficient+disp)
    delta=right-left
    jmol=conductance*delta ! INWARD mol/s
    IF (isGas) THEN
      rate=rate+MATMUL(jmol,data%GasStoich)
    ELSE
      rate=rate+jmol
    END IF
    power=power+DOT_PRODUCT(jmol,enth)
    IF (buildJacobian) THEN
      IF (.NOT.ALLOCATED(c%Direction) .OR. .NOT.ALLOCATED(c%EnergyDirection)) RETURN
      IF (SIZE(c%Direction)/=neq .OR. SIZE(c%EnergyDirection)/=neq) RETURN
      DO j=1,neq
        ASSOCIATE(d=>c%Direction(j))
          IF (isGas) THEN
            dS=d%dGasSaturation
            dBasis=d%dGasMolarDensity
            dMolecular=d%dMolecularGas
            dDisp=d%dDispersionGas
            dleft=d%dGasMoleFraction
          ELSE
            dS=-d%dGasSaturation
            dBasis=d%dWaterBasis
            dMolecular=d%dMolecularLiquid
            dDisp=d%dDispersionLiquid
            dleft=d%dLiquidDiffusionCoordinate
          END IF
          dBulk=mq%dCoefficient_dPorosity*d%dPorosity+mq%dCoefficient_dSaturation*dS+ &
               mq%dCoefficient_dMolecular*dMolecular+dDisp
          dConductance=areaOverDistance*(basis*dBulk+(mq%Coefficient+disp)*dBasis)
          dj=dConductance*delta-conductance*dleft
          IF (isGas) THEN
            dRate(:,j)=dRate(:,j)+MATMUL(dj,data%GasStoich)
          ELSE
            dRate(:,j)=dRate(:,j)+dj
          END IF
          dPower(j)=dPower(j)+DOT_PRODUCT(dj,enth)+ &
               0.5_DP*c%EnergyDirection(j)%dTemperatureK*DOT_PRODUCT(jmol,cp)
        END ASSOCIATE
      END DO
    END IF
    ierr=BoundaryOK
  END SUBROUTINE AddDiffusivePhase

  SUBROUTINE EvaluateMultiphaseBoundary(b,c,buildJacobian,rate,power,dRate,dPower,ierr, &
       material,speciesOpt,liquidHRef,liquidCp,liquidTRef)
    TYPE(PrescribedMultiphaseBoundary), INTENT(IN) :: b
    TYPE(CellChemistryResult), INTENT(IN) :: c
    LOGICAL, INTENT(IN) :: buildJacobian
    REAL(DP), INTENT(OUT) :: rate(:),power,dRate(:,:),dPower(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryData), OPTIONAL, INTENT(IN) :: material
    TYPE(SpeciesDiffusionOptions), OPTIONAL, INTENT(IN) :: speciesOpt
    REAL(DP), OPTIONAL, INTENT(IN) :: liquidHRef(:),liquidCp(:),liquidTRef
    TYPE(SpeciesDiffusionOptions) :: options
    INTEGER :: nc,neq,j
    INTEGER(I4B) :: status
    REAL(DP) :: deltaT,liquid(SIZE(rate)),gas(SIZE(rate)),hLiquid,hGas
    rate=0.0_DP
    power=0.0_DP
    dRate=0.0_DP
    dPower=0.0_DP
    ierr=BoundaryInvalidInput
    IF (.NOT.c%Ready) RETURN
    nc=c%Layout%Isothermal%nComponent
    neq=c%Layout%nEquation
    IF (nc<1 .OR. neq<nc .OR. SIZE(rate)/=nc .OR. SIZE(dPower)/=neq .OR. &
        ANY(SHAPE(dRate)/=[nc,neq])) RETURN
    IF (.NOT.FiniteRange([b%LiquidRate,b%GasRate,b%HeatPower,b%TemperatureK,b%AreaOverDistance])) RETURN
    IF (.NOT.FiniteRange([b%LiquidPressure%PressurePa,b%GasPressure%PressurePa])) RETURN
    IF (MIN(b%LiquidPressure%PressurePa,b%GasPressure%PressurePa)<0.0_DP) RETURN
    IF (b%LiquidPressure%PressurePa>0.0_DP .AND. b%LiquidRate/=0.0_DP) RETURN
    IF (b%GasPressure%PressurePa>0.0_DP .AND. b%GasRate/=0.0_DP) RETURN
    IF (b%LiquidPressure%OutflowOnly .AND. b%LiquidPressure%PressurePa==0.0_DP) RETURN
    IF (b%GasPressure%OutflowOnly .AND. b%GasPressure%PressurePa==0.0_DP) RETURN
    IF (b%FixedTemperature) THEN
      IF (b%TemperatureK<=0.0_DP .OR. b%AreaOverDistance<=0.0_DP .OR. b%HeatPower/=0.0_DP) RETURN
    ELSE
      ! No unused/ambiguous temperature-wall parameters.
      IF (b%TemperatureK/=0.0_DP .OR. b%AreaOverDistance/=0.0_DP) RETURN
    END IF
    IF (b%LiquidRate>0.0_DP) THEN
      IF (.NOT.ValidFeed(b%LiquidFeed,nc)) RETURN
    END IF
    IF (b%GasRate>0.0_DP) THEN
      IF (.NOT.ValidFeed(b%GasFeed,nc)) RETURN
      IF (b%GasFeed%GasMolarDensity<=0.0_DP) RETURN
    END IF
    ! A specified extraction cannot remove a phase that is absent or
    ! immobile. Reject the trial, rather than silently clip its mass rate.
    ierr=BoundaryUnavailablePhase
    IF (b%GasRate<0.0_DP) THEN
      IF (c%Flow%GasSaturation<=0.0_DP .OR. c%Flow%Gas%RelativePermeability<=0.0_DP) RETURN
    END IF
    IF (b%LiquidRate<0.0_DP) THEN
      IF (c%Flow%GasSaturation>=1.0_DP .OR. c%Flow%Liquid%RelativePermeability<=0.0_DP) RETURN
    END IF
    ierr=BoundaryInvalidInput
    IF (.NOT.ALLOCATED(c%Flow%LiquidComponent) .OR. .NOT.ALLOCATED(c%Flow%GasComponent)) RETURN
    IF (SIZE(c%Flow%LiquidComponent)/=nc .OR. SIZE(c%Flow%GasComponent)/=nc) RETURN
    IF (.NOT.FiniteRange(c%Flow%LiquidComponent) .OR. .NOT.FiniteRange(c%Flow%GasComponent)) RETURN
    IF (.NOT.FiniteRange([c%Energy%Liquid%EnthalpyDensity,c%Energy%Gas%EnthalpyDensity, &
         c%Energy%TemperatureK,c%Energy%NormalBulkConductivity])) RETURN
    liquid=c%Flow%LiquidComponent
    gas=c%Flow%GasComponent
    hLiquid=c%Energy%Liquid%EnthalpyDensity
    hGas=c%Energy%Gas%EnthalpyDensity
    IF (b%LiquidRate>0.0_DP) THEN
      liquid=b%LiquidFeed%Component
      hLiquid=b%LiquidFeed%EnthalpyDensity
    END IF
    IF (b%GasRate>0.0_DP) THEN
      gas=b%GasFeed%Component
      hGas=b%GasFeed%EnthalpyDensity
    END IF
    rate=b%LiquidRate*liquid+b%GasRate*gas
    power=b%LiquidRate*hLiquid+b%GasRate*hGas+b%HeatPower
    deltaT=0.0_DP
    IF (b%FixedTemperature) THEN
      deltaT=b%TemperatureK-c%Energy%TemperatureK
      power=power+b%AreaOverDistance*c%Energy%NormalBulkConductivity*deltaT
    END IF
    IF (buildJacobian) THEN
      IF (.NOT.ALLOCATED(c%Direction) .OR. .NOT.ALLOCATED(c%EnergyDirection)) RETURN
      IF (SIZE(c%Direction)/=neq .OR. SIZE(c%EnergyDirection)/=neq) RETURN
      DO j=1,neq
        ASSOCIATE(d=>c%Direction(j),e=>c%EnergyDirection(j))
          IF (b%LiquidRate<0.0_DP) THEN
            IF (.NOT.ALLOCATED(d%dLiquidComponent)) RETURN
            IF (SIZE(d%dLiquidComponent)/=nc) RETURN
            IF (.NOT.FiniteRange(d%dLiquidComponent) .OR. .NOT.FiniteRange([e%Liquid%dEnthalpyDensity])) RETURN
            dRate(:,j)=dRate(:,j)+b%LiquidRate*d%dLiquidComponent
            dPower(j)=dPower(j)+b%LiquidRate*e%Liquid%dEnthalpyDensity
          END IF
          IF (b%GasRate<0.0_DP) THEN
            IF (.NOT.ALLOCATED(d%dGasComponent)) RETURN
            IF (SIZE(d%dGasComponent)/=nc) RETURN
            IF (.NOT.FiniteRange(d%dGasComponent) .OR. .NOT.FiniteRange([e%Gas%dEnthalpyDensity])) RETURN
            dRate(:,j)=dRate(:,j)+b%GasRate*d%dGasComponent
            dPower(j)=dPower(j)+b%GasRate*e%Gas%dEnthalpyDensity
          END IF
          IF (b%FixedTemperature) THEN
            IF (.NOT.FiniteRange([e%dNormalBulkConductivity,e%dTemperatureK])) RETURN
            dPower(j)=dPower(j)+b%AreaOverDistance*(e%dNormalBulkConductivity*deltaT- &
                 c%Energy%NormalBulkConductivity*e%dTemperatureK)
          END IF
        END ASSOCIATE
      END DO
    END IF
    IF (b%LiquidPressure%PressurePa>0.0_DP) THEN
      CALL AddPressurePhase(b,b%LiquidPressure,b%LiquidFeed,c,.FALSE.,buildJacobian,rate,power,dRate,dPower,status)
      IF (status/=BoundaryOK) THEN
        ierr=status
        RETURN
      END IF
    END IF
    IF (b%GasPressure%PressurePa>0.0_DP) THEN
      CALL AddPressurePhase(b,b%GasPressure,b%GasFeed,c,.TRUE.,buildJacobian,rate,power,dRate,dPower,status)
      IF (status/=BoundaryOK) THEN
        ierr=status
        RETURN
      END IF
    END IF
    IF (ALLOCATED(b%LiquidDiffusionState) .OR. ALLOCATED(b%GasDiffusionState)) THEN
      IF (.NOT.PRESENT(material)) RETURN
      IF (PRESENT(speciesOpt)) options=speciesOpt
      IF (ALLOCATED(b%LiquidDiffusionState)) THEN
        CALL AddDiffusivePhase(b,c,b%LiquidDiffusionState,.FALSE.,material,options,buildJacobian, &
             rate,power,dRate,dPower,status,liquidHRef,liquidCp,liquidTRef)
        IF (status/=BoundaryOK) THEN
          ierr=status
          RETURN
        END IF
      END IF
      IF (ALLOCATED(b%GasDiffusionState)) THEN
        CALL AddDiffusivePhase(b,c,b%GasDiffusionState,.TRUE.,material,options,buildJacobian, &
             rate,power,dRate,dPower,status)
        IF (status/=BoundaryOK) THEN
          ierr=status
          RETURN
        END IF
      END IF
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE(rate)) .OR. .NOT.IEEE_IS_FINITE(power) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dRate)) .OR. .NOT.ALL(IEEE_IS_FINITE(dPower))) RETURN
    ierr=BoundaryOK
  END SUBROUTINE
END MODULE MultiphaseBoundaryConditions
