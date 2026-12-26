MODULE MultiphaseBoundaryConditions
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult
  USE GasMixtureEOS, ONLY: GasMixtureProperties,GasEOSIdeal,GasEOSOK,EvaluateGasMixtureEOS
  USE ThermalProperties, ONLY: PhaseThermalProperties,ThermalPropertiesOK,EvaluateGasThermalProperties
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
  ! Existing pressure reservoir faces are separate; do not also impose a
  ! rate or a second conductive BC on the same physical face.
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

  TYPE, PUBLIC :: PrescribedMultiphaseBoundary
    REAL(DP) :: LiquidRate=0.0_DP,GasRate=0.0_DP ! m3/s
    TYPE(PhaseBoundaryFeed) :: LiquidFeed,GasFeed
    REAL(DP) :: HeatPower=0.0_DP ! W into cell, separate from advective energy
    LOGICAL :: FixedTemperature=.FALSE.
    REAL(DP) :: TemperatureK=0.0_DP
    REAL(DP) :: AreaOverDistance=0.0_DP ! m2/m; distance from cell center to wall
  END TYPE

  PUBLIC :: CaptureLiquidBoundaryFeed,BuildGasBoundaryFeed,EvaluateMultiphaseBoundary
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

  SUBROUTINE BuildGasBoundaryFeed(data,pressurePa,temperatureK,y,feed,ierr)
    ! Gas species in the same order as data%GasStoich and data%GasMW.
    ! A pure gas (including exact zero fractions), or an arbitrary
    ! normalized mixture, may be injected independently of liquid equilibrium.
    ! The ideal EOS and caloric EOS are the same as the domain for now.
    TYPE(CellChemistryData), INTENT(IN) :: data
    REAL(DP), INTENT(IN) :: pressurePa,temperatureK,y(:)
    TYPE(PhaseBoundaryFeed), INTENT(OUT) :: feed
    INTEGER(I4B), INTENT(OUT) :: ierr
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
    CALL EvaluateGasMixtureEOS(GasEOSIdeal,pressurePa,temperatureK,y,data%GasMW, &
         eos,lnPhi,fugacity,species,status)
    ierr=BoundaryKernelFailure
    IF (status/=GasEOSOK) RETURN
    CALL EvaluateGasThermalProperties(GasEOSIdeal,pressurePa,temperatureK,data%GasReferenceTemperature, &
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
    ierr=BoundaryOK
  END SUBROUTINE

  SUBROUTINE EvaluateMultiphaseBoundary(b,c,buildJacobian,rate,power,dRate,dPower,ierr)
    TYPE(PrescribedMultiphaseBoundary), INTENT(IN) :: b
    TYPE(CellChemistryResult), INTENT(IN) :: c
    LOGICAL, INTENT(IN) :: buildJacobian
    REAL(DP), INTENT(OUT) :: rate(:),power,dRate(:,:),dPower(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,neq,j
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
    IF (.NOT.ALL(IEEE_IS_FINITE(rate)) .OR. .NOT.IEEE_IS_FINITE(power) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dRate)) .OR. .NOT.ALL(IEEE_IS_FINITE(dPower))) RETURN
    ierr=BoundaryOK
  END SUBROUTINE
END MODULE MultiphaseBoundaryConditions
