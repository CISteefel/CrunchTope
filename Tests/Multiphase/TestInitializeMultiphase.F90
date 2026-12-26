PROGRAM TestInitializeMultiphase
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson,ActivityUnity
  USE InitializeMultiphaseChemistry
  USE InitializeMultiphase
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2
  TYPE(CellChemistryData) :: a,neutral
  TYPE(CellChemistryResult) :: c,reference
  TYPE(MultiphaseConditionSeed) :: seed,mixed,constrained,chargeSeed,neutralSeed
  TYPE(MultiphaseConditionSeed) :: seeds(2),boundary(1)
  TYPE(InitialChemistryOptions) :: options
  TYPE(InitialChemistryDiagnostic) :: d
  TYPE(InitialGridDiagnostic) :: gd
  TYPE(MultiphaseGrid) :: g
  TYPE(MultiphaseInitialState) :: state,backup
  REAL(DP) :: x(neq),y(neq),saved(neq),boundarySaved(neq)
  REAL(DP) :: targetMineral,charge
  INTEGER(I4B) :: ierr
  INTEGER :: i,o

  ! Manufactured database and reference coefficients; only for testing.
  ! Components H+, H2O, CO2(aq), O2(aq); secondary HCO3-, CO3--.
  ! Gas species CO2, H2O vapor, trace O2. Water slot intentionally not 1.
  a%WaterIndex=iw
  a%ActivityModel=ActivityHelgeson
  a%UseEquilibriumFit=.FALSE.
  a%UseDHFit=.FALSE.
  a%AqStoich=TRANSPOSE(RESHAPE([-1.0_DP,1.0_DP,1.0_DP,0.0_DP, &
                               -2.0_DP,1.0_DP,1.0_DP,0.0_DP],[nc,ns]))
  a%GasStoich=TRANSPOSE(RESHAPE([0.0_DP,0.0_DP,1.0_DP,0.0_DP, &
                                0.0_DP,1.0_DP,0.0_DP,0.0_DP, &
                                0.0_DP,0.0_DP,0.0_DP,1.0_DP],[nc,ng]))
  a%AqLog10K=[4.5_DP,8.0_DP]
  a%GasLog10K=[-1.3_DP,0.5_DP,0.5_DP]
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
  a%GasMW=[0.0440095_DP,0.01801528_DP,0.0319988_DP]
  a%GasViscosityRef=[1.48E-5_DP,1.0E-5_DP,2.05E-5_DP]
  a%GasViscosityExponent=[0.8_DP,0.7_DP,0.7_DP]
  a%GasEnthalpyRef=[0.0_DP,44000.0_DP,0.0_DP]
  a%GasCp=[37.0_DP,34.0_DP,29.0_DP]
  a%GasConductivity=[0.018_DP,0.025_DP,0.027_DP]
  a%Porosity=0.27_DP
  a%NormalPermeability=1.0E-13_DP
  a%MolecularLiquid=1.0E-9_DP
  a%MolecularGas=2.0E-5_DP
  a%Capillary%ResidualLiquidSaturation=0.08_DP
  a%Capillary%AlphaPerPa=1.0E-4_DP
  a%Capillary%VanGenuchtenN=1.7_DP
  a%LiquidFlow%MassDensity=999.0_DP
  a%LiquidFlow%DynamicViscosity=9.0E-4_DP
  a%LiquidFlow%IsothermalCompressibility=4.5E-10_DP
  a%LiquidFlow%ThermalExpansion=2.8E-4_DP
  a%LiquidFlow%DensityLogMolalitySlope=0.02_DP
  a%LiquidFlow%ViscosityLogPressureSlope=1.0E-9_DP
  a%LiquidFlow%ViscosityLogTemperatureSlope=-0.015_DP
  a%LiquidFlow%ViscosityLogMolalitySlope=0.12_DP
  a%LiquidThermal%HeatCapacityJkgK=4180.0_DP
  a%LiquidThermal%EnthalpyMolalitySlope=120.0_DP
  a%LiquidThermal%ConductivityWmK=0.6_DP
  a%RockThermal%DensityKgM3=2680.0_DP
  a%RockThermal%HeatCapacityJkgK=850.0_DP
  a%RockThermal%ConductivityWmK=2.5_DP


  CALL MakeLegacyConditionSeed([-6.0_DP,LOG(55.5_DP),-3.0_DP,-5.0_DP], &
       2.0_DP,60.0_DP,1.0_DP,0.12_DP,0.96_DP,seed,ierr)
  CALL require(ierr==InitChemistryOK,'legacy conversion')
  CALL require(seed%LiquidPressurePa==2.0E5_DP .AND. seed%GasSaturation==0.0_DP,'SI pressure and saturation')
  CALL close([seed%TemperatureK],[333.15_DP],'Celsius to Kelvin')
  x=0.0_DP
  CALL InitializeCellCondition(a,seed,options,x,d,ierr)
  CALL testInit('gas-free initialization')
  CALL evaluate(a,x,reference)
  CALL require(.NOT.reference%Phase%HasGas .AND. reference%Phase%LogPressureGap>0.0_DP,'stable gas-free')
  CALL require(MAXVAL(ABS(reference%Closure%Residual))<=options%Tolerance,'closed chemistry')
  CALL close(x([1,3,4]),seed%LnPrimaryMolality([1,3,4]),'fixed primary logs')
  CALL close(reference%MobileInventory,a%Porosity*reference%Flow%LiquidComponent,'no virtual gas inventory')
  CALL close(reference%LnPrimaryActivity(iw:iw),x(nc+2:nc+2),'log water activity')
  WRITE(*,'(A,I0,A,ES12.4)') 'Gas-free closure iterations: ',d%Iterations,', residual: ',d%ScaledResidual

  ! Re-solve original chemical constraints rather than silently
  ! changing them if the old speciation was not fully consistent.
  constrained=seed
  constrained%LnPrimaryMolality([1,3,4])=seed%LnPrimaryMolality([1,3,4])+[0.3_DP,-0.4_DP,0.5_DP]
  ALLOCATE(constrained%Constraint(nc))
  constrained%Constraint(iw)%Kind=InitWaterSlot
  constrained%Constraint(1)%Kind=InitFixedLogActivity
  constrained%Constraint(1)%Target=reference%LnPrimaryActivity(1)
  constrained%Constraint(3)%Kind=InitAqueousTotal
  constrained%Constraint(3)%Target=reference%ComponentMolality(3)
  constrained%Constraint(3)%Scale=ABS(reference%ComponentMolality(3))
  constrained%Constraint(4)%Kind=InitGasLogFugacity
  constrained%Constraint(4)%GasIndex=3
  constrained%Constraint(4)%Target=reference%LnEquilibriumFugacity(3)
  y=0.0_DP
  CALL InitializeCellCondition(a,constrained,options,y,d,ierr)
  CALL testInit('activity, aqueous total and gas fugacity constraints')
  CALL close(y,x,'mixed chemical constraints recover original state')
  constrained%Constraint(1)%Kind=InitMineralEquilibrium
  constrained%Constraint(1)%MineralStoich=[1.0_DP,-0.5_DP,0.0_DP,0.0_DP]
  targetMineral=DOT_PRODUCT(constrained%Constraint(1)%MineralStoich,reference%LnPrimaryActivity)
  constrained%Constraint(1)%Target=targetMineral
  CALL InitializeCellCondition(a,constrained,options,y,d,ierr)
  CALL testInit('mineral equilibrium')
  CALL close(y,x,'mineral equilibrium recovers original state')
  chargeSeed=seed
  ALLOCATE(chargeSeed%Constraint(nc))
  chargeSeed%Constraint(iw)%Kind=InitWaterSlot
  chargeSeed%Constraint(1)%Kind=InitChargeBalance
  chargeSeed%Constraint(1)%Target=0.0_DP
  chargeSeed%Constraint(1)%Scale=0.01_DP
  chargeSeed%Constraint(3)%Target=seed%LnPrimaryMolality(3)
  chargeSeed%Constraint(4)%Target=seed%LnPrimaryMolality(4)
  CALL InitializeCellCondition(a,chargeSeed,options,y,d,ierr)
  CALL testInit('aqueous charge balance')
  CALL evaluate(a,y,c)
  charge=DOT_PRODUCT(a%Charge,c%SpeciesMolality)
  CALL require(ABS(charge)<=options%Tolerance*0.01_DP,'zero net aqueous charge')
  CALL close(y(3:4),x(3:4),'fixed non-charge primary logs')

  ! Explicit two-phase initialization, not a change of bulk inventory
  ! in a closed time step. Keep the same aqueous chemical constraints.
  mixed=seed
  mixed%GasSaturation=0.2_DP
  mixed%PressureFromBubble=.TRUE.
  CALL InitializeCellCondition(a,mixed,options,y,d,ierr)
  CALL testInit('two-phase bubble-pressure initialization')
  CALL evaluate(a,y,c)
  CALL require(c%Phase%HasGas .AND. ABS(c%Phase%LogPressureGap)<=options%PhaseTolerance,'two-phase equilibrium')
  CALL require(ABS(SUM(c%Flow%GasMoleFraction)-1.0_DP)<1.0E-13_DP,'gas composition sum')
  CALL require(ALL(c%Flow%GasMoleFraction>0.0_DP),'mixed gases')
  CALL close([c%Flow%Gas%PressureAbsPa],[1.0E5_DP*EXP(c%Phase%LnBubblePressureRatio)],'gas bubble pressure')
  CALL close([y(iw)],[c%Flow%Gas%PressureAbsPa-c%CapillaryPressurePa],'liquid pressure')
  CALL close(c%Flow%LiquidDiffusionCoordinate,reference%Flow%LiquidDiffusionCoordinate,'unchanged aqueous component molality')
  CALL close(c%MobileInventory,a%Porosity*((1.0_DP-y(nc+3))*c%Flow%LiquidComponent+ &
      y(nc+3)*c%Flow%GasComponent),'two-phase component inventory')
  WRITE(*,'(A,F12.4,A,F12.4)') 'Equilibrated two-phase pressures (Pa): Pw=',y(iw),', Pg=',c%Flow%Gas%PressureAbsPa
  mixed%PressureFromBubble=.FALSE.
  mixed%LiquidPressurePa=y(iw)
  saved=y
  CALL InitializeCellCondition(a,mixed,options,y,d,ierr)
  CALL testInit('fixed consistent pressure and saturation')
  CALL close(y,saved,'same two-phase state')
  saved=y
  mixed%LiquidPressurePa=seed%LiquidPressurePa
  CALL InitializeCellCondition(a,mixed,options,y,d,ierr)
  CALL require(ierr==InitChemistryPhaseMismatch,'reject inconsistent prescribed two-phase pressure')
  CALL require(ALL(y==saved),'failed cell initialization rollback')
  mixed%GasSaturation=0.0_DP
  mixed%LiquidPressurePa=1.0E4_DP
  CALL InitializeCellCondition(a,mixed,options,y,d,ierr)
  CALL require(ierr==InitChemistryPhaseMismatch,'reject supersaturated gas-free condition')
  CALL require(ALL(y==saved),'supersaturated rollback')

  ! Neutral system: logarithmic ionic strength is constrained to the
  ! known neutral reference (not log(0)); water closure remains active.
  neutral=a
  neutral%Charge=0.0_DP
  neutral%ActivityModel=ActivityUnity
  neutralSeed=seed
  CALL InitializeCellCondition(neutral,neutralSeed,options,y,d,ierr)
  CALL testInit('neutral chemistry')
  CALL close([y(nc+1)],[LOG(neutral%NeutralIonicStrength)],'neutral ionic-strength reference')
  ! Unity including water activity is explicit (coefficient zero).
  neutral%WaterActivityCoefficient=0.0_DP
  CALL InitializeCellCondition(neutral,neutralSeed,options,y,d,ierr)
  CALL testInit('unit solvent activity')
  CALL require(ABS(y(nc+2))<=options%Tolerance,'unit a_w')
  
  ! Grid and reservoir initialization: use preconstructed material and
  ! face metadata. The two cells are in different phase states.
  ALLOCATE(g%Cell(2),g%Face(2),g%Reservoir(1))
  DO i=1,2
    g%Cell(i)%Chemistry=a
    g%Cell(i)%Volume=0.5_DP+0.1_DP*i
    g%Cell(i)%Chemistry%Porosity=a%Porosity+0.02_DP*i
  END DO
  g%Reservoir(1)%Chemistry=a
  g%Face(1)%Left=1
  g%Face(1)%Right=2
  g%Face(2)%Left=2
  g%Face(2)%Right=0
  g%Face(2)%Reservoir=1
  DO i=1,2
    g%Face(i)%Geometry=DarcyFaceGeometry(1.0_DP,0.5_DP,0.5_DP,0.0_DP)
  END DO
  seeds(1)=seed
  seeds(2)=seed
  seeds(2)%GasSaturation=0.2_DP
  seeds(2)%PressureFromBubble=.TRUE.
  boundary(1)=seed
  boundary(1)%TemperatureK=320.0_DP
  CALL InitializeMultiphaseGridState(g,seeds,boundary,options,state,gd,ierr)
  IF (ierr/=InitGridOK) WRITE(*,*) 'Grid error: ',ierr,TRIM(gd%FailedStage),gd%FailedCell, &
       gd%FailedReservoir,TRIM(gd%Chemistry%FailedStage),gd%KernelError
  CALL require(ierr==InitGridOK,'initial grid and reservoir')
  CALL require(state%Ready .AND. state%Graph%Ready .AND. state%Old%Ready,'accepted initial state ready')
  CALL require(state%Graph%nBlock==4,'sparse graph')
  DO i=1,2
    o=(i-1)*neq
    CALL evaluate(g%Cell(i)%Chemistry,state%X(o+1:o+neq),c)
    CALL close(state%Old%Mobile(:,i),c%MobileInventory,'accepted component inventory')
    CALL close([state%Old%Energy(i)],[c%EnergyDensity],'accepted energy inventory')
  END DO
  CALL close([g%Reservoir(1)%X(neq)],[boundary(1)%TemperatureK],'boundary temperature')
  backup=state
  boundarySaved=g%Reservoir(1)%X
  boundary(1)%LiquidPressurePa=1.0E4_DP
  CALL InitializeMultiphaseGridState(g,seeds,boundary,options,state,gd,ierr)
  CALL require(ierr==InitGridReservoirFailure .AND. gd%FailedReservoir==1,'failed reservoir reported')
  CALL require(ALL(state%X==backup%X) .AND. ALL(state%Old%Mobile==backup%Old%Mobile) .AND. &
       ALL(state%Old%Energy==backup%Old%Energy) .AND. ALL(g%Reservoir(1)%X==boundarySaved),'grid rollback')
  WRITE(*,'(A)') 'PASS: consistent initial chemistry, prescribed constraints, phase stability, grid inventory and rollback.'

CONTAINS
  SUBROUTINE testInit(label)
    CHARACTER(*), INTENT(IN) :: label
    IF (ierr/=InitChemistryOK) WRITE(*,*) TRIM(label),': ',ierr,' ',TRIM(d%FailedStage), &
         ' kernel=',d%KernelError,' scaled residual=',d%ScaledResidual,' gap=',d%LogPressureGap
    CALL require(ierr==InitChemistryOK,label)
  END SUBROUTINE
  SUBROUTINE evaluate(mat,z,ans)
    TYPE(CellChemistryData), INTENT(IN) :: mat
    REAL(DP), INTENT(IN) :: z(:)
    TYPE(CellChemistryResult), INTENT(OUT) :: ans
    INTEGER(I4B) :: status
    CALL EvaluateCellChemistry(mat,z,ans,status)
    CALL require(status==CellChemistryOK,'constitutive evaluation')
  END SUBROUTINE
  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE close(actual,expected,label)
    REAL(DP), INTENT(IN) :: actual(:),expected(:)
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP) :: err
    err=MAXVAL(ABS(actual-expected)/MAX(1.0_DP,ABS(expected)))
    IF (err>1.0E-8_DP) THEN
      WRITE(*,*) 'Discrepancy: ',err,' actual=',actual,' expected=',expected
      CALL require(.FALSE.,label)
    END IF
  END SUBROUTINE
END PROGRAM TestInitializeMultiphase
