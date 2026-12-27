PROGRAM TestMultiphaseChemicalOnly
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson,ActivityUnity
  USE InitializeMultiphaseChemistry
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2
  TYPE(CellChemistryData) :: a,neutral,chemical
  TYPE(CellChemistryResult) :: c,reference
  TYPE(MultiphaseConditionSeed) :: seed,mixed,constrained,chargeSeed,neutralSeed
  TYPE(MultiphaseConditionSeed) :: seeds(2),boundary(1)
  TYPE(InitialChemistryOptions) :: options
  TYPE(InitialChemistryDiagnostic) :: d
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


  ! Same condition and same converged chemistry, but no gas MW, thermal,
  ! porosity, capillary, or hydraulic inputs in the chemical-only path.
  chemical=a
  DEALLOCATE(chemical%GasMW,chemical%GasViscosityRef,chemical%GasViscosityExponent, &
       chemical%GasEnthalpyRef,chemical%GasCp,chemical%GasConductivity)
  chemical%Porosity=0.0_DP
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
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL testInit('chemical-only mixed constraints')
  CALL require(c%ChemicalReady .AND. .NOT.c%Ready,'chemical result only')
  CALL require(.NOT.ALLOCATED(c%MobileInventory),'no fabricated bulk inventory')
  CALL close(c%LnPrimaryActivity,reference%LnPrimaryActivity,'same primary activities')
  CALL close(c%ComponentMolality,reference%ComponentMolality,'same total component molalities')
  CALL close(c%LnEquilibriumFugacity,reference%LnEquilibriumFugacity,'same equilibrium gas fugacities')
  CALL close(RESHAPE(c%dComponentMolality,[nc*neq]), &
       RESHAPE(reference%dComponentMolality,[nc*neq]),'same component derivatives')
  DO i=1,neq
    CALL close(c%Direction(i)%dAuxiliaryResidual,reference%Direction(i)%dAuxiliaryResidual,'same closure derivatives')
  END DO
  ! A failure must retain the previous valid chemical result.
  constrained%Constraint(4)%GasIndex=ng+1
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL require(ierr/=InitChemistryOK .AND. c%ChemicalReady,'failed chemical initialization rollback')
  CALL close(c%LnPrimaryActivity,reference%LnPrimaryActivity,'unchanged valid result')
  WRITE(*,*) 'PASS: chemical-only solve agrees with full local initialization, analytical derivatives and rollback.'

  ! Stiff positive total constraints from entirely generic 1e-8 guesses.
  ! Manufactured case: a complex-dominated abundant component, a neutral
  ! trace component and a fixed proton activity. 32 orders of magnitude
  ! between specified totals, analogous to redox/tracer input extremes.
  chemical%ActivityModel=ActivityUnity
  chemical%AqLog10K=[0.0_DP,8.0_DP]
  constrained=seed
  ALLOCATE(constrained%Constraint(nc))
  constrained%Constraint(iw)%Kind=InitWaterSlot
  constrained%Constraint(1)%Kind=InitFixedLogActivity
  constrained%Constraint(1)%Target=LOG(1.0E-3_DP)
  constrained%Constraint(3)%Kind=InitAqueousTotal
  constrained%Constraint(3)%Target=0.2_DP
  constrained%Constraint(3)%Scale=0.2_DP
  constrained%Constraint(4)%Kind=InitAqueousTotal
  constrained%Constraint(4)%Target=1.0E-32_DP
  constrained%Constraint(4)%Scale=1.0E-32_DP
  constrained%LnPrimaryMolality([1,3,4])=LOG([1.0E-3_DP,1.0E-8_DP,1.0E-8_DP])
  options%MaxIterations=120
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL testInit('stiff total initialization')
  CALL require(d%SeedAdjustments>0,'pre-Newton adjustments actually used')
  CALL require(ABS(c%ComponentMolality(3)/0.2_DP-1.0_DP)<=options%Tolerance,'abundant total relative balance')
  CALL require(ABS(c%ComponentMolality(4)/1.0E-32_DP-1.0_DP)<=options%Tolerance,'trace total relative balance')
  CALL require(c%SpeciesMolality(3)<0.01_DP*0.2_DP,'complex-dominated abundant total')
  CALL require(ABS(c%LnPrimaryActivity(1)-LOG(1.0E-3_DP))<=options%Tolerance,'fixed activity unchanged')
  WRITE(*,'(A,I0,A,I0,A,ES12.4)') 'Stiff totals: seed adjustments=',d%SeedAdjustments, &
       ', Newton iterations=',d%Iterations,', residual=',d%ScaledResidual

  ! Isolate row equilibration from the seed improvement. Start the trace
  ! 24 decades too high while all other primaries start at their solved
  ! values. The old global pivot criterion rejects the first Jacobian.
  ! Disable warmup via the option and retain the same relative tolerance.
  constrained%LnPrimaryMolality=c%LnSpecies(:nc)
  constrained%LnPrimaryMolality(4)=LOG(1.0E-8_DP)
  constrained%IonicStrengthGuess=c%Closure%CalculatedIonicStrength
  constrained%WaterActivityGuess=c%Closure%CalculatedWaterActivity
  options%MaxSeedSweeps=0
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL testInit('row equilibration without seed adjustments')
  CALL require(d%SeedAdjustments==0,'seed adjustment disabled')
  CALL require(ABS(c%ComponentMolality(3)/0.2_DP-1.0_DP)<=options%Tolerance,'row-scaled abundant balance')
  CALL require(ABS(c%ComponentMolality(4)/1.0E-32_DP-1.0_DP)<=options%Tolerance,'row-scaled trace balance')
  WRITE(*,'(A,I0,A,ES12.4)') 'Row equilibration only: Newton iterations=',d%Iterations, &
       ', residual=',d%ScaledResidual
  ! A positive but cancelling H+ total can be SMALLER than its free
  ! primary molality: negative secondary coefficients are present.
  ! Obtain a manufactured reference with H+ activity fixed; then use
  ! its signed total as the constraint. The seed must not be capped.
  options%MaxSeedSweeps=80
  constrained%LnPrimaryMolality=c%LnSpecies(:nc)
  constrained%IonicStrengthGuess=c%Closure%CalculatedIonicStrength
  constrained%WaterActivityGuess=c%Closure%CalculatedWaterActivity
  constrained%Constraint(3)%Target=8.0E-4_DP
  constrained%Constraint(3)%Scale=8.0E-4_DP
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL testInit('positive signed total reference')
  CALL require(c%ComponentMolality(1)>0.0_DP,'positive signed total')
  CALL require(c%ComponentMolality(1)<0.5_DP*c%SpeciesMolality(1),'signed cancellation')
  constrained%LnPrimaryMolality=c%LnSpecies(:nc)
  constrained%IonicStrengthGuess=c%Closure%CalculatedIonicStrength
  constrained%WaterActivityGuess=c%Closure%CalculatedWaterActivity
  constrained%Constraint(1)%Kind=InitAqueousTotal
  constrained%Constraint(1)%Target=c%ComponentMolality(1)
  constrained%Constraint(1)%Scale=ABS(c%ComponentMolality(1))
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL testInit('positive signed total unchanged')
  CALL require(d%SeedAdjustments==0,'never cap a primary with cancellation')
  CALL require(ABS(c%LnPrimaryActivity(1)-LOG(1.0E-3_DP))<=1.0E-8_DP,'signed constraint recovers reference')
  WRITE(*,*) 'PASS: stiff totals, complexation, signed-total protection, seed adjustment and row equilibration.'

  ! A mineral constraint removes many orders of magnitude of dissolved
  ! material, while the starting solvent activity is exactly one.
  ! The unconstrained Newton linearization predicts a positive ln(a_w)
  ! correction: the old reject-only line search fails at iteration 0.
  ! The projected step must still satisfy the ORIGINAL solvent closure.
  constrained=seed
  ALLOCATE(constrained%Constraint(nc))
  constrained%Constraint(iw)%Kind=InitWaterSlot
  constrained%Constraint(1)%Kind=InitFixedLogActivity
  constrained%Constraint(1)%Target=LOG(1.0E-3_DP)
  constrained%Constraint(3)%Kind=InitMineralEquilibrium
  constrained%Constraint(3)%MineralStoich=[0.0_DP,0.0_DP,1.0_DP,0.0_DP]
  constrained%Constraint(3)%Target=LOG(1.0E-20_DP)
  constrained%Constraint(4)%Kind=InitFixedLogMolality
  constrained%Constraint(4)%Target=LOG(1.0E-8_DP)
  constrained%LnPrimaryMolality([1,3,4])=LOG([1.0E-3_DP,1.0E-5_DP,1.0E-8_DP])
  constrained%IonicStrengthGuess=0.12_DP
  constrained%WaterActivityGuess=1.0_DP
  CALL InitializeChemicalCondition(chemical,constrained,options,c,d,ierr)
  CALL testInit('mineral constraint and pure-water seed')
  CALL require(d%ProjectedWaterTrials>0,'water activity bound exercised')
  CALL require(d%ScaledResidual<=options%Tolerance,'unchanged full residual convergence')
  CALL require(ABS(c%LnPrimaryActivity(3)-LOG(1.0E-20_DP))<=options%Tolerance,'mineral equilibrium satisfied')
  CALL require(ABS(c%LnPrimaryActivity(1)-LOG(1.0E-3_DP))<=options%Tolerance,'proton activity satisfied')
  CALL require(ABS(c%LnSpecies(4)-LOG(1.0E-8_DP))<=options%Tolerance,'fixed primary preserved')
  CALL require(c%Closure%CalculatedWaterActivity<1.0_DP,'converged non-unit solvent activity')
  CALL require(MAXVAL(ABS(c%Closure%Residual))<=options%Tolerance,'ionic strength and solvent closures satisfied')
  WRITE(*,'(A,I0,A,I0,A,ES12.4)') 'Water-bound projection: trials=',d%ProjectedWaterTrials, &
       ', Newton iterations=',d%Iterations,', residual=',d%ScaledResidual
  WRITE(*,*) 'PASS: feasible projected line search with a stiff mineral constraint and full solvent balance.'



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
END PROGRAM TestMultiphaseChemicalOnly
