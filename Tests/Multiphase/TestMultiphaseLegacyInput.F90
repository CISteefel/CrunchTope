PROGRAM TestMultiphaseLegacyInput
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson,ActivityWateq
  USE InitializeMultiphaseChemistry
  USE MultiphaseLegacyInput
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,nco=3
  CHARACTER(16), PARAMETER :: labels(nc+ns)=[CHARACTER(16)::'H+','H2O','CO2(aq)','O2(aq)','HCO3-','CO3--']
  CHARACTER(16), PARAMETER :: gasNames(ng)=[CHARACTER(16)::'CO2(g)','H2O(g)','O2(g)']
  CHARACTER(16), PARAMETER :: mineralNames(2)=[CHARACTER(16)::'MineralA','MineralB']
  TYPE(CellChemistryData) :: a,b,fitModel
  TYPE(CellChemistryResult) :: reference,c
  TYPE(MultiphaseConditionSeed) :: seed,converted
  TYPE(MultiphaseConditionSeed), ALLOCATABLE :: seeds(:)
  TYPE(LegacyConditionTable) :: table
  TYPE(LegacyMineralEquilibria) :: minerals,fittedMinerals
  TYPE(InitialChemistryOptions) :: options
  TYPE(InitialChemistryDiagnostic) :: d
  TYPE(LegacyInputDiagnostic) :: ld
  REAL(DP) :: x(neq),y(neq),guess(nc,nco),ctot(nc,nco),as1(ns+ng+3,5),alnk(3)
  REAL(DP) :: mumin(2,2,nc),mineralTarget,px(2,2,1),sw(2,2,1),tc(2,2,1),oldPressure
  INTEGER(I4B) :: itype(nc,nco),jinit(2,2,1),ierr
  REAL(DP) :: fixedTarget(nc,nco),gasPressure(nc,nco)
  CHARACTER(16) :: ncon(nc,nco)
  INTEGER :: k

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



  ! Copy raw database arrays, NOT signed/transformed keq arrays.
  as1=0.0_DP
  as1(:ns,:)=a%AqFit
  as1(ns+1:ns+ng,:)=a%GasFit
  b=a
  b%WaterIndex=0
  CALL ImportLegacyThermochemistry(b,iw,1_I4B,.FALSE.,.FALSE.,.FALSE.,labels,a%AqStoich,a%GasStoich, &
       a%AqLog10K,a%GasLog10K,as1,a%SpeciesWeight,a%Charge,a%IonSize,a%SpeciesBdot, &
       a%DHConstant,a%DHFit,a%SaltWeight,ierr)
  CALL require(ierr==LegacyInputOK,'constant DB bridge')
  CALL require(b%ActivityModel==ActivityHelgeson .AND. b%WaterIndex==iw,'activity and water index')
  CALL require(ALL(b%AqStoich==a%AqStoich) .AND. ALL(b%GasStoich==a%GasStoich),'original component basis')
  CALL require(ALL(b%AqLog10K==a%AqLog10K) .AND. ALL(b%GasLog10K==a%GasLog10K),'raw K signs')
  CALL require(COUNT(.NOT.b%WaterSoluteMask)==1 .AND. .NOT.b%WaterSoluteMask(iw),'solvent mask')
  CALL require(ALL(b%GasMW==a%GasMW) .AND. b%Porosity==a%Porosity,'physical properties not altered')
  CALL ImportLegacyGasMolecularWeights(b,[44.0095_DP,18.01528_DP,31.9988_DP],ierr)
  CALL require(ierr==LegacyInputOK,'database gas molecular weights imported')
  CALL close(b%GasMW,a%GasMW,'g/mol to kg/mol')
  CALL ImportLegacyGasMolecularWeights(b,[44.0095_DP,0.0_DP,31.9988_DP],ierr)
  CALL require(ierr/=LegacyInputOK,'missing gas molecular weight rejected')
  CALL close(b%GasMW,a%GasMW,'gas weights rollback')
  fitModel=a
  CALL ImportLegacyThermochemistry(fitModel,iw,1_I4B,.TRUE.,.TRUE.,.TRUE.,labels,a%AqStoich,a%GasStoich, &
       a%AqLog10K,a%GasLog10K,as1,a%SpeciesWeight,a%Charge,a%IonSize,a%SpeciesBdot, &
       a%DHConstant,a%DHFit,a%SaltWeight,ierr)
  CALL require(ierr==LegacyInputOK,'temperature-dependent DB bridge')
  CALL require(fitModel%ActivityModel==ActivityWateq .AND. ALL(fitModel%AqFit==a%AqFit) .AND. &
       ALL(fitModel%GasFit==a%GasFit) .AND. ALL(fitModel%DHFit==a%DHFit),'fit row offsets')
  CALL MakeLegacyConditionSeed([-6.0_DP,LOG(55.50843506_DP),-3.0_DP,-5.0_DP], &
       2.0_DP,60.0_DP,1.0_DP,0.12_DP,0.96_DP,seed,ierr)
  CALL require(ierr==InitChemistryOK,'reference seed')
  x=0.0_DP
  CALL InitializeCellCondition(a,seed,options,x,d,ierr)
  CALL require(ierr==InitChemistryOK,'reference condition')
  CALL EvaluateCellChemistry(a,x,reference,ierr)
  CALL require(ierr==CellChemistryOK,'reference chemistry')

  ! Mineral A has two mechanisms; mineral B begins at raw row 3.
  ! Verify first-mechanism selection and sign before using mineral B.
  mumin=0.0_DP
  mumin(1,1,:)=[0.0_DP,1.0_DP,0.0_DP,0.0_DP]
  mumin(1,2,:)=[1.0_DP,-0.5_DP,0.0_DP,0.0_DP]
  mineralTarget=DOT_PRODUCT(mumin(1,2,:),reference%LnPrimaryActivity)
  alnk=[1.0_DP,99.0_DP,mineralTarget/LOG(10.0_DP)]
  as1(ns+ng+1,2)=1.0_DP
  as1(ns+ng+2,2)=99.0_DP
  as1(ns+ng+3,2)=alnk(3)
  as1(ns+ng+3,3)=0.01_DP
  CALL ImportLegacyMineralEquilibria(mineralNames,[2_I4B,1_I4B],mumin,alnk,as1,ns,ng,.FALSE.,minerals,ierr)
  CALL require(ierr==LegacyInputOK,'flattened mineral mechanism mapping')
  CALL require(minerals%Log10K(2)==alnk(3),'first mechanism of second mineral')
  CALL ImportLegacyMineralEquilibria(mineralNames,[2_I4B,1_I4B],mumin,alnk,as1,ns,ng,.TRUE.,fittedMinerals,ierr)
  CALL require(ierr==LegacyInputOK,'mineral fit mapping')
  CALL require(ALL(fittedMinerals%Fit(2,:)==as1(ns+ng+3,:)),'mineral fit row offset')

  ! Condition 1: pH via activity, total CO2 and gas O2 fugacity.
  ! Condition 2: charge balance, fixed CO2 and fixed O2 molality.
  ! Condition 3: mineral equilibrium replacing the H+ activity.
  DO k=1,nco
    guess(:,k)=EXP(seed%LnPrimaryMolality)
    ctot(:,k)=0.0_DP
    ctot(iw,k)=55.50843506_DP
    ncon(:,k)=''
    itype(:,k)=[LegacyActivity,LegacyTotal,LegacyTotal,LegacyGas]
    guess(1,k)=EXP(reference%LnPrimaryActivity(1))
    ctot(3,k)=reference%ComponentMolality(3)
    ctot(4,k)=EXP(reference%LnEquilibriumFugacity(3))
    ncon(4,k)='O2(g)'
  END DO
  itype(:,2)=[LegacyCharge,LegacyTotal,LegacyFreeSpecies,LegacyFreeSpecies]
  guess(:,2)=EXP(seed%LnPrimaryMolality)
  itype(1,3)=LegacyMineral
  guess(1,3)=EXP(seed%LnPrimaryMolality(1))
  ncon(1,3)='MineralB'
  CALL CaptureLegacyConditions(guess,ctot,itype,ncon,.FALSE.,table,ld,ierr)
  CALL require(ierr==LegacyInputOK,'capture original parsed constraints')
  ! Actual reader bridge: fixed values are distinct from the initial guesses.
  fixedTarget=0.0_DP
  fixedTarget(1,1)=guess(1,1)
  fixedTarget(3:4,2)=guess(3:4,2)
  gasPressure=0.0_DP
  gasPressure(4,1)=ctot(4,1)
  gasPressure(4,3)=ctot(4,3)
  guess(1,1)=0.25_DP*guess(1,1)
  guess(3:4,2)=2.0_DP*guess(3:4,2)
  ctot(4,1)=-1.0_DP ! Deliberately incorrect: actual gaspp must take precedence.
  CALL CaptureParsedLegacyConditions(guess,ctot,itype,ncon,[1_I4B,1_I4B,1_I4B], &
       fixedTarget,gasPressure,.FALSE.,table,ld,ierr)
  CALL require(ierr==LegacyInputOK,'capture actual parser targets independently of guesses')
  CALL require(table%Total(1,1)==fixedTarget(1,1) .AND. table%Total(4,1)==gasPressure(4,1), &
       'pH and gas targets preserved')
  CALL require(ALL(table%Total(3:4,2)==fixedTarget(3:4,2)) .AND. &
       ALL(table%Guess(3:4,2)==guess(3:4,2)),'free species target and guess distinct')
  CALL CaptureParsedLegacyConditions(guess,ctot,itype,ncon,[1_I4B,5_I4B,1_I4B], &
       fixedTarget,gasPressure,.FALSE.,table,ld,ierr)
  CALL require(ierr==LegacyInputUnsupported .AND. ld%Condition==2,'reject original molarity input')
  CALL require(table%Total(1,1)==fixedTarget(1,1) .AND. table%Ready,'parser units rollback')
  fixedTarget(1,1)=0.0_DP
  CALL CaptureParsedLegacyConditions(guess,ctot,itype,ncon,[1_I4B,1_I4B,1_I4B], &
       fixedTarget,gasPressure,.FALSE.,table,ld,ierr)
  CALL require(ierr==LegacyInputInvalid .AND. ld%Component==1,'reject invalid fixed activity')
  CALL require(table%Total(1,1)>0.0_DP .AND. table%Ready,'fixed target rollback')
  ! Simulate StartTope reusing or freeing its legacy arrays.
  guess=1.0_DP
  ctot=0.0_DP
  itype=0
  ncon=''
  y=0.0_DP
  DO k=1,nco
    CALL BuildLegacyConditionSeed(table,INT(k,I4B),b,gasNames,minerals,2.0E5_DP,1.0_DP,60.0_DP,converted,ld,ierr)
    IF(ierr/=LegacyInputOK) WRITE(*,*) 'Legacy seed failure:',ierr,TRIM(ld%FailedStage),ld%Component
    CALL require(ierr==LegacyInputOK,'convert condition')
    CALL require(converted%Constraint(iw)%Kind==InitWaterSlot,'water marker becomes pressure slot')
    CALL InitializeCellCondition(b,converted,options,y,d,ierr)
    IF(ierr/=InitChemistryOK) WRITE(*,*) 'Chemistry failure:',ierr,TRIM(d%FailedStage),d%ScaledResidual
    CALL require(ierr==InitChemistryOK,'solve translated original condition')
    CALL EvaluateCellChemistry(b,y,c,ierr)
    CALL require(ierr==CellChemistryOK,'evaluate mapped condition')
    IF (k==2) THEN
      CALL require(ABS(DOT_PRODUCT(b%Charge,c%SpeciesMolality))<1.0E-10_DP,'charge constraint')
      CALL close(y(3:4),x(3:4),'fixed primary molalities')
    ELSE
      CALL close(y,x,'same speciation from original constraints')
    END IF
    WRITE(*,'(A,I0,A,I0,A,ES12.4)') 'Condition ',k,': iterations=',d%Iterations,', residual=',d%ScaledResidual
  END DO

  ! Actual per-cell pressure, saturation and temperature take precedence
  ! over the condition label. The 2x2 grid is flattened x fastest.
  jinit(:,:,1)=RESHAPE([1_I4B,3_I4B,2_I4B,3_I4B],[2,2])
  px(:,:,1)=RESHAPE([2.0E5_DP,3.0E5_DP,4.0E5_DP,5.0E5_DP],[2,2])
  sw(:,:,1)=RESHAPE([1.0_DP,0.9_DP,0.8_DP,0.7_DP],[2,2])
  tc(:,:,1)=RESHAPE([25.0_DP,40.0_DP,60.0_DP,80.0_DP],[2,2])
  CALL MapLegacyCellSeeds(table,b,gasNames,fittedMinerals,jinit,px,sw,tc,seeds,ld,ierr)
  CALL require(ierr==LegacyInputOK .AND. SIZE(seeds)==4,'map four interior cells')
  DO k=1,4
    CALL close([seeds(k)%LiquidPressurePa],[2.0E5_DP+(k-1)*1.0E5_DP],'x-fastest pressure')
    CALL close([seeds(k)%GasSaturation],[(k-1)*0.1_DP],'x-fastest saturation')
  END DO
  CALL close([seeds(2)%TemperatureK,seeds(4)%TemperatureK],[313.15_DP,353.15_DP],'actual cell temperatures')
  CALL close([seeds(4)%Constraint(1)%Target-seeds(2)%Constraint(1)%Target], &
       [LOG(10.0_DP)*0.01_DP*40.0_DP],'mineral equilibrium recomputed at each cell temperature')

  ! Reject inconsistent or unsupported data before modifying the result.
  oldPressure=seeds(1)%LiquidPressurePa
  jinit(2,2,1)=99
  CALL MapLegacyCellSeeds(table,b,gasNames,minerals,jinit,px,sw,tc,seeds,ld,ierr)
  CALL require(ierr/=LegacyInputOK .AND. ALL(ld%CellXYZ==[2,2,1]),'invalid condition cell diagnostic')
  CALL require(seeds(1)%LiquidPressurePa==oldPressure,'mapping rollback')
  CALL CaptureLegacyConditions(guess,ctot,itype,ncon,.TRUE.,table,ld,ierr)
  CALL require(ierr==LegacyInputUnsupported .AND. table%Ready,'unsupported chemistry rejects without overwrite')
  table%Phase(4,1)='NotFound'
  CALL BuildLegacyConditionSeed(table,1_I4B,b,gasNames,minerals,2.0E5_DP,1.0_DP,60.0_DP,converted,ld,ierr)
  CALL require(ierr==LegacyInputMissingPhase .AND. ld%Component==4,'unknown gas constraint')
  table%Phase(4,1)='O2(g)'
  ! Signed component totals are retained, not logged or treated as elemental.
  table%Kind(1,1)=LegacyTotal
  table%Total(1,1)=-1.0E-5_DP
  CALL BuildLegacyConditionSeed(table,1_I4B,b,gasNames,minerals,2.0E5_DP,1.0_DP,60.0_DP,converted,ld,ierr)
  CALL require(ierr==LegacyInputOK,'signed total supported')
  CALL require(converted%Constraint(1)%Target==-1.0E-5_DP .AND. &
       converted%Constraint(1)%Scale==1.0E-5_DP,'signed component target and positive scale')
  table%Total(iw,1)=1.0_DP
  CALL BuildLegacyConditionSeed(table,1_I4B,b,gasNames,minerals,2.0E5_DP,1.0_DP,60.0_DP,converted,ld,ierr)
  CALL require(ierr==LegacyInputUnsupported .AND. ld%Component==iw,'reject non-solvent water total')
  WRITE(*,'(A)') 'PASS: database mapping, legacy condition constraints, mineral row offsets, cell ordering and rollback.'
  WRITE(*,'(A)') 'PASS: actual parser targets, original input units, gas molecular weights and rollback.'

CONTAINS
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
    IF(err>1.0E-8_DP) THEN
      WRITE(*,*) 'Actual: ',actual,' Expected: ',expected
      CALL require(.FALSE.,label)
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseLegacyInput
