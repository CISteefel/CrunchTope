PROGRAM TestMultiphaseLegacyAqueousKinetics
  USE crunchtype, ONLY: DP,I4B
  USE concentration, ONLY: mukin,keqkin,ratek,actk,dependk,itot,iaqtype,nreactkin, &
       nmonodaq,imonodaq,itot_monodaq,halfsataq,ninhibitaq,inhibitaq,itot_inhibitaq,rinhibitaq,nrad_decay
  USE mineral, ONLY: direction_kin
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseAqueousKinetics
  USE MultiphaseReactionKinetics, ONLY: KineticGasConstantKcal
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  USE MultiphaseLegacyAqueousKinetics
  IMPLICIT NONE
  INTEGER(I4B), PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,nr=4,nm=1,cap=5,np=3
  REAL(DP), PARAMETER :: secondsPerYear=31557600.0_DP,h=1.0E-4_DP
  REAL(DP), PARAMETER :: colScale(neq)=[0.2_DP,1.0E5_DP,0.2_DP,0.5_DP,0.3_DP,0.1_DP,0.05_DP,15.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c,plus,minus
  TYPE(AqueousKineticsResult) :: r,rp,rm,rz
  TYPE(LegacyAqueousKinetics) :: kin,empty
  TYPE(LegacyAqueousDiagnostic) :: d
  TYPE(MultiphaseGrid) :: g
  TYPE(CellMineralInventory) :: inv(nm),noMinerals(0)
  TYPE(AqueousKineticReaction), ALLOCATABLE :: mapped(:),zero(:)
  INTEGER(I4B) :: ierr
  INTEGER :: ir,j
  REAL(DP) :: x(neq),step(neq),wt,tref,refRate(nr),refTransfer(nc),pref,omega0,maxerr
  REAL(DP) :: rateSaved(np,cap),savedValue

  maxerr=0.0_DP
  ! With no aqueous reactions, no legacy kinetic arrays need be allocated.
  CALL CaptureResolvedLegacyAqueousKinetics(nc,ns,0_I4B,0_I4B,secondsPerYear,.FALSE.,empty,d,ierr)
  CALL require(ierr==LegacyAqueousOK .AND. empty%Ready,'empty legacy capture')
  CALL MapLegacyCellAqueousKinetics(empty,noMinerals,zero,d,ierr)
  CALL require(ierr==LegacyAqueousOK,'empty cell map')
  CALL require(SIZE(zero)==0,'zero length reaction array')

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


  x=[-6.0_DP,2.0E5_DP,-3.0_DP,-160.0_DP,LOG(0.12_DP),LOG(0.96_DP),0.2_DP,333.15_DP]
  CALL chemistry(x,c)

  CALL EvaluateAqueousKinetics(zero,c,rz,ierr)
  CALL require(ierr==AqueousKineticsOK .AND. rz%Ready,'zero legacy source')
  CALL require(ALL(rz%Transfer==0.0_DP),'empty transfer')
  tref=x(neq)

  ! Populate the actual module arrays, with extra unused capacity and
  ! deliberately invalid spare entries. Reproduce the reader's linear
  ! rate25C assignments, NOT read98's mineral log-rate transformation.
  ALLOCATE(mukin(cap,nc+1),keqkin(cap),ratek(np,cap),actk(np,cap),dependk(nc+1,np,cap),itot(nc+1,np,cap))
  ALLOCATE(iaqtype(cap),nreactkin(cap),nmonodaq(cap),ninhibitaq(cap),direction_kin(cap),nrad_decay(cap))
  ALLOCATE(imonodaq(3,cap),itot_monodaq(3,cap),halfsataq(3,cap), &
       inhibitaq(4,cap),itot_inhibitaq(4,cap),rinhibitaq(4,cap))
  mukin=-999.0_DP
  ratek=-999.0_DP
  actk=-999.0_DP
  keqkin=-999.0_DP
  dependk=-999.0_DP
  itot=-999
  iaqtype=[1,2,3,4,-999]
  nreactkin=[2,1,1,1,-999]
  nmonodaq=[0,2,0,0,-999]
  ninhibitaq=[0,3,0,0,-999]
  nrad_decay=[0,0,0,0,-999]
  direction_kin=[-1,0,-1,-1,-999]
  imonodaq=-999
  itot_monodaq=-999
  halfsataq=-999.0_DP
  inhibitaq=-999
  itot_inhibitaq=-999
  rinhibitaq=-999.0_DP

  mukin(1,:nc)=[1.0_DP,-2.0_DP,0.5_DP,0.0_DP]
  mukin(2,:nc)=[-0.5_DP,1.0_DP,1.0_DP,0.0_DP]
  mukin(3,:nc)=[0.0_DP,-1.0_DP,1.0_DP,0.0_DP]
  mukin(4,:nc)=[0.5_DP,-1.0_DP,0.5_DP,0.0_DP]
  omega0=-0.7_DP
  keqkin(1)=(DOT_PRODUCT(mukin(1,:nc),c%LnPrimaryActivity)-omega0)/LOG(10.0_DP)
  ratek(:2,1)=[630.0_DP,315.0_DP]
  actk(:2,1)=[8.0_DP,5.0_DP]
  dependk(:nc,:2,1)=0.0_DP
  dependk(1,1,1)=0.25_DP
  dependk(3,1,1)=0.3_DP
  dependk(3,2,1)=-0.2_DP
  itot(1,1,1)=0
  itot(3,1,1)=1
  itot(3,2,1)=0

  ratek(1,2)=1260.0_DP
  actk(1,2)=6.0_DP
  imonodaq(:2,2)=[3,nc+1]
  itot_monodaq(:2,2)=[1,0]
  halfsataq(:2,2)=[0.02_DP,0.03_DP]
  inhibitaq(:3,2)=[nc+2,1,-1]
  itot_inhibitaq(:3,2)=[0,1,0]
  rinhibitaq(:3,2)=[0.2_DP,0.1_DP,2.0_DP]
  ratek(1,3)=630.0_DP
  actk(1,3)=0.0_DP
  dependk(:nc,1,3)=0.0_DP
  ratek(1,4)=472.0_DP
  actk(1,4)=4.0_DP
  dependk(:nc,1,4)=0.0_DP
  dependk(4,1,4)=0.01_DP
  itot(4,1,4)=0
  rateSaved=ratek

  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousOK .AND. kin%Ready,'capture resolved legacy arrays')
  CALL require(SIZE(kin%Template)==nr,'active reaction count')
  CALL require(ALL(kin%Template%RateType==[1,2,3,4]),'rate types retained')
  CALL require(ALL(kin%Template(1)%Stoich==mukin(1,:nc)),'water/component stoichiometry intact')
  CALL require(kin%Template(1)%Log10K==keqkin(1) .AND. .NOT.kin%Template(1)%UseEquilibriumFit,'raw aqueous log10 K')
  CALL require(SIZE(kin%Template(1)%Mechanism)==2,'parallel TST paths')
  CALL require(kin%Template(1)%Mechanism(1)%Rate25==ratek(1,1)/secondsPerYear,'linear rate per second')
  CALL require(kin%Template(1)%Mechanism(1)%ActivationKcalMol==actk(1,1),'activation unchanged')
  CALL require(kin%Template(1)%Mechanism(1)%Power(1)%Coordinate==AqFactorSpeciesMolality,'free molality power')
  CALL require(kin%Template(1)%Mechanism(1)%Power(2)%Coordinate==AqFactorComponentMolality,'aqueous total power')
  CALL require(kin%Template(1)%Mechanism(2)%Power(1)%Parameter==-0.2_DP,'negative concentration exponent')
  CALL require(kin%Template(2)%Monod(2)%Index==nc+1,'secondary Monod species')
  CALL require(kin%Template(2)%Inhibit(3)%Coordinate==AqFactorMineralMolality,'mineral inhibitor coordinate')
  CALL require(kin%Template(2)%Inhibit(3)%Index==1,'resolved mineral index')
  CALL require(ALL(ratek==rateSaved),'legacy rates unchanged')

  inv(1)=CellMineralInventory(0.003_DP,3.0E-5_DP)
  CALL MapLegacyCellAqueousKinetics(kin,inv,mapped,d,ierr)
  CALL require(ierr==LegacyAqueousOK,'map accepted cell mineral inventory')
  CALL check([mapped(2)%Inhibit(3)%FixedValue],[100.0_DP],1.0E-10_DP,'mineral mol/m3 bulk')
  CALL EvaluateAqueousKinetics(mapped,c,r,ierr)
  CALL require(ierr==AqueousKineticsOK .AND. r%Ready,'evaluate mapped cell rates')

  ! Independent rates as the legacy formulas would evaluate them per YEAR,
  ! then convert their complete bulk source to per SECOND. Use current
  ! water mass rather than legacy average saturation by design.
  wt=c%Flow%Porosity*(1.0_DP-c%Flow%GasSaturation)*c%Flow%WaterBasis
  refRate(1)=wt*(1.0_DP-EXP(omega0))*(legacyRate(1,1)*c%SpeciesMolality(1)**0.25_DP* &
       c%ComponentMolality(3)**0.3_DP+legacyRate(2,1)*c%SpeciesMolality(3)**(-0.2_DP))/secondsPerYear
  pref=c%ComponentMolality(3)/(0.02_DP+c%ComponentMolality(3))* &
       c%SpeciesMolality(nc+1)/(0.03_DP+c%SpeciesMolality(nc+1))* &
       0.2_DP/(0.2_DP+c%SpeciesMolality(nc+2))*0.1_DP/(0.1_DP+c%ComponentMolality(1))* &
       2.0_DP/(2.0_DP+100.0_DP/wt)
  refRate(2)=-wt*legacyRate(1,2)*pref/secondsPerYear
  refRate(3)=wt*legacyRate(1,3)/secondsPerYear
  refRate(4)=wt*legacyRate(1,4)*EXP(0.01_DP*c%LnSpecies(4))/secondsPerYear
  CALL check(r%BulkRate,refRate,1.0E-8_DP,'legacy reference bulk rates')
  CALL require(r%BulkRate(1)>0.0_DP .AND. r%BulkRate(2)<0.0_DP,'legacy reaction signs')
  refTransfer=0.0_DP
  DO ir=1,nr
    refTransfer=refTransfer+mukin(ir,:nc)*refRate(ir)
  END DO
  CALL check(r%Transfer,refTransfer,1.0E-8_DP,'legacy component and water source signs')
  CALL require(r%ReactionHeat==0.0_DP .AND. ALL(r%dReactionHeat==0.0_DP),'no invented heat data')
  DO j=1,neq
    step=0.0_DP
    step(j)=h*colScale(j)
    CALL chemistry(x+step,plus)
    CALL chemistry(x-step,minus)
    CALL EvaluateAqueousKinetics(mapped,plus,rp,ierr)
    CALL require(ierr==AqueousKineticsOK,'positive perturbation')
    CALL EvaluateAqueousKinetics(mapped,minus,rm,ierr)
    CALL require(ierr==AqueousKineticsOK,'negative perturbation')
    CALL check(r%dBulkRate(:,j)*colScale(j),(rp%BulkRate-rm%BulkRate)/(2*h),1.0E-7_DP,'mapped rate Jacobian')
    CALL check(r%dTransfer(:,j)*colScale(j),(rp%Transfer-rm%Transfer)/(2*h),1.0E-7_DP,'mapped transfer Jacobian')
  END DO

  ! Different accepted mineral amounts in two cells. Refresh on acceptance,
  ! and verify transactional rollback if a later cell is invalid.
  ALLOCATE(g%Cell(2))
  DO j=1,2
    g%Cell(j)%Chemistry=a
    ALLOCATE(g%Cell(j)%Minerals%Mineral(nm))
    g%Cell(j)%Minerals%Mineral=inv
    g%Cell(j)%Minerals%Mineral(1)%OldVolumeFraction=0.003_DP*j
  END DO
  CALL MapLegacyGridAqueousKinetics(kin,g,d,ierr)
  CALL require(ierr==LegacyAqueousOK,'grid attachment')
  CALL check([g%Cell(1)%Aqueous(2)%Inhibit(3)%FixedValue,g%Cell(2)%Aqueous(2)%Inhibit(3)%FixedValue], &
       [100.0_DP,200.0_DP],1.0_DP,'cell-specific inhibitor')
  g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction=0.009_DP
  g%Cell(2)%Minerals%Mineral(1)%MolarVolume=0.0_DP
  CALL MapLegacyGridAqueousKinetics(kin,g,d,ierr)
  CALL require(ierr==LegacyAqueousInvalid .AND. d%Cell==2,'invalid second cell rejected')
  CALL check([g%Cell(1)%Aqueous(2)%Inhibit(3)%FixedValue],[100.0_DP],1.0_DP,'grid rollback')
  g%Cell(2)%Minerals%Mineral(1)%MolarVolume=3.0E-5_DP
  CALL MapLegacyGridAqueousKinetics(kin,g,d,ierr)
  CALL require(ierr==LegacyAqueousOK,'accepted mineral refresh')
  CALL check([g%Cell(1)%Aqueous(2)%Inhibit(3)%FixedValue],[300.0_DP],1.0_DP,'new accepted inhibitor amount')
  CALL require(kin%Template(2)%Inhibit(3)%FixedValue==0.0_DP,'unmapped template remains unchanged')

  ! Validate resolved-array bounds, flags, unsupported coupling and
  ! preservation of the previously valid template after a failed capture.
  savedValue=kin%Template(1)%Mechanism(1)%Rate25
  ratek(1,1)=-1.0_DP
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousInvalid,'negative rate not silently transformed')
  ratek=rateSaved
  itot_monodaq(2,2)=1
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousInvalid .AND. d%Reaction==2,'total of secondary species rejected')
  itot_monodaq(2,2)=0
  ninhibitaq(2)=9
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousInvalid,'inhibitor bounds')
  ninhibitaq(2)=3
  inhibitaq(3,2)=-2
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousInvalid,'unknown mineral inhibitor')
  inhibitaq(3,2)=-1
  nrad_decay(4)=1
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousUnsupported,'solid radioactive decay rejected')
  nrad_decay(4)=0
  iaqtype(2)=8
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousUnsupported,'biomass deferred')
  iaqtype(2)=2
  CALL capture(.TRUE.)
  CALL require(ierr==LegacyAqueousUnsupported,'unsupported global chemistry rejected')
  CALL require(kin%Ready .AND. kin%Template(1)%Mechanism(1)%Rate25==savedValue,'capture rollback')
  direction_kin(2)=-1
  CALL capture(.FALSE.)
  CALL require(ierr==LegacyAqueousOK,'recapture reversed Monod direction')
  CALL MapLegacyCellAqueousKinetics(kin,inv,mapped,d,ierr)
  CALL require(ierr==LegacyAqueousOK,'map reversed Monod')
  CALL EvaluateAqueousKinetics(mapped,c,rp,ierr)
  CALL require(ierr==AqueousKineticsOK,'evaluate reversed Monod')
  CALL check([rp%BulkRate(2)],[-r%BulkRate(2)],1.0E-8_DP,'reversed direction')

  WRITE(*,'(A,ES12.4)') 'Maximum scaled aqueous bridge Jacobian discrepancy: ',maxerr
  WRITE(*,'(A)') 'PASS: legacy aqueous kinetics, rate units, component sources, Jacobian, grid inhibition and rollback.'

CONTAINS
  SUBROUTINE capture(unsupported)
    LOGICAL, INTENT(IN) :: unsupported
    CALL CaptureResolvedLegacyAqueousKinetics(nc,ns,nm,nr,secondsPerYear,unsupported,kin,d,ierr)
  END SUBROUTINE

  REAL(DP) FUNCTION legacyRate(ll,ir) RESULT(value)
    INTEGER, INTENT(IN) :: ll,ir
    value=ratek(ll,ir)*EXP(actk(ll,ir)/KineticGasConstantKcal*(1.0_DP/298.15_DP-1.0_DP/tref))
  END FUNCTION

  SUBROUTINE chemistry(v,state)
    REAL(DP), INTENT(IN) :: v(:)
    TYPE(CellChemistryResult), INTENT(OUT) :: state
    INTEGER(I4B) :: err
    CALL EvaluateCellChemistry(a,v,state,err)
    CALL require(err==CellChemistryOK,'perturbed cell chemistry')
  END SUBROUTINE

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      WRITE(*,*) 'Bridge diagnostic: ',TRIM(d%FailedStage),d%Reaction,d%Mechanism,d%Factor,d%Cell
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE check(actual,reference,floor,label)
    REAL(DP), INTENT(IN) :: actual(:),reference(:),floor
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP) :: discrepancy
    discrepancy=MAXVAL(ABS(actual-reference)/(1.0E-5_DP*MAX(floor,ABS(actual),ABS(reference))))
    maxerr=MAX(maxerr,discrepancy)
    IF (discrepancy>1.0_DP) THEN
      WRITE(*,*) 'FAIL: ',label,' scaled discrepancy=',discrepancy
      WRITE(*,*) 'actual=',actual,' reference=',reference
      ERROR STOP 2
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseLegacyAqueousKinetics
