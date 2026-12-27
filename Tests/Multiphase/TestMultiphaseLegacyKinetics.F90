PROGRAM TestMultiphaseLegacyKinetics
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseCellReactions
  USE MultiphaseReactionKinetics, ONLY: KineticGasConstantKcal
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseLegacyKinetics
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,nm=3,nr=6
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c,cp,cm
  TYPE(LegacyMineralPath) :: paths(2,nm),linear(2,nm)
  TYPE(LegacyMineralKinetics) :: kin,fitKin,linearKin
  TYPE(CellReactionData) :: b
  TYPE(CellReactionResult) :: r,rp,rm
  TYPE(MultiphaseGrid) :: g
  TYPE(LegacyKineticsDiagnostic) :: d
  REAL(DP) :: x(neq),xp(neq),xm(neq),mumin(2,nm,nc),alnk(nr),as1(ns+ng+nr,5)
  REAL(DP) :: vol(nm),volmol(nm),area(nm),ain(nm),vinit(nm),vcond(nm),expected(nr)
  REAL(DP) :: supply(nr),oldArea(nm),wtmin(nm),ssa(nm),threshold(nm),volnew(nm)
  REAL(DP) :: gv(nm,2,1,1),ga(nm,2,1,1),gai(nm,2,1,1),gvi(nm,2,1,1),vc(nm,2),pf(2,1,1)
  REAL(DP) :: K25,Ktemp,pref,raw,err,step,deriv,scale,dt,Sg,transfer(nc)
  INTEGER(I4B) :: nreactmin(nm),mintype(nm),iarea(nm),cond(2,1,1),iareaCond(nm,2),ierr
  LOGICAL :: associated(nm),equilibrium(nm),available(nr)
  INTEGER :: k,np,row,m,j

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
  Sg=x(nc+3)
  CALL EvaluateCellChemistry(a,x,c,ierr)
  CALL require(ierr==CellChemistryOK,'reference cell chemistry')

  ! Six active pathways for three ordinary minerals, with exact legacy
  ! pathway-major indexing. All pathways of one physical mineral share
  ! signed component stoichiometry in this manufactured test.
  nreactmin=2
  mintype=0
  associated=.FALSE.
  equilibrium=.FALSE.
  volmol=[3.0E-5_DP,4.0E-5_DP,5.0E-5_DP]
  mumin(1,1,:)=[-0.5_DP,2.0_DP,1.0_DP,0.0_DP]
  mumin(1,2,:)=[-0.5_DP,2.0_DP,1.0_DP,0.0_DP]
  mumin(1,3,:)=[0.0_DP,1.0_DP,0.5_DP,0.0_DP]
  mumin(2,:,:)=mumin(1,:,:)
  ! Deliberately DIFFERENT second pathway equilibrium constants. Those
  ! must not be used where reactionTope selects keqmin(1,k).
  alnk(1)=(DOT_PRODUCT(mumin(1,1,:),c%LnPrimaryActivity)+0.8_DP)/LOG(10.0_DP)
  alnk(2)=alnk(1)+10.0_DP
  alnk(3)=(DOT_PRODUCT(mumin(1,2,:),c%LnPrimaryActivity)-0.7_DP)/LOG(10.0_DP)
  alnk(4)=alnk(3)+10.0_DP
  alnk(5)=0.0_DP
  alnk(6)=10.0_DP
  as1=0.0_DP
  as1(ns+ng+1:,2)=alnk
  paths(1,1)%RateType=1
  paths(2,1)%RateType=5
  paths(1,2)%RateType=12
  paths(2,2)%RateType=13
  paths(1,3)%RateType=2
  paths(2,3)%RateType=3
  paths%Rate0=-5.0_DP
  paths%ActivationKcalMol=10.0_DP
  paths(1,1)%Power=MakeLegacyKineticTerms([iw,3_I4B],[0_I4B,1_I4B],[0.5_DP,0.2_DP])
  paths(1,2)%Inhibit=MakeLegacyKineticTerms([3_I4B],[0_I4B],[0.1_DP])
  paths(2,2)%Passivate=[LegacyKineticTerm(1_I4B,0_I4B,0.05_DP)]
  paths(2,2)%CrossAffinityMineral=1
  paths(1,3)%Monod=[LegacyKineticTerm(3_I4B,1_I4B,0.02_DP)]
  paths(1,3)%Inhibit=[LegacyKineticTerm(5_I4B,0_I4B,0.1_DP)]
  paths(2,3)%Power=[LegacyKineticTerm(5_I4B,0_I4B,0.2_DP)]

  CALL import(.FALSE.,LegacyRateLog10SI,paths,kin)
  CALL require(ierr==LegacyKineticsOK .AND. kin%Ready,'legacy log-rate import')
  CALL require(kin%nPath==nr .AND. kin%nMineral==nm,'flattened pathway dimensions')
  CALL require(ALL(kin%Template%Mechanism%EquilibriumIndex==[1,1,3,1,5,5]),'first and cross affinity rows')
  CALL require(ALL(kin%Template%Stoich(4,:)==mumin(2,2,:)),'cross affinity retains actual stoichiometry')
  CALL require(ALL(kin%Template%Mineral%MolarVolume==volmol),'no duplicate SI conversion')
  CALL close(kin%Template%Mechanism(1)%Law%Rate25,1.0E-5_DP,1.0E-5_DP,'log to linear coefficient')
  linear=paths
  linear%Rate0=1.0E-5_DP
  CALL import(.FALSE.,LegacyRateLinearSI,linear,linearKin)
  CALL require(ierr==LegacyKineticsOK,'already-converted rate import')
  CALL close(linearKin%Template%Mechanism(1)%Law%Rate25,1.0E-5_DP,1.0E-5_DP,'no second conversion')
  CALL import(.TRUE.,LegacyRateLog10SI,paths,fitKin)
  CALL require(ierr==LegacyKineticsOK,'temperature fit import')
  CALL require(ALL(fitKin%Template%Fit==as1(ns+ng+1:,:)),'fit row offsets')
  CALL require(kin%Template%Mechanism(1)%Power(1)%Coordinate==FactorActivity,'water uses activity')
  CALL require(kin%Template%Mechanism(1)%Power(2)%Coordinate==FactorComponentMolality,'total component activity power')
  CALL require(kin%Template%Mechanism(3)%Inhibit(1)%Coordinate==FactorSpeciesMolality,'species inhibition')
  CALL require(kin%Template%Mechanism(4)%Inhibit(1)%Coordinate==FactorOldMineralVolume,'lagged passivation')

  vol=[0.1_DP,0.0_DP,0.1_DP]
  vinit=vol
  vcond=vinit
  area=[10.0_DP,0.0_DP,5.0_DP]
  ain=[10.0_DP,7.0_DP,5.0_DP]
  iarea=[0_I4B,0_I4B,1_I4B]
  supply=1.0E-6_DP
  available=.TRUE.
  dt=1.0_DP
  CALL MapLegacyCellMinerals(kin,vol,area,ain,vinit,vcond,iarea,0.005_DP,.TRUE.,b,d,ierr)
  CALL require(ierr/=LegacyKineticsOK,'missing lagged supply must be rejected')
  CALL map(kin)
  CALL require(ierr==LegacyKineticsOK,'cell mineral mapping')
  CALL require(ALL(b%Mineral%OldVolumeFraction==vol),'accepted mineral volumes')
  CALL require(b%Mechanism(3)%ZeroAreaUnlessSupersaturated,'absent mineral guard')
  CALL checkRates(b,r)
  CALL close(r%LnOmega(1),-0.8_DP,1.0_DP,'first equilibrium')
  CALL close(r%LnOmega(2),-0.8_DP,1.0_DP,'second uses first equilibrium')
  CALL close(r%LnOmega(3),0.7_DP,1.0_DP,'precipitation equilibrium')
  CALL close(r%LnOmega(4),-0.8_DP,1.0_DP,'cross affinity')
  CALL close(r%ReactiveArea(1),0.05_DP,1.0_DP,'undersaturated bulk porosity damp')
  CALL close(r%ReactiveArea(3),7.0_DP,7.0_DP,'secondary mineral nucleation area')
  CALL require(r%ReactiveArea(4)==0.0_DP .AND. r%RawRates(4)==0.0_DP,'absent mineral no dissolution')
  CALL require(ALL(r%dRawRates(4,:)==0.0_DP),'inactive area derivative')
  CALL require(r%Rates(3)>0.0_DP .AND. r%TrialVolumeFraction(2)>0.0_DP,'secondary mineral can precipitate')
  CALL close(r%ReactiveArea(5),5.0_DP,5.0_DP,'Monod area override')
  CALL close(r%ReactiveArea(6),5.0_DP,5.0_DP,'irreversible area override')
  CALL require(r%SupplyLimited(3) .AND. .NOT.r%SupplyLimited(1),'precipitation-only supply limiter')
  CALL require(ALL(b%Mineral%OldVolumeFraction==vol),'Newton trial leaves accepted volume untouched')

  K25=1.0E-5_DP
  Ktemp=K25*EXP(10.0_DP/KineticGasConstantKcal*(1.0_DP/298.15_DP-1.0_DP/x(neq)))
  pref=EXP(0.5_DP*c%LnPrimaryActivity(iw))*c%ComponentMolality(3)**0.2_DP
  CALL close(r%RawRates(1),0.05_DP*Ktemp*pref*(EXP(-0.8_DP)-1.0_DP),1.0E-5_DP,'TST reference')
  pref=0.1_DP/(0.1_DP+c%SpeciesMolality(3))
  raw=Ktemp*pref*(EXP(0.7_DP)-1.0_DP)
  CALL close(r%RawRates(3),7.0_DP*raw*supply(3)/(raw+supply(3)),1.0E-5_DP,'inhibited capped precipitation')
  pref=c%ComponentMolality(3)/(c%ComponentMolality(3)+0.02_DP)*0.1_DP/(0.1_DP+c%SpeciesMolality(5))
  CALL close(r%RawRates(5),-5.0_DP*Ktemp*pref,1.0E-5_DP,'Monod reference')
  pref=EXP(0.2_DP*(c%LnSpecies(5)+c%LnGamma(5)))
  CALL close(r%RawRates(6),-5.0_DP*Ktemp*pref,1.0E-5_DP,'irreversible reference')
  transfer=0.0_DP
  DO m=1,nm
    transfer=transfer+(r%TrialVolumeFraction(m)-vol(m))/volmol(m)*mumin(1,m,:)
  END DO
  CALL require(MAXVAL(ABS(transfer+dt*r%Transfer))<1.0E-11_DP,'original component conservation incl H2O')
  CALL require(r%ReactionHeat==0.0_DP,'no invented reaction heat')

  ! Away from branch crossings the additional area selection has zero
  ! affinity derivative: finite-difference the complete reaction source.
  err=0.0_DP
  DO j=1,neq
    step=1.0E-6_DP*MAX(1.0_DP,ABS(x(j)))
    xp=x
    xm=x
    xp(j)=xp(j)+step
    xm(j)=xm(j)-step
    CALL EvaluateCellChemistry(a,xp,cp,ierr)
    CALL require(ierr==CellChemistryOK,'plus chemistry')
    CALL EvaluateCellChemistry(a,xm,cm,ierr)
    CALL require(ierr==CellChemistryOK,'minus chemistry')
    CALL EvaluateCellReactions(b,cp,dt,rp,ierr)
    CALL require(ierr==CellReactionsOK,'plus reaction')
    CALL EvaluateCellReactions(b,cm,dt,rm,ierr)
    CALL require(ierr==CellReactionsOK,'minus reaction')
    DO k=1,nc
      deriv=(rp%Transfer(k)-rm%Transfer(k))/(2.0_DP*step)
      scale=1.0E-10_DP+1.0E-4_DP*MAX(ABS(deriv),ABS(r%dTransfer(k,j)))
      err=MAX(err,ABS(deriv-r%dTransfer(k,j))/scale)
    END DO
  END DO
  WRITE(*,'(A,ES12.4)') 'Maximum scaled mineral-source Jacobian discrepancy: ',err
  CALL require(err<=1.0_DP,'legacy area and kinetics Jacobian')

  ! Simulate the live timestepper: update only the accepted inventory,
  ! without rebuilding the mechanisms or changing the initial guard.
  b%Mineral(2)%OldVolumeFraction=0.01_DP
  CALL checkRates(b,rp)
  CALL close(rp%ReactiveArea(4),7.0_DP,7.0_DP,'live secondary mineral dissolves after precipitation')
  CALL require(rp%RawRates(4)<0.0_DP,'live undersaturated secondary dissolution')
  ! Following full depletion, the same guard suppresses dissolution again.
  b%Mineral(2)%OldVolumeFraction=0.0_DP
  CALL checkRates(b,rp)
  CALL require(rp%ReactiveArea(4)==0.0_DP .AND. rp%RawRates(4)==0.0_DP,'depleted secondary guard')
  CALL require(rp%Rates(3)>0.0_DP,'depleted secondary may nucleate again')

  ! Initially absent mineral has precipitated. The same input BSA remains
  ! its kinetic area, even if separately updated area is much smaller.
  vol(2)=0.01_DP
  area(2)=0.3_DP
  CALL map(fitKin)
  CALL require(ierr==LegacyKineticsOK,'temperature-dependent cell mapping')
  CALL checkRates(b,r)
  CALL close(r%ReactiveArea(4),7.0_DP,7.0_DP,'formerly absent mineral retains input BSA')
  CALL require(r%RawRates(4)<0.0_DP,'dissolution now possible')
  CALL close(r%Prefactor(4),0.05_DP/(0.05_DP+vol(1)),1.0_DP,'lagged mineral passivation')
  CALL require(b%Mechanism(4)%ZeroAreaUnlessSupersaturated,'persistent secondary inventory guard')

  ! Recompute BSA and SSA only after acceptance, not within Newton.
  volnew=[0.025_DP,0.0025_DP,0.02_DP]
  wtmin=[100.0_DP,125.0_DP,150.0_DP]
  ssa=[0.0_DP,0.0_DP,0.1_DP]
  threshold=[0.0_DP,0.0_DP,0.0_DP]
  oldArea=area
  CALL RefreshLegacyMineralAreas(volnew,vinit,ain,ssa,wtmin,volmol,threshold,iarea,area,d,ierr)
  CALL require(ierr==LegacyKineticsOK,'accepted-step area update')
  CALL close(area(1),ain(1)*(0.025_DP/0.1_DP)**0.6666_DP,10.0_DP,'BSA scaling')
  CALL close(area(2),ain(2)*(0.0025_DP/0.01_DP)**0.6666_DP,7.0_DP,'secondary BSA reference')
  CALL close(area(3),volnew(3)*ssa(3)*wtmin(3)/volmol(3),10000.0_DP,'SSA conversion')
  threshold(3)=0.03_DP
  vinit(3)=0.0_DP
  CALL RefreshLegacyMineralAreas(volnew,vinit,ain,ssa,wtmin,volmol,threshold,iarea,area,d,ierr)
  CALL require(ierr==LegacyKineticsOK,'secondary SSA threshold')
  CALL close(area(3),threshold(3)*ssa(3)*wtmin(3)/volmol(3),10000.0_DP,'threshold used')

  ! Attach cell-specific mineral data in x-fastest order, atomically.
  ALLOCATE(g%Cell(2))
  DO k=1,2
    g%Cell(k)%Chemistry=a
  END DO
  cond(:,1,1)=[2_I4B,1_I4B]
  vc(:,1)=vcond
  vc(:,2)=vcond
  iareaCond(:,1)=iarea
  iareaCond(:,2)=iarea
  gv(:,1,1,1)=vol
  gv(:,2,1,1)=volnew
  ga(:,1,1,1)=area
  ga(:,2,1,1)=area*2.0_DP
  gai(:,1,1,1)=ain
  gai(:,2,1,1)=ain
  gvi(:,1,1,1)=vinit
  gvi(:,2,1,1)=vinit
  pf=1.0_DP
  CALL MapLegacyGridMinerals(kin,cond,gv,ga,gai,gvi,vc,iareaCond,pf,.FALSE.,g,d,ierr)
  CALL require(ierr==LegacyKineticsOK,'attach mineral data to grid')
  CALL require(ALL(g%Cell(2)%Minerals%Mineral%OldVolumeFraction==volnew),'grid x-fastest order')
  gv(1,2,1,1)=-1.0_DP
  gv(1,1,1,1)=0.02_DP
  CALL MapLegacyGridMinerals(kin,cond,gv,ga,gai,gvi,vc,iareaCond,pf,.FALSE.,g,d,ierr)
  CALL require(ierr/=LegacyKineticsOK .AND. ALL(d%CellXYZ==[2,1,1]),'invalid second cell diagnostic')
  CALL require(ALL(g%Cell(1)%Minerals%Mineral%OldVolumeFraction==vol),'entire grid rollback')

  ! Rejected imports must not replace a previously valid template.
  paths(1,3)%SelfMineralMonod=.TRUE.
  CALL import(.FALSE.,LegacyRateLog10SI,paths,kin)
  CALL require(ierr==LegacyKineticsUnsupported .AND. kin%Ready,'unsupported self-mineral Monod')
  paths(1,3)%SelfMineralMonod=.FALSE.
  paths(1,3)%RateType=8
  CALL import(.FALSE.,LegacyRateLog10SI,paths,kin)
  CALL require(ierr==LegacyKineticsUnsupported .AND. kin%Ready,'biomass rejected')
  CALL require(kin%Template%Mechanism(5)%Law%RateType==2,'template rollback')
  WRITE(*,'(A)') 'PASS: legacy mineral rates, affinity mapping, area rules, component conservation, Jacobian and grid rollback.'

CONTAINS
  SUBROUTINE import(fit,rep,p,k)
    LOGICAL, INTENT(IN) :: fit
    INTEGER(I4B), INTENT(IN) :: rep
    TYPE(LegacyMineralPath), INTENT(IN) :: p(:,:)
    TYPE(LegacyMineralKinetics), INTENT(INOUT) :: k
    CALL ImportLegacyMineralKinetics(nreactmin,mumin,alnk,as1,ns,ng,fit,rep,volmol,mintype, &
         associated,equilibrium,p,.FALSE.,k,d,ierr)
    IF (ierr/=LegacyKineticsOK) WRITE(*,*) 'Import diagnostic:',ierr,TRIM(d%FailedStage),d%Mineral,d%Path,d%Term
  END SUBROUTINE

  SUBROUTINE map(k)
    TYPE(LegacyMineralKinetics), INTENT(IN) :: k
    CALL MapLegacyCellMinerals(k,vol,area,ain,vinit,vcond,iarea,0.005_DP,.TRUE.,b,d,ierr,available,supply)
    IF (ierr/=LegacyKineticsOK) WRITE(*,*) 'Cell map diagnostic:',ierr,TRIM(d%FailedStage),d%Mineral,d%Path
  END SUBROUTINE

  SUBROUTINE checkRates(b,r)
    TYPE(CellReactionData), INTENT(IN) :: b
    TYPE(CellReactionResult), INTENT(OUT) :: r
    CALL EvaluateCellReactions(b,c,dt,r,ierr)
    IF (ierr/=CellReactionsOK) WRITE(*,*) 'Rate diagnostic:',ierr,TRIM(r%FailedKernel),r%KernelError,r%FailedMechanism
    CALL require(ierr==CellReactionsOK .AND. r%Ready,'evaluate mapped mineral kinetics')
  END SUBROUTINE

  SUBROUTINE require(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',message
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE close(value,want,scale,message)
    REAL(DP), INTENT(IN) :: value,want,scale
    CHARACTER(*), INTENT(IN) :: message
    IF (ABS(value-want)>1.0E-9_DP*MAX(ABS(want),scale)) THEN
      WRITE(*,*) 'Actual/expected: ',value,want
      CALL require(.FALSE.,message)
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseLegacyKinetics
