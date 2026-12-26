PROGRAM TestMultiphaseCellReactions
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions
  USE MultiphaseReactionKinetics, ONLY: RateTST,RateMonod,RateTSTPassivation,KineticGasConstantKcal
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseThermalJacobian, ONLY: BuildThermalLocalJacobianBlock,ThermalJacobianOK
  USE MultiphaseResidual, ONLY: EvaluateCellResidual,MultiphaseResidualOK
  USE EnergyBalance, ONLY: EvaluateEnergyCellResidual,EnergyBalanceOK
  IMPLICIT NONE

  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,nr=5,nm=3
  REAL(DP), PARAMETER :: h=1.0E-4_DP,vol=0.7_DP,dtSec=12.0_DP
  REAL(DP), PARAMETER :: columnScale(neq)=[0.2_DP,1.0E5_DP,0.2_DP,0.5_DP,0.3_DP,0.1_DP,0.05_DP,15.0_DP]
  REAL(DP), PARAMETER :: omega0(nr)=[-0.8_DP,0.8_DP,-1.3_DP,0.7_DP,0.6_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellReactionData) :: b,noMinerals,bad
  TYPE(CellChemistryResult) :: c,plus,minus,old
  TYPE(CellReactionResult) :: r,rp,rm,rzero,rbad
  REAL(DP) :: x(neq),xOld(neq),step(neq),block(neq,neq),nonreactive(neq,neq),fp(neq),fm(neq)
  REAL(DP) :: oldVF(nm),refPref,refRate,refRaw,refK,refDF,cp,sw,temp,ln10,maxerr
  REAL(DP) :: mineralChange(nc),added(neq,neq)
  INTEGER(I4B) :: ierr
  INTEGER :: scenario,j,k,l,m
  maxerr=0.0_DP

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
  xOld=x
  xOld(1)=xOld(1)+0.05_DP
  xOld(iw)=xOld(iw)-1.0E4_DP
  xOld(neq)=xOld(neq)-2.0_DP
  CALL chemistry(xOld,old)

  ! Two physical minerals, five interleaved mechanisms, and one inert solid.
  ! Manufactured signed component stoichiometry (not real mineral data).
  ! Both mineral families consume H2O on precipitation. Mineral 1 has two
  ! dissolution pathways and a weak precipitation pathway.
  ALLOCATE(b%Mineral(nm),b%Mechanism(nr),b%Stoich(nr,nc),b%Log10K(nr),b%Fit(nr,5))
  b%Mineral(1)=CellMineralInventory(0.03_DP,3.0E-5_DP)
  b%Mineral(2)=CellMineralInventory(0.02_DP,4.0E-5_DP)
  b%Mineral(3)=CellMineralInventory(0.10_DP,5.0E-5_DP)
  b%UseEquilibriumFit=.TRUE.
  b%Log10K=0.0_DP
  temp=x(neq)
  ln10=LOG(10.0_DP)
  DO k=1,nr
    m=1+MOD(k+1,2)
    b%Mechanism(k)%MineralIndex=m
    IF (m==1) THEN
      b%Stoich(k,:)=[-0.5_DP,2.0_DP,1.0_DP,0.0_DP]
      b%Mechanism(k)%DeltaHRef=-35000.0_DP
      b%Mechanism(k)%DeltaCp=25.0_DP
    ELSE
      b%Stoich(k,:)=[0.0_DP,1.0_DP,0.5_DP,0.0_DP]
      b%Mechanism(k)%DeltaHRef=-65000.0_DP
      b%Mechanism(k)%DeltaCp=50.0_DP
    END IF
    ! Explicit equilibrium-row mapping (reordered rows).
    l=nr+1-k
    b%Mechanism(k)%EquilibriumIndex=l
    b%Fit(l,:)=[0.15_DP,0.0_DP,0.001_DP,10.0_DP,100.0_DP]
    b%Fit(l,2)=(DOT_PRODUCT(b%Stoich(k,:),c%LnPrimaryActivity)-omega0(k))/ln10- &
         b%Fit(l,1)*LOG(temp)-b%Fit(l,3)*temp-b%Fit(l,4)/temp-b%Fit(l,5)/temp**2
    b%Mechanism(k)%Law%ActivationKcalMol=10.0_DP
    b%Mechanism(k)%BaseArea=10.0_DP
  END DO
  b%Mechanism(1)%Law%Rate25=4.0E-4_DP
  b%Mechanism(1)%WettingExponent=1.3_DP
  b%Mechanism(1)%Power=[ReactionFactor(FactorActivity,iw,0.5_DP,0.0_DP), &
                        ReactionFactor(FactorComponentMolality,3,0.2_DP,0.0_DP)]
  b%Mechanism(2)%Law%Rate25=1.0E-3_DP
  b%Mechanism(2)%Law%UseDiffusionLimit=.TRUE.
  b%Mechanism(2)%SupplyAvailable=.TRUE.
  b%Mechanism(2)%SupplyLimit=2.0E-4_DP
  b%Mechanism(3)%Law%RateType=RateMonod
  b%Mechanism(3)%Law%Rate25=5.0E-4_DP
  b%Mechanism(3)%WettingExponent=0.7_DP
  b%Mechanism(3)%Monod=[ReactionFactor(FactorSpeciesMolality,3,0.02_DP,0.0_DP)]
  b%Mechanism(3)%Inhibit=[ReactionFactor(FactorSpeciesMolality,5,0.1_DP,0.0_DP)]
  b%Mechanism(4)%Law%RateType=RateTSTPassivation
  b%Mechanism(4)%Law%Rate25=5.0E-4_DP
  b%Mechanism(4)%Power=[ReactionFactor(FactorActivity,5,0.2_DP,0.0_DP)]
  b%Mechanism(4)%Inhibit=[ReactionFactor(FactorOldMineralVolume,1,0.05_DP,0.0_DP)]
  b%Mechanism(5)%Law%Rate25=1.0E-5_DP
  b%Mechanism(5)%BaseArea=5.0_DP

  ! First exercise the exact no-reaction path. It must not create a source.
  ALLOCATE(noMinerals%Mineral(0),noMinerals%Mechanism(0),noMinerals%Stoich(0,nc), &
           noMinerals%Log10K(0),noMinerals%Fit(0,5))
  CALL EvaluateCellReactions(noMinerals,c,dtSec,rzero,ierr)
  CALL require(ierr==CellReactionsOK .AND. rzero%Ready,'empty mineral system')
  CALL require(ALL(rzero%Transfer==0.0_DP) .AND. ALL(rzero%dTransfer==0.0_DP) .AND. &
       rzero%ReactionHeat==0.0_DP .AND. ALL(rzero%dReactionHeat==0.0_DP),'empty source')

  DO scenario=1,2
    IF (scenario==2) b%Mineral(1)%OldVolumeFraction=1.0E-7_DP
    oldVF=b%Mineral%OldVolumeFraction
    CALL chemistry(x,c)
    CALL BuildThermalLocalJacobianBlock(c%Layout,c%Flow,c%Direction,c%Energy,c%EnergyDirection, &
        vol,dtSec,nonreactive,ierr)
    CALL require(ierr==ThermalJacobianOK,'nonreactive Jacobian')
    CALL reactions(c,r)
    CALL check(r%LnOmega,omega0,1.0_DP,'affinity and equilibrium-row mapping')
    CALL require(r%SupplyLimited(2) .AND. .NOT.r%SupplyLimited(1),'precipitation-only supply limit')
    CALL require(r%RawRates(1)<0.0_DP .AND. r%RawRates(3)<0.0_DP .AND. &
        r%RawRates(5)>0.0_DP .AND. r%Rates(2)>0.0_DP,'mixed reaction signs')
    CALL require(r%Depleted(1) .EQV. (scenario==2),'expected depletion branch')
    CALL require(.NOT.ANY(r%Depleted(2:)),'other minerals not depleted')
    CALL require(ALL(b%Mineral%OldVolumeFraction==oldVF),'accepted mineral inventory unchanged')

    ! Independent rate reference for water activity and total component
    ! dependence; no additional phi*Sw scaling.
    sw=1.0_DP-x(nc+3)
    refPref=EXP(0.5_DP*x(nc+2))*c%ComponentMolality(3)**0.2_DP
    refK=b%Mechanism(1)%Law%Rate25*EXP(10.0_DP/KineticGasConstantKcal*(1.0_DP/298.15_DP-1.0_DP/temp))
    refRate=10.0_DP*sw**1.3_DP*refK*refPref*(EXP(omega0(1))-1.0_DP)
    CALL check([r%RawRates(1)],[refRate],1.0E-8_DP,'water/activity/total prefactor')
    refK=b%Mechanism(2)%Law%Rate25*EXP(10.0_DP/KineticGasConstantKcal*(1.0_DP/298.15_DP-1.0_DP/temp))
    refRaw=refK*(EXP(omega0(2))-1.0_DP)
    refDF=b%Mechanism(2)%SupplyLimit
    CALL check([r%RawRates(2)],[10.0_DP*refRaw*refDF/(refRaw+refDF)],1.0E-8_DP,'diffusion-limited rate')
    refPref=c%SpeciesMolality(3)/(0.02_DP+c%SpeciesMolality(3))*0.1_DP/(0.1_DP+c%SpeciesMolality(5))
    CALL check([r%Prefactor(3)],[refPref],1.0E-8_DP,'Monod and inhibition')
    refPref=EXP(0.2_DP*(c%LnSpecies(5)+c%LnGamma(5)))*0.05_DP/(0.05_DP+oldVF(1))
    CALL check([r%Prefactor(4)],[refPref],1.0E-8_DP,'secondary activity and lagged passivation')
    IF (scenario==2) THEN
      CALL require(r%TrialVolumeFraction(1)==0.0_DP,'no negative mineral inventory')
      CALL check([r%Rates(1)/r%Rates(3)],[r%RawRates(1)/r%RawRates(3)],1.0_DP,'parallel mechanism depletion ratio')
      CALL check([r%Rates(5)],[r%RawRates(5)],1.0E-8_DP,'precipitation preserved in depletion')
    ELSE
      CALL check(r%Rates,r%RawRates,1.0E-8_DP,'unlimited inventory')
    END IF
    DO m=1,nm
      CALL check([r%TrialVolumeFraction(m)], &
           [oldVF(m)+dtSec*b%Mineral(m)%MolarVolume*SUM(r%Rates,MASK=b%Mechanism%MineralIndex==m)], &
           1.0E-6_DP,'mineral volume balance')
    END DO
    ! Independent solid/mobile conservation check, including ikh2o.
    mineralChange=(r%TrialVolumeFraction(1)-oldVF(1))/b%Mineral(1)%MolarVolume*b%Stoich(1,:)+ &
                  (r%TrialVolumeFraction(2)-oldVF(2))/b%Mineral(2)%MolarVolume*b%Stoich(2,:)
    CALL check(mineralChange+dtSec*r%Transfer,0.0_DP*mineralChange,1.0E-5_DP,'solid/mobile component balance')
    IF (scenario==2) CALL require(r%Transfer(iw)<0.0_DP,'net water consumption')
    CALL check([r%ReactionHeat],[-SUM((b%Mechanism%DeltaHRef+b%Mechanism%DeltaCp*(temp-298.15_DP))*r%Rates)], &
        1.0_DP,'reaction heat sign and units')
    IF (scenario==2) CALL require(r%ReactionHeat>0.0_DP,'net exothermic heat')

    ! Attach source derivatives twice; assignment must be idempotent.
    CALL AttachCellReactionDerivatives(c,r,ierr)
    CALL require(ierr==CellReactionsOK,'attach source derivatives')
    CALL AttachCellReactionDerivatives(c,r,ierr)
    CALL require(ierr==CellReactionsOK,'reattach source derivatives')
    CALL BuildThermalLocalJacobianBlock(c%Layout,c%Flow,c%Direction,c%Energy,c%EnergyDirection, &
        vol,dtSec,block,ierr)
    CALL require(ierr==ThermalJacobianOK,'reactive Jacobian')
    added=0.0_DP
    added(:nc,:)=-vol*r%dTransfer
    added(neq,:)=-vol*r%dReactionHeat
    CALL check(RESHAPE(block-nonreactive,[neq*neq]),RESHAPE(added,[neq*neq]),1.0E-5_DP, &
        'mass/heat source block including pressure row and temperature column')
    DO j=1,neq
      step=0.0_DP
      step(j)=h*columnScale(j)
      CALL chemistry(x+step,plus)
      CALL chemistry(x-step,minus)
      CALL reactions(plus,rp)
      CALL reactions(minus,rm)
      CALL require(ALL(rp%Depleted .EQV. r%Depleted) .AND. ALL(rm%Depleted .EQV. r%Depleted), &
          'finite difference stays on depletion branch')
      CALL check(r%dRawRates(:,j)*columnScale(j),(rp%RawRates-rm%RawRates)/(2*h),1.0E-7_DP,'raw rate derivative')
      CALL check(r%dRates(:,j)*columnScale(j),(rp%Rates-rm%Rates)/(2*h),1.0E-7_DP,'limited rate derivative')
      CALL check(r%dTrialVolumeFraction(:,j)*columnScale(j), &
          (rp%TrialVolumeFraction-rm%TrialVolumeFraction)/(2*h),1.0E-6_DP,'trial mineral volume derivative')
      CALL check(r%dTransfer(:,j)*columnScale(j),(rp%Transfer-rm%Transfer)/(2*h),1.0E-7_DP,'component transfer derivative')
      CALL check([r%dReactionHeat(j)*columnScale(j)],[(rp%ReactionHeat-rm%ReactionHeat)/(2*h)],1.0E-2_DP,'reaction heat derivative')
      CALL residual(plus,rp,fp)
      CALL residual(minus,rm,fm)
      CALL check(block(:,j)*columnScale(j),(fp-fm)/(2*h),1.0_DP,'complete reactive thermal Jacobian')
    END DO
    CALL require(ALL(b%Mineral%OldVolumeFraction==oldVF),'all perturbations preserve accepted state')
    WRITE(*,'(A,I0,A,L1,A,ES12.4,A,ES12.4)') 'Reaction scenario ',scenario,': depleted=',r%Depleted(1), &
        ', H2O transfer=',r%Transfer(iw),', heat=',r%ReactionHeat
  END DO

  ! Unsupported rate and invalid factor index must fail; no alteration of
  ! the successful attached derivatives when the failed result is passed in.
  bad=b
  bad%Mechanism(1)%Law%RateType=10
  CALL EvaluateCellReactions(bad,c,dtSec,rbad,ierr)
  CALL require(ierr/=CellReactionsOK .AND. .NOT.rbad%Ready,'unsupported rate rejected')
  CALL AttachCellReactionDerivatives(c,rbad,ierr)
  CALL require(ierr/=CellReactionsOK,'failed result not attached')
  CALL check(c%Direction(neq)%dTransfer,r%dTransfer(:,neq),1.0E-7_DP,'previous successful derivatives intact')
  bad=b
  bad%Mechanism(1)%Power(1)%Index=999
  CALL EvaluateCellReactions(bad,c,dtSec,rbad,ierr)
  CALL require(ierr/=CellReactionsOK .AND. .NOT.rbad%Ready,'invalid factor index rejected')

  WRITE(*,'(A,ES12.4)') 'Maximum scaled reactive cell Jacobian discrepancy: ',maxerr
  WRITE(*,'(A)') 'PASS: integrated mineral rates, grouped depletion, H2O balance, reaction heat and coupled Jacobian.'

CONTAINS
  SUBROUTINE chemistry(v,state)
    REAL(DP), INTENT(IN) :: v(:)
    TYPE(CellChemistryResult), INTENT(OUT) :: state
    INTEGER(I4B) :: err
    CALL EvaluateCellChemistry(a,v,state,err)
    IF (err/=CellChemistryOK) THEN
      WRITE(*,*) 'Cell chemistry failed: ',TRIM(state%FailedKernel),state%KernelError
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE reactions(state,result)
    TYPE(CellChemistryResult), INTENT(IN) :: state
    TYPE(CellReactionResult), INTENT(OUT) :: result
    INTEGER(I4B) :: err
    CALL EvaluateCellReactions(b,state,dtSec,result,err)
    IF (err/=CellReactionsOK) THEN
      WRITE(*,*) 'Cell reactions failed: ',TRIM(result%FailedKernel),result%KernelError, &
           ' mineral=',result%FailedMineral,' mechanism=',result%FailedMechanism
      ERROR STOP 1
    END IF
    CALL require(result%Ready,'reactive trial ready')
  END SUBROUTINE

  SUBROUTINE residual(state,result,f)
    TYPE(CellChemistryResult), INTENT(IN) :: state
    TYPE(CellReactionResult), INTENT(IN) :: result
    REAL(DP), INTENT(OUT) :: f(neq)
    REAL(DP) :: zero(nc)
    INTEGER(I4B) :: err
    zero=0.0_DP
    CALL EvaluateCellResidual(vol,dtSec,state%MobileInventory,old%MobileInventory,zero,result%Transfer,zero,f(:nc),err)
    CALL require(err==MultiphaseResidualOK,'reactive mass residual')
    f(nc+1:nc+2)=state%Closure%Residual
    f(nc+3)=state%Phase%ConstraintResidual
    CALL EvaluateEnergyCellResidual(vol,dtSec,state%EnergyDensity,old%EnergyDensity,0.0_DP, &
         result%ReactionHeat,0.0_DP,f(neq),err)
    CALL require(err==EnergyBalanceOK,'reactive energy residual')
  END SUBROUTINE

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 2
    END IF
  END SUBROUTINE

  SUBROUTINE check(actual,reference,floor,label)
    REAL(DP), INTENT(IN) :: actual(:),reference(:),floor
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP) :: err
    err=MAXVAL(ABS(actual-reference)/(1.0E-5_DP*MAX(floor,ABS(actual),ABS(reference))))
    maxerr=MAX(maxerr,err)
    IF (err>1.0_DP) THEN
      WRITE(*,'(A,ES14.5)') 'FAIL: '//label//' scaled discrepancy: ',err
      WRITE(*,*) 'actual: ',actual
      WRITE(*,*) 'reference: ',reference
      ERROR STOP 3
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseCellReactions
