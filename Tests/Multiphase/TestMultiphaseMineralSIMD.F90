PROGRAM TestMultiphaseMineralSIMD
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult
  USE MultiphaseCellReactions
  USE MultiphaseReactionKinetics, ONLY: RateTST,RateMonod,RateTSTPassivation, &
      EvaluateMineralSupplyLimit,ReactionKineticsOK,MineralRateResult,MineralRateLaw,EvaluateMineralRate
  USE MultiphaseThermalJacobian, ONLY: InitializeMultiphaseThermalLayout,ThermalJacobianOK
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=5,ns=9,neq=nc+4,nr=7,nm=5,iw=2
  REAL(DP), PARAMETER :: dt=12.0_DP,h=1.0E-5_DP,rtol=2.0E-12_DP
  REAL(DP), PARAMETER :: omega(nr)=[-0.8_DP,0.7_DP,-1.2_DP,0.3_DP,0.4_DP,-0.6_DP,0.2_DP]
  INTEGER, PARAMETER :: mapping(nr)=[1,2,1,3,2,4,4]
  TYPE(CellReactionData) :: a,empty
  TYPE(CellChemistryResult) :: c,cp,cm
  TYPE(CellReactionResult) :: r,ref,v,rp,rm
  INTEGER(I4B) :: ierr
  INTEGER :: i,j,k,scenario
  REAL(DP) :: maxError,scale,dtheta
  maxError=0.0_DP
  CALL InitializeMultiphaseThermalLayout(INT(nc,I4B),0_I4B,0_I4B,0_I4B,INT(iw,I4B),c%Layout,ierr)
  CALL require(ierr==ThermalJacobianOK,'layout')
  c%Ready=.TRUE.
  c%Energy%TemperatureK=333.15_DP
  c%Flow%GasSaturation=0.2_DP
  ALLOCATE(c%LnPrimaryActivity(nc),c%LnSpecies(ns),c%LnGamma(ns),c%SpeciesMolality(ns),c%ComponentMolality(nc), &
      c%dLnPrimaryActivity(nc,neq),c%dLnSpecies(ns,neq),c%dLnGamma(ns,neq),c%dSpeciesMolality(ns,neq), &
      c%dComponentMolality(nc,neq),c%Direction(neq),c%EnergyDirection(neq))
  DO i=1,ns
    c%LnSpecies(i)=-REAL(i,DP)
    IF (i==3) c%LnSpecies(i)=LOG(1.0E-80_DP)
    c%LnGamma(i)=-0.01_DP*i
    c%SpeciesMolality(i)=EXP(c%LnSpecies(i))
  END DO
  c%LnPrimaryActivity=c%LnSpecies(:nc)+c%LnGamma(:nc)
  c%ComponentMolality=c%SpeciesMolality(:nc)+0.001_DP
  DO j=1,neq
    DO i=1,ns
      c%dLnSpecies(i,j)=0.01_DP*REAL(MOD(i*j,7)-3,DP)
      c%dLnGamma(i,j)=0.02_DP*REAL(MOD(i+j,9)-4,DP)
    END DO
    c%dLnPrimaryActivity(:,j)=c%dLnSpecies(:nc,j)+c%dLnGamma(:nc,j)
    c%dSpeciesMolality(:,j)=c%SpeciesMolality*c%dLnSpecies(:,j)
    c%dComponentMolality(:,j)=0.1_DP*c%ComponentMolality*c%dLnSpecies(:nc,j)
    c%EnergyDirection(j)%dTemperatureK=MERGE(1.0_DP,0.0_DP,j==neq)
    c%Direction(j)%dGasSaturation=MERGE(1.0_DP,0.0_DP,j==neq-1)
  END DO
  ALLOCATE(a%Mineral(nm),a%Mechanism(nr),a%Stoich(nr,nc),a%Log10K(nr),a%Fit(nr,5))
  a%UseEquilibriumFit=.TRUE.
  a%Log10K=0.0_DP
  a%Fit=0.0_DP
  DO i=1,nm
    a%Mineral(i)=CellMineralInventory(0.02_DP,3.0E-5_DP)
  END DO
  DO k=1,nr
    a%Mechanism(k)%MineralIndex=mapping(k)
    a%Mechanism(k)%EquilibriumIndex=k
    a%Mechanism(k)%Law%Rate25=1.0E-3_DP
    a%Mechanism(k)%Law%ActivationKcalMol=3.0_DP
    a%Mechanism(k)%BaseArea=10.0_DP
    a%Mechanism(k)%WettingExponent=0.3_DP
    a%Mechanism(k)%DeltaHRef=-1.0E4_DP*k
    a%Mechanism(k)%DeltaCp=2.0_DP*k
    DO i=1,nc
      a%Stoich(k,i)=0.5_DP*REAL(MOD(i*k,7)-3,DP)
    END DO
    a%Fit(k,3)=1.0E-4_DP
    a%Fit(k,2)=(DOT_PRODUCT(a%Stoich(k,:),c%LnPrimaryActivity)-omega(k))/LOG(10.0_DP)- &
         a%Fit(k,3)*c%Energy%TemperatureK
  END DO
  a%Mechanism(1)%Power=[ReactionFactor(FactorActivity,3,0.01_DP,0.0_DP), &
                        ReactionFactor(FactorComponentMolality,1,0.5_DP,0.0_DP)]
  a%Mechanism(2)%Law%UseDiffusionLimit=.TRUE.
  a%Mechanism(2)%SupplyAvailable=.TRUE.
  a%Mechanism(2)%SupplyLimit=2.0E-5_DP
  a%Mechanism(3)%Law%RateType=RateMonod
  a%Mechanism(3)%Monod=[ReactionFactor(FactorSpeciesMolality,1,0.1_DP,0.0_DP)]
  a%Mechanism(4)%Law%RateType=RateTSTPassivation
  a%Mechanism(4)%Power=[ReactionFactor(FactorActivity,6,0.25_DP,0.0_DP)]
  a%Mechanism(4)%Inhibit=[ReactionFactor(FactorOldMineralVolume,2,0.02_DP,0.0_DP)]
  ! Exactly absent secondary mineral must be inactive for dissolution,
  ! yet permitted to precipitate; it can dissolve after accepted growth.
  a%Mechanism(6)%ZeroAreaUnlessSupersaturated=.TRUE.
  a%Mechanism(7)%ZeroAreaUnlessSupersaturated=.TRUE.
  DO scenario=1,3
    a%Mineral(1)%OldVolumeFraction=0.02_DP
    IF (scenario==2) a%Mineral(1)%OldVolumeFraction=1.0E-9_DP
    a%Mineral(4)%OldVolumeFraction=0.0_DP
    IF (scenario==3) a%Mineral(4)%OldVolumeFraction=0.01_DP
    CALL EvaluateCellReactions(a,c,dt,ref,ierr,UseOptimizedDerivatives=.FALSE.)
    CALL require(ierr==CellReactionsOK .AND. ref%Ready,'scalar derivatives')
    CALL EvaluateCellReactions(a,c,dt,r,ierr)
    CALL require(ierr==CellReactionsOK .AND. r%Ready,'optimized derivatives')
    CALL EvaluateCellReactions(a,c,dt,v,ierr,BuildDerivatives=.FALSE.)
    CALL require(ierr==CellReactionsOK .AND. v%Ready,'residual-only')
    CALL require(ALL(r%RawRates==ref%RawRates) .AND. ALL(r%Rates==ref%Rates),'same scalar rates')
    CALL require(ALL(r%Rates==v%Rates) .AND. ALL(r%TrialVolumeFraction==v%TrialVolumeFraction),'same value-only inventory')
    CALL require(ALL(r%Transfer==ref%Transfer) .AND. r%ReactionHeat==ref%ReactionHeat,'same value transfer and heat')
    CALL require(ALL(r%Depleted .EQV. ref%Depleted),'same depletion')
    CALL require(ALL(r%SupplyLimited .EQV. ref%SupplyLimited),'same supply limit')
    CALL require(r%SupplyLimited(2),'exercise precipitation supply')
    IF (scenario==2) CALL require(r%Depleted(1),'exercise grouped depletion')
    IF (scenario<3) THEN
      CALL require(r%RawRates(6)==0.0_DP .AND. ALL(r%dRawRates(6,:)==0.0_DP),'inactive secondary mineral')
    ELSE
      CALL require(r%RawRates(6)<0.0_DP,'secondary mineral dissolution')
    END IF
    DO j=1,neq
      CALL compare(r%dRawRates(:,j),ref%dRawRates(:,j),'raw Jacobian')
      CALL compare(r%dRates(:,j),ref%dRates(:,j),'limited Jacobian')
      CALL compare(r%dTrialVolumeFraction(:,j),ref%dTrialVolumeFraction(:,j),'inventory Jacobian')
      CALL compare(r%dTransfer(:,j),ref%dTransfer(:,j),'component source Jacobian')
      CALL compare([r%dReactionHeat(j)],[ref%dReactionHeat(j)],'heat source Jacobian')
      cp=c
      cm=c
      CALL perturb(cp,j,h)
      CALL perturb(cm,j,-h)
      CALL EvaluateCellReactions(a,cp,dt,rp,ierr,BuildDerivatives=.FALSE.)
      CALL require(ierr==CellReactionsOK,'positive FD')
      CALL EvaluateCellReactions(a,cm,dt,rm,ierr,BuildDerivatives=.FALSE.)
      CALL require(ierr==CellReactionsOK,'negative FD')
      CALL fdcheck((rp%Transfer-rm%Transfer)/(2*h),r%dTransfer(:,j),'source finite difference')
      CALL fdcheck([(rp%ReactionHeat-rm%ReactionHeat)/(2*h)],[r%dReactionHeat(j)],'heat finite difference')
      CALL fdcheck((rp%TrialVolumeFraction-rm%TrialVolumeFraction)/(2*h),r%dTrialVolumeFraction(:,j), &
          'volume fraction finite difference')
    END DO
  END DO
  CALL checkImplicitSupply()
  CALL checkBidirectionalSupply()
  ALLOCATE(empty%Mineral(0),empty%Mechanism(0),empty%Stoich(0,nc),empty%Log10K(0),empty%Fit(0,5))
  CALL EvaluateCellReactions(empty,c,dt,r,ierr)
  CALL require(ierr==CellReactionsOK .AND. r%Ready,'empty minerals')
  CALL require(ALL(r%dTransfer==0.0_DP),'zero empty sources')
  WRITE(*,'(A,ES12.4)') 'Maximum scalar/optimized scaled difference: ',maxError
  PRINT *, 'PASS: mineral SIMD, mixed pathways, depletion, supply, secondary dissolution, trace factors, FD and empty minerals.'
CONTAINS
  SUBROUTINE checkImplicitSupply()
    TYPE(CellReactionData) :: b,fixed
    TYPE(CellChemistryResult) :: q,qp,qm
    TYPE(CellReactionResult) :: x,y,z,xp,xm
    TYPE(MineralRateResult) :: partial
    REAL(DP) :: cap,slope,expected,fd
    INTEGER(I4B) :: code,lim
    INTEGER :: branch,j
    ALLOCATE(b%Mineral(1),b%Mechanism(1),b%Stoich(1,nc),b%Log10K(1),b%Fit(1,5))
    b%Mineral(1)=CellMineralInventory(0.02_DP,3.0E-5_DP)
    b%Mechanism(1)=a%Mechanism(2)
    b%Mechanism(1)%MineralIndex=1
    b%Mechanism(1)%EquilibriumIndex=1
    b%Mechanism(1)%Law%UseDiffusionLimit=.TRUE.
    b%Mechanism(1)%SupplyAvailable=.FALSE.
    b%Mechanism(1)%SupplyLimit=0.0_DP
    b%Stoich(1,:)=[1.0_DP,1.0_DP,2.0_DP,-1.0_DP,1.0_DP]
    b%Fit=0.0_DP
    b%ImplicitSupplyMask=[.FALSE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.]
    b%ImplicitSupplyDiffusivity=1.0E-10_DP
    b%ImplicitSupplyLength=1.0E-5_DP
    q=c
    ! Independent manufactured chemical directions, including closure and T.
    ! Species 3 has trace primary concentration but finite total from complexes.
    q%ComponentMolality(3)=0.002_DP
    q%ComponentMolality(5)=0.003_DP
    q%ComponentMolality(4)=-0.01_DP ! released component, not eligible
    DO j=1,neq
      q%dComponentMolality(3,j)=0.002_DP*REAL(j,DP)/neq
      q%dComponentMolality(5,j)=-0.003_DP*REAL(j,DP)/neq
    END DO
    b%Log10K(1)=(DOT_PRODUCT(b%Stoich(1,:),q%LnPrimaryActivity)-0.7_DP)/LOG(10.0_DP)
    DO branch=1,2
      IF (branch==2) q%ComponentMolality(5)=0.0005_DP
      CALL EvaluateMineralSupplyLimit(q%ComponentMolality,b%Stoich(1,:),b%ImplicitSupplyDiffusivity, &
           b%ImplicitSupplyLength,b%ImplicitSupplyMask,cap,lim,code,Slope=slope)
      CALL require(code==ReactionKineticsOK,'implicit cap')
      CALL require(lim==MERGE(3,5,branch==1),'current limiting component switches')
      CALL require(ABS(slope-0.01_DP/b%Stoich(1,lim))<1.0E-16_DP,'active slope D/L/nu')
      CALL require(ABS(cap-slope*q%ComponentMolality(lim))<1.0E-16_DP,'current component cap')
      CALL EvaluateCellReactions(b,q,dt,x,code)
      CALL require(code==CellReactionsOK .AND. x%SupplyLimited(1),'implicit precipitation')
      CALL EvaluateCellReactions(b,q,dt,y,code,UseOptimizedDerivatives=.FALSE.)
      CALL require(code==CellReactionsOK,'scalar implicit precipitation')
      CALL EvaluateCellReactions(b,q,dt,z,code,BuildDerivatives=.FALSE.)
      CALL require(code==CellReactionsOK,'residual-only implicit precipitation')
      CALL require(ALL(x%Rates==y%Rates) .AND. ALL(x%Rates==z%Rates),'same current value on all paths')
      fixed=b
      DEALLOCATE(fixed%ImplicitSupplyMask)
      fixed%Mechanism(1)%SupplyAvailable=.TRUE.
      fixed%Mechanism(1)%SupplyLimit=cap
      CALL EvaluateCellReactions(fixed,q,dt,z,code)
      CALL require(code==CellReactionsOK .AND. ALL(z%Rates==x%Rates),'lagged rate at same state')
      CALL EvaluateMineralRate(b%Mechanism(1)%Law,q%Energy%TemperatureK,x%LnOmega(1), &
           x%ReactiveArea(1),x%Prefactor(1),.TRUE.,cap,partial,code)
      CALL require(code==ReactionKineticsOK,'rate partial derivatives')
      DO j=1,neq
        expected=partial%dRatedSupply*slope*q%dComponentMolality(lim,j)
        CALL compare([x%dRawRates(1,j)-z%dRawRates(1,j)],[expected],'additional supply chain rule')
        CALL compare(x%dTransfer(:,j),y%dTransfer(:,j),'implicit scalar/SIMD source')
        qp=q
        qm=q
        CALL perturb(qp,j,h)
        CALL perturb(qm,j,-h)
        CALL EvaluateCellReactions(b,qp,dt,xp,code,BuildDerivatives=.FALSE.)
        CALL require(code==CellReactionsOK,'positive implicit FD trial')
        CALL EvaluateCellReactions(b,qm,dt,xm,code,BuildDerivatives=.FALSE.)
        CALL require(code==CellReactionsOK,'negative implicit FD trial')
        fd=(xp%RawRates(1)-xm%RawRates(1))/(2*h)
        CALL require(ABS(fd-x%dRawRates(1,j))<=1.0E-10_DP+1.0E-5_DP*ABS(x%dRawRates(1,j)), &
             'implicit rate finite difference')
        CALL fdcheck((xp%Transfer-xm%Transfer)/(2*h),x%dTransfer(:,j),'implicit source finite difference')
        CALL fdcheck([(xp%ReactionHeat-xm%ReactionHeat)/(2*h)],[x%dReactionHeat(j)],'implicit heat finite difference')
        CALL fdcheck((xp%TrialVolumeFraction-xm%TrialVolumeFraction)/(2*h),x%dTrialVolumeFraction(:,j), &
             'implicit inventory finite difference')
      END DO
    END DO
    q%ComponentMolality(5)=q%ComponentMolality(3)*0.5_DP
    CALL EvaluateMineralSupplyLimit(q%ComponentMolality,b%Stoich(1,:),b%ImplicitSupplyDiffusivity, &
         b%ImplicitSupplyLength,b%ImplicitSupplyMask,cap,lim,code,Slope=slope)
    CALL require(code==ReactionKineticsOK .AND. lim==3,'tie selects first component')
    q%ComponentMolality(5)=0.0_DP
    CALL EvaluateMineralSupplyLimit(q%ComponentMolality,b%Stoich(1,:),b%ImplicitSupplyDiffusivity, &
         b%ImplicitSupplyLength,b%ImplicitSupplyMask,cap,lim,code,Slope=slope)
    CALL require(code==ReactionKineticsOK .AND. lim==5 .AND. cap==0.0_DP .AND. slope==0.0_DP,'zero branch')
    q%ComponentMolality(5)=-0.001_DP
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. ALL(x%Rates==0.0_DP) .AND. &
         ALL(x%dRates==0.0_DP),'clipped negative supply and derivative')
    fixed=b
    fixed%Mechanism(1)%Law%UseDiffusionLimit=.FALSE.
    b%ImplicitSupplyMask=.FALSE.
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. .NOT.x%SupplyLimited(1),'no eligible supply')
    CALL EvaluateCellReactions(fixed,q,dt,y,code)
    CALL require(code==CellReactionsOK .AND. ALL(x%Rates==y%Rates),'no eligible components leaves rate unchanged')
    b%ImplicitSupplyMask=[.FALSE.,.FALSE.,.TRUE.,.FALSE.,.TRUE.]
    b%Log10K(1)=b%Log10K(1)+1.0_DP
    fixed=b
    fixed%Mechanism(1)%Law%UseDiffusionLimit=.FALSE.
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. .NOT.x%SupplyLimited(1) .AND. x%Rates(1)<0.0_DP,'unlimited dissolution')
    CALL EvaluateCellReactions(fixed,q,dt,y,code)
    CALL require(code==CellReactionsOK .AND. ALL(x%Rates==y%Rates) .AND. &
         ALL(x%dRates==y%dRates),'dissolution value and derivatives unchanged')
    PRINT *, 'PASS: implicit mineral supply, active-component switching, zero/tie branches and complete chain rule.'
  END SUBROUTINE checkImplicitSupply

  SUBROUTINE checkBidirectionalSupply()
    TYPE(MineralRateLaw) :: law
    TYPE(MineralRateResult) :: raw,plus,minus,center,trace
    TYPE(CellReactionData) :: b,unlimited
    TYPE(CellChemistryResult) :: q,qp,qm
    TYPE(CellReactionResult) :: x,y,z,xp,xm
    INTEGER(I4B) :: code,lim
    INTEGER :: j
    REAL(DP) :: cap,slope,expected,fd
    REAL(DP), PARAMETER :: t=298.15_DP, eps=1.0E-10_DP, qd=1.0E-4_DP, qpCap=0.002_DP
    law%Rate25=1.0_DP
    law%UseDiffusionLimit=.TRUE.
    CALL EvaluateMineralRate(law,t,0.0_DP,1.0_DP,1.0_DP,.TRUE.,qpCap,center,code)
    CALL require(code==ReactionKineticsOK .AND. center%BulkRate==0.0_DP,'equilibrium rate')
    CALL require(ABS(center%dRatedLnOmega-1.0_DP)<1.0E-14_DP,'equilibrium slope')
    CALL EvaluateMineralRate(law,t,eps,1.0_DP,1.0_DP,.TRUE.,qpCap,plus,code)
    CALL require(code==ReactionKineticsOK .AND. plus%SupplyLimited,'positive near equilibrium')
    CALL EvaluateMineralRate(law,t,-eps,1.0_DP,1.0_DP,.TRUE.,qd,minus,code,DissolutionSupply=.TRUE.)
    CALL require(code==ReactionKineticsOK .AND. minus%SupplyLimited,'negative near equilibrium')
    CALL require(ABS(plus%BulkRate/eps-center%dRatedLnOmega)<3.0E-6_DP,'right limiting slope')
    CALL require(ABS(minus%BulkRate/(-eps)-center%dRatedLnOmega)<3.0E-6_DP,'left limiting slope')
    CALL require(ABS(plus%dRatedLnOmega-minus%dRatedLnOmega)<5.0E-6_DP,'continuous first derivative')
    CALL require(plus%dRatedSupply>0.0_DP .AND. minus%dRatedSupply<0.0_DP,'signed supply derivative')
    CALL EvaluateMineralRate(law,t,-0.5_DP,1.0_DP,1.0_DP,.TRUE.,0.0_DP,trace,code,DissolutionSupply=.TRUE.)
    CALL require(code==ReactionKineticsOK .AND. trace%BulkRate==0.0_DP,'zero dissolution supply')
    CALL EvaluateMineralRate(law,t,-0.5_DP,1.0_DP,1.0_DP,.TRUE.,1.0E-85_DP,trace,code,DissolutionSupply=.TRUE.)
    CALL require(code==ReactionKineticsOK .AND. ABS(trace%BulkRate/(-1.0E-85_DP)-1.0_DP)<1.0E-12_DP, &
         'vanishing positive reactant supply')
    CALL EvaluateMineralRate(law,t,-0.5_DP,1.0_DP,1.0_DP,.TRUE.,qd,raw,code)
    CALL require(code==ReactionKineticsOK .AND. .NOT.raw%SupplyLimited,'default dissolution unchanged')
    CALL require(raw%BulkRate==raw%SurfaceRate,'uncapped default rate')

    ALLOCATE(b%Mineral(1),b%Mechanism(1),b%Stoich(1,nc),b%Log10K(1),b%Fit(1,5))
    b%Mineral(1)=CellMineralInventory(0.02_DP,3.0E-5_DP)
    b%Mechanism(1)=a%Mechanism(2)
    b%Mechanism(1)%MineralIndex=1
    b%Mechanism(1)%EquilibriumIndex=1
    b%Mechanism(1)%Law%UseDiffusionLimit=.TRUE.
    b%Mechanism(1)%SupplyAvailable=.FALSE.
    b%Mechanism(1)%SupplyLimit=0.0_DP
    b%Stoich(1,:)=[1.0_DP,1.0_DP,2.0_DP,-8.0_DP,1.0_DP]
    b%Fit=0.0_DP
    b%ImplicitSupplyMask=[.FALSE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.]
    b%ImplicitSupplyBidirectional=.TRUE.
    b%ImplicitSupplyDiffusivity=1.0E-9_DP
    b%ImplicitSupplyLength=1.0E-5_DP
    q=c
    q%ComponentMolality(4)=0.0001_DP
    DO j=1,neq
      q%dComponentMolality(4,j)=0.0001_DP*REAL(j,DP)/neq
    END DO
    b%Log10K(1)=(DOT_PRODUCT(b%Stoich(1,:),q%LnPrimaryActivity)+0.7_DP)/LOG(10.0_DP)
    CALL EvaluateMineralSupplyLimit(q%ComponentMolality,b%Stoich(1,:),b%ImplicitSupplyDiffusivity, &
         b%ImplicitSupplyLength,b%ImplicitSupplyMask,cap,lim,code,Slope=slope,Reverse=.TRUE.)
    CALL require(code==ReactionKineticsOK .AND. lim==4,'select consumed negative stoichiometry')
    CALL require(ABS(slope-0.1_DP/8.0_DP)<1.0E-16_DP,'reverse supply slope')
    CALL require(ABS(cap-slope*q%ComponentMolality(4))<1.0E-16_DP,'reverse component cap')
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. x%SupplyLimited(1) .AND. x%Rates(1)<0.0_DP,'implicit dissolution')
    CALL require(.NOT.x%Depleted(1),'supply test avoids mineral exhaustion')
    CALL require(x%Transfer(4)<0.0_DP,'dissolution consumes negative-stoichiometry component')
    CALL require(ABS(x%Rates(1))<=x%ReactiveArea(1)*cap,'surface supply bounds dissolution')
    CALL EvaluateCellReactions(b,q,dt,y,code,UseOptimizedDerivatives=.FALSE.)
    CALL require(code==CellReactionsOK,'scalar dissolution')
    CALL EvaluateCellReactions(b,q,dt,z,code,BuildDerivatives=.FALSE.)
    CALL require(code==CellReactionsOK .AND. ALL(x%Rates==y%Rates) .AND. ALL(x%Rates==z%Rates), &
         'same rates in both Jacobian paths and residual only')
    DO j=1,neq
      CALL compare(x%dTransfer(:,j),y%dTransfer(:,j),'directional scalar/SIMD source')
      qp=q
      qm=q
      CALL perturb(qp,j,h)
      CALL perturb(qm,j,-h)
      CALL EvaluateCellReactions(b,qp,dt,xp,code,BuildDerivatives=.FALSE.)
      CALL require(code==CellReactionsOK,'directional FD positive')
      CALL EvaluateCellReactions(b,qm,dt,xm,code,BuildDerivatives=.FALSE.)
      CALL require(code==CellReactionsOK,'directional FD negative')
      fd=(xp%RawRates(1)-xm%RawRates(1))/(2*h)
      CALL require(ABS(fd-x%dRawRates(1,j))<=1.0E-11_DP+1.0E-5_DP*ABS(x%dRawRates(1,j)), &
           'directional rate finite difference')
      CALL fdcheck((xp%Transfer-xm%Transfer)/(2*h),x%dTransfer(:,j),'directional source FD')
      CALL fdcheck([(xp%ReactionHeat-xm%ReactionHeat)/(2*h)],[x%dReactionHeat(j)],'directional heat FD')
      CALL fdcheck((xp%TrialVolumeFraction-xm%TrialVolumeFraction)/(2*h),x%dTrialVolumeFraction(:,j), &
           'directional inventory FD')
    END DO
    q%ComponentMolality(4)=0.0_DP
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. x%SupplyLimited(1) .AND. ALL(x%Rates==0.0_DP), &
         'zero reactant total suppresses oxidative dissolution')
    CALL require(ALL(x%dRates==0.0_DP),'clipped zero-supply derivative')
    b%ImplicitSupplyMask(4)=.FALSE.
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. .NOT.x%SupplyLimited(1),'no dissolution reactants in mask')
    unlimited=b
    unlimited%ImplicitSupplyBidirectional=.FALSE.
    CALL EvaluateCellReactions(unlimited,q,dt,y,code)
    CALL require(code==CellReactionsOK .AND. ALL(x%Rates==y%Rates) .AND. ALL(x%dRates==y%dRates), &
         'ordinary dissolution without eligible reactants unchanged')
    ! This extra mode must not change the forward precipitation branch.
    b%ImplicitSupplyMask(4)=.TRUE.
    q%ComponentMolality(4)=0.0001_DP
    b%Log10K(1)=(DOT_PRODUCT(b%Stoich(1,:),q%LnPrimaryActivity)-0.7_DP)/LOG(10.0_DP)
    unlimited=b
    unlimited%ImplicitSupplyBidirectional=.FALSE.
    CALL EvaluateCellReactions(b,q,dt,x,code)
    CALL require(code==CellReactionsOK .AND. x%SupplyLimited(1) .AND. x%Rates(1)>0.0_DP,'bidirectional precipitation')
    CALL EvaluateCellReactions(unlimited,q,dt,y,code)
    CALL require(code==CellReactionsOK .AND. ALL(x%Rates==y%Rates) .AND. ALL(x%dRates==y%dRates), &
         'precipitation-only mode unchanged')
    PRINT *, 'PASS: directional supply, common TST tangent, vanishing reactant, scalar/SIMD and FD.'
  END SUBROUTINE checkBidirectionalSupply

  SUBROUTINE perturb(q,j,delta)
    TYPE(CellChemistryResult), INTENT(INOUT) :: q
    INTEGER, INTENT(IN) :: j
    REAL(DP), INTENT(IN) :: delta
    q%LnPrimaryActivity=q%LnPrimaryActivity+delta*q%dLnPrimaryActivity(:,j)
    q%LnSpecies=q%LnSpecies+delta*q%dLnSpecies(:,j)
    q%LnGamma=q%LnGamma+delta*q%dLnGamma(:,j)
    q%SpeciesMolality=q%SpeciesMolality+delta*q%dSpeciesMolality(:,j)
    q%ComponentMolality=q%ComponentMolality+delta*q%dComponentMolality(:,j)
    q%Energy%TemperatureK=q%Energy%TemperatureK+delta*q%EnergyDirection(j)%dTemperatureK
    q%Flow%GasSaturation=q%Flow%GasSaturation+delta*q%Direction(j)%dGasSaturation
  END SUBROUTINE
  SUBROUTINE compare(x,y,msg)
    REAL(DP), INTENT(IN) :: x(:),y(:)
    CHARACTER(*), INTENT(IN) :: msg
    REAL(DP) :: err
    err=MAXVAL(ABS(x-y))/MAX(MAXVAL(ABS(y)),1.0E-30_DP)
    maxError=MAX(maxError,err)
    CALL require(err<=rtol,msg)
  END SUBROUTINE
  SUBROUTINE fdcheck(x,y,msg)
    REAL(DP), INTENT(IN) :: x(:),y(:)
    CHARACTER(*), INTENT(IN) :: msg
    CALL require(MAXVAL(ABS(x-y))<=2.0E-10_DP+1.0E-5_DP*MAXVAL(ABS(y)),msg)
  END SUBROUTINE
  SUBROUTINE require(ok,msg)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: msg
    IF (.NOT.ok) THEN
      PRINT *, 'FAIL: ',msg
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM
