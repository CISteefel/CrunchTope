PROGRAM TestMultiphaseMineralSIMD
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult
  USE MultiphaseCellReactions
  USE MultiphaseReactionKinetics, ONLY: RateTST,RateMonod,RateTSTPassivation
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
  ALLOCATE(empty%Mineral(0),empty%Mechanism(0),empty%Stoich(0,nc),empty%Log10K(0),empty%Fit(0,5))
  CALL EvaluateCellReactions(empty,c,dt,r,ierr)
  CALL require(ierr==CellReactionsOK .AND. r%Ready,'empty minerals')
  CALL require(ALL(r%dTransfer==0.0_DP),'zero empty sources')
  WRITE(*,'(A,ES12.4)') 'Maximum scalar/optimized scaled difference: ',maxError
  PRINT *, 'PASS: mineral SIMD, mixed pathways, depletion, supply, secondary dissolution, trace factors, FD and empty minerals.'
CONTAINS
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
