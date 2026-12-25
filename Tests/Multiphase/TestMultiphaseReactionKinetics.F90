PROGRAM TestMultiphaseReactionKinetics
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseReactionKinetics
  USE MultiphaseThermochemistry, ONLY: EvaluateEquilibriumConstants,EquilibriumMineral,ThermochemistryOK
  USE MultiphaseResidual, ONLY: EvaluateCellResidual,EvaluateCellResidualDifferential,MultiphaseResidualOK
  IMPLICIT NONE

  REAL(DP), PARAMETER :: h=1.0E-4_DP
  REAL(DP), PARAMETER :: nu(3)=[1.0_DP,2.0_DP,-1.0_DP]
  REAL(DP), PARAMETER :: db(1)=[1.5_DP],afit(1,5)=RESHAPE([0.1_DP,0.5_DP,0.001_DP,20.0_DP,50.0_DP],[1,5])
  REAL(DP), PARAMETER :: empty(0)=[REAL(DP)::]
  REAL(DP) :: x(9),dz(9),lnk(1),dlnk(1),aff,slope,pref,dpref,maxerr
  REAL(DP) :: rates(3),drates(3),limited(3),dlimited(3),pl(3),ml(3),unused(3)
  REAL(DP) :: vf,dvf,vfplus,vfminus,q(3),dq(3),nustore(3,3),res(3),dres(3),zr(3)
  REAL(DP) :: delta
  TYPE(MineralRateLaw) :: law
  TYPE(MineralRateResult) :: state
  INTEGER(I4B) :: ierr
  INTEGER :: k
  LOGICAL :: depleted

  maxerr=0.0_DP
  dz=0.0_DP
  zr=0.0_DP
  law=MineralRateLaw()
  law%Rate25=2.0E-7_DP
  law%ActivationKcalMol=15.0_DP

  CALL EvaluateMineralRate(law,298.15_DP,LOG(2.0_DP),10.0_DP,1.0_DP,.FALSE.,0.0_DP,state,ierr)
  CALL require(ierr==ReactionKineticsOK,'reference rate')
  CALL near(state%BulkRate,10.0_DP*law%Rate25,'reference temperature and positive precipitation')
  CALL near(state%dRatedT,state%BulkRate*law%ActivationKcalMol/(KineticGasConstantKcal*298.15_DP**2), &
       'nonzero temperature derivative at 25 C')

  CALL EvaluateMineralAffinity(law,0.0_DP,aff,slope,ierr)
  CALL require(ierr==ReactionKineticsOK,'ordinary equilibrium')
  CALL near(aff,0.0_DP,'zero affinity at equilibrium')
  CALL near(slope,1.0_DP,'unit slope at equilibrium')
  CALL EvaluateMineralAffinity(law,1.0E-14_DP,aff,slope,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. aff>0.0_DP,'near-equilibrium cancellation')
  CALL require(ABS(aff/1.0E-14_DP-1.0_DP)<1.0E-12_DP,'accurate tiny affinity')
  law%Affinity1=0.5_DP
  CALL EvaluateMineralAffinity(law,0.0_DP,aff,slope,ierr)
  CALL require(ierr==ReactionKineticsSingularSlope,'reported singular affinity slope')
  law%Affinity1=1.0_DP
  law%RateType=10
  CALL EvaluateMineralAffinity(law,0.5_DP,aff,slope,ierr)
  CALL require(ierr==ReactionKineticsUnsupported,'no implicit nucleation substitution')
  law%RateType=RateTST

  CALL EvaluateKineticPrefactor(empty,empty,empty,[0.0_DP],[0.2_DP],[1.0_DP], &
       empty,empty,empty,pref,dpref,ierr)
  CALL require(ierr==ReactionKineticsOK,'vanishing Monod factor')
  CALL near(pref,0.0_DP,'zero Monod factor')
  CALL near(dpref,5.0_DP,'finite Monod slope at zero concentration')

  ! Synthetic thermochemical fit; not a real mineral data set.
  ! x = T, ln(a1), ln(a_w), ln(a3), effective area, ln(total),
  !     Monod concentration, inhibitor/passivating VF, supply rate.
  x=[353.15_DP,0.0_DP,LOG(0.94_DP),LOG(0.1_DP),25.0_DP,LOG(0.05_DP),0.25_DP,0.02_DP,3.0E-6_DP]
  CALL EvaluateEquilibriumConstants(x(1),.TRUE.,db,afit,EquilibriumMineral,lnk,dlnk,ierr)
  CALL require(ierr==ThermochemistryOK,'mineral fit at base temperature')

  CALL case_check(law,0.7_DP,'ordinary precipitation')
  law%UseDiffusionLimit=.TRUE.
  CALL case_check(law,-1.4_DP,'dissolution not supply limited')
  x(9)=3.0E-3_DP
  CALL case_check(law,0.7_DP,'surface-dominated precipitation')
  x(9)=3.0E-8_DP
  CALL case_check(law,0.7_DP,'supply-dominated precipitation')
  law%RateType=RatePrecipitationOnly
  CALL case_check(law,-0.6_DP,'precipitation-only inactive branch')
  CALL case_check(law,0.6_DP,'precipitation-only active branch')
  law%RateType=RateDissolutionOnly
  CALL case_check(law,0.6_DP,'dissolution-only inactive branch')
  CALL case_check(law,-0.6_DP,'dissolution-only active branch')
  law%RateType=RateTST
  law%UseDiffusionLimit=.FALSE.
  law%Affinity1=1.35_DP
  law%Affinity2=0.6_DP
  CALL case_check(law,0.8_DP,'generalized standard TST positive')
  CALL case_check(law,-0.8_DP,'generalized standard TST negative')
  law%Affinity3=1.4_DP
  CALL case_check(law,1.2_DP,'bounded generalized affinity positive')
  CALL case_check(law,-1.2_DP,'bounded generalized affinity negative')
  law%Affinity1=1.0_DP
  law%Affinity2=1.0_DP
  law%Affinity3=1.0_DP
  law%RateType=RateIrreversible
  CALL case_check(law,0.8_DP,'irreversible rate independent of affinity')
  law%RateType=RateMonod
  CALL case_check(law,0.8_DP,'Monod plus inhibition')
  law%RateType=RateTSTInhibition
  CALL case_check(law,-0.7_DP,'TST inhibition dissolution')
  law%UseDiffusionLimit=.TRUE.
  CALL case_check(law,0.7_DP,'TST inhibition precipitation')
  law%RateType=RateTSTPassivation
  CALL case_check(law,0.7_DP,'TST passivation precipitation')

  CALL EvaluateMineralRate(law,353.15_DP,0.5_DP,25.0_DP,0.8_DP,.TRUE.,0.0_DP,state,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. state%SupplyLimited,'zero supply')
  CALL near(state%BulkRate,0.0_DP,'zero supply rate')
  CALL near(state%dRatedSupply,25.0_DP,'one-sided zero-supply derivative')
  CALL EvaluateMineralRate(law,353.15_DP,0.5_DP,25.0_DP,0.8_DP,.FALSE.,0.0_DP,state,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. .NOT.state%SupplyLimited .AND. state%BulkRate>0.0_DP, &
       'no eligible limiting component')

  ! No mineral can dissolve beyond its old inventory. Parallel mechanisms
  ! are retained; positive rate remains unchanged and dissolution scaled.
  rates=[-2.0E-3_DP,-1.0E-3_DP,0.4E-3_DP]
  drates=[0.3E-3_DP,-0.2E-3_DP,0.1E-3_DP]
  CALL LimitMineralDissolution(0.006_DP,0.001_DP,1.0E4_DP,rates,drates,limited,dlimited,vf,dvf,depleted,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. depleted,'mineral depletion active')
  CALL near(vf,0.0_DP,'depleted mineral volume')
  CALL near(SUM(limited),-0.006_DP/(0.001_DP*1.0E4_DP),'inventory cap')
  CALL near(limited(3),rates(3),'preserve precipitation pathway')
  CALL near(limited(1)/limited(2),rates(1)/rates(2),'preserve dissolution pathway ratio')
  CALL LimitMineralDissolution(0.006_DP,0.001_DP,1.0E4_DP,rates+h*drates,zr,pl,unused,vfplus,delta,depleted,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. depleted,'perturbed depleted branch +')
  CALL LimitMineralDissolution(0.006_DP,0.001_DP,1.0E4_DP,rates-h*drates,zr,ml,unused,vfminus,delta,depleted,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. depleted,'perturbed depleted branch -')
  DO k=1,3
    CALL near(dlimited(k),(pl(k)-ml(k))/(2*h),'depletion path derivative')
  END DO
  CALL near(dvf,(vfplus-vfminus)/(2*h),'depletion volume derivative')
  CALL LimitMineralDissolution(0.06_DP,0.001_DP,1.0E4_DP,rates,drates,pl,unused,vfplus,delta,depleted,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. .NOT.depleted,'nondepleted mineral')
  CALL near(vfplus,0.06_DP+0.001_DP*1.0E4_DP*SUM(rates),'nondepleted volume')

  ! Same component basis, water is the SECOND component (not hard-coded 1).
  ! Mineral inventory is represented by transfer, not double counted.
  nustore(1,:)=nu
  nustore(2,:)=nu
  nustore(3,:)=nu
  CALL BuildMineralComponentTransfer(nustore,limited,dlimited,q,dq,ierr)
  CALL require(ierr==ReactionKineticsOK,'component transfer')
  CALL near(q(2),-2.0_DP*SUM(limited),'H2O dissolution source')
  CALL near(q(3),SUM(limited),'signed component source')
  CALL EvaluateCellResidual(2.0_DP,10.0_DP,zr,zr,zr,q,zr,res,ierr)
  CALL require(ierr==MultiphaseResidualOK,'component balance')
  CALL EvaluateCellResidualDifferential(2.0_DP,10.0_DP,zr,zr,dq,zr,dres,ierr)
  CALL require(ierr==MultiphaseResidualOK,'component balance differential')
  DO k=1,3
    CALL near(res(k),-2.0_DP*q(k),'mineral transfer residual sign')
    CALL near(dres(k),-2.0_DP*dq(k),'mineral transfer Jacobian sign')
  END DO
  rates=[1.0E-4_DP,0.0_DP,0.0_DP]
  CALL BuildMineralComponentTransfer(nustore,rates,zr,q,dq,ierr)
  CALL require(ierr==ReactionKineticsOK .AND. q(2)<0.0_DP,'water-consuming precipitation')

  WRITE(*,'(A,ES12.4)') 'Maximum scaled rate derivative discrepancy: ',maxerr
  WRITE(*,'(A)') 'PASS: thermal mineral kinetics, affinity, Monod, inhibition/passivation, diffusion limit, depletion and component transfer.'

CONTAINS

  SUBROUTINE evaluate(lw,y,dy,r,dr)
    TYPE(MineralRateLaw), INTENT(IN) :: lw
    REAL(DP), INTENT(IN) :: y(9),dy(9)
    TYPE(MineralRateResult), INTENT(OUT) :: r
    REAL(DP), INTENT(OUT) :: dr
    REAL(DP) :: lk(1),dkl(1),omega,domega,pr,dpr
    INTEGER(I4B) :: err
    CALL EvaluateEquilibriumConstants(y(1),.TRUE.,db,afit,EquilibriumMineral,lk,dkl,err)
    CALL require(err==ThermochemistryOK,'mineral logK')
    CALL MineralLogSaturation(nu,y(2:4),lk(1),omega,err)
    CALL require(err==ReactionKineticsOK,'mineral saturation')
    CALL MineralLogSaturationDifferential(nu,dy(2:4),dkl(1)*dy(1),domega,err)
    CALL require(err==ReactionKineticsOK,'mineral saturation derivative')
    SELECT CASE(lw%RateType)
    CASE(RateMonod)
      CALL EvaluateKineticPrefactor(empty,empty,empty,[y(7)],[0.3_DP],[dy(7)], &
           [y(8)],[0.05_DP],[dy(8)],pr,dpr,err)
    CASE(RateTSTInhibition,RateTSTPassivation)
      CALL EvaluateKineticPrefactor([y(4),y(6)],[0.7_DP,-0.2_DP],[dy(4),dy(6)], &
           empty,empty,empty,[y(8)],[0.05_DP],[dy(8)],pr,dpr,err)
    CASE DEFAULT
      CALL EvaluateKineticPrefactor([y(4),y(6)],[0.7_DP,-0.2_DP],[dy(4),dy(6)], &
           empty,empty,empty,empty,empty,empty,pr,dpr,err)
    END SELECT
    CALL require(err==ReactionKineticsOK,'kinetic prefactor')
    CALL EvaluateMineralRate(lw,y(1),omega,y(5),pr,.TRUE.,y(9),r,err)
    CALL require(err==ReactionKineticsOK,'mineral reaction rate')
    CALL MineralRateDifferential(r,dy(1),domega,dy(5),dpr,dy(9),dr,err)
    CALL require(err==ReactionKineticsOK,'mineral reaction rate differential')
  END SUBROUTINE

  SUBROUTINE case_check(lw,omega0,label)
    TYPE(MineralRateLaw), INTENT(IN) :: lw
    REAL(DP), INTENT(IN) :: omega0
    CHARACTER(*), INTENT(IN) :: label
    TYPE(MineralRateResult) :: base,plus,minus
    REAL(DP) :: dir(9),refaff,refpref,refraw,refmix,refk,fd,der,ignore
    INTEGER :: j
    x(2)=lnk(1)+omega0-NU(2)*x(3)-NU(3)*x(4)
    CALL evaluate(lw,x,dz,base,ignore)
    ! Direct reference equations, separate from analytic differential.
    IF (lw%RateType==RateMonod .OR. lw%RateType==RateIrreversible) THEN
      refaff=-1.0_DP
    ELSE
      IF (lw%Affinity3==1.0_DP) THEN
        refaff=SIGN(ABS(EXP(lw%Affinity2*omega0)-1.0_DP)**lw%Affinity1,omega0)
      ELSE
        refaff=SIGN(ABS(EXP(-lw%Affinity2*ABS(omega0)**lw%Affinity3)-1.0_DP)**lw%Affinity1,omega0)
      END IF
      IF (lw%RateType==RatePrecipitationOnly) refaff=MAX(0.0_DP,refaff)
      IF (lw%RateType==RateDissolutionOnly) refaff=MIN(0.0_DP,refaff)
    END IF
    IF (lw%RateType==RateMonod) THEN
      refpref=x(7)/(0.3_DP+x(7))
    ELSE
      refpref=EXP(0.7_DP*x(4)-0.2_DP*x(6))
    END IF
    IF (ANY(lw%RateType==[RateMonod,RateTSTInhibition,RateTSTPassivation])) &
       refpref=refpref*0.05_DP/(0.05_DP+x(8))
    refk=lw%Rate25*EXP(lw%ActivationKcalMol/KineticGasConstantKcal*(1.0_DP/298.15_DP-1.0_DP/x(1)))
    refraw=refaff*refpref*refk
    refmix=refraw
    IF (lw%UseDiffusionLimit .AND. refraw>0.0_DP) refmix=refraw*x(9)/(refraw+x(9))
    CALL near(base%BulkRate,x(5)*refmix,label//' rate value')

    DO j=1,10
      dir=0.0_DP
      SELECT CASE(j)
      CASE(1)
        dir(1)=12.0_DP
      CASE(2:4,6)
        dir(j)=0.4_DP
      CASE(5)
        dir(5)=3.0_DP
      CASE(7)
        dir(7)=0.1_DP
      CASE(8)
        dir(8)=0.01_DP
      CASE(9)
        dir(9)=0.3_DP*x(9)
      CASE(10)
        dir=[-10.0_DP,0.12_DP,-0.07_DP,0.2_DP,-2.0_DP,0.1_DP,-0.04_DP,0.008_DP,-0.2_DP*x(9)]
      END SELECT
      CALL evaluate(lw,x,dir,base,der)
      CALL evaluate(lw,x+h*dir,dz,plus,ignore)
      CALL evaluate(lw,x-h*dir,dz,minus,ignore)
      fd=(plus%BulkRate-minus%BulkRate)/(2*h)
      CALL near(der,fd,label//' directional derivative')
    END DO
  END SUBROUTINE

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE near(value,reference,label)
    REAL(DP), INTENT(IN) :: value,reference
    CHARACTER(*), INTENT(IN) :: label
    REAL(DP) :: scaled
    scaled=ABS(value-reference)/(2.0E-6_DP*MAX(1.0E-8_DP,ABS(value),ABS(reference)))
    maxerr=MAX(maxerr,scaled)
    IF (scaled>1.0_DP) THEN
      WRITE(*,'(A,ES14.5)') 'FAIL: '//label//' scaled discrepancy: ',scaled
      WRITE(*,*) 'actual: ',value,' expected: ',reference
      ERROR STOP 2
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseReactionKinetics
