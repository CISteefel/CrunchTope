!!! *** Copyright Notice ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy). All rights reserved.
!!!
!!! If you have questions about your rights to use or distribute this software, please contact
!!! Berkeley Lab's Innovation & Partnerships Office atIPO@lbl.gov.
!!!
!!! NOTICE. This Software was developed under funding from the U.S. Department of Energy and the U.S. Government
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public,
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
!!! subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved."
!!!
!!! Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
!!!
!!! (1) Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
!!!
!!! (2) Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer
!!! in the documentation and/or other materials provided with the distribution.
!!!
!!! (3) Neither the name of the University of California, Lawrence Berkeley National Laboratory, U.S. Dept. of Energy nor the names of
!!! its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
!!!
!!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING,
!!! BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
!!! SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
!!! DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
!!! OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
!!! LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
!!! THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!!!
!!! You are under no obligation whatsoever to provide any bug fixes, patches, or upgrades to the features, functionality or
!!! performance of the source code ("Enhancements") to anyone; however, if you choose to make your
!!! Enhancements available either publicly, or directly to Lawrence Berkeley National Laboratory, without
!!! imposing a separate written license agreement for such
!!! Enhancements, then you hereby grant the following license: a  non-exclusive, royalty-free perpetual license to install, use,
!!! modify, prepare derivative works, incorporate into other computer software, distribute, and sublicense such enhancements or
!!! derivative works thereof, in binary and source code form.

MODULE MultiphaseReactionKinetics
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Local mineral kinetics for the new pressure-saturation-log-molality solver.
  ! Sign: positive rate means PRECIPITATION; negative means DISSOLUTION.
  ! Use the original component basis (mumin), including its signed H2O row.
  ! Units: T [K], Ea [kcal/mol], k25 [mol/m2/s], reactive area [m2/m3 bulk],
  ! surface/diffusion rates [mol/m2/s], bulk rates [mol/m3 bulk/s].
  ! Convert legacy rate0 and diffusion limit to consistent SI time units
  ! at the integration boundary; do NOT convert a second time here.
  ! Chemical dependencies retain their legacy molality/activity conventions.
  ! Passivation inputs are dimensionless mineral volume fractions.
  ! No arbitrary multiplication by liquid saturation: supply the effective
  ! wetted reactive area and its derivative (including any saturation or
  ! porosity dependence). Legacy area selection is not modified here.
  !
  ! Supports ordinary non-isotopic imintype 1,2,3,4,5,12,13.
  ! Advanced biomass, nucleation, isotope/decay and association laws must
  ! receive their own integration/verification. No silent substitution.
  ! Cross-affinity: supply the appropriate other mineral LnKeq, retaining
  ! the rate's own stoichiometry. Default TST uses keqmin(1,k,...).
  ! Rate derivatives are partials at a cell's current Newton state;
  ! all explicit chain contributions (T, activities, area, prefactor, supply)
  ! are added using MineralRateDifferential.

  INTEGER(I4B), PARAMETER, PUBLIC :: ReactionKineticsOK=0,ReactionKineticsInvalidSize=1
  INTEGER(I4B), PARAMETER, PUBLIC :: ReactionKineticsInvalidState=2,ReactionKineticsUnsupported=3
  INTEGER(I4B), PARAMETER, PUBLIC :: ReactionKineticsNumericRange=4,ReactionKineticsSingularSlope=5
  INTEGER(I4B), PARAMETER, PUBLIC :: RateTST=1,RateMonod=2,RateIrreversible=3
  INTEGER(I4B), PARAMETER, PUBLIC :: RatePrecipitationOnly=4,RateDissolutionOnly=5
  INTEGER(I4B), PARAMETER, PUBLIC :: RateTSTInhibition=12,RateTSTPassivation=13
  REAL(DP), PARAMETER, PUBLIC :: KineticReferenceTemperatureK=298.15_DP
  REAL(DP), PARAMETER, PUBLIC :: KineticGasConstantKcal=8.31446261815324_DP/4184.0_DP

  TYPE, PUBLIC :: MineralRateLaw
    INTEGER(I4B) :: RateType=RateTST
    REAL(DP) :: Rate25=0.0_DP,ActivationKcalMol=0.0_DP
    REAL(DP) :: Affinity1=1.0_DP,Affinity2=1.0_DP,Affinity3=1.0_DP
    LOGICAL :: UseDiffusionLimit=.FALSE.,UseDissolutionOnly=.FALSE.
  END TYPE

  TYPE, PUBLIC :: MineralRateResult
    REAL(DP) :: LnSaturationRatio=0.0_DP,Affinity=0.0_DP,dAffinitydLnOmega=0.0_DP
    REAL(DP) :: RateCoefficient=0.0_DP,SurfaceRate=0.0_DP,MixedSurfaceRate=0.0_DP,BulkRate=0.0_DP
    REAL(DP) :: dRatedT=0.0_DP,dRatedLnOmega=0.0_DP,dRatedPrefactor=0.0_DP
    REAL(DP) :: dRatedArea=0.0_DP,dRatedSupply=0.0_DP
    LOGICAL :: SupplyLimited=.FALSE. ! limiter applied, not necessarily dominant
  END TYPE

  PUBLIC :: MineralLogSaturation,MineralLogSaturationDifferential
  PUBLIC :: EvaluateKineticPrefactor,EvaluateMineralAffinity
  PUBLIC :: EvaluateMineralRate,MineralRateDifferential,MineralRateDifferentialsLaggedSupply
  PUBLIC :: LimitMineralDissolution,BuildMineralComponentTransfer
  PUBLIC :: EvaluateMineralSupplyLimit

CONTAINS

  PURE SUBROUTINE EvaluateMineralSupplyLimit(total,nu,diff,length,mask,cap,ilim,ierr,Slope,Reverse)
    ! Legacy DiffusionRateMax for positive boundary layer length, in SI time units.
    ! Preserve the legacy numerical molality-as-mol/L approximation (factor 1000).
    ! nu is in the dissolution direction. No eligible component => no limiter.
    REAL(DP), INTENT(IN) :: total(:),nu(:),diff,length
    LOGICAL, INTENT(IN) :: mask(:)
    REAL(DP), INTENT(OUT) :: cap
    INTEGER(I4B), INTENT(OUT) :: ilim,ierr
    ! Optional active-branch derivative with respect to total(ilim).
    ! At an exact tie the first eligible minimum is used; at nonpositive
    ! concentration choose the zero derivative of the clipped branch.
    REAL(DP), OPTIONAL, INTENT(OUT) :: Slope
    ! Reverse selects the aqueous reactants of dissolution (nu < 0).
    LOGICAL, OPTIONAL, INTENT(IN) :: Reverse
    REAL(DP) :: dOverL,rdiff,logRate,num,demand,direction
    INTEGER :: j
    cap=0.0_DP
    ilim=0
    IF (PRESENT(Slope)) Slope=0.0_DP
    ierr=ReactionKineticsInvalidState
    IF (SIZE(total)/=SIZE(nu) .OR. SIZE(total)/=SIZE(mask)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(total)) .OR. .NOT.ALL(IEEE_IS_FINITE(nu))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([diff,length]))) RETURN
    IF (diff<0.0_DP .OR. length<=0.0_DP) RETURN
    IF (diff>HUGE(diff)/1000.0_DP) RETURN
    num=1000.0_DP*diff
    IF (length<1.0_DP) THEN
      IF (num>HUGE(num)*length) RETURN
    END IF
    dOverL=num/length
    direction=1.0_DP
    IF (PRESENT(Reverse)) THEN
      IF (Reverse) direction=-1.0_DP
    END IF
    cap=HUGE(1.0_DP)
    DO j=1,SIZE(total)
      demand=direction*nu(j)
      IF (.NOT.mask(j) .OR. demand<=0.0_DP) CYCLE
      IF (dOverL==0.0_DP .OR. total(j)<=0.0_DP) THEN
        rdiff=0.0_DP
      ELSE
        ! Use the same arithmetic as DiffusionRateMax in the normal range.
        ! Only extreme products need a guarded log-domain evaluation.
        num=0.0_DP
        IF (total(j)>1.0_DP) THEN
          IF (dOverL>HUGE(dOverL)/total(j)) num=-1.0_DP
        END IF
        IF (num<0.0_DP) THEN
          logRate=LOG(dOverL)+LOG(total(j))-LOG(demand)
          IF (logRate>=LOG(HUGE(1.0_DP))) CYCLE
          rdiff=EXP(logRate)
        ELSE
          num=dOverL*total(j)
          IF (demand<1.0_DP) THEN
            IF (num>HUGE(num)*demand) CYCLE
          END IF
          rdiff=num/demand
        END IF
      END IF
      IF (rdiff<cap) THEN
        cap=rdiff
        ilim=j
      END IF
    END DO
    IF (ilim==0) cap=0.0_DP
    IF (PRESENT(Slope)) THEN
      IF (ilim/=0) THEN
        IF (total(ilim)>0.0_DP .AND. dOverL>0.0_DP) THEN
          demand=direction*nu(ilim)
          IF (demand<1.0_DP) THEN
            IF (dOverL>HUGE(dOverL)*demand) RETURN
          END IF
          Slope=dOverL/demand
        END IF
      END IF
    END IF
    ierr=ReactionKineticsOK
  END SUBROUTINE EvaluateMineralSupplyLimit

  PURE SUBROUTINE MineralLogSaturation(Stoich,LnPrimaryActivity,LnKeqMineral,LnOmega,ierr)
    ! ln(Omega)=ln(IAP)-ln(K), where mineral keqmin uses +ln(10)*log10(K).
    ! The water activity entry is ln(a_w), not ln(m_water*a_w).
    REAL(DP), INTENT(IN) :: Stoich(:),LnPrimaryActivity(:),LnKeqMineral
    REAL(DP), INTENT(OUT) :: LnOmega
    INTEGER(I4B), INTENT(OUT) :: ierr
    LnOmega=0.0_DP
    ierr=ReactionKineticsInvalidSize
    IF (SIZE(Stoich)/=SIZE(LnPrimaryActivity) .OR. SIZE(Stoich)==0) RETURN
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(Stoich)) .OR. .NOT.ALL(IEEE_IS_FINITE(LnPrimaryActivity)) .OR. &
        .NOT.IEEE_IS_FINITE(LnKeqMineral)) RETURN
    LnOmega=DOT_PRODUCT(Stoich,LnPrimaryActivity)-LnKeqMineral
    ierr=ReactionKineticsNumericRange
    IF (.NOT.IEEE_IS_FINITE(LnOmega)) RETURN
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE MineralLogSaturationDifferential(Stoich,dLnPrimaryActivity,dLnKeqMineral,dLnOmega,ierr)
    ! Identical linear map. dLnKeq includes T and any future pressure terms.
    REAL(DP), INTENT(IN) :: Stoich(:),dLnPrimaryActivity(:),dLnKeqMineral
    REAL(DP), INTENT(OUT) :: dLnOmega
    INTEGER(I4B), INTENT(OUT) :: ierr
    CALL MineralLogSaturation(Stoich,dLnPrimaryActivity,dLnKeqMineral,dLnOmega,ierr)
  END SUBROUTINE

  PURE REAL(DP) FUNCTION expm1_local(x) RESULT(y)
    REAL(DP), INTENT(IN) :: x
    IF (ABS(x)<1.0E-4_DP) THEN
      y=x*(1.0_DP+x*(0.5_DP+x*(1.0_DP/6.0_DP+x*(1.0_DP/24.0_DP+x/120.0_DP))))
    ELSE IF (x<LOG(TINY(1.0_DP))) THEN
      y=-1.0_DP
    ELSE
      y=EXP(x)-1.0_DP
    END IF
  END FUNCTION

  PURE SUBROUTINE EvaluateKineticPrefactor(LnPower,Power,dLnPower,MonodC,MonodK,dMonodC, &
       InhibitC,InhibitK,dInhibitC,Prefactor,dPrefactor,ierr)
    ! Build product of:
    !   exp(sum(depend*ln(a or C_total))) (also exchange/surface factors)
    !   product(C/(K+C)) for Monod factors
    !   product(K/(K+C)) for inhibition AND mineral passivation.
    ! For legacy imintype 13 include volume fractions in InhibitC.
    ! The caller selects the applicable arrays for each rate type.
    ! All arrays may be empty. K's fixed. Concentration units match their K.
    ! Use the product rule without dividing by C or by a vanishing factor.
    REAL(DP), INTENT(IN) :: LnPower(:),Power(:),dLnPower(:),MonodC(:),MonodK(:),dMonodC(:)
    REAL(DP), INTENT(IN) :: InhibitC(:),InhibitK(:),dInhibitC(:)
    REAL(DP), INTENT(OUT) :: Prefactor,dPrefactor
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: logp,dlp,f,dF,scale,c,k,s
    INTEGER :: j
    Prefactor=0.0_DP
    dPrefactor=0.0_DP
    ierr=ReactionKineticsInvalidSize
    IF (SIZE(LnPower)/=SIZE(Power) .OR. SIZE(LnPower)/=SIZE(dLnPower)) RETURN
    IF (SIZE(MonodC)/=SIZE(MonodK) .OR. SIZE(MonodC)/=SIZE(dMonodC)) RETURN
    IF (SIZE(InhibitC)/=SIZE(InhibitK) .OR. SIZE(InhibitC)/=SIZE(dInhibitC)) RETURN
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(LnPower)) .OR. .NOT.ALL(IEEE_IS_FINITE(Power)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dLnPower))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(MonodC)) .OR. .NOT.ALL(IEEE_IS_FINITE(MonodK)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dMonodC))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(InhibitC)) .OR. .NOT.ALL(IEEE_IS_FINITE(InhibitK)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dInhibitC))) RETURN
    IF (ANY(MonodC<0.0_DP) .OR. ANY(MonodK<=0.0_DP) .OR. &
        ANY(InhibitC<0.0_DP) .OR. ANY(InhibitK<=0.0_DP)) RETURN

    logp=DOT_PRODUCT(LnPower,Power)
    dlp=DOT_PRODUCT(dLnPower,Power)
    ierr=ReactionKineticsNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE([logp,dlp]))) RETURN
    IF (logp>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
    IF (logp>=LOG(TINY(1.0_DP))) Prefactor=EXP(logp)
    dPrefactor=Prefactor*dlp
    DO j=1,SIZE(MonodC)
      scale=MAX(MonodC(j),MonodK(j))
      c=MonodC(j)/scale
      k=MonodK(j)/scale
      s=c+k
      f=c/s
      dF=(k/s**2)*(dMonodC(j)/scale)
      dPrefactor=dPrefactor*f+Prefactor*dF
      Prefactor=Prefactor*f
    END DO
    DO j=1,SIZE(InhibitC)
      scale=MAX(InhibitC(j),InhibitK(j))
      c=InhibitC(j)/scale
      k=InhibitK(j)/scale
      s=c+k
      f=k/s
      dF=-(k/s**2)*(dInhibitC(j)/scale)
      dPrefactor=dPrefactor*f+Prefactor*dF
      Prefactor=Prefactor*f
    END DO
    IF (.NOT.ALL(IEEE_IS_FINITE([Prefactor,dPrefactor]))) RETURN
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateMineralAffinity(Law,LnOmega,Affinity,dAffinitydLnOmega,ierr)
    TYPE(MineralRateLaw), INTENT(IN) :: Law
    REAL(DP), INTENT(IN) :: LnOmega
    REAL(DP), INTENT(OUT) :: Affinity,dAffinitydLnOmega
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: a,b,c,x,delta,dDelta,e,powerLim
    Affinity=0.0_DP
    dAffinitydLnOmega=0.0_DP
    ierr=ReactionKineticsInvalidState
    IF (.NOT.IEEE_IS_FINITE(LnOmega)) RETURN
    SELECT CASE(Law%RateType)
    CASE(RateMonod,RateIrreversible)
      Affinity=-1.0_DP
      ierr=ReactionKineticsOK
      RETURN
    CASE(RateTST,RatePrecipitationOnly,RateDissolutionOnly,RateTSTInhibition,RateTSTPassivation)
      CONTINUE
    CASE DEFAULT
      ierr=ReactionKineticsUnsupported
      RETURN
    END SELECT
    a=Law%Affinity1
    b=Law%Affinity2
    c=Law%Affinity3
    IF (.NOT.ALL(IEEE_IS_FINITE([a,b,c]))) RETURN
    IF (MIN(a,b,c)<=0.0_DP) RETURN
    ! At a clipped equilibrium choose the inactive branch's derivative.
    ierr=ReactionKineticsOK
    IF (Law%RateType==RateDissolutionOnly .OR. Law%UseDissolutionOnly) THEN
      IF (LnOmega>=0.0_DP) RETURN
    ELSE IF (Law%RateType==RatePrecipitationOnly) THEN
      IF (LnOmega<=0.0_DP) RETURN
    END IF
    IF (LnOmega==0.0_DP) THEN
      powerLim=a
      IF (c/=1.0_DP) powerLim=a*c
      IF (ABS(powerLim-1.0_DP)<=16.0_DP*EPSILON(1.0_DP)) THEN
        dAffinitydLnOmega=b**a
      ELSE IF (powerLim<1.0_DP) THEN
        ! An actual infinite slope; don't invent a finite analytic derivative.
        ierr=ReactionKineticsSingularSlope
      END IF
      RETURN
    END IF

    ierr=ReactionKineticsNumericRange
    IF (c==1.0_DP) THEN
      ! sign(lnOmega)*|Omega**b-1|**a, evaluated without cancellation.
      x=b*LnOmega
      IF (x>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
      delta=ABS(expm1_local(x))
      e=0.0_DP
      IF (x>=LOG(TINY(1.0_DP))) e=EXP(x)
      dDelta=b*e
    ELSE
      ! Legacy bounded generalized affinity:
      ! sign(lnOmega)*|exp(-b*|lnOmega|**c)-1|**a.
      x=-b*ABS(LnOmega)**c
      delta=-expm1_local(x)
      e=0.0_DP
      IF (x>=LOG(TINY(1.0_DP))) e=EXP(x)
      dDelta=0.0_DP
      IF (e>0.0_DP) dDelta=b*c*ABS(LnOmega)**(c-1.0_DP)*e
    END IF
    IF (delta<=0.0_DP) RETURN
    IF (a*LOG(delta)>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
    Affinity=SIGN(delta**a,LnOmega)
    IF (dDelta>0.0_DP) dAffinitydLnOmega=a*delta**(a-1.0_DP)*dDelta
    IF (.NOT.ALL(IEEE_IS_FINITE([Affinity,dAffinitydLnOmega]))) RETURN
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateMineralRate(Law,TemperatureK,LnOmega,ReactiveArea,Prefactor, &
       SupplyAvailable,SupplyLimit,Result,ierr,DissolutionSupply)
    TYPE(MineralRateLaw), INTENT(IN) :: Law
    REAL(DP), INTENT(IN) :: TemperatureK,LnOmega,ReactiveArea,Prefactor,SupplyLimit
    LOGICAL, INTENT(IN) :: SupplyAvailable ! ilim/=0 in the legacy supply evaluator
    TYPE(MineralRateResult), INTENT(OUT) :: Result
    INTEGER(I4B), INTENT(OUT) :: ierr
    ! Optional: the supplied cap is a dissolution reactant supply.
    ! Callers must select it using negative dissolution stoichiometry.
    LOGICAL, OPTIONAL, INTENT(IN) :: DissolutionSupply
    REAL(DP) :: act,logk,k,raw,rmixed,drdRaw,drdLimit,ratio,mag
    LOGICAL :: reverse,limitRate
    Result=MineralRateResult()
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([TemperatureK,LnOmega,ReactiveArea,Prefactor,Law%Rate25,Law%ActivationKcalMol]))) RETURN
    IF (TemperatureK<=0.0_DP .OR. ReactiveArea<0.0_DP .OR. Prefactor<0.0_DP .OR. Law%Rate25<0.0_DP) RETURN
    IF (Law%UseDiffusionLimit .AND. SupplyAvailable) THEN
      IF (.NOT.IEEE_IS_FINITE(SupplyLimit)) RETURN
      IF (SupplyLimit<0.0_DP) RETURN
    END IF
    CALL EvaluateMineralAffinity(Law,LnOmega,Result%Affinity,Result%dAffinitydLnOmega,ierr)
    IF (ierr/=ReactionKineticsOK) RETURN
    Result%LnSaturationRatio=LnOmega
    act=Law%ActivationKcalMol/KineticGasConstantKcal
    k=0.0_DP
    ierr=ReactionKineticsNumericRange
    IF (Law%Rate25>0.0_DP) THEN
      logk=LOG(Law%Rate25)+act*(1.0_DP/KineticReferenceTemperatureK-1.0_DP/TemperatureK)
      IF (logk>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
      IF (logk>=LOG(TINY(1.0_DP))) k=EXP(logk)
    END IF
    Result%RateCoefficient=k
    raw=k*Prefactor*Result%Affinity
    rmixed=raw
    drdRaw=1.0_DP
    drdLimit=0.0_DP
    ! Preserve the precipitation-only default. The optional reverse cap
    ! is applied to dissolution, not to precipitation (the opposite reactants).
    ! At raw=0 retain the intrinsic TST slope. For positive caps the
    ! first derivative agrees from both sides, even for unequal caps.
    reverse=.FALSE.
    IF (PRESENT(DissolutionSupply)) reverse=DissolutionSupply
    IF (reverse) THEN
      limitRate=raw<0.0_DP .AND. ANY(Law%RateType== &
           [RateTST,RateDissolutionOnly,RateTSTInhibition,RateTSTPassivation])
    ELSE
      limitRate=raw>0.0_DP .AND. ANY(Law%RateType== &
           [RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation])
    END IF
    IF (Law%UseDiffusionLimit .AND. SupplyAvailable .AND. limitRate) THEN
      Result%SupplyLimited=.TRUE.
      mag=ABS(raw)
      IF (SupplyLimit==0.0_DP) THEN
        rmixed=0.0_DP
        drdRaw=0.0_DP
        drdLimit=1.0_DP  ! one-sided derivative for increasing supply
      ELSE IF (mag<=SupplyLimit) THEN
        ratio=mag/SupplyLimit
        rmixed=SIGN(mag/(1.0_DP+ratio),raw)
        drdRaw=1.0_DP/(1.0_DP+ratio)**2
        drdLimit=(ratio/(1.0_DP+ratio))**2
      ELSE
        ratio=SupplyLimit/mag
        rmixed=SIGN(SupplyLimit/(1.0_DP+ratio),raw)
        drdRaw=(ratio/(1.0_DP+ratio))**2
        drdLimit=1.0_DP/(1.0_DP+ratio)**2
      END IF
      ! The derivative w.r.t. the positive cap is negative for dissolution.
      drdLimit=SIGN(drdLimit,raw)
    END IF
    Result%SurfaceRate=raw
    Result%MixedSurfaceRate=rmixed
    Result%BulkRate=ReactiveArea*rmixed
    Result%dRatedT=ReactiveArea*drdRaw*raw*(act/TemperatureK**2)
    Result%dRatedLnOmega=ReactiveArea*drdRaw*k*Prefactor*Result%dAffinitydLnOmega
    Result%dRatedArea=rmixed
    Result%dRatedPrefactor=ReactiveArea*drdRaw*k*Result%Affinity
    Result%dRatedSupply=ReactiveArea*drdLimit
    IF (.NOT.ALL(IEEE_IS_FINITE([Result%BulkRate,Result%dRatedT,Result%dRatedLnOmega, &
        Result%dRatedArea,Result%dRatedPrefactor,Result%dRatedSupply]))) RETURN
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE MineralRateDifferential(Result,dTemperatureK,dLnOmega,dArea,dPrefactor,dSupply,dRate,ierr)
    TYPE(MineralRateResult), INTENT(IN) :: Result
    REAL(DP), INTENT(IN) :: dTemperatureK,dLnOmega,dArea,dPrefactor,dSupply
    REAL(DP), INTENT(OUT) :: dRate
    INTEGER(I4B), INTENT(OUT) :: ierr
    dRate=0.0_DP
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([dTemperatureK,dLnOmega,dArea,dPrefactor,dSupply]))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([Result%dRatedT,Result%dRatedLnOmega,Result%dRatedArea, &
        Result%dRatedPrefactor,Result%dRatedSupply]))) RETURN
    dRate=Result%dRatedT*dTemperatureK+Result%dRatedLnOmega*dLnOmega+ &
        Result%dRatedArea*dArea+Result%dRatedPrefactor*dPrefactor+Result%dRatedSupply*dSupply
    ierr=ReactionKineticsNumericRange
    IF (.NOT.IEEE_IS_FINITE(dRate)) RETURN
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE MineralRateDifferentialsLaggedSupply(Result,dTemperatureK,dLnOmega,dArea,dPrefactor,dRate,ierr,dSupply)
    ! Independent Newton directions, evaluated with the same partials
    ! of the already-validated mineral rate. Omitted dSupply means fixed supply.
    TYPE(MineralRateResult), INTENT(IN) :: Result
    REAL(DP), INTENT(IN) :: dTemperatureK(:),dLnOmega(:),dArea(:),dPrefactor(:)
    REAL(DP), OPTIONAL, INTENT(IN) :: dSupply(:)
    REAL(DP), INTENT(OUT) :: dRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,j
    dRate=0.0_DP
    n=SIZE(dRate)
    ierr=ReactionKineticsInvalidSize
    IF (SIZE(dTemperatureK)/=n .OR. SIZE(dLnOmega)/=n .OR. &
        SIZE(dArea)/=n .OR. SIZE(dPrefactor)/=n) RETURN
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(dTemperatureK)) .OR. .NOT.ALL(IEEE_IS_FINITE(dLnOmega)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dArea)) .OR. .NOT.ALL(IEEE_IS_FINITE(dPrefactor))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([Result%dRatedT,Result%dRatedLnOmega,Result%dRatedArea, &
        Result%dRatedPrefactor,Result%dRatedSupply]))) RETURN
    IF (PRESENT(dSupply)) THEN
      IF (SIZE(dSupply)/=n) THEN
        ierr=ReactionKineticsInvalidSize
        RETURN
      END IF
      IF (.NOT.ALL(IEEE_IS_FINITE(dSupply))) RETURN
      !$OMP SIMD
      DO j=1,n
        dRate(j)=Result%dRatedT*dTemperatureK(j)+Result%dRatedLnOmega*dLnOmega(j)+ &
            Result%dRatedArea*dArea(j)+Result%dRatedPrefactor*dPrefactor(j)+Result%dRatedSupply*dSupply(j)
      END DO
      !$OMP END SIMD
    ELSE
      !$OMP SIMD
      DO j=1,n
        dRate(j)=Result%dRatedT*dTemperatureK(j)+Result%dRatedLnOmega*dLnOmega(j)+ &
            Result%dRatedArea*dArea(j)+Result%dRatedPrefactor*dPrefactor(j)+Result%dRatedSupply*0.0_DP
      END DO
      !$OMP END SIMD
    END IF
    ierr=ReactionKineticsNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE(dRate))) RETURN
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE LimitMineralDissolution(OldVolumeFraction,MolarVolume,TimeStep,RawRates,dRawRates, &
       Rates,dRates,NewVolumeFraction,dNewVolumeFraction,Depleted,ierr)
    ! Optional active-set guard for parallel mechanisms of ONE physical mineral.
    ! Hold accepted old volume, molar volume and timestep fixed.
    ! If depletion would occur, leave precipitation unchanged and reduce
    ! the dissolution magnitudes proportionally. This differs from legacy
    ! reaction, which assigns the entire clipped rate to its first mechanism.
    ! Preserving mechanism rates avoids moving stoichiometry between pathways.
    ! Do NOT use independently for associated minerals sharing an inventory;
    ! those pathways must be grouped or handled by a dedicated inventory model.
    REAL(DP), INTENT(IN) :: OldVolumeFraction,MolarVolume,TimeStep,RawRates(:),dRawRates(:)
    REAL(DP), INTENT(OUT) :: Rates(:),dRates(:),NewVolumeFraction,dNewVolumeFraction
    LOGICAL, INTENT(OUT) :: Depleted
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: capacity,positive,negative,dpositive,dnegative,factor,dfactor
    INTEGER :: j,n
    Rates=0.0_DP
    dRates=0.0_DP
    NewVolumeFraction=0.0_DP
    dNewVolumeFraction=0.0_DP
    Depleted=.FALSE.
    n=SIZE(RawRates)
    ierr=ReactionKineticsInvalidSize
    IF (n==0 .OR. SIZE(dRawRates)/=n .OR. SIZE(Rates)/=n .OR. SIZE(dRates)/=n) RETURN
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([OldVolumeFraction,MolarVolume,TimeStep]))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(RawRates)) .OR. .NOT.ALL(IEEE_IS_FINITE(dRawRates))) RETURN
    IF (OldVolumeFraction<0.0_DP .OR. MolarVolume<=0.0_DP .OR. TimeStep<=0.0_DP) RETURN
    capacity=OldVolumeFraction/(MolarVolume*TimeStep)
    Rates=RawRates
    dRates=dRawRates
    Depleted=SUM(RawRates)<-capacity
    IF (Depleted) THEN
      positive=SUM(RawRates,MASK=RawRates>=0.0_DP)
      negative=SUM(RawRates,MASK=RawRates<0.0_DP)
      dpositive=SUM(dRawRates,MASK=RawRates>=0.0_DP)
      dnegative=SUM(dRawRates,MASK=RawRates<0.0_DP)
      factor=(capacity+positive)/(-negative)
      dfactor=(dpositive+factor*dnegative)/(-negative)
      DO j=1,n
        IF (RawRates(j)>=0.0_DP) CYCLE
        Rates(j)=factor*RawRates(j)
        dRates(j)=factor*dRawRates(j)+dfactor*RawRates(j)
      END DO
      NewVolumeFraction=0.0_DP
      dNewVolumeFraction=0.0_DP
    ELSE
      NewVolumeFraction=MAX(0.0_DP,OldVolumeFraction+MolarVolume*TimeStep*SUM(Rates))
      dNewVolumeFraction=MolarVolume*TimeStep*SUM(dRates)
    END IF
    ierr=ReactionKineticsOK
  END SUBROUTINE

  PURE SUBROUTINE BuildMineralComponentTransfer(Stoich,Rates,dRates,TransferRate,dTransferRate,ierr)
    ! Stoich(rate_entry,component) is mumin, one row per parallel path.
    ! Positive transfer INTO combined mobile/aqueous-gas components.
    ! Positive precipitation consumes its component stoichiometry.
    ! Pass TransferRate directly to EvaluateCellResidual. DO NOT also put
    ! these same minerals in the stored inventory of that balance.
    ! No special case for ikh2o, and no additional phi*S_w multiplication.
    REAL(DP), INTENT(IN) :: Stoich(:,:),Rates(:),dRates(:)
    REAL(DP), INTENT(OUT) :: TransferRate(:),dTransferRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TransferRate=0.0_DP
    dTransferRate=0.0_DP
    ierr=ReactionKineticsInvalidSize
    IF (SIZE(Stoich,1)/=SIZE(Rates) .OR. SIZE(dRates)/=SIZE(Rates) .OR. &
        SIZE(Stoich,2)/=SIZE(TransferRate) .OR. SIZE(dTransferRate)/=SIZE(TransferRate)) RETURN
    ierr=ReactionKineticsInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(Stoich)) .OR. .NOT.ALL(IEEE_IS_FINITE(Rates)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dRates))) RETURN
    TransferRate=-MATMUL(TRANSPOSE(Stoich),Rates)
    dTransferRate=-MATMUL(TRANSPOSE(Stoich),dRates)
    ierr=ReactionKineticsOK
  END SUBROUTINE
END MODULE MultiphaseReactionKinetics
