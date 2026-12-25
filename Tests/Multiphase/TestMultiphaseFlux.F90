PROGRAM TestMultiphaseFlux

  USE crunchtype, ONLY: DP,I4B
  USE FluidProperties, ONLY: PhaseFlowProperties
  USE MultiphaseFlux
  IMPLICIT NONE

  ! All data are synthetic SI values, selected to exercise the face
  ! algorithms independently of the existing CrunchFlow grid arrays.
  INTEGER, PARAMETER :: nc = 3
  REAL(DP), PARAMETER :: KLeft=2.0E-14_DP, KRight=1.0E-15_DP
  REAL(DP), PARAMETER :: deltaKLeft=3.0E-15_DP,deltaKRight=-2.0E-16_DP
  REAL(DP), PARAMETER :: TwLeft(nc)=[20.0_DP,75.0_DP,-2.0_DP]
  REAL(DP), PARAMETER :: TwRight(nc)=[30.0_DP,50.0_DP,3.0_DP]
  REAL(DP), PARAMETER :: TgLeft(nc)=[9.0_DP,11.0_DP,-1.0_DP]
  REAL(DP), PARAMETER :: TgRight(nc)=[15.0_DP,25.0_DP,-4.0_DP]
  REAL(DP), PARAMETER :: deltaTwLeft(nc)=[1.0_DP,-2.0_DP,0.2_DP]
  REAL(DP), PARAMETER :: deltaTwRight(nc)=[-1.0_DP,3.0_DP,-0.1_DP]
  REAL(DP), PARAMETER :: deltaTgLeft(nc)=[0.4_DP,-0.8_DP,0.2_DP]
  REAL(DP), PARAMETER :: deltaTgRight(nc)=[-0.3_DP,1.2_DP,-0.6_DP]

  TYPE(DarcyFaceGeometry) :: geo,reverseGeo,workGeo
  TYPE(FaceTransmissibility) :: trans,reverseTrans,workTrans,plusTrans,minusTrans
  TYPE(DarcyPhaseState) :: wLeft,wRight,gLeft,gRight,trialLeft,trialRight,emptyState
  TYPE(DarcyPhaseDifferential) :: dwLeft,dwRight,dgLeft,dgRight,zeroDirection,tieDirection
  TYPE(PhaseDarcyFlux) :: wFlux,gFlux,workFlux,reverseFlux
  TYPE(PhaseDarcyFluxDifferential) :: workDiff
  REAL(DP) :: wRate(nc),gRate(nc),totalRate(nc),reverseRate(nc),outLeft(nc),outRight(nc)
  REAL(DP) :: expectedH,expectedQ,deltaH,fdH
  REAL(DP), PARAMETER :: h=1.0E-4_DP
  INTEGER(I4B) :: ierr

  geo%Area=2.5_DP
  geo%LeftDistance=0.25_DP
  geo%RightDistance=0.75_DP
  geo%GravityNormal=0.0_DP

  CALL ComputeFaceTransmissibility(geo,KLeft,KRight,trans,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. trans%IsOpen,'heterogeneous face transmissibility')
  expectedH=1.0_DP/(geo%LeftDistance/KLeft+geo%RightDistance/KRight)
  CALL near(trans%PerArea,expectedH,1.0E-12_DP,0.0_DP,'distance-weighted intrinsic transmissibility')

  CALL ComputeFaceTransmissibility(geo,KLeft+h*deltaKLeft,KRight+h*deltaKRight,plusTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK,'forward permeability perturbation')
  CALL ComputeFaceTransmissibility(geo,KLeft-h*deltaKLeft,KRight-h*deltaKRight,minusTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK,'backward permeability perturbation')
  deltaH=trans%dPerArea_dKLeft*deltaKLeft+trans%dPerArea_dKRight*deltaKRight
  fdH=(plusTrans%PerArea-minusTrans%PerArea)/(2*h)
  CALL near(deltaH,fdH,1.0E-7_DP,1.0E-25_DP,'analytic transmissibility differential')

  CALL ComputeFaceTransmissibility(geo,KLeft,KLeft,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK,'uniform permeability face')
  CALL near(workTrans%PerArea,KLeft/(geo%LeftDistance+geo%RightDistance), &
      1.0E-12_DP,0.0_DP,'uniform medium limit')
  CALL ComputeFaceTransmissibility(geo,1.0E-25_DP,1.0E-12_DP,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK,'extremely low permeability')
  CALL near(workTrans%PerArea,1.0_DP/(geo%LeftDistance/1.0E-25_DP+geo%RightDistance/1.0E-12_DP), &
      1.0E-12_DP,0.0_DP,'no artificial permeability floor')

  wLeft=make_state(2.0E5_DP,0.65_DP,1000.0_DP,1.0E-3_DP)
  wRight=make_state(1.9E5_DP,0.25_DP,1015.0_DP,1.1E-3_DP)
  ! Different capillary pressures make gas flow opposite to water.
  gLeft=make_state(wLeft%PressureAbsPa+2.0E4_DP,0.15_DP,2.0_DP,1.2E-5_DP)
  gRight=make_state(wRight%PressureAbsPa+4.0E4_DP,0.60_DP,3.0_DP,1.5E-5_DP)

  CALL EvaluatePhaseDarcyFlux(geo,trans,wLeft,wRight,wFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'aqueous Darcy flux')
  CALL check(wFlux%UpstreamSide == FluxUpstreamLeft,'liquid upwind cell')
  expectedQ=geo%Area*expectedH*wLeft%RelativePermeability/wLeft%Fluid%DynamicViscosity &
      *(wLeft%PressureAbsPa-wRight%PressureAbsPa)
  CALL near(wFlux%VolumeRate,expectedQ,1.0E-12_DP,0.0_DP,'aqueous volume rate')
  CALL near(wFlux%DarcyVelocity,expectedQ/geo%Area,1.0E-12_DP,0.0_DP,'aqueous Darcy velocity m/s')
  CALL near(wFlux%MassRate,expectedQ*wLeft%Fluid%MassDensity,1.0E-12_DP,0.0_DP,'aqueous mass rate kg/s')

  CALL EvaluatePhaseDarcyFlux(geo,trans,gLeft,gRight,gFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gas Darcy flux')
  CALL check(gFlux%UpstreamSide == FluxUpstreamRight,'separate gas donor')
  expectedQ=geo%Area*expectedH*gRight%RelativePermeability/gRight%Fluid%DynamicViscosity &
      *(gLeft%PressureAbsPa-gRight%PressureAbsPa)
  CALL near(gFlux%VolumeRate,expectedQ,1.0E-12_DP,0.0_DP,'gas volume rate')
  CALL check(wFlux%VolumeRate > 0.0_DP .AND. gFlux%VolumeRate < 0.0_DP,'countercurrent phase flow')

  CALL EvaluatePhaseComponentAdvection(wFlux,TwLeft,TwRight,wRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'aqueous component advection')
  CALL EvaluatePhaseComponentAdvection(gFlux,TgLeft,TgRight,gRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gas component advection')
  CALL near_vec(wRate,wFlux%VolumeRate*TwLeft,1.0E-12_DP,0.0_DP,'aqueous donor concentrations')
  CALL near_vec(gRate,gFlux%VolumeRate*TgRight,1.0E-12_DP,0.0_DP,'gas donor concentrations')
  totalRate=wRate+gRate
  outLeft=totalRate
  outRight=-totalRate
  CALL check(ALL(outLeft+outRight == 0.0_DP),'one conservative rate per interior face')

  ! Gravity and variable density. Reverse the orientation of the same
  ! physical face; the rates must change sign and preserve the donor.
  geo%GravityNormal=-3.2_DP
  reverseGeo%Area=geo%Area
  reverseGeo%LeftDistance=geo%RightDistance
  reverseGeo%RightDistance=geo%LeftDistance
  reverseGeo%GravityNormal=-geo%GravityNormal
  CALL ComputeFaceTransmissibility(reverseGeo,KRight,KLeft,reverseTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK,'reverse face geometry')

  CALL EvaluatePhaseDarcyFlux(geo,trans,wLeft,wRight,wFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gravity-corrected liquid flow')
  CALL near(wFlux%DrivingPressurePa,wLeft%PressureAbsPa-wRight%PressureAbsPa+ &
      geo%GravityNormal*(geo%LeftDistance*wLeft%Fluid%MassDensity+ &
                         geo%RightDistance*wRight%Fluid%MassDensity),1.0E-12_DP,0.0_DP, &
      'distance-weighted gravity pressure')
  CALL EvaluatePhaseDarcyFlux(reverseGeo,reverseTrans,wRight,wLeft,reverseFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'reversed liquid face')
  CALL near(reverseFlux%VolumeRate,-wFlux%VolumeRate,1.0E-12_DP,0.0_DP,'antisymmetric liquid volume rate')
  CALL near(reverseFlux%MassRate,-wFlux%MassRate,1.0E-12_DP,0.0_DP,'antisymmetric liquid mass rate')
  CALL EvaluatePhaseComponentAdvection(wFlux,TwLeft,TwRight,wRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gravity liquid advection')
  CALL EvaluatePhaseComponentAdvection(reverseFlux,TwRight,TwLeft,reverseRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'reverse liquid advection')
  CALL near_vec(reverseRate,-wRate,1.0E-12_DP,0.0_DP,'conservative reversed liquid component rate')

  CALL EvaluatePhaseDarcyFlux(geo,trans,gLeft,gRight,gFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gravity-corrected gas flow')
  CALL EvaluatePhaseDarcyFlux(reverseGeo,reverseTrans,gRight,gLeft,reverseFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'reversed gas face')
  CALL near(reverseFlux%VolumeRate,-gFlux%VolumeRate,1.0E-12_DP,0.0_DP,'antisymmetric gas volume rate')
  CALL EvaluatePhaseComponentAdvection(gFlux,TgLeft,TgRight,gRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gravity gas advection')
  CALL EvaluatePhaseComponentAdvection(reverseFlux,TgRight,TgLeft,reverseRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'reverse gas advection')
  CALL near_vec(reverseRate,-gRate,1.0E-12_DP,0.0_DP,'conservative reversed gas component rate')

  ! Analytic directional derivatives of the COMPLETE advective face
  ! contribution, including both local permeability changes, both
  ! pressures/densities, donor mobility and donor component derivatives.
  dwLeft=make_direction(4.0E3_DP,0.03_DP,5.0_DP,2.0E-5_DP)
  dwRight=make_direction(-2.5E3_DP,-0.04_DP,-3.0_DP,-1.0E-5_DP)
  dgLeft=make_direction(dwLeft%dPressurePa+1.0E3_DP,0.025_DP,0.1_DP,1.4E-6_DP)
  dgRight=make_direction(dwRight%dPressurePa-1.5E3_DP,-0.02_DP,-0.2_DP,-0.6E-6_DP)
  CALL test_differential(geo,KLeft,KRight,wLeft,wRight,dwLeft,dwRight, &
      TwLeft,TwRight,deltaTwLeft,deltaTwRight)
  CALL test_differential(geo,KLeft,KRight,gLeft,gRight,dgLeft,dgRight, &
      TgLeft,TgRight,deltaTgLeft,deltaTgRight)

  ! Hydrostatic balance with unequal half widths and varying density.
  workGeo=geo
  workGeo%GravityNormal=-9.80665_DP
  trialLeft=wLeft
  trialRight=wRight
  trialRight%PressureAbsPa=trialLeft%PressureAbsPa+workGeo%GravityNormal* &
      (workGeo%LeftDistance*trialLeft%Fluid%MassDensity+workGeo%RightDistance*trialRight%Fluid%MassDensity)
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'hydrostatic state')
  CALL near(workFlux%DrivingPressurePa,0.0_DP,0.0_DP,1.0E-10_DP,'hydrostatic pressure cancellation')
  CALL near(workFlux%VolumeRate,0.0_DP,0.0_DP,1.0E-20_DP,'no spurious hydrostatic flow')

  ! At exactly zero potential drop choose a reproducible generalized
  ! derivative: left donor. The advection Jacobian must NOT vanish
  ! merely because the base flux is zero.
  workGeo%GravityNormal=0.0_DP
  trialLeft=wLeft
  trialRight=wRight
  trialRight%PressureAbsPa=trialLeft%PressureAbsPa
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workFlux%UpstreamSide == FluxUpstreamLeft,'exact tie branch')
  CALL check(workFlux%VolumeRate == 0.0_DP,'zero drive gives zero volume rate')
  tieDirection=make_direction(1.0E4_DP,0.0_DP,0.0_DP,0.0_DP)
  CALL EvaluatePhaseDarcyFluxDifferential(workGeo,trans,trialLeft,trialRight,0.0_DP,0.0_DP, &
      tieDirection,zeroDirection,workFlux,workDiff,ierr)
  CALL check(ierr == MultiphaseFluxOK,'tie directional derivative')
  CALL EvaluatePhaseComponentAdvectionDifferential(workFlux,workDiff,TwLeft,TwRight, &
      deltaTwLeft,deltaTwRight,reverseRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'tie derivative of advection')
  CALL near_vec(reverseRate,workDiff%dVolumeRate*TwLeft,1.0E-12_DP,0.0_DP,'retain dQ term at Q=0')
  CALL check(workDiff%dVolumeRate > 0.0_DP,'nonzero Jacobian at hydrostatic equilibrium')
  trialLeft=perturbed(trialLeft,tieDirection,h)
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'one-sided tie perturbation')
  CALL near(workFlux%VolumeRate/h,workDiff%dVolumeRate,1.0E-10_DP,1.0E-20_DP,'tie one-sided derivative')

  ! Phase appearance: mobility vanishes in an absent-gas donor, but
  ! cannot block invasion of a cell from a mobile-gas neighbor.
  trialLeft=gLeft
  trialRight=gRight
  trialLeft%RelativePermeability=0.0_DP
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gas invasion into zero gas saturation')
  CALL check(workFlux%UpstreamSide == FluxUpstreamRight .AND. workFlux%VolumeRate < 0.0_DP, &
      'mobile gas flows into gas-free receiver')
  trialLeft%PressureAbsPa=trialRight%PressureAbsPa+1.0E4_DP
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'absent gas donor')
  CALL check(workFlux%UpstreamSide == FluxUpstreamLeft .AND. workFlux%VolumeRate == 0.0_DP, &
      'absent donor cannot export gas')
  CALL EvaluatePhaseComponentAdvection(workFlux,TgLeft,TgRight,gRate,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. ALL(gRate == 0.0_DP),'no virtual-gas advection')
  ! One-sided perturbation of an absent donor's mobility: the base rate
  ! is zero, but a newly mobile gas can have a nonzero derivative.
  tieDirection=make_direction(0.0_DP,0.02_DP,0.0_DP,0.0_DP)
  CALL EvaluatePhaseDarcyFluxDifferential(workGeo,trans,trialLeft,trialRight,0.0_DP,0.0_DP, &
      tieDirection,zeroDirection,workFlux,workDiff,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workDiff%dVolumeRate > 0.0_DP,'gas mobility endpoint derivative')
  CALL EvaluatePhaseComponentAdvectionDifferential(workFlux,workDiff,TgLeft,TgRight, &
      deltaTgLeft,deltaTgRight,reverseRate,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gas mobility endpoint component derivative')
  CALL near_vec(reverseRate,workDiff%dVolumeRate*TgLeft,1.0E-12_DP,0.0_DP,'endpoint donor term retained')
  trialLeft=perturbed(trialLeft,tieDirection,h)
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'one-sided gas mobility perturbation')
  CALL near(workFlux%VolumeRate/h,workDiff%dVolumeRate,1.0E-10_DP,1.0E-20_DP,'gas mobility one-sided slope')
  trialLeft%RelativePermeability=0.0_DP
  trialRight%RelativePermeability=0.0_DP
  CALL EvaluatePhaseDarcyFlux(workGeo,trans,trialRight,trialLeft,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workFlux%VolumeRate == 0.0_DP,'both gas-free cells')

  ! Closed face: even uninitialized fluid states can safely be skipped.
  CALL ComputeFaceTransmissibility(workGeo,0.0_DP,KRight,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. .NOT.workTrans%IsOpen,'impermeable layer')
  CALL EvaluatePhaseDarcyFlux(workGeo,workTrans,emptyState,emptyState,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workFlux%UpstreamSide == FluxNoUpstream,'sealed face skipped')
  CALL check(workFlux%VolumeRate == 0.0_DP .AND. workFlux%MassRate == 0.0_DP,'sealed face rates')
  CALL EvaluatePhaseDarcyFluxDifferential(workGeo,workTrans,emptyState,emptyState, &
      deltaKLeft,deltaKRight,zeroDirection,zeroDirection,workFlux,workDiff,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workDiff%dVolumeRate == 0.0_DP,'fixed closed topology derivative')
  CALL EvaluatePhaseComponentAdvectionDifferential(workFlux,workDiff,TgLeft,TgRight, &
      deltaTgLeft,deltaTgRight,reverseRate,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. ALL(reverseRate == 0.0_DP),'closed-face component derivative')
  workGeo%Area=0.0_DP
  CALL ComputeFaceTransmissibility(workGeo,KLeft,KRight,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. .NOT.workTrans%IsOpen,'explicit no-flow face area')

  ! Face-centered Dirichlet state: distance to exterior state is zero,
  ! so no artificial second rock half-cell is introduced.
  workGeo=geo
  workGeo%GravityNormal=0.0_DP
  workGeo%RightDistance=0.0_DP
  CALL ComputeFaceTransmissibility(workGeo,KLeft,0.0_DP,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workTrans%IsOpen,'Dirichlet boundary transmissibility')
  CALL near(workTrans%PerArea,KLeft/workGeo%LeftDistance,1.0E-12_DP,0.0_DP,'one-sided distance')
  CALL check(workTrans%dPerArea_dKRight == 0.0_DP,'boundary exterior permeability ignored')
  trialRight=wRight
  trialRight%PressureAbsPa=wLeft%PressureAbsPa+2.0E4_DP
  CALL EvaluatePhaseDarcyFlux(workGeo,workTrans,wLeft,trialRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxOK .AND. workFlux%UpstreamSide == FluxUpstreamRight,'Dirichlet inflow state')
  expectedQ=workGeo%Area*workTrans%PerArea*trialRight%RelativePermeability/ &
      trialRight%Fluid%DynamicViscosity*(wLeft%PressureAbsPa-trialRight%PressureAbsPa)
  CALL near(workFlux%VolumeRate,expectedQ,1.0E-12_DP,0.0_DP,'boundary flow rate')

  ! Rejected geometry/state and inconsistent concentration sizes.
  CALL ComputeFaceTransmissibility(geo,-KLeft,KRight,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxInvalidGeometry,'negative rock permeability rejected')
  workGeo=geo
  workGeo%LeftDistance=-0.25_DP
  CALL ComputeFaceTransmissibility(workGeo,KLeft,KRight,workTrans,ierr)
  CALL check(ierr == MultiphaseFluxInvalidGeometry,'negative distance rejected')
  trialLeft=wLeft
  trialLeft%RelativePermeability=-0.01_DP
  CALL EvaluatePhaseDarcyFlux(geo,trans,trialLeft,wRight,workFlux,ierr)
  CALL check(ierr == MultiphaseFluxInvalidState,'negative phase mobility rejected')
  CALL EvaluatePhaseComponentAdvection(wFlux,TwLeft(1:2),TwRight,wRate,ierr)
  CALL check(ierr == MultiphaseFluxInvalidSize,'component array shape mismatch')

  PRINT '(A)', 'PASS: conservative Darcy fluxes, gravity, phase upwinding, gas invasion, and analytic derivatives.'

CONTAINS

  FUNCTION make_state(Pressure,Kr,Rho,Mu) RESULT(State)
    REAL(DP), INTENT(IN) :: Pressure,Kr,Rho,Mu
    TYPE(DarcyPhaseState) :: State
    State=DarcyPhaseState()
    State%PressureAbsPa=Pressure
    State%RelativePermeability=Kr
    State%Fluid%MassDensity=Rho
    State%Fluid%DynamicViscosity=Mu
  END FUNCTION make_state

  FUNCTION make_direction(deltaPressure,deltaKr,deltaRho,deltaMu) RESULT(Direction)
    REAL(DP), INTENT(IN) :: deltaPressure,deltaKr,deltaRho,deltaMu
    TYPE(DarcyPhaseDifferential) :: Direction
    Direction=DarcyPhaseDifferential()
    Direction%dPressurePa=deltaPressure
    Direction%dRelativePermeability=deltaKr
    Direction%Fluid%dMassDensity=deltaRho
    Direction%Fluid%dDynamicViscosity=deltaMu
  END FUNCTION make_direction

  FUNCTION perturbed(State,Direction,Step) RESULT(Trial)
    TYPE(DarcyPhaseState), INTENT(IN) :: State
    TYPE(DarcyPhaseDifferential), INTENT(IN) :: Direction
    REAL(DP), INTENT(IN) :: Step
    TYPE(DarcyPhaseState) :: Trial
    Trial=State
    Trial%PressureAbsPa=State%PressureAbsPa+Step*Direction%dPressurePa
    Trial%RelativePermeability=State%RelativePermeability+Step*Direction%dRelativePermeability
    Trial%Fluid%MassDensity=State%Fluid%MassDensity+Step*Direction%Fluid%dMassDensity
    Trial%Fluid%DynamicViscosity=State%Fluid%DynamicViscosity+Step*Direction%Fluid%dDynamicViscosity
  END FUNCTION perturbed

  SUBROUTINE test_differential(Geometry,KL,KR,L,R,dL,dR,CL,CR,dCL,dCR)
    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    REAL(DP), INTENT(IN) :: KL,KR,CL(:),CR(:),dCL(:),dCR(:)
    TYPE(DarcyPhaseState), INTENT(IN) :: L,R
    TYPE(DarcyPhaseDifferential), INTENT(IN) :: dL,dR
    TYPE(FaceTransmissibility) :: T0,Tp,Tm
    TYPE(PhaseDarcyFlux) :: F0,Fp,Fm
    TYPE(PhaseDarcyFluxDifferential) :: dF
    REAL(DP) :: dRate(SIZE(CL)),plusRate(SIZE(CL)),minusRate(SIZE(CL))
    INTEGER(I4B) :: status

    CALL ComputeFaceTransmissibility(Geometry,KL,KR,T0,status)
    CALL check(status == MultiphaseFluxOK,'base differential transmissibility')
    CALL EvaluatePhaseDarcyFlux(Geometry,T0,L,R,F0,status)
    CALL check(status == MultiphaseFluxOK,'base differential face flux')
    CALL EvaluatePhaseDarcyFluxDifferential(Geometry,T0,L,R,deltaKLeft,deltaKRight,dL,dR,F0,dF,status)
    CALL check(status == MultiphaseFluxOK,'analytic face flux differential')
    CALL EvaluatePhaseComponentAdvectionDifferential(F0,dF,CL,CR,dCL,dCR,dRate,status)
    CALL check(status == MultiphaseFluxOK,'analytic component rate differential')

    CALL ComputeFaceTransmissibility(Geometry,KL+h*deltaKLeft,KR+h*deltaKRight,Tp,status)
    CALL check(status == MultiphaseFluxOK,'forward differential resistance')
    CALL EvaluatePhaseDarcyFlux(Geometry,Tp,perturbed(L,dL,h),perturbed(R,dR,h),Fp,status)
    CALL check(status == MultiphaseFluxOK .AND. Fp%UpstreamSide == F0%UpstreamSide,'forward fixed branch')
    CALL EvaluatePhaseComponentAdvection(Fp,CL+h*dCL,CR+h*dCR,plusRate,status)
    CALL check(status == MultiphaseFluxOK,'forward component advection')
    CALL ComputeFaceTransmissibility(Geometry,KL-h*deltaKLeft,KR-h*deltaKRight,Tm,status)
    CALL check(status == MultiphaseFluxOK,'backward differential resistance')
    CALL EvaluatePhaseDarcyFlux(Geometry,Tm,perturbed(L,dL,-h),perturbed(R,dR,-h),Fm,status)
    CALL check(status == MultiphaseFluxOK .AND. Fm%UpstreamSide == F0%UpstreamSide,'backward fixed branch')
    CALL EvaluatePhaseComponentAdvection(Fm,CL-h*dCL,CR-h*dCR,minusRate,status)
    CALL check(status == MultiphaseFluxOK,'backward component advection')

    CALL near(dF%dDrivingPressurePa,(Fp%DrivingPressurePa-Fm%DrivingPressurePa)/(2*h), &
        1.0E-7_DP,1.0E-7_DP,'potential derivative')
    CALL near(dF%dUpstreamMobility,(Fp%UpstreamMobility-Fm%UpstreamMobility)/(2*h), &
        1.0E-7_DP,1.0E-7_DP,'mobility derivative')
    CALL near(dF%dDarcyVelocity,(Fp%DarcyVelocity-Fm%DarcyVelocity)/(2*h), &
        1.0E-7_DP,1.0E-18_DP,'Darcy velocity derivative')
    CALL near(dF%dVolumeRate,(Fp%VolumeRate-Fm%VolumeRate)/(2*h), &
        1.0E-7_DP,1.0E-18_DP,'phase volume rate derivative')
    CALL near(dF%dMassRate,(Fp%MassRate-Fm%MassRate)/(2*h), &
        1.0E-7_DP,1.0E-15_DP,'phase mass rate derivative')
    CALL near_vec(dRate,(plusRate-minusRate)/(2*h),1.0E-7_DP,1.0E-15_DP,'component rate derivative')
  END SUBROUTINE test_differential

  SUBROUTINE check(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      PRINT '(A)', 'FAIL: '//message
      ERROR STOP 1
    END IF
  END SUBROUTINE check

  SUBROUTINE near(actual,expected,rtol,atol,message)
    REAL(DP), INTENT(IN) :: actual,expected,rtol,atol
    CHARACTER(*), INTENT(IN) :: message
    IF (ABS(actual-expected) > atol+rtol*ABS(expected)) THEN
      PRINT '(A,2ES24.15)', 'FAIL: '//message//' actual, expected: ',actual,expected
      ERROR STOP 1
    END IF
  END SUBROUTINE near

  SUBROUTINE near_vec(actual,expected,rtol,atol,message)
    REAL(DP), INTENT(IN) :: actual(:),expected(:),rtol,atol
    CHARACTER(*), INTENT(IN) :: message
    IF (ANY(ABS(actual-expected) > atol+rtol*ABS(expected))) THEN
      PRINT '(A,ES24.15)', 'FAIL: '//message//' max error: ',MAXVAL(ABS(actual-expected))
      ERROR STOP 1
    END IF
  END SUBROUTINE near_vec

END PROGRAM TestMultiphaseFlux
