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

MODULE MultiphaseFlux

  USE crunchtype, ONLY: DP, I4B
  USE FluidProperties, ONLY: PhaseFlowProperties, PhaseFlowDifferential
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Initial conservative two-point Darcy/advective face fluxes.
  ! Applies to an orthogonal finite-volume grid with a diagonal (or
  ! appropriately aligned) intrinsic permeability tensor. One face is
  ! evaluated ONCE, oriented from its Left cell to its Right cell.
  ! Positive results are outflow from Left and inflow to Right.
  !
  ! All calculations use SI:
  !   distance m, area m**2, intrinsic permeability m**2,
  !   gravity projection m/s**2, pressure absolute Pa,
  !   density kg/m**3 of phase, viscosity Pa s,
  !   Darcy velocity m/s, integrated phase volume rate m**3/s,
  !   phase mass rate kg/s, component rate mol/s.
  ! Do not multiply by secyr or divide by pore volume here. Legacy qx/qy/qz
  ! are in m/yr in velocalc.F90; convert explicitly only in an adapter.
  !
  ! Reuse geometry via half widths dxx/2, dyy/2 or dzz/2, local intrinsic
  ! normal permeability (permx/y/z), and actual face area. Compute the
  ! signed gravity projection in that face's orientation; for legacy
  ! positive coordinate directions it is SignGravity*g*COSD(axis_angle).
  ! Do not apply the legacy sign/gravity factor a second time.
  !
  ! Evaluate once for aqueous and once for gas, using each phase's
  ! pressure, relative permeability, density and viscosity. No phase
  ! saturation factor is applied to Darcy velocity or component advection:
  ! saturation enters the phase mobility through k_r. Component totals
  ! are phase-volume concentrations, not bulk or elemental concentrations.
  !
  ! This first version is the ADVECTIVE kernel. Molecular diffusion,
  ! dispersion, multicomponent gas diffusion, well/source terms and
  ! prescribed-flux BCs require separate conservative kernels/assembly;
  ! do not replace the existing diffusion physics with independent
  ! scalar Fickian component diffusion.
  ! Fixed geometry in the Jacobian; no off-diagonal tensor/nonorthogonal
  ! correction or deforming grid. No global arrays are accessed.

  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseFluxOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseFluxInvalidGeometry = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseFluxInvalidState = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseFluxInvalidSize = 3
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseFluxNumericRange = 4

  INTEGER(I4B), PARAMETER, PUBLIC :: FluxNoUpstream = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: FluxUpstreamLeft = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: FluxUpstreamRight = 2

  ! Broad numerical range limits (not physical bounds on the model).
  ! Allow very small permeabilities without clipping them to zero.
  REAL(DP), PARAMETER :: WideMin = 1.0E-20_DP, WideMax = 1.0E20_DP
  REAL(DP), PARAMETER :: MinPositivePermeability = 1.0E-100_DP

  TYPE, PUBLIC :: DarcyFaceGeometry
    REAL(DP) :: Area = 0.0_DP
    REAL(DP) :: LeftDistance = 0.0_DP     ! Left cell center to face
    REAL(DP) :: RightDistance = 0.0_DP    ! Face to Right cell center
    REAL(DP) :: GravityNormal = 0.0_DP    ! g dot n, n points Left -> Right
  END TYPE DarcyFaceGeometry

  TYPE, PUBLIC :: FaceTransmissibility
    ! Purely geometric/intrinsic permeability part; no phase mobility.
    ! PerArea = 1/(d_L/K_L + d_R/K_R), units m.
    REAL(DP) :: PerArea = 0.0_DP
    REAL(DP) :: dPerArea_dKLeft = 0.0_DP
    REAL(DP) :: dPerArea_dKRight = 0.0_DP
    LOGICAL :: IsOpen = .FALSE.
  END TYPE FaceTransmissibility

  TYPE, PUBLIC :: DarcyPhaseState
    REAL(DP) :: PressureAbsPa = 0.0_DP
    REAL(DP) :: RelativePermeability = 0.0_DP
    TYPE(PhaseFlowProperties) :: Fluid = PhaseFlowProperties()
  END TYPE DarcyPhaseState

  TYPE, PUBLIC :: DarcyPhaseDifferential
    REAL(DP) :: dPressurePa = 0.0_DP
    REAL(DP) :: dRelativePermeability = 0.0_DP
    TYPE(PhaseFlowDifferential) :: Fluid = PhaseFlowDifferential()
  END TYPE DarcyPhaseDifferential

  TYPE, PUBLIC :: PhaseDarcyFlux
    REAL(DP) :: DrivingPressurePa = 0.0_DP
    REAL(DP) :: UpstreamMobility = 0.0_DP  ! k_r/mu, (Pa s)**(-1)
    REAL(DP) :: DarcyVelocity = 0.0_DP    ! signed m/s
    REAL(DP) :: VolumeRate = 0.0_DP       ! signed m**3/s
    REAL(DP) :: MassRate = 0.0_DP         ! signed kg/s (phase mass diagnostic)
    INTEGER(I4B) :: UpstreamSide = FluxNoUpstream
  END TYPE PhaseDarcyFlux

  TYPE, PUBLIC :: PhaseDarcyFluxDifferential
    REAL(DP) :: dDrivingPressurePa = 0.0_DP
    REAL(DP) :: dUpstreamMobility = 0.0_DP
    REAL(DP) :: dDarcyVelocity = 0.0_DP
    REAL(DP) :: dVolumeRate = 0.0_DP
    REAL(DP) :: dMassRate = 0.0_DP
  END TYPE PhaseDarcyFluxDifferential

  PUBLIC :: ComputeFaceTransmissibility
  PUBLIC :: EvaluatePhaseDarcyFlux
  PUBLIC :: EvaluatePhaseDarcyFluxDifferential
  PUBLIC :: EvaluatePhaseComponentAdvection
  PUBLIC :: EvaluatePhaseComponentAdvectionDifferential

CONTAINS

  PURE LOGICAL FUNCTION ValidFaceGeometry(Geometry) RESULT(Valid)

    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    REAL(DP) :: Values(4)

    Valid = .FALSE.
    Values = [Geometry%Area,Geometry%LeftDistance,Geometry%RightDistance,Geometry%GravityNormal]
    IF (.NOT.ALL(IEEE_IS_FINITE(Values))) RETURN
    IF (MAXVAL(ABS(Values)) > WideMax) RETURN
    IF (Geometry%Area < 0.0_DP .OR. Geometry%LeftDistance < 0.0_DP .OR. &
        Geometry%RightDistance < 0.0_DP) RETURN
    IF (Geometry%LeftDistance+Geometry%RightDistance <= 0.0_DP) RETURN
    IF (Geometry%LeftDistance > 0.0_DP .AND. Geometry%LeftDistance < WideMin) RETURN
    IF (Geometry%RightDistance > 0.0_DP .AND. Geometry%RightDistance < WideMin) RETURN
    Valid = .TRUE.

  END FUNCTION ValidFaceGeometry


  PURE LOGICAL FUNCTION ValidDarcyState(State) RESULT(Valid)

    TYPE(DarcyPhaseState), INTENT(IN) :: State
    REAL(DP) :: Values(4)

    Valid = .FALSE.
    Values = [State%PressureAbsPa,State%RelativePermeability, &
              State%Fluid%MassDensity,State%Fluid%DynamicViscosity]
    IF (.NOT.ALL(IEEE_IS_FINITE(Values))) RETURN
    IF (MAXVAL(ABS(Values)) > WideMax) RETURN
    IF (State%PressureAbsPa <= 0.0_DP .OR. State%Fluid%MassDensity < WideMin .OR. &
        State%Fluid%DynamicViscosity < WideMin) RETURN
    IF (State%RelativePermeability < 0.0_DP .OR. State%RelativePermeability > 1.0_DP) RETURN
    Valid = .TRUE.

  END FUNCTION ValidDarcyState


  PURE LOGICAL FUNCTION ValidDarcyDifferential(Differential) RESULT(Valid)

    TYPE(DarcyPhaseDifferential), INTENT(IN) :: Differential
    REAL(DP) :: Values(4)

    Valid = .FALSE.
    Values = [Differential%dPressurePa,Differential%dRelativePermeability, &
              Differential%Fluid%dMassDensity,Differential%Fluid%dDynamicViscosity]
    IF (.NOT.ALL(IEEE_IS_FINITE(Values))) RETURN
    IF (MAXVAL(ABS(Values)) <= WideMax) Valid = .TRUE.

  END FUNCTION ValidDarcyDifferential


  PURE SUBROUTINE ComputeFaceTransmissibility(Geometry,KLeft,KRight,Trans,ierr)

    ! Distance-weighted harmonic permeability:
    !   resistance_j = d_j/K_j
    !   Trans%PerArea = 1/(resistance_L+resistance_R).
    ! The total intrinsic transmissibility is Area*Trans%PerArea.
    !
    ! Interior faces: both distances positive.
    ! Dirichlet face state at the boundary: the exterior distance can
    ! be exactly zero, so its permeability is not used. Its pressure,
    ! phase mobility and composition can still act as an inflow state.
    !
    ! An area of zero, or zero permeability on a nonzero-distance
    ! side, closes the face. The closed topology has zero derivatives;
    ! if a model can open such an impermeable barrier during Newton,
    ! that change of topology needs separate treatment.
    ! All nonzero permeabilities are used directly, without a floor.

    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    REAL(DP), INTENT(IN) :: KLeft,KRight
    TYPE(FaceTransmissibility), INTENT(OUT) :: Trans
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: ResistanceLeft,ResistanceRight,Resistance

    Trans = FaceTransmissibility()
    ierr = MultiphaseFluxInvalidGeometry
    IF (.NOT.ValidFaceGeometry(Geometry)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([KLeft,KRight]))) RETURN
    IF (MIN(KLeft,KRight) < 0.0_DP) RETURN
    ierr = MultiphaseFluxNumericRange
    IF (MAX(KLeft,KRight) > WideMax) RETURN

    ierr = MultiphaseFluxOK
    IF (Geometry%Area == 0.0_DP) RETURN
    IF (Geometry%LeftDistance > 0.0_DP .AND. KLeft == 0.0_DP) RETURN
    IF (Geometry%RightDistance > 0.0_DP .AND. KRight == 0.0_DP) RETURN

    ierr = MultiphaseFluxNumericRange
    ResistanceLeft = 0.0_DP
    ResistanceRight = 0.0_DP
    IF (Geometry%LeftDistance > 0.0_DP) THEN
      IF (KLeft < MinPositivePermeability) RETURN
      ResistanceLeft = Geometry%LeftDistance/KLeft
    END IF
    IF (Geometry%RightDistance > 0.0_DP) THEN
      IF (KRight < MinPositivePermeability) RETURN
      ResistanceRight = Geometry%RightDistance/KRight
    END IF
    Resistance = ResistanceLeft+ResistanceRight
    IF (Resistance <= 0.0_DP) RETURN

    Trans%PerArea = 1.0_DP/Resistance
    ! dH/dK_j = H**2*d_j/K_j**2, evaluated using resistance weights.
    IF (Geometry%LeftDistance > 0.0_DP) THEN
      Trans%dPerArea_dKLeft = Trans%PerArea*(ResistanceLeft/Resistance)/KLeft
    END IF
    IF (Geometry%RightDistance > 0.0_DP) THEN
      Trans%dPerArea_dKRight = Trans%PerArea*(ResistanceRight/Resistance)/KRight
    END IF
    Trans%IsOpen = .TRUE.
    ierr = MultiphaseFluxOK

  END SUBROUTINE ComputeFaceTransmissibility


  PURE SUBROUTINE EvaluatePhaseDarcyFlux(Geometry,Trans,Left,Right,Flux,ierr)

    ! Darcy velocity along Left->Right:
    !   D = p_L - p_R + g_n*(rho_L*d_L + rho_R*d_R)
    !   q = H * lambda_up * D
    !   Q = A*q
    !   mass rate = rho_up*Q.
    !
    ! D is a two-point phase potential difference. The gravity term
    ! approximates the density integral over the two half cells by a
    ! distance-weighted average; it is not an upwind density. This
    ! makes the driving-force sign independent of the selected donor.
    ! The mobility and advected quantities use phase-potential upwind.
    ! At D=0 choose Left deterministically; q=0.
    !
    ! For gas, use p_g=p_w(abs)+p_c in each cell. A gas-free cell has
    ! relative permeability 0 but can have virtual gas thermodynamics.
    ! If it is the donor, no gas is exported. A mobile gas donor can
    ! invade an absent-gas receiver. Do NOT multiply by receiver k_rg.
    !
    ! Geometry and Trans must describe the same face. A closed face
    ! returns zero without requiring initialized fluid properties.
    ! For an open face, supply valid virtual properties even at S_g=0.

    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    TYPE(FaceTransmissibility), INTENT(IN) :: Trans
    TYPE(DarcyPhaseState), INTENT(IN) :: Left,Right
    TYPE(PhaseDarcyFlux), INTENT(OUT) :: Flux
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(DarcyPhaseState) :: Up

    Flux = PhaseDarcyFlux()
    ierr = MultiphaseFluxInvalidGeometry
    IF (.NOT.ValidFaceGeometry(Geometry)) RETURN
    IF (.NOT.Trans%IsOpen) THEN
      ierr = MultiphaseFluxOK
      RETURN
    END IF
    IF (.NOT.IEEE_IS_FINITE(Trans%PerArea)) RETURN
    IF (Trans%PerArea <= 0.0_DP .OR. Geometry%Area <= 0.0_DP) RETURN

    ierr = MultiphaseFluxInvalidState
    IF (.NOT.ValidDarcyState(Left)) RETURN
    IF (.NOT.ValidDarcyState(Right)) RETURN

    Flux%DrivingPressurePa = Left%PressureAbsPa-Right%PressureAbsPa &
        + Geometry%GravityNormal*(Geometry%LeftDistance*Left%Fluid%MassDensity &
                                 + Geometry%RightDistance*Right%Fluid%MassDensity)
    IF (Flux%DrivingPressurePa >= 0.0_DP) THEN
      Flux%UpstreamSide = FluxUpstreamLeft
      Up = Left
    ELSE
      Flux%UpstreamSide = FluxUpstreamRight
      Up = Right
    END IF

    Flux%UpstreamMobility = Up%RelativePermeability/Up%Fluid%DynamicViscosity
    Flux%DarcyVelocity = Trans%PerArea*Flux%UpstreamMobility*Flux%DrivingPressurePa
    Flux%VolumeRate = Geometry%Area*Flux%DarcyVelocity
    Flux%MassRate = Up%Fluid%MassDensity*Flux%VolumeRate
    ierr = MultiphaseFluxOK

  END SUBROUTINE EvaluatePhaseDarcyFlux


  PURE SUBROUTINE EvaluatePhaseDarcyFluxDifferential(Geometry,Trans,Left,Right, &
      dKLeft,dKRight,dLeft,dRight,Flux,Differential,ierr)

    ! Analytic directional derivative using the same base state,
    ! transmissibility and upwind branch as EvaluatePhaseDarcyFlux.
    ! Reevaluate the donor on each new nonlinear trial, but differentiate
    ! WITHIN the selected branch. At D=0 the Left branch is one
    ! generalized derivative of the nonsmooth flux, not necessarily a
    ! unique classical derivative. Use a consistent active-set strategy.
    !
    ! Pressure differentials for the gas include dPc/dSg:
    !   dp_g = dp_w + dPc.
    ! Relative permeability differentials include dkr/dSg.
    ! Density/viscosity differentials come from FluidProperties and
    ! PhaseEquilibrium; include chemistry and thermal chain rules.
    ! The caller supplies permeability derivatives (zero for fixed K).
    ! Geometry, area and gravity are held fixed in this version.

    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    TYPE(FaceTransmissibility), INTENT(IN) :: Trans
    TYPE(DarcyPhaseState), INTENT(IN) :: Left,Right
    REAL(DP), INTENT(IN) :: dKLeft,dKRight
    TYPE(DarcyPhaseDifferential), INTENT(IN) :: dLeft,dRight
    TYPE(PhaseDarcyFlux), INTENT(IN) :: Flux
    TYPE(PhaseDarcyFluxDifferential), INTENT(OUT) :: Differential
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(DarcyPhaseState) :: Up
    TYPE(DarcyPhaseDifferential) :: dUp
    REAL(DP) :: dTransPerArea

    Differential = PhaseDarcyFluxDifferential()
    ierr = MultiphaseFluxInvalidGeometry
    IF (.NOT.ValidFaceGeometry(Geometry)) RETURN
    IF (.NOT.Trans%IsOpen) THEN
      IF (Flux%UpstreamSide /= FluxNoUpstream) RETURN
      ierr = MultiphaseFluxOK
      RETURN
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE([Trans%PerArea,Trans%dPerArea_dKLeft,Trans%dPerArea_dKRight]))) RETURN
    IF (Trans%PerArea <= 0.0_DP .OR. Geometry%Area <= 0.0_DP) RETURN

    ierr = MultiphaseFluxInvalidState
    IF (.NOT.ValidDarcyState(Left)) RETURN
    IF (.NOT.ValidDarcyState(Right)) RETURN
    IF (.NOT.ValidDarcyDifferential(dLeft)) RETURN
    IF (.NOT.ValidDarcyDifferential(dRight)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([dKLeft,dKRight,Flux%DrivingPressurePa, &
        Flux%UpstreamMobility,Flux%VolumeRate]))) RETURN
    IF (MAX(ABS(dKLeft),ABS(dKRight)) > WideMax) RETURN
    SELECT CASE (Flux%UpstreamSide)
    CASE (FluxUpstreamLeft)
      Up = Left
      dUp = dLeft
    CASE (FluxUpstreamRight)
      Up = Right
      dUp = dRight
    CASE DEFAULT
      RETURN
    END SELECT

    dTransPerArea = Trans%dPerArea_dKLeft*dKLeft + Trans%dPerArea_dKRight*dKRight
    Differential%dDrivingPressurePa = dLeft%dPressurePa-dRight%dPressurePa &
        + Geometry%GravityNormal*(Geometry%LeftDistance*dLeft%Fluid%dMassDensity &
                                 + Geometry%RightDistance*dRight%Fluid%dMassDensity)
    Differential%dUpstreamMobility = (dUp%dRelativePermeability &
        - Flux%UpstreamMobility*dUp%Fluid%dDynamicViscosity)/Up%Fluid%DynamicViscosity

    Differential%dDarcyVelocity = dTransPerArea*Flux%UpstreamMobility*Flux%DrivingPressurePa &
        + Trans%PerArea*(Differential%dUpstreamMobility*Flux%DrivingPressurePa &
                        + Flux%UpstreamMobility*Differential%dDrivingPressurePa)
    Differential%dVolumeRate = Geometry%Area*Differential%dDarcyVelocity
    Differential%dMassRate = Up%Fluid%MassDensity*Differential%dVolumeRate &
        + dUp%Fluid%dMassDensity*Flux%VolumeRate
    ierr = MultiphaseFluxOK

  END SUBROUTINE EvaluatePhaseDarcyFluxDifferential


  PURE SUBROUTINE EvaluatePhaseComponentAdvection(Flux,LeftComponentMolM3,RightComponentMolM3, &
      ComponentRate,ierr)

    ! Advective component rate (mol/s) from ONE phase:
    !   F_i^phase = Q_phase*T_i^phase,up.
    ! Select donor by the phase potential, not by the sign of T_i
    ! (chemical component totals can be signed in the chosen basis).
    ! Sum liquid and gas rates for the total advective component rate.
    ! For an internal face use +F for the Left cell's outward balance
    ! and -F for the Right cell. Divide by cell bulk volume only if the
    ! residual is expressed per bulk volume; no area/time factor again.
    ! No porosity or saturation factors here: Q is Darcy volume rate.

    TYPE(PhaseDarcyFlux), INTENT(IN) :: Flux
    REAL(DP), INTENT(IN) :: LeftComponentMolM3(:),RightComponentMolM3(:)
    REAL(DP), INTENT(OUT) :: ComponentRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    ComponentRate = 0.0_DP
    n = SIZE(ComponentRate)
    ierr = MultiphaseFluxInvalidSize
    IF (n < 1 .OR. SIZE(LeftComponentMolM3) /= n .OR. SIZE(RightComponentMolM3) /= n) RETURN
    ierr = MultiphaseFluxInvalidState
    IF (.NOT.IEEE_IS_FINITE(Flux%VolumeRate)) RETURN

    SELECT CASE (Flux%UpstreamSide)
    CASE (FluxNoUpstream)
      IF (Flux%VolumeRate /= 0.0_DP) RETURN
    CASE (FluxUpstreamLeft)
      IF (.NOT.ALL(IEEE_IS_FINITE(LeftComponentMolM3))) RETURN
      ComponentRate = Flux%VolumeRate*LeftComponentMolM3
    CASE (FluxUpstreamRight)
      IF (.NOT.ALL(IEEE_IS_FINITE(RightComponentMolM3))) RETURN
      ComponentRate = Flux%VolumeRate*RightComponentMolM3
    CASE DEFAULT
      RETURN
    END SELECT
    ierr = MultiphaseFluxOK

  END SUBROUTINE EvaluatePhaseComponentAdvection


  PURE SUBROUTINE EvaluatePhaseComponentAdvectionDifferential(Flux,Differential, &
      LeftComponentMolM3,RightComponentMolM3,dLeftComponentMolM3,dRightComponentMolM3, &
      dComponentRate,ierr)

    ! Analytic derivative of F_i^phase on the selected phase upwind
    ! branch: dF_i = dQ*T_i,up + Q*dT_i,up.
    ! This is NOT the entire transport Jacobian: accumulation,
    ! diffusion/dispersion and reaction terms are separate.
    ! At Q=0 for an OPEN face, retain the dQ term. Discarding it would
    ! give an incorrect Jacobian at the hydrostatic or phase endpoint.

    TYPE(PhaseDarcyFlux), INTENT(IN) :: Flux
    TYPE(PhaseDarcyFluxDifferential), INTENT(IN) :: Differential
    REAL(DP), INTENT(IN) :: LeftComponentMolM3(:),RightComponentMolM3(:)
    REAL(DP), INTENT(IN) :: dLeftComponentMolM3(:),dRightComponentMolM3(:)
    REAL(DP), INTENT(OUT) :: dComponentRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n

    dComponentRate = 0.0_DP
    n = SIZE(dComponentRate)
    ierr = MultiphaseFluxInvalidSize
    IF (n < 1 .OR. SIZE(LeftComponentMolM3) /= n .OR. SIZE(RightComponentMolM3) /= n .OR. &
        SIZE(dLeftComponentMolM3) /= n .OR. SIZE(dRightComponentMolM3) /= n) RETURN
    ierr = MultiphaseFluxInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([Flux%VolumeRate,Differential%dVolumeRate]))) RETURN

    SELECT CASE (Flux%UpstreamSide)
    CASE (FluxNoUpstream)
      IF (Flux%VolumeRate /= 0.0_DP .OR. Differential%dVolumeRate /= 0.0_DP) RETURN
    CASE (FluxUpstreamLeft)
      IF (.NOT.ALL(IEEE_IS_FINITE(LeftComponentMolM3))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(dLeftComponentMolM3))) RETURN
      dComponentRate = Differential%dVolumeRate*LeftComponentMolM3 &
                     + Flux%VolumeRate*dLeftComponentMolM3
    CASE (FluxUpstreamRight)
      IF (.NOT.ALL(IEEE_IS_FINITE(RightComponentMolM3))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(dRightComponentMolM3))) RETURN
      dComponentRate = Differential%dVolumeRate*RightComponentMolM3 &
                     + Flux%VolumeRate*dRightComponentMolM3
    CASE DEFAULT
      RETURN
    END SELECT
    ierr = MultiphaseFluxOK

  END SUBROUTINE EvaluatePhaseComponentAdvectionDifferential

END MODULE MultiphaseFlux
