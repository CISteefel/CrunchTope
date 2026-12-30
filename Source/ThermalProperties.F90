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

MODULE ThermalProperties
  USE crunchtype, ONLY: DP,I4B
  USE FluidProperties, ONLY: LiquidReferenceState,PhaseFlowProperties,LiquidPropertyPartials, &
       EvaluateLiquidProperties,FluidPropertiesOK
  USE GasMixtureEOS, ONLY: GasEOSIdeal,GasEOSPengRobinson,GasMixtureProperties,GasMixtureDifferential,GasConstantSI
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Local thermal equilibrium: one T [K] for both fluids and the solid.
  ! These are constitutive properties, NOT bulk-volume accumulation.
  !
  ! Fluid h: J/kg phase; u = h - p/rho, absolute phase pressure [Pa].
  ! H = rho*h and U = rho*u = H-p, both J/m**3 of the respective phase.
  ! Advective flux uses H, accumulation uses U. Never use h in both.
  ! Rock energy is by SOLID volume; EnergyBalance will multiply by 1-phi.
  ! Fluid storage will be weighted by phi*S_phase exactly once.
  !
  ! First models: reference liquid density from FluidProperties with a
  ! pressure-consistent enthalpy at fixed composition; ideal gas species
  ! with constant molar cp; effective rock properties supplied by caller.
  ! All energy offsets must be on a consistent chemical reference basis.
  ! Positive gas water-vapor reference enthalpy relative to liquid water
  ! can represent latent heat. Do NOT also add that latent heat as a source.
  ! For other gas/aqueous dissolution, reactions and mineral changes the
  ! species/mineral reference enthalpies and any explicit reaction heats
  ! must be reconciled before using the model for reactive predictions.
  !
  ! Constant cp references, a scalar salt coordinate, and conductivity
  ! mixture laws are numerical development approximations. They are NOT
  ! calibrated geothermal water/brine thermodynamics. PR gas uses residual molar enthalpy and Cp
  ! Gas enthalpy reference and Cp inputs remain ideal-gas reference properties.

  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalPropertiesOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalPropertiesInvalidSize=1
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalPropertiesInvalidState=2
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalPropertiesUnsupported=3
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalPropertiesNumericRange=4
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalMixGeometric=1
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalMixArithmetic=2
  REAL(DP), PARAMETER :: WideMin=1.0E-20_DP,WideMax=1.0E20_DP
  REAL(DP), PARAMETER :: CompositionTolerance=1.0E-10_DP

  TYPE, PUBLIC :: LiquidThermalReference
    ! Reference pressure, temperature and salt molality are from the
    ! corresponding LiquidReferenceState, not separate independent values.
    REAL(DP) :: EnthalpyJkg=0.0_DP
    REAL(DP) :: HeatCapacityJkgK=0.0_DP       ! cp at reference pressure
    REAL(DP) :: EnthalpyMolalitySlope=0.0_DP  ! (J/kg phase)/(mol/kg water)
    REAL(DP) :: ConductivityWmK=0.0_DP
  END TYPE

  TYPE, PUBLIC :: PhaseThermalProperties
    REAL(DP) :: SpecificEnthalpy=0.0_DP       ! J/kg phase
    REAL(DP) :: SpecificInternalEnergy=0.0_DP ! J/kg phase
    REAL(DP) :: SpecificHeatCapacityCp=0.0_DP ! J/(kg phase K), at fixed p, composition
    REAL(DP) :: EnthalpyDensity=0.0_DP        ! J/m**3 phase
    REAL(DP) :: InternalEnergyDensity=0.0_DP  ! J/m**3 phase
    REAL(DP) :: Conductivity=0.0_DP           ! W/(m K)
  END TYPE

  TYPE, PUBLIC :: PhaseThermalDifferential
    REAL(DP) :: dSpecificEnthalpy=0.0_DP
    REAL(DP) :: dSpecificInternalEnergy=0.0_DP
    REAL(DP) :: dSpecificHeatCapacityCp=0.0_DP
    REAL(DP) :: dEnthalpyDensity=0.0_DP
    REAL(DP) :: dInternalEnergyDensity=0.0_DP
    REAL(DP) :: dConductivity=0.0_DP
  END TYPE

  TYPE, PUBLIC :: LiquidThermalPartials
    TYPE(PhaseThermalDifferential) :: Pressure,Temperature,Molality
  END TYPE

  TYPE, PUBLIC :: RockThermalReference
    REAL(DP) :: TemperatureK=298.15_DP
    REAL(DP) :: DensityKgM3=0.0_DP          ! kg/m**3 solid, NOT bulk
    REAL(DP) :: InternalEnergyJkg=0.0_DP    ! arbitrary consistent datum
    REAL(DP) :: HeatCapacityJkgK=0.0_DP     ! constant at fixed solid composition
    REAL(DP) :: ConductivityWmK=0.0_DP
  END TYPE

  TYPE, PUBLIC :: RockThermalProperties
    REAL(DP) :: SpecificInternalEnergy=0.0_DP
    REAL(DP) :: InternalEnergyDensity=0.0_DP
    REAL(DP) :: HeatCapacityDensity=0.0_DP  ! J/(m**3 solid K)
    REAL(DP) :: Conductivity=0.0_DP
  END TYPE

  TYPE, PUBLIC :: RockThermalDifferential
    REAL(DP) :: dSpecificInternalEnergy=0.0_DP
    REAL(DP) :: dInternalEnergyDensity=0.0_DP
    REAL(DP) :: dHeatCapacityDensity=0.0_DP
    REAL(DP) :: dConductivity=0.0_DP
  END TYPE

  TYPE, PUBLIC :: EffectiveThermalConductivity
    REAL(DP) :: Conductivity=0.0_DP
    REAL(DP) :: dConductivity_dPorosity=0.0_DP
    REAL(DP) :: dConductivity_dSaturation=0.0_DP ! S_g, with S_w=1-S_g
    REAL(DP) :: dConductivity_dSolid=0.0_DP
    REAL(DP) :: dConductivity_dLiquid=0.0_DP
    REAL(DP) :: dConductivity_dGas=0.0_DP
  END TYPE

  PUBLIC :: EvaluateLiquidThermalProperties,EvaluateLiquidThermalDifferential
  PUBLIC :: EvaluateGasThermalProperties,EvaluateGasThermalDifferential
  PUBLIC :: EvaluateRockThermalProperties,EvaluateRockThermalDifferential
  PUBLIC :: EvaluateEffectiveThermalConductivity,EvaluateConductivityDifferential

CONTAINS

  PURE LOGICAL FUNCTION ValidRange(a) RESULT(ok)
    REAL(DP), INTENT(IN) :: a(:)
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE(a))) RETURN
    IF (ANY(ABS(a)>WideMax)) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE FUNCTION PhaseDifferential(p,rho,Properties,dPress,dRho,dH,dCp,dK) RESULT(D)
    REAL(DP), INTENT(IN) :: p,rho,dPress,dRho,dH,dCp,dK
    TYPE(PhaseThermalProperties), INTENT(IN) :: Properties
    TYPE(PhaseThermalDifferential) :: D
    D%dSpecificEnthalpy=dH
    D%dSpecificInternalEnergy=dH-dPress/rho+(p/rho)*(dRho/rho)
    D%dSpecificHeatCapacityCp=dCp
    D%dEnthalpyDensity=rho*dH+Properties%SpecificEnthalpy*dRho
    D%dInternalEnergyDensity=D%dEnthalpyDensity-dPress
    D%dConductivity=dK
  END FUNCTION

  PURE SUBROUTINE EvaluateLiquidThermalProperties(FlowReference,ThermalReference, &
       PressureAbsPa,TemperatureK,SaltMolality,Flow,FlowPartials,Properties,Partials,ierr)

    ! Match the exponential density relation in FluidProperties:
    ! v=1/rho, alpha=(1/v)*dv/dT, kappa=-(1/v)*dv/dp at fixed composition.
    ! At fixed composition thermodynamics requires
    !       (dh/dp)_T = v-T*(dv/dT)_p = (1-alpha*T)*v.
    ! Integrate from p_ref to p, using constant alpha and kappa:
    !   I_p = integral_{p_ref}^{p} v(p',T,m) dp'
    !       = (p-p_ref)*v(p,T,m)*exprel(kappa*(p-p_ref)).
    !   h = h_ref + cp_ref*(T-T_ref) + b_h*(m-m_ref)
    !       + (1-alpha*T)*I_p
    !   cp(p,T,m) = (dh/dT)_p = cp_ref-T*alpha**2*I_p.
    ! This treatment is consistent with that h derivative at fixed m
    ! and avoids a separate density correlation. It is not a complete
    ! caloric EOS or a speciation/heat-of-mixing model for real brine.
    ! Flow and its partials are returned too to avoid duplicate calls.

    TYPE(LiquidReferenceState), INTENT(IN) :: FlowReference
    TYPE(LiquidThermalReference), INTENT(IN) :: ThermalReference
    REAL(DP), INTENT(IN) :: PressureAbsPa,TemperatureK,SaltMolality
    TYPE(PhaseFlowProperties), INTENT(OUT) :: Flow
    TYPE(LiquidPropertyPartials), INTENT(OUT) :: FlowPartials
    TYPE(PhaseThermalProperties), INTENT(OUT) :: Properties
    TYPE(LiquidThermalPartials), INTENT(OUT) :: Partials
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B) :: code
    REAL(DP) :: rho,pDelta,z,exprel,volIntegral,alpha,b,coef,cp,h,dhP,dhT,dhM,dcpP,dcpT,dcpM

    Flow=PhaseFlowProperties()
    FlowPartials=LiquidPropertyPartials()
    Properties=PhaseThermalProperties()
    Partials=LiquidThermalPartials()
    ierr=ThermalPropertiesInvalidState
    IF (.NOT.ValidRange([ThermalReference%EnthalpyJkg,ThermalReference%HeatCapacityJkgK, &
        ThermalReference%EnthalpyMolalitySlope,ThermalReference%ConductivityWmK])) RETURN
    IF (MIN(ThermalReference%HeatCapacityJkgK,ThermalReference%ConductivityWmK)<WideMin) RETURN

    CALL EvaluateLiquidProperties(FlowReference,PressureAbsPa,TemperatureK,SaltMolality,Flow,FlowPartials,code)
    IF (code/=FluidPropertiesOK) RETURN
    rho=Flow%MassDensity
    alpha=FlowReference%ThermalExpansion
    b=FlowReference%DensityLogMolalitySlope
    pDelta=PressureAbsPa-FlowReference%PressurePa
    z=FlowReference%IsothermalCompressibility*pDelta
    ierr=ThermalPropertiesNumericRange
    ! Broad numerical guard for pressure integral, not a validity range.
    IF (ABS(z)>100.0_DP) RETURN
    ! Stable exprel series includes exactly zero compressibility or dp.
    IF (ABS(z)<1.0E-4_DP) THEN
      exprel=1.0_DP+z*(0.5_DP+z*(1.0_DP/6.0_DP+z*(1.0_DP/24.0_DP+z/120.0_DP)))
    ELSE
      exprel=(EXP(z)-1.0_DP)/z
    END IF
    volIntegral=(pDelta/rho)*exprel
    coef=1.0_DP-alpha*TemperatureK
    h=ThermalReference%EnthalpyJkg+ThermalReference%HeatCapacityJkgK* &
         (TemperatureK-FlowReference%TemperatureK)+ThermalReference%EnthalpyMolalitySlope* &
         (SaltMolality-FlowReference%SaltMolality)+coef*volIntegral
    cp=ThermalReference%HeatCapacityJkgK-TemperatureK*alpha**2*volIntegral
    IF (.NOT.ValidRange([volIntegral,h,cp])) RETURN
    IF (cp<=0.0_DP) THEN
      ierr=ThermalPropertiesInvalidState
      RETURN
    END IF

    Properties%SpecificEnthalpy=h
    Properties%SpecificInternalEnergy=h-PressureAbsPa/rho
    Properties%SpecificHeatCapacityCp=cp
    Properties%EnthalpyDensity=rho*h
    Properties%InternalEnergyDensity=Properties%EnthalpyDensity-PressureAbsPa
    Properties%Conductivity=ThermalReference%ConductivityWmK

    dhP=coef/rho
    dhT=cp
    dhM=ThermalReference%EnthalpyMolalitySlope-b*coef*volIntegral
    dcpP=-TemperatureK*alpha**2/rho
    dcpT=-alpha**2*volIntegral*(1.0_DP+alpha*TemperatureK)
    dcpM=TemperatureK*alpha**2*b*volIntegral
    Partials%Pressure=PhaseDifferential(PressureAbsPa,rho,Properties,1.0_DP, &
         FlowPartials%dDensity_dPressure,dhP,dcpP,0.0_DP)
    Partials%Temperature=PhaseDifferential(PressureAbsPa,rho,Properties,0.0_DP, &
         FlowPartials%dDensity_dTemperature,dhT,dcpT,0.0_DP)
    Partials%Molality=PhaseDifferential(PressureAbsPa,rho,Properties,0.0_DP, &
         FlowPartials%dDensity_dMolality,dhM,dcpM,0.0_DP)
    ierr=ThermalPropertiesOK
  END SUBROUTINE

  PURE FUNCTION EvaluateLiquidThermalDifferential(Partials,dPress,dTemp,dMolality) RESULT(D)
    ! Chain rule for any one Newton variable. Use partials at current state.
    TYPE(LiquidThermalPartials), INTENT(IN) :: Partials
    REAL(DP), INTENT(IN) :: dPress,dTemp,dMolality
    TYPE(PhaseThermalDifferential) :: D
    D%dSpecificEnthalpy=Partials%Pressure%dSpecificEnthalpy*dPress+ &
          Partials%Temperature%dSpecificEnthalpy*dTemp+Partials%Molality%dSpecificEnthalpy*dMolality
    D%dSpecificInternalEnergy=Partials%Pressure%dSpecificInternalEnergy*dPress+ &
          Partials%Temperature%dSpecificInternalEnergy*dTemp+Partials%Molality%dSpecificInternalEnergy*dMolality
    D%dSpecificHeatCapacityCp=Partials%Pressure%dSpecificHeatCapacityCp*dPress+ &
          Partials%Temperature%dSpecificHeatCapacityCp*dTemp+Partials%Molality%dSpecificHeatCapacityCp*dMolality
    D%dEnthalpyDensity=Partials%Pressure%dEnthalpyDensity*dPress+ &
          Partials%Temperature%dEnthalpyDensity*dTemp+Partials%Molality%dEnthalpyDensity*dMolality
    D%dInternalEnergyDensity=Partials%Pressure%dInternalEnergyDensity*dPress+ &
          Partials%Temperature%dInternalEnergyDensity*dTemp+Partials%Molality%dInternalEnergyDensity*dMolality
    D%dConductivity=Partials%Pressure%dConductivity*dPress+ &
          Partials%Temperature%dConductivity*dTemp+Partials%Molality%dConductivity*dMolality
  END FUNCTION

  PURE SUBROUTINE EvaluateGasThermalProperties(Model,PressureAbsPa,TemperatureK,ReferenceTemperatureK, &
       MoleFraction,MolarMassKgMol,EnthalpyRefJmol,CpJmolK,ConductivityWmK,EOS,Properties,ierr)

    ! SPECIES (molecular, NOT the chemical component basis) properties:
    ! h_j(T) = h_j(Tref) + cp_j*(T-Tref), J/mol of species j.
    ! h_mix = SUM(y_j*h_j)/SUM(y_j*M_j), J/kg of gas phase.
    ! u_mix=h_mix-p/rho, using the SAME EOS rho as gas flow.
    ! For an ideal gas cp_molar-cv_molar=R.
    ! Gas conductivity uses a simple mole-fraction-weighted arithmetic
    ! mixture for now; replace with validated mixture transport properties.
    ! Enthalpy offsets must be provided explicitly, especially water vapor.

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: PressureAbsPa,TemperatureK,ReferenceTemperatureK
    REAL(DP), INTENT(IN) :: MoleFraction(:),MolarMassKgMol(:),EnthalpyRefJmol(:),CpJmolK(:),ConductivityWmK(:)
    TYPE(GasMixtureProperties), INTENT(IN) :: EOS
    TYPE(PhaseThermalProperties), INTENT(OUT) :: Properties
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n
    REAL(DP) :: hMolar(SIZE(MoleFraction)),mw,rho

    Properties=PhaseThermalProperties()
    ierr=ThermalPropertiesUnsupported
    IF (Model/=GasEOSIdeal .AND. Model/=GasEOSPengRobinson) RETURN
    IF (Model/=EOS%EOSModel) RETURN
    n=SIZE(MoleFraction)
    ierr=ThermalPropertiesInvalidSize
    IF (n<1 .OR. SIZE(MolarMassKgMol)/=n .OR. SIZE(EnthalpyRefJmol)/=n .OR. &
        SIZE(CpJmolK)/=n .OR. SIZE(ConductivityWmK)/=n) RETURN
    ierr=ThermalPropertiesInvalidState
    IF (.NOT.ValidRange([PressureAbsPa,TemperatureK,ReferenceTemperatureK,EOS%CompressibilityFactor, &
         EOS%MolarDensity,EOS%MassDensity,EOS%MixtureMolarMass])) RETURN
    IF (.NOT.ValidRange(MoleFraction) .OR. .NOT.ValidRange(MolarMassKgMol) .OR. &
        .NOT.ValidRange(EnthalpyRefJmol) .OR. .NOT.ValidRange(CpJmolK) .OR. .NOT.ValidRange(ConductivityWmK)) RETURN
    IF (MIN(PressureAbsPa,TemperatureK,ReferenceTemperatureK,EOS%MolarDensity, &
        EOS%MassDensity,EOS%MixtureMolarMass)<WideMin) RETURN
    IF (ANY(MoleFraction<0.0_DP) .OR. ANY(MoleFraction>1.0_DP)) RETURN
    IF (ABS(SUM(MoleFraction)-1.0_DP)>CompositionTolerance) RETURN
    IF (ANY(MolarMassKgMol<WideMin) .OR. ANY(CpJmolK<=GasConstantSI) .OR. ANY(ConductivityWmK<WideMin)) RETURN

    ! Verify that caller supplied the same EOS state.
    mw=DOT_PRODUCT(MoleFraction,MolarMassKgMol)
    rho=EOS%MassDensity
    IF (ABS(mw-EOS%MixtureMolarMass)>CompositionTolerance*mw) RETURN
    IF (Model==GasEOSIdeal) THEN
      IF (ABS(EOS%CompressibilityFactor-1.0_DP)>CompositionTolerance) RETURN
    ELSE
      IF (EOS%CompressibilityFactor<=0.0_DP) RETURN
      IF (.NOT.ValidRange([EOS%ResidualMolarEnthalpyJMol,EOS%PRResidualMolarCpJMolK])) RETURN
    END IF
    IF (ABS(rho-EOS%MolarDensity*mw)>CompositionTolerance*rho) RETURN
    IF (Model==GasEOSIdeal) THEN
      IF (ABS(PressureAbsPa-EOS%MolarDensity*GasConstantSI*TemperatureK)> &
          CompositionTolerance*PressureAbsPa) RETURN
    ELSE
      IF (ABS(PressureAbsPa-EOS%MolarDensity*GasConstantSI*TemperatureK*EOS%CompressibilityFactor)> &
          CompositionTolerance*PressureAbsPa) RETURN
    END IF

    hMolar=EnthalpyRefJmol+CpJmolK*(TemperatureK-ReferenceTemperatureK)
    Properties%SpecificEnthalpy=DOT_PRODUCT(MoleFraction,hMolar)/mw
    Properties%SpecificHeatCapacityCp=DOT_PRODUCT(MoleFraction,CpJmolK)/mw
    IF (Model==GasEOSPengRobinson) THEN
      ! Reference enthalpies and Cp are IDEAL-GAS standard-state quantities.
      ! Departure terms are mixture molar values, not chemical component totals.
      Properties%SpecificEnthalpy=Properties%SpecificEnthalpy+EOS%ResidualMolarEnthalpyJMol/mw
      Properties%SpecificHeatCapacityCp=Properties%SpecificHeatCapacityCp+EOS%PRResidualMolarCpJMolK/mw
      IF (Properties%SpecificHeatCapacityCp<=0.0_DP) RETURN
    END IF
    Properties%SpecificInternalEnergy=Properties%SpecificEnthalpy-PressureAbsPa/rho
    Properties%EnthalpyDensity=rho*Properties%SpecificEnthalpy
    Properties%InternalEnergyDensity=Properties%EnthalpyDensity-PressureAbsPa
    Properties%Conductivity=DOT_PRODUCT(MoleFraction,ConductivityWmK)
    ierr=ThermalPropertiesOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateGasThermalDifferential(Model,PressureAbsPa,TemperatureK,ReferenceTemperatureK, &
       MoleFraction,MolarMassKgMol,EnthalpyRefJmol,CpJmolK,ConductivityWmK,EOS,dEOS, &
       dPress,dTemp,dMoleFraction,Properties,Differential,ierr)

    ! EOS differential must match exactly the same Newton direction
    ! (including capillary contribution to gas pressure). Reference
    ! constants, molecular masses, cp_j and conductivities held fixed.
    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: PressureAbsPa,TemperatureK,ReferenceTemperatureK,dPress,dTemp
    REAL(DP), INTENT(IN) :: MoleFraction(:),MolarMassKgMol(:),EnthalpyRefJmol(:),CpJmolK(:),ConductivityWmK(:)
    REAL(DP), INTENT(IN) :: dMoleFraction(:)
    TYPE(GasMixtureProperties), INTENT(IN) :: EOS
    TYPE(GasMixtureDifferential), INTENT(IN) :: dEOS
    TYPE(PhaseThermalProperties), INTENT(OUT) :: Properties
    TYPE(PhaseThermalDifferential), INTENT(OUT) :: Differential
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: hMolar(SIZE(MoleFraction)),dMass,dHm,dCp,dH,dK,mw

    Differential=PhaseThermalDifferential()
    CALL EvaluateGasThermalProperties(Model,PressureAbsPa,TemperatureK,ReferenceTemperatureK, &
        MoleFraction,MolarMassKgMol,EnthalpyRefJmol,CpJmolK,ConductivityWmK,EOS,Properties,ierr)
    IF (ierr/=ThermalPropertiesOK) RETURN
    ierr=ThermalPropertiesInvalidSize
    IF (SIZE(dMoleFraction)/=SIZE(MoleFraction)) RETURN
    ierr=ThermalPropertiesInvalidState
    IF (.NOT.ValidRange([dPress,dTemp,dEOS%dMassDensity,dEOS%dMolarDensity,dEOS%dMixtureMolarMass])) RETURN
    IF (Model/=dEOS%EOSModel) RETURN
    IF (.NOT.ValidRange(dMoleFraction)) RETURN
    IF (ABS(SUM(dMoleFraction))>CompositionTolerance*MAX(1.0_DP,SUM(ABS(dMoleFraction)))) RETURN
    mw=EOS%MixtureMolarMass
    dMass=DOT_PRODUCT(dMoleFraction,MolarMassKgMol)
    ! Accept the EOS derivatives supplied by the caller; verify the
    ! mixture molecular mass and density chain rule (within roundoff).
    IF (ABS(dMass-dEOS%dMixtureMolarMass)>CompositionTolerance* &
         MAX(1.0_DP,ABS(dMass),ABS(dEOS%dMixtureMolarMass))) RETURN
    IF (ABS(dEOS%dMassDensity-(dEOS%dMolarDensity*mw+EOS%MolarDensity*dMass))> &
         CompositionTolerance*MAX(1.0_DP,ABS(dEOS%dMassDensity), &
         ABS(dEOS%dMolarDensity*mw),ABS(EOS%MolarDensity*dMass))) RETURN
    hMolar=EnthalpyRefJmol+CpJmolK*(TemperatureK-ReferenceTemperatureK)
    dHm=DOT_PRODUCT(dMoleFraction,hMolar)+DOT_PRODUCT(MoleFraction,CpJmolK)*dTemp
    IF (Model==GasEOSPengRobinson) THEN
      IF (.NOT.ValidRange([dEOS%dResidualMolarEnthalpyJMol,dEOS%dPRResidualMolarCpJMolK])) RETURN
      dHm=dHm+dEOS%dResidualMolarEnthalpyJMol
    END IF
    dH=(dHm-Properties%SpecificEnthalpy*dMass)/mw
    dCp=(DOT_PRODUCT(dMoleFraction,CpJmolK)-Properties%SpecificHeatCapacityCp*dMass)/mw
    IF (Model==GasEOSPengRobinson) dCp=dCp+dEOS%dPRResidualMolarCpJMolK/mw
    dK=DOT_PRODUCT(dMoleFraction,ConductivityWmK)
    Differential=PhaseDifferential(PressureAbsPa,EOS%MassDensity,Properties,dPress,dEOS%dMassDensity,dH,dCp,dK)
    ierr=ThermalPropertiesOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateRockThermalProperties(Reference,TemperatureK,Properties,ierr)
    TYPE(RockThermalReference), INTENT(IN) :: Reference
    REAL(DP), INTENT(IN) :: TemperatureK
    TYPE(RockThermalProperties), INTENT(OUT) :: Properties
    INTEGER(I4B), INTENT(OUT) :: ierr
    Properties=RockThermalProperties()
    ierr=ThermalPropertiesInvalidState
    IF (.NOT.ValidRange([Reference%TemperatureK,Reference%DensityKgM3,Reference%InternalEnergyJkg, &
         Reference%HeatCapacityJkgK,Reference%ConductivityWmK,TemperatureK])) RETURN
    IF (MIN(Reference%TemperatureK,Reference%DensityKgM3,Reference%HeatCapacityJkgK, &
         Reference%ConductivityWmK,TemperatureK)<WideMin) RETURN
    Properties%SpecificInternalEnergy=Reference%InternalEnergyJkg+ &
         Reference%HeatCapacityJkgK*(TemperatureK-Reference%TemperatureK)
    Properties%InternalEnergyDensity=Reference%DensityKgM3*Properties%SpecificInternalEnergy
    Properties%HeatCapacityDensity=Reference%DensityKgM3*Reference%HeatCapacityJkgK
    Properties%Conductivity=Reference%ConductivityWmK
    ierr=ThermalPropertiesOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateRockThermalDifferential(Reference,TemperatureK, &
       dTemp,dRho,dReferenceU,dCp,dK,Properties,Differential,ierr)
    ! Optional evolution of effective solid reference properties is
    ! represented by caller-supplied derivatives. Set them to zero for
    ! constant mineral assemblage. Reference temperature held fixed.
    TYPE(RockThermalReference), INTENT(IN) :: Reference
    REAL(DP), INTENT(IN) :: TemperatureK,dTemp,dRho,dReferenceU,dCp,dK
    TYPE(RockThermalProperties), INTENT(OUT) :: Properties
    TYPE(RockThermalDifferential), INTENT(OUT) :: Differential
    INTEGER(I4B), INTENT(OUT) :: ierr
    Differential=RockThermalDifferential()
    CALL EvaluateRockThermalProperties(Reference,TemperatureK,Properties,ierr)
    IF (ierr/=ThermalPropertiesOK) RETURN
    ierr=ThermalPropertiesInvalidState
    IF (.NOT.ValidRange([dTemp,dRho,dReferenceU,dCp,dK])) RETURN
    Differential%dSpecificInternalEnergy=dReferenceU+Reference%HeatCapacityJkgK*dTemp+ &
         dCp*(TemperatureK-Reference%TemperatureK)
    Differential%dInternalEnergyDensity=Reference%DensityKgM3*Differential%dSpecificInternalEnergy+ &
         dRho*Properties%SpecificInternalEnergy
    Differential%dHeatCapacityDensity=Reference%DensityKgM3*dCp+dRho*Reference%HeatCapacityJkgK
    Differential%dConductivity=dK
    ierr=ThermalPropertiesOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateEffectiveThermalConductivity(Model,Phi,Sg,Solid,Liquid,Gas,Properties,ierr)
    ! Constituent conductivities W/(m K), volume fractions:
    !      theta_s = 1-phi, theta_w = phi*(1-Sg), theta_g = phi*Sg.
    ! Geometric mean: log(lambda_eff) = SUM(theta_i * log(lambda_i)).
    ! Arithmetic mean: lambda_eff = SUM(theta_i * lambda_i).
    ! Both are simple closures; neither captures pore topology, contact
    ! resistance or a changing wetting structure without calibration.
    ! Virtual gas conductivity is finite even when gas volume is zero.
    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: Phi,Sg,Solid,Liquid,Gas
    TYPE(EffectiveThermalConductivity), INTENT(OUT) :: Properties
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: tS,tW,tG,lkS,lkW,lkG,k
    Properties=EffectiveThermalConductivity()
    ierr=ThermalPropertiesInvalidState
    IF (.NOT.ValidRange([Phi,Sg,Solid,Liquid,Gas])) RETURN
    IF (Phi<0.0_DP .OR. Phi>1.0_DP .OR. Sg<0.0_DP .OR. Sg>1.0_DP) RETURN
    IF (MIN(Solid,Liquid,Gas)<WideMin) RETURN
    tS=1.0_DP-Phi
    tW=Phi*(1.0_DP-Sg)
    tG=Phi*Sg
    SELECT CASE(Model)
    CASE(ThermalMixGeometric)
      lkS=LOG(Solid)
      lkW=LOG(Liquid)
      lkG=LOG(Gas)
      k=EXP(tS*lkS+tW*lkW+tG*lkG)
      Properties%Conductivity=k
      Properties%dConductivity_dPorosity=k*((1.0_DP-Sg)*lkW+Sg*lkG-lkS)
      Properties%dConductivity_dSaturation=k*Phi*(lkG-lkW)
      Properties%dConductivity_dSolid=k*tS/Solid
      Properties%dConductivity_dLiquid=k*tW/Liquid
      Properties%dConductivity_dGas=k*tG/Gas
    CASE(ThermalMixArithmetic)
      Properties%Conductivity=tS*Solid+tW*Liquid+tG*Gas
      Properties%dConductivity_dPorosity=(1.0_DP-Sg)*Liquid+Sg*Gas-Solid
      Properties%dConductivity_dSaturation=Phi*(Gas-Liquid)
      Properties%dConductivity_dSolid=tS
      Properties%dConductivity_dLiquid=tW
      Properties%dConductivity_dGas=tG
    CASE DEFAULT
      ierr=ThermalPropertiesUnsupported
      RETURN
    END SELECT
    ierr=ThermalPropertiesOK
  END SUBROUTINE

  PURE REAL(DP) FUNCTION EvaluateConductivityDifferential(Properties,dPhi,dSg,dSolid,dLiquid,dGas) RESULT(dK)
    TYPE(EffectiveThermalConductivity), INTENT(IN) :: Properties
    REAL(DP), INTENT(IN) :: dPhi,dSg,dSolid,dLiquid,dGas
    dK=Properties%dConductivity_dPorosity*dPhi+Properties%dConductivity_dSaturation*dSg+ &
         Properties%dConductivity_dSolid*dSolid+Properties%dConductivity_dLiquid*dLiquid+ &
         Properties%dConductivity_dGas*dGas
  END FUNCTION
END MODULE ThermalProperties
