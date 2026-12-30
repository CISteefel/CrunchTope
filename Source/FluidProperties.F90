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

MODULE FluidProperties

  USE crunchtype, ONLY: DP, I4B
  USE GasMixtureEOS, ONLY: GasEOSIdeal, GasEOSPengRobinson, GasMixtureProperties, GasMixtureDifferential
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Initial fluid properties for the multiphase-thermal development branch.
  ! No state arrays are modified and no legacy flow/chemistry is called.
  !
  ! Mass density: kg of phase / m**3 of that phase.
  ! Dynamic viscosity: Pa s (never Pa multiplied by years).
  ! Compressibility: 1/Pa, at fixed temperature and composition.
  ! Pressure: absolute Pa; temperature: K; salt coordinate: mol/kg water.
  !
  ! Liquid: a configurable LOCAL reference-state approximation, not a
  ! water/brine EOS. Zero coefficients preserve the legacy constant
  ! density and viscosity used by Pressure.F90/velocalc.F90. Do NOT reuse
  ! the legacy total storage coefficient ct as liquid compressibility.
  !
  ! Gas: use the mass density supplied by GasMixtureEOS/PhaseEquilibrium.
  ! Evaluate dilute-gas viscosity by Wilke's mixture rule, using supplied
  ! pure molecular-species viscosities (not chemical component weights).
  ! Gas thermodynamics is NOT duplicated in this module.
  !
  ! Neither the reference liquid law nor dilute-gas viscosity is a
  ! validated geothermal / high-pressure property package. Add reviewed
  ! water/brine correlations, dense-fluid viscosity and thermal energy
  ! properties later. Peng-Robinson alone is not a viscosity model.

  INTEGER(I4B), PARAMETER, PUBLIC :: FluidPropertiesOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: FluidPropertiesInvalidSize = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: FluidPropertiesInvalidState = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: FluidPropertiesUnsupported = 3
  INTEGER(I4B), PARAMETER, PUBLIC :: FluidPropertiesNumericRange = 4

  REAL(DP), PARAMETER :: CompositionTolerance = 1.0E-10_DP
  ! Extremely broad numerical bounds, NOT physical validity limits.
  ! Prevent overflow of products and ratios from nonsensical inputs.
  REAL(DP), PARAMETER :: WideMin = 1.0E-20_DP, WideMax = 1.0E20_DP

  TYPE, PUBLIC :: LiquidReferenceState
    REAL(DP) :: PressurePa = 1.0E5_DP
    REAL(DP) :: TemperatureK = 298.15_DP
    REAL(DP) :: SaltMolality = 0.0_DP
    REAL(DP) :: MassDensity = 1000.0_DP
    REAL(DP) :: DynamicViscosity = 1.0E-3_DP
    REAL(DP) :: IsothermalCompressibility = 0.0_DP  ! dln(rho)/dP, Pa**(-1)
    REAL(DP) :: ThermalExpansion = 0.0_DP            ! -dln(rho)/dT, K**(-1)
    REAL(DP) :: DensityLogMolalitySlope = 0.0_DP      ! dln(rho)/dm
    REAL(DP) :: ViscosityLogPressureSlope = 0.0_DP    ! dln(mu)/dP, Pa**(-1)
    REAL(DP) :: ViscosityLogTemperatureSlope = 0.0_DP ! dln(mu)/dT, K**(-1)
    REAL(DP) :: ViscosityLogMolalitySlope = 0.0_DP     ! dln(mu)/dm
  END TYPE LiquidReferenceState

  TYPE, PUBLIC :: PhaseFlowProperties
    REAL(DP) :: MassDensity = 0.0_DP
    REAL(DP) :: DynamicViscosity = 0.0_DP
    REAL(DP) :: IsothermalCompressibility = 0.0_DP
  END TYPE PhaseFlowProperties

  TYPE, PUBLIC :: LiquidPropertyPartials
    ! Independent property coordinates: p_w(abs), T and salt molality.
    ! Convert to derivatives w.r.t. chemical primaries by chain rule.
    REAL(DP) :: dDensity_dPressure = 0.0_DP
    REAL(DP) :: dDensity_dTemperature = 0.0_DP
    REAL(DP) :: dDensity_dMolality = 0.0_DP
    REAL(DP) :: dViscosity_dPressure = 0.0_DP
    REAL(DP) :: dViscosity_dTemperature = 0.0_DP
    REAL(DP) :: dViscosity_dMolality = 0.0_DP
  END TYPE LiquidPropertyPartials

  TYPE, PUBLIC :: PhaseFlowDifferential
    REAL(DP) :: dMassDensity = 0.0_DP
    REAL(DP) :: dDynamicViscosity = 0.0_DP
    REAL(DP) :: dIsothermalCompressibility = 0.0_DP
  END TYPE PhaseFlowDifferential

  PUBLIC :: EvaluateLiquidProperties
  PUBLIC :: EvaluateLiquidFlowDifferential
  PUBLIC :: EvaluatePureGasViscosities
  PUBLIC :: EvaluateWilkeGasViscosity
  PUBLIC :: EvaluateWilkeGasViscosityDifferential
  PUBLIC :: EvaluateGasFlowProperties
  PUBLIC :: EvaluateGasFlowDifferential
  PUBLIC :: ConvertSoluteMolalityToMolarConcentration

CONTAINS

  PURE SUBROUTINE EvaluateLiquidProperties(Reference,PressureAbsPa,TemperatureK, &
      SaltMolality,Properties,Partials,ierr)

    ! Local reference-state approximation:
    !   ln(rho/rho_ref) = c_w*(P-P_ref) - alpha_w*(T-T_ref)
    !                     + beta_rho*(m-m_ref)
    !   ln(mu/mu_ref) = beta_P*(P-P_ref) + beta_T*(T-T_ref)
    !                    + beta_m*(m-m_ref)
    !
    ! IsothermalCompressibility is nonnegative; other slopes are signed.
    ! For typical water thinning with T, beta_T is negative.
    ! A chemistry-specific salt coordinate and its derivative are supplied
    ! by the caller; the module does not infer salinity from species names.
    ! Reference parameters are held fixed during the nonlinear solve.
    ! Use only over a range for which the coefficients have been calibrated.

    TYPE(LiquidReferenceState), INTENT(IN) :: Reference
    REAL(DP), INTENT(IN) :: PressureAbsPa, TemperatureK, SaltMolality
    TYPE(PhaseFlowProperties), INTENT(OUT) :: Properties
    TYPE(LiquidPropertyPartials), INTENT(OUT) :: Partials
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: rValues(11), deltaPressure, deltaTemperature, deltaMolality
    REAL(DP) :: logRho, logMu

    Properties = PhaseFlowProperties()
    Partials = LiquidPropertyPartials()
    ierr = FluidPropertiesInvalidState

    rValues = [Reference%PressurePa,Reference%TemperatureK,Reference%SaltMolality, &
               Reference%MassDensity,Reference%DynamicViscosity, &
               Reference%IsothermalCompressibility,Reference%ThermalExpansion, &
               Reference%DensityLogMolalitySlope,Reference%ViscosityLogPressureSlope, &
               Reference%ViscosityLogTemperatureSlope,Reference%ViscosityLogMolalitySlope]
    IF (.NOT.ALL(IEEE_IS_FINITE(rValues))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([PressureAbsPa,TemperatureK,SaltMolality]))) RETURN
    IF (Reference%PressurePa <= 0.0_DP .OR. Reference%TemperatureK <= 0.0_DP .OR. &
        Reference%MassDensity <= 0.0_DP .OR. Reference%DynamicViscosity <= 0.0_DP .OR. &
        Reference%SaltMolality < 0.0_DP .OR. Reference%IsothermalCompressibility < 0.0_DP) RETURN
    IF (PressureAbsPa <= 0.0_DP .OR. TemperatureK <= 0.0_DP .OR. SaltMolality < 0.0_DP) RETURN

    ierr = FluidPropertiesNumericRange
    IF (MAXVAL(ABS(rValues)) > WideMax .OR. &
        MAXVAL(ABS([PressureAbsPa,TemperatureK,SaltMolality])) > WideMax) RETURN
    IF (MIN(Reference%PressurePa,Reference%TemperatureK,Reference%MassDensity, &
        Reference%DynamicViscosity,PressureAbsPa,TemperatureK) < WideMin) RETURN

    deltaPressure = PressureAbsPa-Reference%PressurePa
    deltaTemperature = TemperatureK-Reference%TemperatureK
    deltaMolality = SaltMolality-Reference%SaltMolality

    logRho = LOG(Reference%MassDensity) &
           + Reference%IsothermalCompressibility*deltaPressure &
           - Reference%ThermalExpansion*deltaTemperature &
           + Reference%DensityLogMolalitySlope*deltaMolality
    logMu = LOG(Reference%DynamicViscosity) &
          + Reference%ViscosityLogPressureSlope*deltaPressure &
          + Reference%ViscosityLogTemperatureSlope*deltaTemperature &
          + Reference%ViscosityLogMolalitySlope*deltaMolality
    IF (MIN(logRho,logMu) < LOG(WideMin) .OR. MAX(logRho,logMu) > LOG(WideMax)) RETURN

    Properties%MassDensity = EXP(logRho)
    Properties%DynamicViscosity = EXP(logMu)
    Properties%IsothermalCompressibility = Reference%IsothermalCompressibility

    Partials%dDensity_dPressure = Properties%MassDensity*Reference%IsothermalCompressibility
    Partials%dDensity_dTemperature = -Properties%MassDensity*Reference%ThermalExpansion
    Partials%dDensity_dMolality = Properties%MassDensity*Reference%DensityLogMolalitySlope
    Partials%dViscosity_dPressure = Properties%DynamicViscosity*Reference%ViscosityLogPressureSlope
    Partials%dViscosity_dTemperature = Properties%DynamicViscosity*Reference%ViscosityLogTemperatureSlope
    Partials%dViscosity_dMolality = Properties%DynamicViscosity*Reference%ViscosityLogMolalitySlope

    ierr = FluidPropertiesOK

  END SUBROUTINE EvaluateLiquidProperties


  PURE FUNCTION EvaluateLiquidFlowDifferential(Partials,dPressurePa,dTemperatureK,dSaltMolality) RESULT(Differential)

    ! Chain rule for the local liquid model; no separate EOS evaluation.
    ! Supply dSaltMolality from the chosen aqueous salinity mapping.
    ! Reference is fixed, so d(compressibility) = 0 in this model.

    TYPE(LiquidPropertyPartials), INTENT(IN) :: Partials
    REAL(DP), INTENT(IN) :: dPressurePa,dTemperatureK,dSaltMolality
    TYPE(PhaseFlowDifferential) :: Differential

    Differential = PhaseFlowDifferential()
    Differential%dMassDensity = Partials%dDensity_dPressure*dPressurePa &
        + Partials%dDensity_dTemperature*dTemperatureK + Partials%dDensity_dMolality*dSaltMolality
    Differential%dDynamicViscosity = Partials%dViscosity_dPressure*dPressurePa &
        + Partials%dViscosity_dTemperature*dTemperatureK + Partials%dViscosity_dMolality*dSaltMolality

  END FUNCTION EvaluateLiquidFlowDifferential


  PURE SUBROUTINE EvaluatePureGasViscosities(TemperatureK,ReferenceTemperatureK, &
      ReferenceViscosityPaS,TemperatureExponent,ViscosityPaS,dViscosity_dTemperature,ierr)

    ! Optional simple pure-species reference fit:
    !   mu_j(T) = mu_j(Tref)*(T/Tref)**n_j.
    ! n_j = 0 gives temperature-independent viscosity.
    ! Supply data/exponents appropriate to each molecular species in
    ! namg order. No fitted species data or range is hard-coded here.
    ! This approximation may be replaced by more accurate correlations;
    ! the Wilke rule accepts externally evaluated viscosities and derivatives.

    REAL(DP), INTENT(IN) :: TemperatureK, ReferenceTemperatureK
    REAL(DP), INTENT(IN) :: ReferenceViscosityPaS(:), TemperatureExponent(:)
    REAL(DP), INTENT(OUT) :: ViscosityPaS(:),dViscosity_dTemperature(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: logRatio, logMu(SIZE(ReferenceViscosityPaS))
    INTEGER :: n

    ViscosityPaS = 0.0_DP
    dViscosity_dTemperature = 0.0_DP
    ierr = FluidPropertiesInvalidSize
    n = SIZE(ReferenceViscosityPaS)
    IF (n < 1 .OR. SIZE(TemperatureExponent) /= n .OR. &
        SIZE(ViscosityPaS) /= n .OR. SIZE(dViscosity_dTemperature) /= n) RETURN

    ierr = FluidPropertiesInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([TemperatureK,ReferenceTemperatureK]))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(ReferenceViscosityPaS))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(TemperatureExponent))) RETURN
    IF (TemperatureK <= 0.0_DP .OR. ReferenceTemperatureK <= 0.0_DP) RETURN
    IF (ANY(ReferenceViscosityPaS <= 0.0_DP)) RETURN

    ierr = FluidPropertiesNumericRange
    IF (MIN(TemperatureK,ReferenceTemperatureK,MINVAL(ReferenceViscosityPaS)) < WideMin) RETURN
    IF (MAX(TemperatureK,ReferenceTemperatureK,MAXVAL(ReferenceViscosityPaS), &
            MAXVAL(ABS(TemperatureExponent))) > WideMax) RETURN
    logRatio = LOG(TemperatureK)-LOG(ReferenceTemperatureK)
    logMu = LOG(ReferenceViscosityPaS) + TemperatureExponent*logRatio
    IF (MINVAL(logMu) < LOG(WideMin) .OR. MAXVAL(logMu) > LOG(WideMax)) RETURN
    ViscosityPaS = EXP(logMu)
    dViscosity_dTemperature = ViscosityPaS*TemperatureExponent/TemperatureK
    ierr = FluidPropertiesOK

  END SUBROUTINE EvaluatePureGasViscosities


  PURE SUBROUTINE EvaluateWilkeGasViscosity(MoleFraction,MolarMassKgMol,PureViscosityPaS,MixViscosityPaS,ierr)

    REAL(DP), INTENT(IN) :: MoleFraction(:),MolarMassKgMol(:),PureViscosityPaS(:)
    REAL(DP), INTENT(OUT) :: MixViscosityPaS
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: ZeroDirection(SIZE(MoleFraction)), UnusedDerivative

    ZeroDirection = 0.0_DP
    CALL WilkeCore(MoleFraction,MolarMassKgMol,PureViscosityPaS,.FALSE., &
        ZeroDirection,ZeroDirection,MixViscosityPaS,UnusedDerivative,ierr)

  END SUBROUTINE EvaluateWilkeGasViscosity


  PURE SUBROUTINE EvaluateWilkeGasViscosityDifferential(MoleFraction,MolarMassKgMol, &
      PureViscosityPaS,dMoleFraction,dPureViscosityPaS,MixViscosityPaS,dMixViscosityPaS,ierr)

    ! dMoleFraction must be a tangent direction (sum = 0).
    ! dPureViscosityPaS can include temperature or other independent
    ! effects from the pure-species property model (molecular masses fixed).

    REAL(DP), INTENT(IN) :: MoleFraction(:),MolarMassKgMol(:),PureViscosityPaS(:)
    REAL(DP), INTENT(IN) :: dMoleFraction(:),dPureViscosityPaS(:)
    REAL(DP), INTENT(OUT) :: MixViscosityPaS,dMixViscosityPaS
    INTEGER(I4B), INTENT(OUT) :: ierr

    CALL WilkeCore(MoleFraction,MolarMassKgMol,PureViscosityPaS,.TRUE., &
        dMoleFraction,dPureViscosityPaS,MixViscosityPaS,dMixViscosityPaS,ierr)

  END SUBROUTINE EvaluateWilkeGasViscosityDifferential


  PURE SUBROUTINE WilkeCore(Y,MW,Mu,Differentiate,dY,dMu,MuMix,dMuMix,ierr)

    ! Wilke (1950), "A Viscosity Equation for Gas Mixtures", J. Chem.
    ! Phys. 18, 517-519. Also documented by IDAES:
    ! https://idaes-pse.readthedocs.io/en/2.2.0/explanations/components/property_package/ &
    ! general/transport_properties/viscosity_wilke.html
    !
    !   q_ij = sqrt(mu_i/mu_j)*(MW_j/MW_i)**0.25
    !   Phi_ij = (1+q_ij)**2 / sqrt(8*(1+MW_i/MW_j))
    !   D_i = SUM_j y_j*Phi_ij
    !   mu_mix = SUM_i y_i*mu_i/D_i
    !
    ! Analytic derivative:
    !   dPhi_ij = Phi_ij*q_ij/(1+q_ij)*(dmu_i/mu_i-dmu_j/mu_j)
    !   dD_i = SUM_j (dy_j*Phi_ij+y_j*dPhi_ij)
    ! Differentiate all terms even for y_i=0; a trace gas can appear.
    ! No 1/y_i or log(y_i); pure gas limits are supported.
    ! No silent normalization of the caller's composition.

    REAL(DP), INTENT(IN) :: Y(:),MW(:),Mu(:),dY(:),dMu(:)
    LOGICAL, INTENT(IN) :: Differentiate
    REAL(DP), INTENT(OUT) :: MuMix,dMuMix
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,i,j
    REAL(DP) :: qij,phiij,dPhiij,denom,dDenom,term,scale

    MuMix = 0.0_DP
    dMuMix = 0.0_DP
    n = SIZE(Y)
    ierr = FluidPropertiesInvalidSize
    IF (n < 1 .OR. SIZE(MW) /= n .OR. SIZE(Mu) /= n .OR. &
        SIZE(dY) /= n .OR. SIZE(dMu) /= n) RETURN
    ierr = FluidPropertiesInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(Y))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(MW))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(Mu))) RETURN
    IF (ANY(Y < 0.0_DP) .OR. ANY(Y > 1.0_DP)) RETURN
    IF (ABS(SUM(Y)-1.0_DP) > CompositionTolerance) RETURN
    IF (ANY(MW <= 0.0_DP) .OR. ANY(Mu <= 0.0_DP)) RETURN
    IF (Differentiate) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(dY))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(dMu))) RETURN
      scale=MAX(1.0_DP,MAXVAL(ABS(dY)))
      IF (ABS(SUM(dY/scale)) > CompositionTolerance) RETURN
    END IF

    ierr = FluidPropertiesNumericRange
    IF (MIN(MINVAL(MW),MINVAL(Mu)) < WideMin .OR. MAX(MAXVAL(MW),MAXVAL(Mu)) > WideMax) RETURN
    IF (Differentiate) THEN
      IF (MAX(MAXVAL(ABS(dY)),MAXVAL(ABS(dMu))) > WideMax) RETURN
    END IF

    DO i=1,n
      IF (.NOT.Differentiate .AND. Y(i) == 0.0_DP) CYCLE
      denom = 0.0_DP
      dDenom = 0.0_DP
      DO j=1,n
        IF (i == j) THEN
          phiij = 1.0_DP
          dPhiij = 0.0_DP
        ELSE
          qij = SQRT(Mu(i)/Mu(j))*SQRT(SQRT(MW(j)/MW(i)))
          phiij = (1.0_DP+qij)**2/SQRT(8.0_DP*(1.0_DP+MW(i)/MW(j)))
          dPhiij = 0.0_DP
          IF (Differentiate) dPhiij = phiij*qij/(1.0_DP+qij)*(dMu(i)/Mu(i)-dMu(j)/Mu(j))
        END IF
        denom = denom+Y(j)*phiij
        IF (Differentiate) dDenom = dDenom+dY(j)*phiij+Y(j)*dPhiij
      END DO
      ! With physical parameters and normalized y every D_i is positive.
      IF (denom <= 0.0_DP) RETURN
      term = Y(i)*Mu(i)/denom
      MuMix = MuMix+term
      IF (Differentiate) THEN
        dMuMix = dMuMix + (dY(i)*Mu(i)+Y(i)*dMu(i))/denom - term*dDenom/denom
      END IF
    END DO
    IF (MuMix <= 0.0_DP) RETURN
    ierr = FluidPropertiesOK

  END SUBROUTINE WilkeCore


  PURE SUBROUTINE EvaluateGasFlowProperties(Model,GasPressurePa,EOSProperties, &
      MoleFraction,MolarMassKgMol,PureViscosityPaS,Properties,ierr)

    ! EOSProperties must come from the same cell's successful
    ! EvaluateGasMixtureEOS or PhaseEquilibrium evaluation.
    ! PR supplies density and isothermal compressibility; retain Wilke viscosity.
    ! One nonaqueous phase is assumed. For zero gas saturation these
    ! properties are virtual; the flow routine must use k_rg=0 there.

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: GasPressurePa
    TYPE(GasMixtureProperties), INTENT(IN) :: EOSProperties
    REAL(DP), INTENT(IN) :: MoleFraction(:),MolarMassKgMol(:),PureViscosityPaS(:)
    TYPE(PhaseFlowProperties), INTENT(OUT) :: Properties
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: muMix

    Properties = PhaseFlowProperties()
    ierr = FluidPropertiesUnsupported
    IF (Model/=GasEOSIdeal .AND. Model/=GasEOSPengRobinson) RETURN
    IF (Model/=EOSProperties%EOSModel) RETURN
    ierr = FluidPropertiesInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([GasPressurePa,EOSProperties%MassDensity, &
                         EOSProperties%CompressibilityFactor,EOSProperties%MolarDensity]))) RETURN
    IF (GasPressurePa <= 0.0_DP .OR. EOSProperties%MassDensity <= 0.0_DP .OR. &
        EOSProperties%MolarDensity <= 0.0_DP) RETURN
    IF (Model==GasEOSIdeal) THEN
      IF (ABS(EOSProperties%CompressibilityFactor-1.0_DP)>CompositionTolerance) RETURN
    ELSE
      IF (.NOT.IEEE_IS_FINITE(EOSProperties%PRIsothermalCompressibility)) RETURN
      IF (EOSProperties%CompressibilityFactor<=0.0_DP .OR. EOSProperties%PRIsothermalCompressibility<=0.0_DP) RETURN
    END IF
    ierr = FluidPropertiesNumericRange
    IF (GasPressurePa < WideMin .OR. GasPressurePa > WideMax) RETURN

    CALL EvaluateWilkeGasViscosity(MoleFraction,MolarMassKgMol,PureViscosityPaS,muMix,ierr)
    IF (ierr /= FluidPropertiesOK) RETURN
    Properties%MassDensity = EOSProperties%MassDensity
    Properties%DynamicViscosity = muMix
    IF (Model==GasEOSIdeal) THEN
      Properties%IsothermalCompressibility = 1.0_DP/GasPressurePa
    ELSE
      Properties%IsothermalCompressibility = EOSProperties%PRIsothermalCompressibility
    END IF

  END SUBROUTINE EvaluateGasFlowProperties


  PURE SUBROUTINE EvaluateGasFlowDifferential(Model,GasPressurePa,EOSDifferential, &
      MoleFraction,MolarMassKgMol,PureViscosityPaS,dGasPressurePa,dMoleFraction, &
      dPureViscosityPaS,Differential,ierr)

    ! EOSDifferential comes from the same direction in
    ! GasMixtureEOS/PhaseEquilibrium. No calculation of an alternative
    ! gas density or composition is performed here.

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: GasPressurePa,dGasPressurePa
    TYPE(GasMixtureDifferential), INTENT(IN) :: EOSDifferential
    REAL(DP), INTENT(IN) :: MoleFraction(:),MolarMassKgMol(:),PureViscosityPaS(:)
    REAL(DP), INTENT(IN) :: dMoleFraction(:),dPureViscosityPaS(:)
    TYPE(PhaseFlowDifferential), INTENT(OUT) :: Differential
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: muMix,dMuMix

    Differential = PhaseFlowDifferential()
    ierr = FluidPropertiesUnsupported
    IF (Model/=GasEOSIdeal .AND. Model/=GasEOSPengRobinson) RETURN
    IF (Model/=EOSDifferential%EOSModel) RETURN
    ierr = FluidPropertiesInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([GasPressurePa,dGasPressurePa,EOSDifferential%dMassDensity]))) RETURN
    IF (GasPressurePa <= 0.0_DP) RETURN
    ierr = FluidPropertiesNumericRange
    IF (GasPressurePa < WideMin .OR. GasPressurePa > WideMax .OR. ABS(dGasPressurePa) > WideMax) RETURN

    CALL EvaluateWilkeGasViscosityDifferential(MoleFraction,MolarMassKgMol,PureViscosityPaS, &
        dMoleFraction,dPureViscosityPaS,muMix,dMuMix,ierr)
    IF (ierr /= FluidPropertiesOK) RETURN
    Differential%dMassDensity = EOSDifferential%dMassDensity
    Differential%dDynamicViscosity = dMuMix
    IF (Model==GasEOSIdeal) THEN
      Differential%dIsothermalCompressibility = -(dGasPressurePa/GasPressurePa)/GasPressurePa
    ELSE
      ierr=FluidPropertiesInvalidState
      IF (.NOT.IEEE_IS_FINITE(EOSDifferential%dPRIsothermalCompressibility)) RETURN
      Differential%dIsothermalCompressibility = EOSDifferential%dPRIsothermalCompressibility
      ierr=FluidPropertiesOK
    END IF

  END SUBROUTINE EvaluateGasFlowDifferential


  PURE SUBROUTINE ConvertSoluteMolalityToMolarConcentration(ComponentMolality, &
      WaterMassPerLiquidM3,ComponentMolM3,ierr)

    ! Convert a molality-basis solute component total (mol/kg solvent)
    ! to mol/m**3 of liquid solution. Preserve signed stoichiometric totals.
    ! WaterMassPerLiquidM3 is kg of SOLVENT WATER per m**3 solution,
    ! not necessarily the total solution mass density. Supply the
    ! consistent factor from the audited chemistry/solvent formulation.
    !
    ! Do not pass CrunchFlow's special H2O component here until its
    ! concentration convention has been audited. Do not infer xgram
    ! or modify H2Oreacted in this property layer. No saturation or
    ! porosity multiplier is applied by this routine.

    REAL(DP), INTENT(IN) :: ComponentMolality(:), WaterMassPerLiquidM3
    REAL(DP), INTENT(OUT) :: ComponentMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr

    ComponentMolM3 = 0.0_DP
    ierr = FluidPropertiesInvalidSize
    IF (SIZE(ComponentMolality) /= SIZE(ComponentMolM3)) RETURN
    IF (SIZE(ComponentMolality) == 0) RETURN
    ierr = FluidPropertiesInvalidState
    IF (.NOT.IEEE_IS_FINITE(WaterMassPerLiquidM3)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(ComponentMolality))) RETURN
    IF (WaterMassPerLiquidM3 <= 0.0_DP) RETURN
    ierr = FluidPropertiesNumericRange
    IF (WaterMassPerLiquidM3 > WideMax .OR. MAXVAL(ABS(ComponentMolality)) > WideMax) RETURN
    ComponentMolM3 = WaterMassPerLiquidM3*ComponentMolality
    ierr = FluidPropertiesOK

  END SUBROUTINE ConvertSoluteMolalityToMolarConcentration

END MODULE FluidProperties
