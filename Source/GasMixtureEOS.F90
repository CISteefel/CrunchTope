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

MODULE GasMixtureEOS

  USE crunchtype, ONLY: DP, I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! One gas/non-aqueous phase, with any number of molecular species.
  ! This module evaluates a specified P,T,y state; it does NOT solve phase
  ! equilibrium or assign gas saturation. No aqueous activity corrections.
  ! Pressure: absolute Pa. Temperature: K. Molecular masses: kg/mol.
  ! Concentrations: mol/m**3 of GAS, not of pore or bulk volume.
  ! Fugacities: Pa; LnPhi is the natural log of the fugacity coefficient.
  !
  ! The ideal gas implementation is a development reference, not a
  ! high-pressure geothermal EOS. The Peng-Robinson selector is reserved;
  ! until implemented, requesting it returns GasEOSUnsupported.

  REAL(DP), PARAMETER, PUBLIC :: GasConstantSI = 8.31446261815324_DP
  REAL(DP), PARAMETER :: CompositionTolerance = 1.0E-10_DP

  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSIdeal = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSPengRobinson = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSUnsupported = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSInvalidState = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSInvalidSize = 3
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSInvalidDirection = 4
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSOutOfRange = 5

  TYPE, PUBLIC :: GasMixtureProperties
     REAL(DP) :: CompressibilityFactor = 0.0_DP  ! Z, dimensionless
     REAL(DP) :: MolarDensity = 0.0_DP           ! mol/m**3
     REAL(DP) :: MassDensity = 0.0_DP            ! kg/m**3
     REAL(DP) :: MixtureMolarMass = 0.0_DP       ! kg/mol
  END TYPE GasMixtureProperties

  TYPE, PUBLIC :: GasMixtureDifferential
     REAL(DP) :: dCompressibilityFactor = 0.0_DP
     REAL(DP) :: dMolarDensity = 0.0_DP
     REAL(DP) :: dMassDensity = 0.0_DP
     REAL(DP) :: dMixtureMolarMass = 0.0_DP
  END TYPE GasMixtureDifferential

  PUBLIC :: EvaluateGasMixtureEOS
  PUBLIC :: EvaluateGasEOSDirectionalDerivative

CONTAINS

  PURE SUBROUTINE EvaluateGasMixtureEOS(Model, PressureAbsPa, TemperatureK, &
      MoleFraction, MolarMassKgMol, Properties, LnPhi, FugacityPa, &
      SpeciesMolM3, ierr)

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: PressureAbsPa, TemperatureK
    REAL(DP), INTENT(IN) :: MoleFraction(:), MolarMassKgMol(:)
    TYPE(GasMixtureProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: LnPhi(:), FugacityPa(:), SpeciesMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr

    INTEGER :: n
    REAL(DP) :: logEta, eta, mixtureMass, logRho

    Properties = GasMixtureProperties()
    LnPhi = 0.0_DP
    FugacityPa = 0.0_DP
    SpeciesMolM3 = 0.0_DP

    ierr = GasEOSUnsupported
    IF (Model /= GasEOSIdeal) RETURN

    ierr = GasEOSInvalidSize
    n = SIZE(MoleFraction)
    IF (n < 1 .OR. SIZE(MolarMassKgMol) /= n .OR. &
        SIZE(LnPhi) /= n .OR. SIZE(FugacityPa) /= n .OR. &
        SIZE(SpeciesMolM3) /= n) RETURN

    ierr = GasEOSInvalidState
    ! Separate finite checks from comparisons: Fortran does not guarantee
    ! short-circuit evaluation of logical expressions.
    IF (.NOT. IEEE_IS_FINITE(PressureAbsPa)) RETURN
    IF (.NOT. IEEE_IS_FINITE(TemperatureK)) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(MoleFraction))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(MolarMassKgMol))) RETURN
    IF (PressureAbsPa <= 0.0_DP .OR. TemperatureK <= 0.0_DP) RETURN
    IF (ANY(MolarMassKgMol <= 0.0_DP)) RETURN
    IF (ANY(MoleFraction < 0.0_DP) .OR. ANY(MoleFraction > 1.0_DP)) RETURN
    ! Do NOT silently normalize the composition: that would change the
    ! derivative of the EOS. The caller supplies a normalized composition.
    IF (ABS(SUM(MoleFraction)-1.0_DP) > CompositionTolerance) RETURN

    ! No numerical iteration is needed for the ideal model.
    ! Use logarithmic range tests before forming densities.
    ierr = GasEOSOutOfRange
    logEta = LOG(PressureAbsPa) - LOG(GasConstantSI) - LOG(TemperatureK)
    IF (logEta <= LOG(TINY(1.0_DP)) .OR. &
        logEta >= LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
    eta = EXP(logEta)
    ! Physically relevant molecular masses are far below the upper bound.
    ! Reject extreme values before forming a weighted sum.
    IF (MAXVAL(MolarMassKgMol) > HUGE(1.0_DP)/2.0_DP) RETURN
    mixtureMass = DOT_PRODUCT(MoleFraction,MolarMassKgMol)
    IF (mixtureMass <= 0.0_DP) RETURN
    logRho = LOG(eta) + LOG(mixtureMass)
    IF (logRho <= LOG(TINY(1.0_DP)) .OR. &
        logRho >= LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN

    Properties%CompressibilityFactor = 1.0_DP
    Properties%MolarDensity = eta
    Properties%MixtureMolarMass = mixtureMass
    Properties%MassDensity = eta*mixtureMass
    ! LnPhi(:) = 0, as initialized above; no log(y) at y=0.
    FugacityPa = PressureAbsPa*MoleFraction
    SpeciesMolM3 = eta*MoleFraction
    ierr = GasEOSOK

  END SUBROUTINE EvaluateGasMixtureEOS

  PURE SUBROUTINE EvaluateGasEOSDirectionalDerivative(Model, PressureAbsPa, &
      TemperatureK, MoleFraction, MolarMassKgMol, dPressurePa, dTemperatureK, &
      dMoleFraction, Differential, dLnPhi, dFugacityPa, dSpeciesMolM3, ierr)

    ! Analytic first differential: for a scalar perturbation h, use
    ! P(h)=P+h*dPressurePa, T(h)=T+h*dTemperatureK,
    ! y(h)=y+h*dMoleFraction, with SUM(dMoleFraction)=0.
    ! This interface lets PhaseEquilibrium apply the chain rule from
    ! chemistry primaries without selecting a dependent gas species here.
    ! At the simplex boundary, only physically feasible directions may
    ! be used for finite-difference comparisons (one-sided as necessary).
    ! Directions are intended to be finite, physically scaled perturbations.
    !
    ! The EOS composition derivatives are partial state-space derivatives,
    ! NOT the complete equilibrium/transport Jacobian.

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: PressureAbsPa, TemperatureK
    REAL(DP), INTENT(IN) :: MoleFraction(:), MolarMassKgMol(:)
    REAL(DP), INTENT(IN) :: dPressurePa, dTemperatureK, dMoleFraction(:)
    TYPE(GasMixtureDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dLnPhi(:), dFugacityPa(:), dSpeciesMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr

    TYPE(GasMixtureProperties) :: Properties
    REAL(DP) :: lnPhiWork(SIZE(MoleFraction)), fWork(SIZE(MoleFraction))
    REAL(DP) :: cWork(SIZE(MoleFraction)), directionScale
    INTEGER :: n

    Differential = GasMixtureDifferential()
    dLnPhi = 0.0_DP
    dFugacityPa = 0.0_DP
    dSpeciesMolM3 = 0.0_DP

    CALL EvaluateGasMixtureEOS(Model, PressureAbsPa, TemperatureK, &
        MoleFraction, MolarMassKgMol, Properties, lnPhiWork, fWork, cWork, ierr)
    IF (ierr /= GasEOSOK) RETURN

    ierr = GasEOSInvalidSize
    n = SIZE(MoleFraction)
    IF (SIZE(dMoleFraction) /= n .OR. SIZE(dLnPhi) /= n .OR. &
        SIZE(dFugacityPa) /= n .OR. SIZE(dSpeciesMolM3) /= n) RETURN
    ierr = GasEOSInvalidDirection
    IF (.NOT. IEEE_IS_FINITE(dPressurePa)) RETURN
    IF (.NOT. IEEE_IS_FINITE(dTemperatureK)) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(dMoleFraction))) RETURN
    directionScale = MAX(1.0_DP, MAXVAL(ABS(dMoleFraction)))
    IF (ABS(SUM(dMoleFraction/directionScale)) > CompositionTolerance) RETURN

    Differential%dMolarDensity = Properties%MolarDensity * &
        (dPressurePa/PressureAbsPa - dTemperatureK/TemperatureK)
    Differential%dMixtureMolarMass = DOT_PRODUCT(dMoleFraction,MolarMassKgMol)
    Differential%dMassDensity = Properties%MixtureMolarMass*Differential%dMolarDensity + &
        Properties%MolarDensity*Differential%dMixtureMolarMass
    dFugacityPa = dPressurePa*MoleFraction + PressureAbsPa*dMoleFraction
    dSpeciesMolM3 = Differential%dMolarDensity*MoleFraction + &
        Properties%MolarDensity*dMoleFraction
    ! dZ = 0 and dLnPhi = 0 as initialized above.

    ierr = GasEOSOK

  END SUBROUTINE EvaluateGasEOSDirectionalDerivative

END MODULE GasMixtureEOS
