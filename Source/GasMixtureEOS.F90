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
  ! high-pressure geothermal EOS. PR76 is opt-in via the optional
  ! GasPRParameters record. Existing ideal callers are unchanged.
  ! PR supplies residual caloric terms relative to an ideal gas at
  ! the same T and composition (not total enthalpy or internal energy).

  REAL(DP), PARAMETER, PUBLIC :: GasConstantSI = 8.31446261815324_DP
  REAL(DP), PARAMETER :: CompositionTolerance = 1.0E-10_DP
  REAL(DP), PARAMETER :: PRSqrt2 = 1.4142135623730950488_DP
  REAL(DP), PARAMETER, PUBLIC :: GasPRMinimumPressurePa = 1.0E-6_DP
  REAL(DP), PARAMETER, PUBLIC :: GasPRMaximumPressurePa = 1.0E9_DP

  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSIdeal = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSPengRobinson = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSUnsupported = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSInvalidState = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSInvalidSize = 3
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSInvalidDirection = 4
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSOutOfRange = 5
  INTEGER(I4B), PARAMETER, PUBLIC :: GasEOSIllConditioned = 6

  TYPE, PUBLIC :: GasPRParameters
    REAL(DP), ALLOCATABLE :: CriticalTemperatureK(:),CriticalPressurePa(:),AcentricFactor(:)
    ! Constant symmetric k_ij, diagonal zero. Unallocated means all zero.
    REAL(DP), ALLOCATABLE :: BinaryInteraction(:,:)
  END TYPE GasPRParameters

  TYPE :: PRKernelState
    REAL(DP) :: A=0.0_DP,B=0.0_DP,AT=0.0_DP,ATT=0.0_DP,ATTT=0.0_DP
    REAL(DP) :: U=0.0_DP,Z=0.0_DP,D=0.0_DP,Fu=0.0_DP,ZMinusOne=0.0_DP,LogU=0.0_DP
    REAL(DP) :: Den=0.0_DP,X=0.0_DP,W=0.0_DP,WX=0.0_DP,L=0.0_DP
  END TYPE PRKernelState

  TYPE, PUBLIC :: GasMixtureProperties
     REAL(DP) :: CompressibilityFactor = 0.0_DP  ! Z, dimensionless
     REAL(DP) :: MolarDensity = 0.0_DP           ! mol/m**3
     REAL(DP) :: MassDensity = 0.0_DP            ! kg/m**3
     REAL(DP) :: MixtureMolarMass = 0.0_DP       ! kg/mol
     REAL(DP) :: ResidualMolarEnthalpyJMol = 0.0_DP
     REAL(DP) :: ResidualMolarInternalEnergyJMol = 0.0_DP
     INTEGER(I4B) :: EOSModel = GasEOSIdeal
     REAL(DP) :: PRIsothermalCompressibility = 0.0_DP ! 1/Pa
     REAL(DP) :: PRResidualMolarCpJMolK = 0.0_DP       ! at constant P,y
  END TYPE GasMixtureProperties

  TYPE, PUBLIC :: GasMixtureDifferential
     REAL(DP) :: dCompressibilityFactor = 0.0_DP
     REAL(DP) :: dMolarDensity = 0.0_DP
     REAL(DP) :: dMassDensity = 0.0_DP
     REAL(DP) :: dMixtureMolarMass = 0.0_DP
     REAL(DP) :: dResidualMolarEnthalpyJMol = 0.0_DP
     REAL(DP) :: dResidualMolarInternalEnergyJMol = 0.0_DP
     INTEGER(I4B) :: EOSModel = GasEOSIdeal
     REAL(DP) :: dPRIsothermalCompressibility = 0.0_DP
     REAL(DP) :: dPRResidualMolarCpJMolK = 0.0_DP
  END TYPE GasMixtureDifferential

  TYPE, PUBLIC :: GasPRDerivativeState
    ! Prepared EOS data for exactly one mechanical P,T,y state.
    ! Private components: only a successful value evaluation can create
    ! a valid state. Owned by the cell result, never shared across cells.
    PRIVATE
    LOGICAL :: valid=.FALSE.
    REAL(DP) :: P=0.0_DP,T=0.0_DP
    TYPE(PRKernelState) :: S
    TYPE(GasMixtureProperties) :: properties
    REAL(DP), ALLOCATABLE :: Y(:),MW(:),BI(:),AIJ(:,:),G(:),GT(:),GTT(:),lnphi(:),f(:)
  END TYPE GasPRDerivativeState

  PUBLIC :: EvaluateGasMixtureEOS
  PUBLIC :: EvaluateGasEOSDirectionalDerivative
  PUBLIC :: EvaluatePRLogPartialPressureJacobian
  PUBLIC :: EvaluatePRMixtureAndPrepare, EvaluatePRPreparedDifferential

CONTAINS

  PURE SUBROUTINE EvaluateGasMixtureEOS(Model, PressureAbsPa, TemperatureK, &
      MoleFraction, MolarMassKgMol, Properties, LnPhi, FugacityPa, &
      SpeciesMolM3, ierr, PRData)

    INTEGER(I4B), INTENT(IN) :: Model
    REAL(DP), INTENT(IN) :: PressureAbsPa, TemperatureK
    REAL(DP), INTENT(IN) :: MoleFraction(:), MolarMassKgMol(:)
    TYPE(GasMixtureProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: LnPhi(:), FugacityPa(:), SpeciesMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(GasPRParameters), OPTIONAL, INTENT(IN) :: PRData

    INTEGER :: n
    REAL(DP) :: logEta, eta, mixtureMass, logRho

    Properties = GasMixtureProperties()
    LnPhi = 0.0_DP
    FugacityPa = 0.0_DP
    SpeciesMolM3 = 0.0_DP

    ierr = GasEOSUnsupported
    IF (Model == GasEOSPengRobinson) THEN
      IF (.NOT.PRESENT(PRData)) RETURN
      CALL EvaluatePRMixture(PressureAbsPa,TemperatureK,MoleFraction,MolarMassKgMol,PRData, &
          Properties,LnPhi,FugacityPa,SpeciesMolM3,ierr)
      RETURN
    END IF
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
      dMoleFraction, Differential, dLnPhi, dFugacityPa, dSpeciesMolM3, ierr, PRData)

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
    TYPE(GasPRParameters), OPTIONAL, INTENT(IN) :: PRData

    TYPE(GasMixtureProperties) :: Properties
    REAL(DP) :: lnPhiWork(SIZE(MoleFraction)), fWork(SIZE(MoleFraction))
    REAL(DP) :: cWork(SIZE(MoleFraction)), directionScale
    INTEGER :: n

    Differential = GasMixtureDifferential()
    dLnPhi = 0.0_DP
    dFugacityPa = 0.0_DP
    dSpeciesMolM3 = 0.0_DP

    IF (Model == GasEOSPengRobinson) THEN
      ierr=GasEOSUnsupported
      IF (.NOT.PRESENT(PRData)) RETURN
      CALL EvaluatePRDifferential(PressureAbsPa,TemperatureK,MoleFraction,MolarMassKgMol,PRData, &
          dPressurePa,dTemperatureK,dMoleFraction,Differential,dLnPhi,dFugacityPa,dSpeciesMolM3,ierr)
      RETURN
    END IF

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

  ! Standard PR76 alpha function, classical quadratic attraction and
  ! linear covolume mixing. The caller supplies species in molecular gas
  ! order. No names, aqueous species, empirical fits or implicit defaults
  ! for critical properties are hidden in this numerical kernel.
  PURE SUBROUTINE PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,GTT,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    TYPE(PRKernelState), INTENT(OUT) :: S
    REAL(DP), INTENT(OUT) :: BI(:),AIJ(:,:),G(:),GT(:),GTT(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: kap(SIZE(Y)),sqtr(SIZE(Y)),base(SIZE(Y)),root(SIZE(Y))
    REAL(DP) :: Q(SIZE(Y)),QT(SIZE(Y)),QTT(SIZE(Y)),QTTT(SIZE(Y)),ITTT(SIZE(Y))
    REAL(DP) :: kij,mix,atij,attij,atttij,dummy,arg
    INTEGER :: n,i,j

    S=PRKernelState()
    n=SIZE(Y)
    ierr=GasEOSInvalidSize
    IF (n<1 .OR. SIZE(MW)/=n) RETURN
    IF (.NOT.ALLOCATED(Par%CriticalTemperatureK) .OR. &
        .NOT.ALLOCATED(Par%CriticalPressurePa) .OR. &
        .NOT.ALLOCATED(Par%AcentricFactor)) RETURN
    IF (SIZE(Par%CriticalTemperatureK)/=n .OR. SIZE(Par%CriticalPressurePa)/=n .OR. &
        SIZE(Par%AcentricFactor)/=n) RETURN
    IF (ALLOCATED(Par%BinaryInteraction)) THEN
      IF (ANY(SHAPE(Par%BinaryInteraction)/=[n,n])) RETURN
    END IF
    ierr=GasEOSInvalidState
    IF (.NOT.IEEE_IS_FINITE(P) .OR. .NOT.IEEE_IS_FINITE(T)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(Y)) .OR. .NOT.ALL(IEEE_IS_FINITE(MW))) RETURN
    IF (P<=0.0_DP .OR. T<=0.0_DP) RETURN
    IF (ANY(Y<0.0_DP) .OR. ANY(Y>1.0_DP) .OR. ANY(MW<=0.0_DP)) RETURN
    IF (ABS(SUM(Y)-1.0_DP)>CompositionTolerance) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(Par%CriticalTemperatureK)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(Par%CriticalPressurePa)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(Par%AcentricFactor))) RETURN
    IF (ANY(Par%CriticalTemperatureK<=0.0_DP) .OR. ANY(Par%CriticalPressurePa<=0.0_DP)) RETURN
    IF (ALLOCATED(Par%BinaryInteraction)) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(Par%BinaryInteraction))) RETURN
      ! Strict symmetry and zero diagonal: required for the derivatives
      ! of the quadratic mixing rule, not a temperature-dependent kij fit.
      IF (ANY(Par%BinaryInteraction/=TRANSPOSE(Par%BinaryInteraction))) RETURN
      DO i=1,n
        IF (Par%BinaryInteraction(i,i)/=0.0_DP) RETURN
      END DO
      IF (ANY(Par%BinaryInteraction>1.0_DP) .OR. ANY(Par%BinaryInteraction< -10.0_DP)) RETURN
    END IF
    ! Explicit numerical envelope for this implementation, not an
    ! assertion of accuracy of PR76 at every point in that envelope.
    ierr=GasEOSOutOfRange
    IF (P<GasPRMinimumPressurePa .OR. P>GasPRMaximumPressurePa .OR. T<10.0_DP .OR. T>3000.0_DP) RETURN
    IF (ANY(MW<1.0E-8_DP) .OR. ANY(MW>10.0_DP)) RETURN
    IF (ANY(Par%CriticalTemperatureK<1.0_DP) .OR. ANY(Par%CriticalTemperatureK>3000.0_DP) .OR. &
        ANY(Par%CriticalPressurePa<1.0E4_DP) .OR. ANY(Par%CriticalPressurePa>1.0E9_DP) .OR. &
        ANY(ABS(Par%AcentricFactor)>2.0_DP)) RETURN

    kap=0.37464_DP+1.54226_DP*Par%AcentricFactor-0.26992_DP*Par%AcentricFactor**2
    sqtr=SQRT(T/Par%CriticalTemperatureK)
    root=1.0_DP+kap*(1.0_DP-sqtr)
    ! Do not differentiate across a zero of sqrt(alpha). This bounds
    ! extrapolation of the classical PR76 alpha correlation.
    IF (ANY(root<=0.0_DP)) RETURN
    base=SQRT(0.45724_DP*(P/Par%CriticalPressurePa))*(Par%CriticalTemperatureK/T)
    Q=base*root
    ! Q = sqrt(a_i)*sqrt(P)/(R*T). QT and QTT deliberately hold
    ! the common sqrt(P)/(R*T) factor fixed when differentiating a_i.
    QT=-base*kap*sqtr/(2.0_DP*T)
    QTT=-QT/(2.0_DP*T)
    QTTT=-1.5_DP*QTT/T
    BI=0.07780_DP*(P/Par%CriticalPressurePa)*(Par%CriticalTemperatureK/T)
    G=0.0_DP
    GT=0.0_DP
    GTT=0.0_DP
    ITTT=0.0_DP
    DO j=1,n
      DO i=1,n
        kij=0.0_DP
        IF (ALLOCATED(Par%BinaryInteraction)) kij=Par%BinaryInteraction(i,j)
        mix=1.0_DP-kij
        AIJ(i,j)=Q(i)*Q(j)*mix
        atij=(QT(i)*Q(j)+Q(i)*QT(j))*mix
        attij=(QTT(i)*Q(j)+2.0_DP*QT(i)*QT(j)+Q(i)*QTT(j))*mix
        G(i)=G(i)+AIJ(i,j)*Y(j)
        GT(i)=GT(i)+atij*Y(j)
        GTT(i)=GTT(i)+attij*Y(j)
        atttij=(QTTT(i)*Q(j)+3.0_DP*QTT(i)*QT(j)+3.0_DP*QT(i)*QTT(j)+Q(i)*QTTT(j))*mix
        ITTT(i)=ITTT(i)+atttij*Y(j)
      END DO
    END DO
    S%A=DOT_PRODUCT(Y,G)
    S%B=DOT_PRODUCT(Y,BI)
    S%AT=DOT_PRODUCT(Y,GT)
    S%ATT=DOT_PRODUCT(Y,GTT)
    S%ATTT=DOT_PRODUCT(Y,ITTT)
    ! A=a_m P/(R*T)^2, B=b_m P/(R*T); AT and ATT are the
    ! dimensional a_m's T derivatives with that same factor.
    IF (S%A<=0.0_DP .OR. S%B<=0.0_DP) RETURN
    CALL PRVaporRoot(S%A,S%B,S%U,ierr)
    IF (ierr/=GasEOSOK) RETURN
    S%Z=S%U+S%B
    S%D=S%U*S%U+4.0_DP*S%B*S%U+2.0_DP*S%B*S%B
    S%Fu=S%D+(S%U-1.0_DP)*(2.0_DP*S%U+4.0_DP*S%B)+S%A
    ! F_u must be positive for a mechanically stable, simple root.
    ! Do not send divergent derivatives at a spinodal to Newton.
    ierr=GasEOSIllConditioned
    IF (S%Fu<=1.0E-10_DP*MAX(S%D,S%A,ABS((S%U-1.0_DP)*(2.0_DP*S%U+4.0_DP*S%B)))) RETURN
    S%ZMinusOne=S%B-S%A*S%U/S%D ! same as Z-1, stable at low P
    S%LogU=LOG(S%U)
    IF (S%U>0.99_DP) THEN
      arg=-S%A*S%U/S%D
      CALL LogOnePlusOverX(arg,dummy,mix)
      S%LogU=arg*dummy
    END IF
    ! L=ln[(Z+(1+sqrt(2))*B)/(Z+(1-sqrt(2))*B)]/(2*sqrt(2)*B).
    ! Form as W(x)/den so B -> 0 is well-conditioned.
    S%Den=S%U+(2.0_DP-PRSqrt2)*S%B
    S%X=2.0_DP*PRSqrt2*S%B/S%Den
    CALL LogOnePlusOverX(S%X,S%W,S%WX)
    S%L=S%W/S%Den
    ierr=GasEOSOK
  END SUBROUTINE PreparePR

  PURE REAL(DP) FUNCTION PRPolynomial(U,A,B) RESULT(F)
    REAL(DP), INTENT(IN) :: U,A,B
    F=(U-1.0_DP)*(U*U+4.0_DP*B*U+2.0_DP*B*B)+A*U
  END FUNCTION PRPolynomial

  PURE SUBROUTINE PRVaporRoot(A,B,U,ierr)
    ! Solve in U=Z-B=P(v-b)/(RT), not the raw Z cubic. Every real
    ! physical root is in (0,1): F(0)=-2B^2, F(1)=A. If the right
    ! stationary minimum is below zero, bracket to its right. This
    ! selects the largest admissible root even with three real roots.
    ! Otherwise there is only one physical simple root. No flash or
    ! global stability test, and that single root may be liquid-like.
    REAL(DP), INTENT(IN) :: A,B
    REAL(DP), INTENT(OUT) :: U
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: c2,c1,disc,umin,lo,hi,trial
    INTEGER :: it
    LOGICAL :: fastOK
    lo=0.0_DP
    hi=1.0_DP
    c2=4.0_DP*B-1.0_DP
    c1=2.0_DP*B*B-4.0_DP*B+A
    disc=c2*c2-3.0_DP*c1
    IF (disc>0.0_DP) THEN
      umin=(-c2+SQRT(disc))/3.0_DP
      IF (umin>0.0_DP .AND. umin<1.0_DP) THEN
        IF (PRPolynomial(umin,A,B)<=0.0_DP) lo=umin
      END IF
    END IF
    ! Most gas states admit a much cheaper Newton shortcut. It is
    ! allowed to return only after certifying a sign-changing bracket
    ! of the original bisection width. The bracket and root selection
    ! above are unchanged. The fallback starts from that original
    ! bracket, not from a potentially ill-conditioned Newton iterate.
    CALL PRVaporRootNewton(A,B,lo,U,fastOK)
    IF (fastOK) THEN
      ierr=GasEOSOK
      RETURN
    END IF
    ierr=GasEOSIllConditioned
    U=0.0_DP
    DO it=1,120
      trial=lo+0.5_DP*(hi-lo)
      IF (PRPolynomial(trial,A,B)>0.0_DP) THEN
        hi=trial
      ELSE
        lo=trial
      END IF
      IF (hi-lo<=4.0_DP*EPSILON(1.0_DP)*MAX(hi,TINY(1.0_DP))) THEN
        U=lo+0.5_DP*(hi-lo)
        IF (U>0.0_DP) ierr=GasEOSOK
        RETURN
      END IF
    END DO
  END SUBROUTINE PRVaporRoot

  PURE SUBROUTINE PRVaporRootNewton(A,B,loInitial,U,ok)
    ! Safeguarded Newton attempt within the SAME selected root bracket.
    ! Never accept a small polynomial residual alone: it can be small
    ! at a spinodal even when the pressure/volume error is substantial.
    ! If the derivative is small, a proposal is outside the bracket,
    ! or the bracket cannot be certified, use the original bisection.
    REAL(DP), INTENT(IN) :: A,B,loInitial
    REAL(DP), INTENT(OUT) :: U
    LOGICAL, INTENT(OUT) :: ok
    REAL(DP), PARAMETER :: eps=EPSILON(1.0_DP),tinyDP=TINY(1.0_DP)
    REAL(DP) :: lo,hi,trial,f,d,ft,fu,step,xnew,center,radius,left,right,test
    INTEGER :: it,j
    U=0.0_DP
    ok=.FALSE.
    lo=loInitial
    hi=1.0_DP
    trial=hi
    DO it=1,16
      f=PRPolynomial(trial,A,B)
      IF (f>0.0_DP) THEN
        hi=trial
      ELSE
        lo=trial
      END IF
      d=trial*trial+4.0_DP*B*trial+2.0_DP*B*B
      ft=(trial-1.0_DP)*(2.0_DP*trial+4.0_DP*B)
      fu=d+ft+A
      ! This stronger bound applies ONLY to the optional fast method.
      ! The original accepted EOS stability threshold is not changed.
      IF (fu<=1.0E-6_DP*MAX(d,A,ABS(ft))) RETURN
      IF (hi-lo<=4.0_DP*eps*MAX(hi,tinyDP)) EXIT
      ! Reject a potentially very large Newton step before division.
      IF (ABS(f)>fu*MAX(hi-lo,4.0_DP*eps*MAX(trial,tinyDP))) RETURN
      step=f/fu
      xnew=trial-step
      IF (ABS(step)<=4.0_DP*eps*MAX(trial,tinyDP)) THEN
        ! Try evaluated endpoints a few roundoff units around the
        ! Newton estimate. Do not assume a Newton error bound.
        center=MAX(lo,MIN(hi,xnew))
        radius=2.0_DP*eps*MAX(center,tinyDP)
        left=MAX(lo,center-radius)
        right=MIN(hi,center+radius)
        IF (left>lo) THEN
          IF (PRPolynomial(left,A,B)<=0.0_DP) lo=left
        END IF
        IF (right<hi) THEN
          IF (PRPolynomial(right,A,B)>0.0_DP) hi=right
        END IF
        ! A few additional bisections may resolve a small bracket.
        IF (hi-lo>4.0_DP*eps*MAX(hi,tinyDP) .AND. &
            hi-lo<=32.0_DP*eps*MAX(center,tinyDP)) THEN
          DO j=1,5
            test=lo+0.5_DP*(hi-lo)
            IF (PRPolynomial(test,A,B)>0.0_DP) THEN
              hi=test
            ELSE
              lo=test
            END IF
            IF (hi-lo<=4.0_DP*eps*MAX(hi,tinyDP)) EXIT
          END DO
        END IF
        EXIT
      END IF
      IF (xnew<=lo .OR. xnew>=hi) RETURN
      trial=xnew
    END DO
    ! Exact same relative bracket-width criterion as the old solver.
    ! Falling through here with a wide bracket requests the fallback.
    IF (hi-lo>4.0_DP*eps*MAX(hi,tinyDP)) RETURN
    U=lo+0.5_DP*(hi-lo)
    ok=(U>0.0_DP)
  END SUBROUTINE PRVaporRootNewton

  PURE SUBROUTINE LogOnePlusOverX(X,W,WX)
    ! W=log(1+x)/x; derivative with a series where direct formulas
    ! lose precision. Also used for the dilute limiting log(U).
    REAL(DP), INTENT(IN) :: X
    REAL(DP), INTENT(OUT) :: W,WX
    IF (ABS(X)<1.0E-4_DP) THEN
      W=1.0_DP+X*(-0.5_DP+X*(1.0_DP/3.0_DP+X*(-0.25_DP+X*(0.2_DP-X/6.0_DP))))
      WX=-0.5_DP+X*(2.0_DP/3.0_DP+X*(-0.75_DP+X*(0.8_DP-X*5.0_DP/6.0_DP)))
    ELSE
      W=LOG(1.0_DP+X)/X
      WX=(1.0_DP/(1.0_DP+X)-W)/X
    END IF
  END SUBROUTINE LogOnePlusOverX

  PURE SUBROUTINE PRResponses(S,P,T,dPress,dT,dA,dB,dAT,dATT,Kappa,Cp,dKappa,dCp)
    ! Fixed-composition response functions and their directional derivatives.
    ! Exactly differentiate the same implicit cubic root and caloric law.
    TYPE(PRKernelState), INTENT(IN) :: S
    REAL(DP), INTENT(IN) :: P,T,dPress,dT,dA,dB,dAT,dATT
    REAL(DP), INTENT(OUT) :: Kappa,Cp,dKappa,dCp
    REAL(DP) :: fa,fb,fu,dfb,dfu,du,dz,up,ut,zp,zt,ap,bp,at,bt
    REAL(DP) :: dap,dbp,dATotalT,dbt,dup,dut,dzp,dzt
    REAL(DP) :: denT,xT,lT,dDen,dX,dL,dDenT,dXT,dLT,wxx,C,dC,CT,dCT,htPart,dhtPart

    fa=S%U
    fb=4.0_DP*(S%U-1.0_DP)*(S%U+S%B)
    fu=S%Fu
    du=-(fa*dA+fb*dB)/fu
    dz=du+dB
    dfb=4.0_DP*(du*(S%U+S%B)+(S%U-1.0_DP)*(du+dB))
    dfu=(2.0_DP*S%U+4.0_DP*S%B)*du+4.0_DP*(S%U+S%B)*dB+ &
        du*(2.0_DP*S%U+4.0_DP*S%B)+(S%U-1.0_DP)*(2.0_DP*du+4.0_DP*dB)+dA

    ap=S%A/P
    bp=S%B/P
    at=S%AT-2.0_DP*S%A/T
    bt=-S%B/T
    up=-(fa*ap+fb*bp)/fu
    ut=-(fa*at+fb*bt)/fu
    zp=up+bp
    zt=ut+bt

    dap=(dA-ap*dPress)/P
    dbp=(dB-bp*dPress)/P
    dATotalT=dAT-2.0_DP*dA/T+2.0_DP*S%A*dT/(T*T)
    dbt=(-dB-bt*dT)/T
    dup=-(du*ap+fa*dap+dfb*bp+fb*dbp+dfu*up)/fu
    dut=-(du*at+fa*dATotalT+dfb*bt+fb*dbt+dfu*ut)/fu
    dzp=dup+dbp
    dzt=dut+dbt
    Kappa=1.0_DP/P-zp/S%Z
    dKappa=-dPress/(P*P)-dzp/S%Z+zp*dz/(S%Z*S%Z)

    denT=ut+(2.0_DP-PRSqrt2)*bt
    xT=(2.0_DP*PRSqrt2*bt-S%X*denT)/S%Den
    lT=(S%WX*xT-S%L*denT)/S%Den
    dDen=du+(2.0_DP-PRSqrt2)*dB
    dX=(2.0_DP*PRSqrt2*dB-S%X*dDen)/S%Den
    dL=(S%WX*dX-S%L*dDen)/S%Den
    dDenT=dut+(2.0_DP-PRSqrt2)*dbt
    dXT=(2.0_DP*PRSqrt2*dbt-dX*denT-S%X*dDenT-xT*dDen)/S%Den
    IF (ABS(S%X)<1.0E-4_DP) THEN
      wxx=2.0_DP/3.0_DP+S%X*(-1.5_DP+S%X*(2.4_DP-S%X*10.0_DP/3.0_DP))
    ELSE
      wxx=-(1.0_DP/(1.0_DP+S%X)**2+2.0_DP*S%WX)/S%X
    END IF
    dLT=(wxx*dX*xT+S%WX*dXT-dL*denT-S%L*dDenT-lT*dDen)/S%Den

    C=T*S%AT-S%A
    dC=dT*S%AT+T*dAT-dA
    CT=T*S%ATT-2.0_DP*C/T
    dCT=dT*S%ATT+T*dATT-2.0_DP*dC/T+2.0_DP*C*dT/(T*T)
    htPart=zt+CT*S%L+C*lT
    dhtPart=dzt+dCT*S%L+CT*dL+dC*lT+C*dLT
    Cp=GasConstantSI*(S%ZMinusOne+C*S%L+T*htPart)
    dCp=GasConstantSI*(dz+dC*S%L+C*dL+dT*htPart+T*dhtPart)
  END SUBROUTINE PRResponses

  PURE SUBROUTINE PRValues(P,T,Y,MW,S,BI,G,Properties,LnPhi,Fugacity,Species,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:),BI(:),G(:)
    TYPE(PRKernelState), INTENT(IN) :: S
    TYPE(GasMixtureProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: LnPhi(:),Fugacity(:),Species(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: br(SIZE(Y)),lnPPhi(SIZE(Y)),pphi(SIZE(Y)),C,dkappa,dcp
    Properties=GasMixtureProperties()
    LnPhi=0.0_DP
    Fugacity=0.0_DP
    Species=0.0_DP
    ierr=GasEOSOutOfRange
    br=BI/S%B
    LnPhi=br*S%ZMinusOne-S%LogU-(2.0_DP*G-S%A*br)*S%L
    IF (.NOT.ALL(IEEE_IS_FINITE(LnPhi))) RETURN
    lnPPhi=LOG(P)+LnPhi
    ! Keep fugacity products (and subsequent derivatives) far below
    ! the floating-point overflow limit. Underflow to zero is allowed
    ! for vanishing species: LnPhi remains available in log space.
    IF (MAXVAL(lnPPhi)>200.0_DP) RETURN
    WHERE (lnPPhi>LOG(TINY(1.0_DP)))
      pphi=EXP(lnPPhi)
    ELSEWHERE
      pphi=0.0_DP
    END WHERE
    C=T*S%AT-S%A
    Properties%CompressibilityFactor=S%Z
    Properties%MolarDensity=P/(GasConstantSI*T*S%Z)
    Properties%MixtureMolarMass=DOT_PRODUCT(Y,MW)
    Properties%MassDensity=Properties%MolarDensity*Properties%MixtureMolarMass
    Properties%ResidualMolarInternalEnergyJMol=GasConstantSI*T*C*S%L
    Properties%ResidualMolarEnthalpyJMol=GasConstantSI*T*(S%ZMinusOne+C*S%L)
    Properties%EOSModel=GasEOSPengRobinson
    CALL PRResponses(S,P,T,0.0_DP,0.0_DP,0.0_DP,0.0_DP,0.0_DP,0.0_DP, &
        Properties%PRIsothermalCompressibility,Properties%PRResidualMolarCpJMolK,dkappa,dcp)
    IF (.NOT.ALL(IEEE_IS_FINITE([Properties%PRIsothermalCompressibility,Properties%PRResidualMolarCpJMolK]))) RETURN
    IF (Properties%PRIsothermalCompressibility<=0.0_DP) RETURN
    Fugacity=Y*pphi
    Species=Y*Properties%MolarDensity
    ierr=GasEOSOK
  END SUBROUTINE PRValues

  PURE SUBROUTINE EvaluatePRMixture(P,T,Y,MW,Par,Properties,LnPhi,Fugacity,Species,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    TYPE(GasMixtureProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: LnPhi(:),Fugacity(:),Species(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(PRKernelState) :: S
    REAL(DP) :: BI(SIZE(Y)),AIJ(SIZE(Y),SIZE(Y)),G(SIZE(Y)),GT(SIZE(Y)),GTT(SIZE(Y))
    Properties=GasMixtureProperties()
    LnPhi=0.0_DP
    Fugacity=0.0_DP
    Species=0.0_DP
    ierr=GasEOSInvalidSize
    IF (SIZE(LnPhi)/=SIZE(Y) .OR. SIZE(Fugacity)/=SIZE(Y) .OR. SIZE(Species)/=SIZE(Y)) RETURN
    CALL PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,GTT,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRValues(P,T,Y,MW,S,BI,G,Properties,LnPhi,Fugacity,Species,ierr)
    IF (ierr/=GasEOSOK) THEN
      Properties=GasMixtureProperties()
      LnPhi=0.0_DP
      Fugacity=0.0_DP
      Species=0.0_DP
    END IF
  END SUBROUTINE EvaluatePRMixture

  PURE SUBROUTINE PRLogPhiDirection(P,T,S,BI,AIJ,G,GT,dPress,dT,dY,dLnPhi,dZ,dA,dB,dL,ds)
    ! Shared analytical derivative at a prepared PR state. All input
    ! state validation is performed by PreparePR/PRValues before entry.
    REAL(DP), INTENT(IN) :: P,T,BI(:),AIJ(:,:),G(:),GT(:),dPress,dT,dY(:)
    TYPE(PRKernelState), INTENT(IN) :: S
    REAL(DP), INTENT(OUT) :: dLnPhi(:),dZ,dA,dB,dL,ds
    REAL(DP) :: dG(SIZE(G)),br(SIZE(G)),dbr(SIZE(G)),dbmix,dU,dDen,dX
    ds=dPress/P-2.0_DP*dT/T
    dbmix=DOT_PRODUCT(BI,dY)
    dB=dbmix+S%B*(dPress/P-dT/T)
    dA=2.0_DP*DOT_PRODUCT(G,dY)+S%AT*dT+S%A*ds
    dG=MATMUL(AIJ,dY)+GT*dT+G*ds
    br=BI/S%B
    dbr=-br*dbmix/S%B ! common P/T factor cancels from b_i/b_m
    ! Implicit differentiation of F(U,A,B)=0; no finite differences.
    dU=-(S%U*dA+4.0_DP*(S%U-1.0_DP)*(S%U+S%B)*dB)/S%Fu
    dZ=dU+dB
    dDen=dU+(2.0_DP-PRSqrt2)*dB
    dX=(2.0_DP*PRSqrt2*dB-S%X*dDen)/S%Den
    dL=(S%WX*dX-S%L*dDen)/S%Den
    dLnPhi=dbr*S%ZMinusOne+br*dZ-dU/S%U- &
        (2.0_DP*dG-dA*br-S%A*dbr)*S%L-(2.0_DP*G-S%A*br)*dL
  END SUBROUTINE PRLogPhiDirection

  PURE SUBROUTINE EvaluatePRLogPartialPressureJacobian(P,T,Y,MW,Par,JAC,dLnPhi_dT,ierr)
    ! Derivatives of ln(phi_i) with respect to x_j=ln(y_j*P/P_ref)
    ! and T at fixed x. The identity contribution of x itself is NOT
    ! included here. The local bubble equations add that identity.
    ! Reuse one prepared state for every direction. Keep all base-state
    ! EOS validity and mechanical-stability checks, but do not evaluate
    ! unneeded caloric directional derivatives of this virtual state.
    ! The full EOS directional API is unchanged for real gas properties.
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    REAL(DP), INTENT(OUT) :: JAC(:,:),dLnPhi_dT(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(PRKernelState) :: S
    TYPE(GasMixtureProperties) :: Properties
    REAL(DP) :: BI(SIZE(Y)),AIJ(SIZE(Y),SIZE(Y)),G(SIZE(Y)),GT(SIZE(Y)),GTT(SIZE(Y))
    REAL(DP) :: lnphi(SIZE(Y)),f(SIZE(Y)),species(SIZE(Y)),dy(SIZE(Y))
    REAL(DP) :: dZ,dA,dB,dL,ds
    INTEGER :: n,k

    n=SIZE(Y)
    JAC=0.0_DP
    dLnPhi_dT=0.0_DP
    ierr=GasEOSInvalidSize
    IF (ANY(SHAPE(JAC)/=[n,n]) .OR. SIZE(dLnPhi_dT)/=n) RETURN
    CALL PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,GTT,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRValues(P,T,Y,MW,S,BI,G,Properties,lnphi,f,species,ierr)
    IF (ierr/=GasEOSOK) RETURN
    DO k=1,n
      dy=-Y*Y(k)
      dy(k)=dy(k)+Y(k)
      CALL PRLogPhiDirection(P,T,S,BI,AIJ,G,GT,P*Y(k),0.0_DP,dy,JAC(:,k),dZ,dA,dB,dL,ds)
    END DO
    dy=0.0_DP
    CALL PRLogPhiDirection(P,T,S,BI,AIJ,G,GT,0.0_DP,1.0_DP,dy,dLnPhi_dT,dZ,dA,dB,dL,ds)
    ierr=GasEOSInvalidDirection
    IF (.NOT.ALL(IEEE_IS_FINITE(JAC)) .OR. .NOT.ALL(IEEE_IS_FINITE(dLnPhi_dT))) RETURN
    ierr=GasEOSOK
  END SUBROUTINE EvaluatePRLogPartialPressureJacobian

  PURE SUBROUTINE EvaluatePRMixtureAndPrepare(P,T,Y,MW,Par,Properties,LnPhi,Fugacity,Species,Cache,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    TYPE(GasMixtureProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: LnPhi(:),Fugacity(:),Species(:)
    TYPE(GasPRDerivativeState), INTENT(OUT) :: Cache
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n
    Properties=GasMixtureProperties()
    LnPhi=0.0_DP
    Fugacity=0.0_DP
    Species=0.0_DP
    Cache%valid=.FALSE.
    n=SIZE(Y)
    ierr=GasEOSInvalidSize
    IF (n<1 .OR. SIZE(LnPhi)/=n .OR. SIZE(Fugacity)/=n .OR. SIZE(Species)/=n) RETURN
    ALLOCATE(Cache%BI(n),Cache%AIJ(n,n),Cache%G(n),Cache%GT(n),Cache%GTT(n))
    CALL PreparePR(P,T,Y,MW,Par,Cache%S,Cache%BI,Cache%AIJ,Cache%G,Cache%GT,Cache%GTT,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRValues(P,T,Y,MW,Cache%S,Cache%BI,Cache%G,Properties,LnPhi,Fugacity,Species,ierr)
    IF (ierr/=GasEOSOK) THEN
      Properties=GasMixtureProperties()
      LnPhi=0.0_DP
      Fugacity=0.0_DP
      Species=0.0_DP
      RETURN
    END IF
    Cache%P=P
    Cache%T=T
    Cache%Y=Y
    Cache%MW=MW
    Cache%properties=Properties
    Cache%lnphi=LnPhi
    Cache%f=Fugacity
    Cache%valid=.TRUE.
  END SUBROUTINE EvaluatePRMixtureAndPrepare

  PURE SUBROUTINE EvaluatePRPreparedDifferential(P,T,Y,MW,Cache,dPress,dT,dY,Differential,dLnPhi,dF,dSpecies,ierr)
    ! Cache is valid for exactly the supplied base state. Check its
    ! identity before consuming; never silently evaluate stale slopes.
    ! As with the phase derivative API, the PR parameters and gas basis
    ! must be unchanged from the preceding successful value evaluation.
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:),dPress,dT,dY(:)
    TYPE(GasPRDerivativeState), INTENT(IN) :: Cache
    TYPE(GasMixtureDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dLnPhi(:),dF(:),dSpecies(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    Differential=GasMixtureDifferential()
    dLnPhi=0.0_DP
    dF=0.0_DP
    dSpecies=0.0_DP
    ierr=GasEOSInvalidState
    IF (.NOT.Cache%valid) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([P,T])) .OR. .NOT.ALL(IEEE_IS_FINITE(Y)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(MW))) RETURN
    IF (P/=Cache%P .OR. T/=Cache%T) RETURN
    ierr=GasEOSInvalidSize
    IF (SIZE(Y)/=SIZE(Cache%Y) .OR. SIZE(MW)/=SIZE(Cache%MW)) RETURN
    ierr=GasEOSInvalidState
    IF (ANY(Y/=Cache%Y) .OR. ANY(MW/=Cache%MW)) RETURN
    CALL PRDifferentialPrepared(P,T,Y,MW,Cache%S,Cache%BI,Cache%AIJ,Cache%G,Cache%GT,Cache%GTT, &
        Cache%properties,Cache%lnphi,Cache%f,dPress,dT,dY,Differential,dLnPhi,dF,dSpecies,ierr)
  END SUBROUTINE EvaluatePRPreparedDifferential

  PURE SUBROUTINE EvaluatePRDifferential(P,T,Y,MW,Par,dPress,dT,dY,Differential,dLnPhi,dF,dSpecies,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:),dPress,dT,dY(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    TYPE(GasMixtureDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dLnPhi(:),dF(:),dSpecies(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(PRKernelState) :: S
    TYPE(GasMixtureProperties) :: Properties
    REAL(DP) :: BI(SIZE(Y)),AIJ(SIZE(Y),SIZE(Y)),G(SIZE(Y)),GT(SIZE(Y)),GTT(SIZE(Y))
    REAL(DP) :: lnphi(SIZE(Y)),f(SIZE(Y)),species(SIZE(Y))
    INTEGER :: n
    Differential=GasMixtureDifferential()
    dLnPhi=0.0_DP
    dF=0.0_DP
    dSpecies=0.0_DP
    n=SIZE(Y)
    ierr=GasEOSInvalidSize
    IF (SIZE(dY)/=n .OR. SIZE(dLnPhi)/=n .OR. SIZE(dF)/=n .OR. SIZE(dSpecies)/=n) RETURN
    CALL PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,GTT,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRValues(P,T,Y,MW,S,BI,G,Properties,lnphi,f,species,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRDifferentialPrepared(P,T,Y,MW,S,BI,AIJ,G,GT,GTT,Properties,lnphi,f, &
        dPress,dT,dY,Differential,dLnPhi,dF,dSpecies,ierr)
  END SUBROUTINE EvaluatePRDifferential

  PURE SUBROUTINE PRDifferentialPrepared(P,T,Y,MW,S,BI,AIJ,G,GT,GTT,Properties,lnphi,f, &
      dPress,dT,dY,Differential,dLnPhi,dF,dSpecies,ierr)
    ! Full analytical derivative; same kernel used by the public
    ! standalone EOS API and the state-local cached evaluation.
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:),BI(:),AIJ(:,:),G(:),GT(:),GTT(:),lnphi(:),f(:)
    TYPE(PRKernelState), INTENT(IN) :: S
    TYPE(GasMixtureProperties), INTENT(IN) :: Properties
    REAL(DP), INTENT(IN) :: dPress,dT,dY(:)
    TYPE(GasMixtureDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dLnPhi(:),dF(:),dSpecies(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: pphi(SIZE(Y)),lnPPhi(SIZE(Y))
    REAL(DP) :: ds,dA,dB,dAT,dATT,dZ,dL,C,dC,directionScale,duTerm,kappa,cp
    INTEGER :: n
    Differential=GasMixtureDifferential()
    dLnPhi=0.0_DP
    dF=0.0_DP
    dSpecies=0.0_DP
    n=SIZE(Y)
    ierr=GasEOSInvalidSize
    IF (SIZE(dY)/=n .OR. SIZE(dLnPhi)/=n .OR. SIZE(dF)/=n .OR. SIZE(dSpecies)/=n) RETURN
    ierr=GasEOSInvalidDirection
    IF (.NOT.IEEE_IS_FINITE(dPress) .OR. .NOT.IEEE_IS_FINITE(dT) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dY))) RETURN
    directionScale=MAX(1.0_DP,MAXVAL(ABS(dY)))
    IF (ABS(SUM(dY/directionScale))>CompositionTolerance) RETURN
    ! A scaled physical directional perturbation, not arbitrary
    ! floating-point amplification. Guard even malformed callers.
    IF (MAX(ABS(dPress),ABS(dT),directionScale)>1.0E30_DP) RETURN

    CALL PRLogPhiDirection(P,T,S,BI,AIJ,G,GT,dPress,dT,dY,dLnPhi,dZ,dA,dB,dL,ds)
    dAT=2.0_DP*DOT_PRODUCT(GT,dY)+S%ATT*dT+S%AT*ds
    dATT=2.0_DP*DOT_PRODUCT(GTT,dY)+S%ATTT*dT+S%ATT*ds

    Differential%dCompressibilityFactor=dZ
    Differential%dMolarDensity=Properties%MolarDensity*(dPress/P-dT/T-dZ/S%Z)
    Differential%dMixtureMolarMass=DOT_PRODUCT(dY,MW)
    Differential%dMassDensity=Properties%MixtureMolarMass*Differential%dMolarDensity+ &
        Properties%MolarDensity*Differential%dMixtureMolarMass
    C=T*S%AT-S%A
    dC=dT*S%AT+T*dAT-dA
    duTerm=GasConstantSI*(dT*C*S%L+T*(dC*S%L+C*dL))
    Differential%dResidualMolarInternalEnergyJMol=duTerm
    Differential%dResidualMolarEnthalpyJMol=duTerm+GasConstantSI*(dT*S%ZMinusOne+T*dZ)
    Differential%EOSModel=GasEOSPengRobinson
    CALL PRResponses(S,P,T,dPress,dT,dA,dB,dAT,dATT,kappa,cp, &
        Differential%dPRIsothermalCompressibility,Differential%dPRResidualMolarCpJMolK)
    ierr=GasEOSInvalidDirection
    IF (.NOT.ALL(IEEE_IS_FINITE([Differential%dPRIsothermalCompressibility, &
        Differential%dPRResidualMolarCpJMolK]))) RETURN
    lnPPhi=LOG(P)+lnphi
    WHERE (lnPPhi>LOG(TINY(1.0_DP)))
      pphi=EXP(lnPPhi)
    ELSEWHERE
      pphi=0.0_DP
    END WHERE
    ! No divisions by y_i: absent species have zero f_i, but insertion
    ! of an infinitesimal mole fraction has a finite directional slope.
    dF=dY*pphi+f*(dPress/P+dLnPhi)
    dSpecies=dY*Properties%MolarDensity+Y*Differential%dMolarDensity
    ierr=GasEOSOK
  END SUBROUTINE PRDifferentialPrepared

END MODULE GasMixtureEOS
