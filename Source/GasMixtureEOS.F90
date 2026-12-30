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
    REAL(DP) :: A=0.0_DP,B=0.0_DP,AT=0.0_DP,ATT=0.0_DP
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
  END TYPE GasMixtureProperties

  TYPE, PUBLIC :: GasMixtureDifferential
     REAL(DP) :: dCompressibilityFactor = 0.0_DP
     REAL(DP) :: dMolarDensity = 0.0_DP
     REAL(DP) :: dMassDensity = 0.0_DP
     REAL(DP) :: dMixtureMolarMass = 0.0_DP
     REAL(DP) :: dResidualMolarEnthalpyJMol = 0.0_DP
     REAL(DP) :: dResidualMolarInternalEnergyJMol = 0.0_DP
  END TYPE GasMixtureDifferential

  PUBLIC :: EvaluateGasMixtureEOS
  PUBLIC :: EvaluateGasEOSDirectionalDerivative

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
  PURE SUBROUTINE PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    TYPE(PRKernelState), INTENT(OUT) :: S
    REAL(DP), INTENT(OUT) :: BI(:),AIJ(:,:),G(:),GT(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: kap(SIZE(Y)),sqtr(SIZE(Y)),base(SIZE(Y)),root(SIZE(Y))
    REAL(DP) :: Q(SIZE(Y)),QT(SIZE(Y)),QTT(SIZE(Y)),ITT(SIZE(Y))
    REAL(DP) :: kij,mix,atij,attij,dummy,arg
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
    IF (P<1.0E-6_DP .OR. P>1.0E9_DP .OR. T<10.0_DP .OR. T>3000.0_DP) RETURN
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
    BI=0.07780_DP*(P/Par%CriticalPressurePa)*(Par%CriticalTemperatureK/T)
    G=0.0_DP
    GT=0.0_DP
    ITT=0.0_DP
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
        ITT(i)=ITT(i)+attij*Y(j)
      END DO
    END DO
    S%A=DOT_PRODUCT(Y,G)
    S%B=DOT_PRODUCT(Y,BI)
    S%AT=DOT_PRODUCT(Y,GT)
    S%ATT=DOT_PRODUCT(Y,ITT)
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

  PURE SUBROUTINE PRValues(P,T,Y,MW,S,BI,G,Properties,LnPhi,Fugacity,Species,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:),BI(:),G(:)
    TYPE(PRKernelState), INTENT(IN) :: S
    TYPE(GasMixtureProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: LnPhi(:),Fugacity(:),Species(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: br(SIZE(Y)),lnPPhi(SIZE(Y)),pphi(SIZE(Y)),C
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
    REAL(DP) :: BI(SIZE(Y)),AIJ(SIZE(Y),SIZE(Y)),G(SIZE(Y)),GT(SIZE(Y))
    Properties=GasMixtureProperties()
    LnPhi=0.0_DP
    Fugacity=0.0_DP
    Species=0.0_DP
    ierr=GasEOSInvalidSize
    IF (SIZE(LnPhi)/=SIZE(Y) .OR. SIZE(Fugacity)/=SIZE(Y) .OR. SIZE(Species)/=SIZE(Y)) RETURN
    CALL PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRValues(P,T,Y,MW,S,BI,G,Properties,LnPhi,Fugacity,Species,ierr)
    IF (ierr/=GasEOSOK) THEN
      Properties=GasMixtureProperties()
      LnPhi=0.0_DP
      Fugacity=0.0_DP
      Species=0.0_DP
    END IF
  END SUBROUTINE EvaluatePRMixture

  PURE SUBROUTINE EvaluatePRDifferential(P,T,Y,MW,Par,dPress,dT,dY,Differential,dLnPhi,dF,dSpecies,ierr)
    REAL(DP), INTENT(IN) :: P,T,Y(:),MW(:),dPress,dT,dY(:)
    TYPE(GasPRParameters), INTENT(IN) :: Par
    TYPE(GasMixtureDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dLnPhi(:),dF(:),dSpecies(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(PRKernelState) :: S
    TYPE(GasMixtureProperties) :: Properties
    REAL(DP) :: BI(SIZE(Y)),AIJ(SIZE(Y),SIZE(Y)),G(SIZE(Y)),GT(SIZE(Y))
    REAL(DP) :: lnphi(SIZE(Y)),f(SIZE(Y)),species(SIZE(Y)),pphi(SIZE(Y)),lnPPhi(SIZE(Y))
    REAL(DP) :: dG(SIZE(Y)),br(SIZE(Y)),dbr(SIZE(Y))
    REAL(DP) :: ds,dbmix,dA,dB,dAT,dU,dZ,dDen,dX,dL,C,dC,directionScale,duTerm
    INTEGER :: n
    Differential=GasMixtureDifferential()
    dLnPhi=0.0_DP
    dF=0.0_DP
    dSpecies=0.0_DP
    n=SIZE(Y)
    ierr=GasEOSInvalidSize
    IF (SIZE(dY)/=n .OR. SIZE(dLnPhi)/=n .OR. SIZE(dF)/=n .OR. SIZE(dSpecies)/=n) RETURN
    CALL PreparePR(P,T,Y,MW,Par,S,BI,AIJ,G,GT,ierr)
    IF (ierr/=GasEOSOK) RETURN
    CALL PRValues(P,T,Y,MW,S,BI,G,Properties,lnphi,f,species,ierr)
    IF (ierr/=GasEOSOK) RETURN
    ierr=GasEOSInvalidDirection
    IF (.NOT.IEEE_IS_FINITE(dPress) .OR. .NOT.IEEE_IS_FINITE(dT) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dY))) RETURN
    directionScale=MAX(1.0_DP,MAXVAL(ABS(dY)))
    IF (ABS(SUM(dY/directionScale))>CompositionTolerance) RETURN
    ! A scaled physical directional perturbation, not arbitrary
    ! floating-point amplification. Guard even malformed callers.
    IF (MAX(ABS(dPress),ABS(dT),directionScale)>1.0E30_DP) RETURN

    ds=dPress/P-2.0_DP*dT/T
    dbmix=DOT_PRODUCT(BI,dY)
    dB=dbmix+S%B*(dPress/P-dT/T)
    dA=2.0_DP*DOT_PRODUCT(G,dY)+S%AT*dT+S%A*ds
    dAT=2.0_DP*DOT_PRODUCT(GT,dY)+S%ATT*dT+S%AT*ds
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
  END SUBROUTINE EvaluatePRDifferential

END MODULE GasMixtureEOS
