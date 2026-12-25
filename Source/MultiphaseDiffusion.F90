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

MODULE MultiphaseDiffusion
  USE crunchtype, ONLY: DP, I4B
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! First-stage diffusion: ONE molecular diffusivity per phase.
  ! SI throughout. The bulk coefficient D_b (m**2/s) already includes BOTH
  ! porosity and saturation. Do not multiply it by phi*S again.
  !
  ! coeff.F90 (MillingtonQuirk branch): D_b = D_aq*phi**(4/3)*S_w**(10/3).
  ! gasdiff.F90: tau = phi**(1/3)*S_g**(7/3), D_b = phi*S_g*tau*D_g.
  ! Both are the SAME expression. Here MQ is the default for both phases.
  ! Pass the current molecular coefficient, with any temperature, pressure,
  ! formation and directional correction applied exactly once upstream.
  ! In particular, legacy rates in m**2/yr must be converted to m**2/s.
  !
  ! Aqueous coordinate: component molality of mobile dissolved SOLUTES
  ! (mol/kg solvent), with B = D_b * kg solvent water / m**3 liquid.
  ! Legacy s*xgram*ro has to be audited in the adapter, especially H2O.
  ! Do not blindly use solvent H2O as an ordinary diffusing solute.
  ! Signed chemical-component contributions of solutes are retained.
  !
  ! Gas coordinate: molecular mole fractions y_j; B = D_b * total gas
  ! molar density (mol/m**3 gas). Common B means SUM(J_j) = 0 when SUM(y)=1.
  ! This deliberately differs from grad(c_gas) at variable gas density.
  ! The gas-free virtual composition supplies no gas diffusion through an
  ! absent phase. Gas advection/invasion is handled in MultiphaseFlux.
  !
  ! For an orthogonal grid use one shared face rate [mol/s], Left -> Right.
  ! Contributions to the two residuals are equal and opposite.
  ! The series-resistance/harmonic rule accounts for unequal half widths.
  ! A zero-distance reservoir boundary uses the interior half resistance.
  ! For a Neumann/no-flux boundary omit the face or prescribe the rate.
  !
  ! Dispersion is an OPTIONAL normal component of the standard tensor
  ! with phase Darcy velocity q (NOT seepage velocity). D_b,disp is bulk.
  ! No extra phi*S factor; off-diagonal gradient terms are deferred.
  ! Not an exact port of legacy dspx/dspy. Usually apply to liquid only.
  ! Multicomponent / species-specific diffusion (coeff_D) deferred.
  ! Geometry and phase connectivity are held fixed for local derivatives.

  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseDiffusionOK = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseDiffusionInvalid = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseDiffusionInvalidSize = 2
  REAL(DP), PARAMETER :: PorPow = 4.0_DP/3.0_DP, SatPow = 10.0_DP/3.0_DP

  TYPE, PUBLIC :: BulkDiffusionProperties
    REAL(DP) :: Coefficient = 0.0_DP
    REAL(DP) :: dCoefficient_dPorosity = 0.0_DP
    REAL(DP) :: dCoefficient_dSaturation = 0.0_DP
    REAL(DP) :: dCoefficient_dMolecular = 0.0_DP
  END TYPE

  TYPE, PUBLIC :: DiffusionFaceConductance
    REAL(DP) :: Conductance = 0.0_DP
    REAL(DP) :: dConductance_dBLeft = 0.0_DP
    REAL(DP) :: dConductance_dBRight = 0.0_DP
    LOGICAL :: IsOpen = .FALSE.
  END TYPE

  PUBLIC :: EvaluateMillingtonQuirk, EvaluateNormalDispersion
  PUBLIC :: ComputeDiffusionConductance, EvaluateDiffusiveRates
  PUBLIC :: EvaluateDiffusiveRatesDifferential, MapSpeciesDiffusiveRates

CONTAINS

  PURE SUBROUTINE EvaluateMillingtonQuirk(Porosity,Saturation,Molecular,Properties,ierr)
    REAL(DP), INTENT(IN) :: Porosity,Saturation,Molecular
    TYPE(BulkDiffusionProperties), INTENT(OUT) :: Properties
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: phiFactor,satFactor

    Properties = BulkDiffusionProperties()
    ierr = MultiphaseDiffusionInvalid
    IF (.NOT. ALL(IEEE_IS_FINITE([Porosity,Saturation,Molecular]))) RETURN
    IF (Porosity < 0.0_DP .OR. Porosity > 1.0_DP) RETURN
    IF (Saturation < 0.0_DP .OR. Saturation > 1.0_DP) RETURN
    IF (Molecular < 0.0_DP) RETURN

    ! Exponents > 1 give exact zero and zero saturation/porosity slopes
    ! at their respective zero endpoints. Avoid D_b/S or D_b/phi.
    phiFactor = Porosity**PorPow
    satFactor = Saturation**SatPow
    Properties%Coefficient = Molecular*phiFactor*satFactor
    Properties%dCoefficient_dPorosity = Molecular*PorPow*Porosity**(PorPow-1.0_DP)*satFactor
    Properties%dCoefficient_dSaturation = Molecular*SatPow*phiFactor*Saturation**(SatPow-1.0_DP)
    Properties%dCoefficient_dMolecular = phiFactor*satFactor
    ierr = MultiphaseDiffusionOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateNormalDispersion(Porosity,Saturation,DarcyVelocity,Normal, &
                                           AlphaLong,AlphaTrans,Coefficient,dCoefficient_dq,ierr)
    REAL(DP), INTENT(IN) :: Porosity,Saturation,DarcyVelocity(3),Normal(3)
    REAL(DP), INTENT(IN) :: AlphaLong,AlphaTrans
    REAL(DP), INTENT(OUT) :: Coefficient,dCoefficient_dq(3)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: speed,cosine,deltaAlpha,unitVelocity(3)
    Coefficient = 0.0_DP
    dCoefficient_dq = 0.0_DP
    ierr = MultiphaseDiffusionInvalid
    IF (.NOT. ALL(IEEE_IS_FINITE([Porosity,Saturation,AlphaLong,AlphaTrans]))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(DarcyVelocity))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(Normal))) RETURN
    IF (Porosity < 0.0_DP .OR. Porosity > 1.0_DP) RETURN
    IF (Saturation < 0.0_DP .OR. Saturation > 1.0_DP) RETURN
    IF (AlphaLong < 0.0_DP .OR. AlphaTrans < 0.0_DP) RETURN
    IF (ABS(NORM2(Normal)-1.0_DP) > 1.0E-10_DP) RETURN
    ierr = MultiphaseDiffusionOK
    ! Hold phase existence fixed; do not create diffusion through a
    ! vanished phase from a nonzero incoming Darcy flux.
    IF (Porosity == 0.0_DP .OR. Saturation == 0.0_DP) RETURN
    speed = NORM2(DarcyVelocity)
    ! At stagnation choose the zero generalized slope.
    IF (speed == 0.0_DP) RETURN
    unitVelocity = DarcyVelocity/speed
    cosine = MAX(-1.0_DP,MIN(1.0_DP,DOT_PRODUCT(unitVelocity,Normal)))
    deltaAlpha = AlphaLong-AlphaTrans
    Coefficient = speed*(AlphaTrans+deltaAlpha*cosine**2)
    dCoefficient_dq = (AlphaTrans-deltaAlpha*cosine**2)*unitVelocity + &
                      2.0_DP*deltaAlpha*cosine*Normal
  END SUBROUTINE

  PURE SUBROUTINE ComputeDiffusionConductance(Geometry,BLeft,BRight,Face,ierr)
    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    REAL(DP), INTENT(IN) :: BLeft,BRight ! bulk coefficient times basis density
    TYPE(DiffusionFaceConductance), INTENT(OUT) :: Face
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: scale,resistance,ratioLeft,ratioRight
    Face = DiffusionFaceConductance()
    ierr = MultiphaseDiffusionInvalid
    IF (.NOT. ALL(IEEE_IS_FINITE([Geometry%Area,Geometry%LeftDistance, &
                                  Geometry%RightDistance,BLeft,BRight]))) RETURN
    IF (Geometry%Area < 0.0_DP .OR. Geometry%LeftDistance < 0.0_DP .OR. &
        Geometry%RightDistance < 0.0_DP) RETURN
    IF (Geometry%LeftDistance == 0.0_DP .AND. Geometry%RightDistance == 0.0_DP) RETURN
    IF (BLeft < 0.0_DP .OR. BRight < 0.0_DP) RETURN
    ierr = MultiphaseDiffusionOK
    IF (Geometry%Area == 0.0_DP) RETURN
    ! Closed half cell => no diffusion. Do not regularize it to an
    ! arbitrary positive floor. Choose zero derivatives on closed branch.
    IF (Geometry%LeftDistance > 0.0_DP .AND. BLeft == 0.0_DP) RETURN
    IF (Geometry%RightDistance > 0.0_DP .AND. BRight == 0.0_DP) RETURN

    ! scale the resistance to avoid 1/B overflow for tiny positive B.
    IF (Geometry%LeftDistance == 0.0_DP) THEN
      scale = BRight
    ELSE IF (Geometry%RightDistance == 0.0_DP) THEN
      scale = BLeft
    ELSE
      scale = MIN(BLeft,BRight)
    END IF
    ratioLeft = 0.0_DP
    ratioRight = 0.0_DP
    IF (Geometry%LeftDistance > 0.0_DP) ratioLeft = scale/BLeft
    IF (Geometry%RightDistance > 0.0_DP) ratioRight = scale/BRight
    resistance = Geometry%LeftDistance*ratioLeft + Geometry%RightDistance*ratioRight
    Face%Conductance = Geometry%Area*scale/resistance
    IF (Geometry%LeftDistance > 0.0_DP) Face%dConductance_dBLeft = &
         Geometry%Area*(Geometry%LeftDistance/resistance)*(ratioLeft/resistance)*ratioLeft
    IF (Geometry%RightDistance > 0.0_DP) Face%dConductance_dBRight = &
         Geometry%Area*(Geometry%RightDistance/resistance)*(ratioRight/resistance)*ratioRight
    Face%IsOpen = .TRUE.
  END SUBROUTINE

  PURE SUBROUTINE EvaluateDiffusiveRates(Face,Left,Right,Rates,ierr)
    TYPE(DiffusionFaceConductance), INTENT(IN) :: Face
    REAL(DP), INTENT(IN) :: Left(:),Right(:)
    REAL(DP), INTENT(OUT) :: Rates(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    Rates = 0.0_DP
    ierr = MultiphaseDiffusionInvalidSize
    IF (SIZE(Left) /= SIZE(Right) .OR. SIZE(Rates) /= SIZE(Left) .OR. SIZE(Left) == 0) RETURN
    ierr = MultiphaseDiffusionInvalid
    ! Signed chemical-component coordinates are valid, unlike molecular
    ! mole fractions. Normalize/validate gas y upstream in PhaseEquilibrium.
    IF (.NOT. ALL(IEEE_IS_FINITE(Left)) .OR. .NOT. ALL(IEEE_IS_FINITE(Right))) RETURN
    IF (.NOT. IEEE_IS_FINITE(Face%Conductance)) RETURN
    IF (Face%Conductance < 0.0_DP) RETURN
    IF (Face%IsOpen) Rates = Face%Conductance*(Left-Right)
    ierr = MultiphaseDiffusionOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateDiffusiveRatesDifferential(Face,Left,Right,dBLeft,dBRight, &
                                                    dLeft,dRight,dRates,ierr)
    TYPE(DiffusionFaceConductance), INTENT(IN) :: Face
    REAL(DP), INTENT(IN) :: Left(:),Right(:),dBLeft,dBRight,dLeft(:),dRight(:)
    REAL(DP), INTENT(OUT) :: dRates(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: dConductance
    ! Reuse state/shape checks, then apply product rule.
    CALL EvaluateDiffusiveRates(Face,Left,Right,dRates,ierr)
    IF (ierr /= MultiphaseDiffusionOK) RETURN
    dRates = 0.0_DP
    ierr = MultiphaseDiffusionInvalidSize
    IF (SIZE(dLeft) /= SIZE(Left) .OR. SIZE(dRight) /= SIZE(Right)) RETURN
    ierr = MultiphaseDiffusionInvalid
    IF (.NOT. ALL(IEEE_IS_FINITE(dLeft)) .OR. .NOT. ALL(IEEE_IS_FINITE(dRight))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE([dBLeft,dBRight,Face%dConductance_dBLeft, &
                                 Face%dConductance_dBRight]))) RETURN
    IF (Face%IsOpen) THEN
      dConductance = Face%dConductance_dBLeft*dBLeft + Face%dConductance_dBRight*dBRight
      dRates = dConductance*(Left-Right) + Face%Conductance*(dLeft-dRight)
    END IF
    ierr = MultiphaseDiffusionOK
  END SUBROUTINE

  PURE SUBROUTINE MapSpeciesDiffusiveRates(SpeciesRates,Stoichiometry,ComponentRates,ierr)
    REAL(DP), INTENT(IN) :: SpeciesRates(:),Stoichiometry(:,:)
    ! Stoichiometry(species,component), as for legacy mugas(j,i).
    ! Also valid for derivatives at fixed chemical basis (same mapping).
    REAL(DP), INTENT(OUT) :: ComponentRates(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    ComponentRates = 0.0_DP
    ierr = MultiphaseDiffusionInvalidSize
    IF (SIZE(Stoichiometry,1) /= SIZE(SpeciesRates)) RETURN
    IF (SIZE(Stoichiometry,2) /= SIZE(ComponentRates)) RETURN
    IF (SIZE(SpeciesRates) == 0 .OR. SIZE(ComponentRates) == 0) RETURN
    ierr = MultiphaseDiffusionInvalid
    IF (.NOT. ALL(IEEE_IS_FINITE(SpeciesRates)) .OR. .NOT. ALL(IEEE_IS_FINITE(Stoichiometry))) RETURN
    ComponentRates = MATMUL(SpeciesRates,Stoichiometry)
    ierr = MultiphaseDiffusionOK
  END SUBROUTINE

END MODULE MultiphaseDiffusion
