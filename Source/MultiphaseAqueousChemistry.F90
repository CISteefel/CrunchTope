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

MODULE MultiphaseAqueousChemistry

  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Adapter for the proposed NEW molality-based multiphase solver.
  ! Does not change any legacy array, routine or single-phase solve.
  !
  ! Ordinary aqueous chemical unknowns remain ln(m_i), i /= ikh2o.
  ! Free solvent H2O is defined on the basis of 1 kg of solvent water:
  !     m_water = 1000 / wtaq(ikh2o)  (wtaq in g/mol).
  ! For wtaq = 18.01528, this is the legacy 55.50843506 mol/kg water.
  ! The solver should set sp10(ikh2o) and sp(ikh2o) consistently and
  ! REPLACE its independent Newton column with liquid pressure, keeping
  ! the full H2O chemical component conservation row. Add S_g and its
  ! phase constraint. Existing ln(a_water) and ln(I) closures remain.
  !
  ! FIXING the free-solvent molality does NOT fix water inventory.
  ! Physical water per bulk volume = phi*S_w*rho_w*xgram [kg/m3 bulk].
  ! Here rho_w denotes solution density, not pure-water density.
  ! The water chemical COMPONENT also contains signed secondary-species
  ! stoichiometric contributions and, in the coupled residual, gas,
  ! sorbed/reacted contributions as appropriate.
  !
  ! The supplied water molality must equal the solvent normalization
  ! (within numerical tolerance). No H2Oreacted multiplier is used.
  ! Water mineral/kinetic consumption belongs in the component balance.
  !
  ! All real molecular species weights must be g/mol; zero mass for
  ! bookkeeping tracers is permitted. Review database weights. Do not
  ! estimate solute mass by adding signed chemical-component molalities
  ! or by counting molecular and component masses simultaneously.
  !
  ! Compute xgram from ALL actual dissolved solutes, not a mean salt:
  !   L = SUM_{j /= water}(0.001*wtaq_j*m_j) [kg solute/kg water]
  !   xgram = 1/(1+L) [kg water/kg solution]
  !   W = rho_solution*xgram [kg water/m3 solution]
  !   T_i^w = W*(m_i + SUM_j muaq(j,i)*m_{ncomp+j}) [mol/m3 solution]
  ! Apply W to ALL components, including the special H2O row.
  ! Porosity and saturation are applied LATER by MultiphaseResidual.
  !
  ! For aqueous diffusion, exclude free solvent water in the solvent
  ! reference frame but retain ALL stoichiometric solute contributions
  ! to the water component. The full component totals are advected.
  !
  ! Derivatives receive existing species derivatives (deriv_conc);
  ! fjac(variable,component) can optionally be reused for the non-water
  ! rows. Reconstruct the WATER row because the current legacy fjac
  ! omits secondary contributions to it. Include the derivative of
  ! xgram and of solution density. Fixed molecular masses and basis.
  ! No pressure-dependent thermochemical equilibrium model is added here.

  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousChemistryOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousChemistryInvalidSize=1
  INTEGER(I4B), PARAMETER, PUBLIC :: AqueousChemistryInvalidState=2
  REAL(DP), PARAMETER :: GramToKg=0.001_DP, WaterTolerance=1.0E-9_DP

  TYPE, PUBLIC :: AqueousComponentProperties
    REAL(DP) :: WaterMolality=0.0_DP
    REAL(DP) :: SoluteMassKgPerKgWater=0.0_DP
    REAL(DP) :: WaterMassFraction=0.0_DP
    REAL(DP) :: SolutionDensity=0.0_DP
    REAL(DP) :: WaterMassPerLiquidM3=0.0_DP
  END TYPE

  TYPE, PUBLIC :: AqueousComponentDifferential
    REAL(DP) :: dSoluteMassKgPerKgWater=0.0_DP
    REAL(DP) :: dWaterMassFraction=0.0_DP
    REAL(DP) :: dWaterMassPerLiquidM3=0.0_DP
  END TYPE

  ! Prepared once for a cell Jacobian, not saved across Newton states.
  ! Private fields prevent callers from bypassing validation of the
  ! static stoichiometry and molecular weights.
  TYPE, PUBLIC :: AqueousDerivativeData
    PRIVATE
    INTEGER(I4B) :: WaterIndex=0
    REAL(DP), ALLOCATABLE :: StoichT(:,:),MassWeights(:)
  END TYPE

  PUBLIC :: PrepareAqueousDerivativeData, EvaluateAqueousComponentsDifferentialPrepared
  PUBLIC :: EvaluateWaterReferenceMolality
  PUBLIC :: EvaluateAqueousComponents
  PUBLIC :: EvaluateAqueousComponentsDifferential

CONTAINS

  PURE SUBROUTINE EvaluateWaterReferenceMolality(WaterWeightGramMol,WaterMolality,ierr)
    REAL(DP), INTENT(IN) :: WaterWeightGramMol
    REAL(DP), INTENT(OUT) :: WaterMolality
    INTEGER(I4B), INTENT(OUT) :: ierr

    WaterMolality=0.0_DP
    ierr=AqueousChemistryInvalidState
    IF (.NOT. IEEE_IS_FINITE(WaterWeightGramMol)) RETURN
    IF (WaterWeightGramMol <= 0.0_DP) RETURN
    WaterMolality=1000.0_DP/WaterWeightGramMol
    ierr=AqueousChemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateAqueousComponents(WaterIndex,SpeciesMolality,SpeciesWeightGramMol, &
       SecondaryStoich,SolutionDensity,Properties,ComponentMolality,DiffusingComponentMolality, &
       ComponentMolM3,ierr)

    ! SpeciesMolality ordered exactly as sp10(1:ncomp+nspec,...).
    ! SecondaryStoich is muaq(1:nspec,1:ncomp). WaterIndex is ikh2o.
    ! Use actual aqueous species only, not gas/sorbed/surface species.
    ! ComponentMolality includes free water plus signed stoichiometry.
    ! DiffusingComponentMolality excludes ONLY the primary solvent.
    INTEGER(I4B), INTENT(IN) :: WaterIndex
    REAL(DP), INTENT(IN) :: SpeciesMolality(:),SpeciesWeightGramMol(:),SecondaryStoich(:,:),SolutionDensity
    TYPE(AqueousComponentProperties), INTENT(OUT) :: Properties
    REAL(DP), INTENT(OUT) :: ComponentMolality(:),DiffusingComponentMolality(:),ComponentMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: ncomp,nspec,j
    REAL(DP) :: massSolute,solventMolality

    Properties=AqueousComponentProperties()
    ComponentMolality=0.0_DP
    DiffusingComponentMolality=0.0_DP
    ComponentMolM3=0.0_DP
    ncomp=SIZE(ComponentMolality)
    nspec=SIZE(SecondaryStoich,1)
    ierr=AqueousChemistryInvalidSize
    IF (ncomp==0 .OR. SIZE(SecondaryStoich,2)/=ncomp) RETURN
    IF (SIZE(SpeciesMolality)/=ncomp+nspec .OR. SIZE(SpeciesWeightGramMol)/=ncomp+nspec) RETURN
    IF (SIZE(DiffusingComponentMolality)/=ncomp .OR. SIZE(ComponentMolM3)/=ncomp) RETURN
    IF (WaterIndex<1 .OR. WaterIndex>ncomp) RETURN
    ierr=AqueousChemistryInvalidState
    IF (.NOT. IEEE_IS_FINITE(SolutionDensity)) RETURN
    IF (SolutionDensity<=0.0_DP) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(SpeciesMolality))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(SpeciesWeightGramMol))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(SecondaryStoich))) RETURN
    IF (ANY(SpeciesMolality<0.0_DP) .OR. ANY(SpeciesWeightGramMol<0.0_DP)) RETURN
    IF (SpeciesWeightGramMol(WaterIndex)<=0.0_DP) RETURN

    CALL EvaluateWaterReferenceMolality(SpeciesWeightGramMol(WaterIndex),solventMolality,ierr)
    IF (ierr/=AqueousChemistryOK) RETURN
    ierr=AqueousChemistryInvalidState
    IF (ABS(SpeciesMolality(WaterIndex)-solventMolality)>WaterTolerance*solventMolality) RETURN

    massSolute=0.0_DP
    DO j=1,ncomp+nspec
      IF (j==WaterIndex) CYCLE
      massSolute=massSolute+GramToKg*SpeciesWeightGramMol(j)*SpeciesMolality(j)
    END DO
    Properties%WaterMolality=solventMolality
    Properties%SoluteMassKgPerKgWater=massSolute
    Properties%WaterMassFraction=1.0_DP/(1.0_DP+massSolute)
    Properties%SolutionDensity=SolutionDensity
    Properties%WaterMassPerLiquidM3=SolutionDensity*Properties%WaterMassFraction

    DiffusingComponentMolality=SpeciesMolality(1:ncomp)
    DiffusingComponentMolality(WaterIndex)=0.0_DP
    DO j=1,nspec
      DiffusingComponentMolality=DiffusingComponentMolality+SecondaryStoich(j,:)*SpeciesMolality(ncomp+j)
    END DO
    ComponentMolality=DiffusingComponentMolality
    ComponentMolality(WaterIndex)=ComponentMolality(WaterIndex)+solventMolality
    ComponentMolM3=Properties%WaterMassPerLiquidM3*ComponentMolality
    ierr=AqueousChemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateAqueousComponentsDifferential(WaterIndex,Properties,ComponentMolality, &
       SpeciesWeightGramMol,SecondaryStoich,dSpeciesMolality,dSolutionDensity,Differential, &
       dComponentMolality,dComponentMolM3,ierr,LegacyComponentDifferential)

    ! All derivatives are in ONE Newton direction.
    ! dSpeciesMolality(ikh2o) MUST be zero, even at nonzero pressure
    ! perturbation. This is not the old deriv_conc(ikh2o,ikh2o)=1.
    ! Other entries can follow deriv_conc(:,column,jx,jy,jz).
    ! Set dSolutionDensity consistently with the property law, including
    ! any composition dependence and the pressure/temperature terms.
    !
    ! Optional LegacyComponentDifferential = fjac(column,1:ncomp,...)
    ! if known to be current and valid for this direction. Keep the
    ! non-water rows; reconstruct the H2O row regardless. For a new
    ! pressure or temperature direction omit this optional argument.
    ! Differential of the diffusion coordinate equals
    ! dComponentMolality (free-water molality is constant).
    INTEGER(I4B), INTENT(IN) :: WaterIndex
    TYPE(AqueousComponentProperties), INTENT(IN) :: Properties
    REAL(DP), INTENT(IN) :: ComponentMolality(:),SpeciesWeightGramMol(:),SecondaryStoich(:,:)
    REAL(DP), INTENT(IN) :: dSpeciesMolality(:),dSolutionDensity
    TYPE(AqueousComponentDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dComponentMolality(:),dComponentMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), OPTIONAL, INTENT(IN) :: LegacyComponentDifferential(:)
    INTEGER :: ncomp,nspec,j
    REAL(DP) :: dMassSolute

    Differential=AqueousComponentDifferential()
    dComponentMolality=0.0_DP
    dComponentMolM3=0.0_DP
    ncomp=SIZE(ComponentMolality)
    nspec=SIZE(SecondaryStoich,1)
    ierr=AqueousChemistryInvalidSize
    IF (ncomp==0 .OR. SIZE(SecondaryStoich,2)/=ncomp) RETURN
    IF (SIZE(dSpeciesMolality)/=ncomp+nspec .OR. SIZE(SpeciesWeightGramMol)/=ncomp+nspec) RETURN
    IF (SIZE(dComponentMolality)/=ncomp .OR. SIZE(dComponentMolM3)/=ncomp) RETURN
    IF (WaterIndex<1 .OR. WaterIndex>ncomp) RETURN
    IF (PRESENT(LegacyComponentDifferential)) THEN
      IF (SIZE(LegacyComponentDifferential)/=ncomp) RETURN
    END IF

    ierr=AqueousChemistryInvalidState
    IF (.NOT. ALL(IEEE_IS_FINITE(ComponentMolality))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(SpeciesWeightGramMol))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(SecondaryStoich))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE(dSpeciesMolality))) RETURN
    IF (.NOT. ALL(IEEE_IS_FINITE([Properties%WaterMassFraction,Properties%SolutionDensity, &
        Properties%WaterMassPerLiquidM3,dSolutionDensity]))) RETURN
    IF (ANY(SpeciesWeightGramMol<0.0_DP)) RETURN
    IF (SpeciesWeightGramMol(WaterIndex)<=0.0_DP) RETURN
    IF (Properties%WaterMassFraction<=0.0_DP .OR. Properties%WaterMassFraction>1.0_DP) RETURN
    IF (Properties%SolutionDensity<=0.0_DP .OR. Properties%WaterMassPerLiquidM3<=0.0_DP) RETURN
    IF (dSpeciesMolality(WaterIndex)/=0.0_DP) RETURN

    dMassSolute=0.0_DP
    DO j=1,ncomp+nspec
      IF (j==WaterIndex) CYCLE
      dMassSolute=dMassSolute+GramToKg*SpeciesWeightGramMol(j)*dSpeciesMolality(j)
    END DO
    Differential%dSoluteMassKgPerKgWater=dMassSolute
    Differential%dWaterMassFraction=-Properties%WaterMassFraction**2*dMassSolute
    Differential%dWaterMassPerLiquidM3=Properties%WaterMassFraction*dSolutionDensity+ &
         Properties%SolutionDensity*Differential%dWaterMassFraction

    IF (PRESENT(LegacyComponentDifferential)) THEN
      IF (.NOT. ALL(IEEE_IS_FINITE(LegacyComponentDifferential))) RETURN
      dComponentMolality=LegacyComponentDifferential
      dComponentMolality(WaterIndex)=0.0_DP
      DO j=1,nspec
        dComponentMolality(WaterIndex)=dComponentMolality(WaterIndex)+ &
             SecondaryStoich(j,WaterIndex)*dSpeciesMolality(ncomp+j)
      END DO
    ELSE
      dComponentMolality=dSpeciesMolality(1:ncomp)
      DO j=1,nspec
        dComponentMolality=dComponentMolality+SecondaryStoich(j,:)*dSpeciesMolality(ncomp+j)
      END DO
    END IF
    dComponentMolM3=Properties%WaterMassPerLiquidM3*dComponentMolality+ &
         Differential%dWaterMassPerLiquidM3*ComponentMolality
    ierr=AqueousChemistryOK
  END SUBROUTINE

  PURE SUBROUTINE PrepareAqueousDerivativeData(WaterIndex,SpeciesWeightGramMol,SecondaryStoich,Prepared,ierr)
    INTEGER(I4B), INTENT(IN) :: WaterIndex
    REAL(DP), INTENT(IN) :: SpeciesWeightGramMol(:),SecondaryStoich(:,:)
    TYPE(AqueousDerivativeData), INTENT(OUT) :: Prepared
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ns,allocError
    nc=SIZE(SecondaryStoich,2)
    ns=SIZE(SecondaryStoich,1)
    ierr=AqueousChemistryInvalidSize
    IF (nc<1 .OR. WaterIndex<1 .OR. WaterIndex>nc) RETURN
    IF (SIZE(SpeciesWeightGramMol)/=nc+ns) RETURN
    ierr=AqueousChemistryInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(SpeciesWeightGramMol))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(SecondaryStoich))) RETURN
    IF (ANY(SpeciesWeightGramMol<0.0_DP) .OR. SpeciesWeightGramMol(WaterIndex)<=0.0_DP) RETURN
    ALLOCATE(Prepared%StoichT(nc,ns),Prepared%MassWeights(nc+ns),STAT=allocError)
    IF (allocError/=0) RETURN
    Prepared%StoichT=TRANSPOSE(SecondaryStoich)
    Prepared%MassWeights=GramToKg*SpeciesWeightGramMol
    Prepared%WaterIndex=WaterIndex
    ierr=AqueousChemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateAqueousComponentsDifferentialPrepared(Prepared,Properties,ComponentMolality, &
       dSpeciesMolality,dSolutionDensity,Differential,dComponentMolality,dComponentMolM3,ierr)
    TYPE(AqueousDerivativeData), INTENT(IN) :: Prepared
    TYPE(AqueousComponentProperties), INTENT(IN) :: Properties
    REAL(DP), INTENT(IN) :: ComponentMolality(:),dSpeciesMolality(:),dSolutionDensity
    TYPE(AqueousComponentDifferential), INTENT(OUT) :: Differential
    REAL(DP), INTENT(OUT) :: dComponentMolality(:),dComponentMolM3(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ns,j,k,iw
    REAL(DP) :: dMassSolute,dm

    Differential=AqueousComponentDifferential()
    dComponentMolality=0.0_DP
    dComponentMolM3=0.0_DP
    ierr=AqueousChemistryInvalidSize
    IF (.NOT.ALLOCATED(Prepared%StoichT) .OR. .NOT.ALLOCATED(Prepared%MassWeights)) RETURN
    nc=SIZE(Prepared%StoichT,1)
    ns=SIZE(Prepared%StoichT,2)
    iw=Prepared%WaterIndex
    IF (iw<1 .OR. iw>nc) RETURN
    IF (SIZE(ComponentMolality)/=nc .OR. SIZE(dSpeciesMolality)/=nc+ns) RETURN
    IF (SIZE(dComponentMolality)/=nc .OR. SIZE(dComponentMolM3)/=nc) RETURN
    ! Retain all current-state checks. Only static data were checked
    ! and prepared outside the direction loop.
    ierr=AqueousChemistryInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(ComponentMolality))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dSpeciesMolality))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([Properties%WaterMassFraction,Properties%SolutionDensity, &
        Properties%WaterMassPerLiquidM3,dSolutionDensity]))) RETURN
    IF (Properties%WaterMassFraction<=0.0_DP .OR. Properties%WaterMassFraction>1.0_DP) RETURN
    IF (Properties%SolutionDensity<=0.0_DP .OR. Properties%WaterMassPerLiquidM3<=0.0_DP) RETURN
    IF (dSpeciesMolality(iw)/=0.0_DP) RETURN

    ! Retain sequential accumulation of solute mass, including the
    ! original weighting and free-solvent exclusion.
    dMassSolute=0.0_DP
    DO j=1,nc+ns
      IF (j==iw) CYCLE
      dMassSolute=dMassSolute+Prepared%MassWeights(j)*dSpeciesMolality(j)
    END DO
    Differential%dSoluteMassKgPerKgWater=dMassSolute
    Differential%dWaterMassFraction=-Properties%WaterMassFraction**2*dMassSolute
    Differential%dWaterMassPerLiquidM3=Properties%WaterMassFraction*dSolutionDensity+ &
         Properties%SolutionDensity*Differential%dWaterMassFraction

    ! Contiguous components; the signed secondary contributions to
    ! EACH component remain in their original accumulation order.
    dComponentMolality=dSpeciesMolality(1:nc)
    DO k=1,ns
      dm=dSpeciesMolality(nc+k)
      !$OMP SIMD
      DO j=1,nc
        dComponentMolality(j)=dComponentMolality(j)+Prepared%StoichT(j,k)*dm
      END DO
      !$OMP END SIMD
    END DO
    dComponentMolM3=Properties%WaterMassPerLiquidM3*dComponentMolality+ &
         Differential%dWaterMassPerLiquidM3*ComponentMolality
    IF (.NOT.ALL(IEEE_IS_FINITE([Differential%dSoluteMassKgPerKgWater, &
        Differential%dWaterMassFraction,Differential%dWaterMassPerLiquidM3]))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dComponentMolality))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dComponentMolM3))) RETURN
    ierr=AqueousChemistryOK
  END SUBROUTINE

END MODULE MultiphaseAqueousChemistry
