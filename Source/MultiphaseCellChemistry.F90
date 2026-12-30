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

MODULE MultiphaseCellChemistry

  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseThermochemistry
  USE MultiphaseAqueousChemistry
  USE CapillaryProperties, ONLY: CapillaryParameterSet,EvaluateCapillaryProperties,CapillaryOK
  USE GasMixtureEOS, ONLY: GasEOSIdeal,GasEOSPengRobinson,GasPRParameters
  USE PhaseEquilibrium, ONLY: PhaseEquilibriumResult,PhaseEquilibriumDifferential, &
       EvaluatePhaseEquilibrium,EvaluatePhaseEquilibriumDifferential,PhaseEquilibriumOK
  USE FluidProperties
  USE ThermalProperties
  USE MultiphaseResidual, ONLY: EvaluateComponentInventory,MultiphaseResidualOK
  USE MultiphaseJacobian, ONLY: JacobianCellState,JacobianCellDirection, &
       InitializeJacobianDirection,MultiphaseJacobianOK
  USE MultiphaseThermalJacobian, ONLY: MultiphaseThermalLayout,InitializeMultiphaseThermalLayout,ThermalJacobianOK
  USE EnergyBalance, ONLY: EnergyCellState,EnergyCellDirection,EvaluateEnergyInventory,EnergyBalanceOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! First integrated constitutive evaluation of ONE cell. No legacy
  ! global state, PETSc calls or updates of accepted time-level arrays.
  !
  ! X ordering (no exchange, surface or electrical potential yet):
  !   1:ncomp  = original primary ln(m_i), EXCEPT ikh2o = absolute Pw [Pa]
  !   ncomp+1  = ln(I)
  !   ncomp+2  = ln(a_w)
  !   ncomp+3  = S_g
  !   ncomp+4  = T [K]
  ! Same ordering as MultiphaseThermalLayout; H2O row stays conservation.
  ! No dependent species Newton unknowns and no separate speciation solve.
  !
  ! Data use legacy muaq, mugas, wtaq, chg, azero, bdotparameter, as1
  ! and raw database log10 K; caller builds the explicit arrays.
  ! Caller supplies a water-activity solute mask reproducing the current
  ! AssembleGlobal H2O/HHO prefix test. Only ONE physical solvent is
  ! supported; isotope/HHO chemistry needs its own mapping.
  ! SaltWeight is an explicit nonnegative molecular-species coordinate
  ! for reference liquid properties, not a sum of signed component totals.
  !
  ! This stage assumes fixed material porosity, rock properties, normal
  ! permeability, diffusivities and dispersion. Optional PR gas. No rate
  ! or solid-inventory evaluation yet; direction%dTransfer, dStored,
  ! dExternal and dReactionHeatDensity are initialized to zero for the
  ! nonreacting test. The later reaction adapter fills them explicitly.
  ! Do not use as a complete reactive solver until that adapter is wired.
  ! Reference thermal/flow laws and database fits need physical calibration.
  ! All SI phase and bulk units match the already-tested kernels.
  ! The default path returns a fresh result. The assembly workspace can
  ! retain allocated storage for repeated evaluations of the same dimensions.

  INTEGER(I4B), PARAMETER, PUBLIC :: CellChemistryOK=0,CellChemistryInvalidInput=1
  INTEGER(I4B), PARAMETER, PUBLIC :: CellChemistryAllocationFailure=2,CellChemistryKernelFailure=3
  REAL(DP), PARAMETER, PUBLIC :: LegacyWaterActivityCoefficient=0.017_DP

  TYPE, PUBLIC :: CellChemistryData
    INTEGER(I4B) :: WaterIndex=0,ActivityModel=ActivityUnity
    ! Exact gas row for H2O(g), zero keeps the legacy database active.
    INTEGER(I4B) :: IAPWSWaterGas=0
    INTEGER(I4B) :: GasEOSModel=GasEOSIdeal
    TYPE(GasPRParameters) :: GasPR
    LOGICAL :: UseEquilibriumFit=.FALSE.,UseDHFit=.FALSE.
    REAL(DP) :: DHConstant(3)=0.0_DP,DHFit(3,5)=0.0_DP
    ! For a genuinely all-neutral species set, retain log-I row and
    ! constrain it to this explicitly supplied small positive reference.
    ! For charged chemistry, no floor is imposed on the calculated I.
    REAL(DP) :: NeutralIonicStrength=1.0E-30_DP
    REAL(DP) :: WaterActivityCoefficient=LegacyWaterActivityCoefficient
    REAL(DP), ALLOCATABLE :: AqStoich(:,:),GasStoich(:,:)
    REAL(DP), ALLOCATABLE :: AqLog10K(:),GasLog10K(:),AqFit(:,:),GasFit(:,:)
    REAL(DP), ALLOCATABLE :: SpeciesWeight(:),Charge(:),IonSize(:),SpeciesBdot(:),SaltWeight(:)
    LOGICAL, ALLOCATABLE :: WaterSoluteMask(:)
    REAL(DP), ALLOCATABLE :: GasMW(:),GasViscosityRef(:),GasViscosityExponent(:)
    REAL(DP), ALLOCATABLE :: GasEnthalpyRef(:),GasCp(:),GasConductivity(:)
    REAL(DP) :: GasReferenceTemperature=298.15_DP
    REAL(DP) :: Porosity=0.0_DP,NormalPermeability=0.0_DP
    REAL(DP) :: MolecularLiquid=0.0_DP,MolecularGas=0.0_DP
    REAL(DP) :: DispersionLiquid=0.0_DP,DispersionGas=0.0_DP
    INTEGER(I4B) :: ConductivityModel=ThermalMixGeometric
    TYPE(CapillaryParameterSet) :: Capillary
    TYPE(LiquidReferenceState) :: LiquidFlow
    TYPE(LiquidThermalReference) :: LiquidThermal
    TYPE(RockThermalReference) :: RockThermal
  END TYPE

  TYPE, PUBLIC :: ChemicalClosureState
    REAL(DP) :: CalculatedIonicStrength=0.0_DP,CalculatedWaterActivity=0.0_DP
    REAL(DP) :: Residual(2)=0.0_DP
    LOGICAL :: AllNeutral=.FALSE.
  END TYPE

  TYPE, PUBLIC :: CellChemistryResult
    LOGICAL :: Ready=.FALSE.,ChemicalReady=.FALSE.
    CHARACTER(48) :: FailedKernel=''
    INTEGER(I4B) :: KernelError=0
    TYPE(MultiphaseThermalLayout) :: Layout
    TYPE(JacobianCellState) :: Flow
    TYPE(EnergyCellState) :: Energy
    TYPE(JacobianCellDirection), ALLOCATABLE :: Direction(:)
    TYPE(EnergyCellDirection), ALLOCATABLE :: EnergyDirection(:)
    TYPE(AqueousComponentProperties) :: Aqueous
    TYPE(PhaseEquilibriumResult) :: Phase
    TYPE(ChemicalClosureState) :: Closure
    REAL(DP) :: CapillaryPressurePa=0.0_DP,SaltMolality=0.0_DP,EnergyDensity=0.0_DP
    REAL(DP), ALLOCATABLE :: LnAqK(:),dLnAqKdT(:),LnGasK(:),dLnGasKdT(:)
    REAL(DP) :: dLnWaterGasKdP=0.0_DP
    REAL(DP), ALLOCATABLE :: LnPrimaryActivity(:),LnGamma(:),LnSpecies(:),SpeciesMolality(:)
    REAL(DP), ALLOCATABLE :: ComponentMolality(:),LnEquilibriumFugacity(:),EOSFugacityPa(:),GasSpeciesMolM3(:)
    REAL(DP), ALLOCATABLE :: MobileInventory(:)
    ! First index species/component, second index actual Newton column.
    ! Retain these for the later mineral and aqueous-kinetic adapter.
    REAL(DP), ALLOCATABLE :: dLnPrimaryActivity(:,:),dLnGamma(:,:),dLnSpecies(:,:),dSpeciesMolality(:,:)
    REAL(DP), ALLOCATABLE :: dComponentMolality(:,:)
  END TYPE

  PUBLIC :: EvaluateChemicalClosures,EvaluateChemicalClosureDifferential
  PUBLIC :: EvaluateCellChemistry,CompatibleGasEOS,ValidGasEOS

CONTAINS

  PURE SUBROUTINE EvaluateChemicalClosures(SpeciesMolality,Charge,WaterSoluteMask, &
       LnI,LnAw,WaterCoefficient,NeutralI,Closure,ierr)
    REAL(DP), INTENT(IN) :: SpeciesMolality(:),Charge(:),LnI,LnAw,WaterCoefficient,NeutralI
    LOGICAL, INTENT(IN) :: WaterSoluteMask(:)
    TYPE(ChemicalClosureState), INTENT(OUT) :: Closure
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n
    Closure=ChemicalClosureState()
    ierr=CellChemistryInvalidInput
    n=SIZE(SpeciesMolality)
    IF (n==0 .OR. SIZE(Charge)/=n .OR. SIZE(WaterSoluteMask)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(SpeciesMolality)) .OR. .NOT.ALL(IEEE_IS_FINITE(Charge)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE([LnI,LnAw,WaterCoefficient,NeutralI]))) RETURN
    IF (ANY(SpeciesMolality<0.0_DP) .OR. WaterCoefficient<0.0_DP .OR. NeutralI<=0.0_DP) RETURN
    Closure%AllNeutral=ALL(Charge==0.0_DP)
    Closure%CalculatedIonicStrength=0.5_DP*DOT_PRODUCT(Charge**2,SpeciesMolality)
    IF (Closure%AllNeutral) THEN
      Closure%Residual(1)=LOG(NeutralI)-LnI
    ELSE
      IF (Closure%CalculatedIonicStrength<=0.0_DP) RETURN
      Closure%Residual(1)=LOG(Closure%CalculatedIonicStrength)-LnI
    END IF
    Closure%CalculatedWaterActivity=1.0_DP-WaterCoefficient*SUM(SpeciesMolality,MASK=WaterSoluteMask)
    ! A nonphysical water-activity trial is rejected, not STOPped or
    ! silently clipped. The coupled Newton line search can backtrack.
    IF (Closure%CalculatedWaterActivity<=0.0_DP) RETURN
    Closure%Residual(2)=LOG(Closure%CalculatedWaterActivity)-LnAw
    IF (.NOT.ALL(IEEE_IS_FINITE(Closure%Residual))) RETURN
    ierr=CellChemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateChemicalClosureDifferential(Closure,dSpeciesMolality,Charge,WaterSoluteMask, &
       dLnI,dLnAw,WaterCoefficient,dResidual,ierr,UseSIMD)
    TYPE(ChemicalClosureState), INTENT(IN) :: Closure
    REAL(DP), INTENT(IN) :: dSpeciesMolality(:),Charge(:),dLnI,dLnAw,WaterCoefficient
    LOGICAL, INTENT(IN) :: WaterSoluteMask(:)
    REAL(DP), INTENT(OUT) :: dResidual(2)
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: UseSIMD
    LOGICAL :: simd
    INTEGER :: n
    dResidual=0.0_DP
    ierr=CellChemistryInvalidInput
    n=SIZE(dSpeciesMolality)
    IF (n==0 .OR. SIZE(Charge)/=n .OR. SIZE(WaterSoluteMask)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dSpeciesMolality)) .OR. .NOT.ALL(IEEE_IS_FINITE(Charge)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE([dLnI,dLnAw,WaterCoefficient,Closure%CalculatedWaterActivity, &
                          Closure%CalculatedIonicStrength]))) RETURN
    IF (Closure%CalculatedWaterActivity<=0.0_DP .OR. WaterCoefficient<0.0_DP) RETURN
    IF (Closure%AllNeutral .NEQV. ALL(Charge==0.0_DP)) RETURN
    ! The public entry point retains all input validation and the
    ! original reduction order by default (also the reference path).
    simd=.FALSE.
    IF (PRESENT(UseSIMD)) simd=UseSIMD
    CALL ChemicalClosureDifferentialKernel(Closure,dSpeciesMolality,Charge,WaterSoluteMask, &
        dLnI,dLnAw,WaterCoefficient,dResidual,ierr,simd)
  END SUBROUTINE

  PURE SUBROUTINE ChemicalClosureDifferentialKernel(Closure,dSpeciesMolality,Charge,WaterSoluteMask, &
       dLnI,dLnAw,WaterCoefficient,dResidual,ierr,UseSIMD)
    ! Private hot path. The cell evaluator has already validated the
    ! closure, species/charge/mask dimensions and finite species directions.
    ! No fast-math assumptions; retain the neutral branch and reject
    ! nonfinite outputs, including overflow in the derivative reduction.
    TYPE(ChemicalClosureState), INTENT(IN) :: Closure
    REAL(DP), INTENT(IN) :: dSpeciesMolality(:),Charge(:),dLnI,dLnAw,WaterCoefficient
    LOGICAL, INTENT(IN) :: WaterSoluteMask(:),UseSIMD
    REAL(DP), INTENT(OUT) :: dResidual(2)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: sumI,sumAw
    INTEGER :: k
    ierr=CellChemistryInvalidInput
    dResidual=0.0_DP
    dResidual(1)=-dLnI
    IF (.NOT.Closure%AllNeutral) THEN
      IF (Closure%CalculatedIonicStrength<=0.0_DP) RETURN
    END IF
    IF (UseSIMD) THEN
      sumI=0.0_DP
      sumAw=0.0_DP
      IF (Closure%AllNeutral) THEN
        !$OMP SIMD REDUCTION(+:sumAw)
        DO k=1,SIZE(dSpeciesMolality)
          sumAw=sumAw+MERGE(dSpeciesMolality(k),0.0_DP,WaterSoluteMask(k))
        END DO
        !$OMP END SIMD
      ELSE
        ! One traversal of the contiguous species direction, with
        ! independent reductions for the two closure equations.
        !$OMP SIMD REDUCTION(+:sumI,sumAw)
        DO k=1,SIZE(dSpeciesMolality)
          sumI=sumI+(Charge(k)**2)*dSpeciesMolality(k)
          sumAw=sumAw+MERGE(dSpeciesMolality(k),0.0_DP,WaterSoluteMask(k))
        END DO
        !$OMP END SIMD
        dResidual(1)=0.5_DP*sumI/Closure%CalculatedIonicStrength-dLnI
      END IF
      dResidual(2)=-WaterCoefficient*sumAw/Closure%CalculatedWaterActivity-dLnAw
    ELSE
      IF (.NOT.Closure%AllNeutral) THEN
        dResidual(1)=0.5_DP*DOT_PRODUCT(Charge**2,dSpeciesMolality)/Closure%CalculatedIonicStrength-dLnI
      END IF
      ! Reference: identical mask to residual AND all derivatives, including T.
      dResidual(2)=-WaterCoefficient*SUM(dSpeciesMolality,MASK=WaterSoluteMask)/ &
          Closure%CalculatedWaterActivity-dLnAw
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE(dResidual))) RETURN
    ierr=CellChemistryOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidGasEOS(A) RESULT(ok)
    TYPE(CellChemistryData), INTENT(IN) :: A
    INTEGER :: ng,i
    ok=.FALSE.
    IF (A%GasEOSModel==GasEOSIdeal) THEN
      ok=.TRUE.
      RETURN
    END IF
    IF (A%GasEOSModel/=GasEOSPengRobinson .OR. .NOT.ALLOCATED(A%GasStoich)) RETURN
    ng=SIZE(A%GasStoich,1)
    IF (ng<1) RETURN
    ASSOCIATE(p=>A%GasPR)
      IF (.NOT.ALLOCATED(p%CriticalTemperatureK) .OR. .NOT.ALLOCATED(p%CriticalPressurePa) .OR. &
          .NOT.ALLOCATED(p%AcentricFactor)) RETURN
      IF (SIZE(p%CriticalTemperatureK)/=ng .OR. SIZE(p%CriticalPressurePa)/=ng .OR. SIZE(p%AcentricFactor)/=ng) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(p%CriticalTemperatureK)) .OR. .NOT.ALL(IEEE_IS_FINITE(p%CriticalPressurePa)) .OR. &
          .NOT.ALL(IEEE_IS_FINITE(p%AcentricFactor))) RETURN
      IF (ANY(p%CriticalTemperatureK<1.0_DP) .OR. ANY(p%CriticalTemperatureK>3000.0_DP) .OR. &
          ANY(p%CriticalPressurePa<1.0E4_DP) .OR. ANY(p%CriticalPressurePa>1.0E9_DP) .OR. &
          ANY(ABS(p%AcentricFactor)>2.0_DP)) RETURN
      IF (ALLOCATED(p%BinaryInteraction)) THEN
        IF (ANY(SHAPE(p%BinaryInteraction)/=[ng,ng])) RETURN
        IF (.NOT.ALL(IEEE_IS_FINITE(p%BinaryInteraction))) RETURN
        IF (ANY(p%BinaryInteraction/=TRANSPOSE(p%BinaryInteraction))) RETURN
        IF (ANY(p%BinaryInteraction>1.0_DP) .OR. ANY(p%BinaryInteraction< -10.0_DP)) RETURN
        DO i=1,ng
          IF (p%BinaryInteraction(i,i)/=0.0_DP) RETURN
        END DO
      END IF
    END ASSOCIATE
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION CompatibleGasEOS(A,B) RESULT(ok)
    TYPE(CellChemistryData), INTENT(IN) :: A,B
    ok=.FALSE.
    IF (A%GasEOSModel/=B%GasEOSModel) RETURN
    IF (.NOT.ValidGasEOS(A) .OR. .NOT.ValidGasEOS(B)) RETURN
    IF (A%GasEOSModel==GasEOSIdeal) THEN
      ok=.TRUE.
      RETURN
    END IF
    ASSOCIATE(p=>A%GasPR,q=>B%GasPR)
      IF (SIZE(p%CriticalTemperatureK)/=SIZE(q%CriticalTemperatureK)) RETURN
      IF (ANY(p%CriticalTemperatureK/=q%CriticalTemperatureK) .OR. &
          ANY(p%CriticalPressurePa/=q%CriticalPressurePa) .OR. ANY(p%AcentricFactor/=q%AcentricFactor)) RETURN
      IF (ALLOCATED(p%BinaryInteraction)) THEN
        IF (ALLOCATED(q%BinaryInteraction)) THEN
          IF (ANY(p%BinaryInteraction/=q%BinaryInteraction)) RETURN
        ELSE
          IF (ANY(p%BinaryInteraction/=0.0_DP)) RETURN
        END IF
      ELSE IF (ALLOCATED(q%BinaryInteraction)) THEN
        IF (ANY(q%BinaryInteraction/=0.0_DP)) RETURN
      END IF
    END ASSOCIATE
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidData(A,chemicalOnly) RESULT(ok)
    TYPE(CellChemistryData), INTENT(IN) :: A
    LOGICAL, INTENT(IN) :: chemicalOnly
    INTEGER :: nc,ns,ng,n,iw
    ok=.FALSE.
    IF (.NOT.ALLOCATED(A%AqStoich) .OR. .NOT.ALLOCATED(A%GasStoich)) RETURN
    nc=SIZE(A%AqStoich,2)
    ns=SIZE(A%AqStoich,1)
    ng=SIZE(A%GasStoich,1)
    n=nc+ns
    iw=A%WaterIndex
    IF (nc<1 .OR. ng<1 .OR. iw<1 .OR. iw>nc .OR. SIZE(A%GasStoich,2)/=nc) RETURN
    IF (A%IAPWSWaterGas<0 .OR. A%IAPWSWaterGas>ng) RETURN
    IF (A%IAPWSWaterGas>0) THEN
      ! The only supported override is H2O(g) = H2O(l).
      IF (A%GasStoich(A%IAPWSWaterGas,iw)/=1.0_DP) RETURN
      IF (ANY(A%GasStoich(A%IAPWSWaterGas,:iw-1)/=0.0_DP)) RETURN
      IF (ANY(A%GasStoich(A%IAPWSWaterGas,iw+1:)/=0.0_DP)) RETURN
    END IF
    IF (.NOT.ALLOCATED(A%AqLog10K) .OR. .NOT.ALLOCATED(A%GasLog10K) .OR. &
        .NOT.ALLOCATED(A%AqFit) .OR. .NOT.ALLOCATED(A%GasFit)) RETURN
    IF (SIZE(A%AqLog10K)/=ns .OR. SIZE(A%GasLog10K)/=ng .OR. &
        ANY(SHAPE(A%AqFit)/=[ns,5]) .OR. ANY(SHAPE(A%GasFit)/=[ng,5])) RETURN
    IF (.NOT.ALLOCATED(A%SpeciesWeight) .OR. .NOT.ALLOCATED(A%Charge) .OR. .NOT.ALLOCATED(A%IonSize) .OR. &
        .NOT.ALLOCATED(A%SpeciesBdot) .OR. .NOT.ALLOCATED(A%SaltWeight) .OR. .NOT.ALLOCATED(A%WaterSoluteMask)) RETURN
    IF (SIZE(A%SpeciesWeight)/=n .OR. SIZE(A%Charge)/=n .OR. SIZE(A%IonSize)/=n .OR. &
        SIZE(A%SpeciesBdot)/=n .OR. SIZE(A%SaltWeight)/=n .OR. SIZE(A%WaterSoluteMask)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(A%SaltWeight))) RETURN
    IF (ANY(A%SaltWeight<0.0_DP) .OR. A%WaterSoluteMask(iw) .OR. A%SaltWeight(iw)/=0.0_DP .OR. &
        A%Charge(iw)/=0.0_DP) RETURN
    ! The condition solve needs no physical gas, rock or liquid transport data.
    IF (.NOT.ValidGasEOS(A)) RETURN
    IF (chemicalOnly) THEN
      ok=.TRUE.
      RETURN
    END IF
    IF (.NOT.ALLOCATED(A%GasMW) .OR. .NOT.ALLOCATED(A%GasViscosityRef) .OR. &
        .NOT.ALLOCATED(A%GasViscosityExponent) .OR. .NOT.ALLOCATED(A%GasEnthalpyRef) .OR. &
        .NOT.ALLOCATED(A%GasCp) .OR. .NOT.ALLOCATED(A%GasConductivity)) RETURN
    IF (SIZE(A%GasMW)/=ng .OR. SIZE(A%GasViscosityRef)/=ng .OR. SIZE(A%GasViscosityExponent)/=ng .OR. &
        SIZE(A%GasEnthalpyRef)/=ng .OR. SIZE(A%GasCp)/=ng .OR. SIZE(A%GasConductivity)/=ng) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([A%Porosity,A%NormalPermeability,A%MolecularLiquid,A%MolecularGas, &
                  A%DispersionLiquid,A%DispersionGas]))) RETURN
    IF (A%Porosity<=0.0_DP .OR. A%Porosity>1.0_DP .OR. &
        MIN(A%NormalPermeability,A%MolecularLiquid,A%MolecularGas,A%DispersionLiquid,A%DispersionGas)<0.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE ClearCellChemistryResult(C)
    ! INTENT(OUT) deallocates allocatable members and restores default
    ! initialization recursively. No numerical state survives this reset.
    TYPE(CellChemistryResult), INTENT(OUT) :: C
  END SUBROUTINE

  SUBROUTINE EvaluateCellChemistry(A,X,C,ierr,ChemistryOnly,BuildDerivatives,UseStructuredDirections,ReuseStorage)
    TYPE(CellChemistryData), INTENT(IN) :: A
    REAL(DP), INTENT(IN) :: X(:)
    TYPE(CellChemistryResult), INTENT(INOUT) :: C
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: ChemistryOnly
    ! Value-only mode retains every physical/chemical state value; derivative
    ! arrays have zero columns. All existing callers default to derivatives.
    LOGICAL, OPTIONAL, INTENT(IN) :: BuildDerivatives
    ! The optional reference path is for direct analytical-Jacobian regression.
    LOGICAL, OPTIONAL, INTENT(IN) :: UseStructuredDirections
    ! Only pass TRUE for a result previously produced by this evaluator
    ! whose storage has not been modified (reaction source attachment is OK).
    ! Never reuse contents: all values and all requested derivatives are rebuilt.
    LOGICAL, OPTIONAL, INTENT(IN) :: ReuseStorage
    LOGICAL :: localOnly,derivatives,structured,zeroGas,allowZeroGas,retain
    INTEGER :: nc,ns,ng,n,neq,ndir,iw,ii,ia,is,it,j,allocError
    REAL(DP) :: Pw,Pg,T,Sg,LnI,LnAw,Ionic,dh(3),ddh(3),dPc,dKw,dKg
    REAL(DP) :: dPw,dPg,dT,dSg,dLi,dAw,dSalt
    TYPE(LiquidPropertyPartials) :: FlowPartials
    TYPE(LiquidThermalPartials) :: ThermalPartials
    TYPE(EffectiveThermalConductivity) :: Conductivity
    TYPE(AqueousComponentDifferential) :: AqD
    TYPE(AqueousDerivativeData) :: AqPrepared
    TYPE(PhaseEquilibriumDifferential) :: PhaseD
    TYPE(PhaseThermalProperties) :: UnusedGasThermal
    TYPE(RockThermalProperties) :: UnusedRockThermal
    REAL(DP), ALLOCATABLE :: dGdI(:),dGdT(:),gasMu(:),gasMuT(:),dPrim(:),diffMol(:)
    REAL(DP), ALLOCATABLE :: dlf(:),df(:),dgasMol(:),zero(:),dummyTotal(:),dGasK(:)
    ierr=CellChemistryInvalidInput
    localOnly=.FALSE.
    IF (PRESENT(ChemistryOnly)) localOnly=ChemistryOnly
    derivatives=.TRUE.
    IF (PRESENT(BuildDerivatives)) derivatives=BuildDerivatives
    structured=.TRUE.
    IF (PRESENT(UseStructuredDirections)) structured=UseStructuredDirections
    retain=.FALSE.
    IF (PRESENT(ReuseStorage)) THEN
      IF (ReuseStorage .AND. .NOT.localOnly) retain=C%Ready
    END IF
    IF (.NOT.retain) CALL ClearCellChemistryResult(C)
    ! Failed trials must never be marked ready or used for a later face.
    C%Ready=.FALSE.
    C%ChemicalReady=.FALSE.
    C%KernelError=0
    C%dLnWaterGasKdP=0.0_DP
    C%FailedKernel='material data or Newton layout'
    IF (.NOT.ValidData(A,localOnly)) RETURN
    nc=SIZE(A%AqStoich,2)
    ns=SIZE(A%AqStoich,1)
    ng=SIZE(A%GasStoich,1)
    n=nc+ns
    IF (retain) THEN
      ! A successful full result owns all of these arrays. A failed or
      ! chemical-only result is never retained. Changing derivative mode
      ! or species dimensions requires a complete new allocation.
      retain=SIZE(C%LnAqK)==ns .AND. SIZE(C%LnGasK)==ng .AND. &
             SIZE(C%LnPrimaryActivity)==nc .AND. SIZE(C%Direction)==MERGE(nc+4,0,derivatives)
      IF (.NOT.retain) THEN
        CALL ClearCellChemistryResult(C)
        C%FailedKernel='material data or Newton layout'
      END IF
    END IF
    CALL InitializeMultiphaseThermalLayout(INT(nc,I4B),0_I4B,0_I4B,0_I4B,A%WaterIndex,C%Layout,C%KernelError)
    IF (C%KernelError/=ThermalJacobianOK) RETURN
    neq=C%Layout%nEquation
    ndir=MERGE(neq,0,derivatives)
    IF (SIZE(X)/=neq .OR. .NOT.ALL(IEEE_IS_FINITE(X))) RETURN
    iw=C%Layout%Isothermal%Pressure
    ii=C%Layout%Isothermal%IonicStrength
    ia=C%Layout%Isothermal%WaterActivity
    is=C%Layout%Isothermal%GasSaturation
    it=C%Layout%Temperature
    Pw=X(iw)
    T=X(it)
    Sg=X(is)
    LnI=X(ii)
    LnAw=X(ia)
    IF (T<=0.0_DP) RETURN
    IF (.NOT.localOnly) THEN
      IF (Pw<=0.0_DP .OR. Sg<0.0_DP .OR. Sg>=1.0_DP) RETURN
      ! A lagged bulk gas dispersion coefficient must vanish with the gas.
      IF (Sg==0.0_DP .AND. A%DispersionGas/=0.0_DP) RETURN
    END IF
    IF (LnI<LOG(TINY(1.0_DP)) .OR. LnI>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
    Ionic=EXP(LnI)

    ierr=CellChemistryAllocationFailure
    ! The cell result is retained by the caller; these short-lived
    ! scratch arrays are still private to this invocation.
    ALLOCATE(dGdI(n),dGdT(n),dPrim(nc),STAT=allocError)
    IF (allocError/=0) RETURN
    IF (.NOT.retain) THEN
      ALLOCATE(C%LnAqK(ns),C%dLnAqKdT(ns),C%LnGasK(ng),C%dLnGasKdT(ng),C%LnPrimaryActivity(nc), &
        C%LnGamma(n),C%LnSpecies(n),C%SpeciesMolality(n),C%ComponentMolality(nc), &
        C%LnEquilibriumFugacity(ng), &
        C%dLnPrimaryActivity(nc,ndir),C%dLnGamma(n,ndir),C%dLnSpecies(n,ndir),C%dSpeciesMolality(n,ndir), &
        C%dComponentMolality(nc,ndir),C%Direction(ndir),STAT=allocError)
      IF (allocError/=0) RETURN
    END IF
    IF (.NOT.localOnly) THEN
      ALLOCATE(gasMu(ng),gasMuT(ng),diffMol(nc),dlf(ng),df(ng),dgasMol(ng),zero(nc),dummyTotal(nc),STAT=allocError)
      IF (allocError/=0) RETURN
      IF (derivatives .AND. A%IAPWSWaterGas>0) THEN
        ALLOCATE(dGasK(ng),STAT=allocError)
        IF (allocError/=0) RETURN
      END IF
      IF (.NOT.retain) THEN
        ALLOCATE(C%EOSFugacityPa(ng),C%GasSpeciesMolM3(ng),C%MobileInventory(nc),C%EnergyDirection(ndir), &
          C%Flow%LiquidComponent(nc),C%Flow%GasComponent(nc),C%Flow%LiquidDiffusionCoordinate(nc), &
          C%Flow%GasMoleFraction(ng),STAT=allocError)
        IF (allocError/=0) RETURN
      END IF
      zero=0.0_DP
    END IF
    ierr=CellChemistryKernelFailure

    C%FailedKernel='aqueous equilibrium constants'
    CALL EvaluateEquilibriumConstants(T,A%UseEquilibriumFit,A%AqLog10K,A%AqFit, &
        EquilibriumAqueousGasSurface,C%LnAqK,C%dLnAqKdT,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
    C%FailedKernel='gas equilibrium constants'
    CALL EvaluateEquilibriumConstants(T,A%UseEquilibriumFit,A%GasLog10K,A%GasFit, &
        EquilibriumAqueousGasSurface,C%LnGasK,C%dLnGasKdT,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
    IF (A%IAPWSWaterGas>0) THEN
      ! Override the signed gas constant only; ln(a_w) enters separately
      ! through gas stoichiometry. Pw, NOT the candidate gas pressure, is
      ! the thermodynamic pressure of the liquid reference.
      C%FailedKernel='IAPWS95 water vapor equilibrium'
      IF (localOnly) THEN
        ! Early chemistry-only initialization uses a placeholder pressure.
        ! Its basis must not activate a physical pressure-dependent law.
        C%KernelError=ThermochemistryInvalidState
        RETURN
      END IF
      j=A%IAPWSWaterGas
      CALL EvaluateIAPWS95WaterGas(T,Pw,C%LnGasK(j),C%dLnGasKdT(j),C%dLnWaterGasKdP,C%KernelError)
      IF (C%KernelError/=ThermochemistryOK) RETURN
    END IF
    C%FailedKernel='Debye-Huckel parameters'
    CALL EvaluateDebyeHuckelParameters(T,A%UseDHFit,A%DHConstant,A%DHFit,dh,ddh,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
    C%FailedKernel='aqueous activity coefficients'
    CALL EvaluateLogActivities(A%ActivityModel,iw,Ionic,LnAw,A%Charge,A%IonSize,A%SpeciesBdot, &
        dh,ddh,C%LnGamma,dGdI,dGdT,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
    C%FailedKernel='aqueous mass action'
    CALL EvaluateAqueousSpeciation(iw,A%SpeciesWeight(iw),X(:nc),C%LnGamma,C%LnAqK,A%AqStoich, &
        C%LnPrimaryActivity,C%LnSpecies,C%SpeciesMolality,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
    C%FailedKernel='ionic strength and water activity'
    CALL EvaluateChemicalClosures(C%SpeciesMolality,A%Charge,A%WaterSoluteMask,LnI,LnAw, &
        A%WaterActivityCoefficient,A%NeutralIonicStrength,C%Closure,C%KernelError)
    IF (C%KernelError/=CellChemistryOK) RETURN

    IF (localOnly) THEN
      ! The SAME equilibrium/closure kernels above, with molality sums
      ! before any density conversion. No gas phase or bulk inventory
      ! can be inferred from CONDITION records alone.
      C%FailedKernel='chemical-only component molalities and equilibrium fugacities'
      C%ComponentMolality=C%SpeciesMolality(:nc) + &
          MATMUL(TRANSPOSE(A%AqStoich),C%SpeciesMolality(nc+1:n))
      C%LnEquilibriumFugacity=C%LnGasK+MATMUL(A%GasStoich,C%LnPrimaryActivity)
      IF (.NOT.ALL(IEEE_IS_FINITE(C%ComponentMolality)) .OR. &
          .NOT.ALL(IEEE_IS_FINITE(C%LnEquilibriumFugacity))) RETURN
      ! Chemical Newton directions are exactly those used by the full
      ! cell evaluator: no pressure or saturation dependence in this EOS.
      DO j=1,ndir
        C%FailedKernel='chemical-only analytical derivatives'
        ALLOCATE(C%Direction(j)%dAuxiliaryResidual(2),STAT=allocError)
        IF (allocError/=0) THEN
          ierr=CellChemistryAllocationFailure
          RETURN
        END IF
        dPrim=0.0_DP
        IF (j<=nc .AND. j/=iw) dPrim(j)=1.0_DP
        dT=0.0_DP
        dLi=0.0_DP
        dAw=0.0_DP
        IF (j==it) dT=1.0_DP
        IF (j==ii) dLi=1.0_DP
        IF (j==ia) dAw=1.0_DP
        C%dLnGamma(:,j)=dGdI*dLi+dGdT*dT
        C%dLnGamma(iw,j)=dAw
        CALL EvaluateSpeciationDifferential(iw,C%SpeciesMolality,A%AqStoich,dPrim,C%dLnGamma(:,j), &
            C%dLnAqKdT*dT,C%dLnPrimaryActivity(:,j),C%dLnSpecies(:,j),C%dSpeciesMolality(:,j),C%KernelError)
        IF (C%KernelError/=ThermochemistryOK) RETURN
        C%dComponentMolality(:,j)=C%dSpeciesMolality(:nc,j) + &
            MATMUL(TRANSPOSE(A%AqStoich),C%dSpeciesMolality(nc+1:n,j))
        IF (.NOT.ALL(IEEE_IS_FINITE(C%dComponentMolality(:,j)))) RETURN
        IF (structured) THEN
          CALL ChemicalClosureDifferentialKernel(C%Closure,C%dSpeciesMolality(:,j),A%Charge,A%WaterSoluteMask, &
              dLi,dAw,A%WaterActivityCoefficient,C%Direction(j)%dAuxiliaryResidual,C%KernelError,.TRUE.)
        ELSE
          CALL EvaluateChemicalClosureDifferential(C%Closure,C%dSpeciesMolality(:,j),A%Charge,A%WaterSoluteMask, &
              dLi,dAw,A%WaterActivityCoefficient,C%Direction(j)%dAuxiliaryResidual,C%KernelError)
        END IF
        IF (C%KernelError/=CellChemistryOK) RETURN
      END DO
      C%ChemicalReady=.TRUE.
      ! Ready remains FALSE: not a constitutive flow/energy state.
      C%FailedKernel=''
      C%KernelError=0
      ierr=CellChemistryOK
      RETURN
    END IF

    C%Flow%Porosity=A%Porosity
    C%Flow%GasSaturation=Sg
    C%Flow%NormalPermeability=A%NormalPermeability
    C%Flow%MolecularLiquid=A%MolecularLiquid
    C%Flow%MolecularGas=A%MolecularGas
    C%Flow%DispersionLiquid=A%DispersionLiquid
    C%Flow%DispersionGas=A%DispersionGas
    C%Flow%Liquid%PressureAbsPa=Pw
    C%FailedKernel='capillary pressure and relative permeability'
    CALL EvaluateCapillaryProperties(Sg,A%Capillary,C%CapillaryPressurePa, &
        C%Flow%Liquid%RelativePermeability,C%Flow%Gas%RelativePermeability,dPc,dKw,dKg,C%KernelError)
    IF (C%KernelError/=CapillaryOK) RETURN
    Pg=Pw+C%CapillaryPressurePa
    C%Flow%Gas%PressureAbsPa=Pg

    C%SaltMolality=DOT_PRODUCT(A%SaltWeight,C%SpeciesMolality)
    C%Energy%Porosity=A%Porosity
    C%Energy%GasSaturation=Sg
    C%Energy%TemperatureK=T
    C%FailedKernel='liquid flow and thermal properties'
    CALL EvaluateLiquidThermalProperties(A%LiquidFlow,A%LiquidThermal,Pw,T,C%SaltMolality, &
        C%Flow%Liquid%Fluid,FlowPartials,C%Energy%Liquid,ThermalPartials,C%KernelError)
    IF (C%KernelError/=ThermalPropertiesOK) RETURN
    C%FailedKernel='aqueous component totals and water mass fraction'
    CALL EvaluateAqueousComponents(iw,C%SpeciesMolality,A%SpeciesWeight,A%AqStoich,C%Flow%Liquid%Fluid%MassDensity, &
        C%Aqueous,C%ComponentMolality,diffMol,C%Flow%LiquidComponent,C%KernelError)
    IF (C%KernelError/=AqueousChemistryOK) RETURN
    C%Flow%WaterBasis=C%Aqueous%WaterMassPerLiquidM3
    C%Flow%LiquidDiffusionCoordinate=diffMol
    IF (structured .AND. derivatives) THEN
      ! Prepare a contiguous copy of static data once per cell Jacobian.
      ! Residual-only assembly never allocates this derivative workspace.
      C%FailedKernel='aqueous derivative preparation'
      CALL PrepareAqueousDerivativeData(iw,A%SpeciesWeight,A%AqStoich,AqPrepared,C%KernelError)
      IF (C%KernelError/=AqueousChemistryOK) RETURN
    END IF

    C%FailedKernel='gas phase equilibrium'
    CALL EvaluatePhaseEquilibrium(A%GasEOSModel,Pg,Sg,T,C%LnPrimaryActivity,C%LnGasK,A%GasStoich,A%GasMW, &
        C%Phase,C%LnEquilibriumFugacity,C%Flow%GasMoleFraction,C%EOSFugacityPa,C%GasSpeciesMolM3, &
        C%Flow%GasComponent,C%KernelError,PRData=A%GasPR,CachePRDerivatives=derivatives)
    IF (C%KernelError/=PhaseEquilibriumOK) RETURN
    C%Flow%GasMolarDensity=C%Phase%Gas%MolarDensity
    C%FailedKernel='pure gas viscosities'
    CALL EvaluatePureGasViscosities(T,A%GasReferenceTemperature,A%GasViscosityRef,A%GasViscosityExponent, &
        gasMu,gasMuT,C%KernelError)
    IF (C%KernelError/=FluidPropertiesOK) RETURN
    C%FailedKernel='gas flow properties'
    CALL EvaluateGasFlowProperties(A%GasEOSModel,Pg,C%Phase%Gas,C%Flow%GasMoleFraction,A%GasMW,gasMu, &
        C%Flow%Gas%Fluid,C%KernelError)
    IF (C%KernelError/=FluidPropertiesOK) RETURN
    C%FailedKernel='gas thermal properties'
    CALL EvaluateGasThermalProperties(A%GasEOSModel,Pg,T,A%GasReferenceTemperature,C%Flow%GasMoleFraction, &
        A%GasMW,A%GasEnthalpyRef,A%GasCp,A%GasConductivity,C%Phase%Gas,C%Energy%Gas,C%KernelError)
    IF (C%KernelError/=ThermalPropertiesOK) RETURN
    C%FailedKernel='rock thermal properties'
    CALL EvaluateRockThermalProperties(A%RockThermal,T,C%Energy%Solid,C%KernelError)
    IF (C%KernelError/=ThermalPropertiesOK) RETURN
    C%FailedKernel='bulk thermal conductivity'
    CALL EvaluateEffectiveThermalConductivity(A%ConductivityModel,A%Porosity,Sg,C%Energy%Solid%Conductivity, &
        C%Energy%Liquid%Conductivity,C%Energy%Gas%Conductivity,Conductivity,C%KernelError)
    IF (C%KernelError/=ThermalPropertiesOK) RETURN
    C%Energy%NormalBulkConductivity=Conductivity%Conductivity
    C%FailedKernel='bulk mobile component inventory'
    CALL EvaluateComponentInventory(A%Porosity,Sg,C%Flow%LiquidComponent,C%Flow%GasComponent,zero, &
        C%MobileInventory,dummyTotal,C%KernelError)
    IF (C%KernelError/=MultiphaseResidualOK) RETURN
    C%FailedKernel='bulk energy inventory'
    CALL EvaluateEnergyInventory(C%Energy,C%EnergyDensity,C%KernelError)
    IF (C%KernelError/=EnergyBalanceOK) RETURN

    ! Only skip gas derivatives for exact structural zeros, not small
    ! concentrations or absent gas. Retain the general kernel's range guard
    ! even for highly unusual database stoichiometric coefficients.
    allowZeroGas=structured .AND. derivatives
    IF (allowZeroGas) THEN
      IF (MAXVAL(ABS(A%GasStoich))>1.0E100_DP) allowZeroGas=.FALSE.
    END IF
    ! One direction per actual Newton column. Eval once, chain rule all
    ! partials. No finite differences and no derivative of old inventory.
    DO j=1,ndir
      C%FailedKernel='Jacobian direction allocation'
      IF (retain) THEN
        ! Reset entries not overwritten below, including reaction
        ! derivatives attached by the previous assembly. All other
        ! entries are recomputed from current constitutive equations.
        ASSOCIATE(D=>C%Direction(j))
          D%dPorosity=0.0_DP
          D%dNormalPermeability=0.0_DP
          D%dMolecularLiquid=0.0_DP
          D%dMolecularGas=0.0_DP
          D%dDispersionLiquid=0.0_DP
          D%dDispersionGas=0.0_DP
          D%dStored=0.0_DP
          D%dTransfer=0.0_DP
          D%dExternal=0.0_DP
        END ASSOCIATE
        C%EnergyDirection(j)=EnergyCellDirection()
      ELSE
        CALL InitializeJacobianDirection(C%Layout%Isothermal,INT(ng,I4B),C%Direction(j),C%KernelError)
        IF (C%KernelError/=MultiphaseJacobianOK) RETURN
      END IF
      dPrim=0.0_DP
      IF (j<=nc .AND. j/=iw) dPrim(j)=1.0_DP
      dPw=0.0_DP
      dT=0.0_DP
      dLi=0.0_DP
      dAw=0.0_DP
      dSg=0.0_DP
      IF (j==iw) dPw=1.0_DP
      IF (j==it) dT=1.0_DP
      IF (j==ii) dLi=1.0_DP
      IF (j==ia) dAw=1.0_DP
      IF (j==is) dSg=1.0_DP
      dPg=dPw+dPc*dSg
      C%dLnGamma(:,j)=dGdI*dLi+dGdT*dT
      C%dLnGamma(iw,j)=dAw
      C%FailedKernel='aqueous species directional derivatives'
      ! Current K(T), gamma(lnI,T), and independent ln(a_w) imply
      ! exact basis-vector directions at fixed T, I and water activity.
      ! H2O(g) pressure dependence does not alter aqueous speciation.
      ! Revisit only when adding aqueous pressure-dependent constants or
      ! explicit composition-dependent activity coefficients.
      IF (structured .AND. (j==iw .OR. j==is)) THEN
        C%dLnPrimaryActivity(:,j)=0.0_DP
        C%dLnSpecies(:,j)=0.0_DP
        C%dSpeciesMolality(:,j)=0.0_DP
        C%KernelError=ThermochemistryOK
      ELSE IF (structured .AND. j<=nc .AND. j/=iw) THEN
        C%dLnPrimaryActivity(:,j)=dPrim
        C%dLnSpecies(:nc,j)=dPrim
        C%dLnSpecies(nc+1:n,j)=A%AqStoich(:,j)
        C%dSpeciesMolality(:,j)=C%SpeciesMolality*C%dLnSpecies(:,j)
        C%KernelError=ThermochemistryNumericRange
        IF (ALL(IEEE_IS_FINITE(C%dSpeciesMolality(:,j)))) C%KernelError=ThermochemistryOK
      ELSE
        CALL EvaluateSpeciationDifferential(iw,C%SpeciesMolality,A%AqStoich,dPrim,C%dLnGamma(:,j), &
            C%dLnAqKdT*dT,C%dLnPrimaryActivity(:,j),C%dLnSpecies(:,j),C%dSpeciesMolality(:,j),C%KernelError, &
            UseSIMD=structured)
      END IF
      IF (C%KernelError/=ThermochemistryOK) RETURN
      zeroGas=.FALSE.
      IF (allowZeroGas .AND. j<=nc .AND. j/=iw) THEN
        zeroGas=ALL(A%GasStoich(:,j)==0.0_DP)
      END IF
      ASSOCIATE (D=>C%Direction(j),E=>C%EnergyDirection(j))
        D%dGasSaturation=dSg
        D%dLiquid%dPressurePa=dPw
        D%dGas%dPressurePa=dPg
        D%dLiquid%dRelativePermeability=dKw*dSg
        D%dGas%dRelativePermeability=dKg*dSg
        dSalt=DOT_PRODUCT(A%SaltWeight,C%dSpeciesMolality(:,j))
        D%dLiquid%Fluid=EvaluateLiquidFlowDifferential(FlowPartials,dPw,dT,dSalt)
        C%FailedKernel='aqueous component derivatives'
        IF (structured) THEN
          CALL EvaluateAqueousComponentsDifferentialPrepared(AqPrepared,C%Aqueous,C%ComponentMolality, &
              C%dSpeciesMolality(:,j),D%dLiquid%Fluid%dMassDensity,AqD,C%dComponentMolality(:,j), &
              D%dLiquidComponent,C%KernelError)
        ELSE
          CALL EvaluateAqueousComponentsDifferential(iw,C%Aqueous,C%ComponentMolality,A%SpeciesWeight, &
              A%AqStoich,C%dSpeciesMolality(:,j),D%dLiquid%Fluid%dMassDensity,AqD,C%dComponentMolality(:,j), &
              D%dLiquidComponent,C%KernelError)
        END IF
        IF (C%KernelError/=AqueousChemistryOK) RETURN
        D%dWaterBasis=AqD%dWaterMassPerLiquidM3
        D%dLiquidDiffusionCoordinate=C%dComponentMolality(:,j)
        C%FailedKernel='ionic strength and water activity derivatives'
        IF (structured) THEN
          CALL ChemicalClosureDifferentialKernel(C%Closure,C%dSpeciesMolality(:,j),A%Charge,A%WaterSoluteMask, &
              dLi,dAw,A%WaterActivityCoefficient,D%dAuxiliaryResidual,C%KernelError,.TRUE.)
        ELSE
          CALL EvaluateChemicalClosureDifferential(C%Closure,C%dSpeciesMolality(:,j),A%Charge,A%WaterSoluteMask, &
              dLi,dAw,A%WaterActivityCoefficient,D%dAuxiliaryResidual,C%KernelError)
        END IF
        IF (C%KernelError/=CellChemistryOK) RETURN
        IF (zeroGas) THEN
          ! All gas fugacities, P_g, T and S_g are unchanged in this
          ! direction. Both complementarity branches have zero derivative.
          D%dGasMoleFraction=0.0_DP
          D%dGasComponent=0.0_DP
          D%dPhaseResidual=0.0_DP
          D%dGasMolarDensity=0.0_DP
          D%dGas%Fluid=PhaseFlowDifferential()
        ELSE
          C%FailedKernel='gas phase derivatives'
          IF (A%IAPWSWaterGas>0) THEN
            dGasK=C%dLnGasKdT*dT
            dGasK(A%IAPWSWaterGas)=dGasK(A%IAPWSWaterGas)+C%dLnWaterGasKdP*dPw
            CALL EvaluatePhaseEquilibriumDifferential(A%GasEOSModel,Pg,T,A%GasStoich,A%GasMW,C%Phase, &
                C%Flow%GasMoleFraction,dPg,dT,dSg,C%dLnPrimaryActivity(:,j),dGasK,PhaseD,dlf, &
                D%dGasMoleFraction,df,dgasMol,D%dGasComponent,C%KernelError,PRData=A%GasPR)
          ELSE
            CALL EvaluatePhaseEquilibriumDifferential(A%GasEOSModel,Pg,T,A%GasStoich,A%GasMW,C%Phase, &
                C%Flow%GasMoleFraction,dPg,dT,dSg,C%dLnPrimaryActivity(:,j),C%dLnGasKdT*dT,PhaseD,dlf, &
                D%dGasMoleFraction,df,dgasMol,D%dGasComponent,C%KernelError,PRData=A%GasPR)
          END IF
          IF (C%KernelError/=PhaseEquilibriumOK) RETURN
          D%dPhaseResidual=PhaseD%dConstraintResidual
          D%dGasMolarDensity=PhaseD%Gas%dMolarDensity
          C%FailedKernel='gas flow property derivatives'
          CALL EvaluateGasFlowDifferential(A%GasEOSModel,Pg,PhaseD%Gas,C%Flow%GasMoleFraction,A%GasMW,gasMu, &
              dPg,D%dGasMoleFraction,gasMuT*dT,D%dGas%Fluid,C%KernelError)
          IF (C%KernelError/=FluidPropertiesOK) RETURN
        END IF

        E%dGasSaturation=dSg
        E%dTemperatureK=dT
        E%Liquid=EvaluateLiquidThermalDifferential(ThermalPartials,dPw,dT,dSalt)
        IF (zeroGas) THEN
          E%Gas=PhaseThermalDifferential()
        ELSE
          C%FailedKernel='gas thermal derivatives'
          CALL EvaluateGasThermalDifferential(A%GasEOSModel,Pg,T,A%GasReferenceTemperature,C%Flow%GasMoleFraction, &
              A%GasMW,A%GasEnthalpyRef,A%GasCp,A%GasConductivity,C%Phase%Gas,PhaseD%Gas,dPg,dT, &
              D%dGasMoleFraction,UnusedGasThermal,E%Gas,C%KernelError)
          IF (C%KernelError/=ThermalPropertiesOK) RETURN
        END IF
        IF (structured .AND. j/=it) THEN
          ! Rock composition, density and reference properties are lagged.
          E%Solid=RockThermalDifferential()
        ELSE
          C%FailedKernel='rock thermal derivatives'
          CALL EvaluateRockThermalDifferential(A%RockThermal,T,dT,0.0_DP,0.0_DP,0.0_DP,0.0_DP, &
              UnusedRockThermal,E%Solid,C%KernelError)
          IF (C%KernelError/=ThermalPropertiesOK) RETURN
        END IF
        E%dNormalBulkConductivity=EvaluateConductivityDifferential(Conductivity,0.0_DP,dSg, &
            E%Solid%dConductivity,E%Liquid%dConductivity,E%Gas%dConductivity)
      END ASSOCIATE
    END DO
    C%ChemicalReady=.TRUE.
    C%Ready=.TRUE.
    C%FailedKernel=''
    C%KernelError=0
    ierr=CellChemistryOK
  END SUBROUTINE
END MODULE MultiphaseCellChemistry
