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
  USE GasMixtureEOS, ONLY: GasEOSIdeal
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
  ! permeability, diffusivities and dispersion. Ideal gas only. No rate
  ! or solid-inventory evaluation yet; direction%dTransfer, dStored,
  ! dExternal and dReactionHeatDensity are initialized to zero for the
  ! nonreacting test. The later reaction adapter fills them explicitly.
  ! Do not use as a complete reactive solver until that adapter is wired.
  ! Reference thermal/flow laws and database fits need physical calibration.
  ! All SI phase and bulk units match the already-tested kernels.
  ! Allocation per call is intentional for verification; reuse workspace
  ! and avoid copying data arrays per cell before performance integration.

  INTEGER(I4B), PARAMETER, PUBLIC :: CellChemistryOK=0,CellChemistryInvalidInput=1
  INTEGER(I4B), PARAMETER, PUBLIC :: CellChemistryAllocationFailure=2,CellChemistryKernelFailure=3
  REAL(DP), PARAMETER, PUBLIC :: LegacyWaterActivityCoefficient=0.017_DP

  TYPE, PUBLIC :: CellChemistryData
    INTEGER(I4B) :: WaterIndex=0,ActivityModel=ActivityUnity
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
    LOGICAL :: Ready=.FALSE.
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
    REAL(DP), ALLOCATABLE :: LnPrimaryActivity(:),LnGamma(:),LnSpecies(:),SpeciesMolality(:)
    REAL(DP), ALLOCATABLE :: ComponentMolality(:),LnEquilibriumFugacity(:),EOSFugacityPa(:),GasSpeciesMolM3(:)
    REAL(DP), ALLOCATABLE :: MobileInventory(:)
    ! First index species/component, second index actual Newton column.
    ! Retain these for the later mineral and aqueous-kinetic adapter.
    REAL(DP), ALLOCATABLE :: dLnPrimaryActivity(:,:),dLnGamma(:,:),dLnSpecies(:,:),dSpeciesMolality(:,:)
    REAL(DP), ALLOCATABLE :: dComponentMolality(:,:)
  END TYPE

  PUBLIC :: EvaluateChemicalClosures,EvaluateChemicalClosureDifferential
  PUBLIC :: EvaluateCellChemistry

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
       dLnI,dLnAw,WaterCoefficient,dResidual,ierr)
    TYPE(ChemicalClosureState), INTENT(IN) :: Closure
    REAL(DP), INTENT(IN) :: dSpeciesMolality(:),Charge(:),dLnI,dLnAw,WaterCoefficient
    LOGICAL, INTENT(IN) :: WaterSoluteMask(:)
    REAL(DP), INTENT(OUT) :: dResidual(2)
    INTEGER(I4B), INTENT(OUT) :: ierr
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
    dResidual(1)=-dLnI
    IF (.NOT.Closure%AllNeutral) THEN
      IF (Closure%CalculatedIonicStrength<=0.0_DP) RETURN
      dResidual(1)=0.5_DP*DOT_PRODUCT(Charge**2,dSpeciesMolality)/Closure%CalculatedIonicStrength-dLnI
    END IF
    ! Apply identical mask to residual AND all derivatives, including T.
    dResidual(2)=-WaterCoefficient*SUM(dSpeciesMolality,MASK=WaterSoluteMask)/ &
        Closure%CalculatedWaterActivity-dLnAw
    IF (.NOT.ALL(IEEE_IS_FINITE(dResidual))) RETURN
    ierr=CellChemistryOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidData(A) RESULT(ok)
    TYPE(CellChemistryData), INTENT(IN) :: A
    INTEGER :: nc,ns,ng,n,iw
    ok=.FALSE.
    IF (.NOT.ALLOCATED(A%AqStoich) .OR. .NOT.ALLOCATED(A%GasStoich)) RETURN
    nc=SIZE(A%AqStoich,2)
    ns=SIZE(A%AqStoich,1)
    ng=SIZE(A%GasStoich,1)
    n=nc+ns
    iw=A%WaterIndex
    IF (nc<1 .OR. ng<1 .OR. iw<1 .OR. iw>nc .OR. SIZE(A%GasStoich,2)/=nc) RETURN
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

  SUBROUTINE EvaluateCellChemistry(A,X,C,ierr)
    TYPE(CellChemistryData), INTENT(IN) :: A
    REAL(DP), INTENT(IN) :: X(:)
    TYPE(CellChemistryResult), INTENT(OUT) :: C
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ns,ng,n,neq,iw,ii,ia,is,it,j,allocError
    REAL(DP) :: Pw,Pg,T,Sg,LnI,LnAw,Ionic,dh(3),ddh(3),dPc,dKw,dKg
    REAL(DP) :: dPw,dPg,dT,dSg,dLi,dAw,dSalt
    TYPE(LiquidPropertyPartials) :: FlowPartials
    TYPE(LiquidThermalPartials) :: ThermalPartials
    TYPE(EffectiveThermalConductivity) :: Conductivity
    TYPE(AqueousComponentDifferential) :: AqD
    TYPE(PhaseEquilibriumDifferential) :: PhaseD
    TYPE(PhaseThermalProperties) :: UnusedGasThermal
    TYPE(RockThermalProperties) :: UnusedRockThermal
    REAL(DP), ALLOCATABLE :: dGdI(:),dGdT(:),gasMu(:),gasMuT(:),dPrim(:),diffMol(:)
    REAL(DP), ALLOCATABLE :: dlf(:),df(:),dgasMol(:),zero(:),dummyTotal(:)
    ierr=CellChemistryInvalidInput
    C%FailedKernel='material data or Newton layout'
    IF (.NOT.ValidData(A)) RETURN
    nc=SIZE(A%AqStoich,2)
    ns=SIZE(A%AqStoich,1)
    ng=SIZE(A%GasStoich,1)
    n=nc+ns
    CALL InitializeMultiphaseThermalLayout(INT(nc,I4B),0_I4B,0_I4B,0_I4B,A%WaterIndex,C%Layout,C%KernelError)
    IF (C%KernelError/=ThermalJacobianOK) RETURN
    neq=C%Layout%nEquation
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
    IF (Pw<=0.0_DP .OR. T<=0.0_DP .OR. Sg<0.0_DP .OR. Sg>=1.0_DP) RETURN
    ! A lagged bulk gas dispersion coefficient must vanish with the gas.
    IF (Sg==0.0_DP .AND. A%DispersionGas/=0.0_DP) RETURN
    IF (LnI<LOG(TINY(1.0_DP)) .OR. LnI>=LOG(HUGE(1.0_DP))-1.0E-10_DP) RETURN
    Ionic=EXP(LnI)

    ierr=CellChemistryAllocationFailure
    ALLOCATE(C%LnAqK(ns),C%dLnAqKdT(ns),C%LnGasK(ng),C%dLnGasKdT(ng),C%LnPrimaryActivity(nc), &
      C%LnGamma(n),C%LnSpecies(n),C%SpeciesMolality(n),C%ComponentMolality(nc), &
      C%LnEquilibriumFugacity(ng),C%EOSFugacityPa(ng),C%GasSpeciesMolM3(ng),C%MobileInventory(nc), &
      C%dLnPrimaryActivity(nc,neq),C%dLnGamma(n,neq),C%dLnSpecies(n,neq),C%dSpeciesMolality(n,neq), &
      C%dComponentMolality(nc,neq),C%Direction(neq),C%EnergyDirection(neq), &
      C%Flow%LiquidComponent(nc),C%Flow%GasComponent(nc),C%Flow%LiquidDiffusionCoordinate(nc), &
      C%Flow%GasMoleFraction(ng),dGdI(n),dGdT(n),gasMu(ng),gasMuT(ng),dPrim(nc),diffMol(nc), &
      dlf(ng),df(ng),dgasMol(ng),zero(nc),dummyTotal(nc),STAT=allocError)
    IF (allocError/=0) RETURN
    zero=0.0_DP
    ierr=CellChemistryKernelFailure

    C%FailedKernel='aqueous equilibrium constants'
    CALL EvaluateEquilibriumConstants(T,A%UseEquilibriumFit,A%AqLog10K,A%AqFit, &
        EquilibriumAqueousGasSurface,C%LnAqK,C%dLnAqKdT,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
    C%FailedKernel='gas equilibrium constants'
    CALL EvaluateEquilibriumConstants(T,A%UseEquilibriumFit,A%GasLog10K,A%GasFit, &
        EquilibriumAqueousGasSurface,C%LnGasK,C%dLnGasKdT,C%KernelError)
    IF (C%KernelError/=ThermochemistryOK) RETURN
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

    C%FailedKernel='gas phase equilibrium'
    CALL EvaluatePhaseEquilibrium(GasEOSIdeal,Pg,Sg,T,C%LnPrimaryActivity,C%LnGasK,A%GasStoich,A%GasMW, &
        C%Phase,C%LnEquilibriumFugacity,C%Flow%GasMoleFraction,C%EOSFugacityPa,C%GasSpeciesMolM3, &
        C%Flow%GasComponent,C%KernelError)
    IF (C%KernelError/=PhaseEquilibriumOK) RETURN
    C%Flow%GasMolarDensity=C%Phase%Gas%MolarDensity
    C%FailedKernel='pure gas viscosities'
    CALL EvaluatePureGasViscosities(T,A%GasReferenceTemperature,A%GasViscosityRef,A%GasViscosityExponent, &
        gasMu,gasMuT,C%KernelError)
    IF (C%KernelError/=FluidPropertiesOK) RETURN
    C%FailedKernel='gas flow properties'
    CALL EvaluateGasFlowProperties(GasEOSIdeal,Pg,C%Phase%Gas,C%Flow%GasMoleFraction,A%GasMW,gasMu, &
        C%Flow%Gas%Fluid,C%KernelError)
    IF (C%KernelError/=FluidPropertiesOK) RETURN
    C%FailedKernel='gas thermal properties'
    CALL EvaluateGasThermalProperties(GasEOSIdeal,Pg,T,A%GasReferenceTemperature,C%Flow%GasMoleFraction, &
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

    ! One direction per actual Newton column. Eval once, chain rule all
    ! partials. No finite differences and no derivative of old inventory.
    DO j=1,neq
      C%FailedKernel='Jacobian direction allocation'
      CALL InitializeJacobianDirection(C%Layout%Isothermal,INT(ng,I4B),C%Direction(j),C%KernelError)
      IF (C%KernelError/=MultiphaseJacobianOK) RETURN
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
      CALL EvaluateSpeciationDifferential(iw,C%SpeciesMolality,A%AqStoich,dPrim,C%dLnGamma(:,j), &
          C%dLnAqKdT*dT,C%dLnPrimaryActivity(:,j),C%dLnSpecies(:,j),C%dSpeciesMolality(:,j),C%KernelError)
      IF (C%KernelError/=ThermochemistryOK) RETURN
      ASSOCIATE (D=>C%Direction(j),E=>C%EnergyDirection(j))
        D%dGasSaturation=dSg
        D%dLiquid%dPressurePa=dPw
        D%dGas%dPressurePa=dPg
        D%dLiquid%dRelativePermeability=dKw*dSg
        D%dGas%dRelativePermeability=dKg*dSg
        dSalt=DOT_PRODUCT(A%SaltWeight,C%dSpeciesMolality(:,j))
        D%dLiquid%Fluid=EvaluateLiquidFlowDifferential(FlowPartials,dPw,dT,dSalt)
        C%FailedKernel='aqueous component derivatives'
        CALL EvaluateAqueousComponentsDifferential(iw,C%Aqueous,C%ComponentMolality,A%SpeciesWeight, &
            A%AqStoich,C%dSpeciesMolality(:,j),D%dLiquid%Fluid%dMassDensity,AqD,C%dComponentMolality(:,j), &
            D%dLiquidComponent,C%KernelError)
        IF (C%KernelError/=AqueousChemistryOK) RETURN
        D%dWaterBasis=AqD%dWaterMassPerLiquidM3
        D%dLiquidDiffusionCoordinate=C%dComponentMolality(:,j)
        C%FailedKernel='ionic strength and water activity derivatives'
        CALL EvaluateChemicalClosureDifferential(C%Closure,C%dSpeciesMolality(:,j),A%Charge,A%WaterSoluteMask, &
            dLi,dAw,A%WaterActivityCoefficient,D%dAuxiliaryResidual,C%KernelError)
        IF (C%KernelError/=CellChemistryOK) RETURN
        C%FailedKernel='gas phase derivatives'
        CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,Pg,T,A%GasStoich,A%GasMW,C%Phase, &
            C%Flow%GasMoleFraction,dPg,dT,dSg,C%dLnPrimaryActivity(:,j),C%dLnGasKdT*dT,PhaseD,dlf, &
            D%dGasMoleFraction,df,dgasMol,D%dGasComponent,C%KernelError)
        IF (C%KernelError/=PhaseEquilibriumOK) RETURN
        D%dPhaseResidual=PhaseD%dConstraintResidual
        D%dGasMolarDensity=PhaseD%Gas%dMolarDensity
        C%FailedKernel='gas flow property derivatives'
        CALL EvaluateGasFlowDifferential(GasEOSIdeal,Pg,PhaseD%Gas,C%Flow%GasMoleFraction,A%GasMW,gasMu, &
            dPg,D%dGasMoleFraction,gasMuT*dT,D%dGas%Fluid,C%KernelError)
        IF (C%KernelError/=FluidPropertiesOK) RETURN

        E%dGasSaturation=dSg
        E%dTemperatureK=dT
        E%Liquid=EvaluateLiquidThermalDifferential(ThermalPartials,dPw,dT,dSalt)
        C%FailedKernel='gas thermal derivatives'
        CALL EvaluateGasThermalDifferential(GasEOSIdeal,Pg,T,A%GasReferenceTemperature,C%Flow%GasMoleFraction, &
            A%GasMW,A%GasEnthalpyRef,A%GasCp,A%GasConductivity,C%Phase%Gas,PhaseD%Gas,dPg,dT, &
            D%dGasMoleFraction,UnusedGasThermal,E%Gas,C%KernelError)
        IF (C%KernelError/=ThermalPropertiesOK) RETURN
        C%FailedKernel='rock thermal derivatives'
        CALL EvaluateRockThermalDifferential(A%RockThermal,T,dT,0.0_DP,0.0_DP,0.0_DP,0.0_DP, &
            UnusedRockThermal,E%Solid,C%KernelError)
        IF (C%KernelError/=ThermalPropertiesOK) RETURN
        E%dNormalBulkConductivity=EvaluateConductivityDifferential(Conductivity,0.0_DP,dSg, &
            E%Solid%dConductivity,E%Liquid%dConductivity,E%Gas%dConductivity)
      END ASSOCIATE
    END DO
    C%Ready=.TRUE.
    C%FailedKernel=''
    C%KernelError=0
    ierr=CellChemistryOK
  END SUBROUTINE
END MODULE MultiphaseCellChemistry
