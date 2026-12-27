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

MODULE MultiphaseJacobian
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,DarcyPhaseState,DarcyPhaseDifferential, &
       FaceTransmissibility,PhaseDarcyFlux,PhaseDarcyFluxDifferential, &
       ComputeFaceTransmissibility,EvaluatePhaseDarcyFlux,EvaluatePhaseDarcyFluxDifferential, &
       EvaluatePhaseComponentAdvection,EvaluatePhaseComponentAdvectionDifferential,MultiphaseFluxOK
  USE MultiphaseDiffusion, ONLY: BulkDiffusionProperties,DiffusionFaceConductance, &
       EvaluateMillingtonQuirk,ComputeDiffusionConductance,EvaluateDiffusiveRates, &
       EvaluateDiffusiveRatesDifferential,MapSpeciesDiffusiveRates,MultiphaseDiffusionOK
  USE MultiphaseResidual, ONLY: EvaluateComponentInventoryDifferential, &
       EvaluateCellResidualDifferential,CombineComponentFaceRates,MultiphaseResidualOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Analytic BLOCK assembly, independent of PETSc and legacy global arrays.
  ! J(residual equation,Newton variable), NOT legacy fjac(variable,component).
  ! Existing chemistry ordering:
  !   row ikh2o = H2O component balance; column ikh2o = liquid pressure [Pa].
  !   remaining chemical columns = their original ln(m_i) positions.
  !   exchange, surface, potential, ln(I), ln(a_water) retain positions.
  !   last row = phase constraint; last column = S_g.
  ! The free-solvent molality is fixed by MultiphaseAqueousChemistry.
  !
  ! One direction = one column of the *actual* cell Newton variables.
  ! Caller evaluates all constitutive state and directional derivatives
  ! consistently using CapillaryProperties, MultiphaseAqueousChemistry,
  ! PhaseEquilibrium, FluidProperties and existing chemical Jacobians.
  ! e.g. dp_g = dp_w + (dPc/dSg)*dSg at fixed capillary parameters;
  ! dT_w includes d(xgram*rho_w) and the restored H2O derivative.
  ! dPhaseResidual is from the selected PhaseEquilibrium branch.
  !
  ! Local component rows [mol/s], including accumulation, immobile
  ! storage, kinetic transfer and external integrated sources.
  ! Old inventory, timestep and cell volume are fixed during Newton.
  ! Auxiliary chemical rows retain their own residual units.
  ! Internal face computed ONCE, then scatter +F to left and -F to right.
  ! Assembles four blocks LL, LR, RL, RR; no extra volume/area factors.
  ! Orientation and active upwind/phase/diffusion branches fixed during
  ! differentiation, reevaluated on each new nonlinear trial.
  !
  ! NormalPermeability, Molecular*, Dispersion* in state/direction must
  ! refer to the SAME normal direction for the face being assembled.
  ! Dispersion is the optional bulk coefficient [m2/s], caller provides
  ! its evaluated value and derivatives for each local Newton direction.
  ! This two-cell stencil is exact for local/lagged normal dispersion;
  ! nonlocal velocity reconstruction requires additional stencil blocks.
  ! No energy row, moving mesh, nonorthogonal transport, erosion,
  ! cross-species diffusion or PETSc matrix calls in this first version.

  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseJacobianOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseJacobianInvalidSize=1
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseJacobianInvalidState=2
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseJacobianKernelFailure=3

  TYPE, PUBLIC :: MultiphaseBlockLayout
    INTEGER(I4B) :: nComponent=0,nAuxiliary=0,nEquation=0
    INTEGER(I4B) :: Pressure=0,IonicStrength=0,WaterActivity=0,GasSaturation=0,PhaseRow=0
  END TYPE

  TYPE, PUBLIC :: JacobianCellState
    REAL(DP) :: Porosity=0.0_DP,GasSaturation=0.0_DP
    REAL(DP) :: WaterBasis=0.0_DP,GasMolarDensity=0.0_DP
    REAL(DP) :: NormalPermeability=0.0_DP
    REAL(DP) :: MolecularLiquid=0.0_DP,MolecularGas=0.0_DP
    REAL(DP) :: DispersionLiquid=0.0_DP,DispersionGas=0.0_DP
    TYPE(DarcyPhaseState) :: Liquid,Gas
    REAL(DP), ALLOCATABLE :: LiquidComponent(:),GasComponent(:)
    REAL(DP), ALLOCATABLE :: LiquidDiffusionCoordinate(:),GasMoleFraction(:)
  END TYPE

  TYPE, PUBLIC :: JacobianCellDirection
    REAL(DP) :: dPorosity=0.0_DP,dGasSaturation=0.0_DP
    REAL(DP) :: dWaterBasis=0.0_DP,dGasMolarDensity=0.0_DP
    REAL(DP) :: dNormalPermeability=0.0_DP
    REAL(DP) :: dMolecularLiquid=0.0_DP,dMolecularGas=0.0_DP
    REAL(DP) :: dDispersionLiquid=0.0_DP,dDispersionGas=0.0_DP
    TYPE(DarcyPhaseDifferential) :: dLiquid,dGas
    REAL(DP), ALLOCATABLE :: dLiquidComponent(:),dGasComponent(:)
    REAL(DP), ALLOCATABLE :: dLiquidDiffusionCoordinate(:),dGasMoleFraction(:)
    REAL(DP), ALLOCATABLE :: dStored(:),dTransfer(:),dExternal(:),dAuxiliaryResidual(:)
    REAL(DP) :: dPhaseResidual=0.0_DP
  END TYPE

  TYPE, PUBLIC :: JacobianFaceCache
    TYPE(DarcyFaceGeometry) :: Geometry
    TYPE(FaceTransmissibility) :: Trans
    TYPE(PhaseDarcyFlux) :: LiquidFlux,GasFlux
    TYPE(BulkDiffusionProperties) :: LiquidLeft,LiquidRight,GasLeft,GasRight
    TYPE(DiffusionFaceConductance) :: LiquidConductance,GasConductance
    LOGICAL :: Ready=.FALSE.
  END TYPE

  PUBLIC :: InitializeMultiphaseBlockLayout,InitializeJacobianDirection
  PUBLIC :: BuildLocalJacobianBlock,PrepareJacobianFace
  PUBLIC :: EvaluateFaceJacobianDirection,AddInternalFaceJacobian

CONTAINS

  PURE SUBROUTINE InitializeMultiphaseBlockLayout(ncomp,nexchange,nsurf,npot,WaterIndex,Layout,ierr)
    INTEGER(I4B), INTENT(IN) :: ncomp,nexchange,nsurf,npot,WaterIndex
    TYPE(MultiphaseBlockLayout), INTENT(OUT) :: Layout
    INTEGER(I4B), INTENT(OUT) :: ierr
    Layout=MultiphaseBlockLayout()
    ierr=MultiphaseJacobianInvalidSize
    IF (ncomp<1 .OR. MIN(nexchange,nsurf,npot)<0) RETURN
    IF (WaterIndex<1 .OR. WaterIndex>ncomp) RETURN
    Layout%Pressure=WaterIndex
    Layout%nComponent=ncomp
    Layout%nAuxiliary=nexchange+nsurf+npot+2
    Layout%nEquation=Layout%nComponent+Layout%nAuxiliary+1
    Layout%IonicStrength=ncomp+nexchange+nsurf+npot+1
    Layout%WaterActivity=Layout%IonicStrength+1
    Layout%GasSaturation=Layout%nEquation
    Layout%PhaseRow=Layout%nEquation
    ierr=MultiphaseJacobianOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidLayout(Layout) RESULT(ok)
    TYPE(MultiphaseBlockLayout), INTENT(IN) :: Layout
    ok=Layout%nComponent>=1 .AND. Layout%nAuxiliary>=2 .AND. &
       Layout%nEquation==Layout%nComponent+Layout%nAuxiliary+1 .AND. &
       Layout%Pressure>=1 .AND. Layout%Pressure<=Layout%nComponent .AND. &
       Layout%GasSaturation==Layout%nEquation .AND. &
       Layout%PhaseRow==Layout%nEquation .AND. Layout%WaterActivity==Layout%nEquation-1 .AND. &
       Layout%IonicStrength==Layout%WaterActivity-1
  END FUNCTION

  SUBROUTINE InitializeJacobianDirection(Layout,ngas,Direction,ierr)
    TYPE(MultiphaseBlockLayout), INTENT(IN) :: Layout
    INTEGER(I4B), INTENT(IN) :: ngas
    TYPE(JacobianCellDirection), INTENT(OUT) :: Direction
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,allocError
    ierr=MultiphaseJacobianInvalidSize
    IF (.NOT.ValidLayout(Layout) .OR. ngas<1) RETURN
    nc=Layout%nComponent
    ALLOCATE(Direction%dLiquidComponent(nc),Direction%dGasComponent(nc), &
         Direction%dLiquidDiffusionCoordinate(nc),Direction%dGasMoleFraction(ngas), &
         Direction%dStored(nc),Direction%dTransfer(nc),Direction%dExternal(nc), &
         Direction%dAuxiliaryResidual(Layout%nAuxiliary),STAT=allocError)
    ierr=MultiphaseJacobianKernelFailure
    IF (allocError/=0) RETURN
    Direction%dLiquidComponent=0.0_DP
    Direction%dGasComponent=0.0_DP
    Direction%dLiquidDiffusionCoordinate=0.0_DP
    Direction%dGasMoleFraction=0.0_DP
    Direction%dStored=0.0_DP
    Direction%dTransfer=0.0_DP
    Direction%dExternal=0.0_DP
    Direction%dAuxiliaryResidual=0.0_DP
    ierr=MultiphaseJacobianOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidFaceCell(Cell,nc,ng) RESULT(ok)
    TYPE(JacobianCellState), INTENT(IN) :: Cell
    INTEGER, INTENT(IN) :: nc,ng
    ok=.FALSE.
    IF (.NOT.ALLOCATED(Cell%LiquidComponent) .OR. .NOT.ALLOCATED(Cell%GasComponent) .OR. &
        .NOT.ALLOCATED(Cell%LiquidDiffusionCoordinate) .OR. .NOT.ALLOCATED(Cell%GasMoleFraction)) RETURN
    IF (SIZE(Cell%LiquidComponent)/=nc .OR. SIZE(Cell%GasComponent)/=nc .OR. &
        SIZE(Cell%LiquidDiffusionCoordinate)/=nc .OR. SIZE(Cell%GasMoleFraction)/=ng) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([Cell%Porosity,Cell%GasSaturation,Cell%WaterBasis,Cell%GasMolarDensity, &
         Cell%NormalPermeability,Cell%MolecularLiquid,Cell%MolecularGas, &
         Cell%DispersionLiquid,Cell%DispersionGas]))) RETURN
    IF (Cell%Porosity<0.0_DP .OR. Cell%Porosity>1.0_DP .OR. &
        Cell%GasSaturation<0.0_DP .OR. Cell%GasSaturation>=1.0_DP) RETURN
    IF (Cell%WaterBasis<=0.0_DP .OR. Cell%GasMolarDensity<=0.0_DP) RETURN
    IF (MIN(Cell%NormalPermeability,Cell%MolecularLiquid,Cell%MolecularGas, &
            Cell%DispersionLiquid,Cell%DispersionGas)<0.0_DP) RETURN
    IF (Cell%GasSaturation==0.0_DP .AND. Cell%DispersionGas/=0.0_DP) RETURN
    IF (Cell%Porosity==0.0_DP .AND. (Cell%DispersionLiquid/=0.0_DP .OR. Cell%DispersionGas/=0.0_DP)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(Cell%GasMoleFraction))) RETURN
    IF (ANY(Cell%GasMoleFraction<0.0_DP)) RETURN
    IF (ABS(SUM(Cell%GasMoleFraction)-1.0_DP)>1.0E-10_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidDirection(D,nc,ng,na) RESULT(ok)
    TYPE(JacobianCellDirection), INTENT(IN) :: D
    INTEGER, INTENT(IN) :: nc,ng,na
    ok=.FALSE.
    IF (.NOT.ALLOCATED(D%dLiquidComponent) .OR. .NOT.ALLOCATED(D%dGasComponent) .OR. &
        .NOT.ALLOCATED(D%dLiquidDiffusionCoordinate) .OR. .NOT.ALLOCATED(D%dGasMoleFraction) .OR. &
        .NOT.ALLOCATED(D%dStored) .OR. .NOT.ALLOCATED(D%dTransfer) .OR. &
        .NOT.ALLOCATED(D%dExternal) .OR. .NOT.ALLOCATED(D%dAuxiliaryResidual)) RETURN
    IF (SIZE(D%dLiquidComponent)/=nc .OR. SIZE(D%dGasComponent)/=nc .OR. &
        SIZE(D%dLiquidDiffusionCoordinate)/=nc .OR. SIZE(D%dGasMoleFraction)/=ng .OR. &
        SIZE(D%dStored)/=nc .OR. SIZE(D%dTransfer)/=nc .OR. SIZE(D%dExternal)/=nc .OR. &
        SIZE(D%dAuxiliaryResidual)/=na) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([D%dPorosity,D%dGasSaturation,D%dWaterBasis,D%dGasMolarDensity, &
         D%dNormalPermeability,D%dMolecularLiquid,D%dMolecularGas,D%dDispersionLiquid, &
         D%dDispersionGas,D%dPhaseResidual]))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(D%dAuxiliaryResidual))) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE SUBROUTINE BuildLocalJacobianBlock(Layout,Cell,Directions,CellVolume,TimeStep,Block,ierr)
    TYPE(MultiphaseBlockLayout), INTENT(IN) :: Layout
    TYPE(JacobianCellState), INTENT(IN) :: Cell
    TYPE(JacobianCellDirection), INTENT(IN) :: Directions(:)
    REAL(DP), INTENT(IN) :: CellVolume,TimeStep
    REAL(DP), INTENT(OUT) :: Block(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,neq,k,ng
    INTEGER(I4B) :: status
    REAL(DP) :: dMobile(Layout%nComponent),dTotal(Layout%nComponent),zero(Layout%nComponent)
    Block=0.0_DP
    ierr=MultiphaseJacobianInvalidSize
    IF (.NOT.ValidLayout(Layout)) RETURN
    nc=Layout%nComponent
    neq=Layout%nEquation
    IF (SIZE(Directions)/=neq .OR. ANY(SHAPE(Block)/=[neq,neq])) RETURN
    IF (.NOT.ALLOCATED(Cell%GasMoleFraction)) RETURN
    ng=SIZE(Cell%GasMoleFraction)
    ierr=MultiphaseJacobianInvalidState
    IF (.NOT.ValidFaceCell(Cell,nc,ng)) RETURN
    zero=0.0_DP
    DO k=1,neq
      IF (.NOT.ValidDirection(Directions(k),nc,ng,Layout%nAuxiliary)) RETURN
      ASSOCIATE (D=>Directions(k))
        CALL EvaluateComponentInventoryDifferential(Cell%Porosity,Cell%GasSaturation, &
             Cell%LiquidComponent,Cell%GasComponent,D%dPorosity,D%dGasSaturation, &
             D%dLiquidComponent,D%dGasComponent,D%dStored,dMobile,dTotal,status)
        ierr=MultiphaseJacobianKernelFailure
        IF (status/=MultiphaseResidualOK) RETURN
        CALL EvaluateCellResidualDifferential(CellVolume,TimeStep,dTotal,zero, &
             D%dTransfer,D%dExternal,Block(1:nc,k),status)
        IF (status/=MultiphaseResidualOK) RETURN
        Block(nc+1:neq-1,k)=D%dAuxiliaryResidual
        Block(neq,k)=D%dPhaseResidual
      END ASSOCIATE
      ierr=MultiphaseJacobianInvalidState
    END DO
    ierr=MultiphaseJacobianOK
  END SUBROUTINE

  PURE SUBROUTINE PrepareJacobianFace(Geometry,Left,Right,Stoich,Cache,FaceRate,ierr)
    ! Stoich(gas_species,chemical_component) = mugas; fixed basis.
    ! This prepares the base residual rate and all its face-local
    ! coefficients in exactly the same evaluation and orientation.
    TYPE(DarcyFaceGeometry), INTENT(IN) :: Geometry
    TYPE(JacobianCellState), INTENT(IN) :: Left,Right
    REAL(DP), INTENT(IN) :: Stoich(:,:)
    TYPE(JacobianFaceCache), INTENT(OUT) :: Cache
    REAL(DP), INTENT(OUT) :: FaceRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ng
    INTEGER(I4B) :: status
    REAL(DP) :: wAdv(SIZE(FaceRate)),gAdv(SIZE(FaceRate)),wDiff(SIZE(FaceRate))
    REAL(DP) :: gDiff(SIZE(FaceRate)),molecularRate(SIZE(Stoich,1)),bL,bR

    FaceRate=0.0_DP
    Cache=JacobianFaceCache()
    nc=SIZE(FaceRate)
    ng=SIZE(Stoich,1)
    ierr=MultiphaseJacobianInvalidSize
    IF (nc<1 .OR. ng<1 .OR. SIZE(Stoich,2)/=nc) RETURN
    ierr=MultiphaseJacobianInvalidState
    IF (.NOT.ValidFaceCell(Left,nc,ng) .OR. .NOT.ValidFaceCell(Right,nc,ng)) RETURN
    Cache%Geometry=Geometry
    ierr=MultiphaseJacobianKernelFailure

    CALL ComputeFaceTransmissibility(Geometry,Left%NormalPermeability,Right%NormalPermeability,Cache%Trans,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseDarcyFlux(Geometry,Cache%Trans,Left%Liquid,Right%Liquid,Cache%LiquidFlux,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseDarcyFlux(Geometry,Cache%Trans,Left%Gas,Right%Gas,Cache%GasFlux,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseComponentAdvection(Cache%LiquidFlux,Left%LiquidComponent,Right%LiquidComponent,wAdv,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseComponentAdvection(Cache%GasFlux,Left%GasComponent,Right%GasComponent,gAdv,status)
    IF (status/=MultiphaseFluxOK) RETURN

    CALL EvaluateMillingtonQuirk(Left%Porosity,1.0_DP-Left%GasSaturation,Left%MolecularLiquid,Cache%LiquidLeft,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL EvaluateMillingtonQuirk(Right%Porosity,1.0_DP-Right%GasSaturation,Right%MolecularLiquid,Cache%LiquidRight,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    bL=(Cache%LiquidLeft%Coefficient+Left%DispersionLiquid)*Left%WaterBasis
    bR=(Cache%LiquidRight%Coefficient+Right%DispersionLiquid)*Right%WaterBasis
    CALL ComputeDiffusionConductance(Geometry,bL,bR,Cache%LiquidConductance,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL EvaluateDiffusiveRates(Cache%LiquidConductance,Left%LiquidDiffusionCoordinate, &
         Right%LiquidDiffusionCoordinate,wDiff,status)
    IF (status/=MultiphaseDiffusionOK) RETURN

    CALL EvaluateMillingtonQuirk(Left%Porosity,Left%GasSaturation,Left%MolecularGas,Cache%GasLeft,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL EvaluateMillingtonQuirk(Right%Porosity,Right%GasSaturation,Right%MolecularGas,Cache%GasRight,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    bL=(Cache%GasLeft%Coefficient+Left%DispersionGas)*Left%GasMolarDensity
    bR=(Cache%GasRight%Coefficient+Right%DispersionGas)*Right%GasMolarDensity
    CALL ComputeDiffusionConductance(Geometry,bL,bR,Cache%GasConductance,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL EvaluateDiffusiveRates(Cache%GasConductance,Left%GasMoleFraction,Right%GasMoleFraction,molecularRate,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL MapSpeciesDiffusiveRates(molecularRate,Stoich,gDiff,status)
    IF (status/=MultiphaseDiffusionOK) RETURN

    CALL CombineComponentFaceRates(wAdv,gAdv,wDiff,gDiff,FaceRate,status)
    IF (status/=MultiphaseResidualOK) RETURN
    Cache%Ready=.TRUE.
    ierr=MultiphaseJacobianOK
  END SUBROUTINE

  PURE FUNCTION BasisWeightedDerivative(Properties,dPhi,dS,dMolecular,Dispersion,dDispersion, &
        Basis,dBasis) RESULT(dB)
    TYPE(BulkDiffusionProperties), INTENT(IN) :: Properties
    REAL(DP), INTENT(IN) :: dPhi,dS,dMolecular,Dispersion,dDispersion,Basis,dBasis
    REAL(DP) :: dB
    dB=Basis*(Properties%dCoefficient_dPorosity*dPhi+Properties%dCoefficient_dSaturation*dS+ &
              Properties%dCoefficient_dMolecular*dMolecular+dDispersion) + &
        (Properties%Coefficient+Dispersion)*dBasis
  END FUNCTION

  PURE SUBROUTINE EvaluateFaceJacobianDirection(Layout,Left,Right,dLeft,dRight,Stoich,Cache,dFaceRate,ierr, &
       dLiquidFlux,dGasFlux,dLiquidDiffusion,dGasDiffusion)
    TYPE(MultiphaseBlockLayout), INTENT(IN) :: Layout
    TYPE(JacobianCellState), INTENT(IN) :: Left,Right
    TYPE(JacobianCellDirection), INTENT(IN) :: dLeft,dRight
    REAL(DP), INTENT(IN) :: Stoich(:,:)
    TYPE(JacobianFaceCache), INTENT(IN) :: Cache
    REAL(DP), INTENT(OUT) :: dFaceRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    ! Optional outputs are the SAME directional rates used in the component
    ! balances, for the coupled energy row. Gas diffusion is returned in the
    ! gas SPECIES basis, not mapped to components. Valid only on success.
    TYPE(PhaseDarcyFluxDifferential), INTENT(OUT), OPTIONAL :: dLiquidFlux,dGasFlux
    REAL(DP), INTENT(OUT), OPTIONAL :: dLiquidDiffusion(:),dGasDiffusion(:)
    INTEGER :: nc,ng
    INTEGER(I4B) :: status
    TYPE(PhaseDarcyFluxDifferential) :: dFlux
    REAL(DP) :: dWA(SIZE(dFaceRate)),dGA(SIZE(dFaceRate)),dWD(SIZE(dFaceRate))
    REAL(DP) :: dGD(SIZE(dFaceRate)),dMolecular(SIZE(Stoich,1)),dbL,dbR

    dFaceRate=0.0_DP
    ierr=MultiphaseJacobianInvalidSize
    IF (.NOT.ValidLayout(Layout)) RETURN
    nc=Layout%nComponent
    ng=SIZE(Stoich,1)
    IF (ng<1 .OR. SIZE(Stoich,2)/=nc .OR. SIZE(dFaceRate)/=nc) RETURN
    IF (PRESENT(dLiquidDiffusion)) THEN
      IF (SIZE(dLiquidDiffusion)/=nc) RETURN
    END IF
    IF (PRESENT(dGasDiffusion)) THEN
      IF (SIZE(dGasDiffusion)/=ng) RETURN
    END IF
    ierr=MultiphaseJacobianInvalidState
    IF (.NOT.Cache%Ready) RETURN
    IF (.NOT.ValidFaceCell(Left,nc,ng) .OR. .NOT.ValidFaceCell(Right,nc,ng)) RETURN
    IF (.NOT.ValidDirection(dLeft,nc,ng,Layout%nAuxiliary) .OR. &
        .NOT.ValidDirection(dRight,nc,ng,Layout%nAuxiliary)) RETURN
    ierr=MultiphaseJacobianKernelFailure

    CALL EvaluatePhaseDarcyFluxDifferential(Cache%Geometry,Cache%Trans,Left%Liquid,Right%Liquid, &
         dLeft%dNormalPermeability,dRight%dNormalPermeability,dLeft%dLiquid,dRight%dLiquid,Cache%LiquidFlux,dFlux,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseComponentAdvectionDifferential(Cache%LiquidFlux,dFlux,Left%LiquidComponent, &
         Right%LiquidComponent,dLeft%dLiquidComponent,dRight%dLiquidComponent,dWA,status)
    IF (status/=MultiphaseFluxOK) RETURN
    IF (PRESENT(dLiquidFlux)) dLiquidFlux=dFlux
    CALL EvaluatePhaseDarcyFluxDifferential(Cache%Geometry,Cache%Trans,Left%Gas,Right%Gas, &
         dLeft%dNormalPermeability,dRight%dNormalPermeability,dLeft%dGas,dRight%dGas,Cache%GasFlux,dFlux,status)
    IF (status/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseComponentAdvectionDifferential(Cache%GasFlux,dFlux,Left%GasComponent, &
         Right%GasComponent,dLeft%dGasComponent,dRight%dGasComponent,dGA,status)
    IF (status/=MultiphaseFluxOK) RETURN
    IF (PRESENT(dGasFlux)) dGasFlux=dFlux

    ! S_w = 1 - S_g, so aqueous saturation derivative is NEGATIVE.
    dbL=BasisWeightedDerivative(Cache%LiquidLeft,dLeft%dPorosity,-dLeft%dGasSaturation, &
         dLeft%dMolecularLiquid,Left%DispersionLiquid,dLeft%dDispersionLiquid,Left%WaterBasis,dLeft%dWaterBasis)
    dbR=BasisWeightedDerivative(Cache%LiquidRight,dRight%dPorosity,-dRight%dGasSaturation, &
         dRight%dMolecularLiquid,Right%DispersionLiquid,dRight%dDispersionLiquid,Right%WaterBasis,dRight%dWaterBasis)
    CALL EvaluateDiffusiveRatesDifferential(Cache%LiquidConductance,Left%LiquidDiffusionCoordinate, &
         Right%LiquidDiffusionCoordinate,dbL,dbR,dLeft%dLiquidDiffusionCoordinate, &
         dRight%dLiquidDiffusionCoordinate,dWD,status)
    IF (status/=MultiphaseDiffusionOK) RETURN

    dbL=BasisWeightedDerivative(Cache%GasLeft,dLeft%dPorosity,dLeft%dGasSaturation,dLeft%dMolecularGas, &
         Left%DispersionGas,dLeft%dDispersionGas,Left%GasMolarDensity,dLeft%dGasMolarDensity)
    dbR=BasisWeightedDerivative(Cache%GasRight,dRight%dPorosity,dRight%dGasSaturation,dRight%dMolecularGas, &
         Right%DispersionGas,dRight%dDispersionGas,Right%GasMolarDensity,dRight%dGasMolarDensity)
    CALL EvaluateDiffusiveRatesDifferential(Cache%GasConductance,Left%GasMoleFraction,Right%GasMoleFraction, &
         dbL,dbR,dLeft%dGasMoleFraction,dRight%dGasMoleFraction,dMolecular,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL MapSpeciesDiffusiveRates(dMolecular,Stoich,dGD,status)
    IF (status/=MultiphaseDiffusionOK) RETURN
    CALL CombineComponentFaceRates(dWA,dGA,dWD,dGD,dFaceRate,status)
    IF (status/=MultiphaseResidualOK) RETURN
    IF (PRESENT(dLiquidDiffusion)) dLiquidDiffusion(:)=dWD
    IF (PRESENT(dGasDiffusion)) dGasDiffusion(:)=dMolecular
    ierr=MultiphaseJacobianOK
  END SUBROUTINE

  SUBROUTINE AddInternalFaceJacobian(Layout,Left,Right,LeftDirections,RightDirections,Stoich,Cache, &
        LL,LR,RL,RR,ierr)
    ! LL and RR contain local cell blocks plus previous face contributions.
    ! LR and RL initially zero (or existing contributions to same neighbor).
    ! Fixed boundary/reservoir can use EvaluateFaceJacobianDirection with
    ! zero direction on the reservoir side, scatter ONLY into interior row.
    ! All four matrices must be separate arrays. Cache must correspond to
    ! the current successful base-face evaluation, not an earlier iterate.
    TYPE(MultiphaseBlockLayout), INTENT(IN) :: Layout
    TYPE(JacobianCellState), INTENT(IN) :: Left,Right
    TYPE(JacobianCellDirection), INTENT(IN) :: LeftDirections(:),RightDirections(:)
    REAL(DP), INTENT(IN) :: Stoich(:,:)
    TYPE(JacobianFaceCache), INTENT(IN) :: Cache
    REAL(DP), INTENT(INOUT) :: LL(:,:),LR(:,:),RL(:,:),RR(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,neq,k
    TYPE(JacobianCellDirection) :: ZeroDirection
    REAL(DP) :: dFL(Layout%nComponent,Layout%nEquation),dFR(Layout%nComponent,Layout%nEquation)
    ierr=MultiphaseJacobianInvalidSize
    IF (.NOT.ValidLayout(Layout)) RETURN
    nc=Layout%nComponent
    neq=Layout%nEquation
    IF (SIZE(LeftDirections)/=neq .OR. SIZE(RightDirections)/=neq) RETURN
    IF (ANY(SHAPE(LL)/=[neq,neq]) .OR. ANY(SHAPE(LR)/=[neq,neq]) .OR. &
        ANY(SHAPE(RL)/=[neq,neq]) .OR. ANY(SHAPE(RR)/=[neq,neq])) RETURN
    CALL InitializeJacobianDirection(Layout,INT(SIZE(Stoich,1),I4B),ZeroDirection,ierr)
    IF (ierr/=MultiphaseJacobianOK) RETURN
    DO k=1,neq
      CALL EvaluateFaceJacobianDirection(Layout,Left,Right,LeftDirections(k),ZeroDirection, &
           Stoich,Cache,dFL(:,k),ierr)
      IF (ierr/=MultiphaseJacobianOK) RETURN
      CALL EvaluateFaceJacobianDirection(Layout,Left,Right,ZeroDirection,RightDirections(k), &
           Stoich,Cache,dFR(:,k),ierr)
      IF (ierr/=MultiphaseJacobianOK) RETURN
    END DO
    LL(1:nc,:)=LL(1:nc,:)+dFL
    LR(1:nc,:)=LR(1:nc,:)+dFR
    RL(1:nc,:)=RL(1:nc,:)-dFL
    RR(1:nc,:)=RR(1:nc,:)-dFR
    ierr=MultiphaseJacobianOK
  END SUBROUTINE
END MODULE MultiphaseJacobian
