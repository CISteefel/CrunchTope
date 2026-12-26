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

MODULE MultiphaseAssembly
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseCellReactions, ONLY: CellReactionData,CellReactionResult,EvaluateCellReactions,CellReactionsOK
  USE MultiphaseAqueousKinetics, ONLY: AqueousKineticReaction,AqueousKineticsResult,CombinedCellReactionSources, &
       EvaluateAqueousKinetics,CombineCellReactionSources,AqueousKineticsOK,AqueousRateBiomass
  USE MultiphaseBoundaryConditions, ONLY: PrescribedMultiphaseBoundary,EvaluateMultiphaseBoundary,BoundaryOK
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,EvaluatePhaseDarcyFluxDifferential,MultiphaseFluxOK
  USE MultiphaseDiffusion, ONLY: BulkDiffusionProperties,EvaluateDiffusiveRates, &
       EvaluateDiffusiveRatesDifferential,MultiphaseDiffusionOK
  USE MulticomponentDiffusion, ONLY: SpeciesDiffusionOptions,SpeciesDiffusionFace,ValidateSpeciesDiffusion, &
       PrepareSpeciesDiffusionFace,SpeciesDiffusionFaceDirection,SpeciesDiffusionOK
  USE MultiphaseJacobian, ONLY: JacobianCellState,JacobianCellDirection,JacobianFaceCache, &
       PrepareJacobianFace,EvaluateFaceJacobianDirection,InitializeJacobianDirection,MultiphaseJacobianOK
  USE MultiphaseThermalJacobian, ONLY: MultiphaseThermalLayout,InitializeMultiphaseThermalLayout, &
       BuildThermalLocalJacobianBlock,ThermalJacobianOK
  USE MultiphaseResidual, ONLY: EvaluateCellResidual,MultiphaseResidualOK
  USE EnergyBalance, ONLY: EnergyFaceCache,EnergyFaceRate,EnergyFaceDirection,EnergyCellDirection, &
       PrepareEnergyFace,EvaluateEnergyFaceDifferential,EvaluateEnergyCellResidual,EnergyBalanceOK
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Separate assembly path; no USE or mutation of legacy global arrays.
  ! Orthogonal FV grid, arbitrary connectivity, fixed geometry. Cells use
  ! common component/species ordering. All quantities SI; flat vectors
  ! are cell-major. Rows are original component balances incl. H2O, lnI,
  ! lnaw, phase constraint, energy. Old inventory and old mineral amounts
  ! are fixed for the complete step. No double-counting mineral storage.
  !
  ! Internal face rates computed once (+ left, - right). Right=0 means
  ! prescribed reservoir state; only the left row is assembled. A sealed
  ! boundary has no face. Prescribed integrated external component rates
  ! [mol/s into cell] and heat power [W into cell] are independent of X.
  ! Rate-controlled phase boundaries and conductive/heat-power walls are
  ! evaluated per cell; injection uses fixed feed, extraction current state.
  ! Well-index/BHP controls and the legacy reader mapping come later.
  !
  ! Sparse CSR of CELL blocks: diagonal plus unique neighbors. Duplicate
  ! geometric faces accumulate into the same block. No dense nDof**2
  ! storage. Reuse graph for fixed topology; rebuild if connectivity changes.
  ! Per-cell constitutive workspaces still allocate on trial evaluation.
  ! Fixed scalar cell material coefficients or lagged face-normal K overrides.
  ! Optional MulticomponentDiffusion replaces scalar liquid/gas diffusion
  ! independently. It uses the same species rates in component and energy
  ! rows, with all derivatives scattered once. Existing common-D path is
  ! unchanged when options are OFF. Its component heat weights may not
  ! be combined with species-resolved aqueous enthalpy (no double count).
  ! No biomass rate type 8 in this first production assembly while it is
  ! being reviewed; report it as unsupported, not silently ignore it.
  ! No isotopes, surface/exchange, full dry-out or nonorthogonal tensor
  ! correction. No accepted state is changed on success or failure.

  INTEGER(I4B), PARAMETER, PUBLIC :: AssemblyOK=0,AssemblyInvalidInput=1
  INTEGER(I4B), PARAMETER, PUBLIC :: AssemblyAllocationFailure=2,AssemblyKernelFailure=3,AssemblyUnsupported=4

  TYPE, PUBLIC :: MultiphaseGridCell
    REAL(DP) :: Volume=0.0_DP
    TYPE(CellChemistryData) :: Chemistry
    TYPE(CellReactionData) :: Minerals
    TYPE(AqueousKineticReaction), ALLOCATABLE :: Aqueous(:)
    REAL(DP), ALLOCATABLE :: ExternalComponent(:) ! unallocated means zero
    REAL(DP) :: ExternalPower=0.0_DP
    TYPE(PrescribedMultiphaseBoundary), ALLOCATABLE :: Boundary(:) ! unallocated = none
  END TYPE

  TYPE, PUBLIC :: MultiphaseReservoir
    TYPE(CellChemistryData) :: Chemistry
    REAL(DP), ALLOCATABLE :: X(:) ! prescribed thermochemical state, no Newton rows
  END TYPE

  TYPE, PUBLIC :: MultiphaseGridFace
    INTEGER(I4B) :: Left=0,Right=0,Reservoir=0
    TYPE(DarcyFaceGeometry) :: Geometry
    REAL(DP) :: NormalKLeft=-1.0_DP,NormalKRight=-1.0_DP ! -1: use cell material
  END TYPE

  TYPE, PUBLIC :: MultiphaseGrid
    TYPE(MultiphaseGridCell), ALLOCATABLE :: Cell(:)
    TYPE(MultiphaseGridFace), ALLOCATABLE :: Face(:)
    TYPE(MultiphaseReservoir), ALLOCATABLE :: Reservoir(:)
    REAL(DP), ALLOCATABLE :: LiquidDiffusionHRef(:),LiquidDiffusionCp(:) ! optional, J/mol component, J/mol/K
    REAL(DP) :: LiquidDiffusionTRef=298.15_DP
    TYPE(SpeciesDiffusionOptions) :: Diffusion
  END TYPE

  TYPE, PUBLIC :: MultiphaseAssemblyGraph
    LOGICAL :: Ready=.FALSE.
    TYPE(MultiphaseThermalLayout) :: Layout
    INTEGER(I4B) :: nCell=0,nFace=0,nBlock=0
    INTEGER(I4B), ALLOCATABLE :: RowPointer(:),ColumnCell(:),Diagonal(:),OffLR(:),OffRL(:)
  END TYPE

  TYPE, PUBLIC :: MultiphaseAcceptedInventory
    LOGICAL :: Ready=.FALSE.
    REAL(DP), ALLOCATABLE :: Mobile(:,:),Energy(:) ! mol/m3 bulk, J/m3 bulk
  END TYPE

  TYPE, PUBLIC :: MultiphaseTrialMinerals
    REAL(DP), ALLOCATABLE :: VolumeFraction(:)
    LOGICAL, ALLOCATABLE :: Depleted(:)
  END TYPE

  TYPE, PUBLIC :: MultiphaseAssemblyResult
    LOGICAL :: Ready=.FALSE.,HasJacobian=.FALSE.
    CHARACTER(96) :: FailedKernel=''
    INTEGER(I4B) :: KernelError=0,FailedCell=0,FailedFace=0,FailedReservoir=0,FailedBoundary=0
    REAL(DP), ALLOCATABLE :: Residual(:),Block(:,:,:) ! (equation,variable,CSR block slot)
    TYPE(MultiphaseAcceptedInventory) :: Current
    TYPE(MultiphaseTrialMinerals), ALLOCATABLE :: Minerals(:)
    REAL(DP), ALLOCATABLE :: Transfer(:,:),ReactionHeat(:),FaceComponent(:,:),FaceEnergy(:)
    REAL(DP), ALLOCATABLE :: BoundaryComponent(:,:),BoundaryPower(:) ! integrated INWARD rates per cell
  END TYPE

  TYPE :: FaceEnergyWork
    TYPE(EnergyFaceCache) :: Cache
    TYPE(SpeciesDiffusionFace) :: Species
    REAL(DP), ALLOCATABLE :: GasRate(:),GasH(:),LiquidRate(:),LiquidH(:)
    LOGICAL :: HasLiquidHeat=.FALSE.
  END TYPE

  PUBLIC :: InitializeMultiphaseAssemblyGraph,CaptureMultiphaseInventory,AssembleMultiphase
  PUBLIC :: ApplyMultiphaseJacobian

CONTAINS

  PURE LOGICAL FUNCTION CompatibleChemistry(a,b) RESULT(ok)
    TYPE(CellChemistryData), INTENT(IN) :: a,b
    ok=.FALSE.
    IF (a%WaterIndex/=b%WaterIndex) RETURN
    IF (.NOT.ALLOCATED(a%AqStoich) .OR. .NOT.ALLOCATED(b%AqStoich) .OR. &
        .NOT.ALLOCATED(a%GasStoich) .OR. .NOT.ALLOCATED(b%GasStoich) .OR. &
        .NOT.ALLOCATED(a%SpeciesWeight) .OR. .NOT.ALLOCATED(b%SpeciesWeight) .OR. &
        .NOT.ALLOCATED(a%GasMW) .OR. .NOT.ALLOCATED(b%GasMW) .OR. &
        .NOT.ALLOCATED(a%GasEnthalpyRef) .OR. .NOT.ALLOCATED(b%GasEnthalpyRef) .OR. &
        .NOT.ALLOCATED(a%GasCp) .OR. .NOT.ALLOCATED(b%GasCp)) RETURN
    IF (ANY(SHAPE(a%AqStoich)/=SHAPE(b%AqStoich)) .OR. ANY(SHAPE(a%GasStoich)/=SHAPE(b%GasStoich))) RETURN
    IF (SIZE(a%SpeciesWeight)/=SIZE(b%SpeciesWeight) .OR. SIZE(a%GasMW)/=SIZE(b%GasMW) .OR. &
        SIZE(a%GasEnthalpyRef)/=SIZE(b%GasEnthalpyRef) .OR. SIZE(a%GasCp)/=SIZE(b%GasCp)) RETURN
    IF (ANY(a%AqStoich/=b%AqStoich) .OR. ANY(a%GasStoich/=b%GasStoich) .OR. &
        ANY(a%SpeciesWeight/=b%SpeciesWeight) .OR. ANY(a%GasMW/=b%GasMW) .OR. &
        ANY(a%GasEnthalpyRef/=b%GasEnthalpyRef) .OR. ANY(a%GasCp/=b%GasCp) .OR. &
        a%GasReferenceTemperature/=b%GasReferenceTemperature) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidTopology(g) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    INTEGER :: n,nb,f,nc
    ok=.FALSE.
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face)) RETURN
    n=SIZE(g%Cell)
    IF (n<1) RETURN
    IF (.NOT.ALLOCATED(g%Cell(1)%Chemistry%AqStoich)) RETURN
    nc=SIZE(g%Cell(1)%Chemistry%AqStoich,2)
    IF (nc<1 .OR. nc>HUGE(n)-4) RETURN
    IF (n>HUGE(n)/(nc+4)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(g%Cell%Volume))) RETURN
    IF (ANY(g%Cell%Volume<=0.0_DP)) RETURN
    nb=0
    IF (ALLOCATED(g%Reservoir)) nb=SIZE(g%Reservoir)
    DO f=1,SIZE(g%Face)
      ASSOCIATE(e=>g%Face(f))
        IF (e%Left<1 .OR. e%Left>n .OR. e%Right<0 .OR. e%Right>n .OR. e%Left==e%Right) RETURN
        IF (e%Right==0) THEN
          IF (e%Reservoir<1 .OR. e%Reservoir>nb) RETURN
        ELSE
          IF (e%Reservoir/=0) RETURN
        END IF
        IF (.NOT.ALL(IEEE_IS_FINITE([e%NormalKLeft,e%NormalKRight]))) RETURN
        IF (e%NormalKLeft<0.0_DP .AND. e%NormalKLeft/=-1.0_DP) RETURN
        IF (e%NormalKRight<0.0_DP .AND. e%NormalKRight/=-1.0_DP) RETURN
      END ASSOCIATE
    END DO
    ok=.TRUE.
  END FUNCTION

  PURE INTEGER FUNCTION FindSlot(graph,i,j) RESULT(k)
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    INTEGER, INTENT(IN) :: i,j
    INTEGER :: p
    k=0
    DO p=graph%RowPointer(i),graph%RowPointer(i+1)-1
      IF (graph%ColumnCell(p)==j) THEN
        k=p
        RETURN
      END IF
    END DO
  END FUNCTION

  SUBROUTINE InitializeMultiphaseAssemblyGraph(g,graph,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(OUT) :: graph
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER, ALLOCATABLE :: count(:),ptr(:),cursor(:),tmp(:),uniqueCol(:)
    INTEGER :: n,nf,nc,i,j,k,f,l,r,p,lo,hi,key,last,nUnique,allocError
    ierr=AssemblyInvalidInput
    IF (.NOT.ValidTopology(g)) RETURN
    n=SIZE(g%Cell)
    nf=SIZE(g%Face)
    IF (nf>(HUGE(n)-n-1)/2) RETURN
    nc=SIZE(g%Cell(1)%Chemistry%AqStoich,2)
    CALL InitializeMultiphaseThermalLayout(INT(nc,I4B),0_I4B,0_I4B,0_I4B, &
         g%Cell(1)%Chemistry%WaterIndex,graph%Layout,ierr)
    IF (ierr/=ThermalJacobianOK) THEN
      ierr=AssemblyInvalidInput
      RETURN
    END IF
    ierr=AssemblyAllocationFailure
    ALLOCATE(count(n),ptr(n+1),cursor(n),tmp(n+2*nf),uniqueCol(n+2*nf), &
         graph%RowPointer(n+1),graph%Diagonal(n),graph%OffLR(nf),graph%OffRL(nf),STAT=allocError)
    IF (allocError/=0) RETURN
    count=1
    DO f=1,nf
      l=g%Face(f)%Left
      r=g%Face(f)%Right
      IF (r==0) CYCLE
      count(l)=count(l)+1
      count(r)=count(r)+1
    END DO
    ptr(1)=1
    DO i=1,n
      ptr(i+1)=ptr(i)+count(i)
      tmp(ptr(i))=i
      cursor(i)=ptr(i)+1
    END DO
    DO f=1,nf
      l=g%Face(f)%Left
      r=g%Face(f)%Right
      IF (r==0) CYCLE
      tmp(cursor(l))=r
      cursor(l)=cursor(l)+1
      tmp(cursor(r))=l
      cursor(r)=cursor(r)+1
    END DO
    ! Sort only within each small stencil row, then remove duplicates.
    nUnique=0
    DO i=1,n
      lo=ptr(i)
      hi=ptr(i+1)-1
      DO j=lo+1,hi
        key=tmp(j)
        k=j-1
        DO WHILE(k>=lo)
          IF (tmp(k)<=key) EXIT
          tmp(k+1)=tmp(k)
          k=k-1
        END DO
        tmp(k+1)=key
      END DO
      graph%RowPointer(i)=nUnique+1
      last=0
      DO p=lo,hi
        IF (tmp(p)==last) CYCLE
        last=tmp(p)
        nUnique=nUnique+1
        uniqueCol(nUnique)=last
        IF (last==i) graph%Diagonal(i)=nUnique
      END DO
    END DO
    graph%RowPointer(n+1)=nUnique+1
    ALLOCATE(graph%ColumnCell(nUnique),STAT=allocError)
    IF (allocError/=0) RETURN
    graph%ColumnCell=uniqueCol(:nUnique)
    graph%OffLR=0
    graph%OffRL=0
    DO f=1,nf
      l=g%Face(f)%Left
      r=g%Face(f)%Right
      IF (r==0) CYCLE
      graph%OffLR(f)=FindSlot(graph,l,r)
      graph%OffRL(f)=FindSlot(graph,r,l)
    END DO
    graph%nCell=n
    graph%nFace=nf
    graph%nBlock=nUnique
    graph%Ready=.TRUE.
    ierr=AssemblyOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidGraph(g,graph) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    INTEGER :: n,nf,nc,i,j,lo,hi,l,r,f
    ok=.FALSE.
    IF (.NOT.graph%Ready .OR. .NOT.ValidTopology(g)) RETURN
    n=SIZE(g%Cell)
    nf=SIZE(g%Face)
    nc=SIZE(g%Cell(1)%Chemistry%AqStoich,2)
    IF (graph%nCell/=n .OR. graph%nFace/=nf .OR. graph%Layout%nEquation/=nc+4 .OR. &
        graph%Layout%Isothermal%nComponent/=nc .OR. &
        graph%Layout%Isothermal%Pressure/=g%Cell(1)%Chemistry%WaterIndex) RETURN
    IF (.NOT.ALLOCATED(graph%RowPointer) .OR. .NOT.ALLOCATED(graph%ColumnCell) .OR. &
        .NOT.ALLOCATED(graph%Diagonal) .OR. .NOT.ALLOCATED(graph%OffLR) .OR. .NOT.ALLOCATED(graph%OffRL)) RETURN
    IF (SIZE(graph%RowPointer)/=n+1 .OR. SIZE(graph%ColumnCell)/=graph%nBlock .OR. &
        SIZE(graph%Diagonal)/=n .OR. SIZE(graph%OffLR)/=nf .OR. SIZE(graph%OffRL)/=nf) RETURN
    IF (graph%RowPointer(1)/=1 .OR. graph%RowPointer(n+1)/=graph%nBlock+1) RETURN
    IF (ANY(graph%RowPointer<1) .OR. ANY(graph%RowPointer>graph%nBlock+1)) RETURN
    IF (ANY(graph%ColumnCell<1) .OR. ANY(graph%ColumnCell>n)) RETURN
    DO i=1,n
      lo=graph%RowPointer(i)
      hi=graph%RowPointer(i+1)-1
      IF (lo>hi .OR. graph%Diagonal(i)<lo .OR. graph%Diagonal(i)>hi) RETURN
      IF (graph%ColumnCell(graph%Diagonal(i))/=i) RETURN
      DO j=lo+1,hi
        IF (graph%ColumnCell(j)<=graph%ColumnCell(j-1)) RETURN
      END DO
    END DO
    DO f=1,nf
      l=g%Face(f)%Left
      r=g%Face(f)%Right
      IF (r==0) THEN
        IF (graph%OffLR(f)/=0 .OR. graph%OffRL(f)/=0) RETURN
      ELSE
        IF (FindSlot(graph,l,r)/=graph%OffLR(f) .OR. FindSlot(graph,r,l)/=graph%OffRL(f)) RETURN
        IF (graph%OffLR(f)<=0 .OR. graph%OffRL(f)<=0) RETURN
      END IF
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE CaptureMultiphaseInventory(g,x,old,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    REAL(DP), INTENT(IN) :: x(:)
    TYPE(MultiphaseAcceptedInventory), INTENT(OUT) :: old
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryResult) :: c
    INTEGER :: n,nc,neq,i,off,allocError
    ierr=AssemblyInvalidInput
    IF (.NOT.ValidTopology(g)) RETURN
    n=SIZE(g%Cell)
    nc=SIZE(g%Cell(1)%Chemistry%AqStoich,2)
    neq=nc+4
    IF (SIZE(x)/=n*neq) RETURN
    ierr=AssemblyAllocationFailure
    ALLOCATE(old%Mobile(nc,n),old%Energy(n),STAT=allocError)
    IF (allocError/=0) RETURN
    DO i=1,n
      ierr=AssemblyInvalidInput
      IF (.NOT.CompatibleChemistry(g%Cell(1)%Chemistry,g%Cell(i)%Chemistry)) RETURN
      off=(i-1)*neq
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,x(off+1:off+neq),c,ierr)
      IF (ierr/=CellChemistryOK) THEN
        ierr=AssemblyKernelFailure
        RETURN
      END IF
      old%Mobile(:,i)=c%MobileInventory
      old%Energy(i)=c%EnergyDensity
    END DO
    old%Ready=.TRUE.
    ierr=AssemblyOK
  END SUBROUTINE

  PURE REAL(DP) FUNCTION WeightedDiffDerivative(p,dPhi,dS,dM,disp,dDisp,basis,dBasis) RESULT(v)
    TYPE(BulkDiffusionProperties), INTENT(IN) :: p
    REAL(DP), INTENT(IN) :: dPhi,dS,dM,disp,dDisp,basis,dBasis
    v=basis*(p%dCoefficient_dPorosity*dPhi+p%dCoefficient_dSaturation*dS+p%dCoefficient_dMolecular*dM+dDisp)+ &
      (p%Coefficient+disp)*dBasis
  END FUNCTION

  SUBROUTINE PrepareCoupledFace(g,geom,a,b,ea,eb,cache,ew,mass,energy,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(DarcyFaceGeometry), INTENT(IN) :: geom
    TYPE(JacobianCellState), INTENT(IN) :: a,b
    TYPE(CellChemistryResult), INTENT(IN) :: ea,eb
    TYPE(JacobianFaceCache), INTENT(OUT) :: cache
    TYPE(FaceEnergyWork), INTENT(OUT) :: ew
    REAL(DP), INTENT(OUT) :: mass(:),energy
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(EnergyFaceRate) :: eRate
    REAL(DP) :: tf,power,speciesPower,speciesMass(SIZE(mass))
    INTEGER :: ng,nc,allocError
    ASSOCIATE(ref=>g%Cell(1)%Chemistry)
      nc=SIZE(ref%GasStoich,2)
      ng=SIZE(ref%GasStoich,1)
      CALL PrepareJacobianFace(geom,a,b,ref%GasStoich,cache,mass,ierr)
      IF (ierr/=MultiphaseJacobianOK) RETURN
      ALLOCATE(ew%GasRate(ng),ew%GasH(ng),ew%LiquidRate(nc),ew%LiquidH(nc),STAT=allocError)
      IF (allocError/=0) THEN
        ierr=AssemblyAllocationFailure
        RETURN
      END IF
      tf=0.5_DP*(ea%Energy%TemperatureK+eb%Energy%TemperatureK)
      ew%GasH=ref%GasEnthalpyRef+ref%GasCp*(tf-ref%GasReferenceTemperature)
      CALL EvaluateDiffusiveRates(cache%GasConductance,a%GasMoleFraction,b%GasMoleFraction,ew%GasRate,ierr)
      IF (ierr/=MultiphaseDiffusionOK) RETURN
      power=DOT_PRODUCT(ew%GasRate,ew%GasH)
      ew%HasLiquidHeat=ALLOCATED(g%LiquidDiffusionHRef)
      ew%LiquidH=0.0_DP
      ew%LiquidRate=0.0_DP
      IF (ew%HasLiquidHeat) THEN
        ew%LiquidH=g%LiquidDiffusionHRef+g%LiquidDiffusionCp*(tf-g%LiquidDiffusionTRef)
        CALL EvaluateDiffusiveRates(cache%LiquidConductance,a%LiquidDiffusionCoordinate, &
             b%LiquidDiffusionCoordinate,ew%LiquidRate,ierr)
        IF (ierr/=MultiphaseDiffusionOK) RETURN
        power=power+DOT_PRODUCT(ew%LiquidRate,ew%LiquidH)
      END IF
      IF (g%Diffusion%UseAqueous .OR. g%Diffusion%UseGas) THEN
        ! The selected scalar diffusion coefficient and dispersion were
        ! zeroed on the base-flow copies; the chemistry results retain the full actual states.
        CALL PrepareSpeciesDiffusionFace(g%Diffusion,ref,geom,ea,eb,ew%Species,speciesMass,speciesPower,ierr)
        IF (ierr/=SpeciesDiffusionOK) RETURN
        mass=mass+speciesMass
        power=power+speciesPower
      END IF
    END ASSOCIATE
    CALL PrepareEnergyFace(geom,ea%Energy,eb%Energy,cache%LiquidFlux,cache%GasFlux,power,ew%Cache,eRate,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    energy=eRate%Total
  END SUBROUTINE

  SUBROUTINE CoupledFaceDirection(g,graph,a,b,ea,eb,da,db,eda,edb,cache,ew,jl,jr,dRate,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(JacobianCellState), INTENT(IN) :: a,b
    TYPE(CellChemistryResult), INTENT(IN) :: ea,eb
    TYPE(JacobianCellDirection), INTENT(IN) :: da,db
    TYPE(EnergyCellDirection), INTENT(IN) :: eda,edb
    TYPE(JacobianFaceCache), INTENT(IN) :: cache
    TYPE(FaceEnergyWork), INTENT(IN) :: ew
    INTEGER, INTENT(IN) :: jl,jr
    REAL(DP), INTENT(OUT) :: dRate(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(EnergyFaceDirection) :: dF
    TYPE(EnergyFaceRate) :: dE
    REAL(DP) :: dBL,dBR,dTf,dGas(SIZE(ew%GasRate)),dLiquid(SIZE(ew%LiquidRate))
    REAL(DP) :: dSpeciesMass(graph%Layout%Isothermal%nComponent),dSpeciesPower
    INTEGER :: nc
    nc=graph%Layout%Isothermal%nComponent
    dRate=0.0_DP
    CALL EvaluateFaceJacobianDirection(graph%Layout%Isothermal,a,b,da,db,g%Cell(1)%Chemistry%GasStoich,cache,dRate(:nc),ierr)
    IF (ierr/=MultiphaseJacobianOK) RETURN
    CALL EvaluatePhaseDarcyFluxDifferential(cache%Geometry,cache%Trans,a%Liquid,b%Liquid, &
         da%dNormalPermeability,db%dNormalPermeability,da%dLiquid,db%dLiquid,cache%LiquidFlux,dF%LiquidFlux,ierr)
    IF (ierr/=MultiphaseFluxOK) RETURN
    CALL EvaluatePhaseDarcyFluxDifferential(cache%Geometry,cache%Trans,a%Gas,b%Gas, &
         da%dNormalPermeability,db%dNormalPermeability,da%dGas,db%dGas,cache%GasFlux,dF%GasFlux,ierr)
    IF (ierr/=MultiphaseFluxOK) RETURN
    dTf=0.5_DP*(eda%dTemperatureK+edb%dTemperatureK)
    dBL=WeightedDiffDerivative(cache%GasLeft,da%dPorosity,da%dGasSaturation,da%dMolecularGas, &
         a%DispersionGas,da%dDispersionGas,a%GasMolarDensity,da%dGasMolarDensity)
    dBR=WeightedDiffDerivative(cache%GasRight,db%dPorosity,db%dGasSaturation,db%dMolecularGas, &
         b%DispersionGas,db%dDispersionGas,b%GasMolarDensity,db%dGasMolarDensity)
    CALL EvaluateDiffusiveRatesDifferential(cache%GasConductance,a%GasMoleFraction,b%GasMoleFraction, &
         dBL,dBR,da%dGasMoleFraction,db%dGasMoleFraction,dGas,ierr)
    IF (ierr/=MultiphaseDiffusionOK) RETURN
    dF%dSpeciesEnthalpyRate=DOT_PRODUCT(dGas,ew%GasH)+DOT_PRODUCT(ew%GasRate,g%Cell(1)%Chemistry%GasCp)*dTf
    IF (ew%HasLiquidHeat) THEN
      dBL=WeightedDiffDerivative(cache%LiquidLeft,da%dPorosity,-da%dGasSaturation,da%dMolecularLiquid, &
           a%DispersionLiquid,da%dDispersionLiquid,a%WaterBasis,da%dWaterBasis)
      dBR=WeightedDiffDerivative(cache%LiquidRight,db%dPorosity,-db%dGasSaturation,db%dMolecularLiquid, &
           b%DispersionLiquid,db%dDispersionLiquid,b%WaterBasis,db%dWaterBasis)
      CALL EvaluateDiffusiveRatesDifferential(cache%LiquidConductance,a%LiquidDiffusionCoordinate,b%LiquidDiffusionCoordinate, &
           dBL,dBR,da%dLiquidDiffusionCoordinate,db%dLiquidDiffusionCoordinate,dLiquid,ierr)
      IF (ierr/=MultiphaseDiffusionOK) RETURN
      dF%dSpeciesEnthalpyRate=dF%dSpeciesEnthalpyRate+DOT_PRODUCT(dLiquid,ew%LiquidH)+DOT_PRODUCT(ew%LiquidRate,g%LiquidDiffusionCp)*dTf
    END IF
    IF (g%Diffusion%UseAqueous .OR. g%Diffusion%UseGas) THEN
      CALL SpeciesDiffusionFaceDirection(g%Diffusion,g%Cell(1)%Chemistry,ea,eb,ew%Species,jl,jr, &
           dSpeciesMass,dSpeciesPower,ierr)
      IF (ierr/=SpeciesDiffusionOK) RETURN
      dRate(:nc)=dRate(:nc)+dSpeciesMass
      dF%dSpeciesEnthalpyRate=dF%dSpeciesEnthalpyRate+dSpeciesPower
    END IF
    CALL EvaluateEnergyFaceDifferential(ea%Energy,eb%Energy,eda,edb,ew%Cache,dF,dE,ierr)
    IF (ierr/=EnergyBalanceOK) RETURN
    dRate(graph%Layout%EnergyRow)=dE%Total
  END SUBROUTINE

  SUBROUTINE AssembleMultiphase(g,graph,old,x,dtSec,buildJacobian,r,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAcceptedInventory), INTENT(IN) :: old
    REAL(DP), INTENT(IN) :: x(:),dtSec
    LOGICAL, INTENT(IN) :: buildJacobian
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: r
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryResult), ALLOCATABLE, TARGET :: c(:),boundary(:)
    TYPE(CellChemistryResult), POINTER :: left,right
    TYPE(CellReactionResult) :: mineral
    TYPE(AqueousKineticsResult) :: aqueous
    TYPE(CombinedCellReactionSources) :: source
    TYPE(JacobianCellState) :: flowLeft,flowRight
    TYPE(JacobianCellDirection) :: zero
    TYPE(EnergyCellDirection) :: eZero
    TYPE(JacobianFaceCache) :: cache
    TYPE(FaceEnergyWork) :: ew
    REAL(DP), ALLOCATABLE :: flux(:),dFlux(:),empty(:),external(:)
    REAL(DP), ALLOCATABLE :: boundaryRate(:),dBoundaryRate(:,:),dBoundaryPower(:)
    REAL(DP) :: boundaryPower
    INTEGER :: n,nc,ng,neq,nf,nb,i,j,f,l,rr,off,ol,orr,allocError,b
    ierr=AssemblyInvalidInput
    r%FailedKernel='grid, graph, or accepted inventory'
    IF (.NOT.ValidGraph(g,graph) .OR. .NOT.old%Ready) RETURN
    IF (.NOT.IEEE_IS_FINITE(dtSec) .OR. dtSec<=0.0_DP) RETURN
    n=graph%nCell
    nf=graph%nFace
    nc=graph%Layout%Isothermal%nComponent
    neq=graph%Layout%nEquation
    nb=0
    IF (ALLOCATED(g%Reservoir)) nb=SIZE(g%Reservoir)
    IF (SIZE(x)/=n*neq) RETURN
    IF (.NOT.ALLOCATED(old%Mobile) .OR. .NOT.ALLOCATED(old%Energy)) RETURN
    IF (ANY(SHAPE(old%Mobile)/=[nc,n]) .OR. SIZE(old%Energy)/=n) RETURN
    IF (.NOT.ALLOCATED(g%Cell(1)%Chemistry%GasStoich)) RETURN
    ng=SIZE(g%Cell(1)%Chemistry%GasStoich,1)
    IF (g%Diffusion%UseAqueous .OR. g%Diffusion%UseGas) THEN
      r%FailedKernel='species diffusion options'
      IF (.NOT.ValidateSpeciesDiffusion(g%Diffusion,g%Cell(1)%Chemistry)) RETURN
      IF (g%Diffusion%UseAqueous .AND. ALLOCATED(g%LiquidDiffusionHRef)) RETURN
    END IF
    IF (ALLOCATED(g%LiquidDiffusionHRef) .NEQV. ALLOCATED(g%LiquidDiffusionCp)) RETURN
    IF (ALLOCATED(g%LiquidDiffusionHRef)) THEN
      IF (SIZE(g%LiquidDiffusionHRef)/=nc .OR. SIZE(g%LiquidDiffusionCp)/=nc) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(g%LiquidDiffusionHRef)) .OR. .NOT.ALL(IEEE_IS_FINITE(g%LiquidDiffusionCp)) .OR. &
           .NOT.IEEE_IS_FINITE(g%LiquidDiffusionTRef)) RETURN
      IF (g%LiquidDiffusionTRef<=0.0_DP) RETURN
    END IF
    ierr=AssemblyAllocationFailure
    ALLOCATE(c(n),boundary(nb),r%Residual(n*neq),r%Current%Mobile(nc,n),r%Current%Energy(n),r%Minerals(n), &
         r%Transfer(nc,n),r%ReactionHeat(n),r%FaceComponent(nc,nf),r%FaceEnergy(nf), &
         r%BoundaryComponent(nc,n),r%BoundaryPower(n),boundaryRate(nc),dBoundaryRate(nc,neq), &
         dBoundaryPower(neq),flux(neq),dFlux(neq),empty(nc),external(nc),STAT=allocError)
    IF (allocError/=0) RETURN
    IF (buildJacobian) THEN
      ALLOCATE(r%Block(neq,neq,graph%nBlock),STAT=allocError)
      IF (allocError/=0) RETURN
      r%Block=0.0_DP
      CALL InitializeJacobianDirection(graph%Layout%Isothermal,INT(ng,I4B),zero,r%KernelError)
      IF (r%KernelError/=MultiphaseJacobianOK) RETURN
    END IF
    eZero=EnergyCellDirection()
    r%Residual=0.0_DP
    r%BoundaryComponent=0.0_DP
    r%BoundaryPower=0.0_DP
    empty=0.0_DP
    DO i=1,n
      r%FailedCell=i
      r%FailedKernel='cell component basis / input'
      ierr=AssemblyInvalidInput
      IF (.NOT.CompatibleChemistry(g%Cell(1)%Chemistry,g%Cell(i)%Chemistry)) RETURN
      IF (g%Diffusion%UseAqueous) THEN
        IF (.NOT.ALLOCATED(g%Cell(i)%Chemistry%Charge)) RETURN
        IF (SIZE(g%Cell(i)%Chemistry%Charge)/=SIZE(g%Cell(1)%Chemistry%Charge)) RETURN
        IF (ANY(g%Cell(i)%Chemistry%Charge/=g%Cell(1)%Chemistry%Charge)) RETURN
      END IF
      IF (.NOT.ALLOCATED(g%Cell(i)%Aqueous)) RETURN
      IF (ANY(g%Cell(i)%Aqueous%RateType==AqueousRateBiomass)) THEN
        r%FailedKernel='aqueous biomass type 8 deferred for review'
        ierr=AssemblyUnsupported
        RETURN
      END IF
      external=0.0_DP
      IF (ALLOCATED(g%Cell(i)%ExternalComponent)) THEN
        IF (SIZE(g%Cell(i)%ExternalComponent)/=nc) RETURN
        external=g%Cell(i)%ExternalComponent
      END IF
      off=(i-1)*neq
      ierr=AssemblyKernelFailure
      r%FailedKernel='cell chemistry'
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,x(off+1:off+neq),c(i),r%KernelError)
      IF (r%KernelError/=CellChemistryOK) THEN
        r%FailedKernel='chemistry: '//TRIM(c(i)%FailedKernel)
        r%KernelError=c(i)%KernelError
        RETURN
      END IF
      r%FailedKernel='mineral reactions'
      CALL EvaluateCellReactions(g%Cell(i)%Minerals,c(i),dtSec,mineral,r%KernelError)
      IF (r%KernelError/=CellReactionsOK) THEN
        r%FailedKernel='mineral: '//TRIM(mineral%FailedKernel)
        RETURN
      END IF
      r%FailedKernel='aqueous kinetics'
      CALL EvaluateAqueousKinetics(g%Cell(i)%Aqueous,c(i),aqueous,r%KernelError)
      IF (r%KernelError/=AqueousKineticsOK) THEN
        r%FailedKernel='aqueous: '//TRIM(aqueous%FailedKernel)
        RETURN
      END IF
      r%FailedKernel='combined reaction sources'
      CALL CombineCellReactionSources(c(i),mineral,aqueous,source,r%KernelError)
      IF (r%KernelError/=AqueousKineticsOK) RETURN
      r%Current%Mobile(:,i)=c(i)%MobileInventory
      r%Current%Energy(i)=c(i)%EnergyDensity
      r%Minerals(i)%VolumeFraction=mineral%TrialVolumeFraction
      r%Minerals(i)%Depleted=mineral%Depleted
      r%Transfer(:,i)=source%Transfer
      r%ReactionHeat(i)=source%ReactionHeat
      r%FailedKernel='local mass and energy residuals'
      CALL EvaluateCellResidual(g%Cell(i)%Volume,dtSec,c(i)%MobileInventory,old%Mobile(:,i), &
           empty,source%Transfer,external,r%Residual(off+1:off+nc),r%KernelError)
      IF (r%KernelError/=MultiphaseResidualOK) RETURN
      r%Residual(off+nc+1:off+nc+2)=c(i)%Closure%Residual
      r%Residual(off+graph%Layout%Isothermal%PhaseRow)=c(i)%Phase%ConstraintResidual
      CALL EvaluateEnergyCellResidual(g%Cell(i)%Volume,dtSec,c(i)%EnergyDensity,old%Energy(i), &
           0.0_DP,source%ReactionHeat,g%Cell(i)%ExternalPower,r%Residual(off+neq),r%KernelError)
      IF (r%KernelError/=EnergyBalanceOK) RETURN
      IF (buildJacobian) THEN
        r%FailedKernel='local Jacobian block'
        CALL BuildThermalLocalJacobianBlock(graph%Layout,c(i)%Flow,c(i)%Direction,c(i)%Energy,c(i)%EnergyDirection, &
             g%Cell(i)%Volume,dtSec,r%Block(:,:,graph%Diagonal(i)),r%KernelError)
        IF (r%KernelError/=ThermalJacobianOK) RETURN
      END IF
      IF (ALLOCATED(g%Cell(i)%Boundary)) THEN
        r%FailedKernel='rate or thermal boundary'
        DO b=1,SIZE(g%Cell(i)%Boundary)
          r%FailedBoundary=b
          CALL EvaluateMultiphaseBoundary(g%Cell(i)%Boundary(b),c(i),buildJacobian,boundaryRate, &
               boundaryPower,dBoundaryRate,dBoundaryPower,r%KernelError)
          IF (r%KernelError/=BoundaryOK) RETURN
          r%BoundaryComponent(:,i)=r%BoundaryComponent(:,i)+boundaryRate
          r%BoundaryPower(i)=r%BoundaryPower(i)+boundaryPower
          ! Source is inward; conservative residual contains minus source.
          ! Only component balances and energy change, not chemical closures.
          r%Residual(off+1:off+nc)=r%Residual(off+1:off+nc)-boundaryRate
          r%Residual(off+neq)=r%Residual(off+neq)-boundaryPower
          IF (buildJacobian) THEN
            r%Block(:nc,:,graph%Diagonal(i))=r%Block(:nc,:,graph%Diagonal(i))-dBoundaryRate
            r%Block(neq,:,graph%Diagonal(i))=r%Block(neq,:,graph%Diagonal(i))-dBoundaryPower
          END IF
        END DO
      END IF
      r%FailedBoundary=0
    END DO
    r%FailedCell=0
    DO i=1,nb
      r%FailedReservoir=i
      r%FailedKernel='prescribed reservoir state'
      ierr=AssemblyInvalidInput
      IF (.NOT.CompatibleChemistry(g%Cell(1)%Chemistry,g%Reservoir(i)%Chemistry)) RETURN
      IF (g%Diffusion%UseAqueous) THEN
        IF (.NOT.ALLOCATED(g%Reservoir(i)%Chemistry%Charge)) RETURN
        IF (SIZE(g%Reservoir(i)%Chemistry%Charge)/=SIZE(g%Cell(1)%Chemistry%Charge)) RETURN
        IF (ANY(g%Reservoir(i)%Chemistry%Charge/=g%Cell(1)%Chemistry%Charge)) RETURN
      END IF
      IF (.NOT.ALLOCATED(g%Reservoir(i)%X)) RETURN
      IF (SIZE(g%Reservoir(i)%X)/=neq) RETURN
      ierr=AssemblyKernelFailure
      CALL EvaluateCellChemistry(g%Reservoir(i)%Chemistry,g%Reservoir(i)%X,boundary(i),r%KernelError)
      IF (r%KernelError/=CellChemistryOK) RETURN
    END DO
    r%FailedReservoir=0
    DO f=1,nf
      r%FailedFace=f
      r%FailedKernel='internal or reservoir face'
      ierr=AssemblyKernelFailure
      l=g%Face(f)%Left
      rr=g%Face(f)%Right
      left=>c(l)
      IF (rr>0) THEN
        right=>c(rr)
      ELSE
        right=>boundary(g%Face(f)%Reservoir)
      END IF
      flowLeft=left%Flow
      flowRight=right%Flow
      ! Disable selected original diffusion terms on copies ONLY.
      ! Advection and the true phase states remain unchanged.
      IF (g%Diffusion%UseAqueous) THEN
        flowLeft%MolecularLiquid=0.0_DP
        flowRight%MolecularLiquid=0.0_DP
        flowLeft%DispersionLiquid=0.0_DP
        flowRight%DispersionLiquid=0.0_DP
      END IF
      IF (g%Diffusion%UseGas) THEN
        flowLeft%MolecularGas=0.0_DP
        flowRight%MolecularGas=0.0_DP
        flowLeft%DispersionGas=0.0_DP
        flowRight%DispersionGas=0.0_DP
      END IF
      IF (g%Face(f)%NormalKLeft>=0.0_DP) flowLeft%NormalPermeability=g%Face(f)%NormalKLeft
      IF (g%Face(f)%NormalKRight>=0.0_DP) flowRight%NormalPermeability=g%Face(f)%NormalKRight
      ! K derivatives remain zero because K is lagged throughout.
      flux=0.0_DP
      CALL PrepareCoupledFace(g,g%Face(f)%Geometry,flowLeft,flowRight,left,right,cache,ew, &
           flux(:nc),flux(neq),r%KernelError)
      IF (r%KernelError/=0) RETURN
      r%FaceComponent(:,f)=flux(:nc)
      r%FaceEnergy(f)=flux(neq)
      ol=(l-1)*neq
      r%Residual(ol+1:ol+neq)=r%Residual(ol+1:ol+neq)+flux
      IF (rr>0) THEN
        orr=(rr-1)*neq
        r%Residual(orr+1:orr+neq)=r%Residual(orr+1:orr+neq)-flux
      END IF
      IF (buildJacobian) THEN
        r%FailedKernel='face Jacobian blocks'
        DO j=1,neq
          CALL CoupledFaceDirection(g,graph,flowLeft,flowRight,left,right,left%Direction(j),zero, &
               left%EnergyDirection(j),eZero,cache,ew,j,0,dFlux,r%KernelError)
          IF (r%KernelError/=0) RETURN
          r%Block(:,j,graph%Diagonal(l))=r%Block(:,j,graph%Diagonal(l))+dFlux
          IF (rr==0) CYCLE ! prescribed reservoir owns no unknowns
          r%Block(:,j,graph%OffRL(f))=r%Block(:,j,graph%OffRL(f))-dFlux
          CALL CoupledFaceDirection(g,graph,flowLeft,flowRight,left,right,zero,right%Direction(j), &
               eZero,right%EnergyDirection(j),cache,ew,0,j,dFlux,r%KernelError)
          IF (r%KernelError/=0) RETURN
          r%Block(:,j,graph%OffLR(f))=r%Block(:,j,graph%OffLR(f))+dFlux
          r%Block(:,j,graph%Diagonal(rr))=r%Block(:,j,graph%Diagonal(rr))-dFlux
        END DO
      END IF
    END DO
    r%FailedFace=0
    r%FailedKernel='finite residual and Jacobian'
    ierr=AssemblyKernelFailure
    IF (.NOT.ALL(IEEE_IS_FINITE(r%Residual))) RETURN
    IF (buildJacobian) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(r%Block))) RETURN
    END IF
    r%Current%Ready=.TRUE.
    r%Ready=.TRUE.
    r%HasJacobian=buildJacobian
    r%FailedKernel=''
    r%KernelError=0
    ierr=AssemblyOK
  END SUBROUTINE

  SUBROUTINE ApplyMultiphaseJacobian(graph,r,x,y,ierr)
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    REAL(DP), INTENT(IN) :: x(:)
    REAL(DP), INTENT(OUT) :: y(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,neq,i,j,k,oi,oj
    y=0.0_DP
    ierr=AssemblyInvalidInput
    IF (.NOT.graph%Ready .OR. .NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    IF (.NOT.ALLOCATED(r%Block)) RETURN
    n=graph%nCell
    neq=graph%Layout%nEquation
    IF (SIZE(x)/=n*neq .OR. SIZE(y)/=n*neq .OR. ANY(SHAPE(r%Block)/=[neq,neq,graph%nBlock])) RETURN
    DO i=1,n
      oi=(i-1)*neq
      DO k=graph%RowPointer(i),graph%RowPointer(i+1)-1
        j=graph%ColumnCell(k)
        oj=(j-1)*neq
        y(oi+1:oi+neq)=y(oi+1:oi+neq)+MATMUL(r%Block(:,:,k),x(oj+1:oj+neq))
      END DO
    END DO
    IF (.NOT.ALL(IEEE_IS_FINITE(y))) RETURN
    ierr=AssemblyOK
  END SUBROUTINE
END MODULE MultiphaseAssembly
