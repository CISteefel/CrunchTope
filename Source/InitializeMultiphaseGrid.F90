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

MODULE InitializeMultiphaseGrid
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE MultiphaseCellChemistry, ONLY: CellChemistryData, CellChemistryResult, EvaluateCellChemistry, CellChemistryOK
  USE MultiphaseCellReactions, ONLY: CellReactionResult, EvaluateCellReactions, CellReactionsOK
  USE MultiphaseAqueousKinetics, ONLY: AqueousKineticsResult, EvaluateAqueousKinetics, AqueousKineticsOK
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,FaceTransmissibility,ComputeFaceTransmissibility,MultiphaseFluxOK
  USE MultiphaseBoundaryConditions, ONLY: PrescribedMultiphaseBoundary,CaptureLiquidBoundaryFeed, &
       BuildGasBoundaryFeed,BuildLiquidPressureBoundaryFeed,BuildGasPressureBoundaryFeed,BoundaryOK
  USE CapillaryProperties, ONLY: CapillaryParameterSet
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyResult,MultiphaseAssemblyGraph, &
       MultiphaseGridFace,MultiphaseReservoir,InitializeMultiphaseAssemblyGraph, &
       CaptureMultiphaseInventory,AssembleMultiphase,AssemblyOK
  USE InitializeMultiphaseChemistry, ONLY: MultiphaseConditionSeed,InitialChemistryOptions, &
       InitialChemistryDiagnostic,InitializeCellCondition,InitChemistryOK
  USE InitializeMultiphase, ONLY: MultiphaseInitialState,InitialGridDiagnostic,InitializeMultiphaseGridState,InitGridOK
  USE MultiphaseLegacyInput, ONLY: LegacyConditionTable,LegacyMineralEquilibria,LegacyInputDiagnostic, &
       BuildLegacyConditionSeed,LegacyInputOK
  IMPLICIT NONE
  PRIVATE

  ! Adapter from interior-only legacy spatial arrays to the independent
  ! finite-volume grid. No mutation of legacy arrays, no global USE flow.
  ! SI: grid widths m, intrinsic permeability m2, pressure Pa, gravity
  ! m/s2 projected onto positive coordinate axes. Legacy temperature deg C.
  ! dx/dy are separable; dz may vary vertically, not horizontally within
  ! a layer. Only full orthogonal Cartesian grids and prescribed exterior
  ! reservoir states; omitted exterior faces have zero ALL fluxes.
  ! All interior faces remain present even for zero intrinsic K.
  ! The caller must explicitly confirm no unsupported physics/topology
  ! and no kinetic reactions or external sources for this first adapter.
  ! Aqueous speciation/mineral equilibrium INITIAL constraints remain valid.
  ! Cell material templates contain complete constitutive data; overwrite
  ! porosity and normal K from the spatial arrays. Directional K is taken
  ! from raw cell values, NOT already-harmonically averaged face values.
  ! Uniform material template numbering is independent of jinit chemistry.
  ! No conversion from hydraulic head, bar, or permeability in darcies here.

  INTEGER(I4B), PARAMETER, PUBLIC :: GridPressureAbsolutePa=1,GridPressureGaugePa=2
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyGridOK=0,LegacyGridInvalid=1,LegacyGridUnsupported=2
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyGridAllocation=3,LegacyGridSeedFailure=4,LegacyGridInitialization=5,LegacyGridIO=6
  REAL(DP), PARAMETER :: LayerTolerance=1.0E-10_DP

  TYPE, PUBLIC :: LegacyGridBoundary
    INTEGER(I4B) :: CellXYZ(3)=0
    INTEGER(I4B) :: Side=0 ! -/+1 x, -/+2 y, -/+3 z, outward
    INTEGER(I4B) :: Condition=0
    REAL(DP) :: PressurePa=0.0_DP,LiquidSaturation=1.0_DP,TemperatureC=25.0_DP
    REAL(DP) :: NormalPermeability=-1.0_DP ! -1 uses owner cell; explicit nonnegative boundary K
  END TYPE

  TYPE, PUBLIC :: PreparedBoundaryZoneFace
    INTEGER(I4B) :: CellXYZ(3)=0,Side=0,Zone=0
    INTEGER(I4B) :: LiquidCondition=0,GasCondition=0
    INTEGER(I4B) :: LiquidDiffusionCondition=0,GasDiffusionCondition=0
    REAL(DP) :: LiquidFlux=0.0_DP,GasFlux=0.0_DP ! signed Darcy velocity m/s into domain
    REAL(DP) :: LiquidPressurePa=0.0_DP,GasPressurePa=0.0_DP
    LOGICAL :: LiquidOutflow=.FALSE.,GasOutflow=.FALSE.
    REAL(DP) :: HeatFlux=0.0_DP,TemperatureK=0.0_DP ! W/m2 inward or wall K
  END TYPE

  TYPE, PUBLIC :: LegacyGridDiagnostic
    CHARACTER(100) :: FailedStage=''
    INTEGER(I4B) :: CellXYZ(3)=0,BoundaryIndex=0,KernelError=0,FailedCell=0,FailedFace=0
    TYPE(LegacyInputDiagnostic) :: Input
    TYPE(InitialGridDiagnostic) :: Initialization
  END TYPE

  PUBLIC :: InitializeLegacyCartesianGrid,InitializePreparedCartesianGrid,AuditPreparedGridAssembly,AuditPreparedReactionAssembly
  PUBLIC :: CheckPreparedHydraulicRecords,ReadPreparedExteriorRecords,AttachPreparedExterior,AuditPreparedOpenAssembly
  PUBLIC :: ReadPreparedBoundaryZones,AttachPreparedBoundaryZones

CONTAINS

  PURE INTEGER FUNCTION CellNumber(q,n) RESULT(id)
    INTEGER, INTENT(IN) :: q(3),n(3)
    id=q(1)+n(1)*((q(2)-1)+n(2)*(q(3)-1))
  END FUNCTION

  PURE FUNCTION CellWidths(q,dx,dy,dz) RESULT(w)
    INTEGER, INTENT(IN) :: q(3)
    REAL(DP), INTENT(IN) :: dx(:),dy(:),dz(:,:,:)
    REAL(DP) :: w(3)
    w=[dx(q(1)),dy(q(2)),dz(1,1,q(3))]
  END FUNCTION

  PURE REAL(DP) FUNCTION FaceArea(w,axis) RESULT(a)
    REAL(DP), INTENT(IN) :: w(3)
    INTEGER, INTENT(IN) :: axis
    a=w(MOD(axis,3)+1)*w(MOD(axis+1,3)+1)
  END FUNCTION

  PURE REAL(DP) FUNCTION NormalK(q,axis,kx,ky,kz) RESULT(v)
    INTEGER, INTENT(IN) :: q(3),axis
    REAL(DP), INTENT(IN) :: kx(:,:,:),ky(:,:,:),kz(:,:,:)
    SELECT CASE(axis)
    CASE(1)
      v=kx(q(1),q(2),q(3))
    CASE(2)
      v=ky(q(1),q(2),q(3))
    CASE DEFAULT
      v=kz(q(1),q(2),q(3))
    END SELECT
  END FUNCTION

  SUBROUTINE InitializeLegacyCartesianGrid(dx,dy,dz,jinit,por,kx,ky,kz,pressure,sw,temperatureC, &
       gravity,pressureDatum,referencePressurePa,materials,materialIndex,table,gasNames,minerals,boundaries, &
       nonreacting,unsupportedTopology,options,g,state,diagnostic,ierr)
    REAL(DP), INTENT(IN) :: dx(:),dy(:),dz(:,:,:),por(:,:,:),kx(:,:,:),ky(:,:,:),kz(:,:,:)
    REAL(DP), INTENT(IN) :: pressure(:,:,:),sw(:,:,:),temperatureC(:,:,:),gravity(3),referencePressurePa
    INTEGER(I4B), INTENT(IN) :: jinit(:,:,:),materialIndex(:,:,:),pressureDatum
    TYPE(CellChemistryData), INTENT(IN) :: materials(:)
    TYPE(LegacyConditionTable), INTENT(IN) :: table
    CHARACTER(*), INTENT(IN) :: gasNames(:)
    TYPE(LegacyMineralEquilibria), INTENT(IN) :: minerals
    TYPE(LegacyGridBoundary), INTENT(IN) :: boundaries(:)
    LOGICAL, INTENT(IN) :: nonreacting,unsupportedTopology
    TYPE(InitialChemistryOptions), INTENT(IN) :: options
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr

    TYPE(MultiphaseGrid) :: work
    TYPE(MultiphaseInitialState) :: initial
    TYPE(MultiphaseConditionSeed), ALLOCATABLE :: seeds(:),reservoirSeeds(:)
    TYPE(FaceTransmissibility) :: trans
    LOGICAL, ALLOCATABLE :: seen(:,:)
    INTEGER :: n(3),q(3),qr(3),i,j,k,id,ir,m,axis,f,b,side,slot,nc,allocError
    INTEGER(INT64) :: ncell,nface
    INTEGER(I4B) :: status
    REAL(DP) :: w(3),wr(3),offset,p,kface

    ierr=LegacyGridUnsupported
    diagnostic%FailedStage='unsupported reactions, sources or grid/boundary topology'
    IF (.NOT.nonreacting .OR. unsupportedTopology) RETURN
    ierr=LegacyGridInvalid
    diagnostic%FailedStage='interior array shapes'
    n=SHAPE(jinit)
    IF (ANY(n<1) .OR. SIZE(dx)/=n(1) .OR. SIZE(dy)/=n(2)) RETURN
    IF (ANY(SHAPE(dz)/=n) .OR. ANY(SHAPE(por)/=n) .OR. ANY(SHAPE(kx)/=n) .OR. &
        ANY(SHAPE(ky)/=n) .OR. ANY(SHAPE(kz)/=n) .OR. ANY(SHAPE(pressure)/=n) .OR. &
        ANY(SHAPE(sw)/=n) .OR. ANY(SHAPE(temperatureC)/=n) .OR. ANY(SHAPE(materialIndex)/=n)) RETURN
    ncell=SIZE(jinit,KIND=INT64)
    ! Guard subsequent integer indexing, CSR block and DOF counts.
    IF (ncell>INT(HUGE(1),INT64)/8) RETURN
    nface=INT(n(1)-1,INT64)*n(2)*n(3)+INT(n(2)-1,INT64)*n(1)*n(3)+ &
          INT(n(3)-1,INT64)*n(1)*n(2)+SIZE(boundaries,KIND=INT64)
    IF (ncell+2*nface>INT(HUGE(1),INT64)-1) RETURN
    diagnostic%FailedStage='grid width or nonfinite spatial property'
    IF (.NOT.ALL(IEEE_IS_FINITE(dx)) .OR. .NOT.ALL(IEEE_IS_FINITE(dy)) .OR. .NOT.ALL(IEEE_IS_FINITE(dz))) RETURN
    IF (MIN(MINVAL(dx),MINVAL(dy),MINVAL(dz))<2.0E-20_DP) RETURN
    IF (MAX(MAXVAL(dx),MAXVAL(dy),MAXVAL(dz))>1.0E10_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(por)) .OR. .NOT.ALL(IEEE_IS_FINITE(kx)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(ky)) .OR. .NOT.ALL(IEEE_IS_FINITE(kz)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(pressure)) .OR. .NOT.ALL(IEEE_IS_FINITE(sw)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(temperatureC)) .OR. .NOT.ALL(IEEE_IS_FINITE(gravity))) RETURN
    IF (ANY(por<=0.0_DP) .OR. ANY(por>1.0_DP) .OR. ANY(kx<0.0_DP) .OR. &
        ANY(ky<0.0_DP) .OR. ANY(kz<0.0_DP)) RETURN
    IF (MAX(MAXVAL(kx),MAXVAL(ky),MAXVAL(kz),MAXVAL(ABS(pressure)),MAXVAL(ABS(gravity)))>1.0E20_DP) RETURN
    diagnostic%FailedStage='nonconforming horizontal layer thickness'
    DO k=1,n(3)
      IF (ANY(ABS(dz(:,:,k)-dz(1,1,k))>LayerTolerance*dz(1,1,k))) THEN
        diagnostic%CellXYZ=[1,1,k]
        ierr=LegacyGridUnsupported
        RETURN
      END IF
    END DO
    diagnostic%FailedStage='pressure datum'
    IF (.NOT.IEEE_IS_FINITE(referencePressurePa)) RETURN
    IF (ABS(referencePressurePa)>1.0E20_DP) RETURN
    offset=0.0_DP
    SELECT CASE(pressureDatum)
    CASE(GridPressureAbsolutePa)
      IF (referencePressurePa/=0.0_DP) RETURN
    CASE(GridPressureGaugePa)
      IF (referencePressurePa<=0.0_DP) RETURN
      offset=referencePressurePa
    CASE DEFAULT
      RETURN
    END SELECT
    diagnostic%FailedStage='material index or component basis'
    IF (SIZE(materials)<1) RETURN
    IF (ANY(materialIndex<1) .OR. ANY(materialIndex>SIZE(materials))) RETURN
    IF (.NOT.table%Ready .OR. .NOT.ALLOCATED(table%Guess)) RETURN
    nc=SIZE(table%Guess,1)
    IF (nc<1) RETURN
    IF (ncell*(INT(nc,INT64)+4)>INT(HUGE(1),INT64)) RETURN

    ierr=LegacyGridAllocation
    diagnostic%FailedStage='allocate grid and seeds'
    ALLOCATE(work%Cell(INT(ncell)),work%Face(INT(nface)),work%Reservoir(SIZE(boundaries)), &
         seeds(INT(ncell)),reservoirSeeds(SIZE(boundaries)),seen(6,INT(ncell)),STAT=allocError)
    IF (allocError/=0) RETURN
    seen=.FALSE.
    f=0
    DO k=1,n(3)
      DO j=1,n(2)
        DO i=1,n(1)
          q=[i,j,k]
          id=CellNumber(q,n)
          diagnostic%CellXYZ=q
          w=CellWidths(q,dx,dy,dz)
          m=materialIndex(i,j,k)
          work%Cell(id)%Volume=PRODUCT(w)
          work%Cell(id)%Chemistry=materials(m)
          work%Cell(id)%Chemistry%Porosity=por(i,j,k)
          work%Cell(id)%Chemistry%NormalPermeability=kx(i,j,k)
          diagnostic%FailedStage='allocate empty kinetic reaction model'
          ierr=LegacyGridAllocation
          ALLOCATE(work%Cell(id)%Minerals%Mineral(0),work%Cell(id)%Minerals%Mechanism(0), &
               work%Cell(id)%Minerals%Stoich(0,nc),work%Cell(id)%Minerals%Log10K(0), &
               work%Cell(id)%Minerals%Fit(0,5),work%Cell(id)%Aqueous(0),STAT=allocError)
          IF (allocError/=0) RETURN
          p=pressure(i,j,k)+offset
          diagnostic%FailedStage='cell absolute pressure or condition seed'
          ierr=LegacyGridSeedFailure
          CALL BuildLegacyConditionSeed(table,jinit(i,j,k),work%Cell(id)%Chemistry,gasNames,minerals,p, &
               sw(i,j,k),temperatureC(i,j,k),seeds(id),diagnostic%Input,status)
          IF (status/=LegacyInputOK) THEN
            diagnostic%KernelError=status
            RETURN
          END IF
          diagnostic%FailedStage='internal face transmissibility'
          ierr=LegacyGridInvalid
          DO axis=1,3
            IF (q(axis)==n(axis)) CYCLE
            qr=q
            qr(axis)=qr(axis)+1
            ir=CellNumber(qr,n)
            wr=CellWidths(qr,dx,dy,dz)
            f=f+1
            work%Face(f)%Left=id
            work%Face(f)%Right=ir
            work%Face(f)%Geometry=DarcyFaceGeometry(FaceArea(w,axis),0.5_DP*w(axis),0.5_DP*wr(axis),gravity(axis))
            work%Face(f)%NormalKLeft=NormalK(q,axis,kx,ky,kz)
            work%Face(f)%NormalKRight=NormalK(qr,axis,kx,ky,kz)
            CALL ComputeFaceTransmissibility(work%Face(f)%Geometry,work%Face(f)%NormalKLeft, &
                 work%Face(f)%NormalKRight,trans,status)
            IF (status/=MultiphaseFluxOK) THEN
              diagnostic%KernelError=status
              RETURN
            END IF
          END DO
        END DO
      END DO
    END DO

    DO b=1,SIZE(boundaries)
      q=boundaries(b)%CellXYZ
      side=boundaries(b)%Side
      diagnostic%CellXYZ=q
      diagnostic%BoundaryIndex=b
      diagnostic%FailedStage='invalid, nonexterior or duplicate boundary'
      ierr=LegacyGridInvalid
      IF (ANY(q<1) .OR. ANY(q>n) .OR. side==0 .OR. side<-3 .OR. side>3) RETURN
      axis=ABS(side)
      IF (side<0 .AND. q(axis)/=1) RETURN
      IF (side>0 .AND. q(axis)/=n(axis)) RETURN
      id=CellNumber(q,n)
      slot=2*axis
      IF (side<0) slot=slot-1
      IF (seen(slot,id)) RETURN
      seen(slot,id)=.TRUE.
      diagnostic%FailedStage='boundary pressure or permeability'
      IF (.NOT.ALL(IEEE_IS_FINITE([boundaries(b)%PressurePa,boundaries(b)%NormalPermeability]))) RETURN
      IF (ABS(boundaries(b)%PressurePa)>1.0E20_DP) RETURN
      kface=boundaries(b)%NormalPermeability
      IF (kface==-1.0_DP) kface=NormalK(q,axis,kx,ky,kz)
      IF (kface<0.0_DP .OR. kface>1.0E20_DP) RETURN
      w=CellWidths(q,dx,dy,dz)
      f=f+1
      work%Face(f)%Left=id
      work%Face(f)%Right=0
      work%Face(f)%Reservoir=b
      ! Prescribed boundary state lives at the physical surface, not a
      ! ghost cell center. Its material follows the adjacent interior cell.
      work%Face(f)%Geometry=DarcyFaceGeometry(FaceArea(w,axis),0.5_DP*w(axis),0.0_DP, &
           REAL(SIGN(1,side),DP)*gravity(axis))
      work%Face(f)%NormalKLeft=kface
      work%Face(f)%NormalKRight=kface
      CALL ComputeFaceTransmissibility(work%Face(f)%Geometry,kface,kface,trans,status)
      IF (status/=MultiphaseFluxOK) THEN
        diagnostic%KernelError=status
        RETURN
      END IF
      work%Reservoir(b)%Chemistry=work%Cell(id)%Chemistry
      p=boundaries(b)%PressurePa+offset
      diagnostic%FailedStage='reservoir absolute pressure or condition seed'
      ierr=LegacyGridSeedFailure
      CALL BuildLegacyConditionSeed(table,boundaries(b)%Condition,work%Reservoir(b)%Chemistry,gasNames,minerals,p, &
           boundaries(b)%LiquidSaturation,boundaries(b)%TemperatureC,reservoirSeeds(b),diagnostic%Input,status)
      IF (status/=LegacyInputOK) THEN
        diagnostic%KernelError=status
        RETURN
      END IF
    END DO
    diagnostic%BoundaryIndex=0
    diagnostic%CellXYZ=0
    diagnostic%FailedStage='grid state and accepted inventories'
    ierr=LegacyGridInitialization
    CALL InitializeMultiphaseGridState(work,seeds,reservoirSeeds,options,initial,diagnostic%Initialization,status)
    IF (status/=InitGridOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    ! Only publish a complete, consistent grid and accepted initial state.
    g=work
    state=initial
    diagnostic%FailedStage=''
    ierr=LegacyGridOK
  END SUBROUTINE InitializeLegacyCartesianGrid
  SUBROUTINE InitializePreparedCartesianGrid(dx,dy,dz,volume,por,kx,ky,kz,capillary,reference, &
       xCell,mobile,energy,gravity,g,state,diagnostic,ierr)
    ! Second entry point for the live reader: chemistry and thermodynamic
    ! phase equilibrium have already converged for every interior cell.
    ! Do not reconstruct condition seeds or repeat the initial Newton solve.
    ! Closed internal graph only; reservoirs, fixed-cell constraints,
    ! mineral stocks and kinetic/source terms must be attached separately
    ! BEFORE the caller enables time integration.
    REAL(DP), INTENT(IN) :: dx(:),dy(:),dz(:,:,:),volume(:),por(:,:,:),kx(:,:,:),ky(:,:,:),kz(:,:,:)
    TYPE(CapillaryParameterSet), INTENT(IN) :: capillary(:,:,:)
    TYPE(CellChemistryData), INTENT(IN) :: reference
    REAL(DP), INTENT(IN) :: xCell(:,:),mobile(:,:),energy(:),gravity(3)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseGrid) :: work
    TYPE(MultiphaseInitialState) :: initial
    TYPE(FaceTransmissibility) :: trans
    INTEGER :: n(3),q(3),qr(3),i,j,k,id,ir,axis,f,nc,neq,ios
    INTEGER(INT64) :: ncell,nface
    INTEGER(I4B) :: status
    REAL(DP) :: w(3),wr(3),v

    ierr=LegacyGridInvalid
    diagnostic%FailedStage='prepared Cartesian dimensions and component basis'
    n=SHAPE(por)
    IF (ANY(n<1) .OR. SIZE(dx)/=n(1) .OR. SIZE(dy)/=n(2)) RETURN
    IF (ANY(SHAPE(dz)/=n) .OR. ANY(SHAPE(kx)/=n) .OR. ANY(SHAPE(ky)/=n) .OR. &
         ANY(SHAPE(kz)/=n) .OR. ANY(SHAPE(capillary)/=n)) RETURN
    ncell=SIZE(por,KIND=INT64)
    IF (ncell>INT(HUGE(1),INT64)/8) RETURN
    nface=INT(n(1)-1,INT64)*n(2)*n(3)+INT(n(2)-1,INT64)*n(1)*n(3)+ &
         INT(n(3)-1,INT64)*n(1)*n(2)
    IF (ncell+2*nface>INT(HUGE(1),INT64)-1) RETURN
    IF (.NOT.ALLOCATED(reference%AqStoich) .OR. .NOT.ALLOCATED(reference%GasStoich)) RETURN
    nc=SIZE(reference%AqStoich,2)
    IF (nc<1 .OR. nc>HUGE(nc)-4) RETURN
    neq=nc+4
    IF (ncell*INT(neq,INT64)>INT(HUGE(1),INT64)) RETURN
    IF (reference%WaterIndex<1 .OR. reference%WaterIndex>nc) RETURN
    IF (SIZE(reference%GasStoich,2)/=nc) RETURN
    IF (SIZE(volume)/=INT(ncell) .OR. SIZE(energy)/=INT(ncell)) RETURN
    IF (ANY(SHAPE(xCell)/=[neq,INT(ncell)]) .OR. ANY(SHAPE(mobile)/=[nc,INT(ncell)])) RETURN
    diagnostic%FailedStage='nonfinite or invalid prepared cell properties'
    IF (.NOT.ALL(IEEE_IS_FINITE(dx)) .OR. .NOT.ALL(IEEE_IS_FINITE(dy)) .OR. &
         .NOT.ALL(IEEE_IS_FINITE(dz)) .OR. .NOT.ALL(IEEE_IS_FINITE(volume))) RETURN
    IF (MIN(MINVAL(dx),MINVAL(dy),MINVAL(dz))<2.0E-20_DP .OR. ANY(volume<=0.0_DP)) RETURN
    IF (MAX(MAXVAL(dx),MAXVAL(dy),MAXVAL(dz))>1.0E10_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(por)) .OR. .NOT.ALL(IEEE_IS_FINITE(kx)) .OR. &
         .NOT.ALL(IEEE_IS_FINITE(ky)) .OR. .NOT.ALL(IEEE_IS_FINITE(kz)) .OR. &
         .NOT.ALL(IEEE_IS_FINITE(gravity))) RETURN
    IF (ANY(por<=0.0_DP) .OR. ANY(por>1.0_DP) .OR. &
         ANY(kx<0.0_DP) .OR. ANY(ky<0.0_DP) .OR. ANY(kz<0.0_DP)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(xCell)) .OR. .NOT.ALL(IEEE_IS_FINITE(mobile)) .OR. &
         .NOT.ALL(IEEE_IS_FINITE(energy))) RETURN
    diagnostic%FailedStage='nonconforming horizontal layer thickness'
    DO k=1,n(3)
      IF (ANY(ABS(dz(:,:,k)-dz(1,1,k))>LayerTolerance*dz(1,1,k))) THEN
        diagnostic%CellXYZ=[1,1,k]
        ierr=LegacyGridUnsupported
        RETURN
      END IF
    END DO

    ierr=LegacyGridAllocation
    diagnostic%FailedStage='allocate prepared internal grid'
    ALLOCATE(work%Cell(INT(ncell)),work%Face(INT(nface)),work%Reservoir(0), &
         initial%X(INT(ncell)*neq),STAT=ios)
    IF (ios/=0) RETURN
    f=0
    DO k=1,n(3)
      DO j=1,n(2)
        DO i=1,n(1)
          q=[i,j,k]
          id=CellNumber(q,n)
          diagnostic%CellXYZ=q
          w=CellWidths(q,dx,dy,dz)
          v=PRODUCT(w)
          diagnostic%FailedStage='prepared cell volume consistency'
          ierr=LegacyGridInvalid
          IF (ABS(v-volume(id))>LayerTolerance*MAX(v,volume(id))) RETURN
          work%Cell(id)%Volume=volume(id)
          work%Cell(id)%Chemistry=reference
          work%Cell(id)%Chemistry%Porosity=por(i,j,k)
          work%Cell(id)%Chemistry%NormalPermeability=kx(i,j,k)
          work%Cell(id)%Chemistry%Capillary=capillary(i,j,k)
          ! Explicitly empty kinetics for an assembly diagnostic only.
          ! Never interpret this as a production nonreacting input deck.
          diagnostic%FailedStage='allocate empty reaction model for assembly diagnostic'
          ierr=LegacyGridAllocation
          ALLOCATE(work%Cell(id)%Minerals%Mineral(0),work%Cell(id)%Minerals%Mechanism(0), &
               work%Cell(id)%Minerals%Stoich(0,nc),work%Cell(id)%Minerals%Log10K(0), &
               work%Cell(id)%Minerals%Fit(0,5),work%Cell(id)%Aqueous(0),STAT=ios)
          IF (ios/=0) RETURN
          initial%X((id-1)*neq+1:id*neq)=xCell(:,id)
          diagnostic%FailedStage='prepared internal face geometry and normal K'
          ierr=LegacyGridInvalid
          DO axis=1,3
            IF (q(axis)==n(axis)) CYCLE
            qr=q
            qr(axis)=qr(axis)+1
            ir=CellNumber(qr,n)
            wr=CellWidths(qr,dx,dy,dz)
            f=f+1
            work%Face(f)%Left=id
            work%Face(f)%Right=ir
            work%Face(f)%Geometry=DarcyFaceGeometry(FaceArea(w,axis),0.5_DP*w(axis),0.5_DP*wr(axis),gravity(axis))
            work%Face(f)%NormalKLeft=NormalK(q,axis,kx,ky,kz)
            work%Face(f)%NormalKRight=NormalK(qr,axis,kx,ky,kz)
            CALL ComputeFaceTransmissibility(work%Face(f)%Geometry,work%Face(f)%NormalKLeft, &
                 work%Face(f)%NormalKRight,trans,status)
            IF (status/=MultiphaseFluxOK) THEN
              diagnostic%KernelError=status
              RETURN
            END IF
          END DO
        END DO
      END DO
    END DO
    diagnostic%CellXYZ=0
    IF (f/=INT(nface)) RETURN
    ierr=LegacyGridInitialization
    diagnostic%FailedStage='prepared block-CSR graph'
    CALL InitializeMultiphaseAssemblyGraph(work,initial%Graph,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    diagnostic%FailedStage='prepared accepted inventory'
    CALL CaptureMultiphaseInventory(work,initial%X,initial%Old,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    ! Re-evaluate the constitutive quantities through the assembly
    ! interface, and check they match the independently captured values.
    diagnostic%FailedStage='prepared and assembly inventories disagree'
    IF (ANY(ABS(initial%Old%Mobile-mobile)>1.0E-10_DP*MAX(1.0E-20_DP,ABS(initial%Old%Mobile),ABS(mobile)))) RETURN
    IF (ANY(ABS(initial%Old%Energy-energy)>1.0E-10_DP*MAX(1.0_DP,ABS(initial%Old%Energy),ABS(energy)))) RETURN
    initial%Ready=.TRUE.
    g=work
    state=initial
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE InitializePreparedCartesianGrid

  SUBROUTINE AuditPreparedGridAssembly(g,state,componentNames,diagnostic,ierr)
    ! A diagnostic evaluation at X_new = X_old, not a timestep.
    ! Storage differences are zero; every component/energy residual is
    ! the discrete divergence of signed internal face rates. Return the
    ! full analytical sparse Jacobian but do not solve for a Newton step.
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    CHARACTER(*), INTENT(IN) :: componentNames(:)
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseAssemblyResult) :: r
    TYPE(FaceTransmissibility) :: trans
    INTEGER(I4B) :: status
    INTEGER :: u,ios,cs,nc,neq,ncell,nface,i,j,f,q,off
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    CHARACTER(80) :: label

    ierr=LegacyGridInvalid
    diagnostic%FailedStage='prepared assembly audit readiness'
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    ncell=state%Graph%nCell
    nface=state%Graph%nFace
    IF (SIZE(componentNames)/=nc .OR. neq/=nc+4) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face)) RETURN
    IF (SIZE(g%Cell)/=ncell .OR. SIZE(g%Face)/=nface) RETURN
    IF (ALLOCATED(g%Reservoir)) THEN
      IF (SIZE(g%Reservoir)/=0) RETURN
    END IF
    IF (ANY(g%Face%Right<=0)) RETURN
    DO i=1,ncell
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mineral) .OR. .NOT.ALLOCATED(g%Cell(i)%Aqueous)) RETURN
      IF (SIZE(g%Cell(i)%Minerals%Mineral)/=0 .OR. SIZE(g%Cell(i)%Aqueous)/=0) RETURN
      IF (ALLOCATED(g%Cell(i)%ExternalComponent) .OR. g%Cell(i)%ExternalPower/=0.0_DP) RETURN
    END DO
    ierr=LegacyGridInitialization
    diagnostic%FailedStage='initial sparse finite-volume assembly'
    CALL AssembleMultiphase(g,state%Graph,state%Old,state%X,1.0_DP,.TRUE.,r,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%FailedStage=r%FailedKernel
      diagnostic%KernelError=r%KernelError
      diagnostic%FailedCell=r%FailedCell
      diagnostic%FailedFace=r%FailedFace
      RETURN
    END IF
    IF (.NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    diagnostic%FailedStage='unexpected source or changed storage in assembly audit'
    IF (ANY(r%Transfer/=0.0_DP) .OR. ANY(r%ReactionHeat/=0.0_DP)) RETURN
    IF (ANY(r%Current%Mobile/=state%Old%Mobile) .OR. ANY(r%Current%Energy/=state%Old%Energy)) RETURN

    ierr=LegacyGridIO
    diagnostic%FailedStage='write internal face geometry/energy audit'
    OPEN(NEWUNIT=u,FILE='multiphase-fv-faces.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'face'//tab//'left'//tab//'right'//tab//'area_m2'//tab// &
         'left_distance_m'//tab//'right_distance_m'//tab//'gravity_m_s2'//tab// &
         'k_left_m2'//tab//'k_right_m2'//tab//'transmissibility_m3'//tab//'energy_W'
    IF (ios==0) THEN
      DO f=1,nface
        ASSOCIATE(e=>g%Face(f))
          CALL ComputeFaceTransmissibility(e%Geometry,e%NormalKLeft,e%NormalKRight,trans,status)
          IF (status/=MultiphaseFluxOK) THEN
            CLOSE(u,IOSTAT=cs)
            diagnostic%FailedFace=f
            diagnostic%KernelError=status
            RETURN
          END IF
          WRITE(u,'(I0,2(A,I0),8(A,ES25.16E3))',IOSTAT=ios) f,tab,e%Left,tab,e%Right, &
               tab,e%Geometry%Area,tab,e%Geometry%LeftDistance,tab,e%Geometry%RightDistance, &
               tab,e%Geometry%GravityNormal,tab,e%NormalKLeft,tab,e%NormalKRight, &
               tab,e%Geometry%Area*trans%PerArea,tab,r%FaceEnergy(f)
        END ASSOCIATE
        IF (ios/=0) EXIT
      END DO
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios/=0 .OR. cs/=0) RETURN

    diagnostic%FailedStage='write internal component-rate audit'
    OPEN(NEWUNIT=u,FILE='multiphase-fv-component-rates.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'face'//tab//'component'//tab//'rate_mol_s'
    IF (ios==0) THEN
      DO f=1,nface
        DO j=1,nc
          WRITE(u,'(I0,A,A,A,ES25.16E3)',IOSTAT=ios) f,tab,TRIM(componentNames(j)),tab,r%FaceComponent(j,f)
          IF (ios/=0) EXIT
        END DO
        IF (ios/=0) EXIT
      END DO
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios/=0 .OR. cs/=0) RETURN

    diagnostic%FailedStage='write finite-volume residual audit'
    OPEN(NEWUNIT=u,FILE='multiphase-fv-residual.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'cell'//tab//'row'//tab//'equation'//tab//'residual'
    IF (ios==0) THEN
      DO i=1,ncell
        off=(i-1)*neq
        DO j=1,neq
          IF (j<=nc) THEN
            label=componentNames(j)
          ELSE
            SELECT CASE(j-nc)
            CASE(1)
              label='ln_I'
            CASE(2)
              label='ln_aw'
            CASE(3)
              label='phase'
            CASE(4)
              label='energy'
            END SELECT
          END IF
          WRITE(u,'(I0,A,I0,A,A,A,ES25.16E3)',IOSTAT=ios) i,tab,j,tab,TRIM(label),tab,r%Residual(off+j)
          IF (ios/=0) EXIT
        END DO
        IF (ios/=0) EXIT
      END DO
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios/=0 .OR. cs/=0) RETURN

    diagnostic%FailedStage='write sparse Jacobian block graph audit'
    OPEN(NEWUNIT=u,FILE='multiphase-fv-graph.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'row_cell'//tab//'column_cell'//tab//'block_index'//tab//'max_abs_entry'
    IF (ios==0) THEN
      DO i=1,ncell
        DO q=state%Graph%RowPointer(i),state%Graph%RowPointer(i+1)-1
          WRITE(u,'(I0,2(A,I0),A,ES25.16E3)',IOSTAT=ios) i,tab,state%Graph%ColumnCell(q), &
               tab,q,tab,MAXVAL(ABS(r%Block(:,:,q)))
          IF (ios/=0) EXIT
        END DO
        IF (ios/=0) EXIT
      END DO
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios/=0 .OR. cs/=0) RETURN
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE AuditPreparedGridAssembly

  SUBROUTINE AuditPreparedReactionAssembly(g,state,componentNames,mineralNames,diagnostic,ierr)
    ! Diagnostic at accepted fluid state, with a ONE SECOND trial
    ! mineral inventory update. Do not commit that update or solve.
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    CHARACTER(*), INTENT(IN) :: componentNames(:),mineralNames(:)
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseAssemblyResult) :: r
    TYPE(CellChemistryResult) :: c
    TYPE(CellReactionResult) :: m
    TYPE(AqueousKineticsResult) :: a
    INTEGER(I4B) :: status
    INTEGER :: i,j,k,l,f,nc,neq,ncell,nm,np,na,off,u(5),ios,cs
    REAL(DP) :: net
    REAL(DP), PARAMETER :: dtSec=1.0_DP
    CHARACTER, PARAMETER :: tab=ACHAR(9)

    ierr=LegacyGridInvalid
    diagnostic%FailedStage='reactive assembly audit readiness'
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    ncell=state%Graph%nCell
    nm=SIZE(mineralNames)
    IF (SIZE(componentNames)/=nc .OR. neq/=nc+4) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face)) RETURN
    IF (SIZE(g%Cell)/=ncell .OR. ncell<1) RETURN
    IF (ANY(g%Face%Right<=0)) RETURN
    DO i=1,ncell
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mineral) .OR. &
          .NOT.ALLOCATED(g%Cell(i)%Minerals%Mechanism) .OR. .NOT.ALLOCATED(g%Cell(i)%Aqueous)) RETURN
      IF (SIZE(g%Cell(i)%Minerals%Mineral)/=nm) RETURN
      IF (ALLOCATED(g%Cell(i)%ExternalComponent) .OR. g%Cell(i)%ExternalPower/=0.0_DP) RETURN
    END DO
    ierr=LegacyGridInitialization
    diagnostic%FailedStage='reacting sparse assembly'
    CALL AssembleMultiphase(g,state%Graph,state%Old,state%X,dtSec,.TRUE.,r,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%FailedStage=r%FailedKernel
      diagnostic%KernelError=r%KernelError
      diagnostic%FailedCell=r%FailedCell
      diagnostic%FailedFace=r%FailedFace
      RETURN
    END IF
    IF (.NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(r%Block)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Residual))) RETURN
    diagnostic%FailedStage='reactive diagnostic changed accepted fluid storage'
    IF (ANY(r%Current%Mobile/=state%Old%Mobile) .OR. ANY(r%Current%Energy/=state%Old%Energy)) RETURN

    ! Repeat only the local source evaluation for transparent audit
    ! output; compare it to what the actual sparse assembler used.
    ierr=LegacyGridIO
    diagnostic%FailedStage='open reactive assembly audit files'
    u=0
    OPEN(NEWUNIT=u(1),FILE='multiphase-reactive-minerals.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GO TO 900
    OPEN(NEWUNIT=u(2),FILE='multiphase-reactive-paths.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GO TO 900
    OPEN(NEWUNIT=u(3),FILE='multiphase-reactive-stoich.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GO TO 900
    OPEN(NEWUNIT=u(4),FILE='multiphase-reactive-sources.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GO TO 900
    OPEN(NEWUNIT=u(5),FILE='multiphase-reactive-energy.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GO TO 900
    WRITE(u(1),'(A)',IOSTAT=ios) 'cell'//tab//'mineral'//tab//'old_vf'//tab//'trial_vf'//tab// &
         'molar_volume_m3_mol'//tab//'rate_mol_m3_s'
    IF (ios/=0) GO TO 900
    WRITE(u(2),'(A)',IOSTAT=ios) 'cell'//tab//'path'//tab//'mineral'//tab//'k25_mol_m2_s'//tab// &
         'base_area_m2_m3'//tab//'reactive_area_m2_m3'//tab//'ln_omega'//tab//'rate_mol_m3_s'
    IF (ios/=0) GO TO 900
    WRITE(u(3),'(A)',IOSTAT=ios) 'path'//tab//'component'//tab//'coefficient'
    IF (ios/=0) GO TO 900
    WRITE(u(4),'(A)',IOSTAT=ios) 'cell'//tab//'component'//tab//'mineral_transfer'//tab//'aqueous_transfer'//tab// &
         'total_transfer'//tab//'residual'
    IF (ios/=0) GO TO 900
    WRITE(u(5),'(A)',IOSTAT=ios) 'cell'//tab//'reaction_heat_W_m3'//tab//'residual_W'
    IF (ios/=0) GO TO 900

    np=SIZE(g%Cell(1)%Minerals%Mechanism)
    na=SIZE(g%Cell(1)%Aqueous)
    DO i=1,ncell
      diagnostic%FailedCell=i
      diagnostic%FailedStage='repeat local chemistry and kinetic evaluation'
      ierr=LegacyGridInitialization
      off=(i-1)*neq
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,state%X(off+1:off+neq),c,status)
      IF (status/=CellChemistryOK) THEN
        diagnostic%KernelError=status
        GO TO 900
      END IF
      CALL EvaluateCellReactions(g%Cell(i)%Minerals,c,dtSec,m,status)
      IF (status/=CellReactionsOK) THEN
        diagnostic%KernelError=status
        GO TO 900
      END IF
      CALL EvaluateAqueousKinetics(g%Cell(i)%Aqueous,c,a,status)
      IF (status/=AqueousKineticsOK) THEN
        diagnostic%KernelError=status
        GO TO 900
      END IF
      diagnostic%FailedStage='reaction source or trial mineral mismatch'
      IF (SIZE(m%Rates)/=np .OR. SIZE(g%Cell(i)%Aqueous)/=na) GO TO 900
      IF (ANY(r%Transfer(:,i)/=m%Transfer+a%Transfer)) GO TO 900
      IF (r%ReactionHeat(i)/=m%ReactionHeat+a%ReactionHeat) GO TO 900
      IF (ANY(r%Minerals(i)%VolumeFraction/=m%TrialVolumeFraction)) GO TO 900

      ierr=LegacyGridIO
      diagnostic%FailedStage='write reactive assembly audit'
      ASSOCIATE(mdl=>g%Cell(i)%Minerals)
        DO k=1,nm
          net=SUM(m%Rates,MASK=mdl%Mechanism%MineralIndex==k)
          WRITE(u(1),'(I0,A,A,4(A,ES25.16E3))',IOSTAT=ios) i,tab,TRIM(mineralNames(k)), &
               tab,mdl%Mineral(k)%OldVolumeFraction,tab,m%TrialVolumeFraction(k), &
               tab,mdl%Mineral(k)%MolarVolume,tab,net
          IF (ios/=0) GO TO 900
        END DO
        DO k=1,np
          l=mdl%Mechanism(k)%MineralIndex
          WRITE(u(2),'(I0,A,I0,A,A,5(A,ES25.16E3))',IOSTAT=ios) i,tab,k,tab,TRIM(mineralNames(l)), &
               tab,mdl%Mechanism(k)%Law%Rate25,tab,mdl%Mechanism(k)%BaseArea,tab,m%ReactiveArea(k), &
               tab,m%LnOmega(k),tab,m%Rates(k)
          IF (ios/=0) GO TO 900
          IF (i==1) THEN
            DO j=1,nc
              WRITE(u(3),'(I0,A,A,A,ES25.16E3)',IOSTAT=ios) k,tab,TRIM(componentNames(j)),tab,mdl%Stoich(k,j)
              IF (ios/=0) GO TO 900
            END DO
          ELSE
            IF (ANY(mdl%Stoich(k,:)/=g%Cell(1)%Minerals%Stoich(k,:))) THEN
              ierr=LegacyGridInitialization
              diagnostic%FailedStage='inconsistent mineral component basis'
              GO TO 900
            END IF
          END IF
        END DO
      END ASSOCIATE
      DO j=1,nc
        WRITE(u(4),'(I0,A,A,4(A,ES25.16E3))',IOSTAT=ios) i,tab,TRIM(componentNames(j)), &
             tab,m%Transfer(j),tab,a%Transfer(j),tab,r%Transfer(j,i),tab,r%Residual(off+j)
        IF (ios/=0) GO TO 900
      END DO
      WRITE(u(5),'(I0,2(A,ES25.16E3))',IOSTAT=ios) i,tab,r%ReactionHeat(i),tab,r%Residual(off+neq)
      IF (ios/=0) GO TO 900
    END DO
    ierr=LegacyGridOK
900 CONTINUE
    DO f=1,SIZE(u)
      IF (u(f)==0) CYCLE
      CLOSE(u(f),IOSTAT=cs)
      IF (cs/=0) ierr=LegacyGridIO
    END DO
    IF (ierr==LegacyGridOK) diagnostic=LegacyGridDiagnostic()
  END SUBROUTINE AuditPreparedReactionAssembly

  PURE FUNCTION LowerBoundaryWord(word) RESULT(out)
    CHARACTER(*), INTENT(IN) :: word
    CHARACTER(LEN(word)) :: out
    INTEGER :: i,c
    out=word
    DO i=1,LEN(word)
      c=IACHAR(word(i:i))
      IF (c>=IACHAR('A') .AND. c<=IACHAR('Z')) out(i:i)=ACHAR(c+32)
    END DO
  END FUNCTION

  SUBROUTINE CheckPreparedHydraulicRecords(unit,diagnostic,ierr)
    ! For this diagnostic, absolute pressures and saturations come from
    ! the explicit multiphase initial-phase file. Reject conflicting
    ! legacy hydraulic controls instead of silently discarding them.
    INTEGER, INTENT(IN) :: unit
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER(4096) :: line
    CHARACTER(256) :: keyword,direction
    INTEGER :: ios,comment,ng
    REAL(DP) :: angles(3)
    ierr=LegacyGridInvalid
    diagnostic%FailedStage='read FLOW records for explicit multiphase boundary diagnostic'
    ng=0
    REWIND(unit,IOSTAT=ios)
    IF (ios/=0) RETURN
    DO
      READ(unit,'(A)',IOSTAT=ios) line
      IF (IS_IOSTAT_END(ios)) EXIT
      IF (ios/=0) RETURN
      comment=INDEX(line,'!')
      IF (comment>0) line(comment:)=' '
      IF (LEN_TRIM(line)==0) CYCLE
      keyword=''
      READ(line,*,IOSTAT=ios) keyword
      IF (ios/=0) RETURN
      SELECT CASE(LowerBoundaryWord(TRIM(keyword)))
      CASE('end')
        EXIT
      CASE('boundary_condition','pressure','initialize_hydrostatic','read_richards_ic_file', &
           'read_pressurefile','read_pressure_file')
        diagnostic%FailedStage='conflicting legacy hydraulic control: '//TRIM(keyword)
        ierr=LegacyGridUnsupported
        RETURN
      CASE('gravity')
        diagnostic%FailedStage='explicit legacy gravity angles and orientation required'
        ng=ng+1
        IF (ng/=1) RETURN
        direction=''
        READ(line,*,IOSTAT=ios) keyword,angles,direction
        IF (ios/=0) RETURN
        IF (.NOT.ALL(IEEE_IS_FINITE(angles)) .OR. ANY(ABS(angles)>360.0_DP)) RETURN
        IF (LowerBoundaryWord(TRIM(direction))/='up' .AND. LowerBoundaryWord(TRIM(direction))/='down') RETURN
      END SELECT
    END DO
    diagnostic%FailedStage='explicit legacy gravity record required'
    IF (ng/=1) RETURN
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE CheckPreparedHydraulicRecords

  SUBROUTINE ReadPreparedExteriorRecords(unit,n,names,confirmSealed,codes,conditions,diagnostic,ierr)
    ! Parse the conventional six-face BOUNDARY_CONDITIONS block already
    ! extracted by readblock. Unlike read_bound, do not access the
    ! obsolete speciation or ghost-cell concentration arrays.
    INTEGER, INTENT(IN) :: unit
    INTEGER(I4B), INTENT(IN) :: n(3)
    CHARACTER(*), INTENT(IN) :: names(:)
    LOGICAL, INTENT(IN) :: confirmSealed
    INTEGER(I4B), INTENT(OUT) :: codes(6),conditions(6)
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER(4096) :: line
    CHARACTER(256) :: side,name,kind,extra
    CHARACTER(7), PARAMETER :: sides(6)=[CHARACTER(7)::'x_begin','x_end','y_begin','y_end','z_begin','z_end']
    INTEGER :: ios,comment,slot,axis,j,k,matches

    ierr=LegacyGridInvalid
    diagnostic%FailedStage='conventional chemical exterior records'
    codes=0
    conditions=0
    IF (ANY(n<1) .OR. SIZE(names)<1) RETURN
    REWIND(unit,IOSTAT=ios)
    IF (ios/=0) RETURN
    DO
      READ(unit,'(A)',IOSTAT=ios) line
      IF (IS_IOSTAT_END(ios)) EXIT
      IF (ios/=0) RETURN
      comment=INDEX(line,'!')
      IF (comment>0) line(comment:)=' '
      IF (LEN_TRIM(line)==0) CYCLE
      side=''
      READ(line,*,IOSTAT=ios) side
      IF (ios/=0) RETURN
      side=LowerBoundaryWord(side)
      IF (side=='boundary_conditions') CYCLE
      IF (side=='end') EXIT
      slot=0
      DO k=1,6
        IF (side==sides(k)) slot=k
      END DO
      diagnostic%BoundaryIndex=slot
      diagnostic%FailedStage='unsupported boundary zone, record or singleton axis'
      IF (slot==0) RETURN
      axis=(slot+1)/2
      IF (n(axis)==1 .OR. codes(slot)/=0) RETURN
      name=''
      kind=''
      extra=''
      READ(line,*,IOSTAT=ios) side,name,kind
      IF (ios/=0 .OR. name=='' .OR. kind=='') RETURN
      READ(line,*,IOSTAT=ios) side,name,kind,extra
      IF (ios>=0) RETURN
      diagnostic%FailedStage='unknown or ambiguous boundary condition name'
      matches=0
      DO j=1,SIZE(names)
        IF (LowerBoundaryWord(TRIM(name))==LowerBoundaryWord(TRIM(names(j)))) THEN
          conditions(slot)=j
          matches=matches+1
        END IF
      END DO
      IF (matches/=1) RETURN
      SELECT CASE(LowerBoundaryWord(TRIM(kind)))
      CASE('dirichlet','first')
        codes(slot)=1
      CASE('flux','second','neumann')
        diagnostic%FailedStage='Flux is not automatically sealed; require explicit opt-in'
        IF (.NOT.confirmSealed) RETURN
        codes(slot)=2
      CASE DEFAULT
        diagnostic%FailedStage='unsupported chemical exterior type'
        RETURN
      END SELECT
    END DO
    diagnostic%FailedStage='missing exterior record on active axis'
    DO axis=1,3
      IF (n(axis)>1 .AND. ANY(codes(2*axis-1:2*axis)==0)) RETURN
    END DO
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE ReadPreparedExteriorRecords

  SUBROUTINE AttachPreparedExterior(dx,dy,dz,kx,ky,kz,gravity,codes,conditions,seeds,fixed,g,state,diagnostic,ierr)
    ! Append prescribed reservoirs at the actual physical boundary,
    ! not at ghost-cell centers. Omitted faces are exactly sealed.
    ! The interior X, inventory, material and kinetic data are untouched.
    REAL(DP), INTENT(IN) :: dx(:),dy(:),dz(:,:,:),kx(:,:,:),ky(:,:,:),kz(:,:,:),gravity(3)
    INTEGER(I4B), INTENT(IN) :: codes(6),conditions(6)
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seeds(:)
    LOGICAL, INTENT(IN) :: fixed(:,:,:)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseGrid) :: work
    TYPE(MultiphaseAssemblyGraph) :: graph
    TYPE(MultiphaseGridFace), ALLOCATABLE :: faces(:)
    TYPE(MultiphaseReservoir), ALLOCATABLE :: reservoirs(:)
    TYPE(InitialChemistryOptions) :: options
    TYPE(InitialChemistryDiagnostic) :: initDiag
    TYPE(FaceTransmissibility) :: trans
    INTEGER :: n(3),slot,axis,side,q(3),qr(3),i,j,k,id,f,b,oldFaces,neq,nr,ios,cond
    INTEGER(INT64) :: countFaces
    INTEGER(I4B) :: status
    REAL(DP) :: width(3),kface

    ierr=LegacyGridInvalid
    diagnostic%FailedStage='prepared boundary dimensions and state'
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face) .OR. .NOT.ALLOCATED(g%Reservoir)) RETURN
    n=SHAPE(dz)
    IF (ANY(n<1) .OR. SIZE(dx)/=n(1) .OR. SIZE(dy)/=n(2)) RETURN
    IF (ANY(SHAPE(kx)/=n) .OR. ANY(SHAPE(ky)/=n) .OR. ANY(SHAPE(kz)/=n) .OR. ANY(SHAPE(fixed)/=n)) RETURN
    IF (SIZE(g%Cell)/=SIZE(dz) .OR. SIZE(g%Reservoir)/=0 .OR. ANY(g%Face%Right<=0)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(gravity)) .OR. ANY(ABS(gravity)>9.807_DP)) RETURN
    diagnostic%FailedStage='fixed interior cells require explicit constraints'
    ierr=LegacyGridUnsupported
    IF (ANY(fixed)) RETURN
    diagnostic%FailedStage='boundary code or named condition'
    ierr=LegacyGridInvalid
    countFaces=0
    DO slot=1,6
      axis=(slot+1)/2
      IF (n(axis)==1) THEN
        IF (codes(slot)/=0) RETURN
        CYCLE
      END IF
      IF (codes(slot)<1 .OR. codes(slot)>2 .OR. conditions(slot)<1 .OR. conditions(slot)>SIZE(seeds)) RETURN
      IF (codes(slot)==1) countFaces=countFaces+SIZE(dz,KIND=INT64)/n(axis)
    END DO
    IF (countFaces>INT(HUGE(1)-SIZE(g%Face),INT64)) RETURN
    nr=INT(countFaces)
    oldFaces=SIZE(g%Face)
    neq=state%Graph%Layout%nEquation
    ierr=LegacyGridAllocation
    diagnostic%FailedStage='allocate boundary faces and reservoirs'
    ALLOCATE(faces(oldFaces+nr),reservoirs(nr),STAT=ios)
    IF (ios/=0) RETURN
    faces(:oldFaces)=g%Face
    ! Restore actual gravity on each existing positive-axis internal face.
    DO f=1,oldFaces
      id=faces(f)%Left-1
      q=[MOD(id,n(1))+1,MOD(id/n(1),n(2))+1,id/(n(1)*n(2))+1]
      id=faces(f)%Right-1
      qr=[MOD(id,n(1))+1,MOD(id/n(1),n(2))+1,id/(n(1)*n(2))+1]
      axis=0
      DO i=1,3
        IF (qr(i)==q(i)+1) axis=i
      END DO
      ierr=LegacyGridInvalid
      diagnostic%FailedStage='not an oriented Cartesian internal face'
      IF (axis==0 .OR. SUM(ABS(qr-q))/=1) RETURN
      faces(f)%Geometry%GravityNormal=gravity(axis)
    END DO
    b=0
    f=oldFaces
    DO slot=1,6
      IF (codes(slot)/=1) CYCLE
      cond=conditions(slot)
      axis=(slot+1)/2
      side=MERGE(-1,1,MOD(slot,2)==1)
      DO k=1,n(3)
        DO j=1,n(2)
          DO i=1,n(1)
            q=[i,j,k]
            IF (side<0 .AND. q(axis)/=1) CYCLE
            IF (side>0 .AND. q(axis)/=n(axis)) CYCLE
            id=CellNumber(q,n)
            b=b+1
            f=f+1
            diagnostic%CellXYZ=q
            diagnostic%BoundaryIndex=slot
            diagnostic%FailedStage='boundary geometry'
            ierr=LegacyGridInvalid
            width=CellWidths(q,dx,dy,dz)
            kface=NormalK(q,axis,kx,ky,kz)
            faces(f)%Left=id
            faces(f)%Right=0
            faces(f)%Reservoir=b
            faces(f)%Geometry=DarcyFaceGeometry(FaceArea(width,axis),0.5_DP*width(axis),0.0_DP,REAL(side,DP)*gravity(axis))
            faces(f)%NormalKLeft=kface
            faces(f)%NormalKRight=kface
            CALL ComputeFaceTransmissibility(faces(f)%Geometry,kface,kface,trans,status)
            IF (status/=MultiphaseFluxOK) THEN
              diagnostic%KernelError=status
              RETURN
            END IF
            diagnostic%FailedStage='initialize named reservoir thermochemical state'
            ierr=LegacyGridInitialization
            reservoirs(b)%Chemistry=g%Cell(id)%Chemistry
            ALLOCATE(reservoirs(b)%X(neq),STAT=ios)
            IF (ios/=0) RETURN
            reservoirs(b)%X=0.0_DP
            CALL InitializeCellCondition(reservoirs(b)%Chemistry,seeds(cond),options,reservoirs(b)%X,initDiag,status)
            IF (status/=InitChemistryOK) THEN
              diagnostic%FailedStage=initDiag%FailedStage
              diagnostic%KernelError=status
              RETURN
            END IF
          END DO
        END DO
      END DO
    END DO
    IF (b/=nr .OR. f/=SIZE(faces)) RETURN
    work=g
    CALL MOVE_ALLOC(faces,work%Face)
    CALL MOVE_ALLOC(reservoirs,work%Reservoir)
    diagnostic%FailedStage='rebuild graph with true exterior face records'
    ierr=LegacyGridInitialization
    CALL InitializeMultiphaseAssemblyGraph(work,graph,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    g=work
    state%Graph=graph
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE AttachPreparedExterior

  SUBROUTINE ZoneWords(line,words,nword)
    CHARACTER(*), INTENT(IN) :: line
    CHARACTER(*), INTENT(OUT) :: words(:)
    INTEGER, INTENT(OUT) :: nword
    INTEGER :: p,last,q
    words=''
    nword=0
    last=LEN_TRIM(line)
    p=1
    DO WHILE(p<=last)
      IF (line(p:p)=='!' .OR. line(p:p)=='#') EXIT
      IF (line(p:p)==' ' .OR. line(p:p)==ACHAR(9)) THEN
        p=p+1
        CYCLE
      END IF
      q=p
      DO WHILE(q<=last)
        IF (INDEX(' '//ACHAR(9)//'!#',line(q:q))>0) EXIT
        q=q+1
      END DO
      nword=nword+1
      IF (nword>SIZE(words) .OR. q-p>LEN(words)) THEN
        nword=-1
        RETURN
      END IF
      words(nword)=line(p:q-1)
      p=q
    END DO
  END SUBROUTINE ZoneWords

  LOGICAL FUNCTION ZoneRange(word,lo,hi) RESULT(ok)
    CHARACTER(*), INTENT(IN) :: word
    INTEGER, INTENT(OUT) :: lo,hi
    INTEGER :: p,k,ios
    ok=.FALSE.
    lo=0
    hi=0
    p=INDEX(word,'-')
    k=LEN_TRIM(word)
    IF (p<=1 .OR. p>=k) RETURN
    IF (VERIFY(word(:p-1),'0123456789')/=0 .OR. VERIFY(word(p+1:k),'0123456789')/=0) RETURN
    READ(word(:p-1),*,IOSTAT=ios) lo
    IF (ios/=0) RETURN
    READ(word(p+1:k),*,IOSTAT=ios) hi
    IF (ios/=0) RETURN
    ok=lo<=hi
  END FUNCTION ZoneRange

  LOGICAL FUNCTION ZoneReal(word,v) RESULT(ok)
    CHARACTER(*), INTENT(IN) :: word
    REAL(DP), INTENT(OUT) :: v
    INTEGER :: ios
    ok=.FALSE.
    v=0.0_DP
    IF (VERIFY(TRIM(word),'0123456789.+-eEdD')/=0) RETURN
    READ(word,*,IOSTAT=ios) v
    IF (ios/=0) RETURN
    IF (.NOT.IEEE_IS_FINITE(v)) RETURN
    ok=ABS(v)<=1.0E90_DP
  END FUNCTION ZoneReal

  INTEGER FUNCTION ZoneCondition(word,names) RESULT(id)
    CHARACTER(*), INTENT(IN) :: word,names(:)
    INTEGER :: k
    id=0
    DO k=1,SIZE(names)
      IF (LowerBoundaryWord(TRIM(word))/=LowerBoundaryWord(TRIM(names(k)))) CYCLE
      IF (id/=0) THEN
        id=0
        RETURN
      END IF
      id=k
    END DO
  END FUNCTION ZoneCondition

  LOGICAL FUNCTION ValidZonePhase(flux,pressure,outflow,condition) RESULT(ok)
    REAL(DP), INTENT(IN) :: flux,pressure
    LOGICAL, INTENT(IN) :: outflow
    INTEGER(I4B), INTENT(IN) :: condition
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE([flux,pressure]))) RETURN
    IF (pressure<0.0_DP .OR. condition<0) RETURN
    IF (pressure>0.0_DP) THEN
      IF (flux/=0.0_DP) RETURN
      IF (outflow .EQV. (condition>0)) RETURN ! either outflow-only OR named reversible feed
    ELSE
      IF (outflow) RETURN
      IF ((flux>0.0_DP) .NEQV. (condition>0)) RETURN
    END IF
    ok=.TRUE.
  END FUNCTION ValidZonePhase

  SUBROUTINE ReadPreparedBoundaryZones(unit,n,names,faces,found,diagnostic,ierr)
    ! Inclusive legacy-style ranges identify exactly one exterior ghost
    ! plane. Expand only to its owner cells; do not create ghost unknowns.
    ! Explicit sealed default: no advective, diffusive or conductive
    ! transfer unless independently selected below. SI inward velocities.
    INTEGER, INTENT(IN) :: unit
    INTEGER(I4B), INTENT(IN) :: n(3)
    CHARACTER(*), INTENT(IN) :: names(:)
    TYPE(PreparedBoundaryZoneFace), ALLOCATABLE, INTENT(OUT) :: faces(:)
    LOGICAL, INTENT(OUT) :: found
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(PreparedBoundaryZoneFace) :: z
    TYPE(PreparedBoundaryZoneFace), ALLOCATABLE :: work(:)
    LOGICAL, ALLOCATABLE :: occupied(:,:)
    CHARACTER(4096) :: line
    CHARACTER(256) :: w(5),key
    LOGICAL :: inside,sealed,seen(9),ended
    INTEGER :: nw,ios,lo(3),hi(3),a,axis,slot,i,j,k,id,nface,nzone,q(3),flag
    INTEGER(INT64) :: maxFaces,ncell
    REAL(DP) :: value

    found=.FALSE.
    ierr=LegacyGridInvalid
    diagnostic%FailedStage='boundary zone dimensions'
    IF (ANY(n<1) .OR. ANY(n>=HUGE(1))) RETURN
    ncell=INT(n(1),INT64)*n(2)
    IF (ncell>HUGE(1)/INT(n(3),INT64)) RETURN
    ncell=ncell*n(3)
    maxFaces=2*(ncell/n(1)+ncell/n(2)+ncell/n(3))
    IF (maxFaces>HUGE(1) .OR. ncell>HUGE(1)/6) RETURN
    ALLOCATE(work(INT(maxFaces)),occupied(6,INT(ncell)),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyGridAllocation
      RETURN
    END IF
    occupied=.FALSE.
    inside=.FALSE.
    sealed=.FALSE.
    ended=.FALSE.
    nface=0
    nzone=0
    REWIND(unit,IOSTAT=ios)
    IF (ios/=0) RETURN
    DO
      READ(unit,'(A)',IOSTAT=ios) line
      IF (IS_IOSTAT_END(ios)) EXIT
      IF (ios/=0) RETURN
      CALL ZoneWords(line,w,nw)
      IF (nw==0) CYCLE
      key=LowerBoundaryWord(w(1))
      ! Read directly from the main input rather than readblock: older
      ! block extractors may confuse END_ZONE with the final END.
      IF (.NOT.found .OR. ended) THEN
        IF (key/='multiphase_boundaries') CYCLE
        diagnostic%FailedStage='duplicate or malformed MULTIPHASE_BOUNDARIES block'
        IF (found .OR. nw/=1) RETURN
        found=.TRUE.
        CYCLE
      END IF
      diagnostic%FailedStage='malformed multiphase boundary record'
      IF (nw<0) RETURN
      IF (.NOT.inside) THEN
        SELECT CASE(key)
        CASE('default_boundary')
          diagnostic%FailedStage='explicit default_boundary sealed required before zones'
          IF (nw/=2 .OR. sealed .OR. nzone/=0 .OR. LowerBoundaryWord(w(2))/='sealed') RETURN
          sealed=.TRUE.
        CASE('end')
          IF (nw/=1) RETURN
          ended=.TRUE.
        CASE('boundary')
          diagnostic%FailedStage='expected boundary zone with three inclusive ranges'
          IF (.NOT.sealed .OR. nw/=5 .OR. LowerBoundaryWord(w(2))/='zone') RETURN
          axis=0
          slot=0
          DO a=1,3
            IF (.NOT.ZoneRange(w(a+2),lo(a),hi(a))) RETURN
            IF (lo(a)==0 .OR. hi(a)==n(a)+1) THEN
              IF (axis/=0 .OR. lo(a)/=hi(a)) RETURN
              axis=a
              IF (lo(a)==0) THEN
                slot=2*a-1
                lo(a)=1
                hi(a)=1
              ELSE
                slot=2*a
                lo(a)=n(a)
                hi(a)=n(a)
              END IF
            ELSE IF (lo(a)<1 .OR. hi(a)>n(a)) THEN
              RETURN
            END IF
          END DO
          IF (axis==0) RETURN
          nzone=nzone+1
          diagnostic%BoundaryIndex=nzone
          z=PreparedBoundaryZoneFace()
          z%Zone=nzone
          z%Side=MERGE(-axis,axis,MOD(slot,2)==1)
          seen=.FALSE.
          inside=.TRUE.
        CASE DEFAULT
          RETURN
        END SELECT
      ELSE
        IF (key=='end_zone') THEN
          diagnostic%FailedStage='pressure requires named inflow condition or outflow-only; positive flux requires feed'
          IF (nw/=1) RETURN
          IF (.NOT.ValidZonePhase(z%LiquidFlux,z%LiquidPressurePa,z%LiquidOutflow,z%LiquidCondition)) RETURN
          IF (.NOT.ValidZonePhase(z%GasFlux,z%GasPressurePa,z%GasOutflow,z%GasCondition)) RETURN
          IF (.NOT.ANY(seen)) RETURN
          diagnostic%FailedStage='overlapping multiphase boundary zones'
          DO k=lo(3),hi(3)
            DO j=lo(2),hi(2)
              DO i=lo(1),hi(1)
                q=[i,j,k]
                diagnostic%CellXYZ=q
                id=CellNumber(q,n)
                IF (occupied(slot,id)) RETURN
                occupied(slot,id)=.TRUE.
                nface=nface+1
                z%CellXYZ=q
                work(nface)=z
              END DO
            END DO
          END DO
          inside=.FALSE.
          CYCLE
        END IF
        diagnostic%FailedStage='unknown, duplicate or conflicting boundary control: '//TRIM(key)
        IF (nw/=2) RETURN
        SELECT CASE(key)
        CASE('liquid_flux','liquid_no_flow','liquid_pressure')
          flag=1
        CASE('gas_flux','gas_no_flow','gas_pressure')
          flag=2
        CASE('liquid_condition')
          flag=3
        CASE('gas_condition')
          flag=4
        CASE('heat_flux','temperature','thermal_insulated')
          flag=5
        CASE('liquid_no_diffusion','liquid_diffusion_condition')
          flag=6
        CASE('gas_no_diffusion','gas_diffusion_condition')
          flag=7
        CASE('liquid_outflow')
          flag=8
        CASE('gas_outflow')
          flag=9
        CASE DEFAULT
          RETURN
        END SELECT
        IF (seen(flag)) RETURN
        seen(flag)=.TRUE.
        SELECT CASE(key)
        CASE('liquid_flux','gas_flux','heat_flux','temperature','liquid_pressure','gas_pressure')
          IF (.NOT.ZoneReal(w(2),value)) RETURN
          SELECT CASE(key)
          CASE('liquid_flux')
            z%LiquidFlux=value
          CASE('gas_flux')
            z%GasFlux=value
          CASE('heat_flux')
            z%HeatFlux=value
          CASE('temperature')
            IF (value<=0.0_DP) RETURN
            z%TemperatureK=value
          CASE('liquid_pressure')
            IF (value<=0.0_DP) RETURN
            z%LiquidPressurePa=value
          CASE('gas_pressure')
            IF (value<=0.0_DP) RETURN
            z%GasPressurePa=value
          END SELECT
        CASE('liquid_condition','gas_condition','liquid_diffusion_condition','gas_diffusion_condition')
          id=ZoneCondition(w(2),names)
          IF (id==0) RETURN
          IF (key=='liquid_condition') z%LiquidCondition=id
          IF (key=='gas_condition') z%GasCondition=id
          IF (key=='liquid_diffusion_condition') z%LiquidDiffusionCondition=id
          IF (key=='gas_diffusion_condition') z%GasDiffusionCondition=id
        CASE DEFAULT
          IF (LowerBoundaryWord(w(2))/='true') RETURN
          IF (key=='liquid_outflow') z%LiquidOutflow=.TRUE.
          IF (key=='gas_outflow') z%GasOutflow=.TRUE.
        END SELECT
      END IF
    END DO
    diagnostic%FailedStage='unclosed zone or missing explicit sealed default'
    IF (found) THEN
      IF (inside .OR. .NOT.sealed .OR. .NOT.ended) RETURN
    END IF
    faces=work(:nface)
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE ReadPreparedBoundaryZones

  SUBROUTINE AttachPreparedBoundaryZones(dx,dy,dz,kx,ky,kz,gravity,faces,seeds,fixed,g,state,diagnostic,ierr)
    REAL(DP), INTENT(IN) :: dx(:),dy(:),dz(:,:,:),kx(:,:,:),ky(:,:,:),kz(:,:,:),gravity(3)
    TYPE(PreparedBoundaryZoneFace), INTENT(IN) :: faces(:)
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seeds(:)
    LOGICAL, INTENT(IN) :: fixed(:,:,:)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseGrid) :: work
    TYPE(MultiphaseInitialState) :: trial
    TYPE(PrescribedMultiphaseBoundary) :: bc
    TYPE(CellChemistryResult) :: c
    TYPE(InitialChemistryOptions) :: options
    TYPE(InitialChemistryDiagnostic) :: initDiag
    INTEGER(I4B) :: codes(6),conds(6),status
    INTEGER :: i,n(3),id,axis,slot,cond,neq,u,ios,cs
    INTEGER :: q(3)
    REAL(DP) :: w(3),area
    REAL(DP), ALLOCATABLE :: x(:)
    LOGICAL, ALLOCATABLE :: occupied(:,:)
    CHARACTER, PARAMETER :: tab=ACHAR(9)

    ! Transactional: copy the prepared closed grid, restore gravity using
    ! the existing checked adapter, then append integrated per-cell rates.
    ierr=LegacyGridInvalid
    diagnostic%FailedStage='boundary zone grid readiness'
    n=SHAPE(dz)
    IF (SIZE(seeds)<1 .OR. ANY(n<1)) RETURN
    IF (.NOT.ALLOCATED(g%Cell)) RETURN
    DO i=1,SIZE(g%Cell)
      IF (ALLOCATED(g%Cell(i)%Boundary)) RETURN
    END DO
    work=g
    trial=state
    codes=0
    conds=0
    DO axis=1,3
      IF (n(axis)>1) THEN
        codes(2*axis-1:2*axis)=2
        conds(2*axis-1:2*axis)=1
      END IF
    END DO
    CALL AttachPreparedExterior(dx,dy,dz,kx,ky,kz,gravity,codes,conds,seeds,fixed,work,trial,diagnostic,ierr)
    IF (ierr/=LegacyGridOK) RETURN
    ierr=LegacyGridInvalid
    neq=trial%Graph%Layout%nEquation
    ALLOCATE(x(neq),occupied(6,SIZE(work%Cell)),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyGridAllocation
      RETURN
    END IF
    occupied=.FALSE.
    DO i=1,SIZE(faces)
      ASSOCIATE(z=>faces(i))
        q=z%CellXYZ
        diagnostic%CellXYZ=q
        diagnostic%BoundaryIndex=z%Zone
        diagnostic%FailedStage='boundary face geometry and controls'
        IF (ANY(q<1) .OR. ANY(q>n)) RETURN
        axis=ABS(z%Side)
        IF (axis<1 .OR. axis>3) RETURN
        IF (z%Side<0 .AND. q(axis)/=1) RETURN
        IF (z%Side>0 .AND. q(axis)/=n(axis)) RETURN
        id=CellNumber(q,n)
        slot=2*axis-1
        IF (z%Side>0) slot=slot+1
        IF (occupied(slot,id)) RETURN
        occupied(slot,id)=.TRUE.
        IF (.NOT.ALL(IEEE_IS_FINITE([z%LiquidFlux,z%GasFlux,z%HeatFlux,z%TemperatureK]))) RETURN
        IF (z%TemperatureK<0.0_DP .OR. (z%TemperatureK>0.0_DP .AND. z%HeatFlux/=0.0_DP)) RETURN
        IF (.NOT.ValidZonePhase(z%LiquidFlux,z%LiquidPressurePa,z%LiquidOutflow,z%LiquidCondition)) RETURN
        IF (.NOT.ValidZonePhase(z%GasFlux,z%GasPressurePa,z%GasOutflow,z%GasCondition)) RETURN
        w=CellWidths(q,dx,dy,dz)
        area=FaceArea(w,axis)
        IF (.NOT.IEEE_IS_FINITE(area) .OR. area<=0.0_DP) RETURN
        bc=PrescribedMultiphaseBoundary()
        bc%LiquidRate=z%LiquidFlux*area
        bc%GasRate=z%GasFlux*area
        bc%HeatPower=z%HeatFlux*area
        bc%LiquidPressure%PressurePa=z%LiquidPressurePa
        bc%LiquidPressure%OutflowOnly=z%LiquidOutflow
        bc%GasPressure%PressurePa=z%GasPressurePa
        bc%GasPressure%OutflowOnly=z%GasOutflow
        IF (MAX(z%LiquidPressurePa,z%GasPressurePa)>0.0_DP) THEN
          bc%PressureGeometry=DarcyFaceGeometry(area,0.5_DP*w(axis),0.0_DP, &
               SIGN(1.0_DP,REAL(z%Side,DP))*gravity(axis))
          bc%PressureNormalK=NormalK(q,axis,kx,ky,kz)
        END IF
        IF (z%TemperatureK>0.0_DP) THEN
          bc%FixedTemperature=.TRUE.
          bc%TemperatureK=z%TemperatureK
          bc%AreaOverDistance=area/(0.5_DP*w(axis))
        END IF
        DO slot=1,2
          cond=MERGE(z%LiquidCondition,z%GasCondition,slot==1)
          IF (cond==0) CYCLE
          IF (cond<1 .OR. cond>SIZE(seeds)) RETURN
          diagnostic%FailedStage='initialize named phase feed'
          x=0.0_DP
          CALL InitializeCellCondition(work%Cell(id)%Chemistry,seeds(cond),options,x,initDiag,status)
          IF (status/=InitChemistryOK) THEN
            diagnostic%FailedStage=initDiag%FailedStage
            diagnostic%KernelError=status
            ierr=LegacyGridInitialization
            RETURN
          END IF
          CALL EvaluateCellChemistry(work%Cell(id)%Chemistry,x,c,status)
          IF (status/=CellChemistryOK) THEN
            diagnostic%KernelError=status
            ierr=LegacyGridInitialization
            RETURN
          END IF
          IF (slot==1) THEN
            IF (z%LiquidPressurePa>0.0_DP) THEN
              CALL BuildLiquidPressureBoundaryFeed(work%Cell(id)%Chemistry,c,z%LiquidPressurePa, &
                   bc%LiquidFeed,bc%LiquidPressure%Donor,status)
            ELSE
              CALL CaptureLiquidBoundaryFeed(c,bc%LiquidFeed,status)
            END IF
          ELSE
            ! Named gas-bearing condition supplies composition and T.
            ! For pressure control, use the independent prescribed Pg.
            IF (c%Flow%GasSaturation<=0.0_DP) RETURN
            IF (z%GasPressurePa>0.0_DP) THEN
              CALL BuildGasPressureBoundaryFeed(work%Cell(id)%Chemistry,z%GasPressurePa, &
                   c%Energy%TemperatureK,c%Flow%GasMoleFraction,bc%GasFeed,bc%GasPressure%Donor,status)
            ELSE
              CALL BuildGasBoundaryFeed(work%Cell(id)%Chemistry,c%Flow%Gas%PressureAbsPa, &
                   c%Energy%TemperatureK,c%Flow%GasMoleFraction,bc%GasFeed,status)
            END IF
          END IF
          IF (status/=BoundaryOK) THEN
            diagnostic%KernelError=status
            ierr=LegacyGridInitialization
            RETURN
          END IF
        END DO
        ! Diffusion reservoirs are independent of hydraulic donor states.
        IF (MAX(z%LiquidDiffusionCondition,z%GasDiffusionCondition)>0) &
          bc%DiffusionGeometry=DarcyFaceGeometry(area,0.5_DP*w(axis),0.0_DP,0.0_DP)
        DO slot=1,2
          cond=MERGE(z%LiquidDiffusionCondition,z%GasDiffusionCondition,slot==1)
          IF (cond==0) CYCLE
          diagnostic%FailedStage='initialize named exterior diffusion condition'
          IF (cond<1 .OR. cond>SIZE(seeds)) RETURN
          x=0.0_DP
          CALL InitializeCellCondition(work%Cell(id)%Chemistry,seeds(cond),options,x,initDiag,status)
          IF (status/=InitChemistryOK) THEN
            diagnostic%FailedStage=initDiag%FailedStage
            diagnostic%KernelError=status
            ierr=LegacyGridInitialization
            RETURN
          END IF
          CALL EvaluateCellChemistry(work%Cell(id)%Chemistry,x,c,status)
          IF (status/=CellChemistryOK) THEN
            diagnostic%KernelError=status
            ierr=LegacyGridInitialization
            RETURN
          END IF
          IF (slot==1) THEN
            IF (c%Flow%GasSaturation>=1.0_DP) RETURN
            bc%LiquidDiffusionState=c
          ELSE
            IF (c%Flow%GasSaturation<=0.0_DP) RETURN
            bc%GasDiffusionState=c
          END IF
        END DO
        IF (ALLOCATED(work%Cell(id)%Boundary)) THEN
          work%Cell(id)%Boundary=[work%Cell(id)%Boundary,bc]
        ELSE
          ALLOCATE(work%Cell(id)%Boundary(1))
          work%Cell(id)%Boundary(1)=bc
        END IF
      END ASSOCIATE
    END DO
    ! Rate and wall-temperature terms affect only the existing diagonal
    ! blocks, so no new graph rows, faces or off-diagonal blocks.
    diagnostic%FailedStage='write prescribed zone face audit'
    ierr=LegacyGridIO
    OPEN(NEWUNIT=u,FILE='multiphase-boundary-zones.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'zone'//tab//'cell'//tab//'ix'//tab//'iy'//tab//'iz'//tab//'side'//tab// &
         'area_m2'//tab//'liquid_m3_s'//tab//'gas_m3_s'//tab//'heat_W'//tab//'wall_temperature_K'//tab// &
         'liquid_condition'//tab//'gas_condition'//tab//'liquid_pressure_Pa'//tab//'gas_pressure_Pa'//tab// &
         'liquid_outflow_only'//tab//'gas_outflow_only'//tab//'distance_m'//tab//'gravity_normal_m_s2'//tab//'normal_K_m2'//tab// &
         'liquid_diffusion_condition'//tab//'gas_diffusion_condition'
    IF (ios==0) THEN
      DO i=1,SIZE(faces)
        ASSOCIATE(z=>faces(i))
          w=CellWidths(z%CellXYZ,dx,dy,dz)
          axis=ABS(z%Side)
          area=FaceArea(w,axis)
          WRITE(u,'(I0,5(A,I0),5(A,ES25.16E3),2(A,I0),2(A,ES25.16E3),2(A,I0),3(A,ES25.16E3),2(A,I0))',IOSTAT=ios) &
               z%Zone,tab,CellNumber(z%CellXYZ,n), &
               tab,z%CellXYZ(1),tab,z%CellXYZ(2),tab,z%CellXYZ(3),tab,z%Side,tab,area,tab,z%LiquidFlux*area, &
               tab,z%GasFlux*area,tab,z%HeatFlux*area,tab,z%TemperatureK,tab,z%LiquidCondition,tab,z%GasCondition, &
               tab,z%LiquidPressurePa,tab,z%GasPressurePa,tab,MERGE(1,0,z%LiquidOutflow),tab,MERGE(1,0,z%GasOutflow), &
               tab,0.5_DP*w(axis),tab,SIGN(1.0_DP,REAL(z%Side,DP))*gravity(axis),tab,NormalK(z%CellXYZ,axis,kx,ky,kz), &
               tab,z%LiquidDiffusionCondition,tab,z%GasDiffusionCondition
          IF (ios/=0) EXIT
        END ASSOCIATE
      END DO
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios/=0 .OR. cs/=0) RETURN
    g=work
    state=trial
    diagnostic=LegacyGridDiagnostic()
    ierr=LegacyGridOK
  END SUBROUTINE AttachPreparedBoundaryZones

  SUBROUTINE AuditPreparedOpenAssembly(g,state,componentNames,diagnostic,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    CHARACTER(*), INTENT(IN) :: componentNames(:)
    TYPE(LegacyGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseAssemblyResult) :: r
    TYPE(CellChemistryResult) :: c
    TYPE(FaceTransmissibility) :: trans
    INTEGER(I4B) :: status
    INTEGER :: u(4),ios,cs,i,j,f,b,nc,neq,off
    CHARACTER, PARAMETER :: tab=ACHAR(9)

    ierr=LegacyGridInvalid
    diagnostic%FailedStage='open assembly audit readiness'
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    IF (nc/=SIZE(componentNames) .OR. neq/=nc+4) RETURN
    ierr=LegacyGridInitialization
    diagnostic%FailedStage='open sparse assembly'
    CALL AssembleMultiphase(g,state%Graph,state%Old,state%X,1.0_DP,.TRUE.,r,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%FailedStage=r%FailedKernel
      diagnostic%KernelError=r%KernelError
      diagnostic%FailedCell=r%FailedCell
      diagnostic%FailedFace=r%FailedFace
      RETURN
    END IF
    IF (.NOT.r%Ready .OR. .NOT.r%HasJacobian) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(r%Residual)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Block))) RETURN
    diagnostic%FailedStage='open assembly changed accepted fluid state'
    IF (ANY(r%Current%Mobile/=state%Old%Mobile) .OR. ANY(r%Current%Energy/=state%Old%Energy)) RETURN

    ierr=LegacyGridIO
    diagnostic%FailedStage='open boundary audit files'
    u=0
    OPEN(NEWUNIT=u(1),FILE='multiphase-open-faces.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GOTO 900
    OPEN(NEWUNIT=u(2),FILE='multiphase-open-component-rates.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GOTO 900
    OPEN(NEWUNIT=u(3),FILE='multiphase-open-residual.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GOTO 900
    OPEN(NEWUNIT=u(4),FILE='multiphase-open-reservoir.tsv',STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) GOTO 900
    WRITE(u(1),'(A)',IOSTAT=ios) 'face'//tab//'left'//tab//'right'//tab//'reservoir'//tab//'area_m2'//tab// &
         'left_distance_m'//tab//'right_distance_m'//tab//'gravity_m_s2'//tab//'transmissibility_m3'//tab//'energy_W'
    IF (ios/=0) GOTO 900
    WRITE(u(2),'(A)',IOSTAT=ios) 'face'//tab//'component'//tab//'rate_mol_s'
    IF (ios/=0) GOTO 900
    WRITE(u(3),'(A)',IOSTAT=ios) 'cell'//tab//'equation'//tab//'transfer_per_m3'//tab//'residual'//tab//'boundary_inward'
    IF (ios/=0) GOTO 900
    WRITE(u(4),'(A)',IOSTAT=ios) 'reservoir'//tab//'component'//tab//'pw_Pa'//tab//'pg_Pa'//tab//'sg'//tab// &
         'rho_liquid'//tab//'krw'//tab//'mu_liquid'//tab//'liquid_mol_m3_phase'//tab//'gas_mol_m3_phase'
    IF (ios/=0) GOTO 900
    DO f=1,state%Graph%nFace
      ASSOCIATE(e=>g%Face(f))
        CALL ComputeFaceTransmissibility(e%Geometry,e%NormalKLeft,e%NormalKRight,trans,status)
        IF (status/=MultiphaseFluxOK) THEN
          ierr=LegacyGridInitialization
          diagnostic%FailedStage='open face transmissibility'
          diagnostic%FailedFace=f
          diagnostic%KernelError=status
          GOTO 900
        END IF
        WRITE(u(1),'(I0,3(A,I0),6(A,ES25.16E3))',IOSTAT=ios) f,tab,e%Left,tab,e%Right,tab,e%Reservoir, &
             tab,e%Geometry%Area,tab,e%Geometry%LeftDistance,tab,e%Geometry%RightDistance, &
             tab,e%Geometry%GravityNormal,tab,e%Geometry%Area*trans%PerArea,tab,r%FaceEnergy(f)
        IF (ios/=0) GOTO 900
      END ASSOCIATE
      DO j=1,nc
        WRITE(u(2),'(I0,A,A,A,ES25.16E3)',IOSTAT=ios) f,tab,TRIM(componentNames(j)),tab,r%FaceComponent(j,f)
        IF (ios/=0) GOTO 900
      END DO
    END DO
    DO i=1,state%Graph%nCell
      off=(i-1)*neq
      DO j=1,nc
        WRITE(u(3),'(I0,A,A,3(A,ES25.16E3))',IOSTAT=ios) i,tab,TRIM(componentNames(j)), &
             tab,r%Transfer(j,i),tab,r%Residual(off+j),tab,r%BoundaryComponent(j,i)
        IF (ios/=0) GOTO 900
      END DO
      WRITE(u(3),'(I0,A,A,3(A,ES25.16E3))',IOSTAT=ios) i,tab,'energy',tab,r%ReactionHeat(i),tab,r%Residual(off+neq),tab,r%BoundaryPower(i)
      IF (ios/=0) GOTO 900
    END DO
    DO b=1,SIZE(g%Reservoir)
      CALL EvaluateCellChemistry(g%Reservoir(b)%Chemistry,g%Reservoir(b)%X,c,status)
      IF (status/=CellChemistryOK) THEN
        ierr=LegacyGridInitialization
        diagnostic%FailedStage='open reservoir audit evaluation'
        diagnostic%BoundaryIndex=b
        diagnostic%KernelError=status
        GOTO 900
      END IF
      DO j=1,nc
        WRITE(u(4),'(I0,A,A,8(A,ES25.16E3))',IOSTAT=ios) b,tab,TRIM(componentNames(j)), &
             tab,c%Flow%Liquid%PressureAbsPa,tab,c%Flow%Gas%PressureAbsPa,tab,c%Flow%GasSaturation, &
             tab,c%Flow%Liquid%Fluid%MassDensity,tab,c%Flow%Liquid%RelativePermeability, &
             tab,c%Flow%Liquid%Fluid%DynamicViscosity,tab,c%Flow%LiquidComponent(j),tab,c%Flow%GasComponent(j)
        IF (ios/=0) GOTO 900
      END DO
    END DO
    ierr=LegacyGridOK
900 CONTINUE
    DO i=1,SIZE(u)
      IF (u(i)==0) CYCLE
      CLOSE(u(i),IOSTAT=cs)
      IF (cs/=0) ierr=LegacyGridIO
    END DO
    IF (ierr==LegacyGridOK) diagnostic=LegacyGridDiagnostic()
  END SUBROUTINE AuditPreparedOpenAssembly

END MODULE InitializeMultiphaseGrid
