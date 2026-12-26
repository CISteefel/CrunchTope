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
  USE MultiphaseCellChemistry, ONLY: CellChemistryData
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,FaceTransmissibility,ComputeFaceTransmissibility,MultiphaseFluxOK
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  USE InitializeMultiphaseChemistry, ONLY: MultiphaseConditionSeed,InitialChemistryOptions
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
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyGridAllocation=3,LegacyGridSeedFailure=4,LegacyGridInitialization=5
  REAL(DP), PARAMETER :: LayerTolerance=1.0E-10_DP

  TYPE, PUBLIC :: LegacyGridBoundary
    INTEGER(I4B) :: CellXYZ(3)=0
    INTEGER(I4B) :: Side=0 ! -/+1 x, -/+2 y, -/+3 z, outward
    INTEGER(I4B) :: Condition=0
    REAL(DP) :: PressurePa=0.0_DP,LiquidSaturation=1.0_DP,TemperatureC=25.0_DP
    REAL(DP) :: NormalPermeability=-1.0_DP ! -1 uses owner cell; explicit nonnegative boundary K
  END TYPE

  TYPE, PUBLIC :: LegacyGridDiagnostic
    CHARACTER(100) :: FailedStage=''
    INTEGER(I4B) :: CellXYZ(3)=0,BoundaryIndex=0,KernelError=0
    TYPE(LegacyInputDiagnostic) :: Input
    TYPE(InitialGridDiagnostic) :: Initialization
  END TYPE

  PUBLIC :: InitializeLegacyCartesianGrid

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
END MODULE InitializeMultiphaseGrid
