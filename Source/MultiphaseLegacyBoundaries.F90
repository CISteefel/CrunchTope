MODULE MultiphaseLegacyBoundaries
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE MultiphaseBoundaryConditions, ONLY: PrescribedMultiphaseBoundary,PhaseBoundaryFeed, &
       CaptureLiquidBoundaryFeed,BoundaryOK
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  USE InitializeMultiphaseGrid, ONLY: LegacyGridBoundary
  USE MultiphaseLegacyInput, ONLY: LegacyConditionTable,LegacyMineralEquilibria,LegacyInputDiagnostic, &
       BuildLegacyConditionSeed,LegacyInputOK
  USE InitializeMultiphaseChemistry, ONLY: MultiphaseConditionSeed,InitialChemistryOptions, &
       InitialChemistryDiagnostic,InitializeCellCondition,InitChemistryOK
  IMPLICIT NONE
  PRIVATE

  ! Input adapter, NOT a replacement for legacy read_bound/read_pump.
  ! Call after StartTope resolved jinit/jc/JcByGrid and converted qg and
  ! gaspump to m3/year. Snapshot ghost arrays BEFORE any later overwrites.
  ! No inference of hydraulic pressure from a chemical boundary code,
  ! PressureCond (thermodynamic pressure), concentration or legacy head.
  ! No time-varying rate interpolation, internal Dirichlet zones, or
  ! legacy third-type transport boundary reinterpretation in this adapter.

  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyBoundaryOK=0,LegacyBoundaryInvalid=1, &
       LegacyBoundaryUnsupported=2,LegacyBoundaryAllocation=3,LegacyBoundaryKernelFailure=4
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyChemicalDirichlet=1,LegacyChemicalFlux=2,LegacyChemicalThird=3
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyFaceSealed=1,LegacyFaceReservoir=2

  TYPE, PUBLIC :: LegacyChemicalFace
    INTEGER(I4B) :: CellXYZ(3)=0,Side=0,Condition=0,ChemicalCode=0
  END TYPE
  TYPE, PUBLIC :: LegacyFaceControl
    ! Zero means UNASSIGNED. Explicitly select only supported controls.
    INTEGER(I4B) :: Mode=0
    REAL(DP) :: PressurePa=0.0_DP,LiquidSaturation=1.0_DP,TemperatureC=25.0_DP,NormalPermeability=-1.0_DP
    ! PressurePa uses SAME datum as the interior pressure supplied to
    ! InitializeLegacyCartesianGrid. That mapper adds referencePressurePa.
  END TYPE
  TYPE, PUBLIC :: LegacyBoundaryDiagnostic
    CHARACTER(120) :: FailedStage=''
    INTEGER(I4B) :: CellXYZ(3)=0,Side=0,Condition=0,Record=0,KernelError=0
    TYPE(LegacyInputDiagnostic) :: Input
    TYPE(InitialChemistryDiagnostic) :: Initialization
  END TYPE
  TYPE :: BoundaryList
    TYPE(PrescribedMultiphaseBoundary), ALLOCATABLE :: Values(:)
  END TYPE
  PUBLIC :: CaptureLegacyExteriorFaces,BuildLegacyDarcyControls,BuildLegacyReservoirBoundaries
  PUBLIC :: BuildLegacyLiquidFeed,AppendLegacyPumpBoundaries
CONTAINS

  PURE LOGICAL FUNCTION FiniteRange(a) RESULT(ok)
    REAL(DP), INTENT(IN) :: a(:)
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE(a))) RETURN
    IF (ANY(ABS(a)>1.0E90_DP)) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE CaptureLegacyExteriorFaces(n,nchem,jinit,jc,useZones,jcByGrid,faces,diagnostic,ierr)
    INTEGER(I4B), INTENT(IN) :: n(3),nchem,jinit(0:,0:,0:),jc(6)
    LOGICAL, INTENT(IN) :: useZones
    INTEGER(I4B), INTENT(IN) :: jcByGrid(0:,0:,0:)
    TYPE(LegacyChemicalFace), ALLOCATABLE, INTENT(INOUT) :: faces(:)
    TYPE(LegacyBoundaryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyChemicalFace), ALLOCATABLE :: work(:),result(:)
    INTEGER(INT64) :: maxFaces
    INTEGER :: axis,slot,side,q(3),ghost(3),i,j,k,code,cond,m,stat
    ierr=LegacyBoundaryInvalid
    diagnostic%FailedStage='ghost array shapes or condition count'
    IF (ANY(n<1) .OR. ANY(n>HUGE(1)-2) .OR. nchem<1) RETURN
    IF (ANY(SHAPE(jinit)/=n+2) .OR. ANY(SHAPE(jcByGrid)/=n+2)) RETURN
    IF (SIZE(jinit,KIND=INT64)>INT(HUGE(1),INT64)/6) RETURN
    ! The legacy zone reader permits interior/corner records; those do
    ! not identify a unique exterior face and cannot be mapped here.
    IF (useZones) THEN
      DO k=0,n(3)+1
        DO j=0,n(2)+1
          DO i=0,n(1)+1
            IF (jcByGrid(i,j,k)==0) CYCLE
            q=[i,j,k]
            IF (COUNT(q==0 .OR. q==n+1)/=1) THEN
              diagnostic%CellXYZ=q
              diagnostic%FailedStage='nonexterior or ambiguous corner zone'
              ierr=LegacyBoundaryUnsupported
              RETURN
            END IF
          END DO
        END DO
      END DO
    END IF
    maxFaces=2_INT64*(INT(n(1),INT64)*n(2)+INT(n(1),INT64)*n(3)+INT(n(2),INT64)*n(3))
    diagnostic%FailedStage='allocate face list'
    ierr=LegacyBoundaryAllocation
    IF (maxFaces>INT(HUGE(1),INT64)) RETURN
    ALLOCATE(work(INT(maxFaces)),STAT=stat)
    IF (stat/=0) RETURN
    m=0
    ! Deterministic x-begin,x-end,y-begin,y-end,z-begin,z-end ordering.
    DO slot=1,6
      axis=(slot+1)/2
      side=axis
      IF (MOD(slot,2)==1) side=-axis
      IF (.NOT.useZones .AND. n(axis)==1) CYCLE ! read_bound ignores singleton directions
      DO k=1,n(3)
        DO j=1,n(2)
          DO i=1,n(1)
            q=[i,j,k]
            IF (side<0 .AND. q(axis)/=1) CYCLE
            IF (side>0 .AND. q(axis)/=n(axis)) CYCLE
            ghost=q
            IF (side<0) THEN
              ghost(axis)=0
            ELSE
              ghost(axis)=n(axis)+1
            END IF
            IF (useZones) THEN
              code=jcByGrid(ghost(1),ghost(2),ghost(3))
            ELSE
              code=jc(slot)
            END IF
            ! In a singleton direction honor explicit zone records only.
            IF (useZones .AND. n(axis)==1 .AND. code==0) CYCLE
            cond=jinit(ghost(1),ghost(2),ghost(3))
            diagnostic%CellXYZ=q
            diagnostic%Side=side
            diagnostic%Condition=cond
            diagnostic%FailedStage='missing or invalid chemical boundary record'
            ierr=LegacyBoundaryInvalid
            IF (code<LegacyChemicalDirichlet .OR. code>LegacyChemicalThird) RETURN
            IF (cond<1 .OR. cond>nchem) RETURN
            m=m+1
            work(m)=LegacyChemicalFace(q,side,cond,code)
          END DO
        END DO
      END DO
    END DO
    ALLOCATE(result(m),STAT=stat)
    IF (stat/=0) THEN
      ierr=LegacyBoundaryAllocation
      RETURN
    END IF
    result=work(:m)
    CALL MOVE_ALLOC(result,faces)
    diagnostic=LegacyBoundaryDiagnostic()
    ierr=LegacyBoundaryOK
  END SUBROUTINE

  SUBROUTINE BuildLegacyDarcyControls(n,faces,activecellPressure,pres,pressureScaleToPa, &
       conditionSw,conditionTemperatureC,confirmSealed,controls,diagnostic,ierr)
    INTEGER(I4B), INTENT(IN) :: n(3),activecellPressure(0:,0:,0:)
    TYPE(LegacyChemicalFace), INTENT(IN) :: faces(:)
    REAL(DP), INTENT(IN) :: pres(0:,0:,0:),pressureScaleToPa,conditionSw(:),conditionTemperatureC(:)
    LOGICAL, INTENT(IN) :: confirmSealed
    TYPE(LegacyFaceControl), ALLOCATABLE, INTENT(INOUT) :: controls(:)
    TYPE(LegacyBoundaryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyFaceControl), ALLOCATABLE :: work(:)
    LOGICAL, ALLOCATABLE :: seen(:,:,:)
    INTEGER :: b,q(3),axis,ghost(3),cond,i,j,k,nchem,stat
    ! Use only the Darcy read_pressureAlternative -> StartTope arrays,
    ! after material/pressure zones have been applied. activecellPressure=0
    ! is fixed pressure; 1 is free. NOT a Richards head or thermodynamic
    ! PressureCond. Explicit pressure conversion (Pa per input unit);
    ! the pressure datum is retained for InitializeLegacyCartesianGrid.
    ! Confirm that all free-pressure exterior code-2 faces are actually
    ! sealed to BOTH phases, diffusion and heat. Otherwise choose other
    ! controls explicitly. Fixed interior cells need a separate formulation.
    ierr=LegacyBoundaryInvalid
    diagnostic%FailedStage='Darcy pressure array shape or units'
    IF (ANY(n<1) .OR. ANY(n>HUGE(1)-2)) RETURN
    IF (ANY(SHAPE(activecellPressure)/=n+2) .OR. ANY(SHAPE(pres)/=n+2)) RETURN
    IF (ANY(activecellPressure/=0 .AND. activecellPressure/=1)) RETURN
    IF (.NOT.FiniteRange([pressureScaleToPa])) RETURN
    IF (pressureScaleToPa<=0.0_DP) RETURN
    nchem=SIZE(conditionSw)
    IF (nchem<1 .OR. SIZE(conditionTemperatureC)/=nchem) RETURN
    diagnostic%FailedStage='interior fixed pressure needs a separate control'
    ierr=LegacyBoundaryUnsupported
    IF (ANY(activecellPressure(1:n(1),1:n(2),1:n(3))==0)) RETURN
    ALLOCATE(work(SIZE(faces)),seen(0:n(1)+1,0:n(2)+1,0:n(3)+1),STAT=stat)
    IF (stat/=0) THEN
      ierr=LegacyBoundaryAllocation
      RETURN
    END IF
    seen=.FALSE.
    DO b=1,SIZE(faces)
      q=faces(b)%CellXYZ
      diagnostic%CellXYZ=q
      diagnostic%Side=faces(b)%Side
      diagnostic%Record=b
      cond=faces(b)%Condition
      diagnostic%Condition=cond
      ierr=LegacyBoundaryInvalid
      diagnostic%FailedStage='invalid or duplicate exterior face'
      IF (ANY(q<1) .OR. ANY(q>n) .OR. cond<1 .OR. cond>nchem) RETURN
      IF (faces(b)%Side==0 .OR. faces(b)%Side<-3 .OR. faces(b)%Side>3) RETURN
      axis=ABS(faces(b)%Side)
      ghost=q
      IF (faces(b)%Side<0) THEN
        IF (q(axis)/=1) RETURN
        ghost(axis)=0
      ELSE
        IF (q(axis)/=n(axis)) RETURN
        ghost(axis)=n(axis)+1
      END IF
      IF (seen(ghost(1),ghost(2),ghost(3))) RETURN
      seen(ghost(1),ghost(2),ghost(3))=.TRUE.
      ierr=LegacyBoundaryUnsupported
      diagnostic%FailedStage='incompatible chemical and Darcy boundary codes'
      IF (activecellPressure(ghost(1),ghost(2),ghost(3))==0) THEN
        IF (faces(b)%ChemicalCode/=LegacyChemicalDirichlet) RETURN
        ierr=LegacyBoundaryInvalid
        diagnostic%FailedStage='reservoir state'
        IF (.NOT.FiniteRange([pres(ghost(1),ghost(2),ghost(3)),conditionSw(cond),conditionTemperatureC(cond)])) RETURN
        IF (conditionSw(cond)<=0.0_DP .OR. conditionSw(cond)>1.0_DP .OR. conditionTemperatureC(cond)<=-273.15_DP) RETURN
        work(b)%Mode=LegacyFaceReservoir
        work(b)%PressurePa=pres(ghost(1),ghost(2),ghost(3))*pressureScaleToPa
        work(b)%LiquidSaturation=conditionSw(cond)
        work(b)%TemperatureC=conditionTemperatureC(cond)
      ELSE
        IF (faces(b)%ChemicalCode/=LegacyChemicalFlux .OR. .NOT.confirmSealed) RETURN
        work(b)%Mode=LegacyFaceSealed
      END IF
    END DO
    ! Corners/edges are never FV faces. A fixed exterior face that
    ! was not captured (e.g. a singleton conventional axis) is not OK.
    DO k=0,n(3)+1
      DO j=0,n(2)+1
        DO i=0,n(1)+1
          IF (activecellPressure(i,j,k)/=0 .OR. seen(i,j,k)) CYCLE
          q=[i,j,k]
          IF (COUNT(q==0 .OR. q==n+1)==1) THEN
            diagnostic%CellXYZ=q
            diagnostic%FailedStage='fixed exterior pressure without chemical face'
            ierr=LegacyBoundaryUnsupported
            RETURN
          END IF
        END DO
      END DO
    END DO
    CALL MOVE_ALLOC(work,controls)
    diagnostic=LegacyBoundaryDiagnostic()
    ierr=LegacyBoundaryOK
  END SUBROUTINE

  SUBROUTINE BuildLegacyReservoirBoundaries(faces,control,boundaries,diagnostic,ierr)
    TYPE(LegacyChemicalFace), INTENT(IN) :: faces(:)
    TYPE(LegacyFaceControl), INTENT(IN) :: control(:)
    TYPE(LegacyGridBoundary), ALLOCATABLE, INTENT(INOUT) :: boundaries(:)
    TYPE(LegacyBoundaryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyGridBoundary), ALLOCATABLE :: work(:)
    INTEGER :: b,m,stat
    ierr=LegacyBoundaryInvalid
    diagnostic%FailedStage='face and explicit flow control count'
    IF (SIZE(control)/=SIZE(faces)) RETURN
    ALLOCATE(work(COUNT(control%Mode==LegacyFaceReservoir)),STAT=stat)
    IF (stat/=0) THEN
      ierr=LegacyBoundaryAllocation
      RETURN
    END IF
    m=0
    DO b=1,SIZE(faces)
      diagnostic%Record=b
      diagnostic%CellXYZ=faces(b)%CellXYZ
      diagnostic%Side=faces(b)%Side
      diagnostic%Condition=faces(b)%Condition
      ierr=LegacyBoundaryUnsupported
      diagnostic%FailedStage='unsupported chemical/hydraulic boundary combination'
      SELECT CASE(control(b)%Mode)
      CASE(LegacyFaceSealed)
        ! Caller explicitly confirms zero liquid, gas, diffusion and heat
        ! exchange. Code 2 alone does NOT establish this.
        IF (faces(b)%ChemicalCode/=LegacyChemicalFlux) RETURN
      CASE(LegacyFaceReservoir)
        ! Fully prescribed thermochemical reservoir, not pressure-only.
        IF (faces(b)%ChemicalCode/=LegacyChemicalDirichlet) RETURN
        ierr=LegacyBoundaryInvalid
        diagnostic%FailedStage='reservoir pressure, temperature, saturation or permeability'
        ASSOCIATE(c=>control(b))
          IF (.NOT.FiniteRange([c%PressurePa,c%TemperatureC,c%LiquidSaturation,c%NormalPermeability])) RETURN
          ! Gauge pressure may be zero or negative; the grid mapper
          ! independently validates the resulting ABSOLUTE pressure.
          IF (c%TemperatureC<=-273.15_DP .OR. c%LiquidSaturation<=0.0_DP .OR. c%LiquidSaturation>1.0_DP) RETURN
          IF (c%NormalPermeability<0.0_DP .AND. c%NormalPermeability/=-1.0_DP) RETURN
          m=m+1
          work(m)=LegacyGridBoundary(faces(b)%CellXYZ,faces(b)%Side,faces(b)%Condition, &
               c%PressurePa,c%LiquidSaturation,c%TemperatureC,c%NormalPermeability)
        END ASSOCIATE
      CASE DEFAULT
        RETURN ! unassigned, pressure only, rate/third type etc.
      END SELECT
    END DO
    CALL MOVE_ALLOC(work,boundaries)
    diagnostic=LegacyBoundaryDiagnostic()
    ierr=LegacyBoundaryOK
  END SUBROUTINE

  SUBROUTINE BuildLegacyLiquidFeed(table,nco,data,gasNames,minerals,pressureAbsPa,temperatureC,options,feed,diagnostic,ierr)
    TYPE(LegacyConditionTable), INTENT(IN) :: table
    INTEGER(I4B), INTENT(IN) :: nco
    TYPE(CellChemistryData), INTENT(IN) :: data
    CHARACTER(*), INTENT(IN) :: gasNames(:)
    TYPE(LegacyMineralEquilibria), INTENT(IN) :: minerals
    REAL(DP), INTENT(IN) :: pressureAbsPa,temperatureC
    TYPE(InitialChemistryOptions), INTENT(IN) :: options
    TYPE(PhaseBoundaryFeed), INTENT(INOUT) :: feed
    TYPE(LegacyBoundaryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseConditionSeed) :: seed
    TYPE(CellChemistryResult) :: state
    TYPE(PhaseBoundaryFeed) :: work
    REAL(DP), ALLOCATABLE :: x(:)
    INTEGER(I4B) :: status
    INTEGER :: nc,stat
    ! A single-liquid injection condition at a specified supply P,T.
    ! Supersaturated/incompatible conditions fail initialization rather
    ! than silently changing P, T or injected composition.
    ierr=LegacyBoundaryKernelFailure
    diagnostic%Condition=nco
    diagnostic%FailedStage='build liquid injection condition seed'
    CALL BuildLegacyConditionSeed(table,nco,data,gasNames,minerals,pressureAbsPa,1.0_DP, &
         temperatureC,seed,diagnostic%Input,status)
    IF (status/=LegacyInputOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    nc=SIZE(seed%LnPrimaryMolality)
    ALLOCATE(x(nc+4),STAT=stat)
    IF (stat/=0) THEN
      ierr=LegacyBoundaryAllocation
      RETURN
    END IF
    x=0.0_DP
    diagnostic%FailedStage='speciate fixed liquid feed'
    CALL InitializeCellCondition(data,seed,options,x,diagnostic%Initialization,status)
    IF (status/=InitChemistryOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    diagnostic%FailedStage='evaluate liquid feed'
    CALL EvaluateCellChemistry(data,x,state,status)
    IF (status/=CellChemistryOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    CALL CaptureLiquidBoundaryFeed(state,work,status)
    IF (status/=BoundaryOK) THEN
      diagnostic%KernelError=status
      RETURN
    END IF
    feed=work
    diagnostic=LegacyBoundaryDiagnostic()
    ierr=LegacyBoundaryOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidFeed(f,nc,gas) RESULT(ok)
    TYPE(PhaseBoundaryFeed), INTENT(IN) :: f
    INTEGER, INTENT(IN) :: nc
    LOGICAL, INTENT(IN) :: gas
    ok=.FALSE.
    IF (.NOT.f%Ready .OR. .NOT.ALLOCATED(f%Component)) RETURN
    IF (SIZE(f%Component)/=nc) RETURN
    IF (.NOT.FiniteRange(f%Component)) RETURN
    IF (.NOT.FiniteRange([f%MassDensity,f%EnthalpyDensity,f%GasMolarDensity])) RETURN
    IF (f%MassDensity<=0.0_DP) RETURN
    IF (gas .AND. f%GasMolarDensity<=0.0_DP) RETURN
    IF (.NOT.gas .AND. f%GasMolarDensity/=0.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE AppendLegacyPumpBoundaries(g,npump,secondsPerYear,liquidFeed,gasFeed, &
       gasRateAtDonorConditions,nGasRecords,diagnostic,ierr,qg,intbnd,gaspump,intbndgas)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    INTEGER(I4B), INTENT(IN) :: npump(:,:,:),nGasRecords
    REAL(DP), INTENT(IN) :: secondsPerYear
    TYPE(PhaseBoundaryFeed), INTENT(IN) :: liquidFeed(:),gasFeed(:)
    LOGICAL, INTENT(IN) :: gasRateAtDonorConditions
    TYPE(LegacyBoundaryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), OPTIONAL, INTENT(IN) :: qg(:,:,:,:),gaspump(:,:,:,:)
    INTEGER(I4B), OPTIONAL, INTENT(IN) :: intbnd(:,:,:,:),intbndgas(:,:,:,:)
    TYPE(BoundaryList), ALLOCATABLE :: pending(:)
    INTEGER :: n(3),i,j,k,id,p,m,existing,cond,nc,ng,stat,lcount,gcount,nchem
    REAL(DP) :: rate
    ! Input rates already normalized in StartTope. One-time append to a
    ! freshly initialized grid. Preserve multiple liquid wells in one
    ! cell as distinct records, including injection AND extraction.
    ! Existing independent thermal/source entries are preserved.
    ! Gas feeds must be explicitly built (gas species fractions, supply
    ! P,T). Never normalize spcondgas10 into a fictitious gas composition.
    ierr=LegacyBoundaryInvalid
    diagnostic%FailedStage='grid, pump dimensions or seconds per year'
    IF (.NOT.ALLOCATED(g%Cell)) RETURN
    n=SHAPE(npump)
    IF (ANY(n<1) .OR. SIZE(npump)/=SIZE(g%Cell)) RETURN
    IF (ANY(npump<0) .OR. nGasRecords<0) RETURN
    IF (.NOT.FiniteRange([secondsPerYear])) RETURN
    IF (secondsPerYear<1.0_DP) RETURN
    nchem=SIZE(liquidFeed)
    IF (nchem<1 .OR. SIZE(gasFeed)/=nchem) RETURN
    IF (PRESENT(qg) .NEQV. PRESENT(intbnd)) RETURN
    IF (PRESENT(gaspump) .NEQV. PRESENT(intbndgas)) RETURN
    IF (PRESENT(qg)) THEN
      IF (ANY(SHAPE(qg)/=SHAPE(intbnd))) RETURN
      IF (SIZE(qg,2)/=n(1) .OR. SIZE(qg,3)/=n(2) .OR. SIZE(qg,4)/=n(3)) RETURN
      IF (ANY(npump>SIZE(qg,1))) RETURN
    ELSE
      IF (ANY(npump/=0)) RETURN
    END IF
    ng=0
    IF (PRESENT(gaspump)) THEN
      IF (ANY(SHAPE(gaspump)/=SHAPE(intbndgas))) RETURN
      IF (SIZE(gaspump,2)/=n(1) .OR. SIZE(gaspump,3)/=n(2) .OR. SIZE(gaspump,4)/=n(3)) RETURN
      ng=SIZE(gaspump,1)
      IF (.NOT.ALL(IEEE_IS_FINITE(gaspump))) RETURN
      IF (ANY(intbndgas<0) .OR. ANY(intbndgas>nchem)) RETURN
      IF (ANY(gaspump/=0.0_DP .AND. intbndgas==0)) RETURN
      ! read_gaspump currently overwrites slot 1 for a second record
      ! at the same cell. Refuse incomplete data instead of losing mass.
      IF (COUNT(intbndgas>0)/=nGasRecords) THEN
        diagnostic%FailedStage='gas pump record count mismatch (possible overwritten duplicate)'
        ierr=LegacyBoundaryUnsupported
        RETURN
      END IF
      IF (ANY(gaspump/=0.0_DP) .AND. .NOT.gasRateAtDonorConditions) THEN
        diagnostic%FailedStage='gas volumetric rate reference state not confirmed'
        ierr=LegacyBoundaryUnsupported
        RETURN
      END IF
    ELSE
      IF (nGasRecords/=0) RETURN
    END IF

    ALLOCATE(pending(SIZE(g%Cell)),STAT=stat)
    IF (stat/=0) THEN
      ierr=LegacyBoundaryAllocation
      RETURN
    END IF
    id=0
    DO k=1,n(3)
      DO j=1,n(2)
        DO i=1,n(1)
          id=id+1
          diagnostic%CellXYZ=[i,j,k]
          diagnostic%FailedStage='cell component basis'
          ierr=LegacyBoundaryInvalid
          IF (.NOT.ALLOCATED(g%Cell(id)%Chemistry%AqStoich)) RETURN
          nc=SIZE(g%Cell(id)%Chemistry%AqStoich,2)
          IF (nc<1) RETURN
          lcount=0
          gcount=0
          IF (PRESENT(qg)) THEN
            DO p=1,npump(i,j,k)
              IF (.NOT.FiniteRange([qg(p,i,j,k)])) RETURN
              IF (qg(p,i,j,k)/=0.0_DP) lcount=lcount+1
            END DO
          END IF
          IF (PRESENT(gaspump)) gcount=COUNT(gaspump(:,i,j,k)/=0.0_DP)
          IF (lcount+gcount==0) CYCLE
          existing=0
          IF (ALLOCATED(g%Cell(id)%Boundary)) existing=SIZE(g%Cell(id)%Boundary)
          diagnostic%FailedStage='allocate local boundary records'
          ALLOCATE(pending(id)%Values(existing+lcount+gcount),STAT=stat)
          IF (stat/=0) THEN
            ierr=LegacyBoundaryAllocation
            RETURN
          END IF
          IF (existing>0) pending(id)%Values(:existing)=g%Cell(id)%Boundary
          m=existing
          DO p=1,npump(i,j,k)
            diagnostic%Record=p
            diagnostic%FailedStage='liquid pump condition or feed'
            cond=intbnd(p,i,j,k)
            diagnostic%Condition=cond
            IF (cond<1 .OR. cond>nchem) RETURN
            rate=qg(p,i,j,k)/secondsPerYear
            IF (rate==0.0_DP) THEN
              IF (qg(p,i,j,k)/=0.0_DP) RETURN
              CYCLE
            END IF
            m=m+1
            pending(id)%Values(m)%LiquidRate=rate
            IF (rate>0.0_DP) THEN
              IF (.NOT.ValidFeed(liquidFeed(cond),nc,.FALSE.)) RETURN
              pending(id)%Values(m)%LiquidFeed=liquidFeed(cond)
            END IF
          END DO
          DO p=1,ng
            diagnostic%Record=p
            diagnostic%FailedStage='gas pump condition or feed'
            IF (.NOT.FiniteRange([gaspump(p,i,j,k)])) RETURN
            rate=gaspump(p,i,j,k)/secondsPerYear
            IF (rate==0.0_DP) THEN
              IF (gaspump(p,i,j,k)/=0.0_DP) RETURN
              CYCLE
            END IF
            cond=intbndgas(p,i,j,k)
            diagnostic%Condition=cond
            IF (cond<1 .OR. cond>nchem) RETURN
            m=m+1
            pending(id)%Values(m)%GasRate=rate
            IF (rate>0.0_DP) THEN
              IF (.NOT.ValidFeed(gasFeed(cond),nc,.TRUE.)) RETURN
              pending(id)%Values(m)%GasFeed=gasFeed(cond)
            END IF
          END DO
          IF (m/=SIZE(pending(id)%Values)) RETURN
        END DO
      END DO
    END DO
    ! No accepted grid changes until ALL records pass.
    DO id=1,SIZE(g%Cell)
      IF (ALLOCATED(pending(id)%Values)) CALL MOVE_ALLOC(pending(id)%Values,g%Cell(id)%Boundary)
    END DO
    diagnostic=LegacyBoundaryDiagnostic()
    ierr=LegacyBoundaryOK
  END SUBROUTINE
END MODULE MultiphaseLegacyBoundaries
