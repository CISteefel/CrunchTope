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

MODULE MultiphaseRestart
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT8,INT64,FILE_STORAGE_SIZE
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult,EvaluateCellChemistry,CellChemistryOK,CompatibleGasEOS
  USE GasMixtureEOS, ONLY: GasEOSPengRobinson
  USE MultiphaseBoundaryConditions, ONLY: PrescribedMultiphaseBoundary,PhaseBoundaryFeed, &
       EvaluateMultiphaseBoundary,BoundaryOK,PhasePressureBoundary
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper, ONLY: MultiphaseClock
  USE MultiphaseDriver, ONLY: MultiphaseBalance
  IMPLICIT NONE
  PRIVATE

  ! Independent versioned restart, not the legacy restart.F90 format.
  ! Native unformatted stream (same representation/endian/compiler family).
  ! Caller must rebuild the identical immutable model and provide a
  ! stable identity of the full input/database/material/kinetic model.
  ! Topology, basic geometry, component basis and mineral order are checked.
  ! No PETSc handles or derived trial-state caches are serialized.
  ! Version 2 stores fixed exterior constitutive data (NOT trial caches)
  ! and independent phase-pressure controls. Version 1 can still be read
  ! for grids without those controls. The rebuilt immutable model must
  ! retain the same transport options and thermodynamic reference data.
  ! Version 3 adds the preceding accepted primary vector when a temporal
  ! controller is active. Version 2 remains writable without that history;
  ! both earlier formats remain readable and bootstrap curvature control.
  ! Versions 4/5 add PR metadata and retain the without/with-history distinction.
  ! Dynamic forcing, accepted inventories, mineral amounts and clock
  ! ARE serialized. Future forcing/output schedules remain caller-owned.
  ! Use unique filenames: STATUS='NEW' never replaces a good checkpoint.
  ! Trailer and modular byte checksum reject truncated/corrupted files.
  ! On read, stage all changes, verify compatibility and inventory
  ! consistency, close successfully, THEN commit the accepted state.
  INTEGER(I4B), PARAMETER, PUBLIC :: MPRestartOK=0,MPRestartInvalid=1,MPRestartIO=2, &
       MPRestartCorrupt=3,MPRestartMismatch=4,MPRestartAllocation=5
  CHARACTER(*), PARAMETER :: Magic='CRUNCHFLOW_MULTIPHASE_RESTART',EndMagic='CF_MP_COMPLETE'
  INTEGER(I4B), PARAMETER :: FormatVersion=3,BoundaryFormatVersion=2,OldFormatVersion=1
  INTEGER(I4B), PARAMETER :: PRFormatVersion=4,PRHistoryFormatVersion=5
  INTEGER(INT64), PARAMETER :: ModPrime=2147483647_INT64
  INTEGER, PARAMETER :: IdentityLength=128
  REAL(DP), PARAMETER :: MatchTolerance=2.0E-12_DP

  TYPE, PUBLIC :: MultiphaseRestartHistory
    LOGICAL :: Ready=.FALSE.
    REAL(DP) :: TimeSec=0.0_DP
    TYPE(MultiphaseBalance) :: Balance
    REAL(DP), ALLOCATABLE :: AbsoluteStorage(:) ! absolute cell inventories at checkpoint
  END TYPE

  TYPE :: RestartCell
    REAL(DP), ALLOCATABLE :: VF(:),External(:)
    REAL(DP) :: Power=0.0_DP
    TYPE(PrescribedMultiphaseBoundary), ALLOCATABLE :: Boundary(:)
  END TYPE

  TYPE :: RestartPayload
    TYPE(MultiphaseClock) :: Clock
    TYPE(MultiphaseRestartHistory) :: History
    REAL(DP), ALLOCATABLE :: X(:),Mobile(:,:),Energy(:),Reservoir(:,:)
    TYPE(RestartCell), ALLOCATABLE :: Cell(:)
  END TYPE

  PUBLIC :: WriteMultiphaseRestart,ReadMultiphaseRestart,MergeMultiphaseRestartBalance
CONTAINS

  PURE LOGICAL FUNCTION Finite(v) RESULT(ok)
    REAL(DP), INTENT(IN) :: v(:)
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE(v))) RETURN
    IF (ANY(ABS(v)>1.0E300_DP)) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION Matching(a,b) RESULT(ok)
    REAL(DP), INTENT(IN) :: a(:),b(:)
    ok=.FALSE.
    IF (SIZE(a)/=SIZE(b)) RETURN
    IF (.NOT.Finite(a) .OR. .NOT.Finite(b)) RETURN
    ok=ALL(ABS(a-b)<=MatchTolerance*MAX(ABS(a),ABS(b),1.0E-20_DP))
  END FUNCTION

  PURE LOGICAL FUNCTION ValidBalance(b,nc) RESULT(ok)
    TYPE(MultiphaseBalance), INTENT(IN) :: b
    INTEGER, INTENT(IN) :: nc
    ok=.FALSE.
    IF (.NOT.b%Ready .OR. b%nComponent/=nc) RETURN
    IF (.NOT.ALLOCATED(b%Initial) .OR. .NOT.ALLOCATED(b%Current) .OR. .NOT.ALLOCATED(b%Reaction) .OR. &
        .NOT.ALLOCATED(b%External) .OR. .NOT.ALLOCATED(b%PhaseBoundary) .OR. .NOT.ALLOCATED(b%Reservoir) .OR. &
        .NOT.ALLOCATED(b%Defect) .OR. .NOT.ALLOCATED(b%Scale) .OR. .NOT.ALLOCATED(b%RelativeDefect)) RETURN
    IF (ANY([SIZE(b%Initial),SIZE(b%Current),SIZE(b%Reaction),SIZE(b%External),SIZE(b%PhaseBoundary), &
         SIZE(b%Reservoir),SIZE(b%Defect),SIZE(b%Scale),SIZE(b%RelativeDefect)]/=nc+1)) RETURN
    IF (.NOT.Finite(b%Initial) .OR. .NOT.Finite(b%Current) .OR. .NOT.Finite(b%Reaction) .OR. &
        .NOT.Finite(b%External) .OR. .NOT.Finite(b%PhaseBoundary) .OR. .NOT.Finite(b%Reservoir) .OR. &
        .NOT.Finite(b%Defect) .OR. .NOT.Finite(b%Scale) .OR. .NOT.Finite(b%RelativeDefect)) RETURN
    IF (ANY(b%Scale<0.0_DP) .OR. ANY(b%RelativeDefect<0.0_DP)) RETURN
    ok=.TRUE.
  END FUNCTION

  INTEGER FUNCTION NumberReservoirs(g) RESULT(nr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    nr=0
    IF (ALLOCATED(g%Reservoir)) nr=SIZE(g%Reservoir)
  END FUNCTION

  LOGICAL FUNCTION ValidModel(g,state,id) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    CHARACTER(*), INTENT(IN) :: id
    INTEGER :: i,n,nc,neq,nr
    ok=.FALSE.
    IF (FILE_STORAGE_SIZE/=8 .OR. STORAGE_SIZE(0_INT8)/=8 .OR. STORAGE_SIZE(0_INT64)/=64 .OR. &
        STORAGE_SIZE(0_I4B)/=32 .OR. STORAGE_SIZE(1.0_DP)/=64 .OR. STORAGE_SIZE('a')/=8) RETURN
    IF (LEN_TRIM(id)<1 .OR. LEN_TRIM(id)>IdentityLength) RETURN
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready .OR. .NOT.state%Old%Ready) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face) .OR. .NOT.ALLOCATED(state%X)) RETURN
    IF (.NOT.ALLOCATED(state%Old%Mobile) .OR. .NOT.ALLOCATED(state%Old%Energy)) RETURN
    n=state%Graph%nCell
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    IF (n<1 .OR. nc<1 .OR. neq/=nc+4) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(g%Cell)/=n .OR. SIZE(g%Face)/=state%Graph%nFace .OR. SIZE(state%X)/=n*neq) RETURN
    IF (ANY(SHAPE(state%Old%Mobile)/=[nc,n]) .OR. SIZE(state%Old%Energy)/=n) RETURN
    IF (.NOT.Finite(g%Cell%Volume)) RETURN
    IF (ANY(g%Cell%Volume<=0.0_DP) .OR. ANY(g%Cell%Volume>1.0E90_DP)) RETURN
    IF (.NOT.ALLOCATED(g%Cell(1)%Chemistry%AqStoich) .OR. .NOT.ALLOCATED(g%Cell(1)%Chemistry%GasStoich) .OR. &
        .NOT.ALLOCATED(g%Cell(1)%Chemistry%SpeciesWeight)) RETURN
    DO i=1,n
      IF (.NOT.CompatibleGasEOS(g%Cell(1)%Chemistry,g%Cell(i)%Chemistry)) RETURN
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mineral)) RETURN
      IF (.NOT.ALLOCATED(g%Cell(i)%Chemistry%AqStoich) .OR. &
          .NOT.ALLOCATED(g%Cell(i)%Chemistry%GasStoich) .OR. &
          .NOT.ALLOCATED(g%Cell(i)%Chemistry%SpeciesWeight)) RETURN
      IF (ANY(SHAPE(g%Cell(i)%Chemistry%AqStoich)/=SHAPE(g%Cell(1)%Chemistry%AqStoich)) .OR. &
          ANY(SHAPE(g%Cell(i)%Chemistry%GasStoich)/=SHAPE(g%Cell(1)%Chemistry%GasStoich)) .OR. &
          SIZE(g%Cell(i)%Chemistry%SpeciesWeight)/=SIZE(g%Cell(1)%Chemistry%SpeciesWeight)) RETURN
    END DO
    nr=NumberReservoirs(g)
    DO i=1,nr
      IF (.NOT.CompatibleGasEOS(g%Cell(1)%Chemistry,g%Reservoir(i)%Chemistry)) RETURN
      IF (.NOT.ALLOCATED(g%Reservoir(i)%X)) RETURN
      IF (SIZE(g%Reservoir(i)%X)/=neq) RETURN
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE InitPayload(g,state,p,ierr)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(RestartPayload), INTENT(OUT) :: p
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,nc,neq,nr,i,stat
    n=state%Graph%nCell
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    nr=NumberReservoirs(g)
    ierr=MPRestartAllocation
    ALLOCATE(p%X(n*neq),p%Mobile(nc,n),p%Energy(n),p%Reservoir(neq,nr),p%Cell(n), &
         p%History%AbsoluteStorage(nc+1),STAT=stat)
    IF (stat/=0) RETURN
    ASSOCIATE(b=>p%History%Balance)
      ALLOCATE(b%Initial(nc+1),b%Current(nc+1),b%Reaction(nc+1),b%External(nc+1), &
           b%PhaseBoundary(nc+1),b%Reservoir(nc+1),b%Defect(nc+1),b%Scale(nc+1),b%RelativeDefect(nc+1),STAT=stat)
      IF (stat/=0) RETURN
      b%nComponent=nc
    END ASSOCIATE
    DO i=1,n
      ALLOCATE(p%Cell(i)%VF(SIZE(g%Cell(i)%Minerals%Mineral)),STAT=stat)
      IF (stat/=0) RETURN
    END DO
    ierr=MPRestartOK
  END SUBROUTINE

  SUBROUTINE Totals(g,p,total,abstotal)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(RestartPayload), INTENT(IN) :: p
    REAL(DP), INTENT(OUT) :: total(:),abstotal(:)
    INTEGER :: i
    total=0.0_DP
    abstotal=0.0_DP
    DO i=1,SIZE(g%Cell)
      total=total+g%Cell(i)%Volume*[p%Mobile(:,i),p%Energy(i)]
      abstotal=abstotal+g%Cell(i)%Volume*ABS([p%Mobile(:,i),p%Energy(i)])
    END DO
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidSavedFeed(f,nc) RESULT(ok)
    TYPE(PhaseBoundaryFeed), INTENT(IN) :: f
    INTEGER, INTENT(IN) :: nc
    ok=.FALSE.
    IF (.NOT.Finite([f%EnthalpyDensity,f%MassDensity,f%GasMolarDensity])) RETURN
    IF (ALLOCATED(f%Component)) THEN
      IF (SIZE(f%Component)/=nc .OR. .NOT.Finite(f%Component)) RETURN
    ELSE
      IF (f%Ready) RETURN
    END IF
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION HasNewControls(b) RESULT(ok)
    TYPE(PrescribedMultiphaseBoundary), INTENT(IN) :: b
    ok=b%LiquidPressure%PressurePa/=0.0_DP .OR. b%GasPressure%PressurePa/=0.0_DP .OR. &
       b%LiquidPressure%OutflowOnly .OR. b%GasPressure%OutflowOnly .OR. &
       ALLOCATED(b%LiquidDiffusionState) .OR. ALLOCATED(b%GasDiffusionState)
  END FUNCTION

  LOGICAL FUNCTION OldFormatCompatible(g) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    INTEGER :: i,j
    ok=.FALSE.
    DO i=1,SIZE(g%Cell)
      IF (.NOT.ALLOCATED(g%Cell(i)%Boundary)) CYCLE
      DO j=1,SIZE(g%Cell(i)%Boundary)
        IF (HasNewControls(g%Cell(i)%Boundary(j))) RETURN
      END DO
    END DO
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidPressure(p) RESULT(ok)
    TYPE(PhasePressureBoundary), INTENT(IN) :: p
    ok=Finite([p%PressurePa,p%Donor%PressureAbsPa,p%Donor%RelativePermeability, &
         p%Donor%Fluid%MassDensity,p%Donor%Fluid%DynamicViscosity,p%Donor%Fluid%IsothermalCompressibility])
    IF (.NOT.ok) RETURN
    ok=p%PressurePa>=0.0_DP
  END FUNCTION

  PURE LOGICAL FUNCTION ValidFixedDiffusion(c,nc,ns,ng,gas) RESULT(ok)
    TYPE(CellChemistryResult), INTENT(IN) :: c
    INTEGER, INTENT(IN) :: nc,ns,ng
    LOGICAL, INTENT(IN) :: gas
    ok=.FALSE.
    IF (.NOT.c%Ready) RETURN
    IF (.NOT.ALLOCATED(c%Flow%LiquidDiffusionCoordinate) .OR. .NOT.ALLOCATED(c%Flow%GasMoleFraction) .OR. &
        .NOT.ALLOCATED(c%SpeciesMolality) .OR. .NOT.ALLOCATED(c%LnGamma) .OR. .NOT.ALLOCATED(c%Direction)) RETURN
    IF (SIZE(c%Flow%LiquidDiffusionCoordinate)/=nc .OR. SIZE(c%Flow%GasMoleFraction)/=ng .OR. &
        SIZE(c%SpeciesMolality)/=nc+ns .OR. SIZE(c%LnGamma)/=nc+ns) RETURN
    IF (.NOT.Finite(c%Flow%LiquidDiffusionCoordinate) .OR. .NOT.Finite(c%Flow%GasMoleFraction) .OR. &
        .NOT.Finite(c%SpeciesMolality) .OR. .NOT.Finite(c%LnGamma)) RETURN
    IF (.NOT.Finite([c%Flow%Porosity,c%Flow%GasSaturation,c%Flow%WaterBasis,c%Flow%GasMolarDensity, &
         c%Flow%DispersionLiquid,c%Flow%DispersionGas,c%Flow%Gas%PressureAbsPa,c%Energy%TemperatureK])) RETURN
    IF (c%Flow%Porosity<0.0_DP .OR. c%Flow%Porosity>1.0_DP .OR. &
        c%Flow%GasSaturation<0.0_DP .OR. c%Flow%GasSaturation>=1.0_DP) RETURN
    IF (gas .AND. c%Flow%GasSaturation<=0.0_DP) RETURN
    IF (MIN(c%Flow%WaterBasis,c%Flow%GasMolarDensity,c%Flow%Gas%PressureAbsPa,c%Energy%TemperatureK)<=0.0_DP) RETURN
    IF (MIN(c%Flow%DispersionLiquid,c%Flow%DispersionGas)<0.0_DP) RETURN
    IF (ANY(c%SpeciesMolality<0.0_DP) .OR. ANY(c%Flow%GasMoleFraction<0.0_DP)) RETURN
    IF (ABS(SUM(c%Flow%GasMoleFraction)-1.0_DP)>1.0E-10_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidBoundaryRecord(b,nc,ns,ng) RESULT(ok)
    TYPE(PrescribedMultiphaseBoundary), INTENT(IN) :: b
    INTEGER, INTENT(IN) :: nc,ns,ng
    ok=.FALSE.
    IF (.NOT.ValidSavedFeed(b%LiquidFeed,nc) .OR. .NOT.ValidSavedFeed(b%GasFeed,nc)) RETURN
    IF (.NOT.ValidPressure(b%LiquidPressure) .OR. .NOT.ValidPressure(b%GasPressure)) RETURN
    IF (.NOT.Finite([b%PressureNormalK,b%PressureGeometry%Area,b%PressureGeometry%LeftDistance, &
         b%PressureGeometry%RightDistance,b%PressureGeometry%GravityNormal,b%DiffusionGeometry%Area, &
         b%DiffusionGeometry%LeftDistance,b%DiffusionGeometry%RightDistance,b%DiffusionGeometry%GravityNormal])) RETURN
    IF (ALLOCATED(b%LiquidDiffusionState)) THEN
      IF (.NOT.ValidFixedDiffusion(b%LiquidDiffusionState,nc,ns,ng,.FALSE.)) RETURN
    END IF
    IF (ALLOCATED(b%GasDiffusionState)) THEN
      IF (.NOT.ValidFixedDiffusion(b%GasDiffusionState,nc,ns,ng,.TRUE.)) RETURN
    END IF
    ok=.TRUE.
  END FUNCTION

  LOGICAL FUNCTION ValidPayload(g,state,p) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(RestartPayload), INTENT(IN) :: p
    TYPE(CellChemistryResult) :: c
    INTEGER :: i,j,o,nc,neq
    INTEGER(I4B) :: code
    REAL(DP) :: total(state%Graph%Layout%Isothermal%nComponent+1),abstotal(SIZE(p%History%AbsoluteStorage))
    REAL(DP) :: rate(state%Graph%Layout%Isothermal%nComponent),power
    REAL(DP) :: dr(state%Graph%Layout%Isothermal%nComponent,state%Graph%Layout%nEquation)
    REAL(DP) :: dh(state%Graph%Layout%nEquation)
    ok=.FALSE.
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    IF (.NOT.p%Clock%Ready .OR. .NOT.p%History%Ready) RETURN
    IF (.NOT.Finite([p%Clock%TimeSec,p%Clock%NextDtSec,p%Clock%LastDtSec])) RETURN
    IF (p%Clock%TimeSec<0.0_DP .OR. p%Clock%TimeSec>1.0E100_DP .OR. p%Clock%NextDtSec<=0.0_DP .OR. &
        p%Clock%NextDtSec>1.0E100_DP .OR. p%Clock%LastDtSec<0.0_DP .OR. p%Clock%LastDtSec>p%Clock%TimeSec) RETURN
    IF (p%Clock%AcceptedSteps<0 .OR. p%Clock%RejectedAttempts<0) RETURN
    IF (ALLOCATED(p%Clock%PreviousX)) THEN
      IF (SIZE(p%Clock%PreviousX)/=SIZE(p%X)) RETURN
      IF (p%Clock%AcceptedSteps<1 .OR. p%Clock%LastDtSec<=0.0_DP) RETURN
      IF (.NOT.Finite(p%Clock%PreviousX)) RETURN
      IF (ANY(ABS(p%Clock%PreviousX)>1.0E100_DP)) RETURN
    END IF
    IF (p%History%TimeSec/=p%Clock%TimeSec .OR. .NOT.ValidBalance(p%History%Balance,nc)) RETURN
    IF (.NOT.Finite(p%X)) RETURN
    IF (ANY(ABS(p%X)>1.0E100_DP)) RETURN
    IF (.NOT.Finite(p%Energy)) RETURN
    IF (ANY(ABS(p%Energy)>1.0E100_DP)) RETURN
    DO i=1,SIZE(g%Cell)
      IF (.NOT.Finite(p%Mobile(:,i))) RETURN
      IF (ANY(ABS(p%Mobile(:,i))>1.0E100_DP)) RETURN
      IF (.NOT.Finite(p%Cell(i)%VF) .OR. .NOT.Finite([p%Cell(i)%Power])) RETURN
      IF (ANY(p%Cell(i)%VF<0.0_DP) .OR. ANY(p%Cell(i)%VF>1.0_DP)) RETURN
      IF (SIZE(p%Cell(i)%VF)/=SIZE(g%Cell(i)%Minerals%Mineral)) RETURN
      IF (ALLOCATED(p%Cell(i)%External)) THEN
        IF (SIZE(p%Cell(i)%External)/=nc .OR. .NOT.Finite(p%Cell(i)%External)) RETURN
      END IF
      o=(i-1)*neq
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,p%X(o+1:o+neq),c,code)
      IF (code/=CellChemistryOK) RETURN
      ! Recompute for validation only. The exact saved accepted inventory
      ! remains the old-time storage used in the resumed Newton solve.
      IF (.NOT.Matching(c%MobileInventory,p%Mobile(:,i))) RETURN
      IF (.NOT.Matching([c%EnergyDensity],[p%Energy(i)])) RETURN
      IF (ALLOCATED(p%Cell(i)%Boundary)) THEN
        DO j=1,SIZE(p%Cell(i)%Boundary)
          IF (.NOT.ValidBoundaryRecord(p%Cell(i)%Boundary(j),nc,SIZE(g%Cell(i)%Chemistry%AqStoich,1), &
               SIZE(g%Cell(i)%Chemistry%GasStoich,1))) RETURN
          ! Exercise both residual and analytical boundary Jacobian on the
          ! saved accepted cell. This also validates pressure donor states
          ! and the compact, fixed exterior diffusion representation.
          CALL EvaluateMultiphaseBoundary(p%Cell(i)%Boundary(j),c,.TRUE.,rate,power,dr,dh,code, &
               g%Cell(i)%Chemistry,g%Diffusion,g%LiquidDiffusionHRef,g%LiquidDiffusionCp,g%LiquidDiffusionTRef)
          IF (code/=BoundaryOK) RETURN
        END DO
      END IF
    END DO
    DO i=1,NumberReservoirs(g)
      IF (.NOT.Finite(p%Reservoir(:,i))) RETURN
      CALL EvaluateCellChemistry(g%Reservoir(i)%Chemistry,p%Reservoir(:,i),c,code)
      IF (code/=CellChemistryOK) RETURN
    END DO
    CALL Totals(g,p,total,abstotal)
    IF (.NOT.Matching(total,p%History%Balance%Current) .OR. .NOT.Matching(abstotal,p%History%AbsoluteStorage)) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE TransferHeader(u,reading,g,state,id,format,ierr)
    INTEGER, INTENT(IN) :: u
    LOGICAL, INTENT(IN) :: reading
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    CHARACTER(*), INTENT(IN) :: id
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B), INTENT(INOUT) :: format
    INTEGER(I4B) :: header(12),h(12),version,face(3),count,waterGas
    INTEGER :: i,j,ios,nc,ns,ng,stat
    REAL(DP) :: v(6),expected(6),mv
    REAL(DP), ALLOCATABLE :: aq(:,:),gas(:,:),mw(:),pr(:,:),savedPR(:,:),kij(:,:),savedKij(:,:)
    CHARACTER(LEN(Magic)) :: token
    CHARACTER(IdentityLength) :: identity,saved
    nc=state%Graph%Layout%Isothermal%nComponent
    ns=SIZE(g%Cell(1)%Chemistry%AqStoich,1)
    ng=SIZE(g%Cell(1)%Chemistry%GasStoich,1)
    ASSOCIATE(l=>state%Graph%Layout)
      header=[state%Graph%nCell,state%Graph%nFace,INT(NumberReservoirs(g),I4B),l%nEquation, &
           INT(nc,I4B),INT(ns,I4B),INT(ng,I4B),l%Isothermal%Pressure,l%Isothermal%IonicStrength, &
           l%Isothermal%WaterActivity,l%Isothermal%GasSaturation,l%Temperature]
    END ASSOCIATE
    identity=id
    ierr=MPRestartIO
    IF (reading) THEN
      READ(u,POS=1_INT64,IOSTAT=ios) token,format,saved,h
      IF (ios/=0) RETURN
      ierr=MPRestartMismatch
      IF (token/=Magic .OR. saved/=identity .OR. ANY(h/=header)) RETURN
      IF (format/=FormatVersion .AND. format/=BoundaryFormatVersion .AND. format/=OldFormatVersion .AND. &
          format/=PRFormatVersion .AND. format/=PRHistoryFormatVersion) RETURN
      IF ((format==PRFormatVersion .OR. format==PRHistoryFormatVersion) .NEQV. &
          (g%Cell(1)%Chemistry%GasEOSModel==GasEOSPengRobinson)) RETURN
      IF (format==OldFormatVersion) THEN
        IF (.NOT.OldFormatCompatible(g)) RETURN
      END IF
      ierr=MPRestartAllocation
      ALLOCATE(aq(ns,nc),gas(ng,nc),mw(SIZE(g%Cell(1)%Chemistry%SpeciesWeight)),STAT=stat)
      IF (stat/=0) RETURN
      ierr=MPRestartIO
      READ(u,IOSTAT=ios) aq,gas,mw
      IF (ios/=0) RETURN
      ierr=MPRestartMismatch
      IF (ANY(aq/=g%Cell(1)%Chemistry%AqStoich) .OR. ANY(gas/=g%Cell(1)%Chemistry%GasStoich) .OR. &
           ANY(mw/=g%Cell(1)%Chemistry%SpeciesWeight)) RETURN
    ELSE
      WRITE(u,IOSTAT=ios) Magic,format,identity,header
      IF (ios/=0) RETURN
      WRITE(u,IOSTAT=ios) g%Cell(1)%Chemistry%AqStoich,g%Cell(1)%Chemistry%GasStoich,g%Cell(1)%Chemistry%SpeciesWeight
      IF (ios/=0) RETURN
    END IF
    IF (format==PRFormatVersion .OR. format==PRHistoryFormatVersion) THEN
      ierr=MPRestartAllocation
      ALLOCATE(pr(ng,3),savedPR(ng,3),kij(ng,ng),savedKij(ng,ng),STAT=stat)
      IF (stat/=0) RETURN
      ASSOCIATE(a=>g%Cell(1)%Chemistry)
        pr(:,1)=a%GasPR%CriticalTemperatureK
        pr(:,2)=a%GasPR%CriticalPressurePa
        pr(:,3)=a%GasPR%AcentricFactor
        kij=0.0_DP
        IF (ALLOCATED(a%GasPR%BinaryInteraction)) kij=a%GasPR%BinaryInteraction
        ierr=MPRestartIO
        IF (reading) THEN
          READ(u,IOSTAT=ios) savedPR,savedKij,waterGas
          IF (ios/=0) RETURN
          ierr=MPRestartMismatch
          IF (ANY(savedPR/=pr) .OR. ANY(savedKij/=kij) .OR. waterGas/=a%IAPWSWaterGas) RETURN
        ELSE
          WRITE(u,IOSTAT=ios) pr,kij,a%IAPWSWaterGas
          IF (ios/=0) RETURN
        END IF
      END ASSOCIATE
    END IF
    DO i=1,SIZE(g%Cell)
      count=SIZE(g%Cell(i)%Minerals%Mineral)
      expected(:3)=[g%Cell(i)%Volume,g%Cell(i)%Chemistry%Porosity,g%Cell(i)%Chemistry%NormalPermeability]
      ierr=MPRestartIO
      IF (reading) THEN
        READ(u,IOSTAT=ios) v(:3),version
        IF (ios/=0) RETURN
        ierr=MPRestartMismatch
        IF (version/=count .OR. ANY(v(:3)/=expected(:3))) RETURN
      ELSE
        WRITE(u,IOSTAT=ios) expected(:3),count
        IF (ios/=0) RETURN
      END IF
      DO j=1,count
        ierr=MPRestartIO
        IF (reading) THEN
          READ(u,IOSTAT=ios) mv
          IF (ios/=0) RETURN
          ierr=MPRestartMismatch
          IF (mv/=g%Cell(i)%Minerals%Mineral(j)%MolarVolume) RETURN
        ELSE
          WRITE(u,IOSTAT=ios) g%Cell(i)%Minerals%Mineral(j)%MolarVolume
          IF (ios/=0) RETURN
        END IF
      END DO
    END DO
    DO i=1,SIZE(g%Face)
      ASSOCIATE(f=>g%Face(i))
        expected=[f%Geometry%Area,f%Geometry%LeftDistance,f%Geometry%RightDistance,f%Geometry%GravityNormal, &
             f%NormalKLeft,f%NormalKRight]
        ierr=MPRestartIO
        IF (reading) THEN
          READ(u,IOSTAT=ios) face,v
          IF (ios/=0) RETURN
          ierr=MPRestartMismatch
          IF (ANY(face/=[f%Left,f%Right,f%Reservoir]) .OR. ANY(v/=expected)) RETURN
        ELSE
          WRITE(u,IOSTAT=ios) f%Left,f%Right,f%Reservoir,expected
          IF (ios/=0) RETURN
        END IF
      END ASSOCIATE
    END DO
    ierr=MPRestartOK
  END SUBROUTINE

  SUBROUTINE TransferOptionalVector(u,reading,nc,v,ios)
    INTEGER, INTENT(IN) :: u,nc
    LOGICAL, INTENT(IN) :: reading
    REAL(DP), ALLOCATABLE, INTENT(INOUT) :: v(:)
    INTEGER, INTENT(OUT) :: ios
    INTEGER(I4B) :: n
    IF (reading) THEN
      READ(u,IOSTAT=ios) n
      IF (ios/=0) RETURN
      IF (n==-1) RETURN
      IF (n/=nc) THEN
        ios=1
        RETURN
      END IF
      ALLOCATE(v(n),STAT=ios)
      IF (ios/=0) RETURN
      READ(u,IOSTAT=ios) v
    ELSE
      n=-1
      IF (ALLOCATED(v)) n=SIZE(v)
      WRITE(u,IOSTAT=ios) n
      IF (ios/=0 .OR. n==-1) RETURN
      WRITE(u,IOSTAT=ios) v
    END IF
  END SUBROUTINE

  SUBROUTINE TransferFeed(u,reading,nc,f,ios)
    INTEGER, INTENT(IN) :: u,nc
    LOGICAL, INTENT(IN) :: reading
    TYPE(PhaseBoundaryFeed), INTENT(INOUT) :: f
    INTEGER, INTENT(OUT) :: ios
    INTEGER(I4B) :: flag
    IF (reading) THEN
      READ(u,IOSTAT=ios) flag,f%EnthalpyDensity,f%MassDensity,f%GasMolarDensity
      IF (ios/=0) RETURN
      IF (flag/=0 .AND. flag/=1) THEN
        ios=1
        RETURN
      END IF
      f%Ready=flag==1
    ELSE
      flag=MERGE(1_I4B,0_I4B,f%Ready)
      WRITE(u,IOSTAT=ios) flag,f%EnthalpyDensity,f%MassDensity,f%GasMolarDensity
      IF (ios/=0) RETURN
    END IF
    CALL TransferOptionalVector(u,reading,nc,f%Component,ios)
  END SUBROUTINE

  SUBROUTINE TransferGeometry(u,reading,geom,ios)
    INTEGER, INTENT(IN) :: u
    LOGICAL, INTENT(IN) :: reading
    TYPE(DarcyFaceGeometry), INTENT(INOUT) :: geom
    INTEGER, INTENT(OUT) :: ios
    IF (reading) THEN
      READ(u,IOSTAT=ios) geom%Area,geom%LeftDistance,geom%RightDistance,geom%GravityNormal
    ELSE
      WRITE(u,IOSTAT=ios) geom%Area,geom%LeftDistance,geom%RightDistance,geom%GravityNormal
    END IF
  END SUBROUTINE

  SUBROUTINE TransferPressure(u,reading,p,ios)
    INTEGER, INTENT(IN) :: u
    LOGICAL, INTENT(IN) :: reading
    TYPE(PhasePressureBoundary), INTENT(INOUT) :: p
    INTEGER, INTENT(OUT) :: ios
    INTEGER(I4B) :: flag
    ASSOCIATE(d=>p%Donor)
      IF (reading) THEN
        READ(u,IOSTAT=ios) p%PressurePa,flag,d%PressureAbsPa,d%RelativePermeability, &
             d%Fluid%MassDensity,d%Fluid%DynamicViscosity,d%Fluid%IsothermalCompressibility
        IF (ios/=0) RETURN
        IF (flag/=0 .AND. flag/=1) THEN
          ios=1
          RETURN
        END IF
        p%OutflowOnly=flag==1
      ELSE
        flag=MERGE(1_I4B,0_I4B,p%OutflowOnly)
        WRITE(u,IOSTAT=ios) p%PressurePa,flag,d%PressureAbsPa,d%RelativePermeability, &
             d%Fluid%MassDensity,d%Fluid%DynamicViscosity,d%Fluid%IsothermalCompressibility
      END IF
    END ASSOCIATE
  END SUBROUTINE

  SUBROUTINE TransferFixedDiffusion(u,reading,nc,ns,ng,c,ios)
    INTEGER, INTENT(IN) :: u,nc,ns,ng
    LOGICAL, INTENT(IN) :: reading
    TYPE(CellChemistryResult), ALLOCATABLE, INTENT(INOUT) :: c
    INTEGER, INTENT(OUT) :: ios
    INTEGER(I4B) :: flag
    ! The exterior is held fixed at the physical face. Save only the
    ! actual constitutive coordinates consumed by AddDiffusivePhase and
    ! the species-diffusion kernel, never the large derivative arrays.
    ! A restored c is a FROZEN BOUNDARY snapshot, not a full cell result.
    ! Direction(0) expresses that no exterior Newton unknown exists.
    ! If future kernels need new exterior coordinates, bump the format.
    IF (reading) THEN
      READ(u,IOSTAT=ios) flag
      IF (ios/=0) RETURN
      IF (flag==0) RETURN
      IF (flag/=1) THEN
        ios=1
        RETURN
      END IF
      ALLOCATE(c,STAT=ios)
      IF (ios/=0) RETURN
      ALLOCATE(c%Flow%LiquidDiffusionCoordinate(nc),c%Flow%GasMoleFraction(ng), &
           c%SpeciesMolality(nc+ns),c%LnGamma(nc+ns),c%Direction(0),STAT=ios)
      IF (ios/=0) RETURN
      READ(u,IOSTAT=ios) c%Flow%Porosity,c%Flow%GasSaturation,c%Flow%WaterBasis,c%Flow%GasMolarDensity, &
           c%Flow%DispersionLiquid,c%Flow%DispersionGas,c%Flow%Gas%PressureAbsPa,c%Energy%TemperatureK, &
           c%Flow%LiquidDiffusionCoordinate,c%Flow%GasMoleFraction,c%SpeciesMolality,c%LnGamma
      IF (ios/=0) RETURN
      c%Ready=.TRUE.
    ELSE
      flag=MERGE(1_I4B,0_I4B,ALLOCATED(c))
      WRITE(u,IOSTAT=ios) flag
      IF (ios/=0 .OR. flag==0) RETURN
      WRITE(u,IOSTAT=ios) c%Flow%Porosity,c%Flow%GasSaturation,c%Flow%WaterBasis,c%Flow%GasMolarDensity, &
           c%Flow%DispersionLiquid,c%Flow%DispersionGas,c%Flow%Gas%PressureAbsPa,c%Energy%TemperatureK, &
           c%Flow%LiquidDiffusionCoordinate,c%Flow%GasMoleFraction,c%SpeciesMolality,c%LnGamma
    END IF
  END SUBROUTINE

  SUBROUTINE TransferBoundary(u,reading,nc,ns,ng,format,b,ios)
    INTEGER, INTENT(IN) :: u,nc,ns,ng
    INTEGER(I4B), INTENT(IN) :: format
    LOGICAL, INTENT(IN) :: reading
    TYPE(PrescribedMultiphaseBoundary), INTENT(INOUT) :: b
    INTEGER, INTENT(OUT) :: ios
    INTEGER(I4B) :: flag
    IF (reading) THEN
      READ(u,IOSTAT=ios) b%LiquidRate,b%GasRate,b%HeatPower,flag,b%TemperatureK,b%AreaOverDistance
      IF (ios/=0) RETURN
      IF (flag/=0 .AND. flag/=1) THEN
        ios=1
        RETURN
      END IF
      b%FixedTemperature=flag==1
    ELSE
      flag=MERGE(1_I4B,0_I4B,b%FixedTemperature)
      WRITE(u,IOSTAT=ios) b%LiquidRate,b%GasRate,b%HeatPower,flag,b%TemperatureK,b%AreaOverDistance
      IF (ios/=0) RETURN
    END IF
    CALL TransferFeed(u,reading,nc,b%LiquidFeed,ios)
    IF (ios/=0) RETURN
    CALL TransferFeed(u,reading,nc,b%GasFeed,ios)
    IF (ios/=0 .OR. format==OldFormatVersion) RETURN
    CALL TransferPressure(u,reading,b%LiquidPressure,ios)
    IF (ios/=0) RETURN
    CALL TransferPressure(u,reading,b%GasPressure,ios)
    IF (ios/=0) RETURN
    CALL TransferGeometry(u,reading,b%PressureGeometry,ios)
    IF (ios/=0) RETURN
    CALL TransferGeometry(u,reading,b%DiffusionGeometry,ios)
    IF (ios/=0) RETURN
    IF (reading) THEN
      READ(u,IOSTAT=ios) b%PressureNormalK
    ELSE
      WRITE(u,IOSTAT=ios) b%PressureNormalK
    END IF
    IF (ios/=0) RETURN
    CALL TransferFixedDiffusion(u,reading,nc,ns,ng,b%LiquidDiffusionState,ios)
    IF (ios/=0) RETURN
    CALL TransferFixedDiffusion(u,reading,nc,ns,ng,b%GasDiffusionState,ios)
  END SUBROUTINE

  SUBROUTINE TransferPayload(u,reading,nc,ns,ng,format,p,ios)
    INTEGER, INTENT(IN) :: u,nc,ns,ng
    INTEGER(I4B), INTENT(IN) :: format
    LOGICAL, INTENT(IN) :: reading
    TYPE(RestartPayload), INTENT(INOUT) :: p
    INTEGER, INTENT(OUT) :: ios
    INTEGER :: i,j
    INTEGER(I4B) :: n
    INTEGER(INT64) :: length
    IF (reading) THEN
      READ(u,IOSTAT=ios) p%Clock%TimeSec,p%Clock%NextDtSec,p%Clock%LastDtSec, &
           p%Clock%AcceptedSteps,p%Clock%RejectedAttempts,p%X,p%Mobile,p%Energy,p%Reservoir
      IF (ios/=0) RETURN
    ELSE
      WRITE(u,IOSTAT=ios) p%Clock%TimeSec,p%Clock%NextDtSec,p%Clock%LastDtSec, &
           p%Clock%AcceptedSteps,p%Clock%RejectedAttempts,p%X,p%Mobile,p%Energy,p%Reservoir
      IF (ios/=0) RETURN
    END IF
    DO i=1,SIZE(p%Cell)
      ASSOCIATE(c=>p%Cell(i))
        IF (reading) THEN
          READ(u,IOSTAT=ios) c%VF,c%Power
        ELSE
          WRITE(u,IOSTAT=ios) c%VF,c%Power
        END IF
        IF (ios/=0) RETURN
        CALL TransferOptionalVector(u,reading,nc,c%External,ios)
        IF (ios/=0) RETURN
        IF (reading) THEN
          READ(u,IOSTAT=ios) n
          IF (ios/=0) RETURN
          IF (n==-1) CYCLE
          INQUIRE(UNIT=u,SIZE=length,IOSTAT=ios)
          IF (ios/=0) RETURN
          ! Each boundary consumes over 40 bytes. Limit a malformed count
          ! before allocation even if the checksum was deliberately forged.
          IF (n<0 .OR. INT(n,INT64)>length/40_INT64 .OR. n>1000000) THEN
            ios=1
            RETURN
          END IF
          ALLOCATE(c%Boundary(n),STAT=ios)
          IF (ios/=0) RETURN
        ELSE
          n=-1
          IF (ALLOCATED(c%Boundary)) n=SIZE(c%Boundary)
          WRITE(u,IOSTAT=ios) n
          IF (ios/=0) RETURN
          IF (n==-1) CYCLE
        END IF
        DO j=1,n
          CALL TransferBoundary(u,reading,nc,ns,ng,format,c%Boundary(j),ios)
          IF (ios/=0) RETURN
        END DO
      END ASSOCIATE
    END DO
    ASSOCIATE(b=>p%History%Balance)
      IF (reading) THEN
        READ(u,IOSTAT=ios) b%Initial,b%Current,b%Reaction,b%External,b%PhaseBoundary,b%Reservoir, &
             b%Defect,b%Scale,b%RelativeDefect,p%History%AbsoluteStorage
        IF (ios/=0) RETURN
        p%Clock%Ready=.TRUE.
        b%Ready=.TRUE.
        p%History%Ready=.TRUE.
        p%History%TimeSec=p%Clock%TimeSec
      ELSE
        WRITE(u,IOSTAT=ios) b%Initial,b%Current,b%Reaction,b%External,b%PhaseBoundary,b%Reservoir, &
             b%Defect,b%Scale,b%RelativeDefect,p%History%AbsoluteStorage
      END IF
    END ASSOCIATE
    IF (ios/=0) RETURN
    ! Previous accepted primary vector: ideal format 3 or PR history format 5.
    IF (format==FormatVersion .OR. format==PRHistoryFormatVersion) THEN
      IF (reading) THEN
        ALLOCATE(p%Clock%PreviousX(SIZE(p%X)),STAT=ios)
        IF (ios/=0) RETURN
        READ(u,IOSTAT=ios) p%Clock%PreviousX
      ELSE
        WRITE(u,IOSTAT=ios) p%Clock%PreviousX
      END IF
    END IF
  END SUBROUTINE

  SUBROUTINE Checksum(u,count,h,ios)
    ! Deterministic modular byte checksum. Not intended as a
    ! cryptographic signature. Arithmetic is bounded in signed int64.
    INTEGER, INTENT(IN) :: u
    INTEGER(INT64), INTENT(IN) :: count
    INTEGER(INT64), INTENT(OUT) :: h
    INTEGER, INTENT(OUT) :: ios
    INTEGER(INT8) :: buf(16384)
    INTEGER(INT64) :: pos
    INTEGER :: n,k
    h=0_INT64
    pos=1_INT64
    ios=0
    DO WHILE (pos<=count)
      n=INT(MIN(INT(SIZE(buf),INT64),count-pos+1_INT64))
      READ(u,POS=pos,IOSTAT=ios) buf(:n)
      IF (ios/=0) RETURN
      DO k=1,n
        h=MODULO(257_INT64*h+IAND(INT(buf(k),INT64),255_INT64),ModPrime)
      END DO
      pos=pos+n
    END DO
  END SUBROUTINE

  SUBROUTINE WriteMultiphaseRestart(path,id,g,state,clock,balance,ierr)
    CHARACTER(*), INTENT(IN) :: path,id
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseClock), INTENT(IN) :: clock
    TYPE(MultiphaseBalance), INTENT(IN) :: balance
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(RestartPayload) :: p
    INTEGER :: u,ios,cs,i,nc,ns,ng
    INTEGER(I4B) :: format
    INTEGER(INT64) :: endPos,h
    REAL(DP), ALLOCATABLE :: total(:)
    ierr=MPRestartInvalid
    IF (LEN_TRIM(path)==0 .OR. .NOT.ValidModel(g,state,id)) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    ns=SIZE(g%Cell(1)%Chemistry%AqStoich,1)
    ng=SIZE(g%Cell(1)%Chemistry%GasStoich,1)
    IF (.NOT.ValidBalance(balance,nc)) RETURN
    CALL InitPayload(g,state,p,ierr)
    IF (ierr/=MPRestartOK) RETURN
    p%Clock=clock
    p%X=state%X
    p%Mobile=state%Old%Mobile
    p%Energy=state%Old%Energy
    DO i=1,SIZE(g%Cell)
      p%Cell(i)%VF=g%Cell(i)%Minerals%Mineral%OldVolumeFraction
      p%Cell(i)%Power=g%Cell(i)%ExternalPower
      IF (ALLOCATED(g%Cell(i)%ExternalComponent)) p%Cell(i)%External=g%Cell(i)%ExternalComponent
      IF (ALLOCATED(g%Cell(i)%Boundary)) p%Cell(i)%Boundary=g%Cell(i)%Boundary
    END DO
    DO i=1,NumberReservoirs(g)
      p%Reservoir(:,i)=g%Reservoir(i)%X
    END DO
    p%History%Balance=balance
    p%History%Ready=.TRUE.
    p%History%TimeSec=clock%TimeSec
    ALLOCATE(total(nc+1),STAT=ios)
    IF (ios/=0) THEN
      ierr=MPRestartAllocation
      RETURN
    END IF
    ! Check broad range before extensive products.
    ierr=MPRestartInvalid
    IF (.NOT.Finite(p%Energy)) RETURN
    IF (ANY(ABS(p%Energy)>1.0E100_DP)) RETURN
    DO i=1,SIZE(g%Cell)
      IF (.NOT.Finite(p%Mobile(:,i))) RETURN
      IF (ANY(ABS(p%Mobile(:,i))>1.0E100_DP)) RETURN
    END DO
    CALL Totals(g,p,total,p%History%AbsoluteStorage)
    IF (.NOT.ValidPayload(g,state,p)) RETURN
    ierr=MPRestartIO
    OPEN(NEWUNIT=u,FILE=path,STATUS='NEW',ACCESS='STREAM',FORM='UNFORMATTED',ACTION='READWRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    format=BoundaryFormatVersion
    IF (ALLOCATED(p%Clock%PreviousX)) format=FormatVersion
    IF (g%Cell(1)%Chemistry%GasEOSModel==GasEOSPengRobinson) THEN
      format=PRFormatVersion
      IF (ALLOCATED(p%Clock%PreviousX)) format=PRHistoryFormatVersion
    END IF
    CALL TransferHeader(u,.FALSE.,g,state,id,format,ierr)
    IF (ierr/=MPRestartOK) GOTO 900
    ierr=MPRestartIO
    CALL TransferPayload(u,.FALSE.,nc,ns,ng,format,p,ios)
    IF (ios/=0) GOTO 900
    INQUIRE(UNIT=u,POS=endPos,IOSTAT=ios)
    IF (ios/=0) GOTO 900
    FLUSH(u,IOSTAT=ios)
    IF (ios/=0) GOTO 900
    CALL Checksum(u,endPos-1_INT64,h,ios)
    IF (ios/=0) GOTO 900
    WRITE(u,POS=endPos,IOSTAT=ios) h,EndMagic
    IF (ios/=0) GOTO 900
    ierr=MPRestartOK
900 CONTINUE
    CLOSE(u,IOSTAT=cs)
    IF (cs/=0 .AND. ierr==MPRestartOK) ierr=MPRestartIO
  END SUBROUTINE

  SUBROUTINE ReadMultiphaseRestart(path,id,g,state,clock,history,ierr)
    CHARACTER(*), INTENT(IN) :: path,id
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(MultiphaseClock), INTENT(INOUT) :: clock
    TYPE(MultiphaseRestartHistory), INTENT(INOUT) :: history
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(RestartPayload) :: p
    INTEGER :: u,ios,cs,i,nc,ns,ng
    INTEGER(I4B) :: format
    INTEGER(INT64) :: length,endPos,h,savedHash,actualPos
    CHARACTER(LEN(EndMagic)) :: trailer
    ierr=MPRestartInvalid
    IF (LEN_TRIM(path)==0 .OR. .NOT.ValidModel(g,state,id)) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    ns=SIZE(g%Cell(1)%Chemistry%AqStoich,1)
    ng=SIZE(g%Cell(1)%Chemistry%GasStoich,1)
    ierr=MPRestartIO
    OPEN(NEWUNIT=u,FILE=path,STATUS='OLD',ACCESS='STREAM',FORM='UNFORMATTED',ACTION='READ',IOSTAT=ios)
    IF (ios/=0) RETURN
    ierr=MPRestartCorrupt
    INQUIRE(UNIT=u,SIZE=length,IOSTAT=ios)
    IF (ios/=0) GOTO 900
    IF (length<LEN(Magic)+IdentityLength+64+8+LEN(EndMagic)) GOTO 900
    endPos=length-8_INT64-LEN(EndMagic)+1_INT64
    READ(u,POS=endPos,IOSTAT=ios) savedHash,trailer
    IF (ios/=0) GOTO 900
    IF (trailer/=EndMagic) GOTO 900
    CALL Checksum(u,endPos-1_INT64,h,ios)
    IF (ios/=0 .OR. h/=savedHash) GOTO 900
    ! TransferHeader explicitly resets the stream to POS=1 after checksum verification.
    format=0
    CALL TransferHeader(u,.TRUE.,g,state,id,format,ierr)
    IF (ierr/=MPRestartOK) GOTO 900
    CALL InitPayload(g,state,p,ierr)
    IF (ierr/=MPRestartOK) GOTO 900
    ierr=MPRestartCorrupt
    CALL TransferPayload(u,.TRUE.,nc,ns,ng,format,p,ios)
    IF (ios/=0) GOTO 900
    INQUIRE(UNIT=u,POS=actualPos,IOSTAT=ios)
    IF (ios/=0) GOTO 900
    IF (actualPos/=endPos) GOTO 900
    ierr=MPRestartMismatch
    IF (.NOT.ValidPayload(g,state,p)) GOTO 900
    ierr=MPRestartOK
900 CONTINUE
    CLOSE(u,IOSTAT=cs)
    IF (cs/=0 .AND. ierr==MPRestartOK) ierr=MPRestartIO
    IF (ierr/=MPRestartOK) RETURN

    ! All validation and I/O finished. Replace only dynamic fields.
    state%X=p%X
    state%Old%Mobile=p%Mobile
    state%Old%Energy=p%Energy
    DO i=1,SIZE(g%Cell)
      g%Cell(i)%Minerals%Mineral%OldVolumeFraction=p%Cell(i)%VF
      g%Cell(i)%ExternalPower=p%Cell(i)%Power
      CALL MOVE_ALLOC(p%Cell(i)%External,g%Cell(i)%ExternalComponent)
      CALL MOVE_ALLOC(p%Cell(i)%Boundary,g%Cell(i)%Boundary)
    END DO
    DO i=1,NumberReservoirs(g)
      g%Reservoir(i)%X=p%Reservoir(:,i)
    END DO
    clock=p%Clock
    history=p%History
  END SUBROUTINE

  SUBROUTINE MergeMultiphaseRestartBalance(history,interval,merged,ierr)
    ! Driver reports are per invocation. Merge a previously stored
    ! ledger with the newly integrated continuation ledger. The absolute
    ! storage at the junction was counted in interval%Scale; remove it
    ! once so the normalization matches uninterrupted integration.
    TYPE(MultiphaseRestartHistory), INTENT(IN) :: history
    TYPE(MultiphaseBalance), INTENT(IN) :: interval
    TYPE(MultiphaseBalance), INTENT(INOUT) :: merged
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseBalance) :: b
    INTEGER :: nc
    ierr=MPRestartInvalid
    IF (.NOT.history%Ready .OR. .NOT.ALLOCATED(history%AbsoluteStorage)) RETURN
    nc=history%Balance%nComponent
    IF (nc<1 .OR. SIZE(history%AbsoluteStorage)/=nc+1) RETURN
    IF (.NOT.ValidBalance(history%Balance,nc) .OR. .NOT.ValidBalance(interval,nc)) RETURN
    IF (.NOT.Matching(history%Balance%Current,interval%Initial)) RETURN
    IF (.NOT.Finite(history%AbsoluteStorage) .OR. ANY(history%AbsoluteStorage<0.0_DP)) RETURN
    b=interval
    b%Initial=history%Balance%Initial
    b%Reaction=history%Balance%Reaction+interval%Reaction
    b%External=history%Balance%External+interval%External
    b%PhaseBoundary=history%Balance%PhaseBoundary+interval%PhaseBoundary
    b%Reservoir=history%Balance%Reservoir+interval%Reservoir
    b%Scale=history%Balance%Scale+MAX(0.0_DP,interval%Scale-history%AbsoluteStorage)
    b%Defect=b%Current-b%Initial-b%Reaction-b%External-b%PhaseBoundary-b%Reservoir
    b%RelativeDefect=ABS(b%Defect)/MAX(b%Scale,ABS(b%Current),1.0E-30_DP)
    IF (.NOT.ValidBalance(b,nc)) RETURN
    merged=b
    ierr=MPRestartOK
  END SUBROUTINE
END MODULE MultiphaseRestart
