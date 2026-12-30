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

MODULE MultiphaseReaderCapture
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseLegacyInput, ONLY: LegacyConditionTable,LegacyInputDiagnostic, &
       CaptureParsedLegacyConditions,LegacyInputOK,LegacyInputInvalid,LegacyInputAllocation, &
       LegacyActivity,LegacyFreeSpecies,LegacyGas,ImportLegacyThermochemistry,ImportLegacyMineralEquilibria, &
       LegacyMineralEquilibria,BuildLegacyConditionSeed
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE PhaseEquilibrium, ONLY: GasFugacityReferencePa
  USE GasMixtureEOS, ONLY: GasEOSIdeal,GasEOSPengRobinson
  USE FluidProperties, ONLY: LiquidReferenceState
  USE ThermalProperties, ONLY: LiquidThermalReference,RockThermalReference
  USE InitializeMultiphaseMaterials, ONLY: BuildLegacyMaterialTemplates,GasMaterialSpecies, &
       MultiphaseMaterialSpec,MultiphaseMaterialDiagnostic,MaterialOK
  USE CapillaryProperties, ONLY: CapillaryParameterSet,ConvertRichardsVGMParameters,CapillaryOK
  USE InitializeMultiphaseChemistry, ONLY: MultiphaseConditionSeed,InitialChemistryOptions, &
       InitialChemistryDiagnostic,InitializeChemicalCondition,InitializeCellCondition,InitChemistryOK
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64,IOSTAT_END
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! The application path needs the parsed CONDITION data after StartTope
  ! has deallocated its legacy temporary arrays. Preserve input targets
  ! independently of guesses, then let the new initializer solve them.
  ! No legacy global arrays are modified. This is not a fluid state.
  INTEGER(I4B), PARAMETER, PUBLIC :: ReaderCaptureIO=101

  TYPE, PUBLIC :: CapturedChemicalSolution
    REAL(DP) :: TemperatureK=0.0_DP, IonicStrength=0.0_DP, WaterActivity=0.0_DP
    REAL(DP) :: NetCharge=0.0_DP, ScaledResidual=0.0_DP
    INTEGER(I4B) :: Iterations=0
    REAL(DP), ALLOCATABLE :: LnPrimaryMolality(:),LnPrimaryActivity(:),ComponentMolality(:),LnGasFugacity(:)
  END TYPE

  ! Spatial chemistry is an initial seed, not an initialized fluid state.
  ! The linear cell numbering is the same as the finite-volume adapter:
  ! ix + nx*((iy-1) + ny*(iz-1)); ghost cells are not included.
  TYPE, PUBLIC :: CapturedSpatialChemistry
    LOGICAL :: Ready=.FALSE.
    INTEGER(I4B) :: N(3)=0
    REAL(DP), ALLOCATABLE :: Dx(:),Dy(:),Dz(:,:,:),BulkVolumeM3(:)
    INTEGER(I4B), ALLOCATABLE :: ConditionIndex(:,:,:)
    LOGICAL, ALLOCATABLE :: FixedCell(:,:,:)
    REAL(DP), ALLOCATABLE :: LnPrimaryMolality(:,:),ComponentMolality(:,:)
    REAL(DP), ALLOCATABLE :: ConditionTemperatureK(:)
  END TYPE

  ! Initial constitutive fields, independent of the condition chemistry.
  ! K are raw intrinsic cell permeabilities (m2), not face averages.
  ! The material is ready before the mechanical state is initialized.
  TYPE, PUBLIC :: CapturedHydraulicMaterials
    LOGICAL :: Ready=.FALSE.
    REAL(DP), ALLOCATABLE :: Porosity(:,:,:),Kx(:,:,:),Ky(:,:,:),Kz(:,:,:)
    REAL(DP), ALLOCATABLE :: ThetaSaturated(:,:,:),ThetaResidual(:,:,:),AlphaPerMetre(:,:,:),PoreVolumeM3(:,:,:)
    TYPE(CapillaryParameterSet), ALLOCATABLE :: Capillary(:,:,:)
  END TYPE

  TYPE :: CapturedPhaseSpecification
    REAL(DP) :: LiquidPressurePa=0.0_DP,GasSaturation=0.0_DP
    LOGICAL :: FromBubble=.FALSE.
  END TYPE

  TYPE, PUBLIC :: CapturedCellPhaseSummary
    REAL(DP) :: PwPa=0.0_DP,PgPa=0.0_DP,PcPa=0.0_DP,PbubblePa=0.0_DP,LogPressureGap=0.0_DP
    REAL(DP) :: Sg=0.0_DP,TemperatureK=0.0_DP,WaterBasis=0.0_DP
    REAL(DP) :: RhoL=0.0_DP,RhoG=0.0_DP,Krw=0.0_DP,Krg=0.0_DP,EnergyDensity=0.0_DP
    REAL(DP) :: ULiquid=0.0_DP,UGas=0.0_DP,USolid=0.0_DP
    LOGICAL :: HasGas=.FALSE.
  END TYPE

  TYPE, PUBLIC :: CapturedInitialPhaseState
    LOGICAL :: Ready=.FALSE.
    TYPE(CellChemistryData) :: Reference
    TYPE(MultiphaseConditionSeed), ALLOCATABLE :: Seed(:) ! one mechanical/chemical seed per named condition
    ! X: existing Newton ordering, including P_w in the H2O slot.
    ! Bulk mobile component and total sensible fluid/rock energy storage;
    ! no mineral inventory or reaction progress is included in the mobile inventory.
    REAL(DP), ALLOCATABLE :: X(:,:),MobileInventory(:,:),LiquidComponent(:,:),GasComponent(:,:)
    REAL(DP), ALLOCATABLE :: GasY(:,:),GasSpeciesMolM3(:,:),GasFugacityPa(:,:)
    TYPE(CapturedCellPhaseSummary), ALLOCATABLE :: Cell(:)
  END TYPE

  TYPE, PUBLIC :: MultiphaseReaderData
    TYPE(LegacyConditionTable) :: Conditions
    CHARACTER(:), ALLOCATABLE :: ComponentName(:),ConditionName(:),GasName(:)
    LOGICAL :: ChemistryReady=.FALSE.
    TYPE(CapturedChemicalSolution), ALLOCATABLE :: SolvedChemistry(:)
    TYPE(CellChemistryData) :: ChemicalBasis
    TYPE(LegacyMineralEquilibria) :: MineralEquilibria
    TYPE(CapturedSpatialChemistry) :: Spatial
    TYPE(CapturedHydraulicMaterials) :: Hydraulic
    TYPE(CapturedInitialPhaseState) :: InitialPhase
  END TYPE
  TYPE(MultiphaseReaderData), SAVE, PROTECTED, PUBLIC :: CapturedMultiphaseInput
  PUBLIC :: ResetMultiphaseReaderCapture,CaptureMultiphaseReaderInput,WriteMultiphaseReaderAudit
  PUBLIC :: InitializeCapturedReaderChemistry,WriteCapturedChemistryAudit
  PUBLIC :: MapCapturedChemistryToGrid,WriteCapturedGridAudit
  PUBLIC :: ApplyCapturedMaterialZone,MapCapturedGridMaterials,WriteCapturedMaterialAudit
  PUBLIC :: InitializeCapturedPhaseStateFromFile,WriteCapturedPhaseAudits

CONTAINS

  SUBROUTINE ResetMultiphaseReaderCapture()
    TYPE(MultiphaseReaderData) :: empty
    CapturedMultiphaseInput=empty
  END SUBROUTINE

  SUBROUTINE CaptureMultiphaseReaderInput(guess,ctot,kind,phase,inputUnits,gaspp,ph, &
       componentNames,conditionNames,unsupported,diagnostic,ierr)
    REAL(DP), INTENT(IN) :: guess(:,:),ctot(:,:),gaspp(:,:),ph(:)
    INTEGER(I4B), INTENT(IN) :: kind(:,:),inputUnits(:)
    CHARACTER(*), INTENT(IN) :: phase(:,:),componentNames(:),conditionNames(:)
    LOGICAL, INTENT(IN) :: unsupported
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseReaderData) :: work
    REAL(DP), ALLOCATABLE :: target(:,:)
    INTEGER :: nc,nco,i,j,ios

    ierr=LegacyInputInvalid
    diagnostic%FailedStage='reader capture dimensions'
    nc=SIZE(guess,1)
    nco=SIZE(guess,2)
    IF (nc<1 .OR. nco<1) RETURN
    IF (ANY(SHAPE(ctot)/=SHAPE(guess)) .OR. ANY(SHAPE(kind)/=SHAPE(guess)) .OR. &
        ANY(SHAPE(phase)/=SHAPE(guess)) .OR. ANY(SHAPE(gaspp)/=SHAPE(guess))) RETURN
    IF (SIZE(ph)/=nco .OR. SIZE(inputUnits)/=nco .OR. SIZE(componentNames)/=nc .OR. &
        SIZE(conditionNames)/=nco) RETURN

    ALLOCATE(target(nc,nco),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    target=0.0_DP
    ! read_concentration sets CTOT to the numeric value that precedes
    ! either "species" or "activity". GUESS is only the optional seed.
    ! read_pH instead records numeric pH in PH, with -500 as the sentinel
    ! used when H+ was specified directly. No logarithmic target is passed
    ! to the bridge: the H+ activity is dimensionless 10**(-pH).
    DO j=1,nco
      DO i=1,nc
        IF (kind(i,j)/=LegacyActivity .AND. kind(i,j)/=LegacyFreeSpecies) CYCLE
        diagnostic%Condition=j
        diagnostic%Component=i
        diagnostic%FailedStage='prescribed activity/free species target'
        IF (kind(i,j)==LegacyActivity .AND. &
            (TRIM(componentNames(i))=='H+' .OR. TRIM(componentNames(i))=='h+')) THEN
          IF (.NOT.IEEE_IS_FINITE(ph(j))) RETURN
          IF (ph(j)/=-500.0_DP) THEN
            IF (ABS(ph(j))>250.0_DP) RETURN
            target(i,j)=10.0_DP**(-ph(j))
            CYCLE
          END IF
        END IF
        target(i,j)=ctot(i,j)
      END DO
    END DO
    CALL CaptureParsedLegacyConditions(guess,ctot,kind,phase,inputUnits,target,gaspp, &
         unsupported,work%Conditions,diagnostic,ierr)
    IF (ierr/=LegacyInputOK) RETURN
    ALLOCATE(CHARACTER(LEN=LEN(componentNames)) :: work%ComponentName(nc),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    ALLOCATE(CHARACTER(LEN=LEN(conditionNames)) :: work%ConditionName(nco),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    work%ComponentName=componentNames
    work%ConditionName=conditionNames
    CapturedMultiphaseInput=work
  END SUBROUTINE

  SUBROUTINE WriteMultiphaseReaderAudit(path,ierr)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    INTEGER :: u,i,j,ios,cs
    ierr=LegacyInputInvalid
    IF (.NOT.CapturedMultiphaseInput%Conditions%Ready) RETURN
    ierr=ReaderCaptureIO
    OPEN(NEWUNIT=u,FILE=path,STATUS='NEW',ACTION='WRITE',FORM='FORMATTED',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'condition_index'//tab//'condition'//tab//'component_index'//tab//'component'//tab// &
         'constraint_kind'//tab//'guess'//tab//'target'//tab//'constraint_phase'
    IF (ios==0) THEN
      ASSOCIATE(s=>CapturedMultiphaseInput)
        DO j=1,SIZE(s%Conditions%Guess,2)
          DO i=1,SIZE(s%Conditions%Guess,1)
            WRITE(u,'(I0,A,A,A,I0,A,A,A,I0,A,ES25.16E3,A,ES25.16E3,A,A)',IOSTAT=ios) &
                 j,tab,TRIM(s%ConditionName(j)),tab,i,tab,TRIM(s%ComponentName(i)),tab, &
                 s%Conditions%Kind(i,j),tab,s%Conditions%Guess(i,j),tab,s%Conditions%Total(i,j),tab, &
                 TRIM(s%Conditions%Phase(i,j))
            IF (ios/=0) EXIT
          END DO
          IF (ios/=0) EXIT
        END DO
      END ASSOCIATE
    END IF
    CLOSE(u,IOSTAT=cs)
    IF (ios==0 .AND. cs==0) ierr=LegacyInputOK
  END SUBROUTINE
  SUBROUTINE InitializeCapturedReaderChemistry(waterIndex,igamma,includeBdot,useKFit,useDHFit, &
       ulab,muaq,mugas,eqhom,eqgas,as1,wtaq,chg,azero,bdotParameter,dhConstant,dhFit, &
       gasNames,temperatureC,umin,nreactmin,mumin,alnk,diagnostic,ierr)
    ! Import the actual database in its original component basis. This
    ! is a chemical condition solve only, before grid/material mapping.
    ! No density, gas viscosity, capillary law, pressure datum, or
    ! saturation is fabricated for a physical flow/energy state.
    INTEGER(I4B), INTENT(IN) :: waterIndex,igamma,nreactmin(:)
    LOGICAL, INTENT(IN) :: includeBdot,useKFit,useDHFit
    CHARACTER(*), INTENT(IN) :: ulab(:),gasNames(:),umin(:)
    REAL(DP), INTENT(IN) :: muaq(:,:),mugas(:,:),eqhom(:),eqgas(:),as1(:,:),wtaq(:),chg(:),azero(:)
    REAL(DP), INTENT(IN) :: bdotParameter(:),dhConstant(3),dhFit(3,5),temperatureC(:),mumin(:,:,:),alnk(:)
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryData) :: basis
    TYPE(LegacyMineralEquilibria) :: minerals
    TYPE(MultiphaseConditionSeed) :: seed
    TYPE(InitialChemistryOptions) :: options
    TYPE(InitialChemistryDiagnostic) :: chemDiag
    TYPE(CellChemistryResult) :: c
    TYPE(CapturedChemicalSolution), ALLOCATABLE :: work(:)
    REAL(DP), ALLOCATABLE :: bdotLocal(:),unusedSaltWeight(:)
    INTEGER :: nc,ncond,j,ios
    INTEGER(I4B) :: status

    ierr=LegacyInputInvalid
    diagnostic%FailedStage='captured conditions or database dimensions'
    IF (.NOT.CapturedMultiphaseInput%Conditions%Ready) RETURN
    nc=SIZE(CapturedMultiphaseInput%Conditions%Guess,1)
    ncond=SIZE(CapturedMultiphaseInput%Conditions%Guess,2)
    IF (SIZE(temperatureC)/=ncond .OR. SIZE(ulab)/=nc+SIZE(muaq,1)) RETURN
    IF (SIZE(gasNames)/=SIZE(mugas,1) .OR. SIZE(bdotParameter)/=SIZE(ulab)) RETURN
    IF (ANY(ulab(:nc)/=CapturedMultiphaseInput%ComponentName)) RETURN
    ALLOCATE(bdotLocal(SIZE(ulab)),unusedSaltWeight(SIZE(ulab)),work(ncond),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    ! The database may not populate per-species Bdot if IncludeBdot
    ! is false. Never inspect that inactive array. Salt coordinates
    ! are deliberately unused for this no-density initialization.
    bdotLocal=0.0_DP
    IF (includeBdot) bdotLocal=bdotParameter
    unusedSaltWeight=0.0_DP
    diagnostic%FailedStage='import legacy thermochemical basis'
    CALL ImportLegacyThermochemistry(basis,waterIndex,igamma,includeBdot,useKFit,useDHFit, &
         ulab,muaq,mugas,eqhom,eqgas,as1,wtaq,chg,azero,bdotLocal,dhConstant,dhFit,unusedSaltWeight,ierr)
    IF (ierr/=LegacyInputOK) RETURN
    diagnostic%FailedStage='import legacy mineral equilibrium constants'
    CALL ImportLegacyMineralEquilibria(umin,nreactmin,mumin,alnk,as1,INT(SIZE(muaq,1),I4B), &
         INT(SIZE(mugas,1),I4B),useKFit,minerals,ierr)
    IF (ierr/=LegacyInputOK) RETURN

    ! Allow the initial local solve to handle large changes in log
    ! concentration while retaining the existing per-step damping.
    options%MaxIterations=120
    DO j=1,ncond
      ! These pressure/saturation arguments are internal seed-layout
      ! placeholders. The chemistry-only evaluator ignores both.
      CALL BuildLegacyConditionSeed(CapturedMultiphaseInput%Conditions,INT(j,I4B),basis,gasNames, &
           minerals,1.0E5_DP,1.0_DP,temperatureC(j),seed,diagnostic,ierr)
      IF (ierr/=LegacyInputOK) RETURN
      CALL InitializeChemicalCondition(basis,seed,options,c,chemDiag,status)
      IF (status/=InitChemistryOK) THEN
        diagnostic%Condition=j
        diagnostic%FailedStage=chemDiag%FailedStage
        diagnostic%KernelError=status
        WRITE(*,*) 'Condition chemical initialization: status=',status, &
             ' kernel=',chemDiag%KernelError,' iterations=',chemDiag%Iterations, &
             ' scaled residual=',chemDiag%ScaledResidual
        ierr=LegacyInputInvalid
        RETURN
      END IF
      IF (.NOT.c%ChemicalReady .OR. c%Ready) THEN
        ierr=LegacyInputInvalid
        diagnostic%Condition=j
        diagnostic%FailedStage='chemical-only result readiness'
        RETURN
      END IF
      work(j)%TemperatureK=seed%TemperatureK
      work(j)%IonicStrength=c%Closure%CalculatedIonicStrength
      work(j)%WaterActivity=c%Closure%CalculatedWaterActivity
      work(j)%NetCharge=DOT_PRODUCT(basis%Charge,c%SpeciesMolality)
      work(j)%Iterations=chemDiag%Iterations
      work(j)%ScaledResidual=chemDiag%ScaledResidual
      work(j)%LnPrimaryMolality=c%LnSpecies(:nc)
      work(j)%LnPrimaryActivity=c%LnPrimaryActivity
      work(j)%ComponentMolality=c%ComponentMolality
      work(j)%LnGasFugacity=c%LnEquilibriumFugacity
    END DO
    ! Publish only after every named condition has converged.
    CALL MOVE_ALLOC(work,CapturedMultiphaseInput%SolvedChemistry)
    CapturedMultiphaseInput%GasName=gasNames
    CapturedMultiphaseInput%ChemicalBasis=basis
    CapturedMultiphaseInput%MineralEquilibria=minerals
    CapturedMultiphaseInput%Spatial=CapturedSpatialChemistry()
    CapturedMultiphaseInput%Hydraulic=CapturedHydraulicMaterials()
    CapturedMultiphaseInput%InitialPhase=CapturedInitialPhaseState()
    CapturedMultiphaseInput%ChemistryReady=.TRUE.
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE InitializeCapturedReaderChemistry

  SUBROUTINE MapCapturedChemistryToGrid(dx,dy,dz,condition,lo,hi,fixed,diagnostic,ierr)
    ! Geometry is already converted to SI by StartTope. Regions are
    ! from read_het. Later regions override earlier ones, as in jinit.
    ! Do not multiply aqueous molalities by bulk volume or interpret
    ! equilibrium fugacity as gas inventory: those require phase closure.
    REAL(DP), INTENT(IN) :: dx(:),dy(:),dz(:,:,:)
    INTEGER(I4B), INTENT(IN) :: condition(:),lo(:,:),hi(:,:),fixed(:)
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CapturedSpatialChemistry) :: work
    INTEGER(I4B) :: n(3),nc,ncond,ncell,ix,iy,iz,id,j,k,ios
    REAL(DP) :: volume
    INTEGER(INT64) :: nwide

    ierr=LegacyInputInvalid
    diagnostic%FailedStage='spatial chemistry readiness'
    IF (.NOT.CapturedMultiphaseInput%ChemistryReady) RETURN
    diagnostic%FailedStage='Cartesian grid dimensions or widths'
    n=[SIZE(dx),SIZE(dy),SIZE(dz,3)]
    IF (ANY(n<1)) RETURN
    IF (SIZE(dz,1)/=n(1) .OR. SIZE(dz,2)/=n(2)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(dx)) .OR. .NOT.ALL(IEEE_IS_FINITE(dy)) .OR. &
         .NOT.ALL(IEEE_IS_FINITE(dz))) RETURN
    IF (ANY(dx<=0.0_DP) .OR. ANY(dy<=0.0_DP) .OR. ANY(dz<=0.0_DP)) RETURN
    DO iz=1,n(3)
      IF (ANY(ABS(dz(:,:,iz)-dz(1,1,iz))>1.0E-10_DP*dz(1,1,iz))) RETURN
    END DO
    nwide=INT(n(1),INT64)*INT(n(2),INT64)*INT(n(3),INT64)
    IF (nwide>INT(HUGE(ncell),INT64)) RETURN
    ncell=INT(nwide,I4B)
    nc=SIZE(CapturedMultiphaseInput%ComponentName)
    ncond=SIZE(CapturedMultiphaseInput%SolvedChemistry)
    diagnostic%FailedStage='initial condition region dimensions'
    IF (SIZE(condition)<1 .OR. SIZE(fixed)/=SIZE(condition)) RETURN
    IF (SIZE(lo,1)/=3 .OR. SIZE(hi,1)/=3 .OR. SIZE(lo,2)/=SIZE(condition) .OR. &
         SIZE(hi,2)/=SIZE(condition)) RETURN

    ALLOCATE(work%Dx(n(1)),work%Dy(n(2)),work%Dz(n(1),n(2),n(3)), &
         work%BulkVolumeM3(ncell),work%ConditionIndex(n(1),n(2),n(3)), &
         work%FixedCell(n(1),n(2),n(3)),work%LnPrimaryMolality(nc,ncell), &
         work%ComponentMolality(nc,ncell),work%ConditionTemperatureK(ncell),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      diagnostic%FailedStage='allocate spatial chemistry'
      RETURN
    END IF
    work%N=n
    work%Dx=dx
    work%Dy=dy
    work%Dz=dz
    work%ConditionIndex=0
    work%FixedCell=.FALSE.
    DO j=1,SIZE(condition)
      diagnostic%Condition=condition(j)
      diagnostic%CellXYZ=lo(:,j)
      diagnostic%FailedStage='invalid initial condition region'
      IF (condition(j)<1 .OR. condition(j)>ncond) RETURN
      IF (ANY(lo(:,j)<1) .OR. ANY(hi(:,j)>n) .OR. ANY(lo(:,j)>hi(:,j))) RETURN
      IF (fixed(j)<0 .OR. fixed(j)>1) RETURN
      work%ConditionIndex(lo(1,j):hi(1,j),lo(2,j):hi(2,j),lo(3,j):hi(3,j))=condition(j)
      work%FixedCell(lo(1,j):hi(1,j),lo(2,j):hi(2,j),lo(3,j):hi(3,j))=fixed(j)==1
    END DO

    DO iz=1,n(3)
      DO iy=1,n(2)
        DO ix=1,n(1)
          k=work%ConditionIndex(ix,iy,iz)
          diagnostic%CellXYZ=[ix,iy,iz]
          diagnostic%Condition=k
          diagnostic%FailedStage='unassigned initial condition in Cartesian grid'
          IF (k==0) RETURN
          id=ix+n(1)*((iy-1)+n(2)*(iz-1))
          volume=dx(ix)*dy(iy)*dz(ix,iy,iz)
          diagnostic%FailedStage='invalid bulk cell volume'
          IF (.NOT.IEEE_IS_FINITE(volume)) RETURN
          IF (volume<=0.0_DP) RETURN
          work%BulkVolumeM3(id)=volume
          ASSOCIATE(c=>CapturedMultiphaseInput%SolvedChemistry(k))
            work%LnPrimaryMolality(:,id)=c%LnPrimaryMolality
            work%ComponentMolality(:,id)=c%ComponentMolality
            work%ConditionTemperatureK(id)=c%TemperatureK
          END ASSOCIATE
        END DO
      END DO
    END DO
    ! Publish only after every region and every interior cell was validated.
    work%Ready=.TRUE.
    CALL MOVE_ALLOC(work%Dx,CapturedMultiphaseInput%Spatial%Dx)
    CALL MOVE_ALLOC(work%Dy,CapturedMultiphaseInput%Spatial%Dy)
    CALL MOVE_ALLOC(work%Dz,CapturedMultiphaseInput%Spatial%Dz)
    CALL MOVE_ALLOC(work%BulkVolumeM3,CapturedMultiphaseInput%Spatial%BulkVolumeM3)
    CALL MOVE_ALLOC(work%ConditionIndex,CapturedMultiphaseInput%Spatial%ConditionIndex)
    CALL MOVE_ALLOC(work%FixedCell,CapturedMultiphaseInput%Spatial%FixedCell)
    CALL MOVE_ALLOC(work%LnPrimaryMolality,CapturedMultiphaseInput%Spatial%LnPrimaryMolality)
    CALL MOVE_ALLOC(work%ComponentMolality,CapturedMultiphaseInput%Spatial%ComponentMolality)
    CALL MOVE_ALLOC(work%ConditionTemperatureK,CapturedMultiphaseInput%Spatial%ConditionTemperatureK)
    CapturedMultiphaseInput%Spatial%N=n
    CapturedMultiphaseInput%Spatial%Ready=.TRUE.
    CapturedMultiphaseInput%Hydraulic=CapturedHydraulicMaterials()
    CapturedMultiphaseInput%InitialPhase=CapturedInitialPhaseState()
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE MapCapturedChemistryToGrid

  SUBROUTINE ApplyCapturedMaterialZone(field,value,lo,hi,normalAxis,ierr)
    ! Use the existing parsed zone bounds. Permeability readers allow
    ! ghost indices 0:N+1 in the normal direction; capture interior
    ! values only. VGM zones (normalAxis=0) must be interior-only.
    REAL(DP), INTENT(INOUT) :: field(:,:,:)
    REAL(DP), INTENT(IN) :: value
    INTEGER(I4B), INTENT(IN) :: lo(3),hi(3),normalAxis
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B) :: lower(3),upper(3),n(3),a(3),b(3)
    ierr=LegacyInputInvalid
    n=SHAPE(field)
    IF (normalAxis<0 .OR. normalAxis>3) RETURN
    IF (.NOT.IEEE_IS_FINITE(value)) RETURN
    IF (value<0.0_DP) RETURN
    lower=1
    upper=n
    IF (normalAxis>0) THEN
      lower(normalAxis)=0
      upper(normalAxis)=n(normalAxis)+1
    END IF
    IF (ANY(lo<lower) .OR. ANY(hi>upper) .OR. ANY(hi<lo)) RETURN
    a=MAX(lo,1)
    b=MIN(hi,n)
    IF (ALL(a<=b)) field(a(1):b(1),a(2):b(2),a(3):b(3))=value
    ierr=LegacyInputOK
  END SUBROUTINE

  SUBROUTINE MapCapturedGridMaterials(porcond,kx,ky,kz,thetaS,thetaR,alphaRaw,nRaw, &
       thetaSIsPorosity,thetaRIsSaturation,psiIsHead,vgIsN,distanceScale,referenceDensity,diagnostic,ierr)
    ! Raw VGM values reflect the input keyword conventions, before the
    ! legacy StartTope normalization. Normalize exactly once. In head
    ! mode alpha is reciprocal input length; otherwise alpha is 1/Pa.
    ! The pressure-based capillary kernel uses the same reference water
    ! density as Legacy Richards, not current local solution density.
    REAL(DP), INTENT(IN) :: porcond(:),kx(:,:,:),ky(:,:,:),kz(:,:,:)
    REAL(DP), INTENT(IN) :: thetaS(:,:,:),thetaR(:,:,:),alphaRaw(:,:,:),nRaw(:,:,:)
    LOGICAL, INTENT(IN) :: thetaSIsPorosity,thetaRIsSaturation,psiIsHead,vgIsN
    REAL(DP), INTENT(IN) :: distanceScale,referenceDensity
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CapturedHydraulicMaterials) :: work
    INTEGER(I4B) :: nd(3),ix,iy,iz,id,k,ios,status
    REAL(DP) :: phi,ts,tr,alphaHead,vgn,poreVolume
    REAL(DP), PARAMETER :: grav=9.80665_DP

    ierr=LegacyInputInvalid
    diagnostic%FailedStage='spatial material readiness'
    IF (.NOT.CapturedMultiphaseInput%Spatial%Ready) RETURN
    nd=CapturedMultiphaseInput%Spatial%N
    diagnostic%FailedStage='spatial material dimensions'
    IF (SIZE(porcond)/=SIZE(CapturedMultiphaseInput%SolvedChemistry)) RETURN
    IF (ANY(SHAPE(kx)/=nd) .OR. ANY(SHAPE(ky)/=nd) .OR. ANY(SHAPE(kz)/=nd)) RETURN
    IF (ANY(SHAPE(thetaS)/=nd) .OR. ANY(SHAPE(thetaR)/=nd) .OR. &
         ANY(SHAPE(alphaRaw)/=nd) .OR. ANY(SHAPE(nRaw)/=nd)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([distanceScale,referenceDensity]))) RETURN
    IF (distanceScale<=0.0_DP .OR. referenceDensity<=0.0_DP) RETURN
    IF (.NOT.psiIsHead .AND. ABS(distanceScale-1.0_DP)>1.0E-5_DP) RETURN
    ALLOCATE(work%Porosity(nd(1),nd(2),nd(3)),work%Kx(nd(1),nd(2),nd(3)), &
         work%Ky(nd(1),nd(2),nd(3)),work%Kz(nd(1),nd(2),nd(3)), &
         work%ThetaSaturated(nd(1),nd(2),nd(3)),work%ThetaResidual(nd(1),nd(2),nd(3)), &
         work%AlphaPerMetre(nd(1),nd(2),nd(3)),work%PoreVolumeM3(nd(1),nd(2),nd(3)), &
         work%Capillary(nd(1),nd(2),nd(3)),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      diagnostic%FailedStage='allocate spatial hydraulic materials'
      RETURN
    END IF

    DO iz=1,nd(3)
      DO iy=1,nd(2)
        DO ix=1,nd(1)
          id=ix+nd(1)*((iy-1)+nd(2)*(iz-1))
          k=CapturedMultiphaseInput%Spatial%ConditionIndex(ix,iy,iz)
          diagnostic%CellXYZ=[ix,iy,iz]
          diagnostic%Condition=k
          diagnostic%FailedStage='cell porosity or intrinsic permeability'
          IF (k<1 .OR. k>SIZE(porcond)) RETURN
          phi=porcond(k)
          IF (.NOT.ALL(IEEE_IS_FINITE([phi,kx(ix,iy,iz),ky(ix,iy,iz),kz(ix,iy,iz)]))) RETURN
          IF (phi<=0.0_DP .OR. phi>1.0_DP) RETURN
          IF (MIN(kx(ix,iy,iz),ky(ix,iy,iz),kz(ix,iy,iz))<0.0_DP) RETURN
          diagnostic%FailedStage='cell VGM normalization'
          ts=phi
          IF (.NOT.thetaSIsPorosity) ts=thetaS(ix,iy,iz)
          tr=thetaR(ix,iy,iz)
          alphaHead=alphaRaw(ix,iy,iz)
          vgn=nRaw(ix,iy,iz)
          IF (.NOT.ALL(IEEE_IS_FINITE([ts,tr,alphaHead,vgn]))) RETURN
          IF (ts<=0.0_DP .OR. ts>1.0_DP .OR. tr<0.0_DP .OR. alphaHead<=0.0_DP) RETURN
          IF (thetaRIsSaturation) THEN
            IF (tr>=1.0_DP) RETURN
            tr=tr*ts
          END IF
          IF (.NOT.vgIsN) THEN
            IF (vgn<=0.0_DP .OR. vgn>=1.0_DP) RETURN
            vgn=1.0_DP/(1.0_DP-vgn)
          END IF
          IF (psiIsHead) THEN
            alphaHead=alphaHead*distanceScale
          ELSE
            alphaHead=alphaHead*referenceDensity*grav
          END IF
          diagnostic%FailedStage='convert VGM to capillary pressure units'
          CALL ConvertRichardsVGMParameters(tr,ts,phi,alphaHead,vgn,referenceDensity, &
               work%Capillary(ix,iy,iz),status)
          IF (status/=CapillaryOK) THEN
            diagnostic%KernelError=status
            RETURN
          END IF
          poreVolume=phi*CapturedMultiphaseInput%Spatial%BulkVolumeM3(id)
          diagnostic%FailedStage='cell pore volume'
          IF (.NOT.IEEE_IS_FINITE(poreVolume) .OR. poreVolume<=0.0_DP) RETURN
          work%Porosity(ix,iy,iz)=phi
          work%Kx(ix,iy,iz)=kx(ix,iy,iz)
          work%Ky(ix,iy,iz)=ky(ix,iy,iz)
          work%Kz(ix,iy,iz)=kz(ix,iy,iz)
          work%ThetaSaturated(ix,iy,iz)=ts
          work%ThetaResidual(ix,iy,iz)=tr
          work%AlphaPerMetre(ix,iy,iz)=alphaHead
          work%PoreVolumeM3(ix,iy,iz)=poreVolume
        END DO
      END DO
    END DO
    ! Publish atomically only after validation of every interior cell.
    CALL MOVE_ALLOC(work%Porosity,CapturedMultiphaseInput%Hydraulic%Porosity)
    CALL MOVE_ALLOC(work%Kx,CapturedMultiphaseInput%Hydraulic%Kx)
    CALL MOVE_ALLOC(work%Ky,CapturedMultiphaseInput%Hydraulic%Ky)
    CALL MOVE_ALLOC(work%Kz,CapturedMultiphaseInput%Hydraulic%Kz)
    CALL MOVE_ALLOC(work%ThetaSaturated,CapturedMultiphaseInput%Hydraulic%ThetaSaturated)
    CALL MOVE_ALLOC(work%ThetaResidual,CapturedMultiphaseInput%Hydraulic%ThetaResidual)
    CALL MOVE_ALLOC(work%AlphaPerMetre,CapturedMultiphaseInput%Hydraulic%AlphaPerMetre)
    CALL MOVE_ALLOC(work%PoreVolumeM3,CapturedMultiphaseInput%Hydraulic%PoreVolumeM3)
    CALL MOVE_ALLOC(work%Capillary,CapturedMultiphaseInput%Hydraulic%Capillary)
    CapturedMultiphaseInput%Hydraulic%Ready=.TRUE.
    CapturedMultiphaseInput%InitialPhase=CapturedInitialPhaseState()
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE MapCapturedGridMaterials

  SUBROUTINE WriteCapturedMaterialAudit(path,ierr)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    INTEGER :: u,ios,cs,ix,iy,iz,id
    ierr=LegacyInputInvalid
    IF (.NOT.CapturedMultiphaseInput%Hydraulic%Ready) RETURN
    ierr=ReaderCaptureIO
    OPEN(NEWUNIT=u,FILE=path,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'cell'//tab//'ix'//tab//'iy'//tab//'iz'//tab//'porosity'//tab// &
         'kx_m2'//tab//'ky_m2'//tab//'kz_m2'//tab//'theta_s'//tab//'theta_r'//tab// &
         'alpha_per_m'//tab//'alpha_per_Pa'//tab//'vg_n'//tab//'S_wr'//tab//'pore_volume_m3'
    ASSOCIATE(s=>CapturedMultiphaseInput%Spatial,h=>CapturedMultiphaseInput%Hydraulic)
      cells: DO iz=1,s%N(3)
        DO iy=1,s%N(2)
          DO ix=1,s%N(1)
            IF (ios/=0) EXIT cells
            id=ix+s%N(1)*((iy-1)+s%N(2)*(iz-1))
            ASSOCIATE(c=>h%Capillary(ix,iy,iz))
              WRITE(u,'(I0,3(A,I0),11(A,ES25.16E3))',IOSTAT=ios) id,tab,ix,tab,iy,tab,iz, &
                   tab,h%Porosity(ix,iy,iz),tab,h%Kx(ix,iy,iz),tab,h%Ky(ix,iy,iz),tab,h%Kz(ix,iy,iz), &
                   tab,h%ThetaSaturated(ix,iy,iz),tab,h%ThetaResidual(ix,iy,iz),tab,h%AlphaPerMetre(ix,iy,iz), &
                   tab,c%AlphaPerPa,tab,c%VanGenuchtenN,tab,c%ResidualLiquidSaturation,tab,h%PoreVolumeM3(ix,iy,iz)
            END ASSOCIATE
          END DO
        END DO
      END DO cells
    END ASSOCIATE
    CLOSE(u,IOSTAT=cs)
    IF (ios==0 .AND. cs==0) ierr=LegacyInputOK
  END SUBROUTINE WriteCapturedMaterialAudit

  SUBROUTINE WriteCapturedGridAudit(path,ierr)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    INTEGER :: u,ios,cs,ix,iy,iz,id,k,i
    ierr=LegacyInputInvalid
    IF (.NOT.CapturedMultiphaseInput%Spatial%Ready) RETURN
    ierr=ReaderCaptureIO
    OPEN(NEWUNIT=u,FILE=path,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'cell'//tab//'ix'//tab//'iy'//tab//'iz'//tab//'condition'//tab// &
         'fixed'//tab//'dx_m'//tab//'dy_m'//tab//'dz_m'//tab//'volume_m3'//tab//'condition_temperature_K'//tab// &
         'component'//tab//'ln_molality'//tab//'component_molality'
    ASSOCIATE(s=>CapturedMultiphaseInput,g=>CapturedMultiphaseInput%Spatial)
      cells: DO iz=1,g%N(3)
        DO iy=1,g%N(2)
          DO ix=1,g%N(1)
            id=ix+g%N(1)*((iy-1)+g%N(2)*(iz-1))
            k=g%ConditionIndex(ix,iy,iz)
            DO i=1,SIZE(s%ComponentName)
              IF (ios/=0) EXIT cells
              WRITE(u,'(4(I0,A),A,A,I0,5(A,ES25.16E3),A,A,2(A,ES25.16E3))',IOSTAT=ios) &
                   id,tab,ix,tab,iy,tab,iz,tab,TRIM(s%ConditionName(k)),tab, &
                   MERGE(1,0,g%FixedCell(ix,iy,iz)),tab,g%Dx(ix),tab,g%Dy(iy),tab,g%Dz(ix,iy,iz), &
                   tab,g%BulkVolumeM3(id),tab,g%ConditionTemperatureK(id),tab,TRIM(s%ComponentName(i)), &
                   tab,g%LnPrimaryMolality(i,id),tab,g%ComponentMolality(i,id)
            END DO
          END DO
        END DO
      END DO cells
    END ASSOCIATE
    CLOSE(u,IOSTAT=cs)
    IF (ios==0 .AND. cs==0) ierr=LegacyInputOK
  END SUBROUTINE WriteCapturedGridAudit

  SUBROUTINE WriteCapturedChemistryAudit(aqueousPath,gasPath,ierr)
    CHARACTER(*), INTENT(IN) :: aqueousPath,gasPath
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    INTEGER :: u,i,j,ios,cs
    ierr=LegacyInputInvalid
    IF (.NOT.CapturedMultiphaseInput%ChemistryReady) RETURN
    ierr=ReaderCaptureIO
    OPEN(NEWUNIT=u,FILE=aqueousPath,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'condition'//tab//'component'//tab//'temperature_K'//tab//'ln_molality'//tab// &
         'ln_activity'//tab//'component_molality'//tab//'ionic_strength'//tab//'water_activity'//tab// &
         'net_charge'//tab//'scaled_residual'//tab//'iterations'
    ASSOCIATE(s=>CapturedMultiphaseInput)
      DO j=1,SIZE(s%SolvedChemistry)
        IF (ios/=0) EXIT
        ASSOCIATE(c=>s%SolvedChemistry(j))
          DO i=1,SIZE(s%ComponentName)
            WRITE(u,'(A,A,A,8(A,ES25.16E3),A,I0)',IOSTAT=ios) TRIM(s%ConditionName(j)),tab, &
                 TRIM(s%ComponentName(i)),tab,c%TemperatureK,tab,c%LnPrimaryMolality(i), &
                 tab,c%LnPrimaryActivity(i),tab,c%ComponentMolality(i),tab,c%IonicStrength, &
                 tab,c%WaterActivity,tab,c%NetCharge,tab,c%ScaledResidual,tab,c%Iterations
            IF (ios/=0) EXIT
          END DO
        END ASSOCIATE
      END DO
    END ASSOCIATE
    CLOSE(u,IOSTAT=cs)
    IF (ios/=0 .OR. cs/=0) RETURN
    OPEN(NEWUNIT=u,FILE=gasPath,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
    IF (ios/=0) RETURN
    WRITE(u,'(A)',IOSTAT=ios) 'condition'//tab//'gas'//tab//'ln_fugacity_over_1bar'
    ASSOCIATE(s=>CapturedMultiphaseInput)
      DO j=1,SIZE(s%SolvedChemistry)
        IF (ios/=0) EXIT
        DO i=1,SIZE(s%GasName)
          WRITE(u,'(A,A,A,A,ES25.16E3)',IOSTAT=ios) TRIM(s%ConditionName(j)),tab, &
               TRIM(s%GasName(i)),tab,s%SolvedChemistry(j)%LnGasFugacity(i)
          IF (ios/=0) EXIT
        END DO
      END DO
    END ASSOCIATE
    CLOSE(u,IOSTAT=cs)
    IF (ios==0 .AND. cs==0) ierr=LegacyInputOK
  END SUBROUTINE WriteCapturedChemistryAudit

  SUBROUTINE ReadPhaseInitializationFile(path,names,gasNames,liquid,thermal,rock,gasCatalog, &
       gas_reference_temperature_K,molecular_liquid,molecular_gas,phaseSpec,cell_pressure_file,diagnostic,ierr, &
       gasEOSModel,pr_binary_interaction)
    ! Development-only explicit SI references. Never interpret a legacy
    ! Richards head as an absolute phase pressure or assume an ambient gas.
    CHARACTER(*), INTENT(IN) :: path,names(:),gasNames(:)
    TYPE(LiquidReferenceState), INTENT(OUT) :: liquid
    TYPE(LiquidThermalReference), INTENT(OUT) :: thermal
    TYPE(RockThermalReference), INTENT(OUT) :: rock
    TYPE(GasMaterialSpecies), INTENT(OUT) :: gasCatalog(:)
    REAL(DP), INTENT(OUT) :: gas_reference_temperature_K,molecular_liquid,molecular_gas
    TYPE(CapturedPhaseSpecification), INTENT(OUT) :: phaseSpec(:)
    CHARACTER(*), INTENT(OUT) :: cell_pressure_file
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B), INTENT(OUT) :: gasEOSModel
    REAL(DP), INTENT(OUT) :: pr_binary_interaction(:,:)
    CHARACTER(32) :: gas_eos
    TYPE(GasMaterialSpecies) :: gas
    CHARACTER(80) :: condition_name,mode
    REAL(DP) :: liquid_pressure_pa,gas_saturation
    LOGICAL :: seen(SIZE(names))
    INTEGER :: u,ios,cs,j,k,i,matches
    NAMELIST /multiphase_references/ gas_reference_temperature_K,liquid,thermal,rock, &
         molecular_liquid,molecular_gas,cell_pressure_file,gas_eos,pr_binary_interaction
    NAMELIST /gas_reference/ gas
    NAMELIST /condition_phase/ condition_name,mode,liquid_pressure_pa,gas_saturation

    ierr=ReaderCaptureIO
    diagnostic%FailedStage='open explicit multiphase initialization file'
    OPEN(NEWUNIT=u,FILE=path,STATUS='OLD',ACTION='READ',IOSTAT=ios)
    IF (ios/=0) RETURN
    ierr=LegacyInputInvalid
    ! Required properties use sentinels. Optional zero derivatives and
    ! consistent zero thermal reference energies retain their documented defaults.
    liquid=LiquidReferenceState()
    liquid%PressurePa=-1.0_DP
    liquid%TemperatureK=-1.0_DP
    liquid%MassDensity=-1.0_DP
    liquid%DynamicViscosity=-1.0_DP
    thermal=LiquidThermalReference()
    rock=RockThermalReference()
    rock%TemperatureK=-1.0_DP
    gas_reference_temperature_K=-1.0_DP
    molecular_liquid=-1.0_DP
    molecular_gas=-1.0_DP
    cell_pressure_file=''
    gas_eos='ideal'
    gasEOSModel=GasEOSIdeal
    pr_binary_interaction=0.0_DP
    diagnostic%FailedStage='read multiphase_references namelist'
    READ(u,NML=multiphase_references,IOSTAT=ios)
    IF (ios/=0) GOTO 900
    diagnostic%FailedStage='unknown gas_eos (expected ideal or peng-robinson)'
    SELECT CASE(TRIM(gas_eos))
    CASE('ideal')
      gasEOSModel=GasEOSIdeal
    CASE('peng-robinson')
      gasEOSModel=GasEOSPengRobinson
    CASE DEFAULT
      GOTO 900
    END SELECT
    diagnostic%FailedStage='explicit initialization references (salinity effects not yet imported)'
    IF (.NOT.ALL(IEEE_IS_FINITE([liquid%SaltMolality,liquid%DensityLogMolalitySlope, &
         liquid%ViscosityLogMolalitySlope,thermal%EnthalpyMolalitySlope]))) GOTO 900
    IF (ANY([liquid%SaltMolality,liquid%DensityLogMolalitySlope, &
         liquid%ViscosityLogMolalitySlope,thermal%EnthalpyMolalitySlope]/=0.0_DP)) GOTO 900
    DO j=1,SIZE(gasCatalog)
      diagnostic%Component=j
      diagnostic%FailedStage='read gas_reference namelist'
      gas=GasMaterialSpecies()
      READ(u,NML=gas_reference,IOSTAT=ios)
      IF (ios/=0) GOTO 900
      gasCatalog(j)=gas
    END DO
    diagnostic%Component=0
    ! Resolve by exact names rather than the order in the chemistry table.
    seen=.FALSE.
    DO j=1,SIZE(phaseSpec)
      diagnostic%Condition=j
      diagnostic%FailedStage='read condition_phase namelist'
      condition_name=''
      mode=''
      liquid_pressure_pa=-1.0_DP
      gas_saturation=-1.0_DP
      READ(u,NML=condition_phase,IOSTAT=ios)
      IF (ios/=0) GOTO 900
      diagnostic%FailedStage='unknown, duplicated or invalid condition_phase'
      matches=0
      k=0
      DO i=1,SIZE(names)
        IF (TRIM(names(i))==TRIM(condition_name)) THEN
          matches=matches+1
          k=i
        END IF
      END DO
      IF (matches/=1) GOTO 900
      IF (seen(k)) GOTO 900
      IF (.NOT.ALL(IEEE_IS_FINITE([liquid_pressure_pa,gas_saturation]))) GOTO 900
      IF (gas_saturation<0.0_DP .OR. gas_saturation>=1.0_DP) GOTO 900
      SELECT CASE(TRIM(mode))
      CASE('pressure')
        IF (liquid_pressure_pa<=0.0_DP) GOTO 900
        phaseSpec(k)%LiquidPressurePa=liquid_pressure_pa
      CASE('bubble')
        IF (gas_saturation<=0.0_DP .OR. liquid_pressure_pa/=-1.0_DP) GOTO 900
        phaseSpec(k)%FromBubble=.TRUE.
        ! Temporary trial pressure only. InitializeCellCondition solves
        ! the consistent absolute pressure before accepting the state.
        phaseSpec(k)%LiquidPressurePa=liquid%PressurePa
      CASE DEFAULT
        GOTO 900
      END SELECT
      phaseSpec(k)%GasSaturation=gas_saturation
      seen(k)=.TRUE.
    END DO
    IF (.NOT.ALL(seen)) GOTO 900
    ! BuildLegacyMaterialTemplates validates all the remaining properties,
    ! active gas names, and their uniqueness.
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
900 CLOSE(u,IOSTAT=cs)
    IF (ierr==LegacyInputOK .AND. cs/=0) THEN
      ierr=ReaderCaptureIO
      diagnostic%FailedStage='close multiphase initialization file'
    END IF
  END SUBROUTINE ReadPhaseInitializationFile

  ! Optional absolute liquid pressure initial field. The complete physical
  ! grid is required, with one record per cell and no ghost cells. Pressure
  ! entries are SI Pa; order is arbitrary. A supplied file is never ignored.
  ! The map changes seeds only, not boundary conditions or a reference EOS.
  SUBROUTINE ReadCellPressureField(path,nd,pressure,diagnostic,ierr)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER(I4B), INTENT(IN) :: nd(3)
    REAL(DP), ALLOCATABLE, INTENT(OUT) :: pressure(:,:,:)
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: u,ios,cs,ix,iy,iz
    REAL(DP) :: pw
    CHARACTER(512) :: line
    ierr=LegacyInputInvalid
    diagnostic%FailedStage='allocate initial cell pressure field'
    IF (ANY(nd<1)) RETURN
    ALLOCATE(pressure(nd(1),nd(2),nd(3)),STAT=ios)
    IF (ios/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    pressure=0.0_DP
    ierr=ReaderCaptureIO
    diagnostic%FailedStage='open initial cell pressure field'
    OPEN(NEWUNIT=u,FILE=path,STATUS='OLD',ACTION='READ',FORM='FORMATTED',IOSTAT=ios)
    IF (ios/=0) RETURN
    ierr=LegacyInputInvalid
    diagnostic%FailedStage='initial cell pressure header: ix iy iz pressure_Pa'
    READ(u,'(A)',IOSTAT=ios) line
    IF (ios/=0) GOTO 900
    IF (TRIM(ADJUSTL(line))/='ix iy iz pressure_Pa') GOTO 900
    DO
      diagnostic%FailedStage='read initial cell pressure row'
      diagnostic%CellXYZ=0
      READ(u,'(A)',IOSTAT=ios) line
      IF (ios==IOSTAT_END) EXIT
      IF (ios/=0) GOTO 900
      IF (LEN_TRIM(line)==0) CYCLE
      ix=0
      iy=0
      iz=0
      pw=0.0_DP
      READ(line,*,IOSTAT=ios) ix,iy,iz,pw
      IF (ios/=0) GOTO 900
      diagnostic%CellXYZ=[ix,iy,iz]
      diagnostic%FailedStage='initial cell pressure coordinates outside grid'
      IF (ANY([ix,iy,iz]<1) .OR. ANY([ix,iy,iz]>nd)) GOTO 900
      diagnostic%FailedStage='duplicate initial cell pressure'
      IF (pressure(ix,iy,iz)>0.0_DP) GOTO 900
      diagnostic%FailedStage='nonfinite or nonpositive initial liquid pressure'
      IF (.NOT.IEEE_IS_FINITE(pw)) GOTO 900
      IF (pw<=0.0_DP) GOTO 900
      pressure(ix,iy,iz)=pw
    END DO
    diagnostic%FailedStage='missing initial cell pressure'
    IF (ANY(pressure<=0.0_DP)) THEN
      diagnostic%CellXYZ=MINLOC(pressure)
      GOTO 900
    END IF
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
900 CLOSE(u,IOSTAT=cs)
    IF (ierr==LegacyInputOK .AND. cs/=0) THEN
      ierr=ReaderCaptureIO
      diagnostic%FailedStage='close initial cell pressure field'
    END IF
  END SUBROUTINE ReadCellPressureField

  SUBROUTINE InitializeCapturedPhaseStateFromFile(path,referenceDensity,diagnostic,ierr)
    CHARACTER(*), INTENT(IN) :: path
    REAL(DP), INTENT(IN) :: referenceDensity
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CapturedInitialPhaseState) :: work
    TYPE(CapturedPhaseSpecification), ALLOCATABLE :: spec(:)
    TYPE(GasMaterialSpecies), ALLOCATABLE :: catalog(:)
    TYPE(MultiphaseMaterialSpec) :: materialSpec(1)
    TYPE(MultiphaseMaterialDiagnostic) :: materialDiag
    TYPE(LiquidReferenceState) :: liquid
    TYPE(LiquidThermalReference) :: thermal
    TYPE(RockThermalReference) :: rock
    TYPE(CellChemistryData), ALLOCATABLE :: materials(:)
    TYPE(CellChemistryData) :: a
    TYPE(CellChemistryResult) :: c
    TYPE(MultiphaseConditionSeed) :: seed
    TYPE(InitialChemistryOptions) :: options
    TYPE(InitialChemistryDiagnostic) :: initDiag
    INTEGER(I4B) :: nc,ng,nco,ncell,nd(3),ix,iy,iz,id,k,status,ios
    REAL(DP) :: tg,dmLiquid,dmGas,lnBubble
    INTEGER(I4B) :: gasEOSModel
    REAL(DP), ALLOCATABLE :: pr_binary_interaction(:,:)
    REAL(DP), ALLOCATABLE :: cellPressure(:,:,:)
    CHARACTER(1024) :: cell_pressure_file

    ierr=LegacyInputInvalid
    diagnostic%FailedStage='chemistry and hydraulic materials must be mapped before phase initialization'
    IF (.NOT.CapturedMultiphaseInput%ChemistryReady) RETURN
    IF (.NOT.CapturedMultiphaseInput%Spatial%Ready) RETURN
    IF (.NOT.CapturedMultiphaseInput%Hydraulic%Ready) RETURN
    ASSOCIATE(s=>CapturedMultiphaseInput,g=>CapturedMultiphaseInput%Spatial,h=>CapturedMultiphaseInput%Hydraulic)
      nc=SIZE(s%ComponentName)
      ng=SIZE(s%GasName)
      nco=SIZE(s%ConditionName)
      nd=g%N
      ncell=SIZE(g%BulkVolumeM3)
      ALLOCATE(spec(nco),catalog(ng),pr_binary_interaction(ng,ng),STAT=ios)
      IF (ios/=0) THEN
        ierr=LegacyInputAllocation
        RETURN
      END IF
      CALL ReadPhaseInitializationFile(path,s%ConditionName,s%GasName,liquid,thermal,rock,catalog, &
           tg,dmLiquid,dmGas,spec,cell_pressure_file,diagnostic,ierr,gasEOSModel,pr_binary_interaction)
      IF (ierr/=LegacyInputOK) RETURN
      IF (LEN_TRIM(cell_pressure_file)>0) THEN
        CALL ReadCellPressureField(TRIM(cell_pressure_file),nd,cellPressure,diagnostic,ierr)
        IF (ierr/=LegacyInputOK) RETURN
      END IF
      ! One physical-property/chemistry reference, not one copy per cell.
      ! Actual porosity, capillary model and intrinsic permeability are
      ! overridden for each cell below. No averaging of material zones.
      materialSpec(1)%ReferencePorosity=h%Porosity(1,1,1)
      materialSpec(1)%ReferenceNormalK=h%Kx(1,1,1)
      materialSpec(1)%UseNormalizedRichards=.FALSE.
      materialSpec(1)%PressureCapillary=h%Capillary(1,1,1)
      materialSpec(1)%RockThermal=rock
      materialSpec(1)%MolecularLiquid=dmLiquid
      materialSpec(1)%MolecularGas=dmGas
      CALL BuildLegacyMaterialTemplates(s%ChemicalBasis,s%GasName,catalog,tg,liquid,thermal, &
           referenceDensity,materialSpec,materials,materialDiag,status,gasEOSModel,pr_binary_interaction)
      ierr=LegacyInputInvalid
      IF (status/=MaterialOK) THEN
        diagnostic%FailedStage=materialDiag%FailedStage
        diagnostic%Component=materialDiag%Gas
        diagnostic%KernelError=materialDiag%KernelError
        RETURN
      END IF
      work%Reference=materials(1)
      IF (gasEOSModel==GasEOSPengRobinson) THEN
        WRITE(*,*) 'MULTIPHASE PENG-ROBINSON GAS EOS ENABLED'
        WRITE(*,*) 'PR: bulk gas enthalpy/density; existing viscosity and molecular diffusion correlations'
      END IF
      IF (work%Reference%IAPWSWaterGas>0) THEN
        ! The earlier condition solve precedes knowledge of local Pw.
        ! Water constrained by a gas fugacity would require re-solving
        ! that condition at physical pressure. Refuse that combination.
        diagnostic%FailedStage='IAPWS95: H2O(g)-constrained CONDITION not supported'
        IF (ANY(s%Conditions%Kind==LegacyGas .AND. s%Conditions%Phase=='H2O(g)')) RETURN
        WRITE(*,*) 'MULTIPHASE IAPWS95 PRESSURE-DEPENDENT WATER VAPOR ENABLED'
      END IF
      ALLOCATE(work%Seed(nco),STAT=ios)
      IF (ios/=0) THEN
        ierr=LegacyInputAllocation
        RETURN
      END IF
      DO k=1,nco
        ASSOCIATE(sd=>work%Seed(k),chem=>s%SolvedChemistry(k))
          sd%LnPrimaryMolality=chem%LnPrimaryMolality
          sd%TemperatureK=chem%TemperatureK
          sd%IonicStrengthGuess=chem%IonicStrength
          sd%WaterActivityGuess=chem%WaterActivity
          sd%LiquidPressurePa=spec(k)%LiquidPressurePa
          sd%GasSaturation=spec(k)%GasSaturation
          sd%PressureFromBubble=spec(k)%FromBubble
        END ASSOCIATE
      END DO
      a=work%Reference
      ALLOCATE(work%X(nc+4,ncell),work%Cell(ncell),work%MobileInventory(nc,ncell), &
           work%LiquidComponent(nc,ncell),work%GasComponent(nc,ncell), &
           work%GasY(ng,ncell),work%GasSpeciesMolM3(ng,ncell),work%GasFugacityPa(ng,ncell),STAT=ios)
      IF (ios/=0) THEN
        ierr=LegacyInputAllocation
        RETURN
      END IF
      id=0
      DO iz=1,nd(3)
        DO iy=1,nd(2)
          DO ix=1,nd(1)
            id=id+1
            k=g%ConditionIndex(ix,iy,iz)
            diagnostic%CellXYZ=[ix,iy,iz]
            diagnostic%Condition=k
            a%Porosity=h%Porosity(ix,iy,iz)
            a%NormalPermeability=h%Kx(ix,iy,iz)
            a%Capillary=h%Capillary(ix,iy,iz)
            seed=work%Seed(k)
            IF (ALLOCATED(cellPressure)) THEN
              ! This first explicit map option targets fully saturated
              ! pressure-mode interior cells, not bubble-mode or fixed cells.
              ! Keep per-condition seeds for boundaries/reservoirs intact.
              diagnostic%FailedStage='cell pressure map requires nonfixed saturated pressure-mode cells'
              IF (seed%PressureFromBubble .OR. seed%GasSaturation/=0.0_DP .OR. g%FixedCell(ix,iy,iz)) RETURN
              seed%LiquidPressurePa=cellPressure(ix,iy,iz)
            END IF
            seed%LnPrimaryMolality=g%LnPrimaryMolality(:,id)
            seed%TemperatureK=g%ConditionTemperatureK(id)
            work%X(:,id)=0.0_DP
            CALL InitializeCellCondition(a,seed,options,work%X(:,id),initDiag,status)
            IF (status/=InitChemistryOK) THEN
              diagnostic%FailedStage=initDiag%FailedStage
              diagnostic%KernelError=status
              RETURN
            END IF
            CALL EvaluateCellChemistry(a,work%X(:,id),c,status)
            IF (status/=CellChemistryOK) THEN
              diagnostic%FailedStage=c%FailedKernel
              diagnostic%KernelError=c%KernelError
              RETURN
            END IF
            IF (.NOT.c%Ready) RETURN
            diagnostic%FailedStage='initial mobile inventory and energy'
            lnBubble=LOG(GasFugacityReferencePa)+c%Phase%LnBubblePressureRatio
            IF (lnBubble<=LOG(TINY(1.0_DP)) .OR. lnBubble>=LOG(HUGE(1.0_DP))) RETURN
            IF (.NOT.ALL(IEEE_IS_FINITE(c%MobileInventory)) .OR. .NOT.IEEE_IS_FINITE(c%EnergyDensity)) RETURN
            ASSOCIATE(p=>work%Cell(id))
              p%PwPa=c%Flow%Liquid%PressureAbsPa
              p%PgPa=c%Flow%Gas%PressureAbsPa
              p%PcPa=c%CapillaryPressurePa
              p%PbubblePa=EXP(lnBubble)
              p%LogPressureGap=c%Phase%LogPressureGap
              p%Sg=c%Flow%GasSaturation
              p%TemperatureK=seed%TemperatureK
              p%WaterBasis=c%Flow%WaterBasis
              p%RhoL=c%Flow%Liquid%Fluid%MassDensity
              p%RhoG=c%Flow%Gas%Fluid%MassDensity
              p%Krw=c%Flow%Liquid%RelativePermeability
              p%Krg=c%Flow%Gas%RelativePermeability
              p%EnergyDensity=c%EnergyDensity
              p%ULiquid=c%Energy%Liquid%InternalEnergyDensity
              p%UGas=c%Energy%Gas%InternalEnergyDensity
              p%USolid=c%Energy%Solid%InternalEnergyDensity
              p%HasGas=c%Phase%HasGas
            END ASSOCIATE
            work%MobileInventory(:,id)=c%MobileInventory
            work%LiquidComponent(:,id)=c%Flow%LiquidComponent
            work%GasComponent(:,id)=c%Flow%GasComponent
            work%GasY(:,id)=c%Flow%GasMoleFraction
            work%GasSpeciesMolM3(:,id)=c%GasSpeciesMolM3
            work%GasFugacityPa(:,id)=c%EOSFugacityPa
          END DO
        END DO
      END DO
    END ASSOCIATE
    ! Publish only after all cells pass. Reference properties retain the
    ! selected ideal-gas model. No solid inventory or reaction is advanced.
    work%Ready=.TRUE.
    CapturedMultiphaseInput%InitialPhase=work
    IF (ALLOCATED(cellPressure)) THEN
      WRITE(*,'(A,1X,I0,A,2(1X,ES16.8))') 'MULTIPHASE INITIAL CELL PRESSURE MAP COMPLETE:', &
           SIZE(cellPressure),' cells; min/max Pa:',MINVAL(cellPressure),MAXVAL(cellPressure)
    END IF
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE InitializeCapturedPhaseStateFromFile

  SUBROUTINE WriteCapturedPhaseAudits(phasePath,inventoryPath,gasPath,ierr)
    CHARACTER(*), INTENT(IN) :: phasePath,inventoryPath,gasPath
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER, PARAMETER :: tab=ACHAR(9)
    INTEGER :: u,ios,cs,ix,iy,iz,id,k,i,nd(3)
    REAL(DP) :: phi,v
    ierr=LegacyInputInvalid
    IF (.NOT.CapturedMultiphaseInput%InitialPhase%Ready) RETURN
    ierr=ReaderCaptureIO
    ASSOCIATE(s=>CapturedMultiphaseInput,g=>CapturedMultiphaseInput%Spatial, &
              h=>CapturedMultiphaseInput%Hydraulic,w=>CapturedMultiphaseInput%InitialPhase)
      nd=g%N
      OPEN(NEWUNIT=u,FILE=phasePath,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
      IF (ios/=0) RETURN
      WRITE(u,'(A)',IOSTAT=ios) 'cell'//tab//'condition'//tab//'has_gas'//tab// &
           'pw_Pa'//tab//'pg_Pa'//tab//'pc_Pa'//tab//'pbubble_Pa'//tab//'log_pressure_gap'//tab// &
           'sg'//tab//'temperature_K'//tab//'water_kg_m3_liquid'//tab//'rho_l'//tab//'rho_g'//tab// &
           'krw'//tab//'krg'//tab//'energy_J_m3_bulk'//tab//'u_liquid'//tab//'u_gas'//tab//'u_solid'
      IF (ios==0) THEN
        DO id=1,SIZE(w%Cell)
          ix=MOD(id-1,nd(1))+1
          iy=MOD((id-1)/nd(1),nd(2))+1
          iz=(id-1)/(nd(1)*nd(2))+1
          k=g%ConditionIndex(ix,iy,iz)
          ASSOCIATE(p=>w%Cell(id))
            WRITE(u,'(I0,A,A,A,I0,16(A,ES25.16E3))',IOSTAT=ios) id,tab,TRIM(s%ConditionName(k)),tab, &
                 MERGE(1,0,p%HasGas),tab,p%PwPa,tab,p%PgPa,tab,p%PcPa,tab,p%PbubblePa,tab,p%LogPressureGap, &
                 tab,p%Sg,tab,p%TemperatureK,tab,p%WaterBasis,tab,p%RhoL,tab,p%RhoG,tab,p%Krw,tab,p%Krg,tab,p%EnergyDensity, &
                 tab,p%ULiquid,tab,p%UGas,tab,p%USolid
          END ASSOCIATE
          IF (ios/=0) EXIT
        END DO
      END IF
      CLOSE(u,IOSTAT=cs)
      IF (ios/=0 .OR. cs/=0) RETURN

      OPEN(NEWUNIT=u,FILE=inventoryPath,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
      IF (ios/=0) RETURN
      WRITE(u,'(A)',IOSTAT=ios) 'cell'//tab//'component'//tab//'liquid_mol_m3_phase'//tab// &
           'gas_mol_m3_phase'//tab//'mobile_mol_m3_bulk'//tab//'mobile_mol_cell'
      IF (ios==0) THEN
        DO id=1,SIZE(w%Cell)
          v=g%BulkVolumeM3(id)
          DO i=1,SIZE(s%ComponentName)
            WRITE(u,'(I0,A,A,4(A,ES25.16E3))',IOSTAT=ios) id,tab,TRIM(s%ComponentName(i)), &
                 tab,w%LiquidComponent(i,id),tab,w%GasComponent(i,id),tab,w%MobileInventory(i,id), &
                 tab,v*w%MobileInventory(i,id)
            IF (ios/=0) EXIT
          END DO
          IF (ios/=0) EXIT
        END DO
      END IF
      CLOSE(u,IOSTAT=cs)
      IF (ios/=0 .OR. cs/=0) RETURN

      OPEN(NEWUNIT=u,FILE=gasPath,STATUS='NEW',ACTION='WRITE',IOSTAT=ios)
      IF (ios/=0) RETURN
      WRITE(u,'(A)',IOSTAT=ios) 'cell'//tab//'gas'//tab//'mole_fraction'//tab//'mol_m3_gas'//tab// &
           'fugacity_Pa'//tab//'mol_m3_bulk'
      IF (ios==0) THEN
        DO id=1,SIZE(w%Cell)
          ix=MOD(id-1,nd(1))+1
          iy=MOD((id-1)/nd(1),nd(2))+1
          iz=(id-1)/(nd(1)*nd(2))+1
          phi=h%Porosity(ix,iy,iz)
          DO i=1,SIZE(s%GasName)
            WRITE(u,'(I0,A,A,4(A,ES25.16E3))',IOSTAT=ios) id,tab,TRIM(s%GasName(i)), &
                 tab,w%GasY(i,id),tab,w%GasSpeciesMolM3(i,id),tab,w%GasFugacityPa(i,id), &
                 tab,phi*w%Cell(id)%Sg*w%GasSpeciesMolM3(i,id)
            IF (ios/=0) EXIT
          END DO
          IF (ios/=0) EXIT
        END DO
      END IF
      CLOSE(u,IOSTAT=cs)
      IF (ios/=0 .OR. cs/=0) RETURN
    END ASSOCIATE
    ierr=LegacyInputOK
  END SUBROUTINE WriteCapturedPhaseAudits

END MODULE MultiphaseReaderCapture
