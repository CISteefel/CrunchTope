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

MODULE MultiphaseLegacyInput
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData
  USE MultiphaseThermochemistry, ONLY: SelectActivityModel,EvaluateEquilibriumConstants, &
       EquilibriumMineral,ThermochemistryOK
  USE InitializeMultiphaseChemistry
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Explicit data bridge for StartTope, with no dependence on legacy globals.
  ! Capture normalized CONDITION records before the old speciation or
  ! deallocation of guess, ctot, itype and ncon. Do not import scond,
  ! spcondgas10, gamtmp or legacy density conversions as accepted state.
  ! Database arrays are on the original component basis, never elemental.
  ! This first bridge supports aqueous/mineral/gas constraints, not
  ! exchange, surface complexation, isotopes, Duan or SaltCreep corrections.
  ! The caller must reject those modes before invoking the new pathway.
  ! Material, gas transport/thermal property, face and boundary mappings
  ! are separate: this module does NOT invent missing physical properties.
  ! Fixed grid pressure is supplied as ABSOLUTE LIQUID pressure in Pa,
  ! never inferred from a legacy head, gauge pressure or PressureCond.

  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyInputOK=0,LegacyInputInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyInputUnsupported=2,LegacyInputMissingPhase=3
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyInputNumeric=4,LegacyInputAllocation=5

  ! Legacy itype codes confirmed against equilib_co2.
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyTotal=1,LegacyCharge=2,LegacyMineral=3
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyGas=4,LegacyActivity=7,LegacyFreeSpecies=8

  TYPE, PUBLIC :: LegacyConditionTable
    LOGICAL :: Ready=.FALSE.
    ! Total holds the prescribed value for total, gas, activity and free species rows.
    ! Guess is independent and is used only to seed Newton.
    REAL(DP), ALLOCATABLE :: Guess(:,:),Total(:,:)
    INTEGER(I4B), ALLOCATABLE :: Kind(:,:)
    CHARACTER(:), ALLOCATABLE :: Phase(:,:)
  END TYPE

  TYPE, PUBLIC :: LegacyMineralEquilibria
    LOGICAL :: Ready=.FALSE.,UseTemperatureFit=.FALSE.
    CHARACTER(:), ALLOCATABLE :: Name(:)
    LOGICAL, ALLOCATABLE :: Available(:)
    REAL(DP), ALLOCATABLE :: Stoich(:,:),Log10K(:),Fit(:,:)
  END TYPE

  TYPE, PUBLIC :: LegacyInputDiagnostic
    CHARACTER(100) :: FailedStage=''
    INTEGER(I4B) :: Condition=0,Component=0,CellXYZ(3)=0,KernelError=0
  END TYPE

  PUBLIC :: ImportLegacyThermochemistry,CaptureLegacyConditions
  PUBLIC :: CaptureParsedLegacyConditions,ImportLegacyGasMolecularWeights
  PUBLIC :: ImportLegacyMineralEquilibria,BuildLegacyConditionSeed,MapLegacyCellSeeds

CONTAINS

  PURE LOGICAL FUNCTION WaterLabel(name) RESULT(isWater)
    CHARACTER(*), INTENT(IN) :: name
    CHARACTER(3) :: p
    INTEGER :: j,k
    p=name
    DO j=1,3
      k=IACHAR(p(j:j))
      IF (k>=IACHAR('a') .AND. k<=IACHAR('z')) p(j:j)=ACHAR(k-32)
    END DO
    isWater=(p=='H2O' .OR. p=='HHO')
  END FUNCTION

  SUBROUTINE ImportLegacyThermochemistry(a,waterIndex,igamma,includeBdot,useKFit,useDHFit, &
       ulab,muaq,mugas,eqhom,eqgas,as1,wtaq,chg,azero,bdotParameter,dhConstant,dhFit,saltWeight,ierr)
    ! Pass active slices, not capacity-sized arrays.
    ! muaq(nspec,ncomp), mugas(ngas,ncomp), as1 rows = aqueous then gas
    ! then remaining DB reaction rows. Raw log10 K, NOT signed keq arrays.
    ! DHFit(1,:) = adhcoeff, (2,:) = bdhcoeff, (3,:) = bdtcoeff.
    ! SaltWeight is explicitly provided for the selected property model;
    ! it is not an inferred sum of signed component concentrations.
    ! Gas MW, viscosity, enthalpy, Cp, conductivity remain caller data.
    TYPE(CellChemistryData), INTENT(INOUT) :: a
    INTEGER(I4B), INTENT(IN) :: waterIndex,igamma
    LOGICAL, INTENT(IN) :: includeBdot,useKFit,useDHFit
    CHARACTER(*), INTENT(IN) :: ulab(:)
    REAL(DP), INTENT(IN) :: muaq(:,:),mugas(:,:),eqhom(:),eqgas(:),as1(:,:)
    REAL(DP), INTENT(IN) :: wtaq(:),chg(:),azero(:),bdotParameter(:),dhConstant(3),dhFit(3,5),saltWeight(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ns,ng,n,j
    LOGICAL, ALLOCATABLE :: mask(:)
    TYPE(CellChemistryData) :: work
    ierr=LegacyInputInvalid
    nc=SIZE(muaq,2)
    ns=SIZE(muaq,1)
    ng=SIZE(mugas,1)
    n=nc+ns
    IF (nc<1 .OR. ng<1 .OR. SIZE(mugas,2)/=nc) RETURN
    IF (waterIndex<1 .OR. waterIndex>nc) RETURN
    IF (SIZE(ulab)/=n .OR. SIZE(wtaq)/=n .OR. SIZE(chg)/=n .OR. SIZE(azero)/=n .OR. &
        SIZE(bdotParameter)/=n .OR. SIZE(saltWeight)/=n) RETURN
    IF (SIZE(eqhom)/=ns .OR. SIZE(eqgas)/=ng) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(muaq)) .OR. .NOT.ALL(IEEE_IS_FINITE(mugas))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(wtaq)) .OR. .NOT.ALL(IEEE_IS_FINITE(chg)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(azero)) .OR. .NOT.ALL(IEEE_IS_FINITE(bdotParameter)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(saltWeight))) RETURN
    IF (ANY(wtaq<0.0_DP) .OR. wtaq(waterIndex)<=0.0_DP .OR. ANY(azero<0.0_DP) .OR. &
        ANY(saltWeight<0.0_DP) .OR. saltWeight(waterIndex)/=0.0_DP .OR. chg(waterIndex)/=0.0_DP) RETURN
    IF (useKFit) THEN
      IF (SIZE(as1,1)<ns+ng .OR. SIZE(as1,2)/=5) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(as1(:ns+ng,:)))) RETURN
    ELSE
      IF (.NOT.ALL(IEEE_IS_FINITE(eqhom)) .OR. .NOT.ALL(IEEE_IS_FINITE(eqgas))) RETURN
    END IF
    IF (useDHFit) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(dhFit))) RETURN
    ELSE
      IF (.NOT.ALL(IEEE_IS_FINITE(dhConstant))) RETURN
      IF (ANY(dhConstant(:2)<0.0_DP)) RETURN
    END IF
    ALLOCATE(mask(n))
    DO j=1,n
      mask(j)=.NOT.WaterLabel(ulab(j))
    END DO
    ! Exactly one solvent on this pathway. Isotopic water/HHO in an
    ! additional slot needs a separate basis and must not be discarded.
    IF (mask(waterIndex)) RETURN
    IF (COUNT(.NOT.mask)/=1) THEN
      ierr=LegacyInputUnsupported
      RETURN
    END IF
    IF (TRIM(ulab(waterIndex))/='H2O' .AND. TRIM(ulab(waterIndex))/='h2o') THEN
      ierr=LegacyInputUnsupported
      RETURN
    END IF
    work=a
    work%WaterIndex=waterIndex
    work%ActivityModel=SelectActivityModel(igamma,includeBdot,waterIndex,azero)
    work%UseEquilibriumFit=useKFit
    work%UseDHFit=useDHFit
    work%AqStoich=muaq
    work%GasStoich=mugas
    ! Keep inactive raw fields harmless; don't read undefined fit/raw
    ! storage from a database that does not use that alternative.
    IF (ALLOCATED(work%AqLog10K)) DEALLOCATE(work%AqLog10K)
    IF (ALLOCATED(work%GasLog10K)) DEALLOCATE(work%GasLog10K)
    IF (ALLOCATED(work%AqFit)) DEALLOCATE(work%AqFit)
    IF (ALLOCATED(work%GasFit)) DEALLOCATE(work%GasFit)
    ALLOCATE(work%AqLog10K(ns),work%GasLog10K(ng),work%AqFit(ns,5),work%GasFit(ng,5))
    work%AqLog10K=0.0_DP
    work%GasLog10K=0.0_DP
    work%AqFit=0.0_DP
    work%GasFit=0.0_DP
    IF (useKFit) THEN
      work%AqFit=as1(:ns,:)
      work%GasFit=as1(ns+1:ns+ng,:)
    ELSE
      work%AqLog10K=eqhom
      work%GasLog10K=eqgas
    END IF
    work%DHConstant=0.0_DP
    work%DHFit=0.0_DP
    IF (useDHFit) THEN
      work%DHFit=dhFit
    ELSE
      work%DHConstant=dhConstant
    END IF
    work%SpeciesWeight=wtaq
    work%Charge=chg
    work%IonSize=azero
    work%SpeciesBdot=bdotParameter
    work%SaltWeight=saltWeight
    work%WaterSoluteMask=mask
    ! Preserve explicit WaterActivityCoefficient: the legacy transport
    ! residual uses its own water closure even if igamma is zero.
    a=work
    ierr=LegacyInputOK
  END SUBROUTINE ImportLegacyThermochemistry

  SUBROUTINE ImportLegacyGasMolecularWeights(a,weightsGmol,ierr)
    ! Active slice in namg/database component order, with no formula list.
    TYPE(CellChemistryData), INTENT(INOUT) :: a
    REAL(DP), INTENT(IN) :: weightsGmol(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=LegacyInputInvalid
    IF (.NOT.ALLOCATED(a%GasStoich)) RETURN
    IF (SIZE(weightsGmol)/=SIZE(a%GasStoich,1) .OR. SIZE(weightsGmol)<1) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(weightsGmol))) RETURN
    IF (ANY(weightsGmol<=0.0_DP)) RETURN
    a%GasMW=1.0E-3_DP*weightsGmol
    ierr=LegacyInputOK
  END SUBROUTINE ImportLegacyGasMolecularWeights

  SUBROUTINE CaptureParsedLegacyConditions(guess,ctot,itype,ncon,inputUnits,fixedTarget,gaspp, &
       unsupportedChemistry,table,diagnostic,ierr)
    ! Entry point for actual StartTope data immediately after find_condition.
    ! Require original mol/kg input until the other unit paths are audited.
    ! Do not infer original units from unitsflag after molarity conversion.
    ! Read gaspp directly and retain prescribed values independently of guess.
    REAL(DP), INTENT(IN) :: guess(:,:),ctot(:,:),fixedTarget(:,:),gaspp(:,:)
    INTEGER(I4B), INTENT(IN) :: itype(:,:),inputUnits(:)
    CHARACTER(*), INTENT(IN) :: ncon(:,:)
    LOGICAL, INTENT(IN) :: unsupportedChemistry
    TYPE(LegacyConditionTable), INTENT(INOUT) :: table
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyConditionTable) :: work
    REAL(DP), ALLOCATABLE :: normalized(:,:)
    INTEGER :: i,j,allocError
    diagnostic=LegacyInputDiagnostic()
    diagnostic%FailedStage='parsed condition array dimensions'
    ierr=LegacyInputInvalid
    IF (ANY(SHAPE(ctot)/=SHAPE(guess)) .OR. ANY(SHAPE(itype)/=SHAPE(guess)) .OR. &
         ANY(SHAPE(ncon)/=SHAPE(guess)) .OR. ANY(SHAPE(fixedTarget)/=SHAPE(guess)) .OR. &
         ANY(SHAPE(gaspp)/=SHAPE(guess)) .OR. SIZE(inputUnits)/=SIZE(guess,2)) RETURN
    IF (unsupportedChemistry) THEN
      diagnostic%FailedStage='unsupported legacy chemistry or EOS'
      ierr=LegacyInputUnsupported
      RETURN
    END IF
    DO j=1,SIZE(inputUnits)
      IF (inputUnits(j)/=1) THEN
        diagnostic%Condition=j
        diagnostic%FailedStage='initial multiphase reader requires mol/kg input'
        ierr=LegacyInputUnsupported
        RETURN
      END IF
    END DO
    ALLOCATE(normalized(SIZE(guess,1),SIZE(guess,2)),STAT=allocError)
    IF (allocError/=0) THEN
      ierr=LegacyInputAllocation
      RETURN
    END IF
    normalized=0.0_DP
    DO j=1,SIZE(guess,2)
      DO i=1,SIZE(guess,1)
        SELECT CASE(itype(i,j))
        CASE(LegacyTotal)
          normalized(i,j)=ctot(i,j)
        CASE(LegacyGas)
          normalized(i,j)=gaspp(i,j)
        END SELECT
      END DO
    END DO
    CALL CaptureLegacyConditions(guess,normalized,itype,ncon,.FALSE.,work,diagnostic,ierr)
    IF (ierr/=LegacyInputOK) RETURN
    ierr=LegacyInputInvalid
    diagnostic%FailedStage='prescribed activity or free species target'
    DO j=1,SIZE(guess,2)
      DO i=1,SIZE(guess,1)
        IF (itype(i,j)/=LegacyActivity .AND. itype(i,j)/=LegacyFreeSpecies) CYCLE
        diagnostic%Condition=j
        diagnostic%Component=i
        IF (.NOT.IEEE_IS_FINITE(fixedTarget(i,j))) RETURN
        IF (fixedTarget(i,j)<=0.0_DP) RETURN
        work%Total(i,j)=fixedTarget(i,j)
      END DO
    END DO
    table=work
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE CaptureParsedLegacyConditions

  SUBROUTINE CaptureLegacyConditions(guess,ctot,itype,ncon,unsupportedChemistry,table,diagnostic,ierr)
    ! Compatibility entry for already prepared data: fixed activity/free
    ! species values are supplied in guess. For real parser records use
    ! CaptureParsedLegacyConditions, which preserves separate targets.
    ! Inputs have already been normalized by the input reader:
    ! aqueous totals/guess in mol/kg water, fixed activities dimensionless,
    ! gas targets in relative fugacity f/(1 bar) (ideal partial pressure
    ! in bar), not mole fractions. Negative signed totals are allowed.
    ! The caller must check actual normalization in find_condition.
    ! Pass unsupportedChemistry=.TRUE. if the requested path uses e.g.
    ! surface/exchange, isotopes, Duan, SaltCreep or other deferred models.
    REAL(DP), INTENT(IN) :: guess(:,:),ctot(:,:)
    INTEGER(I4B), INTENT(IN) :: itype(:,:)
    CHARACTER(*), INTENT(IN) :: ncon(:,:)
    LOGICAL, INTENT(IN) :: unsupportedChemistry
    TYPE(LegacyConditionTable), INTENT(INOUT) :: table
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyConditionTable) :: work
    INTEGER :: nc,nco,i,j,k,allocError
    diagnostic%FailedStage='condition table dimensions'
    ierr=LegacyInputInvalid
    IF (unsupportedChemistry) THEN
      ierr=LegacyInputUnsupported
      diagnostic%FailedStage='unsupported legacy chemistry or EOS'
      RETURN
    END IF
    nc=SIZE(guess,1)
    nco=SIZE(guess,2)
    IF (nc<1 .OR. nco<1) RETURN
    IF (ANY(SHAPE(ctot)/=SHAPE(guess)) .OR. ANY(SHAPE(itype)/=SHAPE(guess)) .OR. &
         ANY(SHAPE(ncon)/=SHAPE(guess))) RETURN
    ierr=LegacyInputAllocation
    ALLOCATE(work%Guess(nc,nco),work%Total(nc,nco),work%Kind(nc,nco),STAT=allocError)
    IF (allocError/=0) RETURN
    ALLOCATE(CHARACTER(LEN=LEN(ncon)) :: work%Phase(nc,nco),STAT=allocError)
    IF (allocError/=0) RETURN
    work%Total=0.0_DP
    work%Phase=''
    ierr=LegacyInputInvalid
    diagnostic%FailedStage='parsed condition constraint'
    DO j=1,nco
      diagnostic%Condition=j
      DO i=1,nc
        diagnostic%Component=i
        k=itype(i,j)
        IF (.NOT.IEEE_IS_FINITE(guess(i,j))) RETURN
        IF (guess(i,j)<=0.0_DP) RETURN
        work%Guess(i,j)=guess(i,j)
        work%Kind(i,j)=k
        SELECT CASE(k)
        CASE(LegacyTotal,LegacyGas)
          IF (.NOT.IEEE_IS_FINITE(ctot(i,j))) RETURN
          IF (k==LegacyGas .AND. ctot(i,j)<=0.0_DP) RETURN
          work%Total(i,j)=ctot(i,j)
          IF (k==LegacyGas) THEN
            IF (LEN_TRIM(ncon(i,j))==0) RETURN
            work%Phase(i,j)=ncon(i,j)
          END IF
        CASE(LegacyMineral)
          IF (LEN_TRIM(ncon(i,j))==0) RETURN
          work%Phase(i,j)=ncon(i,j)
        CASE(LegacyActivity,LegacyFreeSpecies)
          work%Total(i,j)=guess(i,j)
        CASE(LegacyCharge)
          CONTINUE
        CASE DEFAULT
          ierr=LegacyInputUnsupported
          RETURN
        END SELECT
      END DO
    END DO
    work%Ready=.TRUE.
    table=work
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE CaptureLegacyConditions

  SUBROUTINE ImportLegacyMineralEquilibria(umin,nreactmin,mumin,alnk,as1,nspec,ngas,useKFit,minerals,ierr)
    ! equilib_co2 uses mumin(1,k,:) and keqmin_tmp(1,k).
    ! Database constants are flattened over ALL mechanisms; select the
    ! first per mineral with the same msub offset as keqcalc2_init.
    CHARACTER(*), INTENT(IN) :: umin(:)
    INTEGER(I4B), INTENT(IN) :: nreactmin(:),nspec,ngas
    REAL(DP), INTENT(IN) :: mumin(:,:,:),alnk(:),as1(:,:)
    LOGICAL, INTENT(IN) :: useKFit
    TYPE(LegacyMineralEquilibria), INTENT(INOUT) :: minerals
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyMineralEquilibria) :: work
    INTEGER :: nm,nc,k,msub,row,ntotal
    ierr=LegacyInputInvalid
    nm=SIZE(umin)
    nc=SIZE(mumin,3)
    IF (nc<1 .OR. SIZE(nreactmin)/=nm .OR. SIZE(mumin,2)/=nm) RETURN
    IF (nspec<0 .OR. ngas<0 .OR. ANY(nreactmin<0)) RETURN
    IF (ANY(nreactmin>SIZE(mumin,1))) RETURN
    ntotal=SUM(nreactmin)
    IF (useKFit) THEN
      IF (SIZE(as1,1)<nspec+ngas+ntotal .OR. SIZE(as1,2)/=5) RETURN
    ELSE
      IF (SIZE(alnk)<ntotal) RETURN
    END IF
    work%Name=umin
    work%UseTemperatureFit=useKFit
    ALLOCATE(work%Available(nm),work%Stoich(nm,nc),work%Log10K(nm),work%Fit(nm,5))
    work%Available=.FALSE.
    work%Stoich=0.0_DP
    work%Log10K=0.0_DP
    work%Fit=0.0_DP
    msub=0
    DO k=1,nm
      IF (nreactmin(k)==0) CYCLE
      row=msub+1
      IF (.NOT.ALL(IEEE_IS_FINITE(mumin(1,k,:)))) RETURN
      work%Stoich(k,:)=mumin(1,k,:)
      IF (useKFit) THEN
        IF (.NOT.ALL(IEEE_IS_FINITE(as1(nspec+ngas+row,:)))) RETURN
        work%Fit(k,:)=as1(nspec+ngas+row,:)
      ELSE
        IF (.NOT.IEEE_IS_FINITE(alnk(row))) RETURN
        work%Log10K(k)=alnk(row)
      END IF
      work%Available(k)=.TRUE.
      msub=msub+nreactmin(k)
    END DO
    work%Ready=.TRUE.
    minerals=work
    ierr=LegacyInputOK
  END SUBROUTINE ImportLegacyMineralEquilibria

  PURE INTEGER FUNCTION FindUniqueName(names,target) RESULT(idx)
    CHARACTER(*), INTENT(IN) :: names(:),target
    INTEGER :: j
    idx=0
    DO j=1,SIZE(names)
      IF (TRIM(names(j))/=TRIM(target)) CYCLE
      IF (idx/=0) THEN
        idx=0 ! ambiguous, not safe to choose arbitrarily
        RETURN
      END IF
      idx=j
    END DO
  END FUNCTION FindUniqueName

  SUBROUTINE BuildLegacyConditionSeed(table,nco,a,gasNames,minerals,liquidPressurePa,Sw,temperatureC, &
        seed,diagnostic,ierr)
    TYPE(LegacyConditionTable), INTENT(IN) :: table
    INTEGER(I4B), INTENT(IN) :: nco
    TYPE(CellChemistryData), INTENT(IN) :: a
    CHARACTER(*), INTENT(IN) :: gasNames(:)
    TYPE(LegacyMineralEquilibria), INTENT(IN) :: minerals
    REAL(DP), INTENT(IN) :: liquidPressurePa,Sw,temperatureC
    TYPE(MultiphaseConditionSeed), INTENT(INOUT) :: seed
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseConditionSeed) :: work
    INTEGER :: nc,iw,i,k,j,chargeRows
    REAL(DP) :: waterMarker,pureWater,ionicGuess,chargeScale,lk(1),dk(1)
    INTEGER(I4B) :: status
    diagnostic%Condition=nco
    diagnostic%FailedStage='condition seed dimensions and physical state'
    ierr=LegacyInputInvalid
    IF (.NOT.table%Ready .OR. .NOT.ALLOCATED(a%AqStoich) .OR. .NOT.ALLOCATED(a%GasStoich)) RETURN
    IF (.NOT.ALLOCATED(table%Guess) .OR. .NOT.ALLOCATED(table%Total) .OR. &
        .NOT.ALLOCATED(table%Kind) .OR. .NOT.ALLOCATED(table%Phase)) RETURN
    IF (ANY(SHAPE(table%Total)/=SHAPE(table%Guess)) .OR. ANY(SHAPE(table%Kind)/=SHAPE(table%Guess)) .OR. &
        ANY(SHAPE(table%Phase)/=SHAPE(table%Guess))) RETURN
    nc=SIZE(a%AqStoich,2)
    iw=a%WaterIndex
    IF (iw<1 .OR. iw>nc .OR. SIZE(table%Guess,1)/=nc) RETURN
    IF (nco<1 .OR. nco>SIZE(table%Guess,2)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(table%Guess(:,nco)))) RETURN
    IF (ANY(table%Guess(:,nco)<=0.0_DP)) RETURN
    IF (SIZE(gasNames)/=SIZE(a%GasStoich,1)) RETURN
    IF (.NOT.ALLOCATED(a%Charge) .OR. .NOT.ALLOCATED(a%SpeciesWeight)) RETURN
    IF (SIZE(a%Charge)<nc .OR. SIZE(a%SpeciesWeight)<nc) RETURN
    IF (a%SpeciesWeight(iw)<=0.0_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([liquidPressurePa,Sw,temperatureC]))) RETURN
    IF (liquidPressurePa<=0.0_DP .OR. Sw<=0.0_DP .OR. Sw>1.0_DP .OR. temperatureC<=-273.15_DP) RETURN
    work%LiquidPressurePa=liquidPressurePa
    work%GasSaturation=1.0_DP-Sw
    work%TemperatureK=temperatureC+273.15_DP
    work%LnPrimaryMolality=LOG(table%Guess(:,nco))
    work%WaterActivityGuess=1.0_DP
    ionicGuess=0.5_DP*DOT_PRODUCT(a%Charge(:nc)**2,table%Guess(:,nco))
    work%IonicStrengthGuess=MAX(ionicGuess,1.0E-12_DP)
    chargeScale=MAX(DOT_PRODUCT(ABS(a%Charge(:nc)),table%Guess(:,nco)),1.0E-12_DP)
    ALLOCATE(work%Constraint(nc))
    chargeRows=0
    DO i=1,nc
      diagnostic%Component=i
      diagnostic%FailedStage='legacy constraint conversion'
      k=table%Kind(i,nco)
      IF (i==iw) THEN
        ! Explicitly accept only the conventional pure-water marker
        ! (approximately 55.508 mol/kg). This is NOT a prescribed total
        ! of the H2O component including secondary species. The new
        ! solvent normalization and H2O conservation row replace it.
        ! Do not silently discard a different water/activity constraint.
        ierr=LegacyInputUnsupported
        SELECT CASE(k)
        CASE(LegacyTotal)
          waterMarker=table%Total(i,nco)
        CASE(LegacyFreeSpecies)
          waterMarker=table%Total(i,nco)
        CASE DEFAULT
          diagnostic%FailedStage='unsupported water constraint'
          RETURN
        END SELECT
        IF (.NOT.IEEE_IS_FINITE(waterMarker)) RETURN
        pureWater=1000.0_DP/a%SpeciesWeight(iw)
        IF (ABS(waterMarker-pureWater)>1.0E-3_DP*pureWater) THEN
          diagnostic%FailedStage='water constraint is not the solvent marker'
          RETURN
        END IF
        work%Constraint(i)%Kind=InitWaterSlot
        ierr=LegacyInputInvalid
        CYCLE
      END IF
      ASSOCIATE(q=>work%Constraint(i))
        SELECT CASE(k)
        CASE(LegacyTotal)
          q%Kind=InitAqueousTotal
          q%Target=table%Total(i,nco)
          IF (.NOT.IEEE_IS_FINITE(q%Target)) RETURN
          IF (q%Target/=0.0_DP) THEN
            q%Scale=ABS(q%Target)
          ELSE
            q%Scale=MAX(table%Guess(i,nco),1.0E-30_DP)
          END IF
          ! The reference local solver limits admissible row scales.
          IF (q%Scale<1.0E-100_DP .OR. q%Scale>1.0E100_DP) THEN
            ierr=LegacyInputNumeric
            RETURN
          END IF
        CASE(LegacyCharge)
          IF (a%Charge(i)==0.0_DP) RETURN
          chargeRows=chargeRows+1
          IF (chargeRows>1) RETURN
          q%Kind=InitChargeBalance
          q%Target=0.0_DP
          q%Scale=chargeScale
          IF (q%Scale>1.0E100_DP) THEN
            ierr=LegacyInputNumeric
            RETURN
          END IF
        CASE(LegacyActivity)
          q%Kind=InitFixedLogActivity
          IF (.NOT.IEEE_IS_FINITE(table%Total(i,nco))) RETURN
          IF (table%Total(i,nco)<=0.0_DP) RETURN
          q%Target=LOG(table%Total(i,nco))
        CASE(LegacyFreeSpecies)
          q%Kind=InitFixedLogMolality
          IF (.NOT.IEEE_IS_FINITE(table%Total(i,nco))) RETURN
          IF (table%Total(i,nco)<=0.0_DP) RETURN
          q%Target=LOG(table%Total(i,nco))
        CASE(LegacyGas)
          j=FindUniqueName(gasNames,table%Phase(i,nco))
          IF (j==0) THEN
            ierr=LegacyInputMissingPhase
            diagnostic%FailedStage='missing or ambiguous gas label'
            RETURN
          END IF
          q%Kind=InitGasLogFugacity
          q%GasIndex=j
          IF (.NOT.IEEE_IS_FINITE(table%Total(i,nco))) RETURN
          IF (table%Total(i,nco)<=0.0_DP) RETURN
          q%Target=LOG(table%Total(i,nco))
        CASE(LegacyMineral)
          IF (.NOT.minerals%Ready) THEN
            ierr=LegacyInputMissingPhase
            RETURN
          END IF
          IF (.NOT.ALLOCATED(minerals%Stoich) .OR. .NOT.ALLOCATED(minerals%Name) .OR. &
               .NOT.ALLOCATED(minerals%Available) .OR. .NOT.ALLOCATED(minerals%Log10K) .OR. &
               .NOT.ALLOCATED(minerals%Fit)) RETURN
          IF (SIZE(minerals%Stoich,2)/=nc .OR. SIZE(minerals%Stoich,1)/=SIZE(minerals%Name)) RETURN
          IF (SIZE(minerals%Available)/=SIZE(minerals%Name) .OR. SIZE(minerals%Log10K)/=SIZE(minerals%Name)) RETURN
          IF (ANY(SHAPE(minerals%Fit)/=[SIZE(minerals%Name),5])) RETURN
          j=FindUniqueName(minerals%Name,table%Phase(i,nco))
          IF (j==0) THEN
            ierr=LegacyInputMissingPhase
            diagnostic%FailedStage='missing or ambiguous mineral label'
            RETURN
          END IF
          IF (.NOT.minerals%Available(j)) THEN
            ierr=LegacyInputMissingPhase
            RETURN
          END IF
          ! Re-evaluate K at the ACTUAL local grid/reservoir temperature,
          ! exactly the first-mechanism mineral sign convention.
          CALL EvaluateEquilibriumConstants(work%TemperatureK,minerals%UseTemperatureFit, &
               minerals%Log10K(j:j),minerals%Fit(j:j,:),EquilibriumMineral,lk,dk,status)
          IF (status/=ThermochemistryOK) THEN
            ierr=LegacyInputNumeric
            diagnostic%KernelError=status
            RETURN
          END IF
          q%Kind=InitMineralEquilibrium
          q%MineralStoich=minerals%Stoich(j,:)
          q%Target=lk(1)
        CASE DEFAULT
          ierr=LegacyInputUnsupported
          RETURN
        END SELECT
      END ASSOCIATE
    END DO
    seed=work
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE BuildLegacyConditionSeed

  SUBROUTINE MapLegacyCellSeeds(table,a,gasNames,minerals,jinit,pressurePa,Sw,temperatureC,seeds,diagnostic,ierr)
    ! All four arrays are INTERIOR grid slices: no ghost cells.
    ! Flatten in x-fastest, then y, then z order (Fortran cell indexing).
    ! Uses the actual per-cell values after material/pressure initialization.
    ! Fixed pressure/saturation are later checked against phase equilibrium;
    ! no implicit pressure recovery or change of conserved inventories.
    TYPE(LegacyConditionTable), INTENT(IN) :: table
    TYPE(CellChemistryData), INTENT(IN) :: a
    CHARACTER(*), INTENT(IN) :: gasNames(:)
    TYPE(LegacyMineralEquilibria), INTENT(IN) :: minerals
    INTEGER(I4B), INTENT(IN) :: jinit(:,:,:)
    REAL(DP), INTENT(IN) :: pressurePa(:,:,:),Sw(:,:,:),temperatureC(:,:,:)
    TYPE(MultiphaseConditionSeed), ALLOCATABLE, INTENT(INOUT) :: seeds(:)
    TYPE(LegacyInputDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseConditionSeed), ALLOCATABLE :: work(:)
    INTEGER :: nx,ny,nz,i,j,k,c,allocError
    ierr=LegacyInputInvalid
    diagnostic%FailedStage='grid condition/physical array dimensions'
    IF (ANY(SHAPE(pressurePa)/=SHAPE(jinit)) .OR. ANY(SHAPE(Sw)/=SHAPE(jinit)) .OR. &
         ANY(SHAPE(temperatureC)/=SHAPE(jinit))) RETURN
    nx=SIZE(jinit,1)
    ny=SIZE(jinit,2)
    nz=SIZE(jinit,3)
    IF (MIN(nx,ny,nz)<1) RETURN
    ierr=LegacyInputAllocation
    ALLOCATE(work(SIZE(jinit)),STAT=allocError)
    IF (allocError/=0) RETURN
    c=0
    DO k=1,nz
      DO j=1,ny
        DO i=1,nx
          c=c+1
          CALL BuildLegacyConditionSeed(table,jinit(i,j,k),a,gasNames,minerals,pressurePa(i,j,k), &
               Sw(i,j,k),temperatureC(i,j,k),work(c),diagnostic,ierr)
          IF (ierr/=LegacyInputOK) THEN
            diagnostic%CellXYZ=[i,j,k]
            RETURN
          END IF
        END DO
      END DO
    END DO
    CALL MOVE_ALLOC(work,seeds)
    diagnostic=LegacyInputDiagnostic()
    ierr=LegacyInputOK
  END SUBROUTINE MapLegacyCellSeeds
END MODULE MultiphaseLegacyInput
