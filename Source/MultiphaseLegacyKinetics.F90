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

MODULE MultiphaseLegacyKinetics
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE MultiphaseReactionKinetics, ONLY: RateTST,RateMonod,RateIrreversible,RatePrecipitationOnly, &
       RateDissolutionOnly,RateTSTInhibition,RateTSTPassivation
  USE MultiphaseCellReactions, ONLY: CellReactionData,CellMineralInventory,CellMineralMechanism,ReactionFactor, &
       FactorActivity,FactorSpeciesMolality,FactorComponentMolality,FactorOldMineralVolume
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  IMPLICIT NONE
  PRIVATE

  ! Import *resolved* legacy mineral kinetic records, after database
  ! ordering and name-to-index resolution. Do not read the .dbs again.
  ! Legacy dimensions: (np,k,i) mumin, (np,k) pathway metadata.
  ! The database equilibrium rows are flattened mineral-major, including
  ! EVERY pathway, preceded by aqueous-secondary and gas rows in as1.
  ! reactionTope's affinity uses keqmin(1,k), or keqmin(1,kcrossaff),
  ! NOT necessarily the equilibrium row of the actual rate pathway.
  ! Keep that pathway's original signed component stoichiometry.
  ! volmol is already m3/mol after database.F90; area is already m2/m3
  ! bulk; never apply a second unit conversion. Ea is kcal/mol.
  ! Rate representation is explicit because read_minkin reads raw logs
  ! while reactionTope consumes linear coefficients. Caller must choose.
  ! No legacy globals modified. No biomass, isotope, surface/exchange,
  ! mineral association, nucleation, local equilibrium or self-mineral
  ! Monod conversion. Reject rather than silently omit these features.
  ! Reaction enthalpy omitted until consistent thermodynamic data exist.

  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyKineticsOK=0,LegacyKineticsInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyKineticsUnsupported=2,LegacyKineticsAllocation=3
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyRateLog10SI=1,LegacyRateLinearSI=2
  INTEGER, PARAMETER :: PowerTerm=1,MonodTerm=2,InhibitionTerm=3,PassivationTerm=4

  TYPE, PUBLIC :: LegacyKineticTerm
    INTEGER(I4B) :: Index=0,TotalFlag=0 ! legacy resolved species/mineral index, itot_*
    REAL(DP) :: Parameter=0.0_DP     ! depend, halfsat, rinhibit, rpassivate
  END TYPE

  TYPE, PUBLIC :: LegacyMineralPath
    INTEGER(I4B) :: RateType=0,CrossAffinityMineral=0 ! imintype, kcrossaff
    REAL(DP) :: Rate0=0.0_DP,ActivationKcalMol=0.0_DP,Affinity(3)=1.0_DP
    INTEGER(I4B) :: ExchangeDependenceCount=0,SurfaceDependenceCount=0 ! ndependex, ndependsurf
    LOGICAL :: SelfMineralMonod=.FALSE.,UnsupportedOption=.FALSE.
    TYPE(LegacyKineticTerm), ALLOCATABLE :: Power(:),Monod(:),Inhibit(:),Passivate(:)
  END TYPE

  TYPE, PUBLIC :: LegacyKineticsDiagnostic
    CHARACTER(100) :: FailedStage=''
    INTEGER(I4B) :: Mineral=0,Path=0,Term=0,CellXYZ(3)=0
  END TYPE

  TYPE, PUBLIC :: LegacyMineralKinetics
    LOGICAL :: Ready=.FALSE.
    INTEGER(I4B) :: nMineral=0,nPath=0,nComponent=0
    TYPE(CellReactionData) :: Template
  END TYPE

  PUBLIC :: ImportLegacyMineralKinetics,MapLegacyCellMinerals,MapLegacyGridMinerals
  PUBLIC :: RefreshLegacyMineralAreas,MakeLegacyKineticTerms

CONTAINS

  FUNCTION MakeLegacyKineticTerms(indices,totalFlags,parameters) RESULT(terms)
    ! Convenience conversion of active slices such as idepend(:ndep,np,k),
    ! itot_min(:ndep,np,k), depend(:ndep,np,k). Caller must validate count
    ! against the legacy array capacity BEFORE taking the slice.
    INTEGER(I4B), INTENT(IN) :: indices(:),totalFlags(:)
    REAL(DP), INTENT(IN) :: parameters(:)
    TYPE(LegacyKineticTerm), ALLOCATABLE :: terms(:)
    INTEGER :: j
    ! A size mismatch deliberately produces an invalid sentinel.
    IF (SIZE(indices)/=SIZE(totalFlags) .OR. SIZE(indices)/=SIZE(parameters)) THEN
      ALLOCATE(terms(1))
      RETURN
    END IF
    ALLOCATE(terms(SIZE(indices)))
    DO j=1,SIZE(indices)
      terms(j)=LegacyKineticTerm(indices(j),totalFlags(j),parameters(j))
    END DO
  END FUNCTION

  PURE INTEGER FUNCTION CountTerms(terms) RESULT(n)
    TYPE(LegacyKineticTerm), ALLOCATABLE, INTENT(IN) :: terms(:)
    n=0
    IF (ALLOCATED(terms)) n=SIZE(terms)
  END FUNCTION

  SUBROUTINE ConvertTerms(terms,kind,nc,ns,nm,factors,diagnostic,ierr)
    TYPE(LegacyKineticTerm), ALLOCATABLE, INTENT(IN) :: terms(:)
    INTEGER, INTENT(IN) :: kind,nc,ns,nm
    TYPE(ReactionFactor), ALLOCATABLE, INTENT(OUT) :: factors(:)
    TYPE(LegacyKineticsDiagnostic), INTENT(INOUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: j,n,idx,coord,allocError
    n=CountTerms(terms)
    ierr=LegacyKineticsAllocation
    ALLOCATE(factors(n),STAT=allocError)
    IF (allocError/=0) RETURN
    ierr=LegacyKineticsInvalid
    DO j=1,n
      diagnostic%Term=j
      idx=terms(j)%Index
      IF (.NOT.IEEE_IS_FINITE(terms(j)%Parameter)) RETURN
      IF (kind==PassivationTerm) THEN
        IF (idx<1 .OR. idx>nm .OR. terms(j)%TotalFlag/=0) RETURN
        coord=FactorOldMineralVolume
      ELSE IF (terms(j)%TotalFlag==1) THEN
        IF (idx<1 .OR. idx>nc) RETURN
        coord=FactorComponentMolality
      ELSE IF (terms(j)%TotalFlag==0) THEN
        IF (idx<1 .OR. idx>nc+ns) RETURN
        coord=FactorSpeciesMolality
        IF (kind==PowerTerm) coord=FactorActivity
      ELSE
        RETURN
      END IF
      IF (kind/=PowerTerm .AND. terms(j)%Parameter<=0.0_DP) RETURN
      factors(j)=ReactionFactor(coord,idx,terms(j)%Parameter,0.0_DP)
    END DO
    diagnostic%Term=0
    ierr=LegacyKineticsOK
  END SUBROUTINE

  SUBROUTINE ImportLegacyMineralKinetics(nreactmin,mumin,alnk,as1,nspec,ngas,useKFit,rateRepresentation, &
       volmol,mintype,mineralAssociate,localEquilibrium,paths,unsupportedChemistry,kinetics,diagnostic,ierr)
    INTEGER(I4B), INTENT(IN) :: nreactmin(:),nspec,ngas,rateRepresentation,mintype(:)
    REAL(DP), INTENT(IN) :: mumin(:,:,:),alnk(:),as1(:,:),volmol(:)
    LOGICAL, INTENT(IN) :: useKFit,mineralAssociate(:),localEquilibrium(:),unsupportedChemistry
    TYPE(LegacyMineralPath), INTENT(IN) :: paths(:,:) ! (np,k), only active paths examined
    TYPE(LegacyMineralKinetics), INTENT(INOUT) :: kinetics
    TYPE(LegacyKineticsDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr

    TYPE(LegacyMineralKinetics) :: work
    INTEGER, ALLOCATABLE :: first(:)
    INTEGER :: nm,nc,nr,k,np,row,l,allocError,kind
    REAL(DP) :: logRate,rate
    INTEGER(I4B) :: status

    ierr=LegacyKineticsInvalid
    diagnostic%FailedStage='legacy mineral dimensions or rate representation'
    nm=SIZE(nreactmin)
    nc=SIZE(mumin,3)
    IF (nc<1 .OR. nspec<0 .OR. ngas<0) RETURN
    IF (SIZE(mumin,2)/=nm .OR. SIZE(paths,2)/=nm .OR. SIZE(volmol)/=nm .OR. &
        SIZE(mintype)/=nm .OR. SIZE(mineralAssociate)/=nm .OR. SIZE(localEquilibrium)/=nm) RETURN
    IF (ANY(nreactmin<0) .OR. ANY(nreactmin>SIZE(mumin,1)) .OR. ANY(nreactmin>SIZE(paths,1))) RETURN
    IF (rateRepresentation/=LegacyRateLog10SI .AND. rateRepresentation/=LegacyRateLinearSI) RETURN
    nr=SUM(nreactmin)
    IF (useKFit) THEN
      IF (SIZE(as1,2)/=5 .OR. SIZE(as1,1)<nspec+ngas+nr) RETURN
    ELSE
      IF (SIZE(alnk)<nr) RETURN
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE(volmol))) RETURN
    IF (ANY(volmol<=0.0_DP)) RETURN
    ierr=LegacyKineticsUnsupported
    diagnostic%FailedStage='unsupported mineral chemistry, biomass, association, local equilibrium or spinup'
    IF (unsupportedChemistry .OR. ANY(mintype/=0) .OR. ANY(mineralAssociate) .OR. ANY(localEquilibrium)) RETURN

    ierr=LegacyKineticsAllocation
    diagnostic%FailedStage='allocate kinetic template'
    ALLOCATE(first(nm),work%Template%Mineral(nm),work%Template%Mechanism(nr), &
       work%Template%Stoich(nr,nc),work%Template%Log10K(nr),work%Template%Fit(nr,5),STAT=allocError)
    IF (allocError/=0) RETURN
    work%Template%Log10K=0.0_DP
    work%Template%Fit=0.0_DP
    work%Template%UseEquilibriumFit=useKFit
    row=0
    DO k=1,nm
      first(k)=0
      IF (nreactmin(k)>0) first(k)=row+1
      row=row+nreactmin(k)
      work%Template%Mineral(k)=CellMineralInventory(0.0_DP,volmol(k))
    END DO
    row=0
    DO k=1,nm
      diagnostic%Mineral=k
      DO np=1,nreactmin(k)
        diagnostic%Path=np
        row=row+1
        diagnostic%FailedStage='rate law and unsupported kinetic dependencies'
        ierr=LegacyKineticsUnsupported
        ASSOCIATE(p=>paths(np,k),m=>work%Template%Mechanism(row))
          kind=p%RateType
          IF (.NOT.ANY(kind==[RateTST,RateMonod,RateIrreversible,RatePrecipitationOnly, &
               RateDissolutionOnly,RateTSTInhibition,RateTSTPassivation])) RETURN
          IF (p%ExchangeDependenceCount/=0 .OR. p%SurfaceDependenceCount/=0 .OR. &
              p%SelfMineralMonod .OR. p%UnsupportedOption) RETURN
          ! Do not silently omit an active factor that the law ignores.
          IF (kind==RateMonod) THEN
            IF (CountTerms(p%Power)/=0 .OR. CountTerms(p%Passivate)/=0) RETURN
          ELSE
            IF (CountTerms(p%Monod)/=0) RETURN
            IF (kind/=RateTSTInhibition .AND. CountTerms(p%Inhibit)/=0) RETURN
            IF (kind/=RateTSTPassivation .AND. CountTerms(p%Passivate)/=0) RETURN
          END IF
          ierr=LegacyKineticsInvalid
          diagnostic%FailedStage='rate constant, activation energy or affinity exponents'
          IF (.NOT.ALL(IEEE_IS_FINITE([p%Rate0,p%ActivationKcalMol,p%Affinity]))) RETURN
          IF (MINVAL(p%Affinity)<=0.0_DP .OR. p%Affinity(3)/=1.0_DP) RETURN ! legacy reader restriction
          IF (rateRepresentation==LegacyRateLog10SI) THEN
            IF (p%Rate0>=LOG10(HUGE(1.0_DP))-1.0E-10_DP .OR. p%Rate0<LOG10(TINY(1.0_DP))) RETURN
            logRate=LOG(10.0_DP)*p%Rate0
            rate=EXP(logRate)
          ELSE
            IF (p%Rate0<0.0_DP) RETURN
            rate=p%Rate0
          END IF
          m%MineralIndex=k
          m%Law%RateType=kind
          m%Law%Rate25=rate
          m%Law%ActivationKcalMol=p%ActivationKcalMol
          m%Law%Affinity1=p%Affinity(1)
          m%Law%Affinity2=p%Affinity(2)
          m%Law%Affinity3=p%Affinity(3)

          diagnostic%FailedStage='mineral component stoichiometry and equilibrium rows'
          IF (.NOT.ALL(IEEE_IS_FINITE(mumin(np,k,:)))) RETURN
          work%Template%Stoich(row,:)=mumin(np,k,:)
          IF (useKFit) THEN
            IF (.NOT.ALL(IEEE_IS_FINITE(as1(nspec+ngas+row,:)))) RETURN
            work%Template%Fit(row,:)=as1(nspec+ngas+row,:)
          ELSE
            IF (.NOT.IEEE_IS_FINITE(alnk(row))) RETURN
            work%Template%Log10K(row)=alnk(row)
          END IF
          l=k
          IF (p%CrossAffinityMineral/=0 .AND. kind/=RateMonod .AND. kind/=RateIrreversible) l=p%CrossAffinityMineral
          IF (l<1 .OR. l>nm) RETURN
          IF (first(l)==0) RETURN
          m%EquilibriumIndex=first(l)

          diagnostic%FailedStage='activity or total-component dependence'
          CALL ConvertTerms(p%Power,PowerTerm,nc,nspec,nm,m%Power,diagnostic,status)
          IF (status/=LegacyKineticsOK) THEN
            ierr=status
            RETURN
          END IF
          diagnostic%FailedStage='Monod dependence'
          CALL ConvertTerms(p%Monod,MonodTerm,nc,nspec,nm,m%Monod,diagnostic,status)
          IF (status/=LegacyKineticsOK) THEN
            ierr=status
            RETURN
          END IF
          IF (kind==RateTSTPassivation) THEN
            diagnostic%FailedStage='mineral passivation dependence'
            CALL ConvertTerms(p%Passivate,PassivationTerm,nc,nspec,nm,m%Inhibit,diagnostic,status)
          ELSE
            diagnostic%FailedStage='chemical inhibition dependence'
            CALL ConvertTerms(p%Inhibit,InhibitionTerm,nc,nspec,nm,m%Inhibit,diagnostic,status)
          END IF
          IF (status/=LegacyKineticsOK) THEN
            ierr=status
            RETURN
          END IF
        END ASSOCIATE
      END DO
    END DO
    work%nMineral=nm
    work%nComponent=nc
    work%nPath=nr
    work%Ready=.TRUE.
    kinetics=work
    diagnostic=LegacyKineticsDiagnostic()
    ierr=LegacyKineticsOK
  END SUBROUTINE

  SUBROUTINE MapLegacyCellMinerals(kinetics,volfx,area,areainByGrid,volinByGrid,conditionVolin,iarea, &
       porfactor,useDiffusionLimit,reactions,diagnostic,ierr,supplyAvailable,supplyLimit)
    TYPE(LegacyMineralKinetics), INTENT(IN) :: kinetics
    REAL(DP), INTENT(IN) :: volfx(:),area(:),areainByGrid(:),volinByGrid(:),conditionVolin(:),porfactor
    INTEGER(I4B), INTENT(IN) :: iarea(:) ! per cell: iarea(:,jinit)
    LOGICAL, INTENT(IN) :: useDiffusionLimit
    TYPE(CellReactionData), INTENT(INOUT) :: reactions
    TYPE(LegacyKineticsDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: supplyAvailable(:)
    REAL(DP), OPTIONAL, INTENT(IN) :: supplyLimit(:) ! per FLATTENED active path, mol/m2/s
    TYPE(CellReactionData) :: work
    INTEGER :: nm,nr,k,m,kind
    REAL(DP) :: damp,under

    ierr=LegacyKineticsInvalid
    diagnostic%FailedStage='cell mineral and reactive-area dimensions'
    IF (.NOT.kinetics%Ready) RETURN
    nm=kinetics%nMineral
    nr=kinetics%nPath
    IF (SIZE(volfx)/=nm .OR. SIZE(area)/=nm .OR. SIZE(areainByGrid)/=nm .OR. &
        SIZE(volinByGrid)/=nm .OR. SIZE(conditionVolin)/=nm .OR. SIZE(iarea)/=nm) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(volfx)) .OR. .NOT.ALL(IEEE_IS_FINITE(area)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(areainByGrid)) .OR. .NOT.ALL(IEEE_IS_FINITE(volinByGrid)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(conditionVolin)) .OR. .NOT.IEEE_IS_FINITE(porfactor)) RETURN
    IF (ANY(volfx<0.0_DP) .OR. ANY(volfx>1.0_DP) .OR. ANY(area<0.0_DP) .OR. ANY(areainByGrid<0.0_DP) .OR. &
        ANY(volinByGrid<0.0_DP) .OR. ANY(volinByGrid>1.0_DP) .OR. ANY(conditionVolin<0.0_DP) .OR. &
        ANY(conditionVolin>1.0_DP) .OR. ANY(iarea<0) .OR. ANY(iarea>1) .OR. porfactor<0.0_DP) RETURN

    diagnostic%FailedStage='explicit lagged precipitation diffusion supply'
    IF (useDiffusionLimit) THEN
      IF (.NOT.PRESENT(supplyAvailable) .OR. .NOT.PRESENT(supplyLimit)) RETURN
      IF (SIZE(supplyAvailable)/=nr .OR. SIZE(supplyLimit)/=nr) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(supplyLimit))) RETURN
      IF (ANY(supplyLimit<0.0_DP)) RETURN
    ELSE
      IF (PRESENT(supplyAvailable) .OR. PRESENT(supplyLimit)) RETURN
    END IF
    work=kinetics%Template
    work%Mineral%OldVolumeFraction=volfx
    damp=1.0_DP
    IF (porfactor<0.01_DP) damp=porfactor
    DO k=1,nr
      ASSOCIATE(p=>work%Mechanism(k))
        m=p%MineralIndex
        diagnostic%Mineral=m
        diagnostic%Path=k ! flattened row here
        kind=p%Law%RateType
        p%BaseArea=area(m)
        p%UndersaturatedArea=area(m)
        ! Match reactionTope's order, including the difference between
        ! volinByGrid (file-aware) and the original condition volin.
        ! For mineral-alone Monod (not imported) legacy is different.
        IF (kind/=RateMonod .AND. kind/=RateIrreversible) THEN
          IF (iarea(m)==0 .AND. volinByGrid(m)==0.0_DP) THEN
            p%BaseArea=areainByGrid(m)
            p%UndersaturatedArea=areainByGrid(m)
            ! Store the policy for this initially absent BSA mineral.
            ! EvaluateCellReactions checks the current accepted inventory.
            p%ZeroAreaUnlessSupersaturated=.TRUE.
          ELSE
            under=area(m)*damp
            p%UndersaturatedArea=under
            p%UseUndersaturatedArea=.TRUE.
            IF (iarea(m)==0) THEN
              IF (conditionVolin(m)==0.0_DP) p%BaseArea=areainByGrid(m)
            ELSE
              p%BaseArea=under
            END IF
          END IF
        END IF
        IF (useDiffusionLimit .AND. ANY(kind==[RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation])) THEN
          p%Law%UseDiffusionLimit=.TRUE.
          p%SupplyAvailable=supplyAvailable(k)
          p%SupplyLimit=supplyLimit(k)
        END IF
      END ASSOCIATE
    END DO
    reactions=work
    diagnostic=LegacyKineticsDiagnostic()
    ierr=LegacyKineticsOK
  END SUBROUTINE

  SUBROUTINE MapLegacyGridMinerals(kinetics,jinit,volfx,area,areainByGrid,volinByGrid,volin,iarea,porfactor, &
       useDiffusionLimit,g,diagnostic,ierr,supplyAvailable,supplyLimit)
    ! Attach after successful mobile/energy initialization and BEFORE the
    ! first reacting solve. No changes to X, accepted fluid inventory,
    ! geometry, material or aqueous kinetic data. No mutation on failure.
    TYPE(LegacyMineralKinetics), INTENT(IN) :: kinetics
    INTEGER(I4B), INTENT(IN) :: jinit(:,:,:),iarea(:,:)
    REAL(DP), INTENT(IN) :: volfx(:,:,:,:),area(:,:,:,:),areainByGrid(:,:,:,:),volinByGrid(:,:,:,:),volin(:,:)
    REAL(DP), INTENT(IN) :: porfactor(:,:,:)
    LOGICAL, INTENT(IN) :: useDiffusionLimit
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(LegacyKineticsDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: supplyAvailable(:,:,:,:)
    REAL(DP), OPTIONAL, INTENT(IN) :: supplyLimit(:,:,:,:)
    TYPE(CellReactionData), ALLOCATABLE :: work(:)
    INTEGER :: n(3),nm,nr,nco,i,j,k,id,c,allocError
    IF (.NOT.kinetics%Ready) THEN
      ierr=LegacyKineticsInvalid
      diagnostic%FailedStage='kinetic template not ready'
      RETURN
    END IF
    ierr=LegacyKineticsInvalid
    diagnostic%FailedStage='grid mineral array dimensions'
    nm=kinetics%nMineral
    nr=kinetics%nPath
    n=SHAPE(jinit)
    IF (ANY(n<1) .OR. ANY(SHAPE(porfactor)/=n)) RETURN
    IF (.NOT.ALLOCATED(g%Cell)) RETURN
    IF (SIZE(g%Cell)/=SIZE(jinit)) RETURN
    IF (ANY(SHAPE(volfx)/=[nm,n]) .OR. ANY(SHAPE(area)/=[nm,n]) .OR. &
        ANY(SHAPE(areainByGrid)/=[nm,n]) .OR. ANY(SHAPE(volinByGrid)/=[nm,n])) RETURN
    nco=SIZE(volin,2)
    IF (SIZE(volin,1)/=nm .OR. ANY(SHAPE(iarea)/=[nm,nco])) RETURN
    IF (ANY(jinit<1) .OR. ANY(jinit>nco)) RETURN
    IF (useDiffusionLimit) THEN
      IF (.NOT.PRESENT(supplyAvailable) .OR. .NOT.PRESENT(supplyLimit)) RETURN
      IF (ANY(SHAPE(supplyAvailable)/=[nr,n]) .OR. ANY(SHAPE(supplyLimit)/=[nr,n])) RETURN
    ELSE
      IF (PRESENT(supplyAvailable) .OR. PRESENT(supplyLimit)) RETURN
    END IF
    ierr=LegacyKineticsAllocation
    ALLOCATE(work(SIZE(g%Cell)),STAT=allocError)
    IF (allocError/=0) RETURN
    id=0
    DO k=1,n(3)
      DO j=1,n(2)
        DO i=1,n(1)
          id=id+1
          c=jinit(i,j,k)
          IF (.NOT.ALLOCATED(g%Cell(id)%Chemistry%AqStoich)) THEN
            ierr=LegacyKineticsInvalid
            diagnostic%FailedStage='grid cell chemistry not ready'
            diagnostic%CellXYZ=[i,j,k]
            RETURN
          END IF
          IF (SIZE(g%Cell(id)%Chemistry%AqStoich,2)/=kinetics%nComponent) THEN
            ierr=LegacyKineticsInvalid
            diagnostic%FailedStage='grid component count differs from kinetic template'
            diagnostic%CellXYZ=[i,j,k]
            RETURN
          END IF
          IF (useDiffusionLimit) THEN
            CALL MapLegacyCellMinerals(kinetics,volfx(:,i,j,k),area(:,i,j,k),areainByGrid(:,i,j,k), &
                 volinByGrid(:,i,j,k),volin(:,c),iarea(:,c),porfactor(i,j,k),.TRUE.,work(id),diagnostic,ierr, &
                 supplyAvailable(:,i,j,k),supplyLimit(:,i,j,k))
          ELSE
            CALL MapLegacyCellMinerals(kinetics,volfx(:,i,j,k),area(:,i,j,k),areainByGrid(:,i,j,k), &
                 volinByGrid(:,i,j,k),volin(:,c),iarea(:,c),porfactor(i,j,k),.FALSE.,work(id),diagnostic,ierr)
          END IF
          IF (ierr/=LegacyKineticsOK) THEN
            diagnostic%CellXYZ=[i,j,k]
            RETURN
          END IF
        END DO
      END DO
    END DO
    DO id=1,SIZE(work)
      g%Cell(id)%Minerals=work(id)
    END DO
    diagnostic=LegacyKineticsDiagnostic()
    ierr=LegacyKineticsOK
  END SUBROUTINE

  SUBROUTINE RefreshLegacyMineralAreas(volfx,volinByGrid,areainByGrid,specificByGrid,wtmin,volmol, &
       voltemp,iarea,area,diagnostic,ierr)
    ! Optional accepted-step refresh corresponding to mineral_update.
    ! Call ONLY after step acceptance. No porosity/permeability updates.
    ! wtmin [g/mol] and specificByGrid [m2/g], volmol [m3/mol].
    ! BSA of initially absent minerals follows legacy reference 0.01;
    ! reactionTope can subsequently override it with areainByGrid.
    REAL(DP), INTENT(IN) :: volfx(:),volinByGrid(:),areainByGrid(:),specificByGrid(:),wtmin(:),volmol(:),voltemp(:)
    INTEGER(I4B), INTENT(IN) :: iarea(:)
    REAL(DP), INTENT(INOUT) :: area(:)
    TYPE(LegacyKineticsDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), ALLOCATABLE :: work(:)
    REAL(DP) :: reference,v
    INTEGER :: nm,m,allocError

    ierr=LegacyKineticsInvalid
    diagnostic%FailedStage='accepted mineral surface-area inputs'
    nm=SIZE(volfx)
    IF (SIZE(volinByGrid)/=nm .OR. SIZE(areainByGrid)/=nm .OR. SIZE(specificByGrid)/=nm .OR. &
        SIZE(wtmin)/=nm .OR. SIZE(volmol)/=nm .OR. SIZE(voltemp)/=nm .OR. SIZE(iarea)/=nm .OR. SIZE(area)/=nm) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(volfx)) .OR. .NOT.ALL(IEEE_IS_FINITE(volinByGrid)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(areainByGrid)) .OR. .NOT.ALL(IEEE_IS_FINITE(specificByGrid)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(wtmin)) .OR. .NOT.ALL(IEEE_IS_FINITE(volmol)) .OR. .NOT.ALL(IEEE_IS_FINITE(voltemp))) RETURN
    IF (ANY(volfx<0.0_DP) .OR. ANY(volfx>1.0_DP) .OR. ANY(volinByGrid<0.0_DP) .OR. ANY(volinByGrid>1.0_DP) .OR. &
        ANY(areainByGrid<0.0_DP) .OR. ANY(specificByGrid<0.0_DP) .OR. ANY(wtmin<=0.0_DP) .OR. ANY(volmol<=0.0_DP) .OR. &
        ANY(voltemp<0.0_DP) .OR. ANY(voltemp>1.0_DP) .OR. ANY(iarea<0) .OR. ANY(iarea>1)) RETURN
    ALLOCATE(work(nm),STAT=allocError)
    IF (allocError/=0) THEN
      ierr=LegacyKineticsAllocation
      RETURN
    END IF
    DO m=1,nm
      diagnostic%Mineral=m
      IF (iarea(m)==0) THEN
        reference=volinByGrid(m)
        IF (reference==0.0_DP) reference=0.01_DP
        work(m)=areainByGrid(m)*(volfx(m)/reference)**0.6666_DP
      ELSE
        v=volfx(m)
        IF (volinByGrid(m)==0.0_DP) v=MAX(v,voltemp(m))
        work(m)=v*specificByGrid(m)*wtmin(m)/volmol(m)
      END IF
    END DO
    IF (.NOT.ALL(IEEE_IS_FINITE(work))) RETURN
    area=work
    diagnostic=LegacyKineticsDiagnostic()
    ierr=LegacyKineticsOK
  END SUBROUTINE
END MODULE MultiphaseLegacyKinetics
