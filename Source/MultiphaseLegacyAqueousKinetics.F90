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

MODULE MultiphaseLegacyAqueousKinetics
  USE crunchtype, ONLY: DP,I4B
  USE concentration, ONLY: mukin,keqkin,ratek,actk,dependk,itot,iaqtype,nreactkin, &
       nmonodaq,imonodaq,itot_monodaq,halfsataq,ninhibitaq,inhibitaq,itot_inhibitaq,rinhibitaq,nrad_decay
  USE mineral, ONLY: direction_kin
  USE MultiphaseAqueousKinetics, ONLY: AqueousKineticReaction,AqueousRateFactor, &
       AqueousRateTST,AqueousRateMonod,AqueousRatePower3,AqueousRatePower4,AqueousRateBiomass, &
       AqFactorSpeciesMolality,AqFactorComponentMolality,AqFactorMineralMolality
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseAssembly, ONLY: MultiphaseGrid
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Capture AFTER read_kinetics_Bio, StartTope and reallocate.
  ! read_kinetics_Bio copies already LINEAR rate25C or -rate into ratek;
  ! reactkin documents mol reaction/(kg-H2O year) at 25 C for non-biomass
  ! laws (with the appropriate concentration powers). Divide by secyr
  ! exactly once, NEVER exponentiate ratek. actk is kcal/mol.
  ! mukin is the original component stoichiometry; keqkin is log10 K.
  ! Do not use a mineral equilibrium-constant fit for aqueous kinetics.
  ! Type 1 uses 1-exp(lnIAP-lnK); types 3/4 use unity affinity.
  ! Type 2 direction_kin<0 yields positive rate; otherwise negative.
  ! No sign reversal of mukin. Power terms operate on molality, not
  ! activity. tot_ refers to aqueous component total, NOT gas+liquid total.
  ! Legacy total power terms can include sorption; reject such chemistry.
  ! Type 4 is supported only with no solid radioactive decay coupling.
  ! Biomass, isotopic competition, exchange/surface chemistry and other
  ! unsupported global models must not enter this bridge. The caller must
  ! set unsupportedChemistry accordingly. Reaction heats are not supplied
  ! by the legacy reader; leave them zero pending consistent enthalpies.
  !
  ! A negative inhibitor index denotes a mineral. Keep the index in the
  ! template, then map accepted mineral volume fraction / molar volume
  ! (mol/m3 bulk) into each cell's FixedValue. The kernel divides this by
  ! CURRENT kg water/m3 bulk and differentiates that denominator.
  ! Remap after each accepted mineral update, never within Newton.
  ! Capture and mapping are transactional; original legacy arrays and
  ! previously attached cell kinetics are unchanged on a rejected mapping.

  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyAqueousOK=0,LegacyAqueousInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: LegacyAqueousUnsupported=2,LegacyAqueousAllocation=3
  TYPE, PUBLIC :: LegacyAqueousKinetics
    LOGICAL :: Ready=.FALSE.
    INTEGER(I4B) :: nComponent=0,nSecondary=0,nMineral=0
    TYPE(AqueousKineticReaction), ALLOCATABLE :: Template(:)
  END TYPE
  TYPE, PUBLIC :: LegacyAqueousDiagnostic
    CHARACTER(120) :: FailedStage=''
    INTEGER(I4B) :: Reaction=0,Mechanism=0,Factor=0,Cell=0
  END TYPE
  TYPE :: CellAqueousMap
    TYPE(AqueousKineticReaction), ALLOCATABLE :: Reaction(:)
  END TYPE

  PUBLIC :: CaptureResolvedLegacyAqueousKinetics,MapLegacyCellAqueousKinetics,MapLegacyGridAqueousKinetics

CONTAINS

  PURE LOGICAL FUNCTION FitsReal2(a,n,m) RESULT(ok)
    REAL(DP), ALLOCATABLE, INTENT(IN) :: a(:,:)
    INTEGER, INTENT(IN) :: n,m
    ok=.FALSE.
    IF (ALLOCATED(a)) ok=SIZE(a,1)>=n .AND. SIZE(a,2)>=m
  END FUNCTION

  PURE LOGICAL FUNCTION FitsInt2(a,n,m) RESULT(ok)
    INTEGER(I4B), ALLOCATABLE, INTENT(IN) :: a(:,:)
    INTEGER, INTENT(IN) :: n,m
    ok=.FALSE.
    IF (ALLOCATED(a)) ok=SIZE(a,1)>=n .AND. SIZE(a,2)>=m
  END FUNCTION

  PURE LOGICAL FUNCTION FitsInt1(a,n) RESULT(ok)
    INTEGER(I4B), ALLOCATABLE, INTENT(IN) :: a(:)
    INTEGER, INTENT(IN) :: n
    ok=.FALSE.
    IF (ALLOCATED(a)) ok=SIZE(a)>=n
  END FUNCTION

  PURE SUBROUTINE MakeFactor(index,totalFlag,parameter,nc,ns,nm,allowMineral,isPower,f,ierr)
    INTEGER(I4B), INTENT(IN) :: index,totalFlag,nc,ns,nm
    REAL(DP), INTENT(IN) :: parameter
    LOGICAL, INTENT(IN) :: allowMineral,isPower
    TYPE(AqueousRateFactor), INTENT(OUT) :: f
    INTEGER(I4B), INTENT(OUT) :: ierr

    ierr=LegacyAqueousInvalid
    IF (.NOT.IEEE_IS_FINITE(parameter)) RETURN
    IF (.NOT.isPower) THEN
      IF (parameter<=0.0_DP) RETURN
    END IF
    IF (totalFlag<0 .OR. totalFlag>1) RETURN
    IF (index<0) THEN
      IF (.NOT.allowMineral .OR. totalFlag/=0 .OR. index< -nm) RETURN
      f%Coordinate=AqFactorMineralMolality
      f%Index=-index
    ELSE
      IF (index<1 .OR. index>nc+ns) RETURN
      f%Index=index
      f%Coordinate=AqFactorSpeciesMolality
      IF (totalFlag==1) THEN
        IF (index>nc) RETURN
        f%Coordinate=AqFactorComponentMolality
      END IF
    END IF
    f%Parameter=parameter
    ierr=LegacyAqueousOK
  END SUBROUTINE

  SUBROUTINE CaptureResolvedLegacyAqueousKinetics(ncomp,nspec,nrct,ikin,secondsPerYear, &
       unsupportedChemistry,kinetics,diagnostic,ierr)
    INTEGER(I4B), INTENT(IN) :: ncomp,nspec,nrct,ikin
    REAL(DP), INTENT(IN) :: secondsPerYear
    LOGICAL, INTENT(IN) :: unsupportedChemistry
    TYPE(LegacyAqueousKinetics), INTENT(INOUT) :: kinetics
    TYPE(LegacyAqueousDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyAqueousKinetics) :: work
    INTEGER :: ir,ll,i,j,np,nmon,ninh,nf,kind,allocError
    REAL(DP) :: rate,exponent

    diagnostic%FailedStage='aqueous dimensions or time conversion'
    ierr=LegacyAqueousInvalid
    IF (ncomp<1 .OR. nspec<0 .OR. nrct<0 .OR. ikin<0) RETURN
    IF (.NOT.IEEE_IS_FINITE(secondsPerYear)) RETURN
    IF (secondsPerYear<1.0_DP) RETURN
    IF (unsupportedChemistry) THEN
      diagnostic%FailedStage='unsupported global chemical or kinetic option'
      ierr=LegacyAqueousUnsupported
      RETURN
    END IF
    work%nComponent=ncomp
    work%nSecondary=nspec
    work%nMineral=nrct
    ierr=LegacyAqueousAllocation
    diagnostic%FailedStage='allocate aqueous reaction template'
    ALLOCATE(work%Template(ikin),STAT=allocError)
    IF (allocError/=0) RETURN

    IF (ikin>0) THEN
      ierr=LegacyAqueousInvalid
      diagnostic%FailedStage='legacy aqueous reaction arrays not allocated or too small'
      IF (.NOT.FitsInt1(iaqtype,ikin) .OR. .NOT.FitsInt1(nreactkin,ikin)) RETURN
      IF (.NOT.FitsReal2(mukin,ikin,ncomp)) RETURN
      IF (ALLOCATED(nrad_decay)) THEN
        IF (SIZE(nrad_decay)<ikin) RETURN
        IF (ANY(nrad_decay(:ikin)<0)) RETURN
        IF (ANY(nrad_decay(:ikin)>0)) THEN
          ierr=LegacyAqueousUnsupported
          diagnostic%FailedStage='solid radioactive decay coupling not supported'
          RETURN
        END IF
      END IF
    END IF

    DO ir=1,ikin
      diagnostic%Reaction=ir
      diagnostic%Mechanism=0
      diagnostic%Factor=0
      kind=iaqtype(ir)
      diagnostic%FailedStage='unsupported aqueous rate type (including biomass)'
      ierr=LegacyAqueousUnsupported
      IF (.NOT.ANY(kind==[AqueousRateTST,AqueousRateMonod,AqueousRatePower3,AqueousRatePower4])) RETURN
      np=nreactkin(ir)
      ierr=LegacyAqueousInvalid
      diagnostic%FailedStage='invalid active mechanism count or dimensions'
      IF (np<1) RETURN
      IF (kind/=AqueousRateTST .AND. np/=1) RETURN ! legacy reader permits single path here
      IF (.NOT.FitsReal2(ratek,np,ir) .OR. .NOT.FitsReal2(actk,np,ir)) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(mukin(ir,:ncomp)))) RETURN
      IF (kind==AqueousRatePower4) THEN
        ! Require explicit resolved decay metadata, not an absent array.
        IF (.NOT.FitsInt1(nrad_decay,ir)) RETURN
      END IF

      ASSOCIATE(a=>work%Template(ir))
        a%RateType=kind
        ierr=LegacyAqueousAllocation
        diagnostic%FailedStage='allocate active mechanisms'
        ALLOCATE(a%Stoich(ncomp),a%Mechanism(np),STAT=allocError)
        IF (allocError/=0) RETURN
        a%Stoich=mukin(ir,:ncomp)
        IF (kind==AqueousRateTST) THEN
          ierr=LegacyAqueousInvalid
          diagnostic%FailedStage='missing or invalid aqueous log10 equilibrium constant'
          IF (.NOT.ALLOCATED(keqkin)) RETURN
          IF (SIZE(keqkin)<ir) RETURN
          IF (.NOT.IEEE_IS_FINITE(keqkin(ir))) RETURN
          a%Log10K=keqkin(ir)
        END IF

        DO ll=1,np
          diagnostic%Mechanism=ll
          diagnostic%Factor=0
          ierr=LegacyAqueousInvalid
          diagnostic%FailedStage='invalid linear rate or activation energy'
          rate=ratek(ll,ir)
          IF (.NOT.ALL(IEEE_IS_FINITE([rate,actk(ll,ir)]))) RETURN
          IF (rate<0.0_DP) RETURN ! signed constants not in the current kernel contract
          a%Mechanism(ll)%Rate25=rate/secondsPerYear
          a%Mechanism(ll)%ActivationKcalMol=actk(ll,ir)
          IF (kind==AqueousRateMonod) CYCLE

          diagnostic%FailedStage='invalid concentration power array dimensions'
          IF (.NOT.ALLOCATED(dependk) .OR. .NOT.ALLOCATED(itot)) RETURN
          IF (ANY(SHAPE(dependk)<[ncomp,ll,ir]) .OR. ANY(SHAPE(itot)<[ncomp,ll,ir])) RETURN
          IF (.NOT.ALL(IEEE_IS_FINITE(dependk(:ncomp,ll,ir)))) RETURN
          nf=COUNT(dependk(:ncomp,ll,ir)/=0.0_DP)
          ierr=LegacyAqueousAllocation
          diagnostic%FailedStage='allocate active concentration powers'
          ALLOCATE(a%Mechanism(ll)%Power(nf),STAT=allocError)
          IF (allocError/=0) RETURN
          j=0
          DO i=1,ncomp
            exponent=dependk(i,ll,ir)
            IF (exponent==0.0_DP) CYCLE
            j=j+1
            diagnostic%Factor=j
            diagnostic%FailedStage='invalid resolved concentration power'
            CALL MakeFactor(i,itot(i,ll,ir),exponent,ncomp,nspec,nrct,.FALSE.,.TRUE., &
                 a%Mechanism(ll)%Power(j),ierr)
            IF (ierr/=LegacyAqueousOK) RETURN
          END DO
        END DO

        IF (kind==AqueousRateMonod) THEN
          diagnostic%Mechanism=1
          diagnostic%Factor=0
          ierr=LegacyAqueousInvalid
          diagnostic%FailedStage='invalid active Monod/inhibition count or dimensions'
          IF (.NOT.FitsInt1(direction_kin,ir) .OR. .NOT.FitsInt1(nmonodaq,ir) .OR. &
              .NOT.FitsInt1(ninhibitaq,ir)) RETURN
          a%Direction=direction_kin(ir)
          nmon=nmonodaq(ir)
          ninh=ninhibitaq(ir)
          IF (nmon<1 .OR. ninh<0) RETURN
          IF (.NOT.FitsInt2(imonodaq,nmon,ir) .OR. .NOT.FitsInt2(itot_monodaq,nmon,ir) .OR. &
              .NOT.FitsReal2(halfsataq,nmon,ir)) RETURN
          IF (ninh>0) THEN
            IF (.NOT.FitsInt2(inhibitaq,ninh,ir) .OR. .NOT.FitsInt2(itot_inhibitaq,ninh,ir) .OR. &
                .NOT.FitsReal2(rinhibitaq,ninh,ir)) RETURN
          END IF
          ierr=LegacyAqueousAllocation
          diagnostic%FailedStage='allocate active Monod and inhibition factors'
          ALLOCATE(a%Monod(nmon),a%Inhibit(ninh),STAT=allocError)
          IF (allocError/=0) RETURN
          DO j=1,nmon
            diagnostic%Factor=j
            diagnostic%FailedStage='invalid resolved Monod substrate'
            CALL MakeFactor(imonodaq(j,ir),itot_monodaq(j,ir),halfsataq(j,ir),ncomp,nspec,nrct, &
                 .FALSE.,.FALSE.,a%Monod(j),ierr)
            IF (ierr/=LegacyAqueousOK) RETURN
          END DO
          DO j=1,ninh
            diagnostic%Factor=j
            diagnostic%FailedStage='invalid resolved inhibition factor'
            CALL MakeFactor(inhibitaq(j,ir),itot_inhibitaq(j,ir),rinhibitaq(j,ir),ncomp,nspec,nrct, &
                 .TRUE.,.FALSE.,a%Inhibit(j),ierr)
            IF (ierr/=LegacyAqueousOK) RETURN
          END DO
        END IF
      END ASSOCIATE
    END DO
    work%Ready=.TRUE.
    kinetics=work
    diagnostic=LegacyAqueousDiagnostic()
    ierr=LegacyAqueousOK
  END SUBROUTINE

  SUBROUTINE MapLegacyCellAqueousKinetics(kinetics,minerals,reactions,diagnostic,ierr)
    TYPE(LegacyAqueousKinetics), INTENT(IN) :: kinetics
    TYPE(CellMineralInventory), INTENT(IN) :: minerals(:)
    TYPE(AqueousKineticReaction), ALLOCATABLE, INTENT(INOUT) :: reactions(:)
    TYPE(LegacyAqueousDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(AqueousKineticReaction), ALLOCATABLE :: work(:)
    INTEGER :: ir,j,m,allocError
    REAL(DP) :: v,vm

    ierr=LegacyAqueousInvalid
    diagnostic%FailedStage='aqueous kinetic template or mineral inventory not ready'
    IF (.NOT.kinetics%Ready .OR. .NOT.ALLOCATED(kinetics%Template)) RETURN
    IF (SIZE(minerals)/=kinetics%nMineral) RETURN
    ierr=LegacyAqueousAllocation
    ALLOCATE(work(SIZE(kinetics%Template)),STAT=allocError)
    IF (allocError/=0) RETURN
    work=kinetics%Template
    DO ir=1,SIZE(work)
      IF (.NOT.ALLOCATED(work(ir)%Inhibit)) CYCLE
      DO j=1,SIZE(work(ir)%Inhibit)
        ASSOCIATE(f=>work(ir)%Inhibit(j))
          IF (f%Coordinate/=AqFactorMineralMolality) CYCLE
          diagnostic%Reaction=ir
          diagnostic%Factor=j
          diagnostic%FailedStage='invalid accepted mineral inhibitor inventory'
          ierr=LegacyAqueousInvalid
          m=f%Index
          IF (m<1 .OR. m>SIZE(minerals)) RETURN
          v=minerals(m)%OldVolumeFraction
          vm=minerals(m)%MolarVolume
          IF (.NOT.ALL(IEEE_IS_FINITE([v,vm]))) RETURN
          IF (v<0.0_DP .OR. v>1.0_DP .OR. vm<=0.0_DP) RETURN
          IF (vm<1.0_DP) THEN
            IF (v>HUGE(v)*vm) RETURN
          END IF
          f%FixedValue=v/vm ! mol mineral / m3 bulk; NOT molality yet
        END ASSOCIATE
      END DO
    END DO
    CALL MOVE_ALLOC(work,reactions)
    ierr=LegacyAqueousOK
    diagnostic=LegacyAqueousDiagnostic()
  END SUBROUTINE

  SUBROUTINE MapLegacyGridAqueousKinetics(kinetics,g,diagnostic,ierr)
    TYPE(LegacyAqueousKinetics), INTENT(IN) :: kinetics
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(LegacyAqueousDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellAqueousMap), ALLOCATABLE :: work(:)
    TYPE(CellMineralInventory) :: noMinerals(0)
    INTEGER :: i,allocError

    ierr=LegacyAqueousInvalid
    diagnostic%FailedStage='grid or aqueous template not ready'
    IF (.NOT.kinetics%Ready .OR. .NOT.ALLOCATED(g%Cell)) RETURN
    ierr=LegacyAqueousAllocation
    ALLOCATE(work(SIZE(g%Cell)),STAT=allocError)
    IF (allocError/=0) RETURN
    DO i=1,SIZE(g%Cell)
      diagnostic%Cell=i
      diagnostic%FailedStage='grid aqueous chemistry dimensions not ready'
      ierr=LegacyAqueousInvalid
      IF (.NOT.ALLOCATED(g%Cell(i)%Chemistry%AqStoich)) RETURN
      IF (ANY(SHAPE(g%Cell(i)%Chemistry%AqStoich)/=[kinetics%nSecondary,kinetics%nComponent])) RETURN
      IF (ALLOCATED(g%Cell(i)%Minerals%Mineral)) THEN
        CALL MapLegacyCellAqueousKinetics(kinetics,g%Cell(i)%Minerals%Mineral,work(i)%Reaction,diagnostic,ierr)
      ELSE
        CALL MapLegacyCellAqueousKinetics(kinetics,noMinerals,work(i)%Reaction,diagnostic,ierr)
      END IF
      IF (ierr/=LegacyAqueousOK) THEN
        diagnostic%Cell=i
        RETURN
      END IF
    END DO
    DO i=1,SIZE(g%Cell)
      CALL MOVE_ALLOC(work(i)%Reaction,g%Cell(i)%Aqueous)
    END DO
    diagnostic=LegacyAqueousDiagnostic()
    ierr=LegacyAqueousOK
  END SUBROUTINE
END MODULE MultiphaseLegacyAqueousKinetics
