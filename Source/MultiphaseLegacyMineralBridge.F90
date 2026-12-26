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

MODULE MultiphaseLegacyMineralBridge
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE mineral, ONLY: nreactmin,mintype,volmol,mumin,alnk,rate0,ea,imintype,kcrossaff, &
       AffinityDepend1,AffinityDepend2,AffinityDepend3,MineralAssociate,LocalEquilibrium, &
       ndepend,idepend,itot_min,depend,ndependex,ndependsurf, &
       nmonod,imonod,itot_monod,kmonod,halfsat,ninhibit,inhibit,itot_inhibit,rinhibit, &
       npassivate,passivate,rpassivate,HyperbolicInhibition
  USE concentration, ONLY: as1
  USE MultiphaseReactionKinetics, ONLY: RateTST,RateMonod,RateIrreversible,RatePrecipitationOnly, &
       RateDissolutionOnly,RateTSTInhibition,RateTSTPassivation
  USE MultiphaseLegacyKinetics, ONLY: LegacyKineticTerm,LegacyMineralPath,LegacyMineralKinetics, &
       LegacyKineticsDiagnostic,LegacyKineticsOK,LegacyKineticsInvalid,LegacyKineticsUnsupported, &
       LegacyKineticsAllocation,LegacyRateLinearSI,ImportLegacyMineralKinetics
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: CaptureResolvedLegacyMineralKinetics

  ! Read-only adapter for actual legacy module arrays, not a second parser.
  !
  ! Call only AFTER read98 AND StartTope's name-resolution block for
  ! secondary, exchange and surface dependencies. Normally at end of
  ! StartTope, after REALLOCATE, before the first multiphase timestep.
  ! Do not call while read_minkin is still reading log10(rate).
  !
  ! read98:
  !   yrsec = 1.0/secyr
  !   rate0(ll,k) = 10**(rate0(ll,k))/yrsec
  ! Thus stored rate0 = mol/m2/YEAR. New timestep and rate units: seconds.
  ! Convert exactly once by dividing by the SAME secyr constant.
  ! Activation energy [kcal/mol] and volmol [m3/mol] already use the
  ! required convention; do not rescale those. Raw alnk/as1 are copied
  ! before any sign or ln(10) conversion; use caller's thermochemistry fit
  ! selection consistently for aqueous species, gas and minerals.
  !
  ! Unsupported options detected explicitly: biomass, association,
  ! local equilibrium, nucleation, self-mineral Monod, exchange/surface
  ! factors and hyperbolic inhibition. The caller is also responsible for
  ! rejecting unsupported global features (isotopes, mineral-freeze
  ! spinup, pressure-corrected/special affinity models, etc.).
  ! The resulting template has no spatial inventories. Use the already
  ! verified MapLegacyGridMinerals to attach them afterward.

CONTAINS

  PURE LOGICAL FUNCTION Covers2(a,np,k) RESULT(ok)
    INTEGER(I4B), ALLOCATABLE, INTENT(IN) :: a(:,:)
    INTEGER, INTENT(IN) :: np,k
    ok=.FALSE.
    IF (.NOT.ALLOCATED(a)) RETURN
    ok=SIZE(a,1)>=np .AND. SIZE(a,2)>=k
  END FUNCTION

  PURE LOGICAL FUNCTION Covers2Real(a,np,k) RESULT(ok)
    REAL(DP), ALLOCATABLE, INTENT(IN) :: a(:,:)
    INTEGER, INTENT(IN) :: np,k
    ok=.FALSE.
    IF (.NOT.ALLOCATED(a)) RETURN
    ok=SIZE(a,1)>=np .AND. SIZE(a,2)>=k
  END FUNCTION

  PURE LOGICAL FUNCTION CountFits(a,n,np,k) RESULT(ok)
    INTEGER(I4B), ALLOCATABLE, INTENT(IN) :: a(:,:,:)
    INTEGER, INTENT(IN) :: n,np,k
    ok=.FALSE.
    IF (.NOT.ALLOCATED(a)) RETURN
    ok=n>=0 .AND. SIZE(a,1)>=n .AND. SIZE(a,2)>=np .AND. SIZE(a,3)>=k
  END FUNCTION

  PURE LOGICAL FUNCTION CountFitsReal(a,n,np,k) RESULT(ok)
    REAL(DP), ALLOCATABLE, INTENT(IN) :: a(:,:,:)
    INTEGER, INTENT(IN) :: n,np,k
    ok=.FALSE.
    IF (.NOT.ALLOCATED(a)) RETURN
    ok=n>=0 .AND. SIZE(a,1)>=n .AND. SIZE(a,2)>=np .AND. SIZE(a,3)>=k
  END FUNCTION

  SUBROUTINE ReadTerms(n,np,k,indices,parameters,terms,ierr,flags)
    INTEGER, INTENT(IN) :: n,np,k
    INTEGER(I4B), ALLOCATABLE, INTENT(IN) :: indices(:,:,:)
    REAL(DP), ALLOCATABLE, INTENT(IN) :: parameters(:,:,:)
    TYPE(LegacyKineticTerm), ALLOCATABLE, INTENT(OUT) :: terms(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B), ALLOCATABLE, OPTIONAL, INTENT(IN) :: flags(:,:,:)
    INTEGER :: j,flag,allocError
    ierr=LegacyKineticsInvalid
    IF (n<0) RETURN
    IF (n>0) THEN
      IF (.NOT.CountFits(indices,n,np,k) .OR. .NOT.CountFitsReal(parameters,n,np,k)) RETURN
      IF (PRESENT(flags)) THEN
        IF (.NOT.CountFits(flags,n,np,k)) RETURN
      END IF
    END IF
    ierr=LegacyKineticsAllocation
    ALLOCATE(terms(n),STAT=allocError)
    IF (allocError/=0) RETURN
    DO j=1,n
      flag=0
      IF (PRESENT(flags)) flag=flags(j,np,k)
      terms(j)=LegacyKineticTerm(indices(j,np,k),flag,parameters(j,np,k))
    END DO
    ierr=LegacyKineticsOK
  END SUBROUTINE

  SUBROUTINE CaptureResolvedLegacyMineralKinetics(ncomp,nspec,ngas,nrct,secondsPerYear,useKFit, &
       unsupportedChemistry,kinetics,diagnostic,ierr)
    INTEGER(I4B), INTENT(IN) :: ncomp,nspec,ngas,nrct
    REAL(DP), INTENT(IN) :: secondsPerYear ! REAL(secyr,DP), legacy params
    LOGICAL, INTENT(IN) :: useKFit,unsupportedChemistry
    TYPE(LegacyMineralKinetics), INTENT(INOUT) :: kinetics
    TYPE(LegacyKineticsDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(LegacyMineralPath), ALLOCATABLE :: paths(:,:)
    REAL(DP), ALLOCATABLE :: stoich(:,:,:),rawK(:),fit(:,:),vm(:)
    INTEGER(I4B), ALLOCATABLE :: counts(:),types(:)
    LOGICAL, ALLOCATABLE :: associatedMinerals(:),equilibriumMinerals(:)
    INTEGER :: npmax,totalPaths,np,k,n,kind,nfit,allocError
    LOGICAL :: fitEnabled

    ierr=LegacyKineticsInvalid
    diagnostic%FailedStage='legacy dimensions or time-unit conversion'
    IF (ncomp<1 .OR. nspec<0 .OR. ngas<0 .OR. nrct<0) RETURN
    IF (.NOT.IEEE_IS_FINITE(secondsPerYear)) RETURN
    IF (secondsPerYear<1.0_DP) RETURN
    IF (unsupportedChemistry) THEN
      ierr=LegacyKineticsUnsupported
      diagnostic%FailedStage='unsupported legacy global chemical/kinetic option'
      RETURN
    END IF

    ierr=LegacyKineticsAllocation
    ALLOCATE(counts(nrct),vm(nrct),types(nrct),associatedMinerals(nrct),equilibriumMinerals(nrct),STAT=allocError)
    IF (allocError/=0) RETURN
    npmax=0
    totalPaths=0
    IF (nrct>0) THEN
      ierr=LegacyKineticsInvalid
      diagnostic%FailedStage='legacy mineral arrays not allocated or not sized'
      IF (.NOT.ALLOCATED(nreactmin) .OR. .NOT.ALLOCATED(volmol) .OR. .NOT.ALLOCATED(mintype) .OR. &
          .NOT.ALLOCATED(MineralAssociate) .OR. .NOT.ALLOCATED(LocalEquilibrium)) RETURN
      IF (MIN(SIZE(nreactmin),SIZE(volmol),SIZE(mintype),SIZE(MineralAssociate),SIZE(LocalEquilibrium))<nrct) RETURN
      counts=nreactmin(:nrct)
      vm=volmol(:nrct)
      types=mintype(:nrct)
      associatedMinerals=MineralAssociate(:nrct)
      equilibriumMinerals=LocalEquilibrium(:nrct)
      IF (ANY(counts<0)) RETURN
      npmax=MAXVAL(counts)
      IF (.NOT.ALLOCATED(mumin)) RETURN
      IF (SIZE(mumin,1)<npmax .OR. SIZE(mumin,2)<nrct .OR. SIZE(mumin,3)<ncomp) RETURN
      totalPaths=SUM(counts)
    END IF

    fitEnabled=useKFit .AND. totalPaths>0
    nfit=0
    IF (fitEnabled) nfit=nspec+ngas+totalPaths
    ierr=LegacyKineticsAllocation
    diagnostic%FailedStage='allocate active kinetic-array snapshot'
    ALLOCATE(paths(npmax,nrct),stoich(npmax,nrct,ncomp),rawK(totalPaths),fit(nfit,5),STAT=allocError)
    IF (allocError/=0) RETURN
    rawK=0.0_DP
    fit=0.0_DP
    IF (nrct>0) THEN
      ! Copy ACTIVE paths only. Unused allocation capacity in legacy
      ! mumin may be uninitialized; it must not affect this importer.
      stoich=0.0_DP
      DO k=1,nrct
        IF (counts(k)>0) stoich(:counts(k),k,:)=mumin(:counts(k),k,:ncomp)
      END DO
    END IF
    ierr=LegacyKineticsInvalid
    diagnostic%FailedStage='raw mineral equilibrium constant arrays'
    IF (totalPaths>0) THEN
      IF (fitEnabled) THEN
        IF (.NOT.ALLOCATED(as1)) RETURN
        IF (SIZE(as1,1)<nfit .OR. SIZE(as1,2)<5) RETURN
        ! Only mineral rows are consumed by the kinetic importer.
        fit(nspec+ngas+1:nfit,:)=as1(nspec+ngas+1:nfit,:5)
      ELSE
        IF (.NOT.ALLOCATED(alnk)) RETURN
        IF (SIZE(alnk)<totalPaths) RETURN
        rawK=alnk(:totalPaths)
      END IF
    END IF

    DO k=1,nrct
      diagnostic%Mineral=k
      DO np=1,counts(k)
        diagnostic%Path=np
        diagnostic%FailedStage='resolved legacy pathway metadata'
        ierr=LegacyKineticsInvalid
        IF (.NOT.Covers2(imintype,np,k) .OR. .NOT.Covers2(kcrossaff,np,k) .OR. &
            .NOT.Covers2Real(rate0,np,k) .OR. .NOT.Covers2Real(ea,np,k) .OR. &
            .NOT.Covers2Real(AffinityDepend1,np,k) .OR. .NOT.Covers2Real(AffinityDepend2,np,k) .OR. &
            .NOT.Covers2Real(AffinityDepend3,np,k)) RETURN
        ! These two counters are allocated/resolved later in StartTope.
        ! Their absence means that capture was attempted too early.
        IF (.NOT.Covers2(ndependex,np,k) .OR. .NOT.Covers2(ndependsurf,np,k)) RETURN
        IF (.NOT.IEEE_IS_FINITE(rate0(np,k))) RETURN
        IF (rate0(np,k)<0.0_DP) RETURN
        IF (.NOT.IEEE_IS_FINITE(ea(np,k))) RETURN
        ASSOCIATE(p=>paths(np,k))
          kind=imintype(np,k)
          p%RateType=kind
          p%CrossAffinityMineral=kcrossaff(np,k)
          p%Rate0=rate0(np,k)/secondsPerYear
          p%ActivationKcalMol=ea(np,k)
          p%Affinity=[AffinityDepend1(np,k),AffinityDepend2(np,k),AffinityDepend3(np,k)]
          p%ExchangeDependenceCount=ndependex(np,k)
          p%SurfaceDependenceCount=ndependsurf(np,k)
          IF (ALLOCATED(HyperbolicInhibition)) THEN
            IF (SIZE(HyperbolicInhibition,1)<np .OR. SIZE(HyperbolicInhibition,2)<k) RETURN
            p%UnsupportedOption=HyperbolicInhibition(np,k)
          END IF
          ierr=LegacyKineticsUnsupported
          diagnostic%FailedStage='unsupported resolved mineral pathway'
          IF (.NOT.ANY(kind==[RateTST,RateMonod,RateIrreversible,RatePrecipitationOnly, &
               RateDissolutionOnly,RateTSTInhibition,RateTSTPassivation])) RETURN
          IF (p%ExchangeDependenceCount/=0 .OR. p%SurfaceDependenceCount/=0 .OR. p%UnsupportedOption) RETURN

          ierr=LegacyKineticsInvalid
          diagnostic%FailedStage='resolved activity dependence'
          IF (kind/=RateMonod) THEN
            IF (.NOT.Covers2(ndepend,np,k)) RETURN
            CALL ReadTerms(ndepend(np,k),np,k,idepend,depend,p%Power,ierr,itot_min)
            IF (ierr/=LegacyKineticsOK) RETURN
          END IF
          IF (kind==RateMonod) THEN
            diagnostic%FailedStage='resolved Monod dependence'
            ierr=LegacyKineticsInvalid
            IF (.NOT.Covers2(nmonod,np,k)) RETURN
            n=nmonod(np,k)
            IF (n<0) RETURN
            IF (n>0) THEN
              IF (.NOT.CountFits(kmonod,n,np,k)) RETURN
              IF (ANY(kmonod(:n,np,k)/=0)) THEN
                ierr=LegacyKineticsUnsupported
                diagnostic%FailedStage='self-mineral Monod not yet implemented'
                RETURN
              END IF
            END IF
            CALL ReadTerms(n,np,k,imonod,halfsat,p%Monod,ierr,itot_monod)
            IF (ierr/=LegacyKineticsOK) RETURN
          END IF
          IF (kind==RateMonod .OR. kind==RateTSTInhibition) THEN
            diagnostic%FailedStage='resolved chemical inhibition'
            ierr=LegacyKineticsInvalid
            IF (.NOT.Covers2(ninhibit,np,k)) RETURN
            CALL ReadTerms(ninhibit(np,k),np,k,inhibit,rinhibit,p%Inhibit,ierr,itot_inhibit)
            IF (ierr/=LegacyKineticsOK) RETURN
          END IF
          IF (kind==RateTSTPassivation) THEN
            diagnostic%FailedStage='resolved mineral passivation'
            ierr=LegacyKineticsInvalid
            IF (.NOT.Covers2(npassivate,np,k)) RETURN
            CALL ReadTerms(npassivate(np,k),np,k,passivate,rpassivate,p%Passivate,ierr)
            IF (ierr/=LegacyKineticsOK) RETURN
          END IF
        END ASSOCIATE
      END DO
    END DO

    CALL ImportLegacyMineralKinetics(counts,stoich,rawK,fit,nspec,ngas,fitEnabled,LegacyRateLinearSI, &
         vm,types,associatedMinerals,equilibriumMinerals,paths,.FALSE.,kinetics,diagnostic,ierr)
  END SUBROUTINE
END MODULE MultiphaseLegacyMineralBridge
