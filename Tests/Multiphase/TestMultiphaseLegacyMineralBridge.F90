PROGRAM TestMultiphaseLegacyMineralBridge
  USE crunchtype, ONLY: DP,I4B
  USE mineral, ONLY: nreactmin,mintype,volmol,mumin,alnk,rate0,ea,imintype,kcrossaff, &
       AffinityDepend1,AffinityDepend2,AffinityDepend3,MineralAssociate,LocalEquilibrium, &
       ndepend,idepend,itot_min,depend,ndependex,ndependsurf, &
       nmonod,imonod,itot_monod,kmonod,halfsat,ninhibit,inhibit,itot_inhibit,rinhibit, &
       npassivate,passivate,rpassivate,HyperbolicInhibition
  USE concentration, ONLY: as1
  USE MultiphaseCellReactions, ONLY: CellReactionData,FactorActivity,FactorComponentMolality, &
       FactorSpeciesMolality,FactorOldMineralVolume
  USE MultiphaseLegacyKinetics, ONLY: LegacyMineralKinetics,LegacyKineticsDiagnostic, &
       LegacyKineticsOK,LegacyKineticsInvalid,LegacyKineticsUnsupported,MapLegacyCellMinerals
  USE MultiphaseLegacyMineralBridge
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: nc=4,ns=2,ng=3,nm=3,npmax=2,nr=5
  INTEGER, PARAMETER :: capM=nm+1,capP=npmax+1,capTerm=4
  REAL(DP), PARAMETER :: secondsPerYear=31557600.0_DP
  REAL(DP), PARAMETER :: expectedRates(nr)=[1.0E-5_DP,2.0E-6_DP,3.0E-7_DP,4.0E-8_DP,5.0E-9_DP]
  TYPE(LegacyMineralKinetics) :: kin,fitKin,empty
  TYPE(LegacyKineticsDiagnostic) :: d
  TYPE(CellReactionData) :: b
  REAL(DP) :: rawRateSaved(capP,capM),vol(nm),area(nm)
  REAL(DP) :: errorMax
  INTEGER(I4B) :: ierr,iarea(nm)
  INTEGER :: k,np,j

  ! Instantiate the actual legacy modules, with spare array capacity.
  ! No hand-built LegacyMineralPath records. This test exercises exactly
  ! the path that will receive initialized read98/StartTope variables.
  ALLOCATE(nreactmin(capM),mintype(capM),volmol(capM),MineralAssociate(capM),LocalEquilibrium(capM))
  ALLOCATE(mumin(capP,capM,nc+2),alnk(nr+3),as1(ns+ng+nr+3,5))
  ALLOCATE(rate0(capP,capM),ea(capP,capM),imintype(capP,capM),kcrossaff(capP,capM), &
       AffinityDepend1(capP,capM),AffinityDepend2(capP,capM),AffinityDepend3(capP,capM), &
       HyperbolicInhibition(capP,capM))
  ALLOCATE(ndepend(capP,capM),ndependex(capP,capM),ndependsurf(capP,capM), &
       nmonod(capP,capM),ninhibit(capP,capM),npassivate(capP,capM))
  ALLOCATE(idepend(capTerm,capP,capM),itot_min(capTerm,capP,capM),depend(capTerm,capP,capM), &
       imonod(capTerm,capP,capM),kmonod(capTerm,capP,capM),itot_monod(capTerm,capP,capM), &
       halfsat(capTerm,capP,capM),inhibit(capTerm,capP,capM),itot_inhibit(capTerm,capP,capM), &
       rinhibit(capTerm,capP,capM),passivate(capTerm,capP,capM),rpassivate(capTerm,capP,capM))
  nreactmin=[2_I4B,2_I4B,1_I4B,-999_I4B] ! unused mineral capacity invalid on purpose
  mintype=[0_I4B,0_I4B,0_I4B,-999_I4B]
  volmol=[3.0E-5_DP,4.0E-5_DP,5.0E-5_DP,-1.0_DP]
  MineralAssociate=.FALSE.
  LocalEquilibrium=.FALSE.
  mumin=-999.0_DP
  alnk=-999.0_DP
  alnk(:nr)=[1.2_DP,7.0_DP,2.3_DP,8.0_DP,3.4_DP]
  as1=-999.0_DP
  DO j=1,nr
    as1(ns+ng+j,:)=[0.1_DP*j,alnk(j),0.001_DP*j,2.0_DP*j,5.0_DP*j]
  END DO
  rate0=-999.0_DP
  imintype=-999
  ea=5.0_DP
  kcrossaff=0
  AffinityDepend1=1.0_DP
  AffinityDepend2=1.0_DP
  AffinityDepend3=1.0_DP
  HyperbolicInhibition=.FALSE.
  ndepend=0
  ndependex=0
  ndependsurf=0
  nmonod=0
  ninhibit=0
  npassivate=0
  idepend=-999
  itot_min=-999
  depend=-999.0_DP
  imonod=-999
  kmonod=-999
  itot_monod=-999
  halfsat=-999.0_DP
  inhibit=-999
  itot_inhibit=-999
  rinhibit=-999.0_DP
  passivate=-999
  rpassivate=-999.0_DP

  j=0
  DO k=1,nm
    DO np=1,nreactmin(k)
      j=j+1
      ! Exactly the read98 conversion: convert the parsed log10(SI rate)
      ! to a linear rate using the legacy seconds-per-year constant.
      rate0(np,k)=10.0_DP**LOG10(expectedRates(j))/(1.0_DP/secondsPerYear)
      mumin(np,k,:nc)=[0.2_DP*j,2.0_DP,1.0_DP,0.0_DP]
    END DO
  END DO
  rawRateSaved=rate0
  imintype(1,1)=1
  imintype(2,1)=12
  imintype(1,2)=13
  imintype(2,2)=2
  imintype(1,3)=3
  kcrossaff(1,2)=1
  AffinityDepend1(2,1)=1.5_DP
  AffinityDepend2(2,1)=0.8_DP
  ndepend(1,1)=2
  idepend(:2,1,1)=[2_I4B,3_I4B]
  itot_min(:2,1,1)=[0_I4B,1_I4B]
  depend(:2,1,1)=[0.5_DP,-0.2_DP]
  ninhibit(2,1)=1
  inhibit(1,2,1)=nc+1
  itot_inhibit(1,2,1)=0
  rinhibit(1,2,1)=0.1_DP
  npassivate(1,2)=1
  passivate(1,1,2)=1
  rpassivate(1,1,2)=0.05_DP
  nmonod(2,2)=1
  imonod(1,2,2)=3
  kmonod(1,2,2)=0
  itot_monod(1,2,2)=1
  halfsat(1,2,2)=0.02_DP
  ninhibit(2,2)=1
  inhibit(1,2,2)=nc+2
  itot_inhibit(1,2,2)=0
  rinhibit(1,2,2)=0.08_DP

  CALL capture(.FALSE.,kin)
  CALL require(ierr==LegacyKineticsOK .AND. kin%Ready,'capture legacy mineral arrays')
  CALL require(kin%nMineral==nm .AND. kin%nPath==nr .AND. kin%nComponent==nc,'active dimensions')
  CALL require(ALL(kin%Template%Mechanism%EquilibriumIndex==[1,1,1,3,5]),'resolved cross-affinity and offsets')
  CALL require(ALL(kin%Template%Stoich(3,:)==mumin(1,2,:nc)),'active original stoichiometry')
  CALL require(ALL(kin%Template%Mineral%MolarVolume==volmol(:nm)),'molar volume already SI')
  CALL require(ALL(kin%Template%Log10K==alnk(:nr)),'raw log10K constants')
  errorMax=0.0_DP
  DO j=1,nr
    errorMax=MAX(errorMax,ABS(kin%Template%Mechanism(j)%Law%Rate25/expectedRates(j)-1.0_DP))
    CALL require(kin%Template%Mechanism(j)%Law%ActivationKcalMol==5.0_DP,'Ea not rescaled')
  END DO
  CALL require(errorMax<1.0E-12_DP,'undo legacy per-year scaling exactly once')
  CALL require(ALL(rate0==rawRateSaved),'legacy rate array unchanged')
  CALL require(kin%Template%Mechanism(1)%Power(1)%Coordinate==FactorActivity,'water activity power')
  CALL require(kin%Template%Mechanism(1)%Power(2)%Coordinate==FactorComponentMolality,'total-component power')
  CALL require(kin%Template%Mechanism(1)%Power(2)%Parameter==-0.2_DP,'signed power')
  CALL require(kin%Template%Mechanism(2)%Inhibit(1)%Coordinate==FactorSpeciesMolality,'resolved inhibition')
  CALL require(kin%Template%Mechanism(3)%Inhibit(1)%Coordinate==FactorOldMineralVolume,'resolved passivation')
  CALL require(kin%Template%Mechanism(4)%Monod(1)%Coordinate==FactorComponentMolality,'resolved total Monod')
  CALL require(kin%Template%Mechanism(4)%Inhibit(1)%Index==nc+2,'resolved Monod inhibition')
  CALL require(kin%Template%Mechanism(2)%Law%Affinity1==1.5_DP,'affinity exponent retained')

  CALL capture(.TRUE.,fitKin)
  CALL require(ierr==LegacyKineticsOK .AND. fitKin%Template%UseEquilibriumFit,'temperature-fit capture')
  CALL require(ALL(fitKin%Template%Fit==as1(ns+ng+1:ns+ng+nr,:)),'raw temperature-fit offsets')
  ! The real-array snapshot connects to the already verified spatial map.
  vol=[0.05_DP,0.0_DP,0.15_DP]
  area=[12.0_DP,4.0_DP,1.0_DP]
  iarea=0
  CALL MapLegacyCellMinerals(kin,vol,area,area,vol,vol,iarea,1.0_DP,.FALSE.,b,d,ierr)
  CALL require(ierr==LegacyKineticsOK,'attach captured database to cell')
  CALL require(ALL(b%Mineral%OldVolumeFraction==vol),'spatial inventory')

  ! Reject unresolved, unsupported or wrongly scaled input, with prior
  ! valid capture unchanged. No reallocations of the legacy global data.
  ndepend(1,1)=capTerm+1
  CALL capture(.FALSE.,kin)
  CALL require(ierr==LegacyKineticsInvalid .AND. d%Mineral==1 .AND. d%Path==1,'factor bounds')
  ndepend(1,1)=2
  rate0(1,1)=-5.0_DP
  CALL capture(.FALSE.,kin)
  CALL require(ierr==LegacyKineticsInvalid,'reject raw negative log where linear rate expected')
  rate0(1,1)=rawRateSaved(1,1)
  ndependex(1,1)=1
  CALL capture(.FALSE.,kin)
  CALL require(ierr==LegacyKineticsUnsupported,'exchange activity rejected')
  ndependex(1,1)=0
  HyperbolicInhibition(1,1)=.TRUE.
  CALL capture(.FALSE.,kin)
  CALL require(ierr==LegacyKineticsUnsupported,'hyperbolic inhibition rejected')
  HyperbolicInhibition(1,1)=.FALSE.
  kmonod(1,2,2)=1
  CALL capture(.FALSE.,kin)
  CALL require(ierr==LegacyKineticsUnsupported,'self-mineral Monod rejected')
  kmonod(1,2,2)=0
  CALL require(kin%Ready .AND. kin%nPath==nr,'prior kinetic template retained')
  CALL require(ABS(kin%Template%Mechanism(1)%Law%Rate25/expectedRates(1)-1.0_DP)<1.0E-12_DP,'rollback')
  CALL require(ALL(rate0==rawRateSaved),'all legacy rate data unchanged')

  ! No-mineral cases are important for advection, diffusion and speciation.
  CALL CaptureResolvedLegacyMineralKinetics(nc,ns,ng,0_I4B,secondsPerYear,.TRUE.,.FALSE.,empty,d,ierr)
  CALL require(ierr==LegacyKineticsOK .AND. empty%Ready,'capture empty mineral model')
  CALL require(empty%nMineral==0 .AND. empty%nPath==0,'empty path arrays')

  WRITE(*,'(A,ES12.4)') 'Maximum relative SI rate conversion error: ',errorMax
  WRITE(*,'(A)') 'PASS: read98 rate conversion, active array capture, resolved factors, equilibrium rows and rollback.'

CONTAINS
  SUBROUTINE capture(useFit,k)
    LOGICAL, INTENT(IN) :: useFit
    TYPE(LegacyMineralKinetics), INTENT(INOUT) :: k
    CALL CaptureResolvedLegacyMineralKinetics(nc,ns,ng,nm,secondsPerYear,useFit,.FALSE.,k,d,ierr)
    IF (ierr/=LegacyKineticsOK) WRITE(*,*) 'Capture diagnostic: ',ierr,TRIM(d%FailedStage),d%Mineral,d%Path,d%Term
  END SUBROUTINE

  SUBROUTINE require(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',message
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseLegacyMineralBridge
