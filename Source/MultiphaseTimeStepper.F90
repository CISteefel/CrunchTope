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

MODULE MultiphaseTimeStepper
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MultiphaseGridSolver
  USE MultiphasePETSc, ONLY: MultiphasePETScOK,MultiphasePETScNotConverged,MultiphasePETScResidualFailure
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseReactionKinetics, ONLY: RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation,RateDissolutionOnly, &
       EvaluateMineralSupplyLimit,ReactionKineticsOK
  USE SolveMultiphase, ONLY: MultiphaseNewtonOptions,MultiphaseNewtonInvalidInput,MultiphaseNewtonAllocationFailure, &
       MultiphaseNewtonStagnation
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: MP_OUTPUT_UNIT=>OUTPUT_UNIT
  IMPLICIT NONE
  PRIVATE

  ! Backward-Euler time integration; all times are seconds.
  ! The caller sets the next event (output, boundary change or end time).
  ! After acceptance, the driver may update time-dependent boundary data.
  ! During retries the grid, sources and material data remain frozen.
  ! Only accepted steps update X, mobile/energy storage, mineral inventory
  ! and clock. Porosity, permeability and reactive area are still lagged.
  ! Iteration counts and optional second-difference controls predict the
  ! NEXT step, as in legacy timestep.F90. They are not an embedded LTE
  ! estimator and do not replace convergence or conservation checks.

  INTEGER(I4B), PARAMETER, PUBLIC :: TimeStepOK=0,TimeStepAtEvent=1,TimeStepInvalid=2
  INTEGER(I4B), PARAMETER, PUBLIC :: TimeStepMinimum=3,TimeStepRetryLimit=4,TimeStepFatal=5

  TYPE, PUBLIC :: MultiphaseTimeOptions
    REAL(DP) :: InitialDtSec=1.0_DP,MinimumDtSec=1.0E-12_DP,MaximumDtSec=86400.0_DP
    REAL(DP) :: GrowthFactor=2.0_DP,ReductionFactor=0.5_DP
    INTEGER(I4B) :: FastIterations=6,SlowIterations=12,MaxRetries=12
    ! Zero disables each optional accepted-state change limit.
    REAL(DP) :: MaxGasSaturationChange=0.0_DP,MaxTemperatureChangeK=0.0_DP
    REAL(DP) :: MaxRelativePressureChange=0.0_DP,MaxLogComponentChange=0.0_DP
    LOGICAL :: ProgressOutput=.FALSE.
    ! Zero disables a criterion. The master is an aqueous PRIMARY index
    ! (not a total, secondary species, or the water/pressure slot).
    REAL(DP) :: TTol=0.0_DP,TTolConcentrationFloor=1.0E-12_DP
    REAL(DP) :: TTolPressure=0.0_DP,TTolSaturation=0.0_DP,TTolTemperature=0.0_DP
    INTEGER(I4B) :: TTolMasterComponent=0
  END TYPE

  TYPE, PUBLIC :: MultiphaseClock
    LOGICAL :: Ready=.FALSE.
    REAL(DP) :: TimeSec=0.0_DP,NextDtSec=0.0_DP,LastDtSec=0.0_DP
    INTEGER(I4B) :: AcceptedSteps=0,RejectedAttempts=0
    ! Exactly one older accepted vector; LastDtSec is the interval
    ! from PreviousX to the current accepted state. No trial history.
    REAL(DP), ALLOCATABLE :: PreviousX(:)
  END TYPE

  TYPE, PUBLIC :: MultiphaseTimeStatistics
    INTEGER(I4B) :: Attempts=0,RejectedAttempts=0,LastGridStatus=0
    REAL(DP) :: TriedDtSec=0.0_DP,AcceptedDtSec=0.0_DP
    REAL(DP) :: TemporalDtSec=0.0_DP
    INTEGER(I4B) :: TemporalCell=0,TemporalVariable=0
    LOGICAL :: TemporalHistoryUsed=.FALSE.
    REAL(DP) :: GasSaturationChange=0.0_DP,TemperatureChangeK=0.0_DP
    REAL(DP) :: RelativePressureChange=0.0_DP,LogComponentChange=0.0_DP
    LOGICAL :: ReachedEvent=.FALSE.
    CHARACTER(96) :: LastRejection=''
    TYPE(MultiphaseGridSolveStatistics) :: LastSolve
  END TYPE

  PUBLIC :: InitializeMultiphaseClock,AdvanceMultiphaseTimeStep
  PUBLIC :: TemporalControlsEnabled,TemporalStepLimit,ResetTemporalHistory,NextStepProposal
  PUBLIC :: EvaluateLaggedSupplyLimit,RefreshLaggedMineralSupply,ConfigureImplicitMineralSupply

CONTAINS

  PURE SUBROUTINE EvaluateLaggedSupplyLimit(total,nu,diff,length,mask,cap,ilim,ierr)
    REAL(DP), INTENT(IN) :: total(:),nu(:),diff,length
    LOGICAL, INTENT(IN) :: mask(:)
    REAL(DP), INTENT(OUT) :: cap
    INTEGER(I4B), INTENT(OUT) :: ilim,ierr
    INTEGER(I4B) :: code
    CALL EvaluateMineralSupplyLimit(total,nu,diff,length,mask,cap,ilim,code)
    ierr=TimeStepInvalid
    IF (code==ReactionKineticsOK) ierr=TimeStepOK
  END SUBROUTINE EvaluateLaggedSupplyLimit

  SUBROUTINE ConfigureImplicitMineralSupply(g,state,ierr,failedCell,Bidirectional)
    ! Convert the already mapped grid supply configuration to immutable
    ! per-cell settings. No cap is cached from the accepted concentrations.
    ! Deallocate the lagged mask only after successful setup, so time-step
    ! retries and restart never refresh a lagged cap in this mode.
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    INTEGER(I4B), INTENT(OUT) :: ierr,failedCell
    LOGICAL, OPTIONAL, INTENT(IN) :: Bidirectional
    INTEGER :: nc,iw,i,j
    INTEGER(I4B) :: code,ilim
    REAL(DP) :: cap
    LOGICAL :: reverse
    ierr=TimeStepInvalid
    failedCell=0
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%LaggedSupplyMask)) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    iw=state%Graph%Layout%Isothermal%Pressure
    IF (nc<1 .OR. iw<1 .OR. iw>nc) RETURN
    IF (SIZE(g%Cell)/=state%Graph%nCell .OR. SIZE(g%LaggedSupplyMask)/=nc) RETURN
    IF (g%LaggedSupplyMask(iw)) RETURN
    reverse=.FALSE.
    IF (PRESENT(Bidirectional)) reverse=Bidirectional
    ! Validate D/L before changing the grid.
    CALL EvaluateMineralSupplyLimit(SPREAD(0.0_DP,1,nc),SPREAD(0.0_DP,1,nc), &
         g%LaggedSupplyDiffusivity,g%LaggedSupplyLength,g%LaggedSupplyMask,cap,ilim,code)
    IF (code/=ReactionKineticsOK) RETURN
    DO i=1,SIZE(g%Cell)
      failedCell=i
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mechanism) .OR. &
          .NOT.ALLOCATED(g%Cell(i)%Minerals%Stoich)) RETURN
      IF (ANY(SHAPE(g%Cell(i)%Minerals%Stoich)/=[SIZE(g%Cell(i)%Minerals%Mechanism),nc])) RETURN
    END DO
    DO i=1,SIZE(g%Cell)
      ASSOCIATE(m=>g%Cell(i)%Minerals)
        m%ImplicitSupplyMask=g%LaggedSupplyMask
        m%ImplicitSupplyBidirectional=reverse
        m%ImplicitSupplyDiffusivity=g%LaggedSupplyDiffusivity
        m%ImplicitSupplyLength=g%LaggedSupplyLength
        DO j=1,SIZE(m%Mechanism)
          IF (.NOT.(ANY(m%Mechanism(j)%Law%RateType== &
              [RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation]) .OR. &
              (reverse .AND. m%Mechanism(j)%Law%RateType==RateDissolutionOnly))) CYCLE
          m%Mechanism(j)%Law%UseDiffusionLimit=.TRUE.
          m%Mechanism(j)%SupplyAvailable=.FALSE.
          m%Mechanism(j)%SupplyLimit=0.0_DP
        END DO
      END ASSOCIATE
    END DO
    DEALLOCATE(g%LaggedSupplyMask)
    failedCell=0
    ierr=TimeStepOK
  END SUBROUTINE ConfigureImplicitMineralSupply

  SUBROUTINE RefreshLaggedMineralSupply(g,state,ierr,failedCell)
    ! Derive ONLY lagged rate parameters, not an inventory or source.
    ! Called once at the beginning of an attempted accepted timestep (also
    ! after restart), never inside Newton, line search or timestep retries.
    ! Stage the new limits for every cell before changing any pathway.
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    INTEGER(I4B), INTENT(OUT) :: ierr,failedCell
    TYPE(CellChemistryResult) :: c
    REAL(DP), ALLOCATABLE :: cap(:,:)
    LOGICAL, ALLOCATABLE :: available(:,:)
    INTEGER :: i,j,n,neq,nc,nr,stat,iw
    INTEGER(I4B) :: code,ilim
    failedCell=0
    ierr=TimeStepOK
    IF (.NOT.ALLOCATED(g%LaggedSupplyMask)) RETURN
    ierr=TimeStepInvalid
    IF (.NOT.state%Ready .OR. .NOT.state%Graph%Ready) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(state%X)) RETURN
    n=state%Graph%nCell
    neq=state%Graph%Layout%nEquation
    nc=state%Graph%Layout%Isothermal%nComponent
    iw=state%Graph%Layout%Isothermal%Pressure
    IF (n<1 .OR. nc<1 .OR. neq<nc .OR. iw<1 .OR. iw>nc) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(g%Cell)/=n .OR. SIZE(state%X)/=n*neq .OR. SIZE(g%LaggedSupplyMask)/=nc) RETURN
    IF (g%LaggedSupplyMask(iw)) RETURN ! never limit by the water/pressure slot
    IF (.NOT.ALL(IEEE_IS_FINITE([g%LaggedSupplyDiffusivity,g%LaggedSupplyLength]))) RETURN
    IF (g%LaggedSupplyDiffusivity<0.0_DP .OR. g%LaggedSupplyLength<=0.0_DP) RETURN
    nr=0
    DO i=1,n
      failedCell=i
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mechanism) .OR. &
          .NOT.ALLOCATED(g%Cell(i)%Minerals%Stoich)) RETURN
      IF (ANY(SHAPE(g%Cell(i)%Minerals%Stoich)/=[SIZE(g%Cell(i)%Minerals%Mechanism),nc])) RETURN
      nr=MAX(nr,SIZE(g%Cell(i)%Minerals%Mechanism))
    END DO
    failedCell=0
    ALLOCATE(cap(nr,n),available(nr,n),STAT=stat)
    IF (stat/=0) THEN
      ierr=TimeStepFatal
      RETURN
    END IF
    cap=0.0_DP
    available=.FALSE.
    DO i=1,n
      failedCell=i
      ASSOCIATE(m=>g%Cell(i)%Minerals)
        IF (SIZE(m%Mechanism)==0) CYCLE
        CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,state%X((i-1)*neq+1:i*neq),c,code, &
             ChemistryOnly=.TRUE.,BuildDerivatives=.FALSE.)
        IF (code/=CellChemistryOK) RETURN
        DO j=1,SIZE(m%Mechanism)
          IF (.NOT.ANY(m%Mechanism(j)%Law%RateType== &
              [RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation])) CYCLE
          CALL EvaluateLaggedSupplyLimit(c%ComponentMolality,m%Stoich(j,:),g%LaggedSupplyDiffusivity, &
               g%LaggedSupplyLength,g%LaggedSupplyMask,cap(j,i),ilim,code)
          IF (code/=TimeStepOK) RETURN
          available(j,i)=ilim/=0
        END DO
      END ASSOCIATE
    END DO
    DO i=1,n
      ASSOCIATE(m=>g%Cell(i)%Minerals)
        DO j=1,SIZE(m%Mechanism)
          IF (.NOT.ANY(m%Mechanism(j)%Law%RateType== &
              [RateTST,RatePrecipitationOnly,RateTSTInhibition,RateTSTPassivation])) CYCLE
          m%Mechanism(j)%Law%UseDiffusionLimit=.TRUE.
          m%Mechanism(j)%SupplyAvailable=available(j,i)
          m%Mechanism(j)%SupplyLimit=cap(j,i)
        END DO
      END ASSOCIATE
    END DO
    failedCell=0
    ierr=TimeStepOK
  END SUBROUTINE RefreshLaggedMineralSupply

  PURE LOGICAL FUNCTION ValidOptions(o) RESULT(ok)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE([o%InitialDtSec,o%MinimumDtSec,o%MaximumDtSec, &
         o%GrowthFactor,o%ReductionFactor,o%MaxGasSaturationChange,o%MaxTemperatureChangeK, &
         o%MaxRelativePressureChange,o%MaxLogComponentChange,o%TTol,o%TTolConcentrationFloor, &
         o%TTolPressure,o%TTolSaturation,o%TTolTemperature]))) RETURN
    IF (MIN(o%TTol,o%TTolPressure,o%TTolSaturation,o%TTolTemperature)<0.0_DP) RETURN
    IF (MAX(o%TTol,o%TTolPressure,o%TTolSaturation,o%TTolTemperature)>=1.0_DP) RETURN
    IF (o%TTolConcentrationFloor<1.0E-100_DP .OR. o%TTolConcentrationFloor>1.0E100_DP) RETURN
    IF (o%TTolMasterComponent<0 .OR. (o%TTol>0.0_DP .AND. o%TTolMasterComponent==0)) RETURN
    IF (o%MinimumDtSec<1.0E-100_DP .OR. o%MaximumDtSec>1.0E100_DP) RETURN
    IF (o%InitialDtSec<o%MinimumDtSec .OR. o%InitialDtSec>o%MaximumDtSec) RETURN
    IF (o%GrowthFactor<1.0_DP .OR. o%GrowthFactor>2.0_DP) RETURN
    IF (o%ReductionFactor<0.01_DP .OR. o%ReductionFactor>0.9_DP) RETURN
    IF (o%FastIterations<0 .OR. o%SlowIterations<=o%FastIterations .OR. o%MaxRetries<0) RETURN
    IF (MIN(o%MaxGasSaturationChange,o%MaxTemperatureChangeK, &
         o%MaxRelativePressureChange,o%MaxLogComponentChange)<0.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION TemporalControlsEnabled(o) RESULT(enabled)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    enabled=MAX(o%TTol,o%TTolPressure,o%TTolSaturation,o%TTolTemperature)>0.0_DP
  END FUNCTION

  SUBROUTINE ResetTemporalHistory(clock)
    TYPE(MultiphaseClock), INTENT(INOUT) :: clock
    IF (ALLOCATED(clock%PreviousX)) DEALLOCATE(clock%PreviousX)
  END SUBROUTINE

  PURE REAL(DP) FUNCTION TemporalStepLimit(yOld,yMid,yNew,dtOld,dtNew,tol,scaleFloor,cap) RESULT(limit)
    ! Legacy criterion: sqrt(2*theta*tol*(yNew+yMid)/abs(y'')).
    ! Use nonuniform accepted intervals and a scale floor; for Sg use
    ! scaleFloor=1 (absolute saturation tolerance). Normalization, rather
    ! than explicit division by dt**2, avoids overflow for small steps.
    REAL(DP), INTENT(IN) :: yOld,yMid,yNew,dtOld,dtNew,tol,scaleFloor,cap
    REAL(DP), PARAMETER :: theta=0.8_DP
    REAL(DP) :: scale,old,mid,new,h,rOld,rNew,diff,curv,allow
    limit=cap
    IF (.NOT.ALL(IEEE_IS_FINITE([yOld,yMid,yNew,dtOld,dtNew,tol,scaleFloor,cap]))) RETURN
    IF (MIN(dtOld,dtNew,tol,scaleFloor,cap)<=0.0_DP) RETURN
    scale=MAX(ABS(yOld),ABS(yMid),ABS(yNew),scaleFloor)
    old=yOld/scale
    mid=yMid/scale
    new=yNew/scale
    h=MIN(dtOld,dtNew)
    rOld=h/dtOld
    rNew=h/dtNew
    diff=ABS((new-mid)*rNew-(mid-old)*rOld)
    ! Differences at roundoff precision are not reliable curvature.
    IF (diff<=8.0_DP*EPSILON(1.0_DP)*(rNew+rOld)) RETURN
    curv=diff*(2.0_DP*h/(dtOld+dtNew))
    IF (curv<=0.0_DP) RETURN
    allow=4.0_DP*theta*tol*MAX(scaleFloor/scale,0.5_DP*(ABS(mid)+ABS(new)))
    limit=MIN(cap,h*(SQRT(allow)/SQRT(curv)))
  END FUNCTION

  PURE REAL(DP) FUNCTION MasterStepLimit(xOld,xMid,xNew,dtOld,dtNew,tol,floor,cap) RESULT(limit)
    ! Reconstruct PRIMARY molality from ln(C), not from pH or total
    ! component inventory. Common log scaling prevents EXP overflow.
    REAL(DP), INTENT(IN) :: xOld,xMid,xNew,dtOld,dtNew,tol,floor,cap
    REAL(DP) :: base,lf
    lf=LOG(floor)
    base=MAX(xOld,xMid,xNew,lf)
    limit=TemporalStepLimit(EXP(xOld-base),EXP(xMid-base),EXP(xNew-base),dtOld,dtNew,tol, &
         MAX(TINY(1.0_DP),EXP(lf-base)),cap)
  END FUNCTION

  SUBROUTINE MeasureTemporalLimit(graph,older,previous,current,dtOld,dtNew,o,s)
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    REAL(DP), INTENT(IN) :: older(:),previous(:),current(:),dtOld,dtNew
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    TYPE(MultiphaseTimeStatistics), INTENT(INOUT) :: s
    INTEGER :: i,off,j,p,sg,t,m
    REAL(DP) :: candidate
    s%TemporalHistoryUsed=.TRUE.
    s%TemporalDtSec=o%MaximumDtSec
    p=graph%Layout%Isothermal%Pressure
    sg=graph%Layout%Isothermal%GasSaturation
    t=graph%Layout%Temperature
    m=o%TTolMasterComponent
    DO i=1,graph%nCell
      off=(i-1)*graph%Layout%nEquation
      IF (o%TTol>0.0_DP) THEN
        j=off+m
        candidate=MasterStepLimit(older(j),previous(j),current(j),dtOld,dtNew,o%TTol, &
             o%TTolConcentrationFloor,s%TemporalDtSec)
        CALL Limit(candidate,i,m)
      END IF
      IF (o%TTolPressure>0.0_DP) THEN
        j=off+p
        candidate=TemporalStepLimit(older(j),previous(j),current(j),dtOld,dtNew,o%TTolPressure,1.0_DP,s%TemporalDtSec)
        CALL Limit(candidate,i,p)
      END IF
      IF (o%TTolSaturation>0.0_DP) THEN
        j=off+sg
        candidate=TemporalStepLimit(older(j),previous(j),current(j),dtOld,dtNew,o%TTolSaturation,1.0_DP,s%TemporalDtSec)
        CALL Limit(candidate,i,sg)
      END IF
      IF (o%TTolTemperature>0.0_DP) THEN
        j=off+t
        candidate=TemporalStepLimit(older(j),previous(j),current(j),dtOld,dtNew,o%TTolTemperature,1.0_DP,s%TemporalDtSec)
        CALL Limit(candidate,i,t)
      END IF
    END DO
  CONTAINS
    SUBROUTINE Limit(candidate,cell,var)
      REAL(DP), INTENT(IN) :: candidate
      INTEGER, INTENT(IN) :: cell,var
      IF (candidate>=s%TemporalDtSec) RETURN
      s%TemporalDtSec=candidate
      s%TemporalCell=cell
      s%TemporalVariable=var
    END SUBROUTINE
  END SUBROUTINE MeasureTemporalLimit

  SUBROUTINE InitializeMultiphaseClock(StartSec,options,clock,ierr)
    REAL(DP), INTENT(IN) :: StartSec
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: options
    TYPE(MultiphaseClock), INTENT(OUT) :: clock
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=TimeStepInvalid
    IF (.NOT.ValidOptions(options) .OR. .NOT.IEEE_IS_FINITE(StartSec)) RETURN
    IF (StartSec<0.0_DP .OR. StartSec>1.0E100_DP) RETURN
    clock%Ready=.TRUE.
    clock%TimeSec=StartSec
    clock%NextDtSec=options%InitialDtSec
    ierr=TimeStepOK
  END SUBROUTINE

  LOGICAL FUNCTION ValidTrial(g,graph,r) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: r
    INTEGER :: i,n,nc
    ok=.FALSE.
    n=graph%nCell
    nc=graph%Layout%Isothermal%nComponent
    IF (.NOT.r%Ready .OR. .NOT.r%Current%Ready) RETURN
    IF (.NOT.ALLOCATED(r%Current%Mobile) .OR. .NOT.ALLOCATED(r%Current%Energy) .OR. &
         .NOT.ALLOCATED(r%Minerals)) RETURN
    IF (ANY(SHAPE(r%Current%Mobile)/=[nc,n]) .OR. SIZE(r%Current%Energy)/=n .OR. SIZE(r%Minerals)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(r%Current%Mobile)) .OR. .NOT.ALL(IEEE_IS_FINITE(r%Current%Energy))) RETURN
    DO i=1,n
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mineral) .OR. .NOT.ALLOCATED(r%Minerals(i)%VolumeFraction)) RETURN
      IF (SIZE(g%Cell(i)%Minerals%Mineral)/=SIZE(r%Minerals(i)%VolumeFraction)) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(r%Minerals(i)%VolumeFraction))) RETURN
      IF (ANY(r%Minerals(i)%VolumeFraction<0.0_DP) .OR. ANY(r%Minerals(i)%VolumeFraction>1.0_DP)) RETURN
    END DO
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE MeasureChanges(graph,x,y,s)
    TYPE(MultiphaseAssemblyGraph), INTENT(IN) :: graph
    REAL(DP), INTENT(IN) :: x(:),y(:)
    TYPE(MultiphaseTimeStatistics), INTENT(INOUT) :: s
    INTEGER :: i,j,o,p,t,sg,nc
    p=graph%Layout%Isothermal%Pressure
    sg=graph%Layout%Isothermal%GasSaturation
    t=graph%Layout%Temperature
    nc=graph%Layout%Isothermal%nComponent
    s%GasSaturationChange=0.0_DP
    s%TemperatureChangeK=0.0_DP
    s%RelativePressureChange=0.0_DP
    s%LogComponentChange=0.0_DP
    DO i=1,graph%nCell
      o=(i-1)*graph%Layout%nEquation
      s%GasSaturationChange=MAX(s%GasSaturationChange,ABS(y(o+sg)-x(o+sg)))
      s%TemperatureChangeK=MAX(s%TemperatureChangeK,ABS(y(o+t)-x(o+t)))
      s%RelativePressureChange=MAX(s%RelativePressureChange,ABS(y(o+p)-x(o+p))/MAX(1.0_DP,ABS(x(o+p))))
      DO j=1,nc
        IF (j==p) CYCLE ! water component's unknown is pressure, not ln(C)
        s%LogComponentChange=MAX(s%LogComponentChange,ABS(y(o+j)-x(o+j)))
      END DO
    END DO
  END SUBROUTINE

  PURE LOGICAL FUNCTION ChangeAllowed(o,s) RESULT(ok)
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    TYPE(MultiphaseTimeStatistics), INTENT(IN) :: s
    ok=.FALSE.
    IF (o%MaxGasSaturationChange>0.0_DP .AND. s%GasSaturationChange>o%MaxGasSaturationChange) RETURN
    IF (o%MaxTemperatureChangeK>0.0_DP .AND. s%TemperatureChangeK>o%MaxTemperatureChangeK) RETURN
    IF (o%MaxRelativePressureChange>0.0_DP .AND. s%RelativePressureChange>o%MaxRelativePressureChange) RETURN
    IF (o%MaxLogComponentChange>0.0_DP .AND. s%LogComponentChange>o%MaxLogComponentChange) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION FatalSolve(status,s) RESULT(fatal)
    INTEGER(I4B), INTENT(IN) :: status
    TYPE(MultiphaseGridSolveStatistics), INTENT(IN) :: s
    fatal=.TRUE.
    IF (status==GridSolveInvalid .OR. status==GridSolvePETScFailure) RETURN
    IF (s%LastNewtonStatus==MultiphaseNewtonInvalidInput .OR. &
         s%LastNewtonStatus==MultiphaseNewtonAllocationFailure) RETURN
    IF (s%LastAssemblyStatus==AssemblyInvalidInput .OR. s%LastAssemblyStatus==AssemblyUnsupported .OR. &
         s%LastAssemblyStatus==AssemblyAllocationFailure) RETURN
    IF (s%LastPETScStatus/=MultiphasePETScOK .AND. s%LastPETScStatus/=MultiphasePETScNotConverged .AND. &
         s%LastPETScStatus/=MultiphasePETScResidualFailure) RETURN
    fatal=.FALSE.
  END FUNCTION

  PURE REAL(DP) FUNCTION NextStepProposal(o,nominalDt,acceptedDt,recoverEvent,s) RESULT(nextDt)
    ! The nominal step was proposed by the adaptive controller BEFORE the
    ! scheduler shortened it to a reporting event. A successful short
    ! step is not evidence that the previous proposal was too large.
    ! Never restore it after a genuine rejected trial or a slow solve.
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: o
    REAL(DP), INTENT(IN) :: nominalDt,acceptedDt
    LOGICAL, INTENT(IN) :: recoverEvent
    TYPE(MultiphaseTimeStatistics), INTENT(IN) :: s
    REAL(DP) :: growth
    growth=1.0_DP
    IF (s%LastSolve%Newton%Iterations>=o%SlowIterations) THEN
      growth=o%ReductionFactor
    ELSE IF (s%LastSolve%Newton%Iterations<=o%FastIterations .AND. s%RejectedAttempts==0) THEN
      growth=o%GrowthFactor
    END IF
    nextDt=acceptedDt*growth
    IF (recoverEvent .AND. acceptedDt<nominalDt .AND. s%RejectedAttempts==0 .AND. &
         s%LastSolve%Newton%Iterations<=o%FastIterations) THEN
      nextDt=MAX(nextDt,nominalDt)
    END IF
    nextDt=MIN(o%MaximumDtSec,nextDt)
    IF (s%TemporalHistoryUsed) nextDt=MIN(nextDt,s%TemporalDtSec)
    nextDt=MAX(o%MinimumDtSec,nextDt)
  END FUNCTION NextStepProposal

  SUBROUTINE AdvanceMultiphaseTimeStep(g,state,clock,EventSec,options,newton,rowScale,columnScale, &
       lower,upper,maxCorrection,final,stats,ierr,PreserveEventProposal)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(MultiphaseClock), INTENT(INOUT) :: clock
    REAL(DP), INTENT(IN) :: EventSec
    TYPE(MultiphaseTimeOptions), INTENT(IN) :: options
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: newton
    REAL(DP), INTENT(IN) :: rowScale(:),columnScale(:),lower(:),upper(:),maxCorrection(:)
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: final
    TYPE(MultiphaseTimeStatistics), INTENT(OUT) :: stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, INTENT(IN), OPTIONAL :: PreserveEventProposal
    REAL(DP), ALLOCATABLE :: trialX(:),historyX(:)
    REAL(DP) :: remaining,dtSec,dtFloor,reduced,nominalDt,newTime
    REAL(DP) :: perfT
    INTEGER :: n,neq,allocStatus,i,sg
    INTEGER(I4B) :: supplyStatus,supplyCell
    LOGICAL :: useTemporal,recoverEvent

    ierr=TimeStepInvalid
    IF (.NOT.clock%Ready .OR. .NOT.state%Ready .OR. .NOT.state%Graph%Ready .OR. .NOT.state%Old%Ready) RETURN
    IF (.NOT.ValidOptions(options)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([EventSec,clock%TimeSec,clock%NextDtSec]))) RETURN
    IF (clock%TimeSec<0.0_DP .OR. EventSec<clock%TimeSec .OR. EventSec>1.0E100_DP .OR. clock%NextDtSec<=0.0_DP) RETURN
    IF (.NOT.ALLOCATED(state%X) .OR. .NOT.ALLOCATED(g%Cell)) RETURN
    n=state%Graph%nCell
    neq=state%Graph%Layout%nEquation
    IF (n<1 .OR. neq<1) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(g%Cell)/=n .OR. SIZE(state%X)/=n*neq) RETURN
    IF (ANY([SIZE(rowScale),SIZE(columnScale),SIZE(lower),SIZE(upper),SIZE(maxCorrection)]/=n*neq)) RETURN
    IF (state%Graph%Layout%Isothermal%Pressure<1 .OR. &
         state%Graph%Layout%Isothermal%Pressure>state%Graph%Layout%Isothermal%nComponent .OR. &
         state%Graph%Layout%Isothermal%nComponent>neq .OR. &
         state%Graph%Layout%Isothermal%GasSaturation<1 .OR. state%Graph%Layout%Isothermal%GasSaturation>neq .OR. &
         state%Graph%Layout%Temperature<1 .OR. state%Graph%Layout%Temperature>neq) RETURN
    useTemporal=TemporalControlsEnabled(options)
    IF (options%TTol>0.0_DP) THEN
      IF (options%TTolMasterComponent>state%Graph%Layout%Isothermal%nComponent .OR. &
          options%TTolMasterComponent==state%Graph%Layout%Isothermal%Pressure) RETURN
    END IF
    IF (useTemporal .AND. ALLOCATED(clock%PreviousX)) THEN
      IF (SIZE(clock%PreviousX)/=SIZE(state%X) .OR. clock%AcceptedSteps<1) RETURN
      IF (.NOT.IEEE_IS_FINITE(clock%LastDtSec)) RETURN
      IF (clock%LastDtSec<=0.0_DP .OR. clock%LastDtSec>1.0E100_DP) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(clock%PreviousX))) RETURN
      IF (ANY(clock%PreviousX<lower) .OR. ANY(clock%PreviousX>upper)) RETURN
    END IF
    IF (EventSec==clock%TimeSec) THEN
      ierr=TimeStepAtEvent
      stats%ReachedEvent=.TRUE.
      RETURN
    END IF
    CALL RefreshLaggedMineralSupply(g,state,supplyStatus,supplyCell)
    IF (supplyStatus/=TimeStepOK) THEN
      ierr=TimeStepFatal
      WRITE(stats%LastRejection,'(A,I0)') 'accepted-state precipitation diffusion supply failed, cell=',supplyCell
      RETURN
    END IF
    remaining=EventSec-clock%TimeSec
    dtFloor=MIN(options%MinimumDtSec,remaining)
    nominalDt=MIN(options%MaximumDtSec,MAX(options%MinimumDtSec,clock%NextDtSec))
    dtSec=MIN(remaining,nominalDt)
    ALLOCATE(trialX(SIZE(state%X)),STAT=allocStatus)
    IF (allocStatus/=0) THEN
      ierr=TimeStepFatal
      stats%LastRejection='cannot allocate trial state'
      RETURN
    END IF
    IF (useTemporal) THEN
      ALLOCATE(historyX(SIZE(state%X)),STAT=allocStatus)
      IF (allocStatus/=0) THEN
        ierr=TimeStepFatal
        stats%LastRejection='cannot allocate temporal history'
        RETURN
      END IF
      historyX=state%X
    END IF

    DO
      ! An event may be one or a few representable clock increments past
      ! the proposed step because decimal output times are not exact in
      ! binary (e.g. 6*0.1 versus 0.5+0.1). Integrate the entire remaining
      ! interval in this step if it differs only by clock roundoff.
      ! Otherwise an artificial, extremely small step follows, amplifying
      ! inventory roundoff by 1/dt. Never skip a physical interval or
      ! change the accepted inventory without solving the full interval.
      IF (remaining-dtSec<=4.0_DP*SPACING(EventSec)) dtSec=remaining
      ! A sub-minimum event remainder is allowed exactly once. Do not
      ! retry below the ordinary floor to chase a failing output time.
      newTime=clock%TimeSec+dtSec
      IF (dtSec==remaining) newTime=EventSec
      IF (newTime<=clock%TimeSec) THEN
        ierr=TimeStepMinimum
        stats%LastRejection='timestep too small to advance floating-point clock'
        RETURN
      END IF
      trialX=state%X
      stats%Attempts=stats%Attempts+1
      stats%TriedDtSec=dtSec
      IF (options%ProgressOutput) THEN
        WRITE(MP_OUTPUT_UNIT,'(A,I0,A,I0,3(A,ES13.5))') &
             'MP TRY step=',clock%AcceptedSteps+1,' attempt=',stats%Attempts, &
             ' t(s)=',clock%TimeSec,' dt(s)=',dtSec,' target(s)=',newTime
        FLUSH(MP_OUTPUT_UNIT)
      END IF
      perfT=MPPerfStart()
      CALL SolveMultiphaseGrid(g,state%Graph,state%Old,trialX,dtSec,rowScale,columnScale, &
           lower,upper,maxCorrection,newton,final,stats%LastSolve,stats%LastGridStatus)
      CALL MPPerfStop(MPPerfGrid,perfT)
      IF (stats%LastGridStatus==GridSolveOK) THEN
        IF (.NOT.ValidTrial(g,state%Graph,final)) THEN
          stats%LastRejection='invalid returned inventory'
          ierr=TimeStepFatal
          EXIT
        END IF
        CALL MeasureChanges(state%Graph,state%X,trialX,stats)
        IF (ChangeAllowed(options,stats)) THEN
          ! Single acceptance point: no mutation of physical history above.
          IF (useTemporal) THEN
            IF (ALLOCATED(clock%PreviousX)) THEN
              CALL MeasureTemporalLimit(state%Graph,clock%PreviousX,state%X,trialX, &
                   clock%LastDtSec,dtSec,options,stats)
            END IF
            CALL MOVE_ALLOC(historyX,clock%PreviousX)
          ELSE
            CALL ResetTemporalHistory(clock)
          END IF
          DO i=1,n
            g%Cell(i)%Minerals%Mineral%OldVolumeFraction=final%Minerals(i)%VolumeFraction
          END DO
          state%X=trialX
          state%Old=final%Current
          clock%TimeSec=newTime
          clock%LastDtSec=dtSec
          clock%AcceptedSteps=clock%AcceptedSteps+1
          clock%RejectedAttempts=clock%RejectedAttempts+stats%RejectedAttempts
          stats%AcceptedDtSec=dtSec
          stats%ReachedEvent=(newTime==EventSec)
          ! Direct callers may disable recovery at a physical forcing
          ! discontinuity. The simulation driver supplies that distinction.
          recoverEvent=stats%ReachedEvent
          IF (PRESENT(PreserveEventProposal)) recoverEvent=recoverEvent .AND. PreserveEventProposal
          clock%NextDtSec=NextStepProposal(options,nominalDt,dtSec,recoverEvent,stats)
          IF (options%ProgressOutput) THEN
            sg=state%Graph%Layout%Isothermal%GasSaturation
            WRITE(MP_OUTPUT_UNIT,'(A,I0,2(A,ES13.5),2(A,I0),4(A,ES13.5))') &
                 'MP ACCEPT step=',clock%AcceptedSteps,' t(s)=',clock%TimeSec,' dt(s)=',dtSec, &
                 ' Newton=',stats%LastSolve%Newton%Iterations,' rejected_total=',clock%RejectedAttempts, &
                 ' residual=',stats%LastSolve%Newton%FinalScaledResidual, &
                 ' max_Sg=',MAXVAL(state%X(sg:n*neq:neq)),' next_dt(s)=',clock%NextDtSec, &
                 ' balance_ratio=',stats%LastSolve%BalanceRatio
            IF (recoverEvent .AND. dtSec<nominalDt .AND. stats%RejectedAttempts==0) THEN
              WRITE(MP_OUTPUT_UNIT,'(3(A,ES13.5))') 'MP EVENT CLIP nominal_dt(s)=',nominalDt, &
                   ' accepted_dt(s)=',dtSec,' next_dt(s)=',clock%NextDtSec
            END IF
            IF (stats%TemporalHistoryUsed) THEN
              WRITE(MP_OUTPUT_UNIT,'(A,ES13.5,2(A,I0))') 'MP TTOL limit(s)=',stats%TemporalDtSec, &
                   ' cell=',stats%TemporalCell,' variable=',stats%TemporalVariable
            END IF
            FLUSH(MP_OUTPUT_UNIT)
          END IF
          ierr=TimeStepOK
          RETURN
        END IF
        stats%LastRejection='converged trial exceeds accepted-state change limit'
      ELSE
        stats%LastRejection='grid Newton/assembly solve failed'
        IF (stats%LastSolve%BalanceChecked .AND. .NOT.stats%LastSolve%BalancePassed) &
             stats%LastRejection='physical component/energy step balance not satisfied'
        IF (stats%LastSolve%LastNewtonStatus==MultiphaseNewtonStagnation) &
             stats%LastRejection='Newton stagnation safeguard (timestep reduced)'
        IF (FatalSolve(stats%LastGridStatus,stats%LastSolve)) THEN
          ierr=TimeStepFatal
          EXIT
        END IF
      END IF
      stats%RejectedAttempts=stats%RejectedAttempts+1
      IF (options%ProgressOutput) THEN
        WRITE(MP_OUTPUT_UNIT,'(A,I0,2(A,ES13.5),2(A,I0),A,ES13.5,2A)') &
             'MP REJECT step=',clock%AcceptedSteps+1,' t(s)=',clock%TimeSec,' dt(s)=',dtSec, &
             ' Newton=',stats%LastSolve%Newton%Iterations,' grid_status=',stats%LastGridStatus, &
             ' residual=',stats%LastSolve%Newton%FinalScaledResidual,' reason=',TRIM(stats%LastRejection)
        CALL WriteFailureDetails(stats)
        FLUSH(MP_OUTPUT_UNIT)
      END IF
      IF (dtSec<=dtFloor) THEN
        ierr=TimeStepMinimum
        EXIT
      END IF
      IF (stats%RejectedAttempts>options%MaxRetries) THEN
        ierr=TimeStepRetryLimit
        EXIT
      END IF
      reduced=MAX(dtFloor,dtSec*options%ReductionFactor)
      IF (reduced>=dtSec) THEN
        ierr=TimeStepMinimum
        EXIT
      END IF
      dtSec=reduced
      final%Ready=.FALSE.
      final%Current%Ready=.FALSE.
    END DO
    ! Clock counters, material history and accepted state unchanged on failure.
    IF (options%ProgressOutput) THEN
      WRITE(MP_OUTPUT_UNIT,'(A,I0,A,ES13.5,A,I0,2A)') &
           'MP FAILED step=',clock%AcceptedSteps+1,' t(s)=',clock%TimeSec, &
           ' status=',ierr,' reason=',TRIM(stats%LastRejection)
      CALL WriteFailureDetails(stats)
      FLUSH(MP_OUTPUT_UNIT)
    END IF
    final%Ready=.FALSE.
    final%Current%Ready=.FALSE.
  END SUBROUTINE AdvanceMultiphaseTimeStep

  SUBROUTINE WriteFailureDetails(s)
    TYPE(MultiphaseTimeStatistics), INTENT(IN) :: s
    ASSOCIATE(k=>s%LastSolve)
      IF (k%BalanceChecked) THEN
        WRITE(MP_OUTPUT_UNIT,'(A,ES13.5,2(A,I0),A,L1)') 'MP BALANCE ratio=',k%BalanceRatio, &
             ' cell=',k%BalanceCell,' quantity=',k%BalanceQuantity,' passed=',k%BalancePassed
        WRITE(MP_OUTPUT_UNIT,'(3(A,ES13.5))') 'MP BALANCE DETAIL abs_defect=',k%BalanceDefect, &
             ' allowed=',k%BalanceAllowance,' roundoff=',k%BalanceRoundoff
      END IF
      WRITE(MP_OUTPUT_UNIT,'(7(A,I0),2(A,I0),2A)') &
           'MP FAILURE DETAIL newton_status=',k%LastNewtonStatus,' assembly_status=',k%LastAssemblyStatus, &
           ' petsc_status=',k%LastPETScStatus,' callback_error=',k%Newton%LastCallbackError, &
           ' backtracks=',k%Newton%RejectedTrials,' invalid_trials=',k%Newton%InvalidTrials, &
           ' linear_solves=',k%Newton%LinearSolves,' cell=',k%FailedCell,' face=',k%FailedFace, &
           ' kernel=',TRIM(k%FailedKernel)
    END ASSOCIATE
  END SUBROUTINE WriteFailureDetails
END MODULE MultiphaseTimeStepper
