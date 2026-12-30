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

MODULE InitializeMultiphaseChemistry
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE PhaseEquilibrium, ONLY: GasFugacityReferencePa
  USE SolveMultiphase, ONLY: SolveDenseNewtonStep,DenseNewtonOK,DenseNewtonInvalid,DenseNewtonSingular
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Standalone initial/boundary condition solve, not a timestep.
  ! Same mass action, activity model, EOS and Jacobian as the time solver.
  ! Fixed temperature, saturation, and (normally) absolute liquid pressure.
  ! Use prior log-primary molalities, NOT total concentrations, as seeds.
  ! Re-solve specified chemical constraints (if supplied), ln(I), ln(a_w).
  ! No elemental basis, no water primary molality equation.
  ! No surface/exchange/isotope or biomass constraint adapter yet.
  ! No automatic redistribution of a prescribed BULK component inventory.
  ! This is a local, dense initialization, not a pressure/transport solve.
  ! At most 128 free chemical variables, consistent with reference solver.

  INTEGER(I4B), PARAMETER, PUBLIC :: InitChemistryOK=0,InitChemistryInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: InitChemistryKernelFailure=2,InitChemistryLinearFailure=3
  INTEGER(I4B), PARAMETER, PUBLIC :: InitChemistryNoConvergence=4,InitChemistryPhaseMismatch=5
  INTEGER(I4B), PARAMETER, PUBLIC :: InitChemistryAllocationFailure=6
  INTEGER(I4B), PARAMETER, PUBLIC :: InitWaterSlot=0,InitFixedLogMolality=1,InitAqueousTotal=2
  INTEGER(I4B), PARAMETER, PUBLIC :: InitFixedLogActivity=3,InitGasLogFugacity=4
  INTEGER(I4B), PARAMETER, PUBLIC :: InitChargeBalance=5,InitMineralEquilibrium=6

  TYPE, PUBLIC :: InitialChemicalConstraint
    INTEGER(I4B) :: Kind=InitFixedLogMolality
    ! Target units: ln(m), mol/kg water, ln(a), ln(f/1 bar),
    ! eq/kg water (normally zero), or ln(K_mineral), respectively.
    ! Set Scale to a physically appropriate concentration/charge scale
    ! for signed total and charge rows; never take LOG of a signed total.
    REAL(DP) :: Target=0.0_DP,Scale=1.0_DP
    INTEGER(I4B) :: GasIndex=0
    REAL(DP), ALLOCATABLE :: MineralStoich(:)
  END TYPE

  TYPE, PUBLIC :: MultiphaseConditionSeed
    REAL(DP), ALLOCATABLE :: LnPrimaryMolality(:)
    ! Water slot in LnPrimaryMolality is ignored. Optional Constraint
    ! has one element per component; the water slot MUST be InitWaterSlot.
    ! If absent, keep every nonwater primary log fixed exactly.
    TYPE(InitialChemicalConstraint), ALLOCATABLE :: Constraint(:)
    REAL(DP) :: LiquidPressurePa=1.0E5_DP,GasSaturation=0.0_DP,TemperatureK=298.15_DP
    REAL(DP) :: IonicStrengthGuess=1.0E-3_DP,WaterActivityGuess=1.0_DP
    ! Explicit alternative: at prescribed Sg>0 solve Pw=Pbubble-Pc.
    ! This preserves aqueous condition constraints, NOT bulk inventory.
    ! The supplied pressure remains a trial value for constitutive calls.
    LOGICAL :: PressureFromBubble=.FALSE.
  END TYPE

  TYPE, PUBLIC :: InitialChemistryOptions
    INTEGER(I4B) :: MaxIterations=60,MaxBacktracks=35
    REAL(DP) :: Tolerance=1.0E-10_DP,PhaseTolerance=1.0E-8_DP,MaxLogCorrection=2.0_DP
    ! Bounded, optional pre-Newton improvement of positive total seeds.
    ! Zero disables both the initial upper bound and the adjustment sweeps.
    INTEGER(I4B) :: MaxSeedSweeps=80
  END TYPE

  TYPE, PUBLIC :: InitialChemistryDiagnostic
    CHARACTER(96) :: FailedStage=''
    INTEGER(I4B) :: KernelError=0,Iterations=0,RejectedTrials=0
    REAL(DP) :: ScaledResidual=HUGE(1.0_DP),LogPressureGap=0.0_DP
    REAL(DP) :: LnBubblePressureRatio=0.0_DP
    INTEGER(I4B) :: SeedAdjustments=0,ProjectedWaterTrials=0
  END TYPE

  PUBLIC :: MakeLegacyConditionSeed,InitializeCellCondition,InitializeChemicalCondition

CONTAINS

  SUBROUTINE MakeLegacyConditionSeed(LnPrimary,AbsoluteLiquidPressureBar,TemperatureC,LiquidSaturation, &
       IonicStrengthGuess,WaterActivityGuess,seed,ierr)
    ! Only use AFTER confirming the caller's pressure datum and phase.
    ! Converts bars -> Pa, deg C -> K and Sw -> Sg. No implied conversion
    ! of legacy spgas, stmp, gamma or pressure head. Input water activity
    ! guess is a VALUE, not a logarithm and not blindly gamtmp(1).
    REAL(DP), INTENT(IN) :: LnPrimary(:),AbsoluteLiquidPressureBar,TemperatureC,LiquidSaturation
    REAL(DP), INTENT(IN) :: IonicStrengthGuess,WaterActivityGuess
    TYPE(MultiphaseConditionSeed), INTENT(OUT) :: seed
    INTEGER(I4B), INTENT(OUT) :: ierr
    ierr=InitChemistryInvalid
    IF (SIZE(LnPrimary)<1) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(LnPrimary))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([AbsoluteLiquidPressureBar,TemperatureC,LiquidSaturation, &
        IonicStrengthGuess,WaterActivityGuess]))) RETURN
    IF (AbsoluteLiquidPressureBar<=0.0_DP .OR. AbsoluteLiquidPressureBar>=HUGE(1.0_DP)/1.0E5_DP) RETURN
    IF (TemperatureC<=-273.15_DP .OR. LiquidSaturation<=0.0_DP .OR. LiquidSaturation>1.0_DP) RETURN
    IF (IonicStrengthGuess<=0.0_DP .OR. WaterActivityGuess<=0.0_DP .OR. WaterActivityGuess>1.0_DP) RETURN
    seed%LnPrimaryMolality=LnPrimary
    seed%LiquidPressurePa=1.0E5_DP*AbsoluteLiquidPressureBar
    seed%TemperatureK=TemperatureC+273.15_DP
    seed%GasSaturation=1.0_DP-LiquidSaturation
    seed%IonicStrengthGuess=IonicStrengthGuess
    seed%WaterActivityGuess=WaterActivityGuess
    ierr=InitChemistryOK
  END SUBROUTINE

  LOGICAL FUNCTION ValidConstraint(q,nc,ng) RESULT(ok)
    TYPE(InitialChemicalConstraint), INTENT(IN) :: q
    INTEGER, INTENT(IN) :: nc,ng
    ok=.FALSE.
    IF (q%Kind<InitFixedLogMolality .OR. q%Kind>InitMineralEquilibrium) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([q%Target,q%Scale]))) RETURN
    IF (q%Scale<1.0E-100_DP .OR. q%Scale>1.0E100_DP) RETURN
    IF (q%Kind==InitGasLogFugacity) THEN
      IF (q%GasIndex<1 .OR. q%GasIndex>ng) RETURN
    END IF
    IF (q%Kind==InitMineralEquilibrium) THEN
      IF (.NOT.ALLOCATED(q%MineralStoich)) RETURN
      IF (SIZE(q%MineralStoich)/=nc) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(q%MineralStoich))) RETURN
    END IF
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE InitialSystem(a,seed,c,cols,r,jac,ierr)
    TYPE(CellChemistryData), INTENT(IN) :: a
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seed
    TYPE(CellChemistryResult), INTENT(IN) :: c
    INTEGER, INTENT(IN) :: cols(:)
    REAL(DP), INTENT(OUT) :: r(:),jac(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,k,i,j
    nc=SIZE(a%AqStoich,2)
    ierr=InitChemistryInvalid
    DO k=1,SIZE(cols)
      i=cols(k)
      IF (i>nc) THEN
        r(k)=c%Closure%Residual(i-nc)
        DO j=1,SIZE(cols)
          jac(k,j)=c%Direction(cols(j))%dAuxiliaryResidual(i-nc)
        END DO
      ELSE
        ASSOCIATE(q=>seed%Constraint(i))
          SELECT CASE(q%Kind)
          CASE(InitAqueousTotal)
            r(k)=c%ComponentMolality(i)-q%Target
            jac(k,:)=c%dComponentMolality(i,cols)
          CASE(InitFixedLogActivity)
            r(k)=c%LnPrimaryActivity(i)-q%Target
            jac(k,:)=c%dLnPrimaryActivity(i,cols)
          CASE(InitGasLogFugacity)
            r(k)=c%LnEquilibriumFugacity(q%GasIndex)-q%Target
            DO j=1,SIZE(cols)
              jac(k,j)=DOT_PRODUCT(a%GasStoich(q%GasIndex,:),c%dLnPrimaryActivity(:,cols(j)))
            END DO
          CASE(InitChargeBalance)
            r(k)=DOT_PRODUCT(a%Charge,c%SpeciesMolality)-q%Target
            DO j=1,SIZE(cols)
              jac(k,j)=DOT_PRODUCT(a%Charge,c%dSpeciesMolality(:,cols(j)))
            END DO
          CASE(InitMineralEquilibrium)
            r(k)=DOT_PRODUCT(q%MineralStoich,c%LnPrimaryActivity)-q%Target
            DO j=1,SIZE(cols)
              jac(k,j)=DOT_PRODUCT(q%MineralStoich,c%dLnPrimaryActivity(:,cols(j)))
            END DO
          CASE DEFAULT
            RETURN
          END SELECT
          r(k)=r(k)/q%Scale
          jac(k,:)=jac(k,:)/q%Scale
        END ASSOCIATE
      END IF
    END DO
    IF (.NOT.ALL(IEEE_IS_FINITE(r)) .OR. .NOT.ALL(IEEE_IS_FINITE(jac))) RETURN
    ierr=InitChemistryOK
  END SUBROUTINE

  SUBROUTINE InitializeCellCondition(a,seed,options,x,diagnostic,ierr)
    TYPE(CellChemistryData), INTENT(IN) :: a
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seed
    TYPE(InitialChemistryOptions), INTENT(IN) :: options
    REAL(DP), INTENT(INOUT) :: x(:)
    TYPE(InitialChemistryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    CALL SolveInitialCondition(a,seed,options,x,diagnostic,ierr,.FALSE.)
  END SUBROUTINE InitializeCellCondition

  SUBROUTINE InitializeChemicalCondition(a,seed,options,chemistry,diagnostic,ierr)
    ! Solve only original geochemical constraints at the specified T.
    ! No pressure/saturation/phase status or bulk inventory is returned.
    ! The temporary Newton vector uses the existing layout; physical
    ! slots are not evaluated by the chemical-only path.
    TYPE(CellChemistryData), INTENT(IN) :: a
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seed
    TYPE(InitialChemistryOptions), INTENT(IN) :: options
    TYPE(CellChemistryResult), INTENT(INOUT) :: chemistry
    TYPE(InitialChemistryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryResult) :: work
    TYPE(MultiphaseConditionSeed) :: localSeed
    REAL(DP), ALLOCATABLE :: x(:)
    INTEGER :: ios
    ierr=InitChemistryInvalid
    diagnostic%FailedStage='chemical condition seed'
    IF (.NOT.ALLOCATED(seed%LnPrimaryMolality)) RETURN
    localSeed=seed
    localSeed%LiquidPressurePa=1.0E5_DP ! internal layout placeholder, NOT physical pressure
    localSeed%GasSaturation=0.0_DP
    localSeed%PressureFromBubble=.FALSE.
    ALLOCATE(x(SIZE(seed%LnPrimaryMolality)+4),STAT=ios)
    IF (ios/=0) THEN
      ierr=InitChemistryAllocationFailure
      RETURN
    END IF
    x=0.0_DP
    CALL SolveInitialCondition(a,localSeed,options,x,diagnostic,ierr,.TRUE.)
    IF (ierr/=InitChemistryOK) RETURN
    CALL EvaluateCellChemistry(a,x,work,ierr,ChemistryOnly=.TRUE.)
    IF (ierr/=CellChemistryOK) THEN
      diagnostic%FailedStage=work%FailedKernel
      diagnostic%KernelError=work%KernelError
      ierr=InitChemistryKernelFailure
      RETURN
    END IF
    chemistry=work
    ierr=InitChemistryOK
  END SUBROUTINE InitializeChemicalCondition

  SUBROUTINE SolveInitialCondition(a,seed,options,x,diagnostic,ierr,chemicalOnly)
    TYPE(CellChemistryData), INTENT(IN) :: a
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seed
    TYPE(InitialChemistryOptions), INTENT(IN) :: options
    REAL(DP), INTENT(INOUT) :: x(:) ! changed ONLY after all checks pass
    LOGICAL, INTENT(IN) :: chemicalOnly
    TYPE(InitialChemistryDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryResult) :: c,trialState
    REAL(DP), ALLOCATABLE :: v(:),trial(:),r(:),jr(:,:),rt(:),jt(:,:),step(:),unit(:),rowMax(:)
    LOGICAL, ALLOCATABLE :: adjustTotal(:)
    INTEGER, ALLOCATABLE :: cols(:)
    INTEGER :: nc,ng,iw,ii,ia,is,it,nfree,i,k,iter,bt,sweep,allocError
    REAL(DP) :: norm,trialNorm,alpha,lnBubble,lnTarget,lnRatio,trialLnRatio
    REAL(DP), PARAMETER :: LnDecade=LOG(10.0_DP)
    INTEGER(I4B) :: status
    LOGICAL :: accepted,adjusted
    ierr=InitChemistryInvalid
    diagnostic%FailedStage='seed, material layout, or constraint input'
    IF (.NOT.ALLOCATED(a%AqStoich) .OR. .NOT.ALLOCATED(a%GasStoich)) RETURN
    nc=SIZE(a%AqStoich,2)
    ng=SIZE(a%GasStoich,1)
    iw=a%WaterIndex
    IF (nc<1 .OR. ng<1 .OR. iw<1 .OR. iw>nc) RETURN
    ii=nc+1
    ia=nc+2
    is=nc+3
    it=nc+4
    IF (SIZE(x)/=it .OR. .NOT.ALLOCATED(seed%LnPrimaryMolality)) RETURN
    IF (SIZE(seed%LnPrimaryMolality)/=nc) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(seed%LnPrimaryMolality))) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([seed%LiquidPressurePa,seed%GasSaturation,seed%TemperatureK, &
        seed%IonicStrengthGuess,seed%WaterActivityGuess]))) RETURN
    IF (seed%LiquidPressurePa<=0.0_DP .OR. seed%TemperatureK<=0.0_DP .OR. &
        seed%GasSaturation<0.0_DP .OR. seed%GasSaturation>=1.0_DP .OR. &
        seed%IonicStrengthGuess<=0.0_DP .OR. seed%WaterActivityGuess<=0.0_DP .OR. &
        seed%WaterActivityGuess>1.0_DP) RETURN
    IF (seed%PressureFromBubble .AND. seed%GasSaturation==0.0_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([options%Tolerance,options%PhaseTolerance,options%MaxLogCorrection]))) RETURN
    IF (options%MaxIterations<1 .OR. options%MaxBacktracks<0 .OR. &
        options%MaxSeedSweeps<0 .OR. &
        options%Tolerance<=0.0_DP .OR. options%Tolerance>=1.0_DP .OR. &
        options%PhaseTolerance<=0.0_DP .OR. options%PhaseTolerance>=1.0_DP .OR. &
        options%MaxLogCorrection<=0.0_DP) RETURN
    nfree=2
    IF (ALLOCATED(seed%Constraint)) THEN
      IF (SIZE(seed%Constraint)/=nc) RETURN
      IF (seed%Constraint(iw)%Kind/=InitWaterSlot) RETURN
      DO i=1,nc
        IF (i==iw) CYCLE
        IF (.NOT.ValidConstraint(seed%Constraint(i),nc,ng)) RETURN
        IF (seed%Constraint(i)%Kind/=InitFixedLogMolality) nfree=nfree+1
      END DO
    END IF
    IF (nfree>128) THEN
      diagnostic%FailedStage='local dense initialization limit (128 free variables)'
      RETURN
    END IF
    ierr=InitChemistryAllocationFailure
    ALLOCATE(v(it),trial(it),r(nfree),rt(nfree),jr(nfree,nfree),jt(nfree,nfree), &
        step(nfree),unit(nfree),rowMax(nfree),cols(nfree),adjustTotal(nc),STAT=allocError)
    IF (allocError/=0) RETURN
    v(:nc)=seed%LnPrimaryMolality
    v(iw)=seed%LiquidPressurePa
    v(ii)=LOG(seed%IonicStrengthGuess)
    v(ia)=LOG(seed%WaterActivityGuess)
    v(is)=seed%GasSaturation
    v(it)=seed%TemperatureK
    k=0
    IF (ALLOCATED(seed%Constraint)) THEN
      DO i=1,nc
        IF (i==iw) CYCLE
        IF (seed%Constraint(i)%Kind==InitFixedLogMolality) THEN
          v(i)=seed%Constraint(i)%Target
        ELSE
          k=k+1
          cols(k)=i
        END IF
      END DO
    END IF
    cols(k+1:k+2)=[ii,ia]
    unit=1.0_DP

    ! For a non-cancelling total, the free primary contributes with
    ! coefficient +1. It therefore cannot exceed a positive prescribed
    ! total at equilibrium. Cap grossly oversized working seeds even if the reader
    ! supplied a generic guess. Do NOT change the captured input table or
    ! the constraint. In particular, signed totals, solvent/pressure,
    ! gas, mineral, activity, species and charge rows are not adjusted.
    adjustTotal=.FALSE.
    IF (options%MaxSeedSweeps>0 .AND. ALLOCATED(seed%Constraint)) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(a%AqStoich))) THEN
        ierr=InitChemistryInvalid
        RETURN
      END IF
      DO i=1,nc
        IF (i==iw) CYCLE
        IF (seed%Constraint(i)%Kind/=InitAqueousTotal) CYCLE
        IF (seed%Constraint(i)%Target<=0.0_DP) CYCLE
        IF (ANY(a%AqStoich(:,i)<0.0_DP)) CYCLE
        adjustTotal(i)=.TRUE.
        lnTarget=LOG(seed%Constraint(i)%Target)
        IF (v(i)>lnTarget+LnDecade) THEN
          v(i)=lnTarget
          diagnostic%SeedAdjustments=diagnostic%SeedAdjustments+1
        END IF
      END DO
    END IF
    diagnostic%FailedStage='initial constitutive evaluation'
    CALL EvaluateCellChemistry(a,v,c,status,ChemistryOnly=chemicalOnly)
    IF (status/=CellChemistryOK) THEN
      diagnostic%FailedStage=c%FailedKernel
      diagnostic%KernelError=c%KernelError
      ierr=InitChemistryKernelFailure
      RETURN
    END IF

    ! Legacy-style order-of-magnitude corrections before the first LU.
    ! Re-evaluate mass action after every accepted correction, never
    ! change an auxiliary or non-total coordinate here. Work in logs to
    ! avoid overflow in calculated/prescribed concentration ratios.
    ! Use a tighter factor-of-ten window than the legacy 1e6/1e-7
    ! window because this solver uses relative component residuals.
    ! A bounded sweep is only an initial-guess improvement, not a
    ! convergence test. Unsuccessful trials leave v and c unchanged.
    IF (ANY(adjustTotal)) THEN
      DO sweep=1,options%MaxSeedSweeps
        adjusted=.FALSE.
        DO i=1,nc
          IF (.NOT.adjustTotal(i)) CYCLE
          IF (c%ComponentMolality(i)<=0.0_DP) CYCLE
          lnTarget=LOG(seed%Constraint(i)%Target)
          lnRatio=LOG(c%ComponentMolality(i))-lnTarget
          IF (ABS(lnRatio)<=LnDecade) CYCLE
          trial=v
          trial(i)=MIN(v(i)-SIGN(LnDecade,lnRatio),lnTarget)
          IF (trial(i)==v(i)) CYCLE
          CALL EvaluateCellChemistry(a,trial,trialState,status,ChemistryOnly=chemicalOnly)
          IF (status/=CellChemistryOK) CYCLE
          IF (trialState%ComponentMolality(i)<=0.0_DP) CYCLE
          trialLnRatio=LOG(trialState%ComponentMolality(i))-lnTarget
          IF (ABS(trialLnRatio)>=ABS(lnRatio)) CYCLE
          v=trial
          c=trialState
          adjusted=.TRUE.
          diagnostic%SeedAdjustments=diagnostic%SeedAdjustments+1
        END DO
        IF (.NOT.adjusted) EXIT
      END DO
    END IF

    CALL InitialSystem(a,seed,c,cols,r,jr,status)
    IF (status/=InitChemistryOK) THEN
      ierr=status
      diagnostic%FailedStage='initial chemical residual and Jacobian'
      RETURN
    END IF
    norm=MAXVAL(ABS(r))
    diagnostic%ScaledResidual=norm

    DO iter=1,options%MaxIterations
      IF (norm<=options%Tolerance) EXIT
      diagnostic%FailedStage='local chemical linear solve'
      ! Convergence continues to use the original, physically scaled
      ! residual r. Equilibrate the working linear equations separately:
      ! both the row of J and its RHS receive exactly the same divisor.
      ! An arbitrary large relative residual must not set the pivot
      ! threshold for other rows. Do not hide an exactly zero row.
      rowMax=MAXVAL(ABS(jr),DIM=2)
      status=DenseNewtonSingular
      IF (ALL(rowMax>0.0_DP)) THEN
        status=DenseNewtonInvalid
        ! The dense reference kernel requires scaled RHS <= 1e100.
        ! Guard small divisors before dividing, even with FPE traps on.
        IF (ALL((rowMax>=1.0_DP) .OR. (ABS(r)<=1.0E100_DP*MIN(rowMax,1.0_DP)))) THEN
          DO k=1,nfree
            jt(k,:)=jr(k,:)/rowMax(k)
            rt(k)=r(k)/rowMax(k)
          END DO
          CALL SolveDenseNewtonStep(jt,rt,unit,unit,step,status)
        END IF
      END IF
      IF (status/=DenseNewtonOK) THEN
        diagnostic%KernelError=status
        ierr=InitChemistryLinearFailure
        RETURN
      END IF
      alpha=1.0_DP
      IF (MAXVAL(ABS(step))>options%MaxLogCorrection) alpha=options%MaxLogCorrection/MAXVAL(ABS(step))
      accepted=.FALSE.
      DO bt=0,options%MaxBacktracks
        trial=v
        trial(cols)=v(cols)+alpha*step
        ! Project the trial onto ln(a_w)<=0, rather than rejecting
        ! every step aimed outwards from ln(a_w)=0. A large correction
        ! to a mineral-constrained primary can predict a temporary
        ! increase in solvent activity even from a pure-water seed.
        ! The other Newton coordinates must still be free to improve.
        ! This is only a line-search bound: evaluate ALL original
        ! constraints and the solvent closure at the projected trial.
        ! Never relax the water residual or accept a clipped final
        ! activity unless the full original residual converges.
        IF (trial(ia)>0.0_DP) THEN
          trial(ia)=0.0_DP
          diagnostic%ProjectedWaterTrials=diagnostic%ProjectedWaterTrials+1
        END IF
        CALL EvaluateCellChemistry(a,trial,trialState,status,ChemistryOnly=chemicalOnly)
        IF (status==CellChemistryOK) THEN
          CALL InitialSystem(a,seed,trialState,cols,rt,jt,status)
          IF (status==InitChemistryOK) THEN
            trialNorm=MAXVAL(ABS(rt))
            IF (trialNorm<=options%Tolerance .OR. trialNorm<(1.0_DP-1.0E-4_DP*alpha)*norm) THEN
              accepted=.TRUE.
              EXIT
            END IF
          END IF
        END IF
        diagnostic%RejectedTrials=diagnostic%RejectedTrials+1
        alpha=0.5_DP*alpha
      END DO
      IF (.NOT.accepted) THEN
        ierr=InitChemistryNoConvergence
        diagnostic%FailedStage='chemical initialization backtracking'
        RETURN
      END IF
      v=trial
      c=trialState
      r=rt
      jr=jt
      norm=trialNorm
      diagnostic%Iterations=iter
      diagnostic%ScaledResidual=norm
    END DO
    IF (norm>options%Tolerance) THEN
      diagnostic%FailedStage='chemical initialization iteration limit'
      ierr=InitChemistryNoConvergence
      RETURN
    END IF

    IF (chemicalOnly) THEN
      x=v
      diagnostic%FailedStage=''
      diagnostic%KernelError=0
      ierr=InitChemistryOK
      RETURN
    END IF
    diagnostic%FailedStage='gas stability / pressure consistency'
    diagnostic%LnBubblePressureRatio=c%Phase%LnBubblePressureRatio
    diagnostic%LogPressureGap=c%Phase%LogPressureGap
    ierr=InitChemistryPhaseMismatch
    IF (seed%PressureFromBubble) THEN
      ! The original ideal-gas database path is a single evaluation.
      ! With the water-vapor override, the bubble pressure depends on Pw.
      ! Iterate Pw=Pbubble(Pw)-Pc at fixed T/chemistry/Sg; evaluate the
      ! full constitutive state and require the same phase tolerance.
      ! This is a contraction in the supported liquid range. Reject
      ! nonconvergence or invalid trial pressures, never silently clip.
      DO i=1,MERGE(40,1,a%IAPWSWaterGas>0)
        lnBubble=LOG(GasFugacityReferencePa)+c%Phase%LnBubblePressureRatio
        IF (lnBubble>=LOG(HUGE(1.0_DP)) .OR. lnBubble<=LOG(TINY(1.0_DP))) RETURN
        v(iw)=EXP(lnBubble)-c%CapillaryPressurePa
        IF (v(iw)<=0.0_DP) RETURN
        CALL EvaluateCellChemistry(a,v,c,status)
        IF (status/=CellChemistryOK) THEN
          diagnostic%FailedStage=c%FailedKernel
          diagnostic%KernelError=c%KernelError
          ierr=InitChemistryKernelFailure
          RETURN
        END IF
        IF (ABS(c%Phase%LogPressureGap)<=options%PhaseTolerance) EXIT
      END DO
      CALL InitialSystem(a,seed,c,cols,r,jr,status)
      IF (status/=InitChemistryOK) THEN
        ierr=status
        RETURN
      END IF
      diagnostic%ScaledResidual=MAXVAL(ABS(r))
      IF (diagnostic%ScaledResidual>options%Tolerance) RETURN
    END IF
    diagnostic%LogPressureGap=c%Phase%LogPressureGap
    diagnostic%LnBubblePressureRatio=c%Phase%LnBubblePressureRatio
    IF (v(is)==0.0_DP) THEN
      IF (c%Phase%LogPressureGap< -options%PhaseTolerance) RETURN
    ELSE
      ! Do not use only MIN(Sg,gap): a tiny nonzero gas fraction must
      ! still meet the two-phase fugacity/mechanical pressure equality.
      IF (ABS(c%Phase%LogPressureGap)>options%PhaseTolerance) RETURN
    END IF
    x=v
    diagnostic%FailedStage=''
    diagnostic%KernelError=0
    ierr=InitChemistryOK
  END SUBROUTINE SolveInitialCondition
END MODULE InitializeMultiphaseChemistry
