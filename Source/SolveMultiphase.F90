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

MODULE SolveMultiphase
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseJacobian, ONLY: MultiphaseBlockLayout
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: MP_OUTPUT_UNIT=>OUTPUT_UNIT
  IMPLICIT NONE
  PRIVATE

  ! Isothermal Newton driver with fixed-size cell blocks:
  ! pressure replaces ln(C_H2O) at ikh2o; S_g is appended.
  ! All component equations, including H2O, remain conservation rows.
  !
  ! Callback interface separates the Newton algorithm from PETSc:
  ! Residual(x) evaluates physical residuals at the requested complete
  ! trial state, including current phase branches and upwind choices.
  ! LinearStep(x,scaledR,rowScale,columnScale) assembles J at that SAME
  ! state and solves (Dr^-1 J Dx) dz = -Dr^-1 R.
  ! The driver updates x by Dx*dz, with step caps and backtracking.
  ! J is ordered (equation,unknown), unlike legacy fjac.
  !
  ! Scales and bounds are fixed during each nonlinear solve. In particular
  ! a small component row needs a suitable characteristic rate, not the
  ! water row's scale. User/caller chooses row scales for mass balances
  ! and for closures. Pressure uses Pa; saturation and logarithms are
  ! dimensionless. No unit mixing in the convergence test.
  !
  ! This driver is independent of mesh, PETSc and global arrays.
  ! It NEVER commits an unsuccessful x. Callbacks must be repeatable,
  ! use a fixed old-time inventory and timestep, and not commit history
  ! or irreversible chemistry during trial evaluations. Caller restores
  ! any external work arrays after failure and commits state on success.
  ! Production timestep retry, sparse assembly and KSP are external.
  ! The reference dense linear solver is ONLY for small verification
  ! problems (n <= 128); the driver never allocates a dense Jacobian.

  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonInvalidInput=1
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonResidualFailure=2
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonLinearFailure=3
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonLineSearchFailure=4
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonIterationLimit=5
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonAllocationFailure=6
  INTEGER(I4B), PARAMETER, PUBLIC :: MultiphaseNewtonStagnation=7

  INTEGER(I4B), PARAMETER, PUBLIC :: DenseNewtonOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: DenseNewtonInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: DenseNewtonSingular=2
  REAL(DP), PARAMETER :: Wide=1.0E100_DP,Small=1.0E-100_DP

  TYPE, PUBLIC :: MultiphaseNewtonOptions
    INTEGER(I4B) :: MaxIterations=50
    INTEGER(I4B) :: MaxBacktracks=30
    REAL(DP) :: ResidualTolerance=1.0E-8_DP
    REAL(DP) :: ArmijoFactor=1.0E-4_DP
    REAL(DP) :: BacktrackFactor=0.5_DP
    REAL(DP) :: MinimumStepFactor=1.0E-10_DP
    ! Grid adapters may opt into trial-timestep scaling and a physical
    ! integrated mass/energy budget guard. Standalone callers retain
    ! their supplied fixed scales unless they explicitly opt in.
    LOGICAL :: AdaptiveRowScaling=.FALSE.
    REAL(DP) :: BalanceTolerance=0.0_DP
    ! Optional early rejection: both scaled residual norms must fail
    ! to improve sufficiently over this many ACCEPTED Newton iterates.
    ! Zero disables the safeguard (legacy behavior). Never relax convergence.
    INTEGER(I4B) :: StagnationWindow=0
    REAL(DP) :: StagnationMinReduction=0.01_DP
    LOGICAL :: TraceNewton=.FALSE.,TraceMinerals=.FALSE.
    INTEGER(I4B) :: TraceBlockSize=0
    ! Optional legacy-style clipping of each physical correction, followed
    ! by the same residual-merit backtracking. Default preserves the
    ! exact Newton direction via a single global correction cap.
    LOGICAL :: ComponentwiseDamping=.FALSE.
    ! Hybrid damping: clip ONE selected log primary in each cell,
    ! then apply the normal global cap to the entire corrected vector.
    ! The option is independent of trace layout and disabled by default.
    INTEGER(I4B) :: SelectiveDampingSlot=0, DampingBlockSize=0
  END TYPE

  TYPE, PUBLIC :: MultiphaseNewtonStatistics
    INTEGER(I4B) :: Iterations=0,ResidualEvaluations=0,LinearSolves=0
    INTEGER(I4B) :: RejectedTrials=0,InvalidTrials=0,LastCallbackError=0
    REAL(DP) :: InitialScaledResidual=HUGE(1.0_DP)
    REAL(DP) :: FinalScaledResidual=HUGE(1.0_DP)
    REAL(DP) :: LastStepFactor=0.0_DP,LastScaledCorrection=0.0_DP
  END TYPE

  ABSTRACT INTERFACE
    SUBROUTINE NewtonResidualEvaluator(x,R,ierr)
      IMPORT DP,I4B
      REAL(DP), INTENT(IN) :: x(:)
      REAL(DP), INTENT(OUT) :: R(:)
      INTEGER(I4B), INTENT(OUT) :: ierr
    END SUBROUTINE
    SUBROUTINE NewtonLinearStep(x,ScaledResidual,RowScale,ColumnScale,dScaled,ierr)
      IMPORT DP,I4B
      REAL(DP), INTENT(IN) :: x(:),ScaledResidual(:),RowScale(:),ColumnScale(:)
      REAL(DP), INTENT(OUT) :: dScaled(:)
      INTEGER(I4B), INTENT(OUT) :: ierr
    END SUBROUTINE
    ! Optional independent convergence test, at the state most recently
    ! evaluated by EvaluateResidual. No history may be committed here.
    LOGICAL FUNCTION NewtonConvergenceCheck()
    END FUNCTION
  END INTERFACE

  PUBLIC :: InitializeMultiphaseNewtonControls,SolveMultiphaseNewton
  PUBLIC :: SolveDenseNewtonStep,NewtonResidualEvaluator,NewtonLinearStep,NewtonConvergenceCheck

CONTAINS

  PURE SUBROUTINE InitializeMultiphaseNewtonControls(Layout,SatGasUpper,PressureScalePa, &
          MinimumPressurePa,ColumnScale,Lower,Upper,MaxCorrection,ierr)
    ! Flat vectors use cell-major ordering: (cell-1)*nEquation+index.
    ! Default pressure scale and pressure-step cap are the same supplied
    ! reference pressure in Pa. Default log correction cap = 2, S_g = .15.
    ! Caller may tighten the log limits (e.g. pH) or relax them (e.g. O2)
    ! and set auxiliary-variable scales, caps and bounds individually.
    ! The default +/-600 log bound is a numerical safeguard, not a
    ! thermodynamic constraint. Auxiliary variables other than ln(I)
    ! and ln(a_w) are unrestricted here. Positive pressure is absolute.
    TYPE(MultiphaseBlockLayout), INTENT(IN) :: Layout
    REAL(DP), INTENT(IN) :: SatGasUpper(:),PressureScalePa,MinimumPressurePa
    REAL(DP), INTENT(OUT) :: ColumnScale(:),Lower(:),Upper(:),MaxCorrection(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,neq,ncell,n,i,j,p,s
    ColumnScale=0.0_DP
    Lower=0.0_DP
    Upper=0.0_DP
    MaxCorrection=0.0_DP
    ierr=MultiphaseNewtonInvalidInput
    nc=Layout%nComponent
    neq=Layout%nEquation
    ncell=SIZE(SatGasUpper)
    IF (nc<1 .OR. ncell<1 .OR. neq/=nc+Layout%nAuxiliary+1 .OR. Layout%nAuxiliary<2) RETURN
    IF (Layout%Pressure<1 .OR. Layout%Pressure>nc .OR. Layout%GasSaturation/=neq) RETURN
    IF (Layout%PhaseRow/=neq .OR. Layout%WaterActivity/=neq-1 .OR. Layout%IonicStrength/=neq-2) RETURN
    IF (neq>HUGE(n)/ncell) RETURN
    n=neq*ncell
    IF (SIZE(ColumnScale)/=n .OR. SIZE(Lower)/=n .OR. SIZE(Upper)/=n .OR. SIZE(MaxCorrection)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(SatGasUpper))) RETURN
    IF (ANY(SatGasUpper<0.0_DP) .OR. ANY(SatGasUpper>=1.0_DP)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([PressureScalePa,MinimumPressurePa]))) RETURN
    IF (MIN(PressureScalePa,MinimumPressurePa)<Small .OR. MAX(PressureScalePa,MinimumPressurePa)>Wide) RETURN
    ColumnScale=1.0_DP
    Lower=-Wide
    Upper=Wide
    MaxCorrection=2.0_DP
    DO i=1,ncell
      j=(i-1)*neq
      Lower(j+1:j+nc)=-600.0_DP
      Upper(j+1:j+nc)=600.0_DP
      Lower(j+Layout%IonicStrength:j+Layout%WaterActivity)=-600.0_DP
      Upper(j+Layout%IonicStrength:j+Layout%WaterActivity)=600.0_DP
      p=j+Layout%Pressure
      ColumnScale(p)=PressureScalePa
      MaxCorrection(p)=PressureScalePa
      Lower(p)=MinimumPressurePa
      Upper(p)=Wide
      s=j+Layout%GasSaturation
      ColumnScale(s)=0.1_DP
      MaxCorrection(s)=0.15_DP
      Lower(s)=0.0_DP
      Upper(s)=SatGasUpper(i)
    END DO
    ierr=MultiphaseNewtonOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidPositiveScale(a) RESULT(ok)
    REAL(DP), INTENT(IN) :: a(:)
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE(a))) RETURN
    IF (ANY(a<Small) .OR. ANY(a>Wide)) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE LOGICAL FUNCTION ValidOptions(o) RESULT(ok)
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: o
    ok=.FALSE.
    IF (.NOT.ALL(IEEE_IS_FINITE([o%ResidualTolerance,o%ArmijoFactor,o%BacktrackFactor,o%MinimumStepFactor]))) RETURN
    IF (.NOT.IEEE_IS_FINITE(o%BalanceTolerance)) RETURN
    IF (o%BalanceTolerance<0.0_DP .OR. o%BalanceTolerance>=1.0_DP) RETURN
    IF (o%MaxIterations<1 .OR. o%MaxBacktracks<0) RETURN
    IF (o%StagnationWindow/=0 .AND. (o%StagnationWindow<2 .OR. o%StagnationWindow>o%MaxIterations)) RETURN
    IF (.NOT.IEEE_IS_FINITE(o%StagnationMinReduction)) RETURN
    IF (o%StagnationMinReduction<=0.0_DP .OR. o%StagnationMinReduction>=1.0_DP) RETURN
    IF (o%TraceBlockSize<0) RETURN
    IF (o%SelectiveDampingSlot<0 .OR. o%DampingBlockSize<0) RETURN
    IF (o%SelectiveDampingSlot>0) THEN
      IF (o%ComponentwiseDamping) RETURN
      IF (o%DampingBlockSize<o%SelectiveDampingSlot) RETURN
    END IF
    IF (o%ResidualTolerance<=0.0_DP .OR. o%ResidualTolerance>=1.0_DP) RETURN
    IF (o%ArmijoFactor<=0.0_DP .OR. o%ArmijoFactor>=1.0_DP) RETURN
    IF (o%BacktrackFactor<=0.0_DP .OR. o%BacktrackFactor>=1.0_DP) RETURN
    IF (o%MinimumStepFactor<=0.0_DP .OR. o%MinimumStepFactor>1.0_DP) RETURN
    ok=.TRUE.
  END FUNCTION

  PURE REAL(DP) FUNCTION SafeNorm2(a) RESULT(v)
    REAL(DP), INTENT(IN) :: a(:)
    REAL(DP) :: m
    m=MAXVAL(ABS(a))
    v=0.0_DP
    IF (m>0.0_DP) v=m*SQRT(SUM((a/m)**2))
  END FUNCTION

  SUBROUTINE SolveMultiphaseNewton(x,RowScale,ColumnScale,Lower,Upper,MaxCorrection, &
          Options,EvaluateResidual,LinearStep,Stats,ierr,CheckConvergence)
    REAL(DP), INTENT(INOUT) :: x(:)
    REAL(DP), INTENT(IN) :: RowScale(:),ColumnScale(:),Lower(:),Upper(:),MaxCorrection(:)
    TYPE(MultiphaseNewtonOptions), INTENT(IN) :: Options
    PROCEDURE(NewtonResidualEvaluator) :: EvaluateResidual
    PROCEDURE(NewtonLinearStep) :: LinearStep
    PROCEDURE(NewtonConvergenceCheck), OPTIONAL :: CheckConvergence
    TYPE(MultiphaseNewtonStatistics), INTENT(OUT) :: Stats
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), ALLOCATABLE :: Work(:),Trial(:),R(:),TrialR(:),dScaled(:),Correction(:)
    REAL(DP), ALLOCATABLE :: normHistory(:),meritHistory(:)
    REAL(DP) :: normR,merit,trialNorm,trialMerit,alpha,ratio,capAlpha,factor,lastTrialAlpha
    INTEGER :: n,it,bt,allocError,window,historyIndex,stride,capIndex,resIndex
    INTEGER :: capCell,capSlot,resCell,resSlot,backtracksBefore,invalidBefore
    INTEGER :: k,clippedSlots
    INTEGER(I4B) :: code
    LOGICAL :: accepted,validTrial,converged,trialConverged

    Stats=MultiphaseNewtonStatistics()
    ierr=MultiphaseNewtonInvalidInput
    n=SIZE(x)
    IF (n<1) RETURN
    IF (SIZE(RowScale)/=n .OR. SIZE(ColumnScale)/=n .OR. SIZE(Lower)/=n .OR. &
        SIZE(Upper)/=n .OR. SIZE(MaxCorrection)/=n) RETURN
    IF (.NOT.ValidOptions(Options)) RETURN
    IF (Options%TraceBlockSize>0) THEN
      IF (MOD(n,Options%TraceBlockSize)/=0) RETURN
    END IF
    IF (Options%SelectiveDampingSlot>0) THEN
      IF (MOD(n,Options%DampingBlockSize)/=0) RETURN
    END IF
    IF (.NOT.ValidPositiveScale(RowScale) .OR. .NOT.ValidPositiveScale(ColumnScale) .OR. &
        .NOT.ValidPositiveScale(MaxCorrection)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(x)) .OR. .NOT.ALL(IEEE_IS_FINITE(Lower)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(Upper))) RETURN
    IF (MAX(MAXVAL(ABS(x)),MAXVAL(ABS(Lower)),MAXVAL(ABS(Upper)))>Wide) RETURN
    IF (ANY(Lower>Upper) .OR. ANY(x<Lower) .OR. ANY(x>Upper)) RETURN
    ALLOCATE(Work(n),Trial(n),R(n),TrialR(n),dScaled(n),Correction(n),STAT=allocError)
    IF (allocError/=0) THEN
      ierr=MultiphaseNewtonAllocationFailure
      RETURN
    END IF
    window=Options%StagnationWindow
    factor=1.0_DP-Options%StagnationMinReduction
    IF (window>0) THEN
      ALLOCATE(normHistory(window),meritHistory(window),STAT=allocError)
      IF (allocError/=0) THEN
        ierr=MultiphaseNewtonAllocationFailure
        RETURN
      END IF
    END IF
    stride=MAX(1,Options%TraceBlockSize)
    Work=x
    CALL EvaluateResidual(Work,R,code)
    Stats%ResidualEvaluations=1
    ierr=MultiphaseNewtonResidualFailure
    IF (code/=0) THEN
      Stats%LastCallbackError=code
      RETURN
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE(R))) RETURN
    IF (MAXVAL(ABS(R))>Wide) RETURN
    R=R/RowScale
    normR=MAXVAL(ABS(R))
    merit=SafeNorm2(R)
    Stats%InitialScaledResidual=normR
    Stats%FinalScaledResidual=normR
    IF (window>0) THEN
      normHistory=normR
      meritHistory=merit
    END IF
    converged=normR<=Options%ResidualTolerance
    IF (converged .AND. PRESENT(CheckConvergence)) converged=CheckConvergence()
    IF (converged) THEN
      ierr=MultiphaseNewtonOK
      RETURN
    END IF

    DO it=1,Options%MaxIterations
      ! Reassemble at EACH accepted state; no stale upwind or phase branch.
      CALL LinearStep(Work,R,RowScale,ColumnScale,dScaled,code)
      Stats%LinearSolves=Stats%LinearSolves+1
      ierr=MultiphaseNewtonLinearFailure
      IF (code/=0) THEN
        Stats%LastCallbackError=code
        RETURN
      END IF
      IF (.NOT.ALL(IEEE_IS_FINITE(dScaled))) RETURN
      IF (MAXVAL(ABS(dScaled))>Wide) RETURN
      Correction=ColumnScale*dScaled
      ratio=MAXVAL(ABS(Correction)/MaxCorrection)
      alpha=1.0_DP
      IF (ratio>1.0_DP) alpha=1.0_DP/ratio
      capAlpha=alpha
      lastTrialAlpha=0.0_DP
      IF (Options%TraceNewton) THEN
        capIndex=0
        IF (ratio>1.0_DP) capIndex=MAXLOC(ABS(Correction)/MaxCorrection,DIM=1)
        capCell=0
        capSlot=0
        IF (capIndex>0) THEN
          capCell=(capIndex-1)/stride+1
          capSlot=MOD(capIndex-1,stride)+1
        END IF
        backtracksBefore=Stats%RejectedTrials
        invalidBefore=Stats%InvalidTrials
        IF (capIndex>0) THEN
          WRITE(MP_OUTPUT_UNIT,'(3(A,I0),5(A,ES22.13))') &
               'MP NEWTON LIMIT iter=',it,' cell=',capCell,' slot=',capSlot, &
               ' state=',Work(capIndex),' raw_delta=',Correction(capIndex), &
               ' limit=',MaxCorrection(capIndex),' scaled_row_residual=',R(capIndex), &
               ' global_cap_alpha=',capAlpha
        END IF
      END IF
      ! In the optional mode, cap each physical unknown independently.
      ! Unlike global damping this changes the direction, so a descent
      ! direction is not guaranteed. Start backtracking at unity on the
      ! CLIPPED vector. Require the existing nonlinear and balance checks;
      ! a failed line search is a normal recoverable timestep rejection.
      ! capAlpha in the trace still denotes the hypothetical GLOBAL cap.
      IF (Options%ComponentwiseDamping) THEN
        Correction=SIGN(MIN(ABS(Correction),MaxCorrection),Correction)
        alpha=1.0_DP
      ELSE IF (Options%SelectiveDampingSlot>0) THEN
        ! Clip only the selected component where its correction exceeds
        ! its limit. Leave all other directions intact, including the
        ! pressure, temperature and saturation corrections.
        clippedSlots=0
        DO k=Options%SelectiveDampingSlot,n,Options%DampingBlockSize
          IF (ABS(Correction(k))<=MaxCorrection(k)) CYCLE
          Correction(k)=SIGN(MaxCorrection(k),Correction(k))
          clippedSlots=clippedSlots+1
        END DO
        IF (clippedSlots>0) THEN
          ! Recompute the global correction cap on the modified vector.
          ! A non-selected variable may still require global damping.
          ratio=MAXVAL(ABS(Correction)/MaxCorrection)
          alpha=1.0_DP
          IF (ratio>1.0_DP) alpha=1.0_DP/ratio
          IF (Options%TraceNewton) WRITE(MP_OUTPUT_UNIT,'(2(A,I0),2(A,ES22.13))') &
               'MP NEWTON SELECTIVE iter=',it,' clipped_slots=',clippedSlots, &
               ' raw_global_alpha=',capAlpha,' global_alpha_after_clip=',alpha
        END IF
      END IF
      accepted=.FALSE.
      ierr=MultiphaseNewtonLineSearchFailure

      DO bt=0,Options%MaxBacktracks
        IF (alpha<Options%MinimumStepFactor) EXIT
        ! The default global cap preserves the direction. Projection allows
        ! an exact S_g=0 on disappearance; fraction-to-boundary alone can
        ! stall at this endpoint. It is ONLY a trial-state safeguard:
        ! convergence still requires EVERY residual, including phase MIN.
        Trial=MIN(Upper,MAX(Lower,Work+alpha*Correction))
        IF (ALL(Trial==Work)) EXIT
        lastTrialAlpha=alpha
        CALL EvaluateResidual(Trial,TrialR,code)
        Stats%ResidualEvaluations=Stats%ResidualEvaluations+1
        validTrial=code==0
        IF (validTrial) validTrial=ALL(IEEE_IS_FINITE(TrialR))
        IF (validTrial) validTrial=MAXVAL(ABS(TrialR))<=Wide
        IF (validTrial) THEN
          TrialR=TrialR/RowScale
          trialNorm=MAXVAL(ABS(TrialR))
          trialMerit=SafeNorm2(TrialR)
          ! Sufficient reduction of the scaled residual 2-norm, or
          ! convergence in the scaled infinity norm. This is a simple
          ! merit backtracking rule, not a full projected Newton theorem.
          trialConverged=trialNorm<=Options%ResidualTolerance
          IF (trialConverged .AND. PRESENT(CheckConvergence)) trialConverged=CheckConvergence()
          IF (trialConverged .OR. &
              trialMerit<=(1.0_DP-Options%ArmijoFactor*alpha)*merit) THEN
            accepted=.TRUE.
            EXIT
          END IF
        ELSE
          Stats%InvalidTrials=Stats%InvalidTrials+1
          IF (code/=0) Stats%LastCallbackError=code
        END IF
        Stats%RejectedTrials=Stats%RejectedTrials+1
        alpha=alpha*Options%BacktrackFactor
      END DO
      IF (.NOT.accepted) THEN
        IF (Options%TraceNewton) THEN
          resIndex=MAXLOC(ABS(R),DIM=1)
          resCell=(resIndex-1)/stride+1
          resSlot=MOD(resIndex-1,stride)+1
          WRITE(MP_OUTPUT_UNIT,'(2(A,I0),3(A,ES13.5),6(A,I0))') &
               'MP NEWTON LINESEARCH FAILED iter=',it,' eval=',Stats%ResidualEvaluations, &
               ' residual=',normR,' cap_alpha=',capAlpha,' last_trial_alpha=',lastTrialAlpha, &
               ' cap_cell=',capCell,' cap_slot=',capSlot,' residual_cell=',resCell,' residual_slot=',resSlot, &
               ' backtracks=',Stats%RejectedTrials-backtracksBefore,' invalid=',Stats%InvalidTrials-invalidBefore
        END IF
        RETURN
      END IF

      Stats%LastScaledCorrection=MAXVAL(ABS((Trial-Work)/ColumnScale))
      Stats%LastStepFactor=alpha
      IF (Options%TraceNewton) THEN
        resIndex=MAXLOC(ABS(TrialR),DIM=1)
        resCell=(resIndex-1)/stride+1
        resSlot=MOD(resIndex-1,stride)+1
        WRITE(MP_OUTPUT_UNIT,'(2(A,I0),7(A,ES13.5),6(A,I0))') &
             'MP NEWTON iter=',it,' eval=',Stats%ResidualEvaluations, &
             ' r_before=',normR,' r_after=',trialNorm,' merit_before=',merit,' merit_after=',trialMerit, &
             ' cap_alpha=',capAlpha,' alpha=',alpha,' step_scaled=',Stats%LastScaledCorrection, &
             ' cap_cell=',capCell,' cap_slot=',capSlot,' residual_cell=',resCell,' residual_slot=',resSlot, &
             ' backtracks=',Stats%RejectedTrials-backtracksBefore,' invalid=',Stats%InvalidTrials-invalidBefore
      END IF
      Work=Trial
      R=TrialR
      normR=trialNorm
      merit=trialMerit
      Stats%Iterations=it
      Stats%FinalScaledResidual=normR
      ! A tiny Newton step is NOT sufficient to declare convergence.
      IF (trialConverged) THEN
        x=Work
        ierr=MultiphaseNewtonOK
        RETURN
      END IF
      ! Rolling window of accepted Newton iterates (not line-search trials).
      ! Require stagnation of BOTH norms: a slowly converging but productive
      ! solve, including a correction-capped phase transition, can continue.
      ! Check only after testing full nonlinear + physical convergence.
      IF (window>0) THEN
        historyIndex=MOD(it,window)+1
        IF (it>=window) THEN
          IF (merit>=factor*meritHistory(historyIndex) .AND. normR>=factor*normHistory(historyIndex)) THEN
            ierr=MultiphaseNewtonStagnation
            WRITE(MP_OUTPUT_UNIT,'(2(A,I0),4(A,ES13.5))') &
                 'MP NEWTON STAGNATION iter=',it,' window=',window, &
                 ' r_prior=',normHistory(historyIndex),' r_current=',normR, &
                 ' merit_prior=',meritHistory(historyIndex),' merit_current=',merit
            RETURN
          END IF
        END IF
        normHistory(historyIndex)=normR
        meritHistory(historyIndex)=merit
      END IF
    END DO
    ierr=MultiphaseNewtonIterationLimit
  END SUBROUTINE

  SUBROUTINE SolveDenseNewtonStep(J,ScaledResidual,RowScale,ColumnScale,dScaled,ierr)
    ! Small reference alternative to KSP: Gaussian elimination with
    ! partial pivoting on the SCALED matrix, no explicit inverse.
    ! A production adapter will use the same Dr^-1 J Dx convention in
    ! PETSc and check the KSP convergence reason before returning success.
    REAL(DP), INTENT(IN) :: J(:,:),ScaledResidual(:),RowScale(:),ColumnScale(:)
    REAL(DP), INTENT(OUT) :: dScaled(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), ALLOCATABLE :: A(:,:),b(:),row(:)
    REAL(DP) :: tmp,fac,pivotMin
    INTEGER :: n,k,i,p,allocError
    dScaled=0.0_DP
    n=SIZE(ScaledResidual)
    ierr=DenseNewtonInvalid
    IF (n<1 .OR. n>128) RETURN
    IF (ANY(SHAPE(J)/=[n,n]) .OR. SIZE(RowScale)/=n .OR. SIZE(ColumnScale)/=n .OR. SIZE(dScaled)/=n) RETURN
    IF (.NOT.ValidPositiveScale(RowScale) .OR. .NOT.ValidPositiveScale(ColumnScale)) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(J)) .OR. .NOT.ALL(IEEE_IS_FINITE(ScaledResidual))) RETURN
    IF (MAX(MAXVAL(ABS(J)),MAXVAL(ABS(ScaledResidual)))>Wide) RETURN
    ALLOCATE(A(n,n),b(n),row(n),STAT=allocError)
    IF (allocError/=0) RETURN
    DO k=1,n
      A(:,k)=J(:,k)*ColumnScale(k)/RowScale
    END DO
    b=-ScaledResidual
    IF (MAXVAL(ABS(A))>Wide) RETURN
    pivotMin=100.0_DP*EPSILON(1.0_DP)*MAXVAL(ABS(A))
    ierr=DenseNewtonSingular
    DO k=1,n
      p=k-1+MAXLOC(ABS(A(k:n,k)),DIM=1)
      IF (ABS(A(p,k))<=MAX(pivotMin,Small)) RETURN
      IF (p/=k) THEN
        row=A(k,:)
        A(k,:)=A(p,:)
        A(p,:)=row
        tmp=b(k)
        b(k)=b(p)
        b(p)=tmp
      END IF
      DO i=k+1,n
        fac=A(i,k)/A(k,k)
        A(i,k)=0.0_DP
        A(i,k+1:n)=A(i,k+1:n)-fac*A(k,k+1:n)
        b(i)=b(i)-fac*b(k)
      END DO
    END DO
    DO k=n,1,-1
      tmp=b(k)
      IF (k<n) tmp=tmp-DOT_PRODUCT(A(k,k+1:n),dScaled(k+1:n))
      dScaled(k)=tmp/A(k,k)
      IF (.NOT.IEEE_IS_FINITE(dScaled(k))) RETURN
      IF (ABS(dScaled(k))>Wide) RETURN
    END DO
    ierr=DenseNewtonOK
  END SUBROUTINE
END MODULE SolveMultiphase
