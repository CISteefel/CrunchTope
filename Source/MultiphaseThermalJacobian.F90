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

MODULE MultiphaseThermalJacobian
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseJacobian
  USE MultiphaseResidual, ONLY: EvaluateComponentInventoryDifferential, &
       EvaluateCellResidualDifferential,MultiphaseResidualOK
  USE EnergyBalance
  USE SolveMultiphase, ONLY: InitializeMultiphaseNewtonControls, &
       MultiphaseNewtonOK,MultiphaseNewtonInvalidInput
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Append temperature [K] and integrated energy residual [W].
  ! No change to legacy component, exchange, surface, potential,
  ! ionic-strength, water-activity, H2O/pressure or phase indices.
  ! J(equation,variable). Directions include ALL constitutive chain rules
  ! with respect to the actual primary unknowns, including T-dependent
  ! chemistry, phase equilibrium, density, viscosity and transport.
  ! Use the SAME phase states, Darcy donors, geometry and diffusion
  ! rates in the energy and component residuals and their derivatives.
  ! The caller supplies energy face directions and species enthalpies;
  ! no assumption about diffusion reference frame is made here.
  ! Independent of PETSc and legacy state; no global arrays allocated.

  TYPE, PUBLIC :: MultiphaseThermalLayout
    TYPE(MultiphaseBlockLayout) :: Isothermal
    INTEGER(I4B) :: nEquation=0,Temperature=0,EnergyRow=0
  END TYPE

  INTEGER(I4B), PARAMETER, PUBLIC :: ThermalJacobianOK=0, &
       ThermalJacobianInvalidSize=1,ThermalJacobianInvalidState=2, &
       ThermalJacobianKernelFailure=3

  PUBLIC :: InitializeMultiphaseThermalLayout,InitializeThermalNewtonControls
  PUBLIC :: BuildThermalLocalJacobianBlock,AddThermalInternalFaceJacobian

CONTAINS

  PURE SUBROUTINE InitializeMultiphaseThermalLayout(ncomp,nexchange,nsurf,npot,WaterIndex,L,ierr)
    INTEGER(I4B), INTENT(IN) :: ncomp,nexchange,nsurf,npot,WaterIndex
    TYPE(MultiphaseThermalLayout), INTENT(OUT) :: L
    INTEGER(I4B), INTENT(OUT) :: ierr
    CALL InitializeMultiphaseBlockLayout(ncomp,nexchange,nsurf,npot,WaterIndex,L%Isothermal,ierr)
    IF (ierr/=MultiphaseJacobianOK) RETURN
    L%nEquation=L%Isothermal%nEquation+1
    L%Temperature=L%nEquation
    L%EnergyRow=L%nEquation
    ierr=ThermalJacobianOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION ValidLayout(L) RESULT(ok)
    TYPE(MultiphaseThermalLayout), INTENT(IN) :: L
    ok=L%Isothermal%nComponent>=1 .AND. L%Isothermal%nAuxiliary>=2 .AND. &
       L%Isothermal%nEquation==L%Isothermal%nComponent+L%Isothermal%nAuxiliary+1 .AND. &
       L%nEquation==L%Isothermal%nEquation+1 .AND. L%Temperature==L%nEquation .AND. &
       L%EnergyRow==L%nEquation
  END FUNCTION

  PURE SUBROUTINE InitializeThermalNewtonControls(L,SatGasUpper,PressureScalePa,MinimumPressurePa, &
       TemperatureScaleK,MinimumTemperatureK,MaximumTemperatureK,TemperatureStepK, &
       ColumnScale,Lower,Upper,MaxCorrection,ierr)
    TYPE(MultiphaseThermalLayout), INTENT(IN) :: L
    REAL(DP), INTENT(IN) :: SatGasUpper(:),PressureScalePa,MinimumPressurePa
    REAL(DP), INTENT(IN) :: TemperatureScaleK,MinimumTemperatureK,MaximumTemperatureK,TemperatureStepK
    REAL(DP), INTENT(OUT) :: ColumnScale(:),Lower(:),Upper(:),MaxCorrection(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,j,k,t,ni
    ColumnScale=0.0_DP
    Lower=0.0_DP
    Upper=0.0_DP
    MaxCorrection=0.0_DP
    ierr=MultiphaseNewtonInvalidInput
    IF (.NOT.ValidLayout(L) .OR. SIZE(SatGasUpper)<1) RETURN
    IF (L%nEquation>HUGE(n)/SIZE(SatGasUpper)) RETURN
    n=L%nEquation*SIZE(SatGasUpper)
    IF (SIZE(ColumnScale)/=n .OR. SIZE(Lower)/=n .OR. SIZE(Upper)/=n .OR. SIZE(MaxCorrection)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([TemperatureScaleK,MinimumTemperatureK,MaximumTemperatureK,TemperatureStepK]))) RETURN
    IF (MIN(TemperatureScaleK,MinimumTemperatureK,TemperatureStepK)<=0.0_DP) RETURN
    IF (MaximumTemperatureK<=MinimumTemperatureK) RETURN
    ni=L%Isothermal%nEquation
    DO j=1,SIZE(SatGasUpper)
      k=(j-1)*L%nEquation
      CALL InitializeMultiphaseNewtonControls(L%Isothermal,SatGasUpper(j:j),PressureScalePa,MinimumPressurePa, &
           ColumnScale(k+1:k+ni),Lower(k+1:k+ni),Upper(k+1:k+ni),MaxCorrection(k+1:k+ni),ierr)
      IF (ierr/=MultiphaseNewtonOK) RETURN
      t=k+L%Temperature
      ColumnScale(t)=TemperatureScaleK
      Lower(t)=MinimumTemperatureK
      Upper(t)=MaximumTemperatureK
      MaxCorrection(t)=TemperatureStepK
    END DO
    ierr=MultiphaseNewtonOK
  END SUBROUTINE

  PURE LOGICAL FUNCTION SameState(C,E,D,ED) RESULT(ok)
    TYPE(JacobianCellState), INTENT(IN) :: C
    TYPE(EnergyCellState), INTENT(IN) :: E
    TYPE(JacobianCellDirection), INTENT(IN) :: D(:)
    TYPE(EnergyCellDirection), INTENT(IN) :: ED(:)
    INTEGER :: j
    ! Shared fields must originate from one constitutive evaluation.
    ok=.FALSE.
    IF (C%Porosity/=E%Porosity .OR. C%GasSaturation/=E%GasSaturation) RETURN
    IF (SIZE(D)/=SIZE(ED)) RETURN
    DO j=1,SIZE(D)
      IF (D(j)%dPorosity/=ED(j)%dPorosity .OR. D(j)%dGasSaturation/=ED(j)%dGasSaturation) RETURN
    END DO
    ok=.TRUE.
  END FUNCTION

  PURE SUBROUTINE BuildThermalLocalJacobianBlock(L,C,D,E,ED,V,dtSec,Block,ierr)
    TYPE(MultiphaseThermalLayout), INTENT(IN) :: L
    TYPE(JacobianCellState), INTENT(IN) :: C
    TYPE(JacobianCellDirection), INTENT(IN) :: D(:)
    TYPE(EnergyCellState), INTENT(IN) :: E
    TYPE(EnergyCellDirection), INTENT(IN) :: ED(:)
    REAL(DP), INTENT(IN) :: V,dtSec
    REAL(DP), INTENT(OUT) :: Block(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ni,n
    INTEGER(I4B) :: status
    REAL(DP) :: dMobile(SIZE(Block,1)),dTotal(SIZE(Block,1)),zero(SIZE(Block,1))
    Block=0.0_DP
    ierr=ThermalJacobianInvalidSize
    IF (.NOT.ValidLayout(L)) RETURN
    nc=L%Isothermal%nComponent
    ni=L%Isothermal%nEquation
    n=L%nEquation
    IF (ANY(SHAPE(Block)/=[n,n]) .OR. SIZE(D)/=n .OR. SIZE(ED)/=n) RETURN
    ierr=ThermalJacobianInvalidState
    IF (.NOT.SameState(C,E,D,ED)) RETURN

    ! Preserve the validated isothermal block, evaluated at current T.
    ierr=ThermalJacobianKernelFailure
    CALL BuildLocalJacobianBlock(L%Isothermal,C,D(:ni),V,dtSec,Block(:ni,:ni),status)
    IF (status/=MultiphaseJacobianOK) RETURN

    ! Missing temperature column: same conservation derivatives,
    ! auxiliary equations and phase constraint as the other columns.
    ASSOCIATE (Tcol=>D(L%Temperature))
      ierr=ThermalJacobianInvalidState
      IF (.NOT.ALLOCATED(Tcol%dLiquidComponent) .OR. .NOT.ALLOCATED(Tcol%dGasComponent) .OR. &
           .NOT.ALLOCATED(Tcol%dStored) .OR. .NOT.ALLOCATED(Tcol%dTransfer) .OR. &
           .NOT.ALLOCATED(Tcol%dExternal) .OR. .NOT.ALLOCATED(Tcol%dAuxiliaryResidual)) RETURN
      IF (SIZE(Tcol%dLiquidComponent)/=nc .OR. SIZE(Tcol%dGasComponent)/=nc .OR. &
           SIZE(Tcol%dStored)/=nc .OR. SIZE(Tcol%dTransfer)/=nc .OR. SIZE(Tcol%dExternal)/=nc .OR. &
           SIZE(Tcol%dAuxiliaryResidual)/=L%Isothermal%nAuxiliary) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(Tcol%dAuxiliaryResidual)) .OR. .NOT.IEEE_IS_FINITE(Tcol%dPhaseResidual)) RETURN
      ierr=ThermalJacobianKernelFailure
      CALL EvaluateComponentInventoryDifferential(C%Porosity,C%GasSaturation,C%LiquidComponent,C%GasComponent, &
           Tcol%dPorosity,Tcol%dGasSaturation,Tcol%dLiquidComponent,Tcol%dGasComponent,Tcol%dStored, &
           dMobile(:nc),dTotal(:nc),status)
      IF (status/=MultiphaseResidualOK) RETURN
      zero=0.0_DP
      CALL EvaluateCellResidualDifferential(V,dtSec,dTotal(:nc),zero(:nc), &
           Tcol%dTransfer,Tcol%dExternal,Block(:nc,L%Temperature),status)
      IF (status/=MultiphaseResidualOK) RETURN
      Block(nc+1:ni-1,L%Temperature)=Tcol%dAuxiliaryResidual
      Block(L%Isothermal%PhaseRow,L%Temperature)=Tcol%dPhaseResidual
    END ASSOCIATE
    ! Full energy row, not just dR_energy/dT.
    CALL BuildEnergyLocalJacobianRow(E,ED,V,dtSec,Block(L%EnergyRow,:),status)
    IF (status/=EnergyBalanceOK) RETURN
    ierr=ThermalJacobianOK
  END SUBROUTINE

  SUBROUTINE AddThermalInternalFaceJacobian(L,A,B,DA,DB,EA,EB,DEA,DEB,Stoich,Cache,EC, &
       DFA,DFB,LL,LR,RL,RR,ierr)
    TYPE(MultiphaseThermalLayout), INTENT(IN) :: L
    TYPE(JacobianCellState), INTENT(IN) :: A,B
    TYPE(JacobianCellDirection), INTENT(IN) :: DA(:),DB(:)
    TYPE(EnergyCellState), INTENT(IN) :: EA,EB
    TYPE(EnergyCellDirection), INTENT(IN) :: DEA(:),DEB(:)
    REAL(DP), INTENT(IN) :: Stoich(:,:)
    TYPE(JacobianFaceCache), INTENT(IN) :: Cache
    TYPE(EnergyFaceCache), INTENT(IN) :: EC
    TYPE(EnergyFaceDirection), INTENT(IN) :: DFA(:),DFB(:)
    REAL(DP), INTENT(INOUT) :: LL(:,:),LR(:,:),RL(:,:),RR(:,:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(JacobianCellDirection) :: zero
    REAL(DP) :: dFL(SIZE(Stoich,2),SIZE(DA)),dFR(SIZE(Stoich,2),SIZE(DB))
    REAL(DP) :: eLL(SIZE(DA)),eLR(SIZE(DB)),eRL(SIZE(DA)),eRR(SIZE(DB))
    INTEGER :: nc,n,k
    INTEGER(I4B) :: status
    ierr=ThermalJacobianInvalidSize
    IF (.NOT.ValidLayout(L)) RETURN
    nc=L%Isothermal%nComponent
    n=L%nEquation
    IF (SIZE(Stoich,2)/=nc .OR. SIZE(DA)/=n .OR. SIZE(DB)/=n) RETURN
    IF (SIZE(DEA)/=n .OR. SIZE(DEB)/=n .OR. SIZE(DFA)/=n .OR. SIZE(DFB)/=n) RETURN
    IF (ANY(SHAPE(LL)/=[n,n]) .OR. ANY(SHAPE(LR)/=[n,n]) .OR. &
         ANY(SHAPE(RL)/=[n,n]) .OR. ANY(SHAPE(RR)/=[n,n])) RETURN
    ierr=ThermalJacobianInvalidState
    IF (.NOT.SameState(A,EA,DA,DEA) .OR. .NOT.SameState(B,EB,DB,DEB)) RETURN
    ! The two energy fluxes must be built from the actual mass-cache
    ! Darcy rates (including the same active donors).
    IF (.NOT.Cache%Ready .OR. .NOT.EC%Ready) RETURN
    IF (Cache%LiquidFlux%VolumeRate/=EC%LiquidFlux%VolumeRate .OR. &
         Cache%GasFlux%VolumeRate/=EC%GasFlux%VolumeRate .OR. &
         Cache%LiquidFlux%UpstreamSide/=EC%LiquidFlux%UpstreamSide .OR. &
         Cache%GasFlux%UpstreamSide/=EC%GasFlux%UpstreamSide) RETURN
    ierr=ThermalJacobianKernelFailure
    CALL InitializeJacobianDirection(L%Isothermal,INT(SIZE(Stoich,1),I4B),zero,status)
    IF (status/=MultiphaseJacobianOK) RETURN
    DO k=1,n
      CALL EvaluateFaceJacobianDirection(L%Isothermal,A,B,DA(k),zero,Stoich,Cache,dFL(:,k),status)
      IF (status/=MultiphaseJacobianOK) RETURN
      CALL EvaluateFaceJacobianDirection(L%Isothermal,A,B,zero,DB(k),Stoich,Cache,dFR(:,k),status)
      IF (status/=MultiphaseJacobianOK) RETURN
    END DO
    eLL=0.0_DP
    eLR=0.0_DP
    eRL=0.0_DP
    eRR=0.0_DP
    CALL AddEnergyFaceJacobianRows(EA,EB,DEA,DEB,EC,DFA,DFB,eLL,eLR,eRL,eRR,status)
    IF (status/=EnergyBalanceOK) RETURN

    ! Scatter only once all component and energy derivatives succeed.
    LL(:nc,:)=LL(:nc,:)+dFL
    RL(:nc,:)=RL(:nc,:)-dFL
    LR(:nc,:)=LR(:nc,:)+dFR
    RR(:nc,:)=RR(:nc,:)-dFR
    LL(L%EnergyRow,:)=LL(L%EnergyRow,:)+eLL
    LR(L%EnergyRow,:)=LR(L%EnergyRow,:)+eLR
    RL(L%EnergyRow,:)=RL(L%EnergyRow,:)+eRL
    RR(L%EnergyRow,:)=RR(L%EnergyRow,:)+eRR
    ierr=ThermalJacobianOK
  END SUBROUTINE
END MODULE MultiphaseThermalJacobian
