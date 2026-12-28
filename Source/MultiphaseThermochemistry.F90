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

MODULE MultiphaseThermochemistry
  USE crunchtype, ONLY: DP,I4B
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Cell-local thermochemical kernel for the new coupled solver.
  ! No legacy global arrays, side effects, or phase-specific Newton solves.
  ! External temperature is K; equilibrium fits use K, DH fits use Celsius.
  ! All returned equilibrium constants and activities are natural logarithms.
  ! Water's molality is fixed by its molecular weight (kg solvent basis);
  ! its independent aqueous activity is ln(a_w), NOT ln(m_w*a_w).
  ! Supply pressure/chemical derivatives of any future pressure correction
  ! to the mass-action differential. This module implements the ordinary
  ! temperature-only database fits, not SaltCreep or CO2 calc_mu corrections.
  ! No gas fugacity coefficient belongs in the aqueous database constants.

  INTEGER(I4B), PARAMETER, PUBLIC :: ThermochemistryOK=0
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermochemistryInvalidSize=1
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermochemistryInvalidState=2
  INTEGER(I4B), PARAMETER, PUBLIC :: ThermochemistryNumericRange=3
  INTEGER(I4B), PARAMETER, PUBLIC :: EquilibriumAqueousGasSurface=-1
  INTEGER(I4B), PARAMETER, PUBLIC :: EquilibriumMineral=1
  INTEGER(I4B), PARAMETER, PUBLIC :: ActivityUnity=0,ActivityDavies=1
  INTEGER(I4B), PARAMETER, PUBLIC :: ActivityHelgeson=2,ActivityWateq=3
  REAL(DP), PARAMETER :: Ln10=LOG(10.0_DP), CelsiusOffset=273.15_DP

  PUBLIC :: EvaluateEquilibriumConstants, EvaluateDebyeHuckelParameters
  PUBLIC :: SelectActivityModel, EvaluateLogActivities
  PUBLIC :: EvaluateAqueousSpeciation, EvaluateSpeciationDifferential

CONTAINS

  PURE SUBROUTINE EvaluateEquilibriumConstants(TemperatureK,UseTemperatureFit, &
       DatabaseLog10K,Fit,SignConvention,LnK,dLnKdT,ierr)
    ! Fit(j,1:5) = legacy as1 row. UseTemperatureFit = ntemp>1 and
    ! not explicitly frozen. Constant path takes the selected raw database
    ! or isothermal log10(K) (eqhom, eqgas, eqsurf, alnk), NOT keqaq.
    ! Read gas rows at nspec+kg, mineral rows in flattened reaction order.
    ! Mirrors keqcalc2, including the DIFFERENT mineral sign convention.
    REAL(DP), INTENT(IN) :: TemperatureK,DatabaseLog10K(:),Fit(:,:)
    LOGICAL, INTENT(IN) :: UseTemperatureFit
    INTEGER(I4B), INTENT(IN) :: SignConvention
    REAL(DP), INTENT(OUT) :: LnK(:),dLnKdT(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n
    REAL(DP) :: invT,fac
    n=SIZE(DatabaseLog10K)
    LnK=0.0_DP
    dLnKdT=0.0_DP
    ierr=ThermochemistryInvalidSize
    IF (SIZE(LnK)/=n .OR. SIZE(dLnKdT)/=n) RETURN
    IF (UseTemperatureFit) THEN
      IF (SIZE(Fit,1)/=n .OR. SIZE(Fit,2)/=5) RETURN
    END IF
    ierr=ThermochemistryInvalidState
    IF (.NOT.IEEE_IS_FINITE(TemperatureK)) RETURN
    IF (TemperatureK<=0.0_DP) RETURN
    IF (SignConvention/=EquilibriumAqueousGasSurface .AND. SignConvention/=EquilibriumMineral) RETURN
    fac=REAL(SignConvention,DP)*Ln10
    IF (UseTemperatureFit) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(Fit))) RETURN
      invT=1.0_DP/TemperatureK
      LnK=fac*(Fit(:,1)*LOG(TemperatureK)+Fit(:,2)+Fit(:,3)*TemperatureK+ &
               Fit(:,4)*invT+Fit(:,5)*invT**2)
      dLnKdT=fac*(Fit(:,1)*invT+Fit(:,3)-Fit(:,4)*invT**2-2.0_DP*Fit(:,5)*invT**3)
    ELSE
      IF (.NOT.ALL(IEEE_IS_FINITE(DatabaseLog10K))) RETURN
      LnK=fac*DatabaseLog10K
    END IF
    ierr=ThermochemistryNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE(LnK)) .OR. .NOT.ALL(IEEE_IS_FINITE(dLnKdT))) RETURN
    ierr=ThermochemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateDebyeHuckelParameters(TemperatureK,UseTemperatureFit, &
       ConstantValues,Fit,Values,dValuesdT,ierr)
    ! Rows A, B, Bdot in legacy database units, each with coefficients
    ! from adhcoeff, bdhcoeff, bdtcoeff in ascending powers of Celsius.
    ! Deliberately use the SAME polynomial at exact database temperatures
    ! in a thermal Newton solve. gammaUpdated instead substitutes the
    ! tabulated value at an exact knot, possibly introducing a discontinuity.
    ! A single-temperature database uses its constant A/B/Bdot values.
    REAL(DP), INTENT(IN) :: TemperatureK,ConstantValues(3),Fit(3,5)
    LOGICAL, INTENT(IN) :: UseTemperatureFit
    REAL(DP), INTENT(OUT) :: Values(3),dValuesdT(3)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: tc
    INTEGER :: j
    Values=0.0_DP
    dValuesdT=0.0_DP
    ierr=ThermochemistryInvalidState
    IF (.NOT.IEEE_IS_FINITE(TemperatureK)) RETURN
    IF (TemperatureK<=0.0_DP) RETURN
    IF (UseTemperatureFit) THEN
      IF (.NOT.ALL(IEEE_IS_FINITE(Fit))) RETURN
      tc=TemperatureK-CelsiusOffset
      Values=Fit(:,5)
      DO j=4,1,-1
        dValuesdT=dValuesdT*tc+Values
        Values=Values*tc+Fit(:,j)
      END DO
    ELSE
      IF (.NOT.ALL(IEEE_IS_FINITE(ConstantValues))) RETURN
      Values=ConstantValues
    END IF
    ierr=ThermochemistryNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE(Values)) .OR. .NOT.ALL(IEEE_IS_FINITE(dValuesdT))) RETURN
    ierr=ThermochemistryInvalidState
    IF (ANY(Values(1:2)<0.0_DP)) RETURN
    ierr=ThermochemistryOK
  END SUBROUTINE

  PURE INTEGER(I4B) FUNCTION SelectActivityModel(igamma,IncludeBdot,WaterIndex,IonSize) RESULT(Model)
    ! Match gammaUpdated's global choice, but skip actual ikh2o.
    INTEGER(I4B), INTENT(IN) :: igamma,WaterIndex
    LOGICAL, INTENT(IN) :: IncludeBdot
    REAL(DP), INTENT(IN) :: IonSize(:)
    INTEGER :: j
    Model=ActivityHelgeson
    IF (igamma==0) THEN
      Model=ActivityUnity
    ELSE IF (IncludeBdot) THEN
      Model=ActivityDavies
      DO j=1,SIZE(IonSize)
        IF (j==WaterIndex) CYCLE
        IF (IonSize(j)/=0.0_DP) Model=ActivityWateq
      END DO
    END IF
  END FUNCTION

  PURE SUBROUTINE EvaluateLogActivities(Model,WaterIndex,IonicStrength,LnWaterActivity, &
       Charge,IonSize,SpeciesBdot,DH,dDHdT,LnGamma,dLnGammadLnI,dLnGammadT,ierr)
    ! IonicStrength [mol/kg water], not log(I); derivative is w.r.t.
    ! ln(I), including its limiting zero value when I=0.
    ! Water output stores ln(a_w); its derivative w.r.t. ln(a_w) is 1.
    ! Solutes' derivatives w.r.t. ln(a_w) are zero in these models.
    ! The independent water activity and ionic strength closures are
    ! still to be assembled by the coupled chemistry solver.
    INTEGER(I4B), INTENT(IN) :: Model,WaterIndex
    REAL(DP), INTENT(IN) :: IonicStrength,LnWaterActivity,Charge(:),IonSize(:),SpeciesBdot(:)
    REAL(DP), INTENT(IN) :: DH(3),dDHdT(3)
    REAL(DP), INTENT(OUT) :: LnGamma(:),dLnGammadLnI(:),dLnGammadT(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: n,j
    REAL(DP) :: s,z2,den,bd,dbd,q
    n=SIZE(Charge)
    LnGamma=0.0_DP
    dLnGammadLnI=0.0_DP
    dLnGammadT=0.0_DP
    ierr=ThermochemistryInvalidSize
    IF (WaterIndex<1 .OR. WaterIndex>n) RETURN
    IF (SIZE(IonSize)/=n .OR. SIZE(SpeciesBdot)/=n .OR. SIZE(LnGamma)/=n .OR. &
        SIZE(dLnGammadLnI)/=n .OR. SIZE(dLnGammadT)/=n) RETURN
    ierr=ThermochemistryInvalidState
    IF (Model<ActivityUnity .OR. Model>ActivityWateq) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE([IonicStrength,LnWaterActivity]))) RETURN
    IF (IonicStrength<0.0_DP) RETURN
    LnGamma(WaterIndex)=LnWaterActivity
    IF (Model==ActivityUnity) THEN
      ierr=ThermochemistryOK
      RETURN
    END IF
    IF (.NOT.ALL(IEEE_IS_FINITE(Charge)) .OR. .NOT.ALL(IEEE_IS_FINITE(IonSize)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(SpeciesBdot)) .OR. .NOT.ALL(IEEE_IS_FINITE(DH)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dDHdT))) RETURN
    IF (ANY(DH(1:2)<0.0_DP)) RETURN
    s=SQRT(IonicStrength)
    DO j=1,n
      IF (j==WaterIndex) CYCLE
      z2=Charge(j)**2
      IF (z2==0.0_DP) THEN
        LnGamma(j)=Ln10*0.1_DP*IonicStrength
        dLnGammadLnI(j)=LnGamma(j)
      ELSE IF (Model==ActivityDavies) THEN
        den=1.0_DP+s
        q=s/den-0.3_DP*IonicStrength
        LnGamma(j)=-Ln10*DH(1)*z2*q
        dLnGammadLnI(j)=-Ln10*DH(1)*z2*(0.5_DP*s/den**2-0.3_DP*IonicStrength)
        dLnGammadT(j)=-Ln10*dDHdT(1)*z2*q
      ELSE
        IF (IonSize(j)<0.0_DP) RETURN
        den=1.0_DP+DH(2)*IonSize(j)*s
        bd=SpeciesBdot(j)
        dbd=0.0_DP
        IF (Model==ActivityHelgeson) THEN
          bd=DH(3)
          dbd=dDHdT(3)
        END IF
        LnGamma(j)=Ln10*(-DH(1)*z2*s/den+bd*IonicStrength)
        dLnGammadLnI(j)=Ln10*(-0.5_DP*DH(1)*z2*s/den**2+bd*IonicStrength)
        dLnGammadT(j)=Ln10*(-dDHdT(1)*z2*s/den+ &
          DH(1)*z2*s/den**2*dDHdT(2)*IonSize(j)*s+dbd*IonicStrength)
      END IF
    END DO
    ierr=ThermochemistryNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE(LnGamma)) .OR. .NOT.ALL(IEEE_IS_FINITE(dLnGammadLnI)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dLnGammadT))) RETURN
    ierr=ThermochemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateAqueousSpeciation(WaterIndex,WaterWeightGramMol,PrimaryLnMolality, &
       LnGamma,LnKeqAq,SecondaryStoich,LnPrimaryActivity,LnSpeciesMolality,SpeciesMolality,ierr)
    ! PrimaryLnMolality(ikh2o) is ignored: that unknown is now pressure.
    ! LnGamma(ikh2o) MUST be supplied as ln(a_w).
    ! Order: ncomp primary species followed by nspec secondary species.
    ! Same signed aqueous mass action as species.F90, using muaq(j,i).
    ! No elemental basis conversion and no independent secondary variables.
    INTEGER(I4B), INTENT(IN) :: WaterIndex
    REAL(DP), INTENT(IN) :: WaterWeightGramMol,PrimaryLnMolality(:),LnGamma(:),LnKeqAq(:),SecondaryStoich(:,:)
    REAL(DP), INTENT(OUT) :: LnPrimaryActivity(:),LnSpeciesMolality(:),SpeciesMolality(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER :: nc,ns,j
    REAL(DP) :: waterMolality
    nc=SIZE(PrimaryLnMolality)
    ns=SIZE(LnKeqAq)
    ierr=ThermochemistryInvalidSize
    LnPrimaryActivity=0.0_DP
    LnSpeciesMolality=0.0_DP
    SpeciesMolality=0.0_DP
    IF (WaterIndex<1 .OR. WaterIndex>nc) RETURN
    IF (SIZE(LnGamma)/=nc+ns .OR. SIZE(LnSpeciesMolality)/=nc+ns .OR. &
        SIZE(SpeciesMolality)/=nc+ns .OR. SIZE(LnPrimaryActivity)/=nc) RETURN
    IF (SIZE(SecondaryStoich,1)/=ns .OR. SIZE(SecondaryStoich,2)/=nc) RETURN
    ierr=ThermochemistryInvalidState
    IF (.NOT.IEEE_IS_FINITE(WaterWeightGramMol)) RETURN
    IF (WaterWeightGramMol<=0.0_DP) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(LnGamma)) .OR. .NOT.ALL(IEEE_IS_FINITE(LnKeqAq)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(SecondaryStoich))) RETURN
    waterMolality=1000.0_DP/WaterWeightGramMol
    DO j=1,nc
      IF (j==WaterIndex) THEN
        LnSpeciesMolality(j)=LOG(waterMolality)
        LnPrimaryActivity(j)=LnGamma(j)
      ELSE
        IF (.NOT.IEEE_IS_FINITE(PrimaryLnMolality(j))) RETURN
        LnSpeciesMolality(j)=PrimaryLnMolality(j)
        LnPrimaryActivity(j)=PrimaryLnMolality(j)+LnGamma(j)
      END IF
    END DO
    DO j=1,ns
      LnSpeciesMolality(nc+j)=LnKeqAq(j)+DOT_PRODUCT(SecondaryStoich(j,:),LnPrimaryActivity)-LnGamma(nc+j)
    END DO
    ierr=ThermochemistryNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE(LnSpeciesMolality)) .OR. .NOT.ALL(IEEE_IS_FINITE(LnPrimaryActivity))) RETURN
    IF (ANY(LnSpeciesMolality>=LOG(HUGE(1.0_DP)))) RETURN
    ! Reject a trial beyond representable normal molality instead of
    ! silently clipping its log or changing mass action.
    IF (ANY(LnSpeciesMolality<LOG(TINY(1.0_DP)))) RETURN
    SpeciesMolality=EXP(LnSpeciesMolality)
    SpeciesMolality(WaterIndex)=waterMolality
    ierr=ThermochemistryOK
  END SUBROUTINE

  PURE SUBROUTINE EvaluateSpeciationDifferential(WaterIndex,SpeciesMolality,SecondaryStoich, &
       dPrimaryLnMolality,dLnGamma,dLnKeqAq,dLnPrimaryActivity,dLnSpeciesMolality,dSpeciesMolality,ierr,UseSIMD)
    ! One Newton direction. dLnGamma = dLnGamma/dlnI*dlnI +
    ! dLnGamma/dT*dT, plus the independent water slot dln(a_w).
    ! Other contributions from future property models can be added.
    ! dLnKeqAq includes the thermal term and any added pressure correction.
    ! No fictitious water diagonal: d(m_water)=0, while dln(a_w) need not be 0.
    INTEGER(I4B), INTENT(IN) :: WaterIndex
    REAL(DP), INTENT(IN) :: SpeciesMolality(:),SecondaryStoich(:,:),dPrimaryLnMolality(:),dLnGamma(:),dLnKeqAq(:)
    REAL(DP), INTENT(OUT) :: dLnPrimaryActivity(:),dLnSpeciesMolality(:),dSpeciesMolality(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: UseSIMD
    LOGICAL :: simd
    INTEGER :: nc,ns,j,k
    nc=SIZE(dPrimaryLnMolality)
    ns=SIZE(dLnKeqAq)
    dLnPrimaryActivity=0.0_DP
    dLnSpeciesMolality=0.0_DP
    dSpeciesMolality=0.0_DP
    ierr=ThermochemistryInvalidSize
    IF (WaterIndex<1 .OR. WaterIndex>nc) RETURN
    IF (SIZE(SecondaryStoich,1)/=ns .OR. SIZE(SecondaryStoich,2)/=nc) RETURN
    IF (SIZE(dLnGamma)/=nc+ns .OR. SIZE(SpeciesMolality)/=nc+ns .OR. &
        SIZE(dLnSpeciesMolality)/=nc+ns .OR. SIZE(dSpeciesMolality)/=nc+ns .OR. SIZE(dLnPrimaryActivity)/=nc) RETURN
    ierr=ThermochemistryInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE(SpeciesMolality)) .OR. .NOT.ALL(IEEE_IS_FINITE(SecondaryStoich)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dLnGamma)) .OR. .NOT.ALL(IEEE_IS_FINITE(dLnKeqAq))) RETURN
    IF (ANY(SpeciesMolality<0.0_DP)) RETURN
    DO j=1,nc
      IF (j==WaterIndex) THEN
        dLnPrimaryActivity(j)=dLnGamma(j)
      ELSE
        IF (.NOT.IEEE_IS_FINITE(dPrimaryLnMolality(j))) RETURN
        dLnSpeciesMolality(j)=dPrimaryLnMolality(j)
        dLnPrimaryActivity(j)=dPrimaryLnMolality(j)+dLnGamma(j)
      END IF
    END DO
    simd=.FALSE.
    IF (PRESENT(UseSIMD)) simd=UseSIMD
    IF (simd) THEN
      ! Accumulate the SAME signed dot product, in primary-species
      ! order, but vectorize over independent contiguous secondary
      ! species rather than reducing along a strided matrix row.
      DO k=1,nc
        !$OMP SIMD
        DO j=1,ns
          dLnSpeciesMolality(nc+j)=dLnSpeciesMolality(nc+j)+SecondaryStoich(j,k)*dLnPrimaryActivity(k)
        END DO
        !$OMP END SIMD
      END DO
      !$OMP SIMD
      DO j=1,ns
        dLnSpeciesMolality(nc+j)=dLnKeqAq(j)+dLnSpeciesMolality(nc+j)-dLnGamma(nc+j)
      END DO
      !$OMP END SIMD
    ELSE
      DO j=1,ns
        dLnSpeciesMolality(nc+j)=dLnKeqAq(j)+DOT_PRODUCT(SecondaryStoich(j,:),dLnPrimaryActivity)-dLnGamma(nc+j)
      END DO
    END IF
    dSpeciesMolality=SpeciesMolality*dLnSpeciesMolality
    ierr=ThermochemistryNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE(dLnPrimaryActivity)) .OR. .NOT.ALL(IEEE_IS_FINITE(dLnSpeciesMolality)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(dSpeciesMolality))) RETURN
    ierr=ThermochemistryOK
  END SUBROUTINE
END MODULE MultiphaseThermochemistry
