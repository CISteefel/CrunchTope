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
  PUBLIC :: EvaluateIAPWS95WaterGas
  PUBLIC :: SelectActivityModel, EvaluateLogActivities
  PUBLIC :: EvaluateAqueousSpeciation, EvaluateSpeciationDifferential

CONTAINS

  ! Full IAPWS-95 residual Helmholtz equation (R6-95(2018), eq. 6,
  ! Table 2). Coefficients from the publication; original implementation.
  ! https://iapws.org/technical-guidance/release/IAPWS-95
  ! Evaluate ONLY the pure-liquid reference fugacity. The gas EOS, actual
  ! aqueous activity, bulk liquid density and caloric model are separate.
  ! No pressure interpolation, no Poynting factor added a second time.
  PURE SUBROUTINE EvaluateIAPWS95WaterGas(T,P,LnGasK,dLnGasKdT,dLnGasKdP,ierr)
    REAL(DP), INTENT(IN) :: T,P
    REAL(DP), INTENT(OUT) :: LnGasK,dLnGasKdT,dLnGasKdP
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP), PARAMETER :: tc=647.096_DP,rhoc=322.0_DP,rs=461.51805_DP,p0=1.0E5_DP
    REAL(DP), PARAMETER :: tmin=273.15_DP,tmax=573.15_DP,pmax=1.0E8_DP
    REAL(DP), PARAMETER :: satA(6)=[1.99274064_DP,1.09965342_DP,-0.510839303_DP, &
        -1.75493479_DP,-45.5170352_DP,-674694.45_DP]
    REAL(DP), PARAMETER :: satB(6)=[1.0_DP/3,2.0_DP/3,5.0_DP/3,16.0_DP/3,43.0_DP/3,110.0_DP/3]
    REAL(DP) :: tau,q,rSat,lo,hi,r,rnew,pr,dpdr,ar,ad,at,pTol
    REAL(DP) :: coef(54)
    INTEGER :: iter
    LnGasK=0.0_DP
    dLnGasKdT=0.0_DP
    dLnGasKdP=0.0_DP
    ierr=ThermochemistryInvalidState
    IF (.NOT.ALL(IEEE_IS_FINITE([T,P]))) RETURN
    IF (T<tmin .OR. T>tmax .OR. P<=0.0_DP .OR. P>pmax) RETURN

    ! The supplemental saturated-liquid density is only an initial guess
    ! and a high-density branch selector. It is NOT the pressure EOS.
    tau=tc/T
    q=1.0_DP-T/tc
    rSat=rhoc*(1.0_DP+SUM(satA*q**satB))
    CALL IAPWS95LiquidResidual(T,tau,rSat,coef,.TRUE.,pr,dpdr,ar,ad,at)
    lo=0.98_DP*rSat
    hi=1400.0_DP
    ! The lower bracket allows a limited locally stable metastable liquid
    ! below pure-water saturation (salinity, capillarity, Newton trials).
    ! Do not jump to the low-density gas root or silently clamp P/T.
    CALL IAPWS95LiquidResidual(T,tau,lo,coef,.FALSE.,pr,dpdr,ar,ad,at)
    IF (pr>P .OR. dpdr<=0.0_DP) RETURN
    CALL IAPWS95LiquidResidual(T,tau,hi,coef,.FALSE.,pr,dpdr,ar,ad,at)
    IF (pr<P .OR. dpdr<=0.0_DP) RETURN

    r=rSat
    pTol=MAX(1.0E-3_DP,1.0E-10_DP*P)
    ierr=ThermochemistryNumericRange
    DO iter=1,40
      CALL IAPWS95LiquidResidual(T,tau,r,coef,.FALSE.,pr,dpdr,ar,ad,at)
      IF (.NOT.ALL(IEEE_IS_FINITE([pr,dpdr,ar,ad,at]))) RETURN
      IF (dpdr<=0.0_DP) RETURN
      IF (ABS(pr-P)<=pTol) THEN
        ! Signed natural-log gas constant: +ln(f_pure/1 bar), not the
        ! raw database dissolution log10 K = -ln(f_pure/1 bar)/ln(10).
        LnGasK=LOG(r*rs*T/p0)+ar+ad
        ! Exact isobaric/isothermal partials of the same EOS fugacity.
        dLnGasKdT=-(ad+at)/T
        dLnGasKdP=1.0_DP/(r*rs*T)
        IF (.NOT.ALL(IEEE_IS_FINITE([LnGasK,dLnGasKdT,dLnGasKdP]))) RETURN
        ierr=ThermochemistryOK
        RETURN
      END IF
      IF (pr<P) THEN
        lo=r
      ELSE
        hi=r
      END IF
      rnew=r-(pr-P)/dpdr
      IF (rnew<=lo .OR. rnew>=hi) rnew=0.5_DP*(lo+hi)
      r=rnew
    END DO
  END SUBROUTINE EvaluateIAPWS95WaterGas

  PURE SUBROUTINE IAPWS95LiquidResidual(T,tau,r,coef,prepare,p,dpdr,ar,ad,at)
    ! ad=d(alpha_r)/dln(delta), at=d(alpha_r)/dln(tau).
    ! aal=d(ad)/dln(delta), hence dp/drho=Rs*T*(1+ad+aal).
    ! Temperature factors are evaluated once per liquid-density solve.
    REAL(DP), INTENT(IN) :: T,tau,r
    LOGICAL, INTENT(IN) :: prepare
    REAL(DP), INTENT(INOUT) :: coef(54)
    REAL(DP), INTENT(OUT) :: p,dpdr,ar,ad,at
    REAL(DP), PARAMETER :: rhoc=322.0_DP,rs=461.51805_DP
    REAL(DP) :: delta,powd(0:15),expd(0:6),u,ld,ldd,lt,dc,aal
    REAL(DP) :: x,z,theta,theta1,theta2,bigD,d1,d2,betaPower,betaRatio,term
    INTEGER :: j,k
    REAL(DP), PARAMETER :: n(51) = [ &
      1.2533547935523000e-02_DP, 7.8957634722828001e+00_DP, -8.7803203303560995e+00_DP, &
      3.1802509345418001e-01_DP, -2.6145533859358000e-01_DP, -7.8199751687981003e-03_DP, &
      8.8089493102134001e-03_DP, -6.6856572307965001e-01_DP, 2.0433810950965001e-01_DP, &
      -6.6212605039686994e-05_DP, -1.9232721156002000e-01_DP, -2.5709043003437998e-01_DP, &
      1.6074868486251001e-01_DP, -4.0092828925806998e-02_DP, 3.9343422603254002e-07_DP, &
      -7.5941377088144000e-06_DP, 5.6250979351888004e-04_DP, -1.5608652257134999e-05_DP, &
      1.1537996422951000e-09_DP, 3.6582165144204001e-07_DP, -1.3251180074668000e-12_DP, &
      -6.2639586912453999e-10_DP, -1.0793600908932000e-01_DP, 1.7611491008751999e-02_DP, &
      2.2132295167546001e-01_DP, -4.0247669763527999e-01_DP, 5.8083399985758999e-01_DP, &
      4.9969146990805997e-03_DP, -3.1358700712549002e-02_DP, -7.4315929710341000e-01_DP, &
      4.7807329915480001e-01_DP, 2.0527940895948001e-02_DP, -1.3636435110343001e-01_DP, &
      1.4180634400617001e-02_DP, 8.3326504880713009e-03_DP, -2.9052336009585001e-02_DP, &
      3.8615085574206003e-02_DP, -2.0393486513703998e-02_DP, -1.6554050063734001e-03_DP, &
      1.9955571979541000e-03_DP, 1.5870308324157000e-04_DP, -1.6388568342530000e-05_DP, &
      4.3613615723810999e-02_DP, 3.4994005463765000e-02_DP, -7.6788197844621001e-02_DP, &
      2.2446277332006000e-02_DP, -6.2689710414685001e-05_DP, -5.5711118565644997e-10_DP, &
      -1.9905718354408000e-01_DP, 3.1777497330738003e-01_DP, -1.1841182425981001e-01_DP ]
    INTEGER, PARAMETER :: id(51) = [ &
      1, 1, 1, 2, 2, 3, 4, 1, 1, 1, 2, 2, 3, 4, 4, &
      5, 7, 9, 10, 11, 13, 15, 1, 2, 2, 2, 3, 4, 4, 4, &
      5, 6, 6, 7, 9, 9, 9, 9, 9, 10, 10, 12, 3, 4, 4, &
      5, 14, 3, 6, 6, 6 ]
    REAL(DP), PARAMETER :: exponentT(51) = [ &
      -5.0000000000000000e-01_DP, 8.7500000000000000e-01_DP, 1.0000000000000000e+00_DP, &
      5.0000000000000000e-01_DP, 7.5000000000000000e-01_DP, 3.7500000000000000e-01_DP, &
      1.0000000000000000e+00_DP, 4.0000000000000000e+00_DP, 6.0000000000000000e+00_DP, &
      1.2000000000000000e+01_DP, 1.0000000000000000e+00_DP, 5.0000000000000000e+00_DP, &
      4.0000000000000000e+00_DP, 2.0000000000000000e+00_DP, 1.3000000000000000e+01_DP, &
      9.0000000000000000e+00_DP, 3.0000000000000000e+00_DP, 4.0000000000000000e+00_DP, &
      1.1000000000000000e+01_DP, 4.0000000000000000e+00_DP, 1.3000000000000000e+01_DP, &
      1.0000000000000000e+00_DP, 7.0000000000000000e+00_DP, 1.0000000000000000e+00_DP, &
      9.0000000000000000e+00_DP, 1.0000000000000000e+01_DP, 1.0000000000000000e+01_DP, &
      3.0000000000000000e+00_DP, 7.0000000000000000e+00_DP, 1.0000000000000000e+01_DP, &
      1.0000000000000000e+01_DP, 6.0000000000000000e+00_DP, 1.0000000000000000e+01_DP, &
      1.0000000000000000e+01_DP, 1.0000000000000000e+00_DP, 2.0000000000000000e+00_DP, &
      3.0000000000000000e+00_DP, 4.0000000000000000e+00_DP, 8.0000000000000000e+00_DP, &
      6.0000000000000000e+00_DP, 9.0000000000000000e+00_DP, 8.0000000000000000e+00_DP, &
      1.6000000000000000e+01_DP, 2.2000000000000000e+01_DP, 2.3000000000000000e+01_DP, &
      2.3000000000000000e+01_DP, 1.0000000000000000e+01_DP, 5.0000000000000000e+01_DP, &
      4.4000000000000000e+01_DP, 4.6000000000000000e+01_DP, 5.0000000000000000e+01_DP ]
    INTEGER, PARAMETER :: ic(51) = [ &
      0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, &
      1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, &
      2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, &
      3, 4, 6, 6, 6, 6 ]
    REAL(DP), PARAMETER :: gn(3) = [ &
      -3.1306260323435001e+01_DP, 3.1546140237781000e+01_DP, -2.5213154341694999e+03_DP ]
    INTEGER, PARAMETER :: gd(3) = [ &
      3, 3, 3 ]
    REAL(DP), PARAMETER :: gt(3) = [ &
      0.0000000000000000e+00_DP, 1.0000000000000000e+00_DP, 4.0000000000000000e+00_DP ]
    REAL(DP), PARAMETER :: ga(3) = [ &
      2.0000000000000000e+01_DP, 2.0000000000000000e+01_DP, 2.0000000000000000e+01_DP ]
    REAL(DP), PARAMETER :: gb(3) = [ &
      1.5000000000000000e+02_DP, 1.5000000000000000e+02_DP, 2.5000000000000000e+02_DP ]
    REAL(DP), PARAMETER :: gg(3) = [ &
      1.2100000000000000e+00_DP, 1.2100000000000000e+00_DP, 1.2500000000000000e+00_DP ]
    REAL(DP), PARAMETER :: ge(3) = [ &
      1.0000000000000000e+00_DP, 1.0000000000000000e+00_DP, 1.0000000000000000e+00_DP ]
    REAL(DP), PARAMETER :: cn(2) = [ &
      -1.4874640856724000e-01_DP, 3.1806110878443999e-01_DP ]
    REAL(DP), PARAMETER :: ca(2) = [ &
      3.5000000000000000e+00_DP, 3.5000000000000000e+00_DP ]
    REAL(DP), PARAMETER :: cb(2) = [ &
      8.4999999999999998e-01_DP, 9.4999999999999996e-01_DP ]
    REAL(DP), PARAMETER :: cBcoef(2) = [ &
      2.0000000000000001e-01_DP, 2.0000000000000001e-01_DP ]
    REAL(DP), PARAMETER :: cCcoef(2) = [ &
      2.8000000000000000e+01_DP, 3.2000000000000000e+01_DP ]
    REAL(DP), PARAMETER :: cDcoef(2) = [ &
      7.0000000000000000e+02_DP, 8.0000000000000000e+02_DP ]
    REAL(DP), PARAMETER :: cAcoef(2) = [ &
      3.2000000000000001e-01_DP, 3.2000000000000001e-01_DP ]
    REAL(DP), PARAMETER :: cbeta(2) = [ &
      2.9999999999999999e-01_DP, 2.9999999999999999e-01_DP ]

    IF (prepare) THEN
      DO j=1,51
        coef(j)=n(j)*tau**exponentT(j)
      END DO
      DO j=1,3
        coef(51+j)=gn(j)*tau**gt(j)*EXP(-gb(j)*(tau-gg(j))**2)
      END DO
    END IF
    delta=r/rhoc
    powd(0)=1.0_DP
    DO j=1,15
      powd(j)=powd(j-1)*delta
    END DO
    expd(0)=1.0_DP
    DO j=1,6
      expd(j)=EXP(-powd(j))
    END DO
    ar=0.0_DP
    ad=0.0_DP
    at=0.0_DP
    aal=0.0_DP
    DO j=1,51
      k=ic(j)
      dc=REAL(k,DP)*powd(k)
      u=coef(j)*powd(id(j))*expd(k)
      ld=REAL(id(j),DP)-dc
      ldd=-REAL(k,DP)*dc
      ar=ar+u
      ad=ad+u*ld
      at=at+u*exponentT(j)
      aal=aal+u*(ld**2+ldd)
    END DO
    DO j=1,3
      u=coef(51+j)*powd(gd(j))*EXP(-ga(j)*(delta-ge(j))**2)
      ld=REAL(gd(j),DP)-2.0_DP*ga(j)*delta*(delta-ge(j))
      ldd=-2.0_DP*ga(j)*delta*(2.0_DP*delta-ge(j))
      lt=gt(j)-2.0_DP*gb(j)*tau*(tau-gg(j))
      ar=ar+u
      ad=ad+u*ld
      at=at+u*lt
      aal=aal+u*(ld**2+ldd)
    END DO
    ! Nonanalytic critical terms. This evaluator never approaches delta=1
    ! or the critical point: valid high-density liquid branch only.
    x=delta-1.0_DP
    z=x*x
    DO j=1,2
      betaPower=0.5_DP/cbeta(j)
      theta=1.0_DP-tau+cAcoef(j)*z**betaPower
      theta1=2.0_DP*cAcoef(j)*betaPower*x*z**(betaPower-1.0_DP)
      theta2=2.0_DP*cAcoef(j)*betaPower*(2.0_DP*betaPower-1.0_DP)*z**(betaPower-1.0_DP)
      bigD=theta**2+cBcoef(j)*z**ca(j)
      d1=2.0_DP*theta*theta1+2.0_DP*cBcoef(j)*ca(j)*x*z**(ca(j)-1.0_DP)
      d2=2.0_DP*(theta1**2+theta*theta2)+ &
          2.0_DP*cBcoef(j)*ca(j)*(2.0_DP*ca(j)-1.0_DP)*z**(ca(j)-1.0_DP)
      u=cn(j)*delta*bigD**cb(j)*EXP(-cCcoef(j)*z-cDcoef(j)*(tau-1.0_DP)**2)
      betaRatio=d1/bigD
      term=cb(j)*betaRatio-2.0_DP*cCcoef(j)*x
      ld=1.0_DP+delta*term
      ldd=delta*term+delta**2*(cb(j)*(d2/bigD-betaRatio**2)-2.0_DP*cCcoef(j))
      lt=tau*(-2.0_DP*cb(j)*theta/bigD-2.0_DP*cDcoef(j)*(tau-1.0_DP))
      ar=ar+u
      ad=ad+u*ld
      at=at+u*lt
      aal=aal+u*(ld**2+ldd)
    END DO
    p=r*rs*T*(1.0_DP+ad)
    dpdr=rs*T*(1.0_DP+ad+aal)
  END SUBROUTINE IAPWS95LiquidResidual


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
