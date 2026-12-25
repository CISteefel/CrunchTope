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

MODULE CapillaryProperties

  ! Initial two-phase van Genuchten-Mualem constitutive model.
  ! Retains the material parameter conventions of hydraulic_function.F90.
  ! The aqueous phase is wetting; the gas/non-aqueous phase is non-wetting.
  ! All pressure quantities are in Pa (not pressure head).
  !
  ! This module does not modify Richards_State, legacy saturation arrays,
  ! or MultiphaseState. The new solver evaluates these routines with its
  ! trial S_g, then writes the returned properties to its state arrays.
  !
  ! Reference constitutive equations:
  !   van Genuchten (1980), Soil Sci. Soc. Am. J. 44, 892-898.
  !   Mualem (1976), Water Resour. Res. 12, 513-522.
  !   Wetting/non-wetting VGM form: MOOSE PorousFlow relative permeability
  !   documentation (https://mooseframework.inl.gov/modules/porous_flow/
  !   relative_permeability.html).
  !
  ! No residual/trapped gas, hysteresis, dynamic capillarity, interfacial
  ! tension scaling or complete aqueous dry-out in this first version.

  USE crunchtype, ONLY: DP, I4B
  USE params, ONLY: rho_water
  USE hydraulic_function_module, ONLY: VGM_parameters
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE

  IMPLICIT NONE
  PRIVATE

  TYPE, PUBLIC :: CapillaryParameterSet
    REAL(DP) :: ResidualLiquidSaturation = -1.0_DP
    REAL(DP) :: AlphaPerPa              = -1.0_DP
    REAL(DP) :: VanGenuchtenN           = -1.0_DP
    REAL(DP) :: EntryPressurePa         =  0.0_DP
  END TYPE CapillaryParameterSet

  ! alpha, n and residual saturation are initialized once per material.
  ! EntryPressurePa = 0 is standard VGM and matches the legacy Richards
  ! model. A nonzero entry pressure is an optional additive shift of
  ! the retention curve, not part of the original legacy model.

  INTEGER(I4B), PARAMETER, PUBLIC :: CapillaryOK                 = 0
  INTEGER(I4B), PARAMETER, PUBLIC :: CapillaryInvalidParameter   = 1
  INTEGER(I4B), PARAMETER, PUBLIC :: CapillaryInvalidSaturation  = 2
  INTEGER(I4B), PARAMETER, PUBLIC :: CapillaryLegacyUnavailable   = 3
  INTEGER(I4B), PARAMETER, PUBLIC :: CapillaryNumericRange        = 4

  ! Effective gas saturation x = S_g/(1-S_wr). The legacy liquid
  ! permeability uses linear interpolation above S_e = 0.999.
  ! Match that wet-end interval; use the same interval at the dry end
  ! to bound the inverted retention curve and avoid endpoint singularities.
  REAL(DP), PARAMETER, PUBLIC :: VGMEndpointWidth = 0.001_DP
  REAL(DP), PARAMETER :: GravityReference = 9.80665_DP

  PUBLIC :: ConvertRichardsVGMParameters
  PUBLIC :: GetLegacyVGMParameters
  PUBLIC :: EvaluateCapillaryProperties

CONTAINS

  PURE SUBROUTINE ConvertRichardsVGMParameters(ThetaResidual,ThetaSaturated, &
                                               ReferencePorosity,AlphaPerMetre,VGN, &
                                               ReferenceDensity,Material,ierr)

    ! Input values must be the NORMALIZED Richards parameters, after
    ! StartTope has converted the input options:
    !   theta_r_is_S_r -> theta_r = S_wr*theta_s;
    !   theta_s_is_porosity -> theta_s = porosity;
    !   alpha from input units -> alpha in 1/m;
    !   vg_is_n = false -> n = 1/(1-m).
    !
    ! A single reference water density (the one used for the Richards
    ! input conversion) converts the retention curve to pressure units.
    ! Never substitute the current pressure-dependent liquid density.
    ! ReferencePorosity is the porosity when the material was initialized.
    ! It is not the changing porosity during subsequent Newton iterations.
    !
    ! The two-phase model assumes theta_s equals this reference porosity.
    ! Reject a mismatch rather than silently redefining pore volume.

    REAL(DP), INTENT(IN) :: ThetaResidual,ThetaSaturated,ReferencePorosity
    REAL(DP), INTENT(IN) :: AlphaPerMetre,VGN,ReferenceDensity
    TYPE(CapillaryParameterSet), INTENT(OUT) :: Material
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: AlphaPressure,ScaleLog

    Material = CapillaryParameterSet()
    ierr = CapillaryInvalidParameter

    IF (.NOT.ALL(IEEE_IS_FINITE([ThetaResidual,ThetaSaturated,ReferencePorosity, &
                                AlphaPerMetre,VGN,ReferenceDensity]))) RETURN

    IF (ReferencePorosity <= 0.0_DP .OR. ReferencePorosity > 1.0_DP) RETURN
    IF (ThetaSaturated <= 0.0_DP .OR. ThetaSaturated > 1.0_DP) RETURN
    IF (ABS(ThetaSaturated-ReferencePorosity) > &
        1.0E-10_DP + 1.0E-8_DP*ReferencePorosity) RETURN
    IF (ThetaResidual < 0.0_DP .OR. ThetaResidual >= ThetaSaturated) RETURN
    IF (AlphaPerMetre <= 0.0_DP .OR. VGN <= 1.0_DP .OR. ReferenceDensity <= 0.0_DP) RETURN

    ! Equivalent to alpha_h/(rho_ref*g), with a range check.
    ScaleLog = LOG(AlphaPerMetre)-LOG(ReferenceDensity)-LOG(GravityReference)
    IF (ScaleLog >= LOG(HUGE(1.0_DP)) .OR. ScaleLog <= LOG(TINY(1.0_DP))) THEN
      ierr = CapillaryNumericRange
      RETURN
    END IF
    AlphaPressure = EXP(ScaleLog)

    Material%ResidualLiquidSaturation = ThetaResidual/ThetaSaturated
    Material%AlphaPerPa = AlphaPressure
    Material%VanGenuchtenN = VGN
    Material%EntryPressurePa = 0.0_DP
    ierr = CapillaryOK

  END SUBROUTINE ConvertRichardsVGMParameters


  SUBROUTINE GetLegacyVGMParameters(jx,jy,jz,ReferencePorosity,Material,ierr)

    ! Adapter for the existing per-cell VGM_parameters module variable.
    ! Use only after the legacy material reading/conversion is complete.
    ! The Richards solver itself need not be called.
    ! At present StartTope allocates these arrays in its Richards path;
    ! later share that material initialization with the multiphase path.
    ! This call must not read unallocated arrays or incorrect ghost cells.

    INTEGER(I4B), INTENT(IN) :: jx,jy,jz
    REAL(DP), INTENT(IN) :: ReferencePorosity
    TYPE(CapillaryParameterSet), INTENT(OUT) :: Material
    INTEGER(I4B), INTENT(OUT) :: ierr
    INTEGER(I4B) :: Cell(3)

    Cell = [jx,jy,jz]
    Material = CapillaryParameterSet()
    ierr = CapillaryLegacyUnavailable

    IF (.NOT.CellAvailable(VGM_parameters%theta_r,Cell)) RETURN
    IF (.NOT.CellAvailable(VGM_parameters%theta_s,Cell)) RETURN
    IF (.NOT.CellAvailable(VGM_parameters%alpha,Cell)) RETURN
    IF (.NOT.CellAvailable(VGM_parameters%n,Cell)) RETURN

    CALL ConvertRichardsVGMParameters(VGM_parameters%theta_r(jx,jy,jz), &
                                       VGM_parameters%theta_s(jx,jy,jz), &
                                       ReferencePorosity, &
                                       VGM_parameters%alpha(jx,jy,jz), &
                                       VGM_parameters%n(jx,jy,jz), &
                                       REAL(rho_water,DP),Material,ierr)

  END SUBROUTINE GetLegacyVGMParameters


  PURE LOGICAL FUNCTION CellAvailable(Array,Cell) RESULT(Available)

    REAL(DP), ALLOCATABLE, INTENT(IN) :: Array(:,:,:)
    INTEGER(I4B), INTENT(IN) :: Cell(3)

    Available = .FALSE.
    IF (.NOT.ALLOCATED(Array)) RETURN
    Available = ALL(Cell >= LBOUND(Array)) .AND. ALL(Cell <= UBOUND(Array))

  END FUNCTION CellAvailable


  PURE SUBROUTINE EvaluateCapillaryProperties(SatGas,Material, &
                                               PcPa,KrLiquid,KrGas, &
                                               dPc_dSg,dKrLiquid_dSg,dKrGas_dSg,ierr)

    ! Evaluate capillary pressure Pc = p_g - p_w, both phase relative
    ! permeabilities and all three analytical derivatives at FIXED
    ! material parameters, with respect to the primary Newton variable S_g.
    !
    ! S_w = 1-S_g; S_e = (S_w-S_wr)/(1-S_wr); x = 1-S_e.
    !   m = 1 - 1/n
    !   Pc  = P_entry + (S_e**(-1/m)-1)**(1/n)/alpha_p
    !   k_rw = sqrt(S_e)*(1-(1-S_e**(1/m))**m)**2
    !   k_rg = sqrt(x)*(1-S_e**(1/m))**(2*m)
    !
    ! Derivatives from RawVGM are w.r.t. x, and multiplied here by
    ! dx/dS_g = 1/(1-S_wr).
    !
    ! Endpoint policies (fixed, documented numerical regularizations):
    !   Wet end x < 0.001:
    !     Pc: quadratic joining 0 to the VGM value and slope at the cutoff
    !         (linear chord fallback if the quadratic is not monotone).
    !     k_rw: same linear wet-end extension as the legacy model.
    !     k_rg: monotone cubic from zero value/slope to the cutoff value
    !           and slope (linear fallback if necessary).
    !   Dry end x > 0.999:
    !     Pc: tangent extension from the last interior VGM point.
    !     k_rw,k_rg: linear to 0,1 respectively at x=1.
    !   The linear relative-permeability splices are continuous but may
    !   have derivative jumps. At a splice the raw interior derivative
    !   is returned. At physical endpoints the derivative is one-sided.
    !
    ! The solver enforces the saturation bounds; do not silently clip an
    ! invalid Newton trial. S_g=1 is unsupported (complete aqueous dry-out).
    ! At S_g=0, gas mobility is exactly zero. No artificial k_rg floor.
    ! Unlike the old Richards routine no liquid permeability floor is
    ! imposed, so residual water saturation has zero liquid mobility.
    !
    ! On nonzero ierr, all output values are zero and MUST NOT be used.

    REAL(DP), INTENT(IN) :: SatGas
    TYPE(CapillaryParameterSet), INTENT(IN) :: Material
    REAL(DP), INTENT(OUT) :: PcPa,KrLiquid,KrGas
    REAL(DP), INTENT(OUT) :: dPc_dSg,dKrLiquid_dSg,dKrGas_dSg
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: MobileFraction,x,xEval,LocalT,h
    REAL(DP) :: Pc,Kl,Kg,dPc,dKl,dKg,EdgePc,EdgeKl,EdgeKg
    REAL(DP) :: EdgeDPc,EdgeDKl,EdgeDKg

    PcPa=0.0_DP
    KrLiquid=0.0_DP
    KrGas=0.0_DP
    dPc_dSg=0.0_DP
    dKrLiquid_dSg=0.0_DP
    dKrGas_dSg=0.0_DP

    ierr=CapillaryInvalidParameter
    IF (.NOT.ALL(IEEE_IS_FINITE([Material%ResidualLiquidSaturation,Material%AlphaPerPa, &
                                Material%VanGenuchtenN,Material%EntryPressurePa]))) RETURN
    IF (Material%ResidualLiquidSaturation < 0.0_DP .OR. &
        Material%ResidualLiquidSaturation >= 1.0_DP) RETURN
    IF (Material%AlphaPerPa <= 0.0_DP .OR. Material%VanGenuchtenN <= 1.0_DP) RETURN
    IF (Material%EntryPressurePa < 0.0_DP) RETURN

    ierr=CapillaryInvalidSaturation
    IF (.NOT.IEEE_IS_FINITE(SatGas)) RETURN
    MobileFraction=1.0_DP-Material%ResidualLiquidSaturation
    IF (SatGas < 0.0_DP .OR. SatGas > MobileFraction .OR. SatGas >= 1.0_DP) RETURN

    x=SatGas/MobileFraction
    h=VGMEndpointWidth
    xEval=MAX(h,MIN(1.0_DP-h,x))

    CALL RawVGM(xEval,Material%AlphaPerPa,Material%VanGenuchtenN, &
                EdgePc,EdgeKl,EdgeKg,EdgeDPc,EdgeDKl,EdgeDKg,ierr)
    IF (ierr /= CapillaryOK) RETURN

    IF (x < h) THEN

      LocalT=x/h

      ! Quadratic wet-end Pc: value and derivative match at x=h.
      IF (h*EdgeDPc <= 2.0_DP*EdgePc) THEN
        Pc=LocalT*((2.0_DP-LocalT)*EdgePc+(LocalT-1.0_DP)*h*EdgeDPc)
        dPc=2.0_DP*(1.0_DP-LocalT)*EdgePc/h+(2.0_DP*LocalT-1.0_DP)*EdgeDPc
      ELSE
        Pc=LocalT*EdgePc
        dPc=EdgePc/h
      END IF

      ! Preserve the liquid relative-permeability interpolation in VGM_Model.
      Kl=1.0_DP-LocalT*(1.0_DP-EdgeKl)
      dKl=(EdgeKl-1.0_DP)/h

      ! Monotone cubic for gas from (0,0) with zero slope at S_g=0.
      IF (h*EdgeDKg <= 3.0_DP*EdgeKg .AND. EdgeDKg >= 0.0_DP) THEN
        Kg=LocalT**2*((3.0_DP-2.0_DP*LocalT)*EdgeKg-(1.0_DP-LocalT)*h*EdgeDKg)
        dKg=LocalT*(6.0_DP*(1.0_DP-LocalT)*EdgeKg+ &
                    (3.0_DP*LocalT-2.0_DP)*h*EdgeDKg)/h
      ELSE
        Kg=LocalT*EdgeKg
        dKg=EdgeKg/h
      END IF

    ELSE IF (x > 1.0_DP-h) THEN

      LocalT=(x-(1.0_DP-h))/h

      Pc=EdgePc+(x-(1.0_DP-h))*EdgeDPc
      dPc=EdgeDPc

      Kl=(1.0_DP-LocalT)*EdgeKl
      dKl=-EdgeKl/h
      Kg=EdgeKg+LocalT*(1.0_DP-EdgeKg)
      dKg=(1.0_DP-EdgeKg)/h

      ! Remove roundoff in the endpoint evaluation, not a saturation clip.
      IF (x == 1.0_DP) THEN
        Kl=0.0_DP
        Kg=1.0_DP
      END IF

    ELSE

      Pc=EdgePc
      Kl=EdgeKl
      Kg=EdgeKg
      dPc=EdgeDPc
      dKl=EdgeDKl
      dKg=EdgeDKg

    END IF

    ! Guard derivative scaling and pressure offset against overflow.
    ierr=CapillaryNumericRange
    IF (.NOT.ALL(IEEE_IS_FINITE([Pc,Kl,Kg,dPc,dKl,dKg]))) RETURN
    IF (MAX(ABS(dPc),ABS(dKl),ABS(dKg)) > HUGE(1.0_DP)*MobileFraction) RETURN
    IF (Pc > HUGE(1.0_DP)-Material%EntryPressurePa) RETURN

    PcPa=Material%EntryPressurePa+Pc
    KrLiquid=Kl
    KrGas=Kg
    dPc_dSg=dPc/MobileFraction
    dKrLiquid_dSg=dKl/MobileFraction
    dKrGas_dSg=dKg/MobileFraction
    ierr=CapillaryOK

  END SUBROUTINE EvaluateCapillaryProperties


  PURE SUBROUTINE RawVGM(x,AlphaPressure,n,Pc,Kl,Kg,dPc,dKl,dKg,ierr)

    ! Raw van Genuchten-Mualem curve and derivatives with respect to
    ! effective gas saturation x, strictly between the endpoint cutoffs.
    !
    ! s = 1-x, u = s**(1/m), B = 1-u, A = B**m, W = 1-A.
    ! dA/dx = u*B**(m-1)/s.
    !
    ! dPc/dx = Pc/((n-1)*s*B);
    ! dKl/dx = -W**2/(2*sqrt(s)) - 2*sqrt(s)*W*dA/dx;
    ! dKg/dx =  B**(2*m)/(2*sqrt(x)) + 2*sqrt(x)*A*dA/dx.
    !
    ! Use log forms for Pc and dPc to avoid evaluating s**(-1/m)
    ! directly, which can overflow for n near one.

    REAL(DP), INTENT(IN) :: x,AlphaPressure,n
    REAL(DP), INTENT(OUT) :: Pc,Kl,Kg,dPc,dKl,dKg
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: s,m,LogInvU,u,B,MinusLogB,A,W,dA
    REAL(DP) :: LogPc,LogDPc,SafeLogMax

    ierr=CapillaryNumericRange
    Pc=0.0_DP
    Kl=0.0_DP
    Kg=0.0_DP
    dPc=0.0_DP
    dKl=0.0_DP
    dKg=0.0_DP

    s=1.0_DP-x
    m=(n-1.0_DP)/n
    LogInvU=-LOG(s)/m
    IF (LogInvU > -LOG(TINY(1.0_DP))) THEN
      u=0.0_DP
    ELSE
      u=EXP(-LogInvU)
    END IF
    B=OneMinusExp(LogInvU)
    IF (B <= 0.0_DP) RETURN

    ! Stable -log(1-u) when u is very small (otherwise cancellation
    ! would make the liquid relative permeability spuriously zero).
    IF (u < 1.0E-5_DP) THEN
      MinusLogB=u*(1.0_DP+u*(0.5_DP+u*(1.0_DP/3.0_DP+0.25_DP*u)))
    ELSE
      MinusLogB=-LOG(B)
    END IF
    A=EXP(-m*MinusLogB)
    W=OneMinusExp(m*MinusLogB)
    dA=u*EXP((1.0_DP-m)*MinusLogB)/s

    ! log((s**(-1/m)-1)) = LogInvU + log(B).
    LogPc=(LogInvU-MinusLogB)/n-LOG(AlphaPressure)
    LogDPc=LogPc-LOG(n-1.0_DP)-LOG(s)+MinusLogB
    ! Reserve numerical headroom for the endpoint extensions.
    SafeLogMax=LOG(HUGE(1.0_DP))-20.0_DP
    IF (.NOT.ALL(IEEE_IS_FINITE([LogPc,LogDPc]))) RETURN
    IF (MAX(LogPc,LogDPc) > SafeLogMax) RETURN

    IF (LogPc >= LOG(TINY(1.0_DP))) Pc=EXP(LogPc)
    IF (LogDPc >= LOG(TINY(1.0_DP))) dPc=EXP(LogDPc)

    Kl=SQRT(s)*W**2
    Kg=SQRT(x)*A**2
    dKl=-0.5_DP*W**2/SQRT(s)-2.0_DP*SQRT(s)*W*dA
    dKg=0.5_DP*A**2/SQRT(x)+2.0_DP*SQRT(x)*A*dA

    ierr=CapillaryOK

  END SUBROUTINE RawVGM


  PURE REAL(DP) FUNCTION OneMinusExp(z) RESULT(Value)

    ! Evaluate 1-exp(-z), z >= 0, without cancellation close to zero.
    REAL(DP), INTENT(IN) :: z
    IF (z < 1.0E-5_DP) THEN
      Value=z*(1.0_DP-z*(0.5_DP-z*(1.0_DP/6.0_DP-z/24.0_DP)))
    ELSE IF (z > -LOG(TINY(1.0_DP))) THEN
      Value=1.0_DP
    ELSE
      Value=1.0_DP-EXP(-z)
    END IF

  END FUNCTION OneMinusExp

END MODULE CapillaryProperties
