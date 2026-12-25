PROGRAM TestCapillaryProperties
  ! Standalone module test. Build outside Source to avoid a second MAIN
  ! program in CrunchFlow's normal application build.
  USE crunchtype, ONLY: DP,I4B,LGT
  USE params, ONLY: rho_water
  USE hydraulic_function_module, ONLY: VGM_Model,VGM_parameters
  USE CapillaryProperties
  IMPLICIT NONE

  TYPE(CapillaryParameterSet) :: Material,FromLegacy
  REAL(DP), PARAMETER :: Phi=0.3_DP,Sr=0.05_DP,AlphaHead=3.5_DP
  REAL(DP), PARAMETER :: g=9.80665_DP
  REAL(DP), PARAMETER :: Ns(4)=[1.2_DP,1.4_DP,2.0_DP,3.0_DP]
  REAL(DP), PARAMETER :: xs(8)=[0.0002_DP,0.0011_DP,0.01_DP,0.2_DP, &
                               0.5_DP,0.9_DP,0.9989_DP,0.9995_DP]
  REAL(DP) :: Sg,Step,Values(3),Derivatives(3),Plus(3),Minus(3),Unused(3)
  REAL(DP) :: FD(3),Scale(3),Psi,Theta,Kr,dTheta,dKr,Rho,Frac
  INTEGER(I4B) :: ierr,i,j

  Rho=REAL(rho_water,DP)
  Frac=1.0_DP-Sr

  ! First validate actual legacy array adapter, including allocation
  ! and index guards. This is a local test process, not the existing solver.
  CALL GetLegacyVGMParameters(1,1,1,Phi,FromLegacy,ierr)
  CALL Check(ierr==CapillaryLegacyUnavailable,'unallocated legacy parameters')

  ALLOCATE(VGM_parameters%theta_r(1,1,1),VGM_parameters%theta_s(1,1,1), &
           VGM_parameters%alpha(1,1,1),VGM_parameters%n(1,1,1))
  VGM_parameters%theta_r=Phi*Sr
  VGM_parameters%theta_s=Phi
  VGM_parameters%alpha=AlphaHead
  VGM_parameters%n=1.4_DP

  CALL GetLegacyVGMParameters(0,1,1,Phi,FromLegacy,ierr)
  CALL Check(ierr==CapillaryLegacyUnavailable,'legacy index bounds')
  CALL GetLegacyVGMParameters(1,1,1,Phi,FromLegacy,ierr)
  CALL Check(ierr==CapillaryOK,'legacy adapter')
  CALL Check(ABS(FromLegacy%AlphaPerPa-AlphaHead/(Rho*g)) < &
             1.0E-12_DP*AlphaHead/(Rho*g),'alpha conversion')
  CALL Check(ABS(FromLegacy%ResidualLiquidSaturation-Sr)<1.0E-12_DP,'residual saturation')

  CALL ConvertRichardsVGMParameters(Phi*Sr,Phi,Phi+0.01_DP,AlphaHead,1.4_DP,Rho,Material,ierr)
  CALL Check(ierr==CapillaryInvalidParameter,'incompatible saturated water content')

  DO i=1,SIZE(Ns)
    CALL ConvertRichardsVGMParameters(Phi*Sr,Phi,Phi,AlphaHead,Ns(i),Rho,Material,ierr)
    CALL Check(ierr==CapillaryOK,'valid material')
    Frac=1.0_DP-Material%ResidualLiquidSaturation

    ! Single-liquid and residual-liquid states:
    CALL Evaluate(0.0_DP,Material,Values,Derivatives)
    CALL Check(ABS(Values(1))<1.0E-12_DP,'zero capillary pressure at saturation')
    CALL Check(ABS(Values(2)-1.0_DP)<1.0E-12_DP,'liquid mobility at saturation')
    CALL Check(ABS(Values(3))<1.0E-12_DP,'gas mobility at gas-free state')
    CALL Evaluate(Frac,Material,Values,Derivatives)
    CALL Check(Values(1)>0.0_DP,'finite positive dry-end capillary pressure')
    CALL Check(ABS(Values(2))<1.0E-12_DP,'zero residual liquid mobility')
    CALL Check(ABS(Values(3)-1.0_DP)<1.0E-12_DP,'unit dry-end gas mobility')

    ! Invalid Newton trial must not be silently clipped.
    CALL EvaluateCapillaryProperties(-0.01_DP,Material,Values(1),Values(2),Values(3), &
                                     Derivatives(1),Derivatives(2),Derivatives(3),ierr)
    CALL Check(ierr==CapillaryInvalidSaturation,'negative saturation rejected')

    ! Compare every analytical derivative to centered differences,
    ! including both endpoint regularizations but excluding splice points.
    DO j=1,SIZE(xs)
      Sg=Frac*xs(j)
      Step=1.0E-7_DP*Frac
      CALL Evaluate(Sg,Material,Values,Derivatives)
      CALL Evaluate(Sg+Step,Material,Plus,Unused)
      CALL Evaluate(Sg-Step,Material,Minus,Unused)
      FD=(Plus-Minus)/(2.0_DP*Step)
      Scale=MAX(1.0E-4_DP,ABS(FD),ABS(Derivatives))
      IF (ANY(ABS(FD-Derivatives)>3.0E-4_DP*Scale)) THEN
        WRITE(*,*) 'n, Sg = ',Ns(i),Sg
        WRITE(*,*) 'FD          = ',FD
        WRITE(*,*) 'Analytical  = ',Derivatives
        ERROR STOP 'Derivative comparison failed'
      END IF
      CALL Check(Derivatives(1)>=0.0_DP .AND. Derivatives(2)<=0.0_DP .AND. &
                 Derivatives(3)>=0.0_DP,'derivative signs')

      ! Interior retention and liquid permeability against the original
      ! hydraulic_function module, not a duplicate of its implementation.
      IF (xs(j)>VGMEndpointWidth .AND. xs(j)<1.0_DP-VGMEndpointWidth) THEN
        Psi=-Values(1)/(Rho*g)
        CALL VGM_Model(Psi,Phi*Sr,Phi,AlphaHead,Ns(i),Theta,Kr,dTheta,dKr,.TRUE._LGT)
        CALL Check(ABS(Theta/Phi-(1.0_DP-Sg))<1.0E-10_DP,'legacy retention')
        CALL Check(ABS(Kr-Values(2))<1.0E-10_DP,'legacy liquid relative permeability')
        IF (Kr>1.0E-30_DP .AND. dTheta>0.0_DP) THEN
          CALL Check(ABS(-Phi*dKr/dTheta-Derivatives(2)) < &
                     1.0E-7_DP*MAX(1.0_DP,ABS(Derivatives(2))),'legacy liquid derivative')
        END IF
      END IF
    END DO
  END DO

  ! Explicit test of optional additive entry pressure.
  Material%EntryPressurePa=500.0_DP
  CALL Evaluate(0.0_DP,Material,Values,Derivatives)
  CALL Check(ABS(Values(1)-500.0_DP)<1.0E-12_DP,'explicit entry pressure')

  DEALLOCATE(VGM_parameters%theta_r,VGM_parameters%theta_s, &
             VGM_parameters%alpha,VGM_parameters%n)

  WRITE(*,'(A)') 'PASS: parameter conversion, phase endpoints, analytic derivatives and legacy VGM comparison.'

CONTAINS

  SUBROUTINE Check(OK,Message)
    LOGICAL, INTENT(IN) :: OK
    CHARACTER(LEN=*), INTENT(IN) :: Message
    IF (.NOT.OK) THEN
      WRITE(*,'(A,A)') 'FAIL: ',Message
      ERROR STOP 1
    END IF
  END SUBROUTINE Check

  SUBROUTINE Evaluate(Saturation,Parameters,V,D)
    REAL(DP), INTENT(IN) :: Saturation
    TYPE(CapillaryParameterSet), INTENT(IN) :: Parameters
    REAL(DP), INTENT(OUT) :: V(3),D(3)
    INTEGER(I4B) :: Status
    CALL EvaluateCapillaryProperties(Saturation,Parameters,V(1),V(2),V(3),D(1),D(2),D(3),Status)
    CALL Check(Status==CapillaryOK,'capillary evaluation')
  END SUBROUTINE Evaluate

END PROGRAM TestCapillaryProperties
