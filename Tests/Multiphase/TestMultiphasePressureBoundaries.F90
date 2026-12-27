PROGRAM TestMultiphasePressureBoundaries
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseBoundaryConditions
  USE MultiphaseCellChemistry
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2
  REAL(DP), PARAMETER :: h=1.0E-3_DP
  REAL(DP), PARAMETER :: fdScale(neq)=[0.2_DP,1.0E5_DP,0.2_DP,0.5_DP,0.3_DP,0.1_DP,0.05_DP,15.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c,donor
  TYPE(PrescribedMultiphaseBoundary) :: b
  REAL(DP) :: x(neq),feedX(neq),liquidRate,gasRate,expected(nc),expectedPower
  REAL(DP) :: rate(nc),power,dr(nc,neq),dh(neq),y(ng),pg,pw,area,dist,grav,kNormal
  INTEGER(I4B) :: ierr
  ! Manufactured database and reference coefficients; only for testing.
  ! Components H+, H2O, CO2(aq), O2(aq); secondary HCO3-, CO3--.
  ! Gas species CO2, H2O vapor, trace O2. Water slot intentionally not 1.
  a%WaterIndex=iw
  a%ActivityModel=ActivityHelgeson
  a%UseEquilibriumFit=.TRUE.
  a%UseDHFit=.TRUE.
  a%AqStoich=TRANSPOSE(RESHAPE([-1.0_DP,1.0_DP,1.0_DP,0.0_DP, &
                               -2.0_DP,1.0_DP,1.0_DP,0.0_DP],[nc,ns]))
  a%GasStoich=TRANSPOSE(RESHAPE([0.0_DP,0.0_DP,1.0_DP,0.0_DP, &
                                0.0_DP,1.0_DP,0.0_DP,0.0_DP, &
                                0.0_DP,0.0_DP,0.0_DP,1.0_DP],[nc,ng]))
  a%AqLog10K=[4.5_DP,8.0_DP]
  a%GasLog10K=[-0.3_DP,0.5_DP,0.5_DP]
  ALLOCATE(a%AqFit(ns,5),a%GasFit(ng,5))
  a%AqFit(1,:)=[0.2_DP,3.0_DP,1.0E-3_DP,30.0_DP,200.0_DP]
  a%AqFit(2,:)=[-0.1_DP,8.5_DP,2.0E-3_DP,-20.0_DP,110.0_DP]
  a%GasFit(1,:)=[0.1_DP,-0.7_DP,3.0E-4_DP,15.0_DP,100.0_DP]
  a%GasFit(2,:)=[0.04_DP,0.5_DP,1.0E-4_DP,5.0_DP,40.0_DP]
  a%GasFit(3,:)=[0.07_DP,0.1_DP,-2.0E-4_DP,-10.0_DP,80.0_DP]
  a%DHFit(1,:)=[0.49_DP,3.0E-4_DP,2.0E-6_DP,-1.0E-9_DP,2.0E-12_DP]
  a%DHFit(2,:)=[0.32_DP,2.0E-4_DP,-1.0E-6_DP,3.0E-9_DP,-1.0E-12_DP]
  a%DHFit(3,:)=[0.045_DP,1.0E-4_DP,1.0E-7_DP,2.0E-10_DP,1.0E-13_DP]
  a%DHConstant=a%DHFit(:,1)
  a%SpeciesWeight=[1.00794_DP,18.01528_DP,44.0095_DP,31.9988_DP,61.0168_DP,60.0089_DP]
  a%Charge=[1.0_DP,0.0_DP,0.0_DP,0.0_DP,-1.0_DP,-2.0_DP]
  a%IonSize=[9.0_DP,0.0_DP,0.0_DP,0.0_DP,4.0_DP,5.0_DP]
  a%SpeciesBdot=[0.04_DP,0.0_DP,0.0_DP,0.0_DP,0.06_DP,0.05_DP]
  a%SaltWeight=[0.5_DP,0.0_DP,0.2_DP,0.1_DP,1.0_DP,1.0_DP]
  a%WaterSoluteMask=[.TRUE.,.FALSE.,.TRUE.,.TRUE.,.TRUE.,.TRUE.]
  a%GasMW=[0.0440095_DP,0.01801528_DP,0.0319988_DP]
  a%GasViscosityRef=[1.48E-5_DP,1.0E-5_DP,2.05E-5_DP]
  a%GasViscosityExponent=[0.8_DP,0.7_DP,0.7_DP]
  a%GasEnthalpyRef=[0.0_DP,44000.0_DP,0.0_DP]
  a%GasCp=[37.0_DP,34.0_DP,29.0_DP]
  a%GasConductivity=[0.018_DP,0.025_DP,0.027_DP]
  a%Porosity=0.27_DP
  a%NormalPermeability=1.0E-13_DP
  a%MolecularLiquid=1.0E-9_DP
  a%MolecularGas=2.0E-5_DP
  a%Capillary%ResidualLiquidSaturation=0.08_DP
  a%Capillary%AlphaPerPa=1.0E-4_DP
  a%Capillary%VanGenuchtenN=1.7_DP
  a%LiquidFlow%MassDensity=999.0_DP
  a%LiquidFlow%DynamicViscosity=9.0E-4_DP
  a%LiquidFlow%IsothermalCompressibility=4.5E-10_DP
  a%LiquidFlow%ThermalExpansion=2.8E-4_DP
  a%LiquidFlow%DensityLogMolalitySlope=0.02_DP
  a%LiquidFlow%ViscosityLogPressureSlope=1.0E-9_DP
  a%LiquidFlow%ViscosityLogTemperatureSlope=-0.015_DP
  a%LiquidFlow%ViscosityLogMolalitySlope=0.12_DP
  a%LiquidThermal%HeatCapacityJkgK=4180.0_DP
  a%LiquidThermal%EnthalpyMolalitySlope=120.0_DP
  a%LiquidThermal%ConductivityWmK=0.6_DP
  a%RockThermal%DensityKgM3=2680.0_DP
  a%RockThermal%HeatCapacityJkgK=850.0_DP
  a%RockThermal%ConductivityWmK=2.5_DP


  a%GasFit(1,2)=-3.0_DP


  x=[-6.0_DP,2.0E5_DP,-3.0_DP,-10.0_DP,LOG(0.12_DP),LOG(0.96_DP),0.18_DP,333.15_DP]
  CALL equilibrate(a,x)
  CALL EvaluateCellChemistry(a,x,c,ierr)
  CALL require(ierr==CellChemistryOK,'interior state')
  feedX=x
  feedX(3)=feedX(3)-0.5_DP
  feedX(neq)=feedX(neq)+15.0_DP
  CALL equilibrate(a,feedX)
  CALL EvaluateCellChemistry(a,feedX,donor,ierr)
  CALL require(ierr==CellChemistryOK,'named aqueous feed')
  pw=c%Flow%Liquid%PressureAbsPa
  pg=c%Flow%Gas%PressureAbsPa
  area=0.2_DP
  dist=0.35_DP
  grav=-9.806_DP
  kNormal=1.0E-13_DP
  y=[0.7_DP,0.0_DP,0.3_DP]

  ! Independent liquid prescribed rate with gas pressure feeding an
  ! unrelated gas mixture. No pressure-equilibrium constraint at face.
  b%PressureGeometry=DarcyFaceGeometry(area,dist,0.0_DP,grav)
  b%PressureNormalK=kNormal
  b%LiquidRate=2.0E-6_DP
  CALL CaptureLiquidBoundaryFeed(donor,b%LiquidFeed,ierr)
  CALL require(ierr==BoundaryOK,'liquid rate feed')
  b%GasPressure%PressurePa=1.5_DP*pg
  CALL BuildGasPressureBoundaryFeed(a,b%GasPressure%PressurePa,365.15_DP,y, &
       b%GasFeed,b%GasPressure%Donor,ierr)
  CALL require(ierr==BoundaryOK,'independent gas pressure feed')
  gasRate=-area*kNormal/dist*(pg-b%GasPressure%PressurePa+grav*dist*c%Flow%Gas%Fluid%MassDensity)/ &
       b%GasPressure%Donor%Fluid%DynamicViscosity
  CALL require(gasRate>0.0_DP,'inward gas drive')
  expected=b%LiquidRate*b%LiquidFeed%Component+gasRate*b%GasFeed%Component
  expectedPower=b%LiquidRate*b%LiquidFeed%EnthalpyDensity+gasRate*b%GasFeed%EnthalpyDensity
  CALL check_state('liquid rate and gas pressure')
  CALL check_jacobian('mixed liquid rate and gas pressure')

  ! Two independent prescribed pressures: liquid enters, gas exits.
  ! The outside donor liquid concentrations vary with absolute Pw, not
  ! gas pressure. Outflow composition follows the current Newton cell.
  b%LiquidRate=0.0_DP
  b%LiquidPressure%PressurePa=1.5_DP*pw
  CALL BuildLiquidPressureBoundaryFeed(a,donor,b%LiquidPressure%PressurePa, &
       b%LiquidFeed,b%LiquidPressure%Donor,ierr)
  CALL require(ierr==BoundaryOK,'independent liquid pressure feed')
  CALL close(b%LiquidFeed%Component(iw),donor%Flow%LiquidComponent(iw)* &
       b%LiquidFeed%MassDensity/donor%Flow%Liquid%Fluid%MassDensity,'pressure-corrected solvent density')
  b%GasFeed=PhaseBoundaryFeed()
  b%GasPressure%PressurePa=0.5_DP*pg
  b%GasPressure%OutflowOnly=.TRUE.
  liquidRate=-area*kNormal/dist*(pw-b%LiquidPressure%PressurePa+grav*dist*c%Flow%Liquid%Fluid%MassDensity)/ &
       b%LiquidPressure%Donor%Fluid%DynamicViscosity
  gasRate=-area*kNormal/dist*(pg-b%GasPressure%PressurePa+grav*dist*c%Flow%Gas%Fluid%MassDensity)* &
       c%Flow%Gas%RelativePermeability/c%Flow%Gas%Fluid%DynamicViscosity
  CALL require(liquidRate>0.0_DP .AND. gasRate<0.0_DP,'opposing phase rates')
  expected=liquidRate*b%LiquidFeed%Component+gasRate*c%Flow%GasComponent
  expectedPower=liquidRate*b%LiquidFeed%EnthalpyDensity+gasRate*c%Energy%Gas%EnthalpyDensity
  CALL check_state('independent phase pressures')
  CALL check_jacobian('independent phase pressures')

  ! A pressure outflow-only boundary closes on reversed driving force.
  b=PrescribedMultiphaseBoundary()
  b%PressureGeometry=DarcyFaceGeometry(area,dist,0.0_DP,grav)
  b%PressureNormalK=kNormal
  b%LiquidPressure%PressurePa=2.0_DP*pw
  b%LiquidPressure%OutflowOnly=.TRUE.
  expected=0.0_DP
  expectedPower=0.0_DP
  CALL check_state('reverse drive blocked')
  CALL require(ALL(dr==0.0_DP) .AND. ALL(dh==0.0_DP),'blocked derivative')

  ! Gas pressure can drive inflow to a gas-free cell; gas extraction by
  ! pressure smoothly gives zero at zero donor relative permeability.
  x(nc+3)=0.0_DP
  CALL EvaluateCellChemistry(a,x,c,ierr)
  CALL require(ierr==CellChemistryOK,'gas-free interior')
  pg=c%Flow%Gas%PressureAbsPa
  b%LiquidPressure=PhasePressureBoundary()
  b%GasPressure%PressurePa=0.5_DP*pg
  b%GasPressure%OutflowOnly=.TRUE.
  CALL check_state('absent gas cannot be exported by a pressure boundary')
  b%GasPressure%OutflowOnly=.FALSE.
  b%GasPressure%PressurePa=1.5_DP*pg
  CALL BuildGasPressureBoundaryFeed(a,b%GasPressure%PressurePa,365.15_DP,y, &
       b%GasFeed,b%GasPressure%Donor,ierr)
  CALL require(ierr==BoundaryOK,'gas pressure supply')
  gasRate=-area*kNormal/dist*(pg-b%GasPressure%PressurePa+grav*dist*c%Flow%Gas%Fluid%MassDensity)/ &
       b%GasPressure%Donor%Fluid%DynamicViscosity
  expected=gasRate*b%GasFeed%Component
  expectedPower=gasRate*b%GasFeed%EnthalpyDensity
  CALL require(gasRate>0.0_DP,'gas pressure drive into gas-free receiver')
  CALL check_state('gas pressure injects into gas-free cell')
  b%PressureNormalK=0.0_DP
  expected=0.0_DP
  expectedPower=0.0_DP
  CALL check_state('zero normal permeability closes pressure face')
  b%GasRate=1.0E-5_DP
  CALL EvaluateMultiphaseBoundary(b,c,.TRUE.,rate,power,dr,dh,ierr)
  CALL require(ierr==BoundaryInvalidInput,'reject same-phase rate plus pressure')
  PRINT *, 'PASS: independent phase pressures, mixed pressure/rate boundaries, one-way outflow and analytic Jacobian.'
CONTAINS
  SUBROUTINE check_state(label)
    CHARACTER(*), INTENT(IN) :: label
    CALL EvaluateMultiphaseBoundary(b,c,.TRUE.,rate,power,dr,dh,ierr)
    CALL require(ierr==BoundaryOK,label)
    CALL require(MAXVAL(ABS(rate-expected))<1.0E-10_DP*MAX(1.0_DP,MAXVAL(ABS(expected))),label//' component rate')
    CALL close(power,expectedPower,label//' power')
  END SUBROUTINE
  SUBROUTINE check_jacobian(label)
    CHARACTER(*), INTENT(IN) :: label
    TYPE(CellChemistryResult) :: cp,cm
    REAL(DP) :: xp(neq),xm(neq),rp(nc),rm(nc),hp,hm,zr(nc,neq),zh(neq),fd(nc),fh,err
    INTEGER :: j
    REAL(DP) :: maxerr
    maxerr=0.0_DP
    DO j=1,neq
      xp=x
      xm=x
      xp(j)=x(j)+h*fdScale(j)
      xm(j)=x(j)-h*fdScale(j)
      CALL EvaluateCellChemistry(a,xp,cp,ierr)
      CALL require(ierr==CellChemistryOK,'plus trial')
      CALL EvaluateCellChemistry(a,xm,cm,ierr)
      CALL require(ierr==CellChemistryOK,'minus trial')
      CALL EvaluateMultiphaseBoundary(b,cp,.FALSE.,rp,hp,zr,zh,ierr)
      CALL require(ierr==BoundaryOK,'plus boundary')
      CALL EvaluateMultiphaseBoundary(b,cm,.FALSE.,rm,hm,zr,zh,ierr)
      CALL require(ierr==BoundaryOK,'minus boundary')
      fd=(rp-rm)/(2*h)
      fh=(hp-hm)/(2*h)
      err=MAXVAL(ABS(fd-dr(:,j)*fdScale(j))/(5.0E-5_DP*MAX(1.0E-6_DP,ABS(fd),ABS(dr(:,j)*fdScale(j)))))
      err=MAX(err,ABS(fh-dh(j)*fdScale(j))/(5.0E-5_DP*MAX(1.0E-4_DP,ABS(fh),ABS(dh(j)*fdScale(j)))))
      maxerr=MAX(maxerr,err)
    END DO
    WRITE(*,'(A,A,ES12.4)') TRIM(label),': maximum scaled Jacobian discrepancy = ',maxerr
    CALL require(maxerr<1.0_DP,label//' Jacobian')
  END SUBROUTINE
  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label
      ERROR STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE close(actual,expected,label)
    REAL(DP), INTENT(IN) :: actual,expected
    CHARACTER(*), INTENT(IN) :: label
    CALL require(ABS(actual-expected)<=1.0E-9_DP*MAX(1.0_DP,ABS(actual),ABS(expected)),label)
  END SUBROUTINE
  SUBROUTINE equilibrate(data,v)
    TYPE(CellChemistryData), INTENT(IN) :: data
    REAL(DP), INTENT(INOUT) :: v(:)
    TYPE(CellChemistryResult) :: s
    INTEGER(I4B) :: status
    INTEGER :: it
    DO it=1,50
      CALL EvaluateCellChemistry(data,v,s,status)
      CALL require(status==CellChemistryOK,'manufactured closure construction')
      v(nc+1)=LOG(s%Closure%CalculatedIonicStrength)
      v(nc+2)=LOG(s%Closure%CalculatedWaterActivity)
      IF(MAXVAL(ABS(s%Closure%Residual))<1.0E-13_DP) EXIT
    END DO
    v(iw)=1.0E5_DP*EXP(s%Phase%LnBubblePressureRatio)-s%CapillaryPressurePa
    CALL EvaluateCellChemistry(data,v,s,status)
    CALL require(status==CellChemistryOK,'equilibrated reference state')
    CALL require(MAXVAL(ABS(s%Closure%Residual))<1.0E-11_DP .AND. &
         ABS(s%Phase%ConstraintResidual)<1.0E-11_DP,'reference state chemical and phase closure')
  END SUBROUTINE
END PROGRAM TestMultiphasePressureBoundaries
