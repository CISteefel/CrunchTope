PROGRAM TestMultiphaseDiffusiveBoundaries
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseBoundaryConditions
  USE MultiphaseCellChemistry
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE MulticomponentDiffusion
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2
  REAL(DP), PARAMETER :: h=1.0E-3_DP
  REAL(DP), PARAMETER :: fdScale(neq)=[0.2_DP,1.0E5_DP,0.2_DP,0.5_DP,0.3_DP,0.1_DP,0.05_DP,15.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c,donor
  TYPE(PrescribedMultiphaseBoundary) :: b
  TYPE(SpeciesDiffusionOptions) :: opt
  TYPE(SpeciesDiffusionFace) :: sf
  REAL(DP) :: x(neq),feedX(neq),rate(nc),power,dr(nc,neq),dh(neq)
  REAL(DP) :: expected(nc),expectedPower,jL(nc),jG(ng),kl,kg,sg,tf
  REAL(DP), ALLOCATABLE :: aq(:),gas(:)
  REAL(DP), PARAMETER :: area=0.2_DP,dist=0.35_DP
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
  ! Diffusion alone: independent fixed exterior phase compositions;
  ! both Darcy rates and both prescribed pressures remain zero.
  b%DiffusionGeometry=DarcyFaceGeometry(area,dist,0.0_DP,0.0_DP)
  b%LiquidDiffusionState=donor
  b%GasDiffusionState=donor
  sg=c%Flow%GasSaturation
  kl=area/dist*a%MolecularLiquid*a%Porosity**(4.0_DP/3.0_DP)*(1-sg)**(10.0_DP/3.0_DP)*c%Flow%WaterBasis
  kg=area/dist*a%MolecularGas*a%Porosity**(4.0_DP/3.0_DP)*sg**(10.0_DP/3.0_DP)*c%Flow%GasMolarDensity
  jL=kl*(donor%Flow%LiquidDiffusionCoordinate-c%Flow%LiquidDiffusionCoordinate)
  jG=kg*(donor%Flow%GasMoleFraction-c%Flow%GasMoleFraction)
  tf=0.5_DP*(c%Energy%TemperatureK+donor%Energy%TemperatureK)
  expected=jL+MATMUL(jG,a%GasStoich)
  expectedPower=DOT_PRODUCT(jG,a%GasEnthalpyRef+a%GasCp*(tf-a%GasReferenceTemperature))
  CALL require(MAXVAL(ABS(jL))>0.0_DP .AND. MAXVAL(ABS(jG))>0.0_DP,'nonzero diffusive gradients')
  CALL require(ABS(SUM(jG))<=1.0E-12_DP*MAXVAL(ABS(jG)),'equimolar gas counterdiffusion')
  ! Secondary aqueous species may carry a water COMPONENT even though
  ! molecular solvent itself has zero Fick flux.
  CALL require(ABS(jL(iw)-kl*DOT_PRODUCT(a%AqStoich(:,iw), &
       donor%SpeciesMolality(nc+1:)-c%SpeciesMolality(nc+1:)))<=1.0E-14_DP, &
       'water component diffusion from secondary species only')
  CALL check_state('scalar fixed-composition diffusion')
  CALL check_jacobian('scalar boundary diffusion')

  ! The species-resolved model must give the negative of the existing
  ! outward internal-face kernel with a fixed zero-distance reservoir.
  opt%UseAqueous=.TRUE.
  opt%UseGas=.TRUE.
  opt%IncludeActivityGradient=.TRUE.
  opt%AqueousD=[9.3E-9_DP,0.0_DP,1.9E-9_DP,2.0E-9_DP,1.18E-9_DP,0.92E-9_DP]
  opt%AqueousHRef=[-4000.0_DP,0.0_DP,7000.0_DP,-1000.0_DP,15000.0_DP,25000.0_DP]
  opt%AqueousCp=[10.0_DP,75.0_DP,40.0_DP,29.0_DP,60.0_DP,60.0_DP]
  opt%AqueousActivationOverR=2200.0_DP
  opt%AqueousFormationFactor=1.3_DP
  opt%GasBinaryD=RESHAPE([0.0_DP,1.5E-5_DP,2.3E-5_DP, &
                         1.5E-5_DP,0.0_DP,1.8E-5_DP, &
                         2.3E-5_DP,1.8E-5_DP,0.0_DP],[ng,ng])
  CALL PrepareSpeciesDiffusionFace(opt,a,b%DiffusionGeometry,c,donor,sf,expected,expectedPower,ierr)
  CALL require(ierr==SpeciesDiffusionOK,'existing species-resolved reference kernel')
  expected=-expected
  expectedPower=-expectedPower
  CALL GetSpeciesDiffusionRates(sf,aq,gas,ierr)
  CALL require(ierr==SpeciesDiffusionOK,'reference molecular fluxes')
  CALL require(ABS(SUM(gas))<=1.0E-12_DP*MAXVAL(ABS(gas)),'Maxwell-Stefan equimolar flux')
  CALL require(ABS(DOT_PRODUCT(a%Charge,aq))<=1.0E-12_DP*MAXVAL(ABS(aq)),'zero diffusive electric current')
  CALL check_state('species-resolved fixed-composition diffusion')
  CALL check_jacobian('species-resolved boundary diffusion')

  ! Losing the interior gas phase closes only its diffusive path.
  ! A virtual gas composition in a gas-free cell cannot carry gas flux.
  DEALLOCATE(b%LiquidDiffusionState)
  x(nc+3)=0.0_DP
  CALL EvaluateCellChemistry(a,x,c,ierr)
  CALL require(ierr==CellChemistryOK,'gas-free interior')
  expected=0.0_DP
  expectedPower=0.0_DP
  CALL check_state('gas-free species-resolved boundary')
  CALL require(ALL(dr==0.0_DP) .AND. ALL(dh==0.0_DP),'zero gas diffusion Jacobian at endpoint')
  opt=SpeciesDiffusionOptions()
  CALL check_state('gas-free scalar boundary')
  CALL require(ALL(dr==0.0_DP) .AND. ALL(dh==0.0_DP),'zero scalar gas diffusion Jacobian at endpoint')
  PRINT *, 'PASS: independent phase diffusion, fixed-exterior derivatives, species enthalpy and gas-free closure.'
CONTAINS
  SUBROUTINE check_state(label)
    CHARACTER(*), INTENT(IN) :: label
    CALL EvaluateMultiphaseBoundary(b,c,.TRUE.,rate,power,dr,dh,ierr,a,opt)
    CALL require(ierr==BoundaryOK,label)
    CALL require(ALL(ABS(rate-expected)<=1.0E-14_DP+1.0E-9_DP*ABS(expected)),label//' component flux')
    CALL require(ABS(power-expectedPower)<=1.0E-12_DP+1.0E-9_DP*ABS(expectedPower),label//' power')
  END SUBROUTINE
  SUBROUTINE check_jacobian(label)
    CHARACTER(*), INTENT(IN) :: label
    TYPE(CellChemistryResult) :: cp,cm
    REAL(DP) :: xp(neq),xm(neq),rp(nc),rm(nc),hp,hm,zr(nc,neq),zh(neq),fd(nc),fh,err,maxerr
    INTEGER :: j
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
      CALL EvaluateMultiphaseBoundary(b,cp,.FALSE.,rp,hp,zr,zh,ierr,a,opt)
      CALL require(ierr==BoundaryOK,'plus boundary')
      CALL EvaluateMultiphaseBoundary(b,cm,.FALSE.,rm,hm,zr,zh,ierr,a,opt)
      CALL require(ierr==BoundaryOK,'minus boundary')
      fd=(rp-rm)/(2*h)
      fh=(hp-hm)/(2*h)
      err=MAXVAL(ABS(fd-dr(:,j)*fdScale(j))/(1.0E-12_DP+5.0E-5_DP*MAX(ABS(fd),ABS(dr(:,j)*fdScale(j)))))
      err=MAX(err,ABS(fh-dh(j)*fdScale(j))/(1.0E-8_DP+5.0E-5_DP*MAX(ABS(fh),ABS(dh(j)*fdScale(j)))))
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
END PROGRAM TestMultiphaseDiffusiveBoundaries
