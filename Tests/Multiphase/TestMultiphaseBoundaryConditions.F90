PROGRAM TestMultiphaseBoundaryConditions
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseBoundaryConditions
  USE MultiphaseAssembly
  USE MultiphaseCellChemistry
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,ncell=2,nd=ncell*neq
  REAL(DP), PARAMETER :: dtSec=12.0_DP,h=1.0E-4_DP
  REAL(DP), PARAMETER :: fdScale(neq)=[0.2_DP,1.0E5_DP,0.2_DP,0.5_DP,0.3_DP,0.1_DP,0.05_DP,15.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c,donor
  TYPE(MultiphaseGrid) :: g,g0
  TYPE(MultiphaseAssemblyGraph) :: graph
  TYPE(MultiphaseAcceptedInventory) :: old,backup
  TYPE(MultiphaseAssemblyResult) :: r,r0,rp,rm
  TYPE(PhaseBoundaryFeed) :: gasFeed,liquidFeed,badFeed
  TYPE(PrescribedMultiphaseBoundary) :: condition
  REAL(DP) :: x(nd),feedX(neq),step(nd),fd(nd),j1(nd),j0(nd),dJ(nd)
  REAL(DP) :: net(nc),expectedPower,rate(nc),power,dRate(nc,neq),dPower(neq)
  REAL(DP) :: y(ng),tFeed,pFeed,eta,expectedMass(nc),maxerr,err
  REAL(DP) :: gasH(ng)
  INTEGER :: i,j,o,k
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

  ALLOCATE(g%Cell(ncell),g%Face(1),g%Reservoir(0))
  DO i=1,ncell
    o=(i-1)*neq
    g%Cell(i)%Chemistry=a
    g%Cell(i)%Volume=0.4_DP+0.15_DP*i
    ALLOCATE(g%Cell(i)%Aqueous(0),g%Cell(i)%Minerals%Mineral(0),g%Cell(i)%Minerals%Mechanism(0), &
        g%Cell(i)%Minerals%Stoich(0,nc),g%Cell(i)%Minerals%Log10K(0),g%Cell(i)%Minerals%Fit(0,5))
    x(o+1:o+neq)=[-6.0_DP+0.08_DP*(i-1),2.0E5_DP,-3.0_DP-0.1_DP*(i-1), &
         -10.0_DP+0.2_DP*(i-1),LOG(0.12_DP),LOG(0.96_DP),0.18_DP+0.02_DP*(i-1),333.15_DP-3.0_DP*(i-1)]
    CALL equilibrate(g%Cell(i)%Chemistry,x(o+1:o+neq))
  END DO
  g%Face(1)%Left=1
  g%Face(1)%Right=2
  g%Face(1)%Geometry=DarcyFaceGeometry(0.2_DP,0.35_DP,0.45_DP,0.0_DP)
  CALL InitializeMultiphaseAssemblyGraph(g,graph,ierr)
  CALL require(ierr==AssemblyOK,'graph')
  CALL CaptureMultiphaseInventory(g,x,old,ierr)
  CALL require(ierr==AssemblyOK,'old inventory')
  backup=old
  g0=g
  CALL assemble(g0,x,.TRUE.,r0)

  ! Independent mixed-gas feed: no aqueous equilibrium solve or gas
  ! saturation needed. Check the stoichiometric projection and enthalpy.
  y=[0.7_DP,0.0_DP,0.3_DP]
  pFeed=4.0E5_DP
  tFeed=365.15_DP
  CALL BuildGasBoundaryFeed(a,pFeed,tFeed,y,gasFeed,ierr)
  CALL require(ierr==BoundaryOK .AND. gasFeed%Ready,'mixed gas feed')
  eta=pFeed/(8.31446261815324_DP*tFeed)
  gasH=a%GasEnthalpyRef+a%GasCp*(tFeed-a%GasReferenceTemperature)
  CALL close(gasFeed%GasMolarDensity,eta,'ideal gas molar density')
  CALL close(gasFeed%MassDensity,eta*DOT_PRODUCT(y,a%GasMW),'gas mass density')
  CALL close(gasFeed%EnthalpyDensity,eta*DOT_PRODUCT(y,gasH),'gas enthalpy density')
  expectedMass=MATMUL(TRANSPOSE(a%GasStoich),eta*y)
  CALL require(MAXVAL(ABS(gasFeed%Component-expectedMass))<1.0E-9_DP,'gas component projection')
  CALL BuildGasBoundaryFeed(a,pFeed,tFeed,[0.0_DP,1.0_DP,0.0_DP],badFeed,ierr)
  CALL require(ierr==BoundaryOK .AND. badFeed%Ready,'pure water vapor feed with zero other species')
  CALL close(badFeed%Component(iw),eta,'water vapor component')
  CALL BuildGasBoundaryFeed(a,pFeed,tFeed,[0.8_DP,0.0_DP,0.3_DP],badFeed,ierr)
  CALL require(ierr/=BoundaryOK .AND. .NOT.badFeed%Ready,'reject nonnormalized gas feed')

  feedX=x(:neq)
  feedX(3)=feedX(3)-0.5_DP
  feedX(neq)=feedX(neq)+15.0_DP
  CALL equilibrate(a,feedX)
  CALL EvaluateCellChemistry(a,feedX,donor,ierr)
  CALL require(ierr==CellChemistryOK,'speciated liquid feed')
  CALL CaptureLiquidBoundaryFeed(donor,liquidFeed,ierr)
  CALL require(ierr==BoundaryOK .AND. liquidFeed%Ready,'capture injection feed')
  CALL require(ALL(liquidFeed%Component==donor%Flow%LiquidComponent),'includes solvent and secondary species')
  CALL close(liquidFeed%EnthalpyDensity,donor%Energy%Liquid%EnthalpyDensity,'liquid feed enthalpy')
  CALL require(liquidFeed%Component(iw)>1.0E4_DP,'bulk liquid water component')

  ! Cell 1: liquid injection, gas extraction, independent heat flux.
  ! Cell 2: gas injection, liquid extraction, conductive wall.
  ! Two boundaries in cell 1 exercise accumulation without changing CSR.
  ALLOCATE(g%Cell(1)%Boundary(2),g%Cell(2)%Boundary(1))
  g%Cell(1)%Boundary(1)%LiquidRate=2.0E-6_DP
  g%Cell(1)%Boundary(1)%LiquidFeed=liquidFeed
  g%Cell(1)%Boundary(1)%GasRate=-3.0E-5_DP
  g%Cell(1)%Boundary(2)%HeatPower=17.0_DP
  g%Cell(2)%Boundary(1)%GasRate=5.0E-5_DP
  g%Cell(2)%Boundary(1)%GasFeed=gasFeed
  g%Cell(2)%Boundary(1)%LiquidRate=-1.0E-6_DP
  g%Cell(2)%Boundary(1)%FixedTemperature=.TRUE.
  g%Cell(2)%Boundary(1)%TemperatureK=350.0_DP
  g%Cell(2)%Boundary(1)%AreaOverDistance=0.8_DP
  CALL assemble(g,x,.TRUE.,r)
  CALL assemble(g,x,.FALSE.,rp)
  CALL require(ALL(r%Residual==rp%Residual),'same residual without Jacobian')
  CALL require(graph%nBlock==4,'local boundary introduces no new sparse neighbors')
  DO i=1,ncell
    o=(i-1)*neq
    CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,x(o+1:o+neq),c,ierr)
    CALL require(ierr==CellChemistryOK,'cell donor properties')
    IF (i==1) THEN
      net=2.0E-6_DP*liquidFeed%Component-3.0E-5_DP*c%Flow%GasComponent
      expectedPower=2.0E-6_DP*liquidFeed%EnthalpyDensity-3.0E-5_DP*c%Energy%Gas%EnthalpyDensity+17.0_DP
    ELSE
      net=5.0E-5_DP*gasFeed%Component-1.0E-6_DP*c%Flow%LiquidComponent
      expectedPower=5.0E-5_DP*gasFeed%EnthalpyDensity-1.0E-6_DP*c%Energy%Liquid%EnthalpyDensity+ &
           0.8_DP*c%Energy%NormalBulkConductivity*(350.0_DP-c%Energy%TemperatureK)
    END IF
    CALL require(MAXVAL(ABS(r%BoundaryComponent(:,i)-net))<1.0E-12_DP,'integrated inward component sources')
    CALL close(r%BoundaryPower(i),expectedPower,'integrated inward energy sources')
    CALL require(MAXVAL(ABS(r%Residual(o+1:o+nc)-r0%Residual(o+1:o+nc)+net))<1.0E-10_DP, &
         'source signs, including pressure-slot water balance')
    CALL close(r%Residual(o+neq)-r0%Residual(o+neq),-expectedPower,'energy residual sign')
    CALL require(ALL(r%Residual(o+nc+1:o+neq-1)==r0%Residual(o+nc+1:o+neq-1)), &
         'no contamination of phase or chemical closure rows')
  END DO
  CALL require(MAXVAL(ABS(r%Residual(:nc)+r%Residual(neq+1:neq+nc)+SUM(r%BoundaryComponent,DIM=2)))<1.0E-10_DP, &
       'global component balance')
  CALL close(r%Residual(neq)+r%Residual(nd),-SUM(r%BoundaryPower),'global energy balance')
  CALL require(ALL(r%Block(:,:,graph%OffLR(1))==r0%Block(:,:,graph%OffLR(1))), 'no boundary off-diagonal contribution')
  CALL require(ALL(r%Block(:,:,graph%OffRL(1))==r0%Block(:,:,graph%OffRL(1))), 'no boundary off-diagonal contribution')

  ! Isolate boundary contribution in a directional finite difference
  ! via diagnostics, and compare it with the added sparse diagonal blocks.
  maxerr=0.0_DP
  DO j=1,nd
    k=1+MOD(j-1,neq)
    step=0.0_DP
    step(j)=fdScale(k)
    CALL ApplyMultiphaseJacobian(graph,r,step,j1,ierr)
    CALL require(ierr==AssemblyOK,'Jacobian with boundaries')
    CALL ApplyMultiphaseJacobian(graph,r0,step,j0,ierr)
    CALL require(ierr==AssemblyOK,'reference Jacobian')
    dJ=j1-j0
    CALL assemble(g,x+h*step,.FALSE.,rp)
    CALL assemble(g,x-h*step,.FALSE.,rm)
    fd=0.0_DP
    DO i=1,ncell
      o=(i-1)*neq
      fd(o+1:o+nc)=-(rp%BoundaryComponent(:,i)-rm%BoundaryComponent(:,i))/(2.0_DP*h)
      fd(o+neq)=-(rp%BoundaryPower(i)-rm%BoundaryPower(i))/(2.0_DP*h)
    END DO
    err=MAXVAL(ABS(fd-dJ)/(2.0E-5_DP*MAX(1.0_DP,ABS(fd),ABS(dJ))))
    maxerr=MAX(maxerr,err)
  END DO
  WRITE(*,'(A,ES12.4)') 'Maximum scaled boundary Jacobian discrepancy: ',maxerr
  CALL require(maxerr<1.0_DP,'analytic boundary Jacobian')

  ! At zero gas saturation, injection is legal even though stored gas
  ! vanishes; an imposed gas extraction is not. No silent rate clipping.
  feedX=x(:neq)
  feedX(nc+3)=0.0_DP
  CALL EvaluateCellChemistry(a,feedX,c,ierr)
  CALL require(ierr==CellChemistryOK,'single liquid trial')
  condition%GasRate=5.0E-5_DP
  condition%GasFeed=gasFeed
  CALL EvaluateMultiphaseBoundary(condition,c,.TRUE.,rate,power,dRate,dPower,ierr)
  CALL require(ierr==BoundaryOK,'gas injection into saturated liquid')
  CALL require(ALL(dRate==0.0_DP) .AND. ALL(dPower==0.0_DP),'fixed inlet has zero derivatives')
  CALL require(ALL(rate==condition%GasRate*gasFeed%Component),'gas inflow remains nonzero')
  condition%GasRate=-5.0E-5_DP
  CALL EvaluateMultiphaseBoundary(condition,c,.TRUE.,rate,power,dRate,dPower,ierr)
  CALL require(ierr==BoundaryUnavailablePhase,'reject extraction of absent gas')
  condition=PrescribedMultiphaseBoundary()
  condition%LiquidRate=1.0E-5_DP
  CALL EvaluateMultiphaseBoundary(condition,c,.TRUE.,rate,power,dRate,dPower,ierr)
  CALL require(ierr==BoundaryInvalidInput,'reject missing liquid feed')
  condition=PrescribedMultiphaseBoundary()
  condition%FixedTemperature=.TRUE.
  condition%TemperatureK=350.0_DP
  condition%AreaOverDistance=1.0_DP
  condition%HeatPower=1.0_DP
  CALL EvaluateMultiphaseBoundary(condition,c,.TRUE.,rate,power,dRate,dPower,ierr)
  CALL require(ierr==BoundaryInvalidInput,'reject duplicate conductive controls')
  condition%HeatPower=0.0_DP
  CALL EvaluateMultiphaseBoundary(condition,c,.TRUE.,rate,power,dRate,dPower,ierr)
  CALL require(ierr==BoundaryOK .AND. ALL(rate==0.0_DP) .AND. power>0.0_DP,'temperature-only wall')

  ! Error must propagate through sparse assembly and leave old inventory unchanged.
  g%Cell(1)%Boundary(1)%LiquidFeed%Ready=.FALSE.
  CALL AssembleMultiphase(g,graph,old,x,dtSec,.TRUE.,rp,ierr)
  CALL require(ierr/=AssemblyOK .AND. .NOT.rp%Ready,'invalid boundary rejected by assembly')
  CALL require(rp%FailedCell==1 .AND. rp%FailedBoundary==1,'failed boundary diagnostic')
  CALL require(ALL(old%Mobile==backup%Mobile) .AND. ALL(old%Energy==backup%Energy),'accepted inventory preserved')

  PRINT *, 'PASS: phase-rate inflow/outflow, gas feed EOS, energy boundaries, sparse Jacobian and rejection.'
CONTAINS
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
  SUBROUTINE assemble(grid,v,wantJac,result)
    TYPE(MultiphaseGrid), INTENT(IN) :: grid
    REAL(DP), INTENT(IN) :: v(:)
    LOGICAL, INTENT(IN) :: wantJac
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: result
    INTEGER(I4B) :: status
    CALL AssembleMultiphase(grid,graph,old,v,dtSec,wantJac,result,status)
    IF(status/=AssemblyOK) WRITE(*,*) result%FailedKernel,result%FailedCell,result%FailedFace,result%FailedBoundary,result%KernelError
    CALL require(status==AssemblyOK .AND. result%Ready,'boundary assembly')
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
END PROGRAM TestMultiphaseBoundaryConditions
