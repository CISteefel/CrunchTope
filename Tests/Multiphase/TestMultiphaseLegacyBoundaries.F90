PROGRAM TestMultiphaseLegacyBoundaries
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData,CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE InitializeMultiphaseChemistry, ONLY: InitialChemistryOptions
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseLegacyInput
  USE InitializeMultiphaseGrid
  USE MultiphaseBoundaryConditions
  USE MultiphaseLegacyBoundaries
  USE MultiphaseAssembly
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,nco=2,iw=2
  CHARACTER(16), PARAMETER :: gasNames(ng)=[CHARACTER(16)::'CO2(g)','H2O(g)','O2(g)']
  REAL(DP), PARAMETER :: secyr=31536000.0_DP
  TYPE(CellChemistryData) :: a,materials(2)
  TYPE(CellChemistryResult) :: c
  TYPE(LegacyConditionTable) :: table
  TYPE(LegacyMineralEquilibria) :: minerals
  TYPE(LegacyInputDiagnostic) :: ld
  TYPE(InitialChemistryOptions) :: options
  TYPE(LegacyGridBoundary), ALLOCATABLE :: boundaries(:)
  TYPE(LegacyChemicalFace), ALLOCATABLE :: conventional(:),faces(:)
  TYPE(LegacyFaceControl), ALLOCATABLE :: controls(:)
  TYPE(LegacyBoundaryDiagnostic) :: bd
  TYPE(LegacyGridDiagnostic) :: gd
  TYPE(MultiphaseGrid) :: g
  TYPE(MultiphaseInitialState) :: initial
  TYPE(MultiphaseAssemblyResult) :: r,r0
  TYPE(PhaseBoundaryFeed) :: liquid(nco),gas(nco)
  REAL(DP) :: dx(2),dy(2),dz(2,2,2),por(2,2,2),kx(2,2,2),ky(2,2,2),kz(2,2,2)
  REAL(DP) :: p(2,2,2),sw(2,2,2),tc(2,2,2),gravity(3),guess(nc,nco),ctot(nc,nco)
  INTEGER(I4B) :: jinit(2,2,2),mat(2,2,2),itype(nc,nco),ierr
  INTEGER(I4B) :: ghosts(0:3,0:3,0:3),zones(0:3,0:3,0:3),jc(6),ghost(3),n(3)
  INTEGER(I4B) :: activePressure(0:3,0:3,0:3)
  REAL(DP) :: ghostPressure(0:3,0:3,0:3)
  INTEGER(I4B) :: npump(2,2,2),intbnd(2,2,2,2),intbndgas(5,2,2,2)
  REAL(DP) :: qg(2,2,2,2),gaspump(5,2,2,2),expected(nc),power
  INTEGER :: i,j,k,b,id,axis
  CHARACTER(16) :: ncon(nc,nco)
  ! Manufactured database and reference coefficients; only for testing.
  ! Components H+, H2O, CO2(aq), O2(aq); secondary HCO3-, CO3--.
  ! Gas species CO2, H2O vapor, trace O2. Water slot intentionally not 1.
  a%WaterIndex=iw
  a%ActivityModel=ActivityHelgeson
  a%UseEquilibriumFit=.FALSE.
  a%UseDHFit=.FALSE.
  a%AqStoich=TRANSPOSE(RESHAPE([-1.0_DP,1.0_DP,1.0_DP,0.0_DP, &
                               -2.0_DP,1.0_DP,1.0_DP,0.0_DP],[nc,ns]))
  a%GasStoich=TRANSPOSE(RESHAPE([0.0_DP,0.0_DP,1.0_DP,0.0_DP, &
                                0.0_DP,1.0_DP,0.0_DP,0.0_DP, &
                                0.0_DP,0.0_DP,0.0_DP,1.0_DP],[nc,ng]))
  a%AqLog10K=[4.5_DP,8.0_DP]
  a%GasLog10K=[-1.3_DP,0.5_DP,0.5_DP]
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




  ! Fixed free-species initial conditions, water solvent marker. Both
  ! remain single-liquid phase at the selected absolute pressures.
  guess(:,1)=EXP([-6.0_DP,LOG(55.50843506_DP),-3.0_DP,-5.0_DP])
  guess(:,2)=EXP([-6.2_DP,LOG(55.50843506_DP),-3.2_DP,-5.2_DP])
  ctot=0.0_DP
  ctot(iw,:)=55.50843506_DP
  DO k=1,nco
    itype(:,k)=[LegacyFreeSpecies,LegacyTotal,LegacyFreeSpecies,LegacyFreeSpecies]
  END DO
  ncon=''
  CALL CaptureLegacyConditions(guess,ctot,itype,ncon,.FALSE.,table,ld,ierr)
  CALL require(ierr==LegacyInputOK,'capture original conditions')

  materials(1)=a
  materials(2)=a
  materials(2)%Capillary%AlphaPerPa=2.0E-4_DP
  dx=[0.4_DP,1.2_DP]
  dy=[0.7_DP,1.1_DP]
  dz(:,:,1)=0.2_DP
  dz(:,:,2)=0.9_DP
  gravity=[0.2_DP,-0.1_DP,9.80665_DP]
  sw=1.0_DP
  DO k=1,2
    DO j=1,2
      DO i=1,2
        id=i+2*(j-1)+4*(k-1)
        jinit(i,j,k)=i
        mat(i,j,k)=j
        por(i,j,k)=0.2_DP+0.01_DP*id
        kx(i,j,k)=1.0E-13_DP*id
        ky(i,j,k)=2.0E-13_DP*id
        kz(i,j,k)=3.0E-13_DP*id
        p(i,j,k)=2.0E5_DP+5000.0_DP*id
        tc(i,j,k)=45.0_DP+id
      END DO
    END DO
  END DO
  kx(1,1,1)=0.0_DP

  ! First capture the six-face conventional reader's data.
  n=[2,2,2]
  ghosts=0
  ghosts(1:2,1:2,1:2)=jinit
  ghosts(0,1:2,1:2)=2
  ghosts(3,1:2,1:2)=1
  ghosts(1:2,0,1:2)=1
  ghosts(1:2,3,1:2)=2
  ghosts(1:2,1:2,0)=1
  ghosts(1:2,1:2,3)=2
  jc=[1,2,2,2,2,2]
  zones=0
  CALL CaptureLegacyExteriorFaces(n,nco,ghosts,jc,.FALSE.,zones,conventional,bd,ierr)
  CALL require(ierr==LegacyBoundaryOK .AND. SIZE(conventional)==24,'whole-face mapping')
  CALL require(COUNT(conventional%Side==-1)==4,'x begin four faces')
  CALL require(ALL(conventional(:4)%Condition==2),'x begin condition label')
  CALL require(ALL(conventional(:4)%ChemicalCode==LegacyChemicalDirichlet),'x begin chemical codes')

  ! Zone mapping preserves per-face labels, and ignores conventional jc.
  DO b=1,SIZE(conventional)
    ghost=conventional(b)%CellXYZ
    axis=ABS(conventional(b)%Side)
    IF (conventional(b)%Side<0) THEN
      ghost(axis)=0
    ELSE
      ghost(axis)=n(axis)+1
    END IF
    zones(ghost(1),ghost(2),ghost(3))=LegacyChemicalFlux
  END DO
  zones(0,1,1)=LegacyChemicalDirichlet
  zones(2,2,3)=LegacyChemicalDirichlet
  ghosts(2,2,3)=1
  CALL CaptureLegacyExteriorFaces(n,nco,ghosts,jc,.TRUE.,zones,faces,bd,ierr)
  CALL require(ierr==LegacyBoundaryOK .AND. SIZE(faces)==24,'zoned face mapping')
  CALL require(COUNT(faces%ChemicalCode==1)==2,'distinct chemical codes by zone')
  zones(0,0,1)=1
  CALL CaptureLegacyExteriorFaces(n,nco,ghosts,jc,.TRUE.,zones,faces,bd,ierr)
  CALL require(ierr==LegacyBoundaryUnsupported .AND. SIZE(faces)==24,'reject corner, preserve prior map')
  zones(0,0,1)=0
  zones(1,1,1)=1
  CALL CaptureLegacyExteriorFaces(n,nco,ghosts,jc,.TRUE.,zones,faces,bd,ierr)
  CALL require(ierr==LegacyBoundaryUnsupported,'reject internal Dirichlet zone')
  zones(1,1,1)=0
  ! Unassigned, active-axis chemical face should not silently disappear.
  zones(3,1,1)=0
  CALL CaptureLegacyExteriorFaces(n,nco,ghosts,jc,.TRUE.,zones,faces,bd,ierr)
  CALL require(ierr==LegacyBoundaryInvalid,'reject missing exterior zone')
  zones(3,1,1)=2

  ALLOCATE(controls(SIZE(faces)))
  CALL BuildLegacyReservoirBoundaries(faces,controls,boundaries,bd,ierr)
  CALL require(ierr==LegacyBoundaryUnsupported,'no inferred hydraulic control')
  activePressure=1
  activePressure(0,1,1)=0
  activePressure(2,2,3)=0
  ghostPressure=0.0_DP
  ghostPressure(0,1,1)=2.5_DP
  ghostPressure(2,2,3)=1.8_DP
  CALL BuildLegacyDarcyControls(n,faces,activePressure,ghostPressure,1.0E5_DP, &
       [1.0_DP,1.0_DP],[55.0_DP,50.0_DP],.FALSE.,controls,bd,ierr)
  CALL require(ierr==LegacyBoundaryUnsupported,'unconfirmed sealed condition')
  activePressure(1,1,1)=0
  CALL BuildLegacyDarcyControls(n,faces,activePressure,ghostPressure,1.0E5_DP, &
       [1.0_DP,1.0_DP],[55.0_DP,50.0_DP],.TRUE.,controls,bd,ierr)
  CALL require(ierr==LegacyBoundaryUnsupported,'fixed internal pressure unsupported')
  activePressure(1,1,1)=1
  CALL BuildLegacyDarcyControls(n,faces,activePressure,ghostPressure,1.0E5_DP, &
       [1.0_DP,1.0_DP],[55.0_DP,50.0_DP],.TRUE.,controls,bd,ierr)
  CALL require(ierr==LegacyBoundaryOK,'mapped Darcy pressure arrays')
  controls(1)%NormalPermeability=1.0E-13_DP ! same explicit boundary K as previous fixture
  CALL BuildLegacyReservoirBoundaries(faces,controls,boundaries,bd,ierr)
  CALL require(ierr==LegacyBoundaryOK .AND. SIZE(boundaries)==2,'explicit pressure/closed conversion')
  CALL require(ALL(boundaries(1)%CellXYZ==[1,1,1]) .AND. boundaries(1)%Side==-1,'west reservoir')
  CALL require(ALL(boundaries(2)%CellXYZ==[2,2,2]) .AND. boundaries(2)%Side==3,'top reservoir')
  faces(2)%ChemicalCode=LegacyChemicalThird
  CALL BuildLegacyReservoirBoundaries(faces,controls,boundaries,bd,ierr)
  CALL require(ierr==LegacyBoundaryUnsupported .AND. SIZE(boundaries)==2,'third type not silently mapped')
  faces(2)%ChemicalCode=LegacyChemicalFlux

  CALL InitializeLegacyCartesianGrid(dx,dy,dz,jinit,por,kx,ky,kz,p,sw,tc,gravity,GridPressureGaugePa, &
         1.0E5_DP,materials,mat,table,gasNames,minerals,boundaries,.TRUE.,.FALSE.,options,g,initial,gd,ierr)
  IF (ierr/=LegacyGridOK) WRITE(*,*) gd%FailedStage,gd%CellXYZ,gd%BoundaryIndex
  CALL require(ierr==LegacyGridOK .AND. initial%Ready,'initialize mapped grid')
  CALL close(g%Reservoir(1)%X(iw),3.5E5_DP,'explicit gauge conversion exactly once')
  CALL require(SIZE(g%Reservoir)==2 .AND. SIZE(g%Face)==14,'only two reservoir faces')

  ! Build feed using the legacy condition constraints, explicit supply P
  ! and T. Gas composition supplied directly, not inferred from spgas.
  CALL BuildLegacyLiquidFeed(table,2_I4B,a,gasNames,minerals,4.0E5_DP,60.0_DP,options,liquid(2),bd,ierr)
  IF (ierr/=LegacyBoundaryOK) WRITE(*,*) bd%FailedStage,bd%KernelError,bd%Initialization%FailedStage
  CALL require(ierr==LegacyBoundaryOK .AND. liquid(2)%Ready,'liquid feed speciation')
  CALL require(liquid(2)%Component(iw)>1.0E4_DP,'water component retained')
  CALL BuildGasBoundaryFeed(a,4.0E5_DP,360.0_DP,[0.8_DP,0.0_DP,0.2_DP],gas(1),ierr)
  CALL require(ierr==BoundaryOK,'explicit gas mixture feed')
  ! Extraction condition 1 intentionally has no initialized liquid feed.
  ALLOCATE(g%Cell(1)%Boundary(1))
  g%Cell(1)%Boundary(1)%HeatPower=7.0_DP
  CALL assemble(r0)
  npump=0
  qg=0.0_DP
  intbnd=0
  gaspump=0.0_DP
  intbndgas=0
  npump(1,1,1)=2
  qg(:,1,1,1)=[2.0E-6_DP,-1.0E-6_DP]*secyr
  intbnd(:,1,1,1)=[2,1]
  gaspump(1,2,2,2)=3.0E-5_DP*secyr
  intbndgas(1,2,2,2)=1

  CALL append(.FALSE.,1_I4B)
  CALL require(ierr==LegacyBoundaryUnsupported .AND. SIZE(g%Cell(1)%Boundary)==1,'unconfirmed gas rate convention')
  CALL append(.TRUE.,2_I4B)
  CALL require(ierr==LegacyBoundaryUnsupported,'duplicate overwritten gas-pump records')
  intbndgas(1,2,2,2)=2
  CALL append(.TRUE.,1_I4B)
  CALL require(ierr/=LegacyBoundaryOK .AND. SIZE(g%Cell(1)%Boundary)==1,'failed late feed rolls back earlier cell')
  CALL require(.NOT.ALLOCATED(g%Cell(8)%Boundary),'no partial boundary installation')
  intbndgas(1,2,2,2)=1
  CALL append(.TRUE.,1_I4B)
  CALL require(ierr==LegacyBoundaryOK,'map legacy pump arrays')
  CALL require(SIZE(g%Cell(1)%Boundary)==3 .AND. SIZE(g%Cell(8)%Boundary)==1,'preserve multiple wells and wall')
  CALL close(g%Cell(1)%Boundary(2)%LiquidRate,2.0E-6_DP,'m3/year to m3/s injection')
  CALL close(g%Cell(1)%Boundary(3)%LiquidRate,-1.0E-6_DP,'extraction sign')
  CALL close(g%Cell(8)%Boundary(1)%GasRate,3.0E-5_DP,'gas rate conversion')

  CALL assemble(r)
  CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,initial%X(:neq),c,ierr)
  CALL require(ierr==CellChemistryOK,'current extraction donor')
  expected=2.0E-6_DP*liquid(2)%Component-1.0E-6_DP*c%Flow%LiquidComponent
  power=2.0E-6_DP*liquid(2)%EnthalpyDensity-1.0E-6_DP*c%Energy%Liquid%EnthalpyDensity
  CALL require(MAXVAL(ABS(r%BoundaryComponent(:,1)-expected))<1.0E-11_DP,'actual liquid component rate')
  CALL close(r%BoundaryPower(1)-r0%BoundaryPower(1),power,'actual liquid enthalpy rate')
  CALL require(MAXVAL(ABS(r%BoundaryComponent(:,8)-3.0E-5_DP*gas(1)%Component))<1.0E-11_DP,'actual gas component rate')
  CALL require(MAXVAL(ABS(r%Residual(:nc)-r0%Residual(:nc)+expected))<1.0E-10_DP,'integrated source residual')
  CALL close(r%Residual(neq)-r0%Residual(neq),-power,'energy residual')
  ! No pump input is valid even when qg and gaspump were never allocated.
  npump=0
  CALL AppendLegacyPumpBoundaries(g,npump,secyr,liquid,gas,.FALSE.,0_I4B,bd,ierr)
  CALL require(ierr==LegacyBoundaryOK .AND. SIZE(g%Cell(1)%Boundary)==3,'absent optional pump arrays')

  PRINT *, 'PASS: legacy exterior labels, explicit reservoir controls, pump conversions, feed speciation and rollback.'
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
    CALL require(ABS(actual-expected)<=1.0E-10_DP*MAX(1.0_DP,ABS(actual),ABS(expected)),label)
  END SUBROUTINE
  SUBROUTINE append(confirm,nrecords)
    LOGICAL, INTENT(IN) :: confirm
    INTEGER(I4B), INTENT(IN) :: nrecords
    CALL AppendLegacyPumpBoundaries(g,npump,secyr,liquid,gas,confirm,nrecords,bd,ierr,qg,intbnd,gaspump,intbndgas)
  END SUBROUTINE
  SUBROUTINE assemble(result)
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: result
    CALL AssembleMultiphase(g,initial%Graph,initial%Old,initial%X,10.0_DP,.TRUE.,result,ierr)
    IF (ierr/=AssemblyOK) WRITE(*,*) result%FailedKernel,result%FailedCell,result%FailedBoundary,result%KernelError
    CALL require(ierr==AssemblyOK .AND. result%Ready,'assembly with mapped boundaries')
  END SUBROUTINE
END PROGRAM TestMultiphaseLegacyBoundaries
