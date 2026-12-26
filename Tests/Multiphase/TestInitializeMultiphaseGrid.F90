PROGRAM TestInitializeMultiphaseGrid
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry, ONLY: CellChemistryData
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: FaceTransmissibility,ComputeFaceTransmissibility,MultiphaseFluxOK
  USE InitializeMultiphaseChemistry, ONLY: InitialChemistryOptions
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseLegacyInput
  USE InitializeMultiphaseGrid
  USE MultiphaseAssembly
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,nco=2,iw=2
  CHARACTER(16), PARAMETER :: gasNames(ng)=[CHARACTER(16)::'CO2(g)','H2O(g)','O2(g)']
  TYPE(CellChemistryData) :: a,materials(2)
  TYPE(LegacyConditionTable) :: table
  TYPE(LegacyMineralEquilibria) :: minerals
  TYPE(LegacyInputDiagnostic) :: ld
  TYPE(InitialChemistryOptions) :: options
  TYPE(LegacyGridBoundary) :: boundaries(2),duplicate(2)
  TYPE(LegacyGridDiagnostic) :: gd
  TYPE(MultiphaseGrid) :: g
  TYPE(MultiphaseInitialState) :: initial
  TYPE(MultiphaseAssemblyResult) :: r
  TYPE(FaceTransmissibility) :: trans
  REAL(DP) :: dx(2),dy(2),dz(2,2,2),por(2,2,2),kx(2,2,2),ky(2,2,2),kz(2,2,2)
  REAL(DP) :: p(2,2,2),sw(2,2,2),tc(2,2,2),gravity(3),guess(nc,nco),ctot(nc,nco)
  REAL(DP) :: oldX(neq*8),err,net(nc),netEnergy,sumMass(nc),sumEnergy,scale
  INTEGER(I4B) :: jinit(2,2,2),mat(2,2,2),itype(nc,nco),ierr
  INTEGER :: i,j,k,id,f,off,axis,delta,q(3),qr(3),l,rr
  REAL(DP) :: widths(3),rightWidths(3),expectedArea,expectedKLeft,expectedKRight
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
  boundaries(1)=LegacyGridBoundary([1_I4B,1_I4B,1_I4B],-1_I4B,2_I4B, &
       2.5E5_DP,1.0_DP,50.0_DP,1.0E-13_DP)
  boundaries(2)=LegacyGridBoundary([2_I4B,2_I4B,2_I4B],3_I4B,1_I4B, &
       1.8E5_DP,1.0_DP,55.0_DP,-1.0_DP)

  CALL map(boundaries)
  CALL require(ierr==LegacyGridOK .AND. initial%Ready,'initialize full grid')
  CALL require(initial%Graph%Ready .AND. initial%Old%Ready,'accepted sparse state')
  CALL require(SIZE(g%Cell)==8 .AND. SIZE(g%Face)==14 .AND. SIZE(g%Reservoir)==2,'grid dimensions')
  CALL require(initial%Graph%nBlock==32 .AND. initial%Graph%nFace==14,'CSR topology')
  DO k=1,2
    DO j=1,2
      DO i=1,2
        id=i+2*(j-1)+4*(k-1)
        off=(id-1)*neq
        CALL close(g%Cell(id)%Volume,dx(i)*dy(j)*dz(i,j,k),'cell volume')
        CALL close(g%Cell(id)%Chemistry%Porosity,por(i,j,k),'spatial porosity')
        CALL close(g%Cell(id)%Chemistry%Capillary%AlphaPerPa,materials(j)%Capillary%AlphaPerPa,'material mapping')
        CALL close(initial%X(off+iw),p(i,j,k)+1.0E5_DP,'gauge to absolute pressure')
        CALL close(initial%X(off+neq),tc(i,j,k)+273.15_DP,'temperature conversion')
        CALL close(initial%X(off+initial%Graph%Layout%Isothermal%GasSaturation),0.0_DP,'zero gas saturation')
        CALL close(initial%X(off+3),LOG(guess(3,i)),'condition mapping')
        CALL require(SIZE(g%Cell(id)%Minerals%Mineral)==0 .AND. SIZE(g%Cell(id)%Aqueous)==0,'no kinetics')
      END DO
    END DO
  END DO
  CALL close(SUM(g%Cell%Volume),SUM(dx)*SUM(dy)*1.1_DP,'domain volume')

  DO f=1,12
    l=g%Face(f)%Left
    rr=g%Face(f)%Right
    CALL require(rr>l .AND. g%Face(f)%Reservoir==0,'positive-axis internal connectivity')
    delta=rr-l
    SELECT CASE(delta)
    CASE(1)
      axis=1
    CASE(2)
      axis=2
    CASE(4)
      axis=3
    CASE DEFAULT
      ERROR STOP 'wrong cell neighbor'
    END SELECT
    CALL coordinates(l,q)
    CALL coordinates(rr,qr)
    CALL require(qr(axis)==q(axis)+1 .AND. SUM(ABS(qr-q))==1,'no wrapping of faces')
    widths=[dx(q(1)),dy(q(2)),dz(q(1),q(2),q(3))]
    rightWidths=[dx(qr(1)),dy(qr(2)),dz(qr(1),qr(2),qr(3))]
    expectedArea=PRODUCT(PACK(widths,[axis/=1,axis/=2,axis/=3]))
    SELECT CASE(axis)
    CASE(1)
      expectedKLeft=kx(q(1),q(2),q(3))
      expectedKRight=kx(qr(1),qr(2),qr(3))
    CASE(2)
      expectedKLeft=ky(q(1),q(2),q(3))
      expectedKRight=ky(qr(1),qr(2),qr(3))
    CASE(3)
      expectedKLeft=kz(q(1),q(2),q(3))
      expectedKRight=kz(qr(1),qr(2),qr(3))
    END SELECT
    ASSOCIATE(face=>g%Face(f))
      CALL close(face%Geometry%Area,expectedArea,'transverse area')
      CALL close(face%Geometry%LeftDistance,0.5_DP*widths(axis),'left half-cell')
      CALL close(face%Geometry%RightDistance,0.5_DP*rightWidths(axis),'right half-cell')
      CALL close(face%Geometry%GravityNormal,gravity(axis),'signed gravity')
      CALL require(face%NormalKLeft==expectedKLeft .AND. face%NormalKRight==expectedKRight,'directional raw K')
      CALL ComputeFaceTransmissibility(face%Geometry,face%NormalKLeft,face%NormalKRight,trans,ierr)
      CALL require(ierr==MultiphaseFluxOK,'face transmissibility')
      IF (MIN(expectedKLeft,expectedKRight)==0.0_DP) THEN
        CALL require(.NOT.trans%IsOpen .AND. trans%PerArea==0.0_DP,'impermeable Darcy face retained')
      ELSE
        CALL require(trans%IsOpen,'open Darcy face')
        CALL require(ABS(trans%PerArea/(1.0_DP/(0.5_DP*widths(axis)/expectedKLeft+ &
             0.5_DP*rightWidths(axis)/expectedKRight))-1.0_DP)<1.0E-12_DP,'series resistance')
      END IF
    END ASSOCIATE
  END DO
  CALL require(g%Face(13)%Left==1 .AND. g%Face(13)%Right==0 .AND. g%Face(13)%Reservoir==1,'lower x boundary')
  CALL close(g%Face(13)%Geometry%GravityNormal,-gravity(1),'lower outward gravity')
  CALL close(g%Face(13)%Geometry%Area,dy(1)*dz(1,1,1),'lower x area')
  CALL require(g%Face(13)%NormalKLeft==1.0E-13_DP,'explicit boundary K')
  CALL require(g%Face(14)%Left==8 .AND. g%Face(14)%Right==0 .AND. g%Face(14)%Reservoir==2,'upper z boundary')
  CALL close(g%Face(14)%Geometry%GravityNormal,gravity(3),'upper outward gravity')
  CALL close(g%Face(14)%Geometry%Area,dx(2)*dy(2),'upper z area')
  CALL require(g%Face(13)%Geometry%RightDistance==0.0_DP .AND. g%Face(14)%Geometry%RightDistance==0.0_DP,'boundary state on face')
  CALL require(g%Face(14)%NormalKLeft==kz(2,2,2),'inherited boundary K')
  CALL close(g%Reservoir(1)%X(iw),3.5E5_DP,'reservoir absolute pressure')
  CALL close(g%Reservoir(2)%X(neq),328.15_DP,'reservoir Kelvin')

  CALL conservation(.TRUE.)
  ! Even an impermeable internal face conducts heat. This face is 1->2,
  ! with different cell temperatures and zero K on the left.
  CALL require(ABS(r%FaceEnergy(1))>1.0E-10_DP,'impermeable face still conducts heat')
  WRITE(*,'(A,ES12.4)') 'Boundary mass/energy scaled conservation error: ',err

  CALL map(boundaries(:0))
  CALL require(ierr==LegacyGridOK,'initialize closed grid')
  CALL require(SIZE(g%Face)==12 .AND. SIZE(g%Reservoir)==0,'sealed exterior')
  CALL conservation(.FALSE.)
  WRITE(*,'(A,ES12.4)') 'Closed grid mass/energy scaled conservation error: ',err

  ! Invalid mapping must leave accepted state and grid unchanged.
  oldX=initial%X
  dz(2,2,1)=0.25_DP
  CALL map(boundaries)
  CALL require(ierr==LegacyGridUnsupported,'reject nonconforming layers')
  dz(:,:,1)=0.2_DP
  duplicate(1)=boundaries(1)
  duplicate(2)=boundaries(1)
  CALL map(duplicate)
  CALL require(ierr==LegacyGridInvalid .AND. gd%BoundaryIndex==2,'reject duplicate exterior face')
  mat(2,2,2)=3
  CALL map(boundaries)
  CALL require(ierr==LegacyGridInvalid,'reject missing material')
  mat(2,2,2)=2
  p(1,1,1)=-2.0E5_DP
  CALL map(boundaries)
  CALL require(ierr==LegacyGridSeedFailure,'reject nonpositive absolute pressure')
  p(1,1,1)=2.05E5_DP
  CALL map(boundaries,nonreacting=.FALSE.)
  CALL require(ierr==LegacyGridUnsupported,'never silently drop reactions')
  CALL map(boundaries,unsupported=.TRUE.)
  CALL require(ierr==LegacyGridUnsupported,'reject unsupported topology')
  CALL require(initial%Ready .AND. ALL(initial%X==oldX) .AND. SIZE(g%Face)==12,'transactional rollback')
  WRITE(*,'(A)') 'PASS: Cartesian geometry, material and condition mapping, pressure datum, boundary fluxes, conservation and rollback.'

CONTAINS

  SUBROUTINE map(b,nonreacting,unsupported)
    TYPE(LegacyGridBoundary), INTENT(IN) :: b(:)
    LOGICAL, OPTIONAL, INTENT(IN) :: nonreacting,unsupported
    LOGICAL :: nr,ut
    nr=.TRUE.
    ut=.FALSE.
    IF (PRESENT(nonreacting)) nr=nonreacting
    IF (PRESENT(unsupported)) ut=unsupported
    CALL InitializeLegacyCartesianGrid(dx,dy,dz,jinit,por,kx,ky,kz,p,sw,tc,gravity,GridPressureGaugePa, &
         1.0E5_DP,materials,mat,table,gasNames,minerals,b,nr,ut,options,g,initial,gd,ierr)
    IF (ierr/=LegacyGridOK) WRITE(*,*) 'Grid diagnostic: ',ierr,TRIM(gd%FailedStage),gd%CellXYZ,gd%BoundaryIndex, &
         gd%KernelError,TRIM(gd%Input%FailedStage),TRIM(gd%Initialization%FailedStage), &
         TRIM(gd%Initialization%Chemistry%FailedStage)
  END SUBROUTINE

  SUBROUTINE conservation(openBoundary)
    LOGICAL, INTENT(IN) :: openBoundary
    CALL AssembleMultiphase(g,initial%Graph,initial%Old,initial%X,1.0_DP,.TRUE.,r,ierr)
    IF (ierr/=AssemblyOK) WRITE(*,*) 'Assembly diagnostic: ',ierr,TRIM(r%FailedKernel),r%KernelError,r%FailedCell,r%FailedFace
    CALL require(ierr==AssemblyOK .AND. r%Ready .AND. r%HasJacobian,'assemble initialized grid')
    sumMass=0.0_DP
    sumEnergy=0.0_DP
    DO id=1,8
      off=(id-1)*neq
      sumMass=sumMass+r%Residual(off+1:off+nc)
      sumEnergy=sumEnergy+r%Residual(off+neq)
    END DO
    net=0.0_DP
    netEnergy=0.0_DP
    IF (openBoundary) THEN
      net=SUM(r%FaceComponent(:,13:14),DIM=2)
      netEnergy=SUM(r%FaceEnergy(13:14))
    END IF
    scale=MAX(1.0_DP,SUM(ABS(r%FaceComponent)))
    err=MAX(MAXVAL(ABS(sumMass-net))/scale,ABS(sumEnergy-netEnergy)/MAX(1.0_DP,SUM(ABS(r%FaceEnergy))))
    CALL require(err<1.0E-10_DP,'global residual equals outward boundary rates')
  END SUBROUTINE

  PURE SUBROUTINE coordinates(c,q)
    INTEGER, INTENT(IN) :: c
    INTEGER, INTENT(OUT) :: q(3)
    q=[MOD(c-1,2)+1,MOD((c-1)/2,2)+1,(c-1)/4+1]
  END SUBROUTINE

  SUBROUTINE require(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',message
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE close(value,expected,message)
    REAL(DP), INTENT(IN) :: value,expected
    CHARACTER(*), INTENT(IN) :: message
    IF (ABS(value-expected)>1.0E-9_DP*MAX(1.0_DP,ABS(expected))) THEN
      WRITE(*,*) 'Values: ',value,expected
      CALL require(.FALSE.,message)
    END IF
  END SUBROUTINE
END PROGRAM TestInitializeMultiphaseGrid
