#include <petsc/finclude/petscksp.h>
PROGRAM TestAssembleMulticomponent
  USE petscksp
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly
  USE MulticomponentDiffusion
  USE MultiphaseDiffusion, ONLY: BulkDiffusionProperties,DiffusionFaceConductance, &
       EvaluateMillingtonQuirk,ComputeDiffusionConductance,MultiphaseDiffusionOK
  USE MultiphaseGridSolver
  USE MultiphasePETSc
  USE SolveMultiphase
  USE MultiphaseCellChemistry
  USE MultiphaseCellReactions, ONLY: CellMineralInventory
  USE MultiphaseAqueousKinetics, ONLY: AqueousRatePower3,AqueousRateBiomass
  USE MultiphaseThermochemistry, ONLY: ActivityHelgeson
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE MultiphaseThermalJacobian, ONLY: InitializeThermalNewtonControls
  IMPLICIT NONE
  INTEGER, PARAMETER :: nc=4,ns=2,ng=3,neq=nc+4,iw=2,ncell=3,nd=ncell*neq
  REAL(DP), PARAMETER :: dtSec=12.0_DP,h=1.0E-4_DP
  REAL(DP), PARAMETER :: fdScale(neq)=[0.2_DP,1.0E5_DP,0.2_DP,0.5_DP,0.3_DP,0.1_DP,0.05_DP,15.0_DP]
  TYPE(CellChemistryData) :: a
  TYPE(CellChemistryResult) :: c
  TYPE(MultiphaseGrid) :: g
  TYPE(MultiphaseAssemblyGraph) :: graph
  TYPE(MultiphaseAcceptedInventory) :: old,backup
  TYPE(MultiphaseAssemblyResult) :: r,rp,rm,r0,rlinear,final
  TYPE(MultiphasePETScContext) :: ctx
  TYPE(MultiphasePETScStatistics) :: ksp
  TYPE(MultiphaseNewtonOptions) :: options
  TYPE(MultiphaseGridSolveStatistics) :: stats
  REAL(DP) :: x(nd),xOld(nd),target(nd),step(nd),jac(nd,nd),fd(nd),jcol(nd),rowScale(nd),colScale(nd)
  REAL(DP) :: lower(nd),upper(nd),maxCorrection(nd),known(nd),solution(nd),dense(nd),saved(nd)
  REAL(DP) :: local(nc+1),sumR(nc+1),maxerr,err
  INTEGER :: i,j,k,o
  INTEGER(I4B) :: ierr
  PetscErrorCode :: petscstatus

  CALL PetscInitialize(petscstatus)
  CALL require(petscstatus==0,'PETSc initialize')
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
  ALLOCATE(g%Cell(ncell),g%Face(4),g%Reservoir(1))
  DO i=1,ncell
    o=(i-1)*neq
    g%Cell(i)%Chemistry=a
    g%Cell(i)%Volume=0.4_DP+0.15_DP*i
    g%Cell(i)%Chemistry%Porosity=0.20_DP+0.035_DP*i
    g%Cell(i)%Chemistry%NormalPermeability=1.0E-13_DP*i
    ALLOCATE(g%Cell(i)%ExternalComponent(nc))
    g%Cell(i)%ExternalComponent=[0.005_DP,0.02_DP,0.01_DP,0.0003_DP]*i
    g%Cell(i)%ExternalPower=3.0_DP*i
    IF(i==1) THEN
      ALLOCATE(g%Cell(i)%Minerals%Mineral(1),g%Cell(i)%Minerals%Mechanism(1), &
        g%Cell(i)%Minerals%Stoich(1,nc),g%Cell(i)%Minerals%Log10K(1),g%Cell(i)%Minerals%Fit(1,5))
    ELSE
      ALLOCATE(g%Cell(i)%Minerals%Mineral(0),g%Cell(i)%Minerals%Mechanism(0), &
        g%Cell(i)%Minerals%Stoich(0,nc),g%Cell(i)%Minerals%Log10K(0),g%Cell(i)%Minerals%Fit(0,5))
    END IF
    IF(i==2) THEN
      ALLOCATE(g%Cell(i)%Aqueous(1))
    ELSE
      ALLOCATE(g%Cell(i)%Aqueous(0))
    END IF
    target(o+1:o+neq)=[-6.0_DP+0.08_DP*(i-1),2.0E5_DP,-3.0_DP-0.1_DP*(i-1), &
         -10.0_DP+0.2_DP*(i-1),LOG(0.12_DP),LOG(0.96_DP),0.18_DP+0.02_DP*(i-1),333.15_DP-3.0_DP*(i-1)]
    CALL equilibrate(g%Cell(i)%Chemistry,target(o+1:o+neq))
  END DO
  CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,target(:neq),c,ierr)
  CALL require(ierr==CellChemistryOK,'mineral reference')
  ASSOCIATE(b=>g%Cell(1)%Minerals)
    b%Mineral(1)=CellMineralInventory(0.03_DP,3.0E-5_DP)
    b%Stoich(1,:)=[0.0_DP,2.0_DP,1.0_DP,0.0_DP]
    b%Log10K(1)=(DOT_PRODUCT(b%Stoich(1,:),c%LnPrimaryActivity)-0.5_DP)/LOG(10.0_DP)
    b%Fit=0.0_DP
    b%Mechanism(1)%MineralIndex=1
    b%Mechanism(1)%EquilibriumIndex=1
    b%Mechanism(1)%Law%Rate25=1.0E-4_DP
    b%Mechanism(1)%Law%ActivationKcalMol=10.0_DP
    b%Mechanism(1)%BaseArea=12.0_DP
    b%Mechanism(1)%WettingExponent=0.7_DP
    b%Mechanism(1)%DeltaHRef=-35000.0_DP
  END ASSOCIATE
  ASSOCIATE(b=>g%Cell(2)%Aqueous(1))
    b%RateType=AqueousRatePower3
    b%Stoich=[0.0_DP,-1.0_DP,1.0_DP,0.0_DP]
    ALLOCATE(b%Mechanism(1))
    b%Mechanism(1)%Rate25=2.0E-5_DP
    b%DeltaHRef=15000.0_DP
  END ASSOCIATE

  g%Reservoir(1)%Chemistry=a
  g%Reservoir(1)%X=target(2*neq+1:3*neq)
  g%Reservoir(1)%X(3)=g%Reservoir(1)%X(3)-0.15_DP
  g%Reservoir(1)%X(neq)=g%Reservoir(1)%X(neq)-4.0_DP
  CALL equilibrate(a,g%Reservoir(1)%X)
  g%Face(1)%Left=1
  g%Face(1)%Right=2
  g%Face(2)%Left=2
  g%Face(2)%Right=3
  g%Face(3)%Left=2
  g%Face(3)%Right=1 ! duplicate neighbor in the reverse orientation
  g%Face(4)%Left=3
  g%Face(4)%Right=0
  g%Face(4)%Reservoir=1
  DO i=1,4
    g%Face(i)%Geometry=DarcyFaceGeometry(0.2_DP+0.05_DP*i,0.35_DP,0.45_DP,0.0_DP)
  END DO
  g%Face(2)%Geometry%GravityNormal=-9.81_DP
  g%Face(3)%NormalKLeft=1.5E-13_DP
  g%Face(3)%NormalKRight=2.5E-13_DP
  ! Manufactured data for both species diffusion modes, NOT a database.
  ! Arrays follow primary components, then secondary species; gas order
  ! CO2, H2O vapor, O2. All units SI. Nonzero reference enthalpy contrasts
  ! exercise species-specific heat transport, including H2O in complexes.
  g%Diffusion%UseAqueous=.TRUE.
  g%Diffusion%UseGas=.TRUE.
  g%Diffusion%IncludeActivityGradient=.TRUE.
  g%Diffusion%AqueousD=[9.3E-9_DP,0.0_DP,1.9E-9_DP,2.0E-9_DP,1.18E-9_DP,0.92E-9_DP]
  g%Diffusion%AqueousHRef=[-4000.0_DP,0.0_DP,7000.0_DP,-1000.0_DP,15000.0_DP,25000.0_DP]
  g%Diffusion%AqueousCp=[10.0_DP,75.0_DP,40.0_DP,29.0_DP,60.0_DP,60.0_DP]
  g%Diffusion%AqueousActivationOverR=2200.0_DP
  g%Diffusion%AqueousFormationFactor=1.3_DP
  ALLOCATE(g%Diffusion%GasBinaryD(ng,ng))
  g%Diffusion%GasBinaryD=RESHAPE([0.0_DP,1.5E-5_DP,2.3E-5_DP, &
       1.5E-5_DP,0.0_DP,2.6E-5_DP,2.3E-5_DP,2.6E-5_DP,0.0_DP],[ng,ng])
  CALL verify_species_faces()
  ! Exercise species-wise hydrodynamic dispersion in global assembly.
  DO i=1,ncell
    g%Cell(i)%Chemistry%DispersionLiquid=1.0E-9_DP*i
  END DO

  CALL InitializeMultiphaseAssemblyGraph(g,graph,ierr)
  CALL require(ierr==AssemblyOK .AND. graph%Ready,'initialize sparse graph')
  CALL require(graph%nBlock==7,'unique cell stencil, including duplicate faces')
  CALL require(ALL(graph%RowPointer==[1,3,6,8]),'CSR row pointers')
  CALL require(ALL(graph%ColumnCell==[1,2,1,2,3,2,3]),'CSR sorted columns')

  xOld=target
  DO i=1,ncell
    o=(i-1)*neq
    xOld(o+3)=xOld(o+3)+0.04_DP
    xOld(o+neq)=xOld(o+neq)-2.0_DP
    CALL equilibrate(g%Cell(i)%Chemistry,xOld(o+1:o+neq))
  END DO
  CALL CaptureMultiphaseInventory(g,xOld,old,ierr)
  CALL require(ierr==AssemblyOK .AND. old%Ready,'capture old-time storage')
  backup=old
  x=target
  CALL assemble(x,.TRUE.,r)
  CALL assemble(x,.FALSE.,r0)
  CALL require(ALL(r%Residual==r0%Residual),'same residual with and without Jacobian')
  ! Old scalar molecular coefficients are ignored for enabled species
  ! paths. Changing them must not double-count any molecular diffusion.
  DO i=1,ncell
    g%Cell(i)%Chemistry%MolecularLiquid=100.0_DP*a%MolecularLiquid
    g%Cell(i)%Chemistry%MolecularGas=100.0_DP*a%MolecularGas
  END DO
  CALL assemble(x,.TRUE.,r0)
  CALL require(ALL(r%Residual==r0%Residual) .AND. ALL(r%Block==r0%Block),'no scalar diffusion double count')
  DO i=1,ncell
    g%Cell(i)%Chemistry%MolecularLiquid=a%MolecularLiquid
    g%Cell(i)%Chemistry%MolecularGas=a%MolecularGas
  END DO
  sumR=0.0_DP
  local=0.0_DP
  DO i=1,ncell
    o=(i-1)*neq
    sumR(:nc)=sumR(:nc)+r%Residual(o+1:o+nc)
    sumR(nc+1)=sumR(nc+1)+r%Residual(o+neq)
    local(:nc)=local(:nc)+g%Cell(i)%Volume*((r%Current%Mobile(:,i)-old%Mobile(:,i))/dtSec-r%Transfer(:,i)) &
        -g%Cell(i)%ExternalComponent
    local(nc+1)=local(nc+1)+g%Cell(i)%Volume*((r%Current%Energy(i)-old%Energy(i))/dtSec-r%ReactionHeat(i)) &
        -g%Cell(i)%ExternalPower
  END DO
  local(:nc)=local(:nc)+r%FaceComponent(:,4)
  local(nc+1)=local(nc+1)+r%FaceEnergy(4)
  CALL require(MAXVAL(ABS(sumR-local)/MAX(1.0_DP,ABS(local)))<1.0E-11_DP,'internal faces cancel globally')
  CALL require(ABS(r%Minerals(1)%VolumeFraction(1)-0.03_DP)>1.0E-10_DP,'mineral trial evolution')
  CALL require(ABS(r%Transfer(3,2))>1.0E-8_DP,'aqueous source installed')

  maxerr=0.0_DP
  DO j=1,nd
    k=1+MOD(j-1,neq)
    step=0.0_DP
    step(j)=fdScale(k)
    CALL ApplyMultiphaseJacobian(graph,r,step,jcol,ierr)
    CALL require(ierr==AssemblyOK,'sparse Jacobian action')
    jac(:,j)=jcol/fdScale(k)
    CALL assemble(x+h*step,.FALSE.,rp)
    CALL assemble(x-h*step,.FALSE.,rm)
    fd=(rp%Residual-rm%Residual)/(2.0_DP*h)
    err=MAXVAL(ABS(fd-jcol)/(1.5E-5_DP*MAX(1.0_DP,ABS(fd),ABS(jcol))))
    maxerr=MAX(maxerr,err)
    IF(err>1.0_DP) THEN
      WRITE(*,*) 'Column',j,' discrepancy',err
      WRITE(*,*) 'Analytical:',jcol
      WRITE(*,*) 'Finite difference:',fd
      ERROR STOP 3
    END IF
  END DO
  WRITE(*,'(A,ES12.4)') 'Maximum scaled global Jacobian discrepancy: ',maxerr

  CALL InitializeThermalNewtonControls(graph%Layout,[0.9_DP,0.9_DP,0.9_DP],1.0E6_DP,1000.0_DP, &
      15.0_DP,273.0_DP,1000.0_DP,30.0_DP,colScale,lower,upper,maxCorrection,ierr)
  CALL require(ierr==MultiphaseNewtonOK,'Newton controls')
  DO i=1,nd
    rowScale(i)=MAX(1.0E-12_DP,MAXVAL(ABS(jac(i,:)*colScale)))
    known(i)=0.02_DP*SIN(REAL(i,DP))
  END DO
  rlinear=r
  rlinear%Residual=-MATMUL(jac,colScale*known)
  CALL InitializeMultiphasePETSc(ctx,graph%Layout%nEquation,graph%RowPointer,graph%ColumnCell,ierr)
  CALL require(ierr==MultiphasePETScOK,'initialize PETSc')
  CALL SolveAssembledPETScStep(ctx,graph,rlinear,rowScale,colScale,solution,ksp,ierr)
  CALL require(ierr==MultiphasePETScOK,'assembled PETSc linear solve')
  CALL SolveDenseNewtonStep(jac,rlinear%Residual/rowScale,rowScale,colScale,dense,ierr)
  CALL require(ierr==DenseNewtonOK,'dense reference solve')
  CALL require(MAXVAL(ABS(solution-dense))<1.0E-6_DP,'PETSc versus dense reference')
  CALL require(MAXVAL(ABS(solution-known))<1.0E-6_DP,'recover manufactured Newton correction')
  WRITE(*,'(A,ES12.4)') 'PETSc/dense correction difference: ',MAXVAL(ABS(solution-dense))
  CALL DestroyMultiphasePETSc(ctx,ierr)
  CALL require(ierr==MultiphasePETScOK,'destroy PETSc context')

  ! Manufacture only the externally prescribed component and heat sources.
  ! The target must already satisfy the two chemical and phase closures.
  DO i=1,ncell
    o=(i-1)*neq
    CALL require(MAXVAL(ABS(r%Residual(o+nc+1:o+nc+3)))<1.0E-11_DP,'target closures')
    g%Cell(i)%ExternalComponent=g%Cell(i)%ExternalComponent+r%Residual(o+1:o+nc)
    g%Cell(i)%ExternalPower=g%Cell(i)%ExternalPower+r%Residual(o+neq)
  END DO
  CALL assemble(target,.FALSE.,r0)
  CALL require(MAXVAL(ABS(r0%Residual/rowScale))<1.0E-10_DP,'manufactured target residual')
  x=target
  DO i=1,ncell
    o=(i-1)*neq
    x(o+1)=x(o+1)+0.01_DP
    x(o+iw)=x(o+iw)*1.001_DP
    x(o+3)=x(o+3)-0.005_DP
    x(o+nc+1)=x(o+nc+1)+0.02_DP
    x(o+nc+2)=x(o+nc+2)-0.002_DP
    x(o+nc+3)=x(o+nc+3)+0.001_DP
    x(o+neq)=x(o+neq)+0.2_DP
  END DO
  saved=x
  options%ResidualTolerance=1.0E-9_DP
  CALL SolveMultiphaseGrid(g,graph,old,x,dtSec,rowScale,colScale,lower,upper,maxCorrection,options,final,stats,ierr)
  IF(ierr/=GridSolveOK) WRITE(*,*) 'Grid solve error',ierr,stats%LastAssemblyStatus,stats%LastPETScStatus,&
        stats%LastNewtonStatus,TRIM(stats%FailedKernel),stats%KernelError,stats%Newton%FinalScaledResidual
  CALL require(ierr==GridSolveOK .AND. final%Ready,'complete sparse thermo-reactive Newton step')
  CALL require(MAXVAL(ABS(final%Residual/rowScale))<=options%ResidualTolerance,'final converged scaled residual')
  CALL require(MAXVAL(ABS((x-target)/colScale))<1.0E-5_DP,'recover manufactured state')
  WRITE(*,'(A,I0,A,ES12.4,A,ES12.4)') 'Grid Newton iterations: ',stats%Newton%Iterations, &
      ', residual: ',MAXVAL(ABS(final%Residual/rowScale)),', state error: ',MAXVAL(ABS((x-target)/colScale))

  ! Explicitly reject deferred biomass rather than omitting its source.
  g%Cell(2)%Aqueous(1)%RateType=AqueousRateBiomass
  CALL AssembleMultiphase(g,graph,old,x,dtSec,.FALSE.,r0,ierr)
  CALL require(ierr==AssemblyUnsupported .AND. .NOT.r0%Ready,'biomass deferred')
  x=saved
  CALL SolveMultiphaseGrid(g,graph,old,x,dtSec,rowScale,colScale,lower,upper,maxCorrection,options,final,stats,ierr)
  CALL require(ierr/=GridSolveOK .AND. ALL(x==saved) .AND. .NOT.final%Ready,'failed-solve rollback')
  g%Cell(2)%Aqueous(1)%RateType=AqueousRatePower3

  ! Exercise an absent gas phase; no derivative check across the endpoint.
  x=target
  x(nc+3)=0.0_DP
  CALL assemble(x,.TRUE.,r0)
  CALL require(ALL(old%Mobile==backup%Mobile) .AND. ALL(old%Energy==backup%Energy),'accepted inventory untouched')
  CALL require(g%Cell(1)%Minerals%Mineral(1)%OldVolumeFraction==0.03_DP,'accepted mineral untouched')
  CALL PetscFinalize(petscstatus)
  CALL require(petscstatus==0,'PETSc finalize')
  WRITE(*,'(A)') 'PASS: species diffusion, diffusive enthalpy, sparse assembly, conservation, PETSc and grid Newton rollback.'

CONTAINS
  SUBROUTINE verify_species_faces()
    TYPE(CellChemistryResult) :: l,r,p,m,absent,ll,rr
    TYPE(CellChemistryData) :: ref
    TYPE(SpeciesDiffusionOptions) :: options,eqD,binary
    TYPE(SpeciesDiffusionFace) :: f,fp,fm,frev
    TYPE(DarcyFaceGeometry) :: geom,rev
    TYPE(BulkDiffusionProperties) :: pl,pr
    TYPE(DiffusionFaceConductance) :: conduct
    REAL(DP), ALLOCATABLE :: aq(:),gas(:),revAq(:),revGas(:)
    REAL(DP) :: vl(neq),vr(neq),v(neq),diff(nc),power,other(nc),otherPower,expected(nc),expectedPower
    REAL(DP) :: analytic(nc+1),fd(nc+1),pp,pm,jp(nc),jm(nc),step(neq),tf,err,maxFaceErr,db,tol
    INTEGER :: j,side,scenario,i,k
    INTEGER(I4B) :: status
    vl=target(:neq)
    vr=target(neq+1:2*neq)
    geom=g%Face(1)%Geometry
    rev=DarcyFaceGeometry(geom%Area,geom%RightDistance,geom%LeftDistance,-geom%GravityNormal)
    ref=g%Cell(1)%Chemistry
    options=g%Diffusion
    CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,vl,l,status)
    CALL require(status==CellChemistryOK,'left face cell')
    CALL EvaluateCellChemistry(g%Cell(2)%Chemistry,vr,r,status)
    CALL require(status==CellChemistryOK,'right face cell')
    maxFaceErr=0.0_DP
    DO scenario=1,2
      options%IncludeActivityGradient=scenario==2
      CALL PrepareSpeciesDiffusionFace(options,ref,geom,l,r,f,diff,power,status)
      CALL require(status==SpeciesDiffusionOK,'species face')
      CALL GetSpeciesDiffusionRates(f,aq,gas,status)
      CALL require(status==SpeciesDiffusionOK,'species diagnostic')
      CALL require(ABS(DOT_PRODUCT(ref%Charge,aq))<=1.0E-12_DP*MAX(1.0E-100_DP,SUM(ABS(ref%Charge*aq))), &
           'zero aqueous molecular electric current')
      CALL require(aq(iw)==0.0_DP,'no direct water-solvent diffusion')
      CALL require(ABS(SUM(gas))<=1.0E-12_DP*MAX(1.0E-100_DP,SUM(ABS(gas))),'gas molar frame')
      expected=aq(:nc)+MATMUL(aq(nc+1:),ref%AqStoich)+MATMUL(gas,ref%GasStoich)
      CALL require(MAXVAL(ABS(expected-diff))<=1.0E-13_DP*MAX(1.0E-100_DP,MAXVAL(ABS(diff))),'component mapping')
      tf=0.5_DP*(vl(neq)+vr(neq))
      expectedPower=DOT_PRODUCT(aq,options%AqueousHRef+options%AqueousCp*(tf-options%AqueousReferenceTemperature))+ &
           DOT_PRODUCT(gas,ref%GasEnthalpyRef+ref%GasCp*(tf-ref%GasReferenceTemperature))
      CALL require(ABS(power-expectedPower)<=1.0E-13_DP*MAX(1.0E-100_DP,ABS(power)),'same molecular rates carry enthalpy')
      CALL PrepareSpeciesDiffusionFace(options,ref,rev,r,l,frev,other,otherPower,status)
      CALL require(status==SpeciesDiffusionOK,'reverse face')
      CALL GetSpeciesDiffusionRates(frev,revAq,revGas,status)
      CALL require(status==SpeciesDiffusionOK,'reverse diagnostics')
      CALL require(MAXVAL(ABS(aq+revAq))<=1.0E-12_DP*MAX(1.0E-100_DP,MAXVAL(ABS(aq))),'reverse aqueous rate')
      CALL require(MAXVAL(ABS(gas+revGas))<=1.0E-12_DP*MAX(1.0E-100_DP,MAXVAL(ABS(gas))),'reverse gas rate')
      CALL require(ABS(power+otherPower)<=1.0E-12_DP*MAX(1.0E-100_DP,ABS(power)),'reverse power')
      DO side=1,2
        DO j=1,neq
          step=0.0_DP
          step(j)=h*fdScale(j)
          IF(side==1) THEN
            CALL SpeciesDiffusionFaceDirection(options,ref,l,r,f,j,0,analytic(:nc),analytic(nc+1),status)
            CALL require(status==SpeciesDiffusionOK,'left species derivative')
            CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,vl+step,p,status)
            CALL require(status==CellChemistryOK,'perturbed left plus')
            CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,vl-step,m,status)
            CALL require(status==CellChemistryOK,'perturbed left minus')
            CALL PrepareSpeciesDiffusionFace(options,ref,geom,p,r,fp,jp,pp,status)
            CALL require(status==SpeciesDiffusionOK,'face plus')
            CALL PrepareSpeciesDiffusionFace(options,ref,geom,m,r,fm,jm,pm,status)
          ELSE
            CALL SpeciesDiffusionFaceDirection(options,ref,l,r,f,0,j,analytic(:nc),analytic(nc+1),status)
            CALL require(status==SpeciesDiffusionOK,'right species derivative')
            CALL EvaluateCellChemistry(g%Cell(2)%Chemistry,vr+step,p,status)
            CALL require(status==CellChemistryOK,'perturbed right plus')
            CALL EvaluateCellChemistry(g%Cell(2)%Chemistry,vr-step,m,status)
            CALL require(status==CellChemistryOK,'perturbed right minus')
            CALL PrepareSpeciesDiffusionFace(options,ref,geom,l,p,fp,jp,pp,status)
            CALL require(status==SpeciesDiffusionOK,'face plus')
            CALL PrepareSpeciesDiffusionFace(options,ref,geom,l,m,fm,jm,pm,status)
          END IF
          CALL require(status==SpeciesDiffusionOK,'face minus')
          analytic=analytic*fdScale(j)
          fd=[jp-jm,pp-pm]/(2.0_DP*h)
          err=MAXVAL(ABS(analytic-fd)/(4.0E-5_DP*MAX(ABS(analytic),ABS(fd), &
               [1.0E-12_DP,1.0E-12_DP,1.0E-12_DP,1.0E-12_DP,1.0E-8_DP])))
          maxFaceErr=MAX(maxFaceErr,err)
          IF(err>1.0_DP) WRITE(*,*) 'Face Jacobian column, side, scenario:',j,side,scenario,err,analytic,fd
          CALL require(err<=1.0_DP,'species mass/heat directional derivative')
        END DO
      END DO
    END DO
    WRITE(*,'(A,ES12.4)') 'Maximum scaled species-face Jacobian discrepancy: ',maxFaceErr

    ! A manufactured binary 1:1 electrolyte must reduce to ambipolar
    ! diffusion, D_a = 2*D+*D-/(D++D-), in the concentration-gradient limit.
    binary=options
    binary%UseGas=.FALSE.
    binary%IncludeActivityGradient=.FALSE.
    binary%AqueousActivationOverR=0.0_DP
    binary%AqueousFormationFactor=1.0_DP
    ref%Charge=0.0_DP
    ref%Charge(1)=1.0_DP
    ref%Charge(3)=-1.0_DP
    binary%AqueousD=0.0_DP
    binary%AqueousD(1)=2.0E-9_DP
    binary%AqueousD(3)=1.0E-9_DP
    ll=l
    rr=r
    ll%SpeciesMolality=0.0_DP
    rr%SpeciesMolality=0.0_DP
    ll%SpeciesMolality(iw)=l%SpeciesMolality(iw)
    rr%SpeciesMolality(iw)=r%SpeciesMolality(iw)
    ll%SpeciesMolality(1)=0.10_DP
    ll%SpeciesMolality(3)=0.10_DP
    rr%SpeciesMolality(1)=0.02_DP
    rr%SpeciesMolality(3)=0.02_DP
    db=2.0_DP*binary%AqueousD(1)*binary%AqueousD(3)/(binary%AqueousD(1)+binary%AqueousD(3))
    CALL EvaluateMillingtonQuirk(ll%Flow%Porosity,1.0_DP-ll%Flow%GasSaturation,db,pl,status)
    CALL require(status==MultiphaseDiffusionOK,'ambipolar MQ left')
    CALL EvaluateMillingtonQuirk(rr%Flow%Porosity,1.0_DP-rr%Flow%GasSaturation,db,pr,status)
    CALL require(status==MultiphaseDiffusionOK,'ambipolar MQ right')
    CALL ComputeDiffusionConductance(geom,ll%Flow%WaterBasis*pl%Coefficient,rr%Flow%WaterBasis*pr%Coefficient,conduct,status)
    CALL require(status==MultiphaseDiffusionOK,'ambipolar conductance')
    CALL PrepareSpeciesDiffusionFace(binary,ref,geom,ll,rr,f,diff,power,status)
    CALL require(status==SpeciesDiffusionOK,'ambipolar face')
    CALL GetSpeciesDiffusionRates(f,aq,gas,status)
    CALL require(status==SpeciesDiffusionOK,'ambipolar rates')
    tol=1.0E-12_DP*ABS(conduct%Conductance*0.08_DP)
    CALL require(ABS(aq(1)-conduct%Conductance*0.08_DP)<tol .AND. ABS(aq(3)-aq(1))<tol,'ambipolar analytical solution')
    ref=g%Cell(1)%Chemistry

    ! Equal binary gas diffusivities must reproduce the old common-D
    ! ideal-gas Fick flux (with T/P scaling disabled for this comparison).
    eqD=options
    eqD%UseAqueous=.FALSE.
    eqD%GasTemperatureExponent=0.0_DP
    eqD%GasInversePressure=.FALSE.
    db=2.0E-5_DP
    eqD%GasBinaryD=db
    DO i=1,ng
      eqD%GasBinaryD(i,i)=0.0_DP
    END DO
    CALL EvaluateMillingtonQuirk(l%Flow%Porosity,l%Flow%GasSaturation,db,pl,status)
    CALL require(status==MultiphaseDiffusionOK,'equal-D MQ left')
    CALL EvaluateMillingtonQuirk(r%Flow%Porosity,r%Flow%GasSaturation,db,pr,status)
    CALL require(status==MultiphaseDiffusionOK,'equal-D MQ right')
    CALL ComputeDiffusionConductance(geom,l%Flow%GasMolarDensity*pl%Coefficient,r%Flow%GasMolarDensity*pr%Coefficient,conduct,status)
    CALL require(status==MultiphaseDiffusionOK,'equal-D conductance')
    CALL PrepareSpeciesDiffusionFace(eqD,ref,geom,l,r,f,diff,power,status)
    CALL require(status==SpeciesDiffusionOK,'equal-D gas face')
    CALL GetSpeciesDiffusionRates(f,aq,gas,status)
    CALL require(status==SpeciesDiffusionOK,'equal-D gas rates')
    CALL require(MAXVAL(ABS(gas-conduct%Conductance*(l%Flow%GasMoleFraction-r%Flow%GasMoleFraction))) &
         <=1.0E-12_DP*MAX(1.0E-100_DP,MAXVAL(ABS(gas))),'equal-D Maxwell-Stefan/Fick limit')
    v=vl
    v(nc+3)=0.0_DP
    CALL EvaluateCellChemistry(g%Cell(1)%Chemistry,v,absent,status)
    CALL require(status==CellChemistryOK,'gas-free cell')
    CALL PrepareSpeciesDiffusionFace(eqD,ref,geom,absent,r,f,diff,power,status)
    CALL require(status==SpeciesDiffusionOK,'gas-free face')
    CALL GetSpeciesDiffusionRates(f,aq,gas,status)
    CALL require(status==SpeciesDiffusionOK .AND. ALL(gas==0.0_DP),'zero gas diffusion through absent phase')
    CALL require(power==0.0_DP .AND. ALL(diff==0.0_DP),'zero corresponding component and heat transport')
    WRITE(*,'(A)') 'PASS: zero current, ambipolar limit, gas molar closure, equal-D limit and face reversal.'
  END SUBROUTINE verify_species_faces

  SUBROUTINE require(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF(.NOT.ok) THEN
      WRITE(*,'(A)') 'FAIL: '//label
      ERROR STOP 2
    END IF
  END SUBROUTINE

  SUBROUTINE assemble(v,withJac,result)
    REAL(DP), INTENT(IN) :: v(:)
    LOGICAL, INTENT(IN) :: withJac
    TYPE(MultiphaseAssemblyResult), INTENT(OUT) :: result
    INTEGER(I4B) :: status
    CALL AssembleMultiphase(g,graph,old,v,dtSec,withJac,result,status)
    IF(status/=AssemblyOK) WRITE(*,*) 'Assembly failure:',status,TRIM(result%FailedKernel), &
        result%FailedCell,result%FailedFace,result%FailedReservoir,result%KernelError
    CALL require(status==AssemblyOK .AND. result%Ready,'assembly')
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
END PROGRAM TestAssembleMulticomponent
