PROGRAM TestEnergyBalance
  USE crunchtype, ONLY: DP,I4B
  USE EnergyBalance
  USE ThermalProperties
  USE FluidProperties
  USE GasMixtureEOS, ONLY: GasEOSIdeal
  USE PhaseEquilibrium
  USE CapillaryProperties, ONLY: CapillaryParameterSet,EvaluateCapillaryProperties,CapillaryOK
  USE MultiphaseFlux
  USE MultiphaseDiffusion
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: nv=4,nc=2,ng=2
  REAL(DP), PARAMETER :: tref=298.15_DP,pref=2.0E5_DP,dtSec=20.0_DP
  REAL(DP), PARAMETER :: volumes(2)=[0.4_DP,0.8_DP],oldEnergy(2)=[1.0E8_DP,2.0E8_DP]
  REAL(DP), PARAMETER :: basePhi(2)=[0.32_DP,0.40_DP],basePerm(2)=[1.0E-13_DP,2.0E-13_DP]
  REAL(DP), PARAMETER :: mw(ng)=[0.01801528_DP,0.0440095_DP],href(ng)=[44000.0_DP,8000.0_DP]
  REAL(DP), PARAMETER :: gasCp(ng)=[34.0_DP,38.0_DP],gasK(ng)=[0.024_DP,0.017_DP]
  REAL(DP), PARAMETER :: pureMu(ng)=[1.0E-5_DP,1.5E-5_DP],zeroG(ng)=0.0_DP
  REAL(DP), PARAMETER :: gasStoich(ng,nc)=RESHAPE([1.0_DP,0.0_DP,0.0_DP,1.0_DP],[ng,nc])
  REAL(DP), PARAMETER :: gasDiff=2.0E-5_DP,extraction=1.0E-4_DP

  TYPE :: TestCell
    TYPE(EnergyCellState) :: E
    TYPE(EnergyCellDirection) :: D(nv)
    TYPE(DarcyPhaseState) :: Liquid,Gas
    TYPE(DarcyPhaseDifferential) :: dLiquid(nv),dGas(nv)
    REAL(DP) :: K,dK(nv),y(ng),dy(ng,nv),ncGas,dNcGas(nv)
    REAL(DP) :: ReactionHeat,ExternalPower
  END TYPE

  TYPE(LiquidReferenceState) :: flowRef
  TYPE(LiquidThermalReference) :: thermalRef
  TYPE(CapillaryParameterSet) :: material
  TYPE(DarcyFaceGeometry) :: geo
  TYPE(TestCell) :: left,right,work
  TYPE(EnergyFaceDirection) :: dFL(nv),dFR(nv)
  TYPE(EnergyFaceCache) :: cache
  TYPE(EnergyFaceRate) :: face
  REAL(DP) :: ul(nv),ur(nv),up(nv),um(nv),r(2),rp(2),rm(2),stepFD
  REAL(DP) :: ll(nv),lr(nv),rl(nv),rr(nv),localL(nv),localR(nv)
  REAL(DP) :: el,er,checkPower,dev,leftOut,rightOut,energyNew,energyOld
  REAL(DP) :: maxScaledError
  INTEGER(I4B) :: ierr
  INTEGER :: k

  material%ResidualLiquidSaturation=0.1_DP
  material%AlphaPerPa=2.0E-5_DP
  material%VanGenuchtenN=2.0_DP
  flowRef%TemperatureK=tref
  flowRef%PressurePa=pref
  flowRef%MassDensity=1000.0_DP
  flowRef%IsothermalCompressibility=4.4E-10_DP
  flowRef%ThermalExpansion=3.0E-4_DP
  flowRef%DensityLogMolalitySlope=0.025_DP
  flowRef%ViscosityLogTemperatureSlope=-0.02_DP
  flowRef%ViscosityLogMolalitySlope=0.03_DP
  thermalRef%HeatCapacityJkgK=4180.0_DP
  thermalRef%EnthalpyJkg=0.0_DP
  thermalRef%EnthalpyMolalitySlope=8000.0_DP
  thermalRef%ConductivityWmK=0.60_DP
  geo=DarcyFaceGeometry(1.2_DP,0.12_DP,0.28_DP,-0.8_DP)

  ! Manufactured H2O-CO2 mixture with four perturbation directions:
  ! p_w, ln(m_CO2), Sg, T. This is a verification of the ENERGY ROW,
  ! not a calibrated fluid model or a complete nonisothermal solver.
  ! Temperature affects equilibrium constants, gas composition and EOS,
  ! liquid density/viscosity, sensible enthalpy and conductivity.
  ul=[2.1E5_DP,LOG(0.05_DP),0.18_DP,340.0_DP]
  ur=[2.0E5_DP,LOG(0.07_DP),0.42_DP,310.0_DP]
  CALL build_cell(ul,1,left)
  CALL build_cell(ur,2,right)
  CALL prepare_face(left,right,cache,face,dFL,dFR)
  CALL check(cache%LiquidFlux%VolumeRate>0.0_DP .AND. cache%GasFlux%VolumeRate<0.0_DP, &
       'countercurrent phase flow')
  CALL close(face%LiquidAdvection,cache%LiquidFlux%VolumeRate*left%E%Liquid%EnthalpyDensity, &
       1.0E-12_DP,'liquid upwind enthalpy')
  CALL close(face%GasAdvection,cache%GasFlux%VolumeRate*right%E%Gas%EnthalpyDensity, &
       1.0E-12_DP,'gas upwind enthalpy')
  CALL check(face%Conduction>0.0_DP,'conduction warm to cool')
  CALL check(ABS(face%SpeciesDiffusion)>0.0_DP,'gas species diffusive enthalpy included')
  CALL close(face%Total,face%LiquidAdvection+face%GasAdvection+face%Conduction+face%SpeciesDiffusion, &
       1.0E-12_DP,'total face power')
  leftOut=0.0_DP
  rightOut=0.0_DP
  CALL ScatterEnergyFaceRate(face%Total,leftOut,rightOut,ierr)
  CALL ok(ierr,'scatter energy')
  CALL check(leftOut==-rightOut,'face conservation')

  CALL EvaluateEnergyInventory(left%E,el,ierr)
  CALL ok(ierr,'left inventory')
  CALL EvaluateEnergyInventory(right%E,er,ierr)
  CALL ok(ierr,'right inventory')
  CALL close(el,(1.0_DP-left%E%Porosity)*left%E%Solid%InternalEnergyDensity+ &
       left%E%Porosity*((1.0_DP-left%E%GasSaturation)*left%E%Liquid%InternalEnergyDensity+ &
       left%E%GasSaturation*left%E%Gas%InternalEnergyDensity),1.0E-12_DP,'bulk energy weights')
  CALL EvaluateEnergyCellResidual(volumes(1),dtSec,el,oldEnergy(1),leftOut,left%ReactionHeat, &
       left%ExternalPower,r(1),ierr)
  CALL ok(ierr,'left residual')
  CALL EvaluateEnergyCellResidual(volumes(2),dtSec,er,oldEnergy(2),rightOut,right%ReactionHeat, &
       right%ExternalPower,r(2),ierr)
  CALL ok(ierr,'right residual')
  CALL close(SUM(r),(volumes(1)*(el-oldEnergy(1))+volumes(2)*(er-oldEnergy(2)))/dtSec- &
       volumes(1)*left%ReactionHeat-volumes(2)*right%ReactionHeat-left%ExternalPower-right%ExternalPower, &
       1.0E-12_DP,'global energy residual internal faces cancel')

  CALL BuildEnergyLocalJacobianRow(left%E,left%D,volumes(1),dtSec,ll,ierr)
  CALL ok(ierr,'left local energy row')
  CALL BuildEnergyLocalJacobianRow(right%E,right%D,volumes(2),dtSec,rr,ierr)
  CALL ok(ierr,'right local energy row')
  localL=ll
  localR=rr
  lr=0.0_DP
  rl=0.0_DP
  CALL AddEnergyFaceJacobianRows(left%E,right%E,left%D,right%D,cache,dFL,dFR,ll,lr,rl,rr,ierr)
  CALL ok(ierr,'assemble four energy Jacobian rows')
  CALL check(MAXVAL(ABS(ll-localL+rl))<1.0E-8_DP .AND. &
       MAXVAL(ABS(rr-localR+lr))<1.0E-8_DP,'face Jacobian conservation')
  maxScaledError=0.0_DP
  DO k=1,nv
    stepFD=1.0E-5_DP
    IF (k==1) stepFD=2.0_DP
    IF (k==4) stepFD=1.0E-3_DP
    up=ul
    um=ul
    up(k)=up(k)+stepFD
    um(k)=um(k)-stepFD
    CALL full_residual(up,ur,rp)
    CALL full_residual(um,ur,rm)
    CALL compare([ll(k),rl(k)],(rp-rm)/(2.0_DP*stepFD),'left variable',k)
    up=ur
    um=ur
    up(k)=up(k)+stepFD
    um(k)=um(k)-stepFD
    CALL full_residual(ul,up,rp)
    CALL full_residual(ul,um,rm)
    CALL compare([lr(k),rr(k)],(rp-rm)/(2.0_DP*stepFD),'right variable',k)
  END DO

  ! Gas-free storage derivative: gas property is virtual, no gas storage,
  ! but phase displacement term must be retained when Sg first increases.
  up=ul
  up(3)=0.0_DP
  CALL build_cell(up,1,work)
  CALL EvaluateEnergyInventory(work%E,energyOld,ierr)
  CALL ok(ierr,'gas-free energy')
  CALL EvaluateEnergyInventoryDifferential(work%E,work%D(3),dev,ierr)
  CALL ok(ierr,'gas-free derivative')
  CALL close(dev,work%E%Porosity*(work%E%Gas%InternalEnergyDensity-work%E%Liquid%InternalEnergyDensity), &
       1.0E-12_DP,'gas-free displacement derivative')
  up(3)=1.0E-7_DP
  CALL build_cell(up,1,work)
  CALL EvaluateEnergyInventory(work%E,energyNew,ierr)
  CALL ok(ierr,'gas appearance energy')
  CALL close(dev,(energyNew-energyOld)/up(3),1.0E-5_DP,'gas-free one-sided derivative')

  ! Positive heat from forward exothermic reaction, plus its derivative.
  CALL EvaluateReactionHeating([0.01_DP],[-2.0E4_DP],checkPower,ierr)
  CALL ok(ierr,'reaction heat')
  CALL close(checkPower,200.0_DP,1.0E-12_DP,'exothermic sign')
  CALL EvaluateReactionHeatingDifferential([0.01_DP],[-2.0E4_DP],[0.001_DP],[100.0_DP],checkPower,ierr)
  CALL ok(ierr,'reaction heat derivative')
  CALL close(checkPower,19.0_DP,1.0E-12_DP,'reaction heat derivative sign')
  CALL EvaluateMassSourceEnergy([0.01_DP,-0.005_DP],[2.0E5_DP,1.0E5_DP],50.0_DP,checkPower,ierr)
  CALL ok(ierr,'injection/extraction energy')
  CALL close(checkPower,1550.0_DP,1.0E-12_DP,'mass source enthalpy')
  CALL EvaluateMassSourceEnergyDifferential([0.01_DP,-0.005_DP],[2.0E5_DP,1.0E5_DP], &
       [0.001_DP,0.0_DP],[0.0_DP,1000.0_DP],5.0_DP,checkPower,ierr)
  CALL ok(ierr,'mass source differential')
  CALL close(checkPower,200.0_DP,1.0E-12_DP,'mass source enthalpy differential')

  CALL closed_conduction_test()
  WRITE(*,'(A,ES12.4)') 'Maximum scaled energy Jacobian discrepancy: ',maxScaledError
  WRITE(*,'(A)') 'PASS: conservative energy storage, phase advection, diffusion enthalpy, '// &
       'conduction, sources and analytical energy Jacobian.'

CONTAINS
  SUBROUTINE build_cell(u,id,c)
    REAL(DP), INTENT(IN) :: u(nv)
    INTEGER, INTENT(IN) :: id
    TYPE(TestCell), INTENT(OUT) :: c
    REAL(DP) :: pw,m,sgas,temp,pc,kw,kg,dpc,dkw,dkg,pg
    REAL(DP) :: act(nc),dAct(nc),keq(ng),dKeq(ng),lnF(ng),f(ng),cg(ng),tg(nc)
    REAL(DP) :: dLnF(ng),df(ng),dcg(ng),dtg(nc),pdir,mdir,sdir,tdir,pgdir,rhoSolidDir
    REAL(DP) :: dummyPower,dh
    TYPE(LiquidPropertyPartials) :: flowPartials
    TYPE(LiquidThermalPartials) :: thermalPartials
    TYPE(PhaseEquilibriumResult) :: phase
    TYPE(PhaseEquilibriumDifferential) :: dPhase
    TYPE(EffectiveThermalConductivity) :: effective
    TYPE(PhaseThermalProperties) :: gasWork
    TYPE(RockThermalReference) :: rockRef
    TYPE(RockThermalProperties) :: rockWork
    INTEGER(I4B) :: status
    INTEGER :: j

    pw=u(1)
    m=EXP(u(2))
    sgas=u(3)
    temp=u(4)
    c%E%TemperatureK=temp
    c%E%GasSaturation=sgas
    c%E%Porosity=basePhi(id)+2.0E-9_DP*(pw-pref)+0.003_DP*m+1.0E-5_DP*(temp-tref)
    c%K=basePerm(id)*(c%E%Porosity/basePhi(id))**3
    CALL EvaluateCapillaryProperties(sgas,material,pc,kw,kg,dpc,dkw,dkg,status)
    CALL check(status==CapillaryOK,'capillary')
    pg=pw+pc
    c%Liquid%PressureAbsPa=pw
    c%Gas%PressureAbsPa=pg
    c%Liquid%RelativePermeability=kw
    c%Gas%RelativePermeability=kg
    CALL EvaluateLiquidThermalProperties(flowRef,thermalRef,pw,temp,m,c%Liquid%Fluid, &
         flowPartials,c%E%Liquid,thermalPartials,status)
    CALL check(status==ThermalPropertiesOK,'liquid properties')
    ! Manufactured activity and equilibrium constants, logarithms.
    act=[-0.017_DP*m,u(2)]
    keq=LOG([0.02_DP,60.0_DP])+[0.03_DP,-0.005_DP]*(temp-tref)
    CALL EvaluatePhaseEquilibrium(GasEOSIdeal,pg,sgas,temp,act,keq,gasStoich,mw, &
         phase,lnF,c%y,f,cg,tg,status)
    CALL check(status==PhaseEquilibriumOK,'phase equilibrium')
    c%ncGas=phase%Gas%MolarDensity
    CALL EvaluateGasFlowProperties(GasEOSIdeal,pg,phase%Gas,c%y,mw,pureMu,c%Gas%Fluid,status)
    CALL check(status==FluidPropertiesOK,'gas flow')
    CALL EvaluateGasThermalProperties(GasEOSIdeal,pg,temp,tref,c%y,mw,href,gasCp,gasK, &
         phase%Gas,c%E%Gas,status)
    CALL check(status==ThermalPropertiesOK,'gas heat')
    rockRef%TemperatureK=tref
    rockRef%DensityKgM3=2700.0_DP+20.0_DP*m
    rockRef%HeatCapacityJkgK=850.0_DP+m
    rockRef%InternalEnergyJkg=1000.0_DP
    rockRef%ConductivityWmK=2.8_DP+0.1_DP*m
    CALL EvaluateRockThermalProperties(rockRef,temp,c%E%Solid,status)
    CALL check(status==ThermalPropertiesOK,'rock properties')
    CALL EvaluateEffectiveThermalConductivity(ThermalMixGeometric,c%E%Porosity,sgas, &
         c%E%Solid%Conductivity,c%E%Liquid%Conductivity,c%E%Gas%Conductivity,effective,status)
    CALL check(status==ThermalPropertiesOK,'effective conductivity')
    c%E%NormalBulkConductivity=effective%Conductivity
    c%ReactionHeat=3.0_DP+0.2_DP*(temp-tref)+100.0_DP*m
    CALL EvaluateMassSourceEnergy([-extraction],[c%E%Liquid%SpecificEnthalpy],0.0_DP,c%ExternalPower,status)
    CALL ok(status,'external extraction')

    DO j=1,nv
      pdir=0.0_DP
      mdir=0.0_DP
      sdir=0.0_DP
      tdir=0.0_DP
      SELECT CASE(j)
      CASE(1)
        pdir=1.0_DP
      CASE(2)
        mdir=m
      CASE(3)
        sdir=1.0_DP
      CASE(4)
        tdir=1.0_DP
      END SELECT
      pgdir=pdir+dpc*sdir
      dAct=[-0.017_DP*mdir,0.0_DP]
      IF (j==2) dAct(2)=1.0_DP
      dKeq=[0.03_DP,-0.005_DP]*tdir
      CALL EvaluatePhaseEquilibriumDifferential(GasEOSIdeal,pg,temp,gasStoich,mw,phase,c%y, &
           pgdir,tdir,sdir,dAct,dKeq,dPhase,dLnF,c%dy(:,j),df,dcg,dtg,status)
      CALL check(status==PhaseEquilibriumOK,'phase derivative')
      c%dNcGas(j)=dPhase%Gas%dMolarDensity
      c%dLiquid(j)%dPressurePa=pdir
      c%dGas(j)%dPressurePa=pgdir
      c%dLiquid(j)%dRelativePermeability=dkw*sdir
      c%dGas(j)%dRelativePermeability=dkg*sdir
      c%dLiquid(j)%Fluid=EvaluateLiquidFlowDifferential(flowPartials,pdir,tdir,mdir)
      CALL EvaluateGasFlowDifferential(GasEOSIdeal,pg,dPhase%Gas,c%y,mw,pureMu,pgdir,c%dy(:,j), &
           zeroG,c%dGas(j)%Fluid,status)
      CALL check(status==FluidPropertiesOK,'gas flow derivative')
      ASSOCIATE(D=>c%D(j))
        D%dTemperatureK=tdir
        D%dGasSaturation=sdir
        D%dPorosity=2.0E-9_DP*pdir+0.003_DP*mdir+1.0E-5_DP*tdir
        c%dK(j)=3.0_DP*c%K*D%dPorosity/c%E%Porosity
        D%Liquid=EvaluateLiquidThermalDifferential(thermalPartials,pdir,tdir,mdir)
        CALL EvaluateGasThermalDifferential(GasEOSIdeal,pg,temp,tref,c%y,mw,href,gasCp,gasK, &
             phase%Gas,dPhase%Gas,pgdir,tdir,c%dy(:,j),gasWork,D%Gas,status)
        CALL check(status==ThermalPropertiesOK,'gas heat derivative')
        CALL EvaluateRockThermalDifferential(rockRef,temp,tdir,20.0_DP*mdir,0.0_DP,mdir,0.1_DP*mdir, &
             rockWork,D%Solid,status)
        CALL check(status==ThermalPropertiesOK,'rock derivative')
        D%dNormalBulkConductivity=EvaluateConductivityDifferential(effective,D%dPorosity,sdir, &
             D%Solid%dConductivity,D%Liquid%dConductivity,D%Gas%dConductivity)
        D%dReactionHeatDensity=0.2_DP*tdir+100.0_DP*mdir
        CALL EvaluateMassSourceEnergyDifferential([-extraction],[c%E%Liquid%SpecificEnthalpy], &
             [0.0_DP],[D%Liquid%dSpecificEnthalpy],0.0_DP,D%dExternalPower,status)
        CALL ok(status,'external extraction derivative')
      END ASSOCIATE
    END DO
  END SUBROUTINE

  SUBROUTINE prepare_face(a,b,cacheOut,rate,da,db)
    TYPE(TestCell), INTENT(IN) :: a,b
    TYPE(EnergyFaceCache), INTENT(OUT) :: cacheOut
    TYPE(EnergyFaceRate), INTENT(OUT) :: rate
    TYPE(EnergyFaceDirection), INTENT(OUT) :: da(nv),db(nv)
    TYPE(FaceTransmissibility) :: trans
    TYPE(PhaseDarcyFlux) :: wflux,gflux
    TYPE(DarcyPhaseDifferential) :: zeroFlow
    TYPE(BulkDiffusionProperties) :: propA,propB
    TYPE(DiffusionFaceConductance) :: diffusion
    REAL(DP) :: molecularRate(ng),molarH(ng),power,dMol(ng),dH(ng),dBa,dBb
    INTEGER(I4B) :: status
    INTEGER :: j
    CALL ComputeFaceTransmissibility(geo,a%K,b%K,trans,status)
    CALL check(status==MultiphaseFluxOK,'face transmissibility')
    CALL EvaluatePhaseDarcyFlux(geo,trans,a%Liquid,b%Liquid,wflux,status)
    CALL check(status==MultiphaseFluxOK,'liquid flux')
    CALL EvaluatePhaseDarcyFlux(geo,trans,a%Gas,b%Gas,gflux,status)
    CALL check(status==MultiphaseFluxOK,'gas flux')

    ! Example molecular-species gas enthalpy diffusion, using the SAME
    ! gas diffusion coefficient, basis density and face rates as mass
    ! transport. This common-D Fickian closure is a molar-frame
    ! approximation; a production reference-frame correction may differ.
    CALL EvaluateMillingtonQuirk(a%E%Porosity,a%E%GasSaturation,gasDiff,propA,status)
    CALL check(status==MultiphaseDiffusionOK,'left gas diffusion')
    CALL EvaluateMillingtonQuirk(b%E%Porosity,b%E%GasSaturation,gasDiff,propB,status)
    CALL check(status==MultiphaseDiffusionOK,'right gas diffusion')
    CALL ComputeDiffusionConductance(geo,propA%Coefficient*a%ncGas,propB%Coefficient*b%ncGas,diffusion,status)
    CALL check(status==MultiphaseDiffusionOK,'gas diffusion conductance')
    CALL EvaluateDiffusiveRates(diffusion,a%y,b%y,molecularRate,status)
    CALL check(status==MultiphaseDiffusionOK,'gas species rates')
    molarH=href+gasCp*(0.5_DP*(a%E%TemperatureK+b%E%TemperatureK)-tref)
    CALL EvaluateSpeciesEnthalpyRate(molecularRate,molarH,power,status)
    CALL ok(status,'molecular diffusion enthalpy')
    CALL PrepareEnergyFace(geo,a%E,b%E,wflux,gflux,power,cacheOut,rate,status)
    CALL ok(status,'total energy face')
    zeroFlow=DarcyPhaseDifferential()
    DO j=1,nv
      CALL EvaluatePhaseDarcyFluxDifferential(geo,trans,a%Liquid,b%Liquid,a%dK(j),0.0_DP, &
           a%dLiquid(j),zeroFlow,wflux,da(j)%LiquidFlux,status)
      CALL check(status==MultiphaseFluxOK,'left liquid flux derivative')
      CALL EvaluatePhaseDarcyFluxDifferential(geo,trans,a%Gas,b%Gas,a%dK(j),0.0_DP, &
           a%dGas(j),zeroFlow,gflux,da(j)%GasFlux,status)
      CALL check(status==MultiphaseFluxOK,'left gas flux derivative')
      CALL EvaluatePhaseDarcyFluxDifferential(geo,trans,a%Liquid,b%Liquid,0.0_DP,b%dK(j), &
           zeroFlow,b%dLiquid(j),wflux,db(j)%LiquidFlux,status)
      CALL check(status==MultiphaseFluxOK,'right liquid flux derivative')
      CALL EvaluatePhaseDarcyFluxDifferential(geo,trans,a%Gas,b%Gas,0.0_DP,b%dK(j), &
           zeroFlow,b%dGas(j),gflux,db(j)%GasFlux,status)
      CALL check(status==MultiphaseFluxOK,'right gas flux derivative')
      dBa=a%ncGas*(propA%dCoefficient_dPorosity*a%D(j)%dPorosity+ &
           propA%dCoefficient_dSaturation*a%D(j)%dGasSaturation)+propA%Coefficient*a%dNcGas(j)
      dBb=b%ncGas*(propB%dCoefficient_dPorosity*b%D(j)%dPorosity+ &
           propB%dCoefficient_dSaturation*b%D(j)%dGasSaturation)+propB%Coefficient*b%dNcGas(j)
      CALL EvaluateDiffusiveRatesDifferential(diffusion,a%y,b%y,dBa,0.0_DP,a%dy(:,j),zeroG,dMol,status)
      CALL check(status==MultiphaseDiffusionOK,'left diffusion differential')
      dH=0.5_DP*gasCp*a%D(j)%dTemperatureK
      CALL EvaluateSpeciesEnthalpyRateDifferential(molecularRate,molarH,dMol,dH,da(j)%dSpeciesEnthalpyRate,status)
      CALL ok(status,'left diffusive heat derivative')
      CALL EvaluateDiffusiveRatesDifferential(diffusion,a%y,b%y,0.0_DP,dBb,zeroG,b%dy(:,j),dMol,status)
      CALL check(status==MultiphaseDiffusionOK,'right diffusion differential')
      dH=0.5_DP*gasCp*b%D(j)%dTemperatureK
      CALL EvaluateSpeciesEnthalpyRateDifferential(molecularRate,molarH,dMol,dH,db(j)%dSpeciesEnthalpyRate,status)
      CALL ok(status,'right diffusive heat derivative')
    END DO
  END SUBROUTINE

  SUBROUTINE full_residual(xl,xr,res)
    REAL(DP), INTENT(IN) :: xl(nv),xr(nv)
    REAL(DP), INTENT(OUT) :: res(2)
    TYPE(TestCell) :: a,b
    TYPE(EnergyFaceCache) :: fc
    TYPE(EnergyFaceRate) :: rate
    TYPE(EnergyFaceDirection) :: da(nv),db(nv)
    REAL(DP) :: ea,eb
    INTEGER(I4B) :: status
    CALL build_cell(xl,1,a)
    CALL build_cell(xr,2,b)
    CALL prepare_face(a,b,fc,rate,da,db)
    CALL EvaluateEnergyInventory(a%E,ea,status)
    CALL ok(status,'perturbed energy A')
    CALL EvaluateEnergyInventory(b%E,eb,status)
    CALL ok(status,'perturbed energy B')
    CALL EvaluateEnergyCellResidual(volumes(1),dtSec,ea,oldEnergy(1),rate%Total,a%ReactionHeat, &
         a%ExternalPower,res(1),status)
    CALL ok(status,'perturbed residual A')
    CALL EvaluateEnergyCellResidual(volumes(2),dtSec,eb,oldEnergy(2),-rate%Total,b%ReactionHeat, &
         b%ExternalPower,res(2),status)
    CALL ok(status,'perturbed residual B')
  END SUBROUTINE

  SUBROUTINE closed_conduction_test()
    ! No mobile flux: two solid cells exchanging heat, unequal volumes
    ! and heat capacities. Solve implicit temperature update via the
    ! assembled 2x2 energy Jacobian, compare to exact backward Euler.
    TYPE(EnergyCellState) :: a,b
    TYPE(EnergyCellDirection) :: da(1),db(1)
    TYPE(EnergyFaceDirection) :: fa(1),fb(1)
    TYPE(EnergyFaceCache) :: fc
    TYPE(EnergyFaceRate) :: rate
    TYPE(DarcyFaceGeometry) :: geometry,boundary
    TYPE(PhaseDarcyFlux) :: closed
    REAL(DP), PARAMETER :: va=1.0_DP,vb=2.0_DP,ca=2.0E6_DP,cb=3.0E6_DP,dt=1.0E5_DP
    REAL(DP), PARAMETER :: oldT1=360.0_DP,oldT2=300.0_DP
    REAL(DP) :: ea0,eb0,ea1,eb1,ra,rb,jll(1),jlr(1),jrl(1),jrr(1)
    REAL(DP) :: det,deltaA,deltaB,g,meanT,gap,expectedA,expectedB
    INTEGER(I4B) :: status
    geometry=DarcyFaceGeometry(1.0_DP,0.5_DP,0.5_DP,0.0_DP)
    closed=PhaseDarcyFlux()
    da=EnergyCellDirection()
    db=EnergyCellDirection()
    fa=EnergyFaceDirection()
    fb=EnergyFaceDirection()
    a=EnergyCellState()
    b=EnergyCellState()
    a%TemperatureK=oldT1
    b%TemperatureK=oldT2
    a%NormalBulkConductivity=2.0_DP
    b%NormalBulkConductivity=3.0_DP
    a%Solid%InternalEnergyDensity=ca*(oldT1-tref)
    b%Solid%InternalEnergyDensity=cb*(oldT2-tref)
    da(1)%dTemperatureK=1.0_DP
    db(1)%dTemperatureK=1.0_DP
    da(1)%Solid%dInternalEnergyDensity=ca
    db(1)%Solid%dInternalEnergyDensity=cb
    CALL EvaluateEnergyInventory(a,ea0,status)
    CALL ok(status,'conduction old energy A')
    CALL EvaluateEnergyInventory(b,eb0,status)
    CALL ok(status,'conduction old energy B')
    CALL PrepareEnergyFace(geometry,a,b,closed,closed,0.0_DP,fc,rate,status)
    CALL ok(status,'heat transfer with zero mobility')
    g=1.0_DP/(0.5_DP/2.0_DP+0.5_DP/3.0_DP)
    CALL close(rate%Total,g*(oldT1-oldT2),1.0E-12_DP,'harmonic conduction rate')
    CALL BuildEnergyLocalJacobianRow(a,da,va,dt,jll,status)
    CALL ok(status,'conduction local row A')
    CALL BuildEnergyLocalJacobianRow(b,db,vb,dt,jrr,status)
    CALL ok(status,'conduction local row B')
    jlr=0.0_DP
    jrl=0.0_DP
    CALL AddEnergyFaceJacobianRows(a,b,da,db,fc,fa,fb,jll,jlr,jrl,jrr,status)
    CALL ok(status,'conduction face Jacobian')
    ra=rate%Total
    rb=-rate%Total
    det=jll(1)*jrr(1)-jlr(1)*jrl(1)
    deltaA=(-ra*jrr(1)+jlr(1)*rb)/det
    deltaB=(-jll(1)*rb+jrl(1)*ra)/det
    a%TemperatureK=oldT1+deltaA
    b%TemperatureK=oldT2+deltaB
    a%Solid%InternalEnergyDensity=ca*(a%TemperatureK-tref)
    b%Solid%InternalEnergyDensity=cb*(b%TemperatureK-tref)
    meanT=(va*ca*oldT1+vb*cb*oldT2)/(va*ca+vb*cb)
    gap=(oldT1-oldT2)/(1.0_DP+dt*g*(1.0_DP/(va*ca)+1.0_DP/(vb*cb)))
    expectedA=meanT+vb*cb*gap/(va*ca+vb*cb)
    expectedB=meanT-va*ca*gap/(va*ca+vb*cb)
    CALL close(a%TemperatureK,expectedA,1.0E-12_DP,'implicit conduction T1')
    CALL close(b%TemperatureK,expectedB,1.0E-12_DP,'implicit conduction T2')
    CALL EvaluateEnergyInventory(a,ea1,status)
    CALL ok(status,'conduction new energy A')
    CALL EvaluateEnergyInventory(b,eb1,status)
    CALL ok(status,'conduction new energy B')
    CALL close(va*ea0+vb*eb0,va*ea1+vb*eb1,1.0E-12_DP,'closed two-cell total energy')
    CALL PrepareEnergyFace(geometry,a,b,closed,closed,0.0_DP,fc,rate,status)
    CALL ok(status,'new conduction flux')
    CALL EvaluateEnergyCellResidual(va,dt,ea1,ea0,rate%Total,0.0_DP,0.0_DP,ra,status)
    CALL ok(status,'conduction new residual A')
    CALL EvaluateEnergyCellResidual(vb,dt,eb1,eb0,-rate%Total,0.0_DP,0.0_DP,rb,status)
    CALL ok(status,'conduction new residual B')
    CALL check(MAX(ABS(ra),ABS(rb))<1.0E-7_DP,'conduction residuals vanish')
    WRITE(*,'(A,F10.4,A,F10.4,A)') 'Closed conduction: T_left=',a%TemperatureK,', T_right=',b%TemperatureK,' K'

    ! Thermal Dirichlet boundary at the face (zero external half-distance);
    ! only the interior thermal resistance should enter.
    boundary=DarcyFaceGeometry(1.0_DP,0.5_DP,0.0_DP,0.0_DP)
    CALL PrepareEnergyFace(boundary,a,b,closed,closed,0.0_DP,fc,rate,status)
    CALL ok(status,'Dirichlet conduction')
    CALL close(rate%Conduction,4.0_DP*(a%TemperatureK-b%TemperatureK),1.0E-12_DP,'Dirichlet conductance')
    ! Insulation or zero-area face. No thermal connection.
    geometry%Area=0.0_DP
    CALL PrepareEnergyFace(geometry,a,b,closed,closed,0.0_DP,fc,rate,status)
    CALL ok(status,'zero area')
    CALL check(rate%Total==0.0_DP,'no energy through closed area')
  END SUBROUTINE

  SUBROUTINE compare(analytic,numeric,label,column)
    REAL(DP), INTENT(IN) :: analytic(:),numeric(:)
    CHARACTER(*), INTENT(IN) :: label
    INTEGER, INTENT(IN) :: column
    REAL(DP) :: err(SIZE(analytic)),atol
    atol=1.0E-3_DP
    IF (column==1) atol=1.0E-6_DP
    err=ABS(analytic-numeric)/(atol+2.0E-5_DP*MAX(ABS(analytic),ABS(numeric)))
    maxScaledError=MAX(maxScaledError,MAXVAL(err))
    IF (.NOT.ALL(err<=1.0_DP)) THEN
      WRITE(*,*) 'FAIL: ',label,' column ',column
      WRITE(*,*) 'Analytic: ',analytic
      WRITE(*,*) 'Numeric : ',numeric
      WRITE(*,*) 'Scaled discrepancies: ',err
      STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE close(a,b,tol,label)
    REAL(DP), INTENT(IN) :: a,b,tol
    CHARACTER(*), INTENT(IN) :: label
    IF (ABS(a-b)>tol*MAX(1.0_DP,ABS(a),ABS(b))) THEN
      WRITE(*,*) 'FAIL: ',label,' actual=',a,' expected=',b
      STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE ok(status,label)
    INTEGER(I4B), INTENT(IN) :: status
    CHARACTER(*), INTENT(IN) :: label
    IF (status/=EnergyBalanceOK) THEN
      WRITE(*,*) 'FAIL: ',label,' status=',status
      STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.condition) THEN
      WRITE(*,*) 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestEnergyBalance
