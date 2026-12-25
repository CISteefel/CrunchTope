PROGRAM TestMultiphaseResidual
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseResidual
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry,DarcyPhaseState,PhaseDarcyFlux, &
       FaceTransmissibility,ComputeFaceTransmissibility,EvaluatePhaseDarcyFlux, &
       EvaluatePhaseComponentAdvection,MultiphaseFluxOK
  USE MultiphaseDiffusion, ONLY: BulkDiffusionProperties,DiffusionFaceConductance, &
       EvaluateMillingtonQuirk,ComputeDiffusionConductance,EvaluateDiffusiveRates, &
       MapSpeciesDiffusiveRates,MultiphaseDiffusionOK
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: nc=3
  REAL(DP), PARAMETER :: phi=0.33_DP,sg=0.22_DP,dtSec=100.0_DP,vol=0.4_DP
  REAL(DP), PARAMETER :: h=1.0E-5_DP
  REAL(DP) :: tw(nc),tg(nc),stored(nc),mobile(nc),total(nc),accepted(nc),zero(nc)
  REAL(DP) :: dTw(nc),dTg(nc),dStored(nc),dMobile(nc),dTotal(nc),dPhi,dSg
  REAL(DP) :: mp(nc),mm(nc),tp(nc),tm(nc),rp(nc),rm(nc),dr(nc),res(nc)
  REAL(DP) :: outward(nc),transfer(nc),external(nc)
  REAL(DP) :: dOutward(nc),dTransfer(nc),dExternal(nc)
  REAL(DP) :: oldL(nc),oldR(nc),newL(nc),newR(nc),resL(nc),resR(nc)
  REAL(DP) :: outL(nc),outR(nc),wAdv(nc),gAdv(nc),wDiff(nc),gDiff(nc),faceRate(nc)
  REAL(DP) :: twL(nc),twR(nc),tgL(nc),tgR(nc),yL(2),yR(2),speciesRate(2),stoich(2,nc)
  REAL(DP) :: phiL,phiR,sgL,sgR,volL,volR,densityL,densityR,bL,bR
  TYPE(DarcyFaceGeometry) :: geo
  TYPE(FaceTransmissibility) :: trans
  TYPE(DarcyPhaseState) :: wl,wr,gl,gr
  TYPE(PhaseDarcyFlux) :: flux
  TYPE(BulkDiffusionProperties) :: props
  TYPE(DiffusionFaceConductance) :: conductance
  INTEGER(I4B) :: ierr

  zero=0.0_DP
  ! Components in illustrative chemical basis, e.g. H2O, CO2, a
  ! signed proton-like component. Not elemental totals.
  tw=[55500.0_DP,10.0_DP,-2.0_DP]
  tg=[30.0_DP,40.0_DP,0.0_DP]
  stored=[0.0_DP,0.7_DP,-0.1_DP]

  ! Virtual gas concentration must not count as inventory at S_g=0.
  CALL EvaluateComponentInventory(phi,0.0_DP,tw,tg,stored,mobile,total,ierr)
  CALL ok(ierr,'liquid-only inventory')
  CALL near(mobile,phi*tw,1.0E-12_DP,1.0E-12_DP,'no virtual gas storage')
  accepted=total

  ! Manufactured redistribution in a closed cell: rearrange the same
  ! total component moles between phases. No interphase source allowed.
  CALL EvaluateComponentInventory(phi,sg,(tw-sg*tg)/(1.0_DP-sg),tg,stored,mobile,total,ierr)
  CALL ok(ierr,'gas appearance')
  CALL near(total,accepted,1.0E-12_DP,1.0E-12_DP,'phase redistribution conserves inventory')
  CALL EvaluateCellResidual(vol,dtSec,total,accepted,zero,zero,zero,res,ierr)
  CALL ok(ierr,'closed cell')
  CALL near(res,zero,0.0_DP,1.0E-12_DP,'zero residual under redistribution')

  ! Accepted inventory uses its own porosity. Do not multiply the old
  ! state by the new porosity or saturation.
  CALL EvaluateComponentInventory(0.29_DP,0.07_DP,tw,tg,stored,mobile,accepted,ierr)
  CALL ok(ierr,'old inventory')
  CALL EvaluateComponentInventory(phi,sg,tw,tg,stored,mobile,total,ierr)
  CALL ok(ierr,'new inventory')
  CALL EvaluateCellResidual(vol,dtSec,total,accepted,zero,zero,zero,res,ierr)
  CALL ok(ierr,'porosity change')
  CALL near(res,vol/dtSec*(phi*((1-sg)*tw+sg*tg)- &
       0.29_DP*(0.93_DP*tw+0.07_DP*tg)),1.0E-12_DP,1.0E-12_DP,'accepted-state storage')

  ! Mineral/kinetic transfer: positive supplies modeled reservoirs,
  ! negative consumes them. Injection is a separate integrated source.
  transfer=[-1.2_DP,0.07_DP,-0.004_DP]
  external=[0.01_DP,-0.001_DP,0.002_DP]
  outward=[0.005_DP,0.003_DP,-0.001_DP]
  CALL EvaluateCellResidual(vol,dtSec,accepted+dtSec*(transfer+(external-outward)/vol), &
       accepted,outward,transfer,external,res,ierr)
  CALL ok(ierr,'reaction/source/flow balance')
  CALL near(res,zero,0.0_DP,1.0E-12_DP,'source and sink signs')

  ! Equilibrium sorption represented as storage, not again as transfer.
  CALL EvaluateComponentInventory(phi,sg,tw,tg,stored,mobile,accepted,ierr)
  CALL ok(ierr,'old sorption')
  CALL EvaluateComponentInventory(phi,sg,tw-[0.0_DP,0.2_DP,0.0_DP],tg, &
       stored+[0.0_DP,phi*(1-sg)*0.2_DP,0.0_DP],mobile,total,ierr)
  CALL ok(ierr,'new sorption')
  CALL EvaluateCellResidual(vol,dtSec,total,accepted,zero,zero,zero,res,ierr)
  CALL ok(ierr,'sorption conservation')
  CALL near(res,zero,0.0_DP,1.0E-12_DP,'no double-counted sorption')

  ! Directional derivative of the actual accumulation + flux + source row.
  dPhi=0.04_DP
  dSg=0.1_DP
  dTw=[120.0_DP,2.0_DP,0.1_DP]
  dTg=[4.0_DP,-2.0_DP,1.0_DP]
  dStored=[0.0_DP,-0.3_DP,0.03_DP]
  dOutward=[0.02_DP,-0.01_DP,0.005_DP]
  dTransfer=[-0.01_DP,0.005_DP,0.002_DP]
  dExternal=[0.001_DP,-0.003_DP,0.002_DP]
  CALL EvaluateComponentInventoryDifferential(phi,sg,tw,tg,dPhi,dSg,dTw,dTg,dStored,dMobile,dTotal,ierr)
  CALL ok(ierr,'inventory differential')
  CALL EvaluateComponentInventory(phi+h*dPhi,sg+h*dSg,tw+h*dTw,tg+h*dTg, &
       stored+h*dStored,mp,tp,ierr)
  CALL ok(ierr,'inventory plus')
  CALL EvaluateComponentInventory(phi-h*dPhi,sg-h*dSg,tw-h*dTw,tg-h*dTg, &
       stored-h*dStored,mm,tm,ierr)
  CALL ok(ierr,'inventory minus')
  CALL near(dMobile,(mp-mm)/(2*h),1.0E-7_DP,1.0E-8_DP,'mobile derivative')
  CALL near(dTotal,(tp-tm)/(2*h),1.0E-7_DP,1.0E-8_DP,'total derivative')
  CALL EvaluateCellResidualDifferential(vol,dtSec,dTotal,dOutward,dTransfer,dExternal,dr,ierr)
  CALL ok(ierr,'residual differential')
  CALL EvaluateCellResidual(vol,dtSec,tp,accepted,outward+h*dOutward, &
       transfer+h*dTransfer,external+h*dExternal,rp,ierr)
  CALL ok(ierr,'residual plus')
  CALL EvaluateCellResidual(vol,dtSec,tm,accepted,outward-h*dOutward, &
       transfer-h*dTransfer,external-h*dExternal,rm,ierr)
  CALL ok(ierr,'residual minus')
  CALL near(dr,(rp-rm)/(2*h),1.0E-7_DP,1.0E-8_DP,'whole row derivative')
  CALL EvaluateComponentInventoryDifferential(phi,0.0_DP,tw,tg,0.0_DP,1.0_DP, &
       zero,zero,zero,dMobile,dTotal,ierr)
  CALL ok(ierr,'incipient gas differential')
  CALL near(dMobile,phi*(tg-tw),1.0E-12_DP,1.0E-12_DP,'incipient gas saturation derivative')

  ! Two-cell integration with the existing Darcy and diffusion kernels,
  ! unequal pore states and cell volumes, countercurrent phase flow.
  phiL=0.30_DP
  phiR=0.45_DP
  sgL=0.20_DP
  sgR=0.40_DP
  volL=0.4_DP
  volR=0.8_DP
  twL=[55500.0_DP,9.0_DP,-2.0_DP]
  twR=[55450.0_DP,3.0_DP,-1.0_DP]
  yL=[0.2_DP,0.8_DP]
  yR=[0.4_DP,0.6_DP]
  ! Gas species 1 maps to the water component; species 2 to CO2.
  stoich=0.0_DP
  stoich(1,1)=1.0_DP
  stoich(2,2)=1.0_DP
  densityL=80.0_DP ! gas molar density, mol/m^3
  densityR=90.0_DP
  tgL=densityL*MATMUL(yL,stoich)
  tgR=densityR*MATMUL(yR,stoich)
  geo=DarcyFaceGeometry(2.0_DP,0.1_DP,0.2_DP,0.0_DP)
  CALL ComputeFaceTransmissibility(geo,1.0E-13_DP,2.0E-13_DP,trans,ierr)
  CALL check(ierr == MultiphaseFluxOK,'face transmissibility')
  wl%PressureAbsPa=2.0E5_DP
  wl%RelativePermeability=0.5_DP
  wl%Fluid%MassDensity=1000.0_DP
  wl%Fluid%DynamicViscosity=1.0E-3_DP
  wr=wl
  wr%PressureAbsPa=1.9E5_DP
  CALL EvaluatePhaseDarcyFlux(geo,trans,wl,wr,flux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'liquid Darcy')
  CALL EvaluatePhaseComponentAdvection(flux,twL,twR,wAdv,ierr)
  CALL check(ierr == MultiphaseFluxOK,'liquid advection')
  gl%PressureAbsPa=2.1E5_DP
  gl%RelativePermeability=0.1_DP
  gl%Fluid%MassDensity=3.0_DP
  gl%Fluid%DynamicViscosity=1.5E-5_DP
  gr=gl
  gr%PressureAbsPa=2.3E5_DP
  CALL EvaluatePhaseDarcyFlux(geo,trans,gl,gr,flux,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gas Darcy')
  CALL EvaluatePhaseComponentAdvection(flux,tgL,tgR,gAdv,ierr)
  CALL check(ierr == MultiphaseFluxOK,'gas advection')
  CALL check(wAdv(2)>0.0_DP .AND. gAdv(2)<0.0_DP,'countercurrent advection')

  CALL EvaluateMillingtonQuirk(phiL,1.0_DP-sgL,1.0E-9_DP,props,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'water diffusion left')
  bL=props%Coefficient*1000.0_DP
  CALL EvaluateMillingtonQuirk(phiR,1.0_DP-sgR,1.0E-9_DP,props,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'water diffusion right')
  bR=props%Coefficient*1000.0_DP
  CALL ComputeDiffusionConductance(geo,bL,bR,conductance,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'aqueous face')
  ! Aqueous diffusing solute totals; solvent H2O not a diffusing solute.
  CALL EvaluateDiffusiveRates(conductance,[0.0_DP,0.009_DP,-0.002_DP], &
       [0.0_DP,0.003_DP,-0.001_DP],wDiff,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'aqueous diffusion')
  CALL EvaluateMillingtonQuirk(phiL,sgL,2.1E-5_DP,props,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'gas diffusion left')
  bL=props%Coefficient*densityL
  CALL EvaluateMillingtonQuirk(phiR,sgR,2.1E-5_DP,props,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'gas diffusion right')
  bR=props%Coefficient*densityR
  CALL ComputeDiffusionConductance(geo,bL,bR,conductance,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'gas face')
  CALL EvaluateDiffusiveRates(conductance,yL,yR,speciesRate,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'gas molecular diffusion')
  CALL MapSpeciesDiffusiveRates(speciesRate,stoich,gDiff,ierr)
  CALL check(ierr == MultiphaseDiffusionOK,'gas component diffusion')

  CALL CombineComponentFaceRates(wAdv,gAdv,wDiff,gDiff,faceRate,ierr)
  CALL ok(ierr,'combine face fluxes')
  CALL near(faceRate,wAdv+gAdv+wDiff+gDiff,1.0E-12_DP,1.0E-12_DP,'all four contributions')
  outL=0.0_DP
  outR=0.0_DP
  CALL ScatterInternalFaceRates(faceRate,outL,outR,ierr)
  CALL ok(ierr,'internal face scatter')
  CALL check(ALL(outL+outR == 0.0_DP),'exactly conservative face pair')

  CALL EvaluateComponentInventory(phiL,sgL,twL,tgL,zero,mobile,oldL,ierr)
  CALL ok(ierr,'left accepted inventory')
  CALL EvaluateComponentInventory(phiR,sgR,twR,tgR,zero,mobile,oldR,ierr)
  CALL ok(ierr,'right accepted inventory')
  ! Manufactured updates: internal flux only, no reactions or wells.
  newL=oldL-dtSec*outL/volL
  newR=oldR-dtSec*outR/volR
  CALL EvaluateCellResidual(volL,dtSec,newL,oldL,outL,zero,zero,resL,ierr)
  CALL ok(ierr,'left cell balance')
  CALL EvaluateCellResidual(volR,dtSec,newR,oldR,outR,zero,zero,resR,ierr)
  CALL ok(ierr,'right cell balance')
  CALL near(resL,zero,0.0_DP,1.0E-11_DP,'left balance')
  CALL near(resR,zero,0.0_DP,1.0E-11_DP,'right balance')
  CALL near(volL*newL+volR*newR,volL*oldL+volR*oldR,1.0E-12_DP,1.0E-11_DP,'domain inventory conservation')

  CALL EvaluateCellResidual(vol,0.0_DP,total,accepted,zero,zero,zero,res,ierr)
  CALL check(ierr == MultiphaseResidualInvalidState,'invalid timestep rejected')
  CALL EvaluateComponentInventory(phi,-0.01_DP,tw,tg,stored,mobile,total,ierr)
  CALL check(ierr == MultiphaseResidualInvalidState,'invalid saturation rejected')
  CALL CombineComponentFaceRates(wAdv(1:2),gAdv,wDiff,gDiff,faceRate,ierr)
  CALL check(ierr == MultiphaseResidualInvalidSize,'incompatible component basis size rejected')

  WRITE(*,'(A)') 'PASS: component inventories, phase redistribution, reaction/source signs, '// &
       'analytic derivatives and two-cell advection-diffusion conservation.'

CONTAINS

  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT. condition) THEN
      WRITE(*,'(2A)') 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE check

  SUBROUTINE ok(status,label)
    INTEGER(I4B), INTENT(IN) :: status
    CHARACTER(*), INTENT(IN) :: label
    CALL check(status == MultiphaseResidualOK,label)
  END SUBROUTINE ok

  SUBROUTINE near(actual,expected,rtol,atol,label)
    REAL(DP), INTENT(IN) :: actual(:),expected(:),rtol,atol
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT. ALL(ABS(actual-expected) <= atol+rtol*MAX(ABS(actual),ABS(expected)))) THEN
      WRITE(*,'(2A)') 'FAIL: ',label
      WRITE(*,*) 'Actual  : ',actual
      WRITE(*,*) 'Expected: ',expected
      STOP 1
    END IF
  END SUBROUTINE near
END PROGRAM TestMultiphaseResidual
