PROGRAM TestMultiphaseAqueousChemistry
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAqueousChemistry
  USE FluidProperties, ONLY: LiquidReferenceState,PhaseFlowProperties,LiquidPropertyPartials, &
       EvaluateLiquidProperties,FluidPropertiesOK
  USE MultiphaseResidual, ONLY: EvaluateComponentInventory,EvaluateCellResidual, &
       EvaluateComponentInventoryDifferential,MultiphaseResidualOK
  IMPLICIT NONE

  INTEGER(I4B), PARAMETER :: nc=5,ns=3,iw=1
  REAL(DP), PARAMETER :: rho=1032.0_DP,h=1.0E-5_DP,deltaRho=2.5_DP
  REAL(DP) :: m(nc+ns),weights(nc+ns),nu(ns,nc),deltaM(nc+ns)
  REAL(DP) :: tm(nc),diffm(nc),tw(nc),tmp(nc),tmm(nc),wp(nc),wm(nc)
  REAL(DP) :: dtm(nc),dtw(nc),legacy(nc),reusedm(nc),reusedw(nc),dummyDiff(nc)
  REAL(DP) :: referenceWater,expectedXgram,soluteMassGram
  TYPE(AqueousComponentProperties) :: aq,plus,minus,pureAq
  TYPE(AqueousComponentDifferential) :: daq,dReused
  TYPE(LiquidReferenceState) :: liquidReference
  TYPE(PhaseFlowProperties) :: fluid
  TYPE(LiquidPropertyPartials) :: partials
  INTEGER(I4B) :: ierr
  INTEGER :: k
  REAL(DP), PARAMETER :: phi=0.30_DP,dtSec=100.0_DP,volume=1.0_DP
  REAL(DP) :: pureM(1),pureWt(1),nuEmpty(0,1),pureTm(1),pureDiff(1),pureTw(1)
  REAL(DP) :: mobile(1),oldInventory(1),newInventory(1),zero(1),waterRate(1),residual(1)
  REAL(DP) :: dPureTm(1),dPureTw(1),dMobile(1),dTotal(1),newDensity,newPressure

  ! Synthetic molecular/carbonate system in a signed chemical-component
  ! basis: H2O, CO2(aq), H+, Na+, Cl-; secondary HCO3-, NaCl(aq), OH-.
  weights(1:nc)=[18.01528_DP,44.0095_DP,1.00794_DP,22.98977_DP,35.453_DP]
  nu(1,:)=[1.0_DP,1.0_DP,-1.0_DP,0.0_DP,0.0_DP]
  nu(2,:)=[0.0_DP,0.0_DP,0.0_DP,1.0_DP,1.0_DP]
  nu(3,:)=[1.0_DP,0.0_DP,-1.0_DP,0.0_DP,0.0_DP]
  DO k=1,ns
    weights(nc+k)=DOT_PRODUCT(nu(k,:),weights(1:nc))
  END DO

  CALL EvaluateWaterReferenceMolality(weights(iw),referenceWater,ierr)
  CALL ok(ierr,'solvent normalization')
  CALL close(referenceWater,55.50843506_DP,1.0E-9_DP,0.0_DP,'legacy water molality')
  m=[referenceWater,0.02_DP,1.0E-5_DP,0.9_DP,0.9_DP,0.04_DP,0.1_DP,1.0E-6_DP]

  CALL EvaluateAqueousComponents(iw,m,weights,nu,rho,aq,tm,diffm,tw,ierr)
  CALL ok(ierr,'aqueous component state')
  soluteMassGram=DOT_PRODUCT(weights(2:),m(2:))
  expectedXgram=weights(iw)*referenceWater/(soluteMassGram+weights(iw)*referenceWater)
  CALL close(aq%WaterMassFraction,expectedXgram,1.0E-12_DP,1.0E-14_DP,'original xgram expression')
  CALL close(aq%WaterMassPerLiquidM3,rho*expectedXgram,1.0E-12_DP,1.0E-12_DP,'solution basis')
  CALL close(tm(iw),referenceWater+m(6)+m(8),1.0E-12_DP,1.0E-12_DP,'H2O component stoichiometry')
  CALL close(tm(2),m(2)+m(6),1.0E-12_DP,1.0E-12_DP,'carbon component')
  CALL close(tm(3),m(3)-m(6)-m(8),1.0E-12_DP,1.0E-12_DP,'signed H+ component')
  CALL check(tm(3)<0.0_DP,'negative component is allowed')
  CALL close(diffm(iw),m(6)+m(8),1.0E-12_DP,1.0E-12_DP,'exclude only free solvent diffusion')
  CALL near(diffm(2:),tm(2:),1.0E-12_DP,1.0E-12_DP,'solute diffusion coordinate')
  CALL close(0.001_DP*DOT_PRODUCT(weights(1:nc),tw),rho,1.0E-12_DP,1.0E-10_DP, &
       'complete chemical basis recovers solution mass density')

  ! Analytic derivatives of the mass factor and full component totals,
  ! including secondary stoichiometry in H2O and a density perturbation.
  deltaM=[0.0_DP,0.015_DP,1.0E-6_DP,-0.05_DP,0.03_DP,0.02_DP,-0.01_DP,1.0E-7_DP]
  CALL EvaluateAqueousComponentsDifferential(iw,aq,tm,weights,nu,deltaM,deltaRho,daq,dtm,dtw,ierr)
  CALL ok(ierr,'aqueous derivative')
  CALL EvaluateAqueousComponents(iw,m+h*deltaM,weights,nu,rho+h*deltaRho,plus, &
       tmp,dummyDiff,wp,ierr)
  CALL ok(ierr,'positive perturbation')
  CALL EvaluateAqueousComponents(iw,m-h*deltaM,weights,nu,rho-h*deltaRho,minus, &
       tmm,dummyDiff,wm,ierr)
  CALL ok(ierr,'negative perturbation')
  CALL close(daq%dWaterMassFraction,(plus%WaterMassFraction-minus%WaterMassFraction)/(2*h), &
       1.0E-7_DP,1.0E-10_DP,'xgram derivative')
  CALL near(dtm,(tmp-tmm)/(2*h),1.0E-7_DP,1.0E-9_DP,'component molality derivative')
  CALL near(dtw,(wp-wm)/(2*h),1.0E-7_DP,1.0E-7_DP,'phase-volume component derivative')
  CALL close(0.001_DP*DOT_PRODUCT(weights(1:nc),dtw),deltaRho,1.0E-10_DP,1.0E-10_DP, &
       'density derivative consistency')

  ! Legacy fjac(column,component) can be reused for ordinary components.
  ! Deliberately discard its water row; adapter must reconstruct it.
  legacy=dtm
  legacy(iw)=0.0_DP
  CALL EvaluateAqueousComponentsDifferential(iw,aq,tm,weights,nu,deltaM,deltaRho,dReused, &
       reusedm,reusedw,ierr,LegacyComponentDifferential=legacy)
  CALL ok(ierr,'reuse legacy fjac')
  CALL near(reusedm,dtm,1.0E-12_DP,1.0E-12_DP,'correct restored water derivative')
  CALL near(reusedw,dtw,1.0E-12_DP,1.0E-12_DP,'identical converted Jacobian entries')

  ! A variable free-water molality is inconsistent with 1 kg solvent.
  m(iw)=0.99_DP*referenceWater
  CALL EvaluateAqueousComponents(iw,m,weights,nu,rho,plus,tmp,dummyDiff,wp,ierr)
  CALL check(ierr == AqueousChemistryInvalidState,'reject varying solvent molality')
  deltaM(iw)=1.0_DP
  CALL EvaluateAqueousComponentsDifferential(iw,aq,tm,weights,nu,deltaM,deltaRho,dReused, &
       reusedm,reusedw,ierr)
  CALL check(ierr == AqueousChemistryInvalidState,'reject old free-water derivative')

  ! Closed fully water-saturated cell, fixed pore volume, no transport,
  ! with a small prescribed water-consuming reaction. This manufactured
  ! example isolates the pressure-storage coupling: pressure, not
  ! solvent molality, changes to satisfy the water component balance.
  ! Not a full Newton solve or a model of mineral-induced porosity.
  pureM(1)=referenceWater
  pureWt(1)=weights(iw)
  zero=0.0_DP
  waterRate(1)=-0.001_DP ! mol H2O component/m3 bulk/s
  liquidReference%PressurePa=1.0E7_DP
  liquidReference%TemperatureK=298.15_DP
  liquidReference%MassDensity=1000.0_DP
  liquidReference%IsothermalCompressibility=4.4E-10_DP
  CALL EvaluateLiquidProperties(liquidReference,liquidReference%PressurePa,298.15_DP,0.0_DP, &
       fluid,partials,ierr)
  CALL check(ierr == FluidPropertiesOK,'initial liquid state')
  CALL EvaluateAqueousComponents(1_I4B,pureM,pureWt,nuEmpty,fluid%MassDensity,pureAq, &
       pureTm,pureDiff,pureTw,ierr)
  CALL ok(ierr,'pure solvent')
  CALL check(ALL(pureDiff==0.0_DP),'no pure solvent molecular diffusion')
  CALL EvaluateComponentInventory(phi,0.0_DP,pureTw,zero,zero,mobile,oldInventory,ierr)
  CALL check(ierr == MultiphaseResidualOK,'initial water inventory')

  ! Invert the reference density law for this manufactured target.
  newDensity=liquidReference%MassDensity+dtSec*waterRate(1)/(phi*referenceWater)
  newPressure=liquidReference%PressurePa+LOG(newDensity/liquidReference%MassDensity)/ &
       liquidReference%IsothermalCompressibility
  CALL check(newPressure<liquidReference%PressurePa,'water removal reduces pressure')
  CALL EvaluateLiquidProperties(liquidReference,newPressure,298.15_DP,0.0_DP,fluid,partials,ierr)
  CALL check(ierr == FluidPropertiesOK,'reduced liquid pressure')
  CALL EvaluateAqueousComponents(1_I4B,pureM,pureWt,nuEmpty,fluid%MassDensity,pureAq, &
       pureTm,pureDiff,pureTw,ierr)
  CALL ok(ierr,'reduced water inventory at fixed molality')
  CALL EvaluateComponentInventory(phi,0.0_DP,pureTw,zero,zero,mobile,newInventory,ierr)
  CALL check(ierr == MultiphaseResidualOK,'new water inventory')
  CALL EvaluateCellResidual(volume,dtSec,newInventory,oldInventory,zero,waterRate,zero,residual,ierr)
  CALL check(ierr == MultiphaseResidualOK,'water equation')
  CALL near(residual,zero,0.0_DP,1.0E-10_DP,'pressure-driven water conservation')
  CALL EvaluateAqueousComponentsDifferential(1_I4B,pureAq,pureTm,pureWt,nuEmpty,zero, &
       partials%dDensity_dPressure,dReused,dPureTm,dPureTw,ierr)
  CALL ok(ierr,'pressure derivative of phase concentration')
  CALL EvaluateComponentInventoryDifferential(phi,0.0_DP,pureTw,zero,0.0_DP,0.0_DP, &
       dPureTw,zero,zero,dMobile,dTotal,ierr)
  CALL check(ierr == MultiphaseResidualOK,'pressure derivative of inventory')
  CALL close(dTotal(1),phi*referenceWater*fluid%MassDensity*liquidReference%IsothermalCompressibility, &
       1.0E-12_DP,1.0E-14_DP,'water-pressure Jacobian')
  WRITE(*,'(A,F12.3,A)') 'Manufactured pressure change: ',newPressure-liquidReference%PressurePa,' Pa'
  WRITE(*,'(A)') 'PASS: solvent normalization, xgram, chemical-component conversion, '// &
       'legacy Jacobian reuse and water-pressure coupling.'

CONTAINS
  SUBROUTINE ok(status,label)
    INTEGER(I4B), INTENT(IN) :: status
    CHARACTER(*), INTENT(IN) :: label
    CALL check(status==AqueousChemistryOK,label)
  END SUBROUTINE
  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT. condition) THEN
      WRITE(*,'(2A)') 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE close(actual,expected,rtol,atol,label)
    REAL(DP), INTENT(IN) :: actual,expected,rtol,atol
    CHARACTER(*), INTENT(IN) :: label
    CALL near([actual],[expected],rtol,atol,label)
  END SUBROUTINE
  SUBROUTINE near(actual,expected,rtol,atol,label)
    REAL(DP), INTENT(IN) :: actual(:),expected(:),rtol,atol
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT. ALL(ABS(actual-expected)<=atol+rtol*MAX(ABS(actual),ABS(expected)))) THEN
      WRITE(*,'(2A)') 'FAIL: ',label
      WRITE(*,*) 'Actual:   ',actual
      WRITE(*,*) 'Expected: ',expected
      STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseAqueousChemistry
