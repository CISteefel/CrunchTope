PROGRAM TestMultiphaseDiffusion
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE MultiphaseDiffusion
  IMPLICIT NONE
  TYPE(BulkDiffusionProperties) :: prop,plus,minus
  TYPE(DiffusionFaceConductance) :: face,facePlus,faceMinus,reversed
  TYPE(DarcyFaceGeometry) :: geometry,geometryReverse
  INTEGER(I4B) :: ierr
  REAL(DP), PARAMETER :: phi=0.35_DP, sg=0.30_DP, sw=1.0_DP-sg
  REAL(DP), PARAMETER :: da=1.0E-9_DP, dg=2.1E-5_DP, h=1.0E-6_DP
  REAL(DP), PARAMETER :: al=0.02_DP, at=0.002_DP
  REAL(DP) :: q(3),normal(3),deltaQ(3),gradQ(3),unused(3),disp,dispPlus,dispMinus
  REAL(DP) :: bl,br,deltaBL,deltaBR,expected,rl(3),rr(3),deltaL(3),deltaR(3)
  REAL(DP) :: rate(3),ratePlus(3),rateMinus(3),rateReverse(3),deltaRate(3)
  REAL(DP) :: stoich(3,4),componentRate(4),etaLeft,etaRight

  ! Compare BOTH legacy MQ expressions, directly.
  CALL EvaluateMillingtonQuirk(phi,sw,da,prop,ierr)
  CALL ok(ierr,'aqueous MQ')
  CALL close(prop%Coefficient,da*phi**(4.0_DP/3.0_DP)*sw**(10.0_DP/3.0_DP), &
             1.0E-12_DP,'coeff.F90 bulk MQ')
  CALL EvaluateMillingtonQuirk(phi,sg,dg,prop,ierr)
  CALL ok(ierr,'gas MQ')
  CALL close(prop%Coefficient,phi*sg*(phi**(1.0_DP/3.0_DP)*sg**(7.0_DP/3.0_DP)*dg), &
             1.0E-12_DP,'gasdiff.F90 bulk MQ')

  CALL EvaluateMillingtonQuirk(phi+h,sg,dg,plus,ierr)
  CALL ok(ierr,'phi +')
  CALL EvaluateMillingtonQuirk(phi-h,sg,dg,minus,ierr)
  CALL ok(ierr,'phi -')
  CALL close(prop%dCoefficient_dPorosity,(plus%Coefficient-minus%Coefficient)/(2*h), &
             1.0E-7_DP,'MQ porosity slope')
  CALL EvaluateMillingtonQuirk(phi,sg+h,dg,plus,ierr)
  CALL ok(ierr,'sat +')
  CALL EvaluateMillingtonQuirk(phi,sg-h,dg,minus,ierr)
  CALL ok(ierr,'sat -')
  CALL close(prop%dCoefficient_dSaturation,(plus%Coefficient-minus%Coefficient)/(2*h), &
             1.0E-7_DP,'MQ saturation slope')
  CALL EvaluateMillingtonQuirk(phi,sg,dg*(1+h),plus,ierr)
  CALL ok(ierr,'D +')
  CALL EvaluateMillingtonQuirk(phi,sg,dg*(1-h),minus,ierr)
  CALL ok(ierr,'D -')
  CALL close(prop%dCoefficient_dMolecular,(plus%Coefficient-minus%Coefficient)/(2*h*dg), &
             1.0E-7_DP,'MQ molecular diffusivity slope')
  CALL EvaluateMillingtonQuirk(phi,0.0_DP,dg,prop,ierr)
  CALL ok(ierr,'vanished gas')
  CALL check(prop%Coefficient == 0.0_DP .AND. prop%dCoefficient_dSaturation == 0.0_DP,'zero S')
  CALL EvaluateMillingtonQuirk(0.0_DP,sg,dg,prop,ierr)
  CALL ok(ierr,'zero porosity')
  CALL check(prop%Coefficient == 0.0_DP .AND. prop%dCoefficient_dPorosity == 0.0_DP,'zero phi')
  CALL EvaluateMillingtonQuirk(phi,1.0_DP,da,prop,ierr)
  CALL ok(ierr,'fully saturated')
  CALL close(prop%Coefficient,da*phi**(4.0_DP/3.0_DP),1.0E-12_DP,'single phase')
  CALL EvaluateMillingtonQuirk(phi,-0.01_DP,da,prop,ierr)
  CALL check(ierr /= MultiphaseDiffusionOK,'invalid saturation rejected')

  ! Dispersion: normal tensor diagonal, using phase Darcy velocity.
  q=[3.0E-6_DP,4.0E-6_DP,0.0_DP]
  normal=[1.0_DP,0.0_DP,0.0_DP]
  deltaQ=[-2.0E-6_DP,1.0E-6_DP,3.0E-6_DP]
  CALL EvaluateNormalDispersion(phi,sw,q,normal,al,at,disp,gradQ,ierr)
  CALL ok(ierr,'dispersion')
  CALL close(disp,5.0E-6_DP*(at+(al-at)*0.36_DP),1.0E-12_DP,'normal dispersion')
  CALL EvaluateNormalDispersion(phi,sw,q+h*deltaQ,normal,al,at,dispPlus,unused,ierr)
  CALL ok(ierr,'dispersion +')
  CALL EvaluateNormalDispersion(phi,sw,q-h*deltaQ,normal,al,at,dispMinus,unused,ierr)
  CALL ok(ierr,'dispersion -')
  CALL close(DOT_PRODUCT(gradQ,deltaQ),(dispPlus-dispMinus)/(2*h),1.0E-7_DP,'dispersion slope')
  CALL EvaluateNormalDispersion(phi,0.0_DP,q,normal,al,at,disp,gradQ,ierr)
  CALL ok(ierr,'absent phase dispersion')
  CALL check(disp == 0.0_DP .AND. ALL(gradQ == 0.0_DP),'absent phase')
  CALL EvaluateNormalDispersion(phi,sw,0*q,normal,al,at,disp,gradQ,ierr)
  CALL ok(ierr,'stagnant dispersion')
  CALL check(disp == 0.0_DP .AND. ALL(gradQ == 0.0_DP),'stagnation')

  ! Unequal cell half widths. Aqueous B = D_bulk * kg solvent/m3 liquid.
  geometry=DarcyFaceGeometry(2.0_DP,0.10_DP,0.30_DP,0.0_DP)
  CALL EvaluateMillingtonQuirk(phi,sw,da,prop,ierr)
  CALL ok(ierr,'aqueous left')
  bl=prop%Coefficient*997.0_DP
  CALL EvaluateMillingtonQuirk(0.55_DP,0.9_DP,da,prop,ierr)
  CALL ok(ierr,'aqueous right')
  br=prop%Coefficient*990.0_DP
  CALL ComputeDiffusionConductance(geometry,bl,br,face,ierr)
  CALL ok(ierr,'aqueous conductance')
  expected=geometry%Area/(geometry%LeftDistance/bl+geometry%RightDistance/br)
  CALL close(face%Conductance,expected,1.0E-12_DP,'resistance weighting')
  rl=[0.2_DP,0.05_DP,-0.15_DP] ! signed chemical-component totals of mobile solutes
  rr=[0.1_DP,0.10_DP,-0.20_DP]
  deltaL=[0.06_DP,-0.04_DP,0.01_DP]
  deltaR=[-0.03_DP,0.02_DP,0.03_DP]
  deltaBL=0.7_DP*bl
  deltaBR=-0.3_DP*br
  CALL EvaluateDiffusiveRates(face,rl,rr,rate,ierr)
  CALL ok(ierr,'aqueous rates')
  CALL close(rate(1),expected*(rl(1)-rr(1)),1.0E-12_DP,'aqueous mol/s')
  geometryReverse=DarcyFaceGeometry(geometry%Area,geometry%RightDistance,geometry%LeftDistance,0.0_DP)
  CALL ComputeDiffusionConductance(geometryReverse,br,bl,reversed,ierr)
  CALL ok(ierr,'reversed face')
  CALL EvaluateDiffusiveRates(reversed,rr,rl,rateReverse,ierr)
  CALL ok(ierr,'reversed rates')
  CALL check(MAXVAL(ABS(rateReverse+rate)) <= 1.0E-12_DP*MAXVAL(ABS(rate)), 'face conservation')
  CALL EvaluateDiffusiveRatesDifferential(face,rl,rr,deltaBL,deltaBR,deltaL,deltaR,deltaRate,ierr)
  CALL ok(ierr,'face differential')
  CALL ComputeDiffusionConductance(geometry,bl+h*deltaBL,br+h*deltaBR,facePlus,ierr)
  CALL ok(ierr,'B +')
  CALL ComputeDiffusionConductance(geometry,bl-h*deltaBL,br-h*deltaBR,faceMinus,ierr)
  CALL ok(ierr,'B -')
  CALL EvaluateDiffusiveRates(facePlus,rl+h*deltaL,rr+h*deltaR,ratePlus,ierr)
  CALL ok(ierr,'rates +')
  CALL EvaluateDiffusiveRates(faceMinus,rl-h*deltaL,rr-h*deltaR,rateMinus,ierr)
  CALL ok(ierr,'rates -')
  CALL check(MAXVAL(ABS(deltaRate-(ratePlus-rateMinus)/(2*h))) <= &
             1.0E-7_DP*MAXVAL(ABS(deltaRate)),'face rate slope')

  ! Gas: common coefficient, normalized molecular mole fractions.
  ! Unequal molar density does NOT drive diffusion at unchanged composition.
  etaLeft=40.0_DP
  etaRight=80.0_DP
  CALL EvaluateMillingtonQuirk(phi,sg,dg,prop,ierr)
  CALL ok(ierr,'gas left')
  bl=prop%Coefficient*etaLeft
  CALL EvaluateMillingtonQuirk(0.55_DP,0.20_DP,dg,prop,ierr)
  CALL ok(ierr,'gas right')
  br=prop%Coefficient*etaRight
  CALL ComputeDiffusionConductance(geometry,bl,br,face,ierr)
  CALL ok(ierr,'gas conductance')
  rl=[0.2_DP,0.3_DP,0.5_DP]
  rr=[0.1_DP,0.6_DP,0.3_DP]
  CALL EvaluateDiffusiveRates(face,rl,rl,rate,ierr)
  CALL ok(ierr,'uniform gas composition')
  CALL check(ALL(rate == 0.0_DP),'no pressure-gradient-driven gas molecular diffusion')
  CALL EvaluateDiffusiveRates(face,rl,rr,rate,ierr)
  CALL ok(ierr,'gas species rates')
  CALL check(ABS(SUM(rate)) <= 1.0E-12_DP*MAXVAL(ABS(rate)),'zero net molar diffusion')
  ! Demonstration only: species x component signed stoichiometry.
  stoich=0.0_DP
  stoich(1,1)=1.0_DP
  stoich(2,2)=1.0_DP
  stoich(3,3)=1.0_DP
  stoich(3,4)=-2.0_DP
  CALL MapSpeciesDiffusiveRates(rate,stoich,componentRate,ierr)
  CALL ok(ierr,'component mapping')
  CALL close(componentRate(4),-2.0_DP*rate(3),1.0E-12_DP,'signed component mapping')
  CALL ComputeDiffusionConductance(geometry,bl,0.0_DP,face,ierr)
  CALL ok(ierr,'gas phase disappears')
  CALL check(.NOT. face%IsOpen,'blocked diffusion')
  CALL EvaluateDiffusiveRates(face,rl,rr,rate,ierr)
  CALL ok(ierr,'no gas flux')
  CALL check(ALL(rate == 0.0_DP),'no gas diffusion through absent phase')
  geometry%RightDistance=0.0_DP
  CALL ComputeDiffusionConductance(geometry,bl,0.0_DP,face,ierr)
  CALL ok(ierr,'Dirichlet boundary half width')
  CALL close(face%Conductance,geometry%Area*bl/geometry%LeftDistance,1.0E-12_DP,'boundary conductance')
  CALL close(face%dConductance_dBLeft,geometry%Area/geometry%LeftDistance,1.0E-12_DP,'boundary slope')
  CALL check(face%dConductance_dBRight == 0.0_DP,'ignore reservoir coefficient')
  WRITE(*,'(A)') 'PASS: legacy MQ, dispersion, face conservation, gas molar closure, component mapping and analytic derivatives.'

CONTAINS
  SUBROUTINE check(condition,label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT. condition) THEN
      WRITE(*,'(2A)') 'FAIL: ',label
      STOP 1
    END IF
  END SUBROUTINE
  SUBROUTINE ok(status,label)
    INTEGER(I4B), INTENT(IN) :: status
    CHARACTER(*), INTENT(IN) :: label
    CALL check(status == MultiphaseDiffusionOK,label)
  END SUBROUTINE
  SUBROUTINE close(actual,wanted,tolerance,label)
    REAL(DP), INTENT(IN) :: actual,wanted,tolerance
    CHARACTER(*), INTENT(IN) :: label
    IF (ABS(actual-wanted) > tolerance*MAX(ABS(actual),ABS(wanted),1.0E-30_DP)) THEN
      WRITE(*,*) 'FAIL: ',label,actual,wanted
      STOP 1
    END IF
  END SUBROUTINE
END PROGRAM TestMultiphaseDiffusion
