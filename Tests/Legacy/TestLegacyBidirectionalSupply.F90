PROGRAM TestLegacyBidirectionalSupply
  USE runtime, ONLY: DP,I4B,LegacyBidirectionalSupply,ValidLegacyBidirectionalSupply, &
    LegacySupplyTotals,s,sp10,muaq,secyr,LegacyBidirectionalSupplyCoefficient
  IMPLICIT NONE
  INTEGER(I4B), PARAMETER :: nc=4
  REAL(DP), PARAMETER :: coeff=0.1_DP
  REAL(DP) :: nu(nc), c(nc), r, dr, dc, cap, x(nc), xp(nc), xm(nc), deriv(nc)
  REAL(DP) :: rp, rm, h, errmax, fd
  REAL(DP) :: coefficient_year,r_year,dr_year,dc_year
  LOGICAL :: mask(nc)
  INTEGER(I4B) :: ilim,i

  ! The mask excludes water; negative stoichiometry consumes Fe(III)
  ! on dissolution; positive stoichiometry consumes Fe(II) on precipitation.
  nu = [1.0_DP,-2.0_DP,1.0_DP,0.0_DP]
  mask = [.FALSE.,.TRUE.,.TRUE.,.TRUE.]
  c = [55.5_DP,2.0E-4_DP,3.0E-3_DP,1.0_DP]
  CALL check(ValidLegacyBidirectionalSupply(1.0E-9_DP,1.0E-5_DP),'valid D/L')
  CALL check(.NOT. ValidLegacyBidirectionalSupply(1.0E-9_DP,0.0_DP),'reject zero length')
  CALL check(.NOT. ValidLegacyBidirectionalSupply(-1.0E-9_DP,1.0E-5_DP),'reject negative D')

  ! Check the actual shared coefficient used by reactionTope and jacminTope.
  ! The legacy rate constants are annual, even though D is specified per second.
  coefficient_year=LegacyBidirectionalSupplyCoefficient(1.0E-9_DP,1.0E-5_DP)
  CALL check(ABS(coefficient_year/3153600.0_DP-1.0_DP)<1.0E-14_DP,'SI to legacy annual supply')
  CALL check(ABS(LegacyBidirectionalSupplyCoefficient(1.0E-10_DP,1.0E-5_DP)/ &
    315360.0_DP-1.0_DP)<1.0E-14_DP,'tenfold lower SI supply')
  DO i=-1,1,2
    CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,REAL(i,DP),r,dr,dc,ilim)
    CALL LegacyBidirectionalSupply(nc,c,nu,mask,coefficient_year,REAL(i,DP)*secyr, &
      r_year,dr_year,dc_year,ilim)
    CALL check(ABS(r_year/secyr-r)<1.0E-14_DP,'mixed rate time-unit invariance')
    CALL check(ABS(dr_year-dr)<1.0E-14_DP,'surface Jacobian time-unit invariance')
    CALL check(ABS(dc_year/secyr-dc)<1.0E-14_DP,'supply Jacobian time-unit invariance')
  END DO
  WRITE(*,*) 'PASS: SI diffusivity converted to legacy annual rate units.'

  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,-1.0_DP,r,dr,dc,ilim)
  cap = coeff*c(2)/2.0_DP
  CALL check(ilim==2 .AND. r<0.0_DP .AND. dc<0.0_DP,'dissolution consumes Fe(III)')
  CALL check(ABS(r+cap/(1.0_DP+cap))<1.0E-15_DP,'reverse harmonic cap')
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,1.0_DP,r,dr,dc,ilim)
  cap = coeff*c(3)
  CALL check(ilim==3 .AND. r>0.0_DP .AND. dc>0.0_DP,'precipitation consumes Fe(II)')
  CALL check(ABS(r-cap/(1.0_DP+cap))<1.0E-15_DP,'forward harmonic cap')

  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,1.0E-16_DP,r,dr,dc,ilim)
  CALL check(ABS(dr-1.0_DP)<1.0E-10_DP,'positive equilibrium slope')
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,-1.0E-16_DP,r,dr,dc,ilim)
  CALL check(ABS(dr-1.0_DP)<1.0E-10_DP,'negative equilibrium slope')
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,0.0_DP,r,dr,dc,ilim)
  CALL check(r==0.0_DP .AND. dr==1.0_DP .AND. dc==0.0_DP,'exact equilibrium')

  c(2)=1.0E-80_DP
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,-1.0_DP,r,dr,dc,ilim)
  CALL check(ilim==2 .AND. ABS(r/(-5.0E-82_DP)-1.0_DP)<1.0E-14_DP,'trace Fe(III) supply')
  CALL check(ABS(dc+0.05_DP)<1.0E-14_DP,'trace Fe(III) supply derivative')
  c(2)=0.0_DP
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,-1.0_DP,r,dr,dc,ilim)
  CALL check(r==0.0_DP .AND. dr==0.0_DP .AND. dc==0.0_DP,'zero concentration branch')
  c(2)=-1.0E-8_DP
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,coeff,-1.0_DP,r,dr,dc,ilim)
  CALL check(r==0.0_DP .AND. dc==0.0_DP,'negative total clipped')
  CALL LegacyBidirectionalSupply(nc,c,nu,mask,0.0_DP,1.0_DP,r,dr,dc,ilim)
  CALL check(r==0.0_DP .AND. dr==0.0_DP .AND. dc==0.0_DP,'zero diffusivity')
  CALL LegacyBidirectionalSupply(nc,c,nu,[.FALSE.,.FALSE.,.FALSE.,.FALSE.],coeff, &
    -1.0_DP,r,dr,dc,ilim)
  CALL check(ilim==0 .AND. r==-1.0_DP .AND. dr==1.0_DP,'no eligible reactant')

  ! Deterministic active set at a tie.
  c=[55.5_DP,1.0E-3_DP,1.0E-3_DP,1.0_DP]
  CALL LegacyBidirectionalSupply(nc,c,[1.0_DP,1.0_DP,1.0_DP,0.0_DP],mask,coeff, &
    1.0_DP,r,dr,dc,ilim)
  CALL check(ilim==2,'first minimum at tie')

  ! Verify the current-total adapter separately, including a stale s:
  ! component 2 = its primary + 2 * secondary, component 3 = primary + secondary.
  ALLOCATE(s(nc,1,1,1),sp10(nc+1,1,1,1),muaq(1,nc))
  sp10(:,1,1,1)=[55.5_DP,0.1_DP,0.2_DP,0.3_DP,0.4_DP]
  muaq(1,:)=[0.0_DP,2.0_DP,1.0_DP,0.0_DP]
  s(:,1,1,1)=-7.0_DP
  CALL LegacySupplyTotals(nc,1_I4B,1_I4B,1_I4B,1_I4B,.FALSE.,c)
  CALL check(MAXVAL(ABS(c-[55.5_DP,0.9_DP,0.6_DP,0.3_DP]))<1.0E-14_DP, &
    'standalone totals do not use stale s')
  CALL LegacySupplyTotals(nc,1_I4B,1_I4B,1_I4B,1_I4B,.TRUE.,c)
  CALL check(ALL(c==-7.0_DP),'assembled totals use s')
  DEALLOCATE(s,sp10,muaq)

  ! Independent finite differences of total concentrations, affinity,
  ! kinetic prefactor, and the full area-weighted mixed rate. Exercise
  ! different limiting components and cross-component secondary derivatives.
  h=1.0E-5_DP
  errmax=0.0_DP
  DO i=1,2
    x=LOG([55.5_DP,2.0E-4_DP,3.0E-3_DP,1.0E-2_DP])
    IF (i==2) x(3)=x(3)+2.0_DP
    CALL test_full_jacobian(x,h,errmax)
  END DO
  CALL check(errmax<5.0E-7_DP,'full logarithmic Jacobian finite differences')
  WRITE(*,'(A,ES12.4)') 'Maximum scaled full rate Jacobian error: ',errmax
  WRITE(*,*) 'PASS: bidirectional supply, equilibrium slopes, trace reactant, current totals and Jacobian.'

CONTAINS

  SUBROUTINE check(ok,label)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: label
    IF (.NOT.ok) THEN
      WRITE(*,*) 'FAIL: ',label
      ERROR STOP 1
    END IF
  END SUBROUTINE

  SUBROUTINE full_rate(logm,rate,jac)
    REAL(DP), INTENT(IN) :: logm(nc)
    REAL(DP), INTENT(OUT) :: rate,jac(nc)
    REAL(DP), PARAMETER :: area=3.0_DP
    REAL(DP) :: m(nc),tot(nc),fj(nc,nc),sec,pref,omega,raw,draw(nc),mixed,a,b
    INTEGER :: k,j
    m=EXP(logm)
    ! Independent synthetic aqueous closure, with one complex containing
    ! Fe(III) and Fe(II). fj(i,j) follows CrunchTope's derivative ordering.
    sec=100.0_DP*m(2)*m(3)
    tot=m
    tot(2:3)=tot(2:3)+sec
    fj=0.0_DP
    DO k=1,nc
      fj(k,k)=m(k)
    END DO
    fj(2:3,2:3)=fj(2:3,2:3)+sec
    ! A moderate reference lnK puts the two test states on opposite branches.
    omega=EXP(DOT_PRODUCT(nu,logm)-16.0_DP)
    pref=0.04_DP*EXP(-0.2_DP*logm(4))
    raw=pref*(omega-1.0_DP)
    draw=pref*omega*nu
    draw(4)=draw(4)-0.2_DP*raw
    CALL LegacyBidirectionalSupply(nc,tot,nu,mask,coeff,raw,mixed,a,b,j)
    rate=area*mixed
    jac=area*a*draw
    IF (j/=0) jac=jac+area*b*fj(:,j)
  END SUBROUTINE

  SUBROUTINE test_full_jacobian(logm,delta,maxerr)
    REAL(DP), INTENT(IN) :: logm(nc),delta
    REAL(DP), INTENT(INOUT) :: maxerr
    REAL(DP) :: plus(nc),minus(nc),jac(nc),dummy(nc),val,hi,lo,fdval
    INTEGER :: k
    CALL full_rate(logm,val,jac)
    DO k=1,nc
      plus=logm
      minus=logm
      plus(k)=plus(k)+delta
      minus(k)=minus(k)-delta
      CALL full_rate(plus,hi,dummy)
      CALL full_rate(minus,lo,dummy)
      fdval=(hi-lo)/(2.0_DP*delta)
      maxerr=MAX(maxerr,ABS(jac(k)-fdval)/MAX(1.0E-12_DP,ABS(jac(k)),ABS(fdval)))
    END DO
  END SUBROUTINE
END PROGRAM TestLegacyBidirectionalSupply
