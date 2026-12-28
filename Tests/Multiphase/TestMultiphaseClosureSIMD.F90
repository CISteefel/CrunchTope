PROGRAM TestMultiphaseClosureSIMD
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseCellChemistry
  IMPLICIT NONE
  INTEGER :: n,j,k,mode
  INTEGER(I4B) :: ierr
  REAL(DP), PARAMETER :: coef=0.017_DP,neutralI=1.0E-20_DP,h=1.0E-5_DP
  REAL(DP) :: dLi,dAw,r(2),rs(2),bound(2),fd(2),err,maxErr
  REAL(DP), ALLOCATABLE :: m(:),z(:),dm(:)
  LOGICAL, ALLOCATABLE :: mask(:)
  TYPE(ChemicalClosureState) :: c,cp,cm,bad
  INTEGER, PARAMETER :: sizes(4)=[1,7,49,513]
  maxErr=0.0_DP

  DO k=1,SIZE(sizes)
    n=sizes(k)
    ALLOCATE(m(n),z(n),dm(n),mask(n))
    DO j=1,n
      m(j)=0.02_DP*10.0_DP**(-MOD(j,15))
      IF (MOD(j,5)==0) m(j)=1.0E-80_DP
      z(j)=REAL(MOD(j,7)-3,DP)
      mask(j)=j/=1 .AND. MOD(j,11)/=0
    END DO
    DO mode=1,2
      IF (mode==2) z=0.0_DP
      CALL EvaluateChemicalClosures(m,z,mask,-5.0_DP,-0.001_DP,coef,neutralI,c,ierr)
      CALL require(ierr==CellChemistryOK,'valid closure')
      ! Mixed signed directions, including very small redox concentrations.
      DO j=1,n
        dm(j)=REAL(MOD(j,9)-4,DP)*m(j)
      END DO
      dLi=0.37_DP
      dAw=-0.23_DP
      CALL compare_kernel()
      CALL EvaluateChemicalClosures(m+h*dm,z,mask,-5.0_DP+h*dLi,-0.001_DP+h*dAw,coef,neutralI,cp,ierr)
      CALL require(ierr==CellChemistryOK,'positive FD state')
      CALL EvaluateChemicalClosures(m-h*dm,z,mask,-5.0_DP-h*dLi,-0.001_DP-h*dAw,coef,neutralI,cm,ierr)
      CALL require(ierr==CellChemistryOK,'negative FD state')
      fd=(cp%Residual-cm%Residual)/(2*h)
      CALL require(ALL(ABS(rs-fd)<=2.0E-8_DP*MAX(1.0_DP,ABS(rs))),'finite difference')
      ! Pressure/saturation-like zero chemical direction.
      dm=0.0_DP
      dLi=0.0_DP
      dAw=0.0_DP
      CALL compare_kernel()
      CALL require(ALL(rs==0.0_DP),'zero direction')
      ! Exactly excluded water/solute-mask terms must not enter d ln(a_w).
      WHERE (.NOT.mask) dm=1.0_DP
      CALL compare_kernel()
      CALL require(rs(2)==0.0_DP,'excluded species')
      ! The public API must reject invalid closures on both paths.
      bad=c
      bad%CalculatedWaterActivity=0.0_DP
      CALL EvaluateChemicalClosureDifferential(bad,dm,z,mask,dLi,dAw,coef,rs,ierr,UseSIMD=.TRUE.)
      CALL require(ierr/=CellChemistryOK,'invalid water activity')
      bad=c
      bad%AllNeutral=.NOT.c%AllNeutral
      CALL EvaluateChemicalClosureDifferential(bad,dm,z,mask,dLi,dAw,coef,rs,ierr,UseSIMD=.TRUE.)
      CALL require(ierr/=CellChemistryOK,'invalid neutral flag')
    END DO
    DEALLOCATE(m,z,dm,mask)
  END DO
  WRITE(*,'(A,ES12.4)') 'Maximum scalar/SIMD error / absolute-term bound: ',maxErr
  PRINT *, 'PASS: closure SIMD, signed directions, trace species, neutral branch, mask, FD and invalid-state checks.'

CONTAINS
  SUBROUTINE compare_kernel()
    CALL EvaluateChemicalClosureDifferential(c,dm,z,mask,dLi,dAw,coef,r,ierr,UseSIMD=.FALSE.)
    CALL require(ierr==CellChemistryOK,'scalar derivative')
    CALL EvaluateChemicalClosureDifferential(c,dm,z,mask,dLi,dAw,coef,rs,ierr,UseSIMD=.TRUE.)
    CALL require(ierr==CellChemistryOK,'SIMD derivative')
    ! A signed reduction can cancel. Scale its error by the sum of the
    ! absolute terms, not by the arbitrarily small cancelled result.
    bound(1)=ABS(dLi)
    IF (.NOT.c%AllNeutral) bound(1)=bound(1)+0.5_DP*SUM(ABS(z*z*dm))/c%CalculatedIonicStrength
    bound(2)=ABS(dAw)+coef*SUM(ABS(dm),MASK=mask)/c%CalculatedWaterActivity
    err=MAXVAL(ABS(r-rs)/MAX(bound,TINY(1.0_DP)))
    maxErr=MAX(maxErr,err)
    CALL require(err<=1024.0_DP*EPSILON(1.0_DP),'scalar/SIMD agreement')
    IF (c%AllNeutral) CALL require(rs(1)==-dLi,'neutral closure derivative')
  END SUBROUTINE
  SUBROUTINE require(ok,message)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: message
    IF (.NOT.ok) THEN
      PRINT *, 'FAIL: ',message,' size=',n,' mode=',mode
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM
