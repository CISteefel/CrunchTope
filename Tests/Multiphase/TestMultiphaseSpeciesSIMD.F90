PROGRAM TestMultiphaseSpeciesSIMD
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseThermochemistry
  USE MultiphaseAqueousChemistry
  IMPLICIT NONE
  REAL(DP), PARAMETER :: rho=1001.0_DP,h=1.0E-4_DP,rtol=256.0_DP*EPSILON(1.0_DP)
  INTEGER, PARAMETER :: cases(3,3)=RESHAPE([4,0,2,14,53,1,23,101,7],[3,3])
  INTEGER :: ic,nc,ns,n,iw,j,k,idir
  INTEGER(I4B) :: ierr
  REAL(DP) :: drho,maxError,bound,err
  REAL(DP), ALLOCATABLE :: nu(:,:),m(:),w(:),dp0(:),dg(:),dk(:),a(:),av(:),l(:),lv(:),dm(:),dmv(:)
  REAL(DP), ALLOCATABLE :: c(:),diff(:),cm3(:),dc(:),dcv(:),d3(:),d3v(:),cp(:),cm(:),p3(:),m3(:),b(:)
  TYPE(AqueousComponentProperties) :: props,tmp
  TYPE(AqueousComponentDifferential) :: d,dv
  TYPE(AqueousDerivativeData) :: prep
  maxError=0.0_DP
  DO ic=1,SIZE(cases,2)
    nc=cases(1,ic)
    ns=cases(2,ic)
    iw=cases(3,ic)
    n=nc+ns
    ALLOCATE(nu(ns,nc),m(n),w(n),dp0(nc),dg(n),dk(ns),a(nc),av(nc),l(n),lv(n),dm(n),dmv(n), &
             c(nc),diff(nc),cm3(nc),dc(nc),dcv(nc),d3(nc),d3v(nc),cp(nc),cm(nc),p3(nc),m3(nc),b(nc))
    DO k=1,nc
      DO j=1,ns
        nu(j,k)=0.5_DP*REAL(MOD(17*j+7*k,13)-6,DP)
      END DO
    END DO
    DO j=1,n
      m(j)=0.01_DP*10.0_DP**(-MOD(j,6))
      IF (MOD(j,7)==0) m(j)=1.0E-80_DP
      w(j)=10.0_DP+REAL(MOD(7*j,101),DP)
    END DO
    w(iw)=18.01528_DP
    m(iw)=1000.0_DP/w(iw)
    CALL EvaluateAqueousComponents(iw,m,w,nu,rho,props,c,diff,cm3,ierr)
    CALL require(ierr==AqueousChemistryOK,'base components')
    CALL PrepareAqueousDerivativeData(iw,w,nu,prep,ierr)
    CALL require(ierr==AqueousChemistryOK,'prepare data')
    DO idir=1,8
      DO j=1,nc
        dp0(j)=0.02_DP*REAL(MOD(j+idir,7)-3,DP)
      END DO
      DO j=1,n
        dg(j)=0.03_DP*REAL(MOD(j*idir,11)-5,DP)
      END DO
      DO j=1,ns
        dk(j)=0.01_DP*REAL(MOD(j+idir,9)-4,DP)
      END DO
      ! The primary water slot must not be used for free-water derivative.
      dp0(iw)=9.0_DP
      drho=0.2_DP*REAL(idir-4,DP)
      CALL EvaluateSpeciationDifferential(iw,m,nu,dp0,dg,dk,a,l,dm,ierr)
      CALL require(ierr==ThermochemistryOK,'scalar species')
      CALL EvaluateSpeciationDifferential(iw,m,nu,dp0,dg,dk,av,lv,dmv,ierr,UseSIMD=.TRUE.)
      CALL require(ierr==ThermochemistryOK,'SIMD species')
      CALL require(ALL(a==av),'same primary activities')
      CALL require(dm(iw)==0.0_DP .AND. dmv(iw)==0.0_DP,'constant free water')
      DO j=1,n
        IF (j<=nc) THEN
          bound=ABS(l(j))
        ELSE
          bound=ABS(dk(j-nc))+ABS(dg(j))+SUM(ABS(nu(j-nc,:)*a))
        END IF
        err=ABS(l(j)-lv(j))/MAX(bound,TINY(1.0_DP))
        maxError=MAX(maxError,err)
        CALL require(err<=rtol,'log derivative')
        err=ABS(dm(j)-dmv(j))/MAX(m(j)*bound,TINY(1.0_DP))
        maxError=MAX(maxError,err)
        CALL require(err<=rtol,'molality derivative including traces')
      END DO
      ! Feed identical species derivatives to isolate the component kernel.
      CALL EvaluateAqueousComponentsDifferential(iw,props,c,w,nu,dm,drho,d,dc,d3,ierr)
      CALL require(ierr==AqueousChemistryOK,'scalar component derivatives')
      CALL EvaluateAqueousComponentsDifferentialPrepared(prep,props,c,dm,drho,dv,dcv,d3v,ierr)
      CALL require(ierr==AqueousChemistryOK,'SIMD component derivatives')
      b=ABS(dm(:nc))+MATMUL(TRANSPOSE(ABS(nu)),ABS(dm(nc+1:)))
      CALL require(ALL(ABS(dc-dcv)<=rtol*MAX(b,TINY(1.0_DP))),'signed component derivatives')
      bound=SUM(ABS(0.001_DP*w*dm))
      CALL require(ABS(d%dSoluteMassKgPerKgWater-dv%dSoluteMassKgPerKgWater)<=rtol*MAX(bound,TINY(1.0_DP)), &
                   'solute mass derivative')
      CALL require(ABS(d%dWaterMassFraction-dv%dWaterMassFraction)<=rtol*MAX(bound,TINY(1.0_DP)), &
                   'water mass fraction derivative')
      bound=ABS(drho)+rho*bound
      CALL require(ABS(d%dWaterMassPerLiquidM3-dv%dWaterMassPerLiquidM3)<=rtol*MAX(bound,TINY(1.0_DP)), &
                   'water basis derivative')
      CALL require(ALL(ABS(d3-d3v)<=rtol*MAX(props%WaterMassPerLiquidM3*b+ABS(c)*bound,TINY(1.0_DP))), &
                   'volume component derivatives')
      CALL EvaluateAqueousComponents(iw,m+h*dm,w,nu,rho+h*drho,tmp,cp,diff,p3,ierr)
      CALL require(ierr==AqueousChemistryOK,'positive FD state')
      CALL EvaluateAqueousComponents(iw,m-h*dm,w,nu,rho-h*drho,tmp,cm,diff,m3,ierr)
      CALL require(ierr==AqueousChemistryOK,'negative FD state')
      CALL require(ALL(ABS((cp-cm)/(2*h)-dcv)<=1.0E-8_DP*MAX(1.0_DP,ABS(dcv))),'component FD')
      CALL require(ALL(ABS((p3-m3)/(2*h)-d3v)<=1.0E-6_DP*MAX(1.0_DP,ABS(d3v))),'volume component FD')
    END DO
    dm(iw)=1.0_DP
    CALL EvaluateAqueousComponentsDifferentialPrepared(prep,props,c,dm,drho,dv,dcv,d3v,ierr)
    CALL require(ierr/=AqueousChemistryOK,'reject varying free-water molality')
    w(iw)=0.0_DP
    CALL PrepareAqueousDerivativeData(iw,w,nu,prep,ierr)
    CALL require(ierr/=AqueousChemistryOK,'reject invalid molecular weight')
    CALL EvaluateAqueousComponentsDifferentialPrepared(prep,props,c,dm,drho,dv,dcv,d3v,ierr)
    CALL require(ierr/=AqueousChemistryOK,'reject failed preparation')
    DEALLOCATE(nu,m,w,dp0,dg,dk,a,av,l,lv,dm,dmv,c,diff,cm3,dc,dcv,d3,d3v,cp,cm,p3,m3,b)
  END DO
  WRITE(*,'(A,ES12.4)') 'Maximum species derivative error / absolute-term bound: ',maxError
  PRINT *, 'PASS: scalar/SIMD aqueous species and components, zero secondary species, traces, signed sums, FD, validation.'
CONTAINS
  SUBROUTINE require(ok,msg)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(*), INTENT(IN) :: msg
    IF (.NOT.ok) THEN
      PRINT *, 'FAIL: ',msg,' case=',ic
      ERROR STOP 1
    END IF
  END SUBROUTINE
END PROGRAM
