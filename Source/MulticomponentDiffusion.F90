!!! *** Copyright Notice ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy). All rights reserved.
!!!
!!! If you have questions about your rights to use or distribute this software, please contact
!!! Berkeley Lab's Innovation & Partnerships Office atIPO@lbl.gov.
!!!
!!! NOTICE. This Software was developed under funding from the U.S. Department of Energy and the U.S. Government
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public,
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
!!! subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved."
!!!
!!! Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
!!!
!!! (1) Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
!!!
!!! (2) Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer
!!! in the documentation and/or other materials provided with the distribution.
!!!
!!! (3) Neither the name of the University of California, Lawrence Berkeley National Laboratory, U.S. Dept. of Energy nor the names of
!!! its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
!!!
!!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING,
!!! BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
!!! SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
!!! DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
!!! OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
!!! LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
!!! THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!!!
!!! You are under no obligation whatsoever to provide any bug fixes, patches, or upgrades to the features, functionality or
!!! performance of the source code ("Enhancements") to anyone; however, if you choose to make your
!!! Enhancements available either publicly, or directly to Lawrence Berkeley National Laboratory, without
!!! imposing a separate written license agreement for such
!!! Enhancements, then you hereby grant the following license: a  non-exclusive, royalty-free perpetual license to install, use,
!!! modify, prepare derivative works, incorporate into other computer software, distribute, and sublicense such enhancements or
!!! derivative works thereof, in binary and source code form.

MODULE MulticomponentDiffusion
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseFlux, ONLY: DarcyFaceGeometry
  USE MultiphaseDiffusion, ONLY: BulkDiffusionProperties,DiffusionFaceConductance, &
       EvaluateMillingtonQuirk,ComputeDiffusionConductance,MultiphaseDiffusionOK
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult,CellChemistryData
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  ! Optional species-resolved diffusion on an orthogonal face, Left->Right.
  ! Aqueous: solvent-fixed molality coordinate, independent molecular
  ! D_j with a zero electrical CURRENT correction (Nernst-Planck).
  ! The electric migration multiplier is eliminated locally, not a new
  ! Newton variable. Like legacy coeff_D use a common Arrhenius factor
  ! exp[(E_a/R)*(1/Tref-1/T)]/formation, with D_j at Tref. Unlike legacy
  ! use kg solvent/m3 liquid, actual species charge, harmonic resistance,
  ! identical molecular rates in mass and energy, and complete analytic
  ! derivatives. Optional activity-coefficient gradient is off by default.
  ! No direct molecular diffusion of the water solvent. H2O contributions
  ! in secondary species ARE mapped to the H2O component residual.
  ! Dispersion separately mixes species molalities; it is not molecular
  ! electromigration. With electroneutral cell states it carries no charge.
  ! No external electrical current, Soret, liquid barodiffusion, or
  ! full mass-average water counterflux in this solvent-fixed model.
  !
  ! Gas: ideal-gas Maxwell-Stefan composition-gradient approximation,
  ! common pressure/temperature scaling of all binary D_ij, molar frame
  ! (sum J_i=0), arithmetic face y. Pressure-driven bulk advection still
  ! Darcy; no explicit barodiffusion or thermal diffusion. No PR EOS here.
  ! One small species-space linear system per open face; no global extra
  ! unknowns. Analytic derivative solves A*du=db-dA*u at fixed branch.
  !
  ! Enthalpy: aqueous h_j=h_ref,j+cp_j*(Tf-Tref), supplied partial molar
  ! data, and existing gas ideal species h_j. Reference states MUST be
  ! consistent with bulk energy/reaction heat. No automatic database
  ! enthalpy reconstruction or pressure/salinity-dependent partial h yet.

  INTEGER(I4B), PARAMETER, PUBLIC :: SpeciesDiffusionOK=0,SpeciesDiffusionInvalid=1, &
       SpeciesDiffusionKernelFailure=2,SpeciesDiffusionSingular=3
  TYPE, PUBLIC :: SpeciesDiffusionOptions
    LOGICAL :: UseAqueous=.FALSE.,UseGas=.FALSE.,IncludeActivityGradient=.FALSE.
    REAL(DP) :: AqueousReferenceTemperature=298.15_DP,AqueousActivationOverR=0.0_DP
    REAL(DP) :: AqueousFormationFactor=1.0_DP
    REAL(DP), ALLOCATABLE :: AqueousD(:),AqueousHRef(:),AqueousCp(:) ! D m2/s, h J/mol, cp J/mol/K
    REAL(DP) :: GasReferenceTemperature=298.15_DP,GasReferencePressure=1.0E5_DP,GasTemperatureExponent=1.75_DP
    LOGICAL :: GasInversePressure=.TRUE.
    REAL(DP), ALLOCATABLE :: GasBinaryD(:,:) ! symmetric, positive offdiag [m2/s], zero diagonal
  END TYPE

  TYPE :: HalfFace
    TYPE(BulkDiffusionProperties) :: MQ
    REAL(DP) :: Basis=0.0_DP,Dispersion=0.0_DP,Scale=0.0_DP
  END TYPE

  TYPE, PUBLIC :: SpeciesDiffusionFace
    PRIVATE
    LOGICAL :: Ready=.FALSE.,Aqueous=.FALSE.,Gas=.FALSE.,GasOpen=.FALSE.
    TYPE(HalfFace) :: AL,AR,GL,GR
    TYPE(DiffusionFaceConductance) :: AqK,AqDisp,GasK,GasDisp
    REAL(DP) :: CurrentMultiplier=0.0_DP,ChargeDenominator=0.0_DP,GasDScale=0.0_DP
    REAL(DP), ALLOCATABLE :: MeanM(:),DeltaM(:),DeltaGamma(:),AqRaw(:),AqMobility(:),AqH(:)
    REAL(DP), ALLOCATABLE :: GasMean(:),GasDelta(:),GasMatrix(:,:),GasU(:),GasH(:)
    REAL(DP), ALLOCATABLE :: AqRate(:),GasRate(:)
  END TYPE

  PUBLIC :: ValidateSpeciesDiffusion,PrepareSpeciesDiffusionFace,SpeciesDiffusionFaceDirection
  PUBLIC :: GetSpeciesDiffusionRates

CONTAINS
  PURE LOGICAL FUNCTION ValidateSpeciesDiffusion(opt,ref) RESULT(ok)
    TYPE(SpeciesDiffusionOptions), INTENT(IN) :: opt
    TYPE(CellChemistryData), INTENT(IN) :: ref
    INTEGER :: n,ng,nc,i,j
    ok=.FALSE.
    IF (.NOT.ALLOCATED(ref%SpeciesWeight) .OR. .NOT.ALLOCATED(ref%GasStoich) .OR. &
        .NOT.ALLOCATED(ref%Charge) .OR. .NOT.ALLOCATED(ref%AqStoich)) RETURN
    n=SIZE(ref%SpeciesWeight)
    ng=SIZE(ref%GasStoich,1)
    nc=SIZE(ref%AqStoich,2)
    IF(nc<1 .OR. SIZE(ref%GasStoich,2)/=nc .OR. n/=nc+SIZE(ref%AqStoich,1)) RETURN
    IF (ref%WaterIndex<1 .OR. ref%WaterIndex>nc .OR. SIZE(ref%Charge)/=n) RETURN
    IF (.NOT.ALL(IEEE_IS_FINITE(ref%Charge)) .OR. .NOT.ALL(IEEE_IS_FINITE(ref%AqStoich)) .OR. &
        .NOT.ALL(IEEE_IS_FINITE(ref%GasStoich))) RETURN
    IF(opt%UseAqueous) THEN
      IF (.NOT.ALLOCATED(opt%AqueousD) .OR. .NOT.ALLOCATED(opt%AqueousHRef) .OR. .NOT.ALLOCATED(opt%AqueousCp)) RETURN
      IF (SIZE(opt%AqueousD)/=n .OR. SIZE(opt%AqueousHRef)/=n .OR. SIZE(opt%AqueousCp)/=n) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(opt%AqueousD)) .OR. ANY(opt%AqueousD<0.0_DP) .OR. &
          .NOT.ALL(IEEE_IS_FINITE(opt%AqueousHRef)) .OR. .NOT.ALL(IEEE_IS_FINITE(opt%AqueousCp))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE([opt%AqueousReferenceTemperature,opt%AqueousActivationOverR, &
          opt%AqueousFormationFactor]))) RETURN
      IF (opt%AqueousReferenceTemperature<=0.0_DP .OR. opt%AqueousFormationFactor<=0.0_DP) RETURN
      IF (ref%Charge(ref%WaterIndex)/=0.0_DP) RETURN
    END IF
    IF(opt%UseGas) THEN
      IF (ng<1 .OR. .NOT.ALLOCATED(opt%GasBinaryD)) RETURN
      IF (.NOT.ALLOCATED(ref%GasEnthalpyRef) .OR. .NOT.ALLOCATED(ref%GasCp)) RETURN
      IF (SIZE(ref%GasEnthalpyRef)/=ng .OR. SIZE(ref%GasCp)/=ng) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(ref%GasEnthalpyRef)) .OR. .NOT.ALL(IEEE_IS_FINITE(ref%GasCp)) .OR. &
          .NOT.IEEE_IS_FINITE(ref%GasReferenceTemperature)) RETURN
      IF (ref%GasReferenceTemperature<=0.0_DP) RETURN
      IF (ANY(SHAPE(opt%GasBinaryD)/=[ng,ng])) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(opt%GasBinaryD))) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE([opt%GasReferenceTemperature,opt%GasReferencePressure,opt%GasTemperatureExponent]))) RETURN
      IF (opt%GasReferenceTemperature<=0.0_DP .OR. opt%GasReferencePressure<=0.0_DP) RETURN
      DO i=1,ng
        IF (opt%GasBinaryD(i,i)/=0.0_DP) RETURN
        DO j=i+1,ng
          IF(opt%GasBinaryD(i,j)<=0.0_DP .OR. opt%GasBinaryD(i,j)/=opt%GasBinaryD(j,i)) RETURN
        END DO
      END DO
    END IF
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE SetupHalf(opt,c,gas,p,ierr)
    TYPE(SpeciesDiffusionOptions), INTENT(IN) :: opt
    TYPE(CellChemistryResult), INTENT(IN) :: c
    LOGICAL, INTENT(IN) :: gas
    TYPE(HalfFace), INTENT(OUT) :: p
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: t,pr,sat,logscale
    t=c%Energy%TemperatureK
    ierr=SpeciesDiffusionInvalid
    IF (.NOT.c%Ready .OR. t<=0.0_DP) RETURN
    IF (gas) THEN
      pr=c%Flow%Gas%PressureAbsPa
      IF (pr<=0.0_DP) RETURN
      logscale=opt%GasTemperatureExponent*LOG(t/opt%GasReferenceTemperature)
      IF(opt%GasInversePressure) logscale=logscale+LOG(opt%GasReferencePressure/pr)
      p%Basis=c%Flow%GasMolarDensity
      sat=c%Flow%GasSaturation
      p%Dispersion=c%Flow%DispersionGas
    ELSE
      logscale=opt%AqueousActivationOverR*(1.0_DP/opt%AqueousReferenceTemperature-1.0_DP/t)-LOG(opt%AqueousFormationFactor)
      p%Basis=c%Flow%WaterBasis
      sat=1.0_DP-c%Flow%GasSaturation
      p%Dispersion=c%Flow%DispersionLiquid
    END IF
    IF (.NOT.IEEE_IS_FINITE(logscale) .OR. ABS(logscale)>600.0_DP) RETURN
    p%Scale=EXP(logscale)
    CALL EvaluateMillingtonQuirk(c%Flow%Porosity,sat,1.0_DP,p%MQ,ierr)
  END SUBROUTINE

  PURE REAL(DP) FUNCTION HalfMolecular(p) RESULT(b)
    TYPE(HalfFace),INTENT(IN) :: p
    b=p%Basis*p%MQ%Coefficient*p%Scale
  END FUNCTION
  PURE REAL(DP) FUNCTION HalfDispersion(p) RESULT(b)
    TYPE(HalfFace),INTENT(IN) :: p
    b=p%Basis*p%Dispersion
  END FUNCTION
  PURE REAL(DP) FUNCTION ConductanceDirection(k,dl,dr) RESULT(v)
    TYPE(DiffusionFaceConductance), INTENT(IN) :: k
    REAL(DP),INTENT(IN) :: dl,dr
    v=0.0_DP
    IF(k%IsOpen) v=k%dConductance_dBLeft*dl+k%dConductance_dBRight*dr
  END FUNCTION

  PURE SUBROUTINE HalfDirection(opt,c,p,j,gas,dB,dDisp)
    TYPE(SpeciesDiffusionOptions), INTENT(IN) :: opt
    TYPE(CellChemistryResult), INTENT(IN) :: c
    TYPE(HalfFace), INTENT(IN) :: p
    INTEGER, INTENT(IN) :: j
    LOGICAL, INTENT(IN) :: gas
    REAL(DP), INTENT(OUT) :: dB,dDisp
    REAL(DP) :: dBasis,dS,dLogScale,dD,t,dT
    dB=0.0_DP
    dDisp=0.0_DP
    IF(j==0) RETURN
    t=c%Energy%TemperatureK
    dT=c%EnergyDirection(j)%dTemperatureK
    ASSOCIATE(d=>c%Direction(j))
      IF(gas) THEN
        dBasis=d%dGasMolarDensity
        dD=d%dDispersionGas
        dS=d%dGasSaturation
        dLogScale=opt%GasTemperatureExponent*dT/t
        IF(opt%GasInversePressure) dLogScale=dLogScale-d%dGas%dPressurePa/c%Flow%Gas%PressureAbsPa
      ELSE
        dBasis=d%dWaterBasis
        dD=d%dDispersionLiquid
        dS=-d%dGasSaturation
        dLogScale=opt%AqueousActivationOverR*dT/t**2
      END IF
      dB=p%Scale*(p%MQ%Coefficient*dBasis+p%Basis*(p%MQ%dCoefficient_dPorosity*d%dPorosity+ &
          p%MQ%dCoefficient_dSaturation*dS+p%MQ%Coefficient*dLogScale))
      dDisp=dBasis*p%Dispersion+p%Basis*dD
    END ASSOCIATE
  END SUBROUTINE

  PURE SUBROUTINE MapAqueous(ref,j,comp)
    TYPE(CellChemistryData),INTENT(IN) :: ref
    REAL(DP),INTENT(IN) :: j(:)
    REAL(DP),INTENT(OUT) :: comp(:)
    INTEGER :: nc
    nc=SIZE(comp)
    comp=j(:nc)+MATMUL(j(nc+1:),ref%AqStoich)
  END SUBROUTINE

  PURE SUBROUTINE GasOperator(binary,scale,y,a)
    REAL(DP), INTENT(IN) :: binary(:,:),scale,y(:)
    REAL(DP), INTENT(OUT) :: a(:,:)
    INTEGER :: n,i,j
    n=SIZE(y)
    a=0.0_DP
    DO i=1,n-1
      DO j=1,n
        IF(i==j) CYCLE
        a(i,i)=a(i,i)+scale/binary(i,j)*y(j)
        a(i,j)=-scale/binary(i,j)*y(i)
      END DO
    END DO
    ! Last row replaced by the molar-average closure.
    a(n,:)=1.0_DP
  END SUBROUTINE

  PURE SUBROUTINE SmallSolve(a,b,x,ierr)
    REAL(DP), INTENT(IN) :: a(:,:),b(:)
    REAL(DP), INTENT(OUT) :: x(:)
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: m(SIZE(b),SIZE(b)),v(SIZE(b)),tmp(SIZE(b)),t,f
    INTEGER :: n,i,j,p
    x=0.0_DP
    ierr=SpeciesDiffusionSingular
    n=SIZE(b)
    m=a
    v=b
    DO i=1,n
      p=i-1+MAXLOC(ABS(m(i:n,i)),DIM=1)
      IF(ABS(m(p,i))<=100.0_DP*EPSILON(1.0_DP)) RETURN
      IF(p/=i) THEN
        tmp=m(i,:)
        m(i,:)=m(p,:)
        m(p,:)=tmp
        t=v(i)
        v(i)=v(p)
        v(p)=t
      END IF
      DO j=i+1,n
        f=m(j,i)/m(i,i)
        m(j,i:n)=m(j,i:n)-f*m(i,i:n)
        v(j)=v(j)-f*v(i)
      END DO
    END DO
    DO i=n,1,-1
      x(i)=(v(i)-DOT_PRODUCT(m(i,i+1:n),x(i+1:n)))/m(i,i)
    END DO
    IF(.NOT.ALL(IEEE_IS_FINITE(x))) RETURN
    ierr=SpeciesDiffusionOK
  END SUBROUTINE

  SUBROUTINE PrepareSpeciesDiffusionFace(opt,ref,geom,l,r,f,component,power,ierr)
    TYPE(SpeciesDiffusionOptions), INTENT(IN) :: opt
    TYPE(CellChemistryData), INTENT(IN) :: ref
    TYPE(DarcyFaceGeometry), INTENT(IN) :: geom
    TYPE(CellChemistryResult), INTENT(IN) :: l,r
    TYPE(SpeciesDiffusionFace), INTENT(OUT) :: f
    REAL(DP), INTENT(OUT) :: component(:),power
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: tf,q(SIZE(component))
    REAL(DP), ALLOCATABLE :: k(:),rhs(:)
    INTEGER :: n,ng,nc,iw,i,j
    component=0.0_DP
    power=0.0_DP
    ierr=SpeciesDiffusionInvalid
    IF(.NOT.ValidateSpeciesDiffusion(opt,ref)) RETURN
    IF(.NOT.l%Ready .OR. .NOT.r%Ready) RETURN
    nc=SIZE(ref%GasStoich,2)
    n=SIZE(ref%SpeciesWeight)
    ng=SIZE(ref%GasStoich,1)
    iw=ref%WaterIndex
    IF (.NOT.ALLOCATED(l%SpeciesMolality) .OR. .NOT.ALLOCATED(r%SpeciesMolality) .OR. &
        .NOT.ALLOCATED(l%Flow%GasMoleFraction) .OR. .NOT.ALLOCATED(r%Flow%GasMoleFraction) .OR. &
        .NOT.ALLOCATED(l%LnGamma) .OR. .NOT.ALLOCATED(r%LnGamma)) RETURN
    IF(SIZE(component)/=nc .OR. SIZE(l%SpeciesMolality)/=n .OR. SIZE(r%SpeciesMolality)/=n) RETURN
    IF(SIZE(l%LnGamma)/=n .OR. SIZE(r%LnGamma)/=n) RETURN
    IF(SIZE(l%Flow%GasMoleFraction)/=ng .OR. SIZE(r%Flow%GasMoleFraction)/=ng) RETURN
    f%Aqueous=opt%UseAqueous
    f%Gas=opt%UseGas
    tf=0.5_DP*(l%Energy%TemperatureK+r%Energy%TemperatureK)
    IF(f%Aqueous) THEN
      CALL SetupHalf(opt,l,.FALSE.,f%AL,ierr)
      IF(ierr/=0) RETURN
      CALL SetupHalf(opt,r,.FALSE.,f%AR,ierr)
      IF(ierr/=0) RETURN
      CALL ComputeDiffusionConductance(geom,HalfMolecular(f%AL),HalfMolecular(f%AR),f%AqK,ierr)
      IF(ierr/=0) RETURN
      CALL ComputeDiffusionConductance(geom,HalfDispersion(f%AL),HalfDispersion(f%AR),f%AqDisp,ierr)
      IF(ierr/=0) RETURN
      ALLOCATE(k(n))
      k=f%AqK%Conductance*opt%AqueousD
      k(iw)=0.0_DP
      f%MeanM=0.5_DP*(l%SpeciesMolality+r%SpeciesMolality)
      f%DeltaM=l%SpeciesMolality-r%SpeciesMolality
      f%DeltaGamma=0.0_DP*l%LnGamma
      IF(opt%IncludeActivityGradient) f%DeltaGamma=l%LnGamma-r%LnGamma
      f%AqRaw=k*(f%DeltaM+f%MeanM*f%DeltaGamma)
      f%AqMobility=k*f%MeanM*ref%Charge
      f%ChargeDenominator=DOT_PRODUCT(ref%Charge,f%AqMobility)
      IF(f%ChargeDenominator>0.0_DP) &
        f%CurrentMultiplier=DOT_PRODUCT(ref%Charge,f%AqRaw)/f%ChargeDenominator
      f%AqRate=f%AqRaw-f%AqMobility*f%CurrentMultiplier+f%AqDisp%Conductance*f%DeltaM
      f%AqRate(iw)=0.0_DP
      f%AqH=opt%AqueousHRef+opt%AqueousCp*(tf-opt%AqueousReferenceTemperature)
      CALL MapAqueous(ref,f%AqRate,q)
      component=component+q
      power=power+DOT_PRODUCT(f%AqRate,f%AqH)
    END IF
    IF(f%Gas) THEN
      CALL SetupHalf(opt,l,.TRUE.,f%GL,ierr)
      IF(ierr/=0) RETURN
      CALL SetupHalf(opt,r,.TRUE.,f%GR,ierr)
      IF(ierr/=0) RETURN
      CALL ComputeDiffusionConductance(geom,HalfMolecular(f%GL),HalfMolecular(f%GR),f%GasK,ierr)
      IF(ierr/=0) RETURN
      CALL ComputeDiffusionConductance(geom,HalfDispersion(f%GL),HalfDispersion(f%GR),f%GasDisp,ierr)
      IF(ierr/=0) RETURN
      ! Virtual gas composition of a gas-free cell is not an open gas
      ! diffusion path, even at a zero-distance reservoir boundary.
      IF(l%Flow%GasSaturation==0.0_DP .OR. r%Flow%GasSaturation==0.0_DP) THEN
        f%GasK=DiffusionFaceConductance()
        f%GasDisp=DiffusionFaceConductance()
      END IF
      f%GasMean=0.5_DP*(l%Flow%GasMoleFraction+r%Flow%GasMoleFraction)
      f%GasDelta=l%Flow%GasMoleFraction-r%Flow%GasMoleFraction
      ALLOCATE(f%GasMatrix(ng,ng),f%GasU(ng),rhs(ng))
      f%GasMatrix=0.0_DP
      f%GasU=0.0_DP
      f%GasOpen=f%GasK%IsOpen .AND. ng>1
      IF(f%GasOpen) THEN
        f%GasDScale=HUGE(1.0_DP)
        DO i=1,ng
          DO j=i+1,ng
            f%GasDScale=MIN(f%GasDScale,opt%GasBinaryD(i,j))
          END DO
        END DO
        CALL GasOperator(opt%GasBinaryD,f%GasDScale,f%GasMean,f%GasMatrix)
        rhs=f%GasDelta
        rhs(ng)=0.0_DP
        CALL SmallSolve(f%GasMatrix,rhs,f%GasU,ierr)
        IF(ierr/=0) RETURN
      END IF
      f%GasRate=(f%GasK%Conductance*f%GasDScale)*f%GasU+f%GasDisp%Conductance*f%GasDelta
      f%GasH=ref%GasEnthalpyRef+ref%GasCp*(tf-ref%GasReferenceTemperature)
      component=component+MATMUL(f%GasRate,ref%GasStoich)
      power=power+DOT_PRODUCT(f%GasRate,f%GasH)
    END IF
    ierr=SpeciesDiffusionKernelFailure
    IF(.NOT.ALL(IEEE_IS_FINITE(component)) .OR. .NOT.IEEE_IS_FINITE(power)) RETURN
    f%Ready=.TRUE.
    ierr=SpeciesDiffusionOK
  END SUBROUTINE

  SUBROUTINE SpeciesDiffusionFaceDirection(opt,ref,l,r,f,jl,jr,dComponent,dPower,ierr)
    TYPE(SpeciesDiffusionOptions), INTENT(IN) :: opt
    TYPE(CellChemistryData), INTENT(IN) :: ref
    TYPE(CellChemistryResult), INTENT(IN) :: l,r
    TYPE(SpeciesDiffusionFace), INTENT(IN) :: f
    INTEGER, INTENT(IN) :: jl,jr ! zero = held fixed, including reservoir
    REAL(DP), INTENT(OUT) :: dComponent(:),dPower
    INTEGER(I4B), INTENT(OUT) :: ierr
    REAL(DP) :: dl,dr,pl,pr,dk,dds,dtf,dEta,dDen,q(SIZE(dComponent))
    REAL(DP), ALLOCATABLE :: a(:),b(:),ga(:),gb(:),dmean(:),djump(:),dgamma(:),raw(:),mob(:),dj(:),k(:),dmatrix(:,:),du(:)
    INTEGER :: n,ng,nc,iw
    dComponent=0.0_DP
    dPower=0.0_DP
    ierr=SpeciesDiffusionInvalid
    IF(.NOT.f%Ready .OR. .NOT.l%Ready .OR. .NOT.r%Ready) RETURN
    ! Caller must use precisely the same base states and fixed options
    ! as in PrepareSpeciesDiffusionFace; rebuild after every Newton trial.
    IF ((f%Aqueous .NEQV. opt%UseAqueous) .OR. (f%Gas .NEQV. opt%UseGas)) RETURN
    IF(jl<0 .OR. jr<0 .OR. jl>SIZE(l%Direction) .OR. jr>SIZE(r%Direction)) RETURN
    nc=SIZE(ref%GasStoich,2)
    n=SIZE(ref%SpeciesWeight)
    ng=SIZE(ref%GasStoich,1)
    iw=ref%WaterIndex
    IF(SIZE(dComponent)/=nc) RETURN
    dtf=0.0_DP
    IF(jl>0) dtf=dtf+0.5_DP*l%EnergyDirection(jl)%dTemperatureK
    IF(jr>0) dtf=dtf+0.5_DP*r%EnergyDirection(jr)%dTemperatureK
    IF(f%Aqueous) THEN
      ALLOCATE(a(n),b(n),ga(n),gb(n),dmean(n),djump(n),dgamma(n),raw(n),mob(n),dj(n),k(n))
      a=0.0_DP
      b=0.0_DP
      ga=0.0_DP
      gb=0.0_DP
      IF(jl>0) THEN
        a=l%dSpeciesMolality(:,jl)
        IF(opt%IncludeActivityGradient) ga=l%dLnGamma(:,jl)
      END IF
      IF(jr>0) THEN
        b=r%dSpeciesMolality(:,jr)
        IF(opt%IncludeActivityGradient) gb=r%dLnGamma(:,jr)
      END IF
      dmean=0.5_DP*(a+b)
      djump=a-b
      dgamma=ga-gb
      CALL HalfDirection(opt,l,f%AL,jl,.FALSE.,dl,pl)
      CALL HalfDirection(opt,r,f%AR,jr,.FALSE.,dr,pr)
      dk=ConductanceDirection(f%AqK,dl,dr)
      dds=ConductanceDirection(f%AqDisp,pl,pr)
      k=opt%AqueousD
      k(iw)=0.0_DP
      raw=k*(dk*(f%DeltaM+f%MeanM*f%DeltaGamma)+ &
          f%AqK%Conductance*(djump+dmean*f%DeltaGamma+f%MeanM*dgamma))
      mob=k*ref%Charge*(dk*f%MeanM+f%AqK%Conductance*dmean)
      dEta=0.0_DP
      IF(f%ChargeDenominator>0.0_DP) THEN
        dDen=DOT_PRODUCT(ref%Charge,mob)
        dEta=(DOT_PRODUCT(ref%Charge,raw)-f%CurrentMultiplier*dDen)/f%ChargeDenominator
      END IF
      dj=raw-mob*f%CurrentMultiplier-f%AqMobility*dEta+dds*f%DeltaM+f%AqDisp%Conductance*djump
      dj(iw)=0.0_DP
      CALL MapAqueous(ref,dj,q)
      dComponent=dComponent+q
      dPower=dPower+DOT_PRODUCT(dj,f%AqH)+DOT_PRODUCT(f%AqRate,opt%AqueousCp)*dtf
      DEALLOCATE(a,b,ga,gb,dmean,djump,dgamma,raw,mob,dj,k)
    END IF
    IF(f%Gas) THEN
      ALLOCATE(a(ng),b(ng),dmean(ng),djump(ng),dmatrix(ng,ng),du(ng),dj(ng))
      a=0.0_DP
      b=0.0_DP
      IF(jl>0) a=l%Direction(jl)%dGasMoleFraction
      IF(jr>0) b=r%Direction(jr)%dGasMoleFraction
      dmean=0.5_DP*(a+b)
      djump=a-b
      CALL HalfDirection(opt,l,f%GL,jl,.TRUE.,dl,pl)
      CALL HalfDirection(opt,r,f%GR,jr,.TRUE.,dr,pr)
      dk=ConductanceDirection(f%GasK,dl,dr)
      dds=ConductanceDirection(f%GasDisp,pl,pr)
      du=0.0_DP
      IF(f%GasOpen) THEN
        CALL GasOperator(opt%GasBinaryD,f%GasDScale,dmean,dmatrix)
        dmatrix(ng,:)=0.0_DP
        a=djump-MATMUL(dmatrix,f%GasU)
        a(ng)=0.0_DP
        CALL SmallSolve(f%GasMatrix,a,du,ierr)
        IF(ierr/=0) RETURN
      END IF
      dj=f%GasDScale*(dk*f%GasU+f%GasK%Conductance*du)+dds*f%GasDelta+f%GasDisp%Conductance*djump
      dComponent=dComponent+MATMUL(dj,ref%GasStoich)
      dPower=dPower+DOT_PRODUCT(dj,f%GasH)+DOT_PRODUCT(f%GasRate,ref%GasCp)*dtf
    END IF
    ierr=SpeciesDiffusionKernelFailure
    IF(.NOT.ALL(IEEE_IS_FINITE(dComponent)) .OR. .NOT.IEEE_IS_FINITE(dPower)) RETURN
    ierr=SpeciesDiffusionOK
  END SUBROUTINE

  SUBROUTINE GetSpeciesDiffusionRates(f,aqueous,gas,ierr)
    TYPE(SpeciesDiffusionFace),INTENT(IN) :: f
    REAL(DP),ALLOCATABLE,INTENT(OUT) :: aqueous(:),gas(:)
    INTEGER(I4B),INTENT(OUT) :: ierr
    ierr=SpeciesDiffusionInvalid
    IF(.NOT.f%Ready) RETURN
    IF(f%Aqueous) THEN
      aqueous=f%AqRate
    ELSE
      ALLOCATE(aqueous(0))
    END IF
    IF(f%Gas) THEN
      gas=f%GasRate
    ELSE
      ALLOCATE(gas(0))
    END IF
    ierr=SpeciesDiffusionOK
  END SUBROUTINE
END MODULE MulticomponentDiffusion
