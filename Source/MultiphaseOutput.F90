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

MODULE MultiphaseOutput
  USE crunchtype, ONLY: DP,I4B
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyResult
  USE MultiphaseCellChemistry, ONLY: CellChemistryResult,EvaluateCellChemistry,CellChemistryOK
  USE PhaseEquilibrium, ONLY: LogFugacityToPa,PhaseEquilibriumOK
  USE InitializeMultiphase, ONLY: MultiphaseInitialState
  USE MultiphaseTimeStepper, ONLY: MultiphaseClock
  USE MultiphaseDriver, ONLY: MultiphaseBalance
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE
  ! SI tab-separated output. No legacy global arrays or trial kinetics.
  ! Cell/face indexing is the initialized assembly ordering.
  ! Re-evaluate only equilibrium/constitutive state at accepted X.
  ! Face rates and reaction sources must come from the accepted solve.
  ! Initial snapshots (including at restart) contain no step flux rows.
  ! Gas values marked "candidate" refer to the incipient phase when Sg=0;
  ! gas bulk inventories ALWAYS contain the saturation multiplier.
  INTEGER(I4B), PARAMETER, PUBLIC :: MPOutputOK=0,MPOutputInvalid=1,MPOutputIO=2,MPOutputChemistry=3
  CHARACTER, PARAMETER :: Tab=ACHAR(9)
  CHARACTER(*), PARAMETER :: ComponentHeader='time_s'//Tab//'cell'//Tab//'component'//Tab//'name'//Tab// &
       'aqueous_total_mol_kg_water'//Tab//'liquid_mol_m3_liquid'//Tab//'candidate_gas_mol_m3_gas'//Tab// &
       'liquid_mol_m3_bulk'//Tab//'gas_mol_m3_bulk'//Tab//'mobile_mol_m3_bulk'//Tab//'mobile_mol_cell'

  TYPE, PUBLIC :: MultiphaseOutputMetadata
    ! Labels optional; use numbered labels when not supplied.
    CHARACTER(64), ALLOCATABLE :: ComponentName(:),AqueousName(:),GasName(:)
    CHARACTER(64), ALLOCATABLE :: MineralName(:,:) ! local mineral index, cell
    REAL(DP), ALLOCATABLE :: CellCenterM(:,:) ! (3,nCell); omit coordinates if absent
    INTEGER(I4B) :: HydrogenIndex=0 ! actual H+ primary, not H2. 0 means omit pH.
  END TYPE

  PUBLIC :: WriteMultiphaseSnapshot,WriteMultiphaseProbeRows
CONTAINS

  PURE LOGICAL FUNCTION SafeLabels(a) RESULT(ok)
    CHARACTER(*), INTENT(IN) :: a(:)
    INTEGER :: i
    ok=.FALSE.
    DO i=1,SIZE(a)
      IF (SCAN(a(i),Tab//ACHAR(10)//ACHAR(13))/=0) RETURN
    END DO
    ok=.TRUE.
  END FUNCTION

  LOGICAL FUNCTION ValidInputs(g,state,clock,m) RESULT(ok)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseClock), INTENT(IN) :: clock
    TYPE(MultiphaseOutputMetadata), INTENT(IN) :: m
    INTEGER :: n,nc,neq,ns,ng,i,nm
    ok=.FALSE.
    IF (.NOT.clock%Ready .OR. .NOT.state%Ready .OR. .NOT.state%Graph%Ready .OR. .NOT.state%Old%Ready) RETURN
    IF (.NOT.ALLOCATED(g%Cell) .OR. .NOT.ALLOCATED(g%Face) .OR. .NOT.ALLOCATED(state%X)) RETURN
    IF (.NOT.ALLOCATED(state%Old%Mobile) .OR. .NOT.ALLOCATED(state%Old%Energy)) RETURN
    n=state%Graph%nCell
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    IF (n<1 .OR. nc<1 .OR. neq/=nc+4) RETURN
    IF (n>HUGE(n)/neq) RETURN
    IF (SIZE(g%Cell)/=n .OR. SIZE(state%X)/=n*neq .OR. SIZE(g%Face)/=state%Graph%nFace) RETURN
    IF (ANY(SHAPE(state%Old%Mobile)/=[nc,n]) .OR. SIZE(state%Old%Energy)/=n) RETURN
    IF (.NOT.IEEE_IS_FINITE(clock%TimeSec) .OR. clock%TimeSec<0.0_DP) RETURN
    IF (.NOT.ALLOCATED(g%Cell(1)%Chemistry%AqStoich) .OR. .NOT.ALLOCATED(g%Cell(1)%Chemistry%GasStoich)) RETURN
    ns=nc+SIZE(g%Cell(1)%Chemistry%AqStoich,1)
    ng=SIZE(g%Cell(1)%Chemistry%GasStoich,1)
    IF (m%HydrogenIndex<0 .OR. m%HydrogenIndex>nc .OR. m%HydrogenIndex==state%Graph%Layout%Isothermal%Pressure) RETURN
    IF (ALLOCATED(m%ComponentName)) THEN
      IF (SIZE(m%ComponentName)/=nc .OR. .NOT.SafeLabels(m%ComponentName)) RETURN
    END IF
    IF (ALLOCATED(m%AqueousName)) THEN
      IF (SIZE(m%AqueousName)/=ns .OR. .NOT.SafeLabels(m%AqueousName)) RETURN
    END IF
    IF (ALLOCATED(m%GasName)) THEN
      IF (SIZE(m%GasName)/=ng .OR. .NOT.SafeLabels(m%GasName)) RETURN
    END IF
    nm=0
    DO i=1,n
      IF (.NOT.ALLOCATED(g%Cell(i)%Minerals%Mineral)) RETURN
      nm=MAX(nm,SIZE(g%Cell(i)%Minerals%Mineral))
    END DO
    IF (ALLOCATED(m%MineralName)) THEN
      IF (SIZE(m%MineralName,1)<nm .OR. SIZE(m%MineralName,2)/=n) RETURN
      IF (.NOT.SafeLabels(RESHAPE(m%MineralName,[SIZE(m%MineralName)]))) RETURN
    END IF
    IF (ALLOCATED(m%CellCenterM)) THEN
      IF (ANY(SHAPE(m%CellCenterM)/=[3,n])) RETURN
      IF (.NOT.ALL(IEEE_IS_FINITE(m%CellCenterM))) RETURN
    END IF
    ok=.TRUE.
  END FUNCTION

  FUNCTION Label(names,j,stem) RESULT(s)
    CHARACTER(64), ALLOCATABLE, INTENT(IN) :: names(:)
    INTEGER, INTENT(IN) :: j
    CHARACTER(*), INTENT(IN) :: stem
    CHARACTER(:), ALLOCATABLE :: s
    CHARACTER(20) :: index
    IF (ALLOCATED(names)) THEN
      IF (LEN_TRIM(names(j))>0) THEN
        s=TRIM(names(j))
        RETURN
      END IF
    END IF
    WRITE(index,'(I0)') j
    s=stem//TRIM(index)
  END FUNCTION

  FUNCTION Number(i) RESULT(s)
    INTEGER, INTENT(IN) :: i
    CHARACTER(:), ALLOCATABLE :: s
    CHARACTER(24) :: b
    WRITE(b,'(I0)') i
    s=TRIM(b)
  END FUNCTION

  FUNCTION TimeLabel(t) RESULT(s)
    REAL(DP), INTENT(IN) :: t
    CHARACTER(:), ALLOCATABLE :: s
    CHARACTER(26) :: b
    WRITE(b,'(ES25.16E3)') t
    s=TRIM(ADJUSTL(b))
  END FUNCTION

  SUBROUTINE Row(u,key,v,ios)
    INTEGER, INTENT(IN) :: u
    CHARACTER(*), INTENT(IN) :: key
    REAL(DP), INTENT(IN) :: v(:)
    INTEGER, INTENT(OUT) :: ios
    INTEGER :: j
    WRITE(u,'(A,*(A,ES25.16E3))',IOSTAT=ios) key,(Tab,v(j),j=1,SIZE(v))
  END SUBROUTINE

  SUBROUTINE ComponentRows(u,t,i,g,state,c,m,ios)
    INTEGER, INTENT(IN) :: u,i
    REAL(DP), INTENT(IN) :: t
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(CellChemistryResult), INTENT(IN) :: c
    TYPE(MultiphaseOutputMetadata), INTENT(IN) :: m
    INTEGER, INTENT(OUT) :: ios
    INTEGER :: j
    REAL(DP) :: phi,sg
    CHARACTER(:), ALLOCATABLE :: key
    phi=c%Flow%Porosity
    sg=c%Flow%GasSaturation
    ios=0
    DO j=1,SIZE(c%ComponentMolality)
      key=TimeLabel(t)//Tab//Number(i)//Tab//Number(j)//Tab//Label(m%ComponentName,j,'component_')
      CALL Row(u,key,[c%ComponentMolality(j),c%Flow%LiquidComponent(j),c%Flow%GasComponent(j), &
           phi*(1.0_DP-sg)*c%Flow%LiquidComponent(j),phi*sg*c%Flow%GasComponent(j), &
           state%Old%Mobile(j,i),g%Cell(i)%Volume*state%Old%Mobile(j,i)],ios)
      IF (ios/=0) RETURN
    END DO
  END SUBROUTINE

  SUBROUTINE WriteMultiphaseProbeRows(unit,g,state,clock,metadata,cellIDs,writeHeader,ierr)
    ! Append selected cell component rows to a caller-opened formatted
    ! stream, e.g. one breakthrough file across scheduled outputs.
    INTEGER, INTENT(IN) :: unit,cellIDs(:)
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseClock), INTENT(IN) :: clock
    TYPE(MultiphaseOutputMetadata), INTENT(IN) :: metadata
    LOGICAL, INTENT(IN) :: writeHeader
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(CellChemistryResult) :: c
    INTEGER :: i,j,o,neq,ios
    INTEGER(I4B) :: code
    ierr=MPOutputInvalid
    IF (.NOT.ValidInputs(g,state,clock,metadata)) RETURN
    IF (ANY(cellIDs<1) .OR. ANY(cellIDs>SIZE(g%Cell))) RETURN
    ierr=MPOutputIO
    IF (writeHeader) THEN
      WRITE(unit,'(A)',IOSTAT=ios) ComponentHeader
      IF (ios/=0) RETURN
    END IF
    neq=state%Graph%Layout%nEquation
    DO j=1,SIZE(cellIDs)
      i=cellIDs(j)
      o=(i-1)*neq
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,state%X(o+1:o+neq),c,code)
      IF (code/=CellChemistryOK) THEN
        ierr=MPOutputChemistry
        RETURN
      END IF
      CALL ComponentRows(unit,clock%TimeSec,i,g,state,c,metadata,ios)
      IF (ios/=0) RETURN
    END DO
    ierr=MPOutputOK
  END SUBROUTINE

  SUBROUTINE WriteMultiphaseSnapshot(prefix,g,state,clock,metadata,balance,acceptedStep,ierr)
    CHARACTER(*), INTENT(IN) :: prefix
    TYPE(MultiphaseGrid), INTENT(IN) :: g
    TYPE(MultiphaseInitialState), INTENT(IN) :: state
    TYPE(MultiphaseClock), INTENT(IN) :: clock
    TYPE(MultiphaseOutputMetadata), INTENT(IN) :: metadata
    TYPE(MultiphaseBalance), INTENT(IN) :: balance
    TYPE(MultiphaseAssemblyResult), INTENT(IN) :: acceptedStep
    INTEGER(I4B), INTENT(OUT) :: ierr
    CHARACTER(20), PARAMETER :: suffix(8)=[CHARACTER(20)::'-cells.tsv','-components.tsv','-aqueous.tsv', &
         '-gas.tsv','-minerals.tsv','-faces.tsv','-sources.tsv','-balance.tsv']
    INTEGER :: u(8),opened,q,ios,cs,i,j,o,nc,neq,f,ng,n
    INTEGER(I4B) :: code
    REAL(DP) :: phi,sg,vf,mv,ph,v(17),ext,bubblePa(1),bubbleRatio
    TYPE(CellChemistryResult) :: c
    CHARACTER(:), ALLOCATABLE :: key,name,units,header,base
    ierr=MPOutputInvalid
    IF (LEN_TRIM(prefix)==0 .OR. .NOT.ValidInputs(g,state,clock,metadata)) RETURN
    nc=state%Graph%Layout%Isothermal%nComponent
    neq=state%Graph%Layout%nEquation
    n=SIZE(g%Cell)
    IF (.NOT.balance%Ready .OR. balance%nComponent/=nc) RETURN
    IF (.NOT.ALLOCATED(balance%Initial) .OR. .NOT.ALLOCATED(balance%Current) .OR. &
        .NOT.ALLOCATED(balance%Reaction) .OR. .NOT.ALLOCATED(balance%External) .OR. &
        .NOT.ALLOCATED(balance%PhaseBoundary) .OR. .NOT.ALLOCATED(balance%Reservoir) .OR. &
        .NOT.ALLOCATED(balance%Defect) .OR. .NOT.ALLOCATED(balance%RelativeDefect) .OR. .NOT.ALLOCATED(balance%Scale)) RETURN
    IF (ANY([SIZE(balance%Initial),SIZE(balance%Current),SIZE(balance%Reaction),SIZE(balance%External), &
         SIZE(balance%PhaseBoundary),SIZE(balance%Reservoir),SIZE(balance%Defect), &
         SIZE(balance%RelativeDefect),SIZE(balance%Scale)]/=nc+1)) RETURN
    IF (acceptedStep%Ready) THEN
      IF (.NOT.acceptedStep%Current%Ready) RETURN
      IF (.NOT.ALLOCATED(acceptedStep%Current%Mobile) .OR. .NOT.ALLOCATED(acceptedStep%Current%Energy)) RETURN
      IF (ANY(SHAPE(acceptedStep%Current%Mobile)/=[nc,n]) .OR. SIZE(acceptedStep%Current%Energy)/=n) RETURN
      IF (ANY(acceptedStep%Current%Mobile/=state%Old%Mobile) .OR. ANY(acceptedStep%Current%Energy/=state%Old%Energy)) RETURN
      IF (.NOT.ALLOCATED(acceptedStep%FaceComponent) .OR. .NOT.ALLOCATED(acceptedStep%FaceEnergy) .OR. &
          .NOT.ALLOCATED(acceptedStep%Transfer) .OR. .NOT.ALLOCATED(acceptedStep%ReactionHeat) .OR. &
          .NOT.ALLOCATED(acceptedStep%BoundaryComponent) .OR. .NOT.ALLOCATED(acceptedStep%BoundaryPower)) RETURN
      IF (ANY(SHAPE(acceptedStep%FaceComponent)/=[nc,SIZE(g%Face)]) .OR. &
          SIZE(acceptedStep%FaceEnergy)/=SIZE(g%Face)) RETURN
      IF (ANY(SHAPE(acceptedStep%Transfer)/=[nc,n]) .OR. ANY(SHAPE(acceptedStep%BoundaryComponent)/=[nc,n]) .OR. &
          SIZE(acceptedStep%ReactionHeat)/=n .OR. SIZE(acceptedStep%BoundaryPower)/=n) RETURN
    END IF
    ! Never overwrite a previous snapshot; partial files on I/O failure
    ! are not a successful snapshot and must be discarded by the caller.
    ierr=MPOutputIO
    opened=0
    DO q=1,SIZE(u)
      OPEN(NEWUNIT=u(q),FILE=TRIM(prefix)//TRIM(suffix(q)),STATUS='NEW',ACTION='WRITE',FORM='FORMATTED',IOSTAT=ios)
      IF (ios/=0) GOTO 900
      opened=q
    END DO
    header='time_s'//Tab//'cell'//Tab//'has_gas'//Tab//'pressure_liquid_Pa'//Tab//'candidate_pressure_gas_Pa'//Tab// &
       'capillary_pressure_Pa'//Tab//'temperature_K'//Tab//'porosity'//Tab//'S_liquid'//Tab//'S_gas'//Tab// &
       'water_mass_fraction'//Tab//'liquid_density_kg_m3'//Tab//'candidate_gas_density_kg_m3'//Tab// &
       'liquid_viscosity_Pa_s'//Tab//'candidate_gas_viscosity_Pa_s'//Tab//'kr_liquid'//Tab//'kr_gas'//Tab// &
       'ionic_strength_mol_kg_water'//Tab//'water_activity'//Tab//'energy_J_m3_bulk'
    IF (metadata%HydrogenIndex>0) header=header//Tab//'pH'
    IF (ALLOCATED(metadata%CellCenterM)) header=header//Tab//'x_m'//Tab//'y_m'//Tab//'z_m'
    ! The EOS candidate pressure is mechanical, not the equilibrium bubble pressure.
    ! Append these fields so the existing column indices are preserved.
    header=header//Tab//'bubble_pressure_Pa'//Tab//'bubble_to_gas_pressure_ratio'//Tab//'log_pressure_gap'
    WRITE(u(1),'(A)',IOSTAT=ios) header
    IF (ios/=0) GOTO 900
    WRITE(u(2),'(A)',IOSTAT=ios) ComponentHeader
    IF (ios/=0) GOTO 900
    WRITE(u(3),'(A)',IOSTAT=ios) 'time_s'//Tab//'cell'//Tab//'species'//Tab//'name'//Tab// &
         'molality_mol_kg_water'//Tab//'ln_molality'//Tab//'ln_activity_coefficient'
    IF (ios/=0) GOTO 900
    WRITE(u(4),'(A)',IOSTAT=ios) 'time_s'//Tab//'cell'//Tab//'has_gas'//Tab//'species'//Tab//'name'//Tab// &
         'candidate_mole_fraction'//Tab//'candidate_fugacity_Pa'//Tab//'candidate_mol_m3_gas'//Tab//'mol_m3_bulk'
    IF (ios/=0) GOTO 900
    WRITE(u(5),'(A)',IOSTAT=ios) 'time_s'//Tab//'cell'//Tab//'local_mineral'//Tab//'name'//Tab// &
         'volume_fraction'//Tab//'mol_m3_bulk'//Tab//'mol_cell'
    IF (ios/=0) GOTO 900
    WRITE(u(6),'(A)',IOSTAT=ios) 'time_s'//Tab//'face'//Tab//'left'//Tab//'right'//Tab//'reservoir'//Tab// &
         'quantity'//Tab//'name'//Tab//'units'//Tab//'rate_left_to_right'
    IF (ios/=0) GOTO 900
    WRITE(u(7),'(A)',IOSTAT=ios) 'time_s'//Tab//'cell'//Tab//'quantity'//Tab//'name'//Tab//'units'//Tab// &
         'reaction_per_m3_bulk'//Tab//'external_into_cell'//Tab//'phase_boundary_into_cell'
    IF (ios/=0) GOTO 900
    WRITE(u(8),'(A)',IOSTAT=ios) 'time_s'//Tab//'quantity'//Tab//'name'//Tab//'units'//Tab// &
         'initial'//Tab//'current'//Tab//'reaction'//Tab//'external'//Tab//'phase_boundary'//Tab//'reservoir'//Tab// &
         'defect'//Tab//'scale'//Tab//'relative_defect'
    IF (ios/=0) GOTO 900
    DO i=1,n
      o=(i-1)*neq
      CALL EvaluateCellChemistry(g%Cell(i)%Chemistry,state%X(o+1:o+neq),c,code)
      IF (code/=CellChemistryOK) THEN
        ierr=MPOutputChemistry
        GOTO 900
      END IF
      phi=c%Flow%Porosity
      sg=c%Flow%GasSaturation
      key=TimeLabel(clock%TimeSec)//Tab//Number(i)
      base=key//Tab//Number(MERGE(1,0,c%Phase%HasGas))
      v=[c%Flow%Liquid%PressureAbsPa,c%Flow%Gas%PressureAbsPa,c%CapillaryPressurePa,c%Energy%TemperatureK, &
           phi,1.0_DP-sg,sg,c%Aqueous%WaterMassFraction,c%Flow%Liquid%Fluid%MassDensity,c%Flow%Gas%Fluid%MassDensity, &
           c%Flow%Liquid%Fluid%DynamicViscosity,c%Flow%Gas%Fluid%DynamicViscosity, &
           c%Flow%Liquid%RelativePermeability,c%Flow%Gas%RelativePermeability, &
           EXP(state%X(o+state%Graph%Layout%Isothermal%IonicStrength)), &
           EXP(state%X(o+state%Graph%Layout%Isothermal%WaterActivity)),state%Old%Energy(i)]
      ! Nonadvancing record only for optional final columns.
      WRITE(u(1),'(A,*(A,ES25.16E3))',ADVANCE='NO',IOSTAT=ios) base,(Tab,v(j),j=1,SIZE(v))
      IF (ios/=0) GOTO 900
      IF (metadata%HydrogenIndex>0) THEN
        ph=-c%LnPrimaryActivity(metadata%HydrogenIndex)/LOG(10.0_DP)
        WRITE(u(1),'(A,ES25.16E3)',ADVANCE='NO',IOSTAT=ios) Tab,ph
        IF (ios/=0) GOTO 900
      END IF
      IF (ALLOCATED(metadata%CellCenterM)) THEN
        WRITE(u(1),'(3(A,ES25.16E3))',ADVANCE='NO',IOSTAT=ios) (Tab,metadata%CellCenterM(j,i),j=1,3)
        IF (ios/=0) GOTO 900
      END IF
      CALL LogFugacityToPa([c%Phase%LnBubblePressureRatio],bubblePa,code)
      IF (code/=PhaseEquilibriumOK) THEN
        ierr=MPOutputChemistry
        GOTO 900
      END IF
      ! Pressure ratio from the log gap, not from the normalized trial gas EOS fugacities.
      bubbleRatio=0.0_DP
      IF (-c%Phase%LogPressureGap>LOG(HUGE(1.0_DP))-1.0E-10_DP) THEN
        ierr=MPOutputChemistry
        GOTO 900
      END IF
      IF (-c%Phase%LogPressureGap>=LOG(TINY(1.0_DP))) bubbleRatio=EXP(-c%Phase%LogPressureGap)
      WRITE(u(1),'(3(A,ES25.16E3))',ADVANCE='NO',IOSTAT=ios) &
           Tab,bubblePa(1),Tab,bubbleRatio,Tab,c%Phase%LogPressureGap
      IF (ios/=0) GOTO 900
      WRITE(u(1),'(A)',IOSTAT=ios) ''
      IF (ios/=0) GOTO 900
      CALL ComponentRows(u(2),clock%TimeSec,i,g,state,c,metadata,ios)
      IF (ios/=0) GOTO 900
      DO j=1,SIZE(c%SpeciesMolality)
        name=Label(metadata%AqueousName,j,'aqueous_')
        CALL Row(u(3),key//Tab//Number(j)//Tab//name,[c%SpeciesMolality(j),c%LnSpecies(j),c%LnGamma(j)],ios)
        IF (ios/=0) GOTO 900
      END DO
      DO j=1,SIZE(c%GasSpeciesMolM3)
        name=Label(metadata%GasName,j,'gas_')
        CALL Row(u(4),base//Tab//Number(j)//Tab//name,[c%Flow%GasMoleFraction(j),c%EOSFugacityPa(j), &
             c%GasSpeciesMolM3(j),phi*sg*c%GasSpeciesMolM3(j)],ios)
        IF (ios/=0) GOTO 900
      END DO
      DO j=1,SIZE(g%Cell(i)%Minerals%Mineral)
        name='mineral_'//Number(j)
        IF (ALLOCATED(metadata%MineralName)) THEN
          IF (LEN_TRIM(metadata%MineralName(j,i))>0) name=TRIM(metadata%MineralName(j,i))
        END IF
        vf=g%Cell(i)%Minerals%Mineral(j)%OldVolumeFraction
        mv=g%Cell(i)%Minerals%Mineral(j)%MolarVolume
        IF (mv<=0.0_DP) THEN
          ierr=MPOutputInvalid
          GOTO 900
        END IF
        CALL Row(u(5),key//Tab//Number(j)//Tab//name,[vf,vf/mv,vf/mv*g%Cell(i)%Volume],ios)
        IF (ios/=0) GOTO 900
      END DO
      IF (acceptedStep%Ready) THEN
        DO j=1,nc+1
          IF (j<=nc) THEN
            name=Label(metadata%ComponentName,j,'component_')
            units='mol/s'
            ext=0.0_DP
            IF (ALLOCATED(g%Cell(i)%ExternalComponent)) ext=g%Cell(i)%ExternalComponent(j)
            CALL Row(u(7),key//Tab//Number(j)//Tab//name//Tab//units, &
                 [acceptedStep%Transfer(j,i),ext,acceptedStep%BoundaryComponent(j,i)],ios)
          ELSE
            CALL Row(u(7),key//Tab//Number(j)//Tab//'energy'//Tab//'W', &
                 [acceptedStep%ReactionHeat(i),g%Cell(i)%ExternalPower,acceptedStep%BoundaryPower(i)],ios)
          END IF
          IF (ios/=0) GOTO 900
        END DO
      END IF
    END DO
    IF (acceptedStep%Ready) THEN
      DO f=1,SIZE(g%Face)
        key=TimeLabel(clock%TimeSec)//Tab//Number(f)//Tab//Number(g%Face(f)%Left)//Tab// &
             Number(g%Face(f)%Right)//Tab//Number(g%Face(f)%Reservoir)
        DO j=1,nc
          CALL Row(u(6),key//Tab//Number(j)//Tab//Label(metadata%ComponentName,j,'component_')//Tab//'mol/s', &
               [acceptedStep%FaceComponent(j,f)],ios)
          IF (ios/=0) GOTO 900
        END DO
        CALL Row(u(6),key//Tab//Number(nc+1)//Tab//'energy'//Tab//'W',[acceptedStep%FaceEnergy(f)],ios)
        IF (ios/=0) GOTO 900
      END DO
    END IF
    DO j=1,nc+1
      name='energy'
      units='J'
      IF (j<=nc) THEN
        name=Label(metadata%ComponentName,j,'component_')
        units='mol'
      END IF
      CALL Row(u(8),TimeLabel(clock%TimeSec)//Tab//Number(j)//Tab//name//Tab//units, &
           [balance%Initial(j),balance%Current(j),balance%Reaction(j),balance%External(j),balance%PhaseBoundary(j), &
            balance%Reservoir(j),balance%Defect(j),balance%Scale(j),balance%RelativeDefect(j)],ios)
      IF (ios/=0) GOTO 900
    END DO
    ierr=MPOutputOK
900 CONTINUE
    DO q=1,opened
      CLOSE(u(q),IOSTAT=cs)
      IF (cs/=0 .AND. ierr==MPOutputOK) ierr=MPOutputIO
    END DO
  END SUBROUTINE
END MODULE MultiphaseOutput
