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

MODULE InitializeMultiphase
  USE crunchtype, ONLY: DP,I4B
  USE InitializeMultiphaseChemistry
  USE MultiphaseCellChemistry, ONLY: CellChemistryData
  USE MultiphaseAssembly, ONLY: MultiphaseGrid,MultiphaseAssemblyGraph,MultiphaseAcceptedInventory, &
       InitializeMultiphaseAssemblyGraph,CaptureMultiphaseInventory,AssemblyOK
  IMPLICIT NONE
  PRIVATE

  ! Initialize a PREPARED explicit grid: material and geometry mapping
  ! from StartTope, initial heads, reaction metadata etc. come next.
  ! The graph and accepted component/energy inventories must correspond
  ! to the same fully checked initial X. Reservoirs have no Newton rows.
  ! Never modify the legacy accepted state or overwrite a prior valid
  ! initial state if any one cell or boundary condition fails.

  INTEGER(I4B), PARAMETER, PUBLIC :: InitGridOK=0,InitGridInvalid=1
  INTEGER(I4B), PARAMETER, PUBLIC :: InitGridCellFailure=2,InitGridReservoirFailure=3
  INTEGER(I4B), PARAMETER, PUBLIC :: InitGridAssemblyFailure=4,InitGridAllocationFailure=5

  TYPE, PUBLIC :: MultiphaseInitialState
    LOGICAL :: Ready=.FALSE.
    REAL(DP), ALLOCATABLE :: X(:) ! cell-major Newton vector
    TYPE(MultiphaseAssemblyGraph) :: Graph
    TYPE(MultiphaseAcceptedInventory) :: Old
  END TYPE

  TYPE, PUBLIC :: InitialGridDiagnostic
    INTEGER(I4B) :: FailedCell=0,FailedReservoir=0,KernelError=0
    CHARACTER(96) :: FailedStage=''
    TYPE(InitialChemistryDiagnostic) :: Chemistry
  END TYPE

  PUBLIC :: InitializeMultiphaseGridState

CONTAINS

  LOGICAL FUNCTION SameBasis(a,b) RESULT(ok)
    ! Both material records already passed complete constitutive input
    ! evaluation. Mirror the assembly's immutable component basis check.
    TYPE(CellChemistryData), INTENT(IN) :: a,b
    ok=.FALSE.
    IF (a%WaterIndex/=b%WaterIndex) RETURN
    IF (ANY(SHAPE(a%AqStoich)/=SHAPE(b%AqStoich)) .OR. ANY(SHAPE(a%GasStoich)/=SHAPE(b%GasStoich))) RETURN
    IF (SIZE(a%SpeciesWeight)/=SIZE(b%SpeciesWeight) .OR. SIZE(a%GasMW)/=SIZE(b%GasMW)) RETURN
    IF (SIZE(a%GasEnthalpyRef)/=SIZE(b%GasEnthalpyRef) .OR. SIZE(a%GasCp)/=SIZE(b%GasCp)) RETURN
    IF (ANY(a%AqStoich/=b%AqStoich) .OR. ANY(a%GasStoich/=b%GasStoich)) RETURN
    IF (ANY(a%SpeciesWeight/=b%SpeciesWeight) .OR. ANY(a%GasMW/=b%GasMW)) RETURN
    IF (SIZE(a%Charge)/=SIZE(b%Charge)) RETURN
    IF (ANY(a%Charge/=b%Charge)) RETURN
    IF (ANY(a%GasEnthalpyRef/=b%GasEnthalpyRef) .OR. ANY(a%GasCp/=b%GasCp)) RETURN
    IF (a%GasReferenceTemperature/=b%GasReferenceTemperature) RETURN
    ok=.TRUE.
  END FUNCTION

  SUBROUTINE InitializeMultiphaseGridState(g,seeds,reservoirSeeds,options,state,diagnostic,ierr)
    TYPE(MultiphaseGrid), INTENT(INOUT) :: g
    TYPE(MultiphaseConditionSeed), INTENT(IN) :: seeds(:),reservoirSeeds(:)
    TYPE(InitialChemistryOptions), INTENT(IN) :: options
    TYPE(MultiphaseInitialState), INTENT(INOUT) :: state
    TYPE(InitialGridDiagnostic), INTENT(OUT) :: diagnostic
    INTEGER(I4B), INTENT(OUT) :: ierr
    TYPE(MultiphaseInitialState) :: work
    REAL(DP), ALLOCATABLE :: reservoirX(:,:)
    INTEGER :: i,n,nb,neq,offset,allocError
    INTEGER(I4B) :: status
    ierr=InitGridInvalid
    diagnostic%FailedStage='grid or seed array'
    IF (.NOT.ALLOCATED(g%Cell)) RETURN
    n=SIZE(g%Cell)
    nb=0
    IF (ALLOCATED(g%Reservoir)) nb=SIZE(g%Reservoir)
    IF (n<1 .OR. SIZE(seeds)/=n .OR. SIZE(reservoirSeeds)/=nb) RETURN
    diagnostic%FailedStage='sparse grid topology'
    CALL InitializeMultiphaseAssemblyGraph(g,work%Graph,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%KernelError=status
      ierr=InitGridAssemblyFailure
      RETURN
    END IF
    neq=work%Graph%Layout%nEquation
    ierr=InitGridAllocationFailure
    ALLOCATE(work%X(n*neq),reservoirX(neq,nb),STAT=allocError)
    IF (allocError/=0) RETURN
    work%X=0.0_DP
    reservoirX=0.0_DP
    ierr=InitGridCellFailure
    DO i=1,n
      diagnostic%FailedCell=i
      diagnostic%FailedStage='cell initialization'
      offset=(i-1)*neq
      CALL InitializeCellCondition(g%Cell(i)%Chemistry,seeds(i),options,work%X(offset+1:offset+neq), &
           diagnostic%Chemistry,status)
      IF (status/=InitChemistryOK) THEN
        diagnostic%KernelError=status
        RETURN
      END IF
      IF (.NOT.SameBasis(g%Cell(1)%Chemistry,g%Cell(i)%Chemistry)) THEN
        diagnostic%FailedStage='cell component basis'
        RETURN
      END IF
    END DO
    diagnostic%FailedCell=0
    ierr=InitGridReservoirFailure
    DO i=1,nb
      diagnostic%FailedReservoir=i
      diagnostic%FailedStage='reservoir initialization'
      CALL InitializeCellCondition(g%Reservoir(i)%Chemistry,reservoirSeeds(i),options,reservoirX(:,i), &
           diagnostic%Chemistry,status)
      IF (status/=InitChemistryOK) THEN
        diagnostic%KernelError=status
        RETURN
      END IF
      IF (.NOT.SameBasis(g%Cell(1)%Chemistry,g%Reservoir(i)%Chemistry)) THEN
        diagnostic%FailedStage='reservoir component basis'
        RETURN
      END IF
    END DO
    diagnostic%FailedReservoir=0

    diagnostic%FailedStage='accepted initial component and energy inventory'
    CALL CaptureMultiphaseInventory(g,work%X,work%Old,status)
    IF (status/=AssemblyOK) THEN
      diagnostic%KernelError=status
      ierr=InitGridAssemblyFailure
      RETURN
    END IF
    work%Ready=.TRUE.
    ! Commit only after ALL cells, reservoirs and inventory pass.
    DO i=1,nb
      g%Reservoir(i)%X=reservoirX(:,i)
    END DO
    state=work
    diagnostic%FailedStage=''
    diagnostic%KernelError=0
    ierr=InitGridOK
  END SUBROUTINE InitializeMultiphaseGridState
END MODULE InitializeMultiphase
