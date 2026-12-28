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

!!!      ****************************************


SUBROUTINE StartTope(ncomp,nspec,nkin,nrct,ngas,npot,                    &
  nx,ny,nz,data1,ipath,igamma,ikmast,ikph,iko2,ltitle,                   &
  tstep,delt,deltmin,ttol,jpor,ikin,nstop,                               &
  corrmax,nseries,minseries,nexchange,nexch_sec,nsurf,nsurf_sec,ndecay,  &
  str_mon,str_day,str_hr,str_min,str_sec,NumInputFiles,                  &
  InputFileCounter,nBoundaryConditionZone)
USE crunchtype
USE params
USE CrunchFunctions
USE runtime
USE concentration
USE mineral
USE solver
USE medium
USE transport
USE flow
USE temperature
USE io
USE strings
USE ReadFlow
USE modflowModule
!!!USE isotope, ONLY: IsotopeMineralRare, IsotopeMineralCommon,IsotopePrimaryCommon,IsotopePrimaryRare
USE NanoCrystal
USE isotope
USE Richards_module
USE hydraulic_function_module
USE read_richards_module
#ifndef ALQUIMIA
USE MultiphaseReaderCapture, ONLY: ResetMultiphaseReaderCapture, CaptureMultiphaseReaderInput, &
    WriteMultiphaseReaderAudit, InitializeCapturedReaderChemistry, WriteCapturedChemistryAudit, &
    MapCapturedChemistryToGrid, WriteCapturedGridAudit, ApplyCapturedMaterialZone, &
    MapCapturedGridMaterials, WriteCapturedMaterialAudit, InitializeCapturedPhaseStateFromFile, WriteCapturedPhaseAudits, &
    CapturedMultiphaseInput
USE InitializeMultiphaseGrid, ONLY: InitializePreparedCartesianGrid, AuditPreparedGridAssembly, &
    AuditPreparedReactionAssembly, CheckPreparedHydraulicRecords, ReadPreparedExteriorRecords, &
    AttachPreparedExterior, AuditPreparedOpenAssembly, &
    ReadPreparedBoundaryZones, AttachPreparedBoundaryZones, PreparedBoundaryZoneFace, &
    LegacyGridDiagnostic, LegacyGridOK
USE MultiphaseLegacyMineralBridge, ONLY: CaptureResolvedLegacyMineralKinetics
USE MultiphaseLegacyKinetics, ONLY: LegacyMineralKinetics, LegacyKineticsDiagnostic, LegacyKineticsOK, MapLegacyGridMinerals
USE MultiphaseLegacyAqueousKinetics, ONLY: LegacyAqueousKinetics, LegacyAqueousDiagnostic, LegacyAqueousOK, &
    CaptureResolvedLegacyAqueousKinetics, MapLegacyGridAqueousKinetics
USE InitializeMultiphase, ONLY: MultiphaseInitialState
USE MultiphaseAssembly, ONLY: MultiphaseGrid
USE MultiphaseTimeStepper, ONLY: RefreshLaggedMineralSupply,ConfigureImplicitMineralSupply,TimeStepOK
USE MultiphaseApplication, ONLY: RunPreparedMultiphaseInput, ApplicationOK
USE MultiphaseOutput, ONLY: MultiphaseOutputMetadata
USE MultiphaseDriver, ONLY: MultiphaseDriverReport
USE MultiphaseLegacyInput, ONLY: LegacyInputDiagnostic, LegacyInputOK
#endif

IMPLICIT NONE

!  ****************  Beginning of interface blocks  ***************************

INTERFACE
SUBROUTINE read_mineralfile(nout,nx,ny,nz,nrct,mineralFromFile)
USE crunchtype, ONLY: I4B, LGT
IMPLICIT NONE
INTEGER(I4B), INTENT(IN) :: nout, nx, ny, nz, nrct
LOGICAL(LGT), INTENT(OUT) :: mineralFromFile(nrct)
END SUBROUTINE read_mineralfile
END INTERFACE

INTERFACE
SUBROUTINE readModFlowStress(nout,perlen,nstp,tsmult,ndimdummy)
USE crunchtype
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                    :: nout
REAL(DP), DIMENSION(:), INTENT(OUT)                         :: perlen
INTEGER(I4B), DIMENSION(:), INTENT(OUT)                     :: nstp
REAL(DP), DIMENSION(:), INTENT(OUT)                         :: tsmult
INTEGER(I4B), INTENT(IN)                                    :: ndimdummy
END SUBROUTINE readModFlowStress
END INTERFACE

INTERFACE
SUBROUTINE find_condition(nin,nout,found,phfound,ncomp,  &
  nspec,nrct,nkin,ngas,nexchange,nsurf,ndecay,           &
  ph,guessph,constraint,nchem,unitsflag,jpor,            &
  DensityModule,RunningPest)
USE crunchtype
USE params
USE concentration
USE mineral
USE medium
USE temperature
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                     :: nin
INTEGER(I4B), INTENT(IN)                                     :: nout
INTEGER(I4B), INTENT(IN)                                     :: ncomp
INTEGER(I4B), INTENT(IN)                                     :: nspec
INTEGER(I4B), INTENT(IN)                                     :: nrct
INTEGER(I4B), INTENT(IN)                                     :: nkin
INTEGER(I4B), INTENT(IN)                                     :: ngas
INTEGER(I4B), INTENT(IN)                                     :: nexchange
INTEGER(I4B), INTENT(IN)                                     :: nsurf
INTEGER(I4B), INTENT(IN)                                     :: ndecay
INTEGER(I4B), INTENT(OUT)                                    :: nchem
INTEGER(I4B), INTENT(IN)                                     :: jpor
LOGICAL(LGT), INTENT(IN OUT)                                 :: found
LOGICAL(LGT), INTENT(IN OUT)                                 :: phfound
REAL(DP), DIMENSION(:), INTENT(OUT)                          :: ph
REAL(DP), DIMENSION(:), INTENT(OUT)                          :: guessph
CHARACTER (LEN=mls), DIMENSION(:,:), INTENT(IN OUT)          :: constraint
INTEGER(I4B), DIMENSION(:), INTENT(INOUT)                    :: unitsflag
CHARACTER (LEN=mls),  INTENT(IN)                             :: DensityModule
LOGICAL(LGT), INTENT(IN)                                     :: RunningPest
END SUBROUTINE find_condition
END INTERFACE

INTERFACE
SUBROUTINE read_multpar(nout,lchar,parchar,parfind,realmult,lenarray,section)
USE crunchtype
USE params
USE strings
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                    :: nout
INTEGER(I4B), INTENT(OUT)                                   :: lchar
CHARACTER (LEN=mls), INTENT(IN)                             :: parchar
CHARACTER (LEN=mls), INTENT(IN OUT)                         :: parfind
INTEGER(I4B), INTENT(OUT)                                   :: lenarray
REAl(DP), DIMENSION(:), INTENT(IN OUT)                      :: realmult
CHARACTER (LEN=mls), INTENT(IN)                             :: section
END SUBROUTINE read_multpar
END INTERFACE

INTERFACE
SUBROUTINE read_snapshot(nout,lchar,parchar,parchar2,parfind,realmult,lenarray,section)
USE crunchtype
USE params
USE strings
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                    :: nout
INTEGER(I4B), INTENT(OUT)                                   :: lchar
CHARACTER (LEN=mls), INTENT(IN)                             :: parchar
CHARACTER (LEN=mls), INTENT(IN)                             :: parchar2
CHARACTER (LEN=mls), INTENT(IN OUT)                         :: parfind
INTEGER(I4B), INTENT(OUT)                                   :: lenarray
REAl(DP), DIMENSION(:), INTENT(IN OUT)                      :: realmult
CHARACTER (LEN=mls), INTENT(IN)                             :: section
END SUBROUTINE read_snapshot
END INTERFACE


INTERFACE
SUBROUTINE read_multstring(nout,lchar,parchar,parfind, stringarray,lenarray,section)
USE crunchtype
USE params
USE strings
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                    :: nout
INTEGER(I4B), INTENT(OUT)                                   :: lchar
CHARACTER (LEN=mls), INTENT(IN)                             :: parchar
CHARACTER (LEN=mls), INTENT(IN OUT)                         :: parfind
CHARACTER (LEN=mls), DIMENSION(:), INTENT(IN OUT)           :: stringarray
INTEGER(I4B), INTENT(OUT)                                   :: lenarray
CHARACTER (LEN=mls), INTENT(IN)                             :: section
END SUBROUTINE read_multstring
END INTERFACE

INTERFACE
SUBROUTINE ModScan(nx,ny,nz,cnhIn,wellIn,riverIn,ndimdummy,mxwell,mxrivr,mxdrn)
USE crunchtype
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                 :: nx
INTEGER(I4B), INTENT(IN)                                 :: ny
INTEGER(I4B), INTENT(IN)                                 :: nz
LOGICAL(LGT), DIMENSION(:), INTENT(OUT)                  :: cnhIn
LOGICAL(LGT), DIMENSION(:), INTENT(OUT)                  :: riverIn
LOGICAL(LGT), DIMENSION(:), INTENT(OUT)                  :: wellIn
INTEGER(I4B), INTENT(IN)                                 :: ndimdummy
INTEGER(I4B), INTENT(IN)                                 :: mxwell
INTEGER(I4B), INTENT(IN)                                 :: mxrivr
INTEGER(I4B), INTENT(IN)                                 :: mxdrn
END SUBROUTINE ModScan
END INTERFACE

INTERFACE
SUBROUTINE readModFlowParameters(nout,nchem,nparams,jxTemp,jyTemp,jzTemp,  &
            conditionNum,modflowstring,lenstring)
USE crunchtype
USE strings
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                    :: nout
INTEGER(I4B), INTENT(IN)                                    :: nchem
INTEGER(I4B), INTENT(OUT)                                   :: nparams
INTEGER(I4B), DIMENSION(:),INTENT(OUT)                      :: jxTemp
INTEGER(I4B), DIMENSION(:),INTENT(OUT)                      :: jyTemp
INTEGER(I4B), DIMENSION(:),INTENT(OUT)                      :: jzTemp
INTEGER(I4B), DIMENSION(:),INTENT(OUT)                      :: conditionNum
CHARACTER (LEN=mls), INTENT(IN)                             :: modflowstring
INTEGER(I4B), INTENT(IN)                                    :: lenstring
END SUBROUTINE readModFlowParameters
END INTERFACE

INTERFACE
SUBROUTINE GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,xxx,TEXT)
USE crunchtype
IMPLICIT NONE
INTEGER(I4B), INTENT(IN)                                    :: nx
INTEGER(I4B), INTENT(IN)                                    :: ny
INTEGER(I4B), INTENT(IN)                                    :: nz
INTEGER(I4B), INTENT(IN)                                    :: lowX
INTEGER(I4B), INTENT(IN)                                    :: lowY
INTEGER(I4B), INTENT(IN)                                    :: lowZ
INTEGER(I4B), INTENT(IN)                                    :: highX
INTEGER(I4B), INTENT(IN)                                    :: highY
INTEGER(I4B), INTENT(IN)                                    :: highZ
REAL(DP), DIMENSION(lowX:highX,lowY:highY,lowZ:highZ), INTENT(INOUT)                   :: xxx
CHARACTER (LEN=15), INTENT(IN)                              :: text
END SUBROUTINE GhostCells
END INTERFACE

!  ****************  End of interface blocks  ***************************

!  External variables and arrays

INTEGER(I4B), INTENT(OUT)                                     :: ncomp
INTEGER(I4B), INTENT(OUT)                                     :: nspec
INTEGER(I4B), INTENT(OUT)                                     :: nkin
INTEGER(I4B), INTENT(OUT)                                     :: nrct
INTEGER(I4B), INTENT(OUT)                                     :: ngas
INTEGER(I4B), INTENT(OUT)                                     :: npot
INTEGER(I4B), INTENT(OUT)                                     :: nx
INTEGER(I4B), INTENT(OUT)                                     :: ny
INTEGER(I4B), INTENT(OUT)                                     :: nz
INTEGER(I4B), INTENT(OUT)                                     :: ipath
INTEGER(I4B), INTENT(OUT)                                     :: igamma
INTEGER(I4B), INTENT(OUT)                                     :: ikmast
INTEGER(I4B), INTENT(OUT)                                     :: ikph
INTEGER(I4B), INTENT(OUT)                                     :: ikO2
INTEGER(I4B), INTENT(IN OUT)                                  :: jpor
INTEGER(I4B), INTENT(OUT)                                     :: ikin
INTEGER(I4B), INTENT(OUT)                                     :: nstop
INTEGER(I4B), INTENT(OUT)                                     :: nseries
INTEGER(I4B), INTENT(OUT)                                     :: minseries
INTEGER(I4B), INTENT(OUT)                                      :: nexchange
INTEGER(I4B), INTENT(OUT)                                      :: nexch_sec
INTEGER(I4B), INTENT(OUT)                                      :: nsurf
INTEGER(I4B), INTENT(OUT)                                      :: nsurf_sec
INTEGER(I4B), INTENT(OUT)                                      :: ndecay
INTEGER(I4B), INTENT(IN OUT)                                  :: NumInputFiles
INTEGER(I4B), INTENT(IN OUT)                                  :: InputFileCounter


CHARACTER (LEN=mls), INTENT(IN OUT)                           :: data1
CHARACTER (LEN=2*mls), INTENT(IN OUT)                         :: ltitle

REAL(DP), INTENT(OUT)                                         :: tstep
REAL(DP), INTENT(OUT)                                         :: delt
REAL(DP), INTENT(OUT)                                         :: deltmin
REAL(DP), INTENT(OUT)                                         :: ttol
REAL(DP), INTENT(OUT)                                         :: corrmax

!  Internal variables and arrays

INTEGER(I4B), PARAMETER                                       :: ndimdummy=500

REAL(DP), DIMENSION(:), ALLOCATABLE                           :: work1
REAL(DP), DIMENSION(:,:), ALLOCATABLE                         :: work2
REAL(DP), DIMENSION(:,:,:), ALLOCATABLE                       :: work3
REAL(DP), DIMENSION(:,:,:,:), ALLOCATABLE                     :: work4

INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: workint1
INTEGER(I4B), DIMENSION(:,:), ALLOCATABLE                     :: workint2
INTEGER(I4B), DIMENSION(:,:,:), ALLOCATABLE                   :: workint3

CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: workchar1
CHARACTER (LEN=mls), DIMENSION(:,:), ALLOCATABLE              :: workchar2
CHARACTER (LEN=mls), DIMENSION(:,:,:), ALLOCATABLE            :: workchar3

INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: unitsflag

INTEGER(I4B)                                                  :: str_mon
INTEGER(I4B)                                                  :: str_day
INTEGER(I4B)                                                  :: str_hr
INTEGER(I4B)                                                  :: str_min
INTEGER(I4B)                                                  :: str_sec
INTEGER(I4B)                                                  :: str_millisec
INTEGER(I4B)                                                  :: lenInput

CHARACTER (LEN=15)                                            :: text
CHARACTER (LEN=mls)                                           :: filename
CHARACTER (LEN=21)                                           :: FileOpen
CHARACTER (LEN=mls)                                           :: FileOutput
CHARACTER (LEN=mls)                                           :: vxfile
CHARACTER (LEN=mls)                                           :: vyfile
CHARACTER (LEN=mls)                                           :: vzfile
CHARACTER (LEN=mls)                                           :: permxfile
CHARACTER (LEN=mls)                                           :: permyfile
CHARACTER (LEN=mls)                                           :: permzfile
CHARACTER (LEN=mls)                                           :: dummy
CHARACTER (LEN=mls)                                           :: dumstring
CHARACTER (LEN=mls)                                           :: section
CHARACTER (LEN=mls)                                           :: parchar
CHARACTER (LEN=mls)                                           :: parchar2
CHARACTER (LEN=mls)                                           :: parfind
CHARACTER (LEN=mls)                                           :: velocityfile
CHARACTER (LEN=mls)                                           :: TortuosityFile
CHARACTER (LEN=mls)                                           :: gasvelocityfile
CHARACTER (LEN=mls)                                           :: permfile
CHARACTER (LEN=mls)                                           :: vgnfile
CHARACTER (LEN=mls)                                           :: vgafile
CHARACTER (LEN=mls)                                           :: wcrfile
CHARACTER (LEN=mls)                                           :: breakfile
CHARACTER (LEN=mls)                                           :: namtemp
CHARACTER (LEN=12)                                            :: writeph
CHARACTER (LEN=mls)                                           :: PorosityFile
CHARACTER (LEN=mls)                                           :: GridVolumeFile
CHARACTER (LEN=mls)                                           :: SaturationFile
CHARACTER (LEN=mls)                                           :: BurialFile
CHARACTER (LEN=mls)                                           :: ConditionName

INTEGER(I4B)                                                  :: ConditionNumber

LOGICAL(LGT)                                                  :: CheckDuan
LOGICAL(LGT)                                                  :: found
LOGICAL(LGT)                                                  :: activity_dbh
LOGICAL(LGT)                                                  :: lag_activity
LOGICAL(LGT)                                                  :: database_sweep
LOGICAL(LGT)                                                  :: porosity_update
LOGICAL(LGT)                                                  :: phfound,speciesfound
LOGICAL(LGT)                                                  :: reaction_path
LOGICAL(LGT)                                                  :: constant_flow
LOGICAL(LGT)                                                  :: constant_gasflow
LOGICAL(LGT)                                                  :: readvelocity
LOGICAL(LGT)                                                  :: readgasvelocity
LOGICAL(LGT)                                                  :: readperm
LOGICAL(LGT)                                                  :: readvgn
LOGICAL(LGT)                                                  :: readvga
LOGICAL(LGT)                                                  :: readwcr
LOGICAL(LGT)                                                  :: readpermx
LOGICAL(LGT)                                                  :: readpermy
LOGICAL(LGT)                                                  :: onlyspeciate
LOGICAL(LGT)                                                  :: genericrates
LOGICAL(LGT)                                                  :: DaughterFound
LOGICAL(LGT)                                                  :: SolveHindmarsh
LOGICAL(LGT)                                                  :: ext
LOGICAL(LGT)                                                  :: pest
LOGICAL(LGT)                                                  :: readburial
LOGICAL(LGT)                                                  :: NoFluidBury
LOGICAL(LGT)                                                  :: ReadTortuosity

LOGICAL(LGT)                                                  :: streamtube
CHARACTER (LEN=mls), DIMENSION(:,:), ALLOCATABLE              :: constraint
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: realmult
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: pH
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: guessph

INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: list_tmp
INTEGER(I4B), DIMENSION(:,:), ALLOCATABLE                     :: krad_tmp
INTEGER(I4B), DIMENSION(:,:), ALLOCATABLE                     :: nprad_tmp

!  MODFLOW Read parameters

LOGICAL(LGT)                                                  :: GMSsecondary
LOGICAL(LGT)                                                  :: GMSmineral

!!LOGICAL(LGT)                                                  :: ReadGeochemicalConditions
INTEGER(I4B)                                                  :: GridCoordinateX
INTEGER(I4B)                                                  :: GridCoordinateY

INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jxTemp
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jyTemp
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: jzTemp
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: conditionNum
INTEGER(I4B)                                                  :: nparams
INTEGER(I4B)                                                  :: lenstring
INTEGER(I4B)                                                  :: mxwell
INTEGER(I4B)                                                  :: mxrivr
INTEGER(I4B)                                                  :: mxdrn
INTEGER(I4B)                                                  :: NeedWellCondition
INTEGER(I4B)                                                  :: NeedRiverCondition
INTEGER(I4B)                                                  :: NeedHeadCondition
INTEGER(I4B)                                                  :: ModFlowTimeUnits

CHARACTER (LEN=mls)                                           :: modflowstring
CHARACTER (LEN=mls)                                           :: SaturationFileFormat
CHARACTER (LEN=mls)                                           :: PorosityFileFormat
CHARACTER (LEN=mls)                                           :: GridVolumeFileFormat
CHARACTER (LEN=mls)                                           :: BurialFileFormat
CHARACTER (LEN=mls)                                           :: TortuosityFileFormat
CHARACTER (LEN=mls)                                           :: GasVelocityFileFormat
CHARACTER (LEN=mls)                                           :: PermFileFormat
CHARACTER (LEN=mls)                                           :: vgnFileFormat
CHARACTER (LEN=mls)                                           :: vgaFileFormat
CHARACTER (LEN=mls)                                           :: wcrFileFormat
CHARACTER (LEN=mls)                                           :: permxFileFormat
CHARACTER (LEN=mls)                                           :: permyFileFormat
CHARACTER (LEN=mls)                                           :: VelocityFileFormat
CHARACTER (LEN=mls)                                           :: TemperatureFileFormat
CHARACTER (LEN=mls)                                           :: FileTemp

INTEGER(I4B)                                                  :: FileNameLength

REAL(DP)                                                      :: dtBase
REAL(DP)                                                      :: geometricSum
REAL(DP)                                                      :: checkSum
INTEGER(I4B)                                                  :: ntt
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: dtTemp
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: perlen
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: tsmult
REAL(DP), DIMENSION(:,:,:), ALLOCATABLE                       :: CECconvert
INTEGER(I4B), DIMENSION(:), ALLOCATABLE                       :: nstp

LOGICAL(LGT), DIMENSION(:), ALLOCATABLE                       :: cnhIn
LOGICAL(LGT), DIMENSION(:), ALLOCATABLE                       :: riverIn
LOGICAL(LGT), DIMENSION(:), ALLOCATABLE                       :: wellIn

REAL(DP), DIMENSION(:), ALLOCATABLE                           :: sionInit

REAL(DP), PARAMETER                                           :: eps=1.e-12

REAL(DP)                                                      :: xdum
REAL(DP)                                                      :: ydum
REAL(DP)                                                      :: zdum
REAL(DP)                                                      :: permdum
REAL(DP)                                                      :: time_scale
REAL(DP)                                                      :: dist_scale
REAL(DP)                                                      :: realjunk
REAL(DP)                                                      :: time
REAL(DP)                                                      :: sumpor
REAL(DP)                                                      :: portemp
REAL(DP)                                                      :: portemp1
REAL(DP)                                                      :: PressureTemp
REAL(DP)                                                      :: term1
REAL(DP)                                                      :: term2
REAL(DP)                                                      :: termA
REAL(DP)                                                      :: termB
REAL(DP)                                                      :: termPerturb
REAL(DP),PARAMETER                                            :: smallNumber=1.0E-09
REAL(DP)                                                      :: tempc
REAL(DP)                                                      :: sum
REAL(DP)                                                      :: tgradprt
REAL(DP)                                                      :: qxinit
REAL(DP)                                                      :: qyinit
REAL(DP)                                                      :: qzinit
REAL(DP)                                                      :: qxgasinit
REAL(DP)                                                      :: qygasinit
REAL(DP)                                                      :: qzgasinit
REAL(DP)                                                      :: qxmax
REAL(DP)                                                      :: qymax
REAL(DP)                                                      :: qzmax
REAL(DP)                                                      :: dspxmax
REAL(DP)                                                      :: dspymax
REAL(DP)                                                      :: dspzmax
REAL(DP)                                                      :: qbar
REAL(DP)                                                      :: convert
REAL(DP)                                                      :: MinSaturation
REAL(DP)                                                      :: TortuosityConstant

REAL(DP)                                                      :: LogPermMinX
REAL(DP)                                                      :: LogPermMinY
REAL(DP)                                                      :: LogPermMaxX
REAL(DP)                                                      :: LogPermMaxY
REAL(DP)                                                      :: MidPointX
REAL(DP)                                                      :: MidPointY
REAL(DP)                                                      :: NewPermXRange
REAL(DP)                                                      :: NewPermYRange
REAL(DP)                                                      :: LogPermX
REAL(DP)                                                      :: LogPermY
REAL(DP)                                                      :: NewLogPermX
REAL(DP)                                                      :: NewLogPermY

INTEGER(I4B)                                                  :: nxtemp
INTEGER(I4B)                                                  :: nytemp
INTEGER(I4B)                                                  :: nztemp
INTEGER(I4B)                                                  :: i
INTEGER(I4B)                                                  :: k
INTEGER(I4B)                                                  :: npt
!!INTEGER(I4B)                                                  :: nchem
INTEGER(I4B)                                                  :: nin
INTEGER(I4B)                                                  :: nout
INTEGER(I4B)                                                  :: lchar
INTEGER(I4B)                                                  :: icomplete
INTEGER(I4B)                                                  :: ispeciate
INTEGER(I4B)                                                  :: ncount
INTEGER(I4B)                                                  :: igenericrates
INTEGER(I4B)                                                  :: np
INTEGER(I4B)                                                  :: kk
INTEGER(I4B)                                                  :: ksp
INTEGER(I4B)                                                  :: ik
INTEGER(I4B)                                                  :: nex
INTEGER(I4B)                                                  :: ncnt
INTEGER(I4B)                                                  :: ns
INTEGER(I4B)                                                  :: nco
INTEGER(I4B)                                                  :: ls
INTEGER(I4B)                                                  :: id
INTEGER(I4B)                                                  :: nisotope_max
INTEGER(I4B)                                                  :: nmindecay_max
INTEGER(I4B)                                                  :: kd
INTEGER(I4B)                                                  :: ndim1
INTEGER(I4B)                                                  :: ndim2
INTEGER(I4B)                                                  :: ndim3
INTEGER(I4B)                                                  :: ndim4
INTEGER(I4B)                                                  :: j
INTEGER(I4B)                                                  :: neqn
INTEGER(I4B)                                                  :: l
INTEGER(I4B)                                                  :: is
INTEGER(I4B)                                                  :: iinit
INTEGER(I4B)                                                  :: ix
INTEGER(I4B)                                                  :: ikn
INTEGER(I4B)                                                  :: nretard
INTEGER(I4B)                                                  :: nzonex
INTEGER(I4B)                                                  :: nzoney
INTEGER(I4B)                                                  :: nzonez
INTEGER(I4B)                                                  :: nxyz
INTEGER(I4B)                                                  :: ii
INTEGER(I4B)                                                  :: nsum
INTEGER(I4B)                                                  :: jx
INTEGER(I4B)                                                  :: jy
INTEGER(I4B)                                                  :: jz
INTEGER(I4B)                                                  :: jxx
INTEGER(I4B)                                                  :: jyy
INTEGER(I4B)                                                  :: jzz
INTEGER(I4B)                                                  :: lenarray
INTEGER(I4B)                                                  :: nbig
INTEGER(I4B)                                                  :: ntot
INTEGER(I4B)                                                  :: nhet
INTEGER(I4B)                                                  :: ll
INTEGER(I4B)                                                  :: i2
!!INTEGER(I4B)                                                  :: isotope
INTEGER(I4B)                                                  :: nbnd
INTEGER(I4B)                                                  :: nlength
INTEGER(I4B)                                                  :: intjunk
INTEGER(I4B)                                                  :: lfile
INTEGER(I4B)                                                  :: npermx
INTEGER(I4B)                                                  :: npermy
INTEGER(I4B)                                                  :: npermz
INTEGER(I4B)                                                  :: ngaspump
INTEGER(I4B)                                                  :: intfile
INTEGER(I4B)                                                  :: ndiff
INTEGER(I4B)                                                  :: itmp
INTEGER(I4B)                                                  :: ir
INTEGER(I4B)                                                  :: ir2
INTEGER(I4B)                                                  :: irsave
INTEGER(I4B)                                                  :: idaughter
INTEGER(I4B)                                                  :: ipest
INTEGER(I4B)                                                  :: PestUnit
INTEGER(I4B)                                                  :: npressure
INTEGER(I4B)                                                  :: lowX
INTEGER(I4B)                                                  :: lowY
INTEGER(I4B)                                                  :: lowZ
INTEGER(I4B)                                                  :: highX
INTEGER(I4B)                                                  :: highY
INTEGER(I4B)                                                  :: highZ

INTEGER(I4B)                                                  :: nplotsurface
INTEGER(I4B)                                                  :: nplotexchange
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: ExchangeBasis
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: SurfaceBasis

REAL(DP)                                                      :: MeanSaltConcentration
REAL(DP)                                                      :: MassFraction
REAL(DP)                                                      :: PauseLength
REAL(DP)                                                      :: pi
REAL(DP)                                                      :: erodex
REAL(DP)                                                      :: erodey
REAL(DP)                                                      :: RateGeneric
REAL(DP)                                                      :: denmol
REAL(DP)                                                      :: tk

REAL(DP)                                                      :: SumMineralVolume

REAL(DP)  :: dum1
REAL(DP)  :: dum2
REAL(DP)  :: PorosityRead
REAL(DP)  :: QuartzRead
REAL(DP)  :: ChloriteRead
REAL(DP)  :: IlliteRead
REAL(DP)  :: KaoliniteRead
REAL(DP)  :: SmectiteRead
REAL(DP)  :: FeOxideRead

CHARACTER (LEN=12)                                            :: dumm1
CHARACTER (LEN=12)                                            :: dumm2
CHARACTER (LEN=12)                                            :: dumm3
INTEGER(I4B), DIMENSION(8)                                    :: curr_time

CHARACTER (LEN=mls)                                           :: data2
CHARACTER (LEN=mls)                                           :: data3
CHARACTER (LEN=mls)                                           :: NameMineral
CHARACTER (LEN=mls)                                           :: label
CHARACTER (LEN=mls)                                           :: Surface

CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: NucleationMineral
CHARACTER (LEN=mls), DIMENSION(:), ALLOCATABLE                :: NameNucleationPathway


REAL(DP)                                                      :: A_zero25C
REAL(DP)                                                      :: B_nucleation
REAL(DP)                                                      :: Sigma_mJm2
REAL(DP)                                                      :: SSA_m2g

REAL(DP)                                                      :: ScaleMineralVolumes

CHARACTER (LEN=mls)                                           :: PumpUnitString
REAL(DP)                                                      :: PumpConversion

INTEGER(I4B)                                                  :: knucl
INTEGER(I4B)                                                  :: ios
INTEGER(I4B)                                                  :: nucleationpaths
INTEGER(I4B)                                                  :: kFlag
INTEGER(I4B)                                                  :: npFlag
INTEGER(I4B)                                                  :: jPoint

REAL(DP)                                                      :: StressMaxVal
REAL(DP)                                                      :: Sig1
REAL(DP)                                                      :: Sig3
REAL(DP)                                                      :: SigMean

INTEGER(I4B)                                                  :: nBoundaryConditionZone

LOGICAL(LGT)                                                  :: ConditionNameFound = .FALSE.

LOGICAL(LGT)                                                  :: NeedNucleationBlock

LOGICAL(LGT)                                                  :: lopen

LOGICAL(LGT)                                                  :: ExportGridLocations

LOGICAL(LGT)                                                  :: H2Ofound

namelist /Nucleation/                                          NameMineral,        &
                                                             label,              &
                                                             A_zero25C,          &
                                                             B_nucleation,       &
                                                             Sigma_mJm2,         &
                                                             SSA_m2g,            &
                                                             Surface

! ************************************
! Edit by Lucien Stolze, June 2023
CHARACTER (LEN=mls)                                           :: evapofile
CHARACTER (LEN=mls)                                           :: transpifile
INTEGER(I4B)                                                  :: tslength
REAL(DP), DIMENSION(:), ALLOCATABLE                           :: realmult_dum
CHARACTER (LEN=mls)                                           :: SnapshotFileFormat
LOGICAL(LGT)                                                  :: boolreg
integer :: IERR = 0
LOGICAL(LGT), DIMENSION(:), ALLOCATABLE                        :: mineralFromFile
REAL(DP)                                                      :: t_default !default temp for zonation case

REAL(DP)                                                      :: ChargeSum

! ************************************
! Edit by Toshiyuki Bandai, 2023 May
INTEGER(I4B)                                 :: BC_error ! error flag for reading boundary condition
INTEGER(I4B)                                 :: VG_error ! error flag for reading van Genuchten parameters
INTEGER(I4B)                                 :: nzones_VG_params ! number of zones when reading VG parameter from input file
REAL(DP)                                     :: numerator ! used to compute permeability at faces
REAL(DP)                                     :: denominator ! used to compute permeability at faces
INTEGER(I4B), DIMENSION(2)                   :: coordinate_cell_1 ! coordinate of cell 1 for 2D problem
INTEGER(I4B), DIMENSION(2)                   :: coordinate_cell_2 ! coordinate of cell 2 for 2D problem
CHARACTER (LEN=mls)                          :: Richards_File ! file name for Richards solver
CHARACTER (LEN=mls)                          :: Richards_FileFormat ! file name for Richards solver (only single column is supported)
INTEGER(I4B)                                 :: BC_location ! ingeger to define the location of the boundary condition (0: lower boundary condition; 1: upper boundary condition)
CHARACTER (LEN=mls)                          :: x_begin_BC_file ! file name for the x_begin boundary condition for the Richards equation
CHARACTER (LEN=mls)                          :: x_end_BC_file ! file name for the x_end boundary condition for the Richards equation
CHARACTER (LEN=mls)                          :: infiltration_file ! file with infiltration data for "enviornmental_forcing" upper boundary condition
INTEGER(I4B)                                 :: nBoundaryConditionZone_Richards ! number of boundary condition zones for 2D richards solver
! End of edit by Toshiyuki Bandai, 2023 May
! ************************************

CHARACTER (LEN=mls)                                           :: SerpentineFile_Mesh
REAL(DP), DIMENSION(290,1,1)          :: xPrint
#ifndef ALQUIMIA
LOGICAL(LGT) :: mpLiveReactionTest,mpTransient,mpSupplyImplicit,mpSupplyBidirectional
REAL(DP) :: mpSupplyDiffusivity,mpSupplyLength
#endif

#if defined(ALQUIMIA)


include 'mpif.h'
integer :: rank, ierror
character(25) :: fn
#endif

ALLOCATE(realmult_dum(2000))
ALLOCATE(realmult(2000))

pi = DACOS(-1.0d0)
vxfile = ' '
vyfile = ' '
vzfile = ' '
PorosityFile = ' '
SaturationFile = ' '
FixSaturation = 1.0d0
ModFlowCnv = 1.0
writeph = 'pH           '
ncomp = 0
nspec = 0
nrct = 0
ngas = 0
nchem = 0
ndecay = 0
nkin = 0
irestart = 0
restartfile = ' '
ihindmarsh = 1
GIMRT = .TRUE.
petscon = .TRUE.
AppendRestart = .FALSE.
nCSD = 500
time_scale = 1.0d0
dist_scale = 1.0d0
OutputTimeScale = 1.0d0
OutputDistanceScale = 1.0d0
constantpor = 1.0d0
MinimumPorosity = 1.0D-14

nscratch = 9
iunit1 = 2
iunit2 = 3
jz = 1

time = 0.0

IF (NumInputFiles == 1) THEN
INQUIRE(FILE='PestControl.ant',EXIST=ext)
  IF (EXT) THEN                             !!  PestControl file exists, so read input filename from it rather than prompting user
    OPEN(iunit1,FILE='PestControl.ant',STATUS='old',ERR=708)
    READ(iunit1,'(a)') filename
    CLOSE(iunit1,STATUS='keep')
    RunningPest = .TRUE.
  
  ELSE                                      !!  No Pestcontrol.ant file, so prompt user for the file name

    CALL get_command_argument(1,filename)
    IF (filename == '') THEN
      WRITE(*,*)
      WRITE(*,*) ' Type in your input file name'
      READ(*,'(a)') filename
    END IF

  END IF
ELSE
  filename = InputFile(InputFileCounter)
END IF

INQUIRE(FILE=filename,EXIST=ext)
IF (.NOT. ext) THEN
  WRITE(*,*)
  WRITE(*,*) ' Cannot find input file: ', filename(1:LEN(filename) )
  WRITE(*,*)
  READ(*,*)
  STOP
END IF

OPEN(iunit1,FILE=filename,STATUS='old',ERR=703)
FileOutput = ' '
CALL stringlen(filename,lenInput)
IF (filename(lenInput-1:lenInput) == 'in' .OR. filename(lenInput-1:lenInput) == 'IN') THEN
  FileOutput(1:lenInput-2) = filename(1:lenInput-2)
  FileOutput(lenInput-1:lenInput+1) = 'out'
  OPEN(iunit2,FILE=FileOutput,STATUS='unknown',ERR=704)
  SaveInputFileName = FileOutput
ELSE
  FileOutput = 'crunch.out'
END IF

CALL date_and_time(dumm1,dumm2,dumm3,curr_time)
str_mon = curr_time(2)
str_day = curr_time(3)
str_hr  = curr_time(5)
str_min = curr_time(6)
str_sec = curr_time(7)
str_millisec = curr_time(8)

nin = iunit1
nout = 4
#if !defined(ALQUIMIA)
inquire(file='CrunchJunk2.out',opened=lopen)
IF (lopen) THEN
CLOSE (unit=nout)
END IF
OPEN(UNIT=nout,STATUS='SCRATCH')
#else
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierror)
write(fn,"(a10,i0,a4)")'CrunchJunk',rank,'.out'
write(*,*)fn
OPEN(UNIT=nout,FILE=fn,STATUS='unknown')
#endif

section = 'title'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN
  CALL read_title(nout,ltitle)
ELSE
  WRITE(*,*)
  WRITE(*,*) ' Failed to find title block'
  WRITE(*,*)
END IF

WRITE(iunit2,*)
WRITE(iunit2,*) ' ************************** CrunchFlow ******************************'
WRITE(iunit2,*) '   '
WRITE(iunit2,*) '                  Authors:  C.I. STEEFEL, T. BANDAI, S. MOLINS '

WRITE(iunit2,*) '                      *** Copyright Notice ***          '
WRITE(iunit2,*) ' CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through  '
WRITE(iunit2,*) ' Lawrence Berkeley National Laboratory (subject to receipt of any required approvals   ' 
WRITE(iunit2,*) ' from the U.S. Dept. of Energy). All rights reserved.'
WRITE(iunit2,*)
WRITE(iunit2,*) ' If you have questions about your rights to use or distribute this software, please contact '
WRITE(iunit2,*) ' Berkeley Lab Innovation & Partnerships Office at��IPO@lbl.gov.  '
WRITE(iunit2,*)
WRITE(iunit2,*) ' NOTICE.� This Software was developed under funding from the U.S. Department of Energy and the U.S. Government '
WRITE(iunit2,*) ' consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting '
WRITE(iunit2,*) ' on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, '
WRITE(iunit2,*) ' distribute copies to the public, prepare derivative works, and perform publicly and display'
WRITE(iunit2,*) ' publicly, and to permit other to do so.'
WRITE(iunit2,*) '   '

WRITE(iunit2,*)
WRITE(iunit2,*)
WRITE(iunit2,1010) ltitle
WRITE(iunit2,*)
WRITE(*,*)
CALL stringlen(ltitle,lchar)
WRITE(*,*) ' Title of simulation: ', ltitle(1:72)
WRITE(*,*)

!  *****************RUNTIME BLOCK***********************
#ifndef ALQUIMIA
mpSupplyImplicit=.FALSE.
mpSupplyBidirectional=.FALSE.
#endif
section = 'runtime'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

! Now, find the individual parameters within block

  !Addition of a walltime [min]] Lucien Stolze
  call read_walltime(nin,nx,ny,nz)

  parchar = 'GIMRT'
  parfind = ' '
  GIMRT = .TRUE.
  CALL read_logical(nout,lchar,parchar,parfind,GIMRT)
  IF (GIMRT) THEN
    WRITE(*,*)
    WRITE(*,*) ' --> Running in GIMRT mode (global implicit reaction and transport) '
    WRITE(*,*)
    OS3D = .FALSE.
    petscon = .TRUE.
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' --> Running in OS3D mode (time splitting of reaction and transport) '
    WRITE(*,*)
    OS3D = .TRUE.
    petscon = .FALSE.
    
!!!    write(*,*) ' !!!!!!!!!!!! '
!!!    write(*,*) ' OS3D option disabled until repaired'
!!!    write(*,*) ' !!!!!!!!!!!! '
!!!    write(*,*)
!!!    stop
    
  END IF

  ContactPressureLogical = .FALSE.
  parchar = 'contactpressure'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,ContactPressureLogical)
  
  PseudomorphicLogical = .FALSE.
  parchar = 'pseudomorphic'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,PseudomorphicLogical)
  
  UtahForgeLogical = .FALSE.
  parchar = 'utahforge'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,UtahForgeLogical)
  
  nmmLogical = .FALSE.
  parchar = 'nmm'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,nmmLogical)

  CriticalZone = .FALSE.
  parchar = 'criticalzone'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,CriticalZone)

  parchar = 'saltcreep'
  parfind = ' '
  SaltCreep = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,SaltCreep)

  parchar = 'calcitecreep'
  parfind = ' '
  CalciteCreep = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,CalciteCreep)
  
  parchar = 'SerpentineFracture'
  parfind = ' '
  SerpentineFracture = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,SerpentineFracture)
  
  parchar = 'Stillwater'
  parfind = ' '
  Stillwater = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,Stillwater)
  
  parchar = 'MeterScaleFracture_Veins'
  parfind = ' '
  MeterScaleFracture_Veins = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,MeterScaleFracture_Veins)
  
  parchar = 'BatchReactor'
  parfind = ' '
  BatchReactor = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,BatchReactor)
  
  parchar = 'BatchReactor2'
  parfind = ' '
  BatchReactor2 = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,BatchReactor2)

  parchar = 'montterri'
  parfind = ' '
  MontTerri = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,MontTerri)

  parchar = 'fracturenetwork'
  parfind = ' '
  FractureNetwork = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,FractureNetwork)

  parchar = 'cubiclaw'
  parfind = ' '
  CubicLaw = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,cubiclaw)

  parchar = 'courant_number'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    courfactor = 0.5             ! Use default
  ELSE
    courfactor = realjunk
  END IF

  IF (courfactor <= 0.0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Courant number should be greater than 0'
    WRITE(*,*) ' Courant number specified: ', courfactor
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  IF (OS3D) THEN
    IF (courfactor > 1.0) then
      WRITE(*,*)
      WRITE(*,*) ' Using OS3D option, Courant number should be =< 1 '
      WRITE(*,*) ' Explicit transport is unstable at Courant numbers > 1'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  CALL units_time(nout,section,time_scale)

  parchar = 'timestep_max'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    tstep = 1.0             ! Use default
  ELSE
    tstep = realjunk
    tstep = tstep*time_scale
  END IF

  parchar = 'timestep_init'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    delt = 1.e-10           ! Use default
  ELSE
    delt = realjunk
    ! Zhi Li commented out this line!
    delt = delt*time_scale
  END IF
  deltmin = delt

  parchar = 'database'
  parfind = ' '
  data1 = ' '
  CALL readCaseSensitive(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN  !
    data1 = ' '             ! Use default
  ELSE
    data1 = dumstring
  END IF

  parchar = 'aqueousdatabase'
  parfind = ' '
  AqueousKineticFile = ' '
  CALL readCaseSensitive(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN  !
    AqueousKineticFile = ' '
  ELSE
    AqueousKineticFile = dumstring
  END IF

  parchar = 'catabolicdatabase'
  parfind = ' '
  CatabolicKineticFile = ' '
  CALL readCaseSensitive(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN  !
    CatabolicKineticFile = ' '
  ELSE
    CatabolicKineticFile = dumstring
  END IF

  IF (NumInputFiles > 1) THEN
    CONTINUE
  ELSE
    ALLOCATE(stringarray(100))

    parchar = 'later_inputfiles'
    parfind = ' '
    lenarray = 0

    CALL read_multstring(nout,lchar,parchar,parfind,stringarray,lenarray,section)

    IF (parfind == ' ') THEN
      NumInputFiles = 1
      InputFileCounter = 1
    ELSE
      NumInputFiles = lenarray + 1

      IF (ALLOCATED(InputFile)) THEN
        DEALLOCATE(InputFile)
        ALLOCATE(InputFile(NumInputFiles))
      ELSE
        ALLOCATE(InputFile(NumInputFiles))
      END IF

      InputFile(1) = filename
      IF (NumInputFiles > 1) THEN
        DO i = 2,NumInputfiles
          InputFile(i) = stringarray(i-1)
        END DO
      END IF
      InputFileCounter = 1

    END IF

    DEALLOCATE(stringarray)

  END IF

  time_scale = 1.0d0

  parchar = 'density_module'
  parfind = ' '
  DensityModule = ' '
  CALL readCaseSensitive(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN  ! Parameter "time_units" not found
    DensityModule = 'temperature'             ! Use default
  ELSE
    DensityModule = dumstring
  END IF

! Check to see that the density module chosen is recognized

  IF (DensityModule == 'temperature') THEN
    CONTINUE
  ELSE IF (DensityModule == 'sodium_nitrate') THEN   !  Check later that sodium and nitrate are in system
    CONTINUE
  ELSE IF (DensityModule == 'sodium_chloride') THEN  !  Check later that sodium and chloride are in system
    CONTINUE
  ELSE IF (DensityModule == 'potassium_nitrate') THEN  !  Check later that potassium and chloride are in system
    CONTINUE
  ELSE IF (DensityModule == 'calcium_nitrate') THEN  !  Check later that potassium and chloride are in system
    CONTINUE
  ELSE IF (DensityModule == 'martin') THEN
  CONTINUE
  ELSE
    CALL stringlen(DensityModule,lchar)
    WRITE(*,*)
    WRITE(*,*) ' Density module not recognized: ', DensityModule(1:lchar)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  parchar = 'fix_saturation'
  parfind = ' '
  realjunk = 1.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter fix_saturation not found
    FixSaturation = 1.0d0
  ELSE
    IF (realjunk > 0.0d0 .AND. realjunk <= 1.0d0) THEN
      FixSaturation = realjunk
      IF (realjunk == 1.0d0) THEN
        isaturate = 0
      ELSE
        isaturate = 1
        WRITE(*,*)
        WRITE(*,*) ' Liquid saturation: ', FixSaturation
        WRITE(*,*) ' Running as an unsaturated problem'
        WRITE(*,*)
      END IF
      WRITE(*,*) ' Constant liquid saturation: ', FixSaturation
      GO TO 5014
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Liquid saturation should be greater than zero and <= 1.0'
      WRITE(*,*) ' Liquid saturation value: ', realjunk
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  parchar = 'read_saturationfile'
  parfind = ' '
  SaturationFile = ' '
  CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,SaturationFileFormat)
  IF (parfind == ' ') THEN
   SaturationFile = ' '             ! No default
  !!  Check to make sure the user is not using the old designator "read_saturation"
    parchar = 'read_saturation'
    parfind = ' '
    CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,SaturationFileFormat)
    IF (parfind == 'read_saturation') THEN
      WRITE(*,*)
      WRITE(*,*) 'Keyword "read_saturation" now obsolete--use "read_saturationfile"'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  ELSE
    SaturationFile = dumstring
  END IF

  5014 CONTINUE

  parchar = 'CylindricalDivideVolume'
  parfind = ' '
  CylindricalDivideVolume = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,CylindricalDivideVolume)

  parchar = 'Benchmark'
  parfind = ' '
  Benchmark = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,Benchmark)

  parchar = 'DampRateInLowPorosity'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter DampRateInLowPorosity not found
    PorosityDamp = 1.0d0            ! Use default
  ELSE
    PorosityDamp = realjunk
  END IF

  DampRateInLowPorosity = .FALSE.
  IF (PorosityDamp < 1.0d0) THEN
    DampRateInLowPorosity = .TRUE.
  END IF

  !!    **********************  Solver Methods   ***********************

  parchar = 'hindmarsh'
  parfind = ' '
  SolveHindmarsh = .FALSE.
  ihindmarsh = 1
  CALL read_logical(nout,lchar,parchar,parfind,SolveHindmarsh)
  IF (SolveHindmarsh) THEN
    ihindmarsh = 1
    petscon = .FALSE.
  ELSE
    ihindmarsh = 0
    IF (GIMRT) THEN
      petscon = .TRUE.
    END IF
  END IF

  !!  Check first for generic solvers and preconditioners (not for GIMRT block solvers)

  parchar = 'solver'
  parfind = ' '
  SolverMethod = ' '
  CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
   SolverMethod = 'bcgs'             ! Use default
  ELSE
    SolverMethod = dumstring
  END IF

  ! Check to see that the solver method is recognized, first for generic linear solves (diffusion, etc.)

  IF (SolverMethod == 'gmres') THEN
    CONTINUE
  ELSE IF (SolverMethod == 'bicg') THEN    !!! biconjugate gradient method
    CONTINUE
  ELSE IF (SolverMethod == 'bcgs') THEN    !!! Stabilized Biconjugate Gradien
    CONTINUE
  ELSE IF (SolverMethod == 'direct') THEN
    CONTINUE
  ELSE
    CALL stringlen(SolverMethod,lchar)
    WRITE(*,*)
    WRITE(*,*) ' Solver method not recognized: ', SolverMethod(1:lchar)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  parchar = 'pc'
  parfind = ' '
  PCMethod = ' '
  CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
    PCMethod = 'ilu'             ! Use default
  ELSE
    PCMethod = dumstring
  END IF

  IF (SolverMethod == 'direct') THEN
    PCMethod = 'direct'
  END IF

  ! Check to see that the preconditioner method is recognized

  IF (PCMethod == 'ilu') THEN
    CONTINUE
  ELSE IF (PCMethod == 'jacobi') THEN
    CONTINUE
  ELSE IF (PCMethod == 'direct') THEN
    CONTINUE
  ELSE
    CALL stringlen(PCMethod,lchar)
    WRITE(*,*)
    WRITE(*,*) ' Generic preconditioner method not recognized: ', PCMethod(1:lchar)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  parchar = 'pclevel'
  parfind = ' '
  intjunk = 0
  CALL read_integer(nout,lchar,parchar,parfind,intjunk,section)
  IF (parfind == ' ') THEN
    Level = 5                 ! Use default
  ELSE
    Level = intjunk
    IF (Level < 0) THEN
      WRITE(*,*)
      WRITE(*,*) ' Level for ILU preconditioner fill less than 0 not allowed'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  !!    IF (Level > 5) THEN
  !!      Level = 5
  !!    ELSE IF (Level < 0) THEN
  !!      WRITE(*,*)
  !!      WRITE(*,*) ' Level for ILU preconditioner fill less than 0 not allowed'
  !!      WRITE(*,*)
  !!      READ(*,*)
  !!      STOP
  !!    END IF
  END IF
  !!    *************************************************

  parchar = 'gimrt_solver'
  parfind = ' '
  GIMRT_SolverMethod = ' '
  CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
   GIMRT_SolverMethod = 'gmres'             ! Use default
  ELSE
    GIMRT_SolverMethod = dumstring
  END IF

  IF (GIMRT_SolverMethod == 'gmres') THEN
    CONTINUE
  elseif  (GIMRT_SolverMethod == 'lgmres') THEN
    CONTINUE
  ELSE IF (GIMRT_SolverMethod == 'bcgs') THEN
    CONTINUE
  ELSE
    CALL stringlen(GIMRT_SolverMethod,lchar)
    WRITE(*,*)
    WRITE(*,*) ' GIMRT solver method not recognized: ', GIMRT_SolverMethod(1:lchar)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  parchar = 'gimrt_pc'
  parfind = ' '
  GIMRT_PCMethod = ' '
  CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
    GIMRT_PCMethod = 'bjacobi'             ! Use default
  ELSE
    GIMRT_PCMethod = dumstring
  END IF

  ! Check to see that the preconditioner method is recognized

  IF (GIMRT_PCMethod == 'bjacobi') THEN
    CONTINUE
  ELSE IF (GIMRT_PCMethod == 'lu') THEN
    CONTINUE
  ELSE IF (GIMRT_PCMethod == 'ilu') THEN
    CONTINUE
  ELSE
    CALL stringlen(GIMRT_PCMethod,lchar)
    WRITE(*,*)
    WRITE(*,*) ' GIMRT preconditioner method not recognized: ', GIMRT_PCMethod(1:lchar)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  parchar = 'gimrt_pclevel'
  parfind = ' '
  intjunk = 0
  CALL read_integer(nout,lchar,parchar,parfind,intjunk,section)
  IF (parfind == ' ') THEN
    GIMRTLevel = 1                 ! Use default
  ELSE
    GIMRTLevel = intjunk
    IF (GIMRTLevel > 5) THEN
      GIMRTLevel = 5
    ELSE IF (GIMRTLevel < 0) THEN
      WRITE(*,*)
      WRITE(*,*) ' Level for ILU preconditioner fill less than 0 not allowed'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  parchar = 'GIMRT_rtolksp'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    GIMRTRTOLKSP = 1.0D-09            ! Use default
  ELSE
    GIMRTRTOLKSP = realjunk
  END IF
  IF (GIMRTRTOLKSP < 1.0D-10) THEN
    GIMRTRTOLKSP = 1.0D-10
  END IF

  parchar = 'screen_output'
  parfind = ' '
  intjunk = 1
  CALL read_integer(nout,lchar,parchar,parfind,intjunk,section)
  IF (parfind == ' ') THEN
    IF (GIMRT) THEN
      ScreenInterval = 1                 ! Use default
    ELSE
      ScreenInterval = 10
    END IF
  ELSE
    ScreenInterval = intjunk
  END IF

  parchar = 'time_tolerance'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    ttol = 0.001            ! Use default
  ELSE
    ttol = realjunk
  END IF

  ResidualTolerance = 0.0d0
  parchar = 'ResidualTolerance'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    ResidualTolerance = 0.0d0            ! Use default
  ELSE
    ResidualTolerance = realjunk
  END IF

  parchar = 'correction_max'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    corrmax = 2.0           ! Use default
  ELSE
    corrmax = realjunk
  END IF
  
  ! Maximum Newton correction for H+
  parchar = 'correction_max_ph'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN
    MaximumCorrection_pH = 1.0D0
  ELSE
    MaximumCorrection_pH = realjunk
  END IF

  ! Maximum Newton correction for O2(aq)
  parchar = 'correction_max_o2'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN
    MaximumCorrection_O2 = 2.0D0
  ELSE
    MaximumCorrection_O2 = realjunk
  END IF

  ! Check validity of Newton correction limits
  IF (corrmax <= 0.0D0 .OR. &
      MaximumCorrection_pH <= 0.0D0 .OR. &
      MaximumCorrection_O2 <= 0.0D0) THEN
    WRITE(*,*) ' Newton correction limits must be positive'
    STOP
  END IF

  parchar = 'dissolution_max'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    vdissmax = 0.001          ! Use default
  ELSE
    vdissmax = realjunk
  END IF

  parchar = 'precipitation_max'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter timestep_max not found
    vpptmax = 0.001          ! Use default
  ELSE
    vpptmax = realjunk
  END IF

  parchar = 'debye-huckel'
  parfind = ' '
  activity_dbh = .true.
  CALL read_logical(nout,lchar,parchar,parfind,activity_dbh)
  IF (activity_dbh) THEN
    igamma = 3
    WRITE(*,*) ' Extended Debye-Huckel activity model'
  ELSE
    igamma = 0
    WRITE(*,*) ' Unit activity coefficients'
  END IF

  parchar = 'lag_activity'
  parfind = ' '
  lag_activity =  .false.
  CALL read_logical(nout,lchar,parchar,parfind,lag_activity)
  IF (activity_dbh) THEN
    IF (lag_activity) THEN
      igamma = 3
  !!      WRITE(*,*) ' Lagging activity coefficients by one timestep'
    ELSE
      igamma = 2
      WRITE(*,*) ' Updating activity coeffs every Newton step'
    END IF
  ELSE
    igamma = 0
  END IF

  parchar = 'database_sweep'
  parfind = ' '
  database_sweep = .false.
  CALL read_logical(nout,lchar,parchar,parfind,database_sweep)
  IF (database_sweep) THEN
    icomplete = 1
    WRITE(*,*) ' Sweeping database to find additional species, gases, and minerals'
  ELSE
    icomplete = 0
  END IF

  parchar = 'ReadGeochemicalConditions'
  parfind = ' '
  ReadGeochemicalConditions = .false.
  CALL read_logical(nout,lchar,parchar,parfind,ReadGeochemicalConditions)

  parchar = 'Qingyun'
  parfind = ' '
  Qingyun = .false.
  CALL read_logical(nout,lchar,parchar,parfind,Qingyun)

  parchar = 'ForsteriteCapillary'
  parfind = ' '
  ForsteriteCapillary = .false.
  CALL read_logical(nout,lchar,parchar,parfind,ForsteriteCapillary)

  parchar = 'HanfordStrontium'
  parfind = ' '
  HanfordStrontium = .false.
  CALL read_logical(nout,lchar,parchar,parfind,HanfordStrontium)

  parchar = 'GMSsecondary'
  parfind = ' '
  GMSsecondary = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,GMSsecondary)

  parchar = 'GMSmineral'
  parfind = ' '
  GMSmineral = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,GMSmineral)

  IF (GMSsecondary) THEN
    IF (GMSmineral) THEN
      WRITE(*,*)
      WRITE(*,*)
      WRITE(*,*) ' Both GMSsecondary and GMSmineral options selected'
      WRITE(*,*) ' ---> If you want to output a sweep of the mineral database, '
      WRITE(*,*) '          Turn GMSsecondary off   '
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  IF (GMSsecondary .OR. GMSmineral) THEN
    icomplete = 1
  END IF

  parchar = 'reaction_path'
  parfind = ' '
  reaction_path = .false.
  CALL read_logical(nout,lchar,parchar,parfind,reaction_path)
  IF (reaction_path) THEN
    ipath = 1
  ELSE
    ipath = 0
  END IF

  !  Logical "speciate_only" instructs code to skip mineral kinetics section

  parchar = 'speciate_only'
  parfind = ' '
  onlyspeciate = .false.
  CALL read_logical(nout,lchar,parchar,parfind,onlyspeciate)
  IF (onlyspeciate) THEN
    ispeciate = 1
  ELSE
    ispeciate= 0
  END IF
  
  UseDiffusionLimit = .FALSE.
  parchar = 'UseDiffusionLimit'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,UseDiffusionLimit)

#ifndef ALQUIMIA
  ! The live multiphase dispatch precedes the legacy TRANSPORT scaling.
  ! Read a separate SI diffusivity rather than using stale/scaled dcoeff
  ! or the porous-medium transport diffusivity.
  mpSupplyDiffusivity=-1.0_DP
  mpSupplyLength=1.0E-5_DP
  parchar='multiphase_supply_implicit'
  parfind=' '
  CALL read_logical(nout,lchar,parchar,parfind,mpSupplyImplicit)
  IF (mpSupplyImplicit .AND. .NOT.UseDiffusionLimit) &
      ERROR STOP 'multiphase_supply_implicit requires UseDiffusionLimit.'
  parchar='multiphase_supply_bidirectional'
  parfind=' '
  CALL read_logical(nout,lchar,parchar,parfind,mpSupplyBidirectional)
  IF (mpSupplyBidirectional .AND. .NOT.mpSupplyImplicit) &
      ERROR STOP 'multiphase_supply_bidirectional requires multiphase_supply_implicit.'
  IF (UseDiffusionLimit) THEN
    parchar='multiphase_supply_diffusivity'
    parfind=' '
    realjunk=0.0_DP
    CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
    IF (parfind/=' ') mpSupplyDiffusivity=realjunk
    parchar='multiphase_supply_length'
    parfind=' '
    realjunk=0.0_DP
    CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
    IF (parfind/=' ') mpSupplyLength=realjunk
  END IF
#endif

  parchar = 'generic_rates'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter "generic_rates" not found
    genericrates = .FALSE.
    igenericrates = 0
  ELSE
    genericrates =  .TRUE.
    igenericrates = 1
    RateGeneric = realjunk
  END IF

  !  If speciation only is specified, turn off "generic rates" option

  IF (ispeciate == 1) THEN
    igenericrates = 0
  END IF

  restartfile = ' '
  CALL read_restart(nout)
  IF (restartfile == ' ') THEN
    irestart = 0
  ELSE
    irestart = 1
  END IF

  parchar = 'save_restart'
  parfind = ' '
  RestartOutputFile = ' '
  CALL readCaseSensitive(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN  !
    RestartOutputFile = 'crunch.rst'             ! Use default
  ELSE
    RestartOutputFile = dumstring
  END IF

  Rectangular = .TRUE.
  Cylindrical = .FALSE.
  CALL read_coordinates(nout)

  NuftFile = ' '
  CALL read_nuft(nout)
  IF (NuftFile == ' ') THEN
    ReadNuft = .FALSE.
  ELSE
    ReadNuft = .TRUE.
  END IF

  xtool = .FALSE.
  tecplot = .TRUE.
  xmgr = .FALSE.
  kaleidagraph = .FALSE.
  nview = .FALSE.
  originlab = .FALSE.
  CALL read_graphics(nout)

  IF (tecplot .OR. kaleidagraph .OR. originlab) THEN
    CONTINUE
  ELSE
    kaleidagraph = .TRUE.
  END IF

  master = ' '
  CALL read_master(nout)

  parchar = 'streamtube'
  parfind = ' '
  streamtube = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,streamtube)
  parchar = 'steady_state'
  parfind = ' '
  RunToSteady = .false.
  CALL read_steady(nout,lchar,parchar,parfind,RunToSteady)

  parchar = 'Duan'
  parfind = ' '
  Duan = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,Duan)
  IF (Duan) THEN
    write(*,*) ' Duan option temporarily disabled'
    write(*,*)
    stop
  END IF

  parchar = 'Duan2006'
  parfind = ' '
  Duan2006 = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,Duan2006)
  IF (Duan) THEN
    Duan2006 = .FALSE.
  END IF
  IF (Duan2006) THEN
    write(*,*) ' Duan2006 option temporarily disabled'
    write(*,*)
    stop
  END IF

  parchar = 'SetSurfaceAreaConstant'
  parfind = ' '
  SetSurfaceAreaConstant = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,SetSurfaceAreaConstant)

  !! Inhibit the consumption of minerals for running model spinup: (Stolze Lucien)
  parchar = 'model_spinup'
  parfind = ' '
  spinup = .false.
  CALL read_logical(nout,lchar,parchar,parfind,spinup)

  !! Cyclical reading of all time series based on 1 year time series (applied to infiltration, evaporation, transpiration, temperature) Stolze Lucien
  TS_1year = .FALSE.
  parchar = 'timeseries_cyclic_1year'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,TS_1year)

  !! Keep biomass fixed, Stolze Lucien
  parchar = 'biomassfixed'
  parfind = ' '
  biomassfixed = .false.
  CALL read_logical(nout,lchar,parchar,parfind,biomassfixed)

  !! Generate velocity vector for velocity_read
  parchar = 'generate_velocity_vector'
  parfind = ' '
  generate_velocity_vector = .false.
  CALL read_logical(nout,lchar,parchar,parfind,generate_velocity_vector)

  parchar = 'Inagaki'
  parfind = ' '
  inagaki = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,inagaki)

  parchar = 'InagakiDensify'
  parfind = ' '
  inagaki = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,inagaki2)

  parchar = 'OelkersRateLaw'
  parfind = ' '
  OelkersRateLaw = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,OelkersRateLaw)

  parchar = 'BurchRateLaw'
  parfind = ' '
  BurchRateLaw = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,BurchRateLaw)

  parchar = 'HellmannRateLaw'
  parfind = ' '
  HellmannRateLaw = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,HellmannRateLaw)

  parchar = 'SilicaRateLaw'
  parfind = ' '
  SilicaRateLaw = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,SilicaRateLaw)

  parchar = 'OelkersRateLaw'
  parfind = ' '
  OelkersRateLaw = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,OelkersRateLaw)
  
  parchar = 'ReadMineralFile'
  parfind = ' '
  ReadMineralFile = .FALSE.
  CALL read_logical(nout,lchar,parchar,parfind,ReadMineralFile)

!!!  END IF

  parchar = 'OvershootTolerance'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter "OvershootTolerance" not found
    voltol = 1.0D-05             ! Use default
  ELSE
    voltol = realjunk
  END IF

  LagSurface = 0.0

ELSE
    
  WRITE(*,*) ' Failed to find runtime parameters block'
  WRITE(*,*) ' ---> Using default values'
  WRITE(*,*)
  tstep =  1.0
  delt = 1.e-09
  ttol = 0.005
  corrmax = 2.0
  vdissmax = 0.001
  vpptmax  = 0.001
  master  = ' '  ! If none provided, get one later from species list
  igamma  = 3
  icomplete = 0
  ipath = 1
  ispeciate= 0
  igenericrates = 0
  irestart = 0
  GIMRT = .TRUE.
  OS3D = .FALSE.
  modflow = .FALSE.
  RunToSteady = .FALSE.
  giambalvo = .FALSE.
  xtool = .FALSE.
  tecplot = .FALSE.
  xmgr = .FALSE.
  nview = .FALSE.
  kaleidagraph = .TRUE.
  ReadNuft = .FALSE.
  Rectangular = .TRUE.
  Cylindrical = .FALSE.
  Spherical = .FALSE.
  courfactor = 0.5
  DensityModule = 'temperature'
  SolverMethod = 'bicg'
  level = 2
  GIMRT_PCMethod = 'bjacobi'
  GIMRT_SolverMethod = 'gmres'
  PCMethod = 'ilu'
  GMSsecondary = .FALSE.
  GMSmineral = .FALSE.
  data1 = ' '
  PorosityFile = ' '
  SaturationFile = ' '
  FixSaturation = 1.0
  ihindmarsh = 1
  ScreenInterval = 1
  RestartOutputFile = 'crunch.rst'
  NumInputFiles = 1
  InputFileCounter = 1
  KateMaher = .FALSE.
  BurchRateLaw = .FALSE.
  OelkersRateLaw = .FALSE.
  HellmannRateLaw = .FALSE.
  SilicaRateLaw = .FALSE.
  voltol = 1.0D-05
  
END IF

!  ***********  Database block  *****************

section = 'database'
CALL readblock(nin,nout,section,found,ncount)

IF (data1 == ' ') THEN
  IF (found) THEN
    CALL read_dbs(nout,data1)
  ELSE
    CONTINUE
  END IF
ELSE
  CONTINUE
END IF

WRITE(iunit2,*)
WRITE(iunit2,*)
WRITE(iunit2,2101) data1
WRITE(iunit2,*)
WRITE(*,*)
WRITE(*,2101) data1

!  ***********  End Database block  ****************

!  *****  TEMPERATURE BLOCK  ********************

section = 'temperature'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

  !**************
  !Temperature fixed and homogeneous
  parchar = 'set_temperature'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter set_temperature not found
    tinit = 25.0
    tgrad = 0.0
    jtemp = 0
  ELSE
    tinit = realjunk
    tgrad = 0.0
    jtemp = 0
  !!   WRITE(*,5012)  tinit
  END IF

  !Temperature gradient
  parchar = 'temperature_gradient'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter temperature_grad not found
    tgrad = 0.0
    jtemp = 0
  !!    WRITE(*,*) ' No temperature gradient specified'
  ELSE
    tgrad = realjunk
    jtemp = 1
    WRITE(*,5013)  tgrad
  END IF

  !**************
  !Read temperature distribution from file
  parchar = 'read_temperaturefile'
  parfind = ' '
  TFile = ' '
  CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,TemperatureFileFormat)
  IF (parfind == ' ') THEN
   TFile = ' '             ! No default
  !!  Check to make sure the user is not using the old designator "read_temperature"
    parchar = 'read_temperature'
    parfind = ' '
    CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,TemperatureFileFormat)
    IF (parfind == 'read_temperature') THEN
      WRITE(*,*)
      WRITE(*,*) 'Keyword "read_temperature" now obsolete--use "read_temperaturefile"'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  ELSE
    TFile = dumstring
    jtemp = 2              !!! Read temperature from file
  END IF
  !**************

  parchar = 'RunIsothermal'
  parfind = ' '
  RunIsothermal = .false.
  CALL read_logical(nout,lchar,parchar,parfind,RunIsothermal)

  IF (RunIsothermal .AND. tgrad /= 0.0d0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Isothermal run incompatible with temperature gradient'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  IF (RunIsothermal .AND. tfile /= ' ') THEN
    WRITE(*,*)
    WRITE(*,*) ' Isothermal run incompatible with temperature file read'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF


  !****************
  !Edit by Lucien Stolze, June 2023
  !Temperature time series + zonation
  ! ************************************
  nb_temp_ts = 0
  nb_temp_fix = 0
  boolreg = .false.
  RunTempts = .false.  
  ! ************************************
  CALL read_tempreg(nout,dumstring,TemperatureFileFormat,boolreg)
  IF (boolreg) THEN
    jtemp = 3
    TFile = dumstring
  ENDIF
  t_default = 25
  CALL read_tempts(nout,tslength,t_default)
  !****************

ELSE

  WRITE(*,*) ' Temperature parameters not found'
  WRITE(*,*) ' Using defaults'
  jtemp = 0
  tinit = 25.0
  tgrad = 0.0
  TFile = ' '

END IF

!  ***********************************************************
!  ****************CALL READ98********************************

CALL FirstAllocation()

dxxt = 0.0d0
dyyt = 0.0d0
dzzt = 0.0d0
dxxt = 0.0d0
dyyt = 0.0d0
dzzt = 0.0d0
muaq = 0.0d0
mugas = 0.0d0
musurf = 0.0d0
muexc = 0.0d0
ndepend = 0
kcrossaff = 0
nmonod = 0
ninhibit = 0
ndepend = 0
bfit = 0.0
jxseries = 1
jyseries = 1
jzseries = 1
iedl = 0

if (.not.allocated(pH)) ALLOCATE(pH(mchem))
if (.not.allocated(guesspH)) ALLOCATE(guesspH(mchem))
if (.not.allocated(constraint)) ALLOCATE(constraint(nc,mchem))

IF (Duan .OR. Duan2006) THEN
  if (.not.allocated(vrINitial)) ALLOCATE(vrINitial(mchem))
END IF

AffinityDepend1 = 1.0d0
AffinityDepend2 = 1.0d0
AffinityDepend3 = 1.0d0

LocalEquilibrium = .FALSE.

CALL read98(ncomp,nspec,nkin,nrct,ngas,nsurf,nsurf_sec,data1,icomplete,  &
  ispeciate,igenericrates,GMSsecondary,GMSmineral,RateGeneric)

!!  Check to see if a NUCLEATION block is required based on what is in database file (type = nucleation, imintype = 10)

NeedNucleationBlock = .FALSE.
DO k = 1,nrct
  DO np = 1,nreactmin(k)
    IF (imintype(np,k) == 10) THEN
       npFlag = np
       kFlag = k
       NeedNucleationBlock = .TRUE.
    END IF
  END DO
END DO

!!  Now check for nucleation block

!      *****************NUCLEATION SECTION***********************

section = 'nucleation'

CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

  IF (ALLOCATED(NucleationMineral)) THEN
  DEALLOCATE(NucleationMineral)
  END IF
  ALLOCATE(NucleationMineral(50))
  NucleationMineral = ' '

  IF (ALLOCATED(NameNucleationPathway)) THEN
  DEALLOCATE(NameNucleationPathway)
  END IF
  ALLOCATE(NameNucleationPathway(50))
  NameNucleationPathway = ' '

  IF (ALLOCATED(NucleationSurface)) THEN
  DEALLOCATE(NucleationSurface)
  END IF
  ALLOCATE(NucleationSurface(nreactmax,nrct))
  NucleationSurface = 0

  IF (ALLOCATED(kNucleationPath)) THEN
  DEALLOCATE(kNucleationPath)
  END IF
  ALLOCATE(kNucleationPath(50))
  kNucleationPath = 0
  IF (ALLOCATED(npNucleationPath)) THEN
  DEALLOCATE(npNucleationPath)
  END IF
  ALLOCATE(npNucleationPath(50))
  npNucleationPath = 0

  IF (ALLOCATED(Azero25C)) THEN
    DEALLOCATE(Azero25C)
    ALLOCATE(Azero25C(nreactmax,nrct))
  ELSE
    ALLOCATE(Azero25C(nreactmax,nrct))
  END IF
  Azero25C = 0.0d0
  IF (ALLOCATED(Bnucleation)) THEN
    DEALLOCATE(Bnucleation)
    ALLOCATE(Bnucleation(nreactmax,nrct))
  ELSE
    ALLOCATE(Bnucleation(nreactmax,nrct))
  END IF
  Bnucleation = 0.0d0
  IF (ALLOCATED(sigmaNucleation)) THEN
    DEALLOCATE(sigmaNucleation)
    ALLOCATE(sigmaNucleation(nreactmax,nrct))
  ELSE
    ALLOCATE(sigmaNucleation(nreactmax,nrct))
  END IF
  sigmaNucleation = 0.0d0
  IF (ALLOCATED(SurfaceAreaNucleation)) THEN
    DEALLOCATE(SurfaceAreaNucleation)
    ALLOCATE(SurfaceAreaNucleation(nreactmax,nrct))
  ELSE
    ALLOCATE(SurfaceAreaNucleation(nreactmax,nrct))
  END IF
  SurfaceAreaNucleation = 0.0d0
  IF (ALLOCATED(SumMineralSurfaceArea)) THEN
    DEALLOCATE(SumMineralSurfaceArea)
    ALLOCATE(SumMineralSurfaceArea(nreactmax,nrct))
  ELSE
    ALLOCATE(SumMineralSurfaceArea(nreactmax,nrct))
  END IF
  IF (ALLOCATED(HomogeneousNucleation)) THEN
    DEALLOCATE(HomogeneousNucleation)
    ALLOCATE(HomogeneousNucleation(nreactmax,nrct))
  ELSE
    ALLOCATE(HomogeneousNucleation(nreactmax,nrct))
  END IF
  SumMineralSurfaceArea = .FALSE.
  HomogeneousNucleation = .FALSE.

!!  Based on MINERAL block in input file, identify nucleation pathways

  knucl = 0
  DO k = 1,nrct
    DO np = 1,nreactmin(k)
      IF (imintype(np,k) == 10) THEN
        knucl = knucl + 1
        NucleationMineral(knucl) = umin(k)
        NameNucleationPathway(knucl) =   rlabel(np,k)
        kNucleationPath(knucl) = k
        npNucleationPath(knucl) = np
      END IF
    END DO
  END DO

  NucleationPaths = knucl

  REWIND nout

  !!! Loop over nucleation pathways provided in input file (or database file)
  do_input_pathways: DO knucl=1,nucleationpaths

  ! read all necessary pathways (reactions) from file
    do_nucleationpathways: DO     !!  This is a loop through the multiple? namelist entries in the NUCLEATION block

    !!!   initialize namelist variables before reading it in from file
    !!!  Mineral        = Calcite
    !!!  label          = nucleatecalcite
    !!!  Azero25C       = 0.01
    !!!  Bnucleation    = 0.009
    !!!  Sigma(mJ/m2)   = 97.0
    !!!  SSA(m2/g)      = 1.0
    !!!  Surface        = all


  !   read 'Nucleation' namelist from file ***
      read(nout,nml=Nucleation,iostat=ios)

  !   result from read (IOS)
      IF (ios == 0) THEN

  !     successful read, compare to nucleation pathway specified in input file (or database file??)

!! Point from list of names derived from input file (or database) to what is read in the namelist
        IF (NucleationMineral(knucl) == NameMineral .and. NameNucleationPathway(knucl)== label) THEN

          k = kNucleationPath(knucl)
          np = npNucleationPath(knucl)
          Azero25C(np,k) = A_zero25C
          Bnucleation(np,k) = B_nucleation
          SigmaNucleation(np,k) = Sigma_mJm2
          SurfaceAreaNucleation(np,k) = SSA_m2g

          IF (surface == 'none' .OR. surface == 'NONE' .OR. surface == 'None.') THEN
            HomogeneousNucleation(np,k) = .TRUE.
          ELSE IF (surface == 'all' .OR. surface == 'ALL' .OR. surface == 'All') THEN
            HomogeneousNucleation(np,k) = .FALSE.
            SumMineralSurfaceArea(np,k) = .TRUE.
          ELSE
            HomogeneousNucleation(np,k) = .FALSE.
            SumMineralSurfaceArea(np,k) = .FALSE.
            !! Find the mineral number for the nucleation surface
            NucleationSurface(np,k) = 0
            DO kk = 1,nrct
              IF (umin(kk) == Surface) then
                NucleationSurface(np,k) = kk
              END IF
            END DO

            IF (NucleationSurface(np,k) == 0) THEN
              WRITE(*,*)
              WRITE(*,*) ' Mineral surface for nucleation not found in list'
              WRITE(*,*) ' Looking for: ', Surface
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF

          END IF

  !!!     rewind the file 
          rewind(nout)
          EXIT do_nucleationpathways

        ELSE
          CYCLE do_nucleationpathways

        END IF

      ELSE IF (ios < 0) THEN

    !   no more nucleation pathways to read
        write(*,*)'End of file'
        exit do_nucleationpathways

      ELSE IF (ios > 0) THEN

    !!      write(*,nml=Nucleation)
        write(*,*)' Error reading Nucleation namelist: goodbye'
        stop

      END IF

    END DO do_nucleationpathways

  END DO do_input_pathways

ELSE

  IF (NeedNucleationBlock) THEN
    WRITE(*,*)
    WRITE(*,*) ' Nucleation type rate law found listed in database'
    WRITE(*,*) ' No NUCLEATION block found'
    WRITE(*,*)
    write(*,*) ' Mineral: ',umin(kFlag)
    WRITE(*,*) ' Label:   ',rlabel(npFlag,kFlag)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

END IF          !!!!  End of nucleation read

!!! ****************  End of NUCLEATION READ  ***************
!!! *********************************************************


!!! Check for H2O and make sure it is in the list of Primary Species
H2Ofound = .FALSE.
DO i = 1,ncomp
  IF (ulab(i) == 'H2O' .OR. ulab(i) == 'HHO') THEN
    H2Ofound = .TRUE.
  END IF
END DO

IF (.NOT. H2Ofound) THEN
  write(*,*)
  write(*,*) ' H2O must be present in list of PRIMARY SPECIES'
  write(*,*) ' Add "H2O" to the end of the PRIMARY SPECIES list'
  write(*,*)
  STOP
END IF


IF (master == ' ') then
  DO ik = 1,ncomp+nspec
    IF (ulab(ik) == 'H+' .OR. ulab(ik) == 'pH' .OR. ulab(ik) == 'ph') THEN
      master = 'H+'
    END IF
  END DO
  DO ik = 1,ncomp+nspec
    IF (ulab(ik) == 'O2(aq)') THEN
      master = 'O2(aq)'
    END IF
  END DO
  IF (master == ' ') THEN
    master = ulab(1)
  END IF
END IF

!! Check to see if CO2(aq) is a primary species if Duan activity option is selected

CheckDuan = .FALSE.
DO i = 1,ncomp
  IF (ulab(i) == 'CO2(aq)') THEN
    CheckDuan = .TRUE.
  END IF
END DO

IF (.NOT. CheckDuan) THEN
  IF (Duan) THEN
    write(*,*)
    write(*,*) ' Duan option should be used with CO2(aq) as a primary species'
    write(*,*)
    read(*,*)
    stop
  ELSE IF (Duan2006) THEN
    write(*,*)
    write(*,*) ' Duan2006 option should be used with CO2(aq) as a primary species'
    write(*,*)
    read(*,*)
    stop
  END IF
END IF

IF (OelkersRateLaw) THEN
  WRITE(*,*)
  WRITE(*,*) ' Oelkers Rate Law no longer hardwired--Use HyperbolicInhibition in "Dependence" '
  WRITE(*,*)
  READ(*,*)
  STOP

END IF

!  Output info about minerals here

WRITE(iunit2,*) ' ***KINETIC INPUTS***'
WRITE(iunit2,*)
WRITE(iunit2,*) '  MINERAL'
WRITE(iunit2,*)

DO i = 1,nc
  DO nco = 1,mchem
    constraint(i,nco) = ' '
  END DO
END DO

!         *********** ION EXCHANGE SECTION **************

section='ion_exchange'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

  CALL read_exchange(nout,ncomp,nexchange,data1,nexch_sec,nkin)

  IF (ALLOCATED(icec)) THEN
    DEALLOCATE(icec)
    ALLOCATE(icec(nexchange))
  ELSE
    ALLOCATE(icec(nexchange))
  END IF

ELSE
  WRITE(*,*)
  WRITE(*,*) ' No ion exchange block found'
  WRITE(*,*)
END IF

!  Now, check to see that species dependences specified for mineral
!  rate laws involve secondary aqueous species, exchange species, or
!  surface complexes (only primary species checked so far)

IF (ALLOCATED(ndependsurf)) THEN
  DEALLOCATE(ndependsurf)
  ALLOCATE(ndependsurf(nreactmax,nkin))
ELSE
  ALLOCATE(ndependsurf(nreactmax,nkin))
END IF
IF (ALLOCATED(ndependex)) THEN
  DEALLOCATE(ndependex)
  ALLOCATE(ndependex(nreactmax,nkin))
ELSE
  ALLOCATE(ndependex(nreactmax,nkin))
END IF
IF (ALLOCATED(ixdepend)) THEN
  DEALLOCATE(ixdepend)
  ALLOCATE(ixdepend(nexch_sec,nreactmax,nkin))
ELSE
  ALLOCATE(ixdepend(nexch_sec,nreactmax,nkin))
END IF
IF (ALLOCATED(isdepend)) THEN
  DEALLOCATE(isdepend)
  ALLOCATE(isdepend(nsurf+nsurf_sec,nreactmax,nkin))
ELSE
  ALLOCATE(isdepend(nsurf+nsurf_sec,nreactmax,nkin))
END IF
IF (ALLOCATED(dependex)) THEN
  DEALLOCATE(dependex)
  ALLOCATE(dependex(nexch_sec,nreactmax,nkin))
ELSE
  ALLOCATE(dependex(nexch_sec,nreactmax,nkin))
END IF
IF (ALLOCATED(dependsurf)) THEN
  DEALLOCATE(dependsurf)
  ALLOCATE(dependsurf(nsurf+nsurf_sec,nreactmax,nkin))
ELSE
  ALLOCATE(dependsurf(nsurf+nsurf_sec,nreactmax,nkin))
END IF
IF (ALLOCATED(ispot)) THEN
  DEALLOCATE(ispot)
  ALLOCATE(ispot(nsurf))
ELSE
  ALLOCATE(ispot(nsurf))
END IF
IF (ALLOCATED(kpot)) THEN
  DEALLOCATE(kpot)
  ALLOCATE(kpot(50))
ELSE
  ALLOCATE(kpot(50))
END IF
IF (ALLOCATED(kPotential)) THEN
  DEALLOCATE(kPotential)
  ALLOCATE(kPotential(500))
ELSE
  ALLOCATE(kPotential(500))
END IF

ndependex = 0
ndependsurf = 0
ixdepend = 0
isdepend = 0
dependex = 0.0
dependsurf = 0.0d0

DO is = 1,nsurf
  ispot(is) = is
END DO

ALLOCATE(stringarray(ncomp+nspec+nrct))
stringarray = ' '

DO k = 1,nkin
  DO np = 1,nreactmin(k)
    ndependex(np,k) = 0
    ndependsurf(np,k) = 0
    DO kk = 1,ndepend(np,k)
    
      IF (namdep_nyf(kk,np,k) /= 'found') THEN
        speciesfound = .false.
      
  !     Search through secondary aqueous species
        DO ksp = 1,nspec
          ik = ncomp + ksp
          IF (ulab(ik) == namdep_nyf(kk,np,k)) THEN
            idepend(kk,np,k) = ik
            speciesfound = .true.
          END IF
        END DO
        IF (speciesfound) THEN
          CYCLE
        END IF
      
  !     Search through exchange species
        DO nex = 1,nexch_sec
          IF (nam_exchsec(nex) == namdep_nyf(kk,np,k)) THEN
            ndependex(np,k) = ndependex(np,k) + 1
            ncnt = ndependex(np,k)
            ixdepend(ncnt,np,k) = nex
            dependex(ncnt,np,k) = depend(kk,np,k)
            depend(kk,np,k) = 0.0
            speciesfound = .true.
          END IF
        END DO
        IF (speciesfound) THEN
          CYCLE
        END IF
      
  !     Search through surface complexes
        DO is = 1,nsurf
          IF (namsurf(is) == namdep_nyf(kk,np,k)  ) THEN
            ndependsurf(np,k) = ndependsurf(np,k) + 1
            ncnt = ndependsurf(np,k)
            isdepend(ncnt,np,k) = is
            dependsurf(ncnt,np,k) = depend(kk,np,k)
            depend(kk,np,k) = 0.0
            speciesfound = .true.
          END IF
        END DO
        IF (speciesfound) THEN
          CYCLE
        END IF
        DO ns = 1,nsurf_sec
          IF (namsurf_sec(ns) == namdep_nyf(kk,np,k)  ) THEN
            ndependsurf(np,k) = ndependsurf(np,k) + 1
            ncnt = ndependsurf(np,k)
            isdepend(ncnt,np,k) = ns + nsurf
            dependsurf(ncnt,np,k) = depend(kk,np,k)
            depend(kk,np,k) = 0.0
            speciesfound = .true.
          END IF
        END DO
      
        IF (.NOT. speciesfound) THEN
          namtemp = namdep_nyf(kk,np,k)
          CALL stringlen(namtemp,ls)
          WRITE(*,*)
          WRITE(*,*) ' Species in mineral reaction not found'
          WRITE(*,*) ' Species: ',namtemp(1:ls)
          WRITE(*,*) ' In parallel reaction ', np
          namtemp = umin(k)
          CALL stringlen(namtemp,ls)
          WRITE(*,*) ' For mineral: ',namtemp(1:ls)
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
      
      END IF
    END DO    !  End of dependent species for a parallel reactions
    ndepend(np,k) = ndepend(np,k) - ndependex(np,k) - ndependsurf(np,k)
  END DO      !  Loop over parallel reactions
END DO        !  Loop over minerals

!!!  ***************  END OF ION EXCHANGE  **************************
!!!  ****************************************************************   


!  Find the number of potentials (surface complexes using electrostatic correction)

kPotential = .FALSE.

DO is = 1,nsurf
  k = ksurf(is)
  IF (iedl(is) == 0) THEN
    kPotential(k) = .TRUE.
  END IF
END DO

kpot = 0
npot = 0
DO k = 1,nrct
  IF (kPotential(k) .eqv.  .TRUE.) THEN
     npot = npot + 1
     kpot(npot) = k
  END IF
END DO

IF (ALLOCATED(surfcharge_init)) THEN
  DEALLOCATE(surfcharge_init)
  ALLOCATE(surfcharge_init(nrct))
ELSE
  ALLOCATE(surfcharge_init(nrct))
END IF
IF (ALLOCATED(LogPotential_tmp)) THEN
  DEALLOCATE(LogPotential_tmp)
  ALLOCATE(LogPotential_tmp(nsurf))
ELSE
  ALLOCATE(LogPotential_tmp(nsurf))
END IF
IF (ALLOCATED(islink)) THEN
  DEALLOCATE(islink)
  ALLOCATE(islink(nsurf_sec))
ELSE
  ALLOCATE(islink(nsurf_sec))
END IF
IF (ALLOCATED(nptlink)) THEN
  DEALLOCATE(nptlink)
  ALLOCATE(nptlink(nsurf_sec))
ELSE
  ALLOCATE(nptlink(nsurf_sec))
END IF
IF (ALLOCATED(nptPrimary)) THEN
  DEALLOCATE(nptPrimary)
  ALLOCATE(nptPrimary(nsurf))
ELSE
  ALLOCATE(nptPrimary(nsurf))
END IF

surfcharge_init = 0.0
LogPotential_tmp = 0.0

DO is = 1,nsurf
  
    IF (iedl(is) == 0) THEN          !! Electrostatic for primary surface complex
      DO npt = 1,npot
        IF (kpot(npt) == ksurf(is) ) THEN
          nptPrimary(is) = npt
        END IF
      END DO
    END IF

END DO

!  Link the various secondary surface complexes to a primary surface hydroxyl site

DO ns = 1,nsurf_sec
  DO is = 1,nsurf
    IF (musurf(ns,is+ncomp) /= 0.0) THEN
      islink(ns) = is
    END IF
  END DO
END DO

nptlink = 0

DO ns = 1,nsurf_sec
  is = islink(ns)
  nptlink(ns) = nptPrimary(is)
  write(*,555) namsurf_sec(ns),nptlink(ns)
END DO

555 format(a12,1x,i2)


!!!  Surface Complexation Cheat Sheet    
!!!    kPotential(k) --> Logical to EDL potential
!!!    ksurf(is) --> pointer for primary nsurf complex to mineral (initialized in read_surface.F90)
!!!    iedl(is) --> 0 for electrostatic, 1 for -no_edl
!!!    npot --> number of potentials
!!!    kpot(npt) --> pointer to mineral upon which the potential is developed
!!!    islink(ns) --> pointer from secondary surface complex (ns) to primary surface complex (is)
!!!    ksurf(islink(ns)) --> This would point from a secondary surface complex (ns) to a primary (islink(ns)) complex to a mineral
!!!    nptlink(ns) --> pointer of surface complex (secondary) to potential (npt)

!!!neqn = ncomp + nsurf + nexchange + npot + 1 + 1   [For now, "equilib.F90' will not consider the two new unknowns]
neqn = ncomp + nsurf + nexchange + npot

!  Temporary arrays deallocated later in START98

if (.not.allocated(SkipAdjust)) ALLOCATE(SkipAdjust(mchem))
SkipAdjust = .FALSE.
if (.not.allocated(tempcond)) ALLOCATE(tempcond(mchem))
if (.not.allocated(rocond)) ALLOCATE(rocond(mchem))
if (.not.allocated(porcond)) ALLOCATE(porcond(mchem))
if (.not.allocated(SaturationCond)) ALLOCATE(SaturationCond(mchem))
if (.not.allocated(PressureCond)) ALLOCATE(PressureCond(mchem))
if (.not.allocated(ctot)) ALLOCATE(ctot(ncomp,mchem))
if (.not.allocated(guess)) ALLOCATE(guess(ncomp,mchem))
guess = 0.0d0
if (.not.allocated(itype)) ALLOCATE(itype(ncomp,mchem))
if (.not.allocated(c_surf)) ALLOCATE(c_surf(nsurf,mchem))
if (.not.allocated(guess_surf)) ALLOCATE(guess_surf(nsurf,mchem))
if (.not.allocated(gaspp)) ALLOCATE(gaspp(ncomp,mchem))
if (.not.allocated(totexch)) ALLOCATE(totexch(nexchange,mchem))
IF (ALLOCATED(cec)) THEN
  DEALLOCATE(cec)
  ALLOCATE(cec(nexchange,mchem))
ELSE
  ALLOCATE(cec(nexchange,mchem))
END IF
if (.not.allocated(ncon)) ALLOCATE(ncon(ncomp,mchem))
if (.not.allocated(condlabel)) ALLOCATE(condlabel(mchem))
if (.not.allocated(condtitle)) ALLOCATE(condtitle(mchem))
if (.not.allocated(fsurftmp)) ALLOCATE(fsurftmp(neqn,neqn))
if (.not.allocated(equilibrate)) ALLOCATE(equilibrate(nc,mchem))

!  **** End of temporary arrays (deallocated below)  ******

!  **** Permanent arrays  ***********************

IF (ALLOCATED(site_density)) THEN
  DEALLOCATE(site_density)
  ALLOCATE(site_density(nsurf,mchem))
ELSE
  ALLOCATE(site_density(nsurf,mchem))
END IF
IF (ALLOCATED(specific)) THEN
  DEALLOCATE(specific)
  ALLOCATE(specific(nrct,mchem))
ELSE
  ALLOCATE(specific(nrct,mchem))
END IF
IF (ALLOCATED(voltemp)) THEN
  DEALLOCATE(voltemp)
  ALLOCATE(voltemp(nrct,mchem))
ELSE
  ALLOCATE(voltemp(nrct,mchem))
END IF
voltemp = 0.0d0
IF (ALLOCATED(scond)) THEN
  DEALLOCATE(scond)
  ALLOCATE(scond(ncomp,mchem))
ELSE
  ALLOCATE(scond(ncomp,mchem))
END IF
IF (ALLOCATED(spcond)) THEN
  DEALLOCATE(spcond)
  ALLOCATE(spcond(ncomp+nspec,mchem))
ELSE
  ALLOCATE(spcond(ncomp+nspec,mchem))
END IF
IF (ALLOCATED(spcond10)) THEN
  DEALLOCATE(spcond10)
  ALLOCATE(spcond10(ncomp+nspec,mchem))
ELSE
  ALLOCATE(spcond10(ncomp+nspec,mchem))
END IF
IF (ALLOCATED(spcondgas)) THEN
  DEALLOCATE(spcondgas)
  ALLOCATE(spcondgas(ngas,mchem))
ELSE
  ALLOCATE(spcondgas(ngas,mchem))
END IF
IF (ALLOCATED(spcondgas10)) THEN
  DEALLOCATE(spcondgas10)
  ALLOCATE(spcondgas10(ngas,mchem))
ELSE
  ALLOCATE(spcondgas10(ngas,mchem))
END IF
IF (ALLOCATED(spcondex)) THEN
  DEALLOCATE(spcondex)
  ALLOCATE(spcondex(nexchange+nexch_sec,mchem))
ELSE
  ALLOCATE(spcondex(nexchange+nexch_sec,mchem))
END IF
IF (ALLOCATED(spcondex10)) THEN
  DEALLOCATE(spcondex10)
  ALLOCATE(spcondex10(nexchange+nexch_sec,mchem))
ELSE
  ALLOCATE(spcondex10(nexchange+nexch_sec,mchem))
END IF
IF (ALLOCATED(spcondsurf)) THEN
  DEALLOCATE(spcondsurf)
  ALLOCATE(spcondsurf(nsurf+nsurf_sec,mchem))
ELSE
  ALLOCATE(spcondsurf(nsurf+nsurf_sec,mchem))
END IF
IF (ALLOCATED(spcondsurf10)) THEN
  DEALLOCATE(spcondsurf10)
  ALLOCATE(spcondsurf10(nsurf+nsurf_sec,mchem))
ELSE
  ALLOCATE(spcondsurf10(nsurf+nsurf_sec,mchem))
END IF
IF (ALLOCATED(LogPotentialInit)) THEN
  DEALLOCATE(LogPotentialInit)
  ALLOCATE(LogPotentialInit(nsurf,mchem))
ELSE
  ALLOCATE(LogPotentialInit(nsurf,mchem))
END IF
IF (ALLOCATED(volin)) THEN
  DEALLOCATE(volin)
  ALLOCATE(volin(nrct,mchem))
ELSE
  ALLOCATE(volin(nrct,mchem))
END IF
volin = 0.0d0
IF (ALLOCATED(MineralMoles)) THEN
  DEALLOCATE(MineralMoles)
  ALLOCATE(MineralMoles(nrct,mchem))
ELSE
  ALLOCATE(MineralMoles(nrct,mchem))
END IF
MineralMoles = 0.0d0
IF (ALLOCATED(areain)) THEN
  DEALLOCATE(areain)
  ALLOCATE(areain(nrct,mchem))
ELSE
  ALLOCATE(areain(nrct,mchem))
END IF
IF (ALLOCATED(iarea)) THEN
  DEALLOCATE(iarea)
  ALLOCATE(iarea(nrct,mchem))
ELSE
  ALLOCATE(iarea(nrct,mchem))
END IF
IF (ALLOCATED(fexch)) THEN
  DEALLOCATE(fexch)
  ALLOCATE(fexch(neqn,neqn))
ELSE
  ALLOCATE(fexch(neqn,neqn))
END IF
IF (ALLOCATED(totex)) THEN
  DEALLOCATE(totex)
  ALLOCATE(totex(nexchange))
ELSE
  ALLOCATE(totex(nexchange))
END IF
IF (ALLOCATED(sumactivity)) THEN
  DEALLOCATE(sumactivity)
  ALLOCATE(sumactivity(nexchange))
ELSE
  ALLOCATE(sumactivity(nexchange))
END IF
IF (ALLOCATED(tec)) THEN
  DEALLOCATE(tec)
  ALLOCATE(tec(nexchange))
ELSE
  ALLOCATE(tec(nexchange))
END IF
IF (ALLOCATED(wt_aexch)) THEN
  DEALLOCATE(wt_aexch)
  ALLOCATE(wt_aexch(nexchange))
ELSE
  ALLOCATE(wt_aexch(nexchange))
END IF
IF (ALLOCATED(aexch)) THEN
  DEALLOCATE(aexch)
  ALLOCATE(aexch(nexch_sec))
ELSE
  ALLOCATE(aexch(nexch_sec))
END IF
IF (ALLOCATED(TotChargeSave)) THEN
  DEALLOCATE(TotChargeSave)
  ALLOCATE(TotChargeSave(mchem))
ELSE
  ALLOCATE(TotChargeSave(mchem))
END IF


!ALLOCATE(ratio_isotope_init(nisotope_max,nmindecay_max,ndecay,mchem))


equilibrate = .FALSE.

totexch = 0.0
cec = 0.0
site_density = 0.0
specific= 0.0
tempcond = tinit

!      *****************POROSITY SECTION***********************

section = 'porosity'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

  parchar = 'fix_porosity'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter fix_porosity not found
    CONTINUE                ! Use mineral volume fractions
  ELSE
    IF (realjunk > 0.0) THEN
      jpor = -1
      constantpor = realjunk
      WRITE(*,5010) constantpor
      WRITE(*,*) ' No update of porosity'
      GO TO 5011  ! If constantpor found, ignore porosity update
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Porosity should be greater than zero'
      WRITE(*,*) ' Porosity value: ', realjunk
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  parchar = 'minimum_porosity'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter minimum_porosity not found
    CONTINUE                ! Use mineral volume fractions
  ELSE
    IF (realjunk > 0.0 .AND. realjunk <= 1.0) THEN
      MinimumPorosity = realjunk
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Minimum porosity should be greater than zero and less than or equal to 1'
      WRITE(*,*) ' Minimum porosity: ', realjunk
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  PoreFill = 0.0d0
  parchar = 'porosity_exponent'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter minimum_porosity not found
    CONTINUE
  ELSE
    IF (realjunk >= 0.0d0) THEN
      PoreFill = realjunk
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Porosity exponent should be greater than or equal to zero'
      WRITE(*,*) ' Porosity exponent: ', realjunk
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  PoreThreshold = 1.0d0
  parchar = 'porosity_threshold'
  parfind = ' '
  realjunk = 0.0d0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter minimum_porosity not found
    CONTINUE                ! Use mineral volume fractions
  ELSE
    IF (realjunk > 0.0 .AND. realjunk <= 1.0d0) THEN
      PoreThreshold = realjunk
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Porosity threshold should be greater than zero and less than 1.0'
      WRITE(*,*) ' Porosity threshold: ', realjunk
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END IF

  parchar = 'read_porosityfile'
  parfind = ' '
  PorosityFile = ' '
  CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,PorosityFileFormat)
  IF (parfind == ' ') THEN  !
    PorosityFile = ' '             ! Use default
  !!  Check to make sure the user is not using the old designator "read_porosity"
    parchar = 'read_porosity'
    parfind = ' '
    CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,PorosityFileFormat)
    IF (parfind == 'read_porosity') THEN
      WRITE(*,*)
      WRITE(*,*) 'Keyword "read_porosity" now obsolete--use "read_porosityfile"'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  ELSE
    PorosityFile = dumstring
    CALL stringlen(PorosityFile,ls)
    WRITE(*,*) ' Reading porosity from file: ',PorosityFile(1:ls)
  !!!    jpor = 2
  !!!    porosity_update = .FALSE.
  !!!  New feature:  check to see if porosity update is set to true with read of porosity.
  !!!	 If so, renormalize volume fractions to porosity that is read in.
    parchar = 'porosity_update'
    parfind = ' '
    porosity_update = .false.
    CALL read_logical(nout,lchar,parchar,parfind,porosity_update)
    IF (porosity_update) THEN
      jpor = 3
    ELSE
      jpor = 2
    END IF
  END IF

  IF (PorosityFile == ' ') THEN
    parchar = 'porosity_update'
    parfind = ' '
    porosity_update = .false.
    CALL read_logical(nout,lchar,parchar,parfind,porosity_update)
    IF (porosity_update) THEN
      jpor = 1
    ELSE
      jpor = 0
    END IF
  END IF


  5011   CONTINUE

ELSE

  WRITE(*,*) ' Porosity parameters not found'
  WRITE(*,*) ' Using defaults'
  jpor = 1
  MinimumPorosity = 1.0E-14

END IF

!  ****************GEOCHEMICAL INPUT****************

!  Now check here that appropriate species are present if a solute-based density module is to be used

MeanSalt = 0

IF (DensityModule == 'sodium_chloride') THEN  
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'Na+') then
      MeanSalt(1) = i
    END IF
  END DO
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'Cl-') then
      MeanSalt(2) = i
    END IF
  END DO
  IF (MeanSalt(1) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Cation for mean solute concentration not found'
    WRITE(*,*) ' ---> Could not find sodium in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  IF (MeanSalt(2) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Anion for mean solute concentration not found'
    WRITE(*,*) ' ---> Could not find chloride in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  
ELSE IF (DensityModule == 'sodium_nitrate') THEN
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'Na+') then
      MeanSalt(1) = i
    END IF
  END DO
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'NO3-') then
      MeanSalt(2) = i
    END IF
  END DO
  IF (MeanSalt(1) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Cation for mean solute concentration not found'
  WRITE(*,*) ' ---> Could not find sodium in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  IF (MeanSalt(2) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Anion for mean solute concentration not found'
  WRITE(*,*) ' ---> Could not find nitrate in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  
ELSE IF (DensityModule == 'calcium_nitrate') THEN
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'Ca++') then
      MeanSalt(1) = i
    END IF
  END DO
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'NO3-') then
      MeanSalt(2) = i
    END IF
  END DO
  IF (MeanSalt(1) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Cation for mean solute concentration not found'
  WRITE(*,*) ' ---> Could not find calcium in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  IF (MeanSalt(2) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Anion for mean solute concentration not found'
  WRITE(*,*) ' ---> Could not find nitrate in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  
ELSE IF (DensityModule == 'potassium_nitrate') THEN
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'K+') then
      MeanSalt(1) = i
    END IF
  END DO
  DO i = 1,ncomp+nspec
    IF (ulab(i) == 'NO3-') then
      MeanSalt(2) = i
    END IF
  END DO
  IF (MeanSalt(1) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Cation for mean solute concentration not found'
  WRITE(*,*) ' ---> Could not find potassium in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  IF (MeanSalt(2) == 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' Anion for mean solute concentration not found'
  WRITE(*,*) ' ---> Could not find nitrate in species list'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
ELSE IF (DensityModule == 'martin') THEN
  DO i=1,ncomp+nspec
    if (ulab(i) == 'Tracer') then
      MeanSalt(1) = i
      MeanSalt(2) = i
    end if
  END DO
ELSE
  CONTINUE
  WRITE(*,*)
  WRITE(*,*) ' Current density module: ', DensityModule( 1:LEN(DensityModule) )
  WRITE(*,*)

END IF


!  Read in geochemical conditions

!!! WRITE(iunit2,*)
!!! WRITE(iunit2,*) ' ******  GEOCHEMICAL CONDITIONS INPUT  ******'
!!! WRITE(iunit2,*)

WRITE(*,*)
WRITE(*,*) ' ---> READING GEOCHEMICAL CONDITIONS  '
WRITE(*,*)

REWIND nin

IF (ALLOCATED(SolidDensityFrom)) THEN
  DEALLOCATE(SolidDensityFrom)
  ALLOCATE(SolidDensityFrom(mchem))
ELSE
  ALLOCATE(SolidDensityFrom(mchem))
END IF
IF (ALLOCATED(SolidDensity)) THEN
  DEALLOCATE(SolidDensity)
  ALLOCATE(SolidDensity(mchem))
ELSE
  ALLOCATE(SolidDensity(mchem))
END IF
IF (ALLOCATED(SolidSolutionRatio)) THEN
  DEALLOCATE(SolidSolutionRatio)
  ALLOCATE(SolidSolutionRatio(mchem))
ELSE
  ALLOCATE(SolidSolutionRatio(mchem))
END IF
IF (ALLOCATED(OneOverMassFraction)) THEN
  DEALLOCATE(OneOverMassFraction)
  ALLOCATE(OneOverMassFraction(mchem))
ELSE
  ALLOCATE(OneOverMassFraction(mchem))
END IF
IF (ALLOCATED(conversion)) THEN
  DEALLOCATE(conversion)
  ALLOCATE(conversion(mchem))
ELSE
  ALLOCATE(conversion(mchem))
END IF

IF (ALLOCATED(unitsflag)) THEN
  DEALLOCATE(unitsflag)
  ALLOCATE(unitsflag(mchem))
ELSE
  ALLOCATE(unitsflag(mchem))
END IF

IF (ALLOCATED(sionInit)) THEN
  DEALLOCATE(sionInit)
  ALLOCATE(sionInit(mchem))
ELSE
  ALLOCATE(sionInit(mchem))
END IF
IF (Duan .OR. Duan2006) THEN
  IF (ALLOCATED(GasPressureTotalInit)) THEN
    DEALLOCATE(GasPressureTotalInit)
    ALLOCATE(GasPressureTotalInit(mchem))
  ELSE
    ALLOCATE(GasPressureTotalInit(mchem))
  END IF
END IF

unitsflag = 1

SaturationCond = FixSaturation

#ifndef ALQUIMIA
! Read the multiphase selection before geochemical conditions are parsed.
! The original flow block is read again later for the remaining keywords.
CALL ResetMultiphaseReaderCapture()
MultiphaseFlow = .FALSE.
section = 'flow'
CALL readblock(nin,nout,section,found,ncount)
IF (found) THEN
  parchar = 'multiphase_flow'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,MultiphaseFlow)
END IF
IF (mpSupplyImplicit .AND. .NOT.MultiphaseFlow) &
    ERROR STOP 'multiphase_supply_implicit requires multiphase_flow.'
#endif

CALL find_condition(nin,nout,found,phfound,ncomp,     &
    nspec,nrct,nkin,ngas,nexchange,nsurf,ndecay,      &
      ph,guessph,constraint,nchem,unitsflag,jpor,     &
      DensityModule,RunningPest)

IF (nchem > mchem) THEN
  WRITE(*,*)
  WRITE(*,*) '  Nchem dimensioned too small'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nexchange > mexch) THEN
  WRITE(*,*)
  WRITE(*,*) ' Mexch dimensioned too small'
  WRITE(*,*) ' Nexchange = ',nexchange
  WRITE(*,*)
  READ(*,*)
  STOP
END IF

IF (nchem < 1) THEN
  WRITE(*,*) 'You have not specified any geochemical conditions'
  READ(*,*)
  STOP
END IF

IF (nchem > 1) THEN
  WRITE(iunit2,*) 'Number of geochemical conditions specified = ', nchem
END IF

DO k = 1,nchem

  portemp = porcond(k)
  DO i = 1,ncomp
    ncon(i,k) = constraint(i,k)
  END DO

END DO

!  Find master species and pH (if present)

ikmast = 0
DO ik = 1,ncomp+nspec
  IF(ulab(ik) == master) THEN
    ikmast = ik
  END IF
END DO
IF (ikmast == 0) THEN
  ikmast = 1
END IF

ikph = 0
ikFe2 = 0
ikFe3 = 0
ikO2 = 0
ikH2O = 0

DO ik = 1,ncomp+nspec

  IF(ulab(ik) == 'H+' .OR. ulab(ik) == 'h+') THEN
    ikph = ik
  END IF
  IF (ulab(ik) == 'Fe++') THEN
    ikFe2 = ik
  END IF
  IF (ulab(ik) == 'Fe+++') THEN
    ikFe3 = ik
  END IF
  IF(ulab(ik) == 'O2(aq)' .OR. ulab(ik) == 'o2(aq)') THEN
    ikO2 = ik
  END IF
  IF (ulab(ik) == 'Na+') THEN
    ikNa = ik
  END IF
  IF (ulab(ik) == 'Cl-') THEN
    ikCl= ik
  END IF
  
END DO

ikTracer = 0
DO ik = 1,ncomp+nspec
  IF(ulab(ik) == 'Tracer' .OR. ulab(ik) == 'Tracer(aq)' .or. ulab(ik)=='tracer') THEN
    ikTracer = ik
  END IF
END DO

H2Opresent = .FALSE.
DO i = 1,ncomp
  IF(ulab(i) == 'H2O' .OR. ulab(i) == 'h2o' .OR. ulab(i) == 'HHO') THEN
    H2Opresent = .TRUE.
    ikH2O = i
  END IF
END DO

IF (ikH2O /= 1) THEN
  write(*,*)
  write(*,*) ' H2O should be Number 1 in Primary Species list'
  write(*,*)
  stop
END IF

IF (.not. H2Opresent) THEN
  write(*,*)
  write(*,*) ' H2O needs to present in the primary species list'
  write(*,*)
  stop
END IF

!!!  ******************************************************
!!!  *****************  PEST BLOCK  ***********************

section = 'pest'
CALL readblock(nin,nout,section,found,ncount)

NPestExchange = 0
NPestSurface = 0

IF (found) THEN

  pest = .TRUE.

  CreatePestInstructionFile = .FALSE.
  parchar = 'CreatePestInstructionFile'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,CreatePestInstructionFile)

  parchar = 'createpestexchangefile'
  parfind = ' '
  CALL ReadFileNameOnly(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
   PestExchangeOutputFile = 'PestExchange.out'             ! Use default
  ELSE
   PestExchangeOutputFile = dumstring
  END IF

  CALL PestExchange(nout,ncomp,nchem)

  parchar = 'createpestsurfacefile'
  parfind = ' '
  CALL ReadFileNameOnly(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
   PestSurfaceOutputFile = 'PestSurface.out'             ! Use default
  ELSE
   PestSurfaceOutputFile = dumstring
  END IF

  CALL PestSurface(nout,ncomp,nchem)

ELSE
  pest = .FALSE.
END IF

!!!  *********************************************************
!!!  *****************  ISOTOPE BLOCK  ***********************

IF (ALLOCATED(IsotopeMineralRare)) THEN
  DEALLOCATE(IsotopeMineralRare)
END IF
ALLOCATE(IsotopeMineralRare(nrct))
IF (ALLOCATED(IsotopeMineralCommon)) THEN
  DEALLOCATE(IsotopeMineralCommon)
END IF
ALLOCATE(IsotopeMineralCommon(nrct))

IsotopeMineralRare = .FALSE.
IsotopeMineralCommon = .FALSE.

section = 'isotopes'
CALL readblock(nin,nout,section,found,ncount)

IF (ALLOCATED(IsotopePrimaryRare)) THEN
  DEALLOCATE(IsotopePrimaryRare)
END IF
ALLOCATE(IsotopePrimaryRare(ncomp))
IF (ALLOCATED(IsotopePrimaryCommon)) THEN
  DEALLOCATE(IsotopePrimaryCommon)
END IF
ALLOCATE(IsotopePrimaryCommon(ncomp))
IsotopePrimaryRare = 0
IsotopePrimaryCommon = 0

IF (found) THEN

  CALL read_Isotopes(nout,ncomp,nspec,nrct,nsurf,nexchange,ngas)

  NoFractionationDissolution = .FALSE.
  parchar = 'NoFractionationDissolution'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,NoFractionationDissolution)

  CALL isotope_read_series(nout,nx,ny,nz)

  i = size(jxisotopeseries,1)
  ALLOCATE(workint1(i))
  workint1 = jxisotopeseries
  DEALLOCATE(jxisotopeseries)
  ALLOCATE(jxisotopeseries(nisotopeseries))
  IF(nisotopeseries /= 0) jxisotopeseries(1:nisotopeseries) = workint1(1:nisotopeseries)
  DEALLOCATE(workint1)

  i = size(jyisotopeseries,1)
  ALLOCATE(workint1(i))
  workint1 = jyisotopeseries
  DEALLOCATE(jyisotopeseries)
  ALLOCATE(jyisotopeseries(nisotopeseries))
  IF(nisotopeseries /= 0)jyisotopeseries(1:nisotopeseries) = workint1(1:nisotopeseries)
  DEALLOCATE(workint1)

  i = size(jzisotopeseries,1)
  ALLOCATE(workint1(i))
  workint1 = jzisotopeseries
  DEALLOCATE(jzisotopeseries)
  ALLOCATE(jzisotopeseries(nisotopeseries))
  IF(nisotopeseries /= 0)jzisotopeseries(1:nisotopeseries) = workint1(1:nisotopeseries)
  DEALLOCATE(workint1)

ELSE
  CONTINUE
END IF


!!!  *****************  END OF ISOTOPE BLOCK  ***********************
!!!  ****************************************************************

! skip what follows if alquimia is defined
#ifndef ALQUIMIA

IF (MultiphaseFlow) THEN
  BLOCK
    TYPE(LegacyInputDiagnostic) :: mpDiagnostic
    INTEGER(I4B) :: mpStatus
    LOGICAL(LGT) :: mpUnsupported
    REAL(DP) :: mpDHFit(3,5)
    mpUnsupported = nexchange>0 .OR. nexch_sec>0 .OR. nsurf>0 .OR. nsurf_sec>0 .OR. &
         npot>0 .OR. ndecay>0 .OR. Duan .OR. Duan2006 .OR. SaltCreep .OR. CalciteCreep .OR. pest .OR. &
         ANY(IsotopeMineralRare) .OR. ANY(IsotopeMineralCommon) .OR. &
         ANY(IsotopePrimaryRare) .OR. ANY(IsotopePrimaryCommon)
    CALL CaptureMultiphaseReaderInput(guess(:ncomp,:nchem),ctot(:ncomp,:nchem), &
         itype(:ncomp,:nchem),ncon(:ncomp,:nchem),unitsflag(:nchem),gaspp(:ncomp,:nchem), &
         ph(:nchem),ulab(:ncomp),condlabel(:nchem),mpUnsupported,mpDiagnostic,mpStatus)
    IF (mpStatus/=LegacyInputOK) THEN
      WRITE(*,*) 'Multiphase reader status:',mpStatus, ' stage: ',TRIM(mpDiagnostic%FailedStage)
      WRITE(*,*) 'Condition: ',mpDiagnostic%Condition, ' component: ',mpDiagnostic%Component
      ERROR STOP 'Multiphase reader capture failed.'
    END IF
    CALL WriteMultiphaseReaderAudit('multiphase-conditions.tsv',mpStatus)
    IF (mpStatus/=LegacyInputOK) ERROR STOP 'Cannot create multiphase-conditions.tsv (use a fresh directory).'
    WRITE(*,*) 'MULTIPHASE READER CAPTURE COMPLETE'
    WRITE(*,*) 'Conditions:',nchem,' components:',ncomp,' gas species:',ngas
    WRITE(*,*) 'Audit: multiphase-conditions.tsv'
    mpDHFit=0.0_DP
    IF (ntemp>1) THEN
      mpDHFit(1,:)=adhcoeff
      mpDHFit(2,:)=bdhcoeff
      mpDHFit(3,:)=bdtcoeff
    END IF
    CALL InitializeCapturedReaderChemistry(ikH2O,igamma,IncludeBdot, &
         ntemp>1 .AND. .NOT.RunIsothermal,ntemp>1,ulab(:ncomp+nspec), &
         muaq(:nspec,:ncomp),mugas(:ngas,:ncomp),eqhom(:nspec),eqgas(:ngas),as1, &
         wtaq(:ncomp+nspec),chg(:ncomp+nspec),azero(:ncomp+nspec),bdotParameter(:ncomp+nspec), &
         [adh(1),bdh(1),bdot(1)],mpDHFit,namg(:ngas),tempcond(:nchem), &
         umin(:nrct),nreactmin(:nrct),mumin(:,:nrct,:ncomp),alnk,mpDiagnostic,mpStatus)
    IF (mpStatus/=LegacyInputOK) THEN
      WRITE(*,*) 'Multiphase initialization status:',mpStatus,' stage: ',TRIM(mpDiagnostic%FailedStage)
      WRITE(*,*) 'Condition:',mpDiagnostic%Condition,' component:',mpDiagnostic%Component, &
           ' kernel:',mpDiagnostic%KernelError
      ERROR STOP 'Multiphase chemical initialization failed.'
    END IF
    CALL WriteCapturedChemistryAudit('multiphase-initial-chemistry.tsv','multiphase-initial-gases.tsv',mpStatus)
    IF (mpStatus/=LegacyInputOK) ERROR STOP 'Cannot create multiphase chemical initialization audits.'
    WRITE(*,*) 'MULTIPHASE CHEMICAL INITIALIZATION COMPLETE'
    WRITE(*,*) 'Audits: multiphase-initial-chemistry.tsv, multiphase-initial-gases.tsv'
    ! Honor the legacy speciation-only contract before bypassing its STOP.
    ! Mineral kinetic pathways are intentionally not read in this mode.
    IF (ispeciate == 1) THEN
      WRITE(*,*) 'MULTIPHASE SPECIATION ONLY COMPLETE'
      WRITE(*,*) '               SPECIATION OF '
      WRITE(*,*) '     INITIAL AND BOUNDARY CONDITIONS '
      WRITE(*,*) '          SUCCESSFULLY COMPLETED'
      WRITE(iunit2,*) '               SPECIATION OF '
      WRITE(iunit2,*) '     INITIAL AND BOUNDARY CONDITIONS '
      WRITE(iunit2,*) '          SUCCESSFULLY COMPLETED'
      STOP
    END IF
  END BLOCK
  ! Bypass legacy speciation and bulk inventory conversions. If requested,
  ! resume at the existing aqueous kinetics reader before discretization.
  ! Keep the earlier diagnostic-only path unchanged otherwise.
  section='flow'
  CALL readblock(nin,nout,section,found,ncount)
  parchar='multiphase_reaction_test'
  parfind=' '
  mpLiveReactionTest=.FALSE.
  IF (found) CALL read_logical(nout,lchar,parchar,parfind,mpLiveReactionTest)
  parchar='multiphase_transient'
  parfind=' '
  mpTransient=.FALSE.
  IF (found) CALL read_logical(nout,lchar,parchar,parfind,mpTransient)
  IF (mpTransient) THEN
    IF (NumInputFiles/=1 .OR. InputFileCounter/=1) ERROR STOP 'Multiphase transient requires a single input file.'
    mpLiveReactionTest=.TRUE.
  END IF
  IF (mpLiveReactionTest) GO TO 9875
  GO TO 9876
END IF

!     ********SPECIATION OF GEOCHEMICAL CONDITIONS******

!  First, call the initialization routine so that the
!  the geochemical conditions can be written to the output file

WRITE(*,*)
WRITE(*,*) ' ---> STARTING SPECIATION OF GEOCHEMICAL CONDITIONS  '
WRITE(*,*)

WRITE(iunit2,*)
WRITE(iunit2,*) '  ********  SPECIATION OF GEOCHEMICAL CONDITIONS  ********'
WRITE(iunit2,*)

IF (ALLOCATED(AqueousToBulkCond)) THEN
  DEALLOCATE(AqueousToBulkCond)
END IF
ALLOCATE(AqueousToBulkCond(nchem))

iinit = 1
DO nco = 1,nchem

  dumstring = condlabel(nco)
  CALL stringlen(dumstring,ls)

  tempc = tempcond(nco)

  portemp = porcond(nco)
  PressureTemp = PressureCond(nco)

  DO i = 1,ncomp
    namtemp = ulab(i)
    sptmp10(i) = guess(i,nco)
    sptmp(i) = DLOG(sptmp10(i))
  END DO
  DO ix = 1,nexchange
    spextmp10(ix) = 1.0
    spextmp(ix) = DLOG(spextmp10(ix))
  END DO
  DO is = 1,nsurf
    spsurftmp10(is) = guess_surf(is,nco)
    spsurftmp(is) = DLOG(spsurftmp10(is))
  END DO
  
  CALL keqcalc2_init(ncomp,nrct,nspec,ngas,nsurf_sec,tempc,PressureTemp)

  gamtmp = 0.0

  LogPotential_tmp = 0.0
  spgastmp = -100.0d0
  spgastmp10 = 1.0D-35

  CALL species_init(ncomp,nspec)
  CALL gases_init(ncomp,ngas,tempc,nco)
  CALL surf_init(ncomp,nspec,nsurf,nsurf_sec,nchem)
  CALL exchange_init(ncomp,nspec,nexchange,nexch_sec,nchem)
  CALL totconc_init(ncomp,nspec,nexchange,nexch_sec,nsurf,nsurf_sec,nco)
  CALL totgas_init(ncomp,nspec,ngas)
  CALL totsurf_init(ncomp,nsurf,nsurf_sec)
  CALL totexchange_init(ncomp,nexchange,nexch_sec,nco)

  IF(.NOT. RunningPest) THEN
    WRITE(*,*)
    WRITE(*,*) ' --> Initializing Condition:  ',dumstring(1:ls)
    WRITE(*,*)
  END IF

  CALL equilib_co2(ncomp,nspec,nrct,ngas,nsurf,igamma,ikph,  &
      nco,nexchange,nexch_sec,nsurf_sec,npot,neqn,tempc,portemp,    &
      DensityModule,ipest,PestUnit,pest)

  !! Convert from bars pressure to n/V (mol/m^3) by converting to Pascals, then dividing by RT
  tk = tempc + 273.15d0
  denmol = 1.e05/(8.314*tk)   ! P/RT = n/V, with pressure converted from bars to Pascals

  !!!spgastmp10 = spgastmp10*denmol
  spgastmp = DLOG(spgastmp10)

  DO ik = 1,ncomp+nspec
    spcond(ik,nco) = sptmp(ik)
    spcond10(ik,nco) = sptmp10(ik)
  END DO

  DO kk = 1,ngas
    spcondgas(kk,nco) = spgastmp(kk)
    spcondgas10(kk,nco) = spgastmp10(kk)
  END DO

  DO i = 1,ncomp
    scond(i,nco) = stmp(i)
  END DO

  IF (DensityModule /= 'temperature') THEN
  !   Calculate the correction for the mass fraction of water:  kg_solution/kg_water
    MeanSaltConcentration = 0.001*(wtaq(MeanSalt(1))*scond(MeanSalt(1),nco) +   &
            wtaq(MeanSalt(2))*scond(MeanSalt(2),nco))
    MassFraction = 1.0/(1.0 + MeanSaltConcentration)
  ELSE
    MassFraction = 1.0
  END IF

  AqueousToBulkCond(nco) = rocond(nco)*SaturationCond(nco)*porcond(nco)*MassFraction

  DO nex = 1,nexchange+nexch_sec
    spcondex(nex,nco) = spextmp(nex)
    spcondex10(nex,nco) = spextmp10(nex)
  END DO
  DO is = 1,nsurf
    spcondsurf(is,nco) = spsurftmp(is)
    spcondsurf10(is,nco) = spsurftmp10(is)
    IF (iedl(is) == 0) THEN     !!  Electrostatic option
      LogPotentialInit(is,nco) = LogPotential_tmp(is)
    END IF
  END DO
  DO ns = 1,nsurf_sec
    is = ns + nsurf
    spcondsurf(is,nco) = spsurftmp(is)
    spcondsurf10(is,nco) = spsurftmp10(is)
  END DO

  ChargeSum = 0.0d0
  DO ik = 1,ncomp+nspec
    ChargeSum = ChargeSum + sptmp10(ik)*chg(ik)*chg(ik)
  END DO
  sionInit(nco) = 0.50D0*ChargeSum

  IF (sionInit(nco) == 0.0d0) THEN
    sionInit(nco) = 1.0D-06
  ENDIF


  !  Map the species to an array dimensioned to number of geochemical conditions

END DO


!  If ICOMPLETE = 1 (DATABASE SWEEP), STOP HERE

IF (icomplete == 1) THEN
  WRITE(*,*)
  WRITE(*,*) '    *****DATABASE SWEEP SPECIFIED*****'
  WRITE(*,*) '  **PROGRAM STOPS AFTER INITIALIZATION**'
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) ' *****DATABASE SWEEP SPECIFIED*****'
  WRITE(iunit2,*) ' **PROGRAM STOPS AFTER INITIALIZATION**'
  WRITE(iunit2,*)
  WRITE(*,*)
  WRITE(*,*) '               SPECIATION OF '
  WRITE(*,*) '     INITIAL AND BOUNDARY CONDITIONS '
  WRITE(*,*) '          SUCCESSFULLY COMPLETED'
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '               SPECIATION OF  '
  WRITE(iunit2,*) '     INITIAL AND BOUNDARY CONDITIONS '
  WRITE(iunit2,*) '          SUCCESSFULLY COMPLETED'
  WRITE(iunit2,*)
  STOP
END IF

WRITE(*,*)
WRITE(*,*) '               SPECIATION OF '
WRITE(*,*) '     INITIAL AND BOUNDARY CONDITIONS '
WRITE(*,*) '          SUCCESSFULLY COMPLETED'
WRITE(*,*)
WRITE(iunit2,*)
WRITE(iunit2,*) '               SPECIATION OF  '
WRITE(iunit2,*) '     INITIAL AND BOUNDARY CONDITIONS '
WRITE(iunit2,*) '          SUCCESSFULLY COMPLETED'
WRITE(iunit2,*)

IF (ispeciate == 1) STOP

#endif
! end of block to skip for ALQUIMIA

!  ***************STOP HERE WHEN DATABASE SWEEP IS DONE***************

#ifndef ALQUIMIA
9875 CONTINUE
#endif
!  Check dimensions for transport (beyond database sweep)

IF (ncomp > mcomp) THEN
  WRITE(*,*)
  WRITE(*,*) ' Primary species dimension too small! ',ncomp
  WRITE(*,*) ' Redimension MCOMP in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nspec > mspec) THEN
  WRITE(*,*)
  WRITE(*,*) ' Secondary species dimension too small! ',nspec
  WRITE(*,*) ' Redimension MSPEC in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nrct > mrct) THEN
  WRITE(*,*)
  WRITE(*,*) ' Mineral dimension too small! ',nrct
  WRITE(*,*) ' Redimension MRCT in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (ngas > mgas) THEN
  WRITE(*,*)
  WRITE(*,*) ' Gas dimension too small! ',ngas
  WRITE(*,*) ' Redimension MGAS in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nexchange > mexch) THEN
  WRITE(*,*)
  WRITE(*,*) ' Exchange site dimension too small! ',nexchange
  WRITE(*,*) ' Redimension MEXCH in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nexch_sec > mexch_sec) THEN
  WRITE(*,*)
  WRITE(*,*) ' Exchange secondary species dimension too small! ',nexch_sec
  WRITE(*,*) ' Redimension MEXCH_SEC in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nsurf > msurf) THEN
  WRITE(*,*)
  WRITE(*,*) ' Surface hydroxyl dimension too small! ',nsurf
  WRITE(*,*) ' Redimension MSURF in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
IF (nsurf_sec > msurf_sec) THEN
  WRITE(*,*)
  WRITE(*,*) ' Surface secondary species dimension too small! ',nsurf_sec
  WRITE(*,*) ' Redimension MSURF_SEC in params.inc'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF

IF (ALLOCATED(halfsataq)) THEN
  DEALLOCATE(halfsataq)
  ALLOCATE(halfsataq(ncomp+nspec,maqkin))
ELSE
  ALLOCATE(halfsataq(ncomp+nspec,maqkin))
END IF
IF (ALLOCATED(termMonod)) THEN
  DEALLOCATE(termMonod)
  ALLOCATE(termMonod(ncomp+nspec,maqkin))
ELSE
  ALLOCATE(termMonod(ncomp+nspec,maqkin))
END IF
IF (ALLOCATED(rinhibitaq)) THEN
  DEALLOCATE(rinhibitaq)
  ALLOCATE(rinhibitaq(ncomp+nspec,maqkin))
ELSE
  ALLOCATE(rinhibitaq(ncomp+nspec,maqkin))
END IF
IF (ALLOCATED(imonodaq)) THEN
  DEALLOCATE(imonodaq)
  ALLOCATE(imonodaq(ncomp+nspec,maqkin))
ELSE
  ALLOCATE(imonodaq(ncomp+nspec,maqkin))
END IF
IF (ALLOCATED(inhibitaq)) THEN
  DEALLOCATE(inhibitaq)
  ALLOCATE(inhibitaq(ncomp+nspec,maqkin))
ELSE
  ALLOCATE(inhibitaq(ncomp+nspec,maqkin))
END IF
IF (ALLOCATED(itot_monodaq)) THEN
  DEALLOCATE(itot_monodaq)
  ALLOCATE(itot_monodaq(ncomp,maqkin))
ELSE
  ALLOCATE(itot_monodaq(ncomp,maqkin))
END IF
IF (ALLOCATED(itot_inhibitaq)) THEN
  DEALLOCATE(itot_inhibitaq)
  ALLOCATE(itot_inhibitaq(ncomp,maqkin))
ELSE
  ALLOCATE(itot_inhibitaq(ncomp,maqkin))
END IF
IF (ALLOCATED(iaqtype)) THEN
  DEALLOCATE(iaqtype)
  ALLOCATE(iaqtype(maqkin))
ELSE
  ALLOCATE(iaqtype(maqkin))
END IF
IF (ALLOCATED(nmonodaq)) THEN
  DEALLOCATE(nmonodaq)
  ALLOCATE(nmonodaq(maqkin))
ELSE
  ALLOCATE(nmonodaq(maqkin))
END IF
IF (ALLOCATED(ninhibitaq)) THEN
  DEALLOCATE(ninhibitaq)
  ALLOCATE(ninhibitaq(maqkin))
ELSE
  ALLOCATE(ninhibitaq(maqkin))
END IF
IF (ALLOCATED(keqkin)) THEN
  DEALLOCATE(keqkin)
  ALLOCATE(keqkin(maqkin))
ELSE
  ALLOCATE(keqkin(maqkin))
END IF
IF (ALLOCATED(mukin)) THEN
  DEALLOCATE(mukin)
  ALLOCATE(mukin(maqkin,ncomp))
ELSE
  ALLOCATE(mukin(maqkin,ncomp))
END IF

halfsataq = 0.0
rinhibitaq = 0.0
iaqtype = 0
nmonodaq = 0
ninhibitaq = 0
imonodaq = 0
inhibitaq = 0
itot_monodaq = 0
itot_inhibitaq = 0
keqkin = 0.0
mukin = 0.0

!         ***********AQUEOUS KINETICS SECTION**************

ikin = 0
nreactkinmax = 0
section='aqueous_kinetics'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

  WRITE(*,*) ' Aqueous kinetics block found'
  CALL read_kinetics_Bio(nout,ncomp,nspec,nrct,ikin,nkin,data2)

  !  If radioactive decay equations are present, check minerals for corresponding
  !    radiogenic isotopes

  nmonodaqmax = 0
  ninhibitaqmax = 0
  DO ir = 1,ikin
    nreactkinmax = MAX0(nreactkinmax,nreactkin(ir))
    DO kk = 1,nmonodaq(ir)
      nmonodaqmax = MAX0(nmonodaqmax,nmonodaq(ir))
      ninhibitaqmax = MAX0(ninhibitaq(ir),ninhibitaqmax)
    END DO
  END DO

  IF (ALLOCATED(nrad_decay)) THEN
    DEALLOCATE(nrad_decay)
    ALLOCATE(nrad_decay(ikin))
  ELSE
    ALLOCATE(nrad_decay(ikin))
  END IF
  IF (ALLOCATED(iraddecay)) THEN
    DEALLOCATE(iraddecay)
    ALLOCATE(iraddecay(ikin))
  ELSE
    ALLOCATE(iraddecay(ikin))
  END IF

  iraddecay = 0
  nrad_decay = 0

  ALLOCATE(list_tmp(100))
  ALLOCATE(krad_tmp(50,ikin))
  ALLOCATE(nprad_tmp(50,ikin))

  DO ir = 1,ikin
    IF (iaqtype(ir) == 4) THEN
      DO i = 1,ncomp
        IF (dependk(i,1,ir) == 1.0) then
          iraddecay(ir) = i            !  This flags the isotopic parent in radioactive decay rxn
        END IF
      END DO
    END IF
  END DO

  DO ir = 1,ikin
    IF (iaqtype(ir) == 4) THEN
      i = iraddecay(ir)
      DO k = 1,nrct
        DO np = 1,nreactmin(k)
          IF (mumin(np,k,i) > 0.0) THEN
            dumstring = umin(k)
            CALL stringlen(dumstring,ls)
            WRITE(*,*)
            WRITE(*,*) ' Mineral found with radioactive decay reaction: ', dumstring(1:ls)
            WRITE(*,*) ' Parallel reaction:  ', np
            WRITE(*,*)
            nrad_decay(ir) = nrad_decay(ir) + 1
            kd = nrad_decay(ir)
            krad_tmp(kd,ir) = k
            nprad_tmp(kd,ir) = np
            irsave = ir
  !           Find the daughter element (if there is one and if it hasn't been loaded yet)
  5103      continue
            idaughter = 0
            DO i2 = 1,ncomp
              IF (mukin(irsave,i2) == 1.0) THEN
                idaughter= i2
              END IF
            END DO
            IF (idaughter /= 0 .AND. mumin(np,k,idaughter) == 0.0) THEN
              DaughterFound = .FALSE.
              DO ir2 = 1,ikin
                IF (idaughter == iraddecay(ir2)) THEN
                  dumstring = ulab(idaughter)
                  CALL stringlen(dumstring,ls)
                  WRITE(*,*)
                  WRITE(*,*) ' Decay reaction involving daughter found: ', dumstring(1:ls)
                  WRITE(*,*)
                  nrad_decay(ir2) = nrad_decay(ir2) + 1
                  kd = nrad_decay(ir2)
                  krad_tmp(kd,ir2) = k
                  nprad_tmp(kd,ir2) = np
                  irsave = ir2
                  DaughterFound = .TRUE.
                END IF
              END DO
              IF (DaughterFound) THEN
                GO TO 5103
              ELSE
                GO TO 5104
              END IF
            ELSE
              GO TO 5104
            END IF
  !            GO TO 5103
  5104      CONTINUE
          END IF
        END DO
      END DO
    END IF
  END DO

  nradmax = 0
  DO ir = 1,ikin
    nradmax = MAX0(nradmax,nrad_decay(ir))
  END DO

  IF (ALLOCATED(kradpoint)) THEN
    DEALLOCATE(kradpoint)
    ALLOCATE(kradpoint(nradmax,ikin))
  ELSE
    ALLOCATE(kradpoint(nradmax,ikin))
  END IF
  IF (ALLOCATED(npradpoint)) THEN
    DEALLOCATE(npradpoint)
    ALLOCATE(npradpoint(nradmax,ikin))
  ELSE
    ALLOCATE(npradpoint(nradmax,ikin))
  END IF

  kradpoint = 0
  npradpoint = 1

  DO ir = 1,ikin
    DO kd = 1,nrad_decay(ir)
      kradpoint(kd,ir) = krad_tmp(kd,ir)
      npradpoint(kd,ir) = nprad_tmp(kd,ir)
    END DO
  END DO

  DEALLOCATE(list_tmp)
  DEALLOCATE(krad_tmp)
  DEALLOCATE(nprad_tmp)

ELSE
  WRITE(*,*) ' No aqueous kinetics block found'
END IF

!     **************END OF AQUEOUS KINETICS****************

!     *************  Kd SECTION  ************************

IF (ALLOCATED(distrib)) THEN
  DEALLOCATE(distrib)
END IF
ALLOCATE(distrib(ncomp))
distrib = 0.0

section = 'retardation'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN
  CALL read_kd(nout,ncomp,nretard)

ELSE
  
  WRITE(*,*) ' Retardation parameters not found'
  WRITE(*,*) ' Assuming NO retardation (Kd = 0) '

END IF


!   ***************************************************

! skip what follows if alquimia is defined
#ifndef ALQUIMIA

!************DISCRETIZATION****************************
!  Check for discretization block
!  If absent, assume a reaction path calculation
!******************************************************

9876 CONTINUE
section = 'discretization'
CALL readblock(nin,nout,section,found,ncount)

IF (MultiphaseFlow .AND. .NOT.found) ERROR STOP 'Multiphase spatial capture requires DISCRETIZATION.'

OutputDistanceScale = 1.0

IF (found) THEN

  dist_scale = 1.0d0
  CALL units_distance(nout,section,dist_scale)

  OutputDistanceScale = dist_scale

  !*****************
  !  X discretization
  !******************

  parchar = 'xzones'
  parfind = ' '
  realmult = 0.0
  CALL read_multpar(nout,lchar,parchar,parfind,realmult,lenarray,section)
  IF (parfind == ' ') THEN
  !          write(*,*) ' No discretization in X direction'
  !          write(*,*) ' Setting nx = 1'
    nzonex = 0
    nx = 1
  ELSE
    IF (realmult(1) <= 0.0) THEN
      WRITE(*,*) ' X discretization specified, but no info given'
      WRITE(*,*) ' Setting nx = 1'
      nzonex = 0
      nx = 1
    ELSE
  !            write(*,*) ' X discretization'
  !  Check to see if there are an even number values given
  !  One for the number of cells, the second for the spacing
      IF (MOD(lenarray,2) == 0) THEN
        nzonex = lenarray/2
        DO i = 1,lenarray,2
          ii = (i+1)/2
          nvx(ii) = realmult(i)
          dxxt(ii) = realmult(i+1)
  !                write(*,*) nvx(ii),dxxt(ii)
        END DO
  !              write(*,*)  ' Number of X zones = ',nzonex
      ELSE
        lenarray = lenarray - 1
        IF (lenarray > 1) THEN
          WRITE(*,*) ' Both the number of cells and the grid'
          WRITE(*,*) '   spacing should be specified--'
          WRITE(*,*) '   Using only complete pairs'
          nzonex = lenarray/2
          WRITE(*,*)  ' Number of X zones = ',nzonex
          WRITE(*,*)
          DO i = 1,lenarray,2
            ii = (i+1)/2
            nvx(ii) = realmult(i)
            dxxt(ii) = realmult(i+1)
  !                  write(*,*) nvx(ii),dxxt(ii)
          END DO
        ELSE
          WRITE(*,*) ' Both the number of cells and the grid'
          WRITE(*,*) '   spacing should be specified'
          WRITE(*,*) ' Only one value provided'
          READ(*,*)
          STOP
        END IF
      END IF
    END IF
  END IF

  !!!  End of X discretiztion
  !!!  ********************************************

  !!!IF (.NOT. ReadGridVolumes) THEN
  !*****************
  !  Y discretization
  !******************

  parchar = 'yzones'
  parfind = ' '
  realmult = 0.0
  CALL read_multpar(nout,lchar,parchar,parfind,realmult,lenarray,section)
  IF (parfind == ' ') THEN
  !          write(*,*) ' No discretization in Y direction'
  !          write(*,*) ' Setting ny = 1'
  !          write(*,*)
    nzoney = 0
    ny = 1
  ELSE
    IF (realmult(1) <= 0.0) THEN
      WRITE(*,*) ' Y discretization specified, but no info given'
      WRITE(*,*) ' Setting ny = 1'
      WRITE(*,*)
      nzoney = 0
      ny = 1
    ELSE
  !            write(*,*) ' Y discretization'
  !  Check to see if there are an even number values given
  !  One for the number of cells, the second for the spacing
      IF (MOD(lenarray,2) == 0) THEN
        nzoney = lenarray/2
        DO i = 1,lenarray,2
          ii = (i+1)/2
          nvy(ii) = realmult(i)
          dyyt(ii) = realmult(i+1)
  !                write(*,*) nvy(ii),dyyt(ii)
        END DO
  !              write(*,*)  ' Number of Y zones = ',nzoney
      ELSE
        lenarray = lenarray - 1
        IF (lenarray > 1) THEN
          WRITE(*,*) ' Both the number of cells and the grid'
          WRITE(*,*) '   spacing should be specified--'
          WRITE(*,*) '   Using only complete pairs'
          nzoney = lenarray/2
          WRITE(*,*)  ' Number of Y zones = ',nzoney
          WRITE(*,*)
          DO i = 1,lenarray,2
            ii = (i+1)/2
            nvy(ii) = realmult(i)
            dyyt(ii) = realmult(i+1)
  !                  write(*,*) nvy(ii),dyyt(ii)
          END DO
        ELSE
          WRITE(*,*) ' Both the number of cells and the grid'
          WRITE(*,*) '   spacing should be specified'
          WRITE(*,*) ' Only one value provided'
          READ(*,*)
          STOP
        END IF
      END IF
    END IF
  END IF

  !*****************
  !  Z discretization
  !******************

  parchar = 'zzones'
  parfind = ' '
  realmult = 0.0
  CALL read_multpar(nout,lchar,parchar,parfind,realmult,lenarray,section)

        if (parfind.eq.' ') then
          write(*,*) ' No discretization in Z direction'
          write(*,*) ' Setting nz = 1'
          write(*,*)
          nzonez = 0
          nz = 1
        else
          if (realmult(1).le.0.0) then
            write(*,*) ' Z discretization specified, but no info given'
            write(*,*) ' Setting nz = 1'
            write(*,*)
            nzonez = 0
            nz = 1
          else
            write(*,*) ' Z discretization'

  !  Check to see if there are an even number values given
  !  One for the number of cells, the second for the spacing

           if (mod(lenarray,2).eq.0) then

              nzonez = lenarray/2
              do i = 1,lenarray,2
                ii = (i+1)/2
                nvz(ii) = realmult(i)
                dzzt(ii) = realmult(i+1)
              end do

           else

              lenarray = lenarray - 1
              if (lenarray.gt.1) then
                write(*,*) ' Both the number of cells and the grid'
                write(*,*) '   spacing should be specified--'
                write(*,*) '   Using only complete pairs'
                nzonez = lenarray/2
                write(*,*)  ' Number of Z zones = ',nzonez
                write(*,*)
                do i = 1,lenarray,2
                  ii = (i+1)/2
                  nvz(ii) = realmult(i)
                  dzzt(ii) = realmult(i+1)
                  write(*,*) nvz(ii),dzzt(ii)
                end do

              else

                write(*,*) ' Both the number of cells and the grid'
                write(*,*) '   spacing should be specified'
                write(*,*) ' Only one value provided'
                READ(*,*)
                STOP

              endif
            endif
          endif
        endif

   dxxt = dxxt/dist_scale
   dyyt = dyyt/dist_scale
   dzzt = dzzt/dist_scale

   dist_scale = 1.0d0

  !!! ExportGridLocations  true
  ExportGridLocations = .FALSE.
  parchar = 'ExportGridLocations'
  parfind = ' '
  CALL read_logical(nout,lchar,parchar,parfind,ExportGridLocations)

  IF (ExportGridLocations) THEN
    WRITE(*,*)
    WRITE(*,*) 'Exporting grid locations'
    OPEN(unit=98,file='GridLocations.txt',status='unknown')

  END IF

  !*************

ELSE
  
  WRITE(*,*)
  WRITE(*,*) ' Failed to find discretization block'
  WRITE(*,*)
  nx = 1
  ny = 1
  nz = 1
  nzonex = 0
  nzoney = 0
  nzonez = 0
  nxyz = 1
END IF

! end of block to skip for ALQUIMIA
#else
! ALQUIMIA is defined

! alquimia single-cell chemistry
  nx = 1
  ny = 1
  nz = 1
  nzonex = 0
  nzoney = 0
  nzonez = 0
  nxyz = 1

#endif
! end of ALQUIMIA block


#ifndef ALQUIMIA


IF (nzonex == 0) THEN

ELSE
  nsum = 0
  DO i = 1,nzonex
    nsum = nsum + nvx(i)
  END DO
END IF

IF (nzoney == 0) THEN

ELSE
  nsum = 0
  DO i = 1,nzoney
    nsum = nsum + nvy(i)
  END DO
END IF

IF (nzonez == 0) THEN

ELSE
    nsum = 0
    DO i = 1,nzonez
      nsum = nsum + nvz(i)
    END DO
END IF

  !  Now calculate NX, NY, and NZ

  IF (nzonex == 0) THEN
    
    nx = 1
    IF (ALLOCATED(x)) THEN
      DEALLOCATE(x)
      ALLOCATE(x(0:nx))
    ELSE
      ALLOCATE(x(0:nx))
    END IF
    IF (ALLOCATED(dxx)) THEN
      DEALLOCATE(dxx)
      ALLOCATE(dxx(-1:nx+2))
    ELSE
      ALLOCATE(dxx(-1:nx+2))
    END IF
    dxx(-1) = 1.0d0
    dxx(0) = 1.0d0
    dxx(1) = 1.0d0
    dxx(2) = 1.0d0
    dxx(3) = 1.0d0
    x(0) = 0.0d0
    x(1) = 0.5d0*dxx(1)

  ELSE
    
    nx = 0
    DO i = 1,nzonex
      IF (nvx(i) == 0) THEN
        WRITE(*,*)
        WRITE(*,*) ' Zone with 0 grid cells specified in X dir.'
        READ(*,*)
        STOP
      END IF
      DO jx = 1,nvx(i)
        nx = nx + 1
      END DO
    END DO

    !  Allocate "X" arrays that depend on NX here

    IF (ALLOCATED(x)) THEN
      DEALLOCATE(x)
      ALLOCATE(x(0:nx))
    ELSE
      ALLOCATE(x(0:nx))
    END IF
    IF (ALLOCATED(dxx)) THEN
      DEALLOCATE(dxx)
      ALLOCATE(dxx(-1:nx+2))
    ELSE
      ALLOCATE(dxx(-1:nx+2))
    END IF

    jxx = 0
    DO i = 1,nzonex
      DO jx = 1,nvx(i)
        jxx = jxx + 1
        dxx(jxx) = dxxt(i)
      END DO
    END DO

    dxx(-1) = dxx(1)
    dxx(0) = dxx(1)
    dxx(nx+1) = dxx(nx)
    dxx(nx+2) = dxx(nx)

    x(0) = 0.0d0
    x(1) = 0.5d0*dxx(1)
    DO jx = 2,nx
      x(jx) = x(jx-1) + 0.5d0*(dxx(jx)+dxx(jx-1))
    END DO

  END IF

  1021 FORMAT(2X,'Cell',2X,'Distance (m)')
  1019 FORMAT(1X,i3,1X,1PE12.3)

  IF (nzoney == 0) THEN
    
    ny = 1
    IF (ALLOCATED(y)) THEN
      DEALLOCATE(y)
      ALLOCATE(y(0:ny))
    ELSE
      ALLOCATE(y(0:ny))
    END IF
    IF (ALLOCATED(dyy)) THEN
      DEALLOCATE(dyy)
      ALLOCATE(dyy(-1:ny+2))
    ELSE
      ALLOCATE(dyy(-1:ny+2))
    END IF

    dyy(-1) = 1.0d0
    dyy(0) = 1.0d0
    dyy(1) = 1.0d0
    dyy(2) = 1.0d0
    dyy(3) = 1.0d0
    y(0) = 0.0d0
    y(1) = 0.5d0*dyy(1)
    
  ELSE
    
    ny = 0
    DO i = 1,nzoney
      IF (nvy(i) == 0) THEN
        WRITE(*,*)
        WRITE(*,*) ' Zone with 0 grid cells specified in Y dir.'
        READ(*,*)
        STOP
      END IF
      DO jy = 1,nvy(i)
        ny = ny + 1
      END DO
    END DO

    !  Allocate "Y" arrays that depend on NY here

    IF (ALLOCATED(y)) THEN
      DEALLOCATE(y)
      ALLOCATE(y(0:ny))
    ELSE
      ALLOCATE(y(0:ny))
    END IF
    IF (ALLOCATED(dyy)) THEN
      DEALLOCATE(dyy)
      ALLOCATE(dyy(-1:ny+2))
    ELSE
      ALLOCATE(dyy(-1:ny+2))
    END IF

    jyy = 0
    DO i = 1,nzoney
      DO jy = 1,nvy(i)
        jyy = jyy + 1
        dyy(jyy) = dyyt(i)
      END DO
    END DO

    dyy(-1) = dyy(1)
    dyy(0) = dyy(1)
    dyy(ny+1) = dyy(ny)
    dyy(ny+2) = dyy(ny)

    y(0) = 0.0d0
    y(1) = 0.5d0*dyy(1)
    DO jy = 2,ny
      y(jy) = y(jy-1) + 0.5d0*dyy(jy-1) + 0.5d0*dyy(jy)
    END DO

  END IF

  IF (nzonez == 0) THEN
    nz = 1
    IF (ALLOCATED(z)) THEN
      DEALLOCATE(z)
      ALLOCATE(z(0:nz))
    ELSE
      ALLOCATE(z(0:nz))
    END IF
    IF (ALLOCATED(dzz)) THEN
      DEALLOCATE(dzz)
      ALLOCATE(dzz(0:nx+1,0:ny+1,-1:nz+2))
    ELSE
      ALLOCATE(dzz(0:nx+1,0:ny+1,-1:nz+2))
    END IF
    dzz = 1.0d0
    z(0) = 0.0d0
    z(1) = 0.5d0*dzz(1,1,1)
  ELSE
    nz = 0
    DO i = 1,nzonez
      IF (nvz(i) == 0) THEN
        WRITE(*,*)
        WRITE(*,*) ' Zone with 0 grid cells specified in Z dir.'
        READ(*,*)
        STOP
      END IF
      DO jz = 1,nvz(i)
        nz = nz + 1
      END DO
    END DO

    !  Allocate "Z" arrays that depend on NZ here

    IF (ALLOCATED(z)) THEN
      DEALLOCATE(z)
      ALLOCATE(z(0:nz))
    ELSE
      ALLOCATE(z(0:nz))
    END IF
    IF (ALLOCATED(dzz)) THEN
      DEALLOCATE(dzz)
      ALLOCATE(dzz(0:nx+1,0:ny+1,-1:nz+2))
    ELSE
      ALLOCATE(dzz(0:nx+1,0:ny+1,-1:nz+2))
    END IF

    jzz = 0
    DO i = 1,nzonez
      DO jz = 1,nvz(i)
        jzz = jzz + 1
        dzz(:,:,jzz) = dzzt(i)
      END DO
    END DO

    dzz(:,:,-1) = dzz(:,:,1)
    dzz(:,:,0) = dzz(:,:,1)
    dzz(:,:,nz+1) = dzz(:,:,nz)
    dzz(:,:,nz+2) = dzz(:,:,nz)

    z(0) = 0.0d0
    z(1) = 0.5*dzz(1,1,1)
    DO jz = 2,nz
      z(jz) = z(jz-1) + 0.5*(dzz(1,1,jz)+dzz(1,1,jz-1))
    END DO

  END IF

  WRITE(*,*)
  WRITE(*,*) '  NZ = ',nz
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  NZ = ',nz
  WRITE(iunit2,*)
  WRITE(iunit2,1021)
  DO jz = 1,nz
  WRITE(iunit2,1019) jz,z(jz)
  END DO
  WRITE(iunit2,*)
  
#endif

nxyz = nx*ny*nz

#ifndef ALQUIMIA
IF (MultiphaseFlow) THEN
  BLOCK
    TYPE(LegacyInputDiagnostic) :: mpDiagnostic
    INTEGER(I4B) :: mpStatus,mpCapacity,mpAlloc
    INTEGER(I4B), ALLOCATABLE :: mpLo(:,:),mpHi(:,:)

    IF (Cylindrical .OR. Spherical .OR. CylindricalDivideVolume) &
         ERROR STOP 'Multiphase spatial capture requires Cartesian geometry.'
    IF (jtemp/=0) ERROR STOP 'Multiphase spatial capture does not yet import temperature gradients/files/series.'
    IF (nxyz<1) ERROR STOP 'Invalid multiphase grid extent.'
    section = 'initial_conditions'
    CALL readblock(nin,nout,section,found,ncount)
    IF (.NOT.found) ERROR STOP 'Multiphase spatial capture requires INITIAL_CONDITIONS.'
    ! read_het uses these legacy region arrays (not the full grid arrays).
    ! Allow several overlapping regions even on a small grid.
    mpCapacity=MAX(nxyz,ncount+1)
    IF (ALLOCATED(ndist)) DEALLOCATE(ndist)
    IF (ALLOCATED(jxxlo)) DEALLOCATE(jxxlo)
    IF (ALLOCATED(jxxhi)) DEALLOCATE(jxxhi)
    IF (ALLOCATED(jyylo)) DEALLOCATE(jyylo)
    IF (ALLOCATED(jyyhi)) DEALLOCATE(jyyhi)
    IF (ALLOCATED(jzzlo)) DEALLOCATE(jzzlo)
    IF (ALLOCATED(jzzhi)) DEALLOCATE(jzzhi)
    IF (ALLOCATED(jjfix)) DEALLOCATE(jjfix)
    ALLOCATE(ndist(mpCapacity),jxxlo(mpCapacity),jxxhi(mpCapacity), &
         jyylo(mpCapacity),jyyhi(mpCapacity),jzzlo(mpCapacity),jzzhi(mpCapacity), &
         jjfix(mpCapacity),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate multiphase initial condition regions.'
    ndist=0
    jxxlo=1
    jxxhi=1
    jyylo=1
    jyyhi=1
    jzzlo=1
    jzzhi=1
    jjfix=0
    CALL read_het(nout,nchem,nhet,nx,ny,nz)
    IF (ReadInitialConditions) ERROR STOP 'Multiphase spatial capture does not yet support condition files.'
    IF (nhet<1 .OR. nhet>mpCapacity) ERROR STOP 'Invalid multiphase condition region count.'
    ALLOCATE(mpLo(3,nhet),mpHi(3,nhet),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate multiphase region bounds.'
    mpLo(1,:)=jxxlo(:nhet)
    mpLo(2,:)=jyylo(:nhet)
    mpLo(3,:)=jzzlo(:nhet)
    mpHi(1,:)=jxxhi(:nhet)
    mpHi(2,:)=jyyhi(:nhet)
    mpHi(3,:)=jzzhi(:nhet)
    CALL MapCapturedChemistryToGrid(dxx(1:nx),dyy(1:ny),dzz(1:nx,1:ny,1:nz), &
         ndist(:nhet),mpLo,mpHi,jjfix(:nhet),mpDiagnostic,mpStatus)
    IF (mpStatus/=LegacyInputOK) THEN
      WRITE(*,*) 'Multiphase grid map status:',mpStatus,' stage: ',TRIM(mpDiagnostic%FailedStage)
      WRITE(*,*) 'Cell:',mpDiagnostic%CellXYZ,' condition:',mpDiagnostic%Condition
      ERROR STOP 'Multiphase grid chemistry mapping failed.'
    END IF
    CALL WriteCapturedGridAudit('multiphase-grid-chemistry.tsv',mpStatus)
    IF (mpStatus/=LegacyInputOK) ERROR STOP 'Cannot create multiphase grid chemistry audit.'
    WRITE(*,*) 'MULTIPHASE SPATIAL CHEMISTRY MAPPING COMPLETE'
    WRITE(*,*) 'Grid:',nx,ny,nz,' cells:',nxyz,' regions:',nhet
  END BLOCK

  ! Material initialization uses raw interior cell fields and the
  ! legacy keyword readers, before any Richards or Darcy calculation.
  BLOCK
    TYPE(LegacyInputDiagnostic) :: mpDiagnostic
    TYPE(LegacyGridDiagnostic) :: mpGridDiagnostic
    TYPE(MultiphaseGrid) :: mpGrid
    TYPE(MultiphaseInitialState) :: mpState
    LOGICAL(LGT) :: mpAssemblyTest,mpBoundaryTest,mpSealedFlux,mpOldRichards
    INTEGER(I4B) :: mpBoundaryCodes(6),mpBoundaryConditions(6)
    REAL(DP) :: mpGravity(3)
    TYPE(PreparedBoundaryZoneFace), ALLOCATABLE :: mpZoneFaces(:)
    INTEGER(I4B) :: mpStatus,mpAlloc,mpField,mpZone,mpZoneLo(3),mpZoneHi(3)
    REAL(DP), ALLOCATABLE :: mpK(:,:,:,:),mpVG(:,:,:,:)
    LOGICAL(LGT) :: mpThetaSIsPorosity,mpThetaRIsSaturation,mpPsiIsHead,mpVGIsN
    CHARACTER(LEN=mls), PARAMETER :: mpVGName(4)=[CHARACTER(LEN=mls) :: &
         'vg_theta_s','vg_theta_r','vg_alpha','vg_n']

    IF (jpor==2 .OR. jpor==3) ERROR STOP 'Multiphase material capture does not yet import porosity files.'
    IF (MeterScaleFracture_Veins .OR. SerpentineFracture .OR. nmmLogical .OR. ContactPressureLogical .OR. &
         modflow .OR. ReadNuft) ERROR STOP 'Multiphase material capture does not yet support special geology or external flow.'
    IF (ReadMineralFile .AND. jpor/=-1) ERROR STOP 'Mineral-file-derived porosity is not yet imported.'
    section='flow'
    CALL readblock(nin,nout,section,found,ncount)
    IF (.NOT.found) ERROR STOP 'Multiphase material capture requires FLOW.'
    dist_scale=1.0_DP
    CALL units_distance(nout,section,dist_scale)

    ! Mirror the legacy reader's work arrays before calling any
    ! permeability parser. They are not the published material fields.
    IF (ALLOCATED(permx)) DEALLOCATE(permx)
    IF (ALLOCATED(perminx)) DEALLOCATE(perminx)
    ALLOCATE(permx(0:nx+1,1:ny,1:nz),perminx(0:nx+1,1:ny,1:nz),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate permeability reader workspace.'
    permx=0.0_DP
    perminx=0.0_DP
    IF (ALLOCATED(permy)) DEALLOCATE(permy)
    IF (ALLOCATED(perminy)) DEALLOCATE(perminy)
    ALLOCATE(permy(1:nx,0:ny+1,1:nz),perminy(1:nx,0:ny+1,1:nz),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate permeability reader workspace.'
    permy=0.0_DP
    perminy=0.0_DP
    IF (ALLOCATED(permz)) DEALLOCATE(permz)
    IF (ALLOCATED(perminz)) DEALLOCATE(perminz)
    ALLOCATE(permz(1:nx,1:ny,0:nz+1),perminz(1:nx,1:ny,0:nz+1),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate permeability reader workspace.'
    permz=0.0_DP
    perminz=0.0_DP
    ! Use the same keyword parser as the existing legacy permeability
    ! branch. File formats and special geological overrides are deferred.
    readperm=.FALSE.
    CALL read_permfile(nout,nx,ny,nz,permfile,lfile,readperm,PermFileFormat)
    IF (readperm) ERROR STOP 'Multiphase material capture does not yet import permeability files.'
    ALLOCATE(mpK(nx,ny,nz,3),mpVG(nx,ny,nz,4),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate multiphase material fields.'
    mpK=0.0_DP
    mpVG=0.0_DP

    BLOCK
      IF (ALLOCATED(permzonex)) DEALLOCATE(permzonex)
      IF (ALLOCATED(jxxpermx_lo)) DEALLOCATE(jxxpermx_lo)
      IF (ALLOCATED(jxxpermx_hi)) DEALLOCATE(jxxpermx_hi)
      IF (ALLOCATED(jyypermx_lo)) DEALLOCATE(jyypermx_lo)
      IF (ALLOCATED(jyypermx_hi)) DEALLOCATE(jyypermx_hi)
      IF (ALLOCATED(jzzpermx_lo)) DEALLOCATE(jzzpermx_lo)
      IF (ALLOCATED(jzzpermx_hi)) DEALLOCATE(jzzpermx_hi)
      ALLOCATE(permzonex(0:mperm),jxxpermx_lo(mperm),jxxpermx_hi(mperm), &
           jyypermx_lo(mperm),jyypermx_hi(mperm),jzzpermx_lo(mperm),jzzpermx_hi(mperm),STAT=mpAlloc)
      IF (mpAlloc/=0) ERROR STOP 'Cannot allocate permeability zone data.'
      permzonex=-1.0_DP
      npermx=0
      CALL read_permx(nout,nx,ny,nz,npermx)
      IF (npermx<0 .OR. npermx>mperm) ERROR STOP 'Invalid permeability zone count.'
      IF (permzonex(0)<=0.0_DP) ERROR STOP 'Missing positive X default permeability.'
      mpK(:,:,:,1)=permzonex(0)
      DO mpZone=1,npermx
        mpZoneLo=[jxxpermx_lo(mpZone),jyypermx_lo(mpZone),jzzpermx_lo(mpZone)]
        mpZoneHi=[jxxpermx_hi(mpZone),jyypermx_hi(mpZone),jzzpermx_hi(mpZone)]
        CALL ApplyCapturedMaterialZone(mpK(:,:,:,1),permzonex(mpZone),mpZoneLo,mpZoneHi,1,mpStatus)
        IF (mpStatus/=LegacyInputOK) ERROR STOP 'Invalid X permeability zone.'
      END DO
      DEALLOCATE(permzonex,jxxpermx_lo,jxxpermx_hi, &
           jyypermx_lo,jyypermx_hi,jzzpermx_lo,jzzpermx_hi)
    END BLOCK

    IF (ny>1) THEN
      IF (ALLOCATED(permzoney)) DEALLOCATE(permzoney)
      IF (ALLOCATED(jxxpermy_lo)) DEALLOCATE(jxxpermy_lo)
      IF (ALLOCATED(jxxpermy_hi)) DEALLOCATE(jxxpermy_hi)
      IF (ALLOCATED(jyypermy_lo)) DEALLOCATE(jyypermy_lo)
      IF (ALLOCATED(jyypermy_hi)) DEALLOCATE(jyypermy_hi)
      IF (ALLOCATED(jzzpermy_lo)) DEALLOCATE(jzzpermy_lo)
      IF (ALLOCATED(jzzpermy_hi)) DEALLOCATE(jzzpermy_hi)
      ALLOCATE(permzoney(0:mperm),jxxpermy_lo(mperm),jxxpermy_hi(mperm), &
           jyypermy_lo(mperm),jyypermy_hi(mperm),jzzpermy_lo(mperm),jzzpermy_hi(mperm),STAT=mpAlloc)
      IF (mpAlloc/=0) ERROR STOP 'Cannot allocate permeability zone data.'
      permzoney=-1.0_DP
      npermy=0
      CALL read_permy(nout,nx,ny,nz,npermy)
      IF (npermy<0 .OR. npermy>mperm) ERROR STOP 'Invalid permeability zone count.'
      IF (permzoney(0)<=0.0_DP) ERROR STOP 'Missing positive Y default permeability.'
      mpK(:,:,:,2)=permzoney(0)
      DO mpZone=1,npermy
        mpZoneLo=[jxxpermy_lo(mpZone),jyypermy_lo(mpZone),jzzpermy_lo(mpZone)]
        mpZoneHi=[jxxpermy_hi(mpZone),jyypermy_hi(mpZone),jzzpermy_hi(mpZone)]
        CALL ApplyCapturedMaterialZone(mpK(:,:,:,2),permzoney(mpZone),mpZoneLo,mpZoneHi,2,mpStatus)
        IF (mpStatus/=LegacyInputOK) ERROR STOP 'Invalid Y permeability zone.'
      END DO
      DEALLOCATE(permzoney,jxxpermy_lo,jxxpermy_hi, &
           jyypermy_lo,jyypermy_hi,jzzpermy_lo,jzzpermy_hi)
    END IF

    IF (nz>1) THEN
      IF (ALLOCATED(permzonez)) DEALLOCATE(permzonez)
      IF (ALLOCATED(jxxpermz_lo)) DEALLOCATE(jxxpermz_lo)
      IF (ALLOCATED(jxxpermz_hi)) DEALLOCATE(jxxpermz_hi)
      IF (ALLOCATED(jyypermz_lo)) DEALLOCATE(jyypermz_lo)
      IF (ALLOCATED(jyypermz_hi)) DEALLOCATE(jyypermz_hi)
      IF (ALLOCATED(jzzpermz_lo)) DEALLOCATE(jzzpermz_lo)
      IF (ALLOCATED(jzzpermz_hi)) DEALLOCATE(jzzpermz_hi)
      ALLOCATE(permzonez(0:mperm),jxxpermz_lo(mperm),jxxpermz_hi(mperm), &
           jyypermz_lo(mperm),jyypermz_hi(mperm),jzzpermz_lo(mperm),jzzpermz_hi(mperm),STAT=mpAlloc)
      IF (mpAlloc/=0) ERROR STOP 'Cannot allocate permeability zone data.'
      permzonez=-1.0_DP
      npermz=0
      CALL read_permz(nout,nx,ny,nz,npermz)
      IF (npermz<0 .OR. npermz>mperm) ERROR STOP 'Invalid permeability zone count.'
      IF (permzonez(0)<=0.0_DP) ERROR STOP 'Missing positive Z default permeability.'
      mpK(:,:,:,3)=permzonez(0)
      DO mpZone=1,npermz
        mpZoneLo=[jxxpermz_lo(mpZone),jyypermz_lo(mpZone),jzzpermz_lo(mpZone)]
        mpZoneHi=[jxxpermz_hi(mpZone),jyypermz_hi(mpZone),jzzpermz_hi(mpZone)]
        CALL ApplyCapturedMaterialZone(mpK(:,:,:,3),permzonez(mpZone),mpZoneLo,mpZoneHi,3,mpStatus)
        IF (mpStatus/=LegacyInputOK) ERROR STOP 'Invalid Z permeability zone.'
      END DO
      DEALLOCATE(permzonez,jxxpermz_lo,jxxpermz_hi, &
           jyypermz_lo,jyypermz_hi,jzzpermz_lo,jzzpermz_hi)
    END IF

    DEALLOCATE(permx,permy,permz,perminx,perminy,perminz)

    parchar='hydraulic_function'
    parfind=' '
    CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
    IF (parfind/=' ' .AND. TRIM(dumstring)/='VGM' .AND. TRIM(dumstring)/='vgm') &
         ERROR STOP 'Multiphase material capture currently supports only VGM.'
    mpThetaSIsPorosity=.TRUE.
    mpThetaRIsSaturation=.FALSE.
    mpPsiIsHead=.TRUE.
    mpVGIsN=.TRUE.
    parchar='theta_s_is_porosity'
    parfind=' '
    CALL read_logical(nout,lchar,parchar,parfind,mpThetaSIsPorosity)
    parchar='theta_r_is_S_r'
    parfind=' '
    CALL read_logical(nout,lchar,parchar,parfind,mpThetaRIsSaturation)
    parchar='psi_is_head'
    parfind=' '
    CALL read_logical(nout,lchar,parchar,parfind,mpPsiIsHead)
    parchar='vg_is_n'
    parfind=' '
    CALL read_logical(nout,lchar,parchar,parfind,mpVGIsN)

    ! The VGM reader is the same one used by the legacy Richards path.
    ! Use its zone table, not VGM_parameters or ghost-cell state.
    IF (ALLOCATED(VG_params_zone)) DEALLOCATE(VG_params_zone)
    IF (ALLOCATED(jxx_VG_params_lo)) DEALLOCATE(jxx_VG_params_lo)
    IF (ALLOCATED(jxx_VG_params_hi)) DEALLOCATE(jxx_VG_params_hi)
    IF (ALLOCATED(jyy_VG_params_lo)) DEALLOCATE(jyy_VG_params_lo)
    IF (ALLOCATED(jyy_VG_params_hi)) DEALLOCATE(jyy_VG_params_hi)
    IF (ALLOCATED(jzz_VG_params_lo)) DEALLOCATE(jzz_VG_params_lo)
    IF (ALLOCATED(jzz_VG_params_hi)) DEALLOCATE(jzz_VG_params_hi)

    ALLOCATE(VG_params_zone(0:mperm),jxx_VG_params_lo(mperm),jxx_VG_params_hi(mperm), &
         jyy_VG_params_lo(mperm),jyy_VG_params_hi(mperm),jzz_VG_params_lo(mperm), &
         jzz_VG_params_hi(mperm),STAT=mpAlloc)
    IF (mpAlloc/=0) ERROR STOP 'Cannot allocate VGM zone data.'
    DO mpField=1,4
      IF (mpField==1 .AND. mpThetaSIsPorosity) CYCLE
      parchar='read_'//TRIM(mpVGName(mpField))//'_file'
      parfind=' '
      CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,Richards_FileFormat)
      IF (parfind/=' ') ERROR STOP 'Multiphase material capture does not yet import VGM files.'
      parchar=mpVGName(mpField)
      parfind=' '
      VG_params_zone=-1.0_DP
      nzones_VG_params=0
      VG_error=0
      CALL read_vanGenuchten_parameters(nout,parchar,parfind,nx,ny,nz,nzones_VG_params,VG_error)
      IF (parfind==' ' .OR. VG_error/=0) THEN
        WRITE(*,*) 'Invalid or missing VGM keyword: ',TRIM(parchar)
        ERROR STOP 'Multiphase VGM parameter read failure.'
      END IF
      IF (nzones_VG_params<0 .OR. nzones_VG_params>mperm) ERROR STOP 'Invalid VGM zone count.'
      mpVG(:,:,:,mpField)=VG_params_zone(0)
      DO mpZone=1,nzones_VG_params
        mpZoneLo=[jxx_VG_params_lo(mpZone),jyy_VG_params_lo(mpZone),jzz_VG_params_lo(mpZone)]
        mpZoneHi=[jxx_VG_params_hi(mpZone),jyy_VG_params_hi(mpZone),jzz_VG_params_hi(mpZone)]
        CALL ApplyCapturedMaterialZone(mpVG(:,:,:,mpField),VG_params_zone(mpZone),mpZoneLo,mpZoneHi,0,mpStatus)
        IF (mpStatus/=LegacyInputOK) ERROR STOP 'Invalid VGM parameter zone.'
      END DO
    END DO
    DEALLOCATE(VG_params_zone,jxx_VG_params_lo,jxx_VG_params_hi,jyy_VG_params_lo,jyy_VG_params_hi, &
         jzz_VG_params_lo,jzz_VG_params_hi)

    CALL MapCapturedGridMaterials(porcond(:nchem),mpK(:,:,:,1),mpK(:,:,:,2),mpK(:,:,:,3), &
         mpVG(:,:,:,1),mpVG(:,:,:,2),mpVG(:,:,:,3),mpVG(:,:,:,4), &
         mpThetaSIsPorosity,mpThetaRIsSaturation,mpPsiIsHead,mpVGIsN,dist_scale,rho_water,mpDiagnostic,mpStatus)
    IF (mpStatus/=LegacyInputOK) THEN
      WRITE(*,*) 'Multiphase material status:',mpStatus,' stage: ',TRIM(mpDiagnostic%FailedStage)
      WRITE(*,*) 'Cell:',mpDiagnostic%CellXYZ,' condition:',mpDiagnostic%Condition,' kernel:',mpDiagnostic%KernelError
      ERROR STOP 'Multiphase material mapping failed.'
    END IF
    CALL WriteCapturedMaterialAudit('multiphase-grid-materials.tsv',mpStatus)
    IF (mpStatus/=LegacyInputOK) ERROR STOP 'Cannot create multiphase material audit.'
    WRITE(*,*) 'MULTIPHASE HYDRAULIC MATERIAL MAPPING COMPLETE'
    ! Optional explicit phase/property reference input. Without this
    ! keyword preserve the existing intentional post-material stop.
    section='flow'
    CALL readblock(nin,nout,section,found,ncount)
    IF (.NOT.found) ERROR STOP 'Multiphase initialization requires FLOW.'
    parchar='multiphase_initialization_file'
    parfind=' '
    dumstring=' '
    CALL readCaseSensitive(nout,lchar,parchar,parfind,dumstring,section)
    IF (parfind/=' ') THEN
      CALL InitializeCapturedPhaseStateFromFile(TRIM(dumstring),rho_water,mpDiagnostic,mpStatus)
      IF (mpStatus/=LegacyInputOK) THEN
        WRITE(*,*) 'Multiphase phase initialization status:',mpStatus,' stage: ',TRIM(mpDiagnostic%FailedStage)
        WRITE(*,*) 'Cell:',mpDiagnostic%CellXYZ,' condition:',mpDiagnostic%Condition,' kernel:',mpDiagnostic%KernelError
        ERROR STOP 'Multiphase initial phase state failed.'
      END IF
      CALL WriteCapturedPhaseAudits('multiphase-initial-phase.tsv','multiphase-initial-inventory.tsv', &
           'multiphase-initial-gas-phase.tsv',mpStatus)
      IF (mpStatus/=LegacyInputOK) ERROR STOP 'Cannot create multiphase phase-state audits.'
      WRITE(*,*) 'MULTIPHASE INITIAL PHASE STATE COMPLETE'
    END IF
    ! Opt-in closed/internal-face assembly evaluation ONLY. Do not
    ! infer real gravity, ignore a fixed-cell constraint during a step,
    ! or advance a deck whose boundary/kinetic models are not imported.
    section='flow'
    CALL readblock(nin,nout,section,found,ncount)
    IF (.NOT.found) ERROR STOP 'Multiphase assembly test requires FLOW.'
    parchar='multiphase_assembly_test'
    parfind=' '
    mpAssemblyTest=.FALSE.
    CALL read_logical(nout,lchar,parchar,parfind,mpAssemblyTest)
    IF (mpTransient) mpAssemblyTest=.TRUE.
    IF (mpLiveReactionTest .AND. .NOT.mpAssemblyTest) ERROR STOP 'Reaction test requires multiphase_assembly_test.'
    parchar='multiphase_boundary_test'
    parfind=' '
    mpBoundaryTest=.FALSE.
    CALL read_logical(nout,lchar,parchar,parfind,mpBoundaryTest)
    IF (mpTransient) mpBoundaryTest=.TRUE.
    IF (mpBoundaryTest .AND. .NOT.mpLiveReactionTest) ERROR STOP 'Boundary test requires live reaction test.'
    IF (mpAssemblyTest) THEN
      IF (.NOT.CapturedMultiphaseInput%InitialPhase%Ready) ERROR STOP 'Multiphase assembly test requires initial phase state.'
      ASSOCIATE(s=>CapturedMultiphaseInput,sp=>CapturedMultiphaseInput%Spatial, &
           hy=>CapturedMultiphaseInput%Hydraulic,p=>CapturedMultiphaseInput%InitialPhase)
        CALL InitializePreparedCartesianGrid(sp%Dx,sp%Dy,sp%Dz,sp%BulkVolumeM3,hy%Porosity, &
             hy%Kx,hy%Ky,hy%Kz,hy%Capillary,p%Reference,p%X,p%MobileInventory,p%Cell%EnergyDensity, &
             [0.0_DP,0.0_DP,0.0_DP],mpGrid,mpState,mpGridDiagnostic,mpStatus)
        IF (mpStatus/=LegacyGridOK) THEN
          WRITE(*,*) 'Multiphase grid status:',mpStatus,' stage: ',TRIM(mpGridDiagnostic%FailedStage)
          WRITE(*,*) 'Cell:',mpGridDiagnostic%CellXYZ,' kernel:',mpGridDiagnostic%KernelError
          ERROR STOP 'Multiphase finite-volume grid creation failed.'
        END IF
        WRITE(*,*) 'MULTIPHASE FINITE-VOLUME GRID COMPLETE'
        WRITE(*,*) 'Cells:',mpState%Graph%nCell,' faces:',mpState%Graph%nFace,' blocks:',mpState%Graph%nBlock
        WRITE(*,*) 'Internal assembly diagnostic only: no gravity, exterior boundaries, fixed-cell constraints, or reactions.'
        CALL AuditPreparedGridAssembly(mpGrid,mpState,s%ComponentName,mpGridDiagnostic,mpStatus)
        IF (mpStatus/=LegacyGridOK) THEN
          WRITE(*,*) 'Multiphase assembly status:',mpStatus,' stage: ',TRIM(mpGridDiagnostic%FailedStage)
          WRITE(*,*) 'Cell:',mpGridDiagnostic%FailedCell,' face:',mpGridDiagnostic%FailedFace,' kernel:',mpGridDiagnostic%KernelError
          ERROR STOP 'Multiphase initial finite-volume assembly failed.'
        END IF
        WRITE(*,*) 'MULTIPHASE INITIAL FINITE-VOLUME ASSEMBLY COMPLETE'
        IF (mpLiveReactionTest) THEN
          BLOCK
            TYPE(LegacyMineralKinetics) :: mpMinerals
            TYPE(LegacyKineticsDiagnostic) :: mpKinDiagnostic
            TYPE(LegacyAqueousKinetics) :: mpAqueous
            TYPE(LegacyAqueousDiagnostic) :: mpAqDiagnostic
            REAL(DP), ALLOCATABLE :: mpVolume(:,:,:,:),mpArea(:,:,:,:),mpPorFactor(:,:,:)
            INTEGER :: ix,iy,iz,icond
            INTEGER(I4B) :: supplyCell
            INTRINSIC :: SUM,COUNT
            ! Only condition-based mineral inventories and initial bulk
            ! areas are supported here. No feedback to permeability,
            ! porosity or mineral distribution files.
            IF (ReadMineralFile .OR. PseudomorphicLogical .OR. &
                PorosityDamp/=1.0_DP .OR. nrct/=nkin) &
                ERROR STOP 'Unsupported mineral distribution or kinetic option for live reaction test.'
            IF (ANY(MineralMoles(:nrct,:nchem)/=0.0_DP)) &
                ERROR STOP 'Mineral inventory specified per fluid mass is not yet supported.'
            IF (ALLOCATED(SumMineralSurfaceArea)) THEN
              IF (ANY(SumMineralSurfaceArea)) ERROR STOP 'Summed mineral reactive areas are not yet supported.'
            END IF
            IF (ANY(distrib/=0.0_DP)) ERROR STOP 'Retardation is not yet supported by live reaction test.'
            CALL CaptureResolvedLegacyMineralKinetics(ncomp,nspec,ngas,nrct,REAL(secyr,DP), &
                 ntemp>1 .AND. .NOT.RunIsothermal,.FALSE.,mpMinerals,mpKinDiagnostic,mpStatus)
            IF (mpStatus/=LegacyKineticsOK) THEN
              WRITE(*,*) 'Mineral capture:',mpStatus,' stage: ',TRIM(mpKinDiagnostic%FailedStage), &
                   ' mineral:',mpKinDiagnostic%Mineral,' path:',mpKinDiagnostic%Path
              ERROR STOP 'Live mineral kinetics capture failed.'
            END IF
            ALLOCATE(mpVolume(nrct,nx,ny,nz),mpArea(nrct,nx,ny,nz),mpPorFactor(nx,ny,nz),STAT=mpAlloc)
            IF (mpAlloc/=0) ERROR STOP 'Cannot allocate live mineral mapping work arrays.'
            mpPorFactor=1.0_DP
            DO iz=1,nz
              DO iy=1,ny
                DO ix=1,nx
                  icond=sp%ConditionIndex(ix,iy,iz)
                  mpVolume(:,ix,iy,iz)=volin(:nrct,icond)
                  mpArea(:,ix,iy,iz)=areain(:nrct,icond)
                  IF (SUM(mpVolume(:,ix,iy,iz))>1.0_DP-hy%Porosity(ix,iy,iz)+1.0E-10_DP) &
                       ERROR STOP 'Initial mineral volume exceeds available solid volume.'
                END DO
              END DO
            END DO
            CALL MapLegacyGridMinerals(mpMinerals,sp%ConditionIndex,mpVolume,mpArea,mpArea,mpVolume, &
                 volin(:nrct,:nchem),iarea(:nrct,:nchem),mpPorFactor,.FALSE.,mpGrid,mpKinDiagnostic,mpStatus)
            IF (mpStatus/=LegacyKineticsOK) THEN
              WRITE(*,*) 'Mineral mapping:',mpStatus,' stage: ',TRIM(mpKinDiagnostic%FailedStage), &
                   ' cell:',mpKinDiagnostic%CellXYZ
              ERROR STOP 'Live mineral grid mapping failed.'
            END IF
            IF (UseDiffusionLimit) THEN
              IF (mpSupplyDiffusivity<0.0_DP .OR. mpSupplyLength<=0.0_DP) &
                   ERROR STOP 'UseDiffusionLimit requires multiphase_supply_diffusivity >= 0 and positive multiphase_supply_length.'
              mpGrid%LaggedSupplyDiffusivity=mpSupplyDiffusivity
              mpGrid%LaggedSupplyLength=mpSupplyLength
              ALLOCATE(mpGrid%LaggedSupplyMask(ncomp),STAT=mpAlloc)
              IF (mpAlloc/=0) ERROR STOP 'Cannot allocate precipitation supply mask.'
              mpGrid%LaggedSupplyMask=.TRUE.
              ! Legacy exclusions plus explicit water slot (normally slot 1).
              mpGrid%LaggedSupplyMask(1)=.FALSE.
              mpGrid%LaggedSupplyMask(mpState%Graph%Layout%Isothermal%Pressure)=.FALSE.
              IF (ikph>=1 .AND. ikph<=ncomp) mpGrid%LaggedSupplyMask(ikph)=.FALSE.
              IF (iko2>=1 .AND. iko2<=ncomp) mpGrid%LaggedSupplyMask(iko2)=.FALSE.
              WRITE(*,*) 'Eligible supply components:',COUNT(mpGrid%LaggedSupplyMask)
              IF (mpSupplyImplicit) THEN
                CALL ConfigureImplicitMineralSupply(mpGrid,mpState,mpStatus,supplyCell, &
                     Bidirectional=mpSupplyBidirectional)
              ELSE
                CALL RefreshLaggedMineralSupply(mpGrid,mpState,mpStatus,supplyCell)
              END IF
              IF (mpStatus/=TimeStepOK) THEN
                WRITE(*,*) 'Precipitation supply initialization failed, cell:',supplyCell
                ERROR STOP 'Invalid mineral diffusion supply.'
              END IF
              IF (mpSupplyImplicit) THEN
                IF (mpSupplyBidirectional) THEN
                  WRITE(*,*) 'MULTIPHASE IMPLICIT BIDIRECTIONAL DIFFUSION SUPPLY ENABLED'
                ELSE
                  WRITE(*,*) 'MULTIPHASE IMPLICIT DIFFUSION SUPPLY ENABLED'
                END IF
              ELSE
                WRITE(*,*) 'MULTIPHASE LAGGED DIFFUSION SUPPLY ENABLED'
              END IF
              WRITE(*,*) 'Supply D (m2/s):',mpGrid%LaggedSupplyDiffusivity, &
                   ' boundary layer (m):',mpGrid%LaggedSupplyLength
            END IF
            CALL CaptureResolvedLegacyAqueousKinetics(ncomp,nspec,nrct,ikin,REAL(secyr,DP), &
                 .FALSE.,mpAqueous,mpAqDiagnostic,mpStatus)
            IF (mpStatus/=LegacyAqueousOK) THEN
              WRITE(*,*) 'Aqueous capture:',mpStatus,' stage: ',TRIM(mpAqDiagnostic%FailedStage), &
                   ' reaction:',mpAqDiagnostic%Reaction
              ERROR STOP 'Live aqueous kinetics capture failed.'
            END IF
            CALL MapLegacyGridAqueousKinetics(mpAqueous,mpGrid,mpAqDiagnostic,mpStatus)
            IF (mpStatus/=LegacyAqueousOK) THEN
              WRITE(*,*) 'Aqueous mapping:',mpStatus,' stage: ',TRIM(mpAqDiagnostic%FailedStage), &
                   ' cell:',mpAqDiagnostic%Cell
              ERROR STOP 'Live aqueous grid mapping failed.'
            END IF
            WRITE(*,*) 'MULTIPHASE LIVE REACTION MAPPING COMPLETE'
            WRITE(*,*) 'Minerals:',nrct,' mineral paths:',mpMinerals%nPath,' aqueous reactions:',ikin
            CALL AuditPreparedReactionAssembly(mpGrid,mpState,s%ComponentName,umin(:nrct),mpGridDiagnostic,mpStatus)
            IF (mpStatus/=LegacyGridOK) THEN
              WRITE(*,*) 'Reactive assembly:',mpStatus,' stage: ',TRIM(mpGridDiagnostic%FailedStage), &
                   ' cell:',mpGridDiagnostic%FailedCell,' kernel:',mpGridDiagnostic%KernelError
              ERROR STOP 'Multiphase initial reactive assembly failed.'
            END IF
            WRITE(*,*) 'MULTIPHASE INITIAL REACTIVE ASSEMBLY COMPLETE'
          END BLOCK
        END IF
        IF (mpBoundaryTest) THEN
          ! Explicit diagnostic controls for the new solver. Never turn
          ! an existing Richards hydraulic flux/head into a reservoir.
          section='flow'
          CALL readblock(nin,nout,section,found,ncount)
          IF (.NOT.found) ERROR STOP 'Multiphase boundary test requires FLOW.'
          parchar='richards'
          parfind=' '
          mpOldRichards=.FALSE.
          CALL read_logical(nout,lchar,parchar,parfind,mpOldRichards)
          IF (mpOldRichards) ERROR STOP 'Richards hydraulic boundary controls are not yet imported.'
          parchar='multiphase_sealed_flux'
          parfind=' '
          mpSealedFlux=.FALSE.
          CALL read_logical(nout,lchar,parchar,parfind,mpSealedFlux)
          CALL CheckPreparedHydraulicRecords(nout,mpGridDiagnostic,mpStatus)
          IF (mpStatus/=LegacyGridOK) THEN
            WRITE(*,*) TRIM(mpGridDiagnostic%FailedStage)
            ERROR STOP 'Conflicting or missing live hydraulic controls.'
          END IF
          ! Use the legacy Darcy gravity direction and magnitude.
          ! velocalc adds +SignGravity*g*cos(angle) in the positive
          ! coordinate direction. This is acceleration, NOT head slope.
          REWIND nout
          CALL read_gravity(nout)
          mpGravity=9.806_DP*SignGravity*[COSD(x_angle),COSD(y_angle),COSD(z_angle)]
          WRITE(*,*) 'Multiphase gravity acceleration (m/s2):',mpGravity
          BLOCK
            LOGICAL :: zoneFound
            CALL ReadPreparedBoundaryZones(nin,sp%N,s%ConditionName,mpZoneFaces,zoneFound,mpGridDiagnostic,mpStatus)
            IF (mpStatus/=LegacyGridOK) THEN
              WRITE(*,*) 'Boundary zone:',mpGridDiagnostic%BoundaryIndex,' stage: ',TRIM(mpGridDiagnostic%FailedStage)
              ERROR STOP 'Multiphase boundary zone capture failed.'
            END IF
            found=zoneFound
          END BLOCK
          IF (mpTransient .AND. .NOT.found) ERROR STOP 'Multiphase transient requires explicit MULTIPHASE_BOUNDARIES.'
          IF (found) THEN
            WRITE(*,*) 'Explicit MULTIPHASE_BOUNDARIES replaces legacy chemical boundary records for multiphase flow.'
            CALL AttachPreparedBoundaryZones(sp%Dx,sp%Dy,sp%Dz,hy%Kx,hy%Ky,hy%Kz,mpGravity, &
                 mpZoneFaces,p%Seed,sp%FixedCell,mpGrid,mpState,mpGridDiagnostic,mpStatus)
            IF (mpStatus==LegacyGridOK) THEN
              WRITE(*,*) 'MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE: ',SIZE(mpZoneFaces),' faces'
            END IF
          ELSE
            section='boundary_conditions'
            CALL readblock(nin,nout,section,found,ncount)
            IF (.NOT.found) ERROR STOP 'Multiphase boundary test requires BOUNDARY_CONDITIONS.'
            CALL ReadPreparedExteriorRecords(nout,sp%N,s%ConditionName,mpSealedFlux, &
                 mpBoundaryCodes,mpBoundaryConditions,mpGridDiagnostic,mpStatus)
            IF (mpStatus/=LegacyGridOK) THEN
              WRITE(*,*) 'Boundary record:',mpGridDiagnostic%BoundaryIndex,' stage: ',TRIM(mpGridDiagnostic%FailedStage)
              ERROR STOP 'Multiphase exterior condition capture failed.'
            END IF
            CALL AttachPreparedExterior(sp%Dx,sp%Dy,sp%Dz,hy%Kx,hy%Ky,hy%Kz,mpGravity, &
                 mpBoundaryCodes,mpBoundaryConditions,p%Seed,sp%FixedCell,mpGrid,mpState,mpGridDiagnostic,mpStatus)
          END IF
          IF (mpStatus/=LegacyGridOK) THEN
            WRITE(*,*) 'Boundary mapping:',mpStatus,' stage: ',TRIM(mpGridDiagnostic%FailedStage), &
                 ' cell:',mpGridDiagnostic%CellXYZ,' kernel:',mpGridDiagnostic%KernelError
            ERROR STOP 'Multiphase exterior mapping failed.'
          END IF
          WRITE(*,*) 'MULTIPHASE LIVE BOUNDARIES AND GRAVITY COMPLETE'
          WRITE(*,*) 'Faces:',mpState%Graph%nFace,' reservoirs:',SIZE(mpGrid%Reservoir),' blocks:',mpState%Graph%nBlock
          CALL AuditPreparedOpenAssembly(mpGrid,mpState,s%ComponentName,mpGridDiagnostic,mpStatus)
          IF (mpStatus/=LegacyGridOK) THEN
            WRITE(*,*) 'Open assembly:',mpStatus,' stage: ',TRIM(mpGridDiagnostic%FailedStage), &
                 ' cell:',mpGridDiagnostic%FailedCell,' face:',mpGridDiagnostic%FailedFace,' kernel:',mpGridDiagnostic%KernelError
            ERROR STOP 'Multiphase open reactive assembly failed.'
          END IF
          WRITE(*,*) 'MULTIPHASE OPEN REACTIVE ASSEMBLY COMPLETE'
          IF (mpTransient) THEN
            BLOCK
              TYPE(MultiphaseOutputMetadata) :: mpMetadata
              TYPE(MultiphaseDriverReport) :: mpReport
              INTEGER(I4B) :: ixm,iym,izm,icm
              REAL(DP) :: xm,ym,zm
              CHARACTER(LEN=mls) :: mpRunFile
              section='flow'
              CALL readblock(nin,nout,section,found,ncount)
              IF (.NOT.found) ERROR STOP 'Multiphase transient requires FLOW.'
              parchar='multiphase_run_file'
              parfind=' '
              mpRunFile=' '
              CALL readCaseSensitive(nout,lchar,parchar,parfind,mpRunFile,section)
              IF (parfind==' ' .OR. LEN_TRIM(mpRunFile)==0) ERROR STOP 'Specify multiphase_run_file in FLOW.'
              mpMetadata%ComponentName=s%ComponentName
              mpMetadata%AqueousName=ulab(:ncomp+nspec)
              mpMetadata%GasName=namg(:ngas)
              mpMetadata%HydrogenIndex=ikph
              ALLOCATE(mpMetadata%MineralName(nrct,nxyz),mpMetadata%CellCenterM(3,nxyz))
              ! Compute cell centers in linear time, including nonuniform
              ! vertical cell thicknesses, with the grid's cell numbering.
              ym=0.0_DP
              DO iym=1,ny
                xm=0.0_DP
                DO ixm=1,nx
                  zm=0.0_DP
                  DO izm=1,nz
                    icm=ixm+(iym-1)*nx+(izm-1)*nx*ny
                    mpMetadata%MineralName(:,icm)=umin(:nrct)
                    mpMetadata%CellCenterM(:,icm)=[xm+0.5_DP*sp%Dx(ixm), &
                         ym+0.5_DP*sp%Dy(iym),zm+0.5_DP*sp%Dz(ixm,iym,izm)]
                    zm=zm+sp%Dz(ixm,iym,izm)
                  END DO
                  xm=xm+sp%Dx(ixm)
                END DO
                ym=ym+sp%Dy(iym)
              END DO
              WRITE(*,*) 'MULTIPHASE TRANSIENT SIMULATION START'
              CALL RunPreparedMultiphaseInput(TRIM(mpRunFile),mpGrid,mpState,mpMetadata,mpReport,mpStatus)
              WRITE(*,*) 'Multiphase status:',mpStatus,' ',TRIM(mpReport%Message)
              WRITE(*,*) 'Last accepted time (s):',mpReport%LastAcceptedSec
              WRITE(*,*) 'Accepted steps:',mpReport%AcceptedSteps,' rejected attempts:',mpReport%RejectedAttempts
              IF (mpReport%Balance%Ready) WRITE(*,*) 'Maximum relative conservation defect:', &
                   MAXVAL(mpReport%Balance%RelativeDefect)
              IF (mpStatus/=ApplicationOK .OR. .NOT.mpReport%Completed) THEN
                WRITE(*,*) 'Last timestep status:',mpReport%LastTimeStepStatus
                WRITE(*,*) 'Last timestep rejection: ',TRIM(mpReport%LastStep%LastRejection)
                ERROR STOP 'Multiphase transient simulation failed.'
              END IF
              WRITE(*,*) 'MULTIPHASE TRANSIENT SIMULATION COMPLETE'
              WRITE(*,*) '*** RUN SUCCESSFULLY COMPLETED ***'
            END BLOCK
            RETURN
          END IF
        END IF
      END ASSOCIATE
    END IF
    ! Diagnostic modes still stop before legacy flow or time integration.
    ERROR STOP 'Multiphase solver dispatch is not yet enabled.'
  END BLOCK
END IF
#endif

IF (nx == 3 .and. ny == 1 .and. nz == 1) THEN
  ihindmarsh = 0
END IF

IF (ALLOCATED(gammawater)) THEN
  DEALLOCATE(gammawater)
  ALLOCATE(gammawater(nx,ny,nz))
ELSE
  ALLOCATE(gammawater(nx,ny,nz))
END IF
IF (ALLOCATED(lngammawater)) THEN
  DEALLOCATE(lngammawater)
  ALLOCATE(lngammawater(nx,ny,nz))
ELSE
  ALLOCATE(lngammawater(nx,ny,nz))
END IF

gammawater = 1.0d0
lngammawater = 0.0d0

!!!  **************  End of DISCRETIZATION  *********************************
!!!  ************************************************************************

IF (nxyz > nx .OR. nxyz == 1) THEN
  IF (spherical) THEN
    WRITE(*,*)
    WRITE(*,*) ' Spherical coordinates allowed presently only for 1D (in X) case'
    WRITE(*,*) ' Aborting run'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
END IF

IF (nxyz == 1) THEN
  ihindmarsh = 0
  petscon = .FALSE.
END IF

IF (nx > 1 .AND. ny > 1 .AND. GIMRT) THEN      !  2D or greater problem
  IF (SolveHindmarsh .OR. ihindmarsh == 1) THEN
    WRITE(*,*)
    WRITE(*,*) ' Hindmarsh block tridiagonal solver cannot be used for 2D/3D problems'
    WRITE(*,*) ' Switching to PETSc '
    WRITE(*,*) ' Return to continue'
    READ(*,*)
    ihindmarsh = 0
    petscon = .TRUE.
  END IF
END IF

IF (nx > 1 .AND. ny > 1 .AND. nz > 1) THEN               !  3D problem, use OS3D
  IF (GIMRT) THEN
    WRITE(*,*)
    WRITE(*,*) ' 3D not currently available with the global implicit (GIMRT) option'
    WRITE(*,*) ' Hit "RETURN" to proceed with the OS3D option'
    READ(*,*)
    OS3D = .TRUE.
  END IF
  IF (OS3D) THEN
    GIMRT = .FALSE.
    petscon = .FALSE.
  END IF
END IF

CALL REALLOCATE(ncomp,nspec,nrct,nkin,ngas,nsurf,nexchange,ikin,nexch_sec,nsurf_sec)
! biomass
call read_CatabolicPath(ncomp,nkin,ikin,data3)
! biomass end


IF (nradmax > 0) THEN
  ALLOCATE(mumin_decay(ndim1,ndim2,ndim3,nx,ny,nz))
  DO jz = 1,nz
    DO jy = 1,ny
      DO jx = 1,nx
        mumin_decay(:,:,:,jx,jy,jz) = mumin(:,:,:)
      END DO
    END DO
  END DO
END IF

!   *****************  GLOBAL ARRAYS  ***********************
!    Allocate global arrays, mostly over the spatial domain
CALL GlobalArrayAllocation(ncomp,nspec,nkin,nrct,ngas,npot,nexchange,nexch_sec,nsurf,nsurf_sec,ikin,nx,ny,nz)

qx = 0.0d0
qy = 0.0d0
qz = 0.0d0

IF (ALLOCATED(us)) THEN
  DEALLOCATE(us)
  ALLOCATE(us(nx+1,ny,nz))
ELSE
  ALLOCATE(us(nx+1,ny,nz))
END IF

IF (ALLOCATED(vs)) THEN
  DEALLOCATE(vs)
  ALLOCATE(vs(nx+1,ny,nz))
ELSE
  ALLOCATE(vs(nx+1,ny,nz))
END IF
dspx = 0.0d0
dspy = 0.0d0
dspz = 0.0d0
qxgas = 0.0d0
qygas = 0.0d0
qzgas = 0.0d0
netflowX = 0.0d0
netDiffuseX = 0.0d0
netflowY = 0.0d0
netDiffuseY = 0.0d0
satliq = FixSaturation
satliqold = FixSaturation
dstar = 0.0d0
por = 1.0d0
porin = 1.0d0
dxy = 1.0d0
exchangesites = 0
volfx = 0.0d0
VolumeLastTimeStep = 1.0E-10
dppt = 0.0d0
area = 0.0d0
xgram = 1.0d0

s = 0.0d0
sn = 0.0d0
si = 1.0d0
silog = 0.0d0
actenergy = 0.0d0
pre_rmin = 0.0d0
rmin = 0.0d0
jac_rmin = 0.0d0
d_sp = 0.0d0
pre_raq = 0.0d0
raq_tot = 0.0d0
rdkin = 0.0d0
raq = 0.0d0

!  These are deallocated at the end of START98
ALLOCATE(ndist(nxyz))
ALLOCATE(jxxlo(nxyz))
ALLOCATE(jxxhi(nxyz))
ALLOCATE(jyylo(nxyz))
ALLOCATE(jyyhi(nxyz))
ALLOCATE(jzzlo(nxyz))
ALLOCATE(jzzhi(nxyz))
ALLOCATE(jjfix(nxyz))
jxxlo = 1
jxxhi = 1
jyylo = 1
jyyhi = 1
jzzhi = 1
jzzlo = 1
jjfix = 0
t = tinit

! *****************************************************************

! skip what follows if alquimia is defined
#ifndef ALQUIMIA

!    ***************INTERNAL HETEROGENEITIES********************
section = 'initial_conditions'
CALL readblock(nin,nout,section,found,ncount)
IF (found) THEN
  CONTINUE
ELSE
  WRITE(*,*)
  WRITE(*,*) ' No initial conditions found'
  WRITE(*,*) ' --->  No defaults available: Aborting run'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
  
  CALL read_het(nout,nchem,nhet,nx,ny,nz)
  
  IF (ContactPressureLogical .and. PseudomorphicLogical) THEN
    
    IF (ALLOCATED(stress)) THEN
      DEALLOCATE(stress)
    END IF
    ALLOCATE(stress(nx,ny,nz))
    stress = 0.00
    
  END IF
  
  IF (ContactPressureLogical .and. SerpentineFracture) THEN
    
     write(*,*) ' This was supposed to be Utah Forge'
     read(*,*)
     stop
     
  END IF

  IF (ReadInitialConditions .and. InitialConditionsFile /= ' ') THEN
    
    ALLOCATE(work3(nx,ny,nz))
    INQUIRE(FILE=InitialConditionsFile,EXIST=ext)
    IF (.NOT. ext) THEN
      CALL stringlen(InitialConditionsFile,ls)
      WRITE(*,*)
      WRITE(*,*) ' InitialConditionsFile not found: ', InitialConditionsFile(1:ls)
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF

    OPEN(UNIT=52,FILE=InitialConditionsFile,STATUS='OLD',ERR=6001)
    FileTemp = InitialConditionsFile
    CALL stringlen(FileTemp,FileNameLength)   
    
    IF (MeterScaleFracture_Veins) THEN
    
      jz = 1  
      nhet = 0
      DO jy = 1,ny
        DO jx= 1,nx  
          
          nhet = nhet + 1    
          READ(52,*,END=1020) xdum,ydum, work3(jx,jy,jz)
  !!!                           x    y       mt
          jinit(jx,jy,jz) = DNINT(work3(jx,jy,jz)) + 1
          activecell(jx,jy,jz) = 1
    
        END DO
      END DO
      CLOSE(UNIT=52)
    
    END IF
    
    IF (nmmLogical .AND. ContactPressureLogical) THEN
     
      jz = 1
      DO jy = 1,ny
        DO jx= 1,nx
          
          nhet = nhet + 1  
          READ(52,*,END=1020) xdum,ydum,zdum,work3(jx,jy,jz),xdum,xdum,xdum,xdum,xdum,sig1,sig3
!!!                           x      y   bn         mt        sx   sy   txy  dx   dy  sig1 sig3    sigmean
          read(52,*) xdum
          SigMean = (Sig1 + Sig3)/2.00
          IF (DABS(SigMean) > 350.0*1000000.d0) THEN
            SigMean = SIGN(350.0*1000000.d0,SigMean)
          END IF
          stress(jx,jy,jz) = SigMean
          
          if (work3(jx,jy,jz) == 0.0) THEN
            jinit(jx,jy,jz) = 1
          else if (work3(jx,jy,jz) == 1.0) then
            jinit(jx,jy,jz) = 1
          else
            jinit(jx,jy,jz) = 2
          end if
          
          activecell(jx,jy,jz) = 1
        END DO
      END DO
      CLOSE(UNIT=52)  
    
    END IF                               !!! Ordinary InitialConditionsFile (no stress, no NMM), 
    
END IF

IF (nhet == 0) THEN
  
    WRITE(*,*)
    WRITE(*,*) ' No heterogeneities found'
    WRITE(*,*) ' --->  No defaults available: Aborting run'
    WRITE(*,*)
    READ(*,*)
  STOP
  
END IF

!!!  IF heterogeneity is specified in input file, but .NOT. ReadInitialConditions (from file), then
IF (nhet > 0 .and. .not. ReadInitialConditions) THEN
  
  DO l = 1,nhet
    IF (jxxhi(l) > nx) THEN
      WRITE(*,*)
      WRITE(*,*) 'You have specified a corner at JX > NX'
      READ(*,*)
      STOP
    END IF
    IF (jyyhi(l) > ny) THEN
      write(*,*) ' Ny = ', ny
      write(*,*) ' jyyhi = ',jyyhi(l)
      WRITE(*,*)
      WRITE(*,*) 'You have specified a corner at JY > NY'
      READ(*,*)
      STOP
    END IF
    IF (jzzhi(l) > nz) THEN
      WRITE(*,*)
      WRITE(*,*) 'You have specified a corner at JZ > NZ'
      READ(*,*)
      STOP
    END IF
  END DO

!  Save geochemical condition numbers in JINIT pointer array

  jinit = 0
  activecell = 1

  DO l = 1,nhet
    ll = l + 1
    DO jz = jzzlo(l),jzzhi(l)
      DO jy = jyylo(l),jyyhi(l)
        DO jx = jxxlo(l),jxxhi(l)
          jinit(jx,jy,jz) = ndist(l)
          IF (jjfix(l) == 1) THEN
            activecell(jx,jy,jz) = 0
          ELSE
            activecell(jx,jy,jz) = 1
          END IF
        END DO
      END DO
    END DO
  END DO

ELSE
  
  IF (ReadInitialConditions) THEN
    WRITE(*,*)
    WRITE(*,*) ' Initial conditions read from file'
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' Initial conditions must be specified'
    WRITE(*,*) ' No DEFAULT condition assumed'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  
END IF

5005 FORMAT(' No initial condition specified at grid cell: ',i4,1x,i4,1x,i4)

!!! Check for missing initial conditions
DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx
      IF (jinit(jx,jy,jz) == 0) THEN
        WRITE(*,*)
        WRITE(*,5005) jx,jy,jz
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF
    END DO
  END DO
END DO

IF (jtemp == 2) THEN            !!! Supposed to be reading temperature from a file, but checking that file exists

  INQUIRE(FILE=TFile,EXIST=ext)

  IF (.NOT. ext) THEN
    CALL stringlen(TFile,ls)
    WRITE(*,*)
    WRITE(*,*) ' Temperature file for read not found: ', TFile(1:ls)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  OPEN(UNIT=52,FILE=TFile,STATUS='OLD',ERR=6002)
  FileTemp = TFile
  CALL stringlen(FileTemp,FileNameLength)
  IF (TemperatureFileFormat == 'ContinuousRead') THEN
    READ(52,*,END=1020) (((t(jx,jy,jz),jx=1,nx),jy=1,ny),jz=1,nz)
  ELSE IF (TemperatureFileFormat == 'SingleColumn') THEN
    DO jz = 1,nz
      DO jy = 1,ny
        DO jx= 1,nx
          READ(52,*,END=1020) t(jx,jy,jz)
        END DO
      END DO
    END DO
  ELSE IF (TemperatureFileFormat == 'FullForm') THEN
    IF (ny > 1 .AND. nz > 1) THEN
      DO jz = 1,nz
        DO jy = 1,ny
          DO jx= 1,nx
            READ(52,*,END=1020) xdum,ydum,zdum,t(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (ny > 1 .AND. nz == 1) THEN
      jz = 1
      jy = 1
      DO jy = 1,ny
        DO jx= 1,nx
          READ(52,*,END=1020) xdum,ydum,t(jx,jy,jz)
        END DO
      END DO
    ELSE
      jz = 1
      jy = 1
      DO jx= 1,nx
        READ(52,*,END=1020) xdum,t(jx,jy,jz)
      END DO
    END IF
  ELSE IF (TemperatureFileFormat == 'Unformatted') THEN
    READ(52,END=1020) t
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' Temperature file format not recognized'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  CLOSE(UNIT=52)

ELSE IF (jtemp == 1) THEN                         !! Temperature gradient in X direction specified
  
  WRITE(*,*)
  WRITE(*,*) '  A temperature gradient has been specified'
  WRITE(*,*) '  Gradient operating ONLY in X direction'
  WRITE(*,*)
  IF (tgrad == 0.0) THEN
    WRITE(*,*)
    WRITE(*,*) 'You have specified a non-isothermal run '
    WRITE(*,*) 'without a non-zero temperature gradient'
    WRITE(*,*)
    READ(*,*)
    STOP
    
  END IF

  DO jz = 1,nz
    DO jy = 1,ny
      DO jx = 1,nx      !!! Right now, temperature gradient only in X direction
          t(jx,jy,jz) = tinit + tgrad*x(jx)
      END DO
    END DO
  END DO

! ************************************
! Edit by Lucien Stolze, June 2023
! Temperature time series
ELSE IF (jtemp == 3) THEN !! Temperature time series allocated to specific regions
  WRITE(*,*) ' Temperature option 3 disabled for the moment'

! ************************************
! Finish edit by Lucien Stolze, June 2023

ELSE IF (jtemp == 0) THEN
  
  t = tinit
  
ELSE                  !!! Write temperature based on the CONDITION blocks
  
  DO jz = 1,nz
    DO jy = 1,ny
      DO jx = 1,nx
        t(jx,jy,jz) = tempcond(jinit(jx,jy,jz))
      END DO
    END DO
  END DO

END IF

DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx
      CALL density(jx,jy,jz)
    END DO
  END DO
END DO

roOld = ro

889   FORMAT(1X,f10.4,1X,f10.2)
WRITE(*,*)
WRITE(*,*) ' Number of heterogeneities = ', nhet
WRITE(*,*)

WRITE(iunit2,*)
WRITE(iunit2,*) 'Number of heterogeneities = ', nhet
WRITE(iunit2,*)

!  ******************* INITIALIZATION OF SPATIAL DOMAIN ***************************
sexch = 0.0
fexch = 0.0

IF (SaturationFile /= ' ') THEN
INQUIRE(FILE=SaturationFile,EXIST=ext)
IF (.NOT. ext) THEN
  CALL stringlen(SaturationFile,ls)
  WRITE(*,*)
  WRITE(*,*) ' Liquid saturation file not found: ', SaturationFile(1:ls)
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
OPEN(UNIT=52,FILE=SaturationFile,STATUS='OLD',ERR=6002)
FileTemp = SaturationFile
CALL stringlen(FileTemp,FileNameLength)
IF (SaturationFileFormat == 'ContinuousRead') THEN
  READ(52,*,END=1020) (((satliq(jx,jy,jz),jx=1,nx),jy=1,ny),jz=1,nz)
ELSE IF (SaturationFileFormat == 'SingleColumn') THEN
  DO jz = 1,nz
    DO jy = 1,ny
      DO jx= 1,nx
        READ(52,*,END=1020) satliq(jx,jy,jz)
      END DO
    END DO
  END DO
ELSE IF (SaturationFileFormat == 'FullForm') THEN
  IF (ny > 1 .AND. nz > 1) THEN
    DO jz = 1,nz
      DO jy = 1,ny
        DO jx= 1,nx
          READ(52,*,END=1020) xdum,ydum,zdum,satliq(jx,jy,jz)
        END DO
      END DO
    END DO
  ELSE IF (ny > 1 .AND. nz == 1) THEN
    jz = 1
    jy = 1
    DO jy = 1,ny
      DO jx= 1,nx
        READ(52,*,END=1020) xdum,ydum,satliq(jx,jy,jz)
      END DO
    END DO
  ELSE
    jz = 1
    jy = 1
    DO jx= 1,nx
      READ(52,*,END=1020) xdum,satliq(jx,jy,jz)
    END DO
  END IF
ELSE IF (SaturationFileFormat == 'Unformatted') THEN
  READ(52,END=1020) satliq
ELSE
  WRITE(*,*)
  WRITE(*,*) ' Saturation file format not recognized'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
satliqold = satliq
MinSaturation = MINVAL(satliq(1:nx,1:ny,1:nz))
IF (MinSaturation < 1.0) THEN
  isaturate = 1
  WRITE(*,*)
  WRITE(*,*) ' Running as an unsaturated problem'
  WRITE(*,*)
END IF
CLOSE(UNIT=52)
END IF
satliq(0,1,1) = satliq(1,1,1)

IF (jpor /= 0 .AND. PorosityFile /= ' ') THEN
  ALLOCATE(work3(nx,ny,nz))
  INQUIRE(FILE=PorosityFile,EXIST=ext)
  IF (.NOT. ext) THEN
    CALL stringlen(PorosityFile,ls)
    WRITE(*,*)
    WRITE(*,*) ' Porosity file not found: ', PorosityFile(1:ls)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  OPEN(UNIT=52,FILE=PorosityFile,STATUS='OLD',ERR=6001)
  FileTemp = PorosityFile
  CALL stringlen(FileTemp,FileNameLength)
  IF (PorosityFileFormat == 'ContinuousRead') THEN
    READ(52,*,END=1020) (((work3(jx,jy,jz),jx=1,nx),jy=1,ny),jz=1,nz)
  ELSE IF (PorosityFileFormat == 'SingleColumn') THEN
    DO jz = 1,nz
      DO jy = 1,ny
        DO jx= 1,nx
          READ(52,*,END=1020) work3(jx,jy,jz)
        END DO
      END DO
    END DO
  ELSE IF (PorosityFileFormat == 'FullForm') THEN
    IF (ny > 1 .AND. nz > 1) THEN
      DO jz = 1,nz
        DO jy = 1,ny
          DO jx= 1,nx
            READ(52,*,END=1020) xdum,ydum,zdum,work3(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (ny > 1 .AND. nz == 1) THEN
      jz = 1
      DO jy = 1,ny
        DO jx= 1,nx
          READ(52,*,END=1020) xdum,ydum,work3(jx,jy,jz)
        END DO
      END DO
    ELSE
      jz = 1
      jy = 1
      DO jx= 1,nx
        READ(52,*,END=1020) xdum,work3(jx,jy,jz)
      END DO
    END IF
  ELSE IF (PorosityFileFormat == 'Unformatted') THEN
    READ(52,END=1020) work3
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' Porosity file format not recognized'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  CLOSE(UNIT=52)
END IF

! Initialize the grid SSA before reading any mineral distribution files.
! The condition-based values provide defaults, including at zero mineral volume.
IF (ALLOCATED(specificByGrid)) DEALLOCATE(specificByGrid)
ALLOCATE(specificByGrid(nrct,0:nx+1,0:ny+1,0:nz+1))
ALLOCATE(mineralFromFile(nrct))
mineralFromFile = .FALSE.

!!! The following distributes variables within internal domain (1-nx,1-ny,1-nz)
DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx
      j = (jz-1)*nx*ny + (jy-1)*nx + jx
      
      DO ik = 1,ncomp+nspec
        sp10(ik,jx,jy,jz) = spcond10(ik,jinit(jx,jy,jz))
        sp(ik,jx,jy,jz) = spcond(ik,jinit(jx,jy,jz))
      END DO
      DO i = 1,ncomp
        s(i,jx,jy,jz) = scond(i,jinit(jx,jy,jz))
        sn(i,jx,jy,jz) = scond(i,jinit(jx,jy,jz))
      END DO

      DO kk = 1,ngas
        spgas10(kk,jx,jy,jz) = spcondgas10(kk,jinit(jx,jy,jz))
        spgas(kk,jx,jy,jz) = spcondgas(kk,jinit(jx,jy,jz))
      END DO

      sum = 0.0
      DO k = 1,nrct
        volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
        VolumeLastTimeStep(k,jx,jy,jz) = volfx(k,jx,jy,jz)
        area(k,jx,jy,jz) = areain(k,jinit(jx,jy,jz))
        specificByGrid(k,jx,jy,jz) = specific(k,jinit(jx,jy,jz))
        sum = sum + volfx(k,jx,jy,jz)
      END DO

      IF (Duan .OR. Duan2006) THEN
  !!      Save Residual Volume for CO2 fugacity calculation
        vrSave(jx,jy,jz) = vrInitial(jinit(jx,jy,jz))
      END IF

      IF (constantpor /= 0.0) THEN
         porin(jx,jy,jz) = constantpor
         por(jx,jy,jz) = constantpor
         porOld(jx,jy,jz) = por(jx,jy,jz)
      END IF

      IF (jpor == 2 .OR. jpor == 3) THEN                  !! Read porosity from file
        porin(jx,jy,jz) = work3(jx,jy,jz)
        por(jx,jy,jz) = porin(jx,jy,jz)
      ELSE
        porin(jx,jy,jz) = porcond(jinit(jx,jy,jz))
      END IF

  !! Porosity calculated from aperture crashes in Hang version

      IF (SaturationFile == ' ') THEN
        satliq(jx,jy,jz) = SaturationCond(jinit(jx,jy,jz))
        satliqold(jx,jy,jz) = satliq(jx,jy,jz)
      END IF

      IF (jpor == 3) THEN    ! Renormalize volume fractions for case of porosity read from file and porosity update

        ScaleMineralVolumes = ( (1.0d0-porin(jx,jy,jz)) / (1.0d0-porcond(jinit(jx,jy,jz))) )
  !!!        ScaleMineralVolumes = porcond(jinit(jx,jy,jz))/porin(jx,jy,jz)

        SumMineralVolume = 0.0d0
        DO k = 1,nrct
  !!!            volin(k,jinit(jx,jy,jz)) = volin(k,jinit(jx,jy,jz)) * ScaleMineralVolumes
  !!!            volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
            volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz)) * ScaleMineralVolumes
            SumMineralVolume = SumMineralVolume + volfx(k,jx,jy,jz)
            VolumeLastTimeStep(k,jx,jy,jz) = volfx(k,jx,jy,jz)
            area(k,jx,jy,jz) = areain(k,jinit(jx,jy,jz))
        END DO
        porin(jx,jy,jz) = 1.0d0-SumMineralVolume

      END IF

      porOld(jx,jy,jz) = por(jx,jy,jz)
      IF (por(jx,jy,jz) <= 0.0) THEN
        WRITE(*,*)
        WRITE(*,*) '  You have specified a porosity < 0'
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF

      CALL density(jx,jy,jz)

  !  Change the site concentrations to sites per bulk volume porous medium

      IF (DensityModule /= 'temperature') THEN
  !       Calculate the correction for the mass fraction of water:  kg_solution/kg_water
        MeanSaltConcentration = 0.001d0*(wtaq(MeanSalt(1))*s(MeanSalt(1),jx,jy,jz) +   &
            wtaq(MeanSalt(2))*s(MeanSalt(2),jx,jy,jz))
        MassFraction = 1.0d0/(1.0d0 + MeanSaltConcentration)
      ELSE
        MassFraction = 1.0d0
      END IF

      convert = ro(jx,jy,jz)*porcond(jinit(jx,jy,jz))*SaturationCond(jinit(jx,jy,jz))*MassFraction

      DO ix = 1,nexchange
        exchangesites(ix,jx,jy,jz) = convert*totexch(ix,jinit(jx,jy,jz)) ! Now in equivalents/m3 por. med.
      END DO

      do ix = 1,nexchange
        spex(ix,jx,jy,jz) = spcondex(ix,jinit(jx,jy,jz))
        spex10(ix,jx,jy,jz) = convert*spcondex10(ix,jinit(jx,jy,jz))  ! Now in eq/m3 por. med.
      end do
      DO ix = 1,nexch_sec
        spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,jinit(jx,jy,jz))  ! Now in eq/m3 por. med.
      END DO

      DO is = 1,nsurf+nsurf_sec
        spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,jinit(jx,jy,jz))
      END DO
      DO is = 1,nsurf
        spsurf(is,jx,jy,jz) = LOG(convert*spcondsurf10(is,jinit(jx,jy,jz)))
      END DO
    
    END DO
  END DO
END DO

IF (ALLOCATED(sion)) THEN
  DEALLOCATE(sion)
  ALLOCATE(sion(nx,ny,nz))
ELSE
  ALLOCATE(sion(nx,ny,nz))
END IF

DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx
      sion(jx,jy,jz) = sionInit(jinit(jx,jy,jz))
    END DO
  END DO
END DO


! Read mineral volume fractions and surface areas from external files.
! All parsing, file handling, and SSA-to-BSA conversion are in read_mineralfile.
IF (ReadMineralFile) THEN
  CALL read_mineralfile(nout,nx,ny,nz,nrct,mineralFromFile)
END IF

IF (ALLOCATED(work3)) then
  DEALLOCATE(work3)
END IF

! Fill in ghost cells

text = 'Porosity'
lowX = LBOUND(por,1)
lowY = LBOUND(por,2)
lowZ = LBOUND(por,3)
highX = UBOUND(por,1)
highY = UBOUND(por,2)
highZ = UBOUND(por,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,por,TEXT)

text = 'Old Porosity'
lowX = LBOUND(porin,1)
lowY = LBOUND(porin,2)
lowZ = LBOUND(porin,3)
highX = UBOUND(porin,1)
highY = UBOUND(porin,2)
highZ = UBOUND(porin,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,porin,TEXT)

text = 'Density'
lowX = LBOUND(ro,1)
lowY = LBOUND(ro,2)
lowZ = LBOUND(ro,3)
highX = UBOUND(ro,1)
highY = UBOUND(ro,2)
highZ = UBOUND(ro,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,ro,TEXT)

text = 'Old Density'
lowX = LBOUND(roold,1)
lowY = LBOUND(roold,2)
lowZ = LBOUND(roold,3)
highX = UBOUND(roold,1)
highY = UBOUND(roold,2)
highZ = UBOUND(roold,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,roold,TEXT)

text = 'Saturation'
lowX = LBOUND(satliq,1)
lowY = LBOUND(satliq,2)
lowZ = LBOUND(satliq,3)
highX = UBOUND(satliq,1)
highY = UBOUND(satliq,2)
highZ = UBOUND(satliq,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,satliq,TEXT)

text = 'Old Saturation'
lowX = LBOUND(satliqold,1)
lowY = LBOUND(satliqold,2)
lowZ = LBOUND(satliqold,3)
highX = UBOUND(satliqold,1)
highY = UBOUND(satliqold,2)
highZ = UBOUND(satliqold,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,satliqold,TEXT)

text = 'Gas Density'
lowX = LBOUND(rogas,1)
lowY = LBOUND(rogas,2)
lowZ = LBOUND(rogas,3)
highX = UBOUND(rogas,1)
highY = UBOUND(rogas,2)
highZ = UBOUND(rogas,3)
call GhostCells(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,rogas,TEXT)

spold = sp
spexold = spex
spsurfold = spsurf
spnO2(1:nx,1:ny,1:nz) = sp(ikmast,1:nx,1:ny,1:nz)
spnnO2(1:nx,1:ny,1:nz) = sp(ikmast,1:nx,1:ny,1:nz)

!!!    ***************BOUNDARY CONDITIONS********************

section = 'boundary_conditions'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN
  WRITE(*,*) ' Boundary condition block found'
ELSE
  WRITE(*,*)
  WRITE(*,*) ' No boundary conditions found'
  WRITE(*,*)
END IF

IF (ALLOCATED(JcByGrid)) THEN
  DEALLOCATE(JcByGrid)
END IF
ALLOCATE(JcByGrid(0:nx+1,0:ny+1,0:nz+1))
JcByGrid = 0

CALL read_BoundaryConditionByZone(nout,nx,ny,nz,nBoundaryConditionZone)

IF (nBoundaryConditionZone > 0) THEN

  !!  Initialize concentration at boundaries from various zones

  DO l = 1,nBoundaryConditionZone

    DO jz = jzzBC_lo(l),jzzBC_hi(l)
      DO jy = jyyBC_lo(l),jyyBC_hi(l)
        DO jx = jxxBC_lo(l),jxxBC_hi(l)

          ConditionName = BoundaryConditionName(l)
          ConditionNameFound = .FALSE.
          ConditionNumber = 0

          DO nco = 1,nchem
            IF (ConditionName == CondLabel(nco)) THEN
              ConditionNameFound = .TRUE.
              ConditionNumber = nco
            END IF
            IF (ConditionNameFound) THEN
              EXIT
            END IF
          END DO

          IF (.NOT. ConditionNameFound) THEN
            WRITE(*,*)
            WRITE(*,*) ' Condition block not found for boundary input read'
            WRITE(*,*) ' Looking for:  ', ConditionName
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF

          jinit(jx,jy,jz) = ConditionNumber
          JcByGrid(jx,jy,jz) = JcByBoundaryZone(l)

        END DO
      END DO
    END DO

  END DO

  DEALLOCATE (JcByBoundaryZone)

  jx = 0                               !! JX = 0 ghost cell
  DO jz = 1,nz
    DO jy = 1,ny

      ConditionNumber = jinit(jx,jy,jz)

      IF (ConditionNumber == 0) THEN
        WRITE(*,*)
        WRITE(*,*) ' Portion of JX = 0 boundary is not initialized'
        WRITE(*,*) ' Missing initialization at jy = ',jy
        WRITE(*,*) ' Missing initialization at jz = ',jz
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF

      DO ik = 1,ncomp+nspec
        sp10(ik,jx,jy,jz)    = spcond10(ik,ConditionNumber)
        sp(ik,jx,jy,jz)      = spcond(ik,ConditionNumber)
      END DO
      DO i = 1,ncomp
        s(i,jx,jy,jz)        = scond(i,ConditionNumber)
      END DO
      DO kk = 1,ngas
        spgas10(kk,jx,jy,jz) = spcondgas10(kk,ConditionNumber)
        spgas(kk,jx,jy,jz)   = spcondgas(kk,ConditionNumber)
      END DO
      do ix = 1,nexchange
        spex(ix,jx,jy,jz)    = spcondex(ix,ConditionNumber)
      end do
      DO ix = 1,nexchange+nexch_sec
        spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,ConditionNumber)  ! Now in eq/m3 por. med.
      END DO
      DO is = 1,nsurf
        spsurf(is,jx,jy,jz)   = LOG(convert*spcondsurf10(is,ConditionNumber))
        IF (iedl(is) == 0) THEN
          LogPotential(is,jx,jy,jz) = LogPotentialInit(is,ConditionNumber)
        END IF
      END DO
      DO is = 1,nsurf+nsurf_sec
        spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,ConditionNumber)
      END DO
      t(jx,jy,jz) = tempcond(ConditionNumber)
      por(jx,jy,jz) = porcond(ConditionNumber)

    END DO
  END DO

  jx = nx+1                   !! JX = nx+1 ghost cell
  DO jz = 1,nz
    DO jy = 1,ny

      ConditionNumber = jinit(jx,jy,jz)

      IF (ConditionNumber == 0) THEN
        WRITE(*,*)
        WRITE(*,*) ' Portion of JX = nx+1 boundary is not initialized'
        WRITE(*,*) ' Missing initialization at jy = ',jy
        WRITE(*,*) ' Missing initialization at jz = ',jz
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF

      DO ik = 1,ncomp+nspec
        sp10(ik,jx,jy,jz)    = spcond10(ik,ConditionNumber)
        sp(ik,jx,jy,jz)      = spcond(ik,ConditionNumber)
      END DO
      DO i = 1,ncomp
        s(i,jx,jy,jz)        = scond(i,ConditionNumber)
      END DO
      DO kk = 1,ngas
        spgas10(kk,jx,jy,jz) = spcondgas10(kk,ConditionNumber)
        spgas(kk,jx,jy,jz)   = spcondgas(kk,ConditionNumber)
      END DO
      do ix = 1,nexchange
        spex(ix,jx,jy,jz)    = spcondex(ix,ConditionNumber)
      end do
      DO ix = 1,nexchange+nexch_sec
        spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,ConditionNumber)  ! Now in eq/m3 por. med.
      END DO
      DO is = 1,nsurf
        spsurf(is,jx,jy,jz)   = LOG(convert*spcondsurf10(is,ConditionNumber))
        IF (iedl(is) == 0) THEN
          LogPotential(is,jx,jy,jz) = LogPotentialInit(is,ConditionNumber)
        END IF
      END DO
      DO is = 1,nsurf+nsurf_sec
        spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,ConditionNumber)
      END DO
      t(jx,jy,jz) = tempcond(ConditionNumber)
      por(jx,jy,jz) = porcond(ConditionNumber)

    END DO
  END DO

  IF (ny > 1) THEN

    jy = 0                            !! JY = 0 ghost cell
    DO jz = 1,nz
      DO jx = 1,nx

        ConditionNumber = jinit(jx,jy,jz)

        IF (ConditionNumber == 0) THEN
          WRITE(*,*)
          WRITE(*,*) ' Portion of JY = 0 boundary is not initialized'
          WRITE(*,*) ' Missing initialization at jx = ',jx
          WRITE(*,*) ' Missing initialization at jz = ',jz
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF

        DO ik = 1,ncomp+nspec
          sp10(ik,jx,jy,jz)    = spcond10(ik,ConditionNumber)
          sp(ik,jx,jy,jz)      = spcond(ik,ConditionNumber)
        END DO
        DO i = 1,ncomp
          s(i,jx,jy,jz)        = scond(i,ConditionNumber)
        END DO
        DO kk = 1,ngas
          spgas10(kk,jx,jy,jz) = spcondgas10(kk,ConditionNumber)
          spgas(kk,jx,jy,jz)   = spcondgas(kk,ConditionNumber)
        END DO
        do ix = 1,nexchange
          spex(ix,jx,jy,jz)    = spcondex(ix,ConditionNumber)
        end do
        DO ix = 1,nexchange+nexch_sec
          spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,ConditionNumber)  ! Now in eq/m3 por. med.
        END DO
        DO is = 1,nsurf
          spsurf(is,jx,jy,jz)   = LOG(convert*spcondsurf10(is,ConditionNumber))
          IF (iedl(is) == 0) THEN
            LogPotential(is,jx,jy,jz) = LogPotentialInit(is,ConditionNumber)
          END IF
        END DO
        DO is = 1,nsurf+nsurf_sec
          spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,ConditionNumber)
        END DO
        t(jx,jy,jz) = tempcond(ConditionNumber)
        por(jx,jy,jz) = porcond(ConditionNumber)

      END DO
    END DO

    jy = ny+1                            !! JY = ny+1 ghost cell
    DO jz = 1,nz
      DO jx = 1,nx

        ConditionNumber = jinit(jx,jy,jz)

        IF (ConditionNumber == 0) THEN
          WRITE(*,*)
          WRITE(*,*) ' Portion of JY = ny+1 boundary is not initialized'
          WRITE(*,*) ' Missing initialization at jx = ',jx
          WRITE(*,*) ' Missing initialization at jz = ',jz
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF

        DO ik = 1,ncomp+nspec
          sp10(ik,jx,jy,jz)    = spcond10(ik,ConditionNumber)
          sp(ik,jx,jy,jz)      = spcond(ik,ConditionNumber)
        END DO
        DO i = 1,ncomp
          s(i,jx,jy,jz)        = scond(i,ConditionNumber)
        END DO
        DO kk = 1,ngas
          spgas10(kk,jx,jy,jz) = spcondgas10(kk,ConditionNumber)
          spgas(kk,jx,jy,jz)   = spcondgas(kk,ConditionNumber)
        END DO
        do ix = 1,nexchange
          spex(ix,jx,jy,jz)    = spcondex(ix,ConditionNumber)
        end do
        DO ix = 1,nexchange+nexch_sec
          spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,ConditionNumber)  ! Now in eq/m3 por. med.
        END DO
        DO is = 1,nsurf
          spsurf(is,jx,jy,jz)   = LOG(convert*spcondsurf10(is,ConditionNumber))
          IF (iedl(is) == 0) THEN
            LogPotential(is,jx,jy,jz) = LogPotentialInit(is,ConditionNumber)
          END IF
        END DO
        DO is = 1,nsurf+nsurf_sec
          spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,ConditionNumber)
        END DO
        t(jx,jy,jz) = tempcond(ConditionNumber)
        por(jx,jy,jz) = porcond(ConditionNumber)

      END DO
    END DO

  END IF   !!  End of NY block

  IF (nz > 1) THEN

    jz = 0                                 !! JX = 0 ghost cell
    DO jy = 1,ny
      DO jx = 1,nx

        ConditionNumber = jinit(jx,jy,jz)

        IF (ConditionNumber == 0) THEN
          WRITE(*,*)
          WRITE(*,*) ' Portion of JZ = 0 boundary is not initialized'
          WRITE(*,*) ' Missing initialization at jx = ',jx
          WRITE(*,*) ' Missing initialization at jy = ',jy
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF

        DO ik = 1,ncomp+nspec
          sp10(ik,jx,jy,jz)    = spcond10(ik,ConditionNumber)
          sp(ik,jx,jy,jz)      = spcond(ik,ConditionNumber)
        END DO
        DO i = 1,ncomp
          s(i,jx,jy,jz)        = scond(i,ConditionNumber)
        END DO
        DO kk = 1,ngas
          spgas10(kk,jx,jy,jz) = spcondgas10(kk,ConditionNumber)
          spgas(kk,jx,jy,jz)   = spcondgas(kk,ConditionNumber)
        END DO
        do ix = 1,nexchange
          spex(ix,jx,jy,jz)    = spcondex(ix,ConditionNumber)
        end do
        DO ix = 1,nexchange+nexch_sec
          spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,ConditionNumber)  ! Now in eq/m3 por. med.
        END DO
        DO is = 1,nsurf
          spsurf(is,jx,jy,jz)   = LOG(convert*spcondsurf10(is,ConditionNumber))
          IF (iedl(is) == 0) THEN
            LogPotential(is,jx,jy,jz) = LogPotentialInit(is,ConditionNumber)
          END IF
        END DO
        DO is = 1,nsurf+nsurf_sec
          spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,ConditionNumber)
        END DO
        t(jx,jy,jz) = tempcond(ConditionNumber)
        por(jx,jy,jz) = porcond(ConditionNumber)

      END DO
    END DO

    jz = nz+1                          !! JZ = nz+1 ghost cell
    DO jy = 1,ny
      DO jx = 1,nx

        ConditionNumber = jinit(jx,jy,jz)

        IF (ConditionNumber == 0) THEN
          WRITE(*,*)
          WRITE(*,*) ' Portion of JZ = nz+1 boundary is not initialized'
          WRITE(*,*) ' Missing initialization at jx = ',jx
          WRITE(*,*) ' Missing initialization at jy = ',jy
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF

        DO ik = 1,ncomp+nspec
          sp10(ik,jx,jy,jz)    = spcond10(ik,ConditionNumber)
          sp(ik,jx,jy,jz)      = spcond(ik,ConditionNumber)
        END DO
        DO i = 1,ncomp
          s(i,jx,jy,jz)        = scond(i,ConditionNumber)
        END DO
        DO kk = 1,ngas
          spgas10(kk,jx,jy,jz) = spcondgas10(kk,ConditionNumber)
          spgas(kk,jx,jy,jz)   = spcondgas(kk,ConditionNumber)
        END DO
        do ix = 1,nexchange
          spex(ix,jx,jy,jz)    = spcondex(ix,ConditionNumber)
        end do
        DO ix = 1,nexchange+nexch_sec
          spex10(ix+nexchange,jx,jy,jz) = convert*spcondex10(ix+nexchange,ConditionNumber)  ! Now in eq/m3 por. med.
        END DO
        DO is = 1,nsurf
          spsurf(is,jx,jy,jz)   = LOG(convert*spcondsurf10(is,ConditionNumber))
          IF (iedl(is) == 0) THEN
            LogPotential(is,jx,jy,jz) = LogPotentialInit(is,ConditionNumber)
          END IF
        END DO
        DO is = 1,nsurf+nsurf_sec
          spsurf10(is,jx,jy,jz) = convert*spcondsurf10(is,ConditionNumber)
        END DO
        t(jx,jy,jz) = tempcond(ConditionNumber)
        por(jx,jy,jz) = porcond(ConditionNumber)

      END DO
    END DO

  END IF    !! End of NZ block

ELSE   !! Conventional treatment of boundaries as corresponding to an entire boundary face

  DO i = 1,6
    jc(i) = 2   ! Initialize (and make default) a flux boundary
  END DO

  IF (ALLOCATED(spb)) THEN
    DEALLOCATE(spb)
    ALLOCATE(spb(ncomp+nspec,6))
  ELSE
    ALLOCATE(spb(ncomp+nspec,6))
  END IF
  IF (ALLOCATED(spbgas)) THEN
    DEALLOCATE(spbgas)
    ALLOCATE(spbgas(ngas,6))
  ELSE
    ALLOCATE(spbgas(ngas,6))
  END IF
  IF (ALLOCATED(spexb)) THEN
    DEALLOCATE(spexb)
    ALLOCATE(spexb(nexchange+nexch_sec,6))
  ELSE
    ALLOCATE(spexb(nexchange+nexch_sec,6))
  END IF
  IF (ALLOCATED(spsurfb)) THEN
    DEALLOCATE(spsurfb)
    ALLOCATE(spsurfb(nsurf+nsurf_sec,6))
  ELSE
    ALLOCATE(spsurfb(nsurf+nsurf_sec,6))
  END IF

  spb = 0.0
  spbgas = 0.0
  spexb = 0.0
  spsurfb = 0.0

  CALL read_bound(nout,nchem,nx,ny,nz,ncomp,nspec,ngas,nkin,nexchange,nexch_sec,  &
     nsurf,nsurf_sec)
  !ENDIF

  IF (ALLOCATED(AqueousToBulkCond)) THEN
    DEALLOCATE(AqueousToBulkCond)
  END IF

  IF (ALLOCATED(sbnd)) THEN
    DEALLOCATE(sbnd)
    ALLOCATE(sbnd(ncomp,6))
  ELSE
    ALLOCATE(sbnd(ncomp,6))
  END IF
  IF (ALLOCATED(s_local)) THEN
    DEALLOCATE(s_local)
    ALLOCATE(s_local(ncomp))
  ELSE
    ALLOCATE(s_local(ncomp))
  END IF

  sbnd = 0.0
  s_local = 0.0

  DO nbnd = 1,6
    CALL bdcalc(ncomp,nspec,nbnd)
    DO i = 1,ncomp
      sbnd(i,nbnd) = s_local(i)
    END DO
  END DO

  !!!  Set the boundaries

  jx = 0
  DO jz = 1,nz
    DO jy = 1,ny
      DO i = 1,ncomp
        s(i,jx,jy,jz) = sbnd(i,1)
      END DO
    END DO
  END DO

  jx = nx+1
  DO jz = 1,nz
    DO jy = 1,ny
      DO i = 1,ncomp
        s(i,jx,jy,jz) = sbnd(i,2)
      END DO
    END DO
  END DO

  jy = 0
  DO jz = 1,nz
    DO jx = 1,nx
      DO i = 1,ncomp
        s(i,jx,jy,jz) = sbnd(i,3)
      END DO
    END DO
  END DO

  jy = ny+1
  DO jz = 1,nz
    DO jx = 1,nx
      DO i = 1,ncomp
        s(i,jx,jy,jz) = sbnd(i,4)
      END DO
    END DO
  END DO

END IF

!  ****************END OF BOUNDARY CONDITIONS*************

!     ***********OUTPUT SECTION***************************
section = 'output'
CALL readblock(nin,nout,section,found,ncount)

OutputTimeUnits = 'years'

IF (found) THEN
  
  WRITE(*,*) ' Output block found'
  WRITE(*,*)

  CALL units_timeOutput(nout,section,time_scale)

  nstop = 0
  parchar = 'spatial_profile'
  parchar2 = 'spatial_profile_at_time'
  parfind = ' '
  realmult= 0.0
  CALL read_snapshot(nout,lchar,parchar,parchar2,parfind,realmult,lenarray,section)

  IF (parfind == 'spatial_profile' .OR. parfind == 'spatial_profile_at_time') THEN
    CONTINUE
  ELSE
    parchar = 'read_snapshotfile'
    parfind = ' '
    CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,SnapshotFileFormat)
    IF (parfind == 'read_snapshotfile') THEN
    lenarray=0
    OPEN(UNIT=23,FILE=dumstring,STATUS='old')
    FileTemp = dumstring
    CALL stringlen(FileTemp,FileNameLength)
    do while (ierr == 0)
      lenarray = lenarray + 1
      READ(23,*,iostat=IERR) realmult_dum(lenarray) 
    enddo
    realmult=realmult_dum(1:lenarray-1)
    ENDIF
  ENDIF

  IF (parfind == ' ') THEN
    WRITE(*,*) ' Timestepping off--initialization only'
    nstop = 0
  ELSE
    IF (realmult(1) <= 0.0) THEN
      WRITE(*,*) ' Timestepping turned on, but no time provided'
      WRITE(*,*) ' Doing initialization only'
      nstop = 0
    ELSE
      IF (parfind == 'read_snapshotfile') THEN
      nstop = (lenarray-1)
      ELSE
      nstop = lenarray
      ENDIF

      IF (ALLOCATED(prtint)) THEN
        DEALLOCATE(prtint)
        ALLOCATE(prtint(nstop))
      ELSE
        ALLOCATE(prtint(nstop))
      END IF

      WRITE(*,*) ' Timestepping on--output files written'
      DO i = 1,nstop
        prtint(i) = realmult(i)
        WRITE(*,*) realmult(i)
      END DO
      WRITE(*,*)
    END IF
  END IF

  parchar2 = ''

  OutputTimeScale = 1.0d0/time_scale

  !  Convert units if necessary

  DO i = 1,nstop
    prtint(i) = prtint(i)*time_scale
  END DO

  !!  Beginning of minseries definition ********************

  !! This reads the file names and the location of the mineral time series curves
  minseries = 0
  CALL read_minseries(nout,minseries,nx,ny,nz)

  DO ll = 1,minseries

    IF (jxminseries(ll) > nx) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified a mineral series plot location > NX'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    IF (jyminseries(ll) > ny) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified a plot location > NY'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    IF (jzminseries(ll) > nz) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified a plot location > NZ'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END DO

  !!  End of minseries definition ********************

  !! This reads the file names and the location of the breakthrough curves
  nseries = 0
  CALL read_series(nout,nseries,nx,ny,nz)

  iplotall = 0

  !! This reads the species to be written to the breakthrough files

  parchar = 'time_series_print'
  parfind = ' '
  lenarray = 0
  nplot = 0

  CALL read_multstring(nout,lchar,parchar,parfind,stringarray,lenarray,section)
  IF (parfind == ' ') THEN    ! Assume default
    WRITE(*,*) ' Parfind is blank'
    WRITE(*,*)
    WRITE(*,*) ' Tracking all species at time series locations'
    WRITE(*,*)
    iplotall = 1
    nplot = ncomp
    DO ll = 1,nplot
      iplot(ll) = ll
    END DO
  ELSE
    IF (stringarray(1) == ' ') THEN
      WRITE(*,*) ' First string is blank'
      WRITE(*,*)
      WRITE(*,*) ' Tracking all species at time series locations'
      WRITE(*,*)
      iplotall = 1
      nplot = ncomp
      DO ll = 1,nplot
        iplot(ll) = ll
      END DO
    ELSE IF (stringarray(1) == 'all') THEN
      iplotall = 1
      WRITE(*,*)
      WRITE(*,*) ' Tracking all species at time series locations'
      WRITE(*,*)
      nplot = ncomp
      DO ll = 1,nplot
        iplot(ll) = ll
      END DO
    ELSE

  !  Check to see that strings match species names

      iplotph = 0
      nplot = lenarray
      DO ll = 1,nplot
        iplot(ll) = 0
        IF (stringarray(ll) == 'pH' .OR. stringarray(ll) == 'ph') THEN
          IF (ikph /= 0) THEN
            iplot(ll) = ikph
            iplotph = ll
          ELSE
            WRITE(*,*) '       ERROR '
            WRITE(*,*) ' pH not included in problem, but you are asking to write pH in'
            WRITE(*,*) '   time series file'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
  !!!        ELSE IF (stringarray(ll) == 'minerals' .OR. stringarray(ll) == 'Minerals' .OR. stringarray(ll) == 'MINERALS') THEN
  !!!          iplotMinerals = .TRUE.
        ELSE
          DO ik = 1,ncomp
            IF (ulab(ik) == stringarray(ll)) THEN
              iplot(ll) = ik
            END IF
          END DO
          IF (iplot(ll) == 0) THEN
            dumstring = stringarray(ll)
            CALL stringlen(dumstring,nlength)
            WRITE(*,*)
            WRITE(*,*) ' Plotting species not found in list: ',dumstring(1:nlength)
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
        END IF
      END DO
    END IF
  END IF

  IF (ALLOCATED(TimeSeriesSpecies)) THEN
    DEALLOCATE(TimeSeriesSpecies)
  END IF
  ALLOCATE(TimeSeriesSpecies(nplot))
  TimeSeriesSpecies = stringarray(1:nplot)

  parchar = 'time_series_units'
  parfind = ' '
  lenarray = 0

  CALL read_multstring(nout,lchar,parchar,parfind,stringarray,lenarray,section)
  IF (parfind == ' ') THEN    ! No units provided
    DO ll = 1,nplot
      stringarray(ll) = ' '
    END DO
    IF (ALLOCATED(TimeSeriesUnits)) THEN
      DEALLOCATE(TimeSeriesUnits)
    END IF
    ALLOCATE(TimeSeriesUnits(nplot))
    DO ll = 1,nplot
      TimeSeriesUnits(ll) = stringarray(ll)
    END DO
  ELSE
    IF (ALLOCATED(TimeSeriesUnits)) THEN
      DEALLOCATE(TimeSeriesUnits)
    END IF
    ALLOCATE(TimeSeriesUnits(nplot))
    DO ll = 1,nplot
      TimeSeriesUnits(ll) = stringarray(ll)
    END DO
  END IF

  parchar = 'time_series_output'
  parfind = ' '
  CALL read_multpar(nout,lchar,parchar,parfind,realmult,lenarray,section)
  IF (parfind == ' ') THEN    !  If specific output not found, then look for an interval

    parchar = 'time_series_interval'
    parfind = ' '
    intjunk = 0
    CALL read_integer(nout,lchar,parchar,parfind,intjunk,section)
    IF (parfind == ' ') THEN  ! Parameter to set time series interval not found
      interval = 1            ! Use default
    ELSE
      IF (intjunk == 0) THEN
        interval = 1         ! Use default
      ELSE
        interval = intjunk
      END IF
    END IF

    IF (ALLOCATED(OutputTime)) THEN
      DEALLOCATE(OutputTime)
    END IF
    ALLOCATE(OutputTime(1))

    OutputTime(1) = 0.0
  ELSE
    NumOutputTimes = lenarray

    IF (ALLOCATED(OutputTime)) THEN
      DEALLOCATE(OutputTime)
    END IF
    ALLOCATE(OutputTime(NumOutputTimes+1))

    DO i = 1,NumOutputTimes
      OutputTime(i) = realmult(i)*time_scale
    END DO
    interval = 0
  END IF

  time_scale = 1.0d0

  DO ll = 1,nseries
    IF (jxseries(ll) > nx) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified a plot location > NX'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    IF (jyseries(ll) > ny) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified a plot location > NY'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    IF (jzseries(ll) > nz) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified a plot location > NZ'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END DO

  DO ll = 1,nisotopeseries
    IF (jxisotopeseries(ll) > nx) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified an isotope plot location > NX'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    IF (jyisotopeseries(ll) > ny) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified an isotope plot location > NY'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    IF (jzisotopeseries(ll) > nz) THEN
      WRITE(*,*)
      WRITE(*,*) '  You have specified an isotope plot location > NZ'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
  END DO

ELSE

  WRITE(*,*)
  WRITE(*,*) '        NO OUTPUT TIMES SPECIFIED'
  WRITE(*,*) '   TIMESTEPPING OFF--INITIALIZATION ONLY'
  WRITE(*,*)
  nstop = 0
  IF (ALLOCATED(OutputTime)) THEN
    DEALLOCATE(OutputTime)
  END IF
  ALLOCATE(OutputTime(1))
  OutputTime(1) = 0.0
  
END IF

MakeMovie = .FALSE.
parchar = 'MakeMovie'
parfind = ' '
CALL read_logical(nout,lchar,parchar,parfind,MakeMovie)

!!! ***************  Aqueous Flux Series   *********************************
call read_AqueousFluxSeries(nout,ncomp,nx,ny,nz)

call read_FluxWeightedConcentration(nout,ncomp,nx,ny,nz)

i = size(jxseries,1)
ALLOCATE(workint1(i))
workint1 = jxseries
DEALLOCATE(jxseries)
ALLOCATE(jxseries(nseries))
IF(nseries /= 0) jxseries(1:nseries) = workint1(1:nseries)
DEALLOCATE(workint1)

i = size(jyseries,1)
ALLOCATE(workint1(i))
workint1 = jyseries
DEALLOCATE(jyseries)
ALLOCATE(jyseries(nseries))
IF(nseries /= 0)jyseries(1:nseries) = workint1(1:nseries)
DEALLOCATE(workint1)

i = size(jzseries,1)
ALLOCATE(workint1(i))
workint1 = jzseries
DEALLOCATE(jzseries)
ALLOCATE(jzseries(nseries))
IF(nseries /= 0)jzseries(1:nseries) = workint1(1:nseries)
DEALLOCATE(workint1)

!!!  ***********************
!!!  Add jxminseries
i = size(jxminseries,1)
ALLOCATE(workint1(i))
workint1 = jxminseries
DEALLOCATE(jxminseries)
ALLOCATE(jxminseries(minseries))
IF(minseries /= 0) jxminseries(1:minseries) = workint1(1:minseries)
DEALLOCATE(workint1)

i = size(jyminseries,1)
ALLOCATE(workint1(i))
workint1 = jyminseries
DEALLOCATE(jyminseries)
ALLOCATE(jyminseries(minseries))
IF(minseries /= 0)jyminseries(1:minseries) = workint1(1:minseries)
DEALLOCATE(workint1)

i = size(jzminseries,1)
ALLOCATE(workint1(i))
workint1 = jzminseries
DEALLOCATE(jzminseries)
ALLOCATE(jzminseries(minseries))
IF(minseries /= 0)jzminseries(1:minseries) = workint1(1:minseries)
DEALLOCATE(workint1)

!!!  *********************

i = size(jxAqueousFluxSeries_lo,1)
ALLOCATE(workint1(i))
workint1 = jxAqueousFluxSeries_lo
DEALLOCATE(jxAqueousFluxSeries_lo)
ALLOCATE(jxAqueousFluxSeries_lo(nAqueousFluxSeriesFile))
IF(nAqueousFluxSeriesFile /= 0) jxAqueousFluxSeries_lo(1:nAqueousFluxSeriesFile) = workint1(1:nAqueousFluxSeriesFile)
DEALLOCATE(workint1)

i = size(jyAqueousFluxSeries_lo,1)
ALLOCATE(workint1(i))
workint1 = jyAqueousFluxSeries_lo
DEALLOCATE(jyAqueousFluxSeries_lo)
ALLOCATE(jyAqueousFluxSeries_lo(nAqueousFluxSeriesFile))
IF(nAqueousFluxSeriesFile /= 0) jyAqueousFluxSeries_lo(1:nAqueousFluxSeriesFile) = workint1(1:nAqueousFluxSeriesFile)
DEALLOCATE(workint1)

i = size(jzAqueousFluxSeries_lo,1)
ALLOCATE(workint1(i))
workint1 = jzAqueousFluxSeries_lo
DEALLOCATE(jzAqueousFluxSeries_lo)
ALLOCATE(jzAqueousFluxSeries_lo(nAqueousFluxSeriesFile))
IF(nseries /= 0) jzAqueousFluxSeries_lo(1:nAqueousFluxSeriesFile) = workint1(1:nAqueousFluxSeriesFile)
DEALLOCATE(workint1)

i = size(jxAqueousFluxSeries_hi,1)
ALLOCATE(workint1(i))
workint1 = jxAqueousFluxSeries_hi
DEALLOCATE(jxAqueousFluxSeries_hi)
ALLOCATE(jxAqueousFluxSeries_hi(nAqueousFluxSeriesFile))
IF(nAqueousFluxSeriesFile /= 0) jxAqueousFluxSeries_hi(1:nAqueousFluxSeriesFile) = workint1(1:nAqueousFluxSeriesFile)
DEALLOCATE(workint1)

i = size(jyAqueousFluxSeries_hi,1)
ALLOCATE(workint1(i))
workint1 = jyAqueousFluxSeries_hi
DEALLOCATE(jyAqueousFluxSeries_hi)
ALLOCATE(jyAqueousFluxSeries_hi(nAqueousFluxSeriesFile))
IF(nAqueousFluxSeriesFile /= 0) jyAqueousFluxSeries_hi(1:nAqueousFluxSeriesFile) = workint1(1:nAqueousFluxSeriesFile)
DEALLOCATE(workint1)

i = size(jzAqueousFluxSeries_hi,1)
ALLOCATE(workint1(i))
workint1 = jzAqueousFluxSeries_hi
DEALLOCATE(jzAqueousFluxSeries_hi)
ALLOCATE(jzAqueousFluxSeries_hi(nAqueousFluxSeriesFile))
IF(nAqueousFluxSeriesFile /= 0) jzAqueousFluxSeries_hi(1:nAqueousFluxSeriesFile) = &
              workint1(1:nAqueousFluxSeriesFile)
DEALLOCATE(workint1)

i = size(jxFluxWeightedConcentration_lo,1)
ALLOCATE(workint1(i))
workint1 = jxFluxWeightedConcentration_lo
DEALLOCATE(jxFluxWeightedConcentration_lo)
ALLOCATE(jxFluxWeightedConcentration_lo(nFluxWeightedConcentrationFile))
IF(nFluxWeightedConcentrationFile /= 0) jxFluxWeightedConcentration_lo(1:nFluxWeightedConcentrationFile) = &
              workint1(1:nFluxWeightedConcentrationFile)
DEALLOCATE(workint1)

i = size(jyFluxWeightedConcentration_lo,1)
ALLOCATE(workint1(i))
workint1 = jyFluxWeightedConcentration_lo
DEALLOCATE(jyFluxWeightedConcentration_lo)
ALLOCATE(jyFluxWeightedConcentration_lo(nFluxWeightedConcentrationFile))
IF(nFluxWeightedConcentrationFile /= 0) jyFluxWeightedConcentration_lo(1:nFluxWeightedConcentrationFile) = &
              workint1(1:nFluxWeightedConcentrationFile)
DEALLOCATE(workint1)

i = size(jzFluxWeightedConcentration_lo,1)
ALLOCATE(workint1(i))
workint1 = jzFluxWeightedConcentration_lo
DEALLOCATE(jzFluxWeightedConcentration_lo)
ALLOCATE(jzFluxWeightedConcentration_lo(nFluxWeightedConcentrationFile))
IF(nFluxWeightedConcentrationFile /= 0) jzFluxWeightedConcentration_lo(1:nFluxWeightedConcentrationFile) = &
              workint1(1:nFluxWeightedConcentrationFile)
DEALLOCATE(workint1)

i = size(jxFluxWeightedConcentration_hi,1)
ALLOCATE(workint1(i))
workint1 = jxFluxWeightedConcentration_hi
DEALLOCATE(jxFluxWeightedConcentration_hi)
ALLOCATE(jxFluxWeightedConcentration_hi(nFluxWeightedConcentrationFile))
IF(nFluxWeightedConcentrationFile /= 0) jxFluxWeightedConcentration_hi(1:nFluxWeightedConcentrationFile) = &
              workint1(1:nFluxWeightedConcentrationFile)
DEALLOCATE(workint1)

i = size(jyFluxWeightedConcentration_hi,1)
ALLOCATE(workint1(i))
workint1 = jyFluxWeightedConcentration_hi
DEALLOCATE(jyFluxWeightedConcentration_hi)
ALLOCATE(jyFluxWeightedConcentration_hi(nFluxWeightedConcentrationFile))
IF(nFluxWeightedConcentrationFile /= 0) jyFluxWeightedConcentration_hi(1:nFluxWeightedConcentrationFile) = &
              workint1(1:nFluxWeightedConcentrationFile)
DEALLOCATE(workint1)

i = size(jzFluxWeightedConcentration_hi,1)
ALLOCATE(workint1(i))
workint1 = jzFluxWeightedConcentration_hi
DEALLOCATE(jzFluxWeightedConcentration_hi)
ALLOCATE(jzFluxWeightedConcentration_hi(nFluxWeightedConcentrationFile))
IF(nFluxWeightedConcentrationFile /= 0) jzFluxWeightedConcentration_hi(1:nFluxWeightedConcentrationFile) = &
              workint1(1:nFluxWeightedConcentrationFile)
DEALLOCATE(workint1)

!!! ****************END OF OUTPUT********************************
!!! ***********************************************************

!  *****************PEST BLOCK***********************

IF (ALLOCATED(PestScale)) THEN
  DEALLOCATE(PestScale)
  ALLOCATE(PestScale(ncomp))
ELSE
  ALLOCATE(PestScale(ncomp))
END IF
PestScale = 1.0d0

section = 'pest'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN

  CALL PestScaleOutput(nout)

END IF

WRITE(iunit2,*)
WRITE(iunit2,*) 'Parameters for this run:'
WRITE(*,*)
WRITE(*,*) 'Parameters for this run:'
WRITE(iunit2,*)
WRITE(*,*)
WRITE(iunit2,1011) tstep,delt
WRITE(iunit2,*)
IF (jpor == 1) THEN
  WRITE(iunit2,*) '--> Porosity calculated from mineral volume fractions'
  WRITE(iunit2,*) '----> Porosity is updated due to mineral dissolution and precipitation reactions'
  WRITE(*,*)      '--> Porosity calculated from mineral volume fractions'
  WRITE(*,*)      '----> Porosity is updated due to mineral dissolution and precipitation reactions'
ELSE IF (jpor == 2) THEN
  WRITE(iunit2,*) '--> Porosity is read from file'
  WRITE(iunit2,*) '----> No update of porosity'
  WRITE(*,*)      '--> Porosity is read from file'
  WRITE(*,*)      '----> No update of porosity'
ELSE IF (jpor == 3) THEN
  WRITE(iunit2,*) '--> Porosity is read from file'
  WRITE(iunit2,*) '----> With update of porosity after renormalization of mineral volume fractions'
  WRITE(*,*)      '--> Porosity is read from file'
  WRITE(*,*)      '--> With update of porosity after renormalization of mineral volume fractions'
ELSE IF (jpor == 0) THEN
  WRITE(iunit2,*) '--> Porosity calculated from mineral volume fractions'
  WRITE(iunit2,*) '----> No update of porosity'
  WRITE(*,*)      '--> Porosity calculated from mineral volume fractions'
  WRITE(*,*)      '----> No update of porosity'
ELSE
  WRITE(iunit2,*) '--> Porosity set by "fix_porosity" or "set_porosity" keywords'
  WRITE(iunit2,*) '----> No update of porosity'
  WRITE(*,*)      '--> Porosity set by "fix_porosity" or "set_porosity" keywords'
  WRITE(*,*)      '----> No update of porosity'
END IF

IF (igamma == 0) THEN
  WRITE(iunit2,*) '--> Unit activity coefficients'
  WRITE(*,*) '--> Unit activity coefficients'
ELSE IF (igamma == 2) THEN
  WRITE(iunit2,*) '--> Extended Debye-Huckel activity model used'
  WRITE(iunit2,*) '--> Dependence on activity coefficients'
  WRITE(iunit2,*) '    NEGLECTED in Jacobian calculation'
  WRITE(*,*) '--> Extended Debye-Huckel activity model used'
  WRITE(*,*) '--> Dependence on activity coefficients'
  WRITE(*,*) '    NEGLECTED in Jacobian calculation'

ELSE IF (igamma == 3) THEN
  WRITE(iunit2,*) '--> Extended Debye-Huckel activity model used'
  WRITE(iunit2,*) '--> Activity coefficients only computed'
  WRITE(iunit2,*) '    at beginning of time step '
  WRITE(*,*) '--> Extended Debye-Huckel activity model used'
  WRITE(*,*) '--> Activity coefficients only computed'
  WRITE(*,*) '    at beginning of time step '

ELSE
  WRITE(iunit2,*) '--> Extended Debye-Huckel activity model used'
  WRITE(iunit2,*) '--> Dependence on activity coefficients'
  WRITE(iunit2,*) '    INCLUDED in Jacobian calculation'
  WRITE(*,*) '--> Extended Debye-Huckel activity model used'
  WRITE(*,*) '--> Dependence on activity coefficients'
  WRITE(*,*) '    INCLUDED in Jacobian calculation'
END IF
WRITE(iunit2,*)
IF (jtemp == 0) THEN
  tgradprt = 0.0
  WRITE(iunit2,2002) tinit
  WRITE(iunit2,2012) tgradprt
ELSE
  tgradprt = tgrad
  WRITE(iunit2,2002) tinit
  WRITE(iunit2,2012) tgradprt
END IF
WRITE(iunit2,*)
WRITE(iunit2,1013)
WRITE(iunit2,1014) (prtint(i),i=1,nstop)

! ****************************************************************
IF (nxyz == 1) THEN
IF (ipath == 1) THEN
  WRITE(*,*)
  WRITE(*,*) '   Running in reaction path mode '
  WRITE(*,*) '   No update of mineral volume fractions '
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '   Running in reaction path mode '
  WRITE(iunit2,*) '   No update of mineral volume fractions '
  WRITE(iunit2,*)
ELSE IF (ipath == 0) THEN
  WRITE(*,*)
  WRITE(*,*) '  Running in batch mode'
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  Running in batch mode'
  WRITE(iunit2,*)
ELSE
  WRITE(*,*)
  WRITE(*,*) '  Must specify either batch or reaction path'
  WRITE(*,*) '  mode when NXYZ = 1 (set ipath = 1 or 0)'
  WRITE(*,*)
  READ(*,*)
  STOP
END IF
END IF

!  *****************FLOW BLOCK***********************

!  Initialize flow variables

readvelocity = .FALSE.
readgasvelocity = .FALSE.
WRITE(*,*)
WRITE(*,*) ' Reading flow block'
WRITE(*,*)

section = 'flow'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN
  WRITE(*,*) ' Flow block found'
END IF

#ifdef ALQUIMIA
parchar = 'multiphase_flow'
parfind = ' '
MultiphaseFlow = .FALSE.

CALL read_logical(nout,lchar,parchar,parfind,MultiphaseFlow)
#endif

IF (MultiphaseFlow) THEN
  ERROR STOP "Multiphase solver integration is not yet complete."
END IF

velocityfile = ' '
gasvelocityfile = ' '

IF (ALLOCATED(qrecharge)) THEN
  DEALLOCATE(qrecharge)
END IF
ALLOCATE(qrecharge(nx,ny))
qrecharge = 0

!!! ****  Flow Block Found  *********

IF (FOUND) THEN

  !  Initialize pressure and pumping rate first

  IF (ALLOCATED(intbndgas)) THEN
    DEALLOCATE(intbndgas)
  END IF
  ALLOCATE(intbndgas(5,nx,ny,nz))
  intbndgas = 0

  IF (ALLOCATED(gaspump)) THEN
    DEALLOCATE(gaspump)
    ALLOCATE(gaspump(5,nx,ny,nz))
  ELSE
    ALLOCATE(gaspump(5,nx,ny,nz))

  END IF

  gaspump = 0.0d0
  
      IF (ALLOCATED(GasFlowFactorX)) THEN
        DEALLOCATE(GasFlowFactorX)
        ALLOCATE(GasFlowFactorX(0:nx,1:ny,nz))
      ELSE
        ALLOCATE(GasFlowFactorX(0:nx,1:ny,nz))
      END IF
    
      IF (ALLOCATED(GasFlowFactorY)) THEN
        DEALLOCATE(GasFlowFactorY)
        ALLOCATE(GasFlowFactorY(1:nx,0:ny,nz))
      ELSE
        ALLOCATE(GasFlowFactorY(1:nx,0:ny,nz))
      END IF

  CALL units_time(nout,section,time_scale)
  CALL units_distance(nout,section,dist_scale)

  CALL read_constantflow(nout,nx,ny,nz,constant_flow,qxinit,qyinit,qzinit)
  CALL read_constantgasflow(nout,nx,ny,nz,constant_gasflow,  &
    qxgasinit,qygasinit,qzgasinit)

  pumptimeseries = .FALSE.  
  CALL read_pumptimeseries(nout,nx,ny,nz)

  IF (pumptimeseries) THEN
    CALL read_pumplocations(nout,nx,ny,nz,nchem)
  ELSE
    CALL read_pump(nout,nx,ny,nz,nchem)    !!! If there  are pump terms, returns "wells" == .TRUE.
  ENDIF
  
!!! Convert pumping from units provided by user to m^3/yr
  
!!! Check to see if there are any pumping wells first
  
  ThereArePumpingWells = .FALSE.
  DO jz = 1,nz
    DO jy = 1,ny
      DO jx = 1,nx
        IF (npump(jx,jy,jz) > 0) THEN
          ThereArePumpingWells = .TRUE.
        END IF
      END DO
    END DO
  END DO
  
  ! select units for pump term
  parchar = 'pumpunits'
  parfind = ' '
  CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
  !!!IF ( ThereArePumpingWells .OR. pumptimeseries ) THEN
    IF (parfind == ' ') THEN
 !!!     WRITE(*,*)
 !!!     WRITE(*,*) ' Units for pumping should be provided (no default)'
 !!!     WRITE(*,*)
 !!!     STOP
    ELSE
      PumpUnitString = dumstring
    END IF
  !!!END IF
  
!!! Check that units for pumping (volume fluid per unit time) are recognized
  
  PumpConversion = 0.0d0

!!! Conversion is from units specified to m^3/yr

  
  IF (PumpUnitString == 'cm3_sec') THEN
    PumpConversion = 3.1536E+01
  END IF
  IF (PumpUnitString == 'liter_sec') THEN
    PumpConversion = 3.1536E+04
  END IF
  IF (PumpUnitString == 'dm3_sec') THEN
    PumpConversion = 3.1536E+04
  END IF
  IF (PumpUnitString == 'm3_sec') THEN
    PumpConversion = 3.1536E+07
  END IF
  
  IF (PumpUnitString == 'cm3_min') THEN
    PumpConversion = 5.2560E-01
  END IF
  IF (PumpUnitString == 'liter_min') THEN
    PumpConversion = 5.2560E+02
  END IF
  IF (PumpUnitString == 'dm3_min') THEN
    PumpConversion = 5.2560E+02
  END IF
  IF (PumpUnitString == 'm3_min') THEN
    PumpConversion = 5.2560E+05
  END IF
  
  IF (PumpUnitString == 'cm3_hr') THEN
    PumpConversion = 8.7600E-03
  END IF
  IF (PumpUnitString == 'liter_hr') THEN
    PumpConversion = 8.7600E+00
  END IF
  IF (PumpUnitString == 'dm3_hr') THEN
    PumpConversion = 8.7600E+00
  END IF
  IF (PumpUnitString == 'm3_hr') THEN
    PumpConversion = 8.7600E+03
  END IF
  
  IF (PumpUnitString == 'cm3_day') THEN
    PumpConversion = 3.6500E-04
  END IF
  IF (PumpUnitString == 'liter_day') THEN
    PumpConversion = 3.6500E-01
  END IF
  IF (PumpUnitString == 'dm3_day') THEN
    PumpConversion = 3.6500E-01
  END IF
  IF (PumpUnitString == 'm3_day') THEN
    PumpConversion = 3.6500E+02
  END IF
  
  IF (PumpUnitString == 'cm3_yr') THEN
    PumpConversion = 1.0000E-06
  END IF
  IF (PumpUnitString == 'liter_yr') THEN
    PumpConversion = 1.0000E-03
  END IF
  IF (PumpUnitString == 'dm3_yr') THEN
    PumpConversion = 1.0000E-03
  END IF
  IF (PumpUnitString == 'm3_yr') THEN
    PumpConversion = 1.0d0
  END IF
  
  IF ( PumpConversion == 0.0 .AND. (ThereArePumpingWells .OR. pumptimeseries) ) THEN
    WRITE(*,*)
    WRITE(*,*) ' Pump units must be provided and cannot be = 0.0 if there are pumping wells'
    WRITE(*,*)
    STOP
  END IF

!!! pumpunits      cm3_sec
!!! pumpunits      liter_sec
!!! pumpunits      dm3_sec
!!! pumpunits      m3_sec

!!! pumpunits      cm3_min
!!! pumpunits      liter_min
!!! pumpunits      dm3_min
!!! pumpunits      m3_min

!!! pumpunits      cm3_hr
!!! pumpunits      liter_hr
!!! pumpunits      dm3_hr
!!! pumpunits      m3_hr

!!! pumpunits      cm3_day
!!! pumpunits      liter_day
!!! pumpunits      dm3_day
!!! pumpunits      m3_day

!!! pumpunits      cm3_yr
!!! pumpunits      liter_yr
!!! pumpunits      dm3_yr
!!! pumpunits      m3_yr
  
  IF ( ThereArePumpingWells .OR. pumptimeseries ) THEN
    qg =  qg*PumpConversion
  END IF

  CALL read_gaspump(nout,nx,ny,nz,nchem,ngaspump)
  
  irecharge = 0

  IF (.NOT. modflow) THEN
    CALL read_infiltration(nout,nx,ny,nz)
  END IF
  
  gaspump = gaspump*secyr/1000.0d0                  !!  Converting from l/sec to m**3/yr

  !  NOTE: Specification of constant flow field overrides all other
  !        instructions (e.g., file read or flow calculation)

  IF (constant_flow) THEN
    
    WRITE(*,*)
    WRITE(*,*) ' Constant flow specified'
    WRITE(*,*)
    
  ELSE

  !  No constant flow field specified, so look for file read or
  !     flow calculation

    readvelocity = .false.
    CALL read_flowfile(nout,nx,ny,nz,constant_flow,  &
        qxinit,qyinit,qzinit,velocityfile,lfile,VelocityFileFormat)

    IF (velocityfile /= ' ') THEN
      readvelocity = .TRUE.
      WRITE(*,*)
      WRITE(*,*) ' Velocities to be read from file: ',velocityfile( 1:LEN(velocityfile) )
      WRITE(*,*)

    END IF

  !  *******************FLOW CALCULATION****************************

  !  Check to see if flow should be calculated--only do so if either constant_flow = .FALSE., or if
  !  readvelocity = .FALSE.

    CalculateFlow = .FALSE.
    IF (.NOT. ReadVelocity) THEN
      parchar = 'calculate_flow'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,CalculateFlow)
    END IF

    flow_if: IF (CalculateFlow .AND. nxyz > 1) THEN
      blk_solver_selection: BLOCK

      ! Select NS solver or Darcy solver, added by Zhi Li
      NavierStokes = .FALSE.
      parchar = 'ns_solve'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,NavierStokes)
      ! ***************************************************

      ! Select Richards solver by Toshiyuki Bandai, 2024 Oct.
      Richards = .FALSE.
      parchar = 'Richards'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards)
      IF (Richards) THEN
        isaturate = 1
      ENDIF

      END BLOCK blk_solver_selection
      
      blk_richards_options: BLOCK
      ! True if you want print statement on the screen from the Richards solver
      parchar = 'Richards_print'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards_Options%is_print)
      
      ! True if steady-state Richards solver is used to obtain the initial condition
      parchar = 'Richards_steady'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards_Options%is_steady)
      
      ! select hydraulic function
      parchar = 'hydraulic_function'
      parfind = ' '
      CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
      IF (parfind == ' ') THEN
        Richards_Options%hydraulic_function = 'VGM' ! van Genuchten-Mualem model as default
      ELSE
        Richards_Options%hydraulic_function = dumstring
      END IF
      
      ! True if the n parameter in the van Genuchten model is used as the input data
      parchar = 'vg_is_n'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards_Options%vg_is_n)
      
      ! True if the primary variable psi in the Richards equation is pressure head [L] or not. If false, the input values for the initial and boundary conditions, and vg_alpha are interpreted as in terms of pressure [Pa].  
      parchar = 'psi_is_head'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards_Options%psi_is_head)
      
      IF (.NOT. Richards_Options%psi_is_head .AND. ABS(dist_scale - 1.0d0) > 1.0d-5) THEN
        WRITE(*,*) 'The unit for space must be m when psi_is_head = .FALSE.'
        STOP
      END IF
      
      ! True if the theta_s is the same as the porosity value
      parchar = 'theta_s_is_porosity'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards_Options%theta_s_is_porosity)
      
      ! True if the input to the theta_r is the residual saturation value
      parchar = 'theta_r_is_S_r'
      parfind = ' '
      CALL read_logical(nout,lchar,parchar,parfind,Richards_Options%theta_r_is_S_r)
      
      ! set the minimum water potential allowed at the boundary when selecting atomosphere boundary condition
      
      parchar = 'set_psi_0'
      parfind = ' '
      realjunk = 0.0
      CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
      IF (parfind == ' ') THEN
        Richards_Base%psi_0 = -1.0d4 / dist_scale  ! Use default
      ELSE
        Richards_Base%psi_0 = realjunk / dist_scale
      END IF
      
      ! set the shape of the spatial domain for 2D flow problem (only used in 2D Richards)
      parchar = 'spatial_domain'
      parfind = ' '
      CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
      IF (parfind == ' ') THEN
        Richards_Base%spatial_domain = 'regular'
      ELSE
        Richards_Base%spatial_domain = dumstring
      END IF
      
      ! nonlinear solver setting
      ! set the maximum water potential updated during Newton iterations
      parchar = 'set_dpsi_max'
      parfind = ' '
      realjunk = 0.0
      CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
      IF (parfind == ' ') THEN
        Richards_Solver%dpsi_max = 1.0d3 / dist_scale  ! Use default
      ELSE
        Richards_Solver%dpsi_max = realjunk / dist_scale
      END IF
      
      ! set the abolute tolerance of the nonlinear solver for the Richards solver
      parchar = 'set_tol_a'
      parfind = ' '
      realjunk = 0.0
      CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
      IF (parfind /= ' ') THEN
        Richards_Solver%tau_a = realjunk
      END IF
      
      ! set the maximum number of Newton iterations
      parchar = 'set_max_Newton'
      parfind = ' '
      intjunk = 0
      CALL read_integer(nout,lchar,parchar,parfind,intjunk,section)
      IF (parfind /= ' ') THEN
        Richards_Solver%max_Newton = intjunk
      END IF
      
      ! set the maximum number of line searches
      parchar = 'set_max_line_search'
      parfind = ' '
      intjunk = 0
      CALL read_integer(nout,lchar,parchar,parfind,intjunk,section)
      IF (parfind /= ' ') THEN
        Richards_Solver%max_line_search = intjunk
      END IF
      
      
      ! End of Edit by Toshiyuki Bandai, 2024 Oct.
      ! ***************************************************
      END BLOCK blk_richards_options
      
      blk_flow_arrays: BLOCK
  
    IF (ALLOCATED(harx)) THEN
      DEALLOCATE(harx)
      ALLOCATE(harx(0:nx,1:ny,1:nz))
    ELSE
      ALLOCATE(harx(0:nx,1:ny,1:nz))
    END IF
    IF (ALLOCATED(hary)) THEN
      DEALLOCATE(hary)
      ALLOCATE(hary(1:nx,0:ny,1:nz))
    ELSE
      ALLOCATE(hary(1:nx,0:ny,1:nz))
    END IF
    IF (ALLOCATED(harz)) THEN
      DEALLOCATE(harz)
      ALLOCATE(harz(1:nx,1:ny,0:nz))
    ELSE
      ALLOCATE(harz(1:nx,1:ny,0:nz))
    END IF

    IF (ALLOCATED(perminx)) THEN
      DEALLOCATE(perminx)
      ALLOCATE(perminx(0:nx+1,1:ny,1:nz))
    ELSE
      ALLOCATE(perminx(0:nx+1,1:ny,1:nz))
    END IF

    IF (ALLOCATED(perminy)) THEN
      DEALLOCATE(perminy)
      ALLOCATE(perminy(1:nx,0:ny+1,1:nz))
    ELSE
      ALLOCATE(perminy(1:nx,0:ny+1,1:nz))
    END IF

    IF (ALLOCATED(perminz)) THEN
      DEALLOCATE(perminz)
      ALLOCATE(perminz(1:nx,1:ny,0:nz+1))
    ELSE
      ALLOCATE(perminz(1:nx,1:ny,0:nz+1))
    END IF

    IF (ALLOCATED(permx)) THEN
      DEALLOCATE(permx)
      ALLOCATE(permx(0:nx+1,1:ny,1:nz))
    ELSE
      ALLOCATE(permx(0:nx+1,1:ny,1:nz))
    END IF

    IF (ALLOCATED(permxOld)) THEN
      DEALLOCATE(permxOld)
      ALLOCATE(permxOld(0:nx+1,1:ny,1:nz))
    ELSE
      ALLOCATE(permxOld(0:nx+1,1:ny,1:nz))
    END IF

    IF (ALLOCATED(permy)) THEN
      DEALLOCATE(permy)
      ALLOCATE(permy(1:nx,0:ny+1,1:nz))
    ELSE
      ALLOCATE(permy(1:nx,0:ny+1,1:nz))
    END IF

    IF (ALLOCATED(permyOld)) THEN
      DEALLOCATE(permyOld)
      ALLOCATE(permyOld(1:nx,0:ny+1,1:nz))
    ELSE
      ALLOCATE(permyOld(1:nx,0:ny+1,1:nz))
    END IF

    IF (ALLOCATED(permz)) THEN
      DEALLOCATE(permz)
      ALLOCATE(permz(1:nx,1:ny,0:nz+1))
    ELSE
      ALLOCATE(permz(1:nx,1:ny,0:nz+1))
    END IF

    IF (ALLOCATED(permzOld)) THEN
      DEALLOCATE(permzOld)
      ALLOCATE(permzOld(1:nx,1:ny,0:nz+1))
    ELSE
      ALLOCATE(permzOld(1:nx,1:ny,0:nz+1))
    END IF
    
!!!    IF (nz == 1) THEN

!!!    END IF

    pres = 0.0
    perminx = 0.0
    perminy = 0.0
    perminz = 0.0

      END BLOCK blk_flow_arrays
      
! Replacement executable section for PossiblePermeabilityRead.F90.
! Uses the existing CrunchFlow parser routines and host arrays.
! File convention: normal-direction index 0:N; transverse indices 1:N.
! FullForm: X Y Z K (all dimensions), no header, X fastest; K is linear m^2.
! Defaults < external files < special geology < explicit zones.
! Legacy directional file keywords and SingleFile3D are not handled here.
  
      blk_newPermRead: BLOCK 
        
        INTEGER :: ip_dir, ip_unit, ip_ios, ip_i, ip_j, ip_k
        INTEGER :: ip_lo(3), ip_hi(3)
        DOUBLE PRECISION :: ip_extra
        DOUBLE PRECISION, ALLOCATABLE :: ip_field(:,:,:)
        CHARACTER(LEN=1024) :: ip_name
        LOGICAL :: ip_active(3)

        WRITE(*,*) ' Flow will be calculated'
        readperm = .false.
        npermx = 0
        npermy = 0
        npermz = 0
        CALL read_permfile(nout,nx,ny,nz,permfile,lfile,readperm,PermFileFormat)
        ip_active = [.true., ny > 1, nz > 1]
        
      ALLOCATE(permzonex(0:mperm))
      ALLOCATE(permzoney(0:mperm))
      ALLOCATE(permzonez(0:mperm))

      ALLOCATE(jxxpermx_lo(mperm))
      ALLOCATE(jxxpermx_hi(mperm))
      ALLOCATE(jyypermx_lo(mperm))
      ALLOCATE(jyypermx_hi(mperm))
      ALLOCATE(jzzpermx_lo(mperm))
      ALLOCATE(jzzpermx_hi(mperm))

      ALLOCATE(jxxpermy_lo(mperm))
      ALLOCATE(jxxpermy_hi(mperm))
      ALLOCATE(jyypermy_lo(mperm))
      ALLOCATE(jyypermy_hi(mperm))
      ALLOCATE(jzzpermy_lo(mperm))
      ALLOCATE(jzzpermy_hi(mperm))

      ALLOCATE(jxxpermz_lo(mperm))
      ALLOCATE(jxxpermz_hi(mperm))
      ALLOCATE(jyypermz_lo(mperm))
      ALLOCATE(jyypermz_hi(mperm))
      ALLOCATE(jzzpermz_lo(mperm))
      ALLOCATE(jzzpermz_hi(mperm))
      
      permzonex = 0.d0
      permzoney = 0.d0
      permzonez = 0.d0
      CALL read_permx(nout,nx,ny,nz,npermx)
      IF (ny > 1) CALL read_permy(nout,nx,ny,nz,npermy)
      IF (nz > 1) CALL read_permz(nout,nx,ny,nz,npermz)

      ! Defaults are fallback values, not overrides of external fields.
      permx = permzonex(0)
      permy = 0.d0
      permz = 0.d0
      IF (ny > 1) permy = permzoney(0)
      IF (nz > 1) permz = permzonez(0)
      IF (.NOT. readperm) THEN
        IF (permzonex(0) <= 0.d0) ERROR STOP 'Missing positive X default'
        IF (ny > 1 .AND. permzoney(0) <= 0.d0) ERROR STOP 'Missing positive Y default'
        IF (nz > 1 .AND. permzonez(0) <= 0.d0) ERROR STOP 'Missing positive Z default'
      END IF

      ! One reader for all active directions.
      IF (readperm) THEN
        DO ip_dir = 1,3
          IF (.NOT. ip_active(ip_dir)) CYCLE
          ip_lo = 1
          ip_hi = [nx,ny,nz]
          ip_lo = 1
          ip_hi = [nx, ny, nz]
          ip_lo(ip_dir) = 0
          SELECT CASE (ip_dir)
          CASE (1)
            ip_name = TRIM(permfile)//'.x'
          CASE (2)
            ip_name = TRIM(permfile)//'.y'
          CASE (3)
            ip_name = TRIM(permfile)//'.z'
          END SELECT
          ALLOCATE(ip_field(ip_lo(1):ip_hi(1),ip_lo(2):ip_hi(2),ip_lo(3):ip_hi(3)))
          IF (PermFileFormat == 'Unformatted') THEN
            OPEN(NEWUNIT=ip_unit,FILE=TRIM(ip_name),STATUS='old', &
                  ACTION='read',FORM='unformatted',IOSTAT=ip_ios)
          ELSE
            OPEN(NEWUNIT=ip_unit,FILE=TRIM(ip_name),STATUS='old', &
                  ACTION='read',FORM='formatted',IOSTAT=ip_ios)
          END IF
          IF (ip_ios /= 0) THEN
            WRITE(*,*) 'Cannot open permeability file: ',TRIM(ip_name)
            ERROR STOP 'Permeability open failure'
          END IF
          SELECT CASE (PermFileFormat)
          CASE ('ContinuousRead')
            READ(ip_unit,*,IOSTAT=ip_ios) ip_field
          CASE ('Unformatted')
            READ(ip_unit,IOSTAT=ip_ios) ip_field
          CASE ('SingleColumn','FullForm','fullform')
            DO ip_k = ip_lo(3),ip_hi(3)
              DO ip_j = ip_lo(2),ip_hi(2)
                DO ip_i = ip_lo(1),ip_hi(1)
                  IF (PermFileFormat == 'SingleColumn') THEN
                    READ(ip_unit,*,IOSTAT=ip_ios) ip_field(ip_i,ip_j,ip_k)
                  ELSE
                    READ(ip_unit,*,IOSTAT=ip_ios) xdum,ydum,zdum,ip_field(ip_i,ip_j,ip_k)

                  END IF
                  IF (ip_ios /= 0) THEN
                    WRITE(*,*) TRIM(ip_name),ip_i,ip_j,ip_k
                    ERROR STOP 'Invalid or missing permeability record'
                  END IF
                END DO
              END DO
            END DO
          CASE DEFAULT
            ERROR STOP 'Unsupported permeability format'
          END SELECT
          IF (ip_ios /= 0) ERROR STOP 'Permeability read failure'
          IF (ANY(.NOT. (ip_field >= 0.d0))) ERROR STOP 'Expected nonnegative linear permeability'
          IF (PermFileFormat /= 'Unformatted') THEN
            READ(ip_unit,*,IOSTAT=ip_ios) ip_extra
            IF (ip_ios >= 0) ERROR STOP 'Extra permeability records'
          END IF
          CLOSE(ip_unit)
          SELECT CASE (ip_dir)
          CASE (1)
            permx(0:nx,1:ny,1:nz) = ip_field
          CASE (2)
            permy(1:nx,0:ny,1:nz) = ip_field
          CASE (3)
            permz(1:nx,1:ny,0:nz) = ip_field
          END SELECT
          DEALLOCATE(ip_field)
        END DO
      END IF
      perminx = permx
      perminy = permy
      perminz = permz

        ! Existing specialized geology retained before explicit zones.
      IF (MeterScaleFracture_Veins) THEN
          
        write(*,*) ' Entering MeterScaleFracture_Veins permeability field'
        write(*,*)
        jz = 1
        DO jy = 1,ny
          DO jx = 1,nx

            IF (jinit(jx,jy,1) == 3) THEN        !!!  Fracture
              perminx(jx,jy,1) = 1.0D-12
              permx(jx,jy,1)   = 1.0D-12
              perminy(jx,jy,1) = 1.0D-12
              permy(jx,jy,1)   = 1.0D-12
              porin(jx,jy,1)   = 0.90
              por(jx,jy,1)     = 0.90
              do k = 1,nrct
                volfx(k,jx,jy,1) = volin(k,jinit(jx,jy,1))
              end do
                
            ELSE IF (jinit(jx,jy,1) == 2) THEN  !!! Serpentine
              perminx(jx,jy,1) = 1.0D-15
              permx(jx,jy,1)   = 1.0D-15
              perminy(jx,jy,1) = 1.0D-15
              permy(jx,jy,1)   = 1.0D-15
              porin(jx,jy,1)   = 0.10
              por(jx,jy,1)     = 0.10
              do k = 1,nrct
                volfx(k,jx,jy,1) = volin(k,jinit(jx,jy,1))
              end do
                
            ELSE IF (jinit(jx,jy,1) == 1) THEN  !!! Rock matrix (peridotite)
              perminx(jx,jy,1) = 1.0D-20
              permx(jx,jy,1)   = 1.0D-20
              perminy(jx,jy,1) = 1.0D-20
              permy(jx,jy,1)   = 1.0D-20
              porin(jx,jy,1)   = 0.005
              por(jx,jy,1)     = 0.005
              do k = 1,nrct
                volfx(k,jx,jy,1) = volin(k,jinit(jx,jy,1))
              end do
                
            ELSE
              write(*,*) ' Material type (CONDITION) should be 1, 2, 3, or 4'
              write(*,*) jinit(jx,jy,1)
              write(*,*)
              read(*,*)
                
            END IF
            
          END DO
        END DO
        
        jz = 1
        jy = 1
        do jx = 1,nx
          
          perminx(jx,jy,1) = 1.0D-15
          permx(jx,jy,1)   = 1.0D-15
          perminy(jx,jy,1) = 1.0D-15
          permy(jx,jy,1)   = 1.0D-15
          porin(jx,jy,1)   = 0.80
          por(jx,jy,1)     = 0.80
          jinit(jx,jy,1)   = 5         !!! Frit at bottom of column
          do k = 1,nrct
            volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
          end do
              
        end do
        
        perminx(0,:,:)     = 0.d0
        IF (nx+1 >= 126) perminx(126,:,:) = 0.d0
        permx(0,:,:)       = 0.d0
        IF (nx+1 >= 126) permx(126,:,:) = 0.d0
        permy(:,0,:)       = 0.d0
        perminy(:,0,:)     = 0.d0
        
      END IF


      IF (nmmLogical .and. SerpentineFracture) THEN

        jz = 1
        DO jy = 1,ny
          DO jx = 1,nx
            if (jinit(jx,jy,1) == 2) then
              perminx(jx,jy,1) = 1.0D-14
              permx(jx,jy,1)   = 1.0D-14
              perminy(jx,jy,1) = 1.0D-14
              permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jx > 79 .and. jx < 89 .and. jy > 237 .and. jy < 241) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jx > 133 .and. jx < 41 .and. jy > 239 .and. jy < 241) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jx == 75 .and. jy > 238 .and. jy < 241) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jx == 2 .and. jy == 24) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
             
            if (jx > 181 .and. jx < 184 .and. jy == 1) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jx > 80 .and. jx < 93 .and. jy == 1) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jy > 208 .and. jy < 214 .and. jx == 131) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
              
            if (jx == 201 .and. jy == 240) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
             
            if (jx == 201 .and. jy == 239) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
             
            if (jx == 181 .and. jy == 1) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
             
            if (jx == 182 .and. jy == 1) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
             
            if (jx == 183 .and. jy == 1) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
             
            if (jx == 184 .and. jy == 1) then
                  jinit(jx,jy,jz) = 2
                  do k = 1,nrct
                    volfx(k,jx,jy,jz) = volin(k,jinit(jx,jy,jz))
                  end do
                  perminx(jx,jy,1) = 1.0D-14
                  permx(jx,jy,1)   = 1.0D-14
                  perminy(jx,jy,1) = 1.0D-14
                  permy(jx,jy,1)   = 1.0D-14
            end if
          
          END DO
        END DO
        
      END IF

        
      ! Explicit zones always win, regardless of the source of the base field.
      DO l = 1,npermx
        IF (permzonex(l) < 0.d0) ERROR STOP "Negative zone permeability"
        IF (jxxpermx_lo(l) < 0 .OR. jxxpermx_hi(l) > nx+1 .OR. &
            jxxpermx_lo(l) > jxxpermx_hi(l)) ERROR STOP "Invalid X permeability zone"
        IF (jyypermx_lo(l) < 1 .OR. jyypermx_hi(l) > ny .OR. &
            jyypermx_lo(l) > jyypermx_hi(l)) ERROR STOP "Invalid X permeability zone"
        IF (jzzpermx_lo(l) < 1 .OR. jzzpermx_hi(l) > nz .OR. &
            jzzpermx_lo(l) > jzzpermx_hi(l)) ERROR STOP "Invalid X permeability zone"
        permx(jxxpermx_lo(l):jxxpermx_hi(l), &
              jyypermx_lo(l):jyypermx_hi(l), &
              jzzpermx_lo(l):jzzpermx_hi(l)) = permzonex(l)
      END DO
        
      IF (ny > 1) THEN
        DO l = 1,npermy
          IF (permzoney(l) < 0.d0) ERROR STOP "Negative zone permeability"
          IF (jxxpermy_lo(l) < 1 .OR. jxxpermy_hi(l) > nx .OR. &
              jxxpermy_lo(l) > jxxpermy_hi(l)) ERROR STOP "Invalid Y permeability zone"
          IF (jyypermy_lo(l) < 0 .OR. jyypermy_hi(l) > ny+1 .OR. &
              jyypermy_lo(l) > jyypermy_hi(l)) ERROR STOP "Invalid Y permeability zone"
          IF (jzzpermy_lo(l) < 1 .OR. jzzpermy_hi(l) > nz .OR. &
              jzzpermy_lo(l) > jzzpermy_hi(l)) ERROR STOP "Invalid Y permeability zone"
          permy(jxxpermy_lo(l):jxxpermy_hi(l), &
                jyypermy_lo(l):jyypermy_hi(l), &
                jzzpermy_lo(l):jzzpermy_hi(l)) = permzoney(l)
        END DO
      END IF
        
      IF (nz > 1) THEN
        DO l = 1,npermz
          IF (permzonez(l) < 0.d0) ERROR STOP "Negative zone permeability"
          IF (jxxpermz_lo(l) < 1 .OR. jxxpermz_hi(l) > nx .OR. &
              jxxpermz_lo(l) > jxxpermz_hi(l)) ERROR STOP "Invalid Z permeability zone"
          IF (jyypermz_lo(l) < 1 .OR. jyypermz_hi(l) > ny .OR. &
              jyypermz_lo(l) > jyypermz_hi(l)) ERROR STOP "Invalid Z permeability zone"
          IF (jzzpermz_lo(l) < 0 .OR. jzzpermz_hi(l) > nz+1 .OR. &
              jzzpermz_lo(l) > jzzpermz_hi(l)) ERROR STOP "Invalid Z permeability zone"
          permz(jxxpermz_lo(l):jxxpermz_hi(l), &
                jyypermz_lo(l):jyypermz_hi(l), &
                jzzpermz_lo(l):jzzpermz_hi(l)) = permzonez(l)
        END DO
      END IF
        
        IF (ny == 1) permy = 0.d0
        IF (nz == 1) permz = 0.d0
        perminx = permx
        perminy = permy
        perminz = permz
        permmaxX = MAXVAL(permx(0:nx+1,1:ny,1:nz))
        permmaxY = 0.d0
        permmaxZ = 0.d0
        IF (ny > 1) permmaxY = MAXVAL(permy(1:nx,0:ny+1,1:nz))
        IF (nz > 1) permmaxZ = MAXVAL(permz(1:nx,1:ny,0:nz+1))
        permminX = MINVAL(permx(1:nx,1:ny,1:nz))
        permminY = MINVAL(permy(1:nx,1:ny,1:nz))
        WRITE(*,*) ' Internal MinMax X: ',permminX,MAXVAL(permx(1:nx,1:ny,1:nz))
        WRITE(*,*) ' Internal MinMax Y: ',permminY,MAXVAL(permy(1:nx,1:ny,1:nz))
        DEALLOCATE(permzonex,jxxpermx_lo,jxxpermx_hi, &
                   jyypermx_lo,jyypermx_hi,jzzpermx_lo,jzzpermx_hi)
        DEALLOCATE(permzoney,jxxpermy_lo,jxxpermy_hi, &
                   jyypermy_lo,jyypermy_hi,jzzpermy_lo,jzzpermy_hi)
        DEALLOCATE(permzonez,jxxpermz_lo,jxxpermz_hi, &
                   jyypermz_lo,jyypermz_hi,jzzpermz_lo,jzzpermz_hi)
        
      END BLOCK blk_newPermRead
      !!! ++++++++++  End BLOCK newPermRead here +++++++++++++++++++++++
      
      blk_flow_pressure: BLOCK
      
      CALL read_gravity(nout)
  
      IF (ALLOCATED(activecellPressure)) THEN
        DEALLOCATE(activecellPressure)
        ALLOCATE(activecellPressure(0:nx+1,0:ny+1,0:nz+1))
      ELSE
        ALLOCATE(activecellPressure(0:nx+1,0:ny+1,0:nz+1))
      END IF

      activecellPressure = 1
    
      CALL read_pressureAlternative(nout,nx,ny,nz,npressure)
      
      pres = PressureZone(0)

!     Next, initialize pressure from various zones
      IF (npressure > 0) THEN
        
        DO l = 1,npressure
          DO jz = jzzPressure_lo(l),jzzPressure_hi(l)
            DO jy = jyyPressure_lo(l),jyyPressure_hi(l)
              DO jx = jxxPressure_lo(l),jxxPressure_hi(l)
                pres(jx,jy,jz) = PressureZone(l)
                activecellPressure(jx,jy,jz) = PressureFix(l)
              END DO
            END DO
          END DO
        END DO
        
      END IF

      DEALLOCATE(PressureZone)
      DEALLOCATE(PressureFix)
      DEALLOCATE(jxxPressure_lo)
      DEALLOCATE(jxxPressure_hi)
      DEALLOCATE(jyyPressure_lo)
      DEALLOCATE(jyyPressure_hi)
      DEALLOCATE(jzzPressure_lo)
      DEALLOCATE(jzzPressure_hi)

      parchar = 'initialize_hydrostatic'
      parfind = ' '
      InitializeHydrostatic = .FALSE.
      CALL read_logical(nout,lchar,parchar,parfind,InitializeHydrostatic)
      IF (gimrt) THEN
      ELSE
        CONTINUE
      END IF
    
      END BLOCK blk_flow_pressure
      
    ! ********************************************
    ! Edit by Toshiyuki Bandai 2024 Oct.
      richards_setup: IF (Richards) THEN
        blk_richards_allocate: BLOCK
    
        WRITE(*,*)
        WRITE(*,*) ' Richards equation is solved to simulate unsaturated flow '
        WRITE(*,*)
  
        CALL RichardsDiscretize(nx, ny, nz)
        CALL RichardsAllocate(nx, ny, nz)
        CALL RichardsUpdateFluid(t, Richards_State%xi)
      
        ! set gravity vector for gravitational flow      
        Richards_Base%gravity_vector(1) = SignGravity*COSD(x_angle)
        Richards_Base%gravity_vector(2) = SignGravity*COSD(y_angle)
        Richards_Base%gravity_vector(3) = SignGravity*COSD(z_angle)
      
        END BLOCK blk_richards_allocate
        
        blk_richards_hydraulics: BLOCK
        ! allocate and read van-Genuchten parameters
        VG_error = 0
        nzones_VG_params = 0
        ALLOCATE(VG_params_zone(0:mperm))
        ALLOCATE(jxx_VG_params_lo(mperm))
        ALLOCATE(jxx_VG_params_hi(mperm))
        ALLOCATE(jyy_VG_params_lo(mperm))
        ALLOCATE(jyy_VG_params_hi(mperm))
        ALLOCATE(jzz_VG_params_lo(mperm))
        ALLOCATE(jzz_VG_params_hi(mperm))
    
          blk_theta_s_field: BLOCK
          
      ! saturated water content theta_s (=porosity)
    
        IF (Richards_Options%theta_s_is_porosity) THEN
          ! theta_s is the same as the porosity, so no need to read vg_theta_s
    
          FORALL (jx=1:nx, jy=1:ny, jz=1:nz)
            VGM_parameters%theta_s(jx,jy,jz) = por(jx,jy,jz)
          END FORALL
          
        ELSE
      
        parchar = 'read_vg_theta_s_file'
        parfind = ' '
        Richards_File = ' '
        CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,Richards_FileFormat)
      
        IF (parfind /= ' ') THEN
          Richards_File = dumstring
          CALL stringlen(Richards_File,ls)
          WRITE(*,*) ' Reading vg_theta_s parameter for the Richards equation from file: ',Richards_File(1:ls)
        
          INQUIRE(FILE=Richards_File,EXIST=ext)
          IF (.NOT. ext) THEN
            CALL stringlen(Richards_File,ls)
            WRITE(*,*)
            WRITE(*,*) ' The file for vg_theta_s parameter is not found: ', Richards_File(1:ls)
            WRITE(*,*)
            READ(*,*)
            STOP
          ELSE
            OPEN(UNIT=52,FILE=Richards_File,STATUS='OLD',ERR=6001)
            FileTemp = Richards_File
            CALL stringlen(FileTemp,FileNameLength)
            IF (Richards_FileFormat == 'SingleColumn') THEN
              DO jz = 1,nz
                DO jy = 1,ny
                  DO jx= 1,nx
                    READ(52,*,END=1020) VGM_parameters%theta_s(jx,jy,jz)
                  END DO
                END DO
              END DO
              
            ELSE
              WRITE(*,*)
              WRITE(*,*) ' vg_theta_s file format not recognized'
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF
            CLOSE(UNIT=52)
        
          END IF
        ELSE  
          parfind = ' '
          parchar = 'vg_theta_s'
          CALL read_vanGenuchten_parameters(nout,parchar,parfind,nx,ny,nz,nzones_VG_params,VG_error)
          IF (parfind /= ' ') THEN
        
            IF (VG_error == 1) THEN
              WRITE(*,*)
              WRITE(*,*) ' Error in reading van Genuchten parameters for ', parchar
              WRITE(*,*)
              READ(*,*)
              STOP
            END IF
      
            VGM_parameters%theta_s = VG_params_zone(0)
      
            IF (nzones_VG_params > 0) THEN
              DO l = 1,nzones_VG_params
                DO jz = jzz_VG_params_lo(l),jzz_VG_params_hi(l)
                  DO jy = jyy_VG_params_lo(l),jyy_VG_params_hi(l)
                    DO jx = jxx_VG_params_lo(l),jxx_VG_params_hi(l)
                      VGM_parameters%theta_s(jx,jy,jz) = VG_params_zone(l)
                    END DO
                  END DO
                END DO
              END DO
            END IF
        
            ! reset
            nzones_VG_params = 0
            VG_params_zone = 0.0
        
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' information on vg_theta_s is not provided'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
        END IF
      
      ! if theta_s does not match porosity, make a warning
        DO jx = 1, nx
          DO jy = 1, ny
            DO jz = 1, nz
              IF (VGM_parameters%theta_s(jx,jy,jz) /= por(jx,jy,jz)) THEN
                WRITE(*,*)
                WRITE(*,*) ' Warning: theta_s /= porosity at (',jx,',',jy,',',jz,')'
                WRITE(*,*) ' theta_s = ',VGM_parameters%theta_s(jx,jy,jz)
                WRITE(*,*) ' porosity = ',por(jx,jy,jz)
                WRITE(*,*)
              END IF
            END DO
          END DO
        END DO
      END IF
    
      ! fill ghost cells
      text = 'VG_theta_s'
      lowX = LBOUND(VGM_parameters%theta_s,1)
      lowY = LBOUND(VGM_parameters%theta_s,2)
      lowZ = LBOUND(VGM_parameters%theta_s,3)
      highX = UBOUND(VGM_parameters%theta_s,1)
      highY = UBOUND(VGM_parameters%theta_s,2)
      highZ = UBOUND(VGM_parameters%theta_s,3)
      call GhostCells_Richards(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,VGM_parameters%theta_s,TEXT)

    
          END BLOCK blk_theta_s_field
          
          blk_theta_r_field: BLOCK
    !!!!!!!!!!!!!!!!!!!!!!!!!
    ! residual water content (theta_r)
    !!!!!!!!!!!!!!!!!!!!!!!!!
    
      parchar = 'read_vg_theta_r_file'
      parfind = ' '
      Richards_File = ' '
      CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,Richards_FileFormat)
      
      IF (parfind /= ' ') THEN
        Richards_File = dumstring
        CALL stringlen(Richards_File,ls)
        WRITE(*,*) ' Reading vg_theta_r parameter for the Richards equation from file: ',Richards_File(1:ls)
        
        INQUIRE(FILE=Richards_File,EXIST=ext)
        IF (.NOT. ext) THEN
          CALL stringlen(Richards_File,ls)
          WRITE(*,*)
          WRITE(*,*) ' The file for vg_theta_r parameter is not found: ', Richards_File(1:ls)
          WRITE(*,*)
          READ(*,*)
          STOP
        ELSE
          OPEN(UNIT=52,FILE=Richards_File,STATUS='OLD',ERR=6001)
          FileTemp = Richards_File
          CALL stringlen(FileTemp,FileNameLength)
          IF (Richards_FileFormat == 'SingleColumn') THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 1,nx
                  READ(52,*,END=1020) VGM_parameters%theta_r(jx,jy,jz)
                END DO
              END DO
            END DO
              
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' vg_theta_r file format not recognized'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
          CLOSE(UNIT=52)
        
        END IF
      ELSE  
        parfind = ' '
        parchar = 'vg_theta_r'
        CALL read_vanGenuchten_parameters(nout,parchar,parfind,nx,ny,nz,nzones_VG_params,VG_error)
        IF (parfind /= ' ') THEN
        
          IF (VG_error == 1) THEN
            WRITE(*,*)
            WRITE(*,*) ' Error in reading van Genuchten parameters for ', parchar
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
      
          VGM_parameters%theta_r = VG_params_zone(0)
      
          IF (nzones_VG_params > 0) THEN
            DO l = 1,nzones_VG_params
              DO jz = jzz_VG_params_lo(l),jzz_VG_params_hi(l)
                DO jy = jyy_VG_params_lo(l),jyy_VG_params_hi(l)
                  DO jx = jxx_VG_params_lo(l),jxx_VG_params_hi(l)
                    VGM_parameters%theta_r(jx,jy,jz) = VG_params_zone(l)
                  END DO
                END DO
              END DO
            END DO
          END IF
        
          ! reset
          nzones_VG_params = 0
          VG_params_zone = 0.0
        
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' information on vg_theta_r is not provided'
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
      END IF
      
      ! fill ghost cells
      text = 'VG_theta_r'
      lowX = LBOUND(VGM_parameters%theta_r,1)
      lowY = LBOUND(VGM_parameters%theta_r,2)
      lowZ = LBOUND(VGM_parameters%theta_r,3)
      highX = UBOUND(VGM_parameters%theta_r,1)
      highY = UBOUND(VGM_parameters%theta_r,2)
      highZ = UBOUND(VGM_parameters%theta_r,3)
      call GhostCells_Richards(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,VGM_parameters%theta_r,TEXT)
    
      ! the input value is actually residual saturation, convert it to residual water content
      IF (Richards_Options%theta_r_is_S_r) THEN
        VGM_parameters%theta_r = VGM_parameters%theta_r*VGM_parameters%theta_s
      END IF  

          END BLOCK blk_theta_r_field
          
          blk_alpha_field: BLOCK
    !!!!!!!!!!!!!!!!!!!!!!!!!
    ! alpha parameter in the van Genuchten model
    !!!!!!!!!!!!!!!!!!!!!!!!!
      parchar = 'read_vg_alpha_file'
      parfind = ' '
      Richards_File = ' '
      CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,Richards_FileFormat)
      
      IF (parfind /= ' ') THEN
        Richards_File = dumstring
        CALL stringlen(Richards_File,ls)
        WRITE(*,*) ' Reading vg_alpha parameter for the Richards equation from file: ',Richards_File(1:ls)
        
        INQUIRE(FILE=Richards_File,EXIST=ext)
        IF (.NOT. ext) THEN
          CALL stringlen(Richards_File,ls)
          WRITE(*,*)
          WRITE(*,*) ' The file for vg_alpha parameter is not found: ', Richards_File(1:ls)
          WRITE(*,*)
          READ(*,*)
          STOP
        ELSE
          OPEN(UNIT=52,FILE=Richards_File,STATUS='OLD',ERR=6001)
          FileTemp = Richards_File
          CALL stringlen(FileTemp,FileNameLength)
          IF (Richards_FileFormat == 'SingleColumn') THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 1,nx
                  READ(52,*,END=1020) VGM_parameters%alpha(jx,jy,jz)
                END DO
              END DO
            END DO
              
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' vg_alpha file format not recognized'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
          CLOSE(UNIT=52)
        
        END IF
      ELSE  
        parfind = ' '
        parchar = 'vg_alpha'
        CALL read_vanGenuchten_parameters(nout,parchar,parfind,nx,ny,nz,nzones_VG_params,VG_error)
        IF (parfind /= ' ') THEN
        
          IF (VG_error == 1) THEN
            WRITE(*,*)
            WRITE(*,*) ' Error in reading van Genuchten parameters for ', parchar
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
      
          VGM_parameters%alpha = VG_params_zone(0)
      
          IF (nzones_VG_params > 0) THEN
            DO l = 1,nzones_VG_params
              DO jz = jzz_VG_params_lo(l),jzz_VG_params_hi(l)
                DO jy = jyy_VG_params_lo(l),jyy_VG_params_hi(l)
                  DO jx = jxx_VG_params_lo(l),jxx_VG_params_hi(l)
                    VGM_parameters%alpha(jx,jy,jz) = VG_params_zone(l)
                  END DO
                END DO
              END DO
            END DO
          END IF
        
          ! reset
          nzones_VG_params = 0
          VG_params_zone = 0.0
        
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' information on vg_alpha is not provided'
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
      END IF
    
      ! fill ghost cells
      text = 'VG_alpha'
      lowX = LBOUND(VGM_parameters%alpha,1)
      lowY = LBOUND(VGM_parameters%alpha,2)
      lowZ = LBOUND(VGM_parameters%alpha,3)
      highX = UBOUND(VGM_parameters%alpha,1)
      highY = UBOUND(VGM_parameters%alpha,2)
      highZ = UBOUND(VGM_parameters%alpha,3)
      call GhostCells_Richards(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,VGM_parameters%alpha,TEXT)
    
    ! convert unit
      VGM_parameters%alpha = VGM_parameters%alpha*dist_scale
    
      IF (.NOT. Richards_Options%psi_is_head) THEN
        VGM_parameters%alpha = VGM_parameters%alpha*rho_water*9.80665d0
      END IF
    
          END BLOCK blk_alpha_field
          
          blk_n_field: BLOCK
    !!!!!!!!!!!!!!!!!!!!!!!!!
    ! n parameter in the van Genuchten model
    !!!!!!!!!!!!!!!!!!!!!!!!!
    
      parchar = 'read_vg_n_file'
      parfind = ' '
      Richards_File = ' '
      CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,Richards_FileFormat)
      
      IF (parfind /= ' ') THEN
        Richards_File = dumstring
        CALL stringlen(Richards_File,ls)
        WRITE(*,*) ' Reading vg_n parameter for the Richards equation from file: ',Richards_File(1:ls)
        
        INQUIRE(FILE=Richards_File,EXIST=ext)
        IF (.NOT. ext) THEN
          CALL stringlen(Richards_File,ls)
          WRITE(*,*)
          WRITE(*,*) ' The file for vg_n parameter is not found: ', Richards_File(1:ls)
          WRITE(*,*)
          READ(*,*)
          STOP
        ELSE
          OPEN(UNIT=52,FILE=Richards_File,STATUS='OLD',ERR=6001)
          FileTemp = Richards_File
          CALL stringlen(FileTemp,FileNameLength)
          IF (Richards_FileFormat == 'SingleColumn') THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 1,nx
                  READ(52,*,END=1020) VGM_parameters%n(jx,jy,jz)
                END DO
              END DO
            END DO
              
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' VG_n file format not recognized'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
          CLOSE(UNIT=52)
        
        END IF
        
      ELSE  
        parfind = ' '
        parchar = 'vg_n'
        CALL read_vanGenuchten_parameters(nout,parchar,parfind,nx,ny,nz,nzones_VG_params,VG_error)
        IF (parfind /= ' ') THEN
      
          IF (VG_error == 1) THEN
            WRITE(*,*)
            WRITE(*,*) ' Error in reading van Genuchten parameters for ', parchar
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
      
          VGM_parameters%n = VG_params_zone(0)
      
          IF (nzones_VG_params > 0) THEN
            DO l = 1,nzones_VG_params
              DO jz = jzz_VG_params_lo(l),jzz_VG_params_hi(l)
                DO jy = jyy_VG_params_lo(l),jyy_VG_params_hi(l)
                  DO jx = jxx_VG_params_lo(l),jxx_VG_params_hi(l)
                    VGM_parameters%n(jx,jy,jz) = VG_params_zone(l)
                  END DO
                END DO
              END DO
            END DO
          END IF
        
          ! reset
          nzones_VG_params = 0
          VG_params_zone = 0.0
        
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' information on vg_n is not provided'
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
      END IF
    
      ! fill ghost cells
      text = 'VG_n'
      lowX = LBOUND(VGM_parameters%n,1)
      lowY = LBOUND(VGM_parameters%n,2)
      lowZ = LBOUND(VGM_parameters%n,3)
      highX = UBOUND(VGM_parameters%n,1)
      highY = UBOUND(VGM_parameters%n,2)
      highZ = UBOUND(VGM_parameters%n,3)
      call GhostCells_Richards(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,VGM_parameters%n,TEXT)
        
      IF (.NOT. Richards_Options%vg_is_n) THEN
        ! the input value is actually the parameter m (m = 1 - 1/n), so convert it to n
        VGM_parameters%n = 1.0d0/(1.0d0 - VGM_parameters%n)
      END IF
      
      DEALLOCATE(VG_params_zone)
          END BLOCK blk_n_field
          
      DEALLOCATE(jxx_VG_params_lo)
      DEALLOCATE(jxx_VG_params_hi)
      DEALLOCATE(jyy_VG_params_lo)
      DEALLOCATE(jyy_VG_params_hi)
      DEALLOCATE(jzz_VG_params_lo)
      DEALLOCATE(jzz_VG_params_hi)
    
        END BLOCK blk_richards_hydraulics
    
    ! set boundary conditions for Richards solver
        blk_richards_boundary_conditions: BLOCK
      
      IF (Richards_Options%is_steady) THEN
        ! allocate derived type for boundary condition for each boundary face
        IF (ALLOCATED(Richards_BCs_steady)) THEN
          DEALLOCATE(Richards_BCs_steady)
        END IF
        ALLOCATE(Richards_BCs_steady(Richards_Base%n_bfaces))
      
        Richards_BCs_pointer => Richards_BCs_steady
      
        CALL RichardsReadBoundaryCondition(nout,nx,ny,nz,dist_scale,time_scale,Richards_BCs_pointer, .TRUE., BC_error)
        
        IF (BC_error == 1) THEN
          WRITE(*,*)
          WRITE(*,*) ' Pointer is not allocated when reading boundary condition input data for steady state Richards solver '
          WRITE(*,*)
          READ(*,*)
          STOP
        ELSE IF (BC_error == 2) THEN
          WRITE(*,*)
          WRITE(*,*) ' Error when reading boundary condition input data by zone for steady state Richards solver '
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
      END IF
      
      ! allocate derived type for boundary condition for each boundary face
      IF (ALLOCATED(Richards_BCs)) THEN
        DEALLOCATE(Richards_BCs)
      END IF
      ALLOCATE(Richards_BCs(Richards_Base%n_bfaces))
      
      Richards_BCs_pointer => Richards_BCs
      
      CALL RichardsReadBoundaryCondition(nout,nx,ny,nz,dist_scale,time_scale,Richards_BCs_pointer, .FALSE., BC_error)
      
      IF (BC_error == 1) THEN
        WRITE(*,*)
        WRITE(*,*) ' Pointer is not allocated when reading boundary condition input data for transient Richards solver '
        WRITE(*,*)
        READ(*,*)
        STOP
      ELSE IF (BC_error == 2) THEN
        WRITE(*,*)
        WRITE(*,*) ' Error when reading boundary condition input data by zone for transient Richards solver '
        WRITE(*,*)
        READ(*,*)
        STOP
      END IF
      
      ! set boundary faces where no chemical transport due to evaporation
      parchar = 'set_evaporation_boundary'
      parfind = ' '
      CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
      IF (parfind /= ' ') THEN
        Richards_Options%evaporation_boundary = .TRUE.
        CALL RichardsSetEvaporationBoundary(nout,nx,ny,nz,Richards_BCs_pointer, BC_error)
        IF (BC_error == 1) THEN
          WRITE(*,*)
          WRITE(*,*) ' Error when reading set_evaporation_boundary locations '
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
      END IF
      
        END BLOCK blk_richards_boundary_conditions
    
    ! read initial condition for the Richards solver
        blk_richards_initial_conditions: BLOCK
      parchar = 'read_richards_ic_file'
      parfind = ' '
      Richards_File = ' '
      CALL readFileName(nout,lchar,parchar,parfind,dumstring,section,Richards_FileFormat)
      
      IF (parfind /= ' ') THEN
        Richards_File = dumstring
        CALL stringlen(Richards_File,ls)
        WRITE(*,*) ' Reading the initial condition for the Richards equation from file: ',Richards_File(1:ls)
        
        INQUIRE(FILE=Richards_File,EXIST=ext)
        IF (.NOT. ext) THEN
          CALL stringlen(Richards_File,ls)
          WRITE(*,*)
          WRITE(*,*) ' Initial condition file not found Ricahrds solver: ', Richards_File(1:ls)
          WRITE(*,*)
          READ(*,*)
          STOP
        ELSE
          OPEN(UNIT=52,FILE=Richards_File,STATUS='OLD',ERR=6001)
          FileTemp = Richards_File
          CALL stringlen(FileTemp,FileNameLength)
          IF (Richards_FileFormat == 'SingleColumn') THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 1,nx
                  READ(52,*,END=1020) Richards_State%psi(jx,jy,jz)
                END DO
              END DO
            END DO
              
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' Richards Initial condition file format not recognized'
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
          CLOSE(UNIT=52)
        
        END IF
      ELSE
        WRITE(*,*) ' Constant initial condition is set for the Ricahrds solver. '
      
        parchar = 'richards_ic'
        parfind = ' '
        realjunk = 0.0
        CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
        IF (parfind == ' ') THEN
          IF (Richards_Options%is_steady) THEN
            WRITE(*,*) ' The initial condition was not found for the steady-state Richards solver in the input file. Set to zero water potential at all cells. '
            Richards_State%psi = 0.0d0
          
          ELSE
            WRITE(*,*)
            WRITE(*,*) ' Initial condition for the time-dependent Richards solver not found. '
            WRITE(*,*)
            READ(*,*)
            STOP
          END IF
        ELSE
          Richards_State%psi = realjunk
        END IF
      END IF
      
      ! fill ghost cells
      text = 'psi'
      lowX = LBOUND(Richards_State%psi,1)
      lowY = LBOUND(Richards_State%psi,2)
      lowZ = LBOUND(Richards_State%psi,3)
      highX = UBOUND(Richards_State%psi,1)
      highY = UBOUND(Richards_State%psi,2)
      highZ = UBOUND(Richards_State%psi,3)
      call GhostCells_Richards(nx,ny,nz,lowX,lowY,lowZ,highX,highY,highZ,Richards_State%psi,TEXT)
    
      ! the input value is in pressure [Pa], convert to pressure head [m]
      IF (.NOT. Richards_Options%psi_is_head) THEN
        Richards_State%psi = (Richards_State%psi - pressure_air)/(rho_water*9.80665d0)
      END IF
          
      ! convert unit
      Richards_State%psi= Richards_State%psi / dist_scale
            
      
        END BLOCK blk_richards_initial_conditions
        
      END IF richards_setup
    ! End of edit by Toshiyuki Bandai, 2024 Oct
    ! ********************************************

  END IF flow_if  ! End of block within which flow calculation parameters are read

END IF

IF (constant_gasflow) THEN
  WRITE(*,*)
  WRITE(*,*) ' Constant gas flow specified'
  readgasvelocity = .FALSE.
  WRITE(*,*)
ELSE

!  No constant gas flow field specified, so look for file read

  readgasvelocity = .false.
  CALL read_gasflowfile(nout,nx,ny,nz,constant_gasflow,  &
      qxgasinit,qygasinit,qzgasinit,gasvelocityfile,lfile,GasVelocityFileFormat)

  IF (gasvelocityfile /= ' ') THEN
    readgasvelocity = .true.
!!      WRITE(*,*)
!!      WRITE(*,*) ' Gas velocities to be read from file ',gasvelocityfile(1:lfile)
!!      WRITE(*,*)
  END IF

END IF

IF (constant_gasflow) THEN
    WRITE(*,*)
    WRITE(*,*) ' Constant gas flow specified'
    readgasvelocity = .FALSE.
    WRITE(*,*)
ELSE

  !  No constant gas flow field specified, so look for file read

    readgasvelocity = .false.
    CALL read_gasflowfile(nout,nx,ny,nz,constant_gasflow,  &
        qxgasinit,qygasinit,qzgasinit,gasvelocityfile,lfile,GasVelocityFileFormat)

    IF (gasvelocityfile /= ' ') THEN
      readgasvelocity = .true.
  !!      WRITE(*,*)
  !!      WRITE(*,*) ' Gas velocities to be read from file ',gasvelocityfile(1:lfile)
  !!      WRITE(*,*)

    END IF

END IF

  IF (CalculateFlow) THEN
    permxOld = permx
    permyOld = permy
    permzOld = permz
  END IF

ELSE     !!! No Flow Block Found
  
  WRITE(*,*)
  WRITE(*,*) ' No flow block found'
  readvelocity = .FALSE.
  readgasvelocity = .FALSE.
  WRITE(*,*) ' Assuming Darcy fluxes = 0'
  WRITE(*,*)
  qxinit = 0.0
  qyinit = 0.0
  qzinit = 0.0
  qxgasinit = 0.0
  qygasinit = 0.0
  qzgasinit = 0.0
  constant_flow = .TRUE.
  constant_gasflow = .TRUE.
  
END IF

!  If constant_flow = true, then use constant velocities and skip file read

IF (constant_flow) THEN
  WRITE(*,*)
  WRITE(*,*) '  Constant velocities have been specified'
  WRITE(*,*)
  WRITE(*,*) '  X Darcy velocity = ',qxinit
  WRITE(*,*) '  Y Darcy velocity = ',qyinit
  WRITE(*,*) '  Z Darcy velocity = ',qzinit
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) ' Constant velocities have been specified'
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  X Darcy velocity = ',qxinit
  WRITE(iunit2,*) '  Y Darcy velocity = ',qyinit
  WRITE(iunit2,*)

  !  Convert units if necessary (converting to years)

  qxinit = qxinit/(time_scale*dist_scale)
  qyinit = qyinit/(time_scale*dist_scale)
  qzinit = qzinit/(time_scale*dist_scale)

  qxmax = qxinit
  qx = qxinit

  qymax = qyinit
  qy = qyinit

  qzmax = qzinit
  qz = qzinit

END IF

IF (constant_gasflow) THEN
  WRITE(*,*)
  WRITE(*,*) '  Constant gas velocities have been specified'
  WRITE(*,*)
  WRITE(*,*) '  X gas flux  = ',qxgasinit
  WRITE(*,*) '  Y gas flux  = ',qygasinit
  WRITE(*,*) '  Z gas flux  = ',qzgasinit
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) ' Constant gas velocities have been specified'
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  X gas flux  = ',qxgasinit
  WRITE(iunit2,*) '  Y gas flux  = ',qygasinit
  WRITE(iunit2,*) '  Z gas flux  = ',qzgasinit
  WRITE(iunit2,*)

  !  Convert units if necessary (converting to years)

  qxgasinit = qxgasinit/(time_scale*dist_scale)
  qygasinit = qygasinit/(time_scale*dist_scale)
  qzgasinit = qzgasinit/(time_scale*dist_scale) 

  qxgas = qxgasinit
  qygas = qygasinit
  qzgas = qzgasinit
  
  !!! Hardwired for cylindrical meter-scale
  IF (nx == 37) THEN
    qygas = 0.0
    qzgas = 0.0
    do jy = 0,nx
      do jx = 29,nx
        qygas(jx,jy,1) = 0.0
      end do
    end do
  END IF

  
  
  
!!!  DO jy = 1,ny
!!!    DO jx = 0,nx
!!!      qxgas(jx,jy,1) = GasFlowFactorX(jx,jy,1)*qxgas(jx,jy,1)
!!!    END DO
!!!  END DO
!!!  DO jy = 0,ny
!!!    DO jx = 1,nx
!!!      qygas(jx,jy,1) = GasFlowFactorY(jx,jy,1)*qygas(jx,jy,1)
!!!    END DO
!!!  END DO
      

END IF


! Constant_flow = false, so read from file

IF (readvelocity) THEN
  CALL stringlen(velocityfile,lfile)
  WRITE(*,*)
  WRITE(*,*) '  Reading velocities from file: ',velocityfile(1:lfile)
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  Reading velocities from file: ',velocityfile(1:lfile)
  WRITE(iunit2,*)

  vxfile(1:lfile) = velocityfile(1:lfile)
  vxfile(lfile+1:lfile+3) = '.vx'
  INQUIRE(FILE=vxfile,EXIST=ext)
  IF (.NOT. ext) THEN
    WRITE(*,*)
    WRITE(*,*) ' X velocity file not found: ',vxfile(1:lfile+3)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  OPEN(UNIT=23,FILE=vxfile,STATUS='old',ERR=5001)

  FileTemp = vxfile
  CALL stringlen(FileTemp,FileNameLength)
  IF (VelocityFileFormat == 'ContinuousRead') THEN
    READ(23,*,END=1020) (((qx(jx,jy,jz),jx=0,nx),jy=1,ny),jz=1,nz)
  ELSE IF (VelocityFileFormat == 'SingleColumn') THEN
    DO jz = 1,nz
      DO jy = 1,ny
        DO jx= 0,nx
          READ(23,*,END=1020) qx(jx,jy,jz)
        END DO
      END DO
    END DO
  ELSE IF (VelocityFileFormat == 'FullForm') THEN
  !!    IF (ny > 1 .AND. nz > 1) THEN
      DO jz = 1,nz
        DO jy = 1,ny
          DO jx= 0,nx
            READ(23,*,END=1020) xdum,ydum,zdum,qx(jx,jy,jz)
          END DO
        END DO
      END DO
  ELSE IF (VelocityFileFormat == 'Unformatted') THEN
    READ(23,END=1020) qx
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' X Velocity file format not recognized'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  CLOSE(UNIT=23,STATUS='keep')

  IF (ny /= 1) THEN
    vyfile(1:lfile) = velocityfile(1:lfile)
    vyfile(lfile+1:lfile+3) = '.vy'
    INQUIRE(FILE=vyfile,EXIST=ext)
    IF (.NOT. ext) THEN
      WRITE(*,*)
      WRITE(*,*) ' Y velocity file not found: ',vyfile(1:lfile+3)
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    OPEN(UNIT=23,FILE=vyfile,STATUS='old',ERR=5002)
    FileTemp = vyfile
    CALL stringlen(FileTemp,FileNameLength)
    IF (VelocityFileFormat == 'ContinuousRead') THEN
      READ(23,*,END=1020) (((qy(jx,jy,jz),jx=1,nx),jy=0,ny),jz=1,nz)
    ELSE IF (VelocityFileFormat == 'SingleColumn') THEN
      DO jz = 1,nz
        DO jy = 0,ny
          DO jx= 1,nx
            READ(23,*,END=1020) qy(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (VelocityFileFormat == 'FullForm') THEN
      IF (ny > 1 .AND. nz > 1) THEN
        DO jz = 1,nz
          DO jy = 0,ny
            DO jx= 1,nx
              READ(23,*,END=1020) xdum,ydum,zdum,qy(jx,jy,jz)
            END DO
          END DO
        END DO
      ELSE IF (ny > 1 .AND. nz == 1) THEN
        jz = 1
        DO jy = 0,ny
          DO jx= 1,nx
            READ(23,*,END=1020) xdum,ydum,qy(jx,jy,jz)
          END DO
        END DO
      ELSE
        CONTINUE
      END IF
    ELSE IF (VelocityFileFormat == 'Unformatted') THEN
      READ(23,END=1020) qy
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Y Velocity file format not recognized'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    CLOSE(UNIT=23,STATUS='keep')
  END IF     !!  End of IF block for reading Y velocities

  IF (nz /= 1) THEN
    vzfile(1:lfile) = velocityfile(1:lfile)
    vzfile(lfile+1:lfile+3) = '.vz'
    INQUIRE(FILE=vzfile,EXIST=ext)
    IF (.NOT. ext) THEN
      WRITE(*,*)
      WRITE(*,*) ' Z velocity file not found: ',vzfile(1:lfile+3)
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    OPEN(UNIT=23,FILE=vzfile,STATUS='old',ERR=5003)

    FileTemp = vzfile
    CALL stringlen(FileTemp,FileNameLength)
    IF (VelocityFileFormat == 'ContinuousRead') THEN
      READ(23,*,END=1020) (((qz(jx,jy,jz),jx=1,nx),jy=1,ny),jz=0,nz)
    ELSE IF (VelocityFileFormat == 'SingleColumn') THEN
      DO jz = 0,nz
        DO jy = 1,ny
          DO jx= 1,nx
            READ(23,*,END=1020) qz(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (VelocityFileFormat == 'FullForm') THEN
      IF (ny > 1 .AND. nz > 1) THEN
        DO jz = 0,nz
          DO jy = 1,ny
            DO jx= 1,nx
              READ(23,*,END=1020) xdum,ydum,zdum,qz(jx,jy,jz)
            END DO
          END DO
        END DO
      ELSE
        CONTINUE
      END IF
    ELSE IF (VelocityFileFormat == 'Unformatted') THEN
      READ(23,END=1020) qz
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Z Velocity file format not recognized'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    CLOSE(UNIT=23,STATUS='keep')
  END IF   !!  End of IF block for Z velocity

  GO TO 5004

  5001   WRITE(*,*) ' Error opening X velocity file: STOP'
  READ(*,*)
  STOP
  5002   WRITE(*,*) ' Error opening Y velocity file: STOP'
  READ(*,*)
  STOP
  5003   WRITE(*,*) ' Error opening Z velocity file: STOP'
  READ(*,*)
  STOP

  5004   CONTINUE

  qx = qx/(time_scale*dist_scale)
  qxmax = MAXVAL(qx)

  qy = qy/(time_scale*dist_scale)
  qymax = MAXVAL(qy)

  qz = qz/(time_scale*dist_scale)
  qzmax = MAXVAL(qz)


END IF   ! End of block for file read of velocities


WRITE(*,*)
!!WRITE(*,*) '  Maximum X velocity (m/yr) = ',qxmax
!!WRITE(*,*) '  Maximum Y velocity (m/yr) = ',qymax
!!WRITE(*,*) '  Maximum Z velocity (m/yr) = ',qzmax
WRITE(*,*)
WRITE(iunit2,*)
!!WRITE(iunit2,*) '  Maximum X velocity (m/yr) = ',qxmax
!!WRITE(iunit2,*) '  Maximum Y velocity (m/yr) = ',qymax
!!WRITE(iunit2,*) '  Maximum Z velocity (m/yr) = ',qzmax
WRITE(iunit2,*)


! Constant_gasflow = false, so read from file

IF (readgasvelocity) THEN
  
  call stringlen(gasvelocityfile,lfile)
  WRITE(*,*)
  WRITE(*,*) '  Reading gas velocities from file: ',gasvelocityfile(1:lfile)
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  Reading gas velocities from file: ',gasvelocityfile(1:lfile)
  WRITE(iunit2,*)

  vxfile = ' '
  vyfile = ' '
  vzfile = ' '

  vxfile(1:lfile) = gasvelocityfile(1:lfile)
  vxfile(lfile+1:lfile+3) = '.vx'
  INQUIRE(FILE=vxfile,EXIST=ext)
  IF (.NOT. ext) THEN
    WRITE(*,*)
    WRITE(*,*) ' X gas velocity file not found: ',vxfile(1:lfile+3)
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  OPEN(UNIT=23,FILE=vxfile,STATUS='old',ERR=7001)

  FileTemp = vxfile
  CALL stringlen(FileTemp,FileNameLength)
  IF (GasVelocityFileFormat == 'ContinuousRead') THEN
    READ(23,*,END=1020) (((qxgas(jx,jy,jz),jx=0,nx),jy=1,ny),jz=1,nz)
  ELSE IF (GasVelocityFileFormat == 'SingleColumn') THEN
    DO jz = 1,nz
      DO jy = 1,ny
        DO jx= 0,nx
          READ(23,*,END=1020) qxgas(jx,jy,jz)
        END DO
      END DO
    END DO
  ELSE IF (GasVelocityFileFormat == 'FullForm') THEN
    IF (ny > 1 .AND. nz > 1) THEN
      DO jz = 1,nz
        DO jy = 1,ny
          DO jx= 0,nx
            READ(23,*,END=1020) xdum,ydum,zdum,qxgas(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (ny > 1 .AND. nz == 1) THEN
      jz = 1
      DO jy = 1,ny
        DO jx= 0,nx
          READ(23,*,END=1020) xdum,ydum,qxgas(jx,jy,jz)
        END DO
      END DO
    ELSE
      jz = 1
      jy = 1
      DO jx= 0,nx
        READ(23,*,END=1020) xdum,qxgas(jx,jy,jz)
      END DO
    END IF
  ELSE IF (GasVelocityFileFormat == 'Unformatted') THEN
    READ(23,END=1020) qxgas
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' X Gas Velocity file format not recognized'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF

  CLOSE(UNIT=23,STATUS='keep')

  IF (ny /= 1) THEN
    vyfile(1:lfile) = gasvelocityfile(1:lfile)
    vyfile(lfile+1:lfile+3) = '.vy'
    INQUIRE(FILE=vyfile,EXIST=ext)
    IF (.NOT. ext) THEN
      WRITE(*,*)
      WRITE(*,*) ' Y gas velocity file not found: ',vyfile(1:lfile+3)
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    OPEN(UNIT=23,FILE=vyfile,STATUS='old',ERR=7002)
    FileTemp = vyfile
    CALL stringlen(FileTemp,FileNameLength)
    IF (GasVelocityFileFormat == 'ContinuousRead') THEN
      READ(23,*,END=1020) (((qygas(jx,jy,jz),jx=1,nx),jy=0,ny),jz=1,nz)
    ELSE IF (GasVelocityFileFormat == 'SingleColumn') THEN
      DO jz = 1,nz
        DO jy = 0,ny
          DO jx= 1,nx
            READ(23,*,END=1020) qygas(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (GasVelocityFileFormat == 'FullForm') THEN
      IF (ny > 1 .AND. nz > 1) THEN
        DO jz = 1,nz
          DO jy = 0,ny
            DO jx= 1,nx
              READ(23,*,END=1020) xdum,ydum,zdum,qygas(jx,jy,jz)
            END DO
          END DO
        END DO
      ELSE IF (ny > 1 .AND. nz == 1) THEN
        jz = 1
        DO jy = 0,ny
          DO jx= 1,nx
            READ(23,*,END=1020) xdum,ydum,qygas(jx,jy,jz)
          END DO
        END DO
      ELSE
        CONTINUE
      END IF
    ELSE IF (GasVelocityFileFormat == 'Unformatted') THEN
      READ(23,END=1020) qygas
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Y Velocity file format not recognized'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    CLOSE(UNIT=23,STATUS='keep')
  END IF     !!  End of IF block for reading Y velocities

  IF (nz /= 1) THEN
    vzfile(1:lfile) = gasvelocityfile(1:lfile)
    vzfile(lfile+1:lfile+3) = '.vz'
    INQUIRE(FILE=vzfile,EXIST=ext)
    IF (.NOT. ext) THEN
      WRITE(*,*)
      WRITE(*,*) ' Z velocity file not found: ',vzfile(1:lfile+3)
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    OPEN(UNIT=23,FILE=vzfile,STATUS='old',ERR=7003)

    FileTemp = vzfile
    CALL stringlen(FileTemp,FileNameLength)
    IF (GasVelocityFileFormat == 'ContinuousRead') THEN
      READ(23,*,END=1020) (((qzgas(jx,jy,jz),jx=1,nx),jy=1,ny),jz=0,nz)
    ELSE IF (GasVelocityFileFormat == 'SingleColumn') THEN
      DO jz = 0,nz
        DO jy = 1,ny
          DO jx= 1,nx
            READ(23,*,END=1020) qzgas(jx,jy,jz)
          END DO
        END DO
      END DO
    ELSE IF (GasVelocityFileFormat == 'FullForm') THEN
      IF (ny > 1 .AND. nz > 1) THEN
        DO jz = 0,nz
          DO jy = 1,ny
            DO jx= 1,nx
              READ(23,*,END=1020) xdum,ydum,zdum,qzgas(jx,jy,jz)
            END DO
          END DO
        END DO
      ELSE
        CONTINUE
      END IF
    ELSE IF (GasVelocityFileFormat == 'Unformatted') THEN
      READ(23,END=1020) qzgas
    ELSE
      WRITE(*,*)
      WRITE(*,*) ' Z gas velocity file format not recognized'
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    CLOSE(UNIT=23,STATUS='keep')

  END IF   !!  End of IF block for Z velocity

  GO TO 7004

  7001   WRITE(*,*) ' Error opening X gas velocity file: STOP'
  READ(*,*)
  STOP
  7002   WRITE(*,*) ' Error opening Y gas velocity file: STOP'
  READ(*,*)
  STOP
  7003   WRITE(*,*) ' Error opening Z gas velocity file: STOP'
  READ(*,*)
  STOP

  7004   CONTINUE

  qxgas = qxgas/(time_scale*dist_scale)
  qygas = qygas/(time_scale*dist_scale)
  qzgas = qzgas/(time_scale*dist_scale)

END IF   ! End of block for file read of velocities

time_scale = 1.0d0
dist_scale = 1.0d0

!  *****************EROSION/BURIAL BLOCK***********************

ierode = 0
erodex = 0.0d0
erodey = 0.0d0

IF (ALLOCATED(FluidBuryX)) THEN
  DEALLOCATE(FluidBuryX)
  ALLOCATE(FluidBuryX(0:nx))
ELSE
  ALLOCATE(FluidBuryX(0:nx))
END IF

IF (ALLOCATED(FluidBuryY)) THEN
  DEALLOCATE(FluidBuryY)
  ALLOCATE(FluidBuryY(0:ny))
ELSE
  ALLOCATE(FluidBuryY(0:ny))
END IF

IF (ALLOCATED(SolidBuryX)) THEN
  DEALLOCATE(SolidBuryX)
  ALLOCATE(SolidBuryX(0:nx))
ELSE
  ALLOCATE(SolidBuryX(0:nx))
END IF

IF (ALLOCATED(SolidBuryY)) THEN
  DEALLOCATE(SolidBuryY)
  ALLOCATE(SolidBuryY(0:ny))
ELSE
  ALLOCATE(SolidBuryY(0:ny))
END IF

FluidBuryX = 0.0
FluidBuryY = 0.0
SolidBuryX = 0.0
SolidBuryY = 0.0

section = 'erosion/burial'
CALL readblock(nin,nout,section,found,ncount)

IF (found) THEN
  WRITE(*,*)
  WRITE(*,*) ' Erosion/burial block found'
  WRITE(*,*)


  CALL units_time(nout,section,time_scale)
  CALL units_distance(nout,section,dist_scale)

  !  Look for file containing fluid burial rates

  BurialFile = ' '
  readburial = .false.
  CALL read_burialfile(nout,nx,ny,nz,BurialFile,lfile,ierode,BurialFileFormat)

  IF (BurialFile /= ' ') THEN
    readburial = .true.
  END IF

  IF (.NOT. readburial) THEN

    CALL read_erosion(nout,erodex,erodey)

    erodex = erodex/(time_scale*dist_scale)
    erodey = erodey/(time_scale*dist_scale)

    SolidBuryX = erodex
    SolidBuryY = erodey

    NoFluidBury = .TRUE.

    IF (NoFluidBury) THEN
      FluidBuryX = 0.0D0
      FluidBuryY = 0.0D0
    ELSE
      FluidBuryX = erodex
      FluidBuryY = erodey
    END IF

    IF (erodex == 0.0 .AND. erodey == 0.0) THEN
      ierode = 0
    ELSE
      ierode = 1
    END IF

  ELSE

    ierode = 1

    WRITE(*,*)
    WRITE(*,*) '  Reading fluid and solid burial rates from file: ',BurialFile(1:lfile)
    WRITE(*,*)
    WRITE(iunit2,*)
    WRITE(iunit2,*) '  Reading fluid and solid burial rates from file: ',BurialFile(1:lfile)
    WRITE(iunit2,*)

    INQUIRE(FILE=BurialFile,EXIST=ext)
    IF (.NOT. ext) THEN
      CALL stringlen(BurialFile,ls)
      WRITE(*,*)
      WRITE(*,*) ' Solid/fluid burial file not found: ', BurialFile(1:ls)
      WRITE(*,*)
      READ(*,*)
      STOP
    END IF
    OPEN(UNIT=52,FILE=BurialFile,STATUS='old',ERR=5015)
    FileTemp = BurialFile
    CALL stringlen(FileTemp,FileNameLength)
  !!   ********************************************************
  IF (BurialFileFormat == 'ContinuousRead') THEN
    WRITE(*,*)
    WRITE(*,*) ' Only column format allowed for burial/erosion rate format'
    WRITE(*,*)
    READ(*,*)
    STOP
  ELSE IF (BurialFileFormat == 'SingleColumn') THEN
    DO jx= 0,nx
      READ(52,*,END=1020) FluidBuryX(jx),SolidBuryX(jx)
    END DO
  ELSE IF (BurialFileFormat == 'FullForm') THEN
    DO jx= 0,nx
      READ(52,*,END=1020) xdum,FluidBuryX(jx),SolidBuryX(jx)
    END DO
  ELSE IF (BurialFileFormat == 'Unformatted') THEN
    READ(52,END=1020) FluidBuryX
    READ(52,END=1020) SolidBuryX
  ELSE
    WRITE(*,*)
    WRITE(*,*) ' Burial file format not recognized'
    WRITE(*,*)
    READ(*,*)
    STOP
  END IF
  !!   ********************************************************

    CLOSE(UNIT=52,STATUS='keep')

  !!  For now, set burial/erosion rates in Y direction to 0

    FluidBuryY = 0.0
    SolidBuryY = 0.0

    FluidBuryX = FluidBuryX/(time_scale*dist_scale)
    FluidBuryY = FluidBuryY/(time_scale*dist_scale)
    SolidBuryX = SolidBuryX/(time_scale*dist_scale)
    SolidBuryY = SolidBuryY/(time_scale*dist_scale)

    GOTO 5016

    5015   WRITE(*,*) ' Error opening burial/erosion file: STOP'
    READ(*,*)
    STOP

    5016 CONTINUE

  ENDIF

  dist_scale = 1.0d0
  time_scale = 1.0d0

END IF

!!!  For erosion and burial, transport mineral/solid properties

!!!IF (GIMRT .AND. ierode == 1) THEN

IF (ALLOCATED(areainByGrid)) THEN
  DEALLOCATE(areainByGrid)
END IF
ALLOCATE(areainByGrid(nrct,0:nx+1,0:ny+1,0:nz+1))

IF (ALLOCATED(volinByGrid)) THEN
  DEALLOCATE(volinByGrid)
END IF
ALLOCATE(volinByGrid(nrct,0:nx+1,0:ny+1,0:nz+1))

DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx

      !!    Map mineral parameters by Condition to grid
      DO k = 1,nrct
        jpoint = jinit(jx,jy,jz)
        IF (mineralFromFile(k)) THEN
          ! Retain the SSA already read or derived by read_mineralfile.
          areainByGrid(k,jx,jy,jz) = area(k,jx,jy,jz)
          volinByGrid(k,jx,jy,jz) = volfx(k,jx,jy,jz)
        ELSE
          ! Mineral not imported: use the condition-based values as before.
          specificByGrid(k,jx,jy,jz) = specific(k,jpoint)
          areainByGrid(k,jx,jy,jz) = areain(k,jpoint)
          volinByGrid(k,jx,jy,jz) = volin(k,jpoint)
        END IF
      END DO

    END DO
  END DO
END DO

DEALLOCATE(mineralFromFile)

!!  Now the boundaries, if NX > 1
IF (nx > 1 .AND. jinit(0,1,1) /= 0 .AND. jinit(nx+1,1,1) /=0) THEN

  DO k = 1,nrct

    jPoint = jinit(0,1,1)
    specificByGrid(k,0,1,1) = specific(k,jPoint)
    areainByGrid(k,0,1,1) = areain(k,jpoint)
    volinByGrid(k,0,1,1) = volin(k,jpoint)
    area(k,0,1,1) = areain(k,jpoint)

    jPoint = jinit(nx+1,1,1)
    specificByGrid(k,nx+1,1,1) = specific(k,jPoint)
    areainByGrid(k,nx+1,1,1) = areain(k,jpoint)
    volinByGrid(k,nx+1,1,1) = volin(k,jpoint)
    area(k,nx+1,1,1) = areain(k,jpoint)

  END DO

END IF

!  *****************TRANSPORT BLOCK***********************

section = 'transport'
CALL readblock(nin,nout,section,found,ncount)

!*****************
!Stolze Lucien, June 23, load parameters specific to eastriver simulations
east_river = .FALSE.                  
parchar = 'east_river'
parfind = ' '
CALL read_eastriver(nin,nx,ny,nz)
!***********************
!Stolze Lucien, June 23, choose if solutes are extracted via transpiration (not used for now)
transpisoluteflux = .FALSE.
parchar = 'transpisoluteflux'
parfind = ' '
CALL read_logical(nout,lchar,parchar,parfind,transpisoluteflux)
!*****************

formation = 1.0d0
uli = 1.0d0
dcoeff = 0.d0
dgas = 0.d0
anisotropyY = 1.0d0
!!!anisotropyZ = 1.0d0

UseThresholdPorosity = .FALSE.
MillingtonQuirk = .FALSE.
TortuosityOption = 'none'

IF (ALLOCATED(tortuosity)) THEN
  DEALLOCATE(tortuosity)
  ALLOCATE(tortuosity(nx,ny,nz))
ELSE
  ALLOCATE(tortuosity(nx,ny,nz))
END IF

!!! Set tortuosity = 1.0 as default case
tortuosity = 1.0d0

IF (ALLOCATED(anisotropyZ)) THEN
  DEALLOCATE(anisotropyZ)
  ALLOCATE(anisotropyZ(nx,ny,nz))
ELSE
  ALLOCATE(anisotropyZ(nx,ny,nz))
END IF

anisotropyZ = 1.0d0

!!! Following is ONLY for MontTerri simulations
IF (MontTerri) THEN

  DO jz = 1,nz
    DO jy = 1,ny
      DO jx= 1,nx
             
        IF (jinit(jx,jy,jz) == 7) THEN    
          anisotropyZ(jx,jy,jz) = 3.0   
          tortuosity(jx,jy,jz) =  0.07  
        ELSE IF (jinit(jx,jy,jz) == 6) THEN    
          anisotropyZ(jx,jy,jz) = 3.0   
          tortuosity(jx,jy,jz) =  0.14   
        ELSE IF (jinit(jx,jy,jz) == 5 ) THEN
          anisotropyZ(jx,jy,jz) = 3.0
          tortuosity(jx,jy,jz) =  0.14
        ELSE IF (jinit(jx,jy,jz) == 4 ) THEN
          anisotropyZ(jx,jy,jz) = 1.0
          tortuosity(jx,jy,jz) =  0.05
        ELSE IF (jinit(jx,jy,jz) == 3 ) THEN
          anisotropyZ(jx,jy,jz) = 1.0
          tortuosity(jx,jy,jz) =  0.05
        ELSE IF (jinit(jx,jy,jz) == 2 ) THEN
          anisotropyZ(jx,jy,jz) = 1.0
          tortuosity(jx,jy,jz) =  1.0E-10
        ELSE
          anisotropyZ(jx,jy,jz) = 1.0   !!! CT:
          tortuosity(jx,jy,jz) =  10.0  !!! CT:
        END IF

      END DO
    END DO
  END DO
  
  jz = 0
  DO jy = 1,ny
    DO jx= 1,nx             
      tortuosity(jx,jy,jz) =  0.0
    END DO
  END DO
  
  jz = nz+1
  DO jy = 1,ny
    DO jx= 1,nx             
      tortuosity(jx,jy,jz) =  0.0
    END DO
  END DO
  
  jy = 0
  DO jz = 1,nz
    DO jx= 1,nx             
      tortuosity(jx,jy,jz) =  0.0
    END DO
  END DO
  
  jy = ny+1
  DO jz = 1,nz
    DO jx= 1,nx             
      tortuosity(jx,jy,jz) =  0.0
    END DO
  END DO
  
  jx = 0
  DO jz = 1,nz
    DO jy= 1,ny             
      tortuosity(jx,jy,jz) =  0.0
    END DO
  END DO
  
  jx = nx+1
  DO jz = 1,nz
    DO jy= 1,ny             
      tortuosity(jx,jy,jz) =  0.0
    END DO
  END DO
  
!!! 1: Chamber
!!! 2: Not in Chamber
!!! 3: Cement
!!! 4: Skin
!!! 5: Outer disturbed zone
!!! 6: Inner disturbed zone
!!! 7: Opalinus Clay (OPA)    
  
END IF      !!! End MontTerri simulations

IF (FOUND) THEN

  WRITE(*,*)
  WRITE(*,*) ' Transport block found'
  WRITE(*,*)

  IF (nx == 1 .OR. nx == 2) THEN
    WRITE(*,*)
    WRITE(*,*) ' Need at least 3 grid cells for transport'
    WRITE(*,*)
    STOP
  END IF

  CALL units_time(nout,section,time_scale)
  CALL units_distance(nout,section,dist_scale)

  CALL read_diffusion(nout,nx,ny,nz)
  IF (uli /= 1.0d0) THEN
    MillingtonQuirk = .FALSE.
  END IF

  DO ik = 1,ncomp+nspec
    IF (idiffus == 0) THEN
      d_sp(ik) = dzero
    ELSE
      d_sp(ik) = dcoeff
    END IF
  END DO

  CALL read_gasdiffusion(nout,nx,ny,nz)

  CALL read_speciesdiffusion(nout,ncomp,nspec,ndiff)

  IF (ndiff >= 1) THEN
    species_diffusion = .TRUE.
  ELSE
    species_diffusion = .FALSE.
  END IF

  IF (species_diffusion .AND. nsurf > 0) THEN
    WRITE(*,*)
    WRITE(*,*) ' --Combined use of a surface complexation model (not electrically balanced) and '
    WRITE(*,*) ' --electrochemical migration (species-specific diffusion) not recommended.'
    WRITE(*,*) ' --Aqueous phase needs to be electrically neutral'
    WRITE(*,*) ' --ABORTING RUN'
    WRITE(*,*)
  !!!    READ(*,*)
  !!!    STOP
  END IF

  CALL read_dispersion(nout,nx,ny,nz,alfl,alft)

  alfl = alfl/dist_scale
  alft = alft/dist_scale

  !  Convert units if necessary (converting to years and meters)

  dcoeff = dcoeff/(time_scale*dist_scale*dist_scale)
  dzero = dzero/(time_scale*dist_scale*dist_scale)
  dgas = dgas/(time_scale*dist_scale*dist_scale)

  DO ik = 1,ncomp+nspec
    d_sp(ik) = d_sp(ik)/(time_scale*dist_scale*dist_scale)
  END DO

  time_scale = 1.0d0
  dist_scale = 1.0d0

  !!  Section on tortuosity

  constant_tortuosity = .FALSE.                  !!  Treat this as false for default, since setting of this to true will disable other "tortuosity" options
  call read_ConstantTortuosity(nout,nx,ny,nz,constant_tortuosity,TortuosityConstant,TortuosityOption)

  IF (constant_tortuosity) THEN
    
    WRITE(*,*)
    WRITE(*,*) ' Constant tortuosity option specified'
    WRITE(*,*)
    tortuosity = TortuosityConstant
    WRITE(*,*) ' Default tortuosity = ', TortuosityConstant
    
!!! If tortuosity is set, then do NOT use Millington-Quirk
    MillingtonQuirk = .FALSE.
    
  ELSE

  ! No constant tortuosity specified, so look for file read or for tortuosity set by zones

    TortuosityFile = ' '
    ReadTortuosity = .FALSE.
    CALL read_TortuosityFile(nout,nx,ny,nz,constant_tortuosity,TortuosityFile,lfile,TortuosityFileFormat)

    IF (TortuosityFile == ' ') THEN
      ReadTortuosity = .FALSE.
    ELSE
      ReadTortuosity = .TRUE.
    END IF

!!! Reading tortuosity zones directly from input file
    IF (.NOT. ReadTortuosity) THEN    !!! No file read of tortuosity, so look for tortuosity zones

      ALLOCATE(TortuosityZone(0:mperm))

      TortuosityZone = 0.0d0

      ALLOCATE(jxxTortuosity_lo(mperm))
      ALLOCATE(jxxTortuosity_hi(mperm))
      ALLOCATE(jyyTortuosity_lo(mperm))
      ALLOCATE(jyyTortuosity_hi(mperm))
      ALLOCATE(jzzTortuosity_lo(mperm))
      ALLOCATE(jzzTortuosity_hi(mperm))

      CALL read_TortuosityByZone(nout,nx,ny,nz)

!!!   First, initialize the tortuosity to default tortuosity (TortuosityZone(0))

      IF ( nTortuosityZone == 0 ) THEN
        MillingtonQuirk = .FALSE.
        tortuosity = TortuosityZone(0)     !!! Should be set = 1.0 in "read_TortuosityByZone"
        
      ELSE             !!!  Tortuosity heterogeneity [nTurtuosityZone > 0]set via multiple tortuosity zones, 
                       !!!  so do NOT use Millington-Quirk
          
        MillingtonQuirk = .FALSE.
        Tortuosity = TortuosityZone(0)

  !!!   Next, initialize tortuosity from various zones

        DO l = 1,nTortuosityZone
          DO jz = jzzTortuosity_lo(l),jzzTortuosity_hi(l)
            DO jy = jyyTortuosity_lo(l),jyyTortuosity_hi(l)
              DO jx = jxxTortuosity_lo(l),jxxTortuosity_hi(l)
                Tortuosity(jx,jy,jz) = TortuosityZone(l)
              END DO
            END DO
          END DO
        END DO
          
      END IF
        
      DEALLOCATE(TortuosityZone)
      DEALLOCATE(jxxTortuosity_lo)
      DEALLOCATE(jxxTortuosity_hi)
      DEALLOCATE(jyyTortuosity_lo)
      DEALLOCATE(jyyTortuosity_hi)
      DEALLOCATE(jzzTortuosity_lo)
      DEALLOCATE(jzzTortuosity_hi)

    ELSE                             !!  Otherwise, read from tortuosity file

      IF (TortuosityFile /= ' ') THEN
        INQUIRE(FILE=TortuosityFile,EXIST=ext)
        IF (.NOT. ext) THEN
          CALL stringlen(TortuosityFile,ls)
          WRITE(*,*)
          WRITE(*,*) ' Tortuosity file not found: ', TortuosityFile(1:ls)
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF
        MillingtonQuirk = .FALSE.
        OPEN(UNIT=52,FILE=TortuosityFile,STATUS='OLD',ERR=6002)
        FileTemp = TortuosityFile
        CALL stringlen(FileTemp,FileNameLength)
        IF (TortuosityFileFormat == 'ContinuousRead') THEN
          READ(52,*,END=1020) (((tortuosity(jx,jy,jz),jx=1,nx),jy=1,ny),jz=1,nz)
          OPEN(UNIT=53,FILE='SynchrotronStructure.dat',STATUS='UNKNOWN')

          jz = 1
            DO jy = 1,ny
              DO jx= 1,nx
                IF (tortuosity(jx,jy,jz) == 1.0d0) THEN   !! pore space
                  WRITE(53,*) 'porespace  ',jx,jy,jz, '  fix'
                ELSE                                      !! matrix
                  WRITE(53,*) 'matrix     ',jx,jy,jz, '  fix'
                END IF
              END DO
            END DO

          DO jz = 2,nz
            DO jy = 1,ny
              DO jx= 1,nx
                IF (tortuosity(jx,jy,jz) == 1.0d0) THEN   !! pore space
                  WRITE(53,*) 'porespace  ',jx,jy,jz
                ELSE                                      !! matrix
                  WRITE(53,*) 'matrix     ',jx,jy,jz
                END IF
              END DO
            END DO
          END DO
          CLOSE(UNIT=53,STATUS='keep')

        ELSE IF (TortuosityFileFormat == 'SingleColumn') THEN
          DO jz = 1,nz
            DO jy = 1,ny
              DO jx= 1,nx
                READ(52,*,END=1020) tortuosity(jx,jy,jz)
              END DO
            END DO
          END DO
          OPEN(UNIT=53,FILE='SynchrotronStructure.dat',STATUS='UNKNOWN')
          jz = 1
            DO jy = 1,ny
              DO jx= 1,nx
                IF (tortuosity(jx,jy,jz) == 1.0d0) THEN   !! pore space
                  WRITE(53,*) 'porespace  ',jx,jy,jz, '  fix'
                ELSE                                      !! matrix
                  WRITE(53,*) 'matrix     ',jx,jy,jz, '  fix'
                END IF
              END DO
            END DO

          DO jz = 2,nz
            DO jy = 1,ny
              DO jx= 1,nx
                IF (tortuosity(jx,jy,jz) == 1.0d0) THEN   !! pore space
                  WRITE(53,*) 'porespace  ',jx,jy,jz
                ELSE                                      !! matrix
                  WRITE(53,*) 'matrix     ',jx,jy,jz
                END IF
              END DO
            END DO
          END DO
          CLOSE(UNIT=53,STATUS='keep')

        ELSE IF (TortuosityFileFormat == 'FullForm') THEN
          IF (ny > 1 .AND. nz > 1) THEN
            DO jz = 1,nz
              DO jy = 1,ny
                DO jx= 1,nx
                  READ(52,*,END=1020) xdum,ydum,zdum,tortuosity(jx,jy,jz)
                END DO
              END DO
            END DO
          OPEN(UNIT=53,FILE='SynchrotronStructure.dat',STATUS='UNKNOWN')
           jz = 1
            DO jy = 1,ny
              DO jx= 1,nx
                IF (tortuosity(jx,jy,jz) == 1.0d0) THEN   !! pore space
                  WRITE(53,*) 'porespace  ',jx,jy,jz, '  fix'
                ELSE                                      !! matrix
                  WRITE(53,*) 'matrix     ',jx,jy,jz, '  fix'
                END IF
              END DO
            END DO

          DO jz = 2,nz
            DO jy = 1,ny
              DO jx= 1,nx
                IF (tortuosity(jx,jy,jz) == 1.0d0) THEN   !! pore space
                  WRITE(53,*) 'porespace  ',jx,jy,jz
                ELSE                                      !! matrix
                  WRITE(53,*) 'matrix     ',jx,jy,jz
                END IF
              END DO
            END DO
          END DO
          CLOSE(UNIT=53,STATUS='keep')

          ELSE IF (ny > 1 .AND. nz == 1) THEN
            jz = 1
            DO jy = 1,ny
              DO jx= 1,nx
                READ(52,*,END=1020) xdum,ydum,tortuosity(jx,jy,jz)
              END DO
            END DO
          ELSE
            jz = 1
            jy = 1
            DO jx= 1,nx
              READ(52,*,END=1020) xdum,tortuosity(jx,jy,jz)
            END DO
          END IF
        ELSE IF (TortuosityFileFormat == 'Unformatted') THEN
          READ(52,END=1020) tortuosity
        ELSE
          WRITE(*,*)
          WRITE(*,*) ' Tortuosity file format not recognized'
          WRITE(*,*)
          READ(*,*)
          STOP
        END IF

        CLOSE(UNIT=52,STATUS='KEEP')
      END IF
    END IF
    
  END IF     !!! End of tortuosity file read
  
  IF (nTortuosityZone == 0) THEN
    
    IF (constant_tortuosity) THEN
      continue
    ELSE
      parchar = 'MillingtonQuirk'
      parfind = ' '
      MillingtonQuirk = .FALSE.
      CALL read_logical(nout,lchar,parchar,parfind,MillingtonQuirk)
      IF (MillingtonQuirk) THEN
        WRITE(*,*)
        WRITE(*,*) ' MillingtonQuirk set to TRUE'
        WRITE(*,*)
      END IF
      
    END IF
    
  END IF
    

  parchar = 'anisotropy_ratioY'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter "anistropy_ratioY" not found
    anisotropyY = 1.000            ! Use default
  ELSE
    anisotropyY = realjunk
  END IF

  parchar = 'anisotropy_ratioZ'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter "anistropy_ratioZ" not found
    anisotropyZ = 1.000            ! Use default
  ELSE
    anisotropyZ = realjunk
  END IF

  ThresholdPorosity = 0.0d0
  TortuosityBelowThreshold = 1.0d0
  TortuosityAboveThreshold = 1.0d0

  parchar = 'threshold_porosity'
  parfind = ' '
  realjunk = 0.0
  CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
  IF (parfind == ' ') THEN  ! Parameter "threshold_porosity" not found
    ThresholdPorosity = 0.0d0            ! Use default
  ELSE
    ThresholdPorosity = realjunk
  END IF

  !!  ThresholdPorosity :: real
  !!  UseThresholdPorosity :: logical
  !!  TortuosityBelowThreshold:  real
  !!  TortuosityAboveThreshold:  real

  IF (ThresholdPorosity == 0.0d0) THEN
    UseThresholdPorosity = .FALSE.
  ELSE
    UseThresholdPorosity = .TRUE.
    !!! MillingtonQuirk = .TRUE.
    parchar = 'tortuosity_below'
    parfind = ' '
    realjunk = 0.0
    CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
    IF (parfind == ' ') THEN  ! Parameter "tortuosity_below" not found
  !!      TortuosityBelowThreshold = 1.0d0            ! Use default
      WRITE(*,*)
      WRITE(*,*) ' Non-zero threshold porosity has been specified'
      WRITE(*,*) ' Tortuosity below the threshold, "tortuosity_below", must be given'
      WRITE(*,*)
      STOP
    ELSE
      TortuosityBelowThreshold = realjunk
    END IF
    parchar = 'tortuosity_above'
    parfind = ' '
    realjunk = 0.0
    CALL read_par(nout,lchar,parchar,parfind,realjunk,section)
    IF (parfind == ' ') THEN  ! Parameter "tortuosity_above" not found
  !!      TortuosityAboveThreshold = 1.0d0            ! Use default
      WRITE(*,*)
      WRITE(*,*) ' Non-zero threshold porosity has been specified'
      WRITE(*,*) ' Tortuosity above the threshold, "tortuosity_above", must be given'
      WRITE(*,*)
      STOP
    ELSE
      TortuosityAboveThreshold = realjunk
    END IF

  END IF

  !!  Check for specification of how to calculate mean diffusivity between grid cells

  MeanDiffusion = 0
  parchar = 'meandiffusion'
  parfind = ' '
  CALL read_string(nout,lchar,parchar,parfind,dumstring,section)
  IF (parfind == ' ') THEN
    MeanDiffusion = 2
  ELSE
    IF (dumstring == 'GeometricMean' .OR. dumstring == 'geometricmean' .OR. dumstring == 'geometric') THEN
      MeanDiffusion = 0
    ELSE IF (dumstring == 'ArithmeticMean' .OR. dumstring == 'arithmeticmean' .OR. dumstring == 'arithmetic') THEN
      MeanDiffusion = 1
    ELSE IF (dumstring == 'HarmonicMean' .OR. dumstring == 'harmonicmean' .OR. dumstring == 'harmonic') THEN
      MeanDiffusion = 2
    ELSE
      MeanDiffusion = 2
    END IF
  END IF

ELSE
  WRITE(*,*)
  WRITE(*,*) ' No transport block found'
  WRITE(*,*) ' Assuming dispersivity and diffusion = 0'
  WRITE(*,*)
  alfl = 0.0d0
  alft = 0.0d0
  dcoeff = 0.0d0
  dgas = 0.0d0
  dzero = 0.0d0
  idiffus = 1
  anisotropyY = 1.0d0
  anisotropyZ = 1.0d0
END IF

IF (idiffus == 0) THEN
  WRITE(*,*)
  WRITE(*,*) ' Calculating a temperature-dependent diffusion coefficient'
  WRITE(*,*)
ELSE
  WRITE(*,*)
  WRITE(*,*) '  Using constant diffusion coefficient'
  WRITE(*,1110) dcoeff
  WRITE(*,*)
  WRITE(iunit2,*)
  WRITE(iunit2,*) '  Using constant diffusion coefficient'
  WRITE(iunit2,1110) dcoeff
  WRITE(iunit2,*)
END IF

WRITE(*,*)
WRITE(*,1111) alfl
WRITE(*,1112) alft
WRITE(*,*)
WRITE(iunit2,*)
WRITE(iunit2,1111) alfl
WRITE(iunit2,1112) alft
WRITE(iunit2,*)

!!!CALL dispersivity(nx,ny,nz)
dspx = 0.0
dspy = 0.0
dspz = 0.0


!!!   ******************  NMM Coupling  ****************************************************!!!

call BreakthroughInitialize(ncomp,nspec,nkin,nrct,ngas,npot,nx,ny,nz,nseries,  &
                      nexchange,nexch_sec,nsurf,nsurf_sec,ikpH,nplotsurface,nplotexchange )

call MineralBreakthroughInitialize(ncomp,nkin,nrct,nx,ny,nz,minseries)

call IsotopeBreakthroughInitialize(ncomp,nspec,nkin,nrct,nseries,nx,ny,nz)

call AqueousFluxInitialize(ncomp,nspec,nx,ny,nz )

call FluxWeightedConcentrationInitialize(ncomp,nspec,nx,ny,nz )

IF (ALLOCATED(CumulativeXflux)) THEN
  DEALLOCATE(CumulativeXflux)
END IF
ALLOCATE(CumulativeXflux(nplotAqueousFlux,nAqueousFluxSeriesFile))
CumulativeXflux = 0.0d0

IF (ALLOCATED(InstantaneousXflux)) THEN
  DEALLOCATE(InstantaneousXflux)
END IF
ALLOCATE(InstantaneousXflux(nplotAqueousFlux))
InstantaneousXflux = 0.0d0

IF (ALLOCATED(XfluxWeightedConcentration)) THEN
  DEALLOCATE(XfluxWeightedConcentration)
END IF
ALLOCATE(XfluxWeightedConcentration(nplotFluxWeightedConcentration))
XfluxWeightedConcentration = 0.0d0

IF (ALLOCATED(YfluxWeightedConcentration)) THEN
  DEALLOCATE(YfluxWeightedConcentration)
END IF
ALLOCATE(YfluxWeightedConcentration(nplotFluxWeightedConcentration))
YfluxWeightedConcentration = 0.0d0

IF (ALLOCATED(ZfluxWeightedConcentration)) THEN
  DEALLOCATE(ZfluxWeightedConcentration)
END IF
ALLOCATE(ZfluxWeightedConcentration(nplotFluxWeightedConcentration))
ZfluxWeightedConcentration = 0.0d0


3001 FORMAT('VARIABLES = "Time (yrs)"',                   100(', "',A16,'"'))
3006 FORMAT('  Time          ',                                       100(A17) )
3007 FORMAT('  Yrs           ',                                        100(A17) )
3008 FORMAT('  Days          ',                                        100(A17) )
3009 FORMAT('  Hrs           ',                                        100(A17) )
3010 FORMAT('  Min           ',                                        100(A17) )
3011 FORMAT('  Sec           ',                                        100(A17) )
3002 FORMAT('VARIABLES = "Time (day)"',                   100(', "',A16,'"'))
3012 FORMAT('VARIABLES = "Time (day)" ',11(', "',A18,'" ')               ,2x,     &
                                       '"delCaAqueous     ",   &
                                        "delCaMineral     ",   &
                                        "del34S_Sulfate   ",   &
                                        "del34S_Sulfide   ",   &
                                        "del34S_Mineral   "'     )
3003 FORMAT('VARIABLES = "Time (hrs)"',                   100(', "',A16,'"'))
3004 FORMAT('VARIABLES = "Time (min)"',                   100(', "',A16,'"'))
3005 FORMAT('VARIABLES = "Time (sec)"',                   100(', "',A16,'"'))
3701 FORMAT('  Time(yrs)',4x,150(1X,a16))
3702 FORMAT('  Time(day)',4x,150(1X,a16))
3712 FORMAT('  Time(day)',2x,11(3X,a20),3x,'delCaAqueous        ',3x,     &
                                        'delCaMineral        ',3x,     &
                                        'del34S_Sulfate      ',3x,     &
                                        'del34S_Sulfide      ',3x,     &
                                        'del34S_Mineral      '     )
3036 FORMAT('  Time     ', 2x,11(3X,a20),3x,'delCaAqueous        ',3x,     &
                                        'delCaMineral        ',3x,     &
                                        'del34S_Sulfate      ',3x,     &
                                        'del34S_Sulfide      ',3x,     &
                                        'del34S_Mineral      '     )
3703 FORMAT('  Time(hrs)',4x,150(1X,a16))
3704 FORMAT('  Time(min)',4x,150(1X,a16))
3705 FORMAT('  Time(sec)',4x,150(1X,a16))

!DEALLOCATE(eqgas)
!DEALLOCATE(eqhom)
!DEALLOCATE(eqsurf)

#endif
! end of block to skip for ALQUIMIA
IF (ALLOCATED(stringarray)) THEN
DEALLOCATE(stringarray)
END IF
DEALLOCATE(condtitle)
#ifndef ALQUIMIA
DEALLOCATE(condlabel)
DEALLOCATE(keqmin_tmp)
DEALLOCATE(keqaq_tmp)
DEALLOCATE(keqgas_tmp)
DEALLOCATE(keqsurf_tmp)
DEALLOCATE(sptmp)
DEALLOCATE(sptmp10)
DEALLOCATE(gamtmp)
DEALLOCATE(stmp)
#endif
DEALLOCATE(nbasin)
DEALLOCATE(nbkin)
DEALLOCATE(dxxt)
DEALLOCATE(dyyt)
DEALLOCATE(dzzt)
DEALLOCATE(nvx)
DEALLOCATE(nvy)
DEALLOCATE(nvz)
#ifndef ALQUIMIA
DEALLOCATE(sexch)
DEALLOCATE(spextmp)
DEALLOCATE(spextmp10)
DEALLOCATE(totextmp)
DEALLOCATE(spgastmp)
DEALLOCATE(spgastmp10)
DEALLOCATE(sgastmp)
DEALLOCATE(spsurftmp)
DEALLOCATE(spsurftmp10)
DEALLOCATE(ssurftmp)
DEALLOCATE(dpsi)
DEALLOCATE(ctot)
DEALLOCATE(guess)
DEALLOCATE(itype)
!!!DEALLOCATE(c_surf)
DEALLOCATE(guess_surf)
#endif
DEALLOCATE(gaspp)
#ifndef ALQUIMIA
DEALLOCATE(totexch)
!!DEALLOCATE(cec)
DEALLOCATE(ncon)
#endif
DEALLOCATE(namdep_nyf)
#ifndef ALQUIMIA
DEALLOCATE(tempcond)
DEALLOCATE(SkipAdjust)
!!!DEALLOCATE(rocond)
!!!DEALLOCATE(porcond)
!!!DEALLOCATE(SaturationCond)
!!!DEALLOCATE(PressureCond)
DEALLOCATE(equilibrate)
DEALLOCATE(fsurftmp)
#endif
DEALLOCATE(constraint)
DEALLOCATE(realmult)
DEALLOCATE(pH)
DEALLOCATE(guesspH)
DEALLOCATE(ndist)
DEALLOCATE(jxxlo)
DEALLOCATE(jxxhi)
DEALLOCATE(jyylo)
DEALLOCATE(jyyhi)
DEALLOCATE(jzzlo)
DEALLOCATE(jzzhi)
DEALLOCATE(jjfix)
#ifndef ALQUIMIA
!!!DEALLOCATE(surfcharge_init)
DEALLOCATE(LogPotential_tmp)
#endif
DEALLOCATE(unitsflag)
#ifndef ALQUIMIA
DEALLOCATE(conversion)
#endif
DEALLOCATE(OneOverMassFraction)
!!DEALLOCATE(SolidDensity)
#ifndef ALQUIMIA
DEALLOCATE(SolidSolutionRatio)
#endif
DEALLOCATE(SolidDensityFrom)
IF (Duan .OR. Duan2006) THEN
  DEALLOCATE(vrInitial)
END IF

DEALLOCATE(sionInit)

CLOSE(UNIT=8)

2001 FORMAT(2X,'Darcian flux (m**3/m**2/yr) = ',1PE11.2)
2011 FORMAT(2X,'Dispersivity (m) =            ',f11.3)
2002 FORMAT(2X,'Temperature (C) at J = 1      ',f11.2)
2012 FORMAT(2X,'Temperature gradient (C/m) =  ',f11.2)
2003 FORMAT(2X,'Diffusion coeff (m**2/sec) =  ',1PE11.3)
2004 FORMAT(2X,'Formation factor =            ',f11.2)
2031 FORMAT(2X,'Porosity dependence in D* =   ',f11.2)

!**********************
1  FORMAT(1(/))
2  FORMAT(2(/))
3  FORMAT(3(/))
4  FORMAT(4(/))
5  FORMAT(5(/))
6  FORMAT(6(/))
7  FORMAT(7(/))
8  FORMAT(8(/))
9  FORMAT(9(/))
10  FORMAT(10(/))
11  FORMAT(11(/))
12  FORMAT(12(/))
13  FORMAT(13(/))

705 FORMAT(1X,1PE12.5,150(1X,1PE12.4))
!706 FORMAT('#   Time (yrs) ',150(1X,a12))
706 FORMAT('  Time      ',3x,150(1X,a12))
707 FORMAT(100(1X,1PE12.4))
1013 FORMAT(1X,'Graphics files printed at (yrs)')
1014 FORMAT(20(1X,1PE12.4,/))
1009 FORMAT(3X,'Parameters for this run')
1010 FORMAT(2X,a72)
1011 FORMAT(2X,'Maximum timestep (yrs) = ',1PE12.3)
1015 FORMAT(2X,'Initial timestep (yrs) = ',1PE12.3)
1012 FORMAT(2X,'Maximum concentration correction = ',1PE12.4)
1016 FORMAT(1X,'Number of zones in X direction ',i2)
1026 FORMAT(1X,'Number of zones in Y direction ',i2)
1036 FORMAT(1X,'Number of zones in Z direction ',i2)
1018 FORMAT(2X,'Zone',3X,'Width (m)')
1017 FORMAT(4X,i2,1X,1PE12.4)
2101 FORMAT(2X, ' ---> Using database: ',a100)
1023 FORMAT(1X,a18,1X,1PE12.4)
1022 FORMAT(1X,a18,' on ',a18)
598  FORMAT(2X,a18,2X,f10.5,7X,1PE10.3)
599  FORMAT(2X,'Porosity for this chemical condition = ',f8.4)
597  FORMAT(2X,' Mineral          ',2X,'Volume fraction',2X, 'Area (m2/m3)')
595  FORMAT(2X,a18,2X,i2,2X,1PE12.4,2X,1PE12.4,5X,a18)
596  FORMAT(2X,'Primary species',4X,'itype',2X,'   guess ',2X,  &
  '   Total conc.',2X,'Constraint phase')
802 FORMAT(2X,1PE12.4,2X,1PE12.3)
1101 FORMAT(2X,a18)
1102 FORMAT(2X,'Number of parallel reactions = ',i2)
1103 FORMAT(2X,'Sat. state dep.: ',1X,'Sat1 = ',1PE9.2,1X, 'Sat2 = ',1PE9.2)
1104 FORMAT(2X,'Nucleation threshold (log Q/K) = ',1PE10.2)
1105 FORMAT(4X,'Reaction ',i2,' includes ',i2,  &
  ' far from equilibrium species')
1106 FORMAT(6X,'Rate constant (mol/m**2/s) ',1PE12.4)
1108 FORMAT(6X,'Activation energy (kcal/mol) ',1PE12.4)
1107 FORMAT(6X,10(a18,1X,1PE10.2))
5010 FORMAT(1X,' Fixing porosity at ',f7.4)
5012 FORMAT(' Using temperature of ',f6.2)
5013 FORMAT(' Using temperature gradient of ',f6.2)
1110 FORMAT(2X,'Diffusion coefficient (m**2/yr) =     ',1PE12.4)
1111 FORMAT(2X,'Longitudinal dispersivity (m) =   ',1PE12.4)
1112 FORMAT(2X,'Transverse dispersivity (m) =     ',1PE12.4)
1113 FORMAT(2X,'Porosity dependence of diff. coeff.= ',1PE12.4)

RETURN

700 WRITE(*,*)
WRITE(*,*) ' Error opening temperature file'
WRITE(*,*)
READ(*,*)
STOP
701 WRITE(*,*)
WRITE(*,*) ' Error reading temperature file'
WRITE(*,*)
READ(*,*)
STOP

703 WRITE(*,*)
WRITE(*,*) ' Error opening input file'
WRITE(*,*) ' Looking for: ', filename
WRITE(*,*)
READ(*,*)
STOP
704 WRITE(*,*)
WRITE(*,*) ' Error opening ',FileOutput
WRITE(*,*)
READ(*,*)
STOP
708 WRITE(*,*)
WRITE(*,*) ' Error opening PEST control file (PestControl.ant)'
WRITE(*,*)
READ(*,*)
STOP
3000 WRITE(*,*)
WRITE(*,*) ' Error reading MODFLOW stress period information'
WRITE(*,*) ' Number of stress periods: ', nstress
WRITE(*,*) ' Looking for information on period length, no. of time steps, and multiplier '
WRITE(*,*)
READ(*,*)
STOP
6001 WRITE(*,*)
CALL stringlen(PorosityFile,ls)
WRITE(*,*) ' Error opening porosity file: ',PorosityFile(1:ls)
WRITE(*,*)
READ(*,*)
STOP
6002 WRITE(*,*)
CALL stringlen(SaturationFile,ls)
WRITE(*,*) ' Error opening liquid saturation file: ',SaturationFile(1:ls)
WRITE(*,*)
READ(*,*)
STOP

1020  WRITE(*,*) ' End of file during read'
WRITE(*,*) ' Trying to read the file: ', FileTemp(1:FileNameLength)
READ(*,*)
STOP

END SUBROUTINE StartTope
  



