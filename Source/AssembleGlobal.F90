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
    
SUBROUTINE AssembleGlobal(nx,ny,nz,ncomp,nspec,nkin,nrct,ngas,ikin,  &
        nexchange,nexch_sec,nsurf,nsurf_sec,npot,ndecay,nn,ikph,iko2,delt,time,&
        amatpetsc,nBoundaryConditionZone,igamma)
USE crunchtype
USE params
USE runtime
USE concentration
USE mineral
USE solver
USE medium
USE transport
USE temperature
USE ReadFlow
USE flow
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64, REAL64

#include "petsc/finclude/petscmat.h"
USE petscmat

#include "petsc/finclude/petsc.h"

!**************************** End PETSc include statements **************
IMPLICIT NONE

INTEGER(I4B) :: cache_nrate
REAL(DP), ALLOCATABLE :: cache_rdiffmax(:,:)
INTEGER(I4B), ALLOCATABLE :: cache_ilim(:,:)

INTEGER, PARAMETER :: JAC_WEST = 1
INTEGER, PARAMETER :: JAC_CENTER = 2
INTEGER, PARAMETER :: JAC_EAST = 3
INTEGER, PARAMETER :: JAC_SOUTH = 4
INTEGER, PARAMETER :: JAC_NORTH = 5

INTEGER(I4B), INTENT(IN)                      :: nx
INTEGER(I4B), INTENT(IN)                      :: ny
INTEGER(I4B), INTENT(IN)                      :: nz
INTEGER(I4B), INTENT(IN)                      :: ncomp
INTEGER(I4B), INTENT(IN)                      :: nspec
INTEGER(I4B), INTENT(IN)                      :: nkin
INTEGER(I4B), INTENT(IN)                      :: nrct
INTEGER(I4B), INTENT(IN)                      :: ngas
INTEGER(I4B), INTENT(IN)                      :: ikin
INTEGER(I4B), INTENT(IN)                      :: nexchange
INTEGER(I4B), INTENT(IN)                      :: nexch_sec
INTEGER(I4B), INTENT(IN)                      :: nsurf
INTEGER(I4B), INTENT(IN)                      :: nsurf_sec
INTEGER(I4B), INTENT(IN)                      :: npot
INTEGER(I4B), INTENT(IN)                      :: ndecay
INTEGER(I4B), INTENT(IN)                      :: nn
INTEGER(I4B), INTENT(IN)                      :: ikph
INTEGER(I4B), INTENT(IN)                      :: iko2
REAL(DP), INTENT(IN)                          :: delt
REAL(DP), INTENT(IN)                          :: time
INTEGER(I4B), INTENT(IN)                      :: nBoundaryConditionZone
INTEGER(I4B), INTENT(IN)                      :: igamma


!********************** Add in PETSC declarations for f90 variables *****
INTEGER(I4B)                                                     :: ipetsc
INTEGER(I4B)                                                     :: ierr
INTEGER(I4B)                                                     :: irow
INTEGER(I4B)                                                     :: jcol
!************************* End PETSc declarations ****************************

!  Internal arrays

!  Internal real variables

REAL(DP)                                      :: r
REAL(DP)                                      :: wtfactor
REAL(DP)                                      :: satgas
REAL(DP)                                      :: df

REAL(DP)                                      :: sumchgbd
REAL(DP)                                      :: fgradsum
REAL(DP)                                      :: fjwtchg
REAL(DP)                                      :: term1
REAL(DP)                                      :: term2
REAL(DP)                                      :: term3
REAL(DP)                                      :: term3a
REAL(DP)                                      :: term3b
REAL(DP)                                      :: term3c
REAL(DP)                                      :: term3d
REAL(DP)                                      :: source
REAL(DP)                                      :: fgradsume
REAL(DP)                                      :: fgradsumw
REAL(DP)                                      :: fgradsumn
REAL(DP)                                      :: fgradsums
REAL(DP)                                      :: sumrct
REAL(DP)                                      :: sumkin
REAL(DP)                                      :: rxnmin
REAL(DP)                                      :: rxnaq
REAL(DP)                                      :: aq_accum
REAL(DP)                                      :: source_jac
REAL(DP)                                      :: ex_accum
REAL(DP)                                      :: gas_accum
REAL(DP)                                      :: ex_transport
REAL(DP)                                      :: gas_transport
REAL(DP)                                      :: surf_accum
REAL(DP)                                      :: surf_transport
REAL(DP)                                      :: pot_accum
REAL(DP)                                      :: pot_transport
REAL(DP)                                      :: correct
REAL(DP)                                      :: AqueousToBulk
REAL(DP)                                      :: pi

!  Internal integers

INTEGER(I4B)                                  :: neqn
INTEGER(I4B)                                  :: nxyz
INTEGER(I4B)                                  :: ntotal
INTEGER(I4B)                                  :: jx
INTEGER(I4B)                                  :: jy
INTEGER(I4B)                                  :: jz
INTEGER(I4B)                                  :: j
INTEGER(I4B)                                  :: i
INTEGER(I4B)                                  :: jdum
INTEGER(I4B)                                  :: i2
INTEGER(I4B)                                  :: ix
INTEGER(I4B)                                  :: ix2
INTEGER(I4B)                                  :: is
INTEGER(I4B)                                  :: is2
INTEGER(I4B)                                  :: k
INTEGER(I4B)                                  :: ir
INTEGER(I4B)                                  :: np
INTEGER(I4B)                                  :: ind2
INTEGER(I4B)                                  :: ind
INTEGER(I4B)                                  :: npt
INTEGER(I4B)                                  :: npt2
INTEGER(I4B)                                  :: ik
INTEGER(I4B)                                  :: nrow
INTEGER(I4B)                                  :: ncol
INTEGER(I4B)                                  :: ns
INTEGER(I4B)                                  :: nex
INTEGER(I4B)                                  :: jpoint
INTEGER(I4B)                                  :: round

INTEGER(I4B)                                  :: nbnd

INTEGER(I4B)                                  :: npz

REAL(DP)                                      :: sqrt_sion
REAL(DP)                                      :: sum
REAL(DP)                                      :: rotemp
REAL(DP)                                      :: portemp
REAL(DP)                                      :: satl
REAL(DP)                                      :: satlold
REAL(DP)                                      :: faraday
REAL(DP)                                      :: gramsperL
REAL(DP)                                      :: delta_z
REAL(DP)                                      :: CellVolume
REAL(DP)                                      :: MultiplyCell
REAL(DP)                                      :: Retardation
REAL(DP)                                      :: HyperbolicSine
REAL(DP)                                      :: volMinimum

REAL(DP)        :: term2_deriv_bulk
REAL(DP)        :: term3_deriv_bulk
REAL(DP)        :: term4_deriv_bulk
REAL(DP)        :: fanalyt_w
REAL(DP)        :: term1_w
REAL(DP)        :: check1
REAL(DP)        :: check2
REAL(DP)        :: check3
REAL(DP)        :: check4
REAL(DP)        :: qgdum

INTEGER(I4B)                                   :: pos_IonS
INTEGER(I4B)                                   :: pos_GammaWater
INTEGER(I4B)                                   :: pos_der
INTEGER(I4B)                                   :: nk
INTEGER(I4B)                                   :: icomp
INTEGER(I4B)                                   :: ksp
REAL(DP)                                       :: IonicStrength
REAL(DP)                                       :: ChargeSum
REAL(DP)                                       :: TotalMoles
REAL(DP)                                       :: sumder
REAL(DP)                                       :: gammaH2O
REAL(DP)                                       :: CheckH2O
INTEGER(I4B)                                   :: icomp2

REAL(DP), DIMENSION(ncomp + nsurf + nexchange + npot + 1 + 1,ncomp + nsurf + nexchange + npot + 1 + 1)  :: der_residuals

CHARACTER (LEN=3)                              :: ulabprint
LOGICAL :: water_solute(ncomp+nspec)
INTEGER(I4B) :: first_water_solute

!! Time normalized used if time series only defined for 1 representative year:
REAL(DP)                                       :: time_norm
REAL(DP), DIMENSION(:), ALLOCATABLE            :: temp_dum

!********************* PETSc declarations ********************************
!!! PetscFortranAddr                                                    user(6)
Mat                                                                 amatpetsc
!******************end PETSc declarations *********************************

INTEGER(INT64) :: count_start, count_end, count_rate, phase_start, phase_end, call_start, call_end
REAL(REAL64) :: dt_local, dt_insert
INTEGER(INT64) :: fx_start, fx_end, chemistry_start, chemistry_end
INTEGER(INT64) :: reaction_start, reaction_end, neighbor_start, neighbor_end
INTEGER(INT64) :: primary_start, primary_end, individual_start, individual_end

! Sample the chemistry block on every sixteenth assembly in the common benchmark window.
INTEGER, PARAMETER :: chemistry_sample_stride = 16, chemistry_report_call = 16000
INTEGER(INT64), SAVE :: chemistry_sample_cells = 0_INT64
INTEGER(INT64), SAVE :: chemistry_sample_ticks(5) = 0_INT64
INTEGER(INT64) :: chemistry_cuts(4)
REAL(REAL64) :: chemistry_ns_per_tick_per_cell
LOGICAL :: sample_chemistry

REAL(REAL64), SAVE :: assemble_wall_total = 0.0_REAL64
REAL(REAL64)       :: elapsed_time

CALL SYSTEM_CLOCK(COUNT_RATE=count_rate)
CALL SYSTEM_CLOCK(COUNT=count_start)
call_start = count_start

sample_chemistry = timing_calls < chemistry_report_call .AND. &
                   MOD(timing_calls,INT(chemistry_sample_stride,KIND(timing_calls))) == 0

jz = 1
if (delt < 1.0e-20) then
 !! write(*,*) ' Delt = ', delt
  !!!read(*,*)
end if
r = 1.0/delt      
wtfactor = r
pi = DACOS(-1.0d0)

faraday = 96485.0

!***************insert PETSc index initialization ******************

ipetsc = 0

!*******************end PETSc index initialization ***************

!!! Adding two additional unknowns, one for ionic strength, one for water activity
neqn = ncomp + nsurf + nexchange + npot + 1 + 1
nxyz = nx*ny*nz
ntotal = 0
surf_accum = 0.0d0
ex_accum = 0.0d0

!!!xn = 0.0d0

IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
  indexx = 0
  bbh = 0.0
  cch = 0.0
  aah = 0.0
  yh  = 0.0
END IF

fxx = 0.0

IF (ierode /= 1) THEN
  IF (nsurf > 0) THEN
    CALL SurfaceComplex(ncomp,nspec,nsurf,nsurf_sec,nx,ny,nz,igamma)
  END IF
END IF

IF (npot > 0) THEN
  CALL jacpotential(ncomp,nsurf,nsurf_sec,npot,nx,ny,nz)
END IF

TempFlux = 0.0d0

! IF (RunTempts) THEN
!   IF (ALLOCATED(temp_dum)) THEN
!     DEALLOCATE(temp_dum)
!   END IF
!   ALLOCATE(temp_dum(nb_temp_ts))

!   IF (TS_1year) THEN
!     time_norm=time-floor(time)
!     DO i=1,nb_temp_ts
!   CALL  interp3(time_norm,delt,t_temp_ts,temp_ts(i,:),temp_dum(i),size(temp_ts(i,:)))
!     END DO
!     END IF

!       DO jz = 1,nz
!       DO jy = 1,ny
!       DO jx = 1,nx
!       DO i = 1,nb_temp_ts
!           IF (temp_region(jx,jy,jz) == reg_temp_ts(i)) THEN
!             t(jx,jy,jz) = temp_dum(i)
!           ENDIF
!       END DO
!       END DO
!       END DO
!       END DO
! ENDIF

!!!  Do the boundaries first

!!!  ***** Nernst-Planck ******
blk_boundary_diffusion: BLOCK
IF (species_diffusion) THEN

  IF (nBoundaryConditionZone > 0) THEN

!!!  Sweep the boundaries, BC by grid cells

    jx = 0
    jz = 1
    DO jy = 1,ny
      CALL bd_diffuse_by_grid(ncomp,nspec,jx,jy,jz,sumchgbd)
      DO i = 1,ncomp
        s_dsp(i,jx,jy,jz) = sdsp(i)
        s_chg(i,jx,jy,jz) = schg(i)
      END DO
      sumwtchg(jx,jy,jz) = sumchgbd
    END DO

    jx = nx+1
    jz = 1
    DO jy = 1,ny
      CALL bd_diffuse_by_grid(ncomp,nspec,jx,jy,jz,sumchgbd)
      DO i = 1,ncomp
        s_dsp(i,jx,jy,jz) = sdsp(i)
        s_chg(i,jx,jy,jz) = schg(i)
      END DO
      sumwtchg(jx,jy,jz) = sumchgbd
    END DO

    jy = 0
    jz = 1
    DO jx = 1,nx
      CALL bd_diffuse_by_grid(ncomp,nspec,jx,jy,jz,sumchgbd)
      DO i = 1,ncomp
        s_dsp(i,jx,jy,jz) = sdsp(i)
        s_chg(i,jx,jy,jz) = schg(i)
      END DO
      sumwtchg(jx,jy,jz) = sumchgbd
    END DO

    jy = ny+1
    jz = 1
    DO jx = 1,nx
      CALL bd_diffuse_by_grid(ncomp,nspec,jx,jy,jz,sumchgbd)
      DO i = 1,ncomp
        s_dsp(i,jx,jy,jz) = sdsp(i)
        s_chg(i,jx,jy,jz) = schg(i)
      END DO
      sumwtchg(jx,jy,jz) = sumchgbd
    END DO
    
  ELSE    !! Conventional BC by face

    nbnd = 1
    CALL bd_diffuse(ncomp,nspec,nbnd,sumchgbd)
    DO jy = 1,ny
       DO i = 1,ncomp
          s_dsp(i,0,jy,jz) = sdsp(i)
          s_chg(i,0,jy,jz) = schg(i)
       END DO
       sumwtchg(0,jy,jz) = sumchgbd
    END DO
 
    nbnd = 2
    CALL bd_diffuse(ncomp,nspec,nbnd,sumchgbd)
    DO jy = 1,ny
       DO i = 1,ncomp
          s_dsp(i,nx+1,jy,jz) = sdsp(i)
          s_chg(i,nx+1,jy,jz) = schg(i)
       END DO
       sumwtchg(nx+1,jy,jz) = sumchgbd
    END DO
 
    nbnd = 3
    CALL bd_diffuse(ncomp,nspec,nbnd,sumchgbd)
    DO jx = 1,nx
       DO i = 1,ncomp
          s_dsp(i,jx,0,jz) = sdsp(i)
          s_chg(i,jx,0,jz) = schg(i)
       END DO
       sumwtchg(jx,0,jz) = sumchgbd
    END DO

    nbnd = 4
    CALL bd_diffuse(ncomp,nspec,nbnd,sumchgbd)
    DO jx = 1,nx
       DO i = 1,ncomp
          s_dsp(i,jx,ny+1,jz) = sdsp(i)
          s_chg(i,jx,ny+1,jz) = schg(i)
       END DO
       sumwtchg(jx,ny+1,jz) = sumchgbd
    END DO
    
  END IF

END IF
END BLOCK blk_boundary_diffusion
!!!  ***** Nernst-Planck ******

! Reuse the scratch arrays for each cell. reaction resets the cached indices.
cache_nrate = 0
IF (UseDiffusionLimit .AND. nrct > 0) cache_nrate = SIZE(rmin,1)
ALLOCATE(cache_rdiffmax(cache_nrate,nkin),cache_ilim(cache_nrate,nkin))

CALL set_water_solute_mask()

jz = 1
loop_grid_y: DO jy = 1,ny
  DO jx = 1,nx
    CALL SYSTEM_CLOCK(COUNT=phase_start)
    j = (jz-1)*nx*ny + (jy-1)*nx + jx
   
    jpoint = jinit(jx,jy,jz)
    portemp = por(jx,jy,jz)
    rotemp = ro(jx,jy,jz)

    Retardation = 0.001d0*SolidDensity(jinit(jx,jy,jz))*(1.0-por(jx,jy,jz))/por(jx,jy,jz)

    CALL AqueousToBulkConvert(jx,jy,jz,AqueousToBulk)

    satl = satliq(jx,jy,jz)
    satgas = 1.0d0 - satl
    satlold = satliqold(jx,jy,jz)
    
    blk_geometry: BLOCK
    IF (cylindrical) THEN
      CellVolume = dyy(jy)*pi*( (x(jx)+dxx(jx)/2.0d0 )**2.0d0 - ( x(jx)-dxx(jx)/2.0d0 )**2.0d0  )
      df = 1.0d0
      MultiplyCell = CellVolume
      IF (CylindricalDivideVolume) THEN
        df = 1.0/CellVolume
        MultiplyCell = 1.0
      END IF
    ELSE IF (spherical) THEN
      CellVolume = (4.0d0/3.0d0)*pi*( (x(jx) + 0.5d0*dxx(jx))**3.0d0 - (x(jx) - 0.5d0*dxx(jx))**3.0d0  )
       df = 1.0d0
       MultiplyCell = CellVolume
       IF (CylindricalDivideVolume) THEN
        df = 1.0/CellVolume
        MultiplyCell = 1.0
       END IF
!!      df = 1.0/CellVolume
!!      MultiplyCell = 1.0
    ELSE
      CellVolume = dxx(jx)*dyy(jy)*dzz(jx,jy,jz)
      df = 1.0d0
      MultiplyCell = CellVolume
!!      df = 1.0/CellVolume
!!      MultiplyCell = 1.0
    END IF
    END BLOCK blk_geometry
    
    alf = 0.0d0
    IF (ihindmarsh == 1 .AND. nxyz == nx .AND. nxyz /= 1) THEN
      aah(:,:,jx) = 0.0d0
      bbh(:,:,jx) = 0.0d0
      cch(:,:,jx) = 0.0d0
    END IF
    
    IF (ierode /= 1) THEN
      IF (nexchange > 0) THEN
        CALL exchange(ncomp,nexchange,nexch_sec,jx,jy,jz)
      END IF
    END IF
    
    CALL SYSTEM_CLOCK(COUNT=fx_start)
    CALL FxTopeGlobal(nx,ny,nz,ncomp,nexchange,nexch_sec,nsurf,nsurf_sec,nrct,nspec,  &
               ngas,neqn,delt,jx,jy,jz,nBoundaryConditionZone)
    CALL SYSTEM_CLOCK(COUNT=fx_end)
    fx_wall_total = fx_wall_total + REAL(fx_end-fx_start,REAL64)/REAL(count_rate,REAL64)
    
    IF (ierode == 1) THEN
      CALL ex_activity(ncomp,nexchange,nexch_sec,jx,jy,jz)
      CALL jacexchange(ncomp,nexchange,nexch_sec,neqn,jx,jy,jz)
    END IF
    
!!    IF (nexchange > 0) THEN
!!      CALL tot_ex(ncomp,nexchange,nexch_sec,jx,jy,jz)
!!    END IF
    
    IF (ierode /= 1) THEN
      CALL jac_exchange_local(ncomp,nexchange,nexch_sec,nsurf,nsurf_sec,neqn,jx,jy,jz)
      IF (nsurf > 0) THEN
        CALL jacsurf_local(ncomp,nsurf,nsurf_sec,jx,jy,jz)
      END IF
    END IF
        
    blk_reaction_calls: BLOCK
    CALL SYSTEM_CLOCK(COUNT=reaction_start)
    IF (nrct > 0) THEN
      CALL SYSTEM_CLOCK(COUNT=individual_start)
      CALL reaction_with_diffusion_cache(ncomp,nkin,nrct,nspec,nexchange,nsurf,ndecay,jx,jy,jz,ikph,iko2,delt,time, &
        cache_nrate,cache_rdiffmax,cache_ilim)
      CALL SYSTEM_CLOCK(COUNT=individual_end)
      reaction_call_wall_total = reaction_call_wall_total + &
        REAL(individual_end-individual_start,REAL64)/REAL(count_rate,REAL64)
      round = 1
      CALL SYSTEM_CLOCK(COUNT=individual_start)
      CALL jacmin_with_diffusion_cache(ncomp,nspec,nexchange,nsurf,nkin,nrct,jx,jy,jz,ikph,iko2,time,round, &
        cache_nrate,cache_rdiffmax,cache_ilim)
      CALL SYSTEM_CLOCK(COUNT=individual_end)
      jacmin_call_wall_total = jacmin_call_wall_total + &
        REAL(individual_end-individual_start,REAL64)/REAL(count_rate,REAL64)
    END IF
    
    IF (ikin > 0) THEN
      CALL SYSTEM_CLOCK(COUNT=individual_start)
      CALL reactkin(ncomp,nspec,nrct,ikin,jx,jy,jz,AqueousToBulk,time)
      CALL SYSTEM_CLOCK(COUNT=individual_end)
      reactkin_call_wall_total = reactkin_call_wall_total + &
        REAL(individual_end-individual_start,REAL64)/REAL(count_rate,REAL64)
      CALL SYSTEM_CLOCK(COUNT=individual_start)
      CALL jacrkin(ncomp,nspec,nrct,ikin,jx,jy,jz,AqueousToBulk)
      CALL SYSTEM_CLOCK(COUNT=individual_end)
      jacrkin_call_wall_total = jacrkin_call_wall_total + &
        REAL(individual_end-individual_start,REAL64)/REAL(count_rate,REAL64)
    END IF
    CALL SYSTEM_CLOCK(COUNT=reaction_end)
    reaction_calls_wall_total = reaction_calls_wall_total + &
      REAL(reaction_end-reaction_start,REAL64)/REAL(count_rate,REAL64)
    END BLOCK blk_reaction_calls

    blk_active_jacobian: BLOCK
    IF (activecell(jx,jy,jz) == 0) EXIT blk_active_jacobian
    
    CALL SYSTEM_CLOCK(COUNT=neighbor_start)
    blk_x_neighbors: BLOCK
    IF (nx == 1) EXIT blk_x_neighbors
    
!    IF (species_diffusion) THEN
!      dgradw1 = 0.0
!      dgradw2 = 0.0
!      dgrade1 = 0.0
!      dgrade2 = 0.0
!      DO i = 1,ncomp
!        dgradw1 = dgradw1 + chg(i)*a_d(jx,jy,jz)*(s_dsp(i,jx-1,jy,jz))
!        dgradw2 = dgradw2 - chg(i)*a_d(jx,jy,jz)*(s_dsp(i,jx,jy,jz))
!        dgrade1 = dgrade1 + chg(i)*c_d(jx,jy,jz)*(s_dsp(i,jx+1,jy,jz))
!        dgrade2 = dgrade2 - chg(i)*c_d(jx,jy,jz)*(s_dsp(i,jx,jy,jz))
!      END DO
!      dgradw = dgradw1 + dgradw2
!      dgrade = dgrade1 + dgrade2
!      sumsigma_w = 0.5*(dstar(jx,jy,jz)*sumwtchg(jx,jy,jz) + dstar(jx-1,jy,jz)*sumwtchg(jx-1,jy,jz))
!      sumsigma_e = 0.5*(dstar(jx,jy,jz)*sumwtchg(jx,jy,jz) + dstar(jx+1,jy,jz)*sumwtchg(jx+1,jy,jz))
      
!      DO i = 1,ncomp
!        sigma_w(i) = 0.5*(dstar(jx,jy,jz)*s_chg(i,jx,jy,jz) + dstar(jx-1,jy,jz)*s_chg(i,jx-1,jy,jz))
!        sigma_e(i) = 0.5*(dstar(jx,jy,jz)*s_chg(i,jx,jy,jz) + dstar(jx+1,jy,jz)*s_chg(i,jx+1,jy,jz))
!      END DO
!    END IF
    
    IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN  ! Use Hindmarsh routine
  
      IF (jx /= 1) THEN
        jdum=jx-1
        
        IF (species_diffusion) THEN
          DO i2 = 1,ncomp
            fgradsum = 0.0
            fjwtchg = 0.0
            DO i = 1,ncomp
              fgradsum = fgradsum + a_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jdum,jy,jz)
              fjwtchg = fjwtchg + 0.5*dstar(jdum,jy,jz)*chg(i)*fjac_chg(i2,i,jdum,jy,jz)
            END DO
            DO i = 1,ncomp
              term1 = a_d(jx,jy,jz)*fjac_d(i2,i,jdum,jy,jz)
              term2 = 0.5*dstar(jdum,jy,jz)*fjac_chg(i2,i,jdum,jy,jz)



              
              fanalyt(i,i2) = df*(term1     &
               - migration_deriv(sumsigma_w,sigma_w(i),dgradw,term2,fjwtchg,fgradsum))
!              fanalyt(i,i2) = df*term1  
             continue
            END DO
          END DO
        END IF
 
        DO i = 1,ncomp
          
          DO i2 = 1,ncomp
            cch(i,i2,jx) = xgram(jdum,jy,jz)*df*a(jx,jy,jz)*fjac(i2,i,jdum,jy,jz)
          END DO

          IF (ierode == 1) THEN
            DO i2 = 1,ncomp
              cch(i,i2,jx) = cch(i,i2,jx) + df*abu(jx,jy,jz)*fch(i,i2,jdum,jy,jz)
            END DO
          END IF

          IF (isaturate == 1) THEN
            DO i2 = 1,ncomp
              cch(i,i2,jx) = cch(i,i2,jx) + df*ag(jx,jy,jz)*fgas(i2,i,jdum,jy,jz)
            END DO           
          END IF

          IF (species_diffusion) THEN
            DO i2 = 1,ncomp
              cch(i,i2,jx) = cch(i,i2,jx) + fanalyt(i,i2)
            END DO
          END IF
          
          IF (ierode == 1) THEN
            DO ix2 = 1,nexchange
              cch(i,ix2+ncomp,jx) = df*abu(jx,jy,jz)*fch(i,ix2+ncomp,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              cch(i,is2+ncomp+nexchange,jx) = df*abu(jx,jy,jz)*  &
                  fch(i,is2+ncomp+nexchange,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              cch(i,npt2+ncomp+nexchange+nsurf,jx) = df*abu(jx,jy,jz)*  &
                  fjpotncomp(npt2,i,jdum,jy,jz)
            END DO
          END IF
          
        END DO
        
        IF (ierode == 1) THEN
          DO is = 1,nsurf
            DO i2 = 1,ncomp
              cch(is+ncomp+nexchange,i2,jx) = df*abu(jx,jy,jz)*fsurf(is,i2,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              cch(is+ncomp+nexchange,is2+ncomp+nexchange,jx) = df*abu(jx,jy,jz)*  &
                  fsurf(is,is2+ncomp,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              cch(is+ncomp+nexchange,npt2+ncomp+nexchange+nsurf,jx) =    &
                 df*abu(jx,jy,jz)*fjpotnsurf(npt2,is,jdum,jy,jz)
            END DO
          END DO
        END IF

      END IF
      
      IF (jx /= nx) THEN
        jdum=jx+1
        
        IF (species_diffusion) THEN
          DO i2 = 1,ncomp
            fgradsum = 0.0
            fjwtchg = 0.0
            DO i = 1,ncomp
              fgradsum = fgradsum + c_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jdum,jy,jz)
              fjwtchg = fjwtchg + 0.5*dstar(jdum,jy,jz)*chg(i)*fjac_chg(i2,i,jdum,jy,jz)
            END DO
            DO i = 1,ncomp
              term1 = c_d(jx,jy,jz)*fjac_d(i2,i,jdum,jy,jz)
              term2 = 0.5*dstar(jdum,jy,jz)*fjac_chg(i2,i,jdum,jy,jz)

              fanalyt(i,i2) = df*(term1  &
                - migration_deriv(sumsigma_e,sigma_e(i),dgrade,term2,fjwtchg,fgradsum))
!              fanalyt(i,i2) = df*term1 
            END DO
          END DO
        END IF
        
        DO i = 1,ncomp
          
          DO i2 = 1,ncomp
            bbh(i,i2,jx) = xgram(jdum,jy,jz)*df*c(jx,jy,jz)*fjac(i2,i,jdum,jy,jz)
          END DO

          IF (ierode == 1) THEN
            DO i2 = 1,ncomp
              bbh(i,i2,jx) = bbh(i,i2,jx) + df*cbu(jx,jy,jz)*fch(i,i2,jdum,jy,jz)
            END DO
          END IF

          IF (isaturate == 1) THEN
            DO i2 = 1,ncomp
              bbh(i,i2,jx) = bbh(i,i2,jx) + df*cg(jx,jy,jz)*fgas(i2,i,jdum,jy,jz)
            END DO
          END IF

          IF (species_diffusion) THEN
            DO i2 = 1,ncomp
              bbh(i,i2,jx) = bbh(i,i2,jx) + fanalyt(i,i2)
            END DO
          END IF
          
          IF (ierode == 1) THEN
            DO ix2 = 1,nexchange
              bbh(i,ix2+ncomp,jx) = df*cbu(jx,jy,jz)*fch(i,ix2+ncomp,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              bbh(i,is2+ncomp+nexchange,jx) = df*cbu(jx,jy,jz)*  &
                  fch(i,is2+ncomp+nexchange,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              bbh(i,npt2+ncomp+nexchange+nsurf,jx) = df*cbu(jx,jy,jz)*  &
                  fjpotncomp(npt2,i,jdum,jy,jz)
            END DO
          END IF
          
        END DO
        
        IF (ierode == 1) THEN
          DO is = 1,nsurf
            DO i2 = 1,ncomp
              bbh(is+ncomp+nexchange,i2,jx) = df*cbu(jx,jy,jz)*fsurf(is,i2,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              bbh(is+ncomp+nexchange,is2+ncomp+nexchange,jx) = df*cbu(jx,jy,jz)*  &
                  fsurf(is,is2+ncomp,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              bbh(is+ncomp+nexchange,npt2+ncomp+nexchange+nsurf,jx) = df*cbu(jx,jy,jz)*  &
                  fjpotnsurf(npt2,is,jdum,jy,jz)
            END DO
          END DO
        END IF
        
      END IF
      
    ELSE     !  Case where NY .ne. 1 (2D problem)
      
      IF (jx /= 1) THEN
        jdum=jx-1

        IF (species_diffusion) THEN

          DO i2 = 1,ncomp
            fgradsum = 0.0
            fjwtchg = 0.0
            DO i = 1,ncomp
              fgradsum = fgradsum + a_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jdum,jy,jz)
              fjwtchg = fjwtchg + 0.5*dstar(jdum,jy,jz)*chg(i)*fjac_chg(i2,i,jdum,jy,jz)
            END DO
            DO i = 1,ncomp
              term1 = a_d(jx,jy,jz)*fjac_d(i2,i,jdum,jy,jz)
              term2 = 0.5*dstar(jdum,jy,jz)*fjac_chg(i2,i,jdum,jy,jz)

              fanalyt(i,i2) = df*(term1      &
                - migration_deriv(sumsigma_w,sigma_w(i),dgradw,term2,fjwtchg,fgradsum))
!              fanalyt(i,i2) = df*term1
            END DO
          END DO
        END IF
        
        DO i = 1,ncomp
          ind = (j-1)*(neqn) + i
          
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_WEST) = xgram(jdum,jy,jz)*df*a(jx,jy,jz)*fjac(i2,i,jdum,jy,jz)
          END DO

          IF (ierode == 1) THEN
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,i,JAC_WEST) = alf(ind2,i,JAC_WEST) + df*abu(jx,jy,jz)*fch(i,i2,jdum,jy,jz)
            END DO
          END IF

          IF (isaturate == 1) THEN
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,i,JAC_WEST) = alf(ind2,i,JAC_WEST) + df*ag(jx,jy,jz)*fgas(i2,i,jdum,jy,jz)
            END DO
          END IF

          IF (species_diffusion) THEN
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,i,JAC_WEST) = alf(ind2,i,JAC_WEST) + fanalyt(i,i2)
            END DO
          END IF
          
          IF (ierode == 1) THEN
            DO ix2 = 1,nexchange
              ind2 = ix2+ncomp
              alf(ind2,i,JAC_WEST) = df*abu(jx,jy,jz)*fch(i,ix2+ncomp,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              ind2 = is2+ncomp+nexchange
              alf(ind2,i,JAC_WEST) = df*abu(jx,jy,jz)*         &
                 fch(i,is2+ncomp+nexchange,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              ind2 = npt2+ncomp+nexchange+nsurf
              alf(ind2,i,JAC_WEST) = df*abu(jx,jy,jz)*         &
                 fjpotncomp(npt2,i,jdum,jy,jz)
            END DO
          END IF

        END DO
        
        IF (ierode == 1) THEN
          DO is = 1,nsurf
            ind = (j-1)*(neqn) + is+ncomp+nexchange
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,is+ncomp+nexchange,JAC_WEST) = df*abu(jx,jy,jz)*   &
                 fsurf(is,i2,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              ind2 = is2+ncomp+nexchange
              alf(ind2,is+ncomp+nexchange,JAC_WEST) = df*abu(jx,jy,jz)*   &
                 fsurf(is,is2+ncomp,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              ind2 = npt2+ncomp+nexchange+nsurf
              alf(ind2,is+ncomp+nexchange,JAC_WEST) = df*abu(jx,jy,jz)*   &
                 fjpotnsurf(npt2,is,jdum,jy,jz)
            END DO
          END DO
        END IF
        
      END IF
      
      IF (jx /= nx) THEN
        jdum=jx+1

        IF (species_diffusion) THEN
          DO i2 = 1,ncomp
            fgradsum = 0.0
            fjwtchg = 0.0
            DO i = 1,ncomp
              fgradsum = fgradsum + c_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jdum,jy,jz)
              fjwtchg = fjwtchg + 0.5*dstar(jdum,jy,jz)*chg(i)*fjac_chg(i2,i,jdum,jy,jz)
            END DO
            DO i = 1,ncomp
              term1 = c_d(jx,jy,jz)*fjac_d(i2,i,jdum,jy,jz)
              term2 = 0.5*dstar(jdum,jy,jz)*fjac_chg(i2,i,jdum,jy,jz)

              fanalyt(i,i2) = df*(term1        &
                - migration_deriv(sumsigma_e,sigma_e(i),dgrade,term2,fjwtchg,fgradsum))
!              fanalyt(i,i2) = df*term1
            END DO
          END DO
        END IF

        DO i = 1,ncomp
          ind = (j-1)*(neqn) + i

          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_EAST) = xgram(jdum,jy,jz)*df*c(jx,jy,jz)*fjac(i2,i,jdum,jy,jz)
          END DO

          IF (ierode == 1) THEN
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,i,JAC_EAST) = alf(ind2,i,JAC_EAST) + df*cbu(jx,jy,jz)*      &
                 fch(i,i2,jdum,jy,jz)
            END DO
          END IF

          IF (isaturate == 1) THEN
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,i,JAC_EAST) = alf(ind2,i,JAC_EAST) + df*cg(jx,jy,jz)*fgas(i2,i,jdum,jy,jz)
            END DO
          END IF

          IF (species_diffusion) THEN
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,i,JAC_EAST) = alf(ind2,i,JAC_EAST) + fanalyt(i,i2)
            END DO
          END IF
          
          IF (ierode == 1) THEN
            DO ix2 = 1,nexchange
              ind2 =ix2+ncomp
              alf(ind2,i,JAC_EAST) = df*cbu(jx,jy,jz)*fch(i,ix2+ncomp,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              ind2 = is2+ncomp+nexchange
              alf(ind2,i,JAC_EAST) = df*cbu(jx,jy,jz)*              &
                 fch(i,is2+ncomp+nexchange,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              ind2 = npt2+ncomp+nexchange+nsurf
              alf(ind2,i,JAC_EAST) = df*cbu(jx,jy,jz)*              &
                 fjpotncomp(npt2,i,jdum,jy,jz)
            END DO
          END IF
          
        END DO
        
        IF (ierode == 1) THEN
          DO is = 1,nsurf
            ind = (j-1)*(neqn) + is+ncomp+nexchange
            DO i2 = 1,ncomp
              ind2 = i2
              alf(ind2,is+ncomp+nexchange,JAC_EAST) = df*cbu(jx,jy,jz)*     &
                 fsurf(is,i2,jdum,jy,jz)
            END DO
            DO is2 = 1,nsurf
              ind2 = is2+ncomp+nexchange
              alf(ind2,is+ncomp+nexchange,JAC_EAST) = df*cbu(jx,jy,jz)*     & 
                 fsurf(is,is2+ncomp,jdum,jy,jz)
            END DO
            DO npt2 = 1,npot
              ind2 = npt2+ncomp+nexchange+nsurf
              alf(ind2,is+ncomp+nexchange,JAC_EAST) = df*cbu(jx,jy,jz)*     & 
                 fjpotnsurf(npt2,is,jdum,jy,jz)
            END DO
          END DO
        END IF
        
      END IF
    END IF
    
    END BLOCK blk_x_neighbors
    blk_y_neighbors: BLOCK
    IF (ny == 1) EXIT blk_y_neighbors
    
    IF (jy /= ny) THEN
      jdum=jy+1

      IF (species_diffusion) THEN
        DO i2 = 1,ncomp
          fgradsum = 0.0
          fjwtchg = 0.0
          DO i = 1,ncomp
            fgradsum = fgradsum + d_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jdum,jz)
            fjwtchg = fjwtchg + 0.5*dstar(jx,jdum,jz)*chg(i)*fjac_chg(i2,i,jx,jdum,jz)
          END DO
          DO i = 1,ncomp
            term1 = d_d(jx,jy,jz)*fjac_d(i2,i,jx,jdum,jz)
            term2 = 0.5*dstar(jx,jdum,jz)*fjac_chg(i2,i,jx,jdum,jz)

            fanalyt(i,i2) = df*(term1      &
              - migration_deriv(sumsigma_n,sigma_n(i),dgradn,term2,fjwtchg,fgradsum))
!            fanalyt(i,i2) = df*term1
          END DO
        END DO
      END IF

      DO i = 1,ncomp
        ind = (j-1)*(neqn) + i

        DO i2 = 1,ncomp
          ind2 = i2
          alf(ind2,i,JAC_NORTH) = xgram(jx,jdum,jz)*df*d(jx,jy,jz)*fjac(i2,i,jx,jdum,jz)
        END DO
        
        IF (ierode == 1) THEN
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_NORTH) = alf(ind2,i,JAC_NORTH) + df*dbu(jx,jy,jz)*fch(i,i2,jx,jdum,jz)
          END DO
        END IF

        IF (isaturate == 1) THEN
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_NORTH) = alf(ind2,i,JAC_NORTH) + df*dg(jx,jy,jz)*fgas(i2,i,jx,jdum,jz)
          END DO
        END IF

        IF (species_diffusion) THEN
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_NORTH) = alf(ind2,i,JAC_NORTH) + fanalyt(i,i2)
          END DO
        END IF
        
        IF (ierode == 1) THEN
          DO ix2 = 1,nexchange
            ind2 = ix2+ncomp
            alf(ind2,i,JAC_NORTH) = df*dbu(jx,jy,jz)*fch(i,ix2+ncomp,jx,jdum,jz)
          END DO
          DO is2 = 1,nsurf
            ind2 = is2+ncomp+nexchange
            alf(ind2,i,JAC_NORTH) = df*dbu(jx,jy,jz)*fch(i,is2+ncomp+nexchange,jx,jdum,jz)
          END DO
          DO npt2 = 1,npot
            ind2 = npt2+ncomp+nexchange+nsurf
            alf(ind2,i,JAC_NORTH) = df*dbu(jx,jy,jz)*   &
               fjpotncomp(npt2,i,jx,jdum,jz)
          END DO
        END IF
        
      END DO
      
      IF (ierode == 1) THEN
        DO is = 1,nsurf
          ind = (j-1)*neqn + is+ncomp+nexchange
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,is+ncomp+nexchange,JAC_NORTH) = df*dbu(jx,jy,jz)*fsurf(is,i2,jx,jdum,jz)
          END DO
          DO is2 = 1,nsurf
            ind2 = is2+ncomp+nexchange
            alf(ind2,is+ncomp+nexchange,JAC_NORTH) = df*dbu(jx,jy,jz)*fsurf(is,is2+ncomp,jx,jdum,jz)
          END DO
          DO npt2 = 1,npot
            ind2 = npt2+ncomp+nexchange+nsurf
            alf(ind2,is+ncomp+nexchange,JAC_NORTH) = df*dbu(jx,jy,jz)*   &
                 fjpotnsurf(npt2,is,jx,jdum,jz)
          END DO
        END DO
      END IF
      
    END IF

    IF (jy /= 1) THEN
      jdum=jy-1

      IF (species_diffusion) THEN
        DO i2 = 1,ncomp
          fgradsum = 0.0
          fjwtchg = 0.0
          DO i = 1,ncomp
            fgradsum = fgradsum + f_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jdum,jz)
            fjwtchg = fjwtchg + 0.5*dstar(jx,jdum,jz)*chg(i)*fjac_chg(i2,i,jx,jdum,jz)
          END DO
          DO i = 1,ncomp
            term1 = f_d(jx,jy,jz)*fjac_d(i2,i,jx,jdum,jz)
            term2 = 0.5*dstar(jx,jdum,jz)*fjac_chg(i2,i,jx,jdum,jz)

            fanalyt(i,i2) = df*(term1      &
              - migration_deriv(sumsigma_s,sigma_s(i),dgrads,term2,fjwtchg,fgradsum))
!            fanalyt(i,i2) = df*term1
          END DO
        END DO
      END IF

      DO i = 1,ncomp
        ind = (j-1)*neqn + i

        DO i2 = 1,ncomp
          ind2 = i2
          alf(ind2,i,JAC_SOUTH) = xgram(jx,jdum,jz)*df*f(jx,jy,jz)*fjac(i2,i,jx,jdum,jz)
        END DO

        IF (ierode == 1) THEN
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_SOUTH) = alf(ind2,i,JAC_SOUTH) + df*fbu(jx,jy,jz)*fch(i,i2,jx,jdum,jz)
          END DO
        END IF

        IF (isaturate == 1) THEN
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_SOUTH) = alf(ind2,i,JAC_SOUTH) + df*fg(jx,jy,jz)*fgas(i2,i,jx,jdum,jz)
          END DO
        END IF

        IF (species_diffusion) THEN
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,i,JAC_SOUTH) = alf(ind2,i,JAC_SOUTH) + fanalyt(i,i2)
          END DO
        END IF
        
        IF (ierode == 1) THEN

          DO ix2 = 1,nexchange
            ind2= ix2+ncomp
            alf(ind2,i,JAC_SOUTH) = df*fbu(jx,jy,jz)*fch(i,ix2+ncomp,jx,jdum,jz)
          END DO
          DO is2 = 1,nsurf
            ind2 =is2+ncomp+nexchange
            alf(ind2,i,JAC_SOUTH) = df*fbu(jx,jy,jz)*fch(i,is2+ncomp+nexchange,jx,jdum,jz)
          END DO
          DO npt2 = 1,npot
            ind2 =npt2+ncomp+nexchange+nsurf
            alf(ind2,i,JAC_SOUTH) = df*fbu(jx,jy,jz)*    &
                fjpotncomp(npt2,i,jx,jdum,jz)
          END DO
        END IF
      END DO
      
      IF (ierode == 1) THEN
        DO is = 1,nsurf
          ind = (j-1)*neqn + is+ncomp+nexchange
          DO i2 = 1,ncomp
            ind2 = i2
            alf(ind2,is+ncomp+nexchange,JAC_SOUTH) = df*fbu(jx,jy,jz)*fsurf(is,i2,jx,jdum,jz)
          END DO
          DO is2 = 1,nsurf
            ind2 = is2+ncomp+nexchange
            alf(ind2,is+ncomp+nexchange,JAC_SOUTH) = df*fbu(jx,jy,jz)*fsurf(is,is2+ncomp,jx,jdum,jz)
          END DO
          DO npt2 = 1,npot
            ind2 = npt2+ncomp+nexchange+nsurf
            alf(ind2,is+ncomp+nexchange,JAC_SOUTH) = df*fbu(jx,jy,jz)*   &
                fjpotnsurf(npt2,is,jx,jdum,jz)
          END DO
        END DO
      END IF
      
    END IF
    
    END BLOCK blk_y_neighbors
    CALL SYSTEM_CLOCK(COUNT=neighbor_end)
    neighbor_alf_wall_total = neighbor_alf_wall_total + &
      REAL(neighbor_end-neighbor_start,REAL64)/REAL(count_rate,REAL64)
    
    blk_sources: BLOCK
    source = 0.0d0

    !IF ((transpifix .OR. transpitimeseries) .AND. Richards) THEN
    !  if (ny == 1 .AND. nz == 1) THEN
    !  A_transpi = dyy(jy) * dzz(jx,jy,jz)
    !  source = source - xgram(jx,jy,jz)*transpirate_cell(jx)*A_transpi*rotemp/CellVolume
    !ENDIF
    !ENDIF

    IF (wells) THEN
   
      DO npz = 1,npump(jx,jy,jz)
        IF (qg(npz,jx,jy,jz) > 0.0) THEN       ! Injection well
          CONTINUE                             ! Source term on R.H.S.
        ELSE IF (qg(npz,jx,jy,jz) < 0.0) THEN  ! Pumping well, S(i,j) unknown
          source = source + xgram(jx,jy,jz)*qg(npz,jx,jy,jz)*rotemp/CellVolume   !!  GIMRT source term in m^3/year
        ELSE
          CONTINUE
        END IF
      END DO

    ELSE IF (pumptimeseries) THEN
      IF (npump(jx,jy,jz)>0) THEN
        CALL interp3(time,delt,tpump,qgt(:),qg(1,jx,jy,jz),size(qgt(:)))
        ELSE
        qg(1,jx,jy,jz)=0
        END IF
      IF (qg(1,jx,jy,jz) > 0.0) THEN       !  Injection well
        CONTINUE                ! Source term on R.H.S.
      ELSE IF (qg(1,jx,jy,jz) < 0.0) THEN  ! Pumping well, S(i,j) unknown
        source = source + xgram(jx,jy,jz)*qg(1,jx,jy,jz)*rotemp/CellVolume   !!  GIMRT source term in m^3/year
      ELSE
        CONTINUE
      END IF
    END IF
    
    END BLOCK blk_sources
    blk_diffusion_jacobian: BLOCK
    IF (species_diffusion) THEN
      fanalyt = 0.0d0

      SELECT CASE (MERGE(1,0,nx > 1) + MERGE(2,0,ny > 1))
      CASE (1)

        DO i2 = 1,ncomp
          fgradsume = 0.0
          fgradsumw = 0.0
          fjwtchg = 0.0
          DO i = 1,ncomp
            fgradsume = fgradsume - c_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fgradsumw = fgradsumw - a_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fjwtchg = fjwtchg + 0.5*dstar(jx,jy,jz)*chg(i)*fjac_chg(i2,i,jx,jy,jz)
          END DO
          DO i = 1,ncomp
            term1 = -fjac_d(i2,i,jx,jy,jz)*( a_d(jx,jy,jz)+c_d(jx,jy,jz) )
            term2 = 0.5*dstar(jx,jy,jz)*fjac_chg(i2,i,jx,jy,jz)

            fgradsum = fgradsumw + fgradsume





              
            fanalyt(i,i2) = df*(  term1  &
              - migration_deriv(sumsigma_w,sigma_w(i),dgradw,term2,fjwtchg,fgradsumw)  &
              - migration_deriv(sumsigma_e,sigma_e(i),dgrade,term2,fjwtchg,fgradsume)  )

              
!            fanalyt(i,i2) = df* term1  

          END DO
        END DO

      CASE (2)  ! Y-direction only
        DO i2 = 1,ncomp
          fgradsumn = 0.0
          fgradsums = 0.0
          fjwtchg = 0.0
          DO i = 1,ncomp
            fgradsumn = fgradsumn - d_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fgradsums = fgradsums - f_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fjwtchg = fjwtchg + 0.5*dstar(jx,jy,jz)*chg(i)*fjac_chg(i2,i,jx,jy,jz)
          END DO
          DO i = 1,ncomp
            term1 = -fjac_d(i2,i,jx,jy,jz)*( d_d(jx,jy,jz)+f_d(jx,jy,jz) )
            term2 = 0.5*dstar(jx,jy,jz)*fjac_chg(i2,i,jx,jy,jz)

            fanalyt(i,i2) = df*(  term1  &
              - migration_deriv(sumsigma_s,sigma_s(i),dgrads,term2,fjwtchg,fgradsums)  &
              - migration_deriv(sumsigma_n,sigma_n(i),dgradn,term2,fjwtchg,fgradsumn)  )

            
!            fanalyt(i,i2) = df* term1  
            continue
          END DO
        END DO
      CASE (3)  ! 2-D problem
        DO i2 = 1,ncomp
          fgradsume = 0.0
          fgradsumw = 0.0
          fgradsumn = 0.0
          fgradsums = 0.0
          fjwtchg = 0.0
          DO i = 1,ncomp
            fgradsume = fgradsume - c_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fgradsumw = fgradsumw - a_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fgradsumn = fgradsumn - d_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fgradsums = fgradsums - f_d(jx,jy,jz)*chg(i)*fjac_d(i2,i,jx,jy,jz)
            fjwtchg = fjwtchg + 0.5*dstar(jx,jy,jz)*chg(i)*fjac_chg(i2,i,jx,jy,jz)
          END DO
          DO i = 1,ncomp
            term1 = -fjac_d(i2,i,jx,jy,jz)*( a_d(jx,jy,jz)+c_d(jx,jy,jz)+d_d(jx,jy,jz)+f_d(jx,jy,jz) )
            term2 = 0.5*dstar(jx,jy,jz)*fjac_chg(i2,i,jx,jy,jz)

            fanalyt(i,i2) = df*(  term1  &
              - migration_deriv(sumsigma_w,sigma_w(i),dgradw,term2,fjwtchg,fgradsumw)  &
              - migration_deriv(sumsigma_e,sigma_e(i),dgrade,term2,fjwtchg,fgradsume)  &
              - migration_deriv(sumsigma_s,sigma_s(i),dgrads,term2,fjwtchg,fgradsums)  &
              - migration_deriv(sumsigma_n,sigma_n(i),dgradn,term2,fjwtchg,fgradsumn)  )

            
!            fanalyt(i,i2) = df* term1  
            continue
          END DO
        END DO
      END SELECT

    END IF
    END BLOCK blk_diffusion_jacobian

!  Surface charge calculation

    CALL SurfaceCharge(ncomp,nspec,nsurf,nsurf_sec,npot,jx,jy,jz,time)

    sqrt_sion = SQRT(sion(jx,jy,jz))

    DO npt = 1,npot
      ind = (j-1)*(neqn) + npt+ncomp+nexchange+nsurf
      k = kpot(npt)
      HyperbolicSine = SINH(LogPotential(npt,jx,jy,jz) )
!!      fxx(ind) = 0.1174*sqrt_sion*HyperbolicSine - surfcharge(ksurf(ispot(npt)))
      fxx(ind) = 0.1174*sqrt_sion*HyperbolicSine - surfcharge( k )
    END DO
    
    blk_primary_jacobian: BLOCK
    CALL SYSTEM_CLOCK(COUNT=primary_start)
    DO i = 1,ncomp
      ind = (j-1)*(neqn) + i
      
      sumrct = 0.0d0
      sumrd = 0.0d0

      ! Accumulate the mineral residual and Jacobian in the same rate-entry order.
      IF (nradmax > 0) THEN
        DO k = 1,nkin
          DO np = 1,nreactmin(k)
            IF (rmin(np,k) >= 0.0) THEN
              sumrct = sumrct + decay_correct(i,k)*mumin(np,k,i)*rmin(np,k)
              IF (mumin(np,k,i) /= 0.0) THEN
                DO i2 = 1,ncomp+nexchange+nsurf
                  sumrd(i2) = sumrd(i2) + decay_correct(i,k)*mumin(np,k,i)*jac_rmin(i2,np,k)
                END DO
              END IF
            ELSE
              sumrct = sumrct + decay_correct(i,k)*mumin_decay(np,k,i,jx,jy,jz)*rmin(np,k)
              IF (mumin(np,k,i) /= 0.0) THEN
                DO i2 = 1,ncomp+nexchange+nsurf
                  sumrd(i2) = sumrd(i2) + decay_correct(i,k)*mumin_decay(np,k,i,jx,jy,jz)*jac_rmin(i2,np,k)
                END DO
              END IF
            END IF
          END DO
        END DO
      ELSE
        DO k = 1,nkin
          DO np = 1,nreactmin(k)
            sumrct = sumrct + mumin(np,k,i)*rmin(np,k)
            IF (mumin(np,k,i) /= 0.0) THEN
              !$OMP SIMD
              DO i2 = 1, ncomp+nexchange+nsurf
                sumrd(i2) = sumrd(i2) + decay_correct(i,k)*mumin(np,k,i)*jac_rmin(i2,np,k)
              END DO
              !$OMP END SIMD
            END IF
          END DO
        END DO
      END IF

      sumkin = 0.0
      DO ir = 1,ikin
        sumkin = sumkin - mukin(ir,i)*raq_tot(ir,jx,jy,jz)
      END DO
      
!  Update the residual, adding reaction terms and exchange terms
      
      fxx(ind) = fxx(ind) + MultiplyCell*(sumrct + 0.5*(satl+satlold)*xgram(jx,jy,jz)*portemp*rotemp*sumkin)
!!!      fxx(ind) = fxx(ind) + MultiplyCell*(sumrct)
      
      sumjackin = 0.0d0
      DO ir = 1,ikin
        IF (mukin(ir,i) /= 0.0) THEN
          DO i2 = 1,ncomp
            sumjackin(i2) = sumjackin(i2) - mukin(ir,i)*rdkin(ir,i2)
          END DO
        END IF
      END DO

      IF (ierode == 1) THEN 
        
        DO i2 = 1,ncomp        
          ind2 = i2                
          rxnmin = sumrd(i2)
          rxnaq =  0.5*(satl+satlold)*xgram(jx,jy,jz)*portemp*rotemp*sumjackin(i2)
          IF (i /= ikh2o) THEN
            aq_accum = H2Oreacted(jx,jy,jz)*satl*xgram(jx,jy,jz)*r*portemp*rotemp*fjac(i2,i,jx,jy,jz)  &
               *(1.0 + Retardation*distrib(i) )
          ELSE
            aq_accum = satl*xgram(jx,jy,jz)*r*portemp*rotemp*fjac(i2,i,jx,jy,jz)  
          END IF
          source_jac = source*fjac(i2,i,jx,jy,jz)  
          ex_accum = r*fch(i,i2,jx,jy,jz)
          ex_transport = df*(ebu(jx,jy,jz)+bbu(jx,jy,jz))*fch(i,i2,jx,jy,jz)
          alf(ind2,i,JAC_CENTER) = MultiplyCell*(rxnmin + rxnaq + aq_accum + ex_accum - source_jac)         &
               + xgram(jx,jy,jz)*df*(e(jx,jy,jz)+b(jx,jy,jz))*fjac(i2,i,jx,jy,jz) + ex_transport  

        END DO   ! end of I2 loop

        DO ix2 = 1,nexchange
          ind2 = ix2+ncomp
          rxnmin = sumrd(ix2+ncomp)
          ex_accum =r*fch(i,ix2+ncomp,jx,jy,jz)
          ex_transport = df*( ebu(jx,jy,jz) + bbu(jx,jy,jz) )*fch(i,ix2+ncomp,jx,jy,jz)
          alf(ind2,i,JAC_CENTER) = MultiplyCell*(ex_accum + rxnmin) + ex_transport
        END DO

        DO is2 = 1,nsurf
          ind2 = is2+ncomp+nexchange
          rxnmin = sumrd(is2+ncomp+nexchange)
          surf_accum = r*fch(i,is2+ncomp+nexchange,jx,jy,jz)
          surf_transport = df*      &
             ( ebu(jx,jy,jz) + bbu(jx,jy,jz) )*fch(i,is2+ncomp+nexchange,jx,jy,jz)
          alf(ind2,i,JAC_CENTER) = MultiplyCell*(surf_accum + rxnmin) + surf_transport 
        END DO

!!  Dependence of the total aqueous concentration on the potential
        DO npt2 = 1,npot
          ind2 = npt2+ncomp+nexchange+nsurf
!          rxnmin = sumrd(is2+ncomp+nexchange)
          pot_accum = r*fjpotncomp(npt2,i,jx,jy,jz)
          pot_transport = df*      &
             ( ebu(jx,jy,jz) + bbu(jx,jy,jz) )*fjpotncomp(npt2,i,jx,jy,jz)
          alf(ind2,i,JAC_CENTER) = MultiplyCell*pot_accum + pot_transport !  + rxnmin

!  NOTE:  Need to add dependence of reaction rate on potentials (if surface complex is in 
!         reaction rate

        END DO
!!  ***************************************************************
      
      ELSE    !! Following is for no burial/erosion

        DO i2 = 1,ncomp        
          ind2 = i2                
          rxnmin = sumrd(i2)

          rxnaq = satl*xgram(jx,jy,jz)*portemp*rotemp*sumjackin(i2)

          IF (i /= ikh2o) THEN
            aq_accum = H2Oreacted(jx,jy,jz)*satl*xgram(jx,jy,jz) * portemp * rotemp * fjac(i2,i,jx,jy,jz) *  &
                (1.0 + Retardation*distrib(i) )  /delt
          ELSE
            aq_accum = satl * xgram(jx,jy,jz) * portemp * rotemp * fjac(i2,i,jx,jy,jz)  /delt
          END IF

          source_jac = source*fjac(i2,i,jx,jy,jz) 
          ex_accum = r*fch_local(i,i2) 
          alf(ind2,i,JAC_CENTER) = MultiplyCell*(rxnmin + rxnaq + aq_accum + ex_accum - source_jac)   &
               + xgram(jx,jy,jz)*df*(e(jx,jy,jz)+b(jx,jy,jz))*fjac(i2,i,jx,jy,jz) 
          continue

        END DO   ! end of I2 loop

        DO ix2 = 1,nexchange
          ind2 = ix2+ncomp
          rxnmin = sumrd(ix2+ncomp)
          ex_accum = r*fch_local(i,ix2+ncomp)
          alf(ind2,i,JAC_CENTER) = MultiplyCell*(ex_accum + rxnmin)
        END DO

        DO is2 = 1,nsurf
          ind2 = is2+ncomp+nexchange
          rxnmin = sumrd(is2+ncomp+nexchange)
          surf_accum = r*fch_local(i,is2+ncomp+nexchange)
          alf(ind2,i,JAC_CENTER) = MultiplyCell*(surf_accum + rxnmin)
        END DO

!!  Dependence of the total aqueous concentration on the potential
        DO npt2 = 1,npot
          ind2 = npt2+ncomp+nexchange+nsurf
!          rxnmin = sumrd(is2+ncomp+nexchange)
          pot_accum = fjpotncomp(npt2,i,jx,jy,jz)/delt
          alf(ind2,i,JAC_CENTER) = MultiplyCell*pot_accum  !  + rxnmin
!!!          alf(ind2,i,JAC_CENTER) = 0.0d0
!  NOTE:  Need to add dependence of reaction rate on potentials (if surface complex is in 
!         reaction rate
        END DO 
!!  ***************************************************************

      END IF

      IF (isaturate == 1) THEN
        DO i2 = 1,ncomp     
          ind2 = i2      
          alf(ind2,i,JAC_CENTER) = alf(ind2,i,JAC_CENTER) + MultiplyCell*satgas*portemp*r*fgas(i2,i,jx,jy,jz)    &
             + df*(bg(jx,jy,jz)+eg(jx,jy,jz))*fgas(i2,i,jx,jy,jz)
        END DO   ! end of I2 loop
      END IF

      IF (species_diffusion) THEN
        DO i2 = 1,ncomp
          ind2 = i2
          alf(ind2,i,JAC_CENTER) = alf(ind2,i,JAC_CENTER) + fanalyt(i,i2)
        END DO
      END IF

      IF (ihindmarsh == 1 .AND. nxyz == nx .AND. nx /= 1) THEN
        DO i2 = 1,neqn
          aah(i,i2,jx) = alf(i2,i,JAC_CENTER)
        END DO
      END IF
      
    END DO     ! end of I primary species loop
    CALL SYSTEM_CLOCK(COUNT=primary_end)
    primary_alf_wall_total = primary_alf_wall_total + &
      REAL(primary_end-primary_start,REAL64)/REAL(count_rate,REAL64)
    END BLOCK blk_primary_jacobian

!!! Start of IX exchange loop
    
    DO ix = 1,nexchange
      sum = 0.0
      do nex = 1,nexch_sec
        sum = sum + muexc(nex,ix+ncomp)*spex10(nex+nexchange,jx,jy,jz)
      end do
      totex(ix) = sum
    end do
    
    DO ix = 1,nexchange

      ind = (j-1)*(neqn) + ix+ncomp

! Update the residual

      IF (iexc == 1 .OR. iexc == 3) THEN
!!        fxx(ind) = (totex(ix) - exchangesites(ix,jx,jy,jz))
        fxx(ind) = (sumactivity(ix) - 1.0)
      ELSE
        fxx(ind) = sumactivity(ix) - 1.0
      END IF

      DO i2 = 1,ncomp+nexchange
        ind2 = i2
        alf(ind2,ix+ncomp,JAC_CENTER) = fexch(ix+ncomp,i2)
!!        alf(ind2,ix+ncomp,JAC_CENTER) = fexch(ix+ncomp,i2)
      END DO

      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        DO i2 = 1,ncomp+nexchange
          ind2 = i2
          aah(ix+ncomp,i2,jx) = alf(ind2,ix+ncomp,JAC_CENTER)
        END DO
      END IF

    END DO     ! end of IX exchange loop
    
!!! Start of IS surface complex loop
    
    DO is = 1,nsurf

      ind = (j-1)*(neqn) + is+ncomp+nexchange
     
      IF (ierode == 1) THEN
      
        DO i2 = 1,ncomp
          ind2 = i2
          surf_accum = r*fsurf(is,i2,jx,jy,jz)
          surf_transport = df*(bbu(jx,jy,jz)+ebu(jx,jy,jz))*fsurf(is,i2,jx,jy,jz)
          alf(ind2,is+ncomp+nexchange,JAC_CENTER) = MultiplyCell*(surf_accum) + surf_transport
        END DO

        DO is2 = 1,nsurf
          ind2 = is2+ncomp+nexchange
          surf_accum = r* fsurf(is,is2+ncomp,jx,jy,jz)
          surf_transport = df*(bbu(jx,jy,jz)+ebu(jx,jy,jz))*fsurf(is,is2+ncomp,jx,jy,jz)
          alf(ind2,is+ncomp+nexchange,JAC_CENTER) = MultiplyCell*(surf_accum) + surf_transport
        END DO

!!  Dependence of the total surface complex concentration on the potential
        DO npt2 = 1,npot
          ind2 = npt2+ncomp+nexchange+nsurf
          pot_accum = r*fjpotnsurf(npt2,is,jx,jy,jz)
          pot_transport = df*(bbu(jx,jy,jz)+ebu(jx,jy,jz))*     &
               fjpotnsurf(npt2,is,jx,jy,jz)
          alf(ind2,is+ncomp+nexchange,JAC_CENTER) = MultiplyCell*(pot_accum) + pot_transport
        END DO
!!  ***********************************************************************
      
      ELSE

        DO i2 = 1,ncomp
          ind2 = i2
          surf_accum = r*fsurf_local(is,i2)
          alf(ind2,is+ncomp+nexchange,JAC_CENTER) = MultiplyCell*(surf_accum)
        END DO

        DO is2 = 1,nsurf
          ind2 = is2+ncomp+nexchange
          surf_accum = r*fsurf_local(is,is2+ncomp)
          alf(ind2,is+ncomp+nexchange,JAC_CENTER) = MultiplyCell*(surf_accum)
        END DO

!!  Dependence of the total surface complex concentration on the potential
        DO npt2 = 1,npot
          ind2 = npt2+ncomp+nexchange+nsurf
          pot_accum = fjpotnsurf(npt2,is,jx,jy,jz)/delt
          alf(ind2,is+ncomp+nexchange,JAC_CENTER) = MultiplyCell*(pot_accum) 
        END DO
!!  ***********************************************************************

      END IF
      
      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        DO i2 = 1,neqn
          aah(is+ncomp+nexchange,i2,jx) = alf(i2,is+ncomp+nexchange,JAC_CENTER)
        END DO
      END IF
      
    END DO           !  End of IS surface complex loop

!  Jacobian entries:  Dependence of residual of surface potential equation on 
!     other unknowns (ncomp,nsurf,npot)
    
!!! Start of NPT electrical potential loop
    
    DO npt = 1,npot

      ncol = npt + ncomp + nexchange + nsurf
      k = kpot(npt)       !!  One to one correspondence between potential and mineral surface (k)

      IF (volinByGrid(k,jx,jy,jz) == 0.0d0 .AND. volfx(k,jx,jy,jz) < voltemp(k,jinit(jx,jy,jz)) ) THEN
        correct = wtmin(k)*specificByGrid(k,jx,jy,jz)*voltemp(k,jinit(jx,jy,jz))/volmol(k)   !!  m^2 mineral/m^3 BV
      ELSE
        volMinimum = volfx(k,jx,jy,jz)
        if (volMinimum < 1.0D-15) then
          volMinimum = 1.0D-15
        end if
        correct = wtmin(k)*specificByGrid(k,jx,jy,jz)*volMinimum/volmol(k)   !!  m^2 mineral/m^3 BV
      END IF
 
!!  Dependence of the potential on primary species concentrations
      DO i2 = 1,ncomp
        ind2 = i2
        sum = 0.0
        DO ns = 1,nsurf_sec
          IF (ksurf(islink(ns)) == kpot(npt)) THEN
            sum = sum - musurf(ns,i2)*zsurf(ns+nsurf)*spsurf10(ns+nsurf,jx,jy,jz)*faraday/correct
          END IF
        END DO
        alf(ind2,ncol,JAC_CENTER) = sum
      END DO

!!  Dependence of the potential on surface complex concentrations
      DO is2 = 1,nsurf
        ind2 = is2+ncomp+nexchange
        sum = 0.0d0
        DO ns = 1,nsurf_sec
!!        Add on secondary surface complex if it is associated with the npt potential
          IF (ksurf(islink(ns)) == kpot(npt)) THEN
            sum = sum - musurf(ns,is2+ncomp)*zsurf(ns+nsurf)*spsurf10(ns+nsurf,jx,jy,jz)*faraday/correct
          END IF
        END DO
        alf(ind2,ncol,JAC_CENTER) = sum
!!      Add on primary surface complex if it is associated with the npt potential
        IF (ksurf(is2) == kpot(npt)) THEN
          alf(ind2,ncol,JAC_CENTER) =  alf(ind2,ncol,JAC_CENTER) - zsurf(is2)*spsurf10(is2,jx,jy,jz)*faraday/correct
        END IF

      END DO        !!  End of is2 loop

!!    Dependence of the potential equation on the potential (through the surface charge)
      DO npt2 = 1,npot
        sum = 0.0
        nrow = npt2 + ncomp + nexchange + nsurf
          DO ns = 1,nsurf_sec
            delta_z = zsurf(ns+nsurf) - zsurf(islink(ns))
            IF (ksurf(islink(ns)) == kpot(npt) .AND. kpot(npt2) == kpot(npt)) THEN
              sum = sum - zsurf(ns+nsurf)*spsurf10(ns+nsurf,jx,jy,jz)*delta_z*2.0
            END IF
          END DO

        IF (nrow == ncol) THEN
           alf(nrow,ncol,JAC_CENTER) = 0.1174d0*sqrt_sion*COSH(LogPotential(npt,jx,jy,jz)) - sum*faraday/correct
        ELSE
!!!           alf(nrow,ncol,JAC_CENTER) =  -sum*faraday/correct
          alf(nrow,ncol,JAC_CENTER) = 0.0d0
        END IF

      END DO    !!!  End of npt2 (potential) loop
      
!!   *********************************************************************************

      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        DO i2 = 1,neqn
          aah(ncol,i2,jx) = alf(i2,ncol,JAC_CENTER)
        END DO
      END IF

    END DO                   !!! End of NPT electrical potential loop
    
!!! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      
    blk_solution_chemistry: BLOCK

      ! Diagnostic target. timing_calls counts completed AssembleGlobal calls.
      INTEGER, PARAMETER :: probe_call = 100
      INTEGER :: probe_unit, probe_status, probe_species
      INTEGER(I4B) :: probe_shape(4)
      REAL(DP) :: probe_time, probe_delt
      CHARACTER(LEN=16) :: probe_mode
      CHARACTER(LEN=4096) :: probe_path

    CALL SYSTEM_CLOCK(COUNT=chemistry_start)
!!! --> Start of new functionality section (Ionic Strength and Activity of Water)
    
      pos_IonS       = ncomp + nexchange + nsurf + npot + 1
      pos_gammawater = ncomp + nexchange + nsurf + npot + 1 + 1

      probe_mode = ''
      IF (jx == 2 .AND. jy == 2 .AND. jz == 1 .AND. timing_calls == probe_call - 1) THEN
        CALL GET_ENVIRONMENT_VARIABLE('CRUNCH_CHEM_PROBE', probe_mode, STATUS=probe_status)
        IF (probe_status == -1) ERROR STOP 'CRUNCH_CHEM_PROBE value too long'
      END IF

      IF (probe_mode == 'capture' .OR. probe_mode == 'replay') THEN
        CALL GET_ENVIRONMENT_VARIABLE('CRUNCH_CHEM_SNAPSHOT', probe_path, STATUS=probe_status)
        IF (probe_status /= 0 .OR. LEN_TRIM(probe_path) == 0) ERROR STOP 'Set CRUNCH_CHEM_SNAPSHOT'
        probe_species = ncomp + nspec

        IF (probe_mode == 'capture') THEN
          OPEN(NEWUNIT=probe_unit, FILE=probe_path, STATUS='new', ACTION='write', &
               ACCESS='stream', FORM='unformatted')
          WRITE(probe_unit) ncomp, nspec, pos_IonS, pos_gammawater, time, delt
          WRITE(probe_unit) sion(jx,jy,jz), lngammawater(jx,jy,jz)
          WRITE(probe_unit) ulab(1:probe_species), chg(1:probe_species), sp10(1:probe_species,jx,jy,jz)
          WRITE(probe_unit) deriv_conc(ncomp+1:probe_species,1:ncomp,jx,jy,jz), &
                            deriv_conc(ncomp+1:probe_species,pos_IonS:pos_gammawater,jx,jy,jz)
          probe_time = time
          probe_delt = delt
        ELSE
          OPEN(NEWUNIT=probe_unit, FILE=probe_path, STATUS='old', ACTION='read', &
               ACCESS='stream', FORM='unformatted')
          READ(probe_unit) probe_shape, probe_time, probe_delt
          IF (ANY(probe_shape /= [ncomp,nspec,pos_IonS,pos_gammawater])) ERROR STOP 'Snapshot dimensions differ'
          READ(probe_unit) sion(jx,jy,jz), lngammawater(jx,jy,jz)
          READ(probe_unit) ulab(1:probe_species), chg(1:probe_species), sp10(1:probe_species,jx,jy,jz)
          CALL set_water_solute_mask()
          READ(probe_unit) deriv_conc(ncomp+1:probe_species,1:ncomp,jx,jy,jz), &
                           deriv_conc(ncomp+1:probe_species,pos_IonS:pos_gammawater,jx,jy,jz)
        END IF
        CLOSE(probe_unit)
      ELSE IF (LEN_TRIM(probe_mode) /= 0) THEN
        ERROR STOP 'CRUNCH_CHEM_PROBE must be capture or replay'
      END IF
      
!!! --> Add in residual for Ionic Strength
       
      der_residuals(pos_IonS,:) = 0D0
      
      ChargeSum = 0.0d0
      DO ik = 1,ncomp+nspec
        ChargeSum  = ChargeSum + sp10(ik,jx,jy,jz)*chg(ik)*chg(ik)
      END DO
      
!!!      sion(jx,jy,jz) = 0.5d0 * ChargeSum
      IonicStrength = sion(jx,jy,jz)
      
!!! Residual for ionic strength
      ind = (j-1)*(neqn) + pos_IonS
      fxx(ind) =  LOG( 0.5D0 * ChargeSum / IonicStrength)
      IF (sample_chemistry) CALL SYSTEM_CLOCK(COUNT=chemistry_cuts(1))
 
!!!  NOTE: First subscript points to residual, second to variable differentiated with respect to...
      
      !!! Derivative of ionic strength with respect to "icomp" primary species
      DO icomp = 1, ncomp
        sumder = 0D0
        ulabPrint = ulab(icomp)
        IF (ulabPrint(1:3) /= 'H2O' .and. ulabPrint(1:3) /= 'HHO') THEN
          sumder = sp10(icomp,jx,jy,jz)*chg(icomp)*chg(icomp)
          DO ksp = 1, nspec
            nk = ksp + ncomp
            sumder = sumder + chg(nk)*chg(nk) * deriv_conc(nk,icomp,jx,jy,jz)
          END DO
        END IF

        der_residuals(pos_IonS,icomp) = sumder / ChargeSum
        continue
        
      END DO  
      
!!! Derivative of ionic strength with respect to ionic strength (diagonal)
      pos_der = ncomp + nexchange + nsurf + npot + 1     !! Diagonal element 
      sumder = 0D0
      DO ksp = 1, nspec
        nk = ksp + ncomp
        sumder = sumder + chg(nk)*chg(nk) * deriv_conc(nk,pos_der,jx,jy,jz)
      END DO
      der_residuals(pos_IonS,pos_der) = sumder / ChargeSum - 1.0D0


!!! Derivative of ionic strength with respect to gamma water
      pos_der = ncomp + nexchange + nsurf + npot + 1 + 1
      sumder = 0D0
      DO ksp = 1, nspec
        nk = ksp + ncomp
        sumder = sumder + chg(nk)*chg(nk) * deriv_conc(nk,pos_der,jx,jy,jz)
      END DO
      der_residuals(pos_IonS,pos_der) = sumder / ChargeSum
      IF (sample_chemistry) CALL SYSTEM_CLOCK(COUNT=chemistry_cuts(2))
      
!!!             +++++++++++++++++++++++++++++++++
         
!!! --> Add in residual for activity of water
      
      der_residuals(pos_gammawater,:) = 0D0
      
      gammawater(jx,jy,jz) = EXP( lngammawater(jx,jy,jz) )
      gammaH2O = gammawater(jx,jy,jz)
      
      TotalMoles = 0.0d0
!!!      !$OMP SIMD REDUCTION(+:TotalMoles)
      DO ik = first_water_solute,ncomp+nspec
        IF (water_solute(ik)) TotalMoles = TotalMoles + sp10(ik,jx,jy,jz)
      END DO
!!!      !$OMP END SIMD
      
      ind = (j-1)*(neqn) + pos_gammawater
      
      CheckH2O = (1.0d0 - 0.017d0*TotalMoles)
      if (CheckH2O <= 0.d0) then
        write(*,*)
        write(*,*) ' Blew Sky High'
        write(*,*) ' No convergence:  !! FAIL !! '
        write(*,*) 'CheckH2O', CheckH2O
        STOP
      end IF
      
      fxx(ind) = LOG( CheckH2O/ gammaH2O )
      IF (sample_chemistry) CALL SYSTEM_CLOCK(COUNT=chemistry_cuts(3))
        
!!!   Derivative of activity of water (gammawater) with respect to primary species 

      DO icomp = first_water_solute, ncomp
        sumder = 0D0
        IF (water_solute(icomp)) THEN
          
          sumder = sp10(icomp,jx,jy,jz)
          !$OMP SIMD REDUCTION(+:sumder) PRIVATE(nk)
          DO ksp = 1, nspec
            nk = ncomp + ksp
            sumder = sumder + deriv_conc(nk,icomp,jx,jy,jz)
          END DO
          !$OMP END SIMD

        END IF

        der_residuals(pos_gammawater,icomp) = - 0.017D0 * sumder / (1.0D0 - 0.017D0 * TotalMoles) 

      END DO  

!!! Derivative of activity of water (gammawater) with respect to ionic strength
      
      pos_der = ncomp+nexchange+nsurf+npot + 1
      sumder = 0D0
      !$OMP SIMD REDUCTION(+:sumder) PRIVATE(nk)
      DO ksp = 1, nspec
        nk = ncomp + ksp
        sumder = sumder + deriv_conc(nk,pos_der,jx,jy,jz)
      END DO
      !$OMP END SIMD
      der_residuals(pos_gammawater,pos_der) = - 0.017D0 * sumder / (1.0D0 - 0.017D0 * TotalMoles)
!!!      der_residuals(pos_gammawater,pos_der) = 0.0d0
      
!!! Derivative of activity of water (gammawater) with respect to gamma water (diagonal)
      
      pos_der = ncomp+nexchange+nsurf+npot + 1 + 1
      sumder = 0D0
      !$OMP SIMD REDUCTION(+:sumder) PRIVATE(nk)
      DO ksp = 1, nspec
        nk = ncomp + ksp
        sumder = sumder + deriv_conc(nk,pos_der,jx,jy,jz)
      END DO
      !$OMP END SIMD
      der_residuals(pos_gammawater,pos_der) = - 0.017D0 * sumder / (1.0D0 - 0.017D0 * TotalMoles) - 1.0d0
      IF (sample_chemistry) CALL SYSTEM_CLOCK(COUNT=chemistry_cuts(4))

      
!!! -->  der_residuals(pos_IonS,pos_der)
!!! -->  der_residuals(pos_gammawater,pos_der)
    
      
      ! Do not let the injected snapshot reach the solver.
      IF (probe_mode == 'capture' .OR. probe_mode == 'replay') THEN
        WRITE(*,'(A,4(1X,I0))') 'CHEM cell/call', jx, jy, jz, probe_call
        WRITE(*,'(A,2(1X,ES26.17E3))') 'CHEM captured time/delt', probe_time, probe_delt
        WRITE(*,'(A,2(1X,ES26.17E3))') 'CHEM residuals', &
          fxx((j-1)*neqn+pos_IonS), fxx((j-1)*neqn+pos_gammawater)
        DO probe_species = 1, neqn
          WRITE(*,'(A,1X,I0,2(1X,ES26.17E3))') 'CHEM column', probe_species, &
            der_residuals(pos_IonS,probe_species), der_residuals(pos_gammawater,probe_species)
        END DO
        STOP
      END IF

!!! ---> First, residual for ionic strength
      
      do icomp2 = 1,ncomp
        alf(icomp2,pos_IonS,JAC_CENTER)  = der_residuals(pos_IonS,icomp2)
        IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
          aah(pos_IonS,icomp2,jx) = der_residuals(pos_IonS,icomp2)
        endif 
      end do
      
      alf(pos_IonS,pos_IonS,JAC_CENTER)  = der_residuals(pos_IonS,pos_IonS)
      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        aah(pos_IonS,pos_IonS,jx) = der_residuals(pos_IonS,pos_IonS)
      endif
      
      alf(pos_gammawater,pos_IonS,JAC_CENTER)  = der_residuals(pos_IonS,pos_gammawater)
      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        aah(pos_IonS,pos_gammawater,jx) = der_residuals(pos_IonS,pos_gammawater) 
      endif
      
!!! Then, residual for gammawater
      
      do icomp2 = 1,ncomp
        alf(icomp2,pos_gammawater,JAC_CENTER)  = der_residuals(pos_gammawater,icomp2)
        IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
          aah(pos_gammawater,icomp2,jx) = der_residuals(pos_gammawater,icomp2)
        endif
      end do
      
      alf(pos_gammawater,pos_gammawater,JAC_CENTER)  = der_residuals(pos_gammawater,pos_gammawater)
      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        aah(pos_gammawater,pos_gammawater,jx) = der_residuals(pos_gammawater,pos_gammawater)
      endif
      
      alf(pos_IonS,pos_gammawater,JAC_CENTER)  = der_residuals(pos_gammawater,pos_IonS)
      IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
        aah(pos_gammawater,pos_IonS,jx) = der_residuals(pos_gammawater,pos_IonS)
      endif
    
    CALL SYSTEM_CLOCK(COUNT=chemistry_end)
    ion_water_wall_total = ion_water_wall_total + &
      REAL(chemistry_end-chemistry_start,REAL64)/REAL(count_rate,REAL64)

    IF (sample_chemistry) THEN
      chemistry_sample_cells = chemistry_sample_cells + 1_INT64
      chemistry_sample_ticks = chemistry_sample_ticks + &
        [chemistry_cuts(1)-chemistry_start, chemistry_cuts(2)-chemistry_cuts(1), &
         chemistry_cuts(3)-chemistry_cuts(2), chemistry_cuts(4)-chemistry_cuts(3), &
         chemistry_end-chemistry_cuts(4)]
    END IF
    END BLOCK blk_solution_chemistry

!  Case where nxyz = 1
    
    IF (nxyz == 1) THEN
      DO i = 1,neqn
        DO i2 = 1,neqn
          ind2 = i2
          aaa(i,i2) = alf(ind2,i,JAC_CENTER)
        END DO
      END DO
      EXIT loop_grid_y
    END IF
    
    END BLOCK blk_active_jacobian
!  For fixed concentration boundary conditions
    
blk_inactive_jacobian: BLOCK
    IF (activecell(jx,jy,jz) == 0) THEN
      
      DO ix = 1,nexchange
        ind = (j-1)*(neqn) + ix+ncomp
        fxx(ind) = spex10(ix,jx,jy,jz) - spcondex10(ix,jinit(jx,jy,jz))*   &
               xgram(jx,jy,jz)*por(jx,jy,jz)*ro(jx,jy,jz)*satliq(jx,jy,jz)
      END DO
      
      DO i = 1,ncomp
        ind2 = i
        alf(ind2,i,JAC_CENTER) = sp10(i,jx,jy,jz)
        IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
          aah(i,i,jx) = alf(ind2,i,JAC_CENTER)
        END IF
      END DO
      
      DO ix = 1,nexchange
        ind2 =  ix+ncomp
        alf(ind2,ix+ncomp,JAC_CENTER) = spex10(ix,jx,jy,jz)
        IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
          aah(ix+ncomp,ix+ncomp,jx) = alf(ind2,ix+ncomp,JAC_CENTER)
        END IF
      END DO
      
      DO is = 1,nsurf
        ind2 = is+ncomp+nexchange
        alf(ind2,is+ncomp+nexchange,JAC_CENTER) = spsurf10(is,jx,jy,jz)
        IF (nxyz == nx .AND. ihindmarsh == 1 .AND. nxyz /= 1) THEN
          aah(is+ncomp+nexchange,is+ncomp+nexchange,jx) = alf(ind2,is+ncomp+nexchange,JAC_CENTER)
        END IF
      END DO
      
    END IF
END BLOCK blk_inactive_jacobian
    
    blk_matrix_insertion: BLOCK
    CALL SYSTEM_CLOCK(COUNT=phase_end)
    dt_local = REAL(phase_end-phase_start,REAL64)/REAL(count_rate,REAL64)
    local_wall_total = local_wall_total + dt_local
    CALL SYSTEM_CLOCK(COUNT=phase_start)

    IF (ihindmarsh == 0 .OR. nxyz /= nx) THEN
     IF ( petscon) THEN

! *********************** insert filling matrix for PETSc case ***************************

       if(ny.eq.1) then  !   1-D case for PETSc

         if(jx.eq.1) then
             do irow =1,neqn
             do jcol = 1,neqn
               blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
               blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
             end do
             end do
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
         elseif(jx.eq.nx) then
             do irow =1,neqn
             do jcol = 1,neqn
              blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
              blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)    
             end do
             end do
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
         else
             do irow =1,neqn
             do jcol = 1,neqn
              blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
              blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
              blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
             end do
             end do
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
             call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
          endif

          IF (Switcheroo) THEN
            do ind  = 1,neqn
              do ind2 = 1,neqn
                cch(ind,ind2,jx) = alf(ind2,ind,JAC_WEST)
                aah(ind,ind2,jx) = alf(ind2,ind,JAC_CENTER)
                bbh(ind,ind2,jx) = alf(ind2,ind,JAC_EAST)
              end do
            end do
          END IF

       else   !  2-D case for PETSc

        if (jx == 1) then

         if (jy ==1) then
            do irow =1,neqn
            do jcol = 1,neqn
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
             blockfr(irow,jcol)=alf(jcol,irow,JAC_NORTH)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+nx,blockfr,INSERT_VALUES,ierr)
         elseif (jy == ny) then
            do irow =1,neqn
            do jcol = 1,neqn
             blockfl(irow,jcol)=alf(jcol,irow,JAC_SOUTH)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-nx,blockfl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
         else
            do irow =1,neqn
            do jcol = 1,neqn
             blockfl(irow,jcol)=alf(jcol,irow,JAC_SOUTH)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
             blockfr(irow,jcol)=alf(jcol,irow,JAC_NORTH)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-nx,blockfl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+nx,blockfr,INSERT_VALUES,ierr)
         endif

        elseif (jx == nx ) then                             

         if (jy ==1) then
            do irow =1,neqn
            do jcol = 1,neqn
             blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockfr(irow,jcol)=alf(jcol,irow,JAC_NORTH)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+nx,blockfr,INSERT_VALUES,ierr)
         elseif (jy == ny) then
            do irow =1,neqn
            do jcol = 1,neqn
             blockfl(irow,jcol)=alf(jcol,irow,JAC_SOUTH)
             blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-nx,blockfl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
         else
            do irow =1,neqn
            do jcol = 1,neqn
             blockfl(irow,jcol)=alf(jcol,irow,JAC_SOUTH)
             blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockfr(irow,jcol)=alf(jcol,irow,JAC_NORTH)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-nx,blockfl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+nx,blockfr,INSERT_VALUES,ierr)
         endif

        else
         
         if (jy ==1) then
            do irow =1,neqn
            do jcol = 1,neqn
             blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
             blockfr(irow,jcol)=alf(jcol,irow,JAC_NORTH)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+nx,blockfr,INSERT_VALUES,ierr)
         elseif (jy == ny) then
            do irow =1,neqn
            do jcol = 1,neqn
             blockfl(irow,jcol)=alf(jcol,irow,JAC_SOUTH)
             blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-nx,blockfl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
         else
            do irow =1,neqn
            do jcol = 1,neqn
             blockfl(irow,jcol)=alf(jcol,irow,JAC_SOUTH)
             blockl(irow,jcol)=alf(jcol,irow,JAC_WEST)
             blockm(irow,jcol)=alf(jcol,irow,JAC_CENTER)
             blockr(irow,jcol)=alf(jcol,irow,JAC_EAST)
             blockfr(irow,jcol)=alf(jcol,irow,JAC_NORTH)
            end do
            end do
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-nx,blockfl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc-1,blockl,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc,blockm,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+1,blockr,INSERT_VALUES,ierr)
            call MatSetValuesBlocked(amatpetsc,1,ipetsc,1,ipetsc+nx,blockfr,INSERT_VALUES,ierr)
         endif

        endif ! test on jx in 2-D fill

      endif ! 1-D or 2-D cases for PETSc

! ********************* end insert of PETSc matrix fill **********************8

     endif ! Watsolv or PETSc dichotomy/toggle   

!!!    END IF

!***************************insert update of petsc index **********************    
    END IF  ! PETSc path versus Hindmarsh path
    ipetsc = ipetsc + 1
!***************************end update of petsc index ************************
    CALL SYSTEM_CLOCK(COUNT=phase_end)
    dt_insert = REAL(phase_end-phase_start,REAL64)/REAL(count_rate,REAL64)
    insert_wall_total = insert_wall_total + dt_insert
    END BLOCK blk_matrix_insertion
  END DO  ! End of JX loop
END DO loop_grid_y


1077 FORMAT(12(1X,1PE10.3))

! ***************************insert construction for PETSc matrix ***********
 CALL SYSTEM_CLOCK(COUNT=phase_start)
 if (petscon) then
          call MatAssemblyBegin(amatpetsc,MAT_FINAL_ASSEMBLY,ierr)
          call MatAssemblyEnd(amatpetsc,MAT_FINAL_ASSEMBLY,ierr)
 endif
 
 CALL SYSTEM_CLOCK(COUNT=count_end)
 final_wall_total = final_wall_total + REAL(count_end-phase_start,REAL64)/REAL(count_rate,REAL64)
 assemble_wall_total = assemble_wall_total + REAL(count_end-call_start,REAL64)/REAL(count_rate,REAL64)
 assemble_wall_time = assemble_wall_time + REAL(count_end-call_start,REAL64)/REAL(count_rate,REAL64)
 timing_calls = timing_calls + 1

 !!!IF (timing_calls == chemistry_report_call .AND. chemistry_sample_cells > 0_INT64) THEN
 !!!  chemistry_ns_per_tick_per_cell = 1.0E9_REAL64 / &
 !!!    (REAL(count_rate,REAL64)*REAL(chemistry_sample_cells,REAL64))
   
!!!   WRITE(*,'(A,I0,A,I0)') 'CHEM_PROFILE through assembly ', timing_calls, &
!!!                          ', sampled active cells = ', chemistry_sample_cells
!!!   WRITE(*,'(A,F14.2)') 'CHEM_PROFILE Ionic-strength residual/setup (ns/cell) = ', &
!!!     REAL(chemistry_sample_ticks(1),REAL64)*chemistry_ns_per_tick_per_cell
!!!   WRITE(*,'(A,F14.2)') 'CHEM_PROFILE Ionic-strength derivatives (ns/cell)    = ', &
!!!     REAL(chemistry_sample_ticks(2),REAL64)*chemistry_ns_per_tick_per_cell
!!!   WRITE(*,'(A,F14.2)') 'CHEM_PROFILE Water-activity residual (ns/cell)       = ', &
!!!     REAL(chemistry_sample_ticks(3),REAL64)*chemistry_ns_per_tick_per_cell
!!!   WRITE(*,'(A,F14.2)') 'CHEM_PROFILE Water-activity derivatives (ns/cell)    = ', &
!!!     REAL(chemistry_sample_ticks(4),REAL64)*chemistry_ns_per_tick_per_cell
!!!   WRITE(*,'(A,F14.2)') 'CHEM_PROFILE Jacobian copy/bookkeeping (ns/cell)     = ', &
!!!     REAL(chemistry_sample_ticks(5),REAL64)*chemistry_ns_per_tick_per_cell
!!!   WRITE(*,*)
   
!!! END IF
 
 !!! IF (timing_calls == 1 .OR. MOD(timing_calls,100) == 0) THEN
 !!!   WRITE(*,*) "AssembleGlobal cumulative seconds (calls):", timing_calls
 !!!   WRITE(*,*) "  Local compute :", local_wall_total
 !!!    WRITE(*,*) "  PETSc insertion:", insert_wall_total
 !!!    WRITE(*,*) "  Final assembly :", final_wall_total
 !!!    WRITE(*,*) "  Other overhead :", assemble_wall_total-local_wall_total-insert_wall_total-final_wall_total
 !!!  END IF
! ******************end construction for PETSc matrix ********************

RETURN

CONTAINS
  SUBROUTINE set_water_solute_mask()
    INTEGER(I4B) :: species_index
    CHARACTER(LEN=3) :: label_prefix

    DO species_index = 1,ncomp+nspec
      label_prefix = ulab(species_index)
      water_solute(species_index) = label_prefix /= 'H2O' .AND. label_prefix /= 'HHO'
    END DO

    ! H2O is normally component 1. Preserve the label test for other orderings.
    first_water_solute = 1
    IF (.NOT. water_solute(1)) first_water_solute = 2
  END SUBROUTINE set_water_solute_mask

  FUNCTION migration_deriv(conductivity, sigma, gradient, dsigma, dconductivity, dgradient) RESULT(value)
    REAL(DP), INTENT(IN) :: conductivity, sigma, gradient, dsigma, dconductivity, dgradient
    REAL(DP) :: value, fraction
    value = 0.0d0
    IF (conductivity > 0.0d0) THEN
      fraction = sigma/conductivity
      value = (dsigma - fraction*dconductivity)*(gradient/conductivity) + fraction*dgradient
    END IF
  END FUNCTION migration_deriv
END SUBROUTINE AssembleGlobal
