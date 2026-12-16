!!! *** Copyright Notice ***
!!! “CrunchFlow”, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory 
!!! (subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved.
!!! 
!!! If you have questions about your rights to use or distribute this software, please contact 
!!! Berkeley Lab's Innovation & Partnerships Office at  IPO@lbl.gov.
!!! 
!!! NOTICE.  This Software was developed under funding from the U.S. Department of Energy and the U.S. Government 
!!! consequently retains certain rights. As such, the U.S. Government has been granted for itself and others acting 
!!! on its behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software to reproduce, distribute copies to the public, 
!!! prepare derivative works, and perform publicly and display publicly, and to permit other to do so.
!!!
!!! *** License Agreement ***
!!! “CrunchFlow”, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory)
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

SUBROUTINE jacobian(ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz)
USE crunchtype
USE params
USE concentration
USE medium
USE transport, ONLY: satliq,satliqold
USE temperature, ONLY: ro
USE solver
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64, REAL64

IMPLICIT NONE

!  External variables

INTEGER(I4B), INTENT(IN)                             :: ncomp
INTEGER(I4B), INTENT(IN)                             :: nspec
INTEGER(I4B), INTENT(IN)                             :: nsurf
INTEGER(I4B), INTENT(IN)                             :: nexchange
INTEGER(I4B), INTENT(IN)                             :: npot
INTEGER(I4B), INTENT(IN)                             :: nx
INTEGER(I4B), INTENT(IN)                             :: ny
INTEGER(I4B), INTENT(IN)                             :: nz

!  Internal variables

REAL(DP)                                             :: sum
REAL(DP)                                             :: spec_conc
REAL(DP)                                             :: mutemp
REAL(DP)                                             :: ConvertToMeterCubed

INTEGER(I4B)                                         :: i
INTEGER(I4B)                                         :: i2
INTEGER(I4B)                                         :: kk
INTEGER(I4B)                                         :: ksp
INTEGER(I4B)                                         :: jx
INTEGER(I4B)                                         :: jy
INTEGER(I4B)                                         :: jz
INTEGER(I4B)                                         :: ik
INTEGER(I4B)                                         :: pos_IonS
INTEGER(I4B)                                         :: pos_gammawater

INTEGER(INT64) :: count_start, count_end, count_rate

REAL(REAL64), SAVE :: jacobian_wall_total = 0.0_REAL64
REAL(REAL64)       :: elapsed_time

CALL SYSTEM_CLOCK(COUNT_RATE=count_rate)
CALL SYSTEM_CLOCK(COUNT=count_start)

fjac = 0.0d0

pos_IonS       = ncomp + nexchange + nsurf + npot + 1
pos_gammawater = ncomp + nexchange + nsurf + npot + 1 + 1

DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx

      ConvertToMeterCubed = por(jx,jy,jz)*satliq(jx,jy,jz)*ro(jx,jy,jz)

      DO ksp = 1,nspec
        spec_conc = sp10(ksp+ncomp,jx,jy,jz)
        ik = ksp + ncomp

        !!! Cycle through primary species
        DO i = 2,ncomp
          mutemp = muaq(ksp,i)
          IF (mutemp /= 0.0) THEN
            DO i2 = 1,ncomp
              IF (i2 == ikh2o) CYCLE
              fjac(i2,i,jx,jy,jz) = fjac(i2,i,jx,jy,jz) +           &
                 mutemp*muaq(ksp,i2)*spec_conc
            END DO
            fjac(pos_IonS,i,jx,jy,jz) = fjac(pos_IonS,i,jx,jy,jz)  &
               + mutemp*deriv_conc(ik,pos_IonS,jx,jy,jz)
            fjac(pos_gammawater,i,jx,jy,jz) = fjac(pos_gammawater,i,jx,jy,jz)  &
               + mutemp*deriv_conc(ik,pos_gammawater,jx,jy,jz)
          END IF
        END DO
        !!! End of cycle through primary species

      END DO                          !!! closes DO ksp = 1,nspec

      fjac(1,1,jx,jy,jz) = sp10(1,jx,jy,jz)
      
      DO i = 2,ncomp
        fjac(i,i,jx,jy,jz) = fjac(i,i,jx,jy,jz) + sp10(i,jx,jy,jz)
      END DO
      
   !!!    elapsed_time = REAL(count_end-count_start, DP) / &
    !!!                  REAL(count_rate, DP)

   !!!    jacobian_wall_total = jacobian_wall_total + elapsed_time
      
 !!!     if (jx==1) THEN
  !!!       write(*,*) ' Jacobian wallclock time = ', jacobian_wall_total
  !!!     END IF

    END DO
  END DO
END DO

! End wall-clock measurement
CALL SYSTEM_CLOCK(COUNT=count_end)

elapsed_time = REAL(count_end-count_start, REAL64) / &
               REAL(count_rate, REAL64)

! Publish the cumulative time spent in jacobian alone.
jacobian_wall_total = jacobian_wall_total + elapsed_time
jacobian_wall_time  = jacobian_wall_total

RETURN
END SUBROUTINE jacobian
