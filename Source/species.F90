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

!!!      ****************************************


SUBROUTINE species(ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz,time)
USE crunchtype
USE params
USE concentration
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64, REAL64

IMPLICIT NONE

!  External variables and arrays

INTEGER(I4B), INTENT(IN)                                    :: ncomp
INTEGER(I4B), INTENT(IN)                                    :: nspec
INTEGER(I4B), INTENT(IN)                                    :: nsurf
INTEGER(I4B), INTENT(IN)                                    :: nexchange
INTEGER(I4B), INTENT(IN)                                    :: npot
INTEGER(I4B), INTENT(IN)                                    :: nx
INTEGER(I4B), INTENT(IN)                                    :: ny
INTEGER(I4B), INTENT(IN)                                    :: nz
REAL(DP),     INTENT(IN)                                    :: time 

INTEGER(INT64) :: count_start, count_end, count_rate
REAL(REAL64) :: elapsed_time

CALL SYSTEM_CLOCK(COUNT_RATE=count_rate)
CALL SYSTEM_CLOCK(COUNT=count_start)

CALL crunch_species_jacobian_grid(ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz,.TRUE.,.FALSE.)
CALL SYSTEM_CLOCK(COUNT=count_end)
elapsed_time = REAL(count_end-count_start,REAL64) / REAL(count_rate,REAL64)
species_wall_time = species_wall_time + elapsed_time
END SUBROUTINE species

SUBROUTINE species_jacobian(ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz,combined_wall_time)
USE crunchtype
USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64, REAL64
IMPLICIT NONE

INTEGER(I4B), INTENT(IN) :: ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz
REAL(DP), INTENT(OUT) :: combined_wall_time
REAL(REAL64), SAVE :: combined_total = 0.0_REAL64
INTEGER(INT64) :: count_start, count_end, count_rate
REAL(REAL64) :: elapsed_time

CALL SYSTEM_CLOCK(COUNT_RATE=count_rate)
CALL SYSTEM_CLOCK(COUNT=count_start)

CALL crunch_species_jacobian_grid(ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz,.TRUE.,.TRUE.)
CALL SYSTEM_CLOCK(COUNT=count_end)
elapsed_time = REAL(count_end-count_start,REAL64) / REAL(count_rate,REAL64)
combined_total = combined_total + elapsed_time
combined_wall_time = combined_total
END SUBROUTINE species_jacobian

SUBROUTINE crunch_species_jacobian_grid(ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz,update_species,update_fjac)
USE crunchtype
USE params
USE concentration
USE medium
USE solver
IMPLICIT NONE

INTEGER(I4B), INTENT(IN) :: ncomp,nspec,nsurf,nexchange,npot,nx,ny,nz
LOGICAL, INTENT(IN) :: update_species, update_fjac
INTEGER(I4B) :: jx, jy, jz, ksp, ik, icomp, pos_der, pos_IonS, pos_gammawater, i, i2
REAL(DP) :: sum, sumderiv_gamma, spec_conc, mutemp
REAL(DP) :: primary_log_activity(ncomp)

! Clear the complete array, including entries outside the interior grid.
IF (update_fjac) fjac = 0.0D0
pos_IonS = ncomp + nexchange + nsurf + npot + 1
pos_gammawater = pos_IonS + 1

DO jz = 1,nz
  DO jy = 1,ny
    DO jx = 1,nx
      IF (update_species) THEN
        deriv_conc(:,:,jx,jy,jz) = 0D0
        deriv_conc(ikh2o,ikh2o,jx,jy,jz) = 1.0D0

        DO icomp = 1,ncomp
          IF (icomp == ikh2o) CYCLE
          primary_log_activity(icomp) = sp(icomp,jx,jy,jz) + lngamma(icomp,jx,jy,jz)
          deriv_conc(icomp,icomp,jx,jy,jz) = sp10(icomp,jx,jy,jz)
        END DO
      END IF  ! Add this line

      DO ksp = 1,nspec
        ik = ksp + ncomp

        IF (update_species) THEN
          sum = 0.0D0
          sum = sum + muaq(ksp,ikh2o) * lngammawater(jx,jy,jz)

          DO icomp = 1,ncomp
            IF (icomp == ikh2o) CYCLE
              sum = sum + muaq(ksp,icomp) * primary_log_activity(icomp)
!!!            sum = sum + muaq(ksp,icomp) * (sp(icomp,jx,jy,jz) + lngamma(icomp,jx,jy,jz))
          END DO

          sp(ik,jx,jy,jz) = keqaq(ksp,jx,jy,jz) - lngamma(ik,jx,jy,jz) + sum
          sp10(ik,jx,jy,jz) = DEXP(sp(ik,jx,jy,jz))

          ! Water-activity and primary-variable derivatives.
          pos_der = ncomp + nexchange + nsurf + npot + 1 + 1
          deriv_conc(ik,pos_der,jx,jy,jz) = muaq(ksp,ikh2o) * sp10(ik,jx,jy,jz)

          DO icomp = 1, ncomp
            IF (icomp == ikh2o) CYCLE
            deriv_conc(ik,icomp,jx,jy,jz) = sp10(ik,jx,jy,jz) * muaq(ksp,icomp)
          END DO

          ! Ionic-strength derivative.
          pos_der = ncomp + nexchange + nsurf + npot + 1
          sumderiv_gamma = 0.0D0
          DO icomp = 1,ncomp
            IF (icomp == ikh2o) CYCLE
            sumderiv_gamma = sumderiv_gamma + &
              muaq(ksp,icomp) / gamma(icomp,jx,jy,jz) * deriv_gamma(icomp,pos_der,jx,jy,jz)
          END DO
          deriv_conc(ik,pos_der,jx,jy,jz) = sp10(ik,jx,jy,jz) * &
            (sumderiv_gamma - deriv_gamma(ik,pos_der,jx,jy,jz) / gamma(ik,jx,jy,jz))
        END IF

        IF (update_fjac) THEN
          spec_conc = sp10(ik,jx,jy,jz)
          DO i = 2,ncomp
            mutemp = muaq(ksp,i)
            IF (mutemp /= 0.0) THEN
!!!              !$OMP SIMD
              DO i2 = 1,ncomp
                IF (i2 == ikh2o) CYCLE
                fjac(i2,i,jx,jy,jz) = fjac(i2,i,jx,jy,jz) +           &
                   mutemp*muaq(ksp,i2)*spec_conc
              END DO
!!!              !$OMP END SIMD
              fjac(pos_IonS,i,jx,jy,jz) = fjac(pos_IonS,i,jx,jy,jz)  &
                 + mutemp*deriv_conc(ik,pos_IonS,jx,jy,jz)
              fjac(pos_gammawater,i,jx,jy,jz) = fjac(pos_gammawater,i,jx,jy,jz)  &
                 + mutemp*deriv_conc(ik,pos_gammawater,jx,jy,jz)
            END IF
          END DO
        END IF
      END DO

      IF (update_fjac) THEN
        fjac(1,1,jx,jy,jz) = sp10(1,jx,jy,jz)
      
        DO i = 2,ncomp
          fjac(i,i,jx,jy,jz) = fjac(i,i,jx,jy,jz) + sp10(i,jx,jy,jz)
        END DO
      END IF
    END DO
  END DO
END DO
END SUBROUTINE crunch_species_jacobian_grid
