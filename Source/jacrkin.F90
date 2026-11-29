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

SUBROUTINE jacrkin(ncomp,nspec,nrct,ikin,jx,jy,jz,AqueousToBulk)
USE crunchtype
USE params
USE runtime
USE concentration
USE mineral
USE solver
USE medium
USE transport, ONLY: satliq,satliqold
USE isotope

! biomass
USE temperature, ONLY: ro,T
! biomass end

IMPLICIT NONE

!  External variables

INTEGER(I4B), INTENT(IN)                             :: ncomp
INTEGER(I4B), INTENT(IN)                             :: nspec
INTEGER(I4B), INTENT(IN)                             :: nrct
INTEGER(I4B), INTENT(IN)                             :: ikin
INTEGER(I4B), INTENT(IN)                             :: jx
INTEGER(I4B), INTENT(IN)                             :: jy
INTEGER(I4B), INTENT(IN)                             :: jz
REAL(DP), INTENT(IN)                                 :: AqueousToBulk
  INTEGER(I4B) :: ir,i,i2,ll,id,other,ib,k
  REAL(DP) :: tk,tkinv,reft,satL,affinity,denom,derivative
  REAL(DP) :: c,co,half,factor,product,vol_temp,scale
  REAL(DP) :: dc(ncomp),dco(ncomp),dfactor(ncomp),dproduct(ncomp)
  CHARACTER(LEN=3) :: water_label

  tk = t(jx,jy,jz)+273.15D0
  tkinv = 1.0D0/tk
  reft = 1.0D0/298.15D0
  satL = 0.5D0*(satliq(jx,jy,jz)+satliqold(jx,jy,jz))
  rdkin = 0.0D0

  DO ir = 1,ikin
    jac_sat = 0.0D0
    jac_prekin = 0.0D0
    blk_affinity: BLOCK
      SELECT CASE (iaqtype(ir))
      CASE (2,3,4)
        affinity = 1.0D0
      CASE (1,8)
        affinity = 1.0D0-satkin(ir)
        DO i = 1,ncomp
          water_label = ulab(i)
          IF (water_label == 'H2O' .OR. water_label == 'HHO') CYCLE
          jac_sat(i) = -mukin(ir,i)*satkin(ir)
        END DO
      CASE DEFAULT
        WRITE(*,*) 'Unrecognized aqueous rate law:',iaqtype(ir)
        STOP
      END SELECT
    END BLOCK blk_affinity

    blk_kinetic_derivatives: BLOCK
      SELECT CASE (iaqtype(ir))
      CASE (1,3,4)
    DO ll = 1,nreactkin(ir)
      DO i = 1,ncomp
        IF (ierode == 1) THEN
          denom = s(i,jx,jy,jz) + sch(i,jx,jy,jz)/AqueousToBulk       !  Include aqueous and sorbed
        ELSE
          denom = s(i,jx,jy,jz) + (sNCexch_local(i)+sNCsurf_local(i))/AqueousToBulk          !  Include aqueous and sorbed
        END IF
        IF (dependk(i,ll,ir) /= 0.0) THEN
          IF (itot(i,ll,ir) == 1) THEN
            IF (os3d) THEN
              DO i2 = 1,ncomp
                derivative = fjac_loc(i2,i) + fch_local(i2,i)/AqueousToBulk
                 jac_prekin(i2,ll) =  jac_prekin(i2,ll) +  &
                   derivative*dependk(i,ll,ir)* pre_raq(ll,ir)/denom
              END DO
            ELSE
              IF (ierode == 1) THEN
                DO i2 = 1,ncomp
                  derivative = fjac(i2,i,jx,jy,jz) + fch(i2,i,jx,jy,jz)/AqueousToBulk
                   jac_prekin(i2,ll) =  jac_prekin(i2,ll) +  &
                     derivative*dependk(i,ll,ir)* pre_raq(ll,ir)/denom
                END DO
              ELSE
                DO i2 = 1,ncomp
                  derivative = fjac(i2,i,jx,jy,jz) + fch_local(i2,i)/AqueousToBulk
                   jac_prekin(i2,ll) =  jac_prekin(i2,ll) +  &
                     derivative*dependk(i,ll,ir)* pre_raq(ll,ir)/denom
                END DO
              END IF
            END IF
          ELSE
             jac_prekin(i,ll) =  jac_prekin(i,ll) + pre_raq(ll,ir)*dependk(i,ll,ir)
          END IF
        ELSE
          CONTINUE
        END IF
      END DO
    END DO
      CASE (2,8)
        ! Product rule without dividing by an individual Monod factor.
        product = 1.0D0
        IF (direction_kin(ir) >= 0) product = -1.0D0
        dproduct = 0.0D0
        DO id = 1,nmonodaq(ir)
          i = imonodaq(id,ir)
          half = halfsataq(id,ir)
          CALL concentration_derivative(i,itot_monodaq(id,ir),c,dc)
          co = 0.0D0
          dco = 0.0D0
          IF (iaqtype(ir) == 8) THEN
            other = 0
            IF (IsotopePrimaryCommon(i)) THEN
              other = isotopeRare(iPointerIsotope(i))
            ELSE IF (IsotopePrimaryRare(i)) THEN
              other = isotopeCommon(iPointerIsotope(i))
            END IF
            IF (other > 0) CALL concentration_derivative(other,itot_monodaq(id,ir),co,dco)
          END IF
          denom = c+half+co
          factor = c/denom
          dfactor = ((1.0D0-factor)*dc-factor*dco)/denom
          dproduct = factor*dproduct+product*dfactor
          product = product*factor
        END DO
        DO id = 1,ninhibitaq(ir)
          i = inhibitaq(id,ir)
          half = rinhibitaq(id,ir)
          IF (i < 0) THEN
            k = -i
            c = volfx(k,jx,jy,jz)/(volmol(k)*por(jx,jy,jz)*ro(jx,jy,jz)*satliq(jx,jy,jz))
            dc = 0.0D0
          ELSE
            CALL concentration_derivative(i,itot_inhibitaq(id,ir),c,dc)
          END IF
          denom = half+c
          factor = half/denom
          dfactor = -factor*dc/denom
          dproduct = factor*dproduct+product*dfactor
          product = product*factor
        END DO
        jac_prekin(1:ncomp,1) = dproduct
      END SELECT
    END BLOCK blk_kinetic_derivatives

    blk_rate_jacobian: BLOCK
      scale = 1.0D0
      IF (iaqtype(ir) == 8) THEN
        ib = ibiomass_kin(ir)
        scale = volfx(ib,jx,jy,jz)/(por(jx,jy,jz)*ro(jx,jy,jz)*satL)
      END IF
      DO ll = 1,nreactkin(ir)
        factor = scale*ratek(ll,ir)
        IF (iaqtype(ir) == 8) THEN
          IF (UseMetabolicLagAqueous(ir)) THEN
            factor = factor*MetabolicLagAqueous(ir,jx,jy,jz)
          ELSE
            actenergyaq(ll,ir) = DEXP((actk(ll,ir)/rgasKCAL)*(reft-tkinv))
            factor = factor*actenergyaq(ll,ir)
          END IF
        ELSE
          actenergyaq(ll,ir) = DEXP((actk(ll,ir)/rgasKCAL)*(reft-tkinv))
          factor = factor*actenergyaq(ll,ir)
        END IF
        DO i = 1,ncomp
          rdkin(ir,i) = rdkin(ir,i)+factor* &
            (pre_raq(ll,ir)*jac_sat(i)+jac_prekin(i,ll)*affinity)
        END DO
      END DO
    END BLOCK blk_rate_jacobian
  END DO
CONTAINS
  SUBROUTINE concentration_derivative(idx,total_flag,value,dvalue)
    INTEGER(I4B), INTENT(IN) :: idx,total_flag
    REAL(DP), INTENT(OUT) :: value,dvalue(ncomp)
    dvalue = 0.0D0
    IF (total_flag == 1) THEN
      value = s(idx,jx,jy,jz)
      IF (os3d) THEN
        dvalue = fjac_loc(1:ncomp,idx)
      ELSE
        dvalue = fjac(1:ncomp,idx,jx,jy,jz)
      END IF
    ELSE
      value = sp10(idx,jx,jy,jz)
      IF (idx <= ncomp) THEN
        dvalue(idx) = value
      ELSE
        dvalue = value*muaq(idx-ncomp,1:ncomp)
      END IF
    END IF
  END SUBROUTINE concentration_derivative
END SUBROUTINE jacrkin
