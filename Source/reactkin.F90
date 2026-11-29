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


SUBROUTINE reactkin(ncomp,nspec,nrct,ikin,jx,jy,jz,AqueousToBulk,time)
USE crunchtype
USE params
USE concentration
use mineral, only:     volfx,volmol,  &
                       mukinTMP,  & 
                       keqkinTMP, &
                       p_cat_kin, &
                       ibiomass_kin, &
                       bq_kin, chi_kin, direction_kin, &
                       UseMetabolicLagAqueous,LagTimeAqueous, &
                       MetabolicLagAqueous,                   &
                       RampTimeAqueous,ThresholdConcentrationAqueous,  &
                       SubstrateForLagMineral,SubstrateForLagAqueous,  &
                       nMonodBiomassMineral,nMonodBiomassAqueous,tauZeroAqueous, &
                       satlog
USE medium
USE temperature, ONLY: ro,T
USE strings
USE runtime, ONLY: JennyDruhan,Maggi
USE transport, ONLY: satliq,satliqold
USE isotope

IMPLICIT NONE

!  External variables and arrays

INTEGER(I4B), INTENT(IN)                                       :: ncomp
INTEGER(I4B), INTENT(IN)                                       :: nspec
INTEGER(I4B), INTENT(IN)                                       :: nrct
INTEGER(I4B), INTENT(IN)                                       :: ikin
INTEGER(I4B), INTENT(IN)                                       :: jx
INTEGER(I4B), INTENT(IN)                                       :: jy
INTEGER(I4B), INTENT(IN)                                       :: jz
REAL(DP), INTENT(IN)                                           :: AqueousToBulk
REAL(DP), INTENT(IN)                                           :: time
  INTEGER(I4B) :: ir,i,ll,id,k,other,ib,jj
  REAL(DP) :: tk,tkinv,reft,satL,affinity,sum,term2,sign
  REAL(DP) :: c,co,half,term_inhibit,MinConvert,vol_temp
  REAL(DP) :: Astar,Bstar,Sstar,denominator,sumkin,lnActivity
  CHARACTER(LEN=3) :: ulabPrint

  tk = t(jx,jy,jz)+273.15D0
  tkinv = 1.0D0/tk
  reft = 1.0D0/298.15D0
  satL = 0.5D0*(satliq(jx,jy,jz)+satliqold(jx,jy,jz))
  
  DO ir = 1,ikin
    blk_affinity: BLOCK
      SELECT CASE (iaqtype(ir))
      CASE (2,3,4)
        satkin(ir) = 1.0D0
        affinity = 1.0D0
      CASE (1,8)
        sum = 0.0D0
        DO i = 1,ncomp
          ulabPrint = ulab(i)
          lnActivity = lngamma(i,jx,jy,jz)
          IF (ulabPrint /= 'H2O' .AND. ulabPrint /= 'HHO') &
            lnActivity = lnActivity + sp(i,jx,jy,jz)
          sum = sum + mukin(ir,i)*lnActivity
        END DO
        IF (iaqtype(ir) == 8) THEN
          satlog(ir,jx,jy,jz) = sum-clg*keqkinTMP(ir)-bq_kin(ir)/(rgas*tk)
        ELSE
          satlog(ir,jx,jy,jz) = sum-clg*keqkin(ir)
        END IF
        satkin(ir) = DEXP(satlog(ir,jx,jy,jz))
        affinity = 1.0D0-satkin(ir)
      CASE DEFAULT
        WRITE(*,*) 'Unrecognized aqueous rate law:',iaqtype(ir)
        STOP
      END SELECT
    END BLOCK blk_affinity
    

    blk_kinetic_dependence: BLOCK
      SELECT CASE (iaqtype(ir))
      CASE (1,3,4)
    DO ll = 1,nreactkin(ir)
      sum = 0.0d0
      DO i = 1,ncomp
        IF (dependk(i,ll,ir) == 0.0D0) CYCLE
        IF (itot(i,ll,ir) == 1) THEN
          IF (ierode == 1) THEN
            sum = sum + dependk(i,ll,ir)*LOG(s(i,jx,jy,jz)+sch(i,jx,jy,jz)/AqueousToBulk)    !  Include sorbed mass
          ELSE
            sum = sum + dependk(i,ll,ir)*LOG(s(i,jx,jy,jz) + (sNCexch_local(i)+sNCsurf_local(i))/AqueousToBulk)
          END IF
        ELSE
          sum = sum + dependk(i,ll,ir)*sp(i,jx,jy,jz)
        END IF
      END DO
      IF (sum == 0.0d0) THEN
        pre_raq(ll,ir) = 1.0
      ELSE
        pre_raq(ll,ir) = DEXP(sum)
      END IF

    END DO
      CASE (2,8)
        term2 = 1.0D0
        DO id = 1,nmonodaq(ir)
          i = imonodaq(id,ir)
          half = halfsataq(id,ir)
          c = kinetic_concentration(i,itot_monodaq(id,ir))
          co = 0.0D0
          IF (iaqtype(ir) == 8) THEN
            other = 0
            IF (IsotopePrimaryCommon(i)) THEN
              other = isotopeRare(iPointerIsotope(i))
            ELSE IF (IsotopePrimaryRare(i)) THEN
              other = isotopeCommon(iPointerIsotope(i))
            END IF
            IF (other > 0) co = kinetic_concentration(other,itot_monodaq(id,ir))
          END IF
          term2 = term2*(c/(c+half+co))
          IF (iaqtype(ir) == 8) termMonod(id,ir) = c/(c+half+co)
        END DO
    DO id = 1,ninhibitaq(ir)
      i = inhibitaq(id,ir)
      IF (inhibitaq(id,ir) < 0) THEN                 !! Dependence on mineral volume fraction
        k = -inhibitaq(id,ir)
        MinConvert = volfx(k,jx,jy,jz)/(volmol(k)*por(jx,jy,jz)*ro(jx,jy,jz)*satliq(jx,jy,jz))  !! Converts mineral volume fraction to moles mineral per kg fluid (molality)                                  
        term_inhibit =  rinhibitaq(id,ir)/(MinConvert + rinhibitaq(id,ir))
        term2 = term2 * term_inhibit
      ELSE
        IF (itot_inhibitaq(id,ir) == 1) THEN
          term_inhibit = rinhibitaq(id,ir)/(rinhibitaq(id,ir)+s(i,jx,jy,jz))
          term2 = term2 * term_inhibit
        ELSE
          term_inhibit = rinhibitaq(id,ir)/(rinhibitaq(id,ir)+ sp10(i,jx,jy,jz))
          term2 = term2 * term_inhibit
        END IF
      END IF
    END DO
        sign = -1.0D0
        IF (direction_kin(ir) < 0) sign = 1.0D0
        pre_raq(1,ir) = sign*term2
      END SELECT
    END BLOCK blk_kinetic_dependence
    
    blk_metabolic_lag: BLOCK
      IF (iaqtype(ir) /= 8) EXIT blk_metabolic_lag
      jj = ir
!!  Metabolic lag function (see Wood et al, 1995)
    IF (UseMetabolicLagAqueous(jj)) THEN

!!    S* == Critical substrate concentration
!!    A* == Metabolic lag (in years)
!!    B* == Metabolic lag + ramp up period (so B* - A* = ramp up period (yrs)
      Astar = LagTimeAqueous(jj)/365.0d0         !! Days converted to years
      Bstar = RampTimeAqueous(jj)/365.0d0        !! Days converted to years
      Sstar = ThresholdConcentrationAqueous(jj)  !! Critical concentration of substrate (acetate in this case)

      IF (sn(SubstrateForLagAqueous(jj),jx,jy,jz) > Sstar .AND. tauZeroAqueous(jj,jx,jy,jz) == 0.0d0) THEN
            tauZeroAqueous(jj,jx,jy,jz) = time
      END IF

      IF (tauZeroAqueous(jj,jx,jy,jz) == 0.0d0) THEN
        MetabolicLagAqueous(jj,jx,jy,jz) = 0.0d0
      ELSE IF (tauZeroAqueous(jj,jx,jy,jz) > 0.0d0 .AND. time < (tauZeroAqueous(jj,jx,jy,jz)+Astar) ) THEN
        MetabolicLagAqueous(jj,jx,jy,jz) = 0.0D0
      ELSE    
        denominator = (tauZeroAqueous(jj,jx,jy,jz)+Astar+Bstar) - (tauZeroAqueous(jj,jx,jy,jz)+Astar)
        IF (denominator == 0.0d0) THEN
           MetabolicLagAqueous(jj,jx,jy,jz) = 1.0d0
        ELSE
          MetabolicLagAqueous(jj,jx,jy,jz) =  (time -(tauZeroAqueous(jj,jx,jy,jz)+Astar) )/denominator
        END IF
      END IF
      IF (MetabolicLagAqueous(jj,jx,jy,jz) >= 1.0d0) THEN
        MetabolicLagAqueous(jj,jx,jy,jz) = 1.0D0
      ELSE IF (MetabolicLagAqueous(jj,jx,jy,jz) <= 0.0d0) THEN
        MetabolicLagAqueous(jj,jx,jy,jz) = 0.0D0
      ELSE
        CONTINUE
      END IF

    END IF
    END BLOCK blk_metabolic_lag

    blk_rate_assembly: BLOCK
  if (iaqtype(ir) == 8) then

!   pointer to biomass for current reaction
    ib = ibiomass_kin(ir)

    ! note on units:
    ! 
    ! Convert units of rate constant for micr.-mediated react. to mol/Kg-H2O/yr:
    !   raq_tot will later be multiplied by por * satL * ro (in assemble_local and assmeblePS02)
    !   There the mass balance is expressed per bulk volume (mol/m3-bulk/yr).
    !
    ! Rate constants for non-biomass reactions are defined as mol/Kg-H2O/yr. 
    ! For  microbially-mediated reactions with a biomass term, rate constants in input
    !    are in units of mol-reaction/mol-biomass/yr
    !  The volume fraction of the biomass is divided by the molar volume, the liquid saturation, the porosity,
    !    and the fluid density
    
    vol_temp = volfx(ib,jx,jy,jz) / (por(jx,jy,jz) * ro(jx,jy,jz) * satL) ! [mol biomass / Kg-H2O]
    
!!!    m3_min/m3_pm* mol/ m3_min * m3_pm/m3_fluid * m3_fluid/kgw = mol/kgw * mol/kgw/yr   -->  mol / kgw / yr

    IF (UseMetabolicLagAqueous(jj)) THEN
      sumkin = 0.0
      DO ll = 1,nreactkin(ir)
        raq(ll,ir) = MetabolicLagAqueous(jj,jx,jy,jz)*vol_temp*ratek(ll,ir)*pre_raq(ll,ir)*affinity
        sumkin = sumkin + raq(ll,ir)
      END DO
    ELSE
      sumkin = 0.0
      DO ll = 1,nreactkin(ir)
        ! ************************************
        ! Edit by Lucien Stolze, June 2023
        actenergyaq(ll,ir) = DEXP( (actk(ll,ir)/rgasKCAL)*(reft - tkinv) )
        raq(ll,ir) = ratek(ll,ir)*vol_temp*pre_raq(ll,ir)*affinity*actenergyaq(ll,ir) ![mol/mol-biomass/yr]*[mol-biomass/kgw/yr]
        ! ************************************
        sumkin = sumkin + raq(ll,ir)
      END DO
    END IF

  else

    sumkin = 0.0
    DO ll = 1,nreactkin(ir)
      ! ************************************
      ! Edit by Lucien Stolze, June 2023
      actenergyaq(ll,ir) = DEXP( (actk(ll,ir)/rgasKCAL)*(reft - tkinv) )
      raq(ll,ir) = ratek(ll,ir)*pre_raq(ll,ir)*affinity*actenergyaq(ll,ir)
      ! ************************************
      sumkin = sumkin + raq(ll,ir)
    END DO

  end if
    END BLOCK blk_rate_assembly
    
    raq_tot(ir,jx,jy,jz) = sumkin

  END DO
  


CONTAINS
  FUNCTION kinetic_concentration(idx,total_flag) RESULT(value)
    INTEGER(I4B), INTENT(IN) :: idx,total_flag
    REAL(DP) :: value
    IF (total_flag == 1) THEN
      value = s(idx,jx,jy,jz)
    ELSE
      value = sp10(idx,jx,jy,jz)
    END IF
  END FUNCTION kinetic_concentration
END SUBROUTINE reactkin
