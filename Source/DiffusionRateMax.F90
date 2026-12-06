
SUBROUTINE DiffusionRateMax(ncomp, total, nu, diff, &
                            blength, limit_component, &
                            rdiffmax, ilim)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: ncomp

  REAL(8), INTENT(IN) :: total(ncomp)
  REAL(8), INTENT(IN) :: nu(ncomp)
  REAL(8), INTENT(IN) :: diff
  REAL(8), INTENT(IN) :: blength

  LOGICAL, INTENT(IN) :: limit_component(ncomp)

  REAL(8), INTENT(OUT) :: rdiffmax
  INTEGER, INTENT(OUT) :: ilim

  REAL(8) :: rdiff
  REAL(8) :: d_over_l

  INTEGER :: j

  ! Default: no diffusive limitation.

  rdiffmax = HUGE(1.0D0)
  ilim = 0

  IF (blength < 0.0D0) RETURN

  ! Factor of 1000 converts mol/L to mol/m^3.

  IF (blength /= 0.d0) THEN
    d_over_l = 1000.0D0 * diff / blength
  ELSE
    d_over_l = 1.d0
  END IF

  DO j = 1, ncomp

    ! Only components consumed during precipitation.
    ! Stoichiometry is in the dissolution direction.

    IF (nu(j) <= 0.0D0) CYCLE

    ! Exclude components for which zero total
    ! concentration is not a meaningful limit.

    IF (.NOT. limit_component(j)) CYCLE

    ! Maximum diffusive supply of component j,
    ! expressed in moles of mineral per m^2 per s.

    rdiff = d_over_l * MAX(total(j),0.0D0) / nu(j)

    ! Identify the limiting component.

    IF (rdiff < rdiffmax) THEN

      rdiffmax = rdiff
      ilim = j

    END IF

  END DO

END SUBROUTINE DiffusionRateMax
