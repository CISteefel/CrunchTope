
SUBROUTINE MixedTSTRate(eta, ks, rdiffmax, ilim, rate)

  IMPLICIT NONE

  REAL(8), INTENT(IN) :: eta
  REAL(8), INTENT(IN) :: ks
  REAL(8), INTENT(IN) :: rdiffmax

  INTEGER, INTENT(IN) :: ilim

  REAL(8), INTENT(OUT) :: rate

  REAL(8) :: eminus, affinity
  REAL(8) :: a, b

  rate = 0.0D0

  IF (ks <= 0.0D0) RETURN

  ! Dissolution: conventional TST rate.

  IF (eta <= 0.0D0) THEN

    IF (ABS(eta) < 1.0D-5) THEN

      rate = -ks*eta * &
             (1.0D0 + eta/2.0D0 + eta*eta/6.0D0)

    ELSE

      rate = ks*(1.0D0 - EXP(eta))

    END IF

    RETURN

  END IF

  ! Precipitation without diffusion limitation.

  IF (ilim == 0) THEN

    IF (eta < 1.0D-5) THEN

      rate = -ks*eta * &
             (1.0D0 + eta/2.0D0 + eta*eta/6.0D0)

    ELSE

      rate = ks*(1.0D0 - EXP(eta))

    END IF

    RETURN

  END IF

  IF (rdiffmax <= 0.0D0) RETURN

  ! Diffusion-limited precipitation.
  ! Avoid evaluating EXP(eta).

  eminus = EXP(-eta)

  ! Avoid cancellation near equilibrium.

  IF (eta < 1.0D-5) THEN

    affinity = eta * &
               (1.0D0 - eta/2.0D0 + eta*eta/6.0D0)

  ELSE

    affinity = 1.0D0 - eminus

  END IF

  a = ks * affinity
  b = rdiffmax * eminus

  ! Algebraically equivalent harmonic rate,
  ! avoiding large intermediate ratios.

  IF (a >= b) THEN

    rate = -rdiffmax / (1.0D0 + b/a)

  ELSE

    rate = -(a/b) * rdiffmax / (1.0D0 + a/b)

  END IF

END SUBROUTINE MixedTSTRate
