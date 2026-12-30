# Implicit bidirectional mineral diffusion supply (legacy CrunchTope)

This is an opt-in port of the tested multiphase-thermal *surface* rate
limitation to the legacy GIMRT path. It does not use any multiphase EOS,
phase switching, or multiphase assembly code.

## Enable in source (until input keywords are added)

In `Source/RunTime.F90` change only the new logical to true:

```fortran
LOGICAL(LGT) :: UseBidirectionalDiffusionLimit = .TRUE.
REAL(DP) :: BidirectionalSupplyDiffusivity = 1.0E-9_DP  ! m^2/s
REAL(DP) :: BidirectionalSupplyLength = 1.0E-5_DP       ! m
```

These SI-valued mineral-scale parameters are independent of the transport
dispersion/diffusion coefficient and of the existing `blength`.
They reproduce the D/L setting of the successful multiphase copper test.
When the new logical is true, StartTope sets the existing UseDiffusionLimit
flag (also enables existing AssembleGlobal cache allocation), validates D
and L, and prints the selected mode and parameters. No input syntax changes
are required. Set the new logical back to false to recover the previous
behavior: the existing input flag continues to control lagged
precipitation-only limitation exactly as before.

The first port is for GIMRT. It explicitly rejects OS3D because the local
operator-split Newton/retry path has not been audited for the new implicit
coupling. The new branch does not change the historical isotope-mineral
exclusion or mineral depletion logic, and applies only to TST-family
imintype 1, 4, 5, 12, 13. Precipitation-only and dissolution-only retain
their respective intrinsic inactive directions. Other rate laws are
unaffected. For isotope-bearing mineral models this new limiter is bypassed
as was the previous limiter.

## Kinetic formulation

In legacy CrunchTope the mineral stoichiometry is stored in the
dissolution direction. The intrinsic area-normalized rate r_s is positive
for precipitation and negative for dissolution. For each eligible component
consumed in the selected direction:

    demand_i = sign(r_s) * nu_i > 0
    L_i = (1000 secyr D / boundary_layer_length) * max(C_i, 0) / demand_i
    L = min_i L_i
    r_m = r_s * L / (L + abs(r_s))

C_i is the current total aqueous component molality, not the free primary
species concentration. The factor secyr = 31,536,000 converts D from m2/s to m2/yr, since
read98 converts the surface kinetic constants to mol/m2/yr. The same
shared conversion is used in reactionTope and jacminTope.
The numerical factor 1000 preserves legacy's
mol/kg water approximately mol/L conversion to mol/m3 liquid (not bulk).
The selected minimum defaults to the first eligible component in case of
a tie. The legacy mask excludes slot 1, water, H+, and O2(aq); there is no
concentration floor. For a mineral with no eligible consumed aqueous
component the raw rate is retained. At nonpositive total concentration
the rate is zero, with the clipped branch derivative. A positive supply
preserves the original near-equilibrium slope.

The two derivatives of the mixed rate are

    dr_m/dr_s = (L/(L + abs(r_s)))^2
    dr_m/dL   = sign(r_s) * (abs(r_s)/(L + abs(r_s)))^2

and the active component supply derivative is

    dL/dln(m_j) = (1000 secyr D / length) / demand_i * fjac(j,i)

for positive C_i. The intrinsic rate derivative includes both the
prefactor and affinity derivatives already calculated by jacmin. Multiply
both terms by the existing reactive area. The stable ratio form avoids
an unnecessary large/small ratio or overflow of r_s*L. No special change
to mineral depletion or surface-area rules is made.

During GIMRT assembly the current total is s, with fjac in the
existing ordering (derivative direction, total component). Standalone
reaction calls reconstruct the totals from current sp10/muaq, because
the assembled s can be stale after Newton updates or rollback.
The new contribution is evaluated for existing primary-concentration
Jacobian columns; the legacy limitations of the mineral Jacobian with
respect to separate ionic-strength, water-activity and potential
unknowns are unchanged. The existing cache is left in place for the old
precipitation-only mode; the new shared kernel recomputes the active
direction and component at the residual and Jacobian calls.

## Regression and rebuild

From the repository root:

```bash
bash Tests/Legacy/test_legacy_bidirectional_supply.sh
```

This isolated gfortran test uses the actual new runtime kernel, exercises
both directions, annual/SI unit consistency of rates and derivatives,
vanishing Fe(III), excluded reactants, equality,
deterministic minimum selection, zero supply, current-total evaluation,
and a full logarithmic Jacobian test with an aqueous complex and
concentration-dependent surface prefactor. It runs debug (bounds checks
and floating-point traps) and optimized builds without PETSc. No source
module/object files in the production directory are overwritten.
The script assumes the normal module files `crunchtype.F90`,
`params.F90`, `concentration.F90`, and `RunTime.F90` in Source.

After the regression passes, edit the new logical to true and make a
clean full rebuild using the usual legacy Makefile/compiler. Because
RunTime is a module, recompilation of dependent objects is important.
Verify that the run log prints

    LEGACY IMPLICIT BIDIRECTIONAL DIFFUSION SUPPLY ENABLED

before running the copper benchmark to 100 s at both D = 1e-10 and
1e-9 m2/s using the same input, timestep controls, and original
steady flow field. Compare the Cu, iron and O2 fields, secondary minerals,
timestep history and mass balance, in particular near injection cells
2, 31, 33 and 62. Compare the old mode and no-limiter controls separately.
A successful simulation alone does not prove equivalence of legacy and
multiphase spatial chemistry.

The patch was checked against the uploaded legacy sources. The analytic
formula passed independent numerical finite-difference checks on both
branches in the development workspace, but this workspace had no Fortran
compiler; the Fortran regression and full application rebuild must be
run in the target legacy checkout before committing.
