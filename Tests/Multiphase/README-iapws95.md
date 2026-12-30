# Local-temperature and liquid-pressure water-vapor equilibrium

This opt-in correction replaces only the gas equilibrium constant for
`H2O(g) = H2O(l)` (pure-water standard state), leaving the other
thermodynamic database reactions and all existing fluid models unchanged.

In the existing H2O(g) record in multiphase_initialization.nml, add
`gas%UseIAPWS95=.true.,` inside the &gas_reference namelist.
The default is false. The gas and water component names/stoichiometry
must match the existing database. Do not constrain H2O(g) in a legacy
CONDITION when using this option.

With pressure in Pa and temperature in K, the mass-action convention is

    ln(f_water / 1 bar) = ln(a_water) + ln(f_pure_liquid / 1 bar)

The pressure-dependent term is evaluated from the IAPWS-95 residual
Helmholtz energy on the high-density liquid branch. At density rho,
the dimensionless residual energy alpha, its ln(rho) derivative ad
and its ln(tau) derivative at (tau = Tc/T) give

    P = rho * Rs * T * (1 + ad)
    ln(f_pure_liquid / 1 bar) = ln(rho * Rs * T / 1e5) + alpha + ad
    d ln(f_pure_liquid)/dP |_T = 1 / (rho * Rs * T)
    d ln(f_pure_liquid)/dT |_P = -(ad + at) / T

The derivative with respect to the Newton liquid-pressure variable
is propagated through the gas composition, phase constraint,
component inventories and energy/flux Jacobians. The current EOS
remains ideal; no gas fugacity coefficients or enthalpy departures
are introduced. The liquid density used by this equilibrium law is
not a replacement for the existing liquid storage/flow model.
The existing heat capacity and gas enthalpy inputs are unchanged.
The bounded high-density root supports 0-300 C and positive
liquid pressure up to 1000 bar, including nearby locally stable
liquid continuations below saturation. Outside the supported root
or temperature/pressure range, the evaluation returns an error.
It is not a critical-region or dry-steam EOS.

Reference: IAPWS R6-95(2018), Revised Release on the IAPWS Formulation
1995 for the Thermodynamic Properties of Ordinary Water Substance
for General and Scientific Use.

## Test

From the repository root:

    bash Tests/Multiphase/test_multiphase_iapws95.sh

The script uses the production Fortran source, compiles without PETSc
in a fresh directory, and runs both checked/debug and -O3 builds.
Checks include reference fugacities, central-difference T and P
derivatives, mixed-gas local Jacobian, gas-absent inventory, water
activity, bubble pressure initialization and a closed heating/hold/
cooling cycle conserving water and energy.

At 150 C and Pw=93 bar, the pure-liquid fugacity is
4.801243606875 bar, with d(ln f)/dP = 5.5541207987562e-9 Pa^-1.
For pure vapor with the present ideal gas model the predicted
coexistence pressure at 150 C is about 4.57053 bar, NOT the IAPWS
coexistence pressure of 4.76165 bar: the missing gas-side fugacity
coefficient accounts for the distinction. This discrepancy should
not be eliminated by artificially changing water activity.

The original H2O(g) database entry remains required as a valid
reaction record even when its equilibrium value is overridden.

## Next stage

An optional Peng-Robinson gas EOS should supply density, component
fugacity coefficients, mixture-composition derivatives, and consistent
enthalpy departures. It needs a nonideal bubble-pressure calculation.
A full pressure-dependent aqueous/mineral thermodynamic database
is a separate future extension.
