# Peng–Robinson mixture EOS, stage 1

## Scope

The existing `GasMixtureEOS.F90` ideal API is preserved. The new
Peng–Robinson path evaluates an already specified absolute gas pressure
(Pa), temperature (K), and normalized molecular gas composition. This
is not a gas flash, a gas stability or bubble-pressure solver, a
geochemical speciation solver, or a change to the current simulation
input. It does **not** enable PR in `PhaseEquilibrium.F90`. It does not
modify IAPWS-95, aqueous activities, or any aqueous/mineral database.

## Interface

The original value and directional derivative interfaces gain a trailing
optional argument `PRData`, of type `GasPRParameters`. Existing ideal
calls are unchanged. Requesting PR without this data returns
`GasEOSUnsupported`, not the ideal approximation.

Example for a hydrogen/water test mixture:

```fortran
TYPE(GasPRParameters) :: pr
TYPE(GasMixtureProperties) :: props
REAL(DP) :: y(2),mw(2),lnphi(2),f(2),c(2)
INTEGER(I4B) :: ierr

pr%CriticalTemperatureK=[33.145_DP,647.096_DP]
pr%CriticalPressurePa=[1.2964E6_DP,22.064E6_DP]
pr%AcentricFactor=[-0.219_DP,0.3443_DP]
ALLOCATE(pr%BinaryInteraction(2,2))
pr%BinaryInteraction=0.0_DP
! Example only: 0 is deliberately NOT a calibrated H2-H2O parameter.
y=[0.95_DP,0.05_DP]
mw=[0.00201588_DP,0.01801528_DP]
CALL EvaluateGasMixtureEOS(GasEOSPengRobinson,9.3E6_DP,423.15_DP, &
    y,mw,props,lnphi,f,c,ierr,PRData=pr)
```

The three critical-property arrays must be supplied in the same order as
the gas species and molecular weights. A missing binary-interaction
array is interpreted as all zero; when supplied, it must be symmetric,
constant in temperature, dimensionless and have zero diagonal.
No fitted interaction parameters or automatic critical-property
database are supplied. The fixtures in the regression are explicit
numerical inputs, not validated property tables.

The new fields on `GasMixtureProperties` are
`ResidualMolarEnthalpyJMol` and `ResidualMolarInternalEnergyJMol`.
They are departures from ideal-gas properties at the same T and
composition; they are not absolute energies. The ideal path returns
exactly zero for both. The directional interface returns corresponding
fields prefixed by `d`. Directions must be tangent to the composition
simplex (sum(dy)=0). Mole fractions equal to zero are permitted, and the
fugacity coefficient of an absent species is still defined.

## Equations

Classical 1976 Peng–Robinson with quadratic/linear one-fluid mixing:

    P = RT/(v-b) - a/(v^2+2*b*v-b^2)
    a_i = 0.45724 R^2 Tc_i^2/Pc_i * [1+kappa_i(1-sqrt(T/Tc_i))]^2
    kappa_i = 0.37464 + 1.54226 omega_i - 0.26992 omega_i^2
    b_i = 0.07780 R Tc_i/Pc_i
    a_ij = sqrt(a_i*a_j)*(1-k_ij)
    a = sum_i sum_j y_i*y_j*a_ij
    b = sum_i y_i*b_i

Here v is the gas molar volume, Z=Pv/(RT), A=aP/(RT)^2 and B=bP/(RT).
For positive A,B, every physical root has 0 < u=Z-B < 1.
The kernel brackets the largest physical root using the right-hand
stationary minimum of

    F(u) = (u-1)*(u^2+4*B*u+2*B^2)+A*u.

If that minimum does not provide a root on the right, the unique
admissible root is used. This can be liquid-like: the EOS alone does
not certify a vapor phase. Multiple roots: the largest is picked,
even if metastable. A small or nonpositive F_u returns
`GasEOSIllConditioned` rather than estimating a singular derivative.

For the fugacity and caloric terms define

    L = ln[(Z+(1+sqrt(2))*B)/(Z+(1-sqrt(2))*B)]/(2*sqrt(2)*B)
    G_i = sum_j y_j*a_ij*P/(RT)^2
    r_i = b_i/b
    ln(phi_i) = r_i*(Z-1) - ln(Z-B) - (2*G_i-A*r_i)*L
    f_i = P*y_i*exp(ln(phi_i))
    H^R = RT*(Z-1 + (T*d(a)/dT*P/(RT)^2 - A)*L)
    U^R = H^R - RT*(Z-1)

The logarithmic quotient is evaluated by a small-argument expansion
near B=0 to avoid division by a vanishing logarithm. To retain energy
accuracy in the dilute limit, the code calculates Z-1 through the
EOS relationship rather than subtracting two numbers close to one.

Analytical first differentials include the implicit root derivative

    du = -(u*dA + 4*(u-1)*(u+B)*dB)/F_u
    dZ = du + dB.

The temperature derivative of the residual enthalpy also uses the
second derivative of the attraction parameter. The derivative fields
apply to specified P,T,y, **not** to the full equilibrium Jacobian.

Numerical input envelope: 10–3000 K, 1e-6–1e9 Pa, critical temperatures
1–3000 K, critical pressures 1e4–1e9 Pa, |omega| <= 2, and -10 <= kij <= 1.
Extrapolation that would cross zero of the PR76 alpha square-root is
rejected. Not all combinations in that envelope are physically
accurate, or support a well-conditioned vapor root. The code does not
implement alternate alpha functions, volume translation, or a
multifluid phase split.

## Test

From the repository root:

    bash Tests/Multiphase/test_peng_robinson_eos.sh

This compiles the production `GasMixtureEOS.F90` with the original
`crunchtype.F90`, separately with checked/debug and -O3 builds.
No PETSc, solver options, existing simulation directory, or database
is needed. Existing ideal behavior is exercised in the same test.

The regression compares Z, density, fugacity coefficients, residual
enthalpy/internal energy, species concentrations and fugacities to
eight independently evaluated numerical states. Checks pressure,
temperature, composition, combined and absent-species directional
derivatives, Gibbs-Duhem and caloric identities. Includes a true
three-real-root CO2 state and a dense single-root CO2 state.

An independent numerical audit is also included:

    python3 Tests/Multiphase/reference_peng_robinson.py

Requires numpy and mpmath; not needed for the Fortran tests. It solves
the dimensional pressure equation in molar volume using high precision
and computes ln(phi_i) from the species-mole derivative of total
residual Gibbs energy, not the component fugacity expression used in
Fortran. H^R comes from differentiation of the same Gibbs energy.
In the Python algorithm mirror, 16 reference states agreed to
1.717e-12 maximum scaled error, 160 directional finite-difference
states passed, and thermodynamic identities agreed to 1.776e-15.
These are numerical checks of PR76, not experimental EOS validation.

Reference: Peng, D.-Y. and Robinson, D. B. (1976). A New
Two-Constant Equation of State. Ind. Eng. Chem. Fundam. 15, 59–64,
https://doi.org/10.1021/i160057a011.
See also IDAES cubic EOS documentation:
https://idaes-pse.readthedocs.io/en/2.11.0rc1/explanations/components/property_package/general/eos/cubic.html

## Next stage

After the standalone regression passes, extend the nonideal phase
equilibrium solver and its Jacobian, including the calibrated or
explicitly selected gas binary-interaction coefficients. Gas fugacity
coefficients depend on T, gas pressure, and composition. In
particular, the ideal-gas sum of pure gas equilibrium fugacities is
no longer a bubble pressure. Then include the residual gas energy
terms and their derivatives in the energy assembly, retaining the
existing ideal-gas sensible/reference energy conventions.
