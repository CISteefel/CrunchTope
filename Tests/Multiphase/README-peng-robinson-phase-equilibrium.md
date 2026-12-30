# Peng–Robinson local gas–aqueous equilibrium (stage 2)

Prerequisites: the tested standalone Peng–Robinson EOS (stage 1) and the
pressure-dependent IAPWS-95 water fugacity module. This stage changes only
the standalone EOS pressure-bound constants and PhaseEquilibrium. It does
not switch the full application to PR. The ideal path and its existing
call signatures remain valid; PR is opt-in through the optional
`PRData=...` argument in both phase-equilibrium value and differential
calls.

## Closure

At a fixed aqueous state let L_j = ln(f_j^eq / 1 bar), computed through the
existing gas stoichiometry and aqueous log activities, including water
activity and any liquid-pressure-dependent equilibrium constants. The
bubble-state unknowns W_j are corrections to log partial pressures:

    B = logsumexp(L + W) = ln(Pb / 1 bar)
    y_j = exp(L_j + W_j - B)
    R_j = W_j + ln(phi_j(Pb,T,y)) = 0

The ideal solution is W=0. At a converged PR bubble state the component
gas fugacities satisfy y_j phi_j Pb = f_j^eq. The primary unknowns do not
change: P_l, S_g, temperature and original chemical components.
The phase residual is still min(S_g, ln(P_g/Pb)) with the same
active-branch derivative. Importantly, virtual gas composition is
calculated at the bubble pressure, **not** the mechanical gas pressure.
For actual finite-volume gas properties the EOS is evaluated at P_g with
the bubble composition, as in the ideal formulation. Off the phase
manifold these fugacities need not equal the aqueous equilibrium
fugacities. At S_g=0 a virtual high-pressure water-rich EOS state may
be dense/liquid-like; it is not used to determine the phase gap.
Gas inventories are per gas volume; callers must multiply by porosity
and S_g and suppress absent-gas transport.

The bubble Jacobian differentiates the PR EOS with
dPb/dW_k = Pb*y_k and dy_j/dW_k = y_j*(delta_jk-y_k).
A small scaled-pivot dense Newton solve with backtracking finds W.
The converged Jacobian is retained in the result for implicit
differentiation with respect to aqueous activity and T. Caller-supplied
dLnKeqGas includes pressure and temperature dependence such as IAPWS.
No numerical differentiation is used in production.

The residual tolerance for this local solve is 1e-11 in natural-log
fugacity units. The dilute bubble at Pb below 1e-6 Pa uses the ideal
limit only if the PR coefficients at the pressure floor differ from
ideal by <=1e-10 in ln(phi). In that case PRDiluteBubble is true and
PRBubblePressurePa is a zero sentinel; LnBubblePressureRatio remains
authoritative. The EOS's numerical bounds are not a calibrated
physical-validity envelope. Out-of-range high supersaturation or a
failed/ill-conditioned local solve returns an explicit error.

## Regression

From the repository root:

    bash Tests/Multiphase/test_peng_robinson_phase_equilibrium.sh

The test compiles isolated debug and optimized executables, independent
of PETSc and the application's executable. Checks include:
* four independent bubble references (the pure-water virtual state,
  wet H2 with trace O2, nonzero symmetric kij, and a five-species mixture);
* gas appearance, disappearance, zero gap, and component fugacity
  equality at mechanical pressure equal to bubble pressure;
* full directional central differences for pressure, saturation,
  temperature, equilibrium constants, chemical log activities, and
  all resulting gas properties/component totals;
* pure steam at 150 C, a_w=1 and zero capillary pressure, using dynamic
  IAPWS liquid fugacity with PR vapor: reference P=470470.873905 Pa;
* dilute and trace states, parameter guards, ideal backward compatibility.

Optional independent numerical reference in Python (numpy, scipy, mpmath;
the stage-1 reference_peng_robinson.py must be in the same directory):

    python3 Tests/Multiphase/reference_pr_phase_equilibrium.py

The reference solves in ln(Pb) and n-1 log composition ratios rather than
W, with high-precision Gibbs-energy differentiation from the stage-1
reference. The script also compares the analytic algorithm against
central differences for 80 specified-composition states. The steam
reference was independently computed by a scalar root of
ln(P/1e5)+ln(phi_PR(P,T))-ln(f_water,IAPWS(T,P)/1e5) using the
full IAPWS-95 Python generator from the previous water-vapor archive.

Illustrative reference results (not a serpentinization simulation):
- at T=423.15 K, f_water=4.801243606875 bar (liquid P=93 bar),
  pure-water PR bubble P=4.94934278053322 bar;
- f_H2=88 bar, same f_water, trace CO2 and O2: PR bubble P=91.2574764941707
  bar and y_water=0.0626412853688394 (all kij zero);
- with the illustrative nonzero kij of the fixture: P=91.1368764674746
  bar and y_water=0.0613733730100337.

The pure steam coexistence pressure differs from the fixed-93-bar
liquid-fugacity example because in the coexistence case P_l=P_g=Pb.
PR is an approximate vapor EOS, not an exact IAPWS steam EOS.

## Scope and next stage

This is a single-gas-branch local bubble calculation with the largest
admissible PR root and an ideal initial guess. It is not a global Gibbs
stability/flash calculation, cannot represent multiple nonaqueous
phases, and does not guarantee convergence for all near-critical or
extreme supersaturated states. The test interaction coefficients are
illustrative, not calibrated. Application wiring (species parameters,
namelist selection, cell derivatives including gas caloric departure,
restart checks, and global conservation regressions) remains a separate
step; keep the ideal application in service until then.
