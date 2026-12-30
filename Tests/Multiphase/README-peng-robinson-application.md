# Peng–Robinson application integration (stage 3)

Requires the stage 1 GasMixtureEOS and stage 2 PhaseEquilibrium patches,
and the pressure-dependent IAPWS-95 water fugacity patch. Defaults remain
ideal; no legacy input changes are required. This is the single
nonaqueous-phase formulation, not a compositional flash calculation with
multiple nonaqueous phases.

## Tests before rebuilding production

```sh
bash Tests/Multiphase/test_multiphase_peng_robinson_application.sh
bash Tests/Multiphase/test_peng_robinson_eos.sh
bash Tests/Multiphase/test_multiphase_iapws95.sh
```

The new test builds standalone production kernels at both -O0 with
runtime checks and -O3. It checks response derivatives, material
validation, mixed-gas cell Jacobians, boundary gas inventories and
enthalpy, virtual gas storage, and a closed rigid cell heating/hold/cooling
cycle. A Python comparison can be run with numpy and mpmath:

```sh
python3 Tests/Multiphase/reference_pr_application.py
```

Add `--iapws-dir /path/to/WaterVapor-IAPWS95` (also needs SciPy) to
regenerate the independent cycle numbers. Water liquid density and
enthalpy in this cycle are the existing explicit reference-property
model; the liquid equilibrium fugacity is IAPWS-95.
Cycle at 423.15 K, initial Sg=0.5, porosity=0.4, one m3 bulk,
heat input 10 MJ, gas reference enthalpy 38100 J/mol and Cp=35.8 J/mol/K
at 423.15 K (numerical fixtures, not recommended geothermal calibration):

* initial Pg=470470.826906 Pa, steam=27.5491585000 mol;
* heated T=427.42063325 K, Sg=0.49802214, steam=30.4911382118 mol;
* removing 10 MJ returns to the original state with no water gain/loss.

Python audit on eight deterministic and 50 randomized states reached
maximum relative response discrepancy 7.31e-16 against the earlier
independently validated first-derivative EOS implementation, and 1.91e-8
for the directional response derivatives versus centered differences.
Fortran tests and application rebuild must be run on the target system.

## Input selection

In the existing `&multiphase_references` in
`multiphase_initialization.nml`, add

```fortran
 gas_eos='peng-robinson',
```

to choose PR. Omission (or `gas_eos='ideal'`) preserves ideal behavior.
Add three fields into each existing named gas_reference record. Example
values (PR76 test inputs, not fitted to this particular system):

| gas | CriticalTemperatureK | CriticalPressurePa | AcentricFactor |
|---|---:|---:|---:|
| H2(g) | 33.145 | 1.2964e6 | -0.219 |
| H2O(g) | 647.096 | 22.064e6 | 0.3443 |
| CO2(g) | 304.1282 | 7.3773e6 | 0.22394 |
| O2(g) | 154.581 | 5.043e6 | 0.0222 |
| N2(g) | 126.192 | 3.3958e6 | 0.0372 |

For example, inside the H2O(g) record, retain every existing field
(including `gas%UseIAPWS95=.true.`), and add

```fortran
 gas%CriticalTemperatureK=647.096,
 gas%CriticalPressurePa=22.064e6,
 gas%AcentricFactor=0.3443,
```

The optional `pr_binary_interaction(i,j)` belongs in
`&multiphase_references`. Indices follow the active input GASES block
(not the order in which physical property records are written).
Default is zero for all entries; supply symmetric pairs and zero diagonal.
Nonzero off-diagonal values require independent calibration. This initial
benchmark should use zero kij. Missing critical values or invalid matrix
are errors, not a fallback to ideal gas.

## Conservation and derivatives

The same mechanically selected PR root is used for gas phase density,
phase fugacity, bulk gas enthalpy, internal energy, compressibility and
heat capacity. The bubble-pressure constraint has its own consistent PR
equilibrium solve; water's pure-liquid standard-state fugacity still
comes from IAPWS-95, multiplied by the independently calculated aqueous
activity of water. Gas component totals continue to use molecular gas
stoichiometry and the actual molar density P/(ZRT).
Gas caloric reference inputs are ideal-gas species enthalpy and Cp;
PR molar departure enthalpy is added once, and internal energy is
enthalpy density minus gas pressure. Temperature, pressure and
composition derivatives include the PR terms. Boundary feed uses the
same EOS, and bulk advection uses the resulting enthalpy.
No extra gas mass or energy is stored at zero gas saturation.

Existing Wilke viscosity, gas conductivity and Fick diffusion
(including ideal molecular species diffusive enthalpies) are unchanged.
The implementation does not introduce real-gas transport coefficients,
nonideal partial molar diffusive energetics, a second nonaqueous phase,
or a fully pressure-dependent aqueous/brine thermodynamic database.
PR76 is not a replacement for IAPWS liquid water properties. A largest
stable real root alone does not establish global phase stability.

Ideal checkpoints retain versions 1/2/3. PR checkpoints have distinct
versions 4/5 (without/with previous accepted primaries) and record
critical properties, kij and the IAPWS option. Read rejects different
EOS models or PR parameters. Continue with the same immutable model_id
and input. Do not restart an ideal simulation with PR; start from a
fresh initialization. Verify a split PR run against a continuous PR run
during the upcoming production application benchmark.

After standalone passes, perform a clean rebuild (derived Fortran types
and interfaces changed). Use the existing configured GNU/PETSc makefile,
including MP_OPENMP=-fopenmp. Before full simulation do a fresh 360 s
wet-gas run, ensure the printed PR model option is enabled, and compare
with corresponding ideal run before extending to 10800 s.
