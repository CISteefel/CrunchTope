#!/usr/bin/env bash
# Test live initialization and conservative internal-face finite-volume assembly.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
src="$repo/Source"
tests="$repo/Tests/Multiphase"
exe="$src/CrunchTope"
[[ -x "$exe" ]] || { echo "Build $exe first." >&2; exit 1; }
work=$(mktemp -d "$HOME/MultiphaseLiveInitTest.XXXXXX")
echo "Isolated test directory: $work"

# Fresh debug compilation; no PETSc or legacy solver needed for the
# local comparison. Keep all object/module files outside the repo.
mkdir "$work/unit"
cd "$work/unit"
modules=(
  crunchtype params hydraulic_function CapillaryProperties
  GasMixtureEOS PhaseEquilibrium FluidProperties ThermalProperties
  MultiphaseFlux MultiphaseDiffusion MultiphaseResidual MultiphaseJacobian
  SolveMultiphase EnergyBalance MultiphaseThermalJacobian
  MultiphaseThermochemistry MultiphaseAqueousChemistry
  MultiphaseCellChemistry InitializeMultiphaseChemistry MulticomponentDiffusion
)
sources=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
done
gfortran -O0 -g -ffree-line-length-none -fcheck=all \
    -ffpe-trap=invalid,zero,overflow "${sources[@]}" \
    "$tests/TestMultiphaseChemicalOnly.F90" -o test_chemical_only
./test_chemical_only

gfortran -O0 -g -ffree-line-length-none -fcheck=all \
    -ffpe-trap=invalid,zero,overflow "${sources[@]}" \
    "$src/MultiphaseBoundaryConditions.F90" \
    "$tests/TestMultiphasePressureBoundaries.F90" -o test_pressure_boundaries
./test_pressure_boundaries

gfortran -O0 -g -ffree-line-length-none -fcheck=all \
    -ffpe-trap=invalid,zero,overflow "${sources[@]}" \
    "$src/MultiphaseBoundaryConditions.F90" \
    "$tests/TestMultiphaseDiffusiveBoundaries.F90" -o test_diffusive_boundaries
./test_diffusive_boundaries

# Reuse the actual database and legacy ARD reader. In the scratch copy,
# first test a deliberately simpler carbonate/OH aqueous network, not
# the complete stiff pyrite/Fe redox benchmark. Keep all components,
# gas species, minerals and both legacy geochemical conditions.
git -C "$repo" archive HEAD Exercises/ARD-BenchmarkRuns | tar -x -C "$work"
cd "$work/Exercises/ARD-BenchmarkRuns/levl1"
python3 - <<'PY'
from pathlib import Path
import re
p = Path("ard_benchmark_level1-crunchflow.in")
s = p.read_text()
s, n = re.subn(r"(?im)^\s*FLOW[ \t]*$", "FLOW\nmultiphase_flow true\nmultiphase_initialization_file multiphase_initialization.nml\nmultiphase_assembly_test true\nmultiphase_reaction_test true", s, count=1)
assert n == 1, "FLOW block missing"
s, n = re.subn(r"(?ims)^SECONDARY_SPECIES[ \t]*\n.*?^END[ \t]*$",
               "SECONDARY_SPECIES\nHCO3-\nCO3--\nOH-\nEND", s, count=1)
assert n == 1, "SECONDARY_SPECIES block missing"

def change_condition(m):
    condition, block = m[1], m[2]
    if condition.lower() == "recharge":
        block, n = re.subn(r"(?im)^K\+[ \t]+[^\n]*$", "K+ 8.7e-3 activity 1.0e-4", block, count=1)
        assert n == 1, "K+ not found"
        # Seed gas constraints independently (values are only guesses).
        block, n = re.subn(r"(?im)^(CO2\(aq\)[ \t]+CO2\(g\)[ \t]+\S+)[ \t]*$",
                           r"\1 1.0e-5", block, count=1)
        assert n == 1, "CO2 gas constraint missing"
    block, n = re.subn(r"(?im)^units[ \t]+[^\n]*$", "units mol/kg", block, count=1)
    if not n:
        block = "units mol/kg\n" + block
    return f"Condition {condition}\n{block}END"
s, n = re.subn(r"(?ims)^Condition[ \t]+([^\s]+)[^\n]*\n(.*?)^END[ \t]*$", change_condition, s)
assert n >= 2, "Expected both legacy conditions"
# Keep the original nonuniform 101-cell grid. Assign both converged
# chemical conditions, including overlapping regions and a fixed cell.
s, n = re.subn(r"(?ims)^INITIAL_CONDITIONS[ \t]*\n.*?^END[ \t]*$",
               "INITIAL_CONDITIONS\ninitial 1-101 1-1 1-1\n"
               "recharge 1-2 1-1 1-1\nrecharge 101-101 1-1 1-1 fix\nEND",
               s, count=1)
assert n == 1, "INITIAL_CONDITIONS block missing"
# The original ARD default K and VGM model remain. Add local material
# overrides independently of the two chemical condition assignments.
s, n = re.subn(r"(?im)^(permeability_x[ \t]+[^\n]*default)[ \t]*$",
               r"\1\npermeability_x 2.0e-14 zone 3-5 1-1 1-1",
               s, count=1)
assert n == 1, "Default X permeability missing"
s, n = re.subn(r"(?im)^(vg_alpha[ \t]+[^\n]*default)[ \t]*$",
               r"\1\nvg_alpha 7.0 zone 2-6 1-1 1-1", s, count=1)
assert n == 1, "Default VGM alpha missing"
# Explicit *test* physical reference values in SI. These are not a
# calibrated ARD gas/thermal model; no ambient nitrogen is in the basis.
# The recharge cells are a gas-bearing bubble-pressure test.
Path("multiphase_initialization.nml").write_text("""
&multiphase_references
 gas_reference_temperature_K=298.15,
 liquid%PressurePa=100000.0, liquid%TemperatureK=298.15,
 liquid%MassDensity=997.05, liquid%DynamicViscosity=8.9e-4,
 liquid%IsothermalCompressibility=4.5e-10, liquid%ThermalExpansion=2.57e-4,
 thermal%EnthalpyJkg=0.0, thermal%HeatCapacityJkgK=4180.0,
 thermal%ConductivityWmK=0.6,
 rock%TemperatureK=298.15, rock%DensityKgM3=2650.0,
 rock%InternalEnergyJkg=0.0, rock%HeatCapacityJkgK=800.0,
 rock%ConductivityWmK=2.5,
 molecular_liquid=0.0, molecular_gas=0.0,
/
&gas_reference
 gas%Name='H2(g)', gas%MolarMassGramMol=2.01588,
 gas%ViscosityRefPaS=8.9e-6, gas%ViscosityExponent=0.7,
 gas%EnthalpyRefJMol=0.0, gas%CpJMolK=28.8, gas%ConductivityWmK=0.18,
/
&gas_reference
 gas%Name='CO2(g)', gas%MolarMassGramMol=44.0095,
 gas%ViscosityRefPaS=1.48e-5, gas%ViscosityExponent=0.7,
 gas%EnthalpyRefJMol=0.0, gas%CpJMolK=37.1, gas%ConductivityWmK=0.0166,
/
&gas_reference
 gas%Name='O2(g)', gas%MolarMassGramMol=31.9988,
 gas%ViscosityRefPaS=2.07e-5, gas%ViscosityExponent=0.7,
 gas%EnthalpyRefJMol=0.0, gas%CpJMolK=29.4, gas%ConductivityWmK=0.0263,
/
&condition_phase
 condition_name='initial', mode='pressure', liquid_pressure_pa=200000.0, gas_saturation=0.0,
/
&condition_phase
 condition_name='recharge', mode='bubble', gas_saturation=0.02,
/
""")
Path("live_initialization.in").write_text(s)
Path("PestControl.ant").write_text("live_initialization.in\n")
PY

# Keep all existing closed-grid checks (including fixed-cell capture).
# Make a second isolated copy BEFORE any diagnostic files are written.
openwork="$work/Exercises/ARD-BenchmarkRuns/levl1-open"
cp -a . "$openwork"
zonework="$work/Exercises/ARD-BenchmarkRuns/levl1-zones"
cp -a . "$zonework"

set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > live_initialization.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q "MULTIPHASE CHEMICAL INITIALIZATION COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE SPATIAL CHEMISTRY MAPPING COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE HYDRAULIC MATERIAL MAPPING COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE INITIAL PHASE STATE COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE FINITE-VOLUME GRID COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE INITIAL FINITE-VOLUME ASSEMBLY COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE LIVE REACTION MAPPING COMPLETE" live_initialization.log || \
   ! grep -q "MULTIPHASE INITIAL REACTIVE ASSEMBLY COMPLETE" live_initialization.log || \
   ! grep -q "Multiphase solver dispatch is not yet enabled" live_initialization.log; then
    tail -n 70 live_initialization.log
    echo "FAIL: Did not reach the intentional post-assembly diagnostic stop." >&2
    echo "Log: $PWD/live_initialization.log" >&2
    exit 1
fi
python3 - <<'PY'
from pathlib import Path
import csv, math
def table(path, keys):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    out = {tuple(r[k].strip() for k in keys): r for r in rows}
    assert rows and len(out) == len(rows), path
    return out
inp = table("multiphase-conditions.tsv", ("condition", "component"))
aq = table("multiphase-initial-chemistry.tsv", ("condition", "component"))
gas = table("multiphase-initial-gases.tsv", ("condition", "gas"))
assert set(inp) == set(aq), "Missing initialized condition/component"
def close(a, b):
    return math.isclose(a, b, rel_tol=2e-7, abs_tol=1e-16)
max_residual = 0.0
for key, r in inp.items():
    c = aq[key]
    cond, component = key
    kind, target = int(r["constraint_kind"]), float(r["target"])
    residual = float(c["scaled_residual"])
    assert 0 <= residual <= 1.01e-10, (key, residual)
    max_residual = max(max_residual, residual)
    assert float(c["ionic_strength"]) > 0, key
    assert 0 < float(c["water_activity"]) <= 1, key
    assert close(float(c["temperature_K"]), 298.15), key
    if component.lower() == "h2o":
        continue  # solvent marker, not an aqueous total constraint
    if kind == 1:
        assert close(float(c["component_molality"]), target), (key, c, target)
    elif kind == 2:
        assert abs(float(c["net_charge"])) < 1e-9, (key, c)
    elif kind == 7:
        assert close(float(c["ln_activity"]), math.log(target)), (key, c, target)
    elif kind == 8:
        assert close(float(c["ln_molality"]), math.log(target)), (key, c, target)
    elif kind == 4:
        assert close(float(gas[cond, r["constraint_phase"].strip()]["ln_fugacity_over_1bar"]),
                     math.log(target)), (key, r)
    else:
        raise AssertionError(f"Unexpected constraint in validation fixture: {key}, {kind}")
k = aq["recharge", "K+"]
assert close(float(inp["recharge", "K+"]["guess"]), 1e-4)
assert close(math.exp(float(k["ln_activity"])), 8.7e-3)
h = next(r for (name, sp), r in aq.items() if name == "recharge" and sp.lower() == "h+")
assert close(-float(h["ln_activity"])/math.log(10), 5.0)
oxygen = gas["recharge", "O2(g)"]
print("PASS: live CrunchFlow chemical initialization satisfies the captured conditions.")
print(f"  K+ activity={math.exp(float(k['ln_activity'])):.9g}")
print(f"  pH={-float(h['ln_activity'])/math.log(10):.9g}")
print(f"  O2(g) fugacity/1 bar={math.exp(float(oxygen['ln_fugacity_over_1bar'])):.9g}")
print(f"  Maximum scaled residual={max_residual:.4e}")
grid = table("multiphase-grid-chemistry.tsv", ("cell", "component"))
components = {sp for cond, sp in aq}
assert len(grid) == 101 * len(components), "Wrong number of cell/component rows"
total_volume = 0.0
for cell in range(1, 102):
    cond = "recharge" if cell in (1, 2, 101) else "initial"
    width = 0.025 if cell in (1, 101) else 0.05
    for sp in components:
        row = grid[str(cell), sp]
        result = aq[cond, sp]
        assert (int(row["ix"]), int(row["iy"]), int(row["iz"])) == (cell, 1, 1)
        assert row["condition"].strip() == cond, (cell, sp, row)
        assert int(row["fixed"]) == int(cell == 101), (cell, row)
        assert close(float(row["dx_m"]), width)
        assert close(float(row["dy_m"]), 1.0)
        assert close(float(row["dz_m"]), 1.0)
        assert close(float(row["volume_m3"]), width)
        assert close(float(row["condition_temperature_K"]), float(result["temperature_K"]))
        for field in ("ln_molality", "component_molality"):
            assert close(float(row[field]), float(result[field])), (cell, sp, field)
    total_volume += float(grid[str(cell), next(iter(components))]["volume_m3"])
assert close(total_volume, 5.0), total_volume
print("PASS: live nonuniform Cartesian grid receives both converged chemical conditions.")
print(f"  101 cells, {len(components)} components, bulk grid volume={total_volume:.9g} m^3")
print("  Later-region override, fixed-cell flag, cell numbering, and per-cell chemistry verified.")
materials = table("multiphase-grid-materials.tsv", ("cell",))
assert len(materials) == 101, "Wrong number of material rows"
def close_k(a, b):
    return math.isclose(a, b, rel_tol=2e-7, abs_tol=1e-30)
total_pore_volume = 0.0
for cell in range(1, 102):
    row = materials[str(cell),]
    assert (int(row["ix"]), int(row["iy"]), int(row["iz"])) == (cell, 1, 1)
    expect_kx = 2.0e-14 if 3 <= cell <= 5 else 9.112e-14
    expect_alpha = 7.0 if 2 <= cell <= 6 else 3.5
    # rho_water in the legacy params module is 998.23 kg/m3.
    expect_alpha_p = expect_alpha/(998.23*9.80665)
    assert close_k(float(row["kx_m2"]), expect_kx), (cell, row["kx_m2"], expect_kx)
    assert close_k(float(row["ky_m2"]), 0.0), (cell, row)
    assert close_k(float(row["kz_m2"]), 0.0), (cell, row)
    expected = {"porosity": 0.5, "theta_s": 0.5, "theta_r": 0.025,
                "S_wr": 0.05, "vg_n": 1.4, "alpha_per_m": expect_alpha,
                "alpha_per_Pa": expect_alpha_p,
                "pore_volume_m3": 0.5*(0.025 if cell in (1, 101) else 0.05)}
    for field, value in expected.items():
        assert close(float(row[field]), value), (cell, field, row[field], value)
    total_pore_volume += float(row["pore_volume_m3"])
assert close(total_pore_volume, 2.5), total_pore_volume
print("PASS: live porosity, intrinsic permeability zones, VGM zones and pressure-unit conversion.")
print(f"  101 cells, total pore volume={total_pore_volume:.9g} m^3")
print(f"  Default alpha={3.5/(998.23*9.80665):.9g} 1/Pa")
phase = table("multiphase-initial-phase.tsv", ("cell",))
inventory = table("multiphase-initial-inventory.tsv", ("cell", "component"))
gas_phase = table("multiphase-initial-gas-phase.tsv", ("cell", "gas"))
gas_names = {name for cond, name in gas}
assert len(phase) == 101 and len(inventory) == 101*len(components)
assert len(gas_phase) == 101*len(gas_names)
water = next(sp for sp in components if sp.lower() == "h2o")
total_water = 0.0
n_gas = 0
max_gap = 0.0
for cell in range(1, 102):
    key = str(cell)
    p = phase[key,]
    cond = "recharge" if cell in (1, 2, 101) else "initial"
    assert p["condition"].strip() == cond
    val = lambda field: float(p[field])
    pw, pg, pc, pb, sg, temp = (val(f) for f in ("pw_Pa", "pg_Pa", "pc_Pa", "pbubble_Pa", "sg", "temperature_K"))
    phi = float(materials[key,]["porosity"])
    volume = float(grid[key, water]["volume_m3"])
    assert pw > 0 and pg > 0 and pc >= 0 and pb > 0
    assert close(temp, 298.15) and close(pg, pw + pc)
    assert math.isclose(val("log_pressure_gap"), math.log(pg/pb), rel_tol=2e-7, abs_tol=1e-12)
    fugacities = {nm: 1e5*math.exp(float(gas[cond,nm]["ln_fugacity_over_1bar"])) for nm in gas_names}
    assert close(pb, sum(fugacities.values())), (key, pb, fugacities)
    if cond == "recharge":
        assert int(p["has_gas"]) == 1 and close(sg, 0.02)
        assert close(pg, pb) and pc > 0
        # This includes gas cell 2 in the doubled-alpha material zone.
        alpha = float(materials[key,]["alpha_per_Pa"])
        n = float(materials[key,]["vg_n"])
        swr = float(materials[key,]["S_wr"])
        se = (1-sg-swr)/(1-swr)
        m = 1-1/n
        assert close(pc, (se**(-1/m)-1)**(1/n)/alpha)
        assert close(val("krw"), math.sqrt(se)*(1-(1-se**(1/m))**m)**2)
        assert close(val("krg"), math.sqrt(1-se)*(1-se**(1/m))**(2*m))
        assert 0.0 < val("krw") < 1.0 and val("krg") > 0
        max_gap = max(max_gap, abs(val("log_pressure_gap")))
        n_gas += 1
    else:
        assert int(p["has_gas"]) == 0 and sg == 0
        assert close(pw, 200000.0) and pc == 0
        assert val("log_pressure_gap") >= -1e-8
        assert close(val("krw"), 1) and val("krg") == 0
    assert 0 < val("water_kg_m3_liquid") <= val("rho_l")
    assert val("rho_g") > 0
    u = (1-phi)*val("u_solid") + phi*((1-sg)*val("u_liquid") + sg*val("u_gas"))
    assert close(val("energy_J_m3_bulk"), u)
    ysum = 0.0
    for nm in gas_names:
        row = gas_phase[key,nm]
        y, ng, f, bulk = (float(row[k]) for k in ("mole_fraction","mol_m3_gas","fugacity_Pa","mol_m3_bulk"))
        assert 0 <= y <= 1
        assert close(y, fugacities[nm]/pb)
        assert close(ng, y*pg/(8.31446261815324*temp))
        assert close(f, y*pg)
        assert close(bulk, phi*sg*ng)
        if sg == 0:
            assert bulk == 0
        ysum += y
    assert close(ysum, 1)
    for sp in components:
        row = inventory[key,sp]
        tl, tg, nb, nmol = (float(row[k]) for k in
                            ("liquid_mol_m3_phase","gas_mol_m3_phase","mobile_mol_m3_bulk","mobile_mol_cell"))
        assert close(tl, float(aq[cond,sp]["component_molality"])*val("water_kg_m3_liquid")), (key, sp)
        assert close(nb, phi*((1-sg)*tl+sg*tg)), (key, sp)
        assert close(nmol, volume*nb), (key, sp)
        if sp == water:
            assert nmol > 0
            total_water += nmol
assert n_gas == 3
print("PASS: initialized absolute phase pressures, gas appearance/stability and conservative bulk storage.")
print(f"  {101-n_gas} liquid-only cells, {n_gas} gas-bearing cells; max two-phase log pressure gap={max_gap:.4e}")
print(f"  Initial mobile H2O component inventory={total_water:.9g} mol (all 101 cells)")
print("  Liquid/gas component totals, gas mole fractions, ideal EOS and fluid/rock energy storage verified.")

# Check the actual output of AssembleMultiphase on the live-reader grid.
# In the explicitly sealed diagnostic X_new == X_old, with no gravity,
# reactions, exterior sources or constraints. The fixture disables
# diffusion, so phase-potential upwind advection can be checked directly.
faces = table("multiphase-fv-faces.tsv", ("face",))
rates = table("multiphase-fv-component-rates.tsv", ("face","component"))
res = table("multiphase-fv-residual.tsv", ("cell","equation"))
blocks = table("multiphase-fv-graph.tsv", ("row_cell","column_cell"))
assert len(faces) == 100
assert len(rates) == 100*len(components)
assert len(res) == 101*(len(components)+4)
assert len(blocks) == 301
# Independent adjacency and oriented flux divergence, including energy.
rows = sorted(components) + ["energy"]
div = {(i,sp):0.0 for i in range(1,102) for sp in rows}
expected_blocks = {(str(i),str(j)) for i in range(1,102)
                   for j in range(max(1,i-1),min(101,i+1)+1)}
assert set(blocks) == expected_blocks
indices = set()
for (lr,rr), block in blocks.items():
    magnitude = float(block["max_abs_entry"])
    assert math.isfinite(magnitude) and magnitude >= 0
    if lr == rr:
        assert magnitude > 0
    indices.add(int(block["block_index"]))
assert indices == set(range(1,302))
# At least one nonzero coupling across each strongly driven interface.
for i,j in ((2,3),(100,101)):
    assert float(blocks[str(i),str(j)]["max_abs_entry"]) > 0
    assert float(blocks[str(j),str(i)]["max_abs_entry"]) > 0

n_driven = 0
for f in range(1,101):
    row = faces[str(f),]
    l, r = int(row["left"]), int(row["right"])
    # Enumerate unique, +x oriented faces, no exterior/ghost faces.
    assert (l,r) == (f,f+1)
    area, dl, dr, grav, kl, kr, H, heat = (float(row[k]) for k in
        ("area_m2","left_distance_m","right_distance_m","gravity_m_s2",
         "k_left_m2","k_right_m2","transmissibility_m3","energy_W"))
    assert close(area,1.0) and grav == 0
    assert close(dl,0.5*float(grid[str(l),water]["dx_m"]))
    assert close(dr,0.5*float(grid[str(r),water]["dx_m"]))
    assert close_k(kl,float(materials[str(l),]["kx_m2"]))
    assert close_k(kr,float(materials[str(r),]["kx_m2"]))
    assert close_k(H,area/(dl/kl+dr/kr)), (f,H)
    assert math.isfinite(heat)
    # Liquid viscosity in this fixture is constant (all viscosity slopes
    # deliberately zero). Gas pressure on gas-bearing cells is their common
    # bubble pressure; at mixed interfaces the high-P donor is gas-free.
    pl, pr = phase[str(l),], phase[str(r),]
    dp = float(pl["pw_Pa"])-float(pr["pw_Pa"])
    upstream = l if dp >= 0 else r
    pu = phase[str(upstream),]
    ql = H*float(pu["krw"])*dp/8.9e-4
    dpg = float(pl["pg_Pa"])-float(pr["pg_Pa"])
    pgu = pl if dpg >= 0 else pr
    # All gas volume fluxes vanish for this fixture (apart from tiny
    # pressure-roundoff in adjacent recharge cells).
    assert float(pgu["krg"]) == 0 or abs(dpg) <= 1e-7
    if abs(ql)>1e-10:
        n_driven += 1
    for sp in components:
        mass = float(rates[str(f),sp]["rate_mol_s"])
        tl = float(inventory[str(upstream),sp]["liquid_mol_m3_phase"])
        assert math.isclose(mass,ql*tl,rel_tol=2e-7,abs_tol=1e-12*max(1,abs(tl))), (f,sp,mass,ql*tl)
        div[l,sp] += mass
        div[r,sp] -= mass
    div[l,"energy"] += heat
    div[r,"energy"] -= heat
assert n_driven >= 2
max_scaled_balance=0.0
for sp in rows:
    vals=[]
    for cell in range(1,102):
        v=float(res[str(cell),sp]["residual"])
        exp=div[cell,sp]
        assert math.isclose(v,exp,rel_tol=1e-9,abs_tol=1e-12), (cell,sp,v,exp)
        vals.append(v)
    scale=max(1.0,math.fsum(abs(v) for v in vals))
    balance=abs(math.fsum(vals))/scale
    assert balance <= 1e-12, (sp,balance)
    max_scaled_balance=max(max_scaled_balance,balance)
for cell in range(1,102):
    for eq in ("ln_I","ln_aw","phase"):
        assert abs(float(res[str(cell),eq]["residual"])) <= 1.01e-8, (cell,eq)

print("PASS: live finite-volume graph, nonuniform geometry, harmonic normal permeability and analytical sparse assembly.")
print(f"  101 cells; 100 internal faces; 301 CSR cell blocks; {n_driven} liquid-flow faces")
print(f"  Component/energy residuals match signed face divergence; max scaled global imbalance={max_scaled_balance:.4e}")
print("  Closed assembly diagnostic only; no timestep, real boundaries, fixed-cell constraints or reactions applied.")

# Mineral sources attached to the same closed grid. All old mobile and
# thermal inventories and all face rates are unchanged. The trial time
# interval is one second, NOT an accepted time step.
solids = table("multiphase-reactive-minerals.tsv", ("cell","mineral"))
paths = table("multiphase-reactive-paths.tsv", ("cell","path"))
nu = table("multiphase-reactive-stoich.tsv", ("path","component"))
react = table("multiphase-reactive-sources.tsv", ("cell","component"))
heat = table("multiphase-reactive-energy.tsv", ("cell",))
assert len(solids) == len(paths) == len(heat) == 101
assert len(nu) == len(components)
assert len(react) == 101*len(components)
assert all(k == "1" for k,sp in nu)
assert any(float(nu["1",sp]["coefficient"]) != 0 for sp in components)
assert float(nu["1",water]["coefficient"]) != 0, "Water must remain a component of the pyrite stoichiometry."
active = 0
h2o_rate = 0.0
for i in range(1,102):
    key = str(i)
    path = paths[key,"1"]
    mineral = path["mineral"].strip()
    assert mineral.lower() == "pyrite"
    solid = solids[key,mineral]
    volume = float(grid[key,water]["volume_m3"])
    old, trial, vm, net = (float(solid[k]) for k in
                           ("old_vf","trial_vf","molar_volume_m3_mol","rate_mol_m3_s"))
    k25, base, area, omega, rate = (float(path[k]) for k in
                           ("k25_mol_m2_s","base_area_m2_m3","reactive_area_m2_m3","ln_omega","rate_mol_m3_s"))
    assert close(old,0.002) and 0 <= trial <= 1 and vm > 0
    assert math.isclose(k25,10**(-6.522874528),rel_tol=2e-7), (i,k25)
    assert math.isfinite(omega) and math.isfinite(rate)
    expected_area = 0.0 if i in (1,2,101) else 1.0
    assert close(base,expected_area) and close(area,expected_area), (i,base,area)
    assert math.isclose(net,rate,rel_tol=1e-12,abs_tol=1e-30)
    assert math.isclose(trial-old,vm*rate,rel_tol=2e-7,abs_tol=5e-18), (i,trial-old,vm*rate)
    if area == 0:
        assert rate == 0 and trial == old
    else:
        active += int(rate != 0)
    for sp in components:
        source = react[key,sp]
        m, a, total, residual = (float(source[k]) for k in
                                  ("mineral_transfer","aqueous_transfer","total_transfer","residual"))
        expected = -float(nu["1",sp]["coefficient"])*rate
        assert math.isclose(m,expected,rel_tol=1e-11,abs_tol=1e-30), (i,sp,m,expected)
        assert a == 0.0, "This fixture has no homogeneous kinetic reactions"
        assert math.isclose(total,m,rel_tol=1e-11,abs_tol=1e-30)
        old_residual = float(res[key,sp]["residual"])
        assert math.isclose(residual,old_residual-volume*total,rel_tol=1e-9,abs_tol=1e-12), (i,sp,residual)
        if sp == water:
            h2o_rate += volume*total
    assert float(heat[key,]["reaction_heat_W_m3"]) == 0
    assert math.isclose(float(heat[key,]["residual_W"]),float(res[key,"energy"]["residual"]),
                        rel_tol=1e-9,abs_tol=1e-12)
assert active == 98, (active,"Expected nonzero pyrite reaction in every initial-condition cell")
assert h2o_rate != 0 and math.isfinite(h2o_rate)
print("PASS: live mineral inventories, kinetic pathways, SI rates and conservative reactive sparse assembly.")
print(f"  {active} reacting pyrite cells, 3 zero-area cells; signed H2O source={h2o_rate:.9g} mol/s")
print("  Mineral trial volume and -stoichiometry*rate sources checked for all components.")
print("  No aqueous kinetic reaction in this fixture; reaction enthalpy and porosity/permeability feedback remain disabled.")
PY
echo "Aqueous audit: $PWD/multiphase-initial-chemistry.tsv"
echo "Gas audit:     $PWD/multiphase-initial-gases.tsv"
echo "Log:           $PWD/live_initialization.log"
echo "Spatial audit: $PWD/multiphase-grid-chemistry.tsv"
echo "Material audit: $PWD/multiphase-grid-materials.tsv"
echo "Phase audit:    $PWD/multiphase-initial-phase.tsv"
echo "Inventory:      $PWD/multiphase-initial-inventory.tsv"
echo "Phase gas audit: $PWD/multiphase-initial-gas-phase.tsv"
echo "FV faces:       $PWD/multiphase-fv-faces.tsv"
echo "FV rates:       $PWD/multiphase-fv-component-rates.tsv"
echo "FV residual:    $PWD/multiphase-fv-residual.tsv"
echo "FV graph:       $PWD/multiphase-fv-graph.tsv"
echo "Mineral audit:   $PWD/multiphase-reactive-minerals.tsv"
echo "Kinetic sources: $PWD/multiphase-reactive-sources.tsv"

# Second diagnostic: actual conventional boundary records, reservoir
# chemical/phase state and the legacy Darcy gravity orientation.
# This is deliberately NOT the original Richards hydraulic benchmark.
cd "$openwork"
python3 - <<'PY'
from pathlib import Path
import re
p = Path("live_initialization.in")
s = p.read_text()
def subst(pattern, replacement):
    global s
    s, count = re.subn(pattern, replacement, s)
    assert count == 1, pattern
subst(r"(?im)^multiphase_reaction_test true[ \t]*$", "multiphase_reaction_test true\nmultiphase_boundary_test true\nmultiphase_sealed_flux true")
subst(r"(?im)^recharge 101-101 1-1 1-1 fix[ \t]*$", "recharge 101-101 1-1 1-1")
subst(r"(?im)^X_begin[ \t]+recharge[ \t]+Dirichlet[ \t]*$", "X_begin initial Dirichlet")
subst(r"(?im)^Richards[ \t]+true[ \t]*$", "Richards false")
# Remove the old hydraulic inlet/outlet records, not the chemical BCs.
s, count = re.subn(r"(?im)^[ \t]*boundary_condition[ \t]+[^\n]*\n", "", s)
assert count == 2
s, count = re.subn(r"(?im)^[ \t]*read_richards_ic_file[ \t]+[^\n]*\n", "", s)
assert count == 1
p.write_text(s)
PY
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > live_open.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q "MULTIPHASE INITIAL REACTIVE ASSEMBLY COMPLETE" live_open.log || \
   ! grep -q "MULTIPHASE LIVE BOUNDARIES AND GRAVITY COMPLETE" live_open.log || \
   ! grep -q "MULTIPHASE OPEN REACTIVE ASSEMBLY COMPLETE" live_open.log || \
   ! grep -q "Multiphase solver dispatch is not yet enabled" live_open.log; then
    tail -n 80 live_open.log
    echo "FAIL: live exterior boundary assembly." >&2
    echo "Log: $PWD/live_open.log" >&2
    exit 1
fi

python3 - <<'PY'
import csv, math
def table(path, keys):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    out={tuple(r[k].strip() for k in keys):r for r in rows}
    assert len(rows)==len(out) and rows, path
    return out
phase=table("multiphase-initial-phase.tsv",("cell",))
inventory=table("multiphase-initial-inventory.tsv",("cell","component"))
grid=table("multiphase-grid-chemistry.tsv",("cell","component"))
materials=table("multiphase-grid-materials.tsv",("cell",))
closed=table("multiphase-reactive-sources.tsv",("cell","component"))
closed_energy=table("multiphase-reactive-energy.tsv",("cell",))
faces=table("multiphase-open-faces.tsv",("face",))
rates=table("multiphase-open-component-rates.tsv",("face","component"))
res=table("multiphase-open-residual.tsv",("cell","equation"))
b=table("multiphase-open-reservoir.tsv",("reservoir","component"))
components={sp for _,sp in inventory}
water=next(sp for sp in components if sp.lower()=="h2o")
eqs=components|{"energy"}
assert len(faces)==101 and len(b)==len(components)
assert len(rates)==101*len(components)
assert len(res)==101*len(eqs)
assert all(int(row["fixed"])==0 for row in grid.values())
g=float(faces["1",]["gravity_m_s2"])
assert math.isclose(abs(g),9.806,rel_tol=1e-10)
div={(i,sp):0.0 for i in range(1,102) for sp in eqs}
exterior={sp:0.0 for sp in eqs}
for f in range(1,102):
    row=faces[str(f),]
    l,r,bid=(int(row[k]) for k in ("left","right","reservoir"))
    grav=float(row["gravity_m_s2"])
    if f<=100:
        assert (l,r,bid)==(f,f+1,0)
        assert math.isclose(grav,g,rel_tol=1e-12)
    else:
        # x_begin normal points from cell 1 toward negative x; x_end
        # was explicitly sealed and must not appear in this FV graph.
        assert (l,r,bid)==(1,0,1)
        assert math.isclose(grav,-g,rel_tol=1e-12)
        assert math.isclose(float(row["left_distance_m"]),0.0125)
        assert float(row["right_distance_m"])==0
        assert math.isclose(float(row["transmissibility_m3"]),
                            float(materials["1",]["kx_m2"])/0.0125,rel_tol=1e-10)
    for sp in eqs:
        v=float(row["energy_W"]) if sp=="energy" else float(rates[str(f),sp]["rate_mol_s"])
        assert math.isfinite(v)
        div[l,sp]+=v
        if r>0:
            div[r,sp]-=v
        else:
            exterior[sp]+=v
# Two neighboring gas-free initial cells at identical pressure:
# gravity is the sole driving force on face 4 (positive x).
q4=float(rates["4",water]["rate_mol_s"])
H4=float(faces["4",]["transmissibility_m3"])
rho4=float(phase["4",]["rho_l"])
w4=float(inventory["4",water]["liquid_mol_m3_phase"])
d4=float(faces["4",]["left_distance_m"])+float(faces["4",]["right_distance_m"])
assert math.isclose(q4,H4/8.9e-4*g*d4*rho4*w4,rel_tol=2e-7,abs_tol=1e-15)
# x_begin reservoir uses the *named initial condition*, not the local
# recharge cell chemistry. Upwind reservoir is gas-free and higher P.
row=faces["101",]
br=b["1",water]
pr=float(br["pw_Pa"])
pl=float(phase["1",]["pw_Pa"])
rho=float(phase["1",]["rho_l"])
dl=float(row["left_distance_m"])
assert math.isclose(pr,200000.0) and float(br["sg"])==0
assert math.isclose(float(br["krw"]),1.0)
assert float(br["pg_Pa"])>float(phase["1",]["pg_Pa"])+abs(g)*dl*float(phase["1",]["rho_g"])
drive=pl-pr-g*dl*rho
assert drive<0
ql=float(row["transmissibility_m3"])*drive/float(br["mu_liquid"])
for sp in components:
    c=float(b["1",sp]["liquid_mol_m3_phase"])
    reference=float(inventory["4",sp]["liquid_mol_m3_phase"])
    assert math.isclose(c,reference,rel_tol=2e-7,abs_tol=1e-14), (sp,c,reference)
    assert math.isclose(exterior[sp],ql*c,rel_tol=2e-7,abs_tol=1e-12), (sp,exterior[sp],ql*c)
# All component and energy residuals reproduce oriented face divergence
# minus the bulk-volume-scaled, unchanged reaction source.
max_balance=0.0
for sp in eqs:
    corrected=[]
    for i in range(1,102):
        row=res[str(i),sp]
        source=float(row["transfer_per_m3"])
        expected_source=(float(closed_energy[str(i),]["reaction_heat_W_m3"]) if sp=="energy"
                         else float(closed[str(i),sp]["total_transfer"]))
        assert math.isclose(source,expected_source,rel_tol=1e-11,abs_tol=1e-30)
        vol=float(grid[str(i),water]["volume_m3"])
        residual=float(row["residual"])
        assert math.isclose(residual,div[i,sp]-vol*source,rel_tol=1e-9,abs_tol=1e-12), (i,sp)
        corrected.append(residual+vol*source)
    scale=max(1.0,math.fsum(abs(v) for v in corrected),abs(exterior[sp]))
    balance=abs(math.fsum(corrected)-exterior[sp])/scale
    assert balance<=1e-12, (sp,balance)
    max_balance=max(max_balance,balance)
print("PASS: live named reservoir, explicit sealed exterior, gravity and conservative open reactive assembly.")
print(f"  100 internal faces; 1 reservoir face; gravity_x={g:.6g} m/s2; H2O exterior rate={exterior[water]:.9g} mol/s")
print(f"  Signed exterior rates balance all component and energy residuals; max scaled imbalance={max_balance:.4e}")
PY
echo "Open boundary audits: $PWD"
echo "Open boundary log:    $PWD/live_open.log"

# Third diagnostic: heterogeneous recharge on a 6 x 40 x 1 grid.
# Do not alter the tracked ARD input. Independent liquid/gas rates and
# heat fluxes are integrated across actual face areas.
cd "$zonework"
python3 - <<'PY'
from pathlib import Path
import re
p = Path("live_initialization.in")
s = p.read_text()
def subst(pattern, replacement, expected=1):
    global s
    s, count = re.subn(pattern, replacement, s)
    assert count == expected, (pattern,count)
subst(r"(?im)^multiphase_reaction_test true[ \t]*$", "multiphase_reaction_test true\nmultiphase_boundary_test true")
subst(r"(?im)^xzones[ \t]+[^\n]*$", "xzones 6 0.05\nyzones 20 0.04 20 0.08")
subst(r"(?im)^permeability_y[ \t]+[^\n]*$", "permeability_y 9.112E-14 default")
subst(r"(?ims)^INITIAL_CONDITIONS[ \t]*\n.*?^END[ \t]*$",
      "INITIAL_CONDITIONS\ninitial 1-6 1-40 1-1\nrecharge 1-2 21-40 1-1\nEND")
subst(r"(?im)^Richards[ \t]+true[ \t]*$", "Richards false")
subst(r"(?im)^[ \t]*boundary_condition[ \t]+[^\n]*\n", "", 2)
subst(r"(?im)^[ \t]*read_richards_ic_file[ \t]+[^\n]*\n", "")
s += """

MULTIPHASE_BOUNDARIES
default_boundary sealed
boundary zone 0-0 1-20 1-1
  liquid_flux      9.51E-09
  liquid_condition initial
  heat_flux        2.0
end_zone
boundary zone 0-0 21-40 1-1
  liquid_flux      2.50E-09
  liquid_condition recharge
  gas_flux         1.0E-08
  gas_condition    recharge
end_zone
boundary zone 7-7 1-40 1-1
  liquid_flux      -1.0E-09
  gas_no_flow      true
  gas_no_diffusion true
end_zone
END
"""
p.write_text(s)
PY
# Independent phase pressure diagnostic, using the exact same 2D grid.
pressurework="$work/Exercises/ARD-BenchmarkRuns/levl1-pressure"
cp -a "$zonework" "$pressurework"
diffusionwork="$work/Exercises/ARD-BenchmarkRuns/levl1-diffusion"
cp -a "$zonework" "$diffusionwork"
# Copy invalid cases before the successful run generates audit files.
for bad in overlap interior; do
    cp -a "$zonework" "$work/Exercises/ARD-BenchmarkRuns/levl1-zone-$bad"
done
python3 - <<'PY'
from pathlib import Path
p=Path("../levl1-zone-overlap/live_initialization.in")
s=p.read_text().replace("0-0 21-40 1-1","0-0 20-40 1-1")
p.write_text(s)
p=Path("../levl1-zone-interior/live_initialization.in")
s=p.read_text().replace("0-0 21-40 1-1","1-1 21-40 1-1")
p.write_text(s)
PY
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > live_zones.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q "MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE" live_zones.log || \
   ! grep -q "MULTIPHASE OPEN REACTIVE ASSEMBLY COMPLETE" live_zones.log || \
   ! grep -q "Multiphase solver dispatch is not yet enabled" live_zones.log; then
    tail -n 80 live_zones.log
    echo "FAIL: zoned exterior boundary assembly. Log: $PWD/live_zones.log" >&2
    exit 1
fi
python3 - <<'PY'
import csv, math
def table(path,keys):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    out={tuple(r[k].strip() for k in keys):r for r in rows}
    assert len(rows)==len(out) and rows,path
    return out
zones=table("multiphase-boundary-zones.tsv",("zone","cell"))
faces=table("multiphase-open-faces.tsv",("face",))
rates=table("multiphase-open-component-rates.tsv",("face","component"))
res=table("multiphase-open-residual.tsv",("cell","equation"))
inventory=table("multiphase-initial-inventory.tsv",("cell","component"))
grid=table("multiphase-grid-chemistry.tsv",("cell","component"))
phase=table("multiphase-initial-phase.tsv",("cell",))
components={sp for _,sp in inventory}
water=next(sp for sp in components if sp.lower()=="h2o")
eqs=components|{"energy"}
assert len(zones)==80 and len(res)==240*len(eqs)
assert len(faces)==5*40+6*39
assert len(rates)==len(faces)*len(components)
assert all(int(row["right"])>0 and int(row["reservoir"])==0 for row in faces.values())
assert all(int(row["fixed"])==0 for row in grid.values())
div={(str(i),sp):0.0 for i in range(1,241) for sp in eqs}
for (f,),row in faces.items():
    l,r=row["left"].strip(),row["right"].strip()
    for sp in eqs:
        v=float(row["energy_W"] if sp=="energy" else rates[f,sp]["rate_mol_s"])
        div[l,sp]+=v
        div[r,sp]-=v
expected={(str(i),sp):0.0 for i in range(1,241) for sp in eqs}
inlet1=inlet2=outlet=gas=heat=0.0
for (zone,cell),row in zones.items():
    i,j,k,side=(int(row[key]) for key in ("ix","iy","iz","side"))
    assert k==1 and int(cell)==i+6*(j-1)
    area,lrate,grate,power=(float(row[key]) for key in ("area_m2","liquid_m3_s","gas_m3_s","heat_W"))
    assert math.isclose(area,0.04 if j<=20 else 0.08,rel_tol=1e-7)
    geom=grid[cell,water]
    assert math.isclose(area,float(geom["dy_m"])*float(geom["dz_m"]),rel_tol=1e-12)
    if zone=="1":
        assert (i,side)==(1,-1) and j<=20
        assert math.isclose(lrate,area*9.51e-9) and grate==0
        assert math.isclose(power,2*area)
        inlet1+=lrate
        heat+=power
    elif zone=="2":
        assert (i,side)==(1,-1) and j>=21
        assert math.isclose(lrate,area*2.50e-9) and math.isclose(grate,area*1e-8)
        assert power==0
        inlet2+=lrate
        gas+=grate
    else:
        assert zone=="3" and (i,side)==(6,1)
        assert math.isclose(lrate,-area*1e-9) and grate==power==0
        outlet+=lrate
    # Both injection conditions equal the adjacent initialized states
    # at x=1 in this fixture. Negative flux uses the interior outflow.
    for sp in components:
        lc=float(inventory[cell,sp]["liquid_mol_m3_phase"])
        gc=float(inventory[cell,sp]["gas_mol_m3_phase"])
        expected[cell,sp]+=lrate*lc+grate*gc
    # At the reference temperature, gas enthalpy is zero, but liquid
    # enthalpy still contains its pressure integral. Independent SI
    # check of the same constant-compressibility thermodynamic model.
    t=float(phase[cell,]["temperature_K"])
    assert math.isclose(t,298.15,abs_tol=1e-10)
    dp=float(phase[cell,]["pw_Pa"])-100000.0
    z=4.5e-10*dp
    exprel=math.expm1(z)/z if z else 1.0
    hl=(1-2.57e-4*t)*dp*exprel
    expected[cell,"energy"]+=lrate*hl+power
assert math.isclose(inlet1,20*0.04*9.51e-9,rel_tol=1e-7)
assert math.isclose(inlet2,20*0.08*2.50e-9,rel_tol=1e-7)
assert math.isclose(outlet,-20*(0.04+0.08)*1e-9,rel_tol=1e-7)
assert math.isclose(gas,20*0.08*1e-8,rel_tol=1e-7)
# Actual sparse residual and assembled source terms, including solvent
# water and energy, must reproduce finite-volume conservation exactly.
for key,row in res.items():
    cell,sp=key
    v=float(grid[cell,water]["volume_m3"])
    source=float(row["transfer_per_m3"])
    residual=float(row["residual"])
    b=float(row["boundary_inward"])
    assert math.isclose(b,expected[key],rel_tol=2e-7,abs_tol=1e-12 if sp=="energy" else 1e-14), (key,b,expected[key])
    assert math.isclose(residual,div[key]-v*source-b,rel_tol=1e-9,abs_tol=1e-12),(key,residual)
print("PASS: 2D grid-zone liquid and gas fluxes, separate feed conditions, heat flux and conservative assembly.")
print(f"  20 + 20 inlet faces; 40 outlet faces; Q1={inlet1:.9g}, Q2={inlet2:.9g}, Qout={outlet:.9g} m3/s")
print(f"  Gas injection={gas:.9g} m3/s; prescribed heat={heat:.9g} W")
PY
echo "Zoned boundary audits: $PWD"
for bad in overlap interior; do
    cd "$work/Exercises/ARD-BenchmarkRuns/levl1-zone-$bad"
    set +e
    timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > invalid_zones.log 2>&1
    status=$?
    set -e
    if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
       ! grep -q 'Multiphase boundary zone capture failed' invalid_zones.log || \
       grep -q 'MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE' invalid_zones.log; then
        tail -n 60 invalid_zones.log
        echo "FAIL: invalid $bad zone was not rejected by zone reader." >&2
        exit 1
    fi
done
echo "PASS: overlapping and interior-only zones rejected."

# Fourth diagnostic: actual input reader and mixed phase pressure/rate
# assembly. Same 240 interior cells; no new exterior Newton unknowns.
cd "$pressurework"
python3 - <<'PY'
from pathlib import Path
p=Path("live_initialization.in")
s=p.read_text()
old="  liquid_condition initial\n  heat_flux"
assert s.count(old)==1
s=s.replace(old,"  liquid_condition initial\n  gas_pressure     300000.0\n  gas_condition    recharge\n  heat_flux")
old="  liquid_flux      -1.0E-09"
assert s.count(old)==1
s=s.replace(old,"  liquid_pressure  125796.6\n  liquid_outflow   true")
p.write_text(s)
PY
# Reject pressure plus a prescribed rate on the same phase at the face.
conflictwork="$work/Exercises/ARD-BenchmarkRuns/levl1-pressure-conflict"
cp -a "$pressurework" "$conflictwork"
python3 - "$conflictwork/live_initialization.in" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
old="  gas_pressure     300000.0"
assert s.count(old)==1
p.write_text(s.replace(old,old+"\n  gas_flux         1.0E-08"))
PY
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > live_pressure.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q "MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE" live_pressure.log || \
   ! grep -q "MULTIPHASE OPEN REACTIVE ASSEMBLY COMPLETE" live_pressure.log || \
   ! grep -q "Multiphase solver dispatch is not yet enabled" live_pressure.log; then
    tail -n 80 live_pressure.log
    echo "FAIL: live independent phase pressure assembly. Log: $PWD/live_pressure.log" >&2
    exit 1
fi
python3 - <<'PY'
import csv,math
def table(path,keys):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    out={tuple(r[k].strip() for k in keys):r for r in rows}
    assert rows and len(rows)==len(out),path
    return out
zones=table("multiphase-boundary-zones.tsv",("zone","cell"))
faces=table("multiphase-open-faces.tsv",("face",))
rates=table("multiphase-open-component-rates.tsv",("face","component"))
res=table("multiphase-open-residual.tsv",("cell","equation"))
inv=table("multiphase-initial-inventory.tsv",("cell","component"))
grid=table("multiphase-grid-chemistry.tsv",("cell","component"))
phase=table("multiphase-initial-phase.tsv",("cell",))
gas=table("multiphase-initial-gas-phase.tsv",("cell","gas"))
components={sp for _,sp in inv}
water=next(sp for sp in components if sp.lower()=="h2o")
eqs=components|{"energy"}
assert len(zones)==80 and len(faces)==434 and len(res)==240*len(eqs)
assert all(int(f["right"])>0 and int(f["reservoir"])==0 for f in faces.values())
div={(str(i),sp):0.0 for i in range(1,241) for sp in eqs}
expected=div.copy()
for (f,),row in faces.items():
    l,r=row["left"].strip(),row["right"].strip()
    for sp in eqs:
        v=float(row["energy_W"] if sp=="energy" else rates[f,sp]["rate_mol_s"])
        div[l,sp]+=v
        div[r,sp]-=v
# Named gas feed is recharge; cell 121 has the same capillary material.
# At its 298.15 K reference temperature, Wilke viscosity is independent
# of pressure for the ideal gas model. Calculate it from species data.
source_cell="121"
species={name:float(v["mole_fraction"]) for (cell,name),v in gas.items() if cell==source_cell}
params={"h2(g)":(2.01588,8.9e-6),"co2(g)":(44.0095,1.48e-5),"o2(g)":(31.9988,2.07e-5)}
def phi(i,j):
    mi,ui=params[i.lower()]
    mj,uj=params[j.lower()]
    return (1+math.sqrt(ui/uj)*(mj/mi)**0.25)**2/math.sqrt(8*(1+mi/mj))
mu_g=sum(yi*params[i.lower()][1]/sum(yj*phi(i,j) for j,yj in species.items())
         for i,yi in species.items())
assert mu_g>0 and math.isclose(sum(species.values()),1.0,rel_tol=1e-10)
gas_scale=300000.0/float(phase[source_cell,]["pg_Pa"])
sum_gas=sum_out=0.0
for (zone,cell),row in zones.items():
    a,d,g,k=(float(row[key]) for key in ("area_m2","distance_m","gravity_normal_m_s2","normal_K_m2"))
    pw,pg,rhol,rhog,krw=(float(phase[cell,][key]) for key in ("pw_Pa","pg_Pa","rho_l","rho_g","krw"))
    assert math.isclose(d,0.025,rel_tol=1e-7)
    assert math.isclose(k,9.112e-14,rel_tol=1e-7)
    assert math.isclose(abs(g),9.806,rel_tol=1e-10)
    ql=float(row["liquid_m3_s"])
    qg=float(row["gas_m3_s"])
    heat=float(row["heat_W"])
    gsrc=cell
    gscale=1.0
    if zone=="1":
        assert int(phase[cell,]["has_gas"])==0
        assert float(row["liquid_pressure_Pa"])==0.0
        assert float(row["gas_pressure_Pa"])==300000.0
        assert qg==0.0
        qg=-a*k/d*(pg-300000.0+g*d*rhog)/mu_g
        assert qg>0.0
        gsrc=source_cell
        gscale=gas_scale
        sum_gas+=qg
    elif zone=="3":
        assert int(row["liquid_outflow_only"])==1 and float(row["gas_pressure_Pa"])==0.0
        assert math.isclose(float(row["liquid_pressure_Pa"]),125796.6)
        assert ql==qg==0.0
        drive=pw-125796.6+g*d*rhol
        ql=-a*k/d*krw/8.9e-4*max(drive,0.0)
        assert ql<0.0
        sum_out+=ql
    else:
        assert zone=="2" and ql>0.0 and qg>0.0
    for sp in components:
        lc=float(inv[cell,sp]["liquid_mol_m3_phase"])
        gc=float(inv[gsrc,sp]["gas_mol_m3_phase"])*gscale
        expected[cell,sp]+=ql*lc+qg*gc
    # Enthalpy density = internal energy density + pressure. Every
    # prescribed liquid-rate feed in this test matches its owner cell.
    hl=float(phase[cell,]["u_liquid"])+pw
    expected[cell,"energy"]+=ql*hl+heat
    # Gas reference enthalpies are all zero at 298.15 K.
assert sum_gas>0.0 and sum_out<0.0
for key,row in res.items():
    cell,sp=key
    volume=float(grid[cell,water]["volume_m3"])
    source=float(row["transfer_per_m3"])
    measured=float(row["boundary_inward"])
    assert math.isclose(measured,expected[key],rel_tol=2e-7,
                        abs_tol=1e-11 if sp=="energy" else 1e-13),(key,measured,expected[key])
    assert math.isclose(float(row["residual"]),div[key]-volume*source-measured,
                        rel_tol=1e-9,abs_tol=1e-12),key
print("PASS: live independent gas pressure with liquid recharge, liquid pressure outflow and all component/energy balances.")
print(f"  Gas pressure inlet: {sum_gas:.9g} m3/s; pressure-controlled liquid outlet: {sum_out:.9g} m3/s")
PY
echo "Independent pressure boundary audits: $PWD"
cd "$conflictwork"
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > pressure_conflict.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q 'Multiphase boundary zone capture failed' pressure_conflict.log || \
   grep -q 'MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE' pressure_conflict.log; then
    tail -n 60 pressure_conflict.log
    echo "FAIL: same-phase pressure and rate conflict not rejected." >&2
    exit 1
fi
echo "PASS: simultaneous pressure and flux for the same phase rejected."

# Fifth diagnostic: independent exterior diffusion with zero hydraulic
# fluxes. Gas-free upper zone cannot diffuse gas, gas-bearing lower
# zone exchanges with the more oxygen-rich exterior condition.
cd "$diffusionwork"
python3 - <<'PY'
from pathlib import Path
import re
p=Path("live_initialization.in")
s=p.read_text()
m=re.search(r"(?ims)^Condition[ \t]+recharge[ \t]*\n.*?^END[ \t]*$",s)
assert m
depleted=m.group()
depleted=re.sub(r"(?im)^Condition[ \t]+recharge", "Condition depleted",depleted)
depleted,n=re.subn(r"(?im)^(O2\(aq\)[ \t]+O2\(g\)[ \t]+)\S+",r"\g<1>0.1",depleted)
assert n==1
s=s[:m.end()]+"\n\n"+depleted+s[m.end():]
assert s.count("recharge 1-2 21-40 1-1")==1
s=s.replace("recharge 1-2 21-40 1-1","depleted 1-2 21-40 1-1\nrecharge 6-6 21-40 1-1")
s,n=re.subn(r"(?ims)^MULTIPHASE_BOUNDARIES[ \t]*\n.*?^END[ \t]*$", """MULTIPHASE_BOUNDARIES
default_boundary sealed
boundary zone 0-0 1-20 1-1
  gas_no_flow true
  gas_diffusion_condition recharge
end_zone
boundary zone 0-0 21-40 1-1
  liquid_no_flow true
  liquid_diffusion_condition initial
  gas_no_flow true
  gas_diffusion_condition recharge
end_zone
END""",s)
assert n==1
p.write_text(s)
p=Path("multiphase_initialization.nml")
s=p.read_text()
assert s.count("molecular_liquid=0.0, molecular_gas=0.0,")==1
s=s.replace("molecular_liquid=0.0, molecular_gas=0.0,",
            "molecular_liquid=1.0e-9, molecular_gas=2.1e-5,")
s+="\n&condition_phase\n condition_name='depleted', mode='bubble', gas_saturation=0.02,\n/\n"
p.write_text(s)
PY
diffconflict="$work/Exercises/ARD-BenchmarkRuns/levl1-diffusion-conflict"
cp -a "$diffusionwork" "$diffconflict"
python3 - "$diffconflict/live_initialization.in" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
assert "gas_diffusion_condition recharge" in s
p.write_text(s.replace("gas_diffusion_condition recharge",
                       "gas_diffusion_condition recharge\n  gas_no_diffusion true",1))
PY
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > live_diffusion.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q "MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE" live_diffusion.log || \
   ! grep -q "MULTIPHASE OPEN REACTIVE ASSEMBLY COMPLETE" live_diffusion.log || \
   ! grep -q "Multiphase solver dispatch is not yet enabled" live_diffusion.log; then
    tail -n 80 live_diffusion.log
    echo "FAIL: live independent diffusion boundary assembly. Log: $PWD/live_diffusion.log" >&2
    exit 1
fi
python3 - <<'PY'
import csv,math
def table(path,keys):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    out={tuple(r[k].strip() for k in keys):r for r in rows}
    assert rows and len(rows)==len(out),path
    return out
zones=table("multiphase-boundary-zones.tsv",("zone","cell"))
faces=table("multiphase-open-faces.tsv",("face",))
rates=table("multiphase-open-component-rates.tsv",("face","component"))
res=table("multiphase-open-residual.tsv",("cell","equation"))
inv=table("multiphase-initial-inventory.tsv",("cell","component"))
grid=table("multiphase-grid-chemistry.tsv",("cell","component"))
phase=table("multiphase-initial-phase.tsv",("cell",))
gas=table("multiphase-initial-gas-phase.tsv",("cell","gas"))
materials=table("multiphase-grid-materials.tsv",("cell",))
components={sp for _,sp in inv}
water=next(sp for sp in components if sp.lower()=="h2o")
oxygen=next(sp for sp in components if sp.lower()=="o2(aq)")
eqs=components|{"energy"}
assert len(zones)==40 and len(faces)==434 and len(res)==240*len(eqs)
assert all(int(f["right"])>0 and int(f["reservoir"])==0 for f in faces.values())
div={(str(i),sp):0.0 for i in range(1,241) for sp in eqs}
expected=div.copy()
for (f,),row in faces.items():
    l,r=row["left"].strip(),row["right"].strip()
    for sp in eqs:
        v=float(row["energy_W"] if sp=="energy" else rates[f,sp]["rate_mol_s"])
        div[l,sp]+=v
        div[r,sp]-=v
def value(cell,key):
    return float(phase[cell,][key])
def gasbasis(cell):
    return sum(float(r["mol_m3_gas"]) for (i,_),r in gas.items() if i==cell)
def lc(cell,sp):
    return float(inv[cell,sp]["liquid_mol_m3_phase"])/value(cell,"water_kg_m3_liquid")
def gc(cell,sp):
    return float(inv[cell,sp]["gas_mol_m3_phase"])/gasbasis(cell)
sum_o2=0.0
max_diff=0.0
for (zone,cell),row in zones.items():
    assert all(float(row[k])==0 for k in ("liquid_m3_s","gas_m3_s","liquid_pressure_Pa","gas_pressure_Pa","heat_W"))
    assert int(row["gas_diffusion_condition"])>0
    sg=value(cell,"sg")
    if zone=="1":
        assert sg==0 and int(row["liquid_diffusion_condition"])==0
        continue
    assert zone=="2" and sg>0 and int(row["liquid_diffusion_condition"])>0
    # Gas-bearing reference condition is assigned at x=6, y=21.
    # Initial liquid reference is at x=3, y=21.
    gx,lx="126","123"
    phi=float(materials[cell,]["porosity"])
    geom=float(row["area_m2"])/float(row["distance_m"])
    kl=geom*phi**(4/3)*(1-sg)**(10/3)*1e-9*value(cell,"water_kg_m3_liquid")
    kg=geom*phi**(4/3)*sg**(10/3)*2.1e-5*gasbasis(cell)
    for sp in components:
        liquid=kl*(lc(lx,sp)-lc(cell,sp)) # constant free-solvent molality cancels, even for H2O
        gaseous=kg*(gc(gx,sp)-gc(cell,sp))
        expected[cell,sp]=liquid+gaseous
        max_diff=max(max_diff,abs(liquid+gaseous))
        if sp==oxygen:
            sum_o2+=gaseous
# All gas reference enthalpies are zero at 298.15 K, and no separate
# scalar aqueous enthalpy table is supplied. Energy exchange is zero.
assert max_diff>0 and sum_o2>0,(max_diff,sum_o2)
for key,row in res.items():
    cell,sp=key
    volume=float(grid[cell,water]["volume_m3"])
    source=float(row["transfer_per_m3"])
    measured=float(row["boundary_inward"])
    assert math.isclose(measured,expected[key],rel_tol=3e-7,abs_tol=1e-13),(key,measured,expected[key])
    assert math.isclose(float(row["residual"]),div[key]-volume*source-measured,
                        rel_tol=1e-9,abs_tol=1e-12),key
print("PASS: live gas-only and mixed diffusion zones, absent-gas closure, inward O2 and conservative component/energy assembly.")
print(f"  Inward gas-diffusive O2 component rate = {sum_o2:.9g} mol/s (zero Darcy exchange)")
PY
echo "Independent diffusion boundary audits: $PWD"
cd "$diffconflict"
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > diffusion_conflict.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q 'Multiphase boundary zone capture failed' diffusion_conflict.log || \
   grep -q 'MULTIPHASE LIVE ZONE BOUNDARIES COMPLETE' diffusion_conflict.log; then
    tail -n 60 diffusion_conflict.log
    echo "FAIL: conflicting diffusion boundary controls not rejected." >&2
    exit 1
fi
echo "PASS: simultaneous fixed composition and no-diffusion controls for the same phase rejected."
