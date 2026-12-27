#!/usr/bin/env bash
# Live production-executable regression for an active real mineral reaction.
# Uses the same short, simplified chemistry fixture as the successful live
# open-flow exercise, NOT a full ARD benchmark. All changes are isolated.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
exe=${CRUNCHTOPE_EXE:-"$repo/Source/CrunchTope"}
[[ -x "$exe" ]] || { echo "Build CrunchTope first: $exe" >&2; exit 1; }
exe=$(realpath "$exe")
work=$(mktemp -d "$HOME/MultiphaseLiveReactionTest.XXXXXX")
echo "Isolated live mineral reaction directory: $work"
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
# Homogeneous 6-cell domain: both phases mobile throughout initially.
s, n = re.subn(r"(?ims)^INITIAL_CONDITIONS[ \t]*\n.*?^END[ \t]*$",
               "INITIAL_CONDITIONS\nrecharge 1-6 1-1 1-1\nEND", s, count=1)
assert n == 1, "INITIAL_CONDITIONS block missing"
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

# Activate the existing pyrite law in the oxygen-rich recharge state.
# Increase its bulk reactive area only in this scratch fixture so water
# consumption is measurable over ten seconds. Keep the original database,
# stoichiometry and rate constant; this is NOT calibrated kinetics.
python3 - <<'PY'
from pathlib import Path
import re
p = Path("live_initialization.in")
s = p.read_text()
def subst(pattern, replacement, expected=1):
    global s
    s, n = re.subn(pattern, replacement, s)
    assert n == expected, (pattern, n)
subst(r"(?im)^multiphase_reaction_test true[ \t]*$",
      "multiphase_transient true\nmultiphase_run_file multiphase_run.nml")
subst(r"(?im)^multiphase_assembly_test true[ \t]*\n", "")
subst(r"(?im)^xzones[ \t]+[^\n]*$", "xzones 6 0.05")
subst(r"(?im)^Richards[ \t]+true[ \t]*$", "Richards false")
subst(r"(?im)^[ \t]*boundary_condition[ \t]+[^\n]*\n", "", 2)
subst(r"(?im)^[ \t]*read_richards_ic_file[ \t]+[^\n]*\n", "")
subst(r"(?im)^gravity[ \t]+[^\n]*$", "gravity 90.0 90.0 90.0 up")
subst(r"(?im)^dispersivity[ \t]+[^\n]*$", "dispersivity 0.0 0.0")
# The recharge condition assigned to every cell originally had zero
# area; use 1000 m2/m3 bulk to make a short-time regression measurable.
subst(r"(?im)^Pyrite[ \t]+0\.002[ \t]+0\.00[ \t]*$", "Pyrite 0.002 1000.0")
s += """

MULTIPHASE_BOUNDARIES
default_boundary sealed
END
"""
p.write_text(s)
Path("multiphase_run.nml").write_text("""
&multiphase_run
 end_sec=10.0,
 initial_dt_sec=1.0, minimum_dt_sec=1.0, maximum_dt_sec=1.0,
 output_interval_sec=1.0, residual_tolerance=1.0e-10,
 output_prefix='reaction', write_checkpoints=.false.,
 model_id='live-active-pyrite-v1'
/
""")
PY
if ! timeout --kill-after=5s 180s "$exe" live_initialization.in < /dev/null > live_reactions.log 2>&1; then
    tail -n 80 live_reactions.log >&2
    echo "FAIL: live reaction solver; log: $PWD/live_reactions.log" >&2
    exit 1
fi
grep -q 'MULTIPHASE TRANSIENT SIMULATION COMPLETE' live_reactions.log
grep -q 'RUN SUCCESSFULLY COMPLETED' live_reactions.log

# Independently reconstruct the mineral-to-fluid transfer from the
# accepted change in mineral moles and the actual captured database
# stoichiometry. Do not assume a particular thermodynamic database row.
python3 - <<'PY'
from pathlib import Path
import csv
import math
from collections import defaultdict

def rows(p):
    with open(p, newline="") as f:
        return [{k: v.strip() for k, v in r.items()}
                for r in csv.DictReader(f, delimiter="\t")]
def table(p, *key):
    r = rows(p)
    d = {tuple(x[k] for k in key): x for x in r}
    assert len(r) == len(d), p
    return d
def v(r, k):
    x = float(r[k])
    assert math.isfinite(x), (k, x)
    return x

cells = [str(i) for i in range(1, 7)]
vol = {r["cell"]: v(r, "volume_m3") for r in rows("multiphase-grid-chemistry.tsv")}
assert set(vol) == set(cells)
nu = {}
for r in rows("multiphase-reactive-stoich.tsv"):
    assert r["path"] == "1"
    nu[r["component"]] = v(r, "coefficient")
water = next(s for s in nu if s.lower() == "h2o")
assert nu[water] < 0, ("Expected H2O consuming dissolution stoichiometry", nu[water])
paths = table("multiphase-reactive-paths.tsv", "cell", "path")
for c in cells:
    p=paths[c,"1"]
    assert p["mineral"].lower() == "pyrite"
    assert math.isclose(v(p, "base_area_m2_m3"), 1000., rel_tol=1e-8)
    assert v(p, "rate_mol_m3_s") < 0, ("Expected pyrite dissolution", c, p)

snapshots = {}
for p in Path(".").glob("reaction-step-*-cells.tsv"):
    rr = rows(p)
    t = v(rr[0], "time_s")
    assert t not in snapshots
    snapshots[t] = str(p).removesuffix("-cells.tsv")
times = sorted(snapshots)
assert times == [float(i) for i in range(11)], times
assert [int(snapshots[t].split("-")[-1]) for t in times] == list(range(11))

def state(t):
    p = snapshots[t]
    minerals = table(p+"-minerals.tsv","cell","name")
    moles = {}
    for (c, name), r in minerals.items():
        assert name.lower() == "pyrite"
        assert v(r, "volume_fraction") >= 0
        moles[c] = v(r, "mol_cell")
    assert set(moles) == set(cells)
    comp = table(p+"-components.tsv","cell","name")
    inventory = {(c,s): v(comp[c,s],"mobile_mol_cell") for c in cells for s in nu}
    fields = table(p+"-cells.tsv","cell")
    for c in cells:
        r = fields[c,]
        assert v(r,"pressure_liquid_Pa") > 0 and v(r,"temperature_K") > 0
        assert 0 <= v(r,"S_gas") < 1
        assert math.isclose(v(r,"S_gas")+v(r,"S_liquid"),1.,rel_tol=1e-10)
        assert math.isclose(v(r,"porosity"),0.5,rel_tol=1e-10), "porosity feedback must remain lagged"
    return p, moles, inventory, fields

_, initialMineral, initialMobile, initialFields = state(0.)
old = initialMineral.copy()
max_extent_discrepancy = 0.
max_global_defect = 0.
cumulative = defaultdict(float)
for tprev,t in zip(times,times[1:]):
    dt = t-tprev
    prefix,mineral,mobile,fields = state(t)
    src = table(prefix+"-sources.tsv","cell","name")
    budget = table(prefix+"-balance.tsv","name")
    for c in cells:
        delta = mineral[c]-old[c]
        assert delta < 0, ("expected active mineral dissolution", t,c,delta)
        for s,coeff in nu.items():
            row=src[c,s]
            actual=dt*vol[c]*v(row,"reaction_per_m3_bulk")
            expected=-coeff*delta
            err=abs(actual-expected)
            max_extent_discrepancy=max(err,max_extent_discrepancy)
            assert err <= 1e-7*abs(expected)+1e-10, (
                "accepted mineral-to-mobile component transfer", t,c,s,actual,expected)
            cumulative[s]+=actual
            assert v(row,"external_into_cell")==0.0 and v(row,"phase_boundary_into_cell")==0.0
        energy=src[c,"energy"]
        assert v(energy,"reaction_per_m3_bulk")==0.0, "legacy reaction-heat data are not yet mapped"
        assert v(energy,"external_into_cell")==0.0 and v(energy,"phase_boundary_into_cell")==0.0
    old=mineral
    for s in nu:
        row=budget[s,]
        assert math.isclose(v(row,"reaction"),cumulative[s],rel_tol=1e-8,abs_tol=1e-10)
        assert all(v(row,key)==0.0 for key in ("external","phase_boundary","reservoir"))
        assert math.isclose(v(row,"current"),sum(mobile[c,s] for c in cells),rel_tol=1e-10,abs_tol=1e-10)
    for row in budget.values():
        defect=v(row,"relative_defect")
        max_global_defect=max(max_global_defect, defect)
        assert defect<1e-6, ("global conservation",t,row["name"],defect)
    energy=budget["energy",]
    assert all(v(energy,key)==0.0 for key in ("reaction","external","phase_boundary","reservoir"))

extent=sum(initialMineral[c]-mineral[c] for c in cells)
assert extent>1e-6
water_loss=sum(initialMobile[c,water]-mobile[c,water] for c in cells)
expected_loss=-nu[water]*extent
assert water_loss>0 and expected_loss>0
# Check relative to the small actual consumed water quantity (not the
# far larger total water inventory). This catches lost H2O coupling.
assert abs(water_loss-expected_loss)<=0.02*expected_loss+1e-8, (
    "H2O mobile balance",water_loss,expected_loss)
for s in nu:
    expected=nu[s]*extent
    measured=sum(mobile[c,s]-initialMobile[c,s] for c in cells)
    # Component transfer can be negative or positive depending on basis.
    assert abs(measured-expected)<=0.02*abs(expected)+1e-7, (
        "total solid/mobile component conservation", s,measured,expected)
print("PASS: active pyrite dissolution in the live CrunchFlow input pathway.")
print(f"  Pyrite consumed: {extent:.8e} mol")
print(f"  H2O consumed: {water_loss:.8e} mol")
print(f"  Expected H2O consumption from mineral stoichiometry: {expected_loss:.8e} mol")
print(f"  Maximum per-step mineral-transfer discrepancy: {max_extent_discrepancy:.3e} mol")
print(f"  Maximum cumulative relative conservation defect: {max_global_defect:.3e}")
print(f"  Initial/final liquid pressure: {v(initialFields['1',],'pressure_liquid_Pa'):.8g} / {v(fields['1',],'pressure_liquid_Pa'):.8g} Pa")
print(f"  Initial/final gas saturation: {v(initialFields['1',],'S_gas'):.8g} / {v(fields['1',],'S_gas'):.8g}")
print("PASS: complete mineral/mobile component balance including H2O; closed boundary and lagged porosity.")
PY
echo "Live reaction outputs and log: $PWD"
