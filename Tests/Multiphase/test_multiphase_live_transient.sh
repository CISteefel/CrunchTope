#!/usr/bin/env bash
# Run a short, genuinely advancing live problem through the production executable.
# The reader fixture is based on ARD chemistry; this is not the ARD benchmark.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
exe=${CRUNCHTOPE_EXE:-"$repo/Source/CrunchTope"}
[[ -x "$exe" ]] || { echo "Build $exe first." >&2; exit 1; }
exe=$(realpath "$exe")
work=$(mktemp -d "$HOME/MultiphaseLiveTransientTest.XXXXXX")
echo "Isolated live transient directory: $work"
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

# Use only the stable gas-bearing recharge state. Pyrite remains in the
# database and model, but the recharge mineral surface area is zero.
# No gravity and no advective or diffusive exterior mass transfer:
# impose a nonzero inward heat flux, giving a measurable change in T.
python3 - <<'PY'
from pathlib import Path
import re
p = Path("live_initialization.in")
s = p.read_text()
def subst(pattern, replacement, expected=1):
    global s
    s, count = re.subn(pattern, replacement, s)
    assert count == expected, (pattern, count)
subst(r"(?im)^multiphase_reaction_test true[ \t]*$",
      "multiphase_transient true\nmultiphase_run_file multiphase_run.nml")
subst(r"(?im)^multiphase_assembly_test true[ \t]*\n", "")
subst(r"(?im)^xzones[ \t]+[^\n]*$", "xzones 6 0.05")
subst(r"(?ims)^INITIAL_CONDITIONS[ \t]*\n.*?^END[ \t]*$",
      "INITIAL_CONDITIONS\nrecharge 1-6 1-1 1-1\nEND")
subst(r"(?im)^Richards[ \t]+true[ \t]*$", "Richards false")
subst(r"(?im)^[ \t]*boundary_condition[ \t]+[^\n]*\n", "", 2)
subst(r"(?im)^[ \t]*read_richards_ic_file[ \t]+[^\n]*\n", "")
subst(r"(?im)^gravity[ \t]+[^\n]*$", "gravity 90.0 90.0 90.0 up")
s += """

MULTIPHASE_BOUNDARIES
default_boundary sealed
boundary zone 0-0 1-1 1-1
  liquid_no_flow true
  liquid_no_diffusion true
  gas_no_flow true
  gas_no_diffusion true
  heat_flux 100.0
end_zone
END
"""
p.write_text(s)
Path("multiphase_run.nml").write_text("""
&multiphase_run
 end_sec=2.0,
 initial_dt_sec=1.0, minimum_dt_sec=1.0e-8, maximum_dt_sec=1.0,
 output_interval_sec=1.0, residual_tolerance=1.0e-10,
 output_prefix='live', write_checkpoints=.true.,
 model_id='live-transient-reader-smoke-v1'
/
""")
PY

# Keep clean copies for the negative control and the resumed run.
cp -a . ../levl1-no-run-file
cp -a . ../levl1-resume
run() {
    local log=$1
    if ! timeout --kill-after=5s 180s "$exe" live_initialization.in < /dev/null > "$log" 2>&1; then
        tail -n 60 "$log" >&2
        echo "FAIL: live transient; log: $PWD/$log" >&2
        exit 1
    fi
    grep -q 'MULTIPHASE TRANSIENT SIMULATION COMPLETE' "$log"
    grep -q 'RUN SUCCESSFULLY COMPLETED' "$log"
}
run live_transient.log

python3 - <<'PY'
from pathlib import Path
import csv, math
def table(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))
files = list(Path(".").glob("live-step-*-cells.tsv"))
assert len(files) == 3, files
snap = {float(table(f)[0]["time_s"]): f for f in files}
assert set(snap) == {0., 1., 2.}, snap
initial, final = table(snap[0.]), table(snap[2.])
assert len(initial) == len(final) == 6
assert all(float(r["S_gas"]) > 0 for r in final), final
assert all(abs(float(r["S_gas"])+float(r["S_liquid"])-1) < 1e-10 for r in final)
assert all(math.isfinite(float(r["pressure_liquid_Pa"])) and float(r["pressure_liquid_Pa"]) > 0 for r in final)
delta = float(final[0]["temperature_K"]) - float(initial[0]["temperature_K"])
assert delta > 1e-6, ("expected nonzero temperature rise", delta)
balance = table(str(snap[2.]).replace("-cells.tsv", "-balance.tsv"))
assert balance and all(math.isfinite(float(r["relative_defect"])) for r in balance)
max_defect = max(float(r["relative_defect"]) for r in balance)
assert max_defect < 1e-5, ("relative balance defect", max_defect)
checkpoint = Path(str(snap[1.]).replace("-cells.tsv", ".restart")).resolve()
assert checkpoint.is_file()
resume = Path("../levl1-resume/multiphase_run.nml")
s = resume.read_text().replace("output_prefix='live'", "output_prefix='resumed'")
s = s.replace("model_id=", f"restart_file='{checkpoint}',\n model_id=")
resume.write_text(s)
print(f"PASS: live full transient, 6 cells, final time 2 s, delta T={delta:.8g} K, max relative defect={max_defect:.4g}")
PY

cd ../levl1-resume
run live_resume.log
python3 - <<'PY'
from pathlib import Path
import csv, math
def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))
def final(prefix, root=Path(".")):
    for p in root.glob(prefix+"-step-*-cells.tsv"):
        table=rows(p)
        if float(table[0]["time_s"])==2.:
            return table,p
    raise AssertionError("final output not found")
a,pa=final("live",Path("../levl1"))
b,pb=final("resumed")
assert len(a)==len(b)==6
for ra,rb in zip(a,b):
    for key in ("temperature_K","S_gas","pressure_liquid_Pa","ionic_strength_mol_kg_water","water_activity"):
        assert math.isclose(float(ra[key]),float(rb[key]),rel_tol=1e-8,abs_tol=1e-10), (ra["cell"],key,ra[key],rb[key])
for ra,rb in zip(rows(str(pa).replace("-cells.tsv","-balance.tsv")),
                 rows(str(pb).replace("-cells.tsv","-balance.tsv"))):
    assert ra["name"]==rb["name"]
    assert math.isclose(float(ra["current"]),float(rb["current"]),rel_tol=1e-8,abs_tol=1e-10)
    assert float(rb["relative_defect"])<1e-5
print("PASS: live checkpoint continuation, final state and cumulative conservation.")
PY

# Omitted run controls must not be silently read from legacy RUNTIME.
cd ../levl1-no-run-file
rm multiphase_run.nml
set +e
timeout --kill-after=5s 120s "$exe" live_initialization.in < /dev/null > missing_run.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 || $status == 137 ]] || \
   ! grep -q 'cannot read multiphase run namelist' missing_run.log || \
   grep -q 'RUN SUCCESSFULLY COMPLETED' missing_run.log; then
    tail -n 60 missing_run.log >&2
    echo "FAIL: missing explicit run file" >&2
    exit 1
fi
echo "PASS: missing run-control file rejected; no legacy fallback."
echo "Live transient logs, state, budgets and checkpoints: $work"
