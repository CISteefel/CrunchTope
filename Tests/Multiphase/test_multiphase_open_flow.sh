#!/usr/bin/env bash
# Live two-phase advection tests. No modification of tracked exercise files.
# The chemistry fixture is the same simplified reader case previously validated
# by test_multiphase_live_transient.sh, NOT the complete ARD benchmark.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
exe=${CRUNCHTOPE_EXE:-"$repo/Source/CrunchTope"}
[[ -x "$exe" ]] || { echo "Build CrunchTope first: $exe" >&2; exit 1; }
exe=$(realpath "$exe")
work=$(mktemp -d "$HOME/MultiphaseOpenFlowTest.XXXXXX")
echo "Isolated open-flow test directory: $work"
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

# Pure advection for the component-transport comparison: the explicit
# property file above disables both molecular diffusion coefficients.
# This test is separate from the multicomponent diffusion validation.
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
subst(r"(?im)^Richards[ \t]+true[ \t]*$", "Richards false")
subst(r"(?im)^[ \t]*boundary_condition[ \t]+[^\n]*\n", "", 2)
subst(r"(?im)^[ \t]*read_richards_ic_file[ \t]+[^\n]*\n", "")
subst(r"(?im)^gravity[ \t]+[^\n]*$", "gravity 90.0 90.0 90.0 up")
# Explicitly turn off the legacy dispersivity value as well.
subst(r"(?im)^dispersivity[ \t]+[^\n]*$", "dispersivity 0.0 0.0")
s += """

MULTIPHASE_BOUNDARIES
default_boundary sealed
boundary zone 0-0 1-1 1-1
  liquid_flux 2.0e-7
  liquid_condition recharge
  gas_flux 5.0e-7
  gas_condition recharge
  liquid_no_diffusion true
  gas_no_diffusion true
  thermal_insulated true
end_zone
boundary zone 7-7 1-1 1-1
  liquid_flux -2.0e-7
  gas_flux -5.0e-7
  liquid_no_diffusion true
  gas_no_diffusion true
  thermal_insulated true
end_zone
END
"""
p.write_text(s)
# Fixed half-second steps; every accepted state is written, so the
# backward-Euler cumulative budget can be independently integrated.
Path("multiphase_run.nml").write_text("""
&multiphase_run
 end_sec=4.0,
 initial_dt_sec=0.5, minimum_dt_sec=0.5, maximum_dt_sec=0.5,
 output_interval_sec=0.5, residual_tolerance=1.0e-10,
 output_prefix='flow', write_checkpoints=.false.,
 model_id='live-open-flow-test-v1'
/
""")
PY
cp -a . ../levl1-counterflow
run_case() {
    local log=$1
    if ! timeout --kill-after=5s 180s "$exe" live_initialization.in < /dev/null > "$log" 2>&1; then
        tail -n 80 "$log" >&2
        echo "FAIL: open-flow simulation. Log: $PWD/$log" >&2
        exit 1
    fi
    if ! grep -q 'MULTIPHASE TRANSIENT SIMULATION COMPLETE' "$log" || \
       ! grep -q 'RUN SUCCESSFULLY COMPLETED' "$log"; then
        tail -n 80 "$log" >&2
        echo "FAIL: missing live completion marker. Log: $PWD/$log" >&2
        exit 1
    fi
}

# Independent verifier. Actual phase volume fluxes are not printed
# directly in the existing output. Reconstruct them from accepted-state
# pressures, mobilities, geometry and upwind phase component densities.
cat > "$work/validate_open_flow.py" <<'PY'
import csv
import math
from collections import defaultdict
from pathlib import Path
import sys

mode = sys.argv[1]
assert mode in {"coflow", "counterflow"}
def rows(path):
    with open(path, newline="") as f:
        return [{k: v.strip() for k, v in row.items()}
                for row in csv.DictReader(f, delimiter="\t")]
def keyed(path, *keys):
    rr = rows(path)
    dd = {tuple(row[k] for k in keys): row for row in rr}
    assert len(rr) == len(dd), f"Duplicate keys: {path}"
    return dd
def val(row, key):
    v = float(row[key])
    assert math.isfinite(v), (key, v, row)
    return v
def same(got, expected, label, rel=3.0e-7, abs_=1.0e-12):
    assert math.isclose(got, expected, rel_tol=rel, abs_tol=abs_), (label, got, expected)

cells = [str(i) for i in range(1, 7)]
faces = keyed("multiphase-open-faces.tsv", "face")
zones = keyed("multiphase-boundary-zones.tsv", "cell")
assert len(faces) == 5 and set(zones) == {("1",), ("6",)}
for row in faces.values():
    assert int(row["right"]) > 0 and int(row["reservoir"]) == 0
    assert abs(val(row, "gravity_m_s2")) < 1e-12
    dl, dr = val(row, "left_distance_m"), val(row, "right_distance_m")
    same(dl + dr, 0.05, "cell spacing")
    same(val(row, "transmissibility_m3"),
         9.112e-14 * val(row, "area_m2") / (dl + dr),
         "internal transmissibility", abs_=1e-23)
for row in zones.values():
    assert abs(val(row, "gravity_normal_m_s2")) < 1e-12
    same(val(row, "distance_m"), 0.025, "boundary half-cell")
    same(val(row, "normal_K_m2"), 9.112e-14, "normal permeability", abs_=1e-23)
    assert val(row, "liquid_diffusion_condition") == 0
    assert val(row, "gas_diffusion_condition") == 0
    assert val(row, "heat_W") == 0 and val(row, "wall_temperature_K") == 0

# Derive actual bulk volume from the existing live grid audit.
vol = {}
for row in rows("multiphase-grid-chemistry.tsv"):
    c = row["cell"]
    v = val(row, "volume_m3")
    if c in vol:
        same(v, vol[c], ("constant bulk volume", c))
    vol[c] = v
assert set(vol) == set(cells) and all(v > 0 for v in vol.values())
snapshots = {}
for path in Path(".").glob("flow-step-*-cells.tsv"):
    data = rows(path)
    assert len(data) == 6
    t = val(data[0], "time_s")
    assert t not in snapshots
    step = int(path.name.split("-")[2])
    snapshots[t] = (str(path).removesuffix("-cells.tsv"), step)
times = sorted(snapshots)
assert times == [i * 0.5 for i in range(9)], times
assert [snapshots[t][1] for t in times] == list(range(9)), "Expected one accepted step per output"

def read_snapshot(t):
    prefix, _ = snapshots[t]
    state = keyed(prefix + "-cells.tsv", "cell")
    comp = keyed(prefix + "-components.tsv", "cell", "name")
    assert set(state) == {(c,) for c in cells}
    names = [name for c, name in comp if c == "1"]
    assert len(comp) == len(cells) * len(names)
    assert "h2o" in {s.lower() for s in names}
    for row in state.values():
        assert int(row["has_gas"]) == 1
        sg, sw = val(row, "S_gas"), val(row, "S_liquid")
        assert 0 < sg < 1 and 0 < sw < 1
        same(sg + sw, 1.0, "saturation closure")
        pw, pg = val(row, "pressure_liquid_Pa"), val(row, "candidate_pressure_gas_Pa")
        assert pw > 0 and pg >= pw
        same(pg - pw, val(row, "capillary_pressure_Pa"), "capillary closure",
             rel=3e-9, abs_=1e-8)
        assert val(row, "temperature_K") > 0
    stored = {(c, name): val(row, "mobile_mol_cell") for (c, name), row in comp.items()}
    stored.update({(c, "energy"): vol[c] * val(state[c,], "energy_J_m3_bulk") for c in cells})
    return prefix, state, comp, names, stored

# Two independent phase-volume rates (m3/s), in the face orientation.
properties = {
    "liquid": ("pressure_liquid_Pa", "kr_liquid", "liquid_viscosity_Pa_s",
               "liquid_density_kg_m3", "liquid_mol_m3_liquid"),
    "gas": ("candidate_pressure_gas_Pa", "kr_gas", "candidate_gas_viscosity_Pa_s",
            "candidate_gas_density_kg_m3", "candidate_gas_mol_m3_gas"),
}
initial_prefix, initial, initial_comp, names, old = read_snapshot(0.0)
# Both phase feeds use the same independently initialized recharge
# chemistry at the same capillary material, T and saturation.
quantities = names + ["energy"]
assert "energy" not in names
cumulative = {s: [0., 0., 0.] for s in quantities}
gross = {s: [0., 0., 0.] for s in quantities}
max_rate = {"liquid": 0., "gas": 0.}
min_signed_rate = {"liquid": math.inf, "gas": math.inf}
max_signed_rate = {"liquid": -math.inf, "gas": -math.inf}
opposed_face_states = 0
max_boundary_out = {"liquid": 0., "gas": 0.}
max_local_defect = 0.
max_budget_defect = 0.
for tprev, t in zip(times, times[1:]):
    dt = t - tprev
    prefix, state, comp, current_names, stored = read_snapshot(t)
    assert current_names == names
    fr = keyed(prefix + "-faces.tsv", "face", "name")
    src = keyed(prefix + "-sources.tsv", "cell", "name")
    bud = keyed(prefix + "-balance.tsv", "name")
    assert len(fr) == len(faces) * len(quantities)
    assert len(src) == len(cells) * len(quantities)
    div = defaultdict(float)
    for (fid,), geom in faces.items():
        l, r = geom["left"], geom["right"]
        trans = val(geom, "transmissibility_m3")
        left, right = state[l,], state[r,]
        q = {}
        donor = {}
        for phase, keys in properties.items():
            p, kr, mu, rho, _ = keys
            drive = val(left, p) - val(right, p) + val(geom, "gravity_m_s2") * (
                val(geom, "left_distance_m") * val(left, rho) +
                val(geom, "right_distance_m") * val(right, rho))
            donor[phase] = l if drive >= 0 else r
            u = state[donor[phase],]
            assert val(u, mu) > 0
            q[phase] = trans * val(u, kr) / val(u, mu) * drive
            max_rate[phase] = max(max_rate[phase], abs(q[phase]))
            min_signed_rate[phase] = min(min_signed_rate[phase], q[phase])
            max_signed_rate[phase] = max(max_signed_rate[phase], q[phase])
        if q["liquid"] * q["gas"] < 0 and min(abs(q["liquid"]), abs(q["gas"])) > 1e-11:
            opposed_face_states += 1
        for name in quantities:
            row = fr[fid, name]
            assert row["left"] == l and row["right"] == r
            observed = val(row, "rate_left_to_right")
            if name != "energy":
                expected = sum(q[phase] * val(comp[donor[phase], name], keys[-1])
                               for phase, keys in properties.items())
                same(observed, expected, (mode, t, "internal Darcy", fid, name), abs_=2e-11)
            div[l, name] += observed
            div[r, name] -= observed

    # Boundary fluxes are INWARD; a pressure outflow-only boundary uses
    # the owner mobility and closes when its pressure drive reverses.
    for c in cells:
        predicted = {name: 0. for name in names}
        if (c,) in zones:
            z = zones[c,]
            for phase, keys in properties.items():
                p, kr, mu, rho, density = keys
                q = val(z, phase + "_m3_s")
                pb = val(z, phase + "_pressure_Pa")
                if pb > 0:
                    assert val(z, phase + "_outflow_only") == 1
                    owner = state[c,]
                    drive = val(owner, p) - pb + val(z, "gravity_normal_m_s2") * (
                        val(z, "distance_m") * val(owner, rho))
                    q = -(val(z, "area_m2") * val(z, "normal_K_m2") /
                          val(z, "distance_m") * val(owner, kr) / val(owner, mu) *
                          max(drive, 0.0))
                if q < 0:
                    max_boundary_out[phase] = max(max_boundary_out[phase], -q)
                assert (q > 0) == (c == "1" if phase == "liquid" or mode == "coflow" else c == "6"), (
                    "unexpected inlet direction", mode, t, c, phase, q)
                donor = initial_comp if q > 0 else comp
                for name in names:
                    predicted[name] += q * val(donor[c, name], density)
            for name in names:
                same(val(src[c, name], "phase_boundary_into_cell"), predicted[name],
                     (mode, t, "boundary component rate", c, name), abs_=2e-11)
        else:
            assert all(val(src[c, name], "phase_boundary_into_cell") == 0.0 for name in quantities)

    # Compute backward-Euler storage change independently from snapshots.
    # Sum the accepted-state integrated boundary/source terms, not the
    # initial diagnostic residual or an interpolated flux.
    for c in cells:
        for name in quantities:
            row = src[c, name]
            reaction = vol[c] * val(row, "reaction_per_m3_bulk")
            external = val(row, "external_into_cell")
            boundary = val(row, "phase_boundary_into_cell")
            terms = [reaction, external, boundary]
            for j, q in enumerate(terms):
                cumulative[name][j] += dt * q
                gross[name][j] += dt * abs(q)
            delta = stored[c, name] - old[c, name]
            expected = dt * (sum(terms) - div[c, name])
            scale = max(abs(stored[c, name]), abs(old[c, name]),
                        dt * (sum(map(abs, terms)) + abs(div[c, name])), 1e-30)
            defect = abs(delta - expected) / scale
            max_local_defect = max(defect, max_local_defect)
            assert defect < 1e-5, ("local finite-volume balance", mode, t, c, name, defect)
    for name in quantities:
        row = bud[name,]
        for j, key in enumerate(("reaction", "external", "phase_boundary")):
            expected = cumulative[name][j]
            observed = val(row, key)
            # Signed contributions may almost completely cancel.
            assert abs(observed - expected) <= 1e-11 * max(gross[name][j], abs(expected), 1e-20), (
                "integrated ledger", mode, t, name, key, observed, expected)
        same(val(row, "current"), sum(stored[c, name] for c in cells),
             (mode, t, "global present storage", name), rel=1e-10, abs_=1e-12)
        assert val(row, "reservoir") == 0.0, "unexpected reservoir exchange"
        defect = val(row, "relative_defect")
        max_budget_defect = max(defect, max_budget_defect)
        assert defect < 1e-5, ("global mass/energy conservation", mode, t, name, defect)
    old = stored

assert min(max_rate.values()) > 1e-11, ("no measurable internal phase advection", max_rate)
assert min(max_boundary_out.values()) > 1e-11, ("missing effective phase outflow", max_boundary_out)
print(f"PASS: {mode}, 8 accepted steps with both phases mobile.")
print(f"  Maximum independently computed internal |Q_liquid|: {max_rate['liquid']:.6g} m3/s")
print(f"  Maximum independently computed internal |Q_gas|:    {max_rate['gas']:.6g} m3/s")
print(f"  Signed liquid flow range: {min_signed_rate['liquid']:.6g} to {max_signed_rate['liquid']:.6g} m3/s")
print(f"  Signed gas flow range:    {min_signed_rate['gas']:.6g} to {max_signed_rate['gas']:.6g} m3/s")
print(f"  Opposite-direction internal face/time samples: {opposed_face_states}")
print(f"  Maximum liquid/gas export: {max_boundary_out['liquid']:.6g}, {max_boundary_out['gas']:.6g} m3/s")
print(f"  Maximum local relative defect: {max_local_defect:.3e}")
print(f"  Maximum global relative defect: {max_budget_defect:.3e}")
print("PASS: independent Darcy rates, upwind component fluxes, boundary transfers and cumulative mass/energy conservation.")
PY

echo "Running simultaneous liquid/gas co-flow with prescribed rates ..."
run_case coflow.log
python3 "$work/validate_open_flow.py" coflow

# Select pressure outlets relative to the independently initialized bubble
# state (not an assumed atmospheric gas pressure or Richards head).
python3 - <<'PY'
from pathlib import Path
import csv, re
with open("flow-step-0-cells.tsv", newline="") as f:
    state = {int(r["cell"]): r for r in csv.DictReader(f, delimiter="\t")}
pg_out = float(state[1]["candidate_pressure_gas_Pa"]) - 20.0
pw_out = float(state[6]["pressure_liquid_Pa"]) - 20.0
assert min(pg_out, pw_out) > 0
p = Path("../levl1-counterflow/live_initialization.in")
s = p.read_text()
s, n = re.subn(r"(?ims)^MULTIPHASE_BOUNDARIES[ \t]*\n.*?^END[ \t]*$", f"""MULTIPHASE_BOUNDARIES
default_boundary sealed
boundary zone 0-0 1-1 1-1
  liquid_flux 2.0e-7
  liquid_condition recharge
  gas_pressure {pg_out:.16g}
  gas_outflow true
  liquid_no_diffusion true
  gas_no_diffusion true
  thermal_insulated true
end_zone
boundary zone 7-7 1-1 1-1
  liquid_pressure {pw_out:.16g}
  liquid_outflow true
  gas_flux 5.0e-7
  gas_condition recharge
  liquid_no_diffusion true
  gas_no_diffusion true
  thermal_insulated true
end_zone
END""", s, count=1)
assert n == 1
p.write_text(s)
print(f"Counterflow outlets: Pw={pw_out:.8g} Pa (right), Pg={pg_out:.8g} Pa (left)")
PY
cd ../levl1-counterflow
echo "Running counter-current liquid/gas flow with independent pressure outlets ..."
run_case counterflow.log
python3 "$work/validate_open_flow.py" counterflow
echo "PASS: both live open-flow configurations."
echo "Open-flow logs, input decks and accepted-state budgets: $work"
