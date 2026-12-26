#!/usr/bin/env bash
# Exercise the real legacy input reader, not a synthetic Fortran fixture.
# An intentional nonzero exit marks the not-yet-enabled solver dispatch.
set -euo pipefail

repo=$(git rev-parse --show-toplevel)
exe="$repo/Source/CrunchTope"
[[ -x "$exe" ]] || { echo "Build $exe first." >&2; exit 1; }
work=$(mktemp -d "$HOME/MultiphaseReaderTest.XXXXXX")
echo "Isolated test directory: $work"
git -C "$repo" archive HEAD Exercises/ARD-BenchmarkRuns | tar -x -C "$work"
cd "$work/Exercises/ARD-BenchmarkRuns/levl1"

python3 - <<'PY'
from pathlib import Path
import re
p = Path("ard_benchmark_level1-crunchflow.in")
s = p.read_text()
s, n = re.subn(r"(?im)^\s*FLOW[ \t]*$", "FLOW\nmultiphase_flow true", s, count=1)
assert n == 1, "FLOW block missing"
# Use an existing condition and change only one activity specification.
m = re.search(r"(?ims)^Condition[ \t]+([^\s]+)[^\n]*\n(.*?)^END[ \t]*$", s)
assert m, "No CONDITION block"
condition, block = m[1], m[2]
assert re.search(r"(?im)^pH\s+[-+0-9.]", block), "First condition has no numeric pH"
assert re.search(r"(?im)^O2\(aq\)\s+O2\(g\)\s+\S+", block), "First condition has no O2 gas constraint"
block, n = re.subn(r"(?im)^K\+[ \t]+[^\n]*$", "K+ 8.7e-3 activity 1.0e-4", block, count=1)
assert n == 1, "K+ not found in first condition"
# Require original molality, not the unitsflag after normalization.
block, n = re.subn(r"(?im)^units[ \t]+[^\n]*$", "units mol/kg", block, count=1)
if not n:
    block = "units mol/kg\n" + block
s = s[:m.start(2)] + block + s[m.end(2):]
Path("reader_capture.in").write_text(s)
Path("PestControl.ant").write_text("reader_capture.in\n")
PY

set +e
timeout 120s "$exe" reader_capture.in < /dev/null > reader_capture.log 2>&1
status=$?
set -e
if [[ $status == 0 || $status == 124 ]] || ! grep -q "MULTIPHASE READER CAPTURE COMPLETE" reader_capture.log; then
    tail -n 50 reader_capture.log
    echo "FAIL: Did not reach the intentional reader-capture stop." >&2
    exit 1
fi

python3 - <<'PY'
from pathlib import Path
import csv, re, math
s = Path("reader_capture.in").read_text()
m = re.search(r"(?ims)^Condition[ \t]+([^\s]+)[^\n]*\n(.*?)^END[ \t]*$", s)
condition, block = m[1], m[2]
with open("multiphase-conditions.tsv", newline="") as f:
    rows = {(r["condition"].strip(), r["component"].strip()): r for r in csv.DictReader(f, delimiter="\t")}
def close(x, y):
    return math.isclose(float(x), float(y), rel_tol=2e-7, abs_tol=1e-30)
k = rows[condition, "K+"]
assert int(k["constraint_kind"]) == 7 and close(k["target"], 8.7e-3) and close(k["guess"], 1e-4), k
h = next(r for (c, species), r in rows.items() if c == condition and species.lower() == "h+")
ph = float(re.search(r"(?im)^pH\s+(\S+)", block)[1])
assert int(h["constraint_kind"]) == 7 and close(h["target"], 10**(-ph)), h
o = rows[condition, "O2(aq)"]
gas_target = float(re.search(r"(?im)^O2\(aq\)\s+O2\(g\)\s+(\S+)", block)[1].replace("D","E").replace("d","e"))
assert int(o["constraint_kind"]) == 4 and o["constraint_phase"].strip().lower() == "o2(g)" and close(o["target"], gas_target), o
print("PASS: actual CrunchFlow reader preserves independent activity target/guess, pH and gas fugacity.")
print(f"  K+: target={float(k['target']):.6g}, guess={float(k['guess']):.6g}")
print(f"  H+: activity={float(h['target']):.6g}")
print(f"  O2(g): fugacity/1 bar={float(o['target']):.6g}")
PY
echo "Audit: $PWD/multiphase-conditions.tsv"
echo "Log:   $PWD/reader_capture.log"
