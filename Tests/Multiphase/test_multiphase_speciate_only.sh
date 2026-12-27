#!/usr/bin/env bash
# Run the actual executable on an isolated copy of a known multiphase case.
set -euo pipefail
if [[ $# != 1 || ! -f "$1" ]]; then
    echo "Usage: $0 /path/to/prepared-multiphase-input.in" >&2
    exit 2
fi

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
exe=$(realpath "${CRUNCHTOPE_EXE:-$repo/Source/CrunchTope}")
[[ -x "$exe" ]] || { echo "Build $exe first." >&2; exit 2; }

input=$(realpath "$1")
input_name=$(basename "$input")
case_dir=$(dirname "$input")
work=$(mktemp -d "$HOME/MultiphaseSpeciateOnlyTest.XXXXXX")
echo "Isolated speciation-only directory: $work"
cp -a "$case_dir/." "$work/"
cd "$work"

# Remove previous audits only from the isolated working copy.
rm -f -- multiphase-*.tsv PestControl.ant speciate_only.log
python3 - "$input_name" <<'PYTHON'
import re
import sys
from pathlib import Path

p = Path(sys.argv[1])
s = p.read_text()
if not re.search(r"(?im)^[ \t]*multiphase_flow[ \t]+true\b", s):
    raise SystemExit("Expected multiphase_flow true")
s, n = re.subn(r"(?im)^([ \t]*speciate_only[ \t]+)(?:true|false)\b",
               r"\g<1>true", s)
if n != 1:
    raise SystemExit("Expected exactly one speciate_only setting")
# Do not write through a symlink in the copied case.
p.unlink()
p.write_text(s)
PYTHON
printf '%s\n' "$input_name" > PestControl.ant

status=0
timeout --kill-after=5s 180s "$exe" "$input_name" < /dev/null > speciate_only.log 2>&1 || status=$?
if [[ $status != 0 ]] ||
   ! grep -q 'MULTIPHASE CHEMICAL INITIALIZATION COMPLETE' speciate_only.log ||
   ! grep -q 'MULTIPHASE SPECIATION ONLY COMPLETE' speciate_only.log ||
   grep -Eq 'MULTIPHASE (SPATIAL CHEMISTRY MAPPING|HYDRAULIC MATERIAL MAPPING|INITIAL PHASE STATE|FINITE-VOLUME GRID|INITIAL FINITE-VOLUME ASSEMBLY|LIVE REACTION MAPPING|OPEN REACTIVE ASSEMBLY|TRANSIENT SIMULATION)' speciate_only.log ||
   [[ ! -s multiphase-conditions.tsv || ! -s multiphase-initial-chemistry.tsv || ! -s multiphase-initial-gases.tsv ]]; then
    tail -n 60 speciate_only.log
    echo "FAIL: speciation-only contract (exit $status); log: $work/speciate_only.log" >&2
    exit 1
fi

echo "PASS: multiphase speciation-only exits successfully before grid, kinetic or transient initialization."
echo "Log: $work/speciate_only.log"
