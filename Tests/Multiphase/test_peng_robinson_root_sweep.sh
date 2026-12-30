#!/usr/bin/env bash
# Independent reference regression plus old-versus-new EOS root sweep.
# Compile COPIES, not files in Source with potentially stale .mod files.
set -euo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "${1:-"$base/../.."}" && pwd)
src="$repo/Source"
fc=${FC:-gfortran}
command -v "$fc" >/dev/null || { echo "Fortran compiler not found: $fc" >&2; exit 1; }
work=$(mktemp -d "$HOME/MultiphasePRRootSweep.XXXXXX")
echo "Isolated PR root sweep directory: $work"
for mode in debug optimized; do
    mkdir "$work/$mode"
    cp "$src/crunchtype.F90" "$src/GasMixtureEOS.F90" "$work/$mode/"
    cp "$base/TestGasMixturePengRobinson.F90" "$base/TestPengRobinsonRootSweep.F90" "$work/$mode/"
    (
        cd "$work/$mode"
        # Compile a same-source comparison module with ONLY the new
        # shortcut call bypassed. Original root and all EOS arithmetic
        # are otherwise unchanged.
        python3 - <<'PY'
from pathlib import Path
s = Path("GasMixtureEOS.F90").read_text()
a = s.index("    CALL PRVaporRootNewton(A,B,lo,U,fastOK)")
b = s.index("    ierr=GasEOSIllConditioned", a)
assert "IF (fastOK) THEN" in s[a:b]
s = s[:a] + s[b:]
assert s.count("MODULE GasMixtureEOS") == 2
s = s.replace("MODULE GasMixtureEOS", "MODULE GasMixtureEOSBisection")
Path("GasMixtureEOSBisection.F90").write_text(s)
PY
        flags=(-cpp -ffree-line-length-none)
        if [[ "$mode" == debug ]]; then
            flags+=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
        else
            flags+=(-O3 -march=native)
        fi
        echo "===== $mode ====="
        "$fc" "${flags[@]}" -c crunchtype.F90 GasMixtureEOS.F90 GasMixtureEOSBisection.F90
        "$fc" "${flags[@]}" crunchtype.o GasMixtureEOS.o TestGasMixturePengRobinson.F90 -o TestGasMixturePengRobinson
        ./TestGasMixturePengRobinson | tee reference.log
        "$fc" "${flags[@]}" crunchtype.o GasMixtureEOS.o GasMixtureEOSBisection.o \
            TestPengRobinsonRootSweep.F90 -o TestPengRobinsonRootSweep
        ./TestPengRobinsonRootSweep | tee sweep.log
    )
done
echo "Results: $work"
