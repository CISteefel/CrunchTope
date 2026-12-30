#!/usr/bin/env bash
# Isolated standalone numerical regression. No PETSc or full rebuild.
set -euo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo=${1:-"$(cd "$base/../.." && pwd)"}
src="$repo/Source"
fc=${FC:-gfortran}
command -v "$fc" >/dev/null || { echo "Fortran compiler not found: $fc" >&2; exit 1; }
for f in crunchtype GasMixtureEOS MultiphaseThermochemistry PhaseEquilibrium; do
    [[ -f "$src/$f.F90" ]] || { echo "Missing $src/$f.F90" >&2; exit 1; }
done
work=$(mktemp -d "$HOME/MultiphasePRPhaseEquilibriumTest.XXXXXX")
echo "Isolated Peng-Robinson phase equilibrium test directory: $work"
for mode in debug optimized; do
    mkdir "$work/$mode"
    (
        cd "$work/$mode"
        flags=(-cpp -ffree-line-length-none)
        if [[ "$mode" == debug ]]; then
            flags+=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
        else
            flags+=(-O3 -march=native)
        fi
        echo "===== $mode ====="
        "$fc" "${flags[@]}" "$src/crunchtype.F90" "$src/GasMixtureEOS.F90" \
            "$src/MultiphaseThermochemistry.F90" "$src/PhaseEquilibrium.F90" \
            "$base/TestPengRobinsonPhaseEquilibrium.F90" -o TestPengRobinsonPhaseEquilibrium
        ./TestPengRobinsonPhaseEquilibrium | tee test.log
    )
done
echo "Results: $work"
