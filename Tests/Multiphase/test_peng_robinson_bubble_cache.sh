#!/usr/bin/env bash
# Independent phase reference and analytical derivative checks with local
# sources, avoiding stale module interfaces in the production Source tree.
set -euo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "${1:-"$base/../.."}" && pwd)
src="$repo/Source"
fc=${FC:-gfortran}
command -v "$fc" >/dev/null || { echo "Fortran compiler not found: $fc" >&2; exit 1; }
work=$(mktemp -d "$HOME/MultiphasePRBubbleCacheTest.XXXXXX")
echo "Isolated test directory: $work"
for mode in debug optimized; do
    mkdir "$work/$mode"
    for f in crunchtype GasMixtureEOS MultiphaseThermochemistry PhaseEquilibrium; do
        cp "$src/$f.F90" "$work/$mode/"
    done
    cp "$base/TestPengRobinsonPhaseEquilibrium.F90" "$work/$mode/"
    (
        cd "$work/$mode"
        flags=(-cpp -ffree-line-length-none)
        if [[ "$mode" == debug ]]; then
            flags+=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
        else
            flags+=(-O3 -march=native)
        fi
        echo "===== $mode ====="
        "$fc" "${flags[@]}" crunchtype.F90 GasMixtureEOS.F90 MultiphaseThermochemistry.F90 \
            PhaseEquilibrium.F90 TestPengRobinsonPhaseEquilibrium.F90 -o TestPengRobinsonPhaseEquilibrium
        ./TestPengRobinsonPhaseEquilibrium | tee test.log
    )
done
echo "Results: $work"
