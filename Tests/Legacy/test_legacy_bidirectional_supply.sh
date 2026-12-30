#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/LegacyBidirectionalSupply.XXXXXX")
echo "Isolated test directory: $work"
cd "$work"
compiler="${FC:-gfortran}"
for mode in debug optimized; do
    echo "===== $mode ====="
    mkdir "$mode"
    cd "$mode"
    if [[ "$mode" == debug ]]; then
        flags=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
    else
        flags=(-O3)
    fi
    "$compiler" -ffree-line-length-none "${flags[@]}" \
        "$root/Source/crunchtype.F90" "$root/Source/params.F90" \
        "$root/Source/concentration.F90" "$root/Source/RunTime.F90" \
        "$root/Tests/Legacy/TestLegacyBidirectionalSupply.F90" \
        -o TestLegacyBidirectionalSupply
    ./TestLegacyBidirectionalSupply
    cd ..
done
echo "Results: $work"
