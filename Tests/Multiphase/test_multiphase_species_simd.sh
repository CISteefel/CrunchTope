#!/usr/bin/env bash
# Standalone derivative comparison; no PETSc required.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
src="$repo/Source"
test="$repo/Tests/Multiphase/TestMultiphaseSpeciesSIMD.F90"
work=$(mktemp -d "$HOME/MultiphaseSpeciesSIMDTest.XXXXXX")
echo "Isolated species SIMD test directory: $work"
for build in debug optimized; do
    mkdir "$work/$build"
    cd "$work/$build"
    if [[ "$build" == debug ]]; then
        flags=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
    else
        flags=(-O3 -march=native "-fopt-info-vec-optimized=$work/species-simd.vec")
    fi
    echo "===== $build ====="
    gfortran -cpp -ffree-line-length-none -fopenmp "${flags[@]}" \
        "$src/crunchtype.F90" "$src/MultiphaseThermochemistry.F90" \
        "$src/MultiphaseAqueousChemistry.F90" "$test" -o TestMultiphaseSpeciesSIMD
    ./TestMultiphaseSpeciesSIMD
done
echo "Explicit SIMD loop line numbers:"
grep -n -A3 'OMP SIMD' "$src/MultiphaseThermochemistry.F90" "$src/MultiphaseAqueousChemistry.F90"
echo "Compiler vectorization report: $work/species-simd.vec"
grep -E 'Multiphase(Thermochemistry|AqueousChemistry).F90:' "$work/species-simd.vec" || true
