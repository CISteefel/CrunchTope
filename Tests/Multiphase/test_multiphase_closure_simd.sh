#!/usr/bin/env bash
# Standalone debug and optimized SIMD regression; no PETSc required.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
src="$repo/Source"
test="$repo/Tests/Multiphase/TestMultiphaseClosureSIMD.F90"
work=$(mktemp -d "$HOME/MultiphaseClosureSIMDTest.XXXXXX")
echo "Isolated closure SIMD test directory: $work"
modules=(crunchtype params hydraulic_function CapillaryProperties GasMixtureEOS
    MultiphaseThermochemistry MultiphaseAqueousChemistry MultiphaseReactionKinetics
    FluidProperties PhaseEquilibrium MultiphaseFlux ThermalProperties
    MultiphaseDiffusion MultiphaseResidual EnergyBalance MultiphaseJacobian
    SolveMultiphase MultiphaseThermalJacobian MultiphaseCellChemistry)
sources=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
done
common=(-cpp -ffree-line-length-none -fopenmp)
for build in debug optimized; do
    mkdir "$work/$build"
    cd "$work/$build"
    if [[ "$build" == debug ]]; then
        flags=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
    else
        flags=(-O3 -march=native "-fopt-info-vec-optimized=$work/closure-simd.vec")
    fi
    echo "===== $build ====="
    gfortran "${common[@]}" "${flags[@]}" "${sources[@]}" "$test" -o TestMultiphaseClosureSIMD
    ./TestMultiphaseClosureSIMD
done
echo "Vectorization report (look for the SIMD reduction loop lines):"
grep -n -A3 'OMP SIMD REDUCTION' "$src/MultiphaseCellChemistry.F90"
grep 'MultiphaseCellChemistry.F90:' "$work/closure-simd.vec" || true
echo "Full report: $work/closure-simd.vec"
