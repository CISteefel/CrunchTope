#!/usr/bin/env bash
# Isolated debug regression, no PETSc required.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
src="$repo/Source"
tests="$repo/Tests/Multiphase"
testdir=$(mktemp -d "$HOME/MultiphaseComponentwiseDampingTest.XXXXXX")
echo "Isolated Newton damping test directory: $testdir"
cd "$testdir"
modules=(crunchtype GasMixtureEOS FluidProperties MultiphaseFlux MultiphaseDiffusion
    MultiphaseResidual MultiphaseJacobian SolveMultiphase)
sources=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
done
gfortran -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
    "${sources[@]}" "$tests/TestMultiphaseComponentwiseDamping.F90" -o test_componentwise_damping
./test_componentwise_damping
