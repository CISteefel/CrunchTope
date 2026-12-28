#!/usr/bin/env bash
# Isolated debug regression, no PETSc required.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
src="$repo/Source"
tests="$repo/Tests/Multiphase"
testdir=$(mktemp -d "$HOME/MultiphaseNewtonGuardTest.XXXXXX")
echo "Isolated Newton safeguard test directory: $testdir"
cd "$testdir"
modules=(crunchtype GasMixtureEOS FluidProperties MultiphaseFlux MultiphaseDiffusion
    MultiphaseResidual MultiphaseJacobian SolveMultiphase)
sources=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
done
gfortran -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
    "${sources[@]}" "$tests/TestMultiphaseNewtonStagnation.F90" -o test_newton_stagnation
./test_newton_stagnation
