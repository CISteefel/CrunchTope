#!/usr/bin/env bash
# Isolated debug build and comparison with the actual legacy supply routine.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
src="$repo/Source"
tests="$repo/Tests/Multiphase"
testdir=$(mktemp -d "$HOME/MultiphaseLaggedSupplyTest.XXXXXX")
echo "Isolated lagged supply test directory: $testdir"
cd "$testdir"
if ! pkg-config --exists PETSc; then
    echo 'ERROR: PETSc.pc not found; set PETSC_DIR, PETSC_ARCH and PKG_CONFIG_PATH.' >&2
    exit 1
fi
read -r -a cflags <<< "$(pkg-config --cflags PETSc)"
read -r -a libs <<< "$(pkg-config --static --libs PETSc)"
modules=(crunchtype params hydraulic_function
    CapillaryProperties GasMixtureEOS MultiphaseThermochemistry
    MultiphaseAqueousChemistry MultiphaseReactionKinetics
    FluidProperties PhaseEquilibrium MultiphaseFlux ThermalProperties
    MultiphaseDiffusion MultiphaseResidual EnergyBalance MultiphaseJacobian
    SolveMultiphase MultiphaseThermalJacobian MultiphaseCellChemistry
    MultiphaseCellReactions MultiphaseAqueousKinetics MulticomponentDiffusion
    MultiphaseBoundaryConditions AssembleMultiphase MultiphasePETSc
    MultiphaseGridSolver InitializeMultiphaseChemistry InitializeMultiphase
    MultiphaseTimeStepper DiffusionRateMax)
sources=()
objects=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
    objects+=("$module.o")
done
flags=(-cpp -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow -fopenmp)
gfortran "${flags[@]}" "${cflags[@]}" -c "${sources[@]}"
for test in TestMultiphaseLaggedSupply TestMultiphaseTimeStepper
do
    if [[ ! -f "$tests/$test.F90" ]]; then
        if [[ "$test" == TestMultiphaseTimeStepper ]]; then
            echo "SKIP: $test.F90 not available."
            continue
        fi
        exit 1
    fi
    gfortran "${flags[@]}" "${cflags[@]}" "${objects[@]}" "$tests/$test.F90" "${libs[@]}" -o "$test"
    OMP_DYNAMIC=FALSE CRUNCHFLOW_MP_THREADS=1 CRUNCHFLOW_MP_FACE_THREADS=1 "./$test"
done
echo "Test outputs: $testdir"
