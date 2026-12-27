#!/usr/bin/env bash
# Isolated debug build of the residual-only and existing assembly regressions.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
src="$repo/Source"
tests="$repo/Tests/Multiphase"
testdir=$(mktemp -d "$HOME/MultiphaseResidualOnlyTest.XXXXXX")
echo "Isolated residual-only test directory: $testdir"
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
    MultiphaseGridSolver)
sources=()
objects=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
    objects+=("$module.o")
done
flags=(-cpp -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow -fopenmp)
gfortran "${flags[@]}" "${cflags[@]}" -c "${sources[@]}"
for test in TestMultiphaseResidualOnly TestAssembleMultiphase TestAssembleMulticomponent
do
    if [[ ! -f "$tests/$test.F90" ]]; then
        if [[ "$test" == TestMultiphaseResidualOnly ]]; then
            echo "ERROR: missing new regression $tests/$test.F90" >&2
            exit 1
        fi
        echo "SKIP: $test.F90 not in Tests/Multiphase; run it separately if available."
        continue
    fi
    gfortran "${flags[@]}" "${cflags[@]}" "${objects[@]}" "$tests/$test.F90" "${libs[@]}" -o "$test"
    OMP_DYNAMIC=FALSE OMP_THREAD_LIMIT=2 CRUNCHFLOW_MP_THREADS=2 CRUNCHFLOW_MP_FACE_THREADS=2 "./$test"
done
gfortran "${flags[@]}" "${cflags[@]}" "${objects[@]}" "$tests/TestMultiphasePCReuse.F90" "${libs[@]}" -o TestMultiphasePCReuse
PETSC_OPTIONS="" ./TestMultiphasePCReuse
PETSC_OPTIONS="-multiphase_ksp_max_it 1" ./TestMultiphasePCReuse fallback
echo "Test outputs: $testdir"
