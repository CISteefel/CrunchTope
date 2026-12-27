#!/usr/bin/env bash
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
src="$repo/Source"
tests="$repo/Tests/Multiphase"
if [[ -n ${PETSC_DIR:-} && -n ${PETSC_ARCH:-} ]]; then
    export PKG_CONFIG_PATH="$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
fi
if ! pkg-config --exists PETSc; then
    echo "PETSc pkg-config not found; set PETSC_DIR and PETSC_ARCH for your GNU build." >&2
    exit 1
fi
read -r -a cflags <<< "$(pkg-config --cflags PETSc)"
read -r -a libs <<< "$(pkg-config --static --libs PETSc)"
work=$(mktemp -d "$HOME/MultiphaseAdaptiveScalingTest.XXXXXX")
echo "Isolated test directory: $work"
cd "$work"
modules=(
  crunchtype params hydraulic_function CapillaryProperties GasMixtureEOS
  PhaseEquilibrium FluidProperties ThermalProperties MultiphaseFlux MultiphaseDiffusion
  MultiphaseResidual MultiphaseJacobian SolveMultiphase EnergyBalance MultiphaseThermalJacobian
  MultiphaseThermochemistry MultiphaseAqueousChemistry MultiphaseCellChemistry
  InitializeMultiphaseChemistry MulticomponentDiffusion MultiphaseBoundaryConditions
  MultiphaseReactionKinetics MultiphaseCellReactions MultiphaseAqueousKinetics AssembleMultiphase
  InitializeMultiphase MultiphasePETSc MultiphaseGridSolver MultiphaseTimeStepper
)
objects=()
for module in "${modules[@]}"; do
    gfortran -cpp -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
        "${cflags[@]}" -c "$src/$module.F90"
    objects+=("$module.o")
done
gfortran -cpp -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
    "${cflags[@]}" "$tests/TestMultiphaseAdaptiveScaling.F90" "${objects[@]}" "${libs[@]}" -o test_adaptive_scaling
./test_adaptive_scaling
# Existing complete sparse assembly and timestep tests remain useful if
# they are installed in the worktree.
for test in TestAssembleMultiphase TestMultiphaseTimeStepper; do
    if [[ -f "$tests/$test.F90" ]]; then
        gfortran -cpp -O0 -g -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
            "${cflags[@]}" "$tests/$test.F90" "${objects[@]}" "${libs[@]}" -o "$test"
        "./$test"
    fi
done
