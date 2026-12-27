#!/usr/bin/env bash
# Debug-compile the manufactured output/restart test outside Source.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
src="$repo/Source"
tests="$repo/Tests/Multiphase"
if [[ -n ${PETSC_DIR:-} && -n ${PETSC_ARCH:-} ]]; then
    export PKG_CONFIG_PATH="$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
fi
if ! pkg-config --exists PETSc; then
    echo "PETSc pkg-config not found; set PETSC_DIR and PETSC_ARCH for the GNU build." >&2
    exit 1
fi
read -r -a cflags <<< "$(pkg-config --cflags PETSc)"
read -r -a libs <<< "$(pkg-config --static --libs PETSc)"
work=$(mktemp -d "$HOME/MultiphaseRestartTest.XXXXXX")
echo "Isolated restart test directory: $work"
cd "$work"
modules=(
  crunchtype params hydraulic_function CapillaryProperties GasMixtureEOS
  PhaseEquilibrium FluidProperties ThermalProperties MultiphaseFlux MultiphaseDiffusion
  MultiphaseResidual MultiphaseJacobian SolveMultiphase EnergyBalance MultiphaseThermalJacobian
  MultiphaseThermochemistry MultiphaseAqueousChemistry MultiphaseCellChemistry
  InitializeMultiphaseChemistry MulticomponentDiffusion MultiphaseBoundaryConditions
  MultiphaseReactionKinetics MultiphaseCellReactions MultiphaseAqueousKinetics AssembleMultiphase
  InitializeMultiphase MultiphasePETSc MultiphaseGridSolver MultiphaseTimeStepper
  MultiphaseDriver MultiphaseOutput MultiphaseRestart
)
sources=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
done
gfortran -cpp -O0 -g -ffree-line-length-none -fcheck=all \
    -ffpe-trap=invalid,zero,overflow "${cflags[@]}" "${sources[@]}" \
    "$tests/TestMultiphaseOutputRestart.F90" "${libs[@]}" -o test_multiphase_restart
./test_multiphase_restart
gfortran -cpp -O0 -g -ffree-line-length-none -fcheck=all \
    -ffpe-trap=invalid,zero,overflow "${cflags[@]}" "${sources[@]}" \
    "$tests/TestMultiphaseTimeStepper.F90" "${libs[@]}" -o test_multiphase_timestep
./test_multiphase_timestep
echo "Restart test outputs and checkpoints: $work"
