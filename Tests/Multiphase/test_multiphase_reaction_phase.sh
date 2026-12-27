#!/usr/bin/env bash
# Debug-compile the manufactured coupled reaction/phase-appearance case
# without changing production object/module files.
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
work=$(mktemp -d "$HOME/MultiphaseReactionPhaseTest.XXXXXX")
echo "Isolated reaction/phase test directory: $work"
cd "$work"
modules=(
  crunchtype params hydraulic_function CapillaryProperties GasMixtureEOS
  PhaseEquilibrium FluidProperties ThermalProperties MultiphaseFlux MultiphaseDiffusion
  MultiphaseResidual MultiphaseJacobian SolveMultiphase EnergyBalance MultiphaseThermalJacobian
  MultiphaseThermochemistry MultiphaseAqueousChemistry MultiphaseCellChemistry
  InitializeMultiphaseChemistry MulticomponentDiffusion MultiphaseBoundaryConditions
  MultiphaseReactionKinetics MultiphaseCellReactions MultiphaseAqueousKinetics AssembleMultiphase
  InitializeMultiphase MultiphasePETSc MultiphaseGridSolver MultiphaseTimeStepper MultiphaseDriver
)
sources=()
for module in "${modules[@]}"; do
    sources+=("$src/$module.F90")
done
gfortran -cpp -O0 -g -ffree-line-length-none -fcheck=all \
    -ffpe-trap=invalid,zero,overflow "${cflags[@]}" "${sources[@]}" \
    "$tests/TestReactionDrivenGasAppearance.F90" "${libs[@]}" -o test_reaction_phase
./test_reaction_phase | tee reaction_phase.log
echo "Reaction/phase test log: $work/reaction_phase.log"
