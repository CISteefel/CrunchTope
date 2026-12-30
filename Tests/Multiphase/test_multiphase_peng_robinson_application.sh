#!/usr/bin/env bash
# Compile against YOUR checked-out production modules; no PETSc required.
set -euo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo=${1:-"$(cd "$base/../.." && pwd)"}
src="$repo/Source"
fc=${FC:-gfortran}
command -v "$fc" >/dev/null || { echo "Fortran compiler unavailable: $fc" >&2; exit 1; }
modules=(crunchtype params hydraulic_function CapillaryProperties GasMixtureEOS
 MultiphaseThermochemistry MultiphaseAqueousChemistry FluidProperties PhaseEquilibrium
 MultiphaseFlux ThermalProperties MultiphaseDiffusion MultiphaseResidual EnergyBalance
 MultiphaseJacobian SolveMultiphase MultiphaseThermalJacobian MultiphaseCellChemistry InitializeMultiphaseChemistry
 InitializeMultiphaseMaterials MulticomponentDiffusion MultiphaseBoundaryConditions MultiphaseLegacyInput MultiphaseReaderCapture)
files=()
for m in "${modules[@]}"; do
 [[ -f "$src/$m.F90" ]] || { echo "Missing source: $src/$m.F90" >&2; exit 1; }
 files+=("$(realpath "$src/$m.F90")")
done
work=$(mktemp -d "$HOME/MultiphasePRApplicationTest.XXXXXX")
echo "Isolated test directory: $work"
for mode in debug optimized; do
 mkdir "$work/$mode"
 cd "$work/$mode"
 flags=(-cpp -ffree-line-length-none -fopenmp)
 if [[ "$mode" == debug ]]; then
  flags+=(-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow)
 else
  flags+=(-O3 -march=native)
 fi
 echo "===== $mode ====="
 "$fc" "${flags[@]}" "${files[@]}" "$base/TestMultiphasePengRobinsonApplication.F90" -o TestMultiphasePengRobinsonApplication
 ./TestMultiphasePengRobinsonApplication | tee test.log
done
echo "Results: $work"
