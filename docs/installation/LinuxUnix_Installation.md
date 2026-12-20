# Installing PETSc and CrunchFlow on Linux and UNIX (macOS)

These instructions describe how to build CrunchFlow from the `petsc-upgrade` branch with **PETSc v3.26.2** on native Linux (for example, Ubuntu), Ubuntu under Windows Subsystem for Linux (WSL), and macOS.

> **Version and platform compatibility:** Use the `petsc-upgrade` branch of CrunchFlow with PETSc v3.26.2. The branch includes changes to the Fortran interfaces required by newer PETSc releases. All four Linux configurations in this guide have been built and have completed the Lichtner–Copper reactive-transport benchmark successfully on Ubuntu 26.04 under WSL. Native Linux and macOS users should verify the installation on their own systems; the full regression suite has not yet been validated against this PETSc version.
>
> **Native Windows (Visual Studio/Intel Fortran):** Continue to use the `master` branch and its Windows installation instructions until the native Windows PETSc build and CrunchFlow interface changes have been tested. Ubuntu under WSL is a Linux build and can use the `petsc-upgrade` branch.

CrunchFlow uses PETSc to solve the linear systems arising from reactive-transport calculations. The configurations below build PETSc and CrunchFlow for serial execution, without requiring an external MPI installation.

## 1. Choose a compiler and PETSc configuration

For most new users, **GNU compilers with PETSc's downloaded BLAS and LAPACK libraries** are the recommended starting point. No Intel software is required. Intel oneAPI Math Kernel Library (MKL) is an optional alternative on supported Linux systems.

Choose **one** of the following configurations. It is not necessary to build all of them.

| Configuration | Platform | Fortran compiler | BLAS/LAPACK | `PETSC_ARCH` |
| --- | --- | --- | --- | --- |
| GNU, without MKL (recommended default) | Linux / WSL | gfortran | Downloaded Fortran BLAS/LAPACK | `nompi-gnu-opt` |
| GNU, with MKL | Linux / WSL, x86-64 | gfortran | Intel MKL, sequential | `nompi-mkl-gnu-host` |
| Intel oneAPI, with MKL | Linux / WSL, x86-64 | ifx | Intel MKL, sequential | `nompi-mkl-oneapi-host` |
| Intel oneAPI, without MKL | Linux / WSL, x86-64 | ifx | Downloaded Fortran BLAS/LAPACK | `nompi-oneapi-opt` |
| macOS | Intel Mac or Apple Silicon | gfortran | Downloaded Fortran BLAS/LAPACK | `nompi-mac-gnu-opt` |

The GNU and Intel compiler families can both provide good performance. In the Lichtner–Copper benchmark used to test the PETSc v3.26.2 migration, GNU Fortran with downloaded BLAS/LAPACK was the fastest of the four Linux builds tested. The benefit of MKL depends on the problem and hardware; it is not required to run CrunchFlow.

## 2. Install the development tools

### GNU compilers on Ubuntu (native Linux or WSL)

On Windows, open your installed Ubuntu distribution under WSL (from the Start menu or Windows Terminal). Run the Linux commands below **inside Ubuntu**, not in Windows PowerShell. The same commands apply on a native Ubuntu machine.

Install the required development tools:

```bash
sudo apt update
sudo apt install build-essential gfortran git python3
```

Install these tools even on a new Ubuntu system; GCC, gfortran and the development libraries are not necessarily included in the default installation.

Verify that the tools are available:

```bash
gcc --version
g++ --version
gfortran --version
python3 --version
make --version
```

Other Linux distributions provide equivalent packages through their own package managers. An external MPI installation is not needed with the configurations in this guide.

### GNU Fortran on macOS

Install Apple's command-line development tools, if they are not already installed:

```bash
xcode-select --install
```

Install [Homebrew](https://brew.sh/) if necessary, then install GNU Fortran and Python:

```bash
brew install gcc python
```

Check the available compilers:

```bash
clang --version
clang++ --version
gfortran --version
python3 --version
```

Homebrew's GCC package includes GNU Fortran. On macOS, the unversioned system `gcc` and `g++` commands may actually invoke Apple Clang. The macOS configuration below explicitly uses Clang for C/C++ and gfortran for Fortran. If you prefer an entirely GNU toolchain, specify the matching versioned Homebrew compiler names (for example, `gcc-15`, `g++-15` and `gfortran-15`, if installed).

Current Intel oneAPI compilers are not the recommended toolchain for macOS. Use the GNU Fortran configuration below on either Intel Macs or Apple Silicon Macs.

### Intel oneAPI on Linux (optional)

Complete this step **only if you intend to use MKL or the Intel compilers**.

Install Intel oneAPI using the [Intel oneAPI installation guide for Linux](https://www.intel.com/content/www/us/en/docs/oneapi-toolkit/installation-guide-linux/latest/overview.html). For MKL with GNU Fortran, you need the MKL development libraries but do not need the Intel Fortran compiler. For an Intel compiler build, install the C/C++ and Fortran compilers as well.

For a standard system-wide installation under `/opt/intel/oneapi`, run the downloaded offline installer with administrative permissions. For example, on a terminal without a graphical desktop, the oneAPI 2026.2 installer can be run interactively:

```bash
sudo sh ./intel-oneapi-toolkit-2026.2.0.667_offline.sh -a --cli
```

Substitute the actual downloaded installer filename. Confirm the installation location during setup. Running the installer without `sudo` normally installs oneAPI under `$HOME/intel/oneapi` instead.

After installation, initialize the environment in your terminal:

```bash
source /opt/intel/oneapi/setvars.sh
```

If this script has already been sourced in the current terminal (for example, by `~/.bashrc`), it does not need to be run again. Use the corresponding setup script for a custom oneAPI installation.

For MKL users, verify that the libraries are available:

```bash
echo "$MKLROOT"
ls "$MKLROOT"/lib/libmkl*.so
```

The examples below assume that the MKL shared libraries are in `$MKLROOT/lib`. Some older installations instead place them in `$MKLROOT/lib/intel64`. If necessary, adjust the library paths in the configuration commands.

For MKL builds, verify the header directory as well:

```bash
ls "$MKLROOT/include/mkl.h"
```

The oneAPI setup script normally establishes the include and library search paths. If an MKL header is not found during compilation but exists under `$MKLROOT/include`, add that directory to the current shell's compiler include search path:

```bash
export CPATH="$MKLROOT/include${CPATH:+:$CPATH}"
```

This is a header-search-path adjustment and is only needed if the installed MKL headers cannot otherwise be found.

For Intel compiler users, also verify:

```bash
icx --version
icpx --version
ifx --version
```

## 3. Download PETSc v3.26.2

PETSc can be installed in the user's home directory or another directory where the user has write access. No administrator privileges are required to configure or build PETSc.

Use the tested PETSc release **v3.26.2**. Install it in a version-specific directory so it can coexist with any older PETSc installation.

```bash
cd "$HOME"
git clone --branch v3.26.2 --depth 1 https://gitlab.com/petsc/petsc.git petsc-3.26.2
export PETSC_DIR="$HOME/petsc-3.26.2"
cd "$PETSC_DIR"
```

If you already have a source tree for this version, skip the clone and set `PETSC_DIR` to its actual location. Do not configure a new PETSc release on top of an older source tree.

Use the standard Python 3 interpreter to configure PETSc. The configurations below do not require the older PETSc-specific Python compatibility patches or MKL Sparse BLAS workarounds. Start with an unmodified PETSc v3.26.2 source tree.

Choose one of the configurations in Sections 4 and 5. Each configuration has its own `PETSC_ARCH`, so several builds can coexist in the same PETSc source tree.

## 4. Configure PETSc with GNU compilers

Select the configuration appropriate for your system. Run each configuration command from `$PETSC_DIR`.

### A. GNU compilers without MKL (recommended default on Ubuntu)

This is the simplest installation for general Ubuntu or WSL users. PETSc downloads and builds its own Fortran BLAS/LAPACK libraries.

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-gnu-opt \
  --with-cc=gcc \
  --with-cxx=g++ \
  --with-fc=gfortran \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --download-fblaslapack=1 \
  COPTFLAGS="-O3 -march=native" \
  CXXOPTFLAGS="-O3 -march=native" \
  FOPTFLAGS="-O3 -march=native"
```

After configuration:

```bash
export PETSC_ARCH=nompi-gnu-opt
```

Proceed to [Build and verify PETSc](#6-build-and-verify-petsc).

### B. GNU compilers with Intel MKL (optional on Ubuntu)

This configuration uses GNU compilers and Intel's optimized BLAS/LAPACK implementation. It does **not** require the Intel Fortran compiler.

Initialize the Intel oneAPI environment as described in Section 2 before configuring PETSc.

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-mkl-gnu-host \
  --with-cc=gcc \
  --with-cxx=g++ \
  --with-fc=gfortran \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --with-blaslapack-lib="[$MKLROOT/lib/libmkl_gf_lp64.so,$MKLROOT/lib/libmkl_sequential.so,$MKLROOT/lib/libmkl_core.so,-lpthread,-lm,-ldl]" \
  COPTFLAGS="-O3 -march=native" \
  CXXOPTFLAGS="-O3 -march=native" \
  FOPTFLAGS="-O3 -march=native"
```

After configuration:

```bash
export PETSC_ARCH=nompi-mkl-gnu-host
```

The `libmkl_gf_lp64.so` library is the GNU Fortran interface to MKL. The LP64 interface uses conventional 32-bit BLAS/LAPACK integer arguments. Sequential MKL is selected explicitly to avoid the overhead of multithreaded BLAS operations in typical serial CrunchFlow simulations.

Proceed to [Build and verify PETSc](#6-build-and-verify-petsc).

### C. macOS (Clang and GNU Fortran, without MKL)

Use this configuration on macOS after installing the development tools. The same example applies to both Apple Silicon and Intel Macs, without requesting any processor-specific compiler flags.

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-mac-gnu-opt \
  --with-cc=clang \
  --with-cxx=clang++ \
  --with-fc=gfortran \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --download-fblaslapack=1 \
  COPTFLAGS="-O3" \
  CXXOPTFLAGS="-O3" \
  FOPTFLAGS="-O3"
```

After configuration:

```bash
export PETSC_ARCH=nompi-mac-gnu-opt
```

If your Homebrew installation provides only a versioned Fortran compiler name, substitute that name for `gfortran` in the configure command and in the CrunchFlow Makefile.

Proceed to [Build and verify PETSc](#6-build-and-verify-petsc).

## 5. Configure PETSc with Intel oneAPI compilers (Linux / WSL only)

These configurations are optional alternatives to GNU Fortran. Ensure the Intel oneAPI environment has been initialized before running either command.

PETSc 3.24 and later require Intel Fortran to use a C-compatible representation of logical values. Include `-fpscomp logicals` in the Fortran flags for both PETSc and CrunchFlow. This is important because PETSc's Fortran `PetscBool` now uses a one-byte interoperable logical type. See the [PETSc 3.24 Fortran interface changes](https://petsc.org/release/changes/324/).

### A. Intel oneAPI compilers with MKL

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-mkl-oneapi-host \
  --with-cc=icx \
  --with-cxx=icpx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --with-blaslapack-lib="[$MKLROOT/lib/libmkl_intel_lp64.so,$MKLROOT/lib/libmkl_sequential.so,$MKLROOT/lib/libmkl_core.so,-lpthread,-lm,-ldl]" \
  COPTFLAGS="-O3 -xHost" \
  CXXOPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost -fpscomp logicals"
```

After configuration:

```bash
export PETSC_ARCH=nompi-mkl-oneapi-host
```

This build uses the Intel Fortran MKL interface rather than the GNU Fortran interface, together with the same sequential MKL threading layer.

Proceed to [Build and verify PETSc](#6-build-and-verify-petsc).

### B. Intel oneAPI compilers without MKL

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-oneapi-opt \
  --with-cc=icx \
  --with-cxx=icpx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --download-fblaslapack=1 \
  COPTFLAGS="-O3 -xHost" \
  CXXOPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost -fpscomp logicals"
```

After configuration:

```bash
export PETSC_ARCH=nompi-oneapi-opt
```

### Understanding the configuration options

| Option | Purpose |
| --- | --- |
| `--with-mpi=0` | Serial PETSc using its internal MPI compatibility layer; no external MPI installation required. |
| `--with-debugging=0` | Optimized PETSc build for production calculations. |
| `--with-shared-libraries=0` | Build the static PETSc library (`libpetsc.a`). |
| `--download-fblaslapack=1` | Download and build the Fortran BLAS/LAPACK implementation. |
| `--with-blaslapack-lib=...` | Use explicitly selected external BLAS/LAPACK libraries, such as MKL. |
| `--with-scalar-type=real`, `--with-precision=double`, `--with-64-bit-indices=0` | Use real, double-precision scalars and conventional 32-bit PETSc indices. |
| `--with-clean=1` | Reconfigure and rebuild the selected PETSc architecture when replacing an existing build (optional). |
| `COPTFLAGS`, `CXXOPTFLAGS`, `FOPTFLAGS` | Specify optimization options for C, C++ and Fortran respectively. |
| `-O3` | Enable high-level compiler optimization. |
| `-march=native` | Optimize GNU-generated code for the current processor. |
| `-xHost` | Optimize Intel-generated code for the current processor. |
| `-fpscomp logicals` | Use the logical representation required by the PETSc Fortran interface when compiling with Intel Fortran. |
| `PETSC_ARCH` | Name of the subdirectory containing an individual PETSc build. |

The examples explicitly select PETSc's usual real, double-precision scalar type and 32-bit indices, which match the conventional CrunchFlow build. Do not change these options unless you are deliberately developing a different interface to PETSc.

The Linux examples use processor-specific optimization suitable for a build intended to run on the same machine. For binaries intended for distribution to other processors, omit `-march=native` or `-xHost`.

The MKL configurations build PETSc as a static library but link to shared MKL libraries. The resulting CrunchFlow executable therefore still requires the MKL runtime libraries.

### Optional PETSc debugging build

For developers investigating possible PETSc or CrunchFlow interface errors, create a separate PETSc configuration using the same compiler and BLAS/LAPACK options as the production build, but change:

- `--with-debugging=0` to `--with-debugging=1`.
- The architecture name to a distinct name, such as `nompi-gnu-dbg` or `nompi-oneapi-dbg`.
- The explicit optimization flags to `-O0` (or omit optimization flags and use PETSc's debugging defaults). Retain `-fpscomp logicals` for Intel Fortran.

Use the resulting debug architecture for the CrunchFlow debugging build. Never overwrite the existing optimized PETSc architecture with a debugging configuration unless that is intentional.

## 6. Build and verify PETSc

After a successful configuration, PETSc prints the commands to build the libraries. Use the `PETSC_ARCH` corresponding to the configuration you selected.

From the PETSc directory:

```bash
cd "$PETSC_DIR"

echo "$PETSC_DIR"
echo "$PETSC_ARCH"

make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" all
```

Wait for this command to finish successfully. If it fails, resolve the compilation error and repeat `make all` before proceeding. Running `make check` does not build a missing PETSc library.

Once the compilation succeeds, run:

```bash
make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" check
```

A successful check should report that PETSc's test examples ran correctly, including a C/C++ example and a Fortran example when Fortran support is enabled. For example, the check may report:

```text
C/C++ example src/snes/tutorials/ex19 run successfully with 1 MPI process
Fortran example src/snes/tutorials/ex5f run successfully with 1 MPI process
```

The reference to one MPI process is normal even when PETSc was configured without an external MPI installation.

Verify that the expected PETSc library exists:

```bash
ls -lh "$PETSC_DIR/$PETSC_ARCH/lib/libpetsc.a"
```

If configuration or compilation fails, inspect the error messages and the logs under the selected architecture, especially `$PETSC_DIR/$PETSC_ARCH/lib/petsc/conf/configure.log` and `make.log` in that directory, if present. A useful way to locate the underlying compiler or linker error (rather than the final make summary) is:

```bash
grep -inE 'error:|undefined reference|cannot find|no such file|killed' \
  "$PETSC_DIR/$PETSC_ARCH/lib/petsc/conf/make.log" | head -40
```

### Save the environment variables

Once you have selected the PETSc installation that you normally use, add the following lines to your shell startup file (`~/.bashrc` on Ubuntu with Bash, or `~/.zshrc` on macOS with Zsh).

For example, the default GNU configuration on Ubuntu:

```bash
export PETSC_DIR="$HOME/petsc-3.26.2"
export PETSC_ARCH=nompi-gnu-opt
```

For GNU Fortran with MKL:

```bash
source /opt/intel/oneapi/setvars.sh
export PETSC_DIR="$HOME/petsc-3.26.2"
export PETSC_ARCH=nompi-mkl-gnu-host
```

For Intel oneAPI with MKL:

```bash
source /opt/intel/oneapi/setvars.sh
export PETSC_DIR="$HOME/petsc-3.26.2"
export PETSC_ARCH=nompi-mkl-oneapi-host
```

Set only one default value of `PETSC_ARCH`. Add the oneAPI setup command only once, and only for configurations that require oneAPI. For macOS, select `nompi-mac-gnu-opt`.

Several PETSc builds can coexist under a single `PETSC_DIR`. To switch to another build of this release, change `PETSC_ARCH` in the current terminal and rebuild CrunchFlow with the matching compiler family. If switching PETSc versions, change both `PETSC_DIR` and `PETSC_ARCH` and use the corresponding CrunchFlow branch.

## 7. Build CrunchFlow

### Download CrunchFlow from GitHub

Clone the `petsc-upgrade` branch of the CrunchFlow repository, rather than the default `master` branch. The separate directory name allows the new version to coexist with an existing CrunchFlow installation.

```bash
cd "$HOME"
git clone --branch petsc-upgrade https://github.com/CISteefel/CrunchTope.git CrunchTope-petsc-upgrade
cd "$HOME/CrunchTope-petsc-upgrade/Source"
git branch --show-current
```

The last command should report `petsc-upgrade`. If you have already cloned this branch, use that checkout instead. To update an existing checkout of the branch, commit or otherwise save any local changes first, then use `git pull --ff-only`.

The source directory contains the Makefiles for GNU Fortran and Intel oneAPI. Choose the Makefile corresponding to the Fortran compiler used for PETSc.

Before building, verify the environment:

```bash
echo "$PETSC_DIR"
echo "$PETSC_ARCH"
ls -lh "$PETSC_DIR/$PETSC_ARCH/lib/libpetsc.a"
```

### GNU Fortran build

Use this Makefile for either GNU PETSc configuration on Ubuntu or the GNU Fortran configuration on macOS:

```bash
cp Makefile_gfortran Makefile
make
```

On macOS, check that the Makefile uses the name of your installed Fortran compiler and does not contain Linux-specific compiler flags or library paths. For any platform, check that it uses the selected PETSc architecture and its generated library configuration.

### Intel oneAPI build

For the Intel PETSc configuration on Linux, first initialize the oneAPI environment if necessary, then select the Intel Makefile:

```bash
cp Makefile_oneAPI Makefile
```

Verify that the Fortran compiler flags used to build CrunchFlow include `-fpscomp logicals`. If not, add it to the existing `FFLAGS` in the Makefile (or ensure the PETSc-generated flags being used already supply it), without removing other application-specific flags. Then build:

```bash
make
```

If switching compilers or changing `PETSC_ARCH`, clean the existing CrunchFlow build before compiling again:

```bash
make clean
make
```

Use the appropriate Makefile and compiler settings for your selected PETSc installation. Do not mix Fortran object or module files produced by different compiler families. If the Makefile already specifies PETSc's BLAS/LAPACK dependencies through the PETSc configuration, do not add a second, conflicting MKL or BLAS/LAPACK implementation manually.

### MKL threading and runtime libraries

The MKL configurations in this guide explicitly select sequential MKL, so they do not require `MKL_NUM_THREADS` to control BLAS/LAPACK threading.

If you are using a different PETSc build that links threaded MKL, a useful starting point for serial CrunchFlow is:

```bash
export MKL_NUM_THREADS=1
```

Higher thread counts can be benchmarked if desired. The best setting depends on the size and nature of the problem.

For a CrunchFlow executable linked to shared MKL libraries, initialize the oneAPI environment in the terminal where you run the executable. If the executable is not found on your PATH, invoke it by its full path.

## 8. Running CrunchFlow exercises

It is highly recommended to run several of the included exercises after building CrunchFlow, especially when changing the compiler, PETSc version, optimization settings, or BLAS/LAPACK library. Verify successful completion and compare numerical results against the relevant reference results where provided.

The exercises in the [CrunchFlow GitHub repository (petsc-upgrade branch)](https://github.com/CISteefel/CrunchTope/tree/petsc-upgrade) cover:

- Aqueous speciation, advection, and diffusion.
- Multicomponent diffusion and transverse dispersion with multicomponent diffusion (Rolle et al., 2009; benchmark treatment in Rasouli et al., 2015).
- Surface complexation (PHREEQC Example 8) and ion exchange (Hanford ion exchange; Steefel et al., 2004).
- Isotopic exchange.
- CO<sub>2</sub> attack on concrete (Li, Steefel, and Jun, 2017).
- Microbial sulfur kinetics.
- Two-dimensional reaction-induced porosity and permeability changes (Xie et al., 2015).
- Richards flow examples provided by Toshi Bandai (Exercises 13 through 16).

The ARD benchmarks based on Mayer et al. (2015) include gas diffusion (Level 0), which matches the analytical solution, and three reactive-transport levels (Levels 1–3) with comparisons against PFLOTRAN and TOUGHREACT.

### Level 0: Gas diffusion

![ARD Level 0 gas diffusion benchmark](ard_level0_o2_saturation_0700.png)

### Level 1: Pyrite as the only reactive mineral

![ARD Level 1 CrunchFlow versus PFLOTRAN benchmark](ard_level1_10yr_latest_crunchflow_vs_pflotran.png)

### Level 2: Additional reactive minerals

This level includes calcite, gibbsite, gypsum, ferrihydrite, and jarosite.

![ARD Level 2 CrunchFlow versus PFLOTRAN benchmark](ard_level2_10yr_reversible_secondary_vs_pflotran.png)

## Further information

- [PETSc release notes](https://petsc.org/release/changes/)
- [PETSc configuration and installation documentation](https://petsc.org/release/install/install/)
- [Intel oneAPI installation guide for Linux](https://www.intel.com/content/www/us/en/docs/oneapi-toolkit/installation-guide-linux/latest/overview.html)
- [Intel oneMKL Linux developer guide](https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-linux/)
- [Homebrew GCC package](https://formulae.brew.sh/formula/gcc)
