# Installing PETSc and CrunchFlow on Linux and UNIX (macOS)

> **Recommended installation for Linux and Unix users**
>
> CrunchFlow has been updated to support PETSc v3.26.2.
> New Linux and Ubuntu/WSL users are encouraged to use the
> [updated Linux and Unix installation instructions](https://github.com/CISteefel/CrunchTope/blob/petsc-upgrade/docs/installation/LinuxUnix_Installation.md)
> on the `petsc-upgrade` branch.
>
> Native Windows users should continue using the `master` branch
> and the existing Windows installation instructions.

These instructions describe how to build CrunchFlow from source on native Linux (for example, Ubuntu), Ubuntu under Windows Subsystem for Linux (WSL), and macOS. Native Windows installation is covered separately.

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

The GNU and Intel compiler families can both provide good performance. In some CrunchFlow benchmarks, GNU Fortran has been as fast as or faster than Intel Fortran. The benefit of MKL depends on the particular calculation and hardware; it is not required to run CrunchFlow.

## 2. Install the development tools

### GNU compilers on Ubuntu (native Linux or WSL)

On Windows, open your installed Ubuntu distribution under WSL (from the Start menu or Windows Terminal). Run the Linux commands below **inside Ubuntu**, not in Windows PowerShell. The same commands apply on a native Ubuntu machine.

Install the required development tools:

```bash
sudo apt update
sudo apt install build-essential gfortran git python3
```

Python virtual-environment support, if needed, is installed separately in Section 3 because the required package name and repository can depend on the Ubuntu release.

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

This is a header-search-path adjustment, not a fix for missing or removed MKL routines. The MKL examples below use only the standard BLAS/LAPACK interface; see Section 3 for the separate Sparse BLAS compatibility issue.

For Intel compiler users, also verify:

```bash
icx --version
icpx --version
ifx --version
```

## 3. Download PETSc

PETSc can be installed in the user's home directory or in another directory where the user has write access. No administrator privileges are required for the PETSc build itself.

The established CrunchFlow installation instructions and regression workflow use PETSc **v3.21.6**. This is a reproducible baseline, not a requirement that all newer PETSc releases be avoided. A newer release may be appropriate for a newer compiler or operating system, but should be verified with CrunchFlow before it replaces the documented version.

```bash
cd "$HOME"
git clone --branch v3.21.6 https://gitlab.com/petsc/petsc.git petsc
cd petsc
export PETSC_DIR="$PWD"
```

Skip the clone if the desired PETSc source tree is already installed. Set `PETSC_DIR` to its actual location, for example:

```bash
export PETSC_DIR="$HOME/petsc"
cd "$PETSC_DIR"
```

### Python compatibility on Ubuntu 26.04 and other recent systems

Check the Python version before configuring PETSc:

```bash
python3 --version
```

PETSc v3.21.6 uses features of Python's standard library that have since been removed. Python 3.13 removed `xdrlib`; Python 3.14 also exposes a compatibility issue with `sysconfig._parse_makefile` during the PETSc build.

**For Ubuntu 26.04 with Python 3.14, complete the following compatibility steps before configuring PETSc.** This procedure can also be adapted to other systems with Python 3.13 or later. Users of Python 3.12 (the default on Ubuntu 24.04) normally do not need these two workarounds.

#### Step 1. Install virtual-environment support (Ubuntu 26.04)

Update the package lists and install the package corresponding to the system's Python version:

```bash
sudo apt update
sudo apt install python3.14-venv
```

On a newly installed Ubuntu system, the generic package `python3-venv` may report that it has no installation candidate. The version-specific `python3.14-venv` package is available in Ubuntu 26.04's Universe repository.

If the version-specific package also has no installation candidate, enable Universe and try again:

```bash
sudo apt install software-properties-common
sudo add-apt-repository universe
sudo apt update
sudo apt install python3.14-venv
```

If using another Ubuntu release or Python version, install the corresponding virtual-environment package. On macOS or other non-Ubuntu systems, use the appropriate Python installation and skip the Ubuntu APT commands.

#### Step 2. Create and activate a Python virtual environment

Create a dedicated environment for PETSc in your home directory:

```bash
python3 -m venv "$HOME/petsc-python"
source "$HOME/petsc-python/bin/activate"
```

If a previous attempt failed because `ensurepip` was unavailable, rerun these commands after installing the virtual-environment package. A successful activation usually adds `(petsc-python)` to the command prompt.

Install the compatibility modules inside this environment, without `sudo`:

```bash
python3 -m pip install standard-xdrlib setuptools
```

Verify that the missing Python module is now available:

```bash
python3 -c "import xdrlib; print(xdrlib.__file__)"
```

A deprecation warning is normal. The printed module location should be inside the virtual environment. This fixes the PETSc configure error:

```text
ImportError while running ./configure
No module named 'xdrlib'
```

#### Step 3. Apply the Python 3.14 compatibility fix to PETSc's build script

On Python 3.14, PETSc v3.21.6 may configure successfully but subsequently fail when running `make` with an error like:

```text
ImportError: cannot import name '_parse_makefile' from 'sysconfig'
```

In the PETSc source file `config/gmakegen.py`, locate:

```python
from sysconfig import _parse_makefile as parse_makefile
```

Replace that single line with:

```python
try:
    from sysconfig import _parse_makefile as parse_makefile
except ImportError:
    from setuptools._distutils.sysconfig import parse_makefile
```

You can edit the file in an editor, or apply exactly the same change automatically by running this block from the PETSc source directory. The block makes no change if the compatibility fix is already present:

```bash
cd "$PETSC_DIR"

python3 - <<'PYTHON'
from pathlib import Path

p = Path("config/gmakegen.py")
text = p.read_text()
old = "from sysconfig import _parse_makefile as parse_makefile"
new = """try:
    from sysconfig import _parse_makefile as parse_makefile
except ImportError:
    from setuptools._distutils.sysconfig import parse_makefile"""

if new in text:
    print("Compatibility fix already present.")
elif text.count(old) == 1:
    p.write_text(text.replace(old, new, 1))
    print("Compatibility fix applied to", p)
else:
    raise SystemExit("Expected import not found exactly once; inspect gmakegen.py.")
PYTHON
```

The installed `setuptools` package supplies the fallback implementation used in this change. This workaround affects PETSc's Python build machinery, not the GNU or Intel Fortran numerical calculations.

#### Step 4. Configure and build PETSc

Keep the virtual environment active while following the configuration and build commands in the next sections. The guide uses `python3 ./configure` so that it invokes the Python interpreter from the active environment.

If you open a new terminal to configure or rebuild PETSc, activate the same environment again:

```bash
source "$HOME/petsc-python/bin/activate"
```

Do not delete the virtual environment after building PETSc if you intend to use the same build's configure or make scripts later. There is no need to activate it automatically at every login or replace the operating system's Python.

#### Alternative: use Python 3.12

If a separate Python 3.12 interpreter is already available, it is also a suitable choice for PETSc v3.21.6 and normally avoids these Python compatibility changes:

```bash
python3.12 -m venv "$HOME/petsc-python312"
source "$HOME/petsc-python312/bin/activate"
python3 --version
```

On macOS, Homebrew offers versioned Python packages, including `python@3.12` where supported. A newer PETSc release compatible with the system's Python may also avoid the workarounds, but should first be verified against CrunchFlow using representative regression exercises.

### MKL compatibility with PETSc v3.21.6 and oneAPI 2026

Users choosing **either MKL configuration** (GNU or Intel compilers) should read this note. Users choosing the downloaded Fortran BLAS/LAPACK libraries can skip it.

Beginning with oneMKL 2026.0, Intel removed most of the legacy Level 2 and Level 3 Sparse BLAS routines. PETSc v3.21.6 can detect the newer inspector-executor interface but not the older interface. With oneMKL 2026.2, this partial detection has led to the following error when building PETSc with GNU compilers:

```text
error: implicit declaration of function 'MatCreateBAIJMKL'
```

If you encounter this error, inspect the PETSc configuration header for the architecture being built:

```bash
grep -i MKL "$PETSC_DIR/$PETSC_ARCH/include/petscconf.h"
```

In the affected configuration, `PETSC_HAVE_MKL_LIBS` and `PETSC_HAVE_MKL_SPARSE_OPTIMIZE` were defined, while `PETSC_HAVE_MKL_SPARSE` was absent. This is distinct from a missing MKL header or library search path.

For a conventional serial CrunchFlow build using PETSc’s standard sparse matrix types, only the standard MKL BLAS/LAPACK libraries are needed. As a compatibility workaround, the two MKL configuration commands in Sections 4 and 5 explicitly include:

```text
--with-mkl_sparse=0 --with-mkl_sparse_optimize=0
```

These settings disable the optional MKL-specific sparse matrix types; PETSc's standard sparse matrix implementations and the optimized MKL BLAS/LAPACK routines remain available. The settings are also reasonable for older MKL installations when only the standard BLAS/LAPACK interface is needed.

If retrying a previously failed PETSc build, rerun the relevant configuration command with `--with-clean=1` added. This rebuilds the selected architecture; do not apply it to a working architecture unless you intend to replace that build. After configuration, check the header again: the MKL library flag should remain defined, and the optional `PETSC_HAVE_MKL_SPARSE` and `PETSC_HAVE_MKL_SPARSE_OPTIMIZE` flags should not be defined. Build the library and run the checks in Section 6 before building CrunchFlow.

For newer PETSc versions, consult the applicable PETSc and oneMKL documentation and run representative CrunchFlow regression tests before adopting a new baseline. The workaround above is specifically for the older PETSc v3.21.6 build with current oneMKL releases.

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
  --with-mkl_sparse=0 \
  --with-mkl_sparse_optimize=0 \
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
  --with-mkl_sparse=0 \
  --with-mkl_sparse_optimize=0 \
  --with-blaslapack-lib="[$MKLROOT/lib/libmkl_intel_lp64.so,$MKLROOT/lib/libmkl_sequential.so,$MKLROOT/lib/libmkl_core.so,-lpthread,-lm,-ldl]" \
  COPTFLAGS="-O3 -xHost" \
  CXXOPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost"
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
  --download-fblaslapack=1 \
  COPTFLAGS="-O3 -xHost" \
  CXXOPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost"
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
| `--with-mkl_sparse=0`, `--with-mkl_sparse_optimize=0` | Disable the optional MKL Sparse BLAS interfaces for PETSc v3.21.6; MKL BLAS/LAPACK remains enabled. |
| `--with-clean=1` | Reconfigure and rebuild the selected PETSc architecture when replacing an existing build (optional). |
| `COPTFLAGS`, `CXXOPTFLAGS`, `FOPTFLAGS` | Specify optimization options for C, C++ and Fortran respectively. |
| `-O3` | Enable high-level compiler optimization. |
| `-march=native` | Optimize GNU-generated code for the current processor. |
| `-xHost` | Optimize Intel-generated code for the current processor. |
| `PETSC_ARCH` | Name of the subdirectory containing an individual PETSc build. |

PETSc's default real, double-precision scalar type and 32-bit PETSc indices are appropriate for the conventional CrunchFlow build. Keep these defaults unless you are deliberately developing a different interface to PETSc.

The Linux examples use processor-specific optimization suitable for a build intended to run on the same machine. For binaries intended for distribution to other processors, omit `-march=native` or `-xHost`.

The MKL configurations build PETSc as a static library but link to shared MKL libraries. The resulting CrunchFlow executable therefore still requires the MKL runtime libraries.

### Optional PETSc debugging build

For developers investigating possible PETSc or CrunchFlow interface errors, create a separate PETSc configuration using the same compiler and BLAS/LAPACK options as the production build, but change:

- `--with-debugging=0` to `--with-debugging=1`.
- The architecture name to a distinct name, such as `nompi-gnu-dbg` or `nompi-oneapi-dbg`.
- The explicit optimization flags to `-O0` (or omit them and use PETSc's debugging defaults).

Use the resulting debug architecture for the CrunchFlow debugging build. Never overwrite the existing optimized PETSc architecture with a debugging configuration unless that is intentional.

## 6. Build and verify PETSc

After a successful configuration, PETSc prints the commands to build the libraries. Use the `PETSC_ARCH` corresponding to the configuration you selected.

If using the Python compatibility environment from Section 3, ensure it is still active before building.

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

A successful check should report that PETSc's test examples ran correctly, including a C/C++ example and a Fortran example when Fortran support is enabled. For example, the PETSc 3.21 series may report:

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
export PETSC_DIR="$HOME/petsc"
export PETSC_ARCH=nompi-gnu-opt
```

For GNU Fortran with MKL:

```bash
source /opt/intel/oneapi/setvars.sh
export PETSC_DIR="$HOME/petsc"
export PETSC_ARCH=nompi-mkl-gnu-host
```

For Intel oneAPI with MKL:

```bash
source /opt/intel/oneapi/setvars.sh
export PETSC_DIR="$HOME/petsc"
export PETSC_ARCH=nompi-mkl-oneapi-host
```

Set only one default value of `PETSC_ARCH`. Add the oneAPI setup command only once, and only for configurations that require oneAPI. For macOS, select `nompi-mac-gnu-opt`.

Several PETSc builds can coexist under a single `PETSC_DIR`. To switch to another build, change `PETSC_ARCH` in the current terminal and rebuild CrunchFlow with the matching compiler family.

## 7. Build CrunchFlow

### Download CrunchFlow from GitHub

Clone the CrunchFlow source code into a suitable directory:

```bash
cd "$HOME"
git clone https://github.com/CISteefel/CrunchTope.git
cd "$HOME/CrunchTope/Source"
```

If you have already cloned the repository, use your existing checkout rather than cloning it again.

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
cp Makefile-gfortran Makefile
make
```

On macOS, check that the Makefile uses the name of your installed Fortran compiler and does not contain Linux-specific compiler flags or library paths. For any platform, check that it uses the selected PETSc architecture and its generated library configuration.

### Intel oneAPI build

For the Intel PETSc configuration on Linux, first initialize the oneAPI environment if necessary, then select the Intel Makefile:

```bash
cp Makefile-oneAPI Makefile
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

The exercises in the [CrunchFlow GitHub repository](https://github.com/CISteefel/CrunchTope) cover:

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

- [PETSc configuration and installation documentation](https://petsc.org/release/install/install/)
- [Intel oneAPI installation guide for Linux](https://www.intel.com/content/www/us/en/docs/oneapi-toolkit/installation-guide-linux/latest/overview.html)
- [Intel oneMKL Linux developer guide](https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-linux/)
- [Intel oneMKL 2026.2: legacy Sparse BLAS routines and removals](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2026-2/legacy-sparse-blas-routines.html)
- [Homebrew GCC package](https://formulae.brew.sh/formula/gcc)
- [Python standard-library compatibility: removal of xdrlib](https://docs.python.org/3/library/xdrlib.html)
- [Ubuntu 26.04 Python 3.14 virtual-environment package](https://packages.ubuntu.com/resolute/python3.14-venv)
