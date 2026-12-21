# Installing PETSc and CrunchFlow on Microsoft Windows

This guide describes how to build a **native 64-bit Windows executable** of CrunchFlow using Microsoft Visual Studio and the Intel oneAPI Fortran compiler (`ifx`). PETSc is built using the same native Intel compilers from a Cygwin terminal.

The recommended source-build version is **PETSc v3.26.2**. The native Windows Intel oneAPI/MKL build has successfully completed the Lichtner–Copper reactive-transport benchmark using the updated CrunchFlow Fortran interfaces. Other exercises should be checked before using a new build for production calculations.

If you simply want to run CrunchFlow, check the [CrunchFlow GitHub releases](https://github.com/CISteefel/CrunchTope/releases) for a prebuilt Windows installer. You do not need to install the compilers or build PETSc when using a suitable prebuilt executable.

If you prefer to use GNU Fortran under Ubuntu on Windows Subsystem for Linux (WSL), follow the separate Linux/UNIX installation guide. A PETSc library built under WSL or with Cygwin's GNU compilers cannot be substituted for the native Windows Intel PETSc library used by the Visual Studio project.

## 1. Choose a configuration

CrunchFlow is normally built for serial execution, without an external MPI library. The following configurations are suitable starting points:

| Configuration | Compiler | BLAS/LAPACK | `PETSC_ARCH` |
| --- | --- | --- | --- |
| Optimized build with MKL | Intel oneAPI `ifx` | Intel MKL, sequential | `nompi-mkl-oneAPI-opt` |
| Standard optimized build | Intel oneAPI `ifx` | Downloaded Fortran BLAS/LAPACK | `nompi-oneAPI-opt` |
| PETSc debugging build | Intel oneAPI `ifx` | Downloaded Fortran BLAS/LAPACK | `nompi-oneAPI-dbg` |

Choose **one** production configuration. The sequential MKL configuration is the recommended starting point for native Windows because it was used in the successful PETSc 3.26.2 migration test. The downloaded Fortran BLAS/LAPACK configuration is an alternative supported by PETSc; it has not yet been benchmarked with the migrated native Windows CrunchFlow build. Relative performance depends on hardware and the calculation.

### Software requirements

- Microsoft Visual Studio Community 2026 (or another Visual Studio release supported by the Intel Fortran compiler).
- A compatible Intel oneAPI Toolkit release, with Intel Fortran integration for Visual Studio.
- PETSc **v3.26.2**.

Use the updated CrunchFlow source code that supports PETSc 3.26.2; it is not interchangeable with older CrunchFlow Fortran interfaces. See Section 6 for selecting the appropriate source checkout.

## 2. Install Microsoft Visual Studio and Intel oneAPI

### Microsoft Visual Studio

Download [Microsoft Visual Studio Community](https://visualstudio.microsoft.com/downloads/) and install the following workload:

- **Desktop development with C++**, including the MSVC x64 build tools and a Windows SDK.

The Python development workload is optional; PETSc will use Python in the Cygwin environment.

### Intel oneAPI

After installing Visual Studio, install the [Intel oneAPI Toolkit](https://www.intel.com/content/www/us/en/developer/tools/oneapi/oneapi-toolkit.html), including:

- Intel Fortran Compiler (`ifx`).
- Intel C/C++ Compiler (`icx`).
- Intel MKL development libraries, if using MKL.

Ensure that the installer enables Intel Fortran integration with the installed Visual Studio version. An external MPI implementation is not required by PETSc when configured for serial execution. If using an existing Visual Studio project, inspect its library dependencies as described in Section 7.

### Test the compiler

Open Visual Studio and create an Intel Fortran console application. If Intel Fortran project templates are absent, check the oneAPI Visual Studio integration before proceeding.

Add a source file named `test.F90`:

```fortran
program main
  implicit none
  print *, "Hello, World!"
  read(*,*)
end program main
```

Select the **x64** platform and build the solution. Run the program with **Debug > Start Debugging** (F5), or **Start Without Debugging** (Ctrl+F5).

If the executable runs in Visual Studio but does not run from an ordinary command prompt because an Intel runtime DLL is missing, test it from an initialized Intel oneAPI command prompt first. Runtime-library configuration is discussed in Section 5.

## 3. Install Cygwin and prepare the PETSc build environment

PETSc's configuration and build scripts use Unix-style tools. Cygwin supplies that shell environment while allowing PETSc to use the **native Microsoft/Intel Windows tools**. The resulting PETSc libraries can be linked into a native Visual Studio program.

### Install Cygwin

Download [64-bit Cygwin](https://www.cygwin.com/) and select these additional packages in the Cygwin installer:

- `python3` (a compatible Python 3 interpreter).
- `make` (GNU Make, in the Devel category).
- `git`.

Use Cygwin's Python interpreter (`/usr/bin/python3`) rather than a separate native Windows Python installation.

### Launch Cygwin from the Intel oneAPI command prompt

This is an important step: Cygwin must inherit the Windows compiler and SDK environment so it can run the native compilers and linker.

1. From the Windows Start menu, open the **Intel oneAPI command prompt for Intel 64** associated with your supported Visual Studio version.
2. In that Windows command prompt, verify the native tools:

```cmd
where ifx
where icx
where link
```

3. Launch the Cygwin terminal from that same command prompt:

```cmd
C:\cygwin64\bin\mintty.exe -
```

Adjust the Cygwin installation path if necessary. Do not launch a separate, uninitialized Cygwin terminal for the PETSc build.

4. Inside the Cygwin Bash terminal, check:

```bash
which ifx
which icx
ifx --version
icx --version
python3 --version
make --version
```

The compiler locations should point to the Windows Intel oneAPI installation, rather than Cygwin's GNU compilers.

If the native tools are not available, return to the Intel oneAPI command prompt and correct the initialization before continuing.

The PETSc build uses the native Windows linker through its compiler wrappers. If configuration reports a linker error, verify that the native Microsoft linker is available using `where.exe link` and check the PETSc configuration log before changing the toolchain.

## 4. Download, configure, and build PETSc

### Download PETSc

Use a version-specific directory such as `C:\software\petsc-3.26.2`, with user write permissions and preferably without spaces in the path.

Inside the initialized Cygwin terminal:

```bash
mkdir -p /cygdrive/c/software
cd /cygdrive/c/software

git clone --branch v3.26.2 --depth 1 https://gitlab.com/petsc/petsc.git petsc-3.26.2

cd petsc-3.26.2
export PETSC_DIR="$PWD"
git describe --tags
```

The final command should report `v3.26.2`. If a source tree for this release already exists, skip the clone and set `PETSC_DIR` to its actual location. Keep earlier PETSc installations in separate directories until the new build has been verified.

The same PETSc directory has different path notation depending on the environment:

| Environment | Example value of `PETSC_DIR` |
| --- | --- |
| Cygwin Bash | `/cygdrive/c/software/petsc-3.26.2` |
| Windows and Visual Studio | `C:\software\petsc-3.26.2` |

Use the Cygwin format while configuring and building PETSc, and the Windows format in Visual Studio and Windows environment variables.

### Configuration

Use Cygwin's standard Python interpreter. PETSc v3.26.2 does not require the older PETSc-specific Python compatibility patches or virtual-environment procedure. Select either Configuration A (downloaded BLAS/LAPACK) or Configuration B (MKL).

The Intel Windows compiler flags differ from Linux. In particular, PETSc's Fortran logical interface requires C-compatible logical values. Use `-fpscomp:logicals` when configuring with Intel Fortran through Cygwin; use `/fpscomp:logicals` when compiling CrunchFlow from Visual Studio. See the [PETSc 3.24 Fortran interface changes](https://petsc.org/release/changes/324/).

PETSc automatically selects the appropriate native Windows compiler wrappers when `icx` and `ifx` are supplied as compiler names. It is not necessary to specify an absolute path to a wrapper.

### A. Optimized PETSc without MKL

This configuration uses the Intel native Windows compilers and downloads the Fortran BLAS/LAPACK implementation.

```bash
cd "$PETSC_DIR"

/usr/bin/python3 ./configure \
  PETSC_ARCH=nompi-oneAPI-opt \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --download-fblaslapack=1 \
  COPTFLAGS="-O3" \
  CXXOPTFLAGS="-O3" \
  FOPTFLAGS="-O3 -fpscomp:logicals"

export PETSC_ARCH=nompi-oneAPI-opt
```

PETSc's [documented Windows configuration](https://petsc.org/release/install/windows/) uses `icx` for both C and C++. The static PETSc library option is required for the native Windows `ifx` build.

### B. Optimized PETSc with Intel MKL

This is an alternative to Configuration A, not an additional step. Install the Intel MKL development libraries and ensure that the oneAPI command prompt was initialized.

This configuration explicitly selects the sequential MKL libraries with the conventional LP64 BLAS/LAPACK interface. It assumes the MKL libraries are under the oneAPI `mkl/latest/lib` directory. The same library selection was used in the successful native Windows build.

To avoid spaces in configure paths on Windows, first identify the MKL library directory using Cygwin's path conversion:

```bash
echo "$MKLROOT"

MKL_LIB="$(cygpath -u "$(cygpath -ms "$MKLROOT")")/lib"
ls "$MKL_LIB"/mkl_intel_lp64.lib
ls "$MKL_LIB"/mkl_sequential.lib
ls "$MKL_LIB"/mkl_core.lib
```

If `MKLROOT` is not defined, specify the actual installed MKL directory. For example, the following path was used in the tested build:

```bash
MKL_LIB=/cygdrive/c/PROGRA~2/Intel/oneAPI/mkl/latest/lib
ls "$MKL_LIB"/mkl_intel_lp64.lib "$MKL_LIB"/mkl_sequential.lib "$MKL_LIB"/mkl_core.lib
```

Check that all three files exist before continuing. On systems with a different oneAPI location or no matching DOS short directory name, use the correct short path from `cygpath` instead. Some installations use a `lib/intel64` subdirectory.

```bash
cd "$PETSC_DIR"

/usr/bin/python3 ./configure \
  PETSC_ARCH=nompi-mkl-oneAPI-opt \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --with-blaslapack-lib="$MKL_LIB/mkl_intel_lp64.lib $MKL_LIB/mkl_sequential.lib $MKL_LIB/mkl_core.lib" \
  COPTFLAGS="-O3" \
  CXXOPTFLAGS="-O3" \
  FOPTFLAGS="-O3 -fpscomp:logicals"

export PETSC_ARCH=nompi-mkl-oneAPI-opt
```

The configuration above uses general processor-independent optimization. No MKL Sparse BLAS disabling options were needed for the successful v3.26.2 Windows build.

#### Optional: exact configuration used for the Arrow Lake benchmark

For users with a compatible Intel Arrow Lake processor, the following is the exact configuration used in the successful native Windows PETSc 3.26.2 migration. Use the verified `MKL_LIB` from above.

```bash
cd "$PETSC_DIR"

export PETSC_ARCH=nompi-oneAPI-arrowlake-s-mkl

/usr/bin/python3 ./configure \
  PETSC_ARCH=nompi-oneAPI-arrowlake-s-mkl \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --with-blaslapack-lib="$MKL_LIB/mkl_intel_lp64.lib $MKL_LIB/mkl_sequential.lib $MKL_LIB/mkl_core.lib" \
  COPTFLAGS="-O3 -arch:ARROWLAKE-S" \
  CXXOPTFLAGS="-O3 -arch:ARROWLAKE-S" \
  FOPTFLAGS="-O3 -arch:ARROWLAKE-S -fpscomp:logicals"
```

Use this command **instead of** the general MKL configuration, not in addition to it, unless deliberately building multiple PETSc architectures. Do not use processor-specific flags for executables intended for other CPUs. In the successful CrunchFlow benchmark, the Visual Studio Release compiler options were `/arch:HASWELL /Qfma /Qftz- /fpscomp:logicals`; the PETSc library itself used the Arrow Lake configuration above.

If an MKL library cannot be located, verify its path first. An alternative is PETSc's `--with-blaslapack-dir` option pointing to the MKL installation root, but check the resulting configuration for the selected interface and threading layer. Visual Studio must link the libraries corresponding to that PETSc build.

### C. Optional PETSc debugging build

Most users should choose an optimized PETSc library. However, developers investigating PETSc interface or memory errors may want a separate debug architecture:

```bash
cd "$PETSC_DIR"

/usr/bin/python3 ./configure \
  PETSC_ARCH=nompi-oneAPI-dbg \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=1 \
  --with-shared-libraries=0 \
  --with-scalar-type=real \
  --with-precision=double \
  --with-64-bit-indices=0 \
  --download-fblaslapack=1 \
  FOPTFLAGS="-Od -fpscomp:logicals"

export PETSC_ARCH=nompi-oneAPI-dbg
```

A debug CrunchFlow build can also be linked against the matching optimized PETSc library when debugging CrunchFlow itself. A separate debug PETSc installation is helpful when debugging inside PETSc or using its extra diagnostic checks. Ensure the Intel/MSVC runtime-library settings are compatible.

### Configuration options

| Option | Purpose |
| --- | --- |
| `--with-mpi=0` | Serial PETSc with its internal MPI compatibility layer. |
| `--with-debugging=0` | Optimized production PETSc. |
| `--with-debugging=1` | PETSc diagnostic/build checks. |
| `--with-shared-libraries=0` | Native Windows static PETSc library for `ifx`. |
| `--download-fblaslapack=1` | Download and build Fortran BLAS/LAPACK. |
| `--with-blaslapack-lib` | Specify an existing BLAS/LAPACK implementation, such as MKL. |
| `--with-scalar-type=real`, `--with-precision=double`, `--with-64-bit-indices=0` | Real double-precision calculations and 32-bit indices. |
| `COPTFLAGS`, `CXXOPTFLAGS`, `FOPTFLAGS` | Compiler optimization and other compiler flags. |
| `-fpscomp:logicals` | Intel Fortran logical-value compatibility with PETSc's C interface on Windows. |
| `PETSC_ARCH` | Unique name of this PETSc build. |

Use the specified real double-precision scalar type and 32-bit PETSc integer indices for the conventional CrunchFlow build. The MKL LP64 interface is consistent with this choice.

The `-O3` settings are general optimized defaults. Avoid processor-specific optimization flags for binaries intended to run on a range of machines.

### Build and verify PETSc

Once the selected configuration succeeds, follow the commands printed by PETSc:

```bash
cd "$PETSC_DIR"

echo "$PETSC_DIR"
echo "$PETSC_ARCH"

make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" all
```

Wait for the build to finish successfully before running:

```bash
make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" check
```

PETSc should report successful execution of C/C++ and Fortran test examples. The reference to one MPI process is normal for a PETSc build without external MPI.

Check that the native library is available:

```bash
ls -lh "$PETSC_DIR/$PETSC_ARCH/lib/libpetsc.lib"
```

Also examine the external library dependencies recorded by PETSc:

```bash
grep -E '^(PETSC_EXTERNAL_LIB_BASIC|BLASLAPACK_LIB)[[:space:]]*=' \
  "$PETSC_DIR/$PETSC_ARCH/lib/petsc/conf/petscvariables"
```

If these entries are absent, inspect the entire `petscvariables` file and the link commands for the PETSc test examples. These are the authoritative sources for which BLAS/LAPACK, Windows system, runtime, and other libraries to include in the Visual Studio project.

## 5. Configure Windows environment variables

In Windows, search for **Edit environment variables for your account**. User-level environment variables are sufficient for a single user's installation.

Add or update these variables:

| Variable | Example value |
| --- | --- |
| `ONEAPI_ROOT` | `C:\Program Files (x86)\Intel\oneAPI` |
| `PETSC_DIR` | `C:\software\petsc-3.26.2` |
| `PETSC_ARCH` | `nompi-mkl-oneAPI-opt` |

For Configuration A, use `nompi-oneAPI-opt`. If you used the tested Arrow Lake configuration, use `nompi-oneAPI-arrowlake-s-mkl`. For an existing PETSc installation, use its actual architecture name. Do not include quotes or trailing whitespace in these values.

Make sure the oneAPI installation path and `PETSC_ARCH` match the actual installed directories.

Restart Visual Studio and open a fresh terminal after changing Windows environment variables. A complete Windows restart is normally unnecessary.

Verify the settings from a **new Windows PowerShell window**:

```powershell
echo $env:PETSC_DIR
echo $env:PETSC_ARCH
Test-Path "$env:PETSC_DIR\$env:PETSC_ARCH\lib\libpetsc.lib"
```

The final command should return `True`. Do not begin building CrunchFlow until these paths point to the intended PETSc version and architecture.

### Runtime DLLs and PATH

If needed, open an initialized Intel oneAPI command prompt before running CrunchFlow or launching Visual Studio. The oneAPI configuration script sets the compiler and library environment, including the paths to required runtime DLLs. For example, the standard compiler directory is:

```text
C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin
```

Depending on your oneAPI and runtime-library configuration, additional compiler or MKL runtime directories may be required. Prefer the supported oneAPI environment setup or redistributable runtime installation rather than adding many unrelated directories to the global PATH.

If running the executable outside Visual Studio fails with a missing DLL, identify the missing runtime library and install or provide the appropriate redistributable. Do not copy DLLs indiscriminately from another compiler version.

## 6. Download CrunchFlow and open the Visual Studio solution

Clone the [CrunchFlow GitHub repository](https://github.com/CISteefel/CrunchTope) in a location where you have write access. For example, using Windows PowerShell with Git installed:

```powershell
cd "$HOME\Documents"
git clone https://github.com/CISteefel/CrunchTope.git
cd CrunchTope
```

If you already have a checkout compatible with PETSc v3.26.2, use that checkout instead. Before updating an existing checkout, commit or otherwise save any local modifications.

Open `Windows\CrunchTope.sln` from the **correct** repository directory. For example, from PowerShell in the repository directory:

```powershell
Start-Process .\Windows\CrunchTope.sln
```

If you maintain more than one checkout, inspect the full path in Visual Studio's recent-solutions list. The solution files can have the same name even though they contain different versions of the code. Opening an older CrunchFlow project against the new PETSc installation can cause incompatibilities; verify the intended solution and library first if a build fails.

The repository includes a Visual Studio Intel Fortran project file, `CrunchTope.vfproj`, with the list of source files and compiler/linker settings. Use the updated project rather than creating a new one from scratch. The Navier–Stokes routines `PressureNS.F90` and `velocalcNS.F90` are not part of this build.

### Configuration Manager

Open **Build > Configuration Manager** and verify that the solution and project configurations agree:

| Active solution configuration | CrunchTope project configuration | Platform |
| --- | --- | --- |
| Debug | Debug | x64 |
| Release | Release | x64 |

Ensure that the **Build** checkbox is selected for CrunchTope.

Select **Release | x64** for the normal production build, or **Debug | x64** for debugging. Configure the common settings in both configurations; keep optimization and diagnostic options specific to each.

## 7. Visual Studio project properties

Right-click the **CrunchTope (IFX)** project (not the solution) and select **Properties**. The property pages are grouped under **Configuration Properties**.

The existing project may already contain many of the settings below. Verify them against the selected PETSc build rather than duplicating them.

### Debugging

In **Configuration Properties > Debugging**, the following fields control how Visual Studio launches the program:

| Field | Recommended setting |
| --- | --- |
| Command | `$(TargetPath)` — launches the executable built by the selected project and configuration. |
| Command Arguments | Leave blank unless a specific run requires arguments. |
| Working Directory | Full path to the CrunchFlow exercise or simulation directory. |
| Environment | Blank, or `MKL_NUM_THREADS=1` for consistent serial benchmarking if threaded MKL is present. |
| Merge Environment | Yes, so the launched executable inherits the existing environment. |
| Attach | No, for normal execution. |
| Debugger Type | Native Only. |
| Connection | Local. |

**Working Directory:** this is the directory containing the simulation input, thermodynamic database (or the paths specified by the input), and any other required local files. CrunchFlow reads relative paths from this directory and writes its output there. For example:

```text
C:\Users\YourName\Documents\CrunchTope\Exercises\YourExercise
```

Select the directory for your own calculation, rather than the executable's output directory. This lets you run different simulations without moving or copying the executable.

**Environment:** each variable entered here applies to the program launched by Visual Studio. For example:

```text
MKL_NUM_THREADS=1
```

This variable limits threaded MKL operations when applicable; it is not required by downloaded BLAS/LAPACK or sequential MKL. The working directory determines where files are written: use separate exercise copies if comparing multiple executables so that results are not overwritten.

These debugging settings are local to the Visual Studio launch; they do not automatically apply when the executable is run from an unrelated terminal. Avoid committing personal simulation paths in shared project settings.

### Fortran > General

Use the following compiler settings as a starting point:

| Property | Debug | Release |
| --- | --- | --- |
| Debug Information Format | Full | None, or enable if diagnosing optimized code |
| Optimization | Disabled (`/Od`) | Maximize Speed plus Higher Level Optimizations (`/O3`) |
| Multi-processor Compilation | Yes (`/MP`) | Yes (`/MP`) |
| Suppress Startup Banner | Yes | Yes |
| Enable Address Sanitizer | No by default | No |

Multi-processor Compilation accelerates compilation of independent files; it does not make CrunchFlow's simulations run in parallel.

#### Additional Include Directories

Under **Fortran > General > Additional Include Directories**, enter:

```text
$(OUTDIR)
$(PETSC_DIR)\$(PETSC_ARCH)\include
$(PETSC_DIR)\include
```

These paths locate CrunchFlow's generated module files, PETSc's configuration-specific Fortran modules and headers, and the common PETSc headers. Use **Edit** to enter the directories one per line.

The PETSc include roots normally suffice for includes such as `petsc/finclude/petsc.h`. If the compiler reports that a specific PETSc header is missing, check its location and the actual include directives; add `$(PETSC_DIR)\include\petsc\finclude` or `$(PETSC_DIR)\include\petsc\mpiuni` only if required by a direct include. MPIUNI is PETSc's own serial MPI compatibility layer, not an external MPI installation.

These entries are a starting point for a clean serial build. Additional library directories belong in the Linker settings, not the Fortran include list. Avoid adding unrelated MKL or external MPI headers unless a source file actually requires them. If the existing project already builds, verify any path simplification with a clean rebuild.

### Fortran > Preprocessor

Set **Preprocess Source File** to **Yes (/fpp)**. This is necessary for preprocessing the PETSc Fortran include directives in CrunchFlow.

### Fortran > Command Line

In **Configuration Properties > Fortran > Command Line > Additional Options**, verify that both **Debug | x64** and **Release | x64** include:

```text
/fpscomp:logicals
```

This option is essential for compatibility with the newer PETSc Fortran logical representation. Retain any other options required by the chosen configuration. For example, the tested Release configuration used:

```text
/arch:HASWELL /Qfma /Qftz- /fpscomp:logicals
```

The processor-specific option is optional and must suit the target processor. The Debug configuration need not inherit Release optimization flags. The logical compatibility flag is a Fortran compiler option, not a linker option.

### Fortran > Floating Point

For numerical consistency, these are recommended settings for both Debug and Release (the tested Release build used the precise model):

| Property | Recommended setting |
| --- | --- |
| Floating-Point Exception Handling | `/fpe:0` (abort on invalid operations, division by zero, and overflow). |
| Floating-Point Model | Precise (`/fp:precise`). |
| Other floating-point options | Leave at compiler defaults unless evaluating a deliberate numerical change. |

A precise floating-point model is preferable to aggressive fast-math assumptions for sensitive geochemical equilibrium and kinetic calculations. The underflow behavior also depends on the floating-point model and flush-to-zero settings. Use `/Qftz-` when explicitly preventing the compiler from enabling flush-to-zero.

When changing floating-point or optimization flags, compare numerical results using representative exercises.

### Fortran > Runtime

During code development, enable appropriate diagnostic checks, especially **Check Array and String Bounds** (`/check:bounds`, or its equivalent property setting). Use a Debug build with debug information and traceback support.

For production simulations, disable expensive runtime checking after verifying correctness. Do not use memory initialization options as a substitute for explicitly initializing variables in source code.

### Fortran > Libraries

For a clean serial configuration, set **Use Intel Math Kernel Library** to **No** and specify PETSc's actual BLAS/LAPACK dependencies explicitly under Linker > Input. This avoids introducing an additional, conflicting MKL implementation. The existing project may already contain other settings; review them against the actual PETSc link configuration before changing them.

Keep the Intel Fortran runtime-library settings compatible with the PETSc build. Do not change the runtime selection or ignore default libraries merely to suppress a linker error.

### Linker > General

Under **Additional Library Directories**, enter the following entries for both configurations:

```text
$(OUTDIR)
$(PETSC_DIR)\$(PETSC_ARCH)\lib
```

If using **MKL (Configuration B)**, add its library directory:

```text
$(ONEAPI_ROOT)\mkl\latest\lib
```

Adjust the MKL path if your installation differs. Standard compiler and Windows SDK library paths are supplied by the Intel/Visual Studio environment. No external MPI library directories are required for PETSc built with `--with-mpi=0`.

Set **Enable Incremental Linking** to:

| Configuration | Recommended setting |
| --- | --- |
| Debug | Yes |
| Release | No |

A Release build should still be recognized as up to date when no inputs have changed. Non-incremental linking does not imply relinking at every launch.

### Linker > Input

Under **Additional Dependencies**, enter the space-separated library names required by your selected PETSc build. Use the generated PETSc library list described in Section 4 to confirm the actual dependencies.

**A. Without MKL**

For example, if the downloaded BLAS/LAPACK libraries generated by PETSc are named `libflapack.lib` and `libfblas.lib`, use:

```text
libpetsc.lib libflapack.lib libfblas.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib
```

Verify the downloaded library filenames under `$(PETSC_DIR)\$(PETSC_ARCH)\lib` and in PETSc's `petscvariables` file.

**B. With MKL (static LP64, sequential)**

```text
libpetsc.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib mkl_intel_lp64.lib mkl_sequential.lib mkl_core.lib
```

This is the intended clean sequential MKL dependency list for the configuration in Section 4. The serial PETSc build does not itself require external Intel MPI or threaded MKL. The project used in the successful native Windows benchmark retained additional existing library entries; the minimal list above has not been independently re-tested on that project. Verify the generated PETSc link line and perform a clean rebuild when simplifying the project. Retain any additional runtime or system library that is actually required.

Use only one BLAS/LAPACK implementation. Do not combine downloaded BLAS/LAPACK and MKL, or sequential and threaded MKL. If PETSc was configured with MKL DLL import libraries instead of static libraries, match that choice and make the required DLLs available at runtime.

Use a single clean, space-separated list in Additional Dependencies without trailing newlines or unnecessary separators. The Windows SDK and compiler may supply some standard system libraries automatically; PETSc's generated link configuration remains the reference for additional dependencies.

### Linker > System

Set the **Stack Reserve Size** to **67108864** bytes (64 MiB) in both the Debug and Release configurations.

This corresponds to:

```text
/STACK:67108864
```

Leave the stack commit size at its usual default unless you have a specific reason to change it. Enter the stack reservation in the property field rather than duplicating the option in Additional Options.

The default Windows executable stack is generally 1 MiB. Some larger CrunchFlow simulations have exceeded it, producing an Intel Fortran runtime error similar to:

```text
forrtl: severe (170): Program Exception - stack overflow
```

The 64 MiB reservation accommodates larger stack allocations. This is virtual address space, not memory committed at startup. Persistent stack errors should still be investigated for large automatic arrays, unexpected recursion, or other memory problems.

Set **Subsystem** to **Console**.

### Linker > Debugging

Enable **Generate Debug Information** for the Debug build. It may also be retained for Release, particularly for diagnosing problems in optimized code. Source-level debugging of Release additionally requires suitable compiler-generated debug information.

### Manifest settings

Keep normal Visual Studio manifest generation and embedding enabled, using the project defaults.

A second **Build Solution** without modifications should report the project as up to date. If it repeatedly relinks, check the active solution/project configuration, file timestamps, library search paths and Additional Dependencies, then clean and rebuild. A manifest error reporting that the executable has a user-mapped section open may indicate that another process holds the file; stop any running copy and investigate the lock if needed.

## 8. Build and run CrunchFlow

### Build the solution

Once the environment variables and project properties have been verified:

1. Select **Release | x64** for the optimized executable or **Debug | x64** for debugging.
2. Select **Build > Clean Solution** when changing PETSc architectures, compilers, or major linker settings.
3. Select **Build > Build Solution**.
4. Verify that the build completes without errors.

For example:

```text
CrunchTope - 0 error(s), 0 warning(s)
========== Build: 1 succeeded, 0 failed, 0 up-to-date, 0 skipped ==========
```

Repeat **Build Solution** without changes to confirm that the project is up to date. Subsequent ordinary builds should compile or link only when necessary.

If Visual Studio itself closes during a build, first verify that the correct solution was opened and that its project and PETSc versions match. A successful native Windows build was obtained after switching from the older project to the upgraded checkout. If an IDE crash persists, inspect Windows Reliability Monitor (`perfmon /rel`) or the Windows Application event log. Do not confuse a crash of Visual Studio's project integration with a stack overflow in the CrunchFlow executable; increasing the application's stack reserve does not enlarge Visual Studio's own stack.

The resulting executable is normally located under the selected repository's `Windows\x64` directory. For example, for a checkout named `CrunchTope`:

```text
CrunchTope\Windows\x64\Release\CrunchTope.exe
```

or:

```text
CrunchTope\Windows\x64\Debug\CrunchTope.exe
```

### Run from Visual Studio

Set **Debugging > Working Directory** to the desired exercise folder as described in Section 7.

- Press **F5** to run under the debugger.
- Press **Ctrl+F5** to run without the debugger.

The executable remains in the build-output directory, while the calculation reads and writes files in the selected simulation directory.

### Run from a terminal

If the executable is not on the Windows PATH, open a terminal in the desired simulation directory and specify its full path. For example, in PowerShell, after the necessary runtime environment has been initialized:

```powershell
cd "$HOME\Documents\CrunchTope\Exercises\YourExercise"
& "$HOME\Documents\CrunchTope\Windows\x64\Release\CrunchTope.exe"
```

Replace the example exercise directory and repository location with your actual paths. In PowerShell, the `&` operator executes the quoted program path.

No MKL thread setting is required for either recommended production configuration.

## 9. Running CrunchFlow exercises

Run several exercises from the GitHub repository before using a new executable for research simulations, particularly after changing the compiler, compiler options, PETSc version, or BLAS/LAPACK implementation. Compare relevant numerical outputs with reference results where available.

The exercises cover:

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

- [PETSc installation on Microsoft Windows](https://petsc.org/release/install/windows/)
- [PETSc configuration and installation](https://petsc.org/release/install/install/)
- [PETSc Fortran interface changes in 3.24](https://petsc.org/release/changes/324/)
- [Intel oneAPI Toolkit](https://www.intel.com/content/www/us/en/developer/tools/oneapi/oneapi-toolkit.html)
- [Intel oneMKL Windows developer guide](https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-windows/)
- [Microsoft Visual Studio](https://visualstudio.microsoft.com/downloads/)
- [Microsoft linker stack reservation option](https://learn.microsoft.com/en-us/cpp/build/reference/stack-stack-allocations)
