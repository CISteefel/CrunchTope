# Installing PETSc and CrunchFlow on Microsoft Windows

This guide describes how to build a **native 64-bit Windows executable** of CrunchFlow using Microsoft Visual Studio and the Intel oneAPI Fortran compiler (`ifx`). PETSc is built using the same native Intel compilers from a Cygwin terminal.

If you simply want to run CrunchFlow, check the [CrunchFlow GitHub releases](https://github.com/CISteefel/CrunchTope/releases) for a prebuilt Windows installer. You do not need to install the compilers or build PETSc when using a suitable prebuilt executable.

If you prefer to use GNU Fortran under Ubuntu on Windows Subsystem for Linux (WSL), follow the separate Linux/UNIX installation guide. A PETSc library built under WSL or with Cygwin's GNU compilers cannot be substituted for the native Windows Intel PETSc library used by the Visual Studio project.

## 1. Choose a configuration

CrunchFlow is normally built for serial execution, without an external MPI library. The following configurations are suitable starting points:

| Configuration | Compiler | BLAS/LAPACK | `PETSC_ARCH` |
| --- | --- | --- | --- |
| Standard optimized build | Intel oneAPI `ifx` | Downloaded Fortran BLAS/LAPACK | `nompi-oneAPI-opt` |
| Optimized build with MKL | Intel oneAPI `ifx` | Intel MKL, sequential | `nompi-mkl-oneapi-opt` |
| PETSc debugging build | Intel oneAPI `ifx` | Downloaded Fortran BLAS/LAPACK | `nompi-oneAPI-dbg` |

Choose one production configuration to begin with. The optimized build with MKL is attractive for performance-oriented users; the downloaded BLAS/LAPACK configuration avoids an additional MKL dependency. The relative performance depends on the calculation and hardware.

### Software versions

The original Windows installation procedure was prepared using the following software versions:

- Microsoft Visual Studio Community 2026, version 18.12.1.
- Intel oneAPI Toolkit 2026.2.1.
- PETSc **v3.21.6**.

Use a Visual Studio release supported by your installed Intel oneAPI compiler, including the Intel Fortran integration for that release. The version numbers above describe the development environment, not a requirement to use exactly those Visual Studio and oneAPI updates.

**PETSc version caution:** CrunchFlow has been developed and tested with the PETSc 3.21 series. PETSc 3.26.0 has been reported to be incompatible with the existing CrunchFlow interfaces. Until a newer release is verified against CrunchFlow, use v3.21.6 as the documented baseline. Do not automatically substitute the latest PETSc release.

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
- Intel MPI only if required for a separate MPI-enabled build or another application.

Ensure that the installer enables Intel Fortran integration with the installed Visual Studio version. If Visual Studio is installed or updated afterward, the Intel integration may need to be repaired or installed again. It is not normally necessary to uninstall every previous compiler version if the desired version can be selected correctly.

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

Depending on the Python version provided by Cygwin, it may also be useful to install a versioned Python 3.12 package, if available.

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

### Avoid a conflicting Cygwin linker

Cygwin also supplies a command called `link.exe`, which is unrelated to Microsoft's native linker. This conflict was particularly relevant to the older Intel Classic compilers. Modern PETSc uses compiler wrappers for the native Windows tools, so renaming Cygwin's utility is not normally needed with `ifx`.

If troubleshooting identifies an actual linker-name conflict, inspect the commands first:

```bash
type -a link
where.exe link
```

For an installation where the Cygwin utility conflicts with the required Microsoft linker, the earlier workaround was to rename it:

```bash
mv /usr/bin/link.exe /usr/bin/link-cygwin.exe
```

Only use that workaround when necessary, with appropriate permissions. It is reversible by renaming the file back, and a Cygwin package update may restore the original utility.

## 4. Download, configure, and build PETSc

### Download PETSc

A simple installation location is `C:\software\petsc`. Use a folder with user write permissions and preferably without spaces in its name.

Inside the initialized Cygwin terminal:

```bash
mkdir -p /cygdrive/c/software
cd /cygdrive/c/software

git clone --branch v3.21.6 https://gitlab.com/petsc/petsc.git petsc

cd petsc
export PETSC_DIR="$PWD"
```

If you already have a `petsc` directory, do not overwrite or delete it. Either use the existing compatible source tree or clone the requested version under a different name, such as `petsc_NewInstall`. Adjust `PETSC_DIR` to match.

The same PETSc directory has different path notation depending on the environment:

| Environment | Example value of `PETSC_DIR` |
| --- | --- |
| Cygwin Bash | `/cygdrive/c/software/petsc` |
| Windows and Visual Studio | `C:\software\petsc` |

Use the Cygwin format while configuring and building PETSc, and the Windows format in Visual Studio and Windows environment variables.

### Python compatibility

PETSc v3.21.6 predates some changes in Python 3.13 and 3.14, notably the removal of the `xdrlib` module. If configuration fails with Python import errors, use a compatible Cygwin Python interpreter, preferably Python 3.12 for this older PETSc release, if available.

```bash
python3 --version
```

With Python 3.12 installed, you can create and activate a dedicated environment:

```bash
python3.12 -m venv "$HOME/petsc-python312"
source "$HOME/petsc-python312/bin/activate"
python3 --version
```

Keep that environment active during configuration and the PETSc build. The configure commands below explicitly invoke `python3`. Do not replace Windows or Cygwin's system Python installation.

### A. Optimized PETSc without MKL

This configuration uses the Intel native Windows compilers and downloads the Fortran BLAS/LAPACK implementation.

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-oneAPI-opt \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --download-fblaslapack=1 \
  COPTFLAGS="-O3" \
  CXXOPTFLAGS="-O3" \
  FOPTFLAGS="-O3"

export PETSC_ARCH=nompi-oneAPI-opt
```

PETSc's documented Windows configuration uses `icx` for both C and C++ here. PETSc selects its native Windows compiler wrappers automatically. The static library option is important because native Windows `ifx` PETSc builds require it.

### B. Optimized PETSc with Intel MKL

This is an alternative to Configuration A, not an additional step. Install the Intel MKL development libraries and ensure that the oneAPI command prompt was initialized.

PETSc can attempt to discover MKL from its installation directory using `--with-blaslapack-dir`. For greater control over the selected interface and threading layer, you can instead specify the MKL libraries explicitly.

The following configuration template selects static, sequential MKL with the conventional LP64 BLAS/LAPACK interface. It assumes the MKL libraries are installed under the oneAPI `mkl/latest/lib` directory.

To avoid spaces in configure paths on Windows, first identify the MKL library directory using Cygwin's path conversion:

```bash
echo "$MKLROOT"

MKL_LIB="$(cygpath -u "$(cygpath -ms "$MKLROOT")")/lib"
ls "$MKL_LIB"/mkl_intel_lp64.lib
ls "$MKL_LIB"/mkl_sequential.lib
ls "$MKL_LIB"/mkl_core.lib
```

If `MKLROOT` is not defined, use the actual installed MKL directory. Some older installations use a `lib/intel64` subdirectory. Verify that the displayed paths are correct and, if possible, contain no spaces.

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-mkl-oneAPI-opt \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-blaslapack-lib="-L$MKL_LIB mkl_intel_lp64.lib mkl_sequential.lib mkl_core.lib" \
  COPTFLAGS="-O3" \
  CXXOPTFLAGS="-O3" \
  FOPTFLAGS="-O3"

export PETSC_ARCH=nompi-mkl-oneAPI-opt
```

This explicit sequential MKL configuration is a recommended template; PETSc's MKL detection and Windows path handling can vary with the installed versions. Check the configuration summary, PETSc's generated library list, and the test results before proceeding.

If the explicit library specification is not accepted by your PETSc version, try `--with-blaslapack-dir` pointing to the MKL installation root (in Cygwin path notation), in place of the entire `--with-blaslapack-lib` option. Inspect the resulting link line to determine which MKL libraries were selected.

The linked MKL libraries in Visual Studio must match the actual PETSc configuration. Do not combine sequential and threaded MKL libraries, or static and DLL import versions of the same implementation.

### C. Optional PETSc debugging build

Most users should choose an optimized PETSc library. However, developers investigating PETSc interface or memory errors may want a separate debug architecture:

```bash
cd "$PETSC_DIR"

python3 ./configure \
  PETSC_ARCH=nompi-oneAPI-dbg \
  --with-cc=icx \
  --with-cxx=icx \
  --with-fc=ifx \
  --with-mpi=0 \
  --with-debugging=1 \
  --with-shared-libraries=0 \
  --download-fblaslapack=1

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
| `COPTFLAGS`, `CXXOPTFLAGS`, `FOPTFLAGS` | Compiler optimization flags. |
| `PETSC_ARCH` | Unique name of this PETSc build. |

The default PETSc real, double-precision scalar type and 32-bit PETSc integer indices are appropriate for the conventional CrunchFlow build.

The `-O3` settings are general optimized defaults. Experienced users building for their own hardware may add a supported processor-specific option, such as `-arch:HASWELL` or an appropriate newer architecture, after verifying compiler support and regression results. Use a distinct architecture name for these builds. Avoid processor-specific instructions beyond your intended target hardware when creating a distributable executable.

### Build and verify PETSc

Once the selected configuration succeeds, follow the commands printed by PETSc:

```bash
cd "$PETSC_DIR"

echo "$PETSC_DIR"
echo "$PETSC_ARCH"

make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" all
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
| `PETSC_DIR` | `C:\software\petsc` |
| `PETSC_ARCH` | `nompi-oneAPI-opt` |

For Configuration B, set `PETSC_ARCH` to `nompi-mkl-oneAPI-opt` instead. For an existing PETSc installation, use its actual architecture name. Do not include quotes or trailing whitespace in these values.

Make sure the oneAPI installation path matches your actual installation. For example, a local PETSc build might use `nompi-oneAPI-arrowlake-s-mkl`, which must match the actual directory containing the generated modules and libraries.

Restart Visual Studio and open a fresh terminal after changing Windows environment variables. A complete Windows restart is normally unnecessary.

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
```

If you have already cloned the source, use that checkout.

Open the solution in:

```text
CrunchTope\Windows\CrunchTope.sln
```

The repository includes a Visual Studio Intel Fortran project file, `CrunchTope.vfproj`, with the list of source files and compiler/linker settings. Use this existing project rather than creating a new one from scratch.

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
| Command | The executable built by the selected configuration; use `$(TargetPath)` if supported by the Intel Fortran property page, or browse to the actual executable. |
| Command Arguments | Leave blank unless a specific run requires arguments. |
| Working Directory | Full path to the CrunchFlow exercise or simulation directory. |
| Environment | `MKL_NUM_THREADS=1` if using a threaded MKL configuration. Otherwise leave blank unless additional runtime settings are needed. |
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

A single thread has performed well in serial CrunchFlow benchmarks when threaded MKL was linked. The recommended explicit sequential MKL build does not need this option. Higher thread counts can be tested on individual problems.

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

This setting belongs under **Fortran > General > Additional Include Directories**, not Linker. These are directories searched for Fortran modules and include files at compile time.

The following PETSc entries are a conservative starting point for the supplied CrunchFlow project:

```text
$(OUTDIR)
$(PETSC_DIR)
$(PETSC_DIR)\$(PETSC_ARCH)\include
$(PETSC_DIR)\include
$(PETSC_DIR)\include\petsc
$(PETSC_DIR)\include\petsc\finclude
$(PETSC_DIR)\include\petsc\mpiuni
```

The two essential PETSc include roots are the architecture-specific `include` directory (containing generated PETSc files and Fortran modules) and the main PETSc `include` directory. `$(OUTDIR)` locates generated CrunchFlow module files. The PETSc subdirectory entries retain compatibility with existing include conventions; some may be redundant.

The original project also contained additional paths. They should be treated as follows:

| Existing entry | Recommendation |
| --- | --- |
| `$(PETSC_DIR)\$(PETSC_ARCH)\lib\petsc\conf` | Contains build configuration files. Keep as an include directory only if a source file or custom build step explicitly includes a file from it. |
| `$(PETSC_DIR)\lib\petsc\conf` | Same: not ordinarily a Fortran include directory. |
| `$(PETSC_DIR)\$(PETSC_ARCH)\lib` | Remove from Fortran include paths; this belongs in Linker > General. |
| `$(I_MPI_ONEAPI_ROOT)\lib\release` | Remove from Fortran include paths; library directory only if building with actual Intel MPI. |
| `$(I_MPI_ONEAPI_ROOT)\include` | Include only if building with actual Intel MPI and the directory exists. |
| `$(ONEAPI_ROOT)\mkl\2022.1.0\lib\intel64` | Remove. It is an obsolete version-specific library directory, not an include directory. |

The recommended serial PETSc build uses the internal MPI compatibility layer, so Intel MPI headers are normally unnecessary. MKL header directories are only needed if CrunchFlow directly uses MKL include files; the PETSc BLAS/LAPACK link dependency alone does not require them. Avoid adding an ILP64 header path to an LP64 build.

Use **Edit** to enter these directories one per line. Visual Studio will separate directory entries appropriately. Before removing paths from an already working project, clean and rebuild to verify that the required module and include searches are retained.

### Fortran > Preprocessor

Set **Preprocess Source File** to **Yes (/fpp)**. This is necessary for preprocessing the PETSc Fortran include directives in CrunchFlow.

### Fortran > Floating Point

Use consistent floating-point settings in Debug and Release where possible:

| Property | Recommended starting value |
| --- | --- |
| Floating-Point Exception Handling | `/fpe:0` (abort on invalid operations, division by zero, and overflow). |
| Floating-Point Model | Precise (`/fp:precise`). |
| Other floating-point options | Leave at supported compiler/project defaults unless deliberately testing a change. |

For CrunchFlow, a precise floating-point model is preferable to aggressive fast-math assumptions, especially for sensitive geochemical equilibrium and kinetic calculations.

The Visual Studio description of `/fpe:0` mentions underflow being set to zero; the effective underflow behavior also depends on the floating-point model and flush-to-zero settings. The existing optimized project has used `/Qftz-` with `/fp:precise` to avoid explicitly requesting flush-to-zero. Retest numerical results if changing these flags.

The production project may also have processor-specific optimization such as `/arch:HASWELL` and explicit fused multiply-add (`/Qfma`) settings. These can be useful on compatible processors but should not be required for a general installation. Compiler optimizations, floating-point contraction, and library changes can alter small numerical rounding differences and Newton iteration counts. Benchmark before adopting them for a general release.

### Fortran > Runtime

During code development, enable appropriate diagnostic checks, especially **Check Array and String Bounds** (`/check:bounds`, or its equivalent property setting). Use a Debug build with debug information and traceback support.

For production simulations, disable expensive runtime checking after verifying correctness. Do not use memory initialization options as a substitute for explicitly initializing variables in source code.

### Fortran > Libraries

Decide how MKL is linked before changing the automatic MKL option:

- For a PETSc build with downloaded BLAS/LAPACK, leave automatic MKL linking disabled.
- For an explicit MKL link list in the Linker settings below, leave automatic MKL linking disabled to avoid adding a conflicting implementation.
- Alternatively, for a PETSc configuration using compatible MKL libraries, use the compiler's **Use Intel Math Kernel Library** option to select the appropriate sequential or parallel mode, but do not duplicate or conflict with that choice in the manual link list.

For a manual MKL link, the interface (LP64 in these examples), library type, and threading mode must match the PETSc build.

Also check that the runtime-library options are compatible with PETSc and the other native libraries. Do not change the runtime selection or ignore default libraries just to suppress a linker error.

### Linker > General

Under **Additional Library Directories**, enter:

```text
$(OUTDIR)
$(PETSC_DIR)\$(PETSC_ARCH)\lib
$(ONEAPI_ROOT)\mpi\latest\lib
$(ONEAPI_ROOT)\mkl\latest\lib
```

This is the simplified directory list from the working Windows development configuration. However, the last two entries are conditional:

- Retain the Intel MPI library directory only when an actual Intel MPI dependency is required. It is not normally needed with `--with-mpi=0`.
- Retain the MKL library directory only for a build that uses MKL.
- If an Intel runtime library is not located automatically through the initialized compiler environment, add only its actual library directory as needed.

For the basic non-MKL, non-MPI build, the first two entries are normally sufficient apart from standard compiler and SDK library paths. Do not put PETSc include directories, `petsc\conf` directories, or compiler header directories in the linker library search list.

Set **Enable Incremental Linking** to:

| Configuration | Recommended setting |
| --- | --- |
| Debug | Yes |
| Release | No |

A Release build should still be recognized as up to date when no inputs have changed. Non-incremental linking does not mean that Visual Studio must relink on every build.

### Linker > Input

Under **Additional Dependencies**, enter the space-separated names of the libraries required by the selected PETSc build. Use PETSc's generated library list from Section 4 as the reference.

The following common Windows libraries have been used in the existing CrunchFlow project:

```text
libpetsc.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib
```

The Windows SDK and compiler may already supply some standard system libraries automatically. Other system libraries may be needed depending on the PETSc configuration.

**A. Without MKL:** add the actual downloaded BLAS/LAPACK library files required by your PETSc build, in addition to `libpetsc.lib` and the necessary Windows system/runtime libraries. Look for the library filenames in `$(PETSC_DIR)\$(PETSC_ARCH)\lib` and in `BLASLAPACK_LIB` / `PETSC_EXTERNAL_LIB_BASIC` in `petscvariables`. Do not add MKL simply because a different CrunchFlow configuration used it.

For example, if the downloaded Fortran libraries in your PETSc build are named `libflapack.lib` and `libfblas.lib`, a starting list is:

```text
libpetsc.lib libflapack.lib libfblas.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib
```

Verify those filenames and any additional dependencies against the actual PETSc build before using this example.

**B. With sequential MKL (static LP64):** the recommended manual library list for an ordinary serial build is:

```text
libpetsc.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib mkl_intel_lp64.lib mkl_sequential.lib mkl_core.lib
```

**C. With threaded MKL (static LP64):** for an existing PETSc build deliberately using Intel's OpenMP-based MKL threading layer, use:

```text
libpetsc.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib mkl_intel_lp64.lib mkl_intel_thread.lib mkl_core.lib libiomp5md.lib
```

Set `MKL_NUM_THREADS=1` in the launch environment as a starting point for serial CrunchFlow if using this threaded MKL build.

If the PETSc build uses MKL DLL import libraries instead of static MKL libraries, use the corresponding import libraries identified by PETSc, with their required DLLs available at runtime.

#### Existing working project: reference and cleanup

The development project used the following full list:

```text
libpetsc.lib impi.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib mkl_intel_thread.lib libiomp5md.lib mkl_intel_lp64.lib mkl_sequential.lib mkl_core.lib
```

This list is recorded for reference, not as a universal recommendation. It includes both a threaded and a sequential MKL library. Intel recommends selecting **one interface library, one threading layer, and the computational library**. A clean serial build should not normally need `impi.lib`, because PETSc was configured with `--with-mpi=0`.

- Keep `impi.lib` only if a verified dependency on Intel MPI exists, for example when using a PETSc build with real Intel MPI support.
- Choose either `mkl_sequential.lib` or `mkl_intel_thread.lib`, not both.
- Keep `libiomp5md.lib` when linked threaded MKL or another OpenMP-dependent library requires it.
- Preserve the library names, ordering, and runtime dependencies required by the actual PETSc installation.

When cleaning up a previously successful build, make changes incrementally, perform a clean build, and rerun representative CrunchFlow exercises.

Use a single clean, space-separated list in Additional Dependencies. Avoid trailing newlines or other unnecessary separators in manually edited project XML. In December 2026, the Release project stopped unnecessarily relinking and embedding its manifest after the solution configuration and linker search paths/dependency formatting were corrected. The exact triggering setting was not isolated; turning Incremental Linking back to No did not reintroduce the problem.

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

Increasing the stack reservation to 64 MiB resolved this problem in a 30 × 40 reactive-transport simulation. The reserve size is virtual address space and is not the same as the amount of physical RAM installed or immediately committed. Persistent stack errors should still be investigated for large automatic arrays, unexpected recursion, or other memory problems.

Set **Subsystem** to **Console**.

### Linker > Debugging

Enable **Generate Debug Information** for the Debug build. It may also be retained for Release, particularly for diagnosing problems in optimized code. Source-level debugging of Release additionally requires suitable compiler-generated debug information.

### Manifest settings

Keep normal Visual Studio manifest generation and embedding enabled, using the project defaults. There is no reason to disable these settings to avoid unnecessary relinking.

After a successful build, a second **Build Solution** without modifying files should report the project as up to date. If Visual Studio repeatedly links and embeds the manifest:

1. Confirm that Configuration Manager correctly maps the active solution to the corresponding x64 project configuration.
2. Verify the PETSc library and object files are not changing between builds.
3. Check Additional Library Directories for obsolete or unnecessary paths.
4. Check Additional Dependencies for malformed entries and trailing whitespace.
5. Clean and rebuild, then test a second ordinary Build Solution.

A one-time manifest embedding error reporting that a file has a user-mapped section open can also occur when another process has the executable open. Stop the debugging session if necessary, close any running copy, and retry. If the problem persists, use a tool such as [Microsoft Process Explorer](https://learn.microsoft.com/en-us/sysinternals/downloads/process-explorer) to identify the process holding the file. Do not conclude that the manifest itself is unnecessary.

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

The resulting executable is normally located under:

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

For a threaded MKL configuration:

```powershell
$env:MKL_NUM_THREADS = "1"
```

For the sequential MKL configuration this variable is not needed.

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
- [Intel oneAPI Toolkit](https://www.intel.com/content/www/us/en/developer/tools/oneapi/oneapi-toolkit.html)
- [Intel oneMKL Windows developer guide](https://www.intel.com/content/www/us/en/docs/onemkl/developer-guide-windows/)
- [Microsoft Visual Studio](https://visualstudio.microsoft.com/downloads/)
- [Microsoft linker stack reservation option](https://learn.microsoft.com/en-us/cpp/build/reference/stack-stack-allocations)
