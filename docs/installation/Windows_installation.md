# Instructions for building PETSc and CrunchFlow on Windows

## Install Microsoft Visual Studio with Fortran compilers

We recommend to use Microsoft Visual Studio Community 2026 to build CrunchFlow on Windows. You can install Microsoft Visual Studio Community 2026 from the [link](https://visualstudio.microsoft.com/downloads/). When installing it, select "Python development" and "Desktop development with C++".

For Fortran compilers, we need to install [Intel oneAPI Toolkit](https://www.intel.com/content/www/us/en/developer/tools/oneapi/oneapi-toolkit.html. The Fortran compiler is now bundled with the oneAPI Toolkkit. This should be installed after Visual Studio Community, and make sure that oneAPI is integrated with the Microsoft Visual Studio. If you ever installed the software in the past, we recommend to fully uninstall them because different versions may conflict each other.

## Versions

The following instructions assume the following versions:

-   VisualStudio: Visual Studio Community 2026 18.12.1
-   Intel oneAPI Toolkit: 2026.2.1 
-   PETSc: 3.21.0 (in "C:\\software\\PETSc")

### PETSc version warning

Currently, the latest version of PETSc (ver. 3.26.0) is not compatible with CrunchFlow. We recommend using version 3.21.6.

Use this git command to install the older version of PETSC. Normally we would use "...petsc.git petsc", but since you may have an existing petsc folder, Git-Baby will not overwrite it:

```
git clone --branch v3.21.6 https://gitlab.com/petsc/petsc.git petsc_NewInstall
```

## Test your first Fortran Program

Once you install Microsoft Visual Studio and Intel oneAPI, create a new Visual Studio project to confirm a Fortran option is available (you can see "Fortran" in "Empty Project" for example) and run a simple Fortran program. You can add a Fortran file by selecting "Add New Item" in "Project". The name of the file can be "test.F90". Copy and paste the codes below to the file:

```
program main      
print *, "Hello, World!"
read(*,*)
end program main
```

Then, build it by selecting "Build Solution" in "Build". You can also test it by pressing 'F5' or selecting 'Start Debugging' in 'Debug' and you can see 'Hello, World!' on the screen. However, if you try to run the executable, which is 'C:\\Users{your_user_name}\\source\\repos\\Console1\\Console1\\x64\\Debug\\Console1.exe' for example, your computer may not find "libifcoremdd.dll" file. We will fix this problem after installing PETSc by setting appropriate paths for the environmental variables.

## Building PETSc on Windows

Since the configure scripts for PETSc really work well only with UNIX or Linux type systems, our recommended approach is to Cygwin (our instruction here is based on "Native Microsoft/Intel Windows Compilers" in the PETSc documentation on [Microsoft Windows Installation](https://petsc.org/main/install/windows/)).

### Install Cygwin

When installing Cygwin from the link 

```
https://www.cygwin.com/
```
make sure you also get the following Cygwin components (use Search to find these within the Cygwin Installer):

-   Python3
-   make (Gnu Make within the Devel package)
-   git

### Remove Cygwin link.exe

Next, we need to remove Cygwin link.exe to avoid conflict with the Intel ifort compiler. In a Cygwin BASH shell (search on your Windows machine and you can find "Cygwin64 Terminal"), type the following command:

```
mv /usr/bin/link.exe /usr/bin/link-cygwin.exe`
```

### Install PETSc

It turns out that much of the difficulty in getting PETSc to build easily is due to the failure to find the right Environmental Variables and compilers in the Cygwin BASH shell. The key is to set the Environment Variables needed by oneAPI within a Windows command window.  The easiest way to do this is to search for the app: "Intel oneAPI Command prompt" in the Start menu.  Opening this app will launch a Command window with all of the Intel oneAPI Environment Variables set (you should see these Enviornment Variables echoed when the Command window opens). Then the real trick is to launch a Cygwin (UNIX) terminal **from the Windows Command window**:

```
C:\cygwin64\bin\mintty.exe -
```

This launches a bash shell in the Cygwin Unix environment. If everything has worked correctly, the Cygwin bash shell should have inherited the Environment Variable settings. You can test this by running the following commands within the same Cygwin terminal from a directory other than the one actually containing the files so as to test whether the compilers are in the system search paths from the Cygwin terminal just opened:

`which icx`

and

`which ifx`

The location of these compilers should be echoed, if not, the paths have not been set correctly. If they are not echoed (i.e., you get a message like “No ifx found in …”,), then you will need to add the location of these files to the environmental variables of your machine manually. 

Then, change directories to where you want to install PETSc, usually something like (note that we use the '/cygdrive/c' address rather than 'C:\\software') when in the Cygwin terminal):

```
cd /cygdrive/c/software
```

If the directory does not exist, you can create it by

`mkdir software`

after moving to '/cygdrive/c' directory.

Next, install PETSc on your machine. 

```
git clone --branch v3.21.6 https://gitlab.com/petsc/petsc.git petsc_NewInstall
```

At this point, you can change the name of the directory from to "petsc". Then, we set a variable `PETSC_DIR`(after moving (cd) to the "petsc" directory) by

```
cd petsc 
export PETSC_DIR=$PWD
```
Or if you prefer something closer to plain English, you can give the command:

```
export PETSC_DIR=/cygdrive/c/software/petsc
```

### Configure PETSc

You can confugure PETSc in the same Cygwin terminal. You can configure PETSc with or without MPI depending on the configuration options you give. Inside the PETSc folder, run the script below to configure the PETSc. The value set for PETSC_ARCH will override what is set elsewhere (e.g., in Windows Environment Variables, or in .bashrc). One can create as many PETSC_ARCH as needed, since each configure build will create a separate directory with that name. The user can then switch between these various PETSC_ARCH options, using either the Windows Environment Variable setting for PETSC_ARCH, or in the user .bashrc profile.

Since CrunchFlow is not currently setup for parallel computation, we recommend building without MPI (i.e., the "--with-mpi=0" option). 

### Configure PETSc without MPI

Before configuring PETSc without MPI, run the following command:

```
export PETSC_ARCH=oneAPI-noMPI-opt
```

And then, run the command below to get a Debug version of PETSC:

```
./configure PETSC_ARCH=oneAPI-noMPI-opt \
--with-cc=/cygdrive/c/software/petsc/lib/petsc/bin/win32fe/win32fe_icx \
--with-fc=/cygdrive/c/software/petsc/lib/petsc/bin/win32fe/win32fe_ifx \
--with-cxx=0 \
--with-mpi=0 \
--download-fblaslapack \
--with-debugging=1 \
--with-shared-libraries=0 
```
If you are not into debugging PETSC (not recommended for Earth and Environmental Scientists), then just go for the optimized build of PETSc (the difference here is the "--with-debugging=0").

```
./configure PETSC_ARCH=oneAPI-noMPI-opt \
--with-cc=/cygdrive/c/software/petsc/lib/petsc/bin/win32fe/win32fe_icx \
--with-fc=/cygdrive/c/software/petsc/lib/petsc/bin/win32fe/win32fe_ifx \
--with-cxx=0 \
--with-mpi=0 \
--download-fblaslapack \
--with-debugging=0 \
--with-shared-libraries=0 
```

### Build PETSc libraries

Follow the directions you get after the build, such as

```
make PETSC_DIR=/cygdrive/c/software/petsc PETSC_ARCH=oneAPI-noMPI-opt all
```

Then, check the build by

```
make PETSC_DIR=/cygdrive/c/software/petsc PETSC_ARCH=oneAPI-noMPI-opt check
```

Once done, you can now use PETSc on Windows! Let's check it with Visual Studio. Restart your comptuer before testing it.

## Configure Microsoft Visual Studio and Environment Variables to build CrunchFlow

While you installed PETSc into your Windows machine, we have to modify the Microsoft Visual Studio and Environment Variables to be able to build CrunchFlow.

### Add Environment Variables

We need to add appropriate paths to the system Environment Variables. First, we add the following system Environment Variables by going to Settings:

```
ONEAPI_ROOT: C:\Program Files (x86)\Intel\oneAPI
PETSC_ARCH: oneAPI-noMPI-opt     
PETSC_DIR: C:\software\petsc
```

Similarly, add the following paths to the "Path" in the system Enviroment Variables.

```
C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin
```

Typically, "latest" works here and you do not need to mention the specific release of the oneAPI software.

At this point, you can test running the executable file of the "Hello, world!" program.

### Configure Miscrosoft Visual Studio Project file

Next we prepare to build CrunchFlow on your computer. If you just create a Visual Studio project yourself and try to build CrunchFlow, it would not work because Visual Studio does not know the path to PETSc! To fix this, we need to change the Visual Studio setting. By right clicking the Visual Studio Project, and selecting property, you can change the setting. If you use the Visual Studio project file from the Github repository of CrunchFlow, the following setting was already done.

Under the dropdown in Visual Studio Project you should see at the bottom *CrunchTope Properties*. Opening this tab, you should see *Configuration Properties*. Navigate to *Fortran General* and you will see the option to edit 
*Additional Include Directories*:

```
$(OUTDIR)
$(PETSC_DIR)
$(PETSC_DIR)\$(PETSC_ARCH)\lib\petsc\conf
$(PETSC_DIR)\$(PETSC_ARCH)\include
$(PETSC_DIR)\include\petsc\flinclude
$(PETSC_DIR)\lib\petsc\conf
$(PETSC_DIR)\include\
$(PETSC_DIR)\include\petsc
$(PETSC_DIR)\$(PETSC_ARCH)\lib
$(ONEAPI_ROOT)\mpi\latest\include
$(ONEAPI_ROOT)\mpi\latest\lib
$(ONEAPI_ROOT)\mpi\latest\include\mpi
..\
```

Then you can set the level of optimization and debugging (recommended to start, or any time debugging is desired, e.g., for use of "Run to Cursor") with *Debug Information Format* and *Optimization* to set the desired Debug and Optimization levels.

Then, *Preprocessor*, select Preprocess Source File and choose "Yes (/fpp)" This is necessary for compiling the PETSc instructions included in the dominantly Fortran CrunchFlow. During the Debugging stage, you can select
*Runtime* and then *Check Array and String Bounds* to trap various subscripting errors.  This takes up time, so be sure to turn this off when you are ready to run optimized code. 

Then under *Linker General* add these paths to *Additional Library Directories*:

```
$(OUTDIR)
$(PETSC_DIR)
$(PETSC_DIR)\$(PETSC_ARCH)\lib\petsc\conf
$(PETSC_DIR)\$(PETSC_ARCH)\include
$(PETSC_DIR)\include\petsc\flinclude
$(PETSC_DIR)\lib\petsc\conf
$(PETSC_DIR)\include\
$(PETSC_DIR)\include\petsc
$(PETSC_DIR)\include\petsc\mpiuni
$(PETSC_DIR)\$(PETSC_ARCH)\lib
$(ONEAPI_ROOT)\mpi\latest\include
$(ONEAPI_ROOT)\mpi\latest\lib
$(ONEAPI_ROOT)\mpi\latest\include\mpi
..\
```
Under *Linker Input* add these *Additional Dependencies*: 

```
libpetsc.lib impi.lib Advapi32.lib Gdi32.lib User32.lib Kernel32.lib Ws2_32.lib mkl_intel_thread.lib libiomp5md.lib
```

## Build CrunchFlow on Windows

### Install CrunchFlow from Github

Finally, you are ready to build CrunchFlow. First, you install CrunchFlow from the [Github repository](https://github.com/CISteefel/CrunchTope/). You can use the "Gitbash" terminal (you can get it by installing Git with Cygwin).  Best is to run "git clone" from your Cygwin terminal:

```
git clone https://github.com/CISteefel/CrunchTope.git
```

Then, you should be able to see "CrunchTope" directory on your computer.

### Build CrunchFlow with Visual Studio

You can use the Visual Studio Project file in the CrunchTope directory you just installed to build CrunchFlow. Open it and first select "clean solution" in "Build" and then select "Build Solution" in "Build". This may work directly to the extent that your own folders/directories are mentioned (hopefully nothing from "CISteefel"). If everything was set correctly, you should be able to see something like:


`CrunchTope - 0 error(s), 1 warning(s)
========== Build: 1 succeeded, 0 failed, 0 up-to-date, 0 skipped ==========
`

Then, you can get the executable file built by Microsoft Visual Studio in "C:\\Users{location_of_CrunchFlow}\\CrunchTope\\x64\\Debug" or in "C:\\Users{location_of_CrunchFlow}\\CrunchTope\\x64\\Release". You can test the executable by copying the executable to one of the exercise problems in "C:\\Users{location_of_CrunchFlow}\\CrunchTope\\Exercises".

### Running CrunchFlow exercises

It is highly recommended to run as many of the exercises in the Repo from GitHub as you can.  There are example problems in advection, diffusion, multicomponent diffusion, transverse dispersion with multicomponent diffusion (Rolle et al., 2009, with a benchmark resolution to be found in Rasouli et al, 2015), surface complexation (PHREEQC Example 8) and ion exchange (Hanford ion exchange, see Steefel et al., 2004), isotopic exchange, CO<sub>2</sub> attack on concrete, microbial sulfur, and 2D reaction-induced porosity and permeability change from Xie et al (2015). 

Then there are a suite of Richards flow examples provided by Toshi Bandai (Exercises 13 through 16). The latest addition using Richards flow is the ARD-Benchmarks based on Mayer et al (2015). Here we show an exact match with the analytical solution for gas diffusion (lvl0), and three different reactive transport levels (lvl1, lvl2, lvl3) where CrunchFlow goes *mano a mano* with PFLOTRAN (and ToughReact).

Here is the lvl0 benchmark on gas diffusion:

![alt text](ard_level0_o2_saturation_0700.png)

Here is the lvl1 comparison, with pyrite the only reactive phase:

![alt text](ard_level1_10yr_latest_crunchflow_vs_pflotran.png)

Here is lvl2 with minerals like calcite and gibbsite added, as well as gypsum, ferrihydrite, and jarosite:

![alt text](ard_level2_10yr_reversible_secondary_vs_pflotran.png)