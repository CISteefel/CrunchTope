# Instructions for building PETSc and CrunchFlow on Linux and UNIX

## Choose to build on a Linux (native or WSL-Ubuntu virtual) machine, or on UNIX (Mac)

First, install the free Intel oneAPI software on your Linux or UNIX machine.  If you are running WSL with Ubuntu as a virtual desktop on your Windows machine, this will function like a true native Linux machine would. 

 If on Windows, go to the *Start Menu* and search for *wsl* and click on the down arrow and select *Ubuntu* (4th entry down below Windows Powershell).  After this, *WSL-Ubuntu* we treat it like a native Linux machine.


### Install Intel oneAPI compilers (for Linux only)

Go to the Intel oneAPI website and download the compilers from:

```
https://www.intel.com/content/www/us/en/docs/oneapi-toolkit/installation-guide-linux/latest/overview.html
```
Once the compilers have been installed (this should be in /opt/intel/oneapi/), you will need to set the Environment Variables with:

```
source /opt/intel/oneapi/setvars.sh
```

This should set ALL of the Environment Variables you need to build PETSC and CrunchFlow:

:: initializing oneAPI environment ...  
   -bash: BASH_VERSION = 5.2.21(1)-release  
   args: Using "$@" for setvars.sh arguments:  
:: advisor -- latest  
:: ccl -- latest  
:: compiler -- latest  
:: dal -- latest  
:: debugger -- latest  
:: dev-utilities -- latest  
:: dnnl -- latest  
:: dpcpp-ct -- latest  
:: dpl -- latest  
:: ipp -- latest  
:: ippcp -- latest  
:: ishmem -- latest  
:: mkl -- latest  
:: mpi -- latest  
:: tbb -- latest  
:: umf -- latest  
:: vtune -- latest  
:: oneAPI environment initialized ::

### Install gcc and gfortran on Linux or Mac

The Intel oneAPI compilers do not work on the Mac, so you will need to use gcc and gfortran on this OS. But you can also use gcc and gfortran on Linux, which seems to be creating significantly faster executables than it did in the past.  Even in some cases performing better than the Intel oneAPI compilers.  

Make sure you have gcc and gfortran installed--these may or may not be there depending on the latest Mac OS, but typically one can easily use the *HomeBrew* package manager (navigate to https://brew.sh/) to do install these if they are not there.


### Install PETSc

Installing PETSC and CrunchFlow on Linux or Unix platforms is **much** easier than on Windows. On Linux (e.g., Ubuntu), verify that the latest Intel oneAPI compilers are there and findable within any directory (this will be after running "source /opt/intel/oneapi/setvars.sh"). You can test this by running the following commands from your Linux or Unix terminal from a directory other than the one actually containing the files so as to test whether the compilers are in the system search paths:

`which icx`

and

`which ifx`

The location of these compilers should be echoed:

`
/opt/intel/oneapi/compiler/2025.3/bin/ifx  
/opt/intel/oneapi/compiler/2025.3/bin/icx
`

If not, the paths have not been set correctly. 

Then, change directories to where you want to install PETSc, usually something like:

`
/home/<username>
`

or within

`/home/<username>/software`

Next, install PETSc on your machine in the desired location (a directory where you as a user have full permissions)

```
git clone --branch v3.21.6 https://gitlab.com/petsc/petsc.git petsc
```

Then, we set a variable `PETSC_DIR` after moving (cd) to the "petsc" directory by

```
cd petsc 
export PETSC_DIR=$PWD
```

Or if you prefer something closer to plain English, you give the command:

```
export PETSC_DIR=/cygdrive/c/software/petsc
```
within the terminal where you will build PETSC and CrunchFlow.

### Configure PETSc

You can configure PETSc with or without MPI depending on the configuration options you give. Inside the PETSc directory, run the script below to configure PETSc. The value set for PETSC_ARCH will override what is set elsewhere (e.g., in .bashrc). One can create as many PETSC_ARCH as needed, since each configure build will create a separate directory with that name. The user can then switch between these various PETSC_ARCH options, by running the command within the terminal window where the build will occur:

``` 
export PETSC_ARCH=<petsc_arch_name>
```

Since CrunchFlow is not currently setup for parallel computation, we recommend building without MPI (i.e., the "--with-mpi=0" option). 

### Configure PETSc without MPI

Before configuring PETSc without MPI, run the following commands:

Or set all of the Environment Variables for Intel oneAPI on Linux and Unix. This should link to the MKL libraries, which are about 25% faster (see MKLROOT line below). This is defined when you run setvars.sh for intel/oneapi.

```
export CrunchTope_DIR=/home/cisteefel/CrunchTope/Source
export PETSC_DIR=/home/cisteefel/petsc
export PETSC_ARCH= nompi-mkl-oneapi-host

```

And then, run the command below to get a Debug version of PETSC using **Intel oneAPI ifx**:

```
./configure PETSC_ARCH=nompi-mkl-oneapi-host \
--with-cc=icx \
  --with-fc=ifx \
  --with-cxx=icx \
  --with-mpi=0 \
  --with-blaslapack-dir=${MKLROOT} \
  COPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost" \
  --with-debugging=1 \
  --with-shared-libraries=0

```

If you are not into debugging PETSC (not recommended for Earth and Environmental scientists), then go for the optimized build of PETSc (the difference here is the "--with-debugging=0").

```
./configure PETSC_ARCH=nompi-mkl-oneapi-host \
  --with-cc=icx \
  --with-fc=ifx \
  --with-cxx=icx \
  --with-mpi=0 \
  --with-blaslapack-dir=${MKLROOT} \
  COPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost" \
  --with-debugging=0 \
  --with-shared-libraries=0
```

If you do not want the faster MKL libraries, you can stick with downloading BLAS and LAPACK...

```
./configure PETSC_ARCH=nompi-mkl-oneapi-host \
  --with-cc=icx \
  --with-fc=ifx \
  --with-cxx=icx \
  --with-mpi=0 \
  --download-fblaslapack=1 \
  COPTFLAGS="-O3 -xHost" \
  FOPTFLAGS="-O3 -xHost" \
  --with-debugging=0 \
  --with-shared-libraries=0
```

To get the maximum performance (so far), it seems best to set MKL = 1:

```
MKL_NUM_THREADS=1  CrunchTope
```

or just set the Environment Variable in Linux:

```
export MKL_NUM_THREADS=1
```

followed by running CrunchTope from the command line (same terminal).

For **gfortran** on Linux after installation of the Intel oneAPI libraries, use:

```
python ./configure \
  PETSC_ARCH=nompi-mkl-gnu-host \
  --with-cc=gcc \
  --with-cxx=g++ \
  --with-fc=gfortran \
  --with-mpi=0 \
  --with-debugging=0 \
  --with-shared-libraries=0 \
  --with-blaslapack-lib="[$MKLROOT/lib/libmkl_gf_lp64.so,$MKLROOT/lib/libmkl_sequential.so,$MKLROOT/lib/libmkl_core.so,-lpthread,-lm,-ldl]" \
  COPTFLAGS="-O3 -march=native" \
  CXXOPTFLAGS="-O3 -march=native" \
  FOPTFLAGS="-O3 -march=native"
```

or if you cannot access the MKL libraries, or you are on a Mac, then download BLAS and LAPACK:

```
./configure \
--with-cc=gcc \
--with-cxx=g++ \
--with-fc=gfortran \
--with-mpi=0 \
--with-debugging=0 \
--with-shared-libraries=0 \
--download-fblaslapack=1 \
COPTFLAGS='-O3 -march=native -mtune=native' \
CXXOPTFLAGS='-O3 -march=native -mtune=native' \
FOPTFLAGS='-O3 -march=native -mtune=native'
PETSC_ARCH=gnu-FullOpt

```

### Build PETSc libraries

Follow the directions you get after the Configure step, such as

```
make PETSC_DIR=/cygdrive/c/software/petsc PETSC_ARCH=oneAPI-noMPI-opt all
```

Then, check the build by

```
make PETSC_DIR=/cygdrive/c/software/petsc PETSC_ARCH=oneAPI-noMPI-opt check
```

Once done, you can use PETSc on your Linux or Unix machine.

## Environment Variables for gcc and gfortran (Linux or Mac)

To build PETSC with gcc and gfortran, start by setting the Environment Variables for gfortran and gcc. 

```
export CrunchTope_DIR=/home/<username>/CrunchTope-gfortran/
export PETSC_DIR=/home/<username>/petsc
export PETSC_ARCH=gnu-opt
```

Then use the following configure.py script:

./configure \
--with-cc=gcc \
--with-cxx=g++ \
--with-fc=gfortran \
--with-mpi=0 \
--with-debugging=0 \
--with-shared-libraries=0 \
--download-fblaslapack=1 \
COPTFLAGS='-O3 -march=native -mtune=native' \
CXXOPTFLAGS='-O3 -march=native -mtune=native' \
FOPTFLAGS='-O3 -march=native -mtune=native'
PETSC_ARCH=gnu-FullOpt

## Building CrunchFlow

### Install CrunchFlow from Github

Finally, you are ready to build CrunchFlow. Best is to run "git clone" from your terminal:

```
git clone https://github.com/CISteefel/CrunchTope.git
```

Once done, you should be able to see "CrunchTope" directory on your computer.

Following the build of PETSC and the download of Crunchflow, you can use the *Make* command to run the Makefile included in the CrunchFlow Repo to build CrunchFlow.  There should be a Makefile-gfortran and a Makefile-oneAPI that can be used.  Copy the one you want (depending on which compiler you want to use) over to *Makefile* and then run "Make" after setting the Environment Variables as above.

### Running CrunchFlow exercises

It is highly recommended to run as many of the exercises in the Repo from GitHub as you can.  There are example problems in speciation, advection, diffusion, multicomponent diffusion, transverse dispersion with multicomponent diffusion (Rolle et al., 2009, with a benchmark treatment to be found in Rasouli et al, 2015), surface complexation (PHREEQC Example 8) and ion exchange (Hanford ion exchange, see Steefel et al., 2004), isotopic exchange, CO<sub>2</sub> attack on concrete (see Li, Steefel, and Jun, 2017), microbial sulfur kinetics, and 2D reaction-induced porosity and permeability change from Xie et al (2015). 

Then there are a suite of Richards flow examples provided by Toshi Bandai (Exercises 13 through 16). The latest addition using Richards flow are the ARD-Benchmarks based on Mayer et al (2015). Here we show an exact match with the analytical solution for gas diffusion (lvl0), and three different reactive transport levels (lvl1, lvl2, lvl3) where CrunchFlow goes *mano a mano* with PFLOTRAN (and ToughReact).

Here is the lvl0 benchmark on gas diffusion:

![alt text](ard_level0_o2_saturation_0700.png)

Here is the lvl1 comparison, with pyrite the only reactive phase:

![alt text](ard_level1_10yr_latest_crunchflow_vs_pflotran.png)

Here is lvl2 with minerals like calcite and gibbsite added, as well as gypsum, ferrihydrite, and jarosite:

![alt text](ard_level2_10yr_reversible_secondary_vs_pflotran.png)