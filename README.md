<h1 align='center'>CrunchFlow</h1>

CrunchFlow is reactive transport software developed by Carl I. Steefel, Toshiyuki Bandai, and Sergi Molins at Lawrence Berkeley National Laboratory.

### Copyright and License Agreement

 CrunchFlow, Copyright (c) 2016, The Regents of the University of California, through Lawrence Berkeley National Laboratory
 subject to receipt of any required approvals from the U.S. Dept. of Energy.  All Rights Reserved.

 Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

    (1) Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer

    (2) Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

    (3) Neither the name of the University of California, Lawrence Berkeley National Laboratory, U.S. Department of Energy nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

### CrunchFlow Web Site

    [crunchflow.lbl.gov](https://crunch.lbl.gov/)

### News and Updates

#### New release -- CrunchFlow v4.1 

CrunchFlow v4.1 was released on December 21, 2026. The release notes can be found here:  https://github.com/CISteefel/CrunchTope/releases/tag/v4.1. There is now no need to point to legacy branches of PETSC -- the current release of CrunchFlow/CrunchTope is compatible with the latest release of PETSC_3.26.2.

#### Richards flow and reactive transport

Newly added are capabilities for 1D and 2D fully transient unsaturated flow based on the Richards equation (courtesy Toshi Bandai).  Check out Ex13UnsaturatedFlow, Ex14UnsaturatedFlow_evaporation, Ex15UnsaturatedFlow_transient, and Ex16UnsaturatedFlow2D. The most recent addition is a fully coupled Richards flow and reactive transport exercise on acid rock drainage (ARD) based on Mayer et al (2015). This last exercise also includes a comparison with the analytical solution for gas diffusion (lvl0). Also included are three different treatments of the ARD problem:  lvl1, lvl2, and lvl3, with comparisons to the results provided by PFLOTRAN and ToughReact.

## Tip of the Day

For those wanting to run CrunchFlow directly from Visual Studio, the easiest way to change from one input directory to another is by going to *Configuration Properties/Debugging/Working Directory* and copying and pasting the directory from Windows.  This way, Visual Studio will look for your input files there and also write the output files to the same directory.

### Installation

The recommended PETSc version for building CrunchFlow from source is **v3.26.2**. The updated Fortran interfaces have been tested with GNU and Intel oneAPI on Ubuntu/WSL and with Intel oneAPI/MKL on native Windows. Preliminary native macOS validation has also been completed, with good performance results using the GNU compilers.

#### Windows

[Installation instructions for native Windows (Visual Studio and Intel oneAPI)](docs/installation/Windows_installation.md)

#### Linux and Unix

[Installation instructions for Linux, Ubuntu/WSL, and macOS](docs/installation/LinuxUnix_Installation.md)

To download the source code:

```bash
git clone https://github.com/CISteefel/CrunchTope.git
```

### RunTime

---> Add "H2O" to the beginning of the list of PRIMARY SPECIES (Species #1).  
---> Add also to each of the CONDITION blocks  "H2O  55.50843506"

### New empirical diffusion supply limiter for mineral precipitation

The `UseDiffusionLimit` option in the `RUNTIME` block limits mineral
precipitation rates when diffusion cannot supply the required aqueous
components fast enough. Dissolution retains its original rate law.

For a mineral reaction written in the dissolution direction, let
$\nu_i$ be the stoichiometric coefficient of aqueous component $i$.
Components with $\nu_i > 0$ are released during dissolution and consumed
during precipitation. For the standard transition-state theory (TST)
rate law, the intrinsic surface rate is

$$
r_0 = k_s(1-\Omega_b), \qquad
\Omega_b = \frac{Q_b}{K_{\mathrm{eq}}},
$$

where $Q_b$ is the ion activity product evaluated in the bulk solution.
With this sign convention, $r_0 < 0$ corresponds to precipitation.

For each eligible component consumed during precipitation, CrunchFlow
estimates the maximum diffusive supply across a boundary layer of
thickness $L$. Dividing the component flux by $\nu_i$ expresses its
supply capacity in moles of mineral per unit surface area per unit time.

$$
r_{d,i} = \frac{D\,C_{i,b}}{L\,\nu_i}, \qquad
r_{d,\max} = \min_{i \in \mathcal{I}} r_{d,i}.
$$

Here $D$ is the diffusivity used in the limiter, $C_{i,b}$ is the
lagged bulk aqueous component total in mol m⁻³, and $\mathcal{I}$
contains the eligible components with $\nu_i > 0$. The component
with the smallest supply capacity sets the upper bound on the
precipitation rate magnitude.

CrunchFlow combines the intrinsic precipitation rate and this supply
capacity using a harmonic rate law.

$$
r = \frac{r_0}{1 + |r_0|/r_{d,\max}}
\qquad \text{for } r_0 < 0 \text{ and } r_{d,\max} > 0.
$$

When $|r_0|$ is small relative to $r_{d,\max}$, the rate approaches the
intrinsic TST rate. When $|r_0|$ is large, the precipitation rate
magnitude approaches $r_{d,\max}$. A zero supply capacity gives zero
precipitation, and the intrinsic rate applies when no eligible
component is available to set the limit.

### Thermodynamic Database

It turns out that the "Pflotran" thermodynamic database is almost identical to that used by CrunchFlow.  This is because lead Crunch developer Carl Steefel "borrowed" this format from Peter Lichtner way back in 1991 or 1992 when they were both at Universitat Bern in Switzerland.

Now it is possible to easily generate a thermodynamic database for a temperature array and at various pressures using pyGCC (Awolayo and Tutolo, 2022). See the pyGCC website for more details

    https://pygcc.readthedocs.io/en/latest/

Using any Python driver routine like Spyder or Colab, you can run the Python scripts for pyGCC. The following would import pyGCC and indicate to use the thermo.2021 database (that apparently goes with Geochemists Workbench, or GWB). This should successfully create the database with 7 temperature points at a pressure of 230 bars (23 MPa).  This produces a nicely readable thermodynamic database in the GWB format.

    import pygcc
    from pygcc.pygcc_utils import *
    ps = db_reader(sourcedb = 'thermo.2021', sourceformat = 'gwb')

    write_database(T = np.array([0.010, 25, 50, 100, 150, 200, 250]), P = 230, solid_solution = 'Yes', clay_thermo = 'Yes', 
    sourcedb = 'thermo.2021', dataset = 'GWB',print_msg = True)

Then to create the Pflotran-formatted or Crunch-formatted database, you can follow the above (still inside your Python driver) with:

    write_database(T = np.array([0.010, 25, 50, 100, 150, 200, 250]), P = 230, solid_solution = 'Yes', clay_thermo = 'Yes', 
    sourcedb = 'thermo.2021', dataset = 'Pflotran', sourceformat = 'GWB', print_msg = True)

This will create a Pflotran-formatted thermodynamic database for the same temperature range and pressure as the more nicely formatted GWB database. Using Spyder, I find this under my name on Windows and "output/Pflotran". 

Now you just need to add in the Debye-Huckel parameters to the new Crunch database for these temperature and pressures (missing for some reason in Pflotran) by copying and pasting from the GWB-formatted database

    * temperatures (degC)
          0.0100     25.0000     50.0000    100.0000
        150.0000    200.0000    250.0000
    * pressures (bar)
        230.0000    230.0000    230.0000    230.0000
        230.0000    230.0000    230.0000
    * debye huckel a (adh)
          0.4877      0.5052      0.5286      0.5904
          0.6718      0.7772      0.9205
    * debye huckel b (bdh)
          0.3251      0.3285      0.3325      0.3416
          0.3517      0.3626      0.3746
    * bdot
          0.0342      0.0374      0.0409      0.0471
          0.0495      0.0445      0.0288

into the Crunch format:

    'temperature points' 7   0.01  25.  50.  100. 150. 200. 250.
    'Debye-Huckel adh'  0.4877   0.5052  0.5286  0.5904  0.6718  0.7772  0.9205
    'Debye-Huckel bdh'  0.3251   0.3285  0.3325  0.3416  0.3517  0.3626  0.3746
    'Debye-Huckel bdt'  0.0342   0.0374  0.0409  0.0471  0.0495  0.0445  0.0288	 

And then change the end of section reads from 

    'null' 0 0 0
    !:species_name  num (n_i A_i, i=1,num)  log K (1:8)  a0  valence  formula weight [g]

and

    'null' 1 0. '0' 0. 0. 0. 0. 0. 0. 0. 0. 0. 0. 0.
    !:gas_name molar_vol  num (n_i A_i, i=1,num) log K (1:8)  formula weight [g]

and

    'null' 0. 1 1. '0' 0. 0. 0. 0. 0. 0. 0. 0. 0.
    !:mineral_name molar_vol  num (n_i A_i, i=1,num) log K (1:8)  formula weight [g]

and

    'null' 0. 1 1. '0' 0. 0. 0. 0. 0. 0. 0. 0. 0.

and so on to:

    'End of primary'   0.0  0.0  0.0
    'End of secondary' 1  0. '0' 0. 0. 0. 0. 0. 0. 0. 0. 0. 0. 0. 0.
    'End of gases'     0.  1  1. '0' 0. 0. 0. 0. 0. 0. 0. 0. 0. 
    'End of minerals'  0.  1  0. '0' 0. 0. 0. 0. 0. 0. 0. 0.

I have deleted the "null" comment at the end of minerals and before oxides altogether (Crunch would consider the oxides as just additional minerals).  So delete this line in the Pflotran-->Crunch database altogether:

    'null' 1 0. '0' 0. 0. 0. 0. 0. 0. 0. 0. 0. 0. 0.
    !:oxide_name molar_vol  num (n_i A_i, i=1,num) log K (1:8)  formula weight [g]

Then append a mineral kinetics section (see Crunch Manual and Shortcourse Exercises for more kinetic options)

### NOTE (December, 2026) The line beginning with *AffinityDependence* following *dependence* must be included now for all TST-based rate laws.**

    Begin mineral kinetics
    +----------------------------------------------------
    Fo90
      label = default
      type  = tst
      rate(25C) = -6.00
      activation = 15.0  (kcal/mole)
      dependence :
      AffinityDependence  1.0  1.0  1.0
    +----------------------------------------------------
    Lizardite
      label = default
      type  = tst
      rate(25C) = -6.00
      activation = 15.0  (kcal/mole)
      dependence :  H+  -0.13
      AffinityDependence  1.0  1.0  1.0
    +-----------------------------------------------
    Magnetite
      label = default
      type  = tst
      rate(25C) = -6.00
      activation = 15.0  (kcal/mole)
      dependence :
      AffinityDependence  1.0  1.0  1.0
    +-----------------------------------------------
    Brucite
      label = default
      type  = tst
      rate(25C) = -6.00
      activation = 15.0  (kcal/mole)
      dependence :
      AffinityDependence  1.0  1.0  1.0
    +-----------------------------------------------

### Hyperbolic Inhibition for TST Rate Laws

A new option is to include an inhibition of a TST rate with a hyperbolic function (similar to inhibition in Monod kinetics).  An example syntax in the database is:

```
        Pyrite
        label = testing_inhibition
        type  = tst_inhibition
        rate(25C) = -8.9
        activation = 0.0  (kcal/mole)
        dependence : Fe+++  0.93 
        AffinityDependence = 1.d0  1.d0  1.d0
        inhibition : tot_Fe++  1.D-03
        +------------------------------------------
```

where the *type = tst_inhibition* informs CrunchFlow to look for an *inhibition* line following *AffinityDependence*. 

### Passivation for TST Rate Laws

A new option is to include mineral passivation by a second mineral (e.g., goethite) using a TST rate with a hyperbolic function. The number following the passivating mineral name (goethite, in this case) refers to its volume fraction. An example syntax is given by:

```
+---------------------------------------------------
Chalcopyrite
  label = acero
  type  = tst_passivation
  rate(25C) = -5.52
  activation = 0.0  (kcal/mole)
  dependence : 
  affinitydependence = 1.d0  1.d0  1.d0
  passivation : Goethite  1.D-04
+---------------------------------------------------
```

### Pumping Wells
 
---> If there are pumping wells, them "pumpunits" must be set /= 0.0

    ---> Partial Example
    FLOW
    distance_units    centimeters
    time_units        days
    calculate_flow    true
    pumpunits         dm3_min
    pump              0.0006   amendment  1  1  1

    ---> Possible pumpunits:
    cm3_sec
    liter_sec
    dm3_sec
    m3_sec

    cm3_min
    liter_min
    dm3_min
    m3_min

    cm3_hr
    liter_hr
    dm3_hr
    m3_hr

    cm3_day
    liter_day
    dm3_day
    m3_day

    cm3_yr
    liter_yr
    dm3_yr
    m3_yr

### Example of TRANSPORT block

    TRANSPORT
    distance_units         centimeters
    time_units             second
    cementation_exponent   2.00
    fix_diffusion          1.0E-05
    dispersivity           0.0  0.0 
    gas_diffusion          5.E-03
    cementation_exponent   1.00
    MillingtonQuirk        false  
    !!! constant_tortuosity  1.00
    !!! read_tortuosityfile  WhatEver.dat 
    END

### Input File Keyword Blocks

The possible keyword blocks in the input file include
(see markdown files for each Keyword Block [here](https://github.com/CISteefel/CrunchTope/tree/master/docs/input_file)  

[Running CrunchFlow](./docs/input_file/running_crunchflow.md)  
[TITLE](./docs/input_file/title.md)  
[RUNTIME](./docs/input_file/runtime.md)  
[OUTPUT](./docs/input_file/output.md)  
[PRIMARY_SPECIES](./docs/input_file/output.md)  
[SECONDARY_SPECIES](./docs/input_file/secondary_species,md)  
[GASES](./docs/input_file/gases.md)  
[MINERALS](./docs/input_file/minerals.md)  
[AQUEOUS_KINETICS](./docs/input_file/aqueous_kinetics.md)  
[ION_EXCHANGE](./docs/input_file/ion_exchange.md)  
[SURFACE_COMPLEXATION](./docs/input_file/surface_complexation.md)  
[DISCRETIZATION](./docs/input_file/discretization.md)  
[INITIAL_CONDITIONS](./docs/input_file/initial_conditions.md)  
[BOUNDARY_CONDITIONS](./docs/input_file/boundary_conditions.md)  
[INPUT_FILE_FORMATS](./docs/input_file/input_file_formats.md)  
[TRANSPORT](./docs/input_file/transport.md)  
[SATURATED_FLOW](./docs/input_file/saturated_flow.md)  
[RICHARDS_FLOW](./docs/input_file/flow.md)  
[POROSITY](./docs/input_file/porosity.md)  
[TEMPERATURE](./doc/input_file/temperature.md)  
[EROSION](./doc/input_file/erosion.md)  
[PEST](./doc/input_file/pest.md)  
[CONDITION](./doc/input_file/geochemical_conditions.md)  

With the exception of the keyword block CONDITION, the blocks should 
appear only once in the input file. Each keyword block is terminated by 
an END. The keyword block CONDITION is a special case in that it can 
occur multiple times. 

### Shortcourses/Lectures
Check back for announcements of upcoming shortcourses and/or lectures taught by the code developers. In the meantime, check out the shortcourse exercises found in CrunchTope/Exercises and described in "CrunchTope/docs/CrunchCourseDescriptions.pdf" (https://github.com/CISteefel/CrunchTope/blob/master/docs/CrunchCourseExerciseDescriptions.pdf).

### Citations
Steefel, C.I., Appelo, C.A.J., Arora, B., Jacques, D., Kalbacher, T., Kolditz, O., Lagneau, V., Lichtner, P.C., Mayer, K.U., Meeussen, J.C.L. and Molins, S., Moulton, D., Shao, H., Simunek, J., Spycher, N., Yabusaki, S.B., Yeh, G.T. (2015) Reactive transport codes for subsurface environmental simulation. Computational Geosciences, 19, pp.445-478.

Steefel, C.I. (2019) Reactive transport at the crossroads. Reviews in Mineralogy and Geochemistry 85: 1-26.
