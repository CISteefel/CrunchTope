# Experimental multiphase transient input

The opt-in multiphase-thermal branch runs a single prepared input using the
coupled pressure, log-component-concentration, gas-saturation and temperature
solver. The existing single-phase and Richards pathways are unchanged.

In the existing `FLOW` block:

```text
multiphase_flow true
multiphase_initialization_file multiphase_initialization.nml
multiphase_transient true
multiphase_run_file multiphase_run.nml
```

Supply the existing explicit phase/property reference file and an explicit
`MULTIPHASE_BOUNDARIES` block, e.g.:

```text
MULTIPHASE_BOUNDARIES
default_boundary sealed
boundary zone 0-0 1-1 1-1
  liquid_no_flow true
  liquid_no_diffusion true
  gas_no_flow true
  gas_no_diffusion true
  heat_flux 100.0
end_zone
END
```

The example heat flux is positive inward in W/m². Legacy hydraulic flux/head
controls and Richards flow must not be supplied to the multiphase pathway.
Use a compatible explicit legacy gravity record (e.g. zero coordinate
components via `gravity 90.0 90.0 90.0 up`). Fixed interior cells are not
supported by this pathway.

## Run controls

The separate run namelist is always in SI seconds, Pa, and K. For example:

```fortran
&multiphase_run
 end_sec=2.0,
 initial_dt_sec=1.0, minimum_dt_sec=1.e-8, maximum_dt_sec=1.0,
 output_interval_sec=1.0,
 residual_tolerance=1.e-10,
 output_prefix='live',
 write_checkpoints=.true., model_id='example-v1'
/
```

`end_sec` is required and is **absolute** simulation time, not duration.
Initial and final snapshots are automatic; intermediate snapshots are at
positive integer multiples of `output_interval_sec` (zero disables
intermediate snapshots). The maximum number of intervals is 100000.

Other optional controls and their defaults:

| Control | Default |
|---|---:|
| `initial_dt_sec` | 1 |
| `minimum_dt_sec` | 1e-12 |
| `maximum_dt_sec` | 86400 |
| `output_interval_sec` | 0 |
| `output_prefix` | multiphase |
| `write_checkpoints` | false |
| `residual_tolerance` | 1e-9 |
| `max_newton_iterations` | 50 |
| `max_accepted_steps` | 1000000 |
| `pressure_scale_pa` | 1e5 |
| `minimum_pressure_pa` | 1 |
| `temperature_scale_k` | 100 |
| `minimum_temperature_k` | 250 |
| `maximum_temperature_k` | 1000 |
| `temperature_step_k` | 25 |

These numerical bounds are not evidence of validity of the physical
property models over the whole interval. The initial Jacobian sets the
residual scales; scales remain fixed during this first implementation.
Use the existing constant boundary definitions; time-dependent forcing
schedules and legacy time/output keywords are not yet imported.

## Output and continuation

Run in a fresh calculation directory. Snapshots include `*-cells.tsv`,
`*-components.tsv`, `*-aqueous.tsv`, `*-gas.tsv`, `*-minerals.tsv`,
`*-faces.tsv`, `*-sources.tsv` and `*-balance.tsv`. The name includes
the accepted step number, not rounded time. Checkpoints are optional.

For continuation, prepare the same model in another fresh directory,
set `restart_file` to the old checkpoint path, keep the same explicit
`model_id`, use a new output prefix, and set `end_sec` greater than the
checkpoint time. Checkpoint compatibility is checked by the restart
module; do not reuse a model ID for a different physical model.
Outputs are never overwritten.

This is a developmental interface, not a validated ARD benchmark or a
general non-isothermal thermodynamic model. Ideal gas properties,
lagged porosity/permeability, and the currently supported chemistry
and kinetic model restrictions remain in force.
