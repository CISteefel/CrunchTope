
### Spatially distributed mineral volume fractions and surface areas

Mineral volume fractions and surface areas can be initialized from external ASCII files. Enable the `ReadMineralFile` option in the `RUNTIME` block and add one `read_mineral_file` record per imported mineral in the `INITIAL_CONDITIONS` block:

```text
read_mineral_file mineral_name volume_fraction_file [format] SSA|BSA surface_area_file [format]
```

The brackets indicate optional format keywords; do not include the brackets in the input file. Specify either `SSA` or `BSA`. The volume fraction file and the surface area file may use different formats. If either format is omitted, it defaults to `Values`.

For example, both of the following records use the default `Values` format for the volume fraction and surface area files:

```text
read_mineral_file Calcite calcite_vf.dat SSA calcite_ssa.dat
read_mineral_file Quartz quartz_vf.dat BSA quartz_bsa.dat
```

The same option with independently specified formats is illustrated below:

```text
read_mineral_file Calcite calcite_vf.dat Values SSA calcite_ssa.xyz Coordinates
```

#### ASCII file formats

| Format | Contents |
| --- | --- |
| `Values` (default) | One mineral property value per grid cell. Values may be separated by spaces or placed on separate lines. |
| `Coordinates` | Four columns per grid cell: X, Y, Z, mineral property value. |

Both formats require values in interior-grid order, with X varying fastest, followed by Y and then Z. Include `nx × ny × nz` values (or records) per file; do not include ghost cells or header rows. For `Coordinates`, supply all three coordinate columns even for a one- or two-dimensional simulation. Coordinates are informational; they are not used to reorder or validate the grid positions.

For example, for a two-by-two grid, a `Values` file might contain:

```text
0.10  0.12
0.08  0.15
```

Equivalent `Values` input with one value per line:

```text
0.10
0.12
0.08
0.15
```

#### Surface area units

Volume fractions are expressed as m³ mineral per m³ bulk porous medium. Use `SSA` for specific surface area (m² mineral per g mineral), or `BSA` for bulk surface area (m² mineral per m³ bulk porous medium). CrunchFlow converts SSA to BSA using the imported volume fraction and the mineral density:

$$
\mathrm{BSA}=\phi_m\,\mathrm{SSA}\,\frac{M_m}{V_m}
$$

where `M_m` is the molecular weight in g/mol and `V_m` is the molar volume in m³/mol. When BSA is supplied, it is used directly. Where the mineral volume fraction is positive, the corresponding grid-specific SSA is calculated from BSA; where it is zero, the SSA from the geochemical condition is retained. A nonzero input BSA at zero mineral volume is permitted for secondary minerals.

Values must be finite and nonnegative, and mineral volume fractions must not exceed one.

#### Compatibility with older input files

The older keyword `read_mineral_dataset` remains accepted as an alias for `read_mineral_file`. Legacy ASCII format names are recognized without requiring changes to conforming existing input files:

| Legacy keyword | Current equivalent |
| --- | --- |
| `SingleColumn`, `ContinuousRead`, `SingleFile3D` | `Values` |
| `FullForm`, `Full`, `DistancePlusVariable` | `Coordinates` |

A legacy `SingleColumn` file should contain only the intended mineral data values; additional numeric columns are now interpreted as additional grid values rather than ignored.

Binary (`Unformatted`) mineral distribution files are no longer supported. Convert these files to one of the ASCII formats before use.
