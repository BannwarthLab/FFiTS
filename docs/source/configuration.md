# Configuration

All settings live in an optional TOML file passed with `--config`:

```bash
ffits reactant.xyz product.xyz --config config.toml
```

Only the keywords you want to change need to be in the file; everything else
keeps its default. Unknown sections or keywords raise an error. The values actually used
are printed at the start of every run.

`--charge` and `--multiplicity` on the command line override the config file.

:::{caution}
Many fitting and optimizer parameters can be changed, but the defaults are the
tested ones. Change them only if you know why.
:::

## `[system]`

| Keyword | Type | Default | Description |
|---------|------|---------|-------------|
| `charge` | int | `0` | Total charge |
| `multiplicity` | int | `1` | Spin multiplicity. Lowest accepted value is 1 (singlet). Passed to xtb as `--uhf multiplicity-1`. |
| `xtb_path` | str | `"xtb"` | xtb executable: a name on `PATH` or a path |
| `use_gxtb` | bool | `false` | Run all xtb calculations with `--gxtb` (g-xTB) instead of GFN2-xTB. Cannot be combined with `xtb_alpb_solvent`. |
| `xtb_input_name` | str | not set | xtb input file, passed as `--input` (e.g. for constraints or settings) |
| `xtb_alpb_solvent` | str | not set | Solvent for the ALPB implicit solvation model, passed as `--alpb` |

## `[reactant.path]` and `[product.path]`

File names for the data of each structure. Depending on the calculation
options, they are written (calculated) or read (`*_calc = false`,
`ff_parameterization = false`). The xyz files themselves always come from the command line.

| Keyword | Type | Reactant default | Product default | Description |
|---------|------|------------------|-----------------|-------------|
| `wbo_filename` | str | `"wbo1"` | `"wbo2"` | Wiberg bond orders (xtb `wbo` format) |
| `hessian_filename` | str | `"struc1.hess"` | `"struc2.hess"` | Hessian (xtb `hessian` format) |
| `ff_filename` | str | `"ff1.csv"` | `"ff2.csv"` | Force field (FFiTS csv format, see {doc}`output_files`) |

## `[reactant.calculation]` and `[product.calculation]`

Both sections have the same keywords and defaults. They are set separately, so
e.g. only the product can be read from file.

| Keyword | Type | Default | Description |
|---------|------|---------|-------------|
| `geometry_optimization` | bool | `false` | Pre-optimize the structure with xtb. The result `opt_<name>.xyz` is used for everything after. A warning is printed if bonds change. |
| `wbo_calc` | bool | `true` | Calculate the WBOs with xtb. If `false`, read them from `wbo_filename`. |
| `hessian_calc` | bool | `true` | Calculate the Hessian with xtb. If `false`, read it from `hessian_filename` (which must exist). |
| `bo_treshold` | float | `0.0` | WBO threshold for a bond between two atoms of which at least one is from the third period or higher. |
| `only_proper_dihedrals` | bool | `false` | If `false`, one proper dihedral is kept per central bond and improper dihedrals are added. If `true`, only proper dihedrals are used. Must be the same for reactant and product. |
| `ff_parameterization` | bool | `true` | Set up and fit the FF. If `false`, read it from `ff_filename`. |
| `test_parameterization` | bool | `false` | Currently no effect (only printed). |
| `ff_parameter_repulsion` | float | `0.002` | Parameter $c$ of all repulsive terms (force constant $c^2$, see {doc}`theory`) |
| `ff_parameterization_maxiteration` | int | `1000` | Maximum number of fit iterations |
| `ff_parameterization_stepsize` | float | `0.15` | Damping of the Newton steps in the fit |
| `ff_parameterization_threshold` | float | `0.0005` | Convergence threshold on the change of the Hessian RMSD between iterations.  |
| `ff_parameterization_constant_repulsion` | bool | `true` | Keep the repulsive parameters fixed during the fit |

## `[ts_guess.path]`

| Keyword | Type | Default | Description |
|---------|------|---------|-------------|
| `ff_filename` | str | `"tsff.csv"` | Output file of the TS force field |

`xyz_filename`, `wbo_filename` and `hessian_filename` are accepted here as well, but not used.

## `[ts_guess.calculation]`

| Keyword | Type | Default | Description |
|---------|------|---------|-------------|
| `factor_reactant` | float | `0.5` | Weight of the reactant FF in the TS FF, 0–1 |
| `factor_product` | float | `0.5` | Weight of the product FF. `factor_reactant + factor_product` must be 1. |
| `hydrogen_covalent_radius` | bool | `true` | For forming/breaking H–X bonds the covalent radius of H is used for FF mixing. See {doc}`theory`. |
| `perform_two_optimizations` | bool | `true` | Optimize from reactant and from product and keep the result with the lower xtb energy. Ignored if `start_structure` is set. |
| `start_structure` | str | `""` | Start of the TS optimization: `"reactant"`, `"product"` or an xyz file with the same atoms in the same order as the reactant. If set, `perform_two_optimizations` is ignored.. |
| `scale_one_sided_bonds` | bool | `false` | Multiply the parameter of a bond present in only one FF by $\min(1, 2w)$, $w$ being the weight of that FF. No effect for $w \ge 0.5$. Always on in reaction path mode. |
| `optimizer` | str | `"molbar-optimizer"` | `"molbar-optimizer"` or `"scipy-optimizer"`. Currently only checked for validity: the command line always uses the molbar optimizer. |
| `molbar_optimizer_e_tol` | float | `1e-4` | Energy convergence threshold of the molbar optimizer |
| `molbar_optimizer_x_tol` | float | `1e-2` | Step convergence threshold of the molbar optimizer |
| `molbar_optimizer_max_micro_steps` | int | `1` | Maximum micro steps per molbar optimizer cycle |
| `energy_threshold_two_optimizations` | float | `0.15` | Currently no effect. |

## `[postprocessing]`

| Keyword | Type | Default | Description |
|---------|------|---------|-------------|
| `relaxation` | str | `"None"` | `"None"`, `"gfn2-xtb"` or `"pbeh-3c"`. Planned: relax the TS guess with the reactive atoms fixed. **Currently no effect.** |

(config-checks)=
## Checks on the config

When the file is read, FFiTS stops with an error if

- a section or keyword is unknown,
- `multiplicity` is not at least 1,
- `factor_reactant + factor_product` is not 1,
- `hessian_calc = false` but the Hessian file does not exist,
- `only_proper_dihedrals` differs between reactant and product,
- `start_structure` is not `""`, `"reactant"`, `"product"` or an existing file,
- `optimizer` or `relaxation` has an unknown value.

## Complete file with all defaults

```{literalinclude} examples/full_config.toml
:caption: full_config.toml
:language: toml
```

More config files for specific tasks are in {doc}`examples`.
