# Run modes

FFiTS has four run modes. The mode is selected by the command-line flags; the
config file only changes settings *within* a mode.

| Mode | Command | Input | Main output | Needs xtb |
|------|---------|-------|-------------|-----------|
| [TS guess](#ts-guess-mode) (default) | `ffits R.xyz P.xyz` | reactant + product | `ts_guess.xyz` | yes |
| [Optimization](#optimization-mode) | `ffits S.xyz --opt ff.csv` | one structure + FF file | `optimized.xyz` | no |
| [Reaction path](#reaction-path-mode) | `ffits R.xyz P.xyz --reaction_path N` | reactant + product | `path_trj.xyz` | yes |
| [Parameterization](#parameterization-mode) | `ffits S.xyz --parameterize` | one structure | `ff1.csv` | yes |

Which one to use:

- You want a start geometry for a TS search → **TS guess mode**.
- You want to see how the structure changes between reactant and product, or the
  TS guess of the default mode looks wrong → **reaction path mode**.
- You edited a force field by hand, or want to check how a force field behaves →
  **optimization mode**.
- You only need the force field of one structure (e.g. to analyse it, or to
  reuse it later) → **parameterization mode**.

## Options common to all modes

| Option | Short | Description |
|--------|-------|-------------|
| `--config FILE` | `-c` | TOML config file (see {doc}`configuration`). Without it, all defaults are used. |
| `--charge N` | `-chrg` | Total charge. Overrides `charge` from the config (with a warning if they differ). |
| `--multiplicity N` | `-mult` | Spin multiplicity, at least 1. Overrides `multiplicity` from the config. |
| `--debug` | | Debug log output. The xtb run directories are kept in `./debug/` (see {ref}`debug-mode`). |
| `--timing` | | Timing of the main steps, written to `ffits_timing.log`. TS guess mode only. |
| `--version` | `-v` | Print the version and exit. |

Every mode runs in the current directory and writes its files there; existing
files with the same names are overwritten. Use one directory per run.

(ts-guess-mode)=
## TS guess mode

```bash
ffits reactant.xyz product.xyz [--config config.toml] [--charge 0] [--multiplicity 1]
```

This is the default mode: it runs when two structures and none of `--opt`,
`--reaction_path`, `--parameterize` are given.

### What happens

1. **Setup** of reactant and product, each with its own config section
   (`[reactant.*]`, `[product.*]`):
   - optional xtb pre-optimization (`geometry_optimization = true`). FFiTS warns
     if bonds are formed or broken during that optimization.
   - xtb Wiberg bond orders → `wbo1`/`wbo2`, or read from these files with
     `wbo_calc = false`.
   - xtb Hessian → `struc1.hess`/`struc2.hess`, or read with `hessian_calc = false`.
   - FF terms from the bond topology and fit of the FF parameters to the
     Hessian → `ff1.csv`/`ff2.csv`, or read from these files with
     `ff_parameterization = false`.

   The improper dihedrals are defined from atom priorities of the *combined*
   topology of reactant and product, so that both FFs use the same dihedral
   definitions.
2. **TS force field.** All terms of both FFs are combined and their parameters
   and reference values mixed with the weights `factor_reactant` and
   `factor_product` (0.5/0.5 by default) → `tsff.csv`. Details are in {doc}`theory`.
3. **Optimization on the TS FF.** The minimum of the TS FF is the TS guess →
   `ts_guess.xyz`, trajectory in `trj_ts_guess.xyz`.

### Where the optimization starts

The TS FF has one minimum in the ideal case, but the PES near the minimum is very flat. 
Thus the optimizer can
end in different minima depending on the start geometry. Two options of
`[ts_guess.calculation]` control the start:

| `start_structure` | `perform_two_optimizations` | Behaviour |
|-------------------|-----------------------------|-----------|
| `""` (default) | `true` (default) | Optimize once from the reactant and once from the product. Both results get an xtb singlepoint; the one with the lower energy becomes `ts_guess.xyz`. |
| `""` | `false` | One optimization, from the reactant. |
| `"reactant"` / `"product"` | ignored | One optimization from that structure. |
| path to an xyz file | ignored | One optimization from that geometry (same atoms in the same order as the reactant). |

With two optimizations, the results of both sides are kept with the suffixes
`_reactant` and `_product` (`ts_guess_reactant.xyz`,
`trj_ts_guess_product.xyz`, ...), so you can compare them.

:::{note}
The xtb energy only selects between the two candidates. It is not a barrier.
:::

(reuse-results)=
### Reusing earlier results

Every expensive step can be replaced by reading the file from an earlier run.
That makes it cheap to try different TS settings for the same reaction:

```toml
[reactant.calculation]
wbo_calc = false             # read wbo1
hessian_calc = false         # read struc1.hess
ff_parameterization = false  # read ff1.csv

[product.calculation]
wbo_calc = false
hessian_calc = false
ff_parameterization = false
```

See {ref}`example-reuse` for a complete example.

(optimization-mode)=
## Optimization mode

```bash
ffits structure.xyz --opt forcefield.csv
```

Optimizes `structure.xyz` on the force field in `forcefield.csv`, without any
xtb calculation. The force field is used as it is: no terms are added or
removed, and nothing is fitted. The FF file can be any FFiTS force field: a
reactant/product FF (`ff1.csv`), a TS FF (`tsff.csv`), or one you edited.

The structure needs the same number of atoms, in the same order, as the
structure the FF was made for. The optimizer settings
(`molbar_optimizer_*`) are taken from `[ts_guess.calculation]`.

Output:

| File | Content |
|------|---------|
| `optimized.xyz` | Final geometry |
| `trajectory.xyz` | Optimization trajectory |
| `optimization.out` | Optimizer log |

If the optimizer does not converge, the last valid structure of the trajectory
is written to `optimized.xyz` and a warning is printed.

Typical uses:

- **Edit a TS FF and reoptimize.** Change a reference value or parameter in
  `tsff.csv` (see {doc}`output_files` for the format) and optimize the TS guess
  or the reactant on it. See {ref}`example-edit-tsff`.
- **Check a fitted FF.** Optimize the reactant on `ff1.csv`. A good FF keeps the
  structure close to the input, as the input is the minimum the FF was fitted to.
- **Restart from another geometry.** Optimize any structure on `tsff.csv`
  to see if it ends in the same minimum as `ts_guess.xyz`.

(reaction-path-mode)=
## Reaction path mode

```bash
ffits reactant.xyz product.xyz --reaction_path N
```

(`--rctpath N` is an alias.) Generates a path of `N` frames between reactant
and product, both included, so `N - 2` images are optimized. `N` must be at
least 3.

### What happens

The setup (xtb data and FF fits) is done once, as in TS guess mode. Then, for
each image *k* = 0 … N−3, a TS FF is built with the product weight

$$
w_k = \frac{1}{N} + \left(1 - \frac{2}{N}\right) \frac{k}{N - 3}
$$

(`factor_product` $= w_k$, `factor_reactant` $= 1 - w_k$; for `N = 3`, the
single image has $w = 0.5$), and optimized. For example, `N = 5` gives images at
product weights 0.2, 0.5 and 0.8.

Three settings differ from TS guess mode and are set automatically:

- Each image is **one** optimization, started from the previous image (the first
  from the reactant). `perform_two_optimizations` and `start_structure` are
  ignored. Starting from the neighbour keeps the path continuous.
- `scale_one_sided_bonds` is always on. Bonds that exist only in the reactant
  (breaking) or only in the product (forming) fade out towards the side where they
  are missing (see {doc}`theory`). Without that, a forming bond would already
  have its full force constant in the first image.
- Every frame, including reactant and product, gets an xtb singlepoint.

Output:

| File | Content |
|------|---------|
| `path_trj.xyz` | All `N` frames. The comment line of each frame is its xtb energy relative to the reactant in kcal/mol. |
| `ts_guess_<k>.xyz`, `tsff_<k>.csv` | Geometry and TS FF of image *k* |
| `ts_guess.xyz` | The frame with the highest xtb energy |
| `<k>_singlepoint.out`, `out_r.txt_singlepoint.out`, `out_p.txt_singlepoint.out` | xtb singlepoint outputs of the images, reactant and product |

At the end a table with the product weight and the relative xtb energy of every
frame is printed.

:::{tip}
`ts_guess.xyz` of the path mode is only the highest point *along this path*.
If it is the first or last image, the maximum is likely between that image and
the endpoint. Rerun with more frames, or use the image as `start_structure`
in TS guess mode.
:::

(parameterization-mode)=
## Parameterization mode

```bash
ffits structure.xyz --parameterize
```

Runs only the setup for a single structure: xtb WBOs and Hessian, FF terms, and
the fit to the Hessian. No TS FF is built and nothing is optimized.

The structure is handled like a reactant: the settings come from `[system]`
and `[reactant.path]`/`[reactant.calculation]`, and the files get the reactant
names (`wbo1`, `struc1.hess`, `ff1.csv` by default). `ff_parameterization`
must be `true`, otherwise FFiTS stops with an error.

:::{important}
In this mode, the improper dihedrals are defined from the atom priorities of this
one structure only (with `only_proper_dihedrals = false`). In TS guess mode they
come from the combined topology of reactant and product. Two FFs parameterized
separately in this mode can therefore define different dihedrals for the same
atoms. If you want to feed such FFs into TS guess mode
(`ff_parameterization = false`), mismatched dihedrals are treated as terms that
exist on one side only. Use TS guess mode to create FFs meant for mixing.
:::
