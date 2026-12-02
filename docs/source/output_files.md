# Output files

All files are written to the directory FFiTS is started in. Names in the
tables are the defaults; the WBO, Hessian and FF names can be changed in the
`*.path` sections of the config (see {doc}`configuration`).

## TS guess mode

| File | Content |
|------|---------|
| `ts_guess.xyz` | The TS guess |
| `trj_ts_guess.xyz` | Optimization trajectory on the TS FF that led to `ts_guess.xyz` |
| `ts_guess_reactant.xyz`, `ts_guess_product.xyz` | Results of the optimizations from reactant and from product (only with `perform_two_optimizations`) |
| `trj_ts_guess_reactant.xyz`, `trj_ts_guess_product.xyz` | Their trajectories |
| `ts_optimization_reactant.out`, `ts_optimization_product.out` | Their optimizer logs. With a single optimization: `ts_optimization.out`. |
| `ts_guess_reactant_singlepoint.out`, `ts_guess_product_singlepoint.out` | xtb singlepoints that select between the two |
| `tsff.csv` | TS force field |
| `ff1.csv`, `ff2.csv` | Fitted force fields of reactant and product |
| `wbo1`, `wbo2` | xtb Wiberg bond orders |
| `struc1.hess`, `struc2.hess` | xtb Hessians |
| `opt_<name>.xyz`, `before_wbo1`, `after_wbo1`, ... | Pre-optimized structures and the WBOs before/after (only with `geometry_optimization`) |
| `ffits_timing.log` | Timing report (only with `--timing`) |
| `debug/` | Kept xtb run directories (only with `--debug`, see [Debug mode](debug-mode)) |

## Optimization mode

| File | Content |
|------|---------|
| `optimized.xyz` | Final geometry |
| `trajectory.xyz` | Optimization trajectory |
| `optimization.out` | Optimizer log |

## Reaction path mode

All setup files of the TS guess mode (`wbo*`, `*.hess`, `ff*.csv`), and

| File | Content |
|------|---------|
| `path_trj.xyz` | All frames from reactant to product. Comment line: xtb energy relative to the reactant in kcal/mol. |
| `ts_guess_<k>.xyz` | Image *k* (0-based) |
| `tsff_<k>.csv` | TS FF of image *k* |
| `ts_guess.xyz` | Frame with the highest xtb energy |
| `<k>_singlepoint.out` | xtb singlepoint of image *k* |
| `out_r.txt_singlepoint.out`, `out_p.txt_singlepoint.out` | xtb singlepoints of reactant and product |
| `trj_ts_guess.xyz`, `ts_optimization.out` | Trajectory and log of the last image |

## Parameterization mode

| File | Content |
|------|---------|
| `ff1.csv` | Fitted force field |
| `wbo1`, `struc1.hess` | xtb WBOs and Hessian |

(output-ff-format)=
## Force field format (`*.csv`)

Force fields are plain csv files that can be read with pandas or edited in any
text editor:

```{literalinclude} ../../tests/examples/small_single_molecule/tsff.csv
:caption: tsff.csv (excerpt)
:language: text
:lines: 1-3,9-10,18-20,23-25
```

| Column | Content |
|--------|---------|
| (first) | Row index |
| `type` | `bonds`, `angles`, `dihedrals` or `repulsive` |
| `atoms` | 0-based atom indices of the term: 2 for bonds and repulsive pairs, 3 for angles or 4 for dihedrals |
| `reference_value` | Equilibrium value: length in **bohr** (bonds, repulsive distance $\sigma$) or angle in **radians** (angles, dihedrals) |
| `parameter` | FF parameter $c$. The force constant is $c^2$. |
| `proper_dihedral` | Dihedrals only: `True` for a proper, `False` for an improper dihedral |

The energy expression for each term type is given in {doc}`theory`. Reading and
writing from Python:

```python
from ffits.datatype.forcefield_data import ForceField

ff = ForceField(nat=7, ff_filename="ff1.csv", readff=True)
print(ff.bonds)          # one pandas DataFrame per term type
ff.ff_filename = "ff1_copy.csv"
ff.write()
```

(debug-mode)=
## Debug mode

Add `--debug` to any run (see {doc}`run_modes`) to keep the intermediate xtb
files and get a more verbose log:

```bash
ffits reactant.xyz product.xyz --debug > ffits.log
```

**`debug/` directory.** Every xtb call normally runs in a temporary directory
that is deleted afterwards. In debug mode these directories are created in
`./debug/` instead and kept, with the xtb input, `xtb.out` and all other files
xtb writes. The directory name tells you which call it belongs to:

| Directory | xtb call |
|-----------|----------|
| `xtb_singlepoint_<name>_*` | Singlepoints (e.g. the ones selecting between the reactant- and product-side guess) |
| `wbocalc_<name>_*` | Wiberg bond orders |
| `hesscalc_<name>_*` | Hessians |
| `geomopt_<name>_*` | Pre-optimizations (only with `geometry_optimization`) |

`<name>` is the output file of that step; the random suffix keeps repeated
calls from overwriting each other. `debug/` is not cleared between runs, so
start each run in a fresh directory.

**Log output.** `DEBUG` messages are printed in addition to the normal `INFO`
and `TIMING` output. They include the stderr of every xtb call, the WBOs before
and after pre-optimization, the bond order thresholds, detected hydrogen bonds,
MolBar atom priorities, the RMSD of every parameterization cycle and the date of
the last ffits commit (when installed from a git checkout). The log goes to
stdout; redirect it to keep it. From Python, use `setup_logger("DEBUG")` (see
{doc}`python_api`).
