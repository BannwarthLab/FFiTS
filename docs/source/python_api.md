# Using FFiTS from Python

Every run mode is also a function in `ffits.main`. A function behaves exactly like
the matching command, including writing all files to the current working
directory. What each mode does and which files it writes is described in
{doc}`run_modes`; this page only covers what is different in Python.

| Command line | Python | Returns |
|--------------|--------|---------|
| `ffits R.xyz P.xyz` | {func}`run_tsguess_mode(R, P) <ffits.main.run_tsguess_mode>` | `tsff, converged, energy, final_geom` |
| `ffits S.xyz --opt ff.csv` | {func}`run_optimizer_mode(S, ff) <ffits.main.run_optimizer_mode>` | `converged, energy, final_geom` |
| `ffits R.xyz P.xyz --reaction_path N` | {func}`run_reaction_path_mode(R, P, steps=N) <ffits.main.run_reaction_path_mode>` | `trajectory, highest` |
| `ffits S.xyz --parameterize` | {func}`run_parameterization_mode(S) <ffits.main.run_parameterization_mode>` | nothing |

All functions take an optional `calcdata` argument with the settings (see
[below](#python-settings)).

- `tsff` is a {class}`~ffits.datatype.forcefield_data.ForceField`.
- `energy` is the force-field energy of the final geometry, not an xtb energy.
- `final_geom` is an array of shape `(nat, 3)`.
- `trajectory` is a list with one dict per frame, `highest` is the frame with
  the highest xtb energy. Each frame has the keys `nat`, `atom_types`, `xyz` (Å)
  and `energy` (xtb, Hartree).
- The parameterization mode only writes the FF file. To load it, see
  {ref}`the force field format <output-ff-format>`.

```python
from ffits.main import run_tsguess_mode, run_reaction_path_mode

tsff, converged, energy, final_geom = run_tsguess_mode("struc1.xyz", "struc2.xyz")

trajectory, highest = run_reaction_path_mode("struc1.xyz", "struc2.xyz", steps=9)
print([frame["energy"] for frame in trajectory])
```

(python-settings)=
## Settings

Without `calcdata`, all defaults are used. To change settings, create a
{class}`~ffits.datatype.calculation_data.CalculationData` object, from the
defaults or from a config file, and change its fields. Each config section is
an attribute, and its keywords (see {doc}`configuration`) are fields with the
same names:

| Config section | Attribute |
|----------------|-----------|
| `[system]` | `cd.system` |
| `[reactant.path]`, `[product.path]` | `cd.reactant_path`, `cd.product_path` |
| `[reactant.calculation]`, `[product.calculation]` | `cd.reactant_calc`, `cd.product_calc` |
| `[ts_guess.path]` | `cd.ts_path` |
| `[ts_guess.calculation]` | `cd.ts_calc` |
| `[postprocessing]` | `cd.postprocessing` |

```python
from ffits.datatype.calculation_data import CalculationData
from ffits.main import run_tsguess_mode

cd = CalculationData.from_default()        # or CalculationData.from_config("config.toml")
cd.system.charge = -1
cd.system.xtb_alpb_solvent = "water"
cd.ts_calc.start_structure = "product"

tsff, converged, energy, final_geom = run_tsguess_mode("struc1.xyz", "struc2.xyz", calcdata=cd)
```

`from_config` runs the {ref}`checks on the config <config-checks>`; values set
directly on the object are not checked.

## Example: scanning the mixing weights

The first call computes the xtb data and the FFs; the later calls read them
back, as described in {ref}`reusing earlier results <reuse-results>`. Each
weight gets its own TS FF file and TS guess:

```python
import shutil
from ffits.datatype.calculation_data import CalculationData
from ffits.main import run_tsguess_mode

results = {}
for i, w_p in enumerate([0.3, 0.4, 0.5, 0.6, 0.7]):
    cd = CalculationData.from_default()
    if i > 0:
        for calc in (cd.reactant_calc, cd.product_calc):
            calc.wbo_calc = calc.hessian_calc = calc.ff_parameterization = False
    cd.ts_calc.factor_reactant = 1 - w_p
    cd.ts_calc.factor_product = w_p
    cd.ts_path.ff_filename = f"tsff_{w_p}.csv"

    _, converged, _, geom = run_tsguess_mode("struc1.xyz", "struc2.xyz", calcdata=cd)
    shutil.copy("ts_guess.xyz", f"ts_guess_{w_p}.xyz")
    results[w_p] = (converged, geom)
```

## Lower-level building blocks

The run modes are thin wrappers. To go one level deeper, e.g. to reuse prepared
structures for many TS FFs without reading files, see
{func}`ffits.ts_guess.guess.prepare_structures`,
{func}`ffits.ts_guess.mix_ff.create_tsff` and
{func}`ffits.ts_guess.guess.get_ts_guess`. All modules are listed in the
{doc}`api`.

## Log output

The command line sets up logging itself. In Python, FFiTS logs through the
standard `logging` module; to see the messages:

```python
from ffits.io.logging_config import setup_logger

setup_logger("INFO")    # or "DEBUG"
```
