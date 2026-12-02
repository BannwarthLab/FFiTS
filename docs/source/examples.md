# Examples

Each example is self-contained. The structures used are shipped in
`tests/examples/`:

- `small_single_molecule/`: acetaldehyde → vinyl alcohol (1,3-H shift, 7 atoms)
- `h2_elimination/`: ethane → ethylene + H₂ (8 atoms)

The config files of this page are in `docs/source/examples/` and can be copied
directly.

:::{note}
Atom indices in force-field files and in the FFiTS output are **0-based**
(the first atom of the xyz file is atom 0). Lengths in force-field files are in
**bohr**, angles in **radians**. Coordinates in xyz files are in Å.
:::

## Charged system in solvent

Charge and multiplicity can be given on the command line:

```bash
ffits reactant.xyz product.xyz --charge -1 --multiplicity 1
```

Implicit solvation (ALPB in xtb) needs the config file:

```{literalinclude} examples/solvated_anion.toml
:caption: solvated_anion.toml
:language: toml
```

```bash
ffits reactant.xyz product.xyz --config solvated_anion.toml
```

The solvent affects all xtb calculations. A value given on the command line overrides the
config file; FFiTS prints a warning when the two differ.

(example-reuse)=
## Reusing a finished run and shifting the TS

The xtb calculations are the expensive part of a run. Once they
are done, the TS FF can be rebuilt with other settings in seconds. Here the TS guess is shifted towards the product :

```{literalinclude} examples/reuse_data.toml
:caption: reuse_data.toml
:language: toml
```

```bash
cd run_34                      # directory of a finished run
cp ts_guess.xyz ts_guess_r50_p50.xyz
ffits struc1.xyz struc2.xyz --config reuse_data.toml
```

:::{warning}
With `ff_parameterization = false` the FFs are taken as they are. If you change
anything that affects the FF terms (structures, `bo_treshold`,
`only_proper_dihedrals`), recompute them.
:::

## Reaction path for an H₂ elimination

```bash
mkdir path_h2 && cd path_h2
cp ../tests/examples/h2_elimination/struc{1,2}.xyz .
ffits struc1.xyz struc2.xyz --reaction_path 11
```

This optimizes 9 images with product weights from 0.09 to 0.91. The frames are in
`path_trj.xyz`, each with its relative xtb energy in the comment line, so the
energy profile can be read directly from it:

```bash
grep "kcal/mol" path_trj.xyz
```

or plotted:

```python
import matplotlib.pyplot as plt

energies = [float(line.split()[0])
            for line in open("path_trj.xyz") if "kcal/mol" in line]
plt.plot(energies, "o-")
plt.xlabel("frame")
plt.ylabel("xtb energy relative to reactant / kcal/mol")
plt.savefig("profile.png")
```

The highest frame is copied to `ts_guess.xyz`. Every image is also kept as
`ts_guess_<k>.xyz`, which is useful as a start geometry for a TS search or for
the next example.

## Starting the TS optimization from your own geometry

If the default TS guess ends in the wrong minimum (e.g. a rotamer you did not
expect), start the optimization from a geometry closer to the TS you are looking
for: an image of a reaction path, a structure from a previous TS search, or a
hand-modified geometry.

```{literalinclude} examples/custom_start.toml
:caption: custom_start.toml
:language: toml
```

```bash
cp path_h2/ts_guess_4.xyz my_start.xyz
ffits struc1.xyz struc2.xyz --config custom_start.toml
```

The start structure must contain the same atoms in the same order as the
reactant. Only the start geometry changes: the TS FF is the same as in the
default run. `start_structure = "product"` starts from the product instead.

(example-edit-tsff)=
## Editing a TS force field by hand

In the acetaldehyde example, H6 moves from C0 to O2. The forming O–H bond is the
row with `atoms = [2 6]` in `tsff.csv`:

```{literalinclude} ../../tests/examples/small_single_molecule/tsff.csv
:caption: tsff.csv (bond section)
:language: text
:lines: 1-8
```

The reference length of 2.363 bohr (1.25 Å) is the mixture of the O–H bond in
the product and the O···H distance in the reactant. To test a TS with a shorter
O–H bond, set it to e.g. 2.08 bohr (1.10 Å), either in vim or with
Python:

```python
from ffits.datatype.forcefield_data import ForceField

ff = ForceField(nat=7, ff_filename="tsff.csv", readff=True)
row = ff.bonds["atoms"] == (2, 6)
ff.bonds.loc[row, "reference_value"] = 2.08
ff.ff_filename = "tsff_short_OH.csv"
ff.write()
```

Then optimize on the edited FF, starting from the TS guess:

```bash
ffits ts_guess.xyz --opt tsff_short_OH.csv
```

The result is `optimized.xyz`. Increasing the `parameter` of a term makes it
stiffer (see {doc}`theory`).

## Checking a fitted force field

A force field fitted to the Hessian of a minimum should keep that minimum.
Optimizing the reactant on its own FF is a quick check:

```bash
ffits struc1.xyz --opt ff1.csv
```

For this example `optimized.xyz` should stay close to `struc1.xyz` if it is only one molecule. For separate structures, they might change the position in space, which would significantly relfect in an RMSD. 

## Structures from another method

Hessians and FFs in FFiTS are only meaningful at a minimum. For structures optimized with
another method, let xtb pre-optimize
them first:

```{literalinclude} examples/preoptimize.toml
:caption: preoptimize.toml
:language: toml
```

The optimized geometries are written as `opt_<name>.xyz` (e.g.
`opt_struc1.xyz`) and used for the rest of the run. FFiTS warns if a bond was formed or broken during the
pre-optimization, which usually means the input was not close to a minimum.

## Molecules with heavier elements

Bonds are defined by Wiberg bond orders. For pairs of two atoms from H to Ne,
the threshold is always 0.3. For pairs with a heavier atom (e.g. metal–ligand
bonds, which often have small WBOs), `bo_treshold` sets it:

```{literalinclude} examples/heavy_elements.toml
:caption: heavy_elements.toml
:language: toml
```

The default of 0.0 treats every pair with a positive WBO to a heavier atom as
bonded. Check the rows of type `bonds` in `ff1.csv` and `ff2.csv` against your
expectation.

## Using g-xTB

```{literalinclude} examples/gxtb.toml
:caption: gxtb.toml
:language: toml
```

g-xTB is used for all xtb calculations: pre-optimization, Hessians, WBOs and the
singlepoints that select the TS guess.

## Profiling a run

```bash
ffits struc1.xyz struc2.xyz --timing
```

writes `ffits_timing.log` with the time spent in the xtb calculations, the FF
fits, the TS FF construction and the optimization.
