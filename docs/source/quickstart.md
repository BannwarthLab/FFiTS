# Quickstart

This page runs one TS guess with default settings. The example is the
keto–enol tautomerization of acetaldehyde to vinyl alcohol (reaction 34 of the
Zimmerman benchmark set), a 1,3-hydrogen shift. The structures are shipped in
`tests/examples/small_single_molecule/`.

## 1. Prepare the structures

Reactant and product are plain xyz files (coordinates in Å) with **the same atoms
in the same order**. FFiTS does not map atoms between the two structures, so atom
*i* in the reactant must be atom *i* in the product.

```{literalinclude} ../../tests/examples/small_single_molecule/struc1.xyz
:caption: struc1.xyz (acetaldehyde, reactant)
:language: text
```

```{literalinclude} ../../tests/examples/small_single_molecule/struc2.xyz
:caption: struc2.xyz (vinyl alcohol, product)
:language: text
```

Atom 7 (a methyl H in the reactant) becomes the hydroxyl H in the product.

:::{tip}
Both structures should be minima on the level of theory used for the Hessians
(GFN2-xTB by default). If they come from another method, set
`geometry_optimization = true` (see {doc}`configuration`) so that xtb
pre-optimizes them. The Hessian fit assumes a minimum: at a non-stationary
geometry the FF is fitted to the wrong curvature.
:::

## 2. Run FFiTS

```bash
mkdir run_34 && cd run_34
cp ../tests/examples/small_single_molecule/struc{1,2}.xyz .
ffits struc1.xyz struc2.xyz
```

Without a config file every option has its default value, and the molecule is
treated as neutral singlet. For a charged or open-shell system, add
`--charge` / `--multiplicity` (see {doc}`run_modes`).

## 3. Read the output

FFiTS prints a header, the full input (all config values, also the defaults),
the setup (xtb calculations and the FF fits) and the TS optimization. By
default the TS FF is optimized twice, once starting from the reactant and once
from the product, and the result with the lower xtb energy is kept:

```text
[INFO] TS guess from reactant: xtb energy = -10.21857209 Eh, converged = True
[INFO] TS guess from product: xtb energy = -10.21857201 Eh, converged = True
[INFO] Using TS guess optimized from reactant (lower xtb energy -10.21857209 Eh).
```

The most important files are:

| File | Content |
|------|---------|
| `ts_guess.xyz` | **The TS guess.** |
| `trj_ts_guess.xyz` | Optimization trajectory on the TS FF that led to `ts_guess.xyz` |
| `tsff.csv` | The TS force field |
| `ff1.csv`, `ff2.csv` | Fitted force fields of reactant and product |
| `wbo1`, `wbo2`, `struc1.hess`, `struc2.hess` | xtb WBOs and Hessians |

The full list is in {doc}`output_files`.

## 4. Use the TS guess

`ts_guess.xyz` is a starting point, not a saddle point. Typically it is
refined with a TS optimizer, for example with ORCA on the GFN2-xTB level:

```text
! XTB OptTS Freq
%geom
  Calc_Hess true
end
* xyzfile 0 1 ts_guess.xyz
```

Check that the optimized TS has exactly one imaginary frequency and that its
mode connects the reactant and the product (e.g. by an IRC).

## Next steps

- Reuse the xtb data of this run, change the mixing factors, or start from a
  custom geometry: {doc}`examples`.
- Generate a whole path between reactant and product: {doc}`run_modes`.
