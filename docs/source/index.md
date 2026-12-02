# FFiTS

***Force Field-interpolated Transition States***

FFiTS generates a **transition state (TS) guess** from a reactant and a product
structure. It builds a harmonic force field (FF) for each of the two minima,
mixes them into a TS force field and optimizes a geometry on that TS force field.
The minimum of the TS force field is the TS guess. It is meant as the start
geometry of a proper TS optimization (e.g. `OptTS` in ORCA), not as a converged
TS itself.

```text
 reactant.xyz ──► xtb Hessian + WBO ──► reactant FF (ff1.csv) ─┐
                                                               ├─► TS FF (tsff.csv) ──► optimize ──► ts_guess.xyz
 product.xyz  ──► xtb Hessian + WBO ──► product FF  (ff2.csv) ─┘
```

1. **Preliminary data.** The Hessian and the Wiberg bond orders (WBOs) of both
   structures are calculated with [xtb](https://github.com/grimme-lab/xtb)
   (GFN2-xTB, tested with xtb 6.7.1).
2. **Parameterization.** For each structure, a harmonic FF is set up from the
   bond topology and its parameters are fitted to the xtb Hessian, so that the
   FF reproduces the curvature at the minimum.
3. **TS force field and optimization.** Parameters and reference values of the
   two force fields are mixed into the TS FF. A geometry optimization on the
   TS FF gives the TS guess.

Besides this default mode, FFiTS can optimize any structure on a given FFiTS force
field, parameterize the force field of a single structure, and generate a whole
reaction path. See {doc}`run_modes`.

## Where to start

- New to FFiTS: {doc}`installation`, then {doc}`quickstart`.
- Choosing what to run: {doc}`run_modes`.
- Worked examples for common tasks: {doc}`examples`.
- All config keywords: {doc}`configuration`.
- What each output file contains: {doc}`output_files`.
- How the force fields are built and mixed: {doc}`theory`.
- Calling FFiTS from Python: {doc}`python_api` and the {doc}`api`.

```{toctree}
:maxdepth: 2
:caption: User guide
:hidden:

installation
quickstart
run_modes
examples
configuration
output_files
```

```{toctree}
:maxdepth: 2
:caption: Background
:hidden:

theory
```

```{toctree}
:maxdepth: 2
:caption: Python
:hidden:

python_api
api
```

```{toctree}
:maxdepth: 1
:caption: Project
:hidden:

development
changelog
```
