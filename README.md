<div align="center">
<img src="logo.png" alt="logo" width="400" />
</div>



# FFiTS

<!-- BADGES-START -->
![License](https://img.shields.io/badge/License-BSD--3--Clause-blue) ![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14-blue) ![coverage](https://img.shields.io/badge/coverage-85.5%25-green)
<!-- BADGES-END -->

***Force Field-interpolated Transition States***

**Author:** *Daria Babushkina*  
**Version:** 0.9.3  
**Status:** Development   
**Python:** 3.12, 3.13, 3.14 (tested)     
**License:** BSD-3-Clause   


FFiTS generates a transition state (TS) guess from a reactant and a product structure:

1. **Preliminary data**: Hessian and Wiberg bond orders of both structures with [`xtb`](https://github.com/grimme-lab/xtb) (GFN2-xTB, tested with 6.7.1).
2. **Parameterization**: a harmonic force field (FF) for reactant and product, fitted to the xtb Hessians.
3. **TS guess**: the two FFs are mixed into a TS FF; its minimum is the TS guess.

## Documentation

The full documentation (run modes, examples, all config options, output files, theory and API reference) is in [`docs/source/`](docs/source/) and is published on the GitLab Pages of this project. Build it locally with

```bash
make docs        # open docs/_build/index.html
```

## Installation

Requires Python 3.12–3.14, `gfortran` and `cmake`; `xtb` must be on your `PATH` to run.

```bash
git clone git@gitlab.git.nrw:rwth-bannwarthlab/ffits.git
cd ffits
python -m venv venv
source venv/bin/activate
make install-dev
```

## Usage

| Mode | Command | Main output |
|------|---------|-------------|
| TS guess (default) | `ffits reactant.xyz product.xyz` | `ts_guess.xyz` |
| Optimization on a given FF | `ffits struc.xyz --opt ff.csv` | `optimized.xyz` |
| Reaction path with `N` frames | `ffits reactant.xyz product.xyz --reaction_path N` | `path_trj.xyz` |
| FF of a single structure | `ffits struc.xyz --parameterize` | `ff1.csv` |

Common options: `--config config.toml`, `--charge`, `--multiplicity`, `--debug`, `--timing`.

From Python:

```python
from ffits.main import run_tsguess_mode

tsff, converged, energy, final_geom = run_tsguess_mode("reactant.xyz", "product.xyz")
```
