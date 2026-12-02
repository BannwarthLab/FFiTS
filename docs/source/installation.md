# Installation

## Requirements

To install:

- Python 3.12, 3.13 or 3.14
- A Fortran compiler (`gfortran`) and `cmake`, to build the Fortran extension
  that evaluates force-field energies and derivatives

To run:

- [`xtb`](https://github.com/grimme-lab/xtb) on your `PATH`, or pointed to with
  `xtb_path` in the config file (see {doc}`configuration`). xtb calculates the
  Hessians, the Wiberg bond orders and the singlepoint energies. It is needed in
  every run mode except the optimization mode (`--opt`). Get it from the
  [xtb releases page](https://github.com/grimme-lab/xtb/releases) or via conda
  (`conda install -c conda-forge xtb`).

All Python dependencies (numpy, networkx, pandas, scipy, molbar, ...) are
installed automatically.

**Tested configurations** (see the CI in `.gitlab/.gitlab-ci.yml`):

| Component | Version |
|-----------|---------|
| OS | Rocky Linux 10, macOS Sonoma (14.5) |
| Compiler | GNU gfortran 15.2.0 |
| Python | 3.12, 3.13, 3.14 |
| xtb | 6.7.1 |

## Installing from source

```bash
git clone git@gitlab.git.nrw:rwth-bannwarthlab/ffits.git
cd ffits
python -m venv venv
source venv/bin/activate
make install-dev
```

`make install-dev` installs the requirements from `requirements-dev.txt`,
compiles the Fortran extension in place and installs the `ffits` package
together with the `ffits` command.

## Checking the installation

```bash
ffits --version
which xtb && xtb --version
```

A first test run with the example structures shipped in the repository is shown
in {doc}`quickstart`.

## Troubleshooting

xtb not found
: FFiTS stops with an error that lists three fixes: load the module
  (`module load xtb`), add the xtb `bin` directory to `PATH`, or set
  `xtb_path` in the `[system]` section of the config file.

g-xTB requested but not available
: With `use_gxtb = true` the xtb binary must support `--gxtb`. A binary
  without g-xTB support would silently run GFN2-xTB, so FFiTS checks the xtb
  output and stops in that case.

Rebuilding the Fortran extension
: After changing a `.f90` file, run `make install-dev` again (it removes the
  old `_skbuild` directory first).
