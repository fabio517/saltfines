# Installing saltfines

saltfines is a pure-Python package on top of
[Firedrake](https://www.firedrakeproject.org). Firedrake (which brings PETSc,
petsc4py and UFL) cannot be installed as a plain PyPI dependency, so it is a
**prerequisite**: install it first, then install saltfines into Firedrake's
virtual environment.

## Tested environment

| component | version |
|---|---|
| OS | Linux (x86_64) |
| Python | 3.12.3 |
| Firedrake | 2026.4.0 |
| PETSc / petsc4py | 3.25.0 |
| fenics-ufl | 2025.3.0 |
| numpy | 2.4.4 |
| matplotlib | 3.10.9 |
| pytest | 9.0.3 |
| phreeqpython (optional) | for `saltfines chemistry --refresh/--benchmarks` only |

Other recent Firedrake releases are expected to work, but only the versions
above were tested. The package declares `requires-python >= 3.10`.

## 1. Install Firedrake

Follow the official instructions at
<https://www.firedrakeproject.org/install.html>. They build PETSc and create
a Python virtual environment containing Firedrake. Activate that environment
before the next steps, for example:

```bash
source /path/to/venv-firedrake/bin/activate
python -c "import firedrake; print(firedrake.__file__)"
```

A CPU-only PETSc build is sufficient; saltfines runs serially (one process
per case; campaigns parallelise over cases with `--workers`).

## 2. Install saltfines

From the root of this repository (where `pyproject.toml` is), with the
Firedrake environment active:

```bash
git clone https://github.com/fabio517/saltfines
cd saltfines
pip install -e .            # editable install; or: pip install .
```

This installs the `saltfines` package, its two pip dependencies (numpy and
matplotlib, already present in a Firedrake environment) and the `saltfines`
console command (equivalent to `python -m saltfines`).

Optional extras:

```bash
pip install -e ".[test]"         # pytest
pip install -e ".[chemistry]"    # phreeqpython: offline PHREEQC recalibration
pip install -e ".[chemistry,test]"
```

`phreeqpython` ships IPhreeqc and the standard databases (`pitzer.dat`,
`phreeqc.dat`); no PHREEQC binary has to be configured. The model itself never
calls PHREEQC; the extra is needed only for `saltfines chemistry --refresh` and
`--benchmarks` and for the 5 tests that use it. (The scripts in
`reproducibility/` have their own requirements, listed in
[`reproducibility/README.md`](../reproducibility/README.md).)

Running without installing is also possible: from the repository root,
`python -m saltfines ...` imports the package from the working directory.

## 3. Threads

Set

```bash
export OMP_NUM_THREADS=1
```

before running. Firedrake prints a warning otherwise, and threaded BLAS
inside each PETSc process slows down the small serial solves of this model and
oversubscribes the machine when a campaign runs several cases in parallel.
The campaign runner sets it for its worker processes, but not for single runs.

## 4. Verify the installation

```bash
python -c "import saltfines; print(saltfines.__file__)"   # must point to this repository
saltfines --help
saltfines physics             # instant, does not need Firedrake
saltfines verify --quick      # about a minute; exercises Firedrake, the solver and the balances
```

`saltfines verify --quick` should end with the salt and fines balances at
round-off (about `1e-12`) marked `OK`. For a complete check run the test suite
from the repository root:

```bash
python -m pytest              # about 6 min: 235 passed, 66 skipped, 1 xfailed
```

The skips are the 61 slow convergence tests (`--runslow`) and the 5 tests that
need `phreeqpython`; the expected failure marks a feature not yet implemented
in `FiveSpotModel`.

## Troubleshooting

**Another copy of saltfines is imported.** If an older saltfines (for example
an editable install from another checkout) is installed in the same
environment, it can shadow this one. Check

```bash
python -c "import saltfines; print(saltfines.__file__)"
pip show saltfines
```

and either `pip uninstall saltfines` followed by `pip install -e .` from this
repository, or put this repository first on the path
(`PYTHONPATH=/path/to/saltfines python -m saltfines ...`). The test suite
always imports the copy next to it (`saltfines/tests/conftest.py` puts the
repository root first on `sys.path`).

**No network access.** `pip install` builds the package in an isolated
environment and downloads setuptools. Offline, with setuptools (>= 77)
already in the Firedrake environment:

```bash
pip install --no-build-isolation -e .
```

**`ModuleNotFoundError: No module named 'firedrake'`.** The Firedrake
environment is not active. Parts that do not simulate (`physics`, `cases`,
`template`, `campaign --check`, `chemistry`, the `Params` class and the case
file reader) work without Firedrake; `Model`, `FiveSpotModel` and every
command that runs a simulation need it, and the import error appears on first
use.

**PETSc warning about unused options.** Commands that run a simulation end
with a message such as

```text
WARNING! There are options you set that were not used!
Option left: name:--pvi value: 0.2 source: command line
```

PETSc scans the process command line and reports the saltfines flags as
unused PETSc options. It is harmless and can be ignored.

**Slow runs or an oversubscribed machine.** Check that `OMP_NUM_THREADS=1`
is set. With `saltfines campaign --workers N`, use at most one worker per
physical core.
