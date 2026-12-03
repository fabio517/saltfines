# saltfines

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24792339.svg)](https://doi.org/10.5281/zenodo.24792339)

**saltfines** simulates the injection of CO₂ into a saline aquifer with
coupled **kinetic salt (halite) precipitation** and **fines migration**, and
reports the resulting formation damage as a skin factor at the injection well.
Precipitated salt is described with the same structure as the fines: release,
transport in the phase that actually carries it, and capture by deep-bed
filtration; the two damage channels compound because the filtration
coefficient grows with the solid already retained. The model is a 1D finite
volume scheme (DG0, single-point upwind, implicit Euler) solved with a
monolithic semismooth Newton method over nine fields, written in
[Firedrake](https://www.firedrakeproject.org). The same residual also runs in a
2D quarter five-spot with a mixed Darcy pressure solver that sees the damage.

<p align="center">
  <img src="docs/media/plume-3d.gif" width="720"
       alt="Schematic 3D block of a saline aquifer: the CO2 displacement front and the dry-out front grow from the injection well">
</p>

This repository is the code and data availability companion of the manuscript
*Salt and fines near CO₂ injection wells: a coupled model with PHREEQC
chemistry, verified against MRST* (see [Citation](#citation)).

Key physics:

- two-phase CO₂–brine displacement (Brooks–Corey relative permeabilities),
  with local equilibrium only in the gas–brine partition (CO₂ dissolution and
  water evaporation into the gas, which dries out the near-well region);
- kinetic crystallisation of halite, transport of suspended crystals, capture
  by deep-bed filtration and by stranding where the water runs out;
- acid-driven mineral dissolution that opens pore space and releases fines;
  fines detachment by the drainage meniscus; fines transport in water and gas
  and their capture;
- one damage law for retained salt and fines (porosity reduction via
  Kozeny–Carman plus throat plugging), with a skin that separates the
  absolute-permeability damage (`skin_k`) from the change of mobility
  (`skin_ap`);
- imposed-rate injection (default) or rate limited by a bottom-hole pressure
  ceiling (`use_pressure_control`);
- salt and fines conserved to machine precision; every mechanism can be
  switched off individually (`saltfines physics`).

The default case is **thermodynamically consistent**: its five equilibrium
constants come from PHREEQC 3.8.6 (`pitzer.dat`) at 50 °C, 150 atm and NaCl
2.5568 mol/kgw. The article's base case (run `VISC` in
[`reproducibility/`](reproducibility/README.md)) is this default case with
three values changed: `sigma_ai = 0.004`, `visc_gas = 0.060` and
`visc_water = 0.798`. An earlier parameter set, the *legacy case*, is kept for
reproducibility of earlier results and for fast tests (see
[docs/USAGE.md](docs/USAGE.md#default-case-and-legacy-case)).

<p align="center">
  <img src="docs/media/mechanism.gif" width="900"
       alt="Animation of the article's base case: brine saturation, the two fronts, retained salt and fines, and permeability near the well from 0 to 10 PVI">
</p>

The animation above is the article's base case read from the stored results:
dry CO₂ displaces the brine, evaporates the residual brine near the well, and
leaves halite and fines behind the slow evaporation front. More pictures, with
explanations, are in the **[visual guide](docs/GALLERY.md)**.

## Repository layout

| path | contents |
|---|---|
| [`saltfines/`](saltfines/) | the Python package (model, CLI, black-box interface, tests, examples) |
| [`saltfines/README.md`](saltfines/README.md), [`GUIA.md`](saltfines/GUIA.md), [`SENSIBILIDADE.md`](saltfines/SENSIBILIDADE.md) | in-depth package documentation |
| [`saltfines/exemplos/`](saltfines/exemplos/) | example case files, an example design matrix, the five-spot mesh and its generator |
| [`saltfines/chemistry/`](saltfines/chemistry/) | offline audit/calibration of the equilibrium constants with PHREEQC (optional) |
| [`saltfines/tests/`](saltfines/tests/) | pytest suite |
| [`reproducibility/`](reproducibility/) | scripts and stored results that regenerate the numbers, tables and figures of the article ([README](reproducibility/README.md)) |
| [`docs/INSTALL.md`](docs/INSTALL.md) | installation and troubleshooting |
| [`docs/USAGE.md`](docs/USAGE.md) | CLI reference, Python API, outputs |
| [`docs/GALLERY.md`](docs/GALLERY.md), [`docs/media/`](docs/media/) | visual guide: images and animations of the problem, the model and the base case, with the scripts that make them |
| `pyproject.toml` | package metadata (`saltfines` 3.1.0) |

## Installation (short version)

Firedrake is a prerequisite and is **not** installed by pip from here.
Install Firedrake following the
[official instructions](https://www.firedrakeproject.org/install.html),
activate its virtual environment, then:

```bash
git clone https://github.com/fabio517/saltfines
cd saltfines
pip install -e .                 # optional extras: pip install -e ".[chemistry,test]"
export OMP_NUM_THREADS=1         # recommended for PETSc/Firedrake
saltfines --help
```

Tested with Python 3.12.3, Firedrake 2026.4.0, PETSc/petsc4py 3.25.0,
fenics-ufl 2025.3.0, numpy 2.4.4, matplotlib 3.10.9 and pytest 9.0.3 on Linux.
Details and troubleshooting: [docs/INSTALL.md](docs/INSTALL.md).

## Five-minute quickstart

The meaning of each output is given in [docs/USAGE.md](docs/USAGE.md). `saltfines` and `python -m saltfines`
are equivalent. The output snippets below were produced with the tested
environment.

**1. What the model contains** (instant; no Firedrake needed). Each mechanism,
the parameter value that switches it off, and the inventories that then vanish:

```console
$ saltfines physics
mechanism                    switched off with                  zeroes
deslocamento                 (not switchable)                   -
dissolucao_co2               c_g=0.0                            M, D
evaporacao                   c_w=0.0                            A, Sa
precipitacao_de_sal          omega_0=0.0                        Y, A, Sa
...
dano_por_sal                 beta_a=0.0                         -
dano_por_finos               beta_f=0.0                         -
```

**2. Ready-made scenarios** (instant): sixteen named scenarios in three groups,
built on the legacy case.

```console
$ saltfines cases
[escada]
  imiscivel          Pure two-phase displacement. No species crosses [...]
  ...
  completo           The meniscus now tears fines off during [...]
[isolamento]
  so_sal             Salt channel only. The fines leave the problem [...]
```

**3. Describe a case and evaluate it.** `template` writes the default case as
an editable JSON file; `evaluate` runs it and returns the skin. The default
case runs to 10 pore volumes injected (PVI) on 1000 cells, which takes about
20 minutes; for a first try, shorten the horizon and the mesh:

```console
$ saltfines template caso.json
[case   ] written to caso.json
$ saltfines evaluate caso.json --pvi 0.2 --cells 100
[case   ] caso.json | response skin_k | up to 0.2 PVI | 100 cells
  PVI  0.2000 | skin_k      22.8346 | steps    303
[skin   ] s = 22.835 | apparent s = 5.800 | RD = 3.940 | IP/IP_0 = 0.2538 | FD = 0.7462
[balance] salt -9.73e-14 | fines +6.48e-13 | water -2.34e-02
[time   ] 16.3 s | 303 steps | 0 cut(s)

skin_k = 22.8346
```

`s` is the skin from the absolute permeability, `apparent s` the apparent skin
including mobility, `RD` the damage ratio, `IP/IP_0` the injectivity ratio,
and `[balance]` the salt, fines and water balance defects (salt and fines close
to round-off; the water defect measures the uniform-velocity approximation).

**4. Numerical verification** (about a minute): flash identity, the
instantaneous limit of the crystallisation kinetics, mesh length scales and
mass balances.

```console
$ saltfines verify --quick
[1] flash identity: maximum error = 2.220e-16 (OK)
...
[5] mass balances (PVI 0.1):
      water  = -3.834e-03 (expected defect: measures hypothesis H3)
      salt   = +1.689e-12 (OK)
      fines  = +1.043e-12 (OK)
```

**5. A full run with output files** (legacy case, short horizon, about 30 s):

```console
$ saltfines run --params saltfines/exemplos/caso_legado.json --pvi 0.1 --sample 0.05 --cells 200 --outdir resultados
...
[skin   ] s = 53.929 | apparent s = 6.834 | RD = 7.943 | IP/IP_0 = 0.1259 | FD = 0.8741
[output ] csv     resultados/padrao_historico.csv
[output ] perfis  resultados/padrao_perfis.png
[output ] skin    resultados/padrao_skin.png
[output ] vtk     resultados/padrao_campos.pvd
[output ] params  resultados/padrao_params.json
```

Open `padrao_campos.pvd` in ParaView for the fields over time. Other examples:
the development ladder of scenarios (`saltfines batch --quick --group escada`,
a few minutes) and the 2D quarter five-spot
(`saltfines fivespot --mesh saltfines/exemplos/fivespot.msh --pvi 0.3 --params saltfines/exemplos/caso_legado.json`,
about 2 minutes).

## Describing a new case

The model can be used as a black box: a case in JSON goes in, a response
(by default `skin_k`) comes out.

1. `saltfines template caso.json` writes the default case. Edit the values in
   `parametros` (the groups are only for organisation), the horizon `pvi`, the
   response `resposta` (`skin_k`, `skin_ap`, `RD`, `RD_ap`, `RP`, `FD`,
   `k_glob`, `IP_ratio` or `J`), and, for a sensitivity study, the low/high
   levels in `fatores`.
2. `saltfines evaluate caso.json` runs one case (`--out aval.json` saves all
   observables and the resolved parameters).
3. `saltfines campaign caso.json matriz.txt --out r.csv --workers 8` runs a
   design matrix (Design-Expert `.txt` or `.csv`, coded levels −1/+1) in
   parallel; the CSV table is resumed if the run is interrupted. Use `--check`
   to validate the case and matrix without simulating. A worked three-factor
   example is
   [`saltfines/exemplos/caso_3_fatores.json`](saltfines/exemplos/caso_3_fatores.json)
   with [`matriz_2_3.txt`](saltfines/exemplos/matriz_2_3.txt) (8 runs, about
   two minutes with 8 workers).

The guides [`saltfines/GUIA.md`](saltfines/GUIA.md) (what the model does, the
mechanism catalogue, how to add a new species or mechanism) and
[`saltfines/SENSIBILIDADE.md`](saltfines/SENSIBILIDADE.md) (sensitivity
campaigns, factor levels, CSV format, run times) go deeper than this page.
The CLI reference is [docs/USAGE.md](docs/USAGE.md).

## Reproducing the article

[`reproducibility/`](reproducibility/) regenerates every number, table and
data figure of the manuscript from the stored simulation results, and contains
the scripts of the PHREEQC validation, the experimental fit, the review
studies and the MRST verification. Start with
[`reproducibility/README.md`](reproducibility/README.md).

## Testing

From the repository root, inside the Firedrake environment:

```bash
OMP_NUM_THREADS=1 python -m pytest                # about 6 min
OMP_NUM_THREADS=1 python -m pytest --runslow      # adds the convergence studies (much longer)
```

With the tested environment the fast suite gives 236 passed and 66 skipped.
Of the skipped tests, 61 are convergence studies that need
`--runslow` and 5 need the optional `phreeqpython` (`pip install -e ".[chemistry]"`).

## Citation

If you use saltfines, please cite the article and the archived software
release. Citation metadata is in
[`CITATION.cff`](CITATION.cff).

> Martins, F. F., dos Santos, T. D. Salt and fines near CO₂ injection wells:
> a coupled model with PHREEQC chemistry, verified against MRST. Submitted to
> *International Journal of Greenhouse Gas Control*.

> Martins, F. F., dos Santos, T. D. saltfines, version 3.1.0.
> Zenodo. https://doi.org/10.5281/zenodo.24792340

The DOI above is for version 3.1.0. The concept DOI
[10.5281/zenodo.24792339](https://doi.org/10.5281/zenodo.24792339) always
resolves to the latest archived version.

## Provenance

The `saltfines` package was developed in the research group's repository
`co2-injection` (folder `participants/fabio_martins/saltfines`) at the
University of Campinas (Unicamp). The validation, fitting and verification
scripts in `reproducibility/` come from the first author's research repository
(`CCS_Injetividade/07_validacao_saltfines`, `08_ajuste_experimental`,
`09_revisao_artigo` and `10_verificacao_mrst`), and the article analysis from
the manuscript's analysis folder. They are published here as a clean first
commit, without the history of those repositories. The package (code
comments, messages and guides) is in English; identifiers, parameter names
and data keys keep their original Portuguese names (e.g. `porosidade`,
`resposta`, `fatores`), and the notes in `reproducibility/` are in Portuguese.

## License

MIT; see [LICENSE](LICENSE).

## Acknowledgements

Special thanks are given to the Centro de Estudos de Energia e Petróleo
(CEPETRO) at the Universidade Estadual de Campinas (UNICAMP) for their support
throughout this research. This work was funded by PETRONAS.

## Contact

Questions, bug reports and suggestions: please open an issue at
<https://github.com/fabio517/saltfines/issues>.
