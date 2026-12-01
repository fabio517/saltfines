# Using saltfines

This page is the English reference for the command line, the Python API and
the output files. The in-depth guides in the package
([`README.md`](../saltfines/README.md), [`GUIA.md`](../saltfines/GUIA.md),
[`SENSIBILIDADE.md`](../saltfines/SENSIBILIDADE.md)) and the messages printed
by the program are in Portuguese; a short glossary is at the end.

All commands are run as `saltfines <command>` (after `pip install`) or
`python -m saltfines <command>` (from the repository root). Set
`OMP_NUM_THREADS=1` (see [INSTALL.md](INSTALL.md)).

## Units and scales

The 1D model is written in normalised variables. In the default case the
domain length is `domain_length = 100`, the Darcy velocity `u_darcy = 1` and
the porosity `porosidade = 0.3`, so one pore volume is injected in
`t = φ L / u = 30` time units. Horizons are given in **pore volumes injected
(PVI)**. All phase and solid amounts are volume fractions. The skin is computed
from the damage profile read on a radial annulus (Hawkins), with the well and
drainage radii as parameters.

The model solves nine conservation laws, for the fields `C` (total CO₂), `Y`
(dissolved salt), `A` (suspended salt crystals), `M` (dissolved mineral), `P`
(suspended fines), `Sa` (retained salt), `Sf` (retained fines), `D` (pore
volume opened by dissolution) and `N` (fines still attached to the rock).
Saturations, salinity, porosity and `k/k0` are derived from them.

## Default case and legacy case

| | default case | legacy case |
|---|---|---|
| how to get it | `Params()`, `saltfines template`, `saltfines/caso_base.json` | `Params.legado()`, `saltfines/exemplos/caso_legado.json` |
| equilibrium constants | from PHREEQC 3.8.6 (`pitzer.dat`) at 50 °C, 150 atm, NaCl 2.5568 mol/kgw, each in the volume basis the equations use | earlier aggregated values (`omega_0`, `c_s` in mass basis) |
| water carried by the gas `c_w` | 0.00156 | 0.08 |
| `omega_0`, `c_s`, `c_g`, `c_e` | 0.0651, 0.1441, 0.0263, 0.00117 | 0.13, 0.26, 0.16, 0.015 |
| typical horizon | 10 PVI (dry-out advances about 0.3 % of the domain per PVI) | 0.35 PVI (dry zone forms within fractions of a PVI) |
| cost of one case (1000 cells) | about 20 min | about 2.5 min |
| used by | `run`, `template`, `evaluate` by default; the article's base case starts from it (with changes documented in `reproducibility/`) | scenario catalogue (`cases`, `batch`), `verify`, most simulating tests, earlier published results |

Everything that is not thermodynamic (relative permeabilities, viscosities,
kinetics, fines and damage coefficients) is the same in both cases. The
legacy case inflates the precipitated salt by about 2× because of the mass
basis of `omega_0` and `c_s`; `saltfines chemistry` prints that audit. The
legacy case is kept because it reproduces earlier results exactly and because
every mechanism shows up in seconds, which makes it suitable for tests and
quick experiments. The article's base case is the default case with a few
parameters changed (fines inventory and fluid viscosities); the runs and their
parameters are documented in
[`reproducibility/README.md`](../reproducibility/README.md).

## Command-line reference

Options shared by the simulating commands:

| option | meaning |
|---|---|
| `--params FILE.json` | read the case from a JSON file before applying `--set`. Accepts a full `Params` dump (`params --json`, or the `*_params.json` written next to results), a case file from `template`, or a calibration file from `chemistry --calibration`. Missing keys take the default-case value. |
| `--set NAME=VALUE` | override any `Params` field; repeatable (`--set tau_salt=0.5 --set use_pressure_control=true`) |
| `--cells N` | number of cells (`mesh_cells`) |

### `run`: one 1D case with output files

```bash
saltfines run [--params F.json] [--set N=V ...] [--cells N] [--pvi 10] [--sample 0.25] [--outdir resultados_padrao] [--prefix padrao]
```

Runs to `--pvi` (default 10), sampling every `--sample` PVI, and writes the
files listed under [Outputs](#outputs). `--pvi` is not read from the JSON
file: when running the legacy case pass it explicitly, e.g.
`saltfines run --params saltfines/exemplos/caso_legado.json --pvi 0.35 --sample 0.02`.
Before marching, `run` prints the kinetic length scales against the cell size
and warns if the mesh does not resolve them.

### `fivespot`: 2D quarter five-spot

```bash
saltfines fivespot --mesh saltfines/exemplos/fivespot.msh [--params F.json] [--set N=V] [--pvi 0.2] [--sample 0.02] \
                   [--rate 1.0] [--well-radius 0.1] [--inlet-center 0 0] [--pressure-every 1] [--no-skin-ref] \
                   [--outdir resultados_fivespot] [--prefix fivespot]
```

Same physics, with the velocity from a mixed Raviart–Thomas/DG0 Darcy solve
that sees the damage. The mesh (Gmsh `.msh`) must mark the injector (1) and
the producer (2); the outer wall is deduced as the complement. `--rate` is the
injected rate that fixes the PVI scale; `--pressure-every K` solves the
pressure every K transport steps (IMPES-like); `--no-skin-ref` skips the
undamaged reference solve, halving the Darcy work but losing the split of
the skin into permeability and mobility parts. The example mesh has 1796
cells; `exemplos/fivespot_mesh_generator.py` regenerates it.
Pressure-limited injection is not available in 2D.

The time-step cap is set from the local Courant number. `dt_max` in `Params`
is calibrated for the uniform 1D mesh; on the unstructured mesh, refined near
the wells, it would give a Courant number of order 50 in the injector cells.
`FiveSpotModel` therefore lowers `dt_max` to `COURANT_LOCAL` (2) times
`local_time_scale()`, the smallest cell residence time
min_K φ0 |K| / Q_K, where Q_K is the Darcy flux leaving cell K. A smaller
`dt_max` given by the user is kept.

### `verify`: numerical verification

```bash
saltfines verify --quick     # about a minute
saltfines verify             # adds mesh refinement studies, about 20 min
```

Checks the gas–brine flash identity on the actual UFL code, the instantaneous
limit `tau_salt → 0` of the crystallisation kinetics, the kinetic length
scales against the mesh, the mass balances, and (full mode) observed
convergence orders.

### `resolution`: kinetic length scales vs cell size

```bash
saltfines resolution [--params F.json] [--set N=V] [--cells N]
```

Lists the crystallisation (`u τ_s/φ0`), filtration (`1/λ`), dissolution and
detachment lengths in cells and recommends a cell count (each scale should
span at least 5 cells for monotone convergence).

### `params`: show or write a full parameter set

```bash
saltfines params [--params F.json] [--set N=V] [--cells N] [--json OUT.json]
```

Prints every `Params` field (or writes it with `--json`) and the typical
campaign factors.

### `template`: write an editable case file

```bash
saltfines template [CASO.json] [--cells N] [--set N=V] [--force]
```

Writes the default case in the black-box format (default name
`caso_base.json`): `resposta` (response), `pvi` (horizon), `amostragem_pvi`,
`parametros` grouped by topic, and `fatores` (campaign factors with `baixo`/
`alto` levels).

### `evaluate`: one case → response

```bash
saltfines evaluate CASO.json [--pvi P] [--cells N] [--set N=V] [--out RESULT.json] [--raise]
```

Runs one case and prints the response (default `skin_k`) and the other
observables. `--out` saves the response, all observables and the resolved
parameters in JSON. Failures are reported, not raised, unless `--raise`.

### `campaign`: a design matrix → CSV table

```bash
saltfines campaign CASO.json MATRIZ [--out r.csv] [--workers N] [--pvi P] [--cells N] [--set N=V] \
                   [--formato br|en] [--no-resume] [--no-fail-fast] [--check]
```

`MATRIZ` is a Design-Expert export (`.txt`, tab separated: StdOrder,
RunOrder, then one coded column per factor A, B, C, ...) or a `.csv`. Coded
levels −1/+1 are mapped to the `baixo`/`alto` values in the case's `fatores`.
Each run is one process (`--workers` in parallel). The table is written as
runs finish and **resumed** if it already exists (`--no-resume` redoes
everything); the resolved case is saved next to it (`r.caso.json`).
`--formato br` (default) writes `;` separators and decimal commas for
spreadsheet software in Portuguese locale; `--formato en` writes `,` and `.`.
`--check` only validates the case and the matrix and lists the parameter
values of each run. The campaign aborts after three consecutive instant
failures unless `--no-fail-fast`. Example:

```console
$ saltfines campaign saltfines/exemplos/caso_3_fatores.json saltfines/exemplos/matriz_2_3.txt --out r.csv --workers 8
[campanha] 8 ensaios | 8 pendentes | 0 recuperados | 8 processo(s)
[   1/8] StdOrder    2 | skin_k =      113.387 |   1.4 min | ETA 0.02 h
...
[campanha] concluida: 8/8 ensaios, 0 falha(s), 0.03 h nesta sessao
```

### `physics`: the mechanism catalogue

```bash
saltfines physics [--mechanism NAME]
```

Seventeen named mechanisms (`deslocamento`, `dissolucao_co2`, `evaporacao`,
`precipitacao_de_sal`, `filtracao_de_sal`, `encalhe`, `dissolucao_mineral`,
`liberacao_de_finos`, `inventario_de_finos`, `destacamento_por_menisco`,
`filtracao_de_finos`, `arraste_pelo_gas`, `amplificacao_da_filtracao`,
`dano_por_sal`, `dano_por_finos`, `kozeny_carman`, `dano_seletivo_ao_gas`),
each with the law that implements it, the parameter values that switch it off
and the inventories that must then vanish (checked by the tests). All but the
displacement can be switched off.

### `cases` and `batch`: named scenarios

```bash
saltfines cases [--case NAME]
saltfines batch [--quick] [--group escada|isolamento|referencia] [--case NAME ...] [--csv OUT.csv]
```

Sixteen scenarios on the legacy case: the development ladder (`escada`, one
mechanism added per step, from `imiscivel` to `completo`), the isolation
group (`so_sal`, `so_finos`, `sem_acoplamento`) and references (`sem_dano`,
`equilibrio`, `calibrado`). Each declares invariants that `batch` checks
(`OK` per scenario, then cross-scenario comparisons). `--quick` uses a smaller
domain and horizon (the ladder takes a few minutes).

### `chemistry`: audit of the equilibrium constants

```bash
saltfines chemistry                          # unit/basis audit of the legacy constants (no PHREEQC needed)
saltfines chemistry --calibration out.json   # write the converted legacy constants
saltfines chemistry --benchmarks             # PHREEQC test cases (needs phreeqpython)
saltfines chemistry --refresh                # regenerate the stored table (needs phreeqpython)
```

PHREEQC is used offline only; the model reads stored constants and never
calls PHREEQC during a simulation. See
[`saltfines/chemistry/README.md`](../saltfines/chemistry/README.md).

## Python API

`Params` is the single configuration object (a validated dataclass);
`Model` holds the mesh, the solver and the adaptive time marching.

```python
from saltfines import Model, Params, physics
from saltfines.outputs import Recorder

p = Params.legado(mesh_cells=200)        # or Params() for the default case
m = Model(p)

rec = Recorder(m, "api_out", prefix="demo")   # optional: CSV, VTK, figures
for pvi in (0.05, 0.10):
    m.advance_to_pvi(pvi)
    rec.sample()
rec.close()

obs = m.observables()
print(m.pvi, obs["skin_k"], obs["skin_ap"], obs["salt_err"])
# 0.1 53.93 6.83 2.2e-12

prof = m.profile("S_g", "Sa", "kappa")   # dict of numpy arrays ordered by x, plus "x"

# switch mechanisms off
q = Params(**physics.disable("dissolucao_mineral", "inventario_de_finos"))
print(physics.active(q))
```

Main entry points:

| object | use |
|---|---|
| `Params(**fields)`, `Params.legado(**fields)` | default / legacy case with overrides; `p.replace(...)`, `p.to_json(path)`, `Params.from_json(path, **overrides)` |
| `Model(p)` | 1D model; `advance_to_pvi(pvi)`, `advance_to(t)`, `step()`, `m.t`, `m.pvi`, `observables()`, `balance_errors()`, `field(name)`, `profile(*names)`, `length_scales()`, `cells_recommended()` |
| `FiveSpotModel(p, "fivespot.msh", rate=1.0)` | 2D quarter five-spot (same methods; `observables()["skin"]`) |
| `evaluate(case, overrides)` | black box: case JSON (path or `CaseFile`) → `Evaluation` (`.resposta`, `.observaveis`) |
| `run_campaign(case, matrix, out_csv, workers=N)` | black-box campaign, same as the CLI |
| `physics.disable(*names)`, `physics.active(p)` | mechanism switches |

Observables returned by `Model.observables()`:

| key | meaning |
|---|---|
| `t`, `pvi` | time and pore volumes injected |
| `skin_k` | skin from the absolute permeability (formation damage, Hawkins) |
| `skin_ap` | apparent skin, including the change of total mobility (what a well test would see) |
| `RD`, `RD_ap` | damage ratio `1 + s/(ln(r_e/r_w) − 3/4)` from `skin_k` / `skin_ap` |
| `RP`, `IP_ratio` | productivity and injectivity ratios, `1/RD` |
| `FD` | damage factor `1 − 1/RD` |
| `k_glob` | harmonic mean of `k/k0` over the domain |
| `J` | column impedance relative to the initial one |
| `salt_err`, `fines_err`, `water_err` | balance defects; salt and fines at round-off, water measures the uniform-velocity approximation |
| `u_ratio`, `p_ratio` | rate and well overpressure relative to nominal (pressure-limited injection; 1 and `RD_ap` at imposed rate) |

Profiles and fields accept the names `S_g`, `S_l`, `omega` (salinity), `A`,
`Sa`, `P`, `Sf`, `N`, `M`, `phi`, `kappa` (`k/k0`).

Simulation results are not printed by the physics modules; only `cli.py`
formats text and only `outputs.py` writes files.

## Outputs

`saltfines run` (and `Recorder` in the API) writes, in `--outdir` with
prefix `--prefix` (defaults `resultados_padrao/padrao_*`):

| file | contents |
|---|---|
| `<prefix>_historico.csv` | one row per sample: `t, pvi, k_glob, J, skin_k, skin_ap, RD, RP, FD, IP_ratio, salt_err, fines_err, water_err, u_ratio, p_ratio` |
| `<prefix>_campos.pvd` + `<prefix>_campos/*.vtu` | fields at each sample, for ParaView |
| `<prefix>_perfis.png` | final profiles along the domain |
| `<prefix>_skin.png` | history of the damage indicators |
| `<prefix>_params.json` | the complete parameter set of the run (reusable with `--params`) |

`saltfines fivespot` writes the same set (no profile figure) with prefix
`fivespot`; its CSV columns are
`t, pvi, k_glob, dp, J, skin, skin_k, skin_mob, II_ratio, p_inj, q_in, q_wall, salt_err, fines_err, water_err`,
and the VTK files also hold the velocity and the pressure.

**Opening in ParaView.** File → Open → `<prefix>_campos.pvd` → Apply. The
time steps of the `.pvd` are the samples. The fields are cell data (DG0)
named `Saturacao_gas`, `Saturacao_liquido`, `Salinidade_omega`,
`Sal_suspenso`, `Sal_retido`, `Finos_suspensos`, `Finos_retidos`,
`Finos_aderidos`, `Mineral_dissolvido`, `Porosidade`, `k_sobre_k0`. In 1D use
*Plot Over Line* (or *Plot Data*) for profiles.

`evaluate --out` writes a JSON file with `resposta`, `resposta_nome`,
`observaveis` and `parametros`; `campaign` writes the CSV table (one row per
run: StdOrder, RunOrder, coded factors, `resposta`, every observable, number
of steps, cuts, wall time, status and error message) and `<table>.caso.json`.

## Pressure-limited injection

By default the rate is imposed and damage appears as rising well pressure.
With `--set use_pressure_control=true --set pressure_ceiling=1.5` the rate is
reduced whenever the well overpressure would exceed `pressure_ceiling` times
its initial value, and damage appears as lost rate (`u_ratio < 1`). Horizons
remain in injected volume (`m.pvi` integrates `u dt`). 1D only. Details and
the control law are in the package README (section *Injeção limitada por
pressão*).

## Glossary of printed terms

| Portuguese | English |
|---|---|
| caso, caso padrão, caso legado | case, default case, legacy case |
| parametros, fatores, baixo/alto | parameters, factors, low/high level |
| resposta | response |
| ensaio, campanha, matriz | run, campaign, design matrix |
| passos, corte(s) | time steps, step cuts |
| balanço (sal, finos, água) | balance (salt, fines, water) |
| skin aparente | apparent skin |
| celulas, malha | cells, mesh |
| escala limitante | limiting length scale |
| zona seca, secagem | dried zone, dry-out |
| encalhe | stranding |
| finos aderidos / retidos / suspensos | attached / retained / suspended fines |
| sal retido / suspenso | retained / suspended salt |
| lote, cenário, escada | batch, scenario, development ladder |
| gravado em, saída | written to, output |
