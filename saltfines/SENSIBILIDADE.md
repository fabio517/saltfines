# Sensitivity analysis with saltfines

How to use the model as a **black box**: parameters go in, a number comes out
(the formation-damage *skin*). This guide is for those who will plan and run
a sensitivity campaign (ANOVA, factorial design) and do not need to read the
code. Those who want to understand the model from the inside have the
[README](README.md) and the [GUIA](GUIA.md).

---

## 1. What the model computes

Dry CO₂ is injected into a one-dimensional saline aquifer. Water evaporates
into the gas, salt crystallizes and is captured, and the acidified brine
dissolves part of the rock and releases fine particles, which are also
captured. Retained salt and fines close pore throats and reduce porosity;
permeability drops and a *skin* appears at the injection well. All of this is
solved in a coupled way, and the formulation is described in Chapters 2 and 3
of the dissertation.

For a campaign, what matters is: **a case is a set of parameters; the result
is an observable at the end of injection** (by default 10 injected pore
volumes, PVI; see Section 1.1). The default observable is `skin_k`, the skin
computed from the absolute permeability (Hawkins formula). The other
observables always come out too, in the same table.

| response   | what it is |
|------------|---------|
| `skin_k`   | skin from the absolute permeability: formation damage in Hawkins' sense (**default**) |
| `skin_ap`  | apparent skin, which includes the total mobility: what a pressure test at the well would measure |
| `RD`, `RD_ap` | damage ratio, `1 + s/(ln(r_e/r_w) − 3/4)`, from `skin_k` and from `skin_ap` |
| `RP`, `IP_ratio` | productivity ratio and injectivity ratio, both `1/RD` |
| `FD`       | damage factor, `1 − 1/RD` (fraction of injectivity lost) |
| `k_glob`   | harmonic mean of `k/k0` over the domain |
| `J`        | column impedance, relative to the initial instant |

### 1.1 The default case and the legacy case

Since 16/10/2026 the default case (`saltfines template`, `caso_base.json`) is
**thermodynamically consistent**. The five equilibrium constants (`c_s`,
`omega_0`, `c_g`, `c_w`, `c_e`) come from PHREEQC at a single state (50 °C,
150 atm, NaCl 2.5568 mol/kgw), each on the volume basis in which the
equations use it (Section 5). With water in the gas at its physical value
(`c_w` 51 times smaller than before), drying near the well is slow: the dry
zone advances about 0.3 % of the domain per PVI. That is why the default
horizon went from 0.35 to 10 PVI. The numbers of the default case have not
been measured yet.

The previous case remains available as the **legacy case**, in
[`exemplos/caso_legado.json`](exemplos/caso_legado.json): it is the one of
the published results (CILAMCE paper, dissertation). In it, with 1000 cells
and PVI 0.35, the model gives `skin_k = 114.5`, `skin_ap = 10.9`,
`RD = 15.7` and `FD = 0.94`.

---

## 2. Installation

The model runs on [Firedrake](https://www.firedrakeproject.org/), which must
be installed beforehand (it is not installed by the `pip` below). It usually
lives in its own virtual environment; activate it and install the package
once:

```bash
source /caminho/para/venv-firedrake/bin/activate
git clone https://github.com/fabio517/saltfines
cd saltfines                # repository root, where pyproject.toml is
pip install -e .
saltfines --help
```

From then on the `saltfines` command works in any directory. Without
installing, the alternative is to always run from the repository root, with
`python -m saltfines` in place of `saltfines`.

`pip install -e .` downloads `setuptools` to build the package; on a machine
without network access, install `setuptools` first and use
`pip install --no-build-isolation -e .`.

Without Firedrake, the package still installs and the commands that do not
simulate work: `template`, `campaign --check`, `physics`, `cases` and
`chemistry`. This makes it possible to prepare and validate the case and the
matrix on an ordinary computer and take the files to the machine that has
Firedrake.

Recommendation for campaigns: `export OMP_NUM_THREADS=1` before running.
Firedrake gains nothing from several threads per process; the useful
parallelism is across cases (Section 4.5).

---

## 3. A case in five minutes

```bash
saltfines template caso.json        # 1. writes the default case for editing
# 2. open caso.json and change whatever you want
saltfines evaluate caso.json        # 3. runs (about 20 min) and prints the skin
```

To try the workflow in a few minutes, use the legacy case
(`saltfines evaluate saltfines/exemplos/caso_legado.json`, from the
repository root, about 2.5 min) or shorten the horizon (`--pvi 1`). The
output ends with a line such as `skin_k = 114.494` (this value is the legacy
case's). With `--out resultado.json` the full evaluation is saved: all
observables, the mass-balance errors, the parameters actually used, the
number of steps and the history of the response along the injection.

Quick overrides, without editing the file:

```bash
saltfines evaluate caso.json --set beta_a=2000 --set tau_salt=0.5
saltfines evaluate caso.json --cells 500 --pvi 0.2
```

A misspelled parameter name is rejected immediately, with the list of valid
names; a physically invalid combination (for example `omega_0` above `c_s`)
is too.

---

## 4. A campaign

### 4.1 The case file

`saltfines template` writes a JSON with this structure:

```json
{
  "_leia_me": ["..."],
  "versao": 1,
  "descricao": "Default saltfines case, thermodynamically consistent (...)",
  "resposta": "skin_k",
  "pvi": 10.0,
  "amostragem_pvi": 0.25,
  "parametros": {
    "dominio_e_numerica": {"domain_length": 100.0, "mesh_cells": 1000, "...": "..."},
    "petrofisica_e_fluidos": {"porosidade": 0.3, "...": "..."},
    "...": "..."
  },
  "variacao": 0.5,
  "fatores": {
    "A": {"parametro": "porosidade", "baixo": 0.15, "alto": 0.45, "descricao": "initial porosity phi0"},
    "B": {"parametro": "visc_gas", "baixo": 0.007, "alto": 0.021, "descricao": "CO2 viscosity"},
    "...": "..."
  }
}
```

* `parametros`: all model parameters, grouped only for readability (the
  group names do not matter; what counts is each parameter's name). The file
  is complete on purpose: kept together with the results, it reproduces
  them.
* `fatores`: the mapping between the columns of the run matrix (`A`, `B`,
  ...) and the parameters, with the physical values of levels `-1` (`baixo`)
  and `+1` (`alto`). The template writes sixteen typical factors, with levels
  at ±50 % of the default case; delete those that are not in your design and
  adjust the levels of those that remain. A `null` level uses the rule
  `base × (1 ∓ variacao)`.
* `resposta`: which observable goes into the `resposta` column of the table.
* `pvi`: the horizon. `amostragem_pvi` is the cadence at which the response
  is sampled; leave it as it is, it is the same as in the rest of the
  package.

Keys starting with `_` are comments and can be added freely.

### 4.2 The run matrix

It is the one Design-Expert exports and that the group already uses: one row
per run, no header, columns `StdOrder`, `RunOrder` and one per factor, in the
order in which the case declares them, with the levels coded `-1`/`+1`:

```
1	262	-1	-1	-1	-1
2	7	1	-1	-1	1
...
```

Tab, semicolon, comma or spaces work as separators; a decimal comma is
accepted, as are the encodings that Excel produces (UTF-8, "Unicode Text" in
UTF-16, and cp1252). With a header, the columns are recognized by name, which
allows two more things: using only some of the letters, and giving
**physical values directly**, without coding, with the parameter name in the
column:

```
StdOrder;porosidade;beta_a
1;0,25;1500
2;0,35;800
```

A complete example is in [`exemplos/`](exemplos/): `caso_3_fatores.json`
(three factors, 250 cells) and `matriz_2_3.txt` (the corresponding 2³
factorial). The example uses the constants of the legacy case, so that the
whole campaign runs in minutes; for results, start from `caso_base.json`.

### 4.3 Check and run

```bash
saltfines campaign caso.json matriz.txt --out resultados.csv --check
saltfines campaign caso.json matriz.txt --out resultados.csv
```

With `--check` nothing is simulated: the case and the matrix are validated
and the command lists, run by run, the physical values each one will use. It
is worth looking at this list before leaving a campaign of several hours
running.

Without `--check`, before anything is simulated all runs are converted into
parameters and validated; an impossible level is reported by its `StdOrder`
and nothing runs. Then, after each completed run:

* the whole table is rewritten, sorted by `StdOrder`;
* a progress line shows the value, the time of the run and the estimated
  completion time (median of the times × remaining runs).

The resolved case is saved next to the table (`resultados.caso.json`). Keep
the two together: this is what makes it possible to reproduce the campaign
months later.

### 4.4 The results table

One row per run, in `StdOrder` order, with the columns:

| column | content |
|--------|----------|
| `StdOrder`, `RunOrder` | copied from the matrix |
| `A`, `B`, ... | the coded levels (or the physical values, if the matrix was one of values) |
| `resposta` | **the number that goes into the ANOVA**: the observable chosen in `resposta` |
| `k_glob`, `J`, `skin_k`, `skin_ap`, `RD`, `RD_ap`, `RP`, `FD`, `IP_ratio` | all the observables, always |
| `salt_err`, `fines_err`, `water_err` | relative balance errors; salt and fines should stay at ~1e-12; water does not balance by a model assumption (~1e-2) |
| `pvi_final`, `passos`, `cortes`, `tempo_s` | numerical diagnostics of the run (final PVI, steps, step cuts, time in s) |
| `status`, `erro` | `ok` or `falhou` (failed), with the error message |

By default the table uses `;` as separator and a decimal comma, which is what
Portuguese-language Excel and Minitab read directly, and the same format as
the group's previous tables. For comma as separator and decimal point (R,
pandas), use `--formato en`.

A run that fails gets `status = falhou`, an empty response and the error
message; the campaign goes on and, at the end, the command exits with exit
code 2 (useful in scripts). Three consecutive failures in under five seconds
each indicate a configuration error rather than a bad point of the design,
and the campaign is aborted (disable with `--no-fail-fast`).

If the table is written inside the repository, remember that `.csv` files
are not in the group's `.gitignore`: put it in a `resultados/` folder
(ignored) or commit it on purpose.

### 4.5 Resume, parallelize, estimate the cost

**Resuming.** Running the same command again redoes only what is missing: the
runs with `status = ok` in the existing table are kept, and those that failed
are redone. Resuming is refused when the existing table was generated by
another case (any parameter, `--cells`, `--pvi`, `--set`, the response or the
levels different) or by another matrix, because mixing results of two cases
in one table is a silent way of corrupting the analysis; in those cases use
another `--out`, or `--no-resume` to redo everything. A
`resultados.csv.lock` file exists while the campaign runs and prevents a
second session from writing to the same table.

**Parallelism.** `--workers N` runs `N` runs at the same time, each in its
own process with its own Firedrake (about 360 MB of memory each). On an
eight-core machine, `--workers 8` divides the total time by eight.

**Cost.** Measured on the default case (PVI 10, one process, 20/10/2026):
with 1000 cells it takes 15 000 time steps (`dt_max = 0.02`) and 22 min per
run (`skin_k = 78.9`); with 400 cells, 17.7 min (`skin_k = 78.4`, 0.6 %
lower, but with the crystallization length at 2.7 cells, below the
recommended 5). The number of steps is set by the horizon and by `dt_max`,
not by the mesh, and each step is cheap (about 0.09 s, with two Newton
iterations on average), so reducing the mesh saves little. For 256 runs:
about 94 h in one process and 5 h with 20.

Measured on the legacy case (PVI 0.35, one process):

| cells | time per run | `skin_k` | 256 runs | 512 runs |
|--------:|-----------------:|---------:|------------:|------------:|
| 1000    | 2.6 min          | 114.5    | 11 h        | 22 h        |
| 500     | 1.2 min          | 116.8    | 5 h         | 10 h        |
| 250     | 0.55 min         | 120.4    | 2.4 h       | 4.7 h       |

The 1000-cell mesh is the one of the dissertation's base case and of the
default case. In the legacy case, for a screening of main effects, 500 cells
cost half with a systematic deviation of 2 % in the skin, which largely
cancels out in the estimation of the effects; below that the mesh no longer
resolves the crystallization length scale.
`saltfines resolution --params caso.json --cells N` tells whether the mesh
resolves the scales of your case (the kinetic parameters change the scales).
Choose the number of cells in the case itself (`mesh_cells`) or with
`--cells N` on the command line, which applies to all runs.

---

## 5. Parameter reference

All quantities are dimensionless and consistent with each other: with
`u_darcy = 1` and `domain_length = 100`, one time unit corresponds to
`u/(φ0 L) = 1/30` of an injected pore volume. Fractions are volumetric in the
equations; the origin of the equilibrium constants of the default case is
given at the end of this section.

**Domain and numerics** (`dominio_e_numerica`)

| parameter | base | meaning |
|---|---:|---|
| `domain_length` | 100 | length of the 1D domain |
| `mesh_cells` | 1000 | number of cells (Δx = L/N); see the cost table |
| `dt_init` | 0.005 | initial time step; the controller adjusts it |
| `dt_min` | 1e-7 | minimum step; below it the run is declared failed |
| `dt_max` | 0.02 | cap on the adaptive step |

**Petrophysics and fluids** (`petrofisica_e_fluidos`)

| parameter | base | meaning |
|---|---:|---|
| `porosidade` | 0.30 | initial porosity φ0 |
| `visc_gas` | 0.014 | CO₂ viscosity |
| `visc_water` | 0.55 | brine viscosity |
| `u_darcy` | 1.0 | total Darcy velocity, uniform; sets the time scale |

**Gas–brine equilibrium** (`equilibrio`)

| parameter | base | legacy | meaning |
|---|---:|---:|---|
| `c_g` | 0.026302 | 0.16 | CO₂ dissolved in the saturated brine, as apparent swelling of the brine |
| `c_w` | 0.0015588 | 0.08 | water carried by the saturated gas (vapour), by volume |
| `c_s` | 0.14410 | 0.26 | halite solubility, in crystal volume per volume of **CO₂-saturated** brine |
| `omega_0` | 0.065135 | 0.13 | initial aquifer salinity, in crystal volume per volume of **CO₂-free** brine; must be ≤ `c_s` |

**Relative permeabilities, Brooks–Corey** (`brooks_corey`)

| parameter | base | meaning |
|---|---:|---|
| `s_gr`, `s_wr` | 0; 0.558 | residual gas and water saturations |
| `n_g`, `n_w` | 3.2; 2.9 | gas and water exponents |
| `krg_max`, `krw_max` | 0.3319; 1.0 | end points |

**Salt kinetics** (`cinetica_do_sal`)

| parameter | base | meaning |
|---|---:|---|
| `tau_salt` | 0.2 | relaxation time of crystallization and redissolution; defines the scale `u·τ/φ0` that the mesh must resolve |
| `lambda_salt` | 0.5 | filtration coefficient of the crystals (1/length) |
| `tau_strand` | 0.05 | stranding time of the suspended crystals when the water dries out |
| `sl_film` | 0.02 | water saturation below which stranding acts |
| `chi_gas_salt` | 0.0 | fraction of the crystals transported by the gas (0 to 1) |
| `use_stranding` | true | switches stranding on or off |

**Fines** (`finos`)

| parameter | base | meaning |
|---|---:|---|
| `sigma_ai` | 0.04 | initial inventory of fines attached to the rock |
| `b_mrf` | 1.0 | exponent of the maximum retention function |
| `tau_men` | 0.1 | time of meniscus detachment |
| `use_meniscus` | true | switches meniscus detachment on or off |
| `lambda_fines` | 0.5 | filtration coefficient of the fines (1/length) |
| `b_lambda` | 5.0 | amplification of filtration by the already retained solid |
| `chi_gas_fines` | 1.0 | fraction of the fines transported by the gas (0 to 1) |

**Mineral dissolution** (`dissolucao_mineral`)

| parameter | base | meaning |
|---|---:|---|
| `c_e` | 0.0011720 | mineral dissolved per volume of CO₂-saturated brine (calcite; legacy: 0.015) |
| `gamma_diss` | 0.042 | solute released per volume of dissolved rock; read as the carbonate fraction of the rock |
| `alpha_diss` | 0.075 | fines released per volume of dissolved rock |
| `eps_diss` | 15.0 | characteristic time of the reaction |
| `phi_max_ratio` | 1.05 | porosity ceiling, φmax/φ0, which limits dissolution |
| `phi_min_ratio` | 0.20 | porosity floor, φmin/φ0, which limits deposition |

**Damage** (`dano`)

| parameter | base | meaning |
|---|---:|---|
| `beta_a` | 1000 | damage coefficient of retained salt (provisional, pending calibration) |
| `beta_f` | 500 | damage coefficient of retained fines (idem) |
| `n_kc` | 3.0 | Kozeny–Carman exponent |
| `use_kozeny_carman` | true | switches on or off the damage term due to porosity loss |
| `gas_damage_split` | 0.0 | fraction of the damage that falls on the gas relative permeability (0 = all on the absolute one) |

**Skin geometry** (`geometria_do_skin`)

| parameter | base | meaning |
|---|---:|---|
| `r_w` | 0.1 | well radius |
| `r_skin` | 10 | radius that the 1D domain represents |
| `r_e` | 500 | drainage radius |

**Injection** (`injecao`): `c_inlet` (1.0), CO₂ fraction in the injected
stream; `use_pressure_control` (false), which replaces the imposed rate by a
rate limited by the well pressure; and `pressure_ceiling` (2.0), the ceiling
of that pressure in multiples of the initial overpressure, read only with the
switch on (see `GUIA.md`, Section 4.5). A campaign table saved before these
two fields existed remains resumable: the old `.caso.json` is completed with
the values above.

**Numerical safeguards** (`salvaguardas_numericas`): `s_min`, `q_floor`,
`tiny` are numerical floors and should not enter a design.

**Switches as factors.** A `use_*` parameter can be a factor: the levels are
`false` (−1) and `true` (+1), and only those two; a centre point makes no
sense for a switch and is refused. Parameters whose base is zero
(`chi_gas_salt`, `s_gr`, `gas_damage_split`) require explicit `baixo` and
`alto`, because the multiplicative rule would give two equal levels; the case
is refused on loading, not after hours of simulation.

**Where the equilibrium constants come from.** In the default case, all five
come from PHREEQC 3.8.6 (`pitzer.dat`) at 50 °C, 150 atm and NaCl
2.5568 mol/kgw (13 % by mass), through test V01 of the validation against
PHREEQC. The pair `omega_0`/`c_s` is on a mixed basis on purpose: the model
dilutes the salinity by the dissolved CO₂, and halite precipitates where the
brine is already saturated with CO₂. Thus the fraction of water that must
evaporate before halite precipitates agrees with PHREEQC to 2·10⁻⁵ (with both
constants CO₂-free the error would be 2.4 %). When varying `omega_0` in a
campaign, keep the same basis.

Not everything was made consistent. The viscosities and the relative
permeabilities are the declared ones (`visc_water = 0.55` is that of pure
water at 50 °C; brine with CO₂ has about 0.76 mPa·s), the constants do not
vary during evaporation, and `c_g` plays two roles (brine swelling and CO₂
mass) with a single value. The `beta_*` remain provisional.

In the legacy case, `c_s` and `omega_0` came from the source as mass
fractions (26 % by mass for `c_s`), which inflates the deposited salt by a
factor of about two, and `c_g`, `c_w` and `c_e` are lumped values.
`saltfines chemistry` audits these constants.

---

## 6. As a library

```python
from saltfines import evaluate, run_campaign, CaseFile

r = evaluate("caso.json", {"beta_a": 1500.0})
print(r.resposta, r.observaveis["skin_ap"], r.status)

resumo = run_campaign("caso.json", "matriz.txt", "resultados.csv",
                      workers=4, formato="en")
print(resumo.concluidos, resumo.falhas)

caso = CaseFile.load("caso.json")
caso.values_for({"A": -1, "B": 1})     # coded levels -> parameters
```

`evaluate` never raises an exception in a campaign: it returns
`status = "falhou"` and a `NaN` response. To debug a case,
`evaluate(..., on_fail="raise")`.

---

## 7. Common problems

* **`No module named saltfines`**: the Firedrake virtual environment is not
  active, or the package was not installed (`pip install -e .`), or the
  command was run from outside the repository root without installing.
* **`unknown parameter(s)`**: wrong name in the JSON, in the matrix or in
  `--set`; the message lists the valid names.
* **`the matrix has N factor column(s) ... but the case declares M`**: a
  matrix without a header must have exactly one factor per letter declared in
  the case; delete from the case the factors you do not use or add a header
  to the matrix.
* **`was generated by another case`** or
  **`the matrix changed`**: the table in `--out` came from another campaign;
  use another `--out` or `--no-resume`.
* **`another session seems to be writing to this table`**: there is a
  `resultados.csv.lock` from a campaign that is running or was forcibly
  interrupted; make sure nothing is running and delete the `.lock`.
* **`could not write ... open in another program`**: the table is open in
  Excel; close it and run again, the campaign resumes where it stopped.
* **`Newton failed with dt < dt_min`**: the run did not converge; it appears
  as `falhou` in the table. It usually comes from extreme levels (very low
  viscosities, very small `tau_salt`). Check the isolated run with
  `evaluate --set ...` before narrowing the levels.
* **Very slow runs**: a small `tau_salt` and a large `dt_max` make the
  controller cut the step repeatedly (high `cortes` in the table). Reduce
  `dt_max` in the case, or increase the number of cells only if the
  resolution requires it.
