# saltfines

CO₂ injection into a saline aquifer with coupled **kinetic** salt
precipitation and fines migration. 1D model, DG0 finite volumes with
single-point upwinding, implicit Euler and a monolithic semismooth Newton over
nine fields, implemented in Firedrake.

The precipitated salt is described with the **same structure as the fines**:
release, transport in the phase that actually carries it, and capture by
deep-bed filtration. The two channels compound, because the filtration
coefficient grows with the solid already retained.

The well operates at imposed rate, the default, or with the rate limited by a
bottomhole pressure ceiling. In the second mode the damage shows up as a loss
of rate rather than as a rise in pressure (section
[Pressure-limited injection](#pressure-limited-injection)).

> **Just arrived?** Start with **[GUIA.md](GUIA.md)**, which explains what the
> model does, the physics catalogue and how to describe a new problem. Three
> commands to get your bearings:
>
> ```bash
> python -m saltfines physics                  # what the model contains, and how to switch off each piece
> python -m saltfines cases                    # the ready-made scenarios
> python -m saltfines batch --quick --group escada
> ```
>
> **Running a sensitivity analysis (ANOVA)?** The model works as a black box:
> a case in JSON goes in, the skin comes out. Read
> **[SENSIBILIDADE.md](SENSIBILIDADE.md)**.

## Default case and legacy case

Since 16/10/2026 the default case (`Params()`, `caso_base.json`,
`saltfines run`) is **thermodynamically consistent**. The five equilibrium
constants come from PHREEQC 3.8.6 (`pitzer.dat`) at a single state, 50 °C,
150 atm and NaCl 2.5568 mol/kgw, each on the volume basis in which the
equations use it:

| constant | default | legacy | basis in the default case |
|---|---:|---:|---|
| `omega_0` | 0.065135 | 0.13 | halite crystal volume per volume of CO₂-free brine |
| `c_s` | 0.14410 | 0.26 | crystal volume per volume of CO₂-saturated brine |
| `c_g` | 0.026302 | 0.16 | apparent swelling of the brine by dissolved CO₂ |
| `c_w` | 0.0015588 | 0.08 | water in the gas, y_H₂O·V_w/V_m over the aquifer brine |
| `c_e` | 0.0011720 | 0.015 | calcite ΔCa over the formation water, as mineral volume |

The `omega_0`/`c_s` pair is on a mixed basis on purpose. The model dilutes the
salinity by `(1 − c_w − c_g)/(1 − c_w)` when the CO₂ dissolves, and halite
precipitates where the brine is already saturated with CO₂; with the mixed
pair, the fraction of water that must evaporate before halite precipitates
agrees with PHREEQC to 2·10⁻⁵. The values and the justification come from the
validation against PHREEQC (test V01 and `caso_consistente/PROPOSTA.md` in the
validation material). What is not thermodynamic (relative permeabilities,
viscosities, kinetics, fines and damage) was left as it was.

With the water in the gas at its physical value, the dry zone advances about
0.3 % of the domain per PVI, against about 14 % in the legacy case. That is why
the default horizon became 10 PVI, and a case takes about 22 min with 1000
cells (measured on 20/10/2026).

The **legacy case** is the previous default case, the one behind the published
results (CILAMCE paper, dissertation, `resultados_v3`): `Params.legado()` and
[`exemplos/caso_legado.json`](exemplos/caso_legado.json) reproduce it exactly.
The scenario catalogue, the numerical verification and the tests that simulate
run on it, because with `c_w = 0.08` the dry zone forms within fractions of a
PVI. The measured numbers quoted below are from the legacy case.

## Installation

Firedrake must already exist in the environment (it is not installed by
`pip`). With the Firedrake virtual environment active:

```bash
git clone https://github.com/fabio517/saltfines
cd saltfines                # repository root, where pyproject.toml lives
pip install -e .            # installs the package and the `saltfines` command
saltfines --help
```

Without installing, run from the repository root with `python -m saltfines`.
Use `OMP_NUM_THREADS=1`.

## Usage

```bash
python -m saltfines template caso.json    # default case in JSON, for editing
python -m saltfines evaluate caso.json    # one case -> skin (black box)
python -m saltfines campaign caso.json matriz.txt --out resultados.csv
python -m saltfines fivespot --mesh saltfines/exemplos/fivespot.msh --pvi 0.3 --params saltfines/exemplos/caso_legado.json
python -m saltfines run --outdir resultados              # default case, 10 PVI
python -m saltfines run --params saltfines/exemplos/caso_legado.json --pvi 0.35 --sample 0.02
python -m saltfines run --set tau_salt=0.5 --set beta_a=2000
python -m saltfines run --set use_pressure_control=true --set pressure_ceiling=1.5
python -m saltfines verify --quick        # seconds
python -m saltfines verify                # includes convergence, ~20 min
python -m saltfines resolution --cells 300
python -m saltfines params --json caso.json
python -m saltfines physics                # mechanism catalogue
python -m saltfines physics --mechanism encalhe
python -m saltfines cases --case sal_retido
python -m saltfines batch --quick --csv lote.csv
python -m saltfines chemistry              # unit audit of the constants
```

As a library:

```python
from saltfines import Model, Params

m = Model(Params())                  # default case; Params.legado() for the previous one
m.advance_to_pvi(10.0)
obs = m.observables()
print(obs["skin_k"], obs["RD"], obs["salt_err"])
```

For sensitivity campaigns, as a black box ([SENSIBILIDADE.md](SENSIBILIDADE.md)):

```python
from saltfines import evaluate, run_campaign
r = evaluate("caso.json", {"beta_a": 1500.0})          # r.resposta is the skin
run_campaign("caso.json", "matriz.txt", "resultados.csv", workers=4)
```

`solve_k` (in `campaign.py`) remains available for the old criterion of a
stabilized observable:

```python
from saltfines import solve_k, factor_defaults
k = solve_k(t_end_pvi=15.0, observable="k_glob", beta_a=1500.0, tau_salt=0.4)
```

## Pressure-limited injection

By default the **rate is imposed**: `u = u_darcy` throughout the history, and
the damage shows up as an unbounded pressure increase at the well. A real well
does not operate like this. The bottomhole pressure has a ceiling, typically
70–90 % of the fracture pressure, and when the damage brings it there the
pressure stops rising and it is the **rate that drops**. The
`use_pressure_control` switch reproduces this operating mode in the 1D model.

### Usage

```bash
python -m saltfines run --set use_pressure_control=true --set pressure_ceiling=1.5
```

```python
from saltfines import Model, Params

m = Model(Params(use_pressure_control=True, pressure_ceiling=1.5))
m.advance_to_pvi(10.0)            # the target is the injected volume, not the time
obs = m.observables()
print(obs["u_ratio"], obs["p_ratio"], m.t, m.pvi)
```

In the black box the two fields belong to the `injecao` group of the case
JSON, like any other parameter, and can be factors of a campaign.

| parameter | default | meaning |
|---|---|---|
| `use_pressure_control` | `false` | replaces the imposed rate by the rate limited by the well pressure |
| `pressure_ceiling` | `2.0` | ceiling Π of the well overpressure, in multiples of the initial overpressure at the nominal rate; only read with the switch on |

### The control law

At each step, the velocity is the largest one that keeps the well overpressure
below the ceiling:

$$
u(t) = \min\left(u_0,\; u_0\,\frac{\Pi}{RD_{ap}(t)}\right),
\qquad
\frac{(p_w-\bar p)(t)}{(p_w-\bar p)_0} = \frac{u(t)}{u_0}\,RD_{ap}(t)
$$

where $u_0$ is `u_darcy`, the nominal rate, and $RD_{ap}$ is the apparent
damage ratio of the pseudo-steady-state regime, computed with the apparent
skin $s_{ap}$, which includes the total mobility:

$$
RD_{ap} = 1 + \frac{s_{ap}}{\ln(r_e/r_w) - 3/4}.
$$

The ceiling is written from the site data as
$\Pi = (\alpha\,p_{\mathrm{frac}} - \bar p)/(p_w - \bar p)_0$, with
$\alpha \approx 0.7$–$0.9$: it is how many times the initial overpressure the
well can still tolerate. The default 2.0 is only an example.

With a varying rate, the injected volume is no longer proportional to time:

$$
\mathrm{PVI}(t) = \frac{1}{\phi_0 L}\int_0^t u\,d\tau .
$$

### What changes and what does not

| | imposed rate (default) | pressure-limited |
|---|---|---|
| inlet condition | $u = u_0$ | $u(t) = \min(u_0,\ u_0\,\Pi/RD_{ap})$ |
| transport equations, closures, discretization | — | **the same** |
| $u$ in space | uniform (hypothesis 3) | uniform (hypothesis 3) |
| $u$ in time | constant | changes at every step |
| injected volume | `m.pvi` = $t\,u_0/(\phi_0 L)$ | `m.pvi` = $\int u\,dt/(\phi_0 L)$ |
| damage shows up as | pressure rise: `p_ratio = RD_ap` | rate drop: `u_ratio < 1` |

Nothing in the nine conservation laws changes. What changes is the inlet
boundary condition, which goes from imposed rate to limited pressure. In the
incompressible 1D model this makes $u$ a scalar unknown in time, fixed by the
constraint above.

### Observables

`Model.observables()` provides, in the 1D model and in both modes:

* `u_ratio`: $u/u_0$ at the last step; equals 1 at imposed rate;
* `p_ratio`: relative well overpressure, `u_ratio * RD_ap`; at imposed rate it
  is `RD_ap` itself.

`J` and `RD_ap` are still measures **per unit rate**. The CSV history of
`saltfines run` writes the two new columns **at the end**, so as not to shift
the columns for those who read by position, and the progress line shows
`u/u0`, `p/p0` and the time when the switch is on.

### Implementation

* **Lagged coupling.** The velocity of each step is computed from the `RD_ap`
  of the state at its start (`Model._update_flow`) and stays fixed during the
  step. The overpressure at the end of the step may exceed the ceiling by as
  much as `RD_ap` grew during the step, an O(Δt) error. In the legacy case with
  ceiling 1.3 this excess is 2.6 % with the default `dt_max` and 0.75 % with
  `dt_max/4`. The Newton solver and the discretization did not change.
* **No recompilation.** The 1D velocity is a `Constant` exposed in
  `Flow.u_constant`. Reassigning it changes the value the residual reads
  without reassembling or recompiling forms, and with the switch off the UFL
  graph is the same as before.
* **March in PVI.** `advance_to_pvi` sizes each step with the velocity it will
  use and closes the target in injected volume. `Params.pvi_scale` holds only
  at the nominal rate; use `m.pvi`.
* **1D only.** In the quarter five-spot the well rate comes from the Darcy
  solver, and the model rejects the switch with `NotImplementedError`.
* **Old campaigns remain resumable.** The `.caso.json` of a table written
  before these two fields is completed with the values that reproduce the
  previous behaviour (`blackbox.CAMPOS_POSTERIORES`) before the comparison.

### What to expect

In 1D, with uniform $u$, the profiles as a function of the **injected volume**
barely change, because the solution depends only on the PVI, except through the
kinetics. Two things change:

1. **The operational history.** Injecting the same volume takes longer, and the
   rate follows the apparent skin.
2. **The weight of the kinetics.** `tau_salt`, `tau_men` and dissolution are
   times. Injecting more slowly is equivalent to faster kinetics.

The damage does not redistribute the flow in space in 1D; that feedback exists
only in the five-spot.

### Example: the default case under a pressure ceiling

Default case (TC-B), 1000 cells, up to 10 PVI:

```python
from saltfines import Model, Params

for teto in (None, 1.5, 1.3):
    extra = {} if teto is None else dict(use_pressure_control=True,
                                         pressure_ceiling=teto)
    m = Model(Params(**extra))
    m.advance_to_pvi(10.0)                    # about 13 min each
    obs = m.observables()
    print(teto, m.t, obs["u_ratio"], obs["p_ratio"], obs["skin_k"])
```

| | imposed rate | ceiling Π = 1.5 | ceiling Π = 1.3 |
|---|---|---|---|
| ceiling active (PVI) | — | 0.04 to 0.5 | 0.02 to 1.45 and 5.8 to 10 |
| lowest rate `u/u0` | 1 | 0.86 (PVI 0.25) | 0.75 (PVI 0.25) |
| rate at PVI 10 | 1 | 1 | 0.92 |
| time to inject 10 PVI | 300 | +0.4 % | +3.5 % |
| skin `s` at PVI 10 | 78.86 | difference < 0.01 % | difference < 0.01 % |

At imposed rate, the relative overpressure (`RD_ap`) rises to 1.74 at
PVI 0.25, when the shock reaches the outlet and the two phases share the pore
near the well. It drops to 1.25 at PVI 3, because the two-phase region near the
well drains to the residual brine saturation and the CO₂, much more mobile than
the brine it replaced, takes over the flow. It returns to 1.41 at PVI 10 as the
dry zone advances: below `s_wr` the gas relative permeability is already at its
end point, so drying adds almost no mobility and adds the salt and the fines.
That is why the ceiling limits the rate where the apparent skin is high, during
the displacement, and not where the formation damage accumulates. The damage
itself barely changes, and the operating mode only changes how it shows up at
the well: pressure rise or rate loss. The damage coefficients of the default
case are still provisional, and the numbers serve as an illustration.

## Organization

| module | responsibility |
| --- | --- |
| `parameters.py` | `Params`: the single configuration point, validated on construction |
| `relperm.py` | relative permeabilities (contract + Brooks–Corey) |
| `state.py` | gas–brine flash, mobilities and carriers, without conditional branches |
| `kinetics.py` | crystallization, capture, dissolution and detachment rates |
| `equations.py` | the nine conservation laws as a **table**, and the residual |
| `observables.py` | damage, skin and balances, derived from the same table |
| `flow.py` | total velocity: uniform (1D) or mixed RT–DG0 Darcy (2D) |
| `model.py` | mesh, solver and adaptive march |
| `fivespot.py` | the same model in a quarter five-spot, with coupled pressure |
| `physics.py` | catalogue of the mechanisms and how to switch each one off |
| `cases.py` | named scenarios, invariants and the batch runner |
| `blackbox.py` | black box: case in JSON → response; campaigns over run matrices, with a resumable CSV table |
| `campaign.py` | `solve_k` for factorial designs with a stabilized observable |
| `chemistry/` | calibration of the equilibrium constants with PHREEQC (offline) |
| `verification.py` | tests that return **data**, not text |
| `outputs.py` | CSV, VTK and figures (the only module that writes to disk) |
| `cli.py` | formatting and command line |

The physics prints nothing and writes no files. The verification returns
dataclasses. Formatting lives only in `cli.py`. This allows the same results to
be used in a report, in a `pytest` assertion and in a table of the
dissertation.

## The equations are data

The system has nine equations with only three structures, and `equations.py`
declares them as a table:

```python
Equation("A", "suspended salt crystals, per pore volume",
         accumulation="pore", carrier="psi_salt",
         scale=lambda p: max(p.omega_0, 1e-3),
         source=lambda r: r.cry - r.dis_susp - r.ret_salt),
```

Practical consequences: a sign error becomes visible on reading, because the
sources appear side by side; adding a species (a second mineral, a tracer)
means adding a row; and the mass balances in `observables.py` are derived from
this same table, so that diagnostics and residual cannot disagree.

The sum of the sources of `Y`, `A` and `Sa` is identically zero, which makes
salt a conserved quantity by construction. `test_equations.py` checks this
numerically on an arbitrary state, without running a simulation.

### Adding a species

1. A row in `EQUATIONS`.
2. If there is a new reaction, a field in `Rates` and its computation in
   `compute_rates`.
3. If it belongs to a conserved inventory, include it in the `members` of the
   corresponding `Balance`.

Nothing else. The mixed space, the initial condition, the Newton scaling, the
upwinding, the time accumulation and the balances all come from the table.

## Quarter five-spot (2D)

The physics of `equations.py` does not change when moving to two dimensions.
What changes is the flow: instead of a prescribed velocity, it comes from a
Darcy solver that sees the damage, which closes the two-way coupling that the
1D model lacked.

```python
from saltfines import Params
from saltfines.fivespot import FiveSpotModel

# legacy case: in the default case, at 0.3 PVI the dry ring is still thinner
# than one mesh cell
m = FiveSpotModel(Params.legado(porosidade=0.2), "fivespot.msh", rate=1.0)
m.advance_to_pvi(0.3)
print(m.observables()["skin"])
```

Three decisions are worth recording.

**Pressure in mixed formulation.** Raviart–Thomas for the velocity and DG0 for
the pressure, rather than a differentiated continuous pressure. The normal flux
across facets is exactly conservative, and without that the DG0 transport would
lose the machine-precision conservation that the 1D model guarantees. Measured:
injected rate equal to the produced rate to 1e-14, impermeable wall to 1e-16,
salt and fines inventories closing to 1e-12.

**Wall deduced by complement.** The repository mesh marks only the two wells;
the outer boundary has no marker and, in the mixed formulation, the flux is an
essential condition and needs one. `label_walls` builds the wall as the exact
complement of the existing markers, with no geometric tolerance.

**Skin without intermediaries.** In 1D the skin had to be read over an annulus
through a Hawkins mapping. Here the injector pressure is the data, and the skin
follows from the van Everdingen definition with the shape factor of the domain
measured, not tabulated. The model separates the absolute-permeability part
from the mobility part by solving, in parallel, an undamaged pressure field.

### Scaling of the kinetic constants

The base-case constants were tuned on the 1D scale (`L = 100`, `u = 1`), where
the transit time is 30. The unit-side quarter five-spot has a transit time of
order 0.2, about 150 times smaller: using the same values there freezes the
kinetics and the salt deposit comes out an order of magnitude below the
available inventory. `FiveSpotModel` rescales by default preserving the
dimensionless numbers (Damköhler and `λ·L`) and prints the conversion. With
this the 2D model closely reproduces the 1D one: `k/k₀ ≈ 0.013` in the dry ring
against 0.016 in 1D, and 0.17 in the bank against 0.18 (measured on the legacy
case).

The 1796-cell mesh **does not resolve** the resulting crystallization length
(0.016 against a mean cell size of 0.034). The model warns and estimates the
required refinement; the profiles near the well are diffuse, although the well
indicators, which integrate the pressure, are much less sensitive.

## Switching off each piece of physics

Each process of the model is a **mechanism** named in
[`physics.py`](physics.py), with the law that implements it, the parameters
that control it and the values that switch it off. Sixteen of the seventeen are
switchable; the flow is not, as it is the substrate.

```python
from saltfines import Params, physics

p = Params(**physics.disable("dissolucao_mineral", "inventario_de_finos"))
physics.active(p)      # what is left switched on
```

The "zeroes" column of the catalogue is a **tested contract**: if a mechanism
declares that it nullifies an inventory, [`test_physics.py`](tests/test_physics.py)
simulates and checks it, and also checks that the same inventory is non-zero
with the mechanism on, so that the test does not pass vacuously.

## Scenario batch

[`cases.py`](cases.py) provides sixteen scenarios in three groups, all on the
legacy case. The **development ladder** reproduces the order in which the
model was built, one mechanism per step, and each step declares invariants
that `pytest` checks. It is executable documentation: if a step stops doing
what its text claims, the failing test says which claim fell.

```bash
python -m saltfines batch --quick --group escada
python -m saltfines batch --csv resultados/lote.csv
```

Some results the batch produces (quick profile, skin):

| scenario | skin | what it shows |
|---|---|---|
| `sal_danoso` | 76.7 | the salt channel alone |
| `rocha_dissolve` | 72.6 | dissolving the rock **reduces** the damage: it opens pore space |
| `finos_retidos` | 73.2 | fines from dissolution add little |
| `completo` | 115.6 | the meniscus is what makes the fines dominate |
| `so_sal` + `so_finos` | 76.7 + 27.9 | in isolation they add up to 104.6 |
| `sem_dano` | 0.0 | with `Sa` and `Sf` deposited, `k/k₀ ≡ 1` |

The two channels **compound**: together they give 115.6 against the 104.6 of
the sum. The amplification of `lambda` accounts for 3.4 of this excess of 11;
the rest comes from the nonlinearity of `k/k₀ = KC(φ)/R` in both solids at the
same time.

## Hydrogeochemical calibration

The [`chemistry/`](chemistry/README.md) subpackage audits `c_g`, `c_w`, `c_s`
and `omega_0` with PHREEQC 3. PHREEQC runs **offline** and writes a versioned
table; the model reads constants from that table and never calls PHREEQC
during the simulation, which preserves the monolithic Newton and
machine-precision conservation.

The audit is of the legacy-case constants, and the corrections it writes are
those of the `calibrado` scenario (legacy with `omega_0`, `c_s` and `c_g`
converted). The default case does not come from here: it uses the constants of
the validation against PHREEQC, with `c_s` in the CO₂-saturated brine, which
the package table does not compute.

```bash
python -m saltfines chemistry                          # the audit of the legacy case
python -m saltfines chemistry --benchmarks             # the test cases
python -m saltfines chemistry --calibration calib.json # the corrections of the legacy case
```

The audit and the test cases run without Firedrake: the names that depend on
it are loaded on demand (PEP 562) in `__init__.py`. `phreeqpython` is an
**optional** dependency, needed only for `--refresh` and `--benchmarks`.

## Resolution required by the kinetics

The most important numerical difference with respect to a formulation with
instantaneous precipitation: the kinetics introduces **length scales**. The
crystal travels `u·τ_s/φ₀` before nucleating and `1/λ` before being captured,
and the mesh must resolve them (`dx ≤ ℓ/5`). Below that the observables
converge non-monotonically and the "observed order" comes out negative, which
is not an order.

`python -m saltfines resolution` lists the scales, points out the limiting one
and suggests the number of cells. With the scales resolved the order stays
around 0.5, which is the Kuznetsov limit for first-order monotone schemes on
solutions with shocks, and not an implementation defect.

## Tests

```bash
python -m pytest saltfines/tests -q              # ~4 min
python -m pytest saltfines/tests -q --runslow    # includes convergence
```

They cover: validation of `Params`; the black box (reading and validation of
cases and matrices, table, resume, abort on systemic error, and a full cycle on
a tiny profile); the consistency of the mechanism catalogue and the contract of
each switch-off; the invariants of each scenario and the comparisons between
scenarios (with `--runslow`); the mass/molality/volume conversion and the unit
audit (without PHREEQC); the flash identity evaluated in the actual UFL code,
not in a reimplementation; the conservation identities of the equations table;
conservation of salt and fines to machine precision along a march; the
singular limit `τ_s → 0`; and a **regression** locked to the observables of
the previous monolithic version, with a relative tolerance of 1e-9.

Pressure-limited injection has its own tests
([`tests/test_controle_pressao.py`](tests/test_controle_pressao.py)):

* with an unreachable ceiling, the result is that of the imposed rate;
* the control law holds at the start of each step, and the ceiling does come
  into effect, so that the test does not pass vacuously;
* the PVI is the integral of `u dt`, and the march closes the target in
  injected volume;
* salt and fines remain conserved to machine precision with variable `u`;
* the pressure excess allowed by the lag decreases with the time step
  (`--runslow`);
* the five-spot rejects the switch;
* campaigns written before the new fields remain resumable, and an old table is
  rejected if the control is switched on.

## Compatibility

In the development repository (not distributed here), `../run_saltfines.py` is
the thin compatibility layer, with no physics, for the campaign drivers that
load the model by path and read the upper-case constants through `getattr`.
Since 16/10/2026 it delivers the **legacy case** (constants, `main`,
`solve_k`, `run_to_pvi` and the old command line), which is what those drivers
expect. The previous monolithic implementation remains in
`../compositional_salt/3_phase_salt_and_fines_v3.py`. New code should import
the package.

## Model hypotheses

1. Horizontal, homogeneous and isothermal 1D domain.
2. Incompressible phases with volume-additive mixing; all fractions are
   volumetric. The default case satisfies this since 16/10/2026 (section
   "Default case and legacy case"). **The legacy case does not**: `omega_0` and
   `c_s` are on a mass basis, which inflates the precipitated salt by ≈2.0×.
   See [`chemistry/`](chemistry/README.md) and `python -m saltfines chemistry`.
3. Total Darcy velocity uniform in space. It is the only approximation of the
   flow, and it is **measured**: the water balance defect quantifies the volume
   that the reactions create or consume and that a uniform `u` cannot
   accommodate. In time, `u` is constant at imposed rate (the default) or
   limited by the well pressure with `use_pressure_control` (section
   "Pressure-limited injection").
4. Local equilibrium only in the gas–brine partition; salt and mineral are
   kinetic.
5. Capillary pressure and dispersion neglected.
6. Suspended solids travel at the interstitial velocity of the phase that
   carries them.
