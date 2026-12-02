# User guide

How to describe a new problem with the physics this model already has, and how
to add physics it does not have yet.

If you have just arrived, read the first three sections and run the three
commands of the second. You can understand what the model does in about ten
minutes.

If what you want is to **run a sensitivity analysis** without touching the
code, the right document is [SENSIBILIDADE.md](SENSIBILIDADE.md): the model as
a black box, a JSON case goes in and the skin comes out.

---

## 1. What the model does

CO₂ is injected into a saline aquifer. Eight processes happen at the same
time, and the model solves all eight coupled:

1. **Displacement.** CO₂ pushes the brine. The front is a Buckley–Leverett
   shock.
2. **CO₂ dissolution.** Part of the CO₂ enters the liquid phase and acidifies
   the brine.
3. **Evaporation.** The gas carries water. The water that the flow cannot
   displace is progressively removed, and a **dry zone** forms next to the
   well.
4. **Precipitation.** In the drying zone the salinity rises up to the
   solubility and the salt crystallizes. The crystals travel with the flow.
5. **Salt capture.** The crystals are retained, by deep-bed filtration along
   the way and by stranding where the water runs out.
6. **Mineral dissolution.** The acidified brine dissolves part of the rock.
   This *opens* pore space.
7. **Fines migration.** Dissolving the matrix releases the particles it
   cemented; the drainage meniscus tears off more. They travel in the water and
   in the gas, and are captured.
8. **Damage.** Retained salt and fines close pore throats and reduce the
   porosity. The permeability drops and a *skin* appears.

The coupling that matters is that the two damage channels **compound** instead
of merely adding up. Measured in the scenario batch (which runs on the legacy
case, see below): in isolation they give skin 76.7 (salt) and 27.9 (fines);
together they give 115.6, and not 104.6.

**Two reference cases.** The default case (`Params()`, `caso_base.json`) has
been thermodynamically consistent since 16/10/2026: the equilibrium constants
come from PHREEQC (50 °C, 150 atm, NaCl 2.5568 mol/kgw) on the volume bases
that the equations use, and the horizon is 10 PVI, because with the water in
the gas at its physical value the dry zone takes long to form. The previous
case is the **legacy case** (`Params.legado()`, `exemplos/caso_legado.json`),
the one of the published results. The scenario catalogue, the numerical
verification and the tests that run simulations use the legacy case: with
`c_w = 0.08` the dry zone forms within fractions of a PVI, and each mechanism
shows up in seconds.

---

## 2. First commands

Firedrake must be available (in its own venv); see `docs/INSTALL.md` at the
root of the repository.

```bash
python -m saltfines physics      # the physics catalogue, and how to switch each one off
python -m saltfines cases        # the ready-made scenarios
python -m saltfines batch --quick --group escada
```

The third one runs the **development ladder**: ten scenarios, each adding one
mechanism to the previous one, with the invariants checked at the end. It is
the fastest way to see what each piece of physics adds.

For a single case:

```bash
python -m saltfines run                          # default case, 10 PVI
python -m saltfines run --params saltfines/exemplos/caso_legado.json --pvi 0.35 --sample 0.02
python -m saltfines cases --case sal_retido      # what this scenario shows
python -m saltfines physics --mechanism encalhe  # the details of one mechanism
```

---

## 3. The physics catalogue

Each process is a named **mechanism**, declared in
[`physics.py`](physics.py). For each one the catalogue states: what it is
physically, the law implemented, where it lives in the code, which parameters
control it, and **which values switch it off**.

| mechanism | switched off by | zeroes |
|---|---|---|
| `deslocamento` | (cannot be switched off) | — |
| `dissolucao_co2` | `c_g=0` | `M`, `D` |
| `evaporacao` | `c_w=0` | `A`, `Sa` |
| `precipitacao_de_sal` | `omega_0=0` | `Y`, `A`, `Sa` |
| `filtracao_de_sal` | `lambda_salt=0` | — |
| `encalhe` | `use_stranding=False` | — |
| `dissolucao_mineral` | `c_e=0` | `M`, `D` |
| `liberacao_de_finos` | `alpha_diss=0` | — |
| `inventario_de_finos` | `sigma_ai=0` | `N` |
| `destacamento_por_menisco` | `use_meniscus=False` | — |
| `filtracao_de_finos` | `lambda_fines=0` | — |
| `arraste_pelo_gas` | `chi_gas_fines=0` | — |
| `amplificacao_da_filtracao` | `b_lambda=0` | — |
| `dano_por_sal` | `beta_a=0` | — |
| `dano_por_finos` | `beta_f=0` | — |
| `kozeny_carman` | `use_kozeny_carman=False` | — |
| `dano_seletivo_ao_gas` | `gas_damage_split=0` (already the default) | — |

The "zeroes" column is a **tested contract**, not a comment: if the mechanism
declares that it zeroes an inventory,
[`test_physics.py`](tests/test_physics.py) runs a simulation and checks it,
and also checks that the same inventory is nonzero with the mechanism on
(otherwise the test would pass vacuously).

### Two processes have no switch

And the reason is the same in both cases: they are a consequence of
conservation, not independent mechanisms.

- **Transport of the suspended crystals.** They travel in the carrier
  `psi_salt`, which is the interstitial velocity of the phase carrying them.
  There is no way to zero it without stopping the flow.
- **Precipitation when the brine dries out.** With salt present and water
  leaving, the salt *must* precipitate. That is why `precipitacao_de_sal` is
  switched off by removing the salt (`omega_0 = 0`), and the other route is to
  switch off `evaporacao`. It is also why one depends on the other in the
  catalogue.

---

## 4. Describing a new problem

### 4.1 The quick way: override parameters

```bash
python -m saltfines run --set omega_0=0.10 --set beta_a=2000 --pvi 2
```

```python
from saltfines import Model, Params

m = Model(Params(omega_0=0.10, beta_a=2000.0, mesh_cells=800))
m.advance_to_pvi(2.0)
print(m.observables()["skin_k"])
```

In the default case `c_s = 0.1441`, so `omega_0` must stay below that; in the
legacy case (`Params.legado(...)`) the ceiling is 0.26.

`Params` validates on construction. An ill-posed combination (porosity outside
(0,1), salinity above solubility, empty `dt` range) fails right there, and not
after hours of a campaign.

### 4.2 The recommended way: describe by mechanisms

The catalogue scenarios start from the legacy case (`Case.params()` calls
`Params.legado()`), which is why the example below can use `omega_0 = 0.22`.
Writing `off=("dissolucao_mineral", "inventario_de_finos")` says what the
scenario **investigates**. Writing `c_e=0, sigma_ai=0` only says what it
**configures**. The difference shows when someone comes back to the case
months later, or when a mechanism becomes controlled by another parameter.

```python
from saltfines import cases, physics

meu = cases.Case(
    name="salmoura_concentrada",
    doc="Aquifer close to saturation, to see whether the damage saturates "
        "together with the available salt inventory.",
    off=("dissolucao_mineral", "inventario_de_finos"),   # no fines
    overrides={"omega_0": 0.22, "mesh_cells": 1200},
    pvi=0.5,
    checks=(
        cases.Check("there is retained salt and there is damage",
                    lambda r: r.totals["Sa"] > 0 and r.minimum["kappa"] < 1),
        cases.Check("no fines appear",
                    lambda r: r.totals["Sf"] == 0.0),
    ),
)

r = cases.run(meu)
print(r.summary())
print(r.failures())        # invariants that did not pass, empty if all is well
```

`physics.disable(*nomes)` returns the corresponding overrides, and raises if
two mechanisms disagree about the same parameter. `physics.only(*nomes)` does
the opposite: it keeps **only** the ones you ask for switched on.

```python
from saltfines import Params, physics

# salt precipitation only, with no fines channel at all
p = Params(**physics.only("evaporacao", "precipitacao_de_sal",
                          "encalhe", "filtracao_de_sal", "dano_por_sal"))
print(physics.active(p))
```

### 4.3 The invariants are the point

A scenario without `checks` runs, but asserts nothing. The invariants are what
turn the scenario into executable documentation: if the physics changes and
the scenario stops doing what its `doc` says, the failing test points to
**which statement fell**.

Write them **qualitatively**: what is zeroed, what appears, which sign, which
order. Locked-in numerical values belong to the regression test, which already
exists in [`test_model.py`](tests/test_model.py) with a tolerance of 1e-9.

To compare scenarios with each other, use `CrossCheck`:

```python
cases.CrossCheck(
    doc="more concentrated brine deposits more salt",
    cases=("completo", "salmoura_concentrada"),
    test=lambda r: (r["salmoura_concentrada"].totals["Sa"]
                    > r["completo"].totals["Sa"]),
)
```

### 4.4 Run cheaply while developing

`Case.quick()` shrinks the domain and the horizon **keeping `dx` constant**,
which preserves the length scales of the kinetics and therefore the
qualitative properties. The values are not comparable between the two
profiles; the invariants are.

```bash
python -m saltfines batch --quick --case completo --case calibrado
python -m saltfines batch --csv resultados/lote.csv     # full profile
```

### 4.5 Imposed rate or limited pressure

By default the rate is imposed (`u_darcy`), and the damage shows up as a
pressure increase at the well, without limit. A real well operates with a
pressure ceiling: once the ceiling is reached, the pressure stops rising and
the rate drops. The `use_pressure_control` switch does this in the 1D model.

```bash
python -m saltfines run --set use_pressure_control=true --set pressure_ceiling=1.5
```

```python
m = Model(Params(use_pressure_control=True, pressure_ceiling=1.5))
m.advance_to_pvi(10.0)
obs = m.observables()
print(obs["u_ratio"], obs["p_ratio"], m.t)
```

- **What changes.** Only the inlet boundary condition. At each step,
  `u = min(u_darcy, u_darcy * pressure_ceiling / RD_ap)`, with `RD_ap` from the
  state at the start of the step. The transport equations, the closures and
  the discretization are the same. `u` remains uniform in space (H3) and now
  varies in time.
- **The ceiling.** `pressure_ceiling` is the maximum overpressure at the well
  in multiples of the initial one at the nominal rate:
  `(α p_frac − p_médio) / (p_w − p_médio)` at the start of injection, with
  α ≈ 0.7–0.9. The value is site dependent, and the default 2.0 is only an
  example.
- **The PVI is no longer proportional to time.** Use `m.pvi`, which
  accumulates `∫ u dt / (φ₀ L)`. `advance_to_pvi` lands on the target in PVI.
  `p.pvi_scale` is valid only at the nominal rate.
- **Observables.** `u_ratio` is the rate of the last step over the nominal
  one, and `p_ratio = u_ratio * RD_ap` is the relative overpressure at the
  well. The CSV history of `saltfines run` carries both at the end. With
  imposed rate, `u_ratio = 1` and `p_ratio = RD_ap`.
- **The lag.** `u` is fixed during the step, so the overpressure at its end
  exceeds the ceiling by as much as `RD_ap` grew within the step, an O(Δt)
  error. In the legacy case with ceiling 1.3 the excess is about 2.6 % with the
  default `dt_max` and 0.75 % with `dt_max/4` (`test_controle_pressao.py`).
- **What to expect in 1D.** With uniform `u`, the profiles as functions of PVI
  barely change. What changes is the time to inject a given volume and the
  relative weight of the kinetics (`tau_salt`, `tau_men`, dissolution),
  because injecting more slowly is equivalent to faster kinetics. The spatial
  feedback of damage on the flow exists only in the five-spot.
- **1D only.** In the five-spot the well rate comes from the Darcy solver, and
  the model rejects the switch (`NotImplementedError`).

---

## 5. Other geometry

### 5.1 Quarter five-spot

```bash
python -m saltfines fivespot --mesh saltfines/exemplos/fivespot.msh --pvi 0.3 \
    --params saltfines/exemplos/caso_legado.json
```

The example uses the legacy case: with the physical `c_w` of the default case,
at 0.3 PVI the dry ring next to the injector is still thinner than one mesh
cell.

The 2D model is the same, with the pressure coupled through RT–DG0 mixed
Darcy, which is what preserves machine-precision conservation in the DG0
transport. Details and pitfalls (mesh markers, rescaling of the kinetic
constants) are in the main README.

### 5.2 Your own mesh

`FiveSpotModel` expects markers for the injector and the producer; the wall is
inferred as the exact complement of the existing markers, so your mesh only
needs to mark the wells.

```python
from saltfines import Params
from saltfines.fivespot import FiveSpotModel

m = FiveSpotModel(Params(porosidade=0.2), "minha_malha.msh",
                  rate=1.0, well_radius=0.1)
m.advance_to_pvi(0.3)
```

If the velocity next to the well is much higher than the average, leave
`courant` at its default: the time step comes from `min(φh/|u|)` and keeps
Newton from spending in iterations what would be saved in steps.

---

## 6. Adding physics

### 6.1 A new species

The nine conservation laws are a **table** in
[`equations.py`](equations.py). Adding a species means adding a row:

```python
Equation(
    "T", "conservative tracer, per pore volume",
    accumulation="pore",      # "pore" for phi*X, "bulk" for X
    carrier="psi_l",          # the phase that transports it
    inlet=lambda p: 1.0,      # what enters at the boundary
    scale=lambda p: 1.0,      # order of magnitude, for Newton
    source=None,              # or a sum of named rates from `Rates`
)
```

The mass balances in [`observables.py`](observables.py) are derived from the
same table, so the diagnostics and the residual have no way to disagree.

### 6.2 A new mechanism

1. Implement the rate in [`kinetics.py`](kinetics.py) and add the
   corresponding field to `Rates`.
2. Wire it into the table of `equations.py`, as the source of some row.
3. Add the parameter that controls it in [`parameters.py`](parameters.py),
   **with a default value that preserves the current behaviour**.
4. Declare the mechanism in [`physics.py`](physics.py), including `off` and,
   when applicable, `silences`.
5. Run `python -m pytest saltfines/tests -q`. The regression test in
   `test_model.py` confirms that the legacy case did not change, and the
   contract in `test_physics.py` confirms that the switch does what it
   promises.

Step 4 is not bureaucracy: without it the mechanism is invisible to the CLI,
to the scenarios and to the tests, and becomes again a magic value scattered
across scripts.

### 6.3 A switch that does not exist yet

Not every mechanism can be switched off by a parameter that already exists.
Two needed a new boolean (`use_stranding`, `use_kozeny_carman`). The default is
always `True`, so neither reference case changes, and the change in the code
is one line:

```python
if not p.use_stranding:          # Python branch: when on, the UFL graph
    return g_pore * filtracao    # is identical to the one before the switch
```

---

## 7. Checking what you did

```bash
python -m pytest saltfines/tests -q              # ~5 min
python -m pytest saltfines/tests -q --runslow    # includes the batch and the convergence
python -m saltfines verify --quick               # verification report
python -m saltfines resolution --cells 300       # does the mesh resolve the kinetics?
python -m saltfines batch --quick                # the batch, with the invariants
```

`resolution` deserves attention. **Kinetic** precipitation introduces length
scales that a formulation with instantaneous precipitation does not have: the
crystal travels `u·τ_s/φ₀` before nucleating and `1/λ` before being captured.
If the mesh does not resolve the smallest of them (`dx ≤ ℓ/5`), the
observables converge non-monotonically and the "observed order" comes out
negative, which is not an order. The command lists the scales, points out the
limiting one and suggests the number of cells.

---

## 8. File map

| file | what it holds |
|---|---|
| [`parameters.py`](parameters.py) | `Params`: the single configuration point, validated on construction |
| [`physics.py`](physics.py) | the mechanism catalogue and how to switch each one off |
| [`cases.py`](cases.py) | named scenarios, invariants and the batch runner |
| [`blackbox.py`](blackbox.py) | black box for sensitivity: JSON case, run matrix, CSV table |
| [`state.py`](state.py) | gas–brine flash, mobilities and carriers, branch-free |
| [`kinetics.py`](kinetics.py) | the rates: crystallization, capture, dissolution, detachment |
| [`equations.py`](equations.py) | the nine conservation laws as a table, and the residual |
| [`observables.py`](observables.py) | damage, skin and balances, derived from the same table |
| [`flow.py`](flow.py) | total velocity: uniform (1D) or RT–DG0 mixed Darcy (2D) |
| [`model.py`](model.py) | mesh, solver and adaptive time marching |
| [`fivespot.py`](fivespot.py) | the same model in 2D, with coupled pressure |
| [`chemistry/`](chemistry/README.md) | calibration of the equilibrium constants with PHREEQC |
| [`verification.py`](verification.py) | tests that return data, not text |
| [`cli.py`](cli.py) | all the formatting and the command line |

The physics prints nothing and writes no files. The verification returns
dataclasses. Formatting lives only in `cli.py`. This is what allows the same
result to be used in a report, in a `pytest` assertion and in a table of the
dissertation.

---

## 9. Known pitfalls

**In the legacy case, `omega_0` and `c_s` are on a mass basis.** The paper the
model originated from states this explicitly, but the porosity and pore-volume
equations require volumes. The legacy case was kept uncorrected, to reproduce
the results already published; `python -m saltfines chemistry` shows the size
of the effect (factor ≈ 2 in the deposited salt). Details in
[`chemistry/README.md`](chemistry/README.md). The default case does not have
this problem: its constants are on the volume bases, with `omega_0` in the
CO₂-free brine and `c_s` in the CO₂-saturated brine (see the `Params`
docstring).

**The measured numbers in this guide are from the legacy case.** The batch
skins, the dissolution and meniscus effects below and the convergence order
were measured on the legacy case. In the default case, with `c_e` 13 times
smaller and drying 51 times slower, the values change and still have to be
measured.

**`beta_a` and `beta_f` are provisional.** They are declared as such in
`parameters.py` and as a *mock* in Table 1 of the paper. Since the damage
enters through `R = 1 + beta_a·Sa + beta_f·Sf`, only the product is meaningful
as long as neither of the two is calibrated against core-flood data.

**Dissolving the rock *reduces* the damage.** Measured: the skin drops from
76.7 to 72.6 when `dissolucao_mineral` is switched on alone, because opening
pore space compensates. The net effect of dissolution only turns into damage
through the fines it releases.

**The meniscus dominates the fines channel.** The fines released by
dissolution deposit `Sf = 0.006`; with meniscus detachment on, `Sf = 0.159`,
twenty-seven times more. If you switch off `destacamento_por_menisco`, the
fines channel practically vanishes.

**The convergence order is 0.5, not 1.** This is Kuznetsov's limit for
first-order monotone schemes on solutions with shocks, not an implementation
defect. Second order would require DG1 with a slope limiter, which the
residual already admits without rewriting.

**The water balance does not close, and this is on purpose.** In 1D the total
velocity is uniform, and the water-balance defect *measures* this hypothesis:
it is exactly the volume that the reactions create or consume and that a
uniform `u` cannot accommodate. Salt and fines, on the other hand, do close to
machine precision.
