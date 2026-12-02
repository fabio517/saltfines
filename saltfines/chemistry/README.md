# saltfines.chemistry

Hydrogeochemical calibration of the model's equilibrium constants with
PHREEQC 3.

> **Which case is audited.** The audit below is of the constants of the
> **legacy case** (`Params.legado()`), the default case until 16/10/2026 and
> the one behind the published results. Since then the package's default case
> is thermodynamically consistent: the five constants come from PHREEQC in the
> volume bases the equations use, through test V01 of the validation against
> PHREEQC.
> The difference
> with respect to the corrections of this audit lies in `c_s`: here it is
> converted in the brine **without** CO₂ (0.14866), and the default case uses
> the **CO₂-saturated** brine (0.14410), because the model dilutes `omega` by
> the dissolved CO₂. The default case also uses physical `c_w` and `c_e`,
> which this audit does not correct.
> `unit_audit(Params(), assumed_mass_fraction=0.13)` confirms that it is
> already in the right bases (`test_o_caso_padrao_passa_na_auditoria`).

## The architecture decision

PHREEQC runs **once, offline**, and writes a versioned table. The transport
model reads constants from that table and never calls PHREEQC.

The alternative would be coupling per time step, as PHAST does. That would
break the monolithic semismooth Newton and the machine-precision conservation
that the tests guarantee, in exchange for a generality this problem does not
use: there is a single initial brine, and evaporation is a **one-parameter**
path. All of the salt chemistry, including a multimineral assemblage,
collapses into curves of one variable without loss of information.

The caveat is recorded in `brine.py` and comes from section 7.2.8.8 of
Nordstrom and Campbell (2014): fractional crystallization and equilibrium
crystallization produce different sequences, and redissolution does not
follow the reverse path when the crystals separate from the fluid. In our
model the crystals travel and are retained, i.e. there is separation. The
table is exact on the precipitation branch and approximate on the
redissolution branch.

## Usage

```bash
python -m saltfines chemistry                          # the audit (of the legacy case)
python -m saltfines chemistry --benchmarks             # the test cases
python -m saltfines chemistry --refresh                # regenerates the table
python -m saltfines chemistry --calibration calib.json # writes the corrections
```

```python
from saltfines import Params
from saltfines.chemistry import unit_audit

a = unit_audit()                    # by default, the legacy case
a.by_name("c_s").inferred_basis     # 'massica'
a.salt_inventory_factor             # 1.996
a.corrected_params()                # the legacy case in the convention it declares

unit_audit(Params(), assumed_mass_fraction=0.13).salt_inventory_factor  # 1.000
```

The corrections written by `--calibration` apply to the legacy case: read
with `Params.from_json`, they complete the **default** case, which already
has other constants. For the `calibrado` scenario, use
`cases.calibrated_case()`.

Neither Firedrake nor PHREEQC is needed for this: the audit reads the
versioned JSON. `phreeqpython` is only needed for `--refresh` and
`--benchmarks`.

```bash
pip install phreeqpython
```

## The finding

### The evidence is documentary, not inferred

The `Params` docstring stated that "all fractions are VOLUMETRIC (including
`omega` and `c_s`)". The model source says the opposite, in so many words:

| file | text |
|---|---|
| `main.tex:229` | "salt is soluble in brine up to the **mass fraction** $c_s$" |
| `main.tex:239` | "$\omega$ is the salt **mass fraction** in brine" |
| `main.tex:457` | "$c_s = 0.26$ ($\sim$ NaCl, **26 wt%**)" |
| `3_phase_salt_and_fines_v2.py:50` | "solubilidade do sal na salmoura (~NaCl **26 wt%**)" (salt solubility in brine) |

That is: the **values** are right as mass fractions, and what was wrong was
the docstring of the refactored package. This has already been fixed in
`parameters.py`.

The matter does not end there, because the equations require **volumes** in
three places:

```
phi   = phi0 + D - Sa - Sf                    porosity
q     = 1 - A - P                             pore fraction with fluid
water = phi (S_g w_g + S_l (1-chi) - Y)       brine volume balance
```

A model that declares mass fractions and uses them where volumes are required
is dimensionally inconsistent, and that is what the audit measures.

### The numbers, at 50 °C and 150 bar

| parameter | declared | mass | apparent vol. | crystal vol. | target | decl/target | evidence |
|---|---|---|---|---|---|---|---|
| `c_s` | 0.26000 | 0.26967 | 0.12346 | **0.14866** | crystal | 1.749× | independente |
| `omega_0` | 0.13000 | — | 0.05101 | **0.06513** | crystal | 1.996× | derivada |
| `c_g` | 0.16000 | 0.03430 | 0.02630 | — | volume | 6.083× | independente |
| `c_w` | 0.08000 | 0.00197 | — | — | nenhum | — | externa |

**Only `c_s` carries independent evidence.** It is a solubility, and PHREEQC
computes it without knowing what the model declared: 26.97 wt%, against the
26 wt% the paper states.

**`omega_0` carries no evidence at all.** It describes the aquifer; it is an
*input* and not a measurable constant. The physical value can only be
obtained by reading the declared one as a mass fraction, which makes the
comparison circular by construction: it would give a ratio of 1.0000 for any
input. The field comes out marked as `derivada` and produces a
**conversion**, not a verdict. An earlier version of this audit presented
that tautology as a finding;
`test_omega_0_nao_carrega_evidencia_e_esta_marcado_como_tal` exists to
prevent it from coming back.

**`c_g` and `c_w` reproduce no basis at all.** They are lumped values, chosen
to give a wide two-phase window (`a = 1 − c_w − c_g = 0.76`, against ≈0.96
physically). Treating the quartet as a single "unit error" would be wrong.

### The two volume conventions, and why the model needs both

A dissolved solute can be assigned the **crystal** volume (26.99 cm³/mol) or
the **apparent** volume,

```
V_ap = (V_solution − V_pure_solvent) / n_solute,
```

which satisfies `V_solution = V_solvent + n·V_ap` by construction
(21.1 cm³/mol at the aquifer salinity, 22.4 at saturation).

The model uses `Y` in **both** senses:

- in the water balance, `Y` is subtracted from the brine volume → **dissolved**
  volume;
- in `Psi = phi(Y − c_s·S_l)`, `Y` becomes `A` at a 1:1 ratio, and `A`
  displaces fluid in `q = 1 − A − P` → **crystal** volume.

The two differ by 1.28 at the aquifer salinity. Since the model conserves
salt **volume** (the sum of the sources of `Y`, `A` and `Sa` in
`equations.py` is identically zero), there is no constant that honours both
readings. One would have to conserve **moles**, with two distinct volume
conversions. That is a formulation decision, not a fit.

The corrections adopt the **crystal** convention, because the solid deposit
is what closes the pore and feeds the damage, while the error this leaves in
the water balance is of order 1% of the pore volume.

**Factor on the deposited salt: 1.996.** An earlier version said 2.117,
because it used the apparent molar volume at *saturation* (22.42) to convert
the *aquifer* point (21.14). That is six percent, and
`test_o_fator_usa_o_volume_molar_DO_PONTO_INICIAL` catches the error.

### What this does NOT mean

`beta_a` and `beta_f` are declared provisional in `parameters.py`
("provisional values, pending core-flood") and as *mock* in Table 1 of the
paper. Since damage enters through `R = 1 + beta_a·Sa + beta_f·Sf`, a factor
of two in `Sa` is absorbed by `beta_a/2`: while neither of the two is
calibrated, only the **product** is meaningful.

The channel without a free parameter is the porosity,
`phi = phi0 + D − Sa − Sf`, and that one does change. The correction fixes
the volume bookkeeping and the basis for a future calibration of `beta_a`; it
does not "deflate the predicted damage".

## Test cases

Nordstrom and Campbell (2014), section 7.2.8.9, argue that test cases should
be standard practice when using geochemical codes. `python -m saltfines
chemistry --benchmarks`:

**1. Fugacity convention.** PHREEQC 3 applies Peng-Robinson internally: the
target of `EQUILIBRIUM_PHASES CO2(g)` is the log₁₀ of the **partial**
pressure, not of the fugacity. Supplying the already corrected fugacity
counts the correction twice and underestimates the solubility by about 40%.
That was the error made in the first version of `phreeqc.py`, and this case
catches it: the target in log₁₀(P) reproduces a `GAS_PHASE` at fixed pressure
with a difference of 2.5·10⁻⁷. Treating CO₂ as an ideal gas would be off by
108%.

**2. Pitzer against extended Debye-Hückel.** The warning of Allen et al.
(2005), reproduced at our conditions:

| m(NaCl) | CO₂ pitzer | CO₂ phreeqc.dat | difference | pH pitzer | pH phreeqc.dat |
|---|---|---|---|---|---|
| 0.000 | 1.2577 | 1.2381 | 1.6% | 3.086 | 3.085 |
| 2.557 | 0.8070 | 0.6881 | 14.7% | 2.804 | 2.995 |
| 6.318 | 0.4293 | 0.2904 | **32.4%** | 2.415 | 2.975 |

The databases agree in fresh water, where the choice does not matter, and
diverge in saturated brine, which is where our problem takes place. Half a pH
unit is 3.5× in H⁺ activity, which is the driver of the mineral dissolution
that releases the fines. That is why `pitzer.dat` is the default, following
conclusion (v) of Grenthe et al. (1997) cited in section 7.2.5.

**3. Against experimental reference.**

| quantity | computed | reference | error |
|---|---|---|---|
| CO₂ in pure water, 50 °C and 150 bar | 1.2577 mol/kgw | band 1.15–1.35 (Duan and Sun, 2003) | +0.6% |
| halite at 25 °C and 1 bar | 6.1292 mol/kgw | 6.15 (26.45% by mass) | −0.3% |

The second is the number that supports `c_s`.

**4. Peng-Robinson** against Span and Wagner (1996), at four points.

### The finding is insensitive to the database

The chapter points to the choice of database as the largest source of
divergence between codes, and test case 2 measures 32% in dissolved CO₂. It
is therefore worth asking whether the conclusion of the audit survives the
swap. It does, unchanged:

| | `pitzer.dat` | `phreeqc.dat` | difference |
|---|---|---|---|
| `c_s` (crystal vol.) | 0.14866 | 0.14921 | 0.4% |
| `omega_0` (crystal vol.) | 0.06513 | 0.06513 | 0.0% |
| crystal/dissolved ratio | 1.204 | 1.204 | 0.0% |
| factor on the deposited salt | 1.996 | 1.996 | 0.0% |
| volumetric `c_g` | 0.02630 | 0.02249 | **17%** |
| CO₂ salting-out | 0.341 | 0.233 | **46%** |

The reason is that the volume fractions come from the **volume** model (the
`-Vm` parameters of Appelo, 2015), practically identical in the two
databases, and not from the activity coefficients. `c_g` comes from chemical
equilibrium and carries all of the divergence.

The separation is the useful result: **the unit correction is robust; the
calibration of `c_g` is not** and must carry an uncertainty band when used.
Both tables are versioned in `reference/`, and the comparison runs without
PHREEQC (`test_o_achado_nao_depende_do_modelo_de_atividade`).

## The measured effect on the model

The `calibrado` case of the scenario batch (see `cases.py`) runs the legacy
case with the converted constants. Quick profile, against the `completo` case
(the legacy one):

| | completo | calibrado | ratio |
|---|---|---|---|
| `Sa` (retained salt) | 0.02944 | 0.01439 | **2.046** |
| `Sf` (retained fines) | 0.15903 | 0.15417 | 1.03 |
| skin | 131.20 | 76.60 | 1.71 |
| `K_glob/k₀` | 0.0825 | 0.1075 | 0.77 |
| minimum `k/k₀` | 0.0194 | 0.0329 | 0.59 |
| dry-out front | 1.45 | 1.15 | 1.26 |

**The audit predicts the result within 2.5%**: measured factor 2.046 against
1.996 predicted from densities and molar volumes. The corresponding
`CrossCheck` verifies this automatically with a 10% tolerance, which closes
the loop between chemistry and transport: a large deviation would point to
an error on one of the two sides.

The skin responds less than the salt (1.71 against 2.05) because
`k/k₀ = KC(φ)/R` damps it and because the fines contribution barely changes.

## What remains open

Recorded here instead of silenced, in the spirit of section 7.2.9 of the
chapter.

- **`c_w` remains uncalibrated in this audit.** The water content of the
  CO₂-rich phase requires a mutual-solubility model with an equation of state
  for the non-aqueous phase. The value used in the audit comes from Spycher
  and Pruess (2005) and enters marked as external. `corrections()` does not
  include it, because changing it alone would leave the flash unbalanced.
  (The default case uses the `c_w` of validation test V01, with the
  `GAS_PHASE` of PHREEQC 3.8.6 over the aquifer brine.)
- **`c_e`, `gamma_diss` and `alpha_diss`** (mineral dissolution) were not
  audited here. (The default case uses the `c_e` of V01, the calcite ΔCa,
  with `gamma_diss` read as the carbonate fraction of the rock.) `gamma_diss`
  follows exactly from the stoichiometry and molar volume of the mineral;
  `c_e` follows from the SI = 0 condition under acidification, with the rate
  law of Palandri and Kharaka (2004); `alpha_diss` does not follow from
  thermodynamics and remains empirical.
- **The closures remain constant.** `c_g`, `c_w` and `c_s` vary along the
  evaporation path (the table already holds this variation), but the model
  uses a single value for each. Making `c_w` a function of water activity
  would give evaporation a self-limiting mechanism that does not exist today:
  a₍w₎ falls from 0.9094 in the aquifer to 0.7457 at saturation.
- **Seawater evaporation** (Figure 16 of the chapter, dolomite → gypsum →
  anhydrite → halite) is not among the test cases. It would validate the
  multimineral path, which is the next stage and not this one.
- **`beta_a` and `beta_f`** are petrophysics, not chemistry, and remain
  pending core-flood.

## Organization

| module | content |
|---|---|
| `units.py` | mass / molality / volume conversion, and Peng-Robinson. Pure arithmetic, no dependencies. |
| `brine.py` | `BrinePath`: the tabulated evaporation path, with provenance. |
| `phreeqc.py` | **optional** backend that generates the table. The only module that imports PHREEQC, and never called in production. |
| `audit.py` | the unit audit and the calibration JSON. |
| `benchmarks.py` | the test cases above. |
| `reference/` | the versioned tables, one per (T, P, database). |

The table stores its own provenance: database, IPhreeqc and phreeqpython
versions, T, P, fugacity and date. A change of database shows up as a
versioned change, and not as a result that changed by itself.

## The volume convention

There are two ways to assign a volume to a dissolved solute: the crystal
volume (M/ρ) or the **apparent** volume,

```
V_ap = (V_solution − V_pure_solvent) / n_solute,
```

which satisfies `V_solution = V_solvent + n·V_ap` by construction. The second
is the only one compatible with a volumetric compositional model, in which
the fluid volume must be the sum of the component volumes. It is the one used
here, and `test_volume_da_solucao_e_aditivo_por_construcao` checks the
identity.

The difference between the two is not bookkeeping: it is exactly the 1.204
factor the model needs to know when crystallizing.

## References

- Nordstrom, D. K. and Campbell, K. M. (2014). *Modeling Low-Temperature
  Geochemical Processes*. Treatise on Geochemistry, 2nd ed., vol. 7,
  pp. 27–68. Gives the division between what to assume at equilibrium and
  what to treat as kinetic (Fig. 4), the choice of Pitzer for brine
  (sec. 7.2.5) and the insistence on test cases (sec. 7.2.8.9).
- Appelo, C. A. J., Parkhurst, D. L. and Post, V. E. A. (2014). *Equations for
  calculating hydrogeochemical reactions of minerals and gases such as CO₂ at
  high pressures and temperatures*. Geochim. Cosmochim. Acta 125, 49–67.
- Appelo, C. A. J. (2015). *Principles, caveats and improvements in databases
  for calculating hydrogeochemical reactions in saline waters from 0 to 200 °C
  and 1 to 1000 atm*. Applied Geochemistry 55, 62–71. Basis of the volume
  model.
- Duan, Z. and Sun, R. (2003). Chemical Geology 193, 257–271.
- Spycher, N. and Pruess, K. (2005). Geochim. Cosmochim. Acta 69, 3309–3320.
- Palandri, J. L. and Kharaka, Y. K. (2004). USGS Open-File Report 2004-1068.
