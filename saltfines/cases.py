"""Named scenarios, verifiable invariants, and the batch runner.

A `Case` is a problem described in terms of the MECHANISMS of `physics.py`,
not of loose parameter values. Writing

    Case("so_sal", "...", off=("dissolucao_mineral", "inventario_de_finos"))

says what the scenario investigates; writing `c_e=0, sigma_ai=0` would only
say what it configures. The difference matters when someone comes back to the
case six months later, or when a mechanism comes to be controlled by another
parameter.

The three groups
----------------
ESCADA      (ladder) reproduces the order in which the model was built, one
            mechanism per step. It is executable documentation: each step
            declares what it adds and what that should cause, and `pytest`
            checks it.
ISOLAMENTO  (isolation) switches on one damage channel at a time, to
            attribute the effect.
REFERENCIA  (reference) cases with a known answer (no damage, equilibrium
            limit) and the case with the constants calibrated by PHREEQC.

The invariants
--------------
Each case carries `checks`, predicates on the result. Each one is a `pytest`
test with a readable name. Besides them, `CROSS_CHECKS` compares cases with
each other: "the skin grows when fines come in" only makes sense with two
results at hand.

The invariants are QUALITATIVE on purpose (what vanishes, what appears, which
sign, which order), so that they keep holding in the quick profile used by
the suite. Locked numerical values belong to the regression test, which
already exists in `test_model.py`.

The catalogue is based on the LEGACY case
-----------------------------------------
Every scenario starts from `Params.legado()`, not from the default case. The
invariants were established with it, and with `c_w = 0.08` the dry zone forms
within fractions of a PVI, which makes each mechanism show up in the quick
profile within seconds. With the physical `c_w` of the default case (0.0016)
the dry front moves about 50 times slower: in the quick profile nothing would
dry out, and the salt invariants would start failing for lack of physics, not
because of a defect. Moving the catalogue to the default case requires a
horizon of a few PVI and re-establishing the invariants by running the batch.

Cost
----
`quick()` shrinks the domain and the horizon while keeping dx constant, which
preserves the dimensionless scales and therefore the qualitative properties.
The VALUES are not comparable between the two profiles.
"""

from dataclasses import dataclass, field, replace
from typing import (Any, Callable, Dict, Mapping, Optional, Sequence, Tuple)

from . import physics
from .parameters import Params

# Quick profile: SAME dx as the full case (0.1), smaller domain and time.
#
# Keeping dx is what preserves the kinetic length scales, without which the
# profiles would become diffuse and the qualitative invariants would stop
# holding. The domain of 12 accommodates the drying front, which in the legacy
# case advances at u c_w / (phi0 S_wr) = 0.48 per unit time and reaches ~1.4
# at t = 3. In the default case, with the physical c_w, it would reach 0.03,
# less than one cell.
QUICK: Mapping[str, Any] = {"domain_length": 12.0, "mesh_cells": 120}
QUICK_PVI = 0.8333              # t = 3.0, versus t = 10.5 in the full case

# Tolerance for "identically zero". It is not machine epsilon because the
# fields go through a nonlinear solver; it is small enough to distinguish
# "the mechanism is switched off" from "the mechanism produced little".
ZERO = 1.0e-12


@dataclass(frozen=True)
class Check:
    """A verifiable invariant of a case."""

    doc: str
    test: Callable[["CaseResult"], bool]


@dataclass(frozen=True)
class CrossCheck:
    """An invariant that compares cases."""

    doc: str
    cases: Tuple[str, ...]
    test: Callable[[Mapping[str, "CaseResult"]], bool]


@dataclass(frozen=True)
class Case:
    """A scenario.

    name       identifier, used in the CLI and in the output files
    doc        what this case shows
    off        switched-off mechanisms, by name from `physics.py`
    overrides  adjustments outside the mechanism catalogue
    pvi        horizon in injected pore volumes
    group      "escada", "isolamento" or "referencia"
    adds       in the escada group, what this step adds to the previous one
    checks     invariants verified by the suite
    """

    name: str
    doc: str
    off: Tuple[str, ...] = ()
    overrides: Mapping[str, Any] = field(default_factory=dict)
    pvi: float = 0.35
    group: str = "escada"
    adds: Tuple[str, ...] = ()
    checks: Tuple[Check, ...] = ()

    # -------------------------------------------------------------- params
    def params(self, **extra) -> Params:
        """Case `Params`, over the legacy case; `extra` has the last say."""
        valores: Dict[str, Any] = {}
        valores.update(physics.disable(*self.off))
        valores.update(self.overrides)
        valores.update(extra)
        return Params.legado(**valores)

    def quick(self) -> "Case":
        """Cheap version, for the test suite."""
        return replace(self, overrides={**QUICK, **dict(self.overrides)},
                       pvi=QUICK_PVI)

    # --------------------------------------------------------------- report
    @property
    def silenced(self) -> Tuple[str, ...]:
        """Inventories that the catalogue guarantees are zero in this case."""
        return physics.silenced_fields(self.off)

    @property
    def off_closure(self) -> Tuple[str, ...]:
        """Switched off, including those that depend on them."""
        return physics.closure(self.off)

    @property
    def on(self) -> Tuple[str, ...]:
        return physics.active(self.params())


# ---------------------------------------------------------------------------
# Reusable predicates
# ---------------------------------------------------------------------------
def _nulo(*campos: str) -> Callable[["CaseResult"], bool]:
    return lambda r: all(abs(r.totals[c]) < ZERO for c in campos)


def _positivo(*campos: str) -> Callable[["CaseResult"], bool]:
    return lambda r: all(r.totals[c] > ZERO for c in campos)


def _sem_dano(r: "CaseResult") -> bool:
    return r.minimum["kappa"] > 1.0 - 1.0e-9 and abs(r.skin) < 1.0e-9


def _com_dano(r: "CaseResult") -> bool:
    return r.minimum["kappa"] < 1.0 - 1.0e-6 and r.skin > 0.0


def _bate_com_a_auditoria(medido: float, tol: float = 0.10) -> bool:
    """Does the measured factor match what the unit audit predicts?

    It closes the loop: the audit computes, from densities and molar volumes,
    how much less salt the calibrated case should deposit, and the model
    confirms it. A large deviation would point to an error on one of the two
    sides.
    """
    from .chemistry import unit_audit

    previsto = unit_audit().salt_inventory_factor
    return abs(medido / previsto - 1.0) < tol


# ---------------------------------------------------------------------------
# The ladder: each step adds one mechanism to the previous one
# ---------------------------------------------------------------------------
_DEGRAUS = (
    ("imiscivel", (),
     "Pure two-phase displacement. No species crosses the interface: CO2 "
     "does not dissolve and water does not evaporate. It is a "
     "Buckley-Leverett problem, and serves as the baseline for everything "
     "else.",
     (Check("there is no solid at all in the domain",
            _nulo("A", "P", "Sa", "Sf")),
      Check("there is no dissolved salt or mineral",
            _nulo("Y", "M", "D", "N")),
      Check("permeability stays intact", _sem_dano),
      Check("residual water is NOT removed: without evaporation it merely "
            "stops flowing when krw vanishes",
            lambda r: r.minimum["S_l"] > 0.3))),
    ("miscivel", ("dissolucao_co2",),
     "CO2 now dissolves in the brine. The front is no longer a pure shock "
     "because part of the CO2 travels in the liquid phase, but there is still "
     "nothing that precipitates.",
     (Check("still no solids and no damage", _nulo("A", "P", "Sa", "Sf")),
      Check("permeability stays intact", _sem_dano),
      Check("residual water stays in place",
            lambda r: r.minimum["S_l"] > 0.3))),
    ("secagem", ("evaporacao",),
     "The gas now carries water. The immobile water, which the flow could "
     "not displace, is gradually evaporated and the dry zone forms near the "
     "inlet. The aquifer still holds fresh water.",
     (Check("the dry zone appears: S_l drops practically to zero",
            lambda r: r.minimum["S_l"] < 0.05),
      Check("the drying front has a well-defined position",
            lambda r: r.dry_front > 0.0),
      Check("with no salt in the aquifer, nothing precipitates",
            _nulo("A", "Sa", "Y")),
      Check("permeability stays intact", _sem_dano))),
    ("sal_movel", ("precipitacao_de_sal",),
     "The aquifer now contains salt. Salinity rises in the drying zone up to "
     "the solubility and the salt crystallizes. Nothing retains it yet: the "
     "crystals travel with the flow.",
     (Check("there is dissolved salt and suspended crystals",
            _positivo("Y", "A")),
      Check("nothing was retained, because filtration and stranding are "
            "switched off", _nulo("Sa", "Sf")),
      Check("salinity reaches the solubility somewhere",
            lambda r: r.maximum["omega"] > 0.99 * r.case.params().c_s),
      Check("permeability stays intact", _sem_dano))),
    ("sal_retido", ("encalhe", "filtracao_de_sal"),
     "The crystals are now captured: by stranding where the water dries out, "
     "and by deep-bed filtration along the way.",
     (Check("there is retained salt in the porous medium", _positivo("Sa")),
      Check("porosity drops where the salt stayed",
            lambda r: r.minimum["phi"] < r.case.params().porosidade),
      Check("still no damage, because beta_a and Kozeny-Carman are switched "
            "off", _sem_dano))),
    ("sal_danoso", ("dano_por_sal", "kozeny_carman"),
     "The retained salt now reduces permeability, through pore-throat "
     "blocking and through the loss of pore space. The first skin appears.",
     (Check("permeability drops and the skin becomes positive", _com_dano),
      Check("the damage comes from salt only: there are no fines",
            _nulo("Sf", "P")))),
    ("rocha_dissolve", ("dissolucao_mineral",),
     "The acidified brine now dissolves the rock. Porosity RISES in the "
     "reactive zone, which on its own reduces the damage; the effect that "
     "matters comes in the next step.",
     (Check("there is dissolved mineral and created pore space",
            _positivo("M", "D")),
      Check("porosity exceeds the initial value somewhere",
            lambda r: r.maximum["phi"] > r.case.params().porosidade),
      Check("dissolution does not release fines by itself",
            _nulo("P", "Sf")))),
    ("finos_livres", ("inventario_de_finos", "liberacao_de_finos",
                      "arraste_pelo_gas"),
     "Dissolution now releases the particles that the matrix cemented. With "
     "chi_gas_fines = 1 they travel in the gas, which carries them "
     "into the dry zone; since nothing travels in the brine, stranding does "
     "not deposit them, and there is still no filtration or fines damage.",
     (Check("there are suspended fines", _positivo("P")),
      Check("the fines do not damage yet: the skin is that of the previous "
            "step", lambda r: r.totals["Sf"] < 1.0e-4),
      Check("the attached inventory is intact: the meniscus does not act "
            "yet",
            lambda r: r.minimum["N"] > (1.0 - 1e-9)
            * r.case.params().sigma_ai))),
    ("finos_retidos", ("filtracao_de_finos", "dano_por_finos"),
     "The fines are now captured and cause damage. The two damage channels "
     "coexist, but still merely add up.",
     (Check("there are retained fines", _positivo("Sf")),
      Check("the damage is still present", _com_dano))),
    ("completo", ("destacamento_por_menisco", "amplificacao_da_filtracao"),
     "The meniscus now tears fines off during drainage, and the solid already "
     "retained now eases the capture of what comes later. The two channels "
     "stop adding up and start compounding. This is the full legacy case "
     "(Params.legado()), the basis of this catalogue.",
     (Check("the attached inventory was consumed by the meniscus",
            lambda r: r.minimum["N"] < r.case.params().sigma_ai),
      Check("no path releases more fines than the inventory held",
            lambda r: r.maximum["N"] <= r.case.params().sigma_ai + 1e-12),
      Check("salt and fines coexist as retained solids",
            _positivo("Sa", "Sf")),
      Check("the damage is still present", _com_dano))),
)


def _escada() -> Tuple[Case, ...]:
    """Build the ladder, accumulating the mechanisms switched on per step."""
    ligados: list = []
    casos = []
    for nome, acrescenta, doc, checks in _DEGRAUS:
        ligados.extend(acrescenta)
        desligados = tuple(
            m.name for m in physics.MECHANISMS
            if m.switchable and not m.off_by_default and m.name not in ligados)
        casos.append(Case(name=nome, doc=doc, off=desligados, group="escada",
                          adds=acrescenta, checks=checks))
    return tuple(casos)


ESCADA: Tuple[Case, ...] = _escada()


# ---------------------------------------------------------------------------
# Isolation and reference
# ---------------------------------------------------------------------------
ISOLAMENTO: Tuple[Case, ...] = (
    Case(
        name="so_sal",
        doc="Salt channel only. The fines leave the problem (zero inventory "
            "and dissolution switched off), so that all the observed damage "
            "is attributable to precipitation.",
        off=("dissolucao_mineral", "inventario_de_finos", "dano_por_finos"),
        group="isolamento",
        checks=(Check("there are no fines, neither free nor retained",
                      _nulo("P", "Sf", "N")),
                Check("there is retained salt and there is damage", lambda r: (
                    r.totals["Sa"] > ZERO and _com_dano(r)))),
    ),
    Case(
        name="so_finos",
        doc="Fines channel only. The aquifer holds fresh water, so nothing "
            "precipitates, but drainage and dissolution keep releasing "
            "particles.",
        off=("precipitacao_de_sal", "dano_por_sal"),
        group="isolamento",
        checks=(Check("there is no salt in any form", _nulo("Y", "A", "Sa")),
                Check("there are retained fines and there is damage",
                      lambda r: (
                    r.totals["Sf"] > ZERO and _com_dano(r)))),
    ),
    Case(
        name="sem_acoplamento",
        doc="Both channels switched on, but without the amplification of the "
            "filtration coefficient. Compared with the full case, it measures "
            "how much the coupling adds beyond the sum of the two damages.",
        off=("amplificacao_da_filtracao",),
        group="isolamento",
        checks=(Check("both solids are present", _positivo("Sa", "Sf")),
                Check("there is damage", _com_dano)),
    ),
)

REFERENCIA: Tuple[Case, ...] = (
    Case(
        name="sem_dano",
        doc="All the transport physics switched on, no damage term. However "
            "much salt and fines are deposited, the permeability must stay "
            "exactly equal to the initial one. It tests that the damage comes "
            "only from the damage mechanisms and does not leak through any "
            "other path.",
        off=("dano_por_sal", "dano_por_finos", "kozeny_carman"),
        group="referencia",
        checks=(Check("there is deposition of salt and of fines",
                      _positivo("Sa", "Sf")),
                Check("and even so k/k0 is identically 1 and the skin is zero",
                      _sem_dano)),
    ),
    Case(
        name="equilibrio",
        doc="Very fast crystallization and stranding kinetics. Recovers the "
            "instantaneous-precipitation limit, which is the classical "
            "formulation: the crystal is captured practically where it forms.",
        overrides={"tau_salt": 0.005, "tau_strand": 0.005},
        group="referencia",
        checks=(Check("almost all the solid salt is retained, not suspended",
                      lambda r: r.totals["A"]
                      < 0.05 * max(r.totals["Sa"], ZERO)),),
    ),
    Case(
        name="calibrado",
        doc="Full legacy case with the equilibrium constants corrected by the "
            "unit audit (see `chemistry/`): omega_0, c_s and c_g become truly "
            "volumetric, c_w and c_e stay the legacy ones, and the deposited "
            "salt drops. It is not the default case, which also has physical "
            "c_w and c_e and c_s in CO2-saturated brine.",
        group="referencia",
        checks=(Check("both solids are still present",
                      _positivo("Sa", "Sf")),
                Check("there is damage", _com_dano)),
    ),
)


# ---------------------------------------------------------------------------
# Cross-case invariants
# ---------------------------------------------------------------------------
CROSS_CHECKS: Tuple[CrossCheck, ...] = (
    CrossCheck(
        doc="dissolving CO2 in the brine changes the front, even without "
            "damage",
        cases=("imiscivel", "miscivel"),
        test=lambda r: abs(r["imiscivel"].totals["C"]
                           - r["miscivel"].totals["C"]) > 1e-6),
    CrossCheck(
        doc="evaporation is what creates the dry zone",
        cases=("miscivel", "secagem"),
        test=lambda r: (r["secagem"].minimum["S_l"]
                        < 0.2 * r["miscivel"].minimum["S_l"])),
    CrossCheck(
        doc="retaining the salt is what turns precipitation into deposition",
        cases=("sal_movel", "sal_retido"),
        test=lambda r: (r["sal_movel"].totals["Sa"] < ZERO
                        < r["sal_retido"].totals["Sa"])),
    CrossCheck(
        doc="dissolving the rock REDUCES the damage: opening pore space "
            "compensates, and the net effect of dissolution only becomes "
            "damage through the fines it releases",
        cases=("sal_danoso", "rocha_dissolve"),
        test=lambda r: r["rocha_dissolve"].skin < r["sal_danoso"].skin),
    CrossCheck(
        doc="retaining fines increases the damage relative to the previous "
            "step",
        cases=("finos_livres", "finos_retidos"),
        test=lambda r: r["finos_retidos"].skin > r["finos_livres"].skin),
    CrossCheck(
        doc="the meniscus dominates the fines channel: it retains an order of "
            "magnitude more than dissolution alone releases",
        cases=("finos_retidos", "completo"),
        test=lambda r: (r["completo"].totals["Sf"]
                        > 10.0 * r["finos_retidos"].totals["Sf"])),
    CrossCheck(
        doc="the meniscus and the amplification add damage on top of the two "
            "channels",
        cases=("finos_retidos", "completo"),
        test=lambda r: r["completo"].skin > r["finos_retidos"].skin),
    CrossCheck(
        doc="the amplification of the filtration coefficient adds damage",
        cases=("sem_acoplamento", "completo"),
        test=lambda r: r["completo"].skin > r["sem_acoplamento"].skin),
    CrossCheck(
        doc="the two channels COMPOUND: together they damage more than the "
            "sum of the two in isolation",
        cases=("so_sal", "so_finos", "completo"),
        test=lambda r: (r["completo"].skin
                        > r["so_sal"].skin + r["so_finos"].skin)),
    CrossCheck(
        doc="and most of that compounding does NOT come from the "
            "amplification of lambda: switching off b_lambda removes less than "
            "half of the "
            "excess over the sum (about one third in the quick profile: 3.4 "
            "of 11). The rest comes from the nonlinearity of k/k0 = KC(phi)/R "
            "in both solids at the same time",
        cases=("so_sal", "so_finos", "completo", "sem_acoplamento"),
        test=lambda r: (
            (r["completo"].skin - r["sem_acoplamento"].skin)
            < 0.5 * (r["completo"].skin - r["so_sal"].skin
                     - r["so_finos"].skin))),
    CrossCheck(
        doc="fast kinetics approaches the instantaneous flash: less "
            "suspension",
        cases=("equilibrio", "completo"),
        test=lambda r: (r["equilibrio"].totals["A"] / r["equilibrio"].totals["Sa"]
                        < r["completo"].totals["A"] / r["completo"].totals["Sa"])),
    CrossCheck(
        doc="the PHREEQC calibration reduces the deposited salt by the factor "
            "that the unit audit PREDICTS, within 10%",
        cases=("calibrado", "completo"),
        test=lambda r: _bate_com_a_auditoria(
            r["completo"].totals["Sa"] / r["calibrado"].totals["Sa"])),
)


# ---------------------------------------------------------------------------
# Access
# ---------------------------------------------------------------------------
def calibrated_case() -> Case:
    """The `calibrado` case, with the corrections read from the PHREEQC table.

    Kept separate because it depends on the versioned table in `chemistry/`.
    It fails with the regeneration instruction instead of running with the
    uncorrected values.
    """
    from .chemistry import unit_audit

    base = next(c for c in REFERENCIA if c.name == "calibrado")
    return replace(base, overrides=dict(unit_audit().corrections()))


def all_cases(include_calibrated: bool = True) -> Tuple[Case, ...]:
    """The full batch, in catalogue order."""
    casos = list(ESCADA) + list(ISOLAMENTO)
    for c in REFERENCIA:
        if c.name == "calibrado":
            if not include_calibrated:
                continue
            try:
                c = calibrated_case()
            except Exception:
                continue          # table missing: case left out of the batch
        casos.append(c)
    return tuple(casos)


_POR_NOME: Dict[str, Case] = {
    c.name: c for c in list(ESCADA) + list(ISOLAMENTO) + list(REFERENCIA)}


def names() -> Tuple[str, ...]:
    return tuple(_POR_NOME)


def get(name: str) -> Case:
    if name == "calibrado":
        return calibrated_case()
    try:
        return _POR_NOME[name]
    except KeyError:
        raise KeyError(f"unknown case: {name!r}\n"
                       f"available: {', '.join(_POR_NOME)}") from None


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------
INVENTARIOS = ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N")
EXTREMOS = ("phi", "kappa", "S_l", "S_g", "omega", "N", "Sa", "Sf")


@dataclass(frozen=True)
class CaseResult:
    """What a case produced. Data, never text."""

    case: Case
    observables: Mapping[str, float]
    totals: Mapping[str, float]        # integral of each field over the domain
    minimum: Mapping[str, float]
    maximum: Mapping[str, float]
    dry_front: float                   # position of the drying front
    steps: int

    @property
    def skin(self) -> float:
        return float(self.observables.get("skin_k", float("nan")))

    def summary(self) -> Dict[str, float]:
        """The quantities that go into the comparison table."""
        return {
            "skin": self.skin,
            "k_glob": float(self.observables.get("k_glob", float("nan"))),
            "kappa_min": self.minimum["kappa"],
            "Sa": self.totals["Sa"],
            "Sf": self.totals["Sf"],
            "A": self.totals["A"],
            "P": self.totals["P"],
            "D": self.totals["D"],
            "phi_max": self.maximum["phi"],
            "S_l_min": self.minimum["S_l"],
            "dry_front": self.dry_front,
            "steps": float(self.steps),
        }

    def failures(self) -> Tuple[str, ...]:
        """Invariants of the case that did NOT pass."""
        return tuple(c.doc for c in self.case.checks if not c.test(self))


def run(case: Case, quick: bool = False, **extra) -> CaseResult:
    """Run a case and return the result. Imports Firedrake on demand."""
    from .model import Model

    c = case.quick() if quick else case
    p = c.params(**extra)
    m = Model(p)
    m.advance_to_pvi(c.pvi)

    campos = {n: m.field(n) for n in set(INVENTARIOS) | set(EXTREMOS)}
    seco = m.x[campos["S_l"] < 2.0 * p.sl_film]
    return CaseResult(
        case=c,
        observables={k: float(v) for k, v in m.observables().items()},
        totals={n: float(campos[n].sum()) * p.dx for n in INVENTARIOS},
        minimum={n: float(campos[n].min()) for n in EXTREMOS},
        maximum={n: float(campos[n].max()) for n in EXTREMOS},
        dry_front=float(seco.max()) if seco.size else 0.0,
        steps=m.n_steps,
    )


def run_batch(cases: Optional[Sequence[Case]] = None, quick: bool = False,
              echo=None) -> Dict[str, CaseResult]:
    """Run a batch. `echo(case, result)` receives each case as it finishes."""
    alvo = tuple(cases) if cases is not None else all_cases()
    saida: Dict[str, CaseResult] = {}
    for c in alvo:
        r = run(c, quick=quick)
        saida[c.name] = r
        if echo is not None:
            echo(c, r)
    return saida


def cross_failures(resultados: Mapping[str, CaseResult]) -> Tuple[str, ...]:
    """Cross-case invariants that did not pass, among the applicable ones."""
    ruins = []
    for cc in CROSS_CHECKS:
        if all(n in resultados for n in cc.cases) and not cc.test(resultados):
            ruins.append(cc.doc)
    return tuple(ruins)
