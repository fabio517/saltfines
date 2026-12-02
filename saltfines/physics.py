"""Catalogue of the physical mechanisms, and how to switch each one off.

Why this exists
---------------
The model couples eight processes. When a result is surprising, the first
question is always "which part is doing this?", and answering it requires
switching mechanisms off one at a time. Without a catalogue, that operation
becomes a collection of magic values scattered across scripts (`beta_a=0`
here, `use_meniscus=False` there) that nobody knows to be complete.

Here each mechanism is DATA with four things: what it is physically, the law
that implements it, the parameters that control it, and the values that switch
it off completely. A single table then serves four uses:

* `python -m saltfines physics` prints the catalogue for newcomers to the
  project;
* `cases.py` composes scenarios by requesting mechanisms by name;
* `tests/test_physics.py` checks that each switch-off does what it promises;
* anyone wanting a new problem reads the table and chooses what to switch on.

The testable contract
---------------------
`silences` lists the inventories that become IDENTICALLY ZERO when the
mechanism is switched off. It is a contract verified by simulation, not a
promise in a comment; the test runs on the legacy case, in which those
inventories are non-zero with the mechanism on. Mechanisms whose switch-off
zeroes nothing have an empty `silences` and explain why in `note` (typically
because another path feeds the same field).

`needs` records dependency: switching a mechanism off in practice switches off
those that depend on it. `closure()` closes this relation.

What is NOT switchable
----------------------
Two processes have no switch, and the reason is the same in both cases: they
are consequences of conservation, not independent mechanisms.

* The TRANSPORT of suspended crystals. They travel on the carrier `psi_salt`,
  which is the interstitial velocity of the phase that carries them. There is
  no way to zero it without stopping the flow.
* PRECIPITATION when the brine dries out. With salt present and water leaving,
  the salt must precipitate: it is the mass balance, not an optional kinetics.
  That is why `precipitacao_de_sal` is switched off by removing the SALT
  (`omega_0 = 0`), and not by forbidding the reaction. The other way is to
  switch off `evaporacao`, and that is why one depends on the other.
"""

from dataclasses import dataclass
from typing import Any, Dict, Iterable, Mapping, Tuple

from .parameters import Params


@dataclass(frozen=True)
class Mechanism:
    """A physical process of the model.

    name      short identifier, used in the CLI and in `cases.py`
    title     readable name
    doc       what happens, physically
    law       the implemented expression, as it appears in the code
    where     module and function where it lives
    knobs     `Params` parameters that control it
    off       overrides that switch it off completely; None if not switchable
    silences  inventories that become zero when switched off (tested contract)
    needs     mechanisms without which this one does not operate
    note      caveat, typically why `silences` is empty
    """

    name: str
    title: str
    doc: str
    law: str
    where: str
    knobs: Tuple[str, ...]
    off: Mapping[str, Any] = None
    silences: Tuple[str, ...] = ()
    needs: Tuple[str, ...] = ()
    note: str = ""
    off_by_default: bool = False

    @property
    def switchable(self) -> bool:
        return self.off is not None


MECHANISMS: Tuple[Mechanism, ...] = (
    Mechanism(
        name="deslocamento",
        title="Two-phase displacement with fractional flow",
        doc="The injected CO2 pushes the brine. The front is a "
            "Buckley-Leverett shock, and it is the substrate on which "
            "everything else happens.",
        law="f = lam_g / (lam_g + lam_l), with Brooks-Corey",
        where="state.phase_state, relperm",
        knobs=("u_darcy", "visc_gas", "visc_water", "krg_max", "krw_max",
               "n_g", "n_w", "s_gr", "s_wr", "use_pressure_control",
               "pressure_ceiling"),
        off=None,
        note="not switchable: it is the flow. For a purely advective "
             "case, switch off all the others. With "
             "use_pressure_control the rate is no longer imposed and is "
             "instead limited by the well overpressure (pressure_ceiling).",
    ),
    Mechanism(
        name="dissolucao_co2",
        title="CO2 dissolved in the brine",
        doc="Part of the CO2 enters the liquid phase. This is what acidifies "
            "the brine and, therefore, what drives the dissolution of the "
            "rock.",
        law="chi = min(z, c_g)",
        where="state.phase_state",
        knobs=("c_g",),
        off={"c_g": 0.0},
        silences=("M", "D"),
        note="switching it off also kills mineral dissolution: without "
             "dissolved CO2 there is no acidification, and kinetics imposes "
             "c_eq = 0. It is a switch, not a limit: for every c_g > 0, "
             "c_eq = c_e chi / c_g equals c_e where the brine is saturated "
             "with CO2 (chi = c_g), so reducing c_g does not weaken the "
             "acidification, which depends only on c_e.",
    ),
    Mechanism(
        name="evaporacao",
        title="Evaporation of water into the gas phase (dry-out)",
        doc="The CO2 carries water. The immobile water is progressively "
            "removed, the salinity rises and the dry zone forms near the "
            "well.",
        law="w_g = min(c_w, 1 - z)",
        where="state.phase_state",
        knobs=("c_w",),
        off={"c_w": 0.0},
        silences=("A", "Sa"),
        note="without evaporation the brine never concentrates, so there "
             "is no precipitation: omega remains at omega_0 < c_s.",
    ),
    Mechanism(
        name="precipitacao_de_sal",
        title="Kinetic crystallization of salt",
        doc="When the salinity exceeds the solubility, the excess "
            "crystallizes with relaxation time tau_salt. In the limit "
            "tau -> 0 the instantaneous flash is recovered.",
        law="cry = max(phi (Y - c_s S_l), 0) / tau_salt",
        where="kinetics.compute_rates",
        knobs=("omega_0", "c_s", "tau_salt"),
        off={"omega_0": 0.0},
        silences=("Y", "A", "Sa"),
        needs=("evaporacao",),
        note="switched off by removing the SALT, not by forbidding the "
             "reaction: with salt present and water leaving, precipitation "
             "is a consequence of the mass balance.",
    ),
    Mechanism(
        name="filtracao_de_sal",
        title="Capture of crystals by deep-bed filtration",
        doc="Suspended crystals are retained at the pore throats at a rate "
            "proportional to the particle flux.",
        law="lambda_salt * lam_amp * |u| * psi_salt * A",
        where="kinetics.compute_rates, function `captura`",
        knobs=("lambda_salt",),
        off={"lambda_salt": 0.0},
        note="does not zero Sa on its own: stranding during dry-out still "
             "deposits. For Sa = 0 also switch off `encalhe`.",
    ),
    Mechanism(
        name="encalhe",
        title="Stranding of suspended particles when the water dries out",
        doc="The liquid carrier disappears in the dry zone. Whatever was "
            "suspended in it must be deposited, otherwise it would remain "
            "suspended in a phase that no longer exists.",
        law="phi X theta_dry / tau_strand, with theta_dry = clip(1 - S_l/sl_film)",
        where="kinetics.compute_rates, function `captura`",
        knobs=("use_stranding", "tau_strand", "sl_film"),
        off={"use_stranding": False},
        note="the same capture law applies to salt and fines, with weight "
             "(1 - chi_gas_*) on the fraction travelling in the brine. In "
             "the base case chi_gas_salt = 0 and chi_gas_fines = 1, so "
             "stranding acts fully on the crystals and does not act on the "
             "fines.",
    ),
    Mechanism(
        name="dissolucao_mineral",
        title="Dissolution of the rock by acidification",
        doc="The acidified brine dissolves part of the rock. A single signed "
            "term covers dissolution, re-precipitation during dry-out and "
            "re-precipitation on meeting non-acidified water.",
        law="r_d = (c_eq S_l - M) phi / (eps_diss gamma_diss), c_eq = c_e chi/c_g",
        where="kinetics.compute_rates",
        knobs=("c_e", "eps_diss", "gamma_diss", "phi_max_ratio"),
        off={"c_e": 0.0},
        silences=("M", "D"),
        needs=("dissolucao_co2",),
    ),
    Mechanism(
        name="liberacao_de_finos",
        title="Release of fines by dissolution",
        doc="Dissolving the matrix frees the particles it cemented. Only the "
            "positive part of the rate releases: re-precipitation does not "
            "reabsorb fines.",
        law="alpha_diss * max(r_d, 0)",
        where="kinetics.compute_rates",
        knobs=("alpha_diss",),
        off={"alpha_diss": 0.0},
        needs=("dissolucao_mineral",),
        note="does not zero P on its own: meniscus detachment still "
             "releases.",
    ),
    Mechanism(
        name="inventario_de_finos",
        title="Fines attached to the rock",
        doc="The stock of particles already in the pore, attached to the "
            "grain, waiting for a cause to come loose. It is a conserved "
            "unknown, which prevents any path from releasing more than "
            "exists.",
        law="N(0) = sigma_ai",
        where="equations.EQUATIONS, row N",
        knobs=("sigma_ai",),
        off={"sigma_ai": 0.0},
        silences=("N",),
    ),
    Mechanism(
        name="destacamento_por_menisco",
        title="Meniscus detachment (maximum retention function)",
        doc="As drainage advances, the meniscus sweeps the grain surface and "
            "tears off the attached fines. The maximum admissible retention "
            "decreases with gas saturation and the excess is released.",
        law="detach = max(N - sigma_ai (1 - s^b_mrf), 0) / tau_men",
        where="kinetics.compute_rates",
        knobs=("use_meniscus", "b_mrf", "tau_men", "sigma_ai"),
        off={"use_meniscus": False},
        needs=("inventario_de_finos",),
        note="when off, N remains at sigma_ai: the inventory stays intact "
             "rather than absent.",
    ),
    Mechanism(
        name="filtracao_de_finos",
        title="Capture of fines by deep-bed filtration",
        doc="Same law as for the crystals, with its own coefficient. It is "
            "the classical channel of damage by fines migration.",
        law="lambda_fines * lam_amp * |u| * psi_fines * P",
        where="kinetics.compute_rates, function `captura`",
        knobs=("lambda_fines",),
        off={"lambda_fines": 0.0},
        note="does not zero Sf on its own: stranding still deposits.",
    ),
    Mechanism(
        name="arraste_pelo_gas",
        title="Entrainment of fines by the gas phase",
        doc="Unlike the salt crystals, the fines keep moving where the water "
            "has already dried out, because the gas carries them. Without "
            "this they would stop together with the water and would not "
            "reach the dry zone.",
        law="psi_fines = (1 - chi_gas_fines) psi_l + chi_gas_fines psi_g",
        where="state.phase_state",
        knobs=("chi_gas_fines", "chi_gas_salt"),
        off={"chi_gas_fines": 0.0},
    ),
    Mechanism(
        name="amplificacao_da_filtracao",
        title="Amplification of the filtration coefficient",
        doc="The solid already retained narrows the throats and increases "
            "the capture probability of what comes next. It is the coupling "
            "that makes the two damage channels compound instead of merely "
            "adding up.",
        law="lam_amp = 1 + b_lambda (Sa + Sf) / phi0",
        where="kinetics.compute_rates",
        knobs=("b_lambda",),
        off={"b_lambda": 0.0},
    ),
    Mechanism(
        name="dano_por_sal",
        title="Throat blocking by retained salt",
        doc="The deposited salt reduces the permeability beyond what the "
            "loss of porosity explains.",
        law="R = 1 + beta_a Sa + beta_f Sf",
        where="state.phase_state, observables.permeability_ratio",
        knobs=("beta_a",),
        off={"beta_a": 0.0},
    ),
    Mechanism(
        name="dano_por_finos",
        title="Throat blocking by retained fines",
        doc="Same form, with its own coefficient.",
        law="R = 1 + beta_a Sa + beta_f Sf",
        where="state.phase_state, observables.permeability_ratio",
        knobs=("beta_f",),
        off={"beta_f": 0.0},
    ),
    Mechanism(
        name="kozeny_carman",
        title="Damage by porosity reduction",
        doc="The part of the damage explained by the loss of pore space "
            "itself, with no free parameter. When off, k/k0 responds only to "
            "throat blocking, which allows the two contributions to be "
            "separated.",
        law="(phi/phi0)^n_kc [(1-phi0)/(1-phi)]^2",
        where="observables.permeability_ratio",
        knobs=("use_kozeny_carman", "n_kc"),
        off={"use_kozeny_carman": False},
    ),
    Mechanism(
        name="dano_seletivo_ao_gas",
        title="Part of the damage that falls on krg",
        doc="Splits the resistance between the absolute permeability and the "
            "gas relative permeability. The exponents add up to one, so that "
            "the total resistance seen by the gas does not depend on the "
            "split.",
        law="krg_eff = krg / R^chi_d,  k/k0 = KC / R^(1-chi_d)",
        where="state.phase_state, observables.permeability_ratio",
        knobs=("gas_damage_split",),
        off={"gas_damage_split": 0.0},
        off_by_default=True,
        note="already off in the base case (chi_d = 0): all the damage "
             "falls on the absolute permeability.",
    ),
)

BY_NAME: Dict[str, Mechanism] = {m.name: m for m in MECHANISMS}
SWITCHABLE: Tuple[str, ...] = tuple(m.name for m in MECHANISMS if m.switchable)


# ---------------------------------------------------------------------------
def get(name: str) -> Mechanism:
    """Look up by name, with a helpful message on a miss."""
    try:
        return BY_NAME[name]
    except KeyError:
        raise KeyError(
            f"unknown mechanism: {name!r}\n"
            f"available: {', '.join(sorted(BY_NAME))}") from None


def closure(names: Iterable[str]) -> Tuple[str, ...]:
    """Close the set under `needs`: switching X off switches off whatever
    depends on X.

    Returns in catalogue order, so that the output is stable.
    """
    alvo = {get(n).name for n in names}
    mudou = True
    while mudou:
        mudou = False
        for m in MECHANISMS:
            if m.name not in alvo and any(d in alvo for d in m.needs):
                alvo.add(m.name)
                mudou = True
    return tuple(m.name for m in MECHANISMS if m.name in alvo)


def disable(*names: str) -> Dict[str, Any]:
    """`Params` overrides that switch off the requested mechanisms.

    Does not apply `closure`: switching off `dissolucao_mineral` already
    nullifies `liberacao_de_finos` in practice, and forcing `alpha_diss = 0` on
    top would only hide from the user what they actually asked for. Use
    `closure()` to REPORT the effect.

    Raises if two mechanisms disagree about the same parameter, a situation
    that does not occur in the current catalogue but that a future addition
    could create.
    """
    saida: Dict[str, Any] = {}
    origem: Dict[str, str] = {}
    for nome in names:
        m = get(nome)
        if not m.switchable:
            raise ValueError(
                f"mechanism {m.name!r} is not switchable: {m.note or m.doc}")
        for chave, valor in m.off.items():
            if chave in saida and saida[chave] != valor:
                raise ValueError(
                    f"conflict on {chave!r}: {origem[chave]} asks for "
                    f"{saida[chave]!r}, {m.name} asks for {valor!r}")
            saida[chave] = valor
            origem[chave] = m.name
    return saida


def is_off(m: Mechanism, p: Params) -> bool:
    """Is the mechanism switched off in this `Params`?"""
    if not m.switchable:
        return False
    return all(getattr(p, chave) == valor for chave, valor in m.off.items())


def active(p: Params) -> Tuple[str, ...]:
    """Mechanisms switched on in a given `Params`, in catalogue order."""
    return tuple(m.name for m in MECHANISMS if not is_off(m, p))


def inactive(p: Params) -> Tuple[str, ...]:
    return tuple(m.name for m in MECHANISMS if is_off(m, p))


def silenced_fields(names: Iterable[str]) -> Tuple[str, ...]:
    """Inventories that must vanish when the requested mechanisms are off."""
    campos = set()
    for n in closure(names):
        campos.update(get(n).silences)
    return tuple(sorted(campos))


def only(*keep: str) -> Dict[str, Any]:
    """Overrides that leave ONLY the requested mechanisms switched on.

    Shortcut for isolation cases: `only("evaporacao",
    "precipitacao_de_sal", "encalhe", "dano_por_sal")` gives a case in which
    the only damage comes from salt.
    """
    manter = {get(n).name for n in keep}
    desligar = [m.name for m in MECHANISMS
                if m.switchable and not m.off_by_default
                and m.name not in manter]
    return disable(*desligar)


def catalogue() -> Tuple[Mechanism, ...]:
    """The complete catalogue, for reports."""
    return MECHANISMS
