"""Unit audit of the equilibrium constants.

Which case is audited
---------------------
The audited constants are those of the LEGACY case (`Params.legado()`), the
package's default case until 16/10/2026 and the basis of the published
results. Since then the default case is thermodynamically consistent: the five
constants come from PHREEQC in the volume bases the equations use (docstring
of `Params`). This audit remains the record of why the legacy case was not,
and it is what the `calibrado` case in `cases.py` corrects. Note that it
converts `c_s` in the brine WITHOUT CO2 (0.1487), whereas the default case
uses the CO2-saturated brine (0.1441), because the model dilutes `omega` by
the dissolved CO2.

What is at stake
----------------
The `Params` docstring stated that "all fractions are VOLUMETRIC (including
`omega` and `c_s`)". The model source says the opposite, in so many words:

    main.tex:229  "salt is soluble in brine up to the mass fraction $c_s$"
    main.tex:239  "$\\omega$ is the salt mass fraction in brine"
    main.tex:457  "$c_s = 0.26$ ($\\sim$ NaCl, 26 wt%)"
    3_phase_salt_and_fines_v2.py:50  "(~NaCl 26 wt%)"

That is, the legacy VALUES are right as mass fractions, and what was wrong was
the docstring of the refactored package. That does not settle the matter,
because the equations need VOLUMES in three places:

    phi = phi0 + D - Sa - Sf        porosity: Sa and Sf must be volume/volume
    q   = 1 - A - P                 pore fraction occupied by fluid
    water = phi (S_g w_g + S_l (1-chi) - Y)  brine volume balance

A model that declares mass fractions and uses them where volumes are required
is dimensionally inconsistent, and that is what this audit measures.

The internal inconsistency of Y itself
--------------------------------------
There is a second layer, and it explains why no single constant solves the
problem. The field `Y` is used in TWO incompatible senses:

* in the water balance, `Y` is subtracted from the brine volume, i.e. it is
  the volume the salt occupies DISSOLVED (apparent molar volume, 21.1 cm3/mol
  at the aquifer salinity);
* in `Psi = phi (Y - c_s S_l)`, `Y` becomes `A` at a 1:1 ratio, and `A`
  displaces fluid in `q = 1 - A - P`, i.e. it is CRYSTAL volume
  (26.99 cm3/mol).

The two differ by 1.28 at the aquifer salinity. Since the model conserves salt
VOLUME (the sum of the sources of Y, A and Sa in `equations.py` is identically
zero), there is no way to honour both readings at the same time: one would
have to conserve MOLES, with two distinct volume conversions.

The audit reports both conventions and adopts the CRYSTAL one in the
corrections, because the solid deposit is what closes the pore and feeds the
damage, while the error this introduces in the water balance is of order 1% of
the pore volume.

The limits of what this means
-----------------------------
`beta_a` and `beta_f` are declared provisional in `parameters.py` ("provisional
values, pending core-flood") and in Table 1 of the paper ("mock").
Since damage enters through `R = 1 + beta_a Sa + beta_f Sf`, a factor of two
in `Sa` is absorbed by `beta_a / 2`: only the PRODUCT is meaningful while
neither of the two is calibrated. The channel without a free parameter is the
porosity, `phi = phi0 + D - Sa - Sf`, and that one does change. The
correction therefore fixes the volume bookkeeping and the basis for a future
calibration of `beta_a`, and should not be read as "the predicted damage was
inflated by two".

What is NOT evidence
--------------------
`omega_0` describes the aquifer: it is an INPUT, not a measurable constant.
PHREEQC has nothing to say about which salinity the aquifer has. Any
comparison of the type "the declared value matches the physical value" for
`omega_0` would be circular, because the physical value can only be obtained
by assuming a basis for the declared one. That is why the field is marked as
`derivada`: what comes out of it is a CONVERSION under the basis that `c_s`
establishes, not a verdict.
"""

from dataclasses import dataclass
from typing import Any, Dict, Optional, Tuple

from ..parameters import Params
from .brine import BrinePath, BrinePoint, Conditions
from .units import M_CO2, M_H2O, mole_to_mass_fraction

# Relative tolerance to declare that a value reproduces a basis.
TOL_BASE = 0.10

# Water content of the CO2-rich phase. PHREEQC does not model the non-aqueous
# phase; it comes from Spycher and Pruess (2005) at 50 C and 150 bar over
# concentrated brine.
Y_H2O_NA_FASE_CO2 = 0.0048          # MOLE fraction

NAN = float("nan")


@dataclass(frozen=True)
class Finding:
    """One audited constant.

    evidence   "independente"  the physical value does not depend on the
                               declared one, so the comparison is a verdict
               "derivada"      the physical value was only obtained by assuming
                               a basis for the declared one: the comparison
                               would be circular and what comes out is a
                               conversion
               "externa"       physical value from outside PHREEQC
    target     which basis the model actually requires in this field
    """

    name: str
    doc: str
    declared: float
    mass_basis: float
    volume_basis: float             # apparent-volume convention
    crystal_basis: float            # crystal-volume convention
    evidence: str
    source: str
    target: str = "volume"          # "volume", "crystal" or "nenhum"
    note: str = ""

    def _razao(self, referencia: float) -> float:
        if referencia != referencia or referencia <= 0.0:
            return NAN
        return self.declared / referencia

    @property
    def ratio_mass(self) -> float:
        return self._razao(self.mass_basis)

    @property
    def ratio_volume(self) -> float:
        return self._razao(self.volume_basis)

    @property
    def ratio_target(self) -> float:
        """Ratio against the basis the model requires in this field."""
        return self._razao(self.corrected)

    @property
    def inferred_basis(self) -> str:
        """Which basis the declared value reproduces.

        Returns "indeterminada" when the evidence is derived, because there
        the comparison carries no information.
        """
        if self.evidence == "derivada":
            return "indeterminada"

        def bate(r: float) -> bool:
            return r == r and abs(r - 1.0) <= TOL_BASE

        m, v = bate(self.ratio_mass), bate(self.ratio_volume)
        if m and not v:
            return "massica"
        if v and not m:
            return "volumetrica"
        if m and v:
            return "ambas"
        return "nenhuma"

    @property
    def corrected(self) -> float:
        """Value under the basis the model requires in this field."""
        if self.target == "crystal":
            return self.crystal_basis
        if self.target == "volume":
            return self.volume_basis
        return NAN

    @property
    def consistent(self) -> bool:
        """Is the declared value already in the basis the model requires?"""
        r = self.ratio_target
        return r == r and abs(r - 1.0) <= TOL_BASE


@dataclass(frozen=True)
class UnitAudit:
    """Result of the audit. Data, never text."""

    conditions: Conditions
    findings: Tuple[Finding, ...]
    initial_point: BrinePoint
    saturation_point: BrinePoint
    crystal_volume_ratio: float          # at the INITIAL point, which is where it is used
    salt_inventory_factor: float
    co2_salting_out: float

    def by_name(self, nome: str) -> Finding:
        for f in self.findings:
            if f.name == nome:
                return f
        raise KeyError(nome)

    @property
    def inconsistent(self) -> Tuple[Finding, ...]:
        return tuple(f for f in self.findings
                     if f.target != "nenhum" and not f.consistent)

    @property
    def documented_basis(self) -> str:
        """The basis the model SOURCE declares, independent of measurement.

        It comes from the CILAMCE paper (main.tex:229, 239, 457) and from the
        v2 code, not from numerical inference. It is the strongest evidence
        there is about the original intent, and it does not depend on any
        table.
        """
        return "massica"

    def corrections(self) -> Dict[str, float]:
        """Constants under the basis the model requires, only the measured ones."""
        return {f.name: f.corrected for f in self.findings
                if f.source == "phreeqc" and f.corrected == f.corrected}

    def corrected_params(self, p: Optional[Params] = None) -> Params:
        """`Params` with the converted constants, by default on the legacy case.

        Corrects only what the audit measures (`omega_0`, `c_s`, `c_g`); `c_w`
        and `c_e` stay those of `p`. The package's default case does not come
        from here: it uses the constants of validation test V01, with `c_s` in
        the CO2-saturated brine (see the `Params` docstring).
        """
        return (p or Params.legado()).replace(**self.corrections())

    def to_dict(self) -> Dict[str, Any]:
        return {
            "conditions": {
                "temperature_c": self.conditions.temperature_c,
                "pressure_bar": self.conditions.pressure_bar,
                "database": self.conditions.database,
                "log10_p_co2_bar": self.conditions.log_p_co2,
                "fugacidade_co2_bar": self.conditions.fugacity_co2,
            },
            "documented_basis": self.documented_basis,
            "findings": [
                {"name": f.name, "doc": f.doc, "declared": f.declared,
                 "mass_basis": f.mass_basis, "volume_basis": f.volume_basis,
                 "crystal_basis": f.crystal_basis, "target": f.target,
                 "corrected": f.corrected, "ratio_target": f.ratio_target,
                 "inferred_basis": f.inferred_basis, "evidence": f.evidence,
                 "source": f.source, "note": f.note}
                for f in self.findings],
            "derived": {
                "crystal_volume_ratio_inicial": self.crystal_volume_ratio,
                "salt_inventory_factor": self.salt_inventory_factor,
                "co2_salting_out": self.co2_salting_out,
                "water_activity_initial": self.initial_point.water_activity,
                "water_activity_saturation": self.saturation_point.water_activity,
                "ph_saturation": self.saturation_point.ph,
            },
            "corrections": self.corrections(),
        }


# ---------------------------------------------------------------------------
def unit_audit(p: Optional[Params] = None,
               brine: Optional[BrinePath] = None,
               assumed_mass_fraction: Optional[float] = None) -> UnitAudit:
    """Audits the equilibrium constants of `p` against the table `brine`.

    `p` is, by default, the legacy case (`Params.legado()`), whose constants
    came from the source on a mass basis. Auditing the default case requires
    passing `assumed_mass_fraction=0.13`, because its `omega_0` is already
    crystal volume and cannot be read as a mass fraction.

    `assumed_mass_fraction` is the mass salinity assumed for the aquifer. The
    default is to read `omega_0` itself as a mass fraction, which is the basis
    the model source declares. Note that this makes the comparison of
    `omega_0` CIRCULAR by construction, and the field is marked as `derivada`
    precisely for that reason: what comes out of it is a conversion, not a
    verdict.
    """
    p = p or Params.legado()
    tab = brine or BrinePath.load()

    w0 = assumed_mass_fraction if assumed_mass_fraction is not None else p.omega_0
    inicial = tab.at_mass_fraction(w0)
    sat = tab.saturation

    if inicial.molality > sat.molality:
        raise ValueError(
            f"initial brine above saturation: mass fraction {w0:g} gives "
            f"m = {inicial.molality:.3f} mol/kgw, against {sat.molality:.3f} at "
            f"halite saturation at {tab.conditions.temperature_c:g} C. "
            "Pass `assumed_mass_fraction` with the intended salinity.")

    w_h2o_gas = mole_to_mass_fraction(Y_H2O_NA_FASE_CO2, M_H2O, M_CO2)
    co2_massica = (inicial.co2_molality * M_CO2
                   / (1000.0 + inicial.co2_molality * M_CO2))

    achados = (
        Finding(
            name="c_s",
            doc="salt solubility (equilibrium omega)",
            declared=p.c_s,
            mass_basis=sat.mass_fraction,
            volume_basis=sat.volume_fraction,
            crystal_basis=sat.crystal_fraction,
            evidence="independente",
            source="phreeqc",
            target="crystal",
            note=f"SI(halite) = 0 at m = {sat.molality:.3f} mol/kgw, "
                 f"rho = {sat.density:.4f} g/cm3, "
                 f"V_ap = {sat.apparent_molar_volume:.2f} cm3/mol. The paper "
                 f"states this value as 26 wt% (main.tex:457), and the computed "
                 f"one is {100 * sat.mass_fraction:.2f} wt%.",
        ),
        Finding(
            name="omega_0",
            doc="initial aquifer salinity",
            declared=p.omega_0,
            mass_basis=NAN,           # there is no independent reference
            volume_basis=inicial.volume_fraction,
            crystal_basis=inicial.crystal_fraction,
            evidence="derivada",
            source="phreeqc",
            target="crystal",
            note=f"problem input, not a measurable constant: PHREEQC "
                 f"does not say which salinity the aquifer has. Read as "
                 f"{100 * w0:.2f} wt%, it gives m = {inicial.molality:.3f} "
                 f"mol/kgw and a_w = {inicial.water_activity:.4f}.",
        ),
        Finding(
            name="c_g",
            doc="CO2 dissolved in gas-saturated brine",
            declared=p.c_g,
            mass_basis=co2_massica,
            volume_basis=inicial.co2_volume_fraction,
            crystal_basis=NAN,        # dissolved CO2 does not crystallize
            evidence="independente",
            source="phreeqc",
            target="volume",
            note=f"at the initial salinity; drops to "
                 f"{sat.co2_volume_fraction:.5f} at halite saturation "
                 f"(salting-out of {tab.co2_salting_out():.2f}). It reproduces "
                 f"no basis at all: it is a lumped value, chosen to give a "
                 f"wide two-phase window.",
        ),
        Finding(
            name="c_w",
            doc="water in the CO2-rich phase",
            declared=p.c_w,
            mass_basis=w_h2o_gas,
            volume_basis=NAN,
            crystal_basis=NAN,
            evidence="externa",
            source="literatura",
            target="nenhum",
            note="PHREEQC does not model the non-aqueous phase; mole fraction "
                 f"{Y_H2O_NA_FASE_CO2:g} from Spycher and Pruess (2005). For a "
                 "dilute component the two bases differ by less than 30%, "
                 "so the discrepancy does not depend on the basis. Like c_g, "
                 "it is a lumped value and not a measurement.",
        ),
    )

    # Factor on the deposited HALITE VOLUME. Uses the apparent molar volume of
    # the initial point ITSELF (21.1 cm3/mol); using the saturation one (22.4)
    # would give 2.12 instead of 2.00, a 6% difference.
    fator = (p.omega_0 / inicial.crystal_fraction
             if inicial.crystal_fraction > 0.0 else NAN)

    return UnitAudit(
        conditions=tab.conditions,
        findings=achados,
        initial_point=inicial,
        saturation_point=sat,
        crystal_volume_ratio=inicial.crystal_volume_ratio,
        salt_inventory_factor=fator,
        co2_salting_out=tab.co2_salting_out(),
    )


def write_calibration(audit: UnitAudit, path) -> str:
    """Writes the calibration JSON that `Params.from_json` already knows how to read."""
    import json
    from pathlib import Path as _Path

    dados: Dict[str, Any] = dict(audit.corrections())
    dados["_proveniencia"] = audit.to_dict()["conditions"]
    dados["_convencao"] = ("volume de cristal para omega_0 e c_s; ver "
                           "chemistry/README.md")
    dados["_gerado_por"] = "python -m saltfines chemistry --calibration ARQ"
    _Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(dados, fh, indent=2, sort_keys=True)
    return str(path)
