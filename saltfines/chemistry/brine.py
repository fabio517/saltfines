"""The brine evaporation path, tabulated.

Why a TABLE and not calls to PHREEQC during the simulation
----------------------------------------------------------
There is a property of our problem that makes the table sufficient. There is a
single initial brine, and evaporation is a ONE-parameter path. All of the salt
chemistry, including a multimineral assemblage, collapses into curves of one
variable without loss of information. There is therefore no reason to pay for
a PHREEQC call per cell and per time step, nor to break the monolithic
semismooth Newton and the machine-precision conservation it guarantees.

The caveat is that of section 7.2.8.8 of Nordstrom and Campbell (2014):
fractional crystallization and equilibrium crystallization produce different
sequences, and redissolution does not follow the reverse path when the
crystals separate from the fluid. In our model the crystals travel and are
retained, i.e. there is separation. The table is exact on the precipitation
branch and approximate on the redissolution branch.

The table is written to JSON with its PROVENANCE (database, T, P, fugacity,
PHREEQC version). This allows three things: that the audit and the tests run
without PHREEQC installed, that the thesis numbers are reproducible, and that
a change of database shows up as a versioned change instead of a result that
changed by itself.
"""

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

from .units import (M_NACL, V_HALITA, log10_fugacity_co2,
                    molality_from_mass_fraction)

REFERENCE_DIR = Path(__file__).resolve().parent / "reference"

# PHREEQC returns -999 (or -99.99, depending on the version) when the
# saturation index is undefined. This happens at the first point of the path,
# in pure water, where there is neither Na nor Cl. It is a sentinel, not a
# number: interpolating it linearly would spread meaningless values over the
# whole first interval.
SENTINELA_SI = -99.0


@dataclass(frozen=True)
class Conditions:
    """Reference thermodynamic state of the calibration.

    The base case corresponds to a typical saline storage aquifer. The
    CO2-rich phase is taken as pure CO2 at the pore pressure, so that the
    partial pressure coincides with the total pressure.

    BEWARE of the PHREEQC convention. The target of `EQUILIBRIUM_PHASES
    CO2(g)` is the log10 of the PARTIAL PRESSURE, and PHREEQC itself applies
    Peng-Robinson to obtain the fugacity when the database provides the
    critical constants and the solution declares `pressure`. Passing the
    already corrected fugacity counts the correction twice and underestimates
    the solubility by about 40% at 150 bar. The test case
    `benchmarks.fugacity_convention` exists to catch that error: it checks
    that the target in log10(P) reproduces a `GAS_PHASE` at fixed pressure.
    """

    temperature_c: float = 50.0
    pressure_bar: float = 150.0
    database: str = "pitzer.dat"

    @property
    def log_p_co2(self) -> float:
        """PHREEQC target: log10 of the CO2 partial pressure, in bar."""
        return math.log10(self.pressure_bar)

    @property
    def fugacity_co2(self) -> float:
        """Fugacity of pure CO2 from Peng-Robinson, in bar.

        It does NOT enter the assembly of the input. It serves to report the
        regime being worked in and to check PHREEQC's internal correction.
        """
        return 10.0 ** log10_fugacity_co2(self.temperature_c, self.pressure_bar)

    def label(self) -> str:
        return (f"{self.temperature_c:g}C_{self.pressure_bar:g}bar_"
                f"{Path(self.database).stem}")


@dataclass(frozen=True)
class BrinePoint:
    """One point of the evaporation path, on a basis of 1 kg of water.

    `volume_fraction` is the fraction of the BRINE volume occupied by the salt
    in the apparent-volume convention (see `units`), which is the quantity the
    model calls `omega`. `mass_fraction` is the quantity the literature
    reports.
    """

    molality: float                 # mol NaCl / kg of water
    mass_fraction: float
    volume_fraction: float
    density: float                  # g/cm3
    apparent_molar_volume: float    # cm3/mol
    water_activity: float
    si_halite: float
    co2_molality: float             # mol CO2 / kg of water, at equilibrium
    co2_volume_fraction: float      # of the brine volume
    ph: float

    @property
    def crystal_volume_ratio(self) -> float:
        """V_halite / V_apparent: the solid volume gain on crystallization.

        It varies along the path, because the apparent molar volume varies
        (21.1 cm3/mol at the aquifer salinity, 22.4 at saturation). Using the
        value of one point to convert that of another introduces a few percent
        of error.
        """
        return V_HALITA / self.apparent_molar_volume

    @property
    def crystal_fraction(self) -> float:
        """Volume the salt would occupy AS CRYSTAL, per brine volume.

        It is the right quantity to size the deposit: what closes the pore is
        solid halite, not the volume the salt occupied when dissolved. It
        equals `volume_fraction` times `crystal_volume_ratio` OF THE SAME
        POINT, and is exposed separately precisely so that this combination
        need not be redone (and gotten wrong) by the caller.
        """
        return self.volume_fraction * self.crystal_volume_ratio

    @property
    def si_defined(self) -> bool:
        """Is the saturation index of this point a number, not a sentinel?"""
        return self.si_halite > SENTINELA_SI


def _interp(x: float, x0: float, x1: float, y0: float, y1: float) -> float:
    if x1 == x0:
        return y0
    t = (x - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)


def _si_halite(m: float, a: BrinePoint, b: BrinePoint) -> float:
    """Saturation index interpolated in log10(m), not in m.

    Two reasons. The first is physical: for a 1:1 salt,
    SI = log10(a_Na a_Cl / K) ~ 2 log10(m) + 2 log10(gamma) - log10(K), i.e.
    it is log(m) that enters almost linearly, not m. The second is that the
    first point of the path is pure water, where PHREEQC returns the
    "undefined SI" sentinel; interpolating it linearly produced numbers such
    as -51.9 at m = 0.05, where the physical value is close to -4.5.

    In pure water the honest value is minus infinity, which is the limit of
    2 log10(m) as m -> 0.
    """
    if m <= 0.0:
        return float("-inf")
    if not a.si_defined:
        # below the first point with a defined SI: slope of the dilute limit
        if not b.si_defined:
            return float("-inf")
        return b.si_halite + 2.0 * (math.log10(m) - math.log10(b.molality))
    if not b.si_defined or b.molality <= 0.0:
        return a.si_halite
    return _interp(math.log10(m), math.log10(a.molality),
                   math.log10(b.molality), a.si_halite, b.si_halite)


@dataclass(frozen=True)
class BrinePath:
    """Evaporation path sampled at increasing molality."""

    conditions: Conditions
    solvent_density: float          # g/cm3 of pure water at T and P
    solvent_volume: float           # cm3 per kg of water
    points: Tuple[BrinePoint, ...]
    saturation: BrinePoint          # point with SI(halite) = 0
    provenance: Mapping[str, Any] = field(default_factory=dict)

    # ---------------------------------------------------------------- lookup
    def at_molality(self, m: float) -> BrinePoint:
        """Linear interpolation between neighbouring points.

        The path is monotonic and finely sampled, so the linear interpolation
        stays far below the uncertainty of the activity model itself.
        """
        pts = self.points
        if m <= pts[0].molality:
            return pts[0]
        if m >= pts[-1].molality:
            return pts[-1]
        i = max(j for j, p in enumerate(pts) if p.molality <= m)
        a, b = pts[i], pts[min(i + 1, len(pts) - 1)]
        campos = {}
        for nome in BrinePoint.__dataclass_fields__:
            campos[nome] = _interp(m, a.molality, b.molality,
                                   getattr(a, nome), getattr(b, nome))
        campos["si_halite"] = _si_halite(m, a, b)
        return BrinePoint(**campos)

    def at_mass_fraction(self, w: float) -> BrinePoint:
        return self.at_molality(molality_from_mass_fraction(w, M_NACL))

    def at_volume_fraction(self, v: float) -> BrinePoint:
        """Inverts the volume fraction by bisection.

        Returns the saturation point when `v` exceeds what the brine can hold;
        the caller should check `si_halite` to know whether the request was
        saturated.
        """
        if v <= 0.0:
            return self.points[0]
        if v >= self.points[-1].volume_fraction:
            return self.points[-1]
        lo, hi = 0.0, self.points[-1].molality
        for _ in range(80):
            meio = 0.5 * (lo + hi)
            if self.at_molality(meio).volume_fraction < v:
                lo = meio
            else:
                hi = meio
        return self.at_molality(0.5 * (lo + hi))

    def co2_salting_out(self) -> float:
        """Ratio between the CO2 solubility at saturation and in pure water."""
        doce = self.points[0].co2_molality
        return self.saturation.co2_molality / doce if doce > 0.0 else float("nan")

    # -------------------------------------------------------- serialization
    def to_dict(self) -> Dict[str, Any]:
        return {
            "provenance": dict(self.provenance),
            "conditions": asdict(self.conditions),
            "solvent": {"density": self.solvent_density,
                        "volume_cm3_per_kgw": self.solvent_volume},
            "saturation": asdict(self.saturation),
            "points": [asdict(p) for p in self.points],
        }

    def to_json(self, path) -> None:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, indent=1, sort_keys=True)

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "BrinePath":
        return cls(
            conditions=Conditions(**data["conditions"]),
            solvent_density=data["solvent"]["density"],
            solvent_volume=data["solvent"]["volume_cm3_per_kgw"],
            points=tuple(BrinePoint(**p) for p in data["points"]),
            saturation=BrinePoint(**data["saturation"]),
            provenance=data.get("provenance", {}),
        )

    @classmethod
    def from_json(cls, path) -> "BrinePath":
        with open(path, encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))

    # --------------------------------------------------------- default table
    @classmethod
    def reference_path(cls, conditions: Optional[Conditions] = None) -> Path:
        c = conditions or Conditions()
        return REFERENCE_DIR / f"brine_{c.label()}.json"

    @classmethod
    def load(cls, conditions: Optional[Conditions] = None) -> "BrinePath":
        """Reads the versioned table from disk.

        Raises `FileNotFoundError` with the regeneration instruction, because
        the alternative (calling PHREEQC silently) would hide the fact that a
        thesis number started coming from a different place.
        """
        c = conditions or Conditions()
        arq = cls.reference_path(c)
        if not arq.exists():
            raise FileNotFoundError(
                f"reference table missing: {arq.name}\n"
                f"generate it with: python -m saltfines chemistry --refresh "
                f"--temperature {c.temperature_c:g} "
                f"--pressure {c.pressure_bar:g} --database {c.database}\n"
                "(requires phreeqpython; see chemistry/README.md)")
        return cls.from_json(arq)


def default_molality_grid(m_max: float = 7.0, step: float = 0.1) -> Tuple[float, ...]:
    """Sampling grid of the path, from fresh water to above saturation."""
    n = int(round(m_max / step))
    return tuple(round(i * step, 6) for i in range(n + 1))


def summarise(path: BrinePath, mass_fractions: Sequence[float]) -> Tuple[BrinePoint, ...]:
    """Points of the path at the requested MASS fractions, for tables."""
    return tuple(path.at_mass_fraction(w) for w in mass_fractions)
