"""Test cases of the chemical calibration.

Nordstrom and Campbell (2014), section 7.2.8.9, argue that test cases should
be standard practice when using geochemical codes, and list the three things
that usually explain the discrepancies between them: the database, the form
of the activity coefficients and the assumptions about the phases. The cases
below measure exactly those three.

As in `verification.py`, each function returns DATA. The pass criterion lives
in the returned structure itself, so that the command-line report, the
`pytest` assertion and the thesis table use the same number.
"""

import math
from dataclasses import dataclass
from typing import Optional, Sequence, Tuple

from .brine import Conditions
from .units import peng_robinson_fugacity_coefficient

# NaCl molalities spanning the path: fresh, aquifer, saturated.
CAMINHO = (0.0, 2.5568, 6.3179)

# CO2 solubility in pure water at 50 C and 150 bar. A sanity band, wide on
# purpose, from the compilation by Duan and Sun (2003). It serves to catch a
# convention error (ideal gas, or fugacity counted twice), not to assess the
# database.
CO2_AGUA_PURA_50C_150BAR = (1.15, 1.35)

# Halite solubility in pure water at 25 C and 1 bar, experimental.
HALITA_25C = 6.15


@dataclass(frozen=True)
class FugacityConvention:
    """Does EQUILIBRIUM_PHASES with log10(P) reproduce a GAS_PHASE at fixed pressure?

    PHREEQC 3 applies Peng-Robinson internally. Supplying the already
    corrected fugacity counts the correction twice and underestimates the
    solubility by about 40% at 150 bar. This case exists because that was the
    error made in the first version of `phreeqc.py`.
    """

    conditions: Conditions
    molalities: Tuple[float, ...]
    equilibrium_phases: Tuple[float, ...]
    gas_phase: Tuple[float, ...]
    fugacity_coefficient: float

    @property
    def max_relative_difference(self) -> float:
        return max(abs(a - b) / b for a, b in
                   zip(self.equilibrium_phases, self.gas_phase) if b > 0.0)

    @property
    def ideal_gas_error(self) -> float:
        """Error that would be made by treating CO2 as an ideal gas."""
        return 1.0 / self.fugacity_coefficient - 1.0

    @property
    def passed(self) -> bool:
        return self.max_relative_difference < 1.0e-4


def fugacity_convention(conditions: Optional[Conditions] = None,
                        molalities: Sequence[float] = CAMINHO
                        ) -> FugacityConvention:
    from . import phreeqc

    c = conditions or Conditions()
    return FugacityConvention(
        conditions=c, molalities=tuple(molalities),
        equilibrium_phases=phreeqc.co2_solubility(c, molalities, False),
        gas_phase=phreeqc.co2_solubility(c, molalities, True),
        fugacity_coefficient=peng_robinson_fugacity_coefficient(
            c.temperature_c, c.pressure_bar),
    )


@dataclass(frozen=True)
class DatabaseComparison:
    """The divergence between extended Debye-Huckel and Pitzer, measured.

    Reproduces, at our own conditions, the result that Allen et al. (2005)
    obtained at 308 K and 30 MPa and that section 7.2.8.9 cites: different
    codes or databases give considerably different CO2 solubilities.

    The important reading is that the divergence GROWS with ionic strength.
    The two databases agree in fresh water, where the choice does not matter,
    and diverge in saturated brine, which is where our problem takes place.
    """

    conditions: Conditions
    molalities: Tuple[float, ...]
    pitzer_co2: Tuple[float, ...]
    davies_co2: Tuple[float, ...]
    pitzer_ph: Tuple[float, ...]
    davies_ph: Tuple[float, ...]

    def relative_difference(self) -> Tuple[float, ...]:
        return tuple(abs(a - b) / a for a, b in
                     zip(self.pitzer_co2, self.davies_co2))

    def ph_difference(self) -> Tuple[float, ...]:
        return tuple(abs(a - b) for a, b in zip(self.pitzer_ph, self.davies_ph))

    @property
    def agrees_in_fresh_water(self) -> bool:
        return self.relative_difference()[0] < 0.02

    @property
    def diverges_in_brine(self) -> bool:
        return self.relative_difference()[-1] > 0.20


def database_comparison(conditions: Optional[Conditions] = None,
                        molalities: Sequence[float] = CAMINHO
                        ) -> DatabaseComparison:
    from . import phreeqc

    c = conditions or Conditions()
    grade = tuple(molalities)
    pitzer = phreeqc._run(c.__class__(c.temperature_c, c.pressure_bar,
                                      "pitzer.dat"), grade)
    davies = phreeqc._run(c.__class__(c.temperature_c, c.pressure_bar,
                                      "phreeqc.dat"), grade)
    return DatabaseComparison(
        conditions=c, molalities=grade,
        pitzer_co2=tuple(r["co2"]["c_tot"] for r in pitzer),
        davies_co2=tuple(r["co2"]["c_tot"] for r in davies),
        pitzer_ph=tuple(r["co2"]["ph"] for r in pitzer),
        davies_ph=tuple(r["co2"]["ph"] for r in davies),
    )


@dataclass(frozen=True)
class SolubilityCheck:
    """A computed value against a reference band."""

    name: str
    computed: float
    reference: float
    band: Tuple[float, float]
    source: str

    @property
    def relative_error(self) -> float:
        return (self.computed - self.reference) / self.reference

    @property
    def passed(self) -> bool:
        return self.band[0] <= self.computed <= self.band[1]


def co2_solubility_check(conditions: Optional[Conditions] = None
                         ) -> SolubilityCheck:
    """CO2 solubility in pure water against the experimental band."""
    from . import phreeqc

    c = conditions or Conditions()
    (valor,) = phreeqc.co2_solubility(c, (0.0,))
    referencia = 0.5 * sum(CO2_AGUA_PURA_50C_150BAR)
    return SolubilityCheck(
        name="CO2 in pure water, 50 C and 150 bar",
        computed=valor, reference=referencia,
        band=CO2_AGUA_PURA_50C_150BAR,
        source="band compiled by Duan and Sun (2003)")


def halite_solubility_check(database: str = "pitzer.dat") -> SolubilityCheck:
    """Halite solubility at 25 C and 1 bar against the experimental value.

    It is the number that supports `c_s`, and the mineral that Figure 4 of
    Nordstrom and Campbell classifies as reactive and of simple
    stoichiometry, i.e. one for which equilibrium is expected.
    """
    from . import phreeqc

    c = Conditions(temperature_c=25.0, pressure_bar=1.0, database=database)
    ponto = phreeqc._saturation_point(
        c, phreeqc.build_path(c, molalities=tuple(
            round(0.5 * i, 3) for i in range(15))).points)
    return SolubilityCheck(
        name=f"halite at 25 C ({database})",
        computed=ponto.molality, reference=HALITA_25C,
        band=(HALITA_25C * 0.98, HALITA_25C * 1.02),
        source="experimental NaCl solubility, 26.45% by mass")


@dataclass(frozen=True)
class PengRobinsonCheck:
    """Our Peng-Robinson implementation against PHREEQC's internal one.

    The comparison is indirect: if the two coincided exactly, the ratio
    between the solubility obtained with a log10(P) target and that obtained
    with a log10(f) target would be the ratio of the fugacities themselves.
    What is checked here is the order of magnitude of the coefficient, enough
    to catch a swapped critical constant or a wrong root of the cubic.
    """

    temperature_c: float
    pressure_bar: float
    phi: float
    expected_band: Tuple[float, float]

    @property
    def passed(self) -> bool:
        return self.expected_band[0] <= self.phi <= self.expected_band[1]


def peng_robinson_check() -> Tuple[PengRobinsonCheck, ...]:
    """Fugacity coefficient of pure CO2 at known points.

    The bands come from the equation of state of Span and Wagner (1996), which
    is the reference for CO2. Peng-Robinson misses the density by a few
    percent but gets the fugacity coefficient within these bands.
    """
    pontos = ((25.0, 60.0, (0.60, 0.80)),
              (35.0, 100.0, (0.45, 0.65)),
              (50.0, 150.0, (0.40, 0.58)),
              (100.0, 300.0, (0.45, 0.62)))
    return tuple(
        PengRobinsonCheck(
            temperature_c=t, pressure_bar=p,
            phi=peng_robinson_fugacity_coefficient(t, p), expected_band=faixa)
        for t, p, faixa in pontos)


def salting_out_setschenow(comparison: DatabaseComparison) -> Tuple[float, ...]:
    """Implied Setschenow constant, log10(m_0/m) / I.

    It should be around 0.1 per molal for the CO2-NaCl pair. A value outside
    that order would indicate that salting-out is not being captured.
    """
    doce = comparison.pitzer_co2[0]
    return tuple(math.log10(doce / m) / i if i > 0.0 and m > 0.0 else float("nan")
                 for i, m in zip(comparison.molalities, comparison.pitzer_co2))
