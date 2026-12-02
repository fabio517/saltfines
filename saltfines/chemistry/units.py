"""Conversion between the mass, molal and volume bases.

The transport model works in VOLUME fractions. Solution chemistry works in
molality, and the brine literature reports MASS fraction. The three coincide
in the dilute limit and differ by more than a factor of two in saturated
brine, which is exactly where our problem takes place.

This module isolates that algebra for two reasons. It stays testable without
PHREEQC, and the volume CONVENTION is declared in a single place.

The volume convention
---------------------
There are two ways to assign a volume to a dissolved solute. The first uses
the crystal volume, M/rho_crystal. The second uses the APPARENT volume, defined
by

    V_ap = (V_solution - V_pure_solvent) / n_solute,

which satisfies  V_solution = V_solvent + n V_ap  by construction. The second
is the only one compatible with a volumetric compositional model, in which the
fluid volume must be the sum of the component volumes. We use that one.

The difference between the two is not a bookkeeping detail: it is precisely
what the model needs to know when crystallizing. One mole of NaCl occupies
about 22 cm3 dissolved and 27 cm3 as halite, so precipitation INCREASES the
solid volume by about 20%. A model that moves volume 1:1 from dissolved to
crystal loses that factor.
"""

import cmath
import math
from dataclasses import dataclass
from typing import Tuple

# ---- molar masses (g/mol) and densities (g/cm3) ---------------------------
M_NACL = 58.4428
M_H2O = 18.0153
M_CO2 = 44.0095
RHO_HALITA = 2.1650             # halite at 25 C, 1 bar

# molar volume of crystalline halite, cm3/mol
V_HALITA = M_NACL / RHO_HALITA

# gas constant in cm3 bar / (mol K)
R_GAS = 83.14462618

# pure CO2: critical constants and acentric factor (Span and Wagner, 1996)
CO2_TC = 304.1282               # K
CO2_PC = 73.773                 # bar
CO2_OMEGA = 0.22394


# ---------------------------------------------------------------------------
# Mass and molality
# ---------------------------------------------------------------------------
def molality_from_mass_fraction(w: float, molar_mass: float = M_NACL) -> float:
    """Molality (mol per kg of WATER) of a solute with mass fraction `w`."""
    if not 0.0 <= w < 1.0:
        raise ValueError(f"mass fraction outside [0, 1): {w}")
    return 1000.0 * w / (molar_mass * (1.0 - w))


def mass_fraction_from_molality(m: float, molar_mass: float = M_NACL) -> float:
    """Inverse of `molality_from_mass_fraction`."""
    if m < 0.0:
        raise ValueError(f"negative molality: {m}")
    return m * molar_mass / (1000.0 + m * molar_mass)


# ---------------------------------------------------------------------------
# Volume
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SoluteVolume:
    """Volume partition of a solute on a basis of 1 kg of water.

    All volumes in cm3, densities in g/cm3.
    """

    molality: float
    molar_mass: float
    solution_density: float
    solvent_volume: float           # cm3 of pure water at the same T and P

    @property
    def solution_mass(self) -> float:
        return 1000.0 + self.molality * self.molar_mass

    @property
    def solution_volume(self) -> float:
        return self.solution_mass / self.solution_density

    @property
    def mass_fraction(self) -> float:
        return self.molality * self.molar_mass / self.solution_mass

    @property
    def apparent_molar_volume(self) -> float:
        """V_ap = (V_solution - V_solvent) / n. Undefined at zero concentration."""
        if self.molality <= 0.0:
            return float("nan")
        return (self.solution_volume - self.solvent_volume) / self.molality

    @property
    def volume_fraction(self) -> float:
        """Fraction of the SOLUTION volume occupied by the solute, in the
        apparent convention. This is the quantity the model calls `omega` and
        `c_s`."""
        return (self.solution_volume - self.solvent_volume) / self.solution_volume


def crystal_volume_ratio(apparent_molar_volume: float,
                         crystal_molar_volume: float = V_HALITA) -> float:
    """How much the solid volume GROWS on crystallization, per unit volume
    the solute occupied in solution.

    It is the factor missing from `Psi = phi (Y - c_s S_l)`, which converts
    dissolved volume into crystal volume at a 1:1 ratio.
    """
    if apparent_molar_volume <= 0.0:
        raise ValueError("non-positive apparent molar volume")
    return crystal_molar_volume / apparent_molar_volume


# ---------------------------------------------------------------------------
# Fugacity of pure CO2
# ---------------------------------------------------------------------------
def peng_robinson_fugacity_coefficient(
        temperature_c: float, pressure_bar: float,
        tc: float = CO2_TC, pc: float = CO2_PC,
        acentric: float = CO2_OMEGA) -> float:
    """Fugacity coefficient of a pure gas from Peng-Robinson (1976).

    Used to convert the reservoir pressure into the FUGACITY that PHREEQC
    expects in `EQUILIBRIUM_PHASES CO2(g)`. At storage conditions CO2 is far
    from an ideal gas (phi of order 0.5 at 50 C and 150 bar), and using the
    partial pressure in place of the fugacity is one of the sources of
    discrepancy between codes that Rosenqvist et al. (2012) identified.
    """
    t = temperature_c + 273.15
    tr = t / tc
    kappa = 0.37464 + 1.54226 * acentric - 0.26992 * acentric ** 2
    alpha = (1.0 + kappa * (1.0 - math.sqrt(tr))) ** 2
    a = 0.45724 * R_GAS ** 2 * tc ** 2 / pc * alpha
    b = 0.07780 * R_GAS * tc / pc

    A = a * pressure_bar / (R_GAS * t) ** 2
    B = b * pressure_bar / (R_GAS * t)

    # Z^3 - (1-B) Z^2 + (A - 3B^2 - 2B) Z - (AB - B^2 - B^3) = 0
    z = _largest_real_root(1.0, -(1.0 - B), A - 3.0 * B ** 2 - 2.0 * B,
                           -(A * B - B ** 2 - B ** 3))
    raiz2 = math.sqrt(2.0)
    ln_phi = (z - 1.0 - math.log(z - B)
              - A / (2.0 * raiz2 * B)
              * math.log((z + (1.0 + raiz2) * B) / (z + (1.0 - raiz2) * B)))
    return math.exp(ln_phi)


def log10_fugacity_co2(temperature_c: float, pressure_bar: float) -> float:
    """log10 of the fugacity of pure CO2, in bar. Direct PHREEQC input."""
    phi = peng_robinson_fugacity_coefficient(temperature_c, pressure_bar)
    return math.log10(phi * pressure_bar)


def _largest_real_root(a3: float, a2: float, a1: float, a0: float) -> float:
    """Largest real root of a cubic, by Cardano.

    The largest root is that of the vapour or supercritical phase, which is the
    one of interest. A generic polynomial solver would bring a numpy dependency
    into this module, which is otherwise pure arithmetic.
    """
    b, c, d = a2 / a3, a1 / a3, a0 / a3
    p = c - b ** 2 / 3.0
    q = 2.0 * b ** 3 / 27.0 - b * c / 3.0 + d
    disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
    if p == 0.0:                          # triple root, or pure cubic
        return math.copysign(abs(q) ** (1.0 / 3.0), -q) - b / 3.0

    # The discriminant is the SUM of two terms that nearly cancel near a double
    # root, so comparing it exactly with zero is wrong: a double zero usually
    # gives disc of order +1e-17 and would fall into the single-root branch,
    # which would return the SIMPLE root instead of the double one (which is
    # the largest). The bad band is not one ULP wide: cancellation spoils disc
    # for root separations of order sqrt(eps). Within the noise we use the
    # trigonometric branch, which correctly handles coincident or nearly
    # coincident roots. There p < 0 necessarily, because with p > 0 both terms
    # are positive and no cancellation is possible.
    ruido = 1.0e-12 * max((q / 2.0) ** 2, abs(p / 3.0) ** 3)
    if disc > ruido:                      # a single real root
        raiz = math.sqrt(disc)
        u = math.copysign(abs(-q / 2.0 + raiz) ** (1.0 / 3.0), -q / 2.0 + raiz)
        v = math.copysign(abs(-q / 2.0 - raiz) ** (1.0 / 3.0), -q / 2.0 - raiz)
        return u + v - b / 3.0
    # Three real roots, possibly coincident. The trigonometric form returns
    # all three; Cardano's would return only one of them, and not necessarily
    # the largest (the double-root case is the counterexample).
    raizes = []
    for k in range(3):
        z = 2.0 * cmath.sqrt(-p / 3.0) * cmath.cos(
            (cmath.acos(3.0 * q / (2.0 * p) * cmath.sqrt(-3.0 / p))
             - 2.0 * math.pi * k) / 3.0)
        raizes.append(z.real - b / 3.0)
    return max(raizes)


# ---------------------------------------------------------------------------
# Gas-brine partitioning
# ---------------------------------------------------------------------------
def mole_to_mass_fraction(y: float, molar_mass: float,
                          other_molar_mass: float) -> float:
    """Mass fraction of a binary mixture from the mole fraction."""
    return y * molar_mass / (y * molar_mass + (1.0 - y) * other_molar_mass)


def basis_ratio(declared: float, mass_basis: float,
                volume_basis: float) -> Tuple[float, float]:
    """Ratios between the declared value and the two possible physical values."""
    def razao(referencia: float) -> float:
        return declared / referencia if referencia > 0.0 else float("inf")
    return razao(mass_basis), razao(volume_basis)
