"""Local state: gas-brine flash, mobilities and carriers.

This module converts the CONSERVED variables into everything the closures and
the residual need to know about a point of the domain. There is no
`conditional` here: the three regimes (brine, two-phase, dry-out) come out of
min/max.

    z     = C/q                                CO2 fraction in the fluid
    s_hat = clip((z - c_g)/a, 0, 1)            normalized gas saturation
    chi   = min(z, c_g)                        CO2 dissolved in the brine
    w_g   = min(c_w, 1 - z)                    water in the gas

The identity  S_g (1 - w_g) + S_l chi == C  holds in all three regimes
(checked in `verification.flash_identity_error`), which is what makes it
possible to eliminate the four nested branches that the flash with
instantaneous salt required.
"""

from dataclasses import dataclass
from typing import Any, Mapping

import firedrake as fd

from . import relperm as relperm_mod
from .parameters import Params
from .uflutils import clip, power


@dataclass(frozen=True)
class Constants:
    """UFL constants of the case, built only once per model.

    They are `fd.Constant` objects rather than numbers so that they can be
    reassigned without recompiling the form, and they live in a dataclass
    rather than a dictionary so that a wrong name fails immediately, and not
    with a `KeyError` in the middle of assembly.
    """

    one: Any
    tiny: Any
    phi0: Any
    phi_min: Any
    phi_max: Any
    q_floor: Any
    s_min: Any
    c_g: Any
    c_w: Any
    c_s: Any
    c_e: Any
    a_flash: Any          # 1 - c_w - c_g: width of the two-phase window
    mu_g: Any
    mu_l: Any
    beta_a: Any
    beta_f: Any
    chi_salt: Any         # crystal drag by the gas
    chi_fines: Any        # fines drag by the gas
    sigma_ai: Any
    split: float          # chi_d, plain exponent (not a Constant)
    relperm: Any

    @classmethod
    def from_params(cls, p: Params) -> "Constants":
        c = fd.Constant
        return cls(
            one=c(1.0), tiny=c(p.tiny),
            phi0=c(p.porosidade), phi_min=c(p.phi_min), phi_max=c(p.phi_max),
            q_floor=c(p.q_floor), s_min=c(p.s_min),
            c_g=c(p.c_g), c_w=c(p.c_w), c_s=c(p.c_s), c_e=c(p.c_e),
            a_flash=c(1.0 - p.c_w - p.c_g),
            mu_g=c(p.visc_gas), mu_l=c(p.visc_water),
            beta_a=c(p.beta_a), beta_f=c(p.beta_f),
            chi_salt=c(p.chi_gas_salt), chi_fines=c(p.chi_gas_fines),
            sigma_ai=c(p.sigma_ai),
            split=float(p.gas_damage_split),
            relperm=relperm_mod.from_params(p),
        )


@dataclass(frozen=True)
class State:
    """Algebraic state at a point (all fields are UFL expressions)."""

    phi: Any        # porosity open to the fluid, per bulk volume
    q: Any          # pore fraction occupied by gas + brine
    z: Any          # CO2 fraction in the fluid
    s_hat: Any      # gas saturation normalized by q
    S_g: Any
    S_l: Any
    chi: Any        # CO2 dissolved in the brine
    w_g: Any        # water in the gas
    krg: Any
    krw: Any
    f: Any          # gas fractional flow
    lam_t: Any      # total mobility
    R_dmg: Any      # 1 + beta_a sigma_s + beta_f sigma_f
    psi_l: Any      # solute carrier: (1 - f)/S_l
    psi_g: Any      # gas carrier: f/S_g
    psi_salt: Any   # crystal carrier
    psi_fines: Any  # fines carrier
    F_C: Any        # fractional flux of the CO2 component
    omega: Any      # brine salinity (diagnostic)


def phase_state(fields: Mapping[str, Any], k: Constants) -> State:
    """Local state from the conserved variables.

    `fields` maps name -> UFL expression, either the cell value or the value
    already restricted to the upstream side of a facet. Accepting a mapping
    instead of a positional tuple avoids coupling to the order of the fields
    in the mixed space.
    """
    C, Y, A, P = fields["C"], fields["Y"], fields["A"], fields["P"]
    sigma_s, sigma_f, delta = fields["Sa"], fields["Sf"], fields["D"]
    one = k.one

    # --- volume partition ---------------------------------------------------
    phi = fd.max_value(k.phi0 + delta - sigma_s - sigma_f, k.phi_min)
    q = fd.max_value(one - A - P, k.q_floor)
    z = clip(C / q)

    # --- gas-brine flash, branch-free ---------------------------------------
    s_hat = clip((z - k.c_g) / k.a_flash)
    S_g, S_l = s_hat * q, (one - s_hat) * q
    chi = fd.min_value(z, k.c_g)
    w_g = fd.min_value(k.c_w, one - z)

    # --- mobilities ---------------------------------------------------------
    krg, krw = k.relperm(s_hat, one - s_hat)
    R_dmg = one + k.beta_a * sigma_s + k.beta_f * sigma_f
    krg_eff = krg / power(R_dmg, k.split)      # gas-selective part
    lam_g, lam_l = krg_eff / k.mu_g, krw / k.mu_l
    lam_t = fd.max_value(lam_g + lam_l, k.tiny)
    f = lam_g / lam_t

    # --- carriers (interstitial velocity divided by u) ----------------------
    # In the dry zone krw = 0, so psi_l -> 0 and everything that travels only
    # in the water stops together with it. The fines keep moving because the
    # gas drags them.
    psi_l = (one - f) / fd.max_value(S_l, k.s_min)
    psi_g = f / fd.max_value(S_g, k.s_min)

    return State(
        phi=phi, q=q, z=z, s_hat=s_hat, S_g=S_g, S_l=S_l, chi=chi, w_g=w_g,
        krg=krg, krw=krw, f=f, lam_t=lam_t, R_dmg=R_dmg,
        psi_l=psi_l, psi_g=psi_g,
        # CONVEX partition, not a sum. chi is the fraction of the suspended
        # inventory that travels in the gas, and (1 - chi) the fraction that
        # travels in the brine: the carrier is the weighted mean of the two
        # interstitial velocities and always lies BETWEEN them. Adding the two
        # would give each particle the water velocity PLUS the gas velocity,
        # and in the base case that put the fines faster than the fastest
        # phase in 699 of 700 cells of the two-phase bank.
        psi_salt=(one - k.chi_salt) * psi_l + k.chi_salt * psi_g,
        psi_fines=(one - k.chi_fines) * psi_l + k.chi_fines * psi_g,
        F_C=f * (one - w_g) + (one - f) * chi,
        # Diagnostic only. In a practically dry cell the quotient loses its
        # meaning and is capped at 1, the maximum of a volume fraction.
        omega=fd.min_value(Y / fd.max_value(S_l, k.s_min), one),
    )


def porosity_of(fields: Mapping[str, Any], k: Constants):
    """Porosity without building the whole state.

    The previous time level enters the accumulation only through `phi`;
    evaluating the full flash just to obtain that number would add about one
    third to the expression graph built at every step.
    """
    return fd.max_value(k.phi0 + fields["D"] - fields["Sa"] - fields["Sf"],
                        k.phi_min)
