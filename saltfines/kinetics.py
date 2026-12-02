"""Release, reaction and capture kinetics.

All rates are in volume per TOTAL (bulk) rock volume per unit time, which
makes them directly summable in the conservation laws of `equations.py`. The
stoichiometry is absorbed here (`solute_source`, `fines_release`), so that the
sources in the equation table are sums of named rates and can be read side by
side with the equations of the text.
"""

from dataclasses import dataclass
from typing import Any, Mapping

import firedrake as fd

from .parameters import Params
from .state import Constants, State
from .uflutils import clip, power


@dataclass(frozen=True)
class Rates:
    """Model rates (UFL expressions)."""

    # salt: reversible crystallization
    cry: Any            # nucleation and growth from supersaturation
    dis_susp: Any       # redissolution of SUSPENDED crystals
    dis_ret: Any        # redissolution of RETAINED crystals
    # capture
    ret_salt: Any       # filtration + stranding of crystals
    ret_fines: Any      # filtration + stranding of fines
    # mineral dissolution (two-signed: dissolves and re-precipitates)
    dissolution: Any    # r_d, volume of dissolved rock
    solute_source: Any  # gamma r_d
    fines_release: Any  # alpha r_d^+
    # meniscus detachment
    detach: Any         # r_men
    # capacity gates, exposed for diagnostics
    g_pore: Any
    g_rock: Any
    theta_dry: Any


def compute_rates(fields: Mapping[str, Any], st: State, p: Params,
                  k: Constants, speed=None) -> Rates:
    """Build all rates from the local state.

    `speed` is the magnitude of the Darcy velocity, which enters the
    filtration law. In the 1D case it is the prescribed constant; in a 2D
    flow it varies in space and capture is naturally stronger near the well,
    where the velocity is higher. If omitted, it falls back to the uniform
    value of `Params`.
    """
    A, P = fields["A"], fields["P"]
    Y, M, N = fields["Y"], fields["M"], fields["N"]
    sigma_s, sigma_f = fields["Sa"], fields["Sf"]
    one, phi, S_l = k.one, st.phi, st.S_l

    # -- pore capacity gates, the only ones in the model ---------------------
    # Everything that CLOSES pores (retention, re-precipitation) goes through
    # g_pore; everything that OPENS pores (dissolution) goes through g_rock.
    g_pore = clip((phi - k.phi_min) / (k.phi0 - k.phi_min))
    g_rock = clip((k.phi_max - phi) / (k.phi_max - k.phi0))

    # -- (a) salt crystallization and redissolution -------------------------
    # Psi is the excess of dissolved salt over solubility, measured per bulk
    # volume. It is LINEAR in the unknowns: there is no division by S_l, and
    # when the brine dries out (S_l -> 0) all dissolved salt precipitates,
    # without a singularity. Redissolution consumes first the suspended stock
    # and then the retained one, each part limited by what exists.
    tau_s = fd.Constant(p.tau_salt)
    Psi = phi * (Y - k.c_s * S_l)
    deficit = fd.max_value(-Psi, 0.0)
    cry = fd.max_value(Psi, 0.0) / tau_s
    dis_susp = fd.min_value(deficit, phi * A) / tau_s
    dis_ret = fd.min_value(fd.max_value(-Psi - phi * A, 0.0), sigma_s) / tau_s

    # -- (b) capture: deep-bed filtration + stranding on dry-out ------------
    # The first term is the classical law dsigma/dt = lambda x (particle
    # flux). The second deposits what was left in suspension when the liquid
    # carrier evaporates; without it, crystals would remain suspended in a
    # phase that no longer exists.
    # lam_amp is the coupling between the two channels: solid already
    # retained narrows the throats and raises the capture probability of
    # what comes next.
    lam_amp = one + fd.Constant(p.b_lambda) * (sigma_s + sigma_f) / k.phi0
    theta_dry = clip(one - S_l / fd.Constant(p.sl_film))
    u_mag = fd.Constant(abs(p.u_darcy)) if speed is None else speed
    tau_st = fd.Constant(p.tau_strand)

    def captura(lam0: float, psi, X, chi):
        # Stranding is deposition caused by the disappearance of the CARRIER,
        # and what disappears on dry-out is the brine. Only the fraction
        # (1 - chi) of the inventory travels in it, so only that fraction
        # strands; what the gas carries stays in suspension, because the gas
        # does not vanish. With chi_salt = 0 the term acts fully on the
        # crystals and with chi_fines = 1 it does not act on the fines, which
        # is what the text of Chapter 2 has always stated.
        # The switch is a Python branch, not a Constant in the graph: with the
        # default (on) the expression is identical to the one before the
        # switch existed.
        filtracao = fd.Constant(lam0) * lam_amp * u_mag * psi * X
        if not p.use_stranding:
            return g_pore * filtracao
        return g_pore * (filtracao + (one - chi) * phi * X * theta_dry / tau_st)

    ret_salt = captura(p.lambda_salt, st.psi_salt, A, k.chi_salt)
    ret_fines = captura(p.lambda_fines, st.psi_fines, P, k.chi_fines)

    # -- (c) mineral dissolution driven by acidification -------------------
    # The mineral solubility grows with the CO2 dissolved in the brine. A
    # single signed term covers the three behaviours: it dissolves where the
    # brine is acidified and undersaturated, re-precipitates where the brine
    # dries out (S_l -> 0) and re-precipitates where the solute is carried
    # into non-acidified water. This removes the need for the reactive-zone
    # indicators and dry-out gates that a formulation with instantaneous
    # precipitation requires.
    # With c_g = 0 (CO2 does not dissolve) there is no acidification and c_eq
    # is zero; the division would give 0/0. Python branch: for every c_g > 0
    # the expression is the usual one, with no extra node in the graph.
    c_eq = k.c_e * st.chi / k.c_g if p.c_g > 0.0 else fd.Constant(0.0)
    drive = phi * (c_eq * S_l - M) / fd.Constant(p.eps_diss * p.gamma_diss)
    r_d = (fd.max_value(drive, 0.0) * g_rock
           + fd.min_value(drive, 0.0) * g_pore)

    # -- (d) meniscus detachment (Kamyabi's MRF) ----------------------------
    # N is the inventory of fines still ATTACHED. The advance of drainage
    # lowers the maximum admissible retention and the excess is detached
    # irreversibly. Since the inventory is a conserved unknown, no path of
    # s_hat can release more than sigma_ai.
    N_eq = k.sigma_ai * (one - power(st.s_hat, p.b_mrf))
    detach = (fd.max_value(N - N_eq, 0.0) / fd.Constant(p.tau_men)
              if p.use_meniscus else fd.Constant(0.0))

    return Rates(
        cry=cry, dis_susp=dis_susp, dis_ret=dis_ret,
        ret_salt=ret_salt, ret_fines=ret_fines,
        dissolution=r_d,
        solute_source=fd.Constant(p.gamma_diss) * r_d,
        # re-precipitation does not reabsorb fines already in suspension:
        # only the positive part of the rate releases particles
        fines_release=fd.Constant(p.alpha_diss) * fd.max_value(r_d, 0.0),
        detach=detach,
        g_pore=g_pore, g_rock=g_rock, theta_dry=theta_dry,
    )
