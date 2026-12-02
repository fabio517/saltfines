"""Permeability damage, injectivity indicators and mass balances.

Two choices organize this module.

The first is to derive the BALANCES from the table in `equations.py`. An
inventory is just the sum of the accumulations of a set of fields, and its
outflow through the boundary is the sum of the fluxes of those same fields.
Writing this once removes the possibility of the diagnostics and the residual
disagreeing, which is exactly the kind of inconsistency that makes a balance
"close" by accident.

The second is to report TWO skins. The first uses only the absolute
permeability and measures formation damage in the Hawkins sense. The second
includes the total mobility and measures what a well pressure record would
see. In the dry-out zone they differ by an order of magnitude, because the CO2
occupying the pore is much more mobile than the brine it replaced.
"""

import math
from dataclasses import dataclass
from typing import Any, Callable, Dict, Mapping, Optional, Tuple

import firedrake as fd

from .equations import BY_NAME, FIELD_NAMES
from .kinetics import Rates
from .parameters import Params
from .state import Constants, State
from .uflutils import geometric_dimension, power


@dataclass(frozen=True)
class Balance:
    """A conserved inventory, defined by the fields that compose it."""

    name: str
    members: Tuple[str, ...]
    source: Optional[Callable[[Rates], Any]] = None
    doc: str = ""


BALANCES: Tuple[Balance, ...] = (
    Balance("salt", ("Y", "A", "Sa"),
            doc="dissolved + suspended + retained; no external source"),
    Balance("fines", ("P", "Sf", "N"), source=lambda r: r.fines_release,
            doc="suspended + retained + attached; dissolution is the only "
                "input"),
)


def permeability_ratio(st: State, fields: Mapping[str, Any], p: Params,
                       k: Constants):
    """k/k0: Kozeny-Carman times the NON-selective part of the blocking.

        k/k0 = (phi/phi0)^n [ (1-phi0)/(1-phi) ]^2 / R^(1 - chi_d)

    Porosity enters through Kozeny-Carman, with no free parameter. The
    complementary exponent of `krg_eff` (applied in `state.phase_state`)
    guarantees that the total resistance seen by the gas is KC/R for any
    chi_d: the same resistance is split, never counted twice.
    """
    if not p.use_kozeny_carman:
        # When off, k/k0 responds only to throat blocking, which allows the
        # two contributions to be separated. Python branch: with the default
        # (on) the expression is identical to the one before the switch
        # existed.
        return k.one / power(st.R_dmg, 1.0 - float(p.gas_damage_split))
    kc = ((st.phi / k.phi0) ** p.n_kc
          * ((k.one - k.phi0) / (k.one - st.phi)) ** 2)
    return kc / power(st.R_dmg, 1.0 - float(p.gas_damage_split))


class Diagnostics:
    """Forms and expressions derived from the current solution.

    Built only once per model. The forms are assembled on demand
    (`fd.assemble` reuses the compiled kernel), and the expressions serve the
    profile and VTK outputs.
    """

    def __init__(self, Z, mesh, p: Params, k: Constants, st: State,
                 rates: Rates, flow=None, linear_skin: Optional[bool] = None):
        from .flow import uniform_flow

        self.p = p
        flow = flow if flow is not None else uniform_flow(p)
        # The skin by Hawkins radial mapping only makes sense in the 1D model.
        # In 2D the skin comes from the well pressure, which the Darcy solver
        # provides directly, and not from a profile read over an annulus.
        if linear_skin is None:
            linear_skin = geometric_dimension(mesh) == 1
        self.linear_skin = linear_skin

        fields = dict(zip(FIELD_NAMES, fd.split(Z)))
        one = k.one
        kappa = permeability_ratio(st, fields, p, k)
        self.kappa = kappa
        self.lam_t = st.lam_t
        um = fd.Function(fd.FunctionSpace(mesh, "DG", 0)).assign(1.0)
        self.domain_measure = float(fd.assemble(um * fd.dx))

        un = fd.dot(flow.velocity, fd.FacetNormal(mesh))
        saida = fd.conditional(fd.gt(un, 0.0), 1.0, 0.0)

        # --- fields for profiles and VTK -----------------------------------
        self.expr: Dict[str, Any] = {
            "S_g": st.S_g, "S_l": st.S_l, "s_hat": st.s_hat, "omega": st.omega,
            "phi": st.phi, "kappa": kappa, "lam_t": st.lam_t,
            **fields,
        }

        # --- scalar forms ----------------------------------------------------
        self.forms: Dict[str, Any] = {
            # harmonic mean of k/k0: |domain| / integral(k0/k)
            "R_int": (1.0 / kappa) * fd.dx,
        }
        if linear_skin:
            # Hawkins radial weight, dr/r, with the 1D domain read over the
            # annulus r_w..r_skin: integral(w_r dx) = ln(r_skin/r_w), so that a
            # uniform profile reproduces s = (k/k_a - 1) ln(r_a/r_w).
            x = fd.SpatialCoordinate(mesh)[0]
            inclinacao = (p.r_skin - p.r_w) / p.domain_length
            w_r = inclinacao / (p.r_w + inclinacao * x)
            lam_t0 = p.krw_max / p.visc_water     # mobility of the initial state
            self.forms.update({
                # pressure drop of the column in series, with total mobility
                "dp": (1.0 / (kappa * st.lam_t)) * fd.dx,
                "skin_k": (1.0 / kappa - one) * w_r * fd.dx,
                "skin_ap": (lam_t0 / (kappa * st.lam_t) - one) * w_r * fd.dx,
            })

        # --- balances derived from the equations table ----------------------
        for b in BALANCES:
            inventario = sum(
                (st.phi * fields[n] if BY_NAME[n].accumulation == "pore"
                 else fields[n]) for n in b.members)
            fluxos = [BY_NAME[n].flux_expr(st, fields)
                      for n in b.members if BY_NAME[n].transported]
            self.forms[f"inv_{b.name}"] = inventario * fd.dx
            self.forms[f"out_{b.name}"] = saida * un * sum(fluxos) * fd.ds
            if b.source is not None:
                self.forms[f"src_{b.name}"] = b.source(rates) * fd.dx

        # --- water balance: the measure of hypothesis H3 ---------------------
        # Water has no equation of its own: it is what remains of the fluid
        # volume after the CO2 and the dissolved salt. The defect of this
        # balance is therefore exactly the volume that the reactions create or
        # consume and that a uniform total velocity cannot accommodate.
        agua = st.phi * (st.S_g * st.w_g + st.S_l * (one - st.chi)
                         - fields["Y"])
        fluxo_agua = (st.f * st.w_g + (one - st.f) * (one - st.chi)
                      - st.psi_l * fields["Y"])
        self.forms["inv_water"] = agua * fd.dx
        self.forms["out_water"] = saida * un * fluxo_agua * fd.ds

    # ------------------------------------------------------------------ use
    def assemble(self, nome: str) -> float:
        return float(fd.assemble(self.forms[nome]))

    def flux_names(self) -> Tuple[str, ...]:
        """Boundary/source forms that the time march must accumulate."""
        nomes = ["out_water"]
        for b in BALANCES:
            nomes.append(f"out_{b.name}")
            if b.source is not None:
                nomes.append(f"src_{b.name}")
        return tuple(nomes)

    def inventory_names(self) -> Tuple[str, ...]:
        return ("inv_water",) + tuple(f"inv_{b.name}" for b in BALANCES)

    def apparent_damage_ratio(self) -> float:
        """RD_ap of the current state (1D only, with the skin by mapping).

        It is the well overpressure per unit rate, relative to that of the
        initial state, in the pseudo-steady-state regime of Rosa et al.: at
        rate u, the relative overpressure equals (u/u_nom) RD_ap. It is the
        quantity that pressure control (`Params.use_pressure_control`) limits,
        and the same expression that `injectivity` reports as `RD_ap`.
        """
        geo = math.log(self.p.r_e / self.p.r_w) - 0.75
        return 1.0 + self.assemble("skin_ap") / geo

    def injectivity(self, t: float, dp_ref: float) -> Dict[str, float]:
        """Injectivity indicators (Rosa, Carvalho and Xavier, section 3.5).

        In the 1D case the skin comes from the Hawkins radial mapping over the
        permeability profile. In 2D only the harmonic mean is defined here;
        the well indicators are computed from the pressure by the five-spot
        model, which adds them to this dictionary.
        """
        p = self.p
        saida = {
            "t": t,
            "pvi": t * p.pvi_scale,
            "k_glob": self.domain_measure / self.assemble("R_int"),
        }
        if not self.linear_skin:
            return saida

        s_k = self.assemble("skin_k")
        s_ap = self.assemble("skin_ap")
        # pseudo-steady-state regime, eq. (3.270): the damage ratio follows
        # from the skin
        geo = math.log(p.r_e / p.r_w) - 0.75
        rd = 1.0 + s_k / geo
        saida.update({
            "J": self.assemble("dp") / dp_ref,
            "skin_k": s_k,
            "skin_ap": s_ap,
            "RD": rd,
            "RD_ap": 1.0 + s_ap / geo,
            "RP": 1.0 / rd,
            "FD": 1.0 - 1.0 / rd,
            "IP_ratio": 1.0 / rd,
        })
        return saida
