"""The conservation laws, declared as a table, and the residual built on them.

The system has nine equations with only three structures:

    field | accum.     | flux              | source
    ------+------------+-------------------+------------------------------
    C     | phi C      | u F_C             | 0
    Y     | phi Y      | u psi_l   Y       | -cry + dis_susp + dis_ret
    A     | phi A      | u psi_salt  A     | +cry - dis_susp - ret_salt
    M     | phi M      | u psi_l   M       | +solute_source
    P     | phi P      | u psi_fines P     | +fines_release + detach - ret_fines
    Sa    | Sa         | (immobile)        | +ret_salt - dis_ret
    Sf    | Sf         | (immobile)        | +ret_fines
    D     | D          | (immobile)        | +dissolution
    N     | N          | (immobile)        | -detach

Writing this as a TABLE instead of nine nearly identical residual blocks has
three practical consequences. A sign error becomes visible on reading, because
the sources appear side by side. Adding a species (a second mineral, a tracer)
means adding a row. And the mass balances in `observables.py` are derived from
this same table, so there is no way for the diagnostics and the residual to
disagree.

The sum of the sources of rows Y, A and Sa is identically zero, which makes
salt a quantity conserved by construction. The same holds for P, Sf and N
except for `fines_release`, which is the only external input of fines.
"""

from dataclasses import dataclass
from typing import Any, Callable, Mapping, Optional, Tuple

import firedrake as fd

from .kinetics import Rates, compute_rates
from .parameters import Params
from .state import Constants, State, phase_state, porosity_of
from .uflutils import upwind, upwind_selector

# Floor of the Newton reference scales, so that a parameter set to zero
# (for example sigma_ai = 0) does not cause a division by zero.
_ESCALA_MIN = 1.0e-6


@dataclass(frozen=True)
class Equation:
    """A conservation law.

    field        name of the field, also used in the mixed space and outputs
    accumulation "pore" for `phi X` (concentrations per pore volume) or
                 "bulk" for `X` (retained solids, already per bulk volume)
    carrier      `State` attribute that transports the species; None if
                 immobile
    flux         `State` attribute holding the ready-made fractional flux,
                 used only by CO2, whose flux is not of the carrier x
                 concentration type
    inlet        value of the fractional flux imposed on the inlet boundary
    source       sum of named rates from `Rates`; None when there is no source
    scale        divisor of the residual, of the expected order of magnitude
                 of the field
    initial      uniform initial value
    """

    field: str
    doc: str
    accumulation: str
    scale: Callable[[Params], float]
    initial: Callable[[Params], float] = lambda p: 0.0
    carrier: Optional[str] = None
    flux: Optional[str] = None
    inlet: Callable[[Params], float] = lambda p: 0.0
    source: Optional[Callable[[Rates], Any]] = None

    @property
    def transported(self) -> bool:
        return self.carrier is not None or self.flux is not None

    def flux_expr(self, st: State, fields: Mapping[str, Any]):
        """Fractional flux of the species, evaluated at the given state."""
        if self.flux is not None:
            return getattr(st, self.flux)
        return getattr(st, self.carrier) * fields[self.field]


EQUATIONS: Tuple[Equation, ...] = (
    Equation(
        "C", "total CO2 (dissolved + gaseous), per pore volume",
        accumulation="pore", flux="F_C",
        inlet=lambda p: p.c_inlet,
        scale=lambda p: 1.0,
    ),
    Equation(
        "Y", "dissolved salt, per pore volume",
        accumulation="pore", carrier="psi_l",
        initial=lambda p: p.omega_0,
        scale=lambda p: max(p.omega_0, 1.0e-3),
        source=lambda r: -r.cry + r.dis_susp + r.dis_ret,
    ),
    Equation(
        "A", "suspended salt crystals, per pore volume",
        accumulation="pore", carrier="psi_salt",
        scale=lambda p: max(p.omega_0, 1.0e-3),
        source=lambda r: r.cry - r.dis_susp - r.ret_salt,
    ),
    Equation(
        "M", "dissolved mineral, per pore volume",
        accumulation="pore", carrier="psi_l",
        scale=lambda p: max(p.c_e, _ESCALA_MIN),
        source=lambda r: r.solute_source,
    ),
    Equation(
        "P", "suspended fines, per pore volume",
        accumulation="pore", carrier="psi_fines",
        scale=lambda p: max(p.alpha_diss * p.c_e, _ESCALA_MIN),
        source=lambda r: r.fines_release + r.detach - r.ret_fines,
    ),
    Equation(
        "Sa", "retained crystallized salt, per bulk volume",
        accumulation="bulk",
        scale=lambda p: max(p.porosidade * p.omega_0, 1.0e-4),
        source=lambda r: r.ret_salt - r.dis_ret,
    ),
    Equation(
        "Sf", "retained fines, per bulk volume",
        accumulation="bulk",
        scale=lambda p: max(p.sigma_ai, 1.0e-4),
        source=lambda r: r.ret_fines,
    ),
    Equation(
        "D", "pore volume created by dissolution, per bulk volume",
        accumulation="bulk",
        scale=lambda p: max(p.phi_max - p.porosidade, 1.0e-4),
        source=lambda r: r.dissolution,
    ),
    Equation(
        "N", "fines still attached to the rock, per bulk volume",
        accumulation="bulk",
        initial=lambda p: p.sigma_ai,
        scale=lambda p: max(p.sigma_ai, 1.0e-4),
        source=lambda r: -r.detach,
    ),
)

FIELD_NAMES: Tuple[str, ...] = tuple(eq.field for eq in EQUATIONS)
BY_NAME = {eq.field: eq for eq in EQUATIONS}


def build_residual(Z, Z_old, W, mesh, dt, p: Params, k: Constants, flow=None):
    """Fully implicit residual of the system, in DG0 finite volumes.

    For each cell and each field X,

        [ (a X)^{n+1} - (a X)^n ] |K| / dt
            + sum_facets [ u G_X(upstream state) n ]^{n+1}
            - S_X^{n+1} |K|   =   0,

    with `a` equal to `phi` or to 1 depending on the accumulation. Evaluating
    the closures at the UPSTREAM state (and not only the concentration) is
    what makes the scheme a composition upwind, stable at the fronts.

    Each equation is divided by its reference scale. Without this the Newton
    norm is dominated by CO2, which is O(1), and the convergence criterion is
    blind to the fines, which are O(1e-3).

    `flow` provides the total velocity; if omitted, the uniform velocity of
    `Params` is used. The boundary treatment is the same in any dimension:
    where u.n < 0 the injected composition is imposed, where u.n > 0 the
    interior state leaves, and on an impermeable wall u.n = 0 cancels both
    terms without needing a marker.

    Returns (residual, cell state, rates) because the diagnostics need the
    SAME expressions used here.
    """
    from .flow import uniform_flow

    flow = flow if flow is not None else uniform_flow(p)
    tests = fd.TestFunctions(W)
    cur = dict(zip(FIELD_NAMES, fd.split(Z)))
    old = dict(zip(FIELD_NAMES, fd.split(Z_old)))

    st = phase_state(cur, k)
    phi, phi_old = st.phi, porosity_of(old, k)
    rates = compute_rates(cur, st, p, k, speed=flow.speed)

    un = fd.dot(flow.velocity, fd.FacetNormal(mesh))
    selector = upwind_selector(un)
    cur_up = {n: upwind(x, selector) for n, x in cur.items()}
    st_up = phase_state(cur_up, k)
    inflow = fd.lt(un, 0.0)

    residuo = None
    for eq, v in zip(EQUATIONS, tests):
        X, X_old = cur[eq.field], old[eq.field]
        if eq.accumulation == "pore":
            acumulacao = phi * X - phi_old * X_old
        else:
            acumulacao = X - X_old
        forma = acumulacao / dt * v * fd.dx

        if eq.transported:
            g_cell = eq.flux_expr(st, cur)
            g_up = eq.flux_expr(st_up, cur_up)
            entrada = fd.Constant(eq.inlet(p))
            forma += (g_up * un("+") * fd.jump(v) * fd.dS
                      + fd.conditional(inflow, entrada * un * v,
                                       g_cell * un * v) * fd.ds)

        if eq.source is not None:
            forma -= eq.source(rates) * v * fd.dx

        forma = fd.Constant(1.0 / eq.scale(p)) * forma
        residuo = forma if residuo is None else residuo + forma

    return residuo, st, rates
