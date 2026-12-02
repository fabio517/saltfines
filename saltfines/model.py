"""The model: mesh, spaces, nonlinear solver and adaptive time marching."""

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import firedrake as fd
import numpy as np

from .equations import EQUATIONS, FIELD_NAMES, build_residual
from .flow import uniform_flow
from .observables import BALANCES, Diagnostics
from .parameters import Params
from .state import Constants
from .uflutils import geometric_dimension

try:                                  # Firedrake >= 2023
    from firedrake.exceptions import ConvergenceError
except ImportError:                   # pragma: no cover
    ConvergenceError = Exception


# Damped semismooth Newton + direct LU. In 1D the system is narrowly banded
# and the factorization is cheap, so there is no reason for an iterative
# solver. `snes_stol = 0` disables convergence by step size: without it a
# stalled line search is reported as success and the step is accepted with a
# large residual.
SOLVER_PARAMETERS = {
    "snes_type": "newtonls",
    "snes_linesearch_type": "bt",
    "snes_max_it": 40,
    "snes_rtol": 1.0e-9,
    "snes_atol": 1.0e-11,
    "snes_stol": 0.0,
    "ksp_type": "preonly",
    "pc_type": "lu",
    "mat_type": "aij",
}

# Step controller: growth factor after a success and cut factor after a
# failure. The growth is deliberately slow because the cost of a cut is a
# whole LU factorization lost.
_CRESCIMENTO = 1.4
_CORTE = 0.5


@dataclass(frozen=True)
class LengthScale:
    """A length scale imposed by the kinetics."""

    name: str
    length: float
    cells: float
    limiting: bool      # whether it controls a transport and thus demands mesh
    note: str = ""


class Model:
    """State, solver and diagnostics of one case.

    Typical use:

        m = Model(Params())                    # default case
        m.advance_to(10.0 / m.p.pvi_scale)     # 10 PVI, its horizon
        print(m.observables()["skin_k"])
    """

    def __init__(self, p: Params, mesh=None, flow=None):
        self.p = p
        self.mesh = (mesh if mesh is not None
                     else fd.IntervalMesh(p.mesh_cells, p.domain_length))
        self.V = fd.FunctionSpace(self.mesh, "DG", 0)
        self.W = fd.MixedFunctionSpace([self.V] * len(EQUATIONS))
        self.k = Constants.from_params(p)
        self.flow = flow if flow is not None else uniform_flow(p)

        if geometric_dimension(self.mesh) == 1:
            xs = fd.Function(self.V).interpolate(
                fd.SpatialCoordinate(self.mesh)[0])
            self.x = xs.dat.data_ro.copy()
            self.order = np.argsort(self.x)   # cells in x order, for plotting
        else:
            self.x = self.order = None

        # --- state and initial condition, read from the equation table -----
        self.Z = fd.Function(self.W, name="estado")
        self.Z_old = fd.Function(self.W)
        for i, eq in enumerate(EQUATIONS):
            valor = eq.initial(p)
            if valor != 0.0:
                self.Z.sub(i).assign(fd.Constant(valor))
        self.Z_old.assign(self.Z)

        # --- residual and solver --------------------------------------------
        self.dt = fd.Constant(p.dt_init)
        residuo, self.state, self.rates = build_residual(
            self.Z, self.Z_old, self.W, self.mesh, self.dt, p, self.k,
            flow=self.flow)
        problema = fd.NonlinearVariationalProblem(residuo, self.Z)
        self.solver = fd.NonlinearVariationalSolver(
            problema, solver_parameters=dict(SOLVER_PARAMETERS))

        # --- diagnostics and accumulators -----------------------------------
        self.diag = Diagnostics(self.Z, self.mesh, p, self.k,
                                self.state, self.rates, flow=self.flow)
        self._accum: Dict[str, float] = {n: 0.0
                                         for n in self.diag.flux_names()}
        self._inv0: Dict[str, float] = {n: self.diag.assemble(n)
                                        for n in self.diag.inventory_names()}
        self._dp0 = (self.diag.assemble("dp")
                     if "dp" in self.diag.forms else 1.0)

        # --- injection control ----------------------------------------------
        # `u_nominal` is the imposed rate, or its ceiling under pressure
        # control; `u` is the rate of the current step. The PVI is accumulated
        # step by step because, with variable u, it is no longer proportional
        # to t.
        self.u_nominal = p.u_darcy
        self.u = p.u_darcy
        self._pvi = 0.0
        if p.use_pressure_control and (self.flow.u_constant is None
                                       or "skin_ap" not in self.diag.forms):
            raise NotImplementedError(
                "use_pressure_control is only implemented in the 1D model "
                "with uniform velocity: in the five-spot the well rate comes "
                "from the Darcy solver")

        self.t = 0.0
        self.dt_next = p.dt_init
        self.n_steps = 0
        self.n_cuts = 0

    # ------------------------------------------------------- time marching
    def step(self, dt_target: Optional[float] = None) -> float:
        """One implicit step. Returns the dt actually accepted.

        A Newton failure does not abort: the state is restored, the step is
        halved and the attempt is repeated down to `dt_min`.
        """
        p = self.p
        dt = float(dt_target if dt_target is not None else self.dt_next)
        dt = min(max(dt, p.dt_min), p.dt_max)
        cortou = False
        self._update_flow()

        while True:
            self.dt.assign(dt)
            try:
                self.solver.solve()
                break
            except ConvergenceError:
                self.n_cuts += 1
                cortou = True
                self.Z.assign(self.Z_old)          # discard the attempt
                dt *= _CORTE
                if dt < p.dt_min:
                    raise RuntimeError(
                        f"Newton failed with dt < dt_min at t = {self.t:g}")

        # The controller grows from ITS OWN state: a short step requested only
        # to land on a sampling target must not lower the cadence. A failure,
        # on the other hand, does adopt the reduced step.
        self.dt_next = dt if cortou else min(_CRESCIMENTO * self.dt_next,
                                             p.dt_max)

        for nome in self._accum:
            self._accum[nome] += dt * self.diag.assemble(nome)
        self.Z_old.assign(self.Z)
        self.t += dt
        self._pvi += self.u * dt / (p.porosidade * p.domain_length)
        self.n_steps += 1
        return dt

    def _update_flow(self) -> None:
        """Hook called before each step.

        With imposed rate (the default) the velocity of the 1D model is
        prescribed and there is nothing to do. With `use_pressure_control`,
        the inlet condition changes from imposed rate to limited pressure: u
        is the largest velocity that keeps the relative overpressure at the
        well, (u/u_nom) RD_ap, below the ceiling Pi,

            u = min(u_nom, u_nom Pi / RD_ap),

        with RD_ap from the state at the start of the step. The coupling is
        lagged: u stays constant during the step, and the overpressure at its
        end may exceed the ceiling by as much as RD_ap grew within the step,
        an O(dt) error. The transport equations do not change; only the value
        of u that they read does.

        The five-spot model overrides this method to re-solve the pressure
        with the current damage, which is the two-way coupling between damage
        and flow.
        """
        if not self.p.use_pressure_control:
            return
        rd = self.diag.apparent_damage_ratio()
        if not rd > 0.0:
            raise RuntimeError(f"RD_ap = {rd:g} <= 0 at t = {self.t:g}: the "
                               "pressure ceiling is meaningless in this state")
        u = min(self.u_nominal, self.u_nominal * self.p.pressure_ceiling / rd)
        if u != self.u:
            self.u = u
            self.flow.u_constant.assign(u)
            self.flow.speed.assign(abs(u))

    def advance_to(self, t_end: float) -> None:
        """March up to t_end without producing a degenerate last step."""
        eps = max(self.p.dt_min, 1.0e-12 * max(1.0, abs(t_end)))
        while t_end - self.t > eps:
            restante, dt = t_end - self.t, self.dt_next
            if restante <= 1.05 * dt:
                dt = restante           # fits in one step: hit the target
            elif restante < 2.0 * dt:
                dt = 0.5 * restante     # two equal steps, no remainder
            self.step(dt)

    def advance_to_pvi(self, pvi: float) -> None:
        """Same, with the target in pore volumes injected.

        Under pressure control the relation between time and PVI is only
        known step by step: each step is sized with the velocity it will use,
        and the last one lands on the target in PVI, not in time.
        """
        if not self.p.use_pressure_control:
            self.advance_to(pvi / self.p.pvi_scale)
            return
        por_tempo = 1.0 / (self.p.porosidade * self.p.domain_length)
        eps = max(self.p.dt_min * self.u_nominal * por_tempo,
                  1.0e-12 * max(1.0, abs(pvi)))
        while pvi - self._pvi > eps:
            self._update_flow()            # u of the next step
            restante = (pvi - self._pvi) / (self.u * por_tempo)
            dt = self.dt_next
            if restante <= 1.05 * dt:
                dt = restante              # fits in one step: hit the target
            elif restante < 2.0 * dt:
                dt = 0.5 * restante        # two equal steps, no remainder
            self.step(dt)

    @property
    def pvi(self) -> float:
        """Pore volumes injected up to the current instant.

        With imposed rate it is t u/(phi0 L), exactly as it always was; under
        pressure control, the integral of u dt accumulated at every step.
        """
        if self.p.use_pressure_control:
            return self._pvi
        return self.t * self.p.pvi_scale

    # --------------------------------------------------------- diagnostics
    def balance_errors(self) -> Dict[str, float]:
        """Relative error of each conserved inventory.

        Salt and fines must close to machine precision, because conservation
        is a property of the discrete system. Water does not close: its
        defect measures the uniform total velocity hypothesis (H3).
        """
        erros = {}
        for nome in ("water",) + tuple(b.name for b in BALANCES):
            inv = self.diag.assemble(f"inv_{nome}")
            saida = self._accum.get(f"out_{nome}", 0.0)
            fonte = self._accum.get(f"src_{nome}", 0.0)
            inv0 = self._inv0[f"inv_{nome}"]
            erros[f"{nome}_err"] = (inv + saida - fonte - inv0) / max(abs(inv0),
                                                                      1.0e-30)
        return erros

    def observables(self) -> Dict[str, float]:
        """Injectivity indicators and balance errors.

        In the 1D model it also returns `u_ratio`, the rate of the last step
        over the nominal one, and `p_ratio`, the relative overpressure at the
        well, u_ratio RD_ap, which pressure control holds at the ceiling. With
        imposed rate, u_ratio = 1 and p_ratio = RD_ap. `J` and `RD_ap` remain
        measured per unit rate.
        """
        obs = {**self.diag.injectivity(self.t, self._dp0),
               **self.balance_errors()}
        if self.p.use_pressure_control:
            obs["pvi"] = self._pvi
        if self.flow.u_constant is not None:
            obs["u_ratio"] = (self.u / self.u_nominal if self.u_nominal
                              else 1.0)
            if "RD_ap" in obs:
                obs["p_ratio"] = obs["u_ratio"] * obs["RD_ap"]
        return obs

    def field(self, name: str) -> np.ndarray:
        """Field interpolated onto DG0, in the natural cell order."""
        f = fd.Function(self.V).interpolate(self.diag.expr[name])
        return f.dat.data_ro.copy()

    def profile(self, *names: str) -> Dict[str, np.ndarray]:
        """Fields sorted by x, ready for plotting."""
        saida = {"x": self.x[self.order]}
        saida.update({n: self.field(n)[self.order] for n in names})
        return saida

    # -------------------------------------------------- required resolution
    def length_scales(self) -> Tuple[LengthScale, ...]:
        """Length scales that the kinetics imposes on the mesh.

        This is the most important numerical difference with respect to a
        formulation with instantaneous precipitation: there was no intrinsic
        scale there and resolving the fronts was enough. Here each kinetics
        defines a distance travelled before reacting or being captured, and
        the mesh must resolve it (rule of thumb dx <= l/5) or the observables
        converge non-monotonically, because the harmonic mean is dominated by
        the dry zone, which is precisely where these scales live.
        """
        p = self.p
        dx = p.dx
        v = abs(p.u_darcy) / p.porosidade          # interstitial velocity
        bruto = (
            ("crystallization u tau_s/phi0", v * p.tau_salt, True, ""),
            ("salt filtration        1/lam", 1.0 / max(p.lambda_salt, 1e-30),
             True, ""),
            ("fines filtration       1/lam", 1.0 / max(p.lambda_fines, 1e-30),
             True, ""),
            ("dissolution u eps gamma/phi0", v * p.eps_diss * p.gamma_diss,
             True, ""),
            # tau_men does not limit the mesh: it is the regularization of an
            # equilibrium closure (the MRF holds instantaneously) and in the
            # limit tau_men -> 0 the source becomes a delta at the front, which
            # the upwind absorbs.
            ("detachment    u tau_men/phi0", v * p.tau_men, False,
             "regularization, not limiting"),
        )
        return tuple(LengthScale(n, l, l / dx, lim, nota)
                     for n, l, lim, nota in bruto)

    def limiting_scale(self) -> LengthScale:
        return min((s for s in self.length_scales() if s.limiting),
                   key=lambda s: s.cells)

    def cells_recommended(self, min_cells: float = 5.0) -> int:
        """Minimum mesh for the limiting scale to span `min_cells` cells."""
        s = self.limiting_scale()
        return int(np.ceil(self.p.domain_length * min_cells / s.length))
