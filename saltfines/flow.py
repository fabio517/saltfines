"""Total velocity field: uniform (1D) or mixed Darcy (2D).

Transport needs only two things from the flow: the velocity vector, which
enters the fluxes, and the velocity magnitude, which enters the filtration
law. A `Flow` bundles both and lets the same residual serve the 1D case with
prescribed velocity and the five-spot, where the velocity comes from a
pressure solver and CHANGES at every step because damage feeds back into the
permeability.

For the 2D case the pressure is solved in the MIXED formulation
(Raviart-Thomas for the velocity, DG0 for the pressure). The choice is not
aesthetic: the normal flux on the facets is exactly conservative, and without
it the DG0 transport would lose the machine-precision conservation that the
1D model guarantees. A velocity obtained by differentiating a continuous
pressure would not have this property.
"""

from dataclasses import dataclass
from typing import Any, Optional

import firedrake as fd

from .parameters import Params


@dataclass(frozen=True)
class Flow:
    """Total velocity as seen by transport.

    `u_constant` is the `Constant` of the uniform velocity of the 1D model,
    exposed so that pressure control can reassign u at every step without
    rebuilding the residual. In 2D the velocity comes from the Darcy solver
    and this field is None.
    """

    velocity: Any        # UFL vector (constant or Function in RT)
    speed: Any           # |u|, UFL scalar
    u_constant: Any = None   # Constant u in 1D; None if u comes from Darcy


def uniform_flow(p: Params) -> Flow:
    """Uniform velocity in the +x direction, used by the 1D model.

    The UFL graph is the usual one: one `Constant` inside the velocity vector
    and another in the magnitude. The only novelty is keeping a reference to
    the first, so that pressure control can change its value without
    recompiling anything.
    """
    u = fd.Constant(p.u_darcy)
    return Flow(velocity=fd.as_vector([u]),
                speed=fd.Constant(abs(p.u_darcy)), u_constant=u)


class MixedDarcy:
    """Pressure and total velocity in a 2D domain with injector and producer.

    Solves, in mixed form,

        K^{-1} u + grad p = 0 ,      div u = 0 ,      K = k0 kappa lambda_t

    with imposed rate at the injector (essential on u.n), imposed pressure at
    the producer (natural) and an impermeable wall. The mobility `lambda_t`
    and the damage `kappa` are UFL expressions of the transport state, which
    closes the two-way coupling: damage alters the velocity field, which in
    turn transports the damage.

    The amplitude of the field imposed at the injector is CALIBRATED
    numerically so that the discrete rate is exactly `rate`. Interpolating
    the analytical radial field onto the straight facets of the mesh would
    give a rate a few tenths of a percent lower, and that error would later
    show up as a mass imbalance.
    """

    def __init__(self, mesh, rate: float, well_radius: float,
                 inlet_id: int = 1, outlet_id: int = 2, wall_id: int = 3,
                 inlet_center=(0.0, 0.0), outlet_pressure: float = 0.0,
                 solver_parameters: Optional[dict] = None):
        self.mesh = mesh
        self.rate = rate
        self.ids = (inlet_id, outlet_id, wall_id)

        x = fd.SpatialCoordinate(mesh)
        self.n = fd.FacetNormal(mesh)
        centro = fd.as_vector([fd.Constant(c) for c in inlet_center])
        # radial field pointing out of the well centre: on the well wall its
        # opposite is the outward normal of the domain, so u.n < 0 (inflow)
        radial = (fd.as_vector([x[0], x[1]]) - centro) / fd.Constant(well_radius)

        V = fd.FunctionSpace(mesh, "BDM", 1)
        P = fd.FunctionSpace(mesh, "DG", 0)
        self.W = V * P
        self.state = fd.Function(self.W, name="darcy")
        self.velocity, self.pressure = self.state.subfunctions
        self.velocity.rename("velocidade")
        self.pressure.rename("pressao")
        # The velocity magnitude enters the filtration law. Storing it as a
        # DG0 Function, and not as the expression sqrt(u.u), keeps the
        # residual polynomial: the square root would raise the estimated
        # quadrature degree to 12 and make every assembly more expensive with
        # no gain at all in a DG0 model.
        self.speed = fd.Function(P, name="modulo_velocidade")

        # amplitude calibration
        prova = fd.Function(V)
        fd.DirichletBC(V, radial, inlet_id).apply(prova)
        vazao_unitaria = -fd.assemble(fd.dot(prova, self.n) * fd.ds(inlet_id))
        if abs(vazao_unitaria) < 1.0e-14:
            raise RuntimeError("injector field with zero rate: check "
                               "inlet_center, well_radius and the marker")
        self.amplitude = rate / vazao_unitaria

        self._bcs = [
            fd.DirichletBC(self.W.sub(0), self.amplitude * radial, inlet_id),
            fd.DirichletBC(self.W.sub(0), fd.as_vector([fd.Constant(0.0)] * 2),
                           wall_id),
        ]
        self._p_out = fd.Constant(outlet_pressure)
        self._params = solver_parameters or {
            "ksp_type": "preonly", "pc_type": "lu", "mat_type": "aij",
            "pc_factor_mat_solver_type": "mumps",
        }
        self._solver = None

        # boundary measures, for the mean well pressures
        um = fd.Function(P).assign(1.0)
        self.len_inlet = fd.assemble(um * fd.ds(inlet_id))
        self.len_outlet = fd.assemble(um * fd.ds(outlet_id))

    # ------------------------------------------------------------------ use
    def build(self, mobility) -> None:
        """Build the solver for a given mobility `K = kappa lambda_t`.

        The form is linear in (u, p) and the mobility is an expression of the
        transport state, so the same solver is reused at every step: only the
        matrix is reassembled.
        """
        u, p = fd.TrialFunctions(self.W)
        v, q = fd.TestFunctions(self.W)
        a = (fd.inner(u, v) / mobility - p * fd.div(v)
             + fd.div(u) * q) * fd.dx
        L = -self._p_out * fd.dot(v, self.n) * fd.ds(self.ids[1])
        problema = fd.LinearVariationalProblem(a, L, self.state, bcs=self._bcs,
                                               constant_jacobian=False)
        self._solver = fd.LinearVariationalSolver(
            problema, solver_parameters=self._params)

    def solve(self) -> None:
        if self._solver is None:
            raise RuntimeError("call build(mobility) before solve()")
        self._solver.solve()
        self.speed.interpolate(fd.sqrt(fd.dot(self.velocity, self.velocity)))

    def as_flow(self) -> Flow:
        return Flow(velocity=self.velocity, speed=self.speed)

    # ---------------------------------------------------------- diagnostics
    def well_pressures(self):
        """Mean pressures at the injector and at the producer."""
        p_in = fd.assemble(self.pressure * fd.ds(self.ids[0])) / self.len_inlet
        p_out = fd.assemble(self.pressure * fd.ds(self.ids[1])) / self.len_outlet
        return float(p_in), float(p_out)

    def rates(self):
        """Discrete rates: injected, produced and through the wall.

        The third must be zero to machine precision; if it is not, the wall
        boundary condition is not being imposed.
        """
        un = fd.dot(self.velocity, self.n)
        return (-float(fd.assemble(un * fd.ds(self.ids[0]))),
                float(fd.assemble(un * fd.ds(self.ids[1]))),
                float(fd.assemble(un * fd.ds(self.ids[2]))))


def label_walls(mesh, well_ids=(1, 2), wall_id: int = 3):
    """Return the mesh with the wall facets labelled as `wall_id`.

    Five-spot meshes generated with physical groups only on the wells leave
    the outer boundary without a marker, and without it there is no way to
    impose the impermeable-wall condition in the mixed formulation, where the
    flux is essential.

    The wall is built as the exact COMPLEMENT of the existing markers, and
    not by geometric proximity: the criterion depends on neither the well
    radius nor a tolerance, and the wall facets next to the wells, which a
    distance cut would miss, are included correctly.
    """
    if wall_id in set(int(m) for m in mesh.exterior_facets.unique_markers):
        return mesh                            # already labelled
    T = fd.FunctionSpace(mesh, "HDiv Trace", 0)
    um = fd.Constant(1.0)
    toda, pocos = fd.Function(T), fd.Function(T)
    fd.DirichletBC(T, um, "on_boundary").apply(toda)
    fd.DirichletBC(T, um, tuple(well_ids)).apply(pocos)
    parede = fd.Function(T).assign(toda - pocos)
    return fd.RelabeledMesh(mesh, [parede], [wall_id])
