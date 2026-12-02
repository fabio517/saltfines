"""Quarter five-spot: the same model, now in two dimensions.

The physics of `equations.py` does not change. What changes is the flow:
instead of a prescribed, uniform velocity, the velocity comes from a mixed
Darcy solver that sees the damage. This closes the coupling that the 1D model
lacked: retained salt and fines reduce the permeability, the permeability
redistributes the velocity, and the velocity redistributes the damage.

The practical gain is the observable. In 1D the skin had to be read over an
annulus through a Hawkins mapping; here the injector pressure IS the datum,
and the skin follows from the van Everdingen definition with no
intermediaries:

    s = 2 pi k0 lambda_ref (dp - dp_0) / Q = (J - 1) G ,   J = dp(t)/dp_0

with the shape factor G = 2 pi lambda_ref dp_0 / Q MEASURED in the initial
state, and not taken from a five-spot pattern formula, which holds for a
different symmetry geometry.

Time coupling: IMPES. The pressure is solved with the state at the start of
the step and the transport is implicit with that frozen velocity. The fully
implicit alternative would couple pressure and nine transport fields in the
same Newton, which is not justified while the step is limited by the
kinetics.
"""

import dataclasses
import math
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import firedrake as fd
import numpy as np

from .flow import MixedDarcy, label_walls
from .model import Model
from .parameters import Params

# Markers of the mesh generator `exemplos/fivespot_mesh_generator.py` (the
# generated mesh is in `exemplos/fivespot.msh`).
INJECTOR, PRODUCER, WALL = 1, 2, 3


def _mpi_min():
    from mpi4py import MPI
    return MPI.MIN

CSV_COLUMNS = ("t", "pvi", "k_glob", "dp", "J", "skin", "skin_k", "skin_mob",
               "II_ratio", "p_inj", "q_in", "q_wall",
               "salt_err", "fines_err", "water_err")

VTK_FIELDS = (("S_g", "Saturacao_gas"), ("S_l", "Saturacao_liquido"),
              ("omega", "Salinidade_omega"), ("A", "Sal_suspenso"),
              ("Sa", "Sal_retido"), ("P", "Finos_suspensos"),
              ("Sf", "Finos_retidos"), ("N", "Finos_aderidos"),
              ("M", "Mineral_dissolvido"), ("phi", "Porosidade"),
              ("kappa", "k_sobre_k0"))


class FiveSpotModel(Model):
    """Coupled damage model in a quarter five-spot.

        m = FiveSpotModel(Params.legado(), "fivespot.msh")
        m.advance_to_pvi(0.2)
        print(m.observables()["skin"])

    The example uses the legacy case. With the physical `c_w` of the default
    case, drying next to the injector is slow: at 0.2-0.3 PVI the dry ring is
    still thinner than the average cell of the 1796-cell mesh, and there is
    almost no salt damage.
    """

    def __init__(self, p: Params, mesh_path, rate: float = 1.0,
                 well_radius: float = 0.1, inlet_center=(0.0, 0.0),
                 pressure_every: int = 1, reference_skin: bool = True,
                 mesh=None):
        malha = mesh if mesh is not None else fd.Mesh(str(mesh_path))
        malha = label_walls(malha, (INJECTOR, PRODUCER), WALL)

        self.rate = rate
        self.pressure_every = max(1, int(pressure_every))
        self.darcy = MixedDarcy(malha, rate, well_radius,
                                inlet_id=INJECTOR, outlet_id=PRODUCER,
                                wall_id=WALL, inlet_center=inlet_center)

        # The velocity is an already existing Function (still zero); the
        # residual keeps the reference and sees the values as soon as the
        # pressure is solved below.
        super().__init__(p, mesh=malha, flow=self.darcy.as_flow())

        # Total mobility of the medium: k0 kappa lambda_t, with k0 = 1 in the
        # adopted normalization. Both factors are expressions of the transport
        # state, and it is through them that damage feeds back into the flow.
        self.darcy.build(self.diag.kappa * self.state.lam_t)
        self.darcy.solve()

        # Reference solver without damage (kappa = 1), used to separate the
        # part of the skin due to absolute permeability from the part due to
        # mobility.
        self._ref: Optional[MixedDarcy] = None
        if reference_skin:
            self._ref = MixedDarcy(malha, rate, well_radius,
                                   inlet_id=INJECTOR, outlet_id=PRODUCER,
                                   wall_id=WALL, inlet_center=inlet_center)
            self._ref.build(self.state.lam_t)
            self._ref.solve()

        # --- initial-state references --------------------------------------
        p_in0, p_out0 = self.darcy.well_pressures()
        self.dp_0 = p_in0 - p_out0
        lam_ref = p.krw_max / p.visc_water          # brine, initial state
        # shape factor of the domain, measured, not tabulated
        self.shape_factor = 2.0 * math.pi * lam_ref * self.dp_0 / rate
        self.pore_volume = p.porosidade * self.diag.domain_measure

        # --- maximum step from the local Courant number ---------------------
        # The dt_max of Params was calibrated for the uniform 1D mesh (CFL
        # ~0.7 with 1000 cells). On the unstructured mesh, refined near the
        # wells, the same cap would give a Courant number of order 50 in the
        # injector cells. The cap becomes COURANT_LOCAL times the smallest cell
        # residence time, unless the user already asked for a smaller cap.
        dt_loc = self.COURANT_LOCAL * self.local_time_scale()
        if dt_loc < self.p.dt_max:
            self.p = dataclasses.replace(
                self.p, dt_max=dt_loc, dt_init=min(self.p.dt_init, dt_loc),
                dt_min=min(self.p.dt_min, dt_loc))

    # Local Courant number allowed by the step cap. Transport is implicit, so
    # the limit is not one of stability but of front accuracy.
    COURANT_LOCAL = 2.0

    def local_time_scale(self) -> float:
        """Smallest cell residence time, min_K phi0 |K| / Q_K.

        Q_K is the total Darcy rate LEAVING cell K (sum of max(u.n, 0) over
        the faces of K, including the producer), with the current velocity of
        the mixed solver. With dt equal to this time, the Courant number of
        the most loaded cell is 1.
        """
        malha = self.darcy.velocity.function_space().mesh()
        dg0 = fd.FunctionSpace(malha, "DG", 0)
        w = fd.TestFunction(dg0)
        u, n = self.darcy.velocity, fd.FacetNormal(malha)
        sai = lambda lado: fd.max_value(fd.dot(u(lado), n(lado)), 0.0)
        forma = (sai("+") * w("+") + sai("-") * w("-")) * fd.dS \
            + fd.max_value(fd.dot(u, n), 0.0) * w * fd.ds
        q_sai = fd.assemble(forma).dat.data_ro
        vol = fd.assemble(w * fd.dx).dat.data_ro
        ativo = q_sai > 0.0
        if not np.any(ativo):
            raise RuntimeError("zero velocity: solve the pressure first")
        tau = float(np.min(self.p.porosidade * vol[ativo] / q_sai[ativo]))
        return float(malha.comm.allreduce(tau, op=_mpi_min()))

    # ------------------------------------------------------------------ flow
    def _update_flow(self) -> None:
        """Re-solve the pressure with the current damage (IMPES)."""
        if self.n_steps % self.pressure_every == 0:
            self.darcy.solve()

    # ------------------------------------------------------------------ time
    @property
    def pvi_scale(self) -> float:
        """Pore volumes injected per unit time."""
        return self.rate / self.pore_volume

    def advance_to_pvi(self, pvi: float) -> None:
        self.advance_to(pvi / self.pvi_scale)

    @property
    def pvi(self) -> float:
        """Pore volumes injected, on the five-spot scale."""
        return self.t * self.pvi_scale

    # ----------------------------------------------------------- observables
    def well(self) -> Dict[str, float]:
        """Well indicators (Rosa, Carvalho and Xavier, section 3.5).

        `skin` is the APPARENT skin, which a pressure test would measure: it
        includes the mobility change caused by the displacement itself.
        `skin_k` isolates the part due to the drop in absolute permeability,
        by comparison with a pressure field computed with the same mobility
        and no damage. `skin_mob` is the difference, negative while the CO2,
        more mobile than the brine it replaces, offsets part of the damage.
        """
        p_in, p_out = self.darcy.well_pressures()
        dp = p_in - p_out
        J = dp / self.dp_0
        s_ap = (J - 1.0) * self.shape_factor

        saida = {"p_inj": p_in, "p_prod": p_out, "dp": dp, "J": J,
                 "skin": s_ap, "II_ratio": 1.0 / J}
        if self._ref is not None:
            self._ref.solve()
            pr_in, pr_out = self._ref.well_pressures()
            dp_ref = pr_in - pr_out
            saida["skin_k"] = (dp - dp_ref) / self.dp_0 * self.shape_factor
            saida["skin_mob"] = (dp_ref / self.dp_0 - 1.0) * self.shape_factor
        q_in, q_out, q_wall = self.darcy.rates()
        saida.update({"q_in": q_in, "q_out": q_out, "q_wall": q_wall})
        return saida

    def observables(self) -> Dict[str, float]:
        obs = super().observables()
        obs["pvi"] = self.t * self.pvi_scale        # corrects the 1D scale
        obs.update(self.well())
        return obs

    # ------------------------------------------------------------- profiles
    def line_profile(self, n: int = 200, start=(0.0, 0.0), end=(1.0, 1.0),
                     names=("S_g", "Sa", "Sf", "kappa")) -> Dict[str, Any]:
        """Sample fields along the injector-producer diagonal.

        Reduces the 2D result to a profile comparable with that of the 1D
        model, which is the most direct way to check whether the two
        implementations tell the same physical story.
        """
        t = np.linspace(0.0, 1.0, n)
        pts = np.stack([start[0] + t * (end[0] - start[0]),
                        start[1] + t * (end[1] - start[1])], axis=1)
        # keep the end points off the well walls, where there is no mesh
        raio = 0.12
        dentro = ((np.hypot(pts[:, 0] - start[0], pts[:, 1] - start[1]) > raio)
                  & (np.hypot(pts[:, 0] - end[0], pts[:, 1] - end[1]) > raio))
        pts = pts[dentro]
        s = np.hypot(pts[:, 0] - start[0], pts[:, 1] - start[1])

        saida: Dict[str, Any] = {"s": s, "pontos": pts}
        for nome in names:
            f = fd.Function(self.V).interpolate(self.diag.expr[nome])
            saida[nome] = np.array([f.at(pt, tolerance=1e-8) for pt in pts])
        return saida


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------
class FiveSpotRecorder:
    """History in CSV and fields in VTK, including pressure and velocity."""

    def __init__(self, model: FiveSpotModel, outdir, prefix: str = "fivespot"):
        self.m = model
        self.dir = Path(outdir)
        self.dir.mkdir(parents=True, exist_ok=True)
        self.prefix = prefix
        self.rows = []
        self._vtk = fd.VTKFile(str(self.dir / f"{prefix}_campos.pvd"))
        self._funcs = {chave: fd.Function(model.V, name=rotulo)
                       for chave, rotulo in VTK_FIELDS}
        self._vel = fd.Function(
            fd.VectorFunctionSpace(model.mesh, "DG", 0), name="velocidade")
        model.p.to_json(self.dir / f"{prefix}_params.json")

    def sample(self) -> Dict[str, float]:
        obs = self.m.observables()
        self.rows.append([obs.get(c, float("nan")) for c in CSV_COLUMNS])
        for chave, fn in self._funcs.items():
            fn.interpolate(self.m.diag.expr[chave])
        self._vel.interpolate(self.m.darcy.velocity)
        self._vtk.write(*self._funcs.values(), self._vel,
                        self.m.darcy.pressure, time=obs["t"])
        return obs

    def close(self) -> Dict[str, Path]:
        import csv

        caminhos = {"csv": self.dir / f"{self.prefix}_historico.csv",
                    "vtk": self.dir / f"{self.prefix}_campos.pvd",
                    "params": self.dir / f"{self.prefix}_params.json"}
        with open(caminhos["csv"], "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(CSV_COLUMNS)
            w.writerows(self.rows)
        caminhos["skin"] = self.dir / f"{self.prefix}_skin.png"
        plot_history(self.rows, caminhos["skin"])
        return caminhos


def plot_history(rows, path) -> None:
    """Skin, impedance and injectivity index versus PVI."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(rows) < 2:
        return
    arr = np.asarray(rows, dtype=float)
    col = {c: i for i, c in enumerate(CSV_COLUMNS)}
    pvi = arr[:, col["pvi"]]

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(pvi, arr[:, col["skin"]], "o-", ms=3, label="apparent $s$")
    if not np.all(np.isnan(arr[:, col["skin_k"]])):
        ax[0].plot(pvi, arr[:, col["skin_k"]], "s--", ms=3,
                   label="permeability $s$")
        ax[0].plot(pvi, arr[:, col["skin_mob"]], "^:", ms=3,
                   label="mobility $s$")
    ax[0].axhline(0.0, color="gray", lw=0.8)
    ax[0].set_xlabel("PVI"); ax[0].set_ylabel("skin factor $s$")
    ax[0].legend(fontsize=9); ax[0].grid(alpha=0.3)
    ax[0].set_title("Skin at the injector (quarter five-spot)")

    axb = ax[1].twinx()
    l1 = ax[1].plot(pvi, arr[:, col["II_ratio"]], "o-", ms=3, color="tab:red",
                    label="$II/II_0$")
    l2 = axb.plot(pvi, arr[:, col["k_glob"]], "s--", ms=3, color="tab:blue",
                  label="$K_{glob}/k_0$")
    ax[1].set_xlabel("PVI"); ax[1].set_ylabel("$II/II_0$", color="tab:red")
    axb.set_ylabel("$K_{glob}/k_0$", color="tab:blue")
    ax[1].grid(alpha=0.3)
    ax[1].legend(l1 + l2, [ln.get_label() for ln in l1 + l2], fontsize=9)
    ax[1].set_title("Injectivity and global damage")

    fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


# ---------------------------------------------------------------------------
def run(p: Params, mesh_path, t_end_pvi: float = 0.2, sample_pvi: float = 0.02,
        outdir="resultados_fivespot", prefix: str = "fivespot",
        rate: float = 1.0, well_radius: float = 0.1,
        inlet_center=(0.0, 0.0), pressure_every: int = 1,
        reference_skin: bool = True, echo: bool = True) -> FiveSpotModel:
    """Run a complete case and write the outputs."""
    m = FiveSpotModel(p, mesh_path, rate=rate, well_radius=well_radius,
                      inlet_center=inlet_center,
                      pressure_every=pressure_every,
                      reference_skin=reference_skin)
    if echo:
        print(f"[mesh  ] {m.mesh.num_cells()} cells | area "
              f"{m.diag.domain_measure:.5f} | pore volume "
              f"{m.pore_volume:.5f}")
        q_in, q_out, q_wall = m.darcy.rates()
        print(f"[darcy ] injected rate {q_in:.10f} | produced {q_out:.10f} "
              f"| wall {q_wall:+.2e}")
        print(f"[well  ] dp_0 {m.dp_0:.5f} | shape factor "
              f"{m.shape_factor:.4f} (2 pi lam dp_0 / Q)")

    rec = FiveSpotRecorder(m, outdir, prefix=prefix)
    obs = rec.sample()
    n_amostras = max(1, int(round(t_end_pvi / sample_pvi)))
    for i in range(1, n_amostras + 1):
        m.advance_to_pvi(min(i * sample_pvi, t_end_pvi))
        obs = rec.sample()
        if echo:
            print(f"  PVI {obs['pvi']:7.4f} | dp {obs['dp']:8.4f} | "
                  f"J {obs['J']:7.4f} | s {obs['skin']:8.3f} | "
                  f"II/II0 {obs['II_ratio']:7.4f} | "
                  f"K_glob {obs['k_glob']:7.4f} | steps {m.n_steps:5d}")

    caminhos = rec.close()
    if echo:
        print(f"\n[balance] salt {obs['salt_err']:+.2e} | "
              f"fines {obs['fines_err']:+.2e} | water {obs['water_err']:+.2e}")
        if "skin_k" in obs:
            print(f"[skin   ] apparent {obs['skin']:.3f} = permeability "
                  f"{obs['skin_k']:.3f} + mobility {obs['skin_mob']:.3f}")
        for nome, caminho in caminhos.items():
            print(f"[output ] {nome:7s} {caminho}")
    return m
