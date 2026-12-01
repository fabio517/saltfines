"""Quarto de five-spot: o mesmo modelo, agora em duas dimensoes.

A fisica de `equations.py` nao muda. O que muda e o escoamento: em vez de uma
velocidade prescrita e uniforme, a velocidade vem de um solver de Darcy misto
que enxerga o dano. Isso fecha o acoplamento que o modelo 1D nao tinha: o sal e
os finos retidos reduzem a permeabilidade, a permeabilidade redistribui a
velocidade, e a velocidade redistribui o dano.

O ganho pratico e o observavel. Em 1D o skin precisava ser lido sobre um anel
por um mapeamento de Hawkins; aqui a pressao no injetor E o dado, e o skin sai
da definicao de van Everdingen sem intermediarios:

    s = 2 pi k0 lambda_ref (dp - dp_0) / Q = (J - 1) G ,   J = dp(t)/dp_0

com o fator de forma G = 2 pi lambda_ref dp_0 / Q MEDIDO no estado inicial, e
nao tirado de uma formula de padrao de cinco pocos, que vale para outra
geometria de simetria.

Acoplamento no tempo: IMPES. A pressao e resolvida com o estado do inicio do
passo e o transporte e implicito com essa velocidade congelada. A alternativa
totalmente implicita acoplaria pressao e nove campos de transporte no mesmo
Newton, o que nao se justifica enquanto o passo estiver limitado pela cinetica.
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

# Marcadores do gerador de malha `exemplos/fivespot_mesh_generator.py` (a malha
# gerada esta em `exemplos/fivespot.msh`).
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
    """Modelo de dano acoplado num quarto de five-spot.

        m = FiveSpotModel(Params.legado(), "fivespot.msh")
        m.advance_to_pvi(0.2)
        print(m.observables()["skin"])

    O exemplo usa o caso legado. Com o `c_w` fisico do caso padrao, a secagem
    junto ao injetor e lenta: a 0.2-0.3 PVI o anel seco ainda e mais fino que
    a celula media da malha de 1796 celulas, e quase nao ha dano por sal.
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

        # A velocidade e uma Function ja existente (ainda nula); o residuo
        # guarda a referencia e passa a ver os valores assim que a pressao for
        # resolvida abaixo.
        super().__init__(p, mesh=malha, flow=self.darcy.as_flow())

        # Mobilidade total do meio: k0 kappa lambda_t, com k0 = 1 na
        # normalizacao adotada. As duas parcelas sao expressoes do estado do
        # transporte, e e por elas que o dano realimenta o escoamento.
        self.darcy.build(self.diag.kappa * self.state.lam_t)
        self.darcy.solve()

        # Solver de referencia sem dano (kappa = 1), usado para separar o que
        # no skin vem da permeabilidade absoluta e o que vem da mobilidade.
        self._ref: Optional[MixedDarcy] = None
        if reference_skin:
            self._ref = MixedDarcy(malha, rate, well_radius,
                                   inlet_id=INJECTOR, outlet_id=PRODUCER,
                                   wall_id=WALL, inlet_center=inlet_center)
            self._ref.build(self.state.lam_t)
            self._ref.solve()

        # --- referencias do estado inicial ---------------------------------
        p_in0, p_out0 = self.darcy.well_pressures()
        self.dp_0 = p_in0 - p_out0
        lam_ref = p.krw_max / p.visc_water          # salmoura, estado inicial
        # fator de forma do dominio, medido e nao tabelado
        self.shape_factor = 2.0 * math.pi * lam_ref * self.dp_0 / rate
        self.pore_volume = p.porosidade * self.diag.domain_measure

        # --- passo maximo pelo Courant local --------------------------------
        # O dt_max de Params foi calibrado para a malha 1D uniforme (CFL ~0.7
        # com 1000 celulas). Na malha nao estruturada, refinada junto aos
        # pocos, o mesmo teto daria Courant da ordem de 50 nas celulas do
        # injetor. O teto passa a ser COURANT_LOCAL vezes o menor tempo de
        # residencia de celula, salvo se o usuario ja pediu um teto menor.
        dt_loc = self.COURANT_LOCAL * self.local_time_scale()
        if dt_loc < self.p.dt_max:
            self.p = dataclasses.replace(
                self.p, dt_max=dt_loc, dt_init=min(self.p.dt_init, dt_loc),
                dt_min=min(self.p.dt_min, dt_loc))

    # Courant local admitido no teto do passo. O transporte e implicito, entao
    # o limite nao e de estabilidade, e sim de precisao da frente.
    COURANT_LOCAL = 2.0

    def local_time_scale(self) -> float:
        """Menor tempo de residencia de celula, min_K phi0 |K| / Q_K.

        Q_K e a vazao de Darcy total que SAI da celula K (soma de max(u.n, 0)
        sobre as faces de K, incluindo o produtor), com a velocidade corrente
        do solver misto. Com dt igual a esse tempo, o Courant da celula mais
        solicitada vale 1.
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
            raise RuntimeError("velocidade nula: resolva a pressao antes")
        tau = float(np.min(self.p.porosidade * vol[ativo] / q_sai[ativo]))
        return float(malha.comm.allreduce(tau, op=_mpi_min()))

    # ------------------------------------------------------------ escoamento
    def _update_flow(self) -> None:
        """Reresolve a pressao com o dano corrente (IMPES)."""
        if self.n_steps % self.pressure_every == 0:
            self.darcy.solve()

    # ------------------------------------------------------------------ tempo
    @property
    def pvi_scale(self) -> float:
        """Volumes porosos injetados por unidade de tempo."""
        return self.rate / self.pore_volume

    def advance_to_pvi(self, pvi: float) -> None:
        self.advance_to(pvi / self.pvi_scale)

    @property
    def pvi(self) -> float:
        """Volumes porosos injetados, na escala do five-spot."""
        return self.t * self.pvi_scale

    # ------------------------------------------------------------ observaveis
    def well(self) -> Dict[str, float]:
        """Indicadores de poco (Rosa, Carvalho e Xavier, secao 3.5).

        `skin` e o skin APARENTE, que um teste de pressao mediria: inclui a
        mudanca de mobilidade causada pelo proprio deslocamento. `skin_k` isola
        a parcela devida a queda de permeabilidade absoluta, comparando com um
        campo de pressao calculado com a mesma mobilidade e sem dano.
        `skin_mob` e a diferenca, negativa enquanto o CO2, mais movel que a
        salmoura que substitui, compensa parte do dano.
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
        obs["pvi"] = self.t * self.pvi_scale        # corrige a escala 1D
        obs.update(self.well())
        return obs

    # -------------------------------------------------------------- perfis
    def line_profile(self, n: int = 200, start=(0.0, 0.0), end=(1.0, 1.0),
                     names=("S_g", "Sa", "Sf", "kappa")) -> Dict[str, Any]:
        """Amostra campos ao longo da diagonal injetor-produtor.

        Reduz o resultado 2D a um perfil comparavel com o do modelo 1D, que e a
        forma mais direta de conferir se as duas implementacoes contam a mesma
        historia fisica.
        """
        t = np.linspace(0.0, 1.0, n)
        pts = np.stack([start[0] + t * (end[0] - start[0]),
                        start[1] + t * (end[1] - start[1])], axis=1)
        # afasta os extremos das paredes dos pocos, onde nao ha malha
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
# Saidas
# ---------------------------------------------------------------------------
class FiveSpotRecorder:
    """Historico em CSV e campos em VTK, incluindo pressao e velocidade."""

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
    """Skin, impedancia e indice de injetividade contra PVI."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(rows) < 2:
        return
    arr = np.asarray(rows, dtype=float)
    col = {c: i for i, c in enumerate(CSV_COLUMNS)}
    pvi = arr[:, col["pvi"]]

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(pvi, arr[:, col["skin"]], "o-", ms=3, label="$s$ aparente")
    if not np.all(np.isnan(arr[:, col["skin_k"]])):
        ax[0].plot(pvi, arr[:, col["skin_k"]], "s--", ms=3,
                   label="$s$ da permeabilidade")
        ax[0].plot(pvi, arr[:, col["skin_mob"]], "^:", ms=3,
                   label="$s$ da mobilidade")
    ax[0].axhline(0.0, color="gray", lw=0.8)
    ax[0].set_xlabel("PVI"); ax[0].set_ylabel("fator de pelicula $s$")
    ax[0].legend(fontsize=9); ax[0].grid(alpha=0.3)
    ax[0].set_title("Skin no injetor (quarto de five-spot)")

    axb = ax[1].twinx()
    l1 = ax[1].plot(pvi, arr[:, col["II_ratio"]], "o-", ms=3, color="tab:red",
                    label="$II/II_0$")
    l2 = axb.plot(pvi, arr[:, col["k_glob"]], "s--", ms=3, color="tab:blue",
                  label="$K_{glob}/k_0$")
    ax[1].set_xlabel("PVI"); ax[1].set_ylabel("$II/II_0$", color="tab:red")
    axb.set_ylabel("$K_{glob}/k_0$", color="tab:blue")
    ax[1].grid(alpha=0.3)
    ax[1].legend(l1 + l2, [ln.get_label() for ln in l1 + l2], fontsize=9)
    ax[1].set_title("Injetividade e dano global")

    fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


# ---------------------------------------------------------------------------
def run(p: Params, mesh_path, t_end_pvi: float = 0.2, sample_pvi: float = 0.02,
        outdir="resultados_fivespot", prefix: str = "fivespot",
        rate: float = 1.0, well_radius: float = 0.1,
        inlet_center=(0.0, 0.0), pressure_every: int = 1,
        reference_skin: bool = True, echo: bool = True) -> FiveSpotModel:
    """Roda um caso completo e grava as saidas."""
    m = FiveSpotModel(p, mesh_path, rate=rate, well_radius=well_radius,
                      inlet_center=inlet_center,
                      pressure_every=pressure_every,
                      reference_skin=reference_skin)
    if echo:
        print(f"[malha ] {m.mesh.num_cells()} celulas | area "
              f"{m.diag.domain_measure:.5f} | volume poroso "
              f"{m.pore_volume:.5f}")
        q_in, q_out, q_wall = m.darcy.rates()
        print(f"[darcy ] vazao injetada {q_in:.10f} | produzida {q_out:.10f} "
              f"| parede {q_wall:+.2e}")
        print(f"[poco  ] dp_0 {m.dp_0:.5f} | fator de forma "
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
                  f"K_glob {obs['k_glob']:7.4f} | passos {m.n_steps:5d}")

    caminhos = rec.close()
    if echo:
        print(f"\n[balanco] sal {obs['salt_err']:+.2e} | "
              f"finos {obs['fines_err']:+.2e} | agua {obs['water_err']:+.2e}")
        if "skin_k" in obs:
            print(f"[skin   ] aparente {obs['skin']:.3f} = permeabilidade "
                  f"{obs['skin_k']:.3f} + mobilidade {obs['skin_mob']:.3f}")
        for nome, caminho in caminhos.items():
            print(f"[saida  ] {nome:7s} {caminho}")
    return m
