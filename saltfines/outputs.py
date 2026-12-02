"""Outputs: CSV, VTK, figures and the record of the case.

No other module writes files. Concentrating the writing here keeps the physics
free of side effects and makes it trivial to run the model inside a campaign,
where nothing should go to disk.
"""

import csv
import math
from pathlib import Path
from typing import Dict, Iterable, List, Sequence

import firedrake as fd
import matplotlib
matplotlib.use("Agg")                      # no display: mandatory in batch runs
import matplotlib.pyplot as plt
import numpy as np

from .model import Model

# History columns. The order is that of the file; `u_ratio` and `p_ratio`
# (relative rate and well overpressure) were appended at the end, so as not to
# shift the columns for those who read the history by position.
CSV_COLUMNS = ("t", "pvi", "k_glob", "J", "skin_k", "skin_ap", "RD", "RP",
               "FD", "IP_ratio", "salt_err", "fines_err", "water_err",
               "u_ratio", "p_ratio")

# Fields written to VTK, with the labels that appear in ParaView.
VTK_FIELDS = (("S_g", "Saturacao_gas"), ("S_l", "Saturacao_liquido"),
              ("omega", "Salinidade_omega"), ("A", "Sal_suspenso"),
              ("Sa", "Sal_retido"), ("P", "Finos_suspensos"),
              ("Sf", "Finos_retidos"), ("N", "Finos_aderidos"),
              ("M", "Mineral_dissolvido"), ("phi", "Porosidade"),
              ("kappa", "k_sobre_k0"))


class Recorder:
    """Accumulate the history and write everything at the end.

    Also writes `params.json`: without the case next to the results, no
    reproduction is possible weeks later.
    """

    def __init__(self, model: Model, outdir, prefix: str = "v3"):
        self.m = model
        self.dir = Path(outdir)
        self.dir.mkdir(parents=True, exist_ok=True)
        self.prefix = prefix
        self.rows: List[List[float]] = []

        self._vtk = fd.VTKFile(str(self.dir / f"{prefix}_campos.pvd"))
        self._funcs = {chave: fd.Function(model.V, name=rotulo)
                       for chave, rotulo in VTK_FIELDS}
        model.p.to_json(self.dir / f"{prefix}_params.json")

    def sample(self) -> Dict[str, float]:
        """Record the current instant and return the observables."""
        obs = self.m.observables()
        self.rows.append([obs[c] for c in CSV_COLUMNS])
        for chave, fn in self._funcs.items():
            fn.interpolate(self.m.diag.expr[chave])
        self._vtk.write(*self._funcs.values(), time=obs["t"])
        return obs

    def close(self) -> Dict[str, Path]:
        """Write CSV and figures. Return the paths produced."""
        caminhos = {
            "csv": self.dir / f"{self.prefix}_historico.csv",
            "perfis": self.dir / f"{self.prefix}_perfis.png",
            "skin": self.dir / f"{self.prefix}_skin.png",
            "vtk": self.dir / f"{self.prefix}_campos.pvd",
            "params": self.dir / f"{self.prefix}_params.json",
        }
        with open(caminhos["csv"], "w", newline="", encoding="utf-8") as fh:
            escritor = csv.writer(fh)
            escritor.writerow(CSV_COLUMNS)
            escritor.writerows(self.rows)
        plot_profiles(self.m, caminhos["perfis"])
        plot_history(self.rows, caminhos["skin"])
        return caminhos


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _auto_scale(v: np.ndarray, alvo: float = 0.04):
    """Power of ten that brings the peak of the curve close to `alvo`.

    The four solid fields differ by orders of magnitude (retained ~1e-2,
    suspended ~1e-4). Without a factor per curve, the three smaller ones
    vanish against the largest and the panel conveys nothing.
    """
    pico = float(np.max(np.abs(v))) if v.size else 0.0
    if pico <= 0.0:
        return 1.0, ""
    e = max(0, -int(math.floor(math.log10(pico / alvo))))
    return 10.0 ** e, "" if e == 0 else rf"$10^{{{e}}}\,$"


def plot_profiles(m: Model, path) -> None:
    """Three panels: phases, solids and properties of the medium."""
    g = m.profile("S_g", "S_l", "omega", "A", "Sa", "P", "Sf", "phi", "kappa")
    x = g["x"]
    fig, ax = plt.subplots(3, 1, figsize=(8, 11), sharex=True)

    ax[0].plot(x, g["S_g"], label=r"$S_g$")
    ax[0].plot(x, g["S_l"], label=r"$S_\ell$")
    ax[0].plot(x, g["omega"],
               label=r"$\omega$ (capped at 1 in the dry-out zone)")
    ax[0].axhline(m.p.c_s, color="k", ls=":", lw=1, label=r"$c_s$")
    ax[0].set_ylabel("saturations / salinity")
    ax[0].set_ylim(-0.02, 1.02)
    ax[0].legend(fontsize=8)
    ax[0].grid(alpha=0.3)
    ax[0].set_title(f"kinetic salt, PVI = {m.pvi:.3f}, "
                    f"{m.p.mesh_cells} cells")

    solidos = (("Sa", r"\sigma_s$ retained salt", "tab:orange"),
               ("A", r"A$ suspended salt", "tab:blue"),
               ("Sf", r"\sigma_f$ retained fines", "tab:red"),
               ("P", r"P$ suspended fines", "tab:green"))
    for chave, rotulo, cor in solidos:
        fator, prefixo = _auto_scale(g[chave])
        ax[1].plot(x, fator * g[chave], color=cor,
                   label=prefixo + "$" + rotulo)
    ax[1].set_ylabel("solids (per bulk volume)")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3)

    ax2 = ax[2].twinx()
    l1 = ax[2].plot(x, g["phi"], color="tab:green", label=r"$\phi$")
    ax[2].axhline(m.p.porosidade, color="gray", ls=":", lw=1)
    l2 = ax2.semilogy(x, np.maximum(g["kappa"], 1e-6), color="tab:blue",
                      label=r"$k/k_0$")
    ax[2].set_xlabel("x")
    ax[2].set_ylabel(r"$\phi$", color="tab:green")
    ax2.set_ylabel(r"$k/k_0$", color="tab:blue")
    ax[2].grid(alpha=0.3)
    ax[2].legend(l1 + l2, [ln.get_label() for ln in l1 + l2], fontsize=8)

    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_history(rows: Sequence[Sequence[float]], path) -> None:
    """Skin and global damage against PVI."""
    if len(rows) < 2:
        return
    arr = np.asarray(rows, dtype=float)
    col = {c: i for i, c in enumerate(CSV_COLUMNS)}
    pvi = arr[:, col["pvi"]]

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(pvi, arr[:, col["skin_k"]], "o-", ms=3, label=r"$s$ (absolute permeability)")
    ax[0].plot(pvi, arr[:, col["skin_ap"]], "s--", ms=3,
               label=r"$s$ apparent (with $k_r$)")
    ax[0].set_xlabel("PVI")
    ax[0].set_ylabel("skin factor $s$")
    ax[0].legend(fontsize=9)
    ax[0].grid(alpha=0.3)
    ax[0].set_title("Skin at the injector")

    axb = ax[1].twinx()
    l1 = ax[1].plot(pvi, arr[:, col["RD"]], "o-", ms=3, color="tab:red",
                    label=r"$RD$ (damage ratio)")
    l2 = axb.plot(pvi, arr[:, col["k_glob"]], "s--", ms=3, color="tab:blue",
                  label=r"$K_{glob}/k_0$")
    ax[1].set_xlabel("PVI")
    ax[1].set_ylabel(r"$RD$", color="tab:red")
    axb.set_ylabel(r"$K_{glob}/k_0$", color="tab:blue")
    ax[1].grid(alpha=0.3)
    ax[1].legend(l1 + l2, [ln.get_label() for ln in l1 + l2], fontsize=9)
    ax[1].set_title("Global damage and injectivity")

    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
