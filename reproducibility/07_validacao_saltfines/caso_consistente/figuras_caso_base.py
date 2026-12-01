# -*- coding: utf-8 -*-
"""Figuras da Secao 3.3 da dissertacao para o caso base consistente (TC-B, o caso padrao do saltfines).

Substituem as figuras do caso base declarado (S0) de thesis/visuals/plots/base_case.py, cujo estilo
(Times, matematica STIX, 160 mm, cores das regioes da Figura 2.2) e importado daquele modulo, de modo
que as figuras novas e as antigas tem a mesma aparencia. Os dados sao as rodadas de roda_tc.py:

  base-case-tc-profiles.pdf      TC-B em PVI = 10, 1000 celulas (resultados/TC-B.npz): (a, b) saturacoes
                                 e omega/c_s; (c, d) solidos retidos e em suspensao; (e, f) phi e k/k0.
                                 Coluna da esquerda x <= 8, da direita o dominio inteiro.
  base-case-tc-displacement.pdf  etapa de deslocamento, dominio inteiro, PVI 0,04 a 0,24
                                 (resultados/BC-hist_N1000.npz): (a) S_g; (b) finos em suspensao e retidos.
  base-case-tc-skin.pdf          historico dos indicadores, PVI 0,02 a 10 em escala log
                                 (resultados/BC-hist_N1000.json): (a) s e s_ap; (b) RD e K_glob/k0.

Cada figura confere por assercao os numeros que o texto cita, de modo que uma mudanca nos dados
interrompe a geracao em vez de produzir uma figura que contradiga o texto.

Uso:
    PY=python3
    $PY figuras_caso_base.py                      # grava em thesis/Figures, PNG de conferencia em resultados/
    $PY figuras_caso_base.py --historico TC-B_V12L_N400 --sem-assercoes   # teste com a rodada de 400 celulas
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import importlib.util
import json
import os
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
TESE = Path(str(RP.THESIS))
PVI = 30.0                                    # t -> PVI no dominio de L = 100: u/(phi0 L) = 1/30

_spec = importlib.util.spec_from_file_location("base_case", TESE / "visuals" / "plots" / "base_case.py")
bc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc)
INK, INK2, MUTED, GRID, COR, REGIAO, LARGURA = bc.INK, bc.INK2, bc.MUTED, bc.GRID, bc.COR, bc.REGIAO, bc.LARGURA
TRACO = (0, (5, 1.6))
CHECA = True


def checa(cond, *info):
    if CHECA:
        assert cond, info


def carrega(rid):
    j = json.load(open(RES / f"{rid}.json", encoding="utf-8"))
    z = np.load(RES / f"{rid}.npz")
    return j, {k: z[k] for k in z.files}


def perfil(d, i):
    return {n[2:]: d[n][i] for n in d if n.startswith("p_")}


def indice(d, pvi):
    a = d["amostra_t"] / PVI
    i = int(np.argmin(np.abs(a - pvi)))
    assert abs(a[i] - pvi) < 1e-9, (a[i], pvi)
    return i


def x_D(x, Sl):
    """Cruzamento de S_l = 0,30 a partir da entrada (criterio da tese)."""
    k = int(np.argmax(Sl >= 0.30))
    return float(x[k - 1] + (0.30 - Sl[k - 1]) * (x[k] - x[k - 1]) / (Sl[k] - Sl[k - 1]))


def faixas(ax, xD, xmax):
    """Zona seca e regiao bifasica; em PVI = 10 o gas ocupa o dominio inteiro e nao ha salmoura intacta."""
    ax.axvspan(0, xD, color=REGIAO["dry"], alpha=0.55, lw=0, zorder=0)
    ax.axvspan(xD, xmax, color=REGIAO["bank"], alpha=0.55, lw=0, zorder=0)
    ax.axvline(xD, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)


# ---------------------------------------------------------------------------------------------------------------
def figura_perfis(plt, saida):
    from matplotlib.ticker import LogLocator, NullFormatter
    j, d = carrega("TC-B")
    p = j["params"]
    i = indice(d, 10.0)
    P, x = perfil(d, i), d["x"]
    xD = x_D(x, P["S_l"])
    cs, om0, phi0 = p["c_s"], p["omega_0"], p["porosidade"]
    seco = x < xD
    # o que a Secao 3.3 cita deste perfil
    checa(abs(xD - 3.22) < 0.005, xD)
    checa(P["S_g"].min() > 0.34, P["S_g"].min())                       # gas no dominio inteiro
    checa(abs(P["Sa"].max() - 0.0125) < 1e-4 and abs(np.median(P["Sa"][(x >= 1) & (x <= xD - 1)]) - 0.01117) < 2e-5)
    checa(P["A"].max() < 1e-7 and P["P"].max() < 2e-4, P["A"].max(), P["P"].max())
    checa(abs(P["Sf"].max() - 0.0346) < 1e-4 and abs(x[np.argmax(P["Sf"])] - 3.15) < 1e-9)
    checa(abs(np.interp(8.0, x, P["Sf"]) - 0.0179) < 1e-4 and abs(P["Sf"][-1] - 0.0141) < 1e-4)
    checa(abs(P["phi"].min() - 0.2567) < 1e-4 and abs(P["phi"].max() - 0.2920) < 1e-4 and P["phi"].max() < phi0)
    checa(abs(P["kappa"].min() - 0.0190) < 1e-4 and abs(P["kappa"][0] - 0.0573) < 1e-4
          and abs(P["kappa"][-1] - 0.1119) < 1e-4, P["kappa"].min(), P["kappa"][0], P["kappa"][-1])
    bif = P["S_l"] > 0.05
    om = np.where(P["S_l"] > 0.01, P["omega"], np.nan) / cs           # omega so existe onde ha salmoura
    checa(abs(np.nanmax(np.where(bif, om, np.nan)) - 0.672) < 1e-3)
    checa(abs(P["S_l"][-1] - 0.6594) < 1e-4 and abs(P["S_l"][x > xD + 0.5].min() - 0.5647) < 1e-4)

    fig, axs = plt.subplots(3, 2, figsize=(LARGURA, 4.95), sharex="col",
                            gridspec_kw={"width_ratios": [1.0, 2.25], "hspace": 0.10, "wspace": 0.28,
                                         "left": 0.075, "right": 0.915, "top": 0.925, "bottom": 0.085})
    xlim = [(0.0, 8.0), (0.0, 100.0)]
    for c in range(2):
        a0, a1, a2 = axs[0, c], axs[1, c], axs[2, c]
        for ax in (a0, a1, a2):
            faixas(ax, xD, 100.0)
            ax.set_xlim(*xlim[c])
            ax.grid(color=GRID, lw=0.5, zorder=0.5)
            ax.set_axisbelow(True)
        # saturacoes e salinidade relativa a solubilidade
        a0.plot(x, P["S_g"], color=COR["gas"], label=r"$S_g$", zorder=3)
        a0.plot(x, P["S_l"], color=COR["brine"], label=r"$S_\ell$", zorder=3)
        a0.plot(x, om, color=COR["salt"], ls=TRACO, label=r"$\omega/c_s$", zorder=3)
        a0.axhline(om0 / cs, color=COR["salt"], lw=0.7, ls=":", zorder=2)
        a0.set_ylim(-0.03, 1.13)
        a0.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        # solidos: retidos por volume total (cheio), em suspensao por volume poroso (tracejado)
        a1.plot(x, P["Sa"], color=COR["salt"], label=r"$\sigma_s$", zorder=3)
        a1.plot(x, P["A"], color=COR["salt"], ls=TRACO, label=r"$A$", zorder=3)
        a1.plot(x, P["Sf"], color=COR["fines"], label=r"$\sigma_f$", zorder=3)
        a1.plot(x, P["P"], color=COR["fines"], ls=TRACO, label=r"$c_f$", zorder=3)
        a1.set_ylim(-0.0015, 0.0465)
        # porosidade e permeabilidade (eixo log a direita)
        a2.plot(x, P["phi"], color=COR["phi"], label=r"$\phi$", zorder=3)
        a2.axhline(phi0, color=COR["phi"], lw=0.6, ls=":", zorder=2)
        a2.set_ylim(0.250, 0.306)
        b2 = a2.twinx()
        b2.semilogy(x, P["kappa"], color=COR["k"], lw=1.0, label=r"$k/k_0$", zorder=3)
        b2.set_ylim(0.01, 1.6)
        b2.yaxis.set_major_locator(LogLocator(base=10, numticks=4))
        b2.yaxis.set_minor_formatter(NullFormatter())
        b2.tick_params(axis="y", colors=INK2, labelsize=7.5)
        b2.spines["top"].set_visible(False)
        b2.spines["right"].set_color(MUTED)
        if c == 1:
            b2.set_ylabel(r"$k/k_0$", labelpad=2)
        else:
            b2.set_yticklabels([])
        a2.set_xlabel(r"$x$")
        for ax in (a0, a1, a2):
            ax.spines["top"].set_visible(False)
            if c == 1:
                ax.spines["right"].set_visible(False)
        if c == 0:
            a0.set_ylabel("saturation, salinity")
            a1.set_ylabel("volume fraction")
            a2.set_ylabel(r"$\phi$")
        else:
            for ax in (a0, a1, a2):
                ax.set_yticklabels([])
            a0.legend(loc="center right", bbox_to_anchor=(1.0, 0.80), ncol=3, handlelength=2.0, columnspacing=1.0)
            a0.text(99.5, om0 / cs - 0.012, r"$\omega_0/c_s$", color=COR["salt"], fontsize=7.5, ha="right", va="top")
            a1.legend(loc="upper center", ncol=4, handlelength=2.0, columnspacing=1.0)
            h1, l1 = a2.get_legend_handles_labels()
            h2, l2 = b2.get_legend_handles_labels()
            a2.legend(h1 + h2, l1 + l2, loc="lower right", ncol=2, handlelength=2.0, columnspacing=1.0)
        a0.text(xD, 1.015, r"$x_D$", ha="center", va="bottom", fontsize=8.0, color=INK,
                transform=a0.get_xaxis_transform())
    axs[0, 0].set_title(r"Near the well, $x \leq 8$", loc="left", fontweight="bold", pad=13)
    axs[0, 1].set_title("Whole domain", loc="left", fontweight="bold", pad=13)
    for ax, s in zip(axs.flat, ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)")):
        bc.letra(ax, s)
    fig.savefig(saida / "base-case-tc-profiles.pdf")
    fig.savefig(RES / "base-case-tc-profiles.png", dpi=220)
    plt.close(fig)
    return dict(xD=xD)


# ---------------------------------------------------------------------------------------------------------------
def figura_deslocamento(plt, saida, rid):
    j, d = carrega(rid)
    x = d["x"]
    instantes = (0.04, 0.08, 0.12, 0.16, 0.20, 0.24)
    tons = plt.get_cmap("Greys")(np.linspace(0.38, 0.95, len(instantes)))
    fig, axs = plt.subplots(1, 2, figsize=(LARGURA, 2.35),
                            gridspec_kw={"wspace": 0.24, "left": 0.075, "right": 0.985, "top": 0.89,
                                         "bottom": 0.17})
    a, b = axs
    frentes = []
    for pvi, cor in zip(instantes, tons):
        P = perfil(d, indice(d, pvi))
        com_gas = np.flatnonzero(P["S_g"] > 1e-6)
        frentes.append(float(x[com_gas[-1]]))
        a.plot(x, P["S_g"], color=cor, lw=1.0)
        a.text(frentes[-1], 0.475, f"PVI {pvi:.2f}" if pvi == instantes[0] else f"{pvi:.2f}", ha="center",
               va="bottom", fontsize=6.8, color=INK2)
        b.plot(x, P["P"], color=COR["fines"], ls=TRACO, lw=0.9, alpha=0.35 + 0.65 * (pvi / instantes[-1]))
        b.plot(x, P["Sf"], color=cor, lw=1.0)
    if rid == "BC-hist_N1000":
        Pm = perfil(d, indice(d, 0.12))
        # choque a cerca de 400 comprimentos por PVI; pulso de finos de altura quase constante
        checa(abs(frentes[2] - 48.65) < 0.051 and abs(frentes[-1] - 96.65) < 0.051, frentes)
        checa(abs(Pm["P"].max() - 0.0237) < 2e-4, Pm["P"].max())
        Pf = perfil(d, indice(d, 0.24))
        checa(abs(Pf["Sf"].max() - 0.0124) < 1e-4, Pf["Sf"].max())
    a.set_ylabel(r"gas saturation $S_g$")
    a.set_ylim(0, 0.52)
    b.set_ylabel("volume fraction")
    b.set_ylim(0, 0.033)
    from matplotlib.lines import Line2D
    b.legend([Line2D([], [], color=COR["fines"], ls=TRACO, lw=0.9), Line2D([], [], color=INK, lw=1.0)],
             [r"$c_f$, suspended (per pore volume)", r"$\sigma_f$, retained (per bulk volume)"],
             loc="upper right", handlelength=2.2)
    a.set_title("(a) Gas saturation", loc="left", fontweight="bold")
    b.set_title("(b) Fines in suspension and retained", loc="left", fontweight="bold")
    for ax in (a, b):
        ax.set_xlabel(r"$x$")
        ax.set_xlim(0, 100)
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.savefig(saida / "base-case-tc-displacement.pdf")
    fig.savefig(RES / "base-case-tc-displacement.png", dpi=220)
    plt.close(fig)
    return dict(frentes=frentes)


# ---------------------------------------------------------------------------------------------------------------
def figura_skin(plt, saida, rid):
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
    j, d = carrega(rid)
    H = {k: np.array([a[k] for a in j["amostras"]]) for k in ("pvi_100", "skin_k", "skin_ap", "RD", "k_glob")}
    pvi = H["pvi_100"]
    i = int(np.argmin(np.abs(pvi - 10.0)))
    # valores da Tabela de observaveis (PVI = 10)
    if rid == "BC-hist_N1000":
        checa(abs(H["skin_k"][i] - 78.86) < 0.01 and abs(H["skin_ap"][i] - 3.219) < 1e-3)
        checa(abs(H["RD"][i] - 11.15) < 0.01 and abs(H["k_glob"][i] - 0.0927) < 1e-4)
        j24 = int(np.argmin(np.abs(pvi - 0.24)))           # chegada do choque a saida
        checa(abs(H["skin_k"][j24] - 24.3) < 0.05 and abs(H["k_glob"][j24] - 0.1655) < 1e-4)
        checa(abs(H["skin_ap"].max() - 5.70) < 0.01 and abs(pvi[int(np.argmax(H["skin_ap"]))] - 0.24) < 1e-6)
        tarde = pvi > 0.5
        checa(abs(H["skin_ap"][tarde].min() - 1.97) < 0.01, H["skin_ap"][tarde].min())
    fig, axs = plt.subplots(1, 2, figsize=(LARGURA, 2.35),
                            gridspec_kw={"wspace": 0.40, "left": 0.075, "right": 0.925, "top": 0.89,
                                         "bottom": 0.17})
    a, b = axs
    a.plot(pvi, H["skin_k"], color=INK, label=r"$s$, from the absolute permeability")
    a.plot(pvi, H["skin_ap"], color=COR["brine"], ls=TRACO, label=r"$s_{\mathrm{ap}}$, including the total mobility")
    a.set_ylabel("skin factor")
    a.set_ylim(0, 85)
    a.legend(loc="upper left", handlelength=2.2)
    b.plot(pvi, H["RD"], color="#eb6834", label=r"$RD$, damage ratio")
    b.set_ylabel(r"damage ratio $RD$")
    b.set_ylim(0, 12.5)
    c = b.twinx()
    c.plot(pvi, H["k_glob"], color=COR["brine"], ls=TRACO, label=r"$K_{\mathrm{glob}}/k_0$")
    c.set_ylabel(r"$K_{\mathrm{glob}}/k_0$")
    c.set_ylim(0, 1.06)
    c.spines["top"].set_visible(False)
    c.spines["right"].set_color(MUTED)
    c.tick_params(axis="y", colors=INK2)
    h1, l1 = b.get_legend_handles_labels()
    h2, l2 = c.get_legend_handles_labels()
    b.legend(h1 + h2, l1 + l2, loc="upper left", handlelength=2.2)
    a.set_title("(a) Skin factor", loc="left", fontweight="bold")
    b.set_title("(b) Damage ratio and global permeability", loc="left", fontweight="bold")
    marcas = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10]
    for ax in (a, b):
        ax.set_xscale("log")
        ax.set_xlim(0.02, 10.0)
        ax.xaxis.set_major_locator(FixedLocator(marcas))
        ax.xaxis.set_major_formatter(FixedFormatter([f"{m:g}" for m in marcas]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("pore volumes injected (PVI)")
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
    fig.savefig(saida / "base-case-tc-skin.pdf")
    fig.savefig(RES / "base-case-tc-skin.png", dpi=220)
    plt.close(fig)
    return {k: float(H[k][i]) for k in ("skin_k", "skin_ap", "RD", "k_glob")}


def main():
    global CHECA
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--saida", default=str(TESE / "Figures"))
    ap.add_argument("--historico", default="BC-hist_N1000", help="rodada com amostras finas no inicio")
    ap.add_argument("--sem-assercoes", action="store_true")
    a = ap.parse_args()
    CHECA = not a.sem_assercoes
    plt = bc.estilo()
    saida = Path(a.saida)
    print("perfis:", figura_perfis(plt, saida))
    print("deslocamento:", figura_deslocamento(plt, saida, a.historico))
    print("skin:", figura_skin(plt, saida, a.historico))
    print(f"figuras em {saida}; PNG de conferencia em {RES}")


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()
