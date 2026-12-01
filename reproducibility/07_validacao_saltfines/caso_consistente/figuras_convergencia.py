# -*- coding: utf-8 -*-
"""Figuras do estudo de convergencia do caso base (Secao 3.2 da dissertacao), no formato das Figs. 1 e 2 do
artigo do EMC 2027, refeitas com o caso base TC-B (rodadas CV-N* de roda_tc.py, analise de analisa_convergencia.py).

  convergence-profiles.pdf  perfis nas malhas aninhadas de 125 a 8000 celulas: zona do poco em PVI = 10
                            (S_g, k/k0, sigma_f), choque de Buckley-Leverett em PVI = 0,2 (S_g) e frente de
                            secagem em PVI = 10 (k/k0, sigma_s)
  convergence-errors.pdf    (a) erro relativo dos indicadores e das frentes contra a referencia; (b) erro L1 dos
                            perfis contra a referencia projetada; (c) iteracoes de Newton por passo ao longo da
                            injecao; (d) historia do residuo de um passo tipico e do mais dificil em 1000 celulas

Estilo de thesis/visuals/plots/base_case.py (Times, STIX, 160 mm). PNG de conferencia em resultados/.

Uso:
    PY=python3
    $PY analisa_convergencia.py && $PY figuras_convergencia.py [--saida DIR]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
TESE = Path(str(RP.THESIS))
_spec = importlib.util.spec_from_file_location("base_case", TESE / "visuals" / "plots" / "base_case.py")
bc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc)
INK, INK2, MUTED, GRID, LARGURA = bc.INK, bc.INK2, bc.MUTED, bc.GRID, bc.LARGURA
MALHAS = [125 * 2 ** m for m in range(7)]


def carrega(N):
    pj, pz = RES / f"CV-N{N}.json", RES / f"CV-N{N}.npz"
    if not (pj.exists() and pz.exists()):
        return None
    z = np.load(pz)
    return json.load(open(pj)), {k: z[k] for k in z.files}


def indice(d, pvi):
    a = d["amostra_t"] / 30.0
    i = int(np.argmin(np.abs(a - pvi)))
    assert abs(a[i] - pvi) < 1e-9
    return i


def cores(plt, malhas, Nref):
    finas = [N for N in malhas if N != Nref]
    cm = plt.get_cmap("viridis")
    c = {N: cm(0.05 + 0.85 * k / max(len(finas) - 1, 1)) for k, N in enumerate(finas)}
    c[Nref] = INK
    return c


def eixo(ax, titulo):
    ax.set_title(titulo, fontsize=8.0, pad=4)
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def figura_perfis(plt, D, Nref, saida):
    from matplotlib.lines import Line2D
    malhas = sorted(D)
    cor = cores(plt, malhas, Nref)
    fig, axs = plt.subplots(2, 3, figsize=(LARGURA, 4.3),
                            gridspec_kw={"hspace": 0.52, "wspace": 0.42, "left": 0.08, "right": 0.985,
                                         "top": 0.93, "bottom": 0.10})
    painel = [  # (eixo, PVI, campo, xlim, log, rotulo, titulo)
        (axs[0, 0], 10.0, "S_g", (0, 8), False, r"$S_g$", r"near-well zone, PVI $= 10$"),
        (axs[0, 1], 10.0, "kappa", (0, 8), True, r"$k/k_0$", r"near-well zone, PVI $= 10$"),
        (axs[0, 2], 10.0, "Sf", (0, 8), False, r"retained fines $\sigma_f$", r"near-well zone, PVI $= 10$"),
        (axs[1, 0], 0.2, "S_g", (78.0, 82.5), False, r"$S_g$", r"Buckley--Leverett shock, PVI $= 0.2$"),
        (axs[1, 1], 10.0, "kappa", (2.7, 3.7), True, r"$k/k_0$", r"drying front, PVI $= 10$"),
        (axs[1, 2], 10.0, "Sa", (2.7, 3.7), False, r"retained salt $\sigma_s$", r"drying front, PVI $= 10$"),
    ]
    for ax, pvi, campo, xl, log, rot, tit in painel:
        for N in malhas:
            j, d = D[N]
            i = indice(d, pvi)
            L = j["params"]["domain_length"]
            bordas = np.linspace(0.0, L, N + 1)
            v = d["p_" + campo][i]
            m = (bordas[1:] >= xl[0] - 1) & (bordas[:-1] <= xl[1] + 1)
            k0, k1 = np.flatnonzero(m)[[0, -1]]
            ax.stairs(v[k0:k1 + 1], bordas[k0:k1 + 2], color=cor[N], lw=(1.25 if N == Nref else 0.85),
                      zorder=(4 if N == Nref else 3), baseline=None)
        ax.set_xlim(*xl)
        if log:
            ax.set_yscale("log")
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(rot)
        eixo(ax, tit)
    axs[0, 0].set_ylim(0.3, 1.04)
    axs[1, 0].set_ylim(-0.005, 0.22)
    axs[1, 2].set_ylim(-0.0005, 0.0132)
    h = [Line2D([], [], color=cor[N], lw=(1.25 if N == Nref else 0.9)) for N in malhas]
    axs[0, 0].legend(h, [f"{N}" for N in malhas], title="cells", loc="upper right", ncol=2, fontsize=6.6,
                     title_fontsize=6.8, handlelength=1.6, columnspacing=0.8, borderaxespad=0.3)
    fig.savefig(saida / "convergence-profiles.pdf")
    fig.savefig(RES / "convergence-profiles.png", dpi=220)
    plt.close(fig)


def figura_erros(plt, C, D, Nref, saida):
    malhas = [N for N in sorted(D) if N < Nref]
    dx = np.array([100.0 / N for N in malhas])
    fig, axs = plt.subplots(2, 2, figsize=(LARGURA, 4.9),
                            gridspec_kw={"hspace": 0.42, "wspace": 0.30, "left": 0.09, "right": 0.985,
                                         "top": 0.95, "bottom": 0.09})
    a, b, c, d_ = axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]

    def inclinacoes(ax, y0):
        xx = np.array([dx.min(), dx.max()])
        ax.loglog(xx, y0 * (xx / xx[0]) ** 0.5, color=INK2, ls=":", lw=0.8, label="slope 1/2")
        ax.loglog(xx, y0 * (xx / xx[0]) ** 1.0, color=INK2, ls="--", lw=0.8, label="slope 1")

    I10, I02 = C["instantes"]["10"], C["instantes"]["0.2"]
    lin10 = {l["N"]: l for l in I10["linhas"]}
    lin02 = {l["N"]: l for l in I02["linhas"]}
    serie = [(r"$K_{\mathrm{glob}}/k_0$", lin10, "K", "o", "#1f77b4"), (r"$s$", lin10, "s", "s", "#ff7f0e"),
             (r"$s_{\mathrm{ap}}$", lin10, "s_ap", "^", "#2ca02c"), (r"$x_D$", lin10, "x_D", "D", "#9467bd"),
             (r"$x_F$, PVI $= 0.2$", lin02, "x_F", "v", "#d62728")]
    ymin = 1e9
    for rot, lin, q, mk, cc in serie:
        y = np.array([lin[N]["rel"][q] for N in malhas])
        ok = np.isfinite(y) & (y > 0)
        a.loglog(dx[ok], y[ok], marker=mk, ms=3.5, lw=1.0, color=cc, label=rot)
        ymin = min(ymin, y[ok].min())
    inclinacoes(a, ymin * 0.6)
    a.set_xlabel(r"$\Delta x$")
    a.set_ylabel(f"relative error vs. {Nref} cells")
    a.legend(fontsize=6.4, ncol=2, loc="upper left", handlelength=1.8, columnspacing=0.8)
    eixo(a, "(a) Indicators and fronts, PVI $= 10$")

    campos = [(r"$S_g$ (and $S_\ell$)", "S_g", "o", "#1f77b4"),
              (r"$\sigma_s$", "Sa", "s", "#2ca02c"), (r"$\sigma_f$", "Sf", "^", "#d62728"),
              (r"$k/k_0$", "kappa", "v", "#9467bd")]
    ymin = 1e9
    for rot, cpo, mk, cc in campos:
        y = np.array([lin10[N]["L1"][cpo] for N in malhas])
        b.loglog(dx, y, marker=mk, ms=3.5, lw=1.0, color=cc, label=rot)
        ymin = min(ymin, y.min())
    y = np.array([lin02[N]["L1"]["S_g"] for N in malhas])
    b.loglog(dx, y, marker="o", ms=3.0, lw=0.9, color="#1f77b4", ls=(0, (4, 1.5)), mfc="white",
             label=r"$S_g$, PVI $= 0.2$")
    ymin = min(ymin, y.min())
    inclinacoes(b, ymin * 0.6)
    b.set_xlabel(r"$\Delta x$")
    b.set_ylabel(r"$L^1$ error vs. projected reference")
    b.legend(fontsize=6.4, ncol=2, loc="upper left", handlelength=1.8, columnspacing=0.8)
    eixo(b, "(b) Profiles, PVI $= 10$ unless stated")

    cor = cores(plt, sorted(D), Nref)
    for N in sorted(D):
        nw = C["newton"][str(N)]
        bd = np.array(nw["bordas"])
        meio = np.sqrt(np.maximum(bd[:-1], 0.025) * bd[1:])
        c.semilogx(meio, nw["its_bin"], marker="o", ms=2.5, lw=0.9, color=cor[N], label=f"{N}")
    c.set_xlabel("pore volumes injected (PVI)")
    c.set_ylabel("mean Newton iterations per step")
    c.legend(title="cells", fontsize=6.2, title_fontsize=6.4, ncol=4, loc="upper right", handlelength=1.4,
             columnspacing=0.7)
    eixo(c, "(c) Newton iterations")

    Nres = 1000 if "1000" in C["newton"] else max(int(k) for k in C["newton"] if int(k) <= 1000)
    nw = C["newton"][str(Nres)]
    for chave, cc, mk, nome in (("residuo_passo_tipico", INK, "o", "typical, dry-out"),
                                ("residuo_passo_deslocamento", "#1f77b4", "^", "typical, displacement"),
                                ("residuo_passo_dificil_secagem", "#d62728", "s", "hardest, dry-out")):
        r = nw[chave]
        d_.semilogy(np.arange(len(r["normas"])), r["normas"], marker=mk, ms=2.8, lw=0.9, color=cc,
                    label=f"{nome}: step {r['passo']}, PVI {r['pvi']:.2f}")
    d_.text(0.98, 0.96, f"{Nres} cells", transform=d_.transAxes, ha="right", va="top", fontsize=7.0,
            color=INK2)
    from matplotlib.ticker import MaxNLocator
    d_.xaxis.set_major_locator(MaxNLocator(integer=True))
    d_.set_xlabel("Newton iteration")
    d_.set_ylabel(r"$\|F\|_2$")
    d_.legend(fontsize=6.2, loc="lower left", bbox_to_anchor=(0.16, 0.02), handlelength=1.8)
    eixo(d_, "(d) Residual history")
    fig.savefig(saida / "convergence-errors.pdf")
    fig.savefig(RES / "convergence-errors.png", dpi=220)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--saida", default=str(TESE / "Figures"))
    a = ap.parse_args()
    plt = bc.estilo()
    C = json.load(open(RES / "convergencia_tc.json"))
    Nref = C["referencia"]
    D = {N: carrega(N) for N in MALHAS if N <= Nref}
    D = {N: v for N, v in D.items() if v is not None}
    saida = Path(a.saida)
    figura_perfis(plt, D, Nref, saida)
    figura_erros(plt, C, D, Nref, saida)
    print(f"figuras com referencia {Nref} em {saida}; PNG em {RES}")


if __name__ == "__main__":
    main()
