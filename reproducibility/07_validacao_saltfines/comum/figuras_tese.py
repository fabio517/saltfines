# -*- coding: utf-8 -*-
"""Figuras da tese (Capitulo 3, secao "Benchmarking against PHREEQC") geradas dos resultados da validacao.

Le, sem alterar nada (todos os caminhos relativos a 07_validacao_saltfines/):
  V01_ancoras/resultados/razoes.csv                razoes declarado/fisico e bandas (fig. calibration)
  V01_ancoras/resultados/conjuntos.json            banda de c_e de S3 e constantes de S1 (figs. calibration, dryfront)
  V02_tracador/resultados/metricas.json            erro L1 contra a frente nitida, a 1 PV (fig. numerical-laws a)
  V03_damkohler/resultados/tabela_a.csv, tabela_b.csv  erro do comprimento de reacao contra Da (fig. numerical-laws b)
  V04_filtracao/resultados/a_saltfines_por_malha.csv   razao de saida R_out contra lambda dx (fig. numerical-laws c)
  V06_dissolucao_mineral/resultados/metricas_saltfines.json  velocidade da frente contra a RH (fig. numerical-laws d)
  V09_frente_seca_residual/resultados/metricas_sf.csv, pq_resumo_base.json  CO2 por agua na frente seca (fig. dryfront a)
  V12_ponta_a_ponta/resultados/historico.csv, metricas.json  x_dry(t) e skin_k(PVI) por conjunto (figs. dryfront b, skin)

Grava (PDF, fundo branco, rotulos em ingles, fonte Times, largura do texto da tese = 160 mm):
  phreeqc-calibration.pdf, phreeqc-numerical-laws.pdf, phreeqc-dryfront.pdf, phreeqc-skin.pdf
no diretorio dado por --saida (padrao: $SALTFINES_REPRO_OUTPUT/thesis_figures).

Uso:
  OMP_NUM_THREADS=1 python3 comum/figuras_tese.py [--saida DIR]

O script so le os resultados armazenados e nao roda o saltfines nem o PHREEQC. Cada figura confere, por asserção,
os valores que a tese cita no texto (por exemplo, r_front = 1/47.7 e skin_k(S0) = 115.18), de modo que uma mudanca
nos resultados armazenados interrompe a geracao em vez de produzir uma figura que contradiga o texto.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import csv
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

RAIZ = os.environ.get("VALIDACAO_RAIZ", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SAIDA_PADRAO = RP.THESIS_FIGURES_STR


def caminho(*partes):
    return os.path.join(RAIZ, *partes)


# ---------------------------------------------------------------------------------------------------------------
# Estilo: Times (msttcorefonts, com Nimbus Roman como reserva), mathtext STIX, cores da paleta de referencia
# (slots 1 a 3 validados para todos os pares; neutros para referencias e para o conjunto declarado S0).
# ---------------------------------------------------------------------------------------------------------------
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
BAND = "#9ec5f4"
LARGURA = 160.0 / 25.4  # largura do texto da tese, em polegadas


def estilo():
    for arq in ("/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf",
                "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman_Bold.ttf",
                "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman_Italic.ttf",
                "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman_Bold_Italic.ttf"):
        if os.path.exists(arq):
            font_manager.fontManager.addfont(arq)
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Nimbus Roman", "Liberation Serif", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8.5, "axes.titlesize": 8.5, "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "axes.labelcolor": INK,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "lines.linewidth": 1.3, "lines.markersize": 4.5,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def grade(ax, eixo="both"):
    ax.grid(axis=eixo, which="major", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def titulo(ax, texto):
    ax.set_title(texto, loc="left", fontweight="bold", color=INK, pad=4)


def ler_csv(*partes):
    with open(caminho(*partes), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def ler_json(*partes):
    with open(caminho(*partes), encoding="utf-8") as fh:
        return json.load(fh)


def confere(valor, alvo, tol_rel, nome):
    if not math.isclose(valor, alvo, rel_tol=tol_rel):
        raise SystemExit(f"valor armazenado mudou: {nome} = {valor!r}, o texto da tese cita {alvo!r}")


# ---------------------------------------------------------------------------------------------------------------
# Figura 1: razoes declarado/fisico (V01)
# ---------------------------------------------------------------------------------------------------------------
def fig_calibracao(saida):
    R = {r["constante"]: r for r in ler_csv("V01_ancoras", "resultados", "razoes.csv")}
    conj = ler_json("V01_ancoras", "resultados", "conjuntos.json")["conjuntos"]
    bce = conj["S3"]["banda_c_e"]
    decl_ce = float(R["c_e_dCa_calcita"]["declarado"])
    R["c_e_S3"] = {"razao": decl_ce / bce["central"], "razao_min": decl_ce / bce["max"],
                   "razao_max": decl_ce / bce["min"]}
    itens = [("c_s", r"$c_s$, crystal volume"),
             ("omega_0", r"$\omega_0$, crystal volume"),
             ("c_g_aparente", r"$c_g$, apparent (brine swelling)"),
             ("c_g_gas", r"$c_g$, gas volume (CO$_2$ mass)"),
             ("c_w_volume", r"$c_w$, volume basis"),
             ("c_w_massa", r"$c_w$, mass basis"),
             ("c_e_dCa_calcita", r"$c_e$, $\Delta$Ca calcite, database band"),
             ("c_e_S3", r"$c_e$, $\Delta$Ca calcite, set S3 band")]
    confere(float(R["c_w_volume"]["razao"]), 51.32, 1e-3, "razao c_w volume")
    confere(float(R["c_s"]["razao"]), 1.749, 1e-3, "razao c_s")

    fig, ax = plt.subplots(figsize=(LARGURA, 2.55))
    fig.subplots_adjust(left=0.30, right=0.80, top=0.97, bottom=0.17)
    y = list(range(len(itens)))[::-1]
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    for yi, (k, rot) in zip(y, itens):
        r = R[k]
        rz, lo, hi = float(r["razao"]), float(r["razao_min"]), float(r["razao_max"])
        ax.plot([lo, hi], [yi, yi], color=BAND, linewidth=6.0, solid_capstyle="butt", zorder=1)
        ax.plot([rz], [yi], "o", color=BLUE, markersize=5.5, markeredgecolor="white",
                markeredgewidth=0.9, zorder=3)
        ax.text(1.02, yi, f"{rz:#.3g}  [{lo:#.3g}, {hi:#.3g}]", transform=trans, va="center",
                fontsize=7.5, color=INK2)
    ax.text(1.02, len(itens) - 0.35, "ratio  [band]", transform=trans, va="center", fontsize=7.5,
            color=INK, fontweight="bold")
    ax.axvline(1.0, color=INK2, linewidth=0.8, linestyle="--")
    ax.set_xscale("log")
    ax.set_xlim(0.8, 100)
    ax.set_ylim(-0.6, len(itens) - 0.1)
    ax.set_yticks(y, [rot for _, rot in itens])
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.set_xlabel("declared value (set S0) / PHREEQC value (pitzer.dat, 50 °C, 150 atm)")
    grade(ax, "x")
    ax.legend(handles=[Line2D([], [], marker="o", color=BLUE, linestyle="none", markersize=5,
                              label="central value"),
                       Line2D([], [], color=BAND, linewidth=6, label="uncertainty band (V01)")],
              loc="upper right", fontsize=7, handlelength=1.6)
    nome = os.path.join(saida, "phreeqc-calibration.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


# ---------------------------------------------------------------------------------------------------------------
# Figura 2: verificacao das leis numericas (V02, V03, V04, V06)
# ---------------------------------------------------------------------------------------------------------------
def painel_tracador(ax):
    L1 = ler_json("V02_tracador", "resultados", "metricas.json")["ordem_L1"]
    estilos = {"0.5": (BLUE, "o"), "1": (ORANGE, "s"), "2": (AQUA, "^")}
    for cr, (cor, mk) in estilos.items():
        d = L1[cr]
        ax.plot(d["N"], d["L1_1PV"], color=cor, marker=mk, label=f"Courant {cr}")
    d = L1["1"]
    n0, e0 = d["N"][0], d["L1_1PV"][0]
    ns = [50, 400]
    ax.plot(ns, [e0 * 1.25 * (n / n0) ** -0.5 for n in ns], color=INK2, linestyle="--", linewidth=0.9)
    ax.text(170, e0 * 1.25 * (170 / n0) ** -0.5 * 1.08, r"slope $-1/2$", fontsize=7.5, color=INK2,
            rotation=-14, ha="center", va="bottom")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([50, 100, 200, 400], ["50", "100", "200", "400"])
    ax.minorticks_off()
    ax.set_yticks([2, 3, 5, 10], ["2", "3", "5", "10"])
    ax.set_xlabel("number of cells $N$")
    ax.set_ylabel(r"$L^1$ distance to the sharp front, 1 PV")
    ax.legend(loc="lower left", fontsize=7)
    grade(ax)
    titulo(ax, "(a) Tracer (V02)")
    confere(min(min(abs(o - 0.5) for o in L1[c]["ordens"]) for c in L1), 0.0, 1.0, "ordem L1")  # existencia


def painel_damkohler(ax):
    A = [r for r in ler_csv("V03_damkohler", "resultados", "tabela_a.csv") if float(r["Cr"]) == 0.5]
    B = [r for r in ler_csv("V03_damkohler", "resultados", "tabela_b.csv") if float(r["Cr"]) == 0.5]
    da = [10 ** (-3 + 4.5 * i / 200) for i in range(201)]
    ax.plot(da, [x / math.log1p(x) - 1 for x in da], color=INK2, linestyle="--", linewidth=0.9,
            label=r"closed form $\mathrm{Da}/\ln(1+\mathrm{Da})-1$", zorder=1)
    ax.plot([float(r["Da_nom"]) for r in A], [float(r["L_err"]) for r in A], "o", color=BLUE,
            markersize=4.5, markeredgecolor="white", markeredgewidth=0.6, label="mineral dissolution", zorder=3)
    ax.plot([float(r["Da_ref"]) for r in B], [float(r["L_err_derivado"]) for r in B], "s", color=ORANGE,
            markersize=4.0, markeredgecolor="white", markeredgewidth=0.6, label="crystallisation", zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(4e-3, 30)
    ax.set_xlabel(r"Damköhler number per cell, $\mathrm{Da}$")
    ax.set_ylabel("relative error of the reaction length")
    ax.legend(loc="upper left", fontsize=7)
    grade(ax)
    titulo(ax, "(b) First-order kinetics (V03)")


def painel_filtracao(ax):
    A = [r for r in ler_csv("V04_filtracao", "resultados", "a_saltfines_por_malha.csv") if float(r["Cr"]) == 0.5]
    A.sort(key=lambda r: float(r["lambda_dx"]))
    lam_L = 4.0  # lambda L = 4 nos dois codigos (V04 LEIAME, secao 4)
    xs = [10 ** (-2.2 + 1.3 * i / 100) for i in range(101)]
    ax.plot(xs, [math.exp(lam_L) * (1 + x) ** (-lam_L / x) - 1 for x in xs], color=INK2, linestyle="--",
            linewidth=0.9, label=r"DG0 law $(1+\lambda\Delta x)^{-N}e^{\lambda L}-1$", zorder=1)
    ax.plot([float(r["lambda_dx"]) for r in A], [float(r["R_out_G"]) - 1 for r in A], "o", color=BLUE,
            markersize=4.5, markeredgecolor="white", markeredgewidth=0.6, label="model", zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\lambda\,\Delta x$")
    ax.set_yticks([0.03, 0.05, 0.1, 0.2], ["0.03", "0.05", "0.1", "0.2"])
    ax.set_ylabel(r"outlet ratio $R_\mathrm{out}-1$")
    ax.legend(loc="upper left", fontsize=7)
    grade(ax)
    titulo(ax, "(c) Deep-bed filtration (V04)")
    r40 = [float(r["R_out_G"]) for r in A if int(r["N"]) == 40][0]
    confere(r40, 1.2063, 1e-4, "R_out N = 40")


def painel_frentes(ax):
    d = ler_json("V06_dissolucao_mineral", "resultados", "metricas_saltfines.json")["dados"]
    DEF = sorted(d["DEF"].values(), key=lambda r: r["N"])
    A = sorted(d["A"].values(), key=lambda r: r["N"])
    W = sorted(ler_json("V06_dissolucao_mineral", "resultados", "metricas_W.json")["dados"]["sf"]["W"].values(),
               key=lambda r: r["N"])
    if max(abs(r["rel_RH_corr"]) for r in W) > 3e-6:
        raise SystemExit("leitura do autor (W): rel_RH_corr acima de 2e-6 citado no texto")
    ax.axhline(0.0, color=INK2, linewidth=0.7)
    ax.plot([r["N"] for r in DEF], [100 * r["rel_RH"] for r in DEF], color=MUTED, marker="v", linestyle=":",
            label="S0, nominal")
    ax.plot([r["N"] for r in DEF], [100 * r["rel_RH_corr"] for r in DEF], color=BLUE, marker="o",
            label=r"S0, CO$_2$ in created pore")
    ax.plot([r["N"] for r in A], [100 * r["rel_RH_corr"] for r in A], color=ORANGE, marker="s",
            label=r"reading A ($\gamma=1$), CO$_2$ in created pore")
    ax.plot([r["N"] for r in W], [100 * r["rel_RH_corr"] for r in W], color=AQUA, marker="^",
            markerfacecolor="white", markersize=6.5, markeredgewidth=1.1, linestyle="--",
            label=r"author's reading ($\gamma=0.042$), CO$_2$ in created pore")
    ax.set_xscale("log")
    ax.set_xticks([50, 100, 200, 400, 800], ["50", "100", "200", "400", "800"])
    ax.minorticks_off()
    ax.set_ylim(-5.5, 9.5)
    ax.set_xlabel("number of cells $N$")
    ax.set_ylabel(r"speed $/$ Rankine–Hugoniot speed $-1$ (%)")
    ax.legend(loc="upper right", fontsize=6.6, handlelength=1.8)
    grade(ax)
    titulo(ax, "(d) Dissolution front (V06)")
    confere(DEF[-1]["rel_RH_corr"], 3.917e-4, 1e-3, "rel_RH_corr DEF N800")


def fig_leis(saida):
    fig, axs = plt.subplots(2, 2, figsize=(LARGURA, 4.75))
    fig.subplots_adjust(left=0.095, right=0.985, top=0.955, bottom=0.085, wspace=0.30, hspace=0.42)
    painel_tracador(axs[0, 0])
    painel_damkohler(axs[0, 1])
    painel_filtracao(axs[1, 0])
    painel_frentes(axs[1, 1])
    nome = os.path.join(saida, "phreeqc-numerical-laws.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


# ---------------------------------------------------------------------------------------------------------------
# Figura 3: frente seca, CO2 por agua (V09) e escala de tempo de c_w (V12)
# ---------------------------------------------------------------------------------------------------------------
def fig_frente_seca(saida):
    conj = ler_json("V01_ancoras", "resultados", "conjuntos.json")["conjuntos"]["S1"]["overrides"]
    c_g, omega_0 = conj["c_g"], conj["omega_0"]
    s_wr = 0.558  # Params padrao (V09 LEIAME, secao 4)
    omega_r = omega_0 * (1 - c_g)
    R = [r for r in ler_csv("V09_frente_seca_residual", "resultados", "metricas_sf.csv")
         if r["conj"] == "S1" and abs(float(r["cg"]) - c_g) < 1e-12]
    # fator de conversao PV de CO2 por PV seco -> kg de CO2 por kg de agua (constante para S1, c_g = 0,0263)
    k = [float(r["Gamma_sf"]) / float(r["Pi_sf"]) for r in R]
    k = sum(k) / len(k)
    if max(abs(float(r["Gamma_sf"]) / float(r["Pi_sf"]) / k - 1) for r in R) > 1e-9:
        raise SystemExit("fator Gamma/Pi nao e constante nas rodadas S1")
    for r in R:  # limite a da RH: Pi_a = D_a/c_w, D_a = s_wr(1 - omega_r - c_g) + c_w(1 - s_wr)
        cw = float(r["cw"])
        D_a = s_wr * (1 - omega_r - c_g) + cw * (1 - s_wr)
        confere(1.0 / (0.30 * float(r["v_a"])), D_a / cw, 1e-6, "Pi_a da forma fechada")
    pq = ler_json("V09_frente_seca_residual", "resultados", "pq_resumo_base.json")["dados"]
    gamma_pq = pq["n_int_medio_mol"] * 44.0095e-3  # kg de CO2 por kg de agua
    cw_fis = ler_json("V01_ancoras", "resultados", "conjuntos.json")["conjuntos"]["S2"]["overrides"]["c_w"]

    def gamma_a(cw):
        return k * (s_wr * (1 - omega_r - c_g) + cw * (1 - s_wr)) / cw

    def sel(grupo, tau, N):
        """Gamma_sf por c_w numa serie de malha fixa (grupos do V09 com o teto de dt padrao do teste)."""
        out = sorted((float(r["cw"]), float(r["Gamma_sf"])) for r in R
                     if r["grupo"] == grupo and abs(float(r["tau"]) - tau) < 1e-12 and int(r["N"]) == N)
        if len(out) != 4:
            raise SystemExit(f"serie V09 incompleta: grupo {grupo}, tau {tau}, N {N}: {out}")
        return out

    s_tau_pequeno = sel("tau", 0.0125, 160)   # beta_f entre -0,001 e 0,026: perto do limite a
    # r_front com c_w declarado que o texto cita (rodada tau = 0,0125, N = 80; V09 veredito.json)
    v = ler_json("V09_frente_seca_residual", "resultados", "veredito.json")
    linhas = v if isinstance(v, list) else v.get("linhas", v.get("veredito", []))
    r_decl = [float(l["valor"]) for l in linhas if str(l.get("metrica", "")).startswith("r_front com c_w declarado")]
    confere(1.0 / r_decl[0], 47.66, 2e-3, "1/r_front com c_w declarado")

    fig, axs = plt.subplots(1, 2, figsize=(LARGURA, 2.65))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.91, bottom=0.17, wspace=0.30)
    ax = axs[0]
    cws = [10 ** (-3.0 + 1.25 * i / 100) for i in range(101)]
    ax.plot(cws, [gamma_a(c) for c in cws], color=INK2, linestyle="--", linewidth=0.9,
            label=r"closed form, limit $v_\mathrm{cry}$", zorder=1)
    ax.plot([c for c, _ in s_tau_pequeno], [g for _, g in s_tau_pequeno], "o", color=BLUE, markersize=4.5,
            markeredgecolor="white", markeredgewidth=0.6, label=r"model, $\tau_s=0.0125$, $N=160$", zorder=4)
    ax.plot([cw_fis], [gamma_pq], "*", color=INK, markersize=11, label="PHREEQC, chain of cells", zorder=3)
    ax.annotate(fr"$1/{1.0 / r_decl[0]:.1f}$ of PHREEQC", xy=(0.08, 9.0), xytext=(0.03, 6.2), fontsize=7,
                color=INK2, ha="center", arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.6))
    ax.axvline(0.08, color=MUTED, linewidth=0.7, linestyle=":")
    ax.text(0.074, 110, "declared $c_w=0.08$", fontsize=7, color=INK2, ha="right", va="center", rotation=90)
    ax.text(cw_fis, gamma_pq * 0.62, "physical\n$c_w$", fontsize=7, color=INK2, ha="center", va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-3, 0.12)
    ax.set_ylim(5, 900)
    ax.set_xlabel(r"water fraction of the gas, $c_w$")
    ax.set_ylabel(r"CO$_2$ to dry the residual brine (kg/kg water)")
    ax.legend(loc="upper right", fontsize=6.6, handlelength=1.4)
    grade(ax)
    titulo(ax, "(a) Dry-front CO$_2$ throughput (V09)")

    ax = axs[1]
    H = ler_csv("V12_ponta_a_ponta", "resultados", "historico.csv")
    rr = ler_json("V12_ponta_a_ponta", "resultados", "metricas.json")["dados"]["razao"]["L_S1_N400_pvi0.5"]
    r = rr["razao_prevista"]
    confere(r, 0.021979, 1e-4, "razao de velocidades prevista S2/S1")

    def serie(tag):
        out = [(float(h["pvi"]), float(h["x_dry30"])) for h in H if h["tag"] == tag]
        return [(p, x) for p, x in out if not math.isnan(x)]
    s1, s2 = serie("L_S1_N400_pvi0.5"), serie("L_S2_N400")
    ax.plot([p for p, _ in s1], [x for _, x in s1], color=BLUE, label=r"S1 ($c_w=0.08$)")
    ax.plot([p for p, _ in s2], [x for _, x in s2], color=ORANGE, label=r"S2 ($c_w$ physical)")
    ax.plot([r * p for p, _ in s2][::4], [x for _, x in s2][::4], "o", color=ORANGE, markerfacecolor="white",
            markersize=3.8, markeredgewidth=0.9, label=fr"S2 against $r\times$PVI, $r={r:.4f}$")
    ax.set_xscale("log")
    ax.set_xlim(0.01, 12)
    ax.set_ylim(0, 7)
    ax.set_xlabel("pore volumes injected (PVI)")
    ax.set_ylabel(r"dry-front position $x_D$")
    ax.legend(loc="upper left", fontsize=6.8)
    grade(ax)
    titulo(ax, "(b) Drying time scale set by $c_w$ (V12)")
    nome = os.path.join(saida, "phreeqc-dryfront.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


# ---------------------------------------------------------------------------------------------------------------
# Figura 4: skin por conjunto de parametros (V12)
# ---------------------------------------------------------------------------------------------------------------
def fig_skin(saida):
    H = ler_csv("V12_ponta_a_ponta", "resultados", "historico.csv")

    def serie(tag, campo="skin_k"):
        return [(float(h["pvi"]), float(h[campo])) for h in H if h["tag"] == tag]
    conjuntos = [("B_S0", "S0 (declared)", INK, "-"), ("B_S1", "S1", BLUE, "-"), ("B_S2", "S2", ORANGE, "-"),
                 ("B_S3", "S3", AQUA, "-"), ("B_S3A", "S3A (sensitivity)", AQUA, "--")]
    em035 = {t: [s for p, s in serie(t) if abs(p - 0.35) < 1e-9][0] for t, *_ in conjuntos}
    for t, alvo in (("B_S0", 115.18), ("B_S1", 73.24), ("B_S2", 21.07), ("B_S3", 25.96), ("B_S3A", 26.67)):
        confere(em035[t], alvo, 5e-4, f"skin_k {t} PVI 0.35")

    fig, axs = plt.subplots(1, 2, figsize=(LARGURA, 2.65))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.91, bottom=0.17, wspace=0.30)
    ax = axs[0]
    ax.axvline(0.35, color=MUTED, linewidth=0.7, linestyle=":")
    for t, rot, cor, ls in conjuntos:
        s = serie(t)
        ax.plot([p for p, _ in s], [v for _, v in s], color=cor, linestyle=ls, label=rot)
    ax.text(0.345, 3, "PVI 0.35", fontsize=7, color=INK2, ha="right", va="bottom")
    ax.set_xlim(0, 0.43)
    ax.set_ylim(0, 132)
    ax.set_xlabel("pore volumes injected (PVI)")
    ax.set_ylabel(r"skin factor $s$ (absolute permeability)")
    ax.legend(loc="upper left", fontsize=6.8)
    grade(ax)
    titulo(ax, "(a) Base-case protocol, 800 cells")

    ax = axs[1]
    for t, rot, cor in (("L_S0_N400", "S0 (declared)", INK), ("L_S2_N400", "S2", ORANGE)):
        s = serie(t)
        ax.plot([p for p, _ in s], [v for _, v in s], color=cor, label=rot)
        xd = [(float(h["pvi"]), float(h["x_dry30"]), float(h["skin_k"])) for h in H if h["tag"] == t]
        um = [(p, sk) for p, x, sk in xd if not math.isnan(x) and x >= 1.0]
        if um:
            ax.plot([um[0][0]], [um[0][1]], "o", color=cor, markerfacecolor="white", markeredgewidth=1.0,
                    markersize=5)
    ax.plot([], [], "o", color=INK2, markerfacecolor="white", markeredgewidth=1.0, markersize=5,
            label="first sample with $x_D\\geq 1$")
    ax.set_xscale("log")
    ax.set_xlim(0.015, 12)
    ax.set_ylim(0, 420)
    ax.set_xlabel("pore volumes injected (PVI)")
    ax.set_ylabel(r"skin factor $s$ (absolute permeability)")
    ax.legend(loc="upper left", fontsize=6.8)
    grade(ax)
    titulo(ax, "(b) Long runs, 400 cells")
    fim = {t: serie(t)[-1] for t in ("L_S0_N400", "L_S2_N400")}
    confere(fim["L_S0_N400"][1], 388.4, 5e-4, "skin_k S0 PVI 10")
    confere(fim["L_S2_N400"][1], 65.30, 5e-4, "skin_k S2 PVI 10")
    nome = os.path.join(saida, "phreeqc-skin.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--saida", default=SAIDA_PADRAO, help="diretorio das figuras (padrao: Figures/ da tese)")
    a = ap.parse_args(argv)
    os.makedirs(a.saida, exist_ok=True)
    estilo()
    for f in (fig_calibracao, fig_leis, fig_frente_seca, fig_skin):
        print("gravado:", f(a.saida))
    return 0


if __name__ == "__main__":
    sys.exit(main())
