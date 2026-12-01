# -*- coding: utf-8 -*-
"""Painel-resumo da validacao do saltfines contra o PHREEQC (figura do relatorio).

Le (sem alterar):
  resultados_gerais/tabela_mestra.csv              (gerado por comum/gera_tabela_mestra.py)
  V01_ancoras/resultados/razoes.csv                razoes declarado/fisico e bandas de V01
  V12_ponta_a_ponta/resultados/historico.csv       skin_k das rodadas de 800 celulas (protocolo v3) em PVI 0,35
  V12_ponta_a_ponta/resultados/metricas.json       bandas de fechamento centradas em S2 e em S3 (PVI 0,35)
  V01_ancoras/resultados/conjuntos.json            banda de c_e de S3 (conjuntos.S3.banda_c_e; V01 LEIAME 4.1)

Grava resultados_gerais/figuras/painel_validacao.png (200 dpi, fundo branco, rotulos em ingles):
  (a) linhas do veredito por teste: aprovadas, reprovadas, registradas;
  (b) reprovacoes por classe (D, S, M, C, E, sem classe; S = solver, decisao D3 do autor de 13/10/2026);
  (c) razao declarado (S0) / fisico (PHREEQC) de c_s, omega_0, c_g (duas bases), c_w (duas bases) e c_e, eixo log,
      com a banda [razao_min, razao_max] de razoes.csv; para c_e, uma segunda linha mostra a banda de S3
      (conjuntos.json, V01 LEIAME 4.1), que e outro conjunto de variantes e nao coincide com a de razoes.csv;
  (d) skin_k em PVI 0,35 para S0, S1, S1g, S2, S3 e S3A (V12), com a banda de fechamento onde ela foi definida (S2, S3).

Uso: python3 comum/gera_painel.py   (precisa de matplotlib)
"""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MESTRA = os.path.join(RAIZ, "resultados_gerais", "tabela_mestra.csv")
RAZOES = os.path.join(RAIZ, "V01_ancoras", "resultados", "razoes.csv")
HIST = os.path.join(RAIZ, "V12_ponta_a_ponta", "resultados", "historico.csv")
METR = os.path.join(RAIZ, "V12_ponta_a_ponta", "resultados", "metricas.json")
CONJ = os.path.join(RAIZ, "V01_ancoras", "resultados", "conjuntos.json")
SAIDA = os.path.join(RAIZ, "resultados_gerais", "figuras", "painel_validacao.png")

# cores (paleta categorica de referencia, slots em ordem; neutros para "registrado" e "sem classe")
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1"
C_PASS, C_FAIL, C_REG = "#2a78d6", "#3d3c39", "#d4d3cf"
C_CLASS = {"D": "#eb6834", "S": "#7d5fd0", "M": "#1baf7a", "C": "#eda100", "E": "#e87ba4",
           "sem classe": MUTED}
LBL_CLASS = {"D": "D discretization", "S": "S solver (Newton tolerance)",
             "M": "M model/code", "C": "C calibration", "E": "E structural", "sem classe": "unclassified"}


def estilo():
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "font.size": 9.5, "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.labelcolor": INK2,
        "axes.edgecolor": MUTED, "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False, "hatch.linewidth": 1.2,
    })


def le_mestra():
    with open(MESTRA, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def painel_contagens(ax, linhas, testes):
    y = list(range(len(testes)))[::-1]
    for yi, t in zip(y, testes):
        L = [r for r in linhas if r["teste"] == t]
        segs = [("aprovado", C_PASS, "white"), ("reprovado", C_FAIL, "white"), ("registrado", C_REG, INK)]
        x0 = 0
        for st, cor, cor_txt in segs:
            n = sum(r["status"] == st for r in L)
            if n:
                ax.barh(yi, n, left=x0, height=0.62, color=cor, edgecolor="white", linewidth=1.5)
                if n >= 12:
                    ax.text(x0 + n / 2, yi, str(n), ha="center", va="center", fontsize=8, color=cor_txt)
            x0 += n
        ax.text(x0 + 3, yi, f"n = {len(L)}", va="center", fontsize=8, color=INK2)
    ax.set_yticks(y, testes)
    ax.set_xlabel("verdict rows (count)")
    ax.set_xlim(0, 310)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_title("(a) Verdict rows per test")
    ax.legend(handles=[Patch(color=C_PASS, label="passed"), Patch(color=C_FAIL, label="failed"),
                       Patch(color=C_REG, label="registered (no pass/fail criterion)")],
              loc="upper right", fontsize=8)


def painel_classes(ax, linhas, testes):
    ordem = ["D", "S", "M", "C", "E", "sem classe"]
    y = list(range(len(testes)))[::-1]
    for yi, t in zip(y, testes):
        rep = [r for r in linhas if r["teste"] == t and r["status"] == "reprovado"]
        x0 = 0
        for c in ordem:
            n = sum(1 for r in rep if (r["classe_falha"].startswith("sem classe") if c == "sem classe"
                                       else r["classe_falha"] == c))
            if not n:
                continue
            ax.barh(yi, n, left=x0, height=0.62, color=C_CLASS[c], edgecolor="white", linewidth=1.5)
            if n >= 2:
                ax.text(x0 + n / 2, yi, str(n), ha="center", va="center", fontsize=8,
                        color="white" if c == "S" else INK)
            x0 += n
        ax.text(x0 + 0.6, yi, str(len(rep)), va="center", fontsize=8, color=INK2)
    ax.set_yticks(y, testes)
    ax.set_xlabel("failed rows (count)")
    ax.set_xlim(0, 42)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_title("(b) Failed rows by error class (matrix 2.6 and 9)")
    hs = [Patch(color=C_CLASS[c], label=LBL_CLASS[c]) for c in ordem]
    ax.legend(handles=hs, loc="upper right", fontsize=8)


def painel_razoes(ax):
    with open(RAZOES, encoding="utf-8") as fh:
        R = {r["constante"]: r for r in csv.DictReader(fh)}
    itens = [("c_s", "c_s (halite crystal volume)"),
             ("omega_0", "ω0 (crystal volume, CO2-free brine)"),
             ("c_g_aparente", "c_g, apparent (brine swelling)"),
             ("c_g_gas", "c_g, gas volume (CO2 mass)"),
             ("c_w_volume", "c_w, volume basis"),
             ("c_w_massa", "c_w, mass basis"),
             ("c_e_dCa_calcita", "c_e, ΔCa calcite (razoes.csv band)"),
             ("c_e_S3", "c_e, ΔCa calcite (S3 band, V01 4.1)")]
    with open(CONJ, encoding="utf-8") as fh:
        bce = json.load(fh)["conjuntos"]["S3"]["banda_c_e"]
    decl_ce = float(R["c_e_dCa_calcita"]["declarado"])
    R["c_e_S3"] = {"razao": decl_ce / bce["central"], "razao_min": decl_ce / bce["max"], "razao_max": decl_ce / bce["min"]}
    y = list(range(len(itens)))[::-1]
    for yi, (k, lbl) in zip(y, itens):
        r = R[k]
        rz, lo, hi = float(r["razao"]), float(r["razao_min"]), float(r["razao_max"])
        ax.plot([lo, hi], [yi, yi], color="#9ec5f4", linewidth=7, solid_capstyle="round", zorder=1)
        ax.plot([rz], [yi], "o", color=C_PASS, markersize=8, markeredgecolor="white", markeredgewidth=1.5, zorder=3)
        ax.text(hi * 1.12, yi, f"{rz:.3g}  [{lo:.3g}–{hi:.3g}]", va="center", fontsize=8, color=INK2)
    ax.axvline(1.0, color=INK2, linewidth=1.0, linestyle="--")
    ax.text(1.04, y[0] + 0.55, "declared = physical", fontsize=8, color=INK2)
    ax.set_xscale("log")
    ax.set_xlim(0.8, 400)
    ax.set_ylim(-0.7, len(itens) - 0.2)
    ax.text(0.99, 0.855, "the two c_e bands combine different PHREEQC variants:\n"
            "razoes.csv = database x pressure x formation SI(CO2);\n"
            "S3 = one factor at a time (incl. volume basis, open/closed)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7, color=INK2)
    ax.set_yticks(y, [lbl for _, lbl in itens])
    ax.set_xlabel("declared (S0) / physical (PHREEQC, pitzer.dat, 50 °C, 150 atm)")
    ax.grid(axis="x", which="both", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_title("(c) Calibration ratios of the constant closures (V01)")
    ax.legend(handles=[plt.Line2D([], [], marker="o", color=C_PASS, linestyle="none", markersize=7, label="central value"),
                       plt.Line2D([], [], color="#9ec5f4", linewidth=6, label="V01 uncertainty band")],
              loc="upper right", fontsize=8)


def painel_skin(ax):
    skin = {}
    with open(HIST, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["tag"] in ("B_S0", "B_S1", "B_S1g", "B_S2", "B_S3", "B_S3A") and abs(float(r["pvi"]) - 0.35) < 1e-9:
                skin[r["tag"][2:]] = float(r["skin_k"])
    with open(METR, encoding="utf-8") as fh:
        M = json.load(fh)["dados"]["M"]
    bandas = {"S2": M["banda_skin_k"], "S3": M["banda_S3_skin_k"]}
    nomes = ["S0", "S1", "S1g", "S2", "S3", "S3A"]
    rot = {"S0": "S0\ndeclared", "S1": "S1", "S1g": "S1g", "S2": "S2", "S3": "S3", "S3A": "S3A\nsensitivity"}
    x = list(range(len(nomes)))
    desloc = {"S2": 9.0, "S3": 17.0}
    for xi, n in zip(x, nomes):
        cor = INK2 if n == "S0" else C_PASS
        ax.bar(xi, skin[n], width=0.62, color=cor if n != "S3A" else "#86b6ef", edgecolor="white", linewidth=1.5)
        if n == "S3A":
            ax.bar(xi, skin[n], width=0.62, color="none", edgecolor=C_PASS, hatch="////", linewidth=0)
        ax.text(xi, skin[n] + 2.5, f"{skin[n]:.2f}", ha="center", fontsize=8.5, color=INK)
        if n in bandas:
            b = bandas[n]
            ax.errorbar([xi], [skin[n]], yerr=[[skin[n] - b["min"]], [b["max"] - skin[n]]], fmt="none",
                        ecolor=INK, elinewidth=1.4, capsize=7, capthick=1.4)
            ax.text(xi, skin[n] + desloc[n], f"band ±{100 * b['meia_ln']:.2g}%\n[{b['min']:.2f}, {b['max']:.2f}]",
                    ha="center", fontsize=7, color=INK2)
    ax.set_xticks(x, [rot[n] for n in nomes])
    ax.set_ylabel("skin_k at PVI 0.35 (800 cells, v3 protocol)")
    ax.set_ylim(0, 132)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_title("(d) End-to-end skin by parameter set (V12)")
    ax.text(0.99, 0.97, "closure band (c_g, c_w; c_e for S3) defined only around S2 and S3;\n"
            "half-width in ln: S2 0.0045, S3 0.0144 (bars too short to see)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK2)


def main():
    estilo()
    linhas = le_mestra()
    testes = [f"V{i:02d}" for i in range(1, 13)]
    fig, axs = plt.subplots(2, 2, figsize=(14, 10.2), gridspec_kw={"hspace": 0.30, "wspace": 0.42})
    fig.subplots_adjust(top=0.93)
    painel_contagens(axs[0, 0], linhas, testes)
    painel_classes(axs[0, 1], linhas, testes)
    painel_razoes(axs[1, 0])
    painel_skin(axs[1, 1])
    fig.suptitle("saltfines vs PHREEQC 3.8.6 (pitzer.dat) at 50 °C, 150 atm, NaCl 2.5568 mol/kgw: validation overview",
                 fontsize=12, fontweight="bold", y=0.975)
    fig.text(0.01, 0.005, "Sources: resultados_gerais/tabela_mestra.csv (from Vxx/resultados/veredito.json); "
             "V01_ancoras/resultados/razoes.csv and conjuntos.json; V12_ponta_a_ponta/resultados/historico.csv and metricas.json.",
             fontsize=7.5, color=INK2)
    os.makedirs(os.path.dirname(SAIDA), exist_ok=True)
    fig.savefig(SAIDA, dpi=200, bbox_inches="tight")
    print("gravado:", os.path.relpath(SAIDA, RAIZ))
    return 0


if __name__ == "__main__":
    sys.exit(main())
