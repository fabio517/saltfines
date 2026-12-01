# -*- coding: utf-8 -*-
"""Escala de tempo da secagem, versao para a v0.6 (main_v06b.tex): figures/drying-time-v4.pdf, uma coluna (8,6 cm).
Chama-se v4 porque drying-time-v3.pdf ja existe (usado por main.tex, v0.5b) e nao e sobrescrito. Copiada de
fig_drying_time.py (a figura da v0.4, drying-time.pdf, que fica no repositorio): so o painel (a), mesmos dados, conferidos
por assercao contra a figura da tese; anotacoes reduzidas ao caso base, aos exemplos das solucoes exatas e aos triangulos
de Kelly e Mathias (2018); o resto vai para a legenda da figura. O painel (b) sai da figura.
Uso: OMP_NUM_THREADS=1 python3 fig_drying_time_v4.py"""
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comum_fig as cf
import comum_v3 as c3

sys.path.insert(0, str(cf.VAL / "comum"))
import figuras_tese as ft      # noqa: E402

plt = c3.estilo()
INK, INK2, MUTED = cf.INK, cf.INK2, cf.MUTED
BLUE, ORANGE = "#2a78d6", "#eb6834"
scratch = Path(tempfile.mkdtemp(prefix="dry_orig_"))
orig_a, = cf.captura(ft.fig_frente_seca, str(scratch))

conj = ft.ler_json("V01_ancoras", "resultados", "conjuntos.json")["conjuntos"]["S1"]["overrides"]
c_g, omega_0, s_wr = conj["c_g"], conj["omega_0"], 0.558
omega_r = omega_0 * (1 - c_g)
R = [r for r in ft.ler_csv("V09_frente_seca_residual", "resultados", "metricas_sf.csv")
     if r["conj"] == "S1" and abs(float(r["cg"]) - c_g) < 1e-12]
k = sum(float(r["Gamma_sf"]) / float(r["Pi_sf"]) for r in R) / len(R)
pq = ft.ler_json("V09_frente_seca_residual", "resultados", "pq_resumo_base.json")["dados"]
gamma_pq = pq["n_int_medio_mol"] * 44.0095e-3
cw_fis = ft.ler_json("V01_ancoras", "resultados", "conjuntos.json")["conjuntos"]["S2"]["overrides"]["c_w"]
gamma_a = lambda cw: k * (s_wr * (1 - omega_r - c_g) + cw * (1 - s_wr)) / cw
modelo = sorted((float(r["cw"]), float(r["Gamma_sf"])) for r in R
                if r["grupo"] == "tau" and abs(float(r["tau"]) - 0.0125) < 1e-12 and int(r["N"]) == 160)
assert len(modelo) == 4
c3.confere(cw_fis, "cw")
assert abs(pq["n_int_medio_mol"] - 9750.8) < 0.05

fig = plt.figure(figsize=(cf.COL, 7.4 * cf.CM))
ax = fig.add_axes([0.17, 0.16, 0.80, 0.80])
cws = [10 ** (-3.0 + 1.25 * i / 100) for i in range(101)]
ax.plot(cws, [gamma_a(c) for c in cws], color=INK2, linestyle="--", linewidth=0.9, label="closed form", zorder=1)
ax.plot([c for c, _ in modelo], [g for _, g in modelo], "o", color=BLUE, markersize=4.5, markeredgecolor="white",
        markeredgewidth=0.6, label="auxiliary runs", zorder=4)
ax.plot([cw_fis], [gamma_pq], "*", color=INK, markersize=11, label="PHREEQC, chain of cells", zorder=3)
na, _ = cf.confere_igual(ax, orig_a.axes[0], "drying-time (a)")
assert na == 3, na
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(8e-4, 0.13); ax.set_ylim(4, 1400)
ext = [10 ** (-1.75 + 0.87 * i / 40) for i in range(41)]
ax.plot(ext, [gamma_a(c) for c in ext], color=INK2, linestyle="--", linewidth=0.9, zorder=1)
# exemplos das solucoes exatas: duas linhas verticais com rotulo curto
for cw, rot in ((0.05, "Kamyabi et al."), (0.09, "Prempeh et al.")):
    ax.axvline(cw, color=MUTED, linewidth=0.8, linestyle=":")
    ax.text(cw * 0.93, 900, rot, rotation=90, fontsize=8.0, color=INK2, ha="right", va="top")
# Kelly e Mathias (2018): triangulos com rotulo curto
for cw in (0.001, 0.002, 0.004):
    ax.plot([cw], [1000], marker="v", color=ORANGE, markersize=5.5, zorder=6)
ax.text(0.0047, 1000, "Kelly and Mathias", fontsize=8.0, color=ORANGE, ha="left", va="center")
# caso base: a estrela (PHREEQC no c_w do caso base) com rotulo curto
ax.annotate("base case", xy=(cw_fis, gamma_pq), xytext=(cw_fis * 0.78, gamma_pq * 0.40), fontsize=8.0, color=INK,
            ha="center", va="top", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
ax.set_xlabel(r"water fraction of the gas, $c_w$")
ax.set_ylabel(r"CO$_2$ to dry residual brine (kg/kg water)")
ax.legend(loc="lower left", handlelength=1.4, labelspacing=0.3)
cf.grade(ax)
c3.fecha(fig, "drying-time-v4")
