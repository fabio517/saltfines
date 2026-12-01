# -*- coding: utf-8 -*-
"""Skin do caso base, versao 3 (v0.6, main_v06b.tex): figures/skin-v3.pdf, 17,8 cm. Copiada de fig_skin_v2.py; mesmos
dados (analise/resultados/skin_graduada.json, mapa que preserva volume, malha uniforme em ln r), so a apresentacao:
(a) skin s contra PVI em eixo linear de 0 a 10, decomposto em sal, finos e dissolucao (s_sal, s_finos, s_kc_dissolucao),
    com o total, a faixa ate os limites superiores dos dois coeficientes so no total, e a forma fechada do sal pontilhada;
(b) barras em PVI = 10 do skin aparente: termo de mobilidade (sem dano, negativo) e termo de dano (positivo), para k_rg
    no ponto final e com k_rg linear ate 1 abaixo de S_wr, com o total.
O mapa que preserva distancias sai da figura (fica no texto). skin-v2.pdf fica no repositorio.
Uso: OMP_NUM_THREADS=1 python3 fig_skin_v3.py"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comum_fig as cf
import comum_v3 as c3

plt = c3.estilo()
INK, INK2, MUTED, GRID, COR = cf.INK, cf.INK2, cf.MUTED, cf.GRID, cf.bc.COR
BLUE, ORANGE, AQUA, PURPLE = "#2a78d6", "#eb6834", "#1baf7a", "#7b4fbf"
G = json.load(open(cf.ART.parent / "analise/resultados/skin_graduada.json", encoding="utf-8"))
# malha uniforme em ln r (rodada vG1000), como em skin-v2
SG = G["series"]
pv = np.array(SG["pvi"])
g = lambda conj, q: np.array(SG[f"{conj}|volume|{q}"])
P = G["pvi10"]["ajustado"]["volume"]
# os valores em PVI = 10 sao os do texto da v0.4
for q, m in (("s", "sGrad"), ("s_sal", "salGrad"), ("s_finos", "finosGrad"), ("s_kc_dissolucao", "dissGrad")):
    assert abs(g("ajustado", q)[-1] - P[q]) < 1e-12, q
    c3.confere(P[q], m)
c3.confere(G["pvi10"]["ajustado_limite_superior"]["volume"]["s"], "sGradSup")
for q, m in (("s_ap", "sapGrad"), ("s_ap_sem_dano", "sapZeroGrad"), ("dano_em_s_ap", "danoApGrad"),
             ("s_ap_krg_estendido", "sapKrgGrad"), ("s_ap_sem_dano_krg_estendido", "sapZeroKrgGrad"),
             ("dano_em_s_ap_krg_estendido", "danoApKrgGrad")):
    c3.confere(P[q], m)
assert abs(pv[-1] - 10.0) < 1e-9
rw, rs, L = G["r_w"], G["r_s"], 100.0
raio = np.sqrt(rw ** 2 + (rs ** 2 - rw ** 2) * np.array(SG["x_D"]) / L)
fechada = G["frente_e_forma_fechada"]["k0_k_menos_1"] * np.log(raio / rw)

fig, (a, b) = plt.subplots(1, 2, figsize=(cf.PAG, 7.0 * cf.CM), gridspec_kw={"width_ratios": [1.55, 1.0]})
fig.subplots_adjust(left=0.065, right=0.99, top=0.92, bottom=0.15, wspace=0.28)
# ---------------------------------------------------------------- (a) decomposicao do skin
s, sup = g("ajustado", "s"), g("ajustado_limite_superior", "s")
a.fill_between(pv, s, sup, color=INK, alpha=0.10, linewidth=0, label="total, upper limits of $\\beta_s$, $\\beta_f$")
a.plot(pv, s, color=INK, lw=2.0, label="total")
a.plot(pv, g("ajustado", "s_sal"), color=COR["salt"], lw=1.3, label="salt")
a.plot(pv, fechada, color=COR["salt"], ls=":", lw=1.3, label="salt, closed form")
a.plot(pv, g("ajustado", "s_finos"), color=AQUA, lw=1.3, label="fines")
a.plot(pv, g("ajustado", "s_kc_dissolucao"), color=BLUE, lw=1.3, label="dissolution")
a.axhline(0.0, color=INK2, lw=0.6)
a.set_xlim(0, 10); a.set_xticks(range(0, 11, 2))
a.set_ylim(-0.3, 1.45)
a.set_xlabel("pore volumes injected (PVI)")
a.set_ylabel(r"skin factor $s$")
a.legend(loc="upper left", ncol=2, handlelength=1.8, labelspacing=0.3, columnspacing=1.0, borderaxespad=0.2)
cf.grade(a); cf.rotulo(a, "(a) Skin from the absolute permeability"); a.title.set_fontsize(8.5)
# ---------------------------------------------------------------- (b) skin aparente em PVI = 10
casos = [("", r"$k_{rg}$ at end point", ("sapZeroGrad", "danoApGrad", "sapGrad")),
         ("_krg_estendido", r"$k_{rg}$ linear to 1", ("sapZeroKrgGrad", "danoApKrgGrad", "sapKrgGrad"))]
tx = lambda m: c3.MAC[m].replace("\\ensuremath{-}", "\u2212")
w = 0.5
for i, (suf, rot, ms) in enumerate(casos):
    mob, dano, tot = P[f"s_ap_sem_dano{suf}"], P[f"dano_em_s_ap{suf}"], P[f"s_ap{suf}"]
    assert abs(mob + dano - tot) < 5e-3, (mob, dano, tot)
    b.bar(i, mob, w, color=MUTED, alpha=0.55, lw=0, label="mobility term, $s_{\\mathrm{ap}}^0$" if i == 0 else None)
    b.bar(i, dano, w, color=COR["salt"], lw=0, label="damage term" if i == 0 else None)
    b.plot([i - w / 2 - 0.06, i + w / 2 + 0.06], [tot, tot], color=INK, lw=1.6, label="total, $s_{\\mathrm{ap}}$" if i == 0 else None)
    b.text(i, mob - 0.12, tx(ms[0]), ha="center", va="top", fontsize=8.0, color=INK2)
    b.text(i + w / 2 + 0.08, max(dano, 0.12), "+" + tx(ms[1]), ha="left", va="bottom", fontsize=8.0, color=COR["salt"])
    b.text(i + w / 2 + 0.08, tot + 0.04, tx(ms[2]), ha="left", va="bottom", fontsize=8.0, color=INK)
b.axhline(0.0, color=INK2, lw=0.6)
b.set_xticks(range(2)); b.set_xticklabels([r for _, r, _ in casos])
b.set_xlim(-0.55, 1.85)
b.set_ylim(-4.6, 2.7)
b.set_ylabel(r"apparent skin at PVI = 10")
b.legend(loc="upper left", handlelength=1.4, labelspacing=0.3, borderaxespad=0.2)
b.grid(color=GRID, lw=0.5, axis="y"); b.set_axisbelow(True)
cf.rotulo(b, "(b) Apparent skin at PVI = 10"); b.title.set_fontsize(8.5)
c3.fecha(fig, "skin-v3")
