# -*- coding: utf-8 -*-
"""Efeito da pressao capilar, rodadas do MRST (figures/mrst-capillary.pdf), 17,8 x 12,6 cm, quatro paineis, no estilo das
figuras do artigo. Os mesmos paineis de 10_verificacao_mrst/figura_cap.py:
(a) conferencia contra Kelly e Mathias (2018): patamar de sal na regiao seca (mediana de sigma_s/phi_0 na metade externa,
    em ln r, da regiao seca) relativo ao valor sem pressao capilar, contra o numero capilar, em 5 VP; linhas = curvas deles
    extraidas do tracado vetorial do PDF (Figs. 6 e 7; km2018_vetor.py); simbolos = MRST com os mesmos parametros. As curvas sao identificadas pelo conjunto de permeabilidades relativas: a do conjunto Otway e a curva
    que a Fig. 7 deles rotula "Viking no. 1", e a do conjunto Viking no. 1 e a rotulada "Otway" (rotulos que parecem trocados;
    ver analise/mrst.py e a Tabela S9);
(b) caso base, so sal: sal retido em 10 VP para varios numeros capilares (em Ca = 0,2 o sal sai da escala junto ao poco);
(c) caso base: skin do sal contra os volumes porosos injetados; Ca = 0,3 tracejado (o skin depende da malha) e Ca = 0,2
    traco-ponto (uma so rodada, com a primeira celula no piso de porosidade da lei de permeabilidade; sai da escala);
(d) caso base em 10 VP: skin do sal, patamar de sal e raio seco relativos ao caso sem pressao capilar; o skin em Ca = 0,3 com
    simbolo vazio (depende da malha) e sem o ponto de 0,2 (uma so rodada, fora da escala). O painel (b) nao tem
    qualificativo de malha: o sal retido converge (Tabela S10).
A varredura em Ca usa a curva capilar adimensional fixa (P_cd proporcional a P_c0; caso_cap.m).
Dados (so leitura): 10_verificacao_mrst/resultados (base_*.mat, km2018_digitalizado.json) e analise/resultados/mrst.json.
Uso: OMP_NUM_THREADS=1 python3 fig_mrst_capilar.py"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio
from matplotlib.lines import Line2D

import comum_v2 as c2
from comum_v2 import cf

# caminhos relativos a este script (figures/scripts): a figura e os dados do artigo saem da copia em que ele esta
ANALISE = Path(__file__).resolve().parents[2] / "analise"
sys.path.insert(0, str(ANALISE))
import comum_an as ca          # noqa: E402
FIG = ca.RP.FIG_OUT

plt = cf.estilo()
RES = ca.R10
N = json.load(open(ca.OUT / "numeros.json", encoding="utf-8"))
M = json.load(open(ca.OUT / "mrst.json", encoding="utf-8"))
D = json.load(open(RES / "km2018_digitalizado.json", encoding="utf-8"))
K, CB = M["kelly_mathias"], M["capilar_base"]
PVI_BASE = M["pvi"]["base"]
assert abs(CB["rodadas"]["2p35"]["s"] - N["capSBase"]["bruto"]) < 1e-12 and abs(CB["rodadas"]["0p2"]["s"] - N["capSDoisDec"]["bruto"]) < 1e-12

fig, axs = plt.subplots(2, 2, figsize=(cf.PAG, 12.6 * cf.CM))
fig.subplots_adjust(left=0.07, right=0.985, top=0.955, bottom=0.075, wspace=0.24, hspace=0.42)

# (a) conferencia contra Kelly e Mathias
ax = axs[0, 0]
curvas = (("fig6 vermelha, envoltoria superior (150 ppt, 1000 m)", "v", c2.BLUE, "km", "s",
           "their Table 2 set: Fig. 6"),
          ("fig7 ciano (legenda: Viking no. 1)", "c30", c2.ORANGE, "ot", "o",
           "Otway set: Fig. 7, \u2018Viking no. 1\u2019"),
          ("fig7 vermelha (legenda: Otway)", "c30", c2.AQUA, "vk", "^",
           "Viking no. 1 set: Fig. 7, \u2018Otway\u2019"))
alcas = []
for chave, campo, cor, fam, mk, rot in curvas:
    d = D[chave]
    ax.plot(np.array(d["ca"]), np.array(d[campo]) / d["patamar"], color=cor, lw=1.2)
    R = K["rodadas"][fam]
    cs = [c for c in R if c != "inf"]
    xs = [R[c]["Ca"] for c in cs]
    ys = [R[c]["C30_local_sobre_inf"] for c in cs]               # patamar local, a medida da Tabela S8
    for x_, y_ in zip(xs, ys):
        q = next(q for q in K["pontos"] if q["familia"] == fam and abs(q["Ca"] - x_) < 1e-9)
        assert abs(q["mrst"] - y_) < 1e-12                          # os mesmos valores da Tabela S8
    ax.plot(xs, ys, ls="none", marker=mk, ms=4.2, mfc="white", mec=cor, mew=1.1)
    alcas.append(Line2D([], [], color=cor, lw=1.2, marker=mk, ms=4.2, mfc="white", mec=cor, mew=1.1, label=rot))
ax.set_xscale("log"); ax.set_xlim(0.1, 10); ax.set_ylim(0.9, 3.0)
ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10]); ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10"]); ax.minorticks_off()
ax.set_xlabel("capillary number Ca"); ax.set_ylabel("salt of the dried region / no $P_c$")
ax.legend(handles=alcas, loc="upper right", handlelength=2.0, labelspacing=0.35,
          title="symbols: MRST, 5 PV, salt plateau\nlines: Kelly and Mathias (2018),\nfigure and printed label", alignment="left")
cf.rotulo(ax, "(a) Check against Kelly and Mathias (2018)")

# caso base: um so tom, do claro (Ca alto) ao escuro (Ca baixo); sem pressao capilar em preto pontilhado
cas = ("inf", "2p35", "1", "0p5", "0p3", "0p2")
tons = {"inf": c2.INK, "2p35": "#9cc4f2", "1": "#62a0e8", "0p5": "#2a78d6", "0p3": "#1a56a3", "0p2": "#0b2f63"}
rot = {"inf": "no capillary pressure", "2p35": "Ca = 2.35 (base case)", "1": "Ca = 1", "0p5": "Ca = 0.5", "0p3": "Ca = 0.3",
       "0p2": "Ca = 0.2"}
est = {c: "-" for c in cas}
est.update({"inf": (0, (1.2, 1.4)), "0p3": (0, (4, 2)), "0p2": (0, (6, 1.5, 1.2, 1.5))})
rot_b = dict(rot)                                                  # (b): sal retido, que converge na malha: sem qualificativo
rot_b["0p2"] = "Ca = 0.2 (one run)"
rot["0p3"] = "Ca = 0.3 (skin mesh-dependent)"                      # (c): o skin
rot["0p2"] = "Ca = 0.2 (one run)"
mats = {c: sio.loadmat(RES / f"base_{c}.mat", squeeze_me=True, struct_as_record=False) for c in cas}

ax = axs[0, 1]
for c in cas:
    o = mats[c]
    i = int(np.argmin(np.abs(o["pvi"] - PVI_BASE)))
    assert abs(o["pvi"][i] - PVI_BASE) < 1e-6
    ax.plot(o["r"], o["sigma_s"][i], color=tons[c], lw=1.1, ls=est[c], label=rot_b[c])
ax.set_xscale("log"); ax.set_xlim(0.1, 3); ax.set_ylim(0, 0.04)
ax.set_xticks([0.1, 0.3, 1, 3]); ax.set_xticklabels(["0.1", "0.3", "1", "3"]); ax.minorticks_off()
ax.set_xlabel("radius (m)"); ax.set_ylabel(r"retained salt $\sigma_s$")
ax.legend(loc="upper right", handlelength=2.2, labelspacing=0.3)
cf.rotulo(ax, "(b) Base case, salt only: retained salt at 10 PV")

ax = axs[1, 0]
for c in cas:
    h = mats[c]["hist"]
    ax.plot(h[:, 0], h[:, 3], color=tons[c], lw=1.1, ls=est[c], label=rot[c])
ax.set_xlim(0, 10); ax.set_ylim(0, 1.6)
ax.annotate("Ca = 0.2: off scale (%.2f at 10 PV)" % CB["rodadas"]["0p2"]["s"], (0.35, 1.55), color=c2.INK2, fontsize=7.0, va="top")
ax.set_xlabel("pore volumes injected"); ax.set_ylabel(r"skin of the salt $s$")
ax.legend(loc="lower right", handlelength=2.2, ncol=2, columnspacing=1.0, labelspacing=0.3)
cf.rotulo(ax, "(c) Base case: skin of the salt")

ax = axs[1, 1]
B = CB["rodadas"]
xs = [B[c]["Ca"] for c in cas[1:]]
ax.axhline(1.0, color=c2.INK2, lw=0.6)
ax.axvline(CB["Ca"], color=c2.INK2, lw=0.6, ls=(0, (4, 3)))
conv = ("2p35", "1", "0p5")                                         # skin que converge na malha (Tabela S10)
ax.plot([B[c]["Ca"] for c in conv + ("0p3",)], [B[c]["s_sobre_inf"] for c in conv + ("0p3",)], color=c2.BLUE, lw=1.2, label="skin of the salt")
ax.plot([B[c]["Ca"] for c in conv], [B[c]["s_sobre_inf"] for c in conv], color=c2.BLUE, ls="none", marker="o", ms=4.0)
ax.plot([B["0p3"]["Ca"]], [B["0p3"]["s_sobre_inf"]], color=c2.BLUE, ls="none", marker="o", ms=4.0, mfc="white", mew=1.0)
ax.annotate("mesh-dependent", (B["0p3"]["Ca"], B["0p3"]["s_sobre_inf"]), (0.33, 1.72), color=c2.INK2, fontsize=7.0,
            arrowprops=dict(arrowstyle="-", color=c2.INK2, lw=0.6))
ax.annotate("Ca = 0.2: skin off scale\n(one run)", (0.205, 1.97), color=c2.INK2, fontsize=7.0, va="top")
ax.plot(xs, [B[c]["C30_local_sobre_inf"] for c in cas[1:]], color=c2.AQUA, lw=1.2, marker="^", ms=4.0, mfc="white", mew=1.0,
        label="salt plateau")
ax.plot(xs, [B[c]["r_D_sobre_inf"] for c in cas[1:]], color=c2.ORANGE, lw=1.2, marker="s", ms=3.8, mfc="white", mew=1.0,
        label="dried radius")
ax.set_xscale("log"); ax.set_xlim(0.15, 4); ax.set_ylim(0.6, 2.0)
ax.set_xticks([0.2, 0.3, 0.5, 1, 2.35]); ax.set_xticklabels(["0.2", "0.3", "0.5", "1", "2.35"]); ax.minorticks_off()
ax.set_xlabel("capillary number Ca"); ax.set_ylabel("ratio to no capillary pressure")
ax.annotate("base case", (CB["Ca"], 1.90), (1.1, 1.90), color=c2.INK2, fontsize=7.0, va="center",
            arrowprops=dict(arrowstyle="-", color=c2.INK2, lw=0.6))
ax.legend(loc="center", bbox_to_anchor=(0.70, 0.55), handlelength=2.2)
cf.rotulo(ax, "(d) Base case at 10 PV: effect of capillary pressure")

for a in axs.flat:
    cf.grade(a)
cf.proibidas(fig)
(FIG / "previews").mkdir(exist_ok=True)
fig.savefig(FIG / "mrst-capillary.pdf"); fig.savefig(FIG / "previews" / "mrst-capillary.png", dpi=300)
print("mrst-capillary.pdf: s/inf em Ca 2,35 = %.4f, em 0,2 = %.4f; corpo minimo %.1f pt" % (
    B["2p35"]["s_sobre_inf"], B["0p2"]["s_sobre_inf"], cf.corpo_minimo(fig)))
