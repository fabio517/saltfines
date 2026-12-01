# -*- coding: utf-8 -*-
"""Figura do efeito da pressao capilar (resultados/capilaridade_mrst.png e .pdf).

(a) fracao de sal na regiao seca, relativa ao valor sem pressao capilar, contra o numero capilar: curvas de Kelly e Mathias
    (2018, Figs. 6 e 7, digitalizadas em resultados/km2018_digitalizado.json) e rodadas do MRST com os mesmos parametros;
(b) caso base do artigo: sal retido a 10 VP para varios numeros capilares;
(c) caso base: skin do sal contra os volumes porosos injetados;
(d) caso base a 10 VP: skin do sal e raio seco relativos ao caso sem pressao capilar, contra o numero capilar.

Uso: python3 figura_cap.py
"""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio

import compara_cap as cc

RES = Path(__file__).resolve().parent / "resultados"
AZUL, LARANJA, VERDE = "#2a78d6", "#eb6834", "#1baf7a"
TINTA, TINTA2, GRADE = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": TINTA2, "axes.labelcolor": TINTA, "xtick.color": TINTA2, "ytick.color": TINTA2,
                     "text.color": TINTA, "axes.linewidth": 0.6, "axes.titlesize": 9, "axes.titleweight": "bold", "legend.frameon": False,
                     "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white", "font.family": "DejaVu Sans"})


def eixo(ax, titulo, xl, yl):
    ax.set_title(titulo, loc="left", pad=6)
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    ax.grid(True, color=GRADE, lw=0.5); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main(pvi_km=5.0, pvi_base=10.0):
    D = json.load(open(RES / "km2018_digitalizado.json"))
    fig, axs = plt.subplots(2, 2, figsize=(8.6, 6.6))

    # (a) conferencia contra Kelly e Mathias
    ax = axs[0, 0]
    curvas = (("fig6 vermelha, envoltoria superior (150 ppt, 1000 m)", "v", AZUL, "km", "s", "their Table 2 set"),
              ("fig7 ciano (legenda: Viking no. 1)", "c30", LARANJA, "ot", "o", "Otway parameters"),
              ("fig7 vermelha (legenda: Otway)", "c30", VERDE, "vk", "^", "Viking no. 1 parameters"))
    for chave, campo, cor, fam, mk, rot in curvas:
        d = D[chave]
        ca, v = np.array(d["ca"]), np.array(d[campo]) / d["patamar"]
        ax.plot(ca, v, color=cor, lw=1.4)
        ref = cc.le(f"{fam}_inf", pvi_km)
        xs, ys = [], []
        for c in cc.FAM[fam]:
            q = cc.le(f"{fam}_{c}", pvi_km) if c != "inf" else None
            if q is not None and ref is not None and abs(q["pvi"] - pvi_km) < 1e-6:
                xs.append(q["Ca"]); ys.append(q["C30_local"] / ref["C30_local"])      # patamar local, como no artigo
        ax.plot(xs, ys, ls="none", marker=mk, ms=5.5, mfc="white", mec=cor, mew=1.3, label=rot)
    eixo(ax, "(a) Check against Kelly and Mathias (2018)", "capillary number", "salt fraction relative to no capillary pressure")
    ax.set_xscale("log"); ax.set_xlim(0.1, 10); ax.set_ylim(0.9, 3.0)
    ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10]); ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10"]); ax.minorticks_off()
    ax.legend(loc="upper right", handlelength=1.2, title="lines: their curves (Figs 6 and 7)\nsymbols: MRST, same parameters", title_fontsize=7.5)

    # caso base
    cas = [c for c in ("inf", "2p35", "1", "0p5", "0p3", "0p2") if (RES / f"base_{c}.mat").exists()]
    # numero capilar e uma grandeza ordenada: um so tom, do claro (Ca alto) ao escuro (Ca baixo); sem pressao capilar em preto pontilhado
    tons = {"inf": "#0b0b0b", "2p35": "#9cc4f2", "1": "#62a0e8", "0p5": "#2a78d6", "0p3": "#1a56a3", "0p2": "#0b2f63"}
    rot = {"inf": "no capillary pressure", "2p35": "Ca = 2.35 (base case)", "1": "Ca = 1", "0p5": "Ca = 0.5", "0p3": "Ca = 0.3", "0p2": "Ca = 0.2"}
    estilo = {"inf": (0, (1.2, 1.4)), "2p35": "-", "1": "-", "0p5": "-", "0p3": "-", "0p2": "-"}
    ax = axs[0, 1]
    for c in cas:
        o = sio.loadmat(RES / f"base_{c}.mat", squeeze_me=True, struct_as_record=False)
        i = int(np.argmin(np.abs(o["pvi"] - pvi_base)))
        if abs(o["pvi"][i] - pvi_base) > 1e-6:
            continue
        ax.plot(o["r"], o["sigma_s"][i], color=tons[c], lw=1.4, ls=estilo[c], label=rot[c])
    eixo(ax, "(b) Base case: retained salt at 10 PV", "radius (m)", "retained salt (fraction of bulk volume)")
    ax.set_xscale("log"); ax.set_xlim(0.1, 3); ax.set_ylim(0, 0.045)
    ax.set_xticks([0.1, 0.3, 1, 3]); ax.set_xticklabels(["0.1", "0.3", "1", "3"]); ax.minorticks_off()
    ax.legend(loc="upper right", handlelength=2.2, ncol=2, fontsize=7.5, columnspacing=1.2)

    ax = axs[1, 0]
    for c in [c for c in cas if c != "0p2"]:          # em Ca = 0,2 a face do poco entope e o skin (9 nesta malha) sai da escala
        o = sio.loadmat(RES / f"base_{c}.mat", squeeze_me=True, struct_as_record=False)
        h = o["hist"]
        ax.plot(h[:, 0], h[:, 3], color=tons[c], lw=1.4, ls=estilo[c], label=rot[c])
    eixo(ax, "(c) Base case: skin of the salt", "pore volumes injected", "skin factor")
    ax.set_xlim(0, 10); ax.set_ylim(0, 1.6)
    ax.legend(loc="lower right", handlelength=2.2, ncol=2, fontsize=7.5, columnspacing=1.2)

    ax = axs[1, 1]
    ref = cc.le("base_inf", pvi_base)
    xs, s_, r_ = [], [], []
    for c in cas:
        if c in ("inf", "0p2"):
            continue
        q = cc.le(f"base_{c}", pvi_base)
        if q is not None and abs(q["pvi"] - pvi_base) < 1e-6:
            xs.append(q["Ca"]); s_.append(q["s"] / ref["s"]); r_.append(q["r_D"] / ref["r_D"])
    ax.axhline(1.0, color=TINTA2, lw=0.6)
    ax.axvline(2.35, color=TINTA2, lw=0.6, ls=(0, (4, 3)))
    ax.plot(xs, s_, color=AZUL, lw=1.4, marker="o", ms=5, label="skin of the salt")
    ax.plot(xs, r_, color=LARANJA, lw=1.4, marker="s", ms=4.5, mfc="white", mew=1.2, label="dried radius")
    eixo(ax, "(d) Base case at 10 PV: effect of capillary pressure", "capillary number", "ratio to no capillary pressure")
    ax.set_xscale("log"); ax.set_xlim(0.15, 4); ax.set_ylim(0.6, 2.0)
    ax.set_xticks([0.2, 0.3, 0.5, 1, 2.35]); ax.set_xticklabels(["0.2", "0.3", "0.5", "1", "2.35"]); ax.minorticks_off()
    ax.text(0.165, 1.62, "Ca = 0.2: well face\nplugged, off scale;\nCa = 0.3: mesh-dependent", fontsize=7.5, color=TINTA2, ha="left", va="top")
    ax.annotate("base case", (2.35, 1.90), (1.1, 1.90), color=TINTA2, fontsize=8, va="center", arrowprops=dict(arrowstyle="-", color=TINTA2, lw=0.6))
    ax.legend(loc="center", bbox_to_anchor=(0.62, 0.62), handlelength=2.2)

    fig.tight_layout(w_pad=2.0, h_pad=2.2)
    fig.savefig(RES / "capilaridade_mrst.png", dpi=200)
    fig.savefig(RES / "capilaridade_mrst.pdf")
    print("ok", cas)


if __name__ == "__main__":
    main()
