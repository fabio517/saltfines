# -*- coding: utf-8 -*-
"""Figura da comparacao MRST x saltfines x formas analiticas (resultados/comparacao_mrst.png e .pdf).

Codificacao fixa nos seis paineis: MRST = linha azul; saltfines = marcadores laranja; analitico = linha pontilhada verde.
Rode compara_linear.py e compara_radial.py antes.

Uso: python3 figura.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
sys.path.insert(0, RP.ANALISE_STR)
import comum_an as ca          # noqa: E402

AZUL, LARANJA, VERDE = "#2a78d6", "#eb6834", "#1baf7a"      # tres primeiras posicoes da paleta categorica validada
TINTA, TINTA2, GRADE = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": TINTA2, "axes.labelcolor": TINTA, "xtick.color": TINTA2, "ytick.color": TINTA2,
                     "text.color": TINTA, "axes.linewidth": 0.6, "axes.titlesize": 9, "axes.titleweight": "bold", "legend.frameon": False,
                     "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white", "font.family": "DejaVu Sans"})
MR = dict(color=AZUL, lw=1.6)
SF = dict(color=LARANJA, ls="none", marker="o", ms=3.6, mfc="white", mew=1.1)
AN = dict(color=VERDE, lw=1.6, ls=(0, (1.2, 1.6)))


def eixo(ax, titulo, xl, yl):
    ax.set_title(titulo, loc="left", pad=6)
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    ax.grid(True, color=GRADE, lw=0.5); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    R = json.load(open(RES / "compara_radial.json"))
    RL = json.load(open(RES / "compara_linear.json"))
    Z = np.load(RES / "compara_radial_series.npz")
    g = lambda a, b: Z[f"{a}__{b}"]
    d, p, am, _ = ca.carrega(RES / "vAGUA")
    o = sio.loadmat(RES / "lin_N1000.mat", squeeze_me=True, struct_as_record=False)
    L, rw, rs = p["domain_length"], p["r_w"], p["r_skin"]
    mr = "rad_t1_N1000" if "mrst_rad_t1_N1000" in R else "rad_t1_N500"
    fig, axs = plt.subplots(2, 3, figsize=(10.4, 6.3))

    # (a) deslocamento no dominio linear, 0,2 VP
    ax = axs[0, 0]
    pv_s = np.array([a["pvi"] for a in am])
    i = int(np.argmin(np.abs(pv_s - 0.2)))
    cw, cg = p["c_w"], p["c_g"]
    Sl = np.linspace(RL["analitico_omega0"]["S_l_frente"], 1 - RL["analitico_omega0"]["S_g_choque"], 4000)
    Se = np.clip((1 - Sl - p["s_gr"]) / (1 - p["s_gr"] - p["s_wr"]), 0, 1)
    krg, krw = p["krg_max"] * Se ** p["n_g"], p["krw_max"] * (1 - Se) ** p["n_w"]
    f = (krg / p["visc_gas"]) / (krg / p["visc_gas"] + krw / p["visc_water"])
    F, C = f * (1 - cw) + (1 - f) * cg, (1 - Sl) * (1 - cw) + Sl * cg
    vel = np.gradient(F, C)                                   # velocidade caracteristica dF/dC (fracao do dominio por VP)
    xs = 0.2 * vel
    xch = 0.2 * RL["analitico_omega0"]["v_choque"] / L
    ax.plot(np.r_[xs, xch, xch, 1.0], np.r_[Sl, Sl[-1], 1.0, 1.0], **AN, label="analytical")
    ax.plot(o["x"] / L, o["S_l"][i], **MR, label="MRST")
    ax.plot(d["x"][::25] / L, d["p_S_l"][i][::25], **SF, label="saltfines")
    eixo(ax, "(a) Displacement, linear domain, 0.2 PV", "distance / domain length", "brine saturation")
    ax.set_xlim(0, 1); ax.set_ylim(0.5, 1.03)
    ax.legend(loc="lower right", handlelength=2.4)

    # (b) raio seco
    ax = axs[0, 1]
    rD = lambda x: np.sqrt(rw ** 2 + (rs ** 2 - rw ** 2) * np.asarray(x) / L)
    pv = np.linspace(0, 10, 200)
    ax.plot(pv, rD(R["analitico"]["theta1"]["v_D"] * pv), **AN, label="analytical")
    h = g(mr, "hist")
    ax.plot(h[:, 0], rD(h[:, 7]), **MR, label="MRST")
    ax.plot(g("vGSAL", "pvi")[9::12], rD(g("vGSAL", "x_D")[9::12]), **SF, label="saltfines")
    eixo(ax, "(b) Dried radius", "pore volumes injected", "dried radius (m)")
    ax.set_xlim(0, 10); ax.set_ylim(0, 1.9)
    ax.legend(loc="lower right", handlelength=2.4)

    # (c) deposito de sal a 10 VP
    ax = axs[0, 2]
    rDa = R["analitico"]["r_D_10"]
    ax.plot([rw, rDa, rDa], [R["analitico"]["theta1"]["sigma_s"]] * 2 + [0], **AN, label="analytical")
    ax.plot(g(mr, "r"), g(mr, "sigma_s"), **MR, label="MRST")
    rr, ss = g("vGSAL", "r"), g("vGSAL", "sigma_s")
    k = np.unique(np.r_[0, np.arange(4, len(rr), 22)])
    ax.plot(rr[k], ss[k], **SF, label="saltfines")
    eixo(ax, "(c) Retained salt at 10 PV", "radius (m)", "retained salt (fraction of bulk volume)")
    ax.set_xscale("log"); ax.set_xlim(rw, 3); ax.set_ylim(0, 0.0135)
    ax.set_xticks([0.1, 0.3, 1, 3]); ax.set_xticklabels(["0.1", "0.3", "1", "3"])
    ax.legend(loc="lower left", handlelength=2.4)

    # (d) skin do sal
    ax = axs[1, 0]
    sig = R["analitico"]["theta1"]["sigma_s"]
    kk = ca.kc(np.array([p["porosidade"] - sig]), p)[0] / (1 + 9.445039518784661 * sig)
    ax.plot(pv[1:], (1 / kk - 1) * np.log(rD(R["analitico"]["theta1"]["v_D"] * pv[1:]) / rw), **AN, label="closed form")
    ax.plot(h[:, 0], h[:, 3], **MR, label="MRST")
    ax.plot(g("vGSAL", "pvi")[9::12], g("vGSAL", "s")[9::12], **SF, label="saltfines")
    eixo(ax, "(d) Skin of the salt", "pore volumes injected", "skin factor")
    ax.set_xlim(0, 10); ax.set_ylim(0, 0.85)
    ax.legend(loc="lower right", handlelength=2.4)

    # (e) skin aparente, com e sem dano
    ax = axs[1, 1]
    ax.plot(h[:, 0], h[:, 4], **MR, label="MRST, from the well pressure")
    ax.plot(g("vGSAL", "pvi")[9::12], g("vGSAL", "s_ap")[9::12], **SF, label="saltfines, from the saved fields")
    if "mrst_rad_agua_N1000" in R:
        ha = g("rad_agua_N1000", "hist")
        ax.plot(ha[:, 0], ha[:, 4], **MR)
    ax.plot(g("vGAGUA", "pvi")[15::12], g("vGAGUA", "s_ap")[15::12], **SF)
    eixo(ax, "(e) Apparent skin", "pore volumes injected", "apparent skin factor")
    ax.set_xlim(0, 10); ax.set_ylim(-3.6, -1.4)
    ax.annotate("with salt damage", (6.0, -3.19), (5.2, -2.72), color=TINTA2, fontsize=8, arrowprops=dict(arrowstyle="-", color=TINTA2, lw=0.6))
    ax.annotate("no damage", (3.0, -3.28), (0.6, -3.5), color=TINTA2, fontsize=8, arrowprops=dict(arrowstyle="-", color=TINTA2, lw=0.6))
    ax.legend(loc="upper right", handlelength=2.4)

    # (f) velocidade da frente com o refino
    ax = axs[1, 2]
    ns = [n for n in (500, 1000, 2000) if f"mrst_rad_t1_N{n}" in R]
    ax.axhline(R["analitico"]["theta1"]["v_D"], **AN, label="analytical")
    ax.plot(ns, [R[f"mrst_rad_t1_N{n}"]["v_D_7a10"] for n in ns], marker="s", ms=4.5, **MR, label="MRST")
    sf = {500: "saltfines_vGSAL500", 1000: "saltfines_vGSAL", 2000: "saltfines_vGSAL2000"}
    nf = [n for n in sf if sf[n] in R]
    ax.plot(nf, [R[sf[n]]["v_D_7a10"] for n in nf], **{**SF, "ls": "-", "lw": 0.9, "ms": 5}, label="saltfines")
    eixo(ax, "(f) Speed of the evaporation front", "cells (mesh uniform in ln r)", "length units per pore volume")
    ax.set_xscale("log"); ax.set_xticks([500, 1000, 2000]); ax.set_xticklabels(["500", "1000", "2000"]); ax.minorticks_off()
    ax.set_xlim(420, 2400); ax.set_ylim(0.288, 0.304)
    ax.legend(loc="lower left", handlelength=2.4)

    fig.tight_layout(w_pad=2.0, h_pad=2.2)
    fig.savefig(RES / "comparacao_mrst.png", dpi=200)
    fig.savefig(RES / "comparacao_mrst.pdf")
    print("ok", mr, ns, nf)


if __name__ == "__main__":
    main()
