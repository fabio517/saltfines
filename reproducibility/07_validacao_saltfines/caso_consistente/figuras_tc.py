# -*- coding: utf-8 -*-
"""Figuras da tese para o caso termodinamicamente consistente (TC), o caso padrao do saltfines.

Uso (depois de lanca_tc.sh e analisa_tc.py):
    PY=python3
    $PY figuras_tc.py                 # grava em thesis/Figures/tc-*.pdf
    $PY figuras_tc.py --saida DIR     # outro diretorio (PNG tambem, com --png)

Figuras (estilo de comum/figuras_tese.py: Times, 160 mm, fundo branco, rotulos em ingles):
    tc-front.pdf     (a) trajetoria da frente seca do TC-A e do TC-B entre os limites v_sol e v_cry;
                     (b) posicao entre os limites (beta_f, sal fantasma) contra tau_s v_D / dx, com os pontos do V09
    tc-profiles.pdf  perfis do TC-B (e do TC-A) em PVI = 10 junto ao poco
    tc-skin.pdf      (a) skin do TC-B contra S0 e S2 (rodadas longas do V12) em funcao do PVI;
                     (b) o mesmo contra a extensao da zona seca x_D
Entradas: resultados/*.json|npz, resultados/metricas_tc.json, V12 historico.csv, V09 analise_sf.json.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import csv
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
sys.path.insert(0, os.path.join(RAIZ, "comum"))
import figuras_tese as ft  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

RES = os.path.join(AQUI, "resultados")
PVI = 30.0
SAIDA_PADRAO = RP.THESIS_FIGURES_STR
INK, INK2, MUTED, BLUE, ORANGE, AQUA, BAND = ft.INK, ft.INK2, ft.MUTED, ft.BLUE, ft.ORANGE, ft.AQUA, ft.BAND
PURPLE = "#7b4fbf"


def carrega(rid):
    j = json.load(open(os.path.join(RES, rid + ".json"), encoding="utf-8"))
    z = np.load(os.path.join(RES, rid + ".npz"))
    return j, {k: z[k] for k in z.files}


def existe(rid):
    return os.path.exists(os.path.join(RES, rid + ".json"))


def v12(tag):
    linhas = [r for r in csv.DictReader(open(os.path.join(RAIZ, "V12_ponta_a_ponta", "resultados", "historico.csv")))
              if r["tag"] == tag]
    return {k: np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in linhas])
            for k in ("pvi", "skin_k", "skin_ap", "x_dry30")}


def fig_frente(saida, M):
    fig, axs = plt.subplots(1, 2, figsize=(ft.LARGURA, 2.7))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.90, bottom=0.17, wspace=0.32)
    ax = axs[0]
    a = M["TC-A"]
    va, vb = a["v_a_pvi"], a["v_b_pvi"]
    _, dA = carrega("TC-A")
    pv = dA["t"] / PVI
    x1 = dA["x_030"]                      # cruzamento interpolado de S_l = 0,30 (sem degraus de celula)
    # cunha dos limites ancorada na posicao medida em PVI 3
    i3 = int(np.argmin(np.abs(pv - 3.0)))
    p0, x0 = pv[i3], x1[i3]
    pp = np.linspace(p0, 10.0, 50)
    ax.fill_between(pp, x0 + vb * (pp - p0), x0 + va * (pp - p0), color=BAND, alpha=0.55, linewidth=0,
                    label=r"limits $v_{\mathrm{sol}}$ to $v_{\mathrm{cry}}$")
    ax.plot(pv, x1, color=INK, label="TC-A (salt and drying only)")
    if existe("TC-B"):
        _, dB = carrega("TC-B")
        ax.plot(dB["t"] / PVI, dB["x_030"], color=ORANGE, linestyle="--", label="TC-B (full model)")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.45)
    ax.set_xlabel("pore volumes injected (PVI)")
    ax.set_ylabel(r"dry-front position $x_D$")
    ax.legend(loc="upper left", fontsize=6.8)
    ft.grade(ax)
    ft.titulo(ax, "(a) Dry front, 1000 cells")
    ax.text(9.8, 0.25, rf"TC-A: $v_D = {a['v_pvi']['x_030']:.4f}$ per PVI" "\n"
            rf"$v_{{\mathrm{{sol}}}} = {vb:.4f}$, $v_{{\mathrm{{cry}}}} = {va:.4f}$", ha="right", va="bottom",
            fontsize=6.8, color=INK2)

    ax = axs[1]
    # V09: S2 (c_w fisico, c_g aparente, tau 0,2), L = 4, N = 80..640, com o MESMO teto de dt do TC (0,02)
    A09 = json.load(open(os.path.join(RAIZ, "V09_frente_seca_residual", "resultados", "analise_sf.json")))["dados"]["A"]
    s09 = A09["dt_efetivo_series"]
    xs9, ys9 = [], []
    for n in sorted(s09, key=int):
        r = s09[n]
        i = r["teto"].index(0.02)
        base = os.path.join(RAIZ, "V09_frente_seca_residual", "resultados", "sf", r["ids"][i])
        j9, z9 = json.load(open(base + ".json")), np.load(base + ".npz")
        seco = z9["s1_S_l"] < 1e-6
        sal = float(np.sum((z9["s1_Sa"] + z9["s1_phi"] * z9["s1_A"])[seco]) * j9["dx"])
        xs9.append(0.2 * r["v_dry"][i] / (4.0 / int(n)))
        ys9.append(j9["fantasma_int"] / sal)       # mesma medida do TC: volume de C > q / sal da zona seca
    ax.plot(xs9, ys9, "s-", color=MUTED, markerfacecolor="white", markersize=4, linewidth=0.9,
            label=r"V09, immobile brine")
    cores = {0.02: INK, 0.01: BLUE, 0.005: AQUA}
    vistos = set()
    for rid, r in M.items():
        if not rid.startswith("TC-A"):
            continue
        dtm = r["dt_max"]
        xr = 0.2 * (r["v_pvi"]["x_crit1"] / PVI) / r["dx"]
        rot = rf"TC-A, $\Delta t \leq {dtm:g}$" if dtm not in vistos else None
        vistos.add(dtm)
        mk = "o" if r["L"] > 50 else "^"
        oco = dtm == 0.01           # vazado, para nao esconder o ponto de dt 0,02 na mesma abscissa
        ax.plot([xr], [r["theta_vol"]], mk, color=cores.get(dtm, PURPLE), label=rot,
                markersize=(7 if oco else 5) if r["L"] > 50 else (6.5 if oco else 4.5),
                markerfacecolor="white" if oco else cores.get(dtm, PURPLE), markeredgewidth=1.1, zorder=3 if oco else 4)
    ax.plot([], [], "^", color=INK2, markersize=4.5, label=r"truncated domain $L' = 12$")
    ax.axhline(0.05, color=ORANGE, linewidth=0.8, linestyle=":")
    ax.text(0.0115, 0.056, "criterion 0.05", fontsize=6.6, color=ORANGE, va="bottom")
    ax.set_xscale("log")
    ax.set_xlim(0.01, 0.6)
    ax.set_ylim(0, 0.56)
    ax.set_xlabel(r"cells crossed during crystallisation, $\tau_s v_D/\Delta x$")
    ax.set_ylabel(r"salt crystallised after drying, $\vartheta_V$")
    ax.legend(loc="upper left", fontsize=6.5)
    ft.grade(ax)
    ft.titulo(ax, "(b) Phantom salt")
    nome = os.path.join(saida, "tc-front.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


def fig_perfis(saida, M):
    jB, dB = carrega("TC-B")
    x = dB["x"]
    k = -1
    pB = {n[2:]: dB[n][k] for n in dB if n.startswith("p_")}
    pA = None
    if existe("TC-A"):
        _, dA = carrega("TC-A")
        pA = {n[2:]: dA[n][k] for n in dA if n.startswith("p_")}
    par = jB["params"]
    c_s, phi0 = par["c_s"], par["porosidade"]
    fig, axs = plt.subplots(1, 3, figsize=(ft.LARGURA, 2.55))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.89, bottom=0.18, wspace=0.42)
    xm = 8.0
    sel = x <= xm
    xd = M["TC-B"]["x_030_final"]
    for ax in axs:
        ax.axvspan(0, xd, color="#f2f1ee", linewidth=0)
    ax = axs[0]
    ax.plot(x[sel], pB["S_l"][sel], color=BLUE, label=r"$S_\ell$")
    ax.plot(x[sel], pB["S_g"][sel], color=INK2, linewidth=1.0, label=r"$S_g$")
    om = np.where(pB["S_l"] > 0.05, pB["Y"] / np.maximum(pB["S_l"], 1e-12), np.nan) / c_s
    ax.plot(x[sel], om[sel], color=ORANGE, label=r"$\omega/c_s$")
    ax.axhline(par["omega_0"] / c_s, color=ORANGE, linewidth=0.7, linestyle=":")
    ax.set_xlim(0, xm)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"distance $x$")
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.62), fontsize=6.6)
    ft.grade(ax)
    ft.titulo(ax, "(a) Saturations, salinity")
    ax = axs[1]
    pl = M["TC-B"]["patamar"]
    ax.plot(x[sel], 1e3 * pB["Sa"][sel], color=INK, label=r"$\sigma_s$, TC-B")
    if pA is not None:
        ax.plot(x[sel], 1e3 * pA["Sa"][sel], color=INK, linestyle="--", linewidth=0.9, label=r"$\sigma_s$, TC-A")
    ax.plot(x[sel], 1e3 * pB["Sf"][sel], color=AQUA, label=r"$\sigma_f$, TC-B")
    ax.axhline(1e3 * pl["teto_fechado"], color=MUTED, linewidth=0.8, linestyle=":")
    ax.text(xm - 0.1, 1e3 * pl["teto_fechado"] + 0.25, "closed-cell ceiling", ha="right", va="bottom",
            fontsize=6.4, color=INK2)
    ax.set_xlim(0, xm)
    ax.set_ylim(0, 1e3 * max(float(np.max(pB["Sf"][sel])), pl["teto_fechado"]) * 1.25)
    ax.set_xlabel(r"distance $x$")
    ax.set_ylabel(r"retained solids $\times 10^{3}$")
    ax.legend(loc="upper right", fontsize=6.6)
    ft.grade(ax)
    ft.titulo(ax, "(b) Retained salt and fines")
    ax = axs[2]
    ax.plot(x[sel], pB["phi"][sel] / phi0, color=INK2, linewidth=1.0, label=r"$\phi/\phi_0$")
    ax.plot(x[sel], pB["kappa"][sel], color=PURPLE, label=r"$k/k_0$")
    ax.set_xlim(0, xm)
    ax.set_ylim(0, 1.1)
    ax.set_xlabel(r"distance $x$")
    ax.legend(loc="center right", fontsize=6.6)
    ft.grade(ax)
    ft.titulo(ax, "(c) Porosity, permeability")
    nome = os.path.join(saida, "tc-profiles.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


def fig_skin(saida, M):
    fig, axs = plt.subplots(1, 2, figsize=(ft.LARGURA, 2.65))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.91, bottom=0.17, wspace=0.30)
    series = []
    for tag, rot, cor, ls in (("L_S0_N400", "S0 (declared), 400 cells", INK, "-"),
                              ("L_S2_N400", "S2, 400 cells", ORANGE, "-")):
        h = v12(tag)
        series.append((rot, cor, ls, h["pvi"], h["skin_k"], h["x_dry30"]))
    for rid, rot, cor, ls in (("TC-B_V12L_N400", "TC, 400 cells", AQUA, "-"),
                              ("TC-B", "TC, 1000 cells (default)", AQUA, "--")):
        if existe(rid):
            j, d = carrega(rid)
            pv = np.array([s["pvi_100"] for s in j["amostras"]])
            sk = np.array([s["skin_k"] for s in j["amostras"]])
            ts = d["amostra_t"]
            xd = np.interp(ts, d["t"], d["x_030"])
            series.append((rot, cor, ls, pv, sk, xd))
    ax = axs[0]
    for rot, cor, ls, pv, sk, xd in series:
        ax.plot(pv, sk, color=cor, linestyle=ls, label=rot)
    ax.set_xscale("log")
    ax.set_xlim(0.015, 12)
    ax.set_ylim(0, 420)
    ax.set_xlabel("pore volumes injected (PVI)")
    ax.set_ylabel(r"skin factor $s$ (absolute permeability)")
    ax.legend(loc="upper left", fontsize=6.6)
    ft.grade(ax)
    ft.titulo(ax, "(a) Skin against injected volume")
    ax = axs[1]
    for rot, cor, ls, pv, sk, xd in series:
        ok = np.isfinite(xd) & (xd > 0)
        ax.plot(xd[ok], sk[ok], color=cor, linestyle=ls, label=rot)
    ax.set_xlim(0, 3.3)
    ax.set_ylim(0, 110)
    ax.set_xlabel(r"dry-front position $x_D$")
    ax.set_ylabel(r"skin factor $s$ (absolute permeability)")
    ft.grade(ax)
    ft.titulo(ax, "(b) Skin against extent of the dry zone")
    nome = os.path.join(saida, "tc-skin.pdf")
    fig.savefig(nome)
    plt.close(fig)
    return nome


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--saida", default=SAIDA_PADRAO)
    ap.add_argument("--png", action="store_true", help="grava tambem PNG (200 dpi) ao lado")
    a = ap.parse_args(argv)
    M = json.load(open(os.path.join(RES, "metricas_tc.json"), encoding="utf-8"))
    os.makedirs(a.saida, exist_ok=True)
    ft.estilo()
    feitos = []
    for f, req in ((fig_frente, ("TC-A",)), (fig_perfis, ("TC-B",)), (fig_skin, ("TC-B",))):
        if all(r in M for r in req):
            feitos.append(f(a.saida, M))
            if a.png:
                pass
    for n in feitos:
        print("gravado:", n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
