# -*- coding: utf-8 -*-
"""Figuras de aplicabilidade dos fechamentos do saltfines frente aos dados termodinamicos.

Seis figuras, cada uma com os dados termodinamicos (PHREEQC 3.8.6 com pitzer.dat, experimentos e correlacoes) e,
por cima, as constantes do modelo nos conjuntos S0 (declarado) a S3 (calibrados pelo PHREEQC):

  1. phreeqc-thermo-reference  o PHREEQC como referencia: solubilidade do CO2 e agua na fase CO2 contra as medidas
                               compiladas por Spycher et al. (2003) (65 linhas: 50 de x_CO2 e 50 de y_H2O) e efeito
                               salino a 50 C
                               contra as correlacoes de Duan e Sun e de Rumpf (bateria, grupo A1)
  2. phreeqc-thermo-path       c_g, c_w e omega ao longo do caminho de evaporacao a 50 C e 150 atm (V01)
  3. phreeqc-thermo-window     c_s, c_g, c_w e c_e em temperatura e pressao, na salinidade do modelo, com os
                               casos de campo da bateria (B6) (termo_dados.py)
  4. phreeqc-thermo-drying     celula 0D: agua retirada contra o CO2 seco e halita contra o volume de salmoura
                               retirado; PHREEQC (B3, B1) contra rodadas do modelo (V07)
  5. phreeqc-thermo-carbonate  calcita em equilibrio contra o CO2 dissolvido (lote fechado) contra o fechamento
                               linear c_eq = c_e chi/c_g (termo_dados.py)
  6. phreeqc-thermo-profiles   fechamentos fisicos na salinidade local dos perfis simulados (V12) divididos pelas
                               constantes calibradas na salinidade do aquifero

Saidas: PDF em --tese (padrao: $SALTFINES_REPRO_OUTPUT/thesis_figures) e PNG em
resultados_gerais/figuras/termo_*.png; os numeros citados no texto em resultados_gerais/termo/numeros_figuras.json.
O script so le resultados armazenados (rode antes comum/termo_dados.py) e confere por assercao os valores que a
tese e o relatorio citam.

Uso:
  OMP_NUM_THREADS=1 python3 comum/figuras_termo.py [--tese DIR] [--png DIR]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import csv
import gzip
import json
import math
import os
import sys

import numpy as np

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ)
from comum import figuras_tese as ft  # noqa: E402  (estilo, cores e largura das figuras da tese)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

BATERIA = os.path.dirname(RAIZ)
TESE_PADRAO = RP.THESIS_FIGURES_STR
PNG_PADRAO = os.path.join(RAIZ, "resultados_gerais", "figuras")
NUM = {}

M_NACL, M_CO2, M_H2O = 58.4428, 44.0095, 18.0153
INK, INK2, MUTED, GRID = ft.INK, ft.INK2, ft.MUTED, ft.GRID
COR = {"S0": INK, "S1": ft.BLUE, "S1g": ft.BLUE, "S2": ft.ORANGE, "S3": ft.AQUA}
LS = {"S0": (0, (5, 2.2)), "S1": (0, (6, 1.6, 1.2, 1.6)), "S1g": (0, (1.2, 1.6)),
      "S2": (0, (6, 1.6, 1.2, 1.6)), "S3": (0, (6, 1.6, 1.2, 1.6))}
REF = dict(color=INK2, linewidth=1.8, solid_capstyle="round")


# ---------------------------------------------------------------------------------------------------------------
def ler_csv(*p):
    with open(os.path.join(*p), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def ler_json(*p):
    with open(os.path.join(*p), encoding="utf-8") as fh:
        return json.load(fh)


def f(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", None) else float("nan")


def confere(valor, alvo, tol, nome):
    if not math.isclose(valor, alvo, rel_tol=tol):
        raise SystemExit(f"valor armazenado mudou: {nome} = {valor!r}, esperado {alvo!r}")
    NUM[nome] = valor


def constantes():
    c = ler_json(RAIZ, "V01_ancoras", "resultados", "conjuntos.json")["conjuntos"]
    s0 = {"c_s": 0.26, "omega_0": 0.13, "c_g": 0.16, "c_w": 0.08, "c_e": 0.015}   # Params.legado() (saltfines; padrao ate 16/10/2026)
    out = {"S0": s0}
    for k in ("S1", "S1g", "S2", "S3"):
        d = dict(s0)
        d.update(c[k]["overrides"])
        out[k] = d
    return out


SET = constantes()
MAPA = {k: v["valor"] for k, v in ler_json(RAIZ, "V01_ancoras", "resultados", "mapa_unidades.json")["dados"].items()
        if isinstance(v, dict) and "valor" in v}


def horizontal(ax, y, conj, texto, lado="right", va="bottom", dy=1.0, x=None):
    """Constante do modelo como reta horizontal, com rotulo direto sobre a reta (x em fracao do eixo)."""
    ax.axhline(y, color=COR[conj], linestyle=LS[conj], linewidth=1.15, zorder=2)
    if not texto:
        return
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    x = (0.985 if lado == "right" else 0.015) if x is None else x
    ax.text(x, y * dy, texto, transform=tr, ha=lado, va=va, fontsize=7.0, color=COR[conj], zorder=5)


def seta(ax, xy, xytext, texto, cor):
    ax.annotate(texto, xy=xy, xytext=xytext, fontsize=7.0, color=cor, ha="center", va="center", zorder=6,
                arrowprops=dict(arrowstyle="-", color=cor, linewidth=0.6, shrinkA=1, shrinkB=0))


def salva(fig, nome_pdf, nome_png, tese, png):
    if tese:
        fig.savefig(os.path.join(tese, nome_pdf + ".pdf"))
    if png:
        fig.savefig(os.path.join(png, nome_png + ".png"), dpi=200)
    plt.close(fig)
    print("gravado:", nome_pdf, "/", nome_png)


# ---------------------------------------------------------------------------------------------------------------
# 1. O PHREEQC como referencia
# ---------------------------------------------------------------------------------------------------------------
def fig_referencia(tese, png):
    A1 = os.path.join(BATERIA, "01_equilibrio_CO2_salmoura", "resultados")
    exp = [r for r in ler_csv(A1, "A1_exp_agua_pura.csv") if r["banco"] == "pitzer"]
    grade = ler_csv(A1, "A1_grade_CO2_salmoura.csv")
    cam = ler_csv(RAIZ, "V01_ancoras", "resultados", "caminho_evaporacao.csv")

    fig, ax = plt.subplots(1, 3, figsize=(ft.LARGURA, 2.35))
    fig.subplots_adjust(left=0.09, right=0.985, top=0.86, bottom=0.2, wspace=0.48)
    temps = sorted(set(f(r, "T_C") for r in exp))
    marc = dict(zip(temps, ["o", "s", "^", "D", "v"]))
    tons = dict(zip(temps, [MUTED, INK2, INK, "#2b2b2b", INK]))

    # (a) x_CO2
    xs = [r for r in exp if r["xCO2_exp"] and r["xCO2_phreeqc"]]
    for T in temps:
        sel = [r for r in xs if f(r, "T_C") == T]
        ax[0].plot([f(r, "xCO2_exp") for r in sel], [f(r, "xCO2_phreeqc") for r in sel], marc[T], ms=3.4,
                   mfc="white", mec=tons[T], mew=0.8, label=f"{T:g} °C", zorder=3)
    lim = (0.0, 0.032)
    ax[0].plot(lim, lim, color=MUTED, linewidth=0.8)
    for k in (0.95, 1.05):
        ax[0].plot(lim, [k * v for v in lim], color=MUTED, linewidth=0.6, linestyle=":")
    ax[0].set_xlim(lim)
    ax[0].set_ylim(lim)
    dev = [abs(f(r, "dev_x_phreeqc_pct")) for r in xs if f(r, "P_bar") >= 45.0]
    NUM["ref_x_n"] = len(xs)
    NUM["ref_x_n_P45"] = len(dev)
    NUM["ref_x_dev_medio_pct_P45"] = float(np.mean(dev))
    ax[0].text(0.04, 0.96, f"{len(xs)} points\nmean |dev| = {np.mean(dev):.1f}%\nover the {len(dev)} at P ≥ 45 bar",
               transform=ax[0].transAxes, va="top", fontsize=7.0, color=INK2)
    ax[0].set_xlabel(r"measured $x_{\mathrm{CO_2}}$ in water")
    ax[0].set_ylabel(r"PHREEQC $x_{\mathrm{CO_2}}$")
    ax[0].legend(loc="lower right", handletextpad=0.2, borderaxespad=0.2, fontsize=6.8)
    ft.titulo(ax[0], "(a) CO$_2$ in water, 40–100 °C")

    # (b) y_H2O
    ys = [r for r in exp if r["yH2O_exp"] and r["yH2O_phreeqc"]]
    for T in temps:
        sel = [r for r in ys if f(r, "T_C") == T]
        ax[1].plot([f(r, "yH2O_exp") for r in sel], [f(r, "yH2O_phreeqc") for r in sel], marc[T], ms=3.4,
                   mfc="white", mec=tons[T], mew=0.8, zorder=3)
    lim = (8e-4, 6e-2)
    ax[1].plot(lim, lim, color=MUTED, linewidth=0.8)
    for k in (0.9, 1.1):
        ax[1].plot(lim, [k * v for v in lim], color=MUTED, linewidth=0.6, linestyle=":")
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].set_xlim(lim)
    ax[1].set_ylim(lim)
    devy = [abs(f(r, "dev_y_phreeqc_pct")) for r in ys if f(r, "P_bar") >= 45.0]
    NUM["ref_y_n"] = len(ys)
    NUM["ref_y_n_P45"] = len(devy)
    NUM["ref_y_dev_medio_pct_P45"] = float(np.mean(devy))
    ax[1].text(0.04, 0.96, f"{len(ys)} points\nmean |dev| = {np.mean(devy):.1f}%\nover the {len(devy)} at P ≥ 45 bar",
               transform=ax[1].transAxes, va="top", fontsize=7.0, color=INK2)
    ax[1].set_xlabel(r"measured $y_{\mathrm{H_2O}}$ in the CO$_2$ phase")
    ax[1].set_ylabel(r"PHREEQC $y_{\mathrm{H_2O}}$ (Peng–Robinson)")
    ft.titulo(ax[1], "(b) Water in the CO$_2$ phase")

    # (c) efeito salino a 50 C, 150 bar, e o CO2 implicito pelas constantes do modelo
    for banco, ls, rot in (("pitzer", "-", "PHREEQC, pitzer"), ("phreeqc", ":", "PHREEQC, phreeqc.dat")):
        sel = sorted([r for r in grade if r["banco"] == banco and f(r, "T_C") == 50 and f(r, "P_bar") == 150],
                     key=lambda r: f(r, "m_NaCl"))
        kw = dict(REF) if banco == "pitzer" else dict(color=INK2, linewidth=1.0)
        ax[2].plot([f(r, "m_NaCl") for r in sel], [f(r, "m_CO2_molkgw") for r in sel], linestyle=ls, label=rot, **kw)
    sel = sorted([r for r in grade if r["banco"] == "pitzer" and f(r, "T_C") == 50 and f(r, "P_bar") == 150],
                 key=lambda r: f(r, "m_NaCl"))
    ax[2].plot([f(r, "m_NaCl") for r in sel], [f(r, "SP_DS_mCO2") for r in sel], "s", ms=3.2, mfc="white", mec=MUTED,
               mew=0.8, label=r"S–P model, Duan–Sun $\gamma$")
    ax[2].plot([f(r, "m_NaCl") for r in sel], [f(r, "SP_R_mCO2") for r in sel], "^", ms=3.4, mfc="white", mec=MUTED,
               mew=0.8, label=r"S–P model, Rumpf $\gamma$")
    nao_sat = [r for r in cam if f(r, "hal_com") <= 0.0]
    ax[2].plot([f(r, "m_com") for r in nao_sat], [f(r, "m_CO2") for r in nao_sat], color=MUTED, linewidth=0.9,
               linestyle="-", marker=".", markevery=8, ms=3.5, zorder=4, label="PHREEQC, path (V01, 150 atm)")
    NUM["ref_mCO2_PHREEQC_caminho_sat"] = f(nao_sat[-1], "m_CO2")
    NUM["ref_m_ultimo_nao_saturado"] = f(nao_sat[-1], "m_com")
    vbar = MAPA["Vbar_CO2"]
    m_ = np.array([f(r, "m_seco") for r in cam])
    vb = np.array([f(r, "v_seco_cm3_kgw") for r in cam])
    ok = m_ <= MAPA["m_sat_co2"] + 1e-9
    for conj, rot in (("S0", "S0 (declared)"), ("S1", "S1 (calibrated)")):
        chi = SET[conj]["c_g"]
        n = chi * vb[ok] / (vbar * (1.0 - chi))
        ax[2].plot(m_[ok], n, color=COR[conj], linestyle=LS[conj], linewidth=1.15)
        acima = conj == "S1"
        ax[2].text(m_[ok][-1], n[-1] * (1.1 if acima else 0.88), rot, ha="right", va="bottom" if acima else "top",
                   fontsize=7.0, color=COR[conj])
        NUM[f"ref_mCO2_implicito_{conj}_m0"] = float(n[0])
        NUM[f"ref_mCO2_implicito_{conj}_sat"] = float(n[-1])
    ax[2].axvline(2.5568, color=MUTED, linewidth=0.6, linestyle=":")
    ax[2].text(2.62, 0.33, "aquifer", fontsize=6.8, color=MUTED, rotation=90, va="bottom")
    ax[2].set_yscale("log")
    ax[2].set_ylim(0.3, 100)
    ax[2].set_xlim(0, 6.4)
    ax[2].set_xlabel("NaCl molality (mol kg$^{-1}$)")
    ax[2].set_ylabel("dissolved CO$_2$ (mol kg$^{-1}$)")
    ax[2].legend(loc="upper left", fontsize=6.5, handlelength=1.6, borderaxespad=0.1)
    ft.titulo(ax[2], "(c) Salting-out, 50 °C, 150 bar")
    for a in ax:
        ft.grade(a)
    confere(NUM["ref_mCO2_implicito_S1_m0"], MAPA["m_CO2_m0"], 1e-4, "ref_S1_reproduz_m_CO2_m0")
    salva(fig, "phreeqc-thermo-reference", "termo_referencia", tese, png)


# ---------------------------------------------------------------------------------------------------------------
# 2. Fechamentos ao longo do caminho de evaporacao (50 C, 150 atm)
# ---------------------------------------------------------------------------------------------------------------
def fig_caminho(tese, png):
    cam = ler_csv(RAIZ, "V01_ancoras", "resultados", "caminho_evaporacao.csv")
    b3 = ler_csv(RAIZ, "V07_celula0D", "resultados", "phreeqc_v07_B3_pacotes_50C.csv")
    m0, msat, msat_c = 2.5568, MAPA["m_sat"], MAPA["m_sat_co2"]
    mc = np.array([f(r, "m_com") for r in cam])
    ms = np.array([f(r, "m_seco") for r in cam])

    fig, ax = plt.subplots(1, 3, figsize=(ft.LARGURA, 2.45))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.80, bottom=0.18, wspace=0.42)
    xlim = (2.35, 6.55)

    # (a) c_g
    ok = mc <= msat_c + 1e-9
    ax[0].plot(mc[ok], [f(r, "c_g_ap") for r, k in zip(cam, ok) if k], label="PHREEQC, apparent", **REF)
    ax[0].plot(mc[ok], [f(r, "c_g_gas") for r, k in zip(cam, ok) if k], color=INK2, linewidth=1.1, linestyle="--",
               label="PHREEQC, gas volume")
    horizontal(ax[0], SET["S0"]["c_g"], "S0", "S0 declared, 0.16")
    horizontal(ax[0], SET["S1g"]["c_g"], "S1g", "S1g, 0.049")
    horizontal(ax[0], SET["S1"]["c_g"], "S1", "S1, 0.026", lado="left", va="bottom", dy=1.03, x=0.22)
    ax[0].set_yscale("log")
    ax[0].set_ylim(0.009, 0.3)
    ax[0].set_ylabel(r"$c_g$ (volume / brine volume)")
    ax[0].legend(loc="upper left", bbox_to_anchor=(0.0, 0.8), fontsize=6.6, handlelength=1.6)
    ft.titulo(ax[0], "(a) Dissolved CO$_2$")
    cg_sat = [f(r, "c_g_ap") for r, k in zip(cam, ok) if k][-1]          # ultimo ponto nao saturado (m = 6,1822)
    NUM["caminho_c_g_ap_m0"] = f(cam[0], "c_g_ap")
    NUM["caminho_c_g_ap_sat"] = cg_sat
    NUM["caminho_razao_S1_sobre_c_g_sat"] = SET["S1"]["c_g"] / cg_sat

    # (b) c_w
    vw = MAPA["V_w"]
    ok2 = ms <= msat + 1e-9
    ax[1].plot(ms[ok2], [f(r, "c_w_aw") for r, k in zip(cam, ok2) if k], label=r"PHREEQC, $y \propto a_w$", **REF)
    pts = [(f(r, "mNa"), f(r, "yH2O") * vw / (f(r, "gas_vm_cm3") * 1000.0)) for r in b3]
    pts = [p for p in pts if p[0] <= msat_c + 1e-6][::4]
    ax[1].plot([p[0] for p in pts], [p[1] for p in pts], "o", ms=2.8, mfc="white", mec=INK2, mew=0.7,
               label="PHREEQC, gas packets (B3)")
    horizontal(ax[1], SET["S0"]["c_w"], "S0", "S0 declared, 0.08")
    horizontal(ax[1], SET["S2"]["c_w"], "S2", "S2, 0.00156", dy=1.18)
    ax[1].set_yscale("log")
    ax[1].set_ylim(5e-4, 0.2)
    ax[1].set_ylabel(r"$c_w$ (water volume / gas volume)")
    ax[1].legend(loc="center left", bbox_to_anchor=(0.0, 0.42), fontsize=6.6, handlelength=1.6)
    ft.titulo(ax[1], "(b) Water carried by the gas")
    cw = [f(r, "c_w_aw") for r, k in zip(cam, ok2) if k]
    NUM["caminho_c_w_m0"] = cw[0]
    NUM["caminho_c_w_sat"] = cw[-1]
    NUM["caminho_c_w_queda_pct"] = 100.0 * (1.0 - cw[-1] / cw[0])

    # (c) sal dissolvido
    om_s = np.array([f(r, "omega_cr_seco") for r in cam])
    om_c = np.array([f(r, "omega_cr_com") for r in cam])
    ax[2].plot(ms, om_s, label="PHREEQC, CO$_2$-free", **REF)
    ax[2].plot(mc, om_c, color=INK2, linewidth=1.1, linestyle="--", label="PHREEQC, CO$_2$-saturated")
    horizontal(ax[2], SET["S0"]["c_s"], "S0", r"S0 declared $c_s$ = 0.26")
    horizontal(ax[2], SET["S1"]["c_s"], "S1", r"S1 $c_s$ = 0.149", va="bottom")
    for conj, mk in (("S0", "X"), ("S1", "o")):
        ax[2].plot([m0], [SET[conj]["omega_0"]], mk, ms=5, color=COR[conj], mec="white", mew=0.7, zorder=6)
    ax[2].annotate(r"$\omega_0$ (S0)", (m0, SET["S0"]["omega_0"]), xytext=(m0 + 0.75, 0.125), fontsize=7.0,
                   color=INK, arrowprops=dict(arrowstyle="-", color=INK, linewidth=0.6))
    ax[2].annotate(r"$\omega_0$ (S1)", (m0, SET["S1"]["omega_0"]), xytext=(m0 + 0.75, 0.03), fontsize=7.0,
                   color=ft.BLUE, arrowprops=dict(arrowstyle="-", color=ft.BLUE, linewidth=0.6))
    ax[2].set_ylim(0, 0.29)
    ax[2].set_ylabel(r"$\omega$ (crystal volume / brine volume)")
    ax[2].legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=6.6, handlelength=1.6)
    ft.titulo(ax[2], "(c) Dissolved salt")

    for a in ax:
        a.set_xlim(xlim)
        a.axvline(m0, color=MUTED, linewidth=0.6, linestyle=":")
        a.axvline(msat, color=MUTED, linewidth=0.6, linestyle=":")
        a.set_xlabel("NaCl molality (mol kg$^{-1}$)")
        ft.grade(a)
        sec = a.secondary_xaxis("top", functions=(lambda m: 1.0 - m0 / np.maximum(m, 1e-9),
                                                   lambda fw: m0 / np.maximum(1.0 - fw, 1e-9)))
        sec.set_xticks([0.0, 0.2, 0.4, 0.6])
        sec.tick_params(labelsize=6.8, colors=INK2, length=2)
        sec.set_xlabel("fraction of water evaporated", fontsize=7.0, color=INK2, labelpad=2)
    confere(NUM["caminho_c_w_m0"], 0.00156, 0.01, "caminho_c_w_m0_igual_S2")
    salva(fig, "phreeqc-thermo-path", "termo_caminho", tese, png)


# ---------------------------------------------------------------------------------------------------------------
# 3. Janela de temperatura e pressao, na salinidade do modelo, e casos de campo
# ---------------------------------------------------------------------------------------------------------------
def v_w_a5(T, P_bar):
    """Volume molar da agua pura (cm3/mol) por interpolacao bilinear da tabela A5 (m = 0)."""
    tab = [r for r in ler_csv(BATERIA, "01_equilibrio_CO2_salmoura", "tabelas", "A5_tabela_CO2_salmoura.csv")
           if f(r, "m_NaCl") == 0.0]
    Ts = sorted(set(f(r, "T_C") for r in tab))
    Ps = sorted(set(f(r, "P_bar") for r in tab))
    rho = {(f(r, "T_C"), f(r, "P_bar")): f(r, "rho_semCO2_kgm3") for r in tab}
    i = max(0, min(len(Ts) - 2, int(np.searchsorted(Ts, T) - 1)))
    j = max(0, min(len(Ps) - 2, int(np.searchsorted(Ps, P_bar) - 1)))
    t = (T - Ts[i]) / (Ts[i + 1] - Ts[i])
    p = (P_bar - Ps[j]) / (Ps[j + 1] - Ps[j])
    r = ((1 - t) * (1 - p) * rho[(Ts[i], Ps[j])] + t * (1 - p) * rho[(Ts[i + 1], Ps[j])]
         + (1 - t) * p * rho[(Ts[i], Ps[j + 1])] + t * p * rho[(Ts[i + 1], Ps[j + 1])])
    return M_H2O / (r / 1000.0)


CODIGOS = {"Utsira": "Ut", "Ketzin": "Ke", "InSalah": "IS", "Snohvit": "Sn", "PM2009": "PM", "Zeidouni": "Ze",
           "RioBonito": "RB", "BASE": "BB"}


def casos_campo():
    """Casos de campo da bateria (B6), cada um na propria salinidade: c_w e c_g aparente."""
    out = []
    for r in ler_csv(BATERIA, "02_secagem_e_sal", "resultados", "B6_ficha_cenarios.csv"):
        if r["cenario"] not in CODIGOS:
            continue
        T, Pb = f(r, "T_C"), f(r, "P_bar")
        vm = M_CO2 / f(r, "rho_CO2_PR_kgm3") * 1000.0              # cm3/mol do gas umido (Peng-Robinson)
        c_w = f(r, "yH2O") * v_w_a5(T, Pb) / vm
        # kgw_por_L_salmoura e rho_com_CO2 sao da salmoura saturada com fase CO2 PURA (bloco de secagem do B6):
        # o CO2 dessa salmoura e mCO2_eqphase (com mCO2_molkgw, do gas umido, o TDS do BASE sai 0,3 % alto)
        V = 1000.0 / f(r, "kgw_por_L_salmoura")                    # cm3 de salmoura com CO2 por kgw
        massa = f(r, "rho_com_CO2_kgL") * V
        tds = massa - 1000.0 - f(r, "mCO2_eqphase") * M_CO2
        V0 = (1000.0 + tds) / f(r, "rho_salmoura_kgL")
        out.append({"cenario": r["cenario"], "codigo": CODIGOS[r["cenario"]], "T": T, "P_bar": Pb, "c_w": c_w,
                    "c_g_ap": (V - V0) / V, "tds_g_kgw": tds})
    return out


# deslocamentos (em graus e em fator multiplicativo) dos codigos dos casos de campo, por painel
DESLOC = {"c_g_ap": {"Ut": (2.2, 1.0), "Ke": (-2.2, 1.0), "IS": (-2.2, 1.0), "Sn": (2.0, 1.12), "PM": (2.2, 1.0),
                     "Ze": (-2.2, 0.93), "RB": (2.2, 1.06), "BB": (-2.2, 1.13)},
          "c_w_vol_m0": {"Ut": (-2.0, 1.0), "Ke": (2.4, 1.0), "IS": (-2.2, 1.0), "Sn": (-1.0, 1.42), "PM": (2.2, 0.86),
                         "Ze": (-1.2, 1.35), "RB": (2.2, 1.17), "BB": (2.2, 0.86)}}


def fig_janela(tese, png):
    tp = [r for r in ler_csv(RAIZ, "resultados_gerais", "termo", "termo_TP.csv") if r["status"] == "ok"]
    Ps = sorted(set(f(r, "P_bar") for r in tp))
    tons = {P: c for P, c in zip(Ps, ["#b3b2ad", "#9a9994", "#7c7b76", "#5c5b57", "#3b3a37", "#0b0b0b"])}
    campo = casos_campo()
    NUM["janela_casos_campo"] = campo
    base = {"c_s_cr": MAPA["c_s"], "c_g_ap": MAPA["c_g_aparente"], "c_w_vol_m0": MAPA["c_w_volume"],
            "c_e_dCa_calcite_si-1.0": MAPA["c_e_dCa_calcita"]}
    # (chave, rotulo y, limites, escala, constante, conjunto calibrado, titulo, posicao do rotulo com seta)
    paineis = [("c_s_cr", r"$c_s$ (crystal volume / brine volume)", (0.12, 0.29), "linear", "c_s", "S1",
                "(a) Halite solubility, $c_s$", (80.0, 0.185)),
               ("c_g_ap", r"$c_g$, apparent (volume / brine volume)", (0.008, 0.3), "log", "c_g", "S1",
                "(b) Dissolved CO$_2$, $c_g$", (80.0, 0.06)),
               ("c_w_vol_m0", r"$c_w$ (water volume / gas volume)", (1.2e-4, 0.2), "log", "c_w", "S2",
                "(c) Water carried by the gas, $c_w$", (80.0, 0.016)),
               ("c_e_dCa_calcite_si-1.0", r"$c_e$, calcite (mineral vol. / brine vol.)", (4e-4, 0.03), "log", "c_e",
                "S3", "(d) Calcite dissolution capacity, $c_e$", (80.0, 0.0035))]
    fig, axs = plt.subplots(2, 2, figsize=(ft.LARGURA, 4.7))
    fig.subplots_adjust(left=0.095, right=0.975, top=0.95, bottom=0.1, wspace=0.32, hspace=0.42)
    for ax, (chave, ylab, ylim, escala, const, calib, tit, pos) in zip(axs.flat, paineis):
        for P in Ps:
            sel = sorted([r for r in tp if f(r, "P_bar") == P], key=lambda r: f(r, "T_C"))
            ax.plot([f(r, "T_C") for r in sel], [f(r, chave) for r in sel], color=tons[P], linewidth=1.1, zorder=3)
            if P == Ps[-1] or (P == Ps[0] and chave != "c_s_cr"):    # em (a) as isobaras quase coincidem
                ax.text(103.0, f(sel[-1], chave), f"{P:g} bar", fontsize=6.3, color=tons[P], va="center", ha="left")
        ax.plot([50.0], [base[chave]], "*", ms=8.5, color=INK, mec="white", mew=0.6, zorder=7)
        horizontal(ax, SET["S0"][const], "S0", f"S0 declared, {SET['S0'][const]:.3g}", lado="left", va="bottom",
                   dy=1.03 if escala == "log" else 1.0)
        horizontal(ax, SET[calib][const], calib, "")
        seta(ax, (pos[0], SET[calib][const]), pos, f"{calib}, {SET[calib][const]:.3g}", COR[calib])
        if chave in DESLOC:
            for c in campo:
                yv = c["c_g_ap" if chave == "c_g_ap" else "c_w"]
                ax.plot([c["T"]], [yv], "D", ms=3.6, mfc="white", mec=INK2, mew=0.8, zorder=6)
                dx, fy = DESLOC[chave][c["codigo"]]
                ax.text(c["T"] + dx, yv * fy, c["codigo"], fontsize=6.2, color=INK2, va="center",
                        ha="left" if dx > 0 else "right", zorder=6,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.4))
        ax.set_yscale(escala)
        ax.set_ylim(ylim)
        ax.set_xlim(32, 112)
        ax.set_xticks([40, 60, 80, 100])
        ax.set_xlabel("temperature (°C)")
        ax.set_ylabel(ylab)
        ft.titulo(ax, tit)
        ft.grade(ax)
    axs.flat[0].plot([], [], "*", ms=7, color=INK, mec="white", label="base case, 50 °C, 150 atm")
    axs.flat[0].plot([], [], color=MUTED, label="PHREEQC isobars, 75–300 bar")
    axs.flat[0].legend(loc="center left", bbox_to_anchor=(0.0, 0.6), fontsize=6.4, handlelength=1.6,
                       borderaxespad=0.2)
    axs.flat[2].plot([], [], "D", ms=3.6, mfc="white", mec=INK2, label="field cases, own T, P, salinity")
    axs.flat[2].legend(loc="lower right", fontsize=6.4, handlelength=1.2, borderaxespad=0.2)
    for chave in ("c_s_cr", "c_g_ap", "c_w_vol_m0", "c_e_dCa_calcite_si-1.0"):
        v = [f(r, chave) for r in tp]
        NUM[f"janela_{chave}_min"] = min(v)
        NUM[f"janela_{chave}_max"] = max(v)
    confere(MAPA["c_w_volume"], 0.0015588, 1e-3, "janela_base_c_w")
    salva(fig, "phreeqc-thermo-window", "termo_janela", tese, png)


# ---------------------------------------------------------------------------------------------------------------
# 4. Celula 0D: secagem e halita (PHREEQC B3 e B1 contra rodadas do V07)
# ---------------------------------------------------------------------------------------------------------------
def serie_v07(nome):
    pasta = os.path.join(RAIZ, "V07_celula0D", "resultados", "series")
    meta = ler_json(pasta, nome + ".json")
    with gzip.open(os.path.join(pasta, nome + ".csv.gz"), "rt") as fh:
        rows = list(csv.DictReader(fh))
    p = meta["params"]
    phi0, dx, sl0 = p["porosidade"], meta["dx"], p["s_wr"]
    t = np.array([f(r, "t") for r in rows])
    G = p["u_darcy"] * t / (phi0 * dx * sl0)
    w = np.array([f(r, "w_liq") for r in rows])
    S_l = np.array([f(r, "S_l") for r in rows])
    X = (np.array([f(r, "phi") for r in rows]) * np.array([f(r, "A") for r in rows])
         + np.array([f(r, "Sa") for r in rows])) / (phi0 * sl0)
    return {"G": G, "f_W": 1.0 - w / w[0], "f_V": 1.0 - S_l / sl0, "X": X, "meta": meta}


def g_em(fw_alvo, G, fW):
    i = int(np.argmax(fW >= fw_alvo))
    if fW[i] < fw_alvo:
        return float("nan")
    if i == 0:
        return float(G[0])
    return float(np.interp(fw_alvo, [fW[i - 1], fW[i]], [G[i - 1], G[i]]))


def fig_secagem(tese, png):
    der = ler_json(RAIZ, "V07_celula0D", "resultados", "phreeqc_derivados.json")["dados"]
    ent = der["entradas_V01"]
    b3 = der["B3"]["curva"]
    Gpq = np.array(b3["n"]) * ent["Vm_CO2_seco_PR"] / ent["V0_cm3_kgw"]
    fWpq = np.array(b3["f_W"])
    fig, ax = plt.subplots(1, 2, figsize=(ft.LARGURA, 2.55))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.18, wspace=0.28)

    G0 = np.geomspace(0.3, Gpq[0], 30, endpoint=False)          # dentro do 1o pacote f_W e linear em G
    ax[0].plot(np.r_[G0, Gpq], np.r_[fWpq[0] * G0 / Gpq[0], fWpq], label="PHREEQC (B3)", **REF)
    casos = [("S0_cgS_omr_cwdecl_tau0.0125_d0", "S0", r"S0, $c_w$ = 0.08"),
             ("S1_cgS_omr_cwdecl_tau0.0125_d0", "S1", r"S1, $c_w$ = 0.08"),
             ("S1_cgS_omr_cwaq_tau0.0125_d0", "S2", r"S2, $c_w$ = 0.00156")]
    G99 = {"PHREEQC": g_em(0.99, Gpq, fWpq)}
    for nome, conj, rot in casos:
        s = serie_v07(nome)
        fim = int(np.argmax(s["f_W"] >= 0.999)) + 1 if np.any(s["f_W"] >= 0.999) else len(s["f_W"])
        ax[0].plot(s["G"][:fim], s["f_W"][:fim], color=COR[conj], linewidth=1.25, label=rot, linestyle="-")
        G99[conj] = g_em(0.99, s["G"], s["f_W"])
    for k, v in G99.items():
        NUM[f"secagem_G99_{k}"] = v
    NUM["secagem_razao_S2_sobre_PHREEQC"] = G99["S2"] / G99["PHREEQC"]
    confere(G99["PHREEQC"], der["B3"]["G_99"], 2e-3, "secagem_G99_PHREEQC_igual_V07")
    ax[0].set_xscale("log")
    ax[0].set_xlim(0.5, 1500)
    ax[0].set_ylim(0, 1.08)
    ax[0].set_xlabel(r"dry CO$_2$ per initial brine volume, $G$")
    ax[0].set_ylabel(r"fraction of water removed, $f_W$")
    ax[0].legend(loc="upper left", bbox_to_anchor=(0.42, 0.66), fontsize=6.2, handlelength=1.6,
                 borderaxespad=0.1)
    ax[0].annotate(f"×{G99['PHREEQC'] / G99['S0']:.0f}", xy=(math.sqrt(G99['PHREEQC'] * G99['S0']), 1.0),
                   ha="center", va="bottom", fontsize=7.2, color=INK)
    ax[0].annotate("", xy=(G99["PHREEQC"], 0.985), xytext=(G99["S0"], 0.985),
                   arrowprops=dict(arrowstyle="<->", color=INK2, linewidth=0.7, shrinkA=0, shrinkB=0))
    ft.titulo(ax[0], "(a) Drying a residual-brine cell")

    for chave, ls, rot in (("sem_co2", "-", "PHREEQC, CO$_2$-free (B1)"), ("com_co2", "--", "PHREEQC, CO$_2$-saturated")):
        c = der["B1"][chave]["curva"]
        kw = dict(REF) if chave == "sem_co2" else dict(color=INK2, linewidth=1.1)
        ax[1].plot(c["f_V"], c["X"], linestyle=ls, label=rot, **kw)
    fv = np.linspace(0, 1, 401)
    for conj in ("S0", "S1"):
        w0, cs = SET[conj]["omega_0"], SET[conj]["c_s"]
        ax[1].plot(fv, np.maximum(0.0, w0 - cs * (1.0 - fv)), color=COR[conj], linestyle=LS[conj], linewidth=1.15,
                   label=f"model {conj}, closed form" + (" (declared)" if conj == "S0" else ""))
        NUM[f"secagem_fV_inicio_{conj}"] = 1.0 - w0 / cs
        NUM[f"secagem_teto_{conj}"] = w0
    for nome, conj in (("S0_cg0_om0_cwdecl_tau0.003_d0", "S0"), ("S1_cg0_om0_cwdecl_tau0.003_d0", "S1")):
        s = serie_v07(nome)
        ok = s["f_V"] <= 0.999
        ax[1].plot(s["f_V"][ok][::3], s["X"][ok][::3], "o", ms=2.0, color=COR[conj], alpha=0.55, mew=0)
    ax[1].plot([], [], "o", ms=2.6, color=COR["S0"], label=r"S0 runs, $\tau_s$ = 0.003 (V07)")
    ax[1].plot([], [], "o", ms=2.6, color=COR["S1"], label=r"S1 runs, $\tau_s$ = 0.003 (V07)")
    ax[1].set_xlim(0, 1)
    ax[1].set_ylim(0, 0.14)
    ax[1].set_xlabel(r"fraction of brine volume removed, $f_V$")
    ax[1].set_ylabel(r"precipitated halite, $X$ (per initial brine vol.)")
    ax[1].legend(loc="upper left", fontsize=6.4, handlelength=1.8)
    ft.titulo(ax[1], "(b) Halite precipitated on evaporation")
    NUM["secagem_fV_inicio_PHREEQC"] = der["B1"]["sem_co2"]["f_V_estrela"]
    NUM["secagem_teto_PHREEQC"] = der["B1"]["sem_co2"]["X_teto_n0"]
    for a in ax:
        ft.grade(a)
    salva(fig, "phreeqc-thermo-drying", "termo_secagem", tese, png)


# ---------------------------------------------------------------------------------------------------------------
# 5. Calcita contra o CO2 dissolvido: PHREEQC (lote fechado) contra o fechamento linear
# ---------------------------------------------------------------------------------------------------------------
def chi_sobre_cg(x, n_sat):
    """Fracao molar da saturacao (x = n/n_sat) para a grandeza do modelo, chi/c_g, na base aparente do pacote:
    chi = n Vbar/(v_b0 + n Vbar), logo chi/c_g = x (v_b0 + n_sat Vbar)/(v_b0 + x n_sat Vbar)."""
    vb0, vbar = MAPA["v_b0"], MAPA["Vbar_CO2"]      # do pitzer.dat; na curva de sensibilidade do phreeqc.dat o erro e
                                                    # de poucos decimos de por cento no eixo
    return x * (vb0 + n_sat * vbar) / (vb0 + x * n_sat * vbar)


def fig_carbonato(tese, png):
    rows = ler_csv(RAIZ, "resultados_gerais", "termo", "termo_carbonato.csv")
    fig, ax = plt.subplots(1, 2, figsize=(ft.LARGURA, 2.55))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.9, bottom=0.18, wspace=0.28)
    curvas = {}
    for db, var in (("pitzer.dat", "form"), ("pitzer.dat", "livre"), ("phreeqc.dat", "form")):
        sel = sorted([r for r in rows if r["db"] == db], key=lambda r: f(r, "x"))
        x = np.array([f(r, "x") for r in sel])
        xc = chi_sobre_cg(x, f(sel[0], "n_sat"))
        c = np.array([f(r, f"c_eq_{var}") for r in sel])
        curvas[(db, var)] = (xc, c)
    rot = {("pitzer.dat", "form"): "PHREEQC, formation brine (basis of S3)",
           ("pitzer.dat", "livre"): "PHREEQC, Ca-free brine",
           ("phreeqc.dat", "form"): "PHREEQC, phreeqc.dat (sensitivity)"}
    estilo = {("pitzer.dat", "form"): dict(REF, linestyle="-"),
              ("pitzer.dat", "livre"): dict(color=INK2, linewidth=1.1, linestyle="--"),
              ("phreeqc.dat", "form"): dict(color=INK2, linewidth=1.0, linestyle=":")}
    for k, (x, c) in curvas.items():
        ax[0].plot(x, c, label=rot[k], **estilo[k])
    xx = np.logspace(-3, 0, 50)
    for conj, txt in (("S0", "model S0, $c_e$ = 0.015"), ("S3", "model S3, $c_e$ = 0.00117")):
        ax[0].plot(xx, SET[conj]["c_e"] * xx, color=COR[conj], linestyle=LS[conj], linewidth=1.15, label=txt)
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlim(1e-3, 1.0)
    ax[0].set_ylim(1e-5, 3e-2)
    ax[0].set_xlabel(r"dissolved CO$_2$, fraction of saturation, $\chi/c_g$")
    ax[0].set_ylabel(r"equilibrium calcite, $c_{\mathrm{eq}}$ (mineral vol. / brine vol.)")
    ax[0].legend(loc="upper left", fontsize=6.3, handlelength=1.8)
    ft.titulo(ax[0], "(a) Equilibrium against the linear closure")
    x, c = curvas[("pitzer.dat", "form")]
    lc = lambda v: float(np.exp(np.interp(np.log(v), np.log(x), np.log(c))))
    NUM["carbonato_expoente_medio_0p01_1"] = math.log(lc(1.0) / lc(0.01)) / math.log(100.0)
    dif = SET["S0"]["c_e"] * x - c
    k = int(np.argmax(dif > 0))
    NUM["carbonato_cruzamento_S0_chi"] = float(np.interp(0.0, [dif[k - 1], dif[k]], [x[k - 1], x[k]]))

    for k in (("pitzer.dat", "form"), ("pitzer.dat", "livre")):
        x, c = curvas[k]
        ax[1].plot(x, c / c[-1], label=rot[k].replace(" (basis of S3)", ""), **estilo[k])
    ax[1].plot([0, 1], [0, 1], color=ft.AQUA, linestyle=LS["S3"], linewidth=1.15, label="model, any $c_e$")
    x, c = curvas[("pitzer.dat", "form")]
    ax[1].fill_between(x, x, c / c[-1], color=GRID, alpha=0.9, linewidth=0, zorder=0)
    xl, cl = curvas[("pitzer.dat", "livre")]
    for xv in (0.07, 0.25):
        yv = float(np.interp(xv, x, c / c[-1]))
        ax[1].plot([xv, xv], [xv, yv], color=INK2, linewidth=0.7)
        ax[1].text(xv + 0.015, (xv + yv) / 2, f"×{yv / xv:.1f}", fontsize=7.0, color=INK2, va="center")
        NUM[f"carbonato_razao_form_x{xv}"] = yv / xv
        NUM[f"carbonato_norm_form_x{xv}"] = yv
        NUM[f"carbonato_norm_livre_x{xv}"] = float(np.interp(xv, xl, cl / cl[-1]))
    ax[1].set_xlim(0, 1)
    ax[1].set_ylim(0, 1.02)
    ax[1].set_xlabel(r"dissolved CO$_2$, fraction of saturation, $\chi/c_g$")
    ax[1].set_ylabel(r"$c_{\mathrm{eq}}(\chi)\,/\,c_{\mathrm{eq}}(c_g)$")
    ax[1].legend(loc="lower right", fontsize=6.4, handlelength=1.8)
    ft.titulo(ax[1], "(b) Shape of the closure")
    for a in ax:
        ft.grade(a)
    # o V06 compara Ca em mol/kgw (0,6788 em x = 0,25, fracao molar); a figura usa chi/c_g e normaliza c_eq
    ca = {f(r, "x"): f(r, "Ca_livre") for r in rows if r["db"] == "pitzer.dat"}
    confere(ca[0.25] / ca[1.0], 0.6788, 1e-3, "carbonato_V06_razao_Ca_0p25")
    salva(fig, "phreeqc-thermo-carbonate", "termo_carbonato", tese, png)


# ---------------------------------------------------------------------------------------------------------------
# 6. Fechamentos fisicos na salinidade local dos perfis simulados
# ---------------------------------------------------------------------------------------------------------------
def perfil(tag, pvi):
    pasta = os.path.join(RAIZ, "V12_ponta_a_ponta", "resultados", "saltfines")
    d = np.load(os.path.join(pasta, tag + ".npz"))
    am = ler_json(pasta, tag + ".json")["amostras"]
    pv = np.array([a["pvi"] if isinstance(a, dict) else a for a in am], dtype=float)
    i = int(np.argmin(abs(pv - pvi)))
    x, S_l, Y = d["x"], d["S_l"][i], d["Y"][i]
    ordem = np.argsort(x)
    x, S_l, Y = x[ordem], S_l[ordem], Y[ordem]
    # x_D: cruzamento interpolado de S_l = 0,30, a definicao usada no resto da tese (x_dry30 do V12)
    j = int(np.argmax(S_l >= 0.30))
    x_D = float(x[j - 1] + (0.30 - S_l[j - 1]) * (x[j] - x[j - 1]) / (S_l[j] - S_l[j - 1]))
    return {"x": x, "S_l": S_l, "Y": Y, "x_D": x_D, "pvi": float(pv[i])}


def fig_perfis(tese, png):
    cam = ler_csv(RAIZ, "V01_ancoras", "resultados", "caminho_evaporacao.csv")
    satc = [r for r in cam if f(r, "hal_com") <= 0.0]
    m_c = np.array([f(r, "m_com") for r in satc])
    om_c = np.array([f(r, "omega_cr_com") for r in satc])      # salmoura saturada em CO2, como na zona bifasica
    cg_c = np.array([f(r, "c_g_ap") for r in satc])
    sat = [r for r in cam if f(r, "hal_seco") <= 0.0]
    cw_s = np.interp(m_c, [f(r, "m_seco") for r in sat], [f(r, "c_w_aw") for r in sat])
    hist = [r for r in ler_csv(RAIZ, "V12_ponta_a_ponta", "resultados", "historico.csv")]
    casos = [("L_S2_N400", 10.0, "S2", "S2, PVI 10 (400 cells)"), ("B_S1", 0.35, "S1", "S1, PVI 0.35 (800 cells)")]
    fig, ax = plt.subplots(1, 2, figsize=(ft.LARGURA, 2.6))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.18, wspace=0.3)
    for tag, pvi, conj, rot in casos:
        p = perfil(tag, pvi)
        h = [r for r in hist if r["tag"] == tag and abs(f(r, "pvi") - p["pvi"]) < 1e-6]
        if h:
            confere(p["x_D"], f(h[0], "x_dry30"), 1e-6, f"perfis_{conj}_x_D_igual_V12")
        cs = SET[conj]["c_s"]
        xi = p["x"] / p["x_D"]
        om = np.where(p["S_l"] > 0.05, p["Y"] / np.maximum(p["S_l"], 1e-12), np.nan)
        mk = "o" if conj == "S2" else "s"
        ls = "-" if conj == "S2" else (0, (4, 1.5))
        ax[0].plot(xi, om / cs, color=COR[conj], linewidth=1.1, linestyle=ls, marker=mk, ms=2.4, label=rot)
        # salinidades abaixo da do aquifero com CO2 (diluicao, secao 6.9) sao lidas na do aquifero
        m_loc = np.interp(np.clip(om, om_c[0], om_c[-1]), om_c, m_c)
        rg = np.interp(m_loc, m_c, cg_c) / SET[conj]["c_g"]
        rg[np.isnan(om)] = np.nan
        ax[1].plot(xi, rg, color=COR[conj], linewidth=1.1, linestyle="-", marker=mk, ms=2.4, zorder=4)
        if conj == "S2":                                       # so o S2 tem o c_w calibrado
            rw = np.interp(m_loc, m_c, cw_s) / SET[conj]["c_w"]
            rw[np.isnan(om)] = np.nan
            ax[1].plot(xi, rw, color=COR[conj], linewidth=1.1, linestyle="--", marker=mk, mfc="white", ms=2.6,
                       zorder=3)
            NUM["perfis_S2_cw_fis_sobre_const_min"] = float(np.nanmin(rw))
        else:
            NUM["perfis_S1_cw_fis_sobre_cw_decl"] = [float(cw_s[0] / SET[conj]["c_w"]), float(cw_s[-1] / SET[conj]["c_w"])]
        # sem recorte: abaixo da salinidade do aquifero, extrapolacao linear dos 5 primeiros pontos do caminho
        a_om, b_om = np.polyfit(m_c[:5], om_c[:5], 1)
        a_cg, b_cg = np.polyfit(m_c[:5], cg_c[:5], 1)
        adiante = (xi > 1.02) & ~np.isnan(om)
        m_ext = np.where(om < om_c[0], (om - b_om) / a_om, m_loc)
        rg_ext = np.where(om < om_c[0], a_cg * m_ext + b_cg, np.interp(m_loc, m_c, cg_c)) / SET[conj]["c_g"]
        NUM[f"perfis_{conj}_cg_sem_recorte_max_adiante"] = float(np.nanmax(rg_ext[adiante]))
        NUM[f"perfis_{conj}_x_pico_sobre_xD"] = float(xi[int(np.nanargmax(om))])
        frente = (xi > 0.9) & (xi < 1.3) & ~np.isnan(om)
        NUM[f"perfis_{conj}_x_D"] = p["x_D"]
        NUM[f"perfis_{conj}_dx_sobre_xD"] = float(np.median(np.diff(p["x"]))) / p["x_D"]
        NUM[f"perfis_{conj}_pvi"] = p["pvi"]
        NUM[f"perfis_{conj}_omega_sobre_cs_max"] = float(np.nanmax(om / cs))
        NUM[f"perfis_{conj}_omega_sobre_cs_adiante"] = float(np.nanmedian((om / cs)[(xi > 1.5) & (xi < 3.0)]))
        NUM[f"perfis_{conj}_celulas_acima_aquifero"] = int(np.sum((om / cs)[frente] > 1.05 * SET[conj]["omega_0"] / cs))
        NUM[f"perfis_{conj}_cg_fis_sobre_const_min"] = float(np.nanmin(rg))
    for a in ax:
        a.axvspan(0, 1, color=GRID, alpha=0.8, linewidth=0, zorder=0)
        a.text(0.5, 0.04, r"$S_\ell < 0.30$", transform=blended_transform_factory(a.transData, a.transAxes),
               ha="center", fontsize=6.8, color=INK2)
        a.set_xlim(0, 2.5)
        a.set_xlabel(r"distance from the well / dry-front position, $x/x_D$")
        ft.grade(a)
    # S3 (c_e fisico): salinidade a frente da frente seca, rodada A_S3_N1000 do V12 em PVI 0,3, 2 < x < 10
    p3 = os.path.join(RAIZ, "V12_ponta_a_ponta", "resultados", "saltfines")
    d3 = np.load(os.path.join(p3, "A_S3_N1000.npz"))
    pv3 = np.array([a_["pvi"] if isinstance(a_, dict) else a_ for a_ in ler_json(p3, "A_S3_N1000.json")["amostras"]])
    k3 = int(np.argmin(abs(pv3 - 0.3)))
    sel3 = (d3["x"] > 2) & (d3["x"] < 10) & (d3["S_l"][k3] > 0.05)
    NUM["perfis_S3_omega_sobre_omega0_adiante"] = float(np.median(d3["Y"][k3][sel3] / d3["S_l"][k3][sel3])
                                                        / SET["S3"]["omega_0"])
    w0cs = SET["S2"]["omega_0"] / SET["S2"]["c_s"]
    ax[0].axhline(1.0, color=MUTED, linewidth=0.7, linestyle=":")
    ax[0].axhline(w0cs, color=MUTED, linewidth=0.7, linestyle="--")
    ax[0].text(2.47, w0cs * 1.04, r"initial brine, $\omega_0/c_s$", ha="right", va="bottom", fontsize=6.6, color=INK2)
    ax[0].text(2.47, 1.03, "halite saturation", ha="right", va="bottom", fontsize=6.6, color=INK2)
    ax[0].annotate("kinetic supersaturation\nin the drying cell (S1)",
                   xy=(NUM["perfis_S1_x_pico_sobre_xD"], NUM["perfis_S1_omega_sobre_cs_max"] * 0.97),
                   xytext=(1.22, 1.38), fontsize=6.6, color=ft.BLUE, ha="left", va="center",
                   arrowprops=dict(arrowstyle="-", color=ft.BLUE, linewidth=0.6))
    ax[0].set_ylim(0, 2.1)
    ax[0].set_ylabel(r"local salinity / solubility, $\omega/c_s$")
    ax[0].legend(loc="upper right", fontsize=6.5, handlelength=2.2)
    ft.titulo(ax[0], "(a) Brine concentration in the simulations")
    ax[1].axhline(1.0, color=MUTED, linewidth=0.7, linestyle=":")
    ax[1].plot([], [], color=INK2, linestyle="-", label=r"$c_g$, S2 and S1")
    ax[1].plot([], [], color=ft.ORANGE, linestyle="--", marker="o", mfc="white", ms=2.6, label=r"$c_w$, S2 only")
    r1, r2 = NUM["perfis_S1_cw_fis_sobre_cw_decl"]
    ax[1].text(0.97, 0.06, f"S1 keeps the declared $c_w$ = 0.08:\nphysical / constant = 1/{1 / r1:.0f} to 1/{1 / r2:.0f}",
               transform=ax[1].transAxes, ha="right", va="bottom", fontsize=6.4, color=ft.BLUE)
    ax[1].set_ylim(0.4, 1.08)
    ax[1].set_ylabel("physical closure / calibrated constant")
    ax[1].legend(loc="lower left", bbox_to_anchor=(0.0, 0.12), fontsize=6.4, handlelength=2.2)
    ft.titulo(ax[1], "(b) Physical closures at the local salinity")
    salva(fig, "phreeqc-thermo-profiles", "termo_perfis", tese, png)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tese", default=TESE_PADRAO, help="diretorio dos PDF (padrao: Figures/ da tese); '' desliga")
    ap.add_argument("--png", default=PNG_PADRAO, help="diretorio dos PNG do relatorio; '' desliga")
    ap.add_argument("--num", default=os.path.join(RAIZ, "resultados_gerais", "termo", "numeros_figuras.json"),
                    help="arquivo dos numeros citados; '' nao grava")
    a = ap.parse_args()
    for d in (a.tese, a.png):
        if d:
            os.makedirs(d, exist_ok=True)
    ft.estilo()
    fig_referencia(a.tese, a.png)
    fig_caminho(a.tese, a.png)
    fig_janela(a.tese, a.png)
    fig_secagem(a.tese, a.png)
    fig_carbonato(a.tese, a.png)
    fig_perfis(a.tese, a.png)
    if a.num:
        with open(a.num, "w", encoding="utf-8") as fh:
            json.dump(NUM, fh, indent=1, ensure_ascii=False, default=float)
        print("numeros citados:", a.num)
    for k, v in NUM.items():
        if not isinstance(v, list):
            print(f"  {k} = {v}")


if __name__ == "__main__":
    main()
