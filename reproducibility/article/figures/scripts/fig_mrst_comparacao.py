# -*- coding: utf-8 -*-
"""Comparacao com um simulador independente (figures/mrst-comparison.pdf), 17,8 x 11,4 cm, seis paineis, no estilo das
figuras do artigo. Os mesmos paineis de 10_verificacao_mrst/figura.py:
(a) deslocamento no dominio linear em 0,2 VP (so CO2 e agua): forma analitica, MRST e o modelo deste artigo;
(b) raio seco contra VP no anel radial com sal (malha uniforme em ln r, 1000 celulas);
(c) sal retido em 10 VP;  (d) skin do sal;  (e) skin aparente, com e sem dano (MRST: da pressao no poco);
(f) velocidade da frente de evaporacao com o refino (500, 1000, 2000 celulas uniformes em ln r), com o modelo completo do
    artigo (finos e dissolucao) para situar os numeros da Secao 3.
Codificacao fixa: MRST = linha azul; este artigo = marcadores laranja; analitico = pontilhado verde.
Dados (so leitura): hidro-geo-quim/CCS_Injetividade/10_verificacao_mrst/resultados; numeros conferidos contra
analise/resultados/numeros.json (rode analise/mrst.py e analise/gera_numeros.py antes).
Uso: OMP_NUM_THREADS=1 python3 fig_mrst_comparacao.py"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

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
R = json.load(open(RES / "compara_radial.json", encoding="utf-8"))
RL = json.load(open(RES / "compara_linear.json", encoding="utf-8"))
M = json.load(open(ca.OUT / "mrst.json", encoding="utf-8"))
Z = np.load(RES / "compara_radial_series.npz")
g = lambda a, b: Z[f"{a}__{b}"]
d, p, am, _ = ca.carrega(RES / "vAGUA")
o = sio.loadmat(RES / "lin_N1000.mat", squeeze_me=True, struct_as_record=False)
L, rw, rs = p["domain_length"], p["r_w"], p["r_skin"]
mr = "rad_t1_N1000"
# os numeros do texto saem dos mesmos dados
assert abs(R["mrst_rad_t1_N1000"]["s"] - N["radSMrst"]["bruto"]) < 1e-12 and abs(R["saltfines_vGSAL"]["s"] - N["radSSf"]["bruto"]) < 1e-12
assert abs(g(mr, "hist")[-1, 4] - N["radSapMrst"]["bruto"]) < 1e-12 and abs(g("vGSAL", "s_ap")[-1] - N["radSapSf"]["bruto"]) < 1e-12
assert abs(R["mrst_rad_t1_N1000"]["v_D_7a10"] - N["radVDMrst"]["bruto"]) < 1e-12

MR = dict(color=c2.BLUE, lw=1.3)
SF = dict(color=c2.ORANGE, ls="none", marker="o", ms=3.0, mfc="white", mew=0.9)
AN = dict(color=c2.AQUA, lw=1.4, ls=(0, (1.2, 1.4)))
ROT_SF = "present model"

fig, axs = plt.subplots(2, 3, figsize=(cf.PAG, 11.4 * cf.CM))
fig.subplots_adjust(left=0.075, right=0.985, top=0.95, bottom=0.085, wspace=0.36, hspace=0.50)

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
xs = 0.2 * np.gradient(F, C)                                  # caracteristicas dF/dC (fracao do dominio por VP)
xch = 0.2 * RL["analitico_omega0"]["v_choque"] / L
ax.plot(np.r_[xs, xch, xch, 1.0], np.r_[Sl, Sl[-1], 1.0, 1.0], **AN, label="analytical")
ax.plot(o["x"] / L, o["S_l"][i], **MR, label="MRST")
ax.plot(d["x"][::25] / L, d["p_S_l"][i][::25], **SF, label=ROT_SF)
ax.set_xlabel("distance / domain length"); ax.set_ylabel(r"brine saturation $S_\ell$")
ax.set_xlim(0, 1); ax.set_ylim(0.5, 1.03)
ax.legend(loc="lower right", handlelength=2.2)
cf.rotulo(ax, "(a) Displacement, linear domain, 0.2 PV")

# (b) raio seco
ax = axs[0, 1]
rD = lambda x: np.sqrt(rw ** 2 + (rs ** 2 - rw ** 2) * np.asarray(x) / L)
pv = np.linspace(0, 10, 200)
ax.plot(pv, rD(R["analitico"]["theta1"]["v_D"] * pv), **AN, label="analytical")
h = g(mr, "hist")
ax.plot(h[:, 0], rD(h[:, 7]), **MR, label="MRST")
ax.plot(g("vGSAL", "pvi")[9::12], rD(g("vGSAL", "x_D")[9::12]), **SF, label=ROT_SF)
ax.set_xlabel("pore volumes injected"); ax.set_ylabel(r"dried radius $r_D$ (m)")
ax.set_xlim(0, 10); ax.set_ylim(0, 1.9)
ax.legend(loc="lower right", handlelength=2.2)
cf.rotulo(ax, "(b) Dried radius, radial annulus")

# (c) sal retido em 10 VP
ax = axs[0, 2]
rDa = R["analitico"]["r_D_10"]
ax.plot([rw, rDa, rDa], [R["analitico"]["theta1"]["sigma_s"]] * 2 + [0], **AN, label="analytical")
ax.plot(g(mr, "r"), g(mr, "sigma_s"), **MR, label="MRST")
rr, ss = g("vGSAL", "r"), g("vGSAL", "sigma_s")
k = np.unique(np.r_[0, np.arange(4, len(rr), 22)])
ax.plot(rr[k], ss[k], **SF, label=ROT_SF)
ax.set_xlabel("radius (m)"); ax.set_ylabel(r"retained salt $\sigma_s$")
ax.set_xscale("log"); ax.set_xlim(rw, 3); ax.set_ylim(0, 0.0135)
ax.set_xticks([0.1, 0.3, 1, 3]); ax.set_xticklabels(["0.1", "0.3", "1", "3"]); ax.minorticks_off()
ax.legend(loc="lower left", handlelength=2.2)
cf.rotulo(ax, "(c) Retained salt at 10 PV")

# (d) skin do sal
ax = axs[1, 0]
sig = R["analitico"]["theta1"]["sigma_s"]
kk = ca.kc(np.array([p["porosidade"] - sig]), p)[0] / (1 + 9.445039518784661 * sig)
ax.plot(pv[1:], (1 / kk - 1) * np.log(rD(R["analitico"]["theta1"]["v_D"] * pv[1:]) / rw), **AN, label="closed form")
ax.plot(h[:, 0], h[:, 3], **MR, label="MRST")
ax.plot(g("vGSAL", "pvi")[9::12], g("vGSAL", "s")[9::12], **SF, label=ROT_SF)
ax.set_xlabel("pore volumes injected"); ax.set_ylabel(r"skin factor $s$")
ax.set_xlim(0, 10); ax.set_ylim(0, 0.85)
ax.legend(loc="lower right", handlelength=2.2)
cf.rotulo(ax, "(d) Skin of the salt")

# (e) skin aparente, com e sem dano
ax = axs[1, 1]
ax.plot(h[:, 0], h[:, 4], **MR, label="MRST, well pressure")
ax.plot(g("vGSAL", "pvi")[9::12], g("vGSAL", "s_ap")[9::12], **SF, label=ROT_SF + ", from the fields")
ha = g("rad_agua_N1000", "hist")
ax.plot(ha[:, 0], ha[:, 4], **MR)
ax.plot(g("vGAGUA", "pvi")[15::12], g("vGAGUA", "s_ap")[15::12], **SF)
ax.set_xlabel("pore volumes injected"); ax.set_ylabel(r"apparent skin $s_{\mathrm{ap}}$")
ax.set_xlim(0, 10); ax.set_ylim(-3.6, -1.4)
ax.annotate("with salt damage", (6.0, -3.19), (4.6, -2.72), color=c2.INK2, fontsize=7.0,
            arrowprops=dict(arrowstyle="-", color=c2.INK2, lw=0.6))
ax.annotate("no damage", (3.0, -3.28), (0.6, -3.52), color=c2.INK2, fontsize=7.0,
            arrowprops=dict(arrowstyle="-", color=c2.INK2, lw=0.6))
ax.legend(loc="upper right", handlelength=2.2)
cf.rotulo(ax, "(e) Apparent skin")

# (f) velocidade da frente com o refino
ax = axs[1, 2]
ns = (500, 1000, 2000)
ax.axhline(R["analitico"]["theta1"]["v_D"], **AN, label="analytical")
ax.plot(ns, [R[f"mrst_rad_t1_N{n}"]["v_D_7a10"] for n in ns], marker="s", ms=3.6, **MR, label="MRST")
sf = {500: "saltfines_vGSAL500", 1000: "saltfines_vGSAL", 2000: "saltfines_vGSAL2000"}
ax.plot(ns, [R[sf[n]]["v_D_7a10"] for n in ns], **{**SF, "ls": "-", "lw": 0.8, "ms": 3.6}, label=ROT_SF + ", salt only")
art = {500: "saltfines_vG500_caso_base_do_artigo", 1000: "saltfines_vG1000_caso_base_do_artigo", 2000: "saltfines_vG2000_caso_base_do_artigo"}
ax.plot(ns, [R[art[n]]["v_D_7a10"] for n in ns], color=c2.ORANGE, lw=0.8, ls="--", marker="o", ms=3.6, mfc=c2.ORANGE, mew=0.9,
        label=ROT_SF + ", base case")
for n, ch in ((500, "vDGQuinhentas"), (1000, "vDGMil"), (2000, "vDGDuasMil")):
    assert abs(R[art[n]]["v_D_7a10"] - N[ch]["bruto"]) < 1e-9          # os mesmos da Secao 3
ax.set_xlabel(r"cells (mesh uniform in $\ln r$)"); ax.set_ylabel("front speed (length units per PV)")
ax.set_xscale("log"); ax.set_xticks(list(ns)); ax.set_xticklabels([str(n) for n in ns]); ax.minorticks_off()
ax.set_xlim(420, 2400); ax.set_ylim(0.288, 0.304)
ax.set_yticks([0.290, 0.295, 0.300]); ax.set_yticklabels(["0.290", "0.295", "0.300"])
ax.legend(loc="lower left", handlelength=2.2)
cf.rotulo(ax, "(f) Speed of the evaporation front")

for a in axs.flat:
    cf.grade(a)
cf.proibidas(fig)
(FIG / "previews").mkdir(exist_ok=True)
fig.savefig(FIG / "mrst-comparison.pdf"); fig.savefig(FIG / "previews" / "mrst-comparison.png", dpi=300)
print("mrst-comparison.pdf: s %.4f / %.4f; s_ap %.4f / %.4f; corpo minimo %.1f pt" % (
    R["mrst_rad_t1_N1000"]["s"], R["saltfines_vGSAL"]["s"], h[-1, 4], g("vGSAL", "s_ap")[-1], cf.corpo_minimo(fig)))
