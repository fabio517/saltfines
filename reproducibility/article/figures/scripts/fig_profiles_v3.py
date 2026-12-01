# -*- coding: utf-8 -*-
"""Perfis do caso base em PVI = 10, versao 3 (v0.6, main_v06b.tex): figures/profiles-v3.pdf, 17,8 cm. Copiada de
fig_profiles_v2.py; mesmos dados (09_revisao_artigo/resultados/VISC.npz), so a apresentacao: corpo de 8 pt, rotulo da
salinidade como "salinity, omega/c_s" em mathtext e eixo y de (a) ate 1,15 (a celula da frente, omega/c_s = 1,08, nao e
mais cortada), painel (c) em escala linear para k/k0 e phi/phi0, com a curva de beta = 1000 anotada. profiles-v2.pdf fica
no repositorio.
Uso: OMP_NUM_THREADS=1 python3 fig_profiles_v3.py"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comum_v2 as c2
from comum_v2 import cf
import comum_v3 as c3

plt = c3.estilo()
assert c2.BASE == "VISC"
d, j = c2.rodada()
p = j["params"]
c = c2.cheio(d, 10.0)
x, phi0, cs = d["x"], p["porosidade"], p["c_s"]
A = c2.json.load(open((RP.CCS_STR + "/08_ajuste_experimental/resultados/ajuste.json")))
bs, bf = A["beta_a"]["valor"], A["beta_f"]["valor"]
kcf = lambda ph: (ph / phi0) ** p["n_kc"] * ((1 - phi0) / (1 - ph)) ** 2
kk = lambda b1, b2: kcf(c["phi"]) / (1 + b1 * c["Sa"] + b2 * c["Sf"])
assert np.allclose(kk(p["beta_a"], p["beta_f"]), c["kappa"], rtol=1e-9)
abaixo = c["S_l"] < 0.30
k0 = int(np.argmax(~abaixo))
xd = float(x[k0 - 1] + (0.30 - c["S_l"][k0 - 1]) * (x[k0] - x[k0 - 1]) / (c["S_l"][k0] - c["S_l"][k0 - 1]))
c3.confere(xd, "xD"); c3.confere(float(c["Sf"].max()), "sigmaFMax"); c3.confere(bs, "betaS")
teto = phi0 * p["s_wr"] * p["omega_0"] * (1 - p["c_g"])
om_ref = p["omega_0"] * (1 - p["c_w"] - p["c_g"]) / (1 - p["c_w"]) / cs

fig, axs = plt.subplots(1, 3, figsize=(cf.PAG, 7.0 * cf.CM))
fig.subplots_adjust(left=0.06, right=0.99, top=0.91, bottom=0.16, wspace=0.30)
xm = 8.0
sel = x <= xm
for ax in axs:
    ax.axvspan(0, xd, color="#f2f1ee", linewidth=0)
    ax.set_xlim(0, xm)
    ax.set_xlabel(c2.XLABEL)
    cf.grade(ax)
axs[2].text(0.5 * xd, 0.27, "dry-out\nregion", ha="center", va="bottom", fontsize=8.0, color=c2.INK2,
            transform=axs[2].get_xaxis_transform())
ax = axs[0]
ax.plot(x[sel], c["S_l"][sel], color=c2.BLUE, label=r"$S_\ell$")
ax.plot(x[sel], c["S_g"][sel], color=c2.INK2, linewidth=1.0, label=r"$S_g$")
om = np.where(c["S_l"] > 0.05, c["Y"] / np.maximum(c["S_l"], 1e-12), np.nan) / cs
ax.plot(x[sel], om[sel], color=c2.ORANGE, label=r"salinity, $\omega / c_s$")
ax.axhline(om_ref, color=c2.ORANGE, linewidth=0.8, linestyle=":", label=r"initial brine, $\omega / c_s$")
ax.set_ylim(0, 1.15)
ax.set_ylabel(r"saturation; $\omega / c_s$")
ax.legend(loc="lower right", labelspacing=0.2, borderaxespad=0.2, handlelength=1.3, handletextpad=0.5)
cf.rotulo(ax, "(a) Saturations, salinity"); ax.title.set_fontsize(8.5)
ax = axs[1]
ax.plot(x[sel], 1e3 * c["Sa"][sel], color=c2.INK, label=r"retained salt, $\sigma_s$")
ax.plot(x[sel], 1e3 * c["Sf"][sel], color=c2.AQUA, label=r"retained fines, $\sigma_f$")
ax.axhline(1e3 * teto, color=c2.MUTED, linewidth=0.8, linestyle=":")
ax.text(xm - 0.1, 1e3 * teto + 0.2, "closed-cell ceiling", ha="right", va="bottom", fontsize=8.0, color=c2.INK2)
ax.set_ylim(0, 1e3 * max(float(c["Sa"][1:].max()), float(c["Sf"].max())) * 1.45)
ax.set_ylabel(r"retained solids $\times 10^{3}$")
ax.legend(loc="upper right")
cf.rotulo(ax, "(b) Retained salt and fines"); ax.title.set_fontsize(8.5)
ax = axs[2]
ax.plot(x[sel], c["phi"][sel] / phi0, color=c2.INK2, linewidth=1.0, label=r"$\phi/\phi_0$")
ax.plot(x[sel], kk(bs, bf)[sel], color=c2.BLUE, linewidth=1.6, label=rf"$k/k_0$, $\beta_s = {bs:.1f}$, $\beta_f = {bf:.1f}$")
ax.plot(x[sel], kk(1000.0, 1000.0)[sel], color=c2.PURPLE, linestyle="--", label=r"$k/k_0$, $\beta_s = \beta_f = 1000$")
ax.set_ylim(0, 1.45); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_ylabel(r"$\phi/\phi_0$; $k/k_0$")
ax.legend(loc="upper right", handlelength=1.6, labelspacing=0.2, borderaxespad=0.1)
cf.rotulo(ax, "(c) Porosity, permeability"); ax.title.set_fontsize(8.5)
c3.fecha(fig, "profiles-v3")
