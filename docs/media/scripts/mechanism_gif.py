# -*- coding: utf-8 -*-
"""Animated GIF of the dry-out and salt-deposition mechanism in the article's base case.

Reads only stored results (no new simulation, no parameter changed):
  reproducibility/09_revisao_artigo/resultados/VISC.{npz,json}   (210 profile samples up to 10 PVI,
                                                                   17 full snapshots)
  reproducibility/article/analise/resultados/skin.json            (fitted damage coefficients)
Porosity is rebuilt per sample exactly as in saltfines/state.py: phi = phi0 + D - sigma_s - sigma_f
(the stored phi profiles were trimmed from the public copy of the results).

Usage (any Python with numpy, matplotlib and Pillow, e.g. the Firedrake venv):
    python docs/media/scripts/mechanism_gif.py            # writes docs/media/mechanism.gif and .png
    python docs/media/scripts/mechanism_gif.py --preview 40,120,209
"""
import argparse
import io
import json
import textwrap
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from PIL import Image

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "reproducibility/09_revisao_artigo/resultados"
SKIN = ROOT / "reproducibility/article/analise/resultados/skin.json"
OUT = ROOT / "docs/media"

d = np.load(RES / "VISC.npz")
J = json.load(open(RES / "VISC.json"))
p = J["params"]
K = json.load(open(SKIN))
assert K["origem_caso_base"].endswith("/VISC")
bs, bf = K["coeficientes"]["ajustado"]["beta_s"], K["coeficientes"]["ajustado"]["beta_f"]
x = d["x"]
P = np.array([a["pvi"] for a in J["amostras"]])
Sl, Sa, Sf = d["p_S_l"], d["p_Sa"], d["p_Sf"]
phi0, cs, nkc, swr = p["porosidade"], p["c_s"], p["n_kc"], p["s_wr"]
PHI = phi0 + d["p_D"] - Sa - Sf
tau_pvi = p["tau_salt"] * p["u_darcy"] / (phi0 * p["domain_length"])     # tau_s in PVI
kk = lambda ph, a, f: (ph / phi0) ** nkc * ((1 - phi0) / (1 - ph)) ** 2 / (1 + bs * a + bf * f)
# check: with the model coefficients the k/k0 law reproduces the stored kappa of the snapshots
i10 = int(np.argmin(abs(d["cheio_pvi"] - 10)))
kap = (d["c_phi"][i10] / phi0) ** nkc * ((1 - phi0) / (1 - d["c_phi"][i10])) ** 2 \
    / (1 + p["beta_a"] * d["c_Sa"][i10] + p["beta_f"] * d["c_Sf"][i10])
assert np.allclose(kap, d["c_kappa"][i10], rtol=1e-9)
assert np.allclose(PHI[-1], d["c_phi"][i10], rtol=1e-9)


def xD(s):          # evaporation front: S_l = 0.30 (same definition as the article)
    k = int(np.argmax(s > 0.30))
    if k == 0:
        return 0.0
    return float(x[k - 1] + (0.30 - s[k - 1]) * (x[k] - x[k - 1]) / (s[k] - s[k - 1]))


def xF(s):          # displacement front: last point with gas
    g = np.where(s < 0.999)[0]
    return float(x[g.max()]) if len(g) else 0.0


XD = np.array([xD(s) for s in Sl])
XF = np.array([xF(s) for s in Sl])

# cells around the evaporation front in the full snapshots
pts = []
for i, pv in enumerate(d["cheio_pvi"]):
    s = d["c_S_l"][i]
    k = int(np.argmax(s > 0.3))
    for j in range(max(k - 3, 0), k + 4):
        if 1e-3 < s[j] < 0.65:
            pts.append((pv, s[j], d["c_omega"][i][j] / cs, d["c_A"][i][j], d["c_Sa"][i][j]))
pts = np.array(pts)
ahead = pts[pts[:, 1] > 0.5]
om_ahead, sl_ahead = np.median(ahead[:, 2]), np.median(ahead[:, 1])
sl_cry = om_ahead * sl_ahead                     # S_l at which the closed brine reaches c_s
kin = pts[(pts[:, 2] > 1.0) & (pts[:, 0] >= 1.0)]
sup = np.median(kin[:, 2])
v_D = np.polyfit(P[P >= 7], XD[P >= 7], 1)[0]
cycle = 0.1 / v_D
plateau = float(np.median(Sa[-1][(x > 0.3) & (x < XD[-1] - 0.3)]))
print(f"omega/cs ahead {om_ahead:.3f}, S_l ahead {sl_ahead:.3f}, S_l at crystallisation {sl_cry:.3f}, "
      f"omega/cs in the drying cell {sup:.3f}, tau_s = {tau_pvi:.4f} PVI, beta_s {bs:.2f} beta_f {bf:.2f}, "
      f"v_D {v_D:.3f}/PVI, one cell dries every {cycle:.3f} PVI")

BLUE, ORANGE, AQUA, INK, MUTED, PURPLE, GAS = "#2a78d6", "#eb6834", "#1baf7a", "#222222", "#8a8a8a", "#7b4fbf", "#cfe3fb"
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})


def caption(pv):
    if pv < 0.25:
        return ("1. Dry CO$_2$ is injected. The displacement front $x_F$ sweeps the domain (≈333 lengths per PVI) "
                f"and leaves brine with dissolved CO$_2$ behind, with $\\omega \\approx$ {om_ahead:.2f} $c_s$.")
    if pv < 1.0:
        return ("2. Instantaneous flash (equilibrium): the passing gas leaves saturated with water (mass fraction $c_w$) "
                "and evaporates the residual brine, immobile below $S_{wr}$. Salinity rises as $\\omega = Y/S_\\ell$.")
    if pv < 3.0:
        return (f"3. Kinetic crystallisation: once $\\omega$ exceeds $c_s$ (at $S_\\ell \\approx$ {sl_cry:.2f}) salt leaves "
                f"the brine at rate $\\Psi/\\tau_s$. Evaporation goes on, so the brine stays slightly supersaturated "
                f"($\\omega \\approx$ {sup:.2f} $c_s$).")
    if pv < 6.0:
        return (f"4. Crystals travel in suspension and are retained when the cell dries out: a salt step "
                f"$\\sigma_s \\approx$ {plateau:.4f} every {cycle:.2f} PVI. The evaporation front $x_D$ moves only "
                f"{v_D:.2f} per PVI.")
    return (f"5. $\\tau_s$ = {tau_pvi:.4f} PVI ≪ {cycle:.2f} PVI to dry one cell: the kinetics stay close to the "
            "equilibrium limit (a ten times smaller τ$_s$ changes the skin by 0.06%). The damage in $k$ stays in the "
            "dry-out zone: salt + fines.")


def frame(i, dpi=70):
    pv = P[i]
    s, a, f, ph = Sl[i], Sa[i], Sf[i], PHI[i]
    fig = plt.figure(figsize=(19.2, 10.8), dpi=dpi, facecolor="white")
    gs = GridSpec(3, 3, figure=fig, height_ratios=[1.0, 1.35, 0.32], left=0.05, right=0.985, top=0.885,
                  bottom=0.03, hspace=0.42, wspace=0.27)
    fig.suptitle("Dry-out and salt deposition: equilibrium gas–brine flash + kinetic halite crystallisation",
                 fontsize=21, fontweight="bold", x=0.05, ha="left", y=0.975)
    fig.text(0.05, 0.925, "Article base case (run VISC, 1000 cells, 10 PVI). Stored simulation output, nothing re-run.",
             fontsize=13, color=MUTED)
    fig.text(0.985, 0.925, f"PVI = {pv:5.2f}", fontsize=24, ha="right", fontweight="bold", color=INK,
             family="DejaVu Sans Mono")

    ax = fig.add_subplot(gs[0, :2])                              # (a) whole domain
    ax.fill_between(x, 0, s, color=GAS, lw=0)
    ax.fill_between(x, s, 1, color="#fde3d6", lw=0)
    ax.plot(x, s, color=BLUE, lw=2)
    ax.axhline(swr, color=BLUE, lw=0.8, ls=":")
    ax.text(99, swr + 0.02, "$S_{wr}$", color=BLUE, ha="right", fontsize=11)
    if 0 < XF[i] < 99.9:
        ax.axvline(XF[i], color=INK, lw=1.2, ls="--")
        ax.text(XF[i] + 0.8, 0.9, "$x_F$ displacement", fontsize=12)
    ax.axvspan(0, max(XD[i], 0.0), color=ORANGE, alpha=0.35, lw=0)
    if XD[i] > 0:
        ax.annotate("dry-out zone (near the well)", xy=(max(XD[i], 0.2), 0.12), xytext=(8, 0.12), fontsize=12,
                    color=ORANGE, arrowprops=dict(arrowstyle="->", color=ORANGE))
    ax.set_xlim(0, 100); ax.set_ylim(0, 1.02)
    ax.set_xlabel("distance $x$ (units of $L/100$)"); ax.set_ylabel("saturation")
    ax.set_title("(a) Whole domain: the gas displaces the brine", loc="left", fontsize=14)
    ax.legend(handles=[Patch(color=GAS, label="brine ($S_\\ell$)"), Patch(color="#fde3d6", label="gas (CO$_2$)")],
              loc="lower right", fontsize=11, frameon=True, framealpha=0.9)

    ax = fig.add_subplot(gs[0, 2])                               # (b) the two fronts
    m = P <= pv
    ax.plot(P[m], np.maximum(XF[m], 1e-3), color=INK, lw=2, label="$x_F$ (displacement)")
    ax.plot(P[m], np.maximum(XD[m], 1e-3), color=ORANGE, lw=2, label="$x_D$ (evaporation)")
    ax.set_yscale("log"); ax.set_xlim(0, 10); ax.set_ylim(0.03, 150)
    ax.set_xlabel("PVI"); ax.set_ylabel("front position")
    ax.set_title("(b) Two fronts, speeds ~1000× apart", loc="left", fontsize=14)
    ax.legend(loc="lower right", fontsize=11, frameon=False)

    xm = 4.5
    sel = x <= xm
    ax = fig.add_subplot(gs[1, 0])                               # (c) zoom: brine and solids
    ax.axvspan(0, XD[i], color=ORANGE, alpha=0.18, lw=0)
    ax.plot(x[sel], s[sel], color=BLUE, lw=2.2, label="brine $S_\\ell$")
    ax.axhline(sl_cry, color=BLUE, lw=0.8, ls=":")
    ax.text(xm - 0.05, sl_cry + 0.015, "$\\omega$ reaches $c_s$ at this $S_\\ell$", color=BLUE, ha="right", fontsize=10)
    ax.set_ylim(0, 1.02); ax.set_xlim(0, xm); ax.set_ylabel("$S_\\ell$", color=BLUE)
    ax.set_xlabel("distance $x$ (zoom near the well)")
    a2 = ax.twinx(); a2.spines["right"].set_visible(True)
    a2.step(x[sel], 1e3 * a[sel], where="mid", color=INK, lw=2, label="retained salt $\\sigma_s$")
    a2.plot(x[sel], 1e3 * f[sel], color=AQUA, lw=2, label="retained fines $\\sigma_f$")
    a2.set_ylim(0, 14); a2.set_ylabel("retained solids × 10³")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=11, frameon=True, framealpha=0.9)
    ax.set_title("(c) Drying and deposition, cell by cell", loc="left", fontsize=14)

    ax = fig.add_subplot(gs[1, 1])                               # (d) permeability
    ax.axvspan(0, XD[i], color=ORANGE, alpha=0.18, lw=0)
    ax.plot(x[sel], (ph / phi0)[sel], color=MUTED, lw=1.6, label="$\\phi/\\phi_0$")
    ax.plot(x[sel], kk(ph, a, f)[sel], color=PURPLE, lw=2.2,
            label=f"$k/k_0$ ($\\beta_s$ = {bs:.1f}, $\\beta_f$ = {bf:.1f})")
    ax.set_xlim(0, xm); ax.set_ylim(0.55, 1.1); ax.axhline(1, color=MUTED, lw=0.6)
    ax.set_xlabel("distance $x$ (zoom near the well)")
    ax.legend(loc="lower right", fontsize=11, frameon=False)
    ax.set_title("(d) Damage: porosity and permeability", loc="left", fontsize=14)

    ax = fig.add_subplot(gs[1, 2])                               # (e) inside one cell
    sg = np.linspace(0.08, 0.62, 300)
    ax.plot(sg, om_ahead * sl_ahead / sg, color=BLUE, lw=1.6, ls="--",
            label="flash, no crystallisation ($\\omega = Y/S_\\ell$)")
    ax.plot(sg, np.minimum(om_ahead * sl_ahead / sg, 1), color=INK, lw=1.4, ls=":",
            label="equilibrium limit ($\\tau_s \\to 0$)")
    ax.axhline(1, color=MUTED, lw=0.7)
    q = pts[pts[:, 0] <= pv + 1e-9]
    if len(q):
        old = q[:, 0] < pv - 1e-9
        ini = q[:, 0] < 0.45
        ax.scatter(q[old & ~ini, 1], q[old & ~ini, 2], s=38, color=ORANGE, alpha=0.45, zorder=3, lw=0)
        ax.scatter(q[old & ini, 1], q[old & ini, 2], s=38, facecolor="none", edgecolor=ORANGE, alpha=0.6, zorder=3)
        ax.scatter(q[~old, 1], q[~old, 2], s=90, facecolor=ORANGE if pv >= 0.45 else "none", edgecolor=INK, zorder=4)
    ax.scatter([], [], s=50, color=ORANGE, label="simulation: cells at the front")
    ax.scatter([], [], s=50, facecolor="none", edgecolor=ORANGE, label="simulation: first cell (PVI < 0.25)")
    sf = s[(s > 1e-4) & (s < swr - 1e-3)]
    if len(sf):
        ax.axvline(sf[0], color=BLUE, lw=1.5, alpha=0.8)
        ax.text(sf[0] + (0.008 if sf[0] > 0.3 else -0.008), 1.42, "cell drying", color=BLUE, fontsize=10, va="top",
                ha="left" if sf[0] > 0.3 else "right")
    if pv >= 1.99:
        ax.annotate(f"kinetic supersaturation\n$\\omega \\approx$ {sup:.2f} $c_s$ (not 1.00)", xy=(0.145, sup + 0.01),
                    xytext=(0.60, 1.28), fontsize=11, color=ORANGE, arrowprops=dict(arrowstyle="->", color=ORANGE))
    ax.set_xlim(0.62, 0.08); ax.set_ylim(0.35, 1.45)
    ax.set_xlabel("cell $S_\\ell$ (drying →)"); ax.set_ylabel("$\\omega / c_s$")
    ax.legend(loc="lower right", fontsize=10, frameon=True, framealpha=0.9)
    ax.set_title("(e) Inside one cell: flash vs rate", loc="left", fontsize=14)

    axc = fig.add_subplot(gs[2, :]); axc.axis("off")
    axc.add_patch(plt.Rectangle((0, 0), 1, 1, transform=axc.transAxes, color="#f4f1ea", lw=0))
    axc.text(0.012, 0.5, textwrap.fill(caption(pv), 165), fontsize=15.5, va="center", ha="left",
             transform=axc.transAxes)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", facecolor="white")
    plt.close(fig)
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", default=None, help="comma-separated sample indices: write PNG stills only")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.preview:
        for i in map(int, a.preview.split(",")):
            frame(i).save(OUT / f"preview_mechanism_{i}.png")
        return
    # one frame every 4 samples up to 0.5 PVI (fast early motion), every 2 samples after
    seq = [i for i in range(len(P)) if (P[i] <= 0.5 + 1e-9 and i % 4 == 3) or (P[i] > 0.5 + 1e-9 and i % 2 == 1)]
    if seq[-1] != len(P) - 1:
        seq.append(len(P) - 1)
    frames = [frame(i) for i in seq]
    dur = [160] * len(frames)
    dur[0], dur[-1] = 2000, 6000
    # captions change at fixed PVI: hold the first frame of each new caption a little longer
    for n in range(1, len(seq)):
        if caption(P[seq[n]]) != caption(P[seq[n - 1]]):
            dur[n] = 1800
    pal = [im.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for im in frames]
    pal[0].save(OUT / "mechanism.gif", save_all=True, append_images=pal[1:], duration=dur, loop=0, optimize=True)
    frame(len(P) - 1, dpi=100).save(OUT / "mechanism.png", optimize=True)
    print(f"{len(frames)} frames, {sum(dur) / 1000:.1f} s ->", OUT / "mechanism.gif")


if __name__ == "__main__":
    main()
