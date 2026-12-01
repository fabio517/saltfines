"""Figura do artigo: calibracao do coeficiente de dano do sal (beta_s; `beta_a` no pacote) em ensaios de testemunho.

Le resultados/ajuste.json e resultados/run_R_central.npz e grava
  $SALTFINES_REPRO_OUTPUT/figures/calibration.pdf   (17,8 cm; texto >= 7 pt no tamanho final)
  resultados/calibration.png                                      (conferencia)
Estilo de thesis/visuals/plots/base_case.py (importado, como em 07_.../caso_consistente/figuras_controle.py).

Paineis: (a) Rostami, perfis do modelo a 200 PVI e medias medidas por plugue; (b) Rostami, k_pos/k_pre por plugue,
medido x modelo, com a perda repartida em Kozeny-Carman e bloqueio por sal; (c) fechamento k(sigma_s): Bacci (previsto),
plugues de Rostami, curvas com beta_s ajustado, so Kozeny-Carman e beta_s = 1000 da tese.
Yusof fica no texto e na tabela do LEIAME (justificativa no LEIAME, secao da figura).
Uso: python 05_figura.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import importlib.util
from pathlib import Path
import numpy as np
import comum8 as c8

TESE = Path(str(RP.THESIS))
_spec = importlib.util.spec_from_file_location("base_case", TESE / "visuals" / "plots" / "base_case.py")
bc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc)
INK, INK2, MUTED, GRID, COR = bc.INK, bc.INK2, bc.MUTED, bc.GRID, bc.COR
LARG = 17.8 / 2.54
SAIDA = RP.FIG_OUT

def main():
    plt = bc.estilo()
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7.2,
                         "ytick.labelsize": 7.2, "legend.fontsize": 7.0})
    A = c8.le("ajuste.json")
    assert not A["parcial"], "ajuste parcial: rode 03_ajuste.py sem --parcial"
    R, B = A["rostami"], A["bacci"]
    cen, med, fe = R["central"], R["medido"], R["frac_ent"]
    ba, inc = A["beta_a"]["valor"], A["beta_a"]["incerteza"]
    d = np.load(f"{c8.RES}/run_R_central.npz")
    pv = cen["pvi"]
    x = d[f"x_{pv}"] / 100.0
    Sa, Sl, Y, Aa, phi = (d[f"{k}_{pv}"] for k in ("Sa", "S_l", "Y", "A", "phi"))
    tot = Sa + phi * (Y + Aa)
    sig_k = float(np.hypot(0.04, 0.04))

    fig, axs = plt.subplots(1, 3, figsize=(LARG, 2.45),
                            gridspec_kw={"wspace": 0.62, "left": 0.062, "right": 0.992, "top": 0.89, "bottom": 0.165,
                                         "width_ratios": [1.1, 0.85, 1.12]})
    a, b, c = axs
    # ---------------------------------------------------------------- (a) perfis
    a.plot(x, 100 * tot, color=COR["salt"], label=r"$\sigma_s$, model")
    a.plot(x, 100 * Sa, color=COR["salt"], ls=(0, (4, 1.6)), lw=0.9, label=r"$\sigma_s$, pre-oven")
    seg = {"ent": (0.0, fe), "sai": (fe, 1.0)}
    fd = R["fechamento_direto"]
    for i, nm in enumerate(("ent", "sai")):
        x0, x1 = seg[nm]
        xm = 0.5 * (x0 + x1)
        a.plot([xm - 0.07], [100 * fd[nm]["sigma_s"]], marker="s", ms=4.2, mfc="white", mec=INK, mew=0.9, ls="none",
               label=r"$\sigma_s$, porosity" if i == 0 else None, zorder=5)
        a.plot([xm + 0.07], [100 * fd[f"{nm}_pela_massa"]["sigma_s"]], marker="D", ms=3.8, mfc="white", mec=INK, mew=0.9, ls="none",
               label=r"$\sigma_s$, mass" if i == 0 else None, zorder=5)
    a.plot([fe, fe], [0, 2.25], color=MUTED, lw=0.6, ls=":")
    ymax = 3.3
    a.set_ylim(0, ymax)
    a.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
    a.text(0.5 * fe, 2.22, "inlet plug", ha="center", va="top", fontsize=7.2, color=INK2)
    a.text(0.5 * (1 + fe), 2.22, "outlet plug", ha="center", va="top", fontsize=7.2, color=INK2)
    a.set_xlim(0, 1)
    a.set_xlabel(r"distance from inlet, $x/L$")
    a.set_ylabel(r"retained salt $\sigma_s$ ($10^{-2}$)")
    a2 = a.twinx()
    a2.plot(x, Sl, color=COR["brine"], lw=1.0)
    for nm in ("ent", "sai"):
        x0, x1 = seg[nm]
        a2.plot([0.5 * (x0 + x1)], [med[f"Sw_{nm}"]], marker="o", ms=4.0, mfc="white", mec=COR["brine"], mew=0.9, ls="none", zorder=5)
    a2.set_ylim(0, 1.5)
    a2.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    a2.set_ylabel(r"water saturation $S_w$", color=COR["brine"])
    a2.tick_params(axis="y", colors=COR["brine"])
    a2.spines["top"].set_visible(False)
    a.plot([], [], color=COR["brine"], lw=1.0, label=r"$S_w$, model")
    a.plot([], [], marker="o", ms=4.0, mfc="white", mec=COR["brine"], mew=0.9, ls="none", label=r"$S_w$, measured")
    a.legend(loc="upper left", ncol=2, handlelength=1.5, labelspacing=0.25, columnspacing=0.7, borderaxespad=0.1,
             bbox_to_anchor=(-0.02, 1.0), fontsize=7.0)
    a.set_title("(a) Core state after 200 PVI", loc="left", fontweight="bold")
    # ---------------------------------------------------------------- (b) k por plugue
    nomes = [("ent", "inlet\nplug"), ("sai", "outlet\nplug"), ("comp", "whole\ncore")]
    kc_only = {"ent": cen["k_ent_so_KC"], "sai": cen["k_sai_so_KC"]}
    kc_only["comp"] = 1.0 / (fe / kc_only["ent"] + (1 - fe) / kc_only["sai"])
    w = 0.34
    for i, (nm, rot) in enumerate(nomes):
        km, kk = cen[f"k_{nm}"], kc_only[nm]
        b.bar(i + 0.2, 1 - kk, w, bottom=kk, color=COR["phi"], alpha=0.75, lw=0, label="pore-volume loss (Kozeny–Carman)" if i == 0 else None)
        b.bar(i + 0.2, kk - km, w, bottom=km, color=COR["salt"], alpha=0.85, lw=0, label=r"throat blocking ($\beta_s\sigma_s$)" if i == 0 else None)
        b.plot([i + 0.2 - w / 2, i + 0.2 + w / 2], [km, km], color=INK, lw=1.3)
        fitted = nm == "comp"
        b.errorbar([i - 0.2], [med[f"k_{nm}"]], yerr=[med[f"k_{nm}"] * sig_k], fmt="o", ms=4.6, color=INK,
                   mfc=INK if fitted else "white", mew=0.9, elinewidth=0.8, capsize=2, zorder=5)
    b.plot([], [], "o", ms=4.6, color=INK, mfc=INK, label="measured, fitted")
    b.plot([], [], "o", ms=4.6, color=INK, mfc="white", mew=0.9, label="measured, held out")
    b.plot([], [], color=INK, lw=1.3, label="model")
    b.set_xticks(range(3))
    b.set_xticklabels([r for _, r in nomes])
    b.set_xlim(-0.55, 2.55)
    b.set_ylim(0.5, 1.26)
    b.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    b.set_ylabel(r"$k/k_0$ after flooding")
    b.axhline(1.0, color=MUTED, lw=0.5)
    b.legend(loc="upper center", ncol=1, handlelength=1.5, labelspacing=0.2, borderaxespad=0.15, fontsize=7.0,
             bbox_to_anchor=(0.5, 1.02))
    b.set_title("(b) Permeability of each plug", loc="left", fontweight="bold")
    # ---------------------------------------------------------------- (c) fechamento
    phi0b = 0.2259
    sg = np.linspace(0, 0.10, 300)
    kcf = lambda s, p0: ((p0 - s) / p0) ** 3 * ((1 - p0) / (1 - p0 + s)) ** 2
    c.fill_between(100 * sg, kcf(sg, phi0b) / (1 + inc["p2.5"] * sg), kcf(sg, phi0b) / (1 + inc["p97.5"] * sg), color=COR["salt"], alpha=0.22, lw=0)
    c.plot(100 * sg, kcf(sg, phi0b) / (1 + ba * sg), color=COR["salt"], label=rf"$\beta_s = {ba:.0f}$ (fitted)")
    c.plot(100 * sg, kcf(sg, phi0b), color=COR["phi"], ls=(0, (4, 1.6)), label=r"$\beta_s = 0$ (Kozeny–Carman)")
    c.plot(100 * sg, kcf(sg, phi0b) / (1 + 1000 * sg), color=MUTED, ls=":", lw=1.2, label=r"$\beta_s = 1000$ (thesis)")
    c.errorbar([100 * p["sigma_s"] for p in B["pares"]], [p["k_medido"] for p in B["pares"]],
               yerr=[0.03 * p["k_medido"] for p in B["pares"]], fmt="s", ms=4.4, color=INK, mfc="white", mew=0.9,
               elinewidth=0.8, capsize=2, label="Bacci et al. (2011)", zorder=5)
    c.plot([100 * fd["ent"]["sigma_s"], 100 * fd["sai"]["sigma_s"]], [med["k_ent"], med["k_sai"]], "o", ms=4.6, color=INK, mfc="white", mew=0.9,
           ls="none", label="Rostami et al. (2025)", zorder=6)
    c.set_ylim(0, 1.0)
    c.set_xlim(0, 10.0)
    c.set_xlabel(r"measured pore-volume loss, $\sigma_s$ ($10^{-2}$)")
    c.set_ylabel(r"$k/k_0$")
    c.legend(loc="upper right", handlelength=1.9, labelspacing=0.22, borderaxespad=0.0, fontsize=7.0, bbox_to_anchor=(1.04, 1.04))
    c.set_title("(c) Damage closure", loc="left", fontweight="bold")
    for ax in (a, b, c):
        ax.grid(color=GRID, lw=0.5, axis="y")
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
    for ax in (b, c):
        ax.spines["right"].set_visible(False)
    SAIDA.mkdir(parents=True, exist_ok=True)
    fig.savefig(SAIDA / "calibration.pdf")
    fig.savefig(f"{c8.RES}/calibration.png", dpi=250)
    print("gravado", SAIDA / "calibration.pdf")

if __name__ == "__main__":
    main()
