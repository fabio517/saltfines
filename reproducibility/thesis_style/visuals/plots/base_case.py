"""Figuras do caso base do Capitulo 3 (perfis em PVI 0,35 e evolucao do skin).

Refaz em PDF vetorial, no estilo das demais figuras da tese (Times, matematica
STIX, largura do texto de 160 mm), as duas figuras que eram PNG de 140 dpi
gravadas pelo pacote (v3_perfis.png e v3_skin.png). Os dados sao os mesmos:
a rodada armazenada do caso base (S0, 800 celulas), que a tese cita.

Duas etapas, para que a figura possa ser refeita sem o repositorio do grupo:

  extract  le os VTU e o historico da rodada armazenada e grava CSVs em data/
           (precisa de vtk: rode com o venv do Firedrake)
  plot     le os CSVs e grava os PDFs em thesis/Figures (so matplotlib/numpy)

Uso:
  OMP_NUM_THREADS=1 python3 visuals/plots/base_case.py extract
  visuals/.venv/bin/python visuals/plots/base_case.py plot [--saida DIR]

Cada figura confere, por assercao, os valores que o texto cita (frentes, picos,
skin), de modo que uma mudanca nos dados interrompe a geracao em vez de
produzir uma figura que contradiga o texto.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import csv
import json
import os
from pathlib import Path

AQUI = Path(__file__).resolve().parent
DADOS = AQUI / "data"
TESE = AQUI.parent.parent
RODADA = Path(RP.V3_DIR_STR)
PVI_PERFIL = 0.35

# nomes do VTU do pacote -> simbolos da tese
CAMPOS = {
    "Saturacao_gas": "S_g", "Saturacao_liquido": "S_l", "Salinidade_omega": "omega",
    "Sal_suspenso": "A", "Sal_retido": "sigma_s", "Finos_suspensos": "c_f",
    "Finos_retidos": "sigma_f", "Finos_aderidos": "sigma_a", "Mineral_dissolvido": "c_m",
    "Porosidade": "phi", "k_sobre_k0": "k_k0",
}


# ---------------------------------------------------------------------------------------------------------------
# extract
# ---------------------------------------------------------------------------------------------------------------
def extract(rodada=RODADA):
    import numpy as np
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    import xml.etree.ElementTree as ET

    # o .pvd lista os instantes; o tempo adimensional vira PVI por u/(phi0 L) = 1/30
    params = json.loads((rodada / "v3_params.json").read_text())
    escala = params["u_darcy"] / (params["porosidade"] * params["domain_length"])
    raiz = ET.parse(rodada / "v3_campos.pvd").getroot()
    ds = [(float(d.get("timestep")) * escala, d.get("file")) for d in raiz.iter("DataSet")]
    pvi, arq = min(ds, key=lambda t: abs(t[0] - PVI_PERFIL))
    assert abs(pvi - PVI_PERFIL) < 1e-6, pvi

    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(rodada / arq))
    r.Update()
    g = r.GetOutput()
    x = vtk_to_numpy(g.GetPoints().GetData())[:, 0]
    pd = g.GetPointData()
    vals = {CAMPOS[pd.GetArrayName(i)]: vtk_to_numpy(pd.GetArray(i)) for i in range(pd.GetNumberOfArrays())
            if pd.GetArrayName(i) in CAMPOS}
    # DG0 gravado em pontos descontinuos: os dois pontos de cada celula tem o mesmo valor
    ids = vtk.vtkIdList()
    linhas = []
    for c in range(g.GetNumberOfCells()):
        g.GetCellPoints(c, ids)
        p = [ids.GetId(k) for k in range(ids.GetNumberOfIds())]
        linhas.append([0.5 * (x[p[0]] + x[p[-1]])] + [float(np.mean(vals[k][p])) for k in CAMPOS.values()])
    linhas.sort(key=lambda t: t[0])
    DADOS.mkdir(exist_ok=True)
    with open(DADOS / "base_case_profiles_pvi035.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["x"] + list(CAMPOS.values()))
        for ln in linhas:
            w.writerow([f"{v:.10g}" for v in ln])
    # historico: copia integral (PVI, skin, skin aparente, RD, K_glob...)
    (DADOS / "base_case_history.csv").write_text((rodada / "v3_historico.csv").read_text())
    (DADOS / "base_case_params.json").write_text(json.dumps(params, indent=1, sort_keys=True))
    print(f"perfil em PVI {pvi:.4f} ({arq}), {len(linhas)} celulas -> {DADOS}")


# ---------------------------------------------------------------------------------------------------------------
# plot
# ---------------------------------------------------------------------------------------------------------------
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1"
# uma cor por entidade; as faixas de regiao usam as cores da Figura 2.2 (main.tex)
COR = {"gas": "#c0392b", "brine": "#2a78d6", "salt": "#c9821b", "fines": "#7a3b2e",
       "phi": "#1baf7a", "k": INK}
REGIAO = {"dry": "#F2DDC3", "bank": "#CFE3EA", "brine": "#A8C8DD"}
LARGURA = 160.0 / 25.4


def estilo():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    for f in ("Times_New_Roman.ttf", "Times_New_Roman_Bold.ttf", "Times_New_Roman_Italic.ttf",
              "Times_New_Roman_Bold_Italic.ttf"):
        p = Path("/usr/share/fonts/truetype/msttcorefonts") / f
        if p.exists():
            font_manager.fontManager.addfont(str(p))
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Nimbus Roman", "Liberation Serif", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8.5, "axes.titlesize": 8.5, "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.3,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "axes.labelcolor": INK,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "legend.frameon": False, "lines.linewidth": 1.15,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    return plt


def ler_csv(caminho):
    import numpy as np
    with open(caminho) as fh:
        r = csv.reader(fh)
        cab = next(r)
        m = np.array([[float(v) for v in ln] for ln in r])
    return {k: m[:, i] for i, k in enumerate(cab)}


def frentes(P):
    """x_D: cruzamento de S_l = 0,30 (criterio da tese); x_F: ultima celula com gas."""
    import numpy as np
    x, Sl, Sg = P["x"], P["S_l"], P["S_g"]
    j = int(np.flatnonzero((Sl[:-1] < 0.30) & (Sl[1:] >= 0.30))[0])
    xD = x[j] + (0.30 - Sl[j]) * (x[j + 1] - x[j]) / (Sl[j + 1] - Sl[j])
    xF = float(x[np.flatnonzero(Sg > 1e-6)[-1]])
    return float(xD), xF


def faixas(ax, xD, xF, xmax):
    ax.axvspan(0, xD, color=REGIAO["dry"], alpha=0.55, lw=0, zorder=0)
    ax.axvspan(xD, xF, color=REGIAO["bank"], alpha=0.55, lw=0, zorder=0)
    ax.axvspan(xF, xmax, color=REGIAO["brine"], alpha=0.45, lw=0, zorder=0)
    for xv in (xD, xF):
        ax.axvline(xv, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)


def letra(ax, s):
    ax.text(0.012, 0.965, s, transform=ax.transAxes, ha="left", va="top", fontsize=8.5,
            fontweight="bold", color=INK, zorder=10)


def figura_perfis(plt, P, saida):
    import numpy as np
    from matplotlib.ticker import LogLocator, NullFormatter
    x = P["x"]
    xD, xF = frentes(P)
    # o que o texto do Capitulo 3 cita deste perfil
    assert abs(xD - 5.52) < 0.01 and abs(xF - 92.8) < 0.13, (xD, xF)
    assert abs(P["sigma_s"].max() - 0.027) < 5e-4 and abs(P["A"].max() - 0.0117) < 5e-5
    assert abs(P["c_f"].max() - 0.0575) < 5e-4 and abs(P["sigma_f"].max() - 0.0412) < 2e-4
    assert abs(P["phi"].min() - 0.261) < 1e-3 and abs(P["phi"].max() - 0.312) < 1e-3
    assert abs(P["k_k0"].min() - 0.0147) < 2e-4

    fig, axs = plt.subplots(3, 2, figsize=(LARGURA, 4.95), sharex="col",
                            gridspec_kw={"width_ratios": [1.0, 2.25], "hspace": 0.10, "wspace": 0.28,
                                         "left": 0.075, "right": 0.915, "top": 0.925, "bottom": 0.085})
    xlim = [(0.0, 8.0), (0.0, 100.0)]
    com_salmoura = P["S_l"] > 0.01                  # omega so existe onde ha salmoura
    om = np.where(com_salmoura, P["omega"], np.nan)
    params = json.loads((DADOS / "base_case_params.json").read_text())
    cs = params["c_s"]
    for c in range(2):
        a0, a1, a2 = axs[0, c], axs[1, c], axs[2, c]
        for ax in (a0, a1, a2):
            faixas(ax, xD, xF, 100.0)
            ax.set_xlim(*xlim[c])
            ax.grid(color=GRID, lw=0.5, zorder=0.5)
            ax.set_axisbelow(True)
        # saturacoes e salinidade
        a0.plot(x, P["S_g"], color=COR["gas"], label=r"$S_g$", zorder=3)
        a0.plot(x, P["S_l"], color=COR["brine"], label=r"$S_\ell$", zorder=3)
        a0.plot(x, om, color=COR["salt"], ls=(0, (5, 1.6)), label=r"$\omega$", zorder=3)
        a0.axhline(cs, color=COR["salt"], lw=0.7, ls=":", zorder=2)
        a0.set_ylim(-0.03, 1.13)                    # folga no topo para a letra do painel
        a0.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        # solidos: retidos por volume total (cheio), em suspensao por volume poroso (tracejado)
        a1.plot(x, P["sigma_s"], color=COR["salt"], label=r"$\sigma_s$", zorder=3)
        a1.plot(x, P["A"], color=COR["salt"], ls=(0, (5, 1.6)), label=r"$A$", zorder=3)
        a1.plot(x, P["sigma_f"], color=COR["fines"], label=r"$\sigma_f$", zorder=3)
        a1.plot(x, P["c_f"], color=COR["fines"], ls=(0, (5, 1.6)), label=r"$c_f$", zorder=3)
        a1.set_ylim(-0.002, 0.062)
        # porosidade e permeabilidade (eixo log a direita)
        a2.plot(x, P["phi"], color=COR["phi"], label=r"$\phi$", zorder=3)
        a2.axhline(params["porosidade"], color=COR["phi"], lw=0.6, ls=":", zorder=2)
        a2.set_ylim(0.255, 0.318)
        b2 = a2.twinx()
        b2.semilogy(x, P["k_k0"], color=COR["k"], lw=1.0, label=r"$k/k_0$", zorder=3)
        b2.set_ylim(0.01, 1.6)
        b2.yaxis.set_major_locator(LogLocator(base=10, numticks=4))
        b2.yaxis.set_minor_formatter(NullFormatter())
        b2.tick_params(axis="y", colors=INK2, labelsize=7.5)
        for s in ("top",):
            b2.spines[s].set_visible(False)
        b2.spines["right"].set_color(MUTED)
        if c == 1:
            b2.set_ylabel(r"$k/k_0$", labelpad=2)
        else:
            b2.set_yticklabels([])
        a2.set_xlabel(r"$x$")
        for ax in (a0, a1, a2):
            ax.spines["top"].set_visible(False)
            if c == 1:
                ax.spines["right"].set_visible(False)
        if c == 0:
            a0.set_ylabel("saturation, salinity")
            a1.set_ylabel("volume fraction")
            a2.set_ylabel(r"$\phi$")
        else:
            for ax in (a0, a1, a2):
                ax.set_yticklabels([])
        if c == 1:
            # legendas so no painel largo
            a0.legend(loc="center right", bbox_to_anchor=(1.0, 0.60), ncol=3, handlelength=2.0,
                      columnspacing=1.0)
            a0.text(60.0, cs + 0.02, r"$c_s$", color=COR["salt"], fontsize=7.5, va="bottom")
            a1.legend(loc="upper center", ncol=4, handlelength=2.0, columnspacing=1.0)
            h1, l1 = a2.get_legend_handles_labels()
            h2, l2 = b2.get_legend_handles_labels()
            a2.legend(h1 + h2, l1 + l2, loc="lower center", ncol=2, handlelength=2.0, columnspacing=1.0)
        # nomes das frentes logo acima do painel; o titulo da coluna fica acima deles
        for xv, nome in ((xD, r"$x_D$"), (xF, r"$x_F$")):
            if xlim[c][0] < xv < xlim[c][1]:
                a0.text(xv, 1.015, nome, ha="center", va="bottom", fontsize=8.0, color=INK,
                        transform=a0.get_xaxis_transform())
    axs[0, 0].set_title(r"Near the well, $x \leq 8$", loc="left", fontweight="bold", pad=13)
    axs[0, 1].set_title("Whole domain", loc="left", fontweight="bold", pad=13)
    for ax, s in zip(axs.flat, ("(a)", "(b)", "(c)", "(d)", "(e)", "(f)")):
        letra(ax, s)
    fig.savefig(saida / "base-case-profiles.pdf")
    fig.savefig(DADOS.parent / "base-case-profiles.png", dpi=220)
    plt.close(fig)
    return xD, xF


def figura_skin(plt, H, saida):
    pvi = H["pvi"]
    i = int(abs(pvi - PVI_PERFIL).argmin())
    # valores da Tabela de observaveis (PVI 0,35)
    assert abs(H["skin_k"][i] - 115.2) < 0.05 and abs(H["skin_ap"][i] - 10.9) < 0.05
    assert abs(H["RD"][i] - 15.8) < 0.05 and abs(H["k_glob"][i] - 0.118) < 5e-4
    fig, axs = plt.subplots(1, 2, figsize=(LARGURA, 2.35),
                            gridspec_kw={"wspace": 0.40, "left": 0.075, "right": 0.925, "top": 0.89,
                                         "bottom": 0.17})
    a, b = axs
    a.plot(pvi, H["skin_k"], color=INK, label=r"$s$, from the absolute permeability")
    a.plot(pvi, H["skin_ap"], color=COR["brine"], ls=(0, (5, 1.6)),
           label=r"$s_{\mathrm{ap}}$, including the total mobility")
    a.set_ylabel("skin factor")
    a.set_ylim(0, 125)
    a.legend(loc="upper left", handlelength=2.2)
    b.plot(pvi, H["RD"], color="#eb6834", label=r"$RD$, damage ratio")
    b.set_ylabel(r"damage ratio $RD$")
    b.set_ylim(0, 17)
    b.set_yticks([0, 4, 8, 12, 16])
    c = b.twinx()
    c.plot(pvi, H["k_glob"], color=COR["brine"], ls=(0, (5, 1.6)), label=r"$K_{\mathrm{glob}}/k_0$")
    c.set_ylabel(r"$K_{\mathrm{glob}}/k_0$")
    c.set_ylim(0, 1.06)
    c.spines["top"].set_visible(False)
    c.spines["right"].set_color(MUTED)
    c.tick_params(axis="y", colors=INK2)
    h1, l1 = b.get_legend_handles_labels()
    h2, l2 = c.get_legend_handles_labels()
    b.legend(h1 + h2, l1 + l2, loc="center right", handlelength=2.2)
    a.set_title("(a) Skin factor", loc="left", fontweight="bold")
    b.set_title("(b) Damage ratio and global permeability", loc="left", fontweight="bold")
    for ax in (a, b):
        ax.set_xlabel("pore volumes injected (PVI)")
        ax.set_xlim(0, 0.36)
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
    fig.savefig(saida / "base-case-skin.pdf")
    fig.savefig(DADOS.parent / "base-case-skin.png", dpi=220)
    plt.close(fig)


def plot(saida):
    plt = estilo()
    saida = Path(saida)
    P = ler_csv(DADOS / "base_case_profiles_pvi035.csv")
    H = ler_csv(DADOS / "base_case_history.csv")
    xD, xF = figura_perfis(plt, P, saida)
    figura_skin(plt, H, saida)
    print(f"x_D = {xD:.3f}, x_F = {xF:.3f}; figuras em {saida}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract", help="VTU e historico da rodada armazenada -> data/*.csv (precisa de vtk)")
    e.add_argument("--rodada", default=str(RODADA))
    p = sub.add_parser("plot", help="data/*.csv -> PDFs da tese")
    p.add_argument("--saida", default=str(TESE / "Figures"))
    a = ap.parse_args()
    if a.cmd == "extract":
        extract(Path(a.rodada))
    else:
        plot(a.saida)


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()
