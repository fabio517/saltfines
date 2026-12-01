# -*- coding: utf-8 -*-
"""Figura e numeros da injecao limitada por pressao no caso base (Secao 3.3 da dissertacao).

Le as tres rodadas de roda_controle.py (TC-B, 1000 celulas, ate 10 PVI):

    CP-vazao     vazao imposta
    CP-teto1.5   teto da sobrepressao no poco = 1.5 vezes a inicial
    CP-teto1.3   teto = 1.3

e grava thesis/Figures/base-case-tc-pressure.pdf, no estilo das demais figuras do Cap. 3 (importado de
thesis/visuals/plots/base_case.py):

    (a) vazao relativa u/u0 contra o volume injetado;
    (b) sobrepressao relativa no poco, (u/u0) RD_ap, com os dois tetos.

Grava tambem resultados/CP-resumo.json com os numeros que o texto cita, e confere por assercao
esses numeros, de modo que uma mudanca nos dados interrompe a geracao em vez de produzir uma figura
que contradiga o texto.

Uso:
    PY=python3
    $PY figuras_controle.py                 # grava em thesis/Figures, PNG de conferencia em resultados/
    $PY figuras_controle.py --sem-assercoes
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
TESE = Path(str(RP.THESIS))
T_PVI = 30.0                     # tempo por PVI a vazao nominal: phi0 L / u0 = 0.3 * 100 / 1

_spec = importlib.util.spec_from_file_location("base_case", TESE / "visuals" / "plots" / "base_case.py")
bc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc)
INK, INK2, MUTED, GRID, COR, LARGURA = bc.INK, bc.INK2, bc.MUTED, bc.GRID, bc.COR, bc.LARGURA
TRACO = (0, (5, 1.6))
RODADAS = (("CP-vazao", None), ("CP-teto1.5", 1.5), ("CP-teto1.3", 1.3))
CHECA = True


def checa(cond, *info):
    if CHECA:
        assert cond, info


def carrega(rid):
    j = json.load(open(RES / f"{rid}.json", encoding="utf-8"))
    chaves = j["amostras"][0].keys()
    return j, {k: np.array([a[k] for a in j["amostras"]]) for k in chaves}


def intervalos(pvi, mascara):
    """Trechos [inicio, fim] de PVI em que a mascara vale."""
    saida, ini = [], None
    for k, v in enumerate(mascara):
        if v and ini is None:
            ini = pvi[k - 1] if k > 0 else pvi[k]
        if not v and ini is not None:
            saida.append((float(ini), float(pvi[k - 1])))
            ini = None
    if ini is not None:
        saida.append((float(ini), float(pvi[-1])))
    return saida


def resumo():
    R = {}
    ref = None
    for rid, teto in RODADAS:
        j, H = carrega(rid)
        pvi = H["pvi"]
        fim = -1
        checa(abs(pvi[fim] - 10.0) < 1e-6, rid, pvi[fim])
        r = {
            "teto": teto,
            "t_10": float(H["t"][fim]),
            "atraso": float(H["t"][fim] / (10.0 * T_PVI) - 1.0),
            "u_min": float(H["u_ratio"].min()),
            "pvi_u_min": float(pvi[int(np.argmin(H["u_ratio"]))]),
            "u_10": float(H["u_ratio"][fim]),
            "p_max": float(H["p_ratio"].max()),
            "pvi_p_max": float(pvi[int(np.argmax(H["p_ratio"]))]),
            "RD_ap_max": float(H["RD_ap"].max()),
            "pvi_RD_ap_max": float(pvi[int(np.argmax(H["RD_ap"]))]),
            "RD_ap_10": float(H["RD_ap"][fim]),
            "RD_ap_min_tarde": float(H["RD_ap"][pvi > 0.5].min()),
            "pvi_RD_ap_min_tarde": float(pvi[pvi > 0.5][int(np.argmin(H["RD_ap"][pvi > 0.5]))]),
            "skin_k_10": float(H["skin_k"][fim]),
            "skin_ap_10": float(H["skin_ap"][fim]),
            "k_glob_10": float(H["k_glob"][fim]),
            "salt_err": float(H["salt_err"][fim]),
            "fines_err": float(H["fines_err"][fim]),
            "passos": int(j["passos"]),
            "tempo_s": float(j["tempo_s"]),
            "limitado": intervalos(pvi, H["u_ratio"] < 1.0 - 1e-12),
            "excesso_max": (float((H["p_ratio"] / teto - 1.0).max()) if teto else None),
        }
        if ref is None:
            ref = r
        else:
            r["dif_skin_k"] = r["skin_k_10"] / ref["skin_k_10"] - 1.0
            r["dif_skin_ap"] = r["skin_ap_10"] / ref["skin_ap_10"] - 1.0
        R[rid] = r
    return R


def figura(plt, saida):
    from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
    fig, axs = plt.subplots(1, 2, figsize=(LARGURA, 2.35),
                            gridspec_kw={"wspace": 0.32, "left": 0.075, "right": 0.985, "top": 0.89,
                                         "bottom": 0.17})
    a, b = axs
    estilos = {"CP-vazao": dict(color=MUTED, lw=1.0),
               "CP-teto1.5": dict(color=COR["brine"], ls=TRACO),
               "CP-teto1.3": dict(color=INK)}
    nomes = {"CP-vazao": "prescribed rate", "CP-teto1.5": r"ceiling $\Pi = 1.5$",
             "CP-teto1.3": r"ceiling $\Pi = 1.3$"}
    for rid, teto in RODADAS:
        _, H = carrega(rid)
        pvi = H["pvi"][1:]
        a.plot(pvi, H["u_ratio"][1:], label=nomes[rid], **estilos[rid])
        b.plot(pvi, H["p_ratio"][1:], label=nomes[rid], **estilos[rid])
        if teto:
            b.axhline(teto, color=estilos[rid]["color"], lw=0.5, ls=":")
    a.set_ylabel(r"injection rate $u/u_0$")
    a.set_ylim(0.6, 1.04)
    b.set_ylabel(r"overpressure $(p_w-\bar{p})/(p_w-\bar{p})_0$")
    b.set_ylim(0.95, 1.85)
    a.legend(loc="lower left", handlelength=2.2)
    a.set_title("(a) Injection rate", loc="left", fontweight="bold")
    b.set_title("(b) Overpressure at the well", loc="left", fontweight="bold")
    marcas = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10]
    for ax in (a, b):
        ax.set_xscale("log")
        ax.set_xlim(0.005, 10.0)
        ax.xaxis.set_major_locator(FixedLocator(marcas))
        ax.xaxis.set_major_formatter(FixedFormatter([f"{m:g}" for m in marcas]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("pore volumes injected (PVI)")
        ax.grid(color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.savefig(saida / "base-case-tc-pressure.pdf")
    fig.savefig(RES / "base-case-tc-pressure.png", dpi=220)
    plt.close(fig)


def assercoes(R):
    """Os numeros que o texto da Secao 3.3 cita, arredondados como no texto."""
    v, a, b = R["CP-vazao"], R["CP-teto1.5"], R["CP-teto1.3"]
    # vazao imposta: e o caso base da Tabela de observaveis (PVI 10)
    checa(abs(v["skin_k_10"] - 78.86) < 0.01 and abs(v["skin_ap_10"] - 3.219) < 1e-3, v)
    checa(abs(v["RD_ap_10"] - 1.41) < 0.005, v["RD_ap_10"])
    checa(abs(v["RD_ap_max"] - 1.74) < 0.005 and abs(v["pvi_RD_ap_max"] - 0.25) < 1e-9, v)
    checa(abs(v["RD_ap_min_tarde"] - 1.25) < 0.005 and abs(v["pvi_RD_ap_min_tarde"] - 3.0) < 0.35, v)
    # teto 1.5: limita so no deslocamento
    checa([round(x, 2) for x in a["limitado"][0]] == [0.04, 0.5] and len(a["limitado"]) == 1, a["limitado"])
    checa(abs(a["u_min"] - 0.86) < 0.005 and abs(a["pvi_u_min"] - 0.25) < 1e-9, a)
    checa(a["u_10"] == 1.0 and abs(a["atraso"] - 0.004) < 0.0005, a)
    # teto 1.3: limita no deslocamento e de novo no fim
    lim = [[round(x, 2) for x in t] for t in b["limitado"]]
    checa(lim == [[0.02, 1.45], [5.8, 10.0]], lim)
    checa(abs(b["u_min"] - 0.75) < 0.005 and abs(b["pvi_u_min"] - 0.25) < 1e-9, b)
    checa(abs(b["u_10"] - 0.92) < 0.005 and abs(b["atraso"] - 0.035) < 0.0005, b)
    # o dano de formacao quase nao muda; a sobrepressao fica no teto
    for r in (a, b):
        checa(abs(r["dif_skin_k"]) < 1e-4 and abs(r["dif_skin_ap"]) < 1e-3, r)
        checa(r["excesso_max"] < 0.005, r["excesso_max"])
        checa(abs(r["salt_err"]) < 1e-12 and abs(r["fines_err"]) < 1e-12, r)


def main():
    global CHECA
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--saida", default=str(TESE / "Figures"))
    ap.add_argument("--sem-assercoes", action="store_true")
    a = ap.parse_args()
    CHECA = not a.sem_assercoes
    R = resumo()
    (RES / "CP-resumo.json").write_text(json.dumps(R, indent=1), encoding="utf-8")
    print(json.dumps(R, indent=1))
    assercoes(R)
    plt = bc.estilo()
    figura(plt, Path(a.saida))
    print(f"figura em {a.saida}/base-case-tc-pressure.pdf; PNG de conferencia em {RES}")


if __name__ == "__main__":
    main()
