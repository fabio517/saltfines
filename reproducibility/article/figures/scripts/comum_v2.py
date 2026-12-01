# -*- coding: utf-8 -*-
"""Comum as figuras da versao 2 (revisao cega, rodada 1): caso base do artigo lido de 09_revisao_artigo/resultados.
BASE: rodada do caso base (VISC por padrao; o primeiro argumento da linha de comando troca, por exemplo B0)."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comum_fig as cf

R09 = Path((RP.CCS_STR + "/09_revisao_artigo/resultados"))
AN = cf.ART.parent / "analise" / "resultados"
BASE = sys.argv[1] if len(sys.argv) > 1 else "VISC"
BLUE, ORANGE, AQUA, BAND, PURPLE = "#2a78d6", "#eb6834", "#1baf7a", "#9ec5f4", "#7b4fbf"
INK, INK2, MUTED = cf.INK, cf.INK2, cf.MUTED
COR = cf.bc.COR
XLABEL = r"distance $x$ (units of $L/100$)"


def rodada(rid=None):
    rid = rid or BASE
    d = np.load(R09 / f"{rid}.npz")
    j = json.load(open(R09 / f"{rid}.json", encoding="utf-8"))
    return d, j


def cheio(d, pvi):
    i = int(np.argmin(np.abs(d["cheio_pvi"] - pvi)))
    assert abs(d["cheio_pvi"][i] - pvi) < 1e-9, pvi
    return {k[2:]: d[k][i] for k in d.files if k.startswith("c_")}


def numeros():
    """Numeros ja formatados que o texto usa (analise/resultados/numeros.json), para conferir contra a figura."""
    return json.load(open(AN / "numeros.json", encoding="utf-8"))


def confere_base(nome_json="skin.json"):
    """A analise lida foi feita sobre a mesma rodada que a figura usa."""
    K = json.load(open(AN / nome_json, encoding="utf-8"))
    assert K["origem_caso_base"].endswith("/" + BASE), (K["origem_caso_base"], BASE)
    return K
