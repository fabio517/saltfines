# -*- coding: utf-8 -*-
"""Utilidades comuns das figuras do artigo IJGGC: estilo (base_case.py da tese), tamanhos finais e
captura das figuras originais da tese para conferir por asserção que os dados plotados são os mesmos.
Nenhum arquivo da tese ou de 07_validacao_saltfines é alterado: as originais são executadas com a saída
redirecionada para um diretório temporário e a figura é capturada antes de fechar."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import importlib.util
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

TESE = Path(str(RP.THESIS))
VAL = Path((RP.CCS_STR + "/07_validacao_saltfines"))
ART = RP.FIG_OUT              # figures go to the output folder; ART.parent holds numeros.tex and analise/resultados
PREV = RP.PREVIEW_OUT
PREV.mkdir(parents=True, exist_ok=True)
CM = 1 / 2.54
COL, PAG = 8.6 * CM, 17.8 * CM          # larguras finais (polegadas)
FONTE_MIN = 7.0

_spec = importlib.util.spec_from_file_location("base_case", TESE / "visuals" / "plots" / "base_case.py")
bc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bc)
INK, INK2, MUTED, GRID = bc.INK, bc.INK2, bc.MUTED, bc.GRID


def estilo():
    """Estilo da tese (base_case.estilo), com corpo >= 7 pt no tamanho final (sem reescala)."""
    plt = bc.estilo()
    plt.rcParams.update({"font.size": 8.0, "axes.titlesize": 8.0, "axes.labelsize": 8.0,
                         "xtick.labelsize": 7.0, "ytick.labelsize": 7.0, "legend.fontsize": 7.0,
                         "legend.title_fontsize": 7.0, "axes.spines.top": False, "axes.spines.right": False})
    return plt


def grade(ax):
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def rotulo(ax, texto):
    ax.set_title(texto, loc="left", fontweight="bold", color=INK, pad=3, fontsize=8.0)


def captura(funcao, *args, **kw):
    """Executa uma função original que salva e fecha a figura; devolve a(s) figura(s) capturada(s)."""
    import matplotlib.pyplot as plt
    guardadas, fechar = [], plt.close
    plt.close = lambda fig=None: guardadas.append(fig)
    try:
        funcao(*args, **kw)
    finally:
        plt.close = fechar
    return guardadas


def dados_eixo(ax):
    """Arrays (x, y) das linhas com mais de 2 pontos ou marcadores, mais os vértices de coleções."""
    L = [(np.asarray(l.get_xdata(), float), np.asarray(l.get_ydata(), float)) for l in ax.get_lines()
         if len(l.get_xdata()) > 0]
    P = [np.asarray(p.get_paths()[0].vertices) for p in ax.collections if p.get_paths()]
    return L, P


def confere_igual(meu, orig, nome, ignora_retas=True):
    """Todo conjunto de dados de `meu` existe em `orig` (bit a bit) e vice-versa, exceto retas auxiliares
    de 2 pontos (eixvline/axhline, retas de inclinação), que são conferidas à parte."""
    Lm, Pm = dados_eixo(meu)
    Lo, Po = dados_eixo(orig)
    def util(L):
        return [(x, y) for x, y in L if len(x) != 2 or not ignora_retas]
    def acha(a, B):
        return any(a[0].shape == b[0].shape and np.array_equal(a[0], b[0], equal_nan=True)
                   and np.array_equal(a[1], b[1], equal_nan=True) for b in B)
    for a in util(Lm):
        assert acha(a, Lo), f"{nome}: série plotada não existe na original ({len(a[0])} pontos)"
    for b in util(Lo):
        assert acha(b, Lm), f"{nome}: série da original ausente na nova ({len(b[0])} pontos)"
    for v in Pm:
        assert any(v.shape == w.shape and np.allclose(v, w, equal_nan=True) for w in Po), f"{nome}: faixa"
    return len(util(Lm)), len(Pm)


def corpo_minimo(fig):
    """Menor corpo de fonte (pt) de todos os textos visíveis da figura."""
    tam = []
    for t in fig.findobj(lambda o: hasattr(o, "get_fontsize") and hasattr(o, "get_text")):
        if t.get_text().strip() and t.get_visible():
            tam.append(t.get_fontsize())
    return min(tam)


def proibidas(fig, palavras=("bank", "bridge", "semismooth", "hawkins", "phantom", "column", "V09", "S0", "S1",
                             "S2", "S3", "TC-A", "TC-B", "declared")):
    textos = " | ".join(t.get_text() for t in fig.findobj(lambda o: hasattr(o, "get_text")) if t.get_text())
    ach = [w for w in palavras if w.lower() in textos.lower()]
    assert not ach, f"palavras proibidas no texto da figura: {ach}"
