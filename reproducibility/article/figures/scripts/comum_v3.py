# -*- coding: utf-8 -*-
"""Comum as figuras da versao 3 (v0.6 do artigo, main_v06b.tex): mesmo estilo e mesmos dados das versoes 2, com corpo
minimo de 8 pt no tamanho impresso, e conferencia dos valores plotados contra os macros de numeros_v04.tex (a v0.6 usa os
numeros da v0.4). So muda a apresentacao: nenhum dado e recalculado de forma diferente."""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comum_fig as cf  # noqa: E402

FONTE_MIN = 8.0
MAC = dict(re.findall(r"\\nvdef\{(\w+)\}\{(.*?)\}%", open(cf.RP.NUMEROS_TEX, encoding="utf-8").read()))


def estilo():
    plt = cf.estilo()
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 8.5, "axes.labelsize": 8.5, "xtick.labelsize": 8.0,
                         "ytick.labelsize": 8.0, "legend.fontsize": 8.0, "legend.title_fontsize": 8.0})
    return plt


def mac(nome):
    """Valor numerico de um macro de numeros_v04.tex (aceita \\ensuremath{-}x)."""
    t = MAC[nome].replace("\\ensuremath{-}", "-").replace("\\ensuremath{", "").replace("}", "")
    return float(t)


def confere(valor, nome, casas=None):
    """O valor plotado arredonda para o macro do texto da v0.4."""
    t = MAC[nome].replace("\\ensuremath{-}", "-")
    if casas is None:
        casas = len(t.split(".")[1]) if "." in t else 0
    assert f"{valor:.{casas}f}" == f"{mac(nome):.{casas}f}", (nome, valor, MAC[nome])


def fecha(fig, nome):
    cf.proibidas(fig)
    m = cf.corpo_minimo(fig)
    assert m >= FONTE_MIN - 1e-9, f"{nome}: corpo minimo {m} pt"
    fig.savefig(cf.ART / f"{nome}.pdf")
    fig.savefig(cf.PREV / f"{nome}.png", dpi=150)
    print(f"{nome}.pdf gravado; corpo minimo {m:.1f} pt")
