# -*- coding: utf-8 -*-
"""Shared locations for every script under reproducibility/.

All paths resolve relative to this file by default, so the folder can be cloned anywhere. Each location can be
overridden with an environment variable (the shell launchers read the same variables through env.sh):

  SALTFINES_REPRO_ROOT    root of the reproducibility tree (default: the folder holding this file). It plays the role
                          of the original hidro-geo-quim/CCS_Injetividade folder: 07_..., 08_..., 09_..., 10_... sit in it.
  SALTFINES_REPRO_OUTPUT  where regenerated numbers, tables and figures go (default: <root>/output)
  SALTFINES_SRC           folder that CONTAINS the `saltfines` package (default: the parent of <root>, i.e. the public
                          repository root). Not needed if the package is installed with pip.
  PYTHON                  interpreter used by launchers that start other scripts (default: python3 on PATH)
  PHREEQC                 PHREEQC command-line executable (default: `phreeqc` on PATH, else /usr/local/bin/phreeqc)
  PHREEQC_DATABASE_DIR    folder with pitzer.dat and phreeqc.dat (default: /usr/local/share/doc/phreeqc/database)
  MATLAB                  MATLAB executable, only for 10_verificacao_mrst (default: `matlab` on PATH)
  MRST_ROOT               MRST 2026a folder holding startup.m, only for 10_verificacao_mrst (default: <root>/external/MRST-2026a)
  SALTFINES_THESIS_DIR    folder with visuals/plots/base_case.py (plot style; default: <root>/thesis_style)
  SALTFINES_V3_DIR        legacy thesis run `resultados_v3` (only v3_params.json and v3_historico.csv are distributed, in external/resultados_v3; a few 07 audit scripts need the full run)
  CO2VIZ_DIR              thesis Blender package `visuals` (not distributed; graphical abstract only)
  KM2018_PDF              PDF of Kelly and Mathias (2018), only for 10_verificacao_mrst/km2018_vetor.py (not distributed)

Only locations live here: no model parameter or analysis choice.
"""
import os
import shutil
import sys
from pathlib import Path


def _p(var, default):
    v = os.environ.get(var)
    return Path(v).expanduser().resolve() if v else Path(default)


ROOT = _p("SALTFINES_REPRO_ROOT", Path(__file__).resolve().parent)
OUTPUT = _p("SALTFINES_REPRO_OUTPUT", ROOT / "output")

# The four study folders (original names kept, as cited in the thesis and the article)
CCS = ROOT
VAL07 = CCS / "07_validacao_saltfines"
AJ08 = CCS / "08_ajuste_experimental"
REV09 = CCS / "09_revisao_artigo"
MRST10 = CCS / "10_verificacao_mrst"
R07 = VAL07 / "caso_consistente" / "resultados"
R08 = AJ08 / "resultados"
R09 = REV09 / "resultados"
R10 = MRST10 / "resultados"

# Article analysis and figure scripts (inputs) and their regenerated outputs
ARTICLE = ROOT / "article"
ANALISE = ARTICLE / "analise"
FIG_SCRIPTS = ARTICLE / "figures" / "scripts"
ANALISE_OUT = OUTPUT / "analise" / "resultados"      # stored copies stay in article/analise/resultados
NUMEROS_TEX = OUTPUT / "numeros.tex"
TABELAS = OUTPUT / "tabelas"
FIG_OUT = OUTPUT / "figures"
PREVIEW_OUT = FIG_OUT / "previews"
THESIS_FIGURES = OUTPUT / "thesis_figures"           # 07 scripts that wrote into thesis/Figures write here

# saltfines package
SALTFINES_SRC = _p("SALTFINES_SRC", ROOT.parent)
SALTFINES_PKG = SALTFINES_SRC / "saltfines"

# Plot style shared with the thesis (copy of thesis/visuals/plots/base_case.py)
THESIS = _p("SALTFINES_THESIS_DIR", ROOT / "thesis_style")
THESIS_STYLE = THESIS / "visuals" / "plots" / "base_case.py"

# Not distributed (only needed by a few legacy scripts; see README)
V3_DIR = _p("SALTFINES_V3_DIR", ROOT / "external" / "resultados_v3")
CO2VIZ = _p("CO2VIZ_DIR", ROOT / "external" / "visuals")
KM2018_PDF = _p("KM2018_PDF", ROOT / "external" / "kelly_mathias_2018.pdf")

# External programs
PYTHON = os.environ.get("PYTHON", "python3")
PHREEQC = os.environ.get("PHREEQC") or shutil.which("phreeqc") or "/usr/local/bin/phreeqc"
PHREEQC_DATABASE_DIR = str(_p("PHREEQC_DATABASE_DIR", "/usr/local/share/doc/phreeqc/database"))
MATLAB = os.environ.get("MATLAB", "matlab")
MRST_ROOT = _p("MRST_ROOT", ROOT / "external" / "MRST-2026a")

# String forms, for scripts that build paths by concatenation
CCS_STR = str(CCS)
VAL07_STR = str(VAL07)
ANALISE_STR = str(ANALISE)
SALTFINES_SRC_STR = str(SALTFINES_SRC)
SALTFINES_PKG_STR = str(SALTFINES_PKG)
V3_DIR_STR = str(V3_DIR)
THESIS_FIGURES_STR = str(THESIS_FIGURES)


def add_saltfines():
    """Put SALTFINES_SRC on sys.path (harmless when the package is installed)."""
    if SALTFINES_SRC.is_dir() and str(SALTFINES_SRC) not in sys.path:
        sys.path.insert(0, str(SALTFINES_SRC))


if __name__ == "__main__":
    for k, v in sorted(globals().items()):
        if k.isupper() and not k.endswith("_STR"):
            print(f"{k:22s} {v}")
