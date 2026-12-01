"""Utilitarios comuns da pasta 08 (caminhos, revisao do saltfines, leitura de dados)."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, os, subprocess, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
SALTFINES_PAI = RP.SALTFINES_SRC_STR
PASTA07 = RP.VAL07_STR
RES = os.path.join(AQUI, "resultados")
DADOS = os.path.join(AQUI, "dados")
PY = RP.PYTHON
if SALTFINES_PAI not in sys.path:
    sys.path.insert(0, SALTFINES_PAI)

def git_rev():
    r = subprocess.run(["git", "-C", SALTFINES_PAI, "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    s = subprocess.run(["git", "-C", SALTFINES_PAI, "status", "--short", "saltfines"], capture_output=True, text=True)
    return {"rev": r.stdout.strip(), "sujo": [l for l in s.stdout.splitlines() if l.strip()]}

def le(nome, pasta=RES):
    return json.load(open(os.path.join(pasta, nome), encoding="utf-8"))

def grava(nome, obj, pasta=RES):
    os.makedirs(pasta, exist_ok=True)
    with open(os.path.join(pasta, nome), "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, ensure_ascii=False, sort_keys=True)
