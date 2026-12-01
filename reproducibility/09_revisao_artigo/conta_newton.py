# -*- coding: utf-8 -*-
"""Iteracoes de Newton por passo no caso base do artigo (VISC), ate PVI = 1: media no deslocamento (ate a chegada do choque)
e depois. Medida pura (harness_saltfines.newton_counter): nao altera a marcha. Saida: resultados/newton_VISC.json."""
import json
import sys
from pathlib import Path
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402

import numpy as np

sys.path.insert(0, RP.SALTFINES_SRC_STR)
sys.path.insert(0, RP.VAL07_STR)
from saltfines import Model, Params          # noqa: E402
import harness_saltfines as H                # noqa: E402

p = Params(sigma_ai=0.004, visc_gas=0.060, visc_water=0.798)
m = Model(p)
c = H.newton_counter(m)
marcos, n_ant = {}, 0
for pv in (0.10, 0.20, 0.30, 0.40, 0.60, 1.00):
    m.advance_to_pvi(pv)
    its = c["its_list"][n_ant:]
    marcos[f"ate_{pv:g}"] = {"passos": len(its), "its_media": float(np.mean(its)), "its_max": int(max(its))}
    n_ant = len(c["its_list"])
    print(pv, marcos[f"ate_{pv:g}"], flush=True)
L = c["its_list"]
n_desl = sum(marcos[k]["passos"] for k in ("ate_0.1", "ate_0.2", "ate_0.3"))
saida = {"params_diferem": {"sigma_ai": 0.004, "visc_gas": 0.060, "visc_water": 0.798}, "tolerancias": H.solver_tolerances(m), "trechos": marcos,
         "deslocamento_ate_0.3": {"passos": n_desl, "its_media": float(np.mean(L[:n_desl])), "its_max": int(max(L[:n_desl]))},
         "depois_0.4_a_1": {"passos": len(L) - n_desl - marcos["ate_0.4"]["passos"], "its_media": float(np.mean(L[n_desl + marcos["ate_0.4"]["passos"]:])),
                            "its_max": int(max(L[n_desl + marcos["ate_0.4"]["passos"]:]))},
         "falhas": c["fails"], "dt_max": p.dt_max, "courant_choque": None}
Path(__file__).resolve().parent.joinpath("resultados/newton_VISC.json").write_text(json.dumps(saida, indent=1), encoding="utf-8")
print(json.dumps(saida, indent=1))
