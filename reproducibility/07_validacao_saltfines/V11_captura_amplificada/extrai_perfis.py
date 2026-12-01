# -*- coding: utf-8 -*-
"""V11 - extrai os perfis de Sa congelados (somente leitura dos resultados armazenados).

Uso:
    export OMP_NUM_THREADS=1
    python3 extrai_perfis.py

Fontes:
    v3  : VTU Sal_retido do caso base armazenado (resultados_v3/v3_campos, snapshot 18, PVI 0,35), via
          comum.vcomum.le_v3 (vtk, nunca meshio); 800 celulas de 0,125, retidas as de x < 8.
    S1  : V10_deposito_sal/resultados/saltfines/b_S1_N800.npz (rodada (b) do V10 com o conjunto S1,
          800 celulas, PVI 0,35), campo Sa, x < 8.
Saidas: resultados/perfil_Sa_v3.csv, resultados/perfil_Sa_S1.csv (x, Sa) e resultados/perfis_resumo.json.
Nenhum arquivo armazenado e alterado.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

RES = os.path.join(RAIZ, "V11_captura_amplificada", "resultados")
os.makedirs(RES, exist_ok=True)


def grava(nome, x, sa):
    with open(os.path.join(RES, f"perfil_Sa_{nome}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["x", "Sa"])
        for a, b in zip(x, sa):
            w.writerow([repr(float(a)), repr(float(b))])


def resumo(x, sa):
    plat = (x > 1.0) & (x < 4.5)
    return {"n_celulas": int(len(x)), "dx": float(x[1] - x[0]), "x_max": float(x[-1]),
            "plato_mediana_1_4p5": float(np.median(sa[plat])), "Sa_max": float(sa.max()),
            "x_ultima_celula_Sa_gt_1e-6": float(x[sa > 1e-6].max()),
            "integral_Sa": float(np.sum(sa) * (x[1] - x[0]))}


out = {}
s = vc.le_v3(18)
x, sa = s["x"], s["campos"]["Sa"]
m = x < 8.0
grava("v3", x[m], sa[m])
out["v3"] = dict(resumo(x[m], sa[m]), fonte="resultados_v3/v3_campos snapshot 18", pvi=float(s["pvi"]),
                 arquivo=s["arquivo"])
d = np.load(os.path.join(RAIZ, "V10_deposito_sal/resultados/saltfines/b_S1_N800.npz"), allow_pickle=True)
x1, sa1 = np.asarray(d["x"], float), np.asarray(d["Sa"], float)[-1]      # ultima amostra = PVI 0,35
m1 = x1 < 8.0
grava("S1", x1[m1], sa1[m1])
out["S1"] = dict(resumo(x1[m1], sa1[m1]), fonte="V10_deposito_sal/resultados/saltfines/b_S1_N800.npz",
                 pvi=float(np.asarray(d["pvi"]).ravel()[-1]))
with open(os.path.join(RES, "perfis_resumo.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
