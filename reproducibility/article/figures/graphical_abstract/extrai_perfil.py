# -*- coding: utf-8 -*-
"""Extrai, do caso base (TC-B, PVI = 10), os perfis de sal e finos retidos usados no mini-gráfico do
graphical abstract. São os mesmos dados do painel (b) da Fig. 5 do artigo (figures/profiles.pdf).
Grava data/perfil_caso_base.csv, para o GA poder ser refeito sem o repositório hidro-geo-quim.

Uso: python -B extrai_perfil.py        (só NumPy; leitura, nada é alterado na origem)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RES = Path(RP.R07)
d = np.load(RES / "TC-B.npz")
M = json.load(open(RES / "metricas_tc.json", encoding="utf-8"))
x = d["x"]
sal, finos = d["p_Sa"][-1], d["p_Sf"][-1]
xd = float(M["TC-B"]["x_030_final"])
sel = x <= 8.0
# os números que o artigo cita (Seç. 4): x_D = 3,22; patamar de sal 0,0112; pico de finos 0,035
assert abs(xd - 3.22) < 0.01, xd
assert abs(float(np.max(finos[sel])) - 0.035) < 0.001, float(np.max(finos[sel]))
assert abs(float(np.median(sal[(x > 0.5) & (x < xd - 0.3)])) - 0.0112) < 0.0002
np.savetxt(AQUI / "data" / "perfil_caso_base.csv", np.c_[x[sel], sal[sel], finos[sel]], delimiter=",",
           header=f"caso base TC-B, PVI = 10, x_D = {xd:.6f}\nx,sigma_s,sigma_f", fmt="%.8e")
print(f"perfil: {int(sel.sum())} pontos, x_D = {xd:.3f}, max sigma_f = {np.max(finos[sel]):.4f}")
