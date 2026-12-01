import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - r_denso: repete L_S0_N400 e L_S1_N400_pvi0.5 (protocolo "longa", 400 celulas, teto 0,02 ate
# PVI 0,5) com amostras a cada 0,002 PVI (= 3 passos de 0,02) ate PVI 0,24, para medir o erro da interpolacao linear do
# skin_k a x_dry igual (as rodadas originais tem amostras a cada 0,02 PVI). Sem P1/P2; build_model(p) puro.
# Params: v3_params.json + mesh_cells 400, dt_max 0.1 (+ c_s, omega_0, c_g de S1 na rodada S1).
# Uso: OMP_NUM_THREADS=1 python r_denso.py S0|S1
import json, sys, time
import numpy as np

sys.dont_write_bytecode = True
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from harness_saltfines import build_model, snapshot  # noqa: E402
from saltfines import Params  # noqa: E402

nome = sys.argv[1]
P = json.load(open((RP.V3_DIR_STR + "/v3_params.json")))
P.update(mesh_cells=400, dt_max=0.1)
if nome == "S1":
    P.update(c_s=0.14866117705079387, omega_0=0.06513405589264168, c_g=0.026302484367808097)
p = Params.legado(**P)
m = build_model(p)
alvos = [0.002 * k for k in range(1, 121)]
out = {"pvi": [], "t": [], "skin_k": [], "x_dry30": [], "n_cuts": [], "Sa": [], "Sf": [], "phi": [], "kappa": [],
       "S_l": [], "D": []}
t0 = time.time()
for a in alvos:
    ta = a / p.pvi_scale
    eps = max(p.dt_min, 1e-12 * max(1.0, ta))
    while ta - m.t > eps:
        dt = min(m.dt_next, 0.02)
        r = ta - m.t
        if r <= 1.05 * dt:
            dt = r
        elif r < 2.0 * dt:
            dt = 0.5 * r
        m.step(dt)
    s = snapshot(m, extra_rates=False)
    o = m.observables()
    x, Sl = s["x"], s["S_l"]
    i = np.nonzero((Sl[:-1] < 0.30) & (Sl[1:] >= 0.30))[0]
    xd = float(x[i[0]] + (0.30 - Sl[i[0]]) * (x[i[0] + 1] - x[i[0]]) / (Sl[i[0] + 1] - Sl[i[0]])) if i.size else 0.0
    out["pvi"].append(a); out["t"].append(float(m.t)); out["skin_k"].append(float(o["skin_k"]))
    out["x_dry30"].append(xd); out["n_cuts"].append(int(m.n_cuts))
    for k in ("Sa", "Sf", "phi", "kappa", "S_l", "D"):
        out[k].append(np.asarray(s[k], dtype=float))
out["x"] = np.asarray(snapshot(m, extra_rates=False)["x"])
np.savez_compressed(f"{RAIZ}/V12_ponta_a_ponta/resultados/auditoria_r2_scripts/denso_{nome}.npz",
                    **{k: np.asarray(v) for k, v in out.items()})
print(nome, "ok", time.time() - t0, "s, cortes", m.n_cuts, "passos", m.n_steps)
