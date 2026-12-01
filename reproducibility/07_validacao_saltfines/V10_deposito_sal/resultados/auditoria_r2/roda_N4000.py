import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2: rodada extra S0 (completa) e f (phi constante) em 4000 celulas, protocolo da serie (a) (dt_max = 20/N),
# para testar se law_ratio de S0 passa de 1.02 com o refino. Sem P1/P2; Params: v3_params.json + mesh_cells, dt_max
# (+ c_e = 0, sigma_ai = 0 na variante f). Nao grava nada fora de resultados/auditoria_r2/.
import sys, json, time, numpy as np
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from harness_saltfines import build_model, snapshot
from saltfines import Params
var = sys.argv[1]; N = int(sys.argv[2])
P = json.load(open((RP.V3_DIR_STR + "/v3_params.json")))
P.update(mesh_cells=N, dt_max=20.0 / N)
if var == "f": P.update(c_e=0.0, sigma_ai=0.0)
p = Params.legado(**P); m = build_model(p); t0 = time.time()
st = {k: [] for k in ("S_l", "Y", "A", "Sa", "phi", "psi_l")}; ts, se = [], []
for k in range(1, 16):
    m.advance_to_pvi(0.02 * k); s = snapshot(m, extra_rates=False)
    for q in st: st[q].append(np.asarray(s[q], float))
    ts.append(float(m.t)); se.append(float(m.balance_errors()["salt_err"]))
    print(k, m.t, m.n_steps, m.n_cuts, time.time() - t0, flush=True)
np.savez_compressed(f"aud_{var}_S0_N{N}.npz", x=np.asarray(s["x"]), t=np.array(ts), salt_err=np.array(se),
                    n_cuts=m.n_cuts, n_steps=m.n_steps, **{q: np.vstack(v) for q, v in st.items()})
print("fim", m.n_steps, m.n_cuts, max(abs(np.array(se))), time.time() - t0)
