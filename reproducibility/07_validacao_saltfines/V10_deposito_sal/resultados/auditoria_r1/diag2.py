import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria V10 r1: lei RH sem mudanca de porosidade (c_e = 0, sigma_ai = 0), com serie x_dry(t).
# Nenhum patch P1/P2. Params: v3_params.json + conjunto + mesh_cells=N, dt_max=20/N, c_e=0, sigma_ai=0.
import sys, json, numpy as np
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from harness_saltfines import build_model, snapshot
from comum import vcomum as vc
from saltfines import Params
conj, N = sys.argv[1], int(sys.argv[2])
P = json.load(open(vc.V3_DIR + "/v3_params.json")); P.update(vc.conjuntos(conj)["overrides"])
P.update(mesh_cells=N, dt_max=20.0/N, c_e=0.0, sigma_ai=0.0)
m = build_model(Params.legado(**P))
prof = {k: [] for k in ("S_l","Y","A","Sa","phi","psi_l","f")}; ts=[]
for k in range(1, 16):
    m.advance_to_pvi(0.02*k)
    s = snapshot(m, extra_rates=False); ts.append(m.t)
    for kk in prof: prof[kk].append(np.asarray(s[kk], float))
np.savez(f"diag2_{conj}_N{N}.npz", x=np.asarray(s["x"]), t=np.array(ts), n_cuts=m.n_cuts, **{k: np.vstack(v) for k, v in prof.items()})
print(conj, N, "n_cuts", m.n_cuts, "salt_err", m.balance_errors()["salt_err"])
