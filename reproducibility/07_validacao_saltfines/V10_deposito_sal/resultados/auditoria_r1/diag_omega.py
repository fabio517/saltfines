import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria V10 r1: diagnostico da diluicao na regiao bifasica sem mudanca de porosidade
# (c_e = 0: sem dissolucao mineral -> D = 0; sigma_ai = 0: sem finos -> Sf = P = 0).
# Nenhum patch P1/P2. Params: v3_params.json + conjunto + mesh_cells=500, dt_max=0.04, c_e=0, sigma_ai=0.
import sys, json, numpy as np
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from harness_saltfines import build_model, snapshot
from comum import vcomum as vc
from saltfines import Params
conj = sys.argv[1]
P = json.load(open(vc.V3_DIR + "/v3_params.json")); P.update(vc.conjuntos(conj)["overrides"])
P.update(mesh_cells=500, dt_max=0.04, c_e=0.0, sigma_ai=0.0)
p = Params.legado(**P)
m = build_model(p)
xs=[]; ts=[]
for k in range(1, 16):
    m.advance_to_pvi(0.02*k)
s = snapshot(m, extra_rates=False)
out = {k: np.asarray(s[k], float) for k in ("x","S_l","Y","A","Sa","phi","C","psi_l","f","Sf","D","P")}
np.savez(f"{RP.OUTPUT}/scratch/aud/diag_{conj}.npz", **out, n_cuts=m.n_cuts, t=m.t)
print(conj, "n_cuts", m.n_cuts, "t", m.t, "salt_err", m.balance_errors()["salt_err"])
