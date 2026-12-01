import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2: rerodada independente (harness direto, sem roda_saltfines.py) de duas rodadas novas da revisao r1.
import sys, json, numpy as np
sys.path.insert(0, (RP.CCS_STR + "/07_validacao_saltfines"))
from harness_saltfines import Params, build_model, fixed_dt_params, run_fixed, snapshot
SF = (RP.CCS_STR + "/07_validacao_saltfines/V03_damkohler/resultados/sf/")
v = 1 / 0.3
caso = sys.argv[1]
if caso == "a_eps15_g1":
    dx = 100.0 / 200; dt = 0.5 * dx / v; n = int(round(90 / dt))
    p = fixed_dt_params(Params.legado(mesh_cells=200, domain_length=100.0, c_inlet=0.10, c_e=0.016, alpha_diss=0.0, sigma_ai=0.0,
                               gamma_diss=1.0, phi_max_ratio=3.0, eps_diss=15.0), dt)
    m = build_model(p, initial={"C": 0.10}); campos = ("M", "D", "C", "phi")
else:  # x800_b_Da10_Cr0.5
    cs = 0.26; dx = 10.0 / 800; tau = (1 - cs) * 0.2 / (v * 10.0); dt = 0.5 * dx / v; n = int(round(9 / dt))
    p = fixed_dt_params(Params.legado(mesh_cells=800, domain_length=10.0, c_inlet=0.0, lambda_salt=0.0, sigma_ai=0.0, alpha_diss=0.0,
                               c_e=0.0, tau_salt=tau), dt)
    m = build_model(p, inlet={"Y": 1.02 * cs}); campos = ("Y", "A")
run_fixed(m, n, dt); s = snapshot(m)
r = json.load(open(SF + caso + ".json"))
out = {c: float(np.max(np.abs(np.asarray(s[c]) - np.array(r["perfis"][c])))) for c in campos}
out.update(caso=caso, n_cuts=int(m.n_cuts), n_steps=n, dt=dt, stored_n_steps=r["n_steps"], stored_dt=r["dt"])
print(json.dumps(out))
json.dump(out, open(f"{RP.VAL07_STR}/V03_damkohler/resultados/auditoria_r2_scripts/rerun2_{caso}.json", "w"), indent=1)
