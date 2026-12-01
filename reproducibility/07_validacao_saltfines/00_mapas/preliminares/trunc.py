import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import sys, json, numpy as np
sys.path.insert(0, (RP.CCS_STR + '/07_validacao_saltfines'))
import harness_saltfines as H
from saltfines import Params
L=float(sys.argv[1]); N=int(sys.argv[2]); dt=0.005; n=int(sys.argv[3])
p=H.fixed_dt_params(Params.legado(domain_length=L, mesh_cells=N), dt)
m=H.build_model(p); H.run_fixed(m, n, dt)
s=H.snapshot(m, extra_rates=False)
np.savez(f'trunc_L{int(L)}.npz', **{k:np.asarray(v) for k,v in s.items() if k in H.FIELDS+('x','S_l','phi')})
print(json.dumps(dict(L=L,N=N,ncuts=m.n_cuts,t=m.t)))
