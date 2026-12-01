import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import sys, json, numpy as np
sys.path.insert(0, (RP.CCS_STR + '/07_validacao_saltfines'))
import harness_saltfines as H
from saltfines import Params
tau=float(sys.argv[1]); cw=float(sys.argv[2]); cg=float(sys.argv[3]); dt=float(sys.argv[4]); cs=float(sys.argv[5]); om=float(sys.argv[6])
p=Params.legado(domain_length=1.0, mesh_cells=2, c_g=cg, c_e=0.0, sigma_ai=0.0, alpha_diss=0.0, c_w=cw, c_s=cs, omega_0=om,
         tau_salt=tau, tau_strand=min(0.05,tau/4), dt_init=dt, dt_max=dt)
m=H.build_model(p); H.set_state(m, **H.residual_brine_state(p))
i0=int(np.argmin(m.x))
Sl0=p.s_wr; t_dry=None; t_on=None
def val(n): return float(m.field(n)[i0])
while m.t < 50*0.3*0.5*p.s_wr/cw:
    m.step(dt)
    sl=val('S_l')
    if t_on is None and val('A')+val('Sa')>1e-10: t_on=m.t; f_on=1-sl/Sl0
    if sl<1e-9 and t_dry is None: t_dry=m.t; break
G=lambda t: t/(0.3*0.5*Sl0)
Geq=((1-cw)*(1-om)-cg)/cw; Gph=(1-cw-cg)/cw
print(json.dumps(dict(tau=tau,cw=cw,cg=cg,dt=dt,G_dry=G(t_dry),G_eq=Geq,G_phantom=Gph,f_on=f_on,fstar=1-om/cs,ncuts=m.n_cuts)))
