import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import sys, json, numpy as np
sys.path.insert(0, (RP.CCS_STR + '/07_validacao_saltfines'))
import harness_saltfines as H
from saltfines import Params
N=int(sys.argv[1]); tau=float(sys.argv[2]); cw=float(sys.argv[3]); cg=float(sys.argv[4]); tend=float(sys.argv[5]); dtmax=float(sys.argv[6])
p=Params.legado(domain_length=10.0, mesh_cells=N, c_g=cg, c_e=0.0, sigma_ai=0.0, alpha_diss=0.0, c_w=cw,
         tau_salt=tau, tau_strand=min(0.05, tau/4) if tau<0.2 else 0.05, dt_max=dtmax)
m=H.build_model(p)
H.set_state(m, **H.residual_brine_state(p))
ts=[];xs=[]
x=H.x_centres(m)
while m.t < tend-1e-9:
    m.step(min(m.dt_next, tend-m.t) if tend-m.t>1e-9 else None)
    sl=m.field('S_l')[m.order]
    dry = x[sl < p.s_wr/2]
    ts.append(m.t); xs.append(float(dry.max()) if dry.size else 0.0)
ts=np.array(ts); xs=np.array(xs)
sel=(xs>1.0)&(xs<0.8*xs.max()+0.2*1.0)
v=np.polyfit(ts[sel],xs[sel],1)[0] if sel.sum()>3 else float('nan')
s=H.snapshot(m, extra_rates=False)
q=1-s['A']-s['P']
drym = s['S_l']<1e-6
D=p.s_wr*(1-p.omega_0-cg)+cw*(1-p.s_wr); Db=p.s_wr*(1-cg)+cw*(1-p.s_wr)
out=dict(N=N,tau=tau,cw=cw,cg=cg,v=v,vRHa=cw/(0.3*D),vRHb=cw/(0.3*Db),
  Cq_dry_mean=float(np.mean((s['C']/q)[drym])) if drym.any() else None,
  Cq_dry_max=float(np.max((s['C']/q)[drym])) if drym.any() else None,
  Sa_dry_mean=float(np.mean(s['Sa'][drym][2:-3])) if drym.sum()>6 else None, Sa_ceil=0.3*p.s_wr*p.omega_0,
  water_err=m.balance_errors()['water_err'], salt_err=m.balance_errors()['salt_err'], ncuts=m.n_cuts, nsteps=m.n_steps)
print(json.dumps(out))
