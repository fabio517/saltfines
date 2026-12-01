import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import sys, json, numpy as np
sys.path.insert(0,(RP.CCS_STR + "/07_validacao_saltfines"))
from harness_saltfines import Params, build_model, fixed_dt_params, run_fixed, snapshot
SF=(RP.CCS_STR + "/07_validacao_saltfines/V03_damkohler/resultados/sf/")
# b_Da1_N50_Cr0.5 independent setup
cs=0.26; v=1/0.3; dx=0.2; tau=(1-cs)*0.2/(v*1.0); dt=0.5*dx/v; n=int(round(9/dt))
p=fixed_dt_params(Params.legado(mesh_cells=50,domain_length=10.0,c_inlet=0.0,lambda_salt=0.0,sigma_ai=0.0,alpha_diss=0.0,c_e=0.0,tau_salt=tau),dt)
m=build_model(p,inlet={"Y":1.02*cs}); run_fixed(m,n,dt); s=snapshot(m)
r=json.load(open(SF+"b_Da1_N50_Cr0.5.json"))
print("b ncuts",m.n_cuts,"max|Y-stored|",np.max(np.abs(s["Y"]-np.array(r["perfis"]["Y"]))),"max|A-stored|",np.max(np.abs(s["A"]-np.array(r["perfis"]["A"]))))
Y=s["Y"];A=s["A"];Sl=1-A;om=Y/Sl;d=(om-cs)/(1.02*cs-cs);Da=0.3*Sl*dx/tau;print("law",np.max(np.abs(d-np.cumprod(1/(1+Da)))))
# a_Da1_N50_Cr0.5
eps=0.2/(v*1.0); p=fixed_dt_params(Params.legado(mesh_cells=50,domain_length=10.0,c_inlet=0.10,c_e=0.016,alpha_diss=0.0,sigma_ai=0.0,gamma_diss=1e4,phi_max_ratio=3.0,eps_diss=eps),dt)
m=build_model(p,initial={"C":0.10}); run_fixed(m,n,dt); s=snapshot(m)
r=json.load(open(SF+"a_Da1_N50_Cr0.5.json"))
print("a ncuts",m.n_cuts,"max|M-stored|",np.max(np.abs(s["M"]-np.array(r["perfis"]["M"]))))
