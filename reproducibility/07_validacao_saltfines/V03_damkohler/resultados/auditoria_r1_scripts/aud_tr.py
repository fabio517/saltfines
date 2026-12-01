import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math, numpy as np
SF=(RP.CCS_STR + "/07_validacao_saltfines/V03_damkohler/resultados/sf/")
for N in (100,200):
    errs=[];eul=[]
    for cr in (0.125,0.25,0.5,1):
        r=json.load(open(SF+f"tr_L20_N{N}_Cr{cr:g}.json")); P=r["params"]; pf={k:np.array(v) for k,v in r["perfis"].items()}
        x=np.array(r["x"]); dx=P["domain_length"]/N; v=1/P["porosidade"]; t=r["t_final"]; eps=P["eps_diss"]; dt=r["dt"]; n=r["n_steps"]
        phimax=3*0.3; g=np.clip((phimax-pf["phi"])/(phimax-0.3),0,1)
        ceq=P["c_e"]*np.minimum(pf["C"],P["c_g"])/P["c_g"]
        sig=math.sqrt(2*dx*(1+cr)/2*v*t)
        for nsig in (6,):
            m=x>v*t+nsig*sig
        an=ceq*(1-math.exp(-t/eps))
        e=np.max(np.abs(pf["M"]-an)[m])/0.01
        ie=ceq*(1-(1+dt/eps)**-n)
        # implicit Euler with g (g~1)
        eu=np.max(np.abs(pf["M"]-ie)[m])/0.01
        errs.append(e); eul.append(eu)
        print(N,cr,"ncuts",r["n_cuts"],"t",t,"cells used",m.sum(),"err",e,"vs IE",eu, "gmin",g[m].min())
    print("orders",[math.log2(errs[i+1]/errs[i]) for i in range(3)])
