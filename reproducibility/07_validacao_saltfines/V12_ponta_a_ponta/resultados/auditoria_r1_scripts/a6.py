import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math
import numpy as np
SF=(RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines")
res={}
for c in ("S0","S1","S2","so_cs"):
    j=json.load(open(f"{SF}/B_{c}.json")); z=np.load(f"{SF}/B_{c}.npz"); p=j["params"]
    k=int(np.argmin(np.abs(z["pvi"]-0.35))); x=z["x"]; dx=x[1]-x[0]
    s=(p["r_skin"]-p["r_w"])/p["domain_length"]
    W=np.log((p["r_w"]+s*(x+dx/2))/(p["r_w"]+s*(x-dx/2)))
    Sa,Sf,phi=z["Sa"][k],z["Sf"][k],z["phi"][k]; kap=z["kappa"][k]
    R=1+p["beta_a"]*Sa+p["beta_f"]*Sf; phi0=p["porosidade"]
    kc=lambda ph: (ph/phi0)**p["n_kc"]*((1-phi0)/(1-ph))**2
    print(c,"kappa check",np.abs(kc(phi)/R-kap).max())
    sk=np.sum((1/kap-1)*W)
    sk_nobeta=np.sum((R/(1+p["beta_f"]*Sf)/kc(phi)*0+ (1+p["beta_f"]*Sf)/kc(phi) -1)*W)
    phin=np.minimum(phi+Sa,1)  # sem halita na porosidade
    sk_noall=np.sum(((1+p["beta_f"]*Sf)/kc(phin)-1)*W)
    a=[q for q in j["amostras"] if abs(q["pvi"]-0.35)<1e-9][0]
    res[c]=(sk-sk_nobeta, sk-sk_noall)
    print(c,"skin pkg",a["skin_k"],"offline",sk,"salt(beta)",sk-sk_nobeta,"salt(beta+KC)",sk-sk_noall)
print("ratio S0/S1 beta",res["S0"][0]/res["S1"][0],"beta+KC",res["S0"][1]/res["S1"][1])
