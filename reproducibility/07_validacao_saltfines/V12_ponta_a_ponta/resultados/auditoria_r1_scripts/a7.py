import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math
import numpy as np
SF=(RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines")
def L(tag): return json.load(open(f"{SF}/{tag}.json")), np.load(f"{SF}/{tag}.npz")
for tag in ("L_S0_N400","L_S2_N400","L_S2_N400_teto0.05","L_cw02_N400","L_cw02_N800","L_cw005_N400","L_S1_N400_pvi0.5"):
    j,z=L(tag); t=z["p_t"]; dt=z["p_dt"]; tstart=t-dt
    a=dt[tstart<15-1e-9].max(); b=dt[tstart>=15-1e-9].max() if (tstart>=15).any() else None
    print(tag,"dtmax<PVI0.5",a,"dtmax after",b,"t_end",t[-1],"dt_max param",j["params"]["dt_max"],"cuts",j["n_cuts"])
a,_=L("L_S2_N400");b,_=L("L_S2_N400_teto0.05")
la,lb=a["amostras"][-1],b["amostras"][-1]
print("teto x_dry",lb["x_dry30"]/la["x_dry30"]-1,"skin",lb["skin_k"]/la["skin_k"]-1)
a,_=L("L_cw02_N400");b,_=L("L_cw02_N800")
la,lb=a["amostras"][-1],b["amostras"][-1]
print("cw02 mesh x_dry",lb["x_dry30"]/la["x_dry30"]-1,"skin",lb["skin_k"]/la["skin_k"]-1)
# mesh order
for c in ("S0","S1","S1g"):
    v=[ [q for q in L(f"A_{c}_N{N}")[0]["amostras"] if abs(q["pvi"]-0.3)<1e-9][0]["skin_k"] for N in (500,1000,2000)]
    d1,d2=v[0]-v[1],v[1]-v[2]; pp=math.log(d1/d2)/math.log(2); print(c,v,"p",pp,"rich",v[2]-d2/(2**pp-1))
# skin at equal x_dry (sample-interp)
for tag in ("L_S0_N400","L_cw02_N400","L_cw005_N400","L_S2_N400"):
    j,z=L(tag); xs=np.array([q["x_dry30"] if q["x_dry30"]==q["x_dry30"] else 0.0 for q in j["amostras"]]); sk=np.array([q["skin_k"] for q in j["amostras"]])
    o=[]
    for al in (1.0,2.0,3.0):
        k=np.nonzero(xs>=al)[0]
        if k.size==0 or k[0]==0: o.append(None); continue
        k=k[0]; w=(al-xs[k-1])/(xs[k]-xs[k-1]); o.append(round(sk[k-1]+w*(sk[k]-sk[k-1]),3))
    print(tag,o)
