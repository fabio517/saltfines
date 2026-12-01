import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, numpy as np, glob, os
R=(RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
S=R+"/series"
runs=json.load(open("aud_v07_runs.json"))
# localizacao dos cortes
nb=nt=nother=0; ncutsteps=0
pre_tstar=[]
for cid,r in runs.items():
    m=json.load(open(f"{S}/{cid}.json")); d=np.genfromtxt(f"{S}/{cid}.csv.gz",delimiter=",",names=True)
    dt=d["dt"]; t=d["t"]
    idry=int(np.argmax(d["S_l"]<1e-9))
    ion=r.get("on12_i",0)
    cs=np.where((np.abs(dt[1:]-m["dt"])>1e-9*m["dt"]) & (np.arange(1,len(dt))<idry+1))[0]+1
    # post-dry steps use dt_pos
    cs2=np.where((np.abs(dt[1:]-m["dt_pos"])>1e-9*m["dt_pos"]) & (np.arange(1,len(dt))>idry))[0]+1
    cs2=cs2[cs2<len(dt)-1]  # ultimo passo pode ser normal
    for i in cs:
        ncutsteps+=1
        if i>ion: nb+=1
        else: nother+=1
    nt+=len(cs2); ncutsteps+=len(cs2)
    tstar=r["ton_eq"]+r["tau"]
    if r["nivel"] in (0,1,2) and any(t[i]<=tstar for i in cs): pre_tstar.append(cid)
print("passos cortados: ramo/umido apos inicio",nb,"antes do inicio",nother,"cauda",nt,"total",ncutsteps)
print("rodadas com corte antes de t*:",pre_tstar)
nocut=[r for r in runs.values() if r["n_cuts"]==0]
print(len(nocut),"sem corte; onset ratio max", max(r["on12_ratio"] for r in nocut), "ceil",max(r["ceil"] for r in nocut),"salt",max(r["salt_glob"] for r in nocut),"co2",max(r["co2"] for r in nocut))
for cid in ['S0_cgS_omr_cwaq_tau0.2_d0','S0_cg0_om0_cwdecl_tau0.2_d1']:
    r=runs[cid]; d=np.genfromtxt(f"{S}/{cid}.csv.gz",delimiter=",",names=True)
    i0=r["on0_i"]; i1=r["on12_i"]
    print(cid,"cry>0 idx",i0,"cry",d["cry"][i0],"f_V",1-d["S_l"][i0]/d["S_l"][0],"| >1e-12 idx",i1,d["cry"][i1], "f*",1-r["om"]/r["cs"])
# identidade 2 x 20
d2=np.genfromtxt(f"{S}/S0_cg0_om0_cwdecl_tau0.05_d0.csv.gz",delimiter=",",names=True)
d20=np.genfromtxt(f"{S}/S0_cg0_om0_cwdecl_tau0.05_d0__20celulas.csv.gz",delimiter=",",names=True)
m20=json.load(open(f"{S}/S0_cg0_om0_cwdecl_tau0.05_d0__20celulas.json"))
n=min(len(d2),len(d20)); same=np.where(np.abs(d2["t"][:n]-d20["t"][:n])<1e-12)[0]
k=same[-1] if (np.diff(same)==1).all() else np.argmax(np.diff(same)!=1)
nn=0
for i in range(n):
    if abs(d2["t"][i]-d20["t"][i])>1e-12: break
    nn=i
dif=max(np.max(np.abs(d2[c][:nn+1]-d20[c][:nn+1])) for c in ("C","Y","A","Sa","S_l","phi"))
print("identidade: passos comuns",nn,"de",len(d2)-1,"dif",dif,"n_cuts20",m20["n_cuts"], "Y,A no passo",nn+1, d20["Y"][nn+1] if nn+1<len(d20) else None)
