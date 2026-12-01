import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditor V12 r1: recomputacao independente (nao usa compara.py)
import json, csv, math, glob, os
import numpy as np
D=(RP.CCS_STR + "/07_validacao_saltfines")
SF=D+"/V12_ponta_a_ponta/resultados/saltfines"
V3=RP.V3_DIR_STR
def L(tag):
    return json.load(open(f"{SF}/{tag}.json")), np.load(f"{SF}/{tag}.npz")
out={}
# 1 precondicao
j,z=L("B_S0")
h=list(csv.DictReader(open(V3+"/v3_historico.csv")))
mx={k:0.0 for k in ("skin_k","skin_ap","k_glob","J","water_err")}
n=0
for r in h:
    pv=float(r["pvi"])
    if pv==0: continue
    a=[s for s in j["amostras"] if abs(s["pvi"]-pv)<1e-9]
    assert len(a)==1,pv
    n+=1
    for k in mx: mx[k]=max(mx[k],abs(a[0][k]-float(r[k])))
print("precond n",n,mx)
# 2 serie malha
for N in (500,1000,2000):
    s=json.load(open(f"{D}/00_mapas/existentes/v3_confere_conv_study_N{N}.json"))
    j,_=L(f"A_S0_N{N}")
    m=0
    for r in s["serie"]:
        a=[q for q in j["amostras"] if abs(q["pvi"]-r["pvi"])<1e-9][0]
        m=max(m,abs(a["skin_k"]-r["skin_k"]),abs(a["k_glob"]-r["k_glob"]))
    print("serie",N,len(s["serie"]),m)
# 3 V10
V10=D+"/V10_deposito_sal/resultados/saltfines"
pairs=[("B_S0","b_S0_N800"),("B_S1","b_S1_N800"),("B_S1g","b_S1g_N800")]+[(f"A_{c}_N{N}",f"a_{c}_N{N}") for c in ("S0","S1","S1g") for N in (500,1000,2000)]
for a,b in pairs:
    _,za=L(a); zb=np.load(f"{V10}/{b}.npz")
    n=min(len(za["pvi"]),len(zb["pvi"]))
    d=max(float(np.abs(za[k][:n]-zb[k][:n]).max()) for k in ("Sa","S_l","Y","A","phi"))
    print("V10",a,b,n,len(za["pvi"]),len(zb["pvi"]),d, np.abs(za["pvi"][:n]-zb["pvi"][:n]).max())
# balancos e cortes
rows=[]
for f in sorted(glob.glob(SF+"/*.json")):
    j=json.load(open(f))
    se=max(abs(a["salt_err"]) for a in j["amostras"]); fe=max(abs(a["fines_err"]) for a in j["amostras"])
    z=np.load(f[:-5]+".npz")
    rows.append((j["tag"],se,fe,j["n_cuts"],int(z["p_cuts"][-1]) if len(z["p_cuts"]) else -1, j["n_steps"],len(z["p_t"])))
print("nruns",len(rows))
print("salt>1e-12",[(r[0],r[1]) for r in rows if r[1]>1e-12])
print("fines>1e-12",[(r[0],r[2]) for r in rows if r[2]>1e-12])
print("max salt",max(r[1] for r in rows),"max fines",max(r[2] for r in rows))
print("cuts",sum(r[3] for r in rows),[(r[0],r[3],r[4]) for r in rows if r[3]>0])
print("steps mismatch",[r for r in rows if r[5]!=r[6]])
