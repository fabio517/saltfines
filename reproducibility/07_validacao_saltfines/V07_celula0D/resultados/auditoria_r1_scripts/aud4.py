import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria V07 r1: razoes entre codigos, G_99 x tau, deriva de sal por passo, ponte 60 C, D1
import json, collections, csv, numpy as np
B=(RP.CCS_STR + "/07_validacao_saltfines/")
r=json.load(open("aud_v07_runs.json")); p=json.load(open("aud3.json"))
A=json.load(open(B+"V01_ancoras/resultados/ancoras.json"));A=A.get("dados",A)["pitzer_150atm"]
G=p["B3"]["G99"]; faw=p["B3"]["faw"]; Nw0=p["B3"]["Nw0"]
for c in ("S1_cgS_omr","S1co2_cgS_om0"):
    ef=sorted(k for k in r if k.startswith(c+"_cwef_tau0.003")); aq=[k for k in r if k.startswith(c+"_cwaq_tau0.003")]; de=sorted(k for k in r if k.startswith(c+"_cwdecl_tau0.003"))
    rr=r[ef[-1]]; fac=(1-rr["om"]-rr["cg"])/(Nw0*A["V_w"]/A["v_bCO2"])
    ref=rr["G99"]/G; raq=r[aq[0]]["G99"]/G; rde=r[de[-1]]["G99"]/G
    print(c,"fac",fac,"r_ef",ref,"dev",ref/fac-1,"r_aq",raq,"pred",ref/faw,"dev",raq/(ref/faw)-1,"r_decl",rde,"1/r",1/rde,"r*51-1",rde*51-1)
g=collections.defaultdict(list)
for k,v in r.items(): g[k.split("_tau")[0]].append(v["G99"])
for k,v in sorted(g.items()): print("G99 x tau/dt",k,min(v),max(v),(max(v)-min(v))/min(v))
S=B+"V07_celula0D/resultados/series/"
for cid in ["S0_cgS_omr_cwdecl_tau0.2_d0","S1_cgS_omr_cwdecl_tau0.2_d2","S1_cgS_omr_cwdecl_tau0.003_d2"]:
    d=np.genfromtxt(S+cid+".csv.gz",delimiter=",",names=True)
    inv=d["phi"]*(d["Y"]+d["A"])+d["Sa"]; ds=np.diff(inv); idry=int(np.argmax(d["S_l"]<1e-9))
    print("deriva sal",cid,"rel final",inv[-1]/inv[0]-1,"liq. antes da secagem",ds[:idry].sum(),"depois",ds[idry:].sum(),"passos negativos",int((ds<-1e-15).sum()),"max passo",np.abs(ds).max(),"dt do passo max",d["dt"][np.argmax(np.abs(ds))+1])
f=B+"V07_celula0D/resultados/saida_phreeqc/B3_pacotes_CO2_BASE.xls"
L=[l.split() for l in open(f) if l.strip()]; h=L[0]; R=[dict(zip(h,map(float,l))) for l in L[1:] if len(l)==len(h)]
kg=np.array([x["CO2_acum_kg_kgw0"] for x in R]); fe=np.array([x["f_evap"] for x in R]); hal=np.array([x["halita_mol"] for x in R])
i=np.argmax(hal>0); kon=kg[i]-hal[i]*(kg[i+1]-kg[i])/(hal[i+1]-hal[i]); k99=np.interp(0.99,fe,kg)
print("ponte 60C kg99",k99,k99/390.666-1,"kg_on",kon,kon/255.831-1)
D1=list(csv.DictReader(open(B+"V07_celula0D/resultados/phreeqc_v07_D1_50C.csv")))
print("D1 erro halita max",max(abs(float(x["erro_halita_mol"])) for x in D1))
# excesso de gas com G_seco quantizado (sem interpolar o cruzamento), tau > 0.01, dt/tau <= 0.1
dv=[]
for k,v in r.items():
    if v["tau"]>0.01 and v["dt_over_tau"]<=0.1:
        dm=json.load(open(S+k+".json")); d=np.genfromtxt(S+k+".csv.gz",delimiter=",",names=True)
        i=int(np.argmax(d["S_l"]<1e-9)); pred=(1-v["cw"])*(d["phi"][i]/0.3)*d["Y"][i]/(v["cw"]*d["S_l"][0])
        dv.append((abs((v["G_seco"]-v["Geq"])-pred)/pred,k))
print("excesso quantizado: desvio max",max(dv),"n",len(dv))
