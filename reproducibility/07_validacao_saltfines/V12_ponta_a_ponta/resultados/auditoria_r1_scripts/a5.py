import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math
import numpy as np
D=(RP.CCS_STR + "/07_validacao_saltfines")
SF=D+"/V12_ponta_a_ponta/resultados/saltfines"
def J(tag): return json.load(open(f"{SF}/{tag}.json"))
def obs(tag,pvi):
    j=J(tag); a=[s for s in j["amostras"] if abs(s["pvi"]-pvi)<1e-9][0]; return j,a
cst={"so_cs":"omega_0","so_cg1":"c_g","so_cg2":"c_g","so_cw":"c_w","so_ce":"c_e"}
E={}
for N,pvi,pref in ((800,0.35,"B_{}"),(1000,0.30,"A_{}_N1000"),(2000,0.30,"A_{}_N2000")):
    j0,a0=obs(pref.format("S0"),pvi)
    for k,c in cst.items():
        jk,ak=obs(pref.format(k),pvi)
        dl=math.log(jk["params"][c]/j0["params"][c])
        for q in ("skin_k","skin_ap","k_glob"):
            E[(N,k,q)]=math.log(ak[q]/a0[q])/dl
        if k=="so_cs": E[(N,k,"skin_k_cs")]=math.log(ak["skin_k"]/a0["skin_k"])/math.log(jk["params"]["c_s"]/j0["params"]["c_s"])
for k in cst:
    e8,e1,e2=E[(800,k,"skin_k")],E[(1000,k,"skin_k")],E[(2000,k,"skin_k")]
    print(f"{k:7s} E800 {e8:.6f} E1000 {e1:.6f} E2000 {e2:.6f} rel {e2/e1-1:+.5%}  ap {E[(2000,k,'skin_ap')]/E[(1000,k,'skin_ap')]-1:+.3%} kg {E[(2000,k,'k_glob')]/E[(1000,k,'k_glob')]-1:+.3%}")
# interaction
_,s0=obs("B_S0",0.35);_,s2=obs("B_S2",0.35)
for q in ("skin_k","skin_ap","k_glob"):
    tot=math.log(s2[q]/s0[q]); parts=[math.log(obs(f"B_{k}",0.35)[1][q]/s0[q]) for k in ("so_cs","so_cg1","so_cw")]
    print(q,"tot",tot,"parts",parts,"inter",tot-sum(parts))
# band
for q in ("skin_k","k_glob","skin_ap"):
    v={c:obs(f"B_{c}",0.35)[1][q] for c in ("S0","S2","S2g","S2cwlo","S2cwhi","S1")}
    dcg=abs(math.log(v["S2g"]/v["S2"])); dcw=max(abs(math.log(v["S2cwlo"]/v["S2"])),abs(math.log(v["S2cwhi"]/v["S2"])))
    dd=math.log(v["S0"]/v["S2"])
    print(q,"band",min(v[c] for c in ("S2","S2g","S2cwlo","S2cwhi")),max(v[c] for c in ("S2","S2g","S2cwlo","S2cwhi")),"half",dcg+dcw,"S0/S2 ln",dd,"x",abs(dd)/(dcg+dcw), "S0/S2", v["S0"]/v["S2"])
# c_w values for band runs
for c in ("S2cwlo","S2cwhi","S2g"):
    p=J(f"B_{c}")["params"]; print(c,p["c_w"],p["c_g"])
