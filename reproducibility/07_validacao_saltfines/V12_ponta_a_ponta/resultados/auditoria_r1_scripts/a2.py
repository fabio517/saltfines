import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math
import numpy as np
D=(RP.CCS_STR + "/07_validacao_saltfines")
SF=D+"/V12_ponta_a_ponta/resultados/saltfines"
def L(tag): return json.load(open(f"{SF}/{tag}.json")), np.load(f"{SF}/{tag}.npz")
def xdry(x,S):
    for i in range(1,len(S)):
        if S[i-1]<0.3<=S[i]:
            return x[i-1]+(0.3-S[i-1])*(x[i]-x[i-1])/(S[i]-S[i-1])
    return 0.0 if S[0]>=0.3 or S.max()>=0.3 else x[-1]+(x[1]-x[0])/2
def anal(tag,pvi,regra="primeiro"):
    j,z=L(tag); x=z["x"]; dx=x[1]-x[0]; p=j["params"]
    k=int(np.argmin(np.abs(z["pvi"]-pvi))); assert abs(z["pvi"][k]-pvi)<1e-9
    xs=np.array([xdry(x,z["S_l"][i]) for i in range(len(z["t"]))])
    t=z["t"]; sel=(t>=3-1e-9)&(t<=t[k]+1e-9)
    v=np.polyfit(t[sel],xs[sel],1)[0]
    S=z["S_l"][k]; xd=xs[k]
    w=(x>=1)&(x<=xd-1); pl=np.median(z["Sa"][k][w])
    i0=int(np.argmax(S>=0.3))
    ia=i0+int(np.argmax(S[i0:]>0.6)) if regra=="primeiro" else i0+4
    g=lambda n,i: float(z[n][k][i])
    T=g("phi",ia)*(g("Y",ia)+g("A",ia))+g("Sa",ia); F=p["u_darcy"]*g("psi_l",ia)*(g("Y",ia)+g("A",ia))
    Sp=T-F/v
    return dict(xd=xd,v=v,pl=pl,Sp=Sp,lr=pl/Sp,intSa=float(z["Sa"][k].sum()*dx),ia=ia-i0,Sla=g("S_l",ia),nw=int(w.sum()),
                jx=[a for a in j["amostras"] if abs(a["pvi"]-pvi)<1e-9][0]["x_dry30"])
for pref,pvi in (("B_{}",0.35),("A_{}_N2000",0.30),("A_{}_N1000",0.30)):
    s0=anal(pref.format("S0"),pvi)
    print(pref,"S0",{k:(round(v,6) if isinstance(v,float) else v) for k,v in s0.items()})
    for c in ("S1","S1g","so_cs","so_cg1","so_cg2","so_ce","so_ceA"):
        try: sk=anal(pref.format(c),pvi)
        except FileNotFoundError: continue
        fp=s0["pl"]/sk["pl"]; fr=s0["Sp"]/sk["Sp"]; fi=s0["intSa"]/sk["intSa"]; fip=fr*s0["xd"]/sk["xd"]
        # alternativas: regra dk4
        s0b=anal(pref.format("S0"),pvi,"dk4"); skb=anal(pref.format(c),pvi,"dk4")
        frb=s0b["Sp"]/skb["Sp"]
        print(f"{pref:12s} {c:7s} plato {fp:.5f} RH {fr:.5f} dev {fp/fr-1:+.4%} | int {fi:.5f} prev {fip:.5f} dev {fi/fip-1:+.4%} | dk4 RH {frb:.5f} dev {fp/frb-1:+.4%} | int/fp {fi/fp-1:+.3%} lr {sk['lr']:.4f} xd {sk['xd']:.4f} jx {sk['jx']:.4f} nw {sk['nw']} Sla {sk['Sla']:.3f}")
