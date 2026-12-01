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
    return 0.0
j,z=L("L_S2_N400"); p=j["params"]; x=z["x"]; dx=x[1]-x[0]
phi0,swr=p["porosidade"],p["s_wr"]; om,cg,cw=p["omega_0"],p["c_g"],p["c_w"]
k=len(z["t"])-1
xs=np.array([xdry(x,z["S_l"][i]) for i in range(len(z["t"]))])
xf=xs[k]; w=(x>=1)&(x<=xf-1)
print("pvi fim",z["pvi"][k],"xdry",xf,"json",j["amostras"][-1]["x_dry30"],"window cells",w.sum(),z["Sa"][k][w])
pl=np.median(z["Sa"][k][w]); print("plateau",pl)
teto=phi0*swr*om*(1-cg); print("teto",teto,"pl/teto-1",pl/teto-1,"vs PQ 0.01061648",pl/0.01061648287234983-1)
# v_dry per-step in the window
pt=z["p_t"]; px=np.where(np.isfinite(z["p_xd30"]),z["p_xd30"],0.0)
sel=(px>=1)&(px<=xf-1+1e-12); v=np.polyfit(pt[sel],px[sel],1)[0]; tl,th=pt[sel].min(),pt[sel].max()
print("v window",v,tl,th)
# also: time cells in window dried: time at which xdry passed 1 and xf-1
# ahead state dk4 at samples in [tl,th]; and alternative 'first S_l > swr+..' 
Ts=[];Fs=[];Sl=[];fs=[];rows=[]
for i in range(len(z["t"])):
    if tl-1e-9<=z["t"][i]<=th+1e-9:
        S=z["S_l"][i]; i0=int(np.argmax(S>=0.3)); 
        for dk in (4,):
            ia=i0+dk
            g=lambda n: float(z[n][i][ia])
            T=g("phi")*(g("Y")+g("A"))+g("Sa"); F=p["u_darcy"]*g("psi_l")*(g("Y")+g("A"))
            Ts.append(T);Fs.append(F);Sl.append(g("S_l"));fs.append(g("f"))
        # sensitivity: dk 2..8
        rr=[]
        for dk in (2,3,4,6,8):
            ia=i0+dk; g=lambda n: float(z[n][i][ia])
            T=g("phi")*(g("Y")+g("A"))+g("Sa"); F=p["u_darcy"]*g("psi_l")*(g("Y")+g("A"))
            rr.append(round(T-F/v,6))
        rows.append((round(z["pvi"][i],2),round(xs[i],3),rr))
T=np.mean(Ts);F=np.mean(Fs); Sp=T-F/v
print("n samples",len(Ts),"T",T,"F",F,"Sa_prev",Sp,"lr",pl/Sp,"F/(vT)",F/(v*T),"Sl",np.mean(Sl),np.mean(Sl)/swr-1,"1-f",1-np.mean(fs))
for r in rows: print(r)
# V09 range
om_r=om*(1-cg); Da=swr*(1-om_r-cg)+cw*(1-swr); Db=swr*(1-cg)+cw*(1-swr)
print("va",cw/(phi0*Da),"vb",cw/(phi0*Db),"Pi_sf",1/(phi0*v),"PiPQ",9750.833333333334*65.70791047876/(1088.263674475/swr))
