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
def st(z,i,k):
    g=lambda n: float(z[n][i][k])
    return dict(phiC=g("phi")*g("C"),FC=g("f")*(1-g("w_g"))+(1-g("f"))*g("chi"),Sl=g("S_l"),f=g("f"))
def vC_at(z,p,i,v,ahead="dk4"):
    x=z["x"];dx=x[1]-x[0];S=z["S_l"][i];i0=int(np.argmax(S>=0.3))
    ia=i0+4 if ahead=="dk4" else i0+int(np.argmax(S[i0:]>0.6))
    ib=max(i0-1-math.ceil((5*v*(p["tau_salt"]+p["tau_strand"])+3*dx)/dx),1)
    a,b=st(z,i,ia),st(z,i,ib)
    return (b["FC"]-a["FC"])/(b["phiC"]-a["phiC"]), (b["phiC"]-a["phiC"])/0.3, b["FC"]-a["FC"]
pxd=lambda z: np.where(np.isfinite(z["p_xd30"]),z["p_xd30"],0.0)
j2,z2=L("L_S2_N400");p2=j2["params"]
xs2=np.array([xdry(z2["x"],z2["S_l"][i]) for i in range(len(z2["t"]))])
pt2,px2=z2["p_t"],pxd(z2); sel=px2>=1; v2=np.polyfit(pt2[sel],px2[sel],1)[0]; tlo=pt2[sel].min()
r2=[vC_at(z2,p2,i,v2) for i in range(len(z2["t"])) if z2["t"][i]>=tlo-1e-9 and xs2[i]>=1]
vC2=np.mean([a[0] for a in r2]); D2=np.mean([a[1] for a in r2]); dF2=np.mean([a[2] for a in r2])
print("S2 v",v2,"vC",vC2,"D",D2,"dF",dF2,"n",len(r2),"tlo",tlo)
for tag1 in ("L_S1_N400_pvi0.5","B_S1"):
    j1,z1=L(tag1);p1=j1["params"]
    xs1=np.array([xdry(z1["x"],z1["S_l"][i]) for i in range(len(z1["t"]))]); t1=z1["t"]
    s=(t1>=3-1e-9)&(t1<=10.5+1e-9); v1=np.polyfit(t1[s],xs1[s],1)[0]
    for ah in ("dk4","primeiro"):
        r1=[vC_at(z1,p1,i,v1,ah) for i in np.nonzero(s)[0]]
        vC1=np.mean([a[0] for a in r1]); D1=np.mean([a[1] for a in r1]); dF1=np.mean([a[2] for a in r1])
        meas=v2/v1; pred=vC2/vC1; lit=(p2["c_w"]/D2)/(p1["c_w"]/D1)
        print(tag1,ah,"v1",v1,"vC1",vC1,"D1",D1,"dF1",dF1,"meas",meas,"pred",pred,"dev",meas/pred-1,"lit",lit,meas/lit-1,"1/meas",1/meas)
    # equivalence
    px1=pxd(z1); pt1=z1["p_t"]
    for rr in (pred,lit, meas):
        jan=(px2<=3)&(rr*pt2<=pt1[-1])
        d=px2[jan]-np.interp(rr*pt2[jan],pt1,px1)
        print("  equiv r",rr,"max|d|",np.abs(d).max(),"at x",px2[jan][np.argmax(np.abs(d))],"n",jan.sum())
# PVI x_dry=1
for tag in ("B_S0","B_S1","L_S0_N400","L_S1_N400_pvi0.5","L_cw02_N400","L_cw005_N400","L_S2_N400"):
    j,z=L(tag); p=j["params"]; ps=p["u_darcy"]/(p["porosidade"]*p["domain_length"])
    px=pxd(z); pt=z["p_t"]; k=int(np.nonzero(px>=1)[0][0])
    tt=pt[k-1]+(1-px[k-1])*(pt[k]-pt[k-1])/(px[k]-px[k-1])
    print("pvi xdry1",tag,tt*ps)
# breakthrough
for tag in ("B_S0","B_S1","B_S1g","B_S2","B_so_cg1","B_so_cw","L_S0_N400"):
    j,z=L(tag); p=j["params"]; ps=p["u_darcy"]/(p["porosidade"]*p["domain_length"])
    tm=z["p_t"]-0.5*z["p_dt"]; k=np.nonzero(z["p_FCL"]>1e-6)[0][0]; k5=np.nonzero(z["p_FCL"]>0.5)[0]
    print("BT",tag,tm[k]*ps, tm[k5[0]]*ps if k5.size else None)
