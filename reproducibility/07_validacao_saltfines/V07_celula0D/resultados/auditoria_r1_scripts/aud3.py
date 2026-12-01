import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import numpy as np, json, csv, glob
P=(RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados/saida_phreeqc/")
A=json.load(open((RP.CCS_STR + "/07_validacao_saltfines/V01_ancoras/resultados/ancoras.json")))
A=A.get("dados",A)["pitzer_150atm"]
def sel(f):
    L=[l.split() for l in open(P+f) if l.strip()]
    h=L[0]; rows=[]
    for l in L[1:]:
        rows.append({k:(float(v) if k!="state" else v) for k,v in zip(h,l)})
    return rows
B1=sel("v07_B1_evap_50C.sel")
def blk(s): return [r for r in B1 if r["sim"]==s and r["state"]=="react"]
res={}
for tag,sa,sc in (("sem",2,4),("com",3,5)):
    a=blk(sa); c=blk(sc)
    w0,v0=a[0]["w_kg"],a[0]["vol_L"]
    fW=np.array([1-r["w_kg"]/w0 for r in c]); fV=np.array([1-r["vol_L"]/v0 for r in c]); si=np.array([r["si_hal"] for r in c])
    i=np.where((si[:-1]<0)&(si[1:]>=0))[0][0]
    th=-si[i]/(si[i+1]-si[i]); fVon=fV[i]+th*(fV[i+1]-fV[i]); fWon=fW[i]+th*(fW[i+1]-fW[i])
    # alternativa: halita da rodada com fase
    hal=np.array([r["hal_mol"] for r in a]); fWa=np.array([1-r["w_kg"]/w0 for r in a]); fVa=np.array([1-r["vol_L"]/v0 for r in a])
    # m_sat a partir de pontos com halita: Na molal
    na=np.array([r["na_mol_kgw"] for r in a]); msat=na[hal>1e-9][-5:].mean()
    fW_an=1-2.5568/msat
    fV_an=np.interp(fW_an,fWa,fVa)
    # teto X = n0 V_hal/V0 ; inclinacao ramo -dX/d(V/V0) = c_s
    Vh=A["V_hal"] if "V_hal" in A else 26.9943648960739
    X=hal*Vh/(v0*1000); Vr=1-fVa
    sl=-np.polyfit(Vr[hal>1e-9][2:40],X[hal>1e-9][2:40],1)[0]
    res[tag]=dict(fV_SI=fVon,fW_SI=fWon,fV_an=fV_an,fW_an=fW_an,msat=msat,slope=sl,v0=v0)
    print(tag,res[tag])
cs_co2=A["c_s_cr_co2"]; om_co2=A["omega0_cr_co2"]; cs=A["c_s_cr"]; om=A["omega0_cr"]
print("f*sf S1co2",1-om_co2/cs_co2,"d=",1-om_co2/cs_co2-res["com"]["fV_SI"], " S1 sem",1-om/cs,"d=",1-om/cs-res["sem"]["fV_SI"])
print("S1 omega_r mixed", 1-0.06342086840571352/0.14866117705079387 - res["com"]["fV_SI"])
print("slope PQ com vs cs_co2", res["com"]["slope"]/cs_co2-1)
# B3
def b3(f, Vm, V0, y0):
    L=[l.split() for l in open(P+f) if l.strip()]
    h=L[0]; R=[dict(zip(h,map(float,l))) for l in L[1:]]
    W=np.array([r["W_kgw"] for r in R]); ev=np.array([r["H2O_evap_acum_mol"] for r in R]); n=np.array([r["CO2_acum_mol"] for r in R])
    hal=np.array([r["halita_mol"] for r in R])
    W0=W[-1]+ev[-1]*0.01801528
    W0b=W+ev*0.01801528
    fW=1-W/W0
    n99=np.interp(0.99,fW,n)
    i=np.argmax(hal>0)
    # n_on: interpolar halita->0 com a inclinacao entre i e i+1
    non=n[i]-hal[i]*(n[i+1]-n[i])/(hal[i+1]-hal[i])
    Nw0=W0/0.01801528
    nconst=0.99*Nw0*(1-y0)/y0
    return dict(W0=W0,W0spread=W0b.max()-W0b.min(),n99=n99,non=non,G99=n99*Vm/V0,Gon=non*Vm/V0,faw=n99/nconst,nconst=nconst,Nw0=Nw0,
                cwef=0.99*Nw0*A["V_w"]/(n99*Vm),fW_end=fW[-1],y1=R[0]["yH2O"], Gam99=n99*0.0440095/W0, Gamon=non*0.0440095/W0)
Vm=A["Vm_CO2_puro"]; V0=A["v_bCO2"]; y0=A["y_m0"]
r1=b3("v07_B3_pacotes_50C.sel",Vm,V0,y0); r2=b3("v07_B3_pacotes_50C_dnmeio.sel",Vm,V0,y0)
print("B3",r1); print("B3 dn/2",r2)
print("refino n99",abs(r1["n99"]/r2["n99"]-1),"non",abs(r1["non"]/r2["non"]-1))
json.dump(dict(B1=res,B3=r1,B3m=r2),open("aud3.json","w"),indent=1,default=float)
