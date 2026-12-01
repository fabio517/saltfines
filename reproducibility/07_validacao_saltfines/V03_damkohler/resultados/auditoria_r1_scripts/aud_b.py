import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, glob, math
import numpy as np
SF=(RP.CCS_STR + "/07_validacao_saltfines/V03_damkohler/resultados/sf/")
U=1.0
def lfit(d,dx):
    k=0
    while k<len(d) and d[k]>=1e-3: k+=1
    if k<2: return np.nan,k
    p=np.polyfit(np.arange(1,k+1),np.log(d[:k]),1); return -dx/p[0],k
B={}; nc=[]
for f in sorted(glob.glob(SF+"b_*.json")):
    r=json.load(open(f)); j=r["job"]; P=r["params"]; pf={k:np.array(v) for k,v in r["perfis"].items()}
    nc.append(r["n_cuts"]); assert abs(r["t_final"]-9)<1e-9
    assert P["c_inlet"]==0 and P["lambda_salt"]==0 and P["sigma_ai"]==0 and P["alpha_diss"]==0 and P["c_e"]==0, P
    N=P["mesh_cells"]; dx=P["domain_length"]/N; tau=P["tau_salt"]; cs=P["c_s"]; phi0=P["porosidade"]; v=U/phi0
    Y=pf["Y"]; A=pf["A"]; Sl=pf["S_l"]; phi=pf["phi"]
    yin=1.02*cs
    # my own S_l: q=1-A-P, C=0 -> S_l=q
    Sl2=1-A
    om=Y/Sl2; d=(om-cs)/(yin-cs)
    Dak=phi*Sl2*dx/(U*tau); prod=np.cumprod(1/(1+Dak))
    # recursion check directly
    omprev=np.concatenate([[yin],om[:-1]])
    rec=np.max(np.abs((om-cs)*(1+Dak)-(omprev-cs)))/(yin-cs)
    Danom=(1-cs)*dx/(v*tau); lawnom=(1+Danom)**-np.arange(1,N+1)
    Lf,k=lfit(d,dx)
    Slm=np.mean(Sl2[:k]) if k>0 else np.nan
    ratio_real=Lf/(dx/np.mean(np.log(1+Dak[:k])))
    ratio_nom=Lf/(dx/math.log(1+Danom))
    # matrix literal deficit
    T=yin; Yeq=cs*(1-T)/(1-cs); dlit=(Y-Yeq)/(yin-Yeq)
    inv=(Y+A)/Sl2
    ls={x["name"].split()[0]:x["length"] for x in r["length_scales"]}
    B[j["id"]]=dict(j=j,loc=np.max(np.abs(d-prod)),rec=rec,nom=np.max(np.abs(d-lawnom)),Lf=Lf,k=k,rr=ratio_real,rn=ratio_nom,
        Lmat=v*tau/(1-cs),Lder=v*tau/Slm,Amax=A.max(),drift=np.max(np.abs(Y-np.array(r["prev"]["Y"]))),
        bal=r["balancos"],Slfile=np.max(np.abs(Sl-Sl2)),dlit_end=dlit[-1],inv=np.max(np.abs(inv-yin)),ls=ls,phidev=np.abs(phi-phi0).max(),
        Dareal1=Dak[0],cs=cs,tau=tau,v=v,dx=dx,d=d,Slmin=Sl2.min())
print("b runs",len(B),"ncuts",max(nc))
grid={k:b for k,b in B.items() if k.startswith("b_Da")}
print("grid",len(grid))
for key in ("loc","rec","nom","Amax","drift","Slfile","inv","phidev"):
    kk=max(grid,key=lambda x:grid[x][key]); print(key,grid[kk][key],kk)
print("max|rr-1|",max(abs(b["rr"]-1) for b in grid.values()),"max|rn-1|",max(abs(b["rn"]-1) for b in grid.values()))
print("salt bal keys",list(grid["b_Da1_N50_Cr0.5"]["bal"].keys()))
print("max salt_err_in",max(abs(b["bal"]["salt_err_in"]) for b in B.values()))
print("dlit end (plateau)",{k:round(b["dlit_end"],4) for k,b in grid.items() if "N50_Cr0.5" in k})
for da in ("0.1","1","10"):
    es=[];esm=[];cfs=[]
    for n in (50,100,200,400):
        b=grid[f"b_Da{da}_N{n}_Cr0.5"]; es.append(b["Lf"]/b["Lder"]-1); esm.append(b["Lf"]/b["Lmat"]-1)
        Dr=b["Dareal1"]; cfs.append(Dr/math.log(1+Dr)-1)
    print("Da",da,"err_der",es,"cf",cfs,"err_mat",esm,"orders",[math.log2(es[i]/es[i+1]) for i in range(3)])
dd=max(np.max(np.abs(grid[f"b_Da{da}_N{n}_Cr0.25"]["d"]-grid[f"b_Da{da}_N{n}_Cr1"]["d"])) for da in ("0.1","1","10") for n in (50,100,200,400))
print("b Delta_dt",dd)
for s in ("S0","S1"):
    b=B[f"b_pad_{s}_N400_Cr0.5"]; Dr=b["Dareal1"]; bias=Dr/math.log(1+Dr)
    print(s,"cs",b["cs"],"tau",b["tau"],"Lf",b["Lf"],"k",b["k"],"Lder",b["Lder"],"Lf/(Lder*bias)-1",b["Lf"]/(b["Lder"]*bias)-1,"ls",b["ls"]["cristalizacao"],
      "ls/(Lf/bias)-1",b["ls"]["cristalizacao"]/(b["Lf"]/bias)-1,"Lf/(Lmat*bias)-1",b["Lf"]/(b["Lmat"]*bias)-1,"Lf/Lmat",b["Lf"]/b["Lmat"],"law",b["loc"],"Da",Dr,"bias",bias)
# closed reactor
r=json.load(open(SF+"fechado.json")); t=np.array(r["t"]); Y=np.array(r["Y"]); A=np.array(r["A"]); cs=r["c_s"]; tau=r["tau"]; dt=r["dt"]
T=Y[0]+A[0]; Yeq=cs*(1-T)/(1-cs)
print("fechado ncuts",r["n_cuts"],"T cons",np.max(np.abs(Y+A-T)))
rat=(Y[1:]-Yeq)/(Y[:-1]-Yeq); ex=1/(1+(1-cs)*dt/tau)
m=np.abs(Y[:-1]-Yeq)>1e-9
print("max|ratio-ex|",np.max(np.abs(rat[m]-ex)),"n used",m.sum())
mm=(Y-Yeq)>1e-8
p=np.polyfit(t[mm],np.log(Y[mm]-Yeq),1); print("fitted rate",-p[0],"(1-cs)/tau",(1-cs)/tau,"ratio",-p[0]/((1-cs)/tau),"Euler-implied",math.log(1+(1-cs)*dt/tau)/dt)
