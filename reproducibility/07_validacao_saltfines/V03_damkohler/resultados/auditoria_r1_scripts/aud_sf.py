import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, glob, os, math
import numpy as np
SF=(RP.CCS_STR + "/07_validacao_saltfines/V03_damkohler/resultados/sf/")
def L(n): return json.load(open(SF+n+".json"))
U=1.0
def lfit(d,dx):
    # contiguous from cell 1 with d>=1e-3
    k=0
    while k<len(d) and d[k]>=1e-3: k+=1
    i=np.arange(1,k+1)
    if k<2: return np.nan,k
    p=np.polyfit(i,np.log(d[:k]),1)
    return -dx/p[0],k
out={}
ncut=[];
A={}
for f in sorted(glob.glob(SF+"a_Da*_N*_Cr*.json")):
    r=json.load(open(f)); j=r["job"]; P=r["params"]; pf={k:np.array(v) for k,v in r["perfis"].items()}
    ncut.append(r["n_cuts"]); assert abs(r["t_final"]-9.0)<1e-9
    N=j["N"]; dx=P["domain_length"]/N; eps=P["eps_diss"]; phi0=P["porosidade"]; v=U/phi0
    # check params
    assert P["c_inlet"]==0.1 and P["c_e"]==0.016 and P["alpha_diss"]==0 and P["sigma_ai"]==0 and P["gamma_diss"]==1e4 and P["phi_max_ratio"]==3.0
    M=pf["M"]; phi=pf["phi"]; C=pf["C"]; Aa=pf["A"]
    # recompute g_rock and c_eq myself
    phimax=3.0*phi0; g=np.clip((phimax-phi)/(phimax-phi0),0,1)
    q=1-Aa; z=C/q; chi=np.minimum(z,P["c_g"]); ceq=P["c_e"]*chi/P["c_g"]
    Dak=phi*g*dx/(U*eps); prod=np.cumprod(1/(1+Dak))
    d_loc=1-M/ceq; d_nom=1-M/0.010
    Danom=dx/(v*eps); lawnom=(1+Danom)**-np.arange(1,N+1)
    # exact recursion residual
    Mprev=np.concatenate([[0.0],M[:-1]])
    rec=np.max(np.abs((ceq-M)*(1+Dak)-(ceq-Mprev)))/0.01
    Lf,k=lfit(d_loc,dx)
    A[(j["Da50"],N,j["Cr"])]=dict(loc=np.max(np.abs(d_loc-prod)),nomceq=np.max(np.abs(d_nom-prod)),nomDa=np.max(np.abs(d_loc-lawnom)),
        Lf=Lf,ratio=Lf/(dx/np.log(1+Danom)),err=Lf/(v*eps)-1,d=d_nom,dloc=d_loc,rec=rec,grmin=g.min(),Dmax=pf["D"].max(),phidev=np.abs(phi-phi0).max(),
        Cdev=np.abs(C-0.1).max(),drift=np.max(np.abs(M-np.array(r["prev"]["M"])))/0.01, gr_file=np.max(np.abs(g-pf["r_g_rock"])),chi_file=np.max(np.abs(chi-pf["chi"])))
print("a runs",len(A),"ncuts max",max(ncut))
for key in ("loc","nomceq","nomDa","rec","drift","Dmax","phidev","Cdev","gr_file","chi_file"):
    kk=max(A,key=lambda x:A[x][key]); print("a",key,A[kk][key],kk)
print("a grmin",min(a["grmin"] for a in A.values()))
print("a max|ratio-1|",max(abs(a["ratio"]-1) for a in A.values()))
for da in (0.1,1.0,10.0):
    e=[A[(da,n,0.5)]["err"] for n in (50,100,200,400)]
    cf=[ (da*50/n)/math.log(1+da*50/n)-1 for n in (50,100,200,400)]
    ords=[math.log2(e[i]/e[i+1]) for i in range(3)]
    print("a Da",da,"err",e,"orders",ords,"cf",cf,"max|e/cf-1|",max(abs(e[i]/cf[i]-1) for i in range(4)))
    for cr in (0.25,1.0):
        e2=[A[(da,n,cr)]["err"] for n in (50,100,200,400)]; print("   Cr",cr,"err",e2, "max|e/cf-1|",max(abs(e2[i]/cf[i]-1) for i in range(4)))
dd=max(np.max(np.abs(A[(da,n,0.25)]["d"]-A[(da,n,1.0)]["d"])) for da in (0.1,1.0,10.0) for n in (50,100,200,400))
print("a Delta_dt",dd)
# eps15
for tag in ("g1e4","gdef"):
    r=L("a_eps15_"+tag); P=r["params"]; pf={k:np.array(v) for k,v in r["perfis"].items()}
    N=P["mesh_cells"]; dx=P["domain_length"]/N; eps=P["eps_diss"]; phi0=P["porosidade"]; v=U/phi0
    phimax=P["phi_max_ratio"]*phi0; phi=pf["phi"]; g=np.clip((phimax-phi)/(phimax-phi0),0,1)
    chi=np.minimum(pf["C"]/(1-pf["A"]),P["c_g"]); ceq=P["c_e"]*chi/P["c_g"]
    d=1-pf["M"]/ceq; Dak=phi*g*dx/(U*eps); prod=np.cumprod(1/(1+Dak))
    Lf,k=lfit(d,dx)
    ls={x["name"].split()[0]:x["length"] for x in r["length_scales"]}
    print(tag,"gamma",P["gamma_diss"],"ncuts",r["n_cuts"],"t",r["t_final"],"Lfit",Lf,"npts",k,"Lfit/veps",Lf/(v*eps),"law",np.max(np.abs(d-prod)),"ls diss",ls["dissolucao"],"ratio ls/Lf",ls["dissolucao"]/Lf,"phimax",phi.max(), "expected bias",(dx/(v*eps))/math.log(1+dx/(v*eps)))
json.dump({str(k):{kk:(float(vv) if np.ndim(vv)==0 else None) for kk,vv in v.items()} for k,v in A.items()},open("aud_a.json","w"),indent=0)
