import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import numpy as np, glob, math
D=(RP.CCS_STR + "/07_validacao_saltfines/V03_damkohler/resultados/saida_phreeqc/")
CAEQ=0.036053
def load(f):
    lines=open(f).read().split("\n")
    hdr=lines[0].split()
    rows=[l.split() for l in lines[1:] if l.strip()]
    a=np.array([[float(x) for x in r] for r in rows])
    return hdr,a
res={}
for N in (50,100,200,400):
    worst=0; lf=[]
    for s in (1,2,3):
        h,a=load(D+f"c3_N{N:03d}_sim{s}.sel")
        sh=a[:,2]; last=a[sh==sh.max()]
        cell=last[:,3]; ca=last[:,6]
        dx=1.0/N; k=[5e-4,5e-3,5e-2][s-1]; Da=k*dx/1e-4
        an=CAEQ*(1-np.exp(-Da*cell))
        m=cell>=2
        e=np.abs(ca-an)[m]/CAEQ
        worst=max(worst,e.max())
        # fit L from ln d
        d=1-ca/CAEQ
        sel=(cell>=2)&(d>=1e-3)
        if sel.sum()>=2:
            p=np.polyfit(cell[sel]*dx,np.log(d[sel]),1); lf.append((Da,-1/p[0]/(1e-4/k)))
        print(N,s,Da,"maxerr",e.max(),"argmax cell",cell[m][np.argmax(e)], "cell1 d",d[0],"exp(-Da/2)",math.exp(-Da/2),"exp(-Da)",math.exp(-Da))
    res[N]=worst; print("N",N,"worst",worst,"Lfit/(v/k)",lf)
# battery xls
h,a=load(D+"C3_taxa_linear.xls")
ci=h.index("cell"); si=h.index("shift"); cai=h.index("Ca_mol/kgw"); dai=h.index("Da"); simi=h.index("sim")
w=0
for sim in np.unique(a[:,simi]):
    b=a[(a[:,simi]==sim)&(a[:,si]==60)]
    Da=b[0,dai]; an=CAEQ*(1-np.exp(-Da*b[:,ci])); m=b[:,ci]>=2
    e=np.abs(b[:,cai]-an)[m]/CAEQ; w=max(w,e.max()); print("bat",sim,Da,e.max())
print("battery worst",w)
# battery vs generated N50
h2,a2=load(D+"c3_N050_sim1.sel")
w2=0
for s,sim in zip((1,2,3),np.unique(a[:,simi])):
    h2,a2=load(D+f"c3_N050_sim{s}.sel"); g=a2[a2[:,2]==60]
    b=a[(a[:,simi]==sim)&(a[:,si]==60)]
    w2=max(w2,np.max(np.abs(b[:,cai]-g[:,6]))/CAEQ)
print("bat vs gen",w2)
