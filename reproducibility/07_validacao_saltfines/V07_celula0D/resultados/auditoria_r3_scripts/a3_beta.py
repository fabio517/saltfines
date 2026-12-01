import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, gzip, numpy as np, glob, os
S=(RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados/series")
def run(i):
    m=json.load(open(f"{S}/{i}.json")); c=m['caso']; p=m['params']
    with gzip.open(f"{S}/{i}.csv.gz","rt") as f:
        cab=f.readline().strip().split(','); A=np.loadtxt(f,delimiter=',')
    D={k:A[:,j] for j,k in enumerate(cab)}
    cw,cg,om=p['c_w'],p['c_g'],c['omega_r']
    q=np.maximum(1-D['A'],1e-3); z=np.clip(D['C']/q,0,1)   # z recalculado
    k=int(np.argmax(z>=1-cw-1e-15))
    th=(1-cw-z[k-1])/(z[k]-z[k-1]); G=D['t']/(0.3*0.5*0.558)
    Gi=G[k-1]+th*(G[k]-G[k-1])
    Geq=((1-cw)*(1-om)-cg)/cw; Gf=(1-cw-cg)/cw
    return (Gi-Geq)/(Gf-Geq), c['nivel_dt']
ids=[os.path.basename(x)[:-5] for x in glob.glob(S+'/*cwdecl*_d[012].json')]
out={}
for cb in sorted(set(i.split('_tau')[0] for i in ids)):
    bs=[]
    for tau in ('0.05','0.0125','0.003'):
        lv=sorted([i for i in ids if i.startswith(f"{cb}_tau{tau}_d")])[-1]
        bs.append(run(lv))
    sl=np.polyfit(np.log([0.05,0.0125,0.003]),np.log([b[0] for b in bs]),1)[0]
    out[cb]=sl; print(cb,[b[1] for b in bs],'%.5f'%sl)
