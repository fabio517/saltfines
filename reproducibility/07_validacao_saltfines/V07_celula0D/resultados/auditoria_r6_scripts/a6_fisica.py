import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r6: series de L12 contra as armazenadas, rodadas com a mesma grade (t, dt): desvio max / max da coluna
import numpy as np, glob, os, gzip
R=(RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
def ld(f):
    with gzip.open(f,'rt') as fh: h=fh.readline().strip('# \n').split(',')
    return h, np.loadtxt(f,delimiter=',',skiprows=1)
n=0; mx={}
for f in sorted(glob.glob(R+'/solver_tight/L12/*.csv.gz')):
    g=R+'/series/'+os.path.basename(f)
    if not os.path.exists(g): continue
    h,A=ld(g); _,B=ld(f)
    if A.shape!=B.shape or np.abs(A[:,:2]-B[:,:2]).max()>0: continue
    n+=1
    for j in range(2,A.shape[1]):
        mx[h[j]]=max(mx.get(h[j],0), np.abs(A[:,j]-B[:,j]).max()/max(np.abs(A[:,j]).max(),1e-300))
print('mesma grade:', n); print({k:f"{v:.1e}" for k,v in mx.items()})
