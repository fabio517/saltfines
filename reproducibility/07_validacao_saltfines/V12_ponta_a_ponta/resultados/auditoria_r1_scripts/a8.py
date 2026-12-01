import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# skin_k a x_dry igual: familia so-c_w (S0, cw02, cw005; demais constantes de S0) contra S2 (S1 + c_w)
import numpy as np, json
SF=(RP.CCS_STR + '/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines')
D={}
for tag in ('L_S0_N400','L_cw02_N400','L_cw005_N400','L_S2_N400'):
    j=json.load(open(SF+'/'+tag+'.json')); xs=np.array([q['x_dry30'] if q['x_dry30']==q['x_dry30'] else 0 for q in j['amostras']]); sk=np.array([q['skin_k'] for q in j['amostras']])
    D[tag]=(xs,sk)
for al in (1.0,1.25,1.5,2.0,2.5,3.0,4.0,5.0,6.0):
    v=[]
    for tag in ('L_S0_N400','L_cw02_N400','L_cw005_N400','L_S2_N400'):
        xs,sk=D[tag]; k=np.nonzero(xs>=al)[0]
        if k.size==0 or k[0]==0: v.append(np.nan); continue
        k=k[0]; w=(al-xs[k-1])/(xs[k]-xs[k-1]); v.append(sk[k-1]+w*(sk[k]-sk[k-1]))
    f=v[:3]; print(al, np.round(v,2), 'spread familia c_w %.3f'%(max(f)/min(f)-1), 'com S2 %.3f'%(np.nanmax(v)/np.nanmin(v)-1))
