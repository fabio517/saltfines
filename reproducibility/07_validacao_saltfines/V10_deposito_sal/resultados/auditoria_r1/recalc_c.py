import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import numpy as np, json
from scipy.optimize import brentq
SF=(RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
def xcross(x,S,thr=0.3):
    i=np.argmax(S>=thr); return x[i-1]+(thr-S[i-1])*(x[i]-x[i-1])/(S[i]-S[i-1])
s95=brentq(lambda s:(4*np.exp(-s)-np.exp(-4*s))/3-0.05,0.1,10); print('s95',s95)
pl={}
for c in ('S0','S1'):
  for tau,div in ((0.2,5),(0.1,5),(0.05,5),(0.025,5),(0.05,10)):
    tag=f"c_{c}_tau{tau:g}_div{div}"
    d=np.load(f"{SF}/{tag}.npz"); x=d['x']; dx=x[1]-x[0]; t=d['t']
    xd=np.array([xcross(x,d['S_l'][k]) for k in range(len(t))])
    s=t>=3-1e-9; v=np.polyfit(t[s],xd[s],1)[0]
    S=d['S_l'][-1]; Sa=d['Sa'][-1]
    win=(x>=1)&(x<=xd[-1]-1); p=np.median(Sa[win]); pl[(c,tau,div)]=p
    # dry contiguous end
    iw=np.argmax(S>1e-9); xfim=x[iw-1]+dx/2
    lim=0.95*p
    # last position (from the inlet side) where Sa>=lim before dropping toward the front: scan back from iw-1
    x95=np.nan
    for i in range(iw-1,0,-1):
        if Sa[i-1]>=lim>Sa[i]:
            x95=x[i-1]+(Sa[i-1]-lim)/(Sa[i-1]-Sa[i])*dx; break
    w=xfim-x95; lcry=tau/0.3
    # alternative: x_dry (S_l=0.3 crossing) as front end
    w2=xd[-1]-x95
    print(f"{c} tau={tau} div={div} N={len(x)} v={v:.4f} plat={p:.6f} width={w:.4f} w/lcry={w/lcry:.3f} w/pred={w/(v*s95*tau):.3f} (front=x_dry: {w2/lcry:.3f}) xdry={xd[-1]:.3f}")
  print(c,'sens_tau',pl[(c,0.05,5)]/pl[(c,0.2,5)]-1, 'div10 vs 5', pl[(c,0.05,10)]/pl[(c,0.05,5)]-1)
  taus=[0.025,0.05,0.1,0.2]; y=[pl[(c,t_,5)] for t_ in taus]; b=np.polyfit(taus,y,1); print(c,'tau->0',b[1], b[1]/pl[(c,0.2,5)]-1)
# truncation
L6=dict(np.load(f"{SF}/trunc_L6.npz")); L12=dict(np.load(f"{SF}/trunc_L12.npz"))
print('trunc profile diff', max(np.abs(L6[k][-1]-L12[k][-1][:45]).max() for k in ('Y','A','Sa','C','S_l')))
print(json.load(open(f"{SF}/trunc_dif.json")))
