import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# serie c (atraso cinetico), truncamento, sens_tau: recalculo independente
import numpy as np, json
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
from scipy.optimize import brentq
s95 = brentq(lambda s: (np.exp(-s) - 0.25*np.exp(-4*s))/0.75 - 0.05, 1, 10)
print("s95 =", s95)
def xc(x, s, thr=0.3):
    i = np.where((s[:-1] < thr) & (s[1:] >= thr))[0][0]; return x[i] + (thr - s[i]) * (x[i+1]-x[i])/(s[i+1]-s[i])
res = {}
for conj in ("S0", "S1"):
    for tau, div in ((0.2,5),(0.1,5),(0.05,5),(0.025,5),(0.05,10)):
        tag = f"c_{conj}_tau{tau:g}_div{div}"
        z = np.load(f"{SF}/{tag}.npz"); j = json.load(open(f"{SF}/{tag}.json"))
        x, t = z["x"], z["t"]; dx = x[1]-x[0]
        xd = np.array([xc(x, z["S_l"][n]) for n in range(len(t))]); sel = t >= 3-1e-9
        v = np.polyfit(t[sel], xd[sel], 1)[0]
        S, Sa = z["S_l"][-1], z["Sa"][-1]
        w = (x >= 1) & (x <= xd[-1]-1); plat = np.median(Sa[w])
        iw = np.nonzero(S > 1e-9)[0][0] - 1        # ultima celula seca contigua
        xfim = x[iw] + dx/2
        # varre para tras a partir de xfim ate Sa >= 0.95 plat
        lim = 0.95*plat; i = iw
        while Sa[i] < lim: i -= 1
        x95 = x[i] + (Sa[i]-lim)/(Sa[i]-Sa[i+1])*(x[i+1]-x[i])
        lc = tau/0.3
        wdt = xfim - x95
        res[tag] = dict(plat=plat, w=wdt, wl=wdt/lc, wp=wdt/(v*s95*tau), v=v, ncuts=j["n_cuts"])
        print(f"{tag:22s} N={len(x)} plat={plat:.6f} v={v:.4f} width={wdt:.4f} w/lcry={wdt/lc:.4f} w/pred={wdt/(v*s95*tau):.4f} cuts={j['n_cuts']}")
    taus = np.array([0.2,0.1,0.05,0.025]); P = np.array([res[f"c_{conj}_tau{tt:g}_div5"]["plat"] for tt in taus])
    print(conj, "sens_tau =", P[2]/P[0]-1, "tau->0 linear fit:", np.polyfit(taus, P, 1)[1], "dx-ref change at tau .05:",
          res[f"c_{conj}_tau0.05_div10"]["plat"]/P[2]-1, "lag l/10 vs l/5:", res[f"c_{conj}_tau0.05_div10"]["w"]/res[f"c_{conj}_tau0.05_div5"]["w"]-1)
    print(conj, "w/lcry range", min(r["wl"] for k,r in res.items() if conj in k), max(r["wl"] for k,r in res.items() if conj in k),
          "w/pred range", min(r["wp"] for k,r in res.items() if conj in k), max(r["wp"] for k,r in res.items() if conj in k))
# truncamento
a = np.load(f"{SF}/trunc_L6.npz"); b = np.load(f"{SF}/trunc_L12.npz"); n = a["x"].size
print("trunc max diff over final profiles:", max(np.abs(a[k][-1]-b[k][-1][:n]).max() for k in ("Y","A","Sa","C","S_l","phi")),
      "all samples:", max(np.abs(a[k]-b[k][:, :n]).max() for k in ("Y","A","Sa","C","S_l","phi")))
print(json.load(open(f"{SF}/trunc_dif.json")))
