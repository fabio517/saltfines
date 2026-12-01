import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# law_ratio em funcao da celula escolhida a frente (dk = k - i_dry), controle f e rodada completa
import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
def xc(x, s, thr=0.3):
    i = np.where((s[:-1] < thr) & (s[1:] >= thr))[0][0]; return x[i] + (thr - s[i]) * (x[i+1]-x[i])/(s[i+1]-s[i])
for ser in ("f", "a"):
  for conj in ("S0", "S1"):
    for N in (500, 1000, 2000):
        z = np.load(f"{SF}/{ser}_{conj}_N{N}.npz"); x, t = z["x"], z["t"]
        xd = np.array([xc(x, z["S_l"][n]) for n in range(len(t))]); sel = t >= 3 - 1e-9
        v = np.polyfit(t[sel], xd[sel], 1)[0]
        S = z["S_l"][-1]; idry = np.nonzero(S >= 0.3)[0][0]
        w = (x >= 1) & (x <= xd[-1] - 1); plat = np.median(z["Sa"][-1][w])
        row = []
        for dk in range(0, 13):
            k = idry + dk
            Y, A, Sa, ph, ps = (z[f][-1][k] for f in ("Y", "A", "Sa", "phi", "psi_l"))
            row.append(plat / (ph*(Y+A)+Sa - ps*(Y+A)/v))
        print(f"{ser}_{conj}_N{N}: S_l[idry..+12]=", " ".join(f"{s:.3f}" for s in S[idry:idry+13]))
        print("      LR(dk=0..12)=", " ".join(f"{r:.4f}" for r in row))
