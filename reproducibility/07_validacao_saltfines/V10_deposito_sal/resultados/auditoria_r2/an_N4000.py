import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# analise das rodadas de 4000 celulas da auditoria, mesmas definicoes de recalc_r2.py
import numpy as np
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
def xc(x, s, thr=0.3):
    i = np.where((s[:-1] < thr) & (s[1:] >= thr))[0][0]; return x[i] + (thr - s[i]) * (x[i+1]-x[i])/(s[i+1]-s[i])
def lr(z, dks=range(0, 9)):
    x, t = z["x"], z["t"]
    xd = np.array([xc(x, z["S_l"][n]) for n in range(len(t))]); sel = t >= 3 - 1e-9
    v = np.polyfit(t[sel], xd[sel], 1)[0]
    S = z["S_l"][-1]; idry = np.nonzero(S >= 0.3)[0][0]
    w = (x >= 1) & (x <= xd[-1] - 1); plat = np.median(z["Sa"][-1][w])
    k1 = idry + np.nonzero(S[idry:] > 0.6)[0][0]
    out = {}
    for dk in list(dks) + ["first"]:
        k = k1 if dk == "first" else idry + dk
        Y, A, Sa, ph, ps = (z[f][-1][k] for f in ("Y", "A", "Sa", "phi", "psi_l"))
        T = ph*(Y+A)+Sa; F = ps*(Y+A)
        out[dk] = (plat/(T - F/v), F/v/T)
    return plat, v, out, k1 - idry
for var in ("a", "f"):
    for N in (500, 1000, 2000, 4000):
        f = f"aud_{var}_S0_N{N}.npz" if N == 4000 else f"{SF}/{var}_S0_N{N}.npz"
        try: z = np.load(f)
        except FileNotFoundError: continue
        plat, v, out, dk1 = lr(z)
        extra = f" n_cuts={int(z['n_cuts'])} salt_err_max={np.abs(z['salt_err']).max():.2e}" if N == 4000 else ""
        print(f"{var}_S0_N{N}: plat={plat:.6f} v={v:.5f} LR_first(dk={dk1})={out['first'][0]:.4f} flux_frac={out['first'][1]:.4f} "
              + " ".join(f"dk{d}={out[d][0]:.4f}" for d in range(0, 9)) + extra)
