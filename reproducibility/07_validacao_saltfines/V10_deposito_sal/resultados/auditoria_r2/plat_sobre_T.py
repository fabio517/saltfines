import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# patamar / T_a (inventario do estado a frente) e fracao de fluxo, para separar a verificacao do termo F_a/v_dry
import numpy as np
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
def xc(x, s, thr=0.3):
    i = np.where((s[:-1] < thr) & (s[1:] >= thr))[0][0]; return x[i] + (thr - s[i]) * (x[i+1]-x[i])/(s[i+1]-s[i])
for var in ("a", "f"):
    for c in ("S0", "S1", "S1g"):
        for N in (1000, 2000, 4000):
            f = f"aud_{var}_{c}_N{N}.npz" if N == 4000 else f"{SF}/{var}_{c}_N{N}.npz"
            try: z = np.load(f)
            except FileNotFoundError: continue
            x, t = z["x"], z["t"]
            xd = np.array([xc(x, z["S_l"][n]) for n in range(len(t))]); sel = t >= 3 - 1e-9
            v = np.polyfit(t[sel], xd[sel], 1)[0]
            S = z["S_l"][-1]; idry = np.nonzero(S >= 0.3)[0][0]
            w = (x >= 1) & (x <= xd[-1] - 1); plat = np.median(z["Sa"][-1][w])
            row = []
            for dk in ("first", 4, 8):
                k = idry + np.nonzero(S[idry:] > 0.6)[0][0] if dk == "first" else idry + dk
                Y, A, Sa, ph, ps = (z[q][-1][k] for q in ("Y", "A", "Sa", "phi", "psi_l"))
                T = ph*(Y+A)+Sa; F = ps*(Y+A)/v
                # fracao do termo de fluxo efetivamente "explicada": (T - plat)/(F/v)
                row.append(f"dk={dk}: plat/T={plat/T:.4f} F/(vT)={F/T:.4f} (T-plat)/(F/v)={(T-plat)/F:+.3f}")
            print(f"{var}_{c}_N{N}: " + " | ".join(row))
