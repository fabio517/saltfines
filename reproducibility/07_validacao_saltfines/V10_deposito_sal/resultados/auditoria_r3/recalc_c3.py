# -*- coding: utf-8 -*-
"""Auditoria r3 do V10: serie c (atraso cinetico), sens_tau, salt_err de todas as rodadas, Sa(0) da serie e.
Definicao propria da largura: x_fim = face direita da ultima celula da sequencia contigua de celulas com S_l <= 1e-9
a partir da entrada; x_95 = ultimo cruzamento descendente de 0.95*patamar antes de x_fim (interp. linear).
Uso: python3 recalc_c3.py > recalc_c3.txt"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os, json, glob
import numpy as np
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")

def xcross(x, s, thr=0.30):
    i = np.nonzero((s[:-1] < thr) & (s[1:] >= thr))[0]
    if i.size == 0: return np.nan
    i = i[0]; return x[i] + (thr - s[i]) / (s[i + 1] - s[i]) * (x[i + 1] - x[i])

# t95 da cinetica em serie: Sa/I0 = 1 - [tau e^{-t/tau} - ts e^{-t/ts}]/(tau - ts), ts = tau/4
g = lambda s: 1 - (np.exp(-s) - 0.25 * np.exp(-4 * s)) / 0.75 - 0.95
lo, hi = 1.0, 6.0
for _ in range(100):
    mid = 0.5 * (lo + hi); lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
s95 = 0.5 * (lo + hi); print("t95/tau =", round(s95, 5))
pl = {}
for c in ("S0", "S1"):
    for tau, div in ((0.2, 5), (0.1, 5), (0.05, 5), (0.025, 5), (0.05, 10), (0.05, 20)):
        tag = f"c_{c}_tau{tau:g}_div{div}"
        z = np.load(os.path.join(SF, tag + ".npz")); j = json.load(open(os.path.join(SF, tag + ".json")))
        x, t = z["x"], z["t"]; dx = x[1] - x[0]; n = len(t)
        xd = np.array([xcross(x, z["S_l"][k]) for k in range(n)])
        sel = (t >= 3 - 1e-9) & np.isfinite(xd); v = np.polyfit(t[sel], xd[sel], 1)[0]
        S, Sa = z["S_l"][-1], z["Sa"][-1]
        w = (x >= 1) & (x <= xd[-1] - 1); p = np.median(Sa[w]); pl[(c, tau, div)] = p
        wet = np.nonzero(S > 1e-9)[0]; ifim = wet[0] - 1; xfim = x[ifim] + dx / 2
        lim = 0.95 * p; x95 = np.nan
        for i in range(ifim, 0, -1):
            if Sa[i - 1] >= lim > Sa[i]:
                x95 = x[i - 1] + (Sa[i - 1] - lim) / (Sa[i - 1] - Sa[i]) * dx; break
        W = xfim - x95; lcry = tau / 0.3
        print(f"{tag:22s} N={len(x)} cuts={j['n_cuts']} v={v:.4f} plat={p:.7f} largura={W:.4f} W/lcry={W/lcry:.3f} W/(v t95)={W/(v*s95*tau):.3f} celulas={W/dx:.1f}")
for c in ("S0", "S1"):
    s = pl[(c, 0.05, 5)] / pl[(c, 0.2, 5)] - 1
    d10 = pl[(c, 0.05, 10)] / pl[(c, 0.05, 5)] - 1; d20 = pl[(c, 0.05, 20)] / pl[(c, 0.05, 10)] - 1
    taus = np.array([0.2, 0.1, 0.05, 0.025]); ps = np.array([pl[(c, q, 5)] for q in taus])
    a, b = np.polyfit(taus, ps, 1)
    print(f"{c}: sens_tau = {100*s:+.3f}%  dx l/10 vs l/5 {100*d10:+.3f}%  l/20 vs l/10 {100*d20:+.3f}%  tau->0 linear {b:.7f}")

print("\n# salt_err maximo por rodada (amostras), top 8")
L = []
for f in glob.glob(os.path.join(SF, "*.json")):
    d = json.load(open(f))
    if "amostras" not in d: continue
    L.append((max(abs(a["salt_err"]) for a in d["amostras"]), os.path.basename(f)[:-5], d["params"]["domain_length"], d["params"]["mesh_cells"]))
L.sort(reverse=True)
for r in L[:8]: print("  %.3e %s L=%g N=%d" % r)
mat = [r for r in L if not r[1].startswith("g")]
print("  max sem g:", mat[0])
print("  max L=100, N>=400, sem g:", [r for r in mat if r[2] == 100 and r[3] >= 400][0])
tr = [r for r in mat if r[2] < 100]
print("  max truncadas:", tr[0], " normalizado por 100/6:", tr[0][0] * 6 / 100)
print("  L=100 series a,b,d com 800-2000:", max(r[0] for r in mat if r[2] == 100 and 800 <= r[3] <= 2000 and r[1][0] in "abd"))

print("\n# serie e: Sa(0)/(phi0 omega0) maximo")
for c, om in (("S0", 0.13), ("S1", 0.06513405589264168)):
    d = json.load(open(os.path.join(SF, f"e_{c}.json")))
    m = max(max(l["Sa0_final"], l["I_final"]) for l in d["linhas"]) / (0.3 * om)
    ms = max(l["Sa0_final"] for l in d["linhas"]) / (0.3 * om)
    print(c, "max Sa0 %.4f, max inventario %.4f, cortes %d" % (ms, m, sum(l["n_cuts"] for l in d["linhas"])))
