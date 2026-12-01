# -*- coding: utf-8 -*-
"""Auditoria r3 do V10: RH do sal com o estado a frente do INSTANTE em que a frente passou por cada posicao.
O patamar final em x foi depositado quando a frente seca passou por x; o T_a e o F_a relevantes sao os daquele
instante, nao os do instante final. Para cada amostra n (t_n >= 3): x_n = x_dry(t_n); Sa_final(x_n) e a media do
Sa final em [x_n - 0.25, x_n + 0.25] (dentro do patamar no perfil final); previsao = T_a(t_n) - F_a(t_n)/v_dry
(v_dry global, ajuste em t >= 3) com o estado em dk = 4 e dk = 8 da amostra n.
Uso: python3 rh_historia.py > rh_historia.txt"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, os
import numpy as np

SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")


def xcross(x, s, thr=0.30):
    i = np.nonzero((s[:-1] < thr) & (s[1:] >= thr))[0]
    if i.size == 0:
        return np.nan
    i = i[0]
    return x[i] + (thr - s[i]) / (s[i + 1] - s[i]) * (x[i + 1] - x[i])


def run(tag):
    z = np.load(os.path.join(SF, tag + ".npz"))
    x, t = z["x"], z["t"]
    n = len(t)
    xd = np.array([xcross(x, z["S_l"][k]) for k in range(n)])
    sel = (t >= 3 - 1e-9) & np.isfinite(xd)
    v = np.polyfit(t[sel], xd[sel], 1)[0]
    Saf = z["Sa"][-1]
    out = []
    for k in range(n):
        if t[k] < 3 - 1e-9 or not np.isfinite(xd[k]) or xd[k] > xd[-1] - 1.0:
            continue
        S = z["S_l"][k]
        idry = int(np.nonzero(S >= 0.30)[0][0])
        w = (x >= xd[k] - 0.25) & (x <= xd[k] + 0.25)
        dep = Saf[w].mean()
        row = {"t": t[k], "x": xd[k], "dep": dep}
        for dk in (4, 8):
            i = idry + dk
            Y, A, ph, Sa, ps = (z[f][k][i] for f in ("Y", "A", "phi", "Sa", "psi_l"))
            T = ph * (Y + A) + Sa
            F = ps * (Y + A)
            row[f"T{dk}"] = T
            row[f"lr{dk}"] = dep / (T - F / v)
            row[f"fr{dk}"] = (T - dep) / (F / v)
            row[f"phi{dk}"] = ph
        out.append(row)
    return v, out


for tag in ("a_S0_N2000", "a_S0_N4000", "f_S0_N4000", "a_S1_N4000", "f_S1_N4000", "a_S1g_N4000"):
    v, rows = run(tag)
    print(f"\n{tag}  v_dry={v:.5f}")
    print("   t     x_dry   Sa_dep     T_a(dk4)  phi4    LR4(t)  fr4(t)  LR8(t)  fr8(t)")
    for r in rows:
        print(f"  {r['t']:4.1f}  {r['x']:6.3f}  {r['dep']:.6f}  {r['T4']:.6f}  {r['phi4']:.4f}  {r['lr4']:.4f}  {r['fr4']:+.3f}  {r['lr8']:.4f}  {r['fr8']:+.3f}")
    a4 = np.array([r["lr4"] for r in rows]); f4 = np.array([r["fr4"] for r in rows])
    print(f"  media LR4 = {a4.mean():.4f}, media fr4 = {f4.mean():+.3f}; T_a(dk4) primeiro/ultimo = {rows[0]['T4']:.6f}/{rows[-1]['T4']:.6f}")
