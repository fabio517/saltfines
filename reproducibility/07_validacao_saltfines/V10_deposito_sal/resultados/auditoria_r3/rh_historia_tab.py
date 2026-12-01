# -*- coding: utf-8 -*-
"""Auditoria r3 do V10: tabela do teste de RH no instante de passagem da frente (v_dry local, diferenca central),
media sobre as amostras com 3 <= t e x_dry(t) <= x_dry(final) - 1 (a janela do patamar); dk = 2, 4, 8.
Deposito = media do Sa FINAL em [x_dry(t_n) - 0.25, x_dry(t_n) + 0.25]. Tambem: deriva de T_a(dk=4) entre o
primeiro instante de deposito e o instante final.
Uso: python3 rh_historia_tab.py > rh_historia_tab.txt"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os
import numpy as np
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")

def xcross(x, s, thr=0.30):
    i = np.nonzero((s[:-1] < thr) & (s[1:] >= thr))[0]
    if i.size == 0: return np.nan
    i = i[0]; return x[i] + (thr - s[i]) / (s[i + 1] - s[i]) * (x[i + 1] - x[i])

def TF(z, k, i):
    Y, A, ph, Sa, ps = (z[f][k][i] for f in ("Y", "A", "phi", "Sa", "psi_l"))
    return ph * (Y + A) + Sa, ps * (Y + A)

print("serie conj N   | LR(t) dk2  dk4  dk8 | fr(t) dk4  dk8 | n_amostras | T_a(dk4) final / T_a(dk4) em t=3 - 1")
for ser in ("a", "f"):
    for c in ("S0", "S1", "S1g"):
        for N in (500, 1000, 2000, 4000):
            tag = f"{ser}_{c}_N{N}"
            z = np.load(os.path.join(SF, tag + ".npz")); x, t = z["x"], z["t"]; n = len(t)
            xd = np.array([xcross(x, z["S_l"][k]) for k in range(n)])
            acc = {2: [], 4: [], 8: []}; fr = {4: [], 8: []}; T3 = None
            for k in range(1, n - 1):
                if t[k] < 3 - 1e-9 or xd[k] > xd[-1] - 1.0: continue
                vl = (xd[k + 1] - xd[k - 1]) / (t[k + 1] - t[k - 1])
                idry = int(np.nonzero(z["S_l"][k] >= 0.30)[0][0])
                w = (x >= xd[k] - 0.25) & (x <= xd[k] + 0.25); dep = z["Sa"][-1][w].mean()
                for dk in (2, 4, 8):
                    T, F = TF(z, k, idry + dk)
                    acc[dk].append(dep / (T - F / vl))
                    if dk in fr: fr[dk].append((T - dep) / (F / vl))
                    if dk == 4 and T3 is None: T3 = T
            idry = int(np.nonzero(z["S_l"][-1] >= 0.30)[0][0]); Tf, _ = TF(z, n - 1, idry + 4)
            print(f"{ser:2s} {c:3s} {N:5d} | {np.mean(acc[2]):.4f} {np.mean(acc[4]):.4f} {np.mean(acc[8]):.4f} | "
                  f"{np.mean(fr[4]):+.3f} {np.mean(fr[8]):+.3f} | {len(acc[4]):2d} | {Tf/T3-1:+.4f}")
