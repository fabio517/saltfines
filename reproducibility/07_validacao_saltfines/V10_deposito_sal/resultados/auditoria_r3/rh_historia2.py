# -*- coding: utf-8 -*-
"""Auditoria r3 do V10: variantes do teste de RH no instante de passagem da frente.
(i) v_dry local (diferenca central de x_dry nas amostras vizinhas) em vez do global;
(ii) Sa depositado lido na amostra n+2 (logo depois da passagem) em vez do perfil final: mede se Sa fica congelado;
(iii) T_a(dk=4) no instante final contra a media de T_a(dk=4) nos instantes de deposito da janela do patamar.
Uso: python3 rh_historia2.py > rh_historia2.txt"""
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

for tag in ("a_S0_N1000", "a_S0_N2000", "a_S0_N4000", "f_S0_N4000", "a_S1_N2000", "a_S1_N4000", "a_S1g_N4000"):
    z = np.load(os.path.join(SF, tag + ".npz")); x, t = z["x"], z["t"]; n = len(t)
    xd = np.array([xcross(x, z["S_l"][k]) for k in range(n)])
    lrs, frs, lr2, dsa = [], [], [], []
    Ts = []
    for k in range(1, n - 2):
        if t[k] < 3 - 1e-9 or xd[k] > xd[-1] - 1.0: continue
        vl = (xd[k + 1] - xd[k - 1]) / (t[k + 1] - t[k - 1])
        S = z["S_l"][k]; idry = int(np.nonzero(S >= 0.30)[0][0]); i = idry + 4
        Y, A, ph, Sa, ps = (z[f][k][i] for f in ("Y", "A", "phi", "Sa", "psi_l"))
        T = ph * (Y + A) + Sa; F = ps * (Y + A); Ts.append(T)
        w = (x >= xd[k] - 0.25) & (x <= xd[k] + 0.25)
        dep_f = z["Sa"][-1][w].mean(); dep_2 = z["Sa"][k + 2][w].mean()
        lrs.append(dep_f / (T - F / vl)); frs.append((T - dep_f) / (F / vl)); lr2.append(dep_2 / (T - F / vl))
        dsa.append(dep_f / dep_2 - 1)
    # T_a final em dk=4
    S = z["S_l"][-1]; idry = int(np.nonzero(S >= 0.30)[0][0]); i = idry + 4
    Tf = z["phi"][-1][i] * (z["Y"][-1][i] + z["A"][-1][i]) + z["Sa"][-1][i]
    print(f"{tag}: v local -> LR4(t) {min(lrs):.4f}..{max(lrs):.4f} (media {np.mean(lrs):.4f}), fr4(t) {min(frs):+.3f}..{max(frs):+.3f} (media {np.mean(frs):+.3f}); "
          f"deposito lido em n+2: LR4 media {np.mean(lr2):.4f}; Sa_final/Sa(n+2)-1 max {max(abs(np.array(dsa))):.1e}; "
          f"T_a(dk4) final/media(T_a nos depositos) - 1 = {Tf/np.mean(Ts)-1:+.4f}")
