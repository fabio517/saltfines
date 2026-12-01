# -*- coding: utf-8 -*-
"""V04 - reimplementacao independente (numpy puro, sem Firedrake) do esquema DG0 upwind + Euler implicito
da filtracao de finos em salmoura monofasica, com os mesmos fechamentos escalares do saltfines.

Nao importa o pacote saltfines. Equacoes por celula (u constante, A = Sa = 0, C = 0, sem fonte de finos):

    (phi_n P_n - phi_o P_o)/dt + u (G_n - G_up)/dx + g_n lam_n lambda u G_n = 0
    (Sf_n - Sf_o)/dt                              = g_n lam_n lambda u G_n

    G = psi P,  psi = 1/(1 - P)   (S_l = q = 1 - A - P em salmoura monofasica; chi_gas_fines = 0)
    phi = max(phi0 - Sf, phi_min),  g = clip((phi - phi_min)/(phi0 - phi_min), 0, 1)
    lam = 1 + b_lambda Sf/phi0

`ideal=True` troca os fechamentos por psi = 1, phi = phi0, g = 1: o esquema DG0 puro de F3_comparar_DG0.py
(a lei P_i = P_{i-1}/(1 + lambda dx lam_i) em regime permanente).

Cada celula resolve um sistema 2 x 2 (P_n, Sf_n) por Newton com Jacobiana analitica; a cadeia upwind e
percorrida de montante para jusante dentro do passo (triangular), sem iteracao global.
"""
import math

import numpy as np

PHI0, PHIMIN_RATIO, U, LAM = 0.30, 0.20, 1.0, 0.04
LCOMP = 100.0
PVI = U / (PHI0 * LCOMP)        # 1/30


def roda(N, Cr, b_lambda, G0, pv_list, ideal=False, guarda_serie=False):
    """Marcha ate max(pv_list) e devolve perfis (P, Sf, G) nos PV pedidos e, opcionalmente, a serie de G."""
    dx = LCOMP / N
    dt = Cr * PHI0 * dx / U
    phimin = PHIMIN_RATIO * PHI0
    t_end = max(pv_list) / PVI
    n_steps = int(round(t_end / dt))
    alvo = {int(round(pv / PVI / dt)): pv for pv in pv_list}
    P = [0.0] * N
    S = [0.0] * N
    out = {}
    serie = [] if guarda_serie else None
    bl = b_lambda / PHI0
    for n in range(1, n_steps + 1):
        up = G0
        Po, So = P, S
        P = [0.0] * N
        S = [0.0] * N
        for i in range(N):
            po, so = Po[i], So[i]
            # chute: valor antigo
            p, s = po, so
            for it in range(60):
                if ideal:
                    phi, g, dphi, dg = PHI0, 1.0, 0.0, 0.0
                    psi_p = 1.0
                    G = p
                    Gp = 1.0
                else:
                    phi = PHI0 - s
                    g = (phi - phimin) / (PHI0 - phimin)
                    dphi, dg = -1.0, -1.0 / (PHI0 - phimin)
                    G = p / (1.0 - p)
                    Gp = 1.0 / (1.0 - p) ** 2
                lam = 1.0 + bl * s
                A = g * lam
                dA = dg * lam + g * bl
                F1 = (phi * p - (PHI0 if ideal else PHI0 - so) * po) / dt + U * (G - up) / dx + A * LAM * U * G
                F2 = s - so - dt * A * LAM * U * G
                J11 = phi / dt + (U / dx + A * LAM * U) * Gp
                J12 = (p * dphi) / dt + dA * LAM * U * G
                J21 = -dt * A * LAM * U * Gp
                J22 = 1.0 - dt * dA * LAM * U * G
                det = J11 * J22 - J12 * J21
                dp = (F1 * J22 - F2 * J12) / det
                ds = (J11 * F2 - J21 * F1) / det
                p -= dp
                s -= ds
                if abs(dp) <= 1e-16 * max(abs(p), G0) and abs(ds) <= 1e-16 * max(abs(s), 1e-30) + 1e-30:
                    break
            P[i], S[i] = p, s
            up = p if ideal else p / (1.0 - p)
        if guarda_serie:
            serie.append([x if ideal else x / (1.0 - x) for x in P])
        if n in alvo:
            Pa, Sa_ = np.array(P), np.array(S)
            Ga = Pa if ideal else Pa / (1.0 - Pa)
            out[alvo[n]] = {"P": Pa, "Sf": Sa_, "G": Ga}
    res = {"N": N, "Cr": Cr, "dx": dx, "dt": dt, "n_steps": n_steps, "perfis": out}
    if guarda_serie:
        res["serie_G"] = np.array(serie)
    return res


def atraso_primeiro_momento(serie_G, dt):
    """tau_i = soma_n dt (1 - G_i^n/G_i^final): atraso medio de chegada da celula i (passo de tempo dt)."""
    Gf = serie_G[-1]
    return dt * np.sum(1.0 - serie_G / Gf, axis=0)
