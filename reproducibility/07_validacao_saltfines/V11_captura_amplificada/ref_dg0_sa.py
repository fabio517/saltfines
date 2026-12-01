# -*- coding: utf-8 -*-
"""V11 - reimplementacao independente (numpy/python puro, sem Firedrake e sem importar o pacote saltfines) do
esquema DG0 upwind + Euler implicito da captura de finos em salmoura monofasica com perfil de Sa congelado.

Uso:
    cd .../V11_captura_amplificada
    python3 ref_dg0_sa.py            # roda a lista padrao (2 processos)
    python3 ref_dg0_sa.py --so "v3|0.5|5|160|1e-05"

Equacoes por celula (u = 1, A = 0, C = 0; mesmos fechamentos escalares do saltfines, lidos de state.py,
kinetics.py e equations.py; o mapeamento NAO e verificado contra o pacote por este arquivo, e sim por compara.py):

    (phi_n P_n - phi_o P_o)/dt + u (G_n - G_up)/dx + k_n u G_n = 0
    (Sf_n - Sf_o)/dt                              = k_n u G_n

    G = psi P, psi = 1/(1 - P)                      (S_l = q = 1 - A - P em salmoura monofasica; chi_gas_fines = 0)
    phi = max(phi0 - Sa - Sf, phi_min), g = clip((phi - phi_min)/(phi0 - phi_min), 0, 1)
    lam_amp = 1 + b (Sa + Sf)/phi0,  k = g lambda lam_amp
    Sa_n = Sa_o/(1 + dt/tau_salt)                   (dis_ret = Sa/tau com tau_salt = 1e9: deriva de 7,2e-9)

Cada celula resolve um sistema 2 x 2 (P_n, Sf_n) por Newton com Jacobiana analitica; a cadeia upwind e percorrida
de montante para jusante dentro do passo (triangular), sem iteracao global. Passo dt = phi0 dx/u (Cr = 1) e
t_fim = 3 L phi0/u = 7,2 (3 transitos). Grava resultados/ref_dg0/<perfil>_l<lam>_b<b>_N<N>_P<P0>.json com G em t_fim.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, os.path.join(RAIZ, "V11_captura_amplificada"))
import v11_comum as V  # noqa: E402

PHI0, PHIMIN, U, LREF = V.PHI0, V.PHI_MIN, V.U, V.L
TAU = 1.0e9
SAIDA = os.path.join(V.RES, "ref_dg0")


def tag(perfil, lam, b, N, P0, Cr=1.0):
    return f"{perfil}_l{lam:g}_b{b:g}_N{N}_P{P0:g}" + ("" if Cr == 1.0 else f"_Cr{Cr:g}")


def roda(perfil, lam, b, N, P0, Cr=1.0):
    dx = LREF / N
    dt = Cr * PHI0 * dx / U
    n_steps = int(round(V.T_END / dt))
    xc = [(i + 0.5) * dx for i in range(N)]
    sa0 = [float(s) for s in V.sa_em(perfil, xc)]
    sa = list(sa0)
    P = [0.0] * N
    S = [0.0] * N
    bl = b / PHI0
    for _ in range(n_steps):
        fac = 1.0 / (1.0 + dt / TAU)
        san = [s * fac for s in sa]
        up = P0
        Po, So, sao = P, S, sa
        P = [0.0] * N
        S = [0.0] * N
        for i in range(N):
            po, so, sai, sao_i = Po[i], So[i], san[i], sao[i]
            p, s = po, so
            for _it in range(60):
                phi = PHI0 - sai - s
                g = (phi - PHIMIN) / (PHI0 - PHIMIN)
                dg = -1.0 / (PHI0 - PHIMIN)
                lamamp = 1.0 + bl * (sai + s)
                k = g * lam * lamamp
                dk = lam * (dg * lamamp + g * bl)
                G = p / (1.0 - p)
                Gp = 1.0 / (1.0 - p) ** 2
                phio = PHI0 - sao_i - so
                F1 = (phi * p - phio * po) / dt + U * (G - up) / dx + k * U * G
                F2 = s - so - dt * k * U * G
                J11 = phi / dt + (U / dx + k * U) * Gp
                J12 = -p / dt + dk * U * G
                J21 = -dt * k * U * Gp
                J22 = 1.0 - dt * dk * U * G
                det = J11 * J22 - J12 * J21
                dp = (F1 * J22 - F2 * J12) / det
                ds = (J11 * F2 - J21 * F1) / det
                p -= dp
                s -= ds
                if abs(dp) <= 1e-16 * max(abs(p), P0) and abs(ds) <= 1e-16 * max(abs(s), 1e-30) + 1e-30:
                    break
            P[i], S[i] = p, s
            up = p / (1.0 - p)
        sa = san
    G = [p / (1.0 - p) for p in P]
    return {"perfil": perfil, "lambda": lam, "b": b, "N": N, "P0": P0, "Cr": Cr, "dx": dx, "dt": dt,
            "n_steps": n_steps, "x": xc, "Sa": sa, "P": P, "Sf": S, "G": G}


def um(args):
    perfil, lam, b, N, P0, Cr = args
    os.makedirs(SAIDA, exist_ok=True)
    cam = os.path.join(SAIDA, tag(perfil, lam, b, N, P0, Cr) + ".json")
    if os.path.exists(cam):
        return cam
    r = roda(perfil, lam, b, N, P0, Cr)
    json.dump(r, open(cam, "w"))
    return cam


def lista():
    out = []
    for lam, b in ((0.5, 5.0), (2.5, 20.0), (0.5, 0.0), (0.5, 20.0), (2.5, 5.0), (2.5, 0.0)):
        for P0 in (1e-5, 1e-3):
            for N in (80, 160, 320, 640):
                out.append(("v3", lam, b, N, P0, 1.0))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--so", default=None)
    ap.add_argument("--procs", type=int, default=2)
    a = ap.parse_args()
    if a.so:
        pf, lam, b, N, P0 = a.so.split("|")
        print(um((pf, float(lam), float(b), int(N), float(P0), 1.0)))
    else:
        runs = sorted(lista(), key=lambda r: r[3])[::-1]          # N = 640 primeiro (balanceia o pool)
        with ProcessPoolExecutor(a.procs) as ex:
            for c in ex.map(um, runs):
                print(os.path.basename(c), flush=True)
