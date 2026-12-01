# -*- coding: utf-8 -*-
"""V11 - definicoes compartilhadas (perfis de Sa congelados, coeficientes por celula, referencias DG0 e exata).

Somente numpy/json no nivel do modulo (importa em qualquer Python 3; a leitura do VTU usa vtk via
comum.vcomum.le_v3 e so e chamada em `extrai_perfis`). Nada aqui altera o pacote saltfines.

Convencoes (iguais nos dois codigos, por construcao das PARMs):
    phi0 = 0,30 ; phi_min = 0,2 phi0 = 0,06 ; u = 1 ; L = 8 (domain_length) ; dx = L/N ; x_c = (i - 1/2) dx
    g(Sa, Sf)   = clip((phi0 - Sa - Sf - phi_min)/(phi0 - phi_min), 0, 1)       (g_pore, com D = 0)
    lam_amp     = 1 + b (Sa + Sf)/phi0
    k(x)        = g lam_amp lambda                                              (taxa por unidade de comprimento)
Referencias para o perfil de G = psi P em regime permanente:
    exata (continua)   E = exp(-Nc),  Nc = integral de k dx  em [0, 5.5]            (Sf = 0)
    DG0 literal        G_i = G_{i-1}/(1 + k_i dx)
    PHREEQC (esperada) G_i = G_{i-1} exp(-k_i dx)   (reacao integrada no passo dx/v)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import os

import numpy as np

_trapz = getattr(np, 'trapezoid', None) or np.trapz

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
AQUI = os.path.join(RAIZ, "V11_captura_amplificada")
RES = os.path.join(AQUI, "resultados")

PHI0 = 0.30
PHI_MIN = 0.20 * PHI0
U = 1.0
L = 8.0
X_BAND = 5.5            # fim da zona salina (G(5.5)/G0 = E)
TRANSITS = 3
T_END = TRANSITS * L * PHI0 / U      # 7,2


def le_perfil_csv(nome):
    """Perfil de Sa gravado em resultados/perfil_Sa_<nome>.csv (colunas x, Sa)."""
    x, s = [], []
    with open(os.path.join(RES, f"perfil_Sa_{nome}.csv")) as fh:
        for r in csv.DictReader(fh):
            x.append(float(r["x"]))
            s.append(float(r["Sa"]))
    return np.array(x), np.array(s)


def sa_em(nome, xc):
    """Sa interpolado linearmente nos centros xc (constante no primeiro ponto; 0 depois do ultimo)."""
    x, s = le_perfil_csv(nome)
    return np.interp(xc, x, s)


def centros(N, length=L):
    dx = length / N
    return (np.arange(N) + 0.5) * dx, dx


def g_pore(sa, sf=0.0):
    return np.clip((PHI0 - sa - sf - PHI_MIN) / (PHI0 - PHI_MIN), 0.0, 1.0)


def lam_amp(sa, b, sf=0.0):
    return 1.0 + b * (sa + sf) / PHI0


def k_cell(sa, lam, b, sf=0.0):
    return g_pore(sa, sf) * lam * lam_amp(sa, b, sf)


def i_band(N, length=L):
    """Indice (base 0) da celula cuja face de saida e x = 5.5."""
    dx = length / N
    i = int(round(X_BAND / dx)) - 1
    assert abs((i + 1) * dx - X_BAND) < 1e-9, (N, i)
    return i


def Nc_continuo(nome, lam, b, x_fim=X_BAND, n=400001):
    """Nc = integral_0^x_fim k(x) dx do perfil interpolado (trapezio fino; Sf = 0)."""
    xs = np.linspace(0.0, x_fim, n)
    k = k_cell(sa_em(nome, xs), lam, b)
    return float(_trapz(k, xs))


def Nc_celulas(nome, lam, b, N, x_fim=X_BAND):
    """Soma k_i dx sobre as celulas ate x_fim (regra do ponto medio na malha de N celulas, Sf = 0)."""
    xc, dx = centros(N)
    n = int(round(x_fim / dx))
    k = k_cell(sa_em(nome, xc[:n]), lam, b)
    return float(np.sum(k) * dx)


def G_dg0(k, dx, G0=1.0):
    """DG0 literal: G_i = G0 prod_{j<=i} 1/(1 + k_j dx). Devolve o vetor em todas as celulas."""
    return G0 * np.cumprod(1.0 / (1.0 + np.asarray(k) * dx))


def G_exp(k, dx, G0=1.0):
    """Esquema de PHREEQC (reacao exata no passo): G_i = G0 prod_{j<=i} exp(-k_j dx)."""
    return G0 * np.exp(-np.cumsum(np.asarray(k) * dx))


def G_dg0_fechamento(k, dx, G0):
    """Lei de regime do saltfines com os fechamentos do pacote.

    A equacao de P (acumulacao phi P, fluxo u G, G = psi P, psi = 1/(1 - P) em A = 0) e a de Sf
    (dSf/dt = k u G) dao, em regime, u (G_i - G_{i-1})/dx + k_i u G_i (1 - P_i) = 0, pois
    d(phi P)/dt = -P dSf/dt (phi = phi0 - Sa - Sf). Logo G_i = G_{i-1}/(1 + k_i dx (1 - P_i)) com
    P_i = G_i/(1 + G_i); resolvido por iteracao de ponto fixo em cada celula (contracao forte).
    """
    k = np.asarray(k, float)
    G = np.empty(len(k))
    up = G0
    for i, ki in enumerate(k):
        g = up / (1.0 + ki * dx)
        for _ in range(100):
            P = g / (1.0 + g)
            gn = up / (1.0 + ki * dx * (1.0 - P))
            if abs(gn - g) <= 1e-18 * max(abs(gn), 1e-300):
                g = gn
                break
            g = gn
        G[i] = g
        up = g
    return G


def razao_amplificacao_prevista(nome, b, x_fim=X_BAND, n=400001):
    """1 + b <g Sa> / (phi0 <g>) com <.> = media em [0, x_fim] do perfil interpolado (Sf = 0)."""
    xs = np.linspace(0.0, x_fim, n)
    sa = sa_em(nome, xs)
    g = g_pore(sa)
    return float(1.0 + b * _trapz(g * sa, xs) / (PHI0 * _trapz(g, xs)))


def le_json(caminho):
    with open(caminho) as fh:
        return json.load(fh)
