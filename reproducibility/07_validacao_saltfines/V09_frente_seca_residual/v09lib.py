# -*- coding: utf-8 -*-
"""V09 - definicoes compartilhadas por roda_saltfines.py e compara.py (formulas do mapeamento da matriz).

Nada aqui chama o Firedrake. Constantes de salmoura/gas vem de V01_ancoras/resultados/ancoras.json
(pitzer.dat, 50 C, 150 atm).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
SFDIR = os.path.join(RES, "sf")

L_DOM = 4.0
S1 = dict(c_s=0.14866117705079387, omega_0=0.06513405589264168)       # V01: conjuntos.json (S1)
S0 = dict(c_s=0.26, omega_0=0.13)                                       # Params.legado(), o padrao do pacote ate 16/10/2026
CG_APARENTE = 0.026302484367808097                                      # V01: c_g aparente (S1/S2)
CW_FISICO = 0.0015587918200960975                                       # V01: c_w do aquifero (S2)
CW_LISTA = [0.08, 0.02, 0.005, CW_FISICO]
TAU_LISTA = [0.2, 0.05, 0.0125]
N_LISTA = [80, 160, 320]


def ancoras():
    d = json.load(open(RAIZ + "/V01_ancoras/resultados/ancoras.json"))["dados"]["pitzer_150atm"]
    return d


def run_id(conj, cw, cg, tau, N, dtf=1.0, L=L_DOM):
    s = f"{conj}_cw{cw:.6g}_cg{cg:.4g}_tau{tau:.4g}_N{N}"
    if dtf != 1.0:
        s += f"_dt{dtf:g}"
    if L != L_DOM:
        s += f"_L{L:g}"
    return s


def sal_conj(conj):
    return dict(S1 if conj == "S1" else S0)


def omega_r(conj, cg):
    return sal_conj(conj)["omega_0"] * (1.0 - cg)


def dt_cap(cw, dtf=1.0):
    return min(0.02 * 0.08 / cw, 0.5) * dtf


def estados(p, om_r=None):
    """Estados e velocidades de Rankine-Hugoniot (matriz, 'Mapeamento'). p = Params."""
    s, cw, cg = p.s_wr, p.c_w, p.c_g
    om = p.omega_0 * (1.0 - cg) if om_r is None else om_r
    phi0, u = p.porosidade, p.u_darcy
    Fa = 1.0 - cw
    phiCa = phi0 * ((1.0 - s) * (1.0 - cw) + s * cg)
    Da = s * (1.0 - om - cg) + cw * (1.0 - s)
    Db = s * (1.0 - cg) + cw * (1.0 - s)
    va = u * cw / (phi0 * Da)
    vb = u * cw / (phi0 * Db)
    return dict(omega_r=om, Fa=Fa, phiCa=phiCa, Da=Da, Db=Db, v_a=va, v_b=vb,
                phiCb_a=phi0 * (1.0 - s * om), phiCb_b=phi0, Fb=1.0)
