# -*- coding: utf-8 -*-
"""V02 - funcoes comuns aos quatro scripts (constantes, DG0 de referencia, momentos, estado bifasico).

Nao altera o pacote saltfines. O unico import de arquivo fora desta pasta alem de vcomum e o
`C1_fem_referencia.py` da bateria (somente leitura; `sys.dont_write_bytecode` evita gravar
__pycache__ la).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import importlib.util
import json
import math
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
PQI = os.path.join(AQUI, "pqi")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V02"
C1_REF = vc.BATERIA + "/03_transporte_reativo_1D/C1_fem_referencia.py"
C1_PQI = vc.BATERIA + "/03_transporte_reativo_1D/C1_tracador_degrau.pqi"
C1_CSV = vc.BATERIA + "/03_transporte_reativo_1D/resultados/C1_tracador_degrau.csv"   # saida armazenada (5 algarismos)
C1_METRICAS = vc.BATERIA + "/03_transporte_reativo_1D/resultados/C1_metricas.csv"

# Escalas do saltfines (Params.legado(); iguais no caso padrao atual)
L = 100.0          # domain_length
U = 1.0            # u_darcy
PHI0 = 0.30        # porosidade
T_PV = PHI0 * L / U        # tempo de 1 PV em unidades do modelo (= 30)
OMEGA0 = 0.13      # sal inicial (Y)
C_TRACER = 0.10    # c_inlet do tracador C
G_P = 1.0e-3       # fluxo fracionario de entrada de P em (b)
CRS = (0.5, 1.0, 2.0)
NS_A = (50, 100, 200, 400)
NS_B = (100, 200, 400)
SG_B = (0.20, 0.35)
SIGMA_REF = {  # numeros da bateria: RMS(DG0 ref x PHREEQC(alpha_num)), N = 50, perfil a 0,4 VP e efluente
    "perfil_0p4PV": {0.5: 0.0087, 1.0: 0.012, 2.0: 0.018},
}


def alpha_num(dx, cr):
    return dx * (1.0 + cr) / 2.0


def dg0():
    """Modulo C1_fem_referencia da bateria (importado sem gravar bytecode)."""
    if "C1_fem_referencia" in sys.modules:
        return sys.modules["C1_fem_referencia"]
    antigo = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location("C1_fem_referencia", C1_REF)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["C1_fem_referencia"] = mod
        spec.loader.exec_module(mod)
    finally:
        sys.dont_write_bytecode = antigo
    return mod


def ref_dg0(N, cr, n_passos, c_ini=0.0):
    """Perfis do DG0 de referencia (degrau 0 -> 1) para N celulas de dx = L/N com Courant cr:
    simula_dg0 com v = 1, dx = L/N, dt = cr*dx (so cr importa). Devolve perfis[n, N]."""
    m = dg0()
    dx = L / N
    _, perfis, _ = m.simula_dg0(N, dx, 1.0, cr * dx, n_passos, c_ini=c_ini)
    return perfis


def momentos_degrau(c, dx):
    """(media, variancia) de -dc/dx de um perfil de celulas (degrau 1 -> 0) com o codigo da bateria."""
    m = dg0()
    import numpy as np
    x = (np.arange(len(c)) + 0.5) * dx
    return m.momentos_degrau(x, np.asarray(c, float), dx)


def estado_bifasico(Sg):
    """Estado bifasico uniforme para S_g dado (Params.legado(), c_inlet e Y de entrada nulos):
    f, psi_l, psi_g, F_C, S_l, v_l, v_g. Exige o Python do Firedrake. Constroi um Model de 10
    celulas com o patch P1 initial={'C': C_from_sg(p, S_g)} e le o estado na celula 0."""
    import harness_saltfines as H
    from saltfines import Params
    p = Params.legado(mesh_cells=10, lambda_fines=0.0, lambda_salt=0.0, sigma_ai=0.0, alpha_diss=0.0, c_e=0.0)
    C0 = H.C_from_sg(p, Sg)
    m = H.build_model(p, initial={"C": C0})
    d = {n: float(H.cell_values(m, getattr(m.state, n))[0])
         for n in ("f", "psi_l", "psi_g", "F_C", "S_g", "S_l", "z", "phi", "krg", "krw")}
    d["C0"] = C0
    d["v_l"] = U * d["psi_l"] / d["phi"]
    d["v_g"] = U * d["psi_g"] / d["phi"]
    d["Sg_pedido"] = Sg
    return d


def estados_bifasicos(refazer=False):
    """Le (ou gera) resultados/estados_bifasicos.json."""
    caminho = os.path.join(RES, "estados_bifasicos.json")
    if os.path.exists(caminho) and not refazer:
        return json.load(open(caminho))["dados"]
    dados = {f"{Sg:.2f}": estado_bifasico(Sg) for Sg in SG_B}
    vc.grava(TESTE, "estados_bifasicos", dados, patches=["P1 initial={'C': C_from_sg(p, S_g)}"], csv=False)
    return dados


def tag_sg(Sg):
    return f"Sg{int(round(Sg * 100)):03d}"


def tag_cr(cr):
    return f"Cr{cr:g}"
