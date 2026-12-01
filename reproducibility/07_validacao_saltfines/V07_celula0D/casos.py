# -*- coding: utf-8 -*-
"""V07 - matriz de casos do reator da celula 0 (compartilhada por roda_saltfines.py e compara.py).

Sem importar Firedrake. Constroi a lista de casos a partir de conjuntos.json (V01) e de
resultados/phreeqc_derivados.json (c_w,ef do B3 a 50 C).

Eixos (ver LEIAME.md, secao "Matriz de rodadas"):
  conjunto   S0 | S1 | S1co2                 (V01/conjuntos.json: c_s, omega_0, c_g)
  c_g        0 | valor do conjunto
  omega_r    'r' : omega_0 (1 - c_g)   (salmoura residual saturada em CO2, base do PHREEQC; padrao da matriz)
             '0' : omega_0             (controle da matriz)
             Com c_g = 0 os dois coincidem (so se roda '0'). Para S1co2, omega_0 ja esta na base da salmoura
             saturada em CO2 e o fator (1 - c_g) conta o CO2 duas vezes: o caso consistente com o PHREEQC
             e omega_r = omega_0 (ver LEIAME, desvio 1).
  c_w        decl = 0.08 | aq = c_w do S2 (y0 V_w / V_m) | ef = c_w,ef do B3 (50 C)
  tau_salt   0.2, 0.05, 0.0125, 0.003  (tau_strand = min(0.05, tau/4))
  nivel dt   0: dt0 = t_seca,est/1000;  1: dt0/2;  2: dt0/4
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")

PHI0, DX, U, S_WR = 0.30, 0.5, 1.0, 0.558        # Params padrao; mesh_cells = 2, domain_length = 1
TAUS = (0.2, 0.05, 0.0125, 0.003)
CW_DECL = 0.08
DT_POS_MIN = 0.01                                 # passo depois da secagem (ver roda_saltfines.py)
POST_MIN = 3.0                                    # tempo minimo depois da secagem (descarga do gas)
POST_TAUS = 30.0                                  # e pelo menos 30 tau (relaxacao do sal ate ~1e-13)

COMBOS = [  # (conjunto, cg_tipo, om_tipo)
    ("S0", "0", "0"), ("S0", "S", "r"), ("S0", "S", "0"),
    ("S1", "0", "0"), ("S1", "S", "r"), ("S1", "S", "0"),
    ("S1co2", "0", "0"), ("S1co2", "S", "r"), ("S1co2", "S", "0"),
]
# com c_w fisico (aq, ef) roda-se o produto conjunto x c_g com o omega_r principal (sem o controle omega_r)
COMBOS_FISICO = [("S0", "0", "0"), ("S0", "S", "r"), ("S1", "0", "0"), ("S1", "S", "r"),
                 ("S1co2", "0", "0"), ("S1co2", "S", "0")]
PRIMARIO_S1 = ("S1", "S", "r")           # caso principal da matriz para S1 (c_g = 0.0263, omega_r = omega_0 (1 - c_g))
PRIMARIO_CADEIA = ("S1co2", "S", "0")    # S1co2 na base do PHREEQC com CO2 (cadeia de calibracao)
# combinacoes (conjunto, cg, om, cw) com refino em dt (niveis 1 e 2)
REFINO_DT = [("S0", "0", "0", "decl"), ("S1", "S", "r", "decl"), ("S1", "S", "r", "ef")]


def conjuntos():
    c = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "conjuntos.json")))["conjuntos"]
    base = {"S0": dict(c_s=0.26, omega_0=0.13, c_g=0.16)}
    for k in ("S1", "S1co2"):
        o = c[k]["overrides"]
        base[k] = dict(c_s=o["c_s"], omega_0=o["omega_0"], c_g=o["c_g"])
    base["_cw_aq"] = c["S2"]["overrides"]["c_w"]
    return base


def cw_valores():
    cj = conjuntos()
    ef = json.load(open(os.path.join(RES, "phreeqc_derivados.json")))["dados"]["c_w_ef"]["valor"]
    return {"decl": CW_DECL, "aq": cj["_cw_aq"], "ef": ef}


def dt0(cw, cg):
    """dt = t_seca,est / 1000, t_seca,est = phi0 dx s_wr a / (u c_w), a = 1 - c_w - c_g."""
    a = 1.0 - cw - cg
    return PHI0 * DX * S_WR * a / (U * cw) / 1000.0


def caso(conj, cgt, omt, cwn, tau, nivel):
    cj = conjuntos()[conj]
    cws = cw_valores()
    cg = 0.0 if cgt == "0" else cj["c_g"]
    om_r = cj["omega_0"] * ((1.0 - cg) if omt == "r" else 1.0)
    cw = cws[cwn]
    dt = dt0(cw, cg) / (2 ** nivel)
    return {"id": f"{conj}_cg{cgt}_om{omt}_cw{cwn}_tau{tau:g}_d{nivel}", "conjunto": conj, "cg_tipo": cgt,
            "om_tipo": omt, "cw_nome": cwn, "tau": tau, "nivel_dt": nivel,
            "c_s": cj["c_s"], "omega_0": cj["omega_0"], "c_g": cg, "c_w": cw, "omega_r": om_r, "dt": dt,
            "dt0": dt0(cw, cg)}


DESLOC = 1000.7      # controle de alinhamento (rodada 3): dt = t_seca,est/(1000.7 2^nivel); f* = 0.5 e 0.58 deixam de ser multiplos do passo


def caso_deslocado(conj, cgt, omt, cwn, tau, nivel):
    """Mesmo caso com dt0 = t_seca,est/1000.7 (f* fora da grade de passos nos tres niveis). Id com sufixo 'x'."""
    c = caso(conj, cgt, omt, cwn, tau, nivel)
    c["dt"] = c["dt0"] * 1000.0 / DESLOC / (2 ** nivel)
    c["id"] = c["id"] + "x"
    c["deslocado"] = True
    return c


def lista_extra():
    """Controle de alinhamento: os tres S0 com c_w declarado, tau 0.05 e 0.003, niveis 0 e 2, mais o pior caso (cw ef)."""
    out = []
    for (conj, cgt, omt) in (("S0", "0", "0"), ("S0", "S", "r"), ("S0", "S", "0")):
        for tau in (0.05, 0.003):
            for nv in (0, 2):
                out.append(caso_deslocado(conj, cgt, omt, "decl", tau, nv))
    for tau in (0.2, 0.003):
        out.append(caso_deslocado("S0", "S", "r", "ef", tau, 0))
    return out


def lista_casos():
    out = []
    for cwn in ("decl", "aq", "ef"):
        for (conj, cgt, omt) in (COMBOS if cwn == "decl" else COMBOS_FISICO):
            for tau in TAUS:
                out.append(caso(conj, cgt, omt, cwn, tau, 0))
    for (conj, cgt, omt, cwn) in REFINO_DT:
        for tau in TAUS:
            for nv in (1, 2):
                out.append(caso(conj, cgt, omt, cwn, tau, nv))
    return out


if __name__ == "__main__":
    L = lista_casos()
    print(len(L), "casos")
    for c in L[:3] + L[-3:]:
        print(c)
