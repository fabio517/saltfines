# -*- coding: utf-8 -*-
"""V05 - definicao unica dos casos (conjuntos, cargas, valores de n) usada por gera_pqi.py,
roda_phreeqc.py, roda_saltfines.py e compara.py. Nao roda nada.

Convencoes (ver LEIAME.md, secao Mapeamento):
  c_s, omega_0 : conjuntos S0/S1 de V01_ancoras/resultados/conjuntos.json
  v_sat, V_hal, m_sat : V01_ancoras/resultados/mapa_unidades.json (pitzer, 50 C, 150 atm, sem CO2)
  Delta c  = c_s - omega_in            (omega_in = omega_0 do conjunto para a salmoura; 0 para agua doce)
  Delta m  = m_sat - m_in              (m_in = 2.5568 para a salmoura B5b; 0.001 para a agua doce B5c)
  G_sf     = (Sa0/phi0) (1 - c_s) / Delta c      ;  G_PQ = n / Delta m
  (v_f/v)_sf = 1/(1 + G_sf)  ;  (v_f/v)_PQ = 1/(1 + G_PQ)
  n fisico = Sa0 v_sat / [(phi0 - Sa0) V_hal]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
TESTE = "V05"

PHI0 = 0.30            # Params.legado().porosidade
S_WR = 0.558           # Params.legado().s_wr
U = 1.0                # Params.legado().u_darcy
L = 10.0               # dominio da V05
M_IN = {"B5b": 2.5568, "B5c": 0.001}          # mol/kgw do influente PHREEQC
INFL_NOME = {"B5b": "brine", "B5c": "fresh"}
N_PQ = (20, 40, 80, 160)                       # celulas PHREEQC (160: extensao)
N_PQ_ESPEC = (20, 40, 80)


def _mapa():
    return json.load(open(vc.RAIZ + "/V01_ancoras/resultados/mapa_unidades.json"))["dados"]


MAPA = _mapa()
V_HAL = MAPA["V_hal"]["valor"]
V_SAT = MAPA["v_sat"]["valor"]
M_SAT = MAPA["m_sat"]["valor"]
M_SAT_CO2 = MAPA["m_sat_co2"]["valor"]


def conj(nome):
    c = vc.conjuntos(nome)
    ov = c["overrides"]
    from saltfines import Params
    p = Params.legado().replace(**ov)
    return {"nome": nome, "c_s": p.c_s, "omega_0": p.omega_0, "overrides": dict(ov)}


def omega_in(nome_conj, infl):
    return conj(nome_conj)["omega_0"] if infl == "B5b" else 0.0


def sa0_fisico(nome_conj):
    """teto de celula fechada: phi0 * s_wr * omega_0"""
    return PHI0 * S_WR * conj(nome_conj)["omega_0"]


def n_fisico(sa0):
    return sa0 * V_SAT / ((PHI0 - sa0) * V_HAL)


def delta_m(infl):
    return M_SAT - M_IN[infl]


def g_sf(nome_conj, infl, sa0):
    c = conj(nome_conj)
    dc = c["c_s"] - omega_in(nome_conj, infl)
    return (sa0 / PHI0) * (1.0 - c["c_s"]) / dc


def vf_sf_rh(nome_conj, infl, sa0):
    return 1.0 / (1.0 + g_sf(nome_conj, infl, sa0))


def sa0_casado(nome_conj, infl, n, dm=None):
    """modo (i): Sa0 = G phi0 Dc/(1-c_s), G = n/Dm"""
    c = conj(nome_conj)
    dc = c["c_s"] - omega_in(nome_conj, infl)
    g = n / (delta_m(infl) if dm is None else dm)
    return g * PHI0 * dc / (1.0 - c["c_s"])


def n_casado(nome_conj, infl, sa0):
    """n do PHREEQC que iguala G_PQ = G_sf para a carga fisica Sa0 do saltfines"""
    return g_sf(nome_conj, infl, sa0) * delta_m(infl)


# ------------------------------------------------------------------
# casos do PHREEQC (um .pqi por caso x N)
# ------------------------------------------------------------------
SA0_S1 = sa0_fisico("S1")
SA0_S0 = sa0_fisico("S0")
N_FIS_S1 = n_fisico(SA0_S1)      # 1.6029
N_FIS_S0 = n_fisico(SA0_S0)      # 3.324
N_PONTE = 4.0


CARGAS = {"S1": SA0_S1, "S0": SA0_S0}         # carga fisica: teto de celula fechada de S1 ou de S0


def casos_pq():
    """lista de dicts {id, infl, n, tag, co2, Ns}. n fisico (1.6029 e 3.324), ponte (4.0) e n casado
    (G_PQ = G_sf) para cada combinacao conjunto x carga fisica."""
    out = []
    for infl in ("B5b", "B5c"):
        for tag, n in (("nS1fis", N_FIS_S1), ("nS0fis", N_FIS_S0), ("n4p0", N_PONTE)):
            out.append({"id": f"{infl}_{tag}", "infl": infl, "n": n, "tag": tag, "co2": False, "Ns": N_PQ})
        for cj in ("S1", "S0"):
            for ld, sa0 in CARGAS.items():
                n = n_casado(cj, infl, sa0)
                tag = f"nm{cj}L{ld}"
                out.append({"id": f"{infl}_{tag}", "infl": infl, "n": n, "tag": tag, "co2": False, "Ns": N_PQ})
        for tag, n in (("nS1fis", N_FIS_S1), ("n4p0", N_PONTE)):
            out.append({"id": f"{infl}_{tag}_co2", "infl": infl, "n": n, "tag": tag + "_co2", "co2": True, "Ns": (40,)})
    return out


def nome_pqi(c, N):
    return f"v05_{c['infl']}_50C_{c['tag']}_N{N}.pqi"
