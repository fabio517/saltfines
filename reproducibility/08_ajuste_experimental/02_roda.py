"""Etapa 2: rodadas do saltfines nos estados dos ensaios (uma rodada por chamada).

Uso:  python 02_roda.py NOME      (NOME em CASOS; `python 02_roda.py --lista` imprime os nomes)
      lanca_rodadas.sh roda todos com 15 processos e OMP_NUM_THREADS=1.
Saida: resultados/run_NOME.json (Params completos, revisao do saltfines, passos, tempo, observaveis por amostra)
       resultados/run_NOME.npz  (perfis por amostra: x, Sa, Sf, D, phi, S_l, Y, A, P, N)
Os beta nao realimentam o escoamento (gas_damage_split = 0): o dano e calculado depois, em 03_ajuste.py.
"""
import json, sys, time
import numpy as np
import comum8 as c8
from saltfines.parameters import Params
from saltfines.model import Model

K = c8.le("constantes_phreeqc.json")["estados"]
def termo(estado, com_ce=True):
    q = K[estado]
    return dict(omega_0=q["omega_0"], c_s=q["c_s"], c_g=q["c_g"], c_w=q["c_w"], c_e=(q["c_e"] if com_ce else 0.0))

# --- Rostami et al. (2025), EXP-1: phi0 (Tab. 4), S_wr e k_rg (EXP-3, Tabs. 9 e 11), mu_l (p. 3).
# mu_g = 0,060 cP: CO2 a 50 C e 160 bar, valor aproximado de tabela (NIST), declarado; so afeta o deslocamento.
ROST = dict(porosidade=0.2546, s_wr=0.482, krg_max=0.40, visc_water=0.798, visc_gas=0.060,
            mesh_cells=200, dt_max=0.2)
SEM_FINOS = dict(sigma_ai=0.0, alpha_diss=0.0)
PVI_R = [5, 10, 20, 40, 70, 100, 130, 160, 200]
# --- Yusof et al. (2021): phi0 = 0,20 (p. 3); Brooks-Corey do TC-B (o artigo nao da); viscosidades aproximadas
# (CO2 a 60 C e 12,4 MPa: 0,036 cP; salmoura a 60 C: 0,50 cP), declaradas.
YUS = dict(porosidade=0.20, visc_water=0.50, visc_gas=0.036, mesh_cells=200, dt_max=0.2)
PVI_Y = [5, 10, 20, 40, 70]

CASOS = {
    "R_central": ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS}, PVI_R),
    "R_swr418":  ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS, "s_wr": 0.418}, PVI_R),
    "R_swr544":  ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS, "s_wr": 0.544}, PVI_R),
    "R_tau01":   ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS, "tau_salt": 0.02}, PVI_R),
    "R_tau10":   ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS, "tau_salt": 2.0}, PVI_R),
    "R_finos":   ({**ROST, **termo("rostami_NaCl_eq", True)}, PVI_R),
    "R_N400":    ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS, "mesh_cells": 400, "dt_max": 0.1}, PVI_R),
    "R_N100":    ({**ROST, **termo("rostami_NaCl_eq", False), **SEM_FINOS, "mesh_cells": 100, "dt_max": 0.4}, PVI_R),
    "R_soNaCl":  ({**ROST, **termo("rostami_so_NaCl", False), **SEM_FINOS}, PVI_R),
    "Y_0":       ({**YUS, **termo("yusof_0ppm")}, PVI_Y),
    "Y_6000":    ({**YUS, **termo("yusof_6000ppm")}, PVI_Y),
    "Y_30000":   ({**YUS, **termo("yusof_30000ppm")}, PVI_Y),
    "Y_100000":  ({**YUS, **termo("yusof_100000ppm")}, PVI_Y),
    "Y_100000_semfinos": ({**YUS, **termo("yusof_100000ppm", False), **SEM_FINOS}, PVI_Y),
    "Y_0_sai004": ({**YUS, **termo("yusof_0ppm"), "sigma_ai": 0.004}, PVI_Y),
    # segunda leva (lanca_rodadas2.sh): o inventario de finos do TC-B (0,04) da, so por Kozeny-Carman, mais dano
    # que o medido a 0 ppm; a serie de Yusof e refeita com sigma_ai = 0,004 e o produto beta_f x sigma_f e testado
    "Y_6000_sai004":   ({**YUS, **termo("yusof_6000ppm"), "sigma_ai": 0.004}, PVI_Y),
    "Y_30000_sai004":  ({**YUS, **termo("yusof_30000ppm"), "sigma_ai": 0.004}, PVI_Y),
    "Y_100000_sai004": ({**YUS, **termo("yusof_100000ppm"), "sigma_ai": 0.004}, PVI_Y),
    "Y_0_sai002": ({**YUS, **termo("yusof_0ppm"), "sigma_ai": 0.002}, PVI_Y),
    "Y_0_sai008": ({**YUS, **termo("yusof_0ppm"), "sigma_ai": 0.008}, PVI_Y),
}
CAMPOS = ("Sa", "Sf", "D", "phi", "S_l", "Y", "A", "P", "N")

def main(nome):
    ov, pvis = CASOS[nome]
    p = Params(**ov)
    m = Model(p)
    t0, amostras, perfis = time.time(), [], {}
    for pv in pvis:
        m.advance_to_pvi(float(pv))
        pr = m.profile(*CAMPOS)
        o = m.observables()
        amostras.append({"pvi": float(pv), "n_steps": m.n_steps, "n_cuts": m.n_cuts, "t_parede_s": time.time() - t0,
                         **{k: float(v) for k, v in o.items()}})
        for k, v in pr.items():
            perfis[f"{k}_{pv}"] = v
        print(nome, "pvi", pv, "passos", m.n_steps, "cortes", m.n_cuts, "t", round(time.time() - t0, 1),
              "Sw", round(float(pr["S_l"].mean()), 4), "k_glob", o["k_glob"], flush=True)
        np.savez_compressed(f"{c8.RES}/run_{nome}.npz", **perfis)
        c8.grava(f"run_{nome}.json", {"nome": nome, "overrides": ov, "params": p.to_dict(), "pvis": pvis[:len(amostras)],
                                      "completo": len(amostras) == len(pvis), "saltfines": c8.git_rev(),
                                      "amostras": amostras,
                                      "grupos": {"Da_cry": p.porosidade * p.domain_length / (p.u_darcy * p.tau_salt),
                                                 "lambdaL_sal": p.lambda_salt * p.domain_length,
                                                 "lambdaL_finos": p.lambda_fines * p.domain_length}})

if __name__ == "__main__":
    if sys.argv[1] == "--lista":
        print("\n".join(CASOS))
    else:
        main(sys.argv[1])
