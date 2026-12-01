# -*- coding: utf-8 -*-
"""Permeabilidade efetiva ao CO2 no ensaio seco de Rostami et al. (2025): o unico dado dinamico de injetividade do ensaio,
que o draft v0.2 nao usava (pareceres A, B e C da revisao cega).

Medido (p. 4407): permeabilidade aparente ao CO2 de 75 mD no patamar de 1000 mL/h (cerca de 130 a 183 PVI), isto e,
0,62 da permeabilidade inicial a salmoura (121,23 mD); no controle com CO2 umido, 50 mD, 0,40 (de 123,58 mD).
Modelo: rodada central (run_R_central), estado in situ (sem a correcao de estufa), beta_s ajustado. A permeabilidade
efetiva do testemunho em serie e a media harmonica de [k/k0 x k_rg(S_l)] nas celulas, com duas leis para k_rg abaixo de
S_wr: (i) como implementado, k_rg = k_rg^max; (ii) k_rg subindo linearmente ate 1 em S_l = 0 (Peysson et al. 2014, p. 297).
Acima de S_wr vale Brooks-Corey do modelo nas duas. O transporte nao muda: onde a salmoura e imovel, f = 1.

Saida: resultados/rostami_gas.json.  Uso: python rostami_gas.py
"""
import numpy as np
import comum_an as ca

le = lambda f: ca.json.load(open(f, encoding="utf-8"))
AJ = le(ca.R08 / "ajuste.json")
E1 = le(ca.CCS / "08_ajuste_experimental/dados/rostami2025_exp1.json")
BS = AJ["beta_a"]["valor"]
d = np.load(ca.R08 / "run_R_central.npz")
j = le(ca.R08 / "run_R_central.json")
p = j["params"]
phi0 = p["porosidade"]
harm = lambda a: float(len(a) / np.sum(1.0 / a))
ser = {"pvi": [], "S_w_medio": [], "fracao_seca": [], "k_k0": [], "k_CO2_como_implementado": [], "k_CO2_krg_linear_ate_1": []}
for pv in j["pvis"]:
    f = {k: d[f"{k}_{pv}"] for k in ("Sa", "Sf", "D", "S_l")}
    kap = ca.kc(phi0 + f["D"] - f["Sa"] - f["Sf"], p) / (1 + BS * f["Sa"])
    Se = np.clip((1 - f["S_l"] - p["s_gr"]) / (1 - p["s_gr"] - p["s_wr"]), 0, 1)
    krg = p["krg_max"] * Se ** p["n_g"]
    ext = np.where(f["S_l"] < p["s_wr"], p["krg_max"] + (1 - p["krg_max"]) * (1 - f["S_l"] / p["s_wr"]), krg)
    ser["pvi"].append(pv); ser["S_w_medio"].append(float(f["S_l"].mean())); ser["fracao_seca"].append(float(np.mean(f["S_l"] < 1e-9)))
    ser["k_k0"].append(harm(kap)); ser["k_CO2_como_implementado"].append(harm(kap * krg)); ser["k_CO2_krg_linear_ate_1"].append(harm(kap * ext))
obs = E1["observacoes"]
med = {"k_CO2_final_mD": obs["k_ap_CO2_final_mD"]["valor"], "k_salmoura_mD": obs["k_salmoura_mD"]["valor"],
       "k_r_seco": obs["k_ap_CO2_final_mD"]["valor"] / obs["k_salmoura_mD"]["valor"], "k_r_controle_umido": 0.40,
       "fonte": "Rostami et al. (2025), p. 4407: 75 mD, 0,62 da permeabilidade inicial a salmoura; controle 50 mD, 0,40 (Tab. 11)",
       "patamar_PVI": [130, 183], "leitura_de_figura_mD": [65, 75]}
i130, i160, i200 = (ser["pvi"].index(v) for v in (130, 160, 200))
res = {"beta_s": BS, "medido": med, "series": ser,
       "como_implementado": {"pvi130": ser["k_CO2_como_implementado"][i130], "pvi160": ser["k_CO2_como_implementado"][i160], "pvi200": ser["k_CO2_como_implementado"][i200],
                             "maximo": max(ser["k_CO2_como_implementado"]), "pvi_do_maximo": ser["pvi"][int(np.argmax(ser["k_CO2_como_implementado"]))]},
       "krg_linear_ate_1": {"pvi130": ser["k_CO2_krg_linear_ate_1"][i130], "pvi160": ser["k_CO2_krg_linear_ate_1"][i160], "pvi200": ser["k_CO2_krg_linear_ate_1"][i200]}}
assert abs(med["k_r_seco"] - 0.62) < 0.005
ca.grava("rostami_gas.json", res)
print("PVI   S_w   seco  k/k0   k_CO2 impl.  k_CO2 linear")
for i, pv in enumerate(ser["pvi"]):
    print(f"{pv:4d} {ser['S_w_medio'][i]:.3f} {ser['fracao_seca'][i]:.2f}  {ser['k_k0'][i]:.3f}  {ser['k_CO2_como_implementado'][i]:.3f}        {ser['k_CO2_krg_linear_ate_1'][i]:.3f}")
print("medido:", round(med["k_r_seco"], 3), "(controle 0,40)")
