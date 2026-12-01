# -*- coding: utf-8 -*-
"""V07 - lado PHREEQC: roda B1, D1, B3 (pacotes de CO2 seco) a 50 C / 150 atm e a ponte B3 BASE (60 C).

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V07_celula0D
    python3 gera_pqi.py
    python3 gera_b3_50C.py
    python3 roda_phreeqc.py

Sem simulacao saltfines aqui; nenhum Params, nenhum patch P1/P2.
Entradas externas lidas: V01_ancoras/resultados/ancoras.json (V_w, V_m do CO2 seco, volume da salmoura com CO2,
y0 do V01) e conjuntos.json (c_w do conjunto S2).

Saidas em resultados/:
  phreeqc_<entrada>.csv/.json   linhas do SELECTED_OUTPUT de cada .pqi (com metadados do PHREEQC)
  saida_phreeqc/                .pqo e .sel de cada rodada
  checagem_pqi.json             checar_pqi.py em cada .pqi
  phreeqc_derivados.json        grandezas do PHREEQC usadas na comparacao: f*_V, f*_W, m_sat, inclinacao do
                                ramo, teto, n_on, n_99, G, Gamma, y0, fator_aw, c_w,ef, c_w,aq, ponte 60 C,
                                estudo de refino (101 contra 401 passos; dn e dn/2)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V07"
M_H2O = 0.01801528
M_CO2 = 0.0440095
M0 = 2.5568
ARQUIVOS = ["v07_B1_evap_50C", "v07_B1_evap_50C_401", "v07_D1_50C", "v07_B3_pacotes_50C",
            "v07_B3_pacotes_50C_dnmeio", "v07_ponte_B3_BASE_60C"]


def cruza(x, y, alvo=0.0):
    """x em que y cruza `alvo` (interpolacao linear no primeiro cruzamento crescente)."""
    for i in range(len(y) - 1):
        if y[i] < alvo <= y[i + 1]:
            return x[i] + (x[i + 1] - x[i]) * (alvo - y[i]) / (y[i + 1] - y[i]), i
    return float("nan"), -1


def interp_n(f, n, alvo):
    """n em que a fracao de agua removida f cruza `alvo` (linear entre pacotes, como B3 `interp`)."""
    return cruza(n, f, alvo)[0] if False else float(np.interp(alvo, f, n))


def bloco(rows, sim):
    return [r for r in rows if int(r["sim"]) == sim and r["state"] == "react"]


def analisa_b1(rows, V_hal):
    """Derivados de um arquivo B1 (blocos a: sem CO2 com halita; b: com CO2 e halita; c/d: sem halita)."""
    out = {}
    for tag, sa, sc in (("sem_co2", 2, 4), ("com_co2", 3, 5)):
        a = bloco(rows, sa)                    # com halita
        c = bloco(rows, sc)                    # sem halita (supersaturada)
        w0, v0 = a[0]["w_kg"], a[0]["vol_L"]
        fW = np.array([1 - r["w_kg"] / w0 for r in c])
        fV = np.array([1 - r["vol_L"] / v0 for r in c])
        si = np.array([r["si_hal"] for r in c])
        f_on, i = cruza(fW, si)
        t = (f_on - fW[i]) / (fW[i + 1] - fW[i])
        fV_on = fV[i] + t * (fV[i + 1] - fV[i])
        # halita a partir da rodada com fase mineral
        hal = np.array([r["hal_mol"] for r in a])
        fWa = np.array([1 - r["w_kg"] / w0 for r in a])
        fVa = np.array([1 - r["vol_L"] / v0 for r in a])
        pos = np.where(hal > 1e-9)[0]
        p1, p2 = pos[0], pos[1]
        s = (hal[p2] - hal[p1]) / (fWa[p2] - fWa[p1])
        fW_on_hal = fWa[p1] - hal[p1] / s
        msat = float(np.mean([r["na_mol_kgw"] for r in a if r["hal_mol"] > 1e-9]))
        # ramo: X = hal V_hal / V0 contra V/V0, depois do inicio
        X = hal[pos] * V_hal / (v0 * 1000.0)
        Vr = np.array([r["vol_L"] / v0 for r in a])[pos]
        sl = np.polyfit(Vr, X, 1)[0]
        out[tag] = {"w0_kg": w0, "V0_L": v0, "f_W_estrela": f_on, "f_V_estrela": fV_on,
                    "f_W_estrela_halita_extrap": fW_on_hal, "f_W_estrela_analitico": 1 - M0 / msat,
                    "m_sat": msat, "inclinacao_ramo_PQ": -sl, "X_final_f099": float(hal[-1] * V_hal / (v0 * 1000.0)),
                    "X_teto_n0": M0 * V_hal / (v0 * 1000.0), "n_pontos_a": len(a), "n_pontos_c": len(c),
                    "aw_inicio": a[0]["aw"], "aw_final": a[-1]["aw"]}
        # curvas (para a comparacao com o saltfines)
        out[tag]["curva"] = {"f_V": [1 - r["vol_L"] / v0 for r in a], "f_W": [1 - r["w_kg"] / w0 for r in a],
                             "X": [r["hal_mol"] * V_hal / (v0 * 1000.0) for r in a],
                             "aw": [r["aw"] for r in a]}
    return out


def analisa_d1(rows):
    w = np.array([r["W_kgw"] for r in rows])
    hal = np.array([r["halita_mol"] for r in rows])
    han = np.array([r["halita_analit_mol"] for r in rows])
    wan = np.array([r["W_analit_kgw"] for r in rows])
    t = np.array([r["t_d"] for r in rows])
    msat = rows[0]["m_sat"]
    w0 = w[0]
    pos = np.where(hal > 1e-9)[0]
    p1, p2 = pos[0], pos[1]
    s = (hal[p2] - hal[p1]) / (w[p2] - w[p1])
    w_on = w[p1] - hal[p1] / s
    return {"m_sat": msat, "W0": w0, "erro_halita_max_mol": float(np.max(np.abs(hal - han))),
            "erro_W_rel_max": float(np.max(np.abs(w - wan) / wan)), "f_W_estrela": 1 - w_on / w0,
            "f_W_estrela_analitico": 1 - M0 / msat, "halita_final_mol": float(hal[-1]), "n0": M0,
            "dia_inicio": float(t[p1])}


def analisa_b3(rows, Vm_dry, V0_cm3, V_w, cB1):
    """n_on, n_99, G, Gamma, y0, fator_aw, c_w,ef a partir dos pacotes (B3)."""
    n = np.array([r["CO2_acum_mol"] for r in rows])
    W = np.array([r["W_kgw"] for r in rows])
    ev = np.array([r["H2O_evap_acum_mol"] for r in rows])
    hal = np.array([r["halita_mol"] for r in rows])
    y = np.array([r["yH2O"] for r in rows])
    W0 = W[-1] + ev[-1] * M_H2O
    f = 1 - W / W0
    pos = np.where(hal > 1e-9)[0]
    p1, p2 = pos[0], pos[1]
    s = (hal[p2] - hal[p1]) / (f[p2] - f[p1])
    f_on = f[p1] - hal[p1] / s
    a, b = p1 - 1, p1
    f_on = min(max(f_on, f[a]), f[b])
    n_on = n[a] + (n[b] - n[a]) * (f_on - f[a]) / (f[b] - f[a])
    n_99 = float(np.interp(0.99, f, n))
    Nw0 = W0 / M_H2O
    y0 = float(y[0])
    n99_const = 0.99 * Nw0 * (1 - y0) / y0
    d = {"W0_kg": W0, "n_pacotes": len(rows), "f_final": float(f[-1]), "f_on": float(f_on), "n_on_mol": float(n_on),
         "n_99_mol": n_99, "G_on": n_on * Vm_dry / V0_cm3, "G_99": n_99 * Vm_dry / V0_cm3,
         "Gamma_on_kg_kgw": n_on * M_CO2 / W0, "Gamma_99_kg_kgw": n_99 * M_CO2 / W0,
         "y0": y0, "y_fim": float(y[-1]), "n_99_y_constante_mol": n99_const,
         "G_99_y_constante": n99_const * Vm_dry / V0_cm3, "fator_aw": n_99 / n99_const,
         "c_w_ef": 0.99 * Nw0 * V_w / (n_99 * Vm_dry),
         "aw_ini": float(rows[0]["aw"]), "aw_fim": float(rows[-1]["aw"]),
         "halita_final_mol": float(hal[-1]), "dn_max_mol": float(max(r["dn_mol"] for r in rows))}
    d["curva"] = {"n": n.tolist(), "f_W": f.tolist(), "hal_mol": hal.tolist(), "y": y.tolist(),
                  "vol_soln_L": [r["vol_soln_L"] for r in rows], "aw": [r["aw"] for r in rows]}
    return d


def analisa_ponte(rows):
    """Mesma regra do resumo() de B3_gera_pacotes_CO2.py (kg de CO2 por kg de agua inicial)."""
    kg = np.array([r["CO2_acum_kg_kgw0"] for r in rows])
    f = np.array([r["f_evap"] for r in rows])
    hal = np.array([r["halita_mol"] for r in rows])
    pos = np.where(hal > 1e-9)[0]
    p1, p2 = pos[0], pos[1]
    s = (hal[p2] - hal[p1]) / (f[p2] - f[p1])
    f_on = f[p1] - hal[p1] / s
    a, b = p1 - 1, p1
    f_on = min(max(f_on, f[a]), f[b])
    kg_on = kg[a] + (kg[b] - kg[a]) * (f_on - f[a]) / (f[b] - f[a])
    kg99 = float(np.interp(0.99, f, kg))
    w0 = rows[0]["w_gkg"]
    return {"f_on": float(f_on), "kg_on": float(kg_on), "kg_99": kg99, "kg_99_w0_constante": 1000.0 / w0 * 0.99,
            "fator_aw": kg99 / (1000.0 / w0 * 0.99), "n_pacotes": len(rows), "w0_gkg": w0}


def main():
    os.makedirs(SAIDA, exist_ok=True)
    checks, runs = {}, {}
    for nome in ARQUIVOS:
        ok, txt = vc.checa_ascii(os.path.join(PQI, nome + ".pqi"))
        checks[nome + ".pqi"] = {"ok": ok, "saida": txt}
    for f in ("v07_B3_prerun_50C.pqi",):
        ok, txt = vc.checa_ascii(os.path.join(PQI, f))
        checks[f] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "checagem_pqi", checks, csv=False)
    for nome in ARQUIVOS:
        r = vc.run_pqi(os.path.join(PQI, nome + ".pqi"), vc.DB_PITZER, destino=SAIDA)
        tabela = r["tabela"]
        # a ponte e a bateria escrevem .xls; a 1a tabela e a do SELECTED_OUTPUT
        vc.grava(TESTE, "phreeqc_" + nome, tabela, meta={"phreeqc_run": r["meta"]})
        runs[nome] = r
        print(f"{nome:30s} {len(tabela):4d} linhas  WARNING={r['meta']['n_warning']} t={r['meta']['tempo_s']} s")

    anc = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]["pitzer_150atm"]
    conj = json.load(open(vc.CONJUNTOS_JSON))
    V_hal = conj["tabela_conversao"]["V_hal"]["valor"]
    V_w = conj["tabela_conversao"]["V_w"]["valor"]
    Vm_dry = anc["Vm_CO2_puro"]
    V0 = anc["v_bCO2"]                               # cm3 por kgw inicial, salmoura saturada em CO2
    der = {"entradas_V01": {"V_hal": V_hal, "V_w": V_w, "Vm_CO2_seco_PR": Vm_dry, "V0_cm3_kgw": V0,
                            "y_m0_V01": anc["y_m0"], "Vm_CO2_umido_m0_V01": anc["Vm_CO2_m0"],
                            "c_w_S2": conj["conjuntos"]["S2"]["overrides"]["c_w"],
                            "f_star_V_V01": anc["f_star_V"], "f_star_V_co2_V01": anc["f_star_V_co2"],
                            "f_star_W_V01": anc["f_star_W"], "f_star_W_co2_V01": anc["f_star_W_co2"]}}
    b1 = analisa_b1(runs["v07_B1_evap_50C"]["tabela"], V_hal)
    b1_401 = analisa_b1(runs["v07_B1_evap_50C_401"]["tabela"], V_hal)
    der["B1"] = {k: {kk: vv for kk, vv in v.items()} for k, v in b1.items()}
    der["B1_401"] = {k: {kk: vv for kk, vv in v.items() if kk != "curva"} for k, v in b1_401.items()}
    der["D1"] = analisa_d1(runs["v07_D1_50C"]["tabela"])
    der["B3"] = analisa_b3(runs["v07_B3_pacotes_50C"]["tabela"], Vm_dry, V0, V_w, b1["com_co2"])
    der["B3_dnmeio"] = analisa_b3(runs["v07_B3_pacotes_50C_dnmeio"]["tabela"], Vm_dry, V0, V_w, b1["com_co2"])
    der["ponte_B3_BASE_60C"] = analisa_ponte(runs["v07_ponte_B3_BASE_60C"]["tabela"])
    # c_w,aq: y0 V_w / V_m (V_m do gas umido sobre a salmoura m0, V01); c_w/(1-c_w) = y/(1-y) V_w/V_m
    y0 = der["B3"]["y0"]
    r_ = y0 / (1 - y0) * V_w / anc["Vm_CO2_m0"]
    der["c_w_aq"] = {"valor_deste_teste": r_ / (1 + r_), "valor_S2_V01": der["entradas_V01"]["c_w_S2"],
                     "y0_B3": y0, "formula": "c_w/(1-c_w) = [y/(1-y)] V_w/V_m,CO2(umido)"}
    der["c_w_ef"] = {"valor": der["B3"]["c_w_ef"], "formula": "0.99 N_w0 V_w / (n_99 V_m,CO2(seco))"}
    # refino PHREEQC
    der["refino_phreeqc"] = {
        "f_V_estrela_101": b1["com_co2"]["f_V_estrela"], "f_V_estrela_401": b1_401["com_co2"]["f_V_estrela"],
        "dif_f_V_estrela_com_co2": abs(b1["com_co2"]["f_V_estrela"] - b1_401["com_co2"]["f_V_estrela"]),
        "dif_f_V_estrela_sem_co2": abs(b1["sem_co2"]["f_V_estrela"] - b1_401["sem_co2"]["f_V_estrela"]),
        "dif_f_W_estrela_com_co2": abs(b1["com_co2"]["f_W_estrela"] - b1_401["com_co2"]["f_W_estrela"]),
        "n_99_dn": der["B3"]["n_99_mol"], "n_99_dn_meio": der["B3_dnmeio"]["n_99_mol"],
        "dif_rel_n_99": abs(der["B3"]["n_99_mol"] / der["B3_dnmeio"]["n_99_mol"] - 1),
        "n_on_dn": der["B3"]["n_on_mol"], "n_on_dn_meio": der["B3_dnmeio"]["n_on_mol"],
        "dif_rel_n_on": abs(der["B3"]["n_on_mol"] / der["B3_dnmeio"]["n_on_mol"] - 1),
        "f_on_dn": der["B3"]["f_on"], "f_on_dn_meio": der["B3_dnmeio"]["f_on"],
        "dif_f_on": abs(der["B3"]["f_on"] - der["B3_dnmeio"]["f_on"])}
    vc.grava(TESTE, "phreeqc_derivados", der, csv=False,
             meta={"nota": "grandezas do PHREEQC (CLI 3.8.6, pitzer.dat, 50 C, 150 atm) usadas em compara.py"})
    print(json.dumps({k: v for k, v in der.items() if k not in ("B1", "B1_401")}, indent=1)[:6000])
    for tag in ("sem_co2", "com_co2"):
        print(tag, {k: v for k, v in der["B1"][tag].items() if k != "curva"})


if __name__ == "__main__":
    main()
