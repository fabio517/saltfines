# -*- coding: utf-8 -*-
"""V01 - metricas, criterios, conjuntos S0-S3 e S3A, mapa de unidades e figuras.

Uso (depois de gera_pqi.py, roda_phreeqc.py e roda_saltfines.py):
    export OMP_NUM_THREADS=1
    python3 compara.py

Nenhuma simulacao saltfines; nenhum patch P1/P2; Params alterados: nenhum (os conjuntos sao
apenas gravados em resultados/conjuntos.json).

Entradas: resultados/phreeqc_*.json, tabela_cli386_*.json, saltfines_lado.json,
          selftest_harness.json; tabela versionada do pacote (BrinePath.load());
          CSVs da bateria em CCS_Injetividade/01_equilibrio_CO2_salmoura/resultados/ (somente leitura).
Saidas:   resultados/veredito.json (via vcomum.veredito), conjuntos.json, mapa_unidades.json,
          cli_vs_json.csv, razoes.csv, bandas.csv, caminho_evaporacao.csv, fstar_refino.csv,
          ponte_bateria.csv, ancoras.json; figuras/*.png

Convencoes de volume (ver LEIAME.md, secao Mapeamento):
  - concentracoes (omega, c_s, c_e) usam n [mol/kgw] * V_molar / (SOLN_VOL/TOT("water")), isto e,
    volume de salmoura por kg de agua da propria solucao;
  - c_g aparente segue a definicao do pacote: (V_com_CO2 - V_seca)/V_com_CO2, com SOLN_VOL do mesmo
    sistema de 1 kgw inicial (chemistry/phreeqc.py::_ponto);
  - c_g em volume de gas: mols de CO2 dissolvidos (TOT("C(4)")*TOT("water")) * V_m,CO2 / SOLN_VOL.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import math
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V01"
BAT_RES = os.path.join(vc.BATERIA, "01_equilibrio_CO2_salmoura", "resultados")

M_NACL, M_H2O, M_CO2 = 58.4428, 18.0153, 44.0095     # g/mol (saltfines.chemistry.units)
V_CAL, V_DOL, V_HAL_PQ = 36.9, 64.5, 27.1             # cm3/mol, -Vm de pitzer.dat e phreeqc.dat
M0 = 2.5568
EOS_FATOR = 0.94                                      # PR - 6 % em V_m (vies PR x Span-Wagner, M3 secao 9)
PHI0, S_WR = 0.30, 0.558                              # Params padrao (porosidade, s_wr)
TOL_RAZAO = 0.005                                     # reproducao das razoes esperadas (3-4 algarismos)


def L(nome):
    return json.load(open(os.path.join(RES, nome + ".json")))["dados"]


def R(rows, bloco, estado="react"):
    out = [r for r in rows if r.get("bloco") == bloco and r.get("state") == estado]
    if len(out) != 1:
        raise KeyError(f"{bloco}/{estado}: {len(out)} linhas")
    return out[0]


def y_de(r):
    return r["n_h2og"] / (r["n_h2og"] + r["n_co2g"])


# ---------------------------------------------------------------------------------------------
# Grandezas fisicas de um arquivo v01_ancoras_* (um banco, uma pressao)
# ---------------------------------------------------------------------------------------------
def deriva(rows, V_hal):
    q = {}
    w = R(rows, "i_agua_pura", "i_soln")
    q["V_solvente"] = w["vol"] * 1000.0                      # cm3/kgw de agua pura
    q["rho_w"] = w["rho"]
    q["V_w"] = M_H2O / w["rho"]                               # cm3/mol, agua liquida a T, P
    wc = R(rows, "i_agua_pura")
    q["m_CO2_agua_pura"] = wc["c4"]
    q["c_g_ap_agua_pura"] = (wc["vol"] - w["vol"]) / wc["vol"]
    s0 = R(rows, "i_salmoura_m0", "i_soln")
    s1 = R(rows, "i_salmoura_m0")
    q["v_b0"] = s0["vol"] * 1000.0 / s0["mw"]                 # cm3/kgw, salmoura seca m0
    q["rho_b0"], q["aw0"] = s0["rho"], s0["aw"]
    q["v_bCO2"] = s1["vol"] * 1000.0                          # sistema de 1 kgw inicial com CO2
    q["m_CO2"], q["pH_m0"], q["aw0_co2"], q["rho_bCO2"] = s1["c4"], s1["ph"], s1["aw"], s1["rho"]
    q["Vbar_CO2"] = (q["v_bCO2"] - q["v_b0"]) / (s1["c4"] * s1["mw"])
    q["c_g_ap"] = (s1["vol"] - s0["vol"]) / s1["vol"]
    q["c_g_ap_sobre_seca"] = (s1["vol"] - s0["vol"]) / s0["vol"]
    q["c_g_massa"] = s1["c4"] * M_CO2 / (1000.0 + s1["c4"] * M_CO2)
    q["V_ap_NaCl_m0"] = (q["v_b0"] - q["V_solvente"]) / M0
    q["omega0_cr"] = M0 * V_hal / q["v_b0"]
    q["omega0_cr_co2"] = M0 * V_hal / q["v_bCO2"]
    q["omega0_ap"] = (q["v_b0"] - q["V_solvente"]) / q["v_b0"]
    q["omega0_massa"] = M0 * M_NACL / (1000.0 + M0 * M_NACL)
    h = R(rows, "ii_halita_sem_co2")
    hc = R(rows, "ii_halita_com_co2")
    q["m_sat"], q["aw_sat"], q["rho_sat"] = h["na"], h["aw"], h["rho"]
    q["v_sat"] = h["vol"] * 1000.0 / h["mw"]
    q["m_sat_co2"], q["aw_sat_co2"] = hc["na"], hc["aw"]
    q["v_sat_co2"] = hc["vol"] * 1000.0 / hc["mw"]
    q["c_s_cr"] = q["m_sat"] * V_hal / q["v_sat"]
    q["c_s_cr_co2"] = q["m_sat_co2"] * V_hal / q["v_sat_co2"]
    q["c_s_massa"] = q["m_sat"] * M_NACL / (1000.0 + q["m_sat"] * M_NACL)
    q["c_s_ap"] = (q["v_sat"] - q["V_solvente"]) / q["v_sat"]
    sc = R(rows, "ii_saturada_mais_co2_sem_halita")
    q["m_CO2_sat"] = sc["c4"]
    q["c_g_ap_sat"] = (sc["vol"] - h["vol"]) / sc["vol"]
    for tag, bl in (("pura", "iii_gas_umido_agua_pura"), ("m0", "iii_gas_umido_m0"), ("sat", "iii_gas_umido_saturada")):
        g = R(rows, bl)
        y = y_de(g)
        vm = g["gas_vm"] * 1000.0
        q[f"y_{tag}"] = y
        q[f"Vm_mix_{tag}"] = vm
        q[f"Vm_CO2_{tag}"] = vm / (1.0 - y)
        q[f"phi_CO2_{tag}"] = g["phi_co2"]
        q[f"aw_gas_{tag}"] = g["aw"]
        q[f"m_CO2_gas_{tag}"] = g["c4"]
        q[f"c_w_vol_{tag}"] = y * q["V_w"] / vm
        r_ = (y / (1.0 - y)) * q["V_w"] / (vm / (1.0 - y))
        q[f"c_w_vol_exato_{tag}"] = r_ / (1.0 + r_)
        q[f"c_w_massa_{tag}"] = y * M_H2O / (y * M_H2O + (1.0 - y) * M_CO2)
        q[f"c_g_gas_{tag}"] = g["c4"] * g["mw"] * (vm / (1.0 - y)) / (g["vol"] * 1000.0)
        q[f"g_H2O_por_kg_CO2_{tag}"] = 1000.0 * y * M_H2O / ((1.0 - y) * M_CO2)
    gp = R(rows, "iii_co2_puro_seco_m0")
    q["Vm_CO2_puro"] = gp["gas_vm"] * 1000.0
    q["phi_CO2_puro"] = gp["phi_co2"]
    q["rho_CO2_puro"] = M_CO2 / q["Vm_CO2_puro"]
    q["c_g_gas_puro_m0"] = s1["c4"] * s1["mw"] * q["Vm_CO2_puro"] / q["v_bCO2"]
    for mn, vm_ in (("calcite", V_CAL), ("dolomite", V_DOL)):
        for si in (-1.0, -2.0, -3.5):
            f = R(rows, f"iv_formacao_{mn}_si{si:+.1f}")
            e = R(rows, f"iv_eq_{mn}_si{si:+.1f}")
            k = f"{mn}_si{si:+.1f}"
            q[f"Ca_form_{k}"], q[f"ALK0_{k}"], q[f"pH_form_{k}"] = f["ca"], f["alk"], f["ph"]
            q[f"Ca_eq_{k}"] = e["ca"]
            q[f"c_e_dCa_{k}"] = (e["ca"] - f["ca"]) * vm_ / (e["vol"] * 1000.0 / e["mw"])
            q[f"v_eq_{k}"] = e["vol"] * 1000.0 / e["mw"]          # cm3/kgw, salmoura em equilibrio (CO2 + Ca)
            q[f"v_form_{k}"] = f["vol"] * 1000.0 / f["mw"]        # cm3/kgw, salmoura de formacao (calcita, SI(CO2) da formacao)
        for pos in ("m0", "saturada"):
            a = R(rows, f"iv_absoluto_{mn}_{pos}")
            q[f"Ca_abs_{mn}_{pos}"] = a["ca"]
            q[f"c_e_abs_{mn}_{pos}"] = a["ca"] * vm_ / (a["vol"] * 1000.0 / a["mw"])
    q["f_star_V"] = 1.0 - q["omega0_cr"] / q["c_s_cr"]
    q["f_star_V_co2"] = 1.0 - q["omega0_cr_co2"] / q["c_s_cr_co2"]
    q["f_star_W"] = 1.0 - M0 / q["m_sat"]
    q["f_star_W_co2"] = 1.0 - M0 / q["m_sat_co2"]
    q["W_res_seca"] = PHI0 * S_WR / (q["v_b0"] / 1000.0)      # kgw por L de rocha (volume total)
    q["W_res_co2"] = PHI0 * S_WR / (q["v_bCO2"] / 1000.0)
    return q


# ---------------------------------------------------------------------------------------------
# c_e fisico do conjunto S3 (decisao do autor, 00_mapas/DECISAO_AUTOR_gamma_diss.md)
# ---------------------------------------------------------------------------------------------
V06_METRICAS = os.path.join(os.path.dirname(AQUI), "V06_dissolucao_mineral", "resultados", "metricas_phreeqc.json")


def ca_fechado_v06():
    """Ca do batch/coluna FECHADO (CO2 total do influente fixo, calcita, sem CO2(g) fixo), V06 (leitura apenas)."""
    d = json.load(open(V06_METRICAS))["dados"]["colunas"]["100"]["a0"]["dCa"]
    return d


def ce_fisico(var, q, ca_fech):
    """c_e fisico de S3 e sua banda de incerteza.

    Definicao (autor): volume de mineral dissolvido por volume de salmoura quando a salmoura de formacao (calcita em
    equilibrio, SI(CO2) = -1) e saturada em CO2 a 150 atm: c_e = (Ca_eq - Ca_form) V_cal / V_b. Valor central: Ca de
    sistema aberto (CO2(g) fixo, como em V01), V_b = SOLN_VOL/kgw da propria salmoura em equilibrio (CO2 + Ca), pitzer.dat,
    150 atm. Justificativa da base: no saltfines o volume de liquido S_l*phi inclui o CO2 dissolvido (chi e c_g sao
    volume de CO2 por volume de salmoura; omega = omega_0 (1 - c_g) no bifasico, M4), logo c_eq e mineral por volume de
    salmoura inchada pelo CO2. Alternativas ficam como banda, uma de cada vez a partir do central.
    """
    k = "calcite_si-1.0"
    ca_eq, ca_f = q[f"Ca_eq_{k}"], q[f"Ca_form_{k}"]
    veq, vform = q[f"v_eq_{k}"], q[f"v_form_{k}"]
    bases = {"v_eq": veq, "v_bCO2": q["v_bCO2"], "v_b0": q["v_b0"], "v_form": vform}
    cen = (ca_eq - ca_f) * V_CAL / veq
    assert abs(cen / q[f"c_e_dCa_{k}"] - 1.0) < 1e-12
    var_ = []

    def add(eixo, nome, valor, desc):
        var_.append({"eixo": eixo, "nome": nome, "valor": valor, "rel": valor / cen - 1.0, "descricao": desc})

    add("central", "aberto_v_eq", cen, "Ca aberto (CO2(g) fixo), V_b = SOLN_VOL/kgw da salmoura em equilibrio (CO2 + Ca)")
    add("base", "aberto_v_bCO2", (ca_eq - ca_f) * V_CAL / bases["v_bCO2"], "V_b = SOLN_VOL da salmoura m0 saturada em CO2, sem Ca")
    add("base", "aberto_v_b0", (ca_eq - ca_f) * V_CAL / bases["v_b0"],
        "V_b = v_b0, salmoura seca sem CO2 (base de omega_0, c_s e de n em V06)")
    add("base", "aberto_v_form", (ca_eq - ca_f) * V_CAL / bases["v_form"], "V_b = salmoura de formacao (calcita, SI -1), sem CO2")
    add("aberto_fechado", "fechado_v_eq", (ca_fech - ca_f) * V_CAL / veq,
        "Ca fechado da coluna V06 (0.0395096) menos Ca_form; V_b = v_eq (hibrido: ver nota)")
    add("aberto_fechado", "fechado_v_b0", (ca_fech - ca_f) * V_CAL / bases["v_b0"], "idem com V_b = v_b0")
    for si in (-2.0, -3.5):
        kk = f"calcite_si{si:+.1f}"
        add("SI_formacao", f"aberto_si{si:+.1f}", q[f"c_e_dCa_{kk}"], f"salmoura de formacao com SI(CO2) = {si}")
    for (db, p), v in var.items():
        if (db, p) != ("pitzer", 150.0):
            add("banco_pressao", f"aberto_{db}_{p:g}atm", v[f"c_e_dCa_{k}"], f"{db}, {p:g} atm, SI -1")
    ext = [("absoluto_aberto_v_eq", ca_eq * V_CAL / veq,
            "Ca_eq inteiro, sem subtrair Ca_form (c_e absoluto, limite superior de V01: salmoura de NaCl puro, sem calcita previa)"),
           ("absoluto_fechado_v_b0", ca_fech * V_CAL / bases["v_b0"],
            "Ca fechado inteiro da coluna V06 na base v_b0 (valor que reproduz a frente C2 do PHREEQC, V06)")]
    estendidas = [{"eixo": "definicao", "nome": n, "valor": v, "rel": v / cen - 1.0, "descricao": d} for n, v, d in ext]
    nucleo = [x["valor"] for x in var_]
    lo, hi = min(nucleo), max(nucleo)
    sub = {}
    for eixo in ("base", "aberto_fechado", "SI_formacao", "banco_pressao"):
        vs = [x["valor"] for x in var_ if x["eixo"] in ("central", eixo)]
        sub[eixo] = {"min": min(vs), "max": max(vs), "rel_min": min(vs) / cen - 1.0, "rel_max": max(vs) / cen - 1.0}
    todas = nucleo + [x["valor"] for x in estendidas]
    return {
        "central": cen, "definicao": "(Ca_eq - Ca_form) V_cal / V_b", "Ca_eq": ca_eq, "Ca_form": ca_f, "V_cal": V_CAL,
        "V_b_central": veq, "bases_cm3_kgw": bases, "Ca_fechado_V06": ca_fech, "dCa_aberto": ca_eq - ca_f,
        "dCa_fechado_hibrido": ca_fech - ca_f,
        "variantes": var_, "estendidas": estendidas,
        "banda": {"min": lo, "max": hi, "largura_rel": (hi - lo) / cen, "rel_min": lo / cen - 1.0, "rel_max": hi / cen - 1.0,
                  "por_eixo": sub},
        "banda_estendida": {"min": min(todas), "max": max(todas), "largura_rel": (max(todas) - min(todas)) / cen},
        "razao_declarado_fisico": 0.015 / cen,
    }


def desagregacao(ce, gamma, c_decl=0.015, gamma_decl=0.042, phi0=PHI0, phi_max_ratio=1.05):
    """Fator 1/gamma da hipotese de desagregacao (Wang et al.): volume de rocha desagregada por volume de salmoura = c_eq/gamma,
    volume de mineral dissolvido = c_eq; resto (1-gamma)/gamma c_eq nao dissolve (origem dos finos). Tambem a RH da frente
    v_f/v = dc/(n + dc), n = gamma D_max/phi0, dc = c_e (c_inlet = c_g), sem acoplamento C-phi."""
    dmax = (phi_max_ratio - 1.0) * phi0
    n = gamma * dmax / phi0
    return {"gamma": gamma, "phi_max_ratio": phi_max_ratio, "fator_1_sobre_gamma": 1.0 / gamma, "mineral_dissolvido_por_vol_salmoura": ce,
            "poro_criado_por_vol_salmoura": ce / gamma, "nao_dissolvido_por_vol_salmoura": ce * (1.0 - gamma) / gamma,
            "D_max": dmax, "n_carbonato": n, "vf_v_RH": ce / (n + ce),
            "declarado": {"c_e": c_decl, "gamma": gamma_decl, "poro_criado_por_vol_salmoura": c_decl / gamma_decl}}


# ---------------------------------------------------------------------------------------------
# Caminho de evaporacao
# ---------------------------------------------------------------------------------------------
def caminho(nome, q, V_hal):
    rows = L("phreeqc_" + nome)
    ini = R(rows, "v_inicial", "i_soln")
    seco = sorted([r for r in rows if r.get("bloco") == "v_caminho_sem_co2" and r["state"] == "react"],
                  key=lambda r: r["step"])
    com = sorted([r for r in rows if r.get("bloco") == "v_caminho_com_co2" and r["state"] == "react"],
                 key=lambda r: r["step"])
    assert len(seco) == len(com)
    # V_m do gas interpolado em m entre os pontos diretos (agua pura, m0, saturacao)
    mm = [0.0, M0, q["m_sat"]]
    vmix = [q["Vm_mix_pura"], q["Vm_mix_m0"], q["Vm_mix_sat"]]
    vco2 = [q["Vm_CO2_pura"], q["Vm_CO2_m0"], q["Vm_CO2_sat"]]
    tab = [{"passo": 0, "m_seco": ini["na"], "W_kg": 1.0, "V_seco_cm3": ini["vol"] * 1000.0,
            "v_seco_cm3_kgw": ini["vol"] * 1000.0, "aw_seco": ini["aw"], "si_hal_seco": ini["si_hal"],
            "hal_seco": 0.0, "omega_cr_seco": ini["na"] * V_hal / (ini["vol"] * 1000.0),
            "m_com": M0, "V_com_cm3": q["v_bCO2"], "hal_com": 0.0, "si_hal_com": None, "aw_com": q["aw0_co2"],
            "m_CO2": q["m_CO2"], "omega_cr_com": q["omega0_cr_co2"], "c_g_ap": q["c_g_ap"],
            "c_g_gas": q["m_CO2"] * q["Vm_CO2_m0"] / q["v_bCO2"],
            "c_w_aw": q["y_pura"] * ini["aw"] * q["V_w"] / q["Vm_mix_m0"]}]
    for a, b in zip(seco, com):
        m_a = a["na"]
        vm = float(np.interp(m_a, mm, vmix))
        vmc = float(np.interp(b["na"], mm, vco2))
        t = {"passo": int(a["step"]), "m_seco": m_a, "W_kg": a["mw"], "V_seco_cm3": a["vol"] * 1000.0,
             "v_seco_cm3_kgw": a["vol"] * 1000.0 / a["mw"], "aw_seco": a["aw"], "si_hal_seco": a["si_hal"],
             "hal_seco": a["hal"], "omega_cr_seco": m_a * V_hal / (a["vol"] * 1000.0 / a["mw"]),
             "m_com": b["na"], "V_com_cm3": b["vol"] * 1000.0, "hal_com": b["hal"], "si_hal_com": b["si_hal"],
             "aw_com": b["aw"], "m_CO2": b["c4"], "omega_cr_com": b["na"] * V_hal / (b["vol"] * 1000.0 / b["mw"]),
             "c_g_ap": ((b["vol"] - a["vol"]) / b["vol"]) if (a["hal"] == 0 and b["hal"] == 0) else None,
             "c_g_gas": b["c4"] * b["mw"] * vmc / (b["vol"] * 1000.0),
             "c_w_aw": q["y_pura"] * a["aw"] * q["V_w"] / vm}
        tab.append(t)
    return tab


def inicio_halita(tab, chave_m, chave_hal, chave_si, chave_v, v0, com_co2):
    """Inicio da halita no caminho: exato (passo saturado) e estimado pela grade (extrapolacao do SI)."""
    insat = [t for t in tab[1:] if t[chave_hal] == 0.0]
    satur = [t for t in tab[1:] if t[chave_hal] > 0.0]
    a, b, c = insat[-2], insat[-1], satur[0]
    m_sat = c[chave_m]
    vkg = (c["V_com_cm3"] if com_co2 else c["V_seco_cm3"]) / c["W_kg"]
    fW_ex = 1.0 - M0 / m_sat
    fV_ex = 1.0 - (M0 / m_sat) * vkg / v0
    la, lb = math.log10(a[chave_m]), math.log10(b[chave_m])
    lstar = lb + (0.0 - b[chave_si]) * (lb - la) / (b[chave_si] - a[chave_si])
    m_g = 10.0 ** lstar
    va = (a["V_com_cm3"] if com_co2 else a["V_seco_cm3"]) / a["W_kg"]
    vb = (b["V_com_cm3"] if com_co2 else b["V_seco_cm3"]) / b["W_kg"]
    v_g = vb + (m_g - b[chave_m]) * (vb - va) / (b[chave_m] - a[chave_m])
    return {"m_sat_passo_saturado": m_sat, "f_W_exato": fW_ex, "f_V_exato": fV_ex, "m_star_grade": m_g,
            "f_W_grade": 1.0 - M0 / m_g, "f_V_grade": 1.0 - (M0 / m_g) * v_g / v0,
            "dm_local": b[chave_m] - a[chave_m], "m_ultimo_insaturado": b[chave_m]}


def com_nan(d):
    """A tabela gravada em JSON valido tem null onde o pacote tem NaN (V_ap em m = 0): restaura NaN."""
    for p in list(d["points"]) + [d["saturation"]]:
        for k, v in p.items():
            if v is None:
                p[k] = float("nan")
    return d


def rel(a, b):
    return abs(a - b) / abs(b)


def main():
    from saltfines.chemistry.brine import BrinePath
    from saltfines.chemistry.units import V_HALITA
    os.makedirs(FIG, exist_ok=True)
    vc.limpa_veredito(TESTE)
    pal = vc.estilo()
    import matplotlib.pyplot as plt

    sf = L("saltfines_lado")
    st = L("selftest_harness")
    decl = sf["params_padrao"]

    # ===================== 1. ferramenta: tabela do pacote x CLI 3.8.6 ==========================
    ref = BrinePath.load()
    cli = BrinePath.from_dict(com_nan(L("tabela_cli386_pitzer")))
    ref_pq = BrinePath.load(type(ref.conditions)(50.0, 150.0, "phreeqc.dat"))
    cli_pq = BrinePath.from_dict(com_nan(L("tabela_cli386_phreeqc")))
    campos = {"rho": "density", "a_w": "water_activity", "m_CO2": "co2_molality",
              "c_g_ap": "co2_volume_fraction", "omega_cr": "crystal_fraction"}
    linhas_cj, mx, mx_pq = [], {k: (0.0, None) for k in campos}, {k: (0.0, None) for k in campos}
    dph_max, dph_at = 0.0, None
    for a, b, a2, b2 in zip(cli.points, ref.points, cli_pq.points, ref_pq.points):
        assert abs(a.molality - b.molality) < 1e-12
        lin = {"m": b.molality}
        for k, attr in campos.items():
            va, vb = getattr(a, attr), getattr(b, attr)
            lin[f"{k}_cli"], lin[f"{k}_json"] = va, vb
            d = rel(va, vb) if vb != 0 else None
            lin[f"rel_{k}"] = d
            if d is not None and d > mx[k][0]:
                mx[k] = (d, b.molality)
            vb2 = getattr(b2, attr)
            d2 = rel(getattr(a2, attr), vb2) if vb2 != 0 else None
            lin[f"rel_{k}_phreeqcdat"] = d2
            if d2 is not None and d2 > mx_pq[k][0]:
                mx_pq[k] = (d2, b.molality)
        lin["pH_cli"], lin["pH_json"], lin["dpH"] = a.ph, b.ph, abs(a.ph - b.ph)
        lin["rel_pH"] = abs(a.ph - b.ph) / abs(b.ph)
        if lin["dpH"] > dph_max:
            dph_max, dph_at = lin["dpH"], b.molality
        linhas_cj.append(lin)
    vc.grava(TESTE, "cli_vs_json", linhas_cj, meta={"tabela_versionada": sf["tabela_versionada_arquivo"],
                                                    "tabela_versionada_md5": sf["tabela_versionada_md5"]})
    rel_json = max(v[0] for v in mx.values())
    pior = max(mx, key=lambda k: mx[k][0])
    rel_pH_max = max(l["rel_pH"] for l in linhas_cj)
    dph_m0 = abs(cli.at_mass_fraction(0.13).ph - ref.at_mass_fraction(0.13).ph)
    dph_sat = abs(cli.saturation.ph - ref.saturation.ph)
    # degrau de c_g_ap na comparacao CLI x JSON perto de m = 1,4 (fig1a): de quem e? Ajuste polinomial de grau 5
    # em 0,8 <= m <= 2,4 para cada serie; a serie suave e a do CLI, a irregular e a da tabela versionada.
    _m = np.array([l["m"] for l in linhas_cj])
    _sel = (_m >= 0.8) & (_m <= 2.4)
    suav = {}
    for _nome in ("cli", "json"):
        _v = np.array([l[f"c_g_ap_{_nome}"] for l in linhas_cj])
        _res = _v[_sel] - np.polyval(np.polyfit(_m[_sel], _v[_sel], 5), _m[_sel])
        suav[_nome] = float(np.sqrt(np.mean(_res ** 2)))
    _d = {round(l["m"], 3): l["c_g_ap_json"] - l["c_g_ap_cli"] for l in linhas_cj}
    suav["degrau_json_menos_cli_m1p3_m1p4"] = [_d[1.3], _d[1.4]]
    suav["degrau_abs"] = _d[1.4] - _d[1.3]

    # ===================== 2. ancoras V01 (quatro variantes de banco x pressao) =================
    var = {}
    for nome, db, p in (("v01_ancoras_50C_150atm", "pitzer", 150.0), ("v01_ancoras_50C_148p04atm", "pitzer", 148.0431),
                        ("v01_ancoras_phreeqcdat_50C_150atm", "phreeqc.dat", 150.0),
                        ("v01_ancoras_phreeqcdat_50C_148p04atm", "phreeqc.dat", 148.0431)):
        var[(db, p)] = deriva(L("phreeqc_" + nome), V_HALITA)
    q = var[("pitzer", 150.0)]
    q_vh271 = deriva(L("phreeqc_v01_ancoras_50C_150atm"), V_HAL_PQ)
    vc.grava(TESTE, "ancoras", {f"{db}_{p:g}atm": v for (db, p), v in var.items()}, csv=False,
             meta={"V_hal": V_HALITA, "V_cal": V_CAL, "V_dol": V_DOL, "m0": M0})

    e_msat = rel(q["m_sat"], 6.31791)
    e_msat_co2 = rel(q["m_sat_co2"], 6.1911)

    # ===================== 3. ponte com a bateria (60 C, 150 bar, 2 m) ==========================
    def bat(arq, caso):
        for r in csv.DictReader(open(os.path.join(BAT_RES, arq))):
            if int(r["caso"]) == caso:
                return {k: float(v) for k, v in r.items()}
        raise KeyError(caso)

    loc_A1 = {int(r["caso"]): r for r in L("phreeqc_A1_solubilidade_CO2_60C")}
    loc_A2 = {int(r["caso"]): r for r in L("phreeqc_A2_solubilidade_halita")}
    b16, l16 = bat("A1_solubilidade_CO2_60C_rmrun.csv", 16), loc_A1[16]
    assert b16["T_C"] == 60 and b16["P_bar"] == 150 and abs(b16["m_NaCl"] - 2.0) < 1e-3
    b9, l9 = bat("A2_solubilidade_halita_rmrun.csv", 9), loc_A2[9]
    b21, l21 = bat("A2_solubilidade_halita_rmrun.csv", 21), loc_A2[21]
    m31 = L("phreeqc_m3_01_co2_pitzer_60C_148p04atm_ponte_bateria")[1]
    m33 = L("phreeqc_m3_03_gas_umido_pitzer_60C_148p04atm_ponte_bateria")[1]
    ponte = [
        {"grandeza": "m_CO2 (A1, gas umido, 2 etapas)", "local": l16["m_CO2_molkgw"], "bateria": b16["m_CO2_molkgw"]},
        {"grandeza": "y_H2O (A1)", "local": l16["y_H2O"], "bateria": b16["y_H2O"]},
        {"grandeza": "a_w com CO2 (A1)", "local": l16["a_w"], "bateria": b16["a_w"]},
        {"grandeza": "a_w sem CO2 (A1)", "local": l16["a_w_semCO2"], "bateria": b16["a_w_semCO2"]},
        {"grandeza": "rho com CO2 (A1)", "local": l16["rho_kgL"], "bateria": b16["rho_kgL"]},
        {"grandeza": "m_sat sem CO2 (A2, 60 C, 150 bar)", "local": l9["m_sat_molkgw"], "bateria": b9["m_sat_molkgw"]},
        {"grandeza": "m_sat com CO2 (A2, 60 C, 150 bar)", "local": l21["m_sat_molkgw"], "bateria": b21["m_sat_molkgw"]},
        {"grandeza": "m_CO2 EQUILIBRIUM_PHASES (m3_01 ponte)", "local": m31["c4"], "bateria": b16["m_CO2_molkgw"]},
        {"grandeza": "m_CO2 GAS_PHASE 1 etapa (m3_03 ponte)", "local": m33["mco2aq"], "bateria": b16["m_CO2_molkgw"]},
        {"grandeza": "y_H2O GAS_PHASE 1 etapa (m3_03 ponte)", "local": m33["n_h2og"] / (m33["n_h2og"] + m33["n_co2g"]),
         "bateria": b16["y_H2O"]},
    ]
    for r in ponte:
        r["rel"] = r["local"] / r["bateria"] - 1.0
    vc.grava(TESTE, "ponte_bateria", ponte, meta={"bateria_csv": [os.path.join(BAT_RES, "A1_solubilidade_CO2_60C_rmrun.csv"),
                                                                  os.path.join(BAT_RES, "A2_solubilidade_halita_rmrun.csv")],
                                                  "nota": "CSV da bateria com 5 algarismos significativos"})

    # ===================== 4. razoes declarado/fisico e bandas ==================================
    pos = ("m0", "sat")

    def todos(f):
        out = []
        for (db, p), v in var.items():
            out.extend(f(v, db, p))
        return out

    band = {
        "c_s": todos(lambda v, db, p: [v["c_s_cr"], v["c_s_cr_co2"]]),
        "omega_0": todos(lambda v, db, p: [v["omega0_cr"], v["omega0_cr_co2"]]),
        "c_g_aparente": todos(lambda v, db, p: [v["c_g_ap"], v["c_g_ap_sat"]]),
        "c_g_gas": todos(lambda v, db, p: [v[f"c_g_gas_{k}"] * e for k in pos for e in (1.0, EOS_FATOR)]
                         + [v["c_g_gas_puro_m0"], v["c_g_gas_puro_m0"] * EOS_FATOR]),
        "c_w_volume": todos(lambda v, db, p: [v[f"c_w_vol_{k}"] / e for k in pos for e in (1.0, EOS_FATOR)]),
        "c_w_massa": todos(lambda v, db, p: [v[f"c_w_massa_{k}"] for k in pos]),
        "c_e_calcita_abs": todos(lambda v, db, p: [v["c_e_abs_calcite_m0"], v["c_e_abs_calcite_saturada"]]),
        "c_e_dolomita_abs": todos(lambda v, db, p: [v["c_e_abs_dolomite_m0"], v["c_e_abs_dolomite_saturada"]]),
        "c_e_dCa_calcita": todos(lambda v, db, p: [v[f"c_e_dCa_calcite_si{s:+.1f}"] for s in (-1.0, -2.0, -3.5)]),
        "c_e_dCa_dolomita": todos(lambda v, db, p: [v[f"c_e_dCa_dolomite_si{s:+.1f}"] for s in (-1.0, -2.0, -3.5)]),
    }
    dims = {
        "c_s": "banco x pressao x {sem, com CO2}; posicao: saturacao (definicao)",
        "omega_0": "banco x pressao x {salmoura seca, saturada em CO2}; posicao: aquifero (definicao)",
        "c_g_aparente": "banco x pressao x {aquifero, saturacao}",
        "c_g_gas": "banco x pressao x {aquifero, saturacao} x {PR, PR-6%} + {V_m do CO2 puro seco}",
        "c_w_volume": "banco x pressao x {aquifero, saturacao} x {PR, PR-6%}",
        "c_w_massa": "banco x pressao x {aquifero, saturacao}",
        "c_e_calcita_abs": "banco x pressao x {aquifero, saturacao}",
        "c_e_dolomita_abs": "banco x pressao x {aquifero, saturacao}",
        "c_e_dCa_calcita": "banco x pressao x {SI(CO2) de formacao -1, -2, -3.5}; posicao: aquifero",
        "c_e_dCa_dolomita": "banco x pressao x {SI(CO2) de formacao -1, -2, -3.5}; posicao: aquifero",
    }
    central = {"c_s": q["c_s_cr"], "omega_0": q["omega0_cr"], "c_g_aparente": q["c_g_ap"], "c_g_gas": q["c_g_gas_m0"],
               "c_w_volume": q["c_w_vol_m0"], "c_w_massa": q["c_w_massa_m0"],
               "c_e_calcita_abs": q["c_e_abs_calcite_m0"], "c_e_dolomita_abs": q["c_e_abs_dolomite_m0"],
               "c_e_dCa_calcita": q["c_e_dCa_calcite_si-1.0"], "c_e_dCa_dolomita": q["c_e_dCa_dolomite_si-1.0"]}
    declarado = {"c_s": decl["c_s"], "omega_0": decl["omega_0"], "c_g_aparente": decl["c_g"], "c_g_gas": decl["c_g"],
                 "c_w_volume": decl["c_w"], "c_w_massa": decl["c_w"], "c_e_calcita_abs": decl["c_e"],
                 "c_e_dolomita_abs": decl["c_e"], "c_e_dCa_calcita": decl["c_e"], "c_e_dCa_dolomita": decl["c_e"]}
    bandas, razoes = {}, []
    for k, vals in band.items():
        lo, hi = min(vals), max(vals)
        c_ = central[k]
        assert lo <= c_ * (1 + 1e-12) and c_ <= hi * (1 + 1e-12), f"central fora da banda: {k}"
        # Revisao r2: o piso de tolerancia de V05-V12 e a LARGURA TOTAL relativa (letra da matriz). Como o valor
        # central pertence a banda, largura_rel >= desvio_unilateral_max_rel; a meia largura fica so como informacao.
        bandas[k] = {"central": c_, "min": lo, "max": hi,
                     "largura_rel": (hi - lo) / c_,
                     "desvio_inf_rel": (c_ - lo) / c_, "desvio_sup_rel": (hi - c_) / c_,
                     "desvio_unilateral_max_rel": max(c_ - lo, hi - c_) / c_,
                     "meia_largura_rel": 0.5 * (hi - lo) / c_,
                     "n_variantes": len(vals), "dimensoes": dims[k]}
        razoes.append({"constante": k, "declarado": declarado[k], "fisico_central": central[k],
                       "razao": declarado[k] / central[k], "razao_min": declarado[k] / hi, "razao_max": declarado[k] / lo,
                       "fisico_min": lo, "fisico_max": hi})
    razoes.append({"constante": "c_s (com CO2)", "declarado": decl["c_s"], "fisico_central": q["c_s_cr_co2"],
                   "razao": decl["c_s"] / q["c_s_cr_co2"], "razao_min": None, "razao_max": None,
                   "fisico_min": None, "fisico_max": None})
    vc.grava(TESTE, "razoes", razoes)
    vc.grava(TESTE, "bandas", [dict(constante=k, **v) for k, v in bandas.items()])
    rz = {r["constante"]: r for r in razoes}

    # ===================== 5. caminho de evaporacao e refino ====================================
    caminhos, onset = {}, {}
    for nome in ("v01_caminho_dm0p100", "v01_caminho_dm0p025", "v01_caminho_101passos"):
        tab = caminho(nome, q, V_HALITA)
        caminhos[nome] = tab
        onset[nome] = {"seco": inicio_halita(tab, "m_seco", "hal_seco", "si_hal_seco", "V_seco_cm3", q["v_b0"], False),
                       "com_co2": inicio_halita(tab, "m_com", "hal_com", "si_hal_com", "V_com_cm3", q["v_bCO2"], True)}
    vc.grava(TESTE, "caminho_evaporacao", caminhos["v01_caminho_dm0p025"],
             meta={"fonte": "phreeqc_v01_caminho_dm0p025", "c_w_aw": "y_pura * a_w(m) * V_w / V_m,mix(m) (fechamento y ~ a_w)"})
    fst = []
    for nome, o in onset.items():
        for ramo, d in o.items():
            fst.append(dict(caminho=nome, ramo=ramo, **d))
    vc.grava(TESTE, "fstar_refino", fst)
    d_fs = {}
    for ramo in ("seco", "com_co2"):
        for k in ("f_V_grade", "f_W_grade", "f_V_exato", "f_W_exato"):
            d_fs[(ramo, k)] = abs(onset["v01_caminho_dm0p100"][ramo][k] - onset["v01_caminho_dm0p025"][ramo][k])
    var_cg = 1.0 - q["c_g_ap_sat"] / q["c_g_ap"]
    var_cg_gas = 1.0 - q["c_g_gas_sat"] / q["c_g_gas_m0"]
    var_cw = 1.0 - q["c_w_vol_sat"] / q["c_w_vol_m0"]
    var_cs = 1.0 - q["c_s_cr_co2"] / q["c_s_cr"]
    # fechamento y ~ a_w nos pontos diretos
    y_fech = {k: q["y_pura"] * q[f"aw_gas_{k}"] / q["aw_gas_pura"] / q[f"y_{k}"] - 1.0 for k in ("m0", "sat")}

    # ===================== 6. conjuntos e mapa de unidades ======================================
    S1 = dict(sf["caso_calibrado"]["overrides"])
    # convencao de V_m,CO2 em c_g (base gas): tudo o volume do gas atribuido ao CO2, V_m,CO2 = GAS_VM/(1 - y)
    # (usada em S1g); alternativa coerente com w_g = c_w fisico: (GAS_VM - y V_w)/(1 - y)
    c_g_gas_alt = q["c_g_gas_m0"] * (1.0 - q["y_m0"] * q["V_w"] / q["Vm_mix_m0"])
    CE = ce_fisico(var, q, ca_fechado_v06())
    GAMMA_AUTOR = decl["gamma_diss"]                       # 0.042, mantido (decisao do autor, 09/10/2026)
    DES = {"S3": desagregacao(CE["central"], GAMMA_AUTOR), "S3A": desagregacao(CE["central"], 1.0),
           "S0": desagregacao(decl["c_e"], decl["gamma_diss"])}
    vc.grava(TESTE, "ce_fisico", {"c_e": CE, "desagregacao": DES}, csv=False,
             meta={"decisao": "00_mapas/DECISAO_AUTOR_gamma_diss.md",
                   "nota": "c_e fisico de S3 e banda; a RH vf/v e algebrica (sem simulacao)"})
    conj = {
        "S0": {"overrides": {}, "valores": {k: decl[k] for k in ("c_s", "omega_0", "c_g", "c_w", "c_e", "gamma_diss")},
               "descricao": "declarado: Params.legado(), o padrao do pacote ate 16/10/2026 (resultados_v3)", "status": "ativo",
               "uso": "referencia declarada; casos armazenados em resultados_v3"},
        "S1": {"overrides": S1, "descricao": "caso 'calibrado' do pacote: cases.calibrated_case() = "
               "unit_audit().corrections() (tabela versionada, salmoura sem CO2, volume de cristal)",
               "status": "ativo", "fonte": "resultados/saltfines_lado.json (caso_calibrado)",
               "uso": "c_s e omega_0 em volume de cristal por volume de salmoura seca; c_g aparente"},
        "S1co2": {"overrides": {"c_s": q["c_s_cr_co2"], "omega_0": q["omega0_cr_co2"], "c_g": S1["c_g"]},
                  "descricao": "S1 na base da salmoura saturada em CO2 (c_s com CO2 e halita em equilibrio; omega_0 "
                  "sobre o volume da salmoura m0 saturada em CO2)", "status": "ativo",
                  "fonte": "resultados/ancoras.json (pitzer_150atm: c_s_cr_co2, omega0_cr_co2)"},
        "S1g": {"overrides": {"c_s": S1["c_s"], "omega_0": S1["omega_0"], "c_g": q["c_g_gas_m0"]},
                "descricao": "S1 com c_g na base de volume de gas (conserva a massa de CO2 entre as fases): "
                "n_CO2 * V_m,CO2(PR) / V_salmoura, gas umido sobre a salmoura m0", "status": "ativo",
                "fonte": "resultados/ancoras.json (pitzer_150atm: c_g_gas_m0)",
                "convencao": {"V_m_CO2": "GAS_VM/(1 - y_H2O): todo o volume do gas e atribuido ao CO2 (o volume da agua "
                              "no gas nao e descontado)",
                              "alternativa_coerente_com_w_g_fisico": {"V_m_CO2": "(GAS_VM - y V_w)/(1 - y)",
                                                                      "c_g": c_g_gas_alt,
                                                                      "diferenca_rel": c_g_gas_alt / q["c_g_gas_m0"] - 1.0},
                              "c_w": "S1g NAO altera c_w: herda c_w = 0.08 de S0. No flash do pacote a identidade conta como "
                              "CO2 so S_g (1 - w_g), com w_g = c_w; com c_w = 0.08 o CO2 em fase gas por volume de gas fica "
                              "8 % menor que com c_w fisico (S2). O ganho de conservacao de massa de CO2 de S1g so e "
                              "completo se c_w tambem for fisico; um teste que use S1g deve declarar o c_w usado."}},
        "S2": {"overrides": {**S1, "c_w": q["c_w_vol_m0"]},
               "descricao": "S1 + c_w fisico = y_H2O * V_w / V_m,gas (aquifero, PR)", "status": "ativo",
               "fonte": "resultados/ancoras.json (pitzer_150atm: c_w_vol_m0)"},
        "S3": {"overrides": {**S1, "c_w": q["c_w_vol_m0"], "c_e": CE["central"], "gamma_diss": GAMMA_AUTOR},
               "descricao": "S2 + c_e fisico (volume de mineral dissolvido por volume de salmoura, dCa V_cal/V_b, calcita, "
               "formacao com SI(CO2) = -1 saturada em CO2 a 150 atm) e gamma_diss = 0.042 mantido: leitura do autor "
               "(gamma_diss = fracao carbonatica da rocha, Wang et al. 2022)",
               "status": "ativo",
               "leitura_gamma_diss": "CONFIRMADA pelo autor (00_mapas/DECISAO_AUTOR_gamma_diss.md, 09/10/2026): do volume r_d de "
               "rocha desagregada so a fracao gamma_diss entra em solucao (M, em volume de mineral); o resto, 1 - gamma_diss, "
               "nao dissolve e origina os finos (fines_release = alpha r_d+)",
               "incerteza_restante": "somente a base de c_e (aberto/fechado, V_b, SI da formacao, banco): banda em "
               "'banda_c_e' (largura total relativa %.1f %%); c_e central na base do liquido inchado pelo CO2, V_b = %.2f cm3/kgw"
               % (100 * CE["banda"]["largura_rel"], CE["V_b_central"]),
               "banda_c_e": {"min": CE["banda"]["min"], "max": CE["banda"]["max"], "central": CE["central"],
                             "largura_rel": CE["banda"]["largura_rel"], "detalhe": "resultados/ce_fisico.json"},
               "fator_desagregacao": {"um_sobre_gamma": DES["S3"]["fator_1_sobre_gamma"],
                                      "poro_criado_por_vol_salmoura": DES["S3"]["poro_criado_por_vol_salmoura"],
                                      "mineral_dissolvido_por_vol_salmoura": DES["S3"]["mineral_dissolvido_por_vol_salmoura"],
                                      "classe": "E", "nota": "hipotese de modelo (Wang et al.), fora do alcance do PHREEQC"},
               "fonte": "resultados/ancoras.json (pitzer_150atm: c_e_dCa_calcite_si-1.0), resultados/ce_fisico.json"},
        "S3A": {"overrides": {**S1, "c_w": q["c_w_vol_m0"], "c_e": CE["central"], "gamma_diss": 1.0},
                "descricao": "SENSIBILIDADE: antiga S3, leitura A de V06 (gamma_diss = 1: todo o volume desagregado entra em "
                "solucao, poro criado = mineral dissolvido); correspondencia direta com a coluna C2 de calcita pura do PHREEQC, "
                "mas nao e o modelo pretendido pelo autor",
                "status": "sensibilidade",
                "pendencia": "nao usar como modelo; so como sensibilidade rotulada (params_conjunto exige experimental_ok=True)",
                "nota_phi_max_ratio": "nao define phi_max_ratio: a correspondencia com C2 exige phi_max_ratio = 1 + n_vol "
                "(D_max = n_vol phi0), a ser declarado pelo teste que a usar",
                "fonte": "resultados/ancoras.json (pitzer_150atm: c_e_dCa_calcite_si-1.0); identica a S3 menos gamma_diss"},
    }
    spec_tab = {"S1co2": {"c_s": 0.14411, "omega_0": 0.06342}, "S1g": {"c_g": 0.0488}, "S2": {"c_w": 0.001559},
                "S1": {"c_s": 0.14866, "omega_0": 0.06513, "c_g": 0.0263}}
    for k, v in spec_tab.items():
        conj[k]["valores_da_matriz"] = v
        conj[k]["desvio_rel_max_matriz"] = max(rel(conj[k]["overrides"][c], x) for c, x in v.items())

    def item(valor, unidade, definicao, fonte, banda=None, nota=""):
        d = {"valor": valor, "unidade": unidade, "definicao": definicao, "fonte": fonte}
        if banda:
            d["banda"] = [min(banda), max(banda)]
            d["largura_rel"] = (max(banda) - min(banda)) / valor
            d["meia_largura_rel"] = 0.5 * (max(banda) - min(banda)) / valor
        if nota:
            d["nota"] = nota
        return d

    allv = list(var.values())
    F = "resultados/ancoras.json[pitzer_150atm]"
    mapa = {
        "cenario": {"T_C": 50.0, "P_atm": 150.0, "P_nota": "o pacote rotula 150 'bar' e o PHREEQC recebe 150 atm; "
                    "148.04 atm (= 150 bar) so como sensibilidade", "NaCl_m0_mol_kgw": M0, "w0": q["omega0_massa"],
                    "banco": "pitzer.dat (CLI 3.8.6)", "db_md5": json.load(open(os.path.join(RES, "phreeqc_v01_ancoras_50C_150atm.json")))["meta"]["phreeqc_run"]["db_md5"]},
        "V_hal": item(V_HALITA, "cm3/mol", "M_NaCl/rho_halita = 58.4428/2.165 (saltfines.chemistry.units)", "pacote",
                      [V_HALITA, V_HAL_PQ], "27.1 = -Vm da halita no pitzer.dat/phreeqc.dat (+0.39 %)"),
        "V_cal": item(V_CAL, "cm3/mol", "-Vm Calcite (pitzer.dat, phreeqc.dat)", "bancos"),
        "V_dol": item(V_DOL, "cm3/mol", "-Vm Dolomite (pitzer.dat, phreeqc.dat)", "bancos"),
        "V_w": item(q["V_w"], "cm3/mol", "18.0153/RHO da agua pura a 50 C/150 atm (bloco i)", F, [v["V_w"] for v in allv]),
        "V_solvente": item(q["V_solvente"], "cm3/kgw", "SOLN_VOL da agua pura", F, [v["V_solvente"] for v in allv]),
        "v_b0": item(q["v_b0"], "cm3/kgw", "SOLN_VOL/kgw da salmoura m0 sem CO2", F, [v["v_b0"] for v in allv]),
        "v_bCO2": item(q["v_bCO2"], "cm3 por kgw inicial", "SOLN_VOL da salmoura m0 saturada em CO2 (EQUILIBRIUM_PHASES)", F,
                       [v["v_bCO2"] for v in allv]),
        "v_sat": item(q["v_sat"], "cm3/kgw", "SOLN_VOL/kgw da salmoura saturada em halita sem CO2", F, [v["v_sat"] for v in allv]),
        "v_sat_co2": item(q["v_sat_co2"], "cm3/kgw", "idem, halita + CO2 em equilibrio", F, [v["v_sat_co2"] for v in allv]),
        "Vbar_CO2": item(q["Vbar_CO2"], "cm3/mol", "(v_bCO2 - v_b0)/n_CO2: volume molar aparente do CO2 dissolvido", F,
                         [v["Vbar_CO2"] for v in allv]),
        "V_ap_NaCl_m0": item(q["V_ap_NaCl_m0"], "cm3/mol", "(v_b0 - V_solvente)/m0", F, [v["V_ap_NaCl_m0"] for v in allv]),
        "Vm_gas_umido_m0": item(q["Vm_mix_m0"], "cm3/mol", "GAS_VM do gas CO2+H2O sobre a salmoura m0 (PR)", F,
                                [v["Vm_mix_m0"] * e for v in allv for e in (1.0, EOS_FATOR)], "banda inclui PR-6 %"),
        "Vm_CO2_parcial_m0": item(q["Vm_CO2_m0"], "cm3/mol", "GAS_VM/(1 - y)", F,
                                  [v["Vm_CO2_m0"] * e for v in allv for e in (1.0, EOS_FATOR)]),
        "Vm_CO2_puro_seco": item(q["Vm_CO2_puro"], "cm3/mol", "GAS_VM de GAS_PHASE so com CO2(g)", F,
                                 [v["Vm_CO2_puro"] * e for v in allv for e in (1.0, EOS_FATOR)]),
        "phi_CO2_puro": item(q["phi_CO2_puro"], "-", "PR_PHI(CO2(g)) do CO2 puro", F, [v["phi_CO2_puro"] for v in allv]),
        "y0_aquifero": item(q["y_m0"], "mol/mol", "y_H2O do gas sobre a salmoura m0", F, [v["y_m0"] for v in allv]),
        "y_sat": item(q["y_sat"], "mol/mol", "y_H2O do gas sobre a salmoura saturada em halita", F, [v["y_sat"] for v in allv]),
        "y_agua_pura": item(q["y_pura"], "mol/mol", "y_H2O do gas sobre agua pura", F, [v["y_pura"] for v in allv]),
        "a_w_m0": item(q["aw0"], "-", "ACT(H2O) da salmoura m0 sem CO2", F, [v["aw0"] for v in allv]),
        "a_w_sat": item(q["aw_sat"], "-", "ACT(H2O) na saturacao em halita sem CO2", F, [v["aw_sat"] for v in allv]),
        "m_CO2_m0": item(q["m_CO2"], "mol/kgw", "TOT(C(4)) com CO2(g) log10(P)", F, [v["m_CO2"] for v in allv]),
        "m_sat": item(q["m_sat"], "mol/kgw", "Halite 0 10 em agua pura, sem CO2", F, [v["m_sat"] for v in allv]),
        "m_sat_co2": item(q["m_sat_co2"], "mol/kgw", "Halite 0 10 + CO2(g)", F, [v["m_sat_co2"] for v in allv]),
        "W_res": item(q["W_res_seca"], "kgw por L de rocha", "phi0 s_wr / v_b0 (phi0 = 0.30, s_wr = 0.558)", F,
                      [v["W_res_seca"] for v in allv] + [v["W_res_co2"] for v in allv], "banda inclui v_bCO2"),
        "Ca_form": item(q["Ca_form_calcite_si-1.0"], "mol/kgw", "salmoura m0 + calcita + CO2(g) SI -1", F,
                        [v[f"Ca_form_calcite_si{s:+.1f}"] for v in allv for s in (-1.0, -2.0, -3.5)]),
        "ALK0": item(q["ALK0_calcite_si-1.0"], "eq/kgw", "ALK da salmoura de formacao (SI -1)", F,
                     [v[f"ALK0_calcite_si{s:+.1f}"] for v in allv for s in (-1.0, -2.0, -3.5)]),
        "Ca_eq": item(q["Ca_eq_calcite_si-1.0"], "mol/kgw", "formacao + calcita + CO2(g) log10(P)", F,
                      [v[f"Ca_eq_calcite_si{s:+.1f}"] for v in allv for s in (-1.0, -2.0, -3.5)]),
        "c_s": item(q["c_s_cr"], "vol. cristal/vol. salmoura", "m_sat V_hal / v_sat", F, band["c_s"]),
        "omega_0": item(q["omega0_cr"], "vol. cristal/vol. salmoura", "m0 V_hal / v_b0", F, band["omega_0"]),
        "c_g_aparente": item(q["c_g_ap"], "vol/vol salmoura", "(v_bCO2 - v_b0)/v_bCO2", F, band["c_g_aparente"]),
        "c_g_gas": item(q["c_g_gas_m0"], "vol gas/vol salmoura", "n_CO2 V_m,CO2(PR)/V_salmoura (gas umido sobre m0)", F,
                        band["c_g_gas"]),
        "c_g_gas_alt_Vw": item(c_g_gas_alt, "vol gas/vol salmoura", "como c_g_gas com V_m,CO2 = (GAS_VM - y V_w)/(1 - y) "
                               "(coerente com w_g = c_w fisico); so informacao, S1g usa c_g_gas", F, None,
                               f"{100 * (c_g_gas_alt / q['c_g_gas_m0'] - 1):+.2f} % contra c_g_gas"),
        "c_w_volume": item(q["c_w_vol_m0"], "vol agua liq./vol gas", "y V_w / V_m,gas", F, band["c_w_volume"],
                           f"forma exata c_w/(1-c_w) = [y/(1-y)] V_w/V_m,CO2 da {q['c_w_vol_exato_m0']:.6g}"),
        "c_w_massa": item(q["c_w_massa_m0"], "kg agua/kg gas", "y M_w/(y M_w + (1-y) M_CO2)", F, band["c_w_massa"]),
        "c_e_dCa_calcita": item(q["c_e_dCa_calcite_si-1.0"], "vol mineral/vol salmoura",
                                "(Ca_eq - Ca_form) V_cal / (SOLN_VOL/kgw)", F, band["c_e_dCa_calcita"]),
        "c_e_abs_calcita": item(q["c_e_abs_calcite_m0"], "vol mineral/vol salmoura", "Ca_eq V_cal/(SOLN_VOL/kgw), NaCl puro",
                                F, band["c_e_calcita_abs"], "limite superior (M3)"),
        "c_e_S3": item(CE["central"], "vol mineral/vol salmoura",
                       "(Ca_eq - Ca_form) V_cal / v_eq: Ca aberto, V_b = salmoura em equilibrio (CO2 + Ca); c_e de S3 e S3A", F,
                       [CE["banda"]["min"], CE["banda"]["max"]],
                       "banda = alternativas isoladas (base de volume, aberto/fechado, SI da formacao, banco, pressao); "
                       "detalhe em resultados/ce_fisico.json"),
        "fator_desagregacao_S3": {"um_sobre_gamma": DES["S3"]["fator_1_sobre_gamma"], "gamma_diss": GAMMA_AUTOR,
                                  "poro_criado_por_vol_salmoura": DES["S3"]["poro_criado_por_vol_salmoura"],
                                  "mineral_dissolvido_por_vol_salmoura": DES["S3"]["mineral_dissolvido_por_vol_salmoura"],
                                  "declarado_S0": DES["S0"]["declarado"], "classe": "E"},
        "f_star_V": item(q["f_star_V"], "-", "1 - omega_0/c_s (volume de salmoura evaporado no inicio da halita)", F,
                         todos(lambda v, db, p: [v["f_star_V"], v["f_star_V_co2"]])),
        "f_star_W": item(q["f_star_W"], "-", "1 - m0/m_sat (massa de agua)", F,
                         todos(lambda v, db, p: [v["f_star_W"], v["f_star_W_co2"]])),
        "fatores": {
            "Sa_para_mol_NaCl_por_m3_rocha": 1.0e6 / V_HALITA,
            "chi_aparente_para_mol_CO2_por_kgw": "n = chi v_b0 / (Vbar_CO2 (1 - chi))",
            "M_para_mol_mineral_por_kgw": "n = M v_b / (S_l V_mineral)  [M por volume poroso; M = c_eq S_l (kinetics.py:116); v_b em volume de salmoura por kgw]",
            "massa_NaCl": "w = 58.4428 m/(1000 + 58.4428 m)",
            "agua_evaporada_por_vol_gas": "c_w (volume) ou c_w_massa * rho_gas / rho_w (massa)",
            "CO2_kg_por_kg_agua_para_secar": 1.0 / q["c_w_massa_m0"],
        },
    }
    # piso de tolerancia = largura total relativa da banda (matriz: "a largura de cada banda vira a tolerancia
    # minima"); desvio unilateral maximo e meia largura sao informacao (revisao r2, ver LEIAME secao 9, item 12)
    mapa["piso_tolerancia_V05_V12"] = {k: b["largura_rel"] for k, b in bandas.items()}
    mapa["piso_tolerancia_V05_V12_definicao"] = ("largura total relativa (max - min)/central, adimensional; "
                                                  "maior que o maior desvio unilateral do central")
    mapa["piso_tolerancia_V05_V12_info"] = {k: {"desvio_unilateral_max_rel": b["desvio_unilateral_max_rel"],
                                                "desvio_inf_rel": b["desvio_inf_rel"],
                                                "desvio_sup_rel": b["desvio_sup_rel"],
                                                "meia_largura_rel": b["meia_largura_rel"]} for k, b in bandas.items()}
    mapa["piso_tolerancia_V05_V12"]["c_e_S3"] = CE["banda"]["largura_rel"]
    mapa["piso_tolerancia_V05_V12_info"]["c_e_S3"] = {"desvio_inf_rel": -CE["banda"]["rel_min"],
                                                      "desvio_sup_rel": CE["banda"]["rel_max"],
                                                      "desvio_unilateral_max_rel": max(-CE["banda"]["rel_min"], CE["banda"]["rel_max"]),
                                                      "meia_largura_rel": 0.5 * CE["banda"]["largura_rel"]}
    vc.grava(TESTE, "mapa_unidades", mapa, csv=False)
    conj_doc = {"_descricao": "Conjuntos de parametros da validacao (V01). Usar via comum.vcomum.conjuntos() / "
                "params_conjunto(). overrides = argumentos de Params.replace().",
                "_gerado_por": "V01_ancoras/compara.py", "_cenario": mapa["cenario"],
                "conjuntos": conj, "tabela_conversao": mapa, "bandas": bandas}
    with open(os.path.join(RES, "conjuntos.json"), "w") as fh:
        json.dump(vc._limpa(conj_doc), fh, indent=1, ensure_ascii=False)
    from saltfines import Params
    for k, c in conj.items():
        Params.legado().replace(**c["overrides"])          # valida cada conjunto (exigencias de Params)

    # ===================== 7. veredito ==========================================================
    V = vc.veredito
    nota_pior = f"pior campo {pior} em m = {mx[pior][1]}; " + ", ".join(f"{k} {v[0]:.1e}" for k, v in mx.items())
    V(TESTE, "rel_JSON", rel_json, 0.0, 1e-4, rel_json <= 1e-4, "none", criterio="<= 1e-4", grupo="ferramenta",
      nota=nota_pior + " (71 pontos, pitzer.dat)")
    V(TESTE, "dpH_max_caminho", dph_max, 0.0, 2e-3, dph_max <= 2e-3, "none", criterio="<= 2e-3 (absoluto)", grupo="ferramenta",
      nota=f"maximo em m = {dph_at}; cresce linearmente com m; relativo max {rel_pH_max:.2e}. Diferenca de FERRAMENTA "
           "(grupo ferramenta da matriz 2.7), fora das classes D/M/C/E; excede o criterio de 2e-3. Causa nao identificada; hipotese: versao do "
           "gerador/banco da tabela versionada x CLI 3.8.6 (so ha um pitzer.dat nesta maquina, a hipotese nao foi testada); "
           "o pH nao entra em nenhuma equacao do saltfines nem em mapeamento de V02-V12")
    V(TESTE, "dpH_aquifero", dph_m0, 0.0, 2e-3, dph_m0 <= 2e-3, "none", criterio="<= 2e-3 (absoluto)", grupo="ferramenta",
      nota=f"m0 = 2.5568 (interpolado nas duas tabelas); na saturacao dpH = {dph_sat:.2e}")
    V(TESTE, "suavidade_c_g_ap_CLI_vs_JSON", suav["degrau_abs"], None, None, None, "none", criterio="registrado", grupo="ferramenta",
      nota=f"degrau de c_g_ap (JSON - CLI) entre m = 1.3 e 1.4: {suav['degrau_json_menos_cli_m1p3_m1p4'][0]:+.2e} -> "
           f"{suav['degrau_json_menos_cli_m1p3_m1p4'][1]:+.2e}. Residuo rms de ajuste de grau 5 em 0.8 <= m <= 2.4: CLI "
           f"{suav['cli']:.1e}, JSON {suav['json']:.1e}; a serie do CLI e suave, a irregularidade (degrau ~1e-6 absoluto, "
           "~3e-5 relativo) esta na tabela versionada; nao afeta rel_JSON (max 5.1e-5)")
    V(TESTE, "e_msat", e_msat, 6.31791, 1e-4, e_msat <= 1e-4, "none", criterio="<= 1e-4", grupo="ferramenta",
      nota=f"m_sat CLI = {q['m_sat']:.6f} (Halite 0 10, sem CO2)")
    V(TESTE, "e_msat_co2", e_msat_co2, 6.1911, 1e-4, e_msat_co2 <= 1e-4, "none", criterio="<= 1e-4", grupo="ferramenta",
      nota=f"m_sat CLI com CO2 = {q['m_sat_co2']:.6f}")
    pb = {r["grandeza"]: r for r in ponte}
    r_ = pb["m_CO2 (A1, gas umido, 2 etapas)"]["rel"]
    V(TESTE, "ponte_m_CO2", r_, [0.003, 0.007], [0.003, 0.007], 0.003 <= r_ <= 0.007, "none",
      criterio="em [+0.3 %, +0.7 %]", nota="A1 caso 16 (60 C, 150 bar, 2 m) rerodado x CSV da bateria; vies sistematico de banco")
    for nome, chave in (("ponte_y_H2O", "y_H2O (A1)"), ("ponte_a_w", "a_w com CO2 (A1)"),
                        ("ponte_a_w_sem_CO2", "a_w sem CO2 (A1)"), ("ponte_m_sat", "m_sat sem CO2 (A2, 60 C, 150 bar)"),
                        ("ponte_m_sat_co2", "m_sat com CO2 (A2, 60 C, 150 bar)")):
        r_ = pb[chave]["rel"]
        V(TESTE, nome, r_, 0.0, 1e-3, abs(r_) <= 1e-3, "none", criterio="|.| <= 0.1 %",
          nota=f"local {pb[chave]['local']} x bateria {pb[chave]['bateria']}")
    for chave in ("m_CO2 EQUILIBRIUM_PHASES (m3_01 ponte)", "m_CO2 GAS_PHASE 1 etapa (m3_03 ponte)"):
        V(TESTE, "ponte_" + chave.split("(")[1].split()[0], pb[chave]["rel"], None, None, None, "none",
          criterio="registrado", nota=f"{chave}: entrada diferente da A1 (ponte M3), contra a A1 da bateria")
    esp = [("razao_c_s", "c_s", 1.749, "cristal, salmoura sem CO2"),
           ("razao_c_s_com_CO2", "c_s (com CO2)", 1.804, "cristal, halita + CO2 em equilibrio"),
           ("razao_omega_0", "omega_0", 1.996, "cristal, salmoura seca"),
           ("razao_c_g_aparente", "c_g_aparente", 6.08, "inchamento da salmoura"),
           ("razao_c_g_gas", "c_g_gas", 3.28, "volume de gas (conserva massa de CO2)"),
           ("razao_c_w_volume", "c_w_volume", 51.3, "y V_w/V_m"),
           ("razao_c_w_massa", "c_w_massa", 34.4, "fracao massica de agua no gas")]
    for nome, k, ref_, base in esp:
        r = rz[k]
        ok = abs(r["razao"] / ref_ - 1.0) <= TOL_RAZAO
        V(TESTE, nome, r["razao"], ref_, TOL_RAZAO, ok, "C", criterio=f"|r/{ref_} - 1| <= 0.5 %",
          nota=(f"{base}; banda da razao [{r['razao_min']:.4g}, {r['razao_max']:.4g}]; " if r["razao_min"] else f"{base}; ")
          + "classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2")
    for nome, k in (("razao_c_e_calcita_abs", "c_e_calcita_abs"), ("razao_c_e_dolomita_abs", "c_e_dolomita_abs")):
        rr = [decl["c_e"] / var[(db, p)][f"c_e_abs_{'calcite' if 'calcita' in k else 'dolomite'}_m0"] for (db, p) in var]
        ok = all(8.0 <= x <= 12.0 for x in rr)
        V(TESTE, nome, rz[k]["razao"], [8.0, 12.0], [8.0, 12.0], ok, "C", criterio="em [8, 12] (aquifero, 2 bancos x 2 pressoes)",
          nota=f"razoes por variante {[round(x, 3) for x in rr]}; na saturacao a razao sobe para "
               f"{decl['c_e'] / q['c_e_abs_' + ('calcite' if 'calcita' in k else 'dolomite') + '_saturada']:.3g}")
    V(TESTE, "razao_c_e_dCa_calcita", rz["c_e_dCa_calcita"]["razao"], None, None, None, "C", criterio="registrado",
      nota=f"c_e por Delta Ca = {q['c_e_dCa_calcite_si-1.0']:.4e} (SI -1); banda {bandas['c_e_dCa_calcita']['min']:.4e}-"
           f"{bandas['c_e_dCa_calcita']['max']:.4e}")
    V(TESTE, "razao_c_e_dCa_dolomita", rz["c_e_dCa_dolomita"]["razao"], None, None, None, "C", criterio="registrado",
      nota=f"c_e por Delta Ca (dolomita) = {q['c_e_dCa_dolomite_si-1.0']:.4e}")
    # --- S3 (decisao do autor): c_e fisico, banda e fator de desagregacao 1/gamma -------------------
    bC = CE["banda"]
    pe = bC["por_eixo"]
    V(TESTE, "S3_c_e_fisico", CE["central"], decl["c_e"], None, None, "C", conjunto="S3", criterio="registrado",
      nota=f"c_e = (Ca_eq - Ca_form) V_cal/V_b = ({CE['Ca_eq']:.6f} - {CE['Ca_form']:.6f}) x {V_CAL} / {CE['V_b_central']:.2f} "
           f"(Ca aberto, CO2(g) fixo; V_b = SOLN_VOL/kgw da salmoura em equilibrio, CO2 + Ca; formacao calcita SI -1; "
           f"pitzer.dat, 150 atm); razao declarado/fisico {CE['razao_declarado_fisico']:.2f}; gamma_diss = {GAMMA_AUTOR} mantido "
           "(leitura do autor, DECISAO_AUTOR_gamma_diss.md); base escolhida porque no saltfines o liquido S_l*phi inclui o CO2 "
           "dissolvido (omega = omega_0 (1 - c_g) no bifasico, M4)")
    V(TESTE, "S3_c_e_banda", [bC["min"], bC["max"]], CE["central"], bC["largura_rel"], None, "C", conjunto="S3",
      criterio="registrado",
      nota=f"banda de incerteza de c_e (alternativas isoladas do central; desvios {100 * bC['rel_min']:+.2f} % / "
           f"{100 * bC['rel_max']:+.2f} %, largura total {100 * bC['largura_rel']:.1f} %); por eixo: base de volume "
           f"{100 * pe['base']['rel_min']:+.2f} / {100 * pe['base']['rel_max']:+.2f} % (v_eq, v_bCO2, v_b0, v_form); aberto x fechado "
           f"{100 * pe['aberto_fechado']['rel_min']:+.2f} / {100 * pe['aberto_fechado']['rel_max']:+.2f} % (Ca fechado da coluna V06 "
           f"menos Ca_form, hibrido); SI da formacao {100 * pe['SI_formacao']['rel_min']:+.2f} / "
           f"{100 * pe['SI_formacao']['rel_max']:+.2f} %; banco e pressao {100 * pe['banco_pressao']['rel_min']:+.2f} / "
           f"{100 * pe['banco_pressao']['rel_max']:+.2f} %. Outras definicoes (sem subtrair Ca_form), "
           + ("dentro" if all(bC["min"] <= x["valor"] <= bC["max"] for x in CE["estendidas"]) else "fora de")
           + " da banda: " + "; ".join(f"{x['nome']} {x['valor']:.5g} ({100 * x['rel']:+.1f} %)" for x in CE["estendidas"]))
    d3 = DES["S3"]
    V(TESTE, "S3_fator_desagregacao_1_sobre_gamma", d3["fator_1_sobre_gamma"], 1.0, None, None, "E", conjunto="S3",
      criterio="registrado",
      nota=f"hipotese de modelo (Wang et al. 2022) fora do alcance do PHREEQC, que so fixa o volume de mineral dissolvido: "
           f"poro criado por volume de salmoura c_eq/gamma = {d3['poro_criado_por_vol_salmoura']:.5f} contra mineral dissolvido "
           f"c_eq = {d3['mineral_dissolvido_por_vol_salmoura']:.7f} (fator 1/gamma = {d3['fator_1_sobre_gamma']:.2f}; volume "
           f"nao dissolvido, origem dos finos, {d3['nao_dissolvido_por_vol_salmoura']:.5f}); em S0 (c_e = 0.015) o poro criado "
           f"seria {DES['S0']['poro_criado_por_vol_salmoura']:.4f}; em S3A (gamma = 1) o fator vale 1. Reportar como "
           "hipotese estrutural, nao como erro de calibracao")
    V(TESTE, "S3_vf_v_RH_previsto", d3["vf_v_RH"], None, None, None, "none", conjunto="S3", criterio="registrado",
      nota=f"ALGEBRICO (sem simulacao): v_f/v = dc/(n + dc), dc = c_e (c_inlet = c_g), n = gamma D_max/phi0 = {d3['n_carbonato']:.4f} "
           f"(D_max = (1.05 - 1) 0.30 = {d3['D_max']:.3f}); extremos da banda de c_e: "
           f"{bC['min'] / (d3['n_carbonato'] + bC['min']):.4f} / {bC['max'] / (d3['n_carbonato'] + bC['max']):.4f}; sem "
           "acoplamento C-phi (V06 achado 1). Referencia para V06/V12, nao e correspondencia com o PHREEQC (a coluna C2 usa "
           "5 % vol de calcita)")
    for k, b in bandas.items():
        V(TESTE, "banda_" + k, [b["min"], b["max"]], b["central"], b["largura_rel"], None, "none", criterio="registrado",
          nota=f"piso de tolerancia de V05-V12 = largura total relativa {100 * b['largura_rel']:.2f} % "
               f"(desvios do central: {-100 * b['desvio_inf_rel']:+.2f} % / {100 * b['desvio_sup_rel']:+.2f} %; "
               f"meia largura {100 * b['meia_largura_rel']:.2f} %, so informativa); {b['dimensoes']}")
    V(TESTE, "f_star_V", q["f_star_V"], 1 - decl["omega_0"] / decl["c_s"], None, None, "C", criterio="registrado",
      nota=f"declarado {1 - decl['omega_0'] / decl['c_s']:.3f} x fisico {q['f_star_V']:.4f}; com CO2 {q['f_star_V_co2']:.4f}; "
           "S1 reproduz o fisico por construcao")
    V(TESTE, "f_star_W", q["f_star_W"], 1 - decl["omega_0"] / decl["c_s"], None, None, "E", criterio="registrado",
      nota=f"base de massa de agua: {q['f_star_W']:.4f} (com CO2 {q['f_star_W_co2']:.4f}); o saltfines evapora volume "
           "de salmoura, nao massa de agua (estrutural)")
    for ramo in ("seco", "com_co2"):
        for k in ("f_V_grade", "f_W_grade"):
            d = d_fs[(ramo, k)]
            V(TESTE, f"refino_{k}_{ramo}", d, 0.0, 1e-4, d < 1e-4, "D", criterio="< 1e-4 (dm 0.1 -> 0.025)",
              nota=f"{onset['v01_caminho_dm0p100'][ramo][k]:.6f} -> {onset['v01_caminho_dm0p025'][ramo][k]:.6f}; "
                   f"exato {onset['v01_caminho_dm0p025'][ramo][k.replace('grade', 'exato')]:.6f}")
    V(TESTE, "variacao_c_g_caminho", var_cg, None, None, None, "E", criterio="registrado",
      nota=f"c_g aparente {q['c_g_ap']:.5f} (aquifero) -> {q['c_g_ap_sat']:.5f} (saturacao); "
           f"base gas {q['c_g_gas_m0']:.5f} -> {q['c_g_gas_sat']:.5f} ({100 * var_cg_gas:.1f} %)")
    V(TESTE, "variacao_c_w_caminho", var_cw, None, None, None, "E", criterio="registrado",
      nota=f"c_w {q['c_w_vol_m0']:.6f} -> {q['c_w_vol_sat']:.6f}; y ~ a_w nos pontos diretos: desvio "
           f"{100 * y_fech['m0']:+.2f} % (m0), {100 * y_fech['sat']:+.2f} % (sat)")
    V(TESTE, "variacao_c_s_com_CO2", var_cs, None, None, None, "E", criterio="registrado",
      nota=f"c_s {q['c_s_cr']:.5f} (sem CO2) -> {q['c_s_cr_co2']:.5f} (com CO2)")
    V(TESTE, "conjuntos_vs_matriz", max(c.get("desvio_rel_max_matriz", 0.0) for c in conj.values()), 0.0, 5e-3,
      max(c.get("desvio_rel_max_matriz", 0.0) for c in conj.values()) <= 5e-3, "none", criterio="<= 0.5 %",
      nota="; ".join(f"{k} {c['desvio_rel_max_matriz']:.1e}" for k, c in conj.items() if "desvio_rel_max_matriz" in c))
    V(TESTE, "auditoria_cli_vs_versionada", max(rel(sf["correcoes_cli386"][k], sf["correcoes_versionada"][k])
                                                 for k in sf["correcoes_versionada"]), 0.0, 1e-4,
      max(rel(sf["correcoes_cli386"][k], sf["correcoes_versionada"][k]) for k in sf["correcoes_versionada"]) <= 1e-4,
      "none", criterio="<= 1e-4", nota="unit_audit().corrections() com a tabela versionada x com a tabela CLI 3.8.6")
    V(TESTE, "flash_identity", sf["flash_identity_err"], 0.0, None, None, "none", criterio="registrado",
      nota="verificacao_numerica/facts.json, kinetic.flash_identity_err (resultado armazenado)")
    V(TESTE, "selftest_harness", st["returncode"], 0, None, st["returncode"] == 0, "none", criterio="codigo de saida 0",
      nota=f"5 assercoes, {st['tempo_s']} s")

    # ===================== 8. figuras ===========================================================
    m = np.array([l["m"] for l in linhas_cj])
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    rot = {"rho": "density", "a_w": "water activity", "m_CO2": "dissolved CO$_2$", "c_g_ap": "c$_g$ (apparent)",
           "omega_cr": r"$\omega$ (crystal)"}
    for k, c in zip(campos, pal):
        y = np.array([l[f"rel_{k}"] if l[f"rel_{k}"] else np.nan for l in linhas_cj])
        ax[0].semilogy(m, np.maximum(y, 1e-12), "o-", ms=2.5, color=c, label=rot[k])
    ax[0].axhline(1e-4, color="k", ls="--", lw=1, label="criterion 1e-4")
    ax[0].set_xlabel("NaCl molality (mol/kgw)")
    ax[0].set_ylabel("|CLI 3.8.6 - JSON| / |JSON|")
    ax[0].set_title("(a) package table reproduced by PHREEQC CLI (pitzer.dat)")
    ax[0].legend(ncol=2)
    ax[1].plot(m, [l["dpH"] for l in linhas_cj], "o-", ms=2.5, color=pal[1], label="|pH$_{CLI}$ - pH$_{JSON}$|")
    ax[1].axhline(2e-3, color="k", ls="--", lw=1, label="criterion 2e-3")
    ax[1].axvline(M0, color="0.5", ls=":", lw=1)
    ax[1].text(M0, 0.9 * dph_max, " aquifer brine", color="0.4", fontsize=8)
    ax[1].set_xlabel("NaCl molality (mol/kgw)")
    ax[1].set_ylabel("absolute pH difference")
    ax[1].set_title("(b) pH of the CO$_2$-saturated brine")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_cli_vs_json.png"))
    plt.close(fig)

    tab = caminhos["v01_caminho_dm0p025"]
    ms = np.array([t["m_seco"] for t in tab])
    mc = np.array([t["m_com"] for t in tab])
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    ax[0].plot(ms, [t["omega_cr_seco"] for t in tab], "-", color=pal[0], label="CO$_2$-free brine")
    ax[0].plot(mc, [t["omega_cr_com"] for t in tab], "--", color=pal[1], label="CO$_2$-saturated brine")
    ax[0].axhline(q["c_s_cr"], color=pal[0], lw=0.8, ls=":")
    ax[0].axhline(q["c_s_cr_co2"], color=pal[1], lw=0.8, ls=":")
    ax[0].set_xlabel("NaCl molality (mol/kgw)")
    ax[0].set_ylabel(r"$\omega$ (crystal volume / brine volume)")
    ax[0].set_title(f"(a) salt; declared S0: $\\omega_0$ = {decl['omega_0']}, $c_s$ = {decl['c_s']}")
    ax[0].legend()
    sel = [t for t in tab if t["c_g_ap"] is not None]
    ax[1].plot([t["m_seco"] for t in sel], [t["c_g_ap"] for t in sel], "-", color=pal[2], label="apparent (swelling)")
    ax[1].plot(mc, [t["c_g_gas"] for t in tab], "--", color=pal[3], label="gas volume (CO$_2$ mass)")
    ax[1].set_xlabel("NaCl molality (mol/kgw)")
    ax[1].set_ylabel("$c_g$ (volume / brine volume)")
    ax[1].set_title(f"(b) dissolved CO$_2$; declared S0: $c_g$ = {decl['c_g']}")
    ax[1].legend()
    ax[2].plot(ms, 1e3 * np.array([t["c_w_aw"] for t in tab]), "-", color=pal[4], label=r"$y_0\,a_w\,V_w/V_m$")
    ax[2].plot([0.0, M0, q["m_sat"]], 1e3 * np.array([q["c_w_vol_pura"], q["c_w_vol_m0"], q["c_w_vol_sat"]]), "o",
               color="k", ms=4, label="direct GAS_PHASE")
    ax[2].set_xlabel("NaCl molality (mol/kgw)")
    ax[2].set_ylabel("$c_w$ x 10$^3$ (liquid water vol. / gas vol.)")
    ax[2].set_title(f"(c) water in gas; declared S0: $c_w$ = {decl['c_w']}")
    ax[2].legend()
    for a in ax:
        a.axvline(M0, color="0.6", lw=0.8, ls=":")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_caminho_evaporacao.png"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    ordem = ["c_s", "omega_0", "c_g_aparente", "c_g_gas", "c_w_volume", "c_w_massa", "c_e_calcita_abs",
             "c_e_dolomita_abs", "c_e_dCa_calcita", "c_e_dCa_dolomita"]
    rotulo = {"c_s": "$c_s$ (crystal)", "omega_0": r"$\omega_0$ (crystal)", "c_g_aparente": "$c_g$ apparent",
              "c_g_gas": "$c_g$ gas volume", "c_w_volume": "$c_w$ volume", "c_w_massa": "$c_w$ mass",
              "c_e_calcita_abs": "$c_e$ calcite (abs. Ca)", "c_e_dolomita_abs": "$c_e$ dolomite (abs. Ca)",
              "c_e_dCa_calcita": r"$c_e$ calcite ($\Delta$Ca)", "c_e_dCa_dolomita": r"$c_e$ dolomite ($\Delta$Ca)"}
    refs = {"c_s": [1.749, 1.804], "omega_0": [1.996], "c_g_aparente": [6.08], "c_g_gas": [3.28], "c_w_volume": [51.3],
            "c_w_massa": [34.4], "c_e_calcita_abs": [8, 12], "c_e_dolomita_abs": [8, 12]}
    for i, k in enumerate(ordem):
        r = rz[k]
        ax.plot([r["razao_min"], r["razao_max"]], [i, i], "-", color=pal[0], lw=5, alpha=0.45, solid_capstyle="butt")
        ax.plot(r["razao"], i, "o", color=pal[0], ms=5)
        for x in refs.get(k, []):
            ax.plot(x, i, "|", color=pal[1], ms=12, mew=2)
    ax.plot([], [], "-", color=pal[0], lw=5, alpha=0.45, label="uncertainty band")
    ax.plot([], [], "o", color=pal[0], label="central (pitzer.dat, 150 atm, aquifer)")
    ax.plot([], [], "|", color=pal[1], ms=12, mew=2, label="expected value (matrix)")
    ax.axvline(1.0, color="k", lw=0.8)
    ax.set_xscale("log")
    ax.set_yticks(range(len(ordem)))
    ax.set_yticklabels([rotulo[k] for k in ordem])
    ax.invert_yaxis()
    ax.set_xlabel("declared (S0) / physical")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.14), ncol=3, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_razoes_bandas.png"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    mk = {"seco": "o", "com_co2": "s"}
    for ramo in ("seco", "com_co2"):
        for k, c in (("f_V", pal[0]), ("f_W", pal[1])):
            dm = [onset[n][ramo]["dm_local"] for n in onset]
            er = [abs(onset[n][ramo][k + "_grade"] - onset[n][ramo][k + "_exato"]) for n in onset]
            o = np.argsort(dm)
            ax.loglog(np.array(dm)[o], np.maximum(np.array(er)[o], 1e-12), mk[ramo], color=c, mfc="none" if k == "f_W" else c,
                      label=f"{'$f^*_V$' if k == 'f_V' else '$f^*_W$'}, {'CO$_2$-free' if ramo == 'seco' else 'with CO$_2$'}")
    ax.axhline(1e-4, color="k", ls="--", lw=1, label="1e-4")
    ax.set_xlabel("local molality step at onset (mol/kgw)")
    ax.set_ylabel("|grid estimate - exact onset|")
    ax.set_title("halite onset: grid estimate (dm = 0.1, 101 steps, 0.025)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_fstar_refino.png"))
    plt.close(fig)

    # resumo para o terminal
    print(f"rel_JSON = {rel_json:.2e} ({pior}); dpH max = {dph_max:.2e} (m={dph_at}); dpH m0 = {dph_m0:.2e}; "
          f"e_msat = {e_msat:.2e}; e_msat_co2 = {e_msat_co2:.2e}")
    for r in ponte:
        print(f"  ponte {r['grandeza']:45s} {r['local']:.6g} / {r['bateria']:.6g} - 1 = {100 * r['rel']:+.3f} %")
    for r in razoes:
        print(f"  razao {r['constante']:18s} {r['razao']:.4f}  fisico {r['fisico_central']:.6g}")
    for k, v in d_fs.items():
        print("  refino", k, f"{v:.2e}")
    tabela = vc.tabela_veredito_md(TESTE)
    print(tabela)
    # tabela de veredito no LEIAME.md, entre os marcadores (gerada de resultados/veredito.json)
    lp = os.path.join(AQUI, "LEIAME.md")
    if os.path.exists(lp):
        txt = open(lp, encoding="utf-8").read()
        a, b = "<!-- VEREDITO:INICIO -->", "<!-- VEREDITO:FIM -->"
        if a in txt and b in txt:
            txt = txt[:txt.index(a) + len(a)] + "\n" + tabela + txt[txt.index(b):]
            open(lp, "w", encoding="utf-8").write(txt)
            print("LEIAME.md: tabela de veredito atualizada")


if __name__ == "__main__":
    main()
