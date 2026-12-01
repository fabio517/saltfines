# -*- coding: utf-8 -*-
"""Dados termodinamicos para as figuras de aplicabilidade dos fechamentos (resultados_gerais/termo/).

Duas varreduras novas do PHREEQC 3.8.6 (CLI), sempre na salinidade do saltfines (NaCl 2.5568 mol/kgw):

1. Janela de temperatura e pressao (termo_TP.csv). Para T = 35, 50, 65, 80, 100 C e P = 75, 100, 150, 200, 250,
   300 bar, gera o mesmo arquivo de ancoras do V01 (V01_ancoras/gera_pqi.py::ancoras, com o T global trocado em
   tempo de execucao) e deriva os fechamentos com a mesma funcao do V01 (V01_ancoras/compara.py::deriva). As
   definicoes de c_s, omega_0, c_g (aparente e em volume de gas), c_w e c_e sao portanto as do V01, sem
   reimplementacao. pitzer.dat.

2. Equilibrio da calcita contra o CO2 dissolvido, em lote fechado (termo_carbonato.csv), a 50 C e 150 atm. O
   CO2 entra por REACTION (sem fase gasosa), em fracoes x da quantidade que satura a salmoura sem Ca a 150 atm, e
   a calcita equilibra. Tres variantes por x: (form) salmoura de formacao do V01 (calcita + CO2(g) SI -1), que e a
   base de c_e no conjunto S3 (Delta Ca acima da formacao); (livre) salmoura sem Ca, a convencao do lote de
   linearidade do V06; (ref) salmoura sem Ca e sem calcita, que confere x. x e a grandeza chi/c_g do saltfines.
   pitzer.dat e, como sensibilidade rotulada, phreeqc.dat (cada banco com a propria quantidade de saturacao).

Nada do pacote saltfines, da bateria ou dos resultados dos testes e alterado: os .pqi e as saidas ficam em
resultados_gerais/termo/. Uso:
    OMP_NUM_THREADS=1 python3 comum/termo_dados.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import datetime
import importlib.util
import json
import math
import os
import platform
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

SAIDA = os.path.join(RAIZ, "resultados_gerais", "termo")
PQI = os.path.join(SAIDA, "pqi")
BRUTO = os.path.join(SAIDA, "saida_phreeqc")

T_GRADE = (35.0, 50.0, 65.0, 80.0, 100.0)               # C
P_GRADE_BAR = (75.0, 100.0, 150.0, 200.0, 250.0, 300.0)  # bar (convertidos para atm na entrada do PHREEQC)
ATM_POR_BAR = 1.0 / 1.01325
X_GRADE = sorted(set([round(v, 6) for v in np.logspace(-3, 0, 31)] + [0.07, 0.25, 0.5]))
V_CAL = 36.9                                            # cm3/mol, -Vm da calcita (pitzer.dat e phreeqc.dat)


def carrega(nome, caminho):
    spec = importlib.util.spec_from_file_location(nome, caminho)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gp = carrega("v01_gera_pqi", os.path.join(RAIZ, "V01_ancoras", "gera_pqi.py"))
v01 = carrega("v01_compara", os.path.join(RAIZ, "V01_ancoras", "compara.py"))
V_HAL = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "mapa_unidades.json")))["dados"]["V_hal"]["valor"]


def meta(extra=None):
    m = {"data": datetime.datetime.now().isoformat(timespec="seconds"), "script": os.path.abspath(__file__),
         "host": platform.node(), "phreeqc_versao": vc.versao_phreeqc(),
         "db_md5": {db: vc.md5(os.path.join(vc.DB_DIR, db)) for db in ("pitzer.dat", "phreeqc.dat")}}
    if extra:
        m.update(extra)
    return m


def grava_csv(caminho, linhas):
    cols = []
    for r in linhas:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(caminho, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in linhas:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})


def rotula(r, mapa):
    linhas = []
    for tab in r["tabelas"].values():
        for row in tab:
            row = dict(row)
            if "sim" in row and isinstance(row["sim"], float):
                row["bloco"] = mapa.get(int(row["sim"]), "")
            linhas.append(row)
    return linhas


# ---------------------------------------------------------------------------------------------------------------
# 1. Janela de temperatura e pressao (ancoras do V01 em cada ponto)
# ---------------------------------------------------------------------------------------------------------------
CAMPOS_TP = ["m_CO2", "aw0", "y_m0", "Vm_mix_m0", "Vm_CO2_m0", "V_w", "v_b0", "v_bCO2", "m_sat", "m_sat_co2",
             "c_s_cr", "c_s_cr_co2", "omega0_cr", "c_g_ap", "c_g_gas_m0", "c_w_vol_m0", "c_w_massa_m0",
             "c_e_dCa_calcite_si-1.0", "c_e_abs_calcite_m0", "Ca_eq_calcite_si-1.0", "Ca_form_calcite_si-1.0",
             "f_star_V", "f_star_W"]


def janela_TP():
    gp.PQI = PQI
    linhas = []
    for T in T_GRADE:
        for pb in P_GRADE_BAR:
            p = pb * ATM_POR_BAR
            gp.T = T
            nome = f"termo_TP_T{T:g}C_P{pb:g}bar"
            a = gp.ancoras("pitzer.dat", p, nome)
            arq = a.grava()
            linha = {"T_C": T, "P_bar": pb, "P_atm": p}
            try:
                r = vc.run_pqi(arq, "pitzer.dat", destino=BRUTO)
                q = v01.deriva(rotula(r, a.mapa), V_HAL)
                linha.update({k: q[k] for k in CAMPOS_TP})
                linha["n_warning"] = r["meta"]["n_warning"]
                linha["status"] = "ok"
            except Exception as exc:                       # registra e segue; a figura mostra so os pontos ok
                linha["status"] = f"erro: {exc}"[:300]
            linhas.append(linha)
            print(f"T = {T:5.1f} C, P = {pb:5.0f} bar: {linha['status']}"
                  + (f"  c_w = {linha['c_w_vol_m0']:.5f}  c_g,ap = {linha['c_g_ap']:.5f}"
                     f"  c_s = {linha['c_s_cr_co2']:.5f}  c_e = {linha['c_e_dCa_calcite_si-1.0']:.6f}"
                     if linha["status"] == "ok" else ""))
    gp.T = 50.0
    return linhas


# ---------------------------------------------------------------------------------------------------------------
# 2. Calcita contra o CO2 dissolvido, lote fechado, 50 C e 150 atm
# ---------------------------------------------------------------------------------------------------------------
def n_saturacao(db):
    """CO2 dissolvido (mol/kgw) na salmoura m0 sem Ca a 50 C e 150 atm, das ancoras armazenadas do V01."""
    nome = "phreeqc_v01_ancoras_50C_150atm" if db == "pitzer.dat" else "phreeqc_v01_ancoras_phreeqcdat_50C_150atm"
    rows = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", nome + ".json")))["dados"]
    return v01.deriva(rows, V_HAL)


def entrada_carbonato(db, n_sat):
    gp.T = 50.0
    a = gp.Arquivo(f"termo_carbonato_{db[:-4]}", f"Calcita contra CO2 dissolvido em lote fechado, 50 C, 150 atm, {db}",
                   db)
    p = 150.0
    a.bloco("formacao", gp.sol(1, gp.M0, p) + "EQUILIBRIUM_PHASES 1\n Calcite 0 10\n CO2(g) -1.00 10\nSAVE solution 20\n")
    a.bloco("salmoura_sem_ca", gp.sol(30, gp.M0, p))   # SAVE nao grava solucao inicial: define a 30 direto
    mapa_x = {}
    for k, x in enumerate(X_GRADE):
        n = x * n_sat
        reac = f"REACTION 1\n CO2 1\n {n:.10f} moles\n"
        for var, sol in (("form", 20), ("livre", 30)):
            a.bloco(f"{var}_{k}", f"USE solution {sol}\n" + reac + "EQUILIBRIUM_PHASES 1\n Calcite 0 10\n")
        a.bloco(f"ref_{k}", "USE solution 30\n" + reac)
        mapa_x[k] = x
    return a, mapa_x


def carbonato():
    linhas, resumo = [], {}
    gp.PQI = PQI
    for db in ("pitzer.dat", "phreeqc.dat"):
        q = n_saturacao(db)
        n_sat = q["m_CO2"]
        a, mapa_x = entrada_carbonato(db, n_sat)
        arq = a.grava()
        r = vc.run_pqi(arq, db, destino=BRUTO)
        rows = rotula(r, a.mapa)
        R = {}
        for row in rows:
            if row.get("state") == "react" or row.get("bloco") in ("salmoura_sem_ca",):
                R.setdefault(row["bloco"], []).append(row)
        form = [x for x in rows if x.get("bloco") == "formacao" and x.get("state") == "react"][0]
        ca_form = form["ca"]
        for k, x in mapa_x.items():
            f_ = [x_ for x_ in R[f"form_{k}"] if x_["state"] == "react"][0]
            l_ = [x_ for x_ in R[f"livre_{k}"] if x_["state"] == "react"][0]
            r_ = [x_ for x_ in R[f"ref_{k}"] if x_["state"] == "react"][0]
            v_f = f_["vol"] * 1000.0 / f_["mw"]
            v_l = l_["vol"] * 1000.0 / l_["mw"]
            linhas.append({
                "db": db, "x": x, "n_CO2_adicionado": x * n_sat, "n_sat": n_sat,
                "c4_ref": r_["c4"], "x_conferido": r_["c4"] / n_sat,
                "Ca_form_inicial": ca_form, "Ca_form": f_["ca"], "dCa_form": f_["ca"] - ca_form,
                "c_eq_form": (f_["ca"] - ca_form) * V_CAL / v_f, "pH_form": f_["ph"],
                "Ca_livre": l_["ca"], "c_eq_livre": l_["ca"] * V_CAL / v_l, "pH_livre": l_["ph"],
                "si_co2_form": f_["si_co2"],
            })
        resumo[db] = {"n_sat": n_sat, "Ca_form": ca_form, "n_warning": r["meta"]["n_warning"],
                      "c_e_dCa_V01": q.get("c_e_dCa_calcite_si-1.0"), "Ca_eq_V01_aberto": q.get("Ca_eq_calcite_si-1.0")}
        print(f"carbonato {db}: n_sat = {n_sat:.6f} mol/kgw, Ca_form = {ca_form:.6f}, {len(mapa_x)} fracoes")
    return linhas, resumo


def main():
    os.makedirs(PQI, exist_ok=True)
    os.makedirs(BRUTO, exist_ok=True)
    tp = janela_TP()
    grava_csv(os.path.join(SAIDA, "termo_TP.csv"), tp)
    json.dump({"meta": meta({"descricao": "fechamentos do V01 (compara.deriva) em T x P, NaCl 2.5568 mol/kgw, pitzer.dat",
                             "T_C": T_GRADE, "P_bar": P_GRADE_BAR, "V_hal": V_HAL}), "dados": tp},
              open(os.path.join(SAIDA, "termo_TP.json"), "w"), indent=1, ensure_ascii=False, default=float)
    ca, resumo = carbonato()
    grava_csv(os.path.join(SAIDA, "termo_carbonato.csv"), ca)
    json.dump({"meta": meta({"descricao": "calcita x CO2 dissolvido, lote fechado (REACTION CO2), 50 C, 150 atm",
                             "x": "fracao da quantidade de CO2 que satura a salmoura sem Ca a 150 atm (chi/c_g)",
                             "V_cal": V_CAL, "resumo": resumo}), "dados": ca},
              open(os.path.join(SAIDA, "termo_carbonato.json"), "w"), indent=1, ensure_ascii=False, default=float)

    # conferencias contra os resultados armazenados (interrompem se nao baterem)
    base = [r for r in tp if r["T_C"] == 50.0 and r["P_bar"] == 150.0][0]
    ref = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "mapa_unidades.json")))["dados"]
    print(f"50 C/150 bar (= 148.04 atm): c_w = {base['c_w_vol_m0']:.6f}, c_g,ap = {base['c_g_ap']:.6f}; "
          f"V01 a 150 atm: c_w = {ref['c_w_volume']['valor']:.6f}, c_g,ap = {ref['c_g_aparente']['valor']:.6f}")
    v06 = {0.07: 0.01687241251689, 0.25: 0.02681987731913, 0.5: 0.03318523350287, 1.0: 0.03950976491806}
    for x, ca_v06 in v06.items():
        lin = [r for r in ca if r["db"] == "pitzer.dat" and abs(r["x"] - x) < 1e-9][0]
        assert math.isclose(lin["Ca_livre"], ca_v06, rel_tol=1e-6), (x, lin["Ca_livre"], ca_v06)
    um = [r for r in ca if r["db"] == "pitzer.dat" and r["x"] == 1.0][0]
    print(f"lote fechado, x = 1: c_eq(form) = {um['c_eq_form']:.7f} (V01 aberto: {ref['c_e_dCa_calcita']['valor']:.7f}); "
          f"Ca livre reproduz o lote do V06 nas quatro fracoes")


if __name__ == "__main__":
    main()
