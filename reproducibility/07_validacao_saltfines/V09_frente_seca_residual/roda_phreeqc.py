# -*- coding: utf-8 -*-
"""V09 - lado PHREEQC: D3 a 50 C / 150 atm (cadeia de pacotes de CO2 seco por salmoura residual imovel).

Uso:
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V09_frente_seca_residual
    python3 roda_phreeqc.py [--sem-gera]   # --sem-gera reaproveita os .pqi ja gerados

Etapas:
  1. gera_d3_50C.py (3 variantes: base = 10 celulas dn 200; dn100 = dn a metade; n15 = 15 celulas).
  2. copia o D3 da bateria para pqi/ trocando SO a linha DATABASE (ponte) e confere ASCII com checar_pqi.py.
  3. roda cada .pqi de uma vez com vcomum.run_pqi (pitzer.dat 3.8.6) e confere que reproduz as linhas do laco
     de geracao (diferenca maxima de W e de halita).
  4. extrai por celula: CO2 acumulado na aposentadoria (W < 2 g), n_int entre aposentadorias sucessivas,
     delta_PQ = 1 - W_{i+1}/W0 no pacote em que a celula i se aposenta, halita final, balanco global de agua.
Saidas (resultados/): pq_<tag>.json/.csv (tabela completa de SELECTED_OUTPUT), pq_resumo_<tag>.json,
    pq_ponte_bateria.json, pq_checagem_pqi.json, saida_phreeqc/ (.pqo e .sel).
Nenhum Params e nenhum patch (so PHREEQC).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import re
import subprocess
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
RES = os.path.join(AQUI, "resultados")
SAIDA = os.path.join(RES, "saida_phreeqc")
TESTE = "V09"
MW = 0.0180153
M_CO2 = 0.0440095
WRET = 2e-3
Y0_ANCORA = json.load(open(RAIZ + "/V01_ancoras/resultados/ancoras.json"))["dados"]["pitzer_150atm"]["y_m0"]
BATERIA_D3 = (RP.CCS_STR + "/04_dryout_1D_mecanismos/D3_adveccao_gas_CO2.pqi")
VARIANTES = {"base": ["--tag", "base"],
             "dn100": ["--tag", "dn100", "--dnmax", "100", "--frac", "0.1"],
             "n15": ["--tag", "n15", "--ncel", "15"]}


def arquivo_pqi(tag):
    return os.path.join(PQI, "v09_D3_50C_150atm" + ("" if tag == "base" else "_" + tag) + ".pqi")


def copia_bateria():
    """Copia o D3 da bateria; so a linha DATABASE muda (para o caminho do banco desta maquina)."""
    raw = open(BATERIA_D3, "rb").read().decode("ascii")
    linhas = raw.splitlines(keepends=True)
    assert linhas[0].startswith("DATABASE"), linhas[0]
    fim = linhas[0][len(linhas[0].rstrip("\r\n")):]
    linhas[0] = "DATABASE " + vc.DB_PITZER + fim
    dst = os.path.join(PQI, "D3_bateria_adveccao_gas_CO2.pqi")
    open(dst, "wb").write("".join(linhas).encode("ascii"))
    return dst


def resumo(tab, ncel, tag):
    """Metricas da cadeia a partir da tabela de SELECTED_OUTPUT (lista de dicts)."""
    pk = np.array([r["pacote"] for r in tab], int)
    q = np.array([r["CO2_acum_mol"] for r in tab])
    ce = np.array([r["celula"] for r in tab], int)
    W = np.array([r["W_kgw"] for r in tab])
    hal = np.array([r["halita_mol"] for r in tab])
    y = np.array([r["yH2O_saida"] for r in tab])
    nh2o = np.array([r["nH2O_gas"] for r in tab])
    na = np.array([r["Na_molal"] for r in tab])
    aw = np.array([r["aw"] for r in tab])
    W0 = 1.0
    ret = {}
    for i in range(1, ncel + 1):
        m = (ce == i) & (W < WRET)
        if m.any():
            j = np.nonzero(m)[0][0]
            ret[i] = dict(pacote=int(pk[j]), CO2_mol=float(q[j]))
    nret = sorted(ret)
    inter = [ret[i + 1]["CO2_mol"] - ret[i]["CO2_mol"] for i in nret if (i + 1) in ret]
    delta = {}
    for i in nret:
        if i + 1 <= ncel:
            mm = (ce == i + 1) & (pk == ret[i]["pacote"])
            delta[i] = float(1.0 - W[mm][0] / W0)
    ultimo = {i: np.nonzero(ce == i)[0][-1] for i in range(1, ncel + 1)}
    W_fin = {i: float(W[ultimo[i]]) for i in ultimo}
    hal_fin = {i: float(hal[ultimo[i]]) for i in ultimo}
    # y0: gas em equilibrio com a salmoura inicial (celula mais a jusante, 1o pacote)
    y0_cadeia = float(y[(ce == ncel) & (pk == 1)][0])      # y_H2O impresso para a ultima celula no pacote 1
    y0_c1 = float(y[(ce == 1) & (pk == 1)][0])
    y0 = y0_cadeia if tag == "bateria" else Y0_ANCORA       # bateria: 60 C, 2 m (ancora de 50 C nao se aplica)
    # y_H2O da salmoura m0 saturada em CO2 (V01, ancoras.json)
    n_an = (W0 / MW) * (1 - y0) / y0
    n_an_cadeia = (W0 / MW) * (1 - y0_cadeia) / y0_cadeia
    # y no inicio da halita (celula 3, onde o regime ja se estabeleceu) e razao y_sat/y0
    c = 3 if ncel >= 3 else 1
    mh = (ce == c) & (hal > 0)
    jh = np.nonzero(mh)[0][0]
    y_sat = float(y[jh])
    # balanco global de agua: agua perdida pelas celulas = H2O(g) que saiu pela ultima celula
    ult_cel = ncel
    h2o_saiu = float(np.sum(nh2o[ce == ult_cel]))
    h2o_perdida = float(sum((W0 - W_fin[i]) / MW for i in W_fin))
    w0_real = [float(W[(ce == i) & (pk == 1)][0]) for i in (1, ncel)]
    out = dict(tag=tag, ncel=ncel, n_pacotes=int(pk.max()), CO2_total_mol=float(q.max()), W0_kg=W0,
               W_1o_pacote_celulas_1_e_ultima=w0_real,
               aposentadorias={str(i): v for i, v in ret.items()}, n_int_mol=inter,
               n_int_medio_mol=float(np.mean(inter)), n_int_analitico_mol=n_an, y0=y0, y0_cadeia_ultima_celula_pacote1=y0_cadeia, y0_celula1=y0_c1,
               n_int_analitico_com_y0_da_cadeia_mol=n_an_cadeia,
               n_int_sobre_analitico_menos_1=float(np.mean(inter) / n_an - 1),
               n_int_sobre_analitico_menos_1_por_intervalo=[float(v / n_an - 1) for v in inter],
               delta_PQ={str(i): v for i, v in delta.items()}, delta_PQ_medio_2a_6a=float(np.mean([delta[i] for i in delta if 2 <= i <= 6])) if any(2 <= i <= 6 for i in delta) else None,
               W_final_kg={str(i): v for i, v in W_fin.items()}, halita_final_mol={str(i): v for i, v in hal_fin.items()},
               y_sat_celula3=y_sat, y_sat_sobre_y0=y_sat / y0, aw_inicio_halita_celula3=float(aw[jh]),
               agua_perdida_celulas_mol=h2o_perdida, h2o_gas_saida_mol=h2o_saiu,
               balanco_agua_rel=(h2o_saiu - h2o_perdida) / h2o_perdida)
    return out


def main():
    os.makedirs(SAIDA, exist_ok=True)
    for tag, args in VARIANTES.items():
        if "--sem-gera" in sys.argv and os.path.exists(arquivo_pqi(tag)):
            continue
        subprocess.run([vc.PY, os.path.join(AQUI, "gera_d3_50C.py")] + args, check=True,
                       stdout=subprocess.DEVNULL)
    ponte = copia_bateria()
    checks = {}
    for f in sorted(os.listdir(PQI)):
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(PQI, f), levantar=False)
            checks[f] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "pq_checagem_pqi", checks, csv=False)
    if not all(v["ok"] for v in checks.values()):
        sys.exit("checar_pqi.py reprovou: " + json.dumps(checks)[:600])

    # ponte: D3 da bateria rerodado localmente
    rb = vc.run_pqi(ponte, vc.DB_PITZER, destino=SAIDA)
    tb = rb["tabela"]
    ncel_b = int(max(r["celula"] for r in tb))
    sb = resumo(tb, ncel_b, "bateria")
    # intervalos e perda a jusante no formato da bateria (60 C, 148,04 atm, 2 m, W < 2e-3 kg)
    pk = np.array([r["pacote"] for r in tb], int)
    ce = np.array([r["celula"] for r in tb], int)
    Wb = np.array([r["W_kgw"] for r in tb])
    perda = {}
    for i in (1, 2, 3):
        k = sb["aposentadorias"][str(i)]["pacote"]
        perda[str(i)] = float(1 - Wb[(ce == i + 1) & (pk == k)][0])
    sb["perda_a_jusante"] = perda
    sb["referencia_M2"] = dict(intervalos_mol=[7974.9, 7954.0], perda_jusante=0.1218,
                               nota="M2_bateria_phreeqc.md, D3 local; valores da bateria: 7966 +- 0,2 %, 12,2-12,6 %")
    sb["meta_phreeqc"] = rb["meta"]
    vc.grava(TESTE, "pq_ponte_bateria", sb, csv=False)
    vc.grava(TESTE, "pq_tabela_ponte_bateria", rb["tabela"])

    for tag in VARIANTES:
        arq = arquivo_pqi(tag)
        r = vc.run_pqi(arq, vc.DB_PITZER, destino=SAIDA)
        tab = r["tabela"]
        ncel = int(max(x["celula"] for x in tab))
        s = resumo(tab, ncel, tag)
        # confere com o laco de geracao (estado passado por DUMP)
        lac = np.genfromtxt(os.path.join(RES, f"pq_laco_{tag}.csv"), delimiter=",", names=True)
        n = min(len(lac), len(tab))
        W1 = np.array([x["W_kgw"] for x in tab[:n]])
        H1 = np.array([x["halita_mol"] for x in tab[:n]])
        s["laco_vs_pqi"] = dict(n_linhas_laco=int(len(lac)), n_linhas_pqi=len(tab),
                                max_abs_dW_kg=float(np.max(np.abs(W1 - lac["W_kgw"][:n]))),
                                max_abs_dhalita_mol=float(np.max(np.abs(H1 - lac["halita_mol"][:n]))))
        s["meta_phreeqc"] = r["meta"]
        vc.grava(TESTE, f"pq_resumo_{tag}", s, csv=False)
        vc.grava(TESTE, f"pq_{tag}", tab, meta={"pqi": os.path.basename(arq)})
        print(tag, "n_int medio", round(s["n_int_medio_mol"], 1), "analitico", round(s["n_int_analitico_mol"], 1),
              "dif", round(100 * s["n_int_sobre_analitico_menos_1"], 3), "% ; balanco agua", s["balanco_agua_rel"],
              "; laco x pqi", s["laco_vs_pqi"])
    print("ponte bateria: intervalos", [round(v, 1) for v in sb["n_int_mol"]], "perda a jusante", perda)


if __name__ == "__main__":
    main()
