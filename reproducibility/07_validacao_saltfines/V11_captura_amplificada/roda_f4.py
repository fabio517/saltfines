# -*- coding: utf-8 -*-
"""V11 - varredura F4 de 12 casos refeita pelo CLI 3.8.6 (pitzer.dat local), sem PhreeqcRM.

Uso:
    export OMP_NUM_THREADS=1
    cd .../V11_captura_amplificada
    python3 roda_f4.py

Le 05_finos_e_troca_ionica/F4_prototipo_sal_finos.pqi (somente leitura), troca as duas linhas de -parms
(`-parms 2e-07 7.13 <r_fc>` da Fines_rel e `-parms <lambda> 5.787037e-06 <beta>` da Fines_ret), -punch_frequency e
-print_frequency para 1 (como o F4_varredura.py da bateria) e roda os 12 casos (beta 0/5/20 x lambda 2/10 x r_fc 10/100).
As entradas ficam em pqi/f4/ (ASCII; a unica mudanca em relacao a bateria alem desses parametros e a linha DATABASE,
trocada por vcomum.run_pqi). Metricas como no F4_varredura.py: liberados, retidos, moveis (soma no ultimo shift) e saida
pelo poco = soma de finos_moveis_g da celula 1 nos shifts 0 ... 59. Saidas: resultados/f4_varredura_local.csv/json,
resultados/f4_perfis_final_local.csv e resultados/f4_celula1_serie.csv (halita e finos da celula 1 por shift).
Compara com resultados armazenados da bateria (05_finos_e_troca_ionica/resultados/F4_varredura.csv), lidos apenas.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import os
import re
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
ORIG = os.path.join(vc.BATERIA, "05_finos_e_troca_ionica", "F4_prototipo_sal_finos.pqi")
BAT = os.path.join(vc.BATERIA, "05_finos_e_troca_ionica", "resultados", "F4_varredura.csv")
PQI = os.path.join(AQUI, "pqi", "f4")
SHIFTS = 60


def casos():
    k, out = 0, []
    for rfc in (10.0, 100.0):
        for lam in (2.0, 10.0):
            for beta in (0.0, 5.0, 20.0):
                k += 1
                out.append(dict(caso=k, beta=beta, lam=lam, rfc=rfc))
    return out


def texto(c):
    t = open(ORIG, encoding="ascii", newline="").read().replace("\r\n", "\n")
    linhas = t.split("\n")
    assert linhas[0].startswith("DATABASE")
    linhas[0] = f"DATABASE {vc.DB_PITZER}"
    t = "\n".join(linhas)
    n1 = t.count("-parms 2e-07 7.13 100.0")
    n2 = t.count("-parms 2.0 5.787037e-06 5.0")
    assert n1 == 2 and n2 == 2, (n1, n2)
    t = t.replace("-parms 2e-07 7.13 100.0", f"-parms 2e-07 7.13 {c['rfc']}")
    t = t.replace("-parms 2.0 5.787037e-06 5.0", f"-parms {c['lam']} 5.787037e-06 {c['beta']}")
    t = t.replace(" -punch_frequency 10", " -punch_frequency 1").replace(" -print_frequency 10", " -print_frequency 60")
    return t


def main():
    os.makedirs(PQI, exist_ok=True)
    bat = {int(r["caso"]): r for r in csv.DictReader(open(BAT))}
    linhas, perfis, serie = [], [], []
    for c in casos():
        p = os.path.join(PQI, f"v11_F4_caso{c['caso']:02d}.pqi")
        open(p, "w", newline="\n").write(texto(c))
        vc.checa_ascii(p)
        r = vc.run_pqi(p, vc.DB_PITZER)
        t = r["tabela"]
        fim = [d for d in t if int(d["shift"]) == SHIFTS]
        lib = sum(d["finos_liberados_g"] for d in fim)
        ret = sum(d["finos_retidos_g"] for d in fim)
        mov = sum(d["finos_moveis_g"] for d in fim)
        cel1 = {int(d["shift"]): d for d in t if int(d["celula"]) == 1}
        saida = sum(cel1[k]["finos_moveis_g"] for k in range(SHIFTS))
        hal = sum(d["halita_mol"] for d in fim)
        b = bat[c["caso"]]
        linhas.append({"caso": c["caso"], "beta": c["beta"], "lambda_1_m": c["lam"], "r_fc_g_mol": c["rfc"],
                       "halita_total_mol": hal, "finos_liberados_g": lib, "finos_retidos_g": ret,
                       "retidos_celula1_g": fim[0]["finos_retidos_g"], "finos_moveis_g": mov, "finos_saida_poco_g": saida,
                       "fracao_retida": ret / lib, "fracao_saida_poco": saida / lib,
                       "bateria_fracao_saida_poco": float(b["fracao_saida_poco"]),
                       "bateria_fracao_retida": float(b["fracao_retida"]),
                       "fracao_saida_por_diferenca": (lib - ret - mov) / lib,
                       "dif_saida_por_diferenca_pp": 100 * ((lib - ret - mov) / lib - float(b["fracao_saida_poco"])),
                       "dif_saida_pp": 100 * (saida / lib - float(b["fracao_saida_poco"])),
                       "dif_retida_pp": 100 * (ret / lib - float(b["fracao_retida"])),
                       "bateria_retidos_celula1_g": float(b["retidos_celula1_g"])})
        for d in fim:
            # rotulos do caso depois de d: as colunas caso/beta/lambda_1_m/r_fc_g_mol do PUNCH do .pqi da bateria
            # (0, 5.0, 2.0, 100.0 fixos) nao descrevem o caso; ficam renomeadas com sufixo _punch
            rec = {("%s_punch" % k if k in ("caso", "beta", "lambda_1_m", "r_fc_g_mol") else k): d[k] for k in d}
            perfis.append({"caso": c["caso"], "beta": c["beta"], "lambda_1_m": c["lam"], "r_fc_g_mol": c["rfc"], **rec})
        for k in range(SHIFTS + 1):
            d = cel1[k]
            serie.append({"caso": c["caso"], "shift": k, "halita_celula1_mol": d["halita_mol"],
                          "finos_moveis_celula1_g": d["finos_moveis_g"], "finos_retidos_celula1_g": d["finos_retidos_g"]})
        print(f"caso {c['caso']:2d} beta={c['beta']:4.1f} lam={c['lam']:4.1f} rfc={c['rfc']:5.1f}  saida={100*saida/lib:8.4f} %  "
              f"(bateria {100*float(b['fracao_saida_poco']):8.4f} %)  retida={100*ret/lib:7.3f} %", flush=True)
    vc.grava("V11", "f4_varredura_local", linhas, meta={"fonte": "F4_prototipo_sal_finos.pqi (bateria, so leitura)",
                                                       "pqc_meta": r["meta"]})
    vc.grava("V11", "f4_perfis_final_local", perfis)
    vc.grava("V11", "f4_celula1_serie", serie)


if __name__ == "__main__":
    main()
