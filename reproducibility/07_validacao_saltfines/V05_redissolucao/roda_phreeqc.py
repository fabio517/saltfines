# -*- coding: utf-8 -*-
"""V05 - lado PHREEQC. Roda todos os .pqi de pqi/ (CLI 3.8.6, pitzer.dat, via vcomum.run_pqi) e extrai, por caso:
  - m_sat das celulas (Na no shift 0), Delta m = m_sat - m_in, razao analitica v_f/v = Dm/(n + Dm);
  - posicao de massa da frente x_f(s) = sum_i (n - halita_i(s))/n  [celulas] a cada shift;
  - desvio de posicao x_f - s*Dm/(n+Dm) (discretude do shift) e inclinacao medida (ajuste linear em 0.2N-0.8N).
Saidas em resultados/: phreeqc_<id>_N<N>.csv/.json (halita por celula e shift), phreeqc_resumo.json/.csv.

Uso:  export OMP_NUM_THREADS=1;  python gera_pqi.py;  python roda_phreeqc.py     (~1 min)
Nenhum patch, nenhum Params (nao ha saltfines neste script).
"""
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import casos as cs
from comum import vcomum as vc

PQI = os.path.join(cs.AQUI, "pqi")
RES = os.path.join(cs.AQUI, "resultados")


def frente(tab, N, n, col_cel="cell", col_hal="halita_molkgw", col_shift="shift"):
    sh = np.array([r[col_shift] for r in tab])
    ce = np.array([r[col_cel] for r in tab]).astype(int)
    h = np.array([r[col_hal] for r in tab])
    shifts = np.unique(sh)
    xf = np.array([np.sum((n - h[sh == s]) / n) for s in shifts])
    return shifts, xf


EPS_BORDA = 1e-6     # celulas: tolerancia para decidir se um ponto da escada que cai em 0,2 N ou 0,8 N entra no ajuste


def ajuste(shifts, xf, N, borda=True):
    """Inclinacao de x_f(s) entre 0,2 N e 0,8 N. A escada do PHREEQC tem pontos exatamente em 0,2 N e 0,8 N; incluir
    ou excluir esses pontos muda a inclinacao (auditoria r1: o resultado dependia de 4e-8 celula de arredondamento de n).
    borda=True inclui os pontos de borda (tolerancia EPS_BORDA); borda=False exclui."""
    if borda:
        sel = (xf >= 0.2 * N - EPS_BORDA) & (xf <= 0.8 * N + EPS_BORDA)
    else:
        sel = (xf > 0.2 * N + EPS_BORDA) & (xf < 0.8 * N - EPS_BORDA)
    a, b = np.polyfit(shifts[sel], xf[sel], 1)
    return float(a), float(b), int(sel.sum())


def roda_um(arq, info):
    r = vc.run_pqi(os.path.join(PQI, arq))
    return arq, info, r


def main():
    man = json.load(open(os.path.join(PQI, "manifesto_pqi.json")))
    tarefas = [(m["arquivo"], m) for m in man]
    saidas = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(lambda t: roda_um(*t), tarefas):
            saidas.append(res)
    resumo = []
    for arq, info, r in saidas:
        tab = r["tabela"]
        if "bateria60C" not in arq:     # so as celulas 1..N do transporte (as demais linhas sao dos blocos de preparo)
            tab = [x for x in tab if 1 <= x["cell"] <= info["N"]]
        if "bateria60C" in arq:
            # arquivo da bateria: colunas celula/halita_molkgw/mNa_molkgw, saida a cada 5 shifts
            infl = "B5b" if arq.startswith("B5b") else "B5c"
            n, N, m_in = 4.0, 20, (2.0 if infl == "B5b" else 0.01)
            sh = np.array([x["shift"] for x in tab]); ce = np.array([x["celula"] for x in tab])
            h = np.array([x["halita_molkgw"] for x in tab]); na = np.array([x["mNa_molkgw"] for x in tab])
            shifts = np.unique(sh)
            xf = np.array([np.sum((n - h[sh == s]) / n) for s in shifts])
            m_sat = float(na[(sh == shifts.min()) & (ce == 1)][0])
            dm = m_sat - m_in
            ana = dm / (n + dm)
            nome = arq.replace(".pqi", "")
            dados = {"shift": shifts.tolist(), "xf_cel": xf.tolist(), "xf_analitico": (shifts * ana).tolist()}
            vc.grava(cs.TESTE, "phreeqc_" + nome, dados, patches=[], meta={"pqi": r["meta"], "caso": info})
            a, b, k = ajuste(shifts, xf, N)
            dev_b = xf - shifts * ana
            dent = xf <= 0.95 * N
            resumo.append({"arquivo": arq, "id": info["id"], "infl": infl, "n": n, "N": N, "m_in": m_in, "co2": True,
                           "bateria60C": True, "m_sat": m_sat, "dm": dm, "vf_v_analitico": ana,
                           "vf_v_medido": a, "n_pontos_ajuste": k,
                           "desvio_max_cel": float(np.max(np.abs(dev_b[dent]))),
                           "desvio_min_cel": float(np.min(dev_b[dent])),
                           "desvio_max_pos_cel": float(np.max(dev_b[dent])),
                           "tempo_s": r["meta"]["tempo_s"], "n_warning": r["meta"]["n_warning"]})
            continue
        infl, n, N, m_in = info["infl"], info["n"], info["N"], info["m_in"]
        n_full = n
        n = float(f"{n:.8f}")          # n como escrito no .pqi (8 casas); a analise usa o mesmo valor
        shifts, xf = frente(tab, N, n)
        sh = np.array([x["shift"] for x in tab]); ce = np.array([x["cell"] for x in tab]).astype(int)
        na = np.array([x["mNa_molkgw"] for x in tab]); h = np.array([x["halita_molkgw"] for x in tab])
        m_sat = float(na[(sh == 0) & (ce == 1)][0])
        dm = m_sat - m_in
        ana = dm / (n + dm)
        a, b, k = ajuste(shifts, xf, N)
        a_sb, _, k_sb = ajuste(shifts, xf, N, borda=False)
        dev = xf - shifts * ana
        sel = (xf >= 0.2 * N) & (xf <= 0.8 * N)
        # frente atras do N: so os shifts em que a frente ainda esta dentro do dominio
        dentro = xf <= 0.95 * N
        nome = arq.replace(".pqi", "")
        # tabela longa (shift, cell, halita, mNa) so para os casos de analise de forma (N=80/160 fisicos) para limitar tamanho
        dados = {"shift": shifts.tolist(), "xf_cel": xf.tolist(), "xf_analitico": (shifts * ana).tolist(),
                 "desvio_cel": dev.tolist()}
        vc.grava(cs.TESTE, "phreeqc_" + nome, dados, patches=[], meta={"pqi": r["meta"], "caso": info})
        resumo.append({"arquivo": arq, "id": info["id"], "infl": infl, "n": n, "N": N, "m_in": m_in, "co2": info["co2"],
                       "bateria60C": False, "m_sat": m_sat, "dm": dm, "vf_v_analitico": ana,
                       "vf_v_medido": a, "n_pontos_ajuste": k, "vf_v_medido_sem_borda": a_sb, "n_pontos_sem_borda": k_sb,
                       "n_completo": n_full, "shifts": int(shifts.max()),
                       "desvio_max_cel": float(np.max(np.abs(dev[dentro]))),
                       "desvio_min_cel": float(np.min(dev[dentro])), "desvio_max_pos_cel": float(np.max(dev[dentro])),
                       "desvio_pos_ajuste_cel": float(np.max(np.abs(dev[sel]))) if sel.any() else None,
                       "halita_min": float(h.min()), "halita_max_final": float(h[sh == sh.max()].max()),
                       "si_halita_absmax": float(np.max(np.abs([x["si_halita"] for x in tab]))),
                       "tempo_s": r["meta"]["tempo_s"], "n_warning": r["meta"]["n_warning"]})
        print(f"{arq:46s} m_sat={m_sat:.6f} v_an={ana:.5f} v_med={a:.5f} dev_max={resumo[-1]['desvio_max_cel']:.3f} cel")
    meta = {"pqi_versao": saidas[0][2]["meta"]["versao"], "db": saidas[0][2]["meta"]["db"],
            "db_md5": saidas[0][2]["meta"]["db_md5"]}
    vc.grava(cs.TESTE, "phreeqc_resumo", resumo, patches=[], meta=meta)
    print("resumo gravado:", len(resumo), "casos")


if __name__ == "__main__":
    main()
