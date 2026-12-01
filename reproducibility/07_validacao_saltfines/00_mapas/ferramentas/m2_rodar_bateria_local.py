#!/usr/bin/env python3
"""Roda os .pqi da bateria (CCS_Injetividade) no PHREEQC CLI local e compara com os CSV de resultados/.

Nao altera nada na bateria: cada .pqi e copiado para <saida>/<nome>/ com a linha DATABASE trocada pelo
banco local (o nome do banco -- pitzer.dat, phreeqc.dat, phreeqc_rates.dat -- e lido da linha original).

Uso:
    python m2_rodar_bateria_local.py --saida /tmp/bateria_local            # os 52 .pqi, em paralelo
    python m2_rodar_bateria_local.py --saida /tmp/x --casos C1_tracador_degrau F3_filtracao_profunda
    python m2_rodar_bateria_local.py --saida /tmp/x --resumo resumo.csv

Para cada caso grava <saida>/<nome>/<nome>.pqo e o(s) .xls do SELECTED_OUTPUT, e imprime: tempo, ERROR,
WARNING e o maior desvio normalizado (|local - bateria| / max|bateria| da coluna) entre as colunas
numericas, ignorando identificadores e SI. O CSV da bateria e escolhido pela tabela ESPECIAIS ou por
resultados/<nome>[_rmrun].csv. So a biblioteca padrao e usada.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import csv
import os
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

BAT = RP.CCS_STR
DB = (RP.PHREEQC_DATABASE_DIR + '/')
PASTAS = {'A': '01_equilibrio_CO2_salmoura', 'B': '02_secagem_e_sal', 'C': '03_transporte_reativo_1D',
          'D': '04_dryout_1D_mecanismos', 'E': '06_acoplamento_PhreeqcRM', 'F': '05_finos_e_troca_ionica'}
ESPECIAIS = {
    'D1_salmoura_imovel_secando': 'D1_serie_temporal', 'D2_refluxo_capilar_evaporacao': 'D2_perfis',
    'D2b_razao_evap_refluxo': 'D2b_perfis_finais', 'D3_adveccao_gas_CO2': 'D3_cadeia',
    'D4_adveccao_gas_CO2_calcita': 'D4_cadeia', 'D4b_calcita_com_fluxo_de_salmoura': 'D4b_perfis',
    'E1_advection_ref': 'E1_x_advection_ref', 'E2_transport_Cr0.5': 'E2_x_transport_Cr0.5',
    'E2_transport_Cr1': 'E2_x_transport_Cr1', 'E2_transport_Cr2': 'E2_x_transport_Cr2',
    'E2_transport_Cr5': 'E2_x_transport_Cr5', 'E5_dryout_batch_ref': 'E5_x_dryout_batch_ref',
    'E6_quimica_BASE': 'E6_x_quimica_BASE', 'F1_quimica_finos_cenarios': 'F1_x',
    'F2a_prelavagem_agua_doce': 'F2a_x', 'F2b_lavagem_halita': 'F2b_x', 'F3_filtracao_profunda': 'F3_x',
    'F4_prototipo_sal_finos': 'F4_x', 'F5a_CO2_pitzer': 'F5a_x', 'F5b_silicatos_SI': 'F5b_x',
    'B1_evap_NaCl_pitzer': 'B1_evap_pitzer', 'B1_evap_NaCl_phreeqc': 'B1_evap_phreeqc',
    'B2_secagem_InSalah': 'B2_InSalah', 'B2_secagem_Ketzin': 'B2_Ketzin', 'B2_secagem_PM2009': 'B2_PM2009',
    'B2_secagem_Utsira': 'B2_Utsira', 'B3_pacotes_CO2_BASE': 'B3_BASE',
    'B3_pacotes_CO2_Ketzin_semSO4': 'B3_Ketzin_semSO4', 'B3_pacotes_CO2_PM2009': 'B3_PM2009',
    'B3_pacotes_CO2_Snohvit': 'B3_Snohvit', 'B4_calcita_chegada_secagem': 'B4_calcita',
    'B5a_capacidade_redissolucao': 'B5a_capacidade', 'B5b_frente_halita_salmoura': 'B5b_frente',
    'B5c_frente_halita_agua_doce': 'B5c_frente', 'B6_ficha_cenarios': 'B6_ficha_bruto'}
IGNORAR = {'sim', 'alpha_m', 'shift', 'cell', 'x_m', 't_s', 'VP', 'celula', 'pacote', 'flush', 'passo', 't_d',
           'variante', 'caso', 'id', 'T_C', 'P_atm', 'P_bar', 'm0_molkgw', 'f_evap', 'estado', 'cenario',
           'linha', 'etapa', 'tipo', 'mineral', 'm_NaCl', 'com_CO2'}


def lista_pqi():
    out = {}
    for pasta in PASTAS.values():
        d = os.path.join(BAT, pasta)
        for f in sorted(os.listdir(d)):
            if f.endswith('.pqi'):
                out[f[:-4]] = os.path.join(d, f)
    return out


def rodar(nome, src, saida):
    wd = os.path.join(saida, nome)
    os.makedirs(wd, exist_ok=True)
    linhas = open(src, encoding='ascii', errors='replace').read().replace('\r', '').split('\n')
    novo = []
    for l in linhas:
        if l.strip().upper().startswith('DATABASE'):
            banco = re.split(r'[\\/]', l.strip())[-1]
            novo.append('DATABASE ' + DB + banco)
        else:
            novo.append(l)
    pqi = os.path.join(wd, nome + '.pqi')
    open(pqi, 'w').write('\n'.join(novo))
    t = time.time()
    r = subprocess.run(['phreeqc', nome + '.pqi', nome + '.pqo'], cwd=wd, capture_output=True, text=True,
                       env={**os.environ, 'OMP_NUM_THREADS': '1'})
    dt = time.time() - t
    pqo = open(os.path.join(wd, nome + '.pqo'), errors='replace').read()
    return wd, dt, len(re.findall(r'^ERROR', pqo, flags=re.M)), len(re.findall(r'^WARNING', pqo, flags=re.M))


def num(x):
    try:
        return float(x)
    except ValueError:
        return float('nan')


def ler_xls(wd):
    xs = [f for f in os.listdir(wd) if f.endswith('.xls')]
    if not xs:
        return None, []
    rows = [[c.strip() for c in l.rstrip('\n').split('\t')] for l in open(os.path.join(wd, xs[0]))]
    rows = [r for r in rows if any(r)]
    h = [c for c in rows[0] if c]
    dados = [r for r in rows[1:] if sum(1 for c in r[:len(h)] if c) >= len(h) - 1]
    return h, dados


def comparar(nome, wd):
    pasta = PASTAS[nome[0]]
    cands = [ESPECIAIS.get(nome), nome + '_rmrun', nome]
    csvp = next((os.path.join(BAT, pasta, 'resultados', c + '.csv') for c in cands
                 if c and os.path.exists(os.path.join(BAT, pasta, 'resultados', c + '.csv'))), None)
    h, d = ler_xls(wd)
    if csvp is None or h is None:
        return '', float('nan'), 0, 0
    rd = list(csv.reader(open(csvp)))
    hb, db = rd[0], rd[1:]
    n = min(len(d), len(db))
    pior, vpior = '', 0.0
    for j, nome_col in enumerate(hb):
        if nome_col in IGNORAR or nome_col.startswith('SI') or nome_col.startswith('erro') or j >= len(h):
            continue
        a = [num(r[j]) for r in d[:n]]
        b = [num(r[j]) for r in db[:n]]
        escala = max([abs(x) for x in b if x == x] + [1e-300])
        m = max([abs(x - y) for x, y in zip(a, b) if x == x and y == y] + [0.0]) / escala
        if m > vpior:
            pior, vpior = nome_col, m
    return pior, vpior, len(d), len(db)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--saida', required=True)
    ap.add_argument('--casos', nargs='*', help='nomes sem .pqi (padrao: todos)')
    ap.add_argument('--resumo', help='grava um CSV com o resumo')
    ap.add_argument('--jobs', type=int, default=16)
    a = ap.parse_args()
    todos = lista_pqi()
    sel = {k: v for k, v in todos.items() if (not a.casos or k in a.casos)}
    os.makedirs(a.saida, exist_ok=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        res = dict(zip(sel, ex.map(lambda k: rodar(k, sel[k], a.saida), sel)))
    linhas = []
    for k, (wd, dt, ne, nw) in res.items():
        pior, v, nl, nb = comparar(k, wd)
        linhas.append([k, '%.2f' % dt, ne, nw, nl, nb, pior, '%.3e' % v])
        print('%-36s %6.2f s  ERROR %d  WARNING %3d  linhas %d/%d  pior: %s %.2e' % (k, dt, ne, nw, nl, nb, pior, v))
    if a.resumo:
        with open(a.resumo, 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['caso', 'tempo_s', 'ERROR', 'WARNING', 'linhas_local', 'linhas_bateria', 'pior_coluna',
                        'desvio_normalizado'])
            w.writerows(linhas)


if __name__ == '__main__':
    main()
