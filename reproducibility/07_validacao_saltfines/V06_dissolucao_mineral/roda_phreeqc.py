# -*- coding: utf-8 -*-
"""V06 - lado PHREEQC: roda todas as entradas de pqi/ com o CLI 3.8.6 (pitzer.dat).

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V06_dissolucao_mineral
    python3 gera_pqi.py
    python3 roda_phreeqc.py

Nenhum patch e nenhum Params (nao ha simulacao saltfines neste script).
Cada .pqi roda em diretorio temporario (comum.vcomum.run_pqi troca so a linha DATABASE).
Saidas (resultados/):
  phreeqc_<entrada>.json/.csv   todas as linhas do SELECTED_OUTPUT (colunas do USER_PUNCH)
  saida_phreeqc/                .pqo e .sel de cada rodada
  checagem_pqi.json             saida do checar_pqi.py para cada .pqi
O arquivo pqi/diagnostico/v06_C2_50C_N200_2sims.pqi (duas simulacoes TRANSPORT no mesmo arquivo) e rodado
apenas para documentar a anomalia descrita no LEIAME; nao entra nas metricas.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import concurrent.futures as cf
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V06"


def roda_um(nome):
    r = vc.run_pqi(os.path.join(PQI, nome + ".pqi"), vc.DB_PITZER, destino=SAIDA)
    return os.path.basename(nome), r


def main():
    man = json.load(open(os.path.join(PQI, "manifesto_pqi.json")))
    checks = {}
    diag = ["diagnostico/" + f[:-4] for f in sorted(os.listdir(os.path.join(PQI, "diagnostico")))
            if f.endswith(".pqi")]
    for f in sorted(os.listdir(PQI)) + ["diagnostico/" + f for f in sorted(os.listdir(os.path.join(PQI, "diagnostico")))]:
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(PQI, f))
            checks[f] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "checagem_pqi", checks, csv=False)
    nomes = sorted(list(man["arquivos"]) + diag, key=lambda n: -os.path.getsize(os.path.join(PQI, n + ".pqi")))
    with cf.ThreadPoolExecutor(max_workers=2) as ex:
        for nome, r in ex.map(roda_um, nomes):
            linhas = []
            for arq, tab in r["tabelas"].items():
                for row in tab:
                    row = dict(row)
                    row["_arquivo"] = arq
                    linhas.append(row)
            vc.grava(TESTE, "phreeqc_" + nome, linhas, meta={"phreeqc_run": r["meta"], "manifesto": man})
            print(f"{nome:36s} {len(linhas):6d} linhas  {r['meta']['tempo_s']:7.1f} s  "
                  f"WARNING={r['meta']['n_warning']}", flush=True)


if __name__ == "__main__":
    main()
