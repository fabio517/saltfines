# -*- coding: utf-8 -*-
"""V04 - lado PHREEQC: roda as entradas de pqi/ (F3 da bateria, F3 linear N = 40..320 e a variante amplificada).

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V04_filtracao
    python3 gera_f3.py
    python3 roda_phreeqc.py

Patches e substituicoes: nenhum (so o CLI 3.8.6 com pitzer.dat, via comum.vcomum.run_pqi, que troca a linha
DATABASE em uma copia temporaria). Nao ha simulacao saltfines neste script.

Saidas (resultados/):
  phreeqc_<entrada>.json/.csv   linhas do SELECTED_OUTPUT (colunas brutas) e metadados
  saida_phreeqc/<entrada>/      .pqo e arquivo de SELECTED_OUTPUT de cada rodada
  checagem_pqi.json             saida do checar_pqi.py para cada .pqi
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import glob
import json
import os
import sys
import time

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V04"


def main():
    t0 = time.time()
    os.makedirs(SAIDA, exist_ok=True)
    arqs = sorted(glob.glob(os.path.join(PQI, "*.pqi")))
    chk = {}
    for p in arqs:
        ok, txt = vc.checa_ascii(p, levantar=False)
        chk[os.path.basename(p)] = {"ok": ok, "texto": txt}
        if not ok:
            raise SystemExit(f"checar_pqi reprovou {p}:\n{txt}")
    vc.grava(TESTE, "checagem_pqi", chk, csv=False)
    resumo = []
    for p in arqs:
        nome = os.path.basename(p)[:-4]
        r = vc.run_pqi(p, vc.DB_PITZER, destino=os.path.join(SAIDA, nome))
        vc.grava(TESTE, "phreeqc_" + nome, r["tabela"], meta={"pqc_meta": r["meta"], "entrada": nome})
        resumo.append({"entrada": nome, "linhas": len(r["tabela"]), "tempo_s": r["meta"]["tempo_s"],
                       "versao": r["meta"]["versao"], "db_md5": r["meta"]["db_md5"],
                       "n_warning": r["meta"]["n_warning"]})
        print(f"{nome:44s} {len(r['tabela']):7d} linhas  {r['meta']['tempo_s']:7.2f} s")
    vc.grava(TESTE, "resumo_phreeqc", resumo)
    print(f"total {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
