# -*- coding: utf-8 -*-
"""V01 - lado PHREEQC: roda todas as entradas de pqi/ e regenera a tabela do pacote com o CLI 3.8.6.

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V01_ancoras
    python3 gera_pqi.py
    python3 roda_phreeqc.py

Patches e substituicoes em tempo de execucao (nenhum arquivo do pacote e editado):
  - 00_mapas/ferramentas/pqcli.py: `pqcli.install()` troca, so neste processo,
    `saltfines.chemistry.phreeqc._run`, `available`, `require` e `_provenance` por versoes que
    chamam o CLI $PHREEQC (o phreeqpython nao existe nesta maquina). Usado apenas
    para regenerar o caminho de 71 pontos com `phreeqc.build_path` (mesma entrada que o pacote
    monta) e comparar com as tabelas versionadas em saltfines/chemistry/reference/.
  - Nenhum patch P1/P2 (nao ha simulacao saltfines neste script).
Params alterados: nenhum.

Saidas (resultados/):
  phreeqc_<entrada>.json/.csv   todas as linhas do SELECTED_OUTPUT, com o rotulo do bloco (manifesto)
  saida_phreeqc/                .pqo e .sel/.xls de cada rodada
  tabela_cli386_pitzer.json     caminho de 71 pontos + saturacao regenerados (formato BrinePath)
  tabela_cli386_phreeqc.json    idem com phreeqc.dat (sensibilidade)
  checagem_pqi.json             saida do checar_pqi.py para cada .pqi
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.join(RAIZ, "00_mapas", "ferramentas"))
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
SAIDA = os.path.join(AQUI, "resultados", "saida_phreeqc")
TESTE = "V01"


def main():
    man = json.load(open(os.path.join(PQI, "manifesto_pqi.json")))
    checks = {}
    for f in sorted(os.listdir(PQI)):
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(PQI, f))
            checks[f] = {"ok": ok, "saida": txt}
    vc.grava(TESTE, "checagem_pqi", checks, csv=False)

    for nome, info in man.items():
        db = info.get("db", "pitzer.dat")
        r = vc.run_pqi(os.path.join(PQI, nome + ".pqi"), db, destino=SAIDA)
        linhas = []
        for arq, tab in r["tabelas"].items():
            for row in tab:
                row = dict(row)
                row["_arquivo"] = arq
                if "sim" in row and isinstance(row["sim"], float) and "sim" in info:
                    row["bloco"] = info["sim"].get(str(int(row["sim"])), "")
                linhas.append(row)
        vc.grava(TESTE, "phreeqc_" + nome, linhas, meta={"phreeqc_run": r["meta"], "manifesto": info})
        print(f"{nome:58s} {len(linhas):4d} linhas  db={os.path.basename(r['meta']['db'])} "
              f"md5={r['meta']['db_md5'][:8]} WARNING={r['meta']['n_warning']}")

    # --- tabela do pacote regenerada pelo CLI (backend injetado em tempo de execucao) ---------------
    import pqcli
    pqcli.install()
    from saltfines.chemistry import phreeqc as P
    from saltfines.chemistry.brine import Conditions
    for db in ("pitzer.dat", "phreeqc.dat"):
        c = Conditions(50.0, 150.0, db)
        tab = P.build_path(c)
        d = tab.to_dict()
        vc.grava(TESTE, f"tabela_cli386_{db[:-4]}", d, csv=False,
                 meta={"backend": "00_mapas/ferramentas/pqcli.py (CLI 3.8.6, injetado em tempo de execucao)",
                       "db": vc.DB_DIR + "/" + db, "db_md5": vc.md5(vc.DB_DIR + "/" + db),
                       "condicoes": {"temperature_c": 50.0, "pressure_bar_rotulo": 150.0,
                                     "pressao_passada_ao_phreeqc_atm": 150.0}})
        print(f"tabela regenerada ({db}): {len(tab.points)} pontos, m_sat = {tab.saturation.molality:.6f}")


if __name__ == "__main__":
    main()
