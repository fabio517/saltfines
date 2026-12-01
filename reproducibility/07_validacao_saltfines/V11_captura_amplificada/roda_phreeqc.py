# -*- coding: utf-8 -*-
"""V11 - lado PHREEQC: roda as entradas de pqi/ (F3 amplificado pelo sal, variantes sal e full).

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V11_captura_amplificada
    python3 extrai_perfis.py
    python3 gera_f3amp.py
    nohup setsid python3 roda_phreeqc.py > resultados/roda_phreeqc.log 2>&1 &
    (opcoes: --so <trecho do nome>  --rev: ordem decrescente de N, para um segundo processo)

Patches e substituicoes: nenhum (so o CLI 3.8.6 com pitzer.dat, via comum.vcomum.run_pqi, que troca a linha
DATABASE numa copia temporaria; cada .pqi roda em diretorio temporario proprio). Nao ha simulacao saltfines aqui.
Roda as entradas em ordem crescente de N; pula as que ja tem resultados/phreeqc/<nome>.json.

Saidas (resultados/):
  phreeqc/<nome>.csv/.json    linhas do SELECTED_OUTPUT (shift, cell, dist_m, c_Fn, kin_Fn, water_kg) + metadados
  checagem_pqi.json           saida do checar_pqi.py para cada .pqi
  resumo_phreeqc.csv          tempo, avisos, banco (md5) de cada rodada
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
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
SAI = os.path.join(AQUI, "resultados", "phreeqc")
TESTE = "V11"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--so", default="")
    ap.add_argument("--rev", action="store_true", help="ordem decrescente de N (segundo processo)")
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(SAI, exist_ok=True)
    man = json.load(open(os.path.join(PQI, "manifesto_pqi.json")))
    man = [m for m in man if a.so in m["arquivo"]]
    man.sort(key=lambda m: (m["N"], m["variante"], m["perfil"], m["lambda"], m["b"], m["c0"]))
    if a.rev:
        man.reverse()
    chk = {}
    for m in man:
        ok, txt = vc.checa_ascii(os.path.join(PQI, m["arquivo"]), levantar=False)
        chk[m["arquivo"]] = {"ok": ok, "texto": txt}
        if not ok:
            raise SystemExit(f"checar_pqi reprovou {m['arquivo']}:\n{txt}")
    if not a.rev:
        vc.grava(TESTE, "checagem_pqi", chk, csv=False)
    resumo = []
    for m in man:
        nome = m["arquivo"][:-4]
        if os.path.exists(os.path.join(SAI, nome + ".json")):
            continue
        r = vc.run_pqi(os.path.join(PQI, m["arquivo"]), vc.DB_PITZER)
        vc.grava(TESTE, "phreeqc/" + nome, r["tabela"], meta={"pqc_meta": r["meta"], "entrada": m})
        resumo.append({"entrada": nome, "linhas": len(r["tabela"]), "tempo_s": r["meta"]["tempo_s"],
                       "versao": r["meta"]["versao"], "db_md5": r["meta"]["db_md5"],
                       "n_warning": r["meta"]["n_warning"]})
        print(f"{nome:62s} {len(r['tabela']):7d} linhas  {r['meta']['tempo_s']:8.2f} s", flush=True)
    if resumo:
        nome_res = "resumo_phreeqc_rev" if a.rev else "resumo_phreeqc"
        p = os.path.join(AQUI, "resultados", nome_res + ".json")
        antigo = json.load(open(p))["dados"] if os.path.exists(p) else []
        vc.grava(TESTE, nome_res, antigo + resumo)
    print(f"total {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
