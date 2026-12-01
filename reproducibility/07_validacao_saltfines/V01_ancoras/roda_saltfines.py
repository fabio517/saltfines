# -*- coding: utf-8 -*-
"""V01 - lado saltfines: sem simulacao. Le Params, a auditoria de unidades e os resultados armazenados.

Uso (depois de roda_phreeqc.py):
    export OMP_NUM_THREADS=1
    python3 roda_saltfines.py

Params alterados: NENHUM (Params.legado(), o padrao do pacote ate 16/10/2026; o caso `calibrado` e lido de
    cases.calibrated_case(), que aplica unit_audit().corrections()).
Patches P1/P2: NENHUM (nenhum Model e construido aqui).
Substituicao em tempo de execucao: nenhuma neste script. A auditoria com a tabela regenerada
    pelo CLI usa `unit_audit(brine=BrinePath.from_dict(...))`, argumento publico da API.
Pre-condicao do harness: roda ../selftest_harness.py (5 assercoes, Firedrake) num subprocesso
    com OMP_NUM_THREADS=1 e grava a saida.

Saidas (resultados/):
  saltfines_lado.json    Params padrao, auditoria (tabela versionada e tabela CLI 3.8.6),
                         caso calibrado, identidade do flash (verificacao_numerica/facts.json)
  selftest_harness.json  codigo de saida, tempo e saida do autoteste do harness
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import dataclasses
import json
import os
import subprocess
import sys
import time

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
TESTE = "V01"
FACTS = (RP.SALTFINES_SRC_STR + "/cilamce_presentation/verificacao_numerica/facts.json")


def main():
    from saltfines import Params
    from saltfines.cases import calibrated_case
    from saltfines.chemistry import unit_audit
    from saltfines.chemistry.brine import BrinePath, Conditions

    p = Params.legado()
    aud_json = unit_audit(p)
    cli = json.load(open(os.path.join(RES, "tabela_cli386_pitzer.json")))["dados"]
    for pt in list(cli["points"]) + [cli["saturation"]]:      # null (JSON) -> NaN, como no pacote
        for k, v in pt.items():
            if v is None:
                pt[k] = float("nan")
    tab_cli = BrinePath.from_dict(cli)
    aud_cli = unit_audit(p, brine=tab_cli)
    cal = calibrated_case()
    facts = json.load(open(FACTS))
    dados = {
        "params_padrao": dataclasses.asdict(p),
        "auditoria_tabela_versionada": aud_json.to_dict(),
        "auditoria_tabela_cli386": aud_cli.to_dict(),
        "correcoes_versionada": aud_json.corrections(),
        "correcoes_cli386": aud_cli.corrections(),
        "fator_inventario_sal_versionada": aud_json.salt_inventory_factor,
        "fator_inventario_sal_cli386": aud_cli.salt_inventory_factor,
        "caso_calibrado": {"nome": cal.name, "overrides": dict(cal.overrides)},
        "tabela_versionada_arquivo": str(BrinePath.reference_path(Conditions())),
        "tabela_versionada_md5": vc.md5(str(BrinePath.reference_path(Conditions()))),
        "flash_identity_err": facts["kinetic"]["flash_identity_err"],
        "flash_identity_fonte": FACTS + " (kinetic.flash_identity_err)",
    }
    vc.grava(TESTE, "saltfines_lado", dados, params=p, patches=[], csv=False)
    print("correcoes (versionada):", dados["correcoes_versionada"])
    print("correcoes (CLI 3.8.6):  ", dados["correcoes_cli386"])
    print("flash identity:", dados["flash_identity_err"])

    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    r = subprocess.run([vc.PY, os.path.join(RAIZ, "selftest_harness.py")], cwd=RAIZ, env=env,
                       capture_output=True, text=True, timeout=1200)
    st = {"comando": f"OMP_NUM_THREADS=1 {vc.PY} {RAIZ}/selftest_harness.py", "returncode": r.returncode,
          "tempo_s": round(time.time() - t0, 1), "stdout": r.stdout[-6000:], "stderr": r.stderr[-3000:],
          "selftest_md5": vc.md5(os.path.join(RAIZ, "selftest_harness.py")),
          "harness_md5": vc.md5(os.path.join(RAIZ, "harness_saltfines.py"))}
    vc.grava(TESTE, "selftest_harness", st, csv=False)
    print("selftest_harness: rc =", r.returncode, f"({st['tempo_s']} s)")
    print(r.stdout[-1500:])


if __name__ == "__main__":
    main()
