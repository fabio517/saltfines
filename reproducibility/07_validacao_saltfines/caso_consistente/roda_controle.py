# -*- coding: utf-8 -*-
"""Injecao limitada por pressao no caso base TC-B (Secao 3.3 da dissertacao).

Tres rodadas do caso padrao do saltfines (TC-B = Params(), L = 100, 1000 celulas, ate 10 PVI):

    CP-vazao     vazao imposta, a referencia, com a mesma amostragem das outras duas
    CP-teto1.5   use_pressure_control, pressure_ceiling = 1.5
    CP-teto1.3   use_pressure_control, pressure_ceiling = 1.3

O teto e a sobrepressao maxima no poco em multiplos da inicial a vazao nominal. No TC-B com vazao
imposta, RD_ap passa de 1.7 no deslocamento, cai para cerca de 1.3 quando a regiao seca se forma e
volta a subir devagar; 1.5 so limita o deslocamento, 1.3 limita tambem o fim do historico.

Amostras em PVI: de 0.005 em 0.005 ate 0.5 (deslocamento), de 0.05 em 0.05 ate 2, de 0.1 em 0.1
ate 10. Em cada amostra: t, pvi, u_ratio, p_ratio, RD_ap, skin_ap, skin_k, RD, k_glob, erros de
balanco e passos. Grava resultados/<id>.json com os Params completos e a revisao do saltfines, e
resultados/<id>.npz com os perfis de todos os campos em cada amostra (harness_saltfines.snapshot, o
leiaute de roda_tc.py), que converte_vtk.py transforma na serie vtk/<id>_campos.pvd. Os perfis sao
so leitura: as amostras do .json nao dependem deles.

Uso (um processo por rodada; OMP_NUM_THREADS=1):
    PY=python3
    $PY roda_controle.py CP-vazao
    OMP_NUM_THREADS=1 $PY converte_vtk.py CP-vazao      # depois da rodada: a serie VTK
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from saltfines import Model, Params

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
sys.path.insert(0, str(AQUI.parent))                    # harness_saltfines
import harness_saltfines as H                           # noqa: E402
SALTFINES = Path(RP.SALTFINES_SRC_STR)

RODADAS = {
    "CP-vazao": {},
    "CP-teto1.5": {"use_pressure_control": True, "pressure_ceiling": 1.5},
    "CP-teto1.3": {"use_pressure_control": True, "pressure_ceiling": 1.3},
}
CHAVES = ("t", "pvi", "u_ratio", "p_ratio", "RD_ap", "skin_ap", "skin_k", "RD", "k_glob",
          "salt_err", "fines_err", "water_err")


def alvos():
    a = np.r_[np.arange(1, 101) * 0.005, 0.5 + np.arange(1, 31) * 0.05,
              2.0 + np.arange(1, 81) * 0.1]
    return [round(float(x), 6) for x in a]


def revisao():
    try:
        rev = subprocess.run(["git", "-C", str(SALTFINES), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True).stdout.strip()
        sujo = subprocess.run(["git", "-C", str(SALTFINES), "status", "--porcelain", "--",
                               "participants/fabio_martins/saltfines"],
                              capture_output=True, text=True, check=True).stdout.strip()
        return rev + ("+modificado" if sujo else "")
    except Exception:                                   # noqa: BLE001
        return "desconhecida"


def roda(rid):
    p = Params(mesh_cells=1000, **RODADAS[rid])
    assert p.replace(use_pressure_control=False, pressure_ceiling=Params().pressure_ceiling) \
        == Params(mesh_cells=1000), "a rodada deixou de ser o TC-B"
    m = Model(p)
    t0 = time.time()
    amostras = [{**{k: m.observables()[k] for k in CHAVES}, "passos": 0}]
    perfis = []
    for alvo in alvos():
        m.advance_to_pvi(alvo)
        obs = m.observables()
        amostras.append({**{k: obs[k] for k in CHAVES}, "passos": m.n_steps})
        perfis.append(H.snapshot(m, extra_rates=True))
        print(f"{rid} PVI {obs['pvi']:7.3f} | u/u0 {obs['u_ratio']:6.3f} | "
              f"p/p0 {obs['p_ratio']:6.3f} | RD_ap {obs['RD_ap']:6.3f} | "
              f"s {obs['skin_k']:8.3f} | t {obs['t']:9.3f} | passos {m.n_steps}", flush=True)
    RES.mkdir(exist_ok=True)
    # perfis como em roda_tc.py: p_<campo> com uma linha por amostra; o .json e escrito por ultimo
    d = {"x": H.x_centres(m), "amostra_t": np.array([s["t"] for s in perfis])}
    for nome in perfis[0]:
        if nome not in ("t", "pvi", "x"):           # o pvi do snapshot e t*pvi_scale: errado sob o teto
            d["p_" + nome] = np.stack([np.asarray(s[nome]) for s in perfis])
    np.savez_compressed(RES / f"{rid}.npz", **d)
    saida = RES / f"{rid}.json"
    saida.write_text(json.dumps({
        "id": rid, "params": p.to_dict(), "saltfines": revisao(),
        "L": p.domain_length, "N": p.mesh_cells,
        "tempo_s": time.time() - t0, "passos": m.n_steps, "cortes": m.n_cuts,
        "amostras": amostras}, indent=1), encoding="utf-8")
    print(f"{rid}: {m.n_steps} passos, {time.time() - t0:.0f} s -> {saida}")


if __name__ == "__main__":
    roda(sys.argv[1])
