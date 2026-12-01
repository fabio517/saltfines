# -*- coding: utf-8 -*-
"""V12 - diagnostico dos dois pisos de balanco (salt_err_max_todas e fines_err_max_todas, classe M [solver]): repete rodadas
de roda_saltfines.py com o Newton apertado (patch P3: harness_saltfines.tight_build / tight_solver).

So a tolerancia de parada do Newton (snes_rtol, snes_atol) muda; Params, protocolo, marcha e extracao sao os de
roda_saltfines.roda (importada sem alteracao; so o diretorio de saida e trocado). Nenhum arquivo do pacote, da bateria ou
dos resultados armazenados e editado; as saidas vao para resultados/solver_tight/<nivel>/.

Niveis (rtol, atol): L9 1e-9/1e-11 (padrao do pacote, reproduz o armazenado), L11 1e-11/1e-13, L12 1e-12/1e-13, L13 1e-13/1e-13
(atol = 1e-15 nao e atingivel; ver V07_celula0D/resultados/solver_tight/piso_residuo.json).

Uso (OMP_NUM_THREADS=1):
    python roda_solver_tight.py --nivel L13 --tag A_S0_N500 [--tag ...]
Saida: <tag>.npz/.json (formato de resultados/saltfines/) e <tag>.newton.json/.newton.npz.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import json
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import roda_saltfines as R  # noqa: E402
import harness_saltfines as H  # noqa: E402

NIVEIS = {"L9": (1e-9, 1e-11), "L10": (1e-10, 1e-12), "L11": (1e-11, 1e-13), "L12": (1e-12, 1e-13), "L12b": (1e-12, 1e-12), "L13": (1e-13, 1e-13)}
SAIDA = os.path.join(AQUI, "resultados", "solver_tight")
PATCHES0 = list(R.PATCHES)


def roda(nivel, tag):
    rtol, atol = NIVEIS[nivel]
    pasta = os.path.join(SAIDA, nivel)
    os.makedirs(pasta, exist_ok=True)
    if os.path.exists(os.path.join(pasta, tag + ".newton.json")):
        print(f"{nivel} {tag}: ja existe", flush=True)
        return
    R.SAIDA = pasta
    R.PATCHES = PATCHES0 + [f"P3: tight_solver(rtol={rtol:g}, atol={atol:g}) (so tolerancia do Newton; nivel {nivel})"]
    t0 = time.time()
    with H.tight_build(rtol, atol, identity=True) as built:
        R.roda(tag)
    m, tol, cnt = built[0]
    I = cnt["ident"]
    inv0s, inv0f = float(m._inv0["inv_salt"]), float(m._inv0["inv_fines"])
    dt = np.array([x["dt"] for x in I])
    rs = np.array([x["res_salt"] for x in I])
    ds = np.array([x["drf_salt"] for x in I])
    rf = np.array([x["res_fines"] for x in I])
    df = np.array([x["drf_fines"] for x in I])
    its = np.array(cnt["its_list"], dtype=int)
    np.savez_compressed(os.path.join(pasta, tag + ".newton.npz"), dt=dt, res_salt=rs, drf_salt=ds, res_fines=rf,
                        drf_fines=df, its=its)
    res = {"tag": tag, "nivel": nivel, "rtol": rtol, "atol": atol, "tol_efetiva_snes": tol,
           "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts), "solves": cnt["solves"], "fails": cnt["fails"],
           "its": cnt["its"], "its_fail": cnt["its_fail"], "its_max": cnt["its_max"],
           "its_por_solve": cnt["its"] / max(cnt["solves"], 1),
           "inv_salt0": inv0s, "inv_fines0": inv0f,
           "ident_salt_max_diff_rel": float(np.max(np.abs(rs - ds)) / abs(inv0s)),
           "ident_salt_soma_res_rel": float(rs.sum() / abs(inv0s)), "ident_salt_soma_drf_rel": float(ds.sum() / abs(inv0s)),
           "ident_salt_max_passo_rel": float(np.max(np.abs(rs)) / abs(inv0s)),
           "ident_fines_max_diff_rel": float(np.max(np.abs(rf - df)) / abs(inv0f)) if inv0f else None,
           "ident_fines_soma_res_rel": float(rf.sum() / abs(inv0f)) if inv0f else None,
           "ident_fines_soma_drf_rel": float(df.sum() / abs(inv0f)) if inv0f else None,
           "ident_fines_max_passo_rel": float(np.max(np.abs(rf)) / abs(inv0f)) if inv0f else None,
           "tempo_total_s": round(time.time() - t0, 1)}
    json.dump(res, open(os.path.join(pasta, tag + ".newton.json"), "w"), indent=1)
    print(f"{nivel} {tag}: FIM passos={res['n_steps']} cortes={res['n_cuts']} its={res['its']} "
          f"{res['tempo_total_s']} s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nivel", required=True, choices=sorted(NIVEIS))
    ap.add_argument("--tag", action="append", required=True)
    a = ap.parse_args()
    for t in a.tag:
        roda(a.nivel, t)
