# -*- coding: utf-8 -*-
"""V07 - diagnostico da origem do piso de salt_err: repete rodadas de roda_saltfines.py com o Newton apertado.

Patch de tempo de execucao P3 (harness_saltfines.tight_solver / tight_build): so a TOLERANCIA de parada do Newton
(snes_rtol, snes_atol) muda; equacoes, fechamentos, discretizacao, protocolo de dt e extracao sao os de roda_saltfines.py
(a funcao roda_caso e importada sem alteracao; so o diretorio de saida e trocado). Nenhum arquivo do pacote e editado.

Niveis (rtol, atol):
    L9   1e-9 , 1e-11   padrao do pacote (reproduz a bateria armazenada)
    L10  1e-10, 1e-12
    L11  1e-11, 1e-13
    L12  1e-12, 1e-13   (nivel de referencia do diagnostico; ver LEIAME, secao 6.6)
    L13  1e-13, 1e-13   (atol = 1e-15 NAO e atingivel: o residuo e Delta Z/dt e o ruido de arredondamento da avaliacao fica
                         em ~1e-14 com dt = 1e-3; ver piso_residuo.py e LEIAME, secao 6.6)

Uso (OMP_NUM_THREADS=1):
    python roda_solver_tight.py --nivel L13 --id S0_cgS_omr_cwdecl_tau0.2_d0 [--id ...]
    python roda_solver_tight.py --nivel L9 --ids-file lista.txt
Saida: resultados/solver_tight/<nivel>/<id>.csv.gz, <id>.json (mesmo formato de resultados/series/) e <id>.newton.json /
<id>.newton.npz (iteracoes de Newton por passo e identidade do balanco discreto). Retoma de onde parou.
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

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import casos as CS  # noqa: E402
import roda_saltfines as RS  # noqa: E402
import harness_saltfines as H  # noqa: E402

NIVEIS = {"L9": (1e-9, 1e-11), "L10": (1e-10, 1e-12), "L11": (1e-11, 1e-13), "L12": (1e-12, 1e-13), "L12b": (1e-12, 1e-12), "L13": (1e-13, 1e-13)}
SAIDA = os.path.join(CS.RES, "solver_tight")
PATCHES0 = list(RS.PATCHES)


def roda(nivel, cid):
    rtol, atol = NIVEIS[nivel]
    pasta = os.path.join(SAIDA, nivel)
    os.makedirs(pasta, exist_ok=True)
    if os.path.exists(os.path.join(pasta, cid + ".newton.json")):
        print(f"{nivel} {cid}: ja existe", flush=True)
        return
    c = [x for x in CS.lista_casos() + CS.lista_extra() if x["id"] == cid][0]
    RS.SERIES = pasta
    RS.PATCHES = PATCHES0 + [f"P3: tight_solver(rtol={rtol:g}, atol={atol:g}) (so tolerancia do Newton; nivel {nivel})"]
    t0 = time.time()
    with H.tight_build(rtol, atol, identity=True) as built:
        meta = RS.roda_caso(c)
    m, tol, cnt = built[0]
    inv0 = float(m._inv0["inv_salt"])
    I = cnt["ident"]
    dt = np.array([x["dt"] for x in I])
    res = np.array([x["res_salt"] for x in I])
    drf = np.array([x["drf_salt"] for x in I])
    its = np.array(cnt["its_list"], dtype=int)
    np.savez_compressed(os.path.join(pasta, cid + ".newton.npz"), dt=dt, res_salt=res, drf_salt=drf,
                        res_fines=np.array([x["res_fines"] for x in I]), its=its)
    r_rel, d_rel = res / inv0, drf / inv0
    pos = lambda v: float(v[v > 0].sum())      # noqa: E731
    neg = lambda v: float(v[v < 0].sum())      # noqa: E731
    resumo = {
        "id": cid, "nivel": nivel, "rtol": rtol, "atol": atol, "tol_efetiva_snes": tol,
        "n_steps": meta["n_steps"], "n_cuts": meta["n_cuts"], "t_dry": meta["t_dry"],
        "solves": cnt["solves"], "fails": cnt["fails"], "its": cnt["its"], "its_fail": cnt["its_fail"],
        "its_max": cnt["its_max"], "its_por_solve": cnt["its"] / max(cnt["solves"], 1),
        "salt_err_modelo": meta["balance_errors_modelo_global"]["salt_err"],
        "water_err_modelo": meta["balance_errors_modelo_global"]["water_err"],
        "inv_salt0_global": inv0,
        # identidade do balanco discreto: dt*soma(F_sal) = variacao de inventario + dt*saida (por passo, relativo a inv0)
        "ident_max_abs_res_rel": float(np.max(np.abs(r_rel))),
        "ident_max_abs_diff": float(np.max(np.abs(r_rel - d_rel))),
        "ident_soma_res": float(r_rel.sum()), "ident_soma_drf": float(d_rel.sum()),
        "ident_res_pos": pos(r_rel), "ident_res_neg": neg(r_rel),
        "tempo_total_s": round(time.time() - t0, 1),
    }
    json.dump(resumo, open(os.path.join(pasta, cid + ".newton.json"), "w"), indent=1)
    print(f"{nivel} {cid}: passos={meta['n_steps']} cortes={meta['n_cuts']} its={cnt['its']} "
          f"salt_err={resumo['salt_err_modelo']:.3e} ident_dif={resumo['ident_max_abs_diff']:.1e} "
          f"{resumo['tempo_total_s']} s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nivel", required=True, choices=sorted(NIVEIS))
    ap.add_argument("--id", action="append", default=[])
    ap.add_argument("--ids-file", default=None)
    a = ap.parse_args()
    ids = list(a.id)
    if a.ids_file:
        ids += [l.strip() for l in open(a.ids_file) if l.strip()]
    for cid in ids:
        try:
            roda(a.nivel, cid)
        except Exception as exc:                  # noqa: BLE001
            print(f"{a.nivel} {cid}: FALHOU {exc!r}", flush=True)
