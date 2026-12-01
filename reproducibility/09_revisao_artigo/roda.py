# -*- coding: utf-8 -*-
"""Rodadas pedidas na revisao cega do artigo (rodada 1, 2026-11-19). O pacote saltfines nao e alterado: so parametros.

Centro: caso base TC-B com o inventario de finos reduzido (sigma_ai = 0,004), 1000 celulas, ate 10 PVI, vazao imposta.
E a rodada TCB_sai004 da pasta 08, refeita aqui (B0) com todos os campos gravados. Cada outra rodada muda um parametro
(ou um par) em relacao a B0:

    X050, X000      chi_gas_fines = 0,5 e 0        fracao dos finos suspensos que viaja com o gas
    B015, B173      b_mrf = 0,15 e 1,73            expoente B da capacidade de finos aderidos
    LF01, LF25      lambda_fines = 0,1 e 2,5       coeficiente de filtracao dos finos (x 1/5 e x 5)
    BL00, BL20      b_lambda = 0 e 20              amplificacao da captura pelo solido retido
    TM002, TM05     tau_men = 0,02 e 0,5           tempo de destacamento por meniscos (x 1/5 e x 5)
    SA001, SA002, SA008  sigma_ai = 0,001; 0,002; 0,008   inventario de finos aderidos
    VISC            visc_gas = 0,060; visc_water = 0,798  viscosidades da rodada de calibracao (artigo, Table S2)
    CE0             c_e = 0                        sem dissolucao mineral
    N500, N2000     500 e 2000 celulas, dt_max = 20/N   (mesma regra do estudo de convergencia da tese)
    DT001, DT0005   dt_max = 0,01 e 0,005 com 1000 celulas

Amostras: as 210 de roda_controle.py (0,005 ate 0,5 PVI; 0,05 ate 2; 0,1 ate 10). Em todas: observaveis do modelo e os
perfis de Sa, Sf, D, phi, lam_t e S_l (para refazer skin e skin aparente a posteriori). Em 17 delas (PVI_CHEIO), todos os
campos (harness_saltfines.snapshot).

Saida: resultados/<id>.json (Params completos, o que difere de B0, revisao do pacote, passos, cortes, tempo, amostras)
       resultados/<id>.npz  (x, amostra_t, amostra_pvi, p_<campo> [210 x N], cheio_pvi, c_<campo> [17 x N])
Uso (um processo por rodada):  OMP_NUM_THREADS=1 python3 roda.py B0
"""
import json
import subprocess
import sys
import time
from pathlib import Path
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402

import numpy as np

sys.path.insert(0, RP.SALTFINES_SRC_STR)
sys.path.insert(0, RP.VAL07_STR)
from saltfines import Model, Params          # noqa: E402
import harness_saltfines as H                # noqa: E402

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
CENTRO = {"sigma_ai": 0.004}
# Lote "v": centro com as viscosidades da rodada de calibracao (0,060 e 0,798 mPa s; artigo, Table S2), que sao as do estado
# do caso base (50 C, 15 MPa): e a rodada VISC. Um id "vX050" e a variacao X050 em torno de VISC.
CENTRO_V = {"sigma_ai": 0.004, "visc_gas": 0.060, "visc_water": 0.798}
RODADAS = {
    "B0": {},
    "X050": {"chi_gas_fines": 0.5}, "X000": {"chi_gas_fines": 0.0},
    "B015": {"b_mrf": 0.15}, "B173": {"b_mrf": 1.73},
    "LF01": {"lambda_fines": 0.1}, "LF25": {"lambda_fines": 2.5},
    "BL00": {"b_lambda": 0.0}, "BL20": {"b_lambda": 20.0},
    "TM002": {"tau_men": 0.02}, "TM05": {"tau_men": 0.5},
    "SA001": {"sigma_ai": 0.001}, "SA002": {"sigma_ai": 0.002}, "SA008": {"sigma_ai": 0.008},
    "VISC": {"visc_gas": 0.060, "visc_water": 0.798},
    "CE0": {"c_e": 0.0},
    "N500": {"mesh_cells": 500, "dt_max": 0.04}, "N2000": {"mesh_cells": 2000, "dt_max": 0.01},
    "DT001": {"dt_max": 0.01}, "DT0005": {"dt_max": 0.005},
    "B050": {"b_mrf": 0.5}, "SA040": {"sigma_ai": 0.04}, "TS002": {"tau_salt": 0.02},
}
LOTE_V = ("X050", "X000", "B173", "B050", "LF01", "LF25", "BL00", "BL20", "TM002", "TM05", "SA001", "SA002", "SA008", "SA040",
          "CE0", "N500", "N2000", "DT001", "DT0005")
CAMPOS = ("Sa", "Sf", "D", "phi", "lam_t", "S_l")
CHAVES = ("t", "pvi", "RD_ap", "skin_ap", "skin_k", "RD", "k_glob", "salt_err", "fines_err", "water_err")
PVI_CHEIO = (0.04, 0.08, 0.12, 0.16, 0.20, 0.24, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0)


def alvos():
    a = np.r_[np.arange(1, 101) * 0.005, 0.5 + np.arange(1, 31) * 0.05, 2.0 + np.arange(1, 81) * 0.1]
    return [round(float(x), 6) for x in a]


def revisao():
    raiz = RP.SALTFINES_SRC_STR
    rev = subprocess.run(["git", "-C", raiz, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    sujo = subprocess.run(["git", "-C", raiz, "status", "--porcelain", "--", "saltfines"],
                          capture_output=True, text=True).stdout.strip()
    return {"rev": rev, "sujo": sujo.splitlines()}


def roda(rid):
    lote_v = rid.startswith("v")
    var = RODADAS[rid[1:]] if lote_v else RODADAS[rid]
    mud = {**(CENTRO_V if lote_v else CENTRO), **var}
    if "dt_max" in mud:
        mud["dt_init"] = min(Params().dt_init, mud["dt_max"])
    p = Params(**mud)
    base = Params()
    dif = {k: v for k, v in p.to_dict().items() if v != base.to_dict()[k]}
    assert set(dif) == set(mud) - {k for k in mud if mud[k] == base.to_dict()[k]}, dif
    assert p.beta_a == 1000.0 and p.beta_f == 500.0 and p.gas_damage_split == 0.0 and not p.use_pressure_control
    m = Model(p)
    t0, am, per, cheio, cheio_pvi = time.time(), [], {k: [] for k in CAMPOS}, [], []
    for pv in alvos():
        m.advance_to_pvi(pv)
        o = m.observables()
        am.append({**{k: float(o[k]) for k in CHAVES}, "passos": m.n_steps, "cortes": m.n_cuts})
        pr = m.profile(*CAMPOS)
        for k in CAMPOS:
            per[k].append(pr[k])
        if any(abs(pv - c) < 1e-9 for c in PVI_CHEIO):
            cheio.append(H.snapshot(m, extra_rates=False))
            cheio_pvi.append(pv)
        if len(am) % 20 == 0:
            print(f"{rid} pvi {pv:6.3f} passos {m.n_steps} cortes {m.n_cuts} t {time.time() - t0:6.0f} s  s {o['skin_k']:.4f} "
                  f"s_ap {o['skin_ap']:.4f} agua {o['water_err']:.3e}", flush=True)
    d = {"x": pr["x"], "amostra_t": np.array([a["t"] for a in am]), "amostra_pvi": np.array([a["pvi"] for a in am]),
         "cheio_pvi": np.array(cheio_pvi)}
    d.update({f"p_{k}": np.array(v) for k, v in per.items()})
    for nome in cheio[0]:
        if nome not in ("t", "pvi", "x"):
            d["c_" + nome] = np.stack([np.asarray(s[nome]) for s in cheio])
    d["inventarios_fim"] = np.array(json.dumps(H.inventories(m)))
    RES.mkdir(exist_ok=True)
    np.savez_compressed(RES / f"{rid}.npz", **d)
    (RES / f"{rid}.json").write_text(json.dumps({
        "id": rid, "params": p.to_dict(), "difere_de_Params": dif, "difere_do_centro": var, "centro": (CENTRO_V if lote_v else CENTRO), "saltfines": revisao(),
        "passos": m.n_steps, "cortes": m.n_cuts, "tempo_s": time.time() - t0, "inventarios_fim": H.inventories(m),
        "amostras": am}, indent=1), encoding="utf-8")
    print(f"{rid}: {m.n_steps} passos, {m.n_cuts} cortes, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "--lista":
        print(" ".join(RODADAS))
    elif sys.argv[1] == "--lista-v":
        print(" ".join("v" + r for r in LOTE_V))
    else:
        roda(sys.argv[1])
