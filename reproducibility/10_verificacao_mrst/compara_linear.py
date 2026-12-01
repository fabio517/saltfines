# -*- coding: utf-8 -*-
"""Nucleo CO2-agua em dominio linear: MRST (black-oil O/G, disgas + vapoil) contra o saltfines sem solidos (vAGUA) e contra
a solucao analitica (choque de Welge e frente de evaporacao tangente, com omega = 0). Mesma malha, mesmo passo, mesmas amostras.

Uso: python3 compara_linear.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
sys.path.insert(0, RP.ANALISE_STR)
import comum_an as ca          # noqa: E402


def analitico(p, omega=0.0):
    cw, cg = p["c_w"], p["c_g"]
    Sl = np.linspace(p["s_wr"] * 0.9, 1.0, 800001)
    Se = np.clip((1 - Sl - p["s_gr"]) / (1 - p["s_gr"] - p["s_wr"]), 0, 1)
    krg, krw = p["krg_max"] * Se ** p["n_g"], p["krw_max"] * (1 - Se) ** p["n_w"]
    f = (krg / p["visc_gas"]) / (krg / p["visc_gas"] + krw / p["visc_water"])
    F = f * (1 - cw) + (1 - f) * cg                         # fluxo de CO2
    C = (1 - Sl) * (1 - cw) + Sl * cg                       # CO2 por volume de poro (bifasico saturado)
    v = (1 - F) / (Sl * (1 - cg - omega) + (1 - Sl) * cw)   # frente de evaporacao: choque seco -> bifasico
    i = int(np.argmin(v))
    # choque de deslocamento: da salmoura sem CO2 (C = 0, F = 0) ao estado bifasico de maior F/C (tangente de Welge)
    j = int(np.argmax(F / C))
    return {"v_D": float(v[i] * p["domain_length"]), "S_l_frente": float(Sl[i]), "v_choque": float(F[j] / C[j] * p["domain_length"]),
            "S_g_choque": float(1 - Sl[j])}


def frentes(x, pvi, Sl, Sg_choque):
    xD = np.array([ca.x_frente(x, s) for s in Sl])
    aj = lambda a, b: float(np.polyfit(pvi[(pvi >= a - 1e-9) & (pvi <= b + 1e-9)], xD[(pvi >= a - 1e-9) & (pvi <= b + 1e-9)], 1)[0])
    xs, ps = [], []
    for alvo in (0.04, 0.08, 0.12, 0.16, 0.20, 0.24):
        i = int(np.argmin(np.abs(pvi - alvo)))
        Sg = 1 - Sl[i]
        acima = np.nonzero(Sg >= 0.5 * Sg_choque)[0]
        k = int(acima[-1]) + 1
        xs.append(x[k - 1] + (0.5 * Sg_choque - Sg[k - 1]) * (x[k] - x[k - 1]) / (Sg[k] - Sg[k - 1]))
        ps.append(pvi[i])
    i10 = int(np.argmin(np.abs(pvi - 10.0)))
    k = int(np.argmax(Sl[i10] >= 0.30))
    return {"x_D_10": float(xD[i10]), "v_D_7a10": aj(7, 10), "v_D_1a4": aj(1, 4), "v_choque": float(np.polyfit(ps, xs, 1)[0]),
            "S_l_a_frente": float(Sl[i10][min(k + 4, len(x) - 1)])}


def main():
    d, p, am, j = ca.carrega(RES / "vAGUA")
    an = analitico(p)
    pv_s = np.array([a["pvi"] for a in am])
    R = {"analitico_omega0": an, "saltfines_vAGUA": {**frentes(d["x"], pv_s, d["p_S_l"], an["S_g_choque"]), "celulas": len(d["x"]),
                                                    "passos": j["passos"], "tempo_s": j["tempo_s"], "water_err": am[-1]["water_err"]}}
    for n in (500, 1000, 2000):
        o = sio.loadmat(RES / f"lin_N{n}.mat", squeeze_me=True, struct_as_record=False)
        R[f"mrst_lin_N{n}"] = {**frentes(o["x"], o["pvi"], o["S_l"], an["S_g_choque"]), "celulas": int(o["N"]), "passos": int(o["passos"]),
                               "iteracoes": int(o["iteracoes"]), "tempo_s": float(o["tempo_s"])}
        if n == 1000:
            assert np.allclose(o["x"], d["x"]) and np.allclose(o["pvi"], pv_s, atol=1e-9)
            dif = np.abs(o["S_l"] - d["p_S_l"])
            R["diferenca_S_l_N1000"] = {"max_em_todas_as_amostras": float(dif.max()), "media": float(dif.mean()),
                                        "max_por_amostra": {f"{pv:g}": float(dif[int(np.argmin(np.abs(pv_s - pv)))].max()) for pv in (0.1, 0.2, 0.5, 1, 5, 10)},
                                        "norma_L1_por_amostra": {f"{pv:g}": float(dif[int(np.argmin(np.abs(pv_s - pv)))].mean()) for pv in (0.1, 0.2, 0.5, 1, 5, 10)}}
            i = int(np.argmin(np.abs(pv_s - 10.0)))
            R["perfil_pvi10_N1000"] = {"x": d["x"][:40].tolist(), "S_l_mrst": o["S_l"][i][:40].tolist(), "S_l_saltfines": d["p_S_l"][i][:40].tolist()}
    (RES / "compara_linear.json").write_text(json.dumps(R, indent=1), encoding="utf-8")
    print("analitico (omega = 0):", {k: round(v, 5) for k, v in an.items()})
    for k, r in R.items():
        if k.startswith(("saltfines", "mrst")):
            print(f"{k:18s}", {a: (round(b, 5) if isinstance(b, float) else b) for a, b in r.items()})
    print("diferenca S_l (N = 1000):", json.dumps(R["diferenca_S_l_N1000"], indent=0))
    i = 29
    print("perfil pvi 10, celulas 25-34: mrst", np.round(R["perfil_pvi10_N1000"]["S_l_mrst"][25:35], 4), "saltfines", np.round(R["perfil_pvi10_N1000"]["S_l_saltfines"][25:35], 4))


if __name__ == "__main__":
    main()
