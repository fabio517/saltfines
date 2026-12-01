# -*- coding: utf-8 -*-
"""V12 - analise das rodadas com o Newton apertado (roda_solver_tight.py). Sem Firedrake.

Compara, por rodada, o armazenado (resultados/saltfines/, snes_rtol 1e-9 / snes_atol 1e-11), a repeticao com o padrao (L9) e as
repeticoes apertadas (L11, L13): salt_err, fines_err, water_err, cortes, iteracoes de Newton, e o desvio das saidas de interesse
(k_glob, skin_k, skin_ap, J, RD, RP, FD, IP_ratio, x_dry, perfis). Grava resultados/solver_tight/resumo.json.

Uso:  python3 analisa_solver_tight.py
"""
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
ARM = os.path.join(AQUI, "resultados", "saltfines")
PASTA = os.path.join(AQUI, "resultados", "solver_tight")
NIVEIS = ["L9", "L11", "L12", "L12b", "L13"]
SAIDAS = ["k_glob", "skin_k", "skin_ap", "J", "RD", "RD_ap", "RP", "FD", "IP_ratio"]
XDRY = ["x_dry30", "x_dry04", "x_dry0"]
PERFIS = ["C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N", "S_l", "S_g", "phi", "kappa", "lam_t", "psi_l", "f", "chi", "w_g", "z"]


def carrega(pasta, tag):
    j = os.path.join(pasta, tag + ".json")
    if not os.path.exists(j):
        return None, None
    return json.load(open(j)), np.load(os.path.join(pasta, tag + ".npz"))


def desvios(a, b):
    """desvios de a contra b (mesmas amostras): saidas escalares (relativo), x_dry (absoluto), perfis (norma-infinito /max|b|)."""
    out = {"saidas": {}, "x_dry_abs": {}, "perfis": {}}
    ja, za = a
    jb, zb = b
    if len(ja["amostras"]) != len(jb["amostras"]):
        return None
    for k in SAIDAS:
        va = np.array([x[k] for x in ja["amostras"]], float)
        vb = np.array([x[k] for x in jb["amostras"]], float)
        den = np.maximum(np.abs(vb), 1e-300)
        d = np.abs(va - vb) / den
        out["saidas"][k] = {"max_rel": float(np.nanmax(d)), "final_rel": float(d[-1])}
    for k in XDRY:
        va = np.array([x[k] for x in ja["amostras"]], float)
        vb = np.array([x[k] for x in jb["amostras"]], float)
        dif = np.abs(va - vb)
        # amostras em que x_dry nao esta definido (nan) nas duas rodadas nao contam; nan em uma so conta como desvio infinito
        dif = np.where(np.isnan(va) & np.isnan(vb), 0.0, dif)
        out["x_dry_abs"][k] = float(np.max(np.where(np.isnan(dif), np.inf, dif)))
    for k in PERFIS:
        pa, pb = za[k], zb[k]
        if pa.shape != pb.shape:
            return None
        s = max(float(np.max(np.abs(pb))), 1e-300)
        out["perfis"][k] = float(np.max(np.abs(pa - pb)) / s)
    return out


def resumo_rodada(j):
    am = j["amostras"]
    return {"salt_err_max": max(abs(x["salt_err"]) for x in am), "fines_err_max": max(abs(x["fines_err"]) for x in am),
            "water_err_max": max(abs(x["water_err"]) for x in am), "n_steps": j["n_steps"], "n_cuts": j["n_cuts"],
            "n_amostras": len(am), "tempo_s": j["tempo_s"]}


def main():
    tags = set()
    for n in NIVEIS:
        d = os.path.join(PASTA, n)
        if os.path.isdir(d):
            tags |= {f[:-len(".newton.json")] for f in os.listdir(d) if f.endswith(".newton.json")}
    R = {"tags": sorted(tags), "rodadas": {}}
    for tag in sorted(tags):
        arm = carrega(ARM, tag)
        e = {"armazenado": resumo_rodada(arm[0]) if arm[0] else None}
        dados = {}
        for n in NIVEIS:
            d = os.path.join(PASTA, n)
            dd = carrega(d, tag)
            nw = os.path.join(d, tag + ".newton.json")
            if dd[0] is None or not os.path.exists(nw):
                continue
            dados[n] = dd
            nwj = json.load(open(nw))
            e[n] = {**resumo_rodada(dd[0]), "its": nwj["its"], "solves": nwj["solves"], "fails": nwj["fails"],
                    "its_por_solve": nwj["its_por_solve"], "its_max": nwj["its_max"],
                    "tol_snes": nwj["tol_efetiva_snes"],
                    "ident_salt_max_diff_rel": nwj["ident_salt_max_diff_rel"],
                    "ident_salt_soma_res_rel": nwj["ident_salt_soma_res_rel"],
                    "ident_salt_soma_drf_rel": nwj["ident_salt_soma_drf_rel"],
                    "ident_salt_max_passo_rel": nwj["ident_salt_max_passo_rel"],
                    "ident_fines_max_diff_rel": nwj["ident_fines_max_diff_rel"],
                    "ident_fines_soma_res_rel": nwj["ident_fines_soma_res_rel"],
                    "ident_fines_soma_drf_rel": nwj["ident_fines_soma_drf_rel"],
                    "ident_fines_max_passo_rel": nwj["ident_fines_max_passo_rel"]}
        if arm[0] and "L9" in dados:
            e["L9_contra_armazenado"] = desvios(dados["L9"], arm)
        for n in ("L11", "L12", "L12b", "L13"):
            if "L9" in dados and n in dados:
                e[n + "_contra_L9"] = desvios(dados[n], dados["L9"])
        R["rodadas"][tag] = e
    json.dump(R, open(os.path.join(PASTA, "resumo.json"), "w"), indent=1, default=float)
    print("resumo gravado:", len(tags), "rodadas")
    for tag, e in R["rodadas"].items():
        print(tag, "arm salt/fines", {k: f"{e['armazenado'][k]:.2e}" for k in ("salt_err_max", "fines_err_max")} if e["armazenado"] else None)
        for n in NIVEIS:
            if n in e:
                print("   ", n, f"salt {e[n]['salt_err_max']:.2e} fines {e[n]['fines_err_max']:.2e} water {e[n]['water_err_max']:.3e} cuts {e[n]['n_cuts']} its {e[n]['its']} ({e[n]['its_por_solve']:.3f}/solve) fails {e[n]['fails']}")
        for n in ("L11", "L12", "L12b", "L13"):
            c = e.get(n + "_contra_L9")
            if c:
                print("   ", n, "vs L9: skin_k", f"{c['saidas']['skin_k']['max_rel']:.2e}", "k_glob", f"{c['saidas']['k_glob']['max_rel']:.2e}",
                      "x_dry", f"{max(c['x_dry_abs'].values()):.2e}", "perfis", f"{max(c['perfis'].values()):.2e}")
    return R


if __name__ == "__main__":
    main()
