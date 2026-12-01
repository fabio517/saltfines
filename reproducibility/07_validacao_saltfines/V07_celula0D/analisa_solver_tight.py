# -*- coding: utf-8 -*-
"""V07 - analise das rodadas com o Newton apertado (roda_solver_tight.py). Sem Firedrake.

Le resultados/solver_tight/<nivel>/ (niveis L9 = padrao do pacote, L10, L11, L12, L13) e resultados/series/ (bateria armazenada),
recalcula as metricas de V07 com metricas.metricas (as mesmas de compara.py) e grava resultados/solver_tight/resumo.json
(+ resumo_casos.csv). compara.py le o resumo para as linhas do veredito.

Uso:  python3 analisa_solver_tight.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import math
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import casos as CS  # noqa: E402
import metricas as MT  # noqa: E402

PASTA = os.path.join(CS.RES, "solver_tight")
SERIES0 = MT.SERIES
NIVEIS = ["L9", "L10", "L11", "L12", "L12b", "L13"]
TOL = {"L9": (1e-9, 1e-11), "L10": (1e-10, 1e-12), "L11": (1e-11, 1e-13), "L12": (1e-12, 1e-13), "L12b": (1e-12, 1e-12), "L13": (1e-13, 1e-13)}
REF = "L12"        # nivel de referencia do diagnostico: snes_rtol 1e-12, snes_atol 1e-13
FALLBACK = "L12b"  # (1e-12, 1e-12): so onde L12 nao completa (piso de arredondamento do residuo)
# metricas de VALOR fisico (nao podem mudar alem da tolerancia do Newton)
FISICAS = ["f_on", "d_over_bound", "t_on", "t_dry", "G_seco", "G_seco_interp", "beta", "beta_interp", "dG_rel_Geq",
           "Y_fantasma", "A_seca", "Sa_seca", "phi_seca", "z_seca", "X_t800", "Y_t800", "Sl_t800", "slope_ramo",
           "G_99", "G_on_fW", "fantasma_vol", "w_liq_min_rel", "w_liq_seca_rel", "C_fim", "phi_fim",
           "G_excesso_medido_interp", "kin_dev", "kin_dev_Sl"]
# as que entram no criterio (as de interesse fisico do V07: inicio, secagem, banda, ramo, estado em t*, G_99)
PRIMARIAS = ["f_on", "d_over_bound", "t_on", "t_dry", "G_seco", "G_seco_interp", "beta", "beta_interp", "X_t800", "Y_t800",
             "Sl_t800", "slope_ramo", "G_99", "G_on_fW", "phi_seca", "z_seca", "Sa_seca", "kin_dev", "kin_dev_Sl"]
INTEIRAS = ["i_on", "i_on_cry0", "i_dry", "n_steps", "n_cuts", "cortes_antes_inicio"]
# metricas de ERRO (residuos de balanco/identidade): dependem do piso do solver, devem ENCOLHER com a tolerancia
ERROS = ["salt_err_modelo", "salt_err_celula_max", "ceil_dev", "ceil5tau_dev", "bal_CO2_max", "bal_CO2_total_max",
         "water_err_max", "water_err_modelo_global", "water_err_identidade", "g99_ident_err", "salt_seca_rel", "salt_5tau_rel", "razao_fechada_dev",
         "salt_deriva_passo_max"]
TODOS_CASOS = {c["id"]: c for c in CS.lista_casos() + CS.lista_extra()}


def metr(nivel, cid):
    """Metricas do caso no nivel ('arm' = bateria armazenada); None se nao existe."""
    pasta = SERIES0 if nivel == "arm" else os.path.join(PASTA, nivel)
    if not os.path.exists(os.path.join(pasta, cid + ".json")):
        return None
    MT.SERIES = pasta
    try:
        meta, D = MT.carrega(cid)
    finally:
        MT.SERIES = SERIES0
    if not meta["completo"]:
        return None
    m = MT.metricas(TODOS_CASOS[cid], meta, D)
    m["_meta_dt_seq"] = float(np.sum(D["dt"]))
    return m


def newton(nivel, cid):
    f = os.path.join(PASTA, nivel, cid + ".newton.json")
    return json.load(open(f)) if os.path.exists(f) else None


def reld(a, b):
    if a is None or b is None or (isinstance(a, float) and math.isnan(a)) or (isinstance(b, float) and math.isnan(b)):
        return None
    return abs(a - b) / max(abs(b), 1e-300)


def compara_fisicas(m1, m0):
    """maximo do desvio relativo das metricas fisicas e das inteiras diferentes; m1 contra m0."""
    out = {}
    for k in FISICAS:
        if k in m1 and k in m0:
            d = reld(m1[k], m0[k])
            if d is not None:
                out[k] = d
    ints = {k: (m1.get(k), m0.get(k)) for k in INTEIRAS if m1.get(k) != m0.get(k)}
    return out, ints


def main():
    ids_all = set()
    for n_ in (REF, FALLBACK):
        if os.path.isdir(os.path.join(PASTA, n_)):
            ids_all |= {i[:-len(".newton.json")] for i in os.listdir(os.path.join(PASTA, n_)) if i.endswith(".newton.json")}
    ids_all = sorted(ids_all)

    def nivel_ref(cid):
        """L12 se completou; senao L12b."""
        for n_ in (REF, FALLBACK):
            if os.path.exists(os.path.join(PASTA, n_, cid + ".newton.json")):
                return n_
        return None
    sel = [l.strip() for l in open(os.path.join(PASTA, "selecionados.txt")) if l.strip()]
    R = {"primarias": PRIMARIAS, "niveis": {k: {"rtol": v[0], "atol": v[1]} for k, v in TOL.items()}, "selecionados": sel}
    linhas = []

    # ---- 1. por caso: salt_err e custo em cada nivel, reproducao do armazenado pelo L9
    por_caso = {}
    for cid in sorted(set(sel) | set(ids_all)):
        arm = metr("arm", cid)
        e = {"id": cid, "armazenado": {k: arm[k] for k in ("salt_err_modelo", "salt_err_celula_max", "n_steps", "n_cuts")} if arm else None}
        for n in NIVEIS:
            m = metr(n, cid)
            nw = newton(n, cid)
            if m is None or nw is None:
                continue
            e[n] = {"salt_err_modelo": m["salt_err_modelo"], "salt_err_celula_max": m["salt_err_celula_max"],
                    "ceil_dev": m["ceil_dev"], "water_err_modelo_global": m["water_err_modelo_global"],
                    "water_err_max": m["water_err_max"], "bal_CO2_max": m["bal_CO2_max"],
                    "n_steps": m["n_steps"], "n_cuts": m["n_cuts"], "its": nw["its"], "solves": nw["solves"],
                    "fails": nw["fails"], "its_max": nw["its_max"], "its_por_solve": nw["its_por_solve"],
                    "ident_max_abs_diff": nw["ident_max_abs_diff"], "ident_soma_res": nw["ident_soma_res"],
                    "ident_soma_drf": nw["ident_soma_drf"], "tempo_s": nw["tempo_total_s"], "m": m}
        por_caso[cid] = e
    # ---- 2. reproducao: L9 contra armazenado
    rep = []
    for cid, e in por_caso.items():
        if "L9" in e and e["armazenado"]:
            a, b = e["L9"], e["armazenado"]
            rep.append({"id": cid, "salt_err_L9": a["salt_err_modelo"], "salt_err_arm": b["salt_err_modelo"],
                        "dif_rel_salt_err": reld(a["salt_err_modelo"], b["salt_err_modelo"]),
                        "n_steps_igual": a["n_steps"] == b["n_steps"], "n_cuts_igual": a["n_cuts"] == b["n_cuts"]})
    R["reproducao_L9"] = {"casos": rep, "n": len(rep),
                          "max_dif_rel_salt_err": max((r["dif_rel_salt_err"] for r in rep), default=None),
                          "todos_passos_e_cortes_iguais": all(r["n_steps_igual"] and r["n_cuts_igual"] for r in rep)}
    # ---- 3. desvio das metricas fisicas: cada nivel contra o L9 (mesma rodada), nos selecionados
    dev = {}
    for n in ("L10", "L11", "L12", "L12b", "L13"):
        mx, quem, mudou = {}, {}, []
        for cid in sel:
            e = por_caso.get(cid, {})
            if n not in e or "L9" not in e:
                continue
            dd, ints = compara_fisicas(e[n]["m"], e["L9"]["m"])
            if ints:
                pr = {k: v for k, v in dd.items() if k in PRIMARIAS}
                kk = max(pr, key=pr.get) if pr else None
                mudou.append({"id": cid, "mudancas": {k: list(v) for k, v in ints.items()},
                              "max_desvio_primarias": pr.get(kk), "metrica": kk, "dt": e[n]["m"]["dt"], "tau": e[n]["m"]["tau"],
                              "dG_sobre_Geq": abs(e[n]["m"]["dG_rel_Geq"] - e["L9"]["m"]["dG_rel_Geq"]) if "dG_rel_Geq" in e[n]["m"] else None})
                continue                           # sequencia de passos mudou (corte novo/removido): reportado a parte
            for k, d in dd.items():
                if d > mx.get(k, -1):
                    mx[k], quem[k] = d, cid
        dev[n] = {"max_desvio_rel": mx, "pior_caso": quem, "casos_com_mudanca_inteira": mudou}
    R["desvio_fisicas_contra_L9"] = dev
    # ---- 4. nivel de referencia (L12; L12b onde L12 nao completa) contra o armazenado em TODAS as rodadas disponiveis
    def bloco(escolhe, nome):
        mx, quem, mudou = {}, {}, []
        erros_max = {k: [0.0, None] for k in ERROS}
        erros_max_arm = {k: [0.0, None] for k in ERROS}
        n_comp = 0
        cut_a = cut_t = pas_a = pas_t = 0
        usados = {}
        for cid in ids_all:
            nv = escolhe(cid)
            if nv is None:
                continue
            a = metr(nv, cid)
            b = metr("arm", cid)
            if a is None or b is None:
                continue
            n_comp += 1
            usados[nv] = usados.get(nv, 0) + 1
            cut_a += b["n_cuts"]; cut_t += a["n_cuts"]; pas_a += b["n_steps"]; pas_t += a["n_steps"]
            for k in ERROS:
                for dst, mm in ((erros_max, a), (erros_max_arm, b)):
                    v = mm.get(k)
                    if v is not None and not math.isnan(v) and abs(v) > dst[k][0]:
                        dst[k] = [abs(v), cid]
            dd, ints = compara_fisicas(a, b)
            if ints:
                pr = {k: v for k, v in dd.items() if k in PRIMARIAS}
                kk = max(pr, key=pr.get) if pr else None
                mudou.append({"id": cid, "nivel": nv, "mudancas": {k: list(v) for k, v in ints.items()},
                              "max_desvio_primarias": pr.get(kk), "metrica": kk, "dt": b["dt"], "tau": b["tau"],
                              "dG_sobre_Geq": abs(a["dG_rel_Geq"] - b["dG_rel_Geq"]) if "dG_rel_Geq" in a and "dG_rel_Geq" in b else None})
                continue
            for k, d in dd.items():
                if d > mx.get(k, -1):
                    mx[k], quem[k] = d, cid
        return {"nivel": nome, "niveis_usados": usados, "n_rodadas": n_comp, "max_desvio_rel_fisicas_contra_armazenado": mx, "pior_caso": quem,
                "casos_com_mudanca_inteira": mudou, "erros_max_tight": erros_max, "erros_max_armazenado": erros_max_arm,
                "cortes_armazenado": cut_a, "cortes_tight": cut_t, "passos_armazenado": pas_a, "passos_tight": pas_t}

    R["tight_todas"] = bloco(nivel_ref, REF)                          # L12, com L12b onde L12 nao completa
    R["L12b_todas"] = bloco(lambda cid: FALLBACK if nivel_ref(cid) is not None and os.path.exists(os.path.join(PASTA, FALLBACK, cid + ".newton.json")) else None, FALLBACK)
    # ---- 5. custo do Newton nos selecionados e em todas as rodadas do nivel de referencia
    custo = {}
    for n in NIVEIS:
        its = sol = fl = cut = ste = 0
        k = 0
        for cid in sel:
            e = por_caso.get(cid, {})
            if n in e and "L9" in e and REF in e:
                its += e[n]["its"]; sol += e[n]["solves"]; fl += e[n]["fails"]; cut += e[n]["n_cuts"]; ste += e[n]["n_steps"]; k += 1
        custo[n] = {"n_casos": k, "its": its, "solves": sol, "fails": fl, "cortes": cut, "passos": ste,
                    "its_por_solve": its / max(sol, 1), "its_por_passo": its / max(ste, 1)}
    R["custo_selecionados"] = custo
    # razoes por caso L13/L9 (iteracoes)
    rz = {n: [por_caso[c][n]["its"] / por_caso[c]["L9"]["its"] for c in sel if c in por_caso and n in por_caso[c] and "L9" in por_caso[c]]
          for n in ("L11", "L12", "L12b", "L13")}
    R["razao_its_por_caso"] = {n: {"min": min(v) if v else None, "max": max(v) if v else None, "media": float(np.mean(v)) if v else None} for n, v in rz.items()}
    # todas as rodadas L13: iteracoes por solve
    itl = []
    for cid in ids_all:
        nw = newton(nivel_ref(cid), cid) if nivel_ref(cid) else None
        if nw:
            itl.append((nw["its"], nw["solves"], nw["fails"], nw["its_max"], nw["n_cuts"]))
    if itl:
        R["custo_tight_todas"] = {"n": len(itl), "its_por_solve": sum(x[0] for x in itl) / sum(x[1] for x in itl),
                                "falhas_newton": sum(x[2] for x in itl), "its_max": max(x[3] for x in itl),
                                "cortes_total": sum(x[4] for x in itl)}
    # ---- 6. identidade do balanco discreto (todos os niveis, todas as rodadas)
    idm, idr = 0.0, None
    sr = sd = 0.0
    for n in NIVEIS:
        for cid in sorted(set(sel) | set(ids_all)):
            nw = newton(n, cid)
            if nw and nw["ident_max_abs_diff"] > idm:
                idm, idr = nw["ident_max_abs_diff"], f"{n}/{cid}"
    R["identidade_balanco"] = {"max_abs_diff_por_passo_rel": idm, "onde": idr}
    # ---- 7. lei de escala salt_err x rtol (selecionados com os 4 niveis)
    esc = []
    for cid in sel[:3]:
        e = por_caso.get(cid, {})
        if "L9" in e:
            esc.append({"id": cid, **{n: e[n]["salt_err_modelo"] for n in NIVEIS if n in e}})
    R["escala_rtol"] = esc
    R["por_caso"] = {cid: {k: ({kk: vv for kk, vv in v.items() if kk != "m"} if isinstance(v, dict) and "m" in v else v)
                           for k, v in e.items()} for cid, e in por_caso.items()}
    # todas as metricas de metricas.metricas, por rodada e nivel (inclui as de interesse fisico: inicio, teto, G_seco, beta, ...)
    linhas_m = []
    for cid in sorted(set(sel) | set(ids_all)):
        for n in ["arm"] + NIVEIS:
            m_ = metr(n, cid) if n != "L9" or cid in sel else None
            if m_ is None:
                continue
            nw = newton(n, cid) if n != "arm" else None
            row = {"nivel": "armazenado" if n == "arm" else n, **{k: v for k, v in m_.items() if not k.startswith("_")}}
            if nw:
                row.update({"newton_its": nw["its"], "newton_solves": nw["solves"], "newton_fails": nw["fails"], "newton_its_max": nw["its_max"]})
            linhas_m.append(row)
    cols_m = []
    for r_ in linhas_m:
        for k in r_:
            if k not in cols_m:
                cols_m.append(k)
    with open(os.path.join(PASTA, "metricas_por_nivel.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["nivel", "id"] + [c for c in cols_m if c not in ("nivel", "id")], extrasaction="ignore")
        w.writeheader()
        for r_ in linhas_m:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r_.items()})
    json.dump(R, open(os.path.join(PASTA, "resumo.json"), "w"), indent=1, default=float)
    # csv por caso/nivel
    with open(os.path.join(PASTA, "resumo_casos.csv"), "w", newline="") as fh:
        cols = ["id", "nivel", "rtol", "atol", "salt_err_modelo", "salt_err_celula_max", "ceil_dev", "water_err_modelo_global",
                "bal_CO2_max", "n_steps", "n_cuts", "its", "solves", "fails", "its_por_solve"]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for cid, e in por_caso.items():
            if e["armazenado"]:
                w.writerow({"id": cid, "nivel": "armazenado", "rtol": 1e-9, "atol": 1e-11, **{k: e["armazenado"].get(k) for k in ("salt_err_modelo", "salt_err_celula_max", "n_steps", "n_cuts")}})
            for n in NIVEIS:
                if n in e:
                    w.writerow({"id": cid, "nivel": n, "rtol": TOL[n][0], "atol": TOL[n][1], **{k: e[n][k] for k in cols[4:]}})
    print("resumo gravado:", len(por_caso), "casos;", R["tight_todas"]["n_rodadas"], "rodadas do nivel de referencia comparadas com o armazenado")
    return R


if __name__ == "__main__":
    R = main()
    print(json.dumps({k: R[k] for k in ("reproducao_L9",) if k in R}, indent=1, default=float)[:1500])
    print(json.dumps(R["tight_todas"]["erros_max_tight"], indent=1, default=float)[:1500])
    print(json.dumps(R["desvio_fisicas_contra_L9"]["L12"], indent=1, default=float)[:2500])
