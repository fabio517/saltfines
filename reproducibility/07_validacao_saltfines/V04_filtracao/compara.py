# -*- coding: utf-8 -*-
"""V04 - comparacao saltfines x PHREEQC na filtracao profunda de finos: metricas, criterios, figuras.

Uso (depois de gera_f3.py, roda_phreeqc.py e roda_saltfines.py --bloco a / --bloco b):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V04_filtracao
    python3 compara.py

Nao roda Firedrake. Le resultados/phreeqc_*.json e resultados/saltfines_*.json|csv; reimplementacao
independente do esquema em ref_dg0.py (numpy puro). Escreve resultados/*.csv|json, resultados/veredito.json
(via comum.vcomum.veredito) e figuras/*.png.

Convencoes (ver LEIAME.md, secao de desvios):
  G = psi_fines * P e o fluxo fracionario de finos (a grandeza que o P1 impoe na entrada e que a lei de
  retencao multiplica); psi_fines = 1/(1 - P) em salmoura monofasica com chi_gas_fines = 0.
  Regime permanente do bloco a: t = 4 PV (a 1,5 PV o transiente do N = 40 ainda vale 2e-3).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import ref_dg0 as R  # noqa: E402

RES = os.path.join(AQUI, "resultados")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V04"
NS = (40, 80, 160, 320)
CRS = (0.5, 1.0)
LAM, LCOMP, PHI0, U = 0.04, 100.0, 0.30, 1.0
LAM_PH, L_PH, C0_PH = 2.0, 2.0, 0.1
G0_A, G0_B, B_LAM = 1.0e-6, 1.0e-4, 500.0
PV_SS = 4.0                      # regime permanente do bloco a
PV_A = (1.5, 2.0, 3.0, 4.0)
PV_B = (0.5, 1.0, 1.5, 2.0)
BAT_F3 = os.path.join(vc.BATERIA, "05_finos_e_troca_ionica", "resultados", "F3_x.csv")


def tag(pv):
    return f"{pv:g}".replace(".", "p")


def ler_json(nome):
    return json.load(open(os.path.join(RES, nome + ".json")))


def sf_run(bloco, N, Cr):
    base = f"saltfines_{bloco}_N{N}_Cr{Cr:g}"
    d = ler_json(base)
    cols = {k: np.array([np.nan if v is None else v for v in vals], float) for k, vals in
            _cols_from_csv(os.path.join(RES, base + ".csv")).items()}
    return cols, d["meta"]["resumo"]


def _cols_from_csv(path):
    import csv
    with open(path) as fh:
        rd = csv.DictReader(fh)
        out = {k: [] for k in rd.fieldnames}
        for r in rd:
            for k in out:
                out[k].append(float(r[k]) if r[k] != "" else None)
    return out


def ph_rows(nome):
    return ler_json("phreeqc_" + nome)["dados"]


def ph_perfil(rows, shift):
    r = sorted([x for x in rows if x["shift"] == shift], key=lambda x: x["cell"])
    return (np.array([x["cell"] for x in r]), np.array([x["c_Fn"] for x in r]),
            np.array([x["kin_Fn"] / x["water_kg"] for x in r]))


def V(metrica, valor, referencia, tolerancia, passou, classe="none", **kw):
    return vc.veredito(TESTE, metrica, valor, referencia, tolerancia, passou, classe, **kw)


def l2rel(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


# ---------------------------------------------------------------------------
# 0. Ponte com a bateria e independencia de cenario
# ---------------------------------------------------------------------------
def ponte():
    import csv
    bat = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(BAT_F3))]
    bat1 = [r for r in bat if r["variante"] == 1 and r["shift"] == 80]
    loc = [r for r in ph_rows("F3_bateria_copia") if r["variante"] == 1 and r["shift"] == 80]
    c_bat = max(bat1, key=lambda r: r["x_face_m"])["c_Fn_g_kgw"] / 0.1
    c_loc = max(loc, key=lambda r: r["x_face_m"])["c_Fn_g_kgw"] / 0.1
    m_bat = sum(r["S_retido_g"] for r in bat1)
    m_loc = sum(r["S_retido_g"] for r in loc)
    out = {"c_saida_c0_bateria": c_bat, "c_saida_c0_local": c_loc, "exp_m4": math.exp(-4),
           "massa_retida_bateria": m_bat, "massa_retida_local": m_loc, "massa_retida_M2": 6.98866}
    V("ponte_bateria_saida_c0", c_loc, c_bat, 1e-4,
      abs(c_loc / c_bat - 1) <= 1e-4, "none", criterio="|local/bateria - 1| <= 1e-4 (CSV com 5 algarismos)",
      nota=f"saida/c0: local {c_loc:.7e}, CSV da bateria {c_bat:.5e}, e^-4 = {math.exp(-4):.7e} (M2: 1,8316e-2)")
    V("ponte_bateria_massa_retida_2PV", m_loc, m_bat, 1e-4, abs(m_loc / m_bat - 1) <= 1e-4, "none",
      criterio="|local/bateria - 1| <= 1e-4", nota=f"g retidos em 2 PV: local {m_loc:.5f}, CSV {m_bat:.5f}, M2 6,98866")
    # independencia de cenario: F3 da bateria (60 C, 148,04 atm, 2 m) x v04a_F3_N40 (50 C, 150 atm, 2,5568 m)
    nova = {int(r["cell"]): r for r in ph_rows("v04a_F3_N40") if r["shift"] == 80}
    dif = max(abs(nova[int(round(r["x_face_m"] / 0.05))]["c_Fn"] - r["c_Fn_g_kgw"]) / 0.1 for r in loc)
    difS = max(abs(nova[int(round(r["x_face_m"] / 0.05))]["kin_Fn"] - r["S_retido_g"]) /
               max(r["S_retido_g"], 1e-30) for r in loc if r["S_retido_g"] > 0)
    out["dif_cenario_c"], out["dif_cenario_S"] = dif, difS
    V("ponte_cenario_independente", max(dif, difS), 0.0, 1e-4, max(dif, difS) <= 1e-4, "none",
      criterio="max |c, S| (50 C, 2,5568 m, 15 algarismos) - (60 C, 2 m, 5 algarismos) <= 1e-4 (relativo)",
      nota=f"c: {dif:.2e} (rel. a c0); S: {difS:.2e} (rel.). A copia fiel da bateria imprime 5 algarismos; "
           "Fn nao tem quimica: o cenario so entra por TOT(water)")
    return out


# ---------------------------------------------------------------------------
# a. Lei discreta (linear)
# ---------------------------------------------------------------------------
def phreeqc_a():
    tab = []
    for N in NS:
        dx = L_PH / N
        rows = ph_rows(f"v04a_F3_N{N}")
        cell, c, S = ph_perfil(rows, 2 * N)
        c_face = C0_PH * np.exp(-LAM_PH * cell * dx)
        err = np.abs(c[1:] / c_face[1:] - 1)
        e1 = abs(c[0] / (C0_PH * math.exp(-LAM_PH * dx / 2)) - 1)
        q = 1 - math.exp(-LAM_PH * dx)
        i = cell[1:]
        S_ex = (2 * N - i + 1) * C0_PH * np.exp(-LAM_PH * (i - 1) * dx) * q
        eS = np.max(np.abs(S[1:] / S_ex - 1))
        tab.append({"N": N, "lambda_dx": LAM_PH * dx, "erro_face_max": float(err.max()),
                    "erro_celula1_meio_dx": float(e1), "erro_S_discreto_max": float(eS),
                    "R_out_PHREEQC": float(c[-1] / (C0_PH * math.exp(-4)))})
    emax = max(t["erro_face_max"] for t in tab)
    V("phreeqc_faces_vs_exp", emax, 0.0, 5e-5, emax <= 5e-5, "none",
      criterio="max_i |c_i/(c0 e^(-lambda i dx)) - 1| <= 5e-5, N = 40..320, 2 PV",
      nota="; ".join(f"N={t['N']}: {t['erro_face_max']:.1e}" for t in tab) +
           ". Limite do CLI: convergence_tolerance do PHREEQC")
    e1 = max(t["erro_celula1_meio_dx"] for t in tab)
    V("phreeqc_celula1_meio_dx", e1, 0.0, None, None, "none",
      nota="celula 1: c_1 = c0 exp(-lambda dx/2) (cinetica da celula de entrada usa dt/2; manual p. 245); "
           "registrado, nao avaliado")
    V("phreeqc_S_discreto", max(t["erro_S_discreto_max"] for t in tab), 0.0, 5e-5,
      max(t["erro_S_discreto_max"] for t in tab) <= 5e-5, "none",
      criterio="S_i = (n-i+1) c0 e^(-lambda(i-1)dx)(1-e^(-lambda dx)) <= 5e-5",
      nota="retido por celula, i >= 2, 2 PV")
    return tab


def saltfines_a():
    """Metricas do bloco a por (N, Cr). Devolve a tabela e os perfis."""
    tab, perfis = [], {}
    for Cr in CRS:
        for N in NS:
            cols, res = sf_run("a", N, Cr)
            dx = LCOMP / N
            ref = R.roda(N, Cr, 0.0, G0_A, PV_A, ideal=False, guarda_serie=False)
            linha = {"N": N, "Cr": Cr, "lambda_dx": LAM * dx, "n_cuts": res["n_cuts"],
                     "fines_err_in": res["fines_err_in"], "e_passo_P_max": res["e_passo_P_max"],
                     "e_passo_Sf_max": res["e_passo_Sf_max"], "newton_its_max": res["newton_its_max"],
                     "residuo_acumulado_P": res["residuo_acumulado_P"],
                     "residuo_acumulado_Sf": res["residuo_acumulado_Sf"],
                     "entrada_acumulada_P": res["entrada_acumulada_P"],
                     "saida_acumulada_P": res["saida_acumulada_P"],
                     "inercia": res["inercia_max_desvio"]}
            for pv in PV_A:
                t = tag(pv)
                P, Sf, g, lam, G = (cols[f"{k}_{t}PV"] for k in ("P", "Sf", "g_pore", "lam_amp", "G"))
                Gm = np.concatenate(([G0_A], G[:-1]))
                Pm = np.concatenate(([G0_A], P[:-1]))
                linha[f"e_code_G_{t}PV"] = float(np.max(np.abs(G * (1 + g * LAM * lam * dx) - Gm)) / G0_A)
                linha[f"e_code_literal_{t}PV"] = float(np.max(np.abs(P * (1 + g * LAM * lam * dx) - Pm)) / G0_A)
                rp = ref["perfis"][pv]
                linha[f"ref_P_{t}PV"] = float(np.max(np.abs(P - rp["P"])) / G0_A)
                linha[f"ref_Sf_{t}PV"] = float(np.max(np.abs(Sf - rp["Sf"])) / np.max(rp["Sf"]))
                linha[f"g_pore_min_{t}PV"] = float(g.min())
                linha[f"Sf_max_{t}PV"] = float(Sf.max())
            t = tag(PV_SS)
            P, Sf, g, lam, G = (cols[f"{k}_{t}PV"] for k in ("P", "Sf", "g_pore", "lam_amp", "G"))
            x = cols["x"]
            # R_out
            R_law = (1 + LAM * dx) ** (-N) * math.exp(LAM * LCOMP)
            R_pred = float(np.prod(1.0 / (1 + g * LAM * lam * dx)) * math.exp(LAM * LCOMP))
            linha["R_out_lei_g1"] = R_law
            linha["R_out_pred_g_medido"] = R_pred
            linha["R_out_G"] = float(G[-1] / (G0_A * math.exp(-LAM * LCOMP)))
            linha["R_out_P_literal"] = float(P[-1] / (G0_A * math.exp(-LAM * LCOMP)))
            linha["R_out_dev_corrigido"] = abs(linha["R_out_G"] / R_pred - 1)
            linha["R_out_dev_literal"] = abs(linha["R_out_P_literal"] / R_law - 1)
            # L_p
            xs = x
            slope = np.polyfit(xs, np.log(G), 1)[0]
            Gpred = G0_A * np.cumprod(1.0 / (1 + g * LAM * lam * dx))
            slope_pred = np.polyfit(xs, np.log(Gpred), 1)[0]
            linha["L_p"] = -1.0 / slope
            linha["L_p_pred_g_medido"] = -1.0 / slope_pred
            linha["L_p_lei_g1"] = dx / math.log1p(LAM * dx)
            linha["L_p_vies_vs_1_lambda"] = (-1.0 / slope) * LAM - 1
            linha["L_p_vies_analitico"] = LAM * dx / math.log1p(LAM * dx) - 1
            # lei da retencao: Sf_i = g lambda u G_i (T - tau_i), tau_i = i phi0 dx/(u (1 + lambda dx))
            T = PV_SS / (U / (PHI0 * LCOMP))
            i = np.arange(1, N + 1)
            tau = i * PHI0 * dx / (U * (1 + LAM * dx))
            Sf_lei = g * LAM * U * G * (T - tau)
            linha["Sf_lei_atraso_dev_4PV"] = float(np.max(np.abs(Sf / Sf_lei - 1)))
            T2 = 2.0 / (U / (PHI0 * LCOMP))
            g2, G2, Sf2 = cols["g_pore_2PV"], cols["G_2PV"], cols["Sf_2PV"]
            linha["Sf_lei_atraso_dev_2PV"] = float(np.max(np.abs(Sf2 / (g2 * LAM * U * G2 * (T2 - tau)) - 1)))
            linha["tau_cont_sobre_tau_discreto"] = 1 + LAM * dx
            # lei de R_out e L_p contra a reimplementacao independente (mesmos fechamentos)
            Gref = ref["perfis"][PV_SS]["G"]
            linha["R_out_ref"] = float(Gref[-1] / (G0_A * math.exp(-LAM * LCOMP)))
            linha["R_out_dev_ref"] = abs(linha["R_out_G"] / linha["R_out_ref"] - 1)
            linha["L_p_ref"] = -1.0 / np.polyfit(xs, np.log(Gref), 1)[0]
            linha["L_p_dev_ref"] = abs(linha["L_p"] / linha["L_p_ref"] - 1)
            linha["L_p_dev_lei_g1"] = abs(linha["L_p"] / linha["L_p_lei_g1"] - 1)
            linha["R_out_efeito_g"] = R_pred / R_law - 1
            # residuo da lei em regime "permanente" explicado pela perda de porosidade e pela deriva de P:
            # u/dx R_i + d(phi P)_i/dt = 0, com d(phi P)/dt de (3 PV, 4 PV)
            phiP = lambda pv: cols[f"phi_{tag(pv)}PV"] * cols[f"P_{tag(pv)}PV"]
            dphiP = (phiP(4.0) - phiP(3.0)) / ((4.0 - 3.0) / (U / (PHI0 * LCOMP)))
            Gm4 = np.concatenate(([G0_A], G[:-1]))
            Ri = G * (1 + g * LAM * lam * dx) - Gm4
            linha["e_code_G_residuo_sem_correcao"] = float(np.max(np.abs(Ri)) / G0_A)
            linha["e_code_G_explicado_acumulacao"] = float(np.max(np.abs(Ri + dx / U * dphiP)) / G0_A)
            # equacoes completas por passo na janela t >= 1.5 PV (serie por passo)
            sr = np.genfromtxt(os.path.join(RES, f"saltfines_a_N{N}_Cr{Cr:g}_serie.csv"), delimiter=",", names=True)
            m15 = sr["pv"] >= 1.5 - 1e-9
            linha["e_passo_P_t15"] = float(sr["e_passo_P"][m15].max())
            linha["e_passo_Sf_t15"] = float(sr["e_passo_Sf"][m15].max())
            # balanco de finos: explicacao pelo residuo de Newton
            pred = (res["residuo_acumulado_P"] + res["residuo_acumulado_Sf"]) / res["entrada_acumulada_P"]
            linha["fines_err_in_previsto_residuo"] = float(pred)
            tab.append(linha)
            perfis[(N, Cr)] = cols
    return tab, perfis


def ordem_pares(valores, ldx):
    r = [v - 1.0 for v in valores]
    return [math.log(r[k] / r[k + 1]) / math.log(ldx[k] / ldx[k + 1]) for k in range(len(r) - 1)]


def avalia_a(tab_a):
    por = lambda Cr: [t for t in tab_a if t["Cr"] == Cr]
    # --- e_code: tres leituras ---------------------------------------------------------------
    for Cr in CRS:
        lit = max(t["e_code_literal_4PV"] for t in por(Cr))
        V(f"e_code_literal_Cr{Cr:g}", lit, 0.0, 1e-12, lit <= 1e-12, "E", dt=f"Cr={Cr:g}",
          criterio="e_code como escrito na matriz: max_i |P_i(1 + g lambda lam dx) - P_(i-1)|/c0 <= 1e-12 (4 PV)",
          nota="; ".join(f"N={t['N']}: {t['e_code_literal_4PV']:.2e}" for t in por(Cr)) +
               ". Desvio ~ G0 = 1e-6: a lei do saltfines transporta G = psi_fines P com psi_fines = 1/(1 - P) "
               "(volume dos finos em suspensao sai de S_l); a forma da matriz usa psi = 1")
    for Cr in CRS:
        emax = max(t["e_code_G_4PV"] for t in por(Cr))
        V(f"e_code_com_psi_Cr{Cr:g}", emax, 0.0, 1e-12, emax <= 1e-12, "E", dt=f"Cr={Cr:g}",
          criterio="idem com G = psi_fines P no lugar de P (4 PV)",
          nota="; ".join(f"N={t['N']}: {t['e_code_G_4PV']:.2e}" for t in por(Cr)) +
               ". Resto = (dx/u) d(phi P)/dt: a perda de porosidade por Sf e a deriva de P no tempo, ~ lambda dx P")
        ex = max(t["e_code_G_explicado_acumulacao"] for t in por(Cr))
        sem = max(t["e_code_G_residuo_sem_correcao"] for t in por(Cr))
        V(f"e_code_explicado_Cr{Cr:g}", ex, sem, 1e-3 * sem, ex <= 1e-3 * sem, "none", dt=f"Cr={Cr:g}",
          criterio="residuo apos somar (dx/u) d(phi P)/dt (diferenca finita 3-4 PV) <= 1e-3 do residuo sem correcao",
          nota="; ".join(f"N={t['N']}: {t['e_code_G_residuo_sem_correcao']:.2e} -> {t['e_code_G_explicado_acumulacao']:.1e}"
                         for t in por(Cr)))
    ep = max(max(t["e_passo_P_t15"], t["e_passo_Sf_t15"]) for t in tab_a)
    V("e_code_equacao_completa_t_ge_1p5PV", ep, 0.0, 1e-12, ep <= 1e-12, "none",
      criterio="residuo por passo das equacoes completas de P e Sf (phi, psi, g, lam_amp reconstruidos) <= 1e-12, "
               "t >= 1,5 PV, 8 rodadas",
      nota=f"P: max {max(t['e_passo_P_t15'] for t in tab_a):.1e}; Sf: max {max(t['e_passo_Sf_t15'] for t in tab_a):.1e} "
           "(P normalizado por u G0/dx, Sf por lambda u G0)")
    t40 = [t for t in tab_a if t["N"] == 40]
    trans = []
    for t in t40:
        c, _ = sf_run("a", 40, t["Cr"])
        ss = G0_A * (1 + LAM * LCOMP / 40) ** (-np.arange(1, 41))
        trans.append({"Cr": t["Cr"], **{f"dev_rel_{tag(pv)}PV": float(np.max(np.abs(c[f"G_{tag(pv)}PV"] / ss - 1)))
                                        for pv in PV_A}})
    V("e_code_transiente_N40", [x["dev_rel_1p5PV"] for x in trans], 0.0, 1e-12, None, "none",
      criterio="registrado: desvio relativo maximo de G_i ao permanente discreto (1 + lambda dx)^-i, N = 40, Cr = 0,5 e 1",
      nota="; ".join(f"Cr={x['Cr']:g}: 1,5 PV {x['dev_rel_1p5PV']:.1e}, 2 PV {x['dev_rel_2PV']:.1e}, "
                     f"3 PV {x['dev_rel_3PV']:.1e}, 4 PV {x['dev_rel_4PV']:.1e}" for x in trans) +
           ". A 1,5 PV o regime nao foi atingido (e_code em G a 1,5 PV: " +
           ", ".join(f"{x['e_code_G_1p5PV']:.1e}" for x in t40) + "); ver desvio 1")
    # --- R_out -------------------------------------------------------------------------------
    dev_l = max(t["R_out_dev_literal"] for t in tab_a)
    V("R_out_literal_g1", dev_l, 0.0, 1e-8, dev_l <= 1e-8, "E",
      criterio="|P_N/(c0 e^-lambda L) / [(1 + lambda dx)^-N e^(lambda L)] - 1| <= 1e-8 (forma literal, g = 1)",
      nota=f"efeito de g_pore (Sf em 4 PV) sozinho: {max(abs(t['R_out_efeito_g']) for t in tab_a):.2e}; o resto e "
           "psi_fines e perda de porosidade (~1e-6). Tolerancia de 1e-8 incompativel com g_pore >= 1 - 1e-5 da propria matriz")
    dev_c = max(t["R_out_dev_corrigido"] for t in tab_a)
    V("R_out_lei_g_medido", dev_c, 0.0, 1e-8, dev_c <= 1e-8, "E",
      criterio="|R_out/[prod_i (1 + g_i lambda dx)^-1 e^(lambda L)] - 1| <= 1e-8, 8 rodadas, 4 PV",
      nota="lei discreta com o g_pore medido, ainda sem psi e sem d(phi P)/dt; " + "; ".join(
          f"N={t['N']},Cr={t['Cr']:g}: {t['R_out_dev_corrigido']:.1e}" for t in tab_a if t["N"] in (40, 320)))
    dr = max(t["R_out_dev_ref"] for t in tab_a)
    V("R_out_vs_ref_independente", dr, 0.0, 1e-8, dr <= 1e-8, "none",
      criterio="|R_out_saltfines/R_out_ref - 1| <= 1e-8, ref = ref_dg0.py com os mesmos fechamentos (4 PV, 8 rodadas)",
      nota="a reimplementacao reproduz a pequena diferenca em relacao a lei nua (g, psi, phi)")
    r40 = [t for t in tab_a if t["N"] == 40]
    V("R_out_N40_1p2063", r40[0]["R_out_G"], 1.2063, 5e-5, abs(r40[0]["R_out_G"] / 1.2063 - 1) <= 5e-5, "none",
      criterio="R_out(N = 40) = 1,2063 (+20,6 % da bateria) a 5e-5",
      nota=f"lei: {r40[0]['R_out_lei_g1']:.6f}; medido (G): {r40[0]['R_out_G']:.6f}")
    for Cr in CRS:
        Rm = [t["R_out_G"] for t in por(Cr)]
        ldx = [t["lambda_dx"] for t in por(Cr)]
        pares = ordem_pares(Rm, ldx)
        ok = all(abs(p - 1.0) <= 0.05 for p in pares)
        V(f"R_out_ordem_Cr{Cr:g}", pares, 1.0, 0.05, ok, "none", dt=f"Cr={Cr:g}",
          criterio="ordem de R_out - 1 em lambda dx: 1,00 +- 0,05 em cada par de malhas",
          nota="pares 40-80, 80-160, 160-320; R_out - 1 = " + ", ".join(f"{r - 1:.4f}" for r in Rm))
    # --- L_p ----------------------------------------------------------------------------------
    d1 = max(t["L_p_dev_lei_g1"] for t in tab_a)
    V("L_p_vs_dx_sobre_ln1_lambda_dx", d1, 0.0, 1e-4, d1 <= 1e-4, "none",
      criterio="|L_p/[dx/ln(1 + lambda dx)] - 1| <= 1e-4 (criterio acrescentado; a matriz so pede o registro)",
      nota="L_p = -1/inclinacao de ln G contra x (centros); L_p/(1/lambda) = " + ", ".join(
          f"{t['L_p'] * LAM:.5f}" for t in por(1.0)) + " (N = 40..320); analitico " + ", ".join(
          f"{1 + t['L_p_vies_analitico']:.5f}" for t in por(1.0)) + "; tolerancia cobre g (2e-5) e psi, phi (1e-6)")
    dr = max(t["L_p_dev_ref"] for t in tab_a)
    V("L_p_vs_ref_independente", dr, 0.0, 1e-8, dr <= 1e-8, "none",
      criterio="|L_p/L_p,ref - 1| <= 1e-8 (4 PV, 8 rodadas)")
    # Sf lei
    ds = max(t["Sf_lei_atraso_dev_4PV"] for t in tab_a)
    V("Sf_lei_retencao_atraso", ds, 0.0, 1e-4, ds <= 1e-4, "none",
      criterio="max_i |Sf_i/[g lambda u G_i (T - tau_i)] - 1| <= 1e-4 (4 PV); tau_i = i phi0 dx/(u(1 + lambda dx))",
      nota="tau_i derivado do momento de primeira ordem do esquema (confirmado a 1e-15 em ref_dg0.py); a "
           "tolerancia cobre g(t) variavel (1 - g <= 2e-5). O atraso discreto e 1/(1 + lambda dx) do contínuo.")
    # Cr
    # (perfis comparados em main)
    # balanco
    fe = max(abs(t["fines_err_in"]) for t in tab_a)
    # inercia
    ine = max(max(t["inercia"][k] for k in ("C", "A", "M", "Sa", "D", "N")) for t in tab_a)
    V("campos_inertes_bloco_a", ine, 0.0, 1e-15, ine <= 1e-15, "none",
      criterio="C, A, M, Sa, D, N identicamente nulos (max |campo| <= 1e-15)",
      nota="Y e um tracador passivo (entrada de Y = 0), nao e comparado")
    V("n_cuts_bloco_a", max(t["n_cuts"] for t in tab_a), 0, 0, max(t["n_cuts"] for t in tab_a) == 0, "none",
      criterio="n_cuts == 0 nas 8 rodadas")
    return fe


def cr_independencia(perfis):
    out = []
    for N in NS:
        a, b = perfis[(N, 0.5)], perfis[(N, 1.0)]
        t = tag(PV_SS)
        lit = float(np.max(np.abs(a[f"G_{t}PV"] - b[f"G_{t}PV"])) / G0_A)
        dx = LCOMP / N
        # forma corrigida: desvio relativo de cada perfil em relacao a lei com o seu g medido
        def dev(c):
            Gp = G0_A * np.cumprod(1.0 / (1 + c[f"g_pore_{t}PV"] * LAM * c[f"lam_amp_{t}PV"] * dx))
            return c[f"G_{t}PV"] / Gp - 1
        cor = float(np.max(np.abs(dev(a) - dev(b))))
        out.append({"N": N, "dif_literal": lit, "dif_desvio_da_lei": cor})
    m = max(o["dif_literal"] for o in out)
    V("Cr_independencia_perfil_permanente", m, 0.0, 1e-10, m <= 1e-10, "none",
      criterio="max_i |G_i(Cr = 0,5) - G_i(Cr = 1)|/G0 <= 1e-10, 4 PV, cada N",
      nota="; ".join(f"N={o['N']}: {o['dif_literal']:.1e}" for o in out) +
           ". O g_pore difere entre Cr (Sf acumulado depende do atraso discreto), 1e-5 em g.")
    return out


def avalia_balanco_e_ref(tab_a, tab_b, fe_a):
    fe_b = max(abs(t["fines_err_in"]) for t in tab_b)
    fe = max(fe_a, fe_b)
    # explicacao pelo residuo de Newton
    razoes = [abs(t["fines_err_in"] - t["fines_err_in_previsto_residuo"]) for t in tab_a + tab_b]
    V("fines_err_in", fe, 0.0, 1e-12, fe <= 1e-12, "M",
      criterio="|fines_err_in| <= 1e-12 em todas as rodadas (a e b)",
      nota=f"max bloco a {fe_a:.1e} (N = 320, Cr = 0,5), bloco b {fe_b:.1e}. Origem: tolerancia do Newton do pacote "
           "(snes_atol 1e-11 sobre residuo escalado por 1e-6, o piso de escala de P com alpha_diss = c_e = 0), "
           "somada em 2560 passos com G0 = 1e-6; ver a linha seguinte")
    mr = max(razoes)
    V("fines_err_in_menos_residuo_Newton", mr, 0.0, 1e-12, mr <= 1e-12, "none",
      criterio="|fines_err_in - (soma dt dx sum_i (rP + rSf))/entrada| <= 1e-12, 16 rodadas",
      nota="o desvio de balanco e reproduzido pelo residuo de Newton acumulado das equacoes reconstruidas; "
           "nao ha defeito de conservacao no esquema")
    eb = max(max(t["e_passo_P_t15"], t["e_passo_Sf_t15"]) for t in tab_b)
    V("e_code_equacao_completa_bloco_b_t_ge_1p5PV", eb, 0.0, 1e-12, eb <= 1e-12, "none",
      criterio="residuo por passo das equacoes completas de P e Sf (com lam_amp), t >= 1,5 PV, 8 rodadas",
      nota=f"P: max {max(t['e_passo_P_t15'] for t in tab_b):.1e}; Sf: max {max(t['e_passo_Sf_t15'] for t in tab_b):.1e}. "
           "O maximo sobre todos os passos (1o passo) chega a 3,5e-10: tolerancia do Newton, ver linhas e_passo_*")
    for tb, nome in ((tab_a, "a"), (tab_b, "b")):
        V(f"e_passo_P_max_bloco_{nome}", max(t["e_passo_P_max"] for t in tb), 0.0, None, None, "none",
          nota="max por passo e celula de |residuo da equacao de P reconstruido|*dx/(u G0); registrado")
        V(f"e_passo_Sf_max_bloco_{nome}", max(t["e_passo_Sf_max"] for t in tb), 0.0, None, None, "none",
          criterio="registrado (todos os passos, inclusive o 1o)",
          nota="idem para a equacao de Sf, normalizado por lambda u G0")
    for nome, tb, pvs in (("a", tab_a, PV_A), ("b", tab_b, PV_B)):
        eP = max(t[f"ref_P_{tag(pv)}PV"] for t in tb for pv in pvs)
        eS = max(t[f"ref_Sf_{tag(pv)}PV"] for t in tb for pv in pvs)
        V(f"ref_independente_P_bloco_{nome}", eP, 0.0, 1e-8, eP <= 1e-8, "none",
          criterio="max |P_saltfines - P_ref|/G0 <= 1e-8, todos os PV, 8 rodadas",
          nota="ref = ref_dg0.py (numpy puro, mesmos fechamentos); tolerancia pelo SNES (rtol 1e-9, atol 1e-11)")
        V(f"ref_independente_Sf_bloco_{nome}", eS, 0.0, 1e-8, eS <= 1e-8, "none",
          criterio="max |Sf_saltfines - Sf_ref|/max Sf_ref <= 1e-8, todos os PV, 8 rodadas")


# ---------------------------------------------------------------------------
# b. Lei nao linear
# ---------------------------------------------------------------------------
def bloco_b():
    tab, perfis = [], {}
    ph = {N: ph_rows(f"v04b_filtracao_amplificada_N{N}") for N in NS}
    for Cr in CRS:
        for N in NS:
            cols, res = sf_run("b", N, Cr)
            dx = LCOMP / N
            ref = R.roda(N, Cr, B_LAM, G0_B, PV_B, ideal=False)
            ideal = R.roda(N, Cr, B_LAM, G0_B, PV_B, ideal=True)
            lin = R.roda(N, Cr, 0.0, G0_B, PV_B, ideal=True)
            linha = {"N": N, "Cr": Cr, "lambda_dx": LAM * dx, "n_cuts": res["n_cuts"],
                     "fines_err_in": res["fines_err_in"], "e_passo_P_max": res["e_passo_P_max"],
                     "e_passo_Sf_max": res["e_passo_Sf_max"], "newton_its_max": res["newton_its_max"],
                     "residuo_acumulado_P": res["residuo_acumulado_P"],
                     "residuo_acumulado_Sf": res["residuo_acumulado_Sf"],
                     "entrada_acumulada_P": res["entrada_acumulada_P"], "inercia": res["inercia_max_desvio"]}
            linha["fines_err_in_previsto_residuo"] = float(
                (res["residuo_acumulado_P"] + res["residuo_acumulado_Sf"]) / res["entrada_acumulada_P"])
            sr = np.genfromtxt(os.path.join(RES, f"saltfines_b_N{N}_Cr{Cr:g}_serie.csv"), delimiter=",", names=True)
            m15 = sr["pv"] >= 1.5 - 1e-9
            linha["e_passo_P_t15"] = float(sr["e_passo_P"][m15].max())
            linha["e_passo_Sf_t15"] = float(sr["e_passo_Sf"][m15].max())
            for pv in PV_B:
                t = tag(pv)
                shift = int(round(pv * N))
                cell, c, M = ph_perfil(ph[N], shift)
                S_ph = PHI0 * M
                Sf, P, G = cols[f"Sf_{t}PV"], cols[f"P_{t}PV"], cols[f"G_{t}PV"]
                rp = ref["perfis"][pv]
                linha[f"ref_P_{t}PV"] = float(np.max(np.abs(P - rp["P"])) / G0_B)
                linha[f"ref_Sf_{t}PV"] = float(np.max(np.abs(Sf - rp["Sf"])) / np.max(rp["Sf"]))
                linha[f"L2_Sf_sf_vs_ph_{t}PV"] = l2rel(Sf, S_ph)
                linha[f"L2_Sf_sf_vs_ph_sem1_{t}PV"] = l2rel(Sf[1:], S_ph[1:])
                linha[f"L2_Sf_ideal_vs_ph_{t}PV"] = l2rel(ideal["perfis"][pv]["Sf"], S_ph)
                linha[f"L2_Sf_ref_vs_ph_{t}PV"] = l2rel(rp["Sf"], S_ph)
                linha[f"L2_Sf_linear_vs_ph_{t}PV"] = l2rel(lin["perfis"][pv]["Sf"], S_ph)
                linha[f"L2_c_sf_vs_ph_{t}PV"] = l2rel(G, c)
                linha[f"L2_Sf_sf_vs_ideal_{t}PV"] = l2rel(Sf, ideal["perfis"][pv]["Sf"])
                linha[f"Sf_max_{t}PV"] = float(Sf.max())
                linha[f"g_pore_min_{t}PV"] = float(cols[f"g_pore_{t}PV"].min())
                linha[f"lam_amp_max_{t}PV"] = float(cols[f"lam_amp_{t}PV"].max())
                linha[f"c_saida_sobre_c0_sf_{t}PV"] = float(G[-1] / G0_B)
                linha[f"c_saida_sobre_c0_ph_{t}PV"] = float(c[-1] / 1e-4)
            tab.append(linha)
            perfis[(N, Cr)] = {"cols": cols, "ph": {}}
    # sensibilidade do PHREEQC a -tol
    sens = []
    for N in (40, 160):
        base = ph_perfil(ph[N], 2 * N)[2]
        for tol in ("1e-10", "1e-14"):
            alt = ph_perfil(ph_rows(f"v04b_sens_tol{tol}_N{N}"), 2 * N)[2]
            sens.append({"N": N, "tol": tol, "L2_rel_Sf_vs_base_tol1e-12": l2rel(alt, base)})
    return tab, sens, ph


def richardson(d):
    """d: lista para N = 40, 80, 160, 320. Devolve ordens dos pares e a extrapolacao de 1a ordem."""
    ordens = [math.log2(d[k] / d[k + 1]) for k in range(len(d) - 1)]
    ext = 2.0 * d[-1] - d[-2]
    return ordens, ext


def avalia_b(tab_b, sens):
    por = lambda Cr: [t for t in tab_b if t["Cr"] == Cr]
    resumo = []
    for Cr in CRS:
        d = [t["L2_Sf_sf_vs_ph_2PV"] for t in por(Cr)]
        ordens, ext = richardson(d)
        d1 = [t["L2_Sf_sf_vs_ph_sem1_2PV"] for t in por(Cr)]
        o1, ext1 = richardson(d1)
        di = [t["L2_Sf_ideal_vs_ph_2PV"] for t in por(Cr)]
        oi, exti = richardson(di)
        dl = [t["L2_Sf_linear_vs_ph_2PV"] for t in por(Cr)]
        resumo.append({"Cr": Cr, "d": d, "ordens": ordens, "extrapolada": ext, "d_sem_celula1": d1,
                       "ordens_sem_celula1": o1, "extrapolada_sem_celula1": ext1, "d_ideal": di,
                       "ordens_ideal": oi, "extrapolada_ideal": exti, "d_linear": dl})
        ok = ordens[-1] >= 0.8 and abs(ext) <= 0.01
        V(f"b_L2_Sf_ordem_Cr{Cr:g}", ordens, 0.8, 0.8, ordens[-1] >= 0.8, "none", dt=f"Cr={Cr:g}",
          criterio="ordem do par fino (160-320) >= 0,8; pares 40-80, 80-160, 160-320 reportados",
          nota="d(N) = " + ", ".join(f"{x:.3e}" for x in d))
        V(f"b_L2_Sf_extrapolada_Cr{Cr:g}", ext, 0.0, 0.01, abs(ext) <= 0.01, "none", dt=f"Cr={Cr:g}",
          criterio="|2 d(320) - d(160)| <= 1 % (Richardson de 1a ordem)",
          nota=f"d(320) = {d[-1]:.3e}; sem a celula 1 (dt/2 do PHREEQC): extrapolada {ext1:.3e}, "
               f"ordens {', '.join(f'{x:.2f}' for x in o1)}")
        V(f"b_L2_Sf_esquema_ideal_Cr{Cr:g}", oi, None, None, None, "none", dt=f"Cr={Cr:g}",
          nota="diagnostico: o mesmo esquema DG0 com psi = g = 1, phi = phi0 contra o PHREEQC: d(N) = " +
               ", ".join(f"{x:.3e}" for x in di) + f"; ordens {', '.join(f'{x:.2f}' for x in oi)}; "
               f"extrapolada {exti:.3e}")
        V(f"b_nao_linearidade_resolvida_Cr{Cr:g}", dl[-1] / d[-1], None, None, None, "none", dt=f"Cr={Cr:g}",
          nota=f"d(lei linear, b = 0, vs PHREEQC amplificado) em N = 320: {dl[-1]:.3e}; razao com d(320): "
               f"{dl[-1] / d[-1]:.1f}. O acoplamento lam_amp muda o perfil de Sf em ~{dl[-1] * 100:.0f} %; "
               "o teste o resolve")
    emax = max(t["ref_Sf_" + tag(pv) + "PV"] for t in tab_b for pv in PV_B)
    # faixa de projeto da matriz
    sfm = max(t["Sf_max_2PV"] for t in tab_b)
    gmin = min(t["g_pore_min_2PV"] for t in tab_b)
    lam_max = max(t["lam_amp_max_2PV"] for t in tab_b)
    V("b_faixa_de_projeto", [sfm, gmin, lam_max], [6e-4, 0.997, None], None,
      (sfm <= 6e-4 * 1.0 + 1e-12) and (gmin >= 0.997), "none",
      criterio="Sf <= 6e-4 e g_pore >= 0,997 (matriz); lam_amp maximo reportado",
      nota=f"Sf_max = {sfm:.3e}, g_pore_min = {gmin:.5f}, lam_amp_max = {lam_max:.3f} (B Sf/phi0 = {lam_max - 1:.2f})")
    V("b_PHREEQC_sensibilidade_tol", max(s["L2_rel_Sf_vs_base_tol1e-12"] for s in sens), 0.0, 1e-6,
      max(s["L2_rel_Sf_vs_base_tol1e-12"] for s in sens) <= 1e-6, "none",
      criterio="L2 relativo de S entre -tol 1e-10/1e-14 e 1e-12 <= 1e-6",
      nota="; ".join(f"N={s['N']} tol={s['tol']}: {s['L2_rel_Sf_vs_base_tol1e-12']:.1e}" for s in sens))
    V("n_cuts_bloco_b", max(t["n_cuts"] for t in tab_b), 0, 0, max(t["n_cuts"] for t in tab_b) == 0, "none",
      criterio="n_cuts == 0 nas 8 rodadas")
    ine = max(max(t["inercia"][k] for k in ("C", "A", "M", "Sa", "D", "N")) for t in tab_b)
    V("campos_inertes_bloco_b", ine, 0.0, 1e-15, ine <= 1e-15, "none",
      criterio="C, A, M, Sa, D, N identicamente nulos (max |campo| <= 1e-15)")
    return resumo


# ---------------------------------------------------------------------------
# c. Vies analitico
# ---------------------------------------------------------------------------
def vies():
    lam = 0.5
    spec = {200: 12.0, 400: 6.1, 800: 3.1, 1000: 2.5, 1600: 1.6}
    tab = []
    for N, pct in spec.items():
        dx = LCOMP / N
        x = lam * dx
        v = x / math.log1p(x) - 1
        tab.append({"N": N, "dx": dx, "lambda_dx": x, "vies_Lp_pct": 100 * v, "valor_matriz_pct": pct,
                    "L_p": dx / math.log1p(x), "1_sobre_lambda": 1 / lam})
    d = max(abs(t["vies_Lp_pct"] - t["valor_matriz_pct"]) for t in tab)
    V("vies_Lp_resultados_armazenados", d, 0.0, 0.05, d <= 0.05, "none",
      criterio="lambda dx/ln(1 + lambda dx) - 1 (lambda = 0,5) igual aos valores da matriz a 0,05 ponto percentual",
      nota="; ".join(f"N={t['N']}: {t['vies_Lp_pct']:.2f} %" for t in tab) +
           ". Lei verificada em (a); sem rodada nova. v3 armazenado: N = 800 (+3,1 %)")
    return tab


# ---------------------------------------------------------------------------
# Figuras
# ---------------------------------------------------------------------------
def figuras(tab_a, perfis_a, ph_a, tab_b, res_b, tab_c, tab_e):
    import matplotlib.pyplot as plt
    pal = vc.estilo()
    os.makedirs(FIG, exist_ok=True)
    cor = {40: pal[0], 80: pal[1], 160: pal[2], 320: pal[3]}
    # fig 1: perfis permanentes de (a) e desvio relativo
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    xx = np.linspace(0, LCOMP, 400)
    ax[0].semilogy(xx, np.exp(-LAM * xx), "k-", lw=2, label=r"exact $e^{-\lambda x}$")
    for N in NS:
        c = perfis_a[(N, 1.0)]
        ax[0].semilogy(c["x"], c["G_4PV"] / G0_A, ".", ms=4, color=cor[N], label=f"saltfines N={N}")
        dxp = L_PH / N
        cell, cph, _ = ph_a[N]
        ax[0].semilogy(cell * dxp * LCOMP / L_PH, cph / C0_PH, "x", ms=3, color=cor[N], alpha=0.8)
    ax[0].set_xlabel("x (model length)")
    ax[0].set_ylabel(r"$G/G_0$ (saltfines, steady) and $c/c_0$ (PHREEQC, x)")
    ax[0].legend(ncol=1, fontsize=7)
    for N in NS:
        c = perfis_a[(N, 1.0)]
        dx = LCOMP / N
        ax[1].plot(c["x"] + dx / 2, c["G_4PV"] / G0_A / np.exp(-LAM * (c["x"] + dx / 2)) - 1, color=cor[N],
                   label=f"saltfines N={N}")
        dxp = L_PH / N
        cell, cph, _ = ph_a[N]
        ax[1].plot(cell * dxp * LCOMP / L_PH, cph / (C0_PH * np.exp(-LAM_PH * cell * dxp)) - 1, "x", ms=3,
                   color=cor[N])
    ax[1].set_xlabel("x (outlet face of cell i)")
    ax[1].set_ylabel(r"relative deviation from $e^{-\lambda x}$")
    ax[1].legend(fontsize=7)
    fig.suptitle("Deep-bed filtration, linear law: steady profiles at 4 PV (saltfines, Cr = 1) and 2 PV (PHREEQC)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_perfis_permanentes.png"))
    plt.close(fig)
    # fig 2: erro de R_out e do transiente
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ldx = np.array([LAM * LCOMP / N for N in NS])
    for Cr, mk in zip(CRS, ("o", "s")):
        Rm = [next(t for t in tab_a if t["N"] == N and t["Cr"] == Cr)["R_out_G"] for N in NS]
        ax[0].loglog(ldx, np.array(Rm) - 1, mk, label=f"saltfines, Cr={Cr:g}")
    ax[0].loglog(ldx, (1 + ldx) ** (-np.array(NS)) * math.exp(4) - 1, "k-", label=r"law $(1+\lambda dx)^{-N}e^{\lambda L}-1$")
    ax[0].loglog(ldx, 2 * ldx, "k:", label="slope 1")
    ax[0].set_xlabel(r"$\lambda\,dx$")
    ax[0].set_ylabel(r"$R_{out}-1$")
    ax[0].legend(fontsize=7)
    for Cr, ls in zip(CRS, ("-", "--")):
        for N in NS:
            ys = [next(t for t in tab_a if t["N"] == N and t["Cr"] == Cr)[f"e_code_G_{tag(pv)}PV"] for pv in PV_A]
            ax[1].semilogy(PV_A, np.maximum(ys, 1e-17), ls, marker="o", color=cor[N], ms=3,
                           label=f"N={N}, Cr={Cr:g}" if Cr == 1.0 else None)
    ax[1].axhline(1e-12, color="k", lw=0.8)
    ax[1].text(1.52, 2e-12, "1e-12", fontsize=7)
    ax[1].set_xlabel("PV")
    ax[1].set_ylabel(r"$e_{code}$ (law residual, $G=\psi P$)")
    ax[1].legend(fontsize=7)
    fig.suptitle("Outlet ratio error (first order in $\\lambda dx$) and approach to the discrete steady state")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_Rout_e_transiente.png"))
    plt.close(fig)
    # fig 3: perfil de Sf em 2 PV, bloco b
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for N in NS:
        cols, _ = sf_run("b", N, 1.0)
        S_ph = PHI0 * ph_perfil(tab_e[N], 2 * N)[2]
        xs = cols["x"]
        ax[0].plot(xs, cols["Sf_2PV"], color=cor[N], label=f"saltfines N={N}")
        ax[0].plot(xs, S_ph, "x", ms=3, color=cor[N])
    ref = R.roda(320, 1.0, 0.0, G0_B, [2.0], ideal=True)["perfis"][2.0]["Sf"]
    ax[0].plot(np.arange(320) * 100 / 320 + 100 / 640, ref, "k--", lw=1, label=r"linear law ($b_\lambda=0$), N=320")
    ax[0].set_xlabel("x (model length)")
    ax[0].set_ylabel(r"$S_f$ at 2 PV (PHREEQC: $\phi_0 M_{ret}$, x)")
    ax[0].legend(fontsize=7)
    for Cr, mk in zip(CRS, ("o", "s")):
        d = [next(t for t in tab_b if t["N"] == N and t["Cr"] == Cr)["L2_Sf_sf_vs_ph_2PV"] for N in NS]
        di = [next(t for t in tab_b if t["N"] == N and t["Cr"] == Cr)["L2_Sf_ideal_vs_ph_2PV"] for N in NS]
        ax[1].loglog(LAM * LCOMP / np.array(NS), d, mk + "-", label=f"saltfines vs PHREEQC, Cr={Cr:g}")
        ax[1].loglog(LAM * LCOMP / np.array(NS), di, mk + ":", color="gray",
                     label="ideal DG0 ($\\psi=g=1,\\phi=\\phi_0$)" if Cr == 1.0 else None)
    ax[1].loglog(LAM * LCOMP / np.array(NS), 0.05 * LAM * LCOMP / np.array(NS) / 0.1, "k--", lw=0.8,
                 label="slope 1")
    ax[1].set_xlabel(r"$\lambda\,dx$")
    ax[1].set_ylabel(r"relative L2 difference of $S_f$ (2 PV)")
    ax[1].legend(fontsize=7)
    for N, mk in zip(NS, ("o", "s", "^", "v")):
        cols, _ = sf_run("b", N, 1.0)
        ax[2].plot(cols["x"], cols["lam_amp_2PV"], color=cor[N], label=f"N={N}")
    ax[2].set_xlabel("x (model length)")
    ax[2].set_ylabel(r"$\lambda_{amp}=1+b_\lambda S_f/\phi_0$ at 2 PV")
    ax[2].legend(fontsize=7)
    fig.suptitle("Amplified filtration (b_lambda = B = 500): saltfines vs PHREEQC")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_filtracao_amplificada.png"))
    plt.close(fig)
    # fig 4: vies (c)
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    ax.bar([str(t["N"]) for t in tab_c], [t["vies_Lp_pct"] for t in tab_c], color=pal[0])
    for k, t in enumerate(tab_c):
        ax.text(k, t["vies_Lp_pct"] + 0.2, f"{t['vies_Lp_pct']:.1f}%", ha="center", fontsize=8)
    ax.set_xlabel("number of cells (L = 100, lambda = 0.5)")
    ax.set_ylabel(r"bias of $L_p$ relative to $1/\lambda$ (%)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_vies_penetracao.png"))
    plt.close(fig)


def main():
    vc.limpa_veredito(TESTE)
    out_ponte = ponte()
    tab_ph = phreeqc_a()
    tab_a, perfis_a = saltfines_a()
    fe_a = avalia_a(tab_a)
    cr = cr_independencia(perfis_a)
    tab_b, sens, ph_b = bloco_b()
    avalia_balanco_e_ref(tab_a, tab_b, fe_a)
    res_b = avalia_b(tab_b, sens)
    tab_c = vies()
    vc.grava(TESTE, "ponte_bateria", out_ponte, csv=False)
    vc.grava(TESTE, "a_phreeqc_por_malha", tab_ph)
    flat = lambda tb: [{k: v for k, v in t.items() if not isinstance(v, dict)} for t in tb]
    vc.grava(TESTE, "a_saltfines_por_malha", flat(tab_a))
    vc.grava(TESTE, "a_cr_independencia", cr)
    vc.grava(TESTE, "b_por_malha", flat(tab_b))
    vc.grava(TESTE, "b_richardson", res_b, csv=False)
    vc.grava(TESTE, "b_phreeqc_sensibilidade_tol", sens)
    vc.grava(TESTE, "c_vies_penetracao", tab_c)
    ph_a = {N: ph_perfil(ph_rows(f"v04a_F3_N{N}"), 2 * N) for N in NS}
    tab_e = {N: ph_rows(f"v04b_filtracao_amplificada_N{N}") for N in NS}
    figuras(tab_a, {k: v for k, v in perfis_a.items()}, ph_a, tab_b, res_b, tab_c, tab_e)
    tab = vc.tabela_veredito_md(TESTE)
    print(tab)
    # reescreve a tabela de veredito no LEIAME.md entre os marcadores
    lp = os.path.join(AQUI, "LEIAME.md")
    if os.path.exists(lp):
        t = open(lp, encoding="utf-8").read()
        i, j = t.find("<!-- VEREDITO:INICIO -->"), t.find("<!-- VEREDITO:FIM -->")
        if i >= 0 and j > i:
            t = t[:i] + "<!-- VEREDITO:INICIO -->\n" + tab + t[j:]
            open(lp, "w", encoding="utf-8").write(t)


if __name__ == "__main__":
    main()
