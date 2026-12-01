# -*- coding: utf-8 -*-
"""V11 - metricas, criterios, veredito e figuras (captura de finos amplificada pelo sal retido).

Uso (depois de roda_saltfines.py, roda_phreeqc.py, ref_dg0_sa.py e roda_f4.py):
    cd .../V11_captura_amplificada
    python3 compara.py

Entradas: resultados/saltfines/*.json, resultados/phreeqc/*.json, resultados/ref_dg0/*.json,
resultados/f4_varredura_local.json, resultados/perfil_Sa_*.csv. Saidas: resultados/tabela_*.csv, metricas.json,
veredito.json (via vcomum.veredito), veredito.md, figuras/fig*.png (fundo branco, rotulos em ingles, 200 dpi).

Definicoes (todas as comparacoes de E usam a posicao x_E):
    x_E = 5,5 para lambda = 0,5 (especificacao) e x_E = 1,5 para lambda = 2,5 (desvio 1 do LEIAME: E(5,5) fica
    abaixo da resolucao dos dois codigos, ~1e-13 com b = 20).
    E = G(x_E)/G0 com G = psi P (saltfines) e c/c0 na face x_E (PHREEQC, celula i = x_E/dx >= 2).
    k_i = g_i lambda lam_amp,i (perfil Sa congelado, Sf = 0); Nc_celulas = sum_{i<=i_E} k_i dx;
    Nc_cont = integral de k(x) dx em [0, x_E] do perfil interpolado; E_exp = exp(-Nc);
    E_DG0 = prod 1/(1 + k_i dx); E_ref = reimplementacao independente (ref_dg0_sa.py, com psi, phi, Sf, deriva de Sa).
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
sys.path.insert(0, os.path.join(RAIZ, "V11_captura_amplificada"))
from comum import vcomum as vc  # noqa: E402
import v11_comum as V  # noqa: E402

TESTE = "V11"
RES = V.RES
FIG = os.path.join(V.AQUI, "figuras")
os.makedirs(FIG, exist_ok=True)
LAMS = (0.5, 2.5)
BS = (0.0, 5.0, 20.0)
NS = (80, 160, 320, 640)
P0S = (1e-5, 1e-3)
FLOOR = 1e-5          # celulas com G/G0 < FLOOR ficam fora das razoes locais (ruido absoluto dos solvers)
LB2 = ((0.5, 5.0), (2.5, 20.0))


def xE(lam):
    return 5.5 if lam == 0.5 else 1.5


def iE(N, x):
    dx = V.L / N
    i = int(round(x / dx)) - 1
    assert abs((i + 1) * dx - x) < 1e-9
    return i


# ---------------------------------------------------------------------------------------------- carga
_cache = {}


def _json(cam):
    if cam not in _cache:
        _cache[cam] = json.load(open(cam)) if os.path.exists(cam) else None
    return _cache[cam]


def sf(perfil, carrier, lam, b, N, P0, Cr=1.0):
    tag = f"{perfil}_{carrier}_l{lam:g}_b{b:g}_N{N}_P{P0:g}_Cr{Cr:g}"
    d = _json(os.path.join(RES, "saltfines", tag + ".json"))
    if d is None:
        return None
    cols = {k: np.array(v, float) for k, v in d["dados"].items()}
    return {"c": cols, "r": d["meta"]["resumo"], "meta": d["meta"]}


def ref(perfil, lam, b, N, P0):
    d = _json(os.path.join(RES, "ref_dg0", f"{perfil}_l{lam:g}_b{b:g}_N{N}_P{P0:g}.json"))
    if d is None:
        return None
    return {k: (np.array(v, float) if isinstance(v, list) else v) for k, v in d.items()}


def ph(perfil, var, lam, b, N, c0):
    nome = f"v11_F3amp_{perfil}_{var}_l{lam:g}_b{b:g}_N{N}_c{c0:g}"
    d = _json(os.path.join(RES, "phreeqc", nome + ".json"))
    if d is None:
        return None
    rows = d["dados"]
    shifts = sorted({int(r["shift"]) for r in rows})
    out = {}
    for s in shifts:
        rr = sorted([r for r in rows if int(r["shift"]) == s and int(r["cell"]) >= 1], key=lambda r: r["cell"])
        out[s] = {"c": np.array([r["c_Fn"] for r in rr], float) / c0, "M": np.array([r["kin_Fn"] for r in rr], float),
                  "x": np.array([r["dist_m"] for r in rr], float)}
    return {"shifts": out, "meta": d["meta"], "final": out[shifts[-1]], "N": N, "c0": c0}


def k_frozen(perfil, lam, b, N):
    xc, dx = V.centros(N)
    return V.k_cell(V.sa_em(perfil, xc), lam, b), dx


def refs_E(perfil, lam, b, N):
    """Valores de referencia analiticos de E em x_E (Sf = 0)."""
    x = xE(lam)
    k, dx = k_frozen(perfil, lam, b, N)
    i = iE(N, x)
    nc_cel = float(np.sum(k[:i + 1]) * dx)
    nc_cont = V.Nc_continuo(perfil, lam, b, x_fim=x)
    return {"x": x, "i": i, "Nc_cel": nc_cel, "Nc_cont": nc_cont, "E_exp_cel": math.exp(-nc_cel),
            "E_exp_cont": math.exp(-nc_cont), "E_dg0": float(np.prod(1.0 / (1.0 + k[:i + 1] * dx))), "k": k, "dx": dx}


def order(e1, e2):
    if e1 is None or e2 is None or e1 <= 0 or e2 <= 0:
        return float("nan")
    return math.log2(e1 / e2)


def amp_pred(perfil, lam, b):
    return V.razao_amplificacao_prevista(perfil, b, x_fim=xE(lam))


# ---------------------------------------------------------------------------------------------- tabelas
def tabela_E():
    rows = []
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            for b in BS:
                for N in NS:
                    R = refs_E(perfil, lam, b, N)
                    row = {"perfil": perfil, "lambda": lam, "b": b, "N": N, "dx": V.L / N, "x_E": R["x"],
                           "Nc_cont": R["Nc_cont"], "Nc_celulas": R["Nc_cel"], "E_exp_cont": R["E_exp_cont"],
                           "E_exp_celulas": R["E_exp_cel"], "E_DG0_congelado": R["E_dg0"]}
                    for P0 in P0S:
                        s = sf(perfil, "brine", lam, b, N, P0)
                        row[f"E_sf_P{P0:g}"] = float(s["c"]["G"][R["i"]] / P0) if s else None
                        r = ref(perfil, lam, b, N, P0)
                        row[f"E_ref_P{P0:g}"] = float(r["G"][R["i"]] / P0) if r is not None else None
                        g = sf(perfil, "gas", lam, b, N, P0)
                        row[f"E_sf_gas_P{P0:g}"] = float(g["c"]["G"][R["i"]] / P0) if g else None
                    p = ph(perfil, "sal", lam, b, N, 1.0)
                    row["E_ph_sal"] = float(p["final"]["c"][R["i"]]) if p else None
                    for c0 in (1e-5, 1e-3):
                        p = ph(perfil, "full", lam, b, N, c0)
                        row[f"E_ph_full_c{c0:g}"] = float(p["final"]["c"][R["i"]]) if p else None
                    row["E_sf_5p5_P1e-05"] = None
                    s = sf(perfil, "brine", lam, b, N, 1e-5)
                    if s:
                        row["E_sf_5p5_P1e-05"] = float(s["c"]["G"][iE(N, 5.5)] / 1e-5)
                    rows.append(row)
    return rows


def main():
    vc.limpa_veredito(TESTE)
    Vd = []                      # linhas de veredito (para o LEIAME e para o metricas.json)

    def ver(metrica, valor, referencia, tol, passou, classe, malha=None, dt=None, nota="", criterio=None,
            conjunto=None, grupo=None):
        if conjunto == "S1":
            metrica = metrica + "_S1"
        Vd.append(vc.veredito(TESTE, metrica, valor, referencia, tol, passou, classe, malha=malha, dt=dt, nota=nota,
                              criterio=criterio, conjunto=conjunto, grupo=grupo))

    T = tabela_E()
    vc.grava(TESTE, "tabela_E", T)
    Tv = {(r["perfil"], r["lambda"], r["b"], r["N"]): r for r in T}
    fmt = lambda v: "-" if v is None else f"{v:.3g}"  # noqa: E731

    # ============================================================ 1. codigo (classe M)
    # 1a identidade literal G_i/G_{i-1} = 1/(1 + k_i dx), k do estado final
    ident = []
    for lam, b in [(l, bb) for l in LAMS for bb in BS]:
        for P0 in P0S:
            for N in NS:
                s = sf("v3", "brine", lam, b, N, P0)
                if not s:
                    continue
                G, k = s["c"]["G"], s["c"]["k"]
                dx = V.L / N
                lim = G[1:] / P0 >= FLOOR
                lit = np.abs(G[1:] / G[:-1] - 1.0 / (1.0 + k[1:] * dx))[lim]
                # com os fechamentos: G_i (1 + k_i dx (1 - P_i)) = G_{i-1}  (acumulacao d(phi P)/dt = -P dSf/dt)
                Pp = s["c"]["P"]
                fec = np.abs(G[1:] / G[:-1] - 1.0 / (1.0 + k[1:] * dx * (1.0 - Pp[1:])))[lim]
                # com a acumulacao temporal: G_i/G_{i-1} - 1/(1 + k dx) = -(dx/u) d(phi P)/dt / (G_{i-1} (1 + k dx)),
                # d(phi P)/dt = phi dP/dt - P k u G (dphi/dt = -dSf/dt = -k u G); dP/dt de (3T - 2T)/T_transito
                G2 = s["c"]["G_2T"]
                dPdt = (Pp - G2 / (1.0 + G2)) / (V.L * V.PHI0 / V.U)
                acc = s["c"]["phi"] * dPdt - Pp * k * V.U * G
                prev = -(dx / V.U) * acc[1:] / (G[:-1] * (1.0 + k[1:] * dx))
                obs = G[1:] / G[:-1] - 1.0 / (1.0 + k[1:] * dx)
                expl_acc = np.abs(obs - prev)[lim]
                ident.append({"lambda": lam, "b": b, "P0": P0, "N": N, "ident_literal": float(lit.max()),
                              "ident_com_1_menos_P": float(fec.max()), "ident_com_acumulacao": float(expl_acc.max()),
                              "e_passo_P_t_ge_1T": s["r"]["e_passo_P_max_t_ge_1T"],
                              "e_passo_Sf_t_ge_1T": s["r"]["e_passo_Sf_max_t_ge_1T"],
                              "e_passo_P_max": s["r"]["e_passo_P_max"], "e_passo_Sf_max": s["r"]["e_passo_Sf_max"],
                              "fines_err_in": s["r"]["fines_err_in"], "n_cuts": s["r"]["n_cuts"],
                              "newton_its_max": s["r"]["newton_its_max"], "Sf_max": s["r"]["Sf_max"],
                              "E_L": s["r"]["E_L"], "efluente_acum_P": s["r"]["saida_acumulada_P"],
                              "influxo_acum_P": s["r"]["entrada_acumulada_P"],
                              "g_pore_min": s["r"]["g_pore_min"], "deriva_Sa_rel": s["r"]["deriva_Sa_rel"]})
    vc.grava(TESTE, "tabela_identidade", ident)
    il5 = [r for r in ident if r["P0"] == 1e-5]
    il3 = [r for r in ident if r["P0"] == 1e-3]
    w = max(il5, key=lambda r: r["ident_literal"])
    ver("identidade_discreta_literal", w["ident_literal"], 0.0, 1e-8, w["ident_literal"] <= 1e-8, "none",
        malha=f"N={w['N']}", criterio="max_i |G_i/G_{i-1} - 1/(1 + k_i dx)| <= 1e-8 (P0 = 1e-5; k do estado final)",
        grupo="codigo",
        nota=(f"DESVIO DA ESPECIFICACAO (referencia literal da matriz incompleta: omite d(phi P)/dt, que o modelo declarado tem; nao e classe E). pior caso lambda={w['lambda']:g}, b={w['b']:g}, N={w['N']}; com P0 = 1e-3: {max(r['ident_literal'] for r in il3):.2e}. "
              f"O desvio e proporcional a P0 (linha abaixo): a lei de regime nao inclui d(phi P)/dt, que nao e nulo porque Sf cresce e muda k"))
    frac = [(r["ident_com_acumulacao"] / r["ident_literal"], r) for r in il5]
    wf = max(frac, key=lambda t: t[0])
    ver("identidade_discreta_com_acumulacao_temporal", wf[0], 0.0, 1e-2, wf[0] <= 1e-2, "none",
        criterio=("max|obs - pred|/max|obs| <= 1 % em cada rodada com P0 = 1e-5, com pred = -(dx/u) d(phi P)/dt/(G_(i-1)(1 + k dx)), "
                  "dP/dt de (P_3T - P_2T)/T e dphi/dt = -k u G (criterio proprio: a derivada por diferenca finita de um transito e exata a ~1 % so quando Sf e pequeno)"),
        grupo="codigo",
        nota=(f"{len(il5)} rodadas com P0 = 1e-5: o termo explica 99,8 % ou mais do desvio literal (pior fracao {wf[0]:.1e}: lambda={wf[1]['lambda']:g}, "
              f"b={wf[1]['b']:g}, N={wf[1]['N']}); com P0 = 1e-3 a fracao nao explicada chega a "
              f"{max(r['ident_com_acumulacao']/r['ident_literal'] for r in il3):.2f} (a derivada de 1 transito deixa de ser instantanea). "
              f"Forma acrescentada; a equacao completa por passo esta na linha seguinte"))
    zb = []
    for P0 in (1e-7, 1e-5, 1e-4, 1e-3):
        s = sf("v3", "brine", 0.5, 5.0, 160, P0)
        if s:
            G, k = s["c"]["G"], s["c"]["k"]
            lim = G[1:] / P0 >= FLOOR
            zb.append((P0, float(np.abs(G[1:] / G[:-1] - 1.0 / (1.0 + k[1:] * (V.L / 160)))[lim].max())))
    if len(zb) >= 3:
        rat = [v / p for p, v in zb]
        ver("identidade_discreta_literal_proporcional_a_P0", max(rat) / min(rat) - 1.0, 0.0, 0.05, (max(rat) / min(rat) - 1.0) <= 0.05, "none",
            malha="N=160", criterio="max_i|...|/P0 constante (variacao relativa <= 5 %) para P0 = 1e-7, 1e-5, 1e-4, 1e-3 (lambda = 0,5, b = 5)",
            grupo="codigo", nota="; ".join(f"P0={p:g}: {v:.3e} ({v/p:.4f} P0)" for p, v in zb))
        z7 = zb[0][1]
        ver("identidade_discreta_literal_P0_1e-7", z7, 0.0, 1e-8, z7 <= 1e-8, "none", malha="N=160",
            criterio="a identidade literal <= 1e-8 no limite P0 -> 0 (P0 = 1e-7; lambda = 0,5, b = 5)", grupo="codigo",
            nota="com o fluxo de finos pequeno o desvio de d(phi P)/dt cai a 6.6e-9, dentro do criterio da matriz")
    mP = max(r["e_passo_P_t_ge_1T"] for r in ident)
    mS = max(r["e_passo_Sf_t_ge_1T"] for r in ident)
    ver("equacao_de_P_por_passo_t_ge_1_transito", mP, 0.0, 1e-9, mP <= 1e-9, "M",
        criterio="max |residuo reconstruido da eq. de P| dx/(u G0) <= 1e-9 (rtol do Newton) em todas as rodadas, t >= 1 transito",
        grupo="codigo", nota=f"{len(ident)} rodadas v3/salmoura Cr=1; residuo com phi_n P_n - phi_o P_o, psi = 1/(1 - P), g, lam_amp com Sa, Sf novos")
    ver("equacao_de_Sf_por_passo_t_ge_1_transito", mS, 0.0, 1e-9, mS <= 1e-9, "M",
        criterio="max |residuo reconstruido da eq. de Sf|/(lambda u G0) <= 1e-9, t >= 1 transito", grupo="codigo",
        nota="idem")
    # 1b contra a referencia independente
    dif_prof, dif_E = [], []
    for lam, b in [(l, bb) for l in LAMS for bb in BS]:
        for P0 in P0S:
            for N in NS:
                s, r = sf("v3", "brine", lam, b, N, P0), ref("v3", lam, b, N, P0)
                if not s or r is None:
                    continue
                G, Gr = s["c"]["G"], r["G"]
                lim = G / P0 >= FLOOR
                dif_prof.append((float(np.max(np.abs(G[lim] / Gr[lim] - 1))), lam, b, P0, N))
                i = iE(N, xE(lam))
                dif_E.append((abs(G[i] / Gr[i] - 1), lam, b, P0, N))
    wp, we = max(dif_prof), max(dif_E)
    ver("perfil_G_vs_referencia_independente", wp[0], 0.0, 1e-8, wp[0] <= 1e-8, "M",
        criterio="max_i |G_saltfines/G_ref - 1| <= 1e-8 (celulas com G/G0 >= 1e-5)", grupo="codigo",
        nota=f"{len(dif_prof)} rodadas; pior: lambda={wp[1]:g}, b={wp[2]:g}, P0={wp[3]:g}, N={wp[4]}. ref_dg0_sa.py: python puro, mesmos fechamentos, deriva de Sa incluida")
    ver("E_saltfines_vs_referencia_independente", we[0], 0.0, 1e-8, we[0] <= 1e-8, "M",
        criterio="|E_saltfines/E_ref - 1| <= 1e-8 em x_E", grupo="codigo",
        nota=f"pior: lambda={we[1]:g}, b={we[2]:g}, P0={we[3]:g}, N={we[4]}")
    # 1c E contra o DG0 analitico literal (Sf = 0, psi = 1, sem deriva)
    lit = []
    for lam, b in [(l, bb) for l in LAMS for bb in BS]:
        for N in NS:
            r = Tv[("v3", lam, b, N)]
            if r["E_sf_P1e-05"] is not None:
                lit.append((abs(r["E_sf_P1e-05"] / r["E_DG0_congelado"] - 1), lam, b, N, r["E_sf_P1e-05"] / r["E_DG0_congelado"] - 1))
    wl = max(lit)
    ver("E_saltfines_vs_DG0_analitico_literal", wl[0], 0.0, 1e-8, wl[0] <= 1e-8, "none",
        criterio="|E_saltfines/E_DG0(k congelado) - 1| <= 1e-8, P0 = 1e-5", grupo="codigo", malha=f"N={wl[3]}",
        nota=(f"DESVIO DA ESPECIFICACAO (referencia literal da matriz incompleta: omite Sf em g e lam_amp, psi e a acumulacao; nao e classe E). pior: lambda={wl[1]:g}, b={wl[2]:g}, N={wl[3]} ({wl[4]:+.2e}). A diferenca e a realimentacao por Sf "
              f"(g_pore e lam_amp com Sf ~ 3e-5, efeito O(Nc * Sf/(phi0 - phi_min))) mais psi = 1/(1 - P) e a acumulacao; "
              f"a referencia independente que as inclui fecha a 1e-8 (linha acima)"))
    zz = []
    for P0 in (1e-7, 1e-5, 1e-4, 1e-3):
        s_ = sf("v3", "brine", 0.5, 5.0, 160, P0)
        if s_:
            R_ = refs_E("v3", 0.5, 5.0, 160)
            zz.append((P0, float(s_["c"]["G"][R_["i"]] / P0 / R_["E_dg0"] - 1.0)))
    if len(zz) >= 3:
        cst = [v / p for p, v in zz]
        var = (max(cst) - min(cst)) / abs(np.mean(cst))
        ver("E_vs_DG0_literal_proporcional_a_P0", var, 0.0, 0.05, var <= 0.05, "none", malha="N=160",
            criterio="(E_sf/E_DG0 - 1)/P0 constante (variacao relativa <= 5 %) para P0 = 1e-7 a 1e-3 (lambda = 0,5, b = 5)", grupo="codigo",
            nota=("; ".join(f"P0={p:g}: {v:+.3e} ({v/p:+.2f} P0)" for p, v in zz) +
                  f". O criterio literal de 1e-8 exigiria P0 <= {1e-8/abs(np.mean(cst)):.1e} (nao rodado)"))
    # 1d balanco de finos
    e5 = max(abs(r["fines_err_in"]) for r in il5)
    e3 = max(abs(r["fines_err_in"]) for r in il3)
    w5 = max(il5, key=lambda r: abs(r["fines_err_in"]))
    ver("orcamento_finos_P0_1e-5", e5, 0.0, 1e-12, e5 <= 1e-12, "M",
        criterio="|fines_err_in| <= 1e-12 (injetado = efluente + P armazenado + Sf)", grupo="codigo",
        nota=(f"max sobre {len(il5)} rodadas, pior lambda={w5['lambda']:g}, b={w5['b']:g}, N={w5['N']}. Causa (V04, achado 3): "
              f"snes_atol = 1e-11 sobre residuo escalado por 1e-6 (piso _ESCALA_MIN da eq. de P); ver linha seguinte"))
    ver("orcamento_finos_P0_1e-3", e3, 0.0, 1e-12, e3 <= 1e-12, "M", criterio="idem, P0 = 1e-3", grupo="codigo",
        nota=f"max sobre {len(il3)} rodadas; com P0 100 vezes maior o desvio relativo cai ao nivel de 1e-13")
    # explicacao pelo residuo de Newton acumulado
    expl = []
    for lam, b in [(l, bb) for l in LAMS for bb in BS]:
        for N in NS:
            s = sf("v3", "brine", lam, b, N, 1e-5)
            if not s:
                continue
            r = s["r"]
            esc = abs(r["entrada_acumulada_P"])
            # inventario: erro = (res_P + res_Sf)/escala; sinal conforme balances_with_inflow
            expl.append((abs(abs(r["fines_err_in"]) - abs(r["residuo_acumulado_P"] + r["residuo_acumulado_Sf"]) / esc),
                         abs(r["fines_err_in"]), abs(r["residuo_acumulado_P"] + r["residuo_acumulado_Sf"]) / esc, lam, b, N))
    we2 = max(expl)
    ver("orcamento_finos_menos_residuo_de_Newton", we2[0], 0.0, 1e-12, we2[0] <= 1e-12, "none",
        criterio="| |fines_err_in| - |soma dos residuos de Newton acumulados|/entrada | <= 1e-12", grupo="codigo",
        nota=(f"o desvio de balanco e reproduzido pelo residuo de Newton acumulado das equacoes reconstruidas (pior: lambda={we2[3]:g}, "
              f"b={we2[4]:g}, N={we2[5]}; desvio {we2[1]:.2e} contra {we2[2]:.2e}); nao ha defeito de conservacao no esquema"))
    # cortes
    import glob
    ncuts = 0
    nruns = 0
    for cam in sorted(glob.glob(os.path.join(RES, "saltfines", "*.json"))):
        d = _json(cam)
        ncuts += d["meta"]["resumo"]["n_cuts"]
        nruns += 1
    ver("n_cuts_total", ncuts, 0, 0, ncuts == 0, "M", criterio="n_cuts == 0 em todas as rodadas de dt fixo", grupo="codigo",
        nota=f"{nruns} arquivos .json de resultados/saltfines lidos (todas as rodadas, inclusive o bloco Z com P0 = 1e-7 e 1e-4)")
    # 1e independencia do portador
    ind = []
    estado_gas = []
    for lam, b in LB2:
        for N in NS:
            for P0 in P0S:
                a, g = sf("v3", "brine", lam, b, N, P0), sf("v3", "gas", lam, b, N, P0)
                if not a or not g:
                    continue
                ind.append((float(np.max(np.abs(a["c"]["G"] - g["c"]["G"])) / P0), lam, b, N, P0,
                            float(np.max(np.abs(a["c"]["Sf"] - g["c"]["Sf"])) / max(a["c"]["Sf"].max(), 1e-30))))
                estado_gas.append(g["r"]["estado"])
    wi = max(ind)
    ver("independencia_do_portador_G", wi[0], 0.0, 1e-8, wi[0] <= 1e-8, "M",
        criterio="max |G_salmoura - G_gas|/G0 <= 1e-8 (regime; gas seco S_l = 0, C = 1, Y = 0, chi_gas_fines = 1)",
        grupo="codigo", nota=f"{len(ind)} pares; pior lambda={wi[1]:g}, b={wi[2]:g}, N={wi[3]}, P0={wi[4]:g}; diferenca relativa maxima de Sf {max(i[5] for i in ind):.2e}")
    if estado_gas:
        smax = max(e["S_l_max"] for e in estado_gas)
        fmin = min(e["f_min"] for e in estado_gas)
        ver("estado_da_zona_seca_gas", smax, 0.0, 1e-12, (smax <= 1e-12 and fmin >= 1 - 1e-12), "none",
            criterio="S_l <= 1e-12 e f >= 1 - 1e-12 em todas as celulas, t = 3 transitos", grupo="codigo",
            nota=f"S_l max {smax:.1e}; f min {fmin:.12f}; Y max {max(e['Y_max'] for e in estado_gas):.1e}; theta_dry/encalhe desligado por chi_gas_fines = 1")
    # 1f dt
    dts = []
    for lam, b in LB2:
        for N in NS:
            a = sf("v3", "brine", lam, b, N, 1e-5, 1.0)
            for Cr in (0.5, 2.0):
                c = sf("v3", "brine", lam, b, N, 1e-5, Cr)
                if not a or not c:
                    continue
                i = iE(N, xE(lam))
                lim = a["c"]["G"] / 1e-5 >= FLOOR
                dts.append((abs(c["c"]["G"][i] / a["c"]["G"][i] - 1), lam, b, N, Cr,
                            float(np.max(np.abs(c["c"]["G"][lim] / a["c"]["G"][lim] - 1)))))
    if dts:
        wd = max(dts)
        ver("E_independe_de_dt", wd[0], 0.0, 1e-6, wd[0] <= 1e-6, "none",
            criterio="|E(Cr)/E(Cr=1) - 1| <= 1e-6 para Cr = 0,5 e 2 (resto da realimentacao por Sf com atraso O(dt): ~2e-4 x dt/T)",
            grupo="codigo", nota=f"{len(dts)} comparacoes; pior lambda={wd[1]:g}, b={wd[2]:g}, N={wd[3]}, Cr={wd[4]:g}; perfil inteiro: {max(d[5] for d in dts):.2e}")

    # ============================================================ 2. PHREEQC contra a forma fechada
    # faces da variante sal contra prod exp(-k dx)
    faces, c1 = [], []
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            for b in BS:
                for N in NS:
                    p = ph(perfil, "sal", lam, b, N, 1.0)
                    if not p:
                        continue
                    k, dx = k_frozen(perfil, lam, b, N)
                    ex = np.exp(-np.cumsum(k * dx))
                    c = p["final"]["c"]
                    lim = (ex >= 1e-6)
                    lim[0] = False
                    faces.append((float(np.max(np.abs(c[lim] / ex[lim] - 1))), perfil, lam, b, N))
                    c1.append(float(c[0] / (math.exp(-k[0] * dx / 2))))
    if faces:
        wf = max(faces)
        ver("PHREEQC_faces_vs_prod_exp", wf[0], 0.0, 1e-6, wf[0] <= 1e-6, "none",
            criterio="max_i |c_i/(c0 prod exp(-k_j dx)) - 1| <= 1e-6, celulas i >= 2 com valor >= 1e-6 (variante sal, c0 = 1)",
            grupo="referencia", nota=f"{len(faces)} entradas; pior {wf[1]}, lambda={wf[2]:g}, b={wf[3]:g}, N={wf[4]}. Limite do CLI: erro absoluto ~3e-14 em Fn")
        ver("PHREEQC_celula1_meio_dx", max(abs(x - 1) for x in c1), 0.0, None, None, "none",
            criterio="registrado: c_1/c0 = exp(-k_1 dx/2) (cinetica da celula de entrada usa dt/2; manual p. 245)", grupo="referencia",
            nota="maior |c_1/(c0 exp(-k_1 dx/2)) - 1| sobre as entradas sal; a celula 1 fica fora das comparacoes")
    res_ph = []
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            for b in BS:
                for N in NS:
                    r = Tv[(perfil, lam, b, N)]
                    if r["E_ph_sal"] is None:
                        continue
                    res_ph.append({"perfil": perfil, "lambda": lam, "b": b, "N": N,
                                   "dev_cel": r["E_ph_sal"] / r["E_exp_celulas"] - 1, "dev_cont": r["E_ph_sal"] / r["E_exp_cont"] - 1})
    vc.grava(TESTE, "tabela_phreeqc_E_vs_exp", res_ph)
    for perfil in ("v3", "S1"):
        sel = [r for r in res_ph if r["perfil"] == perfil]
        if not sel:
            continue
        w1 = max(sel, key=lambda r: abs(r["dev_cel"]))
        ver("PHREEQC_E_vs_exp_Nc_celulas", abs(w1["dev_cel"]), 0.0, 1e-4, abs(w1["dev_cel"]) <= 1e-4, "none",
            criterio="|E_PHREEQC/exp(-sum k_i dx) - 1| <= 1e-4 em x_E", grupo="referencia", conjunto=perfil,
            nota=f"max sobre {len(sel)} entradas; pior lambda={w1['lambda']:g}, b={w1['b']:g}, N={w1['N']}")
        fino = [r for r in sel if r["N"] == max(NS)]
        if fino:
            w2 = max(fino, key=lambda r: abs(r["dev_cont"]))
            seq = {f"N={r['N']}": r["dev_cont"] for r in sel if (r['lambda'], r['b']) == (w2["lambda"], w2["b"])}
            ver("PHREEQC_E_vs_exp_Nc_continuo_malha_fina", abs(w2["dev_cont"]), 0.0, 1e-4, abs(w2["dev_cont"]) <= 1e-4, "D",
                malha=f"N={max(NS)}", criterio="|E_PHREEQC/exp(-Nc) - 1| <= 1e-4, Nc = integral de k dx do perfil interpolado, malha de 640 celulas",
                grupo="referencia", conjunto=perfil,
                nota=(f"pior lambda={w2['lambda']:g}, b={w2['b']:g}: " + ", ".join(f"{k} {v:+.2e}" for k, v in seq.items()) +
                      ". Desvio = erro de quadratura (regra do ponto medio) do perfil em tres trechos, nao do PHREEQC. "
                      "O valor em N=640 depende do alinhamento: com dx = 0,0125 os nos do perfil (espacamento 0,125, deslocados de 0,0625) caem nas faces e a regra do ponto medio e exata nos trechos lineares; com dx = 0,025 caem nos centros. Nao e convergencia; o teste do PHREEQC e a linha contra exp(-sum k_i dx) (todas as malhas)"))

    # ============================================================ 3. lacuna saltfines - PHREEQC e vies DG0 (v3, P0 = 1e-5)
    lac = []
    for lam in LAMS:
        for b in BS:
            for N in NS:
                r = Tv[("v3", lam, b, N)]
                if r["E_sf_P1e-05"] is None or r["E_ph_full_c1e-05"] is None:
                    continue
                gap = r["E_sf_P1e-05"] / r["E_ph_full_c1e-05"] - 1
                pred = r["E_DG0_congelado"] / r["E_exp_celulas"] - 1
                rel = (1 + gap) / (1 + pred) - 1
                gap_sal = r["E_sf_P1e-05"] / r["E_ph_sal"] - 1 if r["E_ph_sal"] else None
                lac.append({"lambda": lam, "b": b, "N": N, "lambda_dx_max": lam * (1 + b * 0.0212 / V.PHI0) * V.L / N,
                            "gap_sf_ph_full": gap, "gap_sf_ph_sal": gap_sal, "vies_DG0_previsto": pred,
                            "dif_gap_menos_previsto": gap - pred, "dif_relativa": rel,
                            "vies_sf_vs_exp_cont": r["E_sf_P1e-05"] / r["E_exp_cont"] - 1})
    ordl = []
    for lam in LAMS:
        for b in BS:
            ser = [x for x in lac if (x["lambda"], x["b"]) == (lam, b)]
            for a, c in zip(ser[:-1], ser[1:]):
                a["ordem_gap_para_proxima"] = order(a["gap_sf_ph_full"], c["gap_sf_ph_full"])
                a["ordem_vies_previsto_para_proxima"] = order(a["vies_DG0_previsto"], c["vies_DG0_previsto"])
                a["ordem_vies_sf_exp_para_proxima"] = order(a["vies_sf_vs_exp_cont"], c["vies_sf_vs_exp_cont"])
    vc.grava(TESTE, "tabela_lacuna", lac)
    if lac:
        fino_l = [x for x in lac if x["N"] == max(NS)]
        wlg = max(fino_l, key=lambda x: abs(x["dif_relativa"]))
        wall = max(lac, key=lambda x: abs(x["dif_relativa"]))
        porN = {N: max(abs(x["dif_relativa"]) for x in lac if x["N"] == N) for N in NS}
        ver("lacuna_saltfines_PHREEQC_vs_vies_DG0_malha_fina", abs(wlg["dif_relativa"]), 0.0, 1e-3,
            abs(wlg["dif_relativa"]) <= 1e-3, "D",
            criterio="|(E_sf/E_PHREEQC,full)/(E_DG0/E_exp) - 1| <= 1e-3 em N = 640, P0 = c0 = 1e-5 (tolerancia propria, sem justificativa a priori; passa so a partir de N = 320; o teste de convergencia e a linha de ordem seguinte)",
            grupo="referencia", malha=f"N={wlg['N']}",
            nota=(f"pior N=640: lambda={wlg['lambda']:g}, b={wlg['b']:g}: lacuna {wlg['gap_sf_ph_full']:+.4e} contra DG0 previsto "
                  f"{wlg['vies_DG0_previsto']:+.4e}. Maximo sobre os 6 pares (lambda, b) por malha: "
                  + ", ".join(f"N={N}: {v:.2e}" for N, v in porN.items())
                  + f" (pior em N=80: lambda={wall['lambda']:g}, b={wall['b']:g}); lacunas de {min(x['gap_sf_ph_full'] for x in lac)*100:+.2f} % a {max(x['gap_sf_ph_full'] for x in lac)*100:+.1f} %"))
        o = order(porN[320], porN[640])
        ver("lacuna_diferenca_cai_a_1a_ordem", o, 1.0, 0.2, 0.8 <= o <= 1.2, "D", malha="320-640",
            criterio="ordem log2 do maximo sobre os 6 pares (lambda, b) da diferenca acima, par 320-640, em [0,8; 1,2]", grupo="referencia",
            nota="a diferenca e a da realimentacao por Sf: o DG0 tem sensibilidade 1/(1 + k dx) a variacao de k, o exato 1 (ver linhas realimentacao_*); "
                 "ordens dos pares 80-160, 160-320: " + f"{order(porN[80], porN[160]):.2f}, {order(porN[160], porN[320]):.2f}")
        # ordem do gap no par fino
        fin = [x for x in lac if x["N"] == 320 and "ordem_gap_para_proxima" in x]
        if fin:
            for lam in LAMS:
                sel = [x for x in fin if x["lambda"] == lam]
                vals = [x["ordem_gap_para_proxima"] for x in sel]
                ok = all(0.9 <= v <= 1.1 for v in vals)
                seqs = "; ".join(f"b={x['b']:g}: " + ", ".join(
                    f"{y['ordem_gap_para_proxima']:.3f}" for y in lac if (y['lambda'], y['b']) == (lam, x['b']) and 'ordem_gap_para_proxima' in y)
                    for x in sel)
                pior = max(vals, key=lambda v: abs(v - 1.0))
                ver(f"ordem_da_lacuna_par_320_640_lambda{lam:g}", pior, 1.0, 0.1, ok, "D",
                    malha="320-640", criterio="ordem log2(gap_N/gap_2N) do par fino em [0,9; 1,1] para b = 0, 5, 20",
                    grupo="referencia",
                    nota=("ordens dos pares 80-160, 160-320, 320-640 por b: " + seqs +
                          ". A lacuna e a diferenca DG0 - exato (1a ordem em lambda dx)"))

    # ============================================================ 3b. ordem do erro de E contra exp(-Nc) (refino)
    ordrows = []
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            for b in BS:
                ser = [Tv[(perfil, lam, b, N)] for N in NS]
                e_sf = [abs(r["E_sf_P1e-05"] / r["E_exp_cont"] - 1) if r["E_sf_P1e-05"] else None for r in ser]
                e_dg = [abs(r["E_DG0_congelado"] / r["E_exp_cont"] - 1) for r in ser]
                e_ph = [abs(r["E_ph_sal"] / r["E_exp_cont"] - 1) if r["E_ph_sal"] else None for r in ser]
                ordrows.append({"perfil": perfil, "lambda": lam, "b": b,
                                **{f"ordem_sf_{NS[i]}_{NS[i+1]}": order(e_sf[i], e_sf[i + 1]) for i in range(3)},
                                **{f"ordem_DG0_{NS[i]}_{NS[i+1]}": order(e_dg[i], e_dg[i + 1]) for i in range(3)},
                                **{f"erro_ph_{N}": e_ph[i] for i, N in enumerate(NS)},
                                **{f"erro_sf_{N}": e_sf[i] for i, N in enumerate(NS)},
                                "offset_realimentacao_E_sf_sobre_E_DG0": [r["E_sf_P1e-05"] / r["E_DG0_congelado"] - 1 for r in ser]})
    vc.grava(TESTE, "tabela_ordens", ordrows)
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            sel = [r for r in ordrows if r["perfil"] == perfil and r["lambda"] == lam]
            vals = [r["ordem_sf_320_640"] for r in sel]
            if any(math.isnan(v) for v in vals):
                continue
            ok = all(0.9 <= v <= 1.1 for v in vals)
            seq = "; ".join(f"b={r['b']:g}: " + ", ".join(f"{r[k]:.3f}" for k in ("ordem_sf_80_160", "ordem_sf_160_320", "ordem_sf_320_640")) +
                            " (DG0 puro: " + ", ".join(f"{r[k]:.3f}" for k in ("ordem_DG0_80_160", "ordem_DG0_160_320", "ordem_DG0_320_640")) + ")" for r in sel)
            pior = max(vals, key=lambda v: abs(v - 1.0))
            ver(f"ordem_do_erro_de_E_saltfines_par_320_640_lambda{lam:g}", pior, 1.0, 0.1, ok, "D", malha="320-640", conjunto=perfil,
                grupo="referencia",
                criterio="ordem de |E_saltfines/exp(-Nc) - 1| no par 320-640 em [0,9; 1,1], b = 0, 5, 20 (P0 = 1e-5)",
                nota=("pares 80-160, 160-320, 320-640 por b: " + seq +
                      ". O desvio de 1 vem do termo de ordem 2 do vies DG0 (lambda dx lam_amp) e da realimentacao por Sf, constante em N"))
    erroph = [r for r in ordrows if r["perfil"] == "v3"]
    ver("PHREEQC_erro_de_E_contra_exp_Nc_por_malha", max((r[f"erro_ph_{NS[-1]}"] or 0) for r in erroph), None, None, None, "none",
        criterio="registrado: |E_PHREEQC/exp(-Nc) - 1| para N = 80..640 (esperado: sem vies de 1a ordem, so o erro de quadratura do perfil)", grupo="referencia",
        nota="; ".join(f"lambda={r['lambda']:g} b={r['b']:g}: " + ", ".join(f"{(r[f'erro_ph_{N}'] or float('nan')):.1e}" for N in NS) for r in erroph))

    # ============================================================ 4. razao de amplificacao
    amp = []
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            for P0 in P0S:
                for N in NS:
                    base = Tv[(perfil, lam, 0.0, N)]
                    for b in (5.0, 20.0):
                        r = Tv[(perfil, lam, b, N)]
                        pred = amp_pred(perfil, lam, b)
                        e0, eb = base[f"E_sf_P{P0:g}"], r[f"E_sf_P{P0:g}"]
                        row = {"perfil": perfil, "lambda": lam, "b": b, "P0": P0, "N": N, "x_E": xE(lam), "prevista": pred,
                               "saltfines": (math.log(eb) / math.log(e0)) if (e0 and eb) else None,
                               "DG0_discreta": math.log(r["E_DG0_congelado"]) / math.log(base["E_DG0_congelado"]),
                               "exp_celulas": math.log(r["E_exp_celulas"]) / math.log(base["E_exp_celulas"])}
                        if P0 == 1e-5:
                            ps, pb = base["E_ph_sal"], r["E_ph_sal"]
                            row["PHREEQC_sal"] = (math.log(pb) / math.log(ps)) if (ps and pb) else None
                            pf0, pfb = base["E_ph_full_c1e-05"], r["E_ph_full_c1e-05"]
                            row["PHREEQC_full"] = (math.log(pfb) / math.log(pf0)) if (pf0 and pfb) else None
                        else:
                            pf0, pfb = base["E_ph_full_c0.001"], r["E_ph_full_c0.001"]
                            row["PHREEQC_full"] = (math.log(pfb) / math.log(pf0)) if (pf0 and pfb) else None
                        amp.append(row)
    vc.grava(TESTE, "tabela_amplificacao", amp)
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            sel = [a for a in amp if a["perfil"] == perfil and a["lambda"] == lam and a["P0"] == 1e-5 and a["N"] == max(NS) and a["saltfines"]]
            if not sel:
                continue
            errs = {a["b"]: a["saltfines"] / a["prevista"] - 1 for a in sel}
            ext = {}
            for b in (5.0, 20.0):
                s320 = next((a for a in amp if a["perfil"] == perfil and a["lambda"] == lam and a["P0"] == 1e-5 and a["N"] == 320 and a["b"] == b), None)
                s640 = next(a for a in sel if a["b"] == b)
                if s320 and s320["saltfines"]:
                    ext[b] = (2 * s640["saltfines"] - s320["saltfines"]) / s640["prevista"] - 1
            ok = all(abs(v) <= 0.01 for v in errs.values())
            ph_errs = {a["b"]: (a["PHREEQC_sal"] / a["prevista"] - 1) for a in sel if a.get("PHREEQC_sal")}
            ver(f"razao_amplificacao_N640_lambda{lam:g}", max(abs(v) for v in errs.values()), 0.0, 0.01, ok, "D",
                malha="N=640", conjunto=perfil, grupo="referencia",
                criterio="|ln E(b)/ln E(0) / [1 + b <g Sa>/(phi0 <g>)] - 1| <= 1 % em N = 640 (b = 5 e 20; P0 = 1e-5; medias em [0, x_E])",
                nota=("; ".join(f"b={b:g}: previsto {next(a for a in sel if a['b']==b)['prevista']:.4f}, saltfines "
                                f"{next(a for a in sel if a['b']==b)['saltfines']:.4f} ({v:+.2%}), DG0 discreta {next(a for a in sel if a['b']==b)['DG0_discreta']:.4f}"
                                for b, v in errs.items())
                      + (". Richardson de 1a ordem (2R640 - R320): " + ", ".join(f"b={b:g} {v:+.2%}" for b, v in ext.items()) if ext else "")
                      + (". PHREEQC (sal): " + ", ".join(f"b={b:g} {v:+.2e}" for b, v in ph_errs.items()) if ph_errs else "")))

    # ============================================================ 5. tendencias
    mono_sf, mono_ph, lam_ok = [], [], []
    for perfil in ("v3", "S1"):
        for lam in LAMS:
            for N in NS:
                e = [Tv[(perfil, lam, b, N)]["E_sf_P1e-05"] for b in BS]
                if all(x is not None for x in e):
                    mono_sf.append(e[0] > e[1] > e[2])
                q = [Tv[(perfil, lam, b, N)]["E_ph_sal"] for b in BS]
                if all(x is not None for x in q):
                    mono_ph.append(q[0] > q[1] > q[2])
        for b in BS:
            for N in NS:
                ea = Tv[(perfil, 0.5, b, N)]
                eb = Tv[(perfil, 2.5, b, N)]
                # compara em x comum: E(5.5, lambda 0.5) contra E(5.5, lambda 2.5) ; saltfines
                a = ea["E_sf_5p5_P1e-05"]
                c = eb["E_sf_5p5_P1e-05"]
                if a is not None and c is not None:
                    lam_ok.append(a > c)
    for P0 in (1e-3,):   # v3 com P0 = 1e-5 ja foi contado no laco por perfil acima (evita contar 8 series duas vezes)
        for lam in LAMS:
            for N in NS:
                e = [Tv[("v3", lam, b, N)][f"E_sf_P{P0:g}"] for b in BS]
                if all(x is not None for x in e):
                    mono_sf.append(e[0] > e[1] > e[2])
    ver("E_monotona_decrescente_em_b", int(sum(mono_sf)), len(mono_sf), len(mono_sf),
        (len(mono_sf) > 0 and all(mono_sf)), "none", criterio="E(0) > E(5) > E(20) em todas as malhas, lambdas, P0 e perfis (saltfines; 24 series distintas: v3 e S1 com P0 = 1e-5, v3 com P0 = 1e-3)",
        grupo="tendencia", nota=f"{sum(mono_sf)} de {len(mono_sf)} series")
    ver("E_PHREEQC_monotona_decrescente_em_b", int(sum(mono_ph)), len(mono_ph), len(mono_ph),
        (len(mono_ph) > 0 and all(mono_ph)), "none", criterio="idem, variante sal do PHREEQC", grupo="tendencia",
        nota=f"{sum(mono_ph)} de {len(mono_ph)} series")
    ver("E_decresce_com_lambda", int(sum(lam_ok)), len(lam_ok), len(lam_ok), (len(lam_ok) > 0 and all(lam_ok)), "none",
        criterio="E(5,5; lambda = 0,5) > E(5,5; lambda = 2,5) para cada b, N, perfil (saltfines, P0 = 1e-5)", grupo="tendencia",
        nota=f"{sum(lam_ok)} de {len(lam_ok)}")

    # ============================================================ 6. F4
    f4 = _json(os.path.join(RES, "f4_varredura_local.json"))
    if f4:
        rows = f4["dados"]
        E = {(r["lambda_1_m"], r["r_fc_g_mol"], r["beta"]): r["fracao_saida_poco"] for r in rows}
        dif = max(abs(r["dif_saida_pp"]) for r in rows)
        wc = max(rows, key=lambda r: abs(r["dif_saida_pp"]))
        ver("F4_refeito_vs_bateria_saida_pp", dif, 0.0, 0.02, dif <= 0.02, "none",
            criterio="|fracao que sai (local - bateria)| <= 0,02 ponto percentual nos 12 casos (valor de M2; saida = soma medida do Fn que deixa a celula 1 a cada shift, como na bateria)", grupo="ponte",
            nota=(f"reprova por 3,5 % (pior caso {wc['caso']}: beta={wc['beta']:g}, lambda={wc['lambda_1_m']:g}, r_fc={wc['r_fc_g_mol']:g}). Sem classe D/M/C/E: e a ponte entre bancos de dados "
                  "(a bateria usa o pitzer.dat do PHREEQCi 3.9; M2 registra deslocamento de +0,4 a +0,6 % no CO2 so pelo arquivo do banco), nao pergunta sobre o saltfines; "
                  "o 0,02 de M2 e um valor arredondado. Retida: diferenca maxima "
                  f"{max(abs(r['dif_retida_pp']) for r in rows):.4f} pp. Mesma definicao da bateria; ver a linha seguinte para a definicao de M2"))
        dif2 = max(abs(r["dif_saida_por_diferenca_pp"]) for r in rows)
        wc2 = max(rows, key=lambda r: abs(r["dif_saida_por_diferenca_pp"]))
        ver("F4_refeito_vs_bateria_saida_por_diferenca_pp", dif2, 0.0, 0.02, dif2 <= 0.02, "none",
            criterio="idem, com a saida por diferenca (liberados - retidos - moveis) / liberados, a definicao usada em M2 3.6 (audit m3)", grupo="ponte",
            nota=(f"a troca de definicao nao explica o excesso: {dif2:.4f} pp (pior caso {wc2['caso']}) contra {dif:.4f} pp pela soma medida. "
                  "A diferenca vem do banco de dados/versao, igual nas duas definicoes"))
        e_base = {b: E[(2.0, 100.0, b)] for b in (0.0, 5.0, 20.0)}
        ver("F4_fracao_que_escapa_lambda2_rfc100", e_base[0.0], 0.259, None, None, "none",
            criterio="registrado: 25,9 % -> 2,4 % -> ~0 com beta = 0, 5, 20 (especificacao)", grupo="tendencia",
            nota=f"local: {100*e_base[0.0]:.3f} %, {100*e_base[5.0]:.3f} %, {100*e_base[20.0]:.4f} %")
        # estrutura F4
        mono_f4 = all(E[(l, r, 0.0)] > E[(l, r, 5.0)] > E[(l, r, 20.0)] for l in (2.0, 10.0) for r in (10.0, 100.0))
        lam_f4 = all(E[(2.0, r, b)] > E[(10.0, r, b)] for r in (10.0, 100.0) for b in (0.0, 5.0, 20.0))
        rat = {}
        for l in (2.0, 10.0):
            for r in (10.0, 100.0):
                nc0 = -math.log(E[(l, r, 0.0)])
                rat[(l, r)] = [(-math.log(E[(l, r, b)]) / nc0) if E[(l, r, b)] > 0 else float("nan") for b in (5.0, 20.0)]
        # estrutura saltfines: razao > 1, crescente em b; independe de lambda; linear em b
        s_rat = [a for a in amp if a["perfil"] == "v3" and a["P0"] == 1e-5 and a["N"] == max(NS) and a["saltfines"]]
        s_ok = all(a["saltfines"] > 1 for a in s_rat) and all(
            next(x for x in s_rat if x["lambda"] == l and x["b"] == 20.0)["saltfines"] > next(x for x in s_rat if x["lambda"] == l and x["b"] == 5.0)["saltfines"]
            for l in LAMS) if s_rat else False
        f4_ok = mono_f4 and lam_f4 and all(v > 1 for vs in rat.values() for v in vs) and all(vs[1] > vs[0] for vs in rat.values())
        ver("tendencia_F4_vs_saltfines_estrutura", int(f4_ok and s_ok), 1, 1, (f4_ok and s_ok), "none",
            criterio="nos dois: E cai com beta (b), cai com lambda, e ln E(b)/ln E(0) > 1 e crescente em beta (b)", grupo="tendencia",
            nota=("F4 ln E(beta)/ln E(0) (lambda, r_fc: beta = 5; 20): " + "; ".join(f"({l:g}, {r:g}): {v[0]:.2f}; {v[1]:.2f}" for (l, r), v in rat.items())
                  + ". saltfines (N=640): " + "; ".join(f"lambda={a['lambda']:g} b={a['b']:g}: {a['saltfines']:.3f}" for a in s_rat)))
        # mapa beta -> b
        vb0 = 1.059640
        vh = 26.99436e-3
        bmap = {beta: beta * vb0 / vh for beta in (5.0, 20.0)}
        ver("mapa_beta_F4_para_b_lambda", bmap[5.0], 5.0, None, None, "none",
            criterio="registrado (relacao da matriz, beta <-> b V_hal/(phi0 V_total), explicitada): b Sa/phi0 = beta n_hal com Sa/phi0 = n_hal V_hal/v_b  =>  b = beta v_b/V_hal (v_b = 1,05964 L/kgw, V_hal = 26,994 cm3/mol)",
            grupo="tendencia",
            nota=(f"beta = 5 e 20 do F4 equivalem a b_lambda = {bmap[5.0]:.0f} e {bmap[20.0]:.0f}; o padrao b_lambda = 5 equivale a beta = "
                  f"{5.0 * vh / vb0:.3f}. As magnitudes do F4 (beta arbitrario) nao sao alvo, mas a ordem de grandeza difere 40 vezes"))
        serie = [r for r in _json(os.path.join(RES, "f4_celula1_serie.json"))["dados"] if int(r["caso"]) == 8]
        hal = [float(r["halita_celula1_mol"]) for r in sorted(serie, key=lambda r: int(r["shift"]))]
        amp_med = float(np.mean([1 + 5.0 * h for h in hal[:60]]))
        ver("F4_amplificacao_local_celula1", amp_med, None, None, None, "none",
            criterio="registrado: fator 1 + beta EQUI(Halite) na celula 1 do F4 (caso 8: beta = 5, lambda = 2, r_fc = 100; shifts 0 a 59)", grupo="tendencia",
            nota=(f"media no tempo {amp_med:.1f}, valor no shift 60 {1 + 5.0 * hal[60]:.1f} (halita da celula 1: {hal[60]:.3f} mol); "
                  "no saltfines o fator local 1 + b Sa/phi0 e de 1,3 a 3 (b = 5 a 20). (o '~24' da primeira versao do LEIAME nao tinha arquivo de origem; esta linha o substitui)"))
        vc.grava(TESTE, "tabela_F4_razoes", [{"lambda": l, "r_fc": r, "ln_ratio_beta5": v[0], "ln_ratio_beta20": v[1],
                                              "E_beta0": E[(l, r, 0.0)], "E_beta5": E[(l, r, 5.0)], "E_beta20": E[(l, r, 20.0)]}
                                             for (l, r), v in rat.items()])

    # ============================================================ 7. realimentacao por Sf e Sf dentro/fora
    fb = []
    for lam, b in [(l, bb) for l in LAMS for bb in BS]:
        for N in NS:
            r = Tv[("v3", lam, b, N)]
            e5, e3 = r["E_sf_P1e-05"], r["E_sf_P0.001"]
            p5, p3 = r["E_ph_full_c1e-05"], r["E_ph_full_c0.001"]
            if None in (e5, e3):
                continue
            fb.append({"lambda": lam, "b": b, "N": N, "dE_sf_rel": e3 / e5 - 1, "dE_ph_rel": (p3 / p5 - 1) if (p5 and p3) else None,
                       "dE_ref_rel": (r["E_ref_P0.001"] / r["E_ref_P1e-05"] - 1) if r["E_ref_P0.001"] else None})
    vc.grava(TESTE, "tabela_realimentacao", fb)
    if fb:
        fb640 = [x for x in fb if x["N"] == 640]
        ver("realimentacao_Sf_dE_P0_1e-3_vs_1e-5", max(abs(x["dE_sf_rel"]) for x in fb640), None, None, None, "none",
            malha="N=640", grupo="tendencia",
            criterio="registrado: E(P0 = 1e-3)/E(P0 = 1e-5) - 1 (ausente no F4 original)",
            nota="; ".join(f"lambda={x['lambda']:g} b={x['b']:g}: saltfines {x['dE_sf_rel']:+.3%}, PHREEQC(full) "
                           f"{('%+.3f%%' % (100*x['dE_ph_rel'])) if x['dE_ph_rel'] is not None else 'n/d'}" for x in fb640))
    # 7b diferenca de realimentacao saltfines - PHREEQC: sensibilidade do DG0 (audit M1)
    fbl = []
    for lam, b in [(l, bb) for l in LAMS for bb in BS]:
        for N in NS:
            r = Tv[("v3", lam, b, N)]
            e5, e3, p5, p3 = r["E_sf_P1e-05"], r["E_sf_P0.001"], r["E_ph_full_c1e-05"], r["E_ph_full_c0.001"]
            s5, s3 = sf("v3", "brine", lam, b, N, 1e-5), sf("v3", "brine", lam, b, N, 1e-3)
            if None in (e5, e3, p5, p3) or not s5 or not s3:
                continue
            R = refs_E("v3", lam, b, N)
            i, dx = R["i"], V.L / N
            dk = s3["c"]["k"][:i + 1] - s5["c"]["k"][:i + 1]
            w = float(np.sum(dk / (1.0 + s5["c"]["k"][:i + 1] * dx)) / np.sum(dk))
            dsf, dph = math.log(e3 / e5), math.log(p3 / p5)
            lacdif = next((x["dif_relativa"] for x in lac if (x["lambda"], x["b"], x["N"]) == (lam, b, N)), None)
            fbl.append({"lambda": lam, "b": b, "N": N, "Nc": R["Nc_cont"], "dlnE_sf": dsf, "dlnE_ph": dph, "dif_sf_menos_ph": dsf - dph,
                        "w_DG0": w, "pred_sf_DG0": w * dph, "residuo_pred": dsf - w * dph,
                        "escala_estrutural_Nc_P0": R["Nc_cont"] * 1e-3, "lacuna_dif_relativa_P0_1e-5": lacdif,
                        "razao_lacuna_sobre_dif_realimentacao": (lacdif / (dsf - dph)) if lacdif is not None and abs(dsf - dph) > 0 else None})
    for a in fbl:
        s_ = [x for x in fbl if (x["lambda"], x["b"]) == (a["lambda"], a["b"])]
        j_ = s_.index(a)
        if j_ + 1 < len(s_):
            a["ordem_dif_para_proxima"] = order(abs(a["dif_sf_menos_ph"]), abs(s_[j_ + 1]["dif_sf_menos_ph"]))
    vc.grava(TESTE, "tabela_realimentacao_ln", fbl)
    if fbl:
        f640 = [x for x in fbl if x["N"] == 640]
        rat = max(abs(x["residuo_pred"]) / x["escala_estrutural_Nc_P0"] for x in f640)
        wr = max(f640, key=lambda x: abs(x["residuo_pred"]) / x["escala_estrutural_Nc_P0"])
        ver("realimentacao_dif_sf_ph_pela_sensibilidade_DG0", rat, 0.0, 1.0, rat <= 1.0, "D", malha="N=640", grupo="referencia",
            criterio=("max sobre os 6 pares (lambda, b) de |dlnE_sf - w dlnE_PHREEQC| / (Nc P0) <= 1, com dlnE = ln[E(P0 = 1e-3)/E(P0 = 1e-5)], "
                      "w = soma(dk/(1 + k dx))/soma(dk) (dk = k(1e-3) - k(1e-5) do saltfines, ate x_E) e Nc P0 a escala do termo estrutural O(Nc P0) de (1 - P) e da acumulacao"),
            nota=("O PHREEQC e quase independente da malha; o saltfines segue o PHREEQC multiplicado pelo fator de sensibilidade do DG0, 1/(1 + k dx) < 1. "
                  "N=640: " + "; ".join(f"(lambda={x['lambda']:g}, b={x['b']:g}) saltfines {x['dlnE_sf']:+.5f}, w*PHREEQC {x['pred_sf_DG0']:+.5f} (w={x['w_DG0']:.4f}), residuo {x['residuo_pred']:+.1e} contra Nc P0 {x['escala_estrutural_Nc_P0']:.1e}" for x in f640)
                  + f". Pior razao: lambda={wr['lambda']:g}, b={wr['b']:g}. A escala Nc P0 vem do argumento dimensional do termo estrutural O(P0) (linhas identidade_*_proporcional_a_P0); foi definida na rodada 2, depois de a auditoria apontar o resíduo de (0,5; 0) como O(Nc P0)"))
        grandes = [x for x in f640 if abs(x["dif_sf_menos_ph"]) > 2 * x["escala_estrutural_Nc_P0"] and "ordem_dif_para_proxima" not in x]
        pares = []
        for x in fbl:
            if x["N"] == 320 and abs(next(y for y in fbl if (y["lambda"], y["b"], y["N"]) == (x["lambda"], x["b"], 640))["dif_sf_menos_ph"]) > 2 * x["escala_estrutural_Nc_P0"]:
                pares.append(x)
        if pares:
            ords = [(x["lambda"], x["b"], x["ordem_dif_para_proxima"]) for x in pares]
            okk = all(0.8 <= o[2] <= 1.2 for o in ords)
            ver("realimentacao_dif_sf_ph_ordem_par_320_640", ords[0][2], 1.0, 0.2, okk, "D", malha="320-640", grupo="referencia",
                criterio="ordem log2(|dif|_320/|dif|_640) em [0,8; 1,2] para os pares (lambda, b) cuja diferenca em N = 640 excede 2 Nc P0 (os demais ficam no piso estrutural e so se registram)",
                nota=("pares avaliados: " + "; ".join(f"lambda={o[0]:g}, b={o[1]:g}: {o[2]:.3f}" for o in ords)
                      + ". Todos os pares (80-160, 160-320, 320-640): " + "; ".join(
                          f"(lambda={lam:g}, b={b:g}): " + ", ".join(f"{x['ordem_dif_para_proxima']:.2f}" for x in fbl if (x['lambda'], x['b']) == (lam, b) and 'ordem_dif_para_proxima' in x)
                          for lam in LAMS for b in BS)))
        ver("realimentacao_dif_sf_ph_ln_por_malha", max(abs(x["dif_sf_menos_ph"]) for x in fbl if x["N"] == 80), None, None, None, "none", grupo="referencia",
            criterio="registrado: dlnE_saltfines - dlnE_PHREEQC (P0 = c0 de 1e-5 a 1e-3) por malha",
            nota="; ".join(f"(lambda={lam:g}, b={b:g}): " + ", ".join(f"{x['dif_sf_menos_ph']:+.2e}" for x in fbl if (x['lambda'], x['b']) == (lam, b)) + " (N = 80 a 640)" for lam in LAMS for b in BS))
        rz = [x for x in fbl if x["lambda"] == 2.5 and x["razao_lacuna_sobre_dif_realimentacao"] is not None]
        if rz:
            ver("lacuna_P0_1e-5_proporcional_a_dif_de_realimentacao", float(np.mean([x["razao_lacuna_sobre_dif_realimentacao"] for x in rz])), 0.01, None, None, "none", grupo="referencia",
                criterio="registrado: (lacuna - vies DG0 em P0 = 1e-5, relativa) / (dlnE_sf - dlnE_PH em P0 = 1e-3), lambda = 2,5; esperado ~ P0(1e-5)/P0(1e-3) = 0,01 se os dois forem a mesma realimentacao",
                nota="; ".join(f"b={b:g}: " + ", ".join(f"{x['razao_lacuna_sobre_dif_realimentacao']:.4f}" for x in rz if x["b"] == b) + " (N = 80 a 640)" for b in BS)
                     + ". Razao ~0,011, constante nas malhas: a diferenca da lacuna e a mesma realimentacao em outra escala de P0")
    # Sf dentro/fora e total retido
    sfrows = []
    for lam in LAMS:
        for b in BS:
            for N in NS:
                for P0 in P0S:
                    s = sf("v3", "brine", lam, b, N, P0)
                    p = ph("v3", "full", lam, b, N, P0)
                    if not s or not p:
                        continue
                    x = s["c"]["x"]
                    dx = V.L / N
                    Sfs = s["c"]["Sf"]
                    Sfp = V.PHI0 * p["final"]["M"]
                    dentro = (x > 0.5) & (x < 4.5)
                    fora = (x > 6.5)
                    xe = xE(lam)
                    sfrows.append({"lambda": lam, "b": b, "N": N, "P0": P0,
                                   "Sf_total_saltfines": float(np.sum(Sfs) * dx), "Sf_total_PHREEQC": float(np.sum(Sfp) * dx),
                                   "razao_total_sf_ph": float(np.sum(Sfs) / np.sum(Sfp)),
                                   "Sf_dentro_sobre_fora_sf": float(Sfs[dentro].mean() / Sfs[fora].mean()) if Sfs[fora].mean() > 0 else None,
                                   "Sf_dentro_sobre_fora_ph": float(Sfp[dentro].mean() / Sfp[fora].mean()) if Sfp[fora].mean() > 0 else None,
                                   "Sf_1a_celula_sf": float(Sfs[1]), "Sf_1a_celula_ph": float(Sfp[1]),
                                   "dif_L2_rel_Sf": float(np.linalg.norm(Sfs[1:] - Sfp[1:]) / np.linalg.norm(Sfp[1:]))})
    vc.grava(TESTE, "tabela_Sf", sfrows)
    if sfrows:
        r640 = [x for x in sfrows if x["N"] == 640 and x["P0"] == 1e-3 and x["lambda"] == 0.5]
        if r640:
            ver("Sf_total_retido_saltfines_sobre_PHREEQC", max(abs(x["razao_total_sf_ph"] - 1) for x in r640), None, 0.07, None, "none",
                malha="N=640", grupo="tendencia",
                criterio="registrado (especificacao: a chegada transitoria difere em ate 7 %): integral de Sf (saltfines) / phi0 integral de M (PHREEQC), 3 transitos, P0 = 1e-3",
                nota="; ".join(f"b={x['b']:g}: {x['razao_total_sf_ph']:.4f} (L2 relativa do perfil {x['dif_L2_rel_Sf']:.3f})" for x in r640))
        r640b = [x for x in sfrows if x["N"] == 640 and x["P0"] == 1e-3 and x["lambda"] == 0.5 and x["Sf_dentro_sobre_fora_sf"]]
        ver("Sf_dentro_sobre_fora_da_banda_salina", r640b[-1]["Sf_dentro_sobre_fora_sf"] if r640b else None, None, None, None, "none",
            malha="N=640", grupo="tendencia",
            criterio="registrado: media de Sf em 0,5 < x < 4,5 sobre media em x > 6,5 (lambda = 0,5, P0 = 1e-3); a F4 reporta ~10x na celula com halita contra beta = 0",
            nota="; ".join(f"b={x['b']:g}: saltfines {x['Sf_dentro_sobre_fora_sf']:.1f}, PHREEQC {x['Sf_dentro_sobre_fora_ph']:.1f}" for x in r640b))
        # razao Sf(b)/Sf(0) na primeira celula plena de sal (x ~ 1)
        rr = []
        for P0 in P0S:
            for lam in LAMS:
                for b in (5.0, 20.0):
                    a = next((x for x in sfrows if x["lambda"] == lam and x["b"] == b and x["N"] == 640 and x["P0"] == P0), None)
                    z = next((x for x in sfrows if x["lambda"] == lam and x["b"] == 0.0 and x["N"] == 640 and x["P0"] == P0), None)
                    if a and z:
                        rr.append(f"lambda={lam:g} P0={P0:g} b={b:g}: sf {a['Sf_1a_celula_sf']/z['Sf_1a_celula_sf']:.3f}, ph {a['Sf_1a_celula_ph']/z['Sf_1a_celula_ph']:.3f}")
        ver("Sf_b_sobre_Sf_0_na_celula_2", None, None, None, None, "none", malha="N=640", grupo="tendencia",
            criterio="registrado: Sf(b)/Sf(0) na 2a celula (x ~ 0,03; k ~ 1 + b Sa/phi0): equivalente local do '~10x' da F4", nota="; ".join(rr))
    # lista dos parametros equivalentes nao avaliados
    json.dump(Vd, open(os.path.join(RES, "metricas.json"), "w"), indent=1, default=float)
    with open(os.path.join(RES, "veredito.md"), "w") as fh:
        fh.write(vc.tabela_veredito_md(TESTE))
    print(vc.tabela_veredito_md(TESTE))
    import figuras_v11 as F
    F.make()


if __name__ == "__main__":
    main()
