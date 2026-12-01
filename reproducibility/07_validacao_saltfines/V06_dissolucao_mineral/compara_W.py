# -*- coding: utf-8 -*-
"""V06, adendo "Leitura do autor (Wang)" - metricas, criterios, veredito e figuras da configuracao W.

Uso (depois de gera_pqi_W.py, roda_phreeqc_W.py e roda_W.py all; chamado tambem no fim de compara.py):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V06_dissolucao_mineral
    python3 compara_W.py

Le apenas resultados/ e V01_ancoras/resultados. Acrescenta linhas a resultados/veredito.json (vc.veredito substitui por
nome de metrica; nao apaga as linhas existentes) e escreve resultados/metricas_W.json e figuras/fig8..fig10 (PNG, fundo
branco, 200 dpi, rotulos em ingles).

Definicoes (as de compara.py, com a janela de ajuste de W):
  Janela de ajuste de v_f/v: de 1 PV (t = phi0 L/u = 1.5, shift = N: o CO2 ja atravessou o dominio) ao fim da rodada
  (t = 3.3 = 2.2 PV). A matriz pede t > 2 PV, mas com v_f/v ~ 0.36 a frente so atravessa o dominio em 2.8 PV; a regra
  "de 1 PV ao fim" foi fixada antes de ver os resultados.
  RH_sf = dc/(n + dc), dc = c_e c_inlet/c_g = 0.999 c_e, n = gamma D_max/phi0 = 0.0021.
  RH_corr: RH_sf com o CO2 que enche o poro criado (compara.rh_corr).
  RH_PQ = dCa/(n_cal + dCa), n_cal = n V_b/V_cal (V_b = 1089.84 cm3/kgw, a base de c_e).
  Correspondencia dc <-> dCa V_cal/V_b e n <-> n_cal V_cal/V_b com o mesmo V_b.
  Decomposicao de RH_sf/RH_PQ - 1 em (todas em c, na base V_b; f(c) = c/(n + c)):
     c_sf   = 0.999 c_e(S3) = 0.999 (Ca_aberto - Ca_form) V_cal/V_b
     c_a    = 0.999 Ca_aberto V_cal/V_b          (sem subtrair a agua de formacao)
     c_b    = Ca_aberto V_cal/V_b                (sem o fator 0.999 de c_inlet)
     c_PQ   = dCa_coluna V_cal/V_b               (Ca de sistema fechado)
  Rodada 4 (auditoria r3):
   * janela com tolerancia no limite inferior (t >= PV - 1e-9; para N = 100, t = 1.4999999999999976 ficava de fora);
   * C-phi dividido em "poro igual ao mineral" (controle G1: gamma = 1, mesmo n) e amplificacao 1/gamma (classe E);
   * colunas PHREEQC de diagnostico com influente = agua de formacao (form_a0): c_e por Delta Ca (S3) so e coerente com
     a frente se o influente tem o Ca da formacao;
   * W_inventario_n_igual calculada da calcita inicial lida na saida do PHREEQC (nao do manifesto).
  Poro criado por volume de salmoura (leitura do autor): M_plato/gamma = c_eq/gamma ; mineral dissolvido no PHREEQC por
  volume de salmoura: dCa V_cal/V_b.
"""
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import compara as c  # noqa: E402  (funcoes de leitura e rh_corr; compara.main nao e chamado aqui)
from comum import vcomum as vc  # noqa: E402

RES, FIG, TESTE, L, PHI0, U, V, V_CAL = c.RES, c.FIG, c.TESTE, c.L, c.PHI0, c.U, c.V, c.V_CAL
NS = (50, 100, 200)
T_END = 3.3
PV = PHI0 * L / U              # 1.5
TOL_T = 1e-9                   # tolerancia de ponto flutuante nos limites da janela (t = 1.4999999999999976 em N = 100)
JANELA = (PV - TOL_T, T_END + TOL_T)
MANW = json.load(open(os.path.join(AQUI, "pqi", "manifesto_pqi_W.json")))
NCAL_W = MANW["n_cal"]
N_W = MANW["n"]
V_B = MANW["V_b"]
GAMMA = MANW["gamma_diss"]
V01 = c.V01
CONJ_S3 = vc.conjuntos("S3")
pct = c.pct


def f_rh(cc):
    return cc / (N_W + cc)


def pq_coluna(N, nome, ca_infl=0.0):
    """Metricas de uma coluna PHREEQC de W. ca_infl: Ca do influente (0 na coluna C2; Ca_form na form_a0); dCa = Ca_platao - ca_infl."""
    rows = c.pq_rows(f"v06_W_N{N:03d}_{nome}")
    ser = c.pq_serie(rows, NCAL_W, N, None)
    sh = ser["shift"].astype(float)
    b, a0, nfit = c.ajuste(sh, ser["dis_cel"], (N, 1e12))
    bh, _, _ = c.ajuste(sh, ser["half_cel"], (N, 1e12))
    last = ser["pp"][max(ser["pp"])]
    dca = float(last["ca"][-1]) - ca_infl
    dx = L / N
    m = sh >= N
    rh_pq = dca / (NCAL_W + dca)
    # taxa de dissolucao por intervalo de saida, em unidades de RH_PQ: (d dis_cel/d shift)/RH_PQ - 1 (serrilhado do PHREEQC)
    taxa = np.diff(ser["dis_cel"][m]) / np.diff(sh[m]) / rh_pq - 1.0
    primeiro = ser["pp"][min(ser["pp"])]
    cal0 = float(primeiro["cal"][0])             # calcita inicial (mol/kgw) lida da saida do PHREEQC (shift 0)
    ca0_fim = float(primeiro["ca"][-1])          # Ca da agua de formacao na ultima celula no shift 0
    # mineral dissolvido por volume de poro integrado: sum (n_cal - cal) V_cal/V_b * phi0 dx (m3 mineral / m2)
    mineral_pq = float((NCAL_W - last["cal"]).sum() * V_CAL / V_B * PHI0 * dx)
    return {"alpha": 0.0 if nome.endswith("a0") else dx, "vf_v_inv": b, "ca_influente": ca_infl, "cal0": cal0, "ca0_ultima_celula": ca0_fim,
            "taxa_rel_min": float(taxa.min()), "taxa_rel_max": float(taxa.max()), "ca_na_frente_celulas": dca / NCAL_W, "vf_v_half": bh, "intercepto_cel": a0, "n_ajuste": nfit,
            "dCa": dca, "RH_PQ": rh_pq, "shift_final": float(sh[-1]), "t_final": float(ser["t"][-1]),
            "dis_final_cel": float(ser["dis_cel"][-1]), "mineral_PQ_final": mineral_pq,
            "diff_meia_inv_cel": float(np.max(np.abs(ser["half_cel"][m] - ser["dis_cel"][m]))),
            "serie": {"t": ser["t"].tolist(), "shift": sh.tolist(), "dis_cel": ser["dis_cel"].tolist(),
                      "half_cel": ser["half_cel"].tolist()},
            "perfil_fracao_dissolvida": (1.0 - last["cal"] / NCAL_W).tolist(), "perfil_Ca": last["ca"].tolist()}


def sf_met(cfg, N):
    ser, meta = c.sf_carrega(cfg, N)
    d = c.carrega(f"sf_{cfg}_N{N:03d}_serie")
    p = d["meta"]["params"]
    dx = L / N
    t = ser["t"]
    b, a0, nfit = c.ajuste(t, ser["xf_inv"], JANELA)
    bh, _, _ = c.ajuste(t, ser["xf_half"], JANELA)
    rh = meta["RH"]
    rhc, ratio_c = c.rh_corr(meta, p)
    # RH_corr com poro criado igual ao mineral dissolvido (gamma = 1, D_max_eq = gamma D_max, mesmo n): analitico
    rh_g1, ratio_g1 = c.rh_corr({"Dmax": p["gamma_diss"] * meta["Dmax"]}, dict(p, gamma_diss=1.0))
    vf_v = b / V
    m = t >= PV - TOL_T
    dts = np.diff(np.concatenate([[0.0], t]))
    ic = np.where(dts < 0.999 * meta["dt"])[0]
    perf = c.sf_perfis(cfg, N)
    tl = max(perf)
    pl = perf[tl]
    Dmax = meta["Dmax"]
    plato_M, plato_C = float(ser["M_plato"][-1]), float(ser["C_plato"][-1])
    escala = max(np.max(np.abs(ser["D_tot"])) * p["gamma_diss"], 1e-30)
    return {"N": N, "dx": dx, "dt": meta["dt"], "n_steps": meta["n_steps"], "n_cuts": meta["n_cuts"],
            "Da_celula": meta["Da_celula"], "vf_v_inv": vf_v, "vf_v_half": bh / V, "RH": rh, "RH_corr": rhc,
            "Ca_over_Cb": ratio_c, "RH_corr_poro_igual_mineral": rh_g1, "Ca_over_Cb_poro_igual_mineral": ratio_g1,
            "rel_RH": vf_v / rh - 1.0, "rel_RH_corr": vf_v / rhc - 1.0,
            "intercepto": a0, "n_ajuste": nfit, "xf_final": float(ser["xf_inv"][-1]), "t_final": float(t[-1]),
            "xf_final_sobre_L": float(ser["xf_inv"][-1] / L), "cortes_dt": [int(i + 1) for i in ic],
            "diff_meia_inv_cel": float(np.max(np.abs(ser["xf_half"][m] - ser["xf_inv"][m])) / dx),
            "plato_M": plato_M, "plato_C": plato_C, "fechamento_M_sobre_C": plato_M / plato_C / (p["c_e"] / p["c_g"]),
            "c_eq_nominal": meta["c_eq_nominal"], "c_e": p["c_e"], "gamma_diss": p["gamma_diss"],
            "phi_max_ratio": p["phi_max_ratio"], "eps_diss": p["eps_diss"], "c_inlet": p["c_inlet"], "n_saltfines": meta["n_saltfines"],
            "balanco_max_rel": float(np.max(np.abs(ser["balanco_phiM_gD"])) / escala),
            "D_min": float(ser["D_min_campo"].min()), "phi_max": float(ser["phi_max_campo"].max()),
            "D_tot_final": float(ser["D_tot"][-1]), "M_tot_final": float(ser["M_tot"][-1]),
            "M_saida_final": float(ser["M_saida_acum"][-1]),
            "serie": {"t": t.tolist(), "xf_inv": ser["xf_inv"].tolist(), "xf_half": ser["xf_half"].tolist()},
            "perfil": {k: pl[k].tolist() for k in ("x", "D", "M", "C", "phi")}, "t_perfil": tl, "Dmax": Dmax}


def decompoe_W(pq100):
    ca_ab = V01["Ca_abs_calcite_m0"]
    ca_form = V01["Ca_form_calcite_si-1.0"]
    dca = pq100["a0"]["dCa"]
    ce_s3 = CONJ_S3["overrides"]["c_e"]
    k = V_CAL / V_B
    c_sf = 0.999 * ce_s3
    c_a = 0.999 * ca_ab * k
    c_b = ca_ab * k
    c_pq = dca * k
    return {"V_b": V_B, "Ca_aberto": ca_ab, "Ca_form": ca_form, "dCa_coluna": dca, "c_e_S3": ce_s3,
            "c_sf": c_sf, "c_a": c_a, "c_b": c_b, "c_PQ": c_pq,
            "c_formacao": c_a / c_sf - 1.0, "c_sat": c_b / c_a - 1.0, "c_aberto_fechado": c_pq / c_b - 1.0,
            "c_total": c_sf / c_pq - 1.0,
            "rh_formacao": f_rh(c_sf) / f_rh(c_a) - 1.0, "rh_sat": f_rh(c_a) / f_rh(c_b) - 1.0,
            "rh_aberto_fechado": f_rh(c_b) / f_rh(c_pq) - 1.0, "rh_total": f_rh(c_sf) / f_rh(c_pq) - 1.0,
            "RH_sf": f_rh(c_sf), "RH_PQ_equiv": f_rh(c_pq)}


def decompoe_cphi(out):
    """Divide o C-phi de W (vf/RH - 1) em (poro igual ao mineral) x (amplificacao 1/gamma), por N, com o controle G1 (medido) e o
    valor analitico; e escreve a decomposicao multiplicativa rel_P = (1 + rh_total)(1 + poro=mineral)(1 + 1/gamma)(1 + coluna) - 1,
    exata por construcao (os fatores telescopam: r_poro = G1/RH, r_amp = W/G1, coluna = RH_PQ/v_PQ). O conteudo nao trivial esta
    em G1 contra RH_corr(G1), em W/G1 medido contra o analitico e em RH_PQ medido contra a formula (auditoria r4, ponto 2.1)."""
    dec = out["decomposicao"]
    res = {}
    for N in NS:
        w, g1 = out["sf"]["W"][str(N)], out["sf"]["G1"][str(N)]
        pq = out["pq"][str(N)]["a0"]
        f = out["pq_form"][str(N)]
        r_poro = g1["vf_v_inv"] / w["RH"] - 1.0                  # C-phi com poro igual ao mineral (medido no controle G1)
        r_amp = w["vf_v_inv"] / g1["vf_v_inv"] - 1.0              # amplificacao 1/gamma (W contra G1)
        r_poro_an = w["RH_corr_poro_igual_mineral"] / w["RH"] - 1.0
        r_amp_an = w["RH_corr"] / w["RH_corr_poro_igual_mineral"] - 1.0
        col = pq["RH_PQ"] / pq["vf_v_inv"] - 1.0                  # a coluna abaixo da propria RH entra com sinal positivo
        rel_p = w["vf_v_inv"] / pq["vf_v_inv"] - 1.0
        prod = (1 + dec["rh_total"]) * (1 + r_poro) * (1 + r_amp) * (1 + col) - 1.0
        # coluna com influente de formacao
        rh_f_formula = f_rh(0.999 * dec["c_e_S3"]) / f["RH_PQ"] - 1.0
        col_f = f["RH_PQ"] / f["vf_v_inv"] - 1.0
        rel_pf = w["vf_v_inv"] / f["vf_v_inv"] - 1.0
        prod_f = (1 + rh_f_formula) * (1 + r_poro) * (1 + r_amp) * (1 + col_f) - 1.0
        res[str(N)] = {
            "rel_RH_W": w["rel_RH"], "poro_igual_mineral": r_poro, "poro_igual_mineral_analitico": r_poro_an,
            "amplificacao_1_sobre_gamma": r_amp, "amplificacao_1_sobre_gamma_analitico": r_amp_an,
            "produto_C_phi_exato_por_construcao": (1 + r_poro) * (1 + r_amp) - 1.0, "vf_v_G1": g1["vf_v_inv"], "rel_RH_corr_G1": g1["rel_RH_corr"],
            "razao_W_sobre_G1": w["vf_v_inv"] / g1["vf_v_inv"],
            "coluna_sobre_RH_sinal_positivo": col, "rel_P": rel_p, "rel_P_pelo_produto_exato_por_construcao": prod,
            "rel_P_sem_1_sobre_gamma": (1 + rel_p) / (1 + r_amp) - 1.0,
            "form": {"dCa": f["dCa"], "RH_PQ": f["RH_PQ"], "vf_v_PQ": f["vf_v_inv"], "autoconsistencia": f["vf_v_inv"] / f["RH_PQ"] - 1.0,
                     "c_equivalente": f["dCa"] * V_CAL / V_B, "c_equiv_sobre_c_sf": f["dCa"] * V_CAL / V_B / (0.999 * dec["c_e_S3"]) - 1.0,
                     "rh_sf_sobre_rh_form": rh_f_formula, "coluna_sobre_RH_sinal_positivo": col_f,
                     "rel_P_form_W": rel_pf, "rel_P_form_pelo_produto_exato_por_construcao": prod_f,
                     "rel_P_form_G1": g1["vf_v_inv"] / f["vf_v_inv"] - 1.0}}
    return res


def metricas():
    out = {"parametros": MANW, "pq": {}, "sf": {}}
    for N in NS:
        out["pq"][str(N)] = {nm: pq_coluna(N, nm) for nm in ("a0", "adx")}
        out["sf"].setdefault("W", {})[str(N)] = sf_met("W", N)
    out["sf"]["W_eps2"] = {"100": sf_met("W_eps2", 100)}
    out["sf"]["G1"] = {str(N): sf_met("G1", N) for N in NS}
    ca_form = V01["Ca_form_calcite_si-1.0"]
    out["pq_form"] = {str(N): pq_coluna(N, "form_a0", ca_infl=ca_form) for N in NS}
    if os.path.exists(os.path.join(RES, "sf_W_cabs_N100_serie.json")):
        out["sf"]["W_cabs"] = {"100": sf_met("W_cabs", 100)}
    out["decomposicao"] = decompoe_W(out["pq"]["100"])
    out["c_phi"] = decompoe_cphi(out)
    # poro criado x mineral dissolvido
    w100 = out["sf"]["W"]["100"]
    dca = out["pq"]["100"]["a0"]["dCa"]
    pq_min_vol = dca * V_CAL / V_B                                   # mineral por volume de salmoura (PHREEQC)
    c_eq_med = w100["plato_M"]                                       # M no platao (soluto, em volume de mineral)
    out["poro"] = {"mineral_PQ_por_vol_salmoura": pq_min_vol, "c_eq_sf_medido": c_eq_med,
                   "poro_criado_sf_por_vol_salmoura": c_eq_med / GAMMA, "um_sobre_gamma": 1.0 / GAMMA,
                   "razao_poro_sf_sobre_mineral_PQ": (c_eq_med / GAMMA) / pq_min_vol,
                   "razao_mineral_sf_sobre_mineral_PQ": c_eq_med / pq_min_vol}
    for N in NS:
        s = out["sf"]["W"][str(N)]
        pqN = out["pq"][str(N)]["a0"]
        dx = L / N
        D_tot, Mmin = s["D_tot_final"], s["M_tot_final"] + s["M_saida_final"]
        out["poro"][f"N{N}"] = {
            "poro_criado_sf": D_tot, "mineral_dissolvido_sf": Mmin, "fator_medido": D_tot / Mmin,
            "mineral_PQ": pqN["mineral_PQ_final"], "poro_sobre_mineral_PQ": D_tot / pqN["mineral_PQ_final"],
            "mineral_sf_sobre_mineral_PQ": Mmin / pqN["mineral_PQ_final"],
            "xf_sf_sobre_xf_PQ": s["xf_final"] / (pqN["dis_final_cel"] * dx)}
    return out


# ---------------------------------------------------------------------------
def compara(out):
    ver = lambda *a, **k: vc.veredito(TESTE, *a, conjunto="W", **k)  # noqa: E731
    W = out["sf"]["W"]
    dec = out["decomposicao"]
    vfs = []
    for N in NS:
        a = W[str(N)]
        pq0 = out["pq"][str(N)]["a0"]
        # PHREEQC: autoconsistencia com a RH
        rel_q = pq0["vf_v_inv"] / pq0["RH_PQ"] - 1
        ver(f"W_PQ_vf_v_contra_RH_N{N}", pq0["vf_v_inv"], pq0["RH_PQ"], 0.005, abs(rel_q) <= 0.005, "none" if abs(rel_q) <= 0.005 else "D", malha=N,
            nota=(f"alpha = 0; n_cal = {NCAL_W:.6f} mol/kgw; dCa = {pq0['dCa']:.6f} mol/kgw; desvio {pct(rel_q)}; "
                  f"janela de 1 PV ao fim ({pq0['n_ajuste']} pontos, frente de {pq0['vf_v_inv'] * (pq0['shift_final'] - N):.0f} celulas na janela). "
                  f"Causa: serrilhado do PHREEQC{' (tratado como D, mas nao convergente monotonamente com N: o criterio D da matriz nao fica demonstrado)' if abs(rel_q) > 0.005 else ''}; a taxa de dissolucao por intervalo de saida oscila entre {pct(pq0['taxa_rel_min'])} e {pct(pq0['taxa_rel_max'])} de RH_PQ "
                  f"porque o Ca acumulado na celula da frente varia ate dCa/n_cal = {pq0['ca_na_frente_celulas']:.2f} celula e o inventario conta so a calcita (intercepto do ajuste {pq0['intercepto_cel']:.3f} celula)"),
            criterio="|rel| <= 0.5 % (checagem do lado PHREEQC)", grupo="procedimento")
        ok_rh = abs(a["rel_RH"]) <= 0.005
        ver(f"W_rel_RH_N{N}", a["rel_RH"], 0.0, 0.005, ok_rh, "none" if ok_rh else "E", malha=N, dt=a["dt"],
            nota=(f"v_f/v = {a['vf_v_inv']:.5f}; RH nominal = {a['RH']:.5f}; a RH nominal da matriz omite o CO2 que enche o poro criado "
                  f"(C_a/C_b = {a['Ca_over_Cb']:.4f}); com ele RH_corr = {a['RH_corr']:.5f} e o desvio e {pct(a['rel_RH_corr'])}. "
                  f"CLASSE E (auditoria r4, ponto 2.2): o C-phi de {pct(a['rel_RH'])} e quase todo consequencia do fator 1/gamma, hipotese estrutural de Wang et al. (decisao do autor, item 3): "
                  f"{pct(out['c_phi'][str(N)]['poro_igual_mineral'])} com poro igual ao mineral (controle G1, que passaria o limite de 0.5 %) e {pct(out['c_phi'][str(N)]['amplificacao_1_sobre_gamma'])} pela amplificacao 1/gamma. "
                  "Grupo especificacao mantido: a RH nominal da matriz omite o CO2 do poro criado, e o desvio contra RH_corr e de 1e-6. A classe E vem do item 3 da decisao do autor (hipotese estrutural 1/gamma), nao da definicao literal da secao 2.6 da matriz (efeito que o PHREEQC tem e o saltfines nao); a matriz atribuiria a falha de rel_RH a classe M (contradiz a forma fechada do proprio saltfines), o que nao se aplica porque o saltfines reproduz RH_corr a 1e-6 e o controle G1 reproduz RH_corr(G1) a 3e-5"),
            criterio="|rel_RH| <= 0.5 % (RH nominal da matriz)", grupo="especificacao")
        ok_c = abs(a["rel_RH_corr"]) <= 0.005
        ver(f"W_rel_RH_corr_N{N}", a["rel_RH_corr"], 0.0, 0.005, ok_c, "none" if ok_c else "D", malha=N, dt=a["dt"],
            nota=f"v_f/v = {a['vf_v_inv']:.5f} contra RH_corr = {a['RH_corr']:.5f} (RH de phi M - gamma D acoplada a RH de phi C)",
            criterio="|rel_RH_corr| <= 0.5 %", grupo="codigo")
        rel_p = a["vf_v_inv"] / pq0["vf_v_inv"] - 1
        a["rel_P"] = rel_p
        cp = out["c_phi"][str(N)]
        ok_p = abs(rel_p) <= 0.02
        ver(f"W_rel_P_N{N}", rel_p, 0.0, 0.02, ok_p, "none" if ok_p else "C", malha=N, dt=a["dt"],
            nota=(f"v_f/v sf = {a['vf_v_inv']:.5f}; PHREEQC (alpha=0) = {pq0['vf_v_inv']:.5f}; rel_P = (1 + RH_sf/RH_PQ - 1)(1 + C-phi)(1 + coluna) - 1 = {pct(rel_p)}. "
                  f"RH_sf/RH_PQ - 1 = {pct(dec['rh_total'])} = agua de formacao subtraida em c_e(S3) {pct(dec['rh_formacao'])} x fator 0.999 de c_inlet {pct(dec['rh_sat'])} x Ca de sistema aberto contra fechado "
                  f"{pct(dec['rh_aberto_fechado'])} (classe C: c_e por Delta Ca contra a coluna C2, cujo influente nao tem Ca). "
                  f"C-phi {pct(a['rel_RH'])} = poro igual ao mineral {pct(cp['poro_igual_mineral'])} x amplificacao 1/gamma {pct(cp['amplificacao_1_sobre_gamma'])} (classe E, controle G1). "
                  f"A coluna fica abaixo da propria RH ({pct(pq0['vf_v_inv'] / pq0['RH_PQ'] - 1)}) e entra com sinal positivo ({pct(cp['coluna_sobre_RH_sinal_positivo'])}). "
                  f"Sem o fator 1/gamma, rel_P seria {pct(cp['rel_P_sem_1_sobre_gamma'])}; com o influente de formacao (W_form_*), {pct(cp['form']['rel_P_form_W'])}"),
            criterio="|rel_P| <= 2 %", grupo="mapeamento")
        # posicao da frente: sf contra PHREEQC no fim
        xr = out["poro"][f"N{N}"]["xf_sf_sobre_xf_PQ"] - 1.0
        dcel = (a["xf_final"] - pq0["dis_final_cel"] * (L / N)) / (L / N)
        ver(f"W_posicao_frente_sf_contra_PQ_N{N}", xr, 0.0, 0.02, abs(xr) <= 0.02, "none" if abs(xr) <= 0.02 else "C", malha=N,
            nota=(f"x_f(t = {T_END}): saltfines {a['xf_final']:.4f} ({a['xf_final'] / (L / N):.2f} celulas) contra PHREEQC {pq0['dis_final_cel'] * (L / N):.4f} "
                  f"({pq0['dis_final_cel']:.2f} celulas); diferenca {dcel:+.2f} celulas; x_f/L = {a['xf_final_sobre_L']:.2f} (saltfines); "
                  f"o serrilhado do PHREEQC (Ca na celula da frente, ate {pq0['ca_na_frente_celulas']:.2f} celula) entra na posicao do PHREEQC"),
            criterio="|x_f,sf/x_f,PQ - 1| <= 2 % em t = 3.3 (mesmo limite de rel_P; criterio meu)", grupo="mapeamento")
        ver(f"W_meia_altura_vs_inventario_sf_N{N}", a["diff_meia_inv_cel"], 0.0, 1.0, a["diff_meia_inv_cel"] <= 1.0,
            "none" if a["diff_meia_inv_cel"] <= 1.0 else "D", malha=N, nota="max |x_half - x_inv|/dx para t >= 1 PV",
            criterio="<= 1 celula", grupo="codigo")
        ver(f"W_meia_altura_vs_inventario_PQ_N{N}", pq0["diff_meia_inv_cel"], 0.0, 1.0, pq0["diff_meia_inv_cel"] <= 1.0,
            "none" if pq0["diff_meia_inv_cel"] <= 1.0 else "D", malha=N,
            nota="max |posicao calcita=n/2 - inventario| em celulas, shift >= N (1 PV), alpha = 0", criterio="<= 1 celula", grupo="codigo")
        ver(f"W_Da_celula_N{N}", a["Da_celula"], 3.0, None, a["Da_celula"] >= 3.0, "none", malha=N, dt=a["dt"],
            nota="Da = dt/eps_diss", criterio=">= 3", grupo="codigo")
        ver(f"W_x_f_dentro_do_dominio_N{N}", a["xf_final_sobre_L"], None, 0.9, a["xf_final_sobre_L"] <= 0.9, "none", malha=N,
            nota=f"x_f(t = {T_END})/L; a frente prevista anda a {a['RH_corr']:.3f} v", criterio="x_f(fim)/L <= 0.9", grupo="especificacao")
        vfs.append(a["vf_v_inv"])
    spread = (max(vfs) - min(vfs)) / np.mean(vfs)
    errs = [W[str(N)]["rel_RH_corr"] for N in NS]
    ver("W_vf_v_sf_independente_da_malha", spread, 0.0, 0.005, spread <= 0.005, "none" if spread <= 0.005 else "D",
        nota=f"v_f/v = {', '.join(f'{v:.5f}' for v in vfs)} para N = 50/100/200; erros contra RH_corr {', '.join(pct(e) for e in errs)} (ja convergido: a ordem nao e mensuravel)",
        criterio="(max - min)/media <= 0.5 %", grupo="refino")
    e2 = out["sf"]["W_eps2"]["100"]
    d = e2["vf_v_inv"] / W["100"]["vf_v_inv"] - 1
    ver("W_vf_v_sf_independente_de_Da", d, 0.0, 0.005, abs(d) <= 0.005, "none" if abs(d) <= 0.005 else "D", malha=100,
        nota=f"eps_diss 5e-4 -> 2.5e-4 (Da {W['100']['Da_celula']:.0f} -> {e2['Da_celula']:.0f}); v_f/v {W['100']['vf_v_inv']:.6f} -> {e2['vf_v_inv']:.6f}",
        criterio="|v(eps/2)/v(eps) - 1| <= 0.5 %", grupo="refino")
    pior = max(out["sf"][k][n]["balanco_max_rel"] for k in out["sf"] for n in out["sf"][k])
    ver("W_balanco_phiM_menos_gammaD", pior, 0.0, 1e-9, pior <= 1e-9, "none" if pior <= 1e-9 else "M",
        nota="max sobre todos os passos e rodadas W/W_eps2/W_cabs/G1 de |phi M - gamma D + saida acumulada| / (gamma D_tot max)",
        criterio="<= 1e-9", grupo="codigo")
    cuts = sum(out["sf"][k][n]["n_cuts"] for k in out["sf"] for n in out["sf"][k])
    ver("W_n_cuts_total", cuts, 0, 0, cuts == 0, "none" if cuts == 0 else "D",
        nota="rodadas W, W_eps2, W_cabs, G1 a dt fixo (Cr = 1)", criterio="== 0", grupo="codigo")
    fech = max(abs(W[str(N)]["fechamento_M_sobre_C"] - 1.0) for N in NS)
    ver("W_fechamento_local_M_sobre_C", fech, 0.0, 1e-6, fech <= 1e-6, "none" if fech <= 1e-6 else "M",
        nota="plato a jusante da frente: (M/C)/(c_e/c_g) - 1 (c_eq = c_e chi/c_g, S_l = 1)", criterio="<= 1e-6", grupo="codigo")
    dmin = min(W[str(N)]["D_min"] for N in NS)
    pmax = max(W[str(N)]["phi_max"] for N in NS)
    ver("W_phi_max_fisico", pmax, 1.0, None, pmax <= 1.0 and dmin >= -1e-12, "none",
        nota=f"phi_max = phi0 + D_max = {pmax:.4f} (D_max = 0.015); D_min = {dmin:.2e} (erro de arredondamento); porosidade fisica, ao contrario da leitura B (phi_max = 1.49)",
        criterio="phi_max <= 1 e D >= 0", grupo="codigo")
    # inventario: n do saltfines contra a calcita INICIAL lida na saida do PHREEQC (shift 0, celula 1), nao do manifesto
    # (a versao anterior comparava n com n_cal do manifesto, derivado do proprio n: tautologica; os .pqi traziam 6 casas)
    n_sf = W["100"]["n_saltfines"]
    invs = {N: out["pq"][str(N)]["a0"]["cal0"] * V_CAL / V_B / n_sf - 1.0 for N in NS}
    inv = max(invs.values(), key=abs)
    ver("W_inventario_n_igual", inv, 0.0, 1e-9, abs(inv) <= 1e-9, "none" if abs(inv) <= 1e-9 else "M",
        nota=(f"n = gamma D_max/phi0 = {n_sf:.9f} (meta do saltfines) contra calcita inicial lida da saida do PHREEQC (shift 0) x V_cal/V_b = "
              f"{out['pq']['100']['a0']['cal0'] * V_CAL / V_B:.9f} (n_cal lido = {out['pq']['100']['a0']['cal0']:.12f} mol/kgw; .pqi com 12 casas); "
              f"desvio por malha {', '.join(f'{invs[N]:.1e}' for N in NS)}; com 6 casas no .pqi (versao anterior) seria -4.7e-6"),
        criterio="|razao - 1| <= 1e-9 (calcita inicial da saida do PHREEQC)", grupo="mapeamento")
    # fator de desagregacao medido (poro criado / mineral dissolvido no saltfines)
    fm = [out["poro"][f"N{N}"]["fator_medido"] for N in NS]
    dev = max(abs(f / (1.0 / GAMMA) - 1.0) for f in fm)
    ver("W_fator_desagregacao_medido", fm[1], 1.0 / GAMMA, 1e-9, dev <= 1e-9, "none" if dev <= 1e-9 else "M",
        nota=f"poro criado (int D dx) / mineral dissolvido (int phi M dx + efluente) = {', '.join(f'{f:.6f}' for f in fm)} para N = 50/100/200; 1/gamma = {1 / GAMMA:.6f}. O fator e a hipotese de modelo (Wang et al.), implementada como declarada",
        criterio="|fator gamma - 1| <= 1e-9", grupo="codigo")
    po = out["poro"]
    ver("W_poro_criado_por_vol_salmoura_contra_mineral_PQ", fm[1], po["um_sobre_gamma"], None, None, "E",
        nota=(f"fator de desagregacao (poro criado / mineral dissolvido, saltfines) = {fm[1]:.6f} = 1/gamma ({po['um_sobre_gamma']:.2f}): hipotese estrutural, fora do alcance do PHREEQC. "
              f"Por volume de salmoura: poro criado c_eq/gamma = {po['poro_criado_sf_por_vol_salmoura']:.5f} (c_eq medido no platao = {po['c_eq_sf_medido']:.6f}, nominal 0.999 c_e = {W['100']['c_eq_nominal']:.6f}) "
              f"contra mineral do PHREEQC dCa V_cal/V_b = {po['mineral_PQ_por_vol_salmoura']:.6f}: razao {po['razao_poro_sf_sobre_mineral_PQ']:.2f} = 1/gamma x {po['razao_mineral_sf_sobre_mineral_PQ']:.4f}; "
              "o segundo fator e o residuo de c_e (classe C, ver W_mineral_dissolvido_sf_contra_PQ)"),
        criterio="registrado (hipotese estrutural, classe E)", grupo="estrutural")
    ver("W_mineral_dissolvido_sf_contra_PQ", po["razao_mineral_sf_sobre_mineral_PQ"], 1.0, 0.02,
        abs(po["razao_mineral_sf_sobre_mineral_PQ"] - 1) <= 0.02, "none" if abs(po["razao_mineral_sf_sobre_mineral_PQ"] - 1) <= 0.02 else "C",
        nota=f"c_eq (platao do saltfines, 0.999 c_e C_a/C_b) / (dCa V_cal/V_b) = {po['razao_mineral_sf_sobre_mineral_PQ']:.4f} (nominal sem C-phi: {W['100']['c_eq_nominal'] / po['mineral_PQ_por_vol_salmoura']:.4f}): a mesma grandeza (volume de mineral dissolvido por volume de salmoura) nos dois codigos",
        criterio="|razao - 1| <= 2 % (mesmo limite de rel_P; criterio meu)", grupo="mapeamento")
    for N in NS:
        pN = po[f"N{N}"]
        ver(f"W_poro_total_sf_sobre_mineral_PQ_N{N}", pN["poro_sobre_mineral_PQ"], 1.0 / GAMMA, None, None, "E", malha=N,
            nota=(f"em t = {T_END}: poro criado no saltfines (int D dx = {pN['poro_criado_sf']:.5f}) / mineral dissolvido no PHREEQC (volume na base V_b, "
                  f"{pN['mineral_PQ']:.6f}) = {pN['poro_sobre_mineral_PQ']:.2f} = 1/gamma {1 / GAMMA:.2f} x (mineral sf / mineral PQ = {pN['mineral_sf_sobre_mineral_PQ']:.4f}). "
                  f"Redundante com W_posicao_frente_sf_contra_PQ_N{N}: mineral sf/PQ e a razao das posicoes da frente ({pN['xf_sf_sobre_xf_PQ']:.4f}), a menos de 1e-13"),
            criterio="registrado (hipotese estrutural, classe E)", grupo="estrutural")
    # decomposicao registrada
    ver("W_rel_P_decomp_agua_de_formacao", dec["rh_formacao"], None, None, None, "C", grupo="mapeamento",
        nota=(f"RH(0.999 c_e(S3))/RH(0.999 Ca_aberto V_cal/V_b) - 1; c_e(S3) = (Ca_aberto - Ca_form) V_cal/V_b = {dec['c_e_S3']:.7f} subtrai Ca_form = {dec['Ca_form']:.6f} mol/kgw "
              f"da agua de formacao (em c: {pct(dec['c_formacao'])}). O influente da coluna C2 nao tem Ca e a frente anda com o Ca absoluto; "
              "com um influente de agua de formacao o c_e por Delta Ca e o coerente (linhas W_form_*)"),
        criterio="registrado (decomposicao do residuo de rel_P)")
    ver("W_rel_P_decomp_fator_c_inlet", dec["rh_sat"], None, None, None, "none", grupo="mapeamento",
        nota=f"RH(0.999 c_abs)/RH(c_abs) - 1 (c_inlet = 0.999 c_g contra saturado); em c: {pct(dec['c_sat'])}", criterio="registrado (decomposicao do residuo de rel_P)")
    ver("W_rel_P_decomp_Ca_aberto_contra_fechado", dec["rh_aberto_fechado"], None, None, None, "C", grupo="mapeamento",
        nota=f"RH(c_abs aberto)/RH(c_PQ) - 1: Ca_aberto V01 = {dec['Ca_aberto']:.7f} contra a coluna fechada {dec['dCa_coluna']:.7f} mol/kgw; em c: {pct(-dec['c_aberto_fechado'] / (1 + dec['c_aberto_fechado']))}",
        criterio="registrado (decomposicao do residuo de rel_P)")
    ver("W_rel_P_decomp_total_RH", dec["rh_total"], None, None, None, "C", grupo="mapeamento",
        nota=f"RH_sf/RH_PQ - 1 = (1 {pct(dec['rh_formacao'])})(1 {pct(dec['rh_sat'])})(1 {pct(dec['rh_aberto_fechado'])}) - 1; RH_sf = {dec['RH_sf']:.5f}, RH_PQ pela formula = {dec['RH_PQ_equiv']:.5f}, medido na coluna = {out['pq']['100']['a0']['RH_PQ']:.5f}",
        criterio="registrado (decomposicao do residuo de rel_P)")
    # ---- controle G1 (auditoria r3): mesmo n e mesmo c_e, poro criado igual ao mineral (gamma = 1)
    G1 = out["sf"]["G1"]
    for N in NS:
        g = G1[str(N)]
        ok = abs(g["rel_RH_corr"]) <= 0.005
        ver(f"W_G1_rel_RH_corr_N{N}", g["rel_RH_corr"], 0.0, 0.005, ok, "none" if ok else "D", malha=N, dt=g["dt"],
            nota=(f"CONTROLE G1 (gamma_diss = 1, phi_max_ratio = {1 + N_W:.4f}, D_max = {g['Dmax']:.5f}; mesmo n = {g['n_saltfines']:.4f} e mesmo c_e): v_f/v = {g['vf_v_inv']:.6f} contra "
                  f"RH_corr = {g['RH_corr']:.6f} (C_a/C_b = {g['Ca_over_Cb']:.6f}); contra a RH nominal {pct(g['rel_RH'])}. Confirma, sem o fator 1/gamma, a formula do C-phi"),
            criterio="|rel_RH_corr| <= 0.5 % (controle)", grupo="codigo")
    cp = out["c_phi"]
    ver("W_rel_P_decomp_C_phi_poro_igual_mineral", cp["100"]["poro_igual_mineral"], None, None, None, "none", malha=100, grupo="mapeamento",
        nota=(f"parte do C-phi (v_f/v contra a RH nominal) que existiria com poro criado igual ao mineral dissolvido: controle G1 medido {', '.join(pct(cp[str(N)]['poro_igual_mineral']) for N in NS)} "
              f"(N = 50/100/200); analitico {pct(cp['100']['poro_igual_mineral_analitico'])}. E o CO2 que enche o poro criado, D_max_eq/phi0 = n (0.21 %); o PHREEQC, de poro rigido, nao tem"),
        criterio="registrado (decomposicao de rel_P)")
    ver("W_rel_P_decomp_C_phi_1_sobre_gamma", cp["100"]["amplificacao_1_sobre_gamma"], None, None, None, "E", malha=100, grupo="estrutural",
        nota=(f"amplificacao do C-phi pelo fator 1/gamma: v_f/v de W / v_f/v de G1 - 1 = {', '.join(pct(cp[str(N)]['amplificacao_1_sobre_gamma']) for N in NS)} (N = 50/100/200); "
              f"analitico {100 * cp['100']['amplificacao_1_sobre_gamma_analitico']:+.4f} %. Com poro criado = 1/gamma x mineral, o CO2 consumido no poro e D_max/phi0 = n/gamma = 5 %. "
              f"O produto (1 {pct(cp['100']['poro_igual_mineral'])})(1 {pct(cp['100']['amplificacao_1_sobre_gamma'])}) - 1 = {pct(cp['100']['produto_C_phi_exato_por_construcao'])} reproduz rel_RH de W, mas isso e exato por construcao (os fatores telescopam); "
              "o conteudo nao trivial esta em G1 contra RH_corr(G1) (3e-5) e em W/G1 medido contra o analitico (3e-5). "
              f"Hipotese de modelo (Wang et al.), fora do alcance do PHREEQC; responde por {pct(cp['100']['amplificacao_1_sobre_gamma'])} dos {pct(cp['100']['rel_P'])} de rel_P (N = 100) e por quase todo o resto de W_cabs"),
        criterio="registrado (hipotese estrutural, classe E)")
    ver("W_rel_P_decomp_identidade", max(abs(cp[str(N)]["rel_P_pelo_produto_exato_por_construcao"] - cp[str(N)]["rel_P"]) for N in NS), None, None,
        None, "none", grupo="mapeamento",
        nota=("REGISTRADA (auditoria r4, ponto 2.1; antes aprovada como 'identidade fechada'): decomposicao multiplicativa exata por construcao, nao e teste. "
              "rel_P = (1 + RH_sf/RH_PQ - 1)(1 + poro igual ao mineral)(1 + amplificacao 1/gamma)(1 + coluna) - 1 telescopa para quaisquer entradas "
              f"(o valor e o residuo de arredondamento, {max(abs(cp[str(N)]['rel_P_pelo_produto_exato_por_construcao'] - cp[str(N)]['rel_P']) for N in NS):.1e}); "
              "o mesmo vale para o produto (1 + poro igual ao mineral)(1 + amplificacao) = 1 + rel_RH de W. As checagens nao triviais da decomposicao sao: "
              "G1 medido contra RH_corr(G1) (W_G1_rel_RH_corr_N*, 3e-5), W/G1 medido contra o analitico (W_rel_P_decomp_C_phi_1_sobre_gamma, 3e-5) e RH_PQ medido contra a formula (W_rel_P_decomp_total_RH). "
              f"rel_P = {', '.join(pct(cp[str(N)]['rel_P']) for N in NS)}"),
        criterio="registrado (contabilidade multiplicativa, exata por construcao; nao entra na contagem de aprovacoes)")
    # ---- diagnostico: influente = agua de formacao (colunas PHREEQC form_a0), registrado (nao e criterio)
    for N in NS:
        f = cp[str(N)]["form"]
        pf = out["pq_form"][str(N)]
        ver(f"W_form_PQ_vf_v_contra_RH_N{N}", pf["vf_v_inv"], pf["RH_PQ"], None, None, "none", malha=N, grupo="mapeamento",
            nota=(f"DIAGNOSTICO (coluna PHREEQC com influente = agua de formacao saturada em CO2(g), Ca_influente = {pf['ca_influente']:.7f}; "
                  f"Ca na ultima celula no shift 0 = {pf['ca0_ultima_celula']:.7f}): dCa = Ca_platao - Ca_influente = {pf['dCa']:.7f} mol/kgw; RH_PQ = {pf['RH_PQ']:.5f}; "
                  f"autoconsistencia {pct(f['autoconsistencia'])} (a taxa por intervalo oscila {pct(pf['taxa_rel_min'])} a {pct(pf['taxa_rel_max'])})"),
            criterio="registrado (diagnostico; o limite de 0.5 % da checagem de procedimento vale para a coluna C2)")
    for N in NS:
        f = cp[str(N)]["form"]
        ver(f"W_form_rel_P_N{N}", f["rel_P_form_W"], 0.0, None, None, "E", malha=N, grupo="mapeamento",
            nota=(f"DIAGNOSTICO (nao e criterio; o criterio rel_P e contra a coluna C2): v_f/v de W contra o PHREEQC com influente de formacao ({f['vf_v_PQ']:.5f}) = {pct(f['rel_P_form_W'])}. "
                  f"= (1 {pct(f['rh_sf_sobre_rh_form'])} c_e(S3) contra dCa da coluna, classe C)(1 {pct(cp[str(N)]['poro_igual_mineral'])} poro igual ao mineral, C-phi previsto por RH_corr)(1 {pct(cp[str(N)]['amplificacao_1_sobre_gamma'])} amplificacao 1/gamma, classe E)"
                  f"(1 {pct(f['coluna_sobre_RH_sinal_positivo'])} coluna abaixo da propria RH, serrilhado do PHREEQC, tratado como D, nao convergente monotonamente com N) - 1. A classe E da linha reflete o peso da parcela 1/gamma, que domina o total (auditoria r4, ponto menor 2). Delta c equivalente da coluna = {f['c_equivalente']:.7f}, {pct(f['c_equiv_sobre_c_sf'])} em relacao a 0.999 c_e(S3). "
                  f"Sem o fator 1/gamma (controle G1): {pct(f['rel_P_form_G1'])}"),
            criterio="registrado (diagnostico)")
    # diagnostico W_cabs
    if "W_cabs" in out["sf"]:
        wc = out["sf"]["W_cabs"]["100"]
        pq0 = out["pq"]["100"]["a0"]
        rp = wc["vf_v_inv"] / pq0["vf_v_inv"] - 1
        xr = wc["xf_final"] / (pq0["dis_final_cel"] * L / 100) - 1
        ver("W_cabs_rel_P_N100_diagnostico", rp, 0.0, None, None, "C", malha=100,
            nota=(f"DIAGNOSTICO (nao e criterio): c_e = dCa_coluna V_cal/V_b/0.999 = {wc['c_e']:.7f} (Ca absoluto de sistema fechado, mesma base V_b de n); "
                  f"v_f/v = {wc['vf_v_inv']:.5f} contra PHREEQC {pq0['vf_v_inv']:.5f}; rel_RH_corr = {pct(wc['rel_RH_corr'])}; x_f(fim) {pct(xr)} contra o PHREEQC. "
                  f"Isola o c_e: o resto de {pct(rp)} e o C-phi ({pct(wc['rel_RH'])}), do qual {pct(wc['RH_corr'] / wc['RH_corr_poro_igual_mineral'] - 1)} e a amplificacao 1/gamma (classe E, analitico; no controle G1 de W, {pct(out['c_phi']['100']['amplificacao_1_sobre_gamma'])}) "
                  f"e {pct(wc['RH_corr_poro_igual_mineral'] / wc['RH'] - 1)} o poro igual ao mineral. O c_e absoluto fechado e o coerente com o influente SEM Ca da coluna C2; nao com um influente de formacao (W_form_*)"),
            criterio="registrado (diagnostico)", grupo="mapeamento")
    return out


# ---------------------------------------------------------------------------
def figuras(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = vc.estilo()
    W = out["sf"]["W"]
    # fig8: posicao da frente
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for i, N in enumerate(NS):
        s = W[str(N)]["serie"]
        ax[0].plot(s["t"], s["xf_inv"], color=col[i], label=f"saltfines W, N = {N}")
    pq = out["pq"]["200"]["a0"]["serie"]
    ax[0].plot(pq["t"], np.array(pq["dis_cel"]) * L / 200, "k--", lw=1.2, label="PHREEQC (alpha = 0), N = 200")
    t = np.linspace(0, T_END, 50)
    s100 = W["100"]
    ax[0].plot(t, s100["RH"] * V * t, ":", color="gray", label=f"nominal RH, v_f/v = {s100['RH']:.4f}")
    ax[0].plot(t, s100["RH_corr"] * V * t, "-.", color="gray", label=f"RH with C-phi coupling, {s100['RH_corr']:.4f}")
    ax[0].axvspan(PV, T_END, color="#eeeeee", zorder=0)
    ax[0].axhline(L, color="k", lw=0.8)
    ax[0].set_xlabel("t (shaded: fit window, 1 PV to the end)")
    ax[0].set_ylabel("front position x_f (inventory)")
    ax[0].set_title("Configuration W: front position (black line: x = L)")
    ax[0].set_ylim(-0.1, 6.6)
    ax[0].legend(loc="lower right", fontsize=8)
    for i, N in enumerate(NS):
        s = W[str(N)]["serie"]
        tt, xx = np.array(s["t"]), np.array(s["xf_inv"])
        m = tt >= 0.6
        ax[1].plot(tt[m], xx[m] / (W[str(N)]["RH_corr"] * V * tt[m]) - 1, color=col[i], label=f"sf vs RH_corr, N = {N}")
    pqN = out["pq"]["100"]["a0"]
    tq, xq = np.array(pqN["serie"]["t"]), np.array(pqN["serie"]["dis_cel"]) * L / 100
    m = tq >= 0.6
    ax[1].plot(tq[m], xq[m] / (pqN["RH_PQ"] * V * tq[m]) - 1, "k--", label="PHREEQC vs RH_PQ, N = 100")
    ax[1].axhline(0.005, color="gray", lw=0.7)
    ax[1].axhline(-0.005, color="gray", lw=0.7)
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("x_f / (RH v t) - 1")
    ax[1].set_title("Deviation from the Rankine-Hugoniot front (grey: +/-0.5 %)")
    ax[1].legend(loc="best")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig8_W_posicao_da_frente.png"))
    plt.close(fig)
    # fig9: perfis
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    w = W["100"]
    p = w["perfil"]
    x = np.array(p["x"])
    ax[0].plot(x, np.array(p["D"]) / w["Dmax"], color=col[0], label="saltfines W: D / D_max")
    xx = (np.arange(100) + 0.5) * L / 100
    ax[0].plot(xx, out["pq"]["100"]["a0"]["perfil_fracao_dissolvida"], "k--", label="PHREEQC: 1 - calcite / n_cal (alpha = 0)")
    ax[0].plot(xx, out["pq"]["100"]["adx"]["perfil_fracao_dissolvida"], ":", color="k", label="PHREEQC (alpha = dx)")
    if "W_cabs" in out["sf"]:
        pc = out["sf"]["W_cabs"]["100"]["perfil"]
        ax[0].plot(pc["x"], np.array(pc["D"]) / out["sf"]["W_cabs"]["100"]["Dmax"], color=col[1], label="saltfines W_cabs (diagnostic)")
    ax[0].set_xlabel("x")
    ax[0].set_ylabel("dissolved fraction of the available carbonate")
    ax[0].set_title(f"Profiles at t = {w['t_perfil']:.2f}, N = 100")
    ax[0].set_ylim(-0.05, 1.45)
    ax[0].legend(loc="upper left")
    po = out["poro"]
    labels = ["PHREEQC\nmineral dissolved\ndCa V_cal/V_b", "saltfines\nmineral dissolved\nc_eq (M plateau)", "saltfines\npore created\nc_eq / gamma"]
    vals = [po["mineral_PQ_por_vol_salmoura"], po["c_eq_sf_medido"], po["poro_criado_sf_por_vol_salmoura"]]
    b = ax[1].bar(range(3), vals, color=[col[7], col[0], col[1]])
    for r, v_ in zip(b, vals):
        ax[1].text(r.get_x() + r.get_width() / 2, v_, f"{v_:.5f}", ha="center", va="bottom", fontsize=8)
    ax[1].set_xticks(range(3))
    ax[1].set_xticklabels(labels, fontsize=8)
    ax[1].set_ylabel("volume per brine volume")
    ax[1].set_title(f"Pore created is 1/gamma = {po['um_sobre_gamma']:.1f} x the mineral dissolved (structural, class E)")
    ax[1].set_ylim(0, max(vals) * 1.15)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig9_W_perfis_e_poro_criado.png"))
    plt.close(fig)
    # fig10: velocidades
    fig, ax = plt.subplots(figsize=(11, 4.4))
    nomes, vals, cores = [], [], []
    dec = out["decomposicao"]
    for N in NS:
        nomes.append(f"sf W\nN = {N}")
        vals.append(W[str(N)]["vf_v_inv"])
        cores.append(col[0])
    nomes += ["RH nominal\n(W)", "RH_corr\n(W)"]
    vals += [W["100"]["RH"], W["100"]["RH_corr"]]
    cores += [col[5], col[5]]
    if "W_cabs" in out["sf"]:
        nomes.append("sf W_cabs\n(diagnostic)")
        vals.append(out["sf"]["W_cabs"]["100"]["vf_v_inv"])
        cores.append(col[1])
    nomes.append("sf G1\n(control)\nN = 100")
    vals.append(out["sf"]["G1"]["100"]["vf_v_inv"])
    cores.append(col[2])
    for N in NS:
        nomes.append(f"PHREEQC\nN = {N}")
        vals.append(out["pq"][str(N)]["a0"]["vf_v_inv"])
        cores.append(col[7])
    nomes.append("PHREEQC form.\ninfl. (N = 100)")
    vals.append(out["pq_form"]["100"]["vf_v_inv"])
    cores.append(col[3])
    # pontos (e nao barras) com eixo y truncado: as diferencas de 1.7 % e 9.6 % entre as velocidades sao o assunto (auditoria r4, ponto menor 4)
    ax.scatter(range(len(vals)), vals, c=cores, s=70, zorder=3)
    for i_, v_ in enumerate(vals):
        ax.text(i_, v_ + 0.0012, f"{v_:.4f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels(nomes, fontsize=8)
    ax.set_ylabel("front speed v_f / v (axis does not start at 0)")
    ax.set_title("Front speed: saltfines (author's reading) against PHREEQC with matched inventory")
    ax.set_ylim(min(vals) - 0.012, max(vals) + 0.012)
    ax.grid(axis="y", lw=0.4, color="#dddddd", zorder=0)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig10_W_velocidade_da_frente.png"))
    plt.close(fig)
    # fig11: decomposicao de rel_P (N = 100): influente C2 sem Ca e influente de formacao
    cp = out["c_phi"]["100"]
    dec = out["decomposicao"]
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2), sharey=True, gridspec_kw={"width_ratios": [7, 5]})
    fatores = [("formation Ca\nsubtracted\nin c_e (C)", dec["rh_formacao"], col[1]), ("c_inlet =\n0.999 c_g", dec["rh_sat"], col[5]),
               ("open vs\nclosed Ca (C)", dec["rh_aberto_fechado"], col[1]), ("C-phi, pore =\nmineral", cp["poro_igual_mineral"], col[5]),
               ("C-phi, factor\n1/gamma (E)", cp["amplificacao_1_sobre_gamma"], col[3]), ("PHREEQC\ncolumn", cp["coluna_sobre_RH_sinal_positivo"], col[7])]
    fatores_f = [("c_e(S3) vs dCa\nof the column", cp["form"]["rh_sf_sobre_rh_form"], col[1]), ("C-phi, pore =\nmineral", cp["poro_igual_mineral"], col[5]),
                 ("C-phi, factor\n1/gamma (E)", cp["amplificacao_1_sobre_gamma"], col[3]), ("PHREEQC\ncolumn", cp["form"]["coluna_sobre_RH_sinal_positivo"], col[7])]
    for a, fat, tot, tit in ((ax[0], fatores, cp["rel_P"], "C2 influent (no Ca): rel_P"), (ax[1], fatores_f, cp["form"]["rel_P_form_W"], "Formation-water influent: rel_P")):
        vv = [100 * f_[1] for f_ in fat] + [100 * tot]
        a.bar(range(len(vv)), vv, color=[f_[2] for f_ in fat] + ["#555555"])
        for i_, v_ in enumerate(vv):
            a.text(i_, v_, f"{v_:+.2f} %", ha="center", va="top" if v_ < 0 else "bottom", fontsize=8)
        a.set_xticks(range(len(vv)))
        a.set_xticklabels([f_[0] for f_ in fat] + ["product of the factors\n(= rel_P by\nconstruction)"], fontsize=7.5)
        a.axhline(0, color="k", lw=0.8)
        a.axhline(2, color="gray", lw=0.6, ls="--")
        a.axhline(-2, color="gray", lw=0.6, ls="--")
        a.set_title(f"{tit} = {100 * tot:+.2f} % (N = 100)", fontsize=10)
    ax[0].set_ylabel("factor - 1 (%)  (dashed: +/-2 % limit)")
    ax[0].set_ylim(-11, 2.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig11_W_decomposicao_rel_P.png"))
    plt.close(fig)


def main():
    out = metricas()
    compara(out)
    vc.grava(TESTE, "metricas_W", out, csv=False)
    figuras(out)
    print("compara_W: ok")


if __name__ == "__main__":
    main()
