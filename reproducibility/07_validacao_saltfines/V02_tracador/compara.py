# -*- coding: utf-8 -*-
"""V02 - metricas, criterios, veredito e figuras.

Uso (depois de roda_phreeqc.py e roda_saltfines.py --tudo):
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V02_tracador
    python3 compara.py

Le resultados/phreeqc_*.csv e resultados/sf_*.json/csv; recalcula o DG0 de referencia da bateria
(C1_fem_referencia.simula_dg0) com os mesmos N e Cr; grava
  resultados/tabela_a.csv, tabela_b.csv, tabela_d.csv, tabela_ordem_L1.csv, tabela_alpha_Cr.csv
  resultados/metricas.json e resultados/veredito.json (via vcomum.veredito)
  figuras/*.png (fundo branco, rotulos em ingles, 200 dpi)
Nenhuma simulacao e feita aqui (o PHREEQC e o saltfines ja rodaram).
"""
import csv
import glob
import json
import math
import os

import numpy as np

import v02_util as U
from v02_util import vc

TOL_VAR_SAL = 1e-6          # |var_ratio - 1|, portador da salmoura
TOL_VAR_GAS = 1e-3          # idem, portador do gas (e salmoura no estado bifasico)
TOL_EREF = 1e-10
TOL_EREF_B = 1e-3           # (b): ver LEIAME (1e-10 e impossivel com o traçador P ocupando poro)
TOL_TMEAN = 1e-3
TOL_BIAS = 0.01
FATOR_RMS = 1.1
TOL_DERIVA = 1e-4
TOL_BAL = 1e-12
TOL_TRUNC = 1e-9
JANELA = 1e-9               # janela sem truncamento da cauda: |var_ref/teoria - 1| <= JANELA
TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")
GRUPO = "escada"


# ----------------------------------------------------------------------------- leitura
def le_csv(caminho):
    with open(caminho) as fh:
        r = list(csv.DictReader(fh))
    return {k: np.array([float(x) if x != "" else np.nan for x in (row[k] for row in r)]) for k in r[0]}


def pq(nome):
    return le_csv(os.path.join(U.RES, f"phreeqc_{nome}.csv"))


def pq_series(d, k, n):
    """Efluente (celula N) da simulacao k (0 = alpha 0; 1..3 = Cr 0,5; 1; 2): PV = (shift + 0,5)/N."""
    alphas = np.unique(d["alpha"])
    a = alphas[k]
    s = (np.isclose(d["alpha"], a)) & (d["cell"] == n)
    o = np.argsort(d["shift"][s])
    pv = (d["shift"][s][o] + 0.5) / n
    return np.r_[0.0, pv], np.r_[0.0, d["c"][s][o]]


def pq_perfil(d, k, n, shift):
    alphas = np.unique(d["alpha"])
    s = (np.isclose(d["alpha"], alphas[k])) & (d["shift"] == shift)
    o = np.argsort(d["cell"][s])
    return d["c"][s][o]


def sf_json(tid):
    p = os.path.join(U.RES, f"sf_{tid}.json")
    return json.load(open(p))["dados"] if os.path.exists(p) else None


def sf_efl(tid):
    return le_csv(os.path.join(U.RES, f"sf_efl_{tid}.csv"))


def rms(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


def le_extra(nome):
    """Resultados da revisao 1 (diagnostico_newton.json, confere_estado_bifasico.json), ou None."""
    p_ = os.path.join(U.RES, nome + ".json")
    return json.load(open(p_))["dados"] if os.path.exists(p_) else None


def var_deg(c, dx):
    return U.momentos_degrau(c, dx)[1]


def janela(snaps, ref_func, teoria_func, dx):
    """snaps: lista de (chave, t). Escolhe o ultimo com |var_ref/teoria - 1| <= JANELA (a teoria e
    teoria_func(chave, t)). Devolve (chave, razao_ref, ok)."""
    cand = []
    for chave, t in snaps:
        r = var_deg(ref_func(chave), dx) / teoria_func(chave, t)
        cand.append((t, chave, r))
    cand.sort()
    bons = [c for c in cand if abs(c[2] - 1.0) <= JANELA]
    if bons:
        return bons[-1][1], bons[-1][2], True
    return cand[0][1], cand[0][2], False


# ----------------------------------------------------------------------------- (a)
def ref_seq(N, cr, n_tot, subp):
    """Perfis do DG0 de referencia por passo nominal (n = 0..n_tot) e a soma acumulada de Cr_s (1 + Cr_s)
    sobre os sub-passos. Sem cortes e igual a U.ref_dg0 e a n Cr (1 + Cr)."""
    if not subp:
        cum = np.arange(n_tot + 1) * cr * (1 + cr)
        return U.ref_dg0(N, cr, n_tot), cum
    dg = U.dg0()
    dtn = None
    c = np.zeros(N)
    out, cum, acc = [c.copy()], [0.0], 0.0
    # dt nominal: a soma dos sub-passos de qualquer passo nominal
    dtn = sum(next(iter(subp.values())))
    for n in range(1, n_tot + 1):
        for got in subp.get(str(n), [dtn]):
            crs = cr * got / dtn
            c = dg.passo_dg0(c, 1.0, crs, 0.0)
            acc += crs * (1 + crs)
        out.append(c.copy())
        cum.append(acc)
    return np.array(out), np.array(cum)


def analisa_a(tid, tr, N, cr, d, pqs):
    dx = U.L / N
    dt = d["dt"]
    n_tot = d["n_steps"]
    v = U.U / U.PHI0
    al = U.alpha_num(dx, cr)
    out = {"id": tid, "tr": tr, "N": N, "Cr": cr, "n_cuts": d["n_cuts"], "E_ref": d["E_ref"], "E_ref_bulk": d.get("E_ref_bulk"), "E_ref_cauda": d.get("E_ref_cauda"),
           "salt_err_in": d["balancos"]["salt_err_in"], "fines_err_in": d["balancos"]["fines_err_in"],
           "E_efl_probe_vs_celula": d["E_efl_probe_vs_celula"], "Cr_obs": d["Cr_obs"]}
    subp = d.get("subpassos") or {}
    ref, cum = ref_seq(N, cr, n_tot, subp)
    out["n_substeps"] = d.get("n_substeps", n_tot)
    # --- variancia (janela sem truncamento da cauda); teoria = dx^2 sum Cr_s (1 + Cr_s) = 2 alpha_num v t sem cortes
    perf = d["perfis"]
    snaps = [(k, v_["t"]) for k, v_ in perf.items() if v_["f_PV"] < 1.0]
    chave, r_ref, ok = janela(snaps, lambda k: ref[int(k)], lambda k, t: dx ** 2 * cum[int(k)], dx)
    t_j = perf[chave]["t"]
    var_sf = var_deg(np.array(perf[chave]["c"]), dx)
    r_sf = var_sf / (dx ** 2 * cum[int(chave)])
    out.update({"var_f_PV": perf[chave]["f_PV"], "var_ratio": r_sf, "var_dev": abs(r_sf - 1), "var_ref_dev": abs(r_ref - 1),
                "var_janela_ok": ok, "var_sf_sobre_ref": var_sf / var_deg(ref[int(chave)], dx),
                "var_teoria_2avt": 2 * al * v * t_j, "var_teoria_cum": dx ** 2 * cum[int(chave)]})
    out["var_ratio_todos"] = {k: var_deg(np.array(p_["c"]), dx) / (dx ** 2 * cum[int(k)]) for k, p_ in perf.items()}
    # --- efluente: momentos
    e = sf_efl(tid)
    tT = U.T_PV
    t_conv = np.r_[0.0, e["t_eff"]] / tT
    t_sem = np.r_[0.0, e["t_n"]] / tT
    c = np.r_[0.0, e["c"]]
    m_conv = float(TRAPZ(1 - c, t_conv))
    m_sem = float(TRAPZ(1 - c, t_sem))
    out.update({"t_mean_conv": m_conv, "t_mean_sem": m_sem, "dt_meio_PV": dt / 2 / tT,
                "bias_razao": (m_sem - m_conv) / (dt / 2 / tT), "c_final": float(c[-1])})
    # --- RMS contra PHREEQC(alpha_num): perfil a 0,4 PV e efluente
    k = 1 + list(U.CRS).index(cr) if cr in U.CRS else None
    if k is not None and pqs is not None:
        n04 = int(round(0.4 * N / cr))
        c_sf = np.array(perf[str(n04)]["c"])
        p_alpha = pq_perfil(pqs["perf"], k, N, int(round(0.4 * N)))
        p_zero = pq_perfil(pqs["perf"], 0, N, int(round(0.4 * N)))
        out["rms_perfil_sf"] = rms(c_sf, p_alpha)
        out["rms_perfil_ref"] = rms(ref[n04], p_alpha)
        out["rms_perfil_alpha0_sf"] = rms(c_sf, p_zero)
        # efluente: grade fina em PV
        pv_fino = np.linspace(0, 2, 2001)
        pq_pv, pq_c = pq_series(pqs["efl"], k, N)
        sf_c_fino = np.interp(pv_fino, t_conv, c)
        ref_c = np.r_[0.0, ref[1:, -1]]
        ref_fino = np.interp(pv_fino, t_conv, ref_c)
        pq_fino = np.interp(pv_fino, pq_pv, pq_c)
        out["rms_efl_sf"] = rms(sf_c_fino, pq_fino)
        out["rms_efl_ref"] = rms(ref_fino, pq_fino)
        # L1_0 a 1 PV e a 0,4 PV
        for f, nome in ((1.0, "L1_0_1PV"), (0.4, "L1_0_0p4PV")):
            nf = int(round(f * N / cr))
            if str(nf) in perf:
                p0 = pq_perfil(pqs["perf"], 0, N, int(round(f * N)))
                out[nome] = float(np.sum(np.abs(np.array(perf[str(nf)]["c"]) - p0)) * dx)
    return out


# ----------------------------------------------------------------------------- (b)
def analisa_b(tid, d, pqperf):
    Sg, N, cr, pin = d["Sg"], d["N"], d["Cr_g"], d["pin"]
    dx = U.L / N
    dt = d["dt"]
    est = d["estado"]
    vg, vl = est["v_g"], est["v_l"]
    cr_l = d["Cr_l_nominal"]
    alg, all_ = U.alpha_num(dx, cr), U.alpha_num(dx, cr_l)
    n_tot = d["n_steps"]
    refP = U.ref_dg0(N, cr, n_tot)
    refY = U.ref_dg0(N, cr_l, n_tot)
    perf = d["perfis"]
    out = {"id": tid, "Sg": Sg, "N": N, "Cr_g": cr, "Cr_l": cr_l, "pin": pin, "n_cuts": d["n_cuts"], "n_steps": n_tot,
           "E_ref_P": d["E_ref_P"], "E_ref_Y": d["E_ref_Y"], "drift_C": d["drift_C"], "drift_Sl": d["drift_Sl"],
           "drift_Sg": d["drift_Sg"], "salt_err_in": d["balancos"]["salt_err_in"], "fines_err_in": d["balancos"]["fines_err_in"],
           "v_g": vg, "v_l": vl}
    # P: perfis em f*L/v_g (tag 'g' ou 'e'); c = P psi_g(local)/G_P
    cP, tP = {}, []
    if pin > 0:
        for k, p_ in perf.items():
            if any(tag[0] in ("g", "e") for tag in p_["tags"]):
                cP[k] = np.array(p_["P"]) * np.array(p_["psi_g"]) / pin
                tP.append((k, p_["t"]))
        chave, r_ref, ok = janela(tP, lambda k: refP[int(k)], lambda k, t: 2 * alg * vg * t, dx)
        t_j = perf[chave]["t"]
        r = var_deg(cP[chave], dx) / (2 * alg * vg * t_j)
        out.update({"varP_ratio": r, "varP_dev": abs(r - 1), "varP_f": vg * t_j / U.L,
                    "varP_ref_dev": abs(r_ref - 1), "varP_janela_ok": ok})
    else:
        r = float("nan")
    # Y: todos os perfis
    cY = {k: 1.0 - np.array(p_["Y"]) / U.OMEGA0 for k, p_ in perf.items()}
    tY = [(k, p_["t"]) for k, p_ in perf.items()]
    chave, r_ref, ok = janela(tY, lambda k: refY[int(k)], lambda k, t: 2 * all_ * vl * t, dx)
    t_j = perf[chave]["t"]
    ry = var_deg(cY[chave], dx) / (2 * all_ * vl * t_j)
    ult = max(perf, key=lambda k: int(k))                     # ultimo perfil gravado (horizonte da salmoura)
    vy_ult = var_deg(cY[ult], dx)
    out.update({"varY_sf_sobre_ref_ultimo": vy_ult / var_deg(refY[int(ult)], dx), "varY_x_frente_ultimo": float(vl * perf[ult]["t"])})
    out.update({"varY_ratio": ry, "varY_dev": abs(ry - 1), "varY_ref_dev": abs(r_ref - 1), "varY_janela_ok": ok,
                "varY_x_frente": float(vl * t_j), "alpha_eff_l_sobre_dx2": ry * all_ / (dx / 2),
                "alpha_eff_g_sobre_dx2": r * alg / (dx / 2) if pin > 0 else None})
    # RMS do perfil de P em f = 0,4 contra o PHREEQC(alpha_num,g)
    n04 = int(round(0.4 * N / cr))
    if pin > 0 and str(n04) in cP and pqperf is not None and cr in U.CRS:
        k = 1 + list(U.CRS).index(cr)
        pqp = pq_perfil(pqperf, k, N, int(round(0.4 * N)))
        out["rmsP_sf"] = rms(cP[str(n04)], pqp)
        out["rmsP_ref"] = rms(refP[n04], pqp)
    return out


# ----------------------------------------------------------------------------- principal
def main():
    os.makedirs(U.FIG, exist_ok=True)
    vc.limpa_veredito(U.TESTE)
    def V(metrica, valor, ref, tol, passou, classe, **k):
        """Veredito; a classe so vale para criterio reprovado (aprovado ou so registrado: 'none')."""
        passou = None if passou is None else bool(passou)
        return vc.veredito(U.TESTE, metrica, valor, ref, tol, passou, classe if passou is False else "none", grupo=GRUPO, **k)
    M = {}                                                              # metricas.json

    # ---------------- ancoras do lado PHREEQC
    bat = json.load(open(os.path.join(U.RES, "bateria_local_vs_armazenada.json")))["dados"]
    M["bateria"] = bat
    V("PQ_bateria_local_vs_armazenada", bat["max_abs_dif_C_C0"], 0.0, 1e-5, bat["max_abs_dif_C_C0"] <= 1e-5, "none",
      nota="C1_tracador_degrau.pqi rerodado (CLI 3.8.6) contra o CSV armazenado da bateria (PHREEQCi 3.9); max |dC/C0| em todas as linhas",
      criterio="<= 1e-5")
    # PHREEQC gerado (N=50, escala em PV) contra o CSV armazenado da bateria
    with open(U.C1_CSV) as fh:
        B = np.array([[float(r_[k]) for k in ("alpha_m", "shift", "cell", "C_C0")] for r_ in csv.DictReader(fh)])
    G = pq("c1_salmoura_N50_efl")
    dmax = 0.0
    for k, a_b in enumerate(np.unique(B[:, 0])):
        sb = B[(np.isclose(B[:, 0], a_b)) & (B[:, 2] == 50)]
        sb = sb[np.argsort(sb[:, 1])]
        pv_g, c_g = pq_series(G, k, 50)
        n = min(len(sb), len(c_g) - 1)
        dmax = max(dmax, float(np.max(np.abs(sb[:n, 3] - c_g[1:n + 1]))))
    M["gerado_N50_vs_bateria"] = dmax
    V("PQ_gerado_N50_vs_bateria", dmax, 0.0, 1e-5, dmax <= 1e-5, "none",
      nota="saida do pqi gerado (N=50, 50 C/150 atm, unidades do modelo) contra o CSV armazenado da bateria (60 C/148 atm, 1 m): o traçador independe do cenario e da escala",
      criterio="<= 1e-5")
    # PHREEQC independe de v (mesmo N e mesmos alpha): salmoura N100 contra gas N100
    d1, d2, d3 = pq("c1_salmoura_N100_efl"), pq("c1_gas_Sg020_N100_efl"), pq("c1_gas_Sg035_N100_efl")
    dv = max(float(np.max(np.abs(d1["c"] - d2["c"]))), float(np.max(np.abs(d1["c"] - d3["c"]))))
    M["phreeqc_invariancia_v"] = dv
    V("PQ_invariancia_em_v", dv, 0.0, 1e-9, dv <= 1e-9, "none",
      nota="efluente do PHREEQC em PV com dispersividade/L igual: salmoura (v=3,33) x gas (v=14,3 e 9,5)", criterio="<= 1e-9")

    # ---------------- (a)
    A = []
    for tr in ("Y", "C"):
        for N in U.NS_A:
            pqs = {"efl": pq(f"c1_salmoura_N{N}_efl"), "perf": pq(f"c1_salmoura_N{N}_perf")}
            for cr in U.CRS:
                tid = f"a_{tr}_N{N}_Cr{cr:g}"
                d = sf_json(tid)
                if d is None:
                    print("FALTA", tid)
                    continue
                A.append(analisa_a(tid, tr, N, cr, d, pqs))
    varrido = []
    for cr in (0.25, 0.5, 1.0, 2.0, 4.0):
        tid = f"a_Y_N200_Cr{cr:g}"
        d = sf_json(tid)
        if d is None:
            print("FALTA", tid)
            continue
        varrido.append(analisa_a(tid, "Y", 200, cr, d, None))
    grava_tab("tabela_a", A)
    M["a"] = A
    for tr in ("Y", "C"):
        R = [r for r in A if r["tr"] == tr]
        if not R:
            continue
        w = lambda key: max(R, key=lambda r: r[key])                      # noqa: E731
        pior = w("E_ref")
        V(f"E_ref_a_{tr}", pior["E_ref"], 0.0, TOL_EREF, pior["E_ref"] <= TOL_EREF, "M" if pior["E_ref"] > TOL_EREF else "none",
          malha=pior["N"], dt=pior["Cr"], nota=f"pior caso N={pior['N']}, Cr={pior['Cr']:g}; max sobre celulas e passos de |c_sf - c_DG0ref|; {len(R)} rodadas"
          + ("; mecanismo: jacobiano degenerado em C = 0 (clip), o Newton ativa uma celula virgem por iteracao e para em rtol = 1e-9 com a celula seguinte ainda nao ativada (LEIAME, secao 6.5)" if tr == "C" and pior["E_ref"] > TOL_EREF else ""),
          criterio=f"<= {TOL_EREF:g}")
        pior = w("E_ref_bulk")
        V(f"E_ref_bulk_a_{tr}", pior["E_ref_bulk"], 0.0, TOL_EREF, pior["E_ref_bulk"] <= TOL_EREF, "M" if pior["E_ref_bulk"] > TOL_EREF else "none",
          malha=pior["N"], dt=pior["Cr"],
          nota=f"diagnostico: mesmo E_ref restrito as celulas com c_DG0ref > 1e-3 (todos os passos); pior N={pior['N']}, Cr={pior['Cr']:g}. Cauda (c_ref <= 1e-3): {max(r['E_ref_cauda'] for r in R):.2e}",
          criterio=f"<= {TOL_EREF:g}")
        pior = max(R, key=lambda r: abs(r["var_sf_sobre_ref"] - 1))
        V(f"var_sf_sobre_ref_a_{tr}", pior["var_sf_sobre_ref"], 1.0, TOL_VAR_SAL, abs(pior["var_sf_sobre_ref"] - 1) <= TOL_VAR_SAL, "M",
          malha=pior["N"], dt=pior["Cr"], nota=f"segundo momento do perfil do saltfines / o do DG0 de referencia no mesmo dominio e instante (elimina o efeito da cauda cortada em x = L); pior |razao-1| = {abs(pior['var_sf_sobre_ref'] - 1):.2e}",
          criterio=f"|razao - 1| <= {TOL_VAR_SAL:g}")
        pior = w("var_dev")
        V(f"var_ratio_a_{tr}", pior["var_ratio"], 1.0, TOL_VAR_SAL, pior["var_dev"] <= TOL_VAR_SAL,
          "M" if pior["var_dev"] > TOL_VAR_SAL else "none", malha=pior["N"], dt=pior["Cr"],
          nota=f"pior |razao-1| = {pior['var_dev']:.2e} (N={pior['N']}, Cr={pior['Cr']:g}, perfil a {pior['var_f_PV']:g} PV); o DG0 de referencia no mesmo instante da {pior['var_ref_dev']:.1e}",
          criterio=f"|razao - 1| <= {TOL_VAR_SAL:g}")
        pior = max(R, key=lambda r: abs(r["t_mean_conv"] - 1))
        V(f"t_mean_conv_a_{tr}", pior["t_mean_conv"], 1.0, TOL_TMEAN, abs(pior["t_mean_conv"] - 1) <= TOL_TMEAN, "M",
          malha=pior["N"], dt=pior["Cr"], nota=f"pior |t_mean - 1| = {abs(pior['t_mean_conv'] - 1):.2e} PV com a convencao t_n - dt/2",
          criterio=f"|t_mean - 1| <= {TOL_TMEAN:g} PV")
        pior = max(R, key=lambda r: abs(r["t_mean_sem"] - 1))
        V(f"t_mean_sem_a_{tr}", pior["t_mean_sem"], 1.0, None, None, "none", malha=pior["N"], dt=pior["Cr"],
          nota=f"sem a convencao (c_n em t_n): maior desvio {pior['t_mean_sem'] - 1:+.2e} PV (= dt/2 em PV = {pior['dt_meio_PV']:.2e})",
          criterio="registrado")
        pior = max(R, key=lambda r: abs(r["bias_razao"] - 1))
        V(f"vies_sem_convencao_a_{tr}", pior["bias_razao"], 1.0, TOL_BIAS, abs(pior["bias_razao"] - 1) <= TOL_BIAS, "M",
          malha=pior["N"], dt=pior["Cr"], nota="(t_mean_sem - t_mean_conv)/(dt/2) em PV; deve ser 1 a 1 %",
          criterio=f"|razao - 1| <= {TOL_BIAS:g}")
        pior = max(R, key=lambda r: max(abs(r["salt_err_in"]), abs(r["fines_err_in"])))
        bm = max(abs(pior["salt_err_in"]), abs(pior["fines_err_in"]))
        V(f"balancos_a_{tr}", bm, 0.0, TOL_BAL, bm <= TOL_BAL, "M", malha=pior["N"], dt=pior["Cr"],
          nota="max de |salt_err_in| e |fines_err_in| (balances_with_inflow) sobre as 12 rodadas"
          + ("; mecanismo (Y): passos aceitos com 0 iteracoes do Newton porque ||F(Z_old)|| < snes_atol = 1e-11, limite absoluto que nao escala com dx (diagnostico_newton.json, LEIAME 6.5); o influxo e acumulado sem o estado avancar" if tr == "Y" else "; mesma assinatura (o traçador Y simultaneo carrega o balanco de sal)"),
          criterio=f"<= {TOL_BAL:g}")
        nc = sum(r["n_cuts"] for r in R)
        ids_cut = [r["id"] for r in R if r["n_cuts"]]
        V(f"n_cuts_a_{tr}", nc, 0, 0, nc == 0, "M",
          nota="cortes de passo do Newton (dt fixo exige 0)" + (f"; ocorrem em {', '.join(ids_cut)}: so no 1o passo; com Cr = 2 o Newton precisaria de ~51 iteracoes (ln 1e-9 / ln(Cr/(1+Cr))) e snes_max_it = 40; o passo nominal foi completado com 2 sub-passos e o DG0 de referencia usa a mesma sequencia (LEIAME 6.5)" if ids_cut else ""),
          criterio="= 0")
        # RMS (Cr em CRS)
        pr_ = [r for r in R if "rms_perfil_sf" in r]
        razoes = [r["rms_perfil_sf"] / r["rms_perfil_ref"] for r in pr_]
        i = int(np.argmax(razoes))
        V(f"RMS_perfil_razao_a_{tr}", razoes[i], 1.0, FATOR_RMS, max(razoes) <= FATOR_RMS, "M",
          malha=pr_[i]["N"], dt=pr_[i]["Cr"],
          nota="RMS(c_sf - PHREEQC(alpha_num)) / RMS(c_DG0ref - PHREEQC(alpha_num)), perfil a 0,4 PV; maior razao em 12 rodadas",
          criterio=f"<= {FATOR_RMS}")
        razoes = [r["rms_efl_sf"] / r["rms_efl_ref"] for r in pr_]
        i = int(np.argmax(razoes))
        V(f"RMS_efluente_razao_a_{tr}", razoes[i], 1.0, FATOR_RMS, max(razoes) <= FATOR_RMS, "M",
          malha=pr_[i]["N"], dt=pr_[i]["Cr"], nota="idem para o efluente em [0, 2] PV (2001 pontos, interpolacao linear)",
          criterio=f"<= {FATOR_RMS}")
        # valores da bateria, N = 50
        for cr, ref_b in U.SIGMA_REF["perfil_0p4PV"].items():
            r = [x for x in pr_ if x["N"] == 50 and x["Cr"] == cr][0]
            V(f"RMS_perfil_N50_Cr{cr:g}_a_{tr}", r["rms_perfil_sf"], ref_b, ref_b * FATOR_RMS, r["rms_perfil_sf"] <= ref_b * FATOR_RMS, "M",
              malha=50, dt=cr, nota=f"valor da bateria (DG0 x PHREEQC, perfil a 0,4 PV, N=50): {ref_b}; RMS do DG0 de referencia recalculado aqui = {r['rms_perfil_ref']:.5f}",
              criterio=f"<= 1,1 x {ref_b}")
    # efluente: valores da bateria (C1_metricas.csv, linhas 'degrau,chegada,,PHREEQC,Cr,...': RMS FEM x PHREEQC(alpha_num))
    efl_bat = {}
    with open(U.C1_METRICAS) as fh:
        for lin in fh:
            f_ = lin.rstrip("\n").split(",")
            if len(f_) > 9 and f_[0] == "degrau" and f_[1] == "chegada" and f_[3] == "PHREEQC" and f_[4]:
                efl_bat[float(f_[4])] = float(f_[9])
    M["rms_efluente_bateria"] = efl_bat
    for tr in ("Y", "C"):
        for cr, ref_b in efl_bat.items():
            r = [x for x in A if x["tr"] == tr and x["N"] == 50 and x["Cr"] == cr and "rms_efl_sf" in x]
            if r:
                r = r[0]
                V(f"RMS_efluente_N50_Cr{cr:g}_a_{tr}", r["rms_efl_sf"], ref_b, ref_b * FATOR_RMS, r["rms_efl_sf"] <= ref_b * FATOR_RMS, "M", malha=50, dt=cr,
                  nota=f"valor da bateria para o efluente (C1_metricas.csv, FEM x PHREEQC(alpha_num)): {ref_b:.5g}; DG0 de referencia recalculado aqui = {r['rms_efl_ref']:.5f}",
                  criterio=f"<= 1,1 x {ref_b:.5g}")
    # t_mean e L1: ordem
    L1 = ordem_L1(A)
    M["ordem_L1"] = L1
    for crk, dd in L1.items():
        pass
    p_all = [dd["ordem_media"] for dd in L1.values()]
    pior = max(L1.values(), key=lambda dd: max(abs(x - 0.5) for x in dd["ordens"]))
    dev = max(abs(x - 0.5) for dd in L1.values() for x in dd["ordens"])
    V("ordem_L1_0_1PV", float(np.mean(p_all)), 0.5, 0.1, dev <= 0.1, "D",
      nota="ordens entre N consecutivos (50-100-200-400), Y, Cr fixo: " + "; ".join(f"Cr={k}: {['%.3f' % x for x in dd['ordens']]}" for k, dd in L1.items()),
      criterio="cada ordem em 0,5 +/- 0,1")
    # varredura de Cr
    sw = alpha_Cr(varrido)
    M["alpha_Cr"] = sw
    if sw:
        V("alpha_num_inclinacao", sw["inclinacao_sobre_dx2"], 1.0, 1e-6, abs(sw["inclinacao_sobre_dx2"] - 1) <= 1e-6, "M",
          malha=200, nota=f"ajuste linear de alpha_eff = a + b (1 + Cr), N=200, Cr = {sw['Cr']}; b/(dx/2) e a/(dx/2) = {sw['intercepto_sobre_dx2']:.2e}",
          criterio="|b/(dx/2) - 1| <= 1e-6")
        V("alpha_num_intercepto", sw["intercepto_sobre_dx2"], 0.0, 1e-6, abs(sw["intercepto_sobre_dx2"]) <= 1e-6, "M",
          malha=200, nota="intercepto do mesmo ajuste, em unidades de dx/2", criterio="|a/(dx/2)| <= 1e-6")

    # ---------------- (b)
    Bt = []
    for fam, prefixo in (("principal", "b"), ("literal", "bl"), ("escala", "bs"), ("escala5", "bs5"), ("salmoura", "by"),
                         ("salmoura_longa", "byl")):
        for Sg in U.SG_B:
            for N in U.NS_B:
                for cr in U.CRS:
                    tid = f"{prefixo}_{U.tag_sg(Sg)}_N{N}_Cr{cr:g}"
                    if prefixo in ("bs", "bs5") and not (N == 100 and cr == 1.0):
                        continue
                    d = sf_json(tid)
                    if d is None:
                        continue
                    pqp = pq(f"c1_gas_{U.tag_sg(Sg)}_N{N}_perf")
                    r = analisa_b(tid, d, pqp)
                    r["familia"] = fam
                    Bt.append(r)
    grava_tab("tabela_b", Bt)
    M["b"] = Bt
    Yo = [r for r in Bt if r["familia"] == "salmoura"]
    P = [r for r in Bt if r["familia"] == "principal"]
    Li = [r for r in Bt if r["familia"] == "literal"]
    for nome, R, tolE in (("", P, "principal (G_P = 1e-5)"),):
        if not R:
            continue
        pior = max(R, key=lambda r: r["varP_dev"])
        V("var_ratio_b_P_gas", pior["varP_ratio"], 1.0, TOL_VAR_GAS, pior["varP_dev"] <= TOL_VAR_GAS, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"pior |razao-1| = {pior['varP_dev']:.2e} (S_g={pior['Sg']}, N={pior['N']}, Cr_g={pior['Cr_g']:g}, perfil com a frente em {pior['varP_f']:.3g} L); DG0 ref no mesmo instante: {pior['varP_ref_dev']:.1e}; {len(R)} rodadas",
          criterio=f"|razao - 1| <= {TOL_VAR_GAS:g}")
        R2 = [r for r in R if r["Sg"] < 0.3]
        pior = max(R2, key=lambda r: r["varY_dev"])
        V("var_ratio_b_Y_com_P_Sg0.20", pior["varY_ratio"], 1.0, TOL_VAR_GAS, pior["varY_dev"] <= TOL_VAR_GAS, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"salmoura com P presente (G_P = 1e-5), S_g = 0,20, frente da salmoura em x = {pior['varY_x_frente']:.0f}: pior |razao-1| = {pior['varY_dev']:.2e} (N={pior['N']}, Cr_g={pior['Cr_g']:g}); limitado pela deriva de fundo",
          criterio=f"|razao - 1| <= {TOL_VAR_GAS:g}")
        R3 = [r for r in R if r["Sg"] > 0.3]
        pior = max(R3, key=lambda r: r["varY_dev"])
        V("var_ratio_b_Y_com_P_Sg0.35", pior["varY_ratio"], 1.0, None, None, "none", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"registrado: com a salmoura quase parada (v_l = 0,0087, frente em x = {pior['varY_x_frente']:.2f}) o piso de ruido da deriva de P nas celulas distantes domina o segundo momento (|razao-1| = {pior['varY_dev']:.1e}); ver by_* sem P",
          criterio="registrado")
        pior = max(R, key=lambda r: r["E_ref_P"])
        V("E_ref_b_P", pior["E_ref_P"], 0.0, TOL_EREF_B, pior["E_ref_P"] <= TOL_EREF_B, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"G_P = 1e-5; 1e-10 e inatingivel porque o proprio P desloca S_l, f e psi_g (ver escala em G_P); pior caso S_g={pior['Sg']}, N={pior['N']}, Cr_g={pior['Cr_g']:g}",
          criterio=f"<= {TOL_EREF_B:g} (adaptado)")
        kP = max(R, key=lambda r: r["E_ref_P"] / r["pin"])
        V("E_ref_b_P_sobre_G_P", kP["E_ref_P"] / kP["pin"], None, None, None, "none", malha=kP["N"], dt=kP["Cr_g"],
          nota=f"registrado: E_ref(P)/G_P, constante em G_P (linearidade, abaixo); pior S_g={kP['Sg']}, N={kP['N']}, Cr_g={kP['Cr_g']:g}. A tolerancia de 1e-3 acima e uma adaptacao pragmatica; a informacao esta na proporcionalidade a G_P",
          criterio="registrado")
        pior = max(R, key=lambda r: r["E_ref_Y"])
        V("E_ref_b_Y", pior["E_ref_Y"], 0.0, TOL_EREF_B, pior["E_ref_Y"] <= TOL_EREF_B, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"idem para a salmoura; pior caso S_g={pior['Sg']}, N={pior['N']}, Cr_g={pior['Cr_g']:g}", criterio=f"<= {TOL_EREF_B:g} (adaptado)")
        for k in ("drift_C", "drift_Sl"):
            pior = max(R, key=lambda r: r[k])
            V(f"deriva_b_{k[6:]}", pior[k], 0.0, TOL_DERIVA, pior[k] <= TOL_DERIVA, "none", malha=pior["N"], dt=pior["Cr_g"],
              nota=("max |C - C0|/C0 (todos os passos)" if k == "drift_C" else "max |S_l - S_l0| (amostrado a cada 20 passos e nos instantes de perfil)") + f" (G_P = 1e-5); pior S_g={pior['Sg']}, N={pior['N']}, Cr_g={pior['Cr_g']:g}",
              criterio=f"<= {TOL_DERIVA:g}")
        bm = max(max(abs(r["salt_err_in"]), abs(r["fines_err_in"])) for r in R)
        V("balancos_b", bm, 0.0, TOL_BAL, bm <= TOL_BAL, "M", nota=f"{len(R)} rodadas (G_P = 1e-5)", criterio=f"<= {TOL_BAL:g}")
        nc = sum(r["n_cuts"] for r in R)
        V("n_cuts_b", nc, 0, 0, nc == 0, "M", nota="cortes de passo em (b)", criterio="= 0")
        pr_ = [r for r in R if "rmsP_sf" in r]
        razoes = [r["rmsP_sf"] / r["rmsP_ref"] for r in pr_]
        i = int(np.argmax(razoes))
        V("RMS_perfil_razao_b_P", razoes[i], 1.0, FATOR_RMS, max(razoes) <= FATOR_RMS, "M", malha=pr_[i]["N"], dt=pr_[i]["Cr_g"],
          nota="RMS(P psi_g/G_P - PHREEQC(alpha_num,g)) / RMS(DG0ref - PHREEQC), perfil a 0,4 L/v_g, mesmo Pe", criterio=f"<= {FATOR_RMS}")
    if Yo:
        pior = max(Yo, key=lambda r: r["varY_dev"])
        V("var_ratio_b_Y_sem_P", pior["varY_ratio"], 1.0, TOL_VAR_SAL, pior["varY_dev"] <= TOL_VAR_SAL, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"portador da salmoura no estado bifasico congelado, sem P (sem deriva): pior |razao-1| = {pior['varY_dev']:.2e} (S_g={pior['Sg']}, N={pior['N']}, Cr_g={pior['Cr_g']:g}, frente em x = {pior['varY_x_frente']:.2f}); {len(Yo)} rodadas; DG0 ref no mesmo instante: {pior['varY_ref_dev']:.1e}",
          criterio=f"|razao - 1| <= {TOL_VAR_SAL:g}")
        pior = max(Yo, key=lambda r: r["E_ref_Y"])
        V("E_ref_b_Y_sem_P", pior["E_ref_Y"], 0.0, TOL_EREF, pior["E_ref_Y"] <= TOL_EREF, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"salmoura sem P no estado bifasico; pior S_g={pior['Sg']}, N={pior['N']}, Cr_g={pior['Cr_g']:g}", criterio=f"<= {TOL_EREF:g}")
        for k, nome in (("drift_C", "C"), ("drift_Sl", "Sl")):
            pior = max(Yo, key=lambda r: r[k])
            V(f"deriva_b_{nome}_sem_P", pior[k], 0.0, TOL_DERIVA, pior[k] <= TOL_DERIVA, "none", malha=pior["N"], dt=pior["Cr_g"],
              nota="estado de fundo sem P: C e S_l devem ficar no valor inicial (C em todos os passos; S_l a cada 20 passos e nos instantes de perfil)", criterio=f"<= {TOL_DERIVA:g}")
        bm = max(max(abs(r["salt_err_in"]), abs(r["fines_err_in"])) for r in Yo)
        V("balancos_b_sem_P", bm, 0.0, TOL_BAL, bm <= TOL_BAL, "M", nota=f"{len(Yo)} rodadas", criterio=f"<= {TOL_BAL:g}")
        nc = sum(r["n_cuts"] for r in Yo)
        V("n_cuts_b_sem_P", nc, 0, 0, nc == 0, "M", nota="cortes de passo", criterio="= 0")
    cf = le_extra("confere_estado_bifasico")
    if cf:
        M["confere_estado_bifasico"] = cf
        dmax = max(v["dif_rel"] for ch in cf["conferencia"].values() for v in ch.values() if isinstance(v, dict))
        V("estado_bifasico_conferencia_independente", dmax, 0.0, 1e-9, dmax <= 1e-9, "M",
          nota="f, psi_l, psi_g, F_C, S_l, S_g do estado congelado recalculados com Brooks-Corey em numpy (sem o Model) contra estados_bifasicos.json; max da diferenca relativa (confere_estado_bifasico.py)",
          criterio="<= 1e-9 (diagnostico proprio)")
        for Sg in U.SG_B:
            chave = f"{Sg:.2f}"
            pr = cf["previsao"][chave]
            Lg = [r for r in Bt if r["familia"] == "literal" and r["Sg"] == Sg and r["N"] == 400]
            if not Lg:
                continue
            for k, pk, nome in (("drift_Sl", "deriva_Sl_por_G_P", "Sl"), ("drift_C", "deriva_C_relativa_por_G_P", "C")):
                med = max(r[k] / r["pin"] for r in Lg)
                razao = med / pr[pk]
                if Sg > 0.3:
                    V(f"previsao_1a_ordem_deriva_{nome}_Sg0.35", razao, 1.0, 0.01, abs(razao - 1) <= 0.01, "M",
                      nota=f"deriva medida em G_P = 1e-3, N = 400 ({med:.5f} G_P) / previsao linearizada de frente abrupta ({pr[pk]:.5f} G_P)",
                      criterio="|razao - 1| <= 0,01 (diagnostico proprio)")
                else:
                    V(f"previsao_1a_ordem_deriva_{nome}_Sg0.20", razao, None, None, None, "none",
                      nota=f"registrado: medido em G_P = 1e-3, N = 400 ({med:.4f} G_P) / limite de frente abrupta ({pr[pk]:.4f} G_P); a deriva medida cresce com N (N = 100, 200, 400: ver tabela_b.csv) e fica abaixo do limite da frente abrupta",
                      criterio="registrado")
    Yl = [r for r in Bt if r["familia"] == "salmoura_longa"]
    if Yl:
        # revisao 1 (auditoria r1): salmoura sem P em S_g = 0,20 ate 0,8 L/v_l (horizonte completo da matriz)
        pior = max(Yl, key=lambda r: r["varY_dev"])
        V("var_ratio_b_Y_sem_P_Sg0.20_0p8L", pior["varY_ratio"], 1.0, TOL_VAR_SAL, pior["varY_dev"] <= TOL_VAR_SAL, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"salmoura sem P, S_g = 0,20, horizonte 0,8 L/v_l (frente ate x = 80): pior |razao-1| = {pior['varY_dev']:.2e} (N={pior['N']}, Cr_g={pior['Cr_g']:g}, frente em x = {pior['varY_x_frente']:.1f}); {len(Yl)} rodadas; DG0 ref no mesmo instante: {pior['varY_ref_dev']:.1e}",
          criterio=f"|razao - 1| <= {TOL_VAR_SAL:g}")
        pior = max(Yl, key=lambda r: abs(r["varY_sf_sobre_ref_ultimo"] - 1))
        dv = abs(pior["varY_sf_sobre_ref_ultimo"] - 1)
        V("var_sf_sobre_ref_b_Y_sem_P_Sg0.20_0p8L", pior["varY_sf_sobre_ref_ultimo"], 1.0, TOL_VAR_SAL, dv <= TOL_VAR_SAL, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"segundo momento do saltfines / o do DG0 de referencia no ultimo perfil (frente em x = {pior['varY_x_frente_ultimo']:.1f}, 0,8 L/v_l), mesmo dominio e instante; pior |razao-1| = {dv:.2e}",
          criterio=f"|razao - 1| <= {TOL_VAR_SAL:g}")
        pior = max(Yl, key=lambda r: r["E_ref_Y"])
        V("E_ref_b_Y_sem_P_Sg0.20_0p8L", pior["E_ref_Y"], 0.0, TOL_EREF, pior["E_ref_Y"] <= TOL_EREF, "M", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"max sobre celulas e passos ate 0,8 L/v_l; pior N={pior['N']}, Cr_g={pior['Cr_g']:g}, {pior['n_steps']} passos", criterio=f"<= {TOL_EREF:g}")
        dd = max(max(r["drift_C"], r["drift_Sl"]) for r in Yl)
        V("deriva_b_sem_P_Sg0.20_0p8L", dd, 0.0, TOL_DERIVA, dd <= TOL_DERIVA, "none", nota="max de |C - C0|/C0 e |S_l - S_l0| (S_l amostrado a cada 20 passos), sem P",
          criterio=f"<= {TOL_DERIVA:g}")
        bm = max(max(abs(r["salt_err_in"]), abs(r["fines_err_in"])) for r in Yl)
        pb = max(Yl, key=lambda r: max(abs(r["salt_err_in"]), abs(r["fines_err_in"])))
        V("balancos_b_sem_P_Sg0.20_0p8L", bm, 0.0, TOL_BAL, bm <= TOL_BAL, "M", malha=pb["N"], dt=pb["Cr_g"],
          nota=f"{len(Yl)} rodadas, ate {max(r['n_steps'] for r in Yl)} passos", criterio=f"<= {TOL_BAL:g}")
        nc = sum(r["n_cuts"] for r in Yl)
        V("n_cuts_b_sem_P_Sg0.20_0p8L", nc, 0, 0, nc == 0, "M", nota="cortes de passo", criterio="= 0")
    if Li:
        for k, nome in (("drift_C", "C"), ("drift_Sl", "Sl")):
            pior = max(Li, key=lambda r: r[k])
            V(f"deriva_b_{nome}_G_P_literal_1e-3", pior[k], 0.0, TOL_DERIVA, pior[k] <= TOL_DERIVA, "E", malha=pior["N"], dt=pior["Cr_g"],
              nota="com G_P = 1e-3, valor literal da matriz: a deriva e proporcional a G_P e excede 1e-4; a ocupacao de poro por P (q = 1 - A - P) a prediz em primeira ordem (previsao_1a_ordem_*); o criterio de deriva e o G_P da matriz sao incompativeis (LEIAME, secao 6.2)",
              criterio=f"<= {TOL_DERIVA:g}")
        pior = max(Li, key=lambda r: r["varP_dev"])
        V("var_ratio_b_P_G_P_literal_1e-3", pior["varP_ratio"], 1.0, TOL_VAR_GAS, pior["varP_dev"] <= TOL_VAR_GAS, "E", malha=pior["N"], dt=pior["Cr_g"],
          nota=f"com G_P = 1e-3: pior |razao-1| = {pior['varP_dev']:.2e}", criterio=f"|razao - 1| <= {TOL_VAR_GAS:g}")
        pior = max(Li, key=lambda r: r["E_ref_P"])
        V("E_ref_b_P_G_P_literal_1e-3", pior["E_ref_P"], 0.0, TOL_EREF_B, pior["E_ref_P"] <= TOL_EREF_B, "E", malha=pior["N"], dt=pior["Cr_g"],
          nota="com G_P = 1e-3", criterio=f"<= {TOL_EREF_B:g} (adaptado)")
    esc = escala_pin(Bt)
    M["escala_pin"] = esc
    for k, vv in esc.items():
        V(f"linearidade_em_G_P_{k}", vv["expoente"], 1.0, 0.05, abs(vv["expoente"] - 1) <= 0.05, "none", nota=vv["nota"],
          criterio="|expoente - 1| <= 0,05 (diagnostico proprio, nao da matriz)")

    # ---------------- (d)
    D = []
    for dx in (0.25, 0.125, 0.0625):
        d = sf_json(f"d_dx{dx:g}")
        if d is None:
            print("FALTA d", dx)
            continue
        D.append({"dx": dx, "N_L100": d["L100"]["N"], "N_L10": d["L10"]["N"], "e_trunc": d["e_trunc"],
                  "n_cuts": d["L100"]["n_cuts"] + d["L10"]["n_cuts"], "x_frente_CO2": d["L100"]["x_frente_CO2"],
                  "campo_pior": max((k for k, v in d["e_trunc_rel"].items() if v is not None), key=lambda k: d["e_trunc_rel"][k]),
                  "e_trunc_abs_max": max(d["e_trunc_abs"].values())})
    grava_tab("tabela_d", D)
    M["d"] = D
    if D:
        pior = max(D, key=lambda r: r["e_trunc"])
        V("e_trunc", pior["e_trunc"], 0.0, TOL_TRUNC, pior["e_trunc"] <= TOL_TRUNC, "M", malha=pior["N_L100"],
          nota=f"max sobre 9 campos + S_l + S_g e celulas de [0,10] de |Z_10 - Z_100|/max|Z_100|; pior dx={pior['dx']:g} (campo {pior['campo_pior']}); frente de CO2 em x={pior['x_frente_CO2']:.2f}",
          criterio=f"<= {TOL_TRUNC:g}")
        nc = sum(r["n_cuts"] for r in D)
        V("n_cuts_d", nc, 0, 0, nc == 0, "M", nota="cortes nas 6 rodadas de truncamento", criterio="= 0")

    dn = le_extra("diagnostico_newton")
    if dn:
        M["diagnostico_newton"] = {k: v for k, v in dn.items()}
    json.dump(M, open(os.path.join(U.RES, "metricas.json"), "w"), indent=1, default=float)
    figuras(A, varrido, Bt, D, sw)
    if dn:
        fig_newton(dn)
    print(vc.tabela_veredito_md(U.TESTE))


def fig_newton(dn):
    """fig7: iteracoes do Newton no 1o passo do traçador C (observado x ln(rtol)/ln(Cr/(1+Cr))) e perfil do passo 1."""
    import matplotlib.pyplot as plt
    pal = vc.estilo()
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    cr = np.linspace(0.2, 2.2, 100)
    ax[0].plot(cr, np.log(1e-9) / np.log(cr / (1 + cr)), "k-", lw=1, label="ln(1e-9)/ln(Cr/(1+Cr))")
    obs = [(r["Cr"], r["passos"][0]["iteracoes"][0]) for r in dn["D1"] if r["passos"][0]["cortes_no_passo"] == 0]
    ax[0].plot([o[0] for o in obs], [o[1] for o in obs], "o", color=pal[0], label="observed, no cut")
    cortes = [r["Cr"] for r in dn["D1"] if r["passos"][0]["cortes_no_passo"] > 0]
    sub = [r for r in dn["D1"] if r["Cr"] == 2.0][0]["passos"][0]["iteracoes"]
    ax[0].plot(cortes, [40] * len(cortes), "x", color="r", ms=8, label="step cut (> 40; failed attempt not counted)")
    ax[0].plot(cortes, [sub[0]] * len(cortes), "s", color=pal[1], mfc="none", label="after the cut: dt/2 sub-step (Cr = 1)")
    ax[0].axhline(40, color="r", ls="--", lw=1, label="snes_max_it = 40")
    ax[0].set_xlabel("Courant number Cr of the brine carrier")
    ax[0].set_ylabel("Newton iterations at step 1")
    ax[0].legend(fontsize=7)
    ax[0].set_title("Tracer C entering a C = 0 aquifer (N = 50)")
    r1 = [r for r in dn["D1"] if r["Cr"] == 1.0][0]["passos"][0]
    i = np.arange(len(r1["c_celulas_0_a_31"]))
    ax[1].semilogy(i, np.maximum(r1["c_ref_celulas_0_a_31"], 1e-300), "-", color="0.6", label="DG0 reference")
    ax[1].semilogy(i, np.maximum(r1["c_celulas_0_a_31"], 1e-300), "o", color=pal[0], ms=3.5, label="saltfines after step 1")
    ax[1].set_ylim(1e-11, 1)
    ax[1].set_xlabel("Cell index")
    ax[1].set_ylabel("C/0.10 after step 1 (Cr = 1)")
    ax[1].legend(fontsize=7)
    ax[1].set_title("One virgin cell activated per iteration (29 its)")
    fig.tight_layout()
    fig.savefig(os.path.join(U.FIG, "fig7_newton_C_virgem.png"))
    plt.close(fig)


# ----------------------------------------------------------------------------- auxiliares
def grava_tab(nome, linhas):
    if not linhas:
        return
    cols = []
    for r in linhas:
        for k in r:
            if k not in cols and not isinstance(r[k], (dict, list)):
                cols.append(k)
    with open(os.path.join(U.RES, nome + ".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in linhas:
            w.writerow({k: r.get(k) for k in cols})


def ordem_L1(A):
    out = {}
    for cr in U.CRS:
        vals = []
        for N in U.NS_A:
            r = [x for x in A if x["tr"] == "Y" and x["N"] == N and x["Cr"] == cr and "L1_0_1PV" in x]
            if r:
                vals.append((N, r[0]["L1_0_1PV"], r[0].get("L1_0_0p4PV")))
        if len(vals) >= 2:
            ordens = [math.log(vals[i][1] / vals[i + 1][1]) / math.log(2) for i in range(len(vals) - 1)]
            ordens04 = ([math.log(vals[i][2] / vals[i + 1][2]) / math.log(2) for i in range(len(vals) - 1)]
                        if all(v[2] for v in vals) else None)
            out[f"{cr:g}"] = {"N": [v[0] for v in vals], "L1_1PV": [v[1] for v in vals], "L1_0p4PV": [v[2] for v in vals],
                              "ordens": ordens, "ordem_media": float(np.mean(ordens)), "ordens_0p4PV": ordens04}
    rows = [{"Cr": k, "N": N, "L1_0_1PV": l1, "L1_0_0p4PV": l04}
            for k, dd in out.items() for N, l1, l04 in zip(dd["N"], dd["L1_1PV"], dd["L1_0p4PV"])]
    grava_tab("tabela_ordem_L1", rows)
    return out


def alpha_Cr(varrido):
    if len(varrido) < 3:
        return None
    dx = U.L / 200
    cr = np.array([r["Cr"] for r in varrido])
    ae = np.array([r["var_ratio"] * U.alpha_num(dx, r["Cr"]) for r in varrido])
    X = np.c_[np.ones_like(cr), 1 + cr]
    coef = np.linalg.lstsq(X, ae, rcond=None)[0]
    rows = [{"Cr": float(c), "alpha_eff": float(a), "alpha_nominal": U.alpha_num(dx, c)} for c, a in zip(cr, ae)]
    grava_tab("tabela_alpha_Cr", rows)
    return {"Cr": cr.tolist(), "alpha_eff": ae.tolist(), "intercepto_sobre_dx2": float(coef[0] / (dx / 2)),
            "inclinacao_sobre_dx2": float(coef[1] / (dx / 2))}


def escala_pin(Bt):
    out = {}
    for Sg in U.SG_B:
        pts = {}
        for r in Bt:
            if r["Sg"] == Sg and r["N"] == 100 and r["Cr_g"] == 1.0 and r["n_steps"] == (round(0.8 * 100 / 1.0)) and r["pin"] > 0:
                pts[r["pin"]] = r
        if len(pts) >= 2:
            x = np.log10(sorted(pts))
            for k in ("drift_Sl", "E_ref_P"):
                y = np.log10([pts[p][k] for p in sorted(pts)])
                e = float(np.polyfit(x, y, 1)[0])
                out[f"{k}_{U.tag_sg(Sg)}"] = {"expoente": e, "G_P": sorted(pts), "valores": [pts[p][k] for p in sorted(pts)],
                                              "nota": f"S_g={Sg}, N=100, Cr_g=1, mesmo horizonte; {k} em G_P = {sorted(pts)}"}
    return out


def figuras(A, varrido, Bt, D, sw):
    import matplotlib.pyplot as plt
    pal = vc.estilo()
    # 1: variancia
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for tr, mk in (("Y", "o"), ("C", "s")):
        for j, cr in enumerate(U.CRS):
            R = sorted([r for r in A if r["tr"] == tr and r["Cr"] == cr], key=lambda r: r["N"])
            ax[0].semilogy([r["N"] for r in R], [max(r["var_dev"], 1e-17) for r in R], mk + "-", color=pal[j],
                           label=f"{tr}, Cr={cr:g}", ms=4, mfc="none" if tr == "C" else None)
    ax[0].axhline(TOL_VAR_SAL, color="k", ls="--", lw=1)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("Number of cells N")
    ax[0].set_ylabel("|variance ratio - 1| (brine carrier)")
    ax[0].legend(ncol=2, fontsize=7, loc="upper right", bbox_to_anchor=(1.0, 0.9))
    ax[0].set_title("Brine carrier, L = 100")
    for Sg, mk in zip(U.SG_B, ("o", "s")):
        for j, cr in enumerate(U.CRS):
            R = sorted([r for r in Bt if r["familia"] == "principal" and r["Sg"] == Sg and r["Cr_g"] == cr], key=lambda r: r["N"])
            if R:
                ax[1].semilogy([r["N"] for r in R], [max(r["varP_dev"], 1e-17) for r in R], mk + "-", color=pal[j],
                               label=f"P, S_g={Sg}, Cr_g={cr:g}", ms=4, mfc="none" if Sg > 0.3 else None)
    ax[1].axhline(TOL_VAR_GAS, color="k", ls="--", lw=1)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("Number of cells N")
    ax[1].set_ylabel("|variance ratio - 1| (gas carrier)")
    ax[1].legend(ncol=2, fontsize=6)
    ax[1].set_title("Gas carrier, frozen two-phase state")
    fig.tight_layout()
    fig.savefig(os.path.join(U.FIG, "fig1_razao_variancia.png"))
    plt.close(fig)
    # 2: perfis e efluente N = 50
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.5))
    N = 50
    pqs_perf = pq(f"c1_salmoura_N{N}_perf")
    pqs_efl = pq(f"c1_salmoura_N{N}_efl")
    x = (np.arange(N) + 0.5) * U.L / N
    for j, cr in enumerate(U.CRS):
        d = sf_json(f"a_Y_N{N}_Cr{cr:g}")
        n04 = int(round(0.4 * N / cr))
        c = np.array(d["perfis"][str(n04)]["c"])
        a = ax[0, j]
        a.step(x, pq_perfil(pqs_perf, 0, N, int(0.4 * N)), where="mid", color="0.6", label="PHREEQC, alpha = 0")
        a.plot(x, pq_perfil(pqs_perf, j + 1, N, int(0.4 * N)), "o", color=pal[1], ms=3.5, label="PHREEQC, alpha = alpha_num")
        a.plot(x, c, "-", color=pal[0], label="saltfines (brine tracer Y)")
        a.set_title(f"N = 50, Cr = {cr:g}, 0.4 PV")
        a.set_xlabel("x")
        a.set_ylabel("C/C0 = 1 - Y/omega_0")
        if j == 0:
            a.legend(fontsize=7)
        e = sf_efl(f"a_Y_N{N}_Cr{cr:g}")
        pv, cp = pq_series(pqs_efl, j + 1, N)
        pv0, cp0 = pq_series(pqs_efl, 0, N)
        b = ax[1, j]
        b.step(pv0, cp0, where="post", color="0.6", label="PHREEQC, alpha = 0")
        b.plot(pv, cp, "o", color=pal[1], ms=3.5, label="PHREEQC, alpha = alpha_num")
        b.plot(e["t_eff"] / U.T_PV, e["c"], "-", color=pal[0], label="saltfines, t_n - dt/2")
        b.plot(e["t_n"] / U.T_PV, e["c"], ":", color=pal[2], label="saltfines, t_n (no half step)")
        b.set_xlim(0.5, 1.6)
        b.set_xlabel("PV")
        b.set_ylabel("effluent C/C0")
        if j == 0:
            b.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(U.FIG, "fig2_perfis_efluente_N50.png"))
    plt.close(fig)
    # 3: ordem do L1
    L1 = ordem_L1(A)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for j, (k, dd) in enumerate(L1.items()):
        ax[0].loglog(dd["N"], dd["L1_1PV"], "o-", color=pal[j], label=f"Cr = {k}")
        if dd["L1_0p4PV"][0]:
            ax[1].loglog(dd["N"], dd["L1_0p4PV"], "o-", color=pal[j], label=f"Cr = {k}")
    for a, tt in zip(ax, ("at 1 PV (front at the outlet)", "at 0.4 PV (front inside)")):
        ns = np.array([50, 400])
        y0 = a.lines[0].get_ydata()[0] if a.lines else 1.0
        a.loglog(ns, y0 * (ns / 50.0) ** -0.5, "k--", lw=1, label="slope -1/2")
        a.set_xlabel("Number of cells N")
        a.set_ylabel("L1 distance to exact advection (x)")
        a.set_title(tt)
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(U.FIG, "fig3_ordem_L1.png"))
    plt.close(fig)
    # 4: alpha_num x (1 + Cr)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    if sw:
        dx = U.L / 200
        cr = np.array(sw["Cr"])
        ax[0].plot(1 + cr, np.array(sw["alpha_eff"]) / (dx / 2), "o", color=pal[0], label="saltfines, brine tracer Y (N = 200)")
        ax[0].plot(1 + cr, 1 + cr, "k--", lw=1, label="(1 + Cr)")
        ax[0].set_xlabel("1 + Cr_l")
        ax[0].set_ylabel("alpha_eff / (dx/2)")
        ax[0].legend(fontsize=7)
    for Sg, mk in zip(U.SG_B, ("o", "s")):
        R = [r for r in Bt if r["familia"] == "principal" and r["Sg"] == Sg and r["N"] == 400]
        if R:
            ax[1].plot([1 + r["Cr_g"] for r in R], [r["alpha_eff_g_sobre_dx2"] for r in R], mk, color=pal[0],
                       label=f"gas carrier P, S_g = {Sg}", mfc="none" if Sg > 0.3 else None)
            ax[1].plot([1 + r["Cr_g"] for r in R], [r["alpha_eff_l_sobre_dx2"] for r in R], mk, color=pal[1],
                       label=f"brine carrier Y, S_g = {Sg}", mfc="none" if Sg > 0.3 else None)
    xs = np.array([1.5, 3.0])
    ax[1].plot(xs, xs, "k--", lw=1, label="(1 + Cr_g)")
    ax[1].set_xlabel("1 + Cr_g")
    ax[1].set_ylabel("alpha_eff / (dx/2)")
    ax[1].set_title("Two-phase frozen state, N = 400")
    ax[1].legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(U.FIG, "fig4_alpha_num_Cr.png"))
    plt.close(fig)
    # 5: deriva e E_ref em funcao de G_P
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for j, Sg in enumerate(U.SG_B):
        pts = sorted([r for r in Bt if r["Sg"] == Sg and r["N"] == 100 and r["Cr_g"] == 1.0 and r["n_steps"] == 80 and r["pin"] > 0], key=lambda r: r["pin"])
        if pts:
            ax[0].loglog([r["pin"] for r in pts], [r["drift_Sl"] for r in pts], "o-", color=pal[j], label=f"max |S_l - S_l0|, S_g = {Sg}")
            ax[0].loglog([r["pin"] for r in pts], [r["drift_C"] for r in pts], "s--", color=pal[j], mfc="none", label=f"max |C - C0|/C0, S_g = {Sg}")
            ax[1].loglog([r["pin"] for r in pts], [r["E_ref_P"] for r in pts], "o-", color=pal[j], label=f"E_ref (P), S_g = {Sg}")
    ax[0].axhline(TOL_DERIVA, color="k", ls="--", lw=1)
    for a in ax:
        a.set_xlabel("G_P (inlet fractional flux of P)")
        a.legend(fontsize=7)
    ax[0].set_ylabel("background drift")
    ax[1].set_ylabel("max |c_sf - c_DG0ref|")
    fig.tight_layout()
    fig.savefig(os.path.join(U.FIG, "fig5_deriva_vs_GP.png"))
    plt.close(fig)
    # 6: truncamento
    if D:
        fig, ax = plt.subplots(figsize=(5.5, 3.6))
        ax.loglog([r["dx"] for r in D], [max(r["e_trunc"], 1e-18) for r in D], "o-", color=pal[0], label="max relative difference")
        ax.axhline(TOL_TRUNC, color="k", ls="--", lw=1, label="criterion 1e-9")
        ax.set_xlabel("dx")
        ax.set_ylabel("e_trunc (L' = 10 vs L = 100)")
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(U.FIG, "fig6_truncamento.png"))
        plt.close(fig)


if __name__ == "__main__":
    main()
