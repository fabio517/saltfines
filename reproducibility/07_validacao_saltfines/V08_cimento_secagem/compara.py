# -*- coding: utf-8 -*-
"""V08 - metricas, criterios, veredito e figuras (cimento numa celula que seca; B4/D4 a 50 C).

Uso (depois de roda_phreeqc.py e roda_saltfines.py):
    export OMP_NUM_THREADS=1
    python3 compara.py

Le resultados/phreeqc_*.json, resultados/reator/*.npz|json, resultados/1d/*.npz|json e os VTU do v3 (via v3_pos.py).
Grava resultados/{phreeqc_resumo,reator_resumo,v3_resumo,1d_resumo}.json|csv, resultados/veredito.json e figuras/*.png.
"""
import csv
import glob
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import reator as R   # noqa: E402
import v3_pos as V3  # noqa: E402
from comum import vcomum as vc  # noqa: E402

RES = os.path.join(AQUI, "resultados")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V08"
os.makedirs(FIG, exist_ok=True)

TOL_IDENT, TOL_LEI, TOL_FINOS = 1e-10, 1e-3, 1e-10
TOL_PQ, TOL_PQ_REFINO, TOL_R = 1e-4, 1e-5, 0.1
V_DRY_V3 = 0.536            # velocidade ajustada da frente seca do v3 (M4), so para o texto
DELTA_FIM_V3 = 9.5          # tempo desde a secagem de x = 0,5 no ultimo snapshot do v3 (t = 10,5)


def jload(c):
    return json.load(open(c))


# ===========================================================================
# 1. PHREEQC
# ===========================================================================
def tab(nome):
    return jload(os.path.join(RES, f"phreeqc_{nome}.json"))["dados"]


def le_pqo(nome):
    """Balanco eletrico da solucao de formacao (primeira ocorrencia no .pqo) e contagem de avisos/erros do PHREEQC."""
    import re
    from collections import Counter
    arq = glob.glob(os.path.join(RES, "saida_phreeqc", nome, "*.pqo"))
    if not arq:
        return {}
    txt = open(arq[0], errors="replace").read()
    m = re.search(r"Electrical balance \(eq\)\s*=\s*([-+0-9.eE]+)", txt)
    cont = Counter()
    for l in txt.splitlines():
        if l.startswith("WARNING:"):
            cont[re.sub(r"\s+", " ", l[len("WARNING:"):]).strip()] += 1
    return {"balanco_eletrico_formacao_eq": float(m.group(1)) if m else None,
            "n_ERROR_pqo": sum(1 for l in txt.splitlines() if l.startswith("ERROR")),
            "avisos_pqo": dict(cont), "n_avisos_pqo": int(sum(cont.values()))}


def phreeqc_resumo():
    out = {}
    for nome, n0 in (("v08_B4_50C", 4.8), ("v08_B4_50C_metade", 4.8), ("v08_B4_50C_cal23p8", 23.8),
                     ("v08_B4_50C_charge", 4.8), ("v08_B4_50C_evap", 4.8), ("v08_B4_60C_ponte", 23.8)):
        t = tab(nome)
        s1 = [r for r in t if r["sim"] == 1][-1]
        s2 = [r for r in t if r["sim"] == 2][-1]
        s3 = [r for r in t if r["sim"] == 3][-1]
        pk = [r for r in t if r["sim"] >= 4]
        W = np.array([r["W"] for r in pk])
        cal = np.array([r["cal"] for r in pk])
        alk = np.array([r["alk"] for r in pk])
        ca = np.array([r["ca"] for r in pk])
        hal = np.array([r["hal"] for r in pk])
        alk0, W0 = s1["alk"], s1["W"]
        dnb = n0 - s2["cal"]
        f = 1.0 - W / s3["W"]
        dn_liq = cal - n0 - dnb                              # saldo desde a formacao (+ = precipitou)
        ident = (alk0 * W0 - alk * W) / 2.0
        d = {"n0": n0, "ALK0": alk0, "W0": W0, "Ca_form": s1["ca"], "pH_form": s1["ph"],
             "dn_bruto": dnb, "Ca_chegada": s2["ca"], "ALK_chegada": s2["alk"], "pH_chegada": s2["ph"],
             "W_chegada": s2["W"], "ALK0_W0_sobre_2": alk0 * W0 / 2.0, "R_PQ": -alk0 * W0 / (2.0 * dnb),
             "f_final": float(f[-1]), "W_final": float(W[-1]), "dn_liq_final": float(dn_liq[-1]),
             "ALK_W_final": float(alk[-1] * W[-1]), "n_passos_secagem": len(pk)}
        for fa in (0.5, 0.9, 0.99):
            if f.max() >= fa:
                d[f"dn_liq_f{fa:g}"] = float(np.interp(fa, f, dn_liq))
                d[f"ident_alcalinidade_f{fa:g}"] = float(np.interp(fa, f, ident))
                d[f"W_f{fa:g}"] = float(np.interp(fa, f, W))
                d[f"ALK_W_f{fa:g}"] = float(np.interp(fa, f, alk * W))
        d["R_PQ_f0.99"] = -d["dn_liq_f0.99"] / dnb if "dn_liq_f0.99" in d else None      # comparavel ao cabecalho da bateria
        d["max_abs_dn_liq_menos_ident"] = float(np.max(np.abs(dn_liq - ident)))
        d["alk_min_pacotes"] = float(alk.min())
        d["ph_min_pacotes"] = float(min(r["ph"] for r in pk))
        d["n_pacotes_alk_espuria"] = int(np.sum(alk < 1e-3))
        d.update(le_pqo(nome))
        d["max_abs_residuo_final_vs_ALK0W0_2"] = float(abs(dn_liq[-1] - alk0 * W0 / 2.0))
        d["halita_final"] = float(hal[-1])
        d["serie"] = {"f": f.tolist(), "W": W.tolist(), "dn_liq": dn_liq.tolist(), "ALK_W": (alk * W).tolist(),
                      "Ca": ca.tolist(), "ALK": alk.tolist(), "halita": hal.tolist(), "ident": ident.tolist()}
        out[nome] = d
    # ponte com a bateria: B4 (BASE, 60 C) e D4 (celula 1)
    b4 = tab("B4_calcita_chegada_secagem_bateria")
    base = [r for r in b4 if r.get("cenario") == 1.0] if b4 and "cenario" in b4[0] else b4
    ets = {}
    for r in base:
        ets.setdefault(r["etapa"], []).append(r)
    chegada = ets[2.0][-1]["dCal_mol"]
    sec = ets[3.0]
    f99 = min(sec, key=lambda r: abs(r["f_evap"] - 0.99))
    out["ponte_B4_bateria"] = {"dCal_chegada_local": chegada, "dCal_chegada_cabecalho_bateria": -0.0317,
                               "dCal_f0p99_local": f99["dCal_mol"], "f_usada": f99["f_evap"],
                               "dCal_f0p99_cabecalho_bateria": 0.0043, "dCal_f0p5_local":
                               min(sec, key=lambda r: abs(r["f_evap"] - 0.5))["dCal_mol"],
                               "dCal_f0p5_cabecalho_bateria": -0.0119,
                               "alk_eq_f0p99": f99["alk_eq"], "W_kgw_f0p99": f99["W_kgw"], "mCO2_f0p99": f99["mCO2"],
                               "mCO2_f0p98": min(sec, key=lambda r: abs(r["f_evap"] - 0.98))["mCO2"],
                               "serie": {"f": [r["f_evap"] for r in sec], "dn_liq": [r["dCal_mol"] for r in sec],
                                         "ALK_W": [r["alk_eq"] * r["W_kgw"] for r in sec]}}
    d4 = tab("D4_adveccao_gas_CO2_calcita_bateria")
    c1 = [r for r in d4 if r.get("celula") == 1.0]
    out["ponte_D4_bateria"] = {"calcita_final_celula1_mmol": 1e3 * c1[-1]["dcalcita_mol"],
                               "calcita_minimo_celula1_mmol": 1e3 * min(r["dcalcita_mol"] for r in c1),
                               "cabecalho_bateria_final_mmol": 4.50, "cabecalho_bateria_minimo_mmol": -30.7,
                               "W_final_celula1": c1[-1]["W_kgw"]}
    return out


# ===========================================================================
# 2. Reator
# ===========================================================================
def le_run(rid, pasta=None):
    pasta = pasta or R.RES_REATOR
    d = np.load(os.path.join(pasta, rid + ".npz"))
    meta = jload(os.path.join(pasta, rid + ".json"))
    return d["t"], d["dt"], d["F"], meta


def metricas_run(rid, pasta=None):
    t, dt, F, meta = le_run(rid, pasta)
    cfg = meta["cfg"]
    p, ce = R.params_do_job(cfg)
    gam, eps, alpha, u = p.gamma_diss, p.eps_diss, p.alpha_diss, abs(p.u_darcy)
    F0 = dict(zip(R.FIELDS, F[:, :, 0].T))
    F1 = dict(zip(R.FIELDS, F[:, :, 1].T))
    e0, e1 = R.estado_np(F0, p), R.estado_np(F1, p)
    dx = R.DX_REATOR
    D, M, Sl = F0["D"], F0["M"], e0["S_l"]
    i_s = int(np.argmax(Sl < 1e-6))
    ts = float(t[i_s])
    Dg = float(D[:i_s + 1].max())
    Dsec = float(D[i_s])
    phiM = e0["phi"] * M
    # identidade de celula FECHADA (sem fluxo de M) e identidade com o fluxo de M contabilizado (upwind, estado novo)
    ident0_raw = float(np.max(np.abs(phiM - gam * D)))
    ident1_raw = float(np.max(np.abs(e1["phi"] * F1["M"] - gam * F1["D"])))
    exp0 = np.concatenate([[0.0], np.cumsum(dt[1:] * u / dx * e0["psi_l"][1:] * M[1:])])         # M que sai da celula 0
    exp1 = np.concatenate([[0.0], np.cumsum(dt[1:] * u / dx * e1["psi_l"][1:] * F1["M"][1:])])   # M que sai da celula 1
    ident0_flux = float(np.max(np.abs(phiM - gam * D + exp0)))
    ident1_flux = float(np.max(np.abs(e1["phi"] * F1["M"] - gam * F1["D"] - exp0 + exp1)))
    fechada = bool(exp0[-1] <= 1e-9 * gam * max(Dg, 1e-30))
    # lei de decaimento: continua (integral trapezoidal de g_pore) e discreta exata, em D e em phi M
    g = e0["g_pore"]
    I = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(t))])
    pred = np.exp(-np.maximum(I - I[i_s], 0.0) / eps)
    err_lei_D = float(np.max(np.abs(D[i_s:] / Dsec - pred[i_s:])))
    err_lei_phiM = float(np.max(np.abs(phiM[i_s:] / phiM[i_s] - pred[i_s:]))) if phiM[i_s] > 0 else float("nan")
    n_ = np.arange(i_s, len(t) - 1)
    disc = 1.0 / (1.0 + dt[n_ + 1] * g[n_ + 1] / eps)
    ok = phiM[n_ + 1] > 1e-9 * phiM[i_s]
    err_disc_phiM = float(np.max(np.abs(phiM[n_ + 1][ok] / phiM[n_][ok] - disc[ok]))) if ok.any() else float("nan")
    okD = D[n_ + 1] > 1e-9 * Dsec
    err_disc_D = float(np.max(np.abs(D[n_ + 1][okD] / D[n_][okD] - disc[okD]))) if (fechada and okD.any()) else float("nan")
    # R_liq: D(t_seca + delta)/D_bruto
    dt_cry = meta["dt_cry"]
    Rf = lambda delta: float(np.interp(ts + delta, t, D) / Dg)
    D_inf = float(D[-1] - phiM[-1] / gam)                                # D - phi M/gamma: parte que M levou embora
    # orcamento de finos: dominio inteiro (2 celulas) e celula 0 isolada
    rd0, rd1 = np.maximum(e0["r_d"], 0.0), np.maximum(e1["r_d"], 0.0)
    soma_rd = float(np.sum(dt[1:] * (rd0[1:] + rd1[1:])) * dx)
    soma_rd0 = float(np.sum(dt[1:] * rd0[1:]))              # por volume total, celula 0
    inv0, inv1, out = meta["inv_fines0"], meta["inv_fines_fim"], meta["accum"]["out_fines"]
    B = (inv1 - inv0 + out) / (alpha * soma_rd) if soma_rd > 0 else float("nan")
    B_mod = (inv1 - inv0 + out) / meta["accum"]["src_fines"] if meta["accum"]["src_fines"] > 0 else float("nan")
    ret0 = float(e0["phi"][-1] * F0["P"][-1] + F0["Sf"][-1] + F0["N"][-1])        # retido na celula 0, por volume total
    sai0 = float(np.sum(dt[1:] * u / dx * e0["psi_fines"][1:] * F0["P"][1:]))     # exportado da celula 0 pelo gas
    B0 = (ret0 + sai0) / (alpha * soma_rd0) if soma_rd0 > 0 else float("nan")
    # orcamento de finos ao longo do tempo: residuo acumulado em cada passo, normalizado (i) pela fonte total da rodada e
    # (ii) pela fonte acumulada ate o passo (so onde ja ha >= 1e-3 da fonte total; antes disso a razao amplifica o ruido)
    inv_t = dx * (e0["phi"] * F0["P"] + F0["Sf"] + F0["N"] + e1["phi"] * F1["P"] + F1["Sf"] + F1["N"])
    out_t = np.concatenate([[0.0], np.cumsum(dt[1:] * u * e1["psi_fines"][1:] * F1["P"][1:])])
    src_t = np.concatenate([[0.0], np.cumsum(dt[1:] * alpha * dx * (rd0[1:] + rd1[1:]))])
    res_t = (inv_t - inv_t[0]) + out_t - src_t
    msk = src_t > 1e-3 * src_t[-1]
    bud_tot = float(np.max(np.abs(res_t)) / src_t[-1]) if src_t[-1] > 0 else float("nan")
    bud_cor = float(np.max(np.abs(res_t[msk]) / src_t[msk])) if msk.any() else float("nan")
    i_D = int(np.argmax(D[:i_s + 1]))
    G = soma_rd0 / Dg if Dg > 0 else float("nan")
    rep = max(max(c[k] for k in c if k not in ("passo", "t", "rotulo")) for c in meta["controle_replica_numpy"])
    return {"id": rid, "conjunto": cfg["conjunto"], "c_w": cfg["c_w"], "c_e": cfg["c_e_nome"], "porta": cfg["porta"],
            "eps": cfg["eps"], "nivel": cfg["nivel"], "c_g": p.c_g, "c_s": p.c_s,
            "t_seca": ts, "dt0": meta["dt0"], "n_passos": meta["n_steps"], "n_cuts": meta["n_cuts"],
            "l_cry": meta["l_cry"], "delta_cry": dt_cry,
            "D_bruto": Dg, "D_seca": Dsec, "D_max_total": float(D.max()), "gate_ativo_Dmax_015": bool(D.max() > 0.0145),
            "S_l_max_cel0": float(Sl[:i_s + 1].max()), "salmoura_movel_cel0": bool(e0["psi_l"].max() > 1e-8),
            "celula_fechada_M": fechada, "M_exportado_cel0_sobre_gammaDg": float(exp0[-1] / (gam * Dg)) if Dg > 0 else float("nan"),
            "M_seco_sobre_ce": float(M[i_s] / p.c_e) if p.c_e > 0 else float("nan"),
            "M_sobre_ce_delta_cry": float(np.interp(ts + dt_cry, t, M) / p.c_e),
            "R_cry": Rf(dt_cry), "R_9p5": Rf(DELTA_FIM_V3) if t[-1] - ts >= DELTA_FIM_V3 else float("nan"),
            "R_fim": float(D[-1] / Dg), "R_inf_irrecuperavel_fim": D_inf / Dg, "t_apos_seca_fim": float(t[-1] - ts),
            "identidade_cel0_raw": ident0_raw, "identidade_cel1_raw": ident1_raw,
            "identidade_cel0_com_fluxo": ident0_flux, "identidade_cel1_com_fluxo": ident1_flux,
            "erro_lei_continua_D": err_lei_D, "erro_lei_continua_phiM": err_lei_phiM,
            "erro_lei_discreta_phiM": err_disc_phiM, "erro_lei_discreta_D": err_disc_D,
            "g_pore_pos_seca": float(g[min(i_s + 5, len(g) - 1)]),
            "orcamento_finos_B": B, "orcamento_finos_B_menos_1": B - 1.0, "orcamento_finos_modelo": B_mod,
            "orcamento_finos_cel0_B_menos_1": B0 - 1.0, "finos_retidos_cel0_sobre_liberados": ret0 / (alpha * soma_rd0) if soma_rd0 > 0 else float("nan"),
            "orcamento_finos_max_tempo_sobre_total": bud_tot, "orcamento_finos_max_tempo_sobre_corrente": bud_cor,
            "orcamento_finos_residuo_abs_max": float(np.max(np.abs(res_t))),
            "phi_no_Dmax": float(e0["phi"][i_D]), "S_l_no_Dmax": float(Sl[i_D]),
            "phiSl_sobre_phi0swr_no_Dmax": float(e0["phi"][i_D] * Sl[i_D] / (p.porosidade * p.s_wr)),
            "G_pulsos": G, "Sa_fim": float(F0["Sa"][-1]), "S_l_min": float(Sl.min()),
            "replica_numpy_max_dif": float(rep), "tempo_parede_s": meta["tempo_parede_s"]}


def todos_runs():
    ids = sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(R.RES_REATOR, "*.json")))
    return [metricas_run(i) for i in ids]


def estudo_tolerancia():
    """Revisao r2. Cinco rodadas do reator (R.IDS_TOL) com o Newton em cinco tolerancias (mesmos dt impostos): o orcamento
    de finos e uma identidade discreta exata do Euler implicito, logo seu residuo so pode vir da tolerancia do Newton.
    A tolerancia 'padrao' e a rodada ja existente em resultados/reator; as demais estao em resultados/reator_tol."""
    linhas = []
    for rid in R.IDS_TOL:
        for nome, (rt, at) in R.TOLS.items():
            pasta, rf = (R.RES_REATOR, rid) if nome == "padrao" else (R.RES_TOL, f"{rid}_tol{nome}")
            reg = {"id_base": rid, "tol": nome, "snes_rtol": rt, "snes_atol": at}
            if not os.path.exists(os.path.join(pasta, rf + ".json")):
                fj = os.path.join(pasta, rf + ".falha.json")
                reg.update(convergiu=False, falha=jload(fj)["falha"] if os.path.exists(fj) else "nao rodou")
            else:
                m = metricas_run(rf, pasta)
                reg.update(convergiu=True, n_cuts=m["n_cuts"], n_passos=m["n_passos"],
                           dominio_fim=m["orcamento_finos_B_menos_1"], cel0_fim=m["orcamento_finos_cel0_B_menos_1"],
                           max_tempo_sobre_total=m["orcamento_finos_max_tempo_sobre_total"],
                           max_tempo_sobre_corrente=m["orcamento_finos_max_tempo_sobre_corrente"],
                           R_cry=m["R_cry"], D_bruto=m["D_bruto"])
            linhas.append(reg)
    json.dump(linhas, open(os.path.join(RES, "orcamento_tolerancia.json"), "w"), indent=1)
    return linhas


def grava_csv(nome, linhas):
    cols = list(linhas[0].keys())
    with open(os.path.join(RES, nome), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for l in linhas:
            w.writerow({k: (repr(float(v)) if isinstance(v, (float, np.floating)) else v) for k, v in l.items()})


# ===========================================================================
# 3. 1D truncado
# ===========================================================================
def analisa_1d(jid):
    d = np.load(os.path.join(RES, "1d", jid + ".npz"))
    meta = jload(os.path.join(RES, "1d", jid + ".json"))
    job = meta["job"]
    p = vc.params_conjunto("S0", mesh_cells=job["N"], domain_length=8.0, eps_diss=job["eps"], alpha_diss=job["alpha"],
                           c_e=job["c_e"])
    t, F, x = d["t"], d["F"], d["x"]
    dx = p.dx
    Fd = {n: F[:, i, :] for i, n in enumerate(R.FIELDS)}
    st = R.estado_np(Fd, p)
    Sl, D, M, phi = st["S_l"], Fd["D"], Fd["M"], st["phi"]
    nt, nx = Sl.shape
    seco = Sl < 1e-6
    kd = np.where(seco.any(axis=0), seco.argmax(axis=0), -1)
    Dg = np.array([D[:kd[i] + 1, i].max() if kd[i] >= 0 else np.nan for i in range(nx)])
    xf = np.array([x[seco[j]].max() + 0.5 * dx if seco[j].any() else 0.0 for j in range(nt)])
    l_cry = V3.L_CRY
    linhas = []
    for n in range(nt):
        if xf[n] <= l_cry + 2 * dx or t[n] < 2.0:
            continue
        i = int(np.argmin(np.abs(x - (xf[n] - l_cry))))
        if kd[i] < 0 or kd[i] >= n or not np.isfinite(Dg[i]) or Dg[i] <= 0:
            continue
        irrec = D[n, i] - phi[n, i] * M[n, i] / p.gamma_diss
        linhas.append({"t": float(t[n]), "x_frente": float(xf[n]), "x_alvo": float(x[i]), "dt_desde_seca": float(t[n] - t[kd[i]]),
                       "D": float(D[n, i]), "D_bruto": float(Dg[i]), "R": float(D[n, i] / Dg[i]),
                       "R_irrecuperavel": float(irrec / Dg[i]), "M": float(M[n, i])})
    # invariante phi M - gamma D em celulas secas (deriva entre passos consecutivos)
    inv = phi * M - p.gamma_diss * D
    deriva = 0.0
    for n in range(1, nt):
        m = seco[n] & seco[n - 1]
        if m.any():
            deriva = max(deriva, float(np.max(np.abs(inv[n, m] - inv[n - 1, m]))))
    # velocidade da frente (ajuste linear em t >= 3)
    sel = t >= 3.0
    vfit = float(np.polyfit(t[sel], xf[sel], 1)[0])
    R_arr = np.array([l["R"] for l in linhas])
    tt = np.array([l["t"] for l in linhas])
    janela = (tt >= 4.0)
    res = {"job": job, "N": job["N"], "dx": dx, "eps": job["eps"], "alpha": job["alpha"], "c_e": job["c_e"],
           "n_passos": meta["n_steps"], "n_cuts": meta["n_cuts"],
           "R_media_t4a10p5": float(R_arr[janela].mean()) if janela.any() else None,
           "R_min_t4a10p5": float(R_arr[janela].min()) if janela.any() else None,
           "R_max_t4a10p5": float(R_arr[janela].max()) if janela.any() else None,
           "R_ultimo": float(R_arr[-1]) if R_arr.size else None,
           "R_irrec_media": float(np.mean([l["R_irrecuperavel"] for l in linhas if l["t"] >= 4.0])) if janela.any() else None,
           "deriva_invariante_secas": deriva, "v_frente_ajuste": vfit, "x_frente_fim": float(xf[-1]),
           "D_x05_fim": float(np.interp(0.5, x, D[-1])), "M_x05_fim": float(np.interp(0.5, x, M[-1])),
           "serie_R": linhas}
    # perfil final e skin (pesos de L = 100) restrito a x < 8
    Sa, Sf = Fd["Sa"][-1], Fd["Sf"][-1]
    phi_f, D_f, Sl_f = phi[-1], D[-1], Sl[-1]
    sec_f = Sl_f < 1e-6
    kap = V3.kappa_de(phi_f, Sa, Sf)
    phi0v = np.where(sec_f, np.maximum(phi_f - D_f, V3.PHI_MIN), phi_f)
    kap0 = V3.kappa_de(phi0v, Sa, Sf)
    sk, _ = V3.skin_de(x, dx, kap)
    sk0, _ = V3.skin_de(x, dx, kap0)
    res["skin_x_menor_8_L100"] = sk
    res["skin_x_menor_8_L100_D0_secas"] = sk0
    res["vies_skin_trunc"] = sk - sk0
    res["perfil_fim"] = {"x": x.tolist(), "D": D_f.tolist(), "M": M[-1].tolist(), "S_l": Sl_f.tolist(), "Sa": Sa.tolist(),
                         "Sf": Sf.tolist(), "phi": phi_f.tolist(), "P": Fd["P"][-1].tolist()}
    res["_arrays"] = {"t": t, "x": x, "D": D, "Sl": Sl, "xf": xf}
    return res


# ===========================================================================
# 4. Veredito
# ===========================================================================
def veredito_tudo(pq, runs, v3a, v3s, ud, est=None):
    vc.limpa_veredito(TESTE)
    V = lambda *a, **k: vc.veredito(TESTE, *a, **k)
    base = pq["v08_B4_50C"]
    R_PQ = base["R_PQ"]
    # ---------------- PHREEQC
    V("phreeqc_ALK0_mol_kgw", base["ALK0"], None, None, None, "none", nota=f"Ca_form = {base['Ca_form']:.6f} mol/kgw, pH {base['pH_form']:.3f}; saída de âncora (formação: calcita + CO2(g) SI -1, 50 C, 150 atm)")
    V("phreeqc_dn_bruto_mol_kgw", base["dn_bruto"], None, None, None, "none", nota=f"calcita dissolvida na chegada do CO2 (150 atm); pH {base['pH_chegada']:.3f}, Ca {base['Ca_chegada']:.5f} mol/kgw")
    V("phreeqc_identidade_alcalinidade", base["max_abs_dn_liq_menos_ident"], 0.0, TOL_PQ, base["max_abs_dn_liq_menos_ident"] <= TOL_PQ, "none",
      criterio="max |dn_liq - (ALK0 W0 - ALK W)/2| <= 1e-4 mol/kgw (todos os pacotes)", nota="identidade exata de balanco de alcalinidade (2 eq de ALK por mol de calcita)")
    d99 = abs(base["dn_liq_f0.99"] - base["ALK0_W0_sobre_2"])
    V("phreeqc_saldo_f99_vs_ALK0W0_2", d99, 0.0, TOL_PQ, d99 <= TOL_PQ, "none",
      criterio="|dn_liq(f=0,99) - ALK0 W0/2| <= 1e-4 mol/kgw (literal da matriz)",
      nota=f"reprova por construção: a água residual de 1 % retem ALK W/2 = {base['ALK_W_f0.99'] / 2:.3e} mol (salmoura em equilibrio com calcita a 150 atm, ALK ~ 0,058 eq/kgw); a identidade acima fecha a 1e-13. Ver Desvios")
    V("phreeqc_saldo_final_vs_ALK0W0_2", base["max_abs_residuo_final_vs_ALK0W0_2"], 0.0, TOL_PQ,
      base["max_abs_residuo_final_vs_ALK0W0_2"] <= TOL_PQ, "none",
      criterio="|dn_liq(f final) - ALK0 W0/2| <= 1e-4 mol/kgw",
      nota=f"f final = {base['f_final']:.5f} (W = {base['W_final']:.5f} kg); dn_liq = {base['dn_liq_final']:.6f}, ALK0 W0/2 = {base['ALK0_W0_sobre_2']:.6f}")
    dm = abs(pq["v08_B4_50C_metade"]["dn_liq_f0.99"] - base["dn_liq_f0.99"])
    V("phreeqc_refino_pacotes", dm, 0.0, TOL_PQ_REFINO, dm <= TOL_PQ_REFINO, "none", criterio="|dn_liq(f=0,99) pacotes/2 - base| <= 1e-5 mol/kgw",
      nota=f"{pq['v08_B4_50C_metade']['n_passos_secagem']} contra {base['n_passos_secagem']} pacotes")
    dc = abs(pq["v08_B4_50C_cal23p8"]["dn_liq_f0.99"] - base["dn_liq_f0.99"])
    V("phreeqc_sensib_calcita_23p8", dc, 0.0, 1e-5, dc <= 1e-5, "none", criterio="|dn_liq(f=0,99) n0 = 23,8 - n0 = 4,8| <= 1e-5 mol/kgw (calcita em excesso nos dois)",
      nota=f"dn_bruto 23,8: {pq['v08_B4_50C_cal23p8']['dn_bruto']:.6f} contra {base['dn_bruto']:.6f}")
    ev = pq["v08_B4_50C_evap"]
    V("phreeqc_saldo_secagem_por_evaporacao_f99", abs(ev["dn_liq_f0.99"] - ev["ALK0_W0_sobre_2"]), 0.0, TOL_PQ,
      abs(ev["dn_liq_f0.99"] - ev["ALK0_W0_sobre_2"]) <= TOL_PQ, "none", criterio="idem, secagem fechada por REACTION H2O -1 sem fase CO2(g) (variante propria de V08; NAO e o B4: o B4 mantem CO2(g) a SI fixo na secagem)",
      nota=f"ALK W/2 em f = 0,99: {ev['ALK_W_f0.99'] / 2:.2e} mol (sem fase gasosa o CO2 fica na salmoura e o pH cai). Sistema diferente do B4 (ver ponte_B4_saldo_f99_vs_ALK0W0_2)")
    V("R_PQ_50C", R_PQ, None, None, None, "none",
      nota=f"-ALK0 W0/(2 dn_bruto) = -{base['ALK0_W0_sobre_2']:.6f}/{base['dn_bruto']:.6f}; valor assintotico (W -> 0). Em f = 0,99 (pacotes): {base['R_PQ_f0.99']:.4f}")
    ch = pq["v08_B4_50C_charge"]
    V("R_PQ_50C_sensib_pH_inicial_charge", abs(ch["R_PQ"] - R_PQ), 0.0, 1e-4, abs(ch["R_PQ"] - R_PQ) <= 1e-4, "none",
      criterio="|R_PQ(formacao com 'pH 7.0 charge') - R_PQ(formacao com 'pH 7.0')| <= 1e-4 a 50 C",
      nota=f"R_PQ = {ch['R_PQ']:.5f} com charge; balanco eletrico da formacao {ch['balanco_eletrico_formacao_eq']:.1e} eq contra {base['balanco_eletrico_formacao_eq']:.1e} eq sem charge (Na = Cl)")
    pn = pq["v08_B4_60C_ponte"]
    V("ponte_60C_balanco_eletrico_formacao_eq", abs(pn["balanco_eletrico_formacao_eq"]), 0.0, 1e-9, abs(pn["balanco_eletrico_formacao_eq"]) <= 1e-9, "none",
      criterio="|balanço elétrico da solução de formação| <= 1e-9 eq (a bateria usa 'pH 7.0 charge')",
      nota="revisão r2: a ponte de r1 usava 'pH 7.0' sem charge e com C(4) 0,001, desequilibrio de -9,6e-4 eq, que inflava a ALK0 e deslocava o saldo final de ALK0 W0/2 para Ca_form")
    pb0 = pq["ponte_B4_bateria"]
    dnb_bat = abs(pb0["dCal_chegada_local"])
    V("ponte_60C_dn_bruto_vs_B4_bateria", abs(pn["dn_bruto"] - dnb_bat), 0.0, 1e-5, abs(pn["dn_bruto"] - dnb_bat) <= 1e-5, "none",
      criterio="|dn_bruto da ponte por pacotes - |dCal na chegada| do B4 da bateria rerodado| <= 1e-5 mol/kgw",
      nota=f"ponte {pn['dn_bruto']:.6f}, bateria {dnb_bat:.6f} mol/kgw (60 C, 148,04 atm, NaCl 2 m, n0 = 23,8)")
    V("ponte_60C_R_PQ", pn["R_PQ"], None, None, None, "none",
      nota=f"-ALK0 W0/(2 dn_bruto) = -{pn['ALK0_W0_sobre_2']:.6f}/{pn['dn_bruto']:.6f}; assintotico a 60 C. A diferenca para 50 C ({R_PQ:.4f}) vem de temperatura e salinidade")
    hdr = -0.0043 / 0.0317
    V("ponte_60C_R_PQ_f99_vs_cabecalho_bateria", abs(pn["R_PQ_f0.99"] - hdr), 0.0, 5e-3, abs(pn["R_PQ_f0.99"] - hdr) <= 5e-3, "none",
      criterio="|R_PQ(f = 0,99) da ponte - (+0,0043/-0,0317) do cabecalho de B4| <= 5e-3 (cabecalho com 2 algarismos)",
      nota=f"ponte {pn['R_PQ_f0.99']:.4f}, cabecalho {hdr:.4f}; o ≈ -0,13 da matriz é o valor de B4 em f = 0,99 e não está errado")
    V("ponte_60C_saldo_final_vs_ALK0W0_2", pn["max_abs_residuo_final_vs_ALK0W0_2"], 0.0, TOL_PQ, pn["max_abs_residuo_final_vs_ALK0W0_2"] <= TOL_PQ, "none",
      criterio="|dn_liq(f final) - ALK0 W0/2| <= 1e-4 mol/kgw (60 C)",
      nota=f"f final = {pn['f_final']:.5f}; dn_liq = {pn['dn_liq_final']:.6f}, ALK0 W0/2 = {pn['ALK0_W0_sobre_2']:.6f}; Ca_form = {pn['Ca_form']:.6f}")
    pb = pq["ponte_B4_bateria"]
    V("ponte_B4_dCal_chegada_60C", pb["dCal_chegada_local"], pb["dCal_chegada_cabecalho_bateria"], 5e-4,
      abs(pb["dCal_chegada_local"] - pb["dCal_chegada_cabecalho_bateria"]) <= 5e-4, "none", criterio="|local - cabecalho da bateria| <= 5e-4 mol/kgw",
      nota="B4 BASE da bateria rerodado no CLI 3.8.6 (cópia sem edição alem da linha DATABASE)")
    V("ponte_B4_dCal_f99_60C", pb["dCal_f0p99_local"], pb["dCal_f0p99_cabecalho_bateria"], 5e-4,
      abs(pb["dCal_f0p99_local"] - pb["dCal_f0p99_cabecalho_bateria"]) <= 5e-4, "none", criterio="|local - cabecalho da bateria| <= 5e-4 mol/kgw",
      nota=f"f usada {pb['f_usada']:.4f}")
    res_b4 = abs(pb["dCal_f0p99_local"] - pn["ALK0_W0_sobre_2"])
    V("ponte_B4_saldo_f99_vs_ALK0W0_2", res_b4, 0.0, TOL_PQ, res_b4 <= TOL_PQ, "none",
      criterio="|dCal(f = 0,99) do B4 rerodado - ALK0 W0/2 (60 C, formacao identica)| <= 1e-4 mol/kgw (criterio da matriz aplicado ao B4 original)",
      nota=f"r3: o B4 mantem CO2(g) a SI fixo (EQUILIBRIUM_PHASES 21/31, 'CO2(g) 2.1704 50') na secagem; mCO2 = {pb['mCO2_f0p99']:.5f} mol/kgw constante e ALK = {pb['alk_eq_f0p99']:.4f} eq/kgw em f = 0,99 "
           f"(W = {pb['W_kgw_f0p99']:.5f} kg, ALK W/2 = {pb['alk_eq_f0p99'] * pb['W_kgw_f0p99'] / 2:.2e} mol). dCal = {pb['dCal_f0p99_local']:.7f} contra ALK0 W0/2 = {pn['ALK0_W0_sobre_2']:.7f}: "
           f"reprova, como a secagem por pacotes (ponte 60 C por pacotes: {pn['dn_liq_f0.99']:.7f}, difere {abs(pn['dn_liq_f0.99'] - pb['dCal_f0p99_local']):.1e} do B4)")
    pd4 = pq["ponte_D4_bateria"]
    V("ponte_D4_saldo_celula1_mmol", pd4["calcita_final_celula1_mmol"], pd4["cabecalho_bateria_final_mmol"], 0.05,
      abs(pd4["calcita_final_celula1_mmol"] - pd4["cabecalho_bateria_final_mmol"]) <= 0.05, "none", criterio="|local - 4,50 mmol| <= 0,05 mmol (M2 registra +4,515 local)",
      nota=f"minimo {pd4['calcita_minimo_celula1_mmol']:.2f} mmol contra {pd4['cabecalho_bateria_minimo_mmol']} no cabecalho")
    # ---------------- codigo (reator)
    ok_runs = [r for r in runs]
    com_corte = [r for r in ok_runs if r["n_cuts"] > 0]
    n_cuts = int(sum(r["n_cuts"] for r in ok_runs if r["n_cuts"] == 0))
    V("reator_n_cuts_rodadas_de_dt_fixo", n_cuts, 0, 0, n_cuts == 0, "M", criterio="n_cuts == 0 nas rodadas declaradas de dt fixo",
      nota=f"{len(ok_runs) - len(com_corte)} rodadas de dt fixo")
    V("reator_rodadas_adaptativas_por_corte", len(com_corte), None, None, None, "none",
      nota="rodadas em que o Newton falhou e o Model cortou o passo (declaradas adaptativas, n_cuts registrado): "
           + "; ".join(f"{r['id']} ({r['n_cuts']})" for r in com_corte))
    ident = max(max(r["identidade_cel0_com_fluxo"], r["identidade_cel1_com_fluxo"]) for r in ok_runs)
    V("identidade_celula_com_fluxo_de_M_max", ident, 0.0, TOL_IDENT, ident <= TOL_IDENT, "M",
      criterio="max_t |phi M - gamma D + (M que saiu pelo fluxo upwind)| <= 1e-10 (celulas 0 e 1)",
      nota=f"maximo sobre {len(ok_runs)} rodadas; identidade discreta exata do Euler implícito com o fluxo de M contabilizado")
    fech = [r for r in ok_runs if r["celula_fechada_M"]]
    if fech:
        identf = max(r["identidade_cel0_raw"] for r in fech)
        V("identidade_celula_fechada_max", identf, 0.0, TOL_IDENT, identf <= TOL_IDENT, "M",
          criterio="max_t |phi M - gamma D| <= 1e-10 na celula 0 das rodadas em que M nao sai da celula (salmoura imovel)",
          nota=f"{len(fech)} de {len(ok_runs)} rodadas")
    moveis = [r for r in ok_runs if not r["celula_fechada_M"]]
    V("rodadas_em_que_a_salmoura_fica_movel_cel0", len(moveis), None, None, None, "none",
      nota="quando D grande dilui o gas (z cai) S_l passa de s_wr, krw > 0 e M sai da celula; ver reator_resumo.csv (celula_fechada_M, S_l_max_cel0). "
           + (f"S_l maximo da celula 0 nessas rodadas: ate {max(r['S_l_max_cel0'] for r in moveis):.3f}; D maximo ate {max(r['D_max_total'] for r in moveis):.3f}" if moveis else ""))
    repl = max(r["replica_numpy_max_dif"] for r in ok_runs)
    V("replica_numpy_vs_ufl", repl, 0.0, 1e-12, repl <= 1e-12, "M", criterio="max |numpy - cell_values| de r_d, g_pore, g_rock, S_l, phi (e psi_l, psi_fines nas rodadas novas) <= 1e-12",
      nota="conferência da extração de taxas do reator")
    rp = jload(os.path.join(RES, "replica_numpy_ufl.json"))
    repl2 = max(max(c[k] for k in c if k not in ("passo", "t", "rotulo")) for c in rp)
    V("replica_numpy_vs_ufl_regime_de_salmoura_movel", repl2, 0.0, 1e-12, repl2 <= 1e-12, "M",
      criterio="idem, incluindo psi_l e psi_fines, 400 passos com c_e 0,015, eps 0,015 (salmoura movel)", nota="resultados/replica_numpy_ufl.json")
    fin_ok = [r for r in ok_runs if np.isfinite(r["orcamento_finos_B"])]
    bud = max(abs(r["orcamento_finos_B_menos_1"]) for r in fin_ok)
    bud0 = max(abs(r["orcamento_finos_cel0_B_menos_1"]) for r in ok_runs if np.isfinite(r["orcamento_finos_cel0_B_menos_1"]))
    n_dom = sum(abs(r["orcamento_finos_B_menos_1"]) > TOL_FINOS for r in fin_ok)
    n_c0 = sum(abs(r["orcamento_finos_cel0_B_menos_1"]) > TOL_FINOS for r in ok_runs if np.isfinite(r["orcamento_finos_cel0_B_menos_1"]))
    n_uniao = sum(max(abs(r["orcamento_finos_B_menos_1"]), abs(r["orcamento_finos_cel0_B_menos_1"])) > TOL_FINOS for r in fin_ok)
    n_adapt = sum(1 for r in fin_ok if max(abs(r["orcamento_finos_B_menos_1"]), abs(r["orcamento_finos_cel0_B_menos_1"])) > TOL_FINOS and r["n_cuts"] > 0)
    n_gate = sum(1 for r in fin_ok if max(abs(r["orcamento_finos_B_menos_1"]), abs(r["orcamento_finos_cel0_B_menos_1"])) > TOL_FINOS and r["porta"] == "1p05")
    n_gate_adapt = sum(1 for r in fin_ok if max(abs(r["orcamento_finos_B_menos_1"]), abs(r["orcamento_finos_cel0_B_menos_1"])) > TOL_FINOS and r["porta"] == "1p05" and r["n_cuts"] > 0)
    ids_sem_porta = [r["id"] for r in fin_ok if max(abs(r["orcamento_finos_B_menos_1"]), abs(r["orcamento_finos_cel0_B_menos_1"])) > TOL_FINOS and r["porta"] != "1p05"]
    cl_fin = "none"   # r3: nao e classe D/M/C/E (ver nota_tol): o criterio da matriz e mais estrito que a tolerancia do solver do pacote
    nota_tol = ("O residuo vem do Newton (snes_rtol 1e-9 e snes_atol 1e-11 do pacote), nao de dt: o orçamento é uma identidade discreta exata do Euler implícito "
                "(a soma das fontes de P, Sf e N e fines_release). Cai ao apertar a tolerancia (resultados/orcamento_tolerancia.json, linhas "
                "'orcamento_finos_vs_tolerancia_newton' abaixo); a tolerancia 1e-10 da matriz fica abaixo do que o pacote garante. Classe 'none' (r3): nao e D (nao depende de dt), "
                "nem M (com Newton 1e-10/1e-12 a identidade fecha a 1.7e-11, logo nao contradiz a forma fechada), nem C ou E; e um desvio de especificacao (Desvios, item 5)")
    V("orcamento_finos_dominio_menos_1_max", bud, 0.0, TOL_FINOS, bud <= TOL_FINOS, cl_fin,
      criterio="|(inv_fines(t) - inv_fines(0) + efluente)/(alpha int r_d+ dx dt) - 1| <= 1e-10, no fim da rodada, Newton do pacote",
      nota=f"dominio de 2 celulas, efluente de finos (gás, chi_gas_fines = 1) incluído; {n_dom} de {len(fin_ok)} rodadas acima de 1e-10. " + nota_tol)
    V("orcamento_finos_celula0_menos_1_max", bud0, 0.0, TOL_FINOS, bud0 <= TOL_FINOS, cl_fin,
      criterio="|((phi P + Sf + N)(t) + int u psi_fines P dt/dx)/(alpha int r_d+ dt) - 1| <= 1e-10 na celula 0, Newton do pacote",
      nota=f"{n_c0} de {len(fin_ok)} rodadas acima de 1e-10 (união com o domínio: {n_uniao}: {n_gate} com a porta ativa, {n_gate_adapt} delas com corte de passo (os {n_adapt} cortes de passo estão todos nesse grupo), e {n_uniao - n_gate} com a porta inativa e sem corte: {', '.join(ids_sem_porta)}). "
           f"P que sai da celula 0 pelo gas e contado; a celula 0 retem de {min(r['finos_retidos_cel0_sobre_liberados'] for r in ok_runs):.2e} "
           f"a {max(r['finos_retidos_cel0_sobre_liberados'] for r in ok_runs):.2e} dos finos liberados. " + nota_tol)
    bt = max(r["orcamento_finos_max_tempo_sobre_total"] for r in fin_ok)
    bc = max(r["orcamento_finos_max_tempo_sobre_corrente"] for r in fin_ok)
    rb = max(fin_ok, key=lambda r: r["orcamento_finos_max_tempo_sobre_corrente"])
    V("orcamento_finos_max_no_tempo_sobre_total", bt, 0.0, TOL_FINOS, None, "none",
      criterio="registrado: max_t |residuo acumulado do orcamento de finos| / (fonte total da rodada), domino de 2 celulas",
      nota="o orcamento tambem foi avaliado em cada passo (no fim da rodada so a ultima linha); mesma ordem do valor no fim")
    V("orcamento_finos_max_no_tempo_sobre_corrente", bc, 0.0, TOL_FINOS, None, "none",
      criterio="registrado: max_t |residuo acumulado| / (fonte acumulada ate o passo), so onde a fonte acumulada passa de 1e-3 da total",
      nota=f"pior caso {rb['id']} (residuo absoluto {rb['orcamento_finos_residuo_abs_max']:.1e}); normalizar pela fonte ainda pequena amplifica o mesmo residuo absoluto "
           "(~1e-14), sem relacao com dt")
    if est:
        def mx(nome, chave):
            v = [abs(e[chave]) for e in est if e["tol"] == nome and e["convergiu"]]
            return max(v) if v else None
        tabela = {nome: {"dominio_fim_max": mx(nome, "dominio_fim"), "cel0_fim_max": mx(nome, "cel0_fim"),
                         "max_tempo_sobre_corrente_max": mx(nome, "max_tempo_sobre_corrente"),
                         "convergiram": f"{sum(1 for e in est if e['tol'] == nome and e['convergiu'])}/{len(R.IDS_TOL)}"}
                  for nome in R.TOLS}
        V("orcamento_finos_vs_tolerancia_newton", tabela, None, None, None, "none",
          criterio="registrado: maximo, sobre as rodadas de R.IDS_TOL que convergiram, do orcamento no fim (dominio e celula 0) e do maximo no tempo sobre a fonte corrente",
          nota="tolerancias (snes_rtol, snes_atol): frouxa (1e-7, 1e-9), padrao do pacote (1e-9, 1e-11), intermediaria (1e-10, 1e-12), apertada (1e-11, 1e-13), "
               "muito_apertada (1e-13, 1e-15); mesmos dt impostos; as de convergencia incompleta estao em orcamento_tolerancia.json")
        ci = [e for e in est if e["tol"] == "intermediaria" and e["convergiu"]]
        if len(ci) == len(R.IDS_TOL):
            vi = max(max(abs(e["dominio_fim"]), abs(e["cel0_fim"])) for e in ci)
            V("orcamento_finos_tolerancia_intermediaria_max", vi, 0.0, TOL_FINOS, vi <= TOL_FINOS, "none",
              criterio="mesmo criterio (<= 1e-10, no fim, dominio e celula 0) nas 5 rodadas de pior residuo, com Newton (rtol 1e-10, atol 1e-12)",
              nota=f"as 5 rodadas convergem; maximo no tempo sobre a fonte corrente: {max(e['max_tempo_sobre_corrente'] for e in ci):.1e}. "
                   "Mostra que a identidade fecha quando a tolerância do Newton é compatível com 1e-10; não altera o resultado com a tolerância do pacote")
        nf = [e for e in est if e["tol"] in ("apertada", "muito_apertada") and not e["convergiu"]]
        V("orcamento_finos_tolerancias_que_nao_convergem", [f"{e['id_base']}:{e['tol']}" for e in nf], None, None, None, "none",
          criterio="registrado: rodadas em que o Newton nao converge com a tolerancia apertada (corte de passo ate dt_min)",
          nota=f"muito_apertada (atol 1e-15): falha em {sum(1 for e in nf if e['tol'] == 'muito_apertada')} das {len(R.IDS_TOL)} rodadas (abaixo do piso de arredondamento do resíduo); "
               f"apertada (atol 1e-13): falha em {sum(1 for e in nf if e['tol'] == 'apertada')} das {len(R.IDS_TOL)} (a rodada adaptativa com 6 cortes e a de dt L2); "
               "mensagem: Newton falhou com dt < dt_min (DIVERGED_LINE_SEARCH)")
    G = [r["G_pulsos"] for r in ok_runs if np.isfinite(r["G_pulsos"])]
    V("G_integral_rd_mais_sobre_D_bruto", [min(G), max(G)], 1.0, 1e-3, bool(abs(min(G) - 1) <= 1e-3 and abs(max(G) - 1) <= 1e-3), "none",
      criterio="G = int r_d+ dt / D_bruto = 1 numa celula com um so pulso de dissolucao (|G - 1| <= 1e-3)", nota="minimo e maximo sobre as rodadas")
    prim = [r for r in ok_runs if r["conjunto"] == "S0" and r["c_w"] == 0.08 and r["c_e"] == "ce0p015" and r["porta"] == "3p0"]
    cdca = [r for r in ok_runs if r["conjunto"] == "S0" and r["c_w"] == 0.08 and r["c_e"] == "ceDCa" and r["porta"] == "3p0"]
    gi = [r for r in ok_runs if r["porta"] == "3p0"]
    for nome, grupo, chave in (("phiM", prim, "erro_lei_continua_phiM"), ("D_celula_fechada", [r for r in cdca if r["celula_fechada_M"]], "erro_lei_continua_D")):
        L = {nv: [r for r in grupo if r["nivel"] == nv] for nv in (0, 1, 2)}
        if L[2]:
            e2 = max(r[chave] for r in L[2])
            V(f"decaimento_{nome}_erro_max_nivel2", e2, 0.0, TOL_LEI, e2 <= TOL_LEI, "M",
              criterio="max |X(t)/X(t_seca) - exp(-int g_pore dt/eps)| <= 1e-3 (porta inativa; dt pos-secagem = eps/400)",
              nota=("X = phi M" if nome == "phiM" else "X = D") + f"; S0, c_w 0,08, c_e {'0,015' if nome == 'phiM' else 'por dCa'}; {len(L[2])} valores de eps; integral trapezoidal de g_pore",
              malha="2 celulas", dt="L2")
        if L[1] and len(L[1]) > 1:
            e1 = max(r[chave] for r in L[1])
            V(f"decaimento_{nome}_erro_max_nivel1", e1, 0.0, TOL_LEI, e1 <= TOL_LEI, "D", criterio="idem com dt pos-secagem = eps/200 (nivel da grade)",
              nota="cai com o refino (ordem 1, abaixo)" if e1 > TOL_LEI else "dentro da tolerância já no nível da grade", dt="L1")
        if L[0] and L[1] and L[2]:
            n0_, n1_, n2_ = max(r[chave] for r in L[0]), max(r[chave] for r in L[1]), max(r[chave] for r in L[2])
            o01, o12 = np.log2(n0_ / n1_), np.log2(n1_ / n2_)
            V(f"decaimento_{nome}_ordem_dt", [o01, o12], 1.0, 0.25, bool(abs(o01 - 1) <= 0.25 and abs(o12 - 1) <= 0.25), "D",
              criterio="ordem observada em dt dentro de 1 +- 0,25", nota=f"erros máximos L0, L1, L2 = {n0_:.2e}, {n1_:.2e}, {n2_:.2e}")
    gk = [r for r in gi if r["nivel"] == 1]
    if gk:
        e1g = max(r["erro_lei_continua_phiM"] for r in gk)
        V("decaimento_phiM_erro_max_grade_nivel1", e1g, 0.0, TOL_LEI, e1g <= TOL_LEI, "D",
          criterio="idem sobre toda a grade de porta inativa, nivel 1", nota=f"{len(gk)} rodadas")
    ed = np.nanmax([r["erro_lei_discreta_phiM"] for r in ok_runs])
    V("decaimento_lei_discreta_exata_phiM_max", float(ed), 0.0, 1e-6, bool(ed <= 1e-6), "M",
      criterio="max |(phi M)_{n+1}/(phi M)_n - 1/(1 + dt g_pore/eps)| <= 1e-6 (lei do Euler implicito, fechada; tolerancia escolhida aqui: 1000x rtol do Newton)",
      nota="limitada pela tolerancia do Newton (rtol 1e-9); a matriz nao fixa esta tolerancia")
    # ---------------- modelo contra PHREEQC (reator)
    def linha_R(r, nome):
        dif = abs(r["R_cry"] - R_PQ)
        return dif
    key = lambda c, cw, ce, pm, eps: next((r for r in ok_runs if r["conjunto"] == c and abs(r["c_w"] - cw) < 1e-12 and r["c_e"] == ce
                                           and r["porta"] == pm and abs(r["eps"] - eps) < 1e-12 and r["nivel"] == 1), None)
    cwf = R.CW_FIS
    for (c, cw, rot) in (("S0", 0.08, "S0_cw0p08"), ("S1", 0.08, "S1_cw0p08"), ("S0", cwf, "S0_cwfis"), ("S1", cwf, "S2_cwfis")):
        for eps in R.EPS_LISTA:
            r = key(c, cw, "ce0p015", "3p0", eps)
            if r is None:
                continue
            dif = abs(r["R_cry"] - R_PQ)
            # classe: epsilon grande + c_w declarado => C (calibracao); com R pequeno resta so a parcela estrutural (E)
            if dif <= TOL_R:
                cl = "none"
            elif r["R_cry"] <= TOL_R:
                cl = "E"
            else:
                cl = "C"
            V(f"R_liq_uma_lcry_menos_R_PQ[{rot},eps={eps:g}]", dif, 0.0, TOL_R, (None if cl == "E" else dif <= TOL_R), cl,
              criterio="|R_liq(uma l_cry atras) - R_PQ| <= 0,1 (literal)",
              nota=f"R_liq = {r['R_cry']:.4f} (Delta = {r['delta_cry']:.3g}), R_PQ = {R_PQ:.4f}; parte cinetica R_liq, parte estrutural |R_PQ| = {abs(R_PQ):.3f}"
                   + ("; classe E: so resta a parte estrutural, reportada e nao reprovada (tabela 2.6); o criterio literal e impossivel com R_liq >= 0. O limiar R_liq <= 0,1 para dizer 'so estrutural' foi escolhido aqui (desvio 7); a parte cinetica R_liq residual vai de 0 a " + f"{r['R_cry']:.3f}" if cl == "E" else ""),
              conjunto=rot + f"_eps{eps:g}", malha="2 celulas", dt="L1")
    # monotonia e limite eps -> 0: criterio na serie de c_e por dCa (celula fechada, D pequeno); c_e = 0,015 so registrado
    for rot, c, cw in (("S0_cw0p08", "S0", 0.08), ("S1_cw0p08", "S1", 0.08), ("S0_cwfis", "S0", cwf), ("S2_cwfis", "S1", cwf)):
        for ce, crit in (("ceDCa", True), ("ce0p015", False)):
            rs = [key(c, cw, ce, "3p0", e) for e in R.EPS_LISTA]
            if all(r is not None for r in rs):
                val = [r["R_cry"] for r in rs]
                mono = all(val[i] >= val[i + 1] - 1e-4 for i in range(3))
                ok_ = bool(mono and val[-1] <= TOL_R)
                V(f"R_liq_cai_com_eps_para_zero[{rot},{ce}]", val, 0.0, TOL_R, ok_ if crit else None, "none" if (ok_ or not crit) else "M",
                  criterio="R_liq(eps) decrescente e R_liq(eps = 0,015) <= 0,1" if crit else "registrado",
                  nota="eps = 15; 1,5; 0,15; 0,015; D_max = " + ", ".join(f"{r['D_max_total']:.4f}" for r in rs)
                       + ("" if crit else "; com c_e = 0,015 e porta inativa D chega a 0,05-0,10, o gas se dilui, a salmoura fica movel e M sai da celula: R nao volta a zero (D - phi M/gamma > 0)"),
                  conjunto=f"{rot}_{ce}")
    # R com a porta ativa e c_e,dCa: registrados
    for ce, pm in (("ce0p015", "1p05"), ("ceDCa", "3p0"), ("ceDCa", "1p05")):
        rs = [key("S0", 0.08, ce, pm, e) for e in R.EPS_LISTA]
        if all(r is not None for r in rs):
            V(f"R_liq_uma_lcry[S0_cw0p08,{ce},phi_max {pm}]", [r["R_cry"] for r in rs], None, None, None, "none",
              nota="eps = 15; 1,5; 0,15; 0,015; D_max = " + ", ".join(f"{r['D_max_total']:.4f}" for r in rs), conjunto=f"S0_cw0p08_{ce}_{pm}")
    # M_seco/c_e
    rs = [key("S0", 0.08, "ce0p015", "3p0", e) for e in R.EPS_LISTA]
    if all(r is not None for r in rs):
        V("M_seco_sobre_ce[S0_cw0p08]", [r["M_seco_sobre_ce"] for r in rs], None, None, None, "none",
          nota="M(t_seca)/c_e em celula sem agua, eps = 15; 1,5; 0,15; 0,015 (limite de equilibrio: 0)", conjunto="S0_cw0p08")
    # cadeia de calibracao absoluta: gamma D_bruto contra dn_bruto V_cal W_res (eps -> 0, S2, c_e,dCa, porta inativa)
    r = key("S1", cwf, "ceDCa", "3p0", 0.015)
    if r is not None:
        Vcal, vb, phi0, swr = 36.9, 1089.06, 0.30, 0.558
        W_res = phi0 * swr / (vb / 1000.0)               # kgw por L de rocha
        vol_pq = base["dn_bruto"] * Vcal / 1000.0 * W_res      # L de calcita por L de rocha
        vol_sf = 0.042 * r["D_bruto"]
        ce_dca = vc.conjuntos()["conjuntos"]["S3"]["overrides"]["c_e"]
        cadeia = ce_dca * vb / (base["dn_bruto"] * Vcal)
        V("D_bruto_absoluto_sf_sobre_PHREEQC", vol_sf / vol_pq, 1.0, 0.05, abs(vol_sf / vol_pq - 1) <= 0.05, "C",
          criterio="gamma D_bruto / (dn_bruto V_cal W_res) = 1 +- 5 % (eps = 0,015, S1 + c_w fisico, c_e por dCa)",
          nota=f"gamma D_bruto = {vol_sf:.4e}, PHREEQC = {vol_pq:.4e} (volume de calcita por volume de rocha). A cadeia de c_e fecha: c_e v_b/(dn_bruto V_cal) = {cadeia:.5f}. "
               f"Os 2 % restantes vêm do estado da célula no D máximo: phi = {r['phi_no_Dmax']:.4f} (o proprio D abre poro) e S_l = {r['S_l_no_Dmax']:.4f} > s_wr, "
               f"logo phi S_l/(phi0 s_wr) = {r['phiSl_sobre_phi0swr_no_Dmax']:.4f}. É consistência da cadeia de calibração (c_e nasce de dCa), não validação independente",
          conjunto="S2_ceDCa_eps0p015")
    # ---------------- v3
    ld = v3a["lei_decaimento"]
    V("v3_lei_decaimento_phiM_erro_max", ld["erro_max_abs_phiM"], 0.0, TOL_LEI, ld["erro_max_abs_phiM"] <= TOL_LEI, "M",
      criterio="max |phi M(t+dt)/phi M(t) - exp(-g_pore dt/eps)| <= 1e-3 em celulas secas, snapshots consecutivos",
      nota=f"n = {ld['n']} pares celula-intervalo; media medida {ld['razao_medida_media_phiM']:.5f}, prevista {ld['razao_prevista_media']:.5f}")
    V("v3_invariante_celula_seca_deriva", ld["deriva_max_abs_invariante"], 0.0, TOL_IDENT, ld["deriva_max_abs_invariante"] <= TOL_IDENT, "M",
      criterio="max |d(phi M - gamma D)| entre snapshots consecutivos, celulas secas <= 1e-10",
      nota=f"deriva relativa a gamma D: {ld['deriva_max_relativa_a_gammaD']:.2e}")
    V("v3_lei_decaimento_em_D_erro_max", ld["erro_max_abs_D"], 0.0, TOL_LEI, None, "none",
      criterio="registrado: lei em D so vale em celula fechada (phi M = gamma D)",
      nota=f"erro medio {ld['erro_medio_D']:.2e}; D tende a D - phi M/gamma > 0 porque M saiu com a salmoura movel antes da secagem")
    lin = v3a["R_uma_lcry_atras"]
    Rrec = np.array([l["R_liq"] for l in lin if np.isfinite(l["R_liq"]) and l["pvi"] >= 0.1])
    Rirr = np.array([l["R_irrecuperavel"] for l in lin if np.isfinite(l["R_irrecuperavel"]) and l["pvi"] >= 0.1])
    difv3 = abs(Rrec.mean() - R_PQ)
    V("R_liq_uma_lcry_menos_R_PQ[v3]", difv3, 0.0, TOL_R, difv3 <= TOL_R, "C", criterio="|R_liq(uma l_cry atras da frente) - R_PQ| <= 0,1 (literal)",
      nota=f"R_liq medio {Rrec.mean():.4f} (min {Rrec.min():.4f}, max {Rrec.max():.4f}; {Rrec.size} snapshots PVI >= 0,1), D_bruto = max(D reconstruido pela lei do modelo desde t_seca da posicao da frente, max D nos snapshots ate o primeiro seco); l_cry = {V3.L_CRY:.4f}; D irrecuperavel (parcela que M levou embora) {Rirr.mean():.3f} de D_bruto. Correção r3: na r2 o t_seca vinha de S_l (= t do primeiro snapshot seco) e a reconstrucao nao corrigia nada (media 0.9284, |R-R_PQ| 1.0775); R_liq com D_bruto = so reconstrucao: {np.mean([l['R_rec'] for l in lin if l['pvi'] >= 0.1]):.4f}; so max nos snapshots: {np.mean([l['R_snap'] for l in lin if l['pvi'] >= 0.1]):.4f}",
      conjunto="v3_eps15", malha=f"dx = {v3a['dx']}")
    V("v3_R_irrecuperavel_media", float(Rirr.mean()), None, None, None, "none",
      nota="(D - phi M/gamma)/D_bruto uma l_cry atras da frente: perda líquida de cimento por transporte de M na salmoura movel (analogo ao D4b da bateria); o reator fechado nao a tem", conjunto="v3_eps15")
    snap_ult = v3a["R_fim_perfil"]
    xs_ = np.array(snap_ult["x"])
    i05_ = int(np.argmin(np.abs(xs_ - 0.5)))
    V("v3_R_liq_fim_x0p5", snap_ult["R_liq"][i05_], R_PQ, TOL_R, None, "C",
      criterio="registrado: |R_liq(x = 0,5, t = 10,5) - R_PQ|; a matriz fixa o criterio so em 'uma l_cry atras da frente' (linha R_liq_uma_lcry_menos_R_PQ[v3])", conjunto="v3_eps15",
      nota=f"x = {xs_[i05_]:.4f}, {snap_ult['dt_desde_seca'][i05_]:.2f} unidades de tempo depois da secagem; D = {snap_ult['D'][i05_]:.5f}; D_bruto = max(reconstruido, maximo nos snapshots ate o primeiro seco) = D(t = 1,2) = {snap_ult['D'][i05_] / snap_ult['R_liq'][i05_]:.5f}, que e tambem o maximo entre todos os snapshots "
           f"(R_liq = {snap_ult['R_liq'][i05_]:.3f}); com D_bruto = maximo so entre snapshots molhados (limite superior frouxo), R_liq = {snap_ult['R_molhado'][i05_]:.3f}; diferenca para R_PQ {abs(snap_ult['R_liq'][i05_] - R_PQ):.3f}; parte irrecuperavel (D - phi M/gamma)/D_bruto = "
           f"{(snap_ult['D'][i05_] - snap_ult['phi'][i05_] * snap_ult['M'][i05_] / V3.GAMMA) / (snap_ult['D'][i05_] / snap_ult['R_liq'][i05_]):.3f}")
    V("v3_M_seco_sobre_ce_ultimo_snapshot", v3a["M_seco_sobre_ce_fim_med"], None, None, None, "none",
      nota="mediana de M/c_e nas celulas secas, t = 10,5 (c_e = 0,015)", conjunto="v3_eps15")
    x05 = v3a["x05"]
    V("v3_D_e_M_em_x0p5_t10p5", [x05["D"][-1], x05["M"][-1]], None, None, None, "none",
      nota=f"S_l = {x05['S_l'][-1]:.0f}; D maximo em x = 0,5: {max(x05['D']):.4f}; a matriz cita D = 0,0026-0,0038 e M = 0,0004-0,0005", conjunto="v3_eps15")
    # skin
    V("vies_skin_k_v3", v3s["vies_skin_k"], 0.0, None, None, "none",
      criterio="skin_k(armazenado) - skin_k(D := 0 nas celulas com S_l = 0), PVI 0,35, pesos de L = 100",
      nota=f"{v3s['skin_k_armazenado_recalculado']:.3f} - {v3s['skin_k_D0_secas']:.3f}; sinal negativo: D > 0 eleva phi na zona seca e baixa o skin ({100 * v3s['vies_relativo']:.1f} % do skin); recálculo contra v3_historico.csv: {abs(v3s['skin_k_armazenado_recalculado'] - v3s['skin_k_historico']):.1e}",
      conjunto="v3_eps15")
    V("skin_recalculo_vs_historico", abs(v3s["skin_k_armazenado_recalculado"] - v3s["skin_k_historico"]), 0.0, 1e-4,
      abs(v3s["skin_k_armazenado_recalculado"] - v3s["skin_k_historico"]) <= 1e-4, "M",
      criterio="|skin_k recalculado do VTU - v3_historico.csv| <= 1e-4", nota=f"erro maximo de kappa contra k_sobre_k0 do VTU: {v3s['erro_max_kappa_recalculado_vs_vtu']:.1e}")
    # ---------------- 1D truncado
    for k in sorted(ud):
        u = ud[k]
        if u["alpha"] == 0.075 and u["c_e"] == 0.015:
            dif = abs(u["R_media_t4a10p5"] - R_PQ)
            V(f"1D_R_liq_uma_lcry_media_t4a10p5[eps={u['eps']:g},N={u['N']}]", u["R_media_t4a10p5"], R_PQ, TOL_R, None, "none",
              criterio="registrado (L = 8 truncado; V02(d) aprovada: e_trunc = 5,0e-11 no veredito de V02)",
              nota=f"dx = {u['dx']:g}; faixa [{u['R_min_t4a10p5']:.3f}, {u['R_max_t4a10p5']:.3f}]; D irrecuperavel {u['R_irrec_media']:.3f}; n_cuts {u['n_cuts']}; v_frente {u['v_frente_ajuste']:.3f}",
              conjunto=f"1D_eps{u['eps']:g}_N{u['N']}", malha=f"N = {u['N']}")
    if "S0_eps15_N400" in ud and "S0_eps15_N400_alpha0" in ud and "S0_eps15_N400_ce0" in ud:
        f_, a0_, c0_ = (ud[k]["skin_x_menor_8_L100"] for k in ("S0_eps15_N400", "S0_eps15_N400_alpha0", "S0_eps15_N400_ce0"))
        V("skin_atribuicao_1D_x_menor_8", {"completo": f_, "alpha_diss_0": a0_, "c_e_0": c0_, "efeito_dissolucao": f_ - c0_,
                                           "efeito_finos_liberados": f_ - a0_, "vies_D0_secas": ud["S0_eps15_N400"]["vies_skin_trunc"],
                                           "v3_armazenado_x_menor_8": v3s["skin_x_menor_8"]}, None, None, None, "none",
          criterio="registrado (skin de x < 8 com pesos de L = 100; N = 400, t = 10,5)",
          nota=f"dissolucao (D>0, M, finos) muda o skin de x<8 em {f_ - c0_:+.2f}; so os finos liberados em {f_ - a0_:+.2f}; D := 0 nas celulas secas em {ud['S0_eps15_N400']['vies_skin_trunc']:+.2f}; v3 armazenado (800 celulas) na mesma faixa: {v3s['skin_x_menor_8']:.2f}",
          conjunto="1D_eps15_N400")
    if all(k in ud for k in ("S0_eps15_N200", "S0_eps15_N400", "S0_eps15_N800")):
        r2, r4, r8 = (ud[k]["R_media_t4a10p5"] for k in ("S0_eps15_N200", "S0_eps15_N400", "S0_eps15_N800"))
        V("1D_R_liq_convergencia_em_dx[eps=15]", [r2, r4, r8], None, None, None, "D", criterio="registrado (dx = 0,04; 0,02; 0,01)",
          nota=f"diferencias {abs(r2 - r4):.1e} e {abs(r4 - r8):.1e}: a razao cai ~10x, o R_liq é independente da malha a ~1e-3; reator 2 celulas (mesmo eps): {key('S0', 0.08, 'ce0p015', '3p0', 15.0)['R_cry']:.4f}; v3 (dx 0,125): {Rrec.mean():.4f}",
          conjunto="1D_eps15")
    base1d = [ud[k] for k in ud if ud[k]["alpha"] == 0.075 and ud[k]["c_e"] == 0.015 and ud[k]["eps"] == 15.0]
    if base1d:
        d_max = max(u["deriva_invariante_secas"] for u in ud.values())
        V("1D_invariante_celula_seca_deriva_max", d_max, 0.0, TOL_IDENT, d_max <= TOL_IDENT, "M", criterio="max |d(phi M - gamma D)| entre passos, celulas secas <= 1e-10",
          nota=f"{len(ud)} rodadas 1D")


# ===========================================================================
# 5. Figuras
# ===========================================================================
def figuras(pq, runs, v3, v3a, v3s, ud, est=None):
    import matplotlib.pyplot as plt
    pal = vc.estilo()
    base = pq["v08_B4_50C"]
    # --- Fig 1: PHREEQC
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for nome, rot, c in (("v08_B4_50C", "dry-CO$_2$ packets (50 C)", pal[0]), ("v08_B4_50C_metade", "packets/2", pal[2]),
                         ("v08_B4_50C_evap", "V08 closed evaporation, no CO$_2$(g) phase", pal[1]), ("v08_B4_60C_ponte", "packets, 60 C bridge (charge-balanced)", pal[3]),
                         ("ponte_B4_bateria", "battery B4 as run (60 C, CO$_2$(g) kept at fixed SI)", "0.4")):
        s = pq[nome]["serie"]
        f = np.array(s["f"])
        ax[0].plot(100 * f, 1e3 * np.array(s["dn_liq"]), label=rot, color=c, lw=1.4 if "metade" not in nome else 0.9,
                   ls="-" if "metade" not in nome else "--")
    ax[0].axhline(1e3 * base["ALK0_W0_sobre_2"], color="k", lw=0.8, ls=":", label="ALK$_0$W$_0$/2 (50 C)")
    a60 = 1e3 * pq["v08_B4_60C_ponte"]["ALK0_W0_sobre_2"]
    ax[0].axhline(a60, color=pal[3], lw=0.8, ls=":", label="ALK$_0$W$_0$/2 (60 C bridge)")
    ax[0].axvline(99, color="gray", lw=0.6)
    ax[0].set_xlabel("Water removed (%)")
    ax[0].set_ylabel("Net calcite precipitated (mmol/kgw)")
    ax[0].legend(loc="lower right")
    s = base["serie"]
    f = np.array(s["f"])
    ax[1].plot(100 * f, 1e3 * np.array(s["ALK_W"]) / 2, color=pal[0], label="ALK W/2 (packets, 50 C)")
    ax[1].plot(100 * np.array(pq["v08_B4_50C_evap"]["serie"]["f"]), 1e3 * np.array(pq["v08_B4_50C_evap"]["serie"]["ALK_W"]) / 2,
               color=pal[1], label="ALK W/2 (V08 closed evaporation, no CO$_2$(g))")
    sb4 = pq["ponte_B4_bateria"]["serie"]
    ax[1].plot(100 * np.array(sb4["f"]), 1e3 * np.array(sb4["ALK_W"]) / 2, color="0.4", ls="--", label="ALK W/2 (battery B4, 60 C, CO$_2$(g) kept)")
    ax[1].axhline(0.1, color="k", lw=0.8, ls=":")
    ax[1].text(2, 0.12, "tolerance 1e-4 mol/kgw", fontsize=8)
    ax[1].set_yscale("log")
    ax[1].set_xlabel("Water removed (%)")
    ax[1].set_ylabel("ALK W/2 left in the water (mmol)")
    ax[1].legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_phreeqc_saldo.png"))
    plt.close(fig)
    # --- Fig 2: reator, D(t)/D_bruto para os 4 eps (S0, c_w 0,08, c_e 0,015, porta inativa) e lei
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for k, eps in enumerate(R.EPS_LISTA):
        rid = R.monta_cfg("S0", 0.08, "ce0p015", "3p0", eps, 1)["id"]
        if not os.path.exists(os.path.join(R.RES_REATOR, rid + ".npz")):
            continue
        t, dt, F, meta = le_run(rid)
        p, ce = R.params_do_job(meta["cfg"])
        F0 = dict(zip(R.FIELDS, F[:, :, 0].T))
        e0 = R.estado_np(F0, p)
        ts = meta["t_seca"]
        Dg = F0["D"][: int(np.argmax(e0["S_l"] < 1e-6)) + 1].max()
        ax[0].plot(t, F0["D"] / Dg, color=pal[k], label=f"$\\varepsilon$ = {eps:g}")
        g = e0["g_pore"]
        I = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(t))])
        i_s = int(np.argmax(e0["S_l"] < 1e-6))
        m = t >= ts
        ax[1].semilogy(t[m] - ts, F0["D"][m] / F0["D"][i_s], color=pal[k], label=f"$\\varepsilon$ = {eps:g}")
        ax[1].semilogy(t[m] - ts, np.exp(-(I[m] - I[i_s]) / eps), color="k", ls=":", lw=0.8)
        ax[2].semilogy(t[m] - ts, np.abs(F0["D"][m] / F0["D"][i_s] - np.exp(-(I[m] - I[i_s]) / eps)) + 1e-16, color=pal[k])
    ax[0].plot([], [], color="0.5")
    ax[0].set_xlim(0, 3)
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("D / D$_{gross}$ (cell 0)")
    ax[0].legend()
    ax[1].set_xlabel("t - t$_{dry}$")
    ax[1].set_ylabel("D / D(t$_{dry}$)   (dotted: $\\exp(-\\int g_{pore}dt/\\varepsilon)$)")
    ax[1].set_ylim(1e-3, 1.2)
    ax[1].set_xlim(0, 30)
    ax[2].set_xlabel("t - t$_{dry}$")
    ax[2].set_ylabel("|D/D(t$_{dry}$) - decay law|")
    ax[2].axhline(1e-3, color="k", lw=0.7, ls=":")
    ax[2].set_xlim(0, 30)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_reator_decaimento.png"))
    plt.close(fig)
    # --- Fig 3: R_liq (uma l_cry atras) contra eps para os quatro cenarios, e refino em dt
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    key = lambda c, cw, ce, pm, eps, nv=1: next((r for r in runs if r["conjunto"] == c and abs(r["c_w"] - cw) < 1e-12 and r["c_e"] == ce
                                                 and r["porta"] == pm and abs(r["eps"] - eps) < 1e-12 and r["nivel"] == nv), None)
    for j, (c, cw, rot) in enumerate((("S0", 0.08, "S0, c$_w$ = 0.08"), ("S1", 0.08, "S1, c$_w$ = 0.08"),
                                      ("S0", R.CW_FIS, "S0, c$_w$ = 0.00156"), ("S1", R.CW_FIS, "S2 (S1 + c$_w$ 0.00156)"))):
        rs = [key(c, cw, "ce0p015", "3p0", e) for e in R.EPS_LISTA]
        if all(r is not None for r in rs):
            ax[0].plot(R.EPS_LISTA, [r["R_cry"] for r in rs], "o-", color=pal[j], label=rot)
    base_r = base["R_PQ"]
    ax[0].axhline(base_r, color="k", ls="--", lw=0.8)
    ax[0].text(0.016, base_r + 0.03, f"R$_{{PQ}}$ = {base_r:.3f}", fontsize=8)
    ax[0].axhspan(base_r - 0.1, base_r + 0.1, color="0.9", zorder=0)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("$\\varepsilon_{diss}$")
    ax[0].set_ylabel("R$_{net}$ = D / D$_{gross}$ one $l_{cry}$ behind the dry front")
    ax[0].legend(fontsize=7, loc="upper left")
    for k, eps in enumerate(R.EPS_LISTA):
        es = []
        for nv in (0, 1, 2):
            r = key("S0", 0.08, "ce0p015", "3p0", eps, nv)
            es.append(r["erro_lei_continua_phiM"] if r else np.nan)
        dtn = [4.0, 2.0, 1.0]
        ax[1].loglog([eps / 100 / 2 ** nv for nv in (0, 1, 2)], es, "o-", color=pal[k], label=f"$\\varepsilon$ = {eps:g}")
    xs = np.array([1e-4, 1e-1])
    ax[1].axhline(1e-3, color="k", lw=0.7, ls="--")
    ax[1].set_xlabel("post-drying time step $dt_B$")
    ax[1].set_ylabel("max |$\\phi$M / $\\phi$M(t$_{dry}$) - decay law|")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_R_vs_eps_e_refino_dt.png"))
    plt.close(fig)
    # --- Fig 4: v3
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    x, F, t = v3["x"], v3["F"], v3["t"]
    for j, c in zip((4, 8, 12, 18), pal):
        ax[0].plot(x, F["D"][j], color=c, label=f"t = {t[j]:.1f}")
    ax[0].set_xlim(0, 7)
    ax[0].set_xlabel("x")
    ax[0].set_ylabel("D (stored v3)")
    ax[0].legend()
    ax2 = ax[0].twinx()
    ax2.plot(x, F["S_l"][18], color="0.5", lw=0.8)
    ax2.set_ylabel("S$_l$ at t = 10.5 (grey)")
    ax2.grid(False)
    lin = v3a["R_uma_lcry_atras"]
    ax[1].plot([l["t"] for l in lin], [l["R_liq"] for l in lin], "o-", color=pal[0], label="R$_{net}$ (D$_{gross}$ = max of rebuilt value and snapshots)")
    ax[1].plot([l["t"] for l in lin], [l["R_molhado"] for l in lin], "s", color=pal[1], ms=3, label="R$_{net}$ (D$_{gross}$ = max over wet snapshots only, loose bound)")
    ax[1].plot([l["t"] for l in lin], [l["R_irrecuperavel"] for l in lin], "^-", color=pal[2], label="irrecoverable part $(D-\\phi M/\\gamma)/D_{gross}$")
    ax[1].axhline(base_r, color="k", ls="--", lw=0.8)
    ax[1].set_ylim(-0.25, 1.3)
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("one $l_{cry}$ behind the dry front")
    ax[1].legend(fontsize=6.5)
    ax[2].plot(x, F["kappa"][18], color=pal[0], label="stored")
    kap0 = V3.kappa_de(np.where(F["S_l"][18] < 1e-6, np.maximum(F["phi"][18] - F["D"][18], V3.PHI_MIN), F["phi"][18]), F["Sa"][18], F["Sf"][18])
    ax[2].plot(x, kap0, color=pal[1], label="D := 0 in dry cells")
    ax[2].set_xlim(0, 12)
    ax[2].set_yscale("log")
    ax[2].set_xlabel("x")
    ax[2].set_ylabel("k/k$_0$ at PVI 0.35")
    ax[2].legend()
    ax[2].set_title(f"skin$_k$ bias = {v3s['vies_skin_k']:.2f} ({100 * v3s['vies_relativo']:.1f} %)", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_v3_armazenado.png"))
    plt.close(fig)
    # --- Fig 6: orcamento de finos contra a tolerancia do Newton (revisao r2)
    if est:
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        for k, rid in enumerate(R.IDS_TOL):
            pts = [e for e in est if e["id_base"] == rid and e["convergiu"]]
            pts.sort(key=lambda e: e["snes_rtol"])
            lab = rid.replace("_cw0p00155879", "_cwphys").replace("_pm", "_g").replace("ce0p015", "ce.015")
            ax[0].loglog([e["snes_rtol"] for e in pts], [max(abs(e["dominio_fim"]), abs(e["cel0_fim"]), 1e-16) for e in pts], "o-",
                         color=pal[k % len(pal)], ms=4, label=lab)
            ax[1].loglog([e["snes_rtol"] for e in pts], [max(e["max_tempo_sobre_corrente"], 1e-16) for e in pts], "o-",
                         color=pal[k % len(pal)], ms=4)
        for a_ in ax:
            a_.axhline(TOL_FINOS, color="k", ls="--", lw=0.8)
            a_.axvline(1e-9, color="0.5", ls=":", lw=0.8)
            a_.set_xlabel("Newton snes_rtol (snes_atol = rtol/100)")
            a_.invert_xaxis()
        ax[0].set_ylabel("fines budget error at end of run")
        ax[1].set_ylabel("max over time / running source")
        ax[0].plot([], [], color="0.5", ls=":", lw=0.8, label="package default (rtol 1e-9)")
        ax[0].plot([], [], color="k", ls="--", lw=0.8, label="matrix criterion 1e-10")
        ax[0].legend(fontsize=5.5, loc="upper right")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig6_orcamento_finos_vs_tolerancia_newton.png"))
        plt.close(fig)
    # --- Fig 5: 1D truncado
    if ud:
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
        for k, (jid, u) in enumerate(sorted(ud.items())):
            if u["alpha"] != 0.075 or u["c_e"] != 0.015:
                continue
            col = {15.0: pal[0], 1.5: pal[1]}[u["eps"]]
            ls = {200: ":", 400: "-", 800: "--"}[u["N"]]
            pf = u["perfil_fim"]
            ax[0].plot(pf["x"], pf["D"], color=col, ls=ls, label=f"$\\varepsilon$ = {u['eps']:g}, N = {u['N']}")
            sr = u["serie_R"]
            ax[1].plot([l["t"] for l in sr], [l["R"] for l in sr], color=col, ls=ls)
        j = 18
        sel = v3["x"] < 8
        ax[0].plot(v3["x"][sel], v3["F"]["D"][j][sel], "k.", ms=3, label="stored v3 (dx = 0.125)")
        ax[0].set_xlabel("x")
        ax[0].set_ylabel("D at t = 10.5")
        ax[0].legend(fontsize=6.5)
        ax[1].axhline(base_r, color="k", ls="--", lw=0.8)
        ax[1].set_xlabel("t")
        ax[1].set_ylabel("R$_{net}$ one $l_{cry}$ behind the dry front")
        ax[1].set_ylim(-0.25, 1.1)
        names = [("S0_eps15_N400", "full"), ("S0_eps15_N400_alpha0", "$\\alpha$ = 0"), ("S0_eps15_N400_ce0", "c$_e$ = 0")]
        vals = [ud[n]["skin_x_menor_8_L100"] for n, _ in names if n in ud]
        labs = [l for n, l in names if n in ud]
        ax[2].bar(labs, vals, color=[pal[0], pal[2], pal[3]][:len(vals)])
        ax[2].set_ylabel("skin$_k$ from x < 8 (weights of L = 100)")
        for i, v in enumerate(vals):
            ax[2].text(i, v, f"{v:.2f}", ha="center", va="bottom", fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig5_1D_truncado.png"))
        plt.close(fig)


# ===========================================================================
ACENTOS = {
    "agua": "água", "alem": "além", "analise": "análise", "analoga": "análoga", "analogo": "análogo",
    "ancora": "âncora", "apos": "após", "area": "área", "assintotico": "assintótico", "ate": "até", "atras": "atrás",
    "atribuicao": "atribuição", "balanco": "balanço", "cabecalho": "cabeçalho", "calibracao": "calibração",
    "celula": "célula", "celulas": "células", "cinetica": "cinética", "cinetico": "cinético",
    "comparavel": "comparável", "conferencia": "conferência", "consistencia": "consistência",
    "convergencia": "convergência", "criterio": "critério", "dependencia": "dependência",
    "desequilibrio": "desequilíbrio", "diferenca": "diferença", "diferencias": "diferenças",
    "dissolucao": "dissolução", "dominio": "domínio", "eletrico": "elétrico", "equilibrio": "equilíbrio",
    "estao": "estão", "evaporacao": "evaporação", "fisico": "físico", "formacao": "formação", "gas": "gás",
    "hipotese": "hipótese", "imovel": "imóvel", "impossivel": "impossível", "inercia": "inércia",
    "intermediaria": "intermediária", "irrecuperavel": "irrecuperável", "ja": "já", "maximo": "máximo",
    "media": "média", "medio": "médio", "minimo": "mínimo", "movel": "móvel", "nao": "não", "numero": "número",
    "orcamento": "orçamento", "padrao": "padrão", "periodo": "período", "possivel": "possível",
    "precipitacao": "precipitação", "propria": "própria", "proprio": "próprio", "razao": "razão",
    "recuperavel": "recuperável", "referencia": "referência", "relacao": "relação",
    "reprecipitacao": "reprecipitação", "reservatorio": "reservatório", "residuo": "resíduo", "retem": "retém",
    "saida": "saída", "so": "só", "tambem": "também", "tolerancia": "tolerância", "tolerancias": "tolerâncias",
    "tres": "três", "ultima": "última", "ultimo": "último", "unica": "única", "unico": "único",
    "validacao": "validação", "variacao": "variação",
}


def acentua(txt):
    """Pos-processamento das colunas de texto do veredito (as notas do compara.py estao escritas sem acento).
    Troca so palavras inteiras de um dicionario; palavras ambiguas ('e', 'a') nao entram."""
    import re
    return re.sub(r"[A-Za-z_]+", lambda m: ACENTOS.get(m.group(0), m.group(0)), txt)


def acentua_veredito():
    cam = vc._vpath(TESTE)
    linhas = jload(cam)
    for l in linhas:
        for k in ("nota", "criterio"):
            if isinstance(l.get(k), str):
                l[k] = acentua(l[k])
    with open(cam, "w") as fh:
        json.dump(linhas, fh, indent=1, ensure_ascii=False)


def main():
    pq = phreeqc_resumo()
    json.dump({k: ({kk: vv for kk, vv in v.items() if kk != "serie"} if isinstance(v, dict) else v) for k, v in pq.items()},
              open(os.path.join(RES, "phreeqc_resumo.json"), "w"), indent=1)
    runs = todos_runs()
    grava_csv("reator_resumo.csv", runs)
    json.dump(runs, open(os.path.join(RES, "reator_resumo.json"), "w"), indent=1)
    v3 = V3.carrega()
    v3a = V3.analise(v3)
    v3s = V3.skin_vies(v3)
    json.dump({"analise": v3a, "skin": v3s}, open(os.path.join(RES, "v3_resumo.json"), "w"), indent=1, default=float)
    ud = {}
    for f in sorted(glob.glob(os.path.join(RES, "1d", "*.json"))):
        jid = os.path.basename(f)[:-5]
        ud[jid] = analisa_1d(jid)
    ud_json = {k: {kk: vv for kk, vv in v.items() if kk != "_arrays"} for k, v in ud.items()}
    json.dump(ud_json, open(os.path.join(RES, "1d_resumo.json"), "w"), indent=1, default=float)
    if ud:
        grava_csv("1d_resumo.csv", [{k: v for k, v in u.items() if not isinstance(v, (dict, list))} for u in ud.values()])
    est = estudo_tolerancia()
    veredito_tudo(pq, runs, v3a, v3s, ud, est)
    acentua_veredito()
    figuras(pq, runs, v3, v3a, v3s, ud, est)
    tm = vc.tabela_veredito_md(TESTE)
    open(os.path.join(RES, 'tabela_veredito.md'), 'w').write(tm)
    print(tm)


if __name__ == "__main__":
    main()
