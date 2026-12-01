# -*- coding: utf-8 -*-
"""V07 - definicao exata das metricas por rodada (usada por compara.py). Sem Firedrake.

Notacao (celula 0): S_l0 = s_wr; f_V = 1 - S_l/S_l0; X = (phi A + Sa)/(phi0 S_l0); G = u t/(phi0 dx S_l0);
f_W = 1 - w/w0 com w = phi (S_l (1 - chi) - Y) (agua liquida);
formas fechadas: f*_V = 1 - omega_r/c_s; teto = phi0 s_wr omega_r; G_eq = [(1-c_w)(1-omega_r) - c_g]/c_w;
G_fant = (1 - c_w - c_g)/c_w; beta = (G_seco - G_eq)/(G_fant - G_eq).
"""
import gzip
import json
import math
import os

import numpy as np

import casos as CS

SERIES = os.path.join(CS.RES, "series")


def carrega(cid, sufixo=""):
    d = np.genfromtxt(os.path.join(SERIES, cid + sufixo + ".csv.gz"), delimiter=",", names=True)
    meta = json.load(open(os.path.join(SERIES, cid + sufixo + ".json")))
    return meta, {k: np.atleast_1d(d[k]) for k in d.dtype.names}


def formas_fechadas(c):
    cw, cg, cs, om = c["c_w"], c["c_g"], c["c_s"], c["omega_r"]
    return {"f_star": 1.0 - om / cs, "teto": CS.PHI0 * CS.S_WR * om,
            "G_eq": ((1 - cw) * (1 - om) - cg) / cw, "G_fant": (1 - cw - cg) / cw}


def x_equilibrio(c, t, S_l0=CS.S_WR):
    """X em tau -> 0 (relaxacao instantanea) em funcao do tempo, forma fechada exata do esquema discreto:
    C(t) = C0 + c_w u t/(phi0 dx) enquanto w_g = c_w e phi = phi0; antes do inicio S_l = (1 - c_w - C)/a;
    depois Y = c_s S_l e A = Y0 - c_s S_l: S_l = [(1 - Y0)(1 - c_w) - C]/[a - c_s (1 - c_w)]."""
    cw, cg, cs, om = c["c_w"], c["c_g"], c["c_s"], c["omega_r"]
    a = 1.0 - cw - cg
    Y0 = om * S_l0
    C0 = cg + (1.0 - S_l0) * a
    C = C0 + cw * CS.U * t / (CS.PHI0 * CS.DX)
    S_pre = ((1.0 - cw) - C) / a
    S_post = ((1.0 - Y0) * (1.0 - cw) - C) / (a - cs * (1.0 - cw))
    S = np.where(S_pre > Y0 / cs, S_pre, S_post)
    X = np.where(S_pre > Y0 / cs, 0.0, (Y0 - cs * S_post) / S_l0)
    return np.maximum(S, 0.0), np.maximum(X, 0.0)


def cruza_cresc(x, y, alvo):
    """x onde y cruza `alvo` pela primeira vez (interpolacao linear); nan se nao cruza."""
    idx = np.where(np.diff(np.sign(y - alvo)) != 0)[0]
    if idx.size == 0:
        return float("nan")
    i = int(idx[0])
    if y[i + 1] == y[i]:
        return float(x[i])
    return float(x[i] + (alvo - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))


def metricas(c, meta, D):
    cw, cg, cs, om = c["c_w"], c["c_g"], c["c_s"], c["omega_r"]
    t = D["t"]
    S_l0 = D["S_l"][0]
    G = CS.U * t / (CS.PHI0 * CS.DX * S_l0)
    f_V = 1.0 - D["S_l"] / S_l0
    X = (D["phi"] * D["A"] + D["Sa"]) / (CS.PHI0 * S_l0)
    ff = formas_fechadas(c)
    m = {"dt_sobre_tau": meta["dt"] / c["tau"], "dt0_sobre_tau": c["dt0"] / c["tau"], "id": c["id"], "conjunto": c["conjunto"], "cg_tipo": c["cg_tipo"], "om_tipo": c["om_tipo"],
         "cw_nome": c["cw_nome"], "tau": c["tau"], "nivel_dt": c["nivel_dt"], "dt": meta["dt"], "c_w": cw,
         "c_g": cg, "c_s": cs, "omega_r": om, "n_steps": meta["n_steps"], "n_cuts": meta["n_cuts"],
         "completo": meta["completo"], "tempo_s": meta["tempo_s"],
         "G_eq": ff["G_eq"], "G_fant": ff["G_fant"], "f_star": ff["f_star"], "teto": ff["teto"],
         "checagem_snapshot_max": meta["checagem_snapshot_max"]}
    # --- inicio da cristalizacao ---
    # cry > 1e-12 (e nao > 0): quando f* cai exatamente numa fronteira da grade de passos (c_g = 0), o sinal de
    # Psi ~ 1e-17 e ruido de arredondamento; acima do inicio cry vale >= 1e-6
    CRY_MIN = 1e-12
    i_on = int(np.argmax(D["cry"] > CRY_MIN)) if np.any(D["cry"] > CRY_MIN) else -1
    m["i_on"] = i_on
    m["i_on_cry0"] = int(np.argmax(D["cry"] > 0)) if np.any(D["cry"] > 0) else -1      # criterio literal da matriz (cry > 0)
    # f* sobre um no da grade de passos? Antes do inicio f_V avanca dt c_w u/(a phi0 dx S_l0) por passo (exato com phi = phi0,
    # w_g = c_w); se f*/passo e inteiro, f_V(n*) = f* e a cristalizacao comeca no passo seguinte (rodada 3, auditoria r2)
    passo_fV = meta["dt"] * cw * CS.U / ((1.0 - cw - cg) * CS.PHI0 * CS.DX * S_l0)
    m["passo_fV"] = float(passo_fV)
    m["f_star_em_passos"] = float(ff["f_star"] / passo_fV)
    m["f_star_na_grade"] = bool(abs(m["f_star_em_passos"] - round(m["f_star_em_passos"])) < 1e-6)
    m["deslocado"] = bool(c.get("deslocado", False))
    # posicao de f* dentro do passo, eps = f*/passo - floor(f*/passo), com eps = 0 sobre um no (tolerancia 1e-6); rodada 3 (auditoria r3, 2.1)
    fe = m["f_star_em_passos"]
    eps_ = fe - math.floor(fe)
    m["eps_fstar"] = 0.0 if (eps_ < 1e-6 or eps_ > 1.0 - 1e-6) else float(eps_)
    a_k = 1.0 - cw - cg
    K_ = a_k / (a_k - cs * (1.0 - cw))                       # fator de aceleracao no passo do inicio (equilibrio dentro do passo)
    r_ = meta["dt"] / c["tau"]
    m["K_aceleracao"] = float(K_)
    # Euler implicito no passo do inicio: Psi_novo = Psi_sem_cristal/(1 + r/K) e o cristal formado reduz S_l a mais;
    # resulta razao = (1 - eps) R0(r), R0 = K (1 + r)/(K + r), r = dt/tau (deducao no LEIAME, secao 6.1)
    m["R0_fechado"] = float(K_ * (1.0 + r_) / (K_ + r_))
    m["razao_fechada"] = float((1.0 - m["eps_fstar"]) * m["R0_fechado"])
    # cortes de passo antes do inicio (passo registrado < dt fixo)
    if i_on > 0:
        m["cortes_antes_inicio"] = int(np.sum(D["dt"][1:i_on + 1] < meta["dt"] * (1.0 - 1e-9)))
    if i_on > 5:
        m["f_on"] = float(f_V[i_on])
        m["d_fstar_code"] = abs(m["f_on"] - ff["f_star"])
        m["bound_df_dt_dt"] = float((f_V[i_on - 1] - f_V[i_on - 6]) / 5.0)       # |df_V/dt| dt antes do inicio
        m["t_on"] = float(t[i_on])
        m["d_over_bound"] = m["d_fstar_code"] / m["bound_df_dt_dt"]
        m["razao_fechada_dev"] = abs(m["d_over_bound"] / m["razao_fechada"] - 1.0)
        m["razao_sobre_K"] = m["d_over_bound"] / K_
        m["sinal_d"] = float(m["f_on"] - ff["f_star"])
    # --- secagem ---
    i_dry = int(np.argmax(D["S_l"] < 1e-9)) if np.any(D["S_l"] < 1e-9) else -1
    m["i_dry"] = i_dry
    if i_dry > 0:
        m["t_dry"] = float(t[i_dry])
        m["G_seco"] = float(G[i_dry])
        z = D["z"]
        zc = 1.0 - cw
        th = (zc - z[i_dry - 1]) / (z[i_dry] - z[i_dry - 1])
        th = min(max(th, 0.0), 1.0)
        m["G_seco_interp"] = float(G[i_dry - 1] + th * (G[i_dry] - G[i_dry - 1]))
        den = ff["G_fant"] - ff["G_eq"]
        m["beta"] = (m["G_seco"] - ff["G_eq"]) / den
        m["beta_interp"] = (m["G_seco_interp"] - ff["G_eq"]) / den
        m["dG_rel_Geq"] = m["G_seco"] / ff["G_eq"] - 1.0
        m["dG_rel_Geq_interp"] = m["G_seco_interp"] / ff["G_eq"] - 1.0
        m["Y_fantasma"] = float(D["Y"][i_dry])
        m["A_seca"] = float(D["A"][i_dry])
        m["Sa_seca"] = float(D["Sa"][i_dry])
        m["phi_seca"] = float(D["phi"][i_dry])
        m["z_seca"] = float(z[i_dry])
        # identidade do balanco de CO2: phi C - phi0 C0 = (u/dx) soma dt w_g
        res = D["phi"] * D["C"] - D["phi"][0] * D["C"][0] - D["out_w"]
        m["bal_CO2_max"] = float(np.max(np.abs(res)))
        # estado no cruzamento interpolado (z = 1 - c_w)
        for nome in ("Y", "A", "Sa", "phi"):
            m[nome + "_x"] = float(D[nome][i_dry - 1] + th * (D[nome][i_dry] - D[nome][i_dry - 1]))
        m["G_excesso_medido_interp"] = m["G_seco_interp"] - ff["G_eq"]
        # volume fantasma phi_x Y_x / phi0: pelo balanco de CO2 e de sal, G_x - G_eq = (1 - c_w)(phi_x/phi0) Y_x/(c_w S_l0) exato em z = 1 - c_w
        m["G_excesso_previsto_interp"] = (1.0 - cw) * (m["phi_x"] / CS.PHI0) * m["Y_x"] / (cw * S_l0)
        # excesso de gas previsto pelo Y que ainda esta dissolvido quando S_l chega a 0 (Sa = 0 aproximado)
        m["G_excesso_previsto"] = (1.0 - cw) * m["Y_fantasma"] / (cw * S_l0)
        m["G_excesso_medido"] = m["G_seco"] - ff["G_eq"]
        # mesma identidade sem interpolar o cruzamento: G_seco quantizado e o estado do primeiro passo seco
        m["G_excesso_previsto_quant"] = (1.0 - cw) * (m["phi_seca"] / CS.PHI0) * m["Y_fantasma"] / (cw * S_l0)
        j5 = int(np.argmax(t >= t[i_dry] + 5.0 * c["tau"]))
        m["ceil5tau_dev"] = float(D["Sa"][j5] / ff["teto"] - 1.0)
        # sal da celula no passo da secagem e em t_seca + 5 tau (horizonte literal da matriz), relativo ao inicial (auditoria r2)
        inv_s_ = D["phi"] * (D["Y"] + D["A"]) + D["Sa"]
        m["salt_seca_rel"] = float(inv_s_[i_dry] / inv_s_[0] - 1.0)
        m["salt_5tau_rel"] = float(inv_s_[j5] / inv_s_[0] - 1.0)
    # --- estado em tempo fixo logo depois do inicio: t* = t_on(tau -> 0) + tau (mesmo t* nos tres niveis de dt) ---
    a_ = 1.0 - cw - cg
    C0_ = cg + (1.0 - S_l0) * a_
    C_on = (1.0 - cw) - a_ * om * S_l0 / cs / 1.0 * 1.0 / 1.0
    # S_pre(C) = ((1 - c_w) - C)/a = Y0/c_s  ->  C_on = (1 - c_w) - a Y0/c_s, Y0 = omega_r S_l0
    C_on = (1.0 - cw) - a_ * (om * S_l0) / cs
    t_on_eq = (C_on - C0_) * CS.PHI0 * CS.DX / (cw * CS.U)
    t_alvo = t_on_eq + c["tau"]
    m["t_on_eq"] = float(t_on_eq)
    m["t_estado"] = float(t_alvo)
    m["X_t800"] = float(np.interp(t_alvo, t, X))                       # nome historico: X em t*
    m["Y_t800"] = float(np.interp(t_alvo, t, D["Y"]))
    m["Sl_t800"] = float(np.interp(t_alvo, t, D["S_l"]))
    # --- ramo e teto ---
    m["ceil_dev"] = float(D["Sa"][-1] / ff["teto"] - 1.0)
    Vst = om / cs
    Vr = D["S_l"] / S_l0
    sel = (Vr <= 0.8 * Vst) & (Vr >= 0.2 * Vst) & (np.arange(len(t)) > max(i_on, 0))
    if sel.sum() >= 5:
        m["slope_ramo"] = float(-np.polyfit(Vr[sel], X[sel], 1)[0])
        m["slope_ramo_rel_cs"] = m["slope_ramo"] / cs - 1.0
    # --- sal ---
    inv_s = D["phi"] * (D["Y"] + D["A"]) + D["Sa"]
    m["salt_err_celula_max"] = float(np.max(np.abs(inv_s / inv_s[0] - 1.0)))
    # deriva do sal da celula por passo: antes e depois da secagem (S_l < 1e-9), sinal e passo maximo
    ds = np.diff(inv_s) / inv_s[0]
    k_ = i_dry if i_dry > 0 else len(ds)          # ds[i] = passo i -> i+1; o passo que chega em i_dry conta como 'antes'
    m["salt_deriva_antes_seca"] = float(ds[:k_].sum())
    m["salt_deriva_depois_seca"] = float(ds[k_:].sum())
    m["salt_deriva_passo_max"] = float(np.max(np.abs(ds)))
    for nome, seg in (("antes", ds[:k_]), ("depois", ds[k_:])):
        m[f"salt_deriva_pos_{nome}"] = float(seg[seg > 0].sum())
        m[f"salt_deriva_neg_{nome}"] = float(seg[seg < 0].sum())
    m["salt_deriva_dt_passo_max"] = float(D["dt"][int(np.argmax(np.abs(ds))) + 1])
    m["salt_err_modelo"] = float(meta["balance_errors_modelo_global"]["salt_err"])
    m["water_err_modelo_global"] = float(meta["balance_errors_modelo_global"]["water_err"])
    # --- agua ---
    inv0 = meta["inv_w0_celula"]
    err = (D["inv_w"] + D["out_w"] - inv0) / inv0
    m["water_err_max"] = float(np.max(np.abs(err)))
    m["C_fim"] = float(D["C"][-1])
    m["phi_fim"] = float(D["phi"][-1])
    m["water_err_identidade"] = float(D["phi"][-1] * (D["C"][-1] - 1.0) / inv0)       # phi_fim (C_fim - 1)/inv0
    m["bal_CO2_total_max"] = float(np.max(np.abs(D["phi"] * D["C"] - D["phi"][0] * D["C"][0] - D["out_w"])))
    m["water_err_fim"] = float(err[-1])
    w0 = D["w_liq"][0]
    m["w_liq_min_rel"] = float(np.min(D["w_liq"]) / w0)
    if i_dry > 0:
        m["fantasma_vol"] = float(D["phi"][i_dry] * D["Y"][i_dry] / inv0)       # phi Y no passo seco, relativo a agua inicial total
        m["fantasma_vol_liq"] = float(D["phi"][i_dry] * D["Y"][i_dry] / w0)
        m["w_liq_seca_rel"] = float(D["w_liq"][i_dry] / w0)
    # --- G_99 (fracao de agua liquida removida) ---
    fW = 1.0 - D["w_liq"] / w0
    m["G_99"] = cruza_cresc(G, fW, 0.99)
    # identidade da agua liquida (z <= 1 - c_w): w_liq = phi0 (1 - Y0) - phi C (1 + c_w/a) + (c_w c_g/a)(phi0 (1 - Y0) + phi Y)
    # (rodada 3; deducao com os balancos de CO2 e de sal e o flash); o ultimo termo e a agua no gas retido, que depende de Y se c_g > 0
    a_g = 1.0 - cw - cg
    Y0_ = D["Y"][0]
    pred_w = CS.PHI0 * (1.0 - Y0_) - D["phi"] * D["C"] * (1.0 + cw / a_g) + (cw * cg / a_g) * (CS.PHI0 * (1.0 - Y0_) + D["phi"] * D["Y"])
    sel_w = D["z"] <= 1.0 - cw - 1e-12
    m["g99_ident_err"] = float(np.max(np.abs(pred_w[sel_w] - D["w_liq"][sel_w]))) if sel_w.any() else float("nan")
    if np.any(fW >= 0.99):
        i99 = int(np.argmax(fW >= 0.99))
        # (rodada 3, auditoria r3 menor 1) o termo e avaliado em f_W = 0,99 por interpolacao linear de phi Y entre os dois passos que
        # cercam o cruzamento (o G_99 tambem e interpolado); sem interpolar, o primeiro passo com f_W >= 0,99 da um estimador viesado
        phiY = D["phi"] * D["Y"]
        thg = (0.99 - fW[i99 - 1]) / (fW[i99] - fW[i99 - 1]) if i99 > 0 else 1.0
        phiY99 = phiY[i99 - 1] + thg * (phiY[i99] - phiY[i99 - 1]) if i99 > 0 else phiY[i99]
        m["g99_termo_gas"] = float((cw * cg / a_g) * phiY99 / w0)                 # em unidades de w0
        m["g99_termo_gas_quant"] = float((cw * cg / a_g) * phiY[i99] / w0)       # estimador anterior (1o passo com f_W >= 0,99)
    m["G_on_fW"] = cruza_cresc(G, fW, 0.0)
    # --- desvio cinetico contra a forma fechada tau -> 0, antes do encalhe (S_l > 0.05) ---
    S_eq, X_eq = x_equilibrio(c, t, S_l0)
    sel2 = (D["S_l"] > 0.05) & (S_eq > 0.05)
    if sel2.sum() > 5:
        m["kin_dev"] = float(np.max(np.abs(X[sel2] - X_eq[sel2])))
        m["kin_dev_Sl"] = float(np.max(np.abs(D["S_l"][sel2] - S_eq[sel2])))
    return m
