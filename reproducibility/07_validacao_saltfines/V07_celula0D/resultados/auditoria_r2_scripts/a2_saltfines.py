# -*- coding: utf-8 -*-
"""Auditoria r2 do V07: recalculo independente das metricas do lado saltfines.

Le apenas resultados/series/*.csv.gz e *.json (nao importa compara.py, metricas.py nem casos.py).
O flash e refeito a partir de (C, Y, A, Sa) com as formulas de saltfines/state.py e kinetics.py,
escritas aqui de novo. Saida: a2_saltfines.out e a2_runs.json.
"""
import glob
import gzip
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
SER = os.path.join(AQUI, "..", "series")
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def carrega(path):
    with gzip.open(path, "rt") as f:
        cab = f.readline().strip().split(",")
    A = np.loadtxt(path, delimiter=",", skiprows=1)
    return {k: A[:, i] for i, k in enumerate(cab)}


def flash(p, C, Y, A, Sa):
    phi0 = p["porosidade"]
    phi_min = p["phi_min_ratio"] * phi0
    phi = np.maximum(phi0 - Sa, phi_min)
    q = np.maximum(1.0 - A, p["q_floor"])
    z = np.clip(C / q, 0.0, 1.0)
    a = 1.0 - p["c_w"] - p["c_g"]
    sh = np.clip((z - p["c_g"]) / a, 0.0, 1.0)
    Sg, Sl = sh * q, (1.0 - sh) * q
    chi = np.minimum(z, p["c_g"])
    wg = np.minimum(p["c_w"], 1.0 - z)
    Psi = phi * (Y - p["c_s"] * Sl)
    return dict(phi=phi, q=q, z=z, Sg=Sg, Sl=Sl, chi=chi, wg=wg, Psi=Psi,
                inv_w=phi * (Sg * wg + Sl * (1 - chi) - Y), w_liq=phi * (Sl * (1 - chi) - Y))


def cruza(x, y, alvo):
    s = np.sign(y - alvo)
    idx = np.where(s[1:] != s[:-1])[0]
    if idx.size == 0:
        return np.nan
    i = idx[0]
    return x[i] + (alvo - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])


runs = {}
arqs = sorted(glob.glob(os.path.join(SER, "*.json")))
P("arquivos json:", len(arqs))
for js in arqs:
    rid = os.path.basename(js)[:-5]
    meta = json.load(open(js))
    D = carrega(js[:-5] + ".csv.gz")
    p = meta["params"]
    c = meta["caso"]
    phi0, swr, u, dx = p["porosidade"], p["s_wr"], p["u_darcy"], p["domain_length"] / p["mesh_cells"]
    cw, cg, cs, om, tau = p["c_w"], p["c_g"], p["c_s"], c["omega_r"], p["tau_salt"]
    F = flash(p, D["C"], D["Y"], D["A"], D["Sa"])
    r = {"id": rid, "conj": c["conjunto"], "cgt": c["cg_tipo"], "omt": c["om_tipo"], "cwn": c["cw_nome"],
         "tau": tau, "niv": c["nivel_dt"], "dt": meta["dt"], "n_cuts": meta["n_cuts"], "n_steps": meta["n_steps"],
         "cw": cw, "cg": cg, "cs": cs, "om": om}
    # consistencia da reconstrucao com as colunas gravadas
    r["rec_err"] = float(max(np.max(np.abs(F["Sl"] - D["S_l"])), np.max(np.abs(F["z"] - D["z"])),
                             np.max(np.abs(F["phi"] - D["phi"])), np.max(np.abs(F["inv_w"] - D["inv_w"]))))
    # conferencia dos Params contra a matriz
    r["params_ok"] = (p["c_inlet"] == 1.0 and p["sigma_ai"] == 0.0 and p["alpha_diss"] == 0.0 and p["c_e"] == 0.0
                      and p["mesh_cells"] in (2, 20) and abs(dx - 0.5) < 1e-15
                      and abs(p["tau_strand"] - min(0.05, tau / 4)) < 1e-15)
    a = 1 - cw - cg
    dt0 = phi0 * dx * swr * a / (u * cw) / 1000.0
    r["dt_ok"] = abs(meta["dt"] - dt0 / 2 ** c["nivel_dt"]) < 1e-12 * dt0
    r["S_l0_ok"] = abs(D["S_l"][0] - swr) < 1e-14 and abs(D["Y"][0] - om * swr) < 1e-15
    t = D["t"]
    Sl0 = swr
    G = u * t / (phi0 * dx * Sl0)
    fV = 1 - D["S_l"] / Sl0
    X = (D["phi"] * D["A"] + D["Sa"]) / (phi0 * Sl0)
    fstar = 1 - om / cs
    teto = phi0 * swr * om
    Geq = ((1 - cw) * (1 - om) - cg) / cw
    Gf = (1 - cw - cg) / cw
    r.update(Geq=Geq, Gf=Gf, fstar=fstar)
    # dt efetivo == diff(t)
    r["dt_col_err"] = float(np.max(np.abs(np.diff(t) - D["dt"][1:])))
    # ---- inicio ----
    cry_mine = np.maximum(F["Psi"], 0) / tau
    for nome, lim in (("1e12", 1e-12), ("0", 0.0)):
        on = np.where(D["cry"] > lim)[0]
        i = int(on[0]) if on.size else -1
        r["i_on_" + nome] = i
        if i > 6:
            d = abs(fV[i] - fstar)
            b5 = (fV[i - 1] - fV[i - 6]) / 5
            b1 = fV[i - 1] - fV[i - 2]
            r["d_" + nome] = float(d)
            r["rat5_" + nome] = float(d / b5)
            r["rat1_" + nome] = float(d / b1)
            # versao 'propria': mesmo t do inicio mas bound pelo passo do proprio inicio
            r["ratown_" + nome] = float(d / (fV[i] - fV[i - 1]))
    r["cry_mine_vs_col"] = float(np.max(np.abs(cry_mine - D["cry"])))
    # ---- secagem ----
    idry = np.where(D["S_l"] < 1e-9)[0]
    i = int(idry[0]) if idry.size else -1
    r["i_dry"] = i
    if i > 0:
        r["G_seco"] = float(G[i])
        zc = 1 - cw
        th = (zc - D["z"][i - 1]) / (D["z"][i] - D["z"][i - 1])
        th = min(max(th, 0), 1)
        Gi = G[i - 1] + th * (G[i] - G[i - 1])
        r["G_seco_i"] = float(Gi)
        r["beta"] = float((G[i] - Geq) / (Gf - Geq))
        r["beta_i"] = float((Gi - Geq) / (Gf - Geq))
        r["dGrel"] = float(G[i] / Geq - 1)
        Yx = D["Y"][i - 1] + th * (D["Y"][i] - D["Y"][i - 1])
        phx = D["phi"][i - 1] + th * (D["phi"][i] - D["phi"][i - 1])
        r["exc_med_i"] = float(Gi - Geq)
        r["exc_id_i"] = float((1 - cw) * (phx / phi0) * Yx / (cw * Sl0))
        r["exc_med_q"] = float(G[i] - Geq)
        r["exc_id_q"] = float((1 - cw) * (D["phi"][i] / phi0) * D["Y"][i] / (cw * Sl0))
        j5 = int(np.argmax(t >= t[i] + 5 * tau))
        r["teto5"] = float(D["Sa"][j5] / teto - 1)
        # sal da celula no instante da secagem e a 5 tau (horizonte literal)
        s = D["phi"] * (D["Y"] + D["A"]) + D["Sa"]
        r["sal_err_seca"] = float(s[i] / s[0] - 1)
        r["sal_err_5tau"] = float(s[j5] / s[0] - 1)
        r["sal_err_max_ate_seca"] = float(np.max(np.abs(s[:i + 1] / s[0] - 1)))
        r["phiY_w0"] = float(D["phi"][i] * D["Y"][i] / meta["inv_w0_celula"])
        r["t_dry"] = float(t[i])
        r["n_wet"] = i
        r["n_post"] = len(t) - 1 - i
    s = D["phi"] * (D["Y"] + D["A"]) + D["Sa"]
    r["sal_err_fim"] = float(s[-1] / s[0] - 1)
    r["sal_cel_max"] = float(np.max(np.abs(s / s[0] - 1)))
    ds = np.diff(s) / s[0]
    r["ds_max"] = float(np.max(np.abs(ds)))
    if i > 0:
        r["ds_antes_pos"] = float(ds[:i][ds[:i] > 0].sum()); r["ds_antes_neg"] = float(ds[:i][ds[:i] < 0].sum())
        r["ds_dep_pos"] = float(ds[i:][ds[i:] > 0].sum()); r["ds_dep_neg"] = float(ds[i:][ds[i:] < 0].sum())
    r["salt_err_model"] = meta["balance_errors_modelo_global"]["salt_err"]
    r["water_err_model"] = meta["balance_errors_modelo_global"]["water_err"]
    r["teto"] = float(D["Sa"][-1] / teto - 1)
    # ---- agua e CO2 (balancos refeitos: fluxo de agua = w_g, de CO2 = 1 - w_g; reacumulados aqui) ----
    out_w = np.r_[0.0, np.cumsum(np.diff(t) * (u / dx) * F["wg"][1:])]
    r["out_w_vs_col"] = float(np.max(np.abs(out_w - D["out_w"])))
    inv0 = F["inv_w"][0]
    werr = (F["inv_w"] + out_w - inv0) / inv0
    r["werr_fim"] = float(werr[-1])
    r["werr_max"] = float(np.max(np.abs(werr)))
    r["C_fim"] = float(D["C"][-1])
    r["defeito_id"] = float(D["phi"][-1] * (D["C"][-1] - 1) / inv0)
    co2_in = np.r_[0.0, np.cumsum(np.diff(t) * (u / dx) * 1.0)]
    co2_out = np.r_[0.0, np.cumsum(np.diff(t) * (u / dx) * (1 - F["wg"][1:]))]
    r["bal_co2"] = float(np.max(np.abs(D["phi"] * D["C"] - D["phi"][0] * D["C"][0] - (co2_in - co2_out))))
    # ---- G_99 ----
    w0 = F["w_liq"][0]
    fW = 1 - F["w_liq"] / w0
    r["G_99"] = float(cruza(G, fW, 0.99))
    # ---- ramo ----
    Vr = D["S_l"] / Sl0
    Vst = om / cs
    io = r.get("i_on_1e12", -1)
    sel = (Vr >= 0.2 * Vst) & (Vr <= 0.8 * Vst) & (np.arange(len(t)) > io)
    if sel.sum() >= 5:
        r["ramo"] = float(-np.polyfit(Vr[sel], X[sel], 1)[0] / cs - 1)
        r["ramo_n"] = int(sel.sum())
    # ---- estado em t* = t_on(tau->0) + tau ----
    C0 = cg + (1 - Sl0) * a
    Con = (1 - cw) - a * om * Sl0 / cs
    ton = (Con - C0) * phi0 * dx / (cw * u)
    ts = ton + tau
    r["t_star"] = float(ts)
    r["X_star"] = float(np.interp(ts, t, X))
    # cortes antes de t* e antes do inicio
    dtc = D["dt"][1:]
    cortes = np.where(dtc < meta["dt"] * (1 - 1e-9))[0] + 1      # indice da linha do passo cortado
    r["cut_rows"] = int(cortes.size)
    if io > 0:
        r["cuts_before_on"] = int(np.sum(cortes <= io))
        r["cuts_before_tstar"] = int(np.sum(t[cortes] <= ts + 1e-15))
        if i > 0:
            wet = cortes[cortes <= i]
            r["cuts_wet_after_on"] = int(np.sum(wet > io))
            r["cuts_post"] = int(np.sum(cortes > i))
    # ---- kin_dev contra a trajetoria tau -> 0 (derivada aqui) ----
    Ct = C0 + cw * u * t / (phi0 * dx)
    Spre = ((1 - cw) - Ct) / a
    Spost = ((1 - om * Sl0) * (1 - cw) - Ct) / (a - cs * (1 - cw))
    pre = Spre > om * Sl0 / cs
    Seq = np.where(pre, Spre, Spost)
    Xeq = np.where(pre, 0.0, (om * Sl0 - cs * Spost) / Sl0)
    sel2 = (D["S_l"] > 0.05) & (Seq > 0.05)
    if sel2.sum() > 5:
        r["kin_dev"] = float(np.max(np.abs(X[sel2] - Xeq[sel2])))
    runs[rid] = r

json.dump(runs, open(os.path.join(AQUI, "a2_runs.json"), "w"), indent=0, default=lambda o: o.item() if hasattr(o, "item") else str(o))
R = [r for k, r in runs.items() if "__20" not in k]
P("rodadas (sem a de 20 celulas):", len(R))
P("reconstrucao do flash x colunas gravadas, max:", max(r["rec_err"] for r in R))
P("Params conforme matriz em todas:", all(r["params_ok"] for r in R), " dt0 conforme formula:", all(r["dt_ok"] for r in R),
  " estado inicial P2 (S_l=s_wr, Y=omega_r s_wr):", all(r["S_l0_ok"] for r in R))
P("coluna dt == diff(t), max:", max(r["dt_col_err"] for r in R))
P("cry reconstruido x coluna, max:", max(r["cry_mine_vs_col"] for r in R))
P("out_w reacumulado x coluna, max:", max(r["out_w_vs_col"] for r in R))
P("rodadas completas (secaram):", sum(r["i_dry"] > 0 for r in R))

# ---------------- inicio ----------------
P("\n== inicio ==")
for nome in ("1e12", "0"):
    v = [(r["rat5_" + nome], r["id"]) for r in R if "rat5_" + nome in r]
    v1 = [(r["rat1_" + nome], r["id"]) for r in R if "rat1_" + nome in r]
    P(f"cry>{nome}: razao (cota 5 passos) max", max(v), " (cota 1 passo) max", max(v1))
    vs = [(r["rat5_" + nome], r["id"]) for r in R if "rat5_" + nome in r and r["dt"] / r["tau"] <= 0.1]
    P(f"   dt/tau<=0.1: n={len(vs)} max {max(vs)} min {min(vs)}")
    P(f"   razao com o incremento do proprio passo do inicio (sempre <1 por construcao) max:",
      max(r["ratown_" + nome] for r in R if "ratown_" + nome in r))
dif = [r["id"] for r in R if r["i_on_1e12"] != r["i_on_0"]]
P("rodadas com inicio diferente (cry>0 x cry>1e-12):", len(dif), sorted(set(x.rsplit('_tau', 1)[0] for x in dif)))
for x in dif:
    rr = runs[x]
    P("   ", x, "rat5 1e12=%.4f  0=%.4g" % (rr.get("rat5_1e12", np.nan), rr.get("rat5_0", np.nan)))
REF = [("S0", "0", "0", "decl"), ("S1", "S", "r", "decl"), ("S1", "S", "r", "ef")]
for niv in (0, 1, 2):
    ex = [runs[f"{a}_cg{b}_om{c}_cw{d}_tau{t:g}_d{niv}"]["rat5_1e12"] - 1 for (a, b, c, d) in REF for t in (0.2, 0.05, 0.0125, 0.003)]
    P(f"excesso (razao-1) max nas combinacoes com refino, nivel {niv}: {max(ex):.4e}")
# limite de equilibrio da razao, a/(a - c_s(1-c_w))
w = max(R, key=lambda r: r["rat5_1e12"])
aa = 1 - w["cw"] - w["cg"]
P("pior rodada", w["id"], "dt/tau=%.2f" % (w["dt"] / w["tau"]), "limite a/(a-c_s(1-c_w)) =", aa / (aa - w["cs"] * (1 - w["cw"])))

# ---------------- teto e sal ----------------
P("\n== teto e sal ==")
P("teto |Sa_fim/teto-1| max:", max((abs(r["teto"]), r["id"]) for r in R))
P("teto a 5 tau max:", max((abs(r["teto5"]), r["id"]) for r in R))
P("salt_err modelo max:", max((abs(r["salt_err_model"]), r["id"]) for r in R))
P("salt_err modelo, tau<=0.05 max:", max((abs(r["salt_err_model"]), r["id"]) for r in R if r["tau"] <= 0.05))
P("sal da celula max (rodada inteira):", max((r["sal_cel_max"], r["id"]) for r in R))
P("sal da celula no passo de secagem, max |.|:", max((abs(r["sal_err_seca"]), r["id"]) for r in R))
P("sal da celula ate a secagem (max no intervalo), max:", max((r["sal_err_max_ate_seca"], r["id"]) for r in R))
P("sal da celula em t_seca + 5 tau (horizonte literal), max |.|:", max((abs(r["sal_err_5tau"]), r["id"]) for r in R))
n_ok_seca = sum(abs(r["sal_err_seca"]) <= 1e-12 for r in R)
n_ok_5 = sum(abs(r["sal_err_5tau"]) <= 1e-12 for r in R)
n_ok_fim = sum(abs(r["salt_err_model"]) <= 1e-12 for r in R)
P(f"rodadas com |sal| <= 1e-12: na secagem {n_ok_seca}/108, em 5 tau {n_ok_5}/108, no fim (modelo) {n_ok_fim}/108")
P("deriva somada: antes +%.3e %.3e ; depois +%.3e %.3e" % (sum(r["ds_antes_pos"] for r in R), sum(r["ds_antes_neg"] for r in R),
                                                         sum(r["ds_dep_pos"] for r in R), sum(r["ds_dep_neg"] for r in R)))
P("maior passo de deriva relativa:", max((r["ds_max"], r["id"]) for r in R))

# ---------------- G_seco, beta ----------------
P("\n== G_seco e beta ==")
P("beta (quantizado) min/max:", min(r["beta"] for r in R), max(r["beta"] for r in R))
P("G_eq <= G_seco <= G_fant em todas:", all(r["Geq"] <= r["G_seco"] <= r["Gf"] for r in R))
P("beta interpolado min/max:", min(r["beta_i"] for r in R), max(r["beta_i"] for r in R))
P("G_seco/G_eq - 1 em tau=0.003 max:", max((r["dGrel"], r["id"]) for r in R if r["tau"] == 0.003))


def slope(tt, bb):
    return float(np.polyfit(np.log(tt), np.log(bb), 1)[0])


TT = (0.05, 0.0125, 0.003)
for (a_, b_, c_, d_) in REF[:2]:
    for key in ("beta_i", "beta"):
        bb = [runs[f"{a_}_cg{b_}_om{c_}_cw{d_}_tau{t:g}_d2"][key] for t in TT]
        P(f"inclinacao log-log {key} {a_}_cg{b_}_om{c_} dt0/4: {slope(TT, bb):.5f}")
COMB = [("S0", "0", "0"), ("S0", "S", "r"), ("S0", "S", "0"), ("S1", "0", "0"), ("S1", "S", "r"), ("S1", "S", "0"),
        ("S1co2", "0", "0"), ("S1co2", "S", "r"), ("S1co2", "S", "0")]
sl_i, sl_q = [], []
for (a_, b_, c_) in COMB:
    def melhor(t):
        for nv in (2, 1, 0):
            k = f"{a_}_cg{b_}_om{c_}_cwdecl_tau{t:g}_d{nv}"
            if k in runs:
                return runs[k]
    sl_i.append(slope(TT, [melhor(t)["beta_i"] for t in TT]))
    sl_q.append(slope(TT, [melhor(t)["beta"] for t in TT]))
P("9 combinacoes, interp.: min %.4f max %.4f ; quantizado: min %.4f max %.4f" % (min(sl_i), max(sl_i), min(sl_q), max(sl_q)))
# inclinacao incluindo tau = 0.2 (4 niveis)
for (a_, b_, c_, d_) in REF[:2]:
    bb = [runs[f"{a_}_cg{b_}_om{c_}_cw{d_}_tau{t:g}_d2"]["beta_i"] for t in (0.2,) + TT]
    P(f"inclinacao com os 4 tau (interp.) {a_}_cg{b_}_om{c_}: {slope((0.2,) + TT, bb):.4f}")

# ---------------- ramo ----------------
P("\n== ramo (tau=0.003) ==")
P("max |ramo/c_s - 1|:", max((abs(r["ramo"]), r["id"]) for r in R if r["tau"] == 0.003 and "ramo" in r))
P("n pontos minimo na janela:", min(r["ramo_n"] for r in R if r["tau"] == 0.003 and "ramo" in r))

# ---------------- ordem em dt ----------------
P("\n== ordem em dt ==")
for (a_, b_, c_, d_) in REF:
    for t in (0.2, 0.05, 0.0125, 0.003):
        rr = [runs[f"{a_}_cg{b_}_om{c_}_cw{d_}_tau{t:g}_d{nv}"] for nv in (0, 1, 2)]
        X = [x["X_star"] for x in rr]
        Gi = [x["G_seco_i"] for x in rr]
        Gq = [x["G_seco"] for x in rr]
        dd = [x["d_1e12"] for x in rr]
        def pr(v):
            return np.log2(abs((v[0] - v[1]) / (v[1] - v[2]))) if v[1] != v[2] else np.nan
        P(f"{a_}_cg{b_}_om{c_}_cw{d_} tau={t:g} dt0/tau={rr[0]['dt']/t:.3f} p_X*={pr(X):.4f} p_Gi={pr(Gi):.3f} p_Gq={pr(Gq):.3f} "
          f"p_d_on={pr(dd):.3f} cortes_antes_t*={[x['cuts_before_tstar'] for x in rr]} cortes={[x['n_cuts'] for x in rr]}")

# ---------------- agua ----------------
P("\n== agua ==")
P("water_err celula fim, tau=0.003 max:", max((abs(r["werr_fim"]), r["id"]) for r in R if r["tau"] == 0.003))
P("water_err celula fim, tau<=0.05 max:", max((abs(r["werr_fim"]), r["id"]) for r in R if r["tau"] <= 0.05))
P("water_err celula fim, tau>0.01 max:", max((abs(r["werr_fim"]), r["id"]) for r in R if r["tau"] > 0.01))
P("identidade water_err_fim - phi(C-1)/w0, max:", max(abs(r["werr_fim"] - r["defeito_id"]) for r in R))
P("C_fim max:", max((r["C_fim"], r["id"]) for r in R))
dev = [abs(r["werr_fim"] - r["phiY_w0"]) / abs(r["phiY_w0"]) for r in R if r["tau"] > 0.01]
P("criterio da matriz |water_err - phiY/w0|/(phiY/w0), tau>0.01: n=%d min %.4f max %.4f" % (len(dev), min(dev), max(dev)))
for nv in (0, 1, 2):
    P("defeito S0_cg0_om0_cwdecl_tau0.2 d%d: %.5e" % (nv, runs[f"S0_cg0_om0_cwdecl_tau0.2_d{nv}"]["werr_fim"]))
P("water_err modelo global max:", max((abs(r["water_err_model"]), r["id"]) for r in R))

# ---------------- excesso de gas ----------------
P("\n== identidade do excesso de gas ==")
sub = [r for r in R if r["tau"] > 0.01 and r["dt"] / r["tau"] <= 0.1]
P("n=", len(sub), "desvio interp max:", max(abs(r["exc_med_i"] / r["exc_id_i"] - 1) for r in sub),
  "quantizado max:", max(abs(r["exc_med_q"] / r["exc_id_q"] - 1) for r in sub))
sub2 = [r for r in R if r["tau"] > 0.01]
P("todas tau>0.01 n=", len(sub2), "desvio interp max:", max(abs(r["exc_med_i"] / r["exc_id_i"] - 1) for r in sub2))

# ---------------- G_99 ----------------
P("\n== G_99 ==")
grp = {}
for r in R:
    grp.setdefault((r["conj"], r["cgt"], r["omt"], r["cwn"]), []).append(r["G_99"])
for k, v in sorted(grp.items()):
    v = np.array(v)
    P(k, "n=%d G_99 med %.6f var rel %.3e" % (len(v), v.mean(), (v.max() - v.min()) / v.mean()))
fis = [((np.max(v) - np.min(v)) / np.mean(v)) for k, v in grp.items() if k[3] != "decl"]
P("max var rel c_w fisico:", max(fis))

# ---------------- CO2 ----------------
P("\n== CO2 ==")
P("balanco de CO2 max:", max((r["bal_co2"], r["id"]) for r in R))

# ---------------- cortes ----------------
P("\n== cortes ==")
P("rodadas com n_cuts>0:", sum(r["n_cuts"] > 0 for r in R), " cortes:", sum(r["n_cuts"] for r in R),
  " passos com dt reduzido:", sum(r["cut_rows"] for r in R), " passos totais:", sum(r["n_steps"] for r in R))
P("cortes antes do inicio:", sum(r.get("cuts_before_on", 0) for r in R), " no ramo:", sum(r.get("cuts_wet_after_on", 0) for r in R),
  " pos-secagem:", sum(r.get("cuts_post", 0) for r in R))
P("rodadas tau=0.003 com corte:", sum(r["n_cuts"] > 0 for r in R if r["tau"] == 0.003), "de", sum(r["tau"] == 0.003 for r in R))
P("rodadas fixed-dt sem corte, razao do inicio max:", max(r["rat5_1e12"] for r in R if r["n_cuts"] == 0))

# ---------------- kin_dev ----------------
P("\n== kin_dev ==")
ks = []
for (a_, b_, c_) in COMB:
    def melhor(t):
        for nv in (2, 1, 0):
            k = f"{a_}_cg{b_}_om{c_}_cwdecl_tau{t:g}_d{nv}"
            if k in runs:
                return runs[k]
    ks.append(slope(TT, [melhor(t)["kin_dev"] for t in TT]))
P("kin_dev inclinacao 9 combinacoes: min %.4f max %.4f" % (min(ks), max(ks)))

# ---------------- 2 x 20 ----------------
P("\n== identidade 2 x 20 celulas ==")
A2 = carrega(os.path.join(SER, "S0_cg0_om0_cwdecl_tau0.05_d0.csv.gz"))
A20 = carrega(os.path.join(SER, "S0_cg0_om0_cwdecl_tau0.05_d0__20celulas.csv.gz"))
n = min(len(A2["t"]), len(A20["t"]))
same = np.where(np.abs(A2["t"][:n] - A20["t"][:n]) > 1e-14)[0]
m = same[0] if same.size else n
dmax = max(float(np.max(np.abs(A2[k][:m] - A20[k][:m]))) for k in ("S_l", "Y", "A", "Sa", "C", "phi"))
P("linhas com mesmo t:", m, "de", n, " diferenca max:", dmax)
open(os.path.join(AQUI, "a2_saltfines.out"), "w").write("\n".join(OUT) + "\n")
