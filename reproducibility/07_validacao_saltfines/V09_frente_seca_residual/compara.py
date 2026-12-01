# -*- coding: utf-8 -*-
"""V09 - metricas, criterios de aceitacao, veredito e figuras.

Uso (depois de roda_phreeqc.py e roda_saltfines.py):
    export OMP_NUM_THREADS=1
    python3 compara.py

Entradas: resultados/sf/*.json|npz (saltfines), resultados/pq_resumo_*.json, pq_ponte_bateria.json,
          truncamento_L4_L8.json, V01_ancoras/resultados/ancoras.json.
Saidas:   resultados/metricas_sf.csv|json (uma linha por rodada), resultados/analise_*.json,
          resultados/veredito.json (via vcomum.veredito), figuras/fig*.png (200 dpi, fundo branco, ingles).
Nenhum Params e nenhuma simulacao aqui.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import glob
import json
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from comum import vcomum as vc  # noqa: E402
import v09lib as V  # noqa: E402

TESTE = "V09"
RES, FIG = V.RES, os.path.join(V.AQUI, "figuras")
MW_G, MCO2_G = 18.0153, 44.0095           # g/mol
M_CO2_KG = 0.0440095


# ---------------------------------------------------------------------------
# leitura e metricas por rodada
# ---------------------------------------------------------------------------
def carrega():
    runs = {}
    for f in sorted(glob.glob(os.path.join(V.SFDIR, "*.json"))):
        j = json.load(open(f))
        d = np.load(f[:-5] + ".npz")
        runs[j["id"]] = (j, {k: d[k] for k in d.files})
    return runs


def ajuste_v(t, x, L, janela=(0.15, 0.75)):
    sel = (x >= janela[0] * L) & (x <= janela[1] * L)
    if sel.sum() < 4:
        return np.nan, int(sel.sum())
    return float(np.polyfit(t[sel], x[sel], 1)[0]), int(sel.sum())


def metricas_rodada(j, d, anc):
    p = j["params"]
    L, dx, tau = j["L"], j["dx"], j["tau"]
    est = j["estados"]
    phi0, u, s_wr = p["porosidade"], p["u_darcy"], p["s_wr"]
    cw, cg = j["cw"], j["cg"]
    t = d["t"]
    v = {}
    for k in ("x_crit1", "x_crit2", "x_crit3", "x_int"):
        v[k], npts = ajuste_v(t, d[k], L)
    v_dry = v["x_crit1"]
    v_spread = float(np.nanmax(list(v.values())) - np.nanmin(list(v.values())))
    va, vb = est["v_a"], est["v_b"]
    # perfil final
    x = d["x"]
    S_l, C, A, P, Sa = d["s1_S_l"], d["s1_C"], d["s1_A"], d["s1_P"], d["s1_Sa"]
    phi = d["s1_phi"]
    q = 1.0 - A - P
    front3 = float(d["x_crit3"][-1])
    lag = 5.0 * v_dry * (tau + p["tau_strand"]) + 3.0 * dx
    seco = S_l < 1e-6
    plat = seco & (np.arange(len(x)) > 0) & (x < front3 - lag)
    n_plat = int(plat.sum())
    if n_plat < 3:
        plat = seco & (np.arange(len(x)) > 0)
    F = d["s1_f"] * (1 - d["s1_w_g"]) + (1 - d["s1_f"]) * d["s1_chi"]
    frente = (x > front3 + 5 * dx) & (S_l > 0.99 * s_wr)
    Fa_med = float(np.mean(F[frente])) if frente.any() else np.nan
    phiCa_med = float(np.mean((phi * C)[frente])) if frente.any() else np.nan
    Fb_med = float(np.mean(F[plat]))
    phiCb_med = float(np.mean((phi * C)[plat]))
    v_C = u * (Fb_med - Fa_med) / (phiCb_med - phiCa_med)
    cq = (C / q)[plat]
    ceil = float(np.mean(Sa[plat]) / (phi0 * s_wr * est["omega_r"]))
    beta_f = (va - v_dry) / (va - vb)
    # agua
    pred = (j["fantasma_int"] + j["out_A"]) / abs(j["inv_water0"])
    # pre-secagem (fim de passo em que a celula i seca), celulas da janela de ajuste
    ev = d["sl_next"]
    idx = np.nonzero((x >= 0.15 * L) & (x <= 0.75 * L) & np.isfinite(ev))[0]
    delta_ev = 1.0 - ev[idx]
    delta_sf = float(np.mean(delta_ev)) if idx.size else np.nan
    delta_sf_max = float(np.max(delta_ev)) if idx.size else np.nan
    dt_med = j["dt_med"]
    delta_prev = dt_med * v_dry / (2.0 * dx)          # fracao media de um passo apos a celula secar
    # [revisao 1] passo efetivo nos passos em que as celulas da janela secam (o previsto dt v/(2dx) vale com ESTE dt)
    fd = d["first_dry"]
    kk = [int(np.argmin(np.abs(t - fd[i]))) for i in idx if fd[i] > 0]
    dt_sec = float(np.mean(d["dt"][kk])) if kk else np.nan
    delta_prev_sec = dt_sec * v_dry / (2.0 * dx) if kk else np.nan
    # saturacao a jusante da frente: menor S_l/s_wr nas celulas a mais de 2 celulas da frente
    adiante = x > front3 + 2.5 * dx
    sl_min_adiante = float(np.min(S_l[adiante]) / s_wr) if adiante.any() else np.nan
    # vazao por volume seco
    Pi_sf = u / (phi0 * v_dry)
    rho_ratio = (MCO2_G / anc["Vm_mix_m0"]) / (MW_G / anc["V_w"])          # rho_CO2 / rho_w
    Gam_sf = Pi_sf * rho_ratio / (s_wr * (1.0 - est["omega_r"] - cg))
    return dict(
        id=j["id"], grupo=j["grupo"], conj=j["conj"], cw=cw, cg=cg, tau=tau, N=j["N"], dtf=j["dtf"], dx=dx,
        n_steps=j["n_steps"], n_cuts=j["n_cuts"], dt_med=dt_med, tempo_s=j["tempo_s"],
        dt_cap=j["dt_cap"], v_a=va, v_b=vb, v_dry=v_dry, v_crit2=v["x_crit2"], v_crit3=v["x_crit3"], v_int=v["x_int"], v_spread=v_spread,
        x_int_final=float(d["x_int"][-1]), x_crit1_final=float(d["x_crit1"][-1]),
        v_C=v_C, c_RH=v_dry / v_C - 1.0, beta_f=beta_f, Da_cel=tau * v_dry / dx,
        dentro_va_vb=bool(vb <= v_dry <= va),
        dentro_va_vb_tol=bool(vb - v_spread <= v_dry <= va + v_spread),
        Fb_med=Fb_med, Fa_med=Fa_med, phiCb_med=phiCb_med, phiCa_med=phiCa_med, phiCa_analitico=est["phiCa"],
        phiCb_a=est["phiCb_a"], phiCb_b=est["phiCb_b"],
        Cq_med=float(np.mean(cq)), Cq_max=float(np.max(cq)), n_plateau=n_plat,
        teto_1D=ceil, water_err=j["water_err"], fantasma_pred=pred, agua_razao=j["water_err"] / pred - 1.0 if pred != 0 else np.nan,
        salt_err=j["salt_err"], delta_sf=delta_sf, delta_sf_max=delta_sf_max, delta_sf_prev_dt=delta_prev, dt_sec=dt_sec, delta_sf_prev_sec=delta_prev_sec,
        sl_min_adiante=sl_min_adiante, x_final_crit3=front3, Pi_sf=Pi_sf, Gamma_sf=Gam_sf)


def tabela(runs, anc):
    rows = [metricas_rodada(j, d, anc) for j, d in runs.values()]
    rows.sort(key=lambda r: (r["conj"], r["grupo"], r["cg"], r["cw"], r["tau"], r["dtf"], r["N"]))
    return rows


# ---------------------------------------------------------------------------
def sel(rows, **kw):
    out = []
    for r in rows:
        ok = True
        for k, v in kw.items():
            if isinstance(v, float):
                ok &= abs(r[k] - v) <= 1e-9 * max(1.0, abs(v))
            else:
                ok &= r[k] == v
        if ok:
            out.append(r)
    return out


def gamma_pq(pq):
    n = pq["n_int_medio_mol"]
    return n * M_CO2_KG


def pi_pq(pq, anc):
    return pq["n_int_medio_mol"] * anc["Vm_mix_m0"] * 1e-3 / (anc["v_bCO2"] * 1e-3 / 0.558)


def ordem_e_richardson(rows, chave):
    """Serie em N (80,160,320[,640]) -> ordem observada e limite de Richardson (p observado)."""
    rs = sorted(rows, key=lambda r: r["N"])
    y = {r["N"]: r[chave] for r in rs}
    out = dict(valores={int(k): v for k, v in y.items()})
    if all(n in y for n in (80, 160, 320)):
        a, b, c = y[80] - y[160], y[160] - y[320], None
        if a * b > 0 and b != 0:
            pobs = float(np.log2(a / b))
            out["p_obs_80_160_320"] = pobs
            out["limite_richardson_p_obs"] = float(y[320] + b / (2 ** pobs - 1)) if pobs > 0 else None
        out["limite_richardson_p1"] = float(y[320] + (y[320] - y[160]))
    if 640 in y and 320 in y and 160 in y:
        a, b = y[160] - y[320], y[320] - y[640]
        if a * b > 0 and b != 0:
            out["p_obs_160_320_640"] = float(np.log2(a / b))
        out["limite_richardson_p1_640"] = float(y[640] + (y[640] - y[320]))
    return out


def analisa(rows, pqs, anc, trunc):
    A = {}
    S2 = dict(conj="S1", cw=V.CW_FISICO, cg=V.CG_APARENTE, dtf=1.0)
    # --- 1. mais fina por configuracao
    cfg = {}
    for r in rows:
        if r["dtf"] != 1.0 or r["grupo"] == "ddt":
            continue
        cfg.setdefault((r["conj"], r["cw"], r["cg"], r["tau"]), []).append(r)
    finest = {k: max(v, key=lambda r: r["N"]) for k, v in cfg.items()}
    A["finest"] = {str(k): (r["id"], r["N"], r["c_RH"], r["beta_f"]) for k, r in finest.items()}
    # --- 2. c_RH
    s1 = [r for k, r in finest.items() if k[0] == "S1"]
    s0 = [r for k, r in finest.items() if k[0] == "S0"]
    A["cRH_max_S1"] = max(s1, key=lambda r: abs(r["c_RH"]))
    A["cRH_max_S0"] = max(s0, key=lambda r: abs(r["c_RH"])) if s0 else None
    A["cRH_max_todas_rodadas"] = max(rows, key=lambda r: abs(r["c_RH"]))
    # --- 3. v em [vb, va]
    A["viol_va_vb"] = [r["id"] for r in rows if not r["dentro_va_vb"] and r["dtf"] == 1.0 or (not r["dentro_va_vb"])]
    A["viol_va_vb_tol"] = [r["id"] for r in rows if not r["dentro_va_vb_tol"]]
    # --- 4. beta_f monotono em tau, dx fixo
    mono, mono_det = [], []
    for conj, cw, cg in sorted({(r["conj"], r["cw"], r["cg"]) for r in rows if r["dtf"] == 1.0}):
        for N in (80, 160, 320, 640):
            ser = {r["tau"]: r["beta_f"] for r in rows
                   if (r["conj"], r["cw"], r["cg"], r["N"], r["dtf"]) == (conj, cw, cg, N, 1.0)}
            if all(t in ser for t in V.TAU_LISTA):
                b = [ser[t] for t in sorted(V.TAU_LISTA, reverse=True)]     # tau 0.2, 0.05, 0.0125
                ok = b[0] > b[1] > b[2]
                mono.append(ok)
                mono_det.append(dict(conj=conj, cw=cw, cg=cg, N=N, beta_f=b, monotono=bool(ok)))
    A["beta_mono_n"] = len(mono)
    A["beta_mono_ok"] = int(sum(mono))
    A["beta_mono_detalhe"] = mono_det
    # --- 5. teto_1D, water_err
    A["teto_max_desvio"] = max(rows, key=lambda r: abs(r["teto_1D"] - 1.0))
    A["agua_max_desvio"] = max(rows, key=lambda r: abs(r["agua_razao"]))
    # --- 6. achado de modelo: beta_f S2 tau 0.2 malha mais fina
    A["beta_S2_tau02"] = {r["N"]: r["beta_f"] for r in sel(rows, tau=0.2, **S2)}
    # --- 7. Richardson em v_dry e ordem de x_dry (x_int a t_fim) por serie de tau fixo
    rich = {}
    for k, v in cfg.items():
        if len(v) >= 3:
            rich[str(k)] = ordem_e_richardson(v, "v_dry")
            rich[str(k)]["v_a"], rich[str(k)]["v_b"] = v[0]["v_a"], v[0]["v_b"]
            rich[str(k)]["x_int_final"] = ordem_e_richardson(v, "x_int_final")
    A["richardson_v"] = rich
    # --- 8. dt efetivo (revisao 1): razao dt_med / dt_med(base), nao a razao dos tetos
    A["dt_meio"] = [x for x in dt_efetivo(rows, "dt")]            # grupo "dt" (teto 0,25): registro, nao reduziu o passo
    A["dt_efetivo"] = dt_efetivo(rows, "dteff")
    A["dt_efetivo_series"] = serie_dt(rows, V.CW_FISICO, ("dt", "dteff"), "S2")
    A["dt_cw008_series"] = serie_dt(rows, 0.08, ("principal", "ddt", "ddt2"), "cw0.08")
    A["agua_err_max"] = max(rows, key=lambda r: r["water_err"])
    # --- 8b. dependencia em tau: razoes de beta_f
    rz = []
    for d_ in mono_det:
        b = d_["beta_f"]
        rz.append(dict(conj=d_["conj"], cw=d_["cw"], cg=d_["cg"], N=d_["N"], beta_f=b,
                       r_05_02=b[1] / b[0] if b[0] > 0 else None, r_0125_05=b[2] / b[1] if b[1] > 0 else None))
    A["beta_razoes_tau"] = rz
    # --- 9. razoes entre codigos
    pq = pqs["base"]
    Gpq, Ppq = gamma_pq(pq), pi_pq(pq, anc)
    A["Gamma_PQ"], A["Pi_PQ"] = Gpq, Ppq
    A["Gamma_PQ_analitico"] = pq["n_int_analitico_mol"] * M_CO2_KG
    A["Pi_PQ_analitico"] = pq["n_int_analitico_mol"] * anc["Vm_mix_m0"] * 1e-3 / (anc["v_bCO2"] * 1e-3 / 0.558)
    rf = []
    for r in rows:
        if r["conj"] == "S1" and r["dtf"] == 1.0 and r["cg"] == V.CG_APARENTE:
            rf.append(dict(id=r["id"], cw=r["cw"], tau=r["tau"], N=r["N"], beta_f=r["beta_f"],
                           r_front=r["Gamma_sf"] / Gpq, r_PV=r["Pi_sf"] / Ppq))
    A["r_front"] = rf
    # previsoes de S2 (matriz): Pi_a = u/(phi0 v_a) = D_a/c_w, Pi_b = u/(phi0 v_b) = D_b/c_w
    s2 = sel(rows, tau=0.2, N=80, **S2)[0]
    A["Pi_a"], A["Pi_b"] = 1.0 / (0.3 * s2["v_a"]), 1.0 / (0.3 * s2["v_b"])
    A["Pi_a_sobre_Pi_PQ"], A["Pi_b_sobre_Pi_PQ"] = A["Pi_a"] / Ppq, A["Pi_b"] / Ppq
    A["rho_CO2_sobre_rho_w"] = (MCO2_G / anc["Vm_mix_m0"]) / (MW_G / anc["V_w"])
    # --- 9b. [revisao 1] decomposicao de r_front fechada (c_w = y0) e razao entre c_w declarado e fisico
    om_r = V.S1["omega_0"] * (1.0 - V.CG_APARENTE)
    base_agua = 0.558 * (1.0 - om_r - V.CG_APARENTE)
    Gam_a = A["rho_CO2_sobre_rho_w"] * A["Pi_a"] / base_agua
    f1 = 1.0 / (1.0 - pq["y0"])
    A["decomp_r_fechada"] = dict(Gamma_a=Gam_a, razao_Gamma_a_Gamma_PQ_analitico=Gam_a / A["Gamma_PQ_analitico"],
                                 fator_1_sobre_1_menos_y0=f1, fator_vapor_na_frente=Gam_a / A["Gamma_PQ_analitico"] / f1,
                                 razao_n_int_medido_analitico=pq["n_int_medio_mol"] / pq["n_int_analitico_mol"])
    Da08 = 0.558 * (1.0 - om_r - V.CG_APARENTE) + 0.08 * (1.0 - 0.558)
    A["Pi_cw008"] = Da08 / 0.08
    A["Pi_cw008_sobre_Pi_cwfisico"] = A["Pi_cw008"] / A["Pi_a"]
    A["razao_Pi_fisico_sobre_cw008"] = A["Pi_a"] / A["Pi_cw008"]
    Wret = pq["W_final_kg"]["4"]
    A["n_int_analitico_menos_Wret"] = pq["n_int_analitico_mol"] * (1.0 - Wret)
    reg = pq["n_int_mol"][2:]
    A["n_int_regime_mol"] = float(np.mean(reg))
    A["n_int_regime_sobre_analitico_menos_1"] = float(np.mean(reg) / pq["n_int_analitico_mol"] - 1)
    A["n_int_regime_sobre_analitico_Wret_menos_1"] = float(np.mean(reg) / A["n_int_analitico_menos_Wret"] - 1)
    # --- 10. pre-secagem
    A["delta_PQ"] = pq["delta_PQ"]
    return A, finest


def _ordem_dt(dts, vs):
    """Ordem p e limite dt -> 0 de v(dt) = v0 + a dt^p a partir de 3 pontos (dts crescentes) se v for monotona."""
    from scipy.optimize import brentq
    d1, d2, d3 = dts
    v1, v2, v3 = vs
    a, b = v2 - v1, v3 - v2
    if a * b <= 0 or a == 0:
        return None, None
    g = lambda p: (d3 ** p - d2 ** p) / (d2 ** p - d1 ** p) - b / a
    try:
        p = brentq(g, 0.05, 6.0)
    except ValueError:
        return None, None
    v0 = v1 - a * d1 ** p / (d2 ** p - d1 ** p)
    return float(p), float(v0)


def dt_efetivo(rows, grupo):
    """S2, tau 0,2: rodadas de `grupo` contra a rodada base da mesma malha, com a razao do dt EFETIVO (dt_med)."""
    out = []
    for r in rows:
        if r["grupo"] != grupo or abs(r["cw"] - V.CW_FISICO) > 1e-12:
            continue
        b = sel(rows, conj="S1", cw=V.CW_FISICO, cg=V.CG_APARENTE, tau=0.2, N=r["N"], dtf=1.0)
        if not b:
            continue
        b = b[0]
        out.append(dict(id=r["id"], N=r["N"], tau=r["tau"], teto=r["dt_cap"], razao_teto=r["dt_cap"] / b["dt_cap"],
                        dt_med=r["dt_med"], dt_med_base=b["dt_med"], razao_dt_efetivo=r["dt_med"] / b["dt_med"],
                        dt_sec=r["dt_sec"], dt_sec_base=b["dt_sec"], n_cuts=r["n_cuts"], n_cuts_base=b["n_cuts"],
                        v_dry=r["v_dry"], v_base=b["v_dry"], v_meio=r["v_dry"], v_base_=b["v_dry"],
                        rel=r["v_dry"] / b["v_dry"] - 1.0, beta_f=r["beta_f"], beta_f_base=b["beta_f"],
                        r_front=None))
    out.sort(key=lambda q: (q["N"], -q["dt_med"]))
    return out


def serie_dt(rows, cw, grupos, rotulo):
    """v_dry e beta_f contra dt_med por malha (S1, c_g aparente, tau 0,2), com a rodada base (dtf = 1) e a
    extrapolacao dt -> 0 (v = v0 + a dt^p, 3 menores dt) quando a serie e monotona."""
    out = {}
    for N in (80, 160, 320, 640):
        pts = [r for r in rows if r["conj"] == "S1" and abs(r["cw"] - cw) < 1e-12 and abs(r["cg"] - V.CG_APARENTE) < 1e-12
               and r["tau"] == 0.2 and r["N"] == N and (r["grupo"] in grupos or r["dtf"] == 1.0)
               and (r["grupo"] != "dt")]
        if not pts:
            continue
        pts.sort(key=lambda r: r["dt_med"])
        o = dict(N=N, ids=[r["id"] for r in pts], dt_med=[r["dt_med"] for r in pts], dt_sec=[r["dt_sec"] for r in pts],
                 teto=[r["dt_cap"] for r in pts], v_dry=[r["v_dry"] for r in pts], beta_f=[r["beta_f"] for r in pts],
                 n_cuts=[r["n_cuts"] for r in pts], r_front=None, v_a=pts[0]["v_a"], v_b=pts[0]["v_b"],
                 Da_cel=[r["Da_cel"] for r in pts], T_enchimento=0.3 * pts[0]["dx"])
        if len(pts) >= 2:           # Richardson de ordem 1 com os dois menores dt (indicativo; a ordem observada pode ser menor que 1)
            d1, d2 = pts[0]["dt_med"], pts[1]["dt_med"]
            v1, v2 = pts[0]["v_dry"], pts[1]["v_dry"]
            o["v_dry_dt0_p1"] = v1 - (v2 - v1) * d1 / (d2 - d1)
            o["beta_f_dt0_p1"] = (o["v_a"] - o["v_dry_dt0_p1"]) / (o["v_a"] - o["v_b"])
            o["razao_dt_dois_menores"] = d2 / d1
        if len(pts) >= 3:
            dts = [r["dt_med"] for r in pts[:3]][::-1]
            vs = [r["v_dry"] for r in pts[:3]][::-1]
            p, v0 = _ordem_dt(dts, vs)
            o["ordem_dt"], o["v_dry_dt0"] = p, v0
            if v0 is not None:
                o["beta_f_dt0"] = (o["v_a"] - v0) / (o["v_a"] - o["v_b"])
        out[N] = o
    return out


def refino_delta_dt(rows):
    """delta_sf contra dt: c_w = 0,08, c_g aparente, tau 0,2, N = 80 e 160 (principal + ddt)."""
    out = {}
    for N in (80, 160):
        pts = [(r["dt_med"], r["delta_sf"], r["delta_sf_prev_dt"], r["id"], r["v_dry"], r["dx"]) for r in rows
               if r["conj"] == "S1" and abs(r["cw"] - 0.08) < 1e-12 and abs(r["cg"] - V.CG_APARENTE) < 1e-12
               and r["tau"] == 0.2 and r["N"] == N and r["grupo"] in ("principal", "ddt")]
        pts.sort()
        if len(pts) >= 3:
            dtv = np.array([q[0] for q in pts])
            dl = np.array([q[1] for q in pts])
            a, b = np.polyfit(dtv, dl, 1)
            p12 = float(np.log(dl[1] / dl[0]) / np.log(dtv[1] / dtv[0]))
            p23 = float(np.log(dl[2] / dl[1]) / np.log(dtv[2] / dtv[1]))
            out[N] = dict(dt=dtv.tolist(), delta=dl.tolist(), previsto=[q[2] for q in pts], ids=[q[3] for q in pts],
                          ordem_dt_menores=p12, ordem_dt_maiores=p23, delta_no_menor_dt=float(dl[0]),
                          T_enchimento=0.3 * pts[0][5], inclinacao=float(a), intercepto_linear=float(b),
                          razao_medido_previsto=[float(d / q[2]) for d, q in zip(dl, pts)])
    return out


# ---------------------------------------------------------------------------
# veredito
# ---------------------------------------------------------------------------
def veredito(rows, A, pqs, anc, trunc, delta_dt):
    vc.limpa_veredito(TESTE)
    V_ = lambda *a, **k: vc.veredito(TESTE, *a, **k)
    pq, pq100, pq15, ponte = pqs["base"], pqs["dn100"], pqs["n15"], pqs["bateria"]

    V_("truncamento L=4 contra L=8 (max |dZ| em [0,4], 9 campos, 2 casos)", trunc["max"], 0.0, "<= 1e-9",
       trunc["max"] <= 1e-9, "none", nota="verificacao propria (rodada antes de V02(d) existir): mesma dx, dt fixo, "
       + "; ".join(f"{k}: {v['max_diff_todos']:.2e}" for k, v in trunc["casos"].items())
       + f"; V02(d) agora aprovado: e_trunc = {trunc['v02']:.2e} (frente de CO2 em x = 13,78; V02_tracador/resultados/veredito.json)"
       + "; frentes desta verificacao so chegam a x = 1,375 e 0,225", criterio="<= 1e-9", grupo="ferramenta")
    # --- PHREEQC
    V_("PHREEQC: n_int medio contra analitico (W0/M_w)(1-y0)/y0", pq["n_int_sobre_analitico_menos_1"], 0.0, 0.003,
       abs(pq["n_int_sobre_analitico_menos_1"]) <= 0.003, "none",
       nota=f"n_int = {pq['n_int_medio_mol']:.1f} mol (6 intervalos), analitico {pq['n_int_analitico_mol']:.1f} mol, y0 = {pq['y0']:.6f}",
       criterio="|n_int/analitico - 1| <= 0,3 %")
    V_("PHREEQC: dn a metade, variacao de n_int", pq100["n_int_medio_mol"] / pq["n_int_medio_mol"] - 1, 0.0, 0.002,
       abs(pq100["n_int_medio_mol"] / pq["n_int_medio_mol"] - 1) <= 0.002, "none",
       nota=f"dnmax 100 e fracao 0,1: n_int = {pq100['n_int_medio_mol']:.1f} mol contra {pq['n_int_medio_mol']:.1f}",
       criterio="< 0,2 %")
    V_("PHREEQC: 15 contra 10 celulas, variacao de n_int", pq15["n_int_medio_mol"] / pq["n_int_medio_mol"] - 1, 0.0, 0.002,
       abs(pq15["n_int_medio_mol"] / pq["n_int_medio_mol"] - 1) <= 0.002, "none",
       nota=f"n_int = {pq15['n_int_medio_mol']:.1f} mol contra {pq['n_int_medio_mol']:.1f}; delta_PQ medio {pq15['delta_PQ_medio_2a_6a']:.4f} contra {pq['delta_PQ_medio_2a_6a']:.4f}",
       criterio="< 0,2 %")
    ref = ponte["referencia_M2"]
    dif_ponte = max(abs(ponte["n_int_mol"][0] / ref["intervalos_mol"][0] - 1), abs(ponte["n_int_mol"][1] / ref["intervalos_mol"][1] - 1))
    V_("ponte: D3 da bateria rerodado, intervalos 1 e 2 contra M2", dif_ponte, 0.0, 0.001, dif_ponte <= 0.001, "none",
       nota=f"{ponte['n_int_mol'][0]:.1f} e {ponte['n_int_mol'][1]:.1f} mol contra {ref['intervalos_mol'][0]} e {ref['intervalos_mol'][1]} (M2)",
       criterio="<= 0,1 %", grupo="ferramenta")
    dj = ponte["perda_a_jusante"]["1"]
    V_("ponte: D3 da bateria, perda de agua a jusante quando a celula 1 seca", dj, ref["perda_jusante"], 0.001,
       abs(dj - ref["perda_jusante"]) <= 0.001, "none", nota="12,18 % em M2", criterio="|dif| <= 0,001 (absoluto)", grupo="ferramenta")
    wb = abs(pq["balanco_agua_rel"])
    V_("PHREEQC: balanco global de agua (H2O que sai x agua perdida pelas celulas)", pq["balanco_agua_rel"], 0.0, 0.01,
       wb <= 0.01, "none", nota=f"{pq['h2o_gas_saida_mol']:.2f} mol saiu, {pq['agua_perdida_celulas_mol']:.2f} mol perdidos", criterio="<= 1 %")
    # --- codigo (saltfines)
    r = A["cRH_max_S1"]
    V_("c_RH maximo |v_dry/v_C - 1|, malha mais fina de cada configuracao (S1)", r["c_RH"], 0.0, 0.01,
       abs(r["c_RH"]) <= 0.01, "M" if abs(r["c_RH"]) > 0.01 else "none",
       nota=f"pior caso {r['id']}; v_C com phi_b C_b e F_b medidos nas celulas secas", malha=r["N"], dt=r["dt_med"],
       criterio="|c_RH| <= 1 %")
    if A["cRH_max_S0"]:
        r0 = A["cRH_max_S0"]
        V_("c_RH maximo, conjunto S0 (ligacao com M1), malha mais fina", r0["c_RH"], 0.0, 0.01, abs(r0["c_RH"]) <= 0.01,
           "M" if abs(r0["c_RH"]) > 0.01 else "none", nota=f"pior caso {r0['id']}", malha=r0["N"], criterio="|c_RH| <= 1 %")
    n_viol = len(A["viol_va_vb"])
    V_("v_dry dentro de [v_b, v_a] em todas as rodadas (estrito)", n_viol, 0, "0 violacoes", n_viol == 0,
       "D" if n_viol else "none",
       nota=(f"{n_viol} de {len(rows)} fora: " + ", ".join(A["viol_va_vb"][:6])) if n_viol else f"{len(rows)} rodadas",
       criterio="v_b <= v_dry <= v_a", conjunto="S0+S1")
    n_viol_t = len(A["viol_va_vb_tol"])
    V_("v_dry dentro de [v_b, v_a], com a dispersao dos 4 estimadores como incerteza", n_viol_t, 0, "0 violacoes", n_viol_t == 0,
       "D" if n_viol_t else "none", nota="incerteza = max-min dos ajustes (S_l = s_wr/2, 2 sl_film, 1e-6 e integral)",
       criterio="v_b - u <= v_dry <= v_a + u", conjunto="S0+S1")
    V_("beta_f decresce monotonamente com tau a dx fixo (series de 3 niveis)", A["beta_mono_ok"], A["beta_mono_n"],
       "todas as series", A["beta_mono_ok"] == A["beta_mono_n"], "D" if A["beta_mono_ok"] != A["beta_mono_n"] else "none",
       nota=f"{A['beta_mono_ok']} de {A['beta_mono_n']} series monotonas", criterio="beta_f(0,2) > beta_f(0,05) > beta_f(0,0125)")
    rt = A["teto_max_desvio"]
    V_("teto_1D, maior |teto_1D - 1| entre as rodadas", abs(rt["teto_1D"] - 1), 0.0, 1e-3, abs(rt["teto_1D"] - 1) <= 1e-3,
       "M" if abs(rt["teto_1D"] - 1) > 1e-3 else "none", nota=f"pior caso {rt['id']} (teto_1D = {rt['teto_1D']:.6f})",
       malha=rt["N"], criterio="|teto_1D - 1| <= 1e-3")
    ra = A["agua_max_desvio"]
    V_("water_err contra o volume fantasma previsto, maior desvio relativo", abs(ra["agua_razao"]), 0.0, 0.05,
       abs(ra["agua_razao"]) <= 0.05, "M" if abs(ra["agua_razao"]) > 0.05 else "none",
       nota=f"pior caso {ra['id']}: water_err {ra['water_err']:.6g}, previsto {ra['fantasma_pred']:.6g}; identidade exata water_err*|inv0| = int phi (C-q)+ dx + A efluente",
       malha=ra["N"], criterio="<= 5 %")
    # --- achado de modelo
    bS2 = A["beta_S2_tau02"]
    Nf = max(bS2)
    V_("ACHADO: beta_f, S2 (c_w fisico, c_g 0,0263), tau 0,2, malha mais fina", bS2[Nf], 0.1, "> 0,1 => artefato de volume (M)",
       bS2[Nf] <= 0.1, "M" if bS2[Nf] > 0.1 else "none",
       nota="beta_f por N ao dt da matriz: " + ", ".join(f"N={n}: {b:.3f}" for n, b in sorted(bS2.items()))
            + "; NAO convergido em dt: e limite inferior (beta_f cresce quando dt cai; ver linhas de dt efetivo)", malha=Nf,
       criterio="reportado; beta_f > 0,1 e achado de modelo (H3)", conjunto="S2")
    # --- dt: [revisao 1] o "dt a metade" por teto (0,25) nao reduziu o passo efetivo (limitado por cortes de Newton)
    if A["dt_meio"]:
        m = max(A["dt_meio"], key=lambda q: abs(q["rel"]))
        V_("dt a metade por teto (0,25) em c_w = 0,001559: maior variacao de v_dry [INVALIDADA: nao reduziu o dt efetivo]",
           abs(m["rel"]), 0.0, 0.005, None, "none",
           nota="razao do dt efetivo (dt_med): " + "; ".join(f"N={q['N']}: {q['razao_dt_efetivo']:.2f} (v_dry {100 * q['rel']:+.3f} %)"
                                                          for q in A["dt_meio"])
                + "; metrica substituida pelas rodadas com dt efetivo reduzido (linha seguinte)",
           criterio="< 0,5 % (so vale se o dt efetivo cair a metade)", conjunto="S2")
    if A["dt_efetivo"]:
        esc = {}
        for q in A["dt_efetivo"]:
            if q["N"] not in esc or abs(np.log(q["razao_dt_efetivo"] / 0.5)) < abs(np.log(esc[q["N"]]["razao_dt_efetivo"] / 0.5)):
                esc[q["N"]] = q
        m = max(esc.values(), key=lambda q: abs(q["rel"]))
        V_("dt efetivo a ~metade em c_w = 0,001559 (rodada de razao dt_med mais proxima de 0,5 em cada malha): maior variacao de v_dry",
           abs(m["rel"]), 0.0, 0.005, abs(m["rel"]) <= 0.005, "D" if abs(m["rel"]) > 0.005 else "none",
           nota="; ".join(f"N={n}: razao dt_med {q['razao_dt_efetivo']:.2f}, v_dry {100 * q['rel']:+.3f} %, beta_f {q['beta_f_base']:.3f} -> {q['beta_f']:.3f}"
                          for n, q in sorted(esc.items())) + "; todas as rodadas em resultados/analise_sf.json (dt_efetivo)",
           criterio="< 0,5 %", conjunto="S2", malha=m["N"], dt=m["dt_med"])
        mx = max(A["dt_efetivo"], key=lambda q: abs(q["rel"]))
        V_("dt efetivo reduzido em c_w = 0,001559: maior variacao de v_dry entre todas as rodadas dteff (razao dt_med de 0,07 a 0,6)",
           abs(mx["rel"]), 0.0, "registrado (criterio de 0,5 % vale para dt a metade)", None, "D",
           nota="; ".join(f"N={q['N']} razao {q['razao_dt_efetivo']:.2f}: {100 * q['rel']:+.2f} %" for q in A["dt_efetivo"]),
           criterio="registrado", conjunto="S2", malha=mx["N"], dt=mx["dt_med"])
    for rot, chave, nome in (("S2", "dt_efetivo_series", "c_w = 0,001559"), ("cw0.08", "dt_cw008_series", "c_w = 0,08")):
        ser = A[chave]
        if not ser:
            continue
        mxN = max(ser)
        o = ser[mxN]
        if rot == "S2":
            V_(f"beta_f (S2, tau 0,2), N={mxN}, no menor dt testado (teto 0,02) e extrapolacao dt -> 0 (Richardson de ordem 1 nos dois menores dt): limite inferior de 0,434",
               o["beta_f"][0], bS2[mxN], "registrado: beta_f(dt) cresce quando dt cai; 0,434 nao esta convergido em dt", None, "M",
               nota="; ".join(f"N={n}: " + " ".join(f"dt {a:.3g}: {b:.3f}" for a, b in zip(oo["dt_med"], oo["beta_f"]))
                              + (f" -> dt0 (ordem 1) {oo['beta_f_dt0_p1']:.3f}" if oo.get("beta_f_dt0_p1") is not None else "")
                              + (f", ajuste de 3 pontos {oo['beta_f_dt0']:.3f} (p = {oo['ordem_dt']:.2f})" if oo.get("beta_f_dt0") is not None else "")
                              for n, oo in sorted(ser.items())), criterio="registrado", conjunto="S2", malha=mxN, dt=o["dt_med"][0])
        else:
            vmax = 0.0
            for n, oo in ser.items():
                v = oo["v_dry"]
                vmax = max(vmax, abs(v[0] / v[-1] - 1))
            V_("dependencia de v_dry em dt em c_w = 0,08 (S1, c_g 0,0263, tau 0,2): maior variacao entre o menor e o maior dt, entre as malhas",
               vmax, 0.0, "registrado (comparavel a variacao em dx a dt fixo)", None, "D",
               nota="; ".join(f"N={n}: " + " ".join(f"dt {a:.3g}: v {b:.5f} beta {c:.3f}" for a, b, c in zip(oo["dt_med"], oo["v_dry"], oo["beta_f"]))
                              + (f" -> dt0 (ordem 1) beta {oo['beta_f_dt0_p1']:.3f}" if oo.get("beta_f_dt0_p1") is not None else "")
                              + (f", ajuste de 3 pontos {oo['beta_f_dt0']:.3f} (p = {oo['ordem_dt']:.2f})" if oo.get("beta_f_dt0") is not None else "")
                              for n, oo in sorted(ser.items())), criterio="registrado", conjunto="S1 c_w=0,08")
    # --- r_front
    Gpq = A["Gamma_PQ"]
    cand = [q for q in A["r_front"] if abs(q["cw"] - V.CW_FISICO) < 1e-12 and q["beta_f"] < 0.05]
    if cand:
        q = min(cand, key=lambda z: abs(z["beta_f"]))
        # entre os que satisfazem beta_f < 0,05, o de malha mais fina e menor tau
        q = sorted(cand, key=lambda z: (-z["N"], z["tau"]))[0]
        V_("r_front = Gamma_sf/Gamma_PQ (base de massa), c_w = y0, beta_f < 0,05", q["r_front"], 1.0, "[0,99; 1,02]",
           0.99 <= q["r_front"] <= 1.02, "C" if not (0.99 <= q["r_front"] <= 1.02) else "none",
           nota=f"{q['id']}, beta_f = {q['beta_f']:.3f}; em PV r = {q['r_PV']:.4f}; faixa sobre as {len(cand)} rodadas com beta_f < 0,05: "
                f"{min(z['r_front'] for z in cand):.4f} a {max(z['r_front'] for z in cand):.4f}", malha=q["N"],
           criterio="0,99 <= r_front <= 1,02", conjunto="S2")
    else:
        V_("r_front = Gamma_sf/Gamma_PQ (base de massa), c_w = y0, beta_f < 0,05", None, 1.0, "[0,99; 1,02]", None, "none",
           nota="nenhuma rodada com c_w fisico e beta_f < 0,05", criterio="0,99 <= r_front <= 1,02", conjunto="S2")
    # c_w declarado: r_front esperado = Gamma_a(c_w = 0,08)/Gamma_PQ, com Gamma_a = rho (D_a/c_w)/[s_wr(1 - omega_r - c_g)]
    dec = [q for q in A["r_front"] if abs(q["cw"] - 0.08) < 1e-12]
    if dec:
        q = sorted(dec, key=lambda z: z["beta_f"])[0]
        r_dec = [r for r in rows if r["id"] == q["id"]][0]
        est_ = V.estados(__import__("types").SimpleNamespace(s_wr=0.558, c_w=0.08, c_g=V.CG_APARENTE, omega_0=V.S1["omega_0"],
                                                         porosidade=0.3, u_darcy=1.0))
        base = 0.558 * (1.0 - est_["omega_r"] - V.CG_APARENTE)
        r_pred = A["rho_CO2_sobre_rho_w"] * (est_["Da"] / 0.08) / base / Gpq
        ingenuo = V.CW_FISICO / 0.08
        V_("r_front com c_w declarado 0,08 contra a previsao Gamma_a(0,08)/Gamma_PQ", q["r_front"], r_pred, 0.03,
           abs(q["r_front"] / r_pred - 1) <= 0.03, "C",
           nota=f"{q['id']}: r = {q['r_front']:.5f} (beta_f = {q['beta_f']:.3f}); previsao {r_pred:.5f}; a razao simples c_w_fisico/c_w = 1/51,3 = {ingenuo:.5f} "
                f"fica {100 * (r_pred / ingenuo - 1):.1f} % abaixo porque D_a/c_w inclui a parcela c_w(1 - s_wr)", malha=q["N"],
           criterio="~1/51 (classe C); aqui |r/previsao - 1| <= 3 %", conjunto="S1 (c_w declarado)")
    pa = A["Pi_a_sobre_Pi_PQ"]
    V_("Pi_a/Pi_PQ (PV de CO2 por PV seco, limite a contra PHREEQC)", pa, 0.992, 0.005, abs(pa - 0.992) <= 0.005, "E",
       nota=f"Pi_a = {A['Pi_a']:.1f}, Pi_b = {A['Pi_b']:.1f}, Pi_PQ = {A['Pi_PQ']:.1f} (n_int medido); diferenca de base de volume da agua "
            f"(cristal contra volume aparente do sal)", criterio="previsao da matriz 0,992 +- 0,005", conjunto="S2")
    # reproducao do preliminar (S0, c_g = 0, tau 0,2): L = 10 em dx = 0,05 e 0,025
    for N, dxp, vp in ((80, 0.05, 0.47233571490329485), (160, 0.025, 0.46734)):
        rr = sel(rows, conj="S0", cw=0.08, cg=0.0, tau=0.2, N=N, dtf=1.0)
        if rr:
            V_(f"reproducao do preliminar (S0, c_g = 0, tau 0,2, dx = {dxp})", rr[0]["v_dry"], vp, 0.01, abs(rr[0]["v_dry"] / vp - 1) <= 0.01, "none",
               nota="00_mapas/preliminares/prel_frente_seca.jsonl (L = 10, outra janela de ajuste)", malha=N, criterio="1 %", conjunto="S0")
    # --- [revisao 1] checagem de M1 (S0, c_g = 0, c_w = 0,08, tau 0,2, L = 100, 200/400 celulas, v por inventario de agua, t = 10..30)
    fm1 = os.path.join(RES, "m1_check.json")
    if os.path.exists(fm1):
        m1 = json.load(open(fm1))
        for N, vref in ((200, 0.508), (400, 0.496)):
            o = m1.get(str(N))
            if o:
                V_(f"checagem de M1 (S0, c_g = 0, L = 100, N = {N}, dx = {100 / N:g}): v por inventario de agua, t = 10..30",
                   o["v_int"], vref, 0.01, abs(o["v_int"] / vref - 1) <= 0.01, "none",
                   nota=f"M1 reporta {vref} (3 algarismos); v_a = {o['v_a']:.4f}, v_b = {o['v_b']:.4f}, beta_f = {o['beta_f']:.3f}; "
                        f"dt_max = {o['dt_cap']:g}, {o['n_cuts']} cortes", malha=N, criterio="1 % (M1 tem 3 algarismos)", conjunto="S0")
    # --- pre-secagem
    dd = delta_dt.get(80) or delta_dt.get(160)
    lit = [r for r in rows if r["conj"] == "S1" and r["dtf"] == 1.0 and abs(r["cw"] - V.CW_FISICO) < 1e-12 and r["tau"] == 0.2
           and abs(r["cg"] - V.CG_APARENTE) < 1e-12 and r["N"] == max(V.N_LISTA)]
    if lit:
        r = lit[0]
        V_("delta_sf literal (fim do passo em que a celula i seca), S2, tau 0,2, N=320", r["delta_sf"], 0.0, 1e-3,
           r["delta_sf"] <= 1e-3, "D" if r["delta_sf"] > 1e-3 else "none",
           nota=f"dt medio {r['dt_med']:.3g}, dt nos passos de secagem {r['dt_sec']:.3g}; previsto dt_sec v/(2dx) = {r['delta_sf_prev_sec']:.4g} "
                f"(com o dt medio daria {r['delta_sf_prev_dt']:.4g}, que nao e o dt dos eventos); "
                f"maximo {r['delta_sf_max']:.3f}; S_l a jusante (2,5 celulas) = s_wr (min {r['sl_min_adiante']:.6f} s_wr)",
           malha=r["N"], dt=r["dt_med"], criterio="<= 1e-3", conjunto="S2")
    for N, o in sorted(delta_dt.items()):
        V_(f"delta_sf no menor dt testado (dt = {o['dt'][0]:.3g}; N={N}, c_w = 0,08)", o["delta_no_menor_dt"], 0.0, 1e-3,
           o["delta_no_menor_dt"] <= 1e-3, "D" if o["delta_no_menor_dt"] > 1e-3 else "none",
           nota="dt: " + ", ".join(f"{a:.3g}" for a in o["dt"]) + "; delta_sf: " + ", ".join(f"{a:.4f}" for a in o["delta"])
                + f"; dt v/(2dx) (valido para dt >> T): " + ", ".join(f"{a:.4f}" for a in o["previsto"])
                + f"; T = phi0 dx/u = {o['T_enchimento']:.4g}",
           malha=N, criterio="<= 1e-3", conjunto="S1 c_w=0,08")
        V_(f"delta_sf: ordem em dt entre os dois menores dt (N={N}, c_w = 0,08)", o["ordem_dt_menores"], 1.0, ">= 1 (cai a zero com dt)",
           o["ordem_dt_menores"] >= 1.0, "D" if o["ordem_dt_menores"] < 1.0 else "none",
           nota=f"ordem entre os dois maiores dt: {o['ordem_dt_maiores']:.2f}; a ordem tende a 2 para dt << T (enchimento exponencial da celula i com tempo T)",
           malha=N, criterio="p >= 1 (delta_sf -> 0 com dt -> 0)", conjunto="S1 c_w=0,08")
    dpq = pq["delta_PQ_medio_2a_6a"]
    V_("delta_PQ = 1 - W_{i+1}/W0 quando a celula i seca (media das celulas 2 a 6)", dpq, 0.10, "reportado (classe E)", None, "E",
       nota=f"celula 1: {pq['delta_PQ']['1']:.4f}; y_sat/y0 = {pq['y_sat_sobre_y0']:.4f}; c_w constante subestima o CO2 para secar "
            f"a celula da frente e deixa a frente mais abrupta", criterio="reportado como diferenca estrutural (E)")
    return


def trunc_info():
    f = os.path.join(RES, "truncamento_L4_L8.json")
    if not os.path.exists(f):
        return dict(max=float("nan"), casos={}, v02=float("nan"))
    c = json.load(open(f))
    v02 = float("nan")
    try:
        for r in json.load(open(os.path.join(RAIZ, "V02_tracador", "resultados", "veredito.json"))):
            if r.get("metrica") == "e_trunc":
                v02 = float(r["valor"])
    except Exception:
        pass
    return dict(max=max(v["max_diff_todos"] for v in c.values()), casos=c, v02=v02)


# ---------------------------------------------------------------------------
# figuras
# ---------------------------------------------------------------------------
def figuras(runs, rows, A, pqs, anc, delta_dt):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker
    pal = vc.estilo()
    os.makedirs(FIG, exist_ok=True)
    S2 = dict(conj="S1", cw=V.CW_FISICO, cg=V.CG_APARENTE, dtf=1.0)

    # fig1: x_dry(t) para S2, tau 0,2, varias malhas, com retas RH
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for k, (cw, tit) in enumerate([(0.08, "c_w = 0.08 (declared)"), (V.CW_FISICO, "c_w = 0.001559 (aquifer y0)")]):
        for i, N in enumerate((80, 160, 320, 640)):
            rid = V.run_id("S1", cw, V.CG_APARENTE, 0.2, N)
            if rid in runs:
                j, d = runs[rid]
                ax[k].plot(d["t"], d["x_crit1"], color=pal[i], lw=1.3, label=f"N = {N}")
        j0 = next(j for j, d in runs.values() if j["cw"] == cw and j["cg"] == V.CG_APARENTE and j["conj"] == "S1")
        va, vb = j0["estados"]["v_a"], j0["estados"]["v_b"]
        tt = np.linspace(0, j0["t_fim_alvo"], 50)
        ax[k].plot(tt, va * tt, "k--", lw=1, label="$v_a$ (RH, limit a)")
        ax[k].plot(tt, vb * tt, "k:", lw=1, label="$v_b$ (RH, limit b)")
        ax[k].set_xlabel("time (dimensionless)")
        ax[k].set_ylabel("dry-front position $x_{dry}$ (S$_l$ < s$_{wr}$/2)")
        ax[k].set_title(f"{tit}, $\\tau_{{salt}}$ = 0.2", fontsize=9)
        ax[k].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_posicao_frente.png"))
    plt.close(fig)

    # fig2: beta_f contra Da_cel
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    marc = {0.2: "o", 0.05: "s", 0.0125: "^"}
    cores = {0.08: pal[0], 0.02: pal[1], 0.005: pal[2], V.CW_FISICO: pal[3]}
    for r in rows:
        if r["conj"] == "S1" and r["dtf"] == 1.0 and r["cg"] == V.CG_APARENTE:
            ax.scatter(r["Da_cel"], r["beta_f"], marker=marc[r["tau"]], color=cores.get(r["cw"], "gray"), s=22, alpha=0.85)
    for tau, m in marc.items():
        ax.scatter([], [], marker=m, color="k", label=f"$\\tau_{{salt}}$ = {tau:g}")
    for cw, c in cores.items():
        ax.scatter([], [], marker="o", color=c, label=f"c_w = {cw:.4g}")
    ax.set_xscale("log")
    ax.axhline(0.1, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("$Da_{cell}$ = $\\tau_{salt}$ $v_{dry}$ / dx")
    ax.set_ylabel("$\\beta_f$ = ($v_a$ - $v_{dry}$)/($v_a$ - $v_b$)")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_betaf_Da.png"))
    plt.close(fig)

    # fig3: v_dry/v_a contra dx por tau (S2 e c_w=0.08)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for k, cw in enumerate([0.08, V.CW_FISICO]):
        for i, tau in enumerate(V.TAU_LISTA):
            rs = sorted(sel(rows, conj="S1", cw=cw, cg=V.CG_APARENTE, tau=tau, dtf=1.0), key=lambda r: r["N"])
            if rs:
                ax[k].plot([r["dx"] for r in rs], [r["v_dry"] / r["v_a"] for r in rs], "o-", color=pal[i], label=f"$\\tau_{{salt}}$ = {tau:g}")
        r0 = sel(rows, conj="S1", cw=cw, cg=V.CG_APARENTE, tau=0.2, dtf=1.0)[0]
        ax[k].axhline(r0["v_b"] / r0["v_a"], color="k", ls=":", lw=1, label="$v_b/v_a$")
        ax[k].axhline(1.0, color="k", ls="--", lw=1, label="$v_a/v_a$")
        ax[k].set_xscale("log")
        ax[k].set_xlabel("dx")
        ax[k].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax[k].set_ylabel("$v_{dry}/v_a$")
        ax[k].set_title(f"c_w = {cw:.4g}, c_g = 0.0263", fontsize=9)
        ax[k].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_velocidade_malha.png"))
    plt.close(fig)

    # fig4: perfis no tempo final (S2, tau 0.2 e 0.0125, N=320)
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))
    for i, tau in enumerate((0.2, 0.0125)):
        rid = V.run_id("S1", V.CW_FISICO, V.CG_APARENTE, tau, 320)
        if rid not in runs:
            continue
        j, d = runs[rid]
        x = d["x"]
        q = 1 - d["s1_A"] - d["s1_P"]
        om_r = j["estados"]["omega_r"]
        ax[0].plot(x, d["s1_S_l"] / 0.558, color=pal[i], label=f"$\\tau_{{salt}}$ = {tau:g}")
        ax[1].plot(x, d["s1_C"] / q, color=pal[i])
        ax[2].plot(x, d["s1_Sa"] / (0.3 * 0.558 * om_r), color=pal[i])
    ax[0].set_ylabel("S$_l$ / s$_{wr}$")
    ax[1].set_ylabel("C / q")
    ax[2].set_ylabel("Sa / ($\\phi_0$ s$_{wr}$ $\\omega_r$)")
    for a in ax:
        a.set_xlabel("x")
    ax[0].legend(fontsize=8)
    fig.suptitle("Profiles at the final time, c_w = 0.001559, c_g = 0.0263, N = 320", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_perfis.png"))
    plt.close(fig)

    # fig5: identidade da agua
    fig, ax = plt.subplots(figsize=(4.8, 4.4))
    ax.loglog([max(r["fantasma_pred"], 1e-6) for r in rows], [max(r["water_err"], 1e-6) for r in rows], "o", ms=3, color=pal[0])
    lim = [1e-4, 1.0]
    ax.plot(lim, lim, "k--", lw=1)
    ax.set_xlabel("predicted: [$\\int\\phi$(C - q)$_+$ dx + out$_A$] / |inv$_{water,0}$|")
    ax.set_ylabel("measured water_err")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_defeito_agua.png"))
    plt.close(fig)

    # fig6: PHREEQC
    pq = pqs["base"]
    tab = np.genfromtxt(os.path.join(RES, "pq_base.csv"), delimiter=",", names=True)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    for i in range(1, 11):
        m = tab["celula"] == i
        ax[0].plot(tab["CO2_acum_mol"][m] / 1000, tab["W_kgw"][m], color=plt.cm.viridis(i / 11), lw=1.2)
        ax[1].plot(tab["CO2_acum_mol"][m] / 1000, tab["halita_mol"][m], color=plt.cm.viridis(i / 11), lw=1.2)
    ax[0].set_xlabel("cumulative dry CO$_2$ injected (10$^3$ mol)")
    ax[0].set_ylabel("water mass in the cell (kg)")
    ax[1].set_xlabel("cumulative dry CO$_2$ injected (10$^3$ mol)")
    ax[1].set_ylabel("halite in the cell (mol)")
    ints = pq["n_int_mol"]
    ax[2].bar(np.arange(1, len(ints) + 1), ints, color=pal[0])
    ax[2].axhline(pq["n_int_analitico_mol"], color="k", ls="--", lw=1, label="analytic $(W_0/M_w)(1-y_0)/y_0$")
    ax[2].set_ylim(9000, 10000)
    ax[2].set_xlabel("interval between successive dry-outs (cell i to i+1)")
    ax[2].set_ylabel("n$_{int}$ (mol CO$_2$)")
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig6_phreeqc_cadeia.png"))
    plt.close(fig)

    # fig7: pre-secagem delta
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.9))
    dp = pq["delta_PQ"]
    ax[0].plot([int(k) for k in dp], [100 * v for v in dp.values()], "o-", color=pal[1], label="PHREEQC $\\delta_{PQ}$")
    ax[0].axhline(0.0, color=pal[0], label="saltfines, limit dt $\\to$ 0")
    ax[0].set_xlabel("cell i that dries")
    ax[0].set_ylabel("water already lost by cell i+1 (%)")
    ax[0].legend(fontsize=8)
    for k, (N, o) in enumerate(sorted(delta_dt.items())):
        ax[1].plot(o["dt"], o["delta"], "o-", color=pal[k], label=f"measured, N = {N}")
        ax[1].plot(o["dt"], o["previsto"], "x--", color=pal[k], label=f"$dt\\,v/(2dx)$, N = {N}")
    ax[1].set_xlabel("time step dt")
    ax[1].set_ylabel("$\\delta_{sf}$ (end of the step in which cell i dries)")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig7_presecagem.png"))
    plt.close(fig)

    # fig9 [revisao 1]: beta_f contra o dt efetivo (S2 e c_w = 0,08)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for k, (chave, tit) in enumerate((("dt_efetivo_series", "c_w = 0.001559 (aquifer y0), $\\tau_{salt}$ = 0.2"),
                                      ("dt_cw008_series", "c_w = 0.08 (declared), $\\tau_{salt}$ = 0.2"))):
        for i, (N, o) in enumerate(sorted(A[chave].items())):
            ax[k].plot(o["dt_med"], o["beta_f"], "o-", color=pal[i], label=f"N = {N}")
            if o.get("beta_f_dt0_p1") is not None:
                ax[k].plot([0], [o["beta_f_dt0_p1"]], "*", color=pal[i], ms=9)
        ax[k].plot([], [], "*", color="k", ms=8, label="dt $\\to$ 0, order-1 extrapolation")
        ax[k].set_xscale("symlog", linthresh=1e-3)
        ax[k].set_xlabel("effective time step (mean dt of the run)")
        ax[k].set_ylabel("$\\beta_f$ = ($v_a$ - $v_{dry}$)/($v_a$ - $v_b$)")
        ax[k].set_title(tit, fontsize=9)
        ax[k].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig9_betaf_dt.png"))
    plt.close(fig)

    # fig8: r_front
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    for k, (cw, c) in enumerate(cores.items()):
        pts = [q for q in A["r_front"] if abs(q["cw"] - cw) < 1e-12]
        ax.scatter([q["beta_f"] for q in pts], [q["r_front"] for q in pts], color=c, s=20, label=f"c_w = {cw:.4g}")
    ax.axhspan(0.99, 1.02, color="0.85")
    ax.axvline(0.05, color="gray", ls="--", lw=0.8)
    ax.set_yscale("log")
    ax.set_xlabel("$\\beta_f$")
    ax.set_ylabel("$r_{front}$ = $\\Gamma_{sf}/\\Gamma_{PQ}$ (mass basis)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig8_rfront.png"))
    plt.close(fig)


def fmt(v, n=4):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "-"
    if isinstance(v, (int, np.integer)):
        return str(v)
    a = abs(v)
    if a != 0 and (a < 1e-3 or a >= 1e5):
        return f"{v:.{n - 1}e}".replace(".", ",")
    return f"{v:.{n}g}".replace(".", ",")


def md(cab, linhas):
    s = "| " + " | ".join(cab) + " |\n|" + "|".join("---" for _ in cab) + "|\n"
    for l in linhas:
        s += "| " + " | ".join(str(x) for x in l) + " |\n"
    return s


def tabelas_md(rows, A, pqs, delta_dt):
    T = {}
    pq = pqs["base"]
    L = []
    for i in range(1, 8):
        ap = pq["aposentadorias"].get(str(i))
        L.append([i, fmt(ap["CO2_mol"], 6) if ap else "-", fmt(pq["n_int_mol"][i - 1], 5) if i - 1 < len(pq["n_int_mol"]) else "-",
                  fmt(pq["delta_PQ"].get(str(i)), 3), fmt(pq["halita_final_mol"][str(i)], 5), fmt(pq["W_final_kg"][str(i)] * 1000, 3)])
    for i in (8, 9, 10):
        L.append([i, "-", "-", "-", fmt(pq["halita_final_mol"][str(i)], 5), fmt(pq["W_final_kg"][str(i)] * 1000, 4)])
    T["pq"] = md(["celula", "CO2 acumulado na secagem (mol)", "intervalo ate a celula i (mol)", "delta_PQ da celula i+1", "halita final (mol)", "W final (g)"], L)
    L = []
    for r in rows:
        L.append([r["id"], r["N"], fmt(r["tau"], 3), fmt(r["v_dry"], 5), fmt(r["v_b"], 5), fmt(r["v_a"], 5), fmt(r["beta_f"], 3),
                  fmt(r["Da_cel"], 3), fmt(r["c_RH"], 2), fmt(r["Cq_med"], 5), fmt(r["teto_1D"], 6), fmt(r["agua_razao"], 2), r["n_cuts"]])
    T["sf"] = md(["rodada", "N", "tau", "v_dry", "v_b", "v_a", "beta_f", "Da_cel", "c_RH", "C/q medio", "teto_1D", "water_err/previsto - 1", "cortes"], L)
    L = []
    for k, o in A["richardson_v"].items():
        xo = o["x_int_final"]
        L.append([k.replace("'", ""), " / ".join(fmt(v, 5) for v in o["valores"].values()), fmt(o.get("p_obs_80_160_320"), 3),
                  fmt(xo.get("p_obs_80_160_320"), 3), fmt(o["v_b"], 5), fmt(o["v_a"], 5)])
    T["rich"] = md(["(conj, c_w, c_g, tau)", "v_dry em N = 80 / 160 / 320 [/ 640]", "ordem de v_dry (80-160-320)", "ordem de x_dry(t_fim)", "v_b", "v_a"], L)
    L = []
    for d in A["beta_mono_detalhe"]:
        L.append([d["conj"], fmt(d["cw"], 4), fmt(d["cg"], 3), d["N"], " > ".join(fmt(b, 3) for b in d["beta_f"]), "sim" if d["monotono"] else "NAO"])
    T["mono"] = md(["conj", "c_w", "c_g", "N", "beta_f em tau = 0,2; 0,05; 0,0125", "monotono"], L)
    L = []
    for q in sorted(A["r_front"], key=lambda z: (z["cw"], z["tau"], z["N"])):
        L.append([q["id"], fmt(q["beta_f"], 3), fmt(q["r_front"], 5), fmt(q["r_PV"], 5)])
    T["rfront"] = md(["rodada (c_g aparente)", "beta_f", "r_front (massa)", "r_PV"], L)
    L = []
    for N, o in sorted(delta_dt.items()):
        for a_, b_, c_, i_ in zip(o["dt"], o["delta"], o["previsto"], o["ids"]):
            L.append([N, i_, fmt(a_, 4), fmt(b_, 4), fmt(c_, 4)])
    T["ddt"] = md(["N", "rodada", "dt medio", "delta_sf medido", "dt v/(2dx)"], L)
    L = [[q["N"], fmt(q["teto"], 3), fmt(q["razao_teto"], 2), fmt(q["dt_med"], 3), fmt(q["razao_dt_efetivo"], 2), q["n_cuts"],
          fmt(q["v_base"], 6), fmt(q["v_dry"], 6), fmt(100 * q["rel"], 3) + " %", fmt(q["beta_f_base"], 3), fmt(q["beta_f"], 3)]
         for q in sorted(A["dt_meio"] + A["dt_efetivo"], key=lambda z: (z["N"], -z["teto"]))]
    T["dt"] = md(["N", "teto de dt", "razao do teto", "dt_med", "razao do dt efetivo", "cortes", "v_dry (base)", "v_dry", "variacao", "beta_f (base)", "beta_f"], L)
    for chave, nome in (("dt_efetivo_series", "dtS2"), ("dt_cw008_series", "dtcw008")):
        L = []
        for N, o in sorted(A[chave].items()):
            for i_, a_, b_, c_, d_, e_ in zip(o["ids"], o["dt_med"], o["dt_sec"], o["v_dry"], o["beta_f"], o["n_cuts"]):
                L.append([N, i_, fmt(a_, 3), fmt(b_, 3), fmt(c_, 6), fmt(d_, 3), e_])
            if o.get("beta_f_dt0_p1") is not None:
                L.append([N, "extrapolacao dt -> 0, ordem 1 (dois menores dt)", "0", "-", fmt(o["v_dry_dt0_p1"], 6), fmt(o["beta_f_dt0_p1"], 3), "-"])
            if o.get("beta_f_dt0") is not None:
                L.append([N, "extrapolacao dt -> 0, ajuste v0 + a dt^p (p = " + fmt(o["ordem_dt"], 3) + ")", "0", "-", fmt(o["v_dry_dt0"], 6), fmt(o["beta_f_dt0"], 3), "-"])
        T[nome] = md(["N", "rodada", "dt_med", "dt nos passos de secagem", "v_dry", "beta_f", "cortes"], L)
    L = [[d_["conj"], fmt(d_["cw"], 4), fmt(d_["cg"], 3), d_["N"], " ; ".join(fmt(b, 3) for b in d_["beta_f"]),
          fmt(d_["r_05_02"], 3), fmt(d_["r_0125_05"], 3)] for d_ in A["beta_razoes_tau"]]
    T["razoes_tau"] = md(["conj", "c_w", "c_g", "N", "beta_f (tau 0,2; 0,05; 0,0125)", "beta(0,05)/beta(0,2)", "beta(0,0125)/beta(0,05)"], L)
    return T


def main():
    anc = V.ancoras()
    runs = carrega()
    print(len(runs), "rodadas saltfines")
    pqs = {t: json.load(open(os.path.join(RES, f"pq_resumo_{t}.json")))["dados"] for t in ("base", "dn100", "n15")}
    pqs["bateria"] = json.load(open(os.path.join(RES, "pq_ponte_bateria.json")))["dados"]
    rows = tabela(runs, anc)
    vc.grava(TESTE, "metricas_sf", rows)
    A, finest = analisa(rows, pqs, anc, trunc_info())
    delta_dt = refino_delta_dt(rows)
    trunc = trunc_info()
    veredito(rows, A, pqs, anc, trunc, delta_dt)
    vc.grava(TESTE, "analise_sf", dict(A=A, delta_dt=delta_dt), csv=False)
    figuras(runs, rows, A, pqs, anc, delta_dt)
    T = tabelas_md(rows, A, pqs, delta_dt)
    with open(os.path.join(RES, "tabelas_leiame.md"), "w") as fh:
        for k, v in T.items():
            fh.write(f"<!-- {k} -->\n{v}\n")
    print(vc.tabela_veredito_md(TESTE))


if __name__ == "__main__":
    main()
