# -*- coding: utf-8 -*-
"""V06 - metricas, criterios, veredito e figuras.

Uso (depois de gera_pqi.py, roda_phreeqc.py e roda_saltfines.py all):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V06_dissolucao_mineral
    python3 compara.py

Le apenas resultados/ (CSV/JSON gravados pelos dois lados) e V01_ancoras/resultados. Escreve:
  resultados/metricas_phreeqc.json, metricas_saltfines.json, metricas_comparacao.json, veredito.json
  figuras/fig1..fig7 (PNG, fundo branco, 200 dpi, rotulos em ingles)

Definicoes (todas as posicoes em unidades de comprimento do saltfines, L = 5; celulas = x/dx):
  v = u/phi0 = 1/0.3 (saltfines) e 1 celula por shift (PHREEQC).
  x_f (inventario)   saltfines: sum(D) dx / D_max ;  PHREEQC: sum(n_cal - calcita)/n_cal em celulas * dx
  x_f (meia altura)  primeiro cruzamento de D = D_max/2 (calcita = n_cal/2) interpolado entre centros de celula
  v_f/v              inclinacao do ajuste linear de x_f(t) para t >= 3 (= 2 PV, 1 PV = phi0 L/u = 1.5);
                     para a configuracao DEF (frente sai em t ~ 1.7), janela t em [0.45, 1.35]
  RH_sf              dc/(n + dc), dc = c_e c_inlet/c_g, n = gamma D_max/phi0
  RH_corr            RH_sf com o CO2 que enche a porosidade criada atras da frente (acoplamento C-phi):
                     C_a = C_b (u - v_f phi_b)/(u - v_f phi_a), iterado junto com v_f
  RH_PQ              dCa/(n_cal + dCa), dCa = Ca a jusante da frente (coluna, alpha = 0)
  rel_RH             (v_f/v)_sf / RH_sf - 1 ;  rel_P = (v_f/v)_sf / (v_f/v)_PQ(alpha = 0, mesmo N) - 1
  E                  (dissolvido - dissolvido previsto pela RH)/previsto no mesmo tempo:
                     saltfines x_f(t)/(RH v t) - 1 ; PHREEQC sum(n_cal - calcita)/n_cal /(RH_PQ shift) - 1.
                     Criterio de E_sf: 2 PV (t = 3), inicio da janela de ajuste da matriz (fixado apos a auditoria r1;
                     a versao anterior usava o fim da rodada, escolhido depois de ver a serie). O fim da rodada (t = 20.1,
                     13.4 PV, contra RH_corr) e suplementar; valores a 6 e 13 PV ficam nas notas.
  largura            x(D = 0.1 D_max) - x(D = 0.9 D_max) no perfil de t = 19.5 (13 PV), interpolada
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import glob
import json
import math
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V06"

L = 5.0
PHI0 = 0.30
U = 1.0
V = U / PHI0
NS = (50, 100, 200)
NS_DEF = (50, 100, 200, 400, 800)
JANELA_A = (3.0, 1e9)
JANELA_DEF = (0.45, 1.35)

MAN = json.load(open(os.path.join(AQUI, "pqi", "manifesto_pqi.json")))
NCAL = MAN["n_cal"]
V01 = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]["pitzer_150atm"]
V_CAL = 36.9
V_B0 = V01["v_b0"]
N_VOL = 0.05 / 0.30


# ---------------------------------------------------------------------------
# leitura
# ---------------------------------------------------------------------------
def carrega(nome):
    return json.load(open(os.path.join(RES, nome + ".json")))


def pq_rows(nome):
    return carrega("phreeqc_" + nome)["dados"]


def pq_por_shift(rows, alpha=None):
    """{shift: dict de arrays por celula} (ordenado por celula); filtra alpha se dado."""
    out = {}
    for r in rows:
        if alpha is not None and abs(r["alpha_m"] - alpha) > 1e-9:
            continue
        out.setdefault(r["shift"], []).append(r)
    res = {}
    for s, lst in out.items():
        lst.sort(key=lambda r: r["cell"])
        res[s] = {"cal": np.array([r["calcita_mol/kgw"] for r in lst]),
                  "ca": np.array([r["Ca_mol/kgw"] for r in lst]),
                  "ph": np.array([r["pH"] for r in lst])}
        for k in ("C4_mol/kgw", "C_mol/kgw"):
            if k in lst[0]:
                res[s]["c4"] = np.array([r[k] for r in lst])
    return res


def frente_meia_celulas(cal, n):
    """Posicao (em celulas) de calcita = n/2: centro da celula i-1 mais fracao (convencao de C2_analise.py)."""
    idx = np.where(cal >= n / 2)[0]
    if idx.size == 0:
        return float(len(cal))
    i = int(idx[0])
    if i == 0:
        return 0.0
    f = (n / 2 - cal[i - 1]) / (cal[i] - cal[i - 1])
    return i - 0.5 + f


def pq_serie(rows, n, N, alpha):
    pp = pq_por_shift(rows, alpha)
    sh = np.array(sorted(pp))
    dis = np.array([(n - pp[s]["cal"]).sum() / n for s in sh])
    half = np.array([frente_meia_celulas(pp[s]["cal"], n) for s in sh])
    dx = L / N
    return {"shift": sh, "t": sh * PHI0 * dx / U, "dis_cel": dis, "half_cel": half, "pp": pp}


def ajuste(t, x, janela):
    m = (t >= janela[0]) & (t <= janela[1])
    b, a = np.polyfit(t[m], x[m], 1)
    return float(b), float(a), int(m.sum())


def sf_carrega(cfg, N):
    d = carrega(f"sf_{cfg}_N{N:03d}_serie")
    s = d["dados"]
    arr = {k: np.array([r[k] for r in s], float) for k in s[0]}
    return arr, d["meta"]


def sf_perfis(cfg, N):
    p = carrega(f"sf_{cfg}_N{N:03d}_perfis")["dados"]
    ts = sorted(set(r["t"] for r in p))
    out = {}
    for t in ts:
        lst = [r for r in p if r["t"] == t]
        out[t] = {k: np.array([r[k] for r in lst]) for k in lst[0]}
    return out


def cruzamento(x, y, nivel, desde_entrada=True):
    """x onde y cai abaixo de `nivel` (primeiro cruzamento a partir da entrada), interpolado."""
    idx = np.where(y < nivel)[0]
    if idx.size == 0:
        return float("nan")
    i = int(idx[0])
    if i == 0:
        return float(x[0])
    return float(x[i - 1] + (y[i - 1] - nivel) / (y[i - 1] - y[i]) * (x[i] - x[i - 1]))


def largura_10_90(x, frac_dissolvida):
    """frac_dissolvida cai de 1 (atras) a 0 (a frente): largura entre 90 % e 10 %."""
    return cruzamento(x, frac_dissolvida, 0.1) - cruzamento(x, frac_dissolvida, 0.9)


def rh_corr(cfg_meta, p):
    """RH com o acoplamento C-phi (ver cabecalho). Devolve (v_f/v, C_a/C_b)."""
    u, phi0 = U, PHI0
    Dmax = cfg_meta["Dmax"]
    gam = p["gamma_diss"]
    ce = p["c_e"]
    cg = p["c_g"]
    Cb = p["c_inlet"]
    phib = phi0 + Dmax
    vf = 0.0
    for _ in range(200):
        Ca = Cb * (u - vf * phib) / (u - vf * phi0)
        ceq = ce * Ca / cg
        vf = u * ceq / (gam * Dmax + phi0 * ceq)
    return vf * phi0 / u, Ca / Cb


# ---------------------------------------------------------------------------
# PHREEQC
# ---------------------------------------------------------------------------
def metricas_phreeqc():
    out = {"n_cal": NCAL, "colunas": {}}
    # procedimento: bateria C2 rerodada
    rows = pq_rows("C2_frente_calcita_eq")
    pp = pq_por_shift(rows, 0.0)
    s = max(pp)
    cal = pp[s]["cal"]
    out["bateria_C2"] = {"shift": s, "celulas_dissolvidas": float((7.13 - cal).sum() / 7.13),
                         "frente_meia_celulas": frente_meia_celulas(cal, 7.13), "dCa": float(pp[s]["ca"][-1]),
                         "vf_v": float(pp[s]["ca"][-1] / (7.13 + pp[s]["ca"][-1]))}
    rows = pq_rows("C2_frente_calcita_eq_acelerada")
    exc = {}
    p0 = pq_por_shift(rows, 0.0)
    d0 = float((0.25 - p0[100]["cal"]).sum() / 0.25)
    exc["celulas_alpha0"] = d0
    for a in (0.015, 0.02, 0.03):
        pa = pq_por_shift(rows, a)
        da = float((0.25 - pa[100]["cal"]).sum() / 0.25)
        exc["celulas_" + str(a)] = da
        exc[str(a)] = (da - d0) / d0
    out["bateria_C2_acelerada_excesso_2VP"] = exc
    # colunas
    for N in NS:
        dx = L / N
        r = {}
        for nome, alpha in (("a0", 0.0), ("adx", dx)):
            rows = pq_rows(f"v06_C2_50C_N{N:03d}_{nome}")
            ser = pq_serie(rows, NCAL, N, None)
            b, a0, nfit = ajuste(ser["shift"].astype(float), ser["dis_cel"], (2 * N, 1e12))
            bh, ah, _ = ajuste(ser["shift"].astype(float), ser["half_cel"], (2 * N, 1e12))
            last = ser["pp"][max(ser["pp"])]
            dca = float(last["ca"][-1])
            rh = dca / (NCAL + dca)
            sh = ser["shift"].astype(float)
            Etab = {}
            for pv in (2, 6, 13):
                k = int(np.argmin(abs(sh - pv * N)))
                Etab[str(pv)] = {"shift": float(sh[k]), "E_RH": float(ser["dis_cel"][k] / (rh * sh[k]) - 1.0)}
            r[nome] = {"alpha": alpha, "vf_v_inv": b, "vf_v_half": bh, "intercepto_cel": a0, "n_ajuste": nfit,
                       "dCa": dca, "RH_PQ": rh, "dis_final": float(ser["dis_cel"][-1]),
                       "shift_final": float(sh[-1]), "E_RH_final": float(ser["dis_cel"][-1] / (rh * sh[-1]) - 1.0),
                       "E_RH": Etab, "pH_montante": float(last["ph"][0]), "pH_jusante": float(last["ph"][-1]),
                       "diff_meia_inv_cel": float(np.max(np.abs(ser["half_cel"][sh >= 2 * N] -
                                                           ser["dis_cel"][sh >= 2 * N])))}
            r[nome]["serie"] = {"shift": sh.tolist(), "dis_cel": ser["dis_cel"].tolist(),
                                "half_cel": ser["half_cel"].tolist()}
        # excesso em relacao a alpha = 0
        ra, rb = r["a0"], r["adx"]
        sa = pq_serie(pq_rows(f"v06_C2_50C_N{N:03d}_a0"), NCAL, N, None)
        sb = pq_serie(pq_rows(f"v06_C2_50C_N{N:03d}_adx"), NCAL, N, None)
        sh = sa["shift"].astype(float)
        E0 = {}
        for pv in (2, 6, 13):
            k = int(np.argmin(abs(sh - pv * N)))
            E0[str(pv)] = float(sb["dis_cel"][k] / sa["dis_cel"][k] - 1.0)
        E0["final"] = float(sb["dis_cel"][-1] / sa["dis_cel"][-1] - 1.0)
        # largura 10-90 em celulas (no ultimo shift)
        x = (np.arange(N) + 0.5) * dx
        wa = largura_10_90(x, 1.0 - sa["pp"][max(sa["pp"])]["cal"] / NCAL * 0 - sa["pp"][max(sa["pp"])]["cal"] / NCAL)
        wb = largura_10_90(x, 1.0 - sb["pp"][max(sb["pp"])]["cal"] / NCAL * 0 - sb["pp"][max(sb["pp"])]["cal"] / NCAL)
        # frac_dissolvida = 1 - cal/n  (1 atras da frente, 0 a frente); a funcao acima recebe essa fracao
        wa = largura_10_90(x, 1.0 - sa["pp"][max(sa["pp"])]["cal"] / NCAL)
        wb = largura_10_90(x, 1.0 - sb["pp"][max(sb["pp"])]["cal"] / NCAL)
        r["E_alpha0"] = E0
        r["largura_cel"] = {"a0": wa / dx, "adx": wb / dx}
        r["tail_excess_mol"] = float((sa["pp"][max(sa["pp"])]["cal"] - sb["pp"][max(sb["pp"])]["cal"])[N // 2])
        out["colunas"][str(N)] = r
    # diagnostico de duas simulacoes no mesmo arquivo (N = 200): [0, dx], [dx, 0], [dx, dx] e as isoladas
    diag = {}
    for nome in ("v06_C2_50C_N200_a0", "v06_C2_50C_N200_adx", "v06_C2_50C_N200_2sims",
                 "v06_C2_50C_N200_2sims_troca", "v06_C2_50C_N200_2sims_igual"):
        try:
            rows = pq_rows(nome)
        except OSError:
            continue
        for sim in sorted(set(r["sim"] for r in rows)):
            rr = [r for r in rows if r["sim"] == sim]
            sh = max(r["shift"] for r in rr)
            cal = np.array([r["calcita_mol/kgw"] for r in sorted((r for r in rr if r["shift"] == sh), key=lambda r: r["cell"])])
            diag.setdefault(nome, []).append({"sim_no": sim, "alpha_m": rr[0]["alpha_m"], "shift": sh,
                                              "celulas_dissolvidas": float((NCAL - cal).sum() / NCAL)})
    out["diagnostico_2sims_N200"] = diag
    # linearidade
    rows = pq_rows("v06_batch_linearidade")
    bat = {}
    for r in rows:
        if r.get("state") == "react":
            bat[round(r["frac"], 6)] = {"ca": r["ca"], "c4": r["c4"]}
    ca1 = bat[1.0]["ca"]
    out["linearidade_batch"] = {str(f): {"Ca": v["ca"], "razao": v["ca"] / ca1, "C4": v["c4"]}
                                for f, v in sorted(bat.items())}
    pp = pq_por_shift(pq_rows("v06_C2_50C_lin25_N100_a0"), 0.0)
    s = max(pp)
    ca25 = float(pp[s]["ca"][-1])
    ca100 = out["colunas"]["100"]["a0"]["dCa"]
    ser25 = pq_serie(pq_rows("v06_C2_50C_lin25_N100_a0"), NCAL, 100, None)
    b25, _, _ = ajuste(ser25["shift"].astype(float), ser25["dis_cel"], (200, 1e12))
    out["linearidade_coluna"] = {"dCa_25": ca25, "dCa_100": ca100, "razao_dCa": ca25 / ca100,
                                 "vf_v_25": b25, "RH_PQ_25": ca25 / (NCAL + ca25)}
    return out


# ---------------------------------------------------------------------------
# saltfines
# ---------------------------------------------------------------------------
def metricas_saltfines(pq):
    out = {}
    for cfg in ("A", "A_eps2", "A_dCa", "A_vb0", "A_vb0open", "A_lin25", "DEF"):
        arqs = sorted(glob.glob(os.path.join(RES, f"sf_{cfg}_N*_serie.json")))
        for a in arqs:
            N = int(os.path.basename(a).split("_N")[1][:3])
            ser, meta = sf_carrega(cfg, N)
            p = carrega(f"sf_{cfg}_N{N:03d}_serie")["meta"]["params"]
            janela = JANELA_DEF if cfg == "DEF" else JANELA_A
            b, a0, nfit = ajuste(ser["t"], ser["xf_inv"], janela)
            bh, ah, _ = ajuste(ser["t"], ser["xf_half"], janela)
            vf_v = b / V
            vf_v_h = bh / V
            rh = meta["RH"]
            rhc, ratio_c = rh_corr(meta, p)
            dx = L / N
            t = ser["t"]
            E = {}
            for pv in (2, 6, 13):
                k = int(np.argmin(abs(t - pv * 1.5)))
                E[str(pv)] = float(ser["xf_inv"][k] / (rh * V * t[k]) - 1.0)
            Efinal = float(ser["xf_inv"][-1] / (rh * V * t[-1]) - 1.0)
            Ec = {}
            for pv in (2, 6, 13):
                k = int(np.argmin(abs(t - pv * 1.5)))
                Ec[str(pv)] = float(ser["xf_inv"][k] / (rhc * V * t[k]) - 1.0)
            k2 = int(np.argmin(abs(t - 2 * 1.5)))
            E2_xf = float(ser["xf_inv"][k2])
            Ec_final = float(ser["xf_inv"][-1] / (rhc * V * t[-1]) - 1.0)
            dts = np.diff(np.concatenate([[0.0], t]))
            ic = np.where(dts < 0.999 * meta["dt"])[0]
            cortes_dt = [{"passo": int(i + 1), "t_fim_do_passo": float(t[i]), "dt": float(dts[i])} for i in ic]
            m = t >= (1.5 * 2 if cfg != "DEF" else JANELA_DEF[0])
            diffcel = float(np.max(np.abs(ser["xf_half"][m] - ser["xf_inv"][m])) / dx)
            perf = sf_perfis(cfg, N)
            tl = max(perf)
            pl = perf[tl]
            Dmax = meta["Dmax"]
            w = largura_10_90(pl["x"], pl["D"] / Dmax)
            ih = int(np.searchsorted(pl["x"], cruzamento(pl["x"], pl["D"], 0.5 * Dmax))) + 4
            plato_M = float(np.median(pl["M"][ih:])) if ih < N - 2 else float("nan")
            plato_C = float(np.median(pl["C"][ih:])) if ih < N - 2 else float("nan")
            bal = ser["balanco_phiM_gD"]
            escala = max(np.max(np.abs(ser["D_tot"])) * p["gamma_diss"], 1e-30)
            out.setdefault(cfg, {})[str(N)] = {
                "N": N, "dx": dx, "dt": meta["dt"], "n_steps": meta["n_steps"], "n_cuts": meta["n_cuts"],
                "Da_celula": meta["Da_celula"], "courant_total": meta["courant"]["total"],
                "vf_v_inv": vf_v, "vf_v_half": vf_v_h, "RH": rh, "RH_corr": rhc, "Ca_over_Cb": ratio_c,
                "rel_RH": vf_v / rh - 1.0, "rel_RH_corr": vf_v / rhc - 1.0, "intercepto": a0, "n_ajuste": nfit,
                "E_final": Efinal, "E": E, "E2_xf": E2_xf, "E_corr_final": Ec_final, "E_corr": Ec, "cortes_dt": cortes_dt,
                "t_saida_frente": float(L / (vf_v * V)), "diff_meia_inv_cel": diffcel,
                "largura": w, "largura_cel": w / dx, "t_perfil": tl,
                "plato_M": plato_M, "plato_C": plato_C, "fechamento_M_sobre_C": plato_M / plato_C,
                "c_e_sobre_c_g": p["c_e"] / p["c_g"], "c_eq_nominal": meta["c_eq_nominal"],
                "balanco_max_rel": float(np.max(np.abs(bal)) / escala),
                "M_saida_final": float(ser["M_saida"][-1]), "D_min": float(ser["D_min_campo"].min()),
                "phi_max": float(ser["phi_max_campo"].max()),
                "xf_final": float(ser["xf_inv"][-1]), "t_final": float(t[-1]),
                "cfg": {k: v for k, v in meta["cfg_params"].items()}, "c_e": p["c_e"],
                "gamma_diss": p["gamma_diss"], "phi_max_ratio": p["phi_max_ratio"], "eps_diss": p["eps_diss"],
                "c_inlet": p["c_inlet"], "n_saltfines": meta["n_saltfines"]}
    return out


# ---------------------------------------------------------------------------
# comparacao e veredito
# ---------------------------------------------------------------------------
def pct(x):
    return f"{100 * x:+.3f} %"


def decompoe_rel_p(pq, A):
    """Decomposicao de RH_sf/RH_PQ - 1 (leitura A) em efeito de BASE de volume e efeito aberto x fechado de Ca.
    c_e(V01) = Ca_aberto * V_cal / V_b com V_b = V_cal Ca_aberto/c_e_abs (salmoura saturada em CO2 e com Ca);
    n usa v_b0 (salmoura de formacao sem CO2). Passos (todos em RH = c/(n + c), n = n_vol):
      RH_sf     c = c_e_abs                       (Ca aberto, base V_b)
      RH_base   c = Ca_aberto V_cal / v_b0        (so a base trocada)
      RH_PQ     c = dCa_coluna V_cal / v_b0       (base e Ca fechado) = dCa/(n_cal + dCa)
    """
    ca_ab = V01["Ca_abs_calcite_m0"]
    ce_abs = V01["c_e_abs_calcite_m0"]
    dca = pq["colunas"]["100"]["a0"]["dCa"]
    n = N_VOL
    rh = lambda c: c / (n + c)  # noqa: E731
    c_sf, c_base, c_pq = ce_abs, ca_ab * V_CAL / V_B0, dca * V_CAL / V_B0
    V_b = V_CAL * ca_ab / ce_abs
    return {"Ca_aberto_V01": ca_ab, "dCa_coluna": dca, "V_b": V_b, "v_b0": V_B0,
            "c_base": c_sf / c_base - 1.0, "c_aberto_fechado": ca_ab / dca - 1.0,
            "rh_base": rh(c_sf) / rh(c_base) - 1.0, "rh_aberto_fechado": rh(c_base) / rh(c_pq) - 1.0,
            "rh_total": rh(c_sf) / rh(c_pq) - 1.0, "RH_sf": rh(c_sf), "RH_base": rh(c_base), "RH_PQ_equiv": rh(c_pq),
            "RH_PQ_medido": pq["colunas"]["100"]["a0"]["RH_PQ"]}


def compara(pq, sf):
    vc.limpa_veredito(TESTE)
    ver = lambda *a, **k: vc.veredito(TESTE, *a, **k)  # noqa: E731
    cmp_ = {}

    # --- procedimento: C2 da bateria rerodado ------------------------------------------------
    b = pq["bateria_C2"]
    ver("C2_bateria_celulas_dissolvidas_20VP", b["celulas_dissolvidas"], 5.0420, 1e-3, abs(b["celulas_dissolvidas"] - 5.0420) <= 1e-3,
        "none", nota=f"M2: 5.0420 (local), 5.0279 (bateria, PHREEQCi 3.9). Mesmo CLI 3.8.6: deve repetir. Meia altura: {b['frente_meia_celulas']:.4f}",
        criterio="|valor - 5.0420| <= 1e-3 celulas", grupo="procedimento")
    ver("C2_bateria_dCa", b["dCa"], 0.036154, 1e-3, abs(b["dCa"] / 0.036154 - 1) <= 1e-3, "none",
        nota="M2: dCa local 0.03615; bateria 0.03605", criterio="rel <= 0.1 %", grupo="procedimento")
    ex = pq["bateria_C2_acelerada_excesso_2VP"]
    ref = {"celulas_alpha0": 12.718, "celulas_0.015": 13.703, "celulas_0.03": 14.149}
    dev = max(abs(ex[k] / v - 1) for k, v in ref.items())
    ver("C2_acelerada_celulas_dissolvidas_2VP", dev, 0.0, 1e-3, dev <= 1e-3, "none",
        nota=(f"celulas dissolvidas em 2 VP (alpha = 0 / 0.015 / 0.03): {ex['celulas_alpha0']:.3f} / {ex['celulas_0.015']:.3f} / {ex['celulas_0.03']:.3f} "
              f"contra M2 (local) 12.718 / 13.703 / 14.149; excesso por dispersao {pct(ex['0.015'])}, {pct(ex['0.02'])}, {pct(ex['0.03'])}"),
        criterio="max |valor/M2 - 1| <= 0.1 %", grupo="procedimento")

    # --- PHREEQC: lei de RH (autoconsistencia) -------------------------------------------------
    for N in NS:
        c = pq["colunas"][str(N)]["a0"]
        rel = c["vf_v_inv"] / c["RH_PQ"] - 1
        ver(f"PQ_vf_v_contra_RH_N{N}", c["vf_v_inv"], c["RH_PQ"], 0.005, abs(rel) <= 0.005, "none", malha=N,
            nota=f"alpha = 0; desvio {pct(rel)}; dCa = {c['dCa']:.6f} mol/kgw; intercepto {c['intercepto_cel']:.4f} celulas",
            criterio="|rel| <= 0.5 % (checagem do lado PHREEQC)", grupo="procedimento")

    # --- saltfines: configuracao A -------------------------------------------------------------
    A = sf["A"]
    vfs, rhs = [], []
    dec = decompoe_rel_p(pq, A)
    cmp_["decomposicao_rel_P"] = dec
    for N in NS:
        a = A[str(N)]
        pa = pq["colunas"][str(N)]["a0"]
        rel_rh = a["rel_RH"]
        rel_p = a["vf_v_inv"] / pa["vf_v_inv"] - 1
        a["rel_P"] = rel_p
        vfs.append(a["vf_v_inv"])
        ver(f"rel_RH_A_N{N}", rel_rh, 0.0, 0.005, abs(rel_rh) <= 0.005, "M" if abs(rel_rh) > 0.005 else "none", malha=N, dt=a["dt"],
            nota=f"v_f/v = {a['vf_v_inv']:.6f}; RH_sf = {a['RH']:.6f}; com o acoplamento C-phi (RH_corr = {a['RH_corr']:.6f}) o desvio e {pct(a['rel_RH_corr'])}",
            criterio="|rel_RH| <= 0.5 %", grupo="codigo")
        ok_p = abs(rel_p) <= 0.02
        ver(f"rel_P_A_N{N}", rel_p, 0.0, 0.02, ok_p, "none" if ok_p else "C", malha=N, dt=a["dt"],
            nota=(f"v_f/v sf = {a['vf_v_inv']:.6f}; PHREEQC (alpha=0) = {pa['vf_v_inv']:.6f}; "
                  f"RH_sf/RH_PQ - 1 = {pct(a['RH'] / pa['RH_PQ'] - 1)} = base de volume de c_e {pct(dec['rh_base'])} (V_b = {dec['V_b']:.2f} contra v_b0 = {V_B0:.2f} cm3/kgw) "
                  f"x Ca de sistema aberto (V01) contra fechado (coluna) {pct(dec['rh_aberto_fechado'])}; mais C-phi {pct(a['rel_RH'])} e a "
                  f"coluna, que fica {pct(pa['vf_v_inv'] / pa['RH_PQ'] - 1)} em relacao a propria RH e entra em rel_P com sinal positivo ({pct(pa['RH_PQ'] / pa['vf_v_inv'] - 1)})"),
            criterio="|rel_P| <= 2 %", grupo="mapeamento")
        ver(f"meia_altura_vs_inventario_sf_A_N{N}", a["diff_meia_inv_cel"], 0.0, 1.0, a["diff_meia_inv_cel"] <= 1.0, "none" if a["diff_meia_inv_cel"] <= 1.0 else "D", malha=N,
            nota="max |x_half - x_inv|/dx para t >= 3", criterio="<= 1 celula", grupo="codigo")
        ver(f"meia_altura_vs_inventario_PQ_N{N}", pa["diff_meia_inv_cel"], 0.0, 1.0, pa["diff_meia_inv_cel"] <= 1.0, "none" if pa["diff_meia_inv_cel"] <= 1.0 else "D", malha=N,
            nota="max |posicao calcita=n/2 - inventario| em celulas, shift >= 2N, alpha = 0", criterio="<= 1 celula", grupo="codigo")
        ver(f"Da_celula_A_N{N}", a["Da_celula"], 3.0, None, a["Da_celula"] >= 3.0, "none", malha=N, dt=a["dt"],
            nota="Da = dt/eps_diss (tempo de residencia por celula / tempo de relaxacao)", criterio=">= 3", grupo="codigo")
    # decomposicao do residuo de rel_P (auditoria r1, ponto 1.1): registrada, nao e criterio
    ver("rel_P_decomp_base_de_volume", dec["rh_base"], None, None, None, "C", grupo="mapeamento",
        nota=(f"RH_sf/RH_base - 1, com c trocado de Ca_aberto V_cal/V_b para Ca_aberto V_cal/v_b0 (V_b = {dec['V_b']:.2f}, v_b0 = {V_B0:.2f} cm3/kgw); "
              f"em c: {pct(dec['c_base'])}. Calculo direto, confirmado pela rodada A_vb0open"),
        criterio="registrado (decomposicao do residuo de rel_P)")
    ver("rel_P_decomp_Ca_aberto_contra_fechado", dec["rh_aberto_fechado"], None, None, None, "C", grupo="mapeamento",
        nota=(f"RH_base/RH_PQ - 1: Ca_eq de V01 = {dec['Ca_aberto_V01']:.7f} (calcita + CO2(g) fixo a log10(150), sistema ABERTO) contra a coluna "
              f"{dec['dCa_coluna']:.7f} (CO2 total do influente fixo, sistema FECHADO); em c: {pct(dec['c_aberto_fechado'])}"),
        criterio="registrado (decomposicao do residuo de rel_P)")
    ver("rel_P_decomp_total_RH", dec["rh_total"], None, None, None, "C", grupo="mapeamento",
        nota=(f"RH_sf/RH_PQ - 1 = (1 {pct(dec['rh_base'])})(1 {pct(dec['rh_aberto_fechado'])}) - 1; RH_PQ pela formula = {dec['RH_PQ_equiv']:.7f}, "
              f"medido na coluna = {dec['RH_PQ_medido']:.7f}"),
        criterio="registrado (decomposicao do residuo de rel_P)")
    # independencia de malha
    spread = (max(vfs) - min(vfs)) / np.mean(vfs)
    ver("vf_v_sf_independente_da_malha", spread, 0.0, 0.005, spread <= 0.005, "D" if spread > 0.005 else "none",
        nota=f"v_f/v = {', '.join(f'{v:.6f}' for v in vfs)} para N = 50/100/200",
        criterio="(max - min)/media <= 0.5 %", grupo="refino")
    # Da (eps/2)
    if "A_eps2" in sf:
        e2 = sf["A_eps2"]["100"]
        d = e2["vf_v_inv"] / A["100"]["vf_v_inv"] - 1
        ver("vf_v_sf_independente_de_Da", d, 0.0, 0.005, abs(d) <= 0.005, "D" if abs(d) > 0.005 else "none", malha=100,
            nota=f"eps_diss 5e-4 -> 2.5e-4 (Da {A['100']['Da_celula']:.0f} -> {e2['Da_celula']:.0f}); v_f/v {A['100']['vf_v_inv']:.6f} -> {e2['vf_v_inv']:.6f}",
            criterio="|v(eps/2)/v(eps) - 1| <= 0.5 %", grupo="refino")
    # largura da frente
    w = np.array([A[str(N)]["largura"] for N in NS])
    dxs = np.array([L / N for N in NS])
    ordem = float(-np.polyfit(np.log(dxs), np.log(w), 1)[0] * -1)
    ordens = [float(np.log(w[i] / w[i + 1]) / np.log(dxs[i] / dxs[i + 1])) for i in range(2)]
    ver("ordem_largura_frente_sf", ordem, 1.0, 0.3, abs(ordem - 1.0) <= 0.3, "none" if abs(ordem - 1.0) <= 0.3 else "D", nota=(
        f"largura 10-90 %: {', '.join(f'{x:.4f}' for x in w)} (celulas: {', '.join(f'{A[str(N)]['largura_cel']:.2f}' for N in NS)}); "
        f"ordens par a par {ordens[0]:.2f}, {ordens[1]:.2f} (a de N = 50-100 esta perto do limite 0.7; o ajuste log-log passa); ajuste log-log em dx = alpha_num"),
        criterio="|ordem - 1| <= 0.3", grupo="refino")
    # balanco e fechamento
    pior_bal = max(sf[c][n]["balanco_max_rel"] for c in sf for n in sf[c])
    ver("balanco_phiM_menos_gammaD", pior_bal, 0.0, 1e-9, pior_bal <= 1e-9, "M" if pior_bal > 1e-9 else "none",
        nota="max sobre todos os passos e todas as rodadas de |phi M - gamma D + saida acumulada| / (gamma D_tot max)",
        criterio="<= 1e-9", grupo="codigo")
    cuts = sum(sf[c][n]["n_cuts"] for c in sf for n in sf[c] if c != "DEF")
    cdef = {n: sf["DEF"][n]["n_cuts"] for n in sf.get("DEF", {})}
    ver("n_cuts_total", cuts, 0, 0, cuts == 0, "none",
        nota=(f"rodadas A, A_eps2, A_dCa, A_vb0, A_vb0open, A_lin25 a dt fixo (Cr = 1). DEF (adaptativa so nos passos iniciais): cortes por N = {cdef}; "
              f"passos com dt reduzido (passo: t no fim, dt) = { {n: [(c['passo'], round(c['t_fim_do_passo'], 5), round(c['dt'], 6)) for c in sf['DEF'][n]['cortes_dt']] for n in sf.get('DEF', {})} }"),
        criterio="== 0", grupo="codigo")
    piorfech = max(abs(sf[c][n]["fechamento_M_sobre_C"] / sf[c][n]["c_e_sobre_c_g"] - 1) for c in sf for n in sf[c])
    ver("fechamento_local_M_sobre_C", piorfech, 0.0, 1e-6, piorfech <= 1e-6, "M" if piorfech > 1e-6 else "none",
        nota="plato a jusante da frente: (M/C)/(c_e/c_g) - 1 em todas as rodadas (c_eq = c_e chi/c_g, S_l = 1)",
        criterio="<= 1e-6", grupo="codigo")
    # --- efluente de M --------------------------------------------------------------------------
    dM = max(abs(A[str(N)]["M_saida_final"] / A[str(N)]["plato_M"] - 1) for N in NS)
    ver("M_efluente_igual_ao_plato", dM, 0.0, 1e-6, dM <= 1e-6, "M" if dM > 1e-6 else "none",
        nota="M no efluente em t = 20.1 contra o plato local (Probe)", criterio="<= 1e-6", grupo="codigo")

    # --- mixing excess ---------------------------------------------------------------------------
    EP = [pq["colunas"][str(N)]["adx"]["E_RH_final"] for N in NS]
    ES = [A[str(N)]["E_final"] for N in NS]
    # criterio da matriz (|E_sf| <= 0.5 % em todo N): o PV nao e dado; fixado em 2 PV = inicio da janela de ajuste da propria
    # matriz (t > 2 PV), conforme a auditoria r1. O valor ao fim da rodada fica como informacao suplementar.
    E2 = [A[str(N)]["E"]["2"] for N in NS]
    for N, e in zip(NS, E2):
        ok = abs(e) <= 0.005
        ver(f"E_sf_2VP_N{N}", e, 0.0, 0.005, ok, "none" if ok else "D", malha=N,
            nota=(f"x_f(t = 3, 2 PV)/(RH v t) - 1 contra RH nominal; x_f = {A[str(N)]['E2_xf']:.4f} = {A[str(N)]['E2_xf'] / (L / N):.2f} celulas; "
                  f"contra RH_corr {pct(A[str(N)]['E_corr']['2'])}. Deslocamento de partida da primeira celula, decai com N"
                  + ("" if ok else " (reprova em N = 50; a frente ainda esta dentro da 1a celula)")),
            criterio="|E_sf| <= 0.5 % a 2 PV (inicio da janela da matriz)", grupo="estrutural")
    ordE = math.log2(abs(E2[0]) / abs(E2[1]))
    ver("E_sf_2VP_ordem_N50_N100", ordE, 1.0, None, bool(ordE >= 0.8), "none" if ordE >= 0.8 else "M",
        nota=f"E_sf(2 PV) = {', '.join(pct(e) for e in E2)}; razao N = 50/100 = {E2[0] / E2[1]:.2f}; N = 200 vale {pct(E2[2])} (queda de mais de duas ordens)",
        criterio="ordem >= 0.8 (o excedente decai com N: classe D)", grupo="refino")
    for N, e in zip(NS, ES):
        ver(f"E_sf_final_suplementar_N{N}", A[str(N)]["E_corr_final"], None, None, None, "none", malha=N,
            nota=(f"SUPLEMENTAR (fim da rodada, t = 20.1, 13.4 PV; instante escolhido depois de ver a serie, por isso fora do criterio): contra RH_corr; "
                  f"contra RH nominal {pct(e)}, que mede sobretudo o acoplamento C-phi; a 6/13 PV contra RH nominal {pct(A[str(N)]['E']['6'])}, {pct(A[str(N)]['E']['13'])}"),
            criterio="registrado (informacao suplementar)", grupo="estrutural")
    for N, e in zip(NS, EP):
        c = pq["colunas"][str(N)]
        ver(f"E_PQ_alphanum_final_N{N}", e, None, None, None, "E", malha=N,
            nota=(f"alpha = dx = {L / N:.4f}; dissolvido/(RH_PQ shift) - 1 em t = 20.1; a 2/6/13 PV: "
                  f"{pct(c['adx']['E_RH']['2']['E_RH'])}, {pct(c['adx']['E_RH']['6']['E_RH'])}, {pct(c['adx']['E_RH']['13']['E_RH'])}; "
                  f"em relacao a alpha = 0: {pct(c['E_alpha0']['final'])}"),
            criterio="registrado (sinal)", grupo="estrutural")
    pos = all(e > 0 for e in EP)
    decr = all(EP[i] > EP[i + 1] for i in range(2))
    ver("E_PQ_positivo_e_decrescente", min(EP), None, None, bool(pos and decr), "E" if pos and decr else "D",
        nota=f"E_PQ(N = 50, 100, 200) = {', '.join(pct(e) for e in EP)}", criterio="E_PQ > 0 e decrescente com N", grupo="estrutural")
    cmp_["E"] = {"E_sf": ES, "E_PQ": EP}

    # --- linearidade -------------------------------------------------------------------------------
    lin = []
    for N in NS:
        a = A[str(N)]
        l = sf["A_lin25"][str(N)]
        # (a) fechamento local: (M/C)_0.25 / (M/C)_sat
        loc = (l["plato_M"] / l["plato_C"]) / (a["plato_M"] / a["plato_C"])
        # (b) literal: c_eq(0.25 c_g)/c_eq(c_g) com c_g ~ c_inlet/0.999
        lit = l["plato_M"] / a["plato_M"] * 0.999
        lin.append((loc, lit))
        ver(f"lin_ratio_sf_fechamento_local_N{N}", loc, 1.0, 1e-6, abs(loc - 1.0) <= 1e-6, "M" if abs(loc - 1.0) > 1e-6 else "none", malha=N,
            nota="razao (M/C)_{chi/c_g=0.25} / (M/C)_{chi/c_g=0.999} no plato; equivale a c_eq(chi)/chi constante",
            criterio="|razao - 1| <= 1e-6", grupo="codigo")
    # razao literal: desvio previsto pelo enchimento com CO2 do poro criado atras da frente
    for N in NS:
        a = A[str(N)]
        l = sf["A_lin25"][str(N)]
        lit = l["plato_M"] / a["plato_M"] * 0.999
        prev = 0.25 * (l["Ca_over_Cb"] / a["Ca_over_Cb"])
        ver(f"lin_ratio_sf_literal_N{N}", lit, 0.25, 1e-6, abs(lit - 0.25) <= 1e-6, "none", malha=N,
            nota=(f"0.999 M_plato(0.25 c_g)/M_plato(0.999 c_g); desvio {lit - 0.25:+.3e}. NAO e erro do fechamento: o plato de C a jusante da frente "
                  f"e menor que c_inlet porque o CO2 enche o poro criado (C_a/C_b = {l['Ca_over_Cb']:.6f} com 25 % e {a['Ca_over_Cb']:.6f} com 99.9 %); "
                  f"previsto 0.25 x {l['Ca_over_Cb'] / a['Ca_over_Cb']:.6f} = {prev:.6f}"),
            criterio="|lin_ratio - 0.25| <= 1e-6 (leitura literal da matriz)", grupo="especificacao")
        ver(f"lin_ratio_sf_literal_previsto_N{N}", lit - prev, 0.0, 1e-6, abs(lit - prev) <= 1e-6, "none", malha=N,
            nota="razao literal medida menos a prevista pelo balanco de CO2 no poro criado (RH de C e M acopladas)",
            criterio="|medido - previsto| <= 1e-6", grupo="codigo")
    cmp_["lin"] = lin
    ca = pq["linearidade_batch"]
    lc = pq["linearidade_coluna"]
    for f in ("0.25", "0.07"):
        r = ca[f]["razao"]
        ver(f"lin_ratio_PQ_fechado_{f}", r, float(f), None, None, "E", nota=(
            f"Ca fechado (calcita, sem CO2(g) fixo) com {f} do CO2 total / Ca com 1.0; sf = {f} (linear). Diferenca sf - PHREEQC = {float(f) - r:+.4f}; "
            f"Ca = {ca[f]['Ca']:.5f} contra {ca['1.0']['Ca']:.5f} mol/kgw"), criterio="registrado; classe E", grupo="estrutural")
    ver("lin_ratio_PQ_coluna_0.25", lc["razao_dCa"], 0.25, None, None, "E", malha=100,
        nota=(f"dCa a jusante da frente (coluna N = 100, alpha = 0): {lc['dCa_25']:.6f} / {lc['dCa_100']:.6f}; "
              f"confere o batch: {ca['0.25']['razao']:.5f} (dif. {lc['razao_dCa'] / ca['0.25']['razao'] - 1:+.2e}); "
              f"v_f/v PHREEQC com 25 % do CO2 = {lc['vf_v_25']:.6f} contra {pq['colunas']['100']['a0']['vf_v_inv']:.6f}"),
        criterio="registrado; classe E", grupo="estrutural")
    d = lc["razao_dCa"] / ca["0.25"]["razao"] - 1
    ver("coluna_PQ_confere_batch_0.25", d, 0.0, 1e-3, abs(d) <= 1e-3, "none", malha=100,
        nota="razao dCa(coluna)/dCa(batch) a 25 % do CO2: o plato da coluna e o Ca fechado do batch", criterio="|rel| <= 0.1 %", grupo="procedimento")
    # velocidade da frente com 25 % do CO2: sf contra PQ
    l100 = sf["A_lin25"]["100"]
    ver("vf_v_frente_25pc_sf_contra_RH", l100["rel_RH"], 0.0, 0.005, abs(l100["rel_RH"]) <= 0.005, "M" if abs(l100["rel_RH"]) > 0.005 else "none",
        malha=100, nota=f"leitura A com c_inlet = 0.25 c_g; v_f/v = {l100['vf_v_inv']:.6f}; RH = {l100['RH']:.6f}", criterio="|rel_RH| <= 0.5 %", grupo="codigo")
    for N in NS:
        l = sf["A_lin25"][str(N)]
        ok = l["diff_meia_inv_cel"] <= 1.0
        cel = l["xf_final"] / (L / N)
        ver(f"meia_altura_vs_inventario_sf_A_lin25_N{N}", l["diff_meia_inv_cel"], 0.0, 1.0, ok, "none" if ok else "D", malha=N,
            nota=(f"max |x_half - x_inv|/dx para t >= 3; com 25 % do CO2 a frente anda a v_f/v = {l['vf_v_inv']:.5f} e ao fim da rodada esta em {cel:.2f} celulas"
                  + (", isto e, dentro das primeiras celulas, onde a posicao de meia altura (interpolada entre centros) e quantizada" if cel < 3.5 else "")),
            criterio="<= 1 celula", grupo="codigo")
    rp25 = l100["vf_v_inv"] / lc["vf_v_25"] - 1
    ver("vf_v_25pc_sf_contra_PQ", rp25, 0.0, None, None, "E", malha=100,
        nota=(f"v_f/v saltfines {l100['vf_v_inv']:.6f} (c_eq = 0.25 c_eq,sat) contra PHREEQC {lc['vf_v_25']:.6f} (dCa = {lc['razao_dCa']:.3f} dCa,sat); "
              f"a razao dos dc (sf/PQ): {0.25 / lc['razao_dCa']:.3f}"), criterio="registrado (consequencia da linearidade)", grupo="estrutural")
    # --- leitura B e razoes R1, R2 -----------------------------------------------------------------
    gam = 0.042
    ratio_B = 1.0 + N_VOL / gam
    phimax_B = PHI0 * ratio_B
    ver("phi_max_ratio_leitura_B", ratio_B, 5.0, None, None, "C",
        nota=f"manter gamma = 0.042 e casar n = n_vol exige D_max = n_vol phi0/gamma = {N_VOL * PHI0 / gam:.4f}, phi_max = {phimax_B:.4f} > 1 (porosidade impossivel)",
        criterio="registrado (inconsistencia fisica documentada)", grupo="calibracao")
    ce_abs = V01["c_e_abs_calcite_m0"]
    ce_dca = V01["c_e_dCa_calcite_si-1.0"]
    r1 = (0.015 / 0.042) / ce_abs
    r2 = 0.015 / ce_abs
    ver("R1_razao_poro_por_volume_de_salmoura", r1, 265.0, 0.05, abs(r1 / 265.0 - 1) <= 0.05, "C",
        nota=f"(c_e/gamma)_padrao / c_e_fisico = 0.35714/{ce_abs:.6f}; com c_e por Delta Ca ({ce_dca:.6f}): {(0.015 / 0.042) / ce_dca:.1f}",
        criterio="reproduz 265x da matriz a 5 %; a discrepancia em si e classe C", grupo="calibracao")
    ver("R2_razao_c_e_como_volume_de_mineral", r2, 11.0, 0.05, abs(r2 / 11.0 - 1) <= 0.05, "C",
        nota=f"c_e padrao / c_e fisico = 0.015/{ce_abs:.6f}; com c_e por Delta Ca: {0.015 / ce_dca:.2f}",
        criterio="reproduz 11x da matriz a 5 %; a discrepancia em si e classe C", grupo="calibracao")
    ver("vf_v_previsto_padroes_RH", 0.015 / (0.042 * 0.015 / 0.3 + 0.015), 0.877, 0.002, abs(0.015 / (0.042 * 0.015 / 0.3 + 0.015) - 0.877) <= 0.002,
        "none", nota="Delta c/(n + Delta c) com c_e = 0.015, gamma = 0.042, D_max = 0.015", criterio="0.877 da matriz a 0.2 %", grupo="calibracao")
    # --- padroes do codigo (DEF) --------------------------------------------------------------------
    if "DEF" in sf:
        nd = [N for N in NS_DEF if str(N) in sf["DEF"]]
        errs = []
        for N in nd:
            d_ = sf["DEF"][str(N)]
            ok = abs(d_["rel_RH"]) <= 0.005
            ver(f"rel_RH_DEF_N{N}", d_["rel_RH"], 0.0, 0.005, ok, "none", malha=N, dt=d_["dt"],
                nota=(f"padroes do codigo (c_e 0.015, gamma 0.042, phi_max 1.05, eps 5e-4); v_f/v = {d_['vf_v_inv']:.5f}; RH nominal = {d_['RH']:.5f}; "
                      f"janela t em [0.45, 1.35] (a frente sai do dominio em t = L/v_f = {d_['t_saida_frente']:.3f}, {d_['t_saida_frente'] / 1.5:.2f} PV); cortes de dt: {d_['n_cuts']} "
                      f"(passos {[c['passo'] for c in d_['cortes_dt']]}). "
                      f"A RH nominal da matriz omite o CO2 que enche o poro criado (C_a/C_b = {d_['Ca_over_Cb']:.4f})"),
                criterio="|rel_RH| <= 0.5 % (RH nominal da matriz)", grupo="especificacao")
        for N in nd:
            d_ = sf["DEF"][str(N)]
            errs.append(abs(d_["rel_RH_corr"]))
            ok = abs(d_["rel_RH_corr"]) <= 0.005
            ver(f"rel_RH_corr_DEF_N{N}", d_["rel_RH_corr"], 0.0, 0.005, ok, "none" if ok else "D", malha=N, dt=d_["dt"],
                nota=f"v_f/v = {d_['vf_v_inv']:.5f} contra RH_corr = {d_['RH_corr']:.5f} (RH de phi M - gamma D acoplada a RH de phi C)",
                criterio="|rel_RH_corr| <= 0.5 %", grupo="codigo")
        ordens = [math.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1) if errs[i + 1] > 0]
        ver("rel_RH_corr_DEF_ordem_de_convergencia", ordens[-1] if ordens else float("nan"), 1.0, 0.2,
            bool(ordens and ordens[-1] >= 0.8), "none" if (ordens and ordens[-1] >= 0.8) else "M",
            nota=f"ordens par a par (N dobrando): {', '.join(f'{o:.2f}' for o in ordens)}; erros {', '.join(f'{e:.4f}' for e in errs)}",
            criterio="ordem da ultima dobra >= 0.8", grupo="refino")
    # --- sensibilidades -----------------------------------------------------------------------------
    if "A_dCa" in sf:
        s_ = sf["A_dCa"]["100"]
        pa = pq["colunas"]["100"]["a0"]
        ver("rel_RH_A_dCa_N100", s_["rel_RH"], 0.0, 0.005, abs(s_["rel_RH"]) <= 0.005, "M" if abs(s_["rel_RH"]) > 0.005 else "none", malha=100,
            nota=f"sensibilidade: c_e por Delta Ca (conjunto S3A: leitura A, gamma = 1), {ce_dca:.6f}; RH = {s_['RH']:.6f}", criterio="|rel_RH| <= 0.5 %", grupo="codigo")
        rp = s_["vf_v_inv"] / pa["vf_v_inv"] - 1
        ver("rel_P_A_dCa_N100", rp, 0.0, 0.02, abs(rp) <= 0.02, "C", malha=100,
            nota="sensibilidade: o c_e por Delta Ca (sobre a salmoura de formacao) nao e o que entra na RH da frente (o influente nao tem Ca)",
            criterio="|rel_P| <= 2 %", grupo="mapeamento")
    if "A_vb0" in sf:
        s_ = sf["A_vb0"]["100"]
        pa = pq["colunas"]["100"]["a0"]
        rp = s_["vf_v_inv"] / pa["vf_v_inv"] - 1
        ver("rel_P_A_vb0_N100_diagnostico", rp, 0.0, 0.02, None, "C", malha=100,
            nota=(f"DIAGNOSTICO (nao entra no veredito): troca ao mesmo tempo a base (v_b0) e o Ca (coluna, sistema fechado): c_e = dCa_PQ V_cal/v_b0 = {s_['c_e'] * 0.999:.6f}; "
                  f"rel_RH = {pct(s_['rel_RH'])}; o desvio residual e o do acoplamento C-phi ({pct(s_['rel_RH_corr'])} contra RH_corr) e o da celula do PHREEQC"),
            criterio="registrado", grupo="mapeamento")
    if "A_vb0open" in sf:
        s_ = sf["A_vb0open"]["100"]
        pa = pq["colunas"]["100"]["a0"]
        rp = s_["vf_v_inv"] / pa["vf_v_inv"] - 1
        prev = dec["RH_base"] / dec["RH_PQ_medido"] - 1
        ver("rel_P_A_vb0open_N100_diagnostico", rp, 0.0, 0.02, None, "C", malha=100,
            nota=(f"DIAGNOSTICO (nao entra no veredito): so a base trocada, c_e = Ca_aberto V_cal/v_b0 = {s_['c_e'] * 0.999:.6f} (Ca de sistema aberto mantido); "
                  f"rel_RH = {pct(s_['rel_RH'])}; previsto so pela diferenca aberto x fechado, RH_base/RH_PQ - 1 = {pct(prev)} (mais o C-phi e a coluna)"),
            criterio="registrado", grupo="mapeamento")
    return cmp_


# ---------------------------------------------------------------------------
# figuras
# ---------------------------------------------------------------------------
def figuras(pq, sf):
    pal = vc.estilo()
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    A = sf["A"]
    cor = {50: pal[0], 100: pal[1], 200: pal[2]}

    # fig1: x_f(t) e desvio relativo
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for N in NS:
        ser, meta = sf_carrega("A", N)
        t = ser["t"]
        rh = meta["RH"]
        ax[0].plot(t, ser["xf_inv"], color=cor[N], label=f"saltfines N = {N}")
        ax[1].plot(t, ser["xf_inv"] / (rh * V * t) - 1, color=cor[N], label=f"saltfines N = {N}")
        c = pq["colunas"][str(N)]["a0"]
        dx = L / N
        sh = np.array(c["serie"]["shift"])
        tp = sh * PHI0 * dx / U
        ax[0].plot(tp[1:], np.array(c["serie"]["dis_cel"])[1:] * dx, "o", ms=2.5, color=cor[N], mfc="none",
                   label=f"PHREEQC alpha = 0, N = {N}" if N == 50 else None)
        rhp = c["RH_PQ"]
        ax[1].plot(tp[1:], np.array(c["serie"]["dis_cel"])[1:] / (rhp * sh[1:]) - 1, "o", ms=2.5, color=cor[N], mfc="none")
    tt = np.linspace(0, 20.1, 50)
    ax[0].plot(tt, A["100"]["RH"] * V * tt, "k--", lw=1, label="RH (saltfines, nominal)")
    ax[0].plot(tt, pq["colunas"]["100"]["a0"]["RH_PQ"] * V * tt, "k:", lw=1.2, label="RH (PHREEQC)")
    ax[0].set_xlabel("time t (dimensionless)")
    ax[0].set_ylabel("front position x$_f$ (inventory)")
    ax[0].legend()
    ax[1].axhline(0, color="k", lw=0.8)
    ax[1].axvline(3.0, color="grey", ls=":", lw=1)
    ax[1].set_ylim(-0.012, 0.02)
    ax[1].set_xlabel("time t (dimensionless)")
    ax[1].set_ylabel("x$_f$ / x$_{RH}$ - 1")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_posicao_da_frente.png"))
    plt.close(fig)

    # fig2: perfis perto da frente
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
    for k, N in enumerate(NS):
        dx = L / N
        perf = sf_perfis("A", N)
        tl = max(perf)
        pl = perf[tl]
        ax[k].step(pl["x"], pl["D"] / (0.05), where="mid", color=pal[0], label="saltfines D/D$_{max}$")
        for nome, estilo_, rot in (("a0", "o", "PHREEQC alpha = 0"), ("adx", "s", "PHREEQC alpha = dx")):
            rows = pq_rows(f"v06_C2_50C_N{N:03d}_{nome}")
            pp = pq_por_shift(rows)
            s = min(pp, key=lambda q: abs(q - tl / (PHI0 * dx / U)))     # mesmo t do perfil do saltfines
            x = (np.arange(N) + 0.5) * dx
            ax[k].plot(x, 1 - pp[s]["cal"] / NCAL, estilo_, ms=3, mfc="none", color=pal[1] if nome == "a0" else pal[2], label=rot)
        ax[k].set_xlim(0.2, 1.0)
        ax[k].set_title(f"N = {N}, dx = {dx:g}, t = {tl:.1f}")
        ax[k].set_xlabel("x (dimensionless)")
    ax[0].set_ylabel("dissolved fraction of mineral")
    ax[0].legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_perfis_da_frente.png"))
    plt.close(fig)

    # fig3: padroes do codigo
    if "DEF" in sf:
        nd = [N for N in NS_DEF if str(N) in sf["DEF"]]
        fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
        pal2 = pal + pal
        for k, N in enumerate(nd):
            ser, meta = sf_carrega("DEF", N)
            ax[0].plot(ser["t"], ser["xf_inv"], color=pal2[k], label=f"N = {N}")
        tt = np.linspace(0, 1.8, 20)
        d0 = sf["DEF"][str(nd[0])]
        ax[0].plot(tt, d0["RH"] * V * tt, "k--", lw=1, label=f"RH nominal, v$_f$/v = {d0['RH']:.3f}")
        ax[0].plot(tt, d0["RH_corr"] * V * tt, "k:", lw=1.3, label=f"RH with CO$_2$ in new pore, {d0['RH_corr']:.3f}")
        ax[0].axvspan(*JANELA_DEF, color="grey", alpha=0.15, label="fit window")
        ax[0].axhline(L, color="k", lw=0.6)
        ax[0].set_xlabel("time t (dimensionless)")
        ax[0].set_ylabel("front position x$_f$")
        ax[0].legend(fontsize=7)
        ax[1].semilogx(nd, [100 * sf["DEF"][str(N)]["rel_RH"] for N in nd], "o-", color=pal[0], label="vs nominal RH")
        ax[1].semilogx(nd, [100 * sf["DEF"][str(N)]["rel_RH_corr"] for N in nd], "s-", color=pal[1], label="vs RH with CO$_2$ in new pore")
        ax[1].axhline(0.5, color="k", ls=":", lw=1)
        ax[1].axhline(-0.5, color="k", ls=":", lw=1)
        ax[1].axhline(0, color="k", lw=0.6)
        ax[1].set_xlabel("N cells")
        ax[1].set_ylabel("(v$_f$/v)$_{sf}$ / RH - 1  (%), code defaults")
        ax[1].legend()
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig3_padroes_do_codigo.png"))
        plt.close(fig)

    # fig4: excesso de mistura
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
    EP = [100 * pq["colunas"][str(N)]["adx"]["E_RH_final"] for N in NS]
    ES = [100 * A[str(N)]["E_final"] for N in NS]
    EP2 = [100 * pq["colunas"][str(N)]["adx"]["E_RH"]["2"]["E_RH"] for N in NS]
    ES2 = [100 * A[str(N)]["E"]["2"] for N in NS]
    ax[0].plot(NS, EP, "o-", color=pal[1], label="PHREEQC, alpha = dx, end of run (13.4 PV)")
    ax[0].plot(NS, ES, "s-", color=pal[0], label="saltfines, end of run (13.4 PV)")
    ax[0].plot(NS, EP2, "o--", color=pal[1], mfc="none", label="PHREEQC, alpha = dx, 2 PV")
    ax[0].plot(NS, ES2, "s--", color=pal[0], mfc="none", label="saltfines, 2 PV (criterion)")
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].axhspan(-0.5, 0.5, color="grey", alpha=0.12)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("N cells")
    ax[0].set_ylabel("E (%)")
    ax[0].legend(fontsize=7)
    for N in NS:
        c = pq["colunas"][str(N)]["adx"]
        sh = np.array(c["serie"]["shift"])[1:]
        dx = L / N
        E = np.array(c["serie"]["dis_cel"])[1:] / (c["RH_PQ"] * sh) - 1
        ax[1].plot(sh * PHI0 * dx, 100 * E, color=cor[N], label=f"PHREEQC N = {N}")
        ser, meta = sf_carrega("A", N)
        ax[1].plot(ser["t"], 100 * (ser["xf_inv"] / (meta["RH"] * V * ser["t"]) - 1), "--", color=cor[N], lw=1,
                   label=f"saltfines N = {N}")
    ax[1].axhline(0, color="k", lw=0.8)
    ax[1].axvline(3.0, color="grey", ls=":", lw=1)
    ax[1].text(3.1, 3.4, "2 PV", fontsize=8, color="grey")
    ax[1].set_ylim(-1.5, 4)
    ax[1].set_xlabel("time t (dimensionless)")
    ax[1].set_ylabel("E(t) (%)")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_excesso_de_mistura.png"))
    plt.close(fig)

    # fig5: linearidade
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    fr = sorted(float(k) for k in pq["linearidade_batch"])
    ax.plot([0, 1], [0, 1], "k--", label="saltfines: c$_{eq}$ ~ chi (linear)")
    ax.plot(fr, [pq["linearidade_batch"][str(f)]["razao"] for f in fr], "o-", color=pal[1], label="PHREEQC (closed system, calcite)")
    ax.plot([0.25], [pq["linearidade_coluna"]["razao_dCa"]], "s", color=pal[2], mfc="none", ms=8, label="PHREEQC column plateau")
    ax.set_xlabel("fraction of saturated dissolved CO$_2$ ($\\chi$/c$_g$)")
    ax.set_ylabel("Ca (or c$_{eq}$) relative to saturated")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_linearidade.png"))
    plt.close(fig)

    # fig6: largura da frente
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    dxs = np.array([L / N for N in NS])
    ax.loglog(dxs, [A[str(N)]["largura"] for N in NS], "s-", color=pal[0], label="saltfines (10-90 %)")
    ax.loglog(dxs, dxs * A["50"]["largura"] / dxs[0], "k:", label="order 1")
    ax.set_xlabel("dx = alpha$_{num}$ (Cr = 1)")
    ax.set_ylabel("front width (10-90 %)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig6_largura_da_frente.png"))
    plt.close(fig)

    # fig7: plato de M e efluente
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
    for N in NS:
        ser, meta = sf_carrega("A", N)
        ax[0].plot(ser["t"], ser["M_saida"] * 1e3, color=cor[N], label=f"N = {N}")
        ax[1].plot(ser["t"], ser["balanco_phiM_gD"], color=cor[N], label=f"N = {N}")
    ax[0].axhline(A["100"]["c_eq_nominal"] * 1e3, color="k", ls="--", lw=1, label="c$_{eq}$ nominal")
    ax[0].set_xlabel("time t (dimensionless)")
    ax[0].set_ylabel("effluent M (x 10$^{-3}$)")
    ax[0].legend()
    ax[1].set_xlabel("time t (dimensionless)")
    ax[1].set_ylabel("$\\int(\\phi M - \\gamma D)dx$ + cumulative outflow")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig7_efluente_e_balanco.png"))
    plt.close(fig)


def main():
    pq = metricas_phreeqc()
    vc.grava(TESTE, "metricas_phreeqc", pq, csv=False)
    sf = metricas_saltfines(pq)
    cmp_ = compara(pq, sf)
    vc.grava(TESTE, "metricas_saltfines", sf, csv=False)
    vc.grava(TESTE, "metricas_comparacao", cmp_, csv=False)
    figuras(pq, sf)
    # adendo "Leitura do autor (Wang)", configuracao W: acrescenta linhas ao veredito (limpa_veredito acima as apagou)
    # e as figuras fig8..fig10; so roda se os resultados de W existirem
    if os.path.exists(os.path.join(RES, "sf_W_N100_serie.json")):
        import compara_W
        compara_W.main()
    print(vc.tabela_veredito_md(TESTE))


if __name__ == "__main__":
    main()
