# -*- coding: utf-8 -*-
"""V12 - metricas, criterios, veredito, tabelas e figuras das consequencias ponta a ponta.

Uso (depois de roda_tudo.sh):
    export OMP_NUM_THREADS=1
    python3 compara.py

Nenhuma simulacao aqui; nenhum patch P1/P2; nenhum Params alterado. Le resultados/saltfines/*.npz|json, o historico
armazenado (resultados_v3/v3_historico.csv), a serie de malha armazenada (00_mapas/existentes/v3_confere_conv_study_N*.json),
as rodadas de V10 (resultados/saltfines/a_*, b_*) para conferir que as rodadas compartilhadas sao as mesmas, e as
constantes de V01, V07, V09 e V10 (arquivos citados em CONSTANTES_EXTERNAS).

Definicoes (fixadas antes de ver os resultados; ver LEIAME.md, secao 4)
----------------------------------------------------------------------
 x_dry        tres criterios: cruzamento ascendente de S_l = 0.30 (V10, M4; criterio principal), de S_l = 0.04 = 2 sl_film
              e face direita da ultima celula contigua com S_l <= 1e-9. Sem cruzamento (nenhuma celula seca): x_dry = 0.
 i_dry        primeira celula com S_l >= 0.30.
 v_dry        rodadas curtas: inclinacao do ajuste linear de x_dry(t) nas amostras com 3 <= t <= t_ref (V10). Rodada longa
              S2: ajuste por passo no intervalo em que x_dry vai de 1 a x_dry final.
 estado a frente  regra "primeiro" (V10): primeira celula com S_l > 0.6 a partir de i_dry; regra "dk4" (M4): i_dry + 4.
              Na rodada longa S2 a salmoura a frente tem S_l < 0.6 (drenada) e a regra usada e dk4.
 estado atras celula i_dry - 1 - ceil((5 v_dry (tau_salt + tau_strand) + 3 dx)/dx) (fora da zona de atraso, regra de V09),
              no minimo a celula 1 (a celula 0 e excluida).
 RH do sal    Sa_prev = T_a - F_a/v_dry, T_a = phi_a (Y_a + A_a) + Sa_a, F_a = u psi_l,a (Y_a + A_a) (V10).
 patamar      mediana de Sa em 1 <= x <= x_dry - 1 (V10, M4).
 fator_sal    CRITERIO: fator_plato = patamar(S0)/patamar(Sk) contra fator_RH = Sa_prev(S0)/Sa_prev(Sk). Mesma malha e protocolo.
              REGISTRADO (r2, auditoria r1 M2): fator_int = int Sa(S0)/int Sa(Sk) contra (i) fator_RH (literal), (ii) fator_RH x
              x_dry(S0)/x_dry(Sk) (x_dry medido, NAO preditivo) e (iii) fator_RH x v_C(S0)/v_C(Sk) (preditivo).
 skin a x_dry igual  (r2) por familia: so-c_w (S0, cw02, cw005) e calibrada (S1, S2), com parcela de sal e restante.
 RH de C      v_C = u (F_b - F_a)/(phi_b C_b - phi_a C_a), F = f (1 - w_g) + (1 - f) chi (V09), estados atras e a frente
              medidos; com salmoura imovel F_b - F_a = c_w e v_C = u c_w/(phi0 D) (V09).
 razao de velocidades  v_dry(S2)/v_dry(S1) contra v_C(S2)/v_C(S1) (media de v_C nas amostras do intervalo de ajuste).
 equivalencia de tempo x_dry(t; S2) contra x_dry(r t; S1), r = v_C(S2)/v_C(S1), em 0 <= x_dry(S2) <= 3, por passo.
 elasticidade E_k = ln(skin(so_k)/skin(S0))/ln(const_k(so_k)/const_k(S0)); const de so_cs = omega_0 (c_s registrado a parte).
 interacao    ln(skin(S2)/skin(S0)) - soma_k ln(skin(so_k)/skin(S0)), k em {so_cs, so_cg1, so_cw}.
 parcela de sal do skin  skin_k - skin_k com R_dmg sem o termo beta_a Sa (calculado offline do perfil de kappa, Sa, Sf).
 chegada de CO2  primeiro passo com fluxo de CO2 em x = L > 1e-6 (atribuido a t_n - dt/2); tambem fluxo > 0.5.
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
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
SF = os.path.join(RES, "saltfines")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V12"
EXIST = RAIZ + "/00_mapas/existentes"
V10SF = RAIZ + "/V10_deposito_sal/resultados/saltfines"

PHI0, S_WR, U = 0.30, 0.558, 1.0
AUDITORIA = 1.996          # fator de auditoria do pacote (razao de omega_0), M1/V10
OAT = ("so_cs", "so_cg1", "so_cg2", "so_cw", "so_ce")
SENS = ("S3A", "so_ceA")           # sensibilidades rotuladas (S3A = antiga S3, gamma_diss = 1; so_ceA = so c_e com gamma_diss = 1)
ROT_B = ("S0", "S1", "S1g", "so_cs", "so_cg1", "so_cg2", "so_cw", "so_ce", "S2", "S2g", "S2cwlo", "S2cwhi", "S3", "S3g", "S3cwlo",
         "S3cwhi", "S3cemin", "S3cemax", "S3A", "so_ceA")          # ordem das rodadas de 800 celulas nas tabelas
FAM_S3 = ("S3", "S3g", "S3cwlo", "S3cwhi", "S3cemin", "S3cemax")      # banda de fechamento centrada em S3 (r3)


def rotulo(cj):
    """nome do conjunto nas linhas do veredito: as sensibilidades levam o rotulo explicito"""
    return cj + (" (sensibilidade)" if cj in SENS else "")


CONST_OAT = {"so_cs": "omega_0", "so_cg1": "c_g", "so_cg2": "c_g", "so_cw": "c_w", "so_ce": "c_e", "so_ceA": "c_e"}
CONSTANTES_EXTERNAS = {
    "V01_ancoras": "V01_ancoras/resultados/ancoras.json (pitzer_150atm), bandas.csv, conjuntos.json",
    "V07_c_w_ef_fator_aw": "V07_celula0D/resultados/phreeqc_derivados.json (B3/c_w_ef), veredito.json (fator_aw)",
    "V09_n_int": "V09_frente_seca_residual/resultados/pq_resumo_base.json (n_int_medio_mol)",
    "V10_teto_PHREEQC": "V10_deposito_sal/resultados/phreeqc_teto.csv (S_w,ef = 0.558 com CO2)",
}


# ---------------------------------------------------------------------------
# Leitura
# ---------------------------------------------------------------------------
_CACHE = {}


def existe(tag):
    return os.path.exists(os.path.join(SF, tag + ".npz")) and os.path.exists(os.path.join(SF, tag + ".json"))


def carrega(tag):
    if tag not in _CACHE:
        j = json.load(open(os.path.join(SF, tag + ".json")))
        z = np.load(os.path.join(SF, tag + ".npz"))
        _CACHE[tag] = (j, {k: z[k] for k in z.files})
    return _CACHE[tag]


def amostra_idx(j, pvi):
    for i, l in enumerate(j["amostras"]):
        if abs(l["pvi"] - pvi) < 1e-9:
            return i
    raise KeyError(pvi)


def perfil(z, i):
    P = {k: z[k][i] for k in ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N", "S_l", "S_g", "phi", "kappa", "lam_t",
                              "psi_l", "f", "chi", "w_g", "z")}
    P["x"] = z["x"]
    return P


def const(j):
    p = j["params"]
    return {k: p[k] for k in ("c_s", "omega_0", "c_g", "c_w", "c_e", "gamma_diss", "beta_a", "beta_f", "tau_salt",
                              "tau_strand", "r_w", "r_skin", "domain_length", "mesh_cells", "n_kc", "porosidade")}


def ext_constantes():
    a = json.load(open(RAIZ + "/V01_ancoras/resultados/ancoras.json"))["dados"]["pitzer_150atm"]
    d7 = json.load(open(RAIZ + "/V07_celula0D/resultados/phreeqc_derivados.json"))["dados"]
    v7 = json.load(open(RAIZ + "/V07_celula0D/resultados/veredito.json"))
    faw = [l for l in v7 if l["metrica"].startswith("fator_aw")][0]["valor"]
    q9 = json.load(open(RAIZ + "/V09_frente_seca_residual/resultados/pq_resumo_base.json"))["dados"]
    teto = list(csv.DictReader(open(RAIZ + "/V10_deposito_sal/resultados/phreeqc_teto.csv")))
    bandas = {r["constante"]: r for r in csv.DictReader(open(RAIZ + "/V01_ancoras/resultados/bandas.csv"))}
    return {"v_bCO2": a["v_bCO2"], "Vm_mix_m0": a["Vm_mix_m0"], "c_w_aq": a["c_w_vol_m0"], "c_w_ef": d7["c_w_ef"]["valor"],
            "fator_aw": faw, "n_int": q9["n_int_medio_mol"], "teto_PQ": teto, "bandas": bandas}


# ---------------------------------------------------------------------------
# Nucleo
# ---------------------------------------------------------------------------
def xd_nan0(a, xd0=None, L=None):
    """x_dry sem cruzamento de S_l = 0.30: 0 se nao ha celula seca; L se o dominio inteiro secou (x_dry0 >= L/2)."""
    a = np.asarray(a, dtype=float).copy()
    ruim = ~np.isfinite(a)
    if xd0 is not None:
        xd0 = np.asarray(xd0, dtype=float)
        a[ruim & (xd0 >= 0.5 * L)] = L
        ruim = ~np.isfinite(a)
    a[ruim] = 0.0
    return a


def xs_amostras(j):
    return xd_nan0([l["x_dry30"] for l in j["amostras"]], [l["x_dry0"] for l in j["amostras"]],
                   j["params"]["domain_length"])


def xs_passos(z):
    L = float(z["x"][-1] + 0.5 * (z["x"][1] - z["x"][0]))
    return xd_nan0(z["p_xd30"], z["p_xd0"], L)


def v_fit(t, xd, t_lo, t_hi):
    t, xd = np.asarray(t), np.asarray(xd)
    sel = (t >= t_lo - 1e-9) & (t <= t_hi + 1e-9) & np.isfinite(xd)
    if sel.sum() < 3:
        return float("nan")
    return float(np.polyfit(t[sel], xd[sel], 1)[0])


def i_dry(P):
    return int(np.argmax(P["S_l"] >= 0.30))


def idx_frente(P, regra):
    i0 = i_dry(P)
    if regra == "primeiro":
        return i0 + int(np.argmax(P["S_l"][i0:] > 0.6))
    return i0 + 4


def idx_atras(P, v, c, dx):
    n = int(math.ceil((5.0 * v * (c["tau_salt"] + c["tau_strand"]) + 3.0 * dx) / dx))
    return max(i_dry(P) - 1 - n, 1)


def est(P, k):
    d = {n: float(P[n][k]) for n in ("phi", "C", "Y", "A", "Sa", "psi_l", "f", "w_g", "chi", "S_l", "S_g")}
    d["F_C"] = d["f"] * (1.0 - d["w_g"]) + (1.0 - d["f"]) * d["chi"]
    d["k"] = int(k)
    return d


def rh_sal(e, v):
    T = e["phi"] * (e["Y"] + e["A"]) + e["Sa"]
    F = U * e["psi_l"] * (e["Y"] + e["A"])
    return {"T_a": T, "F_a": F, "Sa_prev": T - F / v, "frac_fluxo": F / (v * T)}


def v_C(eb, ea):
    return U * (eb["F_C"] - ea["F_C"]) / (eb["phi"] * eb["C"] - ea["phi"] * ea["C"])


def patamar(P, x_dry):
    jan = (P["x"] >= 1.0) & (P["x"] <= x_dry - 1.0)
    if jan.sum() < 3:
        return float("nan"), int(jan.sum())
    return float(np.median(P["Sa"][jan])), int(jan.sum())


def pesos_wr(c, x, dx):
    s = (c["r_skin"] - c["r_w"]) / c["domain_length"]
    xl, xr = x - dx / 2, x + dx / 2
    return np.log((c["r_w"] + s * xr) / (c["r_w"] + s * xl))


def skins_offline(P, c, dx):
    W = pesos_wr(c, P["x"], dx)
    ik = 1.0 / P["kappa"]
    R = 1.0 + c["beta_a"] * P["Sa"] + c["beta_f"] * P["Sf"]
    ik_sem_sal = ik * (1.0 + c["beta_f"] * P["Sf"]) / R
    sk = float(np.sum((ik - 1.0) * W))
    sk_sem = float(np.sum((ik_sem_sal - 1.0) * W))
    # variante "sal total" (auditoria r1, item menor 3): tambem retira a halita da porosidade de Kozeny-Carman
    p0, nkc = c["porosidade"], c["n_kc"]
    phin = np.minimum(P["phi"] + P["Sa"], 1.0)
    kc = (phin / p0) ** nkc * ((1.0 - p0) / (1.0 - phin)) ** 2
    sk_sem_tudo = float(np.sum(((1.0 + c["beta_f"] * P["Sf"]) / kc - 1.0) * W))
    return {"skin_k_offline": sk, "skin_sal": sk - sk_sem, "skin_sem_sal": sk_sem, "skin_sal_kc": sk - sk_sem_tudo}


def analisa(tag, pvi, regra="primeiro", t_lo=3.0):
    """Analise de uma amostra de uma rodada (curta ou longa)."""
    j, z = carrega(tag)
    c = const(j)
    i = amostra_idx(j, pvi)
    P = perfil(z, i)
    dx = float(z["x"][1] - z["x"][0])
    lin = j["amostras"][i]
    t = z["t"]
    xd = xs_amostras(j)
    x_dry = float(xd[i])
    v = v_fit(t, xd, t_lo, t[i])
    out = {"tag": tag, "conjunto": j["conjunto"], "N": len(z["x"]), "dx": dx, "pvi": pvi, "t": float(t[i]),
           "x_dry30": x_dry, "x_dry04": lin["x_dry04"], "x_dry0": lin["x_dry0"], "v_dry": v,
           "skin_k": lin["skin_k"], "skin_ap": lin["skin_ap"], "k_glob": lin["k_glob"], "J": lin["J"],
           "kappa_min": float(P["kappa"].min()), "x_kappa_min": float(P["x"][int(np.argmin(P["kappa"]))]),
           "int_Sa": float(P["Sa"].sum() * dx), "int_Sf": float(P["Sf"].sum() * dx), "int_D": float(P["D"].sum() * dx),
           "Sa0": float(P["Sa"][0]), "salt_err": lin["salt_err"], "fines_err": lin["fines_err"],
           "water_err": lin["water_err"]}
    out.update(skins_offline(P, c, dx))
    pl, npl = patamar(P, x_dry)
    out.update({"plateau": pl, "n_plateau": npl})
    if np.isfinite(v) and x_dry > 0.5:
        ka = idx_frente(P, regra)
        ea = est(P, ka)
        r = rh_sal(ea, v)
        kb = idx_atras(P, v, c, dx)
        eb = est(P, kb)
        out.update({"regra": regra, "ahead_k": ka, "ahead_dk": ka - i_dry(P), "ahead_S_l": ea["S_l"], "ahead_phi": ea["phi"],
                    "ahead_Y": ea["Y"], "ahead_f": ea["f"], "ahead_psi_l": ea["psi_l"], "ahead_F_C": ea["F_C"],
                    "ahead_phiC": ea["phi"] * ea["C"], "behind_k": kb, "behind_F_C": eb["F_C"],
                    "behind_phiC": eb["phi"] * eb["C"], "T_a": r["T_a"], "F_a": r["F_a"], "Sa_prev": r["Sa_prev"],
                    "frac_fluxo": r["frac_fluxo"], "law_ratio": pl / r["Sa_prev"] if np.isfinite(pl) else float("nan"),
                    "v_C": v_C(eb, ea)})
        out["c_RH"] = v / out["v_C"] - 1.0
        out["D_meas"] = (eb["phi"] * eb["C"] - ea["phi"] * ea["C"]) / PHI0
    return out


def chegada_co2(tag):
    j, z = carrega(tag)
    ps = j["params"]["u_darcy"] / (j["params"]["porosidade"] * j["params"]["domain_length"])
    tm = z["p_t"] - 0.5 * z["p_dt"]
    out = {}
    for thr in (1e-6, 0.5):
        k = np.nonzero(z["p_FCL"] > thr)[0]
        out[f"pvi_BT_{thr:g}"] = float(tm[k[0]] * ps) if k.size else float("nan")
    out["pvi_fim"] = float(z["p_t"][-1] * ps)
    return out


def pvi_xdry(tag, alvo):
    j, z = carrega(tag)
    ps = j["params"]["u_darcy"] / (j["params"]["porosidade"] * j["params"]["domain_length"])
    x = xs_passos(z)
    t = z["p_t"]
    k = np.nonzero(x >= alvo)[0]
    if k.size == 0:
        return float("nan")
    k = int(k[0])
    if k == 0:
        return float(t[0] * ps)
    tt = t[k - 1] + (alvo - x[k - 1]) * (t[k] - t[k - 1]) / (x[k] - x[k - 1])
    return float(tt * ps)


def ordem_richardson(p1, p2, p3, r=2.0):
    d1, d2 = p1 - p2, p2 - p3
    if d1 == 0 or d2 == 0 or d1 * d2 <= 0:
        return float("nan"), float("nan")
    p = math.log(d1 / d2) / math.log(r)
    return p, p3 - d2 / (r ** p - 1.0)


def rel(a, b):
    return a / b - 1.0


def grava_csv(nome, linhas):
    cols = []
    for l in linhas:
        for k in l:
            if k not in cols:
                cols.append(k)
    with open(os.path.join(RES, nome), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for l in linhas:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in l.items()})


# ---------------------------------------------------------------------------
# Coleta de metricas
# ---------------------------------------------------------------------------
def coleta():
    ctx = {"ext": ext_constantes()}
    todos = sorted(t[:-5] for t in os.listdir(SF) if t.endswith(".json"))
    todos = [t for t in todos if existe(t)]
    ctx["tags"] = todos

    # --- tabela de rodadas: passos, cortes, balancos
    rod = []
    for t in todos:
        j, z = carrega(t)
        rod.append({"tag": t, "conjunto": j["conjunto"], "sensibilidade": j["experimental"], "protocolo": j["protocolo"],
                    "N": j["N"], "teto_L": j["teto_L"], "n_steps": j["n_steps"], "n_cuts": j["n_cuts"],
                    "tempo_s": j["tempo_s"], "pvi_fim": j["amostras"][-1]["pvi"],
                    "salt_err_max": max(abs(l["salt_err"]) for l in j["amostras"]),
                    "fines_err_max": max(abs(l["fines_err"]) for l in j["amostras"]),
                    "water_err_fim": j["amostras"][-1]["water_err"],
                    "dt_med": float(np.mean(z["p_dt"])), "dt_min": float(np.min(z["p_dt"]))})
    grava_csv("rodadas.csv", rod)
    ctx["rodadas"] = rod

    # --- historico por amostra (todas as rodadas)
    hist = []
    for t in todos:
        j, z = carrega(t)
        for l in j["amostras"]:
            h = {"tag": t, "conjunto": j["conjunto"], "N": j["N"]}
            h.update({k: l[k] for k in ("pvi", "t", "skin_k", "skin_ap", "k_glob", "J", "RD", "x_dry30", "x_dry04",
                                        "x_dry0", "salt_err", "fines_err", "water_err", "n_steps", "n_cuts")})
            i = amostra_idx(j, l["pvi"])
            P = perfil(z, i)
            dx = float(z["x"][1] - z["x"][0])
            xd = float(xd_nan0([l["x_dry30"]], [l["x_dry0"]], j["params"]["domain_length"])[0])
            h.update({"int_Sa": float(P["Sa"].sum() * dx), "int_Sf": float(P["Sf"].sum() * dx),
                      "int_D": float(P["D"].sum() * dx), "kappa_min": float(P["kappa"].min()),
                      "plateau": patamar(P, xd)[0]})
            if xd > 0.5:
                ka = idx_frente(P, "dk4")
                ea = est(P, ka)
                h.update({"ahead_dk4_S_l": ea["S_l"], "ahead_dk4_f": ea["f"], "ahead_dk4_omega": ea["Y"] / max(ea["S_l"], 1e-3),
                          "ahead_dk4_T": ea["phi"] * (ea["Y"] + ea["A"]) + ea["Sa"],
                          "ahead_dk4_F": U * ea["psi_l"] * (ea["Y"] + ea["A"]), "ahead_dk4_F_C": ea["F_C"],
                          "ahead_dk4_phiC": ea["phi"] * ea["C"]})
            hist.append(h)
    grava_csv("historico.csv", hist)

    # --- precondicao: S0 800 contra o historico armazenado
    j, _ = carrega("B_S0")
    hv3 = list(csv.DictReader(open(vc.V3_DIR + "/v3_historico.csv")))[1:]
    dif = []
    for r in hv3:
        a = j["amostras"][amostra_idx(j, float(r["pvi"]))]
        dif.append({"pvi": float(r["pvi"]), **{k: a[k] - float(r[k]) for k in ("skin_k", "skin_ap", "k_glob", "J", "RD",
                                                                                 "salt_err", "fines_err", "water_err")}})
    grava_csv("reproducao_historico_v3.csv", dif)
    ctx["rep_v3"] = {k: max(abs(d[k]) for d in dif) for k in ("skin_k", "skin_ap", "k_glob", "J", "water_err")}

    # --- serie de malha S0 armazenada (pacote, M4) contra A_S0_N*
    rep_m = {}
    for N in (500, 1000, 2000):
        tag = f"A_S0_N{N}"
        if not existe(tag):
            continue
        s = json.load(open(f"{EXIST}/v3_confere_conv_study_N{N}.json"))
        j, _ = carrega(tag)
        rep_m[N] = max(max(abs(j["amostras"][amostra_idx(j, r["pvi"])]["skin_k"] - r["skin_k"]),
                           abs(j["amostras"][amostra_idx(j, r["pvi"])]["k_glob"] - r["k_glob"])) for r in s["serie"])
    ctx["rep_malha"] = rep_m

    # --- rodadas compartilhadas com V10 (mesmos perfis?)
    comp = {}
    pares = [("B_S1", "b_S1_N800"), ("B_S1g", "b_S1g_N800"), ("B_S0", "b_S0_N800")]
    for N in (500, 1000, 2000):
        for cj in ("S0", "S1", "S1g"):
            pares.append((f"A_{cj}_N{N}", f"a_{cj}_N{N}"))
    for meu, dele in pares:
        if not (existe(meu) and os.path.exists(f"{V10SF}/{dele}.npz")):
            continue
        j, z = carrega(meu)
        w = np.load(f"{V10SF}/{dele}.npz")
        n = min(len(w["pvi"]), len(z["pvi"]))
        assert np.allclose(w["pvi"][:n], z["pvi"][:n])
        comp[meu] = max(float(np.max(np.abs(w[k][:n] - z[k][:n]))) for k in ("Sa", "S_l", "Y", "A", "phi"))
    ctx["rep_V10"] = comp

    # --- analise PVI 0.35 (800) e PVI 0.30 (malhas)
    an = []
    for t in todos:
        j, _ = carrega(t)
        pv = []
        if j["protocolo"] == "v3":
            pv = [0.30, 0.35]
        elif j["protocolo"] == "malha":
            pv = [0.30]
        elif t == "L_S1_N400_pvi0.5":
            pv = [0.30]
        for p in pv:
            for regra in ("primeiro", "dk4"):
                d = analisa(t, p, regra)
                d.update(chegada_co2(t))
                an.append(d)
    grava_csv("analise_amostras.csv", an)
    ctx["an"] = an
    return ctx


def pega(ctx, tag, pvi, regra="primeiro"):
    for d in ctx["an"]:
        if d["tag"] == tag and abs(d["pvi"] - pvi) < 1e-9 and d.get("regra", regra) == regra:
            return d
    return None


# ---------------------------------------------------------------------------
# Rodadas longas
# ---------------------------------------------------------------------------
def analisa_longa_S2(ctx, tag="L_S2_N400"):
    """Patamar de S2 (rodada longa) contra a RH do sal com o estado medido e contra o teto fechado."""
    j, z = carrega(tag)
    c = const(j)
    dx = float(z["x"][1] - z["x"][0])
    i_f = len(z["t"]) - 1
    P = perfil(z, i_f)
    xs = xs_amostras(j)
    x_fim = float(xs[i_f])
    pl, npl = patamar(P, x_fim)
    # intervalo em que as celulas da janela do patamar secaram: x_dry de 1 a x_fim - 1 (por passo)
    pt, px = z["p_t"], xs_passos(z)
    sel = (px >= 1.0) & (px <= x_fim - 1.0 + 1e-12)
    t_lo, t_hi = float(pt[sel].min()), float(pt[sel].max())
    v_pl = float(np.polyfit(pt[sel], px[sel], 1)[0])
    # estado a frente (dk4) nas amostras dentro do intervalo
    ii = [i for i, tt in enumerate(z["t"]) if t_lo - 1e-9 <= tt <= t_hi + 1e-9]
    Ts, Fs, Sls, fs, rows = [], [], [], [], []
    for i in ii:
        Pi = perfil(z, i)
        ea = est(Pi, idx_frente(Pi, "dk4"))
        r = rh_sal(ea, v_pl)
        Ts.append(r["T_a"]); Fs.append(r["F_a"]); Sls.append(ea["S_l"]); fs.append(ea["f"])
        rows.append({"pvi": float(z["pvi"][i]), "t": float(z["t"][i]), "x_dry30": float(xs[i]), "S_l_a": ea["S_l"],
                     "f_a": ea["f"], "T_a": r["T_a"], "F_a": r["F_a"], "Sa_prev_v_pl": r["Sa_prev"]})
    T_m, F_m = float(np.mean(Ts)), float(np.mean(Fs))
    Sa_prev = T_m - F_m / v_pl
    # estado a frente na ultima amostra (leitura literal: estado medido no fim)
    ea_f = est(P, idx_frente(P, "dk4"))
    v_f = float(np.polyfit(pt[(pt >= z["t"][i_f] - 60.0)], px[(pt >= z["t"][i_f] - 60.0)], 1)[0])
    r_f = rh_sal(ea_f, v_f)
    teto = PHI0 * S_WR * c["omega_0"] * (1.0 - c["c_g"])
    teto_PQ = [float(r["S_s_max_PHREEQC"]) for r in ctx["ext"]["teto_PQ"]
               if r["co2"] == "comCO2" and abs(float(r["S_w_ef"]) - 0.558) < 1e-9]
    out = {"tag": tag, "pvi": float(z["pvi"][i_f]), "x_dry_fim": x_fim, "plateau": pl, "n_plateau": npl,
           "t_janela": [t_lo, t_hi], "v_dry_janela": v_pl, "T_a_medio": T_m, "F_a_medio": F_m, "Sa_prev": Sa_prev,
           "frac_fluxo": F_m / (v_pl * T_m), "law_ratio": pl / Sa_prev, "plateau_sobre_Ta": pl / T_m,
           "S_l_a_medio": float(np.mean(Sls)), "S_l_a_sobre_swr": float(np.mean(Sls)) / S_WR - 1.0,
           "um_menos_f_medio": float(1.0 - np.mean(fs)),
           "Sa_prev_final": r_f["Sa_prev"], "law_ratio_final": pl / r_f["Sa_prev"], "v_dry_final": v_f,
           "S_l_a_final": ea_f["S_l"], "teto_fechado": teto, "plateau_sobre_teto": pl / teto,
           "teto_PQ_D1_CO2_swr": teto_PQ[0] if teto_PQ else float("nan"),
           "plateau_sobre_teto_PQ": pl / teto_PQ[0] if teto_PQ else float("nan"),
           "Sa_janela": [float(v) for v in P["Sa"][(P["x"] >= 1.0) & (P["x"] <= x_fim - 1.0)]],
           "amostras": rows}
    # V09: v_a, v_b com as constantes de S2 (omega_r = omega_0 (1 - c_g)), Pi contra o PHREEQC
    cw, cg, om = c["c_w"], c["c_g"], c["omega_0"]
    om_r = om * (1.0 - cg)
    Da = S_WR * (1.0 - om_r - cg) + cw * (1.0 - S_WR)
    Db = S_WR * (1.0 - cg) + cw * (1.0 - S_WR)
    va, vb = U * cw / (PHI0 * Da), U * cw / (PHI0 * Db)
    e = ctx["ext"]
    Pi_PQ = e["n_int"] * e["Vm_mix_m0"] / (e["v_bCO2"] / S_WR)
    out.update({"v_a_V09": va, "v_b_V09": vb, "beta_f": (va - v_pl) / (va - vb), "Pi_sf": U / (PHI0 * v_pl),
                "Pi_PQ": Pi_PQ, "Pi_sf_sobre_Pi_PQ": U / (PHI0 * v_pl) / Pi_PQ})
    return out


def razao_velocidades(ctx, tag2="L_S2_N400", tag1="L_S1_N400_pvi0.5", regra1="dk4"):
    """v_dry(S2)/v_dry(S1) contra v_C(S2)/v_C(S1). S1: amostras 3 <= t <= 10.5 (PVI 0.35); S2: x_dry de 1 ao fim.
    Estado a frente: S2 sempre dk4 (salmoura drenada, S_l < 0.6); S1 pela regra regra1 (padrao dk4, igual a S2;
    "primeiro" e a variante de V10, registrada na revisao r1)."""
    res = {}
    # S2
    j2, z2 = carrega(tag2)
    c2 = const(j2)
    dx2 = float(z2["x"][1] - z2["x"][0])
    xs2 = xs_amostras(j2)
    pt, px = z2["p_t"], xs_passos(z2)
    sel = px >= 1.0
    v2 = float(np.polyfit(pt[sel], px[sel], 1)[0])
    t_lo2 = float(pt[sel].min())
    vc2, Dm2, FF2 = [], [], []
    for i, tt in enumerate(z2["t"]):
        if tt >= t_lo2 - 1e-9 and xs2[i] >= 1.0:
            P = perfil(z2, i)
            eb, ea = est(P, idx_atras(P, v2, c2, dx2)), est(P, idx_frente(P, "dk4"))
            vc2.append(v_C(eb, ea)); Dm2.append((eb["phi"] * eb["C"] - ea["phi"] * ea["C"]) / PHI0)
            FF2.append(eb["F_C"] - ea["F_C"])
    res["S2"] = {"tag": tag2, "v_dry": v2, "v_C": float(np.mean(vc2)), "D_meas": float(np.mean(Dm2)),
                 "dF": float(np.mean(FF2)), "c_w": c2["c_w"], "n_amostras": len(vc2), "t_lo": t_lo2,
                 "c_RH": v2 / float(np.mean(vc2)) - 1.0}
    # S1
    for tag1_ in (tag1, "B_S1"):
        if not existe(tag1_):
            continue
        j1, z1 = carrega(tag1_)
        c1 = const(j1)
        dx1 = float(z1["x"][1] - z1["x"][0])
        xs1 = xs_amostras(j1)
        v1 = v_fit(z1["t"], xs1, 3.0, 10.5)
        vc1, Dm1, FF1 = [], [], []
        for i, tt in enumerate(z1["t"]):
            if 3.0 - 1e-9 <= tt <= 10.5 + 1e-9:
                P = perfil(z1, i)
                eb, ea = est(P, idx_atras(P, v1, c1, dx1)), est(P, idx_frente(P, regra1))
                vc1.append(v_C(eb, ea)); Dm1.append((eb["phi"] * eb["C"] - ea["phi"] * ea["C"]) / PHI0)
                FF1.append(eb["F_C"] - ea["F_C"])
        r1 = {"tag": tag1_, "v_dry": v1, "v_C": float(np.mean(vc1)), "D_meas": float(np.mean(Dm1)),
              "dF": float(np.mean(FF1)), "c_w": c1["c_w"], "n_amostras": len(vc1), "c_RH": v1 / float(np.mean(vc1)) - 1.0}
        s2 = res["S2"]
        r1["razao_medida"] = s2["v_dry"] / v1
        r1["razao_prevista"] = s2["v_C"] / r1["v_C"]
        r1["razao_literal"] = (s2["c_w"] / s2["D_meas"]) / (c1["c_w"] / r1["D_meas"])
        r1["desvio"] = r1["razao_medida"] / r1["razao_prevista"] - 1.0
        r1["desvio_literal"] = r1["razao_medida"] / r1["razao_literal"] - 1.0
        # equivalencia de tempo (por passo)
        x2 = xs_passos(z2); t2 = z2["p_t"]
        x1 = xs_passos(z1); t1 = z1["p_t"]
        for nome, rr in (("prevista", r1["razao_prevista"]), ("literal", r1["razao_literal"])):
            jan = (x2 <= 3.0) & (rr * t2 <= t1[-1])
            x1i = np.interp(rr * t2[jan], t1, x1)
            d = x2[jan] - x1i
            k = int(np.argmax(np.abs(d)))
            r1[f"equiv_{nome}_max_abs"] = float(np.abs(d).max())
            r1[f"equiv_{nome}_x_no_max"] = float(x2[jan][k])
            r1[f"equiv_{nome}_dx_S2"] = dx2
            r1[f"equiv_{nome}_n_passos"] = int(jan.sum())
            # so a parte com x_dry(S2) >= 1 (frente em salmoura drenada)
            j2b = jan & (x2 >= 1.0)
            if j2b.any():
                r1[f"equiv_{nome}_max_abs_x_ge_1"] = float(np.abs(x2[j2b] - np.interp(rr * t2[j2b], t1, x1)).max())
        res[tag1_] = r1
    return res


def equivalencia_cw(ctx):
    """Registrado: x_dry(t; c_w) contra x_dry(r t; S0) nas rodadas longas de 400 celulas, r = v_C(c_w)/v_C(S0) nas
    amostras (dk4 e celula atras da zona de atraso), em 0 <= x_dry <= 3."""
    out = []
    j0, z0 = carrega("L_S0_N400")
    for tag in ("L_cw02_N400", "L_cw005_N400"):
        if not existe(tag):
            continue
        j, z = carrega(tag)
        vv = {}
        for tg, jj, zz in (("cw", j, z), ("S0", j0, z0)):
            c = const(jj)
            dx = float(zz["x"][1] - zz["x"][0])
            xs = xs_amostras(jj)
            sel = (xs >= 1.0) & (xs <= 3.0)
            idx = np.nonzero(sel)[0]
            v = v_fit(zz["t"][idx], xs[idx], -1, 1e9) if idx.size >= 3 else float(
                np.polyfit(zz["p_t"][(xs_passos(zz) >= 1) & (xs_passos(zz) <= 3)],
                           xs_passos(zz)[(xs_passos(zz) >= 1) & (xs_passos(zz) <= 3)], 1)[0])
            vcs = []
            for i in idx:
                P = perfil(zz, i)
                vcs.append(v_C(est(P, idx_atras(P, v, c, dx)), est(P, idx_frente(P, "dk4"))))
            vv[tg] = (v, float(np.mean(vcs)) if vcs else float("nan"))
        r = vv["cw"][1] / vv["S0"][1]
        x2, t2 = xs_passos(z), z["p_t"]
        x1, t1 = xs_passos(z0), z0["p_t"]
        jan = (x2 <= 3.0) & (r * t2 <= t1[-1])
        d = x2[jan] - np.interp(r * t2[jan], t1, x1)
        out.append({"tag": tag, "v_dry": vv["cw"][0], "v_C": vv["cw"][1], "v_dry_S0": vv["S0"][0], "v_C_S0": vv["S0"][1],
                    "razao_medida": vv["cw"][0] / vv["S0"][0], "razao_prevista": r,
                    "equiv_max_abs": float(np.abs(d).max()), "dx": float(z["x"][1] - z["x"][0])})
    return out


ALVOS_X = (0.5, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0)
FAMILIA_CW = ("L_S0_N400", "L_cw02_N400", "L_cw005_N400")      # so c_w varia (demais constantes de S0)
FAMILIA_CAL = ("L_S1_N400_pvi0.5", "L_S2_N400")                 # S2 = S1 + c_w fisico (c_s, omega_0, c_g de S1)


def skin_x_dry_igual(ctx):
    """skin_k e suas parcelas a x_dry igual (interpolacao linear entre amostras consecutivas), por rodada longa.
    Familia so-c_w: S0, cw02, cw005 (demais constantes de S0). Familia calibrada: S1 (c_w 0.08) e S2 (c_w fisico), que
    diferem so em c_w. 'skin_sem_sal' = skin_k com o termo beta_a Sa retirado de R_dmg (mantem a halita na porosidade);
    'skin_sal' = skin_k - skin_sem_sal; 'skin_sal_kc' retira tambem a halita da porosidade de Kozeny-Carman."""
    out = []
    for tag in FAMILIA_CW + FAMILIA_CAL + ("L_cw02_N800",):
        if not existe(tag):
            continue
        j, z = carrega(tag)
        c = const(j)
        dx = float(z["x"][1] - z["x"][0])
        xs = xs_amostras(j)
        cols = {"pvi": [l["pvi"] for l in j["amostras"]], "skin_k": [l["skin_k"] for l in j["amostras"]],
                "skin_ap": [l["skin_ap"] for l in j["amostras"]], "k_glob": [l["k_glob"] for l in j["amostras"]]}
        for k in ("skin_sal", "skin_sem_sal", "skin_sal_kc", "int_Sa", "int_Sf", "int_D"):
            cols[k] = []
        for i in range(len(xs)):
            P = perfil(z, i)
            so = skins_offline(P, c, dx)
            cols["skin_sal"].append(so["skin_sal"]); cols["skin_sem_sal"].append(so["skin_sem_sal"])
            cols["skin_sal_kc"].append(so["skin_sal_kc"])
            cols["int_Sa"].append(float(P["Sa"].sum() * dx)); cols["int_Sf"].append(float(P["Sf"].sum() * dx))
            cols["int_D"].append(float(P["D"].sum() * dx))
        cols = {k: np.asarray(v, dtype=float) for k, v in cols.items()}
        fam = "so_cw" if tag in FAMILIA_CW else ("calibrada" if tag in FAMILIA_CAL else "malha")
        for alvo in ALVOS_X:
            k = np.nonzero(xs >= alvo)[0]
            lin = {"tag": tag, "familia": fam, "N": j["N"], "c_w": c["c_w"], "x_dry": alvo}
            if k.size == 0 or k[0] == 0:
                lin.update({n: float("nan") for n in cols})
            else:
                k = int(k[0]); w = (alvo - xs[k - 1]) / (xs[k] - xs[k - 1])
                lin.update({n: float(v[k - 1] + w * (v[k] - v[k - 1])) for n, v in cols.items()})
            out.append(lin)
    return out


def _sx(sx, tag, alvo, campo="skin_k"):
    for s in sx:
        if s["tag"] == tag and s["x_dry"] == alvo:
            return s.get(campo, float("nan"))
    return float("nan")


# ---------------------------------------------------------------------------
# Veredito
# ---------------------------------------------------------------------------
def solver_tight_falhas():
    f = os.path.join(RES, "solver_tight", "falhas_newton.json")
    return json.load(open(f)) if os.path.exists(f) else {}


def solver_tight_resumo():
    """resultados/solver_tight/resumo.json (analisa_solver_tight.py), se existir."""
    f = os.path.join(RES, "solver_tight", "resumo.json")
    return json.load(open(f)) if os.path.exists(f) else None


def veredictos(ctx):
    vc.limpa_veredito(TESTE)
    V = lambda *a, **k: vc.veredito(TESTE, *a, **k)  # noqa: E731
    M = {}

    # 1. precondicao
    r = ctx["rep_v3"]
    V("reproducao_historico_v3_S0_800", r["skin_k"], 0.0, 1e-10, r["skin_k"] <= 1e-10, "none", malha=800,
      criterio="max |skin_k(nova) - skin_k(v3_historico.csv)| <= 1e-10 (18 amostras, PVI 0.02 a 0.35)",
      conjunto="S0", grupo="ferramenta",
      nota=f"skin_ap {r['skin_ap']:.1e}, k_glob {r['k_glob']:.1e}, J {r['J']:.1e}, water_err {r['water_err']:.1e}; "
           "condicao para qualquer razao")
    for N, d in ctx["rep_malha"].items():
        V(f"reproducao_serie_malha_S0_N{N}", d, 0.0, 1e-9, d <= 1e-9, "none", malha=N, conjunto="S0", grupo="ferramenta",
          criterio="max |skin_k|, |k_glob| contra 00_mapas/existentes/v3_confere_conv_study_N*.json <= 1e-9",
          nota="serie de malha armazenada do pacote (M4) reproduzida")
    if ctx["rep_V10"]:
        mx = max(ctx["rep_V10"].values())
        V("rodadas_compartilhadas_V10", mx, 0.0, 1e-9, mx <= 1e-9, "none", grupo="ferramenta",
          criterio="max |dif| de Sa, S_l, Y, A, phi contra V10 (b_*_N800, a_*_N500/1000/2000) <= 1e-9",
          nota="rodadas S0, S1, S1g refeitas por V12 para gravar skin e campos que V10 nao guarda: " +
               ", ".join(f"{k} {v:.1e}" for k, v in sorted(ctx["rep_V10"].items())))

    # 2. fator de sal
    for malha, pvi, pref in ((800, 0.35, "B_{}"), (2000, 0.30, "A_{}_N2000"), (1000, 0.30, "A_{}_N1000")):
        s0 = pega(ctx, pref.format("S0"), pvi)
        if s0 is None:
            continue
        for cj in ("S1", "S1g", "so_cs", "so_cg1", "so_cg2", "so_ce", "S3", "so_ceA"):
            sk = pega(ctx, pref.format(cj), pvi)
            if sk is None or not np.isfinite(sk.get("plateau", float("nan"))):
                continue
            f_pl = s0["plateau"] / sk["plateau"]
            f_rh = s0["Sa_prev"] / sk["Sa_prev"]
            f_int = s0["int_Sa"] / sk["int_Sa"]
            f_int_prev = f_rh * s0["x_dry30"] / sk["x_dry30"]
            M[f"fator_{cj}_{malha}"] = {"plato": f_pl, "rh": f_rh, "int": f_int, "int_prev": f_int_prev}
            crit = malha in (800, 2000)
            exp = cj in SENS
            cls_pl = "none" if abs(f_pl / f_rh - 1) <= 0.03 else "M"
            V(f"fator_sal_plato_N{malha}", f_pl, f_rh, 0.03, (abs(f_pl / f_rh - 1) <= 0.03) if (crit and not exp) else None,
              cls_pl, malha=malha, conjunto=rotulo(cj),
              criterio=("|fator_plato/fator_RH - 1| <= 3 %" if crit and not exp else "registrado"),
              nota=f"PVI {pvi}; desvio {f_pl / f_rh - 1:+.4f}; contra 1.996: {f_pl / AUDITORIA - 1:+.4f}; "
                   f"law_ratio S0 {s0['law_ratio']:.4f}, {cj} {sk['law_ratio']:.4f}")
            # inventario: tres referencias, todas REGISTRADAS (revisao r1, item M2). O fator de patamar e o criterio principal.
            #  literal: fator_RH (a RH do sal preve o patamar, nao o inventario);
            #  x_dry medido: fator_RH x x_dry(S0)/x_dry(Sk) (consistencia perfil-extensao; NAO e preditivo);
            #  preditivo: fator_RH x v_C(S0)/v_C(Sk) (extensao da zona seca pela RH de C, V09).
            f_int_vc = f_rh * s0["v_C"] / sk["v_C"]
            M[f"fator_{cj}_{malha}"].update({"int_literal": f_rh, "int_vC": f_int_vc})
            enome = rotulo(cj)
            dl = f_int / f_rh - 1
            dm = f_int / f_int_prev - 1
            dp = f_int / f_int_vc - 1
            V(f"fator_sal_integral_literal_N{malha}", f_int, f_rh, 0.03, None, "none", malha=malha, conjunto=enome,
              criterio="registrado: |fator_int/fator_RH - 1| (leitura literal da matriz; a RH do sal preve o patamar)",
              nota=f"PVI {pvi}; desvio {dl:+.4f} ({'fora' if abs(dl) > 0.03 else 'dentro'} de 3 %)")
            V(f"fator_sal_integral_xdry_medido_N{malha}", f_int, f_int_prev, 0.03, None, "none", malha=malha, conjunto=enome,
              criterio="registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido",
              nota=f"PVI {pvi}; int Sa {s0['int_Sa']:.5f}/{sk['int_Sa']:.5f}; x_dry {s0['x_dry30']:.4f}/{sk['x_dry30']:.4f}; "
                   f"desvio {dm:+.4f}; contra 1.996: {f_int / AUDITORIA - 1:+.4f}")
            V(f"fator_sal_integral_pred_vC_N{malha}", f_int, f_int_vc, 0.03, None, "none", malha=malha, conjunto=enome,
              criterio="registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra",
              nota=f"PVI {pvi}; v_C {s0['v_C']:.5f}/{sk['v_C']:.5f}; desvio {dp:+.4f} ({'fora' if abs(dp) > 0.03 else 'dentro'} de 3 %); "
                   f"x_dry medido {s0['x_dry30'] / sk['x_dry30']:.4f} contra v_C {s0['v_C'] / sk['v_C']:.4f}")

    # 3. patamar de S2 (longa)
    if existe("L_S2_N400"):
        L = analisa_longa_S2(ctx)
        ctx["longa_S2"] = L
        ok = abs(L["law_ratio"] - 1) <= 0.03
        V("plato_S2_contra_RH_sal", L["plateau"], L["Sa_prev"], 0.03, ok, "none" if ok else "M", malha=400, conjunto="S2",
          criterio="|plateau/(T_a - F_a/v_dry) - 1| <= 3 %, estado a frente medido (dk4) no intervalo de secagem da janela",
          nota=f"law_ratio {L['law_ratio']:.4f}; F_a/(v T_a) = {L['frac_fluxo']:.4f}; plateau/T_a {L['plateau_sobre_Ta']:.4f}; "
               f"v_dry {L['v_dry_janela']:.5f}; janela t {L['t_janela'][0]:.0f}-{L['t_janela'][1]:.0f}; "
               f"com o estado final: {L['law_ratio_final']:.4f}; PVI {L['pvi']:.1f}, x_dry {L['x_dry_fim']:.3f}, n {L['n_plateau']}")
        V("plato_S2_sobre_teto_fechado", L["plateau_sobre_teto"] - 1, 0.0, 0.06, None, "none", malha=400, conjunto="S2",
          criterio="registrado (previsto < 6 %): plateau/(phi0 s_wr omega_0 (1 - c_g)) - 1",
          nota=f"plateau {L['plateau']:.6f}; teto {L['teto_fechado']:.6f}; contra o D1 do PHREEQC com CO2 em S_w,ef = s_wr "
               f"({L['teto_PQ_D1_CO2_swr']:.6f}): {L['plateau_sobre_teto_PQ'] - 1:+.4f}")
        V("S_l_a_frente_S2_sobre_s_wr", L["S_l_a_sobre_swr"], 0.0, None, None, "none", malha=400, conjunto="S2",
          criterio="registrado: S_l,a/s_wr - 1 (media no intervalo), 1 - f medio",
          nota=f"S_l,a medio {L['S_l_a_medio']:.4f}; final {L['S_l_a_final']:.4f}; 1 - f {L['um_menos_f_medio']:.2e}")
        V("v_dry_S2_faixa_V09", L["v_dry_janela"], [L["v_b_V09"], L["v_a_V09"]], None, None, "none", malha=400, conjunto="S2",
          criterio="registrado: v_dry na faixa [v_b, v_a] de V09 (salmoura residual, omega_r = omega_0 (1 - c_g))",
          nota=f"beta_f = {L['beta_f']:.3f}; Pi_sf = u/(phi0 v_dry) = {L['Pi_sf']:.1f} PV/PV contra Pi_PQ = {L['Pi_PQ']:.1f} "
               f"(V09): {L['Pi_sf_sobre_Pi_PQ'] - 1:+.4f}")

    # 4. razao de velocidades e equivalencia de tempo
    if existe("L_S2_N400") and existe("L_S1_N400_pvi0.5"):
        R = razao_velocidades(ctx)
        ctx["razao"] = R
        r = R["L_S1_N400_pvi0.5"]
        ok = abs(r["desvio"]) <= 0.05
        V("razao_velocidades_S2_S1", r["razao_medida"], r["razao_prevista"], 0.05, ok, "none" if ok else "M", malha=400,
          conjunto="S2/S1", criterio="|v_dry(S2)/v_dry(S1) / (v_C(S2)/v_C(S1)) - 1| <= 5 %",
          nota=f"v_dry S2 {R['S2']['v_dry']:.6f}, S1 {r['v_dry']:.5f}; v_C S2 {R['S2']['v_C']:.6f}, S1 {r['v_C']:.5f}; "
               f"c_RH S2 {R['S2']['c_RH']:+.4f}, S1 {r['c_RH']:+.4f}; forma literal c_w D_S1/(c_w D_S2): {r['razao_literal']:.5f} "
               f"(desvio {r['desvio_literal']:+.4f}); 1/razao = {1 / r['razao_medida']:.1f}")
        ok = r["equiv_prevista_max_abs"] <= r["equiv_prevista_dx_S2"]
        V("equivalencia_tempo_x_dry", r["equiv_prevista_max_abs"], r["equiv_prevista_dx_S2"], 1.0, ok, "none" if ok else "M",
          malha=400, conjunto="S2/S1",
          criterio="max |x_dry(t; S2) - x_dry(r t; S1)| <= 1 celula (dx = 0.25) em 0 <= x_dry <= 3, r = v_C(S2)/v_C(S1)",
          nota=f"r = {r['razao_prevista']:.6f}; maximo em x_dry(S2) = {r['equiv_prevista_x_no_max']:.3f}; "
               f"so x_dry >= 1: {r.get('equiv_prevista_max_abs_x_ge_1', float('nan')):.3f}; com r literal: "
               f"{r['equiv_literal_max_abs']:.3f}; {r['equiv_prevista_n_passos']} passos")
        Rp = razao_velocidades(ctx, regra1="primeiro")
        rp, bp = Rp["L_S1_N400_pvi0.5"], Rp.get("B_S1")
        V("razao_velocidades_S2_S1_regra_primeiro", rp["razao_medida"], rp["razao_prevista"], 0.05, None, "none", malha=400,
          conjunto="S2/S1", criterio="registrado: S1 com a regra 'primeiro' (V10) no estado a frente; S2 com dk4",
          nota=f"desvio {rp['desvio']:+.4f}; literal {rp['desvio_literal']:+.4f}; S1 de 800 celulas (B_S1): "
               f"{(bp['desvio'] if bp else float('nan')):+.4f}, literal {(bp['desvio_literal'] if bp else float('nan')):+.4f}; "
               f"regra do criterio: dk4 em S1 e S2")
        if "B_S1" in R:
            b = R["B_S1"]
            V("razao_velocidades_S2_S1_malha_mista", b["razao_medida"], b["razao_prevista"], 0.05, None, "none",
              malha="400/800", conjunto="S2/S1", criterio="registrado: S1 de 800 celulas (B_S1) contra S2 de 400",
              nota=f"desvio {b['desvio']:+.4f}; equivalencia max |dx| {b['equiv_prevista_max_abs']:.3f}")
        for e in equivalencia_cw(ctx):
            V("equivalencia_tempo_x_dry_cw", e["equiv_max_abs"], e["dx"], None, None, "none", malha=400,
              conjunto=e["tag"].split("_")[1], criterio="registrado: x_dry(t; c_w) contra x_dry(r t; S0), r = v_C(c_w)/v_C(S0)",
              nota=f"razao medida {e['razao_medida']:.4f}, prevista {e['razao_prevista']:.4f}")

    # 5. PVI para x_dry = 1 e chegada de CO2
    pv1 = {}
    for t in ctx["tags"]:
        j, _ = carrega(t)
        if j["protocolo"] in ("v3", "longa"):
            pv1[t] = pvi_xdry(t, 1.0)
    ctx["pvi_x1"] = pv1
    grava_csv("pvi_x_dry_1_e_chegada.csv", [{"tag": t, "pvi_x_dry_1": pv1[t], **chegada_co2(t)} for t in pv1])
    for t in ("B_S0", "B_S1", "B_S2", "B_S3", "L_S0_N400", "L_S1_N400_pvi0.5", "L_cw02_N400", "L_cw005_N400", "L_S2_N400"):
        if t in pv1:
            V("pvi_para_x_dry_1", pv1[t], None, None, None, "none", malha=carrega(t)[0]["N"], conjunto=t,
              criterio="registrado (S0 ~0.07; S2 previsto ~3-4)", nota="primeiro passo com x_dry(S_l = 0.30) >= 1, interpolado")
    if "L_S2_N400" in pv1 and "L_S1_N400_pvi0.5" in pv1:
        V("pvi_x_dry_1_razao_S2_S1", pv1["L_S2_N400"] / pv1["L_S1_N400_pvi0.5"], 50.0, None, None, "none", malha=400,
          conjunto="S2/S1", criterio="registrado (esperado ~50)",
          nota=f"S2/S0 (400): {pv1['L_S2_N400'] / pv1['L_S0_N400']:.1f}")
    bt = []
    for t in ctx["tags"]:
        j, _ = carrega(t)
        if j["protocolo"] in ("v3", "longa") and not t.endswith("pvi0.5"):
            b = chegada_co2(t)
            bt.append((t, b))
            V("chegada_CO2_pvi", b["pvi_BT_1e-06"], None, None, None, "none", malha=j["N"], conjunto=t,
              criterio="registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40)",
              nota=f"fluxo > 0.5 em PVI {b['pvi_BT_0.5']:.4f}; rodada ate PVI {b['pvi_fim']:.2f}")

    # 6. observaveis em PVI 0.35 por conjunto
    for cj in ROT_B:
        d = pega(ctx, f"B_{cj}", 0.35)
        if d is None:
            continue
        V("observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]", [d["skin_k"], d["skin_ap"], d["k_glob"], d["kappa_min"]],
          None, None, None, "none", malha=800, conjunto=rotulo(cj), criterio="registrado",
          nota=f"x_dry {d['x_dry30']:.4f}; int Sa {d['int_Sa']:.5f}, int Sf {d['int_Sf']:.4f}, int D {d['int_D']:.4f}; "
               f"parcela de sal do skin {d['skin_sal']:.2f}; J {d['J']:.4f}")

    # 7. elasticidades
    els = []
    for malha, pvi, pref in ((800, 0.35, "B_{}"), (1000, 0.30, "A_{}_N1000"), (2000, 0.30, "A_{}_N2000")):
        s0 = pega(ctx, pref.format("S0"), pvi)
        if s0 is None:
            continue
        j0, _ = carrega(pref.format("S0"))
        c0 = const(j0)
        for k in OAT + (("so_ceA",) if malha == 800 else ()):
            d = pega(ctx, pref.format(k), pvi)
            if d is None:
                continue
            jk, _ = carrega(pref.format(k))
            ck = const(jk)
            nome = CONST_OAT[k]
            dl = math.log(ck[nome] / c0[nome])
            e = {"malha": malha, "pvi": pvi, "k": k, "constante": nome, "dln_const": dl}
            for q in ("skin_k", "skin_ap", "k_glob"):
                e[f"E_{q}"] = math.log(d[q] / s0[q]) / dl
                e[f"dln_{q}"] = math.log(d[q] / s0[q])
            if k == "so_cs":
                e["E_skin_k_por_c_s"] = math.log(d["skin_k"] / s0["skin_k"]) / math.log(ck["c_s"] / c0["c_s"])
            els.append(e)
    grava_csv("elasticidades.csv", els)
    ctx["els"] = els
    for k in OAT:
        e1 = [e for e in els if e["k"] == k and e["malha"] == 1000]
        e2 = [e for e in els if e["k"] == k and e["malha"] == 2000]
        e8 = [e for e in els if e["k"] == k and e["malha"] == 800]
        if e1 and e2:
            for q in ("skin_k", "skin_ap", "k_glob"):
                a, b = e1[0][f"E_{q}"], e2[0][f"E_{q}"]
                dv = b / a - 1.0
                ok = abs(dv) <= 0.05
                V(f"elasticidade_{q}_1000_vs_2000", b, a, 0.05, ok if q == "skin_k" else None,
                  "none" if ok else "D", malha="1000/2000", conjunto=k,
                  criterio=("|E(2000)/E(1000) - 1| <= 5 %" if q == "skin_k" else "registrado (o criterio e o do skin_k)"),
                  nota=f"constante {e1[0]['constante']}; E(800, PVI 0.35) = {e8[0][f'E_{q}']:.4f}" if e8 else "")

    # 7b. estimativa de Richardson das elasticidades de skin_k (revisao r1, item menor 1). A ordem da elasticidade nao foi
    # medida (so ha duas malhas com as rodadas um de cada vez): usa-se a faixa de ordens observadas do skin (0.37 a 0.56).
    for k in OAT:
        e1 = [e for e in els if e["k"] == k and e["malha"] == 1000]
        e2 = [e for e in els if e["k"] == k and e["malha"] == 2000]
        if not (e1 and e2):
            continue
        E1, E2 = e1[0]["E_skin_k"], e2[0]["E_skin_k"]
        ext = {p: E2 + (E2 - E1) / (2 ** p - 1) for p in (0.37, 0.45, 0.56)}
        M[f"richardson_E_skin_k_{k}"] = {"E1000": E1, "E2000": E2, "ext_p": ext}
        V("elasticidade_skin_k_richardson", [ext[0.37], ext[0.45], ext[0.56]], E2, None, None, "none", malha="1000/2000",
          conjunto=k, criterio="registrado: E(2000) + (E(2000) - E(1000))/(2^p - 1), p = 0.37; 0.45; 0.56 (ordens observadas do skin; ordem da elasticidade nao medida)",
          nota=f"E(1000) {E1:.5f}, E(2000) {E2:.5f}; E(2000)/E_ext - 1 (p = 0.45): {E2 / ext[0.45] - 1:+.4f} "
               f"(p = 0.37: {E2 / ext[0.37] - 1:+.4f}; p = 0.56: {E2 / ext[0.56] - 1:+.4f})")

    # 8. interacao
    for malha, pvi, pref in ((800, 0.35, "B_{}"),):
        s0, s2 = pega(ctx, pref.format("S0"), pvi), pega(ctx, pref.format("S2"), pvi)
        oats = [pega(ctx, pref.format(k), pvi) for k in ("so_cs", "so_cg1", "so_cw")]
        if s0 is None or s2 is None or any(o is None for o in oats):
            continue
        txt = []
        for q in ("skin_k", "skin_ap", "k_glob"):
            tot = math.log(s2[q] / s0[q])
            parc = [math.log(o[q] / s0[q]) for o in oats]
            inter = tot - sum(parc)
            M[f"interacao_{q}"] = {"total": tot, "parcelas": parc, "interacao": inter}
            txt.append(f"{q}: total {tot:+.4f}, parcelas cs {parc[0]:+.4f} cg {parc[1]:+.4f} cw {parc[2]:+.4f}, interacao {inter:+.4f}")
        V("interacao_ln_skin_k", M["interacao_skin_k"]["interacao"], None, None, None, "none", malha=malha, conjunto="S2",
          criterio="registrado: ln(skin(S2)/skin(S0)) - soma_k ln(skin(so_k)/skin(S0)), k = cs, cg1, cw", nota="; ".join(txt))

    # 8b. atribuicao por constante para S3 e S3A (revisao r3): total, parcelas um de cada vez (cs, cg1, cw, ce) e interacao;
    # e o acrescimo S2 -> S3 (c_e fisico sobre os demais) contra a parcela um de cada vez de c_e
    for cj, oat, malha, pvi, pref in (("S3", ("so_cs", "so_cg1", "so_cw", "so_ce"), 800, 0.35, "B_{}"),
                                      ("S3", ("so_cs", "so_cg1", "so_cw", "so_ce"), 1000, 0.30, "A_{}_N1000"),
                                      ("S3", ("so_cs", "so_cg1", "so_cw", "so_ce"), 2000, 0.30, "A_{}_N2000"),
                                      ("S3A", ("so_cs", "so_cg1", "so_cw", "so_ceA"), 800, 0.35, "B_{}")):
        s0, sj = pega(ctx, pref.format("S0"), pvi), pega(ctx, pref.format(cj), pvi)
        oats = [pega(ctx, pref.format(k), pvi) for k in oat]
        if s0 is None or sj is None or any(o is None for o in oats):
            continue
        txt = []
        for q in ("skin_k", "skin_ap", "k_glob"):
            tot = math.log(sj[q] / s0[q])
            parc = [math.log(o[q] / s0[q]) for o in oats]
            inter = tot - sum(parc)
            M[f"atribuicao_{cj}_{malha}_{q}"] = {"total": tot, "constantes": list(oat), "parcelas": parc, "interacao": inter}
            txt.append(f"{q}: total {tot:+.4f}, cs {parc[0]:+.4f} cg {parc[1]:+.4f} cw {parc[2]:+.4f} ce {parc[3]:+.4f}, "
                       f"interacao {inter:+.4f}")
        V(f"atribuicao_ln_skin_k_{cj}_N{malha}", [M[f"atribuicao_{cj}_{malha}_skin_k"]["total"]] + M[f"atribuicao_{cj}_{malha}_skin_k"]["parcelas"] +
          [M[f"atribuicao_{cj}_{malha}_skin_k"]["interacao"]], None, None, None, "none", malha=malha, conjunto=rotulo(cj),
          criterio=f"registrado: [ln(skin({cj})/skin(S0)); parcelas um de cada vez cs, cg1, cw, ce; interacao], PVI {pvi}",
          nota="; ".join(txt))
    for malha, pvi, pref in ((800, 0.35, "B_{}"),):
        s0, s2, s3 = (pega(ctx, pref.format(c), pvi) for c in ("S0", "S2", "S3"))
        oe = pega(ctx, pref.format("so_ce"), pvi)
        if None in (s0, s2, s3, oe):
            continue
        txt = []
        for q in ("skin_k", "skin_ap", "k_glob"):
            inc = math.log(s3[q] / s2[q])
            iso = math.log(oe[q] / s0[q])
            M[f"incremento_ce_S2_S3_{q}"] = {"ln_S3_sobre_S2": inc, "ln_so_ce_sobre_S0": iso}
            txt.append(f"{q}: {inc:+.4f} contra {iso:+.4f}")
        V("incremento_c_e_S2_para_S3", [M["incremento_ce_S2_S3_skin_k"]["ln_S3_sobre_S2"], M["incremento_ce_S2_S3_skin_k"]["ln_so_ce_sobre_S0"]],
          None, None, None, "none", malha=malha, conjunto="S3/S2",
          criterio="registrado: ln(skin(S3)/skin(S2)) (c_e fisico sobre S2) contra ln(skin(so_ce)/skin(S0)) (c_e sobre S0), skin_k",
          nota="; ".join(txt))

    # 9. banda de skin e diferenca declarado x calibrado
    sk = {cj: pega(ctx, f"B_{cj}", 0.35) for cj in ("S0", "S1", "S1g", "S2", "S2g", "S2cwlo", "S2cwhi")}
    if all(v is not None for v in sk.values()):
        for q in ("skin_k", "k_glob", "skin_ap"):
            ref = sk["S2"][q]
            d_cg = abs(math.log(sk["S2g"][q] / ref))
            d_cw = max(abs(math.log(sk["S2cwlo"][q] / ref)), abs(math.log(sk["S2cwhi"][q] / ref)))
            meia = d_cg + d_cw
            vals = [sk[c][q] for c in ("S2", "S2g", "S2cwlo", "S2cwhi")]
            M[f"banda_{q}"] = {"S2": ref, "min": min(vals), "max": max(vals), "meia_ln": meia, "d_cg": d_cg, "d_cw": d_cw}
            V(f"banda_{q}_pvi0.35", [min(vals), max(vals)], ref, meia, None, "none", malha=800, conjunto="S2",
              criterio="registrado: {S2, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq}; tolerancia = meia largura em ln (soma c_g + c_w)",
              nota=f"|dln| c_g {d_cg:.4f}, c_w {d_cw:.4f}; S1/S1g (c_w declarado): {abs(math.log(sk['S1g'][q] / sk['S1'][q])):.4f}")
            dd = abs(math.log(sk["S0"][q] / ref))
            V(f"declarado_vs_calibrado_{q}", math.log(sk["S0"][q] / ref), 0.0, meia, None, "C" if dd > meia else "none",
              malha=800, conjunto="S0/S2",
              criterio="registrado: |ln(S0/S2)| > meia largura da banda => erro de calibracao (classe C) do S0",
              nota=f"S0 {sk['S0'][q]:.4f}, S1 {sk['S1'][q]:.4f}, S2 {ref:.4f}; |ln(S0/S2)| = {dd:.3f} contra banda {meia:.4f} "
                   f"({dd / meia if meia > 0 else float('inf'):.0f} vezes)")
        # parcela de sal do skin
        V("parcela_sal_skin_S0_sobre_S1_com_KC", sk["S0"]["skin_sal_kc"] / sk["S1"]["skin_sal_kc"], 2.0, None, None, "none",
          malha=800, conjunto="S0/S1",
          criterio="registrado: parcela de sal incluindo o efeito da halita na porosidade de Kozeny-Carman (variante da definicao)",
          nota=f"S0 {sk['S0']['skin_sal_kc']:.2f}, S1 {sk['S1']['skin_sal_kc']:.2f}, S2 {sk['S2']['skin_sal_kc']:.2f}")
        V("parcela_sal_skin_S0_sobre_S1", sk["S0"]["skin_sal"] / sk["S1"]["skin_sal"], 2.0, None, None, "none", malha=800,
          conjunto="S0/S1", criterio="registrado (esperado ~2): skin_sal = skin_k - skin_k sem beta_a Sa em R_dmg",
          nota=f"S0 {sk['S0']['skin_sal']:.2f}, S1 {sk['S1']['skin_sal']:.2f}, S2 {sk['S2']['skin_sal']:.2f}; skin_k offline "
               f"contra o do pacote (S0): {sk['S0']['skin_k_offline'] / sk['S0']['skin_k'] - 1:+.2e}")

    # 8c. fator de desagregacao 1/gamma_diss (hipotese de modelo, classe E) e estado da rocha em x ~ 5 (revisao r3)
    d3, d3a, d2 = (pega(ctx, f"B_{c}", 0.35) for c in ("S3", "S3A", "S2"))
    if d3 is not None and d3a is not None:
        g = 0.042
        V("fator_desagregacao_intD_S3_sobre_S3A", d3["int_D"] / d3a["int_D"], 1.0 / g, None, None, "E", malha=800, conjunto="S3/S3A",
          criterio="registrado (hipotese de modelo, DECISAO_AUTOR_gamma_diss.md item 3): int D(S3)/int D(S3A) contra 1/gamma_diss = 23.81; fora do alcance do PHREEQC",
          nota=f"int D {d3['int_D']:.5f}/{d3a['int_D']:.6f}; PVI 0.35, 800 celulas; desvio {d3['int_D'] / d3a['int_D'] * g - 1:+.4f}")
        est_ = []
        for cj in ("S2", "S3", "S3A"):
            j_, z_ = carrega(f"B_{cj}")
            i_ = amostra_idx(j_, 0.35)
            k_ = int(np.argmin(np.abs(z_["x"] - 5.0)))
            est_.append(f"{cj}: D {z_['D'][i_][k_]:.5f}, Sf {z_['Sf'][i_][k_]:.5f}, phi {z_['phi'][i_][k_]:.5f}, kappa {z_['kappa'][i_][k_]:.4f}")
            M[f"estado_x5_{cj}"] = {n: float(z_[n][i_][k_]) for n in ("D", "Sf", "phi", "kappa")}
        V("estado_rocha_x5_pvi0.35 [D, Sf, phi, kappa]", [M["estado_x5_S3"][n] for n in ("D", "Sf", "phi", "kappa")], None, None, None,
          "none", malha=800, conjunto="S3",
          criterio="registrado: perfis na celula mais proxima de x = 5 (dissolucao, finos retidos, porosidade, kappa); phi = phi0 + D - Sf (S3 perde porosidade liquida)",
          nota="; ".join(est_))

    # 9a. banda de fechamento centrada em S3 (revisao r3): c_g (S3g), c_w (S3cwlo, S3cwhi) e c_e (S3cemin, S3cemax), PVI 0.35.
    # Mesma definicao da banda de S2 (soma dos maiores |dln| de cada constante, sem cantos), com a parcela de c_e acrescentada.
    k3 = {cj: pega(ctx, f"B_{cj}", 0.35) for cj in FAM_S3}
    s0_, s2_ = pega(ctx, "B_S0", 0.35), pega(ctx, "B_S2", 0.35)
    if all(v is not None for v in k3.values()) and s0_ is not None and s2_ is not None:
        for q in ("skin_k", "k_glob", "skin_ap"):
            ref = k3["S3"][q]
            d_cg = abs(math.log(k3["S3g"][q] / ref))
            d_cw = max(abs(math.log(k3["S3cwlo"][q] / ref)), abs(math.log(k3["S3cwhi"][q] / ref)))
            d_ce = max(abs(math.log(k3["S3cemin"][q] / ref)), abs(math.log(k3["S3cemax"][q] / ref)))
            meia = d_cg + d_cw + d_ce
            vals = [k3[c][q] for c in FAM_S3]
            M[f"banda_S3_{q}"] = {"S3": ref, "min": min(vals), "max": max(vals), "meia_ln": meia, "d_cg": d_cg, "d_cw": d_cw,
                                  "d_ce": d_ce}
            V(f"banda_{q}_S3_pvi0.35", [min(vals), max(vals)], ref, meia, None, "none", malha=800, conjunto="S3",
              criterio="registrado: {S3, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq, c_e nos extremos de banda_c_e}; tolerancia = meia largura em ln (soma c_g + c_w + c_e)",
              nota=f"|dln| c_g {d_cg:.4f}, c_w {d_cw:.4f}, c_e {d_ce:.4f}; banda de S2 (c_g + c_w): {M[f'banda_{q}']['meia_ln']:.4f}"
                   if f"banda_{q}" in M else f"|dln| c_g {d_cg:.4f}, c_w {d_cw:.4f}, c_e {d_ce:.4f}")
            dd = abs(math.log(s0_[q] / ref))
            V(f"declarado_vs_calibrado_{q}_S3", math.log(s0_[q] / ref), 0.0, meia, None, "C" if dd > meia else "none",
              malha=800, conjunto="S0/S3",
              criterio="registrado: |ln(S0/S3)| > meia largura da banda de S3 => erro de calibracao (classe C) do S0",
              nota=f"S0 {s0_[q]:.4f}, S2 {s2_[q]:.4f}, S3 {ref:.4f}; |ln(S0/S3)| = {dd:.3f} contra banda {meia:.4f} "
                   f"({dd / meia if meia > 0 else float('inf'):.0f} vezes)")
            # S3 contra a banda de S2: o c_e fisico (gamma 0.042) sai da banda de c_g e c_w de S2?
            if f"banda_{q}" in M:
                d32 = abs(math.log(ref / s2_[q]))
                mb = M[f"banda_{q}"]["meia_ln"]
                V(f"S3_contra_banda_S2_{q}", math.log(ref / s2_[q]), 0.0, mb, None, "none", malha=800, conjunto="S3/S2",
                  criterio="registrado: |ln(S3/S2)| contra a meia largura da banda de S2 (c_g + c_w); mostra se o c_e fisico (gamma_diss 0.042) pesa mais que a incerteza de c_g e c_w",
                  nota=f"S2 {s2_[q]:.4f}, S3 {ref:.4f}; |ln(S3/S2)| = {d32:.4f} contra banda de S2 {mb:.4f} ({d32 / mb if mb > 0 else float('inf'):.1f} vezes)")

    # 9b. banda de skin com a zona seca formada (revisao r2): rodadas longas de S2, S2g, S2cwlo, S2cwhi (400 celulas)
    tl = {cj: f"L_{cj}_N400" for cj in ("S0", "S2", "S2g", "S2cwlo", "S2cwhi")}
    if all(existe(t) for t in tl.values()):
        bandas_l = []
        for pvi in (0.5, 1.0, 2.0, 5.0, 10.0):
            L = {}
            for cj, t in tl.items():
                j, _ = carrega(t)
                L[cj] = j["amostras"][amostra_idx(j, pvi)]
                L[cj]["x"] = float(xs_amostras(j)[amostra_idx(j, pvi)])
            for q in ("skin_k", "k_glob"):
                ref = L["S2"][q]
                d_cg = abs(math.log(L["S2g"][q] / ref))
                d_cw = max(abs(math.log(L["S2cwlo"][q] / ref)), abs(math.log(L["S2cwhi"][q] / ref)))
                meia = d_cg + d_cw
                vals = [L[c][q] for c in ("S2", "S2g", "S2cwlo", "S2cwhi")]
                dd = abs(math.log(L["S0"][q] / ref))
                bandas_l.append({"pvi": pvi, "q": q, "S2": ref, "min": min(vals), "max": max(vals), "d_cg": d_cg, "d_cw": d_cw,
                                 "meia_ln": meia, "S0": L["S0"][q], "dln_S0_S2": math.log(L["S0"][q] / ref),
                                 "razao_banda": dd / meia if meia > 0 else float("inf"),
                                 "x_dry_S2": L["S2"]["x"], "x_dry_S0": L["S0"]["x"]})
                V(f"banda_{q}_longa_pvi{pvi:g}", [min(vals), max(vals)], ref, meia, None, "none", malha=400, conjunto="S2",
                  criterio="registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas",
                  nota=f"x_dry S2 {L['S2']['x']:.3f}; |dln| c_g {d_cg:.4f}, c_w {d_cw:.4f}")
                V(f"declarado_vs_calibrado_{q}_longa_pvi{pvi:g}", math.log(L["S0"][q] / ref), 0.0, meia, None,
                  "C" if dd > meia else "none", malha=400, conjunto="S0/S2",
                  criterio="registrado: |ln(S0/S2)| > meia largura da banda => classe C do S0 (rodadas longas)",
                  nota=f"S0 {L['S0'][q]:.4f} (x_dry {L['S0']['x']:.2f}), S2 {ref:.4f} (x_dry {L['S2']['x']:.2f}); "
                       f"|ln(S0/S2)| = {dd:.3f} contra banda {meia:.4f} ({dd / meia if meia > 0 else float('inf'):.0f} vezes)")
        grava_csv("banda_skin_longas.csv", bandas_l)
        ctx["bandas_l"] = bandas_l

    # 10. skin a x_dry igual (revisao r1, item M1: familias separadas e decomposicao)
    sx = skin_x_dry_igual(ctx)
    grava_csv("skin_x_dry_igual.csv", sx)
    ctx["skin_x"] = sx
    fcw = ("L_S0_N400", "L_cw02_N400", "L_cw005_N400")
    fcal = ("L_S1_N400_pvi0.5", "L_S2_N400")
    for alvo in ALVOS_X:
        v = [_sx(sx, t, alvo) for t in fcw]
        if all(np.isfinite(v)):
            V(f"skin_k_x_dry_{alvo:g}_so_c_w", max(v) / min(v) - 1, None, None, None, "none", malha=400,
              conjunto="S0, cw02, cw005",
              criterio="registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005)",
              nota="skin_k " + "; ".join(f"{x:.2f}" for x in v))
        v = [_sx(sx, t, alvo) for t in fcal]
        if all(np.isfinite(v)):
            V(f"skin_k_x_dry_{alvo:g}_S2_sobre_S1", v[1] / v[0] - 1, None, None, None, "none", malha=400, conjunto="S1, S2",
              criterio="registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156)",
              nota=f"skin_k S1 {v[0]:.2f}, S2 {v[1]:.2f}; S1 amostrada a cada 0.02 PVI (passo de x_dry ~0.25): interpolacao linear")
    # decomposicao a x_dry igual: parcela de sal (beta_a Sa em R_dmg) e restante (finos + dissolucao + porosidade)
    for alvo in (1.0, 2.0):
        for nome, fam in (("so_c_w", fcw), ("S1_S2", fcal)):
            tot = [_sx(sx, t, alvo) for t in fam]
            sal = [_sx(sx, t, alvo, "skin_sal") for t in fam]
            sem = [_sx(sx, t, alvo, "skin_sem_sal") for t in fam]
            pv = [_sx(sx, t, alvo, "pvi") for t in fam]
            if all(np.isfinite(tot)):
                sp = lambda a: max(a) / min(a) - 1  # noqa: E731
                V(f"skin_x_dry_{alvo:g}_decomposicao_{nome}", [sp(tot), sp(sal), sp(sem)], None, None, None, "none", malha=400,
                  conjunto=", ".join(t.split("_")[1] for t in fam),
                  criterio="registrado: dispersao max/min - 1 de [skin_k, parcela de sal, restante] com a mesma zona seca",
                  nota="skin_k " + "; ".join(f"{x:.2f}" for x in tot) + " | sal " + "; ".join(f"{x:.2f}" for x in sal) +
                       " | restante " + "; ".join(f"{x:.2f}" for x in sem) + " | PVI " + "; ".join(f"{x:.3f}" for x in pv))
    a4, a8 = [_sx(sx, "L_cw02_N400", al) for al in (0.5, 1.0, 1.5, 2.0)], [_sx(sx, "L_cw02_N800", al) for al in (0.5, 1.0, 1.5, 2.0)]
    if all(np.isfinite(a4 + a8)):
        V("skin_x_dry_igual_malha_cw02_800_sobre_400", [b / a - 1 for a, b in zip(a4, a8)], None, None, None, "none",
          malha="400/800", conjunto="cw02", criterio="registrado: skin_k(800)/skin_k(400) - 1 a x_dry = 0.5; 1; 1.5; 2",
          nota="skin_k 400: " + "; ".join(f"{x:.2f}" for x in a4) + " | 800: " + "; ".join(f"{x:.2f}" for x in a8))

    # 11. refino das longas
    if existe("L_S2_N400") and existe("L_S2_N400_teto0.05"):
        a, _ = carrega("L_S2_N400")
        b, _ = carrega("L_S2_N400_teto0.05")
        la, lb = a["amostras"][-1], b["amostras"][-1]
        dxd = lb["x_dry30"] / la["x_dry30"] - 1
        dsk = lb["skin_k"] / la["skin_k"] - 1
        for nome, dv, va, vb in (("x_dry", dxd, la["x_dry30"], lb["x_dry30"]), ("skin_k", dsk, la["skin_k"], lb["skin_k"])):
            ok = abs(dv) <= 0.01
            V(f"refino_teto_dt_S2_{nome}_pvi10", dv, 0.0, 0.01, ok, "none" if ok else "D", malha=400, dt="0.1/0.05",
              conjunto="S2", criterio="|valor(teto 0.05)/valor(teto 0.1) - 1| <= 1 % em PVI 10",
              nota=f"teto 0.1: {va:.5f}; teto 0.05: {vb:.5f}; cortes {a['n_cuts']}/{b['n_cuts']}")
    if existe("L_cw02_N400") and existe("L_cw02_N800"):
        a, _ = carrega("L_cw02_N400")
        b, _ = carrega("L_cw02_N800")
        la, lb = a["amostras"][-1], b["amostras"][-1]
        V("refino_malha_cw02_400_800_pvi10", [lb["x_dry30"] / la["x_dry30"] - 1, lb["skin_k"] / la["skin_k"] - 1], 0.0, None,
          None, "none", malha="400/800", conjunto="cw02", criterio="registrado: [x_dry, skin_k] 800/400 - 1 em PVI 10",
          nota=f"x_dry {la['x_dry30']:.4f}/{lb['x_dry30']:.4f}; skin_k {la['skin_k']:.3f}/{lb['skin_k']:.3f}; "
               f"k_glob {la['k_glob']:.5f}/{lb['k_glob']:.5f}")

    # 12. serie de malha: ordem e Richardson do skin (PVI 0.30)
    serie = []
    for cj in ("S0", "S1", "S1g", "S3"):
        v = [pega(ctx, f"A_{cj}_N{N}", 0.30) for N in (500, 1000, 2000)]
        if any(x is None for x in v):
            continue
        for q in ("skin_k", "k_glob", "skin_sem_sal"):
            p, lim = ordem_richardson(*(x[q] for x in v))
            serie.append({"conjunto": cj, "q": q, "N500": v[0][q], "N1000": v[1][q], "N2000": v[2][q], "ordem": p, "limite": lim})
            V(f"ordem_malha_{q}_500_1000_2000", p, 0.45 if q == "skin_k" else None, None, None, "none", malha="500-2000",
              conjunto=cj, criterio="registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa)",
              nota=f"{v[0][q]:.4f}; {v[1][q]:.4f}; {v[2][q]:.4f}; limite de Richardson {lim:.4f}")
    for N in (500, 1000, 2000):
        s0 = pega(ctx, f"A_S0_N{N}", 0.30)
        for cj in ("S1", "S1g", "S3"):
            d = pega(ctx, f"A_{cj}_N{N}", 0.30)
            if s0 and d:
                serie.append({"conjunto": cj, "q": "razao_skin_k_sobre_S0", f"N{N}": d["skin_k"] / s0["skin_k"]})
    grava_csv("serie_malha.csv", serie)
    ctx["serie"] = serie

    # 13. balancos e cortes
    rod = [r for r in ctx["rodadas"]]
    smax = max(r["salt_err_max"] for r in rod)
    fmax = max(r["fines_err_max"] for r in rod)
    ruins_s = [r["tag"] for r in rod if r["salt_err_max"] > 1e-12]
    ruins_f = [r["tag"] for r in rod if r["fines_err_max"] > 1e-12]
    REFN = "L12b"         # nivel de referencia do diagnostico: snes_rtol 1e-12, snes_atol 1e-12
    # --- revisao r4: diagnostico do piso com o Newton apertado (patch P3; roda_solver_tight.py, analisa_solver_tight.py) ---
    ST = solver_tight_resumo()
    acima_s = [t for t in ruins_s]
    acima_f = [t for t in ruins_f]
    ok_s = ok_f = False
    if ST:
        R_ = ST["rodadas"]
        ok_s = bool(acima_s) and all(t in R_ and REFN in R_[t] and R_[t][REFN]["salt_err_max"] <= 1e-12 for t in acima_s)
        ok_f = bool(acima_f) and all(t in R_ and REFN in R_[t] and R_[t][REFN]["fines_err_max"] <= 1e-12 for t in acima_f)
        # a causa so e atribuida ao Newton se o erro cai com a tolerancia E a identidade do balanco discreto fecha
        ident = max(max(R_[t][n]["ident_salt_max_diff_rel"], R_[t][n]["ident_fines_max_diff_rel"] or 0.0)
                    for t in R_ for n in ("L9", "L11", "L12", "L13") if n in R_[t])
        ok_s = ok_s and ident <= 1e-14
        ok_f = ok_f and ident <= 1e-14
    cl_s = "none" if smax <= 1e-12 else ("D" if ok_s else "M")
    cl_f = "none" if fmax <= 1e-12 else ("D" if ok_f else "M")
    V("salt_err_max_todas", smax, 0.0, 1e-12, smax <= 1e-12, cl_s, grupo="solver",
      criterio="|salt_err| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model), Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11)",
      nota=(f"{len(ruins_s)} de {len(rod)} rodadas acima: " + ", ".join(ruins_s[:12]) +
            ("; causa: tolerancia do Newton, nao do esquema; com o patch P3 (rtol 1e-12, atol 1e-12) as rodadas acima passam (linha seguinte); classe S (solver, tolerancia da iteracao nao linear) pela decisao D3 do autor de 13/10/2026, a mesma do salt_err do V07 (comum/aplica_decisoes.py; V07 LEIAME secao 8, desvio 12)" if ok_s else "")))
    V("fines_err_max_todas", fmax, 0.0, 1e-12, fmax <= 1e-12, cl_f, grupo="solver",
      criterio="|fines_err| <= 1e-12 em todas as amostras de todas as rodadas, Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11)",
      nota=(f"{len(ruins_f)} de {len(rod)} rodadas acima: " + ", ".join(ruins_f[:12]) +
            ("; causa: tolerancia do Newton, nao do esquema; com o patch P3 a rodada acima passa (linha seguinte); classe S (solver, tolerancia da iteracao nao linear) pela decisao D3 do autor de 13/10/2026, a mesma do salt_err do V07 (comum/aplica_decisoes.py; V07 LEIAME secao 8, desvio 12)" if ok_f else "")))
    if ST:
        R_ = ST["rodadas"]
        reps = sorted(t for t in R_ if REFN in R_[t])
        s13 = max(R_[t][REFN]["salt_err_max"] for t in reps)
        f13 = max(R_[t][REFN]["fines_err_max"] for t in reps)
        pior_s = max(reps, key=lambda t: R_[t][REFN]["salt_err_max"])
        pior_f = max(reps, key=lambda t: R_[t][REFN]["fines_err_max"])
        def _g(t, n, k):
            return f"{R_[t][n][k]:.1e}" if n in R_[t] else "-"
        det = "; ".join(f"{t}: salt {R_[t]['armazenado']['salt_err_max']:.2e} -> {_g(t, 'L11', 'salt_err_max')} -> {_g(t, REFN, 'salt_err_max')}, "
                        f"fines {R_[t]['armazenado']['fines_err_max']:.2e} -> {_g(t, 'L11', 'fines_err_max')} -> {_g(t, REFN, 'fines_err_max')}" for t in reps)
        V("salt_err_max_Newton_apertado", s13, 0.0, 1e-12, s13 <= 1e-12, "none" if s13 <= 1e-12 else "M", grupo="solver",
          criterio="|salt_err| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3)",
          nota=(f"{len(reps)} rodadas repetidas (as {len(acima_s) + len(acima_f)} acima de 1e-12 em salt_err ou fines_err mais controles); pior: {pior_s}. "
                "Armazenado (padrao) -> rtol 1e-11 -> rtol 1e-12 (atol 1e-12): " + det +
                ". As demais rodadas ja passavam com o padrao e nao foram repetidas"))
        V("fines_err_max_Newton_apertado", f13, 0.0, 1e-12, f13 <= 1e-12, "none" if f13 <= 1e-12 else "M", grupo="solver",
          criterio="|fines_err| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3)", nota=f"pior: {pior_f}")
        idm = max(max(R_[t][n]["ident_salt_max_diff_rel"], R_[t][n]["ident_fines_max_diff_rel"] or 0.0)
                  for t in R_ for n in ("L9", "L11", "L12", "L13") if n in R_[t])
        V("identidade_balanco_discreto_por_passo", idm, 0.0, 1e-14, idm <= 1e-14, "none", grupo="solver",
          criterio="max por passo de |dt soma(F_linhas) - (variacao do inventario + dt saida [- dt fonte])| / |inventario inicial| <= 1e-14",
          nota="sal (Y, A, Sa) e finos (P, Sf, N): o erro de balanco de cada passo e o residuo remanescente do Newton, e nada mais; "
               f"{len(reps)} rodadas x niveis de tolerancia")
        rep0 = [t for t in R_ if "L9_contra_armazenado" in R_[t]]
        dd = max(max(v["max_rel"] for v in R_[t]["L9_contra_armazenado"]["saidas"].values()) for t in rep0) if rep0 else None
        dp = max(max(R_[t]["L9_contra_armazenado"]["perfis"].values()) for t in rep0) if rep0 else None
        if rep0:
            V("reproducao_padrao_Newton_armazenado", max(dd, dp), 0.0, 1e-12, max(dd, dp) <= 1e-12, "none", grupo="ferramenta",
              criterio="a repeticao com o padrao (L9, com a instrumentacao do harness) reproduz saidas e perfis armazenados <= 1e-12",
              nota=f"{len(rep0)} rodadas; saidas {dd:.1e}, perfis {dp:.1e} (identicos)")
        sk = [(t, max(R_[t][REFN + "_contra_L9"]["saidas"][q]["max_rel"] for q in ("skin_k", "k_glob", "skin_ap", "J", "RD", "RP", "FD", "IP_ratio")))
              for t in R_ if REFN + "_contra_L9" in R_[t]]
        pf = [(t, max(R_[t][REFN + "_contra_L9"]["perfis"].values())) for t in R_ if REFN + "_contra_L9" in R_[t]]
        xd = [(t, max(R_[t][REFN + "_contra_L9"]["x_dry_abs"].values())) for t in R_ if REFN + "_contra_L9" in R_[t]]
        skm = max(sk, key=lambda x: x[1]); pfm = max(pf, key=lambda x: x[1]); xdm = max(xd, key=lambda x: x[1])
        kg = max(max(R_[t][REFN + "_contra_L9"]["saidas"]["k_glob"]["max_rel"], 0.0) for t in R_ if REFN + "_contra_L9" in R_[t])
        sks = max(R_[t][REFN + "_contra_L9"]["saidas"]["skin_k"]["max_rel"] for t in R_ if REFN + "_contra_L9" in R_[t])
        V("saidas_com_Newton_apertado_desvio_relativo", skm[1], 0.0, 1e-8, skm[1] <= 1e-8, "none" if skm[1] <= 1e-8 else "M", grupo="solver",
          criterio="max sobre amostras e rodadas do desvio relativo (rtol 1e-12, atol 1e-12 contra o padrao) de skin_k, k_glob, skin_ap, J, RD, RP, FD, IP_ratio <= 1e-8 "
                   "(limite do executor: 10 vezes o snes_rtol do padrao; fixado depois de ver as tres primeiras rodadas)",
          nota=f"skin_k {sks:.1e}, k_glob {kg:.1e}; pior: {skm[0]}; x_dry (absoluto) {xdm[1]:.1e} ({xdm[0]}); perfis (norma infinita relativa) {pfm[1]:.1e} ({pfm[0]}); "
               "as saidas de V12 nao mudam alem da tolerancia do padrao")
        c9 = sum(R_[t]["L9"]["its"] for t in R_ if "L9" in R_[t] and REFN in R_[t])
        c13 = sum(R_[t][REFN]["its"] for t in R_ if "L9" in R_[t] and REFN in R_[t])
        c11 = sum(R_[t]["L11"]["its"] for t in R_ if "L9" in R_[t] and REFN in R_[t] and "L11" in R_[t])
        c9b = sum(R_[t]["L9"]["its"] for t in R_ if "L9" in R_[t] and REFN in R_[t] and "L11" in R_[t])
        V("custo_Newton_apertado_iteracoes", [c13 / c9, c11 / c9b], None, None, None, "none", grupo="ferramenta",
          criterio="registrado: iteracoes de Newton totais, rtol 1e-12, atol 1e-12 e rtol 1e-11/atol 1e-13, relativas ao padrao",
          nota=f"{c9} iteracoes com o padrao nas rodadas repetidas; {c13} com rtol 1e-12, atol 1e-12; sem falhas novas de Newton "
               f"({sum(R_[t][REFN]['fails'] for t in R_ if REFN in R_[t])} contra {sum(R_[t]['L9']['fails'] for t in R_ if 'L9' in R_[t] and REFN in R_[t])} com o padrao)")
    nc = sum(r["n_cuts"] for r in rod)
    V("n_cuts_total", nc, 0, None, None, "none", grupo="ferramenta", criterio="registrado (cortes permitidos e reportados)",
      nota=", ".join(f"{r['tag']} {r['n_cuts']}" for r in rod if r["n_cuts"] > 0) or "nenhuma rodada com corte")
    ctx["M"] = M
    return ctx


# ---------------------------------------------------------------------------
# Figuras
# ---------------------------------------------------------------------------
def figuras(ctx):
    pal = vc.estilo()
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    rot = {"S0": "S0 (declared)", "S1": "S1", "S1g": "S1g", "so_cs": "only c_s, omega_0", "so_cg1": "only c_g=0.0263",
           "so_cg2": "only c_g=0.0488", "so_cw": "only c_w=0.00156", "so_ce": "only c_e (dCa)", "S2": "S2",
           "S3": "S3 (S2 + physical c_e, gamma 0.042)", "S3A": "S3A (gamma = 1, sensitivity)"}
    cores = dict(zip(list(rot)[:8], pal))
    cores.update({"S2": "#999999", "S3": "#8B0000", "S3A": "#7B3294"})

    # fig1: skin_k e k_glob contra PVI (800)
    hv3 = list(csv.DictReader(open(vc.V3_DIR + "/v3_historico.csv")))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for cj in rot:
        if not existe(f"B_{cj}"):
            continue
        j, _ = carrega(f"B_{cj}")
        pv = [l["pvi"] for l in j["amostras"]]
        ls = "--" if cj.startswith("so_") else ("-." if cj == "S3A" else "-")
        ax[0].plot(pv, [l["skin_k"] for l in j["amostras"]], ls, color=cores[cj], label=rot[cj])
        ax[1].plot(pv, [l["k_glob"] for l in j["amostras"]], ls, color=cores[cj])
    ax[0].plot([float(r["pvi"]) for r in hv3], [float(r["skin_k"]) for r in hv3], "ko", ms=3, mfc="none", label="stored v3 history")
    ax[1].plot([float(r["pvi"]) for r in hv3], [float(r["k_glob"]) for r in hv3], "ko", ms=3, mfc="none")
    ax[0].set(xlabel="PVI", ylabel="skin_k", title="Hawkins skin, 800 cells")
    ax[1].set(xlabel="PVI", ylabel="k_glob / k0", title="harmonic-mean permeability, 800 cells")
    ax[0].legend(ncol=2)
    fig.savefig(os.path.join(FIG, "fig1_skin_kglob_por_conjunto.png")); plt.close(fig)

    # fig2: perfis de Sa em PVI 0.35 com Sa_prev
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for cj in ("S0", "S1", "S1g", "so_cs", "so_cg1", "so_ce", "S2", "S3"):
        if not existe(f"B_{cj}"):
            continue
        j, z = carrega(f"B_{cj}")
        i = amostra_idx(j, 0.35)
        ax[0].plot(z["x"], z["Sa"][i], color=cores[cj], label=rot[cj])
        d = pega(ctx, f"B_{cj}", 0.35)
        if d and "Sa_prev" in d:
            ax[0].axhline(d["Sa_prev"], color=cores[cj], lw=0.8, ls=":")
        ax[1].plot(z["x"], z["S_l"][i], color=cores[cj])
    ax[0].set(xlim=(0, 7), xlabel="x", ylabel="Sa (bulk volume fraction)", title="retained salt, PVI 0.35 (dotted: salt RH)")
    ax[1].set(xlim=(0, 7), xlabel="x", ylabel="S_l", title="liquid saturation, PVI 0.35")
    ax[0].legend(loc="lower left", bbox_to_anchor=(0.0, 0.05))
    fig.savefig(os.path.join(FIG, "fig2_perfis_Sa_pvi035.png")); plt.close(fig)

    # fig3: x_dry(t) nas longas e equivalencia de tempo
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for tag, lab, cor in (("L_S0_N400", "S0 (c_w 0.08)", pal[0]), ("L_cw02_N400", "c_w 0.02", pal[1]),
                          ("L_cw005_N400", "c_w 0.005", pal[2]), ("L_S2_N400", "S2 (c_w 0.00156)", pal[3]),
                          ("L_S1_N400_pvi0.5", "S1 (c_w 0.08)", pal[4])):
        if not existe(tag):
            continue
        j, z = carrega(tag)
        ax[0].plot(z["p_t"] / 30.0, xs_passos(z), color=cor, label=lab)
    ax[0].set(xscale="log", xlim=(0.01, 10), ylim=(0, 10), xlabel="PVI", ylabel="x_dry (S_l = 0.30)",
              title="dry-front position, 400 cells")
    ax[0].legend()
    R = ctx.get("razao")
    if R:
        r = R["L_S1_N400_pvi0.5"]
        _, z2 = carrega("L_S2_N400")
        _, z1 = carrega("L_S1_N400_pvi0.5")
        ax[1].plot(z2["p_t"], xs_passos(z2), color=pal[3], label="S2, x_dry(t)")
        ax[1].plot(z1["p_t"] / r["razao_prevista"], xs_passos(z1), "--", color=pal[4],
                   label=f"S1, x_dry(r t), r = {r['razao_prevista']:.5f}")
        ax[1].plot(z1["p_t"] / r["razao_literal"], xs_passos(z1), ":", color="k",
                   label=f"S1, literal r = {r['razao_literal']:.5f}")
        ax[1].set(xlim=(0, 300), ylim=(0, 3.5), xlabel="t (S2 time)", ylabel="x_dry", title="time-scale equivalence")
        ax[1].legend()
    fig.savefig(os.path.join(FIG, "fig3_frente_seca_longas.png")); plt.close(fig)

    # fig4: S2 longa: perfis
    L = ctx.get("longa_S2")
    if L:
        j, z = carrega("L_S2_N400")
        i = len(z["t"]) - 1
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        ax[0].step(z["x"], z["Sa"][i], where="mid", color=pal[3], label="S2, PVI 10")
        ax[0].axhline(L["Sa_prev"], color=pal[1], ls="--", label="salt RH (measured ahead state)")
        ax[0].axhline(L["teto_fechado"], color="k", ls=":", label="closed-cell ceiling phi0 s_wr omega0 (1 - c_g)")
        ax[0].axhline(L["teto_PQ_D1_CO2_swr"], color=pal[2], ls="-.", lw=0.8, label="PHREEQC D1 with CO2 (S_w = s_wr)")
        ax[0].set(xlim=(0, 4), ylim=(0, 0.016), xlabel="x", ylabel="Sa", title="S2 long run: salt deposit")
        ax[0].legend()
        ax[1].plot(z["x"], z["S_l"][i], color=pal[3], label="S_l")
        ax[1].axhline(S_WR, color="k", ls=":", label="s_wr")
        ax[1].set(xlim=(0, 10), ylim=(0, 1), xlabel="x", ylabel="S_l", title="S2 long run, PVI 10")
        ax[1].legend()
        fig.savefig(os.path.join(FIG, "fig4_S2_longa_patamar.png")); plt.close(fig)

    # fig5: elasticidades
    els = ctx.get("els", [])
    if els:
        fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
        fig.subplots_adjust(wspace=0.35)
        ks = list(OAT)
        for a, q in zip(ax, ("skin_k", "skin_ap", "k_glob")):
            for n, (malha, cor) in enumerate(((800, pal[0]), (1000, pal[1]), (2000, pal[2]))):
                vals = [next((e[f"E_{q}"] for e in els if e["k"] == k and e["malha"] == malha), np.nan) for k in ks]
                a.bar(np.arange(len(ks)) + (n - 1) * 0.27, vals, 0.27, color=cor,
                      label=f"{malha} cells, PVI {0.35 if malha == 800 else 0.30}")
            a.set_xticks(np.arange(len(ks)), [rot[k].replace("only ", "") for k in ks], rotation=25)
            a.axhline(0, color="k", lw=0.6)
            a.set(ylabel=f"E = dln {q} / dln constant", title=f"elasticity of {q}")
        ax[0].legend()
        fig.savefig(os.path.join(FIG, "fig5_elasticidades.png")); plt.close(fig)

    # fig6: skin contra x_dry nas longas. Esquerda: familia so-c_w (cheio) e familia calibrada S1/S2 (tracejado);
    # direita: skin contra PVI; abaixo: parcelas a x_dry igual (revisao r1)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for tag, lab, cor, ls in (("L_S0_N400", "S0 (c_w 0.08)", pal[0], "-"), ("L_cw02_N400", "c_w 0.02", pal[1], "-"),
                              ("L_cw005_N400", "c_w 0.005", pal[2], "-"), ("L_S1_N400_pvi0.5", "S1 (c_w 0.08)", pal[4], "--"),
                              ("L_S2_N400", "S2 (S1 + c_w 0.00156)", pal[3], "--")):
        if not existe(tag):
            continue
        j, _ = carrega(tag)
        xs = xs_amostras(j)
        ax[0].plot(xs, [l["skin_k"] for l in j["amostras"]], ls, color=cor, label=lab)
        ax[1].plot([l["pvi"] for l in j["amostras"]], [l["skin_k"] for l in j["amostras"]], ls, color=cor)
    ax[0].set(xlim=(0, 6), ylim=(0, 140), xlabel="x_dry", ylabel="skin_k", title="skin at equal dry-zone length\n(solid: S0 constants, dashed: calibrated)")
    ax[1].set(xscale="log", xlabel="PVI", ylabel="skin_k", title="skin vs injected volume, 400 cells")
    ax[0].legend(fontsize=8)
    fig.savefig(os.path.join(FIG, "fig6_skin_x_dry_c_w.png")); plt.close(fig)

    # fig9: parcelas do skin a x_dry = 2 (sal x restante), por rodada longa
    sx = ctx.get("skin_x", [])
    if sx:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        tags = ["L_S0_N400", "L_cw02_N400", "L_cw005_N400", "L_S1_N400_pvi0.5", "L_S2_N400"]
        labs = ["S0\n0.08", "0.02", "0.005", "S1\n0.08", "S2\n0.00156"]
        for a, alvo in zip(ax, (1.0, 2.0)):
            sal = np.array([_sx(sx, t, alvo, "skin_sal") for t in tags])
            sem = np.array([_sx(sx, t, alvo, "skin_sem_sal") for t in tags])
            a.bar(range(5), sal, color=pal[0], label="salt term (beta_a Sa)")
            a.bar(range(5), sem, bottom=sal, color=pal[1], label="rest (fines, dissolution, porosity)")
            a.set_xticks(range(5), labs)
            a.set(ylabel="skin_k", xlabel="c_w", title=f"skin_k at x_dry = {alvo:g}", ylim=(0, 1.3 * float((sal + sem).max())))
        ax[0].legend(fontsize=8, loc="upper left")
        fig.savefig(os.path.join(FIG, "fig9_skin_parcelas_x_dry_igual.png")); plt.close(fig)

    # fig7: serie de malha
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for cj, cor in (("S0", pal[0]), ("S1", pal[1]), ("S1g", pal[2]), ("S3", "#8B0000")):
        Ns, sks, kgs = [], [], []
        for N in (500, 1000, 2000):
            d = pega(ctx, f"A_{cj}_N{N}", 0.30)
            if d:
                Ns.append(N); sks.append(d["skin_k"]); kgs.append(d["k_glob"])
        ax[0].plot(Ns, sks, "o-", color=cor, label=cj)
        ax[1].plot(Ns, kgs, "o-", color=cor, label=cj)
    for a, y in zip(ax, ("skin_k", "k_glob / k0")):
        a.set(xscale="log", xlabel="cells", ylabel=y, title=f"{y} at PVI 0.30, dt_max = 20/N")
    ax[0].legend()
    fig.savefig(os.path.join(FIG, "fig7_serie_malha.png")); plt.close(fig)

    # fig8: banda de skin (S0, S1, S1g, familia de S2 e familia de S3; S3A como sensibilidade)
    nomes = ["S0", "S1", "S1g", "S2", "S2g", "S2cwlo", "S2cwhi", "S3", "S3g", "S3cwlo", "S3cwhi", "S3cemin", "S3cemax", "S3A"]
    labs = ["S0", "S1", "S1g", "S2", "S2, c_g 0.0488", "S2, c_w 0.94 c_w,eff", "S2, c_w 1.06 c_w,aq", "S3", "S3, c_g 0.0488",
            "S3, c_w 0.94 c_w,eff", "S3, c_w 1.06 c_w,aq", "S3, c_e min", "S3, c_e max", "S3A (gamma = 1)"]
    cor8 = [pal[0], pal[1], pal[2], "#999999", pal[5], pal[4], pal[4], "#8B0000", pal[5], pal[4], pal[4], pal[6], pal[6], "#7B3294"]
    sk = {cj: pega(ctx, f"B_{cj}", 0.35) for cj in nomes}
    if all(v is not None for v in sk.values()):
        fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
        for a_, q in zip(ax, ("skin_k", "k_glob")):
            a_.bar(range(len(nomes)), [sk[n][q] for n in nomes], color=cor8)
            a_.set_xticks(range(len(nomes)), labs, rotation=40, ha="right")
            a_.set(ylabel=q, title=f"{q} at PVI 0.35, 800 cells")
        fig.savefig(os.path.join(FIG, "fig8_banda_skin.png")); plt.close(fig)

    # fig10: atribuicao de ln(skin_k) por constante (S2, S3 em 800 e 2000 celulas; S3A em 800)
    M_ = ctx.get("M", {})
    casos = [("S2", 800, "interacao_skin_k", "S2\n800, PVI 0.35"), ("S3", 800, "atribuicao_S3_800_skin_k", "S3\n800, PVI 0.35"),
             ("S3", 1000, "atribuicao_S3_1000_skin_k", "S3\n1000, PVI 0.30"),
             ("S3", 2000, "atribuicao_S3_2000_skin_k", "S3\n2000, PVI 0.30"), ("S3A", 800, "atribuicao_S3A_800_skin_k", "S3A\n800, PVI 0.35")]
    linhas_ = []
    for cj, malha, chave, lab in casos:
        m_ = M_.get(chave)
        if not m_:
            continue
        par = list(m_["parcelas"]) + ([0.0] if len(m_["parcelas"]) == 3 else [])
        linhas_.append((lab, par, m_["interacao"], m_["total"]))
    if linhas_:
        fig, ax = plt.subplots(figsize=(8.5, 4.4))
        nomes_c = ["c_s, omega_0", "c_g 0.0263", "c_w physical", "c_e (dCa)", "interaction"]
        cs_ = [pal[0], pal[4], pal[2], "#8B0000", "#999999"]
        for i, (lab, par, inter, tot) in enumerate(linhas_):
            pos = neg = 0.0
            for v, nm, c in zip(par + [inter], nomes_c, cs_):
                base = pos if v >= 0 else neg
                ax.bar(i, v, bottom=base, color=c, label=nm if i == 0 else None, width=0.55)
                if v >= 0:
                    pos += v
                else:
                    neg += v
            ax.plot([i - 0.33, i + 0.33], [tot, tot], "k-", lw=2.2, label="total" if i == 0 else None)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xticks(range(len(linhas_)), [l[0] for l in linhas_])
        ax.set(ylabel="ln(skin_k(set) / skin_k(S0))", title="attribution of the skin change by constant (one-at-a-time parcels)")
        ax.legend(ncol=2)
        fig.savefig(os.path.join(FIG, "fig10_atribuicao_skin_S2_S3.png")); plt.close(fig)

    # fig11: perfis de D, Sf e kappa em PVI 0.35 para S2, S3 e S3A (efeito de gamma_diss)
    if all(existe(f"B_{c}") for c in ("S2", "S3", "S3A")):
        fig, ax = plt.subplots(1, 3, figsize=(14, 4))
        fig.subplots_adjust(wspace=0.32)
        for cj, cor, ls in (("S2", "#999999", "-"), ("S3", "#8B0000", "-"), ("S3A", "#7B3294", "-.")):
            j, z = carrega(f"B_{cj}")
            i = amostra_idx(j, 0.35)
            ax[0].plot(z["x"], z["D"][i], ls, color=cor, label=rot[cj])
            ax[1].plot(z["x"], z["Sf"][i], ls, color=cor)
            ax[2].plot(z["x"], z["kappa"][i], ls, color=cor)
        for a_, (yl, ti) in zip(ax, (("D (dissolved rock, bulk fraction)", "dissolution, PVI 0.35"),
                                      ("Sf (retained fines)", "retained fines, PVI 0.35"), ("kappa", "permeability ratio, PVI 0.35"))):
            a_.set(xlim=(0, 25), xlabel="x", ylabel=yl, title=ti)
        ax[0].legend()
        fig.savefig(os.path.join(FIG, "fig11_perfis_D_Sf_kappa_S2_S3.png")); plt.close(fig)


# ---------------------------------------------------------------------------
# Tabelas para o LEIAME
# ---------------------------------------------------------------------------
def _f(v, nd=4):
    if v is None:
        return "-"
    if isinstance(v, bool):
        return "sim" if v else "**não**"
    if isinstance(v, (list, tuple)):
        return "[" + "; ".join(_f(x, nd) for x in v) + "]"
    if isinstance(v, (int, np.integer)):
        return str(v)
    if isinstance(v, float):
        if not math.isfinite(v):
            return "-"
        if v == 0:
            return "0"
        a = abs(v)
        return f"{v:.3e}" if (a < 1e-3 or a >= 1e5) else f"{v:.{nd}g}"
    return str(v)


def tabela_veredito(com_nota=False):
    linhas = json.load(open(os.path.join(RES, "veredito.json")))
    cab = "| Métrica | Conjunto | Malha | Valor | Referência | Critério | Passou | Classe |" + (" Nota |" if com_nota else "")
    sep = "|---|---|---|---|---|---|---|---|" + ("---|" if com_nota else "")
    out = [cab, sep]
    for l in linhas:
        pas = {True: "sim", False: "**não**", None: "registrado"}[l.get("passou")]
        crit = (l.get("criterio") or _f(l.get("tolerancia"))).replace("|", "\\|")
        cl = l.get("classe") + (f" [{l['grupo']}]" if l.get("grupo") else "")
        lin = (f"| `{l['metrica']}` | {l.get('conjunto') or '-'} | {_f(l.get('malha'))} | {_f(l.get('valor'))} | "
               f"{_f(l.get('referencia'))} | {crit} | {pas} | {cl} |")
        if com_nota:
            lin += " " + (l.get("nota") or "").replace("|", "\\|") + " |"
        out.append(lin)
    return "\n".join(out) + "\n"


def tabelas_leiame(ctx):
    T = []
    rot = list(ROT_B)
    T.append("### Tabela A: rodadas de 800 células (protocolo v3), PVI 0,35\n")
    T.append("| Conjunto | skin_k | skin_ap | k_glob | κ_mín | x_dry | ∫Sa | ∫Sf | ∫D | patamar | Sa_prev (RH) | parcela de sal do skin | PVI x_dry = 1 | chegada de CO2 (PVI) |")
    T.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for cj in rot:
        d = pega(ctx, f"B_{cj}", 0.35)
        if d is None:
            continue
        T.append(f"| {rotulo(cj)} | {_f(d['skin_k'])} | {_f(d['skin_ap'])} | {_f(d['k_glob'])} | {_f(d['kappa_min'])} | "
                 f"{_f(d['x_dry30'])} | {_f(d['int_Sa'])} | {_f(d['int_Sf'])} | {_f(d['int_D'])} | {_f(d['plateau'])} | "
                 f"{_f(d.get('Sa_prev'))} | {_f(d['skin_sal'])} | {_f(ctx['pvi_x1'].get('B_' + cj))} | {_f(d['pvi_BT_1e-06'])} |")
    T.append("\n### Tabela B: elasticidades E = Δln(q)/Δln(constante)\n")
    T.append("| Constante (rodada) | Δln constante | malha | PVI | E skin_k | E skin_ap | E k_glob |")
    T.append("|---|---|---|---|---|---|---|")
    for e in ctx.get("els", []):
        T.append(f"| {e['constante']} ({e['k']}) | {_f(e['dln_const'])} | {e['malha']} | {e['pvi']} | {_f(e['E_skin_k'])} | "
                 f"{_f(e['E_skin_ap'])} | {_f(e['E_k_glob'])} |")
    T.append("\n### Tabela C: série de malha, PVI 0,30 (dt_max = 20/N)\n")
    T.append("| Conjunto | grandeza | 500 | 1000 | 2000 | ordem | limite de Richardson |")
    T.append("|---|---|---|---|---|---|---|")
    for s in ctx.get("serie", []):
        if s["q"] in ("skin_k", "k_glob", "skin_sem_sal"):
            T.append(f"| {s['conjunto']} | {s['q']} | {_f(s['N500'])} | {_f(s['N1000'])} | {_f(s['N2000'])} | {_f(s['ordem'])} | {_f(s['limite'])} |")
    T.append("\n### Tabela D: rodadas longas (400 células salvo indicação), PVI 10\n")
    T.append("| Rodada | c_w | x_dry | skin_k | skin_ap | k_glob | PVI x_dry = 1 | chegada de CO2 | passos | cortes | water_err |")
    T.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for t in ("L_S0_N400", "L_cw02_N400", "L_cw02_N800", "L_cw005_N400", "L_S2_N400", "L_S2_N400_teto0.05", "L_S1_N400_pvi0.5"):
        if not existe(t):
            continue
        j, _ = carrega(t)
        l = j["amostras"][-1]
        xs = xs_amostras(j)
        T.append(f"| {t} | {_f(j['params']['c_w'])} | {_f(float(xs[-1]))} | {_f(l['skin_k'])} | {_f(l['skin_ap'])} | {_f(l['k_glob'])} | "
                 f"{_f(ctx['pvi_x1'].get(t))} | {_f(chegada_co2(t)['pvi_BT_1e-06'])} | {j['n_steps']} | {j['n_cuts']} | {_f(l['water_err'])} |")
    # Tabela E: fator de sal, patamar (criterio) e inventario (tres referencias, registradas)
    M = ctx["M"]
    T.append("\n### Tabela E: fator de sal S0/Sk, patamar (critério) e inventário (referências registradas)\n")
    T.append("| Conjunto | malha (PVI) | fator_plato | fator_RH | desvio do patamar | fator_int | desvio literal (contra fator_RH) | desvio com x_dry medido (não preditivo) | desvio preditivo (razão de v_C) |")
    T.append("|---|---|---|---|---|---|---|---|---|")
    for malha, pvi in ((800, 0.35), (2000, 0.30)):
        for cj in ("S1", "S1g", "so_cs", "so_cg1", "so_cg2", "so_ce"):
            m = M.get(f"fator_{cj}_{malha}")
            if not m:
                continue
            T.append(f"| {cj} | {malha} ({pvi}) | {_f(m['plato'])} | {_f(m['rh'])} | {m['plato'] / m['rh'] - 1:+.2%} | {_f(m['int'])} | "
                     f"{m['int'] / m['int_literal'] - 1:+.2%} | {m['int'] / m['int_prev'] - 1:+.2%} | {m['int'] / m['int_vC'] - 1:+.2%} |")
    # Tabela F: skin a x_dry igual
    sx = ctx.get("skin_x", [])
    T.append("\n### Tabela F: skin_k a x_dry igual (400 células; interpolação entre amostras)\n")
    T.append("| x_dry | S0 (c_w 0,08) | c_w 0,02 | c_w 0,005 | dispersão só c_w | S1 (c_w 0,08) | S2 (c_w 0,00156) | S2/S1 − 1 |")
    T.append("|---|---|---|---|---|---|---|---|")
    for alvo in ALVOS_X:
        v = [_sx(sx, t, alvo) for t in FAMILIA_CW]
        w = [_sx(sx, t, alvo) for t in FAMILIA_CAL]
        d1 = f"{max(v) / min(v) - 1:.1%}" if all(np.isfinite(v)) else "-"
        d2 = f"{w[1] / w[0] - 1:+.1%}" if all(np.isfinite(w)) else "-"
        T.append(f"| {alvo:g} | " + " | ".join(_f(x, 4) for x in v) + f" | {d1} | " + " | ".join(_f(x, 4) for x in w) + f" | {d2} |")
    T.append("\nParcelas do skin_k a x_dry igual (`skin_sal` = termo β_a·Sa de R_dmg; restante = finos, dissolução e porosidade):\n")
    T.append("| x_dry | rodada | PVI | skin_k | parcela de sal | restante | ∫Sa | ∫Sf | ∫D |")
    T.append("|---|---|---|---|---|---|---|---|---|")
    for alvo in (1.0, 2.0):
        for t in FAMILIA_CW + FAMILIA_CAL:
            T.append(f"| {alvo:g} | {t.split('_')[1]} | {_f(_sx(sx, t, alvo, 'pvi'), 3)} | {_f(_sx(sx, t, alvo))} | "
                     f"{_f(_sx(sx, t, alvo, 'skin_sal'))} | {_f(_sx(sx, t, alvo, 'skin_sem_sal'))} | {_f(_sx(sx, t, alvo, 'int_Sa'))} | "
                     f"{_f(_sx(sx, t, alvo, 'int_Sf'))} | {_f(_sx(sx, t, alvo, 'int_D'))} |")
    # Tabela G: Richardson das elasticidades
    T.append("\n### Tabela G: elasticidades do skin_k, 1000 e 2000 células e extrapolação de Richardson (ordem assumida)\n")
    T.append("| Rodada | E(1000) | E(2000) | E_ext p = 0,37 | E_ext p = 0,45 | E_ext p = 0,56 | E(2000)/E_ext − 1 (p = 0,45) |")
    T.append("|---|---|---|---|---|---|---|")
    for k in OAT:
        r = M.get(f"richardson_E_skin_k_{k}")
        if r:
            T.append(f"| {k} | {_f(r['E1000'])} | {_f(r['E2000'])} | {_f(r['ext_p'][0.37])} | {_f(r['ext_p'][0.45])} | "
                     f"{_f(r['ext_p'][0.56])} | {r['E2000'] / r['ext_p'][0.45] - 1:+.1%} |")
    # Tabela I: atribuicao por constante (r3)
    T.append("\n### Tabela I: atribuição da mudança de ln(q) por constante (parcelas um de cada vez a partir de S0) e interação\n")
    T.append("| Conjunto | malha (PVI) | grandeza | total | c_s, ω0 | c_g 0,0263 | c_w físico | c_e (ΔCa) | interação |")
    T.append("|---|---|---|---|---|---|---|---|---|")
    for cj, malha, pvi, ch in (("S2", 800, 0.35, "interacao_{q}"), ("S3", 800, 0.35, "atribuicao_S3_800_{q}"),
                               ("S3", 1000, 0.30, "atribuicao_S3_1000_{q}"), ("S3", 2000, 0.30, "atribuicao_S3_2000_{q}"), ("S3A", 800, 0.35, "atribuicao_S3A_800_{q}")):
        for q in ("skin_k", "skin_ap", "k_glob"):
            m = M.get(ch.format(q=q))
            if not m:
                continue
            par = list(m["parcelas"]) + (["-"] if len(m["parcelas"]) == 3 else [])
            T.append(f"| {rotulo(cj)} | {malha} ({pvi}) | {q} | {_f(m['total'])} | " + " | ".join(_f(x) if x != "-" else "-" for x in par) +
                     f" | {_f(m['interacao'])} |")
    inc = [M.get(f"incremento_ce_S2_S3_{q}") for q in ("skin_k", "skin_ap", "k_glob")]
    if all(inc):
        T.append("\nAcréscimo do c_e físico sobre S2 (800 células, PVI 0,35) contra a parcela de c_e sozinho sobre S0: "
                 + "; ".join(f"{q} {i['ln_S3_sobre_S2']:+.4f} contra {i['ln_so_ce_sobre_S0']:+.4f}"
                             for q, i in zip(("skin_k", "skin_ap", "k_glob"), inc)) + " (ln(S3/S2) e ln(so_ce/S0)).")
    # Tabela J: banda de fechamento em PVI 0,35 (S2 e S3)
    T.append("\n### Tabela J: banda de fechamento em PVI 0,35 (800 células), centrada em S2 e em S3\n")
    T.append("| Centro | grandeza | valor central | mín | máx | meia largura em ln | parcela c_g | parcela c_w | parcela c_e | \\|ln(S0/centro)\\| | razão contra a banda |")
    T.append("|---|---|---|---|---|---|---|---|---|---|---|")
    s0_ = pega(ctx, "B_S0", 0.35)
    for cj, ch in (("S2", "banda_{q}"), ("S3", "banda_S3_{q}")):
        for q in ("skin_k", "k_glob", "skin_ap"):
            m = M.get(ch.format(q=q))
            if not m or s0_ is None:
                continue
            c0 = m[cj]
            dd = abs(math.log(s0_[q] / c0))
            T.append(f"| {cj} | {q} | {_f(c0)} | {_f(m['min'])} | {_f(m['max'])} | {_f(m['meia_ln'])} | {_f(m['d_cg'])} | {_f(m['d_cw'])} | "
                     f"{_f(m.get('d_ce'))} | {_f(dd)} | {_f(dd / m['meia_ln'], 3)} |")
    bl = ctx.get("bandas_l")
    if bl:
        T.append("\n### Tabela H: banda de fechamento do skin com a zona seca formada (rodadas longas, 400 células)\n")
        T.append("| PVI | grandeza | x_dry (S2) | S2 | mín | máx | meia largura em ln | \\|ln(S0/S2)\\| | razão contra a banda |")
        T.append("|---|---|---|---|---|---|---|---|---|")
        for b in bl:
            T.append(f"| {b['pvi']:g} | {b['q']} | {_f(b['x_dry_S2'], 3)} | {_f(b['S2'])} | {_f(b['min'])} | {_f(b['max'])} | "
                     f"{_f(b['meia_ln'])} | {_f(abs(b['dln_S0_S2']))} | {_f(b['razao_banda'], 3)} |")
    ST = solver_tight_resumo()
    if ST:
        R_ = ST["rodadas"]
        T.append("\n### Tabela K: rodadas repetidas com o Newton apertado (patch P3; salt_err e fines_err máximos sobre as amostras; rtol/atol; «-» = nível não rodado, «falhou» = Newton esgotado com dt < dt_min)\n")
        T.append("| Rodada | salt_err: padrão armazenado (1e-9/1e-11) | 1e-11/1e-13 | 1e-12/1e-13 | 1e-12/1e-12 | 1e-13/1e-13 | fines_err: padrão armazenado | 1e-11/1e-13 | 1e-12/1e-13 | 1e-12/1e-12 | 1e-13/1e-13 | iterações por solve: padrão → 1e-12/1e-12 | cortes (padrão / 1e-12/1e-12) | desvio relativo máx. de skin_k e de k_glob (1e-12/1e-12 contra o padrão) | x_dry (abs.) | perfis (norma ∞ relativa) |")
        T.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for tag in sorted(R_):
            e = R_[tag]
            if "L12b" not in e or "L9" not in e:
                continue
            FL = solver_tight_falhas().get(tag, {})
            g = lambda n, k: _f(e[n][k], 3) if n in e else ("falhou" if n in FL else "-")          # noqa: E731
            c = e.get("L12b_contra_L9")
            if not c:
                continue
            T.append(f"| `{tag}` | {_f(e['armazenado']['salt_err_max'], 3)} | {g('L11', 'salt_err_max')} | {g('L12', 'salt_err_max')} | {g('L12b', 'salt_err_max')} | {g('L13', 'salt_err_max')} | "
                     f"{_f(e['armazenado']['fines_err_max'], 3)} | {g('L11', 'fines_err_max')} | {g('L12', 'fines_err_max')} | {g('L12b', 'fines_err_max')} | {g('L13', 'fines_err_max')} | "
                     f"{e['L9']['its_por_solve']:.2f} → {e['L12b']['its_por_solve']:.2f} | {e['L9']['n_cuts']} / {e['L12b']['n_cuts']} | "
                     f"{_f(c['saidas']['skin_k']['max_rel'], 2)}; {_f(c['saidas']['k_glob']['max_rel'], 2)} | {_f(max(c['x_dry_abs'].values()), 2)} | {_f(max(c['perfis'].values()), 2)} |")
    open(os.path.join(RES, "tabelas_leiame.md"), "w").write("\n".join(T) + "\n")
    return "\n".join(T) + "\n"


# ---------------------------------------------------------------------------
def main():
    ctx = coleta()
    ctx = veredictos(ctx)
    figuras(ctx)
    resumo = {"M": ctx.get("M"), "longa_S2": ctx.get("longa_S2"), "razao": ctx.get("razao"), "pvi_x1": ctx.get("pvi_x1"),
              "rep_v3": ctx["rep_v3"], "rep_malha": ctx["rep_malha"], "rep_V10": ctx["rep_V10"],
              "constantes_externas": {k: v for k, v in ctx["ext"].items() if k not in ("teto_PQ", "bandas")},
              "fontes_externas": CONSTANTES_EXTERNAS}
    vc.grava(TESTE, "metricas", resumo, csv=False, patches=["nenhum (so leitura)"])
    open(os.path.join(RES, "veredito.md"), "w").write(tabela_veredito(com_nota=True))
    tab = tabelas_leiame(ctx)
    tpl = os.path.join(AQUI, "LEIAME.tpl")
    if os.path.exists(tpl):
        txt = open(tpl).read().replace("{{VEREDITO}}", tabela_veredito(com_nota=False)).replace("{{TABELAS}}", tab)
        open(os.path.join(AQUI, "LEIAME.md"), "w").write(txt)
    print("ok:", len(json.load(open(os.path.join(RES, "veredito.json")))), "linhas de veredito")


if __name__ == "__main__":
    main()
