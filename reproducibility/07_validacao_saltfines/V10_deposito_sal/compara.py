# -*- coding: utf-8 -*-
"""V10 - metricas, criterios, veredito e figuras do deposito de sal na zona seca.

Uso (depois de gera_pqi.py, roda_phreeqc.py e roda_tudo.sh / roda_saltfines.py):
    export OMP_NUM_THREADS=1
    python3 compara.py

Nenhuma simulacao saltfines aqui; nenhum patch P1/P2; Params alterados: nenhum (so leitura de
resultados/saltfines/*.npz|json e resultados/phreeqc_v10_teto_50C.json).

Definicoes (fixadas antes de ver os resultados; ver LEIAME.md, secao Mapeamento)
-------------------------------------------------------------------------------
 frente seca       x_dry = cruzamento linear de S_l = 0.30 (convencao de m4_extrai_v3.cross); i_dry = primeira
                   celula com S_l >= 0.30.
 v_dry             inclinacao do ajuste linear de x_dry(t) nas amostras com 3 <= t <= t_final (t = 30 PVI).
 estado a frente   primario: primeira celula com S_l > 0.6 a partir de i_dry; alternativo (regra de M4):
                   celula i_dry + 4. Y, A, Sa, phi, psi_l = (1 - f)/S_l lidos da celula.
 RH do sal         Sa_prev = T_a - F_a/v_dry, T_a = phi_a (Y_a + A_a) + Sa_a, F_a = u psi_l,a (Y_a + A_a), u = 1.
 patamar           mediana de Sa nas celulas com 1 <= x <= x_dry - 1 (definicao de M4, a mesma da serie de malha
                   armazenada); a media na mesma janela e a media "spec" (celulas de indice >= 2 ate o inicio da
                   zona de atraso) sao gravadas como sensibilidade.
 zona de atraso    largura = x_fim - x_95, x_fim = face direita da ultima celula com S_l <= 1e-9 e x_95 = posicao
                   (interpolacao linear) onde Sa, vindo da entrada, cai abaixo de 0.95 do patamar.
 diluicao          omega_a = Y_a/S_l,a no estado a frente; erro = omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w) (forma fechada
                   do saltfines, r1); a referencia da matriz 1 - c_g e reportada em erro_diluicao_matriz.
 teto fechado      phi0 s_wr omega_0 (1 - c_g).
 RH no instante   (r3) deposito final em x_dry(t_n) contra T_a(t_n) - F_a(t_n)/v(t_n), v local por diferenca central, amostras com t_n >= 3 e
 de passagem      x_dry(t_n) <= x_dry(final) - 1; ver rh_historia(). A comparacao do patamar com o estado do instante final mistura a lei
                  com a deriva temporal do estado a frente (LEIAME 6.1).
 r4               controles g1 e g2 tambem em 2000 e 4000 celulas (roda_r4.sh); linhas rh_hist_deriva_Ta_aditividade_N* e tabela_deriva_aditividade.csv
                  (interacao = (completa - f) - (g1 - f) - (g2 - f) na deriva de T_a, dk = 4); figura 13. Nenhuma tolerancia criada.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import glob
import itertools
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
TESTE = "V10"
EXIST = RAIZ + "/00_mapas/existentes"

PHI0, S_WR, U, C_W = 0.30, 0.558, 1.0, 0.08
V_HAL = 26.9943648960739        # cm3/mol (pacote; V01 mapa_unidades)
M0 = 2.5568
CONJ = ("S0", "S1", "S1g")
COR = {"S0": "#0072B2", "S1": "#D55E00", "S1g": "#009E73"}


# ---------------------------------------------------------------------------
# Leitura
# ---------------------------------------------------------------------------
def conj_const(conj):
    c = vc.conjuntos(conj)["overrides"]
    from saltfines import Params
    p = Params.legado().replace(**c)
    return {"c_s": p.c_s, "omega_0": p.omega_0, "c_g": p.c_g, "c_w": p.c_w}


def carrega(tag):
    j = json.load(open(os.path.join(SF, tag + ".json")))
    z = np.load(os.path.join(SF, tag + ".npz"))
    return j, {k: z[k] for k in z.files}


def existe(tag):
    return os.path.exists(os.path.join(SF, tag + ".npz"))


def cross(x, y, thr, rising=True):
    for i in range(len(y) - 1):
        if (rising and y[i] < thr <= y[i + 1]) or ((not rising) and y[i] >= thr > y[i + 1]):
            return float(x[i] + (thr - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))
    return float("nan")


# ---------------------------------------------------------------------------
# Nucleo da analise: um perfil + a serie x_dry(t)
# ---------------------------------------------------------------------------
def v_dry_fit(t, xd, t_ref, t_min=3.0):
    t, xd = np.asarray(t), np.asarray(xd)
    sel = (t >= t_min - 1e-9) & (t <= t_ref + 1e-9) & np.isfinite(xd)
    if sel.sum() < 3:
        return float("nan")
    return float(np.polyfit(t[sel], xd[sel], 1)[0])


def estado_a_frente(P, regra="primeiro"):
    """P: dict de perfis 1D (x, S_l, Y, A, Sa, phi, psi_l). Devolve o estado a frente."""
    S_l = P["S_l"]
    i_dry = int(np.argmax(S_l >= 0.30))
    if regra == "primeiro":
        k = i_dry + int(np.argmax(S_l[i_dry:] > 0.6))
    else:
        k = i_dry + 4
    return {"i_dry": i_dry, "k": k, "dk": k - i_dry, "x": float(P["x"][k]), "S_l": float(S_l[k]),
            "Y": float(P["Y"][k]), "A": float(P["A"][k]), "Sa": float(P["Sa"][k]), "phi": float(P["phi"][k]),
            "psi_l": float(P["psi_l"][k]), "f": float(P["f"][k]), "omega": float(P["Y"][k] / max(S_l[k], 1e-3))}


def omega_h3(cw, cg, phi_a, S_l_a, phi0=PHI0):
    """r2: omega/omega_0 na regiao bifasica com phi variavel (hipotese H3, velocidade total uniforme).
    Na regiao bifasica (q = 1, A = P = 0) C = b - a S_l, F_C = b - a (1 - f), a = 1 - c_w - c_g, b = 1 - c_w.
    As equacoes de C e de Y, d_t(phi C) + d_x F_C = 0 e d_t(phi omega S_l) + d_x[(1 - f) omega] = 0, dao
        phi S_l d_t omega + (1 - f) d_x omega = -(b/a) omega d_t phi          (exata, derivada no LEIAME 6.2).
    Ao longo da trajetoria da salmoura, d ln(omega) = -(b/(a S_l)) (d_t phi dt)/phi. Aproximacao (nao exata):
    d_t phi dt integrado ao longo da trajetoria = phi_a - phi0 e S_l = S_l,a do estado a frente, o que da
        omega/omega_0 ~ [(1 - c_w - c_g)/(1 - c_w)] (phi_a/phi0)^(-b/(a S_l,a)).
    Com phi constante reduz-se a forma fechada de r1."""
    a, b = 1.0 - cw - cg, 1.0 - cw
    return (a / b) * (phi_a / phi0) ** (-b / (a * S_l_a))


def rh_por_dk(P, x_dry, v, plat, dks=range(0, 13)):
    """r2: law_ratio, T_a, F_a/(v T_a), fracao do termo de fluxo recuperada (T_a - patamar)/(F_a/v) e patamar/T_a
    em funcao da celula escolhida a frente (dk = k - i_dry)."""
    S_l = P["S_l"]
    i_dry = int(np.argmax(S_l >= 0.30))
    out = []
    for dk in dks:
        k = i_dry + dk
        est = {"phi": float(P["phi"][k]), "Y": float(P["Y"][k]), "A": float(P["A"][k]), "Sa": float(P["Sa"][k]),
               "psi_l": float(P["psi_l"][k]), "S_l": float(S_l[k])}
        r = rh_sal(est, v)
        out.append({"dk": dk, "S_l_a": est["S_l"], "phi_a": est["phi"], "T_a": r["T_a"], "fluxo_sobre_Ta": r["frac_fluxo"],
                    "law_ratio": plat / r["Sa_prev"], "plateau_sobre_Ta": plat / r["T_a"],
                    "fluxo_recuperado": ((r["T_a"] - plat) / (r["F_a"] / v)) if r["F_a"] > 0 else float("nan")})
    return out


def rh_sal(est, v):
    T = est["phi"] * (est["Y"] + est["A"]) + est["Sa"]
    F = U * est["psi_l"] * (est["Y"] + est["A"])
    return {"T_a": T, "F_a": F, "Sa_prev": T - F / v, "frac_fluxo": F / v / T}


def patamar(P, x_dry, dx):
    x, Sa, S_l = P["x"], P["Sa"], P["S_l"]
    jan = (x >= 1.0) & (x <= x_dry - 1.0)
    if jan.sum() < 3:
        return {"med": float("nan"), "media": float("nan"), "n": int(jan.sum())}
    med = float(np.median(Sa[jan]))
    return {"med": med, "media": float(Sa[jan].mean()), "n": int(jan.sum())}


def zona_atraso(P, plat, dx):
    x, Sa, S_l = P["x"], P["Sa"], P["S_l"]
    sec = np.where(S_l <= 1e-9)[0]
    if sec.size == 0 or not np.isfinite(plat):
        return {"largura": float("nan"), "x_fim": float("nan"), "x_95": float("nan")}
    # ultima celula seca contigua a partir da entrada
    nao = np.where(S_l > 1e-9)[0]
    i_fim = int(nao.min()) - 1 if nao.size else len(x) - 1
    x_fim = float(x[i_fim] + dx / 2)
    lim = 0.95 * plat
    x_95 = float("nan")
    for i in range(i_fim, 0, -1):          # de tras para a frente: primeiro ponto com Sa >= 0.95 plat
        if Sa[i - 1] >= lim > Sa[i]:
            x_95 = float(x[i - 1] + (Sa[i - 1] - lim) / (Sa[i - 1] - Sa[i]) * (x[i] - x[i - 1]))
            break
    if not np.isfinite(x_95):
        if Sa[i_fim] >= lim:
            x_95 = x_fim
    return {"largura": x_fim - x_95, "x_fim": x_fim, "x_95": x_95}


def analisa_perfil(P, x_dry, v, dx, conj, regra="primeiro"):
    cc = conj_const(conj)
    est = estado_a_frente(P, regra)
    rh = rh_sal(est, v)
    pl = patamar(P, x_dry, dx)
    za = zona_atraso(P, pl["med"], dx)
    cg, om0, cw = cc["c_g"], cc["omega_0"], cc["c_w"]
    w_ref = (1.0 - cw - cg) / (1.0 - cw)          # forma fechada do saltfines atraves do choque de gas (RH de C e Y; M1 secs 1 e 1.1), phi constante
    w_h3 = omega_h3(cw, cg, est["phi"], est["S_l"])     # r2: forma aproximada com phi variavel (H3), ver omega_h3
    d = {"conjunto": conj, "regra": regra, "x_dry": x_dry, "v_dry": v,
         "law_ratio_media": pl["media"] / rh["Sa_prev"],
         "plateau_sobre_Ta": pl["med"] / rh["T_a"], "fluxo_recuperado": ((rh["T_a"] - pl["med"]) / (rh["F_a"] / v)) if rh["F_a"] > 0 else float("nan"),
         "omega_ref_H3": w_h3, "erro_H3": est["omega"] / om0 - w_h3,
         "plateau": pl["med"], "plateau_media": pl["media"], "n_janela": pl["n"],
         "Sa_prev": rh["Sa_prev"], "T_a": rh["T_a"], "F_a": rh["F_a"], "frac_fluxo": rh["frac_fluxo"],
         "law_ratio": pl["med"] / rh["Sa_prev"],
         "Sa_prev_simplificada": PHI0 * est["Y"] * (1.0 - U * (1.0 - est["f"]) / (PHI0 * est["S_l"] * v)),
         "law_ratio_simplificada": pl["med"] / (PHI0 * est["Y"] * (1.0 - U * (1.0 - est["f"]) / (PHI0 * est["S_l"] * v))),
         "law_ratio_phi0": pl["med"] / (est["Y"] * (PHI0 - U * est["psi_l"] / v)),
         "ahead_dk": est["dk"], "ahead_Sl": est["S_l"], "ahead_Y": est["Y"], "ahead_phi": est["phi"],
         "ahead_psi_l": est["psi_l"], "ahead_f": est["f"], "omega_a": est["omega"],
         "omega_a_sobre_omega0": est["omega"] / om0,
         "omega_ref_modelo": w_ref,
         "erro_diluicao": est["omega"] / om0 - w_ref,
         "erro_diluicao_matriz": est["omega"] / om0 - (1.0 - cg),      # referencia da matriz (r1: nao e a forma fechada do modelo)
         "erro_diluicao_fisico": est["omega"] / om0 - 0.9736978,
         "teto_fechado": PHI0 * S_WR * om0 * (1.0 - cg),
         "fracao_teto": pl["med"] / (PHI0 * S_WR * om0 * (1.0 - cg)),
         "lag_largura": za["largura"], "lag_x_95": za["x_95"], "lag_x_fim": za["x_fim"],
         "Sa0": float(P["Sa"][0]), "Sa0_sobre_phi0_omega0": float(P["Sa"][0]) / (PHI0 * om0),
         "Sa0_sobre_plateau": float(P["Sa"][0]) / pl["med"] if pl["med"] else float("nan"),
         "Sa_max": float(P["Sa"].max())}
    return d


def analisa_serie(tag, conj, idx=None, t_ref=None):
    """Analisa o perfil da amostra `idx` (padrao: ultima) de uma rodada."""
    j, z = carrega(tag)
    n = len(z["t"])
    idx = n - 1 if idx is None else idx
    t = z["t"]
    xd = np.array([l["x_dry"] for l in j["amostras"]])
    dx = float(z["x"][1] - z["x"][0])
    P = {k: z[k][idx] for k in ("S_l", "S_g", "Y", "A", "Sa", "phi", "C", "psi_l", "psi_salt", "f", "omega")}
    P["x"] = z["x"]
    v = v_dry_fit(t, xd, t[idx])
    out = {}
    for regra in ("primeiro", "M4"):
        out[regra] = analisa_perfil(P, float(xd[idx]), v, dx, conj, regra)
        out[regra].update({"tag": tag, "pvi": float(z["pvi"][idx]), "t": float(t[idx]), "dx": dx,
                           "N": len(z["x"]), "n_cuts": j["n_cuts"], "n_steps": j["n_steps"],
                           "salt_err": j["amostras"][idx]["salt_err"],
                           "salt_err_max": max(abs(l["salt_err"]) for l in j["amostras"]),
                           "tempo_s": j["tempo_s"]})
    return out, P, z


# ---------------------------------------------------------------------------
# VTU armazenado (resultados_v3): Y = omega max(S_l, s_min), psi_l recalculado por Brooks-Corey
# ---------------------------------------------------------------------------
def analisa_vtu(i_ref):
    m4 = vc._m4()
    n = vc.le_v3(0)["n_snapshots"]
    xs, ts = [], []
    for i in range(1, n):
        d = vc.le_v3(i)
        xs.append(m4.cross(d["x"], d["campos"]["S_l"], 0.30, True))
        ts.append(d["t"])
    d = vc.le_v3(i_ref)
    f = d["campos"]
    fr = m4.fluxo_frac(f["S_g"], f["S_l"])
    P = {"x": d["x"], "S_l": f["S_l"], "Y": f["omega"] * np.maximum(f["S_l"], 1e-3), "A": f["A"], "Sa": f["Sa"],
         "phi": f["phi"], "psi_l": (1 - fr) / np.maximum(f["S_l"], 1e-3), "f": fr}
    v = v_dry_fit(np.array(ts), np.array(xs), d["t"])
    x_dry = m4.cross(d["x"], f["S_l"], 0.30, True)
    return {r: analisa_perfil(P, x_dry, v, d["dx"], "S0", r) for r in ("primeiro", "M4")}, d, P


# ---------------------------------------------------------------------------
# Utilitarios numericos
# ---------------------------------------------------------------------------
def ordem_richardson(p1, p2, p3, r=2.0):
    """p1, p2, p3 em malhas grossa, media, fina (razao r). Devolve (ordem, limite)."""
    d1, d2 = p1 - p2, p2 - p3
    if d1 == 0 or d2 == 0 or d1 * d2 <= 0:
        return float("nan"), float("nan")
    p = math.log(d1 / d2) / math.log(r)
    lim = p3 - d2 / (r ** p - 1.0)       # r1: sinal corrigido (p3 + (p3 - p2)/(r^p - 1)); a versao anterior somava d2
    return p, lim


def rel(a, b):
    return a / b - 1.0


# ---------------------------------------------------------------------------
# Diagnosticos adicionais (nao entram nos criterios, salvo indicacao)
# ---------------------------------------------------------------------------
def omega_bifasico(P):
    """Mediana de omega = Y/S_l no patamar bifasico (mascara de M4: S_l > 0.30, 0.05 < S_g < 0.9)."""
    m = (P["S_l"] > 0.30) & (P["S_g"] > 0.05) & (P["S_g"] < 0.9)
    return float(np.median(P["Y"][m] / P["S_l"][m])) if m.any() else float("nan")


def celula0_passos(tag, conj):
    """Balanco de sal da celula 0 a partir do historico passo a passo (serie d)."""
    z = np.load(os.path.join(SF, tag + "_passos.npz"))
    j = json.load(open(os.path.join(SF, tag + ".json")))
    cc = conj_const(conj)
    N = j["N"]
    dx = 100.0 / N
    t, dt = z["t"], z["dt"]
    Y, A, Sa, S_l, phi = z["Y"][:, 0], z["A"][:, 0], z["Sa"][:, 0], z["S_l"][:, 0], z["phi"][:, 0]
    psi_l, psi_s = z["psi_l"][:, 0], z["psi_salt"][:, 0]
    I = phi * (Y + A) + Sa
    I0 = PHI0 * cc["omega_0"]
    exp_Y = U * dt * psi_l * Y / dx
    exp_A = U * dt * psi_s * A / dx
    cum = np.cumsum(exp_Y + exp_A)
    bal = I - I0 + cum
    imm = np.where(psi_l < 1e-9)[0]
    k_imm = int(imm[0]) if imm.size else -1
    seco = np.where(S_l <= 1e-9)[0]
    k_dry = int(seco[0]) if seco.size else -1
    omega = np.where(S_l > 1e-3, Y / np.maximum(S_l, 1e-3), np.nan)
    out = {"tag": tag, "N": N, "conjunto": conj, "dx": dx, "n_passos": len(t),
           "I0": I0, "I_final": float(I[-1]), "Sa0_final": float(Sa[-1]),
           "Sa0_max": float(Sa.max()), "Sa0_sobre_phi0_omega0": float(Sa.max() / I0),
           "export_total": float(cum[-1]), "export_dissolvido": float(exp_Y.sum()), "export_suspenso": float(exp_A.sum()),
           "balanco_max": float(np.abs(bal).max()), "balanco_rel_max": float(np.abs(bal).max() / I0),
           "k_imovel": k_imm, "t_imovel": float(t[k_imm]) if k_imm >= 0 else float("nan"),
           "S_l_imovel": float(S_l[k_imm]) if k_imm >= 0 else float("nan"),
           "omega_imovel": float(omega[k_imm]) if k_imm >= 0 else float("nan"),
           "I_imovel": float(I[k_imm]) if k_imm >= 0 else float("nan"),
           "Sa_imovel": float(Sa[k_imm]) if k_imm >= 0 else float("nan"),
           "A_imovel": float(A[k_imm]) if k_imm >= 0 else float("nan"),
           "t_seca": float(t[k_dry]) if k_dry >= 0 else float("nan"),
           "omega_imovel_sobre_omega0": float(omega[k_imm] / cc["omega_0"]) if k_imm >= 0 else float("nan"),
           "teto_fechado": PHI0 * S_WR * cc["omega_0"] * (1 - cc["c_g"]),
           "I_imovel_sobre_teto": float(I[k_imm] / (PHI0 * S_WR * cc["omega_0"] * (1 - cc["c_g"]))) if k_imm >= 0 else float("nan")}
    return out, {"t": t, "Y": Y, "A": A, "Sa": Sa, "S_l": S_l, "phi": phi, "I": I, "cum": cum, "omega": omega,
                 "psi_l": psi_l}


# ---------------------------------------------------------------------------
# Lado PHREEQC: teto de celula fechada, diluicao e halita final
# ---------------------------------------------------------------------------
def analisa_phreeqc():
    d = json.load(open(os.path.join(RES, "phreeqc_v10_teto_50C.json")))
    linhas = d["dados"]
    man = d["meta"]["manifesto"]
    por_bloco = {}
    for r in linhas:
        por_bloco.setdefault(r["bloco"], []).append(r)
    v_b0 = por_bloco["i_ref_semCO2"][0]["vol_L"] / por_bloco["i_ref_semCO2"][0]["mw_kg"]
    rco = [r for r in por_bloco["i_ref_comCO2"] if r["state"] == "react"][0]
    v_bco2 = rco["vol_L"] / 1.0      # SOLN_VOL do sistema que partiu de 1 kgw (convencao de V01/pacote)
    out = {"v_b0_L_kgw": v_b0, "v_bCO2_L_kgw": v_bco2, "diluicao_v_b0_sobre_v_bCO2": v_b0 / v_bco2,
           "aw_semCO2": por_bloco["i_ref_semCO2"][0]["aw"], "aw_comCO2": rco["aw"],
           "m_CO2_mol_kgw": rco["c4"], "casos": []}
    V_hal_L = V_HAL / 1000.0
    for rot in ("semCO2", "comCO2"):
        vb = v_b0 if rot == "semCO2" else v_bco2
        for sw in (0.558, 0.60, 0.66, 0.70, 1.0):
            bl = f"ii_teto_{rot}_sw{sw:g}"
            rs = [r for r in por_bloco[bl] if r["state"] == "react"]
            ult = max(rs, key=lambda r: r["step"])
            kgw0 = man["sim"][str(int(ult["sim"]))]["kgw"]
            n_hal = ult["hal_mol"]
            diss = ult["na"] * ult["mw_kg"]
            n0 = M0 * kgw0
            ss_ph = n_hal * V_hal_L / 1.0              # volume de halita por L de rocha (1 L de rocha)
            ss_form = PHI0 * sw * M0 * V_hal_L / vb
            out["casos"].append({"co2": rot, "S_w_ef": sw, "kgw_celula": kgw0, "agua_restante_kg": ult["mw_kg"],
                                 "fracao_agua_restante": ult["mw_kg"] / kgw0, "halita_mol": n_hal,
                                 "NaCl_dissolvido_mol": diss, "n0_mol": n0, "halita_sobre_n0_menos_1": n_hal / n0 - 1.0,
                                 "conservacao_Na": (n_hal + diss) / n0 - 1.0,
                                 "S_s_max_PHREEQC": ss_ph, "S_s_max_formula": ss_form,
                                 "S_s_max_seco_exato": PHI0 * sw * M0 * V_hal_L / vb,
                                 "razao_PHREEQC_formula": ss_ph / ss_form, "v_b_L_kgw": vb})
    conv = []
    for rot in ("semCO2", "comCO2"):
        for r in por_bloco[f"iii_conv_{rot}"]:
            if r["state"] == "react":
                conv.append({"co2": rot, "step": r["step"], "fracao_agua_restante": r["mw_kg"], "halita_mol": r["hal_mol"],
                             "halita_sobre_n0_menos_1": r["hal_mol"] / M0 - 1.0, "molalidade_Na": r["na"]})
    out["convergencia"] = conv
    return out


# ---------------------------------------------------------------------------
# Leis de ahead-state por deslocamento (diagnostico: sensibilidade de law_ratio a celula escolhida)
# ---------------------------------------------------------------------------
def law_ratio_vs_celula(P, x_dry, v, plat, kmax=10):
    S_l = P["S_l"]
    i_dry = int(np.argmax(S_l >= 0.30))
    out = []
    for dk in range(0, kmax + 1):
        k = i_dry + dk
        est = {"phi": float(P["phi"][k]), "Y": float(P["Y"][k]), "A": float(P["A"][k]), "Sa": float(P["Sa"][k]),
               "psi_l": float(P["psi_l"][k]), "S_l": float(S_l[k])}
        r = rh_sal(est, v)
        out.append({"dk": dk, "S_l": est["S_l"], "phi": est["phi"], "Y": est["Y"], "omega": est["Y"] / max(est["S_l"], 1e-3),
                    "Sa_prev": r["Sa_prev"], "law_ratio": plat / r["Sa_prev"],
                    "Sa_prev_phi0": (PHI0 * (est["Y"] + est["A"]) - U * est["psi_l"] * (est["Y"] + est["A"]) / v),
                    })
    return out


def law_ratio_vs_tempo(tag, conj):
    """Diagnostico r1: law_ratio em cada amostra de uma rodada. Patamar = mediana de Sa em (x_dry - 1, x_dry - 0.5) (fora da zona de atraso e da entrada);
    v_dry local = ajuste linear de x_dry(t) em 5 amostras vizinhas; estado a frente = primeira celula S_l > 0.6."""
    j, z = carrega(tag)
    t, x = z["t"], z["x"]
    xd = np.array([l["x_dry"] for l in j["amostras"]])
    out = []
    for k in range(2, len(t)):
        lo, hi = max(0, k - 2), min(len(t), k + 3)
        v = float(np.polyfit(t[lo:hi], xd[lo:hi], 1)[0])
        P = {q: z[q][k] for q in ("S_l", "Y", "A", "Sa", "phi", "psi_l", "f")}
        P["x"] = x
        est = estado_a_frente(P, "primeiro")
        m = (x > xd[k] - 1.0) & (x < xd[k] - 0.5)
        if m.sum() < 3:
            continue
        pl = float(np.median(z["Sa"][k][m]))
        # r2 (auditoria 5.2): a janela (x_dry - 1, x_dry - 0.5) so e plateau se estiver em x >= 1; abaixo disso inclui a celula 0 e o perfil de entrada
        out.append({"tag": tag, "conjunto": conj, "pvi": float(z["pvi"][k]), "x_dry": float(xd[k]), "janela_valida": bool(xd[k] - 1.0 >= 1.0),
                    "v_local": v, "ahead_dk": est["dk"],
                    "S_l_a": est["S_l"], "plateau_local": pl, "Sa_prev": rh_sal(est, v)["Sa_prev"], "law_ratio": pl / rh_sal(est, v)["Sa_prev"]})
    return out


def rh_historia(tag, conj, dks=(2, 4, 8), meia=0.25):
    """r3 (auditoria r3, sec. 5.2): teste da RH do sal NO INSTANTE DE PASSAGEM da frente.
    O patamar em x foi depositado quando a frente passou por x; a RH e local no tempo e deve ser comparada com o estado a frente
    daquele instante, nao com o do instante final. Para cada amostra k com t_k >= 3 e 1 <= x_dry(t_k) <= x_dry(final) - 1
    (a janela do patamar):
      deposito  = media do Sa FINAL em [x_dry(t_k) - 0.25, x_dry(t_k) + 0.25]  (o Sa so se completa depois da zona de atraso);
      previsao  = T_a(t_k) - F_a(t_k)/v_k, estado em dk celulas a frente de i_dry(t_k), v_k = diferenca central de x_dry(t_k).
    Devolve, por dk: LR(t) = media de deposito/previsao, fracao recuperada media (T_a - deposito)/(F_a/v), F_a/(v T_a) medio,
    deposito/T_a medio, e as deltas de deriva (ver chaves). Tambem o law_ratio do estado final (mesma definicao do restante do teste)
    e a variante pontual em x (mediana de Sa_final(x)/previsao interpolada no tempo de passagem de x)."""
    j, z = carrega(tag)
    t, x = z["t"], z["x"]
    n = len(t)
    xd = np.array([l["x_dry"] for l in j["amostras"]])
    T = z["phi"] * (z["Y"] + z["A"]) + z["Sa"]
    F = U * z["psi_l"] * (z["Y"] + z["A"])
    idry = [int(np.argmax(z["S_l"][k] >= 0.30)) for k in range(n)]
    v_fim = v_dry_fit(t, xd, t[-1])
    jan = (x >= 1.0) & (x <= xd[-1] - 1.0)
    plat = float(np.median(z["Sa"][-1][jan]))
    ks = [k for k in range(1, n - 1) if t[k] >= 3.0 - 1e-9 and 1.0 <= xd[k] <= xd[-1] - 1.0]
    vloc = {k: (xd[k + 1] - xd[k - 1]) / (t[k + 1] - t[k - 1]) for k in ks}
    dep = {k: float(z["Sa"][-1][(x >= xd[k] - meia) & (x <= xd[k] + meia)].mean()) for k in ks}
    out, amostras = {}, []
    for dk in dks:
        pred = np.array([T[k][idry[k] + dk] - F[k][idry[k] + dk] / vloc[k] for k in ks])
        Tk = np.array([T[k][idry[k] + dk] for k in ks])
        Fv = np.array([F[k][idry[k] + dk] / vloc[k] for k in ks])
        d_ = np.array([dep[k] for k in ks])
        lr = d_ / pred
        fr = (Tk - d_) / Fv
        i_f = idry[-1] + dk
        Sp_f = T[-1][i_f] - F[-1][i_f] / v_fim
        xs = xd[ks]
        cel = jan & (x >= xs[0]) & (x <= xs[-1])
        lr_x = float(np.median(z["Sa"][-1][cel] / np.interp(x[cel], xs, pred)))
        lr_f = plat / Sp_f
        lr_h = float(lr.mean())
        out[dk] = {"dk": dk, "n_amostras": len(ks), "LR_t": lr_h, "LR_t_min": float(lr.min()), "LR_t_max": float(lr.max()),
                   "LR_x_mediana": lr_x, "fracao_recuperada_t": float(fr.mean()),
                   "fluxo_sobre_Ta_t": float((Fv / Tk).mean()), "deposito_sobre_Ta_t": float((d_ / Tk).mean()),
                   "LR_estado_final": lr_f, "excesso_final_sobre_hist": lr_f / lr_h - 1.0,
                   "deriva_Sa_prev": float(pred.mean() / Sp_f - 1.0),
                   "deriva_Ta_sozinha": float(Tk.mean() / T[-1][i_f] - 1.0),
                   "Ta_final_sobre_primeira": float(T[-1][i_f] / Tk[0] - 1.0),
                   "Ta_final_sobre_media": float(T[-1][i_f] / Tk.mean() - 1.0),
                   "fluxo_sobre_Ta_final": float(F[-1][i_f] / v_fim / T[-1][i_f])}
        if dk == 4:
            for k, a_, b_, c_ in zip(ks, lr, fr, pred):
                amostras.append({"tag": tag, "conjunto": conj, "k": k, "t": float(t[k]), "x_dry": float(xd[k]), "v_local": float(vloc[k]),
                                 "deposito": dep[k], "T_a": float(T[k][idry[k] + 4]), "F_a": float(F[k][idry[k] + 4]), "previsao": float(c_),
                                 "LR_t": float(a_), "fracao_recuperada_t": float(b_),
                                 "S_l_a": float(z["S_l"][k][idry[k] + 4]), "phi_a": float(z["phi"][k][idry[k] + 4]),
                                 "omega_a": float(z["Y"][k][idry[k] + 4] / z["S_l"][k][idry[k] + 4])})
    # decomposicao da deriva de T_a (dk = 4) entre a primeira amostra da janela e o instante final
    i0, i1 = idry[ks[0]] + 4, idry[-1] + 4
    q = lambda f_: float(z[f_][-1][i1] / z[f_][ks[0]][i0] - 1.0)       # noqa: E731
    out["deriva_dk4"] = {"phi_a": q("phi"), "S_l_a": q("S_l"), "Y_a": q("Y"), "omega_a": float((z["Y"][-1][i1] / z["S_l"][-1][i1]) / (z["Y"][ks[0]][i0] / z["S_l"][ks[0]][i0]) - 1.0),
                         "psi_l_a": q("psi_l"), "T_a": float(T[-1][i1] / T[ks[0]][i0] - 1.0), "t_primeira": float(t[ks[0]])}
    return out, amostras


def grava_csv(nome, linhas):
    if not linhas:
        return
    cols = []
    for l in linhas:
        for k in l:
            if k not in cols:
                cols.append(k)
    with open(os.path.join(RES, nome + ".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for l in linhas:
            w.writerow({k: (repr(float(v)) if isinstance(v, (float, np.floating)) else v) for k, v in l.items()})


def achata(d, pref=""):
    return {f"{pref}{k}": v for k, v in d.items()}


# ---------------------------------------------------------------------------
# Escala de comprimento prevista pela cinetica para a zona de atraso (derivacao em LEIAME.md)
#   celula seca: Y decai como exp(-t/tau) (S_l = 0, Psi = phi Y), A cresce de Y/tau e e retido com tau_strand
#   Sa/plateau(t) = 1 - [tau e^{-t/tau} - tau_s e^{-t/tau_s}]/(tau - tau_s);  t95 = tempo em que vale 0.95
# ---------------------------------------------------------------------------
def s95(razao_tau_strand=0.25):
    from scipy.optimize import brentq
    r = razao_tau_strand

    def g(s):
        return 1.0 - (math.exp(-s) - r * math.exp(-s / r)) / (1.0 - r) - 0.95
    return brentq(g, 0.5, 20.0)


def cenario_tag(conj, tau, div):
    return f"c_{conj}_tau{tau:g}_div{div}"


# ===========================================================================
# main
# ===========================================================================
TOL_LEI = (0.98, 1.02)
TOL_DIL = 0.005
TOL_FATOR = 0.03
TOL_PLAT = 1e-3
TOL_SALT = 1e-12
TOL_TRUNC = 1e-9
FAT_AUDITORIA = 1.996


def coleta():
    os.makedirs(FIG, exist_ok=True)
    vc.limpa_veredito(TESTE)
    V = lambda *a, **k: vc.veredito(TESTE, *a, **k)      # noqa: E731
    R = {}                                                 # metricas agregadas -> resultados/metricas.json
    cst = {c: conj_const(c) for c in CONJ}

    # ---------------------------------------------------------------- 1. PHREEQC
    ph = analisa_phreeqc()
    grava_csv("phreeqc_teto", ph["casos"])
    grava_csv("phreeqc_convergencia_halita", ph["convergencia"])
    R["phreeqc"] = {k: v for k, v in ph.items() if k not in ("casos", "convergencia")}
    max_h = max(abs(c_["halita_sobre_n0_menos_1"]) for c_ in ph["casos"])
    max_cons = max(abs(c_["conservacao_Na"]) for c_ in ph["casos"])
    V("halita_final_sobre_n0", max_h, 0.0, 5e-5, max_h <= 5e-5, "none", criterio="|n_hal/n0 - 1| <= 5e-5",
      nota="10 celulas (5 S_w,ef x sem/com CO2), agua restante = 1e-5 da inicial; o residuo e o NaCl que fica dissolvido "
           f"(2.5 vezes a fracao de agua); a convergencia com a agua restante esta em phreeqc_convergencia_halita.csv (ate 1e-6: "
           f"{ph['convergencia'][-1]['halita_sobre_n0_menos_1']:.1e})")
    V("conservacao_Na_PHREEQC", max_cons, 0.0, 1e-9, max_cons <= 1e-9, "none", criterio="<= 1e-9", grupo="ferramenta",
      nota="(halita + NaCl dissolvido)/n0 - 1 nas 10 celulas do teto")
    dil = ph["diluicao_v_b0_sobre_v_bCO2"]
    V("diluicao_PHREEQC", dil, 1 - cst["S1"]["c_g"], 5e-4, abs(dil - (1 - cst["S1"]["c_g"])) <= 5e-4, "none",
      criterio="|v_b0/v_bCO2 - (1 - c_g,S1)| <= 5e-4",
      nota=f"v_b0 = {ph['v_b0_L_kgw']:.6f} e v_bCO2 = {ph['v_bCO2_L_kgw']:.6f} L/kgw (pitzer.dat, 50 C, 150 atm); "
           f"c_g aparente S1 = {cst['S1']['c_g']:.6f}")
    teto = {c: PHI0 * S_WR * cst[c]["omega_0"] * (1 - cst[c]["c_g"]) for c in CONJ}
    ph_ref = [c_ for c_ in ph["casos"] if c_["co2"] == "comCO2" and c_["S_w_ef"] == 0.558][0]["S_s_max_formula"]
    R["teto_fechado"] = {"saltfines": teto, "PHREEQC_com_CO2_Sw0.558": ph_ref}
    r1 = teto["S1"] / ph_ref - 1
    V("teto_S1_sobre_PHREEQC_CO2", r1, 0.0, 5e-4, abs(r1) <= 5e-4, "none", conjunto="S1", criterio="|razao - 1| <= 5e-4",
      nota=f"phi0 s_wr omega_0 (1 - c_g) = {teto['S1']:.6f} contra phi0 S_w,ef m0 V_hal/v_bCO2 = {ph_ref:.6f} (S_w,ef = 0.558, com CO2)")
    ph_hal = [c_ for c_ in ph["casos"] if c_["co2"] == "comCO2" and c_["S_w_ef"] == 0.558][0]["S_s_max_PHREEQC"]
    V("teto_S1_sobre_PHREEQC_halita", teto["S1"] / ph_hal - 1, 0.0, 5e-4, abs(teto["S1"] / ph_hal - 1) <= 5e-4, "none", conjunto="S1",
      criterio="|razao - 1| <= 5e-4 (contra a halita calculada pelo PHREEQC, nao a formula)",
      nota=f"{teto['S1']:.6f} contra a halita do PHREEQC {ph_hal:.6f} (EQUI(Halite) x V_hal, S_w,ef = 0.558, com CO2); a linha teto_S1_sobre_PHREEQC_CO2 usa a "
           "formula com o v_b do PHREEQC. Em ambas c_g e omega_0 de S1 vem das mesmas ancoras de volume do PHREEQC: o teste confere unidades, nao fisica (auditoria r1)")
    for c, cl, txt in (("S0", "C", "omega_0 e c_g declarados (massa tratada como volume, fator 1.996 em omega_0); some ao trocar S0 por S1"),
                       ("S1g", "E", "c_g de volume de gas (0.0488) dilui mais que o inchamento (0.0263): um c_g nao serve as duas funcoes")):
        r_ = teto[c] / ph_ref - 1
        V("teto_" + c + "_sobre_PHREEQC_CO2", r_, 0.0, 5e-4, None, cl, conjunto=c, criterio="registrado",
          nota=f"{teto[c]:.6f} contra {ph_ref:.6f}: {txt}")

    # ---------------------------------------------------------------- 2. serie (a) e armazenada
    A = {}
    linhas_a, linhas_celula = [], []
    for conj in CONJ:
        for N in (125, 250, 500, 1000, 2000, 4000):
            tag = f"a_{conj}_N{N}"
            if not existe(tag):
                continue
            o, P, z = analisa_serie(tag, conj)
            A[(conj, N)] = {"o": o, "P": P, "z": z}
            for regra in o:
                linhas_a.append(dict(o[regra], N=N))
            lc = law_ratio_vs_celula(P, o["primeiro"]["x_dry"], o["primeiro"]["v_dry"], o["primeiro"]["plateau"], kmax=40)
            for l in lc:
                linhas_celula.append(dict(l, conjunto=conj, N=N))
            # sensibilidade ao tempo/janela de ajuste de v_dry (PVI >= 0.20)
            j, _ = carrega(tag)
            xd = np.array([l["x_dry"] for l in j["amostras"]])
            v2 = v_dry_fit(z["t"], xd, z["t"][-1], t_min=6.0)
            est = estado_a_frente(P, "primeiro")
            o["primeiro"]["law_ratio_v_t6"] = o["primeiro"]["plateau"] / rh_sal(est, v2)["Sa_prev"]
            o["primeiro"]["omega_bif_mediana"] = omega_bifasico(P)
            o["primeiro"]["omega_bif_sobre_omega0"] = omega_bifasico(P) / cst[conj]["omega_0"]
    grava_csv("tabela_a", [{k: v for k, v in l.items()} for l in linhas_a])
    grava_csv("law_ratio_vs_celula", linhas_celula)

    # controles da revisao r1: f (phi constante), g1 (so c_e = 0), g2 (so sigma_ai = 0)
    F = {}
    linhas_f = []
    for var in ("f", "g1", "g2"):
        for conj in CONJ:
            for N in (500, 1000, 2000, 4000):
                tag = f"{var}_{conj}_N{N}"
                if not existe(tag):
                    continue
                o, P, z = analisa_serie(tag, conj)
                F[(var, conj, N)] = {"o": o, "P": P, "z": z}
                o["primeiro"]["omega_bif_sobre_omega0"] = omega_bifasico(P) / cst[conj]["omega_0"]
                for regra in o:
                    linhas_f.append(dict(o[regra], serie=var, N=N))
    grava_csv("tabela_f", linhas_f)

    # r2: law_ratio, T_a, F_a/(v T_a) e fracao do termo de fluxo recuperada contra a celula a frente (dk) e a malha
    RHDK, linhas_dk = {}, []
    fontes = [("a", conj, N, d) for (conj, N), d in sorted(A.items()) if N >= 500] + \
             [(var, conj, N, d) for (var, conj, N), d in sorted(F.items())]
    for serie, conj, N, d in fontes:
        o = d["o"]["primeiro"]
        for l in rh_por_dk(d["P"], o["x_dry"], o["v_dry"], o["plateau"]):
            RHDK.setdefault((serie, conj, N), {})[l["dk"]] = l
            linhas_dk.append(dict(l, serie=serie, conjunto=conj, N=N, primario=(l["dk"] == o["ahead_dk"])))
    grava_csv("tabela_rh_dk", linhas_dk)
    # r3: teste da RH no instante de passagem da frente (series a e f, 500 a 4000 celulas; controles g1 e g2 em 500 e 1000)
    RHH, linhas_h, linhas_hs = {}, [], []
    for ser in ("a", "f", "g1", "g2"):
        for conj in CONJ:
            for N in (500, 1000, 2000, 4000):
                tag = f"{ser}_{conj}_N{N}"
                if not existe(tag):
                    continue
                h, am = rh_historia(tag, conj)
                RHH[(ser, conj, N)] = h
                linhas_hs += am
                for dk in (2, 4, 8):
                    linhas_h.append(dict(h[dk], serie=ser, conjunto=conj, N=N))
                linhas_h.append(dict(h["deriva_dk4"], serie=ser, conjunto=conj, N=N, dk="deriva_dk4"))
    grava_csv("tabela_rh_historia", linhas_h)
    grava_csv("rh_historia_amostras", linhas_hs)
    lt = []
    for (var, conj, N) in sorted(F):
        if var == "f" and N in (1000, 2000):
            lt += law_ratio_vs_tempo(f"f_{conj}_N{N}", conj)
            lt += law_ratio_vs_tempo(f"a_{conj}_N{N}", conj) if existe(f"a_{conj}_N{N}") else []
    grava_csv("law_ratio_vs_tempo", lt)
    R["law_ratio_vs_tempo"] = {}
    R["law_ratio_vs_tempo_janela_invalida"] = {}
    for l in lt:
        alvo = "law_ratio_vs_tempo" if l["janela_valida"] else "law_ratio_vs_tempo_janela_invalida"
        R[alvo].setdefault(l["tag"], {})[f"{l['pvi']:.2f}"] = l["law_ratio"]

    # reprodutibilidade da serie S0 armazenada (patamar de Sa) -------------------------------------
    rep = []
    for N in (125, 250, 500, 1000, 2000):
        arq = f"{EXIST}/v3_confere_conv_study_N{N}.json"
        if (("S0", N) in A) and os.path.exists(arq):
            ref = json.load(open(arq))
            pl = A[("S0", N)]["o"]["primeiro"]["plateau"]
            rep.append({"N": N, "plateau_rerun": pl, "plateau_armazenado": ref["Sa_patamar_mediana"],
                        "dif": pl - ref["Sa_patamar_mediana"], "Sa_max_rerun": A[("S0", N)]["o"]["primeiro"]["Sa_max"],
                        "Sa_max_armazenado": ref["Sa_max"], "x_dry_rerun": A[("S0", N)]["o"]["primeiro"]["x_dry"],
                        "x_dry_armazenado": ref["serie"][-1]["x_dry"]})
    grava_csv("reproducao_serie_S0", rep)
    if rep:
        mx = max(abs(r["dif"]) for r in rep)
        V("reproducao_plato_S0_armazenado", mx, 0.0, 1e-9, mx <= 1e-9, "none", conjunto="S0", criterio="<= 1e-9 (absoluto)",
          grupo="ferramenta", nota="patamar de Sa (mediana em 1 <= x <= x_dry - 1), rerodada contra v3_confere_conv_study_N*.json, N = "
                                    + ", ".join(str(r["N"]) for r in rep))

    # ---------------------------------------------------------------- 3. VTU armazenado e serie (b)
    linhas_b = []
    vtu = {}
    for nome, i in (("pvi0.30", 15), ("pvi0.35", 18)):
        o, d, P = analisa_vtu(i)
        vtu[nome] = o
        for regra in o:
            linhas_b.append(dict(o[regra], origem="VTU resultados_v3", N=800, pvi=d["pvi"]))
    B = {}
    for conj in CONJ:
        tag = f"b_{conj}_N800"
        if not existe(tag):
            continue
        j, z = carrega(tag)
        for nome, pv in (("pvi0.30", 0.30), ("pvi0.35", 0.35)):
            idx = int(np.argmin(abs(z["pvi"] - pv)))
            o, P, _ = analisa_serie(tag, conj, idx=idx)
            B[(conj, nome)] = o
            for regra in o:
                linhas_b.append(dict(o[regra], origem="rodada b", N=800))
        # S0: comparacao direta com o VTU armazenado
        if conj == "S0":
            import vtk  # noqa: F401  (le_v3 usa vtk; nunca meshio)
            difs = {}
            for i in range(1, 18):
                d = vc.le_v3(i)
                idx = int(np.argmin(abs(z["t"] - d["t"])))
                if abs(z["t"][idx] - d["t"]) > 1e-6:
                    continue
                for nm, ch in (("Sa", "Sa"), ("S_l", "S_l"), ("S_g", "S_g"), ("A", "A"), ("phi", "phi")):
                    difs[nm] = max(difs.get(nm, 0.0), float(np.abs(z[ch][idx] - d["campos"][nm]).max()))
            d = vc.le_v3(18)
            idx = len(z["t"]) - 1
            difs["ultimo_t_modelo"] = float(z["t"][idx])
            difs["ultimo_t_vtu"] = float(d["t"])
            for nm in ("Sa", "S_l", "S_g", "A", "phi"):
                difs["PVI035_" + nm] = float(np.abs(z[nm][idx] - d["campos"][nm]).max())
            R["b_S0_vs_VTU"] = difs
            mxd = max(v for k, v in difs.items() if k in ("Sa", "S_l", "S_g", "A", "phi", "PVI035_Sa", "PVI035_S_l", "PVI035_S_g",
                                                            "PVI035_A", "PVI035_phi"))
            V("reproducao_VTU_v3_S0_800", mxd, 0.0, 1e-9, mxd <= 1e-9, "none", conjunto="S0", criterio="max |dif| <= 1e-9",
              grupo="ferramenta", nota="rodada b de S0 contra os 19 VTU armazenados (Sa, S_l, S_g, A, phi), mesma sequencia de amostras: "
                                       + ", ".join(f"{k} {v:.1e}" for k, v in difs.items() if not k.startswith("ultimo")))
    grava_csv("tabela_b", linhas_b)

    # ---------------------------------------------------------------- 4. serie (c)
    linhas_c = []
    C = {}
    for conj in ("S0", "S1"):
        for tau, div in ((0.2, 5), (0.1, 5), (0.05, 5), (0.025, 5), (0.05, 10), (0.05, 20)):
            tag = cenario_tag(conj, tau, div)
            if not existe(tag):
                continue
            o, P, z = analisa_serie(tag, conj)
            l_cry = U * tau / PHI0
            r = o["primeiro"]
            s = s95(0.25)
            pred = r["v_dry"] * s * tau
            r.update({"tau": tau, "div": div, "l_cry": l_cry, "lag_sobre_l_cry": r["lag_largura"] / l_cry,
                      "lag_prevista": pred, "lag_sobre_prevista": r["lag_largura"] / pred, "s95": s})
            C[(conj, tau, div)] = {"o": o, "P": P, "z": z}
            linhas_c.append(r)
    grava_csv("tabela_c", linhas_c)

    # ---------------------------------------------------------------- 5. serie (d): celula 0
    D = {}
    linhas_d = []
    for conj, Ns in (("S0", (400, 800, 1600)), ("S1", (800,)), ("S1g", (800,))):
        for N in Ns:
            tag = f"d_{conj}_N{N}"
            if os.path.exists(os.path.join(SF, tag + "_passos.npz")):
                info, hist = celula0_passos(tag, conj)
                D[(conj, N)] = (info, hist)
                linhas_d.append(info)
    grava_csv("celula0", linhas_d)

    # ---------------------------------------------------------------- 5b. serie (e): celula 0 autonoma, varredura de dx e dt
    E = {}
    linhas_e = []
    for conj in ("S0", "S1"):
        arq = os.path.join(SF, f"e_{conj}.json")
        if not os.path.exists(arq):
            continue
        je = json.load(open(arq))
        E[conj] = je
        for l in je["linhas"]:
            linhas_e.append(dict(l, conjunto=conj))
    grava_csv("celula0_dx_dt", linhas_e)

    # ---------------------------------------------------------------- 6. truncamento
    tr = os.path.join(SF, "trunc_dif.json")
    if os.path.exists(tr):
        t_ = json.load(open(tr))
        R["truncamento"] = t_
        V("truncamento_L6_vs_L12", t_["max_abs_dif"], 0.0, TOL_TRUNC, t_["max_abs_dif"] <= TOL_TRUNC, "none", grupo="ferramenta",
          criterio="max |Z(L=6) - Z(L=12)| <= 1e-9", conjunto="S0",
          nota="mesma discretizacao (dx = 0.1333, dt_max = 0.0267, tau = 0.2) em [0, 6]; pre-condicao do dominio truncado (V02(d))")
    R["tabela"] = {"a": len(linhas_a), "b": len(linhas_b), "c": len(linhas_c), "d": len(linhas_d)}
    return dict(V=V, R=R, A=A, B=B, C=C, D=D, E=E, F=F, RHDK=RHDK, RHH=RHH, vtu=vtu, ph=ph, cst=cst, rep=rep, teto=teto)


# ---------------------------------------------------------------------------
# Vereditos
# ---------------------------------------------------------------------------
def todos_salt_err():
    out = {}
    for arq in sorted(glob.glob(os.path.join(SF, "*.json"))):
        nome = os.path.basename(arq)[:-5]
        if nome in ("trunc_dif",) or nome.endswith("_passos"):
            continue
        j = json.load(open(arq))
        if "amostras" not in j:
            continue
        out[nome] = max(abs(l["salt_err"]) for l in j["amostras"])
    return out


def veredictos(ctx):
    V, A, B, C, D, cst, R = ctx["V"], ctx["A"], ctx["B"], ctx["C"], ctx["D"], ctx["cst"], ctx["R"]
    F = ctx["F"]
    vtu = ctx["vtu"]
    # ------------------------------------------------------------ lei do sal (RH) e diluicao
    for conj in CONJ:
        for N in (1000, 2000):
            if (conj, N) not in A:
                continue
            r = A[(conj, N)]["o"]["primeiro"]
            r4 = A[(conj, N)]["o"]["M4"]
            ok = TOL_LEI[0] <= r["law_ratio"] <= TOL_LEI[1]
            rd4 = ctx["RHDK"][("a", conj, N)][4]
            fd4 = ctx["RHDK"].get(("f", conj, N), {}).get(4)
            hh = ctx["RHH"][("a", conj, N)][4]
            hf = ctx["RHH"].get(("f", conj, N), {}).get(4)
            lr_f = F[("f", conj, N)]["o"]["primeiro"]["law_ratio"] if ("f", conj, N) in F else float("nan")
            V(f"law_ratio_N{N}", r["law_ratio"], 1.0, list(TOL_LEI), ok, "none" if ok else "M", malha=N, dt=20.0 / N,
              conjunto=conj, criterio="em [0.98, 1.02]",
              nota=(f"plateau {r['plateau']:.6g}, Sa_prev {r['Sa_prev']:.6g} (T_a {r['T_a']:.6g}); estado a frente: primeira celula com S_l > 0.6 "
                    f"(i_dry + {r['ahead_dk']}), S_l {r['ahead_Sl']:.4f}, phi {r['ahead_phi']:.4f}; v_dry {r['v_dry']:.4f} (ajuste t >= 3). "
                    f"LIMITE DO CRITERIO (r2): no estado final o termo de fluxo F_a/(v_dry T_a) vale {r['frac_fluxo']:.2%} no estado primario, menos que a tolerancia de 2 %, "
                    f"logo a faixa [0.98, 1.02] confirma plateau ~ T_a e nao o termo de fluxo. O termo de fluxo e testado no instante de passagem da frente (r3, rh_hist_*): "
                    f"law_ratio(t) em dk = 4 = {hh['LR_t']:.4f} e fracao recuperada {hh['fracao_recuperada_t']:+.2f}"
                    + (f" (controle f: {hf['LR_t']:.4f}, {hf['fracao_recuperada_t']:+.2f})" if hf else "")
                    + f". Comparacao com o estado FINAL (mistura a lei com a deriva temporal do estado a frente, r3): fracao recuperada {r['fluxo_recuperado']:+.2f} no primario "
                    f"e {rd4['fluxo_recuperado']:+.2f} em dk = 4 (F/(vT) {rd4['fluxo_sobre_Ta']:.2%}, law_ratio {rd4['law_ratio']:.4f} = regra M4 {r4['law_ratio']:.4f})"
                    + (f"; controle f: law_ratio primario {lr_f:.4f}, dk = 4 {fd4['law_ratio']:.4f}" if fd4 else "")
                    + f"; com phi0 no lugar de phi_a: {r['law_ratio_phi0']:.4f} (compensacao); forma simplificada da matriz {r['law_ratio_simplificada']:.4f}; "
                    f"media em vez de mediana: {r['law_ratio_media']:.4f}"
                    ". Excesso de 1 a 2 % no estado final: deriva temporal de Sa_prev durante a formacao do patamar (rh_hist_excesso_final_*; LEIAME 6.1)"))
            e = r["erro_diluicao"]
            fc = F.get(("f", conj, N))
            ef_ctl = fc["o"]["primeiro"]["erro_diluicao"] if fc else float("nan")
            V(f"erro_diluicao_N{N}", e, 0.0, TOL_DIL, abs(e) <= TOL_DIL, "none", malha=N, dt=20.0 / N,
              conjunto=conj, criterio="|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)| <= 0.005 (forma fechada do saltfines, phi constante)",
              grupo=None if abs(e) <= TOL_DIL else "H3",
              nota=(f"omega_a/omega_0 = {r['omega_a_sobre_omega0']:.4f} contra a forma fechada {r['omega_ref_modelo']:.6f} "
                    f"(estado a frente: primeira celula S_l > 0.6; regra M4 {r4['erro_diluicao']:+.4f}); referencia da matriz 1 - c_g = "
                    f"{1 - cst[conj]['c_g']:.6f} daria {r['erro_diluicao_matriz']:+.4f} (a referencia da matriz nao e a forma fechada do modelo); "
                    f"controle com phi constante (serie f, c_e = 0 e sigma_ai = 0): {ef_ctl:+.5f}; mediana de omega no patamar bifasico / omega_0 = "
                    f"{r['omega_bif_sobre_omega0']:.4f}. Falha = acoplamento phi-concentracao sob H3: a forma com phi variavel "
                    f"(d ln omega = -(b/(a S_l)) d ln phi, LEIAME 6.2) da {r['omega_ref_H3']:.4f} com phi_a = {r['ahead_phi']:.4f}, e o desvio restante e {r['erro_H3']:+.4f}. "
                    "CLASSE none [H3] (r3: o json grava classe 'none' e grupo 'H3'; leia as duas): o criterio de phi constante e mal especificado para phi variavel, e o acoplamento phi-concentracao sob H3 "
                    "tem causa identificada (g1, g2 e forma aproximada), mas a forma aproximada deixa um residuo de "
                    f"{r['erro_H3']:+.4f}, acima da tolerancia de 0.005, de modo que a explicacao e aproximada e nao fecha o criterio. "
                    "Leitura alternativa, igual de defensavel pela regra 2.6 da matriz (sobrevive ao refino, causa identificada em H3, como V09): classe M; a mudanca e so de rotulo"))
            V(f"erro_diluicao_H3_N{N}", r["erro_H3"], 0.0, None, None, "none", malha=N, dt=20.0 / N, conjunto=conj,
              criterio="registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia",
              nota=f"previsto {r['omega_ref_H3']:.4f} contra observado {r['omega_a_sobre_omega0']:.4f} (phi_a {r['ahead_phi']:.4f}, S_l,a {r['ahead_Sl']:.4f}); "
                   f"a forma de phi constante erra por {e:+.4f}, a de H3 por {r['erro_H3']:+.4f}")
            ef = r["erro_diluicao_fisico"]
            clf = {"S1": "none", "S0": "C", "S1g": "E"}[conj]
            ok_f = abs(ef) <= TOL_DIL
            cf_dist = r["omega_ref_modelo"] - 0.9736978
            canc = ok_f and abs(cf_dist) > TOL_DIL
            V(f"erro_diluicao_fisico_N{N}", ef, 0.0, TOL_DIL, ok_f, "none" if ok_f else clf, malha=N,
              conjunto=conj, criterio="|omega_a/omega_0 - 0.9737| <= 0.005",
              grupo="cancelamento" if canc else ("H3" if (not ok_f and conj == "S1") else None),
              nota=(f"contraparte fisica do PHREEQC (v_b0/v_bCO2 = 0.9737, inchamento da salmoura em celula fechada). A forma fechada do saltfines no transporte neste conjunto ({conj}) e "
                    f"{r['omega_ref_modelo']:.5f}, {cf_dist:+.4f} do PHREEQC ("
                    + {"S0": "fora de 0.005: c_g declarado, classe C", "S1": "dentro de 0.005", "S1g": "fora de 0.005: c_g de gas dilui mais que o inchamento, classe E"}[conj]
                    + f"; para S1 a forma fechada e {(1 - C_W - cst['S1']['c_g']) / (1 - C_W) - 0.9736978:+.4f} do PHREEQC); "
                    f"a diferenca restante na rodada completa e acoplamento com phi (H3; series g1, g2)"
                    + ("; PASSA POR CANCELAMENTO: a forma fechada fica fora da tolerancia e o acoplamento com phi (sinal oposto) a compensa" if canc else "")))
    # r2: 4000 celulas (registrado; os criterios da matriz sao 1000 e 2000)
    for conj in CONJ:
        if (conj, 4000) not in A:
            continue
        r = A[(conj, 4000)]["o"]["primeiro"]
        r4 = A[(conj, 4000)]["o"]["M4"]
        rd4 = ctx["RHDK"][("a", conj, 4000)][4]
        V("law_ratio_N4000", r["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=4000, dt=20.0 / 4000, conjunto=conj,
          criterio="registrado (r2): refino alem das malhas da matriz",
          nota=(f"4000 celulas, protocolo da serie (a): law_ratio primario {r['law_ratio']:.4f} (i_dry + {r['ahead_dk']}), dk = 4 {rd4['law_ratio']:.4f}; "
                f"nao passa de 1.02 com o refino (o risco declarado na r1 nao se confirma); fracao recuperada do termo de fluxo em dk = 4: {rd4['fluxo_recuperado']:+.2f}"))
        V("erro_diluicao_N4000", r["erro_diluicao"], 0.0, TOL_DIL, None, "none", malha=4000, conjunto=conj, grupo="H3",
          criterio="registrado (r2)", nota=f"omega_a/omega_0 = {r['omega_a_sobre_omega0']:.4f}; forma fechada {r['omega_ref_modelo']:.6f}; H3 {r['omega_ref_H3']:.4f} (phi_a {r['ahead_phi']:.4f}); "
                                          "o erro cresce com o refino porque phi_a diminui (camada de finos retidos na frente mais fina)")
    # sensibilidade e resumo da lei com os demais refinos
    tabela_lei = {}
    for (conj, N), d in A.items():
        tabela_lei[f"{conj}_N{N}"] = {"primeiro": d["o"]["primeiro"]["law_ratio"], "M4": d["o"]["M4"]["law_ratio"],
                                      "v_t6": d["o"]["primeiro"].get("law_ratio_v_t6")}
    R["law_ratio"] = tabela_lei
    for nome, o in vtu.items():
        r, r4 = o["primeiro"], o["M4"]
        V(f"law_ratio_VTU_v3_{nome}", r["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=800, conjunto="S0",
          criterio="registrado (resultado armazenado)",
          nota=f"VTU armazenado, Y = omega S_l, psi_l recalculado; plateau {r['plateau']:.6g} Sa_prev {r['Sa_prev']:.6g}; regra M4 {r4['law_ratio']:.4f}")
    for (conj, nome), o in B.items():
        r, r4 = o["primeiro"], o["M4"]
        V(f"law_ratio_b800_{nome}", r["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=800, conjunto=conj,
          criterio="registrado (protocolo do v3)", nota=f"rodada b (800 celulas, dt_max 0.02): regra M4 {r4['law_ratio']:.4f}")

    # ------------------------------------------------------------ controles r1 (series f, g1, g2)
    for (var, conj, N), d in sorted(F.items()):
        r, r4 = d["o"]["primeiro"], d["o"]["M4"]
        rot = {"f": "phi constante (c_e = 0, sigma_ai = 0)", "g1": "so c_e = 0 (finos ativos)", "g2": "so sigma_ai = 0 (dissolucao mineral ativa)"}[var]
        V(f"law_ratio_{var}_N{N}", r["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=N, dt=20.0 / N, conjunto=conj,
          criterio="registrado (controle r1)",
          nota=(f"controle {rot}: phi_a = {r['ahead_phi']:.4f}, regra M4 {r4['law_ratio']:.4f}, v_dry {r['v_dry']:.4f}, "
                f"com phi0 no lugar de phi_a {r['law_ratio_phi0']:.4f}"))
        e = r["erro_diluicao"]
        if var == "f" and N in (1000, 2000):
            V(f"erro_diluicao_controle_f_N{N}", e, 0.0, TOL_DIL, abs(e) <= TOL_DIL, "none" if abs(e) <= TOL_DIL else "M", malha=N, dt=20.0 / N,
              conjunto=conj, criterio="|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)| <= 0.005 com phi constante",
              nota=(f"teste da forma fechada do saltfines sem variacao de phi (c_e = 0, sigma_ai = 0): omega_a/omega_0 = {r['omega_a_sobre_omega0']:.6f} "
                    f"contra {r['omega_ref_modelo']:.6f}; regra M4 {r4['erro_diluicao']:+.5f}; mediana bifasica {r['omega_bif_sobre_omega0']:.6f}"))
        else:
            V(f"erro_diluicao_{var}_N{N}", e, 0.0, TOL_DIL, None, "none", malha=N, dt=20.0 / N, conjunto=conj,
              criterio="registrado (controle r1)",
              nota=(f"controle {rot}: omega_a/omega_0 = {r['omega_a_sobre_omega0']:.6f} contra a forma fechada {r['omega_ref_modelo']:.6f} "
                    f"(erro {e:+.5f}); phi_a = {r['ahead_phi']:.4f}; mediana bifasica {r['omega_bif_sobre_omega0']:.6f}"))

    # ------------------------------------------------------------ r2: termo de fluxo da RH, law_ratio fora da camada da frente seca
    RHDK = ctx["RHDK"]
    for conj in CONJ:
        for N in (2000, 4000):
            if ("a", conj, N) not in RHDK:
                continue
            ra, d4, d8 = A[(conj, N)]["o"]["primeiro"], RHDK[("a", conj, N)][4], RHDK[("a", conj, N)][8]
            rf = F[("f", conj, N)]["o"]["primeiro"] if ("f", conj, N) in F else None
            f4, f8 = (RHDK[("f", conj, N)][4], RHDK[("f", conj, N)][8]) if rf else (None, None)
            V(f"rh_fluxo_sobre_Ta_primario_N{N}", ra["frac_fluxo"], None, 0.02, None, "none", malha=N, conjunto=conj,
              criterio="registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio",
              nota=(f"{ra['frac_fluxo']:.2%} no estado primario (i_dry + {ra['ahead_dk']}), menor que a tolerancia de 2 %: o criterio de law_ratio nao separa a RH de 'plateau = T_a'. "
                    f"Em dk = 4: {d4['fluxo_sobre_Ta']:.2%}; dk = 8: {d8['fluxo_sobre_Ta']:.2%}"
                    + (f". Controle f: primario {rf['frac_fluxo']:.2%}, dk = 4 {f4['fluxo_sobre_Ta']:.2%}" if rf else "")))
            hh4 = ctx["RHH"][("a", conj, N)][4]
            V(f"rh_fluxo_recuperado_dk4_N{N}", d4["fluxo_recuperado"], 1.0, None, None, "none", malha=N, conjunto=conj, grupo="estado final (deriva)",
              criterio="registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL",
              nota=(f"rodada completa: {d4['fluxo_recuperado']:+.2f} em dk = 4, {d8['fluxo_recuperado']:+.2f} em dk = 8, {ra['fluxo_recuperado']:+.2f} no estado primario; "
                    f"plateau/T_a {d4['plateau_sobre_Ta']:.4f} (dk = 4) e {ra['plateau_sobre_Ta']:.4f} (primario). "
                    "r3: este valor NAO testa a lei: compara o patamar, depositado entre t = 3 e t ~ 7, com o estado do instante final, e mistura a RH com a deriva temporal do estado a frente "
                    f"(Sa_prev medio nos instantes de deposito / Sa_prev final - 1 = {hh4['deriva_Sa_prev']:+.4f}). Com o estado do instante de passagem (rh_hist_fracao_dk4) a fracao recuperada e "
                    f"{hh4['fracao_recuperada_t']:+.2f}"
                    + (f". Controle f: {f4['fluxo_recuperado']:+.2f} (dk = 4), {f8['fluxo_recuperado']:+.2f} (dk = 8) no estado final" if rf else "")))
            if rf:
                V(f"rh_fluxo_recuperado_dk4_controle_f_N{N}", f4["fluxo_recuperado"], 1.0, None, None, "none", malha=N, conjunto=conj,
                  criterio="registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4",
                  nota=f"dk = 8: {f8['fluxo_recuperado']:+.2f}; plateau/T_a {f4['plateau_sobre_Ta']:.4f} (dk = 4); converge para 1 com o refino (erro O(dx))")
                V(f"law_ratio_dk4_controle_f_N{N}", f4["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=N, conjunto=conj,
                  criterio="registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca)",
                  nota=f"estado primario {rf['law_ratio']:.4f} (dentro da camada numerica da frente seca, pico isolado); dk = 8 {f8['law_ratio']:.4f}; converge para 1 a 1a ordem")
                V(f"law_ratio_excesso_phi_dk4_N{N}", d4["law_ratio"] - f4["law_ratio"], 0.0, None, None, "none", malha=N, conjunto=conj, grupo="estado final (deriva)",
                  criterio="registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final",
                  nota=(f"{d4['law_ratio']:.4f} - {f4['law_ratio']:.4f}. r3: o excesso existe so porque o estado a frente da rodada completa deriva no tempo (phi variavel) durante a formacao do patamar: "
                        f"com o estado do instante de passagem a rodada completa ({hh4['LR_t']:.4f}) e o controle f ({ctx['RHH'][('f', conj, N)][4]['LR_t']:.4f}) tem o mesmo law_ratio; "
                        f"deriva de Sa_prev da rodada completa {hh4['deriva_Sa_prev']:+.4f} contra {ctx['RHH'][('f', conj, N)][4]['deriva_Sa_prev']:+.4f} no controle f (rh_hist_excesso_final_*). "
                        "Nao e uma violacao da lei"))
            V(f"law_ratio_dk4_N{N}", d4["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=N, conjunto=conj, grupo="estado final (deriva)",
              criterio="registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final",
              nota=(f"estado primario {ra['law_ratio']:.4f}; dk = 8 {d8['law_ratio']:.4f}; a sequencia em N esta em tabela_rh_dk.csv. "
                    f"r3: no instante de passagem o mesmo law_ratio em dk = 4 e {hh4['LR_t']:.4f}; a diferenca ({d4['law_ratio'] / hh4['LR_t'] - 1:+.4f}) e a deriva temporal do estado a frente"))
    # ------------------------------------------------------------ r3: RH do sal no instante de passagem da frente (rh_historia)
    RHH = ctx["RHH"]
    R["rh_historia"] = {}
    for conj in CONJ:
        for ser in ("a", "f"):
            seqs = {N: RHH[(ser, conj, N)][4] for N in (500, 1000, 2000, 4000) if (ser, conj, N) in RHH}
            lr_seq = {N: h["LR_t"] for N, h in seqs.items()}
            fr_seq = {N: h["fracao_recuperada_t"] for N, h in seqs.items()}
            ordens = {}
            for trio in ((500, 1000, 2000), (1000, 2000, 4000)):
                if all(n in lr_seq for n in trio):
                    p_, lim_ = ordem_richardson(*[lr_seq[n] for n in trio])
                    ordens["_".join(map(str, trio))] = {"ordem": p_, "limite": lim_}
            R["rh_historia"][f"{ser}_{conj}"] = {"LR_t": lr_seq, "fracao_recuperada_t": fr_seq, "ordem_LR_t": ordens,
                                                 "deriva_dk4": {N: RHH[(ser, conj, N)]["deriva_dk4"] for N in seqs}}
    for conj in CONJ:
        for N in (2000, 4000):
            if ("a", conj, N) not in RHH:
                continue
            ha, hf = RHH[("a", conj, N)], RHH.get(("f", conj, N))
            a4, a2, a8 = ha[4], ha[2], ha[8]
            f4, f2, f8 = (hf[4], hf[2], hf[8]) if hf else (None, None, None)
            ra_ = R["rh_historia"][f"a_{conj}"]
            seq_lr = ", ".join(f"{n}: {v:.4f}" for n, v in ra_["LR_t"].items())
            seq_fr = ", ".join(f"{n}: {v:.2f}" for n, v in ra_["fracao_recuperada_t"].items())
            ord_ = ra_["ordem_LR_t"].get("1000_2000_4000", {})
            ord_txt = (f"; ordem observada de law_ratio(t) - 1 com (1000, 2000, 4000): {ord_['ordem']:.2f}, limite de Richardson {ord_['limite']:.5f}"
                       if ord_ and np.isfinite(ord_["ordem"]) else "")
            V(f"rh_hist_law_ratio_dk4_N{N}", a4["LR_t"], 1.0, None, None, "none", malha=N, conjunto=conj, grupo="instante de passagem",
              criterio="registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local)",
              nota=(f"{a4['n_amostras']} amostras (t >= 3 e x_dry <= x_dry final - 1; deposito = media do Sa final em x_dry(t_n) +- 0.25); faixa {a4['LR_t_min']:.4f} a {a4['LR_t_max']:.4f}; "
                    f"dk = 2 {a2['LR_t']:.4f}, dk = 8 {a8['LR_t']:.4f}; variante pontual em x (mediana de Sa_final(x)/previsao interpolada) {a4['LR_x_mediana']:.4f}; "
                    f"sequencia em N (500, 1000, 2000, 4000): {seq_lr}{ord_txt}"
                    + (f". Controle f: {f4['LR_t']:.4f}" if hf else "") + ". A RH do sal com o termo de fluxo vale na rodada completa, como no controle f"))
            V(f"rh_hist_fracao_dk4_N{N}", a4["fracao_recuperada_t"], 1.0, None, None, "none", malha=N, conjunto=conj, grupo="instante de passagem",
              criterio="registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale)",
              nota=(f"dk = 8: {a8['fracao_recuperada_t']:+.2f}; F_a/(v T_a) no instante de passagem {a4['fluxo_sobre_Ta_t']:.2%} (o termo e visivel: deposito/T_a = {a4['deposito_sobre_Ta_t']:.4f}, "
                    f"nao 1); sequencia em N: {seq_fr}"
                    + (f". Controle f: {f4['fracao_recuperada_t']:+.2f} (dk = 4), {f8['fracao_recuperada_t']:+.2f} (dk = 8)" if hf else "")))
            if hf:
                V(f"rh_hist_law_ratio_dk4_controle_f_N{N}", f4["LR_t"], 1.0, None, None, "none", malha=N, conjunto=conj, grupo="instante de passagem",
                  criterio="registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4",
                  nota=f"dk = 2 {f2['LR_t']:.4f}, dk = 8 {f8['LR_t']:.4f}; faixa {f4['LR_t_min']:.4f} a {f4['LR_t_max']:.4f}; {f4['n_amostras']} amostras")
                V(f"rh_hist_fracao_dk4_controle_f_N{N}", f4["fracao_recuperada_t"], 1.0, None, None, "none", malha=N, conjunto=conj, grupo="instante de passagem",
                  criterio="registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4",
                  nota=f"dk = 8: {f8['fracao_recuperada_t']:+.2f}; F_a/(v T_a) {f4['fluxo_sobre_Ta_t']:.2%}")
            dd = ha["deriva_dk4"]
            V(f"rh_hist_deriva_Ta_dk4_N{N}", a4["Ta_final_sobre_primeira"], 0.0, None, None, "none", malha=N, conjunto=conj, grupo="instante de passagem",
              criterio="registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa",
              nota=(f"{a4['Ta_final_sobre_primeira']:+.4f}; contra a media dos instantes de deposito {a4['Ta_final_sobre_media']:+.4f}. Decomposicao entre a primeira amostra e o final: "
                    f"phi_a {dd['phi_a']:+.4f}, S_l,a {dd['S_l_a']:+.4f}, omega_a {dd['omega_a']:+.4f}, Y_a {dd['Y_a']:+.4f}, psi_l,a {dd['psi_l_a']:+.3f} (a decomposicao nao isola o mecanismo; ver rh_hist_deriva_Ta_aditividade_N*: g1 e g2 em 500 a 4000 celulas, efeitos nao aditivos). "
                    + (f"Controle f (phi_a = phi0): T_a {hf['deriva_dk4']['T_a']:+.4f}, S_l,a {hf['deriva_dk4']['S_l_a']:+.4f}" if hf else "")))
            V(f"rh_hist_excesso_final_N{N}", a4["excesso_final_sobre_hist"], a4["deriva_Sa_prev"], None, None, "none", malha=N, conjunto=conj, grupo="instante de passagem",
              criterio="registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia)",
              nota=(f"excesso observado {a4['excesso_final_sobre_hist']:+.4f}, deriva de Sa_prev {a4['deriva_Sa_prev']:+.4f}: a decomposicao fecha: o excesso do estado final e a deriva de Sa_prev = T_a - F_a/v "
                    f"(quase uma identidade algebrica: com deposito uniforme o excesso e a media harmonica dos Sa_prev de passagem sobre o final, auditoria r4; "
                    f"a evidencia independente da lei e law_ratio(t) ~ 1); a deriva de T_a sozinha, "
                    f"media dos depositos / T_a final - 1 = {a4['deriva_Ta_sozinha']:+.4f}, e parcialmente compensada pela queda do termo de fluxo F_a/(v T_a), de {a4['fluxo_sobre_Ta_t']:.2%} nos instantes de passagem "
                    f"para {a4['fluxo_sobre_Ta_final']:.2%} no final)"
                    + (f". Controle f: excesso {f4['excesso_final_sobre_hist']:+.4f}, deriva de Sa_prev {f4['deriva_Sa_prev']:+.4f}" if hf else "")))
    for var in ("g1", "g2"):
        for conj, Ng in itertools.product(("S0", "S1"), (1000, 2000, 4000)):
            k_ = (var, conj, Ng)
            if k_ in RHH:
                h4 = RHH[k_][4]
                V(f"rh_hist_law_ratio_dk4_{var}_N{Ng}", h4["LR_t"], 1.0, None, None, "none", malha=Ng, conjunto=conj, grupo="instante de passagem",
                  criterio="registrado (r3): controle " + ("so c_e = 0 (finos ativos)" if var == "g1" else "so sigma_ai = 0 (dissolucao ativa)") + ", law_ratio no instante de passagem, dk = 4",
                  nota=f"fracao recuperada {h4['fracao_recuperada_t']:+.2f}; law_ratio do estado final {h4['LR_estado_final']:.4f}; deriva de Sa_prev {h4['deriva_Sa_prev']:+.4f}; "
                       f"excesso final/passagem {h4['excesso_final_sobre_hist']:+.4f}")
    # r4 (auditoria r4, secao 4): aditividade da deriva de T_a (dk = 4) entre a rodada completa, o controle f (phi constante),
    # g1 (so finos) e g2 (so dissolucao); a interacao e o que a soma dos efeitos isolados nao explica
    adit, linhas_ad = {}, []
    for conj, Nn in itertools.product(("S0", "S1"), (500, 1000, 2000, 4000)):
        ks_ = {s_: (s_, conj, Nn) for s_ in ("a", "f", "g1", "g2")}
        if not all(k_ in RHH for k_ in ks_.values()):
            continue
        dr = {s_: RHH[k_]["deriva_dk4"] for s_, k_ in ks_.items()}
        e1, e2, ec = (dr[s_]["T_a"] - dr["f"]["T_a"] for s_ in ("g1", "g2", "a"))
        inter = ec - (e1 + e2)
        lin = {"conjunto": conj, "N": Nn, "efeito_g1_sobre_f": e1, "efeito_g2_sobre_f": e2, "efeito_completa_sobre_f": ec, "interacao": inter,
               "interacao_sobre_completa": inter / ec if ec else float("nan")}
        for s_ in ("a", "f", "g1", "g2"):
            for c_ in ("T_a", "S_l_a", "omega_a", "phi_a"):
                lin[f"{c_}_{s_}"] = dr[s_][c_]
        linhas_ad.append(lin)
        adit[f"{conj}_{Nn}"] = lin
        V(f"rh_hist_deriva_Ta_aditividade_N{Nn}", inter, 0.0, None, None, "none", malha=Nn, conjunto=conj, grupo="instante de passagem",
          criterio="registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a",
          nota=(f"efeitos sobre o controle f: so finos (g1) {e1:+.4f}, so dissolucao (g2) {e2:+.4f}, completa {ec:+.4f}; interacao {inter:+.4f} "
                f"({inter / ec:+.0%} do efeito da rodada completa); S_l,a: f {dr['f']['S_l_a']:+.4f}, g1 {dr['g1']['S_l_a']:+.4f}, g2 {dr['g2']['S_l_a']:+.4f}, "
                f"completa {dr['a']['S_l_a']:+.4f}; omega_a: g1 {dr['g1']['omega_a']:+.4f}, g2 {dr['g2']['omega_a']:+.4f}, completa {dr['a']['omega_a']:+.4f}"))
    grava_csv("tabela_deriva_aditividade", linhas_ad)
    R["deriva_aditividade"] = adit
    for var in ("g1", "g2"):
        for conj, Ng in itertools.product(("S0", "S1"), (1000, 2000, 4000)):
            k_ = (var, conj, Ng)
            if k_ in RHDK:
                V(f"law_ratio_dk4_{var}_N{Ng}", RHDK[k_][4]["law_ratio"], 1.0, list(TOL_LEI), None, "none", malha=Ng, conjunto=conj,
                  criterio="registrado (r2): controle " + ("so c_e = 0 (finos ativos)" if var == "g1" else "so sigma_ai = 0 (dissolucao ativa)") + ", dk = 4",
                  nota="os dois controles movem law_ratio em sentidos opostos (g1 abaixo de 1, g2 acima), como no erro de diluicao")

    # controle S2 (c_w fisico, phi constante): a forma fechada contra a diluicao fisica do PHREEQC
    if existe("f_S2_N500"):
        # com c_w fisico a frente seca ainda nao se formou em PVI 0.30 (S_l nao cruza 0.30): usa-se a mediana de omega na regiao bifasica
        _, P2, _ = analisa_serie("f_S2_N500", "S2")
        cc2 = conj_const("S2")
        w2 = omega_bifasico(P2) / cc2["omega_0"]
        w2_ref = (1.0 - cc2["c_w"] - cc2["c_g"]) / (1.0 - cc2["c_w"])
        V("erro_diluicao_controle_f_S2_N500", w2 - w2_ref, 0.0, TOL_DIL, abs(w2 - w2_ref) <= TOL_DIL, "none", malha=500, dt=20.0 / 500,
          conjunto="S2", criterio="|omega_bif/omega_0 - (1 - c_w - c_g)/(1 - c_w)| <= 0.005 com phi constante, c_w fisico (S2)",
          nota=f"S2 (c_w = {cc2['c_w']:.6f}), mediana de omega/omega_0 na regiao bifasica (a frente seca nao se forma em PVI 0.30 com c_w fisico): {w2:.6f} contra a forma fechada {w2_ref:.6f}")
        fis = w2 - 0.9736978
        V("erro_diluicao_fisico_controle_f_S2_N500", fis, 0.0, TOL_DIL, abs(fis) <= TOL_DIL, "none", malha=500, dt=20.0 / 500, conjunto="S2",
          criterio="|omega_bif/omega_0 - 0.9737| <= 0.005 (diluicao fisica do PHREEQC), phi constante, c_w fisico",
          nota=f"com c_w fisico a forma fechada do saltfines ({w2_ref:.6f}) fica a {w2_ref - 0.9736978:+.1e} de v_b0/v_bCO2 do PHREEQC (0.973698); "
               "o c_g aparente de S1 so reproduz o inchamento de modo exato no teto fechado: no transporte com c_w declarado (0.08) a forma fechada de S1 e "
               f"{(1 - 0.08 - cst['S1']['c_g']) / 0.92:.5f}, {(1 - 0.08 - cst['S1']['c_g']) / 0.92 - 0.9736978:+.4f} do PHREEQC")
        R["controle_f_S2"] = {"omega_bif_sobre_omega0": w2, "ref": w2_ref}

    # ------------------------------------------------------------ fator S0/S1
    fat = {}
    for N in (500, 1000, 2000, 4000):
        if ("S0", N) in A and ("S1", N) in A:
            a0, a1 = A[("S0", N)]["o"]["primeiro"], A[("S1", N)]["o"]["primeiro"]
            m0_, m1_ = A[("S0", N)]["o"]["M4"], A[("S1", N)]["o"]["M4"]
            fm = a0["plateau"] / a1["plateau"]
            fr_ = a0["Sa_prev"] / a1["Sa_prev"]
            fr4 = m0_["Sa_prev"] / m1_["Sa_prev"]
            fat[N] = {"fator_med": fm, "fator_RH": fr_, "fator_RH_M4": fr4, "dev_RH": fm / fr_ - 1, "dev_RH_M4": fm / fr4 - 1,
                      "dev_auditoria_1.996": fm / FAT_AUDITORIA - 1,
                      "omega0_S0_sobre_S1": cst["S0"]["omega_0"] / cst["S1"]["omega_0"],
                      "razao_tetos": ctx["teto"]["S0"] / ctx["teto"]["S1"]}
            ok = abs(fm / fr_ - 1) <= TOL_FATOR
            if N in (1000, 2000):
                V(f"fator_med_N{N}", fm, fr_, TOL_FATOR, ok, "none" if ok else "M", malha=N, criterio="|fator_med/fator_RH - 1| <= 3 %",
                  nota=f"previsto pela RH de cada rodada {fr_:.4f} (regra M4 {fr4:.4f}); desvio {fm / fr_ - 1:+.2%}")
            else:
                V(f"fator_med_N{N}", fm, fr_, TOL_FATOR, None, "none", malha=N, criterio="registrado (previsao da RH de cada rodada; o criterio da matriz e 1000 e 2000)",
                  nota=f"previsto pela RH de cada rodada {fr_:.4f} (regra M4 {fr4:.4f}); desvio {fm / fr_ - 1:+.2%}")
            if ("f", "S0", N) in F and ("f", "S1", N) in F:
                f0, f1 = F[("f", "S0", N)]["o"]["primeiro"], F[("f", "S1", N)]["o"]["primeiro"]
                fat[N]["fator_f"] = f0["plateau"] / f1["plateau"]
                fat[N]["fator_RH_f"] = f0["Sa_prev"] / f1["Sa_prev"]
                V(f"fator_med_controle_f_N{N}", f0["plateau"] / f1["plateau"], f0["Sa_prev"] / f1["Sa_prev"], TOL_FATOR, None, "none", malha=N,
                  criterio="registrado (controle r1, phi constante)",
                  nota=(f"razao dos patamares sem variacao de phi {f0['plateau'] / f1['plateau']:.4f}; previsao da RH {f0['Sa_prev'] / f1['Sa_prev']:.4f}; "
                        f"razao dos tetos {ctx['teto']['S0'] / ctx['teto']['S1']:.4f}: a concordancia de 0.04 % da rodada completa com a razao dos tetos "
                        "e em parte coincidencia"))
            V(f"fator_vs_auditoria_N{N}", fm, FAT_AUDITORIA, 0.10, None, "none", malha=N, criterio="registrado (CrossCheck do pacote: 10 %)",
              nota=f"desvio contra 1.996: {fm / FAT_AUDITORIA - 1:+.2%}; razao dos tetos fechados S0/S1 = {fat[N]['razao_tetos']:.4f} "
                   f"(omega_0 e (1 - c_g) entram); razao omega_0 = {fat[N]['omega0_S0_sobre_S1']:.4f}")
    R["fator_S0_S1"] = fat

    # ------------------------------------------------------------ fracao do teto e mol/kgw
    ph = ctx["ph"]
    for conj in CONJ:
        if (conj, 2000) not in A:
            continue
        r = A[(conj, 2000)]["o"]["primeiro"]
        n_b0 = r["plateau"] * ph["v_b0_L_kgw"] / (PHI0 * V_HAL / 1000.0)
        n_bco2 = r["plateau"] * ph["v_bCO2_L_kgw"] / (PHI0 * V_HAL / 1000.0)
        sw_eq = r["plateau"] / (PHI0 * cst[conj]["omega_0"] * (1 - cst[conj]["c_g"]))
        R.setdefault("fracao_teto", {})[conj] = {"fracao": r["fracao_teto"], "mol_kgw_b0": n_b0, "mol_kgw_bCO2": n_bco2,
                                                 "S_w_equivalente": sw_eq}
        V("fracao_teto_N2000", r["fracao_teto"], 1.0, None, None, "none", malha=2000, conjunto=conj, criterio="registrado",
          nota=(f"plateau/[phi0 s_wr omega_0 (1 - c_g)] = {r['fracao_teto']:.4f}; em mol/kgw de salmoura inicial (v_b0): "
                f"{n_b0:.4f} (m0 = 2.5568; so S1/S1g tem omega_0 fisico); fracao de salmoura equivalente S_w = {sw_eq:.4f} "
                f"(PHREEQC: Sa = phi0 S_w m0 V_hal/v_bCO2 com S_w = 0.558 a 1.0)"))

    # ------------------------------------------------------------ patamar convergido e ordem
    pl = {}
    for conj in CONJ:
        v_ = {N: A[(conj, N)]["o"]["primeiro"]["plateau"] for N in (125, 250, 500, 1000, 2000, 4000) if (conj, N) in A}
        pl[conj] = v_
        if 1000 in v_ and 2000 in v_:
            d_ = v_[2000] / v_[1000] - 1
            V("plateau_convergido_1000_2000", d_, 0.0, TOL_PLAT, abs(d_) <= TOL_PLAT, "none" if abs(d_) <= TOL_PLAT else "D", conjunto=conj,
              malha=2000, criterio="|P(2000)/P(1000) - 1| <= 0.1 %", nota="plateau = mediana de Sa em 1 <= x <= x_dry - 1: "
                                                                          + ", ".join(f"N={k}: {v:.6g}" for k, v in v_.items()))
        if all(n in v_ for n in (500, 1000, 2000)):
            p, lim = ordem_richardson(v_[500], v_[1000], v_[2000])
            R.setdefault("ordem_plato", {})[conj] = {"ordem": p, "limite_richardson": lim}
            V("ordem_plato", p, None, None, None, "none", conjunto=conj, criterio="registrado",
              nota=f"ordem observada (500, 1000, 2000) {p:.3g}; limite de Richardson {lim:.6g}" if np.isfinite(p) else
              "diferencas nao monotonicas (sinais opostos) ou nulas: ordem indefinida; plateau converge por patamar, nao por potencia de dx")
        if 4000 in v_ and 2000 in v_:
            d4_ = v_[4000] / v_[2000] - 1
            V("plateau_4000_sobre_2000", d4_, 0.0, TOL_PLAT, None, "none", conjunto=conj, malha=4000,
              criterio="registrado (r2): |P(4000)/P(2000) - 1|, a comparar com 0.1 %",
              nota=f"P(2000) {v_[2000]:.6g}, P(4000) {v_[4000]:.6g}")
        if all(n in v_ for n in (1000, 2000, 4000)):
            p4, lim4 = ordem_richardson(v_[1000], v_[2000], v_[4000])
            R.setdefault("ordem_plato_1000_2000_4000", {})[conj] = {"ordem": p4, "limite_richardson": lim4}
            V("ordem_plato_1000_2000_4000", p4, None, None, None, "none", conjunto=conj, criterio="registrado (r2)",
              nota=(f"ordem observada (1000, 2000, 4000) {p4:.3g}; limite de Richardson {lim4:.6g}" if np.isfinite(p4) else
                    "diferencas de sinais opostos ou nulas: ordem indefinida"))
    R["plateaus"] = pl

    # ------------------------------------------------------------ celula 0
    for conj in CONJ:
        mx, mx_p, onde_p, mx_e, onde_e, n_amostras = sa0_max_todas(conj, D)
        if n_amostras:
            V("Sa0_ate_phi0_omega0", mx, 1.0, 1.0, mx <= 1.0, "none" if mx <= 1.0 else "M", conjunto=conj,
              criterio="Sa(0) <= phi0 omega_0 (estrito)",
              nota=(f"maximo sobre {n_amostras} valores: todas as amostras salvas das series a, b, c, d, f, g e trunc, o historico passo a passo da serie d e a serie e. "
                    f"Sem a serie e: {mx_p:.4f} ({onde_p})" + (f"; serie e (dt grosso de proposito, dx pequeno): {mx_e:.4f} ({onde_e}), que cai com dt" if onde_e else "; S1g nao tem serie e")))
        rs = {N: A[(conj, N)]["o"]["primeiro"]["Sa0_sobre_plateau"] for N in (125, 250, 500, 1000, 2000, 4000) if (conj, N) in A}
        if all(n in rs for n in (500, 1000, 2000)):
            g = rs[2000] / rs[500] - 1
            ok = rs[2000] <= rs[1000] <= rs[500]
            V("Sa0_sobre_plato_cresce_com_refino", g, 0.0, 0.0, ok, "none" if ok else "D", conjunto=conj,
              criterio="r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia)",
              nota="r = Sa(0)/plateau: " + ", ".join(f"N={k}: {v:.4f}" for k, v in rs.items())
              + "; valor = r(2000)/r(500) - 1. Causa identificada (serie e): o passo de tempo e grosso para o tempo de secagem da celula 0 "
                "(proporcional a dx); com dt -> 0 o Sa(0) independe de dx (ver Sa0_limite_dt0_dispersao_em_dx)")
        if 4000 in rs and 2000 in rs:
            V("Sa0_sobre_plato_4000_sobre_2000", rs[4000] / rs[2000] - 1, 0.0, None, None, "D", conjunto=conj, malha=4000,
              criterio="registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau",
              nota=f"r(2000) {rs[2000]:.4f}, r(4000) {rs[4000]:.4f}: o crescimento continua com o refino (passo de tempo grosso para a celula 0, serie e)")
        R.setdefault("Sa0_sobre_plateau", {})[conj] = rs
    for (conj, N), (info, h) in D.items():
        V(f"balanco_celula0_N{N}", info["balanco_rel_max"], 0.0, 1e-8, info["balanco_rel_max"] <= 1e-8, "none", conjunto=conj, malha=N,
          grupo="ferramenta", criterio="max |I(t) - I0 + exportado|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10)",
          nota=(f"balanco de sal da celula 0 passo a passo ({info['n_passos']} passos): I = phi (Y + A) + Sa, exportado = "
                f"u dt (psi_l Y + psi_salt A)/dx; Sa(0) final {info['Sa0_final']:.6g}, I final {info['I_final']:.6g}, "
                f"exportado {info['export_total']:.6g} de I0 = {info['I0']:.6g}"))
    return R


def sa0_max_todas(conj, D):
    """Maximo de Sa(0)/(phi0 omega_0) sobre todas as amostras salvas de todas as rodadas do conjunto (r1: antes eram so os finais da serie a e a serie d).
    Devolve o maximo geral (inclui a serie e, com dt grosso), o maximo sem a serie e e os rotulos."""
    om0 = conj_const(conj)["omega_0"]
    padrao, onde_p, n = -1.0, None, 0
    ser_e, onde_e = -1.0, None
    for arq in sorted(glob.glob(os.path.join(SF, "*.json"))):
        nome = os.path.basename(arq)[:-5]
        if nome.endswith("_passos") or nome == "trunc_dif":
            continue
        j = json.load(open(arq))
        if j.get("conjunto") != conj:
            continue
        if "amostras" in j:
            v = np.load(os.path.join(SF, nome + ".npz"))["Sa"][:, 0] / (PHI0 * om0)
            n += len(v)
            if v.max() > padrao:
                padrao, onde_p = float(v.max()), nome
        elif "linhas" in j:                                  # serie e (inclui dt grosso de proposito)
            for l in j["linhas"]:
                n += 1
                vv = l["Sa0_final"] / (PHI0 * om0)
                if vv > ser_e:
                    ser_e, onde_e = float(vv), f"{nome} (dx {l['dx']:g}, dt {l['dt']:g})"
    for (cj, N), (info, h) in D.items():
        if cj == conj:
            n += len(h["Sa"])
            if info["Sa0_sobre_phi0_omega0"] > padrao:
                padrao, onde_p = info["Sa0_sobre_phi0_omega0"], f"d_{conj}_N{N} (passo a passo)"
    geral = max(padrao, ser_e)
    return geral, padrao, onde_p, ser_e, onde_e, n


def limite_dt(linhas, dx, chave="Sa0_final"):
    """Sa0(dt) a dx fixo; limite dt -> 0 por Richardson de 1a ordem com os dois menores dt e ordem observada nos tres menores."""
    ls = sorted((l for l in linhas if abs(l["dx"] - dx) < 1e-12), key=lambda l: -l["dt"])
    dts = [l["dt"] for l in ls]
    S = [l[chave] for l in ls]
    lim1 = 2 * S[-1] - S[-2]
    p = math.log((S[-3] - S[-2]) / (S[-2] - S[-1])) / math.log(2.0) if (S[-3] - S[-2]) * (S[-2] - S[-1]) > 0 else float("nan")
    return {"dx": dx, "dt": dts, "Sa0": S, "limite_1a_ordem": lim1, "ordem_obs": p}


def veredictos_celula0_dt(ctx):
    V, E, A, D, R = ctx["V"], ctx["E"], ctx["A"], ctx["D"], ctx["R"]
    for conj, je in E.items():
        tab = {}
        for dx in sorted({l["dx"] for l in je["linhas"]}, reverse=True):
            tab[dx] = limite_dt(je["linhas"], dx)
        R.setdefault("celula0_limite_dt", {})[conj] = tab
        lims = [t["limite_1a_ordem"] for t in tab.values()]
        spread = (max(lims) - min(lims)) / np.mean(lims)
        pl = A[(conj, 2000)]["o"]["primeiro"]["plateau"] if (conj, 2000) in A else float("nan")
        V("Sa0_limite_dt0_dispersao_em_dx", spread, 0.0, None, None, "none", conjunto=conj, criterio="registrado",
          nota=("Sa(0) com dt -> 0 (Richardson de 1a ordem nos dois menores dt) para dx = " + ", ".join(f"{dx:g}" for dx in tab) + ": "
                + ", ".join(f"{t['limite_1a_ordem']:.6f}" for t in tab.values())
                + f"; razao ao plateau(2000) {np.mean(lims) / pl:.4f}; ordem observada em dt: "
                + ", ".join(f"{t['ordem_obs']:.2f}" for t in tab.values())))
        if all("I_final" in l for l in je["linhas"]):
            tab_I = {dx: limite_dt(je["linhas"], dx, "I_final") for dx in tab}
            R.setdefault("celula0_limite_dt_inventario", {})[conj] = tab_I
            limsI = [t["limite_1a_ordem"] for t in tab_I.values()]
            spI = (max(limsI) - min(limsI)) / np.mean(limsI)
            V("Sa0_limite_dt0_inventario_dispersao_em_dx", spI, 0.0, None, None, "none", conjunto=conj, criterio="registrado (r1)",
              nota=("inventario phi (Y + A) + Sa da celula 0 em t_fim (Y + A restantes precipitam depois, a celula e imovel e seca), dt -> 0 por Richardson de 1a ordem, dx = "
                    + ", ".join(f"{dx:g}" for dx in tab_I) + ": " + ", ".join(f"{t['limite_1a_ordem']:.6f}" for t in tab_I.values())
                    + f"; razao ao plateau(2000) {np.mean(limsI) / pl:.4f}; ordem observada em dt: " + ", ".join(f"{t['ordem_obs']:.2f}" for t in tab_I.values())))
        # dependencia de Sa(0) com dx a dt fixo (0.02) contra o limite
        cheio = {dx: t["Sa0"][0] for dx, t in tab.items()}
        R.setdefault("celula0_dt_fixo_0.02", {})[conj] = cheio
        # autonomia
        for a in je["autonomia"]:
            N = int(round(100.0 / a["dx"]))
            if (conj, N) in D:
                ref = D[(conj, N)][0]["Sa0_final"]
                dif = abs(a["Sa"] - ref)
                V(f"autonomia_celula0_N{N}", dif, 0.0, 1e-9, dif <= 1e-9, "none", conjunto=conj, malha=N, grupo="ferramenta",
                  criterio="|Sa(0) de 2 celulas - Sa(0) da serie d| <= 1e-9",
                  nota=f"mesmo dx = {a['dx']:g} e mesma rampa de dt; 2 celulas {a['Sa']:.10f}, {N} celulas {ref:.10f}")
    return R


def veredictos_cinetica(ctx):
    V, C, cst, R = ctx["V"], ctx["C"], ctx["cst"], ctx["R"]
    for conj in ("S0", "S1"):
        rs = [(tau, div) for (cj, tau, div) in C if cj == conj]
        if not rs:
            continue
        lags = {(tau, div): C[(conj, tau, div)]["o"]["primeiro"]["lag_sobre_l_cry"] for (tau, div) in rs}
        ok = all(0.7 <= v <= 1.5 for v in lags.values())
        V("lag_sobre_l_cry", [min(lags.values()), max(lags.values())], [0.7, 1.5], [0.7, 1.5], ok, "none", conjunto=conj,
          criterio="largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c",
          nota=("erro de especificacao: a escala de comprimento do atraso e v_dry t95 tau (v_dry da frente, nao u/phi0), ver linha seguinte e "
                "LEIAME; " if not ok else "") + "; ".join(f"tau {t_:g} dx=l/{d_}: {v:.3f}" for (t_, d_), v in lags.items()))
        pred = {(tau, div): C[(conj, tau, div)]["o"]["primeiro"]["lag_sobre_prevista"] for (tau, div) in rs}
        V("lag_sobre_prevista", [min(pred.values()), max(pred.values())], 1.0, None, None, "none", conjunto=conj,
          criterio="registrado (escala corrigida)",
          nota="largura medida / (v_dry s95 tau), s95 = %.3f (Sa/plateau = 0.95 numa celula seca, tau_strand/tau = 0.25); " %
               C[(conj, rs[0][0], rs[0][1])]["o"]["primeiro"]["s95"] + "; ".join(f"tau {t_:g} dx=l/{d_}: {v:.3f}" for (t_, d_), v in pred.items()))
        pl = {(tau, div): C[(conj, tau, div)]["o"]["primeiro"]["plateau"] for (tau, div) in rs}
        R.setdefault("c_plateau", {})[conj] = {f"{t_:g}_div{d_}": v for (t_, d_), v in pl.items()}
        if (0.05, 5) in pl and (0.2, 5) in pl:
            s_ = pl[(0.05, 5)] / pl[(0.2, 5)] - 1
            nota = f"plateau tau 0.05 / 0.2 (dx = l_cry/5): {pl[(0.05, 5)]:.6g} / {pl[(0.2, 5)]:.6g}"
            if (0.05, 10) in pl:
                nota += f"; com dx = l_cry/10 em tau 0.05: {pl[(0.05, 10)]:.6g} ({pl[(0.05, 10)] / pl[(0.05, 5)] - 1:+.2%} contra l/5)"
            if (0.05, 20) in pl:
                nota += f"; com dx = l_cry/20: {pl[(0.05, 20)]:.6g} ({pl[(0.05, 20)] / pl[(0.05, 10)] - 1:+.2%} contra l/10)"
            if (0.05, 10) in pl:
                ref_dx = pl[(0.05, 10)] / pl[(0.05, 5)] - 1
                nota += (f"; a mudanca por refino de dx ({ref_dx:+.2%}) tem a mesma ordem que sens_tau ({s_:+.2%}): o valor de sens_tau nao esta resolvido acima do erro "
                         "de discretizacao, so a conclusao |sens_tau| < 2 % e robusta")
            V("sens_tau", s_, 0.0, 0.02, None, "none", conjunto=conj, criterio="registrado; |.| > 2 % = controle cinetico",
              nota=nota + ("; ACIMA de 2 %: tau_salt e parametro de calibracao sem contrapartida no PHREEQC" if abs(s_) > 0.02 else "; abaixo de 2 %"))
        taus = sorted(t_ for (t_, d_) in pl if d_ == 5)
        if len(taus) >= 3:
            y = np.array([pl[(t_, 5)] for t_ in taus])
            b4 = np.polyfit(taus, y, 1)
            b2 = np.polyfit(taus[:2], y[:2], 1)
            R.setdefault("c_extrapolacao_tau0", {})[conj] = {"linear_todos": float(b4[1]), "linear_dois_menores": float(b2[1]),
                                                              "tau": taus, "plateau": [float(v) for v in y]}
            V("extrapolacao_tau_0", float(b4[1]), float(y[-1]), None, None, "none", conjunto=conj, criterio="registrado",
              nota=f"plateau em tau -> 0: {b4[1]:.6g} (ajuste linear nos {len(taus)} valores), {b2[1]:.6g} (dois menores tau); "
                   f"relativo ao tau = 0.2: {b4[1] / pl[(0.2, 5)] - 1:+.2%}")
    return R


# ---------------------------------------------------------------------------
# Figuras (fundo branco, rotulos em ingles, 200 dpi)
# ---------------------------------------------------------------------------
def figuras(ctx):
    import matplotlib.pyplot as plt
    cores = vc.estilo()
    A, B, C, D, ph, cst, teto = ctx["A"], ctx["B"], ctx["C"], ctx["D"], ctx["ph"], ctx["cst"], ctx["teto"]
    vtu = ctx["vtu"]
    SALVA = lambda fig, nome: (fig.savefig(os.path.join(FIG, nome)), plt.close(fig))      # noqa: E731
    lab = {"S0": "S0 (declared)", "S1": "S1 (calibrated)", "S1g": "S1g (gas-basis c_g)"}

    # ---- fig 1: perfis de Sa em N = 2000
    if all((c, 2000) in A for c in CONJ):
        fig, ax = plt.subplots(2, 3, figsize=(14, 7.5), constrained_layout=True)
        for j, conj in enumerate(CONJ):
            d = A[(conj, 2000)]
            r, P, z = d["o"]["primeiro"], d["P"], d["z"]
            x = P["x"]
            a = ax[0, j]
            a.plot(x, P["Sa"], color=cores[0], label="Sa")
            a.axhline(r["Sa_prev"], color=cores[1], ls="--", label="salt RH, S_a = T_a - F_a/v")
            a.axhline(r["teto_fechado"], color=cores[2], ls=":", label="closed-cell ceiling")
            a.axhline(r["plateau"], color="k", lw=0.8, ls="-.", label="plateau (median)")
            a.set_xlim(0, r["x_dry"] + 0.4)
            a.set_ylim(0, 1.15 * r["Sa0"])
            a.set_xlabel("x (dimensionless)")
            a.set_ylabel("Sa (bulk volume fraction)")
            a.set_title(f"{lab[conj]}, 2000 cells, PVI 0.30")
            if j == 0:
                a.legend(loc="lower left")
            b = ax[1, j]
            m = (x > r["x_dry"] - 1.5) & (x < r["x_dry"] + 0.6)
            b.plot(x[m], P["Sa"][m], color=cores[0], label="Sa")
            b.plot(x[m], z["phi"][-1][m] * z["A"][-1][m], color=cores[3], label="phi A (suspended)")
            b.plot(x[m], z["phi"][-1][m] * z["Y"][-1][m], color=cores[4], label="phi Y (dissolved)")
            b.axhline(r["plateau"], color="k", lw=0.8, ls="-.")
            b.set_xlabel("x (dimensionless)")
            b.set_ylabel("salt inventory (volume fraction)")
            b2 = b.twinx()
            b2.plot(x[m], P["S_l"][m], color=cores[5], lw=1.0, label="S_l")
            b2.set_ylabel("S_l")
            b2.grid(False)
            if j == 0:
                b.legend(loc="center left")
        SALVA(fig, "fig1_perfis_sal.png")

    # ---- fig 2: lei e plateau contra a malha
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    a = ax[0]
    a.axhspan(*TOL_LEI, color="0.9", label="acceptance band")
    for k, conj in enumerate(CONJ):
        Ns = sorted(N for (c, N) in A if c == conj and N >= 500)
        if not Ns:
            continue
        a.plot(Ns, [A[(conj, N)]["o"]["primeiro"]["law_ratio"] for N in Ns], "o-", color=COR[conj], label=f"{conj}: first cell S_l > 0.6")
        a.plot(Ns, [A[(conj, N)]["o"]["M4"]["law_ratio"] for N in Ns], "s--", mfc="none", color=COR[conj], label=f"{conj}: M4 rule (+4 cells)")
    for nome, mk in (("pvi0.30", "^"), ("pvi0.35", "v")):
        if nome in vtu:
            a.plot([800], [vtu[nome]["primeiro"]["law_ratio"]], mk, color="k", label=f"stored v3 (S0), {nome[3:]}")
    a.set_xscale("log")
    a.set_ylim(0.975, 1.027)
    a.set_xlabel("number of cells")
    a.set_ylabel("law ratio = plateau / Sa_RH")
    a.legend(fontsize=6.5, ncol=1)
    b = ax[1]
    for conj in CONJ:
        Ns = sorted(N for (c, N) in A if c == conj)
        if 2000 in [N for N in Ns]:
            ref = A[(conj, 2000)]["o"]["primeiro"]["plateau"]
            b.plot(Ns, [100 * (A[(conj, N)]["o"]["primeiro"]["plateau"] / ref - 1) for N in Ns], "o-", color=COR[conj], label=lab[conj])
    b.axhspan(-0.1, 0.1, color="0.9")
    b.set_xscale("log")
    b.set_xlabel("number of cells")
    b.set_ylabel("plateau / plateau(2000) - 1  (%)")
    b.legend()
    SALVA(fig, "fig2_lei_e_plateau_vs_malha.png")

    # ---- fig 3: sensibilidade a celula de estado a frente
    if all((c, 2000) in A for c in CONJ):
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
        for conj in CONJ:
            r = A[(conj, 2000)]["o"]["primeiro"]
            lc = law_ratio_vs_celula(A[(conj, 2000)]["P"], r["x_dry"], r["v_dry"], r["plateau"], kmax=40)
            dk = [l["dk"] for l in lc]
            ax[0].plot(dk, [l["law_ratio"] for l in lc], "o-", ms=3, color=COR[conj], label=conj)
            ax[1].plot(dk, [l["omega"] / cst[conj]["omega_0"] for l in lc], "o-", ms=3, color=COR[conj], label=conj)
            ax[1].axhline(r["omega_ref_modelo"], color=COR[conj], ls=":")
            ax[2].plot(dk, [l["S_l"] for l in lc], "o-", ms=3, color=COR[conj], label=conj)
        ax[0].axhspan(*TOL_LEI, color="0.9")
        ax[0].set_ylim(0.97, 1.08)
        ax[0].set_xlabel("cells ahead of first cell with S_l >= 0.30")
        ax[0].set_ylabel("law ratio")
        ax[1].set_xlabel("cells ahead of first cell with S_l >= 0.30")
        ax[1].set_ylabel("omega / omega_0  (dotted: (1 - c_w - c_g)/(1 - c_w))")
        ax[2].set_xlabel("cells ahead of first cell with S_l >= 0.30")
        ax[2].set_ylabel("S_l")
        ax[0].legend()
        SALVA(fig, "fig3_estado_a_frente.png")

    # ---- fig 9: controles r1 (phi constante, so c_e = 0, so sigma_ai = 0)
    F = ctx.get("F", {})
    if F:
        fig, ax = plt.subplots(2, 3, figsize=(14, 7.5), constrained_layout=True)
        series = (("full run", A, "a", "k", "-"), ("phi constant (c_e = 0, sigma_ai = 0)", F, "f", cores[0], "--"),
                  ("c_e = 0 only (fines on)", F, "g1", cores[1], "-."), ("sigma_ai = 0 only (dissolution on)", F, "g2", cores[2], ":"))
        N = 1000
        for col, conj in enumerate(CONJ):
            for nome, dic, var, cor, ls in series:
                key = (conj, N) if var == "a" else (var, conj, N)
                if key not in dic:
                    continue
                d = dic[key]
                r, P = d["o"]["primeiro"], d["P"]
                m = (P["x"] > r["x_dry"]) & (P["x"] < r["x_dry"] + 10) & (P["S_l"] > 0.60)      # sem a celula de transicao do choque
                xr = P["x"][m] - r["x_dry"]
                ax[0, col].plot(xr, P["Y"][m] / P["S_l"][m] / cst[conj]["omega_0"], ls, color=cor, label=nome)
                ax[1, col].plot(xr, P["phi"][m], ls, color=cor, label=nome)
            ax[0, col].axhline(A[(conj, N)]["o"]["primeiro"]["omega_ref_modelo"], color="0.5", lw=0.8)
            ax[0, col].axhline(1 - cst[conj]["c_g"], color="0.7", lw=0.8, ls=":")
            ax[0, col].set_title(f"{lab[conj]}, {N} cells, PVI 0.30")
            ax[0, col].set_xlabel("x - x_dry (dimensionless)")
            ax[0, col].set_ylabel("omega / omega_0 ahead of the dry front")
            ax[1, col].set_xlabel("x - x_dry (dimensionless)")
            ax[1, col].set_ylabel("phi ahead of the dry front")
            if col == 0:
                ax[0, col].legend(fontsize=7)
        SALVA(fig, "fig9_controles_phi_constante.png")

    # ---- fig 10: law_ratio contra o tempo (diagnostico r1)
    lt = ctx["R"].get("law_ratio_vs_tempo", {})
    if lt:
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), constrained_layout=True)
        for col, conj in enumerate(CONJ):
            for tag, d in lt.items():
                if f"_{conj}_N" not in tag:
                    continue
                pv = sorted(d, key=float)
                ax[col].plot([float(p) for p in pv], [d[p] for p in pv], "o-" if tag.startswith("f_") else "s--", ms=3,
                             label=("phi constant, " if tag.startswith("f_") else "full run, ") + tag.split("_N")[1] + " cells")
            ax[col].axhspan(*TOL_LEI, color="0.9")
            ax[col].set_ylim(0.995, 1.025)
            ax[col].set_xlabel("PVI")
            ax[col].set_ylabel("law ratio (local plateau / Sa_RH)")
            ax[col].set_title(lab[conj])
            ax[col].legend(fontsize=7)
        SALVA(fig, "fig10_law_ratio_vs_tempo.png")

    # ---- fig 11: law_ratio e fracao do termo de fluxo recuperada contra a celula a frente (r2)
    RHDK = ctx.get("RHDK", {})
    if RHDK:
        fig, ax = plt.subplots(2, 3, figsize=(14, 7.5), constrained_layout=True)
        estilos = {500: ":", 1000: "--", 2000: "-", 4000: "-."}
        for col, conj in enumerate(CONJ):
            for serie, cor, rot in (("a", "k", "full run"), ("f", cores[0], "phi constant")):
                for N in (1000, 2000, 4000):
                    if (serie, conj, N) not in RHDK:
                        continue
                    dks = sorted(RHDK[(serie, conj, N)])
                    ax[0, col].plot(dks, [RHDK[(serie, conj, N)][k]["law_ratio"] for k in dks], estilos[N], color=cor, marker="o", ms=2.5,
                                    label=f"{rot}, {N} cells")
                    ax[1, col].plot(dks, [RHDK[(serie, conj, N)][k]["fluxo_recuperado"] for k in dks], estilos[N], color=cor, marker="o", ms=2.5,
                                    label=f"{rot}, {N} cells")
            ax[0, col].axhspan(*TOL_LEI, color="0.92")
            ax[0, col].axhline(1.0, color="0.5", lw=0.8)
            ax[0, col].set_ylim(0.995, 1.025)
            ax[0, col].set_title(lab[conj])
            ax[0, col].set_xlabel("cells ahead of first cell with S_l >= 0.30 (dk)")
            ax[0, col].set_ylabel("law ratio = plateau / Sa_RH")
            ax[1, col].axhline(1.0, color="0.5", lw=0.8)
            ax[1, col].axhline(0.0, color="0.5", lw=0.8)
            ax[1, col].set_ylim(-0.6, 1.1)
            ax[1, col].set_xlabel("cells ahead of first cell with S_l >= 0.30 (dk)")
            ax[1, col].set_ylabel("recovered flux term (T_a - plateau)/(F_a/v)")
            if col == 0:
                ax[0, col].legend(fontsize=6.5, ncol=2)
        fig.suptitle("Comparison with the state ahead of the FINAL instant (mixes the RH law with the time drift of the state ahead; see fig. 12)", fontsize=9)
        SALVA(fig, "fig11_rh_fluxo_vs_dk.png")

    # ---- fig 12: RH do sal no instante de passagem da frente (r3)
    RHH = ctx.get("RHH", {})
    if RHH:
        fig, ax = plt.subplots(2, 3, figsize=(14, 7.5), constrained_layout=True)
        for col, conj in enumerate(CONJ):
            for serie, cor, rot in (("a", "k", "full run"), ("f", cores[0], "phi constant")):
                Ns = [N for N in (500, 1000, 2000, 4000) if (serie, conj, N) in RHH]
                ax[0, col].plot(Ns, [RHH[(serie, conj, N)][4]["LR_t"] for N in Ns], "-o", color=cor, ms=4, label=f"{rot}, state at passage time")
                ax[0, col].plot(Ns, [RHH[(serie, conj, N)][4]["LR_estado_final"] for N in Ns], "--s", color=cor, ms=4, mfc="none", label=f"{rot}, state at final time")
                ax[1, col].plot(Ns, [RHH[(serie, conj, N)][4]["fracao_recuperada_t"] for N in Ns], "-o", color=cor, ms=4, label=f"{rot}, state at passage time")
                ax[1, col].plot(Ns, [RHDK[(serie, conj, N)][4]["fluxo_recuperado"] for N in Ns], "--s", color=cor, ms=4, mfc="none", label=f"{rot}, state at final time")
            for r_ in (0, 1):
                ax[r_, col].set_xscale("log", base=2)
                ax[r_, col].set_xticks([500, 1000, 2000, 4000])
                ax[r_, col].set_xticklabels(["500", "1000", "2000", "4000"])
                ax[r_, col].set_xlabel("cells")
                ax[r_, col].axhline(1.0, color="0.5", lw=0.8)
            ax[0, col].set_ylim(0.998, 1.022)
            ax[0, col].set_ylabel("law ratio, dk = 4 (deposit / Sa_RH)")
            ax[0, col].set_title(lab[conj])
            ax[1, col].axhline(0.0, color="0.5", lw=0.8)
            ax[1, col].set_ylim(-0.2, 1.1)
            ax[1, col].set_ylabel("recovered flux term, dk = 4")
            if col == 0:
                ax[0, col].legend(fontsize=7)
        SALVA(fig, "fig12_rh_instante_de_passagem.png")

    # ---- fig 13: decomposicao da deriva de T_a a frente (dk = 4) por rodada e malha (r4)
    if RHH and any(("g2", c_, 4000) in RHH for c_ in ("S0", "S1")):
        fig, ax = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True, sharey="row")
        grandezas = (("T_a", "T_a"), ("phi_a", "phi_a"), ("S_l_a", "S_l,a"), ("omega_a", "omega_a"))
        runs = (("f", "phi constant (f)", "0.55"), ("g1", "fines only (g1)", cores[1]), ("g2", "dissolution only (g2)", cores[2]), ("a", "full run", "k"))
        for r_, Nn in enumerate((1000, 4000)):
            for c_, conj in enumerate(("S0", "S1")):
                x0 = np.arange(len(grandezas))
                for j, (var, rot, cor) in enumerate(runs):
                    if (var, conj, Nn) not in RHH:
                        continue
                    dd_ = RHH[(var, conj, Nn)]["deriva_dk4"]
                    ax[r_, c_].bar(x0 + (j - 1.5) * 0.2, [100 * dd_[g_] for g_, _ in grandezas], 0.2, color=cor, label=rot)
                ax[r_, c_].set_xticks(x0)
                ax[r_, c_].set_xticklabels([n_ for _, n_ in grandezas])
                ax[r_, c_].axhline(0.0, color="0.4", lw=0.8)
                ax[r_, c_].set_title(f"{lab[conj]}, {Nn} cells")
                ax[r_, c_].set_ylabel("change from t = 3 to t = 9 (%)")
        ax[0, 0].legend(fontsize=7)
        fig.suptitle("Drift of the state ahead of the dry front (dk = 4): T_a = phi_a S_l,a omega_a; effects are not additive", fontsize=9)
        SALVA(fig, "fig13_deriva_decomposicao.png")

    # ---- fig 4: fator S0/S1
    fat = ctx["R"].get("fator_S0_S1", {})
    if fat:
        fig, a = plt.subplots(figsize=(5.5, 4))
        Ns = sorted(fat)
        a.plot(Ns, [fat[N]["fator_med"] for N in Ns], "o-", color=cores[0], label="measured plateau ratio S0/S1")
        a.plot(Ns, [fat[N]["fator_RH"] for N in Ns], "s--", color=cores[1], label="salt-RH prediction")
        a.plot(Ns, [fat[N]["razao_tetos"] for N in Ns], ":", color=cores[2], label="closed-ceiling ratio")
        a.axhline(FAT_AUDITORIA, color="k", ls="-.", label="audit factor 1.996")
        a.axhspan(0.9 * FAT_AUDITORIA, 1.1 * FAT_AUDITORIA, color="0.92")
        a.set_xscale("log")
        a.set_xlabel("number of cells")
        a.set_ylabel("Sa plateau, S0 / S1")
        a.legend(fontsize=7)
        SALVA(fig, "fig4_fator_S0_S1.png")

    # ---- fig 5: atraso cinetico
    if C:
        fig, ax = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
        for k, conj in enumerate(("S0", "S1")):
            a = ax[k]
            for q, (tau, div) in enumerate([(0.2, 5), (0.1, 5), (0.05, 5), (0.025, 5), (0.05, 10), (0.05, 20)]):
                if (conj, tau, div) not in C:
                    continue
                d = C[(conj, tau, div)]
                r, P = d["o"]["primeiro"], d["P"]
                l_cry = r["l_cry"]
                s = (r["lag_x_fim"] - P["x"]) / l_cry
                m = (s > -0.6) & (s < 4)
                a.plot(s[m], P["Sa"][m] / r["plateau"], "o-" if div == 5 else "x-", ms=3, color=cores[q], label=f"tau {tau:g}, dx = l_cry/{div}")
            a.axvline(0, color="k", lw=0.6)
            a.axhline(0.95, color="0.5", ls=":")
            a.set_xlabel("(x_dry,end - x) / l_cry,  l_cry = u tau / phi0")
            a.set_ylabel("Sa / plateau")
            a.set_title(conj)
            a.legend(fontsize=6.5)
        a = ax[2]
        for conj in ("S0", "S1"):
            xs = sorted((tau, C[(conj, tau, 5)]["o"]["primeiro"]["plateau"]) for (cj, tau, div) in C if cj == conj and div == 5)
            if xs:
                a.plot([p[0] for p in xs], [p[1] for p in xs], "o-", color=COR[conj], label=f"{conj}, dx = l_cry/5")
            if (conj, 0.05, 10) in C:
                a.plot([0.05], [C[(conj, 0.05, 10)]["o"]["primeiro"]["plateau"]], "x", ms=9, color=COR[conj], label=f"{conj}, dx = l_cry/10")
        a.set_xlabel("tau_salt")
        a.set_ylabel("Sa plateau (L = 6, t = 9)")
        a.legend(fontsize=7)
        SALVA(fig, "fig5_atraso_cinetico.png")

    # ---- fig 6: celula 0
    if D:
        fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
        a = ax[0, 0]
        for q, N in enumerate((400, 800, 1600)):
            if ("S0", N) in D:
                info, h = D[("S0", N)]
                a.plot(h["t"], h["S_l"], color=cores[q], label=f"S_l, {N} cells")
                a.plot(h["t"], h["Sa"] / (PHI0 * cst["S0"]["omega_0"]), "--", color=cores[q], label=f"Sa / (phi0 omega_0), {N}")
                a.plot(h["t"], h["cum"] / info["I0"], ":", color=cores[q], label=f"exported / I0, {N}")
        a.set_xlim(0, 3)
        a.set_xlabel("t")
        a.legend(fontsize=6)
        a.set_title("cell 0 (S0)")
        a = ax[0, 1]
        for q, N in enumerate((400, 800, 1600)):
            if ("S0", N) in D:
                info, h = D[("S0", N)]
                om_ = np.where(h["S_l"] > 0.05, h["omega"], np.nan)
                a.plot(h["t"], om_ / cst["S0"]["omega_0"], color=cores[q], label=f"{N} cells")
                if info["k_imovel"] >= 0:
                    a.plot([info["t_imovel"]], [info["omega_imovel"] / cst["S0"]["omega_0"]], "o", color=cores[q])
        a.set_xlim(0, 0.6)
        a.set_ylim(0.8, 2.0)
        a.set_xlabel("t")
        a.set_ylabel("omega / omega_0 in cell 0 (S_l > 0.05)")
        a.legend(fontsize=7)
        a = ax[1, 0]
        for conj in CONJ:
            Ns = sorted(N for (c, N) in A if c == conj)
            if Ns:
                a.plot(Ns, [A[(conj, N)]["o"]["primeiro"]["Sa0_sobre_plateau"] for N in Ns], "o-", color=COR[conj], label=f"{conj}: Sa(0) / plateau")
        a.set_xscale("log")
        a.set_xlabel("number of cells")
        a.set_ylabel("Sa(0) / plateau")
        a.legend(fontsize=7)
        a = ax[1, 1]
        for conj in CONJ:
            for N, mk in ((500, "-"), (2000, "--")):
                if (conj, N) in A:
                    P = A[(conj, N)]["P"]
                    m = P["x"] < 1.5
                    a.plot(P["x"][m], P["Sa"][m] / A[(conj, N)]["o"]["primeiro"]["plateau"], mk, color=COR[conj], label=f"{conj}, {N} cells")
        a.set_xlabel("x (dimensionless)")
        a.set_ylabel("Sa / plateau near the inlet")
        a.legend(fontsize=6.5)
        SALVA(fig, "fig6_celula0.png")
    E = ctx.get("E", {})
    if E:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
        for k, conj in enumerate(("S0", "S1")):
            if conj not in E:
                continue
            for q, dx in enumerate(sorted({l["dx"] for l in E[conj]["linhas"]}, reverse=True)):
                ls = sorted((l for l in E[conj]["linhas"] if l["dx"] == dx), key=lambda l: l["dt"])
                ax[k].plot([l["dt"] for l in ls], [l["Sa0_final"] for l in ls], "o-", color=cores[q], label=f"dx = {dx:g} ({int(round(100 / dx))} cells in L = 100)")
            ax[k].set_xscale("log")
            ax[k].set_xlabel("fixed time step dt")
            ax[k].set_ylabel("Sa(0) after drying")
            ax[k].set_title(conj + ": cell 0 as an autonomous reactor")
            ax[k].legend(fontsize=7)
        SALVA(fig, "fig8_celula0_passo_de_tempo.png")

    # ---- fig 7: PHREEQC
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    a = ax[0]
    for rot, mk, cor in (("semCO2", "o", cores[0]), ("comCO2", "s", cores[1])):
        cs = [c_ for c_ in ph["casos"] if c_["co2"] == rot]
        a.plot([c_["S_w_ef"] for c_ in cs], [c_["S_s_max_PHREEQC"] for c_ in cs], mk + "-", color=cor, label=f"PHREEQC, {'with' if rot == 'comCO2' else 'without'} CO2")
    for conj in ("S1", "S0"):
        a.plot([S_WR], [teto[conj]], "*", ms=11, color=COR[conj], label=f"saltfines closed ceiling {conj}")
        if (conj, 2000) in A:
            a.axhline(A[(conj, 2000)]["o"]["primeiro"]["plateau"], color=COR[conj], ls="--", lw=1, label=f"plateau {conj} (2000 cells)")
    a.set_xlabel("brine fraction of the pore volume, S_w,ef")
    a.set_ylabel("S_s,max (bulk volume fraction of halite)")
    a.legend(fontsize=6.5)
    b = ax[1]
    for rot, cor in (("semCO2", cores[0]), ("comCO2", cores[1])):
        cv = [c_ for c_ in ph["convergencia"] if c_["co2"] == rot and c_["fracao_agua_restante"] < 0.5]
        b.loglog([c_["fracao_agua_restante"] for c_ in cv], [max(abs(c_["halita_sobre_n0_menos_1"]), 1e-9) for c_ in cv], "o-", color=cor,
                 label=f"PHREEQC, {'with' if rot == 'comCO2' else 'without'} CO2")
    b.axhline(5e-5, color="k", ls=":", label="5e-5")
    b.set_xlabel("remaining water / initial water (kgw)")
    b.set_ylabel("|halite / n0 - 1|")
    b.legend(fontsize=7)
    SALVA(fig, "fig7_teto_PHREEQC.png")


def tabela_md():
    """Tabela de veredito (concisa) gerada de resultados/veredito.json; as notas completas ficam no json."""
    linhas = json.load(open(os.path.join(RES, "veredito.json")))
    cab = ("| Métrica | Conjunto | Malha | Valor | Referência | Critério | Passou | Classe |\n"
           "|---|---|---|---|---|---|---|---|\n")
    corpo = []
    for l in linhas:
        pas = {True: "sim", False: "**não**", None: "registrado"}[l.get("passou")]
        crit = (l.get("criterio") or vc._fmt(l.get("tolerancia"))).replace("|", "\\|")
        corpo.append(f"| `{l['metrica']}` | {l.get('conjunto') or '-'} | {l.get('malha') or '-'} | {vc._fmt(l.get('valor'))} | "
                     f"{vc._fmt(l.get('referencia'))} | {crit} | {pas} | {l.get('classe')}{' [' + l['grupo'] + ']' if l.get('grupo') else ''} |")
    return cab + "\n".join(corpo) + "\n"


def main():
    ctx = coleta()
    ctx["R"] = veredictos(ctx)
    veredictos_celula0_dt(ctx)
    veredictos_cinetica(ctx)
    se_all = todos_salt_err()
    se_g = {k: v for k, v in se_all.items() if k.startswith(("g1_", "g2_"))}       # controles diagnosticos (r1), fora dos criterios globais
    se = {k: v for k, v in se_all.items() if k not in se_g}
    mx = max(se.values())
    pior = max(se, key=se.get)
    ctx["V"]("salt_err_max", mx, 0.0, TOL_SALT, mx <= TOL_SALT, "none" if mx <= TOL_SALT else "M", grupo="solver",
             criterio="|salt_err| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model)",
             nota=(f"maximo {mx:.2e} em {pior}; origem atribuida (por analogia com V07, onde o patch P3 mostrou que o erro e o residuo remanescente do Newton e cai com snes_rtol/snes_atol; V10 nao repetiu rodadas com o Newton apertado): tolerancia de parada do Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11), nao o esquema; classe S pela decisao D3 do autor de 13/10/2026; "
                   "salt_err e normalizado pelo inventario inicial, que no dominio truncado (L = 6) e 16.7 vezes menor; "
                   "reference_v3.json do pacote tem 1.7e-12; ver salt_err.csv"))
    fino = {k: v for k, v in se.items() if k.startswith(("a_", "b_", "d_", "f_")) and not k.startswith("a_S0_N125")}      # r3: sem os controles g (ja excluidos de se)
    mx_fino = max(fino.values())
    ctx["V"]("salt_err_max_L100", mx_fino, 0.0, TOL_SALT, mx_fino <= TOL_SALT, "none" if mx_fino <= TOL_SALT else "M",
             criterio="|salt_err| <= 1e-12 (series a, b, d, f: L = 100, N >= 400; exclui a_S0_N125 e os controles diagnosticos g1, g2)", grupo="solver",
             nota=(f"maximo {mx_fino:.2e} em {max(fino, key=fino.get)}; incluindo a_S0_N125 (125 celulas, rodada de teste) o maximo seria {se.get('a_S0_N125', float('nan')):.2e}; "
                   "origem atribuida (por analogia com V07; sem rodadas com o Newton apertado): tolerancia de parada do Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11), limitacao do solver; classe S pela decisao D3 do autor de 13/10/2026"))
    trunc_ = {k: v for k, v in se.items() if k.startswith(("c_", "trunc_"))}
    if trunc_:
        mx_t = max(trunc_.values()) * 6.0 / 100.0
        ctx["V"]("salt_err_max_truncado_normalizado_L100", mx_t, 0.0, TOL_SALT, mx_t <= TOL_SALT, "none" if mx_t <= TOL_SALT else "M",
                 criterio="|salt_err| x 6/100 <= 1e-12 (series c e trunc, dominio L = 6, erro absoluto sobre o inventario de L = 100)",
                 nota=f"maximo literal {max(trunc_.values()):.2e} em {max(trunc_, key=trunc_.get)}")
    if se_g:
        ctx["V"]("salt_err_max_controles_g", max(se_g.values()), 0.0, TOL_SALT, None, "none", grupo="solver", criterio="registrado (controles diagnosticos g1, g2; fora do criterio global)",
                 nota="; ".join(f"{k} {v:.2e}" for k, v in se_g.items()) + ". g1 (c_e = 0, finos ativos) e g2 usam parametros fora da matriz, servem so para separar o efeito de phi sobre omega; "
                      "o maior valor (g1_S0_N500) esta no piso do Newton com cortes de dt")
    grava_csv("salt_err", [{"rodada": k, "salt_err_max_abs": v} for k, v in se_all.items()])
    ctx["R"]["salt_err_max"] = {"todas": mx, "finas": mx_fino}
    # n_cuts
    cortes = {}
    for arq in sorted(glob.glob(os.path.join(SF, "*.json"))):
        j = json.load(open(arq))
        if "n_cuts" in j:
            cortes[os.path.basename(arq)[:-5]] = j["n_cuts"]
    cortes_g = {k: v for k, v in cortes.items() if k.startswith(("g1_", "g2_"))}
    cortes_m = {k: v for k, v in cortes.items() if k not in cortes_g}
    ctx["V"]("n_cuts_total", sum(cortes_m.values()), 0, 0, sum(cortes_m.values()) == 0, "none", grupo="ferramenta",
             criterio="0 cortes de dt em todas as rodadas da matriz e do controle f",
             nota=f"{len(cortes_m)} rodadas: " + ", ".join(f"{k} {v}" for k, v in cortes_m.items() if v))
    if cortes_g:
        ctx["V"]("n_cuts_controles_g", sum(cortes_g.values()), 0, None, None, "none", grupo="ferramenta", criterio="registrado (controles diagnosticos g1, g2)",
                 nota=f"{len(cortes_g)} rodadas: " + ", ".join(f"{k} {v}" for k, v in cortes_g.items()) + " (os cortes ocorrem so em g1, c_e = 0 com finos ativos)")
    ctx["R"]["n_cuts"] = cortes
    figuras(ctx)
    clean = {k: v for k, v in ctx["R"].items()}
    vc.grava(TESTE, "metricas", clean, csv=False)
    open(os.path.join(RES, "veredito.md"), "w").write(tabela_md())
    print(tabela_md())


if __name__ == "__main__":
    main()
