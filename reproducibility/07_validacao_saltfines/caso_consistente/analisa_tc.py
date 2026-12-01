# -*- coding: utf-8 -*-
"""Analise das rodadas do caso TC contra os criterios a priori de PROPOSTA.md (secao 5).

Uso (depois de roda_tc.py / lanca_tc.sh):
    PY=python3
    $PY analisa_tc.py

Entradas: resultados/<id>.json|npz; referencias do PHREEQC de V01 (ancoras.json) e V09 (analise_sf.json);
          rodadas do V12 (historico.csv) para comparar o TC-B com S0 e S2.
Saidas:   resultados/metricas_tc.json (tudo), resultados/criterios_tc.md (tabela de criterios, pt-BR).
Nenhuma simulacao aqui; definicoes das grandezas como no V09 (frente, beta_f, r_front, identidade da agua)
e no V10 (patamar, Rankine-Hugoniot do sal, teto de celula fechada).
"""
import csv
import importlib.util
import json
import os
from types import SimpleNamespace

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
RES = os.path.join(AQUI, "resultados")
PVI = 30.0                         # unidades de tempo por PVI no dominio de L = 100 (phi0 L / u)
T_AJUSTE = (90.0, 300.0)           # janela de ajuste da velocidade da frente: PVI 3 a 10

_spec = importlib.util.spec_from_file_location("v09lib", os.path.join(RAIZ, "V09_frente_seca_residual", "v09lib.py"))
V09 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V09)

ANC = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]["pitzer_150atm"]
A09 = json.load(open(os.path.join(RAIZ, "V09_frente_seca_residual", "resultados", "analise_sf.json")))["dados"]["A"]
OMEGA_CO2_PQ = ANC["omega0_cr_co2"]          # salmoura de m0 saturada em CO2, volume de cristal
C_S_CO2_PQ = ANC["c_s_cr_co2"]
MW_G, MCO2_G = 18.0153, 44.0095
RHO_RATIO = (MCO2_G / ANC["Vm_mix_m0"]) / (MW_G / ANC["V_w"])      # rho_CO2 / rho_w (V09)


def carrega(rid):
    j = json.load(open(os.path.join(RES, rid + ".json"), encoding="utf-8"))
    z = np.load(os.path.join(RES, rid + ".npz"))
    return j, {k: z[k] for k in z.files}


def existe(rid):
    return os.path.exists(os.path.join(RES, rid + ".json"))


def ajuste(t, x, t0=T_AJUSTE[0], t1=T_AJUSTE[1]):
    t, x = np.asarray(t), np.asarray(x)
    sel = (t >= t0 - 1e-9) & (t <= t1 + 1e-9) & np.isfinite(x)
    if sel.sum() < 4:
        return float("nan")
    return float(np.polyfit(t[sel], x[sel], 1)[0])


def cruza(x, s, nivel=0.30):
    """Primeiro x em que s sobe atraves de `nivel` (frente seca, como x_dry30 do V12)."""
    for i in range(len(s) - 1):
        if s[i] < nivel <= s[i + 1]:
            return float(x[i] + (nivel - s[i]) * (x[i + 1] - x[i]) / (s[i + 1] - s[i]))
    return float("nan")


def perfil(d, k):
    return {n[2:]: d[n][k] for n in d if n.startswith("p_")} | {"x": d["x"]}


def estado_a_frente(P, dk=4):
    """V10: estado `dk` celulas a frente da primeira celula com S_l >= 0,30."""
    S_l = P["S_l"]
    i = int(np.argmax(S_l >= 0.30))
    k = min(i + dk, len(S_l) - 1)
    return {n: float(P[n][k]) for n in ("x", "S_l", "Y", "A", "Sa", "phi", "psi_l", "f")} | \
        {"omega": float(P["Y"][k] / max(P["S_l"][k], 1e-3)), "dk": dk}


def metricas(rid):
    j, d = carrega(rid)
    p = SimpleNamespace(**j["params"])
    est = V09.estados(p)                                  # v_a, v_b com omega_r = omega_0 (1 - c_g) (V09)
    om_mod = p.omega_0 * (1.0 - p.c_w - p.c_g) / (1.0 - p.c_w)   # forma fechada do saltfines (V10)
    t, x, dx = d["t"], d["x"], j["dx"]
    M = dict(id=rid, N=j["N"], L=j["L"], dx=dx, dt_max=j["dt_max"], n_passos=j["n_steps"], n_cortes=j["n_cuts"],
             tempo_min=j["tempo_s"] / 60.0, its_media=j["its_media"], its_max=j["its_max"])
    # --- 3 e 6: velocidade da frente e posicao entre os limites (beta_f)
    v = {k: ajuste(t, d[k]) for k in ("x_crit1", "x_030", "x_crit2", "x_crit3")}
    M["v_pvi"] = {k: vv * PVI for k, vv in v.items()}
    M["v_a_pvi"], M["v_b_pvi"] = est["v_a"] * PVI, est["v_b"] * PVI
    M["beta_f"] = {k: (est["v_a"] - vv) / (est["v_a"] - est["v_b"]) for k, vv in v.items()}
    # velocidade local por PVI (janelas de 1 PVI), para ver se a frente ja e estacionaria
    M["v_local_pvi"] = [dict(pvi=(a + 0.5), v=ajuste(t, d["x_crit1"], a * PVI, (a + 1) * PVI) * PVI)
                        for a in range(1, 10)]
    M["x_030_final"] = float(d["x_030"][-1])
    # --- 4: CO2 por agua na frente contra a cadeia D3 do PHREEQC (V09)
    v1 = v["x_crit1"]
    Pi_sf = p.u_darcy / (p.porosidade * v1)
    Gam_sf = Pi_sf * RHO_RATIO / (p.s_wr * (1.0 - est["omega_r"] - p.c_g))
    M["Pi_sf"], M["Gamma_sf"] = Pi_sf, Gam_sf
    M["r_PV"], M["r_front"] = Pi_sf / A09["Pi_PQ"], Gam_sf / A09["Gamma_PQ"]
    v_tarde = ajuste(t, d["x_030"], 210.0, 300.0)            # S_l = 0,30, PVI 7 a 10
    M["v_030_tarde_pvi"] = v_tarde * PVI
    # --- 1: salinidade na zona bifasica (amostra final)
    k = -1
    P = perfil(d, k)
    xd = cruza(x, P["S_l"])
    bif = (x > xd + 10 * dx) & (x < min(50.0, j["L"] - 1.0)) & (P["S_l"] > 0.05) & (P["S_l"] < 0.999)
    w = P["Y"][bif] / P["S_l"][bif]
    M["omega_bif"] = dict(n=int(bif.sum()), mediana=float(np.median(w)) if w.size else float("nan"),
                          min=float(w.min()) if w.size else float("nan"), max=float(w.max()) if w.size else float("nan"),
                          previsto_modelo=om_mod, previsto_v09=est["omega_r"], phreeqc=OMEGA_CO2_PQ)
    if w.size:
        M["omega_bif"]["desvio_phreeqc"] = M["omega_bif"]["mediana"] / OMEGA_CO2_PQ - 1.0
        M["omega_bif"]["desvio_modelo"] = M["omega_bif"]["mediana"] / om_mod - 1.0
    # --- 2: salinidade no inicio da cristalizacao
    on = (d["onset_t"] > 0) & (x > 2 * dx) & (x < xd - 3 * dx)
    M["onset"] = dict(n=int(on.sum()),
                      omega_sobre_cs_mediana=float(np.median(d["onset_omega"][on] / p.c_s)) if on.any() else float("nan"),
                      omega_prev_sobre_cs_mediana=float(np.median(d["onset_omega_prev"][on] / p.c_s)) if on.any() else float("nan"),
                      c_s=p.c_s, c_s_phreeqc=C_S_CO2_PQ)
    tt = t > 30.0
    M["omega_max_sobre_cs"] = float(np.nanmax(d["omega_max_cs"][tt])) if tt.any() else float("nan")   # S_l > 1e-3
    # como na Fig. phreeqc-thermo-profiles da tese: celulas com S_l > 0,05, em todas as amostras
    sl_s, y_s = d["p_S_l"], d["p_Y"]
    m05 = sl_s > 0.05
    M["omega_max_sobre_cs_Sl005"] = float(np.max(np.where(m05, y_s / np.where(m05, sl_s, 1.0), 0.0)) / p.c_s)
    # fracao de agua evaporada no inicio da cristalizacao, celula de entrada (f* = 1 - omega_r/c_s)
    i0 = int(np.argmax(d["c0_Sa"] > 1e-10)) if (d["c0_Sa"] > 1e-10).any() else -1
    M["f_estrela"] = dict(previsto=1.0 - om_mod / p.c_s, phreeqc=1.0 - OMEGA_CO2_PQ / C_S_CO2_PQ,
                          omega_c0_no_inicio=float(d["c0_omega"][i0]) if i0 >= 0 else float("nan"),
                          t_inicio_c0=float(t[i0]) if i0 >= 0 else float("nan"))
    # --- 5: patamar de sal contra RH do V10 e teto de celula fechada
    jan = (x >= 1.0) & (x <= xd - 1.0)
    plat = float(np.median(P["Sa"][jan])) if jan.sum() >= 3 else float("nan")
    ea = estado_a_frente(P)
    v030 = v["x_030"]
    T_a = ea["phi"] * (ea["Y"] + ea["A"]) + ea["Sa"]
    F_a = p.u_darcy * ea["psi_l"] * (ea["Y"] + ea["A"])
    teto = p.porosidade * p.s_wr * p.omega_0 * (1.0 - p.c_g)
    M["patamar"] = dict(n=int(jan.sum()), Sa=plat, teto_fechado=teto, sobre_teto=plat / teto,
                        Sa_RH=T_a - F_a / v030, sobre_RH=plat / (T_a - F_a / v030), T_a=T_a, F_a=F_a,
                        fracao_fluxo=F_a / v030 / T_a, estado_a_frente=ea)
    # --- 6 (medida direta): fracao do sal que cristaliza depois de S_l = 0 = volume de CO2 que sobra no
    # poro seco (C > q), dividido pelo sal solido da zona seca. Nas rodadas do V09 (salmoura imovel) ela
    # acompanha o beta_f pela velocidade a 0,01-0,017 (validacao em PROPOSTA/analisa: ver metricas_tc.json)
    seco = P["S_l"] < 1e-6
    sal_seco = float(np.sum((P["Sa"] + P["phi"] * P["A"])[seco]) * dx)
    M["theta_vol"] = j["fantasma_int"] / sal_seco if sal_seco > 0 else float("nan")
    M["sal_zona_seca"] = sal_seco
    # --- 3 (consistencia): Rankine-Hugoniot do fluxo de CO2 com os estados medidos (V09: c_RH)
    F = P["f"] * (1.0 - P["w_g"]) + (1.0 - P["f"]) * P["chi"]
    atras = seco & (x >= 1.0) & (x <= xd - 1.0)
    adiante = (x >= xd + 5 * dx) & (x <= xd + 15 * dx)
    if atras.sum() >= 2 and adiante.sum() >= 2:
        Fb, Fa = float(np.mean(F[atras])), float(np.mean(F[adiante]))
        Cb, Ca = float(np.mean((P["phi"] * P["C"])[atras])), float(np.mean((P["phi"] * P["C"])[adiante]))
        v_C = p.u_darcy * (Fb - Fa) / (Cb - Ca)
        S_a = float(np.mean(P["S_l"][adiante]))
        f_a = float(np.mean(P["f"][adiante]))
        M["rh_co2"] = dict(v_C_pvi=v_C * PVI, c_RH=v["x_030"] / v_C - 1.0, c_RH_tarde=v_tarde / v_C - 1.0,
                           F_atras=Fb, F_adiante=Fa, phiC_atras=Cb, phiC_adiante=Ca, S_l_adiante=S_a,
                           um_menos_f_adiante=1.0 - f_a)
        # sensibilidade a janela do estado a frente: em celulas (encolhe com dx) e em intervalos fisicos fixos
        jan = {}
        for nome, a, b in (("5-15 celulas", 5 * dx, 15 * dx), ("0,5-1,5", 0.5, 1.5), ("0,2-0,6", 0.2, 0.6)):
            ad = (x >= xd + a) & (x <= xd + b)
            vc = p.u_darcy * (Fb - float(np.mean(F[ad]))) / (Cb - float(np.mean((P["phi"] * P["C"])[ad])))
            jan[nome] = dict(v_C_pvi=vc * PVI, c_RH=v["x_030"] / vc - 1.0)
        M["rh_co2"]["janelas"] = jan
        # CO2 por agua com a agua que de fato esta a frente (S_l medido, nao S_wr): a formula do V09 supoe
        # salmoura residual imovel em S_wr. Correcao A POSTERIORI (auditoria de 20/10/2026): a agua alcancada
        # pela frente, phi0 S_a v_D, menos a que sai por escoamento, u (1 - f_a), da S_eff.
        M["r_front_Sa"] = (Pi_sf * RHO_RATIO / (S_a * (1.0 - est["omega_r"] - p.c_g))) / A09["Gamma_PQ"]
        S_eff = S_a - p.u_darcy * (1.0 - f_a) / (p.porosidade * v1)
        M["S_eff"] = S_eff
        M["r_front_Seff"] = (Pi_sf * RHO_RATIO / (S_eff * (1.0 - est["omega_r"] - p.c_g))) / A09["Gamma_PQ"]
        Dc = S_eff * (1.0 - est["omega_r"] - p.c_g) + p.c_w * (1.0 - S_a)
        Ds = S_eff * (1.0 - p.c_g) + p.c_w * (1.0 - S_a)
        vc_, vs_ = p.u_darcy * p.c_w / (p.porosidade * Dc) * PVI, p.u_darcy * p.c_w / (p.porosidade * Ds) * PVI
        M["faixa_Seff_pvi"] = dict(v_sol=vs_, v_cry=vc_, posicao=(vc_ - v["x_030"] * PVI) / (vc_ - vs_))
    # --- salinidade a frente da frente, por faixas de distancia (contra omega_0 e contra a bifasica do modelo)
    sal = {}
    for a_, b_ in ((0.0, 0.5), (1.0, 2.0), (5.0, 8.0), (10.0, 20.0), (40.0, 60.0)):
        s_ = (x > xd + a_) & (x <= xd + b_) & (P["S_l"] > 0.05)
        if s_.any():
            w_ = float(np.median(P["Y"][s_] / P["S_l"][s_]))
            sal[f"{a_:g}-{b_:g}"] = dict(sobre_omega0=w_ / p.omega_0, sobre_bifasica_modelo=w_ / om_mod)
    M["salinidade_a_frente"] = sal
    # --- variacao liquida de poro contra o defeito de agua (normalizada pela agua inicial, como water_err)
    inv0 = abs(j["inv_water0"])
    D_, Sf_, Sa_ = (float(P[n].sum()) * dx for n in ("D", "Sf", "Sa"))
    M["poro"] = dict(D=D_ / inv0, Sf=Sf_ / inv0, Sa=Sa_ / inv0, liquido=(D_ - Sf_ - Sa_) / inv0)
    # --- 7 e 8: balancos e identidade da agua (V09)
    b = j["balancos_finais"]
    M["balancos"] = dict(salt_err=b["salt_err"], salt_err_in=b["salt_err_in"], fines_err=b["fines_err"],
                         water_err=b["water_err"],
                         fantasma_previsto=(j["fantasma_int"] + j["out_A"]) / abs(j["inv_water0"]))
    # --- observaveis nas amostras
    M["amostras"] = [{k2: s[k2] for k2 in ("pvi_100", "skin_k", "skin_ap", "k_glob", "RD", "RD_ap", "FD",
                                            "IP_ratio", "J", "salt_err", "water_err", "n_steps", "n_cuts")}
                     for s in j["amostras"]]
    M["final"] = M["amostras"][-1]
    return M, j, d


def pvi_em_xd(d, alvo):
    """PVI (dominio de 100) em que x_030 cruza `alvo` pela primeira vez."""
    x030, t = d["x_030"], d["t"]
    i = int(np.argmax(x030 >= alvo))
    if x030[i] < alvo:
        return float("nan")
    if i == 0:
        return float(t[0] / PVI)
    f = (alvo - x030[i - 1]) / (x030[i] - x030[i - 1])
    return float((t[i - 1] + f * (t[i] - t[i - 1])) / PVI)


def skin_em_pvi(M, pvi, chave="skin_k"):
    a = M["amostras"]
    xs = np.array([s["pvi_100"] for s in a])
    ys = np.array([s[chave] for s in a])
    return float(np.interp(pvi, xs, ys))


def v12(tag):
    """Historico de uma rodada do V12 (S0, S2, ...): pvi, skin_k, skin_ap, k_glob, x_dry30."""
    linhas = [r for r in csv.DictReader(open(os.path.join(RAIZ, "V12_ponta_a_ponta", "resultados", "historico.csv")))
              if r["tag"] == tag]
    return {k: np.array([float(r[k]) for r in linhas]) for k in ("pvi", "skin_k", "skin_ap", "k_glob", "x_dry30", "J")}


def main():
    out = {"referencias": dict(omega_co2_phreeqc=OMEGA_CO2_PQ, c_s_co2_phreeqc=C_S_CO2_PQ, Pi_PQ=A09["Pi_PQ"],
                               Gamma_PQ=A09["Gamma_PQ"], rho_ratio=RHO_RATIO)}
    for rid in ("TC-A", "TC-B", "TC-A_L12_N120_dt0.02", "TC-A_L12_N240_dt0.02", "TC-A_L12_N120_dt0.01",
                "TC-A_L12_N240_dt0.01", "TC-A_L12_N480_dt0.005", "TC-B_V12B_N800", "TC-B_V12L_N400"):
        if existe(rid):
            M, j, d = metricas(rid)
            if rid.startswith("TC-B"):
                M["pvi_xd"] = {str(a): pvi_em_xd(d, a) for a in (1.0, 2.0, 2.5)}
                M["skin_xd"] = {str(a): skin_em_pvi(M, M["pvi_xd"][str(a)]) for a in (1.0, 2.0, 2.5)
                                if np.isfinite(M["pvi_xd"][str(a)])}
            out[rid] = M
    # identidade de truncamento: TC-A (L = 100) contra TC-A_L12_N120_dt0.02 em [0, 12]
    if existe("TC-A") and existe("TC-A_L12_N120_dt0.02"):
        ja, da = carrega("TC-A")
        jb, db = carrega("TC-A_L12_N120_dt0.02")
        n = min(len(da["t"]), len(db["t"]))
        dentro = da["x"] < 12.0
        out["truncamento"] = dict(
            mesmos_passos=bool(ja["n_steps"] == jb["n_steps"]), n_passos=(ja["n_steps"], jb["n_steps"]),
            max_dif_t=float(np.max(np.abs(da["t"][:n] - db["t"][:n]))),
            max_dif_x030=float(np.max(np.abs(da["x_030"][:n] - db["x_030"][:n]))),
            max_dif_S_l_final=float(np.max(np.abs(da["p_S_l"][-1][dentro] - db["p_S_l"][-1]))),
            max_dif_Sa_final=float(np.max(np.abs(da["p_Sa"][-1][dentro] - db["p_Sa"][-1]))))
    # comparacao com o V12 (S0 e S2 longos, 400 celulas; S0 no protocolo do caso base, 800 celulas)
    comp = {}
    for tag in ("L_S0_N400", "L_S2_N400", "B_S0", "B_S2", "B_S3"):
        h = v12(tag)
        if h["pvi"].size:
            comp[tag] = dict(pvi_final=float(h["pvi"][-1]), skin_final=float(h["skin_k"][-1]),
                             skin_035=float(np.interp(0.35, h["pvi"], h["skin_k"])),
                             skin_ap_035=float(np.interp(0.35, h["pvi"], h["skin_ap"])))
            if tag.startswith("L_"):
                for a in (1.0, 2.0, 2.5):
                    xd = h["x_dry30"]
                    i = int(np.argmax(xd >= a)) if (xd >= a).any() else -1
                    if i > 0:
                        f = (a - xd[i - 1]) / (xd[i] - xd[i - 1])
                        pv = h["pvi"][i - 1] + f * (h["pvi"][i] - h["pvi"][i - 1])
                        comp[tag][f"pvi_xd{a:g}"] = float(pv)
                        comp[tag][f"skin_xd{a:g}"] = float(np.interp(pv, h["pvi"], h["skin_k"]))
    out["v12"] = comp
    json.dump(out, open(os.path.join(RES, "metricas_tc.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False,
              default=float)
    escreve_md(out)
    return out


def escreve_md(o):
    """Tabela de criterios como fixados ANTES das rodadas (PROPOSTA.md, secao 5), com as leituras a posteriori
    separadas. Versao revista depois das duas auditorias independentes de 20/10/2026."""
    L = ["# Caso TC: criterios a priori (PROPOSTA.md, secao 5) contra as rodadas", ""]
    ref = [k for k in o if k.startswith("TC-A_L12")]
    if "TC-A" in o:
        a = o["TC-A"]
        ob, on, pl, bl, rh = a["omega_bif"], a["onset"], a["patamar"], a["balancos"], a.get("rh_co2", {})
        teta_ref = {k: o[k]["theta_vol"] for k in ref if o[k]["dx"] < 0.1 - 1e-12}
        teta_max = max(teta_ref.values()) if teta_ref else float("nan")
        fx = a.get("faixa_Seff_pvi", {})
        jan = rh.get("janelas", {})
        linhas = [
            ("1", "omega = Y/S_l na zona bifasica", f"PHREEQC {ob['phreeqc']:.6f}",
             f"{ob['mediana']:.6f} ({100 * ob['desvio_phreeqc']:+.4f} %; forma fechada do modelo a {abs(ob['desvio_modelo']):.1e})",
             "0,1 %", abs(ob["desvio_phreeqc"]) <= 1e-3),
            ("2", "omega/c_s no passo em que a celula comeca a cristalizar", "1",
             f"{on['omega_sobre_cs_mediana']:.5f} (passo anterior {on['omega_prev_sobre_cs_mediana']:.5f})",
             "0,1 %", abs(on["omega_sobre_cs_mediana"] - 1) <= 1e-3),
            ("3", "v_D (S_l = 0,30), PVI 3 a 10, na faixa do V09", f"[{a['v_b_pvi']:.4f}; {a['v_a_pvi']:.4f}]",
             f"{a['v_pvi']['x_030']:.4f}", "na faixa", a["v_b_pvi"] <= a["v_pvi"]["x_030"] <= a["v_a_pvi"]),
            ("3b", "v_D contra RH do CO2 com os estados medidos (5-15 celulas)", f"{rh.get('v_C_pvi', float('nan')):.4f}",
             f"{100 * rh.get('c_RH', float('nan')):+.3f} % (janelas fixas 0,5-1,5: {100 * jan.get('0,5-1,5', {}).get('c_RH', float('nan')):+.3f} %; "
             f"0,2-0,6: {100 * jan.get('0,2-0,6', {}).get('c_RH', float('nan')):+.3f} %)", "1e-3", abs(rh.get("c_RH", 1)) <= 1e-3),
            ("4", "CO2 por agua na frente, agua em S_wr (como no V09)", "cadeia do V09 (9750,8 mol/kgw)",
             f"{100 * (a['r_front'] - 1):+.2f} % (a posteriori, com a agua medida liquida da drenagem: {100 * (a.get('r_front_Seff', float('nan')) - 1):+.2f} %)",
             "2 %", abs(a["r_front"] - 1) <= 0.02),
            ("5", "patamar de sal contra a RH do V10 (estado medido)", f"perto do teto {pl['teto_fechado']:.6f}; RH {pl['Sa_RH']:.6f}",
             f"{pl['Sa']:.6f} ({100 * (pl['sobre_RH'] - 1):+.2f} % da RH; {100 * (pl['sobre_teto'] - 1):+.2f} % do teto)", "2 %",
             abs(pl["sobre_RH"] - 1) <= 0.02),
            ("6", "sal cristalizado depois de S_l = 0, theta_V, com dx e dt refinados", "<= 0,05",
             f"malha padrao {a['theta_vol']:.4f}; refinadas ate {teta_max:.4f}", "0,05", teta_max <= 0.05),
            ("7", "defeito de agua", "<= 1e-3", f"{bl['water_err']:.3e} (volume de CO2 em excesso {bl['fantasma_previsto']:.3e})",
             "1e-3", abs(bl["water_err"]) <= 1e-3),
            ("8", "balanco de sal", "<= 1e-10", f"{bl['salt_err']:.3e}", "1e-10", abs(bl["salt_err"]) <= 1e-10),
        ]
        dv = dp = 0.0
        if ref:
            b = o.get("TC-A_L12_N120_dt0.02")
            for k in ref:
                if b and k != "TC-A_L12_N120_dt0.02" and o[k]["dt_max"] >= 0.01 - 1e-12:
                    dv = max(dv, abs(o[k]["v_pvi"]["x_030"] / b["v_pvi"]["x_030"] - 1))
                    dp = max(dp, abs(o[k]["patamar"]["Sa"] / b["patamar"]["Sa"] - 1))
            linhas.append(("9", "refino de v_D e do patamar (dx e dt pela metade)", "<= 2 %",
                           f"{100 * dv:.2f} % e {100 * dp:.2f} %", "2 %", dv <= 0.02 and dp <= 0.02))
        L += ["## TC-A (L = 100, 1000 celulas, 10 PVI)", "",
              "| # | Grandeza | Previsto | Medido | Criterio | Atende |", "|---|---|---|---|---|---|"]
        L += [f"| {n} | {g} | {pv} | {m} | {c} | {'sim' if ok else 'nao'} |" for n, g, pv, m, c, ok in linhas]
        L += ["", f"Atendem como escrito: {sum(1 for *_, ok in linhas if ok)} de {len(linhas)}.", "",
              f"Faixa de velocidade com a agua medida a frente, liquida da drenagem (1 - f = "
              f"{rh.get('um_menos_f_adiante', float('nan')):.2e}, S_eff = {a.get('S_eff', float('nan')):.4f}): "
              f"[{fx.get('v_sol', float('nan')):.4f}; {fx.get('v_cry', float('nan')):.4f}], posicao de v_D "
              f"{fx.get('posicao', float('nan')):.3f}.", ""]
    if ref:
        L += ["## Refino no dominio truncado L' = 12", "",
              "| rodada | dx | dt_max | dt/dx | v_D (S_l = 0,30) | theta_V | patamar/RH | inicio: omega/c_s (anterior / no passo) | RH 5-15 cel. | RH 0,5-1,5 | RH 0,2-0,6 | min |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for k in ref:
            r = o[k]
            jr = r.get("rh_co2", {}).get("janelas", {})
            L.append(f"| {k} | {r['dx']:g} | {r['dt_max']:g} | {r['dt_max'] / r['dx']:.2g} | {r['v_pvi']['x_030']:.5f} | "
                     f"{r['theta_vol']:.4f} | {r['patamar']['sobre_RH']:.4f} | {r['onset']['omega_prev_sobre_cs_mediana']:.5f} / "
                     f"{r['onset']['omega_sobre_cs_mediana']:.5f} | {100 * jr.get('5-15 celulas', {}).get('c_RH', float('nan')):+.3f} % | "
                     f"{100 * jr.get('0,5-1,5', {}).get('c_RH', float('nan')):+.3f} % | {100 * jr.get('0,2-0,6', {}).get('c_RH', float('nan')):+.3f} % | "
                     f"{r['tempo_min']:.1f} |")
        L.append("")
    if "truncamento" in o:
        tr = o["truncamento"]
        L += [f"Identidade de truncamento (TC-A contra L' = 12, mesma dx e dt): mesmos passos = {tr['mesmos_passos']}, "
              f"max |dx_030| = {tr['max_dif_x030']:.2e}, max |dS_l| final = {tr['max_dif_S_l_final']:.2e}, "
              f"max |dSa| final = {tr['max_dif_Sa_final']:.2e}.", ""]
    for k in ("TC-B", "TC-B_V12B_N800", "TC-B_V12L_N400"):
        if k in o:
            r = o[k]
            f = r["final"]
            L += [f"## {k}", "",
                  f"PVI {f['pvi_100']:.3g}: skin_k {f['skin_k']:.4f}, skin_ap {f['skin_ap']:.4f}, k_glob {f['k_glob']:.5f}, "
                  f"RD {f['RD']:.4f}, RD_ap {f['RD_ap']:.4f}, FD {f['FD']:.4f}, IP/IP0 {f['IP_ratio']:.4f}; salt_err {f['salt_err']:.2e}, "
                  f"water_err {f['water_err']:.3e}; x_030 final {r['x_030_final']:.4f}; {r['n_passos']} passos, "
                  f"{r['n_cortes']} cortes, {r['tempo_min']:.1f} min.", ""]
            if "poro" in r:
                po = r["poro"]
                L += [f"Variacao de poro sobre a agua inicial: D {100 * po['D']:+.2f} %, finos retidos {100 * po['Sf']:.2f} %, "
                      f"sal retido {100 * po['Sa']:.2f} %, liquida {100 * po['liquido']:+.2f} % (water_err {100 * f['water_err']:+.2f} %).", ""]
            if r.get("salinidade_a_frente"):
                L += ["Salinidade a frente (omega/omega_0; contra a bifasica do modelo): " + "; ".join(
                    f"x_D+{faixa}: {v['sobre_omega0']:.4f} / {v['sobre_bifasica_modelo']:.4f}"
                    for faixa, v in r["salinidade_a_frente"].items()), ""]
            if "pvi_xd" in r:
                L += ["PVI e skin em x_D = 1, 2, 2,5: " + "; ".join(
                    f"x_D = {a}: PVI {r['pvi_xd'][a]:.3f}, skin {r['skin_xd'].get(a, float('nan')):.3f}" for a in r["pvi_xd"]), ""]
    if o.get("v12"):
        L += ["## Referencias do V12", ""] + [f"- {k}: {v}" for k, v in o["v12"].items()] + [""]
    open(os.path.join(RES, "criterios_tc.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")


if __name__ == "__main__":
    o = main()
    print(open(os.path.join(RES, "criterios_tc.md"), encoding="utf-8").read())
