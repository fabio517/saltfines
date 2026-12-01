# -*- coding: utf-8 -*-
"""Comparacao com um simulador independente (MRST) e efeito da pressao capilar (versao 0.4, 2026-11-20; refeito depois da
auditoria notas/16_auditoria_v04.md: varredura em Ca com a curva capilar adimensional fixa e teste de malha por Ca).

Le os resultados de hidro-geo-quim/CCS_Injetividade/10_verificacao_mrst/resultados (R10; so leitura; ver o LEIA-ME.md
daquela pasta) e grava resultados/mrst.json, que gera_numeros.py transforma em macros e tabelas do suplemento.

  termo.json                 c_w e demais grandezas de Spycher e Pruess (2005) como implementado no MRST (co2lab-mit)
  compara_linear.json        nucleo CO2-agua em dominio linear: MRST (lin_N*) contra o saltfines (vAGUA) e a forma analitica
  compara_radial.json        anel radial com sal (malha uniforme em ln r): MRST (rad_*) contra o saltfines (vGSAL*)
  <familia>_<Ca>.mat         rodadas com pressao capilar (bo_cap.m), lidas aqui com volumes porosos explicitos:
                               base  caso base do artigo, so sal, 10 VP (e 1 e 4 VP para a evolucao e as sensibilidades)
                               km    cenario da Tabela 2 de Kelly e Mathias (2018), 5 VP
                               ot    o mesmo com o conjunto Otway da Tabela 4 deles (as permeabilidades relativas do caso base)
                               vk    o mesmo com o conjunto Viking no. 1
  base_*_N2000.mat           teste de malha: 2000 celulas contra 1000, ate 1,5 VP (compara_cap_malha.json, de
                             compara_cap_malha.py, e usado so para conferir as razoes de skin calculadas aqui)
  km2018_digitalizado.json   curvas das Figs. 6 e 7 de Kelly e Mathias, extraidas do tracado vetorial do PDF (km2018_vetor.py)

Nas rodadas com pressao capilar, cada Ca escala juntas a pressao de entrada e a de secagem de Webb (psi_d = P_cd/P_c0 fixo,
caso_cap.m): a curva adimensional e a mesma, o que equivale a mudar a vazao por metro na mesma rocha. As rodadas da primeira
varredura (P_cd = 1e9 Pa fixo) estao em resultados/pcd_fixo/ e nao sao lidas aqui. Malha: 1000 celulas uniformes em ln r entre
0,1 e 1000 m (500 no anel de 0,1 a 10 m; primeira celula de 0,93 mm); "1o mm" = primeira celula dessa malha e "1o cm" = as
dez primeiras (ate 9,6 mm), as mesmas regioes nas malhas de 2000 celulas (duas e vinte celulas, aninhadas).

compara_cap.json nao e usado: ele guarda a ultima chamada de compara_cap.py, com o volume poroso daquela chamada. As
definicoes de C30 sao as de compara_cap.py: "local" = mediana de sigma_s/phi_0 nas celulas secas da metade externa (em ln r)
da regiao seca; "acumulado" = sal solido total / volume poroso das celulas secas.

Uso: OMP_NUM_THREADS=1 python3 mrst.py
"""
import json
import math

import numpy as np
import scipy.io as sio

import comum_an as ca

R10 = ca.R10
PVI_BASE, PVI_KM, PVI_SENS, PVI_CEDO = 10.0, 5.0, 4.0, 1.0
CA_BASE = ("inf", "2p35", "1", "0p5", "0p3", "0p2")
CA_KM = {"km": ("inf", "1p7", "0p5", "0p3"), "ot": ("inf", "2p35", "1", "0p5", "0p3"), "vk": ("inf", "1", "0p5")}   # 0,2 (km, ot) e 0,3 (vk) nao convergem
CA_MALHA = ("inf", "2p35", "1", "0p5", "0p3")                    # rodadas base_<Ca>_N2000, ate 1,5 VP
PVI_MALHA = (0.5, 1.0, 1.5)
R_1MM, R_1CM = 0.1 * 1e4 ** (1 / 1000), 0.1 * 1e4 ** (10 / 1000)   # bordas 1 e 10 da malha de 1000 celulas (0,1 a 1000 m)
num = lambda s: math.inf if s == "inf" else float(s.replace("p", "."))
le = lambda n: json.load(open(R10 / n, encoding="utf-8"))

# Kelly e Mathias (2018), Tabela 4 (p. 418): kr10 (CO2), S2c (salmoura), n1 (CO2), n2 (salmoura); kr20 = 1 e S1c = 0
TAB4 = {"Cardium no. 1": (0.526, 0.197, 1.7, 1.3), "Basal Cambrian": (0.545, 0.294, 5.0, 1.8), "Otway": (0.332, 0.558, 3.2, 2.9),
        "Viking no. 1": (0.659, 0.437, 6.5, 2.5), "Paaratte": (0.328, 0.389, 3.0, 4.6), "Tuscaloosa": (0.077, 0.703, 3.2, 4.7)}
# curva digitalizada da Fig. 7 que traz cada rotulo impresso
CURVA = {"Cardium no. 1": "fig7 azul (legenda: Cardium no. 1)", "Basal Cambrian": "fig7 verde (legenda: Basal Cambrian)",
         "Otway": "fig7 vermelha (legenda: Otway)", "Viking no. 1": "fig7 ciano (legenda: Viking no. 1)",
         "Paaratte": "fig7 magenta (legenda: Paaratte)", "Tuscaloosa": "fig7 oliva (legenda: Tuscaloosa)"}
FIG6 = "fig6 vermelha, envoltoria superior (150 ppt, 1000 m)"     # nome da chave; o conteudo e a curva continua (vetorial)


def cap(nome, pvi):
    """Uma rodada de bo_cap.m num volume poroso dado (a amostra tem de existir: erro se nao existir)."""
    o = sio.loadmat(R10 / f"{nome}.mat", squeeze_me=True, struct_as_record=False)
    i = int(np.argmin(np.abs(o["pvi"] - pvi)))
    assert abs(o["pvi"][i] - pvi) < 1e-6, (nome, pvi, o["pvi"][i])
    h, P = o["hist"], o["P"]
    j = int(np.argmin(np.abs(h[:, 0] - pvi)))
    assert abs(h[j, 0] - pvi) < 1e-6, (nome, pvi, h[j, 0])
    r, Sl, sig = o["r"], o["S_l"][i], o["sigma_s"][i]
    phi0, rw, rref, Lx = float(P.porosidade), float(P.r_w), float(P.r_ref), float(P.domain_length)
    seco = Sl < 1e-9
    k = int(np.argmax(~seco)) if (~seco).any() else len(r)
    ext = seco & (np.log(r / rw) > 0.5 * math.log(max(r[max(k - 1, 0)], rw * 1.0001) / rw))
    re_, Vb = np.asarray(o["r_bordas"]), np.asarray(o["Vb"])

    def ate(rlim):
        """Fracao do poro ocupada por sal entre o poco e rlim (celulas inteiras; rlim tem de ser uma borda da malha)."""
        n = int(np.argmin(np.abs(re_ - rlim)))
        assert abs(re_[n] - rlim) < 1e-9 * rlim, (nome, rlim, re_[n])
        return float(np.sum(sig[:n] * Vb[:n]) / (phi0 * np.sum(Vb[:n])))
    return {"Ca": float(P.Ca), "Pc0_kPa": float(P.Pc0) / 1e3, "Pcd_Pa": float(P.Pcd), "r_ext": float(P.r_ext), "celulas": int(o["N"]),
            "pvi": float(pvi), "x_D": float(h[j, 7]), "r_D": math.sqrt(rw ** 2 + (rref ** 2 - rw ** 2) * h[j, 7] / Lx),
            "C30_local": float(np.median(sig[ext]) / phi0) if ext.sum() > 3 else float("nan"),
            "C30_acumulado": float(h[j, 9] / max(h[j, 10], 1e-300)), "sigma_max_sobre_phi": float(sig.max() / phi0),
            "sal_primeira_celula": float(sig[0] / phi0), "largura_primeira_celula_mm": float(1e3 * (re_[1] - re_[0])),
            "sal_1mm": ate(R_1MM), "sal_1cm": ate(R_1CM),
            "s": float(h[j, 3]), "s_ap_pressao": float(h[j, 4]), "s_ap_sem_dano": float(h[j, 6]),
            "_P": P, "_o": o, "_i": i}


def relativo(q, ref):
    q = dict(q)
    q["C30_local_sobre_inf"] = q["C30_local"] / ref["C30_local"]
    q["C30_acum_sobre_inf"] = q["C30_acumulado"] / ref["C30_acumulado"]
    q["r_D_sobre_inf"] = q["r_D"] / ref["r_D"]
    q["s_sobre_inf"] = q["s"] / ref["s"] if ref["s"] > 0 else float("nan")
    return q


def limpa(q):
    return {k: v for k, v in q.items() if not k.startswith("_")}


def balanco_frente(kr10, S2c, n1, n2, P, omega0):
    """C30 sem pressao capilar pelo balanco da frente de evaporacao (tangente; compara_radial.tangente com theta = 1, com a
    salmoura ainda movel a frente): fracao do volume poroso ocupada pelo sal na regiao seca, no cenario de Kelly e Mathias.
    omega0: volume de sal por volume de salmoura sem CO2 (convencao do artigo, Tabela 2)."""
    cw, cg = float(P.c_w), float(P.c_g)
    om = omega0 * (1 - cw - cg) / (1 - cw)                          # sal por volume de salmoura saturada de CO2
    Sl = np.linspace(S2c * 1.0001, 0.9999, 400001)
    Se = np.clip((1 - Sl) / (1 - S2c), 0, 1)
    krg, krw = kr10 * Se ** n1, (1 - Se) ** n2
    f = (krg / float(P.visc_gas)) / (krg / float(P.visc_gas) + krw / float(P.visc_water))
    F = f * (1 - cw) + (1 - f) * cg
    v = (1 - F) / (Sl * (1 - cg - om) + (1 - Sl) * cw)
    i = int(np.argmin(v))
    return float(om * (Sl[i] - (1 - f[i]) / v[i])), float(Sl[i])


def cruza(ca_, y, alvo):
    """Numero capilar em que a razao y(Ca) cruza 'alvo', por interpolacao linear em ln Ca entre os pontos vizinhos."""
    ordem = np.argsort(ca_)[::-1]                                 # de Ca alto para baixo
    c, z = np.asarray(ca_)[ordem], np.asarray(y)[ordem]
    for a in range(len(c) - 1):
        if (z[a] - alvo) * (z[a + 1] - alvo) <= 0:
            t = (alvo - z[a]) / (z[a + 1] - z[a])
            return float(math.exp(math.log(c[a]) + t * (math.log(c[a + 1]) - math.log(c[a]))))
    raise ValueError(alvo)


def main():
    out = {"origem": str(R10), "pvi": {"base": PVI_BASE, "km": PVI_KM, "sensibilidades": PVI_SENS}}
    # ---------------------------------------------------------------- termodinamica
    T = le("termo.json")
    ph, sp = T["phreeqc"], T["TCB_saltVar1"]                       # saltVar = 1: efeito do sal sobre a agua no gas
    out["termo"] = {"phreeqc": {k: ph[k] for k in ("y_H2O", "Vm_gas", "c_w", "m_CO2")},
                    "mrst_spycher_pruess": {k: sp[k] for k in ("y_H2O", "Vm_gas", "c_w", "m_CO2")},
                    "razao_c_w": sp["c_w"] / ph["c_w"],
                    # saltVar = 1: sal totalmente ionizado na correcao da fracao molar do sal pelo CO2 dissolvido (a opcao usada);
                    # saltVar = 0: sem essa correcao (pvtBrineWithCO2BlackOil, co2lab-mit). Vm_gas e o do CO2 puro (44,0095/rho).
                    "razao_c_w_saltVar0": T["TCB_saltVar0"]["c_w"] / ph["c_w"], "c_w_saltVar0": T["TCB_saltVar0"]["c_w"]}
    # ---------------------------------------------------------------- dominio linear, nucleo CO2-agua
    L = le("compara_linear.json")
    out["linear"] = {"analitico": L["analitico_omega0"], "saltfines": L["saltfines_vAGUA"], "mrst": L["mrst_lin_N1000"],
                     "mrst_N500": L["mrst_lin_N500"], "mrst_N2000": L["mrst_lin_N2000"],
                     "max_dif_S_l": L["diferenca_S_l_N1000"]["max_em_todas_as_amostras"]}
    # ---------------------------------------------------------------- anel radial com sal
    R = le("compara_radial.json")
    m, s = R["mrst_rad_t1_N1000"], R["saltfines_vGSAL"]
    rad = {"analitico": R["analitico"], "mrst": m, "saltfines": s, "mrst_agua": R["mrst_rad_agua_N1000"], "mrst_krg": R["mrst_rad_krg_N1000"],
           "saltfines_krg": R["saltfines_vGSAL_krg_estendido"], "saltfines_agua": R["saltfines_vGAGUA"],
           "mrst_N500": R["mrst_rad_t1_N500"], "mrst_N2000": R["mrst_rad_t1_N2000"],
           "saltfines_N500": R["saltfines_vGSAL500"], "saltfines_N2000": R["saltfines_vGSAL2000"],
           "artigo_vG500": R["saltfines_vG500_caso_base_do_artigo"], "artigo_vG1000": R["saltfines_vG1000_caso_base_do_artigo"],
           "artigo_vG2000": R["saltfines_vG2000_caso_base_do_artigo"]}
    rad["peso_do_dano_mrst"] = m["dano_em_s_ap_pressao"] / m["s"]
    rad["peso_do_dano_krg_mrst"] = R["mrst_rad_krg_N1000"]["dano_em_s_ap_pressao"] / R["mrst_rad_krg_N1000"]["s"]
    rad["peso_do_dano_saltfines"] = s["dano_em_s_ap"] / s["s"]
    rad["dif_s_entre_codigos_pct"] = 100 * abs(m["s"] / s["s"] - 1)
    rad["dif_s_ap_entre_codigos_pct"] = 100 * abs(m["s_ap_pressao"] / s["s_ap"] - 1)
    rad["dif_v_D_entre_codigos_pct"] = 100 * abs(s["v_D_7a10"] / m["v_D_7a10"] - 1)
    rad["aumento_queda_de_pressao_pelo_sal_pct"] = 100 * (m["dp_poco_bar"] / R["mrst_rad_agua_N1000"]["dp_poco_bar"] - 1)
    out["radial"] = rad
    # ---------------------------------------------------------------- caso base com pressao capilar
    ref = cap("base_inf", PVI_BASE)
    base = {}
    for c in CA_BASE:
        base[c] = limpa(relativo(cap(f"base_{c}", PVI_BASE), ref))
    P = cap("base_2p35", PVI_BASE)["_P"]
    cas = [base[c]["Ca"] for c in CA_BASE[1:-1]]                   # 0,2 fica de fora: entupimento da face do poco
    rs = [base[c]["s_sobre_inf"] for c in CA_BASE[1:-1]]
    # metade do aumento do skin no primeiro centimetro: integral de (k0/k - 1) d ln r, com e sem pressao capilar
    q2, q0 = cap("base_2p35", PVI_BASE), cap("base_inf", PVI_BASE)
    o2, o0 = q2["_o"], q0["_o"]
    assert np.allclose(o2["r_bordas"], o0["r_bordas"])
    re_ = o2["r_bordas"]
    dl, rc = np.log(re_[1:] / re_[:-1]), o2["r"]
    dentro = rc < float(P.r_ref)
    kk = lambda sig: ca.kc(float(P.porosidade) - sig, {"porosidade": float(P.porosidade), "phi_min_ratio": float(P.phi_min_ratio),
                                                       "n_kc": float(P.n_kc)}) / (1 + float(P.beta_s) * sig)
    ds = ((1 / kk(o2["sigma_s"][q2["_i"]]) - 1) - (1 / kk(o0["sigma_s"][q0["_i"]]) - 1)) * dl
    assert abs(ds[dentro].sum() - (q2["s"] - q0["s"])) < 1e-6 * max(1, q2["s"])
    # Ca = 0,2: uma so rodada (1000 celulas; a de 2000 nao converge): onde a porosidade fica abaixo do piso phi_min da lei de
    # permeabilidade (Tabela S1), k/k0 fica no valor do piso; parcela do skin que vem dessas celulas
    q02 = cap("base_0p2", PVI_BASE)
    o02, sg02 = q02["_o"], q02["_o"]["sigma_s"][q02["_i"]]
    re02 = o02["r_bordas"]; dl02 = np.log(re02[1:] / re02[:-1]); rc02 = o02["r"]
    phi0_, pmin = float(P.porosidade), float(P.phi_min_ratio) * float(P.porosidade)
    k02 = kk(sg02)
    piso = (phi0_ - sg02) < pmin
    dentro02 = rc02 < float(P.r_ref)
    piso_ca02 = {"celulas_no_piso": int(piso.sum()), "r_max_no_piso_m": float(re02[1:][piso].max()) if piso.any() else 0.0,
                 "k_k0_min": float(k02.min()), "phi_min_sobre_phi0": float(P.phi_min_ratio),
                 "s": float(((1 / k02 - 1) * dl02)[dentro02].sum()),
                 "s_das_celulas_no_piso": float(((1 / k02 - 1) * dl02)[dentro02 & piso].sum())}
    assert abs(piso_ca02["s"] - q02["s"]) < 1e-6 * q02["s"], (piso_ca02["s"], q02["s"])
    piso_ca02["fracao_do_skin_no_piso"] = piso_ca02["s_das_celulas_no_piso"] / piso_ca02["s"]
    evol = {}
    for t in (PVI_CEDO, PVI_SENS, PVI_BASE):
        evol[f"{t:g}"] = cap("base_2p35", t)["s"] / cap("base_inf", t)["s"]
    rs4 = cap("base_inf", PVI_SENS)
    sens = {"fronteira_100m": limpa(relativo(cap("base_2p35_r100", PVI_SENS), rs4)),
            "Pcd_1e8": limpa(relativo(cap("base_2p35_pcd8", PVI_SENS), rs4)),
            "referencia_Ca2p35": limpa(relativo(cap("base_2p35", PVI_SENS), rs4))}
    sens["dif_s_fronteira_pct"] = 100 * abs(sens["fronteira_100m"]["s"] / sens["referencia_Ca2p35"]["s"] - 1)
    # teste de malha: 2000 contra 1000 celulas em 0,5, 1 e 1,5 VP, por Ca
    M = le("compara_cap_malha.json")
    malha = {}
    for c in CA_MALHA:
        lin = []
        for t_ in PVI_MALHA:
            a1, a2 = cap(f"base_{c}", t_), cap(f"base_{c}_N2000", t_)
            b1, b2 = cap("base_inf", t_), cap("base_inf_N2000", t_)
            e = {"pvi": t_, "s_sobre_inf_N1000": a1["s"] / b1["s"], "s_sobre_inf_N2000": a2["s"] / b2["s"],
                 "patamar_N1000": a1["C30_local"], "patamar_N2000": a2["C30_local"], "r_D_N1000": a1["r_D"], "r_D_N2000": a2["r_D"],
                 "sal_1mm_N1000": a1["sal_1mm"], "sal_1mm_N2000": a2["sal_1mm"], "sal_1cm_N1000": a1["sal_1cm"], "sal_1cm_N2000": a2["sal_1cm"],
                 "sal_primeira_celula_N1000": a1["sal_primeira_celula"], "sal_primeira_celula_N2000": a2["sal_primeira_celula"],
                 "largura_primeira_celula_mm_N1000": a1["largura_primeira_celula_mm"], "largura_primeira_celula_mm_N2000": a2["largura_primeira_celula_mm"]}
            if c != "inf":                                           # confere contra compara_cap_malha.py
                v = M[f"pvi_{t_}_Ca_{c}"]
                assert abs(v["s_sobre_inf_N1000"] - e["s_sobre_inf_N1000"]) < 1e-9 and abs(v["s_sobre_inf_N2000"] - e["s_sobre_inf_N2000"]) < 1e-9, (c, t_)
            lin.append(e)
        d = lambda k: max(100 * abs(x[k + "_N2000"] / x[k + "_N1000"] - 1) for x in lin)
        malha[c] = {"amostras": lin, "dif_max_pct": {k: d(k) for k in ("s_sobre_inf", "patamar", "r_D", "sal_1mm", "sal_1cm")},
                    "dif_s_sinal_pct": [100 * (x["s_sobre_inf_N2000"] / x["s_sobre_inf_N1000"] - 1) for x in lin]}
    dmalha = {c: malha[c]["dif_max_pct"]["s_sobre_inf"] for c in CA_MALHA if c != "inf"}
    dvol = {k: max(malha[c]["dif_max_pct"][k] for c in CA_MALHA) for k in ("patamar", "r_D", "sal_1mm", "sal_1cm")}
    out["capilar_base"] = {
        "Ca": float(P.Ca), "Pc0_kPa": float(P.Pc0) / 1e3, "k0_m2": float(P.k0), "k0_mD": float(P.k0) / 9.869233e-16,
        "Pcd_Pa": float(P.Pcd), "r_ext_m": float(P.r_ext), "celulas": base["2p35"]["celulas"], "m_vg": float(P.m_vg),
        "rodadas": base, "evolucao_s_sobre_inf_Ca2p35": evol,
        "Ca_correcao_5pct": cruza(cas, rs, 1.05), "Ca_correcao_10pct": cruza(cas, rs, 1.10),
        "espessura_Ca_1_m": 50.0 * float(P.Ca) / 1.0, "espessura_Ca_0p5_m": 50.0 * float(P.Ca) / 0.5,
        "fracao_do_aumento_do_skin_no_primeiro_cm": float(ds[rc < float(P.r_w) + 0.01].sum() / ds[dentro].sum()),
        "psi_d": float(P.Pcd) / float(P.Pc0), "piso_Ca_0p2": piso_ca02,
        "sensibilidades_pvi4": sens, "malha": malha, "malha_dif_razao_s_pct_por_Ca": dmalha, "malha_dif_max_volumetricas_pct": dvol}
    # ---------------------------------------------------------------- conferencia contra Kelly e Mathias
    D = le("km2018_digitalizado.json")
    km = {}
    for fam, cs in CA_KM.items():
        r0 = cap(f"{fam}_inf", PVI_KM)
        km[fam] = {c: limpa(relativo(cap(f"{fam}_{c}", PVI_KM), r0)) for c in cs}
    Pk = cap("ot_inf", PVI_KM)["_P"]
    Pv = cap("vk_inf", PVI_KM)["_P"]
    assert (round(float(Pk.krg_max), 3), float(Pk.s_wr), float(Pk.n_g), float(Pk.n_w)) == TAB4["Otway"]
    assert (float(Pv.krg_max), float(Pv.s_wr), float(Pv.n_g), float(Pv.n_w)) == TAB4["Viking no. 1"]
    # sigma_32 = 0,075 (Tabela 3 deles) e, pela Eq. 2.58 (p. 409), sal por volume de salmoura antes da injecao, sem CO2:
    # Vs = sigma_32 Ve/(1 - sigma_32). As rodadas do MRST (caso_cap.m) usaram omega_0 = 0,075/(1 - c_12), cerca de 4 % mais sal;
    # isso nao afeta as razoes (cada rodada e dividida pela sua, sem pressao capilar), so os patamares absolutos.
    sig32 = float(Pk.omega_0) * (1 - float(Pk.c_g))
    assert abs(sig32 - 0.075) < 1e-12, sig32
    bal = {}
    for nome, par in TAB4.items():
        c30, Sl = balanco_frente(*par, Pk, sig32)
        pat = D[CURVA[nome]]["patamar"]
        bal[nome] = {"C30_balanco": c30, "S_l_frente": Sl, "patamar_curva_com_o_rotulo": pat, "razao_rotulo_impresso": pat / c30,
                     "C30_balanco_salinidade_das_rodadas": balanco_frente(*par, Pk, float(Pk.omega_0))[0]}
    bal["Otway"]["razao_rotulos_trocados"] = D[CURVA["Viking no. 1"]]["patamar"] / bal["Otway"]["C30_balanco"]
    bal["Viking no. 1"]["razao_rotulos_trocados"] = D[CURVA["Otway"]]["patamar"] / bal["Viking no. 1"]["C30_balanco"]
    outras = [bal[n]["razao_rotulo_impresso"] for n in TAB4 if n not in ("Otway", "Viking no. 1")]
    # comparacao ponto a ponto, com os rotulos trocados (conjunto Otway <-> curva rotulada "Viking no. 1")
    # dente de serra da razao acumulada (sal total / volume poroso seco) entre 3 e 5 VP, nas tres rodadas sem pressao capilar:
    # amplitude de pico a pico, relativa; o volume poroso seco salta a cada celula que seca
    dente = 0.0
    for fam in CA_KM:
        h = cap(f"{fam}_inf", PVI_KM)["_o"]["hist"]
        m_ = (h[:, 0] > 3.0) & (h[:, 0] <= PVI_KM + 1e-9)
        c_ = h[m_, 9] / h[m_, 10]
        dente = max(dente, 100 * (c_.max() / c_.min() - 1))
    # curva comparada (rotulos trocados) e curva com o rotulo impresso do proprio conjunto
    pares = {"km": (FIG6, None), "ot": (CURVA["Viking no. 1"], CURVA["Otway"]), "vk": (CURVA["Otway"], CURVA["Viking no. 1"])}

    def na_curva(curva, Ca):
        if curva is None:
            return None
        tab = D[curva]["razao"]
        k_ = next((k for k in tab if abs(float(k) - Ca) < 1e-9), None)
        return None if k_ is None else tab[k_]
    pontos = []
    for fam, (curva, impressa) in pares.items():
        for c in CA_KM[fam][1:]:
            lido = na_curva(curva, num(c))
            # medida: patamar local (mediana de sigma_s/phi_0 na metade externa, em ln r, da regiao seca), a mesma da Tabela S7.
            # A razao acumulada (sal total / volume poroso seco) tem um dente de serra de ~1% (o volume poroso seco salta ~2% a
            # cada celula que seca) e inclui o excesso junto ao poco, que a solucao de similaridade deles nao tem; fica no json.
            mr = km[fam][c]["C30_local_sobre_inf"]
            pontos.append({"familia": fam, "Ca": num(c), "mrst": mr, "mrst_acumulado": km[fam][c]["C30_acum_sobre_inf"], "km": lido,
                           "desvio_pct": None if lido is None else 100 * (mr / lido - 1),
                           "km_curva_com_o_rotulo_impresso": na_curva(impressa, num(c))})
    alto = [abs(q["desvio_pct"]) for q in pontos if q["km"] is not None and q["Ca"] >= 0.5]
    baixo = [-q["desvio_pct"] for q in pontos if q["km"] is not None and q["Ca"] < 0.5]
    out["kelly_mathias"] = {
        "rodadas": km, "pontos": pontos, "balanco_sem_pressao_capilar": bal,
        "razao_outras_quatro_min": min(outras), "razao_outras_quatro_max": max(outras),
        "desvio_max_Ca_ge_0p5_pct": max(alto), "desvio_abaixo_Ca_lt_0p5_min_pct": min(baixo), "desvio_abaixo_Ca_lt_0p5_max_pct": max(baixo),
        "Ca_do_dobro_conjunto_Otway": D[CURVA["Viking no. 1"]]["Ca_do_dobro"], "Ca_do_dobro_conjunto_Viking": D[CURVA["Otway"]]["Ca_do_dobro"],
        "razao_conjunto_Otway_na_curva": D[CURVA["Viking no. 1"]]["razao"], "razao_conjunto_Viking_na_curva": D[CURVA["Otway"]]["razao"],
        "C30_mrst_sem_pc": {"Otway": km["ot"]["inf"]["C30_local"], "Viking no. 1": km["vk"]["inf"]["C30_local"],
                            "Tabela 2": km["km"]["inf"]["C30_local"]},
        "medida_da_conferencia": "C30_local_sobre_inf (patamar local, como na Tabela S7)",
        "dente_de_serra_C30_acumulado_pct": dente,
        "sigma_32": sig32, "omega_0_das_rodadas": float(Pk.omega_0),
        "aumento_do_balanco_com_a_salinidade_das_rodadas_pct": 100 * (bal["Otway"]["C30_balanco_salinidade_das_rodadas"] / bal["Otway"]["C30_balanco"] - 1)}
    ca.grava("mrst.json", out)
    # resumo
    cb = out["capilar_base"]
    print("c_w MRST %.6f (x%.3f)" % (sp["c_w"], out["termo"]["razao_c_w"]))
    print("radial: v_D %.5f / %.5f / %.5f; s %.4f / %.4f; s_ap %.4f / %.4f; pesos %.3f %.3f" % (
        m["v_D_7a10"], s["v_D_7a10"], R["analitico"]["theta1"]["v_D"], m["s"], s["s"], m["s_ap_pressao"], s["s_ap"],
        rad["peso_do_dano_mrst"], rad["peso_do_dano_krg_mrst"]))
    for c in CA_BASE:
        q = base[c]
        print(f"base Ca {q['Ca']:5g}: r_D {q['r_D']:.3f} ({q['r_D_sobre_inf']:.3f}) C30loc/inf {q['C30_local_sobre_inf']:.3f} 1mm {q['sal_1mm']:.3f} "
              f"1cm {q['sal_1cm']:.3f} s {q['s']:.4f} ({q['s_sobre_inf']:.4f}) s_ap {q['s_ap_pressao']:.3f}")
    print("Ca 5%% %.3f, 10%% %.3f; H(Ca=1) %.1f m, H(0,5) %.1f m; 1o cm %.2f; Webb %.4f vs %.4f; fronteira %.2e%%; psi_d %.0f" % (
        cb["Ca_correcao_5pct"], cb["Ca_correcao_10pct"], cb["espessura_Ca_1_m"], cb["espessura_Ca_0p5_m"],
        cb["fracao_do_aumento_do_skin_no_primeiro_cm"], sens["Pcd_1e8"]["s_sobre_inf"], sens["referencia_Ca2p35"]["s_sobre_inf"],
        sens["dif_s_fronteira_pct"], cb["psi_d"]))
    for c in CA_MALHA:
        x = malha[c]
        print(f"malha Ca {c:5s}: dif max {{{', '.join(f'{k} {v:.2f}%' for k, v in x['dif_max_pct'].items())}}}; "
              f"s/inf 1000 {[round(e['s_sobre_inf_N1000'], 3) for e in x['amostras']]} 2000 {[round(e['s_sobre_inf_N2000'], 3) for e in x['amostras']]}; "
              f"1a celula {round(x['amostras'][-1]['sal_primeira_celula_N1000'], 3)} / {round(x['amostras'][-1]['sal_primeira_celula_N2000'], 3)}")
    for q in pontos:
        print("KM", q)
    for n, b in bal.items():
        print(f"{n:15s} balanco {b['C30_balanco']:.4f} patamar {b['patamar_curva_com_o_rotulo']:.4f} razao {b['razao_rotulo_impresso']:.3f}"
              + (f" trocado {b['razao_rotulos_trocados']:.3f}" if "razao_rotulos_trocados" in b else ""))


if __name__ == "__main__":
    main()
