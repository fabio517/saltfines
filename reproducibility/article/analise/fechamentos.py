# -*- coding: utf-8 -*-
"""Reanalise do coeficiente de dano do sal pedida pelos revisores cegos (rodada 1): estatistica declarada, ajuste aos
dois plugues, estado limpo como referencia, formas alternativas do fechamento e base de comparacao com a literatura.

Tudo e pos-processamento: dados de 08_ajuste_experimental/dados/*.json (cada valor com tabela e pagina), campos da
rodada central de Rostami (run_R_central) e o ajuste ja publicado (ajuste.json), que e reproduzido por assercao.

Verossimilhanca: cada razao k_pos/k_pre de plugue e lognormal com desvio relativo sqrt(0,04^2 + 0,04^2) = 5,66 %
(4 % por medida, um desvio padrao; Rostami et al. 2025, p. 4398). O composto e derivado dos dois plugues (media
harmonica ponderada pelo comprimento); seu desvio sai por Monte Carlo com erros independentes nas quatro medidas.

Saida: resultados/fechamentos.json.  Uso: python3 fechamentos.py
"""
import math
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import chi2 as qui2, norm
import comum_an as ca

D8 = ca.CCS / "08_ajuste_experimental/dados"
le = lambda f: ca.json.load(open(f, encoding="utf-8"))
AJ = le(ca.R08 / "ajuste.json")
E1 = le(D8 / "rostami2025_exp1.json")
BA = le(D8 / "bacci2011b.json")
# Bacci et al. (2011), Table 2 (p. 4454): reducoes de permeabilidade com as duas casas da tabela. O JSON da pasta 08 traz
# uma casa, truncada (30,7; 59,7; 66,9; 86,2); auditoria da versao final, item 7.
for c_, v_ in zip(BA["ciclos"], (30.72, 59.77, 66.97, 86.25)):
    assert 0 <= v_ - c_["red_k_pct"] < 0.1, (c_, v_)
    c_["red_k_pct"] = v_
RNG = np.random.default_rng(20261119)
RHO_HAL = 2.165
SIG1 = 0.04                                  # precisao do permeametro, 1 dp, por medida
SIGR = math.hypot(SIG1, SIG1)                # razao de duas medidas
V = lambda d: d["valor"]


def kc(phi, phi0, n=3.0):
    return (phi / phi0) ** n * ((1 - phi0) / (1 - phi)) ** 2


def k_fech(sig, phi0, beta, n=3.0):
    return kc(phi0 - sig, phi0, n) / (1 + beta * sig)


# ============================================================ 1. Rostami ====
ent, sai, comp = (E1["plugues"][k] for k in ("entrada_C10", "saida_C13", "composto"))
fe = V(ent["L_mm"]) / (V(ent["L_mm"]) + V(sai["L_mm"]))
serie = lambda k1, k2: 1.0 / (fe / k1 + (1 - fe) / k2)
med = {"k_ent": V(ent["k_pos"]) / V(ent["k_pre"]), "k_sai": V(sai["k_pos"]) / V(sai["k_pre"])}
med["k_comp"] = serie(V(ent["k_pos"]), V(sai["k_pos"])) / serie(V(ent["k_pre"]), V(sai["k_pre"]))
med["k_comp_tabela_aritmetica"] = V(comp["k_pos"]) / V(comp["k_pre"])
# estado limpo como referencia (Tab. 7): o que o sal tira, sem o que a limpeza nao devolveu
med["k_ent_ref_limpo"] = V(ent["k_pos"]) / V(ent["k_pos_limpeza"])
med["k_sai_ref_limpo"] = V(sai["k_pos"]) / V(sai["k_pos_limpeza"])
med["k_comp_ref_limpo"] = serie(V(ent["k_pos"]), V(sai["k_pos"])) / serie(V(ent["k_pos_limpeza"]), V(sai["k_pos_limpeza"]))
med["k_limpo_sobre_inicial_ent"] = V(ent["k_pos_limpeza"]) / V(ent["k_pre"])
med["k_limpo_sobre_inicial_sai"] = V(sai["k_pos_limpeza"]) / V(sai["k_pre"])
assert abs(med["k_comp"] - 0.7769) < 5e-4 and abs(med["k_comp"] - AJ["rostami"]["medido"]["k_comp"]) < 1e-12
# desvio do composto com erros independentes nas quatro medidas
N = 200000
z = RNG.normal(0, SIG1, (4, N))
kc_mc = serie(V(ent["k_pos"]) * np.exp(z[0]), V(sai["k_pos"]) * np.exp(z[1])) / serie(V(ent["k_pre"]) * np.exp(z[2]), V(sai["k_pre"]) * np.exp(z[3]))
sig_comp_indep = float(np.std(np.log(kc_mc)))
sig = {"plugue_rel": SIGR, "composto_rel_correlacionado": SIGR, "composto_rel_independente": sig_comp_indep,
       "composto_abs_correlacionado": SIGR * med["k_comp"], "composto_abs_independente": sig_comp_indep * med["k_comp"]}

# campos da rodada central, com a correcao de estufa (o sal ainda dissolvido deposita onde esta)
d = np.load(ca.R08 / "run_R_central.npz")
jr = le(ca.R08 / "run_R_central.json")
p = jr["params"]
pv = jr["pvis"][-1]
f = {k: d[f"{k}_{pv}"] for k in ("x", "Sa", "Sf", "D", "phi", "S_l", "Y", "A")}
ss = f["Sa"] + f["phi"] * (f["Y"] + f["A"])
m_e = f["x"] < fe * p["domain_length"]
harm = lambda k, m=None: float(len(k if m is None else k[m]) / np.sum(1.0 / (k if m is None else k[m])))
phi0 = p["porosidade"]


def k_mod(beta, n=3.0):
    kk = kc(np.maximum(phi0 + f["D"] - ss - f["Sf"], p["phi_min_ratio"] * phi0), phi0, n) / (1 + beta * ss)
    return harm(kk, m_e), harm(kk, ~m_e), harm(kk)


b_pub = brentq(lambda b: k_mod(b)[2] - med["k_comp"], 0, 1e4)
assert abs(b_pub - AJ["beta_a"]["valor"]) < 1e-6, (b_pub, AJ["beta_a"]["valor"])
ke0, ks0, kc0 = k_mod(0.0)
ros = {"medido": med, "desvios": sig, "beta_s_publicado": b_pub, "so_kozeny_carman": {"k_ent": ke0, "k_sai": ks0, "k_comp": kc0},
       "sigma_s_modelo": {"ent": float(ss[m_e].mean()), "sai": float(ss[~m_e].mean()), "comp": float(ss.mean())}}
# (a) hipotese nula beta_s = 0 no composto, com os dois desvios
for nome, s in (("correlacionado", SIGR), ("independente", sig_comp_indep)):
    zz = (math.log(kc0) - math.log(med["k_comp"])) / s
    ros[f"nulo_composto_{nome}"] = {"z": zz, "p_bilateral": 2 * (1 - norm.cdf(abs(zz))), "p_unilateral": 1 - norm.cdf(zz)}
# (b) os dois plugues como dados, sigma_s do modelo: um parametro, dois dados
q2 = lambda b: ((math.log(k_mod(b)[0]) - math.log(med["k_ent"])) / SIGR) ** 2 + ((math.log(k_mod(b)[1]) - math.log(med["k_sai"])) / SIGR) ** 2
r = minimize_scalar(q2, bounds=(0, 200), method="bounded")
ros["dois_plugues_sigma_modelo"] = {"beta_s": float(r.x), "chi2_min": float(r.fun), "gl": 1, "p": float(1 - qui2.cdf(r.fun, 1)),
                                    "chi2_em_beta_publicado": q2(b_pub), "p_em_beta_publicado_2gl": float(1 - qui2.cdf(q2(b_pub), 2)),
                                    "k_ent": k_mod(r.x)[0], "k_sai": k_mod(r.x)[1],
                                    "residuo_ent_dp": (math.log(k_mod(b_pub)[0]) - math.log(med["k_ent"])) / SIGR,
                                    "residuo_sai_dp": (math.log(k_mod(b_pub)[1]) - math.log(med["k_sai"])) / SIGR}
lo = brentq(lambda b: q2(b) - (r.fun + 3.841), 0, r.x) if q2(0.0) > r.fun + 3.841 else 0.0
hi = brentq(lambda b: q2(b) - (r.fun + 3.841), r.x, 500)
ros["dois_plugues_sigma_modelo"]["intervalo_95_perfil"] = [lo, hi]
# (c) fechamento direto com o sigma_s medido em cada plugue (perda de porosidade), sem simulacao
sm = {k: (V(pl["phi_pre"]) - V(pl["phi_pos"])) / 100.0 for k, pl in (("ent", ent), ("sai", sai), ("comp", comp))}
phm = {k: V(pl["phi_pre"]) / 100.0 for k, pl in (("ent", ent), ("sai", sai), ("comp", comp))}
imp = {k: (kc(phm[k] - sm[k], phm[k]) / med[f"k_{k}"] - 1) / sm[k] for k in ("ent", "sai", "comp")}
q2m = lambda b: sum(((math.log(k_fech(sm[k], phm[k], b)) - math.log(med[f"k_{k}"])) / SIGR) ** 2 for k in ("ent", "sai"))
rm = minimize_scalar(q2m, bounds=(-20, 200), method="bounded")
ros["fechamento_direto_sigma_medido"] = {"sigma_s_medido": sm, "beta_s_implicito": imp, "ajuste_conjunto_beta_s": float(rm.x),
                                         "chi2_min": float(rm.fun), "p_1gl": float(1 - qui2.cdf(rm.fun, 1)),
                                         "so_KC": {k: kc(phm[k] - sm[k], phm[k]) for k in sm}}
# (d) referencia no estado limpo
ros["referencia_estado_limpo"] = {"beta_s_composto": brentq(lambda b: k_mod(b)[2] - med["k_comp_ref_limpo"], 0, 1e4),
                                  "z_nulo_correlacionado": (math.log(kc0) - math.log(med["k_comp_ref_limpo"])) / SIGR}
# (e) expoente de Kozeny-Carman que dispensa o bloqueio, e beta_s por expoente
ros["n_que_zera_beta_s"] = brentq(lambda n: k_mod(0.0, n)[2] - med["k_comp"], 1.0, 20.0)
ros["beta_s_por_n"] = {str(n): brentq(lambda b: k_mod(b, n)[2] - med["k_comp"], 0, 1e4) for n in (2.0, 3.0, 4.0, 5.0)}
# (f) envelope estrutural das estimativas ja publicadas no LEIAME (secoes 6.3 e 6.4) mais as novas
alt = AJ["rostami"]["alternativas"]
sen = AJ["rostami"]["sensibilidade"]
est = {"central": b_pub, "n_2": alt["n_kc_2"]["beta_a"], "n_4": alt["n_kc_4"]["beta_a"], "S_wr_0418": sen["R_swr418"]["beta_a"],
       "S_wr_0544": sen["R_swr544"]["beta_a"], "so_NaCl": sen["R_soNaCl"]["beta_a"], "dphi_medido_composto": imp["comp"],
       "referencia_limpa": ros["referencia_estado_limpo"]["beta_s_composto"], "dois_plugues": float(r.x)}
ros["estimativas_estruturais"] = est
ros["envelope_estrutural"] = [min(est.values()), max(est.values())]
# coeficiente agrupado sem Kozeny-Carman, k0/k = 1 + B sigma_s (base: volume de halita por volume total)
ros["coeficiente_agrupado"] = {"comp_sigma_modelo": (1 / med["k_comp"] - 1) / float(ss.mean()), "comp_sigma_medido": (1 / med["k_comp"] - 1) / sm["comp"],
                               "ent_sigma_medido": (1 / med["k_ent"] - 1) / sm["ent"], "sai_sigma_medido": (1 / med["k_sai"] - 1) / sm["sai"]}

# ============================================================== 2. Bacci ====
phi0b = V(BA["phi0_pct"]) / 100.0
cic = BA["ciclos"]
sb = np.array([phi0b * c["red_phi_pct"] / 100.0 for c in cic])            # sigma_s = perda de porosidade (colunas de %)
kb = np.array([1 - c["red_k_pct"] / 100.0 for c in cic])
# leitura alternativa: valores absolutos da tabela onde divergem das porcentagens
sb_abs = np.array([phi0b - c["phi_pct"] / 100.0 for c in cic])
kb_abs = np.array([c["k_mD"] / V(BA["k0_mD"]) for c in cic])
rms = lambda mod, kk: float(np.sqrt(np.mean((mod - kk) ** 2)))


def vp(sig, phi0, phir, gam):
    """Verma e Pruess (1988), tubos em serie: theta = (1 - S_s - phi_r)/(1 - phi_r), S_s = sigma/phi0 (saturacao de solido)."""
    S = sig / phi0
    th = np.clip((1 - S - phir) / (1 - phir), 0.0, 1.0)
    om = 1 + (1 / gam) / (1 / phir - 1)
    return th ** 2 * (1 - gam + gam / om ** 2) / (1 - gam + gam * (th / (th + om - 1)) ** 2)


def ajusta(sig, kk):
    o = {}
    b = minimize_scalar(lambda b: rms(k_fech(sig, phi0b, b), kk), bounds=(0, 500), method="bounded")
    o["KC_n3_mais_beta"] = {"beta_s": float(b.x), "rms": float(b.fun), "parametros": 1,
                            "beta_s_por_ciclo": [float((kc(phi0b - s, phi0b) / k - 1) / s) for s, k in zip(sig, kk)]}
    for bb in (0.0, b_pub, 1000.0):
        o[f"KC_n3_beta_{bb:.4g}"] = {"rms": rms(k_fech(sig, phi0b, bb), kk), "modelo": k_fech(sig, phi0b, bb).tolist()}
    n = minimize_scalar(lambda n: rms(k_fech(sig, phi0b, 0.0, n), kk), bounds=(1, 30), method="bounded")
    o["KC_n_livre"] = {"n": float(n.x), "rms": float(n.fun), "parametros": 1}
    m = minimize_scalar(lambda m: rms(((phi0b - sig) / phi0b) ** m, kk), bounds=(1, 30), method="bounded")
    o["lei_de_potencia"] = {"expoente": float(m.x), "rms": float(m.fun), "parametros": 1}
    g = minimize_scalar(lambda B: rms(1 / (1 + B * sig), kk), bounds=(0, 1000), method="bounded")
    o["agrupado_sem_KC"] = {"B": float(g.x), "rms": float(g.fun), "parametros": 1, "B_por_ciclo": [float((1 / k - 1) / s) for s, k in zip(sig, kk)]}
    melhor = None
    for x0 in ((0.6, 0.5), (0.5, 0.2), (0.7, 0.8), (0.3, 0.5), (0.8, 0.3), (0.9, 0.5), (0.2, 0.9)):
        v = minimize(lambda q: rms(vp(sig, phi0b, q[0], q[1]), kk), x0, method="L-BFGS-B",
                     bounds=((1e-3, 0.999), (1e-3, 1.0)))
        if melhor is None or v.fun < melhor.fun:
            melhor = v
    o["verma_pruess"] = {"phi_r": float(melhor.x[0]), "Gamma": float(melhor.x[1]), "rms": float(melhor.fun), "parametros": 2}
    # com os parametros de Pruess e Muller (2009, p. 3): Gamma = 0,8 e phi_r = 0,9
    o["verma_pruess_PM2009"] = {"phi_r": 0.9, "Gamma": 0.8, "rms": rms(vp(sig, phi0b, 0.9, 0.8), kk), "modelo": vp(sig, phi0b, 0.9, 0.8).tolist(), "parametros": 0}
    return o


bac = {"phi0": phi0b, "sigma_s": sb.tolist(), "k_k0": kb.tolist(), "colunas_de_porcentagem": ajusta(sb, kb),
       "valores_absolutos_da_tabela": {"sigma_s": sb_abs.tolist(), "k_k0": kb_abs.tolist(), **ajusta(sb_abs, kb_abs)}}
a0 = bac["colunas_de_porcentagem"]
assert abs(a0["KC_n3_mais_beta"]["beta_s"] - 15.1) < 0.1 and abs(a0[f"KC_n3_beta_{b_pub:.4g}"]["rms"] - 0.054) < 1e-3
assert abs(a0["KC_n3_beta_0"]["rms"] - 0.163) < 1e-3 and abs(a0["KC_n3_beta_1000"]["rms"] - 0.403) < 1e-3
# o que cada fechamento ajustado a Bacci preve para o composto de Rostami (sigma_s medido e do modelo)
prev = {}
for rot, s_ in (("sigma_medido", sm["comp"]), ("sigma_modelo", float(ss.mean()))):
    ph = phm["comp"] if rot == "sigma_medido" else phi0
    prev[rot] = {"KC_n3_mais_beta": float(k_fech(s_, ph, a0["KC_n3_mais_beta"]["beta_s"])),
                 "KC_n_livre": float(k_fech(s_, ph, 0.0, a0["KC_n_livre"]["n"])),
                 "lei_de_potencia": float(((ph - s_) / ph) ** a0["lei_de_potencia"]["expoente"]),
                 "agrupado_sem_KC": float(1 / (1 + a0["agrupado_sem_KC"]["B"] * s_)),
                 "verma_pruess": float(vp(np.array([s_]), ph, a0["verma_pruess"]["phi_r"], a0["verma_pruess"]["Gamma"])[0]),
                 "verma_pruess_PM2009": float(vp(np.array([s_]), ph, 0.9, 0.8)[0]),
                 "medido": med["k_comp"]}
bac["previsao_para_o_composto_de_Rostami"] = prev
# previsao EM SERIE: cada plugue com a sua porosidade e a sua perda de porosidade medidas; depois a media harmonica
# ponderada pelo comprimento (parecer C, rodada 2: a previsao com a perda composta nao e a dos plugues em serie)
def em_serie(fun):
    ke, ks = fun(sm["ent"], phm["ent"]), fun(sm["sai"], phm["sai"])
    return {"ent": float(ke), "sai": float(ks), "serie": float(serie(ke, ks))}
vpf = a0["verma_pruess"]
ps = {"KC_n3": em_serie(lambda s_, ph: k_fech(s_, ph, 0.0)),
      "KC_n3_mais_beta": em_serie(lambda s_, ph: k_fech(s_, ph, a0["KC_n3_mais_beta"]["beta_s"])),
      "KC_n_livre": em_serie(lambda s_, ph: k_fech(s_, ph, 0.0, a0["KC_n_livre"]["n"])),
      "lei_de_potencia": em_serie(lambda s_, ph: ((ph - s_) / ph) ** a0["lei_de_potencia"]["expoente"]),
      "agrupado_sem_KC": em_serie(lambda s_, ph: 1 / (1 + a0["agrupado_sem_KC"]["B"] * s_)),
      "verma_pruess": em_serie(lambda s_, ph: vp(np.array([s_]), ph, vpf["phi_r"], vpf["Gamma"])[0]),
      "verma_pruess_PM2009": em_serie(lambda s_, ph: vp(np.array([s_]), ph, 0.9, 0.8)[0])}
for k_, q_ in ps.items():
    q_["desvios_abaixo_do_medido"] = (med["k_comp"] - q_["serie"]) / (SIGR * med["k_comp"])
bac["previsao_em_serie_para_Rostami"] = ps
# Peysson et al. (2014): coeficiente agrupado no arenito de deposito homogeneo (Moliere), com um ponto de porosidade
bac["peysson_moliere_agrupado"] = [(1 / 0.375 - 1) / 0.0103, (1 / 0.50 - 1) / 0.0103]

# ============================== 3. medidas do sal e incerteza do porosimetro (parecer E, rodada 2) ====
# As Tabelas 5 e 7 da fonte dao, para cada plugue, volume total, volume de poros e massa seca antes, depois do ensaio
# (com o sal) e depois da limpeza. Dai saem sete medidas do sal retido, todas como fracao do volume total inicial.
VOL = le(ca.AQUI / "dados/rostami2025_volumes.json")


def medidas_do_sal(v):
    vb = v["Vb_pre"]
    sol = lambda a: v[f"Vb_{a}"] - v[f"Vp_{a}"]
    return {"perda_de_porosidade": (v["phi_pre"] - v["phi_pos"]) / 100.0,
            "perda_de_volume_de_poros": (v["Vp_pre"] - v["Vp_pos"]) / vb,
            "ganho_de_volume_de_solidos": (sol("pos") - sol("pre")) / vb,
            "solidos_removidos_na_limpeza": (sol("pos") - sol("limpo")) / vb,
            "poros_devolvidos_pela_limpeza": (v["Vp_limpo"] - v["Vp_pos"]) / vb,
            "ganho_de_massa_como_halita": (v["m_pos"] - v["m_pre"]) / RHO_HAL / vb,
            "massa_removida_na_limpeza_como_halita": (v["m_pos"] - v["m_limpo"]) / RHO_HAL / vb}


ms = {}
for rot, nome in (("ent", "entrada_C10"), ("sai", "saida_C13")):
    v = VOL[nome]
    assert abs(v["k_pos"] / v["k_pre"] - med[f"k_{rot}"]) < 1e-12 and abs(v["phi_pre"] / 100 - phm[rot]) < 1e-12
    sg = medidas_do_sal(v)
    ph0, phl = v["phi_pre"] / 100.0, v["phi_limpo"] / 100.0
    ms[rot] = {"sigma_s": sg,
               "beta_s_ref_inicial": {k: (kc(ph0 - s, ph0) / (v["k_pos"] / v["k_pre"]) - 1) / s for k, s in sg.items()},
               "beta_s_ref_limpo": {k: (kc(phl - s, phl) / (v["k_pos"] / v["k_limpo"]) - 1) / s for k, s in sg.items()},
               "massa_ganha_g": v["m_pos"] - v["m_pre"], "massa_removida_g": v["m_pos"] - v["m_limpo"],
               "densidade_do_removido": (v["m_pos"] - v["m_limpo"]) / ((v["Vb_pos"] - v["Vp_pos"]) - (v["Vb_limpo"] - v["Vp_limpo"])),
               "perda_de_k": 1 - v["k_pos"] / v["k_pre"], "variacao_do_volume_total": v["Vb_pos"] - v["Vb_pre"],
               "Sw_controle": v["Sw_controle"] / 100.0}
    assert abs(sg["perda_de_porosidade"] - sm[rot]) < 1e-12 and abs(ms[rot]["beta_s_ref_inicial"]["perda_de_porosidade"] - imp[rot]) < 1e-9
ms["razao_ent_sobre_sai"] = {k: ms["ent"]["sigma_s"][k] / ms["sai"]["sigma_s"][k] for k in ms["ent"]["sigma_s"]}
ms["faixa_beta_ent"] = [min(ms["ent"]["beta_s_ref_inicial"].values()), max(ms["ent"]["beta_s_ref_inicial"].values())]
ms["faixa_beta_sai"] = [min(ms["sai"]["beta_s_ref_inicial"].values()), max(ms["sai"]["beta_s_ref_inicial"].values())]
ms["faixa_sigma_ent"] = [min(ms["ent"]["sigma_s"].values()), max(ms["ent"]["sigma_s"].values())]
ms["faixa_sigma_sai"] = [min(ms["sai"]["sigma_s"].values()), max(ms["sai"]["sigma_s"].values())]
ms["dano_por_unidade_de_massa_ent_sobre_sai"] = (ms["ent"]["perda_de_k"] / ms["ent"]["massa_ganha_g"]) / (ms["sai"]["perda_de_k"] / ms["sai"]["massa_ganha_g"])
ms["sal_in_situ_sai_sobre_ent_pelo_controle"] = ms["sai"]["Sw_controle"] / ms["ent"]["Sw_controle"]
ros["medidas_do_sal"] = ms

# Incerteza do porosimetro (1 % relativo por medida, 1 dp; p. 4398) propagada ao beta_s implicito da perda de porosidade,
# junto com a do permeametro (4 % por medida). Monte Carlo com as quatro medidas de cada plugue independentes.
NM = 400000
SIGPHI = float(V(E1["condicoes"]["precisao_porosimetro_rel"]))
assert SIGPHI == 0.01 and float(V(E1["condicoes"]["precisao_permeametro_rel"])) == SIG1
mc, am_ = {}, {}
for rot, nome in (("ent", "entrada_C10"), ("sai", "saida_C13")):
    v = VOL[nome]
    f0 = v["phi_pre"] / 100 * (1 + SIGPHI * RNG.normal(size=NM))
    f1 = v["phi_pos"] / 100 * (1 + SIGPHI * RNG.normal(size=NM))
    kr = v["k_pos"] / v["k_pre"] * np.exp(SIG1 * RNG.normal(size=NM) - SIG1 * RNG.normal(size=NM))
    s_ = f0 - f1
    b_ = (kc(f1, f0) / kr - 1) / s_
    ok = s_ > 0.25 * (v["phi_pre"] - v["phi_pos"]) / 100          # descarta perdas de porosidade quase nulas (beta diverge)
    am_[rot] = (b_, ok)
    mc[rot] = {"dp_da_perda_de_porosidade": float(np.std(s_)), "dp_relativo_da_perda": float(np.std(s_) / np.mean(s_)),
               "beta_mediana": float(np.median(b_[ok])), "beta_p16": float(np.percentile(b_[ok], 16)), "beta_p84": float(np.percentile(b_[ok], 84)),
               "beta_p2_5": float(np.percentile(b_[ok], 2.5)), "beta_p97_5": float(np.percentile(b_[ok], 97.5)),
               "prob_beta_negativo": float(np.mean(b_[ok] < 0)), "fracao_descartada": float(1 - ok.mean())}
    # desvio por propagacao linear (o que o parecer E calculou): d beta / d sigma e d beta / d ln k no ponto central
    s0, p0_, k0_ = sm[rot], phm[rot], med[f"k_{rot}"]
    fb = lambda s, lk: (kc(p0_ - s, p0_) / math.exp(lk) - 1) / s
    dbs = (fb(s0 * 1.001, math.log(k0_)) - fb(s0 * 0.999, math.log(k0_))) / (0.002 * s0)
    dbk = (fb(s0, math.log(k0_) + 1e-4) - fb(s0, math.log(k0_) - 1e-4)) / 2e-4
    sds = SIGPHI * math.hypot(v["phi_pre"], v["phi_pos"]) / 100
    mc[rot]["linear"] = {"beta": imp[rot], "dp": math.hypot(dbs * sds, dbk * SIGR), "dp_so_porosidade": abs(dbs) * sds, "dp_so_permeabilidade": abs(dbk) * SIGR,
                         "dp_da_perda_de_porosidade": sds}
w = [1 / mc[r_]["linear"]["dp"] ** 2 for r_ in ("ent", "sai")]
bj = (w[0] * imp["ent"] + w[1] * imp["sai"]) / (w[0] + w[1])
mc["conjunto_linear"] = {"beta": bj, "dp": (w[0] + w[1]) ** -0.5, "chi2": w[0] * (imp["ent"] - bj) ** 2 + w[1] * (imp["sai"] - bj) ** 2}
mc["conjunto_linear"]["p_1gl"] = float(1 - qui2.cdf(mc["conjunto_linear"]["chi2"], 1))
mc["conjunto_linear"]["z_de_zero"] = bj / mc["conjunto_linear"]["dp"]
ros["incerteza_do_porosimetro"] = mc

# o mesmo teste nulo e os residuos em escala linear (o texto usa o logaritmo da razao, coerente com a verossimilhanca)
ros["escala_linear"] = {"z_nulo_correlacionado": (kc0 - med["k_comp"]) / (SIGR * med["k_comp"]),
                        "z_nulo_independente": (kc0 - med["k_comp"]) / (sig_comp_indep * med["k_comp"]),
                        "residuo_ent_dp": (k_mod(b_pub)[0] - med["k_ent"]) / (SIGR * med["k_ent"]),
                        "residuo_sai_dp": (k_mod(b_pub)[1] - med["k_sai"]) / (SIGR * med["k_sai"])}
ca.grava("fechamentos.json", {"rostami": ros, "bacci": bac})
print("  medidas do sal (sigma_s, beta ref. inicial, beta ref. limpo):")
for r_ in ("ent", "sai"):
    for k_ in ms[r_]["sigma_s"]:
        print(f"    {r_} {k_:40s} {ms[r_]['sigma_s'][k_]:.5f}  {ms[r_]['beta_s_ref_inicial'][k_]:7.1f}  {ms[r_]['beta_s_ref_limpo'][k_]:7.1f}")
print("    razao ent/sai:", {k_: round(v_, 2) for k_, v_ in ms["razao_ent_sobre_sai"].items()})
print("    faixas beta ent", [round(v_, 1) for v_ in ms["faixa_beta_ent"]], "sai", [round(v_, 1) for v_ in ms["faixa_beta_sai"]],
      "| dano por massa ent/sai", round(ms["dano_por_unidade_de_massa_ent_sobre_sai"], 2), "| densidade removida", round(ms["ent"]["densidade_do_removido"], 2), round(ms["sai"]["densidade_do_removido"], 2),
      "| in situ sai/ent pelo controle", round(ms["sal_in_situ_sai_sobre_ent_pelo_controle"], 2))
print("  porosimetro:", {r_: {k_: (round(v_, 3) if not isinstance(v_, dict) else {a: round(b, 2) for a, b in v_.items()}) for k_, v_ in mc[r_].items()} for r_ in ("ent", "sai")})
print("  conjunto (linear):", {k_: round(v_, 2) for k_, v_ in mc["conjunto_linear"].items()})
print("  em serie:", {k_: round(q_["serie"], 3) for k_, q_ in ps.items()}, "| desvios abaixo:", {k_: round(q_["desvios_abaixo_do_medido"], 1) for k_, q_ in ps.items()})
print("  escala linear:", {k_: round(v_, 2) for k_, v_ in ros["escala_linear"].items()})
print("ROSTAMI  medido: ent %.4f  sai %.4f  comp %.4f (tabela, aritmetica: %.4f); ref. limpa: %.4f %.4f %.4f" % (
    med["k_ent"], med["k_sai"], med["k_comp"], med["k_comp_tabela_aritmetica"], med["k_ent_ref_limpo"], med["k_sai_ref_limpo"], med["k_comp_ref_limpo"]))
print("  limpo/inicial: ent %.4f sai %.4f" % (med["k_limpo_sobre_inicial_ent"], med["k_limpo_sobre_inicial_sai"]))
print("  desvio do composto: correlacionado %.4f (abs %.4f); independente %.4f (abs %.4f)" % (SIGR, sig["composto_abs_correlacionado"], sig_comp_indep, sig["composto_abs_independente"]))
for nome in ("correlacionado", "independente"):
    q = ros[f"nulo_composto_{nome}"]
    print(f"  nulo (beta_s = 0), composto, {nome}: z = {q['z']:.2f}; p bilateral {q['p_bilateral']:.3f}; unilateral {q['p_unilateral']:.3f}")
q = ros["dois_plugues_sigma_modelo"]
print(f"  dois plugues, sigma do modelo: beta_s = {q['beta_s']:.1f} (95 % perfil: {q['intervalo_95_perfil'][0]:.1f} a {q['intervalo_95_perfil'][1]:.1f}); chi2_min = {q['chi2_min']:.1f} (1 gl), p = {q['p']:.4f}; "
      f"em 9,4: chi2 = {q['chi2_em_beta_publicado']:.1f}, p(2 gl) = {q['p_em_beta_publicado_2gl']:.4f}; residuos {q['residuo_ent_dp']:+.2f} e {q['residuo_sai_dp']:+.2f} dp")
q = ros["fechamento_direto_sigma_medido"]
print("  sigma medido:", {k: round(v, 4) for k, v in q["sigma_s_medido"].items()}, "beta implicito:", {k: round(v, 1) for k, v in q["beta_s_implicito"].items()},
      f"conjunto {q['ajuste_conjunto_beta_s']:.1f}, chi2 {q['chi2_min']:.1f}, p {q['p_1gl']:.4f}; so KC:", {k: round(v, 3) for k, v in q["so_KC"].items()})
print(f"  referencia limpa: beta_s = {ros['referencia_estado_limpo']['beta_s_composto']:.1f}, z nulo = {ros['referencia_estado_limpo']['z_nulo_correlacionado']:.2f}")
print(f"  n que zera beta_s: {ros['n_que_zera_beta_s']:.2f}; beta_s por n:", {k: round(v, 1) for k, v in ros["beta_s_por_n"].items()})
print("  estimativas estruturais:", {k: round(v, 1) for k, v in est.items()}, "envelope", [round(v, 1) for v in ros["envelope_estrutural"]])
print("  agrupado sem KC (base volume total):", {k: round(v, 1) for k, v in ros["coeficiente_agrupado"].items()})
for rot in ("colunas_de_porcentagem", "valores_absolutos_da_tabela"):
    a = bac[rot]
    print(f"BACCI ({rot}): KC3+beta: {a['KC_n3_mais_beta']['beta_s']:.1f} rms {a['KC_n3_mais_beta']['rms']:.3f} por ciclo {[round(v, 1) for v in a['KC_n3_mais_beta']['beta_s_por_ciclo']]} | "
          f"KC n livre: n = {a['KC_n_livre']['n']:.2f} rms {a['KC_n_livre']['rms']:.3f} | potencia: {a['lei_de_potencia']['expoente']:.2f} rms {a['lei_de_potencia']['rms']:.3f} | "
          f"agrupado: B = {a['agrupado_sem_KC']['B']:.1f} rms {a['agrupado_sem_KC']['rms']:.3f} por ciclo {[round(v, 1) for v in a['agrupado_sem_KC']['B_por_ciclo']]} | "
          f"VP: phi_r {a['verma_pruess']['phi_r']:.3f} Gamma {a['verma_pruess']['Gamma']:.3f} rms {a['verma_pruess']['rms']:.3f}")
print("  previsao p/ composto de Rostami:", {r_: {k: round(v, 3) for k, v in q_.items()} for r_, q_ in prev.items()})
