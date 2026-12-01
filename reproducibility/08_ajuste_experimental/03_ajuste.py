"""Etapa 3: ajuste de beta_a e beta_f, previsoes dos dados retidos, incerteza e sensibilidade.

Entradas: dados/*.json (ensaios), resultados/run_*.{json,npz} (02_roda.py), resultados/constantes_phreeqc.json.
Saida: resultados/ajuste.json e resultados/ajuste_resumo.md.

AJUSTADO  beta_a: k_pos/k_pre do plugue de ENTRADA de Rostami (EXP-1), um parametro, um dado.
          beta_f: RIC do ponto de 0 ppm de Yusof (2022b), um parametro, um dado: calibracao por construcao.
PREVISTO  Rostami: k do plugue de saida e do composto, dphi por plugue, agua final por plugue, massa de sal;
          Bacci: os quatro pares (dphi, k/k0), so com o fechamento; Yusof: serie de salinidade (duas leituras).
Os beta nao realimentam o escoamento: tudo aqui e pos-processamento de perfis salvos.

Uso: python 03_ajuste.py [--parcial]   (--parcial aceita rodadas incompletas, para depuracao)
"""
import sys
import numpy as np
from scipy.optimize import brentq
import comum8 as c8

PARCIAL = "--parcial" in sys.argv
RHO_HAL = 2.165      # g/mL
RNG = np.random.default_rng(20261116)
NMC = 20000

def carrega(nome):
    j = c8.le(f"run_{nome}.json")
    assert j["completo"] or PARCIAL, f"rodada {nome} incompleta"
    d = np.load(f"{c8.RES}/run_{nome}.npz")
    pv = j["pvis"][-1]
    f = {k: d[f"{k}_{pv}"] for k in ("x", "Sa", "Sf", "D", "phi", "S_l", "Y", "A")}
    return j, f, pv

def kc(phi, p):
    phi0 = p["porosidade"]
    phi = np.maximum(phi, p["phi_min_ratio"] * phi0)
    return (phi / phi0) ** p["n_kc"] * ((1 - phi0) / (1 - phi)) ** 2

def kappa(f, p, ba, bf, estufa=False, sem_sal=False, n_kc=None):
    """k/k0 por celula. estufa: o sal ainda dissolvido ou suspenso e depositado no lugar (secagem em estufa antes da
    medida). sem_sal: a ressaturacao com salmoura removeu toda a halita (protocolo de Yusof)."""
    q = dict(p) if n_kc is None else {**p, "n_kc": n_kc}
    ss = sigma_sal(f, estufa)
    if sem_sal:
        ss = 0.0 * ss
    phi = p["porosidade"] + f["D"] - ss - f["Sf"]
    return kc(phi, q) / (1.0 + ba * ss + bf * f["Sf"])

def sigma_sal(f, estufa):
    return f["Sa"] + (f["phi"] * (f["Y"] + f["A"]) if estufa else 0.0)

def harm(k, m=None):
    k = k if m is None else k[m]
    return float(len(k) / np.sum(1.0 / k))

# =====================================================================================================
# 1. Rostami et al. (2025), EXP-1
# =====================================================================================================
E1, E3 = c8.le("rostami2025_exp1.json", c8.DADOS), c8.le("rostami2025_exp3.json", c8.DADOS)
PL = E1["plugues"]
ent, sai, comp = PL["entrada_C10"], PL["saida_C13"], PL["composto"]
V = lambda d: d["valor"]
frac_ent = V(ent["L_mm"]) / (V(ent["L_mm"]) + V(sai["L_mm"]))
med = {"k_ent": V(ent["k_pos"]) / V(ent["k_pre"]), "k_sai": V(sai["k_pos"]) / V(sai["k_pre"])}
# composto em serie (media harmonica ponderada pelo comprimento), antes e depois
def serie(k1, k2):
    return 1.0 / (frac_ent / k1 + (1 - frac_ent) / k2)
med["k_comp"] = serie(V(ent["k_pos"]), V(sai["k_pos"])) / serie(V(ent["k_pre"]), V(sai["k_pre"]))
med["k_comp_tabela"] = V(comp["k_pos"]) / V(comp["k_pre"])
for nm, pl in (("ent", ent), ("sai", sai), ("comp", comp)):
    med[f"dphi_rel_{nm}"] = V(pl["phi_pos"]) / V(pl["phi_pre"]) - 1.0
    med[f"sal_g_{nm}"] = V(pl["massa_seca_pos"]) - V(pl["massa_seca_pre"])
    med[f"dVp_mL_{nm}"] = V(pl["Vp_pre"]) - V(pl["Vp_pos"])
    med[f"k_limpo_{nm}"] = V(pl["k_pos_limpeza"]) / V(pl["k_pre"])
med["Sw_ent"], med["Sw_sai"], med["Sw_comp"] = V(ent["Sw_final"]), V(sai["Sw_final"]), V(comp["Sw_final"])
SIG_K = np.hypot(0.04, 0.04)     # razao de duas medidas com 4 % cada

def rostami(nome, estufa=True, n_kc=None, alvo="comp"):
    """Ajusta beta_a ao k_pos/k_pre do ALVO (composto por padrao; ver LEIAME: a face de entrada acumula sal por
    refluxo capilar, que o modelo nao tem, e por isso o plugue de entrada nao e o alvo)."""
    j, f, pv = carrega(nome)
    p = j["params"]
    m_e = f["x"] < frac_ent * p["domain_length"]
    m_s = ~m_e
    masc = {"ent": m_e, "sai": m_s, "comp": None}[alvo]
    g = lambda ba: harm(kappa(f, p, ba, 0.0, estufa, n_kc=n_kc), masc) - med[f"k_{alvo}"]
    ba = brentq(g, 0.0, 1e5) if g(0.0) > 0 else 0.0
    kk = kappa(f, p, ba, 0.0, estufa, n_kc=n_kc)
    k0 = kappa(f, p, 0.0, 0.0, estufa, n_kc=n_kc)
    ss = sigma_sal(f, estufa)
    r = {"rodada": nome, "pvi": pv, "estufa": estufa, "alvo": alvo, "beta_a": ba, "beta_a_no_piso": bool(g(0.0) <= 0),
         "k_ent_so_KC": harm(k0, m_e), "k_comp_so_KC": harm(k0), "k_ent": harm(kk, m_e), "k_sai": harm(kk, m_s), "k_comp": harm(kk),
         "k_sai_so_KC": harm(k0, m_s),
         "Sw_ent": float(f["S_l"][m_e].mean()), "Sw_sai": float(f["S_l"][m_s].mean()), "Sw_comp": float(f["S_l"].mean()),
         "sigma_s_ent": float(ss[m_e].mean()), "sigma_s_sai": float(ss[m_s].mean()),
         "sigma_s_ent_sem_estufa": float(f["Sa"][m_e].mean()), "sigma_s_sai_sem_estufa": float(f["Sa"][m_s].mean()),
         "dphi_rel_ent": -float(ss[m_e].mean()) / p["porosidade"], "dphi_rel_sai": -float(ss[m_s].mean()) / p["porosidade"],
         "dphi_rel_comp": -float(ss.mean()) / p["porosidade"],
         "sal_g_ent": float(ss[m_e].mean()) * V(ent["Vb_pre"]) * RHO_HAL, "sal_g_sai": float(ss[m_s].mean()) * V(sai["Vb_pre"]) * RHO_HAL,
         "fracao_seca": float((f["S_l"] < 0.01).mean()), "sigma_f_medio": float(f["Sf"].mean()),
         "n_steps": j["amostras"][-1]["n_steps"], "n_cuts": j["amostras"][-1]["n_cuts"], "t_parede_s": j["amostras"][-1]["t_parede_s"]}
    r["sal_g_comp"] = r["sal_g_ent"] + r["sal_g_sai"]
    return r, (j, f, m_e, m_s)

cen, (jc, fc, m_e, m_s) = rostami("R_central")
pc = jc["params"]
# --- incerteza de beta_a (alvo: composto): Monte Carlo sobre a precisao do permeametro (4 % em cada medida) ---
alvos = med["k_comp"] * np.exp(RNG.normal(0, SIG_K, NMC))
gk = lambda ba: harm(kappa(fc, pc, ba, 0.0, True))
bgrid = np.r_[0.0, np.logspace(-2, 4, 400)]
kgrid = np.array([gk(b) for b in bgrid])          # k_comp(beta) e monotona: inversao por interpolacao
bmc = np.interp(alvos, kgrid[::-1], bgrid[::-1], left=bgrid[-1], right=0.0)
pct = lambda v, q: float(np.percentile(v, q))
inc = {"metodo": f"Monte Carlo, {NMC} sorteios lognormais da razao k_pos/k_pre do composto com desvio {SIG_K:.4f} "
                 "(4 % por medida, 1 dp); sigma_s do modelo (rodada central); beta_a >= 0",
       "p16": pct(bmc, 16), "p50": pct(bmc, 50), "p84": pct(bmc, 84), "p2.5": pct(bmc, 2.5), "p97.5": pct(bmc, 97.5),
       "fracao_no_piso_zero": float((bmc <= 0).mean())}
perfil = {"beta_a": bgrid.tolist(), "chi2": (((np.log(kgrid) - np.log(med["k_comp"])) / SIG_K) ** 2).tolist(),
          "chi2_em_beta_zero": float(((np.log(kgrid[0]) - np.log(med["k_comp"])) / SIG_K) ** 2)}

# --- alternativas ---
alt = {}
alt["sem_correcao_de_estufa"], _ = rostami("R_central", estufa=False)
alt["alvo_plugue_de_entrada"], _ = rostami("R_central", alvo="ent")
alt["alvo_plugue_de_saida"], _ = rostami("R_central", alvo="sai")
for nk in (2.0, 3.0, 4.0):
    alt[f"n_kc_{nk:g}"], _ = rostami("R_central", n_kc=nk)
sens = {}
for nome in ("R_swr418", "R_swr544", "R_tau01", "R_tau10", "R_N100", "R_N400", "R_soNaCl", "R_finos"):
    try:
        sens[nome], _ = rostami(nome)
        # previsao do plugue de saida com o beta_a CENTRAL nos perfis desta rodada
        jj, ff, _ = carrega(nome)
        mm = ff["x"] < frac_ent * jj["params"]["domain_length"]
        sens[nome]["k_sai_com_beta_central"] = harm(kappa(ff, jj["params"], cen["beta_a"], 0.0, True), ~mm)
        sens[nome]["k_ent_com_beta_central"] = harm(kappa(ff, jj["params"], cen["beta_a"], 0.0, True), mm)
        sens[nome]["k_comp_com_beta_central"] = harm(kappa(ff, jj["params"], cen["beta_a"], 0.0, True))
    except (FileNotFoundError, AssertionError, KeyError) as e:
        sens[nome] = {"erro": repr(e)}

# --- malha e passo: comparacao no maior PVI comum as tres malhas (a rodada de 400 celulas pode estar incompleta) ---
def no_pvi(nome, pv):
    j = c8.le(f"run_{nome}.json"); d = np.load(f"{c8.RES}/run_{nome}.npz")
    f = {k: d[f"{k}_{pv}"] for k in ("x", "Sa", "Sf", "D", "phi", "S_l", "Y", "A")}
    i = j["pvis"].index(pv)
    return j, f, j["amostras"][i]
malha = {}
try:
    pvs = [set(c8.le(f"run_{n}.json")["pvis"]) for n in ("R_N100", "R_central", "R_N400")]
    pvc = max(set.intersection(*pvs))
    malha["pvi_comum"] = pvc
    for n in ("R_N100", "R_central", "R_N400"):
        jj, ff, am = no_pvi(n, pvc)
        g = lambda ba: harm(kappa(ff, jj["params"], ba, 0.0, True)) - med["k_comp"]
        malha[n] = {"celulas": jj["params"]["mesh_cells"], "dt_max": jj["params"]["dt_max"], "Sw_comp": float(ff["S_l"].mean()),
                    "fracao_seca": float((ff["S_l"] < 0.01).mean()), "sigma_s_total_medio": float(sigma_sal(ff, True).mean()),
                    "sigma_s_retido_medio": float(ff["Sa"].mean()),
                    "k_comp_beta_central": harm(kappa(ff, jj["params"], cen["beta_a"], 0.0, True)),
                    "beta_a_neste_pvi": brentq(g, 0.0, 1e5) if g(0.0) > 0 else 0.0,
                    "n_steps": am["n_steps"], "n_cuts": am["n_cuts"], "salt_err": am["salt_err"], "water_err": am["water_err"]}
except Exception as e:      # noqa: BLE001
    malha["erro"] = repr(e)

# --- fechamento direto, sem simulacao: sigma_s = perda de porosidade medida (ou massa/densidade) ---
def beta_fechamento(phi_pre, phi_pos, kr, n=3.0):
    phi0, phi = phi_pre / 100.0, phi_pos / 100.0
    kcv = (phi / phi0) ** n * ((1 - phi0) / (1 - phi)) ** 2
    return {"sigma_s": phi0 - phi, "k_so_KC": kcv, "k_medido": kr, "R_implicito": kcv / kr, "beta_a": (kcv / kr - 1.0) / (phi0 - phi)}
fech = {}
for nm, pl in (("ent", ent), ("sai", sai), ("comp", comp)):
    fech[nm] = beta_fechamento(V(pl["phi_pre"]), V(pl["phi_pos"]), med[f"k_{nm}"])
    for nk in (2.0, 4.0):
        fech[nm][f"beta_a_n{nk:g}"] = beta_fechamento(V(pl["phi_pre"]), V(pl["phi_pos"]), med[f"k_{nm}"], nk)["beta_a"]
        fech[nm][f"k_so_KC_n{nk:g}"] = beta_fechamento(V(pl["phi_pre"]), V(pl["phi_pos"]), med[f"k_{nm}"], nk)["k_so_KC"]
    # Monte Carlo: 1 % em cada porosidade, 4 % em cada permeabilidade (1 dp)
    pp = V(pl["phi_pre"]) * (1 + RNG.normal(0, 0.01, NMC)); pq = V(pl["phi_pos"]) * (1 + RNG.normal(0, 0.01, NMC))
    kr = med[f"k_{nm}"] * np.exp(RNG.normal(0, SIG_K, NMC))
    ok = pp - pq > 0.2          # perda de porosidade positiva (pontos percentuais)
    bm = beta_fechamento(pp[ok], pq[ok], kr[ok])["beta_a"]
    fech[nm]["mc"] = {"p2.5": pct(bm, 2.5), "p16": pct(bm, 16), "p50": pct(bm, 50), "p84": pct(bm, 84), "p97.5": pct(bm, 97.5),
                      "fracao_beta_menor_ou_igual_a_zero": float((bm <= 0).mean()), "fracao_sorteios_validos": float(ok.mean())}
fech["comp_k_da_tabela"] = beta_fechamento(V(comp["phi_pre"]), V(comp["phi_pos"]), med["k_comp_tabela"])
for nm, pl in (("ent", ent), ("sai", sai), ("comp", comp)):       # sigma pela massa de sal e pelo volume de poro
    phi0 = V(pl["phi_pre"]) / 100.0
    for rot, sg in (("pela_massa", med[f"sal_g_{nm}"] / RHO_HAL / V(pl["Vb_pre"])), ("pelo_volume_de_poro", med[f"dVp_mL_{nm}"] / V(pl["Vb_pre"]))):
        kcv = ((phi0 - sg) / phi0) ** 3 * ((1 - phi0) / (1 - phi0 + sg)) ** 2
        fech[f"{nm}_{rot}"] = {"sigma_s": sg, "k_so_KC": kcv, "beta_a": (kcv / med[f"k_{nm}"] - 1.0) / sg}

# --- balanco de agua do ensaio (pedido 2 do orquestrador) ---
KQ = c8.le("constantes_phreeqc.json")["estados"]["rostami_NaCl_eq"]
Vp = V(comp["Vp_pre"])
w_agua = 1.0 - KQ["fracao_massica_NaCl"]
g_agua_por_mL = KQ["rho_b0"] * w_agua                     # g de agua por mL de salmoura no estado do ensaio
Sw3 = V(E3["Sw_remanescente"]["composto"])
agua_evap_necessaria = (Sw3 - med["Sw_comp"]) * Vp * g_agua_por_mL
agua_evap_max = V(E1["condicoes"]["VP_injetados"]) * Vp * KQ["g_H2O_por_L_gas"] / 1000.0
agua_evap_max_pura = agua_evap_max / KQ["aw0"]            # teto com gas em equilibrio com agua pura (a_w = 1), grosseiro
bal = {"Vp_mL": Vp, "Sw_so_deslocamento_EXP3": Sw3, "Sw_final_EXP1": med["Sw_comp"],
       "agua_a_evaporar_g": agua_evap_necessaria, "evaporacao_maxima_equilibrio_g": agua_evap_max,
       "razao_necessaria_sobre_maxima": agua_evap_necessaria / agua_evap_max,
       "Sw_final_minimo_so_evaporacao": Sw3 - agua_evap_max / (Vp * g_agua_por_mL),
       "c_w": KQ["c_w"], "g_H2O_por_L_gas": KQ["g_H2O_por_L_gas"],
       "Sw_final_modelo": cen["Sw_comp"],
       "nota": "agua a evaporar = (S_w do EXP-3 - S_w final do EXP-1) x V_p x massa de agua por volume de salmoura; "
               "maximo = 200 VP de gas saturado de agua sobre a salmoura inicial (y do PHREEQC, estado do ensaio). "
               "A salmoura que se concentra abaixa a_w, entao o maximo real e menor."}
# sal: fracao do sal inicial que ficou
sal_inicial_g = Vp * V(E3["salmoura"]["TDS_g_L"]) / 1000.0
bal["sal_inicial_g_TDS"] = sal_inicial_g
bal["fracao_sal_retida_medida_massa"] = med["sal_g_comp"] / sal_inicial_g
bal["sal_g_se_perda_de_graos_no_ensaio"] = V(comp["massa_seca_pos"]) - V(comp["massa_seca_pos_limpeza"])
bal["sal_g_pelo_volume_de_poro"] = med["dVp_mL_comp"] * RHO_HAL

# --- teto para os finos em Rostami: k depois de limpar o sal ---
finos_r = {"k_limpo_comp": med["k_limpo_comp"], "perda_medida": 1 - med["k_limpo_comp"], "dp_1sigma": SIG_K,
           "nota": "perda de k depois da limpeza: dano que nao e sal. Dentro de 1 dp do permeametro."}
if "erro" not in sens["R_finos"]:
    jj, ff, _ = carrega("R_finos")
    k_f0 = harm(kappa(ff, jj["params"], 0.0, 0.0, sem_sal=True))
    finos_r.update({"modelo_TCB_finos_k_so_KC_sem_sal": k_f0, "sigma_f_medio_TCB": float(ff["Sf"].mean()),
                    "teto_beta_f_sigma_f_2dp": (1.0 / (1.0 - 2 * SIG_K) - 1.0),
                    "nota2": "com o inventario de finos do TC-B (sigma_ai = 0,04), so Kozeny-Carman sobre os finos retidos ja da "
                             "k/k0 = modelo_TCB_finos_k_so_KC_sem_sal, sem nenhum beta_f"})

# =====================================================================================================
# 2. Bacci et al. (2011b): fechamento, sem simulacao
# =====================================================================================================
B = c8.le("bacci2011b.json", c8.DADOS)
phi0b = V(B["phi0_pct"]) / 100.0
bacci = []
for cyc in B["ciclos"]:
    phi = phi0b * (1 - cyc["red_phi_pct"] / 100.0)
    sg = phi0b - phi
    kcv = (phi / phi0b) ** 3 * ((1 - phi0b) / (1 - phi)) ** 2
    kmed = 1 - cyc["red_k_pct"] / 100.0
    bacci.append({"ciclo": cyc["ciclo"], "sigma_s": sg, "k_medido": kmed, "k_so_KC": kcv,
                  "k_previsto_beta_ajustado": kcv / (1 + cen["beta_a"] * sg), "k_previsto_beta_tese": kcv / (1 + 1000.0 * sg),
                  "beta_a_implicito": (kcv / kmed - 1) / sg})
# leitura alternativa (valores absolutos da Tab. 2 onde divergem das porcentagens): ciclo 2 com 2,96 mD e ciclo 4 com 15,10 %
for b, cyc in zip(bacci, B["ciclos"]):
    phi = cyc["phi_pct"] / 100.0
    sg = phi0b - phi
    kcv = (phi / phi0b) ** 3 * ((1 - phi0b) / (1 - phi)) ** 2
    b["beta_a_implicito_valores_absolutos"] = (kcv / (cyc["k_mD"] / V(B["k0_mD"])) - 1) / sg
    b["sigma_s_valores_absolutos"] = sg
for b in bacci:
    b["erro_pp_ajustado"] = 100 * (b["k_previsto_beta_ajustado"] - b["k_medido"])
    b["erro_pp_tese"] = 100 * (b["k_previsto_beta_tese"] - b["k_medido"])
# beta_a que melhor ajusta os quatro pares (minimos quadrados em k/k0), para comparar com o de Rostami
from scipy.optimize import minimize_scalar
sgb, kcb, kmb = (np.array([b[k] for b in bacci]) for k in ("sigma_s", "k_so_KC", "k_medido"))
ob = minimize_scalar(lambda ba: float(np.sum((kcb / (1 + ba * sgb) - kmb) ** 2)), bounds=(0, 1e4), method="bounded")
bacci_fit = {"beta_a_minimos_quadrados": float(ob.x), "rms_pp": float(100 * np.sqrt(ob.fun / 4)),
             "rms_pp_beta_ajustado": float(100 * np.sqrt(np.mean((kcb / (1 + cen["beta_a"] * sgb) - kmb) ** 2))),
             "rms_pp_beta_tese": float(100 * np.sqrt(np.mean((kcb / (1 + 1000 * sgb) - kmb) ** 2))),
             "rms_pp_so_KC": float(100 * np.sqrt(np.mean((kcb - kmb) ** 2)))}

# =====================================================================================================
# 3. Yusof et al. (2021, 2022b)
# =====================================================================================================
Y1, Y2 = c8.le("yusof2021.json", c8.DADOS), c8.le("yusof2022b.json", c8.DADOS)
ric_med = {0: V(Y2["RIC_pct"]["sequencia_0ppm_2ccmin"]), 6000: V(Y1["RIC_pct"]["sequencia_6000ppm_2ccmin"]),
           30000: V(Y1["RIC_pct"]["sequencia_30000ppm_2ccmin"]), 100000: V(Y1["RIC_pct"]["sequencia_100000ppm_2ccmin"])}
SIG_RIC = 2.0     # pontos percentuais, adotado (sem replicas nem incerteza declarada)
ric = lambda f, p, ba, bf, **kw: 100 * (1 - harm(kappa(f, p, ba, bf, **kw)))

def nome_y(ppm, suf):
    return f"Y_{ppm}{suf}"

def beta_f_de(f, p, alvo):
    g = lambda bf: ric(f, p, 0.0, bf) - alvo
    return 0.0 if g(0.0) >= 0 else brentq(g, 0.0, 1e6)

def serie_yusof(suf):
    """Serie de salinidade com um inventario de finos (sufixo da rodada). beta_f pelo ponto de 0 ppm."""
    yr = {ppm: carrega(nome_y(ppm, suf)) for ppm in ric_med}
    j0, f0, pv0 = yr[0]
    p0 = j0["params"]
    bf = beta_f_de(f0, p0, ric_med[0])
    o = {"sufixo": suf, "pvi": pv0, "sigma_ai": p0["sigma_ai"], "beta_f": bf,
         "beta_f_no_piso": bool(ric(f0, p0, 0.0, 0.0) >= ric_med[0]),
         "beta_f_faixa_RIC_mais_menos_2pp": [beta_f_de(f0, p0, ric_med[0] - SIG_RIC), beta_f_de(f0, p0, ric_med[0] + SIG_RIC)],
         "RIC_0ppm_so_KC": ric(f0, p0, 0.0, 0.0), "sigma_f_medio_0ppm": float(f0["Sf"].mean()),
         "sigma_f_max_0ppm": float(f0["Sf"].max()), "produto_beta_f_sigma_f_medio": bf * float(f0["Sf"].mean()), "serie": {}}
    for ppm, (jj, ff, _) in yr.items():
        pp = jj["params"]
        g100 = lambda ba: ric(ff, pp, ba, bf) - ric_med[ppm]
        ba_ap = (brentq(g100, 0.0, 1e6) if (ppm > 0 and g100(0.0) < 0 and g100(1e6) > 0) else None)
        o["serie"][str(ppm)] = {
            "medido": ric_med[ppm],
            "sal_dissolvido_antes_da_medida": ric(ff, pp, 0.0, bf, sem_sal=True),
            "sal_no_lugar_beta_a_rostami": ric(ff, pp, cen["beta_a"], bf),
            "sal_no_lugar_beta_a_tese": ric(ff, pp, 1000.0, bf),
            "sal_no_lugar_so_KC": ric(ff, pp, 0.0, bf),
            "beta_a_aparente_que_reproduz_o_dado": ba_ap,
            "fracao_seca": float((ff["S_l"] < 0.01).mean()), "sigma_s_medio": float(ff["Sa"].mean()),
            "sigma_s_max": float(ff["Sa"].max()), "sigma_f_medio": float(ff["Sf"].mean()), "Sw_medio": float(ff["S_l"].mean())}
    ba100 = o["serie"]["100000"]["beta_a_aparente_que_reproduz_o_dado"]
    o["beta_a_aparente_100000ppm"] = ba100
    if ba100:
        for ppm, (jj, ff, _) in yr.items():
            o["serie"][str(ppm)]["sal_no_lugar_beta_a_aparente_100000"] = ric(ff, jj["params"], ba100, bf)
    return o

yus = {"RIC_medido": ric_med, "incerteza_RIC_adotada_pp": SIG_RIC,
       "so_scCO2_30000ppm": {"medido": V(Y1["RIC_pct"]["so_scCO2_30000ppm_2ccmin"]),
                             "nota": "o modelo nao tem a pre-lavagem: a rodada e a mesma da sequencia a 30 000 ppm"}}
# (a) inventario de finos do TC-B (sigma_ai = 0,04): Kozeny-Carman sobre os finos retidos ja passa do dado
yus["inventario_TCB"] = serie_yusof("")
# (b) inventario reduzido (sigma_ai = 0,004): serie usada no artigo
yus["inventario_reduzido"] = serie_yusof("_sai004")
# (c) o dado restringe o produto beta_f x sigma_f: tres inventarios, mesmo ponto de 0 ppm
yus["produto"] = []
for suf in ("_sai002", "_sai004", "_sai008"):
    try:
        js, fs, _ = carrega(nome_y(0, suf))
        bfs = beta_f_de(fs, js["params"], ric_med[0])
        yus["produto"].append({"sigma_ai": js["params"]["sigma_ai"], "beta_f": bfs, "sigma_f_medio": float(fs["Sf"].mean()),
                               "produto": bfs * float(fs["Sf"].mean()), "RIC_so_KC": ric(fs, js["params"], 0.0, 0.0)})
    except (FileNotFoundError, AssertionError) as e:
        yus["produto"].append({"sufixo": suf, "erro": repr(e)})
try:
    jn, fn, _ = carrega("Y_100000_semfinos")
    yus["100000_sem_finos"] = {"RIC_beta_a_rostami": ric(fn, jn["params"], cen["beta_a"], 0.0), "RIC_so_KC": ric(fn, jn["params"], 0.0, 0.0),
                               "fracao_seca": float((fn["S_l"] < 0.01).mean()), "sigma_s_medio": float(fn["Sa"].mean())}
except (FileNotFoundError, AssertionError) as e:
    yus["extras_erro"] = repr(e)
YR = yus["inventario_reduzido"]
beta_f, bf_lo, bf_hi = YR["beta_f"], *YR["beta_f_faixa_RIC_mais_menos_2pp"]

# =====================================================================================================
# previsoes de Rostami com erro
# =====================================================================================================
prev = {"classe_a_independentes_de_beta": {}, "classe_b_dependentes_de_beta": {}}
for k, un in (("Sw_ent", "fracao"), ("Sw_sai", "fracao"), ("Sw_comp", "fracao"), ("dphi_rel_ent", "rel"), ("dphi_rel_sai", "rel"),
              ("dphi_rel_comp", "rel"), ("sal_g_ent", "g"), ("sal_g_sai", "g"), ("sal_g_comp", "g")):
    prev["classe_a_independentes_de_beta"][k] = {"medido": med[k], "modelo": cen[k], "erro": cen[k] - med[k], "unidade": un}
prev["classe_a_independentes_de_beta"]["fracao_seca_do_testemunho"] = {
    "medido": 1.0 - med["Sw_comp"] / Sw3, "modelo": 1.0 - cen["Sw_comp"] / Sw3, "unidade": "fracao da agua deixada pelo deslocamento (S_w do EXP-3) que saiu",
    "modelo_fracao_de_celulas_secas": cen["fracao_seca"]}
for k in ("k_ent", "k_sai", "k_comp"):
    nulo = cen[f"{k}_so_KC"]
    prev["classe_b_dependentes_de_beta"][k] = {
        "medido": med[k], "dp_medida": med[k] * SIG_K, "modelo_beta_ajustado": cen[k], "modelo_nulo_beta_zero": nulo,
        "modelo_beta_tese_1000": harm(kappa(fc, pc, 1000.0, 0.0, True), {"k_ent": m_e, "k_sai": m_s, "k_comp": None}[k]),
        "erro_pp_ajustado": 100 * (cen[k] - med[k]), "erro_pp_nulo": 100 * (nulo - med[k]),
        "erro_em_dp_ajustado": (cen[k] - med[k]) / (med[k] * SIG_K), "erro_em_dp_nulo": (nulo - med[k]) / (med[k] * SIG_K),
        "ajustado_neste_dado": k == "k_comp"}

saida = {"saltfines": c8.git_rev(), "parcial": PARCIAL,
         "beta_a": {"valor": cen["beta_a"], "dado": "k_pos/k_pre do composto (dois plugues em serie), Rostami EXP-1 (Tab. 5)", "condicional_a_n_kc": {k: alt[k]["beta_a"] for k in ("n_kc_2", "n_kc_3", "n_kc_4")}, "incerteza": inc,
                    "no_piso_zero": cen["beta_a_no_piso"]},
         "beta_f": {"valor": beta_f, "dado": "RIC a 0 ppm, Yusof 2022b (p. 6)", "faixa": [bf_lo, bf_hi],
                    "sigma_ai_usado": YR["sigma_ai"], "produto_beta_f_sigma_f_medio": YR["produto_beta_f_sigma_f_medio"],
                    "beta_f_com_inventario_TCB": yus["inventario_TCB"]["beta_f"],
                    "nota": "um dado para um parametro: calibracao por construcao. O dado restringe o produto beta_f x sigma_f. "
                            "Com o inventario do TC-B (sigma_ai = 0,04) o dano so por Kozeny-Carman ja excede o dado e beta_f fica "
                            "no piso zero; o valor dado aqui vale para sigma_ai = 0,004."},
         "rostami": {"medido": med, "frac_ent": frac_ent, "central": cen, "previsoes": prev, "perfil_objetivo": perfil,
                     "alternativas": alt, "sensibilidade": sens, "malha": malha, "fechamento_direto": fech, "balanco_agua": bal, "finos": finos_r},
         "bacci": {"pares": bacci, "resumo": bacci_fit}, "yusof": yus}
# =====================================================================================================
# assercoes: cada numero que vai ao artigo (notas/02_secao_calibracao.md). So valem na rodada completa.
# =====================================================================================================
def confere(nome, valor, esperado, tol):
    assert abs(valor - esperado) <= tol, f"{nome}: {valor!r} fora de {esperado} +- {tol}"
    return {"nome": nome, "valor": valor, "esperado": esperado, "tol": tol}
if not PARCIAL:
    pa, pb = prev["classe_a_independentes_de_beta"], prev["classe_b_dependentes_de_beta"]
    yr_ = yus["inventario_reduzido"]["serie"]
    saida["assercoes"] = [
        confere("beta_s ajustado (composto)", cen["beta_a"], 9.4, 0.1),
        confere("beta_s p97.5", inc["p97.5"], 21.5, 0.5),
        confere("fracao MC no piso zero", inc["fracao_no_piso_zero"], 0.044, 0.01),
        confere("beta_s | n=2", alt["n_kc_2"]["beta_a"], 14.0, 0.1),
        confere("beta_s | n=4", alt["n_kc_4"]["beta_a"], 5.1, 0.1),
        confere("beta_s fechamento, composto", fech["comp"]["beta_a"], 3.3, 0.1),
        confere("beta_s fechamento, entrada", fech["ent"]["beta_a"], 7.2, 0.1),
        confere("beta_s fechamento, saida", fech["sai"]["beta_a"], -3.7, 0.1),
        confere("P(beta<=0) fechamento composto", fech["comp"]["mc"]["fracao_beta_menor_ou_igual_a_zero"], 0.28, 0.02),
        confere("beta_s pela massa, composto", fech["comp_pela_massa"]["beta_a"], 27.6, 0.2),
        confere("k composto medido", med["k_comp"], 0.777, 0.001),
        confere("k composto nulo", pb["k_comp"]["modelo_nulo_beta_zero"], 0.855, 0.001),
        confere("k composto nulo, em dp", pb["k_comp"]["erro_em_dp_nulo"], 1.8, 0.1),
        confere("k composto beta tese", pb["k_comp"]["modelo_beta_tese_1000"], 0.073, 0.001),
        confere("k entrada modelo", pb["k_ent"]["modelo_beta_ajustado"], 0.778, 0.001),
        confere("k entrada medido", med["k_ent"], 0.683, 0.001),
        confere("k saida modelo", pb["k_sai"]["modelo_beta_ajustado"], 0.776, 0.001),
        confere("k saida medido", med["k_sai"], 0.892, 0.001),
        confere("Sw final modelo", cen["Sw_comp"], 0.148, 0.002),
        confere("Sw saida modelo", cen["Sw_sai"], 0.287, 0.002),
        confere("sal modelo g", cen["sal_g_comp"], 3.72, 0.02),
        confere("sal medido g", med["sal_g_comp"], 2.20, 0.005),
        confere("dphi composto modelo", cen["dphi_rel_comp"], -0.042, 0.001),
        confere("dphi composto medido", med["dphi_rel_comp"], -0.055, 0.001),
        confere("agua a evaporar g", bal["agua_a_evaporar_g"], 16.8, 0.1),
        confere("evaporacao maxima g", bal["evaporacao_maxima_equilibrio_g"], 12.9, 0.1),
        confere("Sw minimo so evaporacao", bal["Sw_final_minimo_so_evaporacao"], 0.143, 0.002),
        confere("Bacci rms beta ajustado pp", bacci_fit["rms_pp_beta_ajustado"], 5.4, 0.1),
        confere("Bacci rms so KC pp", bacci_fit["rms_pp_so_KC"], 16.3, 0.1),
        confere("Bacci rms beta tese pp", bacci_fit["rms_pp_beta_tese"], 40.3, 0.1),
        confere("Bacci beta minimos quadrados", bacci_fit["beta_a_minimos_quadrados"], 15.1, 0.1),
        confere("beta_f (sigma_ai 0,004)", beta_f, 22.6, 0.1),
        confere("Yusof RIC 0 ppm so KC, inventario TC-B", yus["inventario_TCB"]["RIC_0ppm_so_KC"], 32.1, 0.1),
        confere("Yusof 100000 sal dissolvido", yr_["100000"]["sal_dissolvido_antes_da_medida"], 3.6, 0.1),
        confere("Yusof 100000 sal no lugar, beta Rostami", yr_["100000"]["sal_no_lugar_beta_a_rostami"], 6.0, 0.1),
        confere("Yusof beta_s aparente", yus["inventario_reduzido"]["beta_a_aparente_100000ppm"], 339.0, 1.0),
    ]
c8.grava("ajuste.json", saida)

L = []
P = L.append
P(f"beta_a (alvo composto, sigma_s do modelo) = {cen['beta_a']:.3f} (piso: {cen['beta_a_no_piso']}); MC p2.5/p16/p50/p84/p97.5 = {inc['p2.5']:.2f}/{inc['p16']:.2f}/{inc['p50']:.2f}/{inc['p84']:.2f}/{inc['p97.5']:.2f}; no piso {inc['fracao_no_piso_zero']:.3f}; chi2(beta=0) {perfil['chi2_em_beta_zero']:.3f}")
P(f"Rostami central pvi {cen['pvi']}, seca {cen['fracao_seca']:.3f}; passos {cen['n_steps']} cortes {cen['n_cuts']} t {cen['t_parede_s']:.0f} s")
P("CLASSE (a), sem beta:")
for k, q in prev["classe_a_independentes_de_beta"].items():
    P(f"  {k}: medido {q['medido']:.4f} modelo {q['modelo']:.4f}")
P("CLASSE (b), com beta:")
for k, q in prev["classe_b_dependentes_de_beta"].items():
    P(f"  {k}: medido {q['medido']:.4f} +- {q['dp_medida']:.4f}; ajustado {q['modelo_beta_ajustado']:.4f} ({q['erro_pp_ajustado']:+.1f} pp, {q['erro_em_dp_ajustado']:+.2f} dp); nulo {q['modelo_nulo_beta_zero']:.4f} ({q['erro_pp_nulo']:+.1f} pp, {q['erro_em_dp_nulo']:+.2f} dp); tese {q['modelo_beta_tese_1000']:.4f}")
P(f"  sigma_s ent/sai (com estufa) {cen['sigma_s_ent']:.5f}/{cen['sigma_s_sai']:.5f}; sem estufa {cen['sigma_s_ent_sem_estufa']:.5f}/{cen['sigma_s_sai_sem_estufa']:.5f}")
for n, a_ in alt.items():
    P(f"  alt {n}: beta_a {a_['beta_a']:.3f} k_ent {a_['k_ent']:.4f} k_sai {a_['k_sai']:.4f} k_comp {a_['k_comp']:.4f}")
for n, a_ in sens.items():
    P(f"  sens {n}: " + (a_["erro"] if "erro" in a_ else f"pvi {a_['pvi']} beta_a {a_['beta_a']:.3f} | com beta central: k_ent {a_['k_ent_com_beta_central']:.4f} k_sai {a_['k_sai_com_beta_central']:.4f} k_comp {a_['k_comp_com_beta_central']:.4f} | Sw_comp {a_['Sw_comp']:.3f} sal_g {a_['sal_g_comp']:.2f} seca {a_['fracao_seca']:.3f} sig_f {a_['sigma_f_medio']:.4f}"))
P("malha: " + str(malha))
P("fechamento direto (sigma_s medido):")
for k, v in fech.items():
    P(f"  {k}: sigma {v['sigma_s']:.4f} KC {v['k_so_KC']:.4f} beta {v['beta_a']:.2f}" + (f" | n=2: {v['beta_a_n2']:.2f} n=4: {v['beta_a_n4']:.2f} | MC p2.5/p50/p97.5 {v['mc']['p2.5']:.1f}/{v['mc']['p50']:.1f}/{v['mc']['p97.5']:.1f} P(beta<=0) {v['mc']['fracao_beta_menor_ou_igual_a_zero']:.2f}" if "mc" in v else ""))
P(f"balanco de agua: evaporar {bal['agua_a_evaporar_g']:.2f} g; maximo {bal['evaporacao_maxima_equilibrio_g']:.2f} g; razao {bal['razao_necessaria_sobre_maxima']:.3f}; Sw minimo so evap {bal['Sw_final_minimo_so_evaporacao']:.3f}; modelo {bal['Sw_final_modelo']:.3f}")
P(f"sal: inicial {sal_inicial_g:.2f} g; medido {med['sal_g_comp']:.2f} g ({bal['fracao_sal_retida_medida_massa']:.3f}); com perda de graos {bal['sal_g_se_perda_de_graos_no_ensaio']:.2f}; pelo dVp {bal['sal_g_pelo_volume_de_poro']:.2f}; modelo {cen['sal_g_comp']:.2f}")
P("finos Rostami: " + str({k: (round(float(v), 4) if not isinstance(v, str) else v) for k, v in finos_r.items() if not k.startswith('nota')}))
for b in bacci:
    P(f"Bacci {b['ciclo']}: sigma {b['sigma_s']:.4f} med {b['k_medido']:.3f} KC {b['k_so_KC']:.3f} prev(aj) {b['k_previsto_beta_ajustado']:.3f} prev(tese) {b['k_previsto_beta_tese']:.3f} beta impl {b['beta_a_implicito']:.1f} (valores absolutos {b['beta_a_implicito_valores_absolutos']:.1f})")
P("Bacci resumo: " + str({k: round(v, 2) for k, v in bacci_fit.items()}))
for nm in ("inventario_TCB", "inventario_reduzido"):
    y = yus[nm]
    P(f"Yusof {nm} (sigma_ai {y['sigma_ai']}): beta_f {y['beta_f']:.3f} (piso {y['beta_f_no_piso']}) faixa {y['beta_f_faixa_RIC_mais_menos_2pp'][0]:.2f}-{y['beta_f_faixa_RIC_mais_menos_2pp'][1]:.2f}; RIC0 so KC {y['RIC_0ppm_so_KC']:.2f}; sigma_f medio {y['sigma_f_medio_0ppm']:.5f}; produto {y['produto_beta_f_sigma_f_medio']:.4f}; beta_a aparente {y['beta_a_aparente_100000ppm']}")
    for ppm, q in y["serie"].items():
        P(f"  {ppm}: med {q['medido']} dissolvido {q['sal_dissolvido_antes_da_medida']:.2f} no lugar(Rost) {q['sal_no_lugar_beta_a_rostami']:.2f} (tese) {q['sal_no_lugar_beta_a_tese']:.2f} aparente {q.get('sal_no_lugar_beta_a_aparente_100000')} seca {q['fracao_seca']:.3f} sig_s {q['sigma_s_medio']:.5f} max {q['sigma_s_max']:.5f}")
P("Yusof produto: " + str(yus["produto"]))
P("Yusof extras: " + str({k: v for k, v in yus.items() if k in ('100000_sem_finos', 'extras_erro')}))
open(f"{c8.RES}/ajuste_resumo.md", "w").write("```\n" + "\n".join(L) + "\n```\n")
print("\n".join(L))
