# -*- coding: utf-8 -*-
"""Numeros do caso base para gera_numeros.py, a partir de resultados/skin.json e resultados/verificacao_sensibilidade.json,
e as tabelas do material suplementar (../tabelas/*.tex): convergencia de malha e de passo, e sensibilidade."""
import math
import numpy as np
import comum_an as ca

le = lambda n: ca.json.load(open(ca.OUT / n, encoding="utf-8"))
TAB = ca.RP.TABELAS


def acrescenta(p, sci, texto, N):
    K = le("skin.json")
    V = le("verificacao_sensibilidade.json")
    base = V["base"]
    assert K["origem_caso_base"].endswith("/" + base), (K["origem_caso_base"], base)
    r = V["rodadas"][base]
    o = f"verificacao_sensibilidade.json: rodadas.{base}."
    # ---------------------------------------------------------------- numerica e verificacao
    texto("nPassos", f"{r['passos']:,}".replace(",", "\\,"), r["passos"], o + "passos")
    p("tempoMin", r["tempo_s"] / 60.0, 0, o + "tempo_s")
    sci("errSal", abs(r["salt_err"]), 1, o + "salt_err"); sci("errFinos", abs(r["fines_err"]), 1, o + "fines_err")
    p("aguaDefeito", 100 * r["water_err"], 1, o + "water_err", sinal=True)
    dp = r["defeito_parcelas"]
    p("aguaPoroAberto", 100 * dp["poro_aberto"], 1, o + "defeito_parcelas.poro_aberto", sinal=True)
    p("aguaFinos", 100 * (dp["finos_destacados"] + dp["finos_gerados_pela_dissolucao_em_suspensao_ou_retidos"]), 1, o + "defeito_parcelas.finos_*", sinal=True)
    p("vChoqueWelge", r["welge"]["velocidade_por_PVI"], 0, o + "welge.velocidade_por_PVI"); p("vChoque", r["v_choque_simulada"], 0, o + "v_choque_simulada")
    p("SgChoque", r["welge"]["S_g_choque"], 3, o + "welge.S_g_choque"); p("chegadaChoque", 100.0 / r["v_choque_simulada"], 2, "100 / v_choque_simulada")
    p("vD", r["v_D_7a10"], 3, o + "v_D_7a10"); p("vRH", r["v_RH_CO2"], 3, o + "v_RH_CO2"); p("vDinicio", r["v_D_1a4"], 3, o + "v_D_1a4")
    p("nSecarSim", 100.0 / r["v_D_7a10"], 0, "100 / v_D_7a10")
    sci("razaoFrentes", r["v_D_7a10"] / r["v_choque_simulada"], 1, "v_D_7a10 / v_choque_simulada")
    p("xD", r["x_D"], 2, o + "x_D")
    p("sigmaPlato", r["sigma_s_patamar"], 4, o + "sigma_s_patamar"); p("sigmaRH", r["sigma_s_RH"], 4, o + "sigma_s_RH")
    p("tetoFechado", r["teto_celula_fechada"], 4, o + "teto_celula_fechada")
    p("platoSobreTeto", 100 * (r["sigma_s_patamar"] / r["teto_celula_fechada"] - 1), 0, "sigma_s_patamar / teto_celula_fechada - 1")
    ea = r["estado_a_frente"]
    p("SlFrente", ea["S_l"], 3, o + "estado_a_frente.S_l"); p("omegaFrente", r["omega_sobre_cs_a_frente"], 3, o + "omega_sobre_cs_a_frente")
    p("omegaBifasica", r["omega_bifasica_referencia_sobre_cs"], 3, o + "omega_bifasica_referencia_sobre_cs")
    p("SlCristaliza", ea["S_l"] * r["omega_sobre_cs_a_frente"], 2, "estado_a_frente.S_l x omega/c_s: saturacao em que a salmoura a frente atinge c_s")
    # ---------------------------------------------------------------- onde os solidos ficam
    p("cfPulso", r["c_f_pulso"], 4, o + "c_f_pulso"); p("sigmaFLonge", r["sigma_f_longe"], 4, o + "sigma_f_longe")
    p("sigmaFMax", r["sigma_f_max"], 4, o + "sigma_f_max"); p("xSigmaFMax", r["x_sigma_f_max"], 2, o + "x_sigma_f_max")
    p("invFinosMax", r["inventario_total_de_finos_max"], 4, o + "inventario_total_de_finos_max")
    p("invFinosRazao", r["inventario_total_de_finos_max"] / 0.004, 1, "inventario_total_de_finos_max / sigma_ai")
    p("phiMin", r["phi_min"], 3, o + "phi_min"); p("DeltaMax", r["Delta_max"], 4, o + "Delta_max")
    p("DeltaMaxPoro", 100 * r["Delta_max"] / 0.30, 0, o + "Delta_max / phi_0")
    sci("capturaComSal", max(r["captura_de_finos_em_celulas_com_sal"], 1e-30), 0, o + "captura_de_finos_em_celulas_com_sal")
    p("finosNaRegiaoSeca", 100 * r["fracao_dos_finos_retidos_na_regiao_seca"], 0, o + "fracao_dos_finos_retidos_na_regiao_seca")
    # ---------------------------------------------------------------- skin
    c, s = K["pvi10"]["ajustado"], K["pvi10"]["ajustado_limite_superior"]
    o = "skin.json: pvi10.ajustado."
    for mapa, M in (("linear", "Lin"), ("volume", "Vol")):
        q, qs = c[mapa], s[mapa]
        p("s" + M, q["s"], 2, o + mapa + ".s"); p("s" + M + "Sup", qs["s"], 2, "skin.json: pvi10.ajustado_limite_superior." + mapa + ".s")
        p("sal" + M, q["s_sal"], 2, o + mapa + ".s_sal"); p("finos" + M, q["s_finos"], 2, o + mapa + ".s_finos")
        p("diss" + M, q["s_kc_dissolucao"], 2, o + mapa + ".s_kc_dissolucao", sinal=True)
        p("sSemDiss" + M, q["s_sem_dissolucao"], 2, o + mapa + ".s_sem_dissolucao"); p("sSemDiss" + M + "Sup", qs["s_sem_dissolucao"], 2, "idem, limite superior")
        p("sap" + M, q["s_ap"], 2, o + mapa + ".s_ap"); p("sapZero" + M, q["s_ap_sem_dano"], 2, o + mapa + ".s_ap_sem_dano")
        p("danoAp" + M, q["dano_em_s_ap"], 2, o + mapa + ".dano_em_s_ap"); p("sapKrg" + M, q["s_ap_krg_estendido"], 2, o + mapa + ".s_ap_krg_estendido")
        p("danoApKrg" + M, q["dano_em_s_ap_krg_estendido"], 3, o + mapa + ".dano_em_s_ap_krg_estendido")
        sci("apBs" + M, q["ap_b_s"], 1, o + mapa + ".ap_b_s"); sci("apBf" + M, q["ap_b_f"], 1, o + mapa + ".ap_b_f")
        p("deltaSapDezBs" + M, 10 * q["ap_b_s"], 3, "10 x " + o + mapa + ".ap_b_s")
        f = K["frente_e_forma_fechada"][mapa]
        p("rD" + M, f["r_D_sobre_r_w"], 1, "skin.json: frente_e_forma_fechada." + mapa + ".r_D_sobre_r_w")
        p("salFechado" + M, f["s_sal_forma_fechada"], 2, "skin.json: frente_e_forma_fechada." + mapa + ".s_sal_forma_fechada")
        p("pesoPrimeiraCelula" + M, 100 * f["peso_da_primeira_celula"], 0, "skin.json: frente_e_forma_fechada." + mapa + ".peso_da_primeira_celula")
    ff = K["frente_e_forma_fechada"]
    p("kSeco", ff["k_k0_regiao_seca"], 2, "skin.json: frente_e_forma_fechada.k_k0_regiao_seca"); p("danoSeco", ff["k0_k_menos_1"], 2, "skin.json: frente_e_forma_fechada.k0_k_menos_1")
    p("salTodoSeco", ff["linear"]["s_sal_dominio_todo_seco"], 2, "skin.json: frente_e_forma_fechada.linear.s_sal_dominio_todo_seco")
    p("jLin", c["linear"]["J_linear"], 3, o + "linear.J_linear"); p("jLinZero", c["linear"]["J_linear_sem_dano"], 3, o + "linear.J_linear_sem_dano")
    m = K["mobilidades"]
    p("razaoMobSeca", m["lam0_sobre_lam_seca_modelo"], 2, "skin.json: mobilidades.lam0_sobre_lam_seca_modelo")
    p("razaoMobSecaUm", m["lam0"] / m["lam_seca_krg_1"], 3, "skin.json: mobilidades.lam0 / lam_seca_krg_1")
    p("razaoMobMedia", m["lam0_sobre_lam_media"], 2, "skin.json: mobilidades.lam0_sobre_lam_media")
    # series: skin aparente em tres instantes
    S = K["series"]
    pv = np.array(S["pvi"])
    at = lambda chave, t: S[chave][int(np.argmin(np.abs(pv - t)))]
    for rot, t in (("Ini", 0.02), ("Um", 1.0)):
        p("sapLin" + rot, at("ajustado|linear|s_ap", t), 1, f"skin.json: series.ajustado|linear|s_ap em PVI {t}")
    p("sapLinChegada", at("ajustado|linear|s_ap", 100.0 / r["v_choque_simulada"]), 1, "idem, na chegada do choque")
    # crescimento no tempo (forma fechada, mapa de volume): 1 e 30 anos a 1 Mt/ano por 50 m
    rho = le("tempo_de_secagem.json")["estados"]["TCB"]["rho_CO2_PR"]
    q_m = 1.0e9 / rho / 50.0
    vD = r["v_D_7a10"] / 100.0
    rD = lambda anos: math.sqrt(0.1 ** 2 + vD * q_m * anos / (math.pi * 0.30))
    for rot, anos in (("UmAno", 1.0), ("TrintaAnos", 30.0)):
        p("rD" + rot, rD(anos), 0, f"sqrt(r_w^2 + v_D Q t / (pi h phi_0)), t = {anos:g} anos, 1 Mt/ano por 50 m")
        p("sal" + rot, ff["k0_k_menos_1"] * math.log(rD(anos) / 0.1), 1, f"(k0/k - 1) ln(r_D/r_w) em {anos:g} anos")
    # enriquecimento do deposito: o mesmo sal num raio menor (mapa de volume, PVI 10)
    AJ = ca.json.load(open(ca.R08 / "ajuste.json", encoding="utf-8"))
    bs = AJ["beta_a"]["valor"]
    par = ca.json.load(open(K["origem_caso_base"] + ".json", encoding="utf-8"))["params"]
    rDv = ff["volume"]["r_D"]
    for rot, E in (("Dois", 2.0), ("Tres", 3.0), ("Dez", 10.0)):
        sig = E * ff["sigma_s_patamar"]
        kap = float(ca.kc(np.array([par["porosidade"] - sig]), par)[0] / (1 + bs * sig))
        rE = math.sqrt(0.1 ** 2 + (rDv ** 2 - 0.1 ** 2) / E)
        p("salEnr" + rot, (1 / kap - 1) * math.log(rE / 0.1), 1, f"(k0/k - 1)(E sigma_s) ln(r_E/r_w), E = {E:g}, r_E^2 - r_w^2 = (r_D^2 - r_w^2)/E")
    # coeficientes da literatura com o inventario de 0,04
    if "sigma_ai_004_literatura_pvi10" in K:
        L = K["sigma_ai_004_literatura_pvi10"]
        for mapa, M in (("linear", "Lin"), ("volume", "Vol")):
            p("sLit" + M, L[mapa]["s"], 0, "skin.json: sigma_ai_004_literatura_pvi10." + mapa + ".s"); p("sapLit" + M, L[mapa]["s_ap"], 1, "idem .s_ap")
            p("danoApLit" + M, L[mapa]["dano_em_s_ap"], 1, "idem .dano_em_s_ap")
            p("atenuacaoLit" + M, L[mapa]["dano_em_s_ap"] / L[mapa]["s"], 2, "idem dano_em_s_ap / s")
    if "B0_viscosidades_da_tese_pvi10" in K:
        b0 = K["B0_viscosidades_da_tese_pvi10"]["ajustado"]
        p("sapLinViscAlt", b0["linear"]["s_ap"], 2, "skin.json: B0_viscosidades_da_tese_pvi10.ajustado.linear.s_ap")
        p("sLinViscAlt", b0["linear"]["s"], 2, "idem .s")
    ft = r["frente_tangente"]
    o = f"verificacao_sensibilidade.json: rodadas.{base}."
    p("vDTangente", ft["v_D_por_PVI"], 3, o + "frente_tangente.v_D_por_PVI"); p("SlTangente", ft["S_l"], 3, o + "frente_tangente.S_l")
    p("sigmaTangente", ft["sigma_s"], 4, o + "frente_tangente.sigma_s")
    p("sigmaDesvio", 100 * (1 - r["sigma_s_patamar"] / ft["sigma_s"]), 1, "1 - sigma_s_patamar / frente_tangente.sigma_s")
    fa = r["sigma_f_atras_do_pulso_pvi024"]
    p("sigmaFAtrasMin", fa[0], 4, o + "sigma_f_atras_do_pulso_pvi024[0]"); p("sigmaFAtrasMax", fa[1], 4, o + "sigma_f_atras_do_pulso_pvi024[1]")
    p("razaoRD", ff["volume"]["r_D_sobre_r_w"] / ff["linear"]["r_D_sobre_r_w"], 1, "r_D (volume) / r_D (linear)")
    # fracao do inventario de finos liberada na frente de deslocamento: Eq. menisci (S^B) contra a forma publicada (1 - (1 - S)^B)
    sg = r["welge"]["S_g_choque"]
    for rot, B_ in (("Grande", 1.73), ("Pequeno", 0.15)):
        p("libAqui" + rot, 100 * sg ** B_, 1 if B_ > 1 else 0, f"S_g_choque^B, B = {B_}")
        p("libPub" + rot, 100 * (1 - (1 - sg) ** B_), 0, f"1 - (1 - S_g_choque)^B, B = {B_}")
    p("pesoPrimMil", 100 * r["peso_primeira_celula_volume"], 0, o + "peso_primeira_celula_volume")
    # faixa do skin do sal com o intervalo de beta_s (0 a 21,5), forma fechada, mapa de volume
    BSUP = AJ["beta_a"]["incerteza"]["p97.5"]
    kc0 = float(ca.kc(np.array([par["porosidade"] - ff["sigma_s_patamar"]]), par)[0])
    dn = {"Min": 1 / kc0 - 1, "Max": (1 + BSUP * ff["sigma_s_patamar"]) / kc0 - 1}
    for rot in ("Min", "Max"):
        p("salTrintaAnos" + rot, dn[rot] * math.log(rD(30.0) / 0.1), 1, f"(k0/k - 1) ln(r_D/r_w) em 30 anos, beta_s = {0 if rot == 'Min' else BSUP:g}")
        p("salUmAno" + rot, dn[rot] * math.log(rD(1.0) / 0.1), 1, f"idem em 1 ano")
        p("salFechadoVol" + rot, dn[rot] * ff["volume"]["ln_rD_rw"], 2, f"(k0/k - 1) ln(r_D/r_w) em PVI 10, beta_s = {0 if rot == 'Min' else BSUP:g}")
    p("kSecoMin", 1 / (1 + dn["Max"]), 2, "k/k0 da regiao seca com beta_s no limite superior"); p("kSecoMax", kc0, 2, "k/k0 da regiao seca com beta_s = 0")
    # beta_s no limite superior da faixa dos dados de testemunho seco (49 arredondado para a dezena), forma fechada, mapa de volume
    bdados = float(round(le("fechamentos.json")["rostami"]["medidas_do_sal"]["faixa_beta_ent"][1], -1))
    o50 = "fechamentos.json: rostami.medidas_do_sal.faixa_beta_ent[1] arredondado a dezena (macro betaEntFaixaMax = 49)"
    p("betaSDados", bdados, 0, "limite superior arredondado da faixa dos dados: " + o50)
    dn50 = (1 + bdados * ff["sigma_s_patamar"]) / kc0 - 1
    p("kSecoCinquenta", 1 / (1 + dn50), 2, "kc0/(1 + beta_s sigma_s_patamar), beta_s = macro betaSDados; kc0 = KC(phi_0 - sigma_s_patamar), skin.json: frente_e_forma_fechada.sigma_s_patamar (mesma conta de kSecoMin)")
    p("salFechadoVolCinquenta", dn50 * ff["volume"]["ln_rD_rw"], 1, "(k0/k - 1) ln(r_D/r_w) em PVI 10, beta_s = macro betaSDados (skin.json, como salFechadoVolMax)")
    p("salFechadoVolMinUm", dn["Min"] * ff["volume"]["ln_rD_rw"], 1, "salFechadoVolMin (beta_s = 0) com uma casa, para o destaque 4")
    p("salUmAnoCinquenta", dn50 * math.log(rD(1.0) / 0.1), 1, "(k0/k - 1) ln(r_D/r_w) em 1 ano, beta_s = macro betaSDados (como salUmAnoMax)")
    p("salTrintaAnosCinquenta", dn50 * math.log(rD(30.0) / 0.1), 1, "(k0/k - 1) ln(r_D/r_w) em 30 anos, beta_s = macro betaSDados (como salTrintaAnosMax)")
    # distancia-preservada: queda de pressao no anel e fracao devida ao dano
    lnrs = math.log(par["r_skin"] / par["r_w"])
    p("quedaAnelLin", lnrs + c["linear"]["s_ap"], 2, "ln(r_s/r_w) + s_ap (linear)")
    p("fracDanoLin", 100 * c["linear"]["dano_em_s_ap"] / (lnrs + c["linear"]["s_ap"]), 0, "dano_em_s_ap / (ln(r_s/r_w) + s_ap), linear")
    for rot, t_ in (("Ini", 0.02), ("Um", 1.0)):
        p("sapVol" + rot, at("ajustado|volume|s_ap", t_), 1, f"skin.json: series.ajustado|volume|s_ap em PVI {t_}")
    graduada(p, sci, texto, V, lnrs)
    extras(p, sci, texto, K, V, base)
    tabelas(V, base)


def graduada(p, sci, texto, V, lnrs):
    """Caso base na malha uniforme em ln r (09_revisao_artigo/roda_graduada.py): os numeros do skin no mapa de volume."""
    arq = ca.OUT / "skin_graduada.json"
    if not arq.exists():
        print("sem skin_graduada.json: rode skin_reanalise.py vG1000")
        return
    G = ca.json.load(open(arq, encoding="utf-8"))
    c, s = G["pvi10"]["ajustado"]["volume"], G["pvi10"]["ajustado_limite_superior"]["volume"]
    o = "skin_graduada.json: pvi10.ajustado.volume."
    p("sGrad", c["s"], 2, o + "s"); p("sGradSup", s["s"], 2, "skin_graduada.json: pvi10.ajustado_limite_superior.volume.s")
    p("salGrad", c["s_sal"], 2, o + "s_sal"); p("finosGrad", c["s_finos"], 2, o + "s_finos"); p("dissGrad", c["s_kc_dissolucao"], 2, o + "s_kc_dissolucao", sinal=True)
    p("sSemDissGrad", c["s_sem_dissolucao"], 2, o + "s_sem_dissolucao"); p("sSemDissGradSup", s["s_sem_dissolucao"], 2, "idem, limite superior")
    p("sapGrad", c["s_ap"], 2, o + "s_ap"); p("sapZeroGrad", c["s_ap_sem_dano"], 2, o + "s_ap_sem_dano"); p("danoApGrad", c["dano_em_s_ap"], 2, o + "dano_em_s_ap")
    p("sapKrgGrad", c["s_ap_krg_estendido"], 2, o + "s_ap_krg_estendido"); p("danoApKrgGrad", c["dano_em_s_ap_krg_estendido"], 3, o + "dano_em_s_ap_krg_estendido")
    p("apAGrad", c["ap_a"], 2, o + "ap_a"); sci("apBsGrad", c["ap_b_s"], 1, o + "ap_b_s"); sci("apBfGrad", c["ap_b_f"], 1, o + "ap_b_f")
    p("deltaSapDezBsGrad", 10 * c["ap_b_s"], 2, "10 x " + o + "ap_b_s"); p("deltaSapMilBsGrad", 1000 * c["ap_b_s"], 1, "1000 x " + o + "ap_b_s")
    p("quedaAnelGrad", lnrs + c["s_ap"], 2, "ln(r_s/r_w) + s_ap (volume, malha graduada)")
    p("fracDanoGrad", 100 * c["dano_em_s_ap"] / (lnrs + c["s_ap"]), 0, "dano_em_s_ap / (ln(r_s/r_w) + s_ap), volume, malha graduada")
    p("fracDanoKrgGrad", 100 * c["dano_em_s_ap_krg_estendido"] / (lnrs + c["s_ap_krg_estendido"]), 0, "idem com k_rg estendido")
    f = G["frente_e_forma_fechada"]
    p("xDGrad", f["x_D"], 2, "skin_graduada.json: frente_e_forma_fechada.x_D"); p("rDGrad", f["volume"]["r_D_sobre_r_w"], 1, "idem .volume.r_D_sobre_r_w")
    p("salFechadoGrad", f["volume"]["s_sal_forma_fechada"], 2, "idem .volume.s_sal_forma_fechada")
    S = G["series"]
    pv = np.array(S["pvi"])
    for rot, t_ in (("Ini", 0.02), ("Um", 1.0)):
        p("sapGrad" + rot, S["ajustado|volume|s_ap"][int(np.argmin(np.abs(pv - t_)))], 1, f"skin_graduada.json: series.ajustado|volume|s_ap em PVI {t_}")
    sap = np.array(S["ajustado|volume|s_ap"])
    pos = pv[sap > 0]
    texto("sapGradUltimoPositivo", f"{(pos.max() if pos.size else 0.0):.3f}", float(pos.max()) if pos.size else 0.0, "ultimo PVI amostrado com s_ap > 0 (volume, malha graduada)")
    R = V["rodadas"]
    for rid, rot in (("vG500", "Quinhentas"), ("vG1000", "Mil"), ("vG2000", "DuasMil")):
        if rid in R:
            p("sVolG" + rot, R[rid]["volume"]["s"], 3, f"verificacao_sensibilidade.json: rodadas.{rid}.volume.s")
            p("salVolG" + rot, R[rid]["volume"]["s_sal"], 3, f"idem .s_sal")
            p("vDG" + rot, R[rid]["v_D_7a10"], 3, f"rodadas.{rid}.v_D_7a10")
    gr = [R[k]["cortes"] for k in ("vG500", "vG1000", "vG2000", "vG1000DT001", "vG1000TS002") if k in R]
    p("cortesGMin", min(gr), 0, "rodadas.vG*.cortes, minimo das cinco rodadas em malha uniforme em ln r")
    p("cortesGMax", max(gr), 0, "idem, maximo")
    p("sapZeroKrgGrad", c["s_ap_sem_dano_krg_estendido"], 2, o + "s_ap_sem_dano_krg_estendido")
    kcz = G["pvi10"]["so_kozeny_carman"]["volume"]
    p("sGradKC", kcz["s"], 2, "skin_graduada.json: pvi10.so_kozeny_carman.volume.s")
    p("sSemDissGradKC", kcz["s_sem_dissolucao"], 2, "skin_graduada.json: pvi10.so_kozeny_carman.volume.s_sem_dissolucao")
    if "vG1000TS002" in R:
        p("vDGtau", R["vG1000TS002"]["v_D_7a10"], 3, "rodadas.vG1000TS002.v_D_7a10")
        p("sigmaGtau", R["vG1000TS002"]["sigma_s_patamar"], 4, "rodadas.vG1000TS002.sigma_s_patamar")


def extras(p, sci, texto, K, V, base):
    """Numeros que dependem das variacoes em torno do caso base; cada bloco so entra se a rodada ja existe."""
    R = V["rodadas"]
    r = R[base]
    par = ca.json.load(open(K["origem_caso_base"] + ".json", encoding="utf-8"))["params"]
    dx = par["domain_length"] / par["mesh_cells"]
    p("courant", r["v_choque_simulada"] / 30.0 * par["dt_max"] / dx, 1, "v_choque_simulada / 30 x dt_max / dx")
    p("degrauPVI", dx / r["v_D_7a10"], 2, "dx / v_D_7a10")
    p("aguaDefeitoAbs", abs(100 * r["water_err"]), 1, f"|rodadas.{base}.water_err|")
    p("perdaAgua", 100 * (1 - r["omega_sobre_cs_a_frente"]), 0, "1 - omega/c_s a frente da frente")
    p("primeiraCelula", 100 * (r["sigma_s_primeira_celula"] / r["sigma_s_patamar"] - 1), 0, "sigma_s_primeira_celula / sigma_s_patamar - 1")
    ea = r["estado_a_frente"]
    p("vFrenteUm", 100 * par["c_w"] / (ea["S_l"] * (1 - par["c_g"] - ea["omega"]) + (1 - ea["S_l"]) * par["c_w"]), 3, "Eq. front, theta = 1, S_l e omega a frente da frente")
    p("apA", K["pvi10"]["ajustado"]["linear"]["ap_a"], 2, "skin.json: pvi10.ajustado.linear.ap_a")
    rel = lambda a, b: 100 * abs(a / b - 1)

    def pct(chave, valor, origem):
        """Percentual pequeno: uma casa se >= 0,1; duas se >= 0,01; senao 'less than 0.01'."""
        if valor >= 0.095:
            p(chave, valor, 1, origem)
        elif valor >= 0.0095:
            p(chave, valor, 2, origem)
        else:
            texto(chave, "less than 0.01", valor, origem)
    nw = ca.R09 / "newton_VISC.json"
    if nw.exists() and base == "VISC":
        w = ca.json.load(open(nw, encoding="utf-8"))
        p("itDesl", w["deslocamento_ate_0.3"]["its_media"], 0, "09/newton_VISC.json: deslocamento_ate_0.3.its_media")
        p("itDepois", w["depois_0.4_a_1"]["its_media"], 0, "09/newton_VISC.json: depois_0.4_a_1.its_media")
    if "vN2000" in R:
        f = R["vN2000"]
        pct("convXD", rel(r["x_D"], f["x_D"]), "x_D: caso base contra vN2000"); pct("convSigma", rel(r["sigma_s_patamar"], f["sigma_s_patamar"]), "sigma_s_patamar: idem")
        pct("convSLin", rel(r["linear"]["s"], f["linear"]["s"]), "s linear: idem"); pct("convSVol", rel(r["volume"]["s"], f["volume"]["s"]), "s volume: idem")
        pct("convVD", rel(r["v_D_7a10"], f["v_D_7a10"]), "v_D_7a10: caso base contra vN2000")
        p("quedaSVolB", r["volume"]["s"] - f["volume"]["s"], 3, "s volume: caso base menos vN2000")
        p("pesoPrimDuasMil", 100 * f["peso_primeira_celula_volume"], 0, "rodadas.vN2000.peso_primeira_celula_volume")
    if "vN500" in R:
        f = R["vN500"]
        p("quedaSVolA", f["volume"]["s"] - r["volume"]["s"], 3, "s volume: vN500 menos o caso base")
        p("pesoPrimQuinhentas", 100 * f["peso_primeira_celula_volume"], 0, "rodadas.vN500.peso_primeira_celula_volume")
    if "vDT0005" in R:
        f = R["vDT0005"]
        pct("convDt", max(rel(r["linear"]["s"], f["linear"]["s"]), rel(r["volume"]["s"], f["volume"]["s"])), "s: caso base contra vDT0005 (maior dos dois mapas)")
    if "vTS002" in R:
        f = R["vTS002"]
        pct("efeitoTau", max(rel(f["linear"]["s"], r["linear"]["s"]), rel(f["volume"]["s"], r["volume"]["s"])), "s: vTS002 contra o caso base (maior dos dois mapas)")
    if "vBL00" in R:
        f = R["vBL00"]
        pct("efeitoBlambda", max(rel(f["linear"]["s"], r["linear"]["s"]), rel(f["volume"]["s"], r["volume"]["s"])), "s: vBL00 contra o caso base (maior dos dois mapas)")
    if "vSA040" in R:
        f = R["vSA040"]
        p("aguaInvDez", 100 * f["water_err"], 1, "rodadas.vSA040.water_err", sinal=True)
        p("frenteInvDez", 100 * (f["v_D_7a10"] / r["v_D_7a10"] - 1), 0, "v_D_7a10: vSA040 contra o caso base")
        p("salinidadeInvDez", 100 * (f["omega_sobre_cs_a_frente"] / f["omega_bifasica_referencia_sobre_cs"] - 1), 0, "vSA040: omega a frente / referencia - 1")
        p("finosSAquarenta", f["volume"]["s_finos"], 1, "rodadas.vSA040.volume.s_finos")
    for rid, ch in (("vSA001", "finosSAum"), ("vSA008", "finosSAoito")):
        if rid in R:
            p(ch, R[rid]["volume"]["s_finos"], 2, f"rodadas.{rid}.volume.s_finos")
    grupo = [k for k in ("vX050", "vX000", "vB173", "vLF01", "vLF25", "vBL00", "vBL20", "vTM002", "vTM05") if k in R]
    if len(grupo) == 9:
        fin = [R[k]["volume"]["s_finos"] for k in grupo] + [r["volume"]["s_finos"]]
        p("finosSensMin", min(fin), 2, "minimo de volume.s_finos nas nove variacoes dos parametros dos finos"); p("finosSensMax", max(fin), 2, "maximo, idem")
        tot = [R[k]["volume"]["s"] for k in grupo + (["vCE0"] if "vCE0" in R else [])] + [r["volume"]["s"]]
        p("sSensMin", min(tot), 2, "minimo de volume.s nas variacoes (exceto inventario)"); p("sSensMax", max(tot), 2, "maximo, idem")
    if "vCE0" in R:
        p("sVolSemCe", R["vCE0"]["volume"]["s"], 2, "rodadas.vCE0.volume.s"); p("sLinSemCe", R["vCE0"]["linear"]["s"], 2, "rodadas.vCE0.linear.s")
    # tabela de estados (c_w do PHREEQC e valores publicados)
    T = ca.json.load(open(ca.OUT / "tempo_de_secagem.json", encoding="utf-8"))["estados"]
    f = lambda v, c: f"{v:.{c}f}"
    L = [("TCB", r"50~$^\circ$C, 150~atm, 2.56~mol\,kg$^{-1}$", "base case", "--", 0.558),
         ("KM_1000m_40C_15MPa", r"40~$^\circ$C, 15~MPa, 15~wt\%", r"\citet[Table~3]{kelly_mathias_2018}", "0.001", 0.558),
         ("KM_1500m_60C_20MPa", r"60~$^\circ$C, 20~MPa, 15~wt\%", "the same", "0.002", 0.558),
         ("KM_2000m_80C_25MPa", r"80~$^\circ$C, 25~MPa, 15~wt\%", "the same", "0.004", 0.558),
         ("rostami_50C_160bar", r"50~$^\circ$C, 160~bar, 16.6~wt\%", r"\citet{rostami_etal_2025}", "--", 0.558),
         ("prempeh_120C_400bar", r"120~$^\circ$C, 400~bar, fresh water", r"\citet[p.~9]{Prempeh2026}", "0.09", 0.558),
         ("keykhosravi_22C_300psi", r"22~$^\circ$C, 300~psi, 0.6~M", r"\citet{keykhosravi_etal_2025}", "--", 0.65)]
    lin = []
    for k, est, fonte, pub, S in L:
        q = T[k]
        n = (S * (1 - q["c_g"]) + (1 - S) * q["c_w"]) / q["c_w"]
        cw = f(q["c_w"], 5) if q["c_w"] > 1e-4 else f"${q['c_w'] * 1e5:.1f}\\times10^{{-5}}$"
        nn = f"{n:.0f}" if n < 5000 else f"${n / 10 ** math.floor(math.log10(n)):.1f}\\times10^{{{math.floor(math.log10(n))}}}$"
        lin.append(f"{est} & {fonte} & {pub} & {cw} & {S:g} & {nn} \\\\")
    TAB.mkdir(exist_ok=True)
    (TAB / "estados.tex").write_text("% gerado por analise/numeros_caso_base.py\n" + "\n".join(lin) + "\n", encoding="utf-8")


def tabelas(V, base):
    """Tabelas do material suplementar, prontas para \\input."""
    TAB.mkdir(exist_ok=True)
    R = V["rodadas"]
    f = lambda v, c: f"{v:.{c}f}".replace("-", "$-$")
    # convergencia
    lin = []
    grupos = ((("vN500", "500, 0.04"), (base, "1000, 0.02"), ("vN2000", "2000, 0.01"), ("vDT001", "1000, 0.01"), ("vDT0005", "1000, 0.005")),
              (("vG500", "500, 0.04"), ("vG1000", "1000, 0.02"), ("vG2000", "2000, 0.01"), ("vG1000DT001", "1000, 0.01"))) if base == "VISC" else (((base, "1000, 0.02"),),)
    titulos = ("Uniform in $x$", "Uniform in $\\ln r$ under Eq.~\\eqref{eq:mapping}")
    for g, tit in zip(grupos, titulos):
        if not any(rid in R for rid, _ in g):
            continue
        lin.append(f"    \\multicolumn{{9}}{{@{{}}l}}{{\\emph{{{tit}}}}} \\\\")
        for rid, rot in g:
            if rid in R:
                r = R[rid]
                lin.append(f"    {rot} & {f(r['v_choque_simulada'], 1)} & {f(r['v_D_7a10'], 4)} & {f(r['x_D'], 3)} & {f(1e2 * r['sigma_s_patamar'], 3)} & {f(1e2 * r['sigma_f_max'], 3)} & "
                           f"{f(r['linear']['s'], 3)} & {f(r['volume']['s'], 3)} & {f(r['linear']['s_ap'], 3)} \\\\")
    (TAB / "convergencia.tex").write_text("% gerado por analise/numeros_caso_base.py\n" + "\n".join(lin) + "\n", encoding="utf-8")
    # sensibilidade
    ROT = {"vX050": r"$\chi_g^{f} = 0.5$", "vX000": r"$\chi_g^{f} = 0$", "vB173": r"$B = 1.73$", "vLF01": r"$\lambda_f = 0.1$", "vLF25": r"$\lambda_f = 2.5$",
           "vBL00": r"$b_\lambda = 0$", "vBL20": r"$b_\lambda = 20$", "vTM002": r"$\tau_{\mathrm{men}} = 0.02$", "vTM05": r"$\tau_{\mathrm{men}} = 0.5$",
           "vTS002": r"$\tau_s = 0.02$",
           "vSA001": r"$\sigma_{ai} = 0.001$", "vSA002": r"$\sigma_{ai} = 0.002$", "vSA008": r"$\sigma_{ai} = 0.008$", "vSA040": r"$\sigma_{ai} = 0.04$",
           "vCE0": r"$c_e = 0$ (no dissolution)", "B0": r"$\mu_g = 0.014$, $\mu_\ell = 0.55$"}
    lin = []
    for rid in ([base] + [k for k in ROT if k in R]):
        r = R[rid]
        rot = "base case" if rid == base else ROT[rid]
        lin.append(f"    {rot} & {f(r['x_D'], 2)} & {f(1e2 * r['sigma_f_max'], 2)} & {f(r['x_sigma_f_max'], 1)} & {f(r['phi_min'] / 0.30, 3)} & {f(100 * r['water_err'], 1)} & "
                   f"{f(r['volume']['s_sal'], 2)} & {f(r['volume']['s_finos'], 2)} & {f(r['volume']['s_kc_dissolucao'], 2)} & {f(r['linear']['s'], 2)} & {f(r['volume']['s'], 2)} & "
                   f"{f(r['linear']['s_ap'], 2)} & {f(r['linear']['dano_em_s_ap'], 2)} \\\\")
    (TAB / "sensibilidade.tex").write_text("% gerado por analise/numeros_caso_base.py\n" + "\n".join(lin) + "\n", encoding="utf-8")
