# -*- coding: utf-8 -*-
"""Gera ../numeros.tex: todo numero do artigo que sai dos scripts desta pasta, como \\nvdef{chave}{valor}.

O artigo usa \\nv{chave}. Assim nenhum resultado e transcrito a mao, e trocar a rodada de origem (por exemplo, o caso
base) atualiza texto e figuras juntos. Cada linha de numeros.tex traz, em comentario, o arquivo e o caminho de origem.
Tambem grava resultados/numeros.json (chave -> valor formatado, valor bruto e origem), que a auditoria usa.

Uso: python gera_numeros.py   (depois de skin_reanalise.py, fechamentos.py, tempo_de_secagem.py, rostami_gas.py,
                               verifica_sensibilidade.py)
"""
import math
import comum_an as ca

le = lambda n: ca.json.load(open(ca.OUT / n, encoding="utf-8"))
N = {}                                             # chave -> (texto, bruto, origem)


def p(chave, valor, casas, origem, sinal=False):
    assert chave.isalpha(), chave                  # so letras: vira nome de comando
    assert chave not in N, chave
    t = f"{valor:+.{casas}f}" if sinal else f"{valor:.{casas}f}"
    if float(t) == 0 and valor != 0:
        raise ValueError(f"{chave}: {valor} arredonda para zero com {casas} casas")
    # \\ensuremath: o sinal de menos sai certo em modo texto e em modo matematico
    N[chave] = ("\\ensuremath{-}" + t[1:] if t.startswith("-") else t, valor, origem)


def sci(chave, valor, casas, origem):
    e = math.floor(math.log10(abs(valor)))
    m = valor / 10 ** e
    N[chave] = (f"\\ensuremath{{{m:.{casas}f}\\times10^{{{e}}}}}", valor, origem)


def texto(chave, t, bruto, origem):
    N[chave] = (t, bruto, origem)


def main():
    # ------------------------------------------------------------------ equilibrio e tempo de secagem
    T = le("tempo_de_secagem.json")
    E = T["estados"]
    b = E["TCB"]
    o = "tempo_de_secagem.json: estados.TCB."
    p("omegaZero", b["omega_0"], 4, o + "omega_0"); p("cs", b["c_s"], 4, o + "c_s"); p("cg", b["c_g"], 4, o + "c_g")
    p("cw", b["c_w"], 5, o + "c_w"); p("ce", b["c_e"], 5, o + "c_e"); p("msat", b["m_sat_co2"], 2, o + "m_sat_co2")
    p("mCO", b["m_CO2"], 3, o + "m_CO2"); p("yAgua", b["y_H2O"], 5, o + "y_H2O"); p("VmGas", b["Vm_gas"], 1, o + "Vm_gas")
    p("rhoCO", b["rho_CO2_PR"], 0, o + "rho_CO2_PR"); p("cgGas", b["c_g_base_densidade_do_gas"], 3, o + "c_g_base_densidade_do_gas")
    p("cgDeficit", 100 * (1 - b["c_g"] / b["c_g_base_densidade_do_gas"]), 0, o + "c_g e c_g_base_densidade_do_gas")
    km = [E[k] for k in ("KM_1000m_40C_15MPa", "KM_1500m_60C_20MPa", "KM_2000m_80C_25MPa")]
    for ch, q in zip(("cwKMa", "cwKMb", "cwKMc"), km):
        p(ch, q["c_w"], 4, "tempo_de_secagem.json: estados.KM_*.c_w")
    p("cgKMmin", min(q["c_g_base_densidade_do_gas"] for q in km), 3, "tempo_de_secagem.json: estados.KM_*.c_g_base_densidade_do_gas")
    p("cgKMmax", max(q["c_g_base_densidade_do_gas"] for q in km), 3, "idem")
    p("cwPrempeh", E["prempeh_120C_400bar"]["c_w"], 4, "tempo_de_secagem.json: estados.prempeh_120C_400bar.c_w")
    p("razaoPrempeh", 0.09 / E["prempeh_120C_400bar"]["c_w"], 0, "0,09 / estados.prempeh_120C_400bar.c_w")
    p("razaoKamyabi", 0.05 / b["c_w"], 0, "0,05 / estados.TCB.c_w")
    sci("cwLab", E["keykhosravi_22C_300psi"]["c_w"], 1, "tempo_de_secagem.json: estados.keykhosravi_22C_300psi.c_w")
    sci("nLab", E["keykhosravi_22C_300psi"]["N_secar_S_065"], 0, "idem .N_secar_S_065")
    p("cwRostami", E["rostami_50C_160bar"]["c_w"], 5, "tempo_de_secagem.json: estados.rostami_50C_160bar.c_w")
    S, cw, cg = 0.558, b["c_w"], b["c_g"]
    om = b["omega_0"] * (1 - cw - cg) / (1 - cw)                 # salinidade da salmoura bifasica (volume de halita por volume)
    den = lambda th, s=S, c=cw: s * (1 - cg - th * om) + (1 - s) * c
    p("vSol", 100 * cw / den(0), 3, "Eq. front com S_wr = 0,558, theta = 0 e as constantes de estados.TCB")
    p("vCry", 100 * cw / den(1), 3, "idem, theta = 1")
    p("nSol", den(0) / cw, 0, "idem, 1/v_D"); p("nCry", den(1) / cw, 0, "idem")
    p("nKamyabi", den(0, c=0.05) / 0.05, 1, "Eq. front com c_w = 0,05, S_wr = 0,558, theta = 0")
    p("cwQuatro", b["c_w"], 6, o + "c_w (quatro algarismos, para as tabelas)")
    qp = E["prempeh_120C_400bar"]
    p("nPrempeh", (S * (1 - qp["c_g"]) + (1 - S) * qp["c_w"]) / qp["c_w"], 0, "Eq. front, theta = 0, S_wr = 0,558, com c_w e c_g de estados.prempeh_120C_400bar")
    sci("nLabFino", E["keykhosravi_22C_300psi"]["N_secar_S_065"], 1, "tempo_de_secagem.json: estados.keykhosravi_22C_300psi.N_secar_S_065")
    # escala fisica do mapa de volume
    pv = math.pi * (10.0 ** 2 - 0.1 ** 2) * 0.30
    p("pvAnel", pv, 1, "pi (r_s^2 - r_w^2) phi_0, r_w = 0,1 m, r_s = 10 m, phi_0 = 0,30")
    q_m3 = 1.0e9 / b["rho_CO2_PR"] / 50.0                         # m3 por ano por metro de espessura
    p("diasDezPVI", 10 * pv / q_m3 * 365.25, 1, "10 pvAnel / (1 Mt/ano / rhoCO / 50 m)")
    texto("QporMetro", f"{q_m3:.0f}", q_m3, "1 Mt/ano / rhoCO / 50 m, em m3/ano por metro")
    p("unidadeTempoMin", 10 * pv / q_m3 * 365.25 * 1440.0 / 300.0, 0, "diasDezPVI x 1440 / 300 (dez volumes porosos = 300 unidades de tempo)")
    # numero capilar de Kelly e Mathias (2018, Eq. 2.18): Ca = Q0 mu_CO2 / (4 pi H k Pc0), com k = 1e-13 m2 e Pc0 = 19,6 kPa do exemplo deles
    p("caExemplo", q_m3 / (365.25 * 86400.0) * 0.060e-3 / (4 * math.pi * 1.0e-13 * 19.6e3), 1, "Q mu_g / (4 pi h k Pc0): Q/h = QporMetro, mu_g = 0,060 mPa s, k = 1e-13 m2, Pc0 = 19,6 kPa")

    # ------------------------------------------------------------------ fechamentos (Rostami e Bacci)
    F = le("fechamentos.json")
    R, B = F["rostami"], F["bacci"]
    m = R["medido"]
    o = "fechamentos.json: rostami."
    p("kEnt", m["k_ent"], 3, o + "medido.k_ent"); p("kSai", m["k_sai"], 3, o + "medido.k_sai"); p("kComp", m["k_comp"], 3, o + "medido.k_comp")
    p("kEntLimpo", m["k_ent_ref_limpo"], 3, o + "medido.k_ent_ref_limpo"); p("kSaiLimpo", m["k_sai_ref_limpo"], 3, o + "medido.k_sai_ref_limpo")
    p("kCompLimpo", m["k_comp_ref_limpo"], 3, o + "medido.k_comp_ref_limpo")
    texto("dpComp", f"{R['desvios']['composto_abs_independente']:.3f}--{R['desvios']['composto_abs_correlacionado']:.3f}",
          [R["desvios"]["composto_abs_independente"], R["desvios"]["composto_abs_correlacionado"]], o + "desvios.composto_abs_*")
    p("betaS", R["beta_s_publicado"], 1, o + "beta_s_publicado")
    AJ = ca.json.load(open(ca.R08 / "ajuste.json", encoding="utf-8"))
    p("betaSsup", AJ["beta_a"]["incerteza"]["p97.5"], 1, "08/ajuste.json: beta_a.incerteza.p97.5")
    e = R["estimativas_estruturais"]
    p("betaNdois", e["n_2"], 1, o + "estimativas_estruturais.n_2"); p("betaNquatro", e["n_4"], 1, o + "estimativas_estruturais.n_4")
    p("nZero", R["n_que_zera_beta_s"], 1, o + "n_que_zera_beta_s")
    p("betaSwrMin", min(e["S_wr_0418"], e["S_wr_0544"]), 1, o + "estimativas_estruturais.S_wr_*"); p("betaSwrMax", max(e["S_wr_0418"], e["S_wr_0544"]), 1, "idem")
    p("betaSoNaCl", e["so_NaCl"], 1, o + "estimativas_estruturais.so_NaCl"); p("betaDphi", e["dphi_medido_composto"], 1, o + "estimativas_estruturais.dphi_medido_composto")
    p("betaLimpo", e["referencia_limpa"], 1, o + "estimativas_estruturais.referencia_limpa")
    p("betaEstMin", min(e.values()), 0, o + "envelope_estrutural"); p("betaEstMax", max(e.values()), 0, "idem")
    p("kNulo", R["so_kozeny_carman"]["k_comp"], 3, o + "so_kozeny_carman.k_comp")
    p("zNuloCorr", R["nulo_composto_correlacionado"]["z"], 1, o + "nulo_composto_correlacionado.z"); p("zNuloInd", R["nulo_composto_independente"]["z"], 1, o + "nulo_composto_independente.z")
    p("kMil", AJ["rostami"]["previsoes"]["classe_b_dependentes_de_beta"]["k_comp"]["modelo_beta_tese_1000"], 3, "08/ajuste.json: rostami.previsoes.classe_b.k_comp.modelo_beta_tese_1000")
    d2 = R["dois_plugues_sigma_modelo"]
    p("kEntMod", AJ["rostami"]["central"]["k_ent"], 3, "08/ajuste.json: rostami.central.k_ent"); p("kSaiMod", AJ["rostami"]["central"]["k_sai"], 3, "08/ajuste.json: rostami.central.k_sai")
    p("resEnt", d2["residuo_ent_dp"], 1, o + "dois_plugues_sigma_modelo.residuo_ent_dp"); p("resSai", d2["residuo_sai_dp"], 1, o + "dois_plugues_sigma_modelo.residuo_sai_dp")
    p("chiPlugues", d2["chi2_min"], 1, o + "dois_plugues_sigma_modelo.chi2_min"); p("betaDoisPlugues", d2["beta_s"], 1, o + "dois_plugues_sigma_modelo.beta_s")
    fm = R["fechamento_direto_sigma_medido"]
    p("betaEntMedido", fm["beta_s_implicito"]["ent"], 1, o + "fechamento_direto_sigma_medido.beta_s_implicito.ent")
    p("betaSaiMedido", fm["beta_s_implicito"]["sai"], 1, o + "fechamento_direto_sigma_medido.beta_s_implicito.sai")
    p("betaConjMedido", fm["ajuste_conjunto_beta_s"], 1, o + "fechamento_direto_sigma_medido.ajuste_conjunto_beta_s")
    p("chiMedido", fm["chi2_min"], 1, o + "fechamento_direto_sigma_medido.chi2_min"); p("pMedido", fm["p_1gl"], 2, o + "fechamento_direto_sigma_medido.p_1gl")
    a = B["colunas_de_porcentagem"]
    o = "fechamentos.json: bacci.colunas_de_porcentagem."
    p("rmsBacciNulo", a["KC_n3_beta_0"]["rms"], 3, o + "KC_n3_beta_0.rms"); p("betaBacci", a["KC_n3_mais_beta"]["beta_s"], 1, o + "KC_n3_mais_beta.beta_s")
    p("rmsBacciBeta", a["KC_n3_mais_beta"]["rms"], 3, o + "KC_n3_mais_beta.rms"); p("nBacci", a["KC_n_livre"]["n"], 1, o + "KC_n_livre.n")
    p("rmsBacciN", a["KC_n_livre"]["rms"], 3, o + "KC_n_livre.rms"); p("mBacci", a["lei_de_potencia"]["expoente"], 1, o + "lei_de_potencia.expoente")
    p("rmsBacciM", a["lei_de_potencia"]["rms"], 3, o + "lei_de_potencia.rms"); p("BBacci", a["agrupado_sem_KC"]["B"], 0, o + "agrupado_sem_KC.B")
    p("rmsBacciB", a["agrupado_sem_KC"]["rms"], 3, o + "agrupado_sem_KC.rms")
    p("rmsBacciAjustado", a[f"KC_n3_beta_{R['beta_s_publicado']:.4g}"]["rms"], 3, o + "KC_n3_beta_<ajustado>.rms"); p("rmsBacciMil", a["KC_n3_beta_1000"]["rms"], 3, o + "KC_n3_beta_1000.rms")
    pr = B["previsao_para_o_composto_de_Rostami"]["sigma_medido"]
    o = "fechamentos.json: bacci.previsao_para_o_composto_de_Rostami.sigma_medido."
    p("prevKCtres", fm["so_KC"]["comp"], 3, "fechamentos.json: rostami.fechamento_direto_sigma_medido.so_KC.comp")
    p("prevBeta", pr["KC_n3_mais_beta"], 3, o + "KC_n3_mais_beta"); p("prevN", pr["KC_n_livre"], 3, o + "KC_n_livre")
    p("prevM", pr["lei_de_potencia"], 3, o + "lei_de_potencia"); p("prevB", pr["agrupado_sem_KC"], 3, o + "agrupado_sem_KC")
    p("prevVP", pr["verma_pruess"], 3, o + "verma_pruess"); p("prevVPpm", pr["verma_pruess_PM2009"], 3, o + "verma_pruess_PM2009")
    p("rmsBacciVP", a["verma_pruess"]["rms"], 3, "fechamentos.json: bacci.colunas_de_porcentagem.verma_pruess.rms")
    p("rmsBacciVPpm", a["verma_pruess_PM2009"]["rms"], 2, "fechamentos.json: bacci.colunas_de_porcentagem.verma_pruess_PM2009.rms")
    p("phirBacci", a["verma_pruess"]["phi_r"], 2, "fechamentos.json: bacci.colunas_de_porcentagem.verma_pruess.phi_r")
    ps = B["previsao_em_serie_para_Rostami"]
    o = "fechamentos.json: bacci.previsao_em_serie_para_Rostami."
    for ch, k in (("serieKCtres", "KC_n3"), ("serieBeta", "KC_n3_mais_beta"), ("serieN", "KC_n_livre"), ("serieM", "lei_de_potencia"),
                  ("serieB", "agrupado_sem_KC"), ("serieVP", "verma_pruess"), ("serieVPpm", "verma_pruess_PM2009")):
        p(ch, ps[k]["serie"], 3, o + k + ".serie")
    um = [ps[k]["desvios_abaixo_do_medido"] for k in ("KC_n3_mais_beta", "KC_n_livre", "lei_de_potencia", "agrupado_sem_KC")]
    p("desvioSerieMin", min(um), 1, o + "*.desvios_abaixo_do_medido, minimo dos quatro fechamentos de um parametro")
    p("desvioSerieMax", max(um), 1, "idem, maximo")
    p("dpCompMin", R["desvios"]["composto_abs_independente"], 3, "fechamentos.json: rostami.desvios.composto_abs_independente")
    p("dpCompMax", R["desvios"]["composto_abs_correlacionado"], 3, "fechamentos.json: rostami.desvios.composto_abs_correlacionado")
    ms = R["medidas_do_sal"]
    o = "fechamentos.json: rostami.medidas_do_sal."
    p("sigmaEntMin", ms["faixa_sigma_ent"][0], 4, o + "faixa_sigma_ent[0]"); p("sigmaEntMax", ms["faixa_sigma_ent"][1], 4, o + "faixa_sigma_ent[1]")
    p("sigmaSaiMin", ms["faixa_sigma_sai"][0], 4, o + "faixa_sigma_sai[0]"); p("sigmaSaiMax", ms["faixa_sigma_sai"][1], 4, o + "faixa_sigma_sai[1]")
    p("betaEntFaixaMin", ms["faixa_beta_ent"][0], 0, o + "faixa_beta_ent[0]"); p("betaEntFaixaMax", ms["faixa_beta_ent"][1], 0, o + "faixa_beta_ent[1]")
    p("betaSaiFaixaMin", ms["faixa_beta_sai"][0], 0, o + "faixa_beta_sai[0]"); p("betaSaiFaixaMax", ms["faixa_beta_sai"][1], 0, o + "faixa_beta_sai[1]")
    rz = ms["razao_ent_sobre_sai"]
    p("razaoSalPoros", rz["perda_de_porosidade"], 1, o + "razao_ent_sobre_sai.perda_de_porosidade")
    p("razaoSalLimpeza", rz["solidos_removidos_na_limpeza"], 1, o + "razao_ent_sobre_sai.solidos_removidos_na_limpeza")
    p("razaoSalMassa", rz["ganho_de_massa_como_halita"], 1, o + "razao_ent_sobre_sai.ganho_de_massa_como_halita")
    p("massaEnt", ms["ent"]["massa_ganha_g"], 2, o + "ent.massa_ganha_g"); p("massaSai", ms["sai"]["massa_ganha_g"], 2, o + "sai.massa_ganha_g")
    p("perdaKEnt", 100 * ms["ent"]["perda_de_k"], 0, o + "ent.perda_de_k"); p("perdaKSai", 100 * ms["sai"]["perda_de_k"], 0, o + "sai.perda_de_k")
    p("danoPorMassa", ms["dano_por_unidade_de_massa_ent_sobre_sai"], 1, o + "dano_por_unidade_de_massa_ent_sobre_sai")
    p("betaEntLimpeza", ms["ent"]["beta_s_ref_inicial"]["solidos_removidos_na_limpeza"], 0, o + "ent.beta_s_ref_inicial.solidos_removidos_na_limpeza")
    p("betaSaiLimpeza", ms["sai"]["beta_s_ref_inicial"]["solidos_removidos_na_limpeza"], 0, o + "sai.beta_s_ref_inicial.solidos_removidos_na_limpeza")
    p("densidadeRemovida", 0.5 * (ms["ent"]["densidade_do_removido"] + ms["sai"]["densidade_do_removido"]), 1, o + "{ent,sai}.densidade_do_removido, media")
    p("swControleEnt", ms["ent"]["Sw_controle"], 2, o + "ent.Sw_controle"); p("swControleSai", ms["sai"]["Sw_controle"], 2, o + "sai.Sw_controle")
    p("salInSituControle", 100 * (ms["sal_in_situ_sai_sobre_ent_pelo_controle"] - 1), 0, o + "sal_in_situ_sai_sobre_ent_pelo_controle - 1")
    ip = R["incerteza_do_porosimetro"]
    o = "fechamentos.json: rostami.incerteza_do_porosimetro."
    p("betaEntDp", ip["ent"]["linear"]["dp"], 1, o + "ent.linear.dp"); p("betaSaiDp", ip["sai"]["linear"]["dp"], 1, o + "sai.linear.dp")
    p("betaConjPoro", ip["conjunto_linear"]["beta"], 1, o + "conjunto_linear.beta"); p("betaConjPoroDp", ip["conjunto_linear"]["dp"], 1, o + "conjunto_linear.dp")
    p("pConjPoro", ip["conjunto_linear"]["p_1gl"], 2, o + "conjunto_linear.p_1gl")
    p("dpPerdaPhiEnt", 100 * ip["ent"]["dp_relativo_da_perda"], 0, o + "ent.dp_relativo_da_perda"); p("dpPerdaPhiSai", 100 * ip["sai"]["dp_relativo_da_perda"], 0, o + "sai.dp_relativo_da_perda")
    # coeficiente agrupado: os seis pontos secos (dois plugues com sigma medido, quatro ciclos)
    Bs = [R["coeficiente_agrupado"]["ent_sigma_medido"], R["coeficiente_agrupado"]["sai_sigma_medido"]] + a["agrupado_sem_KC"]["B_por_ciclo"]
    p("BMin", min(Bs), 0, "fechamentos.json: rostami.coeficiente_agrupado.{ent,sai}_sigma_medido e bacci...B_por_ciclo (minimo)")
    p("BMax", max(Bs), 0, "idem (maximo)")
    # exemplo de Kamyabi: a = 0,01671 (p. 10); sigma_s = a rho_w phi / rho_halita, com rho_w = 1000 kg/m3 e phi = 0,30
    sk = 0.01671 * 1000.0 * 0.30 / 2165.0
    p("sigmaKamyabi", sk, 4, "0,01671 x 1000 x 0,30 / 2165 (Kamyabi p. 10; fracao massica; phi = 0,30)")
    texto("BKamyabi", f"{round(1000 * 0.01671 / sk, -2):.0f}", 1000 * 0.01671 / sk, "1000 x 0,01671 / sigmaKamyabi")
    p("danoMin", min(Bs) * sk, 2, "BMin x sigmaKamyabi"); p("danoMax", max(Bs) * sk, 2, "BMax x sigmaKamyabi")

    # ------------------------------------------------------------------ permeabilidade ao CO2 no ensaio
    G = le("rostami_gas.json")
    p("kGasImpl", G["como_implementado"]["pvi200"], 2, "rostami_gas.json: como_implementado.pvi200")
    p("kGasLinA", G["krg_linear_ate_1"]["pvi130"], 2, "rostami_gas.json: krg_linear_ate_1.pvi130"); p("kGasLinB", G["krg_linear_ate_1"]["pvi200"], 2, "rostami_gas.json: krg_linear_ate_1.pvi200")

    # ------------------------------------------------------------------ caso base (rodadas da revisao)
    try:
        import numeros_caso_base
        numeros_caso_base.acrescenta(p, sci, texto, N)
    except (FileNotFoundError, ModuleNotFoundError) as e:
        print("caso base ainda sem resultados:", e)

    # ------------------------------------------------------------------ MRST e pressao capilar (versao 0.4)
    if (ca.OUT / "mrst.json").exists():
        bloco_mrst(p, sci, texto)
    else:
        print("sem resultados/mrst.json: rode mrst.py")

    with open(ca.RP.NUMEROS_TEX, "w", encoding="utf-8") as fh:
        fh.write("% Gerado por analise/gera_numeros.py. Nao editar a mao: rode o script.\n")
        for k in sorted(N):
            fh.write(f"\\nvdef{{{k}}}{{{N[k][0]}}}% {N[k][2]}\n")
    ca.grava("numeros.json", {k: {"texto": v[0], "bruto": v[1], "origem": v[2]} for k, v in N.items()})
    print(len(N), "numeros")
    for k in sorted(N):
        print(f"  {k:18s} {N[k][0]:>22s}   {N[k][2][:90]}")


def bloco_mrst(p, sci, texto):
    """Comparacao com o MRST e pressao capilar (resultados/mrst.json, de mrst.py): macros e tabelas do suplemento
    (../tabelas/mrst_*.tex)."""
    M = le("mrst.json")
    o = "mrst.json: "
    # ---------------------------------------------------------------- termodinamica
    tm = M["termo"]
    p("cwMrst", tm["mrst_spycher_pruess"]["c_w"], 6, o + "termo.mrst_spycher_pruess.c_w (termo.json: TCB_saltVar1)")
    p("cwMrstDif", 100 * (tm["razao_c_w"] - 1), 1, o + "termo.razao_c_w - 1")
    p("cwMrstSemIonDif", 100 * (tm["razao_c_w_saltVar0"] - 1), 1, o + "termo.razao_c_w_saltVar0 - 1 (opcao saltVar = 0)")
    # ---------------------------------------------------------------- dominio linear
    L = M["linear"]
    o = "mrst.json: linear."
    p("linXDMrst", L["mrst"]["x_D_10"], 4, o + "mrst.x_D_10"); p("linXDSf", L["saltfines"]["x_D_10"], 4, o + "saltfines.x_D_10")
    p("linVDMrst", L["mrst"]["v_D_7a10"], 5, o + "mrst.v_D_7a10"); p("linVDSf", L["saltfines"]["v_D_7a10"], 5, o + "saltfines.v_D_7a10")
    p("linVDAnal", L["analitico"]["v_D"], 5, o + "analitico.v_D")
    p("linChoqueMrst", L["mrst"]["v_choque"], 2, o + "mrst.v_choque"); p("linChoqueSf", L["saltfines"]["v_choque"], 2, o + "saltfines.v_choque")
    p("linChoqueAnal", L["analitico"]["v_choque"], 1, o + "analitico.v_choque")
    p("linDifSl", L["max_dif_S_l"], 3, o + "max_dif_S_l")
    # ---------------------------------------------------------------- anel radial com sal
    R = M["radial"]
    m, s, an = R["mrst"], R["saltfines"], R["analitico"]
    o = "mrst.json: radial."
    p("radVDMrst", m["v_D_7a10"], 5, o + "mrst.v_D_7a10"); p("radVDSf", s["v_D_7a10"], 5, o + "saltfines.v_D_7a10")
    p("radVDAnal", an["theta1"]["v_D"], 5, o + "analitico.theta1.v_D")
    vq = [f"{R[k]['v_D_7a10']:.4f}" for k in ("mrst_N500", "mrst", "mrst_N2000")]
    assert len(set(vq)) == 1, vq                                    # "0,3008 nas tres malhas"
    p("radVDMrstTres", m["v_D_7a10"], 4, o + "mrst{_N500,,_N2000}.v_D_7a10 (iguais com quatro casas)")
    p("radVDSfQuinhentas", R["saltfines_N500"]["v_D_7a10"], 4, o + "saltfines_N500.v_D_7a10")
    p("radVDSfMil", s["v_D_7a10"], 4, o + "saltfines.v_D_7a10")
    p("radVDSfDuasMil", R["saltfines_N2000"]["v_D_7a10"], 4, o + "saltfines_N2000.v_D_7a10")
    p("radSigmaMrst", m["sigma_s_patamar"], 5, o + "mrst.sigma_s_patamar"); p("radSigmaSf", s["sigma_s_patamar"], 5, o + "saltfines.sigma_s_patamar")
    p("radSigmaAnal", an["theta1"]["sigma_s"], 6, o + "analitico.theta1.sigma_s")
    p("radSMrst", m["s"], 4, o + "mrst.s"); p("radSSf", s["s"], 4, o + "saltfines.s"); p("radSAnal", an["s_fechado_10PVI"], 4, o + "analitico.s_fechado_10PVI")
    p("radSapMrst", m["s_ap_pressao"], 4, o + "mrst.s_ap_pressao"); p("radSapSf", s["s_ap"], 4, o + "saltfines.s_ap")
    p("radSapZeroMrst", m["s_ap_sem_dano_formula"], 4, o + "mrst.s_ap_sem_dano_formula (Eq. 10 nos campos da rodada com sal)")
    p("radSapZeroPassivo", R["mrst_agua"]["s_ap_pressao"], 4, o + "mrst_agua.s_ap_pressao (rodada com sal passivo, theta = 0, sem dano)")
    p("radSapZeroSf", s["s_ap_sem_dano"], 4, o + "saltfines.s_ap_sem_dano")
    p("radDanoMrst", m["dano_em_s_ap_pressao"], 4, o + "mrst.dano_em_s_ap_pressao"); p("radDanoSf", s["dano_em_s_ap"], 4, o + "saltfines.dano_em_s_ap")
    p("radSapKrgMrst", R["mrst_krg"]["s_ap_pressao"], 4, o + "mrst_krg.s_ap_pressao"); p("radSapKrgSf", R["saltfines_krg"]["s_ap"], 4, o + "saltfines_krg.s_ap")
    p("radPesoMrst", R["peso_do_dano_mrst"], 3, o + "peso_do_dano_mrst = mrst.dano_em_s_ap_pressao / mrst.s")
    p("radPesoKrgMrst", R["peso_do_dano_krg_mrst"], 3, o + "peso_do_dano_krg_mrst = mrst_krg.dano_em_s_ap_pressao / mrst_krg.s")
    p("radDifS", R["dif_s_entre_codigos_pct"], 1, o + "dif_s_entre_codigos_pct")
    p("radDifSap", R["dif_s_ap_entre_codigos_pct"], 2, o + "dif_s_ap_entre_codigos_pct")
    p("radDifVD", R["dif_v_D_entre_codigos_pct"], 1, o + "dif_v_D_entre_codigos_pct")
    sci("radErroCO", m["co2_erro_rel_max"], 0, o + "mrst.co2_erro_rel_max"); sci("radErroSal", m["sal_erro_rel_max"], 0, o + "mrst.sal_erro_rel_max")
    # ---------------------------------------------------------------- caso base com pressao capilar
    C = M["capilar_base"]
    B = C["rodadas"]
    o = "mrst.json: capilar_base."
    p("caBase", C["Ca"], 2, o + "Ca (P.Ca de base_2p35.mat)"); p("pcZeroBase", C["Pc0_kPa"], 1, o + "Pc0_kPa")
    p("kBaseMd", C["k0_mD"], 0, o + "k0_mD")
    p("capSInf", B["inf"]["s"], 3, o + "rodadas.inf.s"); p("capSBase", B["2p35"]["s"], 3, o + "rodadas.2p35.s")
    p("capSTresDec", B["0p3"]["s"], 2, o + "rodadas.0p3.s (depende da malha)"); p("capSDoisDec", B["0p2"]["s"], 2, o + "rodadas.0p2.s (entupimento)")
    for c, rot, casas in (("2p35", "Base", 1), ("1", "Um", 1), ("0p5", "Meio", 0), ("0p3", "TresDec", 0)):
        p("capSPct" + rot, 100 * (B[c]["s_sobre_inf"] - 1), casas, o + f"rodadas.{c}.s_sobre_inf - 1")
    for c, rot in (("inf", "Inf"), ("2p35", "Base"), ("0p5", "Meio"), ("0p3", "TresDec"), ("0p2", "DoisDec")):
        p("capMm" + rot, 100 * B[c]["sal_1mm"], 0, o + f"rodadas.{c}.sal_1mm (fracao do poro, primeira celula)")
        p("capCm" + rot, B[c]["sal_1cm"], 3, o + f"rodadas.{c}.sal_1cm (fracao do poro, dez primeiras celulas)")
    for c, rot in (("0p3", "TresDec"), ("0p2", "DoisDec")):
        p("capPat" + rot, B[c]["C30_local_sobre_inf"], 2, o + f"rodadas.{c}.C30_local_sobre_inf")
        p("capRaio" + rot, 100 * (1 - B[c]["r_D_sobre_inf"]), 0, o + f"1 - rodadas.{c}.r_D_sobre_inf")
    p("capRaioPct", 100 * (1 - B["2p35"]["r_D_sobre_inf"]), 1, o + "1 - rodadas.2p35.r_D_sobre_inf")
    p("capSapBase", B["2p35"]["s_ap_pressao"], 3, o + "rodadas.2p35.s_ap_pressao"); p("capSapInf", B["inf"]["s_ap_pressao"], 3, o + "rodadas.inf.s_ap_pressao")
    p("capSapDoisDec", B["0p2"]["s_ap_pressao"], 2, o + "rodadas.0p2.s_ap_pressao (uma so rodada)")
    p("capCincoPct", C["Ca_correcao_5pct"], 2, o + "Ca_correcao_5pct (interpolacao em ln Ca, de 2,35 a 0,3)")
    p("capDezPct", C["Ca_correcao_10pct"], 1, o + "Ca_correcao_10pct (interpolacao em ln Ca, de 2,35 a 0,3; um algarismo: em 0,5 a malha fina da 3 a 4 % mais)")
    PZ = C["piso_Ca_0p2"]
    assert PZ["celulas_no_piso"] == 1                                 # so a primeira celula (o primeiro milimetro) fica no piso
    p("capPisoFracao", 100 * PZ["fracao_do_skin_no_piso"], 0, o + "piso_Ca_0p2.fracao_do_skin_no_piso")
    sci("capPisoK", PZ["k_k0_min"], 1, o + "piso_Ca_0p2.k_k0_min (k/k0 no piso phi_min/phi_0 = 0,2)")
    p("capEspUm", C["espessura_Ca_1_m"], 0, o + "espessura_Ca_1_m = 50 m x Ca/1"); p("capEspMeio", C["espessura_Ca_0p5_m"], 0, o + "espessura_Ca_0p5_m")
    p("capPrimeiroCm", 100 * C["fracao_do_aumento_do_skin_no_primeiro_cm"], 0, o + "fracao_do_aumento_do_skin_no_primeiro_cm")
    p("capPsiD", C["psi_d"], 0, o + "psi_d = Pcd/Pc0")
    S4 = C["sensibilidades_pvi4"]
    p("capWebbOito", 100 * (S4["Pcd_1e8"]["s_sobre_inf"] - 1), 1, o + "sensibilidades_pvi4.Pcd_1e8.s_sobre_inf - 1")
    p("capWebbNove", 100 * (S4["referencia_Ca2p35"]["s_sobre_inf"] - 1), 1, o + "sensibilidades_pvi4.referencia_Ca2p35.s_sobre_inf - 1")
    assert S4["dif_s_fronteira_pct"] < 1e-3, S4["dif_s_fronteira_pct"]   # "fronteira a 100 m: sem efeito" (diferenca < 0,001 %)
    # teste de malha (2000 contra 1000 celulas, 0,5 a 1,5 VP)
    MA, dm, dv = C["malha"], C["malha_dif_razao_s_pct_por_Ca"], C["malha_dif_max_volumetricas_pct"]
    p("capMalhaBase", dm["2p35"], 1, o + "malha_dif_razao_s_pct_por_Ca.2p35"); p("capMalhaUm", dm["1"], 1, o + "malha_dif_razao_s_pct_por_Ca.1")
    sm = MA["0p5"]["dif_s_sinal_pct"]
    p("capMalhaMeioMin", min(sm), 0, o + "malha.0p5.dif_s_sinal_pct (minimo)"); p("capMalhaMeioMax", max(sm), 0, o + "malha.0p5.dif_s_sinal_pct (maximo)")
    u5 = MA["0p5"]["amostras"][-1]; u3 = MA["0p3"]["amostras"][-1]
    assert abs(u5["pvi"] - 1.5) < 1e-9 and abs(u3["pvi"] - 1.5) < 1e-9
    p("capMalhaMeioMil", 100 * (u5["s_sobre_inf_N1000"] - 1), 0, o + "malha.0p5.amostras[1,5 VP].s_sobre_inf_N1000 - 1")
    p("capMalhaMeioDuasMil", 100 * (u5["s_sobre_inf_N2000"] - 1), 0, o + "malha.0p5.amostras[1,5 VP].s_sobre_inf_N2000 - 1")
    p("capMalhaTresMil", u3["s_sobre_inf_N1000"], 1, o + "malha.0p3.amostras[1,5 VP].s_sobre_inf_N1000")
    p("capMalhaTresDuasMil", u3["s_sobre_inf_N2000"], 1, o + "malha.0p3.amostras[1,5 VP].s_sobre_inf_N2000")
    p("capMalhaPat", dv["patamar"], 1, o + "malha_dif_max_volumetricas_pct.patamar"); p("capMalhaRD", dv["r_D"], 1, o + "malha_dif_max_volumetricas_pct.r_D")
    p("capMalhaMm", dv["sal_1mm"], 0, o + "malha_dif_max_volumetricas_pct.sal_1mm"); p("capMalhaCm", dv["sal_1cm"], 0, o + "malha_dif_max_volumetricas_pct.sal_1cm")
    for c, rot in (("2p35", "Base"), ("0p5", "Meio"), ("0p3", "TresDec")):
        x = MA[c]["amostras"][-1]
        p("capCel" + rot + "Mil", 100 * x["sal_primeira_celula_N1000"], 0, o + f"malha.{c}.amostras[1,5 VP].sal_primeira_celula_N1000")
        p("capCel" + rot + "DuasMil", 100 * x["sal_primeira_celula_N2000"], 0, o + f"malha.{c}.amostras[1,5 VP].sal_primeira_celula_N2000")
    x = MA["2p35"]["amostras"][-1]
    p("capLarguraMil", x["largura_primeira_celula_mm_N1000"], 2, o + "malha.2p35.amostras[].largura_primeira_celula_mm_N1000")
    p("capLarguraDuasMil", x["largura_primeira_celula_mm_N2000"], 2, o + "malha.2p35.amostras[].largura_primeira_celula_mm_N2000")
    p("capWebbPcd", math.log10(C["Pcd_Pa"]), 0, o + "Pcd_Pa (expoente de 10)")
    p("capRExt", C["r_ext_m"], 0, o + "r_ext_m")
    # ---------------------------------------------------------------- Kelly e Mathias
    K = M["kelly_mathias"]
    bal = K["balanco_sem_pressao_capilar"]
    o = "mrst.json: kelly_mathias."
    p("kmBalOtway", bal["Otway"]["C30_balanco"], 3, o + "balanco_sem_pressao_capilar.Otway.C30_balanco")
    p("kmBalViking", bal["Viking no. 1"]["C30_balanco"], 3, o + "balanco_sem_pressao_capilar.Viking no. 1.C30_balanco")
    p("kmPatOtway", bal["Otway"]["patamar_curva_com_o_rotulo"], 3, o + "...Otway.patamar_curva_com_o_rotulo (curva rotulada Otway)")
    p("kmPatViking", bal["Viking no. 1"]["patamar_curva_com_o_rotulo"], 3, o + "...Viking no. 1.patamar_curva_com_o_rotulo")
    p("kmRazaoOtwayImpresso", bal["Otway"]["razao_rotulo_impresso"], 2, o + "...Otway.razao_rotulo_impresso")
    p("kmRazaoVikingImpresso", bal["Viking no. 1"]["razao_rotulo_impresso"], 2, o + "...Viking no. 1.razao_rotulo_impresso")
    p("kmRazaoOtwayTrocado", bal["Otway"]["razao_rotulos_trocados"], 2, o + "...Otway.razao_rotulos_trocados")
    p("kmRazaoVikingTrocado", bal["Viking no. 1"]["razao_rotulos_trocados"], 2, o + "...Viking no. 1.razao_rotulos_trocados")
    p("kmRazaoOutrasMin", K["razao_outras_quatro_min"], 2, o + "razao_outras_quatro_min"); p("kmRazaoOutrasMax", K["razao_outras_quatro_max"], 2, o + "razao_outras_quatro_max")
    p("kmBalRodadasPct", K["aumento_do_balanco_com_a_salinidade_das_rodadas_pct"], 0, o + "aumento_do_balanco_com_a_salinidade_das_rodadas_pct")
    p("kmBalOtwayQuatro", bal["Otway"]["C30_balanco"], 4, o + "balanco_sem_pressao_capilar.Otway.C30_balanco (quatro casas)")
    p("kmBalVikingQuatro", bal["Viking no. 1"]["C30_balanco"], 4, o + "balanco_sem_pressao_capilar.Viking no. 1.C30_balanco (quatro casas)")
    p("kmBalRodOtway", bal["Otway"]["C30_balanco_salinidade_das_rodadas"], 4, o + "...Otway.C30_balanco_salinidade_das_rodadas")
    p("kmBalRodViking", bal["Viking no. 1"]["C30_balanco_salinidade_das_rodadas"], 4, o + "...Viking no. 1.C30_balanco_salinidade_das_rodadas")
    p("kmPatOtwayQuatro", bal["Otway"]["patamar_curva_com_o_rotulo"], 4, o + "...Otway.patamar_curva_com_o_rotulo (quatro casas)")
    p("kmPatVikingQuatro", bal["Viking no. 1"]["patamar_curva_com_o_rotulo"], 4, o + "...Viking no. 1.patamar_curva_com_o_rotulo (quatro casas)")
    p("kmMrstPatOtway", K["C30_mrst_sem_pc"]["Otway"], 4, o + "C30_mrst_sem_pc.Otway"); p("kmMrstPatViking", K["C30_mrst_sem_pc"]["Viking no. 1"], 4, o + "C30_mrst_sem_pc.Viking no. 1")
    pt_ = K["pontos"]
    to_alto = [abs(q["desvio_pct"]) for q in pt_ if q["familia"] in ("km", "ot") and q["Ca"] >= 0.5]
    to_tres = [q["desvio_pct"] for q in pt_ if q["familia"] in ("km", "ot") and abs(q["Ca"] - 0.3) < 1e-9]
    vk = {q["Ca"]: q["desvio_pct"] for q in pt_ if q["familia"] == "vk"}
    assert min(to_tres) > 0 and min(vk.values()) > 0                  # acima das curvas deles nesses pontos
    p("kmDesvioAlto", max(to_alto), 1, o + "pontos (Tabela 2 e Otway, Ca >= 0,5): max |desvio_pct|")
    p("kmAcimaTresMin", min(to_tres), 0, o + "pontos (Tabela 2 e Otway, Ca = 0,3): desvio_pct minimo")
    p("kmAcimaTresMax", max(to_tres), 0, o + "pontos (Tabela 2 e Otway, Ca = 0,3): desvio_pct maximo")
    p("kmVkUmPct", vk[1.0], 0, o + "pontos (Viking, Ca = 1): desvio_pct"); p("kmVkMeioPct", vk[0.5], 0, o + "pontos (Viking, Ca = 0,5): desvio_pct")
    p("kmDobroOtway", K["Ca_do_dobro_conjunto_Otway"], 2, o + "Ca_do_dobro_conjunto_Otway (curva rotulada Viking no. 1)")
    p("kmDobroViking", K["Ca_do_dobro_conjunto_Viking"], 2, o + "Ca_do_dobro_conjunto_Viking (curva rotulada Otway)")
    p("kmOtwayMeio", K["razao_conjunto_Otway_na_curva"]["0.5"], 2, o + "razao_conjunto_Otway_na_curva[0.5]")
    p("kmOtwayUm", K["razao_conjunto_Otway_na_curva"]["1.0"], 2, o + "razao_conjunto_Otway_na_curva[1.0]")
    p("kmVikingUm", K["razao_conjunto_Viking_na_curva"]["1.0"], 2, o + "razao_conjunto_Viking_na_curva[1.0]")
    p("kmVikingMeio", K["razao_conjunto_Viking_na_curva"]["0.5"], 2, o + "razao_conjunto_Viking_na_curva[0.5]")
    p("kmOtwayTres", K["razao_conjunto_Otway_na_curva"]["0.3"], 2, o + "razao_conjunto_Otway_na_curva[0.3]")
    p("kmVikingTres", K["razao_conjunto_Viking_na_curva"]["0.3"], 2, o + "razao_conjunto_Viking_na_curva[0.3]")
    pt = {(q["familia"], q["Ca"]): q for q in K["pontos"]}
    p("kmDenteSerra", K["dente_de_serra_C30_acumulado_pct"], 0, o + "dente_de_serra_C30_acumulado_pct (pico a pico, 3 a 5 VP, rodadas sem Pc)")
    p("kmOtMrstMeio", pt[("ot", 0.5)]["mrst"], 2, o + "pontos[ot, 0.5].mrst"); p("kmOtMrstTres", pt[("ot", 0.3)]["mrst"], 2, o + "pontos[ot, 0.3].mrst")
    # ---------------------------------------------------------------- os mesmos valores com os algarismos que a comparacao sustenta (sufixo Arr)
    o = "mrst.json: "
    p("linXDArr", L["saltfines"]["x_D_10"], 3, o + "linear.saltfines.x_D_10 = linear.mrst.x_D_10")
    p("linVDArr", L["saltfines"]["v_D_7a10"], 4, o + "linear.saltfines.v_D_7a10 = linear.mrst.v_D_7a10")
    p("linVDAnalArr", L["analitico"]["v_D"], 4, o + "linear.analitico.v_D")
    p("radVDMrstArr", m["v_D_7a10"], 3, o + "radial.mrst.v_D_7a10"); p("radVDSfArr", s["v_D_7a10"], 3, o + "radial.saltfines.v_D_7a10")
    p("radVDAnalArr", an["theta1"]["v_D"], 3, o + "radial.analitico.theta1.v_D")
    p("radSigmaArr", an["theta1"]["sigma_s"], 4, o + "radial.analitico.theta1.sigma_s (saltfines e MRST iguais com quatro casas: radSigmaSf, radSigmaMrst)")
    p("radSMrstArr", m["s"], 3, o + "radial.mrst.s"); p("radSSfArr", s["s"], 3, o + "radial.saltfines.s")
    p("radSAnalArr", an["s_fechado_10PVI"], 3, o + "radial.analitico.s_fechado_10PVI")
    p("radSapArr", m["s_ap_pressao"], 2, o + "radial.mrst.s_ap_pressao; radial.saltfines.s_ap; capilar_base.rodadas.inf.s_ap_pressao (iguais com duas casas)")
    p("capSapBaseArr", B["2p35"]["s_ap_pressao"], 2, o + "capilar_base.rodadas.2p35.s_ap_pressao (macro capSapBase)")
    tabelas_mrst(M)


def tabelas_mrst(M):
    """Tabelas S6 a S9 do suplemento (prontas para \\tabin dentro do tabular de main.tex)."""
    TAB = ca.RP.TABELAS
    TAB.mkdir(exist_ok=True)
    f = lambda v, c: (f"{v:.{c}f}".replace("-", "$-$") if v is not None else "--")
    cab = "% gerado por analise/gera_numeros.py (bloco_mrst), a partir de analise/resultados/mrst.json\n"
    # S6: comparacao entre codigos
    tm, L, R = M["termo"], M["linear"], M["radial"]
    m, s, an = R["mrst"], R["saltfines"], R["analitico"]
    sec = lambda t: f"    \\multicolumn{{4}}{{@{{}}l}}{{\\emph{{{t}}}}} \\\\"
    lin = [sec("Equilibrium at 50~$^\\circ$C, 150~atm, 2.56~mol\\,kg$^{-1}$ (this paper: PHREEQC; MRST: Spycher--Pruess)"),
           f"    water mole fraction of the gas & -- & {f(tm['phreeqc']['y_H2O'], 5)} & {f(tm['mrst_spycher_pruess']['y_H2O'], 5)} \\\\",
           f"    molar volume of the gas (cm$^3$\\,mol$^{{-1}}$) & -- & {f(tm['phreeqc']['Vm_gas'], 2)} & {f(tm['mrst_spycher_pruess']['Vm_gas'], 2)} \\\\",
           f"    $c_w$ & -- & {f(tm['phreeqc']['c_w'], 6)} & {f(tm['mrst_spycher_pruess']['c_w'], 6)} \\\\",
           f"    dissolved CO$_2$ (mol\\,kg$^{{-1}}$) & -- & {f(tm['phreeqc']['m_CO2'], 3)} & {f(tm['mrst_spycher_pruess']['m_CO2'], 3)} \\\\",
           sec("Linear domain, CO$_2$ and water only, 1000 cells, same step"),
           f"    displacement front (length units per pore volume) & {f(L['analitico']['v_choque'], 2)} & {f(L['saltfines']['v_choque'], 2)} & {f(L['mrst']['v_choque'], 2)} \\\\",
           f"    evaporation front at 10 pore volumes, $x_D$ & -- & {f(L['saltfines']['x_D_10'], 4)} & {f(L['mrst']['x_D_10'], 4)} \\\\",
           f"    evaporation front speed, 7 to 10 pore volumes & {f(L['analitico']['v_D'], 5)} & {f(L['saltfines']['v_D_7a10'], 5)} & {f(L['mrst']['v_D_7a10'], 5)} \\\\",
           f"    brine saturation ahead of the front & {f(L['analitico']['S_l_frente'], 4)} & {f(L['saltfines']['S_l_a_frente'], 4)} & {f(L['mrst']['S_l_a_frente'], 4)} \\\\",
           sec("Radial annulus with salt, 1000 cells uniform in $\\ln r$, 10 pore volumes"),
           f"    evaporation front speed & {f(an['theta1']['v_D'], 5)} & {f(s['v_D_7a10'], 5)} & {f(m['v_D_7a10'], 5)} \\\\",
           f"    dried radius (m) & {f(an['r_D_10'], 3)} & {f(s['r_D_10'], 3)} & {f(m['r_D_10'], 3)} \\\\",
           f"    salt plateau, $\\sigma_s$ & {f(an['theta1']['sigma_s'], 6)} & {f(s['sigma_s_patamar'], 5)} & {f(m['sigma_s_patamar'], 5)} \\\\",
           f"    retained salt in the first cell & -- & {f(s['sigma_s_primeira_celula'], 5)} & {f(m['sigma_s_primeira_celula'], 5)} \\\\",
           f"    skin of the salt, $s$ & {f(an['s_fechado_10PVI'], 4)} & {f(s['s'], 4)} & {f(m['s'], 4)} \\\\",
           f"    apparent skin, $s_{{\\mathrm{{ap}}}}$ & -- & {f(s['s_ap'], 4)} & {f(m['s_ap_pressao'], 4)} \\\\",
           f"    apparent skin without damage, $s_{{\\mathrm{{ap}}}}^{{0}}$ & -- & {f(s['s_ap_sem_dano'], 4)} & {f(m['s_ap_sem_dano_formula'], 4)} \\\\",
           f"    part of $s_{{\\mathrm{{ap}}}}$ due to the damage & -- & {f(s['dano_em_s_ap'], 4)} & {f(m['dano_em_s_ap_pressao'], 4)} \\\\",
           f"    the same divided by $s$ & -- & {f(R['peso_do_dano_saltfines'], 3)} & {f(R['peso_do_dano_mrst'], 3)} \\\\",
           f"    $s_{{\\mathrm{{ap}}}}$ with $k_{{rg}}$ rising to one below $S_{{wr}}$ & -- & {f(R['saltfines_krg']['s_ap'], 4)} & {f(R['mrst_krg']['s_ap_pressao'], 4)} \\\\",
           f"    the same without damage & -- & {f(R['saltfines_krg']['s_ap_sem_dano'], 4)} & {f(R['mrst_krg']['s_ap_sem_dano_formula'], 4)} \\\\",
           sec("The same annulus on 500 and 2000 cells (in parentheses: the full model of this paper)"),
           f"    evaporation front speed, 500 cells & -- & {f(R['saltfines_N500']['v_D_7a10'], 5)} ({f(R['artigo_vG500']['v_D_7a10'], 4)}) & {f(R['mrst_N500']['v_D_7a10'], 5)} \\\\",
           f"    evaporation front speed, 1000 cells & -- & {f(s['v_D_7a10'], 5)} ({f(R['artigo_vG1000']['v_D_7a10'], 4)}) & {f(m['v_D_7a10'], 5)} \\\\",
           f"    evaporation front speed, 2000 cells & -- & {f(R['saltfines_N2000']['v_D_7a10'], 5)} ({f(R['artigo_vG2000']['v_D_7a10'], 4)}) & {f(R['mrst_N2000']['v_D_7a10'], 5)} \\\\",
           f"    skin of the salt, 500 cells & -- & {f(R['saltfines_N500']['s'], 4)} & {f(R['mrst_N500']['s'], 4)} \\\\",
           f"    skin of the salt, 2000 cells & -- & {f(R['saltfines_N2000']['s'], 4)} & {f(R['mrst_N2000']['s'], 4)} \\\\"]
    (TAB / "mrst_comparacao.tex").write_text(cab + "\n".join(lin) + "\n", encoding="utf-8")
    # S7: caso base com pressao capilar
    C = M["capilar_base"]["rodadas"]
    lin = []
    for c in ("inf", "2p35", "1", "0p5", "0p3", "0p2"):
        q = C[c]
        rot = "none" if c == "inf" else (f"{q['Ca']:g} (base case)" if c == "2p35" else f"{q['Ca']:g}")
        mk = {"0p5": "$^{a}$", "0p3": "$^{b}$", "0p2": "$^{c}$"}.get(c, "")
        s_ = f(q['s'], 3 if c not in ("0p3", "0p2") else 2) + mk
        rz = f(q['s_sobre_inf'], 3) + mk if c != "0p2" else "--"
        sap = f(q['s_ap_pressao'], 3 if c != "0p2" else 2) + (mk if c in ("0p3", "0p2") else "")
        lin.append(f"    {rot} & {f(q['r_D'], 3)} & {f(q['C30_local_sobre_inf'], 3)} & {f(q['sal_1mm'], 2)} & {f(q['sal_1cm'], 3)} & {s_} & "
                   f"{rz} & {sap} \\\\")
    (TAB / "mrst_capilar.tex").write_text(cab + "\n".join(lin) + "\n", encoding="utf-8")
    # teste de malha das rodadas com pressao capilar (2000 contra 1000 celulas)
    MA = M["capilar_base"]["malha"]
    lin = []
    for c in ("inf", "2p35", "1", "0p5", "0p3"):
        x, d = MA[c]["amostras"][-1], MA[c]["dif_max_pct"]
        rot = "none" if c == "inf" else f"{M['capilar_base']['rodadas'][c]['Ca']:g}"
        lin.append(f"    {rot} & {f(x['s_sobre_inf_N1000'], 3)} & {f(x['s_sobre_inf_N2000'], 3)} & {f(x['sal_primeira_celula_N1000'], 2)} & "
                   f"{f(x['sal_primeira_celula_N2000'], 2)} & {f(d['patamar'], 2)} & {f(d['r_D'], 2)} & {f(d['sal_1mm'], 1)} & {f(d['sal_1cm'], 1)} & "
                   f"{f(d['s_sobre_inf'], 1) if c != 'inf' else '--'} \\\\")
    (TAB / "mrst_malha.tex").write_text(cab + "\n".join(lin) + "\n", encoding="utf-8")
    # S8: conferencia contra Kelly e Mathias (rotulos trocados na coluna principal)
    K = M["kelly_mathias"]
    nome = {"km": "their Table~2 set", "ot": "Otway", "vk": "Viking no.~1"}
    curva = {"km": "Fig.~6", "ot": "Fig.~7, `Viking no.~1'", "vk": "Fig.~7, `Otway'"}
    impressa = {"km": "", "ot": "Fig.~7, `Otway'", "vk": "Fig.~7, `Viking no.~1'"}
    lin, ant = [], None
    for q in K["pontos"]:
        fam = q["familia"]
        prim = fam != ant
        ant = fam
        lin.append(f"    {nome[fam] if prim else ''} & {q['Ca']:g} & {f(q['mrst'], 3)} & {curva[fam] if prim else ''} & {f(q['km'], 3)} & "
                   f"{impressa[fam] if prim else ''} & {f(q['km_curva_com_o_rotulo_impresso'], 3)} \\\\")
    (TAB / "mrst_kelly_mathias.tex").write_text(cab + "\n".join(lin) + "\n", encoding="utf-8")
    # S9: patamares sem pressao capilar, balanco da frente contra as curvas da Fig. 7
    lin = []
    for n in ("Cardium no. 1", "Basal Cambrian", "Otway", "Viking no. 1", "Paaratte", "Tuscaloosa"):   # ordem da Tabela 4 deles
        b = K["balanco_sem_pressao_capilar"][n]
        tr = b.get("razao_rotulos_trocados")
        lin.append(f"    {n.replace('no. 1', 'no.~1')} & {f(b['S_l_frente'], 3)} & {f(b['C30_balanco'], 4)} & {f(b['patamar_curva_com_o_rotulo'], 4)} & "
                   f"{f(b['razao_rotulo_impresso'], 2)} & {f(tr, 2) if tr is not None else ''} \\\\")
    (TAB / "mrst_patamares.tex").write_text(cab + "\n".join(lin) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
