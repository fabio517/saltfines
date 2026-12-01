# -*- coding: utf-8 -*-
"""Tabelas de metricas decisivas por teste para o RELATORIO_VALIDACAO.md, extraidas de resultados_gerais/tabela_mestra.csv.

As tabelas da secao 5 do relatorio sao copiadas de resultados_gerais/tabelas_relatorio.md, que este script gera;
nenhum numero e redigitado. A selecao das linhas (SELECAO) e a unica escolha editorial: as linhas que decidem o
veredito de cada teste ou que sustentam um achado. Os valores sao os de veredito.json (coluna valor_json), formatados
com 4 algarismos significativos; razoes muito proximas de 1 aparecem como "1 + d" ou "1 - d" para nao esconder o desvio.

Uso:  python comum/gera_tabela_mestra.py && python comum/tabelas_relatorio.py
"""
import csv
import json
import os
import sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MESTRA = os.path.join(RAIZ, "resultados_gerais", "tabela_mestra.csv")
SAIDA = os.path.join(RAIZ, "resultados_gerais", "tabelas_relatorio.md")

# (metrica exata, ou prefixo terminado em "*"; filtro de conjunto: prefixo, "=nome" (exato) ou None)
SELECAO = {
    "V01": [("rel_JSON", None), ("dpH_max_caminho", None), ("dpH_aquifero", None), ("e_msat", None),
            ("e_msat_co2", None), ("ponte_m_CO2", None), ("razao_c_s", None), ("razao_omega_0", None),
            ("razao_c_g_aparente", None), ("razao_c_g_gas", None), ("razao_c_w_volume", None),
            ("razao_c_w_massa", None), ("razao_c_e_calcita_abs", None), ("razao_c_e_dolomita_abs", None),
            ("S3_c_e_fisico", None), ("S3_c_e_banda", None), ("S3_fator_desagregacao_1_sobre_gamma", None),
            ("f_star_V", None), ("f_star_W", None), ("variacao_c_g_caminho", None), ("variacao_c_w_caminho", None),
            ("selftest_harness", None)],
    "V02": [("PQ_bateria_local_vs_armazenada", None), ("E_ref_a_Y", None), ("var_sf_sobre_ref_a_Y", None),
            ("t_mean_conv_a_Y", None), ("ordem_L1_0_1PV", None), ("alpha_num_inclinacao", None),
            ("balancos_a_Y", None), ("E_ref_a_C", None), ("balancos_a_C", None), ("n_cuts_a_C", None),
            ("var_ratio_b_P_gas", None), ("balancos_b", None), ("var_sf_sobre_ref_b_Y_sem_P_Sg0.20_0p8L", None),
            ("deriva_b_C_G_P_literal_1e-3", None), ("deriva_b_Sl_G_P_literal_1e-3", None),
            ("var_ratio_b_P_G_P_literal_1e-3", None), ("E_ref_b_P_G_P_literal_1e-3", None), ("e_trunc", None)],
    "V03": [("phreeqc_vs_analitico_N50", None), ("a_lei_DG0_Da_local", None), ("a_Lfit_sobre_dx_ln1Da", None),
            ("a_Delta_dt_Cr0p25_vs_1", None), ("a_ordem_Lfit_dx_Da10", None), ("a_ordem_Lfit_dx_Da10_par_400_800", None),
            ("a_erro_L_vs_forma_fechada_Da10", None), ("a_eps15_Lfit_sobre_vEps", None),
            ("a_eps15_length_scales_dissolucao_vs_Lfit_gamma10000", None), ("b_lei_DG0_Da_local", None),
            ("b_Lfit_sobre_dx_ln1Da_real", None), ("b_Lfit_sobre_vtau_1mcs_menos1_Da10_matriz", None),
            ("b_ordem_Lfit_dx_Da10", None), ("b_ordem_Lfit_dx_Da10_par_400_800", None),
            ("b_padrao_S0_length_scales_vs_Lfit", None), ("fechado_taxa_sobre_1mcs_tau", None)],
    "V04": [("phreeqc_faces_vs_exp", None), ("e_code_literal_Cr0.5", None), ("e_code_com_psi_Cr0.5", None),
            ("e_code_explicado_Cr0.5", None), ("e_code_equacao_completa_t_ge_1p5PV", None), ("R_out_literal_g1", None),
            ("R_out_lei_g_medido", None), ("R_out_vs_ref_independente", None), ("R_out_ordem_Cr0.5", None),
            ("L_p_vs_dx_sobre_ln1_lambda_dx", None), ("Cr_independencia_perfil_permanente", None),
            ("fines_err_in", None), ("fines_err_in_menos_residuo_Newton", None), ("b_L2_Sf_ordem_Cr0.5", None),
            ("b_L2_Sf_extrapolada_Cr0.5", None), ("vies_Lp_resultados_armazenados", None)],
    "V05": [("vf_code_spec_brine_S1_N800", None), ("vf_code_spec_fresh_S1_N800", None),
            ("vf_code_dev_brine_S1_N800", None), ("vf_code_dev_fresh_S1_N800", None),
            ("vf_code_spec_max_todas_N800", None), ("vf_code_dev_diagL40_S0_fresh_LS1", None),
            ("vf_malha_estendida_spec_fresh_S0", None), ("rel_P_max_spec", None), ("rel_P_max_spec_n_PHREEQC", None),
            ("delta_estr_max_S1", None), ("delta_estr_diagL40_S1_fresh_LS1", None),
            ("desvio_fisico_S1_brine_LS1", None), ("desvio_fisico_S1_fresh_LS1", None),
            ("desvio_fisico_S0_brine_LS0", None), ("desvio_fisico_S1_LS1_banda_V01_brine", None),
            ("S0_vs_S1_brine_LS1", None), ("largura_vs_onda_progressiva_brine", None), ("offset_ordem_tau_brine", None),
            ("offset_vs_onda_progressiva_tau0p0125_brine", None), ("salt_err_in_max", None),
            ("phreeqc_inclinacao_N160", None)],
    "V06": [("rel_RH_A_N100", None), ("rel_P_A_N100", None), ("rel_P_decomp_base_de_volume", None),
            ("rel_P_decomp_Ca_aberto_contra_fechado", None), ("rel_P_A_dCa_N100", None), ("E_sf_2VP_N50", None),
            ("E_PQ_alphanum_final_N50", None), ("lin_ratio_sf_literal_N100", None), ("lin_ratio_PQ_fechado_0.25", None),
            ("vf_v_25pc_sf_contra_PQ", None), ("rel_RH_DEF_N800", None), ("rel_RH_corr_DEF_N800", None),
            ("rel_RH_corr_DEF_ordem_de_convergencia", None), ("R1_razao_poro_por_volume_de_salmoura", None),
            ("balanco_phiM_menos_gammaD", None), ("W_rel_RH_N100", None), ("W_rel_RH_corr_N100", None),
            ("W_rel_P_N100", None), ("W_PQ_vf_v_contra_RH_N50", None), ("W_fator_desagregacao_medido", None),
            ("W_rel_P_decomp_C_phi_1_sobre_gamma", None), ("W_rel_P_decomp_agua_de_formacao", None),
            ("W_form_rel_P_N100", None), ("W_cabs_rel_P_N100_diagnostico", None),
            ("W_mineral_dissolvido_sf_contra_PQ", None)],
    "V07": [("onset_d_fstar_code/(abs(df_V/dt) dt) maximo", None), ("onset: razao maxima nas rodadas curtas*", None),
            ("onset: razao medida contra (1 - eps) R0*", None), ("teto abs(Sa_final*", None),
            ("G_seco em [G_eq, G_fant]*", None), ("beta(tau) inclinacao log-log, tau = 0.05*", None),
            ("G_seco/G_eq - 1 em tau = 0.003*", None), ("ordem observada em dt do estado X*", None),
            ("salt_err (Model.balance_errors, global) maximo", None), ("salt_err com o Newton apertado*", None),
            ("salt_err com atol = rtol = 1e-12*", None), ("salt_err contra a tolerancia do Newton*", None),
            ("identidade do balanco discreto de sal*", None), ("metricas fisicas com o Newton apertado*", None),
            ("water_err da celula no fim vs volume fantasma*", None), ("defeito de agua final*", None),
            ("d_fstar_PQ, S1co2 (omega_r = omega_0) contra PHREEQC com CO2", None),
            ("d_fstar_PQ, S1 com omega_r*", None), ("fator_aw*", None), ("r_ef = G_99*", "S1"),
            ("r_aq = G_99,sf(c_w,aq)/G_99,PQ contra r_ef/fator_aw (S1)", None), ("r_decl*", "S1")],
    "V08": [("phreeqc_dn_bruto_mol_kgw", None), ("R_PQ_50C", None), ("phreeqc_identidade_alcalinidade", None),
            ("phreeqc_saldo_f99_vs_ALK0W0_2", None), ("phreeqc_saldo_final_vs_ALK0W0_2", None),
            ("ponte_B4_saldo_f99_vs_ALK0W0_2", None), ("ponte_60C_R_PQ", None),
            ("identidade_celula_com_fluxo_de_M_max", None), ("decaimento_phiM_ordem_dt", None),
            ("decaimento_phiM_erro_max_grade_nivel1", None), ("orcamento_finos_celula0_menos_1_max", None),
            ("orcamento_finos_tolerancia_intermediaria_max", None),
            ("R_liq_uma_lcry_menos_R_PQ[S0_cw0p08,eps=15]", None), ("R_liq_uma_lcry_menos_R_PQ[S2_cwfis,eps=15]", None),
            ("R_liq_uma_lcry_menos_R_PQ[v3]", None), ("v3_R_irrecuperavel_media", None),
            ("v3_invariante_celula_seca_deriva", None), ("vies_skin_k_v3", None),
            ("D_bruto_absoluto_sf_sobre_PHREEQC", None)],
    "V09": [("PHREEQC: n_int medio contra analitico*", None), ("c_RH maximo |v_dry/v_C - 1|*", None),
            ("v_dry dentro de [v_b, v_a] em todas as rodadas (estrito)", None),
            ("beta_f decresce monotonamente*", None), ("teto_1D*", None), ("water_err contra o volume fantasma*", None),
            ("ACHADO: beta_f*", None), ("dt efetivo a ~metade*", None), ("dt efetivo reduzido*", None),
            ("beta_f (S2, tau 0,2), N=640, no menor dt*", None), ("dependencia de v_dry em dt em c_w = 0,08*", None),
            ("r_front = Gamma_sf/Gamma_PQ*", None), ("r_front com c_w declarado*", None), ("Pi_a/Pi_PQ*", None),
            ("delta_sf literal*", None), ("delta_sf no menor dt testado (dt = 0.00125; N=160*", None),
            ("delta_PQ*", None)],
    "V10": [("teto_S1_sobre_PHREEQC_CO2", None), ("diluicao_PHREEQC", None), ("law_ratio_N2000", None),
            ("rh_hist_law_ratio_dk4_N4000", None), ("rh_hist_fracao_dk4_N4000", None),
            ("rh_hist_law_ratio_dk4_controle_f_N4000", "S0"), ("erro_diluicao_N2000", None),
            ("erro_diluicao_controle_f_N2000", "S1"), ("erro_diluicao_fisico_N2000", None),
            ("erro_diluicao_fisico_controle_f_S2_N500", None), ("fator_med_N2000", None),
            ("plateau_convergido_1000_2000", None), ("Sa0_ate_phi0_omega0", "S0"),
            ("Sa0_sobre_plato_cresce_com_refino", None), ("lag_sobre_l_cry", None), ("salt_err_max", None),
            ("salt_err_max_L100", None)],
    "V11": [("identidade_discreta_literal", None), ("identidade_discreta_literal_P0_1e-7", None),
            ("equacao_de_P_por_passo_t_ge_1_transito", None), ("E_saltfines_vs_referencia_independente", None),
            ("E_saltfines_vs_DG0_analitico_literal", None), ("orcamento_finos_P0_1e-5", None),
            ("orcamento_finos_menos_residuo_de_Newton", None), ("independencia_do_portador_G", None),
            ("E_independe_de_dt", None), ("PHREEQC_E_vs_exp_Nc_celulas", None),
            ("lacuna_saltfines_PHREEQC_vs_vies_DG0_malha_fina", None), ("lacuna_diferenca_cai_a_1a_ordem", None),
            ("ordem_da_lacuna_par_320_640_lambda2.5", None), ("razao_amplificacao_N640_lambda0.5", None),
            ("razao_amplificacao_N640_lambda2.5", None), ("realimentacao_dif_sf_ph_pela_sensibilidade_DG0", None),
            ("F4_refeito_vs_bateria_saida_pp", None), ("mapa_beta_F4_para_b_lambda", None)],
    "V12": [("reproducao_historico_v3_S0_800", None), ("observaveis_pvi0.35*", "=S0"), ("observaveis_pvi0.35*", "=S1"),
            ("observaveis_pvi0.35*", "=S1g"), ("observaveis_pvi0.35*", "=S2"), ("observaveis_pvi0.35*", "=S3"),
            ("observaveis_pvi0.35*", "S3A"), ("fator_sal_plato_N800", None),
            ("fator_sal_plato_N2000", "so_ce"), ("fator_sal_integral_pred_vC_N800", "so_c"),
            ("fator_sal_integral_pred_vC_N2000", "so_ce"), ("plato_S2_contra_RH_sal", None),
            ("plato_S2_sobre_teto_fechado", None), ("razao_velocidades_S2_S1", None), ("equivalencia_tempo_x_dry", None),
            ("chegada_CO2_pvi", "=B_S0"), ("chegada_CO2_pvi", "=B_S1"), ("interacao_ln_skin_k", None),
            ("incremento_c_e_S2_para_S3", None), ("elasticidade_skin_k_1000_vs_2000", "so_cw"),
            ("elasticidade_skin_k_1000_vs_2000", "so_cs"), ("declarado_vs_calibrado_skin_k", None),
            ("declarado_vs_calibrado_skin_k_S3", None), ("declarado_vs_calibrado_skin_k_longa_pvi10", None),
            ("salt_err_max_todas", None), ("fines_err_max_todas", None), ("salt_err_max_Newton_apertado", None),
            ("fines_err_max_Newton_apertado", None), ("saidas_com_Newton_apertado_desvio_relativo", None)],
}


def fmt(v):
    if isinstance(v, bool) or v is None:
        return "" if v is None else str(v)
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if v == 0:
            return "0"
        if 0.999 < v < 1.001 and v != 1.0:
            d = v - 1.0
            return f"1 {'+' if d > 0 else '−'} {abs(d):.2g}"
        return f"{v:.4g}"
    if isinstance(v, list):
        return "[" + ", ".join(fmt(x) for x in v) + "]"
    if isinstance(v, dict):
        return "{…}"
    return str(v)


def esc(s, n=110):
    s = str(s).replace("|", "\\|").replace("\n", " ")
    return s if len(s) <= n else s[: n - 1] + "…"


def casa(r, metrica, conj):
    ok = r["metrica"].startswith(metrica[:-1]) if metrica.endswith("*") else r["metrica"] == metrica
    if conj is None:
        return ok
    if conj.startswith("="):
        return ok and r["conjunto"] == conj[1:]
    return ok and r["conjunto"].startswith(conj)


def main():
    with open(MESTRA, encoding="utf-8") as fh:
        linhas = list(csv.DictReader(fh))
    out = ["# Tabelas de métricas decisivas por teste (geradas)\n",
           "Geradas por `comum/tabelas_relatorio.py` a partir de `resultados_gerais/tabela_mestra.csv` (que vem dos "
           "`Vxx_*/resultados/veredito.json`). Valor com 4 algarismos significativos; razões próximas de 1 como 1 ± d. "
           "Classe: D, S (solver; decisão D3 do autor, 13/10/2026), M, C, E, spec (desvio de especificação) ou vazia; entre colchetes o grupo do veredito; "
           "S traz entre parênteses a evidência (demonstrada ou atribuída); `informativo (D1)` é o pH do V01. "
           "As notas completas de cada linha estão na coluna `nota` da tabela mestra.\n"]
    faltando = []
    for teste, sel in SELECAO.items():
        T = [r for r in linhas if r["teste"] == teste]
        usados = []
        for m, c in sel:
            achou = [r for r in T if casa(r, m, c) and r not in usados]
            if not achou:
                faltando.append((teste, m, c))
            usados.extend(achou)
        out.append(f"\n<!-- TABELA:{teste} -->")
        out.append("| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |")
        out.append("|---|---|---|---|---|---|---|---|")
        for r in usados:
            v = fmt(json.loads(r["valor_json"]))
            cls = r["classe_falha"] if r["status"] == "reprovado" else (r["classe"] or "")
            if r["grupo"] and r["status"] != "reprovado" and cls:
                cls += f" [{r['grupo']}]"
            if r["decisao_autor"].startswith("D1"):
                cls = "informativo (D1)"
            elif cls.startswith("S") and r["evidencia_S"]:
                cls += f" ({r['evidencia_S']})"
            elif r["decisao_autor"] and "achado de modelo" in r["decisao_autor"]:
                cls += " (achado de modelo)"
            out.append(f"| `{esc(r['metrica'], 80)}` | {esc(r['conjunto'], 22)} | {esc(r['malha'], 14)} | {esc(v, 60)} | "
                       f"{esc(r['referencia'], 40)} | {esc(r['criterio'])} | {r['status']} | {esc(cls, 40)} |")
        out.append(f"<!-- /TABELA:{teste} -->")
    with open(SAIDA, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print("gravado:", os.path.relpath(SAIDA, RAIZ), "; selecoes sem linha:", faltando or "nenhuma")
    return 1 if faltando else 0


if __name__ == "__main__":
    sys.exit(main())
