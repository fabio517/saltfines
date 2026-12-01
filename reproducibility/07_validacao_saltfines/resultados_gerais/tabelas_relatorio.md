# Tabelas de métricas decisivas por teste (geradas)

Geradas por `comum/tabelas_relatorio.py` a partir de `resultados_gerais/tabela_mestra.csv` (que vem dos `Vxx_*/resultados/veredito.json`). Valor com 4 algarismos significativos; razões próximas de 1 como 1 ± d. Classe: D, S (solver; decisão D3 do autor, 13/10/2026), M, C, E, spec (desvio de especificação) ou vazia; entre colchetes o grupo do veredito; S traz entre parênteses a evidência (demonstrada ou atribuída); `informativo (D1)` é o pH do V01. As notas completas de cada linha estão na coluna `nota` da tabela mestra.


<!-- TABELA:V01 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `rel_JSON` |  |  | 5.064e-05 | 0 | <= 1e-4 | aprovado |  |
| `dpH_max_caminho` |  |  | 0.004154 | 0 | registrado (informativo, sem criterio de aprovacao); criterio anterior: <= 2e-3 (absoluto) | registrado | informativo (D1) |
| `dpH_aquifero` |  |  | 0.0007451 | 0 | <= 2e-3 (absoluto) | aprovado |  |
| `e_msat` |  |  | 6.865e-07 | 6.318 | <= 1e-4 | aprovado |  |
| `e_msat_co2` |  |  | 6.053e-06 | 6.191 | <= 1e-4 | aprovado |  |
| `ponte_m_CO2` |  |  | 0.005181 | [0.003, 0.007] | em [+0.3 %, +0.7 %] | aprovado |  |
| `razao_c_s` |  |  | 1.749 | 1.749 | \|r/1.749 - 1\| <= 0.5 % | aprovado | C |
| `razao_omega_0` |  |  | 1.996 | 1.996 | \|r/1.996 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_g_aparente` |  |  | 6.083 | 6.08 | \|r/6.08 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_g_gas` |  |  | 3.289 | 3.28 | \|r/3.28 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_w_volume` |  |  | 51.32 | 51.3 | \|r/51.3 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_w_massa` |  |  | 34.45 | 34.4 | \|r/34.4 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_e_calcita_abs` |  |  | 11.14 | [8, 12] | em [8, 12] (aquifero, 2 bancos x 2 pressoes) | aprovado | C |
| `razao_c_e_dolomita_abs` |  |  | 12.02 | [8, 12] | em [8, 12] (aquifero, 2 bancos x 2 pressoes) | reprovado | C |
| `S3_c_e_fisico` | S3 |  | 0.001172 | 0.015 | registrado | registrado | C |
| `S3_c_e_banda` | S3 |  | [0.001163, 0.001555] | 0.001172 | registrado | registrado | C |
| `S3_fator_desagregacao_1_sobre_gamma` | S3 |  | 23.81 | 1 | registrado | registrado | E |
| `f_star_V` |  |  | 0.5619 | 0.5 | registrado | registrado | C |
| `f_star_W` |  |  | 0.5953 | 0.5 | registrado | registrado | E |
| `variacao_c_g_caminho` |  |  | 0.5019 |  | registrado | registrado | E |
| `variacao_c_w_caminho` |  |  | 0.1831 |  | registrado | registrado | E |
| `selftest_harness` |  |  | 0 | 0 | codigo de saida 0 | aprovado |  |
<!-- /TABELA:V01 -->

<!-- TABELA:V02 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `PQ_bateria_local_vs_armazenada` |  |  | 1e-05 | 0 | <= 1e-5 | aprovado |  |
| `E_ref_a_Y` |  | 400 | 2.892e-11 | 0 | <= 1e-10 | aprovado |  |
| `var_sf_sobre_ref_a_Y` |  | 400 | 1 − 1.4e-12 | 1 | \|razao - 1\| <= 1e-06 | aprovado |  |
| `t_mean_conv_a_Y` |  | 50 | 1 − 2.8e-05 | 1 | \|t_mean - 1\| <= 0.001 PV | aprovado |  |
| `ordem_L1_0_1PV` |  |  | 0.4988 | 0.5 | cada ordem em 0,5 +/- 0,1 | aprovado |  |
| `alpha_num_inclinacao` |  | 200 | 1 − 5e-10 | 1 | \|b/(dx/2) - 1\| <= 1e-6 | aprovado |  |
| `balancos_a_Y` |  | 400 | 1.419e-11 | 0 | <= 1e-12 | reprovado | S (demonstrada) |
| `E_ref_a_C` |  | 50 | 1.863e-09 | 0 | <= 1e-10 | reprovado | S (demonstrada) |
| `balancos_a_C` |  | 400 | 1.419e-11 | 0 | <= 1e-12 | reprovado | S (demonstrada) |
| `n_cuts_a_C` |  |  | 4 | 0 | = 0 | reprovado | S (demonstrada) |
| `var_ratio_b_P_gas` |  | 400 | 1 − 9.8e-05 | 1 | \|razao - 1\| <= 0.001 | aprovado |  |
| `balancos_b` |  |  | 2.514e-12 | 0 | <= 1e-12 | reprovado | S (atribuida) |
| `var_sf_sobre_ref_b_Y_sem_P_Sg0.20_0p8L` |  | 400 | 1 − 1.5e-10 | 1 | \|razao - 1\| <= 1e-06 | aprovado |  |
| `deriva_b_C_G_P_literal_1e-3` |  | 400 | 0.0008348 | 0 | <= 0.0001 | reprovado | E |
| `deriva_b_Sl_G_P_literal_1e-3` |  | 400 | 0.0006084 | 0 | <= 0.0001 | reprovado | E |
| `var_ratio_b_P_G_P_literal_1e-3` |  | 400 | 0.9901 | 1 | \|razao - 1\| <= 0.001 | reprovado | E |
| `E_ref_b_P_G_P_literal_1e-3` |  | 400 | 0.001543 | 0 | <= 0.001 (adaptado) | reprovado | E |
| `e_trunc` |  | 1600 | 4.96e-11 | 0 | <= 1e-09 | aprovado |  |
<!-- /TABELA:V02 -->

<!-- TABELA:V03 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `phreeqc_vs_analitico_N50` |  | N=50 | 0.0001048 | 0.00011 | <= 1.1e-4 (2 alg. sig.) | aprovado |  |
| `a_lei_DG0_Da_local` |  | N=400 | 1.676e-07 | 0 | max\|d_i - prod(1+Da_k)^-1\| <= 1e-6 | aprovado |  |
| `a_Lfit_sobre_dx_ln1Da` |  | N=400 | 2.132e-05 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | aprovado |  |
| `a_Delta_dt_Cr0p25_vs_1` |  | N=400 | 3.86e-12 | 0 | <= 1e-8 | aprovado |  |
| `a_ordem_Lfit_dx_Da10` |  | N=200->400 | 0.8788 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | reprovado | D |
| `a_ordem_Lfit_dx_Da10_par_400_800` |  | N=400->800 | 0.9143 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | aprovado |  |
| `a_erro_L_vs_forma_fechada_Da10` |  | N=50..400 | 6.069e-05 | 0 | \|erro medido/forma fechada - 1\| <= 1e-3 | aprovado |  |
| `a_eps15_Lfit_sobre_vEps` |  | N=200 | 1.005 | 1.005 | L_fit = v eps com o vies do DG0 (1 %) | aprovado |  |
| `a_eps15_length_scales_dissolucao_vs_Lfit_gamma10000` |  | N=200 | 9950 | 1 | length_scales()[dissolucao] = L_fit (registrado) | registrado |  |
| `b_lei_DG0_Da_local` |  | N=400 | 6.222e-10 | 0 | max\|d_i - prod(1+Da_k)^-1\| <= 1e-6 | aprovado |  |
| `b_Lfit_sobre_dx_ln1Da_real` |  | N=400 | 0.0002851 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | aprovado |  |
| `b_Lfit_sobre_vtau_1mcs_menos1_Da10_matriz` |  | N=50 | 2.745 | 3.17 | igual a +4.9 %/+44 %/+317 % (1 %) | registrado | spec [ref_matriz] |
| `b_ordem_Lfit_dx_Da10` |  | N=200->400 | 0.8639 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | reprovado | D |
| `b_ordem_Lfit_dx_Da10_par_400_800` |  | N=400->800 | 0.8984 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | reprovado | D |
| `b_padrao_S0_length_scales_vs_Lfit` | S0 | N=400 | -0.004723 | 0 | <= 2 % | aprovado |  |
| `fechado_taxa_sobre_1mcs_tau` |  |  | 0.9963 | 1 | 1 +/- 2 % (a taxa vale (1 - c_s)/tau, nao 1/tau) | aprovado |  |
<!-- /TABELA:V03 -->

<!-- TABELA:V04 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `phreeqc_faces_vs_exp` |  |  | 4.137e-09 | 0 | max_i \|c_i/(c0 e^(-lambda i dx)) - 1\| <= 5e-5, N = 40..320, 2 PV | aprovado |  |
| `e_code_literal_Cr0.5` |  |  | 9.756e-07 | 0 | e_code como escrito na matriz: max_i \|P_i(1 + g lambda lam dx) - P_(i-1)\|/c0 <= 1e-12 (4 PV) | reprovado | E |
| `e_code_com_psi_Cr0.5` |  |  | 7.325e-08 | 0 | idem com G = psi_fines P no lugar de P (4 PV) | reprovado | E |
| `e_code_explicado_Cr0.5` |  |  | 1.198e-13 | 7.325e-08 | residuo apos somar (dx/u) d(phi P)/dt (diferenca finita 3-4 PV) <= 1e-3 do residuo sem correcao | aprovado |  |
| `e_code_equacao_completa_t_ge_1p5PV` |  |  | 2.262e-13 | 0 | residuo por passo das equacoes completas de P e Sf (phi, psi, g, lam_amp reconstruidos) <= 1e-12, t >= 1,5 PV… | aprovado |  |
| `R_out_literal_g1` |  |  | 1.553e-05 | 0 | \|P_N/(c0 e^-lambda L) / [(1 + lambda dx)^-N e^(lambda L)] - 1\| <= 1e-8 (forma literal, g = 1) | reprovado | E |
| `R_out_lei_g_medido` |  |  | 2.712e-06 | 0 | \|R_out/[prod_i (1 + g_i lambda dx)^-1 e^(lambda L)] - 1\| <= 1e-8, 8 rodadas, 4 PV | reprovado | E |
| `R_out_vs_ref_independente` |  |  | 5.906e-14 | 0 | \|R_out_saltfines/R_out_ref - 1\| <= 1e-8, ref = ref_dg0.py com os mesmos fechamentos (4 PV, 8 rodadas) | aprovado |  |
| `R_out_ordem_Cr0.5` |  |  | [1.022, 1.011, 1.005] | 1 | ordem de R_out - 1 em lambda dx: 1,00 +- 0,05 em cada par de malhas | aprovado |  |
| `L_p_vs_dx_sobre_ln1_lambda_dx` |  |  | 2.812e-06 | 0 | \|L_p/[dx/ln(1 + lambda dx)] - 1\| <= 1e-4 (criterio acrescentado; a matriz so pede o registro) | aprovado |  |
| `Cr_independencia_perfil_permanente` |  |  | 7.92e-14 | 0 | max_i \|G_i(Cr = 0,5) - G_i(Cr = 1)\|/G0 <= 1e-10, 4 PV, cada N | aprovado |  |
| `fines_err_in` |  |  | 8.618e-12 | 0 | \|fines_err_in\| <= 1e-12 em todas as rodadas (a e b) | reprovado | S (atribuida) |
| `fines_err_in_menos_residuo_Newton` |  |  | 6.031e-14 | 0 | \|fines_err_in - (soma dt dx sum_i (rP + rSf))/entrada\| <= 1e-12, 16 rodadas | aprovado |  |
| `b_L2_Sf_ordem_Cr0.5` |  |  | [0.9023, 0.9349, 0.9407] | 0.8 | ordem do par fino (160-320) >= 0,8; pares 40-80, 80-160, 160-320 reportados | aprovado |  |
| `b_L2_Sf_extrapolada_Cr0.5` |  |  | 0.0005911 | 0 | \|2 d(320) - d(160)\| <= 1 % (Richardson de 1a ordem) | aprovado |  |
| `vies_Lp_resultados_armazenados` |  |  | 0.04551 | 0 | lambda dx/ln(1 + lambda dx) - 1 (lambda = 0,5) igual aos valores da matriz a 0,05 ponto percentual | aprovado |  |
<!-- /TABELA:V04 -->

<!-- TABELA:V05 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `vf_code_spec_brine_S1_N800` |  | N=800 | 0.007751 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2) | reprovado | D |
| `vf_code_spec_fresh_S1_N800` |  | N=800 | 0.02861 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2) | reprovado | D |
| `vf_code_dev_brine_S1_N800` |  | N=800 | 5.977e-05 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L) | aprovado |  |
| `vf_code_dev_fresh_S1_N800` |  | N=800 | 0.004278 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L) | aprovado |  |
| `vf_code_spec_max_todas_N800` |  | N=800 | 0.05099 | 0 | max abs(vf_code) (janela 0,2-0,8L) sobre as 20 rodadas de 800 celulas, tau = 0,2 | reprovado | D |
| `vf_code_dev_diagL40_S0_fresh_LS1` |  | N=1600, L=40 | 0.0003462 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do trans… | aprovado |  |
| `vf_malha_estendida_spec_fresh_S0` | S0 | N=100-3200 | 0.02936 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,2-0,8L),… | reprovado | D |
| `rel_P_max_spec` |  | N=800 | 0.05099 | 0 | max abs(rel_P) <= 1 % sobre 20 casos de modo casado (janela 0,2-0,8L) | reprovado | D |
| `rel_P_max_spec_n_PHREEQC` |  | N=800 | 0.02032 | 0 | max abs(rel_P) <= 1 % nos 12 casos de modo casado com n da lista do PHREEQC (1,6029; 3,324; 4,0), janela da m… | reprovado | D |
| `delta_estr_max_S1` |  | N=800 | -0.1614 | 0 | max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto S1, 2 influentes x 2 cargas, janel… | reprovado | D |
| `delta_estr_diagL40_S1_fresh_LS1` |  | N=1600, L=40 | -0.0005956 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se fa… | aprovado |  |
| `desvio_fisico_S1_brine_LS1` |  | N=800 | 0.04873 | 0.04066 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do pr… | registrado | E |
| `desvio_fisico_S1_fresh_LS1` |  | N=800 | 0.06744 | 0.03775 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do pr… | registrado | E |
| `desvio_fisico_S0_brine_LS0` |  | N=800 | 0.3426 | 0.3332 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do pr… | registrado | C |
| `desvio_fisico_S1_LS1_banda_V01_brine` |  | algebrico | 0.04066 | [0.02312, 0.04718] | registrado: desvio fisico previsto (S1, carga LS1) no valor central e nos extremos da banda de V01 (c_s em [0… | registrado | E |
| `S0_vs_S1_brine_LS1` |  | N=800 | 1.16 | 1.136 | razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,2-0,8L) | reprovado | D |
| `largura_vs_onda_progressiva_brine` |  | N=200-800 | -0.004383 | 0 | largura 10-90 % extrapolada (Richardson, ordem observada, N = 200, 400, 800) contra a onda progressiva analit… | aprovado |  |
| `offset_ordem_tau_brine` |  | N=800 | [1.162, 1.688] | 1 | ordem observada de abs(offset) em tau a N = 800 (0,2 -> 0,05 -> 0,0125), ambas na faixa bilateral 0,7-1,3 (fa… | reprovado | D |
| `offset_vs_onda_progressiva_tau0p0125_brine` |  | tau = 0,0125,… | 0.01177 | 0 | offset extrapolado (Richardson, tau = 0,0125, L = 2,5, N = 800, 1600, 3200 (nivel 400 so registrado)) contra … | aprovado |  |
| `salt_err_in_max` |  | N=100 | -1.495e-11 | 0 | max abs(salt_err_in) <= 1e-12 sobre todas as rodadas (balances_with_inflow); criterio da matriz mantido e rep… | reprovado | S (demonstrada) |
| `phreeqc_inclinacao_N160` |  | N=160 | 0.0002569 | 0 | abs(v_f/v medido (ajuste 0,2-0,8N) / analitico - 1) <= 0,5 % em N = 160 (extensao da matriz) | aprovado |  |
<!-- /TABELA:V05 -->

<!-- TABELA:V06 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `rel_RH_A_N100` |  | 100 | -0.00137 | 0 | \|rel_RH\| <= 0.5 % | aprovado |  |
| `rel_P_A_N100` |  | 100 | -0.02176 | 0 | \|rel_P\| <= 2 % | reprovado | C |
| `rel_P_decomp_base_de_volume` |  |  | -0.02749 |  | registrado (decomposicao do residuo de rel_P) | registrado | C [mapeamento] |
| `rel_P_decomp_Ca_aberto_contra_fechado` |  |  | 0.006547 |  | registrado (decomposicao do residuo de rel_P) | registrado | C [mapeamento] |
| `rel_P_A_dCa_N100` |  | 100 | -0.1475 | 0 | \|rel_P\| <= 2 % | reprovado | C |
| `E_sf_2VP_N50` |  | 50 | 0.007343 | 0 | \|E_sf\| <= 0.5 % a 2 PV (inicio da janela da matriz) | reprovado | D |
| `E_PQ_alphanum_final_N50` |  | 50 | 0.01291 |  | registrado (sinal) | registrado | E [estrutural] |
| `lin_ratio_sf_literal_N100` |  | 100 | 0.2503 | 0.25 | \|lin_ratio - 0.25\| <= 1e-6 (leitura literal da matriz) | reprovado | sem classe (especificacao) |
| `lin_ratio_PQ_fechado_0.25` |  |  | 0.6788 | 0.25 | registrado; classe E | registrado | E [estrutural] |
| `vf_v_25pc_sf_contra_PQ` |  | 100 | -0.6379 | 0 | registrado (consequencia da linearidade) | registrado | E [estrutural] |
| `rel_RH_DEF_N800` |  | 800 | -0.04164 | 0 | \|rel_RH\| <= 0.5 % (RH nominal da matriz) | reprovado | sem classe (especificacao) |
| `rel_RH_corr_DEF_N800` |  | 800 | 0.0003917 | 0 | \|rel_RH_corr\| <= 0.5 % | aprovado |  |
| `rel_RH_corr_DEF_ordem_de_convergencia` |  |  | 2.41 | 1 | ordem da ultima dobra >= 0.8 | aprovado |  |
| `R1_razao_poro_por_volume_de_salmoura` |  |  | 265.2 | 265 | reproduz 265x da matriz a 5 %; a discrepancia em si e classe C | aprovado | C [calibracao] |
| `balanco_phiM_menos_gammaD` |  |  | 5.741e-13 | 0 | <= 1e-9 | aprovado |  |
| `W_rel_RH_N100` | W | 100 | -0.01758 | 0 | \|rel_RH\| <= 0.5 % (RH nominal da matriz) | reprovado | E |
| `W_rel_RH_corr_N100` | W | 100 | 2.084e-06 | 0 | \|rel_RH_corr\| <= 0.5 % | aprovado |  |
| `W_rel_P_N100` | W | 100 | -0.09604 | 0 | \|rel_P\| <= 2 % | reprovado | C |
| `W_PQ_vf_v_contra_RH_N50` | W | 50 | 0.3867 | 0.3891 | \|rel\| <= 0.5 % (checagem do lado PHREEQC) | reprovado | D |
| `W_fator_desagregacao_medido` | W |  | 23.81 | 23.81 | \|fator gamma - 1\| <= 1e-9 | aprovado |  |
| `W_rel_P_decomp_C_phi_1_sobre_gamma` | W | 100 | -0.01685 |  | registrado (hipotese estrutural, classe E) | registrado | E [estrutural] |
| `W_rel_P_decomp_agua_de_formacao` | W |  | -0.08323 |  | registrado (decomposicao do residuo de rel_P) | registrado | C [mapeamento] |
| `W_form_rel_P_N100` | W | 100 | -0.01258 | 0 | registrado (diagnostico) | registrado | E [mapeamento] |
| `W_cabs_rel_P_N100_diagnostico` | W | 100 | -0.01883 | 0 | registrado (diagnostico) | registrado | C [mapeamento] |
| `W_mineral_dissolvido_sf_contra_PQ` | W |  | 0.8515 | 1 | \|razao - 1\| <= 2 % (mesmo limite de rel_P; criterio meu) | reprovado | C |
<!-- /TABELA:V06 -->

<!-- TABELA:V07 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `onset_d_fstar_code/(abs(df_V/dt) dt) maximo` |  |  | 1.413 | 1 | d_fstar_code <= abs(df_V/dt) dt (razao <= 1), todas as rodadas (criterio como escrito; inatingivel sobre a gr… | reprovado | D |
| `onset: razao maxima nas rodadas curtas com f* fora da grade e eps pequeno (varr…` |  |  | 1.412 | 1 | razao <= 1 (criterio como escrito) com f* fora da grade; eps de 0,001 a 0,95 e dt/tau de 0,005 a 20 | reprovado | D |
| `onset: razao medida contra (1 - eps) R0(dt/tau), R0 = K (1 + r)/(K + r), desvio…` |  |  | 2.329e-09 | 0 | <= 1e-6 (limite fixado pelo executor depois de ver os dados; o resultado esta ao nivel do snes_rtol = 1e-9) | aprovado |  |
| `teto abs(Sa_final/(phi0 s_wr omega_r) - 1) maximo` |  |  | 4.334e-10 | 0 | <= 1e-9, horizonte S_l<1e-9 + max(30 tau, 3) | aprovado |  |
| `G_seco em [G_eq, G_fant]: beta minimo e maximo` |  |  | [0.0001762, 0.5461] | [0, 1] | 0 <= beta <= 1 em todas as rodadas | aprovado |  |
| `beta(tau) inclinacao log-log, tau = 0.05, 0.0125, 0.003 (combinacoes com refino…` |  |  | [0.9982, 0.9987] | 1 | inclinacao em [0.85, 1.15] (beta linear em tau), beta pelo cruzamento interpolado, dt0/4 | aprovado |  |
| `G_seco/G_eq - 1 em tau = 0.003, maximo das combinacoes` |  |  | 0.002811 | 0 | <= 0.5 % (tau <= 0.01), G_seco = primeiro passo com S_l < 1e-9 | aprovado |  |
| `ordem observada em dt do estado X(t* = t_on + tau), minimo e maximo (dt0/tau <=…` |  |  | [0.8844, 1.126] | 1 | p em [0.8, 1.3] (Richardson, 3 niveis de dt, tempo fixo comum), nas combinacoes com dt0/tau <= 1 | aprovado |  |
| `salt_err (Model.balance_errors, global) maximo` |  |  | 4.042e-10 | 0 | <= 1e-12, Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11) | reprovado | S (demonstrada) |
| `salt_err com o Newton apertado (P3: snes_rtol 1e-12, snes_atol 1e-13; 1e-12 ond…` |  |  | 2.694e-13 | 0 | <= 1e-12 (o mesmo criterio; so a tolerancia do Newton muda) | aprovado |  |
| `salt_err com atol = rtol = 1e-12 (P3, nivel L12b) em todas as 108 rodadas, maxi…` |  |  | 1.511e-12 | 0 | registrado: o par (1e-12, 1e-12) completa as 108 rodadas, mas o atol de 1e-12 deixa o pior caso 1,5 vez acima… | registrado |  |
| `salt_err contra a tolerancia do Newton, pior rodada (rtol/atol: 1e-9/1e-11, 1e-…` |  |  | [4.042e-10, 2.867e-11, 2.593e-12, 2.088e-13, 1.511e-12, 1.6… |  | registrado: o erro cai com a tolerancia do Newton | registrado |  |
| `identidade do balanco discreto de sal: max por passo de \|dt soma(F_Y,F_A,F_Sa)…` |  |  | 1.608e-15 | 0 | <= 1e-14 | aprovado |  |
| `metricas fisicas com o Newton apertado, rodadas com a mesma sequencia de passos…` |  |  | 1.79e-09 | 0 | <= 1e-7 (100 vezes o snes_rtol do padrao); limite do executor, fixado antes da analise das 108 rodadas | aprovado |  |
| `water_err da celula no fim vs volume fantasma previsto pela matriz (phi Y/w0), …` |  |  | [0.7413, 1 − 1.5e-09] | 0 | matriz: abs(water_err - phi Y(S_l=0)/w_agua0) <= 5 % do fantasma, tau > 0.01. INAPLICAVEL na 0D (erro de espe… | registrado |  |
| `defeito de agua final da celula (\|water_err\|, tau > 0.01): maximo` |  |  | 0.01727 | 0 |  | registrado | M [codigo] |
| `d_fstar_PQ, S1co2 (omega_r = omega_0) contra PHREEQC com CO2` | S1co2 |  | 3.585e-05 | 0 | abs(d) <= 0.003 | aprovado |  |
| `d_fstar_PQ, S1 com omega_r = omega_0 (1 - c_g) contra PHREEQC com CO2` | S1 (omega_r) |  | 0.01353 | 0 |  | registrado | C [cadeia] |
| `fator_aw = G_99,PQ / G_99,PQ(y constante = y0)` |  |  | 1.128 | 1.12 |  | registrado | E [entre codigos] |
| `r_ef = G_99,sf(c_w,ef)/G_99,PQ contra o fator de base da agua previsto, formula…` | S1 |  | 0.9838 | 0.9852 | abs(r_ef/previsto - 1) <= 1 %, tau = 0.003 | aprovado |  |
| `r_ef = G_99,sf(c_w,ef)/G_99,PQ contra o fator de base da agua previsto, formula…` | S1co2 |  | 0.9838 | 0.9852 | abs(r_ef/previsto - 1) <= 1 %, tau = 0.003 | aprovado |  |
| `r_aq = G_99,sf(c_w,aq)/G_99,PQ contra r_ef/fator_aw (S1)` | S1 |  | 0.8674 | 0.8725 | abs(r_aq/(r_ef/fator_aw) - 1) <= 1 % | aprovado |  |
| `r_decl = G_99,sf(c_w = 0.08)/G_99,PQ contra 1/51 (S1)` | S1 |  | 0.01553 | 0.01961 | registrado (a matriz diz apenas 'perto de 1/51'; o limite de 20 % fixado pelo executor antes de rodar deixa d… | registrado | C [entre codigos] |
| `r_decl = G_99,sf(c_w = 0.08)/G_99,PQ contra 1/51 (S1co2)` | S1co2 |  | 0.01553 | 0.01961 | registrado (a matriz diz apenas 'perto de 1/51'; o limite de 20 % fixado pelo executor antes de rodar deixa d… | registrado | C [entre codigos] |
<!-- /TABELA:V07 -->

<!-- TABELA:V08 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `phreeqc_dn_bruto_mol_kgw` |  |  | 0.03459 |  |  | registrado |  |
| `R_PQ_50C` |  |  | -0.1491 |  |  | registrado |  |
| `phreeqc_identidade_alcalinidade` |  |  | 5.641e-13 | 0 | max \|dn_liq - (ALK0 W0 - ALK W)/2\| <= 1e-4 mol/kgw (todos os pacotes) | aprovado |  |
| `phreeqc_saldo_f99_vs_ALK0W0_2` |  |  | 0.000291 | 0 | \|dn_liq(f=0,99) - ALK0 W0/2\| <= 1e-4 mol/kgw (literal da matriz) | reprovado | sem classe |
| `phreeqc_saldo_final_vs_ALK0W0_2` |  |  | 4.055e-05 | 0 | \|dn_liq(f final) - ALK0 W0/2\| <= 1e-4 mol/kgw | aprovado |  |
| `ponte_B4_saldo_f99_vs_ALK0W0_2` |  |  | 0.0002679 | 0 | \|dCal(f = 0,99) do B4 rerodado - ALK0 W0/2 (60 C, formação identica)\| <= 1e-4 mol/kgw (critério da matriz a… | reprovado | sem classe |
| `ponte_60C_R_PQ` |  |  | -0.1437 |  |  | registrado |  |
| `identidade_celula_com_fluxo_de_M_max` |  |  | 1.869e-12 | 0 | max_t \|phi M - gamma D + (M que saiu pelo fluxo upwind)\| <= 1e-10 (células 0 e 1) | aprovado | M |
| `decaimento_phiM_ordem_dt` |  |  | [0.9976, 0.9986] | 1 | ordem observada em dt dentro de 1 +- 0,25 | aprovado | D |
| `decaimento_phiM_erro_max_grade_nivel1` |  |  | 0.001476 | 0 | idem sobre toda a grade de porta inativa, nivel 1 | reprovado | D |
| `orcamento_finos_celula0_menos_1_max` |  |  | 3.951e-10 | 0 | \|((phi P + Sf + N)(t) + int u psi_fines P dt/dx)/(alpha int r_d+ dt) - 1\| <= 1e-10 na célula 0, Newton do p… | reprovado | S (demonstrada) |
| `orcamento_finos_tolerancia_intermediaria_max` |  |  | 1.679e-11 | 0 | mesmo critério (<= 1e-10, no fim, domínio e célula 0) nas 5 rodadas de pior resíduo, com Newton (rtol 1e-10, … | aprovado |  |
| `R_liq_uma_lcry_menos_R_PQ[S0_cw0p08,eps=15]` | S0_cw0p08_eps15 | 2 celulas | 1.067 | 0 | \|R_liq(uma l_cry atrás) - R_PQ\| <= 0,1 (literal) | reprovado | C |
| `R_liq_uma_lcry_menos_R_PQ[S2_cwfis,eps=15]` | S2_cwfis_eps15 | 2 celulas | 0.1509 | 0 | \|R_liq(uma l_cry atrás) - R_PQ\| <= 0,1 (literal) | registrado | E |
| `R_liq_uma_lcry_menos_R_PQ[v3]` | v3_eps15 | dx = 0.125 | 1.061 | 0 | \|R_liq(uma l_cry atrás da frente) - R_PQ\| <= 0,1 (literal) | reprovado | C |
| `v3_R_irrecuperavel_media` | v3_eps15 |  | 0.07093 |  |  | registrado |  |
| `v3_invariante_celula_seca_deriva` |  |  | 2.201e-17 | 0 | max \|d(phi M - gamma D)\| entre snapshots consecutivos, células secas <= 1e-10 | aprovado | M |
| `vies_skin_k_v3` | v3_eps15 |  | -21.98 | 0 | skin_k(armazenado) - skin_k(D := 0 nas células com S_l = 0), PVI 0,35, pesos de L = 100 | registrado |  |
| `D_bruto_absoluto_sf_sobre_PHREEQC` | S2_ceDCa_eps0p015 |  | 1.021 | 1 | gamma D_bruto / (dn_bruto V_cal W_res) = 1 +- 5 % (eps = 0,015, S1 + c_w físico, c_e por dCa) | aprovado | C |
<!-- /TABELA:V08 -->

<!-- TABELA:V09 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `PHREEQC: n_int medio contra analitico (W0/M_w)(1-y0)/y0` |  |  | -0.001174 | 0 | \|n_int/analitico - 1\| <= 0,3 % | aprovado |  |
| `c_RH maximo \|v_dry/v_C - 1\|, malha mais fina de cada configuracao (S1)` |  | 320 | -0.0003167 | 0 | \|c_RH\| <= 1 % | aprovado |  |
| `v_dry dentro de [v_b, v_a] em todas as rodadas (estrito)` | S0+S1 |  | 2 | 0 | v_b <= v_dry <= v_a | reprovado | D |
| `beta_f decresce monotonamente com tau a dx fixo (series de 3 niveis)` |  |  | 12 | 12 | beta_f(0,2) > beta_f(0,05) > beta_f(0,0125) | aprovado |  |
| `teto_1D, maior \|teto_1D - 1\| entre as rodadas` |  | 320 | 0.0001384 | 0 | \|teto_1D - 1\| <= 1e-3 | aprovado |  |
| `water_err contra o volume fantasma previsto, maior desvio relativo` |  | 160 | 3.109e-08 | 0 | <= 5 % | aprovado |  |
| `ACHADO: beta_f, S2 (c_w fisico, c_g 0,0263), tau 0,2, malha mais fina` | S2 | 640 | 0.4342 | 0.1 | reportado; beta_f > 0,1 e achado de modelo (H3) | reprovado | M (achado de modelo) |
| `dt efetivo a ~metade em c_w = 0,001559 (rodada de razao dt_med mais proxima de …` | S2 | 640 | 0.00397 | 0 | < 0,5 % | aprovado |  |
| `dt efetivo reduzido em c_w = 0,001559: maior variacao de v_dry entre todas as r…` | S2 | 640 | 0.005928 | 0 | registrado | registrado | D |
| `beta_f (S2, tau 0,2), N=640, no menor dt testado (teto 0,02) e extrapolacao dt …` | S2 | 640 | 0.5227 | 0.4342 | registrado | registrado | M |
| `dependencia de v_dry em dt em c_w = 0,08 (S1, c_g 0,0263, tau 0,2): maior varia…` | S1 c_w=0,08 |  | 0.01116 | 0 | registrado | registrado | D |
| `r_front = Gamma_sf/Gamma_PQ (base de massa), c_w = y0, beta_f < 0,05` | S2 | 640 | 1.01 | 1 | 0,99 <= r_front <= 1,02 | aprovado |  |
| `r_front com c_w declarado 0,08 contra a previsao Gamma_a(0,08)/Gamma_PQ` | S1 (c_w declarado) | 80 | 0.02098 | 0.02098 | ~1/51 (classe C); aqui \|r/previsao - 1\| <= 3 % | aprovado | C |
| `Pi_a/Pi_PQ (PV de CO2 por PV seco, limite a contra PHREEQC)` | S2 |  | 0.9932 | 0.992 | previsao da matriz 0,992 +- 0,005 | aprovado | E |
| `delta_sf literal (fim do passo em que a celula i seca), S2, tau 0,2, N=320` | S2 | 320 | 0.01464 | 0 | <= 1e-3 | reprovado | D |
| `delta_sf no menor dt testado (dt = 0.00125; N=160, c_w = 0,08)` | S1 c_w=0,08 | 160 | 0.001956 | 0 | <= 1e-3 | reprovado | D |
| `delta_PQ = 1 - W_{i+1}/W0 quando a celula i seca (media das celulas 2 a 6)` |  |  | 0.1272 | 0.1 | reportado como diferenca estrutural (E) | registrado | E |
<!-- /TABELA:V09 -->

<!-- TABELA:V10 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `teto_S1_sobre_PHREEQC_CO2` | S1 |  | -8.184e-06 | 0 | \|razao - 1\| <= 5e-4 | aprovado |  |
| `diluicao_PHREEQC` |  |  | 0.9737 | 0.9737 | \|v_b0/v_bCO2 - (1 - c_g,S1)\| <= 5e-4 | aprovado |  |
| `law_ratio_N2000` | S0 | 2000 | 1.019 | 1 | em [0.98, 1.02] | aprovado |  |
| `law_ratio_N2000` | S1 | 2000 | 1.016 | 1 | em [0.98, 1.02] | aprovado |  |
| `law_ratio_N2000` | S1g | 2000 | 1.016 | 1 | em [0.98, 1.02] | aprovado |  |
| `rh_hist_law_ratio_dk4_N4000` | S0 | 4000 | 1.001 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, me… | registrado |  |
| `rh_hist_law_ratio_dk4_N4000` | S1 | 4000 | 1.001 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, me… | registrado |  |
| `rh_hist_law_ratio_dk4_N4000` | S1g | 4000 | 1.001 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, me… | registrado |  |
| `rh_hist_fracao_dk4_N4000` | S0 | 4000 | 0.95 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (… | registrado |  |
| `rh_hist_fracao_dk4_N4000` | S1 | 4000 | 0.9607 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (… | registrado |  |
| `rh_hist_fracao_dk4_N4000` | S1g | 4000 | 0.9602 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (… | registrado |  |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S0 | 4000 | 1.002 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado |  |
| `erro_diluicao_N2000` | S0 | 2000 | 0.04122 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | reprovado | sem classe (H3) |
| `erro_diluicao_N2000` | S1 | 2000 | 0.03424 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | reprovado | sem classe (H3) |
| `erro_diluicao_N2000` | S1g | 2000 | 0.03496 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | reprovado | sem classe (H3) |
| `erro_diluicao_controle_f_N2000` | S1 | 2000 | 1.991e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | aprovado |  |
| `erro_diluicao_controle_f_N2000` | S1g | 2000 | 2.063e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | aprovado |  |
| `erro_diluicao_fisico_N2000` | S0 | 2000 | -0.1064 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | reprovado | C |
| `erro_diluicao_fisico_N2000` | S1 | 2000 | 0.03195 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | reprovado | sem classe (H3) |
| `erro_diluicao_fisico_N2000` | S1g | 2000 | 0.008387 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | reprovado | E |
| `erro_diluicao_fisico_controle_f_S2_N500` | S2 | 500 | -4.135e-05 | 0 | \|omega_bif/omega_0 - 0.9737\| <= 0.005 (diluicao fisica do PHREEQC), phi constante, c_w fisico | aprovado |  |
| `fator_med_N2000` |  | 2000 | 1.721 | 1.717 | \|fator_med/fator_RH - 1\| <= 3 % | aprovado |  |
| `plateau_convergido_1000_2000` | S0 | 2000 | 6.617e-05 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | aprovado |  |
| `plateau_convergido_1000_2000` | S1 | 2000 | -0.000713 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | aprovado |  |
| `plateau_convergido_1000_2000` | S1g | 2000 | -0.0006215 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | aprovado |  |
| `Sa0_ate_phi0_omega0` | S0 |  | 0.9193 | 1 | Sa(0) <= phi0 omega_0 (estrito) | aprovado |  |
| `Sa0_sobre_plato_cresce_com_refino` | S0 |  | 0.02084 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | reprovado | D |
| `Sa0_sobre_plato_cresce_com_refino` | S1 |  | 0.02423 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | reprovado | D |
| `Sa0_sobre_plato_cresce_com_refino` | S1g |  | 0.0236 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | reprovado | D |
| `lag_sobre_l_cry` | S0 |  | [0.4978, 0.634] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | reprovado | sem classe |
| `lag_sobre_l_cry` | S1 |  | [0.4091, 0.4648] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | reprovado | sem classe |
| `salt_err_max` |  |  | 1.153e-11 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model) | reprovado | S (atribuida) |
| `salt_err_max_L100` |  |  | 1.222e-12 | 0 | \|salt_err\| <= 1e-12 (series a, b, d, f: L = 100, N >= 400; exclui a_S0_N125 e os controles diagnosticos g1,… | reprovado | S (atribuida) |
<!-- /TABELA:V10 -->

<!-- TABELA:V11 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `identidade_discreta_literal` |  | N=80 | 8.959e-06 | 0 | max_i \|G_i/G_{i-1} - 1/(1 + k_i dx)\| <= 1e-8 (P0 = 1e-5; k do estado final) | reprovado | sem classe (codigo) |
| `identidade_discreta_literal_P0_1e-7` |  | N=160 | 6.572e-09 | 0 | a identidade literal <= 1e-8 no limite P0 -> 0 (P0 = 1e-7; lambda = 0,5, b = 5) | aprovado |  |
| `equacao_de_P_por_passo_t_ge_1_transito` |  |  | 6.244e-12 | 0 | max \|residuo reconstruido da eq. de P\| dx/(u G0) <= 1e-9 (rtol do Newton) em todas as rodadas, t >= 1 trans… | aprovado | M [codigo] |
| `E_saltfines_vs_referencia_independente` |  |  | 1.379e-11 | 0 | \|E_saltfines/E_ref - 1\| <= 1e-8 em x_E | aprovado | M [codigo] |
| `E_saltfines_vs_DG0_analitico_literal` |  | N=640 | 0.007696 | 0 | \|E_saltfines/E_DG0(k congelado) - 1\| <= 1e-8, P0 = 1e-5 | reprovado | sem classe (codigo) |
| `orcamento_finos_P0_1e-5` |  |  | 8.402e-12 | 0 | \|fines_err_in\| <= 1e-12 (injetado = efluente + P armazenado + Sf) | reprovado | S (atribuida) |
| `orcamento_finos_menos_residuo_de_Newton` |  |  | 1.09e-14 | 0 | \| \|fines_err_in\| - \|soma dos residuos de Newton acumulados\|/entrada \| <= 1e-12 | aprovado |  |
| `independencia_do_portador_G` |  |  | 1.291e-09 | 0 | max \|G_salmoura - G_gas\|/G0 <= 1e-8 (regime; gas seco S_l = 0, C = 1, Y = 0, chi_gas_fines = 1) | aprovado | M [codigo] |
| `E_independe_de_dt` |  |  | 4.814e-09 | 0 | \|E(Cr)/E(Cr=1) - 1\| <= 1e-6 para Cr = 0,5 e 2 (resto da realimentacao por Sf com atraso O(dt): ~2e-4 x dt/T) | aprovado |  |
| `PHREEQC_E_vs_exp_Nc_celulas` | v3 |  | 4.474e-10 | 0 | \|E_PHREEQC/exp(-sum k_i dx) - 1\| <= 1e-4 em x_E | aprovado |  |
| `lacuna_saltfines_PHREEQC_vs_vies_DG0_malha_fina` |  | N=640 | 0.0005077 | 0 | \|(E_sf/E_PHREEQC,full)/(E_DG0/E_exp) - 1\| <= 1e-3 em N = 640, P0 = c0 = 1e-5 (tolerancia propria, sem justi… | aprovado | D [referencia] |
| `lacuna_diferenca_cai_a_1a_ordem` |  | 320-640 | 0.9471 | 1 | ordem log2 do maximo sobre os 6 pares (lambda, b) da diferenca acima, par 320-640, em [0,8; 1,2] | aprovado | D [referencia] |
| `ordem_da_lacuna_par_320_640_lambda2.5` |  | 320-640 | 1.136 | 1 | ordem log2(gap_N/gap_2N) do par fino em [0,9; 1,1] para b = 0, 5, 20 | reprovado | D |
| `razao_amplificacao_N640_lambda0.5` | v3 | N=640 | 0.003651 | 0 | \|ln E(b)/ln E(0) / [1 + b <g Sa>/(phi0 <g>)] - 1\| <= 1 % em N = 640 (b = 5 e 20; P0 = 1e-5; medias em [0, x… | aprovado | D [referencia] |
| `razao_amplificacao_N640_lambda2.5` | v3 | N=640 | 0.01856 | 0 | \|ln E(b)/ln E(0) / [1 + b <g Sa>/(phi0 <g>)] - 1\| <= 1 % em N = 640 (b = 5 e 20; P0 = 1e-5; medias em [0, x… | reprovado | D |
| `realimentacao_dif_sf_ph_pela_sensibilidade_DG0` |  | N=640 | 0.4495 | 0 | max sobre os 6 pares (lambda, b) de \|dlnE_sf - w dlnE_PHREEQC\| / (Nc P0) <= 1, com dlnE = ln[E(P0 = 1e-3)/E… | aprovado | D [referencia] |
| `F4_refeito_vs_bateria_saida_pp` |  |  | 0.02071 | 0 | \|fracao que sai (local - bateria)\| <= 0,02 ponto percentual nos 12 casos (valor de M2; saida = soma medida … | reprovado | sem classe (ponte) |
| `mapa_beta_F4_para_b_lambda` |  |  | 196.3 | 5 | registrado (relacao da matriz, beta <-> b V_hal/(phi0 V_total), explicitada): b Sa/phi0 = beta n_hal com Sa/p… | registrado |  |
<!-- /TABELA:V11 -->

<!-- TABELA:V12 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `reproducao_historico_v3_S0_800` | S0 | 800 | 0 | 0 | max \|skin_k(nova) - skin_k(v3_historico.csv)\| <= 1e-10 (18 amostras, PVI 0.02 a 0.35) | aprovado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S0 | 800 | [115.2, 10.95, 0.1181, 0.01471] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S1 | 800 | [73.24, 7.682, 0.136, 0.02258] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S1g | 800 | [73.28, 7.734, 0.1356, 0.02269] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S2 | 800 | [21.07, 4.196, 0.1755, 0.1421] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3 | 800 | [25.96, 4.76, 0.1504, 0.1169] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3A (sensibilidade) | 800 | [26.67, 4.805, 0.1476, 0.114] |  | registrado | registrado |  |
| `fator_sal_plato_N800` | S1 | 800 | 1.721 | 1.716 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | S1g | 800 | 1.762 | 1.756 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_cs | 800 | 2.001 | 2.004 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_cg1 | 800 | 0.8604 | 0.8542 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_cg2 | 800 | 0.8808 | 0.872 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_ce | 800 | 0.9653 | 0.9472 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_ceA (sensibilidade) | 800 | 0.9628 | 0.9439 | registrado | registrado |  |
| `fator_sal_plato_N2000` | so_ce | 2000 | 0.967 | 0.9487 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_integral_pred_vC_N800` | so_cs | 800 | 2.075 | 2.074 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_cg1 | 800 | 0.9965 | 0.9957 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_cg2 | 800 | 0.9982 | 0.9479 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_ce | 800 | 0.8937 | 0.8423 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_ceA (sensibilidade) | 800 | 0.8853 | 0.832 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N2000` | so_ce | 2000 | 0.9069 | 0.8576 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `plato_S2_contra_RH_sal` | S2 | 400 | 0.01068 | 0.0106 | \|plateau/(T_a - F_a/v_dry) - 1\| <= 3 %, estado a frente medido (dk4) no intervalo de secagem da janela | aprovado |  |
| `plato_S2_sobre_teto_fechado` | S2 | 400 | 0.005664 | 0 | registrado (previsto < 6 %): plateau/(phi0 s_wr omega_0 (1 - c_g)) - 1 | registrado |  |
| `razao_velocidades_S2_S1` | S2/S1 | 400 | 0.02238 | 0.02198 | \|v_dry(S2)/v_dry(S1) / (v_C(S2)/v_C(S1)) - 1\| <= 5 % | aprovado |  |
| `equivalencia_tempo_x_dry` | S2/S1 | 400 | 0.1406 | 0.25 | max \|x_dry(t; S2) - x_dry(r t; S1)\| <= 1 celula (dx = 0.25) em 0 <= x_dry <= 3, r = v_C(S2)/v_C(S1) | aprovado |  |
| `chegada_CO2_pvi` | B_S0 | 800 | 0.3703 |  | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado |  |
| `chegada_CO2_pvi` | B_S1 | 800 | 0.2483 |  | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado |  |
| `interacao_ln_skin_k` | S2 | 800 | 0.4244 |  | registrado: ln(skin(S2)/skin(S0)) - soma_k ln(skin(so_k)/skin(S0)), k = cs, cg1, cw | registrado |  |
| `incremento_c_e_S2_para_S3` | S3/S2 | 800 | [0.2086, 0.2258] |  | registrado: ln(skin(S3)/skin(S2)) (c_e fisico sobre S2) contra ln(skin(so_ce)/skin(S0)) (c_e sobre S0), skin_k | registrado |  |
| `elasticidade_skin_k_1000_vs_2000` | so_cw | 1000/2000 | 0.4017 | 0.4228 | \|E(2000)/E(1000) - 1\| <= 5 % | aprovado |  |
| `elasticidade_skin_k_1000_vs_2000` | so_cs | 1000/2000 | 0.6348 | 0.649 | \|E(2000)/E(1000) - 1\| <= 5 % | aprovado |  |
| `declarado_vs_calibrado_skin_k` | S0/S2 | 800 | 1.699 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => erro de calibracao (classe C) do S0 | registrado | C |
| `declarado_vs_calibrado_skin_k_S3` | S0/S3 | 800 | 1.49 | 0 | registrado: \|ln(S0/S3)\| > meia largura da banda de S3 => erro de calibracao (classe C) do S0 | registrado | C |
| `declarado_vs_calibrado_skin_k_longa_pvi10` | S0/S2 | 400 | 1.783 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `salt_err_max_todas` |  |  | 2.106e-12 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model), Newton do pacote (snes_r… | reprovado | S (demonstrada) |
| `fines_err_max_todas` |  |  | 1.021e-12 | 0 | \|fines_err\| <= 1e-12 em todas as amostras de todas as rodadas, Newton do pacote (snes_rtol 1e-9, snes_atol … | reprovado | S (demonstrada) |
| `salt_err_max_Newton_apertado` |  |  | 9.432e-15 | 0 | \|salt_err\| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3) | aprovado |  |
| `fines_err_max_Newton_apertado` |  |  | 1.221e-15 | 0 | \|fines_err\| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3) | aprovado |  |
| `saidas_com_Newton_apertado_desvio_relativo` |  |  | 1.78e-10 | 0 | max sobre amostras e rodadas do desvio relativo (rtol 1e-12, atol 1e-12 contra o padrao) de skin_k, k_glob, s… | aprovado |  |
<!-- /TABELA:V12 -->
