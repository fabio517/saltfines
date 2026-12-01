```
beta_a (alvo composto, sigma_s do modelo) = 9.445 (piso: False); MC p2.5/p16/p50/p84/p97.5 = 0.00/3.83/9.43/15.45/21.51; no piso 0.044; chi2(beta=0) 2.871
Rostami central pvi 200, seca 0.705; passos 25888 cortes 247 t 1689 s
CLASSE (a), sem beta:
  Sw_ent: medido 0.0005 modelo 0.0000
  Sw_sai: medido 0.0721 modelo 0.2872
  Sw_comp: medido 0.0400 modelo 0.1479
  dphi_rel_ent: medido -0.0688 modelo -0.0417
  dphi_rel_sai: medido -0.0413 modelo -0.0420
  dphi_rel_comp: medido -0.0552 modelo -0.0418
  sal_g_ent: medido 1.1400 modelo 1.7977
  sal_g_sai: medido 1.0600 modelo 1.9210
  sal_g_comp: medido 2.2000 modelo 3.7188
  fracao_seca_do_testemunho: medido 0.9170 modelo 0.6932
CLASSE (b), com beta:
  k_ent: medido 0.6833 +- 0.0387; ajustado 0.7776 (+9.4 pp, +2.44 dp); nulo 0.8556 (+17.2 pp, +4.46 dp); tese 0.0737
  k_sai: medido 0.8915 +- 0.0504; ajustado 0.7762 (-11.5 pp, -2.29 dp); nulo 0.8546 (-3.7 pp, -0.73 dp); tese 0.0731
  k_comp: medido 0.7769 +- 0.0439; ajustado 0.7769 (+0.0 pp, +0.00 dp); nulo 0.8551 (+7.8 pp, +1.78 dp); tese 0.0734
  sigma_s ent/sai (com estufa) 0.01061/0.01069; sem estufa 0.01061/0.00452
  alt sem_correcao_de_estufa: beta_a 19.264 k_ent 0.7104 k_sai 0.8521 k_comp 0.7769
  alt alvo_plugue_de_entrada: beta_a 23.763 k_ent 0.6833 k_sai 0.6815 k_comp 0.6824
  alt alvo_plugue_de_saida: beta_a 0.000 k_ent 0.8556 k_sai 0.8546 k_comp 0.8551
  alt n_kc_2: beta_a 13.957 k_ent 0.7776 k_sai 0.7762 k_comp 0.7769
  alt n_kc_3: beta_a 9.445 k_ent 0.7776 k_sai 0.7762 k_comp 0.7769
  alt n_kc_4: beta_a 5.122 k_ent 0.7777 k_sai 0.7762 k_comp 0.7769
  sens R_swr418: pvi 200 beta_a 13.011 | com beta central: k_ent 0.8012 k_sai 0.8004 k_comp 0.8008 | Sw_comp 0.088 sal_g 3.27 seca 0.800 sig_f 0.0000
  sens R_swr544: pvi 200 beta_a 6.742 | com beta central: k_ent 0.7553 k_sai 0.7537 k_comp 0.7545 | Sw_comp 0.206 sal_g 4.15 seca 0.630 sig_f 0.0000
  sens R_tau01: pvi 200 beta_a 9.445 | com beta central: k_ent 0.7776 k_sai 0.7762 k_comp 0.7769 | Sw_comp 0.148 sal_g 3.72 seca 0.705 sig_f 0.0000
  sens R_tau10: pvi 200 beta_a 9.445 | com beta central: k_ent 0.7777 k_sai 0.7762 k_comp 0.7769 | Sw_comp 0.151 sal_g 3.72 seca 0.700 sig_f 0.0000
  sens R_N100: pvi 200 beta_a 9.416 | com beta central: k_ent 0.7771 k_sai 0.7763 k_comp 0.7767 | Sw_comp 0.149 sal_g 3.72 seca 0.700 sig_f 0.0000
  sens R_N400: pvi 200 beta_a 9.460 | com beta central: k_ent 0.7779 k_sai 0.7762 k_comp 0.7770 | Sw_comp 0.148 sal_g 3.72 seca 0.708 sig_f 0.0000
  sens R_soNaCl: pvi 200 beta_a 16.643 | com beta central: k_ent 0.8208 k_sai 0.8197 k_comp 0.8202 | Sw_comp 0.141 sal_g 2.92 seca 0.720 sig_f 0.0000
  sens R_finos: pvi 200 beta_a 0.000 | com beta central: k_ent 0.4165 k_sai 0.4195 k_comp 0.4181 | Sw_comp 0.024 sal_g 3.86 seca 0.950 sig_f 0.0390
malha: {'pvi_comum': 200, 'R_N100': {'celulas': 100, 'dt_max': 0.4, 'Sw_comp': 0.1485084713711883, 'fracao_seca': 0.7, 'sigma_s_total_medio': 0.010662198330957622, 'sigma_s_retido_medio': 0.0074350728534702416, 'k_comp_beta_central': 0.7766963652431377, 'beta_a_neste_pvi': 9.415751868547382, 'n_steps': 13046, 'n_cuts': 169, 'salt_err': 6.090673117672576e-12, 'water_err': 5.084929760539238e-12}, 'R_central': {'celulas': 200, 'dt_max': 0.2, 'Sw_comp': 0.14792607432432306, 'fracao_seca': 0.705, 'sigma_s_total_medio': 0.010650267110829796, 'sigma_s_retido_medio': 0.007473639594062145, 'k_comp_beta_central': 0.7769167861124296, 'beta_a_neste_pvi': 9.445039518784661, 'n_steps': 25888, 'n_cuts': 247, 'salt_err': 3.379441347614195e-12, 'water_err': 1.724031861227538e-05}, 'R_N400': {'celulas': 400, 'dt_max': 0.1, 'Sw_comp': 0.1478152757603614, 'fracao_seca': 0.7075, 'sigma_s_total_medio': 0.010644046616181775, 'sigma_s_retido_medio': 0.007492249151436514, 'k_comp_beta_central': 0.7770316720785403, 'beta_a_neste_pvi': 9.460328579442802, 'n_steps': 51500, 'n_cuts': 356, 'salt_err': 9.05432146409372e-12, 'water_err': 0.00021119648203813177}}
fechamento direto (sigma_s medido):
  ent: sigma 0.0177 KC 0.7702 beta 7.19 | n=2: 11.90 n=4: 2.80 | MC p2.5/p50/p97.5 -1.3/7.1/25.6 P(beta<=0) 0.06
  sai: sigma 0.0104 KC 0.8573 beta -3.69 | n=2: 0.29 n=4: -7.50 | MC p2.5/p50/p97.5 -13.2/-3.8/21.2 P(beta<=0) 0.71
  comp: sigma 0.0141 KC 0.8125 beta 3.26 | n=2: 7.61 n=4: -0.85 | MC p2.5/p50/p97.5 -5.6/3.3/25.4 P(beta<=0) 0.28
  comp_k_da_tabela: sigma 0.0141 KC 0.8125 beta 2.29
  ent_pela_massa: sigma 0.0067 KC 0.9070 beta 48.66
  ent_pelo_volume_de_poro: sigma 0.0204 KC 0.7387 beta 3.97
  sai_pela_massa: sigma 0.0059 KC 0.9169 beta 4.84
  sai_pelo_volume_de_poro: sigma 0.0116 KC 0.8424 beta -4.76
  comp_pela_massa: sigma 0.0063 KC 0.9121 beta 27.62
  comp_pelo_volume_de_poro: sigma 0.0159 KC 0.7904 beta 1.09
balanco de agua: evaporar 16.83 g; maximo 12.92 g; razao 1.303; Sw minimo so evap 0.143; modelo 0.148
sal: inicial 7.64 g; medido 2.20 g (0.288); com perda de graos 4.25; pelo dVp 5.54; modelo 3.72
finos Rostami: {'k_limpo_comp': 0.9712, 'perda_medida': 0.0288, 'dp_1sigma': 0.0566, 'modelo_TCB_finos_k_so_KC_sem_sal': 0.5559, 'sigma_f_medio_TCB': 0.039, 'teto_beta_f_sigma_f_2dp': 0.1276}
Bacci 1: sigma 0.0101 med 0.693 KC 0.849 prev(aj) 0.776 prev(tese) 0.077 beta impl 22.4 (valores absolutos 22.4)
Bacci 2: sigma 0.0315 med 0.403 KC 0.589 prev(aj) 0.454 prev(tese) 0.018 beta impl 14.6 (valores absolutos 17.4)
Bacci 3: sigma 0.0432 med 0.331 KC 0.475 prev(aj) 0.337 prev(tese) 0.011 beta impl 10.0 (valores absolutos 10.1)
Bacci 4: sigma 0.0657 med 0.138 KC 0.303 prev(aj) 0.187 prev(tese) 0.005 beta impl 18.2 (valores absolutos 10.8)
Bacci resumo: {'beta_a_minimos_quadrados': 15.06, 'rms_pp': 3.19, 'rms_pp_beta_ajustado': 5.43, 'rms_pp_beta_tese': 40.27, 'rms_pp_so_KC': 16.34}
Yusof inventario_TCB (sigma_ai 0.04): beta_f 0.000 (piso True) faixa 0.00-0.00; RIC0 so KC 32.10; sigma_f medio 0.02147; produto 0.0000; beta_a aparente None
  0: med 5.3 dissolvido 32.10 no lugar(Rost) 32.10 (tese) 32.10 aparente None seca 0.205 sig_s 0.00000 max 0.00000
  6000: med 6.0 dissolvido 31.82 no lugar(Rost) 32.00 (tese) 37.54 aparente None seca 0.205 sig_s 0.00006 max 0.00034
  30000: med 13.6 dissolvido 31.31 no lugar(Rost) 32.27 (tese) 53.65 aparente None seca 0.205 sig_s 0.00033 max 0.00171
  100000: med 27.3 dissolvido 30.82 no lugar(Rost) 34.25 (tese) 75.36 aparente None seca 0.200 sig_s 0.00112 max 0.00599
Yusof inventario_reduzido (sigma_ai 0.004): beta_f 22.596 (piso False) faixa 12.60-33.03; RIC0 so KC 0.66; sigma_f medio 0.00215; produto 0.0486; beta_a aparente 339.30164778396744
  0: med 5.3 dissolvido 5.30 no lugar(Rost) 5.30 (tese) 5.30 aparente 5.300000000000004 seca 0.155 sig_s 0.00000 max 0.00000
  6000: med 6.0 dissolvido 4.90 no lugar(Rost) 5.03 (tese) 9.29 aparente 6.49195183688499 seca 0.155 sig_s 0.00005 max 0.00033
  30000: med 13.6 dissolvido 4.17 no lugar(Rost) 4.82 (tese) 23.04 aparente 11.775167312575164 seca 0.150 sig_s 0.00023 max 0.00170
  100000: med 27.3 dissolvido 3.58 no lugar(Rost) 5.98 (tese) 50.01 aparente 27.29999999999999 seca 0.150 sig_s 0.00081 max 0.00597
Yusof produto: [{'sigma_ai': 0.002, 'beta_f': 58.83027485078255, 'sigma_f_medio': 0.0011493293690178102, 'produto': 0.06761536267339426, 'RIC_so_KC': -1.1364814733790585}, {'sigma_ai': 0.004, 'beta_f': 22.596339577883995, 'sigma_f_medio': 0.0021518549996737777, 'produto': 0.048624046294996136, 'RIC_so_KC': 0.6577373739277914}, {'sigma_ai': 0.008, 'beta_f': 2.678388786274231, 'sigma_f_medio': 0.004173869860486679, 'produto': 0.01117924622969551, 'RIC_so_KC': 4.2263667683229205}]
Yusof extras: {'100000_sem_finos': {'RIC_beta_a_rostami': 2.225091824051828, 'RIC_so_KC': 1.438129967399393, 'fracao_seca': 0.145, 'sigma_s_medio': 0.0007855190357705134}}
```
