| Métrica | Conjunto | Malha | Valor | Referência | Critério | Passou | Classe |
|---|---|---|---|---|---|---|---|
| `halita_final_sobre_n0` | - | - | 2.473e-05 | 0 | \|n_hal/n0 - 1\| <= 5e-5 | sim | none |
| `conservacao_Na_PHREEQC` | - | - | 2.534e-10 | 0 | <= 1e-9 | sim | none [ferramenta] |
| `diluicao_PHREEQC` | - | - | 0.9737 | 0.9737 | \|v_b0/v_bCO2 - (1 - c_g,S1)\| <= 5e-4 | sim | none |
| `teto_S1_sobre_PHREEQC_CO2` | S1 | - | -8.184e-06 | 0 | \|razao - 1\| <= 5e-4 | sim | none |
| `teto_S1_sobre_PHREEQC_halita` | S1 | - | 1.606e-05 | 0 | \|razao - 1\| <= 5e-4 (contra a halita calculada pelo PHREEQC, nao a formula) | sim | none |
| `teto_S0_sobre_PHREEQC_CO2` | S0 | - | 0.72182 | 0 | registrado | registrado | C |
| `teto_S1g_sobre_PHREEQC_CO2` | S1g | - | -0.022958 | 0 | registrado | registrado | E |
| `reproducao_plato_S0_armazenado` | S0 | - | 0 | 0 | <= 1e-9 (absoluto) | sim | none [ferramenta] |
| `reproducao_VTU_v3_S0_800` | S0 | - | 0 | 0 | max \|dif\| <= 1e-9 | sim | none [ferramenta] |
| `truncamento_L6_vs_L12` | S0 | - | 4.350e-13 | 0 | max \|Z(L=6) - Z(L=12)\| <= 1e-9 | sim | none [ferramenta] |
| `law_ratio_N1000` | S0 | 1000 | 1.0161 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N1000` | S0 | 1000 | 0.031439 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N1000` | S0 | 1000 | 0.0059014 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N1000` | S0 | 1000 | -0.11617 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | C |
| `law_ratio_N2000` | S0 | 2000 | 1.0188 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N2000` | S0 | 2000 | 0.04122 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N2000` | S0 | 2000 | 0.0058501 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N2000` | S0 | 2000 | -0.10639 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | C |
| `law_ratio_N1000` | S1 | 1000 | 1.0126 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N1000` | S1 | 1000 | 0.023943 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N1000` | S1 | 1000 | 0.0054275 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N1000` | S1 | 1000 | 0.021655 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | none [H3] |
| `law_ratio_N2000` | S1 | 2000 | 1.0161 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N2000` | S1 | 2000 | 0.034241 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N2000` | S1 | 2000 | 0.0057786 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N2000` | S1 | 2000 | 0.031953 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | none [H3] |
| `law_ratio_N1000` | S1g | 1000 | 1.0128 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N1000` | S1g | 1000 | 0.024668 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N1000` | S1g | 1000 | 0.0054801 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N1000` | S1g | 1000 | -0.0019098 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | sim | none [cancelamento] |
| `law_ratio_N2000` | S1g | 2000 | 1.0155 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N2000` | S1g | 2000 | 0.034965 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N2000` | S1g | 2000 | 0.0058736 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N2000` | S1g | 2000 | 0.0083871 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | E |
| `law_ratio_N4000` | S0 | 4000 | 1.0184 | 1 | registrado (r2): refino alem das malhas da matriz | registrado | none |
| `erro_diluicao_N4000` | S0 | 4000 | 0.044403 | 0 | registrado (r2) | registrado | none [H3] |
| `law_ratio_N4000` | S1 | 4000 | 1.0156 | 1 | registrado (r2): refino alem das malhas da matriz | registrado | none |
| `erro_diluicao_N4000` | S1 | 4000 | 0.037048 | 0 | registrado (r2) | registrado | none [H3] |
| `law_ratio_N4000` | S1g | 4000 | 1.0139 | 1 | registrado (r2): refino alem das malhas da matriz | registrado | none |
| `erro_diluicao_N4000` | S1g | 4000 | 0.03771 | 0 | registrado (r2) | registrado | none [H3] |
| `law_ratio_VTU_v3_pvi0.30` | S0 | 800 | 1.0221 | 1 | registrado (resultado armazenado) | registrado | none |
| `law_ratio_VTU_v3_pvi0.35` | S0 | 800 | 1.0206 | 1 | registrado (resultado armazenado) | registrado | none |
| `law_ratio_b800_pvi0.30` | S0 | 800 | 1.0221 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.35` | S0 | 800 | 1.0206 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.30` | S1 | 800 | 1.0148 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.35` | S1 | 800 | 1.0174 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.30` | S1g | 800 | 1.0135 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.35` | S1g | 800 | 1.0172 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_f_N500` | S0 | 500 | 1.0168 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N500` | S0 | 500 | 1.862e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N1000` | S0 | 1000 | 1.0118 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N1000` | S0 | 1000 | 1.921e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N2000` | S0 | 2000 | 1.009 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N2000` | S0 | 2000 | 1.903e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N4000` | S0 | 4000 | 1.0079 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N4000` | S0 | 4000 | 1.510e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N500` | S1 | 500 | 1.0204 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N500` | S1 | 500 | 2.361e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N1000` | S1 | 1000 | 1.0151 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N1000` | S1 | 1000 | 2.120e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N2000` | S1 | 2000 | 1.0148 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N2000` | S1 | 2000 | 1.991e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N4000` | S1 | 4000 | 1.0131 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N4000` | S1 | 4000 | 1.805e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N500` | S1g | 500 | 1.0151 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N500` | S1g | 500 | 2.338e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N1000` | S1g | 1000 | 1.0134 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N1000` | S1g | 1000 | 1.974e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N2000` | S1g | 2000 | 1.0113 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N2000` | S1g | 2000 | 2.063e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N4000` | S1g | 4000 | 1.015 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N4000` | S1g | 4000 | 1.993e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N500` | S0 | 500 | 0.99597 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N500` | S0 | 500 | 0.18815 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N1000` | S0 | 1000 | 0.99719 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N1000` | S0 | 1000 | 0.20647 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N2000` | S0 | 2000 | 0.99627 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N2000` | S0 | 2000 | 0.21804 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N4000` | S0 | 4000 | 0.99661 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N4000` | S0 | 4000 | 0.22351 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N500` | S1 | 500 | 0.99682 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N500` | S1 | 500 | 0.17837 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N1000` | S1 | 1000 | 0.99557 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N1000` | S1 | 1000 | 0.19507 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N2000` | S1 | 2000 | 0.99841 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N2000` | S1 | 2000 | 0.20764 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N4000` | S1 | 4000 | 0.99534 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N4000` | S1 | 4000 | 0.2582 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N500` | S0 | 500 | 1.027 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N500` | S0 | 500 | -0.059863 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N1000` | S0 | 1000 | 1.0237 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N1000` | S0 | 1000 | -0.060091 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N2000` | S0 | 2000 | 1.0163 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N2000` | S0 | 2000 | -0.060167 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N4000` | S0 | 4000 | 1.0175 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N4000` | S0 | 4000 | -0.060242 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N500` | S1 | 500 | 1.0204 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N500` | S1 | 500 | -0.060195 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N1000` | S1 | 1000 | 1.0175 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N1000` | S1 | 1000 | -0.060532 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N2000` | S1 | 2000 | 1.0147 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N2000` | S1 | 2000 | -0.060674 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N4000` | S1 | 4000 | 1.0185 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N4000` | S1 | 4000 | -0.060754 | 0 | registrado (controle r1) | registrado | none |
| `rh_fluxo_sobre_Ta_primario_N2000` | S0 | 2000 | 0.0099946 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N2000` | S0 | 2000 | 0.10583 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N2000` | S0 | 2000 | 0.92899 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N2000` | S0 | 2000 | 1.0026 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N2000` | S0 | 2000 | 0.011415 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N2000` | S0 | 2000 | 1.0141 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N4000` | S0 | 4000 | 0.0094983 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N4000` | S0 | 4000 | -0.028459 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N4000` | S0 | 4000 | 0.94802 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N4000` | S0 | 4000 | 1.0019 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N4000` | S0 | 4000 | 0.011868 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N4000` | S0 | 4000 | 1.0137 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N2000` | S1 | 2000 | 0.011724 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N2000` | S1 | 2000 | 0.7288 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N2000` | S1 | 2000 | 0.93175 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N2000` | S1 | 2000 | 1.0026 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N2000` | S1 | 2000 | 0.0039516 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N2000` | S1 | 2000 | 1.0065 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N4000` | S1 | 4000 | 0.011673 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N4000` | S1 | 4000 | 0.72191 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N4000` | S1 | 4000 | 0.95443 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N4000` | S1 | 4000 | 1.0016 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N4000` | S1 | 4000 | 0.0042912 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N4000` | S1 | 4000 | 1.0059 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N2000` | S1g | 2000 | 0.012005 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N2000` | S1g | 2000 | 0.67376 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N2000` | S1g | 2000 | 0.92131 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N2000` | S1g | 2000 | 1.0028 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N2000` | S1g | 2000 | 0.0046904 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N2000` | S1g | 2000 | 1.0075 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N4000` | S1g | 4000 | 0.012557 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N4000` | S1g | 4000 | 0.65452 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N4000` | S1g | 4000 | 0.95042 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N4000` | S1g | 4000 | 1.0018 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N4000` | S1g | 4000 | 0.0052436 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N4000` | S1g | 4000 | 1.007 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_hist_law_ratio_dk4_N2000` | S0 | 2000 | 1.0023 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N2000` | S0 | 2000 | 0.90873 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N2000` | S0 | 2000 | 1.0023 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N2000` | S0 | 2000 | 0.94476 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N2000` | S0 | 2000 | -0.0289 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N2000` | S0 | 2000 | 0.011764 | 0.011646 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N4000` | S0 | 4000 | 1.0011 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N4000` | S0 | 4000 | 0.95002 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S0 | 4000 | 1.0015 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N4000` | S0 | 4000 | 0.95996 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N4000` | S0 | 4000 | -0.027663 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N4000` | S0 | 4000 | 0.012642 | 0.012736 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N2000` | S1 | 2000 | 1.0021 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N2000` | S1 | 2000 | 0.93471 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N2000` | S1 | 2000 | 1.0023 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N2000` | S1 | 2000 | 0.94396 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N2000` | S1 | 2000 | -0.016626 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N2000` | S1 | 2000 | 0.004389 | 0.0043002 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N4000` | S1 | 4000 | 1.0012 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N4000` | S1 | 4000 | 0.96065 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S1 | 4000 | 1.0016 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N4000` | S1 | 4000 | 0.95693 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N4000` | S1 | 4000 | -0.01679 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N4000` | S1 | 4000 | 0.0047689 | 0.0045737 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N2000` | S1g | 2000 | 1.0023 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N2000` | S1g | 2000 | 0.92922 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N2000` | S1g | 2000 | 1.0023 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N2000` | S1g | 2000 | 0.94372 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N2000` | S1g | 2000 | -0.019429 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N2000` | S1g | 2000 | 0.0052719 | 0.0052202 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N4000` | S1g | 4000 | 1.0011 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N4000` | S1g | 4000 | 0.96022 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S1g | 4000 | 1.0016 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N4000` | S1g | 4000 | 0.95557 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N4000` | S1g | 4000 | -0.018056 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N4000` | S1g | 4000 | 0.0058761 | 0.0057241 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N1000` | S0 | 1000 | 0.99961 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N2000` | S0 | 2000 | 0.99975 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N4000` | S0 | 4000 | 0.99981 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N1000` | S1 | 1000 | 1.0004 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N2000` | S1 | 2000 | 0.99989 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N4000` | S1 | 4000 | 0.99986 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N1000` | S0 | 1000 | 1.0075 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N2000` | S0 | 2000 | 1.004 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N4000` | S0 | 4000 | 1.0028 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N1000` | S1 | 1000 | 1.0076 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N2000` | S1 | 2000 | 1.0039 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N4000` | S1 | 4000 | 1.0025 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N500` | S0 | 500 | -0.015113 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N1000` | S0 | 1000 | -0.010678 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N2000` | S0 | 2000 | -0.01372 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N4000` | S0 | 4000 | -0.012069 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N500` | S1 | 500 | -0.0040583 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N1000` | S1 | 1000 | -0.0053161 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N2000` | S1 | 2000 | -0.0067035 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N4000` | S1 | 4000 | -0.0078046 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `law_ratio_dk4_g1_N1000` | S0 | 1000 | 0.99705 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N2000` | S0 | 2000 | 0.99645 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N4000` | S0 | 4000 | 0.99631 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N1000` | S1 | 1000 | 0.99382 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N2000` | S1 | 2000 | 0.99401 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N4000` | S1 | 4000 | 0.99423 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N1000` | S0 | 1000 | 1.0124 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N2000` | S0 | 2000 | 1.0099 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N4000` | S0 | 4000 | 1.0088 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N1000` | S1 | 1000 | 1.0099 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N2000` | S1 | 2000 | 1.0073 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N4000` | S1 | 4000 | 1.0057 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `erro_diluicao_controle_f_S2_N500` | S2 | 500 | 9.992e-16 | 0 | \|omega_bif/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante, c_w fisico (S2) | sim | none |
| `erro_diluicao_fisico_controle_f_S2_N500` | S2 | 500 | -4.135e-05 | 0 | \|omega_bif/omega_0 - 0.9737\| <= 0.005 (diluicao fisica do PHREEQC), phi constante, c_w fisico | sim | none |
| `fator_med_N500` | - | 500 | 1.7203 | 1.7265 | registrado (previsao da RH de cada rodada; o criterio da matriz e 1000 e 2000) | registrado | none |
| `fator_med_controle_f_N500` | - | 500 | 1.7091 | 1.7153 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N500` | - | 500 | 1.7203 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fator_med_N1000` | - | 1000 | 1.7198 | 1.714 | \|fator_med/fator_RH - 1\| <= 3 % | sim | none |
| `fator_med_controle_f_N1000` | - | 1000 | 1.7086 | 1.7143 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N1000` | - | 1000 | 1.7198 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fator_med_N2000` | - | 2000 | 1.7211 | 1.7166 | \|fator_med/fator_RH - 1\| <= 3 % | sim | none |
| `fator_med_controle_f_N2000` | - | 2000 | 1.7084 | 1.7183 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N2000` | - | 2000 | 1.7211 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fator_med_N4000` | - | 4000 | 1.7194 | 1.7147 | registrado (previsao da RH de cada rodada; o criterio da matriz e 1000 e 2000) | registrado | none |
| `fator_med_controle_f_N4000` | - | 4000 | 1.7081 | 1.7169 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N4000` | - | 4000 | 1.7194 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fracao_teto_N2000` | S0 | 2000 | 1.1575 | 1 | registrado | registrado | none |
| `fracao_teto_N2000` | S1 | 2000 | 1.158 | 1 | registrado | registrado | none |
| `fracao_teto_N2000` | S1g | 2000 | 1.1578 | 1 | registrado | registrado | none |
| `plateau_convergido_1000_2000` | S0 | 2000 | 6.617e-05 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | sim | none |
| `ordem_plato` | S0 | - | - | - | registrado | registrado | none |
| `plateau_4000_sobre_2000` | S0 | 4000 | -8.006e-04 | 0 | registrado (r2): \|P(4000)/P(2000) - 1\|, a comparar com 0.1 % | registrado | none |
| `ordem_plato_1000_2000_4000` | S0 | - | - | - | registrado (r2) | registrado | none |
| `plateau_convergido_1000_2000` | S1 | 2000 | -7.130e-04 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | sim | none |
| `ordem_plato` | S1 | - | 1.3352 | - | registrado | registrado | none |
| `plateau_4000_sobre_2000` | S1 | 4000 | 2.038e-04 | 0 | registrado (r2): \|P(4000)/P(2000) - 1\|, a comparar com 0.1 % | registrado | none |
| `ordem_plato_1000_2000_4000` | S1 | - | - | - | registrado (r2) | registrado | none |
| `plateau_convergido_1000_2000` | S1g | 2000 | -6.215e-04 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | sim | none |
| `ordem_plato` | S1g | - | 1.2709 | - | registrado | registrado | none |
| `plateau_4000_sobre_2000` | S1g | 4000 | 2.833e-04 | 0 | registrado (r2): \|P(4000)/P(2000) - 1\|, a comparar com 0.1 % | registrado | none |
| `ordem_plato_1000_2000_4000` | S1g | - | - | - | registrado (r2) | registrado | none |
| `Sa0_ate_phi0_omega0` | S0 | - | 0.91934 | 1 | Sa(0) <= phi0 omega_0 (estrito) | sim | none |
| `Sa0_sobre_plato_cresce_com_refino` | S0 | - | 0.020839 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | **não** | D |
| `Sa0_sobre_plato_4000_sobre_2000` | S0 | 4000 | 0.017476 | 0 | registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau | registrado | D |
| `Sa0_ate_phi0_omega0` | S1 | - | 0.98075 | 1 | Sa(0) <= phi0 omega_0 (estrito) | sim | none |
| `Sa0_sobre_plato_cresce_com_refino` | S1 | - | 0.024233 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | **não** | D |
| `Sa0_sobre_plato_4000_sobre_2000` | S1 | 4000 | 0.017056 | 0 | registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau | registrado | D |
| `Sa0_ate_phi0_omega0` | S1g | - | 0.80165 | 1 | Sa(0) <= phi0 omega_0 (estrito) | sim | none |
| `Sa0_sobre_plato_cresce_com_refino` | S1g | - | 0.0236 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | **não** | D |
| `Sa0_sobre_plato_4000_sobre_2000` | S1g | 4000 | 0.017305 | 0 | registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau | registrado | D |
| `balanco_celula0_N400` | S0 | 400 | 5.921e-12 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N800` | S0 | 800 | 7.855e-14 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N1600` | S0 | 1600 | 1.776e-13 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N800` | S1 | 800 | 8.487e-14 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N800` | S1g | 800 | 7.764e-14 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `Sa0_limite_dt0_dispersao_em_dx` | S0 | - | 0.0066603 | 0 | registrado | registrado | none |
| `Sa0_limite_dt0_inventario_dispersao_em_dx` | S0 | - | 0.0029989 | 0 | registrado (r1) | registrado | none |
| `autonomia_celula0_N800` | S0 | 800 | 1.816e-13 | 0 | \|Sa(0) de 2 celulas - Sa(0) da serie d\| <= 1e-9 | sim | none [ferramenta] |
| `autonomia_celula0_N1600` | S0 | 1600 | 1.058e-13 | 0 | \|Sa(0) de 2 celulas - Sa(0) da serie d\| <= 1e-9 | sim | none [ferramenta] |
| `Sa0_limite_dt0_dispersao_em_dx` | S1 | - | 0.0068615 | 0 | registrado | registrado | none |
| `Sa0_limite_dt0_inventario_dispersao_em_dx` | S1 | - | 0.0037028 | 0 | registrado (r1) | registrado | none |
| `autonomia_celula0_N800` | S1 | 800 | 4.274e-15 | 0 | \|Sa(0) de 2 celulas - Sa(0) da serie d\| <= 1e-9 | sim | none [ferramenta] |
| `lag_sobre_l_cry` | S0 | - | [0.49784, 0.63403] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | **não** | none |
| `lag_sobre_prevista` | S0 | - | [0.934, 1.1874] | 1 | registrado (escala corrigida) | registrado | none |
| `sens_tau` | S0 | - | 0.0011292 | 0 | registrado; \|.\| > 2 % = controle cinetico | registrado | none |
| `extrapolacao_tau_0` | S0 | - | 0.021213 | 0.021186 | registrado | registrado | none |
| `lag_sobre_l_cry` | S1 | - | [0.4091, 0.46481] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | **não** | none |
| `lag_sobre_prevista` | S1 | - | [0.92619, 1.0801] | 1 | registrado (escala corrigida) | registrado | none |
| `sens_tau` | S1 | - | 6.829e-04 | 0 | registrado; \|.\| > 2 % = controle cinetico | registrado | none |
| `extrapolacao_tau_0` | S1 | - | 0.012321 | 0.012306 | registrado | registrado | none |
| `salt_err_max` | - | - | 1.153e-11 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model) | **não** | S [solver] |
| `salt_err_max_L100` | - | - | 1.222e-12 | 0 | \|salt_err\| <= 1e-12 (series a, b, d, f: L = 100, N >= 400; exclui a_S0_N125 e os controles diagnosticos g1, g2) | **não** | S [solver] |
| `salt_err_max_truncado_normalizado_L100` | - | - | 6.920e-13 | 0 | \|salt_err\| x 6/100 <= 1e-12 (series c e trunc, dominio L = 6, erro absoluto sobre o inventario de L = 100) | sim | none |
| `salt_err_max_controles_g` | - | - | 1.563e-11 | 0 | registrado (controles diagnosticos g1, g2; fora do criterio global) | registrado | none [solver] |
| `n_cuts_total` | - | - | 0 | 0 | 0 cortes de dt em todas as rodadas da matriz e do controle f | sim | none [ferramenta] |
| `n_cuts_controles_g` | - | - | 24 | 0 | registrado (controles diagnosticos g1, g2) | registrado | none [ferramenta] |
