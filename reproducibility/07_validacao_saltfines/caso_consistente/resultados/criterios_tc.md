# Caso TC: criterios a priori (PROPOSTA.md, secao 5) contra as rodadas

## TC-A (L = 100, 1000 celulas, 10 PVI)

| # | Grandeza | Previsto | Medido | Criterio | Atende |
|---|---|---|---|---|---|
| 1 | omega = Y/S_l na zona bifasica | PHREEQC 0.063421 | 0.063419 (-0.0042 %; forma fechada do modelo a 1.5e-13) | 0,1 % | sim |
| 2 | omega/c_s no passo em que a celula comeca a cristalizar | 1 | 1.00188 (passo anterior 0.99784) | 0,1 % | nao |
| 3 | v_D (S_l = 0,30), PVI 3 a 10, na faixa do V09 | [0.2865; 0.3065] | 0.2959 | na faixa | sim |
| 3b | v_D contra RH do CO2 com os estados medidos (5-15 celulas) | 0.2967 | -0.269 % (janelas fixas 0,5-1,5: -0.269 %; 0,2-0,6: -0.216 %) | 1e-3 | nao |
| 4 | CO2 por agua na frente, agua em S_wr (como no V09) | cadeia do V09 (9750,8 mol/kgw) | +4.46 % (a posteriori, com a agua medida liquida da drenagem: +1.35 %) | 2 % | nao |
| 5 | patamar de sal contra a RH do V10 (estado medido) | perto do teto 0.010617; RH 0.010949 | 0.010972 (+0.21 % da RH; +3.35 % do teto) | 2 % | sim |
| 6 | sal cristalizado depois de S_l = 0, theta_V, com dx e dt refinados | <= 0,05 | malha padrao 0.0331; refinadas ate 0.1777 | 0,05 | nao |
| 7 | defeito de agua | <= 1e-3 | 3.783e-05 (volume de CO2 em excesso 3.783e-05) | 1e-3 | sim |
| 8 | balanco de sal | <= 1e-10 | 1.154e-10 | 1e-10 | nao |
| 9 | refino de v_D e do patamar (dx e dt pela metade) | <= 2 % | 0.23 % e 0.11 % | 2 % | sim |

Atendem como escrito: 5 de 10.

Faixa de velocidade com a agua medida a frente, liquida da drenagem (1 - f = 3.39e-05, S_eff = 0.5751): [0.2781; 0.2974], posicao de v_D 0.076.

## Refino no dominio truncado L' = 12

| rodada | dx | dt_max | dt/dx | v_D (S_l = 0,30) | theta_V | patamar/RH | inicio: omega/c_s (anterior / no passo) | RH 5-15 cel. | RH 0,5-1,5 | RH 0,2-0,6 | min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| TC-A_L12_N120_dt0.02 | 0.1 | 0.02 | 0.2 | 0.29594 | 0.0331 | 1.0021 | 0.99784 / 1.00188 | -0.269 % | -0.269 % | -0.216 % | 16.5 |
| TC-A_L12_N240_dt0.02 | 0.05 | 0.02 | 0.4 | 0.29532 | 0.0784 | 1.0011 | 0.99474 / 1.00287 | -0.107 % | -0.192 % | -0.100 % | 18.0 |
| TC-A_L12_N120_dt0.01 | 0.1 | 0.01 | 0.1 | 0.29591 | 0.0346 | 1.0021 | 0.99888 / 1.00093 | -0.269 % | -0.269 % | -0.216 % | 27.1 |
| TC-A_L12_N240_dt0.01 | 0.05 | 0.01 | 0.2 | 0.29525 | 0.0816 | 1.0011 | 0.99847 / 1.00258 | -0.106 % | -0.190 % | -0.098 % | 28.6 |
| TC-A_L12_N480_dt0.005 | 0.025 | 0.005 | 0.2 | 0.29346 | 0.1777 | 1.0007 | 0.99778 / 1.00195 | -0.046 % | -0.149 % | -0.053 % | 53.7 |

Identidade de truncamento (TC-A contra L' = 12, mesma dx e dt): mesmos passos = True, max |dx_030| = 6.17e-10, max |dS_l| final = 1.32e-09, max |dSa| final = 1.00e-11.

## TC-B

PVI 10: skin_k 78.8555, skin_ap 3.2188, k_glob 0.09274, RD 11.1524, RD_ap 1.4144, FD 0.9103, IP/IP0 0.0897; salt_err 3.05e-13, water_err -3.490e-02; x_030 final 3.2199; 15005 passos, 1 cortes, 22.0 min.

Variacao de poro sobre a agua inicial: D +2.05 %, finos retidos 5.58 %, sal retido 0.13 %, liquida -3.66 % (water_err -3.49 %).

Salinidade a frente (omega/omega_0; contra a bifasica do modelo): x_D+0-0.5: 1.1302 / 1.1608; x_D+1-2: 1.0729 / 1.1020; x_D+5-8: 1.0293 / 1.0572; x_D+10-20: 1.0235 / 1.0511; x_D+40-60: 1.0164 / 1.0439

PVI e skin em x_D = 1, 2, 2,5: x_D = 1.0: PVI 3.322, skin 47.751; x_D = 2.0: PVI 6.397, skin 63.464; x_D = 2.5: PVI 7.878, skin 70.033

## TC-B_V12B_N800

PVI 0.42: skin_k 26.6479, skin_ap 4.2890, k_glob 0.14668, RD 4.4308, RD_ap 1.5522, FD 0.7743, IP/IP0 0.2257; salt_err 2.50e-13, water_err -2.719e-02; x_030 final 0.1151; 633 passos, 0 cortes, 3.3 min.

Variacao de poro sobre a agua inicial: D +0.97 %, finos retidos 3.68 %, sal retido 0.00 %, liquida -2.71 % (water_err -2.72 %).

Salinidade a frente (omega/omega_0; contra a bifasica do modelo): x_D+0-0.5: 0.9758 / 1.0022; x_D+1-2: 0.9963 / 1.0232; x_D+5-8: 1.0187 / 1.0463; x_D+10-20: 1.0146 / 1.0421; x_D+40-60: 1.0066 / 1.0338

PVI e skin em x_D = 1, 2, 2,5: x_D = 1.0: PVI nan, skin nan; x_D = 2.0: PVI nan, skin nan; x_D = 2.5: PVI nan, skin nan

## TC-B_V12L_N400

PVI 10: skin_k 78.3951, skin_ap 3.1900, k_glob 0.09316, RD 11.0931, RD_ap 1.4107, FD 0.9099, IP/IP0 0.0901; salt_err 2.77e-13, water_err -3.503e-02; x_030 final 3.2499; 15003 passos, 0 cortes, 17.7 min.

Variacao de poro sobre a agua inicial: D +2.05 %, finos retidos 5.58 %, sal retido 0.12 %, liquida -3.65 % (water_err -3.50 %).

Salinidade a frente (omega/omega_0; contra a bifasica do modelo): x_D+0-0.5: 1.1203 / 1.1506; x_D+1-2: 1.0698 / 1.0987; x_D+5-8: 1.0292 / 1.0570; x_D+10-20: 1.0234 / 1.0511; x_D+40-60: 1.0164 / 1.0439

PVI e skin em x_D = 1, 2, 2,5: x_D = 1.0: PVI 3.338, skin 47.676; x_D = 2.0: PVI 6.377, skin 63.345; x_D = 2.5: PVI 7.844, skin 70.104

## Referencias do V12

- L_S0_N400: {'pvi_final': 10.0, 'skin_final': 388.368695799357, 'skin_035': 117.76248823264166, 'skin_ap_035': 11.116298944577723, 'pvi_xd1': 0.06810182100786476, 'skin_xd1': 38.67663558063423, 'pvi_xd2': 0.13015514372547143, 'skin_xd2': 64.08881570322708, 'pvi_xd2.5': 0.16033687402217386, 'skin_xd2.5': 73.80090562112046}
- L_S2_N400: {'pvi_final': 10.0, 'skin_final': 65.30047076147488, 'skin_035': 21.059324019611847, 'skin_ap_035': 4.194509365760603, 'pvi_xd1': 3.573018256427938, 'skin_xd1': 39.962438894498426, 'pvi_xd2': 6.88861489120003, 'skin_xd2': 53.827402530268856, 'pvi_xd2.5': 8.510061866894587, 'skin_xd2.5': 59.62198188611699}
- B_S0: {'pvi_final': 0.42, 'skin_final': 126.60637933984212, 'skin_035': 115.18251077880767, 'skin_ap_035': 10.947811036708005}
- B_S2: {'pvi_final': 0.42, 'skin_final': 21.46482502940505, 'skin_035': 21.068756894278263, 'skin_ap_035': 4.195993503552991}
- B_S3: {'pvi_final': 0.42, 'skin_final': 26.647045199032892, 'skin_035': 25.95568945288087, 'skin_ap_035': 4.760224721738751}

