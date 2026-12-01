# V12: auditoria adversarial, rodada 2

Data: 2026-10-08. Objeto: `V12_ponta_a_ponta/` na revisão r2 (LEIAME.md, roda_saltfines.py, roda_tudo.sh, compara.py, resultados/). Especificação: `00_mapas/MATRIZ_VALIDACAO.md` (seção V12, convenções 2.3 a 2.7) e `00_mapas/matriz_validacao.json` (entrada V12). Auditoria anterior: `resultados/auditoria_r1.md`.

Método: as métricas foram recalculadas a partir dos `.npz`/`.json` de `resultados/saltfines/` com scripts próprios, que não importam `compara.py` nem os scripts da r1 (`resultados/auditoria_r2_scripts/b1.py` a `b6.py`). As definições foram reimplementadas a partir do LEIAME §4 e do código do pacote (`saltfines/state.py`, `observables.py`, `equations.py`, `kinetics.py`). Foram feitas duas verificações novas com o Firedrake (no máximo 2 processos, `OMP_NUM_THREADS=1`):

- `r_denso.py`: repetição de `L_S0_N400` e `L_S1_N400_pvi0.5` com amostras a cada 0,002 PVI até PVI 0,24, para medir o erro da interpolação linear do skin a x_dry igual (40 s cada, 0 cortes);
- `r_tol.py`: **diagnóstico do auditor, fora do teste**. Repete o início de `A_so_cs_N2000` até PVI 0,06 com a tolerância padrão do Newton e com a tolerância apertada (`snes_atol` 1e-14, `snes_rtol` 1e-13). A tolerância foi trocada só na memória do processo, no dicionário `saltfines.model.SOLVER_PARAMETERS` antes de construir o Model. Nenhum arquivo do pacote foi editado. Essa troca fica fora do mecanismo P1/P2 e serve só para conferir a causa de uma falha.

**Veredito: confirmado.** As métricas-chave foram recalculadas e conferem, em geral até o último algarismo. As correções pedidas na r1 (M1, M2 e os itens menores) foram feitas, e as conclusões decorrem da evidência. Ficam questões menores de redação e de atribuição (seção 5), e nenhuma muda um critério ou uma conclusão principal.

## 1. Conformidade com a especificação e com a r2

| Item | Situação | Evidência |
|---|---|---|
| Pré-condição S0 800 contra `v3_historico.csv` (≤ 1e-10) | 0,0 em skin_k, skin_ap, k_glob, J e water_err (18 amostras) | `b1.py` |
| Série de malha S0 (N500/1000/2000) contra `v3_confere_conv_study_N*.json` | 0,0 (15 amostras cada) | `b1.py` |
| Rodadas compartilhadas com V10 (12 pares) | 0,0 em Sa, S_l, Y, A e φ | `b1.py` |
| 43 rodadas (40 + 3 da r2) | `L_S2g_N400`, `L_S2cwlo_N400` e `L_S2cwhi_N400` diferem de `L_S2_N400` só em c_g = 0,048649 e c_w = 0,94·c_w,ef = 0,00129218 e 1,06·c_w,aq = 0,00165232 (c_w,ef de `V07_celula0D/resultados/phreeqc_derivados.json`) | `b1.py` |
| Tetos de dt das longas (inclusive as 3 novas) | dt máx. 0,02 antes de PVI 0,5 e 0,1 depois (0,05 na repetição); t final 300 (15 em `L_S1_N400_pvi0.5`) | `b1.py` |
| Cortes | 10 em 6 rodadas (A_so_ce_N2000 1, B_so_ce 1, B_so_ceA 1, L_S2cwlo_N400 1, L_cw02_N400 1, L_cw02_N800 5); `len(p_t) == n_steps` em todas | `b1.py` |
| Patches | nenhum P1/P2; o `m.step` da instância é envolvido só para leitura, e o LEIAME §3 e o desvio 13 o tratam como instrumentação. A neutralidade vem da reprodução 0,0 do histórico v3 | `roda_saltfines.py` |
| Balanços | sem influxo de sal nem de finos (só C tem `inlet`), então `balance_errors()` do Model é a forma correta | `saltfines/equations.py` |
| Incidente dos logs | `roda_tudo_r2.log` mostra "fim" nas 40 rodadas às 00:10, com o script antigo (o redirecionamento era aberto antes do teste). Os `.log` têm 30 a 44 bytes, e `.npz`/`.json` mantêm a data de 2026-10-07. O script atual testa antes de redirecionar. Os dados não foram afetados | `ls --full-time`, `roda_tudo.sh` |
| PHREEQC | nenhuma rodada; `pqi/` vazio, como especificado. Os itens 3 do pedido (entradas .pqi) não se aplicam | `ls pqi` |
| Figuras | 9 PNG a 200 dpi, fundo branco (pixel (2,2) = 255,255,255), rótulos em inglês | PIL |

Desvios: os 14 do LEIAME §8 estão justificados e nenhum enfraquece o teste. O desvio 6 (inventário só registrado) segue a opção (iii) da r1. A razão para não criar um critério de inventário depois de ver os resultados é correta, e a conclusão negativa ("não validado como previsão a 3 %") está escrita sem atenuação.

## 2. Unidades e bases (rederivadas)

- Teto fechado: φ0·s_wr·ω0·(1 − c_g) = 0,30 × 0,558 × 0,0651341 × 0,9736975 = 0,0106167 (Sa por volume total; ω0 em volume de cristal por volume de salmoura; 1 − c_g é o inchamento pelo CO2). O D1 do PHREEQC com CO2 em S_w,ef = 0,558 vale 0,0106165 (`V10.../phreeqc_teto.csv`).
- Π_PQ = n_int·V_m/(v_bCO2/s_wr) = 9750,83 × 65,708/(1088,264/0,558) = 328,52. O numerador é o volume de gás por kgw, e o denominador o volume poroso que contém 1 kgw de salmoura residual, então a unidade é PV/PV. Π_sf = u/(φ0·v_dry) = 331,43, na mesma base (volume injetado nas condições do reservatório por volume poroso seco).
- RH do sal: T_a = φ_a(Y_a + A_a) + Sa_a (Y e A por volume poroso, Sa por volume total); F_a = u·ψ_l·(Y_a + A_a), com ψ_l = (1 − f)/S_l (`state.py:135`). A_a ≈ 0 à frente, então usar ψ_l no lugar de ψ_salt para A não pesa.
- RH de C: F_C = f(1 − w_g) + (1 − f)χ (`state.py:150`), v_C = u·ΔF_C/Δ(φC).
- Skin: 1/κ = R/KC, R = 1 + β_a Sa + β_f Sf, KC = (φ/φ0)^3·((1 − φ0)/(1 − φ))², φ = φ0 + D − Sa − Sf, `gas_damage_split` = 0. Com pesos de Hawkins integrados exatamente por célula, o skin_k offline reproduz o do pacote a 2e-6 a 6e-6 nas longas de 400 células e a 3e-7 em 800 (`b5.py`).
- PVI = u·t/(φ0·L) = t/30. Chegada do CO2 em t_n − dt/2 (convenção 2.5).

## 3. Métricas recalculadas

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| reprodução v3, série de malha, V10 | 0; 0; 0 | 0,0; 0,0; 0,0 | sim |
| fator_plato / RH, 800: S1, S1g, so_cs, so_cg1, so_cg2, so_ce | +0,31; +0,33; −0,16; +0,73; +1,01; +1,91 % | idem (1,72098/1,71562 ... 0,96528/0,94718) | sim |
| fator_plato / RH, 2000 | +0,26; +0,32; +0,02; +0,44; +0,46; +1,93 % | idem | sim |
| inventário literal 800 / 2000 | S1 +20,75/+18,83; S1g +17,86/+16,14; so_cs +3,55/+2,17; so_cg1 +16,67/+16,43; so_cg2 +14,47/+13,80; so_ce −5,65/−4,40 % | idem | sim |
| inventário com x_dry medido | máx. +2,75 % (so_ce 800), +2,67 % (so_ce 2000) | idem | sim |
| inventário preditivo (v_C), 800 | +0,18; +0,03; +0,06; +0,08; +5,30; +6,10 % | idem | sim |
| inventário preditivo (v_C), 2000 | −0,36; −0,29; −0,16; −0,32; −0,21; +5,75 % | idem | sim |
| patamar S2 / Sa_prev (RH) | 0,010677 / 0,010596 (1,0076) | 0,0106768 / 0,0105964 (1,00758); janela t 107,1 a 203,1, 32 amostras | sim |
| termo de fluxo, S_l,a, 1 − f | 2,85 %; 0,591; 5,3e-5 | 2,853 %; 0,59096; 5,33e-5 | sim |
| patamar/teto − 1; contra D1 | +0,566 %; +0,57 % | +0,566 %; +0,568 % | sim |
| v_dry janela; [v_b, v_a]; Π_sf/Π_PQ | 0,010058; [0,009551; 0,010216]; +0,88 % | 0,0100576; [0,0095512; 0,0102158]; +0,88 % | sim |
| razão de velocidades (dk4 nas duas) | 0,022379 / 0,021979 (+1,8 %); literal −0,5 % | 0,022379 / 0,021979 (+1,82 %); literal −0,53 % | sim |
| variantes "primeiro" e malha mista | +1,75 (lit. +2,74); +3,06 (lit. +4,40) % | +1,75 (+2,74); +3,06 (+4,40) % | sim |
| equivalência de tempo (prevista; literal) | 0,1406; 0,131 | 0,1406 (0,56 célula); 0,1312 | sim |
| PVI x_dry = 1 (S0 800, S1 800, S0 400, S1 400, cw02, cw005, S2) | 0,0679; 0,0804; 0,0690; 0,0823; 0,2552; 0,9565; 3,569 | 0,06787; 0,08039; 0,06900; 0,08233; 0,25517; 0,95646; 3,56859 | sim |
| razão PVI S2/S1; S2/S0 | 43,34; 51,7 | 43,343; 51,715 | sim |
| chegada do CO2 (S0, S1, S1g, S2, so_cw, so_ce, S2g longa) | 0,3703; 0,2483; 0,2697; 0,2463; 0,359; 0,3643; 0,2637 | 0,37033; 0,24833; 0,26967; 0,24633; 0,35900; 0,36433; 0,26367 | sim |
| E skin_k 1000 → 2000: so_cs, so_cg1, so_cg2, so_cw, so_ce | −2,2; −4,6; −4,3; −4,995; +0,4 % | −2,17; −4,62; −4,34; −4,9947; +0,41 % | sim |
| Richardson E(2000)/E_ext − 1 (p = 0,45) | +6,5; +15,2; +14,1; +16,8; −1,1 % | +6,5; +15,2; +14,1; +16,8; −1,1 % | sim |
| interação ln skin_k (skin_ap, k_glob) | 0,42442 (0,227; −0,187) | 0,42442 (0,22686; −0,18713) | sim |
| banda PVI 0,35 skin_k / k_glob / skin_ap (meia em ln; vezes) | 0,0045 (381×); 0,0014 (278×); 0,021 (45×) | 0,004454 (381,4×); 0,001422 (278,3×); 0,021141 (45,4×) | sim |
| banda longa skin_k, PVI 0,5/1/2/5/10 | 0,0053; 0,126; 0,094; 0,078; 0,109 | 0,00534; 0,12619; 0,09399; 0,07805; 0,10895 | sim |
| banda longa k_glob | 0,0019; 0,0062; 0,0068; 0,0103; 0,031 | 0,00189; 0,00622; 0,00679; 0,01034; 0,03108 | sim |
| declarado × calibrado PVI 10 (skin_k; k_glob) | 1,783 (16×); −2,409 (77×) | 1,7830 (16,4×); −2,4086 (77,5×) | sim |
| faixa de vezes sobre PVI 0,5 a 10 | 16 a 349 (skin_k); 77 a 314 (k_glob) | 15,9 a 349,4; 77,5 a 314,3 | sim |
| skin_k PVI 10 de S2 e faixa da banda | 65,30 [59,38; 67,63] | 65,300 [59,381; 67,626] | sim |
| parcela de sal S0/S1 (com KC) | 2,182 (2,188) | 2,182 (2,188) (r1, sem mudança nos dados) | sim |
| skin a x_dry igual, só-c_w (dispersão) | 46,2; 18,4; 14,2; 4,0; 3,8; 7,2; 4,7; 7,0; 5,8; 6,6 % | 46,21; 18,41; 14,18; 4,00; 3,77; 7,22; 4,73; 7,03; 5,80; 6,59 % | sim |
| S2/S1 − 1 a x_dry igual (0,5 a 2,5) | +77,3; +30,2; +19,2; +16,1; +11,8; +9,2 % | +77,27; +30,19; +19,16; +16,06; +11,80; +9,23 % | sim |
| decomposição em x_dry = 2 (sal; restante) | 34,8; 30,3; 29,5 / 29,3; 33,4; 36,5; S1 17,8 → S2 15,6; 30,3 → 38,3 | 34,75; 30,28; 29,50 / 29,34; 33,37; 36,54; 17,84 → 15,58; 30,31 → 38,25 | sim |
| cw02 800/400 a x_dry igual | −3,4; −2,4; −2,0; −1,7 % | −3,35; −2,38; −2,05; −1,72 % | sim |
| refino teto S2 (x_dry; skin_k) | −4,38e-4; −1,51e-4 | −4,379e-4; −1,515e-4 | sim |
| refino cw02 800/400 em PVI 10 | −2,2 %; −1,2 % | −2,247 %; −1,190 % | sim |
| ordem do skin S0, S1, S1g | 0,4495; 0,3707; 0,5595 | 0,4495; 0,3707; 0,5595 (Richardson 98,13; 64,83; 65,78) | sim |
| salt_err máx.; rodadas > 1e-12 | 2,106e-12; 3 | 2,106e-12 (A_so_cs_N2000); A_S0_N500 1,22e-12, L_S0_N400 1,41e-12 | sim |
| fines_err máx. | 1,021e-12 (B_so_ceA) | 1,021e-12 | sim |
| salt_err/fines_err das 3 rodadas novas | ≤ 1e-12 | ≤ 4,6e-13 / ≤ 6,9e-14 | sim |
| n_cuts total | 10 em 6 rodadas | 10 em 6 rodadas | sim |
| CPU total; rodada mais longa | 129 min; 7,2 min | 128,96 min; 7,22 min | sim |
| contagem do veredito | 27 passam, 2 falham, 190 registradas | 27 True, 2 False, 190 None (219 linhas) | sim |

## 4. Verificações novas desta rodada

### 4.1 Causa do piso de salt_err (diagnóstico do auditor)

`r_tol.py` reproduz exatamente o valor do teste: com a tolerância padrão, salt_err = 2,106e-12 em PVI 0,04 e 0,06, igual a `A_so_cs_N2000.json`. Com `snes_atol` 1e-14 e `snes_rtol` 1e-13, salt_err cai para −2,3e-16 e −3,4e-16, com 0 cortes e o mesmo número de passos. O skin_k muda no 9.º algarismo (16,7395285906 contra 16,7395285876). A causa que o LEIAME declara como "compatível, mas não demonstrada" (tolerância do Newton) **fica demonstrada**: a falha do critério de 1e-12 é efeito da tolerância do solver, e não da conservação do esquema. O rótulo M [solver], que segue o precedente de V07 e V10, é conservador. Pela tabela 2.6 a falha não contradiz a forma fechada do modelo, e o autor deve decidir se aceita o piso. A frase do LEIAME §6.7 e do achado 7, segundo a qual demonstrar a causa "exige editar o pacote", não está correta: basta trocar a tolerância em memória, como feito aqui, embora isso fique fora de P1/P2 (questão menor 3).

### 4.2 Erro de interpolação do skin a x_dry igual

As repetições densas reproduzem as originais nas amostras comuns a 6,7e-2 (S0, cerca de 0,1 %) e 1,5e-2 (S1). A diferença é pequena e vem da sequência de passos, que muda com o fechamento das amostras. Erro da interpolação linear com amostras a cada 0,02 PVI, contra a interpolação densa:

| x_dry | S0 (L_S0_N400) | S1 (L_S1_N400_pvi0.5) |
|---|---|---|
| 0,5 | +3,7 % | −8,9 % |
| 1,0 | −1,2 % | −2,4 % |
| 1,25 | −2,3 % | −0,7 % |
| 1,5 a 3 | ≤ 0,3 % | ≤ 0,8 % |

Com o S1 denso, S2/S1 − 1 vale +61 % em x_dry = 0,5 (contra +77,3 % reportado), +27 % em 1,0 (contra +30,2 %) e +12,7 % em 2,0 (contra +11,8 %). A dispersão só-c_w em x_dry = 1 cai de 18,4 % para cerca de 17 %. As conclusões de §6.4 (invariância aproximada com as constantes de S0 para x_dry ≥ 1,5; efeito de c_w de +9 a +30 % no par calibrado, decrescente) **se mantêm**. Só o valor de x_dry = 0,5 tem erro de interpolação comparável ao efeito.

### 4.3 Decomposição do skin (M1 da r1)

A decomposição acrescentada atende ao pedido da r1, e a figura 6 sustenta as duas discordâncias parciais do implementador:

- (a) O par S1/S2 só difere em c_w e mostra efeito de c_w de +9 a +30 % (+12,7 a +27 % com o S1 denso). Portanto a invariância vale com as constantes de S0, e não em geral. **O implementador tem razão**, e a reformulação proposta na r1 era geral demais.
- (b) A dispersão em x_dry ≤ 1,25 não vem da primeira célula. A figura 6 mostra skin_k em x_dry = 0 de cerca de 5 (S0), 10 (c_w 0,02), 17 (c_w 0,005) e 22 (S2), ou seja, um skin de finos acumulado antes da formação da zona seca. Com 800 células o skin muda só −1,7 a −3,4 %. **O implementador tem razão.** A atribuição à discretização da primeira célula, feita na r1, não se sustenta.

A composição do "restante", porém, é mais estreita que o rótulo "finos, dissolução, porosidade" (questão menor 4).

## 5. Questões menores

1. **Contradição no cabeçalho.** O LEIAME.md e o LEIAME.tpl dizem na linha 3 "revisão r2 (resposta à auditoria r1, sem rodadas novas, só pós-processamento)", mas a r2 acrescentou três rodadas (§3, §8 desvio 14, §11). Corrigir para "sem refazer rodadas existentes; 3 rodadas novas".
2. **so_cg2 em 800 células: a atribuição à malha está errada.** O LEIAME §6.2 diz que o desvio preditivo de +5,30 % "depende da malha (c_RH da amostra −5,5 %, contra −1,3 % em 2000)". Com a regra dk4 no estado à frente, na mesma malha e na mesma amostra, o desvio preditivo de so_cg2 em 800 células é +0,08 % (razão de v_C 1,1396 contra 1,0871 com "primeiro"; `b2.py`). A discrepância vem da regra "primeiro" nessa amostra, e não da malha. Em so_ce o desvio persiste com as duas regras (+5,96 % e +5,68 % com dk4), então a conclusão "inventário não validado como previsão a 3 %" continua valendo. A frase de §6.2, a linha de §7, o item de §10 e o open issue devem dizer que so_cg2 (800) depende da regra do estado à frente e que só so_ce fica fora com as duas regras.
3. **Causa do piso de salt_err.** A causa está demonstrada (seção 4.1). Corrigir "seria preciso ... editar o pacote" (§6.7, §7 e achado 7) e citar este diagnóstico. A classe pode continuar M [solver] por precedente, com a observação de que a falha some com a tolerância apertada.
4. **Rótulo do "restante" da decomposição.** Em x_dry = 2 o restante é quase só o termo de finos β_f·Sf/KC (S0 28,8 de 29,3; c_w 0,005 36,7 de 36,5). O termo puro de Kozeny-Carman, ∫(1/KC − 1)w, vale de −0,5 a +0,6 e cai com ∫D (`b5.py`). A dissolução entra pela liberação de finos (`fines_release = α_diss·r_d`, `kinetics.py:136`), e não pela porosidade. Além disso, cerca de um terço da queda de 15 % da parcela de sal vem do fator 1/KC, isto é, da porosidade aberta pela dissolução: sem 1/KC a queda é de 10 % (23,2; 22,2; 20,9). Recomenda-se escrever "restante (essencialmente finos, cuja liberação acompanha a dissolução)" e registrar que a parcela de sal depende de KC.
5. **"Só S1 é mais grosso" não é exato.** O LEIAME §4, §6.4 e §10 dizem que S1 foi amostrada a cada 0,02 PVI e que por isso sua interpolação é mais grossa. L_S0_N400 e L_cw02_N400 têm a mesma amostragem até PVI 0,5, com saltos de x_dry entre amostras de 0,38 e 0,46, maiores que os 0,29 de S1. O erro medido (seção 4.2) é ≤ 2,4 % para x_dry ≥ 1 e chega a 9 % em x_dry = 0,5. Convém declarar isso e marcar como pouco confiáveis os valores de x_dry = 0,5 da tabela F (46,2 % e +77,3 %).
6. **Banda longa em PVI 1 e 2.** A meia largura de 0,126 e 0,094 em ln é dominada pelo degrau da primeira célula que seca em 400 células: x_dry de S2cwlo é 0,216 e o de S2 é 0,252, com o skin 12 % menor. É um efeito de quantização, e não uma incerteza de fechamento resolvida. Em PVI 5 e 10 (x_dry 1,4 e 3, até 2 células de diferença) a banda é mais representativa. A conclusão de classe C não muda (≥ 16×). Convém uma frase em §6.5.
7. **Achado 3 da §9 sem a ressalva da r1.** A §6.3 já diz que o acordo Π_sf/Π_PQ = +0,88 % não é confirmação independente, mas o achado 3 da §9 ainda cita "o CO2 por volume seco fica a 0,9 % do D3 do PHREEQC" sem a ressalva da compensação. O título "Com o c_w físico o depósito é o teto fechado" também omite que os +0,57 % resultam de dois termos de cerca de 3 e 6 % que se compensam. Repetir a ressalva no achado.
8. **Logs perdidos.** As saídas de texto das 40 rodadas originais não existem mais. Nenhuma métrica depende delas (todas vêm dos `.json`/`.npz`, com datas intactas), e o incidente está registrado. Fica só como observação de rastreabilidade.

## 6. Itens sem problema

- Pré-condições reproduzidas com diferença 0,0.
- O critério principal de sal (fator de patamar contra a RH de V10) passa nas 12 linhas, também com a regra dk4 (máx. +1,61 %). 1,72 ≠ 1,996, e o 1,996 só vale para c_s/ω0.
- Patamar de S2 a 0,76 % da RH (0,49 a 1,7 % para estado à frente de dk 2 a 8), a 0,57 % do teto fechado e do D1; S_l à frente 0,591; v_dry dentro de [v_b, v_a].
- Razão de velocidades a 1,8 % e equivalência de tempo a 0,56 célula.
- Elasticidades: o critério de 5 % passa (so_cw a −4,995 %, no limite, sem ajuste). A extrapolação de Richardson está declarada, e o LEIAME diz que o critério é fraco.
- Bandas, interação e declarado × calibrado conferidos, inclusive as linhas novas da r2 com a zona seca formada.
- Nenhum parâmetro foi ajustado para passar. A mudança de critério do inventário (r2) retirou 12 aprovações e não acrescentou nenhuma.

## 7. Arquivos da auditoria

- `resultados/auditoria_r2_scripts/b1.py`: pré-condições, balanços, cortes, tetos de dt e parâmetros das rodadas novas.
- `b2.py`: fator de patamar e inventário com as três referências, regras "primeiro" e dk4, em 800, 1000 e 2000 células.
- `b3.py`: patamar de S2, teto, faixa de V09, Π, razão de velocidades, equivalência de tempo, PVI para x_dry = 1 e chegada do CO2.
- `b4.py`: elasticidades, Richardson, interação, bandas (PVI 0,35 e longas), ordem de malha e refinos.
- `b5.py`: skin a x_dry igual e decomposições (definição do LEIAME e alternativas).
- `b6.py` + `r_denso.py` (`denso_S0.npz`, `denso_S1.npz`, logs): erro de interpolação.
- `r_tol.py` (`tol_padrao.log`, `tol_apertada.log`): diagnóstico da tolerância do Newton.
