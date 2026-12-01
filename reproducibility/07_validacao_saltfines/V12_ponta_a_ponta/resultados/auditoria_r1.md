# V12: auditoria adversarial, rodada 1

Data: 2026-10-08. Objeto: `V12_ponta_a_ponta/` (LEIAME.md, roda_saltfines.py, compara.py, resultados/). Especificação: `00_mapas/MATRIZ_VALIDACAO.md` (seção V12, convenções 2.3 a 2.7) e `00_mapas/matriz_validacao.json` (entrada V12).

Método: todas as métricas-chave foram recalculadas a partir dos `.npz`/`.json` brutos de `resultados/saltfines/`, com scripts próprios que não importam `compara.py` (`resultados/auditoria_r1_scripts/a1.py` a `a9.py`, rodados com o Python do venv Firedrake, sem nenhuma simulação nova). As definições (x_dry por cruzamento de S_l = 0,30, patamar, RH do sal, RH de C, estado à frente e atrás) foram reimplementadas a partir do texto do LEIAME §4 e da matriz, e não copiadas do código.

**Veredito: issues.** Todas as métricas numéricas conferem com o reportado, mas duas conclusões não decorrem da evidência ou dependem de uma redefinição de referência que não está declarada por inteiro (itens M1 e M2).

## 1. Conformidade com a especificação

| Item da matriz | Situação | Evidência |
|---|---|---|
| Pré-condição S0 800 contra `v3_historico.csv` (≤ 1e-10) | conferido: 0,0 em skin_k, skin_ap, k_glob, J, water_err, 18 amostras | `a1.py` |
| (a) S1, S1g em 800 (v3, PVI 0,35) e 500/1000/2000 (PVI 0,30, dt_max = 20/N) | conferido; idênticas a V10 (`b_*_N800`, `a_*_N*`): diferença 0,0 em Sa, S_l, Y, A, φ | `a1.py` |
| Série de malha S0 do pacote | A_S0_N500/1000/2000 reproduzem `00_mapas/existentes/v3_confere_conv_study_N*.json` com 0,0 (15 amostras cada) | `a1.py` |
| (b) um de cada vez, 800 células | rodadas so_cs, so_cg1, so_cg2, so_cw, so_ce presentes; sobrescritas conferidas em `params` dos `.json` | `roda_saltfines.py:85-103` |
| S3 só se V06 e o autor fixarem a leitura | rodado como experimental e excluído dos critérios; aceitável, desde que continue rotulado | LEIAME §8.11 |
| (c) longas, 400 células, PVI 10, dt_max = 0,1, teto 0,02 até PVI 0,5 e 0,1 depois; S2 com 0,05; cw02 em 800 | conferido passo a passo: dt máximo 0,02 antes de t = 15 e 0,1 (0,05 na repetição) depois; t final 300 | `a7.py` |
| Patches | nenhum P1/P2; o `m.step` da instância é envolvido só para registro. Não é patch de harness, mas está declarado no cabeçalho e no LEIAME, e a reprodução exata (0,0) do histórico v3 mostra que não altera a marcha | `roda_saltfines.py:45-51, 188-200` |
| Balanços | sem influxo de sal ou finos (só C tem `inlet`, `saltfines/equations.py:68,86`), então `Model.balance_errors()` é a forma correta; `balances_with_inflow` não é exigido | — |
| n_cuts | 9 cortes em 5 rodadas (A_so_ce_N2000 1, B_so_ce 1, B_so_ceA 1, L_cw02_N400 1, L_cw02_N800 5); `n_steps` = número de passos registrados em todas as 40 rodadas | `a1.py` |
| PHREEQC | nenhuma rodada nova, `pqi/` vazio, como especificado | `ls pqi` |

Constantes externas conferidas na fonte: c_w,ef = 0,00137465968673492 (`V07_celula0D/resultados/phreeqc_derivados.json`), v_bCO2 = 1088,2637, V_m = 65,7079, c_w,aq = 0,0015587918 (`V01_ancoras/resultados/ancoras.json`), n_int = 9750,83 mol (`V09.../pq_resumo_base.json`), teto D1 com CO2 em S_w,ef = 0,558: 0,0106165 (`V10.../phreeqc_teto.csv`). Π_PQ = 9750,83 × 65,708/(1088,26/0,558) = 328,52 PV/PV, mesma definição de V09 (LEIAME de V09, linha 51).

## 2. Unidades e bases

Todas as rodadas são saltfines, então as comparações de sal ficam na mesma base (volume de cristal por volume total). Conferido à mão:

- teto fechado φ0·s_wr·ω0·(1 − c_g) = 0,30 × 0,558 × 0,0651341 × 0,973698 = 0,0106167 (S2);
- PVI = u·t/(φ0·L) = t/30; chegada do CO2 atribuída a t_n − dt/2 (convenção 2.5); fluxo > 1e-6 e > 0,5 diferem de no máximo 0,007 PVI, de modo que o limiar mede o choque de gás, e não difusão numérica;
- RH de C: F_C = f(1 − w_g) + (1 − f)χ; com f → 1 atrás e à frente, F_b − F_a = c_w f + (1 − f)(1 − c_g), como no desvio 4 do LEIAME (derivado independentemente);
- faixa de V09: D_a = s_wr(1 − ω_r − c_g) + c_w(1 − s_wr), D_b = s_wr(1 − c_g) + c_w(1 − s_wr), ω_r = ω0(1 − c_g): v_a = 0,0102158, v_b = 0,0095512 (`a3.py`);
- skin offline: κ = KC(φ)/R, R = 1 + β_a Sa + β_f Sf, `gas_damage_split` = 0 (`saltfines/observables.py:64-67`; `params` dos `.json`), então a fórmula de `compara.skins_offline` está correta; reproduz o skin_k do pacote a 1,1e-7 relativo.

## 3. Métricas recalculadas

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| reprodução v3 S0 800 | 0 | 0,0 (5 grandezas, 18 amostras) | sim |
| reprodução série de malha N500/1000/2000 | 0 | 0, 0, 0 | sim |
| rodadas compartilhadas com V10 | 0 | 0,0 (12 pares) | sim |
| fator_plato S1 800 (RH) | 1,7210 (1,7156) | 1,72098 (1,71562), +0,31 % | sim |
| fator_int S1 800 (prev.) | 2,0716 (2,0555) | 2,07165 (2,05554), +0,78 % | sim |
| fator_plato / int S1g 800 | 1,7621/2,0699 | 1,76206 (+0,33 %) / 2,06991 (+0,64 %) | sim |
| fator_plato / int so_cs 800 | 2,0010/2,0753 | 2,00095 (−0,16 %) / 2,07533 (+0,39 %) | sim |
| fator_plato / int so_cg1 800 | 0,86036/0,99651 | 0,86036 (+0,73 %) / 0,99651 (+0,57 %) | sim |
| fator_plato / int so_cg2 800 | 0,88083/0,99817 | 0,88083 (+1,01 %) / 0,99817 (+1,15 %) | sim |
| fator_plato / int so_ce 800 | 0,96528/0,8937 | 0,96528 (+1,91 %) / 0,89370 (+2,75 %) | sim |
| fator_plato / int S1 2000 | 1,7211/2,0399 | 1,72113 (+0,26 %) / 2,03992 (+0,22 %) | sim |
| fator_plato / int S1g 2000 | 1,7618/2,0397 | 1,76177 (+0,32 %) / 2,03971 (+0,31 %) | sim |
| fator_plato / int so_cs 2000 | 1,9988/2,0418 | 1,99883 (+0,02 %) / 2,04184 (+0,06 %) | sim |
| fator_plato / int so_cg1 2000 | 0,86119/0,99825 | 0,86119 (+0,44 %) / 0,99825 (+0,36 %) | sim |
| fator_plato / int so_cg2 2000 | 0,8814/0,99844 | 0,88140 (+0,46 %) / 0,99844 (+0,28 %) | sim |
| fator_plato / int so_ce 2000 | 0,96697/0,90687 | 0,96697 (+1,93 %) / 0,90687 (+2,67 %) | sim |
| patamar S2 (PVI 10) / Sa_prev | 0,010677 / 0,010596 | 0,0106768 / 0,0105964, law_ratio 1,00758 | sim |
| F_a/(v T_a), S_l,a, 1 − f | 2,85 %, 0,591, 5,3e-5 | 2,853 %, 0,59096, 5,33e-5 (32 amostras, t 107,1 a 203,1) | sim |
| patamar/teto − 1 | 0,0056636 | 0,0056636 (contra D1 PHREEQC: +0,568 %) | sim |
| v_dry janela, Π_sf/Π_PQ | 0,010058; +0,88 % | 0,0100576; 331,42/328,52 = +0,88 % | sim |
| razão v_dry S2/S1 (prev.) | 0,022379 (0,021979) | 0,0223789 (0,0219792), +1,82 % | sim |
| forma literal | 0,022498 (−0,5 %) | 0,0224981 (−0,53 %) | sim |
| equivalência de tempo | 0,1406 | 0,138 a 0,141 conforme a regra do estado à frente de S1 (< 0,25) | sim |
| PVI para x_dry = 1 (S0 800, S1 800, S2 400) | 0,06787; 0,08039; 3,569 | 0,067866; 0,080389; 3,5686 | sim |
| razão PVI x_dry = 1 S2/S1 | 43,343 | 43,34 | sim |
| chegada de CO2 (S0, S1, S1g, S2, so_cw) | 0,3703; 0,2483; 0,2697; 0,2463; 0,359 | 0,37033; 0,24833; 0,26967; 0,24633; 0,3590 | sim |
| E skin_k 1000/2000 so_cs | 0,64895 → 0,63485 (−2,2 %) | 0,648953 → 0,634848 (−2,17 %) | sim |
| E skin_k 1000/2000 so_cg1 | −0,025048 → −0,023892 | idem (−4,62 %) | sim |
| E skin_k 1000/2000 so_cg2 | −0,032794 → −0,031371 | idem (−4,34 %) | sim |
| E skin_k 1000/2000 so_cw | 0,42281 → 0,40169 | 0,422808 → 0,401690 (−4,9947 %) | sim |
| E skin_k 1000/2000 so_ce | −0,084418 → −0,084765 | idem (+0,41 %) | sim |
| E skin_ap, E k_glob 1000/2000 (registrados) | — | todos entre −4,05 % e −0,1 % (nenhuma falha oculta) | — |
| interação ln skin_k | 0,42442 | 0,424422 (total −1,69873 = −0,45352 + 0,04359 − 1,71321 + 0,42442) | sim |
| banda skin_k PVI 0,35 | [20,991; 21,099], meia 0,0045 | [20,9910; 21,0994], meia 0,004454 | sim |
| declarado × calibrado skin_k, k_glob, skin_ap | 1,6987; −0,39587; 0,95901 | 1,69873 (381×); −0,39587 (278×); 0,95901 (45×) | sim |
| parcela de sal S0/S1 | 2,182 | 62,527/28,655 = 2,182 (com o efeito de Sa em KC: 2,188) | sim |
| refino teto S2: x_dry, skin_k | −4,38e-4; −1,51e-4 | −4,379e-4; −1,515e-4 | sim |
| refino malha cw02 400/800 | −2,2 %; −1,2 % | −2,247 %; −1,190 % | sim |
| ordem do skin S0, S1, S1g | 0,4495; 0,3707; 0,5595 | 0,44945; 0,37073; 0,55948 | sim |
| salt_err máx. | 2,106e-12 | 2,1059e-12 (A_S0_N500, A_so_cs_N2000, L_S0_N400 acima de 1e-12) | sim |
| fines_err máx. | 1,021e-12 | 1,0212e-12 (B_so_ceA) | sim |
| n_cuts total | 9 | 9 em 5 rodadas | sim |

Sensibilidade (não reportada pelo implementador, conferida aqui): com a regra dk4 no lugar de "primeiro", o fator de patamar continua a 0,8 % da RH em todos os conjuntos de critério (`a2.py`); no patamar de S2, a escolha do estado à frente de i_dry + 2 a i_dry + 8 dá Sa_prev entre 0,01037 e 0,01063, law_ratio entre 1,004 e 1,03 (`a3.py`). Os critérios que passam não dependem de escolhas finas de pós-processamento.

## 4. Questões materiais

### M1. A conclusão "o skin não se reescala com c_w; com a mesma zona seca difere até 23 %" não decorre da evidência

LEIAME §6.4 (último parágrafo da equivalência), achado 4 da §9 e o resumo do implementador dizem que, com a mesma zona seca, o skin_k difere 18 % (x_dry = 1) e 23 % (x_dry = 2) "entre c_w", porque finos e dissolução seguem o volume injetado. O conjunto comparado mistura duas famílias:

- S0, cw02 e cw005 só diferem em c_w (demais constantes de S0);
- S2 é S1 + c_w físico, ou seja, também tem c_s, ω0 e c_g calibrados, com cerca de metade do sal depositado (parcela de sal 2,18× menor, §6.5).

Recalculado (`a8.py`, interpolação nas amostras como em `skin_x_dry_igual.csv`):

| x_dry | S0 | cw02 | cw005 | S2 | dispersão só c_w | com S2 |
|---|---|---|---|---|---|---|
| 1,0 | 38,68 | 43,88 | 45,80 | 39,96 | 18,4 % | 18,4 % |
| 1,5 | 52,85 | 54,97 | 54,51 | 46,92 | 4,0 % | 17,1 % |
| 2,0 | 64,09 | 63,64 | 66,04 | 53,83 | 3,8 % | 22,7 % |
| 3,0 | 82,87 | 79,63 | 83,40 | — | 4,7 % | — |
| 5,0 | 110,92 | 108,56 | 114,86 | — | 5,8 % | — |

Dentro da família que varia só c_w, a dispersão cai para 4 a 7 % a partir de x_dry ≈ 1,5. Ela não é monotônica em c_w (cw02 fica abaixo de S0 e cw005 acima), e a própria figura 6 (painel esquerdo) mostra as três curvas praticamente sobrepostas. Os 18 % em x_dry = 1 ficam na escala do degrau de skin de uma célula que seca (dx = 0,25; degraus de cerca de 5 a 10 unidades visíveis em cw005 e S2) e dependem da posição desse degrau relativo ao alvo. Os 23 % em x_dry = 2 vêm de S2, cuja diferença se explica pelo sal (c_s, ω0), e não por c_w. A explicação mecanística ("finos e dissolução seguem o volume injetado") não tem decomposição que a sustente: o volume injetado varia 14× entre S0 e cw005 em x_dry = 2, e o skin muda 3 %.

Correção exigida: reescrever §6.4, achado 4 da §9 e a linha correspondente do resumo. Separar a família só-c_w de S2. Reportar a dispersão por x_dry (≈ 18 % em x_dry ≤ 1,25, que é efeito de discretização da primeira célula, e 4 a 7 % em x_dry ≥ 1,5). A leitura que os dados sustentam é que o skin_k a x_dry igual é aproximadamente invariante a c_w (dentro de cerca de 5 a 7 %) quando as demais constantes são mantidas; a diferença de S2 é atribuída a c_s/ω0. Retirar a afirmação mecanística ou demonstrá-la com uma decomposição (parcela de sal, de finos e de φ a x_dry igual).

### M2. O critério do fator de inventário usa um x_dry medido na referência, e o desvio 6 não diz que a leitura literal reprova

A matriz define "salt_factor = ∫Sa(S0)/∫Sa(Sk) e razão de patamares, contra a previsão de V10". A previsão de V10 é a RH do sal, que prevê o patamar (V10 tabela §6.3: o "fator medido" de V10 é a razão de patamares, 1,7211 em 2000 células). O implementador comparou o inventário com fator_RH × x_dry(S0)/x_dry(Sk), em que a razão de x_dry é o resultado medido das próprias rodadas. Com isso, a parte "inventário" deixa de ser uma previsão independente: ela verifica a RH do patamar mais a forma do perfil.

Recalculado (`a9.py`):

| Conjunto | inventário contra fator_RH (leitura literal) | contra fator_RH × x_dry medido (V12) | contra fator_RH × v_C(S0)/v_C(Sk) (previsão pela RH de C) |
|---|---|---|---|
| S1 800 / 2000 | +20,8 % / +18,8 % | +0,78 % / +0,22 % | +0,18 % / −0,36 % |
| S1g 800 / 2000 | +17,9 % / +16,1 % | +0,64 % / +0,31 % | +0,03 % / −0,29 % |
| so_cg1 800 / 2000 | +16,7 % / +16,4 % | +0,57 % / +0,36 % | +0,08 % / −0,32 % |
| so_cg2 800 / 2000 | +14,5 % / +13,8 % | +1,15 % / +0,28 % | +5,30 % / −0,21 % |
| so_ce 800 / 2000 | −5,6 % / −4,4 % | +2,75 % / +2,67 % | +6,10 % / +5,75 % |

A leitura literal é mal posta (a RH do sal não prevê a extensão da zona seca), e a correção do implementador tem fundamento físico. Mas ela não é inequívoca, como a regra de desvios exige: altera o resultado de 12 linhas do veredito, e o desvio 6 não registra que, pela leitura literal, S1, S1g, so_cg1 e so_cg2 reprovariam por 14 a 21 %. Com uma previsão de fato independente (x_dry pela razão de v_C), S1, S1g, so_cs e so_cg1 continuam a 0,4 % nas duas malhas, mas so_ce (800 e 2000) e so_cg2 (800) passam de 3 %.

Correção exigida: (i) no desvio 6 e na §4, declarar que a referência do inventário usa x_dry medido (não preditiva) e registrar os desvios da leitura literal; (ii) acrescentar a variante preditiva (razão de v_C) como linha registrada ou de critério, conforme a decisão sobre a especificação, e reportar que so_ce e so_cg2 (800) ficam fora de 3 % nela; (iii) manter como critério principal o fator de patamar, que é o que a RH de V10 prevê e que passa em todas as variantes testadas.

## 5. Questões menores

1. **Convergência das elasticidades.** O critério 1000 × 2000 a 5 % é fraco quando p ≈ 0,45: a distância ao limite é cerca de Δ/(2^p − 1) ≈ 2,7Δ. Para so_cw, a extrapolação com p = 0,45 dá E ≈ 0,40169 − 0,02112/0,366 ≈ 0,344, 17 % abaixo do valor de 2000 células. O LEIAME reconhece a tendência monotônica (§6.5, §9.6). Convém reportar a estimativa de Richardson das elasticidades junto com o "passou".
2. **Banda de fechamento.** Foi medida em PVI 0,35, quando S2 ainda não tem zona seca, e por isso é estreita (0,0045 em ln). O "381 vezes a banda" é correto aritmeticamente, mas pouco informativo sobre a incerteza de fechamento com zona seca formada. O LEIAME declara a limitação (§10). A banda também não inclui c_s/ω0 (V01: 3,4 % e 2,7 %), porque a especificação não pede.
3. **Parcela de sal do skin.** Ela retira só β_a·Sa de R e mantém o efeito do halito na porosidade de Kozeny-Carman. Incluindo esse efeito, as parcelas são 71,99 (S0) e 32,90 (S1), razão 2,188 em vez de 2,182 (`a6.py`). A conclusão não muda; basta declarar a definição.
4. **Explicação do fator de so_cg1 (§6.2).** O texto usa (1 − c_w − c_g)/(1 − c_w), que dá 0,851, enquanto V10 explica o fator por (1 − c_g), razão 0,863. O fator medido é 0,860 (RH 0,854). As duas explicações ficam a 1 % e são distintas: escolher uma e mantê-la coerente com V10.
5. **Regra do estado à frente na razão de velocidades.** `compara.razao_velocidades` usa dk4 também para S1, enquanto o LEIAME §4 diz "regra primeiro nas rodadas curtas". Com "primeiro": desvio +1,75 % (literal +2,74 %); na malha mista B_S1, +3,06 % (literal +4,40 %). Nenhum critério muda, mas o texto deve dizer qual regra foi usada.
6. **Π_sf/Π_PQ = +0,88 %.** É resultado de compensação (S_l,a 5,9 % acima de s_wr; fluxo de salmoura 2,85 %; c_w,aq contra o caminho de a_w). V09 já classificou Π_a/Π_PQ = 0,993 como E. O LEIAME §6.3 não deve apresentar o número como confirmação independente.
7. **salt_err/fines_err (classe M [solver]).** A falha é real pelo critério literal (fator 2 sobre 1e-12). A causa (tolerância do Newton) é afirmada por analogia com V07/V10, mas não é demonstrada em V12. O rótulo segue o precedente.
8. **Contagem.** O resumo do implementador diz "4 de 40 rodadas" para o piso de salt_err/fines_err; o LEIAME diz 3 para salt_err e 1 para fines_err. As duas contagens estão certas (3 + 1 = 4), mas o achado 7 do LEIAME cita só salt_err.
9. **Envoltório de `m.step`.** É instrumentação em tempo de execução fora do mecanismo P1/P2 do harness. Está declarado e é neutro (reprodução 0,0), mas a regra pede "patches só via harness". Recomenda-se registrá-lo explicitamente como instrumentação, e não como patch, no cabeçalho do LEIAME §3.

## 6. Itens sem problema

- Pré-condições (histórico v3, série de malha, rodadas de V10) reproduzidas com diferença 0,0.
- Fatores de patamar a ≤ 1,9 % da RH em todos os conjuntos e malhas de critério; 1,72 ≠ 1,996 confirmado; 1,996 só para so_cs (2,001 e 1,999).
- Patamar de S2 a 0,76 % da RH e a 0,57 % do teto fechado e do D1; S_l à frente 0,591; v_dry dentro de [v_b, v_a] de V09.
- Razão de velocidades a 1,8 % da RH de C e equivalência de x_dry(t) a 0,56 célula; a conclusão de que **x_dry(t)** se reescala no tempo é sustentada.
- Atribuição em PVI 0,35 (c_w −1,71, c_s/ω0 −0,45, c_g +0,04, interação +0,42) e chegada de CO2 controlada por c_g (0,370 → 0,248) conferidas.
- Teto de dt das longas aplicado como especificado; refino de teto a 0,04 % e 0,015 %.
- Figuras com fundo branco e 200 dpi; `pqi/` vazio, como especificado.

## 7. Arquivos da auditoria

- `resultados/auditoria_r1_scripts/a1.py`: pré-condições, V10, balanços, cortes.
- `a2.py`: fatores de sal (patamar, inventário, regras primeiro e dk4).
- `a3.py`: patamar de S2, RH do sal, teto, faixa de V09, Π.
- `a4.py`: razão de velocidades, equivalência de tempo, PVI para x_dry = 1, chegada do CO2.
- `a5.py`: elasticidades, interação, banda.
- `a6.py`: parcela de sal do skin.
- `a7.py`: tetos de dt, refino, ordem de malha, skin a x_dry igual.
- `a8.py`: dispersão do skin a x_dry igual por família (M1).
- `a9.py`: referências alternativas do fator de inventário (M2).
