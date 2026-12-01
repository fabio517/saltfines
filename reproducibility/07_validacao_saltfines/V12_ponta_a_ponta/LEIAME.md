# V12 — Consequências ponta a ponta: conjuntos calibrados pelo PHREEQC contra o caso base armazenado, atribuição por constante e escala de tempo de c_w (N5)

Teste da matriz de validação (`00_mapas/MATRIZ_VALIDACAO.md`, seção V12; `00_mapas/matriz_validacao.json`, entrada `V12`). Data da execução: 2026-10-07; revisão r2 (resposta à auditoria r1, só pós-processamento e 3 rodadas de banda): 2026-10-08; **revisão r3 (2026-10-09): aplicação da decisão do autor sobre γ_diss e c_e (`00_mapas/DECISAO_AUTOR_gamma_diss.md`): S3 redefinida, antiga S3 renomeada S3A, 9 rodadas novas**; **revisão r4 (2026-10-09; corresponde à revisão 5 do V07): origem do piso de salt_err e fines_err demonstrada com o Newton apertado (patch P3), com a proposta de rotular M [solver] → D [solver]**; **revisão r5 (2026-10-09; corresponde à revisão 6 do V07): resposta à auditoria r5 (`../V07_celula0D/resultados/auditoria_r5.md`, que cobre V07 e V12), só texto: o rótulo D [solver] e o levantamento da suspensão da regra 2.7 são propostas do executor pendentes de ratificação do autor**; **revisão r6 (2026-10-13; corresponde à revisão 7 do V07): decisões do autor sobre a escada (`00_mapas/DECISAO_AUTOR_escada.md`; matriz, seção 9): as duas linhas de balanço são classe S (solver), o V07 não é reprovado pela regra 2.7 e as conclusões de sal de V12 deixam de estar condicionadas**; ver seção 11. Todos os números citados estão em arquivos de `resultados/`: a tabela de veredito vem de `resultados/veredito.json` (com as notas completas em `resultados/veredito.md`), as tabelas A a D da seção 6 vêm de `resultados/tabelas_leiame.md`, e os demais valores de `resultados/metricas.json`, `analise_amostras.csv`, `historico.csv`, `elasticidades.csv`, `serie_malha.csv`, `skin_x_dry_igual.csv`, `pvi_x_dry_1_e_chegada.csv` e `rodadas.csv`.

> Este arquivo é gerado por `compara.py` a partir de `LEIAME.tpl` (as tabelas entre as marcas são preenchidas a partir dos resultados).

## 1. Objetivo

Verificar se, com as constantes calibradas em V01, as saídas do modelo completo mudam como preveem as leis de fechamento estabelecidas em V07, V09 e V10:

1. o fator de sal S0/Sk (razão de patamares) segue a lei de Rankine-Hugoniot (RH) do sal de V10;
2. a razão de velocidades da frente seca segue a RH de C de V09, e a escala de tempo de c_w permite reescalar x_dry(t);
3. com o c_w físico (S2) a frente avança por salmoura drenada, perto de s_wr, e o patamar de sal se aproxima do teto de célula fechada, que coincide com o D1 do PHREEQC com CO2;
4. qual constante domina a mudança do skin e qual a banda de incerteza de fechamento sobre skin e k_glob;
5. (r3) como o c_e físico, com γ_diss = 0,042 lido como a fração carbonática da rocha (decisão do autor), muda skin, k_glob e a banda de fechamento em relação a S2.

O skin, o k_glob e o skin aparente não têm contrapartida no PHREEQC (β_a e β_f são provisórios). São reportados como elasticidades e como banda; o único critério sobre eles é a convergência de malha das elasticidades.

## 2. Lado PHREEQC

Nenhuma rodada nova (pasta `pqi/` vazia, por especificação). O PHREEQC entra pelas constantes e leis fechadas dos testes anteriores (`compara.ext_constantes`):

| Grandeza | Valor | Origem |
|---|---|---|
| conjuntos S0, S1, S1g, S2, S3, S3A | ver seção 3 | `V01_ancoras/resultados/conjuntos.json` |
| v_bCO2 (salmoura m0 saturada em CO2) | 1088,264 cm³/kgw | `V01_ancoras/resultados/ancoras.json` (pitzer_150atm) |
| V_m do gás úmido sobre m0 | 65,708 cm³/mol | idem (`Vm_mix_m0`) |
| c_w,aq (S2) e c_w,ef (B3 a 50 °C) | 0,0015588 e 0,0013747 | V01 e `V07_celula0D/resultados/phreeqc_derivados.json` |
| fator de a_w | 1,1276 | `V07_celula0D/resultados/veredito.json` |
| n_int (D3 a 50 °C, CO2 por kgw até secar uma célula) | 9750,8 mol | `V09_frente_seca_residual/resultados/pq_resumo_base.json` |
| Π_PQ = n_int·V_m/(v_bCO2/s_wr) | 328,5 PV/PV | calculado de V09 e V01 |
| teto D1 com CO2, S_w,ef = s_wr | 0,010616 | `V10_deposito_sal/resultados/phreeqc_teto.csv` |
| leitura de c_e e γ_diss | **decisão do autor (09/10/2026)**: γ_diss = fração carbonática da rocha (0,042 mantido); c_e = volume de mineral dissolvido por volume de salmoura, por ΔCa = 0,0011720 (banda 0,0011632 a 0,0015548); o poro criado por volume de salmoura é c_eq/γ, fator 1/γ = 23,8 (hipótese de modelo, classe E). A antiga leitura A (γ = 1) é a sensibilidade S3A | `00_mapas/DECISAO_AUTOR_gamma_diss.md`, V01 (`conjuntos.json`) e V06 |

Bandas de V01 usadas: c_g entre 0,0263 (aparente) e 0,0488 (base de gás); c_w entre 0,94·c_w,ef e 1,06·c_w,aq (efetivo e aquífero com a banda de 6 % da equação de estado); c_e (r3) entre 0,0011632 e 0,0015548 (`banda_c_e` de S3 em `conjuntos.json`, largura total relativa 33,4 %).

## 3. Lado saltfines

`roda_saltfines.py` (cabeçalho com todas as sobrescritas), chamado por `lanca_v12.py` (linha de comando própria) e `roda_tudo.sh` (2 processos por vez). Todas as rodadas partem de `resultados_v3/v3_params.json`. Saídas em `resultados/saltfines/<tag>.npz|json|log`. Foram 52 rodadas (40 da execução original, 3 acrescentadas na r2 e 9 na r3, seção 8), 150 min de CPU no total; a mais longa levou 7,2 min (`rodadas.csv`). As rodadas `B_S3` da execução original (antiga S3, γ_diss = 1) foram renomeadas `B_S3A` na r3 (arquivos `.npz`, `.json` e `.log`; só os campos `tag` e `conjunto` do `.json` mudaram, e foi acrescentado o campo `renomeado_de`; os perfis e observáveis são os mesmos), e `B_S3` passou a ser a rodada da S3 redefinida. Os arquivos `<tag>.log` das 40 primeiras rodadas foram sobrescritos na r2 por uma mensagem de "já existe" (o `roda_tudo.sh` abria o log antes de testar se a rodada estava pronta; corrigido). Os `.json` e `.npz` não foram tocados, e as 40 rodadas foram relidas por `compara.py` sem diferença nos valores; só se perderam as saídas de texto de cada passo.

Conjuntos (sobrescritas relativas ao v3):

| Rótulo | Sobrescritas |
|---|---|
| S0 | nenhuma (c_s 0,26; ω0 0,13; c_g 0,16; c_w 0,08; c_e 0,015; γ_diss 0,042) |
| S1 | c_s 0,148661; ω0 0,065134; c_g 0,026302 |
| S1g | S1 com c_g 0,048649 |
| S2 | S1 + c_w 0,0015588 |
| S3 | S2 + c_e 0,0011720, **γ_diss 0,042 mantido** (leitura do autor, 09/10/2026; deixa de ser experimental) |
| S3A (sensibilidade) | S2 + c_e 0,0011720, γ_diss 1 (antiga S3, leitura A de V06; correspondência com a coluna C2 de calcita pura, mas não é o modelo pretendido) |
| so_cs, so_cg1, so_cg2, so_cw, so_ce | um de cada vez a partir de S0: c_s e ω0 de S1; c_g 0,026302; c_g 0,048649; c_w 0,0015588; c_e 0,0011720 (γ_diss 0,042 mantido). O c_e é o da S3 redefinida, igual ao já rodado na r1; `B_so_ce` e `A_so_ce_N*` **não foram refeitas** |
| so_ceA (sensibilidade) | S0 com c_e 0,0011720 e γ_diss 1 |
| S3g, S3cwlo, S3cwhi, S3cemin, S3cemax (r3) | S3 com c_g 0,048649; c_w 0,94·c_w,ef = 0,0012922; c_w 1,06·c_w,aq = 0,0016523; c_e 0,0011632; c_e 0,0015548 (banda de fechamento centrada em S3) |
| S2g, S2cwlo, S2cwhi | S2 com c_g 0,048649; c_w 0,94·c_w,ef = 0,0012922; c_w 1,06·c_w,aq = 0,0016523 |
| cw02, cw005 | S0 com c_w 0,02; 0,005 |

Protocolos:

- **(b) v3, 800 células (`B_*`)**: `dt_max` 0,02; `advance_to_pvi` nas amostras 0,02k (k = 1 a 17) e 0,35, como o histórico armazenado, e depois 0,36 a 0,42 (para a chegada do CO2 em x = L). 20 rodadas (14 originais e 6 da r3: S3 redefinida e as cinco da banda de S3; `B_S3A` é a antiga `B_S3`).
- **(a) malha (`A_*_N*`)**: `mesh_cells = N`, `dt_max = 20/N`, amostras a cada 0,02 PVI até 0,30. S0, S1, S1g e S3 (r3) em 500, 1000 e 2000 células; as cinco rodadas "um de cada vez" em 1000 e 2000.
- **(c) longas (`L_*`)**: `dt_max = 0,1` em Params; marcha própria `m.step(min(m.dt_next, teto, resto))` com teto 0,02 até PVI 0,5 e 0,1 depois (repetição de S2 com 0,05); amostras a cada 0,02 PVI até 0,5 e a cada 0,1 PVI até PVI 10 (t = 300). S0, S2, cw02, cw005 em 400 células; cw02 também em 800; S1 em 400 células até PVI 0,5 (acréscimo, seção 8); S2g, S2cwlo e S2cwhi em 400 células até PVI 10 (acréscimo da r2, para a banda de skin com zona seca).

**Patches de tempo de execução: nenhum P1 e nenhum P2.** `build_model(p)` sem argumentos extras. **Instrumentação (não é patch do harness):** o método `step` da instância é envolvido por uma função que, depois de cada passo aceito, lê S_l (x_dry pelos três critérios) e integra o fluxo de CO2 em x = L com a forma `u F_C ds(2)` de `harness_saltfines.Probe`. É só leitura e fica fora do mecanismo P1/P2; a reprodução exata (diferença 0,0) do histórico v3 mostra que não altera o modelo nem a sequência de passos (seção 6.1). Nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi editado. Em cada amostra são gravados os 19 perfis (C, Y, A, M, P, Sa, Sf, D, N, S_l, S_g, φ, κ, λ_t, ψ_l, f, χ, w_g, z) e `m.observables()` (skin_k, skin_ap, k_glob, J, RD, water_err, salt_err, fines_err). **P3 (revisão r4, só nas repetições de diagnóstico de `roda_solver_tight.py`, não nas 52 rodadas armazenadas):** `harness_saltfines.tight_solver` troca `saltfines.model.SOLVER_PARAMETERS` por uma cópia com `snes_rtol` e `snes_atol` menores antes da construção do `Model`; só o critério de parada do Newton muda (seção 6.7).

## 4. Mapeamento e definições

Notação: u = 1, φ0 = 0,30, s_wr = 0,558, L = 100, PVI = t/30.

- **Frente seca.** x_dry por três critérios: cruzamento ascendente de S_l = 0,30 (principal, V10 e M4), de S_l = 0,04 = 2·sl_film, e face direita da última célula contígua com S_l ≤ 10⁻⁹ (todos em `historico.csv`). Sem cruzamento, x_dry = 0, ou L se o domínio inteiro secou. i_dry é a primeira célula com S_l ≥ 0,30.
- **Estado à frente.** Regra "primeiro" de V10 (primeira célula com S_l > 0,6 a partir de i_dry) nas rodadas curtas (patamar, fator de sal, RH do sal e v_C das amostras de PVI 0,30 e 0,35), com a regra dk4 de M4 (i_dry + 4) registrada. Na rodada longa S2 a salmoura à frente tem S_l < 0,6 e a regra é dk4. **A razão de velocidades S2/S1 usa dk4 nas duas rodadas** (S1 com v_C médio nas amostras de 3 ≤ t ≤ 10,5); a variante com "primeiro" em S1 está registrada (seção 6.4). **Estado atrás:** célula i_dry − 1 − ⌈(5·v_dry·(τ_salt + τ_strand) + 3·dx)/dx⌉ (fora da zona de atraso, regra de V09), no mínimo a célula 1.
- **RH do sal (V10).** Sa_prev = T_a − F_a/v_dry, T_a = φ_a(Y_a + A_a) + Sa_a, F_a = u·ψ_l,a·(Y_a + A_a). Patamar = mediana de Sa em 1 ≤ x ≤ x_dry − 1. v_dry das rodadas curtas: ajuste linear de x_dry(t) nas amostras com 3 ≤ t ≤ t_ref.
- **Fator de sal.** **Critério principal: fator_plato** = patamar(S0)/patamar(Sk) contra fator_RH = Sa_prev(S0)/Sa_prev(Sk), a razão de patamares que a RH de V10 prevê. Sempre na mesma malha e protocolo: 800 células em PVI 0,35 e 2000 células em PVI 0,30. O **inventário** fator_int = ∫Sa(S0)/∫Sa(Sk) é registrado, sem critério de aprovação, contra três referências: (i) *literal*, fator_RH (a leitura literal da matriz; a RH do sal prevê o patamar, não a extensão da zona seca, e falha por 14 a 21 %); (ii) *x_dry medido*, fator_RH·x_dry(S0)/x_dry(Sk), em que a razão de x_dry vem das próprias rodadas (confere o perfil contra a extensão, **não é previsão**); (iii) *preditiva*, fator_RH·v_C(S0)/v_C(Sk), com a extensão da zona seca pela RH de C (V09) no PVI da amostra. Ver seção 8, desvio 6, e a tabela E.
- **Patamar de S2 (rodada longa).** Janela 1 ≤ x ≤ x_dry − 1 em PVI 10; a RH usa v_dry ajustado nos passos em que x_dry percorreu a janela (t de 107 a 203) e a média de T_a e F_a (dk4) nas amostras desse intervalo. Teto fechado = φ0·s_wr·ω0·(1 − c_g).
- **RH de C (V09).** v_C = u(F_b − F_a)/(φ_bC_b − φ_aC_a), F = f(1 − w_g) + (1 − f)χ, com estados medidos atrás e à frente. Com salmoura imóvel F_b − F_a = c_w e v_C = u·c_w/(φ0·D), D = (φ_bC_b − φ_aC_a)/φ0, que é a forma da matriz. Razão de velocidades: v_dry(S2)/v_dry(S1) contra v_C(S2)/v_C(S1), com v_C médio nas amostras do intervalo de ajuste (S2: x_dry ≥ 1, t ≥ 107; S1: 3 ≤ t ≤ 10,5). A forma literal (c_w,S2/D_S2)/(c_w,S1/D_S1) é registrada.
- **Equivalência de tempo.** x_dry(t; S2) contra x_dry(r·t; S1), r = v_C(S2)/v_C(S1), passo a passo, em 0 ≤ x_dry(S2) ≤ 3.
- **Elasticidade.** E_k = ln(q(so_k)/q(S0))/ln(c_k(so_k)/c_k(S0)), q ∈ {skin_k, skin_ap, k_glob}; para so_cs a constante é ω0 (com c_s registrado). São elasticidades de arco (variações finitas grandes: Δln c_w = −3,94). **Interação** = ln(skin(S2)/skin(S0)) − Σ_k ln(skin(so_k)/skin(S0)), k ∈ {cs, cg1, cw}. (r3) Para S3 e S3A a soma inclui também c_e (so_ce; so_ceA para S3A), k ∈ {cs, cg1, cw, ce}, em 800 (PVI 0,35), 1000 e 2000 células (PVI 0,30); o acréscimo do c_e físico sobre S2 é ln(skin(S3)/skin(S2)), comparado com ln(skin(so_ce)/skin(S0)).
- **Parcela de sal do skin.** skin_k − skin_k com R_dmg sem o termo β_a·Sa, calculado offline do perfil (1/κ_sem sal = (1/κ)(1 + β_f Sf)/(1 + β_a Sa + β_f Sf), pesos de Hawkins integrados exatamente por célula). **A definição retira só o termo β_a·Sa e mantém o efeito da halita na porosidade de Kozeny-Carman** (esse efeito vai para o "restante"); a variante que retira também a halita da porosidade (φ + Sa em Kozeny-Carman) é registrada à parte (`skin_sal_kc`). O skin_k offline reproduz o do pacote a 1,1·10⁻⁷ (S0).
- **Skin a x_dry igual.** skin_k, parcela de sal e restante (finos, dissolução e porosidade) interpolados linearmente entre amostras consecutivas no x_dry (S_l = 0,30) alvo, por rodada longa de 400 células. Duas famílias, que não se misturam: **só-c_w** (S0, c_w 0,02 e 0,005, demais constantes de S0) e **calibrada** (S1 e S2, que só diferem em c_w). A dispersão é max/min − 1 dentro da família (`skin_x_dry_igual.csv`). A rodada S1 foi amostrada a cada 0,02 PVI (passo de x_dry de cerca de 0,25), então sua interpolação é mais grossa que a das longas.
- **Banda de skin.** Em PVI 0,35, sobre S2: meia largura em ln = |Δln| de c_g (S2g) + máximo |Δln| de c_w (S2cwlo, S2cwhi). (r3) Centrada em S3 (800 células; rodadas S3g, S3cwlo, S3cwhi, S3cemin, S3cemax): a mesma soma, com a parcela de c_e igual ao máximo |Δln| entre S3cemin e S3cemax. Uma diferença |ln(S0/centro)| maior que a banda é erro de calibração (classe C) de S0. A banda com a zona seca formada (tabela H) continua só em S2.
- **Chegada do CO2.** Primeiro passo com fluxo de CO2 em x = L > 10⁻⁶ (atribuído a t_n − dt/2); o instante com fluxo > 0,5 é registrado.

## 5. Como reproduzir

```bash
export OMP_NUM_THREADS=1
PY=/home/labmec/Documentos/venv-firedrake/bin/python
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V12_ponta_a_ponta
$PY lanca_v12.py lista                                                       # 52 rodadas (tag, conjunto, protocolo, N, teto)
nohup setsid bash roda_tudo.sh > resultados/saltfines/roda_tudo.log 2>&1 &    # 2 por vez; ~60 min de relógio; pula as prontas
$PY compara.py                                                               # métricas, veredito.json, veredito.md, tabelas, figuras, LEIAME.md
```

Rodada isolada: `$PY lanca_v12.py B_S2` (apague `resultados/saltfines/<tag>.*` para repetir).

Diagnóstico do piso de balanço (r4, patch P3; saídas em `resultados/solver_tight/`):

```bash
$PY roda_solver_tight.py --nivel L9 --tag A_S0_N500       # padrão (reproduz o armazenado); níveis L11, L12b, L13
$PY roda_solver_tight.py --nivel L12b --tag A_so_cs_N2000 --tag L_S0_N400 --tag B_so_ceA
$PY analisa_solver_tight.py                              # resultados/solver_tight/resumo.json
$PY diagnostico_piso_tight.py                            # piso de B_S3 (ruído de arredondamento do resíduo)
```


## 6. Resultados

### 6.1 Pré-condição e reaproveitamento

- A nova rodada S0 de 800 células reproduz `resultados_v3/v3_historico.csv` com diferença 0,0 em skin_k, skin_ap, k_glob, J e water_err nas 18 amostras (critério 10⁻¹⁰; `reproducao_historico_v3.csv`). O registro passo a passo não muda a marcha.
- As rodadas S0 de 500, 1000 e 2000 células reproduzem a série de malha armazenada do pacote (`00_mapas/existentes/v3_confere_conv_study_N*.json`) com diferença 0,0 em skin_k e k_glob.
- As rodadas S0, S1 e S1g "compartilhadas com V10" foram refeitas, porque V10 não gravou skin, Sf, κ nem λ_t. Os perfis de Sa, S_l, Y, A e φ coincidem com os de V10 (`b_*_N800`, `a_*_N500/1000/2000`) com diferença 0,0.

### 6.2 Fator de sal (figura 2)

O critério é o fator de patamar contra a RH do sal de V10 (3 %, 12 linhas: 6 conjuntos × 2 malhas). O inventário ∫Sa é registrado com três referências (tabela E).

| Conjunto | malha (PVI) | fator_plato | fator_RH | desvio | fator_plato contra 1,996 |
|---|---|---|---|---|---|
| S1 | 800 (0,35) | 1,7210 | 1,7156 | +0,31 % | −13,8 % |
| S1g | 800 (0,35) | 1,7621 | 1,7562 | +0,33 % | −11,7 % |
| so_cs | 800 (0,35) | 2,0010 | 2,0041 | −0,16 % | +0,25 % |
| S1 | 2000 (0,30) | 1,7211 | 1,7166 | +0,26 % | −13,8 % |
| S1g | 2000 (0,30) | 1,7618 | 1,7562 | +0,32 % | −11,7 % |
| so_cs | 2000 (0,30) | 1,9988 | 1,9984 | +0,02 % | +0,14 % |

(`metricas.json`, chaves `fator_*`; linhas `fator_sal_plato_*` do veredito, que também têm so_cg1, so_cg2 e so_ce.) O fator de patamar segue a RH de cada rodada a 0,8 % ou menos nos conjuntos calibrados, nas duas malhas, e a 1,9 % ou menos em todos os conjuntos de critério (so_cg1 +0,73 e +0,44 %; so_cg2 +1,01 e +0,46 %; so_ce +1,91 e +1,93 %, em 800 e 2000 células). O fator de auditoria 1,996 só vale para a troca de c_s e ω0 (so_cs: 2,001 e 1,999). A troca de c_g sozinha multiplica o patamar por 1/0,860 (so_cg1; RH 0,854): a razão de diluição da salmoura à frente, (1 − c_w − c_g)/(1 − c_w), vai de 0,826 (c_g 0,16) a 0,971 (c_g 0,0263), razão 0,850, que é a forma fechada corrigida de V10 (seção 6.2 de V10, r1). A síntese de V10 usa o atalho (1 − c_g), razão 0,863; as duas formas ficam a 1,5 % uma da outra e a 1 % do valor medido (0,860). Este LEIAME usa a primeira, que é a forma fechada do modelo; a previsão que entra no critério é a RH com os estados medidos, não nenhuma das duas. O fator calibrado S0/S1 é 1,721 (−13,8 % contra 1,996), o mesmo de V10.

O maior desvio do patamar é o de so_ce (só c_e por ΔCa): +1,9 %, dentro de 3 %. Com a dissolução mineral quase desligada, law_ratio de so_ce é 1,0015 (800) e 0,9995 (2000), contra 1,0206 e 1,0188 de S0: o excesso de 1 a 2 % de S0 sobre a lei é o que V10 atribuiu à variação de φ à frente da frente seca, e aqui ele aparece só em S0, de modo que a razão herda esse excesso. É um efeito conhecido do próprio modelo (V10), não um desvio da lei.

**Inventário (tabela E, registrado, sem critério de aprovação).** O fator de inventário S0/Sk (2,04 a 2,07 em S1, S1g e so_cs) é maior que o de patamar porque a frente de S1 anda menos (x_dry 4,60 contra 5,52 em PVI 0,35): c_g pequeno deixa mais salmoura para evaporar à frente (seção 6.4). Com as três referências:

- *Literal* (fator_int contra fator_RH): S1, S1g, so_cg1 e so_cg2 ficam +13,8 a +20,8 % fora, so_cs +3,6 e +2,2 % e so_ce −5,7 e −4,4 % (800 e 2000 células). A leitura literal está mal posta, porque a RH do sal prevê o patamar e não a extensão da zona seca; não é critério.
- *x_dry medido* (fator_RH·x_dry(S0)/x_dry(Sk)): todas as 12 linhas a 2,75 % ou menos (so_ce +2,75 e +2,67 %). Esta referência contém um resultado medido das próprias rodadas, então confere o perfil contra a extensão, mas **não é previsão**; foi a referência do critério na versão original deste teste (seção 11).
- *Preditiva* (fator_RH·v_C(S0)/v_C(Sk)): S1, S1g, so_cs e so_cg1 ficam a 0,4 % ou menos nas duas malhas (−0,36 a +0,18 %); so_cg2 fica +5,30 % em 800 células e −0,21 % em 2000; so_ce fica **+6,10 % e +5,75 %** (800 e 2000), **fora de 3 %**. Em so_ce a diferença tem duas partes: o inventário contra a referência de x_dry medido (+2,7 %, forma do perfil) e a razão de x_dry medida contra a razão de v_C (0,931 contra 0,904, +3,0 %, em 2000 células; 0,918 contra 0,889, +3,3 %, em 800), porque x_dry(t) não é proporcional a t. A causa não foi isolada. O resultado de so_cg2 em 800 células depende da malha (c_RH da amostra −5,5 %, contra −1,3 % em 2000).

S3 e S3A não têm patamar em PVI 0,35 (nem em PVI 0,30 com 2000 células): a zona seca tem menos de 3 células (x_dry = 0,095), como em S2, de modo que não há linha de fator de sal para elas. so_ceA (sensibilidade, r3) entra só como linha registrada: fator de patamar +2,0 % contra a RH em 800 células.

Portanto o fator de patamar está validado a 3 % em todos os conjuntos; o fator de inventário **não está validado como previsão a 3 %** (so_ce nas duas malhas e so_cg2 em 800 células ficam acima).

### 6.3 Patamar de S2 na rodada longa (figura 4)

Em PVI 10 (400 células, x_dry = 2,971), o patamar de S2 (mediana de 4 células) vale 0,010677:

- contra a RH do sal com o estado medido: Sa_prev = 0,010596, law_ratio = 1,0076 (critério 3 %); com o estado da última amostra, 1,0011;
- o termo de fluxo F_a/(v_dry·T_a) vale 2,85 %, e não passa de 5 % como a matriz admitia; a salmoura à frente tem S_l = 0,591 (5,9 % acima de s_wr) e 1 − f = 5,3·10⁻⁵;
- contra o teto de célula fechada φ0·s_wr·ω0·(1 − c_g) = 0,010617: +0,57 % (previsto < 6 %); contra o D1 do PHREEQC com CO2 em S_w,ef = s_wr (0,010616): +0,57 %;
- v_dry no intervalo = 0,010058, dentro da faixa [v_b, v_a] = [0,009551; 0,010216] de V09 com β_f = 0,24; o CO2 por volume seco, Π_sf = u/(φ0·v_dry) = 331,4 PV/PV, fica a +0,88 % do Π_PQ = 328,5 do D3 do PHREEQC (V09). Este acordo **não é confirmação independente**: resulta de efeitos que se compensam (S_l à frente 5,9 % acima de s_wr, fluxo de salmoura de 2,85 % e c_w,aq no lugar do caminho de a_w), e V09 já classificou Π_a/Π_PQ = 0,993 como diferença estrutural (E).

Com o c_w físico, portanto, o depósito de campo se aproxima do teto fechado e do D1 do PHREEQC (o termo de fluxo e a salmoura acima de s_wr se compensam em parte), e o CO2 necessário para secar fica a 1 % do D3 (por compensação, ver acima). Com c_w declarado o patamar é 15,8 % maior que o teto (V10), porque a frente encontra salmoura móvel com S_l ≈ 0,64.

### 6.4 Frente seca: razão de velocidades e escala de tempo (figuras 3 e 6)

| | v_dry | v_C | F_b − F_a | D medido | c_RH |
|---|---|---|---|---|---|
| S2, 400 células, x_dry ≥ 1 | 0,010187 | 0,009932 | 0,001603 | 0,5382 | +2,6 % |
| S1, 400 células, 3 ≤ t ≤ 10,5 | 0,45520 | 0,45187 | 0,08422 | 0,6215 | +0,7 % |

(`metricas.json`, chave `razao`.) A razão medida é 0,022379 (1/44,7) contra 0,021979 prevista pela RH de C com os estados medidos (+1,8 %; critério 5 %) e 0,022498 pela forma literal da matriz com c_w (−0,5 %). Com S1 de 800 células e S2 de 400, o desvio é +2,4 % (registrado). A razão não é c_w,S2/c_w,S1 = 1/51,3 porque D difere: a frente de S1 encontra salmoura com S_l ≈ 0,66 (D = 0,62) e a de S2 salmoura drenada (D = 0,54). Em F_b − F_a, a salmoura que escoa à frente soma 5,3 % a c_w em S1 e 2,8 % em S2.

A equivalência de tempo vale: max |x_dry(t; S2) − x_dry(r·t; S1)| = 0,141 (0,56 célula de 0,25) em 0 ≤ x_dry ≤ 3, com r = 0,021979; com o r literal, 0,131. Nos controles registrados com S0, c_w = 0,02 e 0,005 também reescalam (0,133 e 0,130). Os resultados com c_w declarado podem, então, ser reescalados no tempo pela razão de v_C para obter x_dry(t). A razão de velocidades usa a regra dk4 nas duas rodadas; com a regra "primeiro" em S1 o desvio é +1,75 % (literal +2,74 %), e com S1 de 800 células e "primeiro", +3,06 % (literal +4,40 %) (`razao_velocidades_S2_S1_regra_primeiro`; nenhum veredito muda).

**Skin a x_dry igual (tabela F, figuras 6 e 9).** S2 é S1 mais o c_w físico e tem também c_s, ω0 e c_g calibrados, então a comparação é por família:

- *Só-c_w* (S0, c_w 0,02 e 0,005, demais constantes de S0). A dispersão do skin_k é 46 % (x_dry 0,5), 18 % (1,0) e 14 % (1,25), e de 4,0 a 7,2 % de x_dry 1,5 a 6 (4,0; 3,8; 7,2; 4,7; 7,0; 5,8; 6,6 % em 1,5; 2; 2,5; 3; 4; 5; 6), sem ordem monótona em c_w. Entre S0 e c_w 0,005 o volume injetado até x_dry = 2 varia 14 vezes (PVI 0,13 a 1,86) e o skin muda 3 %. A decomposição mostra por que: com c_w menor a parcela de sal cai (34,8; 30,3; 29,5 em x_dry = 2, −15 %) e o restante (finos, dissolução, porosidade) sobe (29,3; 33,4; 36,5, +25 %), em acordo com ∫Sf e ∫D, que crescem com o volume injetado (∫Sf 0,39; 1,21; 1,48; ∫D 0,33; 2,35; 2,92); as duas parcelas se compensam em boa parte. Em x_dry = 1 a compensação é incompleta (sal 19,9; 18,8; 17,2; restante 18,8; 25,1; 28,6) e o skin difere 18 %. Nessa faixa (zona seca de até 5 células) cada célula que seca também acrescenta um degrau de skin (figura 6), mas a malha não a explica: c_w 0,02 com 800 células muda o skin a x_dry igual de apenas −3,4; −2,4; −2,0 e −1,7 % em x_dry 0,5; 1; 1,5 e 2. A decomposição é correlacional entre rodadas; não houve rodada com finos ou dissolução desligados.
- *Calibrada* (S1 e S2, que só diferem em c_w). O skin de S2 é maior que o de S1 a x_dry igual: +30 % (x_dry 1), +19 % (1,25), +16 % (1,5), +12 % (2) e +9 % (2,5), decrescente com x_dry (S2 só chega a x_dry = 2,97 em PVI 10). A parcela de sal é pequena (9,9 e 9,0 em x_dry = 1; 17,8 e 15,6 em x_dry = 2), então o restante, que sobe com o volume injetado (20,8 para 30,9; 30,3 para 38,3), não é compensado como na família de S0.
- *Entre as famílias*, em x_dry = 2, S1 fica 25 % abaixo de S0 (48,2 contra 64,1) por c_s, ω0 e c_g, e S2 fica 15 a 18 % abaixo da família só-c_w (53,8 contra 63,6 a 66,0); o c_w físico repõe parte da diferença (+12 % de S1 para S2). A versão anterior atribuía a dispersão de 18 a 23 % ao c_w misturando S2 à família só-c_w; isso não se sustenta (seção 11).

Conclusão: x_dry(t) se reescala no tempo com c_w. O skin a x_dry igual é aproximadamente invariante a c_w (4 a 7 % em x_dry ≥ 1,5) **só com as constantes de S0**, porque as parcelas se compensam; com as constantes calibradas, o c_w físico aumenta o skin a x_dry igual em 9 a 30 % (x_dry de 1 a 2,5), com efeito decrescente com x_dry, e não se sabe se desaparece em zonas maiores, porque S2 não passou de x_dry = 3.

PVI para x_dry = 1: 0,0679 (S0, 800), 0,0804 (S1, 800), 0,0690 (S0, 400), 0,0823 (S1, 400), 0,2552 (c_w 0,02), 0,9565 (c_w 0,005), 3,569 (S2, 400). S2/S1 = 43,3 e S2/S0 = 51,7, contra "cerca de 50" previsto; S2 dentro de 3 a 4 PVI previsto.

### 6.5 Skin, k_glob e atribuição por constante (figuras 1, 5 e 8)

Em PVI 0,35 (800 células), skin_k vale 115,18 (S0), 73,24 (S1), 73,28 (S1g), 21,07 (S2), 25,96 (S3) e 26,67 (S3A, sensibilidade); k_glob 0,1181; 0,1360; 0,1356; 0,1755; 0,1504 e 0,1476 (tabela A). A parcela de sal do skin (só o termo β_a·Sa de R_dmg, seção 4) cai de 62,53 (S0) para 28,66 (S1), fator 2,18 (esperado cerca de 2; 2,19 se também se retira a halita da porosidade de Kozeny-Carman: 71,99 e 32,90), e é nula em S2, que em PVI 0,35 ainda não tem zona seca (x_dry = 0,085, menos de uma célula).

Decomposição de ln(skin_k(S2)/skin_k(S0)) = −1,699: c_s e ω0 −0,454; c_g (0,0263) +0,044; c_w −1,713; interação +0,424. O c_w domina a mudança do skin em PVI 0,35, porque com o c_w físico não há zona seca nesse volume injetado; o par c_s, ω0 é o segundo (fator 2 no sal depositado); c_g muda pouco o skin (|E| < 0,035), mas é a constante que controla a chegada do CO2 em x = L (seção 6.6). A interação positiva mostra que os efeitos não se somam: sem zona seca, a redução de sal (c_s, ω0) já não reduz o skin. Para skin_ap a interação é +0,227 e para k_glob −0,187 (`metricas.json`).

**S3 redefinida (r3; decisão do autor sobre γ_diss).** Com γ_diss = 0,042 mantido e c_e físico, S3 dá em PVI 0,35 (800 células) skin_k 25,96, skin_ap 4,760, k_glob 0,1504 e κ_mín 0,1169, contra 21,07; 4,196; 0,1755; 0,1421 em S2 e 26,67; 4,805; 0,1476; 0,1140 em S3A (tabela A). Como em S2, a zona seca ainda não se formou (x_dry = 0,095, menos de uma célula de 0,125; parcela de sal nula). S3 e S3A diferem pouco: ln(skin_k(S3)/skin_k(S3A)) = −0,027 e k_glob +1,9 %, embora a dissolução difira por um fator 23,9 (∫D 0,2224 contra 0,009291; 1/γ_diss = 23,8, desvio +0,55 %; linha `fator_desagregacao_intD_S3_sobre_S3A`). O fator 1/γ aparece integralmente no volume de poro criado, mas pesa pouco no skin: com o c_e físico o D de S3 (0,0028 em x ≈ 5) é uma fração do Sf retido (0,0129) e a porosidade cai (φ = 0,2899) em vez de subir (0,3119 em S2, com c_e declarado; figura 11 e linha `estado_rocha_x5_pvi0.35`). O fator 1/γ é hipótese de modelo (Wang et al.), fora do alcance do PHREEQC, que fixa só o volume de mineral dissolvido: classe E, não erro de calibração.

**Atribuição por constante com c_e (tabela I, figura 10).** ln(skin_k(S3)/skin_k(S0)) = −1,490 em 800 células: c_s e ω0 −0,454; c_g +0,044; c_w −1,713; c_e +0,226; interação +0,407. O c_w continua dominando. O c_e físico, ao reduzir c_e de 0,015 para 0,0011720 (Δln = −2,55), **eleva** o skin (E = −0,089), porque cria muito menos poro (∫D 0,222 em S3 contra 2,126 em S2). O acréscimo sobre S2 é ln(S3/S2) = +0,209 (skin_k), +0,126 (skin_ap) e −0,154 (k_glob), contra +0,226; +0,151; −0,239 do c_e sozinho sobre S0: a parcela de c_e sobre S2 é 8 % menor no skin_k e 36 % menor no k_glob que sobre S0, outro sinal de que os efeitos não se somam. Em S3A: c_e +0,246, interação +0,414, total −1,463. Em 1000 e 2000 células (PVI 0,30) o total é −1,421 e −1,373, a parcela de c_e +0,215 e +0,216 e a interação +0,433 e +0,388; a ordem das parcelas não muda (a diferença do total para 800 células mistura o PVI, 0,30 contra 0,35, e a malha).

Elasticidades (tabela B): em 1000 contra 2000 células (PVI 0,30) as cinco elasticidades do skin_k mudam −2,2 % (ω0), −4,6 % (c_g 0,0263), −4,3 % (c_g 0,0488), −4,995 % (c_w) e +0,4 % (c_e). Todas passam no critério de 5 %, mas a de c_w passa no limite e as três maiores caem monotonamente de 800 (PVI 0,35) a 1000 e 2000 células, sem sinal de que o valor de 2000 já seja assintótico. A extrapolação de Richardson (tabela G; a ordem da elasticidade não foi medida, e se assumem as ordens observadas para o skin, 0,37 a 0,56, com 0,45 como central) mostra que o critério de 5 % entre 1000 e 2000 células é fraco: com p ≈ 0,45 o limite fica a cerca de 2,7 vezes a diferença entre as malhas. O valor de 2000 células fica acima, em módulo, do extrapolado em 6,5 % (ω0), 15 % (c_g 0,0263), 14 % (c_g 0,0488) e 17 % (c_w) com p = 0,45 (de 4,9 a 22 % na faixa de p), e 1,1 % abaixo para c_e. Só a elasticidade de c_e está resolvida em malha; as demais, com três algarismos, têm erro de discretização estimado de 6 a 17 %. Ordem e sinal não mudam.

Banda de fechamento em PVI 0,35 sobre S2: skin_k entre 20,99 e 21,10 (meia largura 0,0045 em ln), k_glob entre 0,17549 e 0,17571 (0,0014), skin_ap entre 4,187 e 4,277 (0,021). A banda é estreita porque em PVI 0,35 o skin de S2 é de finos e de dissolução, e c_w e c_g mal mexem nesses termos. A diferença declarado × calibrado é |ln(S0/S2)| = 1,699 no skin_k (381 vezes a banda), 0,396 no k_glob (278 vezes) e 0,959 no skin_ap (45 vezes): erro de calibração (classe C) de S0.

**Banda de fechamento centrada em S3 (r3, tabela J; 800 células, PVI 0,35).** skin_k entre 25,72 e 26,00, meia largura 0,0144 em ln (c_g 0,0008; c_w 0,0043; c_e 0,0093); k_glob entre 0,15037 e 0,15142 (0,0073: 0,0004; 0,0004; 0,0065); skin_ap entre 4,745 e 4,767 (0,0072: 0,0014; 0,0025; 0,0032). A banda de S3 é 3,2 vezes a de S2 no skin_k e 5,2 vezes no k_glob, porque o c_e passa a ser a incerteza dominante (64 % da meia largura no skin_k e 89 % no k_glob); no skin_ap ela é menor que a de S2 (0,0072 contra 0,0211), porque a parcela de c_g cai de 0,019 para 0,0014 (a causa não foi investigada). A diferença declarado × calibrado é |ln(S0/S3)| = 1,490 no skin_k (104 vezes a banda de S3), 0,242 no k_glob (33 vezes) e 0,833 no skin_ap (116 vezes): erro de calibração (classe C) de S0 mantido, com razões menores que as de S2 (381, 278 e 45) porque o centro mudou e a banda agora inclui c_e. A passagem de S2 para S3 (|ln(S3/S2)| = 0,209 no skin_k, 0,154 no k_glob, 0,126 no skin_ap) é 47, 108 e 6,0 vezes a meia largura da banda de S2, que não incluía c_e: em PVI 0,35 a leitura de c_e e γ_diss pesa mais que c_g e c_w.

**Banda com a zona seca formada (r2, tabela H).** A banda de PVI 0,35 é estreita porque S2 ainda não tem zona seca, e o múltiplo de 381 diz pouco sobre a incerteza de fechamento nessa condição. Nas rodadas longas (400 células; S2, S2g, S2cwlo, S2cwhi, mesma definição), a meia largura em ln do skin_k vale 0,0053 (PVI 0,5, x_dry de S2 = 0), 0,126 (PVI 1; x_dry 0,25), 0,094 (PVI 2; 0,52), 0,078 (PVI 5; 1,43) e 0,109 (PVI 10; 2,97), e a do k_glob vale 0,0019; 0,0062; 0,0068; 0,0103 e 0,031. Em PVI 10 o skin_k de S2 fica entre 59,4 e 67,6 (S2 65,3), com c_w dominando (|Δln| 0,095 contra 0,014 de c_g). A diferença |ln(S0/S2)| é 1,78 no skin_k (16 vezes a banda) e 2,41 no k_glob (77 vezes) em PVI 10, e passa da banda em todos os PVI avaliados (de 16 a 349 vezes no skin_k, de 77 a 314 no k_glob): a classe C de S0 se mantém com a zona seca formada, com margem muito menor que a de 381 vezes.

Série de malha (tabela C, PVI 0,30): ordem observada do skin 0,449 (S0, igual à armazenada, ≈ 0,45), 0,371 (S1) e 0,559 (S1g); limites de Richardson 98,1; 64,8; 65,8 (só ordem de grandeza, p < 1). A razão skin(S1)/skin(S0) é 0,636; 0,643; 0,649 em 500, 1000, 2000 células (`serie_malha.csv`): a razão converge mais devagar que 1 %, coerente com as elasticidades.

**Série de malha de S3 (r3, tabela C).** skin_k de S3 em PVI 0,30: 25,34; 25,40; 26,16 em 500, 1000 e 2000 células; a ordem de Richardson (−3,6) não é significativa, porque a série não é monótona. O salto de 1000 para 2000 (+0,76) é a parcela de sal (0,71) da primeira célula que seca só com 2000 células (x_dry no critério de S_l ≤ 10⁻⁹: 0,05, Sa da primeira célula 0,0125; em 500 e 1000 células nenhuma célula chega a esse critério). Sem o termo de sal o skin_k é 25,34; 25,40; 25,45 (ordem 0,363; limite 25,62). É o degrau de skin por célula seca de 6.4, aqui como erro de discretização no nascimento da zona seca (classe D): em PVI 0,30, x_dry (S_l = 0,30) = 0,08 é menor que uma célula de 500 e de 1000 células (0,2 e 0,1). A razão skin(S3)/skin(S0) é 0,235; 0,242; 0,253 em 500, 1000, 2000 (S1: 0,636; 0,643; 0,649), e k_glob de S3 é 0,1542; 0,1539; 0,1535. Consequência: o skin de S2 e de S3 em 800 células e PVI 0,35 (zona seca de 0,085 e 0,095, menos de uma célula de 0,125) não inclui parcela de sal, que em 2000 células seria cerca de 0,7 em 25 (2,8 %), na escala de S3 em PVI 0,30.


### 6.6 Chegada do CO2 e rodadas longas (tabela D)

Chegada em x = L (fluxo > 10⁻⁶): 0,370 PVI em S0 (800 células; 0,366 em 400), dentro de 0,36 a 0,40; 0,248 (S1), 0,270 (S1g), 0,246 (S2), 0,245 (S3), 0,244 (S3A); a banda de S3 muda a chegada só com c_g (S3g 0,264; c_w e c_e: 0,244 a 0,245). Nas rodadas um de cada vez, só c_g muda a chegada (so_cg1 0,248; so_cg2 0,270; so_cs 0,370; so_cw 0,359; so_ce 0,364): o CO2 dissolvido retarda o choque de Buckley-Leverett, e c_g aparente pequeno adianta a chegada em cerca de 0,12 PVI.

Rodadas longas: em PVI 10 o skin_k vale 388,4 (S0, domínio inteiro seco desde PVI ≈ 6), 297,4 (c_w 0,02), 178,6 (c_w 0,005) e 65,3 (S2). Refino: S2 com teto de dt 0,05 contra 0,1 muda x_dry de −0,044 % e skin_k de −0,015 % (critério 1 %); c_w = 0,02 em 800 contra 400 células muda x_dry de −2,2 % e skin_k de −1,2 % (registrado).

### 6.7 Balanços e cortes

salt_err máximo 2,1·10⁻¹² (3 das 52 rodadas acima de 10⁻¹²: `A_S0_N500`, `A_so_cs_N2000`, `L_S0_N400`); fines_err máximo 1,02·10⁻¹² (`B_so_ceA`, sensibilidade, 1 corte de passo). Todas as rodadas de S3 e S3A ficam abaixo de 7,3·10⁻¹³ em salt_err e 1,9·10⁻¹³ em fines_err (r3). Somando, 4 das 52 rodadas passam de 10⁻¹² em salt_err ou fines_err (3 e 1). Os três valores acima de 10⁻¹² ocorrem sem cortes de passo, em PVI 0,04 a 6,1 (`A_so_cs_N2000` 2,1·10⁻¹² em PVI 0,04).

**Causa demonstrada (revisão r4): a tolerância do Newton do pacote, `snes_rtol = 1·10⁻⁹` e `snes_atol = 1·10⁻¹¹` (`saltfines/model.py`, linhas 31 e 32), e nada mais.** O diagnóstico usa o patch de tempo de execução P3 (`harness_saltfines.tight_solver`/`tight_build`, V07 seção 6.6): `saltfines.model.SOLVER_PARAMETERS` é trocado em memória por uma cópia com `snes_rtol` e `snes_atol` menores antes de construir o `Model`; Params, protocolo, marcha e extração são os de `roda_saltfines.roda`, e o pacote não é editado (`roda_solver_tight.py`; saídas em `resultados/solver_tight/`). As quatro rodadas acima de 10⁻¹² e 4 controles foram repetidas com o padrão (L9), rtol 10⁻¹¹/atol 10⁻¹³ (L11), rtol 10⁻¹²/atol 10⁻¹² (L12b, o nível de referência) e, onde atingível, rtol = atol = 10⁻¹³ (L13); a tabela K (seção 6.8) traz os valores. Resultados:

- O padrão repetido (L9, com a instrumentação do Newton) **reproduz as rodadas armazenadas sem diferença** (saídas e perfis, diferença máxima 0; mesmos passos e cortes).
- salt_err e fines_err caem às ordens de 10⁻¹⁵: salt_err 1,22·10⁻¹² → 1,1·10⁻¹⁵ → 1,4·10⁻¹⁵ (`A_S0_N500`); 2,11·10⁻¹² → 4,1·10⁻¹⁵ → 4,1·10⁻¹⁵ (`A_so_cs_N2000`); 1,41·10⁻¹² → 5,1·10⁻¹⁴ → 2,4·10⁻¹⁵ (`L_S0_N400`); fines_err 1,02·10⁻¹² → 1,1·10⁻¹⁴ → 6,7·10⁻¹⁶ (`B_so_ceA`). Em L12b o máximo das 8 rodadas repetidas é 9,4·10⁻¹⁵ em salt_err e 1,2·10⁻¹⁵ em fines_err. A rodada com corte (`B_so_ceA`, 1 corte) tem o mesmo corte com a tolerância apertada.
- **O erro de balanço de cada passo é o resíduo remanescente do Newton**: a soma das linhas do resíduo de Y, A e Sa (e de P, Sf e N para os finos), multiplicadas pela escala de cada equação, reproduz, passo a passo, a variação do inventário mais a saída (menos a fonte de finos); diferença máxima por passo, relativa ao inventário inicial, de 8,6·10⁻¹⁶ em todas as rodadas e níveis. Ex.: em `B_so_ceA` o fines_err final de 1,021·10⁻¹² com o padrão é a soma dos resíduos, 1,022·10⁻¹².
- **As saídas de V12 não mudam além da tolerância do padrão.** Entre L12b e L9, o desvio relativo máximo (todas as amostras) é de 1,8·10⁻¹⁰ em skin_k e de 2,7·10⁻¹¹ em k_glob (1,8·10⁻¹⁰ no maior entre skin_k, k_glob, skin_ap, J, RD, RP, FD e IP_ratio); x_dry muda no máximo 2,1·10⁻¹⁰ (absoluto, em L = 100) e os perfis dos 19 campos 6,0·10⁻⁹ (norma infinita relativa ao máximo do campo). É o tamanho do erro do padrão (rtol = 10⁻⁹) e fica abaixo dele.
- **Custo.** Iterações de Newton em L12b: 4,5 % no total das 8 rodadas repetidas (A_S0_N500 2 %, A_so_cs_N2000 2 %, B_S0 3 %, B_S1 3 %, B_S3 8 %, B_so_ceA 3 %, L_S0_N400 8 %, L_S2_N400 7 %). Com atol = 10⁻¹³ (L12), abaixo do piso de ruído, o custo de `L_S2_N400` sobe a 97 % (2,7 → 5,4 iterações por solve), provavelmente porque o Newton persegue um alvo que o ruído não deixa atingir (no traço de `B_S3`, `piso_B_S3.json`, ‖F‖ desce de 1,4·10⁻¹² a 6,6·10⁻¹³ em 8 iterações sem chegar a 10⁻¹³; isto não foi medido em `L_S2_N400`); com atol = 10⁻¹² (L12b) o aumento é de 7 %. Falhas de Newton (cortes): 1 com o padrão, 1 em L12b.
- **Limite do atingível.** O resíduo tem ruído de arredondamento que cresce como 1/dt e com o domínio; rtol = atol = 10⁻¹³ (L13) e rtol 10⁻¹²/atol 10⁻¹³ (L12) fazem o Newton estagnar e o `Model` cortar o passo até esgotar em `B_S3` (800 células, t = 7,92 em L13; `piso_B_S3.json`: ‖F‖ estagna em ~6,6·10⁻¹³ com dt = 0,02, contra rtol·‖F₀‖ = 6·10⁻¹³ com rtol = 10⁻¹³, F₀ = 6,3); L11 e L12b completam `B_S3` sem corte. Falharam: L13 em `B_S3`, L12 em `B_S3`. **Nenhum par único serve ao V07 e ao V12 com folga**: L12b (rtol = atol = 10⁻¹²) completa as rodadas do V12 e as 108 do V07, mas deixa o pior caso do V07 em 1,51·10⁻¹², acima do critério de 10⁻¹²; L12 (rtol 10⁻¹², atol 10⁻¹³) atende ao critério no V07 (107 das 108 rodadas, mais 1 em L12b) e falha em `B_S3` do V12. O V12 usa L12b como nível de referência, e o V07 usa L12 (V07, seção 6.6 e achado 9). O diagnóstico independente da auditoria r2 (`auditoria_r2_scripts/r_tol.py`, `snes_atol` 10⁻¹⁴ e `snes_rtol` 10⁻¹³ em `A_so_cs_N2000` até PVI 0,06) concorda: salt_err cai a −2,3·10⁻¹⁶ e o skin_k muda no 9º algarismo; o piso depende de N, de dt e do estado, e ali o atol de 10⁻¹⁴ foi atingível até PVI 0,06.

Conclusão: o piso de ~2·10⁻¹² em salt_err e de ~1·10⁻¹² em fines_err é tolerância do Newton, não do esquema (que conserva sal e finos exatamente) nem do modelo; as duas linhas são de classe **S** (solver, tolerância da iteração não linear), pela decisão D3 do autor de 13/10/2026 (matriz, seção 9), com a evidência demonstrada pelo patch P3 e pelas linhas novas que mostram que passam com o Newton apertado. A matriz atribuía classe M à falha do salt_err no V07, o executor propusera D [solver] (rótulo fora da tabela 2.6, apontado na auditoria r5) e o autor criou a classe S (V07, seção 8, desvio 12). As duas linhas continuam falhando com o Newton do pacote, mas uma reprovação S não reprova o teste para a regra 2.7, e as conclusões de sal de V12 não estão condicionadas. Isto não valida o sal como previsão (seção 6.2) nem altera nenhuma outra linha. water_err no fim varia de −0,044 a +0,052 (H3, `rodadas.csv`); o Newton não o explica. Cortes de passo: 12 no total, em 8 rodadas (`n_cuts_total`; as 3 rodadas da r2 acrescentam 1, em `L_S2cwlo_N400`, e as da r3 acrescentam 2, em `A_S3_N1000` e `A_S3_N2000`).



### 6.8 Tabelas

### Tabela A: rodadas de 800 células (protocolo v3), PVI 0,35

| Conjunto | skin_k | skin_ap | k_glob | κ_mín | x_dry | ∫Sa | ∫Sf | ∫D | patamar | Sa_prev (RH) | parcela de sal do skin | PVI x_dry = 1 | chegada de CO2 (PVI) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | 115.2 | 10.95 | 0.1181 | 0.01471 | 5.517 | 0.1142 | 1.118 | 1.612 | 0.02117 | 0.02074 | 62.53 | 0.06787 | 0.3703 |
| S1 | 73.24 | 7.682 | 0.136 | 0.02258 | 4.604 | 0.05514 | 1.219 | 2.108 | 0.0123 | 0.01209 | 28.66 | 0.08039 | 0.2483 |
| S1g | 73.28 | 7.734 | 0.1356 | 0.02269 | 4.71 | 0.05519 | 1.213 | 2.045 | 0.01201 | 0.01181 | 28.31 | 0.07869 | 0.2697 |
| so_cs | 73.19 | 7.779 | 0.1396 | 0.02316 | 5.348 | 0.05504 | 1.113 | 1.613 | 0.01058 | 0.01035 | 26.42 | 0.0701 | 0.3703 |
| so_cg1 | 120.3 | 11.24 | 0.1151 | 0.0136 | 4.756 | 0.1146 | 1.224 | 2.107 | 0.0246 | 0.02428 | 69.62 | 0.07768 | 0.2483 |
| so_cg2 | 119.5 | 11.24 | 0.115 | 0.01378 | 4.875 | 0.1144 | 1.217 | 2.044 | 0.02403 | 0.02379 | 68.41 | 0.07606 | 0.2697 |
| so_cw | 20.77 | 4.585 | 0.1838 | 0.1429 | 0.1059 | 0 | 0.9993 | 1.683 | - | - | 0 | - | 0.359 |
| so_ce | 144.4 | 12.73 | 0.09298 | 0.01055 | 6.007 | 0.1278 | 1.097 | 0.1531 | 0.02193 | 0.0219 | 77.72 | 0.06638 | 0.3643 |
| S2 | 21.07 | 4.196 | 0.1755 | 0.1421 | 0.08544 | 0 | 1.101 | 2.126 | - | - | 0 | - | 0.2463 |
| S2g | 21.05 | 4.277 | 0.1757 | 0.1422 | 0.08804 | 0 | 1.092 | 2.07 | - | - | 0 | - | 0.2657 |
| S2cwlo | 20.99 | 4.187 | 0.1756 | 0.1422 | 0 | 0 | 1.1 | 2.126 | - | - | 0 | - | 0.2463 |
| S2cwhi | 21.1 | 4.2 | 0.1755 | 0.1421 | 0.09313 | 0 | 1.101 | 2.126 | - | - | 0 | - | 0.2463 |
| S3 | 25.96 | 4.76 | 0.1504 | 0.1169 | 0.09489 | 0 | 1 | 0.2224 | - | - | -7.105e-15 | - | 0.245 |
| S3g | 25.98 | 4.767 | 0.1504 | 0.1168 | 0.09741 | 0 | 0.9993 | 0.2132 | - | - | 0 | - | 0.2637 |
| S3cwlo | 25.84 | 4.748 | 0.1505 | 0.117 | 0.06973 | 0 | 0.9996 | 0.2225 | - | - | 0 | - | 0.2443 |
| S3cwhi | 26 | 4.765 | 0.1504 | 0.1168 | 0.1016 | 0 | 1 | 0.2224 | - | - | 0 | - | 0.245 |
| S3cemin | 25.96 | 4.761 | 0.1504 | 0.1168 | 0.0949 | 0 | 0.9999 | 0.2208 | - | - | 0 | - | 0.245 |
| S3cemax | 25.72 | 4.745 | 0.1514 | 0.1179 | 0.09444 | 0 | 1.003 | 0.2956 | - | - | 0 | - | 0.245 |
| S3A (sensibilidade) | 26.67 | 4.805 | 0.1476 | 0.114 | 0.09624 | 0 | 0.9902 | 0.009291 | - | - | 0 | - | 0.2443 |
| so_ceA (sensibilidade) | 147.3 | 12.88 | 0.09085 | 0.01023 | 6.053 | 0.129 | 1.095 | 0.006393 | 0.02199 | 0.02197 | 79.18 | 0.06629 | 0.3643 |

### Tabela B: elasticidades E = Δln(q)/Δln(constante)

| Constante (rodada) | Δln constante | malha | PVI | E skin_k | E skin_ap | E k_glob |
|---|---|---|---|---|---|---|
| omega_0 (so_cs) | -0.6911 | 800 | 0.35 | 0.6562 | 0.4944 | -0.2415 |
| c_g (so_cg1) | -1.806 | 800 | 0.35 | -0.02414 | -0.01453 | 0.01428 |
| c_g (so_cg2) | -1.191 | 800 | 0.35 | -0.03056 | -0.02187 | 0.02282 |
| c_w (so_cw) | -3.938 | 800 | 0.35 | 0.435 | 0.221 | -0.1122 |
| c_e (so_ce) | -2.549 | 800 | 0.35 | -0.08855 | -0.05904 | 0.09391 |
| c_e (so_ceA) | -2.549 | 800 | 0.35 | -0.09641 | -0.06374 | 0.103 |
| omega_0 (so_cs) | -0.6911 | 1000 | 0.3 | 0.649 | 0.469 | -0.2293 |
| c_g (so_cg1) | -1.806 | 1000 | 0.3 | -0.02505 | -0.04072 | 0.05449 |
| c_g (so_cg2) | -1.191 | 1000 | 0.3 | -0.03279 | -0.06349 | 0.08435 |
| c_w (so_cw) | -3.938 | 1000 | 0.3 | 0.4228 | 0.2073 | -0.1063 |
| c_e (so_ce) | -2.549 | 1000 | 0.3 | -0.08442 | -0.05164 | 0.08571 |
| omega_0 (so_cs) | -0.6911 | 2000 | 0.3 | 0.6348 | 0.459 | -0.22 |
| c_g (so_cg1) | -1.806 | 2000 | 0.3 | -0.02389 | -0.03969 | 0.05437 |
| c_g (so_cg2) | -1.191 | 2000 | 0.3 | -0.03137 | -0.06219 | 0.08424 |
| c_w (so_cw) | -3.938 | 2000 | 0.3 | 0.4017 | 0.199 | -0.1033 |
| c_e (so_ce) | -2.549 | 2000 | 0.3 | -0.08476 | -0.05007 | 0.08529 |

### Tabela C: série de malha, PVI 0,30 (dt_max = 20/N)

| Conjunto | grandeza | 500 | 1000 | 2000 | ordem | limite de Richardson |
|---|---|---|---|---|---|---|
| S0 | skin_k | 107.7 | 105.1 | 103.3 | 0.4495 | 98.13 |
| S0 | k_glob | 0.135 | 0.136 | 0.137 | -0.05687 | 0.1114 |
| S0 | skin_sem_sal | 48.78 | 48.05 | 47.49 | 0.3702 | 45.57 |
| S1 | skin_k | 68.47 | 67.65 | 67.01 | 0.3707 | 64.83 |
| S1 | k_glob | 0.1426 | 0.1426 | 0.1428 | -2.796 | 0.1425 |
| S1 | skin_sem_sal | 41.84 | 41.54 | 41.3 | 0.3387 | 40.41 |
| S1g | skin_k | 68.6 | 67.69 | 67.08 | 0.5595 | 65.78 |
| S1g | k_glob | 0.142 | 0.1422 | 0.1424 | -0.706 | 0.1419 |
| S1g | skin_sem_sal | 42.23 | 41.91 | 41.67 | 0.4552 | 41.04 |
| S3 | skin_k | 25.34 | 25.4 | 26.16 | -3.597 | 25.33 |
| S3 | k_glob | 0.1542 | 0.1539 | 0.1535 | -0.02752 | 0.1729 |
| S3 | skin_sem_sal | 25.34 | 25.4 | 25.45 | 0.3629 | 25.62 |

### Tabela D: rodadas longas (400 células salvo indicação), PVI 10

| Rodada | c_w | x_dry | skin_k | skin_ap | k_glob | PVI x_dry = 1 | chegada de CO2 | passos | cortes | water_err |
|---|---|---|---|---|---|---|---|---|---|---|
| L_S0_N400 | 0.08 | 100 | 388.4 | 25.53 | 0.01036 | 0.069 | 0.3663 | 3603 | 0 | -0.01341 |
| L_cw02_N400 | 0.02 | 44.39 | 297.4 | 19.07 | 0.02295 | 0.2552 | 0.3577 | 3605 | 1 | 0.03627 |
| L_cw02_N800 | 0.02 | 43.39 | 293.8 | 18.81 | 0.02338 | 0.2529 | 0.3617 | 3613 | 5 | 0.04227 |
| L_cw005_N400 | 0.005 | 11.54 | 178.6 | 10.49 | 0.06306 | 0.9565 | 0.3557 | 3603 | 0 | 0.05243 |
| L_S2_N400 | 0.001559 | 2.971 | 65.3 | 2.073 | 0.1152 | 3.569 | 0.2443 | 3603 | 0 | 0.05215 |
| L_S2_N400_teto0.05 | 0.001559 | 2.97 | 65.29 | 2.072 | 0.1152 | 3.57 | 0.2443 | 6453 | 0 | 0.05216 |
| L_S1_N400_pvi0.5 | 0.08 | 6.628 | 88.71 | 7.46 | 0.1186 | 0.08233 | 0.2463 | 753 | 0 | 0.04111 |

### Tabela E: fator de sal S0/Sk, patamar (critério) e inventário (referências registradas)

| Conjunto | malha (PVI) | fator_plato | fator_RH | desvio do patamar | fator_int | desvio literal (contra fator_RH) | desvio com x_dry medido (não preditivo) | desvio preditivo (razão de v_C) |
|---|---|---|---|---|---|---|---|---|
| S1 | 800 (0.35) | 1.721 | 1.716 | +0.31% | 2.072 | +20.75% | +0.78% | +0.18% |
| S1g | 800 (0.35) | 1.762 | 1.756 | +0.33% | 2.07 | +17.86% | +0.64% | +0.03% |
| so_cs | 800 (0.35) | 2.001 | 2.004 | -0.16% | 2.075 | +3.55% | +0.39% | +0.06% |
| so_cg1 | 800 (0.35) | 0.8604 | 0.8542 | +0.73% | 0.9965 | +16.67% | +0.57% | +0.08% |
| so_cg2 | 800 (0.35) | 0.8808 | 0.872 | +1.01% | 0.9982 | +14.47% | +1.15% | +5.30% |
| so_ce | 800 (0.35) | 0.9653 | 0.9472 | +1.91% | 0.8937 | -5.65% | +2.75% | +6.10% |
| S1 | 2000 (0.3) | 1.721 | 1.717 | +0.26% | 2.04 | +18.83% | +0.22% | -0.36% |
| S1g | 2000 (0.3) | 1.762 | 1.756 | +0.32% | 2.04 | +16.14% | +0.31% | -0.29% |
| so_cs | 2000 (0.3) | 1.999 | 1.998 | +0.02% | 2.042 | +2.17% | +0.06% | -0.16% |
| so_cg1 | 2000 (0.3) | 0.8612 | 0.8574 | +0.44% | 0.9983 | +16.43% | +0.36% | -0.32% |
| so_cg2 | 2000 (0.3) | 0.8814 | 0.8773 | +0.46% | 0.9984 | +13.80% | +0.28% | -0.21% |
| so_ce | 2000 (0.3) | 0.967 | 0.9487 | +1.93% | 0.9069 | -4.40% | +2.67% | +5.75% |

### Tabela F: skin_k a x_dry igual (400 células; interpolação entre amostras)

| x_dry | S0 (c_w 0,08) | c_w 0,02 | c_w 0,005 | dispersão só c_w | S1 (c_w 0,08) | S2 (c_w 0,00156) | S2/S1 − 1 |
|---|---|---|---|---|---|---|---|
| 0.5 | 22.3 | 29.84 | 32.61 | 46.2% | 17.75 | 31.46 | +77.3% |
| 1 | 38.68 | 43.88 | 45.8 | 18.4% | 30.69 | 39.96 | +30.2% |
| 1.25 | 45.28 | 49.68 | 51.7 | 14.2% | 35.88 | 42.75 | +19.2% |
| 1.5 | 52.85 | 54.97 | 54.51 | 4.0% | 40.43 | 46.92 | +16.1% |
| 2 | 64.09 | 63.64 | 66.04 | 3.8% | 48.15 | 53.83 | +11.8% |
| 2.5 | 73.8 | 70.75 | 75.86 | 7.2% | 54.58 | 59.62 | +9.2% |
| 3 | 82.87 | 79.63 | 83.4 | 4.7% | 60.04 | - | - |
| 4 | 98.08 | 94.24 | 100.9 | 7.0% | 68.99 | - | - |
| 5 | 110.9 | 108.6 | 114.9 | 5.8% | 77.34 | - | - |
| 6 | 122.2 | 120.3 | 128.2 | 6.6% | 84.7 | - | - |

Parcelas do skin_k a x_dry igual (`skin_sal` = termo β_a·Sa de R_dmg; restante = finos, dissolução e porosidade):

| x_dry | rodada | PVI | skin_k | parcela de sal | restante | ∫Sa | ∫Sf | ∫D |
|---|---|---|---|---|---|---|---|---|
| 1 | S0 | 0.0681 | 38.68 | 19.89 | 18.79 | 0.01861 | 0.1847 | 0.09823 |
| 1 | cw02 | 0.256 | 43.88 | 18.76 | 25.12 | 0.01992 | 0.7385 | 1.066 |
| 1 | cw005 | 0.972 | 45.8 | 17.17 | 28.63 | 0.01864 | 1.337 | 2.779 |
| 1 | S1 | 0.0807 | 30.69 | 9.927 | 20.77 | 0.01064 | 0.3061 | 0.209 |
| 1 | S2 | 3.57 | 39.96 | 9.031 | 30.93 | 0.01043 | 1.553 | 3.028 |
| 2 | S0 | 0.13 | 64.09 | 34.75 | 29.34 | 0.04015 | 0.3875 | 0.3285 |
| 2 | cw02 | 0.493 | 63.64 | 30.28 | 33.37 | 0.03912 | 1.205 | 2.35 |
| 2 | cw005 | 1.86 | 66.04 | 29.5 | 36.54 | 0.03687 | 1.478 | 2.918 |
| 2 | S1 | 0.158 | 48.15 | 17.84 | 30.31 | 0.02412 | 0.648 | 0.7115 |
| 2 | S2 | 6.89 | 53.83 | 15.58 | 38.25 | 0.02092 | 1.666 | 3.111 |

### Tabela G: elasticidades do skin_k, 1000 e 2000 células e extrapolação de Richardson (ordem assumida)

| Rodada | E(1000) | E(2000) | E_ext p = 0,37 | E_ext p = 0,45 | E_ext p = 0,56 | E(2000)/E_ext − 1 (p = 0,45) |
|---|---|---|---|---|---|---|
| so_cs | 0.649 | 0.6348 | 0.5866 | 0.5963 | 0.6051 | +6.5% |
| so_cg1 | -0.02505 | -0.02389 | -0.01994 | -0.02073 | -0.02145 | +15.2% |
| so_cg2 | -0.03279 | -0.03137 | -0.0265 | -0.02748 | -0.02837 | +14.1% |
| so_cw | 0.4228 | 0.4017 | 0.3295 | 0.344 | 0.3572 | +16.8% |
| so_ce | -0.08442 | -0.08476 | -0.08595 | -0.08571 | -0.0855 | -1.1% |

### Tabela I: atribuição da mudança de ln(q) por constante (parcelas um de cada vez a partir de S0) e interação

| Conjunto | malha (PVI) | grandeza | total | c_s, ω0 | c_g 0,0263 | c_w físico | c_e (ΔCa) | interação |
|---|---|---|---|---|---|---|---|---|
| S2 | 800 (0.35) | skin_k | -1.699 | -0.4535 | 0.04359 | -1.713 | - | 0.4244 |
| S2 | 800 (0.35) | skin_ap | -0.959 | -0.3417 | 0.02624 | -0.8704 | - | 0.2269 |
| S2 | 800 (0.35) | k_glob | 0.3959 | 0.1669 | -0.02578 | 0.4419 | - | -0.1871 |
| S3 | 800 (0.35) | skin_k | -1.49 | -0.4535 | 0.04359 | -1.713 | 0.2258 | 0.4073 |
| S3 | 800 (0.35) | skin_ap | -0.8328 | -0.3417 | 0.02624 | -0.8704 | 0.1505 | 0.2025 |
| S3 | 800 (0.35) | k_glob | 0.2417 | 0.1669 | -0.02578 | 0.4419 | -0.2394 | -0.1019 |
| S3 | 1000 (0.3) | skin_k | -1.421 | -0.4485 | 0.04522 | -1.665 | 0.2152 | 0.4325 |
| S3 | 1000 (0.3) | skin_ap | -0.6913 | -0.3241 | 0.07353 | -0.8166 | 0.1316 | 0.2442 |
| S3 | 1000 (0.3) | k_glob | 0.1234 | 0.1584 | -0.09839 | 0.4185 | -0.2185 | -0.1366 |
| S3 | 2000 (0.3) | skin_k | -1.373 | -0.4387 | 0.04314 | -1.582 | 0.2161 | 0.3883 |
| S3 | 2000 (0.3) | skin_ap | -0.6727 | -0.3172 | 0.07165 | -0.7835 | 0.1276 | 0.2287 |
| S3 | 2000 (0.3) | k_glob | 0.1138 | 0.1521 | -0.09817 | 0.4068 | -0.2174 | -0.1294 |
| S3A (sensibilidade) | 800 (0.35) | skin_k | -1.463 | -0.4535 | 0.04359 | -1.713 | 0.2458 | 0.4143 |
| S3A (sensibilidade) | 800 (0.35) | skin_ap | -0.8236 | -0.3417 | 0.02624 | -0.8704 | 0.1625 | 0.1998 |
| S3A (sensibilidade) | 800 (0.35) | k_glob | 0.2227 | 0.1669 | -0.02578 | 0.4419 | -0.2626 | -0.09774 |

Acréscimo do c_e físico sobre S2 (800 células, PVI 0,35) contra a parcela de c_e sozinho sobre S0: skin_k +0.2086 contra +0.2258; skin_ap +0.1262 contra +0.1505; k_glob -0.1541 contra -0.2394 (ln(S3/S2) e ln(so_ce/S0)).

### Tabela J: banda de fechamento em PVI 0,35 (800 células), centrada em S2 e em S3

| Centro | grandeza | valor central | mín | máx | meia largura em ln | parcela c_g | parcela c_w | parcela c_e | \|ln(S0/centro)\| | razão contra a banda |
|---|---|---|---|---|---|---|---|---|---|---|
| S2 | skin_k | 21.07 | 20.99 | 21.1 | 0.004454 | 7.555e-04 | 0.003698 | - | 1.699 | 381 |
| S2 | k_glob | 0.1755 | 0.1755 | 0.1757 | 0.001422 | 0.001112 | 3.104e-04 | - | 0.3959 | 278 |
| S2 | skin_ap | 4.196 | 4.187 | 4.277 | 0.02114 | 0.01904 | 0.002103 | - | 0.959 | 45.4 |
| S3 | skin_k | 25.96 | 25.72 | 26 | 0.01436 | 7.821e-04 | 0.004322 | 0.009253 | 1.49 | 104 |
| S3 | k_glob | 0.1504 | 0.1504 | 0.1514 | 0.007329 | 4.275e-04 | 3.972e-04 | 0.006504 | 0.2417 | 33 |
| S3 | skin_ap | 4.76 | 4.745 | 4.767 | 0.007161 | 0.001435 | 0.002493 | 0.003233 | 0.8328 | 116 |

### Tabela H: banda de fechamento do skin com a zona seca formada (rodadas longas, 400 células)

| PVI | grandeza | x_dry (S2) | S2 | mín | máx | meia largura em ln | \|ln(S0/S2)\| | razão contra a banda |
|---|---|---|---|---|---|---|---|---|
| 0.5 | skin_k | 0 | 21.86 | 21.75 | 21.89 | 0.005339 | 1.865 | 349 |
| 0.5 | k_glob | 0 | 0.1698 | 0.1698 | 0.17 | 0.001885 | 0.5925 | 314 |
| 1 | skin_k | 0.252 | 26.79 | 23.78 | 27.18 | 0.1262 | 2.002 | 15.9 |
| 1 | k_glob | 0.252 | 0.1563 | 0.1562 | 0.1572 | 0.006216 | 0.9928 | 160 |
| 2 | skin_k | 0.522 | 32.65 | 29.78 | 32.88 | 0.09399 | 2.115 | 22.5 |
| 2 | k_glob | 0.522 | 0.1443 | 0.1442 | 0.1452 | 0.006794 | 1.524 | 224 |
| 5 | skin_k | 1.43 | 45.56 | 42.26 | 47.64 | 0.07805 | 2.084 | 26.7 |
| 5 | k_glob | 1.43 | 0.1296 | 0.1287 | 0.1309 | 0.01034 | 2.306 | 223 |
| 10 | skin_k | 2.97 | 65.3 | 59.38 | 67.63 | 0.109 | 1.783 | 16.4 |
| 10 | k_glob | 2.97 | 0.1152 | 0.114 | 0.1182 | 0.03108 | 2.409 | 77.5 |

### Tabela K: rodadas repetidas com o Newton apertado (patch P3; salt_err e fines_err máximos sobre as amostras; rtol/atol; «-» = nível não rodado, «falhou» = Newton esgotado com dt < dt_min)

| Rodada | salt_err: padrão armazenado (1e-9/1e-11) | 1e-11/1e-13 | 1e-12/1e-13 | 1e-12/1e-12 | 1e-13/1e-13 | fines_err: padrão armazenado | 1e-11/1e-13 | 1e-12/1e-13 | 1e-12/1e-12 | 1e-13/1e-13 | iterações por solve: padrão → 1e-12/1e-12 | cortes (padrão / 1e-12/1e-12) | desvio relativo máx. de skin_k e de k_glob (1e-12/1e-12 contra o padrão) | x_dry (abs.) | perfis (norma ∞ relativa) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `A_S0_N500` | 1.222e-12 | 1.139e-15 | 1.366e-15 | 1.366e-15 | 1.366e-15 | 2.383e-13 | 3.553e-15 | 4.441e-16 | 4.441e-16 | 5.551e-16 | 18.66 → 19.01 | 0 / 0 | 2.939e-11; 2.056e-11 | 4.723e-12 | 1.241e-09 |
| `A_so_cs_N2000` | 2.106e-12 | 4.091e-15 | 4.091e-15 | 4.091e-15 | 4.091e-15 | 2.012e-13 | 4.441e-15 | 4.441e-16 | 4.441e-16 | 3.331e-16 | 18.36 → 18.71 | 0 / 0 | 1.780e-10; 2.740e-11 | 3.518e-11 | 5.989e-09 |
| `B_S0` | 1.924e-14 | - | 2.619e-15 | 2.619e-15 | 1.936e-15 | 9.159e-13 | - | 6.661e-16 | 6.661e-16 | 7.772e-16 | 13.61 → 13.97 | 0 / 0 | 1.411e-12; 2.153e-12 | 1.023e-12 | 1.265e-10 |
| `B_S1` | 1.545e-14 | - | 1.591e-15 | 1.591e-15 | 1.591e-15 | 4.896e-14 | - | 7.772e-16 | 7.772e-16 | 7.772e-16 | 8.55 → 8.82 | 0 / 0 | 1.691e-13; 7.313e-14 | 1.270e-13 | 1.630e-10 |
| `B_S3` | 2.467e-13 | 9.545e-15 | falhou | 1.477e-15 | falhou | 3.197e-14 | 1.332e-15 | falhou | 9.992e-16 | falhou | 8.23 → 8.88 | 0 / 0 | 9.986e-14; 7.612e-14 | 4.857e-16 | 1.663e-10 |
| `B_so_ceA` | 3.314e-14 | 2.391e-15 | 1.936e-15 | 1.936e-15 | 1.822e-15 | 1.021e-12 | 1.088e-14 | 6.661e-16 | 6.661e-16 | 8.882e-16 | 13.96 → 14.32 | 1 / 1 | 2.461e-12; 2.522e-12 | 2.077e-11 | 2.689e-10 |
| `L_S0_N400` | 1.413e-12 | 5.090e-14 | 2.391e-15 | 2.391e-15 | 2.277e-15 | 4.778e-13 | 1.066e-14 | 1.110e-15 | 1.110e-15 | 8.882e-16 | 4.27 → 4.60 | 0 / 0 | 5.681e-12; 2.592e-12 | 2.135e-10 | 2.444e-09 |
| `L_S2_N400` | 2.190e-13 | 9.432e-15 | 3.864e-15 | 9.432e-15 | 1.364e-15 | 5.240e-14 | 1.110e-15 | 6.661e-16 | 1.221e-15 | 6.661e-16 | 2.74 → 2.93 | 0 / 0 | 8.718e-12; 1.463e-12 | 1.799e-12 | 1.845e-10 |


### 6.9 Figuras

- `figuras/fig1_skin_kglob_por_conjunto.png`: skin_k e k_glob contra PVI, 800 células, com o histórico v3 armazenado (r3: S3 e S3A).
- `figuras/fig2_perfis_Sa_pvi035.png`: Sa e S_l em PVI 0,35 por conjunto, com Sa_prev da RH.
- `figuras/fig3_frente_seca_longas.png`: x_dry(PVI) nas rodadas de 400 células e a equivalência de tempo S2 × S1.
- `figuras/fig4_S2_longa_patamar.png`: Sa e S_l de S2 em PVI 10, com a RH, o teto fechado e o D1 do PHREEQC.
- `figuras/fig5_elasticidades.png`: elasticidades de skin_k, skin_ap e k_glob em 800, 1000 e 2000 células.
- `figuras/fig6_skin_x_dry_c_w.png`: skin_k contra x_dry (esquerda; cheio: constantes de S0 com c_w 0,08; 0,02; 0,005; tracejado: S1 e S2) e contra PVI (direita).
- `figuras/fig9_skin_parcelas_x_dry_igual.png`: parcela de sal e restante do skin_k a x_dry = 1 e 2 por rodada longa.
- `figuras/fig7_serie_malha.png`: skin_k e k_glob contra a malha (S0, S1, S1g, S3).
- `figuras/fig8_banda_skin.png`: skin_k e k_glob em PVI 0,35 para S0, S1, S1g, a família S2, a família S3 (banda de fechamento) e S3A.
- `figuras/fig10_atribuicao_skin_S2_S3.png` (r3): atribuição de ln(skin_k) por constante (c_s e ω0, c_g, c_w, c_e, interação) para S2, S3 (800, 1000, 2000 células) e S3A.
- `figuras/fig11_perfis_D_Sf_kappa_S2_S3.png` (r3): D, Sf e κ em PVI 0,35 para S2, S3 e S3A.

Fundo branco, rótulos em inglês, 200 dpi.

![skin](figuras/fig1_skin_kglob_por_conjunto.png)
![frente seca](figuras/fig3_frente_seca_longas.png)
![S2 longa](figuras/fig4_S2_longa_patamar.png)
![elasticidades](figuras/fig5_elasticidades.png)
![skin a x_dry igual](figuras/fig6_skin_x_dry_c_w.png)
![parcelas do skin](figuras/fig9_skin_parcelas_x_dry_igual.png)
![atribuição por constante](figuras/fig10_atribuicao_skin_S2_S3.png)
![dissolução, finos e κ](figuras/fig11_perfis_D_Sf_kappa_S2_S3.png)

## 7. Veredito

Gerado de `resultados/veredito.json` por `compara.py` (as notas de cada linha estão em `resultados/veredito.md`). "registrado" = valor gravado sem critério de aprovação na matriz. Classes: D discretização, M modelo ou código, C calibração, E estrutural, none = sem classe.

| Métrica | Conjunto | Malha | Valor | Referência | Critério | Passou | Classe |
|---|---|---|---|---|---|---|---|
| `reproducao_historico_v3_S0_800` | S0 | 800 | 0 | 0 | max \|skin_k(nova) - skin_k(v3_historico.csv)\| <= 1e-10 (18 amostras, PVI 0.02 a 0.35) | sim | none [ferramenta] |
| `reproducao_serie_malha_S0_N500` | S0 | 500 | 0 | 0 | max \|skin_k\|, \|k_glob\| contra 00_mapas/existentes/v3_confere_conv_study_N*.json <= 1e-9 | sim | none [ferramenta] |
| `reproducao_serie_malha_S0_N1000` | S0 | 1000 | 0 | 0 | max \|skin_k\|, \|k_glob\| contra 00_mapas/existentes/v3_confere_conv_study_N*.json <= 1e-9 | sim | none [ferramenta] |
| `reproducao_serie_malha_S0_N2000` | S0 | 2000 | 0 | 0 | max \|skin_k\|, \|k_glob\| contra 00_mapas/existentes/v3_confere_conv_study_N*.json <= 1e-9 | sim | none [ferramenta] |
| `rodadas_compartilhadas_V10` | - | - | 0 | 0 | max \|dif\| de Sa, S_l, Y, A, phi contra V10 (b_*_N800, a_*_N500/1000/2000) <= 1e-9 | sim | none [ferramenta] |
| `fator_sal_plato_N800` | S1 | 800 | 1.721 | 1.716 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N800` | S1 | 800 | 2.072 | 1.716 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | S1 | 800 | 2.072 | 2.056 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | S1 | 800 | 2.072 | 2.068 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N800` | S1g | 800 | 1.762 | 1.756 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N800` | S1g | 800 | 2.07 | 1.756 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | S1g | 800 | 2.07 | 2.057 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | S1g | 800 | 2.07 | 2.069 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N800` | so_cs | 800 | 2.001 | 2.004 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N800` | so_cs | 800 | 2.075 | 2.004 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | so_cs | 800 | 2.075 | 2.067 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | so_cs | 800 | 2.075 | 2.074 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N800` | so_cg1 | 800 | 0.8604 | 0.8542 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N800` | so_cg1 | 800 | 0.9965 | 0.8542 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | so_cg1 | 800 | 0.9965 | 0.9908 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | so_cg1 | 800 | 0.9965 | 0.9957 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N800` | so_cg2 | 800 | 0.8808 | 0.872 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N800` | so_cg2 | 800 | 0.9982 | 0.872 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | so_cg2 | 800 | 0.9982 | 0.9868 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | so_cg2 | 800 | 0.9982 | 0.9479 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N800` | so_ce | 800 | 0.9653 | 0.9472 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N800` | so_ce | 800 | 0.8937 | 0.9472 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | so_ce | 800 | 0.8937 | 0.8698 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | so_ce | 800 | 0.8937 | 0.8423 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N800` | so_ceA (sensibilidade) | 800 | 0.9628 | 0.9439 | registrado | registrado | none |
| `fator_sal_integral_literal_N800` | so_ceA (sensibilidade) | 800 | 0.8853 | 0.9439 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N800` | so_ceA (sensibilidade) | 800 | 0.8853 | 0.8602 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N800` | so_ceA (sensibilidade) | 800 | 0.8853 | 0.832 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N2000` | S1 | 2000 | 1.721 | 1.717 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N2000` | S1 | 2000 | 2.04 | 1.717 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N2000` | S1 | 2000 | 2.04 | 2.035 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N2000` | S1 | 2000 | 2.04 | 2.047 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N2000` | S1g | 2000 | 1.762 | 1.756 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N2000` | S1g | 2000 | 2.04 | 1.756 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N2000` | S1g | 2000 | 2.04 | 2.034 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N2000` | S1g | 2000 | 2.04 | 2.046 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N2000` | so_cs | 2000 | 1.999 | 1.998 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N2000` | so_cs | 2000 | 2.042 | 1.998 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N2000` | so_cs | 2000 | 2.042 | 2.041 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N2000` | so_cs | 2000 | 2.042 | 2.045 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N2000` | so_cg1 | 2000 | 0.8612 | 0.8574 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N2000` | so_cg1 | 2000 | 0.9983 | 0.8574 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N2000` | so_cg1 | 2000 | 0.9983 | 0.9947 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N2000` | so_cg1 | 2000 | 0.9983 | 1.001 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N2000` | so_cg2 | 2000 | 0.8814 | 0.8773 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N2000` | so_cg2 | 2000 | 0.9984 | 0.8773 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N2000` | so_cg2 | 2000 | 0.9984 | 0.9956 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N2000` | so_cg2 | 2000 | 0.9984 | 1.001 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N2000` | so_ce | 2000 | 0.967 | 0.9487 | \|fator_plato/fator_RH - 1\| <= 3 % | sim | none |
| `fator_sal_integral_literal_N2000` | so_ce | 2000 | 0.9069 | 0.9487 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N2000` | so_ce | 2000 | 0.9069 | 0.8833 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N2000` | so_ce | 2000 | 0.9069 | 0.8576 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N1000` | S1 | 1000 | 1.72 | 1.714 | registrado | registrado | none |
| `fator_sal_integral_literal_N1000` | S1 | 1000 | 2.061 | 1.714 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N1000` | S1 | 1000 | 2.061 | 2.061 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N1000` | S1 | 1000 | 2.061 | 2.069 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N1000` | S1g | 1000 | 1.761 | 1.755 | registrado | registrado | none |
| `fator_sal_integral_literal_N1000` | S1g | 1000 | 2.063 | 1.755 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N1000` | S1g | 1000 | 2.063 | 2.06 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N1000` | S1g | 1000 | 2.063 | 2.069 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N1000` | so_cs | 1000 | 2 | 2.005 | registrado | registrado | none |
| `fator_sal_integral_literal_N1000` | so_cs | 1000 | 2.066 | 2.005 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N1000` | so_cs | 1000 | 2.066 | 2.067 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N1000` | so_cs | 1000 | 2.066 | 2.068 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N1000` | so_cg1 | 1000 | 0.8599 | 0.8595 | registrado | registrado | none |
| `fator_sal_integral_literal_N1000` | so_cg1 | 1000 | 0.9967 | 0.8595 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N1000` | so_cg1 | 1000 | 0.9967 | 0.9956 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N1000` | so_cg1 | 1000 | 0.9967 | 1.001 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N1000` | so_cg2 | 1000 | 0.8804 | 0.8801 | registrado | registrado | none |
| `fator_sal_integral_literal_N1000` | so_cg2 | 1000 | 0.9971 | 0.8801 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N1000` | so_cg2 | 1000 | 0.9971 | 0.997 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N1000` | so_cg2 | 1000 | 0.9971 | 1.001 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `fator_sal_plato_N1000` | so_ce | 1000 | 0.9673 | 0.9522 | registrado | registrado | none |
| `fator_sal_integral_literal_N1000` | so_ce | 1000 | 0.9051 | 0.9522 | registrado: \|fator_int/fator_RH - 1\| (leitura literal da matriz; a RH do sal preve o patamar) | registrado | none |
| `fator_sal_integral_xdry_medido_N1000` | so_ce | 1000 | 0.9051 | 0.8816 | registrado (consistencia, NAO preditivo): fator_int contra fator_RH x x_dry(S0)/x_dry(Sk) medido | registrado | none |
| `fator_sal_integral_pred_vC_N1000` | so_ce | 1000 | 0.9051 | 0.8606 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado | none |
| `plato_S2_contra_RH_sal` | S2 | 400 | 0.01068 | 0.0106 | \|plateau/(T_a - F_a/v_dry) - 1\| <= 3 %, estado a frente medido (dk4) no intervalo de secagem da janela | sim | none |
| `plato_S2_sobre_teto_fechado` | S2 | 400 | 0.005664 | 0 | registrado (previsto < 6 %): plateau/(phi0 s_wr omega_0 (1 - c_g)) - 1 | registrado | none |
| `S_l_a_frente_S2_sobre_s_wr` | S2 | 400 | 0.05907 | 0 | registrado: S_l,a/s_wr - 1 (media no intervalo), 1 - f medio | registrado | none |
| `v_dry_S2_faixa_V09` | S2 | 400 | 0.01006 | [0.009551; 0.01022] | registrado: v_dry na faixa [v_b, v_a] de V09 (salmoura residual, omega_r = omega_0 (1 - c_g)) | registrado | none |
| `razao_velocidades_S2_S1` | S2/S1 | 400 | 0.02238 | 0.02198 | \|v_dry(S2)/v_dry(S1) / (v_C(S2)/v_C(S1)) - 1\| <= 5 % | sim | none |
| `equivalencia_tempo_x_dry` | S2/S1 | 400 | 0.1406 | 0.25 | max \|x_dry(t; S2) - x_dry(r t; S1)\| <= 1 celula (dx = 0.25) em 0 <= x_dry <= 3, r = v_C(S2)/v_C(S1) | sim | none |
| `razao_velocidades_S2_S1_regra_primeiro` | S2/S1 | 400 | 0.02238 | 0.02199 | registrado: S1 com a regra 'primeiro' (V10) no estado a frente; S2 com dk4 | registrado | none |
| `razao_velocidades_S2_S1_malha_mista` | S2/S1 | 400/800 | 0.02284 | 0.02231 | registrado: S1 de 800 celulas (B_S1) contra S2 de 400 | registrado | none |
| `equivalencia_tempo_x_dry_cw` | cw02 | 400 | 0.1331 | 0.25 | registrado: x_dry(t; c_w) contra x_dry(r t; S0), r = v_C(c_w)/v_C(S0) | registrado | none |
| `equivalencia_tempo_x_dry_cw` | cw005 | 400 | 0.1302 | 0.25 | registrado: x_dry(t; c_w) contra x_dry(r t; S0), r = v_C(c_w)/v_C(S0) | registrado | none |
| `pvi_para_x_dry_1` | B_S0 | 800 | 0.06787 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | B_S1 | 800 | 0.08039 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | B_S2 | 800 | - | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | B_S3 | 800 | - | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | L_S0_N400 | 400 | 0.069 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | L_S1_N400_pvi0.5 | 400 | 0.08233 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | L_cw02_N400 | 400 | 0.2552 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | L_cw005_N400 | 400 | 0.9565 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_para_x_dry_1` | L_S2_N400 | 400 | 3.569 | - | registrado (S0 ~0.07; S2 previsto ~3-4) | registrado | none |
| `pvi_x_dry_1_razao_S2_S1` | S2/S1 | 400 | 43.34 | 50 | registrado (esperado ~50) | registrado | none |
| `chegada_CO2_pvi` | B_S0 | 800 | 0.3703 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S1 | 800 | 0.2483 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S1g | 800 | 0.2697 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S2 | 800 | 0.2463 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S2cwhi | 800 | 0.2463 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S2cwlo | 800 | 0.2463 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S2g | 800 | 0.2657 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3 | 800 | 0.245 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3A | 800 | 0.2443 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3cemax | 800 | 0.245 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3cemin | 800 | 0.245 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3cwhi | 800 | 0.245 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3cwlo | 800 | 0.2443 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_S3g | 800 | 0.2637 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_so_ce | 800 | 0.3643 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_so_ceA | 800 | 0.3643 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_so_cg1 | 800 | 0.2483 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_so_cg2 | 800 | 0.2697 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_so_cs | 800 | 0.3703 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | B_so_cw | 800 | 0.359 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_S0_N400 | 400 | 0.3663 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_S2_N400 | 400 | 0.2443 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_S2_N400_teto0.05 | 400 | 0.2443 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_S2cwhi_N400 | 400 | 0.2443 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_S2cwlo_N400 | 400 | 0.2443 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_S2g_N400 | 400 | 0.2637 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_cw005_N400 | 400 | 0.3557 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_cw02_N400 | 400 | 0.3577 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `chegada_CO2_pvi` | L_cw02_N800 | 800 | 0.3617 | - | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S0 | 800 | [115.2; 10.95; 0.1181; 0.01471] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S1 | 800 | [73.24; 7.682; 0.136; 0.02258] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S1g | 800 | [73.28; 7.734; 0.1356; 0.02269] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | so_cs | 800 | [73.19; 7.779; 0.1396; 0.02316] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | so_cg1 | 800 | [120.3; 11.24; 0.1151; 0.0136] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | so_cg2 | 800 | [119.5; 11.24; 0.115; 0.01378] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | so_cw | 800 | [20.77; 4.585; 0.1838; 0.1429] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | so_ce | 800 | [144.4; 12.73; 0.09298; 0.01055] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S2 | 800 | [21.07; 4.196; 0.1755; 0.1421] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S2g | 800 | [21.05; 4.277; 0.1757; 0.1422] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S2cwlo | 800 | [20.99; 4.187; 0.1756; 0.1422] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S2cwhi | 800 | [21.1; 4.2; 0.1755; 0.1421] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3 | 800 | [25.96; 4.76; 0.1504; 0.1169] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3g | 800 | [25.98; 4.767; 0.1504; 0.1168] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3cwlo | 800 | [25.84; 4.748; 0.1505; 0.117] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3cwhi | 800 | [26; 4.765; 0.1504; 0.1168] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3cemin | 800 | [25.96; 4.761; 0.1504; 0.1168] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3cemax | 800 | [25.72; 4.745; 0.1514; 0.1179] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3A (sensibilidade) | 800 | [26.67; 4.805; 0.1476; 0.114] | - | registrado | registrado | none |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | so_ceA (sensibilidade) | 800 | [147.3; 12.88; 0.09085; 0.01023] | - | registrado | registrado | none |
| `elasticidade_skin_k_1000_vs_2000` | so_cs | 1000/2000 | 0.6348 | 0.649 | \|E(2000)/E(1000) - 1\| <= 5 % | sim | none |
| `elasticidade_skin_ap_1000_vs_2000` | so_cs | 1000/2000 | 0.459 | 0.469 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_k_glob_1000_vs_2000` | so_cs | 1000/2000 | -0.22 | -0.2293 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_skin_k_1000_vs_2000` | so_cg1 | 1000/2000 | -0.02389 | -0.02505 | \|E(2000)/E(1000) - 1\| <= 5 % | sim | none |
| `elasticidade_skin_ap_1000_vs_2000` | so_cg1 | 1000/2000 | -0.03969 | -0.04072 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_k_glob_1000_vs_2000` | so_cg1 | 1000/2000 | 0.05437 | 0.05449 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_skin_k_1000_vs_2000` | so_cg2 | 1000/2000 | -0.03137 | -0.03279 | \|E(2000)/E(1000) - 1\| <= 5 % | sim | none |
| `elasticidade_skin_ap_1000_vs_2000` | so_cg2 | 1000/2000 | -0.06219 | -0.06349 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_k_glob_1000_vs_2000` | so_cg2 | 1000/2000 | 0.08424 | 0.08435 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_skin_k_1000_vs_2000` | so_cw | 1000/2000 | 0.4017 | 0.4228 | \|E(2000)/E(1000) - 1\| <= 5 % | sim | none |
| `elasticidade_skin_ap_1000_vs_2000` | so_cw | 1000/2000 | 0.199 | 0.2073 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_k_glob_1000_vs_2000` | so_cw | 1000/2000 | -0.1033 | -0.1063 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_skin_k_1000_vs_2000` | so_ce | 1000/2000 | -0.08476 | -0.08442 | \|E(2000)/E(1000) - 1\| <= 5 % | sim | none |
| `elasticidade_skin_ap_1000_vs_2000` | so_ce | 1000/2000 | -0.05007 | -0.05164 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_k_glob_1000_vs_2000` | so_ce | 1000/2000 | 0.08529 | 0.08571 | registrado (o criterio e o do skin_k) | registrado | none |
| `elasticidade_skin_k_richardson` | so_cs | 1000/2000 | [0.5866; 0.5963; 0.6051] | 0.6348 | registrado: E(2000) + (E(2000) - E(1000))/(2^p - 1), p = 0.37; 0.45; 0.56 (ordens observadas do skin; ordem da elasticidade nao medida) | registrado | none |
| `elasticidade_skin_k_richardson` | so_cg1 | 1000/2000 | [-0.01994; -0.02073; -0.02145] | -0.02389 | registrado: E(2000) + (E(2000) - E(1000))/(2^p - 1), p = 0.37; 0.45; 0.56 (ordens observadas do skin; ordem da elasticidade nao medida) | registrado | none |
| `elasticidade_skin_k_richardson` | so_cg2 | 1000/2000 | [-0.0265; -0.02748; -0.02837] | -0.03137 | registrado: E(2000) + (E(2000) - E(1000))/(2^p - 1), p = 0.37; 0.45; 0.56 (ordens observadas do skin; ordem da elasticidade nao medida) | registrado | none |
| `elasticidade_skin_k_richardson` | so_cw | 1000/2000 | [0.3295; 0.344; 0.3572] | 0.4017 | registrado: E(2000) + (E(2000) - E(1000))/(2^p - 1), p = 0.37; 0.45; 0.56 (ordens observadas do skin; ordem da elasticidade nao medida) | registrado | none |
| `elasticidade_skin_k_richardson` | so_ce | 1000/2000 | [-0.08595; -0.08571; -0.0855] | -0.08476 | registrado: E(2000) + (E(2000) - E(1000))/(2^p - 1), p = 0.37; 0.45; 0.56 (ordens observadas do skin; ordem da elasticidade nao medida) | registrado | none |
| `interacao_ln_skin_k` | S2 | 800 | 0.4244 | - | registrado: ln(skin(S2)/skin(S0)) - soma_k ln(skin(so_k)/skin(S0)), k = cs, cg1, cw | registrado | none |
| `atribuicao_ln_skin_k_S3_N800` | S3 | 800 | [-1.49; -0.4535; 0.04359; -1.713; 0.2258; 0.4073] | - | registrado: [ln(skin(S3)/skin(S0)); parcelas um de cada vez cs, cg1, cw, ce; interacao], PVI 0.35 | registrado | none |
| `atribuicao_ln_skin_k_S3_N1000` | S3 | 1000 | [-1.421; -0.4485; 0.04522; -1.665; 0.2152; 0.4325] | - | registrado: [ln(skin(S3)/skin(S0)); parcelas um de cada vez cs, cg1, cw, ce; interacao], PVI 0.3 | registrado | none |
| `atribuicao_ln_skin_k_S3_N2000` | S3 | 2000 | [-1.373; -0.4387; 0.04314; -1.582; 0.2161; 0.3883] | - | registrado: [ln(skin(S3)/skin(S0)); parcelas um de cada vez cs, cg1, cw, ce; interacao], PVI 0.3 | registrado | none |
| `atribuicao_ln_skin_k_S3A_N800` | S3A (sensibilidade) | 800 | [-1.463; -0.4535; 0.04359; -1.713; 0.2458; 0.4143] | - | registrado: [ln(skin(S3A)/skin(S0)); parcelas um de cada vez cs, cg1, cw, ce; interacao], PVI 0.35 | registrado | none |
| `incremento_c_e_S2_para_S3` | S3/S2 | 800 | [0.2086; 0.2258] | - | registrado: ln(skin(S3)/skin(S2)) (c_e fisico sobre S2) contra ln(skin(so_ce)/skin(S0)) (c_e sobre S0), skin_k | registrado | none |
| `banda_skin_k_pvi0.35` | S2 | 800 | [20.99; 21.1] | 21.07 | registrado: {S2, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq}; tolerancia = meia largura em ln (soma c_g + c_w) | registrado | none |
| `declarado_vs_calibrado_skin_k` | S0/S2 | 800 | 1.699 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => erro de calibracao (classe C) do S0 | registrado | C |
| `banda_k_glob_pvi0.35` | S2 | 800 | [0.1755; 0.1757] | 0.1755 | registrado: {S2, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq}; tolerancia = meia largura em ln (soma c_g + c_w) | registrado | none |
| `declarado_vs_calibrado_k_glob` | S0/S2 | 800 | -0.3959 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => erro de calibracao (classe C) do S0 | registrado | C |
| `banda_skin_ap_pvi0.35` | S2 | 800 | [4.187; 4.277] | 4.196 | registrado: {S2, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq}; tolerancia = meia largura em ln (soma c_g + c_w) | registrado | none |
| `declarado_vs_calibrado_skin_ap` | S0/S2 | 800 | 0.959 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => erro de calibracao (classe C) do S0 | registrado | C |
| `parcela_sal_skin_S0_sobre_S1_com_KC` | S0/S1 | 800 | 2.188 | 2 | registrado: parcela de sal incluindo o efeito da halita na porosidade de Kozeny-Carman (variante da definicao) | registrado | none |
| `parcela_sal_skin_S0_sobre_S1` | S0/S1 | 800 | 2.182 | 2 | registrado (esperado ~2): skin_sal = skin_k - skin_k sem beta_a Sa em R_dmg | registrado | none |
| `fator_desagregacao_intD_S3_sobre_S3A` | S3/S3A | 800 | 23.94 | 23.81 | registrado (hipotese de modelo, DECISAO_AUTOR_gamma_diss.md item 3): int D(S3)/int D(S3A) contra 1/gamma_diss = 23.81; fora do alcance do PHREEQC | registrado | E |
| `estado_rocha_x5_pvi0.35 [D, Sf, phi, kappa]` | S3 | 800 | [0.002834; 0.01292; 0.2899; 0.1176] | - | registrado: perfis na celula mais proxima de x = 5 (dissolucao, finos retidos, porosidade, kappa); phi = phi0 + D - Sf (S3 perde porosidade liquida) | registrado | none |
| `banda_skin_k_S3_pvi0.35` | S3 | 800 | [25.72; 26] | 25.96 | registrado: {S3, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq, c_e nos extremos de banda_c_e}; tolerancia = meia largura em ln (soma c_g + c_w + c_e) | registrado | none |
| `declarado_vs_calibrado_skin_k_S3` | S0/S3 | 800 | 1.49 | 0 | registrado: \|ln(S0/S3)\| > meia largura da banda de S3 => erro de calibracao (classe C) do S0 | registrado | C |
| `S3_contra_banda_S2_skin_k` | S3/S2 | 800 | 0.2086 | 0 | registrado: \|ln(S3/S2)\| contra a meia largura da banda de S2 (c_g + c_w); mostra se o c_e fisico (gamma_diss 0.042) pesa mais que a incerteza de c_g e c_w | registrado | none |
| `banda_k_glob_S3_pvi0.35` | S3 | 800 | [0.1504; 0.1514] | 0.1504 | registrado: {S3, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq, c_e nos extremos de banda_c_e}; tolerancia = meia largura em ln (soma c_g + c_w + c_e) | registrado | none |
| `declarado_vs_calibrado_k_glob_S3` | S0/S3 | 800 | -0.2417 | 0 | registrado: \|ln(S0/S3)\| > meia largura da banda de S3 => erro de calibracao (classe C) do S0 | registrado | C |
| `S3_contra_banda_S2_k_glob` | S3/S2 | 800 | -0.1541 | 0 | registrado: \|ln(S3/S2)\| contra a meia largura da banda de S2 (c_g + c_w); mostra se o c_e fisico (gamma_diss 0.042) pesa mais que a incerteza de c_g e c_w | registrado | none |
| `banda_skin_ap_S3_pvi0.35` | S3 | 800 | [4.745; 4.767] | 4.76 | registrado: {S3, c_g 0.0488, c_w 0.94 c_w,ef, c_w 1.06 c_w,aq, c_e nos extremos de banda_c_e}; tolerancia = meia largura em ln (soma c_g + c_w + c_e) | registrado | none |
| `declarado_vs_calibrado_skin_ap_S3` | S0/S3 | 800 | 0.8328 | 0 | registrado: \|ln(S0/S3)\| > meia largura da banda de S3 => erro de calibracao (classe C) do S0 | registrado | C |
| `S3_contra_banda_S2_skin_ap` | S3/S2 | 800 | 0.1262 | 0 | registrado: \|ln(S3/S2)\| contra a meia largura da banda de S2 (c_g + c_w); mostra se o c_e fisico (gamma_diss 0.042) pesa mais que a incerteza de c_g e c_w | registrado | none |
| `banda_skin_k_longa_pvi0.5` | S2 | 400 | [21.75; 21.89] | 21.86 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_skin_k_longa_pvi0.5` | S0/S2 | 400 | 1.865 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_k_glob_longa_pvi0.5` | S2 | 400 | [0.1698; 0.17] | 0.1698 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_k_glob_longa_pvi0.5` | S0/S2 | 400 | -0.5925 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_skin_k_longa_pvi1` | S2 | 400 | [23.78; 27.18] | 26.79 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_skin_k_longa_pvi1` | S0/S2 | 400 | 2.002 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_k_glob_longa_pvi1` | S2 | 400 | [0.1562; 0.1572] | 0.1563 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_k_glob_longa_pvi1` | S0/S2 | 400 | -0.9928 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_skin_k_longa_pvi2` | S2 | 400 | [29.78; 32.88] | 32.65 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_skin_k_longa_pvi2` | S0/S2 | 400 | 2.115 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_k_glob_longa_pvi2` | S2 | 400 | [0.1442; 0.1452] | 0.1443 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_k_glob_longa_pvi2` | S0/S2 | 400 | -1.524 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_skin_k_longa_pvi5` | S2 | 400 | [42.26; 47.64] | 45.56 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_skin_k_longa_pvi5` | S0/S2 | 400 | 2.084 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_k_glob_longa_pvi5` | S2 | 400 | [0.1287; 0.1309] | 0.1296 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_k_glob_longa_pvi5` | S0/S2 | 400 | -2.306 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_skin_k_longa_pvi10` | S2 | 400 | [59.38; 67.63] | 65.3 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_skin_k_longa_pvi10` | S0/S2 | 400 | 1.783 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `banda_k_glob_longa_pvi10` | S2 | 400 | [0.114; 0.1182] | 0.1152 | registrado: mesma banda do PVI 0,35 (c_g 0.0488; c_w 0.94 c_w,ef a 1.06 c_w,aq), nas rodadas longas de 400 celulas | registrado | none |
| `declarado_vs_calibrado_k_glob_longa_pvi10` | S0/S2 | 400 | -2.409 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `skin_k_x_dry_0.5_so_c_w` | S0, cw02, cw005 | 400 | 0.4621 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_0.5_S2_sobre_S1` | S1, S2 | 400 | 0.7727 | - | registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156) | registrado | none |
| `skin_k_x_dry_1_so_c_w` | S0, cw02, cw005 | 400 | 0.1841 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_1_S2_sobre_S1` | S1, S2 | 400 | 0.302 | - | registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156) | registrado | none |
| `skin_k_x_dry_1.25_so_c_w` | S0, cw02, cw005 | 400 | 0.1418 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_1.25_S2_sobre_S1` | S1, S2 | 400 | 0.1916 | - | registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156) | registrado | none |
| `skin_k_x_dry_1.5_so_c_w` | S0, cw02, cw005 | 400 | 0.03996 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_1.5_S2_sobre_S1` | S1, S2 | 400 | 0.1606 | - | registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156) | registrado | none |
| `skin_k_x_dry_2_so_c_w` | S0, cw02, cw005 | 400 | 0.03767 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_2_S2_sobre_S1` | S1, S2 | 400 | 0.118 | - | registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156) | registrado | none |
| `skin_k_x_dry_2.5_so_c_w` | S0, cw02, cw005 | 400 | 0.07217 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_2.5_S2_sobre_S1` | S1, S2 | 400 | 0.09233 | - | registrado (nao e criterio): skin_k(S2)/skin_k(S1) - 1 com a mesma zona seca; S1 e S2 so diferem em c_w (0.08; 0.00156) | registrado | none |
| `skin_k_x_dry_3_so_c_w` | S0, cw02, cw005 | 400 | 0.04734 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_4_so_c_w` | S0, cw02, cw005 | 400 | 0.07027 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_5_so_c_w` | S0, cw02, cw005 | 400 | 0.05804 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_k_x_dry_6_so_c_w` | S0, cw02, cw005 | 400 | 0.06591 | - | registrado (nao e criterio): dispersao max/min - 1 do skin_k com a mesma zona seca; so c_w varia (c_w 0.08; 0.02; 0.005) | registrado | none |
| `skin_x_dry_1_decomposicao_so_c_w` | S0, cw02, cw005 | 400 | [0.1841; 0.1582; 0.5234] | - | registrado: dispersao max/min - 1 de [skin_k, parcela de sal, restante] com a mesma zona seca | registrado | none |
| `skin_x_dry_1_decomposicao_S1_S2` | S1, S2 | 400 | [0.302; 0.0992; 0.4894] | - | registrado: dispersao max/min - 1 de [skin_k, parcela de sal, restante] com a mesma zona seca | registrado | none |
| `skin_x_dry_2_decomposicao_so_c_w` | S0, cw02, cw005 | 400 | [0.03767; 0.1778; 0.2453] | - | registrado: dispersao max/min - 1 de [skin_k, parcela de sal, restante] com a mesma zona seca | registrado | none |
| `skin_x_dry_2_decomposicao_S1_S2` | S1, S2 | 400 | [0.118; 0.1453; 0.2621] | - | registrado: dispersao max/min - 1 de [skin_k, parcela de sal, restante] com a mesma zona seca | registrado | none |
| `skin_x_dry_igual_malha_cw02_800_sobre_400` | cw02 | 400/800 | [-0.03351; -0.02375; -0.02046; -0.01724] | - | registrado: skin_k(800)/skin_k(400) - 1 a x_dry = 0.5; 1; 1.5; 2 | registrado | none |
| `refino_teto_dt_S2_x_dry_pvi10` | S2 | 400 | -4.379e-04 | 0 | \|valor(teto 0.05)/valor(teto 0.1) - 1\| <= 1 % em PVI 10 | sim | none |
| `refino_teto_dt_S2_skin_k_pvi10` | S2 | 400 | -1.515e-04 | 0 | \|valor(teto 0.05)/valor(teto 0.1) - 1\| <= 1 % em PVI 10 | sim | none |
| `refino_malha_cw02_400_800_pvi10` | cw02 | 400/800 | [-0.02247; -0.0119] | 0 | registrado: [x_dry, skin_k] 800/400 - 1 em PVI 10 | registrado | none |
| `ordem_malha_skin_k_500_1000_2000` | S0 | 500-2000 | 0.4495 | 0.45 | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_k_glob_500_1000_2000` | S0 | 500-2000 | -0.05687 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_sem_sal_500_1000_2000` | S0 | 500-2000 | 0.3702 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_k_500_1000_2000` | S1 | 500-2000 | 0.3707 | 0.45 | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_k_glob_500_1000_2000` | S1 | 500-2000 | -2.796 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_sem_sal_500_1000_2000` | S1 | 500-2000 | 0.3387 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_k_500_1000_2000` | S1g | 500-2000 | 0.5595 | 0.45 | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_k_glob_500_1000_2000` | S1g | 500-2000 | -0.706 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_sem_sal_500_1000_2000` | S1g | 500-2000 | 0.4552 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_k_500_1000_2000` | S3 | 500-2000 | -3.597 | 0.45 | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_k_glob_500_1000_2000` | S3 | 500-2000 | -0.02752 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `ordem_malha_skin_sem_sal_500_1000_2000` | S3 | 500-2000 | 0.3629 | - | registrado (S0 armazenado: p ~0.45 para o skin; skin_sem_sal = skin_k sem o termo beta_a Sa) | registrado | none |
| `salt_err_max_todas` | - | - | 2.106e-12 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model), Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11) | **não** | S [solver] |
| `fines_err_max_todas` | - | - | 1.021e-12 | 0 | \|fines_err\| <= 1e-12 em todas as amostras de todas as rodadas, Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11) | **não** | S [solver] |
| `salt_err_max_Newton_apertado` | - | - | 9.432e-15 | 0 | \|salt_err\| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3) | sim | none [solver] |
| `fines_err_max_Newton_apertado` | - | - | 1.221e-15 | 0 | \|fines_err\| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3) | sim | none [solver] |
| `identidade_balanco_discreto_por_passo` | - | - | 8.241e-16 | 0 | max por passo de \|dt soma(F_linhas) - (variacao do inventario + dt saida [- dt fonte])\| / \|inventario inicial\| <= 1e-14 | sim | none [solver] |
| `reproducao_padrao_Newton_armazenado` | - | - | 0 | 0 | a repeticao com o padrao (L9, com a instrumentacao do harness) reproduz saidas e perfis armazenados <= 1e-12 | sim | none [ferramenta] |
| `saidas_com_Newton_apertado_desvio_relativo` | - | - | 1.780e-10 | 0 | max sobre amostras e rodadas do desvio relativo (rtol 1e-12, atol 1e-12 contra o padrao) de skin_k, k_glob, skin_ap, J, RD, RP, FD, IP_ratio <= 1e-8 (limite do executor: 10 vezes o snes_rtol do padrao; fixado depois de ver as tres primeiras rodadas) | sim | none [solver] |
| `custo_Newton_apertado_iteracoes` | - | - | [1.045; 1.045] | - | registrado: iteracoes de Newton totais, rtol 1e-12, atol 1e-12 e rtol 1e-11/atol 1e-13, relativas ao padrao | registrado | none [ferramenta] |
| `n_cuts_total` | - | - | 12 | 0 | registrado (cortes permitidos e reportados) | registrado | none [ferramenta] |


Contagem: 32 linhas com critério passam, 2 falham (`salt_err_max_todas`, `fines_err_max_todas`, ambas de classe S, solver, pela decisão D3 do autor de 13/10/2026; rotuladas D [solver] pelo executor desde a r4) e as demais 226 são registradas (260 linhas). r4: das seis linhas novas, cinco passam (`salt_err_max_Newton_apertado`, `fines_err_max_Newton_apertado`, `identidade_balanco_discreto_por_passo`, `saidas_com_Newton_apertado_desvio_relativo` e `reproducao_padrao_Newton_armazenado`, esta do grupo ferramenta) e uma é registrada (`custo_Newton_apertado_iteracoes`); os 27 critérios que já passavam são os mesmos da r3.

Falhas e classificação:

- `salt_err_max_todas` (2,1·10⁻¹²) e `fines_err_max_todas` (1,02·10⁻¹²): **classe S (solver) pela decisão D3 do autor de 13/10/2026, com evidência demonstrada (patch P3)**; eram M [solver] por precedente do V07 até a r3 e D [solver] (rótulo proposto pelo executor) na r4 e na r5; V07, seção 8, desvio 12. O excesso sobre 10⁻¹² é de fator 2 (3 rodadas em salt_err, 1 em fines_err, de 52). Demonstrado na seção 6.7: com o patch P3 (`snes_rtol` e `snes_atol` de 10⁻¹²) as quatro rodadas acima passam com folga (9,4·10⁻¹⁵ em salt_err e 1,2·10⁻¹⁵ em fines_err no máximo das 8 rodadas repetidas), o erro de cada passo é o resíduo remanescente do Newton (identidade a 8,6·10⁻¹⁶) e as saídas de interesse (skin_k, k_glob etc.) mudam no máximo 1,8·10⁻¹⁰ em termos relativos. As linhas originais ficam com o valor obtido com o Newton do pacote e `passou = não`; as seis linhas novas (`*_Newton_apertado`, identidade, reprodução, desvio das saídas e custo) trazem a evidência. As 48 rodadas que já passavam não foram repetidas.
- `declarado_vs_calibrado_*` (classe C, registrado): o skin de S0 em PVI 0,35 fica 5,5 vezes o de S2, muito fora da banda de fechamento (381 vezes). Com a zona seca formada (PVI 10, banda ±0,109 em ln) continua fora (16 vezes no skin_k, 77 no k_glob). É erro de calibração das constantes declaradas, como a matriz antecipa. Com S3 (r3, banda com c_e): |ln(S0/S3)| = 1,490 no skin_k (104 vezes a banda de 0,0144) e 0,242 no k_glob (33 vezes), também classe C.
- Nenhum critério de lei de fechamento falhou: fator de patamar (12 linhas), patamar de S2, razão de velocidades, equivalência de tempo, convergência das elasticidades e refino de dt das longas passaram.
- **O inventário de sal não está validado como previsão.** Fica registrado (sem critério de aprovação) e, com a referência preditiva, so_ce (nas duas malhas) e so_cg2 (em 800 células) passam de 3 % (seção 6.2, tabela E). A leitura literal da matriz também falha (13,8 a 20,8 %), porque a RH do sal prevê o patamar.
- A convergência das elasticidades passa no critério de 5 %, mas as de c_s/ω0, c_g e c_w têm erro de discretização estimado de 6 a 17 % (Richardson, tabela G).

**Escada (regra 2.7, leitura revista pelas decisões do autor de 13/10/2026; `00_mapas/DECISAO_AUTOR_escada.md`, matriz seção 9).** A regra 2.7 diz apenas "V07 reprovado: as conclusões de sal de V09, V10 e V12 ficam suspensas". Pela decisão D3, uma reprovação de classe S ou D não reprova o teste; só falha de classe M de código ou modelo reprova. O salt_err do V07 é classe S (a revisão 5 do V07 demonstrou que é a tolerância do Newton) e o início da cristalização como escrito é classe D; nenhum é M, **o V07 não está reprovado e as conclusões de sal de V12 (seções 6.2 e 6.3) deixam de estar condicionadas**, com o V09 e o V10 também sem suspensão. Em V12 as duas falhas restantes (`salt_err_max_todas`, `fines_err_max_todas`) são classe S, com evidência demonstrada na seção 6.7 (salt_err e fines_err ≤ 10⁻¹⁴ com o Newton apertado); o pacote, como distribuído, continua falhando os dois critérios de balanço. As comparações de frente de V04 a V06 e de V09 a V11 são interpretadas com as ressalvas de V02, V03 e V06 (D2); o V12 não compara frentes com o PHREEQC, e usa as leis de V09 e V10 (razão de velocidades, patamar de sal). Continuam valendo as limitações próprias das conclusões de sal (inventário de sal não validado como previsão, seção 6.2). Histórico: até a r3 as linhas eram M [solver] e as conclusões ficavam condicionadas; a r4 propôs D [solver]; a r5 passou a proposta a pendente do autor; a r6 aplica a decisão.

## 8. Desvios da especificação

1. **Rodadas S0, S1 e S1g refeitas.** A matriz as dá como compartilhadas com V10, mas V10 não gravou skin, k_glob, Sf, κ e λ_t. Foram refeitas com o mesmo protocolo e conferidas contra V10 (diferença 0,0) e, para S0, contra o histórico e a série de malha armazenados (diferença 0,0).
2. **Rodadas acrescentadas.** "Um de cada vez" em 1000 e 2000 células (PVI 0,30), necessárias para o critério de convergência das elasticidades (1000 contra 2000), que a matriz só prevê em 800; S2g, S2cwlo e S2cwhi para a banda; so_ceA (sensibilidade; experimental na versão original); S1 em 400 células até PVI 0,5 para formar a razão de velocidades e a equivalência de tempo na mesma malha da rodada longa de S2.
3. **Rodadas de 800 células prolongadas a PVI 0,42** para medir a chegada do CO2 (a matriz pede a chegada e protocolo v3 até 0,35). O histórico até 0,35 não muda (pré-condição com diferença 0).
4. **Previsão da razão de velocidades.** Usei a RH de C geral de V09, v_C = u(F_b − F_a)/(φ_bC_b − φ_aC_a), com F_b − F_a medido, em vez de c_w no numerador: com salmoura móvel à frente F_b − F_a = c_w·f + (1 − f)(1 − c_g) ≠ c_w. A forma literal com c_w está registrada e também passa (−0,5 %).
5. **Estado à frente em S2 longa:** regra dk4, porque a salmoura drenada tem S_l < 0,6 e a regra primária de V10 não se aplica. Média no intervalo em que a janela do patamar secou.
6. **fator_sal:** o critério (3 %) é aplicado ao fator de **patamar**, que é o que a RH de V10 prevê, em S1, S1g, so_cs, so_cg1, so_cg2 e so_ce, nas duas malhas (12 linhas). A matriz pede também o fator de inventário (∫Sa) contra a previsão de V10. A leitura literal (∫Sa contra fator_RH) falha por 13,8 a 20,8 % em S1, S1g, so_cg1 e so_cg2, porque a RH prevê o patamar e não a extensão da zona seca. Na versão original o inventário foi comparado a fator_RH·x_dry(S0)/x_dry(Sk), cujo x_dry é **medido nas próprias rodadas (não preditivo)**, e as 12 linhas passavam a 2,75 %; a auditoria r1 mostrou que essa troca não era correção inequívoca, e ela deixou de ser critério. Agora o inventário só é registrado, com as três referências (literal; x_dry medido; preditiva por v_C, que fica fora de 3 % em so_ce nas duas malhas e em so_cg2 em 800 células). Em 1000 células e nas rodadas experimentais, só registrado.
7. **Elasticidade de so_cs** por ln ω0 (c_s e ω0 mudam juntos; por ln c_s em `elasticidades.csv`).
8. **Banda de skin:** definida sobre S2 (conjunto calibrado), com c_w de 0,94·c_w,ef a 1,06·c_w,aq e c_g de 0,0263 a 0,0488, como soma dos maiores |Δln| de cada constante (rodadas um de cada vez sobre S2, sem cantos).
9. **Histórico das longas:** a cada 0,02 PVI até 0,5 e 0,1 PVI depois, mais o registro passo a passo de x_dry e do fluxo de CO2 em x = L.
10. **Limiar de chegada** do CO2: fluxo > 10⁻⁶ (a matriz não define).
11. **S3:** na execução original e na r2 foi rodada como experimental (leitura A, γ_diss = 1), pendente do autor. Na r3, com a decisão do autor, S3 passa a ter γ_diss = 0,042 e deixa de ser experimental; a rodada com γ_diss = 1 vira S3A (sensibilidade).
12. **Domínio truncado:** não usado (todas as rodadas em L = 100).
13. **Instrumentação de `m.step`:** envolvimento da instância só para leitura (x_dry e fluxo de CO2 por passo), fora do mecanismo P1/P2 do harness; declarado na seção 3 e neutro (reprodução exata do histórico v3).
14. **Patch P3 (revisão r4).** As repetições com o Newton apertado (`roda_solver_tight.py`) trocam `saltfines.model.SOLVER_PARAMETERS` em tempo de execução (`harness_saltfines.tight_solver`/`tight_build`), fora de P1/P2. Só muda a tolerância de parada do Newton; as 52 rodadas armazenadas continuam as do padrão do pacote. Nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi editado.
15. **Classe do piso de balanço (r5, auditoria r5; resolvido em 13/10/2026 pela decisão D3 do autor).** Os dois critérios `salt_err_max_todas` e `fines_err_max_todas` eram M [solver] por precedente do V07 (a matriz atribuía classe M à falha do salt_err do V07). O executor passou a rotulá-los D [solver] na r4, e esse rótulo caía fora da definição da seção 2.6 (D: o erro cai na ordem esperada com dx, dt ou τ pela metade; o piso do Newton não cai com dt). **O autor criou a classe S (solver, tolerância da iteração não linear; matriz, seção 9) em 13/10/2026 e a aplicou às duas linhas**, com a regra de que uma reprovação S ou D não reprova o teste para a regra 2.7 (V07, seção 8, desvio 12). O `veredito.json` traz a classe S e o campo `decisao` (classe anterior D [solver], evidência demonstrada), e `comum/aplica_decisoes.py` reproduz a reclassificação a cada `compara.py`.
14. **Rodadas acrescentadas na r2:** `L_S2g_N400`, `L_S2cwlo_N400` e `L_S2cwhi_N400` (400 células, PVI 10, mesmo protocolo de `L_S2_N400`), para a banda de skin com a zona seca formada (auditoria r1, item menor 2). Nenhuma outra rodada nova.
15. **Rodadas acrescentadas na r3** (decisão do autor sobre γ_diss): `B_S3` (S3 redefinida, 800 células até PVI 0,42, mesmo protocolo), `A_S3_N2000` (2000 células, PVI 0,30, pedida) e, além do pedido, `A_S3_N1000` e `A_S3_N500` (para separar o erro de discretização do salto de 1000 para 2000, seção 6.5); `B_S3g`, `B_S3cwlo`, `B_S3cwhi`, `B_S3cemin`, `B_S3cemax` (banda de fechamento centrada em S3, extensão não prevista na matriz). A antiga `B_S3` foi renomeada `B_S3A` sem nova rodada. `B_so_ce` e `A_so_ce_N*` não foram refeitas: o c_e é o mesmo (0,0011719917970174425, conferido em `B_so_ce.json`). Não há rodada longa de S3 (a tarefa fixa 800 e 2000 células): as tabelas D, F e H continuam só com S2.

## 9. Achados para o autor do modelo

1. **c_w domina o skin em volume injetado fixo.** Em PVI 0,35 o c_w físico reduz ln skin_k de −1,71 sozinho (total S0 → S2: −1,70), porque a zona seca ainda não se formou. O par c_s, ω0 vem em segundo (parcela de sal 2,18 vezes menor); c_g quase não mexe no skin (|E| < 0,035), mas antecipa a chegada do CO2 em x = L de 0,370 para 0,248 PVI.
2. **O fator 1,996 do `unit_audit` não é o fator do depósito.** Ele vale só para c_s e ω0 (2,00 e 2,00 em 800 e 2000 células). Com c_g calibrado o fator de patamar S0/S1 é 1,72, que a RH do sal prevê a 0,3 %. O fator de inventário (2,04 a 2,07) é outra grandeza, depende da extensão da zona seca e, como previsão, não está validado a 3 % em todos os conjuntos (seção 6.2).
3. **Com o c_w físico o depósito é o teto fechado.** Em PVI 10 o patamar de S2 fica a 0,57 % do teto φ0·s_wr·ω0·(1 − c_g) e do D1 do PHREEQC com CO2, segue a RH do sal a 0,8 %, e o CO2 por volume seco fica a 0,9 % do D3 do PHREEQC. O D1 passa a ser a referência PHREEQC do depósito de campo.
4. **Escala de tempo de c_w.** x_dry(t) se reescala entre c_w diferentes pela razão de v_C (a menos de 0,6 célula), mas o fator é 1/44,7 entre S1 e S2 e não 1/51,3 (c_w), porque a salmoura à frente muda (S_l 0,66 contra 0,59). O skin a x_dry igual deve ser lido por família (tabela F). Com as constantes de S0, ele é aproximadamente invariante a c_w (4 a 7 % para x_dry ≥ 1,5; 18 % em x_dry = 1), porque a parcela de sal cai e o restante (finos, dissolução, porosidade) sobe com o volume injetado, e as duas se compensam. Com as constantes calibradas (S1 contra S2, só c_w muda), o c_w físico aumenta o skin a x_dry igual em +30 % (x_dry 1) a +9 % (x_dry 2,5), com efeito decrescente. A dispersão de até 23 % citada na versão original misturava S2 (outras constantes) à família só-c_w e não é efeito de c_w.
5. **S0 tem erro de calibração no skin muito maior que a banda de fechamento** (|ln(S0/S2)| = 1,70 contra 0,0045 em PVI 0,35). A banda em PVI 0,35 é pequena porque S2 ainda não tem zona seca; com a zona seca formada (rodadas longas, PVI 10) ela sobe a ±0,109 no skin_k e ±0,031 no k_glob, e S0 continua fora (16 e 77 vezes).
6. **Convergência das elasticidades:** a de c_w muda −4,995 % de 1000 para 2000 células e as três maiores caem monotonamente com o refino. Com a extrapolação de Richardson (ordem assumida 0,37 a 0,56), o valor de 2000 células fica 6 a 17 % acima em módulo para c_s/ω0, c_g e c_w (c_w: 0,40 contra cerca de 0,34); só a de c_e está resolvida. Elasticidades citadas com três algarismos não estão garantidas.
7. **Piso de erro de balanço de ~2·10⁻¹² em salt_err (3 de 52 rodadas de L = 100) e de ~1·10⁻¹² em fines_err (1 rodada) é a tolerância do Newton do pacote** (`snes_rtol` 1·10⁻⁹, `snes_atol` 1·10⁻¹¹; demonstrado na r4 com o patch P3): com rtol = atol = 10⁻¹² os dois caem a ~10⁻¹⁵, o erro de cada passo é o resíduo remanescente do Newton e as saídas de V12 mudam menos que 1,8·10⁻¹⁰. Custo em iterações de 4 % nas rodadas repetidas (de 2 % a 8 % por rodada em L12b). Recomendação (só recomendação; V07, achado 9): manter o padrão de produção, expor as tolerâncias em `Params` e usar rtol = atol = 10⁻¹² nas verificações de conservação; atol ≤ 10⁻¹³ esbarra no ruído de arredondamento do resíduo (`B_S3` falha em L12 e L13). Nenhum par único serve ao V07 e ao V12 com folga: L12 (atol 10⁻¹³) atende ao critério de 10⁻¹² no V07 e falha em `B_S3`, e L12b (atol 10⁻¹²) completa o V12 mas deixa o pior caso do V07 em 1,51·10⁻¹². As duas linhas são classe S desde a decisão D3 do autor (item 15 da seção 8); a recomendação ao pacote (expor `snes_rtol` e `snes_atol` em `Params`) é do autor e não foi aplicada.

8. **(r3) Com γ_diss lido como fração carbonática, o c_e físico eleva o skin em relação a S2 e o fator 1/γ pesa pouco.** Em PVI 0,35, ln(skin_k(S3)/skin_k(S2)) = +0,209 (k_glob −0,154), próximo da parcela de c_e sozinho sobre S0 (+0,226). A diferença entre S3 (γ = 0,042) e S3A (γ = 1) é de só 2,7 % no skin_k, apesar de ∫D diferir por um fator 23,9 (= 1/γ a 0,55 %). Com o c_e físico a dissolução (D ≈ 0,0028) é pequena frente aos finos retidos (Sf ≈ 0,013) e a porosidade perto do poço cai (0,290) em vez de subir (0,312 em S2). O fator de desagregação 1/γ é hipótese de modelo (classe E, fora do PHREEQC); o PHREEQC só limita o volume de mineral dissolvido, c_e.
9. **(r3) A banda de fechamento de S3 é dominada por c_e.** A parcela de c_e é 64 % da meia largura no skin_k (0,0093 de 0,0144) e 89 % no k_glob (0,0065 de 0,0073); a banda é 3,2 e 5,2 vezes a de S2, que não incluía c_e. A passagem de S2 para S3 (0,209 em ln no skin_k) é 47 vezes a banda de S2 (c_g e c_w). A leitura de c_e e a base de volume (banda de 33 % em V01) são, portanto, a incerteza de fechamento mais relevante em PVI 0,35 depois de c_w.
10. **(r3) Erro de discretização no nascimento da zona seca (classe D).** Em S3 a série de 500, 1000, 2000 células dá skin_k 25,34; 25,40; 26,16 em PVI 0,30, e o salto final (+0,76) é a parcela de sal da primeira célula que seca só com 2000 células (0,71). Em 800 células e PVI 0,35, a zona seca de S2 e S3 (0,085 e 0,095) é menor que uma célula (0,125) e o skin não tem parcela de sal; o valor com a célula seca seria cerca de 3 % maior na escala de S3. Skin e k_glob de S2 e S3 em PVI 0,35 devem ser lidos com essa incerteza.
11. **(r3) Frente C2 na leitura do autor.** A correspondência com a coluna C2 de calcita (frente em v_f/v ≈ 0,36 com n = γ·D_max/φ0 = 0,0021, item 4 da decisão) não foi medida em V12; o ponto a ponta de S3 só registra D, Sf, φ e κ nos perfis (figura 11), e a comparação com a coluna C2 fica em V06.

## 10. Limitações

- O PHREEQC entra só por constantes e leis fechadas de V01, V07, V09 e V10; skin, skin_ap e k_glob não têm contrapartida e dependem de β_a e β_f provisórios.
- Elasticidades de arco, com variações grandes das constantes (até Δln = −3,9), em um único volume injetado (PVI 0,35 ou 0,30); não são derivadas locais.
- A banda de skin com a zona seca formada foi medida só nas rodadas longas de 400 células, onde S2 chega a x_dry = 2,97 (4 células de patamar); a banda soma o maior |Δln| de c_g e de c_w, sem cantos, e não inclui c_s e ω0.
- A rodada longa de S2 tem 400 células e o patamar de PVI 10 usa 4 células; o refino em malha das longas foi feito só com c_w = 0,02.
- A decomposição do skin a x_dry igual (seção 6.4) é correlacional entre rodadas, sem rodada com finos ou dissolução desligados; S1 foi amostrada a cada 0,02 PVI (interpolação mais grossa); S2 só chega a x_dry = 2,97, e não se sabe se o efeito de c_w sobre o skin calibrado desaparece em zonas secas maiores.
- As extrapolações de Richardson das elasticidades assumem a ordem do skin (0,37 a 0,56); a ordem da elasticidade não foi medida.
- O inventário de sal não tem previsão validada a 3 % em so_ce e so_cg2 (seção 6.2).
- A interação foi medida só em 800 células.
- S3 usa a leitura do autor de γ_diss (fração carbonática, 0,042), mas depende da escolha de ΔCa e da base de volume de c_e (banda de 33 % em V01). S3A e so_ceA (γ_diss = 1) são sensibilidades. A banda de S3 foi medida só em 800 células e PVI 0,35, sem zona seca; não há rodada longa de S3. O skin de S2 e S3 em 800 células e PVI 0,35 não inclui parcela de sal (seção 6.5, erro de discretização).
- As conclusões de sal de V12 não estão mais condicionadas à regra 2.7 (decisões do autor de 13/10/2026: classe S do piso do solver e V07 não reprovado; V07, seção 8, desvio 12); valem com as limitações da seção 6.2. A causa do piso de salt_err e fines_err foi demonstrada em 8 das 52 rodadas (as 4 acima de 10⁻¹² e 4 controles) por repetição com o Newton apertado; as demais 44 não foram repetidas porque já passavam com o padrão.
- Cenário único: 50 °C, 150 atm, NaCl puro, 1D com velocidade total uniforme (H3; water_err até 5 %).

## 11. Histórico de revisão

### r6 (2026-10-13; revisão 7 do V07): decisões do autor sobre a escada (D2, D3)

Origem: `00_mapas/DECISAO_AUTOR_escada.md` e matriz, seção 9. Reexecução: só `compara.py` (a tabela, `veredito.md` e `LEIAME.md` foram regenerados a partir de `LEIAME.tpl`); nenhuma rodada nova e nenhum valor, critério ou resultado de aprovação mudou (comparação dos `veredito.json` antes e depois: só a classe e a nota das duas linhas abaixo).

| Mudança | Onde |
|---|---|
| `salt_err_max_todas` e `fines_err_max_todas`: classe D [solver] → **S** [solver] (`passou = não` inalterado); evidência **demonstrada** pelo patch P3 | `resultados/veredito.json`, `veredito.md`, tabela da seção 7 (`comum/aplica_decisoes.py`) |
| Notas das duas linhas: o texto "rótulo proposto pelo executor, pendente de ratificação" foi trocado pela referência à decisão D3 | `compara.py` |
| Cabeçalho, seção 6.7 (conclusão), 7 (contagem, falhas e Escada), 8 (desvio 15), 9 (achado 7), 10: proposta pendente → decisão tomada; conclusões de sal sem condição | este LEIAME (`LEIAME.tpl`) |
| As demais linhas (C, E e registradas) ficam como estavam | tabela da seção 7 |

A auditoria vinculante (conjunta com o V07, r6) é anterior e não cobre esta revisão.

### r5 (2026-10-09; revisão 6 do V07): resposta à auditoria r5 (`../V07_celula0D/resultados/auditoria_r5.md`, que cobre V07 e V12); só texto, sem rodadas novas

A auditoria r5 confirmou, por um caminho independente do P3, os números da r4 do V12: as quatro rodadas acima de 10⁻¹² caem para ~10⁻¹⁵ com o Newton apertado, a identidade do balanço discreto fecha, skin_k e k_glob mudam ≤ 1,8·10⁻¹⁰ e 2,7·10⁻¹¹, e as 260 linhas do `veredito.json` batem com a tabela da seção 7. Nenhum número do V12 mudou nesta revisão. As auditorias r1 a r3 do V12 estão em `resultados/`; a r5 está na pasta do V07 porque cobriu os dois testes.

**Problema material (aceito, sem discordância).** A r4 apresentou a reclassificação M → D e o levantamento da suspensão da regra 2.7 como consequência da matriz. Não é: a matriz atribui classe M à falha do salt_err do V07 (e estas duas linhas eram M por precedente dela), a definição de D da seção 2.6 não cobre a tolerância do Newton, as rodadas anteriores deixaram o levantamento "até decisão do autor" e não há decisão do autor sobre o ponto em `00_mapas/` (o único arquivo é `DECISAO_AUTOR_gamma_diss.md`, sobre outro assunto). Conferi cada ponto contra `MATRIZ_VALIDACAO.md` (seções 2.6 e 2.7 e bloco V07) e contra as notas do `veredito.json`.
1. **Texto.** Cabeçalho, seção 6.7 (conclusão), seção 7 (contagem, falhas e Escada), seção 9 (item 7), seção 10 e a história da r4: o levantamento passa a proposta tecnicamente fundamentada, pendente de ratificação do autor; as conclusões de sal de V12 valem condicionalmente até a decisão. A afirmação de que só uma reprovação de classe M reprova V07 foi atribuída ao executor, e não à matriz.
2. **Desvio novo.** Seção 8, item 15: o rótulo D [solver] cai fora da seção 2.6; as alternativas ao autor estão no V07 (seção 8, desvio 12).
3. **Veredito.** `compara.py` escreve a ressalva nas notas de `salt_err_max_todas` e `fines_err_max_todas` (`veredito.json` e `veredito.md`) e foi regenerado. O rótulo D das duas linhas fica como marcação provisória; valores, passou/falhou e contagem (260 linhas: 32 passam, 2 falham, 226 registradas) não mudaram. Mantive D no campo `classe` porque a correção pedida é de texto e nota, e a escolha do rótulo final é do autor.
4. **Nível de referência (observação menor).** Seção 6.7 e item 7 da seção 9: nenhum par único serve ao V07 e ao V12 com folga (L12 falha em `B_S3`; L12b completa os dois e deixa o V07 em 1,51·10⁻¹²).
5. **Rótulos de rodada (observação menor).** A "r4" do V12 é a revisão 5 do V07 e a "r5" é a revisão 6; as duas entradas deixam de dizer "sem auditoria nova" e citam a auditoria r5.
6. **V10 (observação menor, fora de escopo).** O V10 continua desatualizado quanto ao estado do V07 (atribui o piso ao atol 10⁻¹¹ e dá o início como M); fica declarado como pendente. Enquanto o autor não ratifica, o rótulo M do V10 coincide com a atribuição da matriz, mas V07, V10 e V12 ficam inconsistentes quanto à escada até a revisão do V10.
7. **Observações menores só do V07** (papel do atol, "72,5 %", figura 7, replay): tratadas no V07, seção 12, revisão 6; não alteram nenhum número do V12.

Arquivos alterados: `compara.py` (notas das duas linhas), `LEIAME.tpl`, `LEIAME.md`, `resultados/veredito.json`, `resultados/veredito.md`, `resultados/tabelas_leiame.md`, `resultados/metricas.json` (regerados). Nenhuma rodada nova; nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi editado.

### r4 (2026-10-09; revisão 5 do V07): origem do piso de salt_err e fines_err demonstrada com o Newton apertado (patch P3); auditada na r5 (ver abaixo)

Pedido: decidir a origem dos dois pisos de balanço (`salt_err_max_todas` 2,1·10⁻¹² e `fines_err_max_todas` 1,02·10⁻¹², classe M [solver] por precedente) sem editar o pacote. O V07 demonstrou a origem do mesmo piso (V07, seção 6.6, revisão 5) e propôs levantar a suspensão da regra 2.7 (texto da r4 dizia "levantou"; **superado pela r5**: é proposta pendente do autor).

1. **Rodadas.** Repetidas com o padrão (L9), rtol 10⁻¹¹/atol 10⁻¹³ (L11), rtol 10⁻¹²/atol 10⁻¹² (L12b) e, onde atingível, rtol = atol = 10⁻¹³ (L13): `A_S0_N500`, `A_so_cs_N2000`, `L_S0_N400`, `B_so_ceA` (as quatro acima de 10⁻¹²) e `B_S0`, `B_S1`, `B_S3`, `L_S2_N400` (controles). 8 rodadas repetidas em L12b; `B_S3` esbarra no piso de arredondamento em L12 e L13 (`diagnostico_piso_tight.py`).
2. **Resultado.** L9 reproduz o armazenado sem diferença; salt_err e fines_err das quatro rodadas caem de ~10⁻¹² a ~10⁻¹⁵; identidade do balanço discreto a 8,6·10⁻¹⁶ por passo; skin_k e k_glob mudam menos que 1,8·10⁻¹⁰; custo de 4 % em iterações de Newton.
3. **Veredito.** `salt_err_max_todas` e `fines_err_max_todas`: M [solver] → **D [solver]** (rótulo proposto, ver r5; classe S desde a r6) (valor e `passou = não` inalterados, pois medem o Newton do pacote); seis linhas novas (todas passam, exceto o custo, que é registrado). Contagem: ver seção 7.
4. **Texto.** Cabeçalho, seção 3 (P3), seção 5, seção 6.7 (reescrita, tabela K nova), seção 7 (falhas e escada), seção 8 (desvio 14), seção 9 (achado 7), seção 10.

Arquivos alterados: `compara.py`, `LEIAME.tpl`, `LEIAME.md`, `resultados/veredito.json`, `resultados/veredito.md`, `resultados/tabelas_leiame.md`, `resultados/metricas.json`; novos: `roda_solver_tight.py`, `analisa_solver_tight.py`, `diagnostico_piso_tight.py`, `resultados/solver_tight/`. Nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi editado.


### r3 (2026-10-09): decisão do autor sobre γ_diss e c_e (`00_mapas/DECISAO_AUTOR_gamma_diss.md`)

Decisão: γ_diss é a fração carbonática da rocha (Wang et al., 2022); c_e é volume de mineral dissolvido por volume de salmoura (comparável a ΔCa·V_cal/V_b). S3 = S2 + c_e físico (0,0011720) com γ_diss = 0,042 mantido; a antiga S3 (γ = 1) vira S3A, sensibilidade; o fator 1/γ é hipótese de modelo (classe E). Mudanças (nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi editado; a instrumentação de `m.step` e a ausência de patches P1/P2 são as mesmas):

- **Rodadas.** `B_S3` (S3 redefinida, 800 células, protocolo v3) e `A_S3_N2000` (2000 células, PVI 0,30), como pedido; `A_S3_N1000` e `A_S3_N500` (série de malha de S3, acréscimo); `B_S3g`, `B_S3cwlo`, `B_S3cwhi`, `B_S3cemin`, `B_S3cemax` (banda de S3, acréscimo). `B_so_ce` e `A_so_ce_N*` não foram refeitas porque o c_e é o mesmo. 9 rodadas novas, 52 no total.
- **Renomeação.** Os arquivos da antiga `B_S3` passaram a `B_S3A.{npz,json,log}` (campos `tag`, `conjunto`, `renomeado_de` do `.json`; o resto intacto). Nas tabelas, figuras, `veredito.json` e `rodadas.csv`, "S3 (experimental)" e "so_ceA (experimental)" viram "S3A (sensibilidade)" e "so_ceA (sensibilidade)"; a coluna `experimental` de `rodadas.csv` virou `sensibilidade`.
- **Tabelas e veredito recalculados.** Observáveis em PVI 0,35 (tabela A, com S3, S3A e a família de banda de S3); atribuição por constante com c_e e interação (tabela I; linhas `atribuicao_ln_skin_k_S3_N*`, `atribuicao_ln_skin_k_S3A_N800`, `incremento_c_e_S2_para_S3`); banda de fechamento centrada em S3 (tabela J; linhas `banda_*_S3_pvi0.35`, `declarado_vs_calibrado_*_S3`, `S3_contra_banda_S2_*`); série de malha de S3 (tabela C; `ordem_malha_*` de S3 e de `skin_sem_sal`); tempos de chegada do CO2 (S3 0,245, antes 0,244 com γ = 1, agora S3A 0,244); `fator_desagregacao_intD_S3_sobre_S3A` e `estado_rocha_x5_pvi0.35`; PVI para x_dry = 1 de S3 (não atingido até PVI 0,42). Linhas de fator de sal: S3 não tem patamar (zona seca com menos de 3 células), e as linhas de so_ceA mudaram só de rótulo. Os 27 critérios que passam e os 2 que falham são os mesmos da r2, com os mesmos valores (conferido linha a linha contra o `veredito.json` da r2, só mudam `chegada_CO2_pvi` de `B_S3` [agora a S3 redefinida] e `n_cuts_total`). Contagem: 254 linhas, 27 passam, 2 falham, 225 registradas.
- **Texto.** Seções 1, 2, 3, 4, 5, 6.2, 6.5, 6.6, 6.7, 6.9, 7, 8 (desvios 2, 11 e 15), 9 (achados 8 a 11) e 10; figuras 1, 2, 7, 8 atualizadas e 10 e 11 novas.
- **Achado de método registrado.** A série de malha de S3 não é monótona por causa do nascimento da zona seca (classe D, seção 6.5); a ordem de Richardson de skin_k (−3,6) não deve ser lida como ordem de convergência.
- **Classe E.** O fator 1/γ_diss (23,8) é medido no modelo (∫D(S3)/∫D(S3A) = 23,9) e fica registrado como hipótese estrutural.

Arquivos alterados na r3: `compara.py`, `roda_saltfines.py`, `roda_tudo.sh`, `LEIAME.tpl` e `LEIAME.md`, `resultados/veredito.*`, `resultados/metricas.json`, `resultados/tabelas_leiame.md`, `resultados/*.csv`, figuras 1, 2, 7, 8, 10 e 11, e as rodadas novas e a renomeada em `resultados/saltfines/`.

### r2 (2026-10-08): resposta à auditoria r1 (`resultados/auditoria_r1.md`)

Todas as métricas numéricas da execução original foram recalculadas pelo auditor e conferem; a revisão não refez nenhuma rodada existente (as 40 originais foram relidas sem diferença) e acrescentou três rodadas (seção 8, desvio 14). Mudanças por item:

**M1 (skin a x_dry igual e c_w): aceito, com ressalva.**
- A comparação original misturava S2 (que também tem c_s, ω0 e c_g calibrados) com a família que varia só c_w. Agora são duas famílias (seção 4, 6.4; tabela F; figuras 6 e 9; `skin_x_dry_igual.csv`). Só-c_w: dispersão de 46 %, 18 % e 14 % em x_dry 0,5, 1 e 1,25 e de 4,0 a 7,2 % de x_dry 1,5 a 6, como o auditor recalculou.
- Foi acrescentada a decomposição que faltava (parcela de sal e restante, `skin_sal`, `skin_sem_sal`). Ela mostra que a invariância aproximada vem da compensação entre sal (cai 15 % com c_w menor) e restante (sobe 25 %), e sustenta a leitura de que finos e dissolução acompanham o volume injetado, agora como correlação entre rodadas e não como afirmação mecanística isolada (seção 10).
- **Discordância parcial.** O auditor propõe reescrever como "skin a x_dry igual aproximadamente invariante a c_w quando as demais constantes são mantidas; a diferença de S2 se atribui a c_s/ω0". O par S1/S2 também mantém as demais constantes (só c_w muda) e mostra efeito de c_w de +30 % (x_dry 1) a +9 % (x_dry 2,5), maior que o da família de S0. A invariância vale com as constantes de S0, por compensação, e não em geral. A diferença entre S2 e a família de S0 (15 a 18 % abaixo em x_dry = 2) vem principalmente de c_s, ω0 e c_g (S1 está 25 % abaixo de S0), com o c_w físico repondo parte. Evidência: tabela F e parcelas.
- **Discordância parcial.** O auditor atribui a dispersão de x_dry ≤ 1,25 ao degrau de skin da primeira célula. O degrau existe (figura 6), mas a comparação 800 contra 400 células de c_w 0,02 muda o skin a x_dry igual de só −3,4 a −1,7 %, bem abaixo dos 14 a 46 % de dispersão; por isso o texto não a atribui à discretização.

**M2 (fator de inventário): aceito.**
- Seção 4 e desvio 6 agora dizem que a referência de x_dry medido não é preditiva e registram que a leitura literal falha por 13,8 a 20,8 % (S1, S1g, so_cg1, so_cg2; so_cs +3,6 e +2,2 %; so_ce −5,7 e −4,4 %).
- Foi acrescentada a variante preditiva (razão de v_C): so_ce (+6,10 e +5,75 %) e so_cg2 em 800 células (+5,30 %) ficam fora de 3 %; os valores do auditor foram reproduzidos exatamente (tabela E).
- O fator de patamar é o critério principal (12 linhas, todas dentro de 3 %, máximo +1,93 %).
- **Escolha de tratamento.** O auditor admite a variante preditiva como linha registrada ou de critério. Mantive as três referências do inventário como registradas, sem critério de aprovação: a matriz não define uma referência de inventário, e criar agora um critério depois de ver os resultados seria escolha posterior aos dados. A conclusão é escrita sem suavizar: o inventário não está validado como previsão a 3 %. A consequência no veredito é que as 12 linhas `fator_sal_integral_*` deixam de ser critério aprovado (seção 7: 27 critérios passam, 2 falham, 190 registradas; antes eram 39 passam).

**Itens menores.**
1. Elasticidades: acrescentada a extrapolação de Richardson (tabela G; linhas `elasticidade_skin_k_richardson`). Como só há duas malhas com as rodadas um de cada vez, a ordem é assumida (0,37 a 0,56, as observadas para o skin). O valor de 2000 células de c_w fica 17 % acima do extrapolado (0,401 contra 0,344 com p = 0,45; auditor: 17 %), em acordo com a estimativa do auditor. O critério de 5 % continua aprovado; o texto agora diz que é fraco.
2. Banda com zona seca: **medida** com 3 rodadas longas novas (tabela H, linhas `banda_*_longa_pvi*`): ±0,109 em ln no skin_k e ±0,031 no k_glob em PVI 10; S0 fica 16 e 77 vezes fora. Em PVI 0,35 a banda segue como estava.
3. Parcela de sal: definição declarada (retira só β_a·Sa; mantém a halita na porosidade de Kozeny-Carman); variante com o efeito da porosidade registrada (razão 2,188, igual à do auditor).
4. Fator de so_cg1: o texto adota a forma fechada corrigida de V10 (1 − c_w − c_g)/(1 − c_w) = razão 0,850 e registra o atalho (1 − c_g) = 0,863 usado na síntese de V10; as duas ficam a 1,5 % uma da outra e a 1 % do medido (0,860).
5. Regra do estado à frente: a razão de velocidades usa dk4 nas duas rodadas, dito na seção 4; a variante com "primeiro" em S1 está registrada (+1,75 %; literal +2,74 %; malha mista +3,06 % e +4,40 %, valores do auditor reproduzidos).
6. Π_sf/Π_PQ = +0,88 %: o texto deixa de apresentá-lo como confirmação independente (seção 6.3).
7. salt_err e fines_err: o texto diz que a causa (tolerância do Newton, `snes_atol` 1·10⁻¹¹) é compatível e não demonstrada em V12; mantida a classe M [solver] por precedente.
8. Contagem: seções 6.7, 7 e 9 dão 3 rodadas em salt_err, 1 em fines_err e 4 no total, agora de 43 rodadas.
9. `m.step` embrulhado: rotulado como instrumentação fora de P1/P2 (seção 3, desvio 13).
10. S3 e so_ceA: seguem como experimentais, fora dos critérios.

**Outras mudanças.** Cortes de passo: 10 em 6 rodadas (a rodada nova `L_S2cwlo_N400` teve 1). Registro de um problema meu: o `roda_tudo.sh` apagava o `.log` de uma rodada já pronta ao pulá-la; na r2 isso sobrescreveu os `.log` das 40 rodadas originais (os `.json` e `.npz` ficaram intactos). O script foi corrigido, e os logs não foram refeitos (seção 3).

Arquivos alterados na r2: `compara.py`, `roda_saltfines.py` (3 rodadas no catálogo), `roda_tudo.sh`, `LEIAME.tpl` e `LEIAME.md`, `resultados/veredito.*`, `resultados/metricas.json`, `resultados/tabelas_leiame.md`, `resultados/skin_x_dry_igual.csv`, `resultados/banda_skin_longas.csv` (novo), figuras 6 e 9 (nova), e as rodadas `L_S2g_N400`, `L_S2cwlo_N400`, `L_S2cwhi_N400` em `resultados/saltfines/`.

### r1 (2026-10-07): execução original, auditada na rodada 1

Execução original: 40 rodadas, 39 linhas com critério aprovado e 2 reprovadas (salt_err e fines_err), segundo o veredito então gerado.
