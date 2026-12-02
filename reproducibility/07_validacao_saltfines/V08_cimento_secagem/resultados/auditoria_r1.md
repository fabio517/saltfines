# V08: auditoria adversarial, rodada 1

Data: 2026-10-09. Escopo: `V08_cimento_secagem/` (LEIAME.md, gera_pqi.py, roda_saltfines.py, reator.py, v3_pos.py, compara.py, pqi/, resultados/). Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. Os scripts e as saídas da auditoria ficam num diretório temporário não arquivado (`v08aud/pq.py`, `reat.py`, `v3.py`, `d1.py`, `p60c/`). Não reutilizei `compara.py` nem `reator.estado_np`: as taxas e saturações foram reescritas a partir de `state.py`, `kinetics.py` e `relperm.py` do pacote.

**Veredito: issues.** Recalculei todas as métricas-chave a partir das saídas brutas, e elas conferem (tabela da seção 1). Restam dois problemas materiais, ambos fora dos números principais. (i) A ponte a 60 °C usada para contestar o R_PQ ≈ −0,13 da matriz tem uma solução de formação sem balanço de carga, e por isso o valor "−0,149 a 60 °C" é um artefato. (ii) A classe D dada à reprovação do orçamento de finos é impossível por construção. Nenhum deles muda as conclusões de modelo contra PHREEQC.

## 1. Recálculo independente

| Métrica | Reportado | Recalculado (auditoria) | Confere |
|---|---|---|---|
| ALK0 (eq/kgw), Ca_form (mol/kgw) | 0,010313; 0,005156 | 0,010313; 0,005156 (rerodada própria do `v08_B4_50C.pqi`) | sim |
| dn_bruto (mol/kgw) | 0,034587 | 0,034587 (pH 4,699; Ca 0,03977) | sim |
| R_PQ a 50 °C | −0,14907 | −0,14907 | sim |
| identidade de alcalinidade, máx | 5,64e−13 | 5,64e−13 (pela Ca: 5,41e−13) | sim |
| \|dn_líq(f = 0,99) − ALK0W0/2\| | 2,91e−4 | 2,910e−4 (interpolado); ALK = 0,0582 eq/kgw na água residual | sim |
| idem em f final = 0,99861 | 4,05e−5 | 4,055e−5 | sim |
| pacotes pela metade (f = 0,99) | 2,9e−13 | igual a 1e−12 (os dois dão 2,910e−4) | sim |
| secagem fechada, f = 0,99 | 5,8e−7 | 5,73e−7 | sim |
| R_PQ a 60 °C ("ponte local") | −0,1490 | −0,1490 com a entrada de V08, mas **−0,1437** com a formação da bateria (`pH 7.0 charge`) | **não** (ver 2.1) |
| identidade com fluxo de M, célula 0, máx | 1,87e−12 (células 0 e 1) | 6,6e−13 (célula 0) | sim |
| identidade de célula fechada, máx | 3,83e−13 | 3,83e−13 (mesmo valor nas mesmas rodadas) | sim |
| lei de decaimento em φM, L0/L1/L2 (configuração principal) | 1,86e−3; 9,32e−4; 4,67e−4 | 1,862e−3; 9,323e−4; 4,666e−4; ordem 0,998 e 0,999 | sim |
| lei em D, célula fechada (c_e por ΔCa), L2 | 4,67e−4 | 4,666e−4 | sim |
| lei em φM, grade L1 (32 rodadas) | 1,48e−3 | 1,476e−3 (S0, c_w físico, ε = 0,015) | sim |
| orçamento de finos (domínio), máx | 3,81e−10 (no fim da rodada) | igual no fim. Com a máxima no tempo (orçamento acumulado em cada passo), chega a 8,9e−10 | sim (critério diferente, ver 2.2) |
| G = ∫r_d⁺dt/D_bruto | 1 | 1 − 2e−10 a 1 + 4e−10 | sim |
| n_cuts > 0 | 21 rodadas | 21 (todas com c_w físico); nas outras 59, Δt registrado = Δt imposto | sim |
| R_líq uma l_cry atrás (S0, c_w 0,08, c_e 0,015, ε = 15), L0/L1/L2 | 0,9176; 0,9176; 0,9178 | 0,91760; 0,91764; 0,91778 | sim |
| R_líq(Δ = 9,5); R no fim | 0,555; 0,0098 | 0,5553; 0,00985 | sim |
| t_seca, Δ_cry, D_bruto | 0,757; 1,364; 1,52e−3 | 0,75698; 1,36393; 1,5222e−3 | sim |
| R_líq grade (S0 c_w físico ε = 15; S2 ε = 15) | 0,0029; 0,0018 | idem (diferença 0 em todas as 80 linhas do CSV) | sim |
| M_seco/c_e (ε = 15 … 0,015) | 0,014; 0,112; 0,166; 0,024 | idem | sim |
| v3: deriva do invariante φM − γD (células secas) | 2,2e−17 | 2,20e−17 | sim |
| v3: lei de decaimento em φM | 7,09e−4 (n = 375) | 7,087e−4 (n = 375) | sim |
| v3: skin armazenado; com D := 0; viés | 115,183; 137,163; −21,98 (−19,1 %) | 115,1825; 137,1629; −21,980 (−19,08 %); 44 células secas; φ médio 0,2657 contra 0,2493 | sim |
| v3: D e M em x = 0,5, t = 10,5 | 0,00293; 4,0e−4 | média das células 0,4375 e 0,5625: 0,00293; 4,0e−4 | sim |
| v3: R_líq em x = 0,4375 no fim | 0,607 | 0,607 (D = 0,002574 sobre o máximo entre snapshots, 0,004241) | sim (ver 3) |
| v3: R_líq uma l_cry atrás (D_bruto por snapshot) | faixa 0,91–1,20 | 0,908–1,201 | sim |
| v3: parcela irrecuperável (D − φM/γ) | 0,072 de D_bruto | 0,070–0,082 de D (base diferente, coerente) | sim |
| 1D, ε = 15, N = 200/400/800 | 0,9105; 0,9089; 0,9091 | 0,91048; 0,90893; 0,90907 | sim |
| 1D, ε = 1,5, N = 200/400/800 | 0,398; 0,391; 0,391 | 0,39779; 0,39132; 0,39113 | sim |
| skin em x < 8 (completo; α = 0; c_e = 0) | 99,63; 97,08; 127,59 | 99,6306; 97,0845; 127,5944 | sim |
| γD_bruto/(dn_bruto V_cal W_res) | 1,021 | 1,0209 (2,0028e−4 contra 1,9617e−4) | sim (causa errada, ver 3) |

## 2. Problemas materiais

### 2.1 A ponte a 60 °C não representa a bateria, e o "R_PQ = −0,149 a 60 °C" é artefato

- `gera_pqi.py`, linha 44 (`ESC["60C"]`), e `bloco_inicial`, linhas 78–85: a formação a 60 °C usa `pH 7.0` **sem** `charge` e acrescenta `C(4) 0.001`. O B4 da bateria usa `pH 7.0 charge`. Na rerodada, `v08_B4_60C_ponte.out` registra `Electrical balance (eq) = -9.600e-04` (desequilíbrio de 0,02 %). A 50 °C o desequilíbrio é de −1,1e−6 eq, desprezível.
- O excesso de carbonato sem contra-íon infla a ALK: ALK0·W0/2 = 0,004732, contra Ca_form = 0,004252. A identidade dn_líq = (ALK0W0 − ALK·W)/2 continua valendo (8e−12) porque o desequilíbrio é constante em mol. O saldo físico, porém, tende a Ca_form e não a ALK0W0/2. Na rerodada, o saldo final é 0,004251, a 1e−6 de Ca_form e a 4,8e−4 de ALK0W0/2. A curva rosa da figura 1 termina em ≈ 4,25 mmol pela mesma razão.
- Refiz a formação com `pH 7.0 charge` (diretório temporário `p60c/p60c.pqi`): Ca_form = ALK0W0/2 = 0,004565 e dn_bruto = 0,031762, o mesmo dCal do B4 da bateria. Logo **R_PQ(60 °C) = −0,1437**. O valor da matriz, ≈ −0,13, é o do cabeçalho da bateria em f = 0,99 (+0,0043/−0,0317 = −0,136) e não está errado.
- Afetam-se o desvio 8 do LEIAME, a nota de `R_PQ_50C` e a linha da tabela 7.1. Todos dizem que o recálculo local a 60 °C também dá −0,149, e isso é falso. R_PQ a 50 °C (−0,14907) não é afetado.
- **Correção:** usar `pH 7.0 charge` na formação da ponte (como na bateria), rerodar e reportar R_PQ(60 °C) ≈ −0,144 (−0,136 em f = 0,99). Retirar a afirmação de que a matriz está errada nesse ponto. A diferença entre 50 °C e 60 °C fica atribuída a temperatura e salinidade.

### 2.2 Classe D no orçamento de finos é impossível por construção

- Com o Euler implícito, o orçamento P + Sf + N mais o efluente é uma identidade **discreta exata**. A tabela de `equations.py` diz que a soma das fontes de P, Sf e N é `fines_release`. Assim, o resíduo não depende de dt: só pode vir da tolerância do Newton (`model.py:31–32`, `snes_rtol 1e-9`, `snes_atol 1e-11`) ou de um erro de código. Pela tabela 2.6, a classe D exige queda na ordem esperada com dt/2, e isso não se aplica a uma identidade exata.
- Os números confirmam. As 13 rodadas acima de 1e−10 (lista extraída de `reator_resumo.csv`) são, em sua maioria, de porta ativa (pm1p05) ou adaptativas, e nenhuma teve refino em dt. A pior, `S1_cw0p00155879_ceDCa_pm1p05_eps0p015_L1` (3,8e−10), teve 6 cortes. Onde houve refino, a queda não segue ordem nenhuma: ε = 0,15 dá 1,5e−11, 2,1e−11 e 5,0e−12; c_e por ΔCa com ε = 0,015 dá 1,42e−10, 1,78e−11 e 1,64e−11. Pela máxima no tempo (orçamento acumulado em cada passo), o pior caso sobe a 8,9e−10 e aparece no nível de dt **mais fino** (`S0_cw0p08_ce0p015_pm3p0_eps0p15_L2`).
- **Correção:** reclassificar as duas linhas (`orcamento_finos_dominio_menos_1_max`, `orcamento_finos_celula0_menos_1_max`). Há duas saídas. A primeira trata o caso como limite da tolerância do Newton: registra o desvio de que 1e−10 relativo está abaixo do que `snes_rtol/atol` garante e mostra a queda rerodando 2 ou 3 das piores rodadas com tolerância menor (por `Params` ou opções do solver, sem editar o pacote). A segunda, se a queda não aparecer, é a classe M. A frase "cai com dt" deve sair do LEIAME e do veredito.

## 3. Problemas menores

1. **Causa do 1,021.** A diferença de 2 % em γD_bruto contra o PHREEQC não vem "de ΔCa e v_b de V01". A cadeia de c_e fecha a 1,4e−4: c_e·v_b/(dn_bruto·V_cal) = 1,00014. Na rodada `S1_cw0p00155879_ceDCa_pm3p0_eps0p015_L1`, no instante de D máximo, φ = 0,30470 (o próprio D abre poro, +1,6 %) e S_l = 0,5619 > s_wr. Daí φ·S_l/(φ0·s_wr) = 1,0227, que é o 2 %. Corrigir a frase da seção 7.2.
2. **V02(d) já foi aprovado.** `V02_tracador/resultados/veredito.json` traz `e_trunc` = 5,0e−11 ≤ 1e−9 e `n_cuts_d` = 0 (2026-10-07). O "open issue" e o desvio 11 estão desatualizados. Com o fluxo upwind, o truncamento é exato até a tolerância do Newton.
3. **Linhas de classe E marcadas como reprovadas.** A tabela 2.6 diz "reportada, não reprovada", e o veredito marca `passou = não`. Convém registrar `passou = n/a` ou separar as duas parcelas, como o próprio LEIAME já faz no texto.
4. **R_líq = 0,607 em x = 0,4375.** Usa D_bruto pelo máximo entre snapshots, que subestima o pico; 0,607 é portanto um limite superior. Além disso, a faixa 0,6–0,9 da matriz é a previsão para "uma l_cry atrás da frente", não para x = 0,5 no fim. A comparação da seção 7.3 mistura as duas coisas.
5. **Avaliação em f = 0,9986.** O alvo de 99,85 % foi fixado antes da rodada (`monta_pacotes`, `f_alvo=0.9985`) e o literal em f = 0,99 ficou como reprovado: aceitável. Ainda assim, o ponto de avaliação é posterior ao limiar W ≤ 0,0034 kg que o próprio texto calcula. Convém dizer explicitamente que a escolha não é independente do critério.
6. **Avisos do PHREEQC.** Na rerodada não houve ERROR. Os avisos são de convergência (35 "Maximum iterations exceeded, 800", 12 com 1600, 47 "Numerical method failed…" seguidos de recuperação) e um de DATABASE. Conferi as soluções dos pacotes finais (50 °C): ALK mínima 0,0582 eq/kgw e pH mínimo 4,44, sem solução espúria. O LEIAME não cita esses avisos.
7. **Notas do veredito sem acentos** (já reconhecido). O `selftest_harness.py` não foi rodado pelo implementador. Rodei na auditoria: OK, 5 asserções, 23 s.

## 4. Itens verificados sem ressalva

- **Especificação.** Grade fatorial completa (2 conjuntos × 2 c_w × 2 c_e × 2 portas × 4 ε) no nível L1. Refino em dt em três níveis na configuração principal. Varredura de ε. 1D com dx = 0,04/0,02/0,01. σ_ai = 0, α = 0,075, γ = 0,042, c_inlet = 1. P2 com ω0(1 − c_g) e sem P1, com cabeçalho e LEIAME coerentes. Os desvios 1–7 e 9–12 estão justificados. O critério |R_líq − R_PQ| ≤ 0,1 é de fato inatingível numa célula fechada (D ≥ 0 porque φM − γD = 0 e M ≥ 0), e a decomposição em parte cinética e parte estrutural está correta.
- **Entradas PHREEQC (50 °C).** `pitzer.dat`, 50 °C, 150 atm (`pressure 150`, `-fixed_pressure`, `-pressure 150`), CO2(g) SI = log10 150 = 2,176091, calcita 4,8 mol/kgw, Halite 0 0. Uma GAS_PHASE nova a cada pacote, ou seja, gás úmido descartado. dn_líq = [EQUI − n0] − dn_bruto, com sinal coerente com R_PQ = −ALK0W0/(2dn_bruto). ASCII conferido (`checagem_pqi.json`).
- **Identidade de alcalinidade.** Pela eletroneutralidade, ALK·W = 2·Ca·W a 50 °C. Daí dn_líq = Ca_form·W0 − Ca·W = (ALK0W0 − ALK·W)/2, e o limite W → 0 é +ALK0W0/2. Confirmado. Com halita saturada (f > 0,6) a composição da salmoura é invariante, Ca·W fica linear em W e a concordância dos pacotes pela metade a 1e−13 é esperada. Esse refino é fraco por natureza, mas não está errado.
- **Unidades.** W_res = φ0·s_wr/v_b = 0,3·0,558/1,08906 = 0,15371 kgw/L. dn_bruto·V_cal·W_res = 0,034587·0,0369·0,15371 = 1,9617e−4. c_e por ΔCa = 0,034587·36,9/1088,3 = 1,1727e−3, contra 1,1720e−3 de V01. l_cry = u·τ/(φ0(1 − c_s)) = 0,9009 (S0) e 0,7830 (S1), conforme o item 9 da seção 5. t_seca,est = φ0·dx·s_wr(1 − c_w − c_g)/(u·c_w) = 0,7952.
- **Lei de decaimento.** Previsão analítica: R ≈ (D_seca/D_bruto)·exp(−g_pore·Δ_cry/ε) = exp(−0,9296·1,3639/15) = 0,919, contra 0,9176 medido. A lei discreta exata fecha a 1e−11 nas rodadas piores da grade, o que justifica a classe D na reprovação da lei contínua no nível L1 (`decaimento_phiM_erro_max_grade_nivel1`).
- **Classe C** para R_líq com ε = 15 e c_w = 0,08. A diferença persiste com dt e dx, cai com ε → 0 e some em S2 (c_w físico), como pedem a tabela 2.6 e a aceitação da matriz.

## 5. Ações pedidas antes da rodada 2

1. Corrigir a formação da ponte a 60 °C (`pH 7.0 charge`), rerodar e atualizar o desvio 8, a nota de `R_PQ_50C`, a tabela 7.1 e a figura 1.
2. Reclassificar os dois orçamentos de finos (tolerância do Newton ou classe M) e mostrar a queda com tolerância mais apertada em 2 ou 3 das piores rodadas.
3. Ajustar os itens menores 1–5 do LEIAME.
