# V02 — Auditoria adversarial, rodada 2

Data: 2026-10-07. Auditor independente. Esta rodada não reutilizou `compara.py`, `v02_util.py` nem o `C1_fem_referencia.py` da bateria: o DG0 de referência, os momentos e as métricas foram reescritos. Scripts e saídas ficam fora da pasta do teste, em `/tmp/claude-1001/-home-labmec-Documentos/9eb07181-f416-4057-b498-a6985db7783e/scratchpad/aud2/`:

- `aud2_recomputo.py` e `.json`: recomputo dos grupos (a) e (b), incluindo `byl_*` e `bs5_*`, a partir dos `sf_*.json`, `sf_efl_*.csv` e `phreeqc_*.csv`;
- `aud2_previsao.py` e `.json`: estado bifásico e previsão de primeira ordem da deriva causada por P, com derivação própria;
- `aud2_fd.py`, com saídas `aud2_fd_J1.json` e `aud2_fd_J2.json`, e `aud2_fd_J3.py`, com saída `aud2_fd_J3.json`: rodadas Firedrake próprias (no máximo 2 simultâneas, `OMP_NUM_THREADS=1`, tolerâncias do SNES intactas);
- `pq_bat/`: rerodada própria de `c1_bateria_degrau.pqi` em diretório temporário.

Nenhum arquivo do pacote, da bateria ou dos resultados do executor foi alterado. O único arquivo escrito na pasta do teste é este. Conferi também que os arquivos de `03_transporte_reativo_1D/` têm data de 2026-09-24 e que `git status` do pacote só mostra `GUIA.md`.

**Veredito: confirmed, com ressalvas menores.** Todos os números-chave foram recomputados e coincidem com os reportados. Duas diferenças de valor vêm do estimador do segundo momento e não mudam nenhuma decisão (seção 3). Os dois pontos materiais da rodada 1 foram atendidos: o mecanismo do traçador C está medido e a família `byl_*` cobre 0,8 L/v_l com S_g = 0,20. As classes atribuídas se sustentam. Restam correções menores de texto e de declaração (seção 5).

## 1. Conformidade com a especificação

- **PHREEQC.** Os 21 `.pqi` são ASCII puro (`grep -P '[^\x00-\x7F]'`: 0 arquivos). Usam 50 °C e `pressure 150` (atm) e, só na cópia da bateria, 60 °C e 148,04 atm. Os parâmetros de transporte conferem com a matriz: `-diffusion_coefficient 0`, `-boundary_conditions flux flux`, `-correct_disp false`, `-lengths N*dx`, `-time_step dx/v_X` e 2N shifts. Exemplos: 0,6 para a salmoura com N = 50; 0,0701462276 para o gás com S_g = 0,20 e N = 100, que é 1/14,2559; 0,0262948 para S_g = 0,35 com N = 400. As dispersividades são 0 e α_num = dx(1 + Cr)/2: 1,5/2/3 com dx = 2 e 0,75/1/1,5 com dx = 1. Os 21 `.pqo` terminam em "End of Run" e não têm `ERROR`. O único WARNING é o do `DATABASE`, inócuo. As ocorrências de "error" são linhas de "Percent error" do balanço de carga, iguais a 0,00. A cópia da bateria difere do original só na linha `DATABASE` (`diff`).
- **saltfines.** Params e patches conferem com o cabeçalho de `roda_saltfines.py` e com a seção 3 do LEIAME. As famílias novas `byl_*` (G_P = 0, horizonte 0,8 L/v_l) e `bs5_*` (G_P = 1e-5, 80 passos) usam o mesmo P1 e os mesmos Params de (b). Em (b), `c_inlet` = F_C = 0,81007 para S_g = 0,20. Os balanços vêm de `balances_with_inflow` em (a) e (b). `n_cuts` = 0 em todas as rodadas, exceto as quatro do traçador C com Cr = 2 (1 corte no passo 1, declarado adaptativo nesse passo, como a seção 2.3 da matriz permite). Os campos espúrios (A, M, Sa, Sf, D, N e P em (a)) ficam exatamente em 0 em todas as rodadas.
- **Desvios.** Os desvios 1 a 11 estão declarados, e os novos da revisão 1 se justificam. O horizonte de S_g = 0,35 em 0,8 L/v_l exige de 4·10⁴ a 7·10⁵ passos. Conferi: com dt = 0,3·dx·Cr_g/ψ_g e v_l = 0,0087413, são 4,35·10⁴ passos com N = 100 e Cr_g = 2 e 6,96·10⁵ com N = 400 e Cr_g = 0,5. Isso é incompatível com o teto de 30 min por job da seção 2.3 da matriz, salvo talvez N = 100 com Cr_g = 2. **Omissão não declarada (menor):** o `saltfines_side` da matriz pede refazer de forma persistente a verificação de variância do M2 (5,666666665 contra 5,666666667: traçador C, 200 células, Cr = 0,133) e a do erfc do M1 (1,56e-3). Nenhum script ou texto de V02 as refaz ou menciona. As duas estão contidas em verificações mais fortes já feitas (igualdade ao DG0 do traçador C com Cr = 0,5 a 2 e do Y com Cr = 0,25 a 4), mas Cr = 0,133 no traçador C não foi rodado. Isso deve ser declarado como desvio.

## 2. Unidades, bases e mapeamentos (rederivados)

- Cr_X = u·ψ_X·dt/(φ·dx) com φ = 0,3 constante (Sa = Sf = D = 0). Em (b), Cr_l/Cr_g = ψ_l/ψ_g = 0,18080/4,27678 = 0,042276, igual a `Cr_l_obs`/`Cr_g_obs` em todas as rodadas (por exemplo 0,0211380 com Cr_g = 0,5).
- Normalizações: c = 1 − Y/ω₀ para Y (Y inicial = ω₀ por volume poroso também no estado bifásico, porque o P1 só altera C, e c₀ = 0 confirma); C/0,10 para o traçador C; P·ψ_g/G_P para P. A última vale porque a entrada é o fluxo fracionário u·G_P e o portador é ψ_g = f/S_g com `chi_gas_fines` = 1 (`state.py`, linhas 135 a 150).
- Equações (`equations.py`): acumulação φC com fluxo u·F_C(z), z = clip(C/q), q = 1 − A − P; acumulação φP com fluxo u·ψ_fines·P.
- Convenção de tempo. No saltfines, o fluxo do passo n é avaliado no estado t_n, que é constante em [t_{n−1}, t_n], e por isso entra em t_n − dt/2. No PHREEQC, o conteúdo da célula N após n shifts sai durante o shift n + 1, e por isso entra em (n + ½)dt_P. Com α = 0 e um degrau, os dois cruzam 0,5 exatamente em 1 PV. PV = (shift + ½)/N bate com a coluna VP da bateria (0,01 no shift 0 com N = 50).
- Pe_X = L/α_num,X = 2N/(1 + Cr_X). A invariância em v com α/L igual dá diferença 0 (recomputada).

## 3. Recomputo independente

DG0 próprio: recorrência (1 + Cr)c_i − Cr·c_{i−1} = c_i^old com c_{−1} = 1, seguindo a mesma sequência de sub-passos. Segundo momento de −dc/dx pelos saltos nas faces x_j = j·dx (j = 0…N−1), normalizado pela massa dentro do domínio; o salto em x = L é ignorado. Esse estimador difere do `momentos_degrau` da bateria, que integra por partes e supõe salto total 1, e não sente um deslocamento uniforme do fundo. t_mean = ∫(1 − c)dt por trapézios com o ponto (0, 0), e também pela soma Σ(1 − c_n)dt. RMS de efluente numa grade de 2001 pontos em [0, 2] PV.

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| PQ_bateria_local_vs_armazenada | 1,0e-5 | 9,99999999995e-6 (rerodada própria; 1 linha de 404 difere de 1 unidade no 5º algarismo: 0,91891 × 0,91892, sim 8, shift 64) | sim |
| PQ_gerado_N50_vs_bateria | 4,998e-6 | 4,9979e-6 | sim |
| PQ_invariancia_em_v | 0 | 0 (salmoura × gás S_g 0,20 e 0,35, N = 100) | sim |
| E_ref_a_Y | 2,892e-11 | JSON 2,892e-11 (todos os passos); nos perfis salvos, contra o DG0 próprio, ≤ 3,95e-14 | sim |
| E_ref_a_C | 1,863e-9 | 1,8626e-9 = 0,5²⁹ no perfil n = 1 (célula 28), DG0 próprio | sim |
| E_ref_bulk_a_C | 7,989e-11 | 7,989e-11 (JSON) | sim |
| var_sf_sobre_ref_a_Y | ≤ 1,4e-12 | 1,368e-12 | sim |
| var_ratio_a_Y (pior) | 5,28e-8 | 6,53e-7 (N50 Cr2, n = 1); o DG0 próprio dá o mesmo 6,535e-7 e sf/ref = 1 − 1,1e-14 | sim (efeito do corte em x = L; o valor depende do estimador; passa 1e-6 nos dois) |
| var_ratio_a_C / var_sf_sobre_ref_a_C | 3,73e-9 / 3,7e-9 | 3,725e-9 / 3,711e-9 no instante escolhido (5,2e-9 no pior instante válido, N50 Cr0,5) | sim |
| t_mean_conv a_Y / a_C (pior) | 2,77e-5 / 2,63e-5 PV | 2,7659e-5 / 2,6328e-5 (trapézio); 2,15e-5 / 2,04e-5 (soma retangular) | sim |
| t_mean_sem (pior) | 1,02 | 1,019972 | sim |
| vies_sem_convencao | 1 ± 7,8e-10 | 1 ± 7,84e-10 (Y); 1 ± 1,6e-13 (C) | sim |
| balancos_a_Y / a_C | 1,419e-11 | 1,419e-11 (JSON) | sim |
| n_cuts_a_C | 4 | 4 (só passo 1 com Cr = 2, `subpassos` [dt/2, dt/2]) | sim |
| RMS_perfil N50 Y (Cr 0,5/1/2) | 0,008726/0,01199/0,01757 | 0,0087259/0,0119866/0,0175692; bateria `C1_metricas.csv` 0,0087259/0,011987/0,017569 | sim |
| RMS_perfil N50 C Cr2 | 0,01724 | 0,0172408 | sim |
| RMS_efluente N50 Y | 0,005488/0,007637/0,01152 | 0,0054882/0,0076366/0,0115213 | sim |
| RMS_efluente N50 C Cr2 | 0,01099 | 0,0109895 | sim |
| RMS_perfil_razao_a_Y / a_C | 1,000000000000025 / 1,0000000009 | 1,000000000000025 / 1,00000000089 | sim |
| ordem_L1_0_1PV | 0,497–0,500 | 0,4986/0,4993/0,4996 (Cr 0,5); 0,4982/0,4991/0,4995 (Cr 1); 0,4972/0,4986/0,4993 (Cr 2) | sim |
| alpha_num inclinação / intercepto | −5e-10 / 8,85e-10 | −4,90e-10 / 6,70e-10 (outro estimador) | sim |
| var_ratio_b_P_gas | 9,84e-5 | 9,843e-5 (S_g 0,20, N400, Cr_g 0,5) | sim |
| var_ratio_b_Y_com_P_Sg0.20 | 4,74e-4 | **2,52e-6** (mesmo instante, frente em x = 40) | não no valor, sim na decisão (ver abaixo) |
| var_ratio_b_Y_com_P_Sg0.35 | 2,35e-2 | 2,345e-2 | sim |
| E_ref_b_P / E_ref_b_Y | 1,81e-5 / 1,10e-5 | JSON 1,810e-5 / 1,101e-5; nos perfis 1,38e-5 / 1,10e-5 (limite inferior) | sim |
| deriva_b_C / deriva_b_Sl | 9,057e-6 / 6,434e-6 | JSON 9,057e-6 / 6,434e-6; S_l nos perfis 6,10e-6 | sim |
| balancos_b | 2,514e-12 | 2,514e-12 | sim |
| RMS_perfil_razao_b_P | 1,0007 | 1,00067 | sim |
| var_ratio_b_Y_sem_P / E_ref / derivas / balanços | 1,4e-12 / 2,35e-14 / 1,3e-16 e 2,2e-16 / 3,4e-16 | 1,38e-12 / 2,354e-14 / 1,303e-16 e 2,220e-16 / 3,416e-16 | sim |
| byl: var_ratio (pior) | 2,6e-10 | 2,8e-12 (o DG0 próprio dá 1,5e-11; a diferença é o estimador junto ao corte) | sim |
| byl: var_sf_sobre_ref no último perfil (x = 80) | 1,5e-10 | 1,496e-10 | sim |
| byl: E_ref / balanços / n_cuts / deriva | 9,945e-13 / 7,162e-14 / 0 / 0 | JSON idênticos; rerodada própria J2 (N100, Cr_g 2, 946 passos): E_ref em todos os passos 2,3869795029440866e-14, salt_err_in 1,594e-15, n_cuts 0, deriva de C 0, sf/ref = 1 − 3,3e-13, os mesmos dígitos do `sf_byl_Sg020_N100_Cr2.json` | sim |
| estado_bifasico_conferencia_independente | 1,7e-15 | 0 (Brooks-Corey próprio contra `estados_bifasicos.json`) | sim |
| previsão S_l / C, S_g 0,20 (frente abrupta) | 0,691 / 0,994 G_P | 0,691013 / 0,993765 G_P | sim |
| previsão S_l / C, S_g 0,35 | 0,42929 / 0,35060 G_P | 0,429294 / 0,350598 G_P | sim |
| razões medido/previsto (0,8805; 0,8400; 1,0002; 0,9992) | idem | 0,8805; 0,8400; 1,00019; 0,99917 | sim |
| linhas literais G_P = 1e-3 (deriva C, deriva S_l, var P, E_ref P) | 8,348e-4; 6,084e-4; 9,92e-3; 1,543e-3 | 8,348e-4; 6,084e-4; 9,920e-3; 1,543e-3 | sim |
| linearidade em G_P (4 expoentes) | 1,00027; 1,00093; 1,00004; 0,99999 | 1,000272; 1,000931; 1,000041; 0,999987 | sim |
| e_trunc (pior, dx = 0,0625) | 4,96e-11 | rerodada própria J3: 4,960151569659999e-11 (campo P), os mesmos dígitos; 0 cortes; frente de CO2 em x = 13,78 | sim |
| contagem do veredito | 78 = 63 + 9 + 6 | 78 linhas; 63 True, 9 False, 6 None; classes 5 M, 4 E | sim |

**Diferença de var_ratio_b_Y_com_P_Sg0.20 (4,74e-4 × 2,5e-6).** No instante medido (0,4 L/v_l, t ≈ 66), a frente de P (v_g·t ≈ 940) e a característica de C (w·t ≈ 760) já saíram do domínio. O fundo à frente da salmoura fica então deslocado de forma uniforme pela ocupação de poro por P. O estimador da bateria, E[x²] = 2∫x·c dx, integra esse deslocamento com peso x², e com δc ~ 10⁻⁵ em L = 100 isso basta para 10⁻⁴. O estimador por saltos não vê um deslocamento uniforme e dá 2,5·10⁻⁶. A leitura do LEIAME ("limitado pela deriva de fundo") está correta, mas o valor de 4,7·10⁻⁴ mede o estimador, não a lei de transporte. A decisão (≤ 10⁻³) não muda. Vale registrar que a lei da salmoura com P presente fecha a ~2,5·10⁻⁶ quando o fundo uniforme é descontado.

Curiosidade conferida, sem consequência: L1₀ a 1 PV é idêntico para (N, Cr) = (50; 0,5) e (100; 2), e também para (100; 0,5) e (200; 2) etc. (6,896460326755761 no DG0 próprio). Os pares correspondem à troca (N células, n passos, Cr) ↔ (n, N, 1/Cr). Como L1₀ a 1 PV é o efluente acumulado, trata-se de uma simetria do DG0 implícito, reproduzida pelo DG0 próprio. Não indica erro de pós-processamento.

## 4. Referências analíticas e mecanismos (rederivados)

- **Lei de variância.** Um passo implícito é uma convolução com núcleo geométrico de razão p = Cr/(1 + Cr). A variância por passo é p/(1 − p)² = Cr(1 + Cr) células², e em n passos σ² = n·dx²·Cr(1 + Cr) = 2·α_num·v·t. O deslocamento médio é Cr células por passo.
- **Mecanismo do traçador C (revisão 1).** A regra do UFL foi conferida no código instalado (`ufl/algorithms/apply_derivatives.py`, linhas 692 a 703): d max(f, g) = [f > g]·df + [f ≤ g]·dg. Em C = 0, `max_value(C/q, 0)` tem derivada 0. O mecanismo é coerente com a forma do resíduo. Na célula virgem k, a diagonal do jacobiano é só φ/dt, sem o termo de saída u·F′/dx, e o acoplamento com a célula k − 1 também é nulo se ela for virgem. Assim, cada iteração ativa apenas a primeira célula virgem, com δC_k = Cr·c_{k−1}, quando o correto é Cr/(1 + Cr)·c_{k−1}. Isso explica o fator (1 + Cr) na última célula ativada: 2 com Cr = 1, a célula 28 "dobrada". Valores conferidos em `diagnostico_newton.json`: iterações 12/18/29/34/39 e células ativas 12/18/29/34/39 para Cr = 0,25/0,5/1/1,25/1,5; c[28] = 3,7253e-9 contra a referência 1,8626e-9; células ≥ 29 iguais a 0; N = 100 idêntico.
- **Medida nova desta auditoria (J1, só leitura do SNES por envoltório de `m.solver.solve` na instância).** A tentativa falha com Cr = 2 para em **40 iterações com motivo −5 (`SNES_DIVERGED_MAX_IT`)**, com ‖F‖ = 1,8e-8. Isso confirma que o corte vem de `snes_max_it` e não de falha da busca linear ou de NaN. Com Cr = 1,75 (previsto 45,8 iterações) o passo também é cortado (40 iterações, −5). O limiar fica entre 1,5 e 1,75, coerente com "entre Cr = 1,5 e 2" do LEIAME. Os dois sub-passos de dt/2 gastam **29 e 4** iterações, não 29 cada (seção 5, item 1).
- **Balanços (0 iterações).** `diagnostico_newton.json` dá 0/200, 46/400 e 193/800 passos com 0 iterações (N = 100, 200, 400). Os primeiros desses passos são o 355 e o 608, isto é, após a passagem da frente. As normas são ≤ 8,9e-12 e ≤ 1,0e-11. A rodada 1 já tinha confirmado o mecanismo com tolerância estrita (2,3e-16). A atribuição está bem sustentada.
- **Previsão de primeira ordem da deriva (revisão 1).** Derivei de forma independente com δz = δC + z₀P, φδC_t + u·F′(δC_x + z₀P_x) = 0 e P = P₀H(v_g·t − x), P₀ = G_P/ψ_g, com a condição de entrada δz = 0. O resultado é o platô δC/C₀ = w·P₀/(v_g − w) em w·t < x < v_g·t e δC/C₀ = −P₀ atrás da característica de C. Para δS_l, avaliei o estado não linear completo com (C₀ + δC, P₀·ε) por diferença finita, sem usar a fórmula do executor: −0,691013·G_P (S_g 0,20) e −0,429294·G_P (S_g 0,35) no platô, iguais aos do executor. Com S_g = 0,35 a família principal (G_P = 1e-5) dá 0,4292946·G_P, ou seja, razão 1,000002; a razão de 1,0002 citada com G_P = 1e-3 inclui o termo de 2ª ordem. Com S_g = 0,20 os valores medidos crescem com N e ficam abaixo do limite de frente abrupta (bl: 0,49 → 0,67 → 0,83 em C; b: 0,57 → 0,76 → 0,91), como o LEIAME afirma.

## 5. Problemas encontrados

Nenhum problema material. Problemas menores, que pedem correção de texto ou declaração:

1. **Afirmação contrariada pelos próprios dados.** A seção 6.5 do LEIAME diz que "os dois sub-passos de dt/2 (Cr = 1 cada) gastaram 29 iterações cada", e o `verdict_summary` repete "take 29 its each". O dado é outro: `diagnostico_newton.json`, D1 com Cr = 2, registra `iteracoes` = [29, 4], e a rerodada J1 confirma [40 (falha), 29, 4]. Isso é esperado, porque o 2º sub-passo começa com 29 células ativas. Também cabe atualizar "a contagem da tentativa falha não foi registrada": ela é de 40 iterações com `DIVERGED_MAX_IT` (J1 desta auditoria).
2. **Omissão não declarada.** Faltam as verificações do M2 (variância 5,666666665, traçador C com Cr = 0,133) e do M1 (erfc, 1,56e-3), que o `saltfines_side` da matriz pede refazer (seção 1). Declarar como desvio, com a justificativa de que estão contidas em verificações mais fortes, ou rodar o caso do M2, que custa minutos.
3. **Dependência do estimador do segundo momento.** `var_ratio_b_Y_com_P_Sg0.20` (4,74e-4) e, em menor grau, `var_ratio_a_Y` (5,28e-8 × 6,5e-7) e `var_ratio_b_Y_sem_P_Sg0.20_0p8L` (2,6e-10 × 2,8e-12) dependem de como o estimador trata o fundo e o corte em x = L. As decisões não mudam. Convém dizer no LEIAME que o estimador por partes da bateria integra o deslocamento uniforme do fundo e que, descontado esse deslocamento, a salmoura com P presente fecha a 2,5·10⁻⁶.
4. **Âncora PHREEQC no limite.** `PQ_bateria_local_vs_armazenada` = 9,99999999995e-6 contra ≤ 1e-5: passa por 5e-17. A diferença vem de uma única linha de 404 com 1 unidade no 5º algarismo (os dois arquivos têm 5 algarismos). O resultado é legítimo, mas a nota deveria dizer que se trata de 1 ULP de impressão numa linha, para que uma variação de arredondamento não seja lida como reprovação.
5. **Ainda hipótese.** `balancos_b` (2,5e-12, `fines_err_in`) continua atribuído por hipótese ao mecanismo de 0 iterações, o que está declarado. O diagnóstico de iterações em `b_Sg020_N200_Cr0.5` custaria poucos minutos.

## 6. Decisões e classes

- As classes M de balanços, cauda do C e corte se sustentam: os efeitos sobrevivem ao refino (os balanços pioram com N, a cauda do C não depende de N) e contradizem a forma fechada, que é o próprio DG0. Os dois mecanismos de solver estão medidos.
- A classe E das quatro linhas com G_P = 1e-3 continua fora da letra da seção 2.6, porque o efeito está no saltfines e não no PHREEQC. O executor declarou isso, a previsão analítica de primeira ordem está correta (seção 4) e o rótulo alternativo "inconsistência da especificação" está oferecido ao autor. Não vejo ajuste de parâmetro para fazer critério passar. G_P = 1e-5 na família principal é justificado pela previsão (deriva ≈ G_P), e as rodadas literais estão reportadas como reprovadas.
- A tolerância adaptada de E_ref em (b) com P (1e-3) é pragmática, e a grandeza informativa (E_ref/G_P = 1,81 e linearidade) está registrada. Isso é aceitável.
- Encadeamento: a proposta de prosseguir com ressalvas está corretamente apresentada como do executor e pendente do autor. A ressalva sobre frentes que entram em C = 0 precisa de um ajuste: o limiar medido de corte fica entre Cr_l = 1,5 e 1,75, não "1,5 a 2" (J1).

## 7. Conclusão

Os resultados de V02 estão confirmados. Valem a lei de variância por portador, a igualdade ao DG0 do traçador Y e da salmoura no estado bifásico (agora até x = 80), a convenção t_n − dt/2, a ordem 1/2, α_num = dx(1 + Cr)/2, a identidade de truncamento (4,96e-11, rerodada com os mesmos dígitos) e o RMS contra o PHREEQC. As reprovações estão bem classificadas e têm mecanismo medido. As correções pedidas são de texto e de declaração (seção 5): os 29/4 iterações dos sub-passos, o desvio M1/M2, a nota sobre o estimador e a nota sobre a âncora de 1e-5.
