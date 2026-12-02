# V02 — Auditoria adversarial, rodada 1

Data: 2026-10-07. Auditor independente (não reutilizou `compara.py`). Scripts e saídas da auditoria ficam fora da pasta do teste, num diretório temporário não arquivado: `aud_a.py` (recomputo do grupo a e do PHREEQC a partir dos brutos), `aud_b.py` (grupo b), `aud_fd.py` (rodadas Firedrake próprias, jobs A, B e T) e `aud_fd_{A,B,T}.json`. Nenhum arquivo do pacote, da bateria ou dos resultados do executor foi alterado. No máximo 2 processos Firedrake simultâneos, `OMP_NUM_THREADS=1`.

**Veredito: issues.** Todos os números-chave reportados foram reproduzidos (tabela da seção 2). O problema está na interpretação das três reprovações de "precisão de máquina": o mecanismo do traçador C (piso de cauda e corte de passo com Cr = 2) foi atribuído genericamente à tolerância do Newton. A causa real é um jacobiano degenerado em C = 0. Isso contradiz a frase da seção 8 do LEIAME ("sem qualquer sinal de defeito no fluxo de face"). Além disso, um desvio de escopo (horizonte da salmoura em (b)) foi feito por custo, embora fosse viável.

## 1. Conformidade com a especificação

- PHREEQC: `gera_c1.py` produz cópias de `C1_tracador_degrau.pqi` com `-lengths N*dx`, `-time_step dx/v_X`, `-dispersivities` 0 e α_num = dx(1 + Cr)/2, `-diffusion_coefficient 0`, `-boundary_conditions flux flux`, `-correct_disp false`, 2N shifts, efluente na célula N a cada shift e perfis a cada N/5 shifts (conferido em `pqi/c1_salmoura_N100_perf.pqi` e `pqi/c1_gas_Sg035_N400_efl.pqi`; `manifesto_pqi.json`). Os 21 arquivos são ASCII (`checagem_pqi.json`: 21 de 21). Nenhum `ERROR` nos `.pqo`. O único WARNING ("Database file from DATABASE keyword is used") é inócuo. SOLUTION 1000/1001: a correção é necessária, porque `COPY solution 101 1-N` sobrescreve a solução 100 quando N ≥ 100.
- saltfines: Params e patches conferem com o cabeçalho de `roda_saltfines.py` e com a seção 3 do LEIAME: (a) sem patch; (b) P1 `initial={'C': C_from_sg}` e `inlet={'P': G_P}`, com c_inlet = F_C; (d) sem patch. Balanços via `balances_with_inflow` em (a) e (b). O executor usa uma marcha própria por passos nominais, equivalente a `run_fixed`, com sub-passos quando há corte. `n_cuts` = 0 em todas as rodadas, exceto as 4 do traçador C com Cr = 2 (1 corte cada, no 1º passo; `sf_a_C_N*_Cr2.json`, `subpassos = {'1': [dt/2, dt/2]}`).
- Repositório do pacote: `git status` mostra só `GUIA.md` modificado (documentação). O código em 28ee03a está intacto. A pendência "alterações locais" do executor pode ser fechada.
- Desvios: 1 (G_P = 1e-5), 3 (janela do 2º momento), 4 (RMS de perfil × efluente: confirmado em `C1_metricas.csv`, onde 0,0087259/0,011987/0,017569 são de perfil a 4000 s e 0,0054882/0,0076365/0,011521 de efluente), 7, 8, 9 e 10 são justificados e não enfraquecem o teste. Os desvios 2 e 5 são discutidos nas seções 4 e 5.

## 2. Recomputo independente

DG0 de referência próprio: recorrência bidiagonal (1 + Cr)c_i − Cr c_{i−1} = c_i^old, com a mesma sequência de sub-passos. Momentos de −dc/dx com os saltos nas faces. t_mean pela integral de (1 − c).

| Métrica | Reportado | Recalculado | Fonte do recomputo |
|---|---|---|---|
| PQ_bateria_local_vs_armazenada | 1,0e-5 | 1,0e-5 (rerodada própria do .pqi da bateria, 404 linhas) | CLI 3.8.6, pitzer.dat |
| PQ_gerado_N50_vs_bateria | 4,998e-6 | 4,998e-6 | `phreeqc_c1_salmoura_N50_efl.csv` × CSV da bateria |
| PQ_invariancia_em_v | 0 | 0 | salmoura × gás S_g 0,20/0,35, N = 100 |
| E_ref_a_Y | 2,892e-11 | 2,180e-11 em N200 Cr1, idêntico ao JSON (rerodada própria, todos os passos); perfis salvos ≤ 4e-14 | `aud_fd_A.json` |
| E_ref_a_C | 1,863e-9 | 1,863e-9 (N50 e N100, Cr1; máximo no passo 1, célula 28); 1,688e-9 em Cr2 | `aud_fd_A.json` |
| E_ref_bulk_a_C | 7,989e-11 | 7,989e-11 (N50 Cr2) | idem |
| var_ratio_a_Y (pior) | 5,28e-8 | 5,28e-8 (N50 Cr2, n = 1; a referência dá 5,3e-8) | `aud_a.py` |
| var_sf/ref_a_Y | ≤ 1,37e-12 | ≤ 1,46e-12 (diferença na 3ª casa, pelo tratamento da massa em x = L) | idem |
| var_ratio_a_C | 3,73e-9 | 3,73e-9 (a referência com sub-passos dá 5,9e-13) | idem |
| t_mean_conv (pior) | 2,77e-5 / 2,63e-5 PV | 2,766e-5 / 2,633e-5 PV | `sf_efl_*.csv` |
| viés sem convenção / (dt/2) | 1 ± 7,8e-10 | 1 ± 7,84e-10 | idem |
| RMS perfil N50 Y (Cr 0,5/1/2) | 0,008726/0,011987/0,017569 | 0,0087259/0,0119866/0,0175692 | perfis × `phreeqc_*_perf.csv` |
| RMS efluente N50 Y | 0,005488/0,007637/0,01152 | 0,0054882/0,0076365/0,0115213 | grade de 2001 pontos |
| RMS efluente N50 C Cr2 | 0,01099 | 0,0109895 | idem |
| ordem L1_0 a 1 PV | 0,497–0,500 | 0,4972–0,4996 (L1 = 7,959; 5,635; 3,987; 2,820 em Cr1) | idem |
| alpha_num inclinação / intercepto | 1 − 5e-10 / 8,85e-10 | −4,996e-10 / 8,851e-10 | Cr = 0,25…4, N = 200 |
| var_ratio_b_P_gas (pior) | 9,84e-5 | 9,843e-5 (S_g 0,20, N400, Cr_g 0,5) | `aud_b.py` |
| var_ratio_b_Y com P, S_g 0,20 / 0,35 | 4,74e-4 / 2,35e-2 | 4,74e-4 / 2,35e-2 | idem |
| var_ratio_b_Y sem P (by_) | ≤ 1,36e-12 | ≤ 1,37e-12 | idem |
| α_eff,l/(dx/2), S_g 0,20 | 1,0211/1,0423/1,0846 | 1,02114/1,04228/1,08455 | idem |
| RMS_perfil_razao_b_P | 1,0007 | 1,000667 | idem |
| E_ref_b_P, deriva C/S_l (S_g 0,35, N100, Cr1, G_P 1e-5) | 4,58e-6; 2,98e-6; 4,29e-6 | 4,584e-6; 2,978e-6; 4,293e-6 | `aud_fd_B.json` (rerodada) |
| idem com G_P = 1e-3 | 4,58e-4; 2,98e-4; 4,29e-4 | 4,584e-4; 2,976e-4; 4,294e-4 | idem |
| E_ref_b_P S_g 0,20 N100 Cr1, G_P 1e-5 | 7,00e-6 (até 946 passos) | 5,34e-6 (até 80 passos, horizonte do gás) | coerente: horizonte menor |
| balanços a_Y N200 Cr1 | 5,0e-12 | 5,01e-12 | `aud_fd_A.json` |
| e_trunc dx = 0,25 | 6,6e-12 (campo P) | 6,5978e-12, idêntico; frente de CO2 em x = 14,375 | `aud_fd_B.json` |

Estado bifásico verificado sem usar o modelo, com Brooks-Corey (s_wr 0,558, n_g 3,2, n_w 2,9, krg_max 0,3319, μ_g 0,014, μ_l 0,55): S_g = 0,20 dá f = 0,8553560477, ψ_l = 0,18080494, ψ_g = 4,27678024 e F_C = 0,81007060. S_g = 0,35 dá f = 0,9982954458, ψ_l = 0,00262239, ψ_g = 2,85227270 e F_C = 0,91870454. Os valores coincidem com `estados_bifasicos.json` em todos os dígitos. Isso fecha a circularidade do teste: as referências usam ψ_X lidos do próprio modelo, e agora ψ_X = (1 − f)/S_l e f/S_g foram conferidos de forma independente.

## 3. Referências analíticas (rederivadas)

- Cada passo implícito upwind com α = 0 é uma convolução com núcleo geométrico de razão p = Cr/(1 + Cr), cuja variância é p/(1 − p)² = Cr(1 + Cr). Em n passos, σ² = n·dx²·Cr(1 + Cr) = 2·[dx(1 + Cr)/2]·v·t, isto é, α_num = dx(1 + Cr)/2. Com dois sub-passos de dt/2 no 1º passo (traçador C, Cr = 2), a variância do passo 1 é 2·dx²·1·2 = 4dx² e não 6dx². O recomputo usa essa sequência, e o resíduo de 5,9e-13 da referência confirma.
- A entrada com valor a montante igual a 1 equivale a um domínio infinito com c = 1 para x < 0, então a lei vale também no contorno.
- Média de chegada: o balanço do sistema discreto dá ∫(1 − c_out)dt = φL/u = 1 PV exatamente quando c_n é tomado como fluxo constante no intervalo [t_{n−1}, t_n] (convenção t_n − dt/2). Atribuir c_n a t_n desloca o resultado em dt/2. As duas afirmações do LEIAME estão corretas.
- PHREEQC com Cr = 1: o valor da célula N após n shifts sai durante o shift n + 1, então o tempo (n + ½)dt_P é o correto. Pe = L/α_num = 2N/(1 + Cr).
- Mapeamento de Courant por portador: Cr_l/Cr_g = ψ_l/ψ_g = 0,042276 (S_g 0,20), conferido com `Cr_l_obs`.

## 4. Problemas materiais

### 4.1 Mecanismo do traçador C: jacobiano degenerado em C = 0, não só tolerância

Evidência (`aud_fd_A.json`, `sf_a_C_N50_Cr1.json`, perfil n = 1):

- O 1º passo do traçador C com Cr = 1 gasta **29 iterações de Newton**. Os passos seguintes gastam 1 a 4.
- No perfil do passo 1, as células 0–27 coincidem com (1/2)^(i+1). A célula 28 vale 3,725e-9, igual à célula 27, quando a referência é 1,863e-9. As células ≥ 29 são **exatamente 0**. O padrão é idêntico em N = 50 e N = 100, porque em índice de célula a solução DG0 não depende de N.
- Leitura: z = clip(C/q) = min(max(C/q, 0), 1). Em C = 0 a derivada generalizada de `max_value` é 0, então o fluxo F_C = χ(z) de uma célula virgem tem derivada nula em relação ao próprio C. Cada iteração de Newton "ativa" uma célula a mais. O critério rtol = 1e-9 para quando (Cr/(1 + Cr))^k ≈ 1e-9: k ≈ 30 para Cr = 1. Com Cr = 2 seriam necessárias ln(1e-9)/ln(2/3) ≈ 51 iterações, acima de `snes_max_it = 40`. Isso explica o ConvergenceError e o corte em toda malha. Na 1ª iteração com Cr = 2, a célula 0 ainda recebe C ≈ Cr·c_in = 0,2 > c_g, ou seja, entra na janela bifásica.
- Diagnóstico de auditoria (job T; altera rtol/atol só na instância do SNES, fora do teste e de seus resultados): com rtol = 1e-13, atol = 1e-15 e max_it = 60, o mesmo caso dá E_ref = 2,27e-13, com o máximo na célula 41 após 42 iterações no 1º passo. O piso desce com a tolerância. Com o `max_it = 40` do pacote, porém, essa tolerância faria o passo 1 falhar também com Cr = 1.

Consequência: a classe M está correta. A explicação do LEIAME (seções 6.1, 8 e 9, itens 2–3, e a limitação da seção 11) está incompleta. A frase "sem qualquer sinal de defeito no fluxo de face, no contorno de entrada ou na normalização dos portadores" vai além da evidência. O resíduo converge para o DG0, mas a linearização do fluxo é degenerada em C = 0. Isso vale para toda frente de CO2 que entra em aquífero virgem (V04–V06, V09–V11): custo de Newton no 1º passo e risco de corte com Cr alto. A ressalva deve acompanhar a conclusão sobre o encadeamento.

Correção exigida: reescrever o mecanismo nesses trechos, citando a contagem de iterações e o perfil do passo 1. Registrar como achado para o autor que apertar `snes_rtol` não basta sem aumentar `snes_max_it`. Registrar que o corte com Cr = 2 decorre do limite de 40 iterações.

### 4.2 Desvio 2: horizonte da salmoura reduzido por custo

O próprio LEIAME (seção 10, item 2) diz que 0,8·L/v_l com S_g = 0,20 era viável (cerca de 18 min na pior rodada) e foi reduzido a 0,4 "por economia de tempo". A família `by_` (critério 1e-6) só vai até 0,8·L/v_g: a frente da salmoura fica em x ≈ 3,4 com S_g = 0,20 e x ≈ 0,07 com S_g = 0,35, isto é, menos de uma célula com N = 100. A lei discreta é exata em qualquer distância, e a variância recomputada confirma 1e-12, então o enfraquecimento é pequeno. Mesmo assim, ele contraria a regra de que desvios só se fazem quando necessários.

Correção exigida: rodar a família `by_` com S_g = 0,20 até 0,8·L/v_l (N = 100, 200, 400; no máximo ~1,5·10⁴ passos), ou obter do autor o aceite explícito da redução.

## 5. Problemas menores

1. Balanços (1,4e-11 com N ≥ 200): o mecanismo é a aceitação de passos com **0 iterações**, porque ‖F(Z_old)‖ < `snes_atol = 1e-11`, um limite absoluto que não escala com dx. Em a_Y_N200_Cr1 isso ocorre em 46 de 400 passos (máximo do E_ref no passo 395, célula 199). Nesses passos o estado não avança, mas o fluxo é acumulado. No diagnóstico T, salt_err_in cai para 2,3e-16 e E_ref(Y) para 1,9e-15. A inferência do executor fica confirmada. O LEIAME deve trocar "inferência" por esse mecanismo.
2. Classe E para G_P = 1e-3: a definição da seção 2.6 exige um efeito que o PHREEQC tem e o saltfines não, previsto analiticamente. Aqui é o contrário: o saltfines tem a ocupação de poro por P, o teste supunha que não, e o tamanho não foi previsto, só a linearidade (expoentes 1,000–1,002). O caso é uma inconsistência da especificação. Rotular como tal, ou derivar a previsão de primeira ordem.
3. E_ref em (b) adaptado de 1e-10 para 1e-3 com P presente: a tolerância é arbitrária e 50 a 100 vezes acima do obtido (1,8e-5). Um critério escalado, E_ref_P ≤ k·G_P, sustentado pela linearidade, seria mais informativo.
4. "G_P ≲ 2·10⁻⁴" (seção 9, item 4) usa coeficientes de N = 100 (0,39 e 0,43). Com N = 400 a deriva de C chega a 0,84·G_P (`sf_bl_Sg020_N400_Cr0.5.json`, 8,35e-4), o que exige G_P ≲ 1,2e-4.
5. `drift_Sl` em (b) é amostrado só a cada 20 passos ou nos instantes de perfil, enquanto `drift_C` é calculado a cada passo. Declarar isso no LEIAME.
6. LEIAME: declarar que ψ_X das referências vêm do estado do modelo e foram conferidos contra Brooks-Corey (seção 2 desta auditoria).
7. Figura 5: a série S_g = 0,20 não tem o ponto G_P = 1e-5, porque a família principal tem outro horizonte. A legenda ou o texto deve dizer isso.
8. A pendência "alterações locais não registradas" pode ser fechada: só `GUIA.md` difere.

## 6. Conclusão

Os números de V02 são reprodutíveis e as leis verificadas estão corretas: variância 2·α_num·v·t por portador, convenção t_n − dt/2, ordem 1/2, inclinação dx/2 e identidade de truncamento (6,6e-12 reproduzido). O que precisa mudar é a explicação das reprovações do traçador C: a causa é a derivada nula de `clip` em C = 0 combinada com rtol e max_it, e o LEIAME deve registrar a ressalva correspondente para as frentes em meio virgem. A redução de horizonte da seção 4.2 deve ser rodada ou aceita pelo autor.
