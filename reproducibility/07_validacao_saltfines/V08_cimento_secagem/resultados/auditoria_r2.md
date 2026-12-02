# V08: auditoria adversarial, rodada 2

Data: 2026-10-09. Escopo: a revisão r2 de `V08_cimento_secagem/` (LEIAME.md, gera_pqi.py, reator.py, roda_saltfines.py, v3_pos.py, compara.py, pqi/, resultados/, figuras/), com atenção às correções pedidas em `auditoria_r1.md`. Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. Os scripts e as saídas desta auditoria estão num diretório temporário (não arquivado), em `v08aud2/`: `pq.py` (PHREEQC), `reat.py` e `cmp.py` (reator), `v3.py` e `v3b.py` (VTU do v3 lidos com vtk), `d1.py` (1D) e `rerun.py` (rerodada de controle). Não reutilizei `compara.py`, `reator.estado_np` nem `v3_pos.py`. As taxas, as saturações, os portadores e o skin foram reescritos a partir de `state.py`, `kinetics.py`, `relperm.py` e `observables.py` do pacote.

**Veredito: issues.** As correções da r1 estão feitas e conferem: ponte a 60 °C com `charge`, reclassificação do orçamento de finos com estudo de tolerância, e os itens menores. Quase todas as métricas-chave se reproduzem (seção 1). Restam dois problemas materiais, nenhum dos quais inverte uma conclusão:

1. O "D_bruto reconstruído pelo invariante" do v3 é degenerado. Em 9 de 14 linhas ele fica abaixo de um D observado antes da secagem, o que eleva R_líq[v3] de ≈ 0,912 para 0,928.
2. O LEIAME, o veredito e a figura 1 descrevem o B4 da bateria como secagem fechada, sem troca de CO₂, e afirmam que nele o critério de 10⁻⁴ já vale em f = 0,99. A entrada do B4 mostra o contrário: a fase CO₂(g) fica com fugacidade fixa durante a secagem. O próprio B4 rerodado reprova o critério por 2,7·10⁻⁴.

## 1. Recálculo independente

| Métrica | Reportado | Recalculado (auditoria) | Confere |
|---|---|---|---|
| ALK₀; Ca_form (50 °C) | 0,010313; 0,005156 | 0,0103127; 0,0051558 (rerodada própria de `v08_B4_50C.pqi`) | sim |
| dn_bruto (50 °C) | 0,034587 | 0,0345867 (pH 4,699; Ca 0,03977) | sim |
| R_PQ(50 °C), assintótico; em f = 0,99 | −0,14907; −0,1407 | −0,149071; −0,140657 | sim |
| R_PQ com `pH 7.0 charge` (50 °C); diferença | −0,149065; 5,56·10⁻⁶ | −0,1490653; 5,56·10⁻⁶; balanço elétrico −3,74·10⁻¹⁶ eq | sim |
| Ponte 60 °C: balanço elétrico da formação | 2,77·10⁻¹⁶ eq | 2,766·10⁻¹⁶ eq | sim |
| Ponte 60 °C: dn_bruto; diferença para o dCal do B4 | 0,031762; 3,8·10⁻⁷ | 0,0317616; 3,8·10⁻⁷ (B4 no CSV: −0,031762, 5 algarismos) | sim |
| Ponte 60 °C: R_PQ; R_PQ em f = 0,99; diferença para o cabeçalho | −0,14373; −0,1353; 3,7·10⁻⁴ | −0,143734; −0,135280; \|−0,13528 + 0,0043/0,0317\| = 3,7·10⁻⁴ | sim |
| Ponte 60 °C: saldo final contra ALK₀W₀/2 (f = 0,99851) | 4,01·10⁻⁵ | 4,012·10⁻⁵ | sim |
| Identidade de alcalinidade (máx; 50 °C) | 5,64·10⁻¹³ | 5,64·10⁻¹³ (60 °C: 5,8·10⁻¹²) | sim |
| \|dn_líq(0,99) − ALK₀W₀/2\|; idem no fim (f = 0,99861) | 2,91·10⁻⁴; 4,05·10⁻⁵ | 2,910·10⁻⁴; 4,055·10⁻⁵ | sim |
| Pacotes pela metade, Δdn_líq(0,99) | 2,9·10⁻¹³ | 2,9·10⁻¹³ | sim |
| ALK mínima; pH mínimo (pacotes, 50 °C) | 0,0582; 4,44 | 0,05820; 4,441 | sim |
| Avisos do `.pqo` (50 °C) | 35 + 12 "Maximum iterations", 47 "Numerical method failed", 2 NaN, 0 ERROR | 35; 12; 47; 2; 0 | sim |
| Identidade com fluxo de M (máx, 2 células, 80 rodadas) | 1,87·10⁻¹² | 1,869·10⁻¹² | sim |
| Identidade de célula fechada (máx) | 3,83·10⁻¹³ (54 rodadas) | 3,83·10⁻¹³; identidade pura chega a 3,214·10⁻⁴ nas rodadas de salmoura móvel | sim |
| Orçamento de finos: domínio, máx no fim | 3,81·10⁻¹⁰ (7 acima de 10⁻¹⁰) | 3,810·10⁻¹⁰ (7) | sim |
| Orçamento de finos: célula 0, máx no fim | 3,95·10⁻¹⁰ (12; união 13) | 3,951·10⁻¹⁰ (12; união 13) | sim |
| Orçamento máximo no tempo, sobre a fonte total; sobre a fonte corrente | 3,81·10⁻¹⁰; 8,87·10⁻¹⁰ | 3,811·10⁻¹⁰; 8,873·10⁻¹⁰ (`S0_cw0p08_ce0p015_pm3p0_eps0p15_L2`) | sim |
| Estudo de tolerância: máximo (domínio, célula 0) no fim | 4,6·10⁻⁸; 4,0·10⁻¹⁰; 1,7·10⁻¹¹; 4,8·10⁻¹² (3 de 5); 0 de 5 | 4,64·10⁻⁸; 3,95·10⁻¹⁰; 1,68·10⁻¹¹; 4,83·10⁻¹² (3 de 5); 0 de 5 | sim |
| Idem, máximo no tempo sobre a fonte corrente | 6,4·10⁻⁸; 8,9·10⁻¹⁰; 9,3·10⁻¹²; 2,4·10⁻¹² | 6,39·10⁻⁸; 8,87·10⁻¹⁰; 9,28·10⁻¹²; 2,43·10⁻¹² | sim |
| G = ∫r_d⁺dt/D_bruto | 1 | 1 − 1,7·10⁻¹⁰ a 1 + 3,9·10⁻¹⁰ | sim |
| Decaimento em φM, configuração principal L0/L1/L2 | 1,86·10⁻³; 9,32·10⁻⁴; 4,67·10⁻⁴ | 1,8616·10⁻³; 9,323·10⁻⁴; 4,666·10⁻⁴ | sim |
| Decaimento em φM, grade L1 (32 rodadas, porta inativa) | 1,48·10⁻³ | 1,4764·10⁻³ | sim |
| R_líq uma l_cry atrás (S0, c_w 0,08, c_e 0,015, ε = 15), L0/L1/L2 | 0,9176; 0,9176; 0,9178 | 0,91760; 0,91764; 0,91778 | sim |
| t_seca; Δ_cry; D_bruto; R(Δ = 9,5); R no fim; M_seco/c_e | 0,757; 1,364; 1,52·10⁻³; 0,555; 0,0098; 0,014 | 0,75698; 1,36393; 1,5222·10⁻³; 0,5553; 0,00985; 0,01421 | sim |
| Todas as 80 linhas de `reator_resumo.csv` (R_cry, R_9p5, R_fim, identidades, leis, G, t_seca, D_bruto, M_seco/c_e) | — | diferença máxima ≤ 8·10⁻¹⁴ em todas as colunas | sim |
| γD_bruto/(dn_bruto·V_cal·W_res); φS_l/(φ₀s_wr) no D máximo | 1,0209; 1,0227 | 2,0028·10⁻⁴/1,9617·10⁻⁴ = 1,0209; 1,02273 (φ = 0,30470, S_l = 0,56188) | sim |
| v3: invariante de célula seca; lei em φM (n = 375) | 2,2·10⁻¹⁷; 7,09·10⁻⁴ | 2,20·10⁻¹⁷; 7,087·10⁻⁴ (375) | sim |
| v3: skin armazenado; com D := 0; viés | 115,183; 137,163; −21,98 (−19,1 %) | 115,1825; 137,1629; −21,9804 (−19,08 %); 44 células secas; φ médio 0,2657 contra 0,2493; κ contra VTU: 4·10⁻¹⁶ | sim |
| v3: D e M em x = 0,5, t = 10,5; D máximo em x = 0,5 | 0,00293; 4,0·10⁻⁴; 0,0048 | 0,00293; 4,003·10⁻⁴; 0,00480 | sim |
| v3: R_líq em x = 0,4375 no fim (D_bruto rec.; máximo dos snapshots molhados) | 0,607; 0,888 | 0,6069; 0,8878 | sim |
| **v3: R_líq uma l_cry atrás (14 snapshots)** | **média 0,928 (0,906–0,939); \|R − R_PQ\| = 1,0775** | mesmo método: 0,9284 (0,9062–0,9387). **Com D_bruto ≥ todo D observado antes da secagem: 0,912 (0,906–0,923); \|R − R_PQ\| = 1,061** | **não** (ver 2.1) |
| v3: parcela irrecuperável | 0,072 | 0,0722 (mesmo método) | sim |
| 1D, ε = 15, N = 200/400/800 | 0,9105; 0,9089; 0,9091 | 0,91048; 0,90893; 0,90907 | sim |
| 1D, ε = 1,5, N = 200/400/800 | 0,398; 0,391; 0,391 | 0,39779; 0,39132; 0,39113 | sim |
| 1D: v_frente (ε = 15) | 0,523; 0,518; 0,516 | 0,5229; 0,5183; 0,5158 | sim |
| Skin x < 8: completo; α = 0; c_e = 0; efeitos | 99,63; 97,08; 127,59; −27,96; +2,55; −21,55 | 99,6306; 97,0845; 127,5944; −27,9638; +2,5460; −21,5492 | sim |

Verificações de execução:

- **Rerodada de controle.** `S0_cw0p08_ce0p015_pm3p0_eps15_L1` foi rerodada com `reator.roda_reator` numa pasta temporária. Os campos coincidem com o `.npz` armazenado bit a bit (diferença 0; 2104 passos; n_cuts = 0).
- **Opção de tolerância.** Ao mudar `SOLVER_PARAMETERS` antes de `build_model`, o SNES construído passa a ter `getTolerances()` = (10⁻¹⁰, 10⁻¹², 0, 40). Um modelo construído depois da restauração volta a (10⁻⁹, 10⁻¹¹), e o primeiro mantém a tolerância nova. A troca tem efeito e não vaza para as rodadas da grade.
- **Sequência de dt.** No estudo de tolerância, a sequência de dt é idêntica à da rodada-base nas 4 rodadas de dt fixo. Na rodada adaptativa os cortes mudam (2, 6 e 4), como o LEIAME declara.
- **`.pqi` de 50 °C.** Os de r2 são idênticos byte a byte às cópias de r1 (`v08r2/bak/pqi`), e todos os `.pqi` são ASCII (`checar_pqi.py`: OK).
- **Harness.** `selftest_harness.py` passou (OK, 27 s).
- **Figuras.** As 6 figuras têm fundo branco, 200 dpi e eixos em inglês.

## 2. Problemas materiais

### 2.1 R_líq do v3 "uma l_cry atrás da frente": D_bruto reconstruído degenerado e abaixo do D observado antes da secagem

- `v3_pos.py`, linhas 67–81. O comentário diz que t_seca vem de "interpolação linear da posição da frente", mas o código interpola S_l entre o último snapshot molhado (s0) e o primeiro seco (s1 ≈ 0): `fr = (s0 − 1e−6)/(s0 − s1)`. Como s1 = 0, fr = 1 − 10⁻⁶/s0 ≈ 1 e t_seca = t_kd. A "reconstrução pelo invariante" vira então D_bruto_rec = D(t_kd), o D do primeiro snapshot seco, sem correção. Em x = 0,4375 isso dá t − t_seca = 9,300 exatamente e D_bruto_rec = 0,004241 = D(t = 1,2).
- A matriz define D_bruto como o máximo de D(x,t) antes de S_l < 10⁻⁶. Em 9 das 14 linhas, porém, o último snapshot molhado tem D maior que D_bruto_rec. A célula começa a reprecipitar enquanto S_l cai, antes de chegar a 10⁻⁶. Exemplos lidos dos VTU (D/S_l):
  - x = 1,8125: 0,01479/0,194 em t = 3,6, contra 0,01433 (seco) em t = 4,2;
  - x = 2,5625: 0,01937/0,641 em t = 4,8, contra 0,01933 em t = 5,4;
  - x = 4,0625: 0,02877/0,161 em t = 7,8, contra 0,02784 em t = 8,4;
  - x = 4,8125: 0,03133/0,635 em t = 9,0, contra 0,03084 em t = 9,6.

  Assim, D_bruto_rec subestima o pico e R_líq fica superestimado nessas linhas. A alternância de 0,906 e 0,938 entre snapshots consecutivos, no veredito, vem disso.
- Com D_bruto = máx(D_bruto_rec, máximo dos snapshots molhados), que é o menor valor coerente com a definição, R_líq médio = 0,912 (mín 0,906; máx 0,923), e |R_líq − R_PQ| = 1,061 em vez de 1,0775. Com t_seca pela posição da frente (interpolada entre snapshots), o resultado é o mesmo (0,9116). O valor corrigido concorda melhor com a estimativa analítica: v_frente = 0,536 dá Δ = 1,68, e 0,072 + 0,928·exp(−0,93·1,68/15) ≈ 0,908. Concorda também com o 1D de passo denso (0,909). A seção 12 do LEIAME ("o 1D truncado confirma o valor, 0,909 contra 0,928") e o achado 1 ("0,93 no v3") ficam afetados.
- **Não muda** a conclusão: a reprovação continua, com classe C. O valor de 0,607 em x = 0,4375 também não muda, porque nessa célula D_bruto_rec é maior que o snapshot molhado (0,004241 contra 0,002899) e a célula seca perto de t = 1,2 também pela posição da frente.
- **Correção:**
  - usar D_bruto = máx(D_bruto_rec, máx D dos snapshots molhados) ou, como alternativa declarada, t_seca pela posição da frente;
  - corrigir o comentário do código e a descrição "reconstruído pelo invariante";
  - atualizar `R_liq_uma_lcry_menos_R_PQ[v3]` (≈ 1,061; R_líq ≈ 0,912, faixa 0,906–0,923), a seção 7.3, a seção 12, o achado 1 e o resumo ("0,93 no v3" passa a "0,91").

### 2.2 O B4 da bateria não é secagem fechada e não atende o critério em f = 0,99

- `pqi/B4_calcita_chegada_secagem_bateria.pqi`, linhas 78–84 e 96. A etapa (b) define `EQUILIBRIUM_PHASES 21` com `CO2(g) 2.1704 50` e grava `SAVE equilibrium_phases 31`. A secagem (c) faz `USE equilibrium_phases 31`. A salmoura fica, portanto, em equilíbrio com CO₂(g) de fugacidade fixa (reservatório de 50 mol) durante toda a `REACTION H2O -1`. O rótulo "volume fechado" do cabeçalho da bateria refere-se a não haver fluxo de salmoura, não à ausência de troca de CO₂.
- A rerodada da própria V08 (`resultados/phreeqc_B4_calcita_chegada_secagem_bateria.csv`) confirma: em f = 0,98 e 0,99, mCO₂ = 0,45458 (constante), ALK = 0,0538 eq/kgw e dCal = +0,0042973 em f = 0,99. Contra ALK₀W₀/2 = 0,004565 (60 °C), o resíduo é de 2,7·10⁻⁴ > 10⁻⁴. **O B4 original reprova o critério literal em f = 0,99**, como a secagem por pacotes. A ponte por pacotes dá 0,0042967 em f = 0,99, a 6·10⁻⁷ do B4. Por isso a linha `ponte_60C_R_PQ_f99_vs_cabecalho_bateria` concorda.
- Afirmações erradas:
  - LEIAME, seção 2, tabela: `v08_B4_50C_evap` "secagem fechada ... (como o B4 original)";
  - seção 11, item 6: "No B4 original (secagem fechada, 99 %) o critério já vale";
  - critério da linha `phreeqc_saldo_secagem_por_evaporacao_f99` no veredito: "secagem fechada por REACTION H2O -1 (B4 original), sem troca de CO2";
  - legenda da figura 1: "closed evaporation (B4)".

  A variante `_evap` (`pqi/v08_B4_50C_evap.pqi`, linhas 51–63, só calcita e halita no equilíbrio) é um sistema diferente, que a V08 criou. Ela não representa o B4.
- Efeito: o desvio 1 não perde força, ao contrário. O resíduo em f = 0,99 aparece também no B4 da bateria, de modo que o critério da matriz em f = 0,99 é inatingível também na referência. O LEIAME, porém, descreve de forma errada o que a bateria calcula e tira dela uma conclusão que os dados contradizem.
- **Correção:**
  - descrever `_evap` como variante própria, sem fase CO₂(g), que não é o B4;
  - na seção 11.6 e na nota do veredito, dizer que o B4 mantém CO₂(g) com SI fixo e reprova o critério em f = 0,99 por 2,7·10⁻⁴ (60 °C), como os pacotes;
  - corrigir a legenda da figura 1.

## 3. Problemas menores

1. **Classe M do orçamento de finos.** A reclassificação de D para M atende a r1 em parte. Pelas convenções, porém, M é "sobrevive ao refino e contradiz a forma fechada do próprio saltfines". O estudo de tolerância mostra o contrário: com (10⁻¹⁰, 10⁻¹²) a identidade fecha a 1,7·10⁻¹¹ nas 5 piores rodadas, com a mesma sequência de dt em 4 delas. O que reprova é a combinação do critério de 10⁻¹⁰ da matriz com a tolerância padrão do Newton (configuração do solver), não a lei. Convém dizer explicitamente na nota da linha que "M" designa aqui a configuração do solver e não um defeito do código das equações, ou registrar o caso como desvio de especificação (critério abaixo da tolerância do solver), com `passou` mantido literal. As linhas `orcamento_finos_max_no_tempo_sobre_total` (classe M) e `..._sobre_corrente` (classe none) têm classes incoerentes entre si.
2. **"11 com porta ativa e 2 com corte de passo"** (seção 7.2 e nota do veredito). Na união de 13 rodadas, 11 têm a porta ativa, e as 2 com corte (`S0_cw0p00155879_ceDCa_pm1p05_eps0p015_L1`, 1 corte; `S1_cw0p00155879_ceDCa_pm1p05_eps0p015_L1`, 6) estão entre essas 11. As outras 2 são `S0_cw0p08_ce0p015_pm3p0_eps0p015_L0` e `S0_cw0p08_ceDCa_pm3p0_eps0p015_L0`: porta inativa, nível L0, n_cuts = 0. A frase sugere que 2 rodadas fora da porta tiveram corte.
3. **Seção 7.4, causa da diferença entre 1D e reator.** O LEIAME atribui a diferença de 0,01–0,02 à parcela irrecuperável. Com ε = 15, porém, essa parcela eleva R no 1D (D residual não reprecipita), e o 1D dá R menor (0,909 contra 0,918). O que domina é a velocidade da frente. No reator, v = dx/t_seca = 0,66 e Δ_cry = 1,36; no 1D, v = 0,518 e Δ = 1,74. A estimativa 0,069 + 0,931·exp(−0,93·1,74/15) = 0,905 reproduz o 1D. Com ε = 1,5 a parcela irrecuperável domina e o sinal se inverte (0,391 contra 0,371).
4. **Figura 6, rótulo do eixo x.** "snes_atol = 100 x rtol" deveria ser "snes_atol = rtol/100".
5. **Calcita "23,8 (valor da bateria)".** O B4 da bateria usa n0 = 24,3 e o D4 usa 10. O 23,8 vem do texto da matriz. Não há efeito no resultado (calcita em excesso; diferença de 5·10⁻¹²), mas a atribuição está errada.
6. **Divergência do item menor 4 da r1 (x = 0,4375).** Está resolvida. Os dois textos falam do mesmo número. Nessa célula, D_bruto_rec = D(t = 1,2) = 0,004241, que é também o máximo de D sobre todos os snapshots (o que a r1 chamou de "máximo entre snapshots"). 0,0029 é o máximo só dos snapshots molhados. O valor 0,607 está correto, porque a célula seca em ≈ 1,2 também pela posição da frente. O 0,888 é um limite superior folgado.
7. **Classe E com R_líq > 0.** Nas linhas de classe E com c_e = 0,015 e c_w físico, R_líq vai até 0,075. Uma parte não estrutural desse tamanho permanece (D irrecuperável por transporte de M). O limiar R_líq ≤ 0,1 para chamar a linha de "só estrutural" é uma escolha do implementador e convém declará-la como tal no desvio 7.
8. **Harness P3.** `harness_saltfines.py` (linhas 120–140) traz agora `tight_solver` (P3), que faz o mesmo que o `tol_solver` de `reator.py`. Convém citá-lo no LEIAME (seção 3(e)) para não haver dois mecanismos não documentados entre si.
9. **Processo** (já declarado pelo implementador): cópias de outro teste em `tmp/bak/` foram sobrescritas em r2. Os originais nas pastas dos testes não foram afetados. Nada a verificar nos resultados de V08.

## 4. Itens verificados sem ressalva

- **Correção 1 da r1 (ponte a 60 °C).** A formação com `pH 7.0 charge` e `C(4) 0.001` (`pqi/v08_B4_60C_ponte.pqi`, linhas 31–38) é igual à do B4, e a chegada usa SI = 2,170379 = log₁₀ 148,04. R_PQ(60 °C) = −0,1437 e −0,1353 em f = 0,99. A afirmação de r1 de que a matriz estava errada foi retirada da seção 7.1, do desvio 8 e da seção 8.
- **Correção 2 da r1 (orçamento de finos).** "Cai com dt" foi retirado. O estudo de tolerância é real (tolerâncias efetivas conferidas no SNES), os números conferem e as falhas de convergência estão registradas (`*.falha.json`). A ressalva de classe está no item menor 1.
- **Itens menores da r1.** Causa do 1,021 (φS_l/(φ₀s_wr) = 1,0227 conferido); V02(d) citado com `e_trunc` = 4,96·10⁻¹¹; linhas de classe E com `passou` = registrado; ponto de avaliação f = 0,9986 declarado não independente; avisos do PHREEQC contados corretamente.
- **Unidades e referências analíticas** (refeitas):
  - R_PQ = −ALK₀W₀/(2·dn_bruto), pela eletroneutralidade (2 eq de ALK por mol de calcita) e com sinal coerente com D_líq/D_bruto (dissolvido positivo);
  - W_res = φ₀s_wr/v_b = 0,15371 kgw/L;
  - V_cal = 36,9 cm³/mol;
  - l_cry = uτ/(φ₀(1 − c_s)) = 0,9009;
  - Δ_cry = (l_cry/dx)·t_seca;
  - lei de decaimento com ∫g_pore dt;
  - identidade com fluxo upwind de M na célula 0 e na célula 1;
  - orçamento de finos com o efluente pelo gás (ψ_fines = ψ_g, χ_gas_fines = 1).
- **Execução do reator.** Rodadas de dt fixo: n_cuts = 0 em 59. As 21 com cortes estão declaradas adaptativas. P2 com ω₀(1 − c_g), sem P1, `c_inlet` = 1 e sem influxo modificado, de modo que `balances_with_inflow` não é necessário. Os orçamentos foram recalculados aqui a partir dos campos.
- **Conclusões de modelo contra PHREEQC.** R_líq ≈ 0,92 (reator) e 0,91 (1D) uma l_cry atrás da frente, contra R_PQ = −0,149: reprovação de classe C, que persiste com dt e dx, cai com ε → 0 e some com c_w físico. Viés de skin no v3 de −21,98 (−19,1 %).

## 5. Ações pedidas

1. Corrigir D_bruto do v3 (seção 2.1) e atualizar `R_liq_uma_lcry_menos_R_PQ[v3]`, as seções 7.3 e 12, os achados e o resumo.
2. Corrigir a descrição do B4 da bateria e da variante `_evap` (seção 2.2): LEIAME (seções 2, 7.1 e 11.6), nota do veredito e legenda da figura 1.
3. Ajustar os itens menores 1–5 e 7–8.
