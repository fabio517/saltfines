# V08: auditoria adversarial, rodada 3

Data: 2026-10-09. Escopo: revisão r3 de `V08_cimento_secagem/`, com foco nas correções pedidas em `auditoria_r2.md` e no recálculo independente de todas as métricas-chave. Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. Os scripts desta auditoria ficam num diretório temporário (não arquivado), em `v08aud3/`:

- `pq/an_pq.py`: PHREEQC rerodado e lido;
- `regen/`: `gera_pqi.py` regenerado fora da pasta do teste;
- `reat/ra.py` e `reat/rt.py`: as 80 rodadas do reator e o estudo de tolerância;
- `v3/v3a.py` e `v3/sk.py`: VTU do v3 lidos diretamente com `vtk`, sem `vcomum.le_v3`;
- `d1/run64.py`, `d1/an64.py` e `d1/an1d.py`: rodada 1D nova e leitura do 1D armazenado;
- `extra.py`: lei de decaimento do v3 e skin do 1D.

Não reutilizei `compara.py`, `v3_pos.py` nem `reator.estado_np`. Reescrevi o estado (flash, Brooks–Corey, portadores), as taxas e o skin a partir de `state.py`, `kinetics.py`, `relperm.py`, `equations.py` e `observables.py` do pacote.

**Veredito: confirmado.** As duas correções materiais da r2 estão feitas. Recalculei todas as métricas-chave e elas conferem. As conclusões decorrem da evidência. Restam apenas ressalvas menores (seção 3), nenhuma das quais muda um valor de veredito ou uma classe de modo relevante.

## 1. Recálculo independente

| Métrica | Reportado | Recalculado | Confere |
|---|---|---|---|
| ALK₀; Ca_form; W₀ (50 °C) | 0,010313; 0,005156 | 0,01031267; 0,00515576; W₀ = 0,9999078 | sim |
| dn_bruto (50 °C); pH e Ca na chegada | 0,034587; 4,699; 0,03977 | 0,03458666; 4,69934; 0,0397704 | sim |
| R_PQ(50 °C) assintótico; em f = 0,99 | −0,14907; −0,1407 | −0,1490708; −0,14066 (dn_líq interpolado em f = 0,99 = 0,0048649) | sim |
| R_PQ com `charge`, diferença | 5,56·10⁻⁶ | 5,558·10⁻⁶ | sim |
| Identidade de alcalinidade (máx, 50 °C) | 5,64·10⁻¹³ | 5,641·10⁻¹³ (metade: 9,0·10⁻¹³; 60 °C: 5,8·10⁻¹²) | sim |
| \|dn_líq(0,99) − ALK₀W₀/2\|; no fim (f = 0,99861) | 2,91·10⁻⁴; 4,05·10⁻⁵ | 2,910·10⁻⁴ (interpolado; 2,98·10⁻⁴ no pacote mais próximo, f = 0,98975); 4,0547·10⁻⁵ | sim |
| Refino por pacotes (208 contra 103) | 2,9·10⁻¹³ | 2,894·10⁻¹³ (interpolado em f = 0,99) | sim |
| Calcita 23,8 contra 4,8 | 5,5·10⁻¹² | 7·10⁻¹² (pacote mais próximo) | sim |
| Variante `_evap` em f = 0,99 | 5,76·10⁻⁷ | 5,73·10⁻⁷ | sim |
| Ponte 60 °C: dn_bruto; diferença para \|dCal\| do B4 | 0,031762; 3,8·10⁻⁷ | 0,03176162; 3,807·10⁻⁷ | sim |
| Ponte 60 °C: R_PQ; R_PQ em f = 0,99 | −0,14373; −0,1353 | −0,143734; −0,13528 (contra −0,0043/0,0317 = −0,13565 do cabeçalho: 3,7·10⁻⁴) | sim |
| Ponte 60 °C: saldo final (f = 0,99851) | 4,01·10⁻⁵ | 4,012·10⁻⁵ | sim |
| **B4 rerodado: saldo em f = 0,99 contra ALK₀W₀/2 (nova r3)** | **2,679·10⁻⁴** | **2,679·10⁻⁴.** Em f = 0,99: W = 0,0099554, mCO₂ = 0,45458 (constante nas 5 últimas linhas), ALK = 0,053821, ALK·W/2 = 2,679·10⁻⁴, dCal = 0,0042973; ponte por pacotes em f = 0,99: 0,0042967 (diferença 5,8·10⁻⁷) | sim |
| Identidade com fluxo de M (máx, 80 rodadas, 2 células) | 1,87·10⁻¹² | 1,8686·10⁻¹² | sim |
| Identidade de célula fechada (54 rodadas) | 3,83·10⁻¹³ | 3,827·10⁻¹³ (54) | sim |
| Orçamento de finos: domínio, no fim | 3,81·10⁻¹⁰ (7 acima de 10⁻¹⁰) | 3,8105·10⁻¹⁰ (7) | sim |
| Orçamento de finos: célula 0, no fim | 3,95·10⁻¹⁰ (12; união 13: 11 com a porta ativa + 2 com a porta inativa em L0) | 3,9513·10⁻¹⁰ (12; união 13). As 11 com a porta ativa e as duas `pm3p0_eps0p015_L0` conferem; os cortes são 1 e 6 | sim |
| Tolerância: máximo no fim (domínio; célula 0), por tolerância | frouxa 4,6·10⁻⁸; intermediária 1,7·10⁻¹¹ (5/5); apertada 4,8·10⁻¹² (3/5) | frouxa 3,515·10⁻⁸ e 4,636·10⁻⁸; intermediária 3,68·10⁻¹² e 1,679·10⁻¹¹ (5); apertada 2,30·10⁻¹² e 4,83·10⁻¹² (3); muito apertada: 5 `*.falha.json` | sim |
| G = ∫r_d⁺/D_bruto | 1 | 1 − 1,7·10⁻¹⁰ a 1 + 3,9·10⁻¹⁰ | sim |
| Decaimento em φM, configuração principal L0/L1/L2 (máx sobre ε) | 1,86·10⁻³; 9,32·10⁻⁴; 4,67·10⁻⁴ | 1,8616·10⁻³; 9,323·10⁻⁴; 4,666·10⁻⁴; ordem 0,998 e 0,999 | sim |
| Decaimento em φM, grade L1, porta inativa (32 rodadas) | 1,48·10⁻³ | 1,4764·10⁻³ | sim |
| Reator, principal: t_seca; D_bruto; R_líq L0/L1/L2 | 0,757; 1,52·10⁻³; 0,9176/0,9176/0,9178 | 0,75698; 1,5222·10⁻³; 0,91760/0,91764/0,91778 | sim |
| Todas as 80 linhas de `reator_resumo.csv` (R_cry, t_seca, D_bruto, orçamentos, lei em φM) | — | diferença máxima ≤ 8·10⁻¹⁴ | sim |
| n_cuts = 0 nas rodadas de dt fixo | 59 | 59 | sim |
| γD_bruto/(dn_bruto·V_cal·W_res) | 1,0209 | 1,02092 (`S1_cw0p00155879_ceDCa_pm3p0_eps0p015_L1`; W_res = 0,15371 kgw/L; c_e·v_b/(dn_bruto·V_cal) = 1,00010) | sim |
| v3: lei de decaimento em φM; invariante de célula seca | 7,09·10⁻⁴ (n = 375); 2,2·10⁻¹⁷ | 7,087·10⁻⁴ (375); 2,201·10⁻¹⁷ | sim |
| **v3: R_líq uma l_cry atrás da frente (corrigido em r3)** | **0,9116 (0,9062–0,9229); \|R − R_PQ\| = 1,0606** | **0,91155 (0,90616–0,92295; 14 snapshots com PVI ≥ 0,1); 1,06062.** Só a reconstrução: 0,91627; parcela irrecuperável: 0,0709 | sim |
| v3: R_líq em x = 0,4375 no fim; com os snapshots só molhados | 0,607; 0,888 | 0,60691; 0,88780; D_bruto = D(t = 1,2) = 0,0042411, que é o máximo sobre todos os snapshots | sim |
| v3: skin armazenado; com D := 0; viés | 115,183; 137,163; −21,98 (−19,1 %) | 115,1825; 137,1629; −21,9804 (−19,08 %); κ contra VTU: 4,4·10⁻¹⁶; com quadratura de ponto médio: −21,978 | sim |
| 1D, ε = 15, N = 200/400/800 | 0,9105; 0,9089; 0,9091 | 0,91048; 0,90893; 0,90907 (v_frente 0,5229; 0,5183; 0,5158) | sim |
| 1D, ε = 1,5, N = 200/400/800 | 0,398; 0,391; 0,391 | 0,39779; 0,39132; 0,39113 | sim |
| Skin de x < 8 (N = 400): completo; α = 0; c_e = 0; efeitos | 99,63; 97,08; 127,59; −27,96; +2,55; −21,55 | 99,6306; 97,0845; 127,5944; −27,9638; +2,5460; −21,5492 | sim |

Verificações de execução e de entrada:

- **PHREEQC.** Rerodei os 8 `.pqi` de `pqi/`, cada um no seu cwd temporário (CLI 3.8.6, `pitzer.dat`). Os `.sel`/`.xls` saem idênticos byte a byte aos de `resultados/saida_phreeqc/`, e nenhum `.pqo` tem `ERROR`.
  - Cenário de 50 °C: `pressure 150` (atm) e `CO2(g) 2.176091` = log₁₀ 150.
  - Ponte e B4: 148,04 atm e SI 2,1704.
  - Os pacotes usam `GAS_PHASE -fixed_pressure 150`, `-temperature 50` e `REACTION CO2`; o gás úmido é descartado porque a fase gasosa não é salva.
  - Não há `TRANSPORT` nesta bateria.
- **Gerador.** `gera_pqi.py` (com a docstring de r3) foi regenerado numa pasta de rascunho. Os 8 `.pqi` saem idênticos byte a byte aos de `pqi/`, e `checar_pqi`: 8 aprovados.
- **Harness.** O reator usa só P2 (`set_state(**residual_brine_state(...))`, `reator.py:176`), com `c_inlet = 1` e sem P1. Não há influxo modificado, de modo que `balances_with_inflow` não é necessário. `selftest_harness.py`: OK (26 s).
- **Figuras.** As 6 figuras têm 200 dpi, fundo branco e eixos em inglês. As legendas da figura 1 agora dizem "V08 closed evaporation, no CO₂(g) phase" e "battery B4 as run (60 C, CO₂(g) kept at fixed SI)". O eixo da figura 6 diz "snes_atol = rtol/100".

## 2. Verificação das correções materiais da r2

### 2.1 D_bruto do v3 (corrigido; valor confirmado por uma rodada densa independente)

O valor de r3 (0,9116) reproduz. Para testar o estimador, que só dispõe de snapshots a cada 0,6 (ponto em aberto no relatório do executor), rodei o próprio `saltfines.Model` em 1D com os `Params` de `v3_params.json`, L = 8 e N = 64. Essa malha tem o mesmo dx do v3 (0,125). A rodada usou dt adaptativo do pacote, 528 passos, n_cuts = 0 e 31 s.

- **A rodada reproduz o v3 armazenado.** Para x < 8, \|ΔD\| ≤ 4·10⁻⁵ em todos os snapshots, e os instantes de amostragem diferem em até 0,005. Em t = 10,5, \|ΔD\| = 9,8·10⁻⁶ e \|ΔM\| = 2,6·10⁻⁶. A velocidade da frente é 0,5364 (v3: 0,5374).
- **Valor pela definição literal da matriz.** Com D_bruto = máximo de D a cada passo até S_l < 10⁻⁶, a média de R_líq em t = 4–10,5 é **0,9083** (0,902–0,915). Nos mesmos snapshots e células que o estimador usa, a média é 0,9085.
- **Viés do estimador.** O estimador de r3, aplicado às amostras dessa rodada em t = 0,6k, dá 0,9116. O viés residual é, portanto, de **+0,003** na média, e de até +0,014 numa linha. Ele não muda a reprovação nem a classe, e confirma que o 1D denso (0,909) e o v3 contam a mesma história.

### 2.2 B4 da bateria (corrigido)

LEIAME (seções 2, 7.1, 10.1, 10.18 e 11.6), critério e nota de `phreeqc_saldo_secagem_por_evaporacao_f99` e figura 1 agora descrevem `_evap` como variante própria, sem CO₂(g), e o B4 como secagem com CO₂(g) a SI fixo (`EQUILIBRIUM_PHASES 21`/`31`, linhas 78–96 da cópia). A nova linha `ponte_B4_saldo_f99_vs_ALK0W0_2` (2,679·10⁻⁴, reprovada) confere.

## 3. Ressalvas menores

1. **A reconstrução de D_bruto no v3 continua inerte e, em parte das linhas, degenerada.**
   - Não altera nenhuma linha: em 0 das 14 o valor reconstruído supera o máximo dos snapshots. D_bruto é o máximo dos snapshots em todas, e "só snapshots" dá a mesma média (0,9116).
   - Em 5 das 14 linhas (células em x = 0,8125; 1,4375; 3,0625; 3,6875; 4,5625), a célula é a última seca no primeiro snapshot seco. Como a "posição da frente" é a borda da última célula seca, ela é quantizada nas bordas, a interpolação dá fr = 1 e t_seca = t_kd, exatamente como em r2.
   - A seção 3(b) do LEIAME ("em r2 ... anulava a correção") sugere que r3 resolve isso por construção, o que só é verdade quando a célula não está na frente no instante t_kd.
   - Convém dizer que o valor de 0,9116 vem do máximo dos snapshots e que tem viés residual de +0,003 (seção 2.1). A pendência "não verificado contra v3 com saídas densas" fica respondida por esta auditoria.
2. **"16 linhas"**, no relatório do executor (linha `R_liq_uma_lcry_menos_R_PQ[eps pequeno ou c_w fisico]`): o `veredito.json` tem **12** linhas de classe E. A faixa 0,149–0,224 confere com as 12.
3. **Linhas reprovadas com classe `none`.** São quatro: `phreeqc_saldo_f99_vs_ALK0W0_2`, `ponte_B4_saldo_f99_vs_ALK0W0_2` e as duas de orçamento de finos.
   - As convenções da matriz pedem que toda reprovação tenha classe D, M, C ou E.
   - A escolha está declarada como desvio de especificação (desvios 1 e 5), segue a sugestão da r2 e é defensável: critério inatingível pela própria referência ou abaixo da tolerância do solver.
   - O leitor do veredito precisa da nota para entender a reprovação sem classe. Uma marca explícita na coluna de classe (por exemplo, "spec") evitaria ambiguidade.
4. **Escolha das "cinco rodadas de maior resíduo" do estudo de tolerância (`reator.IDS_TOL`).** O conjunto não é o das cinco maiores pelo resíduo no fim.
   - `S0_cw0p08_ce0p015_pm3p0_eps0p015_L0` (2,63·10⁻¹⁰, a 4.ª maior) ficou fora.
   - `S0_cw0p08_ce0p015_pm3p0_eps0p15_L2` (4,9·10⁻¹² no fim) entrou pelo critério do máximo no tempo sobre a fonte corrente.
   - Oito das 13 rodadas reprovadas não foram repetidas com (10⁻¹⁰, 10⁻¹²).
   - A extrapolação é razoável, porque a queda é sistemática (≈ 2 ordens). Ainda assim, a frase do LEIAME deve dizer o critério de escolha.
5. **Nota de `orcamento_finos_celula0_menos_1_max`.** O trecho "os 2 cortes de passo estão todos nesse grupo" deveria dizer "as 2 rodadas com corte de passo (1 e 6 cortes)". A seção 7.2 do LEIAME está correta.
6. **Figura 4, painel central.** Mostra 15 pontos, inclusive t = 2,4 (PVI 0,08), mas a métrica usa os 14 com PVI ≥ 0,1. Convém marcar o ponto excluído ou retirá-lo.
7. **Seção 12 do LEIAME** ("o 1D truncado com passo denso confirma o valor, 0,909 contra 0,912"). Com o dx do v3, a referência densa é 0,908. A frase pode ser mantida com o viés de +0,003 declarado.

## 4. Itens verificados sem ressalva

- **Unidades e mapeamentos, refeitos por conta própria:**
  - R_PQ = −ALK₀W₀/(2·dn_bruto): eletroneutralidade com Na = Cl; ALK₀ = 2·Ca_form a 10⁻⁷; sinal coerente com D dissolvido positivo.
  - dn_líq = [EQUI(Cal) − n0] − dn_bruto e f = 1 − W/W_partida;
  - W_res = φ₀s_wr/v_b = 0,15371 kgw/L e V_cal = 36,9 cm³/mol;
  - l_cry = uτ/(φ₀(1 − c_s)) = 0,9009 (S0) e 0,7831 (S1);
  - Δ_cry = (l_cry/dx)·t_seca = 1,364;
  - PVI = ut/(φ₀L), com L = 100 (t = 10,5 → 0,35);
  - lei de decaimento d(φM)/dt = −g_pore·φM/ε, a partir de `kinetics.py:116-118` e `equations.py` (acumulação φM, fonte γ·r_d);
  - identidade upwind com M = 0 na entrada;
  - orçamento de finos com efluente pelo gás (χ_gas_fines = 1, ψ_fines = ψ_g).
- **Estimativas analíticas.** 0,072 + 0,928·exp(−0,93·1,68/15) = 0,908 e 0,069 + 0,931·exp(−0,93·1,74/15) = 0,905 conferem.
- **Classes.** R_líq com ε = 15 é classe C: o saltfines satisfaz a própria forma fechada (identidades a 10⁻¹², lei a 10⁻⁴), a diferença persiste com dt e dx, cai com ε → 0 e se fecha de S0 para S2 (c_w físico: R_líq = 0,0035). A parcela estrutural |R_PQ| = 0,149 é E. O limiar R_líq ≤ 0,1 está declarado como escolha do executor (desvio 7). Nada foi ajustado para passar: os `Params` da grade são os da matriz, e as reprovações estão mantidas.
- **Deriva de execução.** Os `.npz` do reator e do 1D são de r1 e r2 (11:51–12:38) e não mudaram em r3, como o LEIAME declara. Só `compara.py` e `v3_pos.py` foram reexecutados.
