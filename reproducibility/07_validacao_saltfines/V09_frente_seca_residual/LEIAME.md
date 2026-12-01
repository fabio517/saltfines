# V09 — Frente seca por salmoura residual imóvel: velocidade, CO₂ por volume seco, defeito de volume e pré-secagem a jusante (D3 a 50 °C / 150 atm) (N4)

Teste da matriz de validação (`00_mapas/MATRIZ_VALIDACAO.md`, seção V09; `00_mapas/matriz_validacao.json`, entrada `V09`). Data da execução: 2026-10-07; revisão 1 (após a auditoria `resultados/auditoria_r1.md`) no mesmo dia, e revisão das decisões do autor sobre a escada em 2026-10-13, ver seção 11. Todo número citado abaixo está em arquivos de `resultados/` (o arquivo de origem é indicado entre parênteses ou na tabela). As tabelas completas por rodada estão em `resultados/metricas_sf.csv` e `resultados/tabelas_leiame.md`.

## 1. Objetivo

Perguntas da matriz:

1. Na salmoura residual imóvel (k_rw = 0 para ŝ ≥ 0,442), a frente seca do saltfines obedece à condição de Rankine-Hugoniot (RH) do fluxo de CO₂ com o estado seco que o código de fato produz?
2. Em que posição da faixa [v_b, v_a] a frente fica, e como isso depende de dx, de τ_salt e de c_w?
3. Com c_w = y₀ (aquífero), o CO₂ por volume seco coincide com o da cadeia de pacotes D3 do PHREEQC no cenário do saltfines?
4. Qual o tamanho da pré-secagem a jusante que o fechamento constante w_g = c_w não produz?

Escopo: 1D, domínio truncado L = 4, 50 °C, 150 atm, NaCl 2,5568 mol/kgw, `pitzer.dat` do CLI 3.8.6. O PHREEQC não simula o escoamento; a comparação passa por mapeamento explícito de grupos adimensionais (seção 4).

## 2. Lado PHREEQC

Arquivos: `gera_d3_50C.py`, `roda_phreeqc.py`, `pqi/` (ASCII, aprovados por `00_ferramentas/checar_pqi.py`: `resultados/pq_checagem_pqi.json`).

**Gerador sem PhreeqcRM.** `gera_d3_50C.py` porta a lógica de `04_dryout_1D_mecanismos/D3_gera_adveccao_gas.py` para o CLI. Cenário: 10 células de 1 kgw de salmoura 2,5568 mol/kgw saturada em CO₂ (`EQUILIBRIUM_PHASES CO2(g) log₁₀150`), 50 °C, 150 atm, `Halite 0 0`. Pacotes de dn mol de CO₂ seco entram na primeira célula ainda molhada (`GAS_PHASE` nova com `REACTION CO2`), e o gás úmido que sai da célula i (`SAVE gas_phase 100+i`) entra na célula seguinte. Regra de dn (igual à do original): dn = min(200 mol; 0,2·W₁/(M_w·y/(1−y))), com W₁ a água da primeira célula molhada e y o y_H₂O do pacote anterior nessa célula; célula aposentada com W < 2 g; parada quando 7 células estão aposentadas.

O original escolhe dn com a água devolvida pelo PhreeqcRM, ausente nesta máquina. O gerador reproduz o laço no CLI: trechos de 1 a 5 pacotes por execução, com o estado (soluções e fases de equilíbrio) passado por `DUMP`. O resultado do teste **não** vem desse laço: o gerador escreve um único `.pqi` autocontido com todos os pacotes, roda esse arquivo de uma vez e, se o PHREEQC acusar `ERROR` (não convergência), reduz à metade o dn do pacote que falhou e refaz até a rodada contínua terminar sem erro. As reduções ficam registradas no cabeçalho do `.pqi` e em `resultados/pq_geracao_<tag>.json`. `roda_phreeqc.py` roda cada `.pqi` com `vcomum.run_pqi` e confere que as linhas coincidem com as do laço (`laco_vs_pqi` em `resultados/pq_resumo_<tag>.json`). Na revisão 1 cada variante passou a gravar um `.sel` com nome próprio (`v09_D3_50C_150atm[_<tag>].sel`; antes as três gravavam o mesmo nome e `saida_phreeqc/` guardava só o da última); os três `.pqi` foram regenerados e os resumos `pq_resumo_*.json` são idênticos aos da primeira execução (única diferença: a linha `-file` e, portanto, o md5 do arquivo).

| Arquivo | Conteúdo |
|---|---|
| `pqi/v09_D3_50C_150atm.pqi` | caso principal, 10 células, dn ≤ 200 mol, fração 0,2 |
| `pqi/v09_D3_50C_150atm_dn100.pqi` | dn máximo 100 mol e fração 0,1 (dn à metade) |
| `pqi/v09_D3_50C_150atm_n15.pqi` | 15 células |
| `pqi/D3_bateria_adveccao_gas_CO2.pqi` | ponte: D3 da bateria (60 °C, 148,04 atm, 2 m), cópia com só a linha `DATABASE` trocada |

Saídas: `resultados/pq_<tag>.csv|json` (todas as linhas do `SELECTED_OUTPUT`), `pq_resumo_<tag>.json` (métricas), `pq_ponte_bateria.json`, `saida_phreeqc/` (`.pqo` e `.sel`).

## 3. Lado saltfines

`roda_saltfines.py` (o cabeçalho lista todos os overrides e patches). Resumo:

- **Params** (além do padrão): `domain_length = 4`, `mesh_cells = N` ∈ {80, 160, 320, 640} (dx = 0,05; 0,025; 0,0125; 0,00625), `c_inlet = 1`, `sigma_ai = 0`, `alpha_diss = 0`, `c_e = 0`, `c_w` ∈ {0,08; 0,02; 0,005; 0,0015588}, `c_g` ∈ {0; 0,026302}, `tau_salt = τ` ∈ {0,2; 0,05; 0,0125}, `tau_strand = min(0,05; τ/4)`, `dt_max` = teto = min(0,02·0,08/c_w; 0,5) e `dt_init = min(5·10⁻³; teto)`. Constantes de sal S1 (`c_s = 0,148661`, `ω₀ = 0,065134`; V01) e, para ligar ao M1, S0 (`c_s = 0,26`, `ω₀ = 0,13`).
- **Patches** (`harness_saltfines.py`): P2 em todo o domínio, `set_state(m, **residual_brine_state(p, S_l = s_wr, omega = ω₀(1−c_g)))`, isto é S_l = s_wr, Y = ω_r·s_wr, C = `C_from_sg(p, 1 − s_wr)`. P1 não é usado (fluxo de entrada padrão: CO₂ seco puro).
- **Marcha**: adaptativa com teto, `m.step(min(m.dt_next, teto, t_fim − t))`; `n_cuts` registrado. Horizonte t_fim = 0,75·L/v_a.
- **Extraído a cada passo**: x_dry(t) por S_l = s_wr/2, S_l < 2·sl_film e S_l < 10⁻⁶; a integral ∫(1 − S_l/s_wr)dx (quarto estimador); instante em que cada célula passa a S_l < 10⁻⁶ e S_l/s_wr da célula seguinte nesse passo; água do efluente (`Probe`). Perfis completos em t_fim/2 e t_fim (`resultados/sf/<rodada>.npz`, `.json`).
- **Truncamento**: V02(d) ainda não existia quando este teste rodou. Foi feita uma verificação própria (`roda_saltfines.py --truncamento`): L = 4 contra L = 8 com a mesma dx e dt fixo, comparação dos nove campos em [0, 4] (`resultados/truncamento_L4_L8.json`). V02(d) foi aprovado depois (`V02_tracador/resultados/veredito.json`: e_trunc = 4,96·10⁻¹¹, 20:13, frente de CO₂ em x = 13,78); a verificação própria fica como complemento, com a ressalva de que as frentes dela só chegam a x = 1,375 (c_w = 0,08) e 0,225 (c_w físico), não à posição final (cerca de 3).
- **Revisão 1** (seção 11): grupos `dteff` (teto absoluto de dt 0,08; 0,04; 0,02, c_w físico, N = 80 a 640; 11 rodadas), `ddt2` (dt/4 e dt/16 em c_w = 0,08, N = 320 e 640; 4 rodadas) e `checa_M1.py` (S0, c_g = 0, L = 100, N = 200 e 400; mesmas escolhas de P2 e dos overrides do restante do teste).

## 4. Mapeamento

Estado à frente: S_l = s_wr, ŝ = 0,442, F_a = 1 − c_w, φ₀C_a = φ₀[(1 − s_wr)(1 − c_w) + s_wr·c_g]. Com ω_r = ω₀(1 − c_g):

- limite a (sal formado antes da secagem; o cristal ocupa o poro): φ_bC_b = φ₀(1 − s_wr·ω_r), F_b = 1, v_a = u·c_w/(φ₀·D_a), D_a = s_wr(1 − ω_r − c_g) + c_w(1 − s_wr);
- limite b (sal ainda dissolvido quando S_l = 0; o CO₂ não é expulso depois): φ_bC_b = φ₀, v_b = u·c_w/(φ₀·D_b), D_b = s_wr(1 − c_g) + c_w(1 − s_wr);
- velocidade de consistência: v_C = u(F_b − F_a)/(φ_bC_b − φ₀C_a), com F_b = F_C e φ_bC_b = φ·C **medidos** no platô seco (S_l < 10⁻⁶, fora da célula 0 e da zona de atraso, de comprimento 5·v_dry·(τ_salt + τ_strand) + 3·dx) e F_a, φ_aC_a medidos nas células à frente (valores concordam com o analítico);
- vazão por volume seco: Π_sf = u/(φ₀·v_dry) (PV de CO₂ por PV seco); PHREEQC: Π_PQ = n_int·V_m,CO₂/V_poro,kgw, com V_m,CO₂ = 65,708 cm³/mol (gás úmido sobre a salmoura m₀, V01) e V_poro,kgw = v_bCO₂/s_wr = 1,9503 L;
- base de massa: Γ_sf = Π_sf·(ρ_CO₂/ρ_w)/[s_wr(1 − ω_r − c_g)], ρ_CO₂/ρ_w = (44,0095/65,708)/(18,0153/18,116) (V_m do mesmo gás que define c_w, V_w de V01), contra Γ_PQ = n_int·M_CO₂ (kg de CO₂ por kg de água); r_front = Γ_sf/Γ_PQ;
- pré-secagem: δ_sf = 1 − S_l(i+1)/s_wr no passo em que a célula i seca; δ_PQ = 1 − W_{i+1}/W₀ no pacote em que a célula i se aposenta;
- β_f = (v_a − v_dry)/(v_a − v_b); Da_cel = τ_salt·v_dry/dx; c_RH = v_dry/v_C − 1;
- defeito de água: o balanço de água do código tem a identidade exata water_err·|inv_água,0| = ∫φ(C − q)₊dx + (A que sai), deduzida das equações de C e do sal (seção 6.5). O "volume fantasma previsto" é o segundo membro.

## 5. Como reproduzir

```
export OMP_NUM_THREADS=1
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V09_frente_seca_residual
PY=/home/labmec/Documentos/venv-firedrake/bin/python
$PY roda_phreeqc.py                      # gera os .pqi (3 variantes), roda e extrai (~8 min)
$PY roda_saltfines.py --truncamento      # verificacao L = 4 contra L = 8 (~2 min)
$PY roda_saltfines.py --grupo principal S0 dt ddt tau fino --jobs 2   # 64 rodadas; horas (ver tempos em metricas_sf.csv)
$PY roda_saltfines.py --grupo dteff ddt2 --jobs 2                     # revisao 1: 15 rodadas (1,8 h de CPU)
$PY checa_M1.py                          # revisao 1: checagem de M1 (L = 100, N = 200 e 400; ~5 min)
$PY compara.py                           # metricas, veredito.json, figuras, tabelas_leiame.md
```
`v09lib.py` guarda as fórmulas do mapeamento (v_a, v_b, estados) usadas por `roda_saltfines.py` e `compara.py`. No máximo 2 processos do Firedrake por vez. As rodadas existentes são puladas (`--refaz` as refaz).

## 6. Resultados

Foram feitas 79 rodadas do saltfines (64 da execução inicial e 15 da revisão 1; `resultados/sf/`, tabela completa em `resultados/metricas_sf.csv`: 6,0 h de CPU, a mais longa com 29 min), a verificação de truncamento e 3 cadeias PHREEQC mais a ponte. Cortes de Newton: de 0 (c_w = 0,08, τ = 0,2) a 3195 (c_w físico, τ = 0,0125, N = 640); todos registrados em `n_cuts`. As rodadas com corte têm dt efetivo abaixo do teto: em c_w físico o passo é limitado pelos cortes de Newton e não pelo teto da matriz, de modo que o dt a ser reportado é o efetivo (`dt_med` em `metricas_sf.csv`), não o teto. Isso importa para as seções 6.3 e 6.4.

### 6.1 PHREEQC: D3 a 50 °C / 150 atm

Cadeia principal (10 células, 439 pacotes, 3090 simulações, CO₂ total 69 497 mol; `resultados/pq_resumo_base.json`):

| celula | CO2 acumulado na secagem (mol) | intervalo ate a celula i (mol) | delta_PQ da celula i+1 | halita final (mol) | W final (g) |
|---|---|---|---|---|---|
| 1 | 10992 | 9790 | 0,122 | 2,5446 | 1,96 |
| 2 | 20782 | 9746 | 0,127 | 2,5461 | 1,73 |
| 3 | 30528 | 9743 | 0,127 | 2,5454 | 1,84 |
| 4 | 40271 | 9742 | 0,127 | 2,5466 | 1,65 |
| 5 | 50013 | 9742 | 0,127 | 2,5466 | 1,65 |
| 6 | 59755 | 9742 | 0,127 | 2,5466 | 1,65 |
| 7 | 69497 | - | 0,127 | 2,5466 | 1,65 |
| 8 | - | - | - | 0 | 872,6 |
| 9 | - | - | - | 0 | 993,3 |
| 10 | - | - | - | 0 | 999,7 |

- n_int médio (6 intervalos) = 9750,8 mol/kgw, contra 9762,3 mol do analítico (W₀/M_w)(1 − y₀)/y₀ com y₀ = 0,0056538 (V01): −0,117 %. O primeiro intervalo vale 9790 mol (0,3 % acima do analítico) e os demais 9742–9746 mol; a média do regime (intervalos 3 a 6) é 9742,3 mol (−0,205 %). O analítico usa W₀ = 1 kg; cada célula aposentada retém 1,65 g de água (`W_final_kg` em `pq_resumo_base.json`), e com W₀ − W_ret o analítico é 9746,2 mol, contra o qual o regime fica a −0,041 % (`analise_sf.json`, `n_int_regime_sobre_analitico_Wret_menos_1`). Nenhum veredito muda. Critério de 0,3 %: aprovado.
- dn à metade: n_int = 9749,0 mol (−0,019 %); 15 células: resultado idêntico ao de 10 células. Critério de 0,2 %: aprovado. A comparação 15 contra 10 células é fraca por construção: o gás só vai para jusante, de modo que as 10 primeiras células recebem a mesma sequência de pacotes nos dois casos; ela só confirma que o estado da cadeia a jusante não retroage (e que a parada em 7 células aposentadas não depende do comprimento).
- Balanço global de água: 395,32 mol saíram como H₂O(g) e 395,34 mol foram perdidos pelas células (−6·10⁻⁵).
- Pré-secagem: quando a célula i seca, a célula i+1 já perdeu δ_PQ = 12,2 % (célula 1) a 12,7 % (células 2 a 7, valor de regime 0,1272) da água. A previsão da matriz era cerca de 10 % (a partir de y_sat/y₀ = 0,819; medido: 0,826); a previsão subestima o efeito medido.
- Ponte: o D3 da bateria (60 °C, 148,04 atm, 2 m) rerodado dá intervalos de 7975,6 e 7953,0 mol (M2: 7974,9 e 7954,0) e perda a jusante de 12,24 % (M2: 12,18 %). `resultados/pq_ponte_bateria.json`.
- Geração: a rodada contínua do caso principal exigiu reduzir à metade o dn de 3 pacotes (60, 239 e 300) por não convergência do PHREEQC (`resultados/pq_geracao_base.json`); o caso dn100 não precisou de reduções. As diferenças entre o laço de geração e o `.pqi` único são ≤ 10⁻⁶ kg em W e ≤ 10⁻⁵ mol em halita (limite de impressão do `SELECTED_OUTPUT`).

![cadeia PHREEQC](figuras/fig6_phreeqc_cadeia.png)

### 6.2 saltfines: consistência com a Rankine-Hugoniot

- **c_RH.** Maior |c_RH| = 1,3·10⁻³ (S1, c_w = 0,08, τ = 0,2, N = 320, onde os quatro estimadores de v_dry diferem de 9·10⁻⁴; o máximo é o mesmo nas 79 rodadas, as 15 da revisão 1 não o alteram); na malha mais fina de cada configuração, |c_RH| ≤ 3,2·10⁻⁴ (S1) e 1,2·10⁻⁴ (S0). A auditoria recalculou com outro critério de platô: 1,3·10⁻³ no máximo geral e 6,1·10⁻⁴ na malha mais fina; todos ≪ 1 %. Critério de 1 %: aprovado. O fluxo de CO₂ e o flash são consistentes com o estado seco que o código produz, em todas as rodadas.
- **Faixa [v_b, v_a].** 77 das 79 rodadas ficam dentro da faixa (as 15 da revisão 1 ficam todas dentro). Duas ficam acima de v_a por 0,007 % (c_w físico, τ = 0,0125, N = 160) e 0,03 % (c_w = 0,08, τ = 0,0125, N = 80, β_f = −0,004), menos que a dispersão entre os quatro estimadores de velocidade (2,7·10⁻⁶ e 6·10⁻⁴ em valor absoluto, respectivamente). O critério estrito reprova (classe D, ruído do ajuste e discretização da posição da frente); com a dispersão dos estimadores como incerteza, todas passam.
- **β_f contra τ.** β_f decresce monotonamente com τ em todas as 12 séries de três níveis a dx fixo (tabela abaixo). A velocidade tende a v_a quando τ → 0 (v_dry/v_a = 0,99 a 1,00 em τ = 0,0125 nas malhas mais grossas), e isso é exatamente a mudança do estado seco que o código produz: C/q nas células secas vai de 1,0000 (τ = 0,0125, N = 80; estado do limite a) a 1,058 no pior caso (estado do limite b em parte). O critério da matriz pede β_f → 0 monotonamente com τ → 0; foi verificada a monotonicidade e, onde β_f(0,0125) ainda é apreciável, a razão β_f(0,0125)/β_f(0,05) é 0,52 (S0, N = 320) e 0,40 (S1, c_w = 0,08, N = 320), compatível com queda geométrica a zero, que não foi demonstrada com só três níveis (`resultados/tabelas_leiame.md`, tabela `razoes_tau`). As séries de τ também têm dt efetivo menor nos τ pequenos (mais cortes), e dt menor aumenta β_f (seção 6.3): a monotonicidade medida é, por isso, conservadora.
- **Teto de sal.** teto_1D ∈ [0,99986; 1,0000]: o desvio máximo é 1,4·10⁻⁴ (S0, c_g = 0,16, N = 320). Critério de 10⁻³: aprovado.
- **Salmoura à frente.** S_l/s_wr nas células a mais de 2,5 células da frente é 1 (mínimo 0,9999999999999988) em todas as rodadas.

| conj | c_w | c_g | N | beta_f em tau = 0,2; 0,05; 0,0125 | monotono |
|---|---|---|---|---|---|
| S0 | 0,08 | 0 | 80 | 0,637 > 0,25 > 0,00747 | sim |
| S0 | 0,08 | 0 | 160 | 0,711 > 0,37 > 0,0751 | sim |
| S0 | 0,08 | 0 | 320 | 0,761 > 0,435 > 0,228 | sim |
| S1 | 0,001559 | 0,0263 | 80 | 0,078 > 0,00348 > 0,00109 | sim |
| S1 | 0,001559 | 0,0263 | 160 | 0,163 > 0,0254 > -0,00117 | sim |
| S1 | 0,001559 | 0,0263 | 320 | 0,292 > 0,0708 > 0,00588 | sim |
| S1 | 0,005 | 0,0263 | 160 | 0,358 > 0,095 > 0,00351 | sim |
| S1 | 0,02 | 0,0263 | 160 | 0,484 > 0,247 > 0,0133 | sim |
| S1 | 0,08 | 0 | 160 | 0,673 > 0,287 > 0,0248 | sim |
| S1 | 0,08 | 0,0263 | 80 | 0,572 > 0,163 > -0,00432 | sim |
| S1 | 0,08 | 0,0263 | 160 | 0,669 > 0,285 > 0,0263 | sim |
| S1 | 0,08 | 0,0263 | 320 | 0,707 > 0,36 > 0,145 | sim |

### 6.3 Posição na faixa e dependência de dx, τ e c_w

v_dry (S1, c_g = 0,0263, τ = 0,2) fica entre v_b e v_a e se afasta de v_a para v_b quando dx diminui. Os valores da tabela abaixo são os da execução com o teto de dt da matriz, **sem convergência em dt** (a dependência em dt está nas tabelas seguintes e é do mesmo tamanho que a dependência em dx):

| c_w | N = 80 | N = 160 | N = 320 | N = 640 | v_b | v_a |
|---|---|---|---|---|---|---|
| 0,08 (β_f) | 0,47365 (0,572) | 0,47076 (0,669) | 0,46962 (0,707) | 0,46808 (0,758) | 0,46082 | 0,49083 |
| 0,0015588 (β_f) | 0,010164 (0,078) | 0,010107 (0,163) | 0,010021 (0,292) | 0,0099272 (0,434) | 0,0095512 | 0,010216 |

(`resultados/metricas_sf.csv`; as demais rodadas estão em `resultados/tabelas_leiame.md`.)

- A ordem observada de v_dry em dx a τ fixo é pequena e instável: entre −1,95 e 1,65 nas séries de três malhas (tabela abaixo); nas séries de τ = 0,0125, v_dry ≈ v_a e as diferenças são menores que o ruído do ajuste (ordem sem significado). Para τ = 0,2 e c_w físico a ordem é negativa (−0,60): as diferenças crescem a cada refino (5,7·10⁻⁵; 8,6·10⁻⁵; 9,4·10⁻⁵). Não há faixa assintótica nas malhas testadas (Da_cel = τ·v_dry/dx chega a 0,32 com N = 640 no c_w físico), e o limite de Richardson não é interpretável. O limite dx → 0 a τ fixo vai para v_b, como a matriz antecipa; o que se mede é o caminho até lá.
- **Dependência de dt (revisão 1).** A primeira versão deste teste reportava "dt à metade em c_w físico: v_dry muda 0,003 a 0,014 %" usando um teto de dt de 0,25 contra 0,5. A auditoria mostrou que isso não reduziu o passo: com c_w físico o passo é limitado pelos cortes de Newton e não pelo teto. A razão do dt efetivo (dt_med da rodada contra dt_med da base) foi 0,71 (N = 80), 0,86 (N = 160) e 1,01 (N = 320), e nos passos em que uma célula seca o dt até cresceu (N = 160: 0,055 para 0,061; N = 320: 0,039 para 0,049). Aquela métrica foi invalidada (a linha continua no veredito, marcada como tal) e substituída pelas rodadas do grupo `dteff`, com teto absoluto de 0,08; 0,04 e 0,02 e o dt efetivo medido. Na tabela, "razão do teto" é a razão dos tetos e "razão do dt efetivo" é dt_med contra dt_med da base; a linha com teto 0,25 de cada N (80; 160; 320) é a rodada antiga.

| N | teto de dt | razao do teto | dt_med | razao do dt efetivo | cortes | v_dry (base) | v_dry | variacao | beta_f (base) | beta_f |
|---|---|---|---|---|---|---|---|---|---|---|
| 80 | 0,25 | 0,5 | 0,194 | 0,71 | 175 | 0,0101639 | 0,0101636 | -0,00333 % | 0,078 | 0,0785 |
| 80 | 0,08 | 0,16 | 0,0777 | 0,28 | 71 | 0,0101639 | 0,0101622 | -0,0167 % | 0,078 | 0,0805 |
| 80 | 0,04 | 0,08 | 0,0399 | 0,15 | 15 | 0,0101639 | 0,0101565 | -0,0733 % | 0,078 | 0,0892 |
| 80 | 0,02 | 0,04 | 0,02 | 0,073 | 0 | 0,0101639 | 0,0101529 | -0,109 % | 0,078 | 0,0946 |
| 160 | 0,25 | 0,5 | 0,158 | 0,86 | 342 | 0,0101073 | 0,0101059 | -0,0141 % | 0,163 | 0,165 |
| 160 | 0,08 | 0,16 | 0,0761 | 0,41 | 131 | 0,0101073 | 0,0101021 | -0,052 % | 0,163 | 0,171 |
| 160 | 0,04 | 0,08 | 0,0399 | 0,22 | 14 | 0,0101073 | 0,010096 | -0,112 % | 0,163 | 0,18 |
| 160 | 0,02 | 0,04 | 0,02 | 0,11 | 0 | 0,0101073 | 0,0100881 | -0,19 % | 0,163 | 0,192 |
| 320 | 0,25 | 0,5 | 0,122 | 1 | 675 | 0,0100215 | 0,010021 | -0,00478 % | 0,292 | 0,293 |
| 320 | 0,08 | 0,16 | 0,0715 | 0,59 | 290 | 0,0100215 | 0,0100047 | -0,168 % | 0,292 | 0,318 |
| 320 | 0,04 | 0,08 | 0,0396 | 0,33 | 55 | 0,0100215 | 0,00999675 | -0,247 % | 0,292 | 0,33 |
| 320 | 0,02 | 0,04 | 0,02 | 0,17 | 1 | 0,0100215 | 0,00998542 | -0,36 % | 0,292 | 0,347 |
| 640 | 0,04 | 0,08 | 0,0394 | 0,48 | 87 | 0,00992723 | 0,00988782 | -0,397 % | 0,434 | 0,493 |
| 640 | 0,02 | 0,04 | 0,02 | 0,24 | 0 | 0,00992723 | 0,00986838 | -0,593 % | 0,434 | 0,523 |

(`resultados/analise_sf.json`, chaves `dt_meio` e `dt_efetivo`.) Com o dt efetivo realmente reduzido, v_dry cai a cada redução em todas as malhas, e β_f cresce:

- no dt efetivo mais próximo da metade em cada malha (razões 0,28; 0,41; 0,59; 0,48 para N = 80; 160; 320; 640), a maior variação de v_dry é −0,40 % (N = 640), dentro do critério de 0,5 % da matriz, mas cerca de 28 vezes a variação máxima reportada na primeira versão (0,014 %). Critério: aprovado;
- reduzindo mais (razão 0,24 em N = 640), a variação chega a −0,59 %: v_dry não está convergido em dt ao nível de 0,5 % em N = 640. O critério da matriz vale para o passo à metade e não para reduções maiores; o valor fica registrado;
- β_f em N = 640 sobe de 0,434 (dt médio 0,082) para 0,493 (0,039) e 0,523 (0,020). Em cada malha, β_f é monótono crescente quando dt cai. O incremento por redução à metade diminui com dt (N = 640: +0,059, depois +0,030), como numa convergência de ordem próxima de 1. A extrapolação de ordem 1 com os dois menores dt dá β_f(dt → 0) = 0,10; 0,20; 0,36; 0,55 para N = 80; 160; 320; 640 (ajuste de três pontos, onde a série é monótona e côncava: 0,103 e 0,559 em N = 80 e 640, p = 0,74 e 0,88). Os valores medidos ao dt da matriz (0,078; 0,163; 0,292; 0,434) são portanto **limites inferiores**, e β_f = 0,434 em N = 640 não está convergido em dt (limite inferior medido: 0,523).
- As rodadas da auditoria (teto 0,05 em N = 320: v_dry −0,26 %, β_f 0,332; teto 0,04 em N = 640: −0,40 %, 0,494) concordam com as daqui: a rodada N = 640, teto 0,04 reproduz a da auditoria (7461 passos, 87 cortes, v_dry = 0,0098878).

A tabela por rodada, com o dt dos passos em que as células secam, e as extrapolações:

| N | rodada | dt_med | dt nos passos de secagem | v_dry | beta_f | cortes |
|---|---|---|---|---|---|---|
| 80 | S1_cw0.00155879_cg0.0263_tau0.2_N80_dt0.04 | 0,02 | 0,02 | 0,0101529 | 0,0946 | 0 |
| 80 | S1_cw0.00155879_cg0.0263_tau0.2_N80_dt0.08 | 0,0399 | 0,04 | 0,0101565 | 0,0892 | 15 |
| 80 | S1_cw0.00155879_cg0.0263_tau0.2_N80_dt0.16 | 0,0777 | 0,0759 | 0,0101622 | 0,0805 | 71 |
| 80 | S1_cw0.00155879_cg0.0263_tau0.2_N80 | 0,273 | 0,0845 | 0,0101639 | 0,078 | 245 |
| 80 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,0101493 | 0,1 | - |
| 80 | extrapolacao dt -> 0, ajuste v0 + a dt^p (p = 0,745) | 0 | - | 0,0101475 | 0,103 | - |
| 160 | S1_cw0.00155879_cg0.0263_tau0.2_N160_dt0.04 | 0,02 | 0,02 | 0,0100881 | 0,192 | 0 |
| 160 | S1_cw0.00155879_cg0.0263_tau0.2_N160_dt0.08 | 0,0399 | 0,0395 | 0,010096 | 0,18 | 14 |
| 160 | S1_cw0.00155879_cg0.0263_tau0.2_N160_dt0.16 | 0,0761 | 0,0584 | 0,0101021 | 0,171 | 131 |
| 160 | S1_cw0.00155879_cg0.0263_tau0.2_N160 | 0,184 | 0,055 | 0,0101073 | 0,163 | 469 |
| 160 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,0100802 | 0,204 | - |
| 320 | S1_cw0.00155879_cg0.0263_tau0.2_N320_dt0.04 | 0,02 | 0,0199 | 0,00998542 | 0,347 | 1 |
| 320 | S1_cw0.00155879_cg0.0263_tau0.2_N320_dt0.08 | 0,0396 | 0,0374 | 0,00999675 | 0,33 | 55 |
| 320 | S1_cw0.00155879_cg0.0263_tau0.2_N320_dt0.16 | 0,0715 | 0,0461 | 0,0100047 | 0,318 | 290 |
| 320 | S1_cw0.00155879_cg0.0263_tau0.2_N320 | 0,12 | 0,0394 | 0,0100215 | 0,292 | 907 |
| 320 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,00997385 | 0,364 | - |
| 640 | S1_cw0.00155879_cg0.0263_tau0.2_N640_dt0.04 | 0,02 | 0,02 | 0,00986838 | 0,523 | 0 |
| 640 | S1_cw0.00155879_cg0.0263_tau0.2_N640_dt0.08 | 0,0394 | 0,0376 | 0,00988782 | 0,493 | 87 |
| 640 | S1_cw0.00155879_cg0.0263_tau0.2_N640 | 0,0823 | 0,0478 | 0,00992723 | 0,434 | 1311 |
| 640 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,00984831 | 0,553 | - |
| 640 | extrapolacao dt -> 0, ajuste v0 + a dt^p (p = 0,876) | 0 | - | 0,00984439 | 0,559 | - |

![β_f contra dt](figuras/fig9_betaf_dt.png)

- **Dependência de dt em c_w = 0,08 (S1, c_g = 0,0263, τ = 0,2).** As rodadas `ddt` (N = 80 e 160, dt = 0,0198; 0,005; 0,00125) e `ddt2` (N = 320 e 640, mesmos dt) mostram que v_dry e β_f dependem fortemente de dt, tanto quanto de dx, e isso não constava da primeira versão:

| N | rodada | dt_med | dt nos passos de secagem | v_dry | beta_f | cortes |
|---|---|---|---|---|---|---|
| 80 | S1_cw0.08_cg0.0263_tau0.2_N80_dt0.0625 | 0,00125 | 0,00125 | 0,469864 | 0,699 | 0 |
| 80 | S1_cw0.08_cg0.0263_tau0.2_N80_dt0.25 | 0,005 | 0,005 | 0,470804 | 0,667 | 0 |
| 80 | S1_cw0.08_cg0.0263_tau0.2_N80 | 0,0198 | 0,0199 | 0,473651 | 0,572 | 0 |
| 80 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,46955 | 0,709 | - |
| 80 | extrapolacao dt -> 0, ajuste v0 + a dt^p (p = 0,806) | 0 | - | 0,469407 | 0,714 | - |
| 160 | S1_cw0.08_cg0.0263_tau0.2_N160_dt0.0625 | 0,00125 | 0,00125 | 0,466551 | 0,809 | 0 |
| 160 | S1_cw0.08_cg0.0263_tau0.2_N160_dt0.25 | 0,005 | 0,005 | 0,467564 | 0,775 | 0 |
| 160 | S1_cw0.08_cg0.0263_tau0.2_N160 | 0,0198 | 0,02 | 0,470757 | 0,669 | 0 |
| 160 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,466214 | 0,82 | - |
| 160 | extrapolacao dt -> 0, ajuste v0 + a dt^p (p = 0,835) | 0 | - | 0,466088 | 0,824 | - |
| 320 | S1_cw0.08_cg0.0263_tau0.2_N320_dt0.0625 | 0,00125 | 0,00125 | 0,464373 | 0,881 | 0 |
| 320 | S1_cw0.08_cg0.0263_tau0.2_N320_dt0.25 | 0,005 | 0,005 | 0,46552 | 0,843 | 0 |
| 320 | S1_cw0.08_cg0.0263_tau0.2_N320 | 0,0198 | 0,02 | 0,469616 | 0,707 | 0 |
| 320 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,463991 | 0,894 | - |
| 320 | extrapolacao dt -> 0, ajuste v0 + a dt^p (p = 0,925) | 0 | - | 0,463933 | 0,896 | - |
| 640 | S1_cw0.08_cg0.0263_tau0.2_N640_dt0.0625 | 0,00125 | 0,00125 | 0,463074 | 0,925 | 0 |
| 640 | S1_cw0.08_cg0.0263_tau0.2_N640_dt0.25 | 0,005 | 0,005 | 0,46432 | 0,883 | 0 |
| 640 | S1_cw0.08_cg0.0263_tau0.2_N640 | 0,0198 | 0,02 | 0,46808 | 0,758 | 0 |
| 640 | extrapolacao dt -> 0, ordem 1 (dois menores dt) | 0 | - | 0,462659 | 0,939 | - |
| 640 | extrapolacao dt -> 0, ajuste v0 + a dt^p (p = 0,803) | 0 | - | 0,462464 | 0,945 | - |

  Entre dt = 0,0198 e 0,00125, v_dry muda −0,80 % (N = 80), −0,90 % (N = 160), −1,11 % (N = 320) e −1,07 % (N = 640), contra −1,18 % de N = 80 a 640 a dt = 0,0198 e −1,45 % a dt = 0,00125. As variações por dx e por dt têm a mesma ordem de grandeza, e a ordem observada em dt é 0,8 a 0,9. Os β_f citados antes para c_w = 0,08 (0,57 a 0,76) estão no dt do teto e **não estão convergidos**: extrapolados para dt → 0 (ordem 1), valem 0,71; 0,82; 0,89; 0,94 para N = 80; 160; 320; 640, isto é, os valores convergidos em dt são maiores e o refino de dx a dt → 0 continua empurrando v_dry para v_b (0,46082).
- **β_f contra Da_cel e c_w.** A figura `figuras/fig2_betaf_Da.png` mostra β_f maior em c_w maior com o mesmo Da_cel, mas essa leitura mistura c_w com dt/T e dt/τ. Com T = φ₀·dx/u (tempo de enchimento da célula), dt_med/T vale 18; 25; 32; 44 para N = 80 a 640 em c_w físico (dt do teto, limitado por cortes) e 1,3; 2,6; 5,3; 11 em c_w = 0,08 (dt = 0,0198). Como β_f cresce quando dt cai e o dt/T difere entre os dois c_w, a comparação a Da_cel fixo não separa o efeito de c_w; e, em cada c_w, a tendência com dx a dt fixo também altera dt/T e dt/τ. A afirmação de que β_f é maior em c_w maior fica sem sustentação até que se refaça com dt/T fixo. O crescimento de C/q nas células secas com o refino e com c_w (seção 6.4) segue consistente com mais sal ainda dissolvido quando S_l chega a zero.

| (conj, c_w, c_g, tau) | v_dry em N = 80 / 160 / 320 [/ 640] | ordem de v_dry (80-160-320) | ordem de x_dry(t_fim) | v_b | v_a |
|---|---|---|---|---|---|
| (S0, 0.08, 0.0, 0.0125) | 0,51155 / 0,50731 / 0,49776 | -1,18 | -1,05 | 0,44942 | 0,51201 |
| (S0, 0.08, 0.0, 0.05) | 0,49634 / 0,48888 / 0,48477 | 0,857 | 0,753 | 0,44942 | 0,51201 |
| (S0, 0.08, 0.0, 0.2) | 0,47214 / 0,46748 / 0,46436 | 0,579 | 0,751 | 0,44942 | 0,51201 |
| (S0, 0.08, 0.16, 0.2) | 0,55508 / 0,54984 / 0,54636 | 0,593 | 0,689 | 0,52902 | 0,60176 |
| (S1, 0.0015587918200960975, 0.026302484367808097, 0.0125) | 0,010215 / 0,010217 / 0,010212 / 0,010199 | - | -3,69 | 0,0095512 | 0,010216 |
| (S1, 0.0015587918200960975, 0.026302484367808097, 0.2) | 0,010164 / 0,010107 / 0,010021 / 0,0099272 | -0,6 | -0,561 | 0,0095512 | 0,010216 |
| (S1, 0.08, 0.026302484367808097, 0.2) | 0,47365 / 0,47076 / 0,46962 / 0,46808 | 1,34 | 0,844 | 0,46082 | 0,49083 |
| (S1, 0.0015587918200960975, 0.0, 0.2) | 0,0098999 / 0,0098476 / 0,0097765 | -0,445 | -0,46 | 0,0093003 | 0,0099474 |
| (S1, 0.005, 0.0, 0.2) | 0,031396 / 0,0311 / 0,030838 | 0,169 | 0,0793 | 0,029751 | 0,031815 |
| (S1, 0.02, 0.0, 0.2) | 0,12231 / 0,12179 / 0,12163 | 1,65 | 1,76 | 0,11761 | 0,12567 |
| (S1, 0.08, 0.0, 0.2) | 0,46192 / 0,45902 / 0,45738 | 0,828 | 0,89 | 0,44942 | 0,47874 |
| (S1, 0.005, 0.026302484367808097, 0.2) | 0,032208 / 0,031913 / 0,031657 | 0,209 | 0,165 | 0,030551 | 0,03267 |
| (S1, 0.02, 0.026302484367808097, 0.2) | 0,12553 / 0,125 / 0,1248 | 1,39 | 1,75 | 0,12074 | 0,12901 |
| (S1, 0.0015587918200960975, 0.026302484367808097, 0.05) | 0,010213 / 0,010199 / 0,010169 | -1,05 | -0,972 | 0,0095512 | 0,010216 |
| (S1, 0.08, 0.026302484367808097, 0.0125) | 0,49096 / 0,49004 / 0,48649 | -1,95 | -2,2 | 0,46082 | 0,49083 |
| (S1, 0.08, 0.026302484367808097, 0.05) | 0,48594 / 0,48228 / 0,48003 | 0,7 | 0,525 | 0,46082 | 0,49083 |

![posição da frente](figuras/fig1_posicao_frente.png)
![velocidade contra a malha](figuras/fig3_velocidade_malha.png)
![β_f contra Da_cel](figuras/fig2_betaf_Da.png)

### 6.4 Achado de modelo: β_f na malha mais fina com τ = 0,2 e c_w físico (S2)

β_f = 0,078; 0,163; 0,292; 0,434 em N = 80; 160; 320; 640 ao dt da matriz. O limiar da matriz é 0,1. Na malha mais fina β_f = 0,434 > 0,1: **a velocidade da frente seca depende de dx e de τ pelo artefato de contabilidade de volume** (classe M, H3 com causa identificada; **achado de modelo, e não defeito de implementação**: a decisão D3 do autor, de 13/10/2026, mantém a classe M e declara que ele não aciona a regra 2.7 contra o V09). Esses valores não estão convergidos em dt: são limites inferiores, porque β_f cresce quando dt cai (seção 6.3: 0,523 no menor dt testado em N = 640, cerca de 0,55 extrapolado para dt → 0, e 0,10; 0,20; 0,36 em N = 80; 160; 320). A conclusão fica mais forte com a redução do passo: β_f > 0,1 já em N = 160 (0,163 ao dt da matriz, 0,192 ao menor dt) e a tendência com o refino de dx se mantém a dt → 0.

O mecanismo mede-se diretamente: o Y que sobra numa célula que chega a S_l = 0 cristaliza depois e ocupa poro já cheio de CO₂ (q = 1 − A − P cai abaixo de C, z fica saturado em 1), de modo que C/q > 1 nas células secas (1,0025; 1,0057; 1,0102; 1,0154 em N = 80 a 640) e o CO₂ expulso é menor que o de v_a. Em consequência, Π_sf cresce e r_front sai de 1,013 (N = 80) para 1,038 (N = 640) (seção 6.6). Pela matriz, o skin dos resultados armazenados (v3: τ = 0,2, c_w = 0,08, mesmas equações, mas salmoura móvel, que este teste não reproduz) carrega esse viés. Com salmoura imóvel e c_w = 0,08, β_f = 0,57 a 0,76 (S1) no dt do teto, 0,71 a 0,94 extrapolado para dt → 0, e 0,64 a 0,76 em S0, c_g = 0, no dt do teto (S0 não foi refeito com dt menor; a mesma tendência de S1 é esperada e não foi medida). A reprodução do preliminar (S0, c_g = 0, τ = 0,2) dá 0,4721 e 0,4675 em dx = 0,05 e 0,025 contra 0,4723 e 0,4673 do preliminar (L = 10, outra janela de ajuste). A checagem de M1 (S0, c_g = 0, L = 100, v pelo inventário de água, t = 10 a 30) dá 0,5070 (N = 200, dx = 0,5) e 0,4952 (N = 400, dx = 0,25), contra 0,508 e 0,496 de M1 (−0,2 % nos dois; `resultados/m1_check.json`), com β_f = 0,08 e 0,27 (v_a = 0,5120, v_b = 0,4494).

Contraste com o v3 armazenado (salmoura móvel; `M4_resultados_existentes.md`): v_dry = 0,536 por unidade de tempo (ajuste em t ≥ 3), 6,33 a 6,37 PV de CO₂ por PV seco, e Rankine-Hugoniot com os estados lidos nos campos dando 0,468 (φ₀ nos dois lados) e 0,558 a 0,600 (φ medido); a medida cai entre os dois. Não há razão numérica a calcular com este teste: o v3 tem salmoura móvel, outro conjunto de parâmetros e estados à frente diferentes, e o β_f daqui usa v_a e v_b da salmoura imóvel. Fica como contexto da matriz, não como comparação.

### 6.5 Defeito de água e volume fantasma

Do código: a água não tem equação própria, W = φ(S_g·w_g + S_l(1 − χ) − Y). Quando C ≤ q o flash dá W = φ(q − C − Y); quando C > q, z satura em 1, w_g = 0 e W = −φY, isto é, W = φ(q − C − Y) + φ(C − q)₊. Usando as conservações de C e de sal (Y + A + Sa) com o influxo de água nulo, o defeito do balanço fica

water_err · |inv_água,0| = ∫φ(C − q)₊ dx + (A que sai do domínio).

A segunda parcela é nula aqui (ψ_l = 0 na salmoura residual). Em todas as rodadas com fantasma, o water_err medido coincide com o segundo membro a 3,1·10⁻⁸ (relativo, pior caso) — critério de 5 %: aprovado; duas rodadas (τ = 0,0125 em N pequeno, c_w = 0,08 e c_w físico) têm fantasma de 10⁻¹³ e ficam fora da razão. water_err chega a 6,67 % (S0, c_g = 0, c_w = 0,08, τ = 0,2, N = 320); S1 com c_w = 0,08, c_g = 0,0263, τ = 0,2 e N = 640 tem 3,33 %. A equação mostra que o defeito de água do saltfines é exatamente o volume de CO₂ que não cabe no poro: não há outra fonte.

![defeito de água](figuras/fig5_defeito_agua.png)
![perfis](figuras/fig4_perfis.png)

### 6.6 CO₂ por volume seco contra o PHREEQC

Previsões de S2 (c_g = 0,0263, ω_r = 0,06342): Π_a = 326,3 e Π_b = 349,0 PV de CO₂ por PV seco; Π_PQ = 328,5 (n_int medido 9750,8 mol); Π_a/Π_PQ = 0,9932 (matriz: 0,992), diferença estrutural (E) de base de volume da água (cristal contra volume aparente do sal). Γ_PQ = 429,1 kg CO₂ por kg de água.

r_front = Γ_sf/Γ_PQ (base de massa), c_w = y₀:

| N | τ = 0,2 | τ = 0,05 | τ = 0,0125 |
|---|---|---|---|
| 80 | 1,0134 (β_f 0,078) | 1,0085 (0,003) | 1,0083 (0,001) |
| 160 | 1,0191 (0,163) | 1,0099 (0,025) | 1,0082 (−0,001) |
| 320 | 1,0278 (0,292) | 1,0129 (0,071) | 1,0086 (0,006) |
| 640 | 1,0375 (0,434) | – | 1,0099 (0,025) |

No regime β_f < 0,05 (6 rodadas), r_front ∈ [1,0082; 1,0099], dentro de [0,99; 1,02]; em PV, 0,993–0,995. A diferença de 0,8–1,0 % sobre 1 tem duas partes: 0,71 % entre o Γ_a em forma fechada (ρ_CO₂/ρ_w = 0,6735, c_w e D_a) e o analítico do PHREEQC (Γ_a/Γ_PQ,analítico = 1,00705), e 0,12 % do n_int medido abaixo do analítico. Os 0,71 % se decompõem em 0,57 % do fator 1/(1 − y₀) = 1,00569 (no fechamento do saltfines o vapor não ocupa volume de gás, e o CO₂ injetado por mol de água removida é 1/y, contra (1 − y)/y no PHREEQC) e 0,14 % (fator 1,00136) do vapor à frente, c_w(1 − s_wr), que entra em D_a mas não no denominador de Γ (`analise_sf.json`, `decomp_r_fechada`). O deslocamento para v_b, sem contrapartida no PHREEQC (que conserva água), leva r_front a 1,038 em N = 640, τ = 0,2 (e, como β_f cresce quando dt cai, mais ainda com dt menor). O regime β_f < 0,05 foi escolhido com o dt efetivo de cada rodada, que nas rodadas de τ pequeno é limitado por cortes; refinar dt eleva β_f, mas o r_front da tabela acima só passa de 1,02 com β_f acima de cerca de 0,17 (β_f = 0,163 dá 1,0191), de modo que o critério [0,99; 1,02] continua satisfeito mesmo que β_f das rodadas do regime (≤ 0,025 na rodada do critério) suba bastante com dt menor (não medido: a rodada de τ = 0,0125 em N = 640 tem 3195 cortes). Com c_w declarado (0,08), r_front = 0,02098 (rodada τ = 0,0125, N = 80, β_f = −0,004), contra 0,02098 previsto por Γ_a(0,08)/Γ_PQ e contra a razão simples c_w,físico/c_w = 1/51,3 = 0,01948; a diferença de 7,7 % entre as duas é o termo c_w(1 − s_wr) em D_a/c_w, que o 1/51 ignora (classe C: o saltfines reproduz a própria forma fechada e a diferença vem do valor de c_w).

![r_front](figuras/fig8_rfront.png)

### 6.7 Pré-secagem a jusante

- **PHREEQC**: δ_PQ = 12,7 % em regime (seção 6.1). Classe E.
- **saltfines**: o δ_sf da matriz (S_l/s_wr da célula i+1 no passo em que a célula i chega a S_l < 10⁻⁶) vale 0,0146 no caso S2, τ = 0,2, N = 320 (dt médio 0,12; dt nos passos em que as células secam, 0,039) e 0,06–0,16 em c_w = 0,08 com dt = 0,02. Esse valor mede o passo de tempo, não o fechamento: S_l/s_wr das células a mais de 2,5 células da frente é 1 em todas as rodadas, e o δ_sf cai com dt (c_w = 0,08, τ = 0,2):

| N | rodada | dt medio | delta_sf medido | dt v/(2dx) |
|---|---|---|---|---|
| 80 | S1_cw0.08_cg0.0263_tau0.2_N80_dt0.0625 | 0,00125 | 5,105e-04 | 0,005873 |
| 80 | S1_cw0.08_cg0.0263_tau0.2_N80_dt0.25 | 0,004998 | 0,007029 | 0,02353 |
| 80 | S1_cw0.08_cg0.0263_tau0.2_N80 | 0,01984 | 0,06115 | 0,09399 |
| 160 | S1_cw0.08_cg0.0263_tau0.2_N160_dt0.0625 | 0,00125 | 0,001956 | 0,01166 |
| 160 | S1_cw0.08_cg0.0263_tau0.2_N160_dt0.25 | 0,004998 | 0,0212 | 0,04673 |
| 160 | S1_cw0.08_cg0.0263_tau0.2_N160 | 0,01984 | 0,1607 | 0,1868 |

A ordem em dt entre os dois menores passos é 1,89 (N = 80) e 1,72 (N = 160), contra 1,57 e 1,47 entre os dois maiores. Com dt ≪ T = φ₀·dx/u (tempo de enchimento com CO₂ da célula i depois de seca), o excesso de entrada na célula i+1 cresce com t² e δ_sf cai com ordem 2. O valor no menor dt (0,00125) é 5,1·10⁻⁴ em N = 80 (aprovado, ≤ 10⁻³) e 2,0·10⁻³ em N = 160 (reprovado, classe D: o dt necessário para 10⁻³ não foi atingido). A estimativa dt·v/(2dx) vale só para dt ≫ T e deve usar o dt dos passos em que as células secam, não o dt médio (na primeira versão o veredito citava 0,048 para o S2, N = 320, com o dt médio, 3,3 vezes o medido). Com o dt dos passos de secagem (`dt_sec` em `metricas_sf.csv`), a previsão é 0,0086 contra 0,0093 medido (N = 80), 0,0111 contra 0,0125 (N = 160) e 0,0158 contra 0,0146 (N = 320), o que sustenta a classe D para o δ_sf de S2 (a causa é o passo de tempo, e o valor cai com ele). Em tempo contínuo o δ_sf do fechamento constante é nulo (a célula i+1 só começa a secar quando a i já está em z ≥ 1 − c_w); esse é o resultado da matriz e é consistente com a queda medida, mas o valor 10⁻³ literal não foi alcançado em N = 160.

![pré-secagem](figuras/fig7_presecagem.png)

## 7. Veredito

Gerado de `resultados/veredito.json` após a revisão 1 (33 linhas: 24 aprovadas, 4 reprovadas, 5 apenas registradas, uma delas a métrica "dt à metade por teto", invalidada porque não reduziu o passo efetivo e substituída pela linha seguinte).

| Métrica | Valor | Referência | Critério | Passou | Classe | Nota |
|---|---|---|---|---|---|---|
| `truncamento L=4 contra L=8 (max |dZ| em [0,4], 9 campos, 2 casos)` | 0 | 0 | <= 1e-9 | sim | none [ferramenta] | verificacao propria (rodada antes de V02(d) existir): mesma dx, dt fixo, cw0.08: 0.00e+00; cw0.00155879: 0.00e+00; V02(d) agora aprovado: e_trunc = 4.96e-11 (frente de CO2 em x = 13,78; V02_tracador/resultados/veredito.json); frentes desta verificacao so chegam a x = 1,375 e 0,225 |
| `PHREEQC: n_int medio contra analitico (W0/M_w)(1-y0)/y0` | -0.0011739 | 0 | |n_int/analitico - 1| <= 0,3 % | sim | none | n_int = 9750.8 mol (6 intervalos), analitico 9762.3 mol, y0 = 0.005654 |
| `PHREEQC: dn a metade, variacao de n_int` | -1.880e-04 | 0 | < 0,2 % | sim | none | dnmax 100 e fracao 0,1: n_int = 9749.0 mol contra 9750.8 |
| `PHREEQC: 15 contra 10 celulas, variacao de n_int` | 0 | 0 | < 0,2 % | sim | none | n_int = 9750.8 mol contra 9750.8; delta_PQ medio 0.1272 contra 0.1272 |
| `ponte: D3 da bateria rerodado, intervalos 1 e 2 contra M2` | 1.257e-04 | 0 | <= 0,1 % | sim | none [ferramenta] | 7975.6 e 7953.0 mol contra 7974.9 e 7954.0 (M2) |
| `ponte: D3 da bateria, perda de agua a jusante quando a celula 1 seca` | 0.1224 | 0.1218 | |dif| <= 0,001 (absoluto) | sim | none [ferramenta] | 12,18 % em M2 |
| `PHREEQC: balanco global de agua (H2O que sai x agua perdida pelas celulas)` | -6.053e-05 | 0 | <= 1 % | sim | none | 395.32 mol saiu, 395.34 mol perdidos |
| `c_RH maximo |v_dry/v_C - 1|, malha mais fina de cada configuracao (S1)` | -3.167e-04 | 0 | |c_RH| <= 1 % | sim | none | pior caso S1_cw0.02_cg0.0263_tau0.2_N320; v_C com phi_b C_b e F_b medidos nas celulas secas |
| `c_RH maximo, conjunto S0 (ligacao com M1), malha mais fina` | 1.170e-04 | 0 | |c_RH| <= 1 % | sim | none | pior caso S0_cw0.08_cg0_tau0.2_N320 |
| `v_dry dentro de [v_b, v_a] em todas as rodadas (estrito)` | 2 | 0 | v_b <= v_dry <= v_a | **não** | D | 2 de 79 fora: S1_cw0.00155879_cg0.0263_tau0.0125_N160, S1_cw0.08_cg0.0263_tau0.0125_N80 |
| `v_dry dentro de [v_b, v_a], com a dispersao dos 4 estimadores como incerteza` | 0 | 0 | v_b - u <= v_dry <= v_a + u | sim | none | incerteza = max-min dos ajustes (S_l = s_wr/2, 2 sl_film, 1e-6 e integral) |
| `beta_f decresce monotonamente com tau a dx fixo (series de 3 niveis)` | 12 | 12 | beta_f(0,2) > beta_f(0,05) > beta_f(0,0125) | sim | none | 12 de 12 series monotonas |
| `teto_1D, maior |teto_1D - 1| entre as rodadas` | 1.384e-04 | 0 | |teto_1D - 1| <= 1e-3 | sim | none | pior caso S0_cw0.08_cg0.16_tau0.2_N320 (teto_1D = 0.999862) |
| `water_err contra o volume fantasma previsto, maior desvio relativo` | 3.109e-08 | 0 | <= 5 % | sim | none | pior caso S1_cw0.02_cg0.0263_tau0.0125_N160: water_err 0.000658853, previsto 0.000658853; identidade exata water_err*|inv0| = int phi (C-q)+ dx + A efluente |
| `ACHADO: beta_f, S2 (c_w fisico, c_g 0,0263), tau 0,2, malha mais fina` | 0.43417 | 0.1 | reportado; beta_f > 0,1 e achado de modelo (H3) | **não** | M | beta_f por N ao dt da matriz: N=80: 0.078, N=160: 0.163, N=320: 0.292, N=640: 0.434; NAO convergido em dt: e limite inferior (beta_f cresce quando dt cai; ver linhas de dt efetivo) Decisao do autor D3 (13/10/2026): classe M mantida, como achado de modelo (hipotese H3, sal fantasma e defeito de agua), nao defeito de implementacao; a regra 2.7 trata dos testes que verificam o codigo (V09 LEIAME 6.4). |
| `dt a metade por teto (0,25) em c_w = 0,001559: maior variacao de v_dry [INVALIDADA: nao reduziu o dt efetivo]` | 1.406e-04 | 0 | < 0,5 % (so vale se o dt efetivo cair a metade) | registrado | none | razao do dt efetivo (dt_med): N=80: 0.71 (v_dry -0.003 %); N=160: 0.86 (v_dry -0.014 %); N=320: 1.01 (v_dry -0.005 %); metrica substituida pelas rodadas com dt efetivo reduzido (linha seguinte) |
| `dt efetivo a ~metade em c_w = 0,001559 (rodada de razao dt_med mais proxima de 0,5 em cada malha): maior variacao de v_dry` | 0.0039704 | 0 | < 0,5 % | sim | none | N=80: razao dt_med 0.28, v_dry -0.017 %, beta_f 0.078 -> 0.081; N=160: razao dt_med 0.41, v_dry -0.052 %, beta_f 0.163 -> 0.171; N=320: razao dt_med 0.59, v_dry -0.168 %, beta_f 0.292 -> 0.318; N=640: razao dt_med 0.48, v_dry -0.397 %, beta_f 0.434 -> 0.493; todas as rodadas em resultados/analise_sf.json (dt_efetivo) |
| `dt efetivo reduzido em c_w = 0,001559: maior variacao de v_dry entre todas as rodadas dteff (razao dt_med de 0,07 a 0,6)` | 0.0059281 | 0 | registrado | registrado | D | N=80 razao 0.28: -0.02 %; N=80 razao 0.15: -0.07 %; N=80 razao 0.07: -0.11 %; N=160 razao 0.41: -0.05 %; N=160 razao 0.22: -0.11 %; N=160 razao 0.11: -0.19 %; N=320 razao 0.59: -0.17 %; N=320 razao 0.33: -0.25 %; N=320 razao 0.17: -0.36 %; N=640 razao 0.48: -0.40 %; N=640 razao 0.24: -0.59 % |
| `beta_f (S2, tau 0,2), N=640, no menor dt testado (teto 0,02) e extrapolacao dt -> 0 (Richardson de ordem 1 nos dois menores dt): limite inferior de 0,434` | 0.52272 | 0.43417 | registrado | registrado | M | N=80: dt 0.02: 0.095 dt 0.0399: 0.089 dt 0.0777: 0.081 dt 0.273: 0.078 -> dt0 (ordem 1) 0.100, ajuste de 3 pontos 0.103 (p = 0.74); N=160: dt 0.02: 0.192 dt 0.0399: 0.180 dt 0.0761: 0.171 dt 0.184: 0.163 -> dt0 (ordem 1) 0.204; N=320: dt 0.02: 0.347 dt 0.0396: 0.330 dt 0.0715: 0.318 dt 0.12: 0.292 -> dt0 (ordem 1) 0.364; N=640: dt 0.02: 0.523 dt 0.0394: 0.493 dt 0.0823: 0.434 -> dt0 (ordem 1) 0.553, ajuste de 3 pontos 0.559 (p = 0.88) |
| `dependencia de v_dry em dt em c_w = 0,08 (S1, c_g 0,0263, tau 0,2): maior variacao entre o menor e o maior dt, entre as malhas` | 0.011163 | 0 | registrado | registrado | D | N=80: dt 0.00125: v 0.46986 beta 0.699 dt 0.005: v 0.47080 beta 0.667 dt 0.0198: v 0.47365 beta 0.572 -> dt0 (ordem 1) beta 0.709, ajuste de 3 pontos 0.714 (p = 0.81); N=160: dt 0.00125: v 0.46655 beta 0.809 dt 0.005: v 0.46756 beta 0.775 dt 0.0198: v 0.47076 beta 0.669 -> dt0 (ordem 1) beta 0.820, ajuste de 3 pontos 0.824 (p = 0.84); N=320: dt 0.00125: v 0.46437 beta 0.881 dt 0.005: v 0.46552 beta 0.843 dt 0.0198: v 0.46962 beta 0.707 -> dt0 (ordem 1) beta 0.894, ajuste de 3 pontos 0.896 (p = 0.92); N=640: dt 0.00125: v 0.46307 beta 0.925 dt 0.005: v 0.46432 beta 0.883 dt 0.0198: v 0.46808 beta 0.758 -> dt0 (ordem 1) beta 0.939, ajuste de 3 pontos 0.945 (p = 0.80) |
| `r_front = Gamma_sf/Gamma_PQ (base de massa), c_w = y0, beta_f < 0,05` | 1.0099 | 1 | 0,99 <= r_front <= 1,02 | sim | none | S1_cw0.00155879_cg0.0263_tau0.0125_N640, beta_f = 0.025; em PV r = 0.9948; faixa sobre as 6 rodadas com beta_f < 0,05: 1.0082 a 1.0099 |
| `r_front com c_w declarado 0,08 contra a previsao Gamma_a(0,08)/Gamma_PQ` | 0.020979 | 0.020984 | ~1/51 (classe C); aqui |r/previsao - 1| <= 3 % | sim | C | S1_cw0.08_cg0.0263_tau0.0125_N80: r = 0.02098 (beta_f = -0.004); previsao 0.02098; a razao simples c_w_fisico/c_w = 1/51,3 = 0.01948 fica 7.7 % abaixo porque D_a/c_w inclui a parcela c_w(1 - s_wr) |
| `Pi_a/Pi_PQ (PV de CO2 por PV seco, limite a contra PHREEQC)` | 0.99323 | 0.992 | previsao da matriz 0,992 +- 0,005 | sim | E | Pi_a = 326.3, Pi_b = 349.0, Pi_PQ = 328.5 (n_int medido); diferenca de base de volume da agua (cristal contra volume aparente do sal) |
| `reproducao do preliminar (S0, c_g = 0, tau 0,2, dx = 0.05)` | 0.47214 | 0.47234 | 1 % | sim | none | 00_mapas/preliminares/prel_frente_seca.jsonl (L = 10, outra janela de ajuste) |
| `reproducao do preliminar (S0, c_g = 0, tau 0,2, dx = 0.025)` | 0.46748 | 0.46734 | 1 % | sim | none | 00_mapas/preliminares/prel_frente_seca.jsonl (L = 10, outra janela de ajuste) |
| `checagem de M1 (S0, c_g = 0, L = 100, N = 200, dx = 0.5): v por inventario de agua, t = 10..30` | 0.50703 | 0.508 | 1 % (M1 tem 3 algarismos) | sim | none | M1 reporta 0.508 (3 algarismos); v_a = 0.5120, v_b = 0.4494, beta_f = 0.080; dt_max = 0.02, 0 cortes |
| `checagem de M1 (S0, c_g = 0, L = 100, N = 400, dx = 0.25): v por inventario de agua, t = 10..30` | 0.49518 | 0.496 | 1 % (M1 tem 3 algarismos) | sim | none | M1 reporta 0.496 (3 algarismos); v_a = 0.5120, v_b = 0.4494, beta_f = 0.269; dt_max = 0.02, 0 cortes |
| `delta_sf literal (fim do passo em que a celula i seca), S2, tau 0,2, N=320` | 0.01464 | 0 | <= 1e-3 | **não** | D | dt medio 0.12, dt nos passos de secagem 0.0394; previsto dt_sec v/(2dx) = 0.01579 (com o dt medio daria 0.04823, que nao e o dt dos eventos); maximo 0.062; S_l a jusante (2,5 celulas) = s_wr (min 1.000000 s_wr) |
| `delta_sf no menor dt testado (dt = 0.00125; N=80, c_w = 0,08)` | 5.105e-04 | 0 | <= 1e-3 | sim | none | dt: 0.00125, 0.005, 0.0198; delta_sf: 0.0005, 0.0070, 0.0612; dt v/(2dx) (valido para dt >> T): 0.0059, 0.0235, 0.0940; T = phi0 dx/u = 0.015 |
| `delta_sf: ordem em dt entre os dois menores dt (N=80, c_w = 0,08)` | 1.8922 | 1 | p >= 1 (delta_sf -> 0 com dt -> 0) | sim | none | ordem entre os dois maiores dt: 1.57; a ordem tende a 2 para dt << T (enchimento exponencial da celula i com tempo T) |
| `delta_sf no menor dt testado (dt = 0.00125; N=160, c_w = 0,08)` | 0.0019555 | 0 | <= 1e-3 | **não** | D | dt: 0.00125, 0.005, 0.0198; delta_sf: 0.0020, 0.0212, 0.1607; dt v/(2dx) (valido para dt >> T): 0.0117, 0.0467, 0.1868; T = phi0 dx/u = 0.0075 |
| `delta_sf: ordem em dt entre os dois menores dt (N=160, c_w = 0,08)` | 1.7197 | 1 | p >= 1 (delta_sf -> 0 com dt -> 0) | sim | none | ordem entre os dois maiores dt: 1.47; a ordem tende a 2 para dt << T (enchimento exponencial da celula i com tempo T) |
| `delta_PQ = 1 - W_{i+1}/W0 quando a celula i seca (media das celulas 2 a 6)` | 0.1272 | 0.1 | reportado como diferenca estrutural (E) | registrado | E | celula 1: 0.1225; y_sat/y0 = 0.8259; c_w constante subestima o CO2 para secar a celula da frente e deixa a frente mais abrupta |

Leitura por classe:

- **Código (saltfines)**: a RH com o estado seco medido, o teto de sal, a identidade de água e a monotonicidade em τ passam. O critério estrito da faixa [v_b, v_a] falha por 0,007 e 0,03 % (D, abaixo da incerteza do ajuste). O achado de modelo (β_f = 0,434 > 0,1 ao dt da matriz; limite inferior, não convergido em dt: 0,523 no menor dt testado, cerca de 0,55 para dt → 0) é **classe M** (H3), mas é um **achado de modelo** (a conta de volume do flash), não uma falha de implementação, e por decisão do autor (D3, 13/10/2026) **não aciona a regra 2.7** contra o V09. O critério de 0,5 % para o dt efetivo à metade passa (−0,40 % em N = 640, razão 0,48); em reduções maiores v_dry continua caindo (−0,59 % com razão 0,24).
- **Entre códigos**: r_front ∈ [0,99; 1,02] passa com β_f < 0,05; com c_w declarado o resultado é o previsto (classe C); Π_a/Π_PQ = 0,993 (E).
- **PHREEQC interno**: n_int a 0,12 % do analítico, dn à metade e 15 células, balanço de água e ponte: aprovados.
- **Pré-secagem**: δ_sf literal reprovado por dt (D); δ_PQ = 12,7 % reportado (E).

**Escada (regra 2.7, leitura revista pelas decisões do autor de 13/10/2026; `00_mapas/DECISAO_AUTOR_escada.md`, matriz seção 9).** O V09 foi escrito antes do diagnóstico do solver e não mencionava o V07; o encadeamento é este. (1) *V01*: o pH é informativo (D1) e não interrompe a escada. (2) *V02 e V03*: as reprovações são de classe S (V02, Newton) e D (V03, ordens pré-assintóticas), não reprovam o teste e as comparações de frente deste teste (seções 6.2, 6.3 e 6.6) **são interpretadas com as ressalvas registradas no V02, no V03 e no V06** (D2): conservação a cerca de 10⁻¹¹, custo do Newton quando uma frente entra em região com C = 0, ordens pré-assintóticas que seguem a forma fechada e os cortes de passo da configuração DEF do V06 com Cr ≤ 1, ainda sem explicação (pendência aberta, fora da janela de ajuste). (3) *V07* (célula 0D): o salt_err é classe S (tolerância do Newton, demonstrada com o patch P3) e o início da cristalização como escrito é classe D; nenhuma reprova o V07 (D3), de modo que **as conclusões de sal deste teste (teto de sal, identidade de água, β_f) não estão suspensas**; o teto de sal fecha a 10⁻¹⁰ com o Newton do padrão e a 2·10⁻¹³ com o Newton apertado. (4) *O próprio V09*: nenhuma reprovação é falha de classe M de código; o achado de modelo β_f (M, H3) não aciona a regra, porque ela trata dos testes que verificam o código. O V09 alimenta o V12 (previsões de velocidade e de escala de tempo) e não tem pendência de escada.

## 8. Desvios em relação à especificação

1. **Gerador PHREEQC sem PhreeqcRM**: o laço de escolha de dn roda no CLI com estado por `DUMP`; o `.pqi` final é único e foi validado de ponta a ponta, com redução do dn em 3 pacotes onde a rodada contínua não convergia (seção 2). A regra de dn é a da especificação; as reduções são um critério adicional de convergência.
2. **V02(d) inexistente na execução** (hoje aprovado, e_trunc = 4,96·10⁻¹¹): usei uma verificação própria de truncamento (L = 4 contra L = 8, dt fixo; diferença exatamente 0 nos nove campos). O segundo caso (c_w físico, dt = 0,1) teve 13 cortes em ambos os domínios (a condição n_cuts = 0 de dt fixo não vale), com cortes idênticos; só o caso c_w = 0,08 tem 0 cortes.
3. **Varredura reduzida por custo**: a matriz pede c_w × c_g × τ × N. Rodei o produto completo para τ = 0,2 (c_w × c_g × N = 80/160/320, 24 rodadas); para τ = 0,05 e 0,0125, c_g = 0,0263 com c_w = 0,08 e físico nas três malhas e c_w = 0,02 e 0,005 só em N = 160, mais c_g = 0 só em c_w = 0,08, N = 160; N = 640 só em três casos (c_w físico τ = 0,2 e 0,0125, c_w = 0,08 τ = 0,2); dt à metade só com τ = 0,2. Os critérios por série (monotonicidade em τ) usam as 12 séries de três níveis existentes.
4. **N = 640**: a matriz diz "mais 0,00625 num caso"; rodei três.
5. **Analítico de n_int**: usei y₀ = 0,0056538 (V01, salmoura m₀ saturada em CO₂), que dá 9762,3 mol; com o y impresso na célula 10 do primeiro pacote (0,0056493) seria 9759,1 mol.
6. **Previsão do volume fantasma**: a matriz pede ∫φ(C − q)₊dx nas células secas; usei a identidade exata, que acrescenta (A que sai) e integra todas as células (as parcelas fora da zona seca são nulas). A seção 6.5 traz a dedução.
7. **δ_sf**: acrescentei rodadas de dt/4 e dt/16 (c_w = 0,08, N = 80 e 160) porque o δ_sf literal depende do passo; o critério de 10⁻³ é aplicado ao valor medido no menor dt e a ordem em dt é registrada à parte.
8. **Faixa [v_b, v_a]**: acrescentei a versão com a dispersão dos quatro estimadores como incerteza do ajuste; o critério estrito continua registrado.
9. **Critério de c_w declarado**: a matriz diz "cerca de 1/51"; o valor comparado é a previsão exata Γ_a(0,08)/Γ_PQ, que difere de 1/51,3 em 7,7 % pelo termo c_w(1 − s_wr).
10. **Reprodução do preliminar** (S0, c_g = 0, τ = 0,2, dx = 0,05 e 0,025): acrescentada; a janela de ajuste difere da do preliminar.
11. **Revisão 1, dt efetivo**: o "dt à metade" da matriz foi aplicado como razão de tetos na execução inicial e não reduziu o passo (seção 6.3). Foi substituído por rodadas com teto absoluto de 0,08; 0,04 e 0,02 e razão de dt_med reportada; o critério de 0,5 % é aplicado à rodada com razão mais próxima de 0,5 em cada malha. Rodadas a dt → 0 além de teto 0,02 não foram feitas (custo; N = 640 com teto 0,02 já leva 14 min).
12. **Revisão 1, c_w = 0,08**: rodadas `ddt2` (N = 320 e 640, dt/4 e dt/16) acrescentadas para reportar a dependência de v_dry e β_f em dt a c_w = 0,08, fora da matriz.
13. **Revisão 1, M1**: a checagem de M1 (0,508/0,496 em 200/400 células) foi feita com `checa_M1.py`; M1 não registra o dt nem o P2 exato, e usei os do teste (teto 0,02, P2 de salmoura residual); a concordância é de −0,2 %. O contraste com o v3 é só qualitativo (seção 6.4).

## 9. Achados para o autor do modelo

1. **Velocidade da frente seca e artefato de volume (H3).** Com τ_salt = 0,2, v_dry se afasta de v_a para v_b conforme dx diminui: β_f = 0,43 em N = 640 no c_w físico e 0,76 com c_w = 0,08, ambos ao dt da matriz e **não convergidos em dt** (limites inferiores; com dt → 0, cerca de 0,55 e 0,94, e já 0,10 e 0,20 em N = 80 e 160 no c_w físico). A causa está identificada e é medida pela identidade water_err·|inv_água,0| = ∫φ(C − q)₊dx: o sal dissolvido que resta em S_l = 0 cristaliza depois e reduz q abaixo de C. Os resultados armazenados (τ = 0,2, c_w = 0,08) carregam esse viés. A velocidade só tende a v_a com τ ≪ dx/v (Da_cel ≪ 1). A dependência de v_dry em dt é da mesma ordem que a de dx (c_w = 0,08: −0,8 a −1,1 % de dt = 0,02 a 0,00125; −1,2 % de N = 80 a 640): qualquer skin calculado com dt do teto de v3 carrega esse viés também em dt.
2. **Invariante de teste.** water_err·|inv_água,0| = ∫φ(C − q)₊dx + (A efluente) vale a 3·10⁻⁸ em todas as rodadas, e pode virar teste de regressão do pacote.
3. **Consistência do fluxo.** |c_RH| < 1,3·10⁻³: o fluxo de C, o flash e a cristalização são consistentes com o estado seco que o código produz, em todas as malhas e τ.
4. **Teto de sal.** teto_1D = 1 a 1,4·10⁻⁴ (S1 e S0): o sal depositado na zona seca vale φ₀·s_wr·ω_r.
5. **Fechamento constante e c_w.** Com c_w declarado (0,08), o CO₂ por volume seco do saltfines fica 1/48,0 do saltfines com c_w físico (Π(0,08)/Π(físico) = 0,02081) e 1/47,7 do PHREEQC (r_front = 0,02098, razão contra o PHREEQC); com c_w físico concorda a 0,8–1,0 % no regime β_f < 0,05. A discrepância é de calibração (C), não de código.
6. **Pré-secagem.** O PHREEQC pré-seca 12,7 % da célula seguinte (a previsão da matriz era 10 %). O fechamento constante não reproduz esse efeito e deixa a frente mais abrupta. Na média por intervalo n_int o PHREEQC coincide com o analítico a 0,12 %.
7. **Cortes de Newton.** Com o teto de dt da matriz, as rodadas em c_w ≤ 0,02 têm centenas a milhares de cortes (c_w físico, τ = 0,0125, N = 640: 3195). O dt efetivo fica abaixo do teto, é ele que deve ser reportado, e afeta o δ_sf literal e β_f.

## 10. Limitações

- O PHREEQC é um modelo de pacotes em batelada (sem escoamento, sem k_rw); a comparação é por n_int e Γ, não por perfil.
- c_w físico usa o V_m do gás úmido do PHREEQC (Peng-Robinson, ±6 % contra Span-Wagner, não disponível): toda razão em PV carrega essa faixa; a base de massa a cancela por construção.
- O horizonte t_fim = 0,75·L/v_a deixa a frente em x ≈ 2,8–3,0; o ajuste de v_dry usa x ∈ [0,15L; 0,75L] = [0,6; 3,0] (quando a frente não chega a 3, a janela termina na última posição).
- A varredura τ × c_g × N foi reduzida (seção 8.3); a ordem em dx de v_dry não é interpretável (sem faixa assintótica).
- Os valores de β_f dependem de dt (seção 6.3): os do dt da matriz são limites inferiores e o limite dt → 0 só está estimado por extrapolação de ordem 1 (c_w físico, N = 640: 0,55) a partir de dois a três passos; as séries de τ, as rodadas S0 e os r_front da seção 6.6 não foram refeitos com dt menor. A leitura de β_f contra Da_cel e c_w mistura dt/T e dt/τ.
- O saltfines não tem a_w: a pré-secagem e a variação de y_H₂O com a concentração só aparecem no PHREEQC (classe E).
- Os números do PHREEQC dependem do banco `pitzer.dat` do CLI 3.8.6 (md5 em `pq_resumo_*.json`); a bateria usa o PHREEQCi 3.9.

## 11. Histórico de revisão

### Revisão 1 (2026-10-07, após `resultados/auditoria_r1.md`)

A auditoria recalculou de forma independente as métricas principais (PHREEQC rerodado do zero; v_dry, β_f, c_RH, teto, identidade da água, r_front, δ_sf a partir dos `.npz`) e todas conferiram. Os dois pontos materiais e os menores foram tratados assim; nenhum parâmetro foi alterado e nenhum critério foi relaxado.

**Material 1: o "dt à metade" em c_w = 0,001559 não reduziu o passo efetivo.** Aceito. Com c_w físico o passo é limitado pelos cortes de Newton: razão do dt médio 0,71; 0,86; 1,01 (N = 80; 160; 320), e dt maior nos passos de secagem. Ações: (a) a métrica antiga foi mantida no `veredito.json` mas marcada como invalidada e sem aprovação; (b) novo grupo `dteff` (11 rodadas: teto absoluto 0,08; 0,04; 0,02 em N = 80 a 640, S2, τ = 0,2), com a razão do dt efetivo (dt_med) reportada, no lugar da razão dos tetos; (c) o critério de 0,5 % foi aplicado à rodada com razão mais próxima de 0,5 por malha: −0,40 % em N = 640 (razão 0,48), aprovado; com razão 0,24, −0,59 %; (d) β_f = 0,434 declarado não convergido em dt e limite inferior: 0,493 (dt 0,039), 0,523 (dt 0,020), cerca de 0,55 extrapolado (ordem 1; ajuste de 3 pontos 0,559); (e) as rodadas da auditoria foram reproduzidas (N = 640, teto 0,04: 7461 passos, 87 cortes, v_dry = 0,0098878, igual ao da auditoria). A auditoria dizia que β_f sobe de 0,04 a 0,06 a cada redução à metade; aqui o incremento é +0,059 e depois +0,030 em N = 640 (cai com dt, ordem observada 0,88 no ajuste), e em N ≤ 320 é menor (+0,006 a +0,017 na última redução); a conclusão do achado de modelo (β_f > 0,1) não muda e fica mais forte.

**Material 2: v_dry e β_f dependem de dt em c_w = 0,08 e isso não aparecia.** Aceito. Ações: tabela de v_dry e β_f contra dt para N = 80 a 640 (grupos `ddt` e `ddt2`; este com 4 rodadas novas, N = 320 e 640, dt/4 e dt/16), seção 6.3; os β_f de 0,57 a 0,76 foram qualificados como não convergidos em dt (valores a dt → 0: 0,71 a 0,94); a leitura "β_f maior em c_w maior a Da_cel fixo" foi retirada como conclusão, porque mistura c_w com dt/T e dt/τ; foi registrado que a tendência em dx a dt fixo também muda dt/T e dt/τ (seções 6.3, 6.4, 9.1, 10). A variação de v_dry com dt (−0,8 a −1,1 %) é do tamanho da atribuída a dx (−1,2 %).

**Menores.**
- Rótulo do water_err de 6,7 %: corrigido para S0, c_g = 0, N = 320 (6,67 %); S1 c_w = 0,08, N = 640 tem 3,33 % (6.5).
- Frase contraditória da 6.2 sobre v_a: reescrita (a aproximação de v_a é a mudança do estado seco, C/q → 1).
- "1/47,7 do físico": corrigido. 0,02098 é a razão contra o PHREEQC; contra o saltfines com c_w físico é Π(0,08)/Π(físico) = 0,02081 (1/48,0) (9.5).
- Nota "previsto 0,04823": passou a usar o dt dos passos de secagem (0,0158 contra 0,0146 medido em N = 320; 0,0111 e 0,0086 contra 0,0125 e 0,0093 em N = 160 e 80); a classe D do δ_sf de S2 fica sustentada (6.7).
- β_f → 0 monotonamente: a monotonicidade passa; a queda a zero não foi demonstrada com três níveis de τ; as razões β_f(0,0125)/β_f(0,05) estão em `resultados/tabelas_leiame.md` (`razoes_tau`) e na seção 6.2. Mantido como limitação, sem nova rodada (as rodadas de τ = 0,0125 em N = 640 têm milhares de cortes).
- V02(d): citado como aprovado (e_trunc = 4,96·10⁻¹¹), mantida a verificação própria com a ressalva de que as frentes dela só chegam a x = 1,375 e 0,225 (seções 3 e 8.2).
- Checagem de M1 e contraste com o v3: checagem feita (`checa_M1.py`, 0,5070 e 0,4952 contra 0,508 e 0,496, −0,2 %); contraste com o v3 citado só qualitativamente (6.4).
- 15 contra 10 células: registrado que o teste é idêntico por construção (6.1).
- Analítico de n_int com W₀ − W_ret: 9746,2 mol, regime a −0,04 % em vez de −0,21 %; nenhum veredito muda (6.1).
- Nomes dos `.sel`: um por variante; `.pqi` regenerados e resumos idênticos aos da primeira execução (seção 2).
- Decomposição dos 0,71 % do r_front fechado: 0,57 % de 1/(1 − y₀) e 0,14 % do vapor à frente (6.6).

**Pontos em que não há discordância com a auditoria.** Nenhum ponto da auditoria foi rejeitado. Duas ressalvas de escopo: (1) o critério de 0,5 % da matriz vale para dt à metade e foi aplicado como tal (a rodada com razão 0,24 em N = 640 dá −0,59 % e fica só registrada); (2) as séries de τ, as rodadas S0 e o r_front da 6.6 não foram refeitos com dt menor; o argumento para o r_front (insensível a aumentos de β_f até cerca de 0,17) está na 6.6, mas não foi medido.

**Alterações de arquivos.** `roda_saltfines.py` (grupos `dteff` e `ddt2`), `compara.py` (razão de dt efetivo, séries em dt, extrapolação, dt dos passos de secagem, razões de β_f em τ, decomposição do r_front, W_ret, M1, V02(d), `fig9_betaf_dt.png`, tabelas), `gera_d3_50C.py` (nome do `.sel` por variante), novo `checa_M1.py`; resultados novos: 15 rodadas em `resultados/sf/`, `m1_check.json`, `log_roda_saltfines4.txt`, `log_checa_M1.txt`, `log_compara_r1.txt`; `veredito.json`, `analise_sf.json`, `metricas_sf.*`, `tabelas_leiame.md` e `pq_*` regenerados.

### Decisões do autor (13/10/2026)

Origem: `00_mapas/DECISAO_AUTOR_escada.md` (D2, D3) e matriz, seção 9. Reexecução: só `compara.py`; nenhuma simulação foi refeita e nenhum valor, critério ou resultado de aprovação mudou (comparação dos `veredito.json` antes e depois: só a nota da linha do β_f recebeu uma frase).

| Mudança | Onde |
|---|---|
| `ACHADO: beta_f, S2 …`: classe **M mantida**; anotada como achado de modelo (H3) que não aciona a regra 2.7 (campo `decisao` e nota da linha) | `resultados/veredito.json`, tabela da seção 7 (`comum/aplica_decisoes.py`) |
| Parágrafo "Escada" (seção 7): V07, V02, V03 e V01 e o efeito sobre o V09; o LEIAME não mencionava o V07 | seção 7 |
| Seção 6.4 e leitura por classe: β_f é achado de modelo, não defeito de implementação | seções 6.4 e 7 |

Efeito: o V09 não reprova a regra 2.7; suas conclusões de sal e de frente valem com as ressalvas de D2. A auditoria vinculante (r2) é anterior e não cobre esta revisão.
