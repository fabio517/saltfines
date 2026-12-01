# V10: auditoria adversarial, rodada 1

Data: 2026-10-07. Objeto: `V10_deposito_sal/` (LEIAME.md, compara.py, roda_saltfines.py, gera_pqi.py, resultados/). Os scripts e as saídas da auditoria estão em `resultados/auditoria_r1/`:

- `recalc.py` → `recalc.txt`: séries a, fator, convergência, célula 0, salt_err;
- `recalc_c.py` → `recalc_c.txt`: série c e truncamento;
- `diag_omega.py`, `diag2.py`, `an_diag2.py` → `diag_omega.txt`, `an_diag2.txt`: rodadas de controle.

Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. A auditoria não usou `compara.py` para recalcular.

**Veredito: issues.** As métricas numéricas foram recalculadas e coincidem com o relatado, exceto o limite de Richardson. Duas conclusões interpretativas do LEIAME são refutadas por rodadas de controle: a classe M do erro de diluição e a explicação do excesso de 1 a 2 % de law_ratio. O limite de Richardson do patamar está com o sinal trocado.

## 1. Aderência à especificação

- As séries (a) a (d), o truncamento e a série (e) acrescentada conferem com a matriz. Os Params lidos de cada `resultados/saltfines/*.json` são estes:
  - `mesh_cells`, `dt_max = 20/N` (a) e `0,02` (b, d);
  - (c): `domain_length = 6`, `tau_salt`, `tau_strand = 0,25 τ`, `dt_max = dx/5`, com 45/90/180/360 células;
  - conjuntos S0/S1/S1g iguais aos de `V01_ancoras/resultados/conjuntos.json`;
  - `chi_gas_salt = 0`.
- Todas as 32 rodadas têm `n_cuts = 0`. A série (e) usa `fixed_dt_params` + `run_fixed`, com 0 cortes em todas as 50 combinações. Não há P1 nem P2, portanto `balance_errors()` é o balanço correto.
- Desvios declarados (patamar por mediana, regra do estado à frente, série e, tolerâncias próprias): estão justificados e não enfraquecem o teste. A mediana e a média diferem em ≤ 0,05 % a partir de 1000 células (`recalc.txt`).
- A reprodução da série S0 armazenada foi conferida contra `00_mapas/existentes/v3_confere_conv_study_N*.json`: a diferença é 0 em 125, 500, 1000 e 2000 células. A rodada `b_S0_N800` foi conferida contra os 18 VTU de `resultados_v3/v3_campos` (lidos com vtk, valor do 1.º ponto de cada célula DG0): diferença máxima 0,0 em Sa, S_l, S_g, A, φ e ω.

## 2. Unidades e bases

Conferidos de forma independente:

- PVI = t/(φ0 L) = t/30 (t = 9 ↔ 0,30).
- Sa por volume total; Y e A por volume poroso; inventário φ(Y + A) + Sa.
- n (mol/kgw) = Sa·v_b0/(φ0 V_hal): 1,609 (S1) e 2,769 (S0).
- S_w equivalente = 0,012294/(0,3 × 0,063421) = 0,646.
- ω0(1 − c_g) (S1) = 0,0634209, contra m0 V_hal/v_bCO2 = 0,0634214.
- Massa de água do .pqi φ0 S_w/v_b: 0,157978 kg sem CO2 e 0,153823 kg com CO2, com S_w = 0,558.
- v_b0/v_bCO2 = 1,059640/1,088264 = 0,973698.

Não há erro de unidade.

## 3. PHREEQC

`pqi/v10_teto_50C.pqi`:

- ASCII (0 bytes fora de 0–127), `checagem_pqi.json` OK, `pitzer.dat`, 50 °C, 150 atm, NaCl 2,5568 mol/kgw;
- CO2 por `EQUILIBRIUM_PHASES CO2(g) 2.176091 50` (log10 150 = 2,1761);
- secagem por `REACTION H2O -1` cumulativa até 1e-5 da água, com `Halite 0 0`.

Saída `saida_phreeqc/v10_teto_50C.pqo`: sem ERROR. O único WARNING é o da linha DATABASE.

Valores conferidos:

- Teto S1 = 0,3 × 0,558 × 0,065134 × 0,973698 = 0,0106167. A razão é −8,2e-6 contra a coluna `S_s_max_seco_exato` (fórmula com o v_b do PHREEQC) e +1,6e-5 contra a halita efetivamente precipitada pelo PHREEQC (0,393285 mol). Os dois passam em 5e-4.
- S0: +0,7218. S1g: −0,0229.

Observação: a comparação do teto S1 é quase tautológica, porque c_g(S1) e ω0(S1) foram definidos a partir das mesmas âncoras de volume do PHREEQC. Ela confere unidades, não física.

## 4. Recálculo independente (de `resultados/saltfines/*.npz`)

Convenções usadas no recálculo:

- x_dry é o cruzamento linear de S_l = 0,3, e v_dry o ajuste linear em t ≥ 3;
- o patamar é a mediana em 1 ≤ x ≤ x_dry − 1;
- o estado à frente é a primeira célula com S_l > 0,6 a partir de i_dry.

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| law_ratio N1000 S0/S1/S1g | 1,0161/1,0126/1,0128 | 1,0161/1,0126/1,0128 | sim |
| law_ratio N2000 | 1,0188/1,0161/1,0155 | 1,0188/1,0161/1,0155 | sim |
| erro_diluição N2000 | +0,0273/+0,0320/+0,0307 | +0,0273/+0,0320/+0,0307 | sim (valor); classe contestada (§5.1) |
| fator_med N1000/N2000 (RH) | 1,7198 (1,7140)/1,7211 (1,7166) | 1,71979 (1,71399)/1,72113 (1,71661) | sim |
| fator contra 1,996 | −13,8 % | −13,8 % | sim |
| patamar 1000→2000 | 6,6e-5/−7,1e-4/−6,2e-4 | 6,62e-5/−7,13e-4/−6,22e-4 | sim |
| ordem do patamar S1/S1g | 1,34/1,27 | 1,335/1,271 | sim |
| **limite de Richardson S1/S1g** | **0,0122997/0,0120156** | **0,0122882/0,0120051** | **não** (§5.3) |
| fração_teto N2000 | 1,1575/1,1580/1,1578 | 1,1575/1,1580/1,1578 | sim |
| Sa(0)/(φ0ω0) máx | 0,704/0,804/0,788 | 0,715/0,818/0,788 (todas as amostras de todas as rodadas) | valor difere, critério passa |
| Sa(0)/patamar 500/1000/2000 S0 | 1,2706/1,2834/1,2971 | 1,2706/1,2834/1,2971 | sim |
| r(2000)/r(500) − 1 | +0,0208/+0,0242/+0,0236 | +0,0208/+0,0242/+0,0236 | sim |
| largura/l_cry S0 / S1 | [0,498; 0,634] / [0,409; 0,461] | [0,498; 0,634] / [0,409; 0,461] | sim |
| largura/(v_dry·3,283τ) | 0,93–1,19 / 0,93–1,06 | 0,934–1,187 / 0,926–1,060 (s95 = 3,28340) | sim |
| sens_τ S0/S1 | +0,113 %/+0,068 % | +0,1129 %/+0,0683 % | sim |
| extrapolação τ → 0 | 0,021213/0,012321 | 0,0212135/0,0123211 | sim |
| truncamento L6 × L12 | 4,35e-13 | 5,99e-13 (perfis finais de Y, A, Sa, C, S_l); 4,35e-13 (campos Z) | sim |
| balanço da célula 0 (N400/800/1600) | 5,9e-12/7,9e-14/1,8e-13 | 5,92e-12/7,86e-14/1,78e-13 | sim |
| Sa(0) limite dt → 0, dispersão em dx | 0,67 %/0,69 % | 0,666 %/0,686 %; razão ao patamar 1,227/1,215 | sim |
| salt_err máx (todas; L=100) | 2,58e-12; 1,22e-12 | 2,58e-12; 1,31e-12 (a_S0_N125, excluída pela definição N ≥ 400) | sim, com ressalva |
| diluição PHREEQC | 0,973698 | 0,9736978 | sim |
| halita final/n0 − 1 | 2,47e-5 | 2,473e-5 | sim |

## 5. Problemas materiais

### 5.1 A referência de diluição não é a forma fechada do saltfines; a classe M não se sustenta

A matriz e o LEIAME tratam ω_a = ω0(1 − c_g) como lei do modelo. Derivação a partir das equações do pacote (M1, seções 1 e 1.1):

- Na região bifásica com c_g, c_w e φ constantes e q = 1, a equação de C dá φ ∂S_l/∂t + ∂(1 − f)/∂x = 0. Assim ω = Y/S_l é advectado sem mudança.
- A diluição ocorre apenas no choque de gás. As relações de Rankine-Hugoniot de C e Y, com estado à frente C = 0 e ω = ω0, dão ω_b/ω0 = (1 − c_w − c_g)/(1 − c_w) = 1 − c_g/(1 − c_w), e não 1 − c_g.

Resultado: 0,826087 (S0), 0,971410 (S1) e 0,947120 (S1g), contra 0,84, 0,973698 e 0,951351.

Rodada de controle (`auditoria_r1/diag_omega.py`): S0 e S1 com 500 células até PVI 0,30, apenas c_e = 0 e sigma_ai = 0 (sem dissolução mineral e sem finos, logo φ ≡ φ0), 0 cortes. Resultado (`diag_omega.txt`):

- ω/ω0 = 0,826087 em 371 de 372 células bifásicas de S0; a exceção é a célula de transição, com S_l = 0,304;
- ω/ω0 = 0,971410 a 0,971434 em todas as 481 células bifásicas de S1;
- na primeira célula com S_l > 0,6: 0,826106 (S0) e 0,971434 (S1).

O modelo segue exatamente a sua própria forma fechada. Nas rodadas completas, a não uniformidade (1,006 junto à frente e 0,92 a 0,94 adiante, em S1) acompanha a variação de φ (0,2947 junto à frente por finos retidos; até 0,311 por dissolução mineral, `a_S1_N2000.npz`). Sob a hipótese H3, essa variação reescala as concentrações por volume poroso.

Consequências:

- As seis falhas de `erro_diluicao` não satisfazem a definição de classe M da seção 2.6 (sobreviver ao refino e contradizer a forma fechada da própria lei). O correto é registrar um erro de especificação da referência (classe none) mais um efeito de acoplamento com φ, ligado a H3 e não de código. Isso já poderia ter sido decidido com uma rodada de controle de ~80 s.
- O achado 3 para o autor ("+3 pontos acima do valor diluído fisicamente... provavelmente H3") deve ser reescrito.
- A afirmação de que o c_g aparente reproduz exatamente o inchamento na diluição do saltfines também deve ser reescrita. No transporte, ele dá 0,97141, e não 0,97370. A identidade exata vale só no teto fechado.
- As linhas `erro_diluicao_fisico` S1 (M) e S1g (E) precisam ser reavaliadas pela mesma razão.

**Correção exigida:** substituir a referência por (1 − c_w − c_g)/(1 − c_w), ou registrar a referência da matriz como erro de especificação em LEIAME §9. Reclassificar as falhas. Incluir uma rodada sem variação de φ (c_e = 0, sigma_ai = 0) que isole o efeito de φ.

### 5.2 A explicação do excesso de 1 a 2 % de law_ratio por φ_a < φ0 é refutada

O LEIAME (§6.1 e achado 1) afirma: "a diferença de 1 a 2 % da forma completa vem de φ_a... (finos retidos na frente)". Afirma também que law_ratio sobe com o refino em S0 porque a célula escolhida fica onde φ_a é menor. A base é que, com φ0 no lugar de φ_a, a razão dá 0,996 a 1,001.

Rodadas de controle (`auditoria_r1/diag2.py`): com φ_a = φ0 exatamente (c_e = 0, sigma_ai = 0), mesmo protocolo da série (a), dt_max = 20/N e 0 cortes. A tabela (`an_diag2.txt`) usa a mesma regra do estado à frente:

| Rodada | v_dry | φ_a | law_ratio (primeira S_l > 0,6) | law_ratio (regra M4) |
|---|---:|---:|---:|---:|
| S0, 500 | 0,5093 | 0,3000 | 1,0168 | 1,0076 |
| S0, 1000 | 0,4951 | 0,3000 | 1,0118 | 1,0043 |
| S1, 500 | 0,4293 | 0,3000 | 1,0204 | 1,0083 |
| S1, 1000 | 0,4234 | 0,3000 | 1,0151 | 1,0043 |

O excesso de 1,2 a 2,0 % persiste sem nenhuma redução de φ. Portanto:

- a concordância "com φ0" nas rodadas completas é compensação, não confirmação;
- a origem do excesso (estado à frente em rarefação, estrutura da célula que seca, definição de v_dry) não foi identificada;
- a tendência de S0 com o refino não está explicada.

A aprovação de law_ratio em [0,98; 1,02] continua válida para as rodadas da matriz, mas com margem de 0,001 a 0,007 e sensível à célula escolhida (figura 3: 1,01 a 1,03 ao longo de 40 células).

**Correção exigida:** retirar a atribuição a φ_a do LEIAME (§6.1, §10 achado 1, notas de `veredito.json`) e declarar a origem do excesso como não identificada. A limitação de margem já está registrada.

### 5.3 Limite de Richardson com sinal trocado

`compara.py:222`: `lim = p3 + d2 / (r ** p - 1.0)` com `d2 = p2 − p3`. O correto é `p3 − d2/(r^p − 1)`, isto é, `p3 + (p3 − p2)/(r^p − 1)`.

Com patamares decrescentes (S1: 0,012325, 0,012303, 0,012294), o limite tem de ficar abaixo de p(2000). O valor relatado, 0,0122997, fica acima.

Valores corretos: 0,0122882 (S1) e 0,0120051 (S1g). As ordens 1,335 e 1,271 estão corretas.

O impacto nas conclusões é pequeno (≈ 0,05 %), mas é uma métrica pedida pela matriz e o número publicado em LEIAME §6.1 e `veredito.json` (`ordem_plato`) está errado.

**Correção exigida:** corrigir a função e regerar.

## 6. Problemas menores

1. `Sa0_ate_phi0_omega0` é descrito como "máximo sobre todas as rodadas", mas usa só as amostras finais da série (a) e o histórico da série (d) (`compara.py`, linhas 690–700). Sobre todas as amostras de todas as rodadas, o máximo é 0,715 (S0) e 0,818 (S1, `c_S1_tau0.025_div5`). O critério passa igualmente; corrigir o texto ou o cálculo.
2. `salt_err_max_L100` = 1,22e-12 exclui `a_S0_N125` (1,31e-12). A exclusão é coerente com a definição N ≥ 400 escrita no critério, mas o LEIAME §6.6 diz "nas rodadas de L = 100" sem a restrição.
3. Série (e): `Sa0_final` não é o depósito final. Em t_fim = 1 + 3dx ainda restam Y + A de até 8,5e-4 por volume poroso em dx = 0,0156, cerca de 0,9 % de Sa(0) (`e_S0.json`, colunas `Y_final` e `A_final`). O limite deveria usar o inventário φ(Y + A) + Sa. Com a correção, a dispersão em dx diminui, de modo que a conclusão se mantém. O limite de 1.ª ordem com ordem observada 0,7 a 0,9 tem viés de até ≈ 0,5 %, já declarado em §11.
4. O sens_τ (+0,11 %) tem a mesma magnitude da mudança por refino de dx em τ = 0,05 (−0,16 % de l/5 para l/10). Ele não está resolvido acima do erro de discretização. A conclusão "< 2 %" é robusta, mas o valor em si não é.
5. A razão de fatores 1,7211 contra a razão dos tetos 1,7218 (0,04 %) é em parte coincidência. Sem variação de φ, as rodadas de controle dão 0,020993/0,012283 = 1,709 em 500 células. Convém não apresentar a concordância de 0,04 % como estrutural.
6. Teto S1 contra PHREEQC: o "PHREEQC" usado é a fórmula com o v_b do PHREEQC (`S_s_max_seco_exato`). Contra a halita calculada pelo PHREEQC, a razão é +1,6e-5. Declarar.
7. salt_err classe M: a origem é a tolerância do solver (atol 1e-11), não o modelo. A classe é consistente com V07, mas seria melhor descrita como limitação de ferramenta.

## 7. Pontos confirmados

- Aprovações de law_ratio, fator_med (a 3 % da RH), convergência do patamar (0,1 %), Sa(0) ≤ φ0ω0, teto S1 = PHREEQC e diluição do PHREEQC: recalculadas e corretas.
- Célula 0: o balanço fecha em ≤ 6e-12 de I0. Sa(0) final é igual ao inventário no instante em que ψ_l = 0. O limite com dt → 0 independe de dx, o que é coerente com a dinâmica de exportação da célula 0 escalar com u/dx. A classe D para o crescimento de Sa(0)/patamar está justificada pela série (e).
- Zona de atraso: a dedução de t95 = 3,2834 τ (τ_s = τ/4) foi conferida analiticamente. A escala l_cry = uτ/φ0 da matriz está errada sem ambiguidade (a salmoura não se move na zona seca), e manter o critério reprovado com classe none é adequado.
- Nenhum parâmetro foi ajustado para passar.
