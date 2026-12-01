# V10: auditoria adversarial, rodada 2

Data: 2026-10-07. Objeto: `V10_deposito_sal/` na revisão r1 (LEIAME.md, compara.py, roda_saltfines.py, roda_tudo.sh, lanca.py, gera_pqi.py, resultados/). Os scripts e as saídas desta auditoria estão em `resultados/auditoria_r2/`:

- `recalc_r2.py` → `recalc_r2.txt`, `recalc_r2.json`: séries a, f, g1, g2; fator S0/S1; convergência e Richardson; Sa(0); salt_err;
- `recalc_c.py` → `recalc_c.txt`: série c (atraso), sens_τ, extrapolação τ → 0, truncamento;
- `recalc_cel0.py` → `recalc_cel0.txt`: balanço da célula 0 (série d) e limite dt → 0 (série e);
- `plat_spec.py` → `plat_spec.txt`: patamar pela definição literal da matriz;
- `lr_dk.py` → `lr_dk.txt`: law_ratio contra a célula escolhida à frente (dk = k − i_dry);
- `plat_sobre_T.py` → `plat_sobre_T.txt`: patamar/T_a e fração do termo de fluxo recuperada;
- `omega_phi.py` → `omega_phi.txt`: forma fechada aproximada de ω com φ variável (dedução na seção 6);
- `vtu_check.py`: rodada (b) S0 contra os 18 VTU de `resultados_v3` (vtk);
- `s2_check.txt`, `b800.txt`;
- `roda_N4000.py` → `aud_a_S0_N4000.npz`, `aud_f_S0_N4000.npz` (logs `roda_*_N4000.log`), analisadas por `an_N4000.py` → `an_N4000.txt`: S0 completo e controle f em 4000 células, protocolo da série (a) (dt_max = 20/N), sem P1/P2, 0 cortes, salt_err máximo 3,6·10⁻¹⁴ e 5,7·10⁻¹⁵.

O PHREEQC foi rerodado num diretório temporário com `pqi/v10_teto_50C.pqi` (pitzer.dat, md5 `0cb9cd2a…`). Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado; `compara.py` não foi usado nos recálculos.

**Veredito: issues.** Todas as métricas numéricas relatadas foram recalculadas e coincidem. As aprovações e reprovações estão corretas como escritas. Há dois problemas materiais de interpretação na lei de RH do sal. (1) Com a regra primária do estado à frente, o termo de fluxo F_a/v_dry vale 1,0 a 1,6 % de T_a, menos que a tolerância de 2 %. O critério, portanto, não distingue a RH de "patamar = T_a". Na rodada completa de S0 o termo de fluxo não é recuperado. (2) A origem do excesso de 1 a 2 %, declarada "não identificada" e "não devida a φ", é identificável com os próprios dados. No controle f é viés da célula escolhida mais erro O(dx), e some com o refino. O resíduo que fica na rodada completa só aparece com φ variável.

## 1. Aderência à especificação

- As séries (a) a (d) seguem a matriz. Os Params lidos de cada `resultados/saltfines/*.json`, comparados com `v3_params.json`, são:
  - (a): `mesh_cells` e `dt_max = 20/N`;
  - (b) e (d): só a malha;
  - (c): `domain_length = 6`, `tau_salt`, `tau_strand = 0,25 τ`, `dt_max = dx/5`; `dt_init = min(0,005, dt_max)` é necessário porque dt_init não pode passar de dt_max;
  - conjuntos S0, S1 e S1g iguais a `V01_ancoras/resultados/conjuntos.json`.
- Todas as rodadas da matriz, do controle f e do truncamento têm `n_cuts = 0`. g1 tem 3, 3, 2 e 2 cortes (10 no total, declarados).
- A série (e) usa `fixed_dt_params` + `run_fixed` e tem 0 cortes nas 50 combinações. Não há P1 nem P2, e `build_model(p)` é chamado sem `inlet` nem `initial`. O balanço `balance_errors()` é o correto, e a entrada de sal é nula de qualquer modo.
- A reprodução da série S0 confere com `00_mapas/existentes/v3_confere_conv_study_N*.json`: 0,021588; 0,021202; 0,021158; 0,021159 em 125, 500, 1000 e 2000 células. A série armazenada tem também 250 células (0,021284), que não foi rerodada (desvio declarado).
- A rodada `b_S0_N800` coincide com os 18 VTU de `resultados_v3/v3_campos`: diferença máxima 0 em S_l, S_g, Sa, A, φ e ω (lidos com vtk, valor por célula DG0).
- Desvio 1 (patamar por mediana em 1 ≤ x ≤ x_dry − 1): não muda nenhuma decisão. Pela definição literal da matriz (média das células secas a partir da 3.ª até o início da zona de atraso), law_ratio das rodadas completas em 1000 e 2000 células fica em 1,0119 a 1,0159 (`plat_spec.txt`), dentro de [0,98; 1,02] e, em geral, mais perto de 1.
- Os demais desvios (estado à frente, escala do atraso, referência de diluição, controles f/g/S2, série e, tolerâncias próprias) estão declarados e justificados. A correção da escala do atraso (v_dry·3,283·τ em vez de uτ/φ0) e a da referência de diluição ((1 − c_w − c_g)/(1 − c_w) em vez de 1 − c_g) são inequívocas; refiz as duas deduções (seções 5 e 6).

## 2. Unidades e bases

Conferido de forma independente:

- PVI = u t/(φ0 L) = t/30, com t = 9 ↔ PVI 0,30.
- Sa por volume total; Y e A por volume poroso; inventário φ(Y + A) + Sa; φ = φ0 + D − Sa − Sf.
- Teto fechado φ0 s_wr ω0(1 − c_g): 0,018280 (S0), 0,010617 (S1), 0,010373 (S1g).
- n (mol/kgw) = Sa·v_b0/(φ0 V_hal): 0,012294 × 1059,64/(0,3 × 26,9944) = 1,609 (S1) e 2,769 (S0).
- S_w equivalente = 0,012294/(0,3 × 0,065134 × 0,973698) = 0,646.
- Massas de água do .pqi φ0 S_w/v_b: 0,157978 kg (sem CO2) e 0,153823 kg (com CO2) em S_w = 0,558.
- v_bCO2 = 1,088264 L é o volume da solução feita com 1 kgw inicial: o PHREEQC deixa 0,999981 kg de água depois de dissolver o CO2. Como n0 também é por kgw inicial, a razão m0 V_hal/v_bCO2 é coerente.
- V_hal = 26,99436 cm³/mol é o do pacote (o mesmo de `ancoras.json`), e não 26,9935 das convenções globais (diferença de 3·10⁻⁵ relativa). Não afeta nenhum resultado.

Não há erro de unidade.

## 3. PHREEQC

- `pqi/v10_teto_50C.pqi` é ASCII puro (`checagem_pqi.json` OK). Condições: `DATABASE` pitzer.dat, 50 °C, `pressure 150.0000` (atm), NaCl 2,5568 mol/kgw, CO2 por `EQUILIBRIUM_PHASES CO2(g) 2.176091 50` (log10 150), secagem por `REACTION H2O -1` cumulativa com `Halite 0 0` (e CO2(g) nos casos com CO2). Não há TRANSPORT nem KINETICS.
- Rerodado num diretório temporário: o `.sel` é idêntico byte a byte ao arquivado, 0 ERROR, e o único WARNING é o da linha DATABASE.
- v_b0 = 1,05963995 L e v_bCO2 = 1,08826367 L, logo v_b0/v_bCO2 = 0,973698.
- Halita final contra n0: −2,47·10⁻⁵ (sem CO2) e −2,42·10⁻⁵ (com CO2).
- Teto PHREEQC com CO2 em S_w = 0,558: 0,393285 mol × 26,99436 cm³/mol/1 L = 0,0106165. Contra 0,0106167 do saltfines (S1), a diferença é +1,6·10⁻⁵.
- As duas comparações (teto S1 e diluição) são quase tautológicas, como o LEIAME já declara: c_g(S1) = 1 − v_b0/v_bCO2 e ω0(S1) vêm das mesmas âncoras.

## 4. Recálculo independente

Convenções usadas, com código próprio:

- x_dry: cruzamento linear de S_l = 0,3;
- v_dry: ajuste linear de x_dry(t) em t ≥ 3;
- patamar: mediana de Sa em 1 ≤ x ≤ x_dry − 1;
- estado à frente: primeira célula com S_l > 0,6 a partir de i_dry;
- T_a = φ_a(Y_a + A_a) + Sa_a e F_a = ψ_l,a(Y_a + A_a).

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| law_ratio N1000 S0/S1/S1g | 1,0161/1,0126/1,0128 | 1,0161/1,0126/1,0128 | sim |
| law_ratio N2000 | 1,0188/1,0161/1,0155 | 1,0188/1,0161/1,0155 | sim |
| law_ratio regra M4 (1000; 2000) | S0 1,0153; 1,0141 / S1 1,0087; 1,0065 / S1g 1,0097; 1,0075 | idem | sim |
| law_ratio com φ0 no lugar de φ_a | 0,9996; 0,9964 / 1,0006; 0,9980 / 1,0003; 0,9970 | idem | sim |
| law_ratio controle f (500/1000/2000) | S0 1,0168/1,0118/1,0090; S1 1,0204/1,0151/1,0148; S1g 1,0151/1,0134/1,0113 | idem | sim |
| law_ratio série b, PVI 0,30/0,35 | S0 1,0221/1,0206; S1 1,0148/1,0174; S1g 1,0135/1,0172 | idem | sim |
| erro_diluicao N1000 (forma fechada) | +0,0314/+0,0239/+0,0247 | +0,03144/+0,02394/+0,02467 | sim |
| erro_diluicao N2000 | +0,0412/+0,0342/+0,0350 | +0,04122/+0,03424/+0,03496 | sim |
| erro_diluicao_controle_f (todos) | +1,9·10⁻⁵ a +2,4·10⁻⁵ | +2·10⁻⁵ (seis casos) | sim |
| erro_diluicao_fisico N2000 | −0,1064/+0,0320/+0,0084 | −0,10639/+0,03195/+0,00839 | sim |
| erro_diluicao_fisico N1000 S1g | −0,0019 | −0,00191 | sim |
| S2 controle f, ω bifásico/ω0 | 0,973656 (−4,1·10⁻⁵ do PHREEQC) | 0,9736565 (−4,13·10⁻⁵) | sim |
| g1/g2 erro de diluição (1000) | S0 +0,206/−0,060; S1 +0,195/−0,061 | idem | sim |
| fator_med N1000/N2000 | 1,7198 (RH 1,7140)/1,7211 (RH 1,7166) | 1,71979 (1,71399)/1,72113 (1,71661) | sim |
| fator controle f 500/1000/2000 | 1,7091/1,7086/1,7084 | idem (RH 1,7153/1,7143/1,7183) | sim |
| fator contra 1,996 | −13,8 % | −13,8 % | sim |
| plateau 1000→2000 | 6,6·10⁻⁵/−7,1·10⁻⁴/−6,2·10⁻⁴ | 6,62·10⁻⁵/−7,13·10⁻⁴/−6,22·10⁻⁴ | sim |
| ordem e limite de Richardson | S1 1,335, 0,0122882; S1g 1,271, 0,0120051 | 1,3352, 0,0122882; 1,2709, 0,0120051 | sim |
| fracao_teto N2000 | 1,1575/1,1580/1,1578 | idem | sim |
| Sa(0)/(φ0ω0) máx, sem a série e | 0,715/0,818/0,788 | 0,7154/0,8183/0,7878 | sim |
| idem, com a série e | 0,919/0,981 | 0,9193/0,9808 | sim |
| Sa(0)/patamar 500/1000/2000 | S0 1,2706/1,2834/1,2971 | idem; r(2000)/r(500) − 1 = +0,0208/+0,0242/+0,0236 | sim |
| balanço da célula 0 N400/800/1600 | 5,9·10⁻¹²/7,9·10⁻¹⁴/1,8·10⁻¹³ | 5,92·10⁻¹²/7,86·10⁻¹⁴/1,78·10⁻¹³ | sim |
| limite dt → 0 pelo inventário | 1,234×/1,222×; dispersão 0,30 %/0,37 % | 1,2344×/1,2219×; 0,300 %/0,371 % | sim |
| largura/l_cry | [0,498; 0,634]/[0,409; 0,461] | [0,4978; 0,6340]/[0,4091; 0,4611] | sim |
| largura/(v_dry·3,283τ) | 0,93–1,19/0,93–1,06 | 0,934–1,187/0,926–1,060 (s95 = 3,28340) | sim |
| sens_τ, τ → 0 | +0,113 %/+0,068 %; 0,021213/0,012321 | +0,1129 %/+0,0683 %; 0,0212135/0,0123211 | sim |
| truncamento L6 × L12 | 4,35·10⁻¹³ | 4,35·10⁻¹³ (campos Z); 8,0·10⁻¹³ (perfis amostrados) | sim |
| salt_err máx (todas; L = 100, N ≥ 400) | 2,58·10⁻¹²; 1,22·10⁻¹² | 2,576·10⁻¹² (c_S0_tau0.05_div5); 1,222·10⁻¹² (a_S0_N500) | sim |
| salt_err controles g | 1,56·10⁻¹¹ | 1,563·10⁻¹¹ (g1_S0_N500) | sim |
| diluição PHREEQC; halita/n0 | 0,973698; 2,47·10⁻⁵ | 0,9736977; 2,4732·10⁻⁵ | sim |
| teto S1/PHREEQC (fórmula; halita) | −8,2·10⁻⁶; +1,6·10⁻⁵ | −8,2·10⁻⁶; +1,6·10⁻⁵ | sim |
| F_a/(v_dry T_a), rodadas completas 1000/2000 | 1,0 a 1,6 % | S0 1,30/1,00 %; S1 1,63/1,17 %; S1g 1,63/1,20 % | sim |

## 5. Problemas materiais

### 5.1 O critério de law_ratio não verifica o termo de fluxo da RH; na rodada completa de S0 ele não é recuperado

A RH do sal é Sa_b = T_a − F_a/v_dry. O que distingue a lei de RH de "o patamar é o inventário do estado à frente" é o termo de fluxo F_a/v_dry. Na célula primária ele vale 1,0 a 1,6 % de T_a nas rodadas completas (tabela acima), menos que a tolerância de ±2 %. A célula primária (primeira com S_l > 0,6, dk = 0 ou 1) fica dentro da camada numérica da frente seca, onde ψ_l é menor que adiante. Nas células de dk ≥ 4 o termo vale 2 a 5 % de T_a.

Uma medida direta é a fração do termo de fluxo efetivamente recuperada, (T_a − patamar)/(F_a/v_dry), que vale 1 se a RH vale (`plat_sobre_T.txt`):

| Rodada | dk = 4 | dk = 8 | patamar/T_a (célula primária) |
|---|---:|---:|---:|
| controle f, S0, 1000/2000/4000 | 0,89/0,93/0,95 | 0,92/0,95/0,97 | 0,990/0,987/0,986 |
| controle f, S1, 1000/2000 | 0,90/0,93 | 0,91/0,95 | 0,997/0,999 |
| completa, S0, 1000/2000/4000 | +0,29/+0,11/−0,03 | +0,41/+0,24/+0,07 | 1,003/1,009/1,009 |
| completa, S1, 1000/2000 | 0,70/0,73 | 0,71/0,74 | 0,996/1,004 |
| completa, S1g, 1000/2000 | 0,65/0,67 | 0,67/0,69 | 0,996/1,003 |

Leitura:

- Com φ constante, a RH com o termo de fluxo é confirmada: a fração recuperada converge para 1 com o refino (0,95 a 0,97 em 4000 células).
- Na rodada completa de S0, o patamar converge para T_a (1,0004 T_a em dk = 4, 4000 células) e a fração recuperada converge para ≈ 0. Na célula primária, patamar/T_a = 1,009 > 1: o depósito tem mais sal por volume total que o estado à frente, embora o fluxo de sal saia da frente para adiante.
- Em S1 e S1g, cerca de 70 % do termo é recuperado.

A aprovação em [0,98; 1,02] está correta como o critério foi escrito, e é robusta à célula escolhida (dk = 2 a 8 dá 1,014 a 1,017 em S0 com 2000 e 4000 células). Ela, porém, não sustenta a frase do LEIAME §6.1 e do achado 1 de que "a lei vale a 1–2 % em S0, S1 e S1g". O que os dados mostram é outra coisa: o patamar fica entre T_a − F_a/v_dry e T_a; com φ constante a lei completa vale; na rodada completa de S0 o termo de fluxo não se verifica. A frase do §6.1 "o patamar é aproximadamente φ0·Y_a menos esse termo" também não vale para S0 completo.

**Correção exigida:** reportar F_a/(v_dry T_a) e (T_a − patamar)/(F_a/v_dry), com sua dependência de dk e de N. Declarar no LEIAME (§6.1, §10 achado 1, §11) que a tolerância de 2 % é do tamanho do termo de fluxo na célula primária, e que portanto o critério confirma o patamar ≈ T_a mas não o termo de fluxo. Escrever que a RH completa é confirmada apenas com φ constante (controle f) e que, na rodada completa, não se verifica em S0 e se verifica a ≈ 70 % em S1 e S1g. A decisão do critério não muda; muda o que se afirma a partir dela.

### 5.2 A origem do excesso de law_ratio é identificável e depende de φ, ao contrário do achado 1 e do primeiro item em aberto

O achado 1 diz que o excesso de 1 a 2 % "não é causado por φ_a < φ0", que sua origem não foi identificada e que parte dele é transitória. O primeiro item em aberto acrescenta que S0 sobe com o refino e "pode passar de 2 %" em malhas mais finas. A varredura de law_ratio pela célula escolhida (`lr_dk.txt`, `an_N4000.txt`) mostra outra coisa.

| Rodada S0 | dk = 1 (regra primária) | dk = 4 | dk = 6 |
|---|---:|---:|---:|
| controle f 500/1000/2000/4000 | 1,0168/1,0118/1,0090/1,0079 | 1,0076/1,0043/1,0026/1,0019 | 1,0079/1,0040/1,0022/1,0013 |
| completa 500/1000/2000/4000 | 1,0188/1,0161/1,0188/1,0184 | 1,0196/1,0153/1,0141/1,0137 | 1,0228/1,0163/1,0147/1,0141 |

- **Controle f.** O excesso tem duas partes, ambas numéricas.
  - A célula dk = 1 está na camada numérica da frente seca. O salto de S_l de dk = 0 para dk = 1 é de 0,30–0,56 para 0,655, e law_ratio tem um pico isolado nessa célula. O viés não some com o refino porque a camada tem largura fixa em células.
  - Nas células seguintes, law_ratio cai à 1.ª ordem para 1. Em S1, dk = 5 dá 1,0087; 1,0042; 1,0023 com 500, 1000 e 2000 células, e em S0 com 4000 células dk = 8 dá 1,0011.
  - O excesso do controle f não é, portanto, de origem desconhecida: é a regra do estado à frente mais o erro O(dx).
- **Rodada completa.** Fora da camada (dk ≥ 3), law_ratio converge para ≈ 1,013–1,014 em S0 (1,0153; 1,0141; 1,0137 em dk = 4) e para ≈ 1,004–1,005 em S1 (1,0139; 1,0087; 1,0065).
  - Esse resíduo convergido só existe com φ variável: em 2000 células, dk = 4, completa menos controle f dá +1,15 % (S0) e +0,39 % (S1).
  - A frase "o excesso não é causado por φ" vale para o controle f, mas não para o excesso convergido da rodada completa, que é a métrica do critério.
- **Refino.** Na rodada completa de 4000 células (auditoria, 0 cortes), S0 dá 1,0184 na regra primária, contra 1,0188 em 2000. Fora da camada, o valor cai monotonamente (1,0196 → 1,0153 → 1,0141 → 1,0137). A subida de 1,0161 para 1,0188 de 1000 para 2000 vem da célula dk = 1. O risco declarado de passar de 2 % com o refino não se confirma.
- **Diagnóstico no tempo.** O "decaimento de 1,056 em PVI 0,06 para 1,009 em PVI 0,30" (`law_ratio_vs_tempo.csv`) usa um patamar local em (x_dry − 1; x_dry − 0,5).
  - Em PVI 0,06, 0,08 e 0,10, a janela fica toda em x < 1 e inclui a célula 0 (Sa = 0,0271 contra 0,0209 do patamar). Em PVI 0,06 ela contém as células 0 a 3.
  - O 1,056 é, portanto, o excesso da entrada, não um transitório da lei. A partir de PVI 0,14 a variação é de 1,0142 para 1,0092.

**Correção exigida:**

- Substituir "origem não identificada" pelo diagnóstico acima: no controle f, viés da célula primária dentro da camada da frente seca mais erro O(dx), com a lei convergindo para 1; na rodada completa, resíduo convergido de ≈ 1,4 % (S0) e ≈ 0,5 % (S1) associado à variação de φ.
- Corrigir o achado 1 e o primeiro item em aberto, retirando "pode passar de 2 %" e "não é causado por φ" no que se refere à rodada completa.
- Restringir o argumento do transitório às amostras com x_dry − 1 ≥ 1.
- Os dados para isso já estão nas rodadas gravadas. A rodada de 4000 células está em `resultados/auditoria_r2/` e pode ser citada como da auditoria.

## 6. Referências analíticas (deduzidas aqui)

- **Diluição no choque de gás, φ constante.** Na região bifásica, C = b − a S_l e F_C = b − a(1 − f), com a = 1 − c_w − c_g e b = 1 − c_w. As relações de RH de C e de Y entre a salmoura (C = 0, ω0, ψ_l = 1) e o estado bifásico, com σ = sφ, são:
  - C: σ(b − a S_l) = b − a(1 − f);
  - Y: σ(S_l ω − ω0) = (1 − f)ω − ω0.

  Daí ω/ω0 = a/b = (1 − c_w − c_g)/(1 − c_w): 0,826087; 0,971410; 0,947120; 0,973656 (S2). Confirma a referência corrigida da r1 e o desvio 12.
- **ω com φ variável (H3).** Com φ = φ(x, t) e q = 1, as equações de C e de Y na região bifásica dão φS_l ∂ω/∂t + (1 − f)∂ω/∂x = −(b/a) ω ∂φ/∂t. Ao longo da trajetória da salmoura, d ln ω ≈ −(b/(a S_l)) d ln φ.
  - Com φ_a e S_l,a da célula à frente, a forma explica a rodada completa a +0,4 a +0,7 % de ω (1000 e 2000 células: S0 0,8516/0,8615 contra 0,8575/0,8673; S1 0,9899/0,9999 contra 0,9954/1,0057). Explica g1 a −1,0 a −1,4 % e g2 a +0,7 a +0,8 % (`omega_phi.txt`).
  - Isso sustenta, com uma dedução que o LEIAME diz não ter feito, a atribuição do desvio de diluição ao acoplamento φ–concentração sob H3. É um efeito da hipótese de velocidade total uniforme: a redução do poro "comprime" o fluido em vez de expulsá-lo. O resíduo de 0,005 a 0,006 em ω/ω0 é da ordem da tolerância.
- **Atraso cinético.** Numa célula seca, d(φY)/dt = −φY/τ, d(φA)/dt = φY/τ − φA/τ_s e dSa/dt = φA/τ_s. Daí Sa/I0 = 1 − [τe^(−t/τ) − τ_s e^(−t/τ_s)]/(τ − τ_s). Com τ_s = τ/4, a raiz de 95 % é t95 = 3,28340 τ (`recalc_c.txt`). A escala v_dry·t95 está correta, e a escala da matriz uτ/φ0 usa a velocidade da salmoura, que é nula na zona seca.
- **RH do sal.** ∂_t[φ(Y + A) + Sa] + ∂_x[ψ_l(Y + A)] = 0, com ψ_salt = ψ_l porque chi_gas_salt = 0. Para uma descontinuidade com velocidade v e estado seco atrás (Y = A = 0, fluxo nulo), Sa_b = T_a − F_a/v. A fórmula está correta; o problema é qual estado "a" se usa (seção 5).

## 7. Problemas menores

1. LEIAME §6.6: "Em todas as rodadas de L = 100 com N ≥ 800 o máximo é 2,9·10⁻¹⁴". Isso vale para as séries a, b e d, mas não com o controle f, que entra no mesmo parágrafo: `f_S1_N1000` tem 7,15·10⁻¹³ e `f_S1g_N1000` 2,94·10⁻¹³. Restringir a frase às séries a, b e d.
2. `erro_diluicao` (rodada completa) com classe none. A falha cresce com o refino (S1: +0,017; +0,024; +0,034 em 500, 1000 e 2000 células), acompanhando φ_a (0,2976 → 0,2947: a camada de finos retidos na frente fica mais fina). A dedução da seção 6 explica o desvio a 0,005–0,006. Convém incluí-la e rotular a falha como efeito de H3 (ex.: "none [H3]" ou E, com a ressalva de que o PHREEQC não tem essa variação de concentração), em vez de "none" sem qualificação.
3. `erro_diluicao_fisico` S1g N1000 é aprovado por cancelamento (−0,0266 da forma fechada contra o acoplamento com φ). O LEIAME diz isso; no `veredito.md` a linha aparece só como "sim". Acrescentar "[cancelamento]" à classe ou à nota curta.
4. O fator S0/S1 em 500 células tem previsão de RH 1,7265 (desvio −0,36 %), que a tabela do §6.3 deixa em branco. Pode ser preenchido; não muda nada.
5. A largura da zona de atraso em dx = l_cry/5 é resolvida por ≈ 3 células (S0, τ = 0,05: 0,106 com dx = 0,033). A falta de convergência em dx (−14 %) já está declarada.
6. A classe M [solver] de salt_err é mais severa que o necessário (piso do Newton, atol 1·10⁻¹¹), mas é conservadora e coerente com V07. Não enfraquece o teste.
7. A série armazenada de S0 tem 250 células (0,021284); com ela, a sequência 125–2000 é monótona até 1000 e sobe 1,4·10⁻⁶ em 2000. A conclusão "não monotônica, ordem indefinida" continua válida.

## 8. Pontos confirmados

- Todos os números do veredito e do LEIAME conferidos na seção 4 coincidem com o recálculo independente. As decisões de aprovação e reprovação são coerentes com os valores e tolerâncias de `veredito.json`.
- Nenhum parâmetro foi ajustado para passar. As rodadas de controle usam só sobrescritas de Params declaradas.
- Diluição:
  - forma fechada com φ constante reproduzida a 2·10⁻⁵;
  - S2 a 4·10⁻⁵ do PHREEQC;
  - classes C (S0) e E (S1g) da contraparte física corretas.
- Célula 0:
  - balanço fechado (≤ 5,9·10⁻¹² de I0);
  - autonomia conferida;
  - limite dt → 0 pelo inventário independente de dx a 0,3–0,4 %;
  - classe D do crescimento de Sa(0)/patamar justificada: na série e o erro depende de dt/dx, e o protocolo (a) aumenta dt_init/dx com N;
  - Sa(0) ≤ φ0ω0 em todas as amostras (máximo do inventário 0,992 em S1 na série e com dt grosso, ainda abaixo de 1).
- Fator S0/S1 a 0,3 % da RH (critério 3 %) e −13,8 % contra 1,996.
- Plateau convergido a 0,1 % de 1000 para 2000 células. Na rodada da auditoria, de 2000 para 4000 células em S0: −7,6·10⁻⁴.
- O PHREEQC representa o que se diz: teto fechado, diluição e halita final, sem erros.
