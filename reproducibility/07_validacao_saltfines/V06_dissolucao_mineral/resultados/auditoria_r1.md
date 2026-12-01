# V06 — Auditoria adversarial, rodada 1

Auditor independente. Nada em `V06_dissolucao_mineral/` foi alterado além deste arquivo. Scripts próprios de recomputação (fora do repositório): `scratchpad/v06aud/aud.py`, `aud2.py`, `aud3.py` (leitura direta dos CSV/JSON/.sel de `resultados/`, sem importar `compara.py`) e `rerun.py` (rodada saltfines independente via harness, sem gravar em `resultados/`).

**Veredito da auditoria: `issues`.** Todas as métricas numéricas foram recomputadas e conferem. Há dois pontos materiais de interpretação ou de decisão de aprovação (seção 1) e alguns pontos menores (seção 2).

## 1. Pontos materiais

### 1.1 O resíduo de rel_P (−2,17 %) não vem só da base de volume de salmoura

O LEIAME (seção 4, item 3; seção 7.2; linhas `rel_P_A_N*` do veredito) atribui RH_sf/RH_PQ − 1 = −2,11 % à base de volume de c_e (1089,8 cm³/kgw) contra a de n (v_b0 = 1059,64). Decompus o resíduo:

- c_e de V01 (`c_e_abs_calcite_m0` = 0,0013466) vem do bloco `iv_absoluto_calcite_m0` de `V01_ancoras/gera_pqi.py:124`: calcita **e CO2(g) fixo a log10(150)** (sistema aberto). Ca_eq = 0,039770 mol/kgw.
- A coluna do PHREEQC é sistema fechado (CO2 total fixado no influente, calcita sem CO2(g)): ΔCa = 0,039510 (último célula de `phreeqc_v06_C2_50C_N100_a0.csv`; igual ao batch `phreeqc_v06_batch_linearidade.csv`, f = 1,0: 0,0395098).
- Efeito de base: v_b0/V_b = 1059,64/1089,82 = 0,97231 (−2,77 %).
- Efeito aberto × fechado: 0,039770/0,039510 = 1,00660 (+0,66 %).
- Produto 0,97873 (−2,13 % em c/n), que dá −2,11 % em RH. Os dois efeitos têm sinais opostos; a base sozinha daria −2,8 %.

O diagnóstico `A_vb0` troca as duas coisas ao mesmo tempo (Ca da coluna e base v_b0), por isso dá −0,065 %. Com só a base corrigida (Ca de V01 sobre v_b0) rel_P ficaria em ≈ +0,5 %. A classe C e a reprovação continuam válidas, mas a explicação está errada. Ela também alimenta o achado 2 e o achado 3 para o autor e a escolha de c_e para S3. Para esta frente, o c_e consistente é o Ca de **sistema fechado** do influente sobre a mesma base de n. Não é o Ca_eq de V01 com CO2(g) fixo.

**Correção exigida:** decompor o resíduo nas notas do veredito e no LEIAME (seções 4, 7.2, 10.2 e 10.3). Registrar que o c_e_abs de V01 é de sistema aberto e superestima o salto da coluna em 0,66 %. Descrever `A_vb0` como a troca simultânea de base e de Ca.

### 1.2 O critério |E_sf| ≤ 0,5 % em N = 50 só passa pelo instante escolhido depois de ver a série

A matriz pede |E_sf| ≤ 0,5 % "em todo N" e não fixa o VP. O executor avaliou no fim da rodada (13,4 VP) e declarou que escolheu esse instante depois de ver a série (desvio 8). Recomputado de `sf_A_N050_serie.csv`: E_sf(2 VP, t = 3) = +0,734 % para N = 50, que reprova. Para N = 100 e 200 dá +0,182 % e +0,0005 %. A 2 VP começa a própria janela de ajuste de v_f da matriz. Pela fig. 4 (painel direito), E_sf fica em ≈ +0,7 % até t ≈ 3,7, 2,1 e 1,2 para N = 50, 100 e 200. É o tempo para x_f cruzar ≈ 1 célula, ou seja, um transitório da primeira célula que decai com dx (classe D). A conclusão estrutural (E_PQ ≫ E_sf) não muda: a 2 VP, E_PQ = 8,4 % contra 0,73 %. Mesmo assim, a linha `E_sf_final_N50` passa só por uma escolha feita a posteriori, o que contraria a regra de não ajustar para passar. Além disso, ao fim da rodada E_sf mede sobretudo o acoplamento C–φ (−0,13 %) e não o excesso de mistura.

**Correção exigida:** acrescentar ao veredito linhas a 2 VP (início da janela da matriz). N = 50 reprova a 2 VP, classe D (decai com N: 0,73 → 0,18 → 0,0005 %). Manter o fim da rodada como informação adicional, de preferência com E_sf medido contra RH_corr.

## 2. Pontos menores

1. LEIAME 7.7 diz "1,5·10⁻¹³ em todos os passos de todas as rodadas". A linha `balanco_phiM_menos_gammaD` do veredito vale 5,741·10⁻¹³ (máximo em DEF N = 400; recomputado 5,74·10⁻¹³). A conclusão não muda (limite 10⁻⁹), mas o texto e o resumo estão inconsistentes. Nas rodadas A recomputei ≤ 1·10⁻¹³.
2. Cortes de dt em DEF: LEIAME 3 e o achado 6 dizem que os cortes ocorrem "só no primeiro passo (t = 0)". Em N = 50 a série mostra dt = 0,00375 no passo 1 (3 cortes) e dt = 0,015 no passo 4 (t = 0,064 → 0,079, 1 corte); os 4 cortes não estão todos em t = 0. O efeito na janela [0,45; 1,35] é nulo.
3. A frente DEF sai em t ≈ 1,79 (1,19 VP) com v_f/v = 0,840, e não em 1,14 VP (valor da RH nominal), como dizem o desvio 6 e a seção 9.6.
4. E_sf ao fim e rel_RH (A) medem a mesma coisa (≈ −0,13 % do acoplamento C–φ). E_sf "<0,12 %" não é evidência de ausência de corrosão de mistura além do que v_f já mostra; a evidência direta é o fechamento local linear (M/C constante a 2·10⁻¹⁶).
5. Na fig. 4 (painel direito), a legenda só identifica a linha tracejada de N = 200; as tracejadas de N = 50 e 100 aparecem sem rótulo.
6. `meia_altura_vs_inventario`: na configuração A_lin25 o desvio é 0,51–0,52 célula (N = 50, 100). Fica abaixo de 1 célula, mas é 5× o de A e não aparece no LEIAME.
7. Anomalia das duas simulações TRANSPORT: confirmei que os arquivos antigos de duas simulações em N = 50 e 100 (`saida_phreeqc/v06_C2_50C_N050.sel`, `..._N100.sel`) coincidem exatamente com os arquivos de simulação única (5,556428 e 11,068669 células). Em N = 200 a segunda simulação dá 21,94293 contra 22,07790 do arquivo isolado; só o arquivo isolado segue a tendência E_PQ ∝ N^−0,5. O contorno é razoável, mas a causa continua aberta.
8. Tolerâncias criadas pelo executor (ordem ± 0,3; 5 % para R1/R2): a ordem par a par entre N = 50 e 100 é 0,78, perto do limite. O ajuste log-log 0,90 passa.

## 3. Conferência da especificação (item 1)

- PHREEQC: 50 °C, `pressure 150` (atm), `REACTION_PRESSURE 150`, CO2(g) 2,176091 = log10(150), Na = Cl = 2,5568, `pitzer.dat` (caminho absoluto; o único WARNING de cada .pqo é "Database file from DATABASE keyword is used"). Nenhum ERROR nos 15 .pqo. Água de formação: Calcite + CO2(g) SI −1 → Ca_form = 0,0051558, igual a V01. Influente sem Ca. n_cal = (0,05/0,30)·1059,640/36,9 = 4,786088. `-dispersivities 0` e α = dx (α_num = dx(1+Cr)/2, Cr = 1), `-diffusion_coefficient 0`, `-correct_disp false`, fluxo/fluxo, `-time_step` = 0,3·dx, shifts 670/1340/2680 (t = 20,1), `-punch_frequency` N/5 (0,2 VP). `REACTION 1000` no influente a 25 % não é aplicado às células 1–N. Batch fechado conferido. checar_pqi: todos ok.
- saltfines: Params conferidos no `meta` de cada série (L = 5, N, dt_init = dt_max = 0,3·dx, c_e, γ, φ_max_ratio, eps, alpha_diss = 0, sigma_ai = 0, c_inlet = 0,15984 ou 0,04). `patches = []` em todas; sem P1, então `balances_with_inflow` não se aplica (influxo de M nulo). n_cuts = 0 em todas as rodadas A, A_eps2, A_dCa, A_vb0 e A_lin25. Repositório saltfines: `git status` mostra só `GUIA.md` modificado (documentação, anterior). O código não foi editado.
- Desvios 1–7 e 9–11: justificados. O desvio 6 (RH corrigida) é inequívoco: derivei a RH acoplada de [φC]v_f = u[C] com φ_b = φ0 + D_max e cheguei à mesma expressão. O desvio 8 é o ponto 1.2.

## 4. Unidades e mapeamento (itens 2 e 6)

- RH de φM − γD: v_f/v = c_eq/(n + c_eq), n = γD_max/φ0. Leitura A: n = 0,166667, c_eq = 0,0013466 → 0,0080146. DEF: n = 0,0021, c_eq = 0,014985 → 0,877085.
- RH acoplada (resolvida por brentq, não por ponto fixo): A 0,0080039 (C_a/C_b = 0,998655); DEF 0,840237 (C_a/C_b = 0,737036). Confere.
- PHREEQC: v_f/v = ΔCa/(n_cal + ΔCa) = 0,0081875, com v = 1 célula/shift ↔ u/φ0.
- Leitura B: φ_max_ratio = 1 + n_vol/γ = 4,9683; φ_max = 1,4905; D_max = 1,1905. R1 = (0,015/0,042)/0,0013466 = 265,23; R2 = 11,14; com c_e por ΔCa, 304,7 e 12,80. Conferem.
- Da por célula = dt/eps = 60, 30, 15 (resid. dx/v = dt com Cr = 1). Confere.
- Convenções de tempo: perfis e inventário do PHREEQC após n shifts em t = n·dt; posições de meia altura em centros (i − ½). Efluente do saltfines comparado só em regime (platô), e a convenção t_n − dt/2 não interfere.

## 5. Métricas recomputadas (item 5)

| Métrica | Reportado | Recomputado | Confere |
|---|---|---|---|
| v_f/v sf A (N = 50/100/200) | 0,008003/0,008004/0,008004 | 0,0080032/0,0080036/0,0080039 | sim |
| rel_RH A | −0,142/−0,137/−0,133 % | −0,1423/−0,1370/−0,1331 % | sim |
| rel_RH_corr A | −0,009/−0,004/0,000 % | −0,0089/−0,0036/+0,0003 % | sim |
| v_f/v PQ α = 0 | 0,0081807/0,0081816/0,0081817 | 0,0081807/0,0081816/0,0081817 | sim |
| rel_P A | −2,170/−2,176/−2,173 % | −2,1700/−2,1758/−2,1734 % | sim (explicação: ver 1.1) |
| rel_P A_dCa / A_vb0 | −14,75 % / −0,065 % | −14,753 % / −0,0649 % | sim |
| meia altura − inventário, sf A | 0,092/0,097/0,108 célula | 0,0915/0,0974/0,1080 | sim |
| idem PHREEQC | 0,0858 | 0,0858 | sim |
| dispersão de malha de v_f/v | 9,2·10⁻⁵ | 9,2·10⁻⁵ | sim |
| independência de Da | −7,1·10⁻⁷ | −7·10⁻⁷ | sim |
| largura 10–90 % (t = 19,5) | 0,1386/0,0806/0,0398; ordem 0,90 | 0,13856/0,08057/0,03975; 0,78, 1,02; 0,901 | sim |
| E_sf fim | −0,074/−0,077/−0,117 % | −0,0736/−0,0774/−0,1172 % | sim |
| E_sf 2 VP | +0,73/+0,18/+0,0005 % | +0,734/+0,182/+0,0005 % | sim (N = 50 reprova a 2 VP, ver 1.2) |
| E_PQ fim (vs RH_PQ) | +1,29/+0,89/+0,62 % | +1,291/+0,888/+0,617 % | sim |
| E_PQ vs α = 0 | +1,29/+0,89/+0,65 % | +1,289/+0,886/+0,653 % | sim |
| E_PQ 2 VP | +8,39/+6,25/+4,36 % | +8,386/+6,247/+4,361 % | sim |
| lin_ratio literal sf | 0,250252 | 0,2502523 (previsto pelo C–φ: 0,2502523) | sim |
| lin_ratio PQ fechado 0,25 / 0,07 | 0,6788 / 0,4270 | 0,67882 / 0,42704 | sim |
| ΔCa coluna 25 % / batch | dif. 4·10⁻⁶ | coluna 0,0268199 = batch a 3·10⁻¹⁰ | sim |
| v_f/v 25 % PQ / sf | 0,005570 / 0,002017 (−63,8 %) | 0,0055699 / 0,0020169 (−63,79 %) | sim |
| DEF v_f/v (N = 50…800) | 0,87705/0,85660/0,84635/0,84199/0,84057 | 0,877045/0,856605/0,846347/0,841987/0,840566 | sim |
| rel_RH nominal DEF | −0,005/−2,34/−3,50/−4,00/−4,16 % | −0,0046/−2,335/−3,505/−4,002/−4,164 % | sim |
| rel_RH_corr DEF | +4,38/+1,95/+0,73/+0,21/+0,039 % | +4,381/+1,948/+0,727/+0,208/+0,039 % | sim |
| ordens DEF | 1,17/1,42/1,80/2,41 | 1,169/1,422/1,804/2,410 | sim |
| balanço φM − γD | 5,741·10⁻¹³ (veredito); 1,5·10⁻¹³ (texto) | 5,74·10⁻¹³ | veredito sim, texto não |
| C2 bateria | 5,04205 células; ΔCa 0,036154 | 5,042048; 0,036154 | sim |
| C2 acelerado 2 VP | 12,718/13,702/14,149 | 12,7179/13,7025/14,1486 | sim |
| φ_max_ratio leitura B | 4,968 | 4,9683 | sim |
| R1/R2 | 265,2/11,14 | 265,23/11,140 | sim |
| contagem do veredito | 68: 45/14/9 | 68: 45/14/9 | sim |

Rodadas saltfines refeitas de forma independente (`rerun.py`, harness, mesmos Params): A N = 50 deu v_f/v = 0,0080032, x_f(20,1) = 0,536582, M na última célula 0,00134475 e n_cuts = 0. DEF N = 100 deu v_f/v = 0,856605, n_cuts = 2 e t_final 1,78875. São idênticos às séries gravadas.

## 6. Classes e conclusões (item 7)

- rel_RH (A), malha, Da, largura, fechamento local e balanço: aprovação justificada.
- rel_P reprovado, classe C: aceito; a explicação precisa da correção 1.1.
- RH nominal DEF e lin_ratio literal como falha de especificação (classe none): justificado. A forma fechada da matriz omite o CO2 do poro criado, e a correção foi confirmada independentemente.
- rel_RH_corr DEF N = 50–200, classe D: justificado. A convergência é monótona até 0,039 % em N = 800. A causa plausível é a frente de CO2 (contato espalhado ∝ √(dx·t)) ainda sobreposta à frente de dissolução em malha grossa; isso explica também a coincidência com 0,877 em N = 50.
- E_PQ registrado como classe E, positivo e decrescente: confirmado no fim e a 2 VP.
- E_sf N = 50: ver 1.2.
- Achados para o autor: os de número 1, 4, 5 e 7 seguem a evidência. O 2 e o 3 precisam da correção 1.1. O 6 precisa do ajuste do ponto menor 2.
