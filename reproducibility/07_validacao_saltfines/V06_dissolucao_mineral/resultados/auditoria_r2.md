# V06: auditoria adversarial, rodada 2

Fiz esta auditoria de forma independente. Em `V06_dissolucao_mineral/` só criei este arquivo. Meus scripts ficam fora do repositório (diretório temporário não arquivado, pasta `v06r2/`):

- `aud.py`: leitura direta dos CSV de `resultados/`, sem importar `compara.py`; RH e RH_corr resolvidas por brentq;
- `aud_def.py`: série DEF e extrapolação de Richardson;
- `aud_w.py`: larguras e meia altura do PHREEQC;
- `aud_e.py`: E_sf(t) por janela;
- `rerun.py`: rodada saltfines independente de `A_vb0open`, N = 100, feita pelo harness, sem gravar nada em `resultados/`.

**Veredito: `confirmed`.** Recomputei todas as métricas-chave e todas conferem. Os dois pontos materiais da rodada 1 foram corrigidos corretamente. Os pontos que restam são de texto ou de interpretação secundária (seção 3) e nenhum deles muda uma aprovação, uma reprovação ou uma classe.

## 1. Pontos materiais da rodada 1

### 1.1 Decomposição de rel_P (resolvido)

- Ca_eq de V01 = 0,0397704 mol/kgw, bloco `iv_absoluto_calcite_m0` com CO2(g) fixo (`V01_ancoras/gera_pqi.py:124`). O ΔCa da coluna é 0,0395096, igual nas três malhas; o batch fechado dá 0,0395098.
- V_b = Ca·V_cal/c_e_abs = 1089,838 cm³/kgw.
- Recalculei os fatores:
  - base: −2,7709 % em c e −2,7487 % em RH;
  - aberto contra fechado: +0,6601 % em c e +0,6547 % em RH;
  - total em RH: −2,1120 %.

  O RH_PQ calculado pela fórmula, 0,0081875, é igual ao medido.
- A rodada `A_vb0open` foi refeita de forma independente (`rerun.py`). O c_e é 0,00138632, com n_cuts = 0, v_f/v = 0,0082299 e rel_P = +0,5895 %. O resultado é idêntico à série gravada, inclusive x_f(20,1) = 0,5517274.
- A decomposição fecha: (1 − 0,02112)(1 − 0,00137)/(1 − 0,00072) − 1 = −2,176 % (N = 100), que é o rel_P medido.

### 1.2 E_sf a 2 VP (resolvido)

O critério passou a ser avaliado a 2 VP (t = 3). Recomputei E_sf = +0,7343 / +0,1816 / +0,0005 % contra a RH nominal. N = 50 reprova com classe D, como está registrado. O fim da rodada ficou como informação suplementar, medido contra RH_corr (+0,0599 / +0,0560 / +0,0162 %).

## 2. Conferência dos itens 1 a 7

**Especificação e desvios (item 1).** Os desvios 1 a 11 estão justificados e não enfraquecem o teste. Três deles reprovam onde uma leitura mais branda passaria: rel_P com o c_e da matriz, E_sf a 2 VP e a RH nominal mantida como linha. O desvio 1 (Ca absoluto em vez de ΔCa) está correto para esta coluna: o influente não tem Ca, então o salto da frente é Ca_eq − 0. A sensibilidade `A_dCa` dá −14,75 %.

**Unidades e bases (itens 2 e 6).** Deduzi as relações de forma independente:

- n_cal = (0,05/0,30)·1059,640/36,9 = 4,786088;
- RH de φM − γD: v_f/v = c_eq/(n + c_eq), com n = γD_max/φ0;
- acoplamento C–φ: [φC]v_f = u[C] dá C_a = C_b(u − v_fφ_b)/(u − v_fφ0).

O resultado é RH_corr(A) = 0,0080039 (C_a/C_b = 0,998655), RH_corr(DEF) = 0,840237 (0,737036) e RH_corr(lin25) = 0,0020171 (0,999663).

Também conferi:

- α_num = dx(1 + Cr)/2 = dx para Euler implícito upwind com Cr = 1;
- PHREEQC com 1 shift/célula (Cr = 1, sem dispersão numérica), de modo que `adx` reproduz a difusão numérica do DG0;
- 1 VP = φ0L/u = 1,5, então 2 VP = t = 3 = shift 2N;
- `-punch_frequency` N/5, que é múltiplo de 2N;
- Da = dt/eps = 60/30/15;
- leitura B: φ_max_ratio = 1 + n_vol/γ = 4,9683 e φ_max = 1,4905;
- R1 = 265,23, R2 = 11,140; com ΔCa, 304,73 e 12,799.

O efluente não entra em métrica temporal (só platô), por isso a convenção t_n − dt/2 não interfere.

**PHREEQC (item 3).** Nos .pqi conferi:

- `DATABASE` pitzer.dat; 50 °C; `pressure 150` (atm); `REACTION_PRESSURE 150`;
- CO2(g) 2,176091; água de formação com calcita + CO2(g) SI −1;
- `-diffusion_coefficient 0`, `-correct_disp false`, fluxo/fluxo;
- `-dispersivities N*0` ou `N*dx`; `-time_step` 0,3·dx; 670/1340/2680 shifts.

Nos 17 .pqo, os "error" encontrados são só as linhas "Percent error … = −0,00". O único WARNING é "Database file from DATABASE keyword is used". O md5 de cada .pqi atual é igual ao gravado em cada JSON. `checar_pqi.py` dá OK em todos. O .pqo informa 0 mixruns para α = 0 e 4 mixruns para α = dx.

**Harness (item 4).** Não há patch P1/P2 (`patches = []`), então não há influxo alterado e `balances_with_inflow` não se aplica. n_cuts = 0 nas rodadas A, A_eps2, A_dCa, A_vb0, A_vb0open e A_lin25.

Em DEF os cortes recomputados pela série são 4/2/2/1/0. Em N = 50 ficam no passo 1 (dt 0,00375) e no passo 4 (t = 0,07875, dt 0,015). Em N = 100 ficam no passo 1 (0,00375), e em N = 200 e 400 no passo 1 (0,001875). Todos estão fora da janela [0,45; 1,35].

O `water_err` ≈ 12,96 que aparece no `meta` não é defeito: M1 (linha 421) registra que o influxo de água não é contado. O pacote saltfines não foi editado: `git status` mostra só `GUIA.md`, alteração anterior.

**Recomputação (item 5).** Ver a tabela. Todas as métricas conferem.

**Classes e aprovação (item 7).** As classes estão corretas:

- rel_P: C;
- E_sf_2VP_N50: D;
- rel_RH_corr_DEF N = 50 a 200: D (Richardson com N = 200/400/800 dá ordem 1,62 e limite −0,043 % contra RH_corr);
- E_PQ: E, com N^−0,54 e N^−0,53;
- RH nominal DEF e lin_ratio literal: falha de especificação.

Nada foi ajustado para passar.

## 3. Pontos menores (correções de texto recomendadas)

1. **"Ordem 2,0" de E_sf(2 VP) é artefato.** O valor 2,0 vem de uma referência nominal que inclui o desvio constante de C–φ (−0,137 %), e o de N = 200 (+0,0005 %) é um cancelamento. Contra RH_corr, E_sf(2 VP) = +0,869 / +0,315 / +0,134 %, com ordens 1,46 e 1,23. Além disso, E_sf(t) oscila com o período de travessia de uma célula, dx/v_f = 3,75 / 1,87 / 0,94 (fig. 4, painel direito). O valor pontual depende da fase: em t = 4,5, N = 50 dá +0,011 %. O máximo em t ∈ [3; 6] contra RH_corr é 0,867 / 0,367 / 0,160 %, com ordens 1,24 e 1,20.

   A classe D e a reprovação de N = 50 continuam válidas. Mas "ordem 2,0" (linha `E_sf_2VP_ordem_N50_N100`, LEIAME 7.4, 8 e 10.5, achado 5) deve virar "≈ 1,2 a 1,5 contra RH_corr; o valor pontual depende da fase da travessia de célula".

2. **Sinal do desvio da coluna na decomposição de rel_P.** O LEIAME 7.2 e as notas `rel_P_A_N*` escrevem "mais C–φ −0,142 % e a própria coluna −0,083 %". Somado literalmente, isso dá −2,34 %, não −2,17 %. A coluna fica abaixo da própria RH, mas entra em rel_P com sinal **positivo** (+0,07 a +0,08 %), como o próprio texto de `A_vb0open` já faz corretamente.

3. **c_e e c_eq trocados.** O LEIAME 3 (tabela) dá c_e = 0,0013772 (A_vb0) e 0,0013863 (A_vb0open). O LEIAME 7.2 e o achado 3 chamam de "c_e" os valores 0,0013758 e 0,0013849, que são c_eq = 0,999·c_e. O achado 3 diz "0,0013758 em c_e sobre v_b0", quando o correto é c_eq (c_e = 0,0013772).

4. **Linha `n_cuts_total`.** O valor é 0 com "passou", mas cobre só as rodadas A. Os cortes de DEF estão apenas na nota. Sugiro renomear para `n_cuts_rodadas_A` ou registrar DEF numa linha separada.

5. **Tolerância da RH do PHREEQC.** O LEIAME 9, item 9, ainda diz "1 % para a RH do PHREEQC … (a linha usa 0,5 %)". O resumo do executor diz que o texto foi corrigido para 0,5 %, mas a frase continua dupla.

6. **`rel_RH_DEF_N50` conta como aprovada.** Está entre as 48 aprovações, e o próprio texto diz que passa por coincidência de dispersão. É transparente, mas convém dizer no resumo que uma das 48 aprovações é essa coincidência.

7. **Dispersão de malha.** Recomputei 9,69·10⁻⁵ contra 9,22·10⁻⁵ reportado. A diferença vem da inclusão de t = 3 com ou sem tolerância de ponto flutuante na janela (desvio de 5·10⁻⁶ em v_f). Fica muito abaixo do critério de 0,5 %.

8. **Anomalia das duas simulações TRANSPORT.** Continua sem causa. O .pqo informa "4 mixruns" também na segunda simulação, então a dispersão não está desligada no nível do esquema de mistura. A primeira simulação de cada arquivo de diagnóstico é idêntica à do arquivo isolado. As métricas não dependem da anomalia.

## 4. Métricas recomputadas

| Métrica | Reportado | Recomputado | Confere |
|---|---|---|---|
| v_f/v sf A (N = 50/100/200) | 0,008003/0,008004/0,008004 | 0,0080031/0,0080036/0,0080039 | sim |
| rel_RH A | −0,142/−0,137/−0,133 % | −0,1428/−0,1370/−0,1331 % | sim |
| rel_RH_corr A | ≤ 0,009 % | −0,0094/−0,0036/+0,0003 % | sim |
| v_f/v PQ α = 0 | 0,008181–0,008182 | 0,0081807/0,0081816/0,0081817 | sim |
| rel_P A | −2,170/−2,176/−2,173 % | −2,1705/−2,1758/−2,1734 % | sim |
| decomposição base / aberto-fechado / total (RH) | −2,749/+0,655/−2,112 % | −2,7487/+0,6547/−2,1120 % | sim |
| rel_P A_vb0open / A_vb0 / A_dCa | +0,589/−0,065/−14,8 % | +0,5895/−0,0649/−14,753 % (A_vb0open refeito: +0,5895 %) | sim |
| meia altura − inventário sf A | 0,09–0,11 célula | 0,0915/0,0974/0,1080 | sim |
| idem A_lin25 | 0,51/0,52/0,11 | 0,5094/0,5215/0,1082 | sim |
| idem PHREEQC | 0,086 | 0,0858/0,0858/0,0858 | sim |
| independência de Da | −7,1·10⁻⁷ | −7,13·10⁻⁷ | sim |
| largura 10–90 % e ordem | 1,39/1,61/1,59 célula; 0,78, 1,02; 0,90 | 1,386/1,611/1,590; 0,782, 1,019; 0,9007 | sim |
| E_sf 2 VP | +0,734/+0,182/+0,0005 % | +0,7343/+0,1816/+0,0005 % | sim (ordem: ver 3.1) |
| E_sf fim vs RH_corr | +0,060/+0,056/+0,016 % | +0,0599/+0,0560/+0,0162 % | sim |
| E_PQ fim / 2 VP | +1,29/+0,89/+0,62 %; +8,4/+6,2/+4,4 % | +1,291/+0,888/+0,617 %; +8,386/+6,247/+4,361 % | sim |
| lin_ratio literal / previsto / local | 0,250252 / 10⁻¹⁶ / 1 ± 2·10⁻¹⁶ | 0,2502523 / 0,2502523 / 1,0 | sim |
| lin_ratio PQ 0,25 / 0,07 | 0,679 / 0,427 | 0,67882 / 0,42704 | sim |
| v_f/v 25 % PQ / sf | 0,00557 / 0,002017 | 0,0055699 / 0,0020169 (−63,79 %) | sim |
| DEF v_f/v (N = 50…800) | 0,87705 … 0,84057 | 0,877045/0,856605/0,846347/0,841987/0,840566 | sim |
| rel_RH_DEF nominal | −0,005/−2,3/−3,5/−4,0/−4,2 % | −0,0046/−2,335/−3,505/−4,002/−4,164 % | sim |
| rel_RH_corr_DEF e ordens | +4,38/+1,95/+0,73/+0,21/+0,039 %; 1,17/1,42/1,80/2,41 | +4,381/+1,948/+0,727/+0,208/+0,039 %; 1,169/1,422/1,804/2,413 | sim |
| saída da frente DEF | t = 1,71–1,79 (1,14–1,19 VP) | 1,710/1,751/1,772/1,782/1,785 (1,140–1,190 VP) | sim |
| balanço φM − γD | 5,7·10⁻¹³ | 5,74·10⁻¹³ (DEF N = 400); A ≤ 1·10⁻¹³ | sim |
| φ_max_ratio leitura B | 4,968 | 4,9683 | sim |
| R1/R2 | 265,2/11,14 | 265,23/11,140 | sim |
| contagem do veredito | 79: 48/15/16 | 79: 48/15/16 | sim |
