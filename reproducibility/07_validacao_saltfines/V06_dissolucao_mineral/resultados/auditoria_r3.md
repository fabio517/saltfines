# V06: auditoria adversarial, rodada 3 (adendo W, leitura do autor)

Fiz esta auditoria de forma independente. Em `V06_dissolucao_mineral/` só criei este arquivo. Meus scripts e saídas ficam fora do repositório, na pasta `v06r3/` de um diretório temporário não arquivado:

- `aud.py`: lê diretamente os CSV e JSON brutos de `resultados/` (`sf_W*_serie.csv`, `phreeqc_v06_W_*_a0.csv`) e de `V01_ancoras/resultados/`, sem importar `compara.py` nem `compara_W.py`. A RH_corr é resolvida por brentq.
- `rerun.py`: refaz pelo harness, sem patch e sem gravar em `resultados/`, a rodada W com N = 50 e uma rodada de controle `G1` com N = 50. `G1` tem γ = 1 e φ_max_ratio = 1 + γ·0,05 = 1,0021, isto é, o mesmo inventário n = 0,0021, mas com poro criado igual ao mineral dissolvido.
- `pq/`: rerodada do PHREEQC sobre o arquivo `pqi/v06_W_N100_a0.pqi`, copiado sem alteração.
- `pqf/form_infl.pqi`: diagnóstico do auditor no PHREEQC. É a mesma coluna W com N = 100 e α = 0, com uma única mudança: o influente é a água de formação (solução 102, com Ca_form) saturada em CO2(g) a log10(150), e não a salmoura de NaCl sem Ca.

**Veredito: `issues`.** Todas as métricas-chave conferem com a recomputação independente:

- v_f/v, rel_RH, rel_RH_corr, rel_P, posição da frente;
- o fator 1/γ e a decomposição;
- a autoconsistência do PHREEQC;
- W_cabs.

As rerodadas reproduzem os valores gravados:

- saltfines W com N = 50: v_f/v = 0,35166590 e x_f(3,3) = 3,9095325, idênticos aos gravados;
- PHREEQC com N = 100: v_f/v = 0,38902978 e ΔCa = 0,0395096077, idênticos.

Nada foi ajustado para passar. Ainda assim, duas conclusões do adendo não decorrem da evidência:

- a atribuição do resíduo de rel_P "ao c_e, não a γ";
- a afirmação de que "o c_e coerente com a frente é o absoluto".

Há também uma linha de checagem tautológica (ver seção 2).

## 1. Pontos das rodadas anteriores

- **Rodada 1, pontos materiais 1 e 2:** resolvidos. A rodada 2 já os confirmou, e nada nas linhas antigas mudou: 79 linhas, 48 passam, 15 falham e 16 são registradas, o que bate com a contagem atual de 124 menos as 45 linhas W.
- **Rodada 2:** não teve ponto material. Os pontos menores 1, 2, 3 e 5 continuam sem resposta:
  - "ordem 2,0" continua no LEIAME, linhas 112 e 229;
  - as notas de `rel_P_A_N*` ainda dizem "a própria coluna −0,083 %";
  - o achado 3 da seção 10 ainda diz "0,0013758 em c_e sobre v_b0", quando esse valor é c_eq;
  - o item 9 da seção 9 ainda diz "1 % … (a linha usa 0,5 %)".

  O Histórico também não tem entrada "Rodada 2", como o próprio executor reconhece em `open_issues`. O ponto menor 2, sinal do desvio da coluna, **repete-se nas linhas W novas** (ver 3.2).

## 2. Pontos materiais desta rodada

### 2.1 O termo C–φ de W é consequência da hipótese 1/γ (classe E), e não um efeito genérico de "poro rígido"

O LEIAME (13.4, `W_cabs`) conclui: "o resíduo de −9,6 % em W vem do valor de c_e, não de γ nem do inventário n". As notas de `W_rel_P_N*` e a seção 13.4 tratam os −1,758 % de C–φ como algo "que o PHREEQC, de poro rígido, não tem". Pela RH acoplada, porém:

- C_a/C_b − 1 = −r·(D_max/φ0)/(1 − r);
- D_max/φ0 = n/γ.

O consumo de CO2 pelo poro criado é, portanto, proporcional a 1/γ. Medi isso de duas formas:

- **analítico** (brentq): com o poro criado igual ao mineral (D_max equivalente = γ·D_max = 0,00063), RH_corr = 0,357690, C_a/C_b = 0,998831 e desvio contra a RH nominal de **−0,075 %**. Em W o mesmo desvio é −1,758 %;
- **código** (rerodada `G1`, N = 50): v_f/v = 0,357701, ou seja −0,072 % contra a RH nominal, a 3·10⁻⁵ da previsão. A razão W/G1 é 0,351666/0,357701 = **0,98313**.

Dos −9,06 % de rel_P em N = 50, portanto, −1,69 % (fator 0,9831) vêm da hipótese de desagregação 1/γ. Só −0,07 % é C–φ que existiria com poro criado igual ao mineral. Em `W_cabs`, o resíduo de −1,88 % "dentro de 2 %" é quase todo efeito de classe E. As classes das linhas de critério não mudam: rel_P continua reprovado com classe C dominante. O que não decorre da evidência é o texto "não de γ" e a atribuição a "poro rígido".

**Correção exigida:** nas seções 13.4 e 13.7 (achados 1 a 3), nas notas de `W_rel_P_N*` e `W_cabs_rel_P_N100_diagnostico` e no resumo, decompor o termo C–φ em duas partes:

- poro criado igual ao mineral: −0,075 %;
- amplificação 1/γ: −1,69 %, classe E.

Convém registrar uma linha, por exemplo `W_rel_P_decomp_C_phi_1_sobre_gamma`, com classe E. A conclusão deve ficar assim: o resíduo vem do c_e (ou do influente, ver 2.2) e, em −1,7 %, da hipótese 1/γ.

### 2.2 "O c_e coerente com a frente é o absoluto" vale só para o influente sem Ca da bateria C2

O achado 3 da seção 13.7 e o `findings_for_author` recomendam, na prática, o Ca absoluto. No saltfines, porém, c_eq = c_e·χ/c_g se anula com C = 0. Logo M = 0 (estado inicial e influente) representa naturalmente a salmoura de formação, e M é o excesso de Ca sobre ela. A diferença de −9,6 % nasce de a coluna C2 injetar salmoura **sem Ca**: o influente dissolve também o Ca_form. A escolha do c_e não é a única causa.

O diagnóstico `pqf/form_infl.pqi` testa isso: mesma coluna W, N = 100, α = 0, n_cal = 0,062023, com o influente igual à água de formação saturada em CO2. Os resultados:

- Ca no influente: 0,0051558;
- Ca no platô: 0,0395358;
- ΔCa = 0,0343801;
- RH_PQ = 0,35663 e v_f/v = 0,35615 (autoconsistência −0,13 %);
- Δc equivalente = 0,0011640, contra 0,999·c_e(S3) = 0,0011708 (+0,58 %).

**Com o c_e da S3 (ΔCa), o saltfines W fica a −1,26 % dessa coluna e passaria os 2 %.** O resíduo é o C–φ de 2.1 mais +0,37 % de c_e.

**Correção exigida:**

- qualificar o achado 3 da seção 13.7, o resumo e as notas de `W_rel_P_decomp_agua_de_formacao`: o c_e absoluto é o coerente **com a coluna C2, cujo influente não tem Ca**; o c_e por ΔCa (S3) é o coerente com um influente de salmoura de formação, que é também a situação de campo, onde o CO2 se dissolve na salmoura residente;
- dizer ao autor que a escolha depende do influente, e não apenas do c_e.

Recomendo registrar o diagnóstico como linha registrada, ou como uma rodada própria do executor com `.pqi` gerado por script. O meu fica só num diretório temporário.

### 2.3 `W_inventario_n_igual` é tautológica e o valor 0 não corresponde à entrada real

A linha compara n = γ·D_max/φ0 com n_cal·V_cal/V_b, em que n_cal vem do manifesto, que é derivado do próprio n. O valor 0 é tautológico. Os `.pqi` gravam `Calcite 0 0.062023` (6 casas), e a calcita inicial lida no `.sel` é 0,06202300000138. O desvio real do inventário do PHREEQC contra n é **−4,72·10⁻⁶**, acima do limite de 10⁻⁹ que o próprio executor fixou.

O efeito físico é desprezível: cerca de 3·10⁻⁶ em RH_PQ, enquanto a autoconsistência com o n_cal do arquivo e com o do manifesto difere em 3·10⁻⁶ (−0,6293 % contra −0,6290 % em N = 50). Mas a linha afirma uma igualdade que a entrada não tem.

**Correção exigida:** calcular a linha a partir da calcita inicial do `.sel`. Em seguida há duas saídas:

- justificar e declarar uma tolerância compatível com o arredondamento, por exemplo 10⁻⁵;
- gerar o `.pqi` com mais casas e rerodar.

A segunda é uma correção de procedimento, não um ajuste: o resultado não muda.

## 3. Pontos menores

1. **Borda da janela em ponto flutuante (repete o ponto menor 7 da rodada 2).**
   - Com N = 100, t = 1,4999999999999976 fica fora de `t >= 1,5` (120 pontos; com N = 50 e 200 são 61 e 241). Com o ponto incluído, rel_RH_corr N = 100 é +2,1·10⁻⁶, e não −1,3·10⁻⁵.
   - A dispersão entre malhas cai de 1,53·10⁻⁵ para **1,5·10⁻⁶**. A independência de Da (W_eps2, que também exclui o ponto) passa de −4,5·10⁻⁶ para +3,3·10⁻⁷.
   - Também W_cabs: rel_RH_corr = −5,5·10⁻⁶, e não −1,5·10⁻⁵.

   Nenhuma aprovação muda, mas a janela deve usar tolerância (por exemplo `t >= PV − 1e-9`), como já se faz no limite superior.
2. **Sinal da coluna nas notas de `W_rel_P_N*`.** O texto diz "mais C-phi −1,758 % e a própria coluna −0,629 %". A soma literal dá −10,40 % (N = 50), enquanto o medido é −9,06 %. A coluna entra dividindo: (1 − 0,08011)(1 − 0,01758)/(1 − 0,00629) − 1 = −9,056 %. Reescrever como "a coluna abaixo da própria RH (−0,63 %) entra com sinal positivo".
3. **Explicação de `W_PQ_vf_v_contra_RH_N50`.** A taxa de inventário do PHREEQC por intervalo de saída oscila entre −1,85 % e +2,79 % da RH nas três malhas. A causa é o Ca acumulado na célula da frente, que varia entre 0 e ΔCa/n_cal = 0,64 célula, enquanto o inventário conta só a calcita. Isso aparece na fig8 (painel direito, curva tracejada). A falha de N = 50 é esse serrilhado numa janela de 13 pontos, não "um intercepto". A classe D está correta, mas o texto deve dizer isso. O mesmo serrilhado (±0,3 célula) entra em `W_posicao_frente_sf_contra_PQ_N*`.
4. **Linhas redundantes.** `W_poro_total_sf_sobre_mineral_PQ_N*` são 1/γ vezes x_f,sf/x_f,PQ: mineral sf/PQ = x_f sf/PQ a 10⁻¹⁴. Não é erro, mas são as mesmas três medidas de `W_posicao_frente_*` reescaladas, e convém dizê-lo.
5. **`W_poro_criado_por_vol_salmoura_contra_mineral_PQ` (classe E)** tem como valor 20,27, que mistura o fator 1/γ (E) com o resíduo 0,8515 (C). A nota explica, mas a referência 23,81 sugere uma comparação. Seria mais limpo registrar o fator E como 23,81 (já medido em `W_fator_desagregacao_medido`) e deixar 0,8515 na linha C.
6. **c_g de W.** As rodadas usam c_g = 0,16 (S0) e c_inlet = 0,999·0,16, enquanto a S3 tem c_g = 0,0263. Só a razão c_inlet/c_g entra nesta coluna monofásica, então o resultado é o mesmo. O LEIAME diz que "c_g não participa"; mais exato seria "só a razão c_inlet/c_g participa".
7. **Figura 8 (painel esquerdo):** a legenda sobrepõe a linha x = L. É cosmético.
8. **Pontos menores 1, 3 e 5 da rodada 2 e entrada "Rodada 2" no Histórico:** pendentes (seção 1).
9. **MATRIZ_VALIDACAO.md** ainda descreve S3 como leitura A (linha 91). O executor já registrou isso como pendência fora do escopo.

## 4. Conferências que passam

- **Mapeamento do inventário.**
  - n = 0,042·0,015/0,30 = 0,0021;
  - n_cal = n·V_b/V_cal = 0,0021·1089,838/36,9 = 0,0620233 mol/kgw;
  - c_e(S3) = (Ca_eq − Ca_form)·V_cal/V_b = (0,0397704 − 0,0051558)·36,9/1089,838 = 0,00117199, idêntico a `conjuntos.json`;
  - V_b é o mesmo nos dois lados, de modo que RH_PQ não depende da base.
- **RH (dedução própria).** Para φM + γ(D_max − D), o salto dá v_f/v = c_a/(n + c_a), com c_a = 0,999·c_e·C_a/C_b. Para φC com u constante, C_a/C_b = (1 − r·φ_b/φ0)/(1 − r), com φ_b = 0,315. O resultado é RH = 0,357959, RH_corr = 0,351665 e C_a/C_b = 0,972879. O platô de M medido (0,00113907) é igual a 0,999·c_e·C_a/C_b a 5·10⁻¹⁶.
- **PHREEQC.**
  - md5 dos três `.pqi` α = 0 iguais aos dos JSON;
  - na rerodada, os únicos "error" do `.pqo` são as linhas "Percent error … −0,00";
  - pitzer.dat, 50 °C, 150 atm, `-dispersivities 0`, `-diffusion_coefficient 0`;
  - 110/220/440 shifts, saída a cada N/10, time_step = φ0·dx/u.
- **Harness.**
  - `patches = []` e n_cuts = 0 em W, W_eps2 e W_cabs;
  - Da = 60/30/15;
  - balanço ≤ 6,2·10⁻¹⁴ e fechamento local M/C ≤ 3,8·10⁻¹³ (lidos de `metricas_W.json`);
  - φ_max = 0,315.
- **Consistência dos artefatos.** `vcomum.tabela_veredito_md('V06')` gera 124 linhas e todas estão literalmente no LEIAME (seções 8 e 13.5). As contagens são:
  - total: 73 passam, 26 falham, 25 registradas;
  - linhas W: 25 passam, 11 falham, 9 registradas.

  Elas batem com o LEIAME e com o resultado devolvido.
- **Classes.**
  - W_rel_RH como especificação (none) tem apoio em W_rel_RH_corr (≤ 2·10⁻⁶ com a janela corrigida) e segue o critério já aceito em DEF; a matriz omite o C–φ ("o aumento de φ atrás da frente não entra");
  - rel_P, posição e razão de mineral: classe C;
  - fator 1/γ registrado como E, conforme a decisão do autor;
  - PHREEQC N = 50: classe D.

  Ressalvas em 2.1 e 2.2.

## 5. Métricas recomputadas

| Métrica | Reportado | Recomputado | Confere |
|---|---|---|---|
| n, n_cal | 0,0021; 0,0620233 | 0,0021; 0,06202329 (no .pqi: 0,062023) | sim (ver 2.3) |
| RH nominal / RH_corr / C_a/C_b | 0,35796 / 0,35167 / 0,9729 | 0,357959 / 0,351665 / 0,972879 | sim |
| v_f/v sf W (N = 50/100/200) | 0,351666 / 0,351661 / 0,351665 | 0,3516659 / 0,3516605 (excluindo t = 1,5; incluindo: 0,3516658) / 0,3516654 | sim |
| rel_RH W | −1,758 / −1,760 / −1,758 % | −1,7581 / −1,7596 / −1,7582 % | sim |
| rel_RH_corr W | +2,5·10⁻⁶ / −1,3·10⁻⁵ / +9,4·10⁻⁷ | +2,45·10⁻⁶ / −1,28·10⁻⁵ (com t = 1,5: +2,1·10⁻⁶) / +9,4·10⁻⁷ | sim (3.1) |
| v_f/v PHREEQC α = 0 | 0,38668 / 0,38903 / 0,38876 | 0,3866836 / 0,3890298 / 0,3887634 (rerodada N = 100: 0,3890298) | sim |
| ΔCa coluna, RH_PQ | 0,0395096; 0,38913 | 0,03950961; 0,389132 | sim |
| autoconsistência PQ | −0,629 / −0,027 / −0,095 % | −0,6293 / −0,0263 / −0,0948 % | sim |
| rel_P W | −9,055 / −9,605 / −9,542 % | −9,0559 / −9,6058 / −9,5426 % (pela decomposição: −9,0556 / −9,6041 / −9,5423 %) | sim |
| decomposição em RH: formação / c_inlet / aberto-fechado / total | −8,323 / −0,061 / +0,402 / −8,011 % | −8,3233 / −0,0610 / +0,4022 / −8,0107 % | sim |
| x_f(3,3) sf / PQ | 3,9095/3,8883/3,8784; 4,3000/4,2968/4,2809 | 3,90953/3,88829/3,87838; 4,30000/4,29679/4,28088 | sim |
| posição sf/PQ − 1 (células) | −9,08/−9,51/−9,40 % (−3,90/−8,17/−16,10) | −9,081/−9,507/−9,402 % (−3,905/−8,170/−16,100) | sim |
| x_f/(RH_corr·v·t) − 1; intercepto | +1,07/+0,52/+0,26 %; 0,396–0,397 célula | +1,066/+0,516/+0,260 %; 0,396/0,396/0,397 | sim |
| intercepto PQ (células) | 0,323/0,200/0,268 | 0,323/0,200/0,267 | sim |
| x_f/L | 0,782/0,778/0,776 | 0,7819/0,7777/0,7757 | sim |
| fator medido D/(φM + saída) | 23,809524 | 23,8095238 (N = 50, 100, 200) | sim |
| c_eq medido; poro c_eq/γ; mineral PQ | 0,0011391; 0,027121; 0,0013377 | 0,00113907; 0,0271206; 0,00133773 | sim |
| razão poro sf/mineral PQ; mineral sf/PQ; nominal | 20,27; 0,8515; 0,8752 | 20,2737; 0,85149; 0,87523 | sim |
| poro total sf/mineral PQ | 21,65/21,55/21,57 | 21,648/21,546/21,571 | sim |
| W_cabs: c_e, v_f/v, rel_P, rel_RH, rel_RH_corr | 0,0013391; 0,38170; −1,884 %; −1,910 %; −1,5·10⁻⁵ | 0,00133907; 0,381702; −1,8835 %; −1,9091 %; −5,5·10⁻⁶ (com t = 1,5) | sim (3.1) |
| independência de malha | 1,53·10⁻⁵ | 1,5·10⁻⁶ (janela coerente) | sim (passa; ver 3.1) |
| independência de Da | −4,5·10⁻⁶ | +3,3·10⁻⁷ (janela coerente) | sim (passa; ver 3.1) |
| inventário n igual | 0 | −4,72·10⁻⁶ (calcita real do .pqi) | **não** (2.3; efeito físico nulo) |
| C–φ com poro criado = mineral (controle G1) | não reportado | analítico −0,075 %; código −0,072 %; W/G1 = 0,98313 | novo (2.1) |
| coluna com influente de formação | não reportado | v_f/v PQ = 0,35615; rel_P(W, S3) = −1,26 % | novo (2.2) |
| contagem do veredito | 124: 73/26/25; W 45: 25/11/9 | 124: 73/26/25; W 45: 25/11/9 | sim |
