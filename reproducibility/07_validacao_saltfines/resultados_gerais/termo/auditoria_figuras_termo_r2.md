# Auditoria das figuras termodinâmicas, rodada 2 (correções da rodada 1 e textos)

**Data:** 15/10/2026, das 15h24 às 15h50.
**Objeto:**

- `comum/figuras_termo.py` (md5 `f2e41c8db949251411942b025b31e093`, gravado às 15h22min35s);
- `resultados_gerais/termo/numeros_figuras.json` (md5 `fad418a8f65abec91f9a02bc5b4d235e`, 69 itens);
- os seis PNG `resultados_gerais/figuras/termo_*.png` e os seis PDF `thesis/Figures/phreeqc-thermo-*.pdf` (15h22min36s a 15h22min37s);
- `thesis/Chapters/Chp3.tex` (md5 `8edca9da…`, 15h23min30s) e `RELATORIO_VALIDACAO.md`, seção 4.4 (md5 `9bad5b07…`, 15h24min13s).

`termo_dados.py`, `termo_TP.csv` e `termo_carbonato.csv` não mudaram (mesmos md5 da rodada 1). Nenhum arquivo do projeto foi editado e não houve git.

**Método.**

1. Reexecutei as seis funções `fig_*` da versão nova com saída num diretório temporário.
2. Recalculei, das fontes primárias, cada número dos parágrafos e legendas alterados da tese e da seção 4.4 do relatório: A1, B6, V01, V06, V07 (séries e `phreeqc_derivados.json`), V09 (`LEIAME.md`, seção 6.1) e V12 (npz, json e `historico.csv`).
3. Inspecionei os PNG em recortes ampliados, li o texto dos PDF com `pdftotext` e conferi o `main.log` e o `.aux` da compilação da tese.

## Veredito

- **Os três pontos materiais da rodada 1 estão resolvidos** (seção 1).
- **Reprodução integral.** Os 69 números de `numeros_figuras.json` se reproduzem exatamente na reexecução, e os seis PNG são idênticos, byte a byte, aos regenerados. Os PDF da tese têm os mesmos rótulos. A compilação não tem referência indefinida, e os números de figura que o relatório cita (3.3, 3.5, 3.6, 3.8, 3.9 e 3.12) batem com o `.aux`.
- **Os números citados conferem** com `numeros_figuras.json` ou com a fonte declarada (seção 4), com as pequenas ressalvas da seção 3.
- **Há um ponto material novo, no texto da tese**: R2‑M1, seção 2.
- **Há um problema visual novo, menor**: N1, a curva "PHREEQC, path" da Figura 2(c).

---

## 1. Situação dos pontos da rodada 1

| ponto | situação | evidência |
|---|---|---|
| M1 (perfis b) | **resolvido** | O c_g das duas rodadas aparece em traço cheio e o c_w só do S2, tracejado, ambos nas cores dos conjuntos. Há a nota "S1 keeps the declared c_w = 0.08: physical / constant = 1/51 to 1/62" (r = 0,019524 e 0,016113). Título e chaves do `NUM` foram trocados. A legenda ficou na faixa S_ℓ < 0,30, sem dados. Tese l. 1349–1350 e relatório l. 335 corrigidos. |
| M2 (referência c) | **resolvido** | O rótulo do S0 está abaixo da reta e não toca a legenda (recorte ampliado e pdftotext: "S0 (declared)" sai inteiro). Ver o problema novo N1 no mesmo painel. |
| M3 (secagem a) | **resolvido** | Trecho inicial linear em G até o primeiro pacote (G = 12,21; f_W(0,3) = 5·10⁻⁴). A curva do PHREEQC agora coincide com a do S2 em G pequeno. |
| m1 | resolvido | `mCO2_eqphase`: TDS de 116,93 g/kgw (BASE) e 116,890 (Snøhvit, exato). Valores de c_g iguais aos da rodada 1 (ex.: BASE 0,027757). |
| m2 | resolvido | Conversão de ω pelo caminho com CO₂ (`omega_cr_com`); o recorte na salinidade do aquífero está declarado na legenda da tese. |
| m3 | incorporado | Mecanismo, herança do c_e e γ declarados e contraste com o S3 estão na tese (l. 1342–1347) e no relatório (l. 334). Ver N4. |
| m4 | resolvido | Eixo em χ/c_g na base aparente. NUM: 5,2228 e 2,5787; cruzamento em 0,0033 (ver N2). |
| m5 | parcial | Código e relatório (l. 292) declaram o ponto final. A tese ainda tem três valores sem ponto final declarado (N9). |
| m6 | resolvido | "over the 46/43 at P ≥ 45 bar" nos painéis; `ref_y_n_P45` = 43; viés por temperatura no texto (ver N6). A docstring ainda diz "64 pontos" (N10). |
| m7 | feito, com problema novo | Curva do caminho do V01 até m = 6,1822 (0,43905), mas ela quase não se vê e se confunde com a do S0 (N1). |
| m8 | parcial | Contraste melhorado, "300 bar" afastado do Snøhvit e legenda dos casos de campo em (c), mais a nota sobre a região quase crítica na legenda. Em (a), "300 bar" continua sobre "75 bar" (N8). |
| m9 | resolvido | Legenda deslocada, seta com `shrink 0` (a ponta toca a curva do S0) e marcadores de (b) nas cores dos conjuntos. Rodadas em traço cheio, convenção declarada no relatório. |
| m10 | resolvido | x_D é o cruzamento interpolado e é conferido por asserção contra `historico.csv` (2,97086 e 4,60429; chaves `perfis_*_x_D_igual_V12`). A supersaturação do S2 (1,05) está no texto. |
| m11 | resolvido | Opção `--num`. |

---

## 2. Ponto material novo

### R2‑M1. Tese, l. 1353–1355: o "fator 1,128" não é o efeito integrado de H7 nos perfis simulados

**Texto novo:** "The error of hypothesis (H7) is therefore confined to the cells where salt precipitates, and its integrated effect on drying is the factor 1.128 of the isolated cell."

**O valor está certo:** 1,128 é o `fator_aw` do V07 = G₉₉,PQ/G₉₉,PQ(y constante = y₀) = 1,1276 (`V07_celula0D/LEIAME.md`, l. 475 e 647).

**A afirmação contradiz o próprio V09**, que é justamente a versão 1D do mesmo mecanismo:

- Na cadeia D3 do PHREEQC a 50 °C/150 atm, só a primeira célula custa cerca de 1,126 vez o analítico: 10 992 mol para secar, contra 9762 mol = (W₀/M_w)(1 − y₀)/y₀.
- Os intervalos seguintes valem de 9742 a 9746 mol. A média dos seis intervalos fica a −0,12 % do analítico (V09 `LEIAME.md`, seção 6.1).
- A célula seguinte pré-seca 12,7 % antes de a anterior secar. É esse gás úmido de jusante que absorve o efeito de a_w.
- Com c_w = y₀ (S2), o saltfines reproduz a velocidade da frente do PHREEQC a 1 %: r_front de 1,0082 a 1,0099. A diferença se explica por 1/(1 − y₀) e pelo vapor à frente, sem parcela de a_w (V09, l. 274 e 322).
- O guia da bateria diz o mesmo: "a frente anda exatamente a 1/w0 por célula" (`00_LEIAME_GERAL.md`, 5.4).

Portanto, no 1D o efeito integrado de H7 sobre a secagem é menor que 1 % na velocidade da frente; o fator 1,128 vale só para a célula isolada (ou para a primeira célula). Ele aparece como forma da frente (pré-secagem que o fechamento constante não produz), não como fator no gás. A frase faz o leitor esperar do 1D um erro de 12,8 % que a validação mostrou não existir.

**Correção exata** (tese, l. 1353–1355):

> "The error of hypothesis (H7) is therefore confined to the cells where salt precipitates. In an isolated cell it costs a factor of $1.128$ in gas (V07); along a dry front the next cell pre-dries by $12.7\%$, and the front keeps the speed set by the aquifer $c_w$ within $1\%$ of PHREEQC (V09), so the constant closure changes the shape of the front rather than its speed."

O relatório (l. 337) não tem esse erro: diz só que o erro fica nas células onde o sal precipita.

---

## 3. Pontos menores (novos ou residuais)

### N1. Figura 2(c): a curva "PHREEQC, path (V01, 150 atm)" quase não se vê e se confunde com a do S0

- A curva, tracejada em cinza escuro, fica sob a linha grossa do `pitzer` de m₀ até 5,7. Só se vê o trecho final de 5,7 a 6,18, que vai de 0,47 a 0,44.
- A amostra dela na legenda é visualmente igual à reta preta tracejada do S0 (≈ 6 mol/kg), logo abaixo da legenda. A leitura certa depende só do rótulo "S0 (declared)".
- O relatório (l. 285) descreve essa curva como "traço interrompido", mas a mesma seção reserva o traço interrompido às constantes e formas fechadas.
- **Correção** (l. 193–195): desenhar o caminho do V01 com estilo próprio e por cima do `pitzer`, por exemplo `color=MUTED, linewidth=0.9, linestyle="-", marker=".", markevery=8, zorder=4`, ou só o trecho m > 5,7 com um marcador em (6,18; 0,439) e o rótulo "0.44 at halite saturation (V01)".

### N2. Relatório l. 324: o desvio máximo de χ/c_g em relação a x é 2,7 %, não 2,5 %

O fator (v_b0 + n_sat V̄)/(v_b0 + x n_sat V̄) vale 1,0270 quando x → 0, 1,0267 em x = 0,01, 1,0251 em 0,07 e 1,0201 em 0,25. Correção: "até 2,7 %".

### N3. Relatório l. 292: "o GAS_PHASE direto" vale só para o c_w

A âncora de c_g do V01 (`c_g_ap_sat`) usa EQUILIBRIUM_PHASES sobre a salmoura saturada sem CO₂ (m = 6,32); a de c_w (`c_w_vol_sat`) usa o GAS_PHASE. Correção: "...usam a saturação sem CO₂ (m = 6,32) e, para c_w, o GAS_PHASE direto".

### N4. "3,5 %" e "2 %" do S3 não estão em `numeros_figuras.json`

- **"hold to within 3.5%"** (tese l. 1347; relatório l. 334).
  - Vem da leitura sem recorte pelo caminho com CO₂ (rodada 1, m2). Sobre todas as células à frente da frente, c_g/constante vai de 1,0316 a 1,0358 no S2 e de 0,9896 a 1,0273 no S1.
  - O máximo é 3,6 %, não 3,5 %. Correção: "within 4 %" ou "3.6 %".
  - O painel (b) mostra 1,000 nessa região por causa do recorte declarado, de modo que o número não se vê na figura.
- **"2 %" do S3** (tese l. 1346; relatório "1,9 %", l. 334): confere. Em `A_S3_N1000`, PVI 0,3, ω/ω₀ − 1 = +1,90 %; em N500 e N2000 e PVI ≥ 0,1 fica entre +1,8 % e +2,0 %.
- **Rastreabilidade.** Nenhum dos dois é gravado pelo script. Sugestão: acrescentar `perfis_S2_cg_sem_recorte_max` = 1,0358, `perfis_S1_cg_sem_recorte_max` = 1,0273 e `perfis_S3_omega_sobre_omega0_adiante` = 1,019 (V12 `A_S3_N1000`), para que todo número citado venha do arquivo.

### N5. Tese l. 965: "exact at saturation" vale só com normalização

No lote fechado, em χ = c_g, c_eq(formação) = 0,0011661, contra c_e(S3) = 0,0011720 (sistema aberto): −0,50 %. A igualdade é exata só no painel normalizado (b). Correção: "matches the closed batch at saturation within 0.5%".

### N6. Tese l. 686–687: "from −4% at 50 °C to +14% at 75 °C" omite os extremos

- Os desvios com sinal são −1,2 % a 40 °C (n = 6), −3,6 % a 50 °C (n = 22), +13,8 % a 75 °C (n = 13) e −12,5 % a 100 °C (n = 2).
- "from … to" lê-se como faixa, mas o valor de 100 °C fica fora dela.
- O relatório (l. 284) escreve "−3,6 % a 50 °C e +13,8 % a 75 °C", o que é correto.
- Correção na tese: "−4% at 50 °C and +14% at 75 °C".

### N7. Carbonato: a curva do `phreeqc.dat` usa V̄ e v_b0 do `pitzer.dat`

`chi_sobre_cg` (l. 519–523, 534) aplica `MAPA` (pitzer) com o n_sat do `phreeqc.dat`. O efeito sobre o eixo é de poucos décimos de por cento numa curva rotulada como sensibilidade. Basta registrar no comentário.

### N8. Elementos gráficos residuais

- Janela (a): "300 bar" continua impresso sobre "75 bar", porque as isóbaras de c_s quase coincidem. Correção: em (a), omitir o rótulo de 75 bar ou deslocá-lo para baixo da reta do S1.
- Perfis (a): a anotação "kinetic supersaturation…" aponta para x/x_D = 1 + dx/x_D = 1,027, resto do x_D por célula. O pico do S1 agora está em x/x_D = 0,991, e a ponta fica cerca de 0,035 à direita da linha. Correção (l. 666): `xy=(x_celula_seca/x_D, pico)`.

### N9. Tese: três valores para a queda de c_w na saturação, sem ponto final declarado

| linha | valor | origem e ponto final |
|---|---|---|
| l. 813–814 e 1406 | c_g 50,2 %, c_w 18,3 % | âncoras do V01, saturação sem CO₂, m = 6,32 |
| l. 826 | "about half", c_w 18 % | figura do caminho: c_g até m = 6,18, c_w até m = 6,31 |
| l. 1349 | c_w 17 % | perfis, m = 6,18 |

Todos estão certos para o seu ponto final. O relatório (l. 292) explica isso; a tese não. Correção: na l. 813, "(V01 anchors, at the CO₂-free saturation molality)", e na l. 1349, "at the halite saturation of the CO₂-saturated brine".

### N10. Docstring de `figuras_termo.py`

A l. 7 ainda diz "64 pontos"; a fonte tem 65 linhas, com 50 medidas de x e 50 de y.

### N11. Dois "fator_aw" no V07

- O veredito do V07, citado pela tese, usa y₀ do V01: 1,1276.
- `phreeqc_derivados.json` → `B3.fator_aw` usa o y do primeiro pacote: 1,1253.
- Quem conferir o 1,128 no JSON encontrará 1,1253. Sugestão: citar a linha do veredito como fonte.

---

## 4. Conferência dos números citados (pergunta 2)

Abreviações: T = tese (`Chp3.tex`), R = relatório (seção 4.4).

| número no texto | onde | fonte | valor recalculado | situação |
|---|---|---|---|---|
| 1,8 % sobre 46 | T l. 682–683; R | `ref_x_dev_medio_pct_P45`, `ref_x_n_P45` | 1,8411 %; 46 | ✓ |
| 8,3 % sobre 43 | T l. 685; R | `ref_y_dev_medio_pct_P45`, `ref_y_n_P45` | 8,3243 %; 43 | ✓ |
| viés −4 % (50 °C) e +14 % (75 °C) | T l. 686–687; R (−3,6 % e +13,8 %) | A1 `A1_exp_agua_pura.csv` | −3,64 %; +13,77 % | ✓ (redação: N6) |
| 7 % e 15 % (salting-out) | T; R | grade A1 a 50 °C/150 bar | pitzer até 6,6 %; phreeqc.dat até 15,2 % | ✓ |
| 0,87 contra 0,44 | T; R (0,871 e 0,439) | `ref_mCO2_implicito_S1_sat`, `ref_mCO2_PHREEQC_caminho_sat` | 0,87123; 0,43905 (m = 6,1822) | ✓ |
| 5,7 mol/kg, sete vezes | T; R (5,69) | `ref_mCO2_implicito_S0_m0` | 5,6904; 7,05× | ✓ |
| faixas da janela | T l. 832–834; R | `janela_*_min/max` | 0,1470–0,1548; 0,0142–0,0315; 2,18·10⁻⁴–5,44·10⁻³; 6,12·10⁻⁴–1,46·10⁻³ | ✓ |
| fator 25 | T; R | razão c_w máx/mín | 24,93 | ✓ |
| −8 % a +3,5 % (PR contra SW) | T l. 915; R | `00_LEIAME_GERAL.md` 5.1; B6; grade A1 | Utsira −7,99 %, Ketzin +3,48 %; grade (35–65 °C, 75–100 bar) −7,73 % a +3,51 % | ✓ |
| casos de campo, c_g de 0,0141 a 0,0385 | R | `janela_casos_campo` | 0,014072; 0,038496 | ✓ |
| ×82, 64, 1,27 | T l. 1046–1047; R | `secagem_G99_*` | 81,51; 64,37; 1,2663 | ✓ |
| 0,87 (13,3 %) | T; R (0,867) | `secagem_razao_S2_sobre_PHREEQC` | 0,86739 | ✓ |
| 10 897 mol | T l. 1032 | V07 `B3.n_99_mol` | 10 897,16 | ✓ |
| 1,128 e "a 0,6 %" | T l. 1039–1040 | V07, veredito `fator_aw` = 1,1276; r_aq contra r_ef/fator_aw | 1,1276; 0,58 % | ✓ (ver N11) |
| 0,50/0,56; 0,13/0,065 | T; R | `secagem_fV_inicio_*`, `secagem_teto_*` | 0,5 e 0,5619; 0,13 e 0,06513 | ✓ |
| expoente 0,48 | T l. 963–964; R | `carbonato_expoente_medio_0p01_1` | 0,4844 | ✓ |
| 2,6 e 5,2 | T l. 966–967; R | `carbonato_razao_form_x0.25/0.07` | 2,5787; 5,2228 | ✓ |
| normalizados 0,645/0,688 e 0,366/0,433; 0,679 em Ca | R | `carbonato_norm_*`; V06 | 0,64468/0,68776; 0,36560/0,43343; 0,67882 | ✓ |
| 0,3 % (cruzamento 0,0033) | T l. 968; R | `carbonato_cruzamento_S0_chi` | 0,0033001 | ✓ |
| "exact at saturation" | T l. 965 | lote fechado contra S3 | −0,50 % | redação (N5) |
| x_D 2,971 e 4,604 | R | `perfis_*_x_D` = V12 `x_dry30` | 2,97086; 4,60429 | ✓ |
| 0,40 contra 0,44 (0,397 e 0,404) | T l. 1341; R | `perfis_*_omega_sobre_cs_adiante`; ω₀/c_s | 0,39663 e 0,40363; 0,43814 | ✓ |
| φ/φ₀ → 1,05; c_e = 0,015, γ = 0,042 | T; R | V12 npz/json | 1,0496 (S2), 1,0383 (S1); params de `L_S2_N400` e `B_S1` | ✓ |
| S3: 2 % (1,9 %; 0,4465; 0,967) | T l. 1346; R l. 334 | V12 `A_S3_N1000`, PVI 0,3 | +1,90 %; 0,4465; 0,9666 | ✓ (fora do NUM: N4) |
| "within 3,5 %" | T l. 1347; R l. 334 | leitura sem recorte (rodada 1, m2) | máximo 3,58 % (S2) | ≈ (N4) |
| c_g "half" (0,511) | T l. 1349; R | `perfis_*_cg_fis_sobre_const_min` | 0,51066 | ✓ |
| c_w 17 % (0,827) | T l. 1349; R | `perfis_S2_cw_fis_sobre_const_min` | 0,82693 | ✓ (ponto final: N9) |
| 51 a 62 | T l. 1350; R | `perfis_S1_cw_fis_sobre_cw_decl` | 1/0,019524 = 51,2; 1/0,016113 = 62,1 | ✓ |
| 1,05 e 1,94 | T l. 1351–1352; R | `perfis_*_omega_sobre_cs_max` | 1,0485; 1,9394 | ✓ |
| "integrated effect … 1.128" | T l. 1354–1355 | V07/V09 | ver R2‑M1 | **material** |
| 50,2 % e 18,3 % | T l. 813–814 e 1406; R l. 292 | V01 veredito (`variacao_c_g/c_w_caminho`) | 50,19 %; 18,31 % | ✓ (ponto final: N9; R: N3) |
| c_g de 0,0263 a 0,0134; 1,96×; 18,1 % | R l. 292–293 | `caminho_*` | 0,026302; 0,013432; 1,9582; 18,117 % | ✓ |

---

## 5. Revisão visual dos seis PNG (pergunta 3)

| figura | resultado |
|---|---|
| `termo_referencia` | (a) e (b) mostram "over the 46/43 at P ≥ 45 bar"; o rótulo do S0 em (c) está livre. **N1** é novo. |
| `termo_caminho` | sem mudança (PNG idêntico ao da rodada 1); nada a apontar. |
| `termo_janela` | contraste das isóbaras melhor; "Sn" livre; legenda dos casos de campo em (c), sem colisão. Resta "75 bar" sob "300 bar" em (a) (N8). |
| `termo_secagem` | PHREEQC correto em G pequeno; legenda livre; a seta toca as duas curvas; (b) com marcadores nas cores dos conjuntos. Detalhe gráfico: os rótulos "S0, $c_w$ 0.08" estão sem o sinal "=". |
| `termo_carbonato` | eixo em χ/c_g; "×5.2" e "×2.6" corretos; nada novo. |
| `termo_perfis` | cores dos conjuntos coerentes entre (a) e (b); c_w só do S2; nota do S1 legível; faixa "S_ℓ < 0.30" coerente com o x_D interpolado (a célula que seca do S2 fica em 0,968, dentro dela). Resta a ponta da anotação deslocada (N8). |
