# V07: auditoria adversarial, rodada 1

Data: 2026-10-07. Objeto: `V07_celula0D/` (LEIAME.md, scripts, `resultados/`). Nada foi rerodado no Firedrake nem no PHREEQC; todas as métricas foram recalculadas a partir das saídas gravadas (`resultados/series/*.csv.gz` e `*.json`, `resultados/saida_phreeqc/*.sel` e `.xls`, `V01_ancoras/resultados/ancoras.json`) com scripts próprios, sem importar `compara.py` nem `metricas.py`. Scripts e saídas da auditoria: `resultados/auditoria_r1_scripts/` (`aud_v07.py`, `aud2.py`, `aud3.py`, `aud4.py` e os respectivos `.out`/`.json`).

**Veredito: issues.** Todos os números-chave reportados foram reproduzidos (tabela da seção 1). Os problemas estão na classificação e na interpretação de dois pontos (seção 2), não nos valores.

## 1. Métricas recalculadas

Flash, inventários e balanços refeitos em numpy a partir de C, Y, A e Sa de cada passo (`aud_v07.py`). A reconstrução de S_l coincide com a coluna gravada a 0 e o passo efetivo `dt` com diff(t) a 3,5·10⁻¹⁵.

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| razão do início d/(\|df_V/dt\|dt), máx. (cota de 1 passo; o autor usa a média de 5 passos) | 1,4133 | 1,41328 (S0_cgS_omr_cwef_tau0.003_d0) | sim |
| idem, rodadas com dt/τ ≤ 0,1 (42 rodadas) | 1,0197; mín. 0,11 | 1,01969; mín. 0,1074 | sim |
| excesso da razão nas combinações com refino (dt0, dt0/2, dt0/4) | 6,7e-2; 3,7e-2; 2,0e-2 | 6,74e-2; 3,73e-2; 1,97e-2 | sim |
| teto \|Sa_fim/(φ0 s_wr ω_r) − 1\| máx. | 4,334e-10 | 4,334e-10 | sim |
| teto a 5τ | 5,7e-3 | 5,687e-3 | sim |
| salt_err global máx. / célula máx. | 4,042e-10 / 4,34e-10 | 4,042e-10 / 4,336e-10 | sim |
| β mín. e máx. (G_seco quantizado) | 1,762e-4; 0,54611 | 1,762e-4; 0,54611 | sim |
| inclinação log-log de β(τ), combinações com refino, cruzamento interpolado em z = 1 − c_w, dt0/4 | 0,99818; 0,99872 | 0,99818; 0,99872 | sim |
| idem nas 9 combinações | 0,985 a 0,999 | 0,9846 a 0,9988 | sim |
| G_seco/G_eq − 1 em τ = 0,003, máx. | 2,8107e-3 | 2,8107e-3 | sim |
| inclinação do ramo/c_s − 1 em τ = 0,003, máx. | 2,074e-7 | 2,074e-7 | sim |
| ordem em dt de X(t*), domínio dt0/τ ≤ 1 | [0,884; 1,126] | [0,8844; 1,1259] | sim |
| ordem fora do domínio (S1 c_w,ef, τ = 0,05; 0,0125; 0,003) | 0,97; 2,35; 3,03 | 0,967; 2,348; 3,034 | sim |
| water_err final em τ = 0,003, máx. | 8,598e-12 | 8,598e-12 | sim |
| water_err final, τ ≤ 0,05, máx. | 1,3e-10 | 1,255e-10 | sim |
| water_err final − φ_fim(C_fim − 1)/w0, máx. | 3,051e-10 | 3,051e-10 | sim |
| critério de água como escrito, desvio relativo (τ > 0,01) | 74 % a 100 % | 74,2 % a 100 % | sim |
| excesso de gás vs (1 − c_w)(φ/φ0)Y/(c_w S_l0), τ > 0,01, dt/τ ≤ 0,1 (40 rodadas) | 0,44 % | 0,4439 % | sim |
| idem, todas as rodadas τ > 0,01 | 158 % | 157,9 % | sim |
| balanço de CO2 da célula, máx. | 2,118e-11 | 2,118e-11 | sim |
| rodadas com corte / cortes / passos cortados | 67 / 294 / 158 (85 ramo, 73 cauda) | 67 / 294 / 158 (85 após o início, 0 antes, 73 na cauda) | sim |
| rodadas sem corte: razão do início máx. | 1,067 | 1,0672 | sim |
| identidade 2 × 20 células | 3,3e-16 em 1180 de 1190 passos | 3,33e-16 nos passos 0 a 1179 (corte da rodada de 20 células no passo 1180) | sim |
| f*_V PHREEQC com CO2 (cruzamento SI = 0, bloco d) | 0,559857 | 0,5598568 | sim |
| d_fstar_PQ S1co2 | 3,585e-5 | 3,585e-5 | sim |
| d_fstar_PQ sem CO2 | 8,469e-5 | 8,19e-5 com ω0 de `ancoras.json`; 8,47e-5 com ω0 de `conjuntos.json` | sim |
| d_fstar_PQ S1 com ω_r = ω0(1 − c_g) | 0,01353 | 0,013530 | sim |
| inclinação do ramo PHREEQC/c_s(CO2) − 1 | −1,785e-8 | −1,785e-8 | sim |
| B3: n_on, n_99 (mol) | 6129,84; 10897,2 | 6129,84; 10897,16 | sim |
| B3: G_99 | 665,44 | 665,441 | sim |
| refino dn/2: n_99, n_on | 8,714e-4; 1,55e-3 | 8,714e-4; 1,550e-3 | sim |
| fator_aw | 1,1276 | 1,12757 | sim |
| c_w,ef | 1,37466e-3 | 1,374660e-3 | sim |
| r_ef (S1 e S1co2) e previsto | 0,98376; 0,98515 | 0,983760; 0,985154 (desvio −0,141 %) | sim |
| r_aq e previsto r_ef/fator_aw | 0,86739; 0,87246 | 0,867389; 0,872462 (desvio −0,581 %) | sim |
| r_decl, 1/r_decl | 0,015535; 64,4 | 0,0155348; 64,37 (−20,8 % de 1/51) | sim |
| ponte B3 BASE 60 °C | 6,768e-5 | kg_99 390,692 (6,77e-5); kg_on 255,846 (5,8e-5) | sim |
| D1: erro da halita | 1,69e-11 mol | 1,688e-11 mol | sim |
| G_PQ com y constante; G_eq(S2) | 590,2; 583,03 | 590,155; 583,026 | sim |
| figuras | 200 dpi, fundo branco | 200 dpi, pixel (255,255,255), rótulos em inglês | sim |
| .pqi | ASCII | nenhum byte > 0x7F em `pqi/*.pqi` | sim |

## 2. Problemas materiais

### 2.1 Critério de água: classe E sem base e critério substituto tautológico

- A dedução do autor está correta e eu a refiz: com o flash de `harness_saltfines.derive`/`state.py`, enquanto z ≤ 1, inv_w = φ(S_g w_g + S_l(1 − χ) − Y) = φ(1 − A − C − Y) = φ0 − [φ(Y + A) + Sa] − φC. Com os balanços de sal e de CO2, d(inv_w)/dt = −(u/dx) w_g, logo water_err ≡ 0. Quando C > q (recorte z = min(C/q, 1)), o defeito é φ(C − q), que no fim vale φ_fim(C_fim − 1). A previsão da matriz (water_err = φY(S_l = 0)/w0) é, portanto, errada para a célula 0D, e corrigi-la é legítimo (desvio 2 do LEIAME).
- O problema é a classe. Pela seção 2.6 da matriz, E exige "um efeito que o PHREEQC tem e o saltfines não". O defeito φ_fim(C_fim − 1)/w0 não envolve o PHREEQC: é o CO2 do próprio saltfines que fica com C > 1 (volume de CO2 maior que o poro: C_fim até 1,0080 em S0, `saltfines_metricas.csv`, coluna `C_fim`), por causa do recorte de z no flash. Isso é comportamento do modelo (o mesmo mecanismo H3 já apontado na seção 3, item 3 da matriz), não um efeito estrutural do PHREEQC. A linha do veredito "water_err ... (critério como escrito)" com classe E não está justificada: o correto é registrar a previsão da matriz como erro de especificação (critério inaplicável na 0D) e registrar o defeito medido, 1,1–1,7 % (S0) e 0,16–0,19 % (S1) em τ = 0,2 com c_w = 0,08, como achado de modelo (M, não reprovação da previsão errada da matriz).
- O "critério substituto" (G_seco − G_eq contra (1 − c_w)(φ/φ0)Y/(c_w S_l0)) é uma identidade algébrica do esquema no cruzamento z = 1 − c_w, consequência direta dos balanços de CO2 e de sal, que já são verificados (2·10⁻¹¹ e 4·10⁻¹⁰). Refiz a dedução: c_w G φ0 S_l0 = φC − φ0C0, com C = (1 − c_w)(1 − A) e φ(Y + A) + Sa = φ0 Y0, dá exatamente G = G_eq + (1 − c_w)(φ/φ0)Y/(c_w S_l0). O 0,44 % é só o erro da interpolação linear do cruzamento (com o G quantizado e o estado do primeiro passo seco, sem interpolar, o mesmo desvio vai a 51 % nas mesmas 40 rodadas, `aud4.out`, última linha). Esse teste não pode falhar a não ser pelo estimador; não verifica nenhuma previsão independente sobre o volume fantasma. Não deve aparecer como critério que "passa" no lugar do critério de água, nem como "volume fantasma verificado a 0,44 %" (resumo do veredito e LEIAME 6.4); é uma checagem de consistência.

Correção pedida: reclassificar a linha "critério como escrito" (erro de especificação; achado de modelo M para o defeito φ(C − 1)/w0 com C > 1), rebaixar o critério substituto a identidade de consistência no veredito e no texto, e dizer explicitamente que a pergunta H3 da matriz (defeito de água = volume fantasma) foi respondida negativamente para a 0D.

### 2.2 Terceiro efeito da pergunta (fração fantasma cinética) não respondido

A matriz pergunta se a diferença para o B3 é a soma de três efeitos: base de volume da água, a_w e fração fantasma cinética. O LEIAME repete a pergunta (seção 1, item 3) mas só fecha os dois primeiros. Os dados respondem o terceiro e o LEIAME não diz: G_99 (f_W = 0,99 da água líquida) não depende de τ nem de dt. Variação máxima de G_99 entre τ = 0,2 e 0,003 e entre dt0 e dt0/4: ≤ 4·10⁻⁸ (relativa) em todas as combinações com c_w físico, ≤ 5·10⁻¹⁴ com c_g = 0, e ≤ 0,19 % só com c_w = 0,08 e c_g > 0 (`aud4.out`, linhas "G99 x tau/dt"). Isso decorre da mesma identidade da 2.1: enquanto z < 1, a água líquida é fixada pelo balanço de CO2, e o sal ainda dissolvido não altera f_W. A contribuição do volume fantasma ao G_99 é então nula por construção. Ele só aparece em G_seco (S_l = 0). Também por isso a condição "no limite de τ pequeno" do critério de r_ef não tem efeito: r_ef é o mesmo em qualquer τ.

Correção pedida: declarar no LEIAME (6.5 e veredito) que a terceira parcela é zero no G_99 da 0D, com a justificativa e os números acima, e que a decomposição se reduz a base de volume (r_ef) × a_w (fator_aw).

## 3. Problemas menores

1. **Origem do salt_err (atol × rtol).** O LEIAME atribui o salt_err ao `snes_atol = 1e-11`. Os números não fecham com atol: o resíduo de cada equação é Δ(aX)·|K|/(dt·escala) (`saltfines/equations.py:195-208`, escala ω0 para Y e A, φω0 para Sa), então ‖F‖ ≤ 1e-11 limita a deriva de sal por passo a cerca de (dt/dx)·0,2·1e-11 ≈ 4·10⁻¹⁴ com dt = 0,01. A deriva medida chega a 2,4·10⁻¹² num passo (S0_cgS_omr_cwdecl_tau0.2_d0, `aud4.out`), o que exige ‖F‖ ≈ 6·10⁻¹⁰: é o `snes_rtol = 1e-9` relativo ao resíduo inicial (`saltfines/model.py:31`) que governa. A deriva também tem um sinal só (nenhum passo negativo nas três rodadas examinadas) e se concentra quase toda depois da secagem, nos passos de encalhe A → Sa com dt_pos = 0,01 (passo escolhido pelo autor; 7,5·10⁻¹² depois contra 1,5·10⁻¹³ antes da secagem). A conservação estrutural está confirmada (fontes de Y, A e Sa somam zero, `equations.py:24`, 94-118), então "tolerância do Newton" continua plausível, mas o texto deve citar rtol, e a afirmação "não a formulação" não foi demonstrada por uma rodada com tolerância mais apertada (que exigiria alterar o solver fora de P1/P2). O LEIAME também diz 8·10⁻¹¹ (6.1) e 10⁻¹¹ (9, item 4) para o mesmo salt_err com τ ≤ 0,05; o valor recalculado é 8,1·10⁻¹¹.
2. **Escada.** Pela regra 2.7 da matriz, com uma reprovação de classe M (salt_err), V07 está reprovado e as conclusões de sal de V09/V10/V12 ficam suspensas até decisão do autor. O LEIAME (7, "Escada") registra a decisão como do autor, mas o resumo do veredito diz que as conclusões "não parecem suspensas". Deve ficar claro que é uma proposta e que, pela regra escrita, a suspensão vale até a matriz ser revista.
3. **Limiares fixados pelo executor.** As faixas [0,85; 1,15] (β em τ), [0,8; 1,3] (ordem em dt) e 20 % (r_decl contra 1/51) não estão na matriz. O LEIAME declara o de 20 % como fixado antes de rodar, mas não diz quando os outros dois foram fixados. Com o G_seco quantizado (sem interpolação), as inclinações de β nas combinações com refino seriam 0,953 e 0,895 (passam); nas nove combinações em dt0, de 0,66 a 1,00 (várias falhariam). A escolha do cruzamento interpolado se justifica (viés de um passo, Δβ ≈ 2·10⁻³ contra β ≈ 8·10⁻³ em τ = 0,003), mas deveria estar escrita junto do critério.
4. **r_decl.** A falha a 20,8 % é de um limiar próprio. A decomposição 51,3 × 1,088 × 1,153 = 64,37 reproduz o valor e mostra que a distância de 1/51 é prevista (o fator 1,153 é o efeito de a_w, classe E). "Registrado, classe C, desvio previsto pela decomposição" descreve melhor o resultado do que "não passou".
5. **Detecção do início.** Os 12 casos em que cry > 0 e cry > 10⁻¹² dão passos diferentes incluem `S0_cgS_omr_cwaq_*` (f\* = 0,58 também cai numa fronteira da grade), não só S0 com c_g = 0 como diz o desvio 4. Não altera o máximo.
6. **Cortes de passo.** 67 de 108 rodadas com n_cuts > 0 (todas as de τ = 0,003). A convenção 2.3 permite declarar; verifiquei que nenhum corte ocorre antes do início da cristalização nem antes de t\* nas rodadas do estudo de ordem (`aud2.out`), de modo que a ordem em dt de X(t\*) não é contaminada. Os critérios de τ = 0,003 (G_seco a 0,5 %, ramo a 1 %) dependem de rodadas com cortes (85 passos cortados no ramo); o efeito sobre G_seco é de meio passo, menor que a folga (0,28 % contra 0,5 %).
7. **Avisos do PHREEQC não citados.** `v07_B3_pacotes_50C_dnmeio.pqo` e `v07_ponte_B3_BASE_60C.pqo` têm "Maximum iterations exceeded, 800" e "Numerical method failed ... Trying smaller step size" (recuperados; nenhuma linha começa com ERROR). Os demais avisos são só "Database file from DATABASE keyword is used". O LEIAME deveria registrar isso.
8. **Fator previsto de r_ef.** A forma (1 − ω_r − c_g)/(N_w0 V_w/V0) desconsidera os termos (1 − c_w) e a variação de φ no encalhe; o desvio de 0,14 % contra o medido está dentro de 1 %, mas a fórmula é aproximada e o texto a apresenta como "previsto".

## 4. Pontos verificados sem ressalva

- **Especificação.** Reator da célula 0 com `mesh_cells = 2`, `domain_length = 1`, P2 com `residual_brine_state(p, omega=ω_r)` (S_l = s_wr), `c_inlet = 1`, `sigma_ai = 0`, `alpha_diss = 0`, `c_e = 0`, τ_strand = min(0,05; τ/4), dt0 = φ0 dx s_wr a/(u c_w)/1000 (`casos.py:57-60`, metadados em `series/*.json`). P1 não é usado, então `Model.balance_errors` vale (não há influxo alterado).
- **Desvio 1 (ω_r do S1co2).** Inequívoco: ω0 do S1co2 (0,0634214, `ancoras.json`, `omega0_cr_co2`) já é a base da salmoura com CO2, e ω0(S1)·(1 − c_g) = 0,0634209 coincide com ele. O fator (1 − c_g) aplicado ao S1co2 conta o CO2 duas vezes.
- **Desvio 3 (horizonte).** Com 5τ o desvio do teto é e⁻⁵ em ordem de grandeza (5,7·10⁻³ medido) e o limite de 10⁻⁹ seria inatingível. A troca por máx(30τ, 3) corrige uma inconsistência da matriz e não ajusta um parâmetro do modelo. O valor a 5τ ficou registrado.
- **Formas fechadas.** Refiz G_eq, G_fant, f\*_V, teto e o estado em τ → 0. Na trajetória de τ → 0, S_l = [(1 − Y0)(1 − c_w) − C]/[a − c_s(1 − c_w)] depois do início, e o início em C_on = (1 − c_w) − a·Y0/c_s. Tudo confere com `metricas.py`.
- **Unidades.** G = u t/(φ0 dx S_l0) (gás seco por volume inicial de salmoura) ↔ n_CO2·V_m,seco/V_soln0 com V_m = 66,455 cm³/mol (ρ = 0,6622 g/cm³) e V0 = 1088,264 cm³/kgw (salmoura com CO2). c_w,ef = 0,99 N_w0 V_w/(n_99 V_m,seco) usa o mesmo V_m de G_PQ, então a EOS se cancela em r_ef. Em r_aq ela não se cancela (V_m úmido de c_w,aq, 66,082): 0,565 %, que explica o desvio de 0,58 %. Pressão de 150 atm em todos os .pqi do cenário; 148,04 atm só na ponte.
- **PHREEQC.** pitzer.dat do CLI 3.8.6; B1 com `REACTION H2O -1` de 0 a 54,953 mol (99 %) em 101 pontos e `Halite 0 0`, com e sem `CO2(g) 2.176091 50`. D1 com `TRANSPORT -cells 2 -shifts 40 -flow_direction diffusion_only -diffusion_coefficient 1e-15`, só a célula 1 na saída (células idênticas, D irrelevante). B3 com salmoura pré-saturada em CO2, GAS_PHASE nova a cada pacote, `-fixed_pressure 150`, SAVE/USE e dn ≤ 200 mol e ≤ 8 % da água (98 pacotes, f_W final 0,99526). W0 = 0,99996 kgw (o CO2 dissolvido consome água), tratado de forma consistente.

## 5. Resumo

Os valores do V07 se sustentam: recalculei de forma independente todas as métricas do veredito e elas concordam com o reportado até a precisão gravada. Ficam para correção:

- a classificação E do critério de água como escrito;
- a apresentação de uma identidade algébrica como critério substituto aprovado (2.1);
- a falta de resposta explícita à terceira parcela da pergunta da matriz, que é nula no G_99 (2.2);
- a atribuição do salt_err a atol, quando é rtol, e a leitura da escada, que deve ficar como proposta (3.1 e 3.2).

Nenhuma dessas correções exige rerodar o Firedrake ou o PHREEQC.
