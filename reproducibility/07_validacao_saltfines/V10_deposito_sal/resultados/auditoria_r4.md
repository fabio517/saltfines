# V10: auditoria adversarial, rodada 4

Data: 2026-10-09. Objeto: `V10_deposito_sal/` na revisão r3 (LEIAME.md, compara.py, resultados/veredito.json, veredito.md, metricas.json, tabela_rh_historia.csv, rh_historia_amostras.csv, figuras 11 e 12). Foco: a resolução do item material da auditoria r3 (teste da RH do sal no instante de passagem, com v_dry local, fração recuperada, deriva de T_a, conclusões reescritas) e a situação dos itens materiais das rodadas r1 e r2.

Script e saídas desta auditoria em `resultados/auditoria_r4/`:

- `recalc_r4.py` → `recalc_r4.txt`, `recalc_r4.json`. Lê só `resultados/saltfines/*.npz|json` e não importa `compara.py`. Recalcula x_dry(t) do perfil de S_l (cruzamento ascendente de 0,30 por interpolação linear) e o compara com o x_dry gravado. Calcula, por rodada (a, f × S0, S1, S1g × 500 a 4000 células; g1, g2 × S0, S1 × 500 e 1000), em dk = 2, 4 e 8: law_ratio(t), fração recuperada, F_a/(v T_a), depósito/T_a, law_ratio do estado final, excesso, deriva de Sa_prev, deriva de T_a sozinha, T_a final/primeira amostra e a decomposição da deriva em φ_a, S_l,a, ω_a e ψ_l,a. Faz também sensibilidades em 4000 células (x_dry próprio, v local recuada, v global ajustada, meia-janela do depósito de 0,1 e 0,5), a ordem observada e os limites de Richardson.
- A variante pontual em x e a comparação veredito.json × veredito.md × tabela do LEIAME foram feitas com trechos curtos na sessão. Os resultados estão nas seções 3 e 5.

Não rodei Firedrake nem o `compara.py`, que regravaria `resultados/`. Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. Os `npz`/`json` de `resultados/saltfines/` têm data de 2026-10-07 (nada foi regravado depois da r3), e nenhum arquivo de `co2-injection/` é mais novo que `auditoria_r3.md`.

**Veredito: issues.** Todas as métricas novas ou alteradas da r3 foram recalculadas de forma independente e coincidem com o relatado. Isso vale também para veredito.json, a tabela do LEIAME (idêntica a veredito.md, 232 linhas) e as métricas devolvidas no relatório. O item material da r3 está resolvido: a RH com o termo de fluxo vale no instante de passagem, na rodada completa e no controle f, e o resultado é robusto às escolhas de implementação que testei. Os itens materiais de r1 e r2 continuam resolvidos ou foram substituídos com evidência. Resta um problema material novo, de interpretação: a atribuição da deriva de T_a a mecanismos. As frases "a queda de T_a vem sobretudo de S_l,a, que muda quando φ muda" e "a deriva é dominada pela dissolução mineral, com contribuição menor dos finos" vão além dos dados e, em parte, os contrariam (seção 4). O problema não afeta nenhuma aprovação ou reprovação, nem a conclusão central sobre a RH.

## 1. Itens materiais das auditorias anteriores

| Auditoria | Item | Situação na r3 | Evidência conferida |
|---|---|---|---|
| r1 5.1 | Referência de diluição 1 − c_g errada | Resolvido (r1) | Forma fechada (1 − c_w − c_g)/(1 − c_w) rededuzida na r3 da auditoria; controle f a 2·10⁻⁵; linhas `erro_diluicao_controle_f_*` passam |
| r1 5.2 | Excesso de law_ratio atribuído a φ_a | Substituído | r2 deu o diagnóstico (camada da frente + O(dx) no controle f). r3 identificou a parte da rodada completa como deriva temporal (abaixo) |
| r1 5.3 | Sinal do limite de Richardson | Resolvido (r1) | Conferido na auditoria r3 (0,0122882; 0,0120051) |
| r2 5.1 | O critério não testa o termo de fluxo | Resolvido | Declarado em 6.1, 8 e 11. O termo é testado pelo teste do instante de passagem, que o enxerga: depósito/T_a = 0,978/0,972/0,973 em 4000 células |
| r2 5.2 | Origem do excesso | Resolvido (na forma da r3) | Excesso do estado final = deriva de Sa_prev; LR(t) → 1 (seção 3) |
| r3 5 | Conclusão "RH completa só com φ constante" refutada | **Resolvido** | `rh_historia` implementado e recalculado aqui (seção 3). As frases da seção 5.3 da r3 foram retiradas de 6.1, 8, 10 e 11 e do relatório. A nota de retirada está no histórico r2. Os grupos das linhas r2 mudaram para "estado final (deriva)" |

Itens menores da r3:

1. Nota de `erro_diluicao_fisico_N*`: corrigida. Cada conjunto cita o próprio valor (S0 −0,1476; S1g −0,0266) e, à parte, o de S1 (−0,0023).
2. Critério de `salt_err_max_L100`: o texto não cita mais g ("séries a, b, d, f ... exclui ... g1, g2"). O valor continua 1,22·10⁻¹².
3. Achado 4: harmonizado com a seção 6.4 (4 a 7 %).
4. Resíduo H3 acima de 0,005: declarado em 6.2, em 8 e na nota do json, com a leitura M alternativa.
5. A nota do json traz "CLASSE none [H3] (... leia as duas)".
6. 500 células com o primário em dk = 0 (0,24 %): acrescentado em 6.1.

Os seis itens estão resolvidos.

## 2. Referências analíticas rededuzidas

- **RH do sal, local no tempo.** ∂t[φ(Y + A) + Sa] + ∂x[u(ψ_l Y + ψ_salt A)] = 0. Atrás da frente o fluxo é nulo e, à frente, A = 0 (conferido: A_a = 0 e Sa_a = 0 em todas as amostras da janela, `recalc_r4.txt`). Daí T_b = T_a(t) − F_a(t)/v(t) no instante em que o choque passa por x. A definição de `rh_historia` (depósito final em x_dry(t_n) ± 0,25 contra T_a(t_n) − F_a(t_n)/v_n) é a forma correta do teste.
- **Excesso do estado final.** Com LR_fim = patamar/Sa_prev,fim e LR(t) = média(d_n/Sa_prev,n), vale a identidade LR_fim/LR(t) = [patamar/média(d_n/Sa_prev,n)]/Sa_prev,fim. Se o depósito é uniforme (d_n = patamar), ela se reduz a média harmônica(Sa_prev,n)/Sa_prev,fim, isto é, à deriva de Sa_prev (seção 5, item 1).
- **Decomposição.** Com Sa_a = A_a = 0, T_a = φ_a S_l,a ω_a, de modo que d ln T_a = d ln φ_a + d ln S_l,a + d ln ω_a. Em S0 com 4000 células: +1,12 − 2,99 − 0,87 ≈ −2,77 %, que confere.

## 3. Recálculo independente

O x_dry recalculado do perfil coincide com o gravado no json em todas as rodadas (diferença máxima 0). A janela tem 7 amostras (t = 3,0 a 6,6), com estas exceções: `f_S1_N4000` 6, g1_S0 8, g2_S1 6.

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| LR(t) dk = 4, S0, 500/1000/2000/4000 | 1,0123/1,0048/1,0023/1,0011 | 1,01233/1,00481/1,00226/1,00107 | sim |
| LR(t) dk = 4, S1 | 1,0132/1,0053/1,0021/1,0012 | 1,01325/1,00534/1,00212/1,00116 | sim |
| LR(t) dk = 4, S1g | 1,0126/1,0051/1,0023/1,0011 | 1,01255/1,00509/1,00225/1,00113 | sim |
| LR(t) controle f, 4000 | 1,0015/1,0016/1,0016 | 1,00151/1,00159/1,00164 | sim |
| Ordem observada (1000–2000–4000) | 1,09; 1,74; 1,34 | 1,09; 1,74; 1,34 | sim |
| Limite de Richardson | 1,0000; 1,0008; 1,0004 | 1,00002; 1,00075; 1,00041 | sim |
| Variante pontual em x, 4000 | 1,0012; 1,0013; 1,0012 | 1,00116; 1,00126; 1,00124 | sim |
| Fração recuperada dk = 4, S0 (500 a 4000) | 0,74/0,85/0,91/0,95 | 0,736/0,846/0,909/0,950 | sim |
| idem S1 | 0,77/0,87/0,93/0,96 | 0,765/0,870/0,935/0,961 | sim (0,9347 arredonda para 0,93, como o LEIAME declara) |
| idem S1g | 0,77/0,87/0,93/0,96 | 0,771/0,870/0,929/0,960 | sim |
| Fração recuperada dk = 8, 4000 | 0,92/0,96/0,95 | 0,922/0,957/0,954 | sim |
| Controle f, 4000, dk = 4 / dk = 8 | 0,96/0,96/0,96 e 0,98/0,98/0,97 | 0,960/0,957/0,956 e 0,977/0,975/0,974 | sim |
| F_a/(v T_a) passagem → final, dk = 4, 4000 | 2,3→1,3; 2,9→2,1; 2,8→2,0 % | 2,27→1,32; 2,90→2,09; 2,81→1,99 % | sim |
| depósito/T_a na passagem, 4000 | 0,978/0,972/0,973 | 0,9783/0,9722/0,9730 | sim |
| Deriva de T_a (final/t = 3 − 1), 4000 | −2,77/−1,68/−1,81 % | −2,77/−1,68/−1,81 % | sim |
| idem, S0 de 500 a 4000 | −3,7/−3,1/−2,9/−2,8 % | −3,67/−3,06/−2,89/−2,77 % | sim |
| idem, controle f, S0 de 500 a 4000; 4000 S1/S1g | −1,8/−0,9/−0,7/−0,3 %; −0,21/−0,22 % | −1,83/−0,90/−0,71/−0,33 %; −0,21/−0,22 % | sim |
| Decomposição S0 4000 (S_l, φ, ω, Y, ψ_l) | −3,0; +1,1; −0,9; −3,8; −53 % | −2,99; +1,12; −0,87; −3,83; −53,1 % | sim |
| Deriva de T_a, g1 / g2, 1000 (S0; S1) | −0,7 a −0,8 / −2,0 a −2,1 % | −0,80; −0,68 / −2,09; −2,04 % | sim |
| Excesso do estado final, 4000 | +1,26/+0,48/+0,59 % | +1,264/+0,477/+0,588 % | sim |
| Deriva de Sa_prev, 4000 | +1,27/+0,46/+0,57 % | +1,274/+0,457/+0,572 % | sim |
| Deriva de T_a sozinha (média/final − 1), 4000 | 2,26/1,29/1,42 % | 2,263/1,293/1,417 % | sim |
| Excesso, controle f, 4000 | +0,03/+0,00/+0,01 % | +0,035/+0,005/+0,013 % | sim |
| Excesso e deriva, 2000 | 1,18/1,16; 0,44/0,43; 0,53/0,52 % | 1,176/1,165; 0,439/0,430; 0,527/0,522 % | sim |
| LR do estado final, g1 / g2, 1000 (S0; S1) | 0,9970; 0,9938 / 1,0124; 1,0099 | 0,99705; 0,99382 / 1,01235; 1,00988 | sim |
| LR(t), g1 e g2, 1000 | 0,9996 a 1,0075 | 0,99961; 1,00038; 1,00747; **1,00758** | sim (o máximo arredonda para 1,0076, item menor 4) |
| Contagem do veredito | 232: 41/18/173 | 232: 41 True, 18 False, 173 None; 40 linhas rh_hist_*, todas registradas | sim |
| Tabela LEIAME 8 × veredito.md | diff vazio | diff vazio (232 linhas); veredito.md × json: métrica, "Passou" e classe [grupo] coincidem nas 232 linhas | sim |

**Robustez do teste do instante de passagem** (dk = 4, 4000 células; `recalc_r4.txt`):

| Variação | LR(t) |
|---|---|
| x_dry próprio | igual |
| v local recuada | ±5·10⁻⁵ |
| v global ajustada | ±4·10⁻⁵ |
| meia-janela de 0,1 ou 0,5 | ±2·10⁻⁴ |

A fração recuperada fica entre 0,948 e 0,967 nessas variações. A dispersão do depósito entre as amostras é de 0,03 a 0,15 % (CV). O resultado não depende das escolhas de implementação. O termo de fluxo na passagem (1,7 a 3,4 % de T_a por amostra na rodada completa de 4000 células) é 15 a 30 vezes o desvio residual de LR(t) (0,11 %). O teste discrimina a RH completa de "depósito = T_a" com folga.

Nada foi ajustado para passar. As 40 linhas novas são só registradas, nenhuma tolerância foi criada (desvio 21) e nenhuma aprovação ou reprovação mudou. A figura 12 tem fundo branco, rótulos em inglês e valores iguais aos da tabela de 6.1.

## 4. Problema material: a atribuição da deriva de T_a a mecanismos vai além dos dados

O LEIAME afirma:

- §6.1, "A deriva do estado à frente": "A queda de T_a vem, portanto, sobretudo de S_l,a [...], que muda quando φ muda; φ_a sozinho sobe", e depois "domina a dissolução mineral, com contribuição menor dos finos";
- §10, achado 1: "sobretudo pela queda de S_l,a na frente [...]; a deriva é dominada pela dissolução mineral (g2)";
- §12 r3, "Achado novo": "a deriva do estado à frente medida aqui, dominada pela dissolução mineral, é a dos parâmetros declarados (c_e = 0,015 e fator de desagregação 1/γ)";
- relatório, achado ao autor 4 e item em aberto 3.

Decomposição recalculada (dk = 4, primeira amostra da janela até o final; `recalc_r4.txt`):

| Rodada | N | T_a | φ_a | S_l,a | ω_a |
|---|---:|---:|---:|---:|---:|
| completa S0 | 1000 | −3,06 % | +1,99 % | −2,55 % | −2,46 % |
| completa S0 | 4000 | −2,77 % | +1,12 % | −2,99 % | −0,87 % |
| controle f S0 | 1000 | −0,90 % | 0 | −0,90 % | 0 |
| g1 S0 (só finos) | 1000 | −0,80 % | −3,96 % | −4,86 % | +8,56 % |
| g2 S0 (só dissolução) | 1000 | −2,09 % | +1,59 % | −1,06 % | −2,59 % |
| completa S1 | 1000 | −2,35 % | +1,51 % | −2,27 % | −1,56 % |
| g1 S1 | 1000 | −0,68 % | −4,27 % | −3,46 % | +7,47 % |
| g2 S1 | 1000 | −2,04 % | +1,56 % | −1,41 % | −2,17 % |

Os dados mostram quatro coisas:

1. **Em g2 a deriva de T_a passa por ω_a, e não por S_l,a.** Em S0 com 1000 células, S_l,a cai 1,06 %, quase o mesmo que no controle f (0,90 %), e ω_a cai 2,59 %. O único controle em que S_l,a cai muito é g1, que tem só finos (−4,9 % e −3,5 %), e ali a queda é compensada por ω_a +8,6 % e +7,5 %. As frases "sobretudo de S_l,a" e "dominada pela dissolução" não descrevem, portanto, o mesmo mecanismo. A queda persistente de S_l,a da rodada completa, de −2,5 a −3,0 % e estável de 500 a 4000 células, não é reproduzida por g2. A frase "S_l,a muda quando φ muda" não tem evidência: em g2 φ_a sobe 1,6 % e S_l,a se comporta como em f.
2. **A composição da deriva muda com a malha.** Na rodada completa de S0, a parte em ω_a cai de −3,1 % (500 células) para −0,9 % (4000), e a parte em S_l,a fica em −2,5 a −3,0 %. Os controles g1 e g2 só existem em 500 e 1000 células, onde ω_a ainda responde por cerca de metade da deriva. A atribuição "dominada pela dissolução" vale para o inventário total em 1000 células e não pode ser transferida para a decomposição de 4000 células citada na mesma frase.
3. **Os efeitos não são aditivos.** Em S0 com 1000 células, descontada a deriva do controle f (−0,90 %), g1 acrescenta +0,10 ponto, g2 −1,19 e a rodada completa −2,16. A interação é de cerca de −1,07 ponto, metade da parte ligada a φ, e não "contribuição menor dos finos". Em S1 a interação é de −0,53 ponto, contra −1,14 de g2.
4. Daí decorre que a ligação feita no achado novo da r3 e no desvio 23 está sem base suficiente. Ela liga a deriva à "dissolução mineral" e, por ela, aos parâmetros c_e e 1/γ da decisão do autor. Isso pode levar o autor a procurar a causa na hipótese de desagregação quando, em 4000 células, a deriva está sobretudo em S_l,a, cujo mecanismo não foi isolado.

**Correção exigida.** Reescrever esses trechos (§6.1, §10 achado 1, §12 r3 "Achado novo", desvio 23, nota de `rh_hist_deriva_Ta_dk4_*` se for o caso, e o achado 4 e o item em aberto 3 do relatório). A nova redação deve dizer o seguinte:

- Em 4000 células a queda de T_a está sobretudo em S_l,a, que não varia com o refino. O mecanismo dessa queda não foi isolado.
- Nos controles de 1000 células, a deriva total de T_a é maior com só dissolução (−2,0 a −2,1 %) que com só finos (−0,7 a −0,8 %, como o controle f). Mas em g2 ela passa por ω_a, e não por S_l,a.
- Os efeitos não são aditivos, com interação de cerca de metade em S0.
- A composição da deriva em 1000 células difere da de 4000.
- Retirar "que muda quando φ muda". Escrever "dominada pela dissolução" só para o inventário total em 1000 células.

Nenhum número, aprovação ou reprovação muda. Se o autor quiser a atribuição em 4000 células, ela pede g1 e g2 nessa malha, o que é uma rodada nova e fica a critério dele.

## 5. Problemas menores

1. **A coincidência "a 0,02 ponto percentual" entre o excesso e a deriva de Sa_prev é quase uma identidade (seção 2).** A média harmônica dos Sa_prev de passagem sobre o final coincide com a deriva de Sa_prev a 0,001 ponto em todas as rodadas (`harm` em `recalc_r4.txt`). A diferença restante mede só a não uniformidade do depósito (CV de 0,03 a 0,15 %), e não uma confirmação física independente. A evidência substantiva é LR(t) ≈ 1,001. A "emenda" à formulação da r3 (Sa_prev, e não T_a sozinha) está correta, mas decorre da definição. Sugiro escrever "a decomposição fecha" em vez de "verifica" ou "coincide", em 6.1 e no histórico r3.
2. §10, achado 1: "Sa_prev = T_a − F_a/v_dry cai +1,27; +0,46; +0,57 %" tem sinal e verbo trocados. Escrever "os Sa_prev dos instantes de deposição superam o final em +1,27; +0,46; +0,57 %".
3. §6.1, primeiro item da "Leitura": "Nenhum critério de aprovação foi criado para este teste (a matriz não define tolerância; desvio 17)". O desvio correspondente é o 21 (o 17 trata das linhas r2).
4. §6.1, "Origem do excesso...": "no instante de passagem os dois ficam em 0,9996 a 1,0075". O máximo é 1,00758 (g2_S1_N1000), logo 1,0076.
5. "O termo de fluxo vale 2,3 a 3,6 % de T_a nos instantes de passagem" junta a rodada completa (médias de 2,3 a 2,9 %) e o controle f (3,6 %). Por amostra, a rodada completa de 4000 células vai de 1,7 a 3,4 %. Convém separar.
6. Em S0, dk = 8, a fração recuperada da rodada completa (0,92) fica abaixo da do controle (0,98) e cresce mais devagar (0,78/0,86/0,92 de 1000 a 4000). O LEIAME menciona isso ("um pouco menor"), e o item em aberto 2 cobre o caso. Não muda a conclusão.

## 6. Pontos confirmados

- Teste do instante de passagem implementado conforme pedido, com dk = 2, 4, 8, v local por diferença central e a janela do patamar. Todas as métricas novas foram recalculadas com código próprio e coincidem (seção 3). O resultado é robusto às escolhas de x_dry, v, meia-janela e dk.
- A conclusão central reescrita segue dos dados. A RH com o termo de fluxo vale na rodada completa e no controle f nos três conjuntos: LR(t) cai à 1.ª ordem para 1,001 e a fração recuperada vai a 0,95–0,96 em 4000 células. O excesso do estado final é a deriva temporal do estado à frente. A leitura da r2 foi retirada em todo o texto e no relatório.
- veredito.json, veredito.md e a tabela do LEIAME coincidem linha a linha (232; 41/18/173). As métricas do relatório coincidem com o json e com o recálculo. As 40 linhas rh_hist_* são registradas, sem critério novo.
- Itens materiais de r1, r2 e r3 e os menores da r3 resolvidos (seção 1). Os dados brutos e o pacote não foram alterados depois da r3. Sem patches P1/P2 e sem rodadas novas na r3.
- A decisão do autor sobre γ_diss foi registrada corretamente como sem efeito nos números de V10 (desvio 23), salvo a ressalva de atribuição da seção 4.
