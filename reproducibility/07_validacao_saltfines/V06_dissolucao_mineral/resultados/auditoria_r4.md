# V06: auditoria adversarial, rodada 4 (adendo W revisado)

Fiz esta auditoria de forma independente. Em `V06_dissolucao_mineral/` só criei este arquivo. Meus scripts e saídas ficam fora do repositório, na pasta `v06r4/` de um diretório temporário não arquivado:

- `aud.py`: lê diretamente os `.sel` brutos de `resultados/saida_phreeqc/` (colunas `v06_W_N*_a0` e `v06_W_N*_form_a0`) e os `sf_{W,G1,W_eps2,W_cabs}_N*_serie.csv`, além de `V01_ancoras/resultados/{ancoras,conjuntos}.json`. Não importa `compara.py`, `compara_W.py` nem `vcomum`. A RH_corr é resolvida por brentq a partir da minha própria dedução das condições de salto.
- `rerun.py`: refaz pelo harness, sem patch e sem gravar em `resultados/`, duas rodadas que a auditoria r3 não tinha refeito: `G1` com N = 200 e `W_cabs` com N = 100. O c_e de `W_cabs` foi recalculado por mim a partir do `.sel` (ΔCa = 0,0395096076964 → c_e = 0,001339065137588742, igual ao gravado no `meta`). Rodaram no máximo 2 processos Firedrake ao mesmo tempo, com `OMP_NUM_THREADS=1`.
- `pq/`: rerodada do PHREEQC sobre as cópias sem alteração de `pqi/v06_W_N100_form_a0.pqi` e `pqi/v06_W_N050_a0.pqi`, em diretório próprio.

**Veredito: `issues`.** Todas as métricas-chave novas ou alteradas conferem com a recomputação independente:

- v_f/v, rel_RH, rel_RH_corr e rel_P;
- o controle G1 e a decomposição do C–φ;
- as colunas com influente de formação;
- `W_cabs`;
- o inventário lido do `.sel`;
- o fator 1/γ;
- a contagem do veredito.

As rerodadas reproduzem os valores gravados até o último dígito:

- G1 com N = 200: v_f/v = 0,3576896694165249 e x_f(3,3) = 3,9440654720448283;
- `W_cabs` com N = 100: v_f/v = 0,38170234579892326;
- os dois `.sel` do PHREEQC são idênticos byte a byte aos gravados.

Nada foi ajustado para passar. Os três pontos materiais da rodada 3 foram resolvidos. Restam dois pontos materiais novos, ambos de rotulagem e de contagem (seção 2). Nenhum muda um número medido, mas os dois contrariam regras fixas do projeto:

- uma linha tautológica conta como aprovação;
- uma reprovação está com classe `none`, quando o próprio LEIAME a atribui a uma hipótese de classe E.

## 1. Pontos das rodadas anteriores

**Rodada 1 (pontos materiais 1 e 2):** resolvidos e confirmados na rodada 2. As 79 linhas antigas continuam com 48 aprovadas, 15 reprovadas e 16 registradas. Só o texto das notas de `rel_P_A_N*` mudou.

**Rodada 2 (pontos menores 1, 2, 3 e 5):** respondidos.

- O LEIAME 7.4 e a seção 8 dizem que a "ordem 2,0" é artefato e dão as ordens contra RH_corr: 1,46 e 1,23. Só a narrativa histórica da Rodada 1, na linha 277, mantém "ordem 2,0", e a entrada da Rodada 2 a declara superada.
- O sinal da coluna foi corrigido no 7.2.
- A troca entre c_e e c_eq foi corrigida no 7.2 e no achado 3 da seção 10.
- A entrada "Rodada 2" existe no Histórico.

O ponto menor 7, janela das rodadas A e DEF, ficou declaradamente sem correção. O efeito é de cerca de 5·10⁻⁶, e a decisão está registrada no Histórico e em `open_issues`. Aceito.

**Rodada 3, ponto material 2.1 (C–φ é consequência de 1/γ): resolvido.**

- O controle G1 (γ = 1, φ_max_ratio = 1,0021, mesmo n = 0,0021 e mesmo c_e) existe nas três malhas, com `patches = []` e n_cuts = 0.
- Recomputei v_f/v(G1) = 0,3577011 / 0,3576934 / 0,3576897 contra RH_corr(G1) = 0,3576902 (C_a/C_b = 0,9988305). Os desvios são +3,0·10⁻⁵, +8,7·10⁻⁶ e −1,6·10⁻⁶.
- A razão W/G1 − 1 dá −1,6872 / −1,6851 / −1,6842 %, contra −1,6845 % no cálculo analítico.
- A expressão "não de γ" foi removida e a atribuição a "poro rígido" foi requalificada (13.4, 13.7 achado 2, notas).

**Rodada 3, ponto material 2.2 (c_e absoluto só vale para o influente sem Ca): resolvido.**

- As colunas `form_a0` são geradas por script (`influente_formacao`). O diff contra `a0` mostra só a troca `USE solution 100` → `USE solution 102`, o comentário e o nome do `.sel`.
- O md5 dos `.pqi` confere com o `meta` dos JSON.
- Os resultados recomputados são:
  - ΔCa = 0,0343801;
  - v_f/v PHREEQC = 0,356137 / 0,356146 / 0,356494;
  - rel_P(W) = −1,2555 / −1,2580 / −1,3544 %;
  - sem 1/γ (G1): +0,439 / +0,434 / +0,336 %.
- O achado 3 (13.7), o resumo e as notas foram qualificados: a escolha de c_e depende do influente. O texto não alterou `conjuntos.json` nem a S3.

**Rodada 3, ponto material 2.3 (`W_inventario_n_igual` tautológica): resolvido.**

- Os `.pqi` trazem `Calcite 0 0.062023293013`.
- A linha agora lê a calcita do shift 0 da saída. Recomputei do `.sel`: calcita inicial = 0,06202329301438, uniforme nas células, com desvio de +2,62·10⁻¹¹ contra n·V_b/V_cal nas três malhas.
- A linha deixou de ser identidade: com 6 casas, como na versão anterior, ela reprovaria.

**Rodada 3, pontos menores 1 a 9:** respondidos.

1. Janela: N = 100 tem agora 121 pontos. rel_RH_corr é +2,08·10⁻⁶, a dispersão 1,51·10⁻⁶, a independência de Da +3,3·10⁻⁷ e `W_cabs` −5,5·10⁻⁶.
2. Sinal da coluna: corrigido.
3. Serrilhado: recomputei −1,849 % a +2,793 % e ΔCa/n_cal = 0,637 célula.
4. Linhas redundantes: anotadas.
5. A linha E registra o fator medido 23,8095238.
6. c_g: corrigido.
7. Legenda da fig8: corrigida.
8. Pendências da rodada 2: resolvidas.
9. MATRIZ: fica como pendência fora da pasta.

## 2. Pontos materiais desta rodada

### 2.1 `W_rel_P_decomp_identidade` é uma identidade algébrica e conta como aprovação

A linha compara rel_P com o produto (1 + RH_sf/RH_PQ − 1)(1 + poro igual ao mineral)(1 + amplificação 1/γ)(1 + coluna) − 1, que `decompoe_cphi` define assim:

- RH_sf/RH_PQ = f(c_sf)/f(ΔCa·V_cal/V_b), com f(ΔCa·V_cal/V_b) ≡ ΔCa/(n_cal + ΔCa) = RH_PQ;
- poro igual ao mineral = v_G1/RH_sf;
- amplificação = v_W/v_G1;
- coluna = RH_PQ/v_PQ.

O produto telescopa: (RH_sf/RH_PQ)·(v_G1/RH_sf)·(v_W/v_G1)·(RH_PQ/v_PQ) ≡ v_W/v_PQ = 1 + rel_P, para quaisquer valores de entrada. O resíduo de 1,4·10⁻¹³ é só arredondamento: n do `meta` contra n do manifesto. Na minha recomputação o resíduo é ≤ 2·10⁻¹⁶.

A linha não pode reprovar e não verifica nada da física nem do código. Mesmo assim:

- está em `veredito.json` com `passou = true` e `grupo = codigo`, e entra nas 77 aprovações;
- o LEIAME (13.4: "Identidade fechada"; Histórico, Rodada 3: "fecha rel_P a 1,4·10⁻¹³") e o resultado devolvido ("identidade ... fecha a 1.4e-13 ... passa") a apresentam como evidência.

É o mesmo defeito que a rodada 3 apontou em `W_inventario_n_igual`. O mesmo vale para outras duas afirmações:

- "o produto (1 − 0,074 %)(1 − 1,685 %) − 1 = −1,758 % reproduz rel_RH de W": em `metricas_W.json`, `produto_C_phi` e `rel_RH_W` são iguais a 10⁻¹⁶ por construção;
- `rel_P_form_identidade`.

O conteúdo não trivial da decomposição está em outro lugar:

- v_G1 contra RH_corr(G1): 3·10⁻⁵;
- W/G1 − 1 medido contra o analítico: 3·10⁻⁵;
- RH_PQ medido contra a fórmula.

**Correção exigida:**

- Rebaixar `W_rel_P_decomp_identidade` a linha registrada (`passou = null`), com nota dizendo que é a contabilidade multiplicativa e fecha por construção, ou removê-la. A contagem fica em 76 aprovadas e 34 registradas, ou 76/26/33 se for removida.
- No LEIAME (13.4, 13.5, Histórico) e no resumo, trocar "identidade fechada a 1,4·10⁻¹³" por "decomposição multiplicativa exata (por construção)".
- Citar como evidência as comparações medido × analítico acima.
- Fazer o mesmo na frase "reproduz rel_RH de W".

### 2.2 `W_rel_RH_N*` reprova com classe `none`, mas o LEIAME atribui 96 % do desvio a uma hipótese de classe E

As três linhas `W_rel_RH_N50/100/200` têm `passou = false` e `classe = none`, no grupo "especificacao". A justificativa está no 13.6, item 4: "especificação, não M". A regra do projeto, porém, exige que toda reprovação tenha classe D, M, C ou E.

Depois da rodada 3, o próprio LEIAME decompõe o desvio:

- 13.4: "os −1,69 % restantes são a amplificação por 1/γ";
- 13.7, achado 2: "consequência do fator de desagregação (classe E)";
- resumo da 13.5: "−1,69 % da amplificação 1/γ (classe E)".

Recomputei: −1,6851 % de −1,7581 % em N = 100. Sem o fator 1/γ o desvio seria −0,074 %, e a linha **passaria** o limite de 0,5 %. Logo, a reprovação existe por causa da hipótese 1/γ, e a classe desse efeito, pela decisão do autor (item 3), é E. Manter `none` deixa a linha em conflito com o texto e com a decisão que o próprio adendo aplica.

A rodada 2 aceitou `none` para a RH nominal de DEF, cujo mecanismo agora se sabe ser o mesmo (13.4: "Em DEF … o mecanismo é o mesmo"). Na época, porém, ainda não havia o controle que separa o efeito.

**Correção exigida:**

- Atribuir classe E a `W_rel_RH_N*`, mantendo `grupo = especificacao` e a nota sobre RH_corr.
- Ajustar o 13.6, item 4, o resumo da 13.5 e o `error_class` devolvido.
- Se o executor entender que a classe deve continuar `none`, justificar no LEIAME por que uma reprovação causada (em −1,685 de −1,758 %) por uma hipótese E não leva a classe E.
- Recomendação, sem exigência nesta rodada: registrar a mesma observação para `rel_RH_DEF_N*` no Histórico.

## 3. Pontos menores

1. **Ca do influente nas colunas `form_a0`.** `compara_W.pq_coluna` subtrai o Ca_form de V01 (0,005155763997). O Ca real do influente é diferente: é a solução 102 após equilibrar com CO2(g), lido na célula 1 no último shift, já sem calcita, e vale 0,005155777220. A diferença de 2,6·10⁻⁶ relativa vem da variação da massa de água ao dissolver CO2. O efeito em ΔCa é de 3,8·10⁻⁷ relativo, e v_f/v do PHREEQC não depende dele. O 13.2 diz "o Ca fica igual a Ca_form". Seria mais exato dizer "igual a Ca_form a 3·10⁻⁶" ou ler o influente da célula 1.
2. **Classe de `W_form_rel_P_N*` (E).** O total de −1,26 % mistura quatro parcelas: +0,373 % de c_e contra a coluna, que é C; −0,074 % de poro igual ao mineral; −1,685 % de E; e +0,135 % da coluna, que é D. A justificativa "pelo peso do fator 1/γ" (13.6, item 5(iv)) é aceitável para uma linha registrada, mas convém nomear as parcelas C e D na nota, como já se faz em `W_rel_P_N*`.
3. **Variação de v_f/v do PHREEQC por causa das 12 casas.** O LEIAME afirma "no máximo +9,8·10⁻⁶ (N = 50)". Contra o valor que a auditoria r3 recomputou (0,3866836, com 7 algarismos), o valor atual de 0,38668553 dá cerca de +5·10⁻⁶. A ordem de grandeza confere, mas não há gravação das colunas antigas para conferir o número exato. Convém citar a fonte ou dizer "≤ 1·10⁻⁵".
4. **Figura 10.** O eixo começa em 0 e as barras de 0,3517 a 0,3890 ficam visualmente iguais. As diferenças de 1,7 % e de 9,6 %, que são o assunto, não aparecem. É cosmético (os rótulos numéricos estão lá). A figura 11 mostra a decomposição com rótulos de classe corretos, mas a barra "product = rel_P" herda a observação de 2.1.
5. **Pendências declaradas e aceitas:**
   - janelas de A e DEF sem tolerância;
   - decomposição de `W_cabs` apenas analítica: o analítico de W coincide com G1 a 3·10⁻⁵, o que dá confiança;
   - MATRIZ_VALIDACAO.md com S3 → S3A pendente;
   - três processos Firedrake por cerca de 30 s, registrado no Histórico; as rodadas são determinísticas, e minha rerodada de `W_cabs` é idêntica.

## 4. Conferências que passam

**Mapeamento.**

- n = γ·D_max/φ0 = 0,042·0,015/0,30 = 0,0021.
- n_cal = n·V_b/V_cal = 0,062023293013 mol/kgw.
- c_e(S3) = (Ca_eq − Ca_form)·V_cal/V_b = 0,0011719918, igual a `conjuntos.json` com desvio 0.
- V_b é o mesmo dos dois lados.

**RH (dedução própria).**

- Salto de φM − γD: v_f/v = c_a/(n + c_a).
- Salto de φC: C_a/C_b = (1 − r·φ_b/φ0)/(1 − r).
- W: RH = 0,3579591, RH_corr = 0,3516650 e C_a/C_b = 0,9728794.
- G1 (φ_b = 0,30063): RH_corr = 0,3576902.
- Componentes analíticos: poro igual ao mineral −0,0751 %; amplificação 1/γ −1,6845 %.

**G1 como controle.**

- Só φ_b muda entre W e G1: o n e o c_eq são os mesmos, e a cinética só altera a largura da frente.
- A rotulagem E da amplificação 1/γ (`W_rel_P_decomp_C_phi_1_sobre_gamma`, grupo "estrutural") segue a decisão do autor, item 3.
- Também seguem a decisão as linhas `W_poro_criado_por_vol_salmoura_contra_mineral_PQ` (fator medido 23,8095238 = 1/γ a 10⁻¹³) e `W_poro_total_*`.

**PHREEQC.**

- Os `.sel` regenerados são idênticos aos rerodados (N = 100 form; N = 50 a0).
- Nos `.pqo`, só "Percent error … −0,00" e o aviso de DATABASE.
- pitzer.dat, 50 °C, 150 atm.
- `-dispersivities` 0, `-diffusion_coefficient 0`.
- 110/220/440 shifts, `time_step` = φ0·dx/u.
- `checagem_pqi_W.json` inclui as colunas `form`.

**Harness.**

- `patches = []` e n_cuts = 0 em W, G1, W_eps2 e W_cabs.
- c_inlet/c_g = 0,999.
- Balanço φM − γD ≤ 6,2·10⁻¹⁴, recomputado da série.

**Consistência dos artefatos.**

- `veredito.json` tem 136 linhas: 77 aprovadas, 26 reprovadas e 33 registradas. Entre as linhas W, 57: 29 aprovadas, 11 reprovadas e 17 registradas. Não há nomes duplicados.
- As 136 linhas de `vcomum.tabela_veredito_md('V06')` estão literalmente no LEIAME.
- O resultado devolvido bate com `veredito.json` e com o LEIAME, com as ressalvas de 2.1 e 2.2.

**Conclusões que seguem da evidência.**

- Com o influente de formação, o c_e da S3 reproduz a coluna a 0,4 %.
- O resíduo de −9,6 % contra a coluna C2 é o mapeamento c_e/influente (classe C) mais −1,7 % de E.
- O fator 1/γ é implementado como declarado e não é validável pelo PHREEQC.
- A escolha do c_e fica com o autor.
- Achado 5 (13.7): 0,05/0,00063 = 79,4 e n_vol·φ0/γ = 1,19.

## 5. Métricas recomputadas

| Métrica | Reportado | Recomputado | Confere |
|---|---|---|---|
| v_f/v sf W (N = 50/100/200) | 0,351666 / 0,351666 / 0,351665 | 0,3516659 / 0,3516658 / 0,3516654 | sim |
| rel_RH W | −1,758 % (×3) | −1,7581 / −1,7581 / −1,7582 % | sim (classe: ver 2.2) |
| rel_RH_corr W | +2,5·10⁻⁶ / +2,1·10⁻⁶ / +9,4·10⁻⁷ | +2,45·10⁻⁶ / +2,08·10⁻⁶ / +9,38·10⁻⁷ (121 pontos em N = 100) | sim |
| G1 v_f/v | 0,357701 / 0,357693 / 0,357690 | 0,3577011 / 0,3576934 / 0,3576897 (N = 200 rerodado: idêntico) | sim |
| G1 rel_RH_corr | +3,0·10⁻⁵ / +8,7·10⁻⁶ / −1,6·10⁻⁶ | +3,03·10⁻⁵ / +8,70·10⁻⁶ / −1,62·10⁻⁶ | sim |
| G1 contra RH nominal (poro igual ao mineral) | −0,072 / −0,074 / −0,075 %; analítico −0,075 % | −0,0721 / −0,0742 / −0,0753 %; −0,0751 % | sim |
| W/G1 − 1 (1/γ, classe E) | −1,687 / −1,685 / −1,684 %; analítico −1,684 % | −1,6872 / −1,6851 / −1,6842 %; −1,6845 % | sim |
| v_f/v PHREEQC C2 α = 0 | 0,38669 / 0,38903 / 0,38876 | 0,3866855 / 0,3890287 / 0,3887611 | sim |
| ΔCa C2; RH_PQ | 0,0395096; 0,38913 | 0,03950961; 0,3891311 | sim |
| autoconsistência PQ | −0,628 / −0,026 / −0,095 % | −0,6285 / −0,0263 / −0,0951 % | sim |
| serrilhado PQ; Ca na frente | −1,85 a +2,79 %; 0,64 célula | −1,849 a +2,793 %; 0,637 | sim |
| rel_P W | −9,056 / −9,604 / −9,542 % | −9,0564 / −9,6042 / −9,5420 % | sim |
| rel_P sem 1/γ (N = 100) | −8,06 % | −8,0548 % | sim |
| decomposição RH: formação / c_inlet / aberto-fechado / total | −8,323 / −0,061 / +0,402 / −8,011 % | −8,3233 / −0,0610 / +0,4022 / −8,0107 % | sim |
| identidade da decomposição | 1,4·10⁻¹³ (passa) | ≤ 2·10⁻¹⁶; identidade por construção | valor sim; **linha tautológica (2.1)** |
| coluna form: ΔCa, RH_PQ | 0,0343801; 0,35663 | 0,03438008; 0,3566274 | sim |
| coluna form: v_f/v | 0,35614 / 0,35615 / 0,35649 | 0,3561373 / 0,3561463 / 0,3564936 | sim |
| coluna form: autoconsistência | −0,137 / −0,135 / −0,038 % | −0,1374 / −0,1349 / −0,0375 % | sim |
| Δc equivalente form | 0,0011640 (−0,578 %) | 0,00116405 (−0,5783 %) | sim |
| rel_P W contra form | −1,256 / −1,258 / −1,354 % | −1,2555 / −1,2580 / −1,3544 % | sim |
| rel_P G1 contra form | +0,439 / +0,434 / +0,336 % | +0,4391 / +0,4344 / +0,3355 % | sim |
| W_cabs: c_e, v_f/v | 0,0013391; 0,38170 | 0,001339065 (do .sel); 0,3817023 (rerodado: idêntico) | sim |
| W_cabs: rel_P, rel_RH, rel_RH_corr | −1,883 %; −1,909 %; −5,5·10⁻⁶ | −1,8833 %; −1,9091 %; −5,46·10⁻⁶ | sim |
| W_cabs: 1/γ / poro igual ao mineral (analítico) | −1,83 / −0,08 % | −1,8284 / −0,0817 % | sim |
| inventário (calcita do .sel) | 2,6·10⁻¹¹ | +2,62·10⁻¹¹ (×3) | sim |
| posição sf/PQ − 1; células | −9,08 / −9,51 / −9,40 %; −3,90 / −8,17 / −16,10 | −9,0806 / −9,5069 / −9,4018 %; −3,905 / −8,170 / −16,099 | sim |
| fator medido D/(φM + saída) | 23,809524 | 23,8095238 (×3) | sim |
| c_eq medido; razão poro/mineral PQ; mineral sf/PQ | 0,0011391; 20,27; 0,8515 | 0,00113907; 20,2737; 0,85149 | sim |
| dispersão de malha; independência de Da | 1,5·10⁻⁶; +3,3·10⁻⁷ | 1,51·10⁻⁶; +3,32·10⁻⁷ | sim |
| balanço φM − γD | 6,2·10⁻¹⁴ | 6,18·10⁻¹⁴ | sim |
| contagem do veredito | 136: 77/26/33; W 57: 29/11/17 | 136: 77/26/33; W 57: 29/11/17; tabela 136/136 no LEIAME | sim (uma aprovação é tautológica, 2.1) |
