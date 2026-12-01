# Crítica de completude e exatidão do RELATORIO_VALIDACAO.md, rodada 1

Data: 2026-10-09. Objeto: `RELATORIO_VALIDACAO.md` (1059 linhas, versão de 17:41). Nenhum arquivo do relatório, dos testes, do pacote ou da bateria foi alterado; este é o único arquivo gravado.

## 1. O que foi conferido e como

| Verificação | Método | Resultado |
|---|---|---|
| Tabela mestra e resumo atualizados | `comum/gera_tabela_mestra.py` e `comum/tabelas_relatorio.py` regenerados numa pasta de rascunho (SAIDA redirecionada), com `diff` contra `resultados_gerais/` | `tabela_mestra.csv`, `auditorias.csv`, `tempos_diagnostico_solver.csv` e `tabelas_relatorio.md` idênticos; `tabela_resumo.md` difere só no carimbo de data. 1312 linhas, 38 auditorias, nenhum teste sem auditoria. |
| Tabelas do relatório copiadas dos arquivos gerados | Comparação textual dos 12 blocos `<!-- TABELA:Vxx -->` com `tabelas_relatorio.md` e das linhas de `tabela_resumo.md` com as seções 1.2/4 | 12 de 12 blocos idênticos; todas as linhas de `tabela_resumo.md` presentes no relatório. |
| Contagens por classe da tabela 1.2 | Recontagem das 132 reprovações em `tabela_mestra.csv` | Todas conferem (V06: 5 D, 11 C, 3 E, 7 sem classe; V10: 3 D, 2 M, 2 C, 1 E, 10 sem classe etc.). |
| Auditoria vinculante e veredito | `auditorias.csv`, leitura de V07 r6, V06 r6, V10 r5, V05 r3, V02 r1/r2; datas de `LEIAME.md` e `veredito.json` contra a da última auditoria | Nenhum veredito melhorado em relação à auditoria vinculante. Só o V06 tem LEIAME posterior à auditoria (17:11 contra 13:19), como o relatório declara. `veredito.json` de todos os testes é anterior à respectiva auditoria vinculante. |
| Figuras e caminhos | Existência das 13 imagens referenciadas e dos arquivos citados por caminho | Todas as 13 imagens existem. Caminhos relativos ao teste existem (ver 3.4 para os poucos ambíguos). |
| `roda_tudo.py` | `--lista` e `--dry-run --paralelo 4` com o Python do venv | Código de saída 0 nos dois; "92 passos de teste; scripts ausentes: nenhum", como o relatório afirma; nenhum arquivo gravado. |
| Números | Cerca de 150 números do texto contra `veredito.json`, LEIAME e auditorias de cada teste | Quase todos conferem; as exceções estão na seção 2. |
| Versões | `V12/resultados/metricas.json` (`meta.versoes`), `dist-info` do venv, `git status` e `git log` do pacote (só leitura) | Conferem (28ee03a, só `GUIA.md` modificado). |

Avaliação geral: o relatório é fiel aos arquivos. Os vereditos não foram melhorados, o estado condicional da regra 2.7 está declarado e as tabelas vêm do script. Os problemas encontrados são pontuais: uma atribuição errada no resumo executivo, uma inconsistência de nome S3A/leitura A, duas bandas misturadas na tabela 1.3, frases de "vale" em seções por teste que podem ser lidas como interpretação já aceita, e algumas omissões.

## 2. Problemas materiais

### 2.1 Seção 1.4, item 4, e seção 1.6, item 7: defeito de documentação atribuído ao pacote sem que exista

O item 4 lista entre as "Discrepâncias de documentação" do pacote: "o comprimento de cristalização em escoamento é v·τ/S_l, e não v·τ/(1 − c_s) (V03)". Pelo V03 (`V03_damkohler/LEIAME.md`, seção 10, achado 2), `length_scales()` está **certo** (concorda com v·τ/S_l a 0,5 %; linha `b_padrao_S0_length_scales_vs_Lfit` = −0,0047, aprovada). O fator 1/(1 − c_s) é da **matriz** (8 linhas `spec` do V03), não da documentação do pacote. A seção 6.12 do próprio relatório diz isso corretamente. Como o item 7 de 1.6 manda "corrigir a documentação listada em 1.4 (item 4)", o autor seria levado a procurar um erro inexistente.
*Correção:* retirar essa frase do item 4 (ela já está em 6.17, entre os pontos da matriz) ou reescrevê-la como "a matriz usava v·τ/(1 − c_s); `length_scales()` está correto".

### 2.2 S3A e "leitura A" do V06 não são o mesmo conjunto (φ_max_ratio)

A seção 5.6 diz "Leitura A: γ = 1 e φ_max_ratio = 1 + n_vol (hoje S3A)", e a 2.2 apresenta S3A como "antiga S3, leitura A". Mas `V01_ancoras/resultados/conjuntos.json` define S3A só com `gamma_diss = 1` (sem `phi_max_ratio`, logo 1,05, o padrão), e é esse S3A que o V12 roda (skin_k 26,67). A leitura A do V06 usa φ_max_ratio = 1 + n_vol = 1,1667 (`V06_dissolucao_mineral/LEIAME.md`, seção 4: n = 0,05/0,30). A auditoria r3 do V01 já registra que `vf_v_RH` de S3A em `ce_fisico.json` usa φ_max_ratio = 1,05. A decisão do autor também descreve a "antiga S3" com φ_max_ratio = 1 + n_vol, o que só vale para o V06.
*Correção:* acrescentar à tabela 2.2 uma coluna ou nota "φ_max_ratio: 1,05 em todos os conjuntos" e, na 5.6, escrever "leitura A (γ = 1, φ_max_ratio = 1 + n_vol; difere de S3A do V12 em φ_max_ratio)". Nas seções 5.12 e 6.7, a frase "S3 e S3A diferem só 2,7 % no skin" deve deixar claro que é com o mesmo φ_max_ratio = 1,05.

### 2.3 Tabela 1.3: a banda de c_e não é a banda de S3

A linha "c_e por ΔCa (calcita; valor de S3)" dá a banda da razão 8,75 a 12,82 (de `razoes.csv`), isto é, c_e físico de 0,0011702 a 0,0017136 (+46 %). A banda de S3 usada no resto do relatório (seções 5.1 e 7.2, linha `S3_c_e_banda`, `mapa_unidades.json`) é [0,0011632; 0,0015548], razão 9,65 a 12,90, largura 33,4 %. São conjuntos de dimensões diferentes (V01 LEIAME, 4.1 e 7.3), e o relatório não diz isso. Com as duas na mesma página, o leitor vê "+32,7 %" na 7.2 e uma banda até +46 % na 1.3. A figura 1(c) também usa a banda de `razoes.csv`.
*Correção:* nota de rodapé na 1.3 (e na legenda da figura 1) dizendo que a banda da razão vem de `razoes.csv` e não coincide com a banda de S3 (`S3_c_e_banda`, 33,4 %), com a explicação de uma linha do V01 4.1.

### 2.4 Regra 2.7 nas seções por teste: "vale com a ressalva" pode ser lido como interpretação aceita

As seções 1.2 e 2.5 estão corretas: nenhuma das três decisões foi tomada, e as interpretações são condicionais. Mas as linhas "Regra 2.7" de 5.4 e 5.5 dizem "Comparação de frente: vale com a ressalva da decisão D2", o que dá a D2 como resolvida. Além disso, só a 5.1 lembra que a falha de V01 "para tudo" (D1). As seções de V02 a V12 (e as "O que significa para o modelo", 1.4 e 6.1 a 6.16) não remetem a D1. As de V08 e V11 citam só a regra das frentes, e a da V12 não menciona que V09 e V10, que alimentam suas previsões, têm reprovações.
*Correção:* trocar "vale com a ressalva da decisão D2" por "interpretável só se o autor aceitar a proposta D2". Acrescentar uma frase-padrão a cada "Regra 2.7" ("condicionado também a D1") ou, no mínimo, uma frase no início das seções 5 e 6 dizendo que toda leitura de V02 a V12 depende de D1.

### 2.5 Seção 1.2 (iii) e 1.5: a falha do início da cristalização também reprova V07 pela letra da regra

O item (iii) de 1.2 e a seção 1.5 tratam a suspensão como dependente só da classe do salt_err. A auditoria vinculante (`V07_celula0D/resultados/auditoria_r6.md`, 5.1, a "mais importante" das observações menores) registra que V07 continua com duas linhas D que falham (`onset_d_fstar_code...`), e que a regra 2.7 diz só "V07 reprovado". Além disso, a matriz pré-atribui M também ao critério do início ("Código (classe M se falhar)"), sem desvio registrado na seção 8 do V07. O relatório trata isso em 2.5 (item 3) e em D3, mas não no resumo executivo, onde o leitor decide.
*Correção:* em 1.2 (iii) e no fim de 1.5, acrescentar "e o critério do início da cristalização (classe D, que a matriz pré-atribuía M), de modo que ratificar o rótulo D [solver] sozinho não basta para levantar a suspensão (auditoria r6, 5.1)".

## 3. Problemas menores

### 3.1 Números e formulações que divergem levemente da fonte

1. **5.8, Lado PHREEQC:** "R_PQ = −0,1491 (−0,1437 a 60 °C, contra −0,1356 do cabeçalho do B4 em f = 0,99)" compara o valor assintótico de 60 °C com o do cabeçalho em f = 0,99. A fonte compara −0,1353 (ponte em f = 0,99) com −0,1356 (`V08_cimento_secagem/LEIAME.md`, l. 92; linha `ponte_60C_R_PQ_f99_vs_cabecalho_bateria`). Corrigir para "−0,1437 assintótico e −0,1353 em f = 0,99, contra −0,1356".
2. **1.4, item 2, e 5.8:** "O PHREEQC reprecipita quase toda a calcita e deixa um saldo de +ALK₀W₀/2". Pela convenção de sinal do V08 (LEIAME, l. 46: dn_líq positivo = precipitou mais do que dissolveu), R_PQ = −0,149 significa que o PHREEQC reprecipita **toda** a calcita dissolvida e mais 14,9 % dela. A frase vem do LEIAME, mas "quase toda" com "saldo de +" confunde. Sugestão: "reprecipita toda a calcita dissolvida e mais ALK₀W₀/2 (R_PQ = −0,149)".
3. **5.11 e 6.10:** "β = 5 e 20 do F4 equivale a b_λ = 196 e 785, 40 vezes o padrão". 196/5 = 39 e 785/5 = 157. O "40 vezes" vale só para β = 5 (o LEIAME do V11 tem a mesma imprecisão). Escrever "39 e 157 vezes o padrão".
4. **5.11:** "reproduz ... a sua lei por passo a 10⁻¹²". O LEIAME do V11 (l. 72) dá 6,2·10⁻¹² (P) e 5,7·10⁻¹¹ (Sf); a linha do veredito é 6,244·10⁻¹². Escrever "a 6·10⁻¹² (P) e 6·10⁻¹¹ (Sf)". Na mesma frase, "1,5·10⁻¹¹" é o perfil de G; o E da linha `E_saltfines_vs_referencia_independente` é 1,38·10⁻¹¹.
5. **5.10 e 6.9:** a 5.10 diz que o erro de diluição "chega a +0,041" e a 6.9 "até +0,044". Os dois estão nos arquivos (2000 e 4000 células: `erro_diluicao_N2000`, `erro_diluicao_N4000`), mas falta dizer a malha. Harmonizar: "+0,041 em 2000 células e +0,044 em 4000".
6. **6.2:** "No V10, a contraparte física da diluição é reproduzida a 4·10⁻⁵ só com c_w físico". A linha `erro_diluicao_fisico_controle_f_S2_N500` é do **controle f (φ constante)** com S2 em 500 células, e a rodada completa com S2 não foi feita no V10. Escrever "com c_w físico e φ constante (controle f)".
7. **5.12:** "so_ce fica +6,1 e +5,75 % e so_cg2 +5,30 % em 800 células" lê-se como se os dois valores de so_ce fossem de 800 células. Pelo LEIAME (6.2) são 800 e 2000. Reordenar: "so_ce +6,10 % e +5,75 % (800 e 2000 células) e so_cg2 +5,30 % (800; −0,21 % em 2000)".
8. **5.12:** "segue a RH do V10 a 1,93 % ou menos ... (0,33 % ou menos nos calibrados)". O LEIAME do V12 diz "0,8 % ou menos nos conjuntos calibrados". O 0,33 % sai da tabela de S1 e S1g. Indicar a fonte (tabela da seção 6.2 do LEIAME) ou usar o valor do texto do LEIAME.
9. **5.7:** "as métricas físicas mudam no máximo 1,8·10⁻⁹" (LEIAME, 108 rodadas) e a auditoria r6 dá 6,1·10⁻¹⁰ por outra métrica (desvio de coluna relativo ao máximo). Não há contradição, mas convém dizer qual medida é a citada.

### 3.2 Achados ou ressalvas omitidos

1. **V07, achado 5 (cortes de passo no ponto de não suavidade):** 294 cortes na bateria (85 no ramo logo após o início, 73 no piso numérico depois da secagem), e o Newton falha em cerca de 1 a cada 570 passos com dt fixo (`V07_celula0D/LEIAME.md`, seção 9, item 5). O relatório não cita esse achado. Ele completa a 6.11 (cortes no V02 e no V06): o Newton do pacote também corta no "joelho" de Ψ. Sugestão: uma frase na 6.11 e na 5.7.
2. **V06:** a reprovação `W_mineral_dissolvido_sf_contra_PQ` (0,8515, C, critério do executor) e as cinco reprovações D (`E_sf_2VP_N50`, `rel_RH_corr_DEF_N50/100/200`, `W_PQ_vf_v_contra_RH_N50`) não são explicadas na 5.6. A tabela da 5.6 mostra só duas delas.
3. **V07, auditoria r6:** a 5.7 cita os pontos menores 5.1, 5.2 e 5.7, mas omite o 5.3. Esse ponto diz que a ordem conservadora seria campo `classe` = M e "D [solver] proposto" na nota, e que o relatório final deve ler a classe na nota. O relatório segue o 5.3 na 5.7, mas a tabela 4.1 e a figura 1(b) leem o campo e mostram "D [solver]". A nota ¹ da 4.1 cobre isso; basta citar o ponto 5.3.
4. **Classe E reprovada:** a convenção 2.6 diz que E é "reportada, não reprovada", e há 14 reprovações E (V02 4, V04 6, V06 3, V10 1). A 7.2 menciona só V02 e V06, e a 5.4 só o V04. Na 7.2, escrever "14 reprovações de classe E (V02, V04, V06, V10), contrárias à letra da 2.6".
5. **Seção 6.17:** apresenta os critérios de balanço de 10⁻¹² e 10⁻¹⁰ como pontos em que a matriz "precisa de revisão". Isso antecipa a alternativa (b) de D3 e exclui as alternativas (a) e (c). Escrever "a decidir em D3".

### 3.3 Afirmações de processo

1. **Seção 3, item 7:** "seguidos de duas rodadas de crítica". No momento, só a rodada 1 existe (esta). Escrever no futuro, ou atualizar quando as rodadas acontecerem, e citar os arquivos `critica_relatorio_r*.md`.
2. **Seção 3, item 4:** "Em vários testes o auditor escreveu reimplementações independentes (V04 `myref.py`, V05 `esq.c` ...)". Esses arquivos ficaram no rascunho das sessões de auditoria e não estão na pasta da validação (os relatórios de auditoria os citam). Acrescentar "(scripts no rascunho das auditorias; descritos em `auditoria_r1.md` do V04 e `auditoria_r3.md` do V05)".
3. **Seção 3, item 3:** "conferidas por `checar_pqi.py`". O script está em `../00_ferramentas/checar_pqi.py`, fora da pasta da validação. Indicar o caminho.

### 3.4 Caminhos

- 5.12: `piso_B_S3.json` aparece sem caminho. O arquivo está em `V12_ponta_a_ponta/resultados/solver_tight/piso_B_S3.json`, e não em `resultados/`.
- 5.7: `gera_b3_50C.py` está na raiz do V07 (`V07_celula0D/gera_b3_50C.py`), e não em `pqi/`. O texto fica ambíguo ao citá-lo entre parênteses junto com `pqi/`.
- Todas as demais referências (13 figuras, `vies_caso_base.json`, `phreeqc_derivados.json`, `solver_tight/resumo.json`, `falhas_newton.json` dos dois testes, `v3_resumo.json`, `ce_fisico.json`, `historico.csv`, `metricas.json`, `ref_dg0.py`, `ref_dg0_sa.py`, scripts P3) existem.

### 3.5 Tom e forma

- O texto está em pt-BR acadêmico, sem jargão de IA. A única ocorrência de inglês fora de nomes de arquivo é o rótulo de veredito "issues" (tabelas 1.2 e 4.2, e "**issues**" na 5.6), copiado dos relatórios de auditoria. Sugestão: glosar uma vez ("issues, isto é, com pendência material") ou usar "com pendências" no texto corrido, mantendo o rótulo nas tabelas geradas.
- Glossário: "w_g = fração de água no gás (= c_w no fechamento constante)". Pelo `state.py` (matriz, V01), w_g = min(c_w, 1 − z). Corrigir para "min(c_w, 1 − z)".
- Figura 1(b): o título diz "matrix 2.6", mas inclui o rótulo D [solver], que não é classe da 2.6 (a legenda avisa). O número "2" sobre a barra hachurada de V12 fica ilegível. Ajuste cosmético.

## 4. O que está correto e não precisa mudar

- Contagens (1312; 518/132/662; 59/3/10/19/14/27; 15 ligadas ao Newton) e histórico de auditorias: conferem com os arquivos regenerados.
- Nenhum veredito melhorado. O V06 é apresentado como "issues", com a correção de texto posterior e não reauditada. O V01 é apresentado como "confirmado, não aprova V01".
- Classe do piso do solver: apresentada como proposta pendente, com a atribuição M da matriz e as três alternativas do desvio 12 do V07. A "Estado atual" da 2.5 está correta. Os números do diagnóstico P3 (4,04·10⁻¹⁰ → 2,69·10⁻¹³; 1,51·10⁻¹² em L12b; 2,9 %/96,5 %; 1,6·10⁻¹⁵; inclinação 1,09; V12: 9,4·10⁻¹⁵, 1,2·10⁻¹⁵, 1,8·10⁻¹⁰, 2,7·10⁻¹¹, +4,5 %, +97 %, B_S3 em t = 8,2675 e 7,9225) conferem com os LEIAME, `falhas_newton.json` e a auditoria r6.
- Mapeamentos de unidades da 2.3 (v_b0 = 1059,64; v_bCO2 = 1088,26; v_sat = 1147,23; v_eq = 1089,84; c_g aparente = 1 − v_b0/v_bCO2 = 0,026302; c_w = 0,0015588/0,0015564; b_λ = β·v_b/V_hal = 196,3): conferidos.
- Conjuntos S0 a S3 da 2.2: conferem com `conjuntos.json`. A ressalva sobre S3A está em 2.2.
- Seção 8: comandos, versões, md5 dos bancos e tempos (402,7 e 150,7 min de CPU; 258 e 37 repetições) conferem.

## Resposta

Data: 2026-10-09. Todos os pontos foram aceitos; nenhum foi contestado. Nenhum resultado de teste, veredito, tabela gerada (`tabela_mestra.csv`, `tabela_resumo.md`, `tabelas_relatorio.md`) ou arquivo do pacote foi alterado; os 12 blocos `<!-- TABELA:Vxx -->` do relatório continuam idênticos a `tabelas_relatorio.md`. Mudaram `RELATORIO_VALIDACAO.md`, `comum/gera_painel.py` e a figura que ele gera.

- **2.1** Frase sobre v·τ/(1 − c_s) retirada do item 4 da 1.4 (o ponto continua na 6.12 e na 6.17, como referência da matriz); o item 7 da 1.6 passa a não induzir a busca de um erro inexistente.
- **2.2** Nova nota na 2.2: nenhum conjunto sobrescreve `phi_max_ratio` (1,05 em todos, inclusive S3A, e em `v3_params.json`); a leitura A do V06 (γ = 1, φ_max_ratio = 1,1667, c_e absoluto) e o S3A do V12 são distintos; citada a ressalva da auditoria r3 do V01 e a descrição da decisão do autor. 5.6 reescrita; 5.12 e 6.7 dizem que S3 e S3A têm o mesmo φ_max_ratio = 1,05.
- **2.3** Nota ¹ na tabela 1.3 (banda de `razoes.csv` = banco × pressão × SI da formação, +46 % em c_e, `bandas.csv`; banda de S3 = um fator de cada vez, 33,4 %, razão 9,65 a 12,90). A figura 1(c) mostra agora as duas bandas em linhas separadas (a de S3 lida de `conjuntos.json`, `S3.banda_c_e`), com nota no painel; legenda da figura atualizada.
- **2.4** "Vale com a ressalva da decisão D2" trocado por "interpretável só se o autor aceitar a proposta D2". Acrescentados: parágrafo "Dependência comum" (D1) no início da seção 5, "Condicionado a D1" em todas as linhas "Regra 2.7" de V02 a V12, frase de dependência no início da 1.4 e da seção 6, e, na Regra 2.7 do V12, as reprovações de V09 e V10 (contagens da tabela 4.1).
- **2.5** 1.2 (iii) e o fim da 1.5 acrescentam o critério do início da cristalização (D; a matriz pré-atribuía M) e que ratificar o D [solver] sozinho não levanta a suspensão (auditoria r6 do V07, 5.1).
- **3.1** (1) 5.8: −0,1437 assintótico e −0,1353 em f = 0,99 contra −0,1356 (V08 LEIAME, 7.1). (2) 1.4 item 2 e 5.8: "reprecipita toda a calcita dissolvida e mais ALK₀W₀/2", com a convenção de sinal. (3) 5.11 e 6.10: "39 e 157 vezes o padrão". (4) 5.11: 6·10⁻¹² (P) e 6·10⁻¹¹ (Sf); perfil de G a 1,5·10⁻¹¹ e E a 1,38·10⁻¹¹. (5) 5.10 e 6.9: +0,041 em 2000 células e +0,044 em 4000. (6) 6.2: "com c_w físico e φ constante (controle f, S2, 500 células)". (7) 5.12: malhas explícitas para so_ce e so_cg2. (8) 5.12: 0,33 % atribuído à tabela da seção 6.2 do LEIAME do V12, com menção ao 0,8 % do texto. (9) 5.7: identificadas as duas medidas (1,8·10⁻⁹ nas métricas físicas, LEIAME 6.6; 6,1·10⁻¹⁰ no desvio de coluna, auditoria r6).
- **3.2** (1) Achado 5 do V07 (294 cortes em 168 188 passos; 85 no ramo, 73 na cauda; 1 a cada 570 passos) na 5.7 e na 6.11. (2) 5.6 explica `W_mineral_dissolvido_sf_contra_PQ` e as cinco reprovações D. (3) 5.7 cita o ponto 5.3 da auditoria r6. (4) 7.2 cita as 14 reprovações E (V02 4, V04 6, V06 3, V10 1; recontadas em `tabela_mestra.csv`). (5) 6.17 retira os critérios de balanço da lista e remete à D3; o item 7 da 1.6 também.
- **3.3** Seção 3: item 7 cita este arquivo em vez de "duas rodadas"; item 4 diz onde estão descritos os scripts dos auditores (rascunho das sessões; relatórios de V02, V04, V05, V11) e que V03, V07 e V12 guardam os seus em `resultados/auditoria_r*_scripts/`; item 3 dá o caminho `../00_ferramentas/checar_pqi.py`.
- **3.4** Caminhos completos de `piso_B_S3.json` (`V12_ponta_a_ponta/resultados/solver_tight/`) e de `V07_celula0D/gera_b3_50C.py`.
- **3.5** "Issues" glosado sob a tabela 1.2 ("com pendência material") e substituído por "com pendência" no texto corrido das linhas "Auditoria"; mantido nas tabelas copiadas de `tabela_resumo.md`. Glossário: w_g = min(c_w, 1 − z), com a fonte (lei do mecanismo "evaporacao" em `saltfines/physics.py`; a crítica citava `state.py`, onde o valor é calculado). Figura 1(b): número da barra hachurada do V12 sobre caixa branca e título "matrix 2.6 + provisional D [solver]".
