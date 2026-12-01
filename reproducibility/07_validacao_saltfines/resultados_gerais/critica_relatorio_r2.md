# Crítica de completude e exatidão do RELATORIO_VALIDACAO.md, rodada 2

Data: 2026-10-09. Objeto: `RELATORIO_VALIDACAO.md` (1068 linhas, versão de 17:57). Nenhum arquivo do relatório, dos testes, do pacote ou da bateria foi alterado; este é o único arquivo gravado. As regenerações foram feitas numa pasta de rascunho fora da validação.

## 1. O que foi conferido e como

| Verificação | Método | Resultado |
|---|---|---|
| Tabelas geradas atualizadas | `comum/gera_tabela_mestra.py` e `comum/tabelas_relatorio.py` importados com `SAIDA`/`MESTRA` redirecionados para o rascunho; `diff` contra `resultados_gerais/` | `tabela_mestra.csv`, `auditorias.csv`, `tempos_diagnostico_solver.csv` e `tabelas_relatorio.md` idênticos; `tabela_resumo.md` difere só no carimbo de data. 1312 linhas, 38 auditorias, nenhum teste sem auditoria. |
| Tabelas do relatório | Comparação textual dos 12 blocos `<!-- TABELA:Vxx -->` com `tabelas_relatorio.md`; linhas de `tabela_resumo.md` contra o relatório | 12 de 12 idênticos; todas as linhas de `tabela_resumo.md` estão no relatório (4.1, 4.2). |
| Auditoria vinculante e datas | `auditorias.csv`; `find -newer` da auditoria vinculante em cada pasta de teste | Só `V06_dissolucao_mineral/LEIAME.md` é posterior à auditoria vinculante (r6), como o relatório declara. Nenhum `veredito.json`, figura ou série é posterior. |
| Vereditos | Tabelas 1.2 e 4.2 contra o cabeçalho "Veredito" das auditorias vinculantes (V07 r6, V06 r6, V01 r3, V02 r2 e demais) | Nenhum veredito melhorado. V06 continua "issues" (com pendência material), V01 "confirmado, não aprova V01", V02 e V09 "com ressalvas menores". |
| Regra 2.7 | Seções 1.2, 1.4, 1.5, 2.5, 5 (todas as linhas "Regra 2.7"), 6.0 contra `MATRIZ_VALIDACAO.md` 2.7, V07 LEIAME seção 7 ("Escada") e auditoria r6 do V07 (5.1, 5.2, 5.9) | Aplicada corretamente: D1, D2 e D3 pendentes; suspensão das conclusões de sal não levantada; falhas D do início do V07 incluídas; todas as linhas "Regra 2.7" de V02 a V12 dizem "Condicionado a D1". |
| Figuras e caminhos | Existência das 13 imagens referenciadas e de todos os arquivos citados entre crases (resolvidos na raiz ou na pasta do teste) | Todas as imagens existem. `fig7_newton_C_virgem.png`, `piso_B_S3.json`, `gera_b3_50C.py`, `historico.csv`, `../00_ferramentas/checar_pqi.py`, `ref_dg0.py`, `ref_dg0_sa.py` e os scripts P3 existem. `myref.py` e `esq.c` não existem, como o relatório declara. Ver 3.6 para `checagem_pqi.json`. |
| Figura 1 | Inspeção visual de `painel_validacao.png` | Fundo branco, rótulos em inglês; painéis (b), (c) e (d) com as correções da r1 (número do V12 legível, duas bandas de c_e, título "matrix 2.6 + provisional D [solver]"). Bandas do painel (c) conferidas com `razoes.csv` e `conjuntos.json` (S3: 0,015/0,0015548 = 9,65; 0,015/0,0011632 = 12,90). |
| `roda_tudo.py` | `--lista` e `--dry-run --paralelo 4` com o Python do venv e `OMP_NUM_THREADS=1` | Código de saída 0 nos dois; "92 passos de teste; scripts ausentes: nenhum"; nenhum arquivo gravado na validação. |
| Números | Cerca de 120 números das seções 1, 2, 5, 6 e 7 contra `tabela_mestra.csv`, LEIAME e auditorias (prioridade às passagens reescritas depois da r1) | Conferem, salvo o indicado na seção 3. Exemplos conferidos: 1.3 inteira contra `razoes.csv` e `bandas.csv`; decomposição −0,454 + 0,044 − 1,713 + 0,424 = −1,699; 115,18/21,07 = 5,47; 26,67/25,96 = 1,027; `fator_sal_plato` máximo 1,93 % (so_ce, 2000 células); 294 cortes em 168 188 passos, 85 + 73 = 158 passos; níveis L9 a L13 contra `NIVEIS` de `roda_solver_tight.py` e `resumo.json`; L13 falha em 2 das 14 selecionadas (`falhas_newton.json`); tempos P3 (402,7 e 150,7 min; 258 e 37). |
| Nomes S3/S3A | Seções 2.2, 5.6, 5.12, 6.7, 6.17 contra `DECISAO_AUTOR_gamma_diss.md`, `conjuntos.json` e auditoria r3 do V01 | Coerentes: S3 = S2 + c_e por ΔCa com γ = 0,042; S3A = sensibilidade com γ = 1 e φ_max_ratio = 1,05; a diferença entre a decisão do autor (que atribui φ_max_ratio = 1 + n_vol à antiga S3) e `conjuntos.json` está declarada. |
| Tom | Varredura do texto corrido fora de tabelas e crases | pt-BR acadêmico, sem jargão de IA; "issues" glosado; termos técnicos ("patch", "script", "harness") aceitáveis num relatório de engenharia de software científico. |

## 2. Situação dos pontos da rodada 1

Todos os pontos da r1 foram tratados no texto atual:

| Ponto r1 | Situação |
|---|---|
| 2.1 (v·τ/(1 − c_s) atribuído ao pacote) | Corrigido: 1.4 item 4 sem a frase; 5.3 e 6.12 dizem que `length_scales()` está certo e que o (1 − c_s) era da matriz. |
| 2.2 (S3A × leitura A, φ_max_ratio) | Corrigido: nota na 2.2; 5.6, 5.12 e 6.7 explicitam φ_max_ratio. |
| 2.3 (duas bandas de c_e) | Corrigido: nota ¹ da 1.3, legenda e painel (c) da figura 1. |
| 2.4 (regra 2.7 nas seções por teste) | Corrigido: "Dependência comum" no início da seção 5, frase no início de 1.4 e 6, "Condicionado a D1" nas 11 linhas "Regra 2.7", "interpretável só se o autor aceitar a proposta D2", reprovações de V09 e V10 na linha do V12. |
| 2.5 (início da cristalização do V07) | Corrigido em 1.2 (iii), 1.5, 2.5 item 3, 5.7 e 6.0 (D3). |
| 3.1 a 3.5 (menores) | Todos aplicados (conferi cada item da "Resposta" da r1 no texto). |

## 3. Problemas encontrados nesta rodada

### 3.1 [material] Decisão D2 apresentada com uma ressalva que o V06 mostra ser insuficiente

A seção 6.0 (D2) oferece ao autor "aceitar a proposta do V02 de interpretar V04 a V06 e V09 a V11 com as ressalvas (conservação a ~10⁻¹¹; frentes que entram em C = 0 com Cr_l ≤ 1,5 no passo inicial ou passo adaptativo declarado)", e a linha "Regra 2.7" da 5.2 repete o limiar "corte acima de Cr_l ≈ 1,5". A auditoria vinculante do V06 (`V06_dissolucao_mineral/resultados/auditoria_r6.md`, seção 2.1) e a seção 1.1, item 2, do LEIAME corrigido do V06 mostram que: (i) a configuração DEF corta com Cr ≤ 1, e no passo 1 com N = 50 as tentativas com Cr = 1; 0,5 e 0,25 esgotam `snes_max_it` = 40, quando o mecanismo do V02 prevê cerca de 13 iterações com Cr = 0,25; (ii) com Cr = 1 o passo inicial de A e W gasta 37 e 38 das 40 iterações (contra 29 no V02), uma margem de 2 a 3 iterações. Esse fato está no relatório (5.6, 6.11, 7.2), mas não no texto da decisão D2, que é onde o autor vai decidir se a condição "Cr_l ≤ 1,5" basta para interpretar as frentes. Lida sozinha, a D2 sugere que a condição é suficiente, o que as medidas do V06 não sustentam.

*Correção:* acrescentar à D2 (e, em forma curta, à linha "Regra 2.7" da 5.2) uma frase como: "O V06 mostra que a condição não é suficiente: a configuração padrão de dissolução (DEF) corta com Cr ≤ 1, por um mecanismo que o V02 não explica, e com Cr = 1 o passo inicial de A e W usa 37 e 38 das 40 iterações (`V06_dissolucao_mineral/resultados/auditoria_r6.md`, 2.1; V06 LEIAME, 1.1, item 2)."

### 3.2 [menor] 5.6: o item 3 da seção 1.1 do V06 não se aplica às cinco linhas D

O fim do parágrafo "Veredito e classes" da 5.6 diz que "o item 3 da seção 1.1 lembra que esses rótulos D são 'consistentes com discretização', não convergência demonstrada à luz do V03", logo depois de listar as cinco reprovações D, entre elas `W_PQ_vf_v_contra_RH_N50`. O LEIAME corrigido do V06 (1.1, item 3, última frase) exclui justamente essa linha: o rótulo D dela "vem do serrilhado da taxa de dissolução do lado PHREEQC (amostragem), é convencional e não depende das ordens do V03" (era o ponto menor 3.2 da auditoria r6).
*Correção:* "o item 3 da seção 1.1 lembra que os rótulos D de `E_sf_2VP_N50` e `rel_RH_corr_DEF_N*` são 'consistentes com discretização' ...; o de `W_PQ_vf_v_contra_RH_N50` é convencional (serrilhado do lado PHREEQC)".

### 3.3 [menor] 5.6: "o que as medidas excluem" é mais forte que a auditoria

A 5.6 diz que a atribuição dos cortes de DEF ao jacobiano degenerado do V02 é algo "que as medidas excluem". A auditoria r6 do V06 (2.1) diz que o mecanismo não é esse e que ele "também está presente, mas não basta para explicar os cortes"; o LEIAME corrigido usa "o caso (2) do V02 não basta para explicá-los".
*Correção:* trocar por "que as medidas mostram não bastar para explicar os cortes".

### 3.4 [menor] 5.8 e 6.4: "R_líq < 0,01 com c_w físico" sem a condição ε = 15

A 5.8 (classe C: "a diferença cai com ε → 0 e some com c_w físico, R_líq < 0,01") e a 6.4 ("Com c_w físico R_líq < 0,01") omitem a condição. Pelo `V08_cimento_secagem/LEIAME.md` (seção 8, parágrafo sobre a queda de R com ε, e achado 3), R_líq < 0,01 com c_w físico vale com ε = 15; com c_e = 0,015, porta inativa e ε ≤ 1,5, R_líq vai de 0,007 a 0,075 com c_w físico (linhas `R_liq_uma_lcry_menos_R_PQ[S0_cwfis,eps=*]`: 0,152; 0,173; 0,217; 0,224, isto é, R_líq até 0,075). O mesmo achado 3 registra que o limiar R_líq ≤ 0,1 para chamar a parcela de "só estrutural" (E) é escolha do executor, e que linhas E com c_w físico ainda carregam até 0,075 não estrutural. A 5.8 apresenta a parcela de 0,149 como estrutural sem essa ressalva.
*Correção:* "some com c_w físico e ε = 15 (R_líq < 0,01); com c_e = 0,015 e ε ≤ 1,5 sobra R_líq de 0,007 a 0,075"; e, na frase da classe E, "(limiar R_líq ≤ 0,1 escolhido pelo executor; V08 LEIAME, achado 3)".

### 3.5 [menor] 5.11: a dependência do V11 em relação ao V10 não traz o estado do V10

A regra 2.7 diz que "V10 fornece o perfil de Sa para V11". A linha "Regra 2.7" da 5.11 diz só "O perfil de Sa de S1 vem de V10". Na r1 (ponto 2.4) a mesma omissão foi corrigida para o V12, que agora lista as reprovações de V09 e V10 e a condição D3. Por simetria, a do V11 deveria dizer que o V10 tem 18 reprovações (tabela 4.1) e que as conclusões de sal do V10 estão suspensas até D3; as verificações do V11 com o perfil do v3 armazenado não dependem disso, e as com o perfil de S1 dependem.
*Correção:* "O perfil de Sa de S1 vem de V10, que tem reprovações (3 D, 2 M, 2 C, 1 E, 10 sem classe; tabela 4.1) e cujas conclusões de sal estão suspensas até D3; as linhas com o perfil do v3 armazenado não dependem dele."

### 3.6 [menor] Seção 3, item 3: `resultados/checagem_pqi.json` não existe em todos os testes

O texto diz que o resultado do `checar_pqi.py` está "em `resultados/checagem_pqi.json` de cada teste". Não existe em V05 (o registro é `pqi/manifesto_pqi.json`, conferido dentro de `gera_pqi.py`, V05 LEIAME, seção 2), em V09 (o arquivo é `resultados/pq_checagem_pqi.json`, V09 LEIAME, l. 18) nem em V12 (sem entradas PHREEQC; `pqi/` vazia).
*Correção:* "resultado em `resultados/checagem_pqi.json` (V05: `pqi/manifesto_pqi.json`; V09: `resultados/pq_checagem_pqi.json`; V12 não tem entradas PHREEQC)".

### 3.7 [menor] `roda_tudo.py` não regenera `tabelas_relatorio.md`

A lista `SINTESE` de `roda_tudo.py` (l. 190) roda só `gera_tabela_mestra.py` e `gera_painel.py`. As tabelas da seção 5 vêm de `resultados_gerais/tabelas_relatorio.md`, gerado por `comum/tabelas_relatorio.py`, que fica de fora: depois de uma reexecução completa, a tabela mestra muda e a fonte das tabelas da seção 5 não. A seção 8.1 descreve o script corretamente, mas não avisa disso (o comando aparece só na lista manual).
*Correção:* acrescentar `comum/tabelas_relatorio.py` à `SINTESE` de `roda_tudo.py` (o script é produto desta etapa, não do pacote nem da bateria) ou dizer em 8.1 que ele precisa ser rodado à mão depois da bateria.

### 3.8 [menor] 2.5 item 4 e 5.10: o item 15 do V10 tem mais um ponto desatualizado

O relatório registra que o V10 descreve o piso de salt_err como `snes_atol` e o início do V07 como falha M. O mesmo item (`V10_deposito_sal/LEIAME.md`, seção 9, item 15) diz também que o V03 tem "falhas de classe E e none em escalas de comprimento do Da", quando o V03 vinculante tem 3 reprovações D (tabela 4.1) e as linhas de escala são `spec` registradas.
*Correção:* acrescentar à frase da 2.5, item 4 (e à lista de revisões do V10 no fim da D3): "e descreve as reprovações do V03 como E e none (hoje 3 D)".

### 3.9 [menor] 5.10: contraparte física da diluição sem o S1

A frase "Contraparte física: S0 classe C (c_g declarado), S1g classe E em 2000 células" omite `erro_diluicao_fisico_N2000` de S1 (0,03195, reprovado, sem classe H3; também em 1000 células, 0,02166). Ela aparece na tabela logo acima, mas o texto sugere que só há duas reprovações físicas.
*Correção:* "S0 classe C (c_g declarado), S1 sem classe (H3, +0,032) e S1g classe E (+0,0084), em 2000 células".

### 3.10 [menor] 2.4, última frase: outros testes também usam a coluna de classe em linhas aprovadas

A frase cita V08 e V11. O V06 (`R1_razao_poro_por_volume_de_salmoura`, aprovado, "C [calibracao]"), o V07 (linhas registradas "M [codigo]", "C [cadeia]") e o V01 (razões aprovadas com C) fazem o mesmo.
*Correção:* "Em vários testes (V01, V06, V07, V08, V11) ...".

## 4. O que está correto e não precisa mudar

- Contagens (1312; 518/132/662; 59/3/10/19/14/27; 15 ligadas ao Newton; 14 reprovações E) e histórico de 38 auditorias: idênticos aos arquivos regenerados.
- Nenhum veredito acima da auditoria vinculante. V06 apresentado como "com pendência material", com a correção posterior não reauditada; V12 com a auditoria conjunta `V07_celula0D/resultados/auditoria_r6.md` como vinculante.
- Regra 2.7: estado formal correto (D1, D2, D3 pendentes; suspensão não levantada; falhas D do início do V07 cobertas; leitura "valem condicionalmente" acompanhada de "a suspensão não está levantada", como pede o ponto 5.2 da auditoria r6 do V07).
- Pontos menores da auditoria r6 do V07 citados (5.1, 5.2, 5.3, 5.4, 5.5, 5.7, 5.9) com redação fiel.
- Diagnóstico P3: níveis, valores por nível (4,04·10⁻¹⁰ a 1,69·10⁻¹³), 107 + 1 rodadas, 2,9 %/96,5 %, 1,6·10⁻¹⁵, inclinação 1,09, 6,1·10⁻¹⁰ (auditoria) e 1,8·10⁻⁹ (LEIAME), falhas em L12/L13 (V07 t = 48,57; V12 `B_S3` t = 8,2675 e 7,9225), custos (+3,0 %; +4,5 %; até +97 %).
- Mapeamentos de unidades (2.3) e conjuntos (2.2) conferidos com `conjuntos.json`, `mapa_unidades.json` e `razoes.csv`.
- Autoria: a ausência de `wf4` em `00_mapas/workflow/` está declarada; os papéis de wf1 (quatro mapeadores, três projetistas com ênfases termodinâmica, numérica e mecanismos) conferem com `wf1_design.js`.

## 5. Avaliação geral

O relatório está fiel aos arquivos e todas as correções da rodada 1 foram aplicadas. Resta um ponto material: a decisão D2 é oferecida ao autor com uma condição de passo (Cr_l ≤ 1,5) que o V06 mostra ser insuficiente, fato que o relatório registra em outras seções mas não onde o autor decide. Os demais pontos são de precisão de redação (5.6, 5.8, 5.10, 5.11), de caminho (seção 3) e de reprodutibilidade (`roda_tudo.py` sem `tabelas_relatorio.py`); nenhum muda número, classe ou veredito.

## Resposta

Data: 2026-10-09. Todos os pontos foram aceitos; nenhum foi contestado. Nenhum resultado de teste, veredito, classe, tabela gerada (`tabela_mestra.csv`, `tabela_resumo.md`, `tabelas_relatorio.md`) ou arquivo do pacote foi alterado; os 12 blocos `<!-- TABELA:Vxx -->` do relatório continuam idênticos a `tabelas_relatorio.md`. Mudaram `RELATORIO_VALIDACAO.md` e `roda_tudo.py`.

- **3.1** A D2 (6.0) diz agora que o V06 mostra que a condição de passo não é suficiente: DEF corta com Cr ≤ 1 por mecanismo que o V02 não explica (em N = 50, passo 1, as tentativas com Cr = 1; 0,5 e 0,25 esgotam `snes_max_it` = 40) e, com Cr = 1, o passo inicial de A e W usa 37 e 38 das 40 iterações, com as fontes (`V06_dissolucao_mineral/resultados/auditoria_r6.md`, 2.1; V06 LEIAME, 1.1, item 2). Acrescentei que, se aceitar a proposta, o autor precisa decidir também como tratar esses cortes, que ficam sem explicação e estão todos antes da janela de ajuste. A linha "Regra 2.7" da 5.2 traz a mesma frase em forma curta.
- **3.2** 5.6: o item 3 da 1.1 do V06 fica restrito a `E_sf_2VP_N50` e `rel_RH_corr_DEF_N*`; o D de `W_PQ_vf_v_contra_RH_N50` é dito convencional (serrilhado do lado PHREEQC, independente das ordens do V03).
- **3.3** 5.6, Auditoria: "o que as medidas excluem" trocado por "que as medidas mostram não bastar para explicar os cortes".
- **3.4** 5.8: "some com c_w físico e ε = 15, R_líq < 0,01; com c_e = 0,015, porta inativa e ε ≤ 1,5 sobra, com c_w físico, R_líq de 0,007 a 0,075", e frase nova dizendo que o limiar R_líq ≤ 0,1 é escolha do executor e que as linhas E com c_e = 0,015 e c_w físico ainda carregam até 0,075 não estrutural (V08 LEIAME, seção 8 e achado 3; linhas `R_liq_uma_lcry_menos_R_PQ[S0_cwfis,eps=*]`). A mesma condição foi acrescentada ao parágrafo "O que significa para o modelo" da 5.8 e à 6.4.
- **3.5** 5.11, linha "Regra 2.7": acrescentadas as reprovações do V10 (3 D, 2 M, 2 C, 1 E, 10 sem classe; tabela 4.1), a suspensão das conclusões de sal até D3 e a distinção entre as linhas com o perfil de S1 (dependem) e com o perfil do v3 armazenado (não dependem).
- **3.6** Seção 3, item 3: indicadas as exceções (V05: checagem dentro de `gera_pqi.py`, registro em `pqi/manifesto_pqi.json`; V09: `resultados/pq_checagem_pqi.json`; V12: sem entradas PHREEQC). Conferi por listagem: os outros nove testes têm `resultados/checagem_pqi.json`.
- **3.7** `comum/tabelas_relatorio.py` entrou na lista `SINTESE` de `roda_tudo.py`, entre `gera_tabela_mestra.py` (de cuja saída ele depende) e `gera_painel.py`; docstring, ajuda de `--sem-sintese` e seção 8.1 atualizadas. `roda_tudo.py --lista` e `--dry-run --paralelo 4` (Python do venv, `OMP_NUM_THREADS=1`) saem com código 0; "92 passos de teste; scripts ausentes: nenhum"; a síntese mostra os três scripts.
- **3.8** 2.5, item 4, e lista de revisões do V10 no fim da D3: acrescentado que o V10 descreve as reprovações do V03 como E e none (hoje 3 D). A mesma observação foi acrescentada à linha "Regra 2.7" da 5.10.
- **3.9** 5.10: "Contraparte física (`erro_diluicao_fisico_N2000`): S0 classe C (c_g declarado, −0,106), S1 sem classe (H3, +0,032; +0,022 em 1000 células) e S1g classe E (+0,0084), em 2000 células."
- **3.10** 2.4: aceito com um ajuste de lista, conferido em `tabela_mestra.csv`. Linhas **aprovadas** com classe preenchida existem em V01, V06, V08, V09 e V11 (o V09 tem duas, C e E); o V07 não tem linha aprovada com classe, só registradas ("M [codigo]", "C [cadeia]"). A frase passou a: aprovadas em V01, V06, V08, V09, V11; registradas, por exemplo "M [codigo]" e "C [cadeia]" no V07, com a contagem na última coluna da tabela 4.1.

Também atualizei o item 7 da seção 3 do relatório para citar esta rodada de crítica.
