# Auditoria da aplicação das decisões do autor D1 a D3, rodada 1

**Data:** 13/10/2026. **Objeto:** a aplicação de `00_mapas/DECISAO_AUTOR_escada.md` (D1 a D3) à validação. Entram nela `comum/aplica_decisoes.py`, os `veredito.json`, os LEIAME, a matriz (seção 9), `resultados_gerais/` e `RELATORIO_VALIDACAO.md`.
**Veredito:** **confirmado**, sem ponto material. Há pontos menores, listados na seção 8.

## 1. Estado anterior usado na comparação

O diretório não é versionado: `git status` mostra a pasta inteira como não monitorada. Por isso o estado anterior às decisões foi tirado do instantâneo `scratchpad/full_backup/`, de 09/10/2026 18:12. Três fatos mostram que esse instantâneo é o estado de antes:

- o `RELATORIO_VALIDACAO.md` dele tem o mesmo md5 (`7526e13c…`) da cópia `bak/` que o executor fez antes de editar;
- os `veredito.json` de V03 e V06 têm o mesmo md5 do estado atual (são os testes que não foram reexecutados);
- as contagens que o instantâneo dá (518 / 132 / 662) são as que o relatório anterior trazia na linha 15 e na tabela 4.1.

## 2. Linhas de veredito, antes e depois (item 1)

Comparei campo a campo as 1312 linhas antes e depois, ignorando só o campo `data`:

- **O número de linhas, as chaves (métrica, conjunto), `valor`, `tolerancia`, `referencia` e `grupo` são idênticos em todas as linhas.**
- `passou` mudou numa única linha, `V01 dpH_max_caminho` (false → null), como D1 manda. O `criterio` dessa linha guarda o critério anterior.
- `classe` mudou em exatamente 16 linhas. Todas trazem o campo `decisao`, com a classe, o grupo e o `passou` anteriores. São as 16 do relato do executor:
  - V02: 5 linhas, M → S;
  - V04: 1 linha, M → S;
  - V05: 1 linha, none → S;
  - V07: 2 linhas, D[solver] → S, sendo 1 reprovada e 1 registrada;
  - V08: 2 linhas, none → S;
  - V10: 2 linhas, M → S;
  - V11: 1 linha, M → S;
  - V12: 2 linhas, D[solver] → S.
- A linha do V09 `ACHADO: beta_f…` só ganhou `decisao` e uma frase na nota. A classe continua M e `passou` continua false.
- Notas: nas linhas de V02, V04, V05, V08, V09 e V11 só houve acréscimo de texto. Nas de V01, V07, V10 e V12 o texto foi reescrito. Conferi essas reescritas: nenhum número desapareceu (os únicos tokens perdidos são "2.6" e "09", de "seção 2.6" e "1e-9"). Saíram os trechos "rótulo proposto…pendente de ratificação", "valem condicionalmente" e a atribuição do piso do V10 ao `atol`. A nota `G_99…` do V07 só mudou a ordem de uma lista, com os mesmos valores.
- Contagens recalculadas: 518 aprovadas, 131 reprovadas, 663 registradas. Reprovadas por classe D / S / M / C / E / sem classe: 59 / 15 / 1 / 19 / 14 / 23. Antes eram 62 D (dos quais 3 D[solver]) / 10 M / 19 C / 14 E / 27 sem classe. As contagens por teste coincidem com a tabela 1.2 do relatório e com a tabela 4.1.
- Reprodutibilidade: rodei `aplica_decisoes.aplica_linha` sobre as linhas do instantâneo anterior e obtive exatamente as classes, os `passou`, os critérios e os campos `decisao` gravados hoje (0 divergências). `aplica_decisoes.py --verifica` sai com 0 e "pendencias: nenhuma".
- Arquivos derivados reescritos pela reexecução dos `compara.py`:
  - 154 são idênticos byte a byte ao instantâneo;
  - `V11…/resultados/metricas.json` difere só no campo `data` de todas as linhas e na linha reclassificada.
- Pacote: `co2-injection` não tem arquivo modificado hoje. O `GUIA.md` modificado é anterior e já estava declarado.

### Evidência de cada linha S

Conferi cada evidência com o veredito, as auditorias e os estudos:

| Linha | Evidência conferida | Leitura |
|---|---|---|
| V02 `balancos_a_Y`, `balancos_a_C` | auditoria r1, l. 80: com tolerância estrita, salt_err_in cai a 2,3e-16; auditoria r2 reconfirma | demonstrada, OK |
| V02 `E_ref_a_C` | auditoria r1, l. 66: com rtol 1e-13, atol 1e-15 e max_it 60, E_ref cai a 2,27e-13 (Newton em meio virgem, jacobiano de `clip`) | demonstrada; mecanismo de meio virgem previsto em D3 |
| V02 `n_cuts_a_C` | `diagnostico_newton.py` e auditoria r2 (40 iterações, DIVERGED_MAX_IT) | mecanismo de meio virgem previsto em D3 |
| V02 `balancos_b` | mesma assinatura, sem medição | atribuída, declarada como tal |
| V04 `fines_err_in` | `fines_err_in_menos_residuo_Newton` = 6,03e-14 (veredito) | atribuída com evidência |
| V05 `salt_err_in_max` | auditoria r3, l. 138-143: com `setTolerances(1e-15, 1e-14)` cai a 2,1e-16 | demonstrada; ver ponto menor 1 |
| V07 `salt_err` máximo | veredito: Newton apertado 2,694e-13 (passa); identidade do balanço 1,608e-15 | demonstrada |
| V07 linha registrada | o mesmo P3; o erro não cai com dt (série dt0, dt0/2, dt0/4 na nota) | demonstrada |
| V08 domínio e célula 0 | `orcamento_tolerancia.json`/`orcamento_finos_vs_tolerancia_newton`: tolerância padrão 3,8e-10 e 4,0e-10; intermediária 3,7e-12 e 1,7e-11 (a frouxa dá 3,5e-8: o erro acompanha a tolerância) | demonstrada; ver ponto menor 2 |
| V10 `salt_err_max`, `_L100` | analogia com V07, sem rodada própria | atribuída, declarada |
| V11 `orcamento_finos_P0_1e-5` | `orcamento_finos_menos_residuo_de_Newton` = 1,09e-14 | atribuída com evidência |
| V12 `salt_err_max_todas`, `fines_err_max_todas` | `*_Newton_apertado` = 9,43e-15 e 1,22e-15 (passam) | demonstradas |

Nenhuma reprovação que seja falha genuína de modelo, de código ou de discretização foi para S. As 23 reprovações sem classe restantes são de outra natureza: especificação, H3 (diluição), ponte de banco e saldo do PHREEQC. Nenhuma delas é balanço do Newton. As reprovações D de código que sobram (V06 `rel_RH_corr_DEF_*` e V07 início) são de discretização e continuam D. Não ficou nenhuma reprovação de balanço ou do Newton sem S.

## 3. Regra 2.7 e linguagem pendente (item 2)

- **Matriz.** A seção 9 foi acrescentada ao fim do arquivo: o `diff` com o instantâneo só tem linhas novas a partir da 740. Ela cobre:
  - a definição de S (9.1);
  - o gatilho só por M de código ou modelo, com S e D sem reprovar (9.2);
  - D1 e D2, com a pendência do DEF do V06;
  - o β_f como achado de modelo;
  - a recomendação ao pacote, não aplicada (9.3);
  - a tabela de efeito (9.4).
- **Relatório.** A regra 2.7 aparece como foi decidida nos seguintes pontos: cabeçalho, 1.2 ("Estado formal"), 1.4, 1.5, 1.6 (item 1 feito, item 6 com a recomendação), 2.4 (classe S), 2.5 (itens 1 a 4), tabela 4.1 (coluna "M que aciona a regra 2.7" = 0), 4.3, as linhas "Regra 2.7" de V01 a V12, 6.0, 6.11, 6.17 e 7.2.
- As ocorrências restantes de "pendente", "provisório", "condicionalmente" e "suspensa" foram todas conferidas. São uma de três coisas:
  - histórico explícito (o que valia antes de 13/10);
  - a pendência aberta do DEF do V06, que D2 mantém;
  - "β_a, β_f provisórios" (coeficientes de dano), que não tem relação com D1 a D3.
- **LEIAME.** Os parágrafos "Escada"/"Regra 2.7" de V01, V02, V03, V05, V06, V07, V09, V10, V11 e V12 estão revistos. Os 12 LEIAME têm entrada de histórico datada de 13/10/2026 (V07 e V12 com outro título; ponto menor 5). Não restou trecho vigente com "rótulo proposto/pendente de ratificação". Os trechos antigos que sobram estão em seções de histórico ou de resposta a auditoria.

## 4. Textos desatualizados de V10 e V09 (item 3)

- **V10.** O item 15 da seção 9 e a seção 6.6 foram revistos. O piso passa a ser atribuído à tolerância de parada (`snes_rtol` e `snes_atol`), por analogia com V07. O início do V07 é D, e não M. O V03 tem 3 reprovações D, e não "E e none". As conclusões de sal não estão suspensas. A nota do `compara.py` também foi corrigida. A linha 690 só mantém o texto antigo dentro da resposta histórica a uma auditoria.
- **V09.** O parágrafo "Escada" (l. 343) menciona agora o V07 explicitamente: salt_err S, início D, V07 não reprovado, conclusões de sal não suspensas.

## 5. Tabelas e figura geradas contra o relatório (item 4)

Montei uma árvore temporária (`scratchpad/aud_dec_r1/`) com `comum/` copiado, links para V01..V12 e `00_mapas`, e uma `resultados_gerais/` vazia. Nela rodei `aplica_decisoes.py --verifica`, `gera_tabela_mestra.py`, `tabelas_relatorio.py` e `gera_painel.py`, todos com saída 0.

- `tabela_mestra.csv`, `tabelas_relatorio.md`, `auditorias.csv`, `tempos_diagnostico_solver.csv` e `painel_validacao.png` saíram **idênticos byte a byte** aos armazenados.
- `tabela_resumo.md` difere só no carimbo de hora da linha 3.
- As 3 tabelas de `tabela_resumo.md` e as 12 de `tabelas_relatorio.md` aparecem **literalmente** no relatório (15 de 15).
- O painel mostra a classe S em roxo, com a legenda "S solver (Newton tolerance)". Não há hachura nem a palavra "provisional" no painel (b). A única hachura é a do S3A, como sensibilidade, no painel (d).

## 6. roda_tudo.py (item 5)

- `roda_tudo.py --lista` sai com 0.
- `roda_tudo.py --dry-run` sai com 0, com "92 passos de teste; scripts ausentes: nenhum", e a síntese começa por `comum/aplica_decisoes.py`.
- `comum/vcomum.py` importa sem erro e aceita a classe S.

## 7. β_f do V09 (item 6)

O β_f aparece como achado de modelo (H3), que não aciona a regra 2.7, em todos estes lugares:

- a nota da linha (campo `decisao`, ação "achado de modelo (classe M mantida)");
- a tabela 4.1 ("0 (+1 achado de modelo)") e a nota 4;
- o relatório: 1.2 (linha V09 e "Estado formal"), 1.4 (item 1), 6.0 (parágrafo próprio e tabela de consequências) e a linha "Regra 2.7" do V09;
- a matriz, 9.2;
- o V09 LEIAME, 6.4 e "Escada".

A leitura está registrada explicitamente, como a decisão exige.

## 8. Pontos menores

1. **V05 fora da lista literal de D3.** O V05 `salt_err_in_max` recebeu S, mas a lista entre parênteses de D3 não cita o V05.
   - A favor da aplicação: o relatório de 9/10, cujas recomendações o autor aprovou, já listava o V05 entre os pisos do Newton, com a causa demonstrada (1.5: "V02, V04, V05, V07…"). A evidência é demonstrada (auditoria r3). A mudança não tem efeito na escada, porque "none" também não acionava a regra.
   - A aplicação está declarada como extensão pelo critério geral na matriz 9.1, no relatório (6.0, D3 item 1) e no V05 LEIAME.
   - Pedir ao autor que confirme. Se ele recusar, basta remover a regra do V05 em `aplica_decisoes.py` e regenerar.
2. **V08 `orcamento_finos_dominio_menos_1_max`: a evidência cita o número errado.** A evidência diz que o erro "cai de 3,8e-10 a 1,7e-11". Com a tolerância intermediária, o orçamento do **domínio** cai a 3,7e-12 (`orcamento_finos_vs_tolerancia_newton.intermediaria.dominio_fim_max`). O 1,7e-11 é o da célula 0, que é também o máximo conjunto citado no V08 LEIAME. A afirmação, lida como limite superior, não é falsa, mas o número é o da outra linha. Corrigir a `fonte` dessa regra em `aplica_decisoes.py`. Isso exige reaplicar, porque a regra é idempotente e não regrava uma linha que já tem `decisao`.
3. **V07 `salt_err` máximo.** A evidência diz "rtol 1e-12, atol 1e-13 … nas 108 rodadas cai a 2,69e-13". Na verdade são 107 rodadas com atol 1e-13 e 1 com atol 1e-12 (nome da métrica do veredito; relatório 1.5). Precisar o texto.
4. **Erro de digitação.** No V10 LEIAME, seção 9, item 15: "as conclusões de sal deste teto" deve ser "deste teste".
5. **Títulos das entradas de histórico.** No V07 o título é "Revisão 7 (2026-10-13): decisões do autor sobre a escada (D2, D3)" e no V12 é "r6 (2026-10-13; revisão 7 do V07)…". Os dois não usam o título "Decisões do autor (13/10/2026)" que o relatório 6.0 diz estar em "todos os LEIAME afetados". O conteúdo está presente. Uniformizar o título ou o texto do relatório.
6. **V11 `metricas.json`.** O executor disse que "só a linha reclassificada mudou", mas o campo `data` mudou nas 53 linhas. Os valores são idênticos. Só a descrição precisa ser ajustada.
7. **`00_mapas/matriz_validacao.json`.** A matriz legível por máquina continua sem a classe S e sem a seção 9. Aceitável como registro de 07/10, mas vale uma nota se algum script ou leitor a tomar como vigente.
8. **Notas antigas seguidas da frase de decisão.** As notas de V04, V05 e V11 ainda trazem frases do executor que foram superadas, como no V05 "não foi testado com snes_atol menor", seguidas da frase da decisão. Os LEIAME explicam a defasagem, mas quem lê só o `veredito.json` ou a tabela mestra pode estranhar.
9. **Ordem da nota `G_99` do V07.** A ordem da lista dentro da nota muda a cada reexecução (conjunto não ordenado). O problema já é conhecido (auditoria r6, 5.7). Ordenar o conjunto no `compara.py` tornaria o veredito determinístico.
10. **Painel (b).** A barra verde M do V09 não traz a marcação "model finding". A tabela 4.1 e o texto marcam, então a anotação no painel é opcional.

## 9. O que esta auditoria não cobre

Esta auditoria não reaudita o conteúdo técnico dos testes. As auditorias vinculantes continuam sendo as da tabela 4.2, e as revisões de texto de 13/10 nos LEIAME só foram conferidas quanto a D1 a D3. O autor ainda não revisou o texto revisado do relatório. Nada foi commitado.
