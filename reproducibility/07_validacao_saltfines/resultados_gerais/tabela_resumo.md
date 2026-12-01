# Tabela-resumo da validação (gerada)

Gerada por `comum/gera_tabela_mestra.py` em 2026-10-13T17:41:06, a partir de `Vxx_*/resultados/veredito.json` e `Vxx_*/resultados/auditoria_r*.md`, já com as decisões do autor de 13/10/2026 (`00_mapas/DECISAO_AUTOR_escada.md`, aplicadas por `comum/aplica_decisoes.py`). Não editar à mão: rodar o script de novo. A tabela completa, com uma linha por métrica, está em `resultados_gerais/tabela_mestra.csv`.

## 1. Contagens por teste

| Teste | Nível | Linhas | Aprovadas | Reprovadas | Registradas | Reprovadas por classe: D / S¹ / M / C / E / sem classe² | S: demonstradas / atribuídas³ | M que aciona a regra 2.7⁴ | Registradas com classe |
|---|---|---|---|---|---|---|---|---|---|
| V01 | N0 | 52 | 25 | 1 | 26 | 0 / 0 / 0 / 1 / 0 / 0 | – | 0 | C 5, E 5 |
| V02 | N1 | 78 | 63 | 9 | 6 | 0 / 5 / 0 / 0 / 4 / 0 | 4 / 1 | 0 | – |
| V03 | N1–N2 | 83 | 56 | 3 | 24 | 3 / 0 / 0 / 0 / 0 / 0 | – | 0 | spec 8 |
| V04 | N2 | 50 | 33 | 7 | 10 | 0 / 1 / 0 / 0 / 6 / 0 | 0 / 1 | 0 | – |
| V05 | N2 | 135 | 67 | 38 | 30 | 37 / 1 / 0 / 0 / 0 / 0 | 1 / 0 | 0 | C 8, E 10 |
| V06 | N2 | 136 | 76 | 26 | 34 | 5 / 0 / 0 / 11 / 3 / 7 | – | 0 | C 10, E 15 |
| V07 | N3 | 70 | 33 | 3 | 34 | 2 / 1 / 0 / 0 / 0 / 0 | 1 / 0 | 0 | C 6, E 1, M 1, S 1 |
| V08 | N3 | 90 | 36 | 10 | 44 | 1 / 2 / 0 / 5 / 0 / 2 | 2 / 0 | 0 | C 1, D 1, E 12 |
| V09 | N4 | 33 | 24 | 4 | 5 | 3 / 0 / 1 / 0 / 0 / 0 | – | 0 (+1 achado de modelo) | D 2, E 1, M 1 |
| V10 | N4 | 272 | 41 | 18 | 213 | 3 / 2 / 0 / 2 / 1 / 10 | 0 / 2 | 0 | C 1, D 3, E 1 |
| V11 | N5 | 53 | 32 | 10 | 11 | 5 / 1 / 0 / 0 / 0 / 4 | 0 / 1 | 0 | – |
| V12 | N5 | 260 | 32 | 2 | 226 | 0 / 2 / 0 / 0 / 0 / 0 | 2 / 0 | 0 | C 16, E 1 |
| **Total** | | **1312** | **518** | **131** | **663** | **59 / 15 / 1 / 19 / 14 / 23** | **10 / 5** | **0** (+1 achado de modelo) | |

¹ S: solver, tolerância da iteração não linear (classe nova da seção 9 da matriz; decisão D3 do autor, 13/10/2026): erro que cai com `snes_rtol` e `snes_atol` do Newton, sem mudar a física, e que não cai com dx, dt ou τ. Uma reprovação S ou D não reprova o teste para a regra 2.7.  
² Sem classe: reprovações que o teste não classifica em D, S, M, C ou E (desvio de especificação, H3, ponte de banco, ferramenta); o grupo de cada uma está na coluna `classe_falha` da tabela mestra.  
³ Evidência de cada reprovação S (campo `evidencia_S` da tabela mestra): demonstrada pelo patch P3 ou por auditoria ou estudo que mostrou o erro cair com a tolerância do Newton; atribuída, quando a causa está documentada mas não houve repetição com a tolerância apertada. A origem de cada uma está na coluna `origem_solver` (lista explícita `ORIGEM_SOLVER` deste script).  
⁴ Reprovações de classe M de código ou modelo, as únicas que acionam a regra 2.7 (decisão D3). O achado de modelo β_f do V09 continua M, mas é achado de modelo (hipótese H3), não defeito de implementação, e não aciona a regra.

## 2. Auditorias

| Teste | Rodadas | Vereditos em ordem | Auditoria vinculante (a última que cobre o teste) | Veredito vinculante | LEIAME alterado depois dela⁵ |
|---|---|---|---|---|---|
| V01 | 3 | r1 issues → r2 confirmado → r3 confirmado | `V01_ancoras/resultados/auditoria_r3.md` | confirmado | sim (2026-10-13T17:31:28) |
| V02 | 2 | r1 issues → r2 confirmado com ressalvas menores | `V02_tracador/resultados/auditoria_r2.md` | confirmado com ressalvas menores | sim (2026-10-13T17:40:55) |
| V03 | 2 | r1 issues → r2 confirmado | `V03_damkohler/resultados/auditoria_r2.md` | confirmado | sim (2026-10-13T17:32:05) |
| V04 | 1 | r1 confirmado | `V04_filtracao/resultados/auditoria_r1.md` | confirmado | sim (2026-10-13T17:32:23) |
| V05 | 3 | r1 issues → r2 issues → r3 confirmado | `V05_redissolucao/resultados/auditoria_r3.md` | confirmado | sim (2026-10-13T17:33:59) |
| V06 | 6 | r1 issues → r2 confirmado → r3 issues → r4 issues → r5 issues → r6 issues | `V06_dissolucao_mineral/resultados/auditoria_r6.md` | issues | sim (2026-10-13T17:34:28) |
| V07 | 6 | r1 issues → r2 issues → r3 issues → r4 confirmado → r5 issues → r6 confirmado | `V07_celula0D/resultados/auditoria_r6.md` | confirmado | sim (2026-10-13T17:35:11) |
| V08 | 3 | r1 issues → r2 issues → r3 confirmado | `V08_cimento_secagem/resultados/auditoria_r3.md` | confirmado | sim (2026-10-13T17:33:35) |
| V09 | 2 | r1 issues → r2 confirmado com ressalvas menores | `V09_frente_seca_residual/resultados/auditoria_r2.md` | confirmado com ressalvas menores | sim (2026-10-13T17:35:32) |
| V10 | 5 | r1 issues → r2 issues → r3 issues → r4 issues → r5 confirmado | `V10_deposito_sal/resultados/auditoria_r5.md` | confirmado | sim (2026-10-13T17:33:16) |
| V11 | 2 | r1 issues → r2 confirmado | `V11_captura_amplificada/resultados/auditoria_r2.md` | confirmado | sim (2026-10-13T17:35:50) |
| V12 | 5 | r1 issues → r2 confirmado → r3 confirmado → r5* issues → r6* confirmado | `V07_celula0D/resultados/auditoria_r6.md` | confirmado | sim (2026-10-13T17:36:19) |

\* Auditoria conjunta guardada na pasta de outro teste (`V07_celula0D/resultados/auditoria_r5.md` e `auditoria_r6.md` cobrem V07 e V12).  
⁵ Data de modificação do `LEIAME.md` posterior à da auditoria vinculante (texto revisado e ainda não auditado; desde 13/10/2026 isso inclui as revisões "Decisões do autor", que não foram reauditadas). Um veredito "confirmado" confirma o relatório do executor (números, mapeamentos e classes); não significa que o teste foi aprovado.

## 3. Linhas reclassificadas pelas decisões do autor (13/10/2026)

Gerada do campo `decisao` dos `veredito.json`. Nenhum valor mudou; só a classe (D3) ou, no caso do pH (D1), a condição de critério de aprovação. A classe e o `passou` anteriores ficam no campo `decisao` do `veredito.json` e na coluna `decisao_autor` da tabela mestra; as colunas `classe_bruta` e `passou_bruto` já trazem o valor depois da decisão.

| Teste | Métrica | Conjunto | Antes | Depois | Evidência | Fonte |
|---|---|---|---|---|---|---|
| V01 | `dpH_max_caminho` |  | none [ferramenta], passou false | registrado (informativo) | – | D1: o pH nao entra em nenhuma equacao do saltfines; densidade, a_w, CO2, omega e m_sat concordam a 1e-5 (V01 LEIAME, secao 8) |
| V02 | `balancos_a_Y` |  | M [escada], passou false | S [escada] (reprovada) | demonstrada | auditoria r1 repetiu N = 200 com tolerancias mais estritas: salt_err_in 2,3e-16 (V02 LEIAME 6.5) |
| V02 | `E_ref_a_C` |  | M [escada], passou false | S [escada] (reprovada) | demonstrada | diagnostico_newton.py (iteracoes por celula virgem) e auditoria r1 (rtol 1e-13, atol 1e-15, max_it 60: E_ref cai a 2,27e-13); V02 LEIAME 6.5 |
| V02 | `balancos_a_C` |  | M [escada], passou false | S [escada] (reprovada) | demonstrada | mesma rodada e mesmo balanco de sal de balancos_a_Y (auditoria r1; V02 LEIAME 6.5) |
| V02 | `n_cuts_a_C` |  | M [escada], passou false | S [escada] (reprovada) | demonstrada | diagnostico_newton.py (29 iteracoes com Cr = 1; ~51 previstas com Cr = 2 contra snes_max_it = 40) e auditoria r2 (tentativa com Cr = 2: 40 iteracoes, SNES_DIVERGED_MAX_IT); V02 LEIAME 6.5 |
| V02 | `balancos_b` |  | M [escada], passou false | S [escada] (reprovada) | atribuida | mesma assinatura de balancos_a_Y, hipotese nao medida no grupo b (V02 LEIAME 6.5) |
| V04 | `fines_err_in` |  | M, passou false | S (reprovada) | atribuida | desvio reproduzido a 6,0e-14 pelo residuo de Newton acumulado (fines_err_in_menos_residuo_Newton); sem repeticao com a tolerancia apertada (V04 LEIAME 9.3) |
| V05 | `salt_err_in_max` |  | none, passou false | S (reprovada) | demonstrada | auditoria r3, secao 7: com setTolerances(1e-14, 1e-15) o salt_err_in cai de 1,5e-11 a 2,1e-16 |
| V07 | `salt_err (Model.balance_errors, global) maximo` |  | D [solver], passou false | S [solver] (reprovada) | demonstrada | patch P3: com snes_rtol 1e-12 e snes_atol 1e-13 o maximo nas 108 rodadas cai a 2,69e-13; identidade do balanco por passo a 1,6e-15 (V07 LEIAME 6.6) |
| V07 | `salt_err: rodadas com \|sal da celula/sal inicial - 1\| > 1e-12 no pa…` |  | D [solver], passou null | S [solver] | demonstrada | patch P3 (V07 LEIAME 6.6): o erro cai com a tolerancia do Newton e nao com dt |
| V08 | `orcamento_finos_dominio_menos_1_max` |  | none, passou false | S (reprovada) | demonstrada | estudo de tolerancia do Newton (resultados/orcamento_tolerancia.json): o orcamento cai de 3,8e-10 a 1,7e-11 com (rtol 1e-10, atol 1e-12); V08 LEIAME 7.2 |
| V08 | `orcamento_finos_celula0_menos_1_max` |  | none, passou false | S (reprovada) | demonstrada | estudo de tolerancia do Newton (resultados/orcamento_tolerancia.json): o orcamento da celula 0 cai de 4,0e-10 a 1,7e-11 com (rtol 1e-10, atol 1e-12); V08 LEIAME 7.2 |
| V09 | `ACHADO: beta_f, S2 (c_w fisico, c_g 0,0263), tau 0,2, malha mais fina` | S2 | M, passou false | M (reprovada) | – | achado de modelo (hipotese H3, sal fantasma e defeito de agua), nao defeito de implementacao; a regra 2.7 trata dos testes que verificam o codigo (V09 LEIAME 6.4) |
| V10 | `salt_err_max` |  | M [solver], passou false | S [solver] (reprovada) | atribuida | tolerancia de parada do Newton por analogia com V07; V10 nao repetiu rodadas com o Newton apertado (V10 LEIAME 6.6) |
| V10 | `salt_err_max_L100` |  | M [solver], passou false | S [solver] (reprovada) | atribuida | tolerancia de parada do Newton por analogia com V07; V10 nao repetiu rodadas com o Newton apertado (V10 LEIAME 6.6) |
| V11 | `orcamento_finos_P0_1e-5` |  | M [codigo], passou false | S [codigo] (reprovada) | atribuida | desvio reproduzido a 1,1e-14 pelo residuo de Newton acumulado (orcamento_finos_menos_residuo_de_Newton); sem repeticao com a tolerancia apertada (V11 LEIAME 6.1; V04 achado 3) |
| V12 | `salt_err_max_todas` |  | D [solver], passou false | S [solver] (reprovada) | demonstrada | patch P3: com snes_rtol = snes_atol = 1e-12 as rodadas acima passam (salt_err_max_Newton_apertado 9,4e-15; V12 LEIAME 6.7) |
| V12 | `fines_err_max_todas` |  | D [solver], passou false | S [solver] (reprovada) | demonstrada | patch P3: com snes_rtol = snes_atol = 1e-12 a rodada acima passa (fines_err_max_Newton_apertado 1,2e-15; V12 LEIAME 6.7) |

