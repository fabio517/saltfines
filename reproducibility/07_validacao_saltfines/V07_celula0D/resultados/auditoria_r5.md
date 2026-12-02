# V07 + V12: auditoria adversarial, rodada 5 (origem do piso de salt_err; patch P3)

Data: 2026-10-09. Objeto: a revisão 5 do V07 e a revisão "r4" do V12, que atribuem o piso de salt_err (e, no V12, de fines_err) à tolerância do Newton do pacote. Arquivos examinados:
- `../harness_saltfines.py` (P3: `tight_solver`, `solver_tolerances`, `newton_counter`, `tight_build`) e `../selftest_harness.py` (bloco [6]);
- V07: `roda_solver_tight.py`, `criterio_parada.py`, `piso_residuo.py`, `replay_veredito_tight.py`, `resultados/solver_tight/` (L9, L10, L11, L12, L12b, L13, `resumo.json`, `criterio_parada.json`, `piso_residuo.json`, `falhas_newton.json`, `replay_veredito.json`), `resultados/veredito.json` (70 linhas), `LEIAME.md`, `LEIAME.tpl` e `figuras/fig7_solver_tight.png`;
- V12: `roda_solver_tight.py`, `resultados/solver_tight/` e `resultados/veredito.json` (260 linhas), `LEIAME.md`;
- `../00_mapas/MATRIZ_VALIDACAO.md` (seções 2.6 e 2.7, blocos V07 e V12) e `co2-injection/participants/fabio_martins/saltfines/model.py`.

Scripts e saídas desta auditoria estão em `resultados/auditoria_r5_scripts/`. Nenhum deles importa `tight_solver`, `tight_build`, `newton_counter`, `compara.py`, `metricas.py` nem os `analisa_*.py` do executor.
- `indep_v07.py` e `indep_v12.py`: trocam a tolerância **por um caminho diferente do P3**. Constroem o `Model` com o padrão do pacote e chamam `m.solver.snes.setTolerances(rtol, atol)` depois. Gravam só num diretório temporário; nada vai para `series/`, `saltfines/` ou `solver_tight/`.
- `drift_v07.py`: deriva de sal por passo tirada de `Model.balance_errors()` (diferença entre passos consecutivos), sem a identidade do resíduo, cruzada com a norma final do SNES (monitor).
- `a5_arquivos.py` → `a5_arquivos.out`: rechecagem dos arquivos gravados (níveis, reprodução L9, máximos, sequências de passos, séries alinhadas, custo, V12).
- `a5_rodadas.jsonl`: as 18 rodadas Firedrake desta auditoria (no máximo 3 simultâneas, `OMP_NUM_THREADS=1`).

**Veredito: issues.** A evidência numérica se confirma inteira e de forma independente (seções 1 a 3). O P3 só muda a tolerância. O salt_err do padrão vem do `snes_rtol`. A física não muda além de ~10⁻⁹. Os números devolvidos, o `veredito.json` e as tabelas dos LEIAME batem. Há **um problema material**, que é de classificação e de escada, não de número. A reclassificação M → D contraria o texto explícito da matriz e a definição da classe D da seção 2.6. Mesmo assim, o LEIAME declara levantada a suspensão da regra 2.7, e as rodadas anteriores tinham deixado esse levantamento condicionado à decisão do autor (seção 4). Há ainda uma afirmação quantitativa errada sobre o papel do atol e observações menores (seção 5).

## 1. O patch P3 é só tolerância

| Verificação | Resultado |
|---|---|
| Código do P3 | `tight_solver` troca `saltfines.model.SOLVER_PARAMETERS` por `{**orig, snes_rtol, snes_atol}` e restaura o módulo no `finally`. O `Model` lê esse dicionário só em `model.py:100` (`NonlinearVariationalSolver(..., solver_parameters=dict(SOLVER_PARAMETERS))`). Equações, fechamentos, controlador de passo (`_CRESCIMENTO`, `_CORTE`) e `snes_stol = 0` ficam intactos. `tight_build` só embrulha `build_model`. `newton_counter` só envolve `m.solver.solve` e monta formas (`fd.assemble(F)`, diagnósticos), sem escrever no estado. |
| Caminho independente (`setTolerances` depois da construção, sem P3) | Pior rodada do V07 (`S0_cgS_omr_cwdecl_tau0.2_d0`) nos 6 níveis: 4,0416982163777505·10⁻¹⁰, 2,866988096705315·10⁻¹¹, 2,5933433087543475·10⁻¹², 2,0877324646002504·10⁻¹³, 1,5107591289289086·10⁻¹² e 1,6891653577220208·10⁻¹³. São **bit a bit** os valores de L9 a L13. V12 (`A_S0_N500` em L9 e L12b, `B_so_ceA` e `L_S0_N400` em L12b): salt_err, fines_err, skin_k e k_glob finais também são bit a bit iguais aos gravados. |
| Tolerâncias efetivas | `tol_efetiva_snes` de todos os `*.newton.json` coincide com o nível nominal (6 níveis, 258 arquivos do V07 e 37 do V12). Nas minhas rodadas, `getTolerances()` lido no fim da rodada dá o par pedido, com stol = 0 e max_it = 40. |
| Reprodução do padrão | Nas 14 rodadas de L9, salt_err, passos e cortes são iguais aos de `series/` (diferença 0). O mesmo vale para as 8 do V12. A instrumentação não altera o modelo. |
| Pacote, bateria e dados | Nenhum arquivo de `co2-injection/.../saltfines` é mais novo que 2026-09-18 (só o `GUIA.md` já modificado antes). `series/`, `pqi/`, `saida_phreeqc/`, os `phreeqc_*.json`, `onset_eps/` e `V12/resultados/saltfines/` não têm arquivo posterior a 13:00 de hoje. A revisão foi feita depois das 15:00. |
| Autoteste | `selftest_harness.py` rodado agora: OK em 26 s. O bloco [6] dá tolerâncias 1e-12/1e-12, 117 iterações em 30 solves, identidade 2,4·10⁻¹⁶, e o módulo é restaurado. |

Não há cópia anterior do `harness_saltfines.py` para comparar linha a linha, porque o diretório não está sob controle de versão. A reprodução bit a bit da bateria de 2026-10-07 (L9) e o autoteste mostram que P1, P2 e `run_fixed` se comportam como antes.

## 2. Números-chave recalculados

| Afirmação do executor | Recalculado | Confere |
|---|---|---|
| salt_err máximo do padrão 4,042·10⁻¹⁰ (`S0_cgS_omr_cwdecl_tau0.2_d0`) | 4,0416982·10⁻¹⁰, mesma rodada | sim |
| Pior rodada por nível: 4,04e-10; 2,87e-11; 2,59e-12; 2,09e-13; 1,51e-12; 1,69e-13 | idem, por P3 (arquivos) e por `setTolerances` (rodadas novas) | sim |
| 108 rodadas, 107 em L12 e 1 em L12b: máximo 2,69·10⁻¹³ | 2,694385·10⁻¹³ (`S1co2_cg0_om0_cwdecl_tau0.2_d0`, L12). A rodada substituída (`S1co2_cg0_om0_cwaq_tau0.003_d0`) tem 3,4·10⁻¹⁵ em L12b, de modo que a substituição não decide a aprovação. | sim |
| L12b nas 108: máximo 1,51·10⁻¹² | 1,5107591·10⁻¹² | sim |
| Falha de L12 em `S1co2_cg0_om0_cwaq_tau0.003_d0` em t = 48,6 | reproduzida pelo caminho independente: `RuntimeError` com dt < dt_min em t = 48,5677 | sim |
| atol 1·10⁻¹⁴ não converge no primeiro passo | (rtol 1e-13, atol 1e-14) na pior rodada: falha em t = 0 | sim |
| Identidade dt·Σ(F_Y + F_A + F_Sa) = Δinv + dt·out a 1,6·10⁻¹⁵ | 1,608·10⁻¹⁵ (máximo dos `*.newton.json`). Pelo caminho independente, a soma das derivas tiradas de `balance_errors` dá 4,04169821637775·10⁻¹⁰, igual ao salt_err; a soma dos resíduos gravada é 4,04158·10⁻¹⁰. | sim |
| 2,9 % dos solves param acima do atol (até 1,2·10⁻⁹) e carregam quase toda a deriva positiva | 2,92 % dos passos e ‖F‖ máx. 1,212·10⁻⁹. Esses passos carregam **96,5 %** da deriva positiva (4,042·10⁻¹⁰ positiva contra −1,56·10⁻¹⁴ negativa). | sim, "quase toda" = 96,5 % |
| 76 de 108 com a mesma sequência; cortes 294 → 444; passos 168 188 → 168 215 | idem | sim |
| Física inalterada além de 1,8·10⁻⁹ nas 76 | Teste independente das métricas: nas 76 séries alinhadas (mesmo t, mesmo dt), o desvio máximo de cada coluna, relativo ao máximo da coluna, é ≤ 6,1·10⁻¹⁰ (cry). C, S_l, z, φ e w_liq ficam ≤ 5·10⁻¹¹. | compatível |
| Custo V07: 1,107 → 1,140 iterações/solve (+3,0 %); 1,132 nas 108 | 1,1068 → 1,1401; razão das iterações totais +2,96 %; 1,1323 | sim |
| V12: 4 rodadas acima de 10⁻¹² (A_S0_N500 1,22e-12; A_so_cs_N2000 2,11e-12; L_S0_N400 1,41e-12; fines B_so_ceA 1,02e-12) caem para ~10⁻¹⁵ | entre as 52 gravadas, só essas 4 passam de 10⁻¹². Em L12b: 1,37e-15, 4,09e-15, 2,39e-15 e 6,7e-16. Máximo das 8 em L12b: 9,43e-15 (salt) e 1,22e-15 (fines). | sim |
| V12: skin_k e k_glob mudam ≤ 1,8·10⁻¹⁰ e 2,7·10⁻¹¹ | 1,78·10⁻¹⁰ (A_so_cs_N2000) e 2,74·10⁻¹¹ (relativos) | sim |
| Contagens do veredito: V07 70 = 33 + 3 + 34 (3 falhas D); V12 260 = 32 + 2 + 226 (2 falhas D) | idem. Tabela do V07 regenerada por `vc.tabela_veredito_md('V07')`: as 72 linhas estão no LEIAME. As 260 métricas do V12 estão todas na tabela da seção 7, com passou e classe iguais aos do JSON. | sim |

## 3. O salt_err escala com o rtol (no padrão) e com o atol (abaixo dele)

Nos níveis L9 → L10 → L11, rtol e atol mudam juntos, então essa sequência sozinha não separa os dois. Por isso rodei pares desacoplados na pior rodada:

| rtol | atol | salt_err |
|---|---|---|
| 1e-9 | 1e-11 (padrão) | 4,04·10⁻¹⁰ |
| 1e-9 | 1e-13 | 3,97·10⁻¹⁰ |
| 1e-12 | 1e-9 | 1,03·10⁻⁹ |
| 1e-12 | 1e-11 | 1,39·10⁻¹¹ |
| 1e-12 | 1e-12 | 1,5107591289·10⁻¹² |
| 1e-13 | 1e-12 | 1,5107591289·10⁻¹² (bit a bit igual à linha anterior) |
| 1e-12 | 1e-13 | 2,09·10⁻¹³ |

Leitura:
1. **No padrão, quem manda é o rtol.** Com o atol apertado 100 vezes e o rtol mantido em 10⁻⁹, o salt_err quase não muda (3,97·10⁻¹⁰). A atribuição do executor está demonstrada.
2. **Com o rtol apertado, quem manda é o atol.** Na pior rodada o salt_err fica em cerca de 1,4·atol (1,39·10⁻¹¹ com atol 10⁻¹¹; 1,51·10⁻¹² com 10⁻¹²; e com rtol 10⁻¹³ e atol 10⁻¹² o resultado é idêntico ao de rtol 10⁻¹²). É por isso que L12b não atende 10⁻¹².
3. O LEIAME (seção 6.6) afirma que ‖F‖ ≤ atol "limitaria a deriva a ~10⁻¹⁴ por passo". **Isso está errado por cerca de 70 vezes.** Com o padrão, nos passos com ‖F‖ final ≤ atol a deriva chega a 7,2·10⁻¹³ (passo 1207, ‖F‖ = 9,4·10⁻¹²). Há 89 desses passos com deriva acima de 10⁻¹⁴, e juntos somam 1,39·10⁻¹¹, ou 3,4 % do total. O número coincide com a rodada (rtol 10⁻¹², atol 10⁻¹¹). A conclusão de que o atol não explica os 4·10⁻¹⁰ fica de pé, mas o argumento numérico deve ser trocado por este.

## 4. Problema material: reclassificação M → D e levantamento da suspensão da regra 2.7

**Fatos.**
- O bloco de aceitação do V07 na matriz diz: "Código (classe M se falhar): … |teto − 1| ≤ 1e-9 e salt_err ≤ 1e-12". A matriz pré-atribui classe M à falha do salt_err.
- A seção 2.6 define a classe D como erro que "cai na ordem esperada com dx → dx/2, dt → dt/2 ou τ → τ/2". A nota da própria linha 24 do `veredito.json` do V07 (numeração a partir de 0, como na r4) registra que o salt_err "nao cai com dt (sobrevive ao refino)". A tolerância do Newton não é dx, dt nem τ. Pela letra da 2.6, a linha não é D.
- A regra 2.7 diz apenas "V07 reprovado: as conclusões de sal de V09, V10 e V12 ficam suspensas". A frase do LEIAME (seção 7, "Escada") "Pela regra 2.7 da matriz, só uma reprovação de classe M reprova V07" é uma interpretação que não está no texto da matriz. A auditoria r1 (item 2) e os históricos das rodadas 1 a 3 do próprio LEIAME (linhas 728, 752 e 771) deixaram a suspensão "até decisão do autor". Não há decisão do autor sobre este ponto em `00_mapas/` (o único arquivo de decisão é `DECISAO_AUTOR_gamma_diss.md`).
- O LEIAME reconhece o problema do rótulo (seção 6.6: a classe D "não está prevista na tabela da seção 2.6 … o autor pode preferir rotular de outro modo"). Ainda assim, nas seções 7 e 12 e no cabeçalho, declara em negrito que "a suspensão da regra 2.7 é levantada". O V12 (seção 7, "Escada", e seção 10) repete isso e acrescenta "a regra 2.7 foi levantada na r4". A seção 8 do V07 (desvios em relação à especificação) registra o P3 (desvio 11), mas **não** registra a troca da classe atribuída pela matriz.

**Avaliação.** No mérito técnico o executor tem razão, e eu confirmo. O esquema conserva o sal; a deriva é o resíduo remanescente do Newton; com o Newton convergido o critério de 10⁻¹² é atendido nas 108 rodadas; a física não muda. O fundamento da suspensão, de que a conservação de sal do esquema estaria em dúvida, deixou de existir. O que não se sustenta é apresentar o levantamento como consequência automática da regra 2.7. Ele depende de duas extensões da matriz feitas pelo executor: uma classe "D [solver]" fora da tabela 2.6 e a regra de que "só M reprova". Ele também contradiz a classe M que a matriz atribui explicitamente a essa falha. E o pacote, como distribuído, continua reprovando o critério de código salt_err ≤ 10⁻¹² (linha 14 do veredito: falha). Como isso muda o estado da escada para V09, V10 e V12, o problema é material, embora a correção seja só de texto.

**Correção pedida (sem rodar nada).**
1. No V07 (cabeçalho, seção 7 "Escada", seção 12) e no V12 (seção 7 "Escada" e seção 10), apresentar o levantamento como **proposta tecnicamente fundamentada, pendente de ratificação do autor**. Exemplo: "a causa da reprovação foi demonstrada (tolerância do Newton, não o esquema); o executor propõe levantar a suspensão da regra 2.7; até a decisão do autor, as conclusões de sal de V09, V10 e V12 valem condicionalmente, com o salt_err do esquema ≤ 2,7·10⁻¹³ demonstrado". Retirar "só uma reprovação de classe M reprova V07" ou atribuí-la explicitamente ao executor, não à matriz.
2. Acrescentar à seção 8 do V07 um desvio novo: a matriz atribui classe M à falha do salt_err, e o executor a rotula "D [solver]", rótulo que não cabe na definição da seção 2.6 (o erro não cai com dx, dt ou τ). Indicar as alternativas para o autor (manter "M [solver], causa demonstrada", ou criar uma classe de tolerância da iteração não linear).
3. Pôr a mesma ressalva na nota das linhas `salt_err (Model.balance_errors, global) maximo` (V07) e `salt_err_max_todas` / `fines_err_max_todas` (V12) do `veredito.json`, regenerando as tabelas por `compara.py`.

## 5. Observações menores

1. **Papel do atol (seção 3, item 3).** Trocar "‖F‖ ≤ atol limitaria a deriva a ~10⁻¹⁴ por passo" pelo número medido: até 7,2·10⁻¹³ por passo e 1,4·10⁻¹¹ no total (3,4 %). Acrescentar que, com o rtol apertado, o salt_err da pior rodada fica em ~1,4·atol, o que explica L12b = 1,51·10⁻¹². A frase "queda de cerca de uma ordem por década de rtol" vale para a escada L9 → L11, em que atol e rtol mudam juntos; o par (rtol 10⁻⁹, atol 10⁻¹³) = 3,97·10⁻¹⁰ é a prova direta de que, no padrão, é o rtol. Convém citá-lo, ou dizer que a escada sozinha não separa os dois.
2. **"72,5 % dos solves regidos pelo rtol"** (`criterio_parada.json`) mede só qual dos dois limites é maior. Como a norma final mediana é 5,4·10⁻¹⁵, abaixo dos dois, a maioria desses solves não é "regida" por nenhum. A métrica informativa é a outra: 2,9 % dos passos, com ‖F‖ > atol, carregam 96,5 % da deriva positiva. Sugiro citar esse número.
3. **Figura 7 (esquerda).** O eixo diz "SNES relative tolerance", mas o atol muda junto (1e-11, 1e-12, 1e-13, 1e-13, 1e-13), e L12b não aparece. Pôr o par rtol/atol nos rótulos.
4. **Nível de referência diferente entre V07 e V12.** A linha que passa no V07 usa L12 (atol 10⁻¹³; 107 + 1 rodadas), e a do V12 usa L12b (atol 10⁻¹²) nas 8 rodadas. As duas estão declaradas, mas a recomendação ao autor (achado 9) deveria dizer explicitamente que nenhum par único serve aos dois testes com folga: L12 falha em B_S3, e L12b passa no V12 mas não no V07.
5. **Rótulo de rodada.** O V12 chama de "r4" a revisão que o V07 chama de "revisão 5", e o V12 diz "a regra 2.7 foi levantada na r4". Uniformizar, citando a revisão 5 do V07, e acrescentar a referência a esta auditoria (`auditoria_r5.md`) nos dois históricos ("sem auditoria nova" fica desatualizado). O cabeçalho e a seção 11 do V07 citam as auditorias r1 a r3, mas não a r4.
6. **V10 e V09 desatualizados.** O V10 (LEIAME, seção 8, item 15 da seção 9 e seção 11, e veredito) ainda diz que "V07 tem falhas de classe M em salt_err … e no início da cristalização" e atribui o piso ao "atol 1e-11". As duas coisas agora estão demonstradamente erradas: a causa é o rtol, e o início é D. O executor declarou isso como pendente, e a correção está fora do escopo desta revisão, mas até lá o conjunto V07/V10/V12 é inconsistente sobre o estado da escada.
7. **Replay.** O `replay_veredito.json` registra a classe da linha do salt_err como M → none, porque foi feito antes da reclassificação. Só o passou/falhou é relevante ali; vale uma nota.

## 6. Conclusão

A demonstração é sólida e foi reproduzida por um caminho independente do P3, com resultados bit a bit iguais:
- O P3 só muda a tolerância de parada do Newton.
- No padrão, o salt_err do V07 (4,04·10⁻¹⁰) é o resíduo remanescente do Newton parado em `snes_rtol = 10⁻⁹`: 96,5 % da deriva positiva está nos 2,9 % de passos aceitos pelo critério relativo. O `snes_atol = 10⁻¹¹` contribui com 1,4·10⁻¹¹.
- Com (10⁻¹², 10⁻¹³) as 108 rodadas ficam ≤ 2,7·10⁻¹³, sem mudança física além de ~10⁻⁹ nas 76 rodadas com a mesma sequência de passos.
- No V12, as 4 rodadas acima de 10⁻¹² caem para ~10⁻¹⁵, com skin_k e k_glob estáveis a 1,8·10⁻¹⁰.
- `veredito.json`, as tabelas dos LEIAME e os números devolvidos são consistentes.

O veredito fica em **issues** por um único ponto material. A reclassificação M → D e o levantamento da suspensão da regra 2.7 são apresentados como consequência da matriz, quando a matriz atribui M a essa falha, a definição de D não cobre tolerância de iteração não linear e as rodadas anteriores condicionaram o levantamento à decisão do autor. A correção é de texto: apresentar o levantamento como proposta pendente do autor, registrar o desvio na seção 8 e nas notas do veredito, e corrigir a afirmação sobre o atol.
