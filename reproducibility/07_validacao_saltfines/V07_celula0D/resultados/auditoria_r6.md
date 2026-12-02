# V07 + V12: auditoria adversarial, rodada 6 (resposta à auditoria r5; patch P3 e classe do piso de salt_err)

Data: 2026-10-09. Objeto: a revisão 6 do V07 e a revisão "r5" do V12, que respondem à auditoria r5 (`auditoria_r5.md`) só com texto e notas. O problema material da r5 era de classe e de escada: o rótulo D [solver] e o levantamento da suspensão da regra 2.7 apareciam como consequência da matriz. Arquivos examinados:
- V07: `LEIAME.tpl`, `LEIAME.md`, `compara.py`, `monta_leiame.py`, `resultados/veredito.json` (70 linhas), `resultados/tabelas_leiame.md`, `figuras/fig7_solver_tight.png`, `resultados/series/` e `resultados/solver_tight/` (L9 a L13, `replay_veredito.json`, `resumo.json`);
- V12: `LEIAME.tpl`, `LEIAME.md`, `compara.py`, `resultados/veredito.json` (260 linhas), `veredito.md`, `rodadas.csv` e `resultados/solver_tight/` (L9 a L13);
- `../00_mapas/MATRIZ_VALIDACAO.md` (seções 2.6 e 2.7, bloco V07), `../00_mapas/DECISAO_AUTOR_gamma_diss.md`, o pacote (`co2-injection/participants/fabio_martins/saltfines/`) e os LEIAME de V09 e V10 (só leitura).

Os scripts e as saídas desta auditoria estão em `resultados/auditoria_r6_scripts/`. Nenhum deles importa `tight_solver`, `tight_build`, `newton_counter`, `analisa_*.py` nem `metricas.py`.
- `a6_run.py`, lançado por `lanca.sh` e com saída em `a6_rodadas.jsonl`: 6 rodadas Firedrake novas da pior rodada (`S0_cgS_omr_cwdecl_tau0.2_d0`), 3 de cada vez, com `OMP_NUM_THREADS=1` e cerca de 42 s cada. A tolerância é trocada por `snes.setTolerances` depois da construção do `Model`, sem o P3. Por passo, o script registra a norma final do SNES (`getFunctionNorm`), as iterações e o `salt_err` de `Model.balance_errors()`. Esse caminho é diferente do monitor usado na r5. As séries foram gravadas só num diretório temporário.
- `a6_arquivos.py`: máximos por nível e pela composição L12/L12b, recalculados dos arquivos gravados.
- `a6_fisica.py`: séries de L12 contra as séries armazenadas, nas rodadas com a mesma grade (t, dt).
- `a6_regen.sh`: regenera V07 e V12 numa **cópia** em rascunho (`compara.py` com `TESTE` apontado para a cópia, mais `monta_leiame.py`) e compara o resultado com os arquivos reais.

**Veredito: confirmed.** O problema material da r5 está corrigido. O levantamento da suspensão e o rótulo D [solver] aparecem agora como propostas do executor, pendentes do autor, no texto, num desvio novo (V07 seção 8, desvio 12; V12 seção 8, item 15) e nas notas do `veredito.json`. A mudança é só de texto e de notas: nenhum dado, série, valor, passou/falhou ou contagem mudou. A regeneração numa cópia reproduz os arquivos gravados. Reproduzi a evidência de que o salt_err escala com o `snes_rtol` e a ampliei com uma varredura de rtol a atol fixo, que o executor e a r5 não tinham. Também medi de novo, por um caminho próprio, os números do atol que o executor declarou não ter refeito. Restam observações menores (seção 5). A principal delas: a escada ainda depende de uma leitura da regra 2.7 ("falha D não reprova V07") que também precisa ser ratificada.

**Incidente desta auditoria (declarado).** Às 17:01:34 rodei por engano `monta_leiame.py --help` na pasta real do V07. O script ignora argumentos e regenerou `V07_celula0D/LEIAME.md`. O arquivo é função determinística de `LEIAME.tpl`, `resultados/veredito.json` e `resultados/tabelas_leiame.md`, e nenhum dos três mudou depois que o executor o gerou (16:58:56). O tamanho ficou igual (171 232 bytes). A regeneração feita na cópia (`a6_regen.sh`) dá um arquivo idêntico, byte a byte, ao que está na pasta. O conteúdo não mudou; só a data de modificação passou a 17:01:34. Nenhum outro arquivo fora de `auditoria_r6*` foi tocado (`find -newermt 17:01:40` vazio antes de gravar esta auditoria).

## 1. A revisão é só texto

| Verificação | Resultado |
|---|---|
| Pacote | Nenhum arquivo de `co2-injection/.../saltfines/` modificado depois de 2026-09-19. |
| Dados gravados | Nada em `V07/resultados/series/`, `V07/resultados/solver_tight/`, `V12/resultados/saltfines/` e `V12/resultados/solver_tight/` é posterior a 16:40. `harness_saltfines.py` (16:34:45) e `comum/vcomum.py` (11:40) são anteriores ao fim da r5 (16:54), que já os examinou. |
| Arquivos alterados depois da r5 | Só V07 (`compara.py`, `LEIAME.tpl`, `LEIAME.md`, `figuras/fig1` a `fig7`, `resultados/veredito.json`, `tabelas_leiame.md`, `comparacao_*.json/csv`, `saltfines_metricas.*`) e V12 (`compara.py`, `LEIAME.tpl`, `LEIAME.md`, `figuras/*`, `resultados/*.csv`, `metricas.json`, `veredito.json/md`, `tabelas_leiame.md`). São as saídas de `compara.py` e de `monta_leiame.py`. Nada em V06, V08, V09 ou V10. |
| Regeneração na cópia, V07 | Os 70 registros do `veredito.json` são iguais, campo a campo, exceto `data` e a nota de uma linha (`G_99: variacao relativa tau = 0.2 contra 0.003 ...`). Nessa nota a lista das 12 combinações sai em outra ordem: é a iteração de um `set` de strings, que muda a cada processo (ver 5.7). `comparacao_onset_eps.json`, `comparacao_ordem_dt.json` e `saltfines_metricas.json` diferem só em `meta.data`, `meta.script` e `meta.teste`. As sete figuras são idênticas byte a byte. O `LEIAME.md` gerado é idêntico ao da pasta. |
| Regeneração na cópia, V12 | Os 260 registros são iguais, exceto `data`. O `LEIAME.md` é idêntico byte a byte e o `veredito.md` também, fora das datas. |
| Afirmação do executor ("só as notas e uma reordenação mudaram") | Compatível. Não existe cópia do `veredito.json` anterior para comparar. Os valores, passou/falhou e classes das linhas de sal batem com os que a r5 registrou (seção 2), e a única diferença não determinística é a da nota do G_99. |

## 2. Números-chave recalculados

| Afirmação | Recalculado (arquivos ou rodadas novas) | Confere |
|---|---|---|
| V07, salt_err máximo com o padrão: 4,04·10⁻¹⁰ (`S0_cgS_omr_cwdecl_tau0.2_d0`); 8,11·10⁻¹¹ com τ ≤ 0,05 | 4,0416982163777505·10⁻¹⁰; 8,1134·10⁻¹¹ (`series/`, 108 rodadas) | sim |
| Pior rodada por nível: L9 4,04e-10, L10 2,87e-11, L11 2,59e-12, L12 2,09e-13, L12b 1,51e-12, L13 1,69e-13 | idênticos, nos arquivos de `solver_tight/` e, para L9 e L11, na minha rodada nova (bit a bit: 4,0416982163777505e-10 e 2,5933433087543475e-12) | sim |
| 108 rodadas com o Newton apertado (107 em L12, 1 em L12b): máximo 2,69·10⁻¹³; L12b nas 108: 1,51·10⁻¹² | 2,694385415157631·10⁻¹³ (`S1co2_cg0_om0_cwdecl_tau0.2_d0`; a rodada em L12b é `S1co2_cg0_om0_cwaq_tau0.003_d0`); 1,5107591289289086·10⁻¹²; 0 rodadas acima de 10⁻¹² | sim |
| Deriva por passo (padrão): 2,9 % dos passos com ‖F‖ > atol carregam 96,5 % da deriva positiva | 2,92 % (45 de 1540 passos); 96,55 %; deriva positiva 4,0419·10⁻¹⁰ contra −1,56·10⁻¹⁴ negativa; correlação \|deriva\| × ‖F‖ final de 0,945 (o LEIAME diz 0,95) | sim |
| Passos com ‖F‖ ≤ atol: deriva de até 7,2·10⁻¹³ (passo 1207, ‖F‖ 9,4·10⁻¹²), 89 passos acima de 10⁻¹⁴, soma 1,39·10⁻¹¹ (3,4 %) | 7,189·10⁻¹³ no passo 1208 (contagem a partir de 1; é o 1207 da r5, que conta de 0), ‖F‖ 9,416·10⁻¹²; 89 passos; 1,3938·10⁻¹¹ = 3,45 % de 4,0417·10⁻¹⁰ | sim; o executor declarou não ter medido isso, e agora está medido de forma independente |
| A parcela do atol coincide com a rodada (rtol 10⁻¹², atol 10⁻¹¹) = 1,39·10⁻¹¹ | rodada nova (10⁻¹¹, 10⁻¹¹): 1,3941877398600472·10⁻¹¹, bit a bit igual ao (10⁻¹², 10⁻¹¹) da r5; nela nenhum passo termina com ‖F‖ > atol e a deriva inteira é a soma dos passos abaixo do atol | sim |
| Física inalterada nas 76 rodadas com a mesma sequência de passos | 76 rodadas com a mesma grade (t, dt). O maior desvio de coluna, relativo ao máximo da coluna, é 6,1·10⁻¹⁰ (cry); C, S_l, z, φ e w_liq ficam ≤ 4,6·10⁻¹¹ | sim |
| V12: 4 rodadas acima de 10⁻¹² com o padrão (salt 1,22e-12, 2,11e-12, 1,41e-12; fines 1,02e-12); em L12b no máximo 9,43·10⁻¹⁵ (salt) e 1,22·10⁻¹⁵ (fines) | `rodadas.csv`: 3 em salt_err e 1 em fines_err, com os mesmos valores; L12b das 8 repetidas: 9,431677461815406·10⁻¹⁵ e 1,2212453270876716·10⁻¹⁵ | sim |
| V12: skin_k e k_glob mudam ≤ 1,8·10⁻¹⁰ e 2,7·10⁻¹¹ (L12b contra L9) | 1,78·10⁻¹⁰ (`A_so_cs_N2000`) e 2,74·10⁻¹¹, em todas as amostras | sim |
| Contagens: V07 70 = 33 + 3 + 34; V12 260 = 32 + 2 + 226 | idem; as falhas são as linhas 0, 2 e 14 do V07 (classe D) e 251 e 252 do V12 (classe D) | sim |

## 3. O salt_err escala com o `snes_rtol`: evidência nova, a atol fixo

Os pares desacoplados da r5 mostravam a troca de regime: no padrão manda o rtol; com o rtol apertado, o atol. Ainda faltava uma varredura do rtol **com o atol fixo abaixo do regime de rtol**, que mostrasse a lei de escala. Rodei a pior rodada com atol = 10⁻¹³ e rtol de 10⁻⁹ a 10⁻¹²:

| rtol | atol | salt_err | salt_err/rtol | fonte |
|---|---|---|---|---|
| 1e-9 | 1e-13 | 3,965·10⁻¹⁰ | 0,40 | r5 |
| 3e-10 | 1e-13 | 9,976·10⁻¹¹ | 0,33 | r6 |
| 1e-10 | 1e-13 | 2,793·10⁻¹¹ | 0,28 | r6 |
| 1e-11 | 1e-13 | 2,593·10⁻¹² | 0,26 | r6 (= L11, bit a bit) |
| 1e-12 | 1e-13 | 2,088·10⁻¹³ | 0,21 | r5 (= L12, bit a bit) |

A inclinação log-log é 1,09, e as inclinações locais ficam entre 1,03 e 1,16. **O salt_err é proporcional ao rtol** (salt_err ≈ 0,2 a 0,4·rtol nesta rodada) quando o atol não limita, e nas três rodadas novas desta tabela 93 % a 99,8 % da deriva positiva está nos passos com ‖F‖ > atol. Com o atol do padrão (10⁻¹¹) a mesma varredura satura no piso do atol: 4,04·10⁻¹⁰ (rtol 10⁻⁹), 3,56·10⁻¹¹ (10⁻¹⁰), 1,394·10⁻¹¹ (10⁻¹¹) e 1,394·10⁻¹¹ (10⁻¹², r5, bit a bit igual). Isso confirma as duas leituras do LEIAME (seção 6.6): "com o padrão quem manda é o rtol" e "com o rtol apertado quem manda é o atol", com o salt_err entre 1,4 e 2,1 vezes o atol. A afirmação de que a queda é "de uma ordem por década de rtol" vale também a atol fixo, e não só na escada acoplada L9 a L11. O LEIAME pode citar esta varredura, se quiser.

## 4. Classe e escada (o problema material da r5)

| Pedido da r5 | Situação |
|---|---|
| Apresentar o levantamento como proposta pendente do autor (V07: cabeçalho, seção 7 "Escada", seção 12; V12: seção 7 "Escada", seção 10) | Feito. V07: cabeçalho, 6.1, 6.6 (conclusão), 7 ("Código" e "Escada"), 10 e a história da revisão 5, marcada como superada. V12: cabeçalho, 6.7, 7 (contagem, falhas e "Escada"), 9 (item 7), 10 e a história da r4. O texto diz que a suspensão não está levantada e que as conclusões de sal valem condicionalmente até a decisão. |
| Retirar ou atribuir ao executor "só uma reprovação de classe M reprova V07" | Feito: a frase saiu e a leitura é atribuída ao executor nas duas "Escada". |
| Desvio novo na seção 8 do V07 | Desvio 12, com as três alternativas: manter M [solver] com a causa demonstrada, criar uma classe para a tolerância da iteração não linear, ou mudar o padrão do pacote. No V12, o item 15 da seção 8 remete a ele. |
| Ressalva nas notas do `veredito.json` (V07: salt_err e horizonte literal; V12: `salt_err_max_todas` e `fines_err_max_todas`) | Feito nas quatro linhas (conferido no JSON e nas tabelas regeneradas). |

O campo `classe` dessas linhas continua D, como "marcação provisória". A r5 pediu a ressalva na nota e não a troca do campo, de modo que isso cumpre o pedido. Conferi contra a matriz:
- O bloco V07 atribui M à falha do salt_err ("Código (classe M se falhar)").
- A seção 2.6 define D pela queda com dx, dt ou τ, e o salt_err não cai com dt (2,76, 2,84 e 2,88·10⁻¹⁰ com dt0, dt0/2 e dt0/4 na nota da linha 24).
- A regra 2.7 não depende de classe ("V07 reprovado").
- Não há decisão do autor sobre este ponto em `00_mapas/`.

O texto atual é compatível com esses quatro fatos.

## 5. Observações menores

1. **A ratificação pedida ao autor não cobre tudo o que a escada exige.** A regra 2.7 diz "V07 reprovado", sem classe. O mesmo cabeçalho "Código (classe M se falhar)" do bloco V07 cobre também o critério do início, `d_fstar_code ≤ |df_V/dt|·dt`. Essa falha (linhas 0 e 2) está rotulada D desde a r2, sem desvio registrado na seção 8. Diferentemente do salt_err, esse D cabe na definição da 2.6: o excesso cai com dt (6,74·10⁻², 3,73·10⁻² e 1,97·10⁻² em dt0, dt0/2 e dt0/4), e as auditorias r2 a r4 o aceitaram. Mesmo que o autor ratifique o D [solver], V07 continua com duas linhas que falham. A consequência (a) da "Escada" ("se o autor ratificar, as conclusões de sal ... deixam de estar condicionadas") e a frase "rotular a linha D [solver] e, com isso, levantar a suspensão" dependem ainda da leitura de que falhas D não reprovam V07. A própria revisão atribui essa leitura ao executor. Sugestão: no desvio 12, pedir ao autor que ratifique as duas coisas (o rótulo D [solver] e a leitura "falhas D não tornam V07 reprovado para a regra 2.7"), e registrar que o rótulo D do início também substitui o M pré-atribuído pela matriz, embora cumpra a definição da 2.6. A frase da seção 7 "sob a atribuição da matriz, a falha do salt_err ... continua sendo M" fica mais exata como "sob a atribuição da matriz, as falhas de código (início como escrito e salt_err) seriam M; o início é D pela 2.6".
2. **Três formulações do estado da escada.** Cabeçalho, seção 7 e seção 10 do V07 dizem que a suspensão não está levantada e que as conclusões de sal valem condicionalmente. A seção 6.6 diz que "a suspensão ... deve ser lida como **condicional**". A nota da linha 14 do `veredito.json` diz que "a suspensão da regra 2.7 (V09, V10, V12) vale condicionalmente". As duas últimas admitem a leitura de que a suspensão só vale se o autor recusar, ou seja, de que já estaria levantada na prática. Como o relatório final lerá as notas do `veredito.json`, convém uniformizar na formulação da seção 7: "a suspensão não está levantada; as conclusões de sal valem condicionalmente".
3. **Campo `classe` = D contra a matriz (M).** O campo cumpre o pedido da r5 e as notas dizem tudo. Mesmo assim, a tabela do LEIAME mostra "D [solver]" na coluna Classe, e quem ler só o campo verá V07 sem falha M. A ordem conservadora seria a inversa: campo M (o que a matriz atribui) e "D [solver] proposto" na nota, trocando para D se o autor ratificar. Não é exigência. Se o campo ficar como está, o relatório final deve ler a classe dessas linhas da nota, e não do campo.
4. **V12, seção 8: numeração repetida.** Os itens aparecem como 14 (P3), 15 (classe, r5), 14 (rodadas da r2) e 15 (rodadas da r3). As referências "item 15 da seção 8" (V12, seção 9, item 7) ficam ambíguas. Basta renumerar.
5. **V12, seção 9, item 7: recomendação diferente da do V07.** O item recomenda "usar rtol = atol = 10⁻¹² nas verificações de conservação". O achado 9(b) do V07 diz `snes_rtol = 1e-12` com `snes_atol` entre 10⁻¹³ e 10⁻¹², e que 10⁻¹² deixa o pior caso do V07 em 1,51·10⁻¹², acima do critério. O próprio item 7 acrescenta logo depois que nenhum par serve aos dois testes. Convém remeter ao achado 9 do V07 em vez de repetir uma recomendação mais estreita.
6. **Item aberto do executor sobre os números do atol.** O executor disse que não refez a medida (7,2·10⁻¹³ por passo, 89 passos, 1,39·10⁻¹¹). Ela está refeita aqui por outro caminho (seção 2) e confere. O passo é o 1207 contando de 0 e o 1208 contando de 1. O LEIAME pode citar `auditoria_r6_scripts/a6_rodadas.jsonl` e indicar a convenção.
7. **Nota não determinística.** A nota da linha `G_99: variacao relativa tau = 0.2 contra 0.003 ...` (V07 `compara.py`) lista as combinações na ordem de iteração de um `set`, que muda entre execuções (hash aleatório de strings). Duas regenerações sem nenhuma mudança de dado dão `veredito.json` diferentes. Ordenar a lista (`sorted(...)`) torna a comparação entre revisões trivial.
8. **Figura 7.** Os rótulos dos ticks do eixo x mostram só o rtol, e os pares (rtol, atol) estão no texto sob o eixo. A história da revisão 6 diz que "o eixo x passa a mostrar o par": é exato para o texto do eixo, não para os ticks. Aceitável.
9. **Fora do escopo, mas afeta a escada.** O V10 continua desatualizado, como o executor declara: o LEIAME diz "V07 tem falhas de classe M em `salt_err` ... e no início da cristalização". O LEIAME do V09 (2026-10-07) não menciona V07 nem a condicionalidade da regra 2.7. Até a revisão desses dois, o conjunto V07/V09/V10/V12 não é uniforme quanto ao estado da escada.

## 6. Conclusão

A revisão 6 do V07 e a "r5" do V12 corrigem o problema material da r5 sem tocar em números. O levantamento da suspensão da regra 2.7 e o rótulo D [solver] são apresentados como propostas pendentes do autor. A matriz atribui M a essa falha, o pacote como distribuído continua reprovando salt_err ≤ 10⁻¹², e a suspensão não está levantada. O desvio novo e as notas do `veredito.json` registram isso. O patch é só de texto: pacote, séries e saídas do `solver_tight/` estão intactos, e a regeneração numa cópia reproduz `veredito.json`, `LEIAME.md` e as figuras dos dois testes.

A evidência técnica fica mais forte do que estava:
- Com o atol fixo em 10⁻¹³, o salt_err da pior rodada é proporcional ao `snes_rtol`, com inclinação 1,09 de 10⁻⁹ a 10⁻¹².
- Com o atol do padrão, a varredura satura em 1,39·10⁻¹¹, o piso do atol.
- A atribuição da deriva (96,5 % nos 2,9 % de passos com ‖F‖ > atol; 7,2·10⁻¹³ no máximo e 1,39·10⁻¹¹ no total nos passos abaixo do atol) foi medida de novo, de forma independente.
- A física não muda além de 6·10⁻¹⁰ (V07) e 1,8·10⁻¹⁰ (V12).

As observações menores não mudam nenhum número nem nenhum passou/falhou. A mais importante é a 5.1: completar o pedido de ratificação ao autor com a leitura de que falhas D não reprovam V07. Sem ela, ratificar o D [solver] sozinho não basta, pela letra da regra 2.7, para levantar a suspensão.
