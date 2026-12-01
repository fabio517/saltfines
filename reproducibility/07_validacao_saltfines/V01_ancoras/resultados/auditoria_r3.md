# V01 — Auditoria adversarial, rodada 3

Data: 2026-10-09. Objeto: `V01_ancoras/` após a revisão 3, que aplica a decisão do autor `00_mapas/DECISAO_AUTOR_gamma_diss.md` (`compara.py`, `LEIAME.md`, `resultados/conjuntos.json`, `ce_fisico.json`, `mapa_unidades.json`, `ancoras.json`, `veredito.json`, `../comum/vcomum.py`), e o relatório do implementador.
Foco desta rodada: (a) se a decisão do autor foi aplicada corretamente; (b) o c_e físico de S3 e sua base; (c) o rótulo de S3A; (d) se houve regressão para os outros chamadores de `conjuntos()`.

Veredito da auditoria: **confirmed**. As quatro métricas novas, a banda por eixo e o fator 1/γ foram recalculados de forma independente a partir dos `.sel` brutos e concordam com o relatado. A regressão foi verificada contra a cópia anterior à revisão 3 (seção 1). Rodei no PHREEQC a variante fechada que faltava, e ela confirma a banda (seção 3). Restam pontos menores e pendências fora de V01 (seção 7). Este veredito confirma o relatório; ele não aprova V01. A reprovação de `dpH_max_caminho` continua como estava na rodada 2.

Scripts e saídas desta auditoria (fora do projeto):
`/tmp/claude-1001/-home-labmec-Documentos/9eb07181-f416-4057-b498-a6985db7783e/scratchpad/aud3/`

| Arquivo | Conteúdo |
|---|---|
| `recomp3.py`, `recomp3_out.json` | recálculo independente; lê só os `.sel` de V01 e V06 e não importa `compara.py` |
| `fech/fech.pqi`, `fech/fech.sel` | variante fechada a partir da salmoura de formação, rodada nesta auditoria |
| `regr.py`, `regr2.py` | regressão dos resultados contra a cópia anterior |
| `selftest.log` | autoteste de `vcomum` |
| `md5_antes.txt` | md5 dos JSON antes do autoteste |

Não alterei nenhum arquivo de V01, do pacote, da bateria nem dos resultados armazenados. O único arquivo que gravei em V01 é este. O md5 de `veredito.json` antes e depois do autoteste de `vcomum` é `08d8c1e9b87d79e1a1aadc4bd1d1dd10`, inalterado; todos os JSON de `resultados/` ficaram com o mesmo md5.

## 0. Pendências das rodadas anteriores

- **r1, ponto material (piso de tolerância como meia largura).** Foi corrigido na r2 e confirmado na auditoria r2. Nesta rodada, `bandas.json`, `bandas.csv` e os pisos de `mapa_unidades.json` são idênticos aos da r2 (seção 1). O piso novo `c_e_S3` segue a mesma convenção (largura total) e traz `desvio_inf_rel`/`desvio_sup_rel` em `_info`. Continua resolvido.
- **r2.** A rodada 2 não teve ponto material. Dos pontos menores:
  - item 3 (convenção de V_m em S1g) e item 4 (definição do piso) estão declarados em `conjuntos.json` (`S1g.convencao`, `piso_tolerancia_V05_V12_definicao`);
  - item 1 (LEIAME §4, "f\*_V com CO₂: 0,55988"; `ancoras.json` dá 0,5598927) **não foi corrigido**;
  - item 2 (`CO2_kg_por_kg_agua_para_secar` = 430,63, que é 1/w e não (1 − w)/w = 429,63) **não foi corrigido**. A chave segue com esse valor em `mapa_unidades.json:510` e `conjuntos.json:628`.
  - Os dois continuam menores (seção 7, itens 1 e 2).

## 1. Regressão: antes e depois da revisão 3

Referência de comparação: a cópia `scratchpad/v01_bak/`. O md5 do seu `veredito.json`, `04724903928f4bfe41904d93088cbc06`, é o registrado na auditoria r2, logo ela é o estado auditado na r2. Fiz a comparação chave a chave (`regr.py`, `regr2.py`).

- **`veredito.json`.** Passou de 48 para 52 linhas.
  - As 48 métricas anteriores, comparadas pelo nome, são idênticas em todos os campos (valor, referência, tolerância, passou, classe, nota, conjunto, grupo). Só muda o carimbo `data`.
  - As 4 linhas novas são `S3_c_e_fisico`, `S3_c_e_banda`, `S3_fator_desagregacao_1_sobre_gamma` e `S3_vf_v_RH_previsto`. Elas foram inseridas antes de `banda_c_s`, por isso a comparação por índice não serve.
- **`ancoras.json`.** Só ganhou chaves: 48 novas, `v_eq_*` e `v_form_*` (6 casos × 4 variantes de banco e pressão). Nenhuma chave mudou de valor.
- **`mapa_unidades.json`.** Só ganhou as chaves `c_e_S3`, `fator_desagregacao_S3`, `piso_tolerancia_V05_V12.c_e_S3` e `_info.c_e_S3`.
- **`conjuntos.json`.**
  - S0, S1, S1co2, S1g e S2 estão inalterados.
  - Em S3, `gamma_diss` passou de 1,0 para 0,042, `status` passou de `experimental` para `ativo` e `pendencia` foi removida. Ganharam-se os campos descritivos e S3A. `c_e` é o mesmo número, 0,0011719917970174425.
- **Outros arquivos.** `bandas.json`, `caminho_evaporacao.json`, `cli_vs_json.json`, `fstar_refino.json`, `ponte_bateria.json`, `razoes.json` e todos os CSV estão iguais. `ce_fisico.json` é o único arquivo novo. Nenhuma saída do PHREEQC foi regenerada.
- **Diff de `compara.py`.** Contém só `ce_fisico()`, `desagregacao()`, os campos `v_eq_*`/`v_form_*` em `deriva()`, os novos itens do mapa e as 4 métricas. Nenhuma fórmula, referência ou tolerância de métrica anterior mudou.
- **Diff de `vcomum.py`.** `params_conjunto` agora recusa também o status `sensibilidade` sem `experimental_ok=True`, e o autoteste foi atualizado. `conjuntos()` não mudou. Rodei `python -m comum.vcomum` (Firedrake, `OMP_NUM_THREADS=1`): rc 0, "autoteste OK". O ramo `params_conjunto` foi exercitado; o aviso "saltfines indisponível" não apareceu.

### Chamadores de `conjuntos()` / `conjuntos.json`

Busca em todas as pastas V\*:

| Chamador | O que lê | Efeito |
|---|---|---|
| V05 (`casos.py`), V07 (`casos.py`, `compara.py`), V09 (constantes copiadas), V10 | S0, S1, S1co2, S1g, S2 (e `S2.c_w`) | nenhum |
| V08 (`reator.py:84-87`), em execução no fluxo principal | só `S3.overrides.c_e` (numericamente igual); passa `gamma_diss=0.042` explicitamente a `params_conjunto` com outros conjuntos | nenhum |
| V06 | o valor de c_e de S3, como sensibilidade `A_dCa`; não lê γ de S3 | nenhum |
| V12 (`roda_saltfines.py:87-95`) | `S3 = _ov("S3")`; `so_ceA = {c_e: S3.c_e, gamma_diss: S3.gamma_diss}` | **muda de sentido se for rerodado**: `so_ceA` passa a coincidir com `so_ce` (γ = 0,042), e o caso "S3", rotulado como "EXPERIMENTAL: leitura A", passa a ser a S3 do autor |

O efeito em V12 é semântico, não numérico, e só ocorre se V12 for rerodado; V12 não está em execução (`ps`). Os resultados armazenados de V12 (00:18 de 08/10) continuam válidos, mas o que lá se chama "S3" é a atual S3A. O implementador declara isso no LEIAME (achado 8, §7.5, Histórico r3) e nas pendências. É uma pendência do responsável por V12, não uma falha de V01 (seção 7, item 3).

## 2. Aplicação da decisão do autor

Conferi cada consequência da decisão contra o que V01 entrega.

| Item da decisão | O que V01 entrega | Conforme |
|---|---|---|
| 1. S3 = S2 + c_e por ΔCa (0,0011720), γ_diss = 0,042 mantido; continua dependente de ΔCa e da base | `S3.overrides` = S2 + `c_e` 0,0011719918 + `gamma_diss` 0,042; status `ativo`; `incerteza_restante` e `banda_c_e` declaram a dependência da base | sim |
| 2. A antiga S3 (γ = 1) vira S3A, uma sensibilidade | `S3A.overrides` = overrides da antiga S3, chave a chave (só `gamma_diss` = 1,0 difere de S3; mesmo conjunto de chaves, conferido); status `sensibilidade`; `params_conjunto("S3A")` dá `RuntimeError` sem `experimental_ok` | sim, com uma ressalva (abaixo) |
| 3. 1/γ ≈ 24 é hipótese de modelo, classe E | `S3_fator_desagregacao_1_sobre_gamma` = 23,81, classe E, criterio "registrado" | sim |
| 4. n = γ·D_max/φ0 = 0,0021; v_f/v ≈ 0,36 | `S3_vf_v_RH_previsto` = 0,3582, rotulado como algébrico, sem correspondência com a coluna C2 | sim |

**Ressalva de S3A.** A decisão descreve a leitura A como "γ = 1, φ_max_ratio = 1 + n_vol". S3A não fixa φ_max_ratio (o pacote usa o padrão 1,05) e delega a escolha ao teste que a usar (`nota_phi_max_ratio`). A antiga S3 também não fixava φ_max_ratio, logo S3A é de fato a antiga S3. A delegação está declarada e não é erro (seção 7, item 5).

**Sentido físico de ΔCa.** Rederivei por que subtrair Ca_form é coerente com o modelo. No pacote, `c_eq = c_e·χ/c_g` (`kinetics.py:115`), logo c_eq = 0 quando χ = 0. O estado M = 0 do modelo corresponde, então, à salmoura de formação sem CO₂ injetado (Ca_form), e c_eq(χ = c_g) = c_e corresponde a Ca_eq. Daí c_e = ΔCa·V_cal/V_b, e não o Ca absoluto. O LEIAME afirma isso de forma indireta (achado 5 e §4.1); o argumento a partir de `c_eq(χ = 0) = 0` reforça a escolha, mas não está escrito (seção 7, item 6).

**Base de volume.** Pelo pacote, M é "mineral dissolvido por volume poroso" (`equations.py:103`), o acúmulo é φM e, no equilíbrio, M = c_eq·S_l. Logo c_eq é por volume de líquido.

- Que o líquido do saltfines é a salmoura inchada pelo CO₂ decorre da convenção já confirmada nas rodadas anteriores: c_g aparente = 1 − v_b0/v_bCO2, e ω0(1 − c_g) = m0·V_hal/v_bCO2 vale como identidade, que rederivei.
- A base v_eq (SOLN_VOL/kgw da salmoura com CO₂ e Ca, 1089,84 cm³/kgw) é, portanto, a coerente.
- A escolha não foi feita para preservar o número: a alternativa v_b0 está na banda (+2,85 %) e declarada.

## 3. Recálculo independente (`recomp3.py`)

O script lê os `.sel` com um parser próprio e escolhe as simulações pelo manifesto e pelo estado (`react`). Ele confere SI(calcita) = 0 e SI(CO₂) da formação = −1, −2 ou −3,5 (dentro de 10⁻³; o PHREEQC dá −1,00019). Usa V_cal = 36,9 cm³/mol e V_b = SOLN_VOL·1000/TOT("water").

| Grandeza | Relatado | Recalculado | Concorda |
|---|---|---|---|
| Ca_eq / Ca_form (sim 12 / 11, `pitzer.dat`, 150 atm) | 0,039770 / 0,005156 | 0,03977042620 / 0,00515576400 | sim |
| v_eq / v_form / v_b0 | 1089,84 / 1059,94 / 1059,64 | 1089,8379 / 1059,9381 / 1059,6399 | sim |
| **S3_c_e_fisico** | 0,0011719918 | 0,0011719917970 (diferença relativa 0) | sim |
| razão declarado/físico | 12,80 | 12,7987 | sim |
| c_e por mols com a massa de água de cada estado: (Ca_eq·mw_eq − Ca_form·mw_form)/SOLN_VOL_eq | não relatado | 0,00117188 (−9,3·10⁻⁵) | efeito desprezível |
| base v_bCO2 | +0,14 % (0,0011737) | +0,143 % (0,00117367 com V_b por kgw real; o implementador usa SOLN_VOL por 1 kg inicial, 1088,264; diferença 1,9·10⁻⁵) | sim |
| base v_b0 / v_form | +2,85 % / +2,82 % | +2,850 % / +2,821 % | sim |
| aberto × fechado (híbrido), v_eq / v_b0 | −0,75 % / +2,07 % | −0,7535 % / +2,0749 % | sim |
| Ca fechado de V06 | 0,0395096 | 0,03950960770 (último shift, célula 100 de `v06_C2_50C_N100_a0.sel`) | sim |
| SI da formação −2 / −3,5 | +7,83 % / +12,23 % | +7,828 % / +12,234 % | sim |
| `pitzer.dat` 148,04 atm | −0,15 % | −0,152 % | sim |
| `phreeqc.dat` 150 / 148,04 atm | +32,66 % / +32,46 % | +32,659 % / +32,464 % | sim |
| **S3_c_e_banda** | [0,0011632; 0,0015548], largura 33,4 % (−0,75 / +32,7 %) | [0,00116316; 0,00155476], 0,334128 (−0,7535 % / +32,659 %) | sim |
| piso `c_e_S3` | 0,33413 | 0,33413 | sim |
| definições estendidas (absoluto aberto v_eq / absoluto fechado v_b0) | 0,0013466 (+14,9 %) / 0,0013758 (+17,4 %), dentro da banda | 0,00134656 (+14,89 %) / 0,00137585 (+17,39 %), dentro | sim |
| **S3_fator_desagregacao_1_sobre_gamma** | 23,81 | 1/0,042 = 23,8095 | sim |
| poro criado / não dissolvido por volume de salmoura | 0,027905 / 0,026733 | 0,0279046 / 0,0267326 | sim |
| poro criado em S0 | 0,3571 | 0,015/0,042 = 0,357143 | sim |
| n = γ·D_max/φ0 (D_max = 0,05·0,30) | 0,0021 | 0,0021 (φ0 = 0,30, φ_max_ratio = 1,05, `parameters.py:46,87`) | sim |
| **S3_vf_v_RH_previsto** | 0,35819 (banda 0,3565 / 0,4254) | 0,358189 (0,35645 / 0,42541) | sim |

Todos os números de `ce_fisico.json` (11 variantes, 2 estendidas, banda e desagregação de S3, S3A e S0) foram comparados um a um com os meus. A única diferença acima de 10⁻¹⁵ é o 1,9·10⁻⁵ da base v_bCO2.

**Rederivação da RH.** O pacote tem acúmulo φM e fluxo u·ψ_l·M (`equations.py:10`), com fonte γ·r_d e ∂φ/∂t = r_d. Somando as duas equações, a grandeza conservada é φM + γ(φ_max − φ). O salto, com M = 0 e φ = φ_max a montante e M = c_eq e φ = φ0 a jusante, dá v_f·(φ0·c_eq + γ·D_max) = u·c_eq. Logo v_f/v = c_eq/(c_eq + γ·D_max/φ0), com v = u/φ0, que é a fórmula usada. Na forma de salto, com M = 0 a montante, ela não depende de a variação de φ ser acoplada. A ressalva "sem acoplamento C–φ" do LEIAME é, portanto, conservadora, não uma restrição necessária da fórmula.

**Variante fechada (pendência do implementador, rodada aqui).** Arquivo `fech/fech.pqi`, `pitzer.dat`, 50 °C, 150 atm, rc 0, zero `ERROR`. Sequência: salmoura de formação (calcita, SI(CO₂) = −1), depois saturação com CO₂(g) a 150 atm sem calcita, depois calcita em sistema fechado.

- Ca = 0,0395358 e ΔCa = 0,0343801, logo c_e = 0,00116493 na base v = 1089,02 cm³/kgw, ou **−0,60 %** do central.
- A banda do implementador, com o híbrido em −0,75 %, contém esse valor. O híbrido é ligeiramente conservador.
- Controles no mesmo arquivo: o sistema aberto a partir da formação reproduz Ca_eq de V01 (0,03977043), e o fechado a partir da salmoura sem Ca reproduz o Ca fechado de V06 (0,03950961), que é também o Ca inicial da coluna V06, igual a Ca_form.
- A afirmação "aberto × fechado é pequeno diante do SI da formação e do banco" se confirma.

## 4. Afirmações do LEIAME

Conferi as alterações da revisão 3: §1 a §4, §4.1, §7.5, §8, desvio 16, achado 8, §11, §12 e Histórico r3.

- Os números da §4.1 (definição, tabela de banda, fator, frente) batem com o recálculo (seção 3). O rótulo "v_bCO2 = 1088,26" corresponde ao volume por 1 kg de água inicial, convenção usada em todo V01 (`compara.py:82`).
- "O valor numérico de c_e não muda em relação à antiga S3": verdadeiro (seção 1).
- "Nenhum critério, valor central ou referência das métricas anteriores mudou": verdadeiro (seção 1).
- "V06 converte n com v_b0": verdadeiro (`V06/compara.py:358`).
- "c_eq = c_e·χ/c_g (`kinetics.py:116`)": a expressão está na linha 115; a 116 é `drive`. É uma diferença de citação, sem efeito.
- **Tabela de veredito da §8.** Gerei `vcomum.tabela_veredito_md("V01_ancoras")` a partir do `veredito.json` atual. As 54 linhas geradas (cabeçalho, separador e 52 métricas) aparecem idênticas no LEIAME, e as 52 linhas de métrica da §8 são todas geradas. `veredito.json`, a tabela do LEIAME e as métricas do relatório concordam.
- **Excesso de afirmação.** Não encontrei. O fator 1/γ é tratado como hipótese não testável (classe E). A RH é declarada algébrica e não comparável à coluna C2. A variante fechada é declarada híbrida. A desatualização da MATRIZ é declarada (desvio 16).
- **Ajuste para passar.** Não há. As quatro métricas novas são "registrado", sem critério. O c_e não mudou. A base escolhida tem justificativa física independente do resultado e a alternativa está na banda.

## 5. Classes

- `S3_c_e_fisico` e `S3_c_e_banda`, classe C: a distância declarado/físico (12,8×) é de calibração.
- `S3_fator_desagregacao_1_sobre_gamma`, classe E, como manda a decisão.
- `S3_vf_v_RH_previsto`, classe `none`: é uma previsão algébrica sem comparação.

As classes estão justificadas.

## 6. Métricas-chave: resumo

As quatro métricas novas e o piso novo foram recalculados e concordam até o último algarismo armazenado. As 48 métricas anteriores não mudaram e foram recalculadas na auditoria r2 a partir das mesmas saídas brutas, que não foram regeneradas.

## 7. Pontos menores e pendências (não alteram o veredito)

1. **r2, item 1, não corrigido.** LEIAME §4, linha 58: "com CO₂: 0,55988"; o valor certo é 0,55989 (`ancoras.json`: 0,5598927).
2. **r2, item 2, não corrigido.** `fatores.CO2_kg_por_kg_agua_para_secar` = 430,63 é kg de gás úmido por kg de água (1/w). Em kg de CO₂, o valor é 429,63 (−0,23 %). Corrigir o valor ou renomear a chave. O ponto não foi tratado na revisão 3 nem registrado no Histórico.
3. **V12 (fora de V01; declarado pelo implementador).** Ao ser rerodado, V12 passaria a rotular como "leitura A experimental" um conjunto com γ = 0,042. Os casos `S3` e `so_ceA` de V12 devem passar a ler S3A (com `experimental_ok=True`), e o caso S3 deve ser rotulado como ativo. Os resultados armazenados de V12 chamam "S3" o que agora é S3A, e isso precisa ser anotado quando V12 for revisto.
4. **MATRIZ_VALIDACAO.md** (linha 91, tabela de conjuntos, e as linhas 20, 64 e 158, "S0–S3") está desatualizada. Isso está declarado no desvio 16. A atualização cabe ao responsável pela especificação.
5. **S3A e φ_max_ratio.** `ce_fisico.json` grava em `desagregacao.S3A` um `vf_v_RH` = 0,0229, calculado com φ_max_ratio = 1,05 (n = 0,05). Não é a leitura A da decisão, que usa φ_max_ratio = 1 + n_vol. O campo `phi_max_ratio` está gravado ao lado e o número não entra no veredito, mas um leitor de `ce_fisico.json` pode tomá-lo pela previsão de S3A. Convém anotar ou remover.
6. **Justificativa de ΔCa.** O argumento direto (c_eq = c_e·χ/c_g ⇒ c_eq(χ = 0) = 0, logo M = 0 ↔ Ca_form) não está escrito na §4.1. Acrescentá-lo tornaria a escolha de ΔCa rastreável ao código.
7. **Uso de "o físico".** Na §4.1, "(R1 de V06: 265× o físico)" usa o Ca absoluto (0,0013466) como "físico", enquanto a própria §4.1 chama de físico o ΔCa (0,0011720). Com o c_e de S3, a razão é 304,7, valor que o próprio V06 registra. Explicitar a base.
8. **Banda dominada pelo `phreeqc.dat`.** O limite superior (+32,7 %) vem de um banco que, como a §11 diz, não reproduz a tabela de CO₂ do pacote e é de Debye–Hückel estendido, aplicado aqui a 2,56 mol/kg. O piso `c_e_S3` de 33,4 % é, por isso, conservador. Sem o `phreeqc.dat`, a banda é [0,0011632; 0,0013154] (+12,2 %), como o LEIAME já informa. Os testes V05–V12 não devem usar esse piso para absorver discrepâncias do lado inferior, onde a banda só se estende −0,75 %.
9. **Citação.** `kinetics.py:116` deve ser `kinetics.py:115`.

## 8. Conclusão

A decisão do autor foi aplicada como escrita:

- S3 = S2 + c_e físico (ΔCa·V_cal/V_b = 0,0011720) com γ_diss = 0,042 mantido, status ativo;
- S3A = antiga S3 (γ = 1), status sensibilidade, recusada por `params_conjunto` sem `experimental_ok`;
- fator 1/γ = 23,81 registrado como classe E;
- v_f/v algébrico = 0,358, igual ao ≈ 0,36 da decisão.

A base v_eq tem justificativa física no próprio pacote (c_eq por volume de líquido; líquido inchado pelo CO₂; M = 0 ↔ salmoura de formação). Ela mantém o número de c_e, e as alternativas estão quantificadas na banda.

Todas as métricas novas foram recalculadas por script próprio a partir dos `.sel` brutos e concordam. A variante fechada não rodada pelo implementador foi rodada nesta auditoria (−0,60 %) e cabe na banda. Não houve regressão nas 48 métricas anteriores nem nos chamadores que leem valores numéricos. O único efeito semântico é em V12, ao ser rerodado, e está declarado como pendência do responsável por V12. Os dois pontos menores da r2 continuam abertos.
