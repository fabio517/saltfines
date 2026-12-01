# Validação do saltfines contra o PHREEQC 3.8.6: relatório final

**Data:** 9 de outubro de 2026; revisado em 13/10/2026 após as decisões do autor.

**Autoria.** Fábio Martins, autor do modelo saltfines. O desenho da matriz, a implementação dos doze testes, as execuções, as auditorias adversariais e a redação deste relatório foram feitos por um fluxo de trabalho de agentes de IA orquestrado por scripts (`00_mapas/workflow/wf1_design.js`, `wf2_validacao.js`, `wf3_complemento.js`, `wf4_piso_solver.js`, `wf5_relatorio.js`, e, na revisão de 13/10/2026, `wf6_decisoes_e_tese.js`), sob as restrições fixadas pelo autor: o pacote saltfines, a bateria PHREEQC e os resultados armazenados não foram editados, e nenhum resultado de teste foi alterado para acomodar a narrativa. A etapa de diagnóstico do piso do solver (a quarta do fluxo, `wf4_piso_solver.js`) está registrada também nas revisões 5 e 6 do V07, nas revisões r4 e r5 do V12 e nas auditorias `V07_celula0D/resultados/auditoria_r5.md` e `auditoria_r6.md`. Em 13/10/2026 o autor tomou as três decisões de encadeamento da escada que o relatório deixara pendentes (D1 a D3; `00_mapas/DECISAO_AUTOR_escada.md`; seção 6.0), e esta versão as aplica: matriz (seção 9), `veredito.json`, LEIAME dos testes, tabelas e painel foram regenerados ou atualizados, sem mudar nenhum valor medido nem resultado de aprovação (a única exceção é a que D1 manda: o pH do V01 passa a informativo). O autor ainda não revisou este texto revisado nem os números nele citados.

**Escopo.** O saltfines é um modelo 1D de fluxo fracionário (DG0 upwind, Euler implícito, Newton semissuave, nove campos, Firedrake) para injeção de CO₂ em aquífero salino, com precipitação cinética de halita, dissolução mineral e migração de finos, e com dano expresso em skin. A validação compara o modelo com o PHREEQC 3.8.6 (CLI, `pitzer.dat`) no cenário do próprio saltfines (50 °C, 150 atm, NaCl 2,5568 mol/kgw), por mapeamentos explícitos de unidades e de grupos adimensionais, numa escada de doze testes (V01 a V12, níveis N0 a N5) definida em `00_mapas/MATRIZ_VALIDACAO.md`. O PHREEQC não simula o escoamento multifásico do saltfines: ele fixa as constantes físicas dos fechamentos (solubilidade, salinidade, CO₂ dissolvido, água no gás, cálcio dissolvido) e fornece soluções de referência para leis isoladas (traçador, cinética linear, filtração, frentes de dissolução, secagem por pacotes de gás). Leis que só existem no saltfines são verificadas contra as formas fechadas do próprio modelo. Todo número deste relatório vem de um arquivo do diretório `07_validacao_saltfines/`, citado no texto; as tabelas das seções 4 e 5 são cópias de arquivos gerados por script (`resultados_gerais/tabela_resumo.md` e `resultados_gerais/tabelas_relatorio.md`).

---

## 1. Resumo executivo

### 1.1 O que foi validado e como

Doze testes, cada um com entradas PHREEQC próprias (`Vxx_*/pqi/`), um harness do saltfines (`roda_saltfines.py`), métricas com critério numérico fixado na matriz ou declarado pelo executor (`compara.py`) e um `resultados/veredito.json` com uma linha por métrica. Ao todo são 1312 linhas de veredito: 518 aprovadas, 131 reprovadas e 663 apenas registradas (sem critério de aprovação), segundo `resultados_gerais/tabela_resumo.md`. Em relação à versão de 9/10/2026, as decisões do autor mudaram o estado de uma linha (`dpH_max_caminho` do V01, de reprovada a registrada, D1) e a classe de 16 (a nova classe S, seção 2.4; D3); nenhum valor mudou. Cada teste passou por uma a seis auditorias adversariais independentes, que recalcularam as métricas sem reaproveitar os scripts do executor (38 relatórios de auditoria, `resultados_gerais/auditorias.csv`). A última auditoria que cobre cada teste é a vinculante.

### 1.2 Vereditos por nível da escada

| Nível | Teste | O que o saltfines reproduz | Onde difere do PHREEQC ou da matriz | Reprovações (classe) | Auditoria vinculante |
|---|---|---|---|---|---|
| N0 | V01 âncoras | A tabela de salmoura do pacote reproduz o CLI 3.8.6 a 5,1·10⁻⁵ em densidade, a_w, CO₂ e ω | pH da tabela difere até 4,15·10⁻³ (informativo por decisão D1; o pH não entra no modelo); c_e da dolomita 0,13 % fora de [8, 12] | 1 C (o pH é registrado, sem critério) | r3, confirmada (não aprova V01) |
| N1 | V02 traçador | Lei de variância por portador (10⁻⁹ a 10⁻¹²), convenção de efluente, ordem 1/2, identidade de truncamento (4,96·10⁻¹¹) | Balanços a 1,4·10⁻¹¹ e cauda do traçador C a 1,9·10⁻⁹: Newton do pacote | 5 S, 4 E | r2, confirmada com ressalvas menores |
| N1–N2 | V03 Damköhler | Lei exata do DG0, Π(1 + Da_k)⁻¹, a 1,7·10⁻⁷ e 6,2·10⁻¹⁰ | Ordem pré-assintótica em Da alto; referências da matriz erradas para escoamento (8 linhas `spec`) | 3 D | r2, confirmada |
| N2 | V04 filtração | Lei de captura com os fechamentos do código a 2,3·10⁻¹³ por passo; viés λ·dx de 1ª ordem | Formas literais da matriz omitem ψ = 1/(1 − P) | 6 E (formas literais), 1 S (Newton) | r1, confirmada |
| N2 | V05 redissolução | Velocidade de Rankine-Hugoniot (RH) atingida assintoticamente (≤ 0,24 % em L = 40) | Transitório pré-assintótico em L = 10; desvio físico de S1 de +4 a +8 % (E) e de S0 de +14 a +33 % com a velocidade assintótica (C) | 37 D, 1 S | r3, confirmada |
| N2 | V06 dissolução | Frente igual à RH com o CO₂ do poro criado (10⁻⁶); fator 1/γ implementado exato | −2,2 % (leitura A) e −9,1 a −9,6 % (leitura do autor) contra a coluna C2, ambos de mapeamento de c_e (C) | 5 D, 11 C, 3 E, 7 sem classe | r6, **issues** (só texto; corrigido depois, sem reauditoria) |
| N3 | V07 célula 0D | Início da halita no passo certo, teto fechado (4,3·10⁻¹⁰), G_seco entre G_eq e G_fant, vazão de secagem do B3 a 1,6 % com c_w efetivo | Fator de a_w de 1,13 (E); defeito de água por CO₂ comprimido (M, registrado); salt_err 4,0·10⁻¹⁰ (Newton, S) | 2 D, 1 S | r6, confirmada |
| N3 | V08 cimento | Identidades da lei mineral a 10⁻¹²; saldo do PHREEQC por alcalinidade | O saltfines devolve só 8 a 9 % do cimento dissolvido uma l_cry atrás da frente (R_líq ≈ 0,91) contra R_PQ = −0,149 (C) | 1 D, 2 S, 5 C, 2 sem classe | r3, confirmada |
| N4 | V09 frente seca | RH de C com o estado seco medido (c_RH ≤ 1,3·10⁻³ em módulo); CO₂ por volume seco a 0,8–1,0 % do D3 | β_f = 0,434 na malha mais fina (artefato de volume, M; achado de modelo H3, não aciona a regra 2.7), limite inferior | 3 D, 1 M (achado de modelo) | r2, confirmada com ressalvas menores |
| N4 | V10 depósito de sal | RH do sal com termo de fluxo no instante de passagem (1,0011 a 1,0012); diluição na forma fechada a 2·10⁻⁵ | Diluição com φ variável (none [H3]); célula 0 (D); escala da zona de atraso (especificação) | 3 D, 2 S, 2 C, 1 E, 10 sem classe | r5, confirmada |
| N5 | V11 captura amplificada | Lei de captura a 10⁻¹¹ contra referência independente; diferença para o PHREEQC é o viés do DG0 (ordem 0,95) | Formas literais (especificação); λ = 2,5 ainda pré-assintótico | 5 D, 1 S, 4 sem classe | r2, confirmada |
| N5 | V12 ponta a ponta | Fator de patamar de sal pela RH (≤ 1,9 %), patamar de S2 no teto fechado (+0,57 %), razão de velocidades (+1,8 %) | Inventário de sal não validado como previsão; S0 com erro de calibração no skin (C) | 2 S | r6 (conjunta V07 + V12), confirmada |

Fontes: contagens de `resultados_gerais/tabela_resumo.md`; valores dos `veredito.json` (seção 5). "Confirmada" quer dizer que a auditoria confirmou o relatório do executor (números, mapeamentos e classes), não que o teste foi aprovado. "Issues" é o rótulo que os relatórios de auditoria dão ao veredito com pendência material; ele é mantido nas tabelas, e no texto corrido se escreve "com pendência material". As classes são as da matriz (seção 2.6) mais a classe S, acrescentada pelo autor em 13/10/2026 (seção 2.4). As auditorias vinculantes são anteriores às decisões do autor e não as cobrem (tabela 4.2).

**Estado formal pela regra 2.7 da matriz (decisões do autor de 13/10/2026).** As três decisões de encadeamento que o relatório deixara pendentes foram tomadas, e a escada está **liberada** (seção 6.0; `00_mapas/DECISAO_AUTOR_escada.md`; matriz, seção 9). (i) **D1:** o pH da tabela de salmoura passa a grandeza informativa; `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³) fica registrado, sem critério de aprovação, e o V01 deixa de interromper a escada. (ii) **D2:** as comparações de frente de V04 a V06 e de V09 a V11 são interpretadas **com as ressalvas registradas no V02, no V03 e no V06**: conservação a cerca de 10⁻¹¹, e não à precisão da máquina; custo do Newton quando uma frente entra em região com C = 0 (V02); ordens pré-assintóticas que seguem a forma fechada (V03); e os cortes de passo da configuração DEF do V06 com Cr ≤ 1, ainda sem explicação e todos fora da janela de ajuste, que ficam como **pendência aberta**. (iii) **D3:** nova classe **S** (solver: tolerância da iteração não linear), e uma reprovação de classe S ou D **não reprova o teste para a regra 2.7**; só reprova uma falha de classe M de modelo ou código. Com isso o V07 não está reprovado (o salt_err é S, o início da cristalização como escrito é D) e as conclusões de sal de V09, V10 e V12 deixam de estar suspensas. Nenhum teste tem falha M de código ou modelo; o único M reprovado é o β_f do V09, que é achado de modelo (hipótese H3) e não aciona a regra (coluna "M que aciona a regra 2.7" da tabela 4.1). Ressalvas que permanecem: (a) a pendência dos cortes de passo do V06; (b) das 16 linhas S, 11 têm a causa **demonstrada** (patch P3 no V07 e no V12; auditoria ou estudo com a tolerância apertada no V02, no V05 e no V08) e 5 só **atribuída** (V02 `balancos_b`, V04, V10 em duas linhas, V11; seção 1.5 e tabela 4.3); (c) o pacote, como distribuído, continua falhando esses critérios de balanço, e a recomendação de expor `snes_rtol` e `snes_atol` em `Params` não foi aplicada (D3). Nenhum número muda com as decisões; mudou o que se pode afirmar a partir deles.

### 1.3 Razões de calibração

As constantes declaradas do caso base (conjunto S0) estão fora dos valores físicos do PHREEQC por fatores grandes (`V01_ancoras/resultados/razoes.csv`; figura 1, painel c):

| Constante | Declarado (S0) | Físico central (PHREEQC) | Razão declarado/físico | Banda da razão (V01) |
|---|---|---|---|---|
| c_s (volume de cristal) | 0,26 | 0,14866 | 1,749 | 1,742 a 1,804 |
| ω₀ (volume de cristal) | 0,13 | 0,065135 | 1,996 | 1,996 a 2,051 |
| c_g aparente (inchamento da salmoura) | 0,16 | 0,026302 | 6,083 | 5,93 a 12,2 |
| c_g em volume de gás (massa de CO₂) | 0,16 | 0,048649 | 3,289 | 3,15 a 7,02 |
| c_w em volume | 0,08 | 0,0015588 | 51,32 | 47,8 a 63,8 |
| c_w em massa | 0,08 | 0,0023222 | 34,45 | 34,1 a 42,4 |
| c_e por ΔCa (calcita; valor de S3) | 0,015 | 0,0011720 | 12,80 | 8,75 a 12,82¹ |

¹ A banda da razão de c_e desta tabela vem de `razoes.csv` e combina banco × pressão × SI(CO₂) da formação (12 variantes; desvio superior de c_e de +46 %, `V01_ancoras/resultados/bandas.csv`). Ela não é a banda de S3 usada no resto do relatório (`S3_c_e_banda` = [0,0011632; 0,0015548], largura 33,4 %, razão 9,65 a 12,90), que varia um fator de cada vez a partir do valor central, incluindo base de volume e sistema aberto × fechado (V01 LEIAME, 4.1; `V01_ancoras/resultados/conjuntos.json`, `S3.banda_c_e`). A figura 1(c) mostra as duas.

Todas são discrepâncias de calibração (classe C). O c_g tem duas funções que uma constante não satisfaz ao mesmo tempo: o inchamento da salmoura pede 0,0263 e a conservação da massa de CO₂ entre fases pede 0,0486 (V01 LEIAME, achado 3). Os fechamentos também variam ao longo da evaporação: c_g cai 50,2 % e c_w 18,3 % entre o aquífero e a saturação (`variacao_c_g_caminho`, `variacao_c_w_caminho` em `V01_ancoras/resultados/veredito.json`), um erro que nenhuma constante remove. A seção 4.4 mostra essas constantes sobre os dados termodinâmicos (Figuras 2 a 7): experimentos e correlações, o caminho de evaporação, a janela de 35 a 100 °C e 75 a 300 bar com os casos de campo, a secagem da célula 0D, o equilíbrio da calcita e a salinidade local dos perfis simulados.

### 1.4 Principais achados sobre o modelo

Os achados abaixo vêm de V02 a V12 e, depois das decisões do autor de 13/10/2026 (seção 6.0), valem sem a condição da regra 2.7: o V01 não interrompe a escada (D1), as comparações de frente são lidas com as ressalvas de V02, V03 e V06 (D2) e as conclusões de sal não estão suspensas (D3).

1. **Artefato de volume: sal fantasma e defeito de água (hipótese H3).** O flash evapora o volume não-CO₂ inteiro da salmoura, inclusive o sal dissolvido. Com τ_salt finito, o sal que ainda está dissolvido quando S_l chega a zero cristaliza depois, num poro já cheio de CO₂ que não é expulso (C > q). Na célula 0D isso custa G_seco − G_eq de gás a mais (3,3 % de G_eq em S1 e 6,6 % em S0 com c_g = 0, ambos com c_w = 0,08 e τ = 0,2; V07 LEIAME, achado 2) e um defeito de água φ(C − 1)/w₀ de até 1,7 % (classe M, registrado; V07 achado 3). Na frente 1D o mesmo mecanismo desloca a velocidade de v_a para v_b: β_f = 0,434 em 640 células com c_w físico, valor que ainda é limite inferior porque cresce quando dt cai (V09, classe M: achado de modelo, hipótese H3, e não defeito de implementação; por decisão D3 não aciona a regra 2.7). O defeito de água obedece exatamente a water_err·|inv_água,0| = ∫φ(C − q)₊dx (V09, a 3,1·10⁻⁸). Na 0D o defeito de água **não** é o volume fantasma, ao contrário do que a matriz previa.
2. **O cimento dissolvido na chegada do CO₂ não volta na zona seca.** O PHREEQC reprecipita toda a calcita dissolvida e mais ALK₀W₀/2 (R_PQ = −0,149 a 50 °C; pela convenção do V08, dn_líq positivo quer dizer que precipitou mais do que dissolveu, V08 LEIAME, seção 4). O saltfines, com ε = 15 e c_w = 0,08, devolve só cerca de 8 a 9 % do D bruto uma l_cry atrás da frente (R_líq = 0,918 no reator, 0,909 no 1D e 0,912 no v3 armazenado), e 7 % do D bruto nunca reprecipita porque o M foi levado pela salmoura móvel antes da secagem (V08, classe C para a parcela cinética). Esse D residual baixa o skin do caso armazenado em 21,98 (−19,1 %).
3. **c_w controla a velocidade da secagem e o skin.** Com c_w = 0,08 a célula 0D precisa de 1/64,4 do gás que o PHREEQC precisa para chegar a 99 % de secagem (V07, `r_decl`); com c_w efetivo do B3 a diferença cai a 1,6 %. Na frente seca, o CO₂ por volume seco com c_w declarado é 1/47,7 do PHREEQC (V09). No ponta a ponta, a parcela de c_w sozinho em ln(skin_k(S2)/skin_k(S0)) é −1,713, para um total de −1,699 com interação de +0,424 em PVI 0,35 (V12, tabela I), e reescala o tempo da frente seca por um fator 1/44,7 entre S1 e S2. A chegada do CO₂ em x = L é controlada por c_g (0,370 PVI em S0, 0,248 em S1).
4. **Discrepâncias de documentação.** `Model.length_scales()["dissolucao"]` informa v·ε·γ, mas o perfil de M tem comprimento v·ε, independente de γ (V03); o fator 1,996 de `unit_audit` é a razão de ω₀ e não a do depósito de sal, que é 1,72 (V10, V12); a docstring de `Model.balance_errors` promete conservação à precisão da máquina, e o pacote fecha sal e finos só até a tolerância do Newton (V02); as formas fechadas de filtração dos textos valem só no limite P₀ → 0 (V04, V11); a tabela de salmoura versionada registra versões "desconhecida" do gerador (V01). Achados 6.11 a 6.15.

### 1.5 Piso do solver

As reprovações de balanço de sal e de finos entre 10⁻¹² e 4·10⁻¹⁰ (V02, V04, V05, V07, V08, V10, V11, V12) vêm da tolerância de parada do Newton do pacote (`snes_rtol = 1e-9`, `snes_atol = 1e-11`), e não do esquema. No V07 e no V12 isso foi demonstrado com o patch P3, que só troca a tolerância; no V02, no V05 e no V08 também se mostrou que o erro cai com a tolerância (auditorias e estudo de tolerância), e no V04 e no V11 o erro é reproduzido pelo resíduo acumulado do Newton; no V10 a atribuição é por analogia. No V07, o salt_err máximo cai de 4,04·10⁻¹⁰ para 2,69·10⁻¹³ (rtol 10⁻¹², atol 10⁻¹³; 107 rodadas, mais 1 com atol 10⁻¹²), o erro de cada passo é o resíduo remanescente do Newton (identidade a 1,6·10⁻¹⁵), e as métricas físicas mudam no máximo 1,8·10⁻⁹; no V12 skin_k e k_glob mudam no máximo 1,8·10⁻¹⁰ e 2,7·10⁻¹¹. Pela decisão D3 do autor (13/10/2026), essas falhas formam a classe nova **S** (solver: tolerância da iteração não linear; matriz, seção 9), distinta de D (o erro não cai com dx, dt ou τ) e de M (a conservação do esquema é exata): 15 reprovações e 1 linha registrada (V07), das quais 11 com a causa **demonstrada** (patch P3 em V07 e V12; auditoria ou estudo com a tolerância apertada em V02, V05 e V08) e 5 **atribuídas** (V02 `balancos_b`, V04, V10 em duas linhas e V11: o desvio é reproduzido pelo resíduo acumulado do Newton ou atribuído por analogia, sem repetição com a tolerância apertada). A atribuição do piso ao `snes_atol` que o V10 trazia foi corrigida: a tolerância que manda é o `snes_rtol` (V07, seção 6.6). Uma reprovação S ou D não reprova o teste para a regra 2.7: o V07 não está reprovado (o critério do início da cristalização como escrito, classe D, também não o reprova), e as conclusões de sal de V09, V10 e V12 não estão suspensas. O pacote, como distribuído, continua falhando esses critérios de balanço. **Recomendação ao pacote, não aplicada (D3):** expor `snes_rtol` e `snes_atol` em `Params` e documentar que as verificações de conservação exigem `snes_rtol = 1e-12`; não há par único de tolerâncias que sirva com folga ao V07 e ao V12 (V07 LEIAME, achado 9; V12 LEIAME, 6.7).

### 1.6 Próximos passos recomendados ao autor (em ordem)

1. **Feito em 13/10/2026:** as três questões de encadeamento foram decididas: o pH como grandeza informativa (D1), a leitura de V04 a V06 e V09 a V11 com as ressalvas de V02, V03 e V06 (D2) e a classe S do piso do solver, com falhas S e D que não reprovam o teste (D3); ver seção 6.0. Ficam abertos os cortes de passo da configuração DEF do V06 com Cr ≤ 1, pendência de D2.
2. Adotar, no mínimo, o conjunto S2 (c_w físico) nos resultados que vão a público: c_w é a constante que mais muda o skin e a escala de tempo da secagem, e a diferença |ln(S0/S2)| do skin_k é de 15,9 a 381 vezes a meia largura da banda de fechamento (V12, tabelas H e J).
3. Fixar a definição do influente e, com ela, a de c_e (excesso sobre a água de formação ou Ca absoluto; V06, adendo W), e confirmar se o inventário de carbonato implícito, γ·D_max = 0,063 %vol, é o pretendido.
4. Tratar o artefato de volume (H3): escolher τ_salt com τ_salt·v_dry/dx ≪ 1 ou expulsar o CO₂ excedente quando z chega a 1 (sugestão do V07, achado 3), e reportar β_f com dt convergido.
5. Rever ε_diss e c_e à luz do D residual na zona seca (V08), que pesa −19 % no skin do caso armazenado.
6. Expor `snes_rtol` e `snes_atol` em `Params` e usar `snes_rtol = 1e-12` nas verificações de conservação (V07, achado 9); é a recomendação ao pacote que o autor registrou em D3, ainda não aplicada.
7. Corrigir a documentação listada em 1.4 (item 4) e atualizar a matriz nos pontos em que a referência dela se mostrou errada (seção 6.17; os critérios de balanço a 10⁻¹² e 10⁻¹⁰ são mais estritos que o Newton do pacote, o que a classe S registra).
8. Obter dados de laboratório para β_a, β_f, b_λ e o fator de desagregação 1/γ, que o PHREEQC não alcança (seção 7).

---

## 2. Cenário, ferramentas e convenções

### 2.1 Cenário e PHREEQC

- **Cenário do saltfines:** 50 °C, 150 atm (o pacote rotula "150 bar" e passa 150 atm ao PHREEQC), NaCl 2,5568 mol/kgw (13 %p). 148,04 atm só como sensibilidade (`MATRIZ_VALIDACAO.md`, 2.4).
- **PHREEQC:** CLI 3.8.6 em `/usr/local/bin/phreeqc`, banco `pitzer.dat` (md5 `0cb9cd2a566e256ff616982e5f2c2169`, gravado em `meta.phreeqc_run.db_md5` de cada `resultados/phreeqc_*.json`, por exemplo `V01_ancoras/resultados/phreeqc_v01_ancoras_50C_150atm.json`). `phreeqc.dat` (md5 `8962afe48e31180785724385071d8e93`, em `V01_ancoras/resultados/phreeqc_v01_ancoras_phreeqcdat_50C_150atm.json`) só como sensibilidade rotulada: não reproduz a tabela de CO₂ do pacote (V01 LEIAME, seção 11).
- **Offset local × bateria:** a bateria original (`02_secagem_e_sal/`, `03_transporte_reativo_1D/` etc.) foi gerada a 60 °C, 148,04 atm e 2 m com PHREEQCi 3.9; ela entra só como ponte. O `pitzer.dat` local dá +0,4 a +0,6 % no CO₂ dissolvido em relação ao banco da bateria, efeito do arquivo do banco e não da versão do motor (`MATRIZ_VALIDACAO.md` 2.4; `00_mapas/M2_diferencas_local_vs_bateria.csv`). Medido em V01: +0,518 % (`ponte_m_CO2`, critério [+0,3; +0,7] %). Por isso as comparações absolutas usam sempre rerodadas locais no cenário do saltfines.
- **Saltfines:** revisão `28ee03a` do pacote (`co2-injection/participants/fabio_martins/saltfines`), somente leitura; a única alteração local no repositório é o `GUIA.md` (documentação), conferida por `git status` em V02 (LEIAME, seção 3) e nas auditorias.

### 2.2 Conjuntos de parâmetros

Valores de `V01_ancoras/resultados/conjuntos.json` (campo `overrides` sobre `Params()`; S0 é o padrão do pacote e do caso armazenado `resultados_v3`). Em 16/10/2026 o padrão do pacote passou a ser o caso termodinamicamente consistente (`caso_consistente/PROPOSTA.md`, TC-B); o S0 desta validação continua sendo o padrão anterior, hoje `Params.legado()`, e os scripts da bateria passaram a construir os conjuntos sobre ele (seção 8.1):

| Conjunto | c_s | ω₀ | c_g | c_w | c_e | γ_diss | Situação e uso |
|---|---|---|---|---|---|---|---|
| S0 | 0,26 | 0,13 | 0,16 | 0,08 | 0,015 | 0,042 | declarado; caso base armazenado |
| S1 | 0,148661 | 0,065134 | 0,026302 | 0,08 | 0,015 | 0,042 | caso calibrado do pacote (salmoura sem CO₂, volume de cristal) |
| S1co2 | 0,144104 | 0,063421 | 0,026302 | 0,08 | 0,015 | 0,042 | S1 na base da salmoura saturada em CO₂ (cadeia de calibração do V07) |
| S1g | 0,148661 | 0,065134 | 0,048649 | 0,08 | 0,015 | 0,042 | c_g na base de volume de gás (conserva a massa de CO₂) |
| S2 | 0,148661 | 0,065134 | 0,026302 | 0,0015588 | 0,015 | 0,042 | S1 + c_w físico (y₀ do aquífero) |
| S3 | 0,148661 | 0,065134 | 0,026302 | 0,0015588 | 0,0011720 | 0,042 | S2 + c_e físico por ΔCa, γ_diss mantido (leitura do autor, `00_mapas/DECISAO_AUTOR_gamma_diss.md`) |
| S3A | 0,148661 | 0,065134 | 0,026302 | 0,0015588 | 0,0011720 | 1 | sensibilidade (antiga S3, com o γ da leitura A do V06); recusada por `vcomum.params_conjunto` sem `experimental_ok=True` |

Nenhum conjunto sobrescreve `phi_max_ratio`: todos, inclusive S3A, usam o padrão 1,05 do pacote e de `resultados_v3/v3_params.json`. A nota de S3A em `conjuntos.json` (`nota_phi_max_ratio`) deixa ao teste que a usar a escolha de φ_max_ratio = 1 + n_vol, que a correspondência com a coluna C2 exige. Por isso a "leitura A" do V06 (γ = 1, φ_max_ratio = 1 + n_vol = 1,1667, c_e absoluto) e o S3A rodado no V12 (γ = 1, φ_max_ratio = 1,05, c_e de S3) não são o mesmo conjunto; a auditoria r3 do V01 registra que o `vf_v_RH` de S3A em `ce_fisico.json` usa φ_max_ratio = 1,05. A decisão do autor descreve a antiga S3 como "γ = 1, φ_max_ratio = 1 + n_vol" (`00_mapas/DECISAO_AUTOR_gamma_diss.md`, item 2), o que vale para a leitura A do V06, mas não para o S3A de `conjuntos.json` (`V01_ancoras/resultados/auditoria_r3.md`, ressalva de S3A).

A decisão do autor de 9/10/2026 lê γ_diss como a fração carbonática da rocha (Wang et al., 2022): do volume r_d de rocha desagregada, só a fração γ entra em solução como M, e o restante origina os finos; c_e é volume de mineral dissolvido por volume de salmoura. O poro criado por volume de salmoura é então c_eq/γ, um fator de desagregação 1/γ = 23,81 que é hipótese de modelo, fora do alcance do PHREEQC (classe E; `S3_fator_desagregacao_1_sobre_gamma` em V01). A tabela de conjuntos da matriz (seção 2.4) ficou desatualizada nesse ponto; a mudança está declarada no V01 (desvio 16). Os resultados armazenados do V12 anteriores à revisão r3 chamavam de "S3" o que hoje é S3A; o V12 foi refeito e renomeado na r3.

### 2.3 Unidades e bases

| Grandeza | Base no saltfines | Valor ou relação (fonte) |
|---|---|---|
| C, Y, A, M, P | por volume poroso | `MATRIZ_VALIDACAO.md` 2.5 |
| Sa, Sf, D, N | por volume total | idem |
| salinidade da salmoura | ω = Y/S_l (o diagnóstico `omega` satura em 1 nas células secas) | idem |
| sal em volume de cristal | ω = m·V_hal/V_b(m), V_hal = 58,4428/2,165 = 26,99436 cm³/mol | V01 LEIAME, seção 4 |
| volume de salmoura por kgw (pitzer, 50 °C, 150 atm) | 1059,64 (sem CO₂); 1088,26 (saturada em CO₂); 1147,23 cm³ (saturada em halita) | V01 LEIAME, seção 4; `mapa_unidades.json` |
| c_g | aparente (1 − v_b0/v_bCO2) = 0,026302 ou volume de gás n_CO2·V_m,CO2/V_b = 0,048649 | V01, `razoes.csv` |
| c_w | y·V_w/V_m,gás = 0,0015588 (forma exata c_w/(1 − c_w) = [y/(1 − y)]·V_w/V_m,CO2: 0,0015564; V_m de Peng-Robinson) | V01 LEIAME, seção 4 |
| c_e | (Ca_eq − Ca_form)·V_cal/V_b = 0,0011720 (V_cal = 36,9 cm³/mol, V_b = 1089,84 cm³/kgw) | V01 LEIAME, 4.1 |
| comparações de secagem | CO₂ acumulado por kg de água, ou G em volumes de gás seco por volume inicial de salmoura | V07, V09 |
| tempos | perfis em t_n, efluente do saltfines em t_n − dt/2, do PHREEQC em (n + ½)dt_P | `MATRIZ_VALIDACAO.md` 2.5; verificado em V02 |
| PVI | u·t/(φ₀·L), porosidade inicial e domínio inteiro (L = 100) | idem |
| Courant por portador | Cr_X = u·ψ_X·dt/(φ·dx); α_num,X = dx(1 + Cr_X)/2 | idem; verificado em V02 |

### 2.4 Classes de erro

| Classe | Critério (`MATRIZ_VALIDACAO.md` 2.6) |
|---|---|
| D, discretização | cai na ordem esperada com dx, dt ou τ pela metade |
| S, solver (tolerância da iteração não linear) | o erro cai com a tolerância de parada do Newton (`snes_rtol`, `snes_atol`), sem mudar a física, e não cai com dx, dt ou τ; acrescentada pelo autor em 13/10/2026 (`MATRIZ_VALIDACAO.md`, seção 9); não reprova o teste para a regra 2.7 |
| M, modelo ou código | sobrevive ao refino e contradiz a forma fechada da própria lei do saltfines |
| C, calibração | o saltfines reproduz a própria forma fechada mas não o PHREEQC, e a diferença some ao trocar S0 por S1/S2 |
| E, estrutural | diferença prevista analiticamente por um efeito que o PHREEQC tem e o saltfines não (a_w, Ca_eq não linear, volume aparente × de cristal, poro ocupado por halita); reportada, não reprovada |

Na prática os testes precisaram de rótulos adicionais, todos declarados nas notas dos `veredito.json`: `spec` (desvio de especificação: a referência ou a premissa da matriz está errada; V03), `none [ferramenta]` (V01, dpH, hoje informativo por decisão D1), `none` com grupo ou nota de desvio de especificação (V06, V08, V11) e `none [H3]` (V10, diluição com φ variável); o rótulo provisório `D [solver]` que V07 e V12 usavam para o piso de balanço foi substituído pela classe S (decisão D3, 13/10/2026). A classe S é a que recebem as reprovações de piso do solver (V02, V04, V05, V07, V08, V10, V11, V12) e, no V07, uma linha registrada; cada linha reclassificada traz o campo `decisao` (classe e `passou` anteriores, evidência demonstrada ou atribuída; tabela 4.3). A tabela mestra (`resultados_gerais/tabela_mestra.csv`) mantém a classe gravada e acrescenta `classe_falha` normalizada; as reprovações sem classe D/S/M/C/E aparecem como "sem classe" com o grupo entre parênteses. Em vários testes a coluna de classe também marca a categoria de verificações aprovadas (V01, V06, V08, V09, V11; por exemplo C nas razões de calibração e M nas verificações de código) ou registradas (por exemplo "M [codigo]" e "C [cadeia]" no V07; contagem na última coluna da tabela 4.1); isso não indica falha.

### 2.5 Regra 2.7 (encadeamento da escada) e como foi aplicada

A matriz estabelece (seção 2.7, texto de 07/10/2026): V01 reprovado, para tudo; V02 ou V03 reprovados, nenhuma comparação de frente (V04 a V06, V09 a V11) é interpretada; V07 reprovado, as conclusões de sal de V09, V10 e V12 ficam suspensas; V09 e V10 alimentam V12, e V10 fornece o perfil de Sa para V11. As decisões do autor de 13/10/2026 (matriz, seção 9; seção 6.0 deste relatório) fixam como a regra é aplicada: **só uma falha de classe M de código ou modelo, de um teste que verifica o código, aciona a regra 2.7**; uma reprovação de classe S ou D não reprova o teste; falhas C, E e sem classe nunca a acionaram. A síntese traz a coluna "M que aciona a regra 2.7" (tabela 4.1): zero em todos os testes.

1. **V01.** Reprovava `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³), falha de ferramenta que pela letra da regra interrompia a escada. As demais grandezas de ferramenta (densidade, a_w, CO₂, ω, m_sat) passam a 10⁻⁵, e o pH não entra em nenhuma equação do saltfines nem em nenhum mapeamento de V02 a V12 (V01 LEIAME, seção 8). **Decisão D1:** o pH é grandeza informativa, registrada sem critério de aprovação; o V01 deixa de interromper a escada. A única reprovação restante do V01, `razao_c_e_dolomita_abs`, é de classe C.
2. **V02 e V03.** V02 reprova critérios de "precisão de máquina" que são mecanismos do Newton (cinco linhas, classe S desde D3, antes M) e as linhas literais com G_P = 10⁻³ (classe E); V03 reprova três ordens de convergência (classe D, pré-assintóticas). **Decisão D2:** o autor confirmou a proposta do executor do V02 e as comparações de frente de V04 a V06 e V09 a V11 são interpretadas com as ressalvas do V02, do V03 e do V06 (seção 1.2), com a pendência aberta dos cortes de passo da configuração DEF do V06. O V06 e o V11 já traziam as suas seções de interpretação nessa condição (V06 LEIAME, 1.1; V11 LEIAME, seção 1).
3. **V07, depois do diagnóstico do solver.** Até a revisão 4 o salt_err do V07 (4·10⁻¹⁰) era classe M e a suspensão valia como escrita. A revisão 5 demonstrou que ele é tolerância do Newton e propôs o rótulo D [solver] com o levantamento da suspensão. A auditoria r5 apontou que isso contrariava a matriz, que atribui M à falha do salt_err, e que a definição de D (cai com dx, dt ou τ) não cobre a tolerância da iteração não linear. A revisão 6 passou o rótulo e o levantamento a propostas pendentes, e a auditoria r6 confirmou, acrescentando que a ratificação precisaria cobrir também a leitura de que falhas D (o critério do início da cristalização como escrito) não tornam V07 reprovado, porque a regra diz apenas "V07 reprovado" (`V07_celula0D/resultados/auditoria_r6.md`, ponto 5.1). **Estado atual (decisão D3):** o autor criou a classe S, rotulou o salt_err como S (evidência demonstrada pelo patch P3) e decidiu que uma reprovação S ou D não reprova o teste; **o V07 não está reprovado e as conclusões de sal de V09, V10 e V12 não estão suspensas.**
4. **Inconsistência entre testes (resolvida).** O V10 descrevia o piso de salt_err como `snes_atol`, o início da cristalização do V07 como falha M e as reprovações do V03 como E e none (hoje 3 D); o V09 não mencionava o V07. O V07 (seção 7, "Escada", item b) e a auditoria r6 (ponto 5.9) registravam a inconsistência. Os LEIAME de V03, V07, V09, V10 e V12 (e os de V01, V02, V04, V05, V06, V08, V11) receberam em 13/10/2026 a entrada "Decisões do autor" no histórico de revisão, com os textos corrigidos; essas revisões são posteriores às auditorias vinculantes e não foram reauditadas (coluna 5 da tabela 4.2).

### 2.6 Patches de tempo de execução

Nenhum arquivo do pacote foi editado. As intervenções em tempo de execução estão em `harness_saltfines.py` e são documentadas no cabeçalho de cada script que as usa:

- **P1** (`build_model(..., inlet=..., initial=...)`): troca temporariamente o fluxo de entrada ou o estado inicial uniforme de entradas de `saltfines.equations.EQUATIONS` durante a construção do `Model` e restaura os módulos ao sair. Muda condições de contorno e iniciais, não equações. Com P1 os balanços vêm de `balances_with_inflow`, porque `Model.balance_errors()` ignora o influxo alterado.
- **P2** (`set_state`): grava valores nas `Function` do `Model` depois de construído e reinicia as referências de balanço. Serve para cargas de sal retido e salmoura residual (V05, V07, V08, V09, V11).
- **P3** (`tight_solver`, `tight_build`): substitui `saltfines.model.SOLVER_PARAMETERS` por uma cópia com `snes_rtol` e `snes_atol` menores antes da construção do `Model` e restaura ao sair. Só muda o critério de parada do Newton; equações, fechamentos, discretização e protocolo de dt ficam iguais. Usado apenas nas repetições de diagnóstico de V07 e V12 (`roda_solver_tight.py`); as baterias armazenadas usam o padrão do pacote. O nível L9 (padrão) reproduz as baterias armazenadas bit a bit, e a auditoria r5 reproduziu os seis níveis por outro caminho (`snes.setTolerances` depois da construção, sem P3), também bit a bit.
- **Outras intervenções equivalentes, declaradas nos testes:** V08 troca a tolerância por uma função própria (`reator.tol_solver`, equivalente a P3) só nas rodadas de `reator_tol/`; V01 injeta um backend do CLI em `saltfines.chemistry.phreeqc` (`pqcli.install`) só para regenerar a tabela de salmoura; V10 e V12 envolvem o método `step` da instância para ler o estado após cada passo, sem alterar a marcha (a reprodução do histórico v3 é exata, diferença 0,0). As auditorias de V02, V05 e V07 apertaram a tolerância do SNES em rodadas próprias (`setTolerances` na instância), fora dos resultados do teste.

---

## 3. Método de garantia de qualidade

1. **Mapas (wf1).** Quatro leitores independentes mapearam o modelo (`00_mapas/M1_modelo_saltfines.md`), a bateria PHREEQC (`M2_bateria_phreeqc.md`), a química e as ferramentas (`M3_quimica_e_ferramentas.md`) e os resultados existentes (`M4_resultados_existentes.md`).
2. **Painel de desenho (wf1).** Três projetistas com ênfases diferentes (termodinâmica, numérica e mecanismos) propuseram planos de teste, consolidados na matriz (`00_mapas/MATRIZ_VALIDACAO.md`, com a versão estruturada em `matriz_validacao.json`). A seção 7 da matriz registra o que foi fundido ou descartado e por quê; a seção 5, as correções de mapeamento feitas sobre os planos.
3. **Implementação (wf2).** Um executor por teste escreveu as entradas PHREEQC (ASCII, conferidas por `../00_ferramentas/checar_pqi.py`, fora da pasta da validação; resultado em `resultados/checagem_pqi.json` de cada teste, com três exceções: no V05 a checagem é feita dentro de `gera_pqi.py` e o registro é `pqi/manifesto_pqi.json`; no V09 o arquivo é `resultados/pq_checagem_pqi.json`; o V12 não tem entradas PHREEQC), o harness, as métricas e o LEIAME, com a regra de não editar o pacote, a bateria nem os resultados armazenados, e de fixar critérios antes de ver os resultados (os critérios fixados depois estão declarados como tais nos desvios de cada LEIAME).
4. **Auditorias adversariais (wf2, wf3 e diagnóstico do solver).** Cada auditor: conferiu a conformidade com a matriz e os desvios declarados; rederivou unidades, bases e formas fechadas; reexecutou entradas PHREEQC e, em vários casos, rodadas do saltfines (com reprodução bit a bit); recalculou as métricas-chave com código próprio, sem importar o `compara.py` do executor; e verificou se as classes e as aprovações seguiam a convenção e se algum critério foi ajustado ao resultado. Em vários testes o auditor escreveu reimplementações independentes do esquema (V04 `myref.py`, V05 `esq.c` e uma solução MUSCL de 2ª ordem do modelo contínuo, V02 um DG0 próprio, V11 uma teoria de 1ª ordem em P₀). Esses scripts de V02, V04, V05 e V11 ficaram no rascunho das sessões de auditoria e não estão na pasta da validação; estão descritos nos relatórios (`V04_filtracao/resultados/auditoria_r1.md`, `V05_redissolucao/resultados/auditoria_r3.md`, `V02_tracador/resultados/auditoria_r2.md`, `V11_captura_amplificada/resultados/auditoria_r2.md`). Os scripts das auditorias de V03, V07 e V12 estão guardados em `resultados/auditoria_r*_scripts/` desses testes. Os pontos materiais voltavam ao executor, que corrigia e registrava a resposta no histórico do LEIAME; o ciclo se repetia até uma auditoria sem ponto material, exceto no V06, cuja última correção (só de texto) não foi reauditada.
5. **Complementos (wf3).** Correções das rodadas 3 de V07 e V10, aplicação da decisão do autor sobre γ_diss (V01, V06 adendo W, V12 r3) e reauditorias.
6. **Diagnóstico do piso do solver.** Revisões 5 e 6 do V07 e r4 e r5 do V12, auditadas em conjunto (`V07_celula0D/resultados/auditoria_r5.md` e `auditoria_r6.md`).
6a. **Decisões do autor (wf6, 13/10/2026).** Aplicação de D1 a D3: seção 9 da matriz; `comum/aplica_decisoes.py` (regras, evidência e fonte de cada linha reclassificada, chamado por `comum/vcomum.py` a cada linha gravada, de modo que todo `compara.py` reproduz a classificação, e executado por `roda_tudo.py` antes da síntese); `compara.py` de V01, V07, V10 e V12 com as notas atualizadas; LEIAME e `veredito.json` dos testes; regeneração das tabelas, do painel e deste texto.
7. **Relatório (wf5).** Tabela mestra, painel, script de reexecução e este texto, submetido a rodadas de crítica de completude e exatidão; as rodadas 1 e 2 e as respostas a elas estão em `resultados_gerais/critica_relatorio_r1.md` e `critica_relatorio_r2.md`.

**Regra da auditoria vinculante.** Vale a última auditoria que cobre o teste; nenhum veredito deste relatório é melhor que o dela. Um veredito "confirmado" significa que a auditoria reproduziu os números e aceitou mapeamentos e classes; não significa aprovação do teste. Onde o LEIAME foi alterado depois da auditoria vinculante (V06, só texto; e, desde 13/10/2026, todos os testes que receberam a entrada "Decisões do autor"), isso está indicado. As rodadas por teste estão na tabela 4.2.

---

## 4. Tabela-resumo e visão geral

As três tabelas abaixo são copiadas de `resultados_gerais/tabela_resumo.md`, gerado por `comum/gera_tabela_mestra.py` a partir dos `veredito.json` e dos relatórios de auditoria. A tabela com uma linha por métrica (1312 linhas, com valor, referência, critério, classe gravada, classe normalizada, nota e arquivo de origem) é `resultados_gerais/tabela_mestra.csv`.

### 4.1 Contagens por teste (`resultados_gerais/tabela_resumo.md`, seção 1)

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

### 4.2 Auditorias (`resultados_gerais/tabela_resumo.md`, seção 2)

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

### 4.3 Linhas reclassificadas pelas decisões do autor (`resultados_gerais/tabela_resumo.md`, seção 3)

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

![Figura 1](resultados_gerais/figuras/painel_validacao.png)

*Figura 1 (`resultados_gerais/figuras/painel_validacao.png`, gerada por `comum/gera_painel.py`). (a) Linhas de veredito por teste: aprovadas, reprovadas e registradas. (b) Reprovações por classe, lidas do campo `classe_falha` da tabela mestra; a classe S (solver) é a acrescentada pela decisão D3 do autor (matriz, seção 9; nota ¹ da tabela 4.1). (c) Razão declarado/físico das constantes de fechamento, eixo logarítmico, com a banda de V01 (`V01_ancoras/resultados/razoes.csv`); para c_e há duas linhas, a banda de `razoes.csv` (8,75 a 12,82) e a banda de S3 (`conjuntos.json`, 9,65 a 12,90; largura de 33,4 % em c_e), que combinam variantes diferentes (nota ¹ da tabela 1.3). (d) skin_k em PVI 0,35 (800 células, protocolo v3) para S0, S1, S1g, S2, S3 e S3A (`V12_ponta_a_ponta/resultados/historico.csv`), com a banda de fechamento onde ela foi definida (S2 e S3; `metricas.json`).*

### 4.4 Aplicabilidade dos fechamentos frente aos dados termodinâmicos

As Figuras 2 a 7 põem as constantes do modelo (conjuntos S0 a S3) sobre os dados termodinâmicos de que elas deveriam sair: o PHREEQC 3.8.6 com `pitzer.dat`, as medidas compiladas por Spycher et al. (2003) e o modelo de Spycher e Pruess (2005). Os dados vêm de arquivos já auditados (V01, V07, V12 e os grupos A1 e B6 da bateria) e de duas varreduras novas do PHREEQC, feitas por `comum/termo_dados.py` com as definições de fechamento do V01 (`V01_ancoras/gera_pqi.py::ancoras` e `compara.py::deriva`, sem reimplementação):

- a janela de temperatura e pressão na salinidade do modelo, `resultados_gerais/termo/termo_TP.csv` (30 pontos);
- o equilíbrio da calcita contra o CO₂ dissolvido em lote fechado, `resultados_gerais/termo/termo_carbonato.csv` (34 frações, `pitzer.dat` e `phreeqc.dat`). O lote reproduz o Ca do lote de linearidade do V06 nas quatro frações a 10⁻⁶.

As figuras são geradas por `comum/figuras_termo.py`. O script confere por asserção os valores já publicados (G₉₉ do PHREEQC = 665,44 no V07; razão de Ca do V06 em x = 0,25, 0,6788; x_D igual ao x_dry30 do V12) e grava os números citados nesta seção em `resultados_gerais/termo/numeros_figuras.json`. As mesmas figuras, em PDF, estão na tese, nas Figuras 3.3, 3.5, 3.6, 3.8, 3.9 e 3.12.

Uma auditoria independente em duas rodadas (`resultados_gerais/termo/auditoria_figuras_termo.md` e `auditoria_figuras_termo_r2.md`) reproduziu os números e as figuras e conferiu a janela T × P com uma entrada do PHREEQC escrita do zero. Ela apontou três correções de apresentação, todas feitas nesta versão:

- na Figura 7(b), o c_w do S1 estava dividido pela constante do S2, embora o S1 rode com o c_w declarado;
- o rótulo do S0 cobria a legenda da Figura 2(c);
- o trecho inicial da curva do PHREEQC na Figura 5(a) era um artefato do eixo logarítmico.

Dos pontos menores, incorporei estes:

- a base de CO₂ dos casos de campo;
- a conversão de ω pelo caminho com CO₂;
- a explicação da diluição;
- o eixo do carbonato em χ/c_g;
- o ponto final do caminho;
- as contagens e o viés de y_H₂O;
- a curva do caminho do V01 na Figura 2(c);
- a legibilidade da janela;
- o x_D interpolado;
- a opção `--num`.

As rodadas do modelo na Figura 5(a) ficam em traço cheio, como na figura de skin da tese; o traço interrompido continua reservado às constantes e às formas fechadas. A segunda rodada confirmou as três correções e apontou um erro novo no texto da tese: o fator 1,128 da célula isolada estava apresentado como efeito integrado na frente 1D. O texto foi corrigido na tese e reproduzido acima. Os pontos menores da segunda rodada também foram incorporados.

![Figura 2](resultados_gerais/figuras/termo_referencia.png)

*Figura 2. O PHREEQC como referência.*

- *(a) Fração molar de CO₂ em água: 50 medidas entre 40 e 100 °C, desvio absoluto médio de 1,84 % sobre as 46 com P ≥ 45 bar.*
- *(b) Água na fase rica em CO₂ (Peng–Robinson): 50 medidas, desvio absoluto médio de 8,32 % sobre as 43 com P ≥ 45 bar. O viés depende da temperatura: −3,6 % a 50 °C e +13,8 % a 75 °C.*
- *(c) CO₂ dissolvido contra a molalidade de NaCl a 50 °C e 150 bar. O `pitzer.dat` fica a até 7 % do modelo de Spycher–Pruess com os coeficientes de atividade de Duan–Sun ou de Rumpf até 5,7 mol/kg; o `phreeqc.dat`, a até 15 %. A constante c_g do S1 equivale a 0,807 mol/kg na salinidade do aquífero, igual ao PHREEQC por construção, e a 0,871 mol/kg na saturação de halita, onde o caminho do V01 (fase CO₂ pura, 150 atm, linha fina com pontos) dá 0,439. A do S0 equivale a 5,69 mol/kg, sete vezes a solubilidade.*
- *Fontes: `01_equilibrio_CO2_salmoura/resultados/A1_exp_agua_pura.csv` e `A1_grade_CO2_salmoura.csv`.*

![Figura 3](resultados_gerais/figuras/termo_caminho.png)

*Figura 3. Fechamentos ao longo do caminho de evaporação a 50 °C e 150 atm (`V01_ancoras/resultados/caminho_evaporacao.csv`).*

- *O c_g aparente cai de 0,0263 a 0,0134 até o último ponto não saturado do caminho com CO₂ (m = 6,18); ali o S1 fica 1,96 vez acima do valor físico. As âncoras do V01 (50,2 % para c_g e 18,3 % para c_w, seção 1.3) usam a saturação sem CO₂ (m = 6,32) e, para c_w, o GAS_PHASE direto: são os mesmos efeitos com outro ponto final.*
- *O c_w cai 18,1 % (de 0,00156 para 0,00128) pelo efeito de a_w, e os pacotes de gás do V07 conferem o fechamento y ∝ a_w.*
- *O sal dissolvido sobe até c_s = 0,149, que o S1 reproduz.*
- *As constantes declaradas ficam fora de toda a curva.*

![Figura 4](resultados_gerais/figuras/termo_janela.png)

*Figura 4. Janela de 35 a 100 °C e de 75 a 300 bar na salinidade do modelo (`termo_TP.csv`).*

- *Faixas: c_s de 0,147 a 0,155, c_g aparente de 0,0142 a 0,0315, c_w de 2,2·10⁻⁴ a 5,4·10⁻³ e c_e de 6,1·10⁻⁴ a 1,5·10⁻³.*
- *Nenhuma constante declarada cai na faixa do seu fechamento em ponto algum da janela.*
- *Os casos de campo da bateria (B6) estão cada um na própria temperatura, pressão e salinidade. O c_w vai de 2,0·10⁻⁴ (Ketzin) a 4,9·10⁻³ (Snøhvit); o c_g aparente, de 0,0141 (P&M, 5,7 mol/kg) a 0,0385 (Utsira), calculado com o CO₂ da salmoura saturada com fase pura (`mCO2_eqphase`), que é a base do volume por kgw do B6.*
- *Entre 35 e 65 °C as isóbaras de 75 e 100 bar cruzam a região quase crítica do CO₂, onde a densidade da Peng–Robinson difere da de Span–Wagner de −8 % a +3,5 % (00_LEIAME_GERAL.md, 5.1).*
- *Os valores calibrados valem para 50 °C e 150 atm: c_w varia 25 vezes dentro da janela.*

![Figura 5](resultados_gerais/figuras/termo_secagem.png)

*Figura 5. Célula 0D a 50 °C e 150 atm.*

- *(a) Água retirada contra o CO₂ seco injetado por volume inicial de salmoura. Para retirar 99 % da água:*
  - *o PHREEQC (B3) precisa de G = 665,4;*
  - *o S2 (c_w físico), de 577,2, ou 0,867 do PHREEQC, que é o efeito de a_w (classe E);*
  - *o S1 com c_w declarado, de 10,34 (1/64,4);*
  - *o S0, de 8,16 (1/81,5).*
- *(b) Halita contra o volume de salmoura retirado. O ramo do S1 coincide com o PHREEQC (B1), com início em f_V = 0,562 e teto de 0,0651. O S0 começa em 0,50 e termina em 0,13, o dobro.*
- *Fontes: `V07_celula0D/resultados/phreeqc_derivados.json` e `series/`.*

![Figura 6](resultados_gerais/figuras/termo_carbonato.png)

*Figura 6. Equilíbrio da calcita contra o CO₂ dissolvido, em lote fechado a 50 °C e 150 atm. É o análogo da salmoura monofásica à frente da frente de CO₂ (`termo_carbonato.csv`).*

- *O equilíbrio é côncavo, com expoente médio de 0,48 entre 1 % e 100 % da saturação.*
- *O eixo é χ/c_g na base aparente do modelo. O lote adiciona o CO₂ em frações molares x da quantidade de saturação, e χ/c_g = x(v_b0 + n_sat V̄)/(v_b0 + x n_sat V̄) fica até 2,7 % acima de x.*
- *Normalizado pela saturação, vale 0,645 (salmoura de formação) e 0,688 (salmoura sem Ca, convenção do V06; 0,679 em Ca e em fração molar) em χ/c_g = 0,25, e 0,366 e 0,433 em 0,07.*
- *O fechamento linear do S3 subestima a capacidade 2,6 vezes em 0,25 e 5,2 vezes em 0,07.*
- *O c_e declarado superestima o equilíbrio acima de cerca de 0,3 % da saturação (cruzamento em χ/c_g = 0,0033).*

![Figura 7](resultados_gerais/figuras/termo_perfis.png)

*Figura 7. Salinidade local dos perfis simulados (V12: S2 em PVI 10, 400 células; S1 em PVI 0,35, 800 células).*

- *A distância é normalizada por x_D, o cruzamento interpolado de S_ℓ = 0,30 (2,971 no S2 e 4,604 no S1, iguais ao x_dry30 do V12).*
- *À frente da frente seca, ω/c_s vale 0,397 no S2 e 0,404 no S1, abaixo do valor inicial de 0,438. A salmoura se dilui pelo CO₂ dissolvido e, nestas duas rodadas, pelo poro que a dissolução da calcita abre com o c_e = 0,015 e o γ = 0,042 declarados, herdados do S0 (φ/φ0 → 1,05; acoplamento φ–concentração da seção 6.9). Com o c_e físico do S3 a salmoura à frente fica 1,9 % acima da salinidade do aquífero (ω/c_s = 0,4465, φ/φ0 = 0,967, rodada A_S3_N1000 em PVI 0,3). Ali as constantes calibradas valem a menos de 4 % (máximo de 3,6 % no S2, lido sem o recorte da figura: `perfis_*_cg_sem_recorte_max_adiante`; S3 em `perfis_S3_omega_sobre_omega0_adiante`).*
- *A saturação só é atingida na célula que está secando, uma célula em cada rodada. Ali o c_g físico vale 0,511 da constante nas duas rodadas, e o c_w, 0,827 da constante no S2. O S1 mantém o c_w declarado de 0,08, que é 51 a 62 vezes o valor físico ao longo do caminho.*
- *A célula que seca fica supersaturada: pouco no S2 (ω/c_s = 1,05) e muito no S1 (1,94), em que a cristalização se atrasa em relação à secagem rápida.*
- *O erro dos fechamentos constantes (H7) fica, portanto, nas células onde o sal precipita. Na célula isolada ele custa o fator 1,128 no gás (V07). Numa frente 1D a célula seguinte pré-seca 12,7 %, e a frente mantém a velocidade dada pelo c_w do aquífero a 1 % do PHREEQC (V09). O fechamento constante muda a forma da frente, não a velocidade.*

---

## 5. Resultados por teste

As tabelas desta seção são cópias de `resultados_gerais/tabelas_relatorio.md`, geradas por `comum/tabelas_relatorio.py` a partir da tabela mestra; mostram só as linhas que decidem o veredito ou sustentam um achado. O veredito completo de cada teste está no seu `resultados/veredito.json` e na tabela do LEIAME.

**Dependência comum.** Pela regra 2.7 como a decisão do autor de 13/10/2026 a aplica (seção 2.5), nenhum teste está reprovado: o V01 não interrompe a escada (D1; o pH é informativo), e as leituras de V02 a V12 desta seção valem com as condições próprias de cada teste indicadas na linha "Regra 2.7" (as ressalvas de V02, V03 e V06 para as comparações de frente, D2; a classe S do piso do solver, D3). Cada tabela abaixo mostra a classe depois das decisões; a classe S traz a evidência entre parênteses.

### 5.1 V01: âncoras termodinâmicas, mapa de unidades e conjuntos (N0)

**Pergunta.** O PHREEQC CLI 3.8.6 com `pitzer.dat` reproduz a tabela de salmoura versionada no pacote (`saltfines/chemistry/reference/brine_50C_150bar_pitzer.json`) a 10⁻⁴? Quanto vale cada fechamento constante (c_s, ω₀, c_g, c_w, c_e) em cada base física, com que banda de incerteza, e quais conjuntos de parâmetros os testes seguintes devem usar?

**Lado PHREEQC.** `V01_ancoras/pqi/v01_ancoras_50C_150atm.pqi` (blocos i a vi: salmoura com e sem CO₂, saturação em halita, gás úmido sobre água, salmoura e salmoura saturada, salmoura de formação com calcita ou dolomita e CO₂ a SI −1, −2 e −3,5, seguida de equilíbrio a 150 atm), variantes a 148,04 atm e com `phreeqc.dat`, caminhos de evaporação em grade de molalidade (Δm = 0,1 e 0,025 mol/kgw) e cópias da bateria A1/A2 com só a linha `DATABASE` trocada. A tabela de 71 pontos do pacote foi regenerada com a própria `saltfines.chemistry.phreeqc.build_path`, com o CLI como backend.

**Lado saltfines e mapeamento.** Sem simulação; `unit_audit()` com as duas tabelas e o autoteste do harness (`selftest_harness.py`, código 0). Mapeamento (V01 LEIAME, seção 4): c_s = m_sat·V_hal/v_sat; ω₀ = m₀·V_hal/v_b0; c_g,ap = (v_bCO2 − v_b0)/v_bCO2; c_g,gás = n_CO2·V_m,CO2/V_salmoura; c_w = y·V_w/V_m; c_e = (Ca_eq − Ca_form)·V_cal/V_b. As bandas combinam banco, rótulo de pressão, presença de CO₂, posição no caminho de evaporação, EOS (PR e PR − 6 %) e SI(CO₂) da formação; a largura total relativa vira o piso de tolerância de V05 a V12 (`resultados/mapa_unidades.json`).

![V01, figura 3](V01_ancoras/figuras/fig3_razoes_bandas.png)

*`V01_ancoras/figuras/fig3_razoes_bandas.png`: razões declarado/físico com as bandas.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V01 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `rel_JSON` |  |  | 5.064e-05 | 0 | <= 1e-4 | aprovado |  |
| `dpH_max_caminho` |  |  | 0.004154 | 0 | registrado (informativo, sem criterio de aprovacao); criterio anterior: <= 2e-3 (absoluto) | registrado | informativo (D1) |
| `dpH_aquifero` |  |  | 0.0007451 | 0 | <= 2e-3 (absoluto) | aprovado |  |
| `e_msat` |  |  | 6.865e-07 | 6.318 | <= 1e-4 | aprovado |  |
| `e_msat_co2` |  |  | 6.053e-06 | 6.191 | <= 1e-4 | aprovado |  |
| `ponte_m_CO2` |  |  | 0.005181 | [0.003, 0.007] | em [+0.3 %, +0.7 %] | aprovado |  |
| `razao_c_s` |  |  | 1.749 | 1.749 | \|r/1.749 - 1\| <= 0.5 % | aprovado | C |
| `razao_omega_0` |  |  | 1.996 | 1.996 | \|r/1.996 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_g_aparente` |  |  | 6.083 | 6.08 | \|r/6.08 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_g_gas` |  |  | 3.289 | 3.28 | \|r/3.28 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_w_volume` |  |  | 51.32 | 51.3 | \|r/51.3 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_w_massa` |  |  | 34.45 | 34.4 | \|r/34.4 - 1\| <= 0.5 % | aprovado | C |
| `razao_c_e_calcita_abs` |  |  | 11.14 | [8, 12] | em [8, 12] (aquifero, 2 bancos x 2 pressoes) | aprovado | C |
| `razao_c_e_dolomita_abs` |  |  | 12.02 | [8, 12] | em [8, 12] (aquifero, 2 bancos x 2 pressoes) | reprovado | C |
| `S3_c_e_fisico` | S3 |  | 0.001172 | 0.015 | registrado | registrado | C |
| `S3_c_e_banda` | S3 |  | [0.001163, 0.001555] | 0.001172 | registrado | registrado | C |
| `S3_fator_desagregacao_1_sobre_gamma` | S3 |  | 23.81 | 1 | registrado | registrado | E |
| `f_star_V` |  |  | 0.5619 | 0.5 | registrado | registrado | C |
| `f_star_W` |  |  | 0.5953 | 0.5 | registrado | registrado | E |
| `variacao_c_g_caminho` |  |  | 0.5019 |  | registrado | registrado | E |
| `variacao_c_w_caminho` |  |  | 0.1831 |  | registrado | registrado | E |
| `selftest_harness` |  |  | 0 | 0 | codigo de saida 0 | aprovado |  |
<!-- /TABELA:V01 -->

**Veredito e classes.** Todas as grandezas de ferramenta usadas pelo saltfines passam: diferença máxima de 5,1·10⁻⁵ entre a tabela versionada e o CLI (c_g aparente em m = 7), m_sat a 7·10⁻⁷, ponte com a bateria a +0,518 % no CO₂ (viés de banco esperado). Duas diferenças excederam o critério literal: `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³; a diferença cresce quase linearmente com m e vale 7,5·10⁻⁴ na salmoura do aquífero), diferença de ferramenta de causa não identificada (hipótese: versão do gerador da tabela, não testada), hoje **informativa e sem critério de aprovação** por decisão D1 do autor (13/10/2026); e `razao_c_e_dolomita_abs` (12,016 fora de [8, 12] por 0,13 %, classe C, sem efeito de interrupção). Os conjuntos S0 a S3A estão em `resultados/conjuntos.json` (seção 2.2). O c_e físico de S3 é 0,0011720 (razão 12,80), com banda de 33,4 % dominada pelo `phreeqc.dat` e pelo SI da formação; sem o `phreeqc.dat` o maior desvio é +12,2 % (V01 LEIAME, 4.1).

**Auditoria.** Três rodadas (com pendência, confirmada, confirmada). A r3 (`resultados/auditoria_r3.md`) recalculou as métricas novas de S3 a partir dos `.sel` brutos, rodou no PHREEQC a variante fechada que faltava (−0,60 %, dentro da banda) e confirmou a aplicação da decisão do autor. Ela registra: "Este veredito confirma o relatório; ele não aprova V01". Pontos menores abertos: dois itens da r2 não corrigidos (um valor de f\*_V com CO₂ citado como 0,55988 em vez de 0,55989; a chave `CO2_kg_por_kg_agua_para_secar` = 430,63, que é 1/w e não (1 − w)/w = 429,63), o campo `vf_v_RH` de S3A em `ce_fisico.json` calculado com φ_max_ratio = 1,05 e a matriz desatualizada quanto a S3.

**Regra 2.7.** Decisão D1 do autor (13/10/2026): o pH é grandeza informativa, `dpH_max_caminho` fica registrado sem critério de aprovação e o V01 **deixa de interromper a escada**. O pH não entra em nenhuma equação do saltfines nem em nenhum mapeamento de V02 a V12, e as demais grandezas de ferramenta concordam a 10⁻⁵. A única reprovação restante, `razao_c_e_dolomita_abs`, é de classe C.

**O que significa para o modelo.** As constantes declaradas estão fora da física do PHREEQC por fatores de 1,75 (c_s) a 51 (c_w em volume), todos de calibração. Os fechamentos constantes não acompanham a evaporação (c_g −50 %, c_w −18 %, c_s −3,1 % com CO₂), e c_g precisa de dois valores para duas funções. O início da halita em volume de salmoura (f\*_V = 0,5619) difere do início em massa de água (0,5953): efeito estrutural da evaporação por volume (classe E).

### 5.2 V02: traçador conservativo, dispersão numérica por portador, convenção de efluente e truncamento (N1)

**Pergunta.** O transporte do saltfines reproduz o DG0 upwind implícito de referência da bateria, de modo que o único erro contra a advecção exata seja a dispersão numérica 2·α_num,X·v_X·t com α_num,X = dx(1 + Cr_X)/2, para o portador da salmoura e o do gás? A convenção de tempo do efluente dá chegada média em 1 PV? Uma rodada em [0, L′] é idêntica à de [0, L] restrita a [0, L′]?

**Lado PHREEQC.** Cópias de `03_transporte_reativo_1D/C1_tracador_degrau.pqi` com célula = dx do saltfines, `-time_step` = dx/v_X e dispersividade α_P = α_num,X (`V02_tracador/pqi/`, 21 arquivos). A rerodada local da bateria difere do CSV armazenado em 1,0·10⁻⁵, que é a resolução de impressão do arquivo.

**Lado saltfines e mapeamento.** Traçadores Y e C em salmoura (N = 50 a 400, Cr = 0,25 a 4), o portador do gás num estado bifásico congelado (P1 com finos como traçador, G_P = 10⁻⁵, 10⁻⁴ e 10⁻³), e a identidade de truncamento com os Params padrão (L = 100 contra L′ = 10). v_X = u·ψ_X/φ₀, Pe_X = 2N/(1 + Cr_X); estado bifásico conferido por Brooks-Corey independente a 1,7·10⁻¹⁵.

![V02, figura 1](V02_tracador/figuras/fig1_razao_variancia.png)

*`V02_tracador/figuras/fig1_razao_variancia.png`: |razão de variância − 1| contra N para os dois portadores. O mecanismo do Newton no traçador C está em `fig7_newton_C_virgem.png`.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V02 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `PQ_bateria_local_vs_armazenada` |  |  | 1e-05 | 0 | <= 1e-5 | aprovado |  |
| `E_ref_a_Y` |  | 400 | 2.892e-11 | 0 | <= 1e-10 | aprovado |  |
| `var_sf_sobre_ref_a_Y` |  | 400 | 1 − 1.4e-12 | 1 | \|razao - 1\| <= 1e-06 | aprovado |  |
| `t_mean_conv_a_Y` |  | 50 | 1 − 2.8e-05 | 1 | \|t_mean - 1\| <= 0.001 PV | aprovado |  |
| `ordem_L1_0_1PV` |  |  | 0.4988 | 0.5 | cada ordem em 0,5 +/- 0,1 | aprovado |  |
| `alpha_num_inclinacao` |  | 200 | 1 − 5e-10 | 1 | \|b/(dx/2) - 1\| <= 1e-6 | aprovado |  |
| `balancos_a_Y` |  | 400 | 1.419e-11 | 0 | <= 1e-12 | reprovado | S (demonstrada) |
| `E_ref_a_C` |  | 50 | 1.863e-09 | 0 | <= 1e-10 | reprovado | S (demonstrada) |
| `balancos_a_C` |  | 400 | 1.419e-11 | 0 | <= 1e-12 | reprovado | S (demonstrada) |
| `n_cuts_a_C` |  |  | 4 | 0 | = 0 | reprovado | S (demonstrada) |
| `var_ratio_b_P_gas` |  | 400 | 1 − 9.8e-05 | 1 | \|razao - 1\| <= 0.001 | aprovado |  |
| `balancos_b` |  |  | 2.514e-12 | 0 | <= 1e-12 | reprovado | S (atribuida) |
| `var_sf_sobre_ref_b_Y_sem_P_Sg0.20_0p8L` |  | 400 | 1 − 1.5e-10 | 1 | \|razao - 1\| <= 1e-06 | aprovado |  |
| `deriva_b_C_G_P_literal_1e-3` |  | 400 | 0.0008348 | 0 | <= 0.0001 | reprovado | E |
| `deriva_b_Sl_G_P_literal_1e-3` |  | 400 | 0.0006084 | 0 | <= 0.0001 | reprovado | E |
| `var_ratio_b_P_G_P_literal_1e-3` |  | 400 | 0.9901 | 1 | \|razao - 1\| <= 0.001 | reprovado | E |
| `E_ref_b_P_G_P_literal_1e-3` |  | 400 | 0.001543 | 0 | <= 0.001 (adaptado) | reprovado | E |
| `e_trunc` |  | 1600 | 4.96e-11 | 0 | <= 1e-09 | aprovado |  |
<!-- /TABELA:V02 -->

**Veredito e classes.** A lei de variância por portador, o E_ref do traçador Y, a convenção t_n − dt/2, a ordem 1/2 do erro L1, α_num = dx(1 + Cr)/2 e a identidade de truncamento (4,96·10⁻¹¹) passam. Reprovam cinco critérios de "precisão de máquina" (classe **S**, solver, desde a decisão D3 do autor de 13/10/2026; eram M), com mecanismo medido em dois pontos do Newton do pacote (V02 LEIAME, 6.5): (i) passos aceitos com zero iterações porque ‖F(Z_old)‖ < `snes_atol` = 10⁻¹¹, limite absoluto que não escala com dx, o que deixa os balanços em 1,4·10⁻¹¹ com N ≥ 200 (193 de 800 passos com N = 400); (ii) jacobiano degenerado em C = 0 (derivada nula de `clip` no UFL), que faz o Newton ativar uma célula virgem por iteração: daí o E_ref de cauda de 1,9·10⁻⁹ do traçador C e o corte do primeiro passo com Cr = 2, que precisaria de cerca de 51 iterações contra `snes_max_it` = 40. Reprovam também as quatro linhas literais com G_P = 10⁻³ (classe E): a deriva do estado de fundo é a ocupação de poro por P, prevista em primeira ordem (razão medido/previsto 1,0002 e 0,9992 em S_g = 0,35), e a matriz pede G_P = 10⁻³ e deriva ≤ 10⁻⁴ ao mesmo tempo, o que é inconsistente.

**Auditoria.** Duas rodadas (com pendência, confirmada com ressalvas menores). A r2 (`resultados/auditoria_r2.md`) reescreveu o DG0 de referência, recalculou tudo e mediu a tentativa falha com Cr = 2: 40 iterações e `SNES_DIVERGED_MAX_IT`; o limiar de corte fica entre Cr = 1,5 e 1,75. Ressalvas não incorporadas ao LEIAME: os sub-passos de dt/2 gastam 29 e 4 iterações (não 29 cada); as verificações de M1 e M2 pedidas pela matriz não foram refeitas nem declaradas como desvio; dois valores de variância dependem do estimador do segundo momento; a âncora do PHREEQC passa no limite (1 unidade no 5º algarismo de uma linha); o `balancos_b` continua atribuído por hipótese.

**Regra 2.7.** Decisão D3: as cinco linhas são classe S e não reprovam o teste (nenhuma falha M); evidência demonstrada em `balancos_a_Y`, `balancos_a_C` (auditoria r1, tolerâncias estritas: 2,3·10⁻¹⁶), `E_ref_a_C` (auditoria r1, rtol 10⁻¹³ e `max_it` 60: 2,27·10⁻¹³) e `n_cuts_a_C` (`diagnostico_newton.py` e a tentativa com Cr = 2 da auditoria r2), e só atribuída em `balancos_b`. Decisão D2: o autor aceitou a proposta do executor, e as comparações de frente de V04 a V06 e V09 a V11 são interpretadas com três ressalvas do V02: precisão de conservação de ~10⁻¹¹ (não de máquina) com N ≥ 200; custo do Newton de cerca de ln(10⁻⁹)/ln(Cr_l/(1 + Cr_l)) iterações quando uma frente entra em região com C = 0, com corte acima de Cr_l ≈ 1,5; e o fato de que apertar `snes_rtol` só resolve com `snes_max_it` maior. O V06 mostra que a condição de passo não é suficiente: a configuração DEF corta com Cr ≤ 1, por um mecanismo que o V02 não explica, e com Cr = 1 o passo inicial de A e W usa 37 e 38 das 40 iterações (`V06_dissolucao_mineral/resultados/auditoria_r6.md`, 2.1; V06 LEIAME, 1.1, item 2); esses cortes, todos fora da janela de ajuste, ficam como **pendência aberta** (D2).

**O que significa para o modelo.** O esquema de transporte é o DG0 de referência; os achados negativos estão no Newton e não no fluxo de face. A docstring de `Model.balance_errors` promete conservação à precisão da máquina, o que só vale até a tolerância do Newton (achado 6.11).

### 5.3 V03: cinética linear e Damköhler por célula, dissolução mineral e relaxação da cristalização (N1–N2)

**Pergunta.** O déficit permanente do saltfines segue a lei discreta (1 + Da)⁻ⁱ, independente de dt, e converge em 1ª ordem para o exp(−Da·i) do PHREEQC? Qual é o comprimento de reação medido na dissolução (M) e na cristalização (Y), e ele coincide com `Model.length_scales()`?

**Lado PHREEQC.** `C3_taxa_linear.pqi` da bateria e cópias com N = 50 a 400 e o mesmo k·L/v (`V03_damkohler/pqi/`); erro de 1,05·10⁻⁴ de Ca_eq contra o analítico exato nas células 2 a N. Correções de escala da bateria declaradas (números de SOLUTION 1000+, `-m0` 1000).

**Lado saltfines e mapeamento.** (a) Dissolução: d_i = 1 − M_i/c_eq,i = Π_{k≤i}(1 + Da_k)⁻¹, Da_k = φ_k·g_rock,k·dx/(u·ε), comprimento do DG0 L_fit = dx/ln(1 + Da) contra o contínuo v·ε. (b) Cristalização em salmoura monofásica: d_i = (Y_i/S_l,i − c_s)/(Y_in − c_s) = Π(1 + Da_k)⁻¹ com Da_k = φ·S_l·dx/(u·τ), comprimento v·τ/S_l. 92 rodadas, todas sem corte; P1 para o estado inicial ou a entrada.

![V03, figura 6](V03_damkohler/figuras/fig6_gamma_length_scales.png)

*`V03_damkohler/figuras/fig6_gamma_length_scales.png`: comprimento medido do perfil de M contra o informado por `length_scales()` em quatro valores de γ.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V03 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `phreeqc_vs_analitico_N50` |  | N=50 | 0.0001048 | 0.00011 | <= 1.1e-4 (2 alg. sig.) | aprovado |  |
| `a_lei_DG0_Da_local` |  | N=400 | 1.676e-07 | 0 | max\|d_i - prod(1+Da_k)^-1\| <= 1e-6 | aprovado |  |
| `a_Lfit_sobre_dx_ln1Da` |  | N=400 | 2.132e-05 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | aprovado |  |
| `a_Delta_dt_Cr0p25_vs_1` |  | N=400 | 3.86e-12 | 0 | <= 1e-8 | aprovado |  |
| `a_ordem_Lfit_dx_Da10` |  | N=200->400 | 0.8788 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | reprovado | D |
| `a_ordem_Lfit_dx_Da10_par_400_800` |  | N=400->800 | 0.9143 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | aprovado |  |
| `a_erro_L_vs_forma_fechada_Da10` |  | N=50..400 | 6.069e-05 | 0 | \|erro medido/forma fechada - 1\| <= 1e-3 | aprovado |  |
| `a_eps15_Lfit_sobre_vEps` |  | N=200 | 1.005 | 1.005 | L_fit = v eps com o vies do DG0 (1 %) | aprovado |  |
| `a_eps15_length_scales_dissolucao_vs_Lfit_gamma10000` |  | N=200 | 9950 | 1 | length_scales()[dissolucao] = L_fit (registrado) | registrado |  |
| `b_lei_DG0_Da_local` |  | N=400 | 6.222e-10 | 0 | max\|d_i - prod(1+Da_k)^-1\| <= 1e-6 | aprovado |  |
| `b_Lfit_sobre_dx_ln1Da_real` |  | N=400 | 0.0002851 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | aprovado |  |
| `b_Lfit_sobre_vtau_1mcs_menos1_Da10_matriz` |  | N=50 | 2.745 | 3.17 | igual a +4.9 %/+44 %/+317 % (1 %) | registrado | spec [ref_matriz] |
| `b_ordem_Lfit_dx_Da10` |  | N=200->400 | 0.8639 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | reprovado | D |
| `b_ordem_Lfit_dx_Da10_par_400_800` |  | N=400->800 | 0.8984 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | reprovado | D |
| `b_padrao_S0_length_scales_vs_Lfit` | S0 | N=400 | -0.004723 | 0 | <= 2 % | aprovado |  |
| `fechado_taxa_sobre_1mcs_tau` |  |  | 0.9963 | 1 | 1 +/- 2 % (a taxa vale (1 - c_s)/tau, nao 1/tau) | aprovado |  |
<!-- /TABELA:V03 -->

**Veredito e classes.** A lei do DG0 é seguida a 1,7·10⁻⁷ em (a) e a 6,2·10⁻¹⁰ em (b), sem dependência de dt (≤ 3,9·10⁻¹² e 1,2·10⁻⁹). As três reprovações são ordens de convergência de L_fit em Da alto (0,879 e 0,864 no par 200 → 400; 0,898 em (b) no par 400 → 800), classe D: o erro medido segue a forma fechada Da/ln(1 + Da) − 1 em todas as malhas (6·10⁻⁵ a 3,2·10⁻⁴), que dá exatamente essas ordens; a auditoria r2 nota que o critério 1 ± 0,1 é inatingível por construção nesse ponto da grade. Oito linhas são desvio de especificação (`spec`): a matriz usava Da = (1 − c_s)·dx/(v·τ) e L = v·τ/(1 − c_s), que valem no reator fechado (taxa medida 3,686 contra (1 − c_s)/τ = 3,70) mas não em escoamento, onde os cristais suspensos são advectados com o mesmo portador 1/S_l da salmoura.

**Auditoria.** Duas rodadas (com pendência, confirmada). A r2 reproduziu bit a bit duas rodadas novas e todas as métricas. Pontos menores: rótulos "registrado" nas linhas `spec` da tabela do LEIAME; o balanço de sal das rodadas de 800 células (1,04·10⁻¹¹) não aparece no veredito; o PHREEQC é cerca de 5,6·10⁻⁴ mais rápido que o k nominal, por causa não investigada.

**Regra 2.7.** V03 reprova três ordens de classe D (pré-assintóticas, que seguem a forma fechada). Decisão D3: uma reprovação D não reprova o teste. Decisão D2: as comparações de frente de V04 a V06 e V09 a V11 são interpretadas com a ressalva do V03 (ordens pré-assintóticas) junto com as de V02 e V06. A regra literal anterior, que impedia interpretar essas comparações, deixa de valer.

**O que significa para o modelo.** `length_scales()["dissolucao"]` informa u·ε·γ/φ₀ = v·ε·γ (2,1 nos padrões), mas o perfil de M tem comprimento v·ε (50), porque γ se cancela entre o termo de reação e a fonte de soluto (achado 6.12). O comprimento de cristalização em escoamento é v·τ/S_l, igual ao de `length_scales()` a 0,5 %. O vício do DG0 no comprimento de cristalização do caso armazenado é +9,1 % em salmoura monofásica (Da = 0,1875, `resultados/vies_caso_base.json`); no caso bifásico o Da local é φ·S_l·dx/(u·(1 − f)·τ), que não foi medido.

### 5.4 V04: filtração profunda de finos, lei discreta e viés λ·dx (N2)

**Pergunta.** O perfil permanente de finos segue a lei discreta P_i = P_{i−1}/(1 + g_i·λ·lam_amp,i·dx) para qualquer dt, com erro espacial de 1ª ordem em λ·dx contra c₀·exp(−λx)? Com b_λ > 0 (lam_amp = 1 + b_λ(Sa + Sf)/φ₀) ele converge para o PHREEQC com a mesma lei não linear? Qual o viés de penetração dos resultados armazenados?

**Lado PHREEQC.** Cópias de `05_finos_e_troca_ionica/F3_filtracao_profunda.pqi` com N = 40 a 320 e λ·L = 4 (lei de taxa em BASIC, pseudo-soluto Fn); variante amplificada com B = b_λ = 500. Faces contra e^{−λ·i·dx} a 4,1·10⁻⁹; o PHREEQC não tem erro espacial na lei linear.

**Lado saltfines e mapeamento.** Salmoura monofásica com finos injetados por P1 (G₀ = 10⁻⁶ e 10⁻⁴), 16 rodadas sem corte. O código resolve o portador ψ_fines = 1/(1 − P) e a acumulação φ·P com φ = φ₀ − Sf, que a forma fechada da matriz omite. Sf ↔ φ₀·M_ret; λ·dx igual nos dois lados. Reimplementação independente em numpy (`ref_dg0.py`).

![V04, figura 2](V04_filtracao/figuras/fig2_Rout_e_transiente.png)

*`V04_filtracao/figuras/fig2_Rout_e_transiente.png`: razão de saída contra λ·dx e transiente.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V04 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `phreeqc_faces_vs_exp` |  |  | 4.137e-09 | 0 | max_i \|c_i/(c0 e^(-lambda i dx)) - 1\| <= 5e-5, N = 40..320, 2 PV | aprovado |  |
| `e_code_literal_Cr0.5` |  |  | 9.756e-07 | 0 | e_code como escrito na matriz: max_i \|P_i(1 + g lambda lam dx) - P_(i-1)\|/c0 <= 1e-12 (4 PV) | reprovado | E |
| `e_code_com_psi_Cr0.5` |  |  | 7.325e-08 | 0 | idem com G = psi_fines P no lugar de P (4 PV) | reprovado | E |
| `e_code_explicado_Cr0.5` |  |  | 1.198e-13 | 7.325e-08 | residuo apos somar (dx/u) d(phi P)/dt (diferenca finita 3-4 PV) <= 1e-3 do residuo sem correcao | aprovado |  |
| `e_code_equacao_completa_t_ge_1p5PV` |  |  | 2.262e-13 | 0 | residuo por passo das equacoes completas de P e Sf (phi, psi, g, lam_amp reconstruidos) <= 1e-12, t >= 1,5 PV… | aprovado |  |
| `R_out_literal_g1` |  |  | 1.553e-05 | 0 | \|P_N/(c0 e^-lambda L) / [(1 + lambda dx)^-N e^(lambda L)] - 1\| <= 1e-8 (forma literal, g = 1) | reprovado | E |
| `R_out_lei_g_medido` |  |  | 2.712e-06 | 0 | \|R_out/[prod_i (1 + g_i lambda dx)^-1 e^(lambda L)] - 1\| <= 1e-8, 8 rodadas, 4 PV | reprovado | E |
| `R_out_vs_ref_independente` |  |  | 5.906e-14 | 0 | \|R_out_saltfines/R_out_ref - 1\| <= 1e-8, ref = ref_dg0.py com os mesmos fechamentos (4 PV, 8 rodadas) | aprovado |  |
| `R_out_ordem_Cr0.5` |  |  | [1.022, 1.011, 1.005] | 1 | ordem de R_out - 1 em lambda dx: 1,00 +- 0,05 em cada par de malhas | aprovado |  |
| `L_p_vs_dx_sobre_ln1_lambda_dx` |  |  | 2.812e-06 | 0 | \|L_p/[dx/ln(1 + lambda dx)] - 1\| <= 1e-4 (criterio acrescentado; a matriz so pede o registro) | aprovado |  |
| `Cr_independencia_perfil_permanente` |  |  | 7.92e-14 | 0 | max_i \|G_i(Cr = 0,5) - G_i(Cr = 1)\|/G0 <= 1e-10, 4 PV, cada N | aprovado |  |
| `fines_err_in` |  |  | 8.618e-12 | 0 | \|fines_err_in\| <= 1e-12 em todas as rodadas (a e b) | reprovado | S (atribuida) |
| `fines_err_in_menos_residuo_Newton` |  |  | 6.031e-14 | 0 | \|fines_err_in - (soma dt dx sum_i (rP + rSf))/entrada\| <= 1e-12, 16 rodadas | aprovado |  |
| `b_L2_Sf_ordem_Cr0.5` |  |  | [0.9023, 0.9349, 0.9407] | 0.8 | ordem do par fino (160-320) >= 0,8; pares 40-80, 80-160, 160-320 reportados | aprovado |  |
| `b_L2_Sf_extrapolada_Cr0.5` |  |  | 0.0005911 | 0 | \|2 d(320) - d(160)\| <= 1 % (Richardson de 1a ordem) | aprovado |  |
| `vies_Lp_resultados_armazenados` |  |  | 0.04551 | 0 | lambda dx/ln(1 + lambda dx) - 1 (lambda = 0,5) igual aos valores da matriz a 0,05 ponto percentual | aprovado |  |
<!-- /TABELA:V04 -->

**Veredito e classes.** A lei de captura do código, escrita com os seus próprios fechamentos, é satisfeita a 2,3·10⁻¹³ por passo e a 10⁻¹¹ contra a reimplementação independente; o erro contra c₀·e^{−λx} é espacial (independência de Cr a 8·10⁻¹⁴) e de ordem 1,02; 1,01; 1,005. Com b_λ = 500 a diferença para o PHREEQC cai com ordem 0,94 e o extrapolado de 1ª ordem é 0,06 %. Reprovam seis formas literais da matriz (classe E no `veredito.json`; a auditoria observa que são, na natureza, desvio de especificação, porque omitem ψ, φ(t) e g_pore do próprio saltfines) e o balanço de finos a 8,6·10⁻¹² (classe S desde D3, antes M; evidência atribuída), reproduzido a 6·10⁻¹⁴ pelo resíduo do Newton acumulado (`snes_atol` sobre o resíduo escalado pelo piso `_ESCALA_MIN` = 10⁻⁶).

**Auditoria.** Uma rodada, confirmada (`resultados/auditoria_r1.md`), com reexecução bit a bit de quatro rodadas e reimplementação própria. Pontos menores: o rótulo E das formas literais contraria a convenção (E não reprova); a explicação do e_code literal está na célula de entrada; a linha `R_out_N40_1p2063` passa pelo arredondamento da referência; o viés de +3,1 % para o v3 é um limite inferior, porque o v3 tem b_λ = 5 e λ efetivo maior que 0,5.

**Regra 2.7.** A reprovação restante de código, `fines_err_in`, é classe S e não reprova o teste (D3; evidência atribuída: o desvio é reproduzido pelo resíduo de Newton acumulado, sem repetição com a tolerância apertada); as seis formas literais são classe E. A comparação de frente com o PHREEQC é interpretada com as ressalvas de V02, V03 e V06 (D2). A lei verificada é de regime permanente.

**O que significa para o modelo.** O acoplamento lam_amp está correto para B·Sf/φ₀ ≤ 0,5. As formas fechadas de filtração dos textos (P_i = P_{i−1}/(1 + λ·dx)) só valem a O(P); o viés de penetração é λ·dx/ln(1 + λ·dx) − 1 ≈ λ·dx/2 (+3,1 % no v3 com λ = 0,5 e dx = 0,125), e a frente de finos chega 1/(1 + λ·dx) mais cedo que no contínuo.

### 5.5 V05: frente de redissolução de halita (N2)

**Pergunta.** Uma zona com halita retida, varrida por salmoura do aquífero ou por água doce, redissolve na velocidade de RH da própria lei do saltfines? Com o grupo adimensional casado, essa é a velocidade do PHREEQC? Com a carga física de halita, a diferença restante é o produto dos fatores estruturais previstos?

**Lado PHREEQC.** B5b/B5c da bateria a 50 °C/150 atm, advecção pura, 1 kgw de salmoura saturada por célula com `Halite 0 n` (64 entradas em `V05_redissolucao/pqi/`); frente de massa x_f(s) = Σ(n − halita_i)/n; inclinação medida a 2,6·10⁻⁴ do analítico Δm/(n + Δm) em N = 160.

**Lado saltfines e mapeamento.** Salmoura monofásica, L = 10 (e 40 e 2,5 nos diagnósticos), N = 100 a 6400, P1 para ω_in e P2 para a carga Sa₀; 70 rodadas sem corte. RH do saltfines: (v_f/v)_sf = Δc/[Δc + (Sa₀/φ₀)(1 − c_s)]; PHREEQC: Δm/(n + Δm). Modo físico: G_sf/G_PQ = (1 − Sa₀/φ₀)·(1 − c_s)·[Δm·V_hal/(v_sat·Δc)], produto do poro ocupado, do poro liberado recheado de salmoura saturada e da base de volume de Δc.

![V05, figura 6](V05_redissolucao/figuras/fig6_transitorio_refino_malha.png)

*`V05_redissolucao/figuras/fig6_transitorio_refino_malha.png`: erro de velocidade na janela da matriz contra a malha.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V05 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `vf_code_spec_brine_S1_N800` |  | N=800 | 0.007751 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2) | reprovado | D |
| `vf_code_spec_fresh_S1_N800` |  | N=800 | 0.02861 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2) | reprovado | D |
| `vf_code_dev_brine_S1_N800` |  | N=800 | 5.977e-05 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L) | aprovado |  |
| `vf_code_dev_fresh_S1_N800` |  | N=800 | 0.004278 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L) | aprovado |  |
| `vf_code_spec_max_todas_N800` |  | N=800 | 0.05099 | 0 | max abs(vf_code) (janela 0,2-0,8L) sobre as 20 rodadas de 800 celulas, tau = 0,2 | reprovado | D |
| `vf_code_dev_diagL40_S0_fresh_LS1` |  | N=1600, L=40 | 0.0003462 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do trans… | aprovado |  |
| `vf_malha_estendida_spec_fresh_S0` | S0 | N=100-3200 | 0.02936 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,2-0,8L),… | reprovado | D |
| `rel_P_max_spec` |  | N=800 | 0.05099 | 0 | max abs(rel_P) <= 1 % sobre 20 casos de modo casado (janela 0,2-0,8L) | reprovado | D |
| `rel_P_max_spec_n_PHREEQC` |  | N=800 | 0.02032 | 0 | max abs(rel_P) <= 1 % nos 12 casos de modo casado com n da lista do PHREEQC (1,6029; 3,324; 4,0), janela da m… | reprovado | D |
| `delta_estr_max_S1` |  | N=800 | -0.1614 | 0 | max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto S1, 2 influentes x 2 cargas, janel… | reprovado | D |
| `delta_estr_diagL40_S1_fresh_LS1` |  | N=1600, L=40 | -0.0005956 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se fa… | aprovado |  |
| `desvio_fisico_S1_brine_LS1` |  | N=800 | 0.04873 | 0.04066 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do pr… | registrado | E |
| `desvio_fisico_S1_fresh_LS1` |  | N=800 | 0.06744 | 0.03775 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do pr… | registrado | E |
| `desvio_fisico_S0_brine_LS0` |  | N=800 | 0.3426 | 0.3332 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do pr… | registrado | C |
| `desvio_fisico_S1_LS1_banda_V01_brine` |  | algebrico | 0.04066 | [0.02312, 0.04718] | registrado: desvio fisico previsto (S1, carga LS1) no valor central e nos extremos da banda de V01 (c_s em [0… | registrado | E |
| `S0_vs_S1_brine_LS1` |  | N=800 | 1.16 | 1.136 | razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,2-0,8L) | reprovado | D |
| `largura_vs_onda_progressiva_brine` |  | N=200-800 | -0.004383 | 0 | largura 10-90 % extrapolada (Richardson, ordem observada, N = 200, 400, 800) contra a onda progressiva analit… | aprovado |  |
| `offset_ordem_tau_brine` |  | N=800 | [1.162, 1.688] | 1 | ordem observada de abs(offset) em tau a N = 800 (0,2 -> 0,05 -> 0,0125), ambas na faixa bilateral 0,7-1,3 (fa… | reprovado | D |
| `offset_vs_onda_progressiva_tau0p0125_brine` |  | tau = 0,0125,… | 0.01177 | 0 | offset extrapolado (Richardson, tau = 0,0125, L = 2,5, N = 800, 1600, 3200 (nivel 400 so registrado)) contra … | aprovado |  |
| `salt_err_in_max` |  | N=100 | -1.495e-11 | 0 | max abs(salt_err_in) <= 1e-12 sobre todas as rodadas (balances_with_inflow); criterio da matriz mantido e rep… | reprovado | S (demonstrada) |
| `phreeqc_inclinacao_N160` |  | N=160 | 0.0002569 | 0 | abs(v_f/v medido (ajuste 0,2-0,8N) / analitico - 1) <= 0,5 % em N = 160 (extensao da matriz) | aprovado |  |
<!-- /TABELA:V05 -->

**Veredito e classes.** A velocidade assintótica é a RH do próprio modelo: em L = 40 o erro fica abaixo de 0,24 % na janela da matriz (0,2 a 0,8 L) e abaixo de 4·10⁻⁵ % na janela final em dez dos onze casos de diagnóstico; a forma da frente é a da onda progressiva do modelo contínuo (largura extrapolada a −0,44 %). Na janela da matriz com L = 10 e τ = 0,2 o critério de 0,5 % falha (+0,775 % na salmoura e +2,86 % na água doce em 800 células), e a maioria das 38 reprovações vem desse transitório de formação da onda, classe D. A auditoria r3 mostrou, com uma solução MUSCL de 2ª ordem do modelo contínuo, que o limite contínuo na janela da matriz em L = 10 não é zero (+0,574 %, +2,09 %, +2,26 % e +8,0 % nos quatro casos), de modo que a classe D vale pelo ramo "τ → τ/2" da convenção, não pelo ramo dx. Para S1, a diferença física contra o PHREEQC é o produto dos três fatores estruturais (0,9637 × 0,8513 × 1,0595 na salmoura; +4,07 % e +3,77 % previstos, recuperados a menos de 0,02 ponto com a velocidade de L = 40), classe E; nos extremos da banda de V01 o desvio previsto vai de +2,31 a +4,72 %. Para S0 o desvio físico medido vai de +19,4 a +34,3 % na janela da matriz (+13,9 a +33,3 % com a velocidade de L = 40), classe C: a maior parte some ao trocar S0 por S1. O `salt_err_in` de 1,5·10⁻¹¹ (51 de 70 rodadas acima de 10⁻¹²) era tratado como desvio de especificação, sem classe; a auditoria r3 (seção 7) o demonstrou como tolerância do Newton (com `setTolerances` apertado o erro cai a 2,1·10⁻¹⁶), e a linha é hoje classe **S** (evidência demonstrada), pelo critério geral de D3. A lista de testes do texto de D3 não cita o V05; a aplicação a ele segue o critério do item 1 da decisão (balanço de sal demonstrado como resíduo do Newton).

**Auditoria.** Três rodadas (com pendência, com pendência, confirmada). A r3 (`resultados/auditoria_r3.md`) reproduziu as 70 séries com um resolvedor próprio em C (≤ 1,5·10⁻¹⁰ em x_f), obteve os limites contínuos acima e testou a hipótese do Newton: com o SNES apertado a (10⁻¹⁴, 10⁻¹⁵) o `salt_err_in` do pior caso cai de −1,495·10⁻¹¹ para 2,1·10⁻¹⁶. Pontos menores: a troca da classe M prevista pela matriz por D não está numerada como desvio; a regra de classe de `delta_estr` foi escolhida depois de ver um resultado; duas rodadas de L = 40 são cópias em escala de rodadas de τ pequeno.

**Regra 2.7.** Nenhuma reprovação do V05 é de classe M: as 37 de classe D são pré-assintóticas da onda de L = 10 e a de `salt_err_in_max` é classe S (D3; evidência demonstrada pela auditoria r3). O V05 não é reprovado pela regra 2.7, e as comparações de frente deste teste (velocidade de RH, posição e largura da onda) são interpretadas com as ressalvas de V02, V03 e V06 (D2).

**O que significa para o modelo.** O ramo de redissolução (`dis_susp`, `dis_ret`) e o acoplamento φ = φ₀ + D − Sa − Sf conservam sal e não deixam Y > c_s nem Sa < 0. A onda demora a se formar quando o déficit é grande frente a Sa₀/φ₀; colunas curtas precisam de L/(v_f·τ) grande. Com as constantes declaradas, a redissolução é 14 a 33 % mais rápida que a do PHREEQC com a carga física equivalente; ω_in deve ser convertido pelo volume da salmoura injetada quando ela difere da de formação (V05 LEIAME, achados 4 e 5).

### 5.6 V06: frente de dissolução de carbonato e o fechamento c_eq = c_e·χ/c_g (N2)

**Pergunta.** Com cinética rápida, a frente de dissolução do saltfines anda a v_f/v = Δc/(n + Δc), n = γ·D_max/φ₀, como a frente de calcita em equilíbrio do PHREEQC com o mesmo Δc/n? Qual leitura de γ_diss torna o mapeamento consistente? O fechamento linear em χ reproduz Ca_eq(pCO₂)?

**Lado PHREEQC.** Colunas de calcita (`V06_dissolucao_mineral/pqi/`): água de formação com calcita e CO₂(g) a SI −1, influente saturado em CO₂ a 150 atm sem Ca, um shift por passo do saltfines, uma simulação TRANSPORT por arquivo (a segunda simulação de um mesmo arquivo saiu quase sem dispersão em N = 200, anomalia contornada e não explicada). Inventário: 5 %vol de calcita (leitura A) ou n_cal = 0,0620233 mol/kgw (adendo W, leitura do autor), e colunas de diagnóstico com influente de água de formação.

**Lado saltfines e mapeamento.** Coluna monofásica de L = 5, Cr = 1, sem P1/P2. A RH de φM − γD dá v_f/v = Δc/(n + Δc); o CO₂ que enche o poro criado atrás da frente reduz C a jusante e dá RH_corr (acoplamento C–φ, não previsto na matriz). Leitura A: γ = 1, φ_max_ratio = 1 + n_vol = 1,1667 e c_e absoluto (V06 LEIAME, seção 3); tem o mesmo γ de S3A, mas difere do S3A rodado no V12 em φ_max_ratio (1,05 lá) e em c_e (seção 2.2). Leitura do autor (adendo W): γ = 0,042, c_e de S3 e inventário casado n = γ·D_max/φ₀ = 0,0021.

![V06, figura 10](V06_dissolucao_mineral/figuras/fig10_W_velocidade_da_frente.png)

*`V06_dissolucao_mineral/figuras/fig10_W_velocidade_da_frente.png`: v_f/v do saltfines (leitura do autor), RH nominal, RH_corr, o controle G1, W_cabs e as colunas do PHREEQC.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V06 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `rel_RH_A_N100` |  | 100 | -0.00137 | 0 | \|rel_RH\| <= 0.5 % | aprovado |  |
| `rel_P_A_N100` |  | 100 | -0.02176 | 0 | \|rel_P\| <= 2 % | reprovado | C |
| `rel_P_decomp_base_de_volume` |  |  | -0.02749 |  | registrado (decomposicao do residuo de rel_P) | registrado | C [mapeamento] |
| `rel_P_decomp_Ca_aberto_contra_fechado` |  |  | 0.006547 |  | registrado (decomposicao do residuo de rel_P) | registrado | C [mapeamento] |
| `rel_P_A_dCa_N100` |  | 100 | -0.1475 | 0 | \|rel_P\| <= 2 % | reprovado | C |
| `E_sf_2VP_N50` |  | 50 | 0.007343 | 0 | \|E_sf\| <= 0.5 % a 2 PV (inicio da janela da matriz) | reprovado | D |
| `E_PQ_alphanum_final_N50` |  | 50 | 0.01291 |  | registrado (sinal) | registrado | E [estrutural] |
| `lin_ratio_sf_literal_N100` |  | 100 | 0.2503 | 0.25 | \|lin_ratio - 0.25\| <= 1e-6 (leitura literal da matriz) | reprovado | sem classe (especificacao) |
| `lin_ratio_PQ_fechado_0.25` |  |  | 0.6788 | 0.25 | registrado; classe E | registrado | E [estrutural] |
| `vf_v_25pc_sf_contra_PQ` |  | 100 | -0.6379 | 0 | registrado (consequencia da linearidade) | registrado | E [estrutural] |
| `rel_RH_DEF_N800` |  | 800 | -0.04164 | 0 | \|rel_RH\| <= 0.5 % (RH nominal da matriz) | reprovado | sem classe (especificacao) |
| `rel_RH_corr_DEF_N800` |  | 800 | 0.0003917 | 0 | \|rel_RH_corr\| <= 0.5 % | aprovado |  |
| `rel_RH_corr_DEF_ordem_de_convergencia` |  |  | 2.41 | 1 | ordem da ultima dobra >= 0.8 | aprovado |  |
| `R1_razao_poro_por_volume_de_salmoura` |  |  | 265.2 | 265 | reproduz 265x da matriz a 5 %; a discrepancia em si e classe C | aprovado | C [calibracao] |
| `balanco_phiM_menos_gammaD` |  |  | 5.741e-13 | 0 | <= 1e-9 | aprovado |  |
| `W_rel_RH_N100` | W | 100 | -0.01758 | 0 | \|rel_RH\| <= 0.5 % (RH nominal da matriz) | reprovado | E |
| `W_rel_RH_corr_N100` | W | 100 | 2.084e-06 | 0 | \|rel_RH_corr\| <= 0.5 % | aprovado |  |
| `W_rel_P_N100` | W | 100 | -0.09604 | 0 | \|rel_P\| <= 2 % | reprovado | C |
| `W_PQ_vf_v_contra_RH_N50` | W | 50 | 0.3867 | 0.3891 | \|rel\| <= 0.5 % (checagem do lado PHREEQC) | reprovado | D |
| `W_fator_desagregacao_medido` | W |  | 23.81 | 23.81 | \|fator gamma - 1\| <= 1e-9 | aprovado |  |
| `W_rel_P_decomp_C_phi_1_sobre_gamma` | W | 100 | -0.01685 |  | registrado (hipotese estrutural, classe E) | registrado | E [estrutural] |
| `W_rel_P_decomp_agua_de_formacao` | W |  | -0.08323 |  | registrado (decomposicao do residuo de rel_P) | registrado | C [mapeamento] |
| `W_form_rel_P_N100` | W | 100 | -0.01258 | 0 | registrado (diagnostico) | registrado | E [mapeamento] |
| `W_cabs_rel_P_N100_diagnostico` | W | 100 | -0.01883 | 0 | registrado (diagnostico) | registrado | C [mapeamento] |
| `W_mineral_dissolvido_sf_contra_PQ` | W |  | 0.8515 | 1 | \|razao - 1\| <= 2 % (mesmo limite de rel_P; criterio meu) | reprovado | C |
<!-- /TABELA:V06 -->

**Veredito e classes.** Leitura A: a frente anda a 0,008004, igual a RH_corr a 10⁻⁴, independente de malha e de Da; contra o PHREEQC, rel_P = −2,17 % (classe C), que se decompõe em base de volume de c_e (−2,75 % em RH) e Ca de sistema aberto contra fechado (+0,65 %); com o c_e por ΔCa a frente fica 14,8 % mais lenta (C), porque o influente da coluna não tem Ca. Padrões do código (c_e = 0,015, γ = 0,042): a frente anda a 0,840 v e não a 0,877 v da RH nominal; contra RH_corr o desvio converge a zero com ordem até 2,41 (as falhas contra a RH nominal são desvio de especificação). Linearidade: o fechamento linear dá 0,25 e 0,07 onde o PHREEQC dá 0,68 e 0,43 do Ca saturado (E); a frente com 25 % do CO₂ é 64 % mais lenta no saltfines. Mistura: o PHREEQC dissolve calcita a mais sob dispersão numérica (E_PQ positivo e decrescente com N, classe E); o saltfines não tem esse efeito. Adendo W: v_f/v = 0,3517, igual a RH_corr a 10⁻⁶; contra a RH nominal −1,76 %, dos quais −1,69 % são a amplificação pelo fator 1/γ (classe E); contra a coluna C2, −9,1 a −9,6 % (classe C), dos quais −8,3 % em RH vêm de o c_e de S3 ser o excesso sobre a água de formação enquanto a coluna injeta salmoura sem Ca. Com influente de água de formação a diferença é −1,26 % (sem o fator 1/γ, +0,43 %); com o Ca absoluto fechado (`W_cabs`), −1,88 %. O fator 1/γ = 23,809524 está implementado exatamente. A reprovação `W_mineral_dissolvido_sf_contra_PQ` (0,8515 contra 1, limite de 2 % fixado pelo executor; classe C) mede a mesma grandeza nos dois códigos, volume de mineral dissolvido por volume de salmoura, e é o mesmo resíduo de c_e da classe C de `W_rel_P` (excesso sobre a água de formação contra coluna sem Ca; V06 LEIAME, 13.4). As cinco reprovações D são: `E_sf_2VP_N50` (+0,734 %), deslocamento de partida da primeira célula, que cai com N e passa em 100 e 200 células; `rel_RH_corr_DEF_N50/100/200` (+4,4, +1,9 e +0,7 %), que convergem a zero com ordem acima de 1 e passam em 400 e 800 células; e `W_PQ_vf_v_contra_RH_N50` (−0,628 %), serrilhado da taxa de dissolução do lado PHREEQC numa janela de 13 pontos, tratado como D sem convergência monótona em N (V06 LEIAME, seções 8 e 13.5). O item 3 da seção 1.1 lembra que os rótulos D de `E_sf_2VP_N50` e `rel_RH_corr_DEF_N*` são "consistentes com discretização", não convergência demonstrada à luz do V03; o D de `W_PQ_vf_v_contra_RH_N50` é convencional, vem do serrilhado do lado PHREEQC e não depende das ordens do V03.

**Auditoria.** Seis rodadas (com pendência, confirmada, com pendência, com pendência, com pendência, com pendência). A vinculante, r6 (`resultados/auditoria_r6.md`), confirmou números, classes e contagens (136 linhas: 76 / 26 / 34) e encontrou um ponto material só de texto: a seção 1.1 atribuía os cortes de dt da configuração DEF ao mecanismo de jacobiano degenerado do V02, que as medidas mostram não bastar para explicar os cortes (as tentativas com Cr = 1; 0,5 e 0,25 atingem `snes_max_it`, e W, com o mesmo γ e φ_max e c_e 13 vezes menor, não corta). O LEIAME foi corrigido depois da auditoria ("Rodada 6", 9/10/2026, 17:11), sem mudança de número, e **não foi reauditado**: o veredito vinculante continua com pendência material ("issues"). Os cortes de DEF ficam sem explicação.

**Regra 2.7.** O V06 condicionava explicitamente as seções 7, 8, 10, 13.4, 13.5 e 13.7 à decisão D2 (V06 LEIAME, 1.1); a decisão foi tomada em 13/10/2026 e essas seções valem **com as ressalvas de V02, V03 e V06** da seção 1.1 do LEIAME: conservação a ~10⁻¹¹, custo do Newton em C = 0, ordens pré-assintóticas e, do próprio V06, os cortes de passo da configuração DEF com Cr ≤ 1 (4, 2, 2, 1 e 0 cortes para N = 50 a 800, todos antes de t ≈ 0,08 e fora da janela de ajuste de v_f/v), que seguem **sem explicação e são pendência aberta**. As verificações que não comparam frente (fechamento local M/C, balanço de φM − γD a 5,7·10⁻¹³, inventário) não dependiam da regra.

**O que significa para o modelo.** O acoplamento D/M está correto. A RH da frente precisa do CO₂ do poro criado; com γ = 0,042 esse efeito é amplificado pelo fator 1/γ. A escolha de c_e depende da definição do influente: com água de formação saturada em CO₂ (caso de campo) a S3 é coerente; com salmoura sem Ca, o c_e coerente é o Ca absoluto fechado (achado 6.6). Com os padrões, o carbonato disponível é γ·D_max = 0,063 %vol, 79 vezes menos que os 5 %vol da bateria C2.

### 5.7 V07: célula 0D secando por CO₂ seco (N3)

**Pergunta.** Numa célula de salmoura residual imóvel atravessada por CO₂ seco, o saltfines começa a cristalizar em f\*_V = 1 − ω_r/c_s e termina no teto de sistema fechado φ₀·s_wr·ω_r? Quanto gás seco a célula precisa para secar, em relação às formas fechadas G_eq e G_fant? A diferença para os pacotes de CO₂ seco do PHREEQC (B3) é a soma da base de volume da água, do efeito de a_w sobre y_H₂O e da fração de sal "evaporada" pela cinética? O defeito de água é o volume fantasma?

**Lado PHREEQC.** Evaporação B1 (101 e 401 passos), halita em D1 e o B3 por pacotes de CO₂ seco a 50 °C/150 atm, com a salmoura pré-saturada em CO₂ (entradas em `V07_celula0D/pqi/`; gerador `V07_celula0D/gera_b3_50C.py`, na raiz do teste); ponte com o B3 da bateria a 60 °C a 6,8·10⁻⁵. Derivados em `resultados/phreeqc_derivados.json`: n_99 = 10 897 mol de CO₂ por kgw, G_99 = 665,4 volumes de gás seco por volume de salmoura, fator de a_w 1,1276 em relação a y constante.

**Lado saltfines e mapeamento.** Reator de duas células (só a célula 0 é analisada; identidade com 20 células a 3,3·10⁻¹⁶), P2 para a salmoura residual S_l = s_wr com ω_r = ω₀(1 − c_g), passo fixo dt = t_seca,est/1000 e refinos /2 e /4. 108 rodadas principais (S0, S1, S1co2 × c_g × c_w declarado, do aquífero e efetivo × τ_salt de 0,2 a 0,003), mais 14 de controle de alinhamento e 56 curtas de varredura em ε. Formas fechadas: f\*_V = 1 − ω_r/c_s; teto φ₀·s_wr·ω_r; G_eq = [(1 − c_w)(1 − ω_r) − c_g]/c_w; G_fant = (1 − c_w − c_g)/c_w; β = (G_seco − G_eq)/(G_fant − G_eq).

![V07, figura 7](V07_celula0D/figuras/fig7_solver_tight.png)

*`V07_celula0D/figuras/fig7_solver_tight.png`: à esquerda, |salt_err| do modelo contra o par (snes_rtol, snes_atol) nas 14 rodadas selecionadas, com o critério de 10⁻¹² da matriz; à direita, variação do inventário de sal mais a saída em cada passo contra dt·Σ(F_Y + F_A + F_Sa) do resíduo do Newton (identidade a 10⁻¹⁵).*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V07 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `onset_d_fstar_code/(abs(df_V/dt) dt) maximo` |  |  | 1.413 | 1 | d_fstar_code <= abs(df_V/dt) dt (razao <= 1), todas as rodadas (criterio como escrito; inatingivel sobre a gr… | reprovado | D |
| `onset: razao maxima nas rodadas curtas com f* fora da grade e eps pequeno (varr…` |  |  | 1.412 | 1 | razao <= 1 (criterio como escrito) com f* fora da grade; eps de 0,001 a 0,95 e dt/tau de 0,005 a 20 | reprovado | D |
| `onset: razao medida contra (1 - eps) R0(dt/tau), R0 = K (1 + r)/(K + r), desvio…` |  |  | 2.329e-09 | 0 | <= 1e-6 (limite fixado pelo executor depois de ver os dados; o resultado esta ao nivel do snes_rtol = 1e-9) | aprovado |  |
| `teto abs(Sa_final/(phi0 s_wr omega_r) - 1) maximo` |  |  | 4.334e-10 | 0 | <= 1e-9, horizonte S_l<1e-9 + max(30 tau, 3) | aprovado |  |
| `G_seco em [G_eq, G_fant]: beta minimo e maximo` |  |  | [0.0001762, 0.5461] | [0, 1] | 0 <= beta <= 1 em todas as rodadas | aprovado |  |
| `beta(tau) inclinacao log-log, tau = 0.05, 0.0125, 0.003 (combinacoes com refino…` |  |  | [0.9982, 0.9987] | 1 | inclinacao em [0.85, 1.15] (beta linear em tau), beta pelo cruzamento interpolado, dt0/4 | aprovado |  |
| `G_seco/G_eq - 1 em tau = 0.003, maximo das combinacoes` |  |  | 0.002811 | 0 | <= 0.5 % (tau <= 0.01), G_seco = primeiro passo com S_l < 1e-9 | aprovado |  |
| `ordem observada em dt do estado X(t* = t_on + tau), minimo e maximo (dt0/tau <=…` |  |  | [0.8844, 1.126] | 1 | p em [0.8, 1.3] (Richardson, 3 niveis de dt, tempo fixo comum), nas combinacoes com dt0/tau <= 1 | aprovado |  |
| `salt_err (Model.balance_errors, global) maximo` |  |  | 4.042e-10 | 0 | <= 1e-12, Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11) | reprovado | S (demonstrada) |
| `salt_err com o Newton apertado (P3: snes_rtol 1e-12, snes_atol 1e-13; 1e-12 ond…` |  |  | 2.694e-13 | 0 | <= 1e-12 (o mesmo criterio; so a tolerancia do Newton muda) | aprovado |  |
| `salt_err com atol = rtol = 1e-12 (P3, nivel L12b) em todas as 108 rodadas, maxi…` |  |  | 1.511e-12 | 0 | registrado: o par (1e-12, 1e-12) completa as 108 rodadas, mas o atol de 1e-12 deixa o pior caso 1,5 vez acima… | registrado |  |
| `salt_err contra a tolerancia do Newton, pior rodada (rtol/atol: 1e-9/1e-11, 1e-…` |  |  | [4.042e-10, 2.867e-11, 2.593e-12, 2.088e-13, 1.511e-12, 1.6… |  | registrado: o erro cai com a tolerancia do Newton | registrado |  |
| `identidade do balanco discreto de sal: max por passo de \|dt soma(F_Y,F_A,F_Sa)…` |  |  | 1.608e-15 | 0 | <= 1e-14 | aprovado |  |
| `metricas fisicas com o Newton apertado, rodadas com a mesma sequencia de passos…` |  |  | 1.79e-09 | 0 | <= 1e-7 (100 vezes o snes_rtol do padrao); limite do executor, fixado antes da analise das 108 rodadas | aprovado |  |
| `water_err da celula no fim vs volume fantasma previsto pela matriz (phi Y/w0), …` |  |  | [0.7413, 1 − 1.5e-09] | 0 | matriz: abs(water_err - phi Y(S_l=0)/w_agua0) <= 5 % do fantasma, tau > 0.01. INAPLICAVEL na 0D (erro de espe… | registrado |  |
| `defeito de agua final da celula (\|water_err\|, tau > 0.01): maximo` |  |  | 0.01727 | 0 |  | registrado | M [codigo] |
| `d_fstar_PQ, S1co2 (omega_r = omega_0) contra PHREEQC com CO2` | S1co2 |  | 3.585e-05 | 0 | abs(d) <= 0.003 | aprovado |  |
| `d_fstar_PQ, S1 com omega_r = omega_0 (1 - c_g) contra PHREEQC com CO2` | S1 (omega_r) |  | 0.01353 | 0 |  | registrado | C [cadeia] |
| `fator_aw = G_99,PQ / G_99,PQ(y constante = y0)` |  |  | 1.128 | 1.12 |  | registrado | E [entre codigos] |
| `r_ef = G_99,sf(c_w,ef)/G_99,PQ contra o fator de base da agua previsto, formula…` | S1 |  | 0.9838 | 0.9852 | abs(r_ef/previsto - 1) <= 1 %, tau = 0.003 | aprovado |  |
| `r_ef = G_99,sf(c_w,ef)/G_99,PQ contra o fator de base da agua previsto, formula…` | S1co2 |  | 0.9838 | 0.9852 | abs(r_ef/previsto - 1) <= 1 %, tau = 0.003 | aprovado |  |
| `r_aq = G_99,sf(c_w,aq)/G_99,PQ contra r_ef/fator_aw (S1)` | S1 |  | 0.8674 | 0.8725 | abs(r_aq/(r_ef/fator_aw) - 1) <= 1 % | aprovado |  |
| `r_decl = G_99,sf(c_w = 0.08)/G_99,PQ contra 1/51 (S1)` | S1 |  | 0.01553 | 0.01961 | registrado (a matriz diz apenas 'perto de 1/51'; o limite de 20 % fixado pelo executor antes de rodar deixa d… | registrado | C [entre codigos] |
| `r_decl = G_99,sf(c_w = 0.08)/G_99,PQ contra 1/51 (S1co2)` | S1co2 |  | 0.01553 | 0.01961 | registrado (a matriz diz apenas 'perto de 1/51'; o limite de 20 % fixado pelo executor antes de rodar deixa d… | registrado | C [entre codigos] |
<!-- /TABELA:V07 -->

**Veredito e classes.**
- *Código.* O teto é atingido a 4,3·10⁻¹⁰; G_seco fica sempre entre G_eq e G_fant, com β linear em τ (inclinação 0,998 e 0,999); G_seco/G_eq − 1 = 0,28 % em τ = 0,003; a inclinação do ramo é c_s a 2·10⁻⁷; o estado X(t\*) converge com ordem 0,88 a 1,13 em dt; o balanço de CO₂ fecha a 2,1·10⁻¹¹. O início da cristalização cai no passo esperado nas 178 rodadas, mas o critério como escrito (razão δ/(|df_V/dt|·dt) ≤ 1) falha (1,41, classe D): a razão é (1 − ε)·R₀(dt/τ), com ε a posição de f\* dentro do passo, relação verificada a 2,3·10⁻⁹. O critério mede a grade, não o código (V07 LEIAME, achado 7).
- *Água (H3).* O balanço de água da célula é uma identidade enquanto z < 1 (water_err ≤ 1,3·10⁻¹⁰ para τ ≤ 0,05), de modo que a previsão da matriz (water_err igual ao volume fantasma φY/w₀) não se aplica à 0D: erro de especificação, registrado sem aprovação. O defeito que existe é outro: quando o sal ainda cristaliza depois de z saturar em 1, o CO₂ fica comprimido (C_fim até 1,0080) e o defeito final φ_fim(C_fim − 1)/w₀ chega a 1,7 % com τ = 0,2 e c_w = 0,08, sem cair com dt (classe M, registrado).
- *Cadeia de calibração e entre códigos.* f\*_V de S1co2 coincide com o do PHREEQC com CO₂ a 3,6·10⁻⁵ (2,6·10⁻⁷ com o estimador por extrapolação da halita); essa coincidência é consistência da calibração de V01, não validação independente. S1 com ω_r = ω₀(1 − c_g) fica 0,0135 acima (mistura de bases, C). Com c_w efetivo o gás para 99 % de secagem fica a 1,6 % do B3 (r_ef = 0,9838 contra 0,9852 previsto pela base de volume da água); com c_w do aquífero, a 13,3 % (r_aq = 0,8674 contra r_ef/fator_aw = 0,8725), e a diferença é o efeito de a_w (E). A parcela cinética (fantasma) é nula em G_99, por uma identidade da água líquida verificada a 2,7·10⁻¹². Com c_w = 0,08, r_decl = 1/64,4 (C).
- *Cortes de passo.* 67 das 108 rodadas têm pelo menos um corte do controlador (294 cortes em 168 188 passos). Os 158 passos afetados ficam no ponto de não suavidade de Ψ, logo depois do início da cristalização (85), e na cauda depois da secagem, com o resíduo no piso numérico (73); com dt fixo o Newton falha em cerca de 1 a cada 570 passos (V07 LEIAME, 6.4 e seção 9, achado 5). Nenhuma rodada falhou.
- *salt_err.* Com o Newton do pacote o salt_err máximo é 4,04·10⁻¹⁰ (critério 10⁻¹²); o balanço de sal da célula 0 passa de 10⁻¹² em 48 de 108 rodadas no passo da secagem e em 63 em t_seca + 5τ, o horizonte literal da matriz (linha `salt_err: rodadas com ...` do veredito). Ver o diagnóstico abaixo.

**Diagnóstico do piso do solver (revisões 5 e 6; seção 6.6 do LEIAME).** Com o patch P3, só a tolerância de parada do Newton muda:
- na pior rodada (`S0_cgS_omr_cwdecl_tau0.2_d0`) o salt_err vale 4,04·10⁻¹⁰, 2,87·10⁻¹¹, 2,59·10⁻¹², 2,09·10⁻¹³, 1,51·10⁻¹² e 1,69·10⁻¹³ nos níveis L9 (padrão, 10⁻⁹/10⁻¹¹), L10, L11, L12 (10⁻¹²/10⁻¹³), L12b (10⁻¹²/10⁻¹²) e L13 (`resultados/solver_tight/resumo.json`, `escala_rtol`); a auditoria r6 acrescentou uma varredura a atol fixo de 10⁻¹³, com inclinação log-log de 1,09 entre salt_err e `snes_rtol`;
- nas 108 rodadas, o máximo cai para 2,69·10⁻¹³ com L12 (107 rodadas; a rodada `S1co2_cg0_om0_cwaq_tau0.003_d0` esgota o Newton em L12 em t = 48,57 e entra com L12b), e para 1,51·10⁻¹² com L12b em todas as 108, isto é, 1,5 vez o critério; nenhum par testado completa as 108 rodadas e atende a 10⁻¹² ao mesmo tempo;
- o erro de sal de cada passo é o resíduo com que o Newton parou (identidade a 1,6·10⁻¹⁵); com o padrão, 2,9 % dos passos terminam com ‖F‖ acima de atol (o que só o rtol permite) e carregam 96,5 % da deriva positiva;
- a física não muda além da tolerância: nas 76 rodadas com a mesma sequência de passos, nenhuma métrica física (início, instante e gás da secagem, β, estado em t\*, inclinação do ramo, G_99, desvio cinético) muda mais de 1,8·10⁻⁹ em termos relativos (V07 LEIAME, 6.6); a auditoria r6 mediu, por outra métrica (maior desvio de coluna das séries, relativo ao máximo da coluna), 6,1·10⁻¹⁰; o replay do veredito inteiro com as séries apertadas muda uma única linha, a do salt_err;
- o piso de arredondamento do resíduo cresce como 1/dt: atol ≤ 10⁻¹⁴ falha já no primeiro passo e L13 falha em 2 das 14 rodadas selecionadas (`resultados/solver_tight/falhas_newton.json`); o custo de L12 é de +3,0 % em iterações de Newton nas 14 selecionadas.

A matriz atribuía classe M à falha do salt_err ("Código (classe M se falhar)"), e a definição de D (cai com dx, dt ou τ pela metade) não cobre a tolerância de convergência da iteração não linear: o salt_err não cai com dt e cai com `snes_rtol`. O executor rotulou a linha "D [solver]" na revisão 5 como marcação provisória, e a auditoria r6 sugeriu ler a classe na nota. **Decisão D3 do autor (13/10/2026):** o autor criou a classe **S** (solver, tolerância da iteração não linear; matriz, seção 9) e aplicou-a à linha do salt_err e à linha registrada do horizonte literal; a evidência é **demonstrada** (patch P3). O campo `classe` do `veredito.json` traz S, com o campo `decisao` (classe anterior D [solver]) e a frase da decisão na nota. A tabela 4.1 e a figura 1(b) leem o campo e já mostram S. O critério do início da cristalização como escrito continua classe D (excesso R0 − 1 que cai com dt; o início está no passo certo).

**Auditoria.** Seis rodadas (com pendência, com pendência, com pendência, confirmada, com pendência, confirmada). A r6 (`resultados/auditoria_r6.md`, conjunta com o V12) confirmou que a revisão 6 só mudou texto e notas, regenerou o veredito numa cópia e o reproduziu, e mediu de novo, por caminho próprio, as afirmações sobre o atol. Pontos menores que a auditoria deixou abertos e a decisão do autor resolveu: ratificar a leitura de que falhas D não reprovam V07 (5.1; D3: uma reprovação S ou D não reprova o teste); uniformizar a formulação do estado da escada nas notas (5.2; as notas de V07 e V12 agora citam a decisão D3); o campo `classe` = "D [solver]" contrariar o M da matriz (5.3; o campo traz hoje S, classe da seção 9 da matriz). Segue aberto o ponto de ordenar a lista não determinística numa nota (5.7), que uma reexecução de `compara.py` em 13/10/2026 voltou a mostrar (a lista das combinações da nota de `G_99: variação relativa …` saiu em outra ordem, com os mesmos valores).

**Regra 2.7.** V07 reprova, com o Newton do pacote, o critério de código salt_err ≤ 10⁻¹² (classe **S** pela decisão D3; a matriz atribuía M) e, como escrito, o critério do início (classe D). Pela decisão D3, uma reprovação S ou D não reprova o teste: **o V07 não está reprovado, e a suspensão das conclusões de sal de V09, V10 e V12 deixa de valer.** O pacote, como distribuído, continua falhando o critério de salt_err com o Newton do padrão (4,0·10⁻¹⁰; 2,7·10⁻¹³ com o Newton apertado).

**O que significa para o modelo.** O esquema conserva o sal exatamente; o Newton parado em rtol = 10⁻⁹ não. O volume fantasma aparece no gás necessário para secar (G_seco), não em G_99 nem no balanço de água; o defeito de água da 0D é o CO₂ comprimido. Com c_w físico o saltfines reproduz a vazão de secagem do PHREEQC a 1,6 % (c_w efetivo) ou a 13 % (c_w do aquífero, efeito de a_w que um c_w constante não tem).

### 5.8 V08: cimento numa célula que seca (N3)

**Pergunta.** Quanto da calcita dissolvida na chegada do CO₂ volta a precipitar quando a célula seca (B4/D4 da bateria), e o saltfines devolve esse cimento? A lei mineral com sinal (dissolução com g_rock, reprecipitação com g_pore) tem as propriedades da forma fechada? Qual o viés de skin do D residual?

**Lado PHREEQC.** B4 a 50 °C por pacotes de CO₂ seco com calcita presente (`V08_cimento_secagem/pqi/`, gerador próprio): dn_bruto = 0,034587 mol/kgw na chegada do CO₂; saldo após a secagem pelo balanço de alcalinidade, dn_líq = (ALK₀W₀ − ALK·W)/2, identidade fechada a 5,6·10⁻¹³; R_PQ = −ALK₀W₀/(2·dn_bruto) = −0,1491. Na ponte a 60 °C, R_PQ = −0,1437 assintótico e −0,1353 em f = 0,99, contra −0,1356 do cabeçalho do B4 em f = 0,99 (V08 LEIAME, 7.1). Pela convenção do V08 (dn_líq positivo = precipitou mais do que dissolveu), R_PQ negativo quer dizer que o PHREEQC reprecipita toda a calcita dissolvida e mais 14,9 % dela (ALK₀W₀/2).

**Lado saltfines e mapeamento.** Reator da célula 0 (80 rodadas: conjunto, c_w, c_e, porta φ_max_ratio e ε), pós-processamento do v3 armazenado (VTU lidos com `vtk`), 1D truncado com L = 8 e um estudo de tolerância do Newton em cinco rodadas. R_líq = D_líq/D_bruto, avaliado uma l_cry atrás da frente seca (l_cry = u·τ_salt/(φ₀(1 − c_s))).

![V08, figura 3](V08_cimento_secagem/figuras/fig3_R_vs_eps_e_refino_dt.png)

*`V08_cimento_secagem/figuras/fig3_R_vs_eps_e_refino_dt.png`: R_líq contra ε e refino em dt.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V08 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `phreeqc_dn_bruto_mol_kgw` |  |  | 0.03459 |  |  | registrado |  |
| `R_PQ_50C` |  |  | -0.1491 |  |  | registrado |  |
| `phreeqc_identidade_alcalinidade` |  |  | 5.641e-13 | 0 | max \|dn_liq - (ALK0 W0 - ALK W)/2\| <= 1e-4 mol/kgw (todos os pacotes) | aprovado |  |
| `phreeqc_saldo_f99_vs_ALK0W0_2` |  |  | 0.000291 | 0 | \|dn_liq(f=0,99) - ALK0 W0/2\| <= 1e-4 mol/kgw (literal da matriz) | reprovado | sem classe |
| `phreeqc_saldo_final_vs_ALK0W0_2` |  |  | 4.055e-05 | 0 | \|dn_liq(f final) - ALK0 W0/2\| <= 1e-4 mol/kgw | aprovado |  |
| `ponte_B4_saldo_f99_vs_ALK0W0_2` |  |  | 0.0002679 | 0 | \|dCal(f = 0,99) do B4 rerodado - ALK0 W0/2 (60 C, formação identica)\| <= 1e-4 mol/kgw (critério da matriz a… | reprovado | sem classe |
| `ponte_60C_R_PQ` |  |  | -0.1437 |  |  | registrado |  |
| `identidade_celula_com_fluxo_de_M_max` |  |  | 1.869e-12 | 0 | max_t \|phi M - gamma D + (M que saiu pelo fluxo upwind)\| <= 1e-10 (células 0 e 1) | aprovado | M |
| `decaimento_phiM_ordem_dt` |  |  | [0.9976, 0.9986] | 1 | ordem observada em dt dentro de 1 +- 0,25 | aprovado | D |
| `decaimento_phiM_erro_max_grade_nivel1` |  |  | 0.001476 | 0 | idem sobre toda a grade de porta inativa, nivel 1 | reprovado | D |
| `orcamento_finos_celula0_menos_1_max` |  |  | 3.951e-10 | 0 | \|((phi P + Sf + N)(t) + int u psi_fines P dt/dx)/(alpha int r_d+ dt) - 1\| <= 1e-10 na célula 0, Newton do p… | reprovado | S (demonstrada) |
| `orcamento_finos_tolerancia_intermediaria_max` |  |  | 1.679e-11 | 0 | mesmo critério (<= 1e-10, no fim, domínio e célula 0) nas 5 rodadas de pior resíduo, com Newton (rtol 1e-10, … | aprovado |  |
| `R_liq_uma_lcry_menos_R_PQ[S0_cw0p08,eps=15]` | S0_cw0p08_eps15 | 2 celulas | 1.067 | 0 | \|R_liq(uma l_cry atrás) - R_PQ\| <= 0,1 (literal) | reprovado | C |
| `R_liq_uma_lcry_menos_R_PQ[S2_cwfis,eps=15]` | S2_cwfis_eps15 | 2 celulas | 0.1509 | 0 | \|R_liq(uma l_cry atrás) - R_PQ\| <= 0,1 (literal) | registrado | E |
| `R_liq_uma_lcry_menos_R_PQ[v3]` | v3_eps15 | dx = 0.125 | 1.061 | 0 | \|R_liq(uma l_cry atrás da frente) - R_PQ\| <= 0,1 (literal) | reprovado | C |
| `v3_R_irrecuperavel_media` | v3_eps15 |  | 0.07093 |  |  | registrado |  |
| `v3_invariante_celula_seca_deriva` |  |  | 2.201e-17 | 0 | max \|d(phi M - gamma D)\| entre snapshots consecutivos, células secas <= 1e-10 | aprovado | M |
| `vies_skin_k_v3` | v3_eps15 |  | -21.98 | 0 | skin_k(armazenado) - skin_k(D := 0 nas células com S_l = 0), PVI 0,35, pesos de L = 100 | registrado |  |
| `D_bruto_absoluto_sf_sobre_PHREEQC` | S2_ceDCa_eps0p015 |  | 1.021 | 1 | gamma D_bruto / (dn_bruto V_cal W_res) = 1 +- 5 % (eps = 0,015, S1 + c_w físico, c_e por dCa) | aprovado | C |
<!-- /TABELA:V08 -->

**Veredito e classes.** Do lado do PHREEQC, o critério literal da matriz em f = 0,99 reprova (2,9·10⁻⁴ contra 10⁻⁴), porque 1 % de água residual em equilíbrio com calcita a 150 atm ainda guarda ALK·W/2; o B4 original da bateria reprova o mesmo critério (2,7·10⁻⁴). São desvios de especificação, sem classe. Do lado do código, a identidade de célula fechada vale a 1,9·10⁻¹² (com o fluxo de M), a lei de decaimento tem ordem 1 em dt e o invariante φM − γD do v3 armazenado se mantém a 2,2·10⁻¹⁷. O orçamento de finos passa de 10⁻¹⁰ em 13 de 80 rodadas (máximo 4,0·10⁻¹⁰, classe S desde D3, evidência demonstrada pelo estudo de tolerância; sem classe até a r3); com o Newton a (10⁻¹⁰, 10⁻¹²) as cinco piores rodadas atendem o critério (1,7·10⁻¹¹), e com (10⁻¹³, 10⁻¹⁵) o Newton não converge. Modelo contra PHREEQC: com ε = 15 e c_w = 0,08, R_líq ≈ 0,91 a 0,92 (reator, 1D e v3) contra R_PQ = −0,149 (classe C: a diferença cai com ε → 0 e some com c_w físico e ε = 15, R_líq < 0,01; com c_e = 0,015, porta inativa e ε ≤ 1,5 sobra, com c_w físico, R_líq de 0,007 a 0,075); a parcela |R_PQ| = 0,149 que sobra quando R_líq ≤ 0,1 é estrutural (E): o saltfines não tem a alcalinidade da salmoura de formação e o seu limite de equilíbrio é R = 0. O limiar R_líq ≤ 0,1 é escolha do executor, e as linhas E com c_e = 0,015 e c_w físico ainda carregam até 0,075 de R_líq não estrutural (V08 LEIAME, seção 8 e achado 3; linhas `R_liq_uma_lcry_menos_R_PQ[S0_cwfis,eps=*]`).

**Auditoria.** Três rodadas (com pendência, com pendência, confirmada). A r3 (`resultados/auditoria_r3.md`) recalculou tudo com código próprio e rodou o modelo em 1D com o dx do v3 e passo denso: R_líq pela definição literal da matriz é 0,9083, e o estimador por snapshots tem viés de +0,003. Pontos menores: a reconstrução de D_bruto no v3 é inerte; quatro reprovações sem classe; o critério de escolha das cinco rodadas do estudo de tolerância.

**Regra 2.7.** Teste de célula, fora da regra das frentes; a parte 1D usa a identidade de truncamento de V02(d), aprovada. As duas reprovações de orçamento de finos são classe S e não reprovam o teste (D3); o V08 não tem falha M.

**O que significa para o modelo.** O cimento dissolvido na chegada do CO₂ não volta na zona seca com os parâmetros declarados (achado 6.4): com ε = 15, só 8 a 9 % do D bruto reprecipita uma l_cry atrás da frente, e 7 % do D bruto nunca reprecipita, porque M saiu com a salmoura móvel antes de a célula secar. No v3, D > 0 na zona seca baixa o skin em 21,98 (−19,1 %); no 1D, a dissolução baixa o skin de x < 8 em 27,96 e os finos liberados o elevam em 2,55. Com c_w físico a frente anda cerca de 51 vezes mais devagar e o excedente relaxa antes (R_líq < 0,01 com ε = 15; com c_e = 0,015 e ε ≤ 1,5 sobra R_líq de 0,007 a 0,075): o resultado depende de c_w tanto quanto de ε.

### 5.9 V09: frente seca por salmoura residual imóvel (N4)

**Pergunta.** Na salmoura residual imóvel, a frente seca obedece à RH do fluxo de CO₂ com o estado seco que o código produz? Em que posição da faixa [v_b, v_a] ela fica e como isso depende de dx, τ e c_w? Com c_w físico, o CO₂ por volume seco coincide com o da cadeia de pacotes D3 do PHREEQC? Qual a pré-secagem a jusante?

**Lado PHREEQC.** Cadeia D3 a 50 °C/150 atm (10 células de 1 kgw; o gás úmido de uma célula entra na seguinte; gerador próprio sem PhreeqcRM; `V09_frente_seca_residual/pqi/`). n_int médio = 9750,8 mol de CO₂ por kgw entre aposentadorias, a −0,117 % do analítico; pré-secagem a jusante δ_PQ = 12,7 % em regime.

**Lado saltfines e mapeamento.** Domínio truncado L = 4, P2 com salmoura residual S_l = s_wr, 79 rodadas (c_w de 0,08 ao físico, c_g, τ_salt, N = 80 a 640, e tetos de dt). Limites: v_a (sal formado antes da secagem; o cristal ocupa o poro) e v_b (sal ainda dissolvido quando S_l = 0); β_f = (v_a − v_dry)/(v_a − v_b); v_C pela RH com o estado seco medido; Π_sf = u/(φ₀·v_dry) contra Π_PQ = n_int·V_m,CO2/V_poro.

![V09, figura 9](V09_frente_seca_residual/figuras/fig9_betaf_dt.png)

*`V09_frente_seca_residual/figuras/fig9_betaf_dt.png`: β_f contra o dt efetivo em cada malha (S2, τ = 0,2).*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V09 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `PHREEQC: n_int medio contra analitico (W0/M_w)(1-y0)/y0` |  |  | -0.001174 | 0 | \|n_int/analitico - 1\| <= 0,3 % | aprovado |  |
| `c_RH maximo \|v_dry/v_C - 1\|, malha mais fina de cada configuracao (S1)` |  | 320 | -0.0003167 | 0 | \|c_RH\| <= 1 % | aprovado |  |
| `v_dry dentro de [v_b, v_a] em todas as rodadas (estrito)` | S0+S1 |  | 2 | 0 | v_b <= v_dry <= v_a | reprovado | D |
| `beta_f decresce monotonamente com tau a dx fixo (series de 3 niveis)` |  |  | 12 | 12 | beta_f(0,2) > beta_f(0,05) > beta_f(0,0125) | aprovado |  |
| `teto_1D, maior \|teto_1D - 1\| entre as rodadas` |  | 320 | 0.0001384 | 0 | \|teto_1D - 1\| <= 1e-3 | aprovado |  |
| `water_err contra o volume fantasma previsto, maior desvio relativo` |  | 160 | 3.109e-08 | 0 | <= 5 % | aprovado |  |
| `ACHADO: beta_f, S2 (c_w fisico, c_g 0,0263), tau 0,2, malha mais fina` | S2 | 640 | 0.4342 | 0.1 | reportado; beta_f > 0,1 e achado de modelo (H3) | reprovado | M (achado de modelo) |
| `dt efetivo a ~metade em c_w = 0,001559 (rodada de razao dt_med mais proxima de …` | S2 | 640 | 0.00397 | 0 | < 0,5 % | aprovado |  |
| `dt efetivo reduzido em c_w = 0,001559: maior variacao de v_dry entre todas as r…` | S2 | 640 | 0.005928 | 0 | registrado | registrado | D |
| `beta_f (S2, tau 0,2), N=640, no menor dt testado (teto 0,02) e extrapolacao dt …` | S2 | 640 | 0.5227 | 0.4342 | registrado | registrado | M |
| `dependencia de v_dry em dt em c_w = 0,08 (S1, c_g 0,0263, tau 0,2): maior varia…` | S1 c_w=0,08 |  | 0.01116 | 0 | registrado | registrado | D |
| `r_front = Gamma_sf/Gamma_PQ (base de massa), c_w = y0, beta_f < 0,05` | S2 | 640 | 1.01 | 1 | 0,99 <= r_front <= 1,02 | aprovado |  |
| `r_front com c_w declarado 0,08 contra a previsao Gamma_a(0,08)/Gamma_PQ` | S1 (c_w declarado) | 80 | 0.02098 | 0.02098 | ~1/51 (classe C); aqui \|r/previsao - 1\| <= 3 % | aprovado | C |
| `Pi_a/Pi_PQ (PV de CO2 por PV seco, limite a contra PHREEQC)` | S2 |  | 0.9932 | 0.992 | previsao da matriz 0,992 +- 0,005 | aprovado | E |
| `delta_sf literal (fim do passo em que a celula i seca), S2, tau 0,2, N=320` | S2 | 320 | 0.01464 | 0 | <= 1e-3 | reprovado | D |
| `delta_sf no menor dt testado (dt = 0.00125; N=160, c_w = 0,08)` | S1 c_w=0,08 | 160 | 0.001956 | 0 | <= 1e-3 | reprovado | D |
| `delta_PQ = 1 - W_{i+1}/W0 quando a celula i seca (media das celulas 2 a 6)` |  |  | 0.1272 | 0.1 | reportado como diferenca estrutural (E) | registrado | E |
<!-- /TABELA:V09 -->

**Veredito e classes.** A frente obedece à RH com o estado seco medido (|c_RH| ≤ 1,3·10⁻³ em 79 rodadas); 77 de 79 ficam dentro de [v_b, v_a] e duas saem por 0,007 % e 0,03 %, menos que a dispersão dos estimadores (D); β_f decresce com τ nas 12 séries; o teto 1D vale 1 a 1,4·10⁻⁴. O defeito de água é exatamente o volume de CO₂ que não cabe no poro: water_err·|inv_água,0| = ∫φ(C − q)₊dx + (A que sai), a 3,1·10⁻⁸ (chega a 6,67 % com S0, c_g = 0, τ = 0,2). Achado de modelo: com c_w físico, τ = 0,2 e 640 células, β_f = 0,434 > 0,1 (classe M, H3 com causa identificada; **achado de modelo, e não defeito de implementação**, de modo que a decisão D3 do autor o mantém M e declara que ele não aciona a regra 2.7 contra o V09), e esse valor é limite inferior, porque β_f cresce quando o dt cai (0,523 no menor dt testado; cerca de 0,55 extrapolado). v_dry depende de dt tanto quanto de dx (−0,8 a −1,1 % de dt = 0,02 a 0,00125 com c_w = 0,08). No regime β_f < 0,05, o CO₂ por volume seco fica a 0,8–1,0 % do D3 (r_front de 1,008 a 1,010; critério [0,99; 1,02]); com c_w declarado, r_front = 0,02098 = 1/47,7 (C). A pré-secagem a jusante do PHREEQC (12,7 %) não existe no fechamento constante (E); o δ_sf literal do saltfines mede o passo de tempo e cai com ordem próxima de 2 (D).

**Auditoria.** Duas rodadas (com pendência, confirmada com duas ressalvas menores). Ressalvas da r2 (`resultados/auditoria_r2.md`): o "aprovado" do critério de dt à metade depende de qual dt efetivo se usa (medido pelo dt dos passos de secagem, a redução à metade em 640 células dá −0,59 %, acima de 0,5 %, e o erro em dt estimado ao dt da matriz é −0,8 %); M1 registra dt = 0,05, ao contrário do que o desvio 13 afirma.

**Regra 2.7.** Nenhuma reprovação do V09 é falha de classe M de código: o β_f é achado de modelo (H3), que não aciona a regra porque ela trata dos testes que verificam o código (D3). As comparações de frente são interpretadas com as ressalvas de V02, V03 e V06 (D2), e as conclusões de sal não estão suspensas (D3): o V07, de que o V09 depende, não está reprovado (salt_err S, início D). O LEIAME do V09 era anterior ao diagnóstico do solver e não mencionava o V07 (auditoria r6 do V07, ponto 5.9); a revisão de 13/10/2026 acrescentou o parágrafo "Escada" com o encadeamento V01, V02, V03, V07.

**O que significa para o modelo.** Com τ_salt = 0,2 a velocidade da frente seca depende de dx, de dt e de τ pelo artefato de contabilidade de volume; ela só tende a v_a quando τ_salt·v_dry/dx ≪ 1. Os resultados armazenados (τ = 0,2, c_w = 0,08) carregam esse viés. O invariante do defeito de água pode virar teste de regressão do pacote.

### 5.10 V10: depósito de sal na zona seca com salmoura móvel (N4)

**Pergunta.** O patamar de sal atrás da frente seca é dado pela RH do sal, Sa_prev = T_a − F_a/v_dry, e não pelo teto de célula fechada? A razão S0/S1 do depósito segue a RH ou o fator 1,996 da auditoria do pacote? A salinidade à frente segue a forma fechada (1 − c_w − c_g)/(1 − c_w)? O excesso da célula 0 é legítimo? Quanto o perfil depende de τ_salt?

**Lado PHREEQC.** Teto de célula fechada (1 L de rocha, φ₀ = 0,30, frações de salmoura de 0,558 a 1, com e sem CO₂), diluição v_b0/v_bCO2 = 0,973698 e halita final por evaporação (`V10_deposito_sal/pqi/v10_teto_50C.pqi`).

**Lado saltfines e mapeamento.** Rodadas do caso v3 com os conjuntos S0, S1 e S1g: série de malha de 500 a 4000 células, protocolo v3 (800 células, PVI 0,35), atraso cinético em domínio truncado, célula 0 passo a passo e isolada, e controles com φ constante (f: c_e = 0 e σ_ai = 0), só finos (g1) e só dissolução (g2). Sem P1 nem P2; 0 cortes, exceto nos controles g1. Patamar = mediana de Sa em 1 ≤ x ≤ x_dry − 1.

![V10, figura 12](V10_deposito_sal/figuras/fig12_rh_instante_de_passagem.png)

*`V10_deposito_sal/figuras/fig12_rh_instante_de_passagem.png`: law_ratio e fração recuperada do termo de fluxo em dk = 4 contra a malha, com o estado do instante de passagem da frente e com o do instante final.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V10 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `teto_S1_sobre_PHREEQC_CO2` | S1 |  | -8.184e-06 | 0 | \|razao - 1\| <= 5e-4 | aprovado |  |
| `diluicao_PHREEQC` |  |  | 0.9737 | 0.9737 | \|v_b0/v_bCO2 - (1 - c_g,S1)\| <= 5e-4 | aprovado |  |
| `law_ratio_N2000` | S0 | 2000 | 1.019 | 1 | em [0.98, 1.02] | aprovado |  |
| `law_ratio_N2000` | S1 | 2000 | 1.016 | 1 | em [0.98, 1.02] | aprovado |  |
| `law_ratio_N2000` | S1g | 2000 | 1.016 | 1 | em [0.98, 1.02] | aprovado |  |
| `rh_hist_law_ratio_dk4_N4000` | S0 | 4000 | 1.001 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, me… | registrado |  |
| `rh_hist_law_ratio_dk4_N4000` | S1 | 4000 | 1.001 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, me… | registrado |  |
| `rh_hist_law_ratio_dk4_N4000` | S1g | 4000 | 1.001 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, me… | registrado |  |
| `rh_hist_fracao_dk4_N4000` | S0 | 4000 | 0.95 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (… | registrado |  |
| `rh_hist_fracao_dk4_N4000` | S1 | 4000 | 0.9607 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (… | registrado |  |
| `rh_hist_fracao_dk4_N4000` | S1g | 4000 | 0.9602 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (… | registrado |  |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S0 | 4000 | 1.002 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado |  |
| `erro_diluicao_N2000` | S0 | 2000 | 0.04122 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | reprovado | sem classe (H3) |
| `erro_diluicao_N2000` | S1 | 2000 | 0.03424 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | reprovado | sem classe (H3) |
| `erro_diluicao_N2000` | S1g | 2000 | 0.03496 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | reprovado | sem classe (H3) |
| `erro_diluicao_controle_f_N2000` | S1 | 2000 | 1.991e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | aprovado |  |
| `erro_diluicao_controle_f_N2000` | S1g | 2000 | 2.063e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | aprovado |  |
| `erro_diluicao_fisico_N2000` | S0 | 2000 | -0.1064 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | reprovado | C |
| `erro_diluicao_fisico_N2000` | S1 | 2000 | 0.03195 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | reprovado | sem classe (H3) |
| `erro_diluicao_fisico_N2000` | S1g | 2000 | 0.008387 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | reprovado | E |
| `erro_diluicao_fisico_controle_f_S2_N500` | S2 | 500 | -4.135e-05 | 0 | \|omega_bif/omega_0 - 0.9737\| <= 0.005 (diluicao fisica do PHREEQC), phi constante, c_w fisico | aprovado |  |
| `fator_med_N2000` |  | 2000 | 1.721 | 1.717 | \|fator_med/fator_RH - 1\| <= 3 % | aprovado |  |
| `plateau_convergido_1000_2000` | S0 | 2000 | 6.617e-05 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | aprovado |  |
| `plateau_convergido_1000_2000` | S1 | 2000 | -0.000713 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | aprovado |  |
| `plateau_convergido_1000_2000` | S1g | 2000 | -0.0006215 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | aprovado |  |
| `Sa0_ate_phi0_omega0` | S0 |  | 0.9193 | 1 | Sa(0) <= phi0 omega_0 (estrito) | aprovado |  |
| `Sa0_sobre_plato_cresce_com_refino` | S0 |  | 0.02084 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | reprovado | D |
| `Sa0_sobre_plato_cresce_com_refino` | S1 |  | 0.02423 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | reprovado | D |
| `Sa0_sobre_plato_cresce_com_refino` | S1g |  | 0.0236 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | reprovado | D |
| `lag_sobre_l_cry` | S0 |  | [0.4978, 0.634] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | reprovado | sem classe |
| `lag_sobre_l_cry` | S1 |  | [0.4091, 0.4648] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | reprovado | sem classe |
| `salt_err_max` |  |  | 1.153e-11 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model) | reprovado | S (atribuida) |
| `salt_err_max_L100` |  |  | 1.222e-12 | 0 | \|salt_err\| <= 1e-12 (series a, b, d, f: L = 100, N >= 400; exclui a_S0_N125 e os controles diagnosticos g1,… | reprovado | S (atribuida) |
<!-- /TABELA:V10 -->

**Veredito e classes.** O critério da matriz (law_ratio ∈ [0,98; 1,02] com o estado à frente do instante final) passa nos seis casos (1,0126 a 1,0188), mas, como o termo de fluxo vale só 1,0 a 1,6 % de T_a nesse estado, ele confirma apenas que o patamar é T_a dentro de 2 %. O teste que distingue a RH é o do instante de passagem da frente (revisão r3, registrado sem tolerância): law_ratio(t) em dk = 4 cai à 1ª ordem para 1 (1,0011 a 1,0012 em 4000 células, contra 1,0015 a 1,0016 com φ constante) e a fração recuperada do termo de fluxo é 0,95 a 0,96. O excesso de 1 a 2 % do estado final é a deriva temporal do estado à frente durante a formação do patamar (a decomposição fecha a 0,02 ponto, quase uma identidade algébrica). O patamar converge a 0,1 % entre 1000 e 2000 células e é 1,157 vezes o teto fechado. Diluição: com φ constante o modelo segue a forma fechada a 2·10⁻⁵; na rodada completa o erro chega a +0,041 em 2000 células e a +0,044 em 4000 (S0; `erro_diluicao_N2000` e `erro_diluicao_N4000`, none [H3]): a redução de poro por finos comprime a salmoura em vez de expulsá-la, e a dissolução faz o inverso; uma forma aproximada com φ variável reduz o resíduo a +0,005 a +0,006, da ordem da tolerância. Contraparte física (`erro_diluicao_fisico_N2000`): S0 classe C (c_g declarado, −0,106), S1 sem classe (H3, +0,032; +0,022 em 1000 células) e S1g classe E (+0,0084), em 2000 células. O fator S0/S1 é 1,72, igual à RH a 0,4 % e 13,8 % abaixo de 1,996 (razão de ω₀, que ignora 1 − c_g). Célula 0: Sa(0)/patamar cresce com o refino (1,24 a 1,32), classe D, porque o passo inicial não resolve o tempo de secagem da célula 0; no limite dt → 0 o excesso é 1,234 vezes o patamar (S0), legítimo. A largura da zona de atraso falha o critério da matriz (0,41 a 0,63 de l_cry), porque a escala certa é v_dry·3,283·τ e não u·τ/φ₀ (sem classe, especificação). O patamar não depende de τ_salt (+0,07 a +0,11 %). salt_err máximo 1,15·10⁻¹¹ (classe S [solver] desde D3, antes M [solver]; evidência atribuída, por analogia com o V07, porque o V10 não repetiu rodadas com o Newton apertado).

**Auditoria.** Cinco rodadas (quatro com pendência, a última confirmada). As rodadas r1 a r4 corrigiram três leituras sucessivas da lei de RH (referência de diluição, origem do excesso de law_ratio, atribuição da deriva de T_a a mecanismos); a r5 (`resultados/auditoria_r5.md`) confirmou com código próprio as 40 linhas novas e as herdadas. Pontos menores: contagem de cortes dos controles g1; um salto de `erro_diluicao_g1_N4000` em S1 que vem da célula primária; a nota de `rh_hist_excesso_final_*`.

**Regra 2.7.** As comparações de frente são interpretadas com as ressalvas de V02, V03 e V06 (D2) e as conclusões de sal não estão suspensas (D3): o V07 não está reprovado. Nenhuma reprovação do V10 é de classe M: as duas do piso de salt_err são S (atribuídas); as demais são D, C, E ou sem classe (H3, especificação). Os pontos em que o texto do V10 estava desatualizado foram corrigidos na revisão de 13/10/2026: o piso é atribuído à tolerância de parada do Newton (`snes_rtol` e `snes_atol`) e não só ao `snes_atol`, o início da cristalização do V07 é classe D (e não M), e as reprovações do V03 são 3 de classe D (e não E e none) (V10 LEIAME, seção 9, item 15, e entrada "Decisões do autor").

**O que significa para o modelo.** O depósito de sal com salmoura móvel é o sal da salmoura que a frente encontra (S_l ≈ 0,634), e não o de uma salmoura residual de s_wr: 15,7 % acima do teto fechado com c_w declarado. O fator de auditoria 1,996 do pacote não vale para o depósito (achado 6.13). τ_salt controla a largura da zona de atraso, não o patamar, e não precisa ser calibrado para o depósito. A pergunta de qual combinação de finos e dissolução baixa S_l à frente na rodada completa ficou aberta.

### 5.11 V11: captura de finos amplificada pelo sal retido (N5)

**Pergunta.** Sobre um perfil de sal retido congelado, o saltfines captura finos pela lei declarada G_i = G_{i−1}/(1 + k_i·dx), k = g·λ·lam_amp? Concorda com uma coluna PHREEQC com o mesmo coeficiente por célula, com diferença igual ao viés do DG0? A razão de amplificação é 1 + b⟨g·Sa⟩/(φ₀⟨g⟩)? A tendência do F4 da bateria aparece com a mesma estrutura?

**Lado PHREEQC.** 104 entradas derivadas do F3 da bateria com Sa por célula em `-parms` (perfis do v3 e de S1 de V10), variantes "sal" (amplificação só pelo sal) e "full" (com a realimentação por Sf), e os 12 casos do F4 refeitos pelo CLI (`V11_captura_amplificada/pqi/`).

**Lado saltfines e mapeamento.** Domínio truncado L = 8, N = 80 a 640, P1 para os finos (P₀ = 10⁻⁷ a 10⁻³) e P2 para o perfil de Sa, sal congelado com τ_salt = 10⁹; portadores salmoura e gás; 106 rodadas sem corte; reimplementação independente (`ref_dg0_sa.py`). β do F4 ↔ b_λ = β·v_b/V_hal (relação da matriz explicitada).

![V11, figura 5](V11_captura_amplificada/figuras/fig5_lacuna_vies_DG0.png)

*`V11_captura_amplificada/figuras/fig5_lacuna_vies_DG0.png`: lacuna saltfines − PHREEQC contra o viés previsto do DG0.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V11 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `identidade_discreta_literal` |  | N=80 | 8.959e-06 | 0 | max_i \|G_i/G_{i-1} - 1/(1 + k_i dx)\| <= 1e-8 (P0 = 1e-5; k do estado final) | reprovado | sem classe (codigo) |
| `identidade_discreta_literal_P0_1e-7` |  | N=160 | 6.572e-09 | 0 | a identidade literal <= 1e-8 no limite P0 -> 0 (P0 = 1e-7; lambda = 0,5, b = 5) | aprovado |  |
| `equacao_de_P_por_passo_t_ge_1_transito` |  |  | 6.244e-12 | 0 | max \|residuo reconstruido da eq. de P\| dx/(u G0) <= 1e-9 (rtol do Newton) em todas as rodadas, t >= 1 trans… | aprovado | M [codigo] |
| `E_saltfines_vs_referencia_independente` |  |  | 1.379e-11 | 0 | \|E_saltfines/E_ref - 1\| <= 1e-8 em x_E | aprovado | M [codigo] |
| `E_saltfines_vs_DG0_analitico_literal` |  | N=640 | 0.007696 | 0 | \|E_saltfines/E_DG0(k congelado) - 1\| <= 1e-8, P0 = 1e-5 | reprovado | sem classe (codigo) |
| `orcamento_finos_P0_1e-5` |  |  | 8.402e-12 | 0 | \|fines_err_in\| <= 1e-12 (injetado = efluente + P armazenado + Sf) | reprovado | S (atribuida) |
| `orcamento_finos_menos_residuo_de_Newton` |  |  | 1.09e-14 | 0 | \| \|fines_err_in\| - \|soma dos residuos de Newton acumulados\|/entrada \| <= 1e-12 | aprovado |  |
| `independencia_do_portador_G` |  |  | 1.291e-09 | 0 | max \|G_salmoura - G_gas\|/G0 <= 1e-8 (regime; gas seco S_l = 0, C = 1, Y = 0, chi_gas_fines = 1) | aprovado | M [codigo] |
| `E_independe_de_dt` |  |  | 4.814e-09 | 0 | \|E(Cr)/E(Cr=1) - 1\| <= 1e-6 para Cr = 0,5 e 2 (resto da realimentacao por Sf com atraso O(dt): ~2e-4 x dt/T) | aprovado |  |
| `PHREEQC_E_vs_exp_Nc_celulas` | v3 |  | 4.474e-10 | 0 | \|E_PHREEQC/exp(-sum k_i dx) - 1\| <= 1e-4 em x_E | aprovado |  |
| `lacuna_saltfines_PHREEQC_vs_vies_DG0_malha_fina` |  | N=640 | 0.0005077 | 0 | \|(E_sf/E_PHREEQC,full)/(E_DG0/E_exp) - 1\| <= 1e-3 em N = 640, P0 = c0 = 1e-5 (tolerancia propria, sem justi… | aprovado | D [referencia] |
| `lacuna_diferenca_cai_a_1a_ordem` |  | 320-640 | 0.9471 | 1 | ordem log2 do maximo sobre os 6 pares (lambda, b) da diferenca acima, par 320-640, em [0,8; 1,2] | aprovado | D [referencia] |
| `ordem_da_lacuna_par_320_640_lambda2.5` |  | 320-640 | 1.136 | 1 | ordem log2(gap_N/gap_2N) do par fino em [0,9; 1,1] para b = 0, 5, 20 | reprovado | D |
| `razao_amplificacao_N640_lambda0.5` | v3 | N=640 | 0.003651 | 0 | \|ln E(b)/ln E(0) / [1 + b <g Sa>/(phi0 <g>)] - 1\| <= 1 % em N = 640 (b = 5 e 20; P0 = 1e-5; medias em [0, x… | aprovado | D [referencia] |
| `razao_amplificacao_N640_lambda2.5` | v3 | N=640 | 0.01856 | 0 | \|ln E(b)/ln E(0) / [1 + b <g Sa>/(phi0 <g>)] - 1\| <= 1 % em N = 640 (b = 5 e 20; P0 = 1e-5; medias em [0, x… | reprovado | D |
| `realimentacao_dif_sf_ph_pela_sensibilidade_DG0` |  | N=640 | 0.4495 | 0 | max sobre os 6 pares (lambda, b) de \|dlnE_sf - w dlnE_PHREEQC\| / (Nc P0) <= 1, com dlnE = ln[E(P0 = 1e-3)/E… | aprovado | D [referencia] |
| `F4_refeito_vs_bateria_saida_pp` |  |  | 0.02071 | 0 | \|fracao que sai (local - bateria)\| <= 0,02 ponto percentual nos 12 casos (valor de M2; saida = soma medida … | reprovado | sem classe (ponte) |
| `mapa_beta_F4_para_b_lambda` |  |  | 196.3 | 5 | registrado (relacao da matriz, beta <-> b V_hal/(phi0 V_total), explicitada): b Sa/phi0 = beta n_hal com Sa/p… | registrado |  |
<!-- /TABELA:V11 -->

**Veredito e classes.** O termo de captura reproduz a reimplementação independente a 1,5·10⁻¹¹ no perfil de G e a 1,4·10⁻¹¹ no E (`E_saltfines_vs_referencia_independente` = 1,38·10⁻¹¹), e a sua lei por passo a 6·10⁻¹² na equação de P e 6·10⁻¹¹ na de Sf (V11 LEIAME, 6.1); o PHREEQC reproduz a forma fechada Π e^{−k_i·dx} a 4,5·10⁻¹⁰; a lacuna entre os dois é o viés do DG0 e cai com ordem 0,947 (classe D). A razão de amplificação passa a 1 % em λ = 0,5 e falha em λ = 2,5, b = 20 (−1,86 % em 640 células, pré-assintótico; Richardson −0,06 %, classe D). A realimentação por Sf muda E de −2,4 a −47 % entre P₀ = 10⁻⁵ e 10⁻³ (b ≥ 5); a diferença para o PHREEQC nessa realimentação é o fator 1/(1 + k·dx) do DG0 e cai em 1ª ordem, sobre um piso estrutural O(P₀) que a auditoria r2 previu analiticamente (termo (1 − P) da acumulação e chegada antecipada pelo poro φ₀ − Sa). Reprovam duas formas literais da matriz (desvio de especificação: a identidade discreta literal omite d(φP)/dt e a realimentação), o orçamento de finos com P₀ = 10⁻⁵ (8,4·10⁻¹², classe S desde D3, antes M; evidência atribuída: reproduzido pelo resíduo acumulado do Newton a 1,1·10⁻¹⁴) e a ponte F4 (0,0207 ponto percentual contra 0,02, sem classe).

**Auditoria.** Duas rodadas (com pendência, confirmada). A r2 (`resultados/auditoria_r2.md`) derivou o piso estrutural da realimentação sem parâmetro livre (concordância ≤ 5·10⁻⁴ em ln nos seis pares). Pontos menores: o papel do poro no resíduo que não cai; a causa do excesso da ponte F4 é o arredondamento do valor de M2, não o banco.

**Regra 2.7.** O executor procedia com a ressalva de V02 e V03 (perfis de regime, sem frente de CO₂ em meio virgem, n_cuts = 0) e deixava a decisão final ao autor (D2); o autor confirmou a leitura em 13/10/2026, com as ressalvas de V02, V03 e V06. O perfil de Sa de S1 vem de V10, que tem reprovações (3 D, 2 S, 2 C, 1 E, 10 sem classe; tabela 4.1), nenhuma de classe M, e cujas conclusões de sal não estão mais suspensas (D3); as linhas do V11 com o perfil de S1 e as com o perfil do v3 armazenado valem sem a condição. O V11 não tem falha M: o orçamento de finos é classe S.

**O que significa para o modelo.** A lei de captura, o portador e lam_amp estão corretos. A forma fechada P_i = P_{i−1}/(1 + k·dx) dos textos é exata só no limite P₀ → 0. O b_λ padrão (5) dá amplificação de 1,35 vezes no platô de sal; o β = 5 e 20 do F4 equivale a b_λ = 196 e 785, 39 e 157 vezes o padrão (achado 6.10; o "40 vezes" do LEIAME do V11 vale só para β = 5).

### 5.12 V12: consequências ponta a ponta dos conjuntos calibrados (N5)

**Pergunta.** Com as constantes calibradas em V01, as saídas do modelo completo mudam como preveem as leis de fechamento de V07, V09 e V10 (fator de sal pela RH, razão de velocidades da frente seca, patamar de S2 no teto fechado)? Qual constante domina a mudança do skin e qual a banda de incerteza de fechamento sobre skin e k_glob? Como o c_e físico com γ_diss = 0,042 (S3) muda o skin em relação a S2?

**Lado PHREEQC.** Nenhuma rodada nova: entram as constantes e leis fechadas de V01, V07, V09 e V10 (c_w efetivo, fator de a_w, n_int do D3, teto D1).

**Lado saltfines e mapeamento.** 52 rodadas a partir de `resultados_v3/v3_params.json`: protocolo v3 (800 células até PVI 0,42), série de malha (500 a 2000 células), rodadas longas até PVI 10 (400 células), "uma constante de cada vez" a partir de S0 e as bandas de fechamento centradas em S2 e em S3. Sem P1 nem P2. Elasticidades de arco E = Δln q/Δln c; banda de skin = soma dos maiores |Δln| de c_g, c_w e (em S3) c_e.

![V12, figura 8](V12_ponta_a_ponta/figuras/fig8_banda_skin.png)

*`V12_ponta_a_ponta/figuras/fig8_banda_skin.png`: skin_k e k_glob em PVI 0,35 para S0, S1, S1g, a família S2, a família S3 e S3A.*

*Métricas decisivas (`resultados_gerais/tabelas_relatorio.md`):*

<!-- TABELA:V12 -->
| Métrica | Conjunto | Malha | Valor | Referência | Critério | Status | Classe |
|---|---|---|---|---|---|---|---|
| `reproducao_historico_v3_S0_800` | S0 | 800 | 0 | 0 | max \|skin_k(nova) - skin_k(v3_historico.csv)\| <= 1e-10 (18 amostras, PVI 0.02 a 0.35) | aprovado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S0 | 800 | [115.2, 10.95, 0.1181, 0.01471] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S1 | 800 | [73.24, 7.682, 0.136, 0.02258] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S1g | 800 | [73.28, 7.734, 0.1356, 0.02269] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S2 | 800 | [21.07, 4.196, 0.1755, 0.1421] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3 | 800 | [25.96, 4.76, 0.1504, 0.1169] |  | registrado | registrado |  |
| `observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]` | S3A (sensibilidade) | 800 | [26.67, 4.805, 0.1476, 0.114] |  | registrado | registrado |  |
| `fator_sal_plato_N800` | S1 | 800 | 1.721 | 1.716 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | S1g | 800 | 1.762 | 1.756 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_cs | 800 | 2.001 | 2.004 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_cg1 | 800 | 0.8604 | 0.8542 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_cg2 | 800 | 0.8808 | 0.872 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_ce | 800 | 0.9653 | 0.9472 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_plato_N800` | so_ceA (sensibilidade) | 800 | 0.9628 | 0.9439 | registrado | registrado |  |
| `fator_sal_plato_N2000` | so_ce | 2000 | 0.967 | 0.9487 | \|fator_plato/fator_RH - 1\| <= 3 % | aprovado |  |
| `fator_sal_integral_pred_vC_N800` | so_cs | 800 | 2.075 | 2.074 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_cg1 | 800 | 0.9965 | 0.9957 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_cg2 | 800 | 0.9982 | 0.9479 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_ce | 800 | 0.8937 | 0.8423 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N800` | so_ceA (sensibilidade) | 800 | 0.8853 | 0.832 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `fator_sal_integral_pred_vC_N2000` | so_ce | 2000 | 0.9069 | 0.8576 | registrado (preditivo): fator_int contra fator_RH x v_C(S0)/v_C(Sk), v_C da RH de C (V09) no PVI da amostra | registrado |  |
| `plato_S2_contra_RH_sal` | S2 | 400 | 0.01068 | 0.0106 | \|plateau/(T_a - F_a/v_dry) - 1\| <= 3 %, estado a frente medido (dk4) no intervalo de secagem da janela | aprovado |  |
| `plato_S2_sobre_teto_fechado` | S2 | 400 | 0.005664 | 0 | registrado (previsto < 6 %): plateau/(phi0 s_wr omega_0 (1 - c_g)) - 1 | registrado |  |
| `razao_velocidades_S2_S1` | S2/S1 | 400 | 0.02238 | 0.02198 | \|v_dry(S2)/v_dry(S1) / (v_C(S2)/v_C(S1)) - 1\| <= 5 % | aprovado |  |
| `equivalencia_tempo_x_dry` | S2/S1 | 400 | 0.1406 | 0.25 | max \|x_dry(t; S2) - x_dry(r t; S1)\| <= 1 celula (dx = 0.25) em 0 <= x_dry <= 3, r = v_C(S2)/v_C(S1) | aprovado |  |
| `chegada_CO2_pvi` | B_S0 | 800 | 0.3703 |  | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado |  |
| `chegada_CO2_pvi` | B_S1 | 800 | 0.2483 |  | registrado: fluxo de CO2 em x = L > 1e-6 (S0 ~0.36-0.40) | registrado |  |
| `interacao_ln_skin_k` | S2 | 800 | 0.4244 |  | registrado: ln(skin(S2)/skin(S0)) - soma_k ln(skin(so_k)/skin(S0)), k = cs, cg1, cw | registrado |  |
| `incremento_c_e_S2_para_S3` | S3/S2 | 800 | [0.2086, 0.2258] |  | registrado: ln(skin(S3)/skin(S2)) (c_e fisico sobre S2) contra ln(skin(so_ce)/skin(S0)) (c_e sobre S0), skin_k | registrado |  |
| `elasticidade_skin_k_1000_vs_2000` | so_cw | 1000/2000 | 0.4017 | 0.4228 | \|E(2000)/E(1000) - 1\| <= 5 % | aprovado |  |
| `elasticidade_skin_k_1000_vs_2000` | so_cs | 1000/2000 | 0.6348 | 0.649 | \|E(2000)/E(1000) - 1\| <= 5 % | aprovado |  |
| `declarado_vs_calibrado_skin_k` | S0/S2 | 800 | 1.699 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => erro de calibracao (classe C) do S0 | registrado | C |
| `declarado_vs_calibrado_skin_k_S3` | S0/S3 | 800 | 1.49 | 0 | registrado: \|ln(S0/S3)\| > meia largura da banda de S3 => erro de calibracao (classe C) do S0 | registrado | C |
| `declarado_vs_calibrado_skin_k_longa_pvi10` | S0/S2 | 400 | 1.783 | 0 | registrado: \|ln(S0/S2)\| > meia largura da banda => classe C do S0 (rodadas longas) | registrado | C |
| `salt_err_max_todas` |  |  | 2.106e-12 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model), Newton do pacote (snes_r… | reprovado | S (demonstrada) |
| `fines_err_max_todas` |  |  | 1.021e-12 | 0 | \|fines_err\| <= 1e-12 em todas as amostras de todas as rodadas, Newton do pacote (snes_rtol 1e-9, snes_atol … | reprovado | S (demonstrada) |
| `salt_err_max_Newton_apertado` |  |  | 9.432e-15 | 0 | \|salt_err\| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3) | aprovado |  |
| `fines_err_max_Newton_apertado` |  |  | 1.221e-15 | 0 | \|fines_err\| <= 1e-12 nas rodadas repetidas com snes_rtol = snes_atol = 1e-12 (patch P3) | aprovado |  |
| `saidas_com_Newton_apertado_desvio_relativo` |  |  | 1.78e-10 | 0 | max sobre amostras e rodadas do desvio relativo (rtol 1e-12, atol 1e-12 contra o padrao) de skin_k, k_glob, s… | aprovado |  |
<!-- /TABELA:V12 -->

**Veredito e classes.** A rodada S0 de 800 células reproduz o histórico v3 armazenado com diferença 0,0. Nenhum critério de lei de fechamento falhou: o fator de patamar de sal segue a RH do V10 a 1,93 % ou menos em todos os conjuntos de critério (0,33 % ou menos em S1 e S1g, pela tabela da seção 6.2 do LEIAME do V12; o texto da mesma seção dá o limite mais folgado de 0,8 % para os conjuntos calibrados), o patamar de S2 em PVI 10 fica a +0,57 % do teto fechado e do D1 do PHREEQC e segue a RH a 0,8 %, a razão de velocidades S2/S1 (0,02238) fica a +1,8 % da prevista pela RH de C, e x_dry(t) se reescala entre c_w diferentes a menos de 0,6 célula. O inventário de sal (∫Sa) **não está validado como previsão**: com a referência preditiva, so_ce fica +6,10 % e +5,75 % (800 e 2000 células) e so_cg2 +5,30 % em 800 células (−0,21 % em 2000), acima de 3 % (registrado; V12 LEIAME, 6.2). Skin em PVI 0,35: 115,18 (S0), 73,24 (S1), 21,07 (S2), 25,96 (S3) e 26,67 (S3A). ln(skin_k(S2)/skin_k(S0)) = −1,699 se decompõe em c_s e ω₀ −0,454, c_g +0,044, c_w −1,713 e interação +0,424; o c_e físico soma +0,226 sobre S0 e +0,209 sobre S2. A diferença declarado × calibrado é 381 vezes a meia largura da banda de S2 no skin_k em PVI 0,35 e 16 vezes em PVI 10, com a zona seca formada (classe C de S0). A banda de S3 (0,0144 em ln) é dominada por c_e (64 %). As elasticidades passam no critério de 5 % entre 1000 e 2000 células, mas a extrapolação de Richardson indica erro de discretização de 6 a 17 % nas de c_s/ω₀, c_g e c_w. As duas reprovações são o piso de balanço (salt_err 2,1·10⁻¹² em 3 de 52 rodadas; fines_err 1,02·10⁻¹² em 1), classe S (solver) desde a decisão D3 do autor, com a causa demonstrada pelo patch P3 (rotuladas D [solver] provisoriamente pelo executor até a decisão).

**Diagnóstico do piso (r4 e r5; seção 6.7 e tabela K do LEIAME).** As quatro rodadas acima de 10⁻¹² e quatro controles foram repetidas com o patch P3. O padrão repetido (L9) reproduz as rodadas armazenadas sem diferença; em L12b (rtol = atol = 10⁻¹²) o salt_err máximo cai a 9,4·10⁻¹⁵ e o fines_err a 1,2·10⁻¹⁵; o erro de cada passo é o resíduo remanescente do Newton (identidade a 8,6·10⁻¹⁶); skin_k e k_glob mudam no máximo 1,8·10⁻¹⁰ e 2,7·10⁻¹¹ em termos relativos (`saidas_com_Newton_apertado_desvio_relativo`). O custo em iterações é de +4,5 % no total das oito rodadas em L12b (2 a 8 % por rodada) e chega a +97 % em `L_S2_N400` com atol = 10⁻¹³. A rodada `B_S3` (800 células) esgota o Newton nos níveis L12 (t = 8,2675) e L13 (t = 7,9225) (`resultados/solver_tight/falhas_newton.json`): o resíduo estagna em cerca de 6,6·10⁻¹³ (`V12_ponta_a_ponta/resultados/solver_tight/piso_B_S3.json`), abaixo do qual o arredondamento não deixa o Newton descer.

**Auditoria.** Três rodadas próprias (com pendência, confirmada, confirmada) e duas conjuntas com o V07 (r5 com pendência, r6 confirmada); a vinculante é `V07_celula0D/resultados/auditoria_r6.md`. Pontos menores: numeração repetida dos itens 14 e 15 na seção 8 do LEIAME do V12 (a referência deste relatório à "seção 8, item 15" é o item sobre a classe do piso de balanço); a recomendação de tolerância do achado 7 do V12 é mais estreita que a do achado 9 do V07.

**Regra 2.7.** As conclusões de sal do V12 (fator de sal, patamar de S2) **não estão mais condicionadas** (D3, 13/10/2026): o piso de balanço das duas linhas é classe S, o V07 não está reprovado e nenhum teste de que o V12 depende tem falha de classe M (V12 LEIAME, seção 7, "Escada", e seção 8, item 15). V09 e V10, que alimentam as previsões do V12 (razão de velocidades pela RH de C, fator de sal pela RH do V10), têm reprovações (V09: 3 D e 1 M de achado de modelo, H3; V10: 3 D, 2 S, 2 C, 1 E, 10 sem classe; tabela 4.1) que não acionam a regra; valem as limitações próprias das conclusões de sal (inventário de sal não validado como previsão, seção 6.2 do LEIAME do V12).

**O que significa para o modelo.** Em volume injetado fixo, c_w domina o skin, porque com c_w físico a zona seca ainda não se formou em PVI 0,35; c_s e ω₀ vêm em segundo (parcela de sal 2,18 vezes menor); c_g quase não mexe no skin, mas antecipa a chegada do CO₂ em x = L de 0,370 para 0,248 PVI. O skin a x_dry igual é aproximadamente invariante a c_w (4 a 7 % para x_dry ≥ 1,5) só com as constantes de S0; com as calibradas, o c_w físico aumenta o skin a x_dry igual em 9 a 30 %. Com γ_diss = 0,042 e c_e físico, a dissolução fica pequena diante dos finos retidos, a porosidade perto do poço cai em vez de subir e o skin sobe 23 % em relação a S2 (ln 0,209); S3 e S3A, ambos com φ_max_ratio = 1,05, diferem só 2,7 % no skin apesar de ∫D diferir pelo fator 1/γ. O skin de S2 e S3 em 800 células e PVI 0,35 não inclui a parcela de sal da primeira célula seca (cerca de 3 %; classe D).

---

## 6. Achados para o autor

Nenhuma mudança foi feita no pacote. Cada item traz a evidência (arquivo) e uma ação sugerida; a decisão é do autor. Os achados 6.1 a 6.17 usam resultados de V02 a V12 e, depois das decisões D1 a D3 do autor (seção 6.0), valem sem a condição da regra 2.7: os que dependem de comparações de frente, com as ressalvas de V02, V03 e V06; os de sal, sem suspensão.

### 6.0 Decisões do autor (13/10/2026)

O autor tomou as três decisões de encadeamento que a versão de 9/10/2026 deixava pendentes e aprovou as três recomendações que este relatório fazia (`00_mapas/DECISAO_AUTOR_escada.md`; matriz, seção 9). Nenhum valor medido nem resultado de aprovação mudou; mudaram a classe de 16 linhas, o estado de uma (o pH) e a leitura da escada.

**D1. pH da tabela de salmoura (V01): grandeza informativa.** `dpH_max_caminho` = 4,15·10⁻³ contra 2·10⁻³ fica **registrado, sem critério de aprovação**, porque o pH não entra em nenhuma equação do saltfines; densidade, a_w, CO₂ dissolvido, ω e m_sat concordam a 10⁻⁵ (`V01_ancoras/resultados/veredito.json`; LEIAME, seção 8; auditorias r2 e r3). *Consequência:* o V01 deixa de interromper a escada. A causa da diferença segue não identificada (seção 7.2) e regenerar a tabela com a versão do gerador registrada continua recomendável (6.15).

**D2. Comparações de frente com V02 e V03 reprovados: lidas com as ressalvas.** As comparações de frente de V04 a V06 e de V09 a V11 **são interpretadas com as ressalvas registradas no V02, no V03 e no V06**:
- conservação a cerca de 10⁻¹¹, e não à precisão da máquina (V02);
- custo do Newton quando uma frente entra em região com C = 0, com corte acima de Cr_l ≈ 1,5 (V02);
- ordens pré-assintóticas que seguem a forma fechada (V03);
- cortes de passo da configuração DEF do V06 com Cr ≤ 1, ainda sem explicação (em N = 50, no passo 1, as tentativas com Cr = 1; 0,5 e 0,25 esgotam `snes_max_it` = 40; com Cr = 1 o passo inicial de A e W usa 37 e 38 das 40 iterações; `V06_dissolucao_mineral/resultados/auditoria_r6.md`, 2.1; V06 LEIAME, 1.1, item 2), todos antes da janela de ajuste de v_f/v (t em [0,45; 1,35]). **Pendência aberta.**

**D3. Classe S, regra 2.7 e levantamento da suspensão (V07, V12 e demais).**
1. **Classe S** (solver: tolerância da iteração não linear), acrescentada à seção 2.6 da matriz (seção 9). Cobre os erros que caem com a tolerância de parada do Newton (`snes_rtol`, `snes_atol`), sem mudar a física, e que não caem com dx, dt ou τ. Recebem S as reprovações de balanço de sal e de finos que se demonstrou, ou se atribuiu com evidência, virem do resíduo remanescente do Newton (V02, V04, V07, V08, V10, V11, V12; a linha do V05, demonstrada na auditoria r3, entra pelo mesmo critério), as do V02 que vêm do comportamento do Newton em meio virgem (cauda de E_ref e cortes do passo inicial) e as linhas que V07 e V12 rotulavam provisoriamente "D [solver]". São 16 linhas (15 reprovadas e 1 registrada, do V07): **11 com a causa demonstrada** (patch P3 em V07 e V12; auditoria ou estudo com a tolerância apertada em V02, V05 e V08) e **5 atribuídas** (V02 `balancos_b`, V04, V10 em duas linhas, V11). Cada linha reclassificada registra a evidência no campo `decisao` do `veredito.json` e na tabela 4.3.
2. **Uma reprovação de classe S ou D não reprova o teste para a regra 2.7.** Só reprova uma falha de classe M (modelo ou código). Com isso o V07 não está reprovado (salt_err S; início da cristalização como escrito D) e **as conclusões de sal de V09, V10 e V12 deixam de estar suspensas**. Nenhum teste tem falha M de código.
3. **Recomendação ao pacote, não aplicada:** expor `snes_rtol` e `snes_atol` em `Params` e documentar que as verificações de conservação exigem `snes_rtol = 1e-12`. Não há par único de tolerâncias que sirva com folga ao V07 e ao V12: com `snes_rtol = 1e-11` e `snes_atol = 1e-13` (L11) o pior caso do V07 fica em 2,59·10⁻¹², acima do critério; com `snes_rtol = 1e-12` e `snes_atol = 1e-13` o critério de 10⁻¹² é atendido no V07 (107 de 108 rodadas; uma esgota o Newton), mas `B_S3` do V12 falha em L12 e L13; com `snes_rtol = snes_atol = 1e-12` todas as rodadas completam, mas o pior caso do V07 fica em 1,51·10⁻¹²; o custo em iterações é de +3,0 % no V07 e de +2 a +8 % por rodada no V12 (até +97 % com atol = 10⁻¹³); atol < 10⁻¹³ nunca converge nessas malhas (`V07_celula0D/LEIAME.md`, achado 9; `V12_ponta_a_ponta/LEIAME.md`, 6.7). O pacote, como distribuído, continua falhando esses critérios.

**Achado de modelo β_f (V09).** Continua classe **M**, mas é um **achado de modelo** (hipótese H3: sal fantasma e defeito de água), não defeito de implementação. Ele **não aciona a regra 2.7** contra o V09, porque a regra trata dos testes que verificam o código. A linha do `veredito.json` traz essa anotação.

**Consequências por teste.**

| Ponto | Leitura de 9/10/2026 | Leitura de 13/10/2026 |
|---|---|---|
| V01 | falha de ferramenta no pH interrompia a escada | pH informativo; não interrompe |
| V02 e V03 | pela letra da regra, frentes de V04 a V06 e V09 a V11 sem leitura | frentes lidas com as ressalvas de V02, V03 e V06; DEF do V06 em aberto |
| V07 | salt_err M, V07 reprovado, ou D [solver] proposto e pendente | salt_err S, início D; V07 não reprovado |
| V09, V10 e V12 (sal) | suspensas ou condicionais | liberadas, com as limitações próprias |
| V09 β_f | M, sob a regra 2.7 | M, achado de modelo (H3), fora da regra |
| Pacote | sem decisão | recomendação de expor `snes_rtol` e `snes_atol`, não aplicada |

Os textos de V10 e V09, que estavam desatualizados em relação ao V07 (V10: piso atribuído ao `snes_atol`, início do V07 como M, V03 como E e none; V09: sem menção ao V07), foram revistos na mesma data, e todos os LEIAME afetados trazem a entrada "Decisões do autor (13/10/2026)" no histórico.

### 6.1 Constantes declaradas fora da física (calibração)

c_s, ω₀, c_g, c_w e c_e do caso base estão 1,75 a 51 vezes acima dos valores do PHREEQC (`V01_ancoras/resultados/razoes.csv`), e no ponta a ponta o skin de S0 fica 5,5 vezes o de S2 em PVI 0,35; a diferença |ln(S0/S2)| vale de 15,9 a 381 vezes a meia largura da banda de fechamento (`V12_ponta_a_ponta/resultados/veredito.json`, linhas `declarado_vs_calibrado_*`; LEIAME, tabelas H e J). *Ação:* usar S2 (ou S3, se a leitura de c_e for confirmada) nos resultados a publicar, com as bandas de V01 como incerteza.

### 6.2 c_g com duas funções e fechamentos que variam ao longo da evaporação

O inchamento da salmoura pede c_g = 0,0263; a conservação da massa de CO₂ entre fases pede 0,0486; c_g cai 50 % e c_w 18 % do aquífero à saturação (`V01_ancoras/resultados/veredito.json`). No V10, a contraparte física da diluição é reproduzida a 4·10⁻⁵ com c_w físico e φ constante (controle f, S2, 500 células; `erro_diluicao_fisico_controle_f_S2_N500`); a rodada completa com S2 não foi feita no V10. *Ação:* declarar qual função c_g deve servir em cada uso (S1 para o inchamento, S1g para a massa de CO₂) e reportar o erro residual como limitação do fechamento constante.

### 6.3 Artefato de volume: sal fantasma, CO₂ comprimido e velocidade da frente seca (H3)

O sal dissolvido em S_l = 0 cristaliza depois num poro cheio de CO₂ que não é expulso: G_seco − G_eq de gás a mais na 0D, defeito de água φ(C − 1)/w₀ de até 1,7 % (`V07_celula0D/LEIAME.md`, achados 2 e 3), β_f = 0,434 (limite inferior; ~0,55 com dt → 0) na frente seca com c_w físico e 640 células, e water_err·|inv_água,0| = ∫φ(C − q)₊dx a 3·10⁻⁸ (`V09_frente_seca_residual/LEIAME.md`, 6.4 e 6.5). Os resultados armazenados (τ_salt = 0,2, c_w = 0,08) carregam o viés. *Ação:* escolher τ_salt com τ_salt·v_dry/dx ≪ 1 ou expulsar o excesso de C quando z chega a 1 (sugestão do V07); reportar velocidades de frente com dt convergido; usar a identidade do water_err como teste de regressão.

### 6.4 O cimento dissolvido não volta na zona seca

R_líq ≈ 0,91 uma l_cry atrás da frente com ε = 15 e c_w = 0,08, contra R_PQ = −0,149; 7 % do D bruto nunca reprecipita; o D residual baixa o skin do v3 em 21,98 (−19,1 %) (`V08_cimento_secagem/resultados/veredito.json`, `v3_resumo.json`; LEIAME, achados 1, 2 e 5). Com c_w físico e ε = 15, R_líq < 0,01; com c_e = 0,015, porta inativa e ε ≤ 1,5 sobra, com c_w físico, R_líq de 0,007 a 0,075 (V08 LEIAME, seção 8). A classificação da parcela restante como estrutural (E) usa o limiar R_líq ≤ 0,1, escolha do executor (V08 LEIAME, achado 3). *Ação:* rever ε_diss e c_e (o valor declarado é cerca de 13 vezes o c_e por ΔCa) e reportar o viés de skin com sinal.

### 6.5 c_w controla a escala de tempo da secagem e o skin

`r_decl` = 1/64,4 na 0D (`V07`), r_front = 1/47,7 na frente seca (`V09`), parcela de −1,713 em ln skin_k e reescala de x_dry(t) por 1/44,7 entre S1 e S2 (`V12`). Com c_w físico a frente anda cerca de 51 vezes mais devagar (V08). O efeito de a_w sobre y_H₂O (fator 1,1276) não é representável por um c_w constante; c_w,ef = 0,0013747 do B3 o embute em média. *Ação:* adotar c_w físico; escolher entre c_w do aquífero e c_w efetivo conforme se queira a vazão inicial ou a média até 99 % de secagem.

### 6.6 Definição do influente e de c_e

Na leitura do autor a frente do saltfines fica 9,1 a 9,6 % atrás da coluna C2 do PHREEQC (classe C), porque o c_e de S3 é o excesso sobre a água de formação e a coluna injeta salmoura sem Ca; com influente de água de formação a diferença cai a −1,26 %, quase toda pelo fator 1/γ (`V06_dissolucao_mineral/LEIAME.md`, 13.4 e 13.7, achado 3). Com os padrões, o carbonato disponível é γ·D_max = 0,063 %vol (achado 5). *Ação:* definir o influente de referência (o de campo é a água de formação saturada em CO₂, coerente com S3) e confirmar se 0,063 %vol é o teor pretendido ou se D_max é um teto de porosidade não ligado ao carbonato.

### 6.7 O fator de desagregação 1/γ é hipótese de modelo

O poro criado por volume de salmoura é c_eq/γ = 23,81 vezes o mineral dissolvido, implementado exatamente (`W_fator_desagregacao_medido` = 23,809524); o PHREEQC só fixa o volume de mineral dissolvido (classe E; `V01`, `V06`). No ponta a ponta, S3 e S3A, com o mesmo φ_max_ratio = 1,05, diferem só 2,7 % no skin em PVI 0,35 (`V12`). *Ação:* buscar dado de desagregação (por exemplo, os de Wang et al., 2022) para validar o fator.

### 6.8 Fechamento linear c_eq = c_e·χ/c_g

Onde o PHREEQC dá 0,68 e 0,43 do Ca saturado com 25 % e 7 % do CO₂, o fechamento linear dá 0,25 e 0,07; a frente com 25 % do CO₂ é 64 % mais lenta no saltfines (`V06_dissolucao_mineral/LEIAME.md`, achado 4). *Ação:* registrar a limitação; se a dissolução em salmoura parcialmente carbonatada importar, considerar um fechamento não linear em χ.

### 6.9 Diluição e acoplamento φ–concentração

Com φ constante a salinidade à frente segue (1 − c_w − c_g)/(1 − c_w) a 2·10⁻⁵; na rodada completa os finos retidos comprimem a salmoura e a dissolução faz o inverso, com desvio de +0,041 em 2000 células e de até +0,044 em 4000 (S0; `V10_deposito_sal/LEIAME.md`, 6.2 e achado 3). A referência da matriz, 1 − c_g, não é a forma fechada do modelo. *Ação:* documentar a forma fechada e o efeito do acoplamento sob H3.

### 6.10 Amplificação da captura de finos pelo sal

O b_λ padrão (5) amplifica a captura 1,35 vezes no platô de sal; o β = 5 e 20 do F4 da bateria equivale a b_λ = 196 e 785, 39 e 157 vezes o padrão (`V11_captura_amplificada/resultados/veredito.json`, `mapa_beta_F4_para_b_lambda`; LEIAME, achado 4). A realimentação por Sf (ausente no F4) muda E em até 47 % com P₀ = 10⁻³. *Ação:* fixar b_λ com dado de laboratório e registrar que o F4 da dissertação corresponde a um b_λ 39 a 157 vezes maior que o do caso base.

### 6.11 Conservação até a tolerância do Newton e custo do Newton em meio virgem

A docstring de `Model.balance_errors` diz que sal e finos fecham à precisão da máquina; medido, o fechamento vale até a tolerância do Newton (10⁻¹² a 4·10⁻¹⁰, seções 5.2, 5.4, 5.5, 5.7, 5.8, 5.10, 5.11, 5.12); essas falhas são hoje classe S (decisão D3). Uma frente que entra em C = 0 ativa uma célula virgem por iteração (jacobiano degenerado de `clip`), e o passo é cortado quando Cr_l passa de 1,5 a 1,75 (`V02_tracador/LEIAME.md`, 6.5; auditoria r2). Na célula 0D o Newton também corta no ponto de não suavidade de Ψ (início da cristalização) e na cauda depois da secagem: 294 cortes em 168 188 passos, cerca de 1 a cada 570 passos com dt fixo (`V07_celula0D/LEIAME.md`, achado 5). Os cortes da configuração padrão de dissolução (DEF, V06) com Cr ≤ 1 ficam sem explicação. *Ação:* corrigir a docstring; expor as tolerâncias em `Params` e documentar `snes_rtol = 1e-12` nas verificações de conservação (recomendação ao pacote da decisão D3, não aplicada); considerar uma derivada com piso positivo na linearização ou um critério de parada por equação (no lugar da norma 2 do resíduo escalado, dominada pelo CO₂; V07, achado 9).

### 6.12 Escalas de comprimento em `Model.length_scales()`

"dissolucao" informa v·ε·γ (2,1 nos padrões) e o perfil de M tem comprimento v·ε (50), independente de γ; "cristalizacao" informa v·τ, igual ao medido v·τ/S_l a 0,5 %, enquanto a matriz usava v·τ/(1 − c_s), que só vale no reator fechado (`V03_damkohler/LEIAME.md`, achados 1 e 2). A largura da zona de atraso de sal na zona seca escala com v_dry·3,283·τ, e não com u·τ/φ₀ (`V10_deposito_sal/LEIAME.md`, achado 5). *Ação:* corrigir a documentação de `length_scales()` e da regra de malha.

### 6.13 O fator 1,996 de `unit_audit` não é o fator do depósito

1,996 é a razão de ω₀; o depósito S0/S1 é 1,72, previsto pela RH do sal a 0,4 % ou menos (V10) e 13,8 % abaixo de 1,996, de modo que o CrossCheck de 10 % do pacote o reprovaria (`V10_deposito_sal/resultados/veredito.json`, `fator_med_N2000`; `V12_ponta_a_ponta/LEIAME.md`, achado 2). *Ação:* corrigir a documentação e o CrossCheck.

### 6.14 Formas fechadas de filtração dos textos

P_i = P_{i−1}/(1 + λ·dx) é exata só no limite P₀ → 0: o portador é ψ_fines = 1/(1 − A − P), a acumulação é φ·P com φ decrescente e lam_amp inclui Sf (`V04_filtracao/LEIAME.md`, achado 1; `V11_captura_amplificada/LEIAME.md`, achado 2). O viés de penetração do DG0 é λ·dx/ln(1 + λ·dx) − 1 (+3,1 % no v3, limite inferior porque b_λ = 5). *Ação:* registrar no GUIA o par transporte–retenção que o código resolve.

### 6.15 Tabela de salmoura versionada

A tabela `brine_50C_150bar_pitzer.json` registra versões "desconhecida" do gerador, tem o pH diferente do CLI 3.8.6 em até 4,2·10⁻³ e uma irregularidade de c_g aparente perto de m = 1,4 (`V01_ancoras/LEIAME.md`, 7.1 e achado 1). *Ação:* o pH já é informativo (decisão D1); regenerar a tabela com a versão do gerador registrada continua recomendável.

### 6.16 Célula 0 e passo inicial

O excesso de sal da célula 0 é legítimo (1,234 vezes o patamar no limite dt → 0, balanço fechado), mas o valor das malhas de 1000 a 4000 células tem 4 a 7 % de erro de passo de tempo, porque `dt_init` e a rampa fixam os primeiros passos (`V10_deposito_sal/LEIAME.md`, 6.4 e achado 4). *Ação:* fazer o passo inicial cair com dx quando se quiser resolver a célula de entrada.

### 6.17 Pontos em que a matriz precisa de revisão

Referências da matriz que os testes mostraram erradas ou mal postas, todas registradas como desvio de especificação sem alterar o critério literal: tabela de conjuntos (S3 agora é a leitura do autor, S3A a antiga; V01, desvio 16); comprimento e Da da cristalização com (1 − c_s) (V03); formas literais de e_code e R_out sem ψ e g (V04); janela 0,2 a 0,8 L com L = 10 (V05); RH nominal da frente sem o CO₂ do poro criado e razão literal 0,25 do fechamento linear (V06); critério do início da cristalização e previsão "water_err = volume fantasma" na 0D (V07); critério de saldo do PHREEQC em f = 0,99 (V08); referência de diluição 1 − c_g e escala l_cry da zona de atraso (V10); identidade literal da captura e ponte F4 a 0,02 ponto (V11). Os critérios de balanço a 10⁻¹² e 10⁻¹⁰, mais estritos que o Newton do pacote (V02, V04, V05, V07, V08, V10, V11, V12), foram mantidos literalmente e não entram nesta lista: a decisão D3 deu à falha uma classe própria (S, seção 9 da matriz) em vez de mudar o critério ou a tolerância do pacote. A seção 9 da matriz registra essa decisão e a leitura revista da regra 2.7 sem reescrever as seções 1 a 8, que seguem como estavam. *Ação:* revisar a matriz antes de usá-la como teste de regressão.

---

## 7. O que o PHREEQC não valida, e limitações

### 7.1 Fora do alcance do PHREEQC (`MATRIZ_VALIDACAO.md`, seção 6)

- **Escoamento multifásico:** Brooks-Corey, s_wr = 0,558, razão de viscosidades, choque de Buckley-Leverett, saturação da salmoura que chega à frente seca. V09 e V10 usam estados em que uma fase é imóvel ou tomam o estado à frente do próprio saltfines.
- **Capilaridade:** o saltfines não tem pressão capilar; o depósito de sal do caso base é o limite sem refluxo capilar, e o skin correspondente é um limite inferior com respeito a esse mecanismo.
- **Cinética de cristalização e encalhe** (τ_salt, τ_strand, sl_film, θ_dry): a halita do PHREEQC está em equilíbrio; só o limite τ → 0 é comparável.
- **Cinética mineral e propriedades da rocha** (ε_diss, γ_diss, φ_max_ratio, α_diss) e o fator de desagregação 1/γ.
- **Física de finos** (destacamento por menisco, arraste pelo gás, valores físicos de λ_fines e b_λ): F3 e F4 só verificam a forma da equação, o balanço e as tendências.
- **Dano e injetividade** (β_a, β_f provisórios, n_kc, skin_k, skin_ap, k_glob): não têm contrapartida no PHREEQC e exigem dados de laboratório.
- **Conservação de água (H3):** o PHREEQC conserva água e só mede o tamanho do defeito do saltfines.
- **Gradientes de pressão, compressibilidade, exsolução, salmouras multicomponentes, troca iônica, temperatura e acoplamento com o PHREEQC (SNIA)**, e **geometria radial ou 2D** (o five-spot armazenado está incompleto).

### 7.2 Limitações da validação

- **Equação de estado:** V_m do gás vem da Peng-Robinson do PHREEQC, com cerca de 6 % de viés contra Span-Wagner (CoolProp ausente); entra como dimensão das bandas de c_g e c_w (V01) e se cancela nas comparações em base de massa ou quando c_w e G usam o mesmo V_m (V07, V09).
- **Banco:** o `pitzer.dat` local difere do banco da bateria em +0,4 a +0,6 % no CO₂; as comparações absolutas usam rerodadas locais, e as pontes com a bateria têm a resolução dos CSVs de cinco algarismos. O `phreeqc.dat` só aparece como sensibilidade e domina o lado superior da banda de c_e (+32,7 %).
- **Cenário único e 1D:** 50 °C, 150 atm, NaCl puro, velocidade total uniforme, L = 100 ou domínios truncados (identidade de truncamento verificada em V02).
- **Fechamentos constantes:** c_g −50 %, c_w −18 % e c_s −3 % ao longo da evaporação; os testes medem o erro, não o removem.
- **Itens não convergidos ou não explicados, todos declarados nos LEIAME:**
  - V05: amplitude do transitório em L = 10 não convergida em malha no saltfines; a auditoria r3 mostrou que o limite contínuo também é não nulo.
  - V09: β_f não convergido em dt (os valores ao dt da matriz são limites inferiores); séries de τ, rodadas S0 e r_front não refeitos com dt menor.
  - V10: largura da zona de atraso de S0 não converge em dx até l_cry/20; mecanismo da queda de S_l à frente na rodada completa não isolado (interação de cerca de metade entre finos e dissolução).
  - V11: λ = 2,5 e b = 20 ainda pré-assintóticos em 640 células.
  - V12: elasticidades com erro de discretização estimado de 6 a 17 % (ordem assumida); skin de S2 e S3 em PVI 0,35 sem a primeira célula seca; causa do desvio do inventário de so_ce não isolada; banda de skin de S3 só em 800 células e sem zona seca.
  - V06: cortes de dt de DEF e anomalia da segunda simulação TRANSPORT num mesmo `.pqi` sem explicação.
  - V03: cinética do PHREEQC cerca de 5,6·10⁻⁴ mais rápida que o k nominal, sem explicação.
  - V01: causa da diferença de pH não identificada.
  - V07 e V12: os níveis de tolerância L12 e L13 estão no limite do atingível (piso de arredondamento do resíduo); as 14 rodadas de controle de alinhamento, as 56 da varredura em ε e a de 20 células do V07 não foram repetidas com o Newton apertado.
  - Classe S: 5 das 16 linhas têm a causa só atribuída, sem repetição com a tolerância apertada (V02 `balancos_b`, V04, V10 em duas linhas, V11; tabela 4.3).
- **Rotulagem:** reprovações sem classe D/S/M/C/E (23 no total, tabela 4.1) exigem a leitura das notas; há 14 reprovações de classe E (V02 4, V04 6, V06 3, V10 1; tabela 4.1), contrárias à letra da 2.6, que diz que E é "reportada, não reprovada"; em parte delas a classe E foi usada para efeitos do próprio saltfines (V02, V06) ou para formas literais da matriz (V04), com a justificativa declarada.

---

## 8. Reprodutibilidade

### 8.1 Reexecução da bateria

O script `roda_tudo.py` (raiz da validação) reexecuta os doze testes na ordem de dependência (V01; V02 a V10; V11 depois de V10; V12 depois de V07, V09 e V10) com os comandos da seção "Como reproduzir" de cada LEIAME e, no fim, roda `comum/aplica_decisoes.py` (as decisões do autor de 13/10/2026, rede de segurança idempotente: `comum.vcomum.veredito` já as aplica a cada linha gravada), `comum/gera_tabela_mestra.py`, `comum/tabelas_relatorio.py` (que lê a tabela mestra e regenera `resultados_gerais/tabelas_relatorio.md`, fonte das tabelas da seção 5) e `comum/gera_painel.py`. Opções: `--lista` (plano com dependências, passos e comandos), `--dry-run` (o que seria executado, em ordem, e conferência de que todos os scripts existem), `--so Vxx` (repetível ou separado por vírgula), `--paralelo N` (testes simultâneos; cada teste usa até dois processos Firedrake, e a matriz limita a 16 processos), `--sem-diagnostico` (pula as repetições com o Newton apertado), `--com-opcionais` e `--sem-sintese`. Os logs ficam em `resultados_gerais/logs_roda_tudo/<data-hora>/`, um por teste, com o código de saída e o tempo de cada passo. O script foi testado só com `--lista` e `--dry-run` (92 passos de teste, nenhum script ausente); a bateria não foi reexecutada para este relatório. Rodá-lo sem essas opções regrava as saídas armazenadas dos testes.

```
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines
/home/labmec/Documentos/venv-firedrake/bin/python roda_tudo.py --lista
/home/labmec/Documentos/venv-firedrake/bin/python roda_tudo.py --dry-run --paralelo 4
/home/labmec/Documentos/venv-firedrake/bin/python roda_tudo.py --paralelo 4          # bateria inteira
/home/labmec/Documentos/venv-firedrake/bin/python comum/aplica_decisoes.py          # decisões do autor (D1 a D3), idempotente
/home/labmec/Documentos/venv-firedrake/bin/python comum/gera_tabela_mestra.py       # só a síntese
/home/labmec/Documentos/venv-firedrake/bin/python comum/tabelas_relatorio.py
/home/labmec/Documentos/venv-firedrake/bin/python comum/gera_painel.py
/home/labmec/Documentos/venv-firedrake/bin/python comum/termo_dados.py         # varreduras PHREEQC da seção 4.4 (menos de 1 s)
/home/labmec/Documentos/venv-firedrake/bin/python comum/figuras_termo.py       # Figuras 2 a 7 (PNG) e os PDF da tese; --tese '' não grava na tese
```

**Troca do caso padrão do pacote (16/10/2026).** Esta validação foi feita com o padrão anterior do saltfines (revisão `28ee03a`), que é o S0. Depois dela o padrão do pacote passou a ser o caso TC-B de `caso_consistente/`. Para que a bateria continue reproduzindo os resultados deste relatório, todas as construções `Params(...)` dos scripts passaram a `Params.legado(...)`, por troca mecânica (54 chamadas em 39 arquivos; contando docstrings e comentários, 82 menções em 43 arquivos). `Params.legado()` reconstrói exatamente o padrão anterior. Confere campo a campo com `exemplos/caso_legado.json` e com `resultados_v3/v3_params.json`; este último tem `mesh_cells = 800` e não registra os interruptores `use_stranding` e `use_kozeny_carman`, que valem `True` nos dois. E `comum/vcomum.params_conjunto` devolve os mesmos conjuntos S0 a S3A de antes.

### 8.2 Comandos por teste

Os comandos completos estão em `roda_tudo.py --lista` e na seção indicada de cada LEIAME: V01 seção 6; V02 seção 5; V03 seção 6; V04 seção 5; V05 seção 5; V06 seção 6 (adendo W incluído); V07 seção 5 (diagnóstico P3 na seção 6.6); V08 seção 6; V09 seção 5; V10 seção 5; V11 seção 5; V12 seção 5 (diagnóstico P3 na seção 6.7). Todos rodam com `OMP_NUM_THREADS=1` e o Python do venv do Firedrake. Diferenças de forma em relação aos LEIAME: os lançamentos em segundo plano viram passos esperados pelo script; as repetições P3 são escritas por extenso, nível a nível, com as rodadas que existem em `resultados/solver_tight/` (os LEIAME dão exemplos); no V12 o diagnóstico P3 roda antes de `compara.py`, que lê a tabela K.

### 8.3 Versões e bancos

| Item | Valor | Fonte |
|---|---|---|
| PHREEQC | CLI 3.8.6, `/usr/local/bin/phreeqc` | `meta.phreeqc_run.versao` nos `resultados/phreeqc_*.json` |
| `pitzer.dat` | md5 `0cb9cd2a566e256ff616982e5f2c2169` | idem, `db_md5` |
| `phreeqc.dat` (sensibilidade) | md5 `8962afe48e31180785724385071d8e93` | `V01_ancoras/resultados/phreeqc_v01_ancoras_phreeqcdat_50C_150atm.json` |
| saltfines | revisão `28ee03a`, só `GUIA.md` modificado no repositório (resultados deste relatório); depois, troca do caso padrão em 16/10/2026, sem mudança no modelo (seção 8.1) | `meta.saltfines_git` dos JSON; V02 LEIAME, seção 3 |
| Python, numpy, matplotlib | 3.12.3; 2.4.4; 3.10.9 | `V12_ponta_a_ponta/resultados/metricas.json` (`meta.versoes`) |
| Firedrake, petsc4py, vtk | 2026.4.0; 3.25.0; 9.6.2 | `venv-firedrake/lib/python3.12/site-packages/*.dist-info` |
| Tolerâncias do Newton do pacote | `snes_rtol = 1e-9`, `snes_atol = 1e-11`, `snes_max_it = 40`, `snes_stol = 0` | `saltfines/model.py` (V02 LEIAME, 6.5; V07 LEIAME, 6.6) |
| Máquina | 24 CPUs compartilhadas, até 2 processos Firedrake por teste | V07 LEIAME, seção 5; `MATRIZ_VALIDACAO.md` 2.3 |

### 8.4 Tempos de execução

Tempos declarados nos LEIAME (relógio com a máquina compartilhada, salvo indicação):

| Teste | Tempo | Fonte |
|---|---|---|
| V01 | PHREEQC ~1 s; autoteste do harness ~25 s | V01 LEIAME, seção 6 |
| V02 | ~75 min na execução original (com repetições), mais ~25 min de rodadas e ~5 min de diagnósticos na revisão 1 | V02 LEIAME, seção 5 |
| V03 | ~1 h para 84 rodadas (2 processos), ~15 min para as 8 da r1 | V03 LEIAME, seção 9, item 11 |
| V04 | PHREEQC ~2 min; saltfines ~12 + ~8 min em paralelo | V04 LEIAME, seção 5 |
| V05 | ~75 min (38 rodadas) + ~25 min (r1) + ~40 min (r2) | V05 LEIAME, seção 5 |
| V06 | PHREEQC ~4 min; saltfines ~25 min; adendo W ~3 min | V06 LEIAME, seção 6 |
| V07 | 108 rodadas: 114 min de CPU somados; controle ~10 min; varredura em ε ~13 min | V07 LEIAME, seção 5 |
| V07, diagnóstico P3 | 402,7 min de CPU somados (258 repetições concluídas) | `resultados_gerais/tempos_diagnostico_solver.csv` |
| V08 | reator ~1 h; 1D ~15 min; tolerância ~25 min | V08 LEIAME, seção 6 |
| V09 | 6,0 h de CPU (79 rodadas; a mais longa com 29 min) | V09 LEIAME, seção 6 |
| V10 | ~65 min + ~35 min (r1); ~25 min por rodada de 4000 células (r2) | V10 LEIAME, seção 5 |
| V11 | saltfines ~25 min; PHREEQC ~30 min | V11 LEIAME, seção 5 |
| V12 | 150 min de CPU (52 rodadas; a mais longa 7,2 min), ~60 min de relógio | V12 LEIAME, seções 3 e 5 |
| V12, diagnóstico P3 | 150,7 min de CPU somados (37 repetições concluídas) | `resultados_gerais/tempos_diagnostico_solver.csv` |

A matriz estimava cerca de 3 h de relógio para a bateria inteira (`MATRIZ_VALIDACAO.md`, seção 1); os tempos acima, com as revisões e os diagnósticos, são bem maiores.

---

## Anexo A. Glossário de símbolos

| Símbolo | Significado |
|---|---|
| C, Y, A, M, P | CO₂ total, sal dissolvido, sal cristalizado em suspensão, mineral dissolvido e finos em suspensão, por volume poroso |
| Sa, Sf, D, N | sal retido, finos retidos, porosidade criada por dissolução e finos liberados, por volume total |
| S_l, S_g, s_wr | saturações de líquido e de gás; saturação residual de salmoura (0,558) |
| φ, φ₀, φ_min | porosidade (φ = φ₀ + D − Sa − Sf), inicial (0,30) e mínima |
| q, z, χ | poro disponível (1 − A − P), fração de CO₂ no flash (C/q), CO₂ dissolvido na salmoura |
| f, ψ_l, ψ_g, ψ_fines | fluxo fracionário de gás; portadores da salmoura, do gás e dos finos |
| w_g | fração de água no gás, w_g = min(c_w, 1 − z) (lei do mecanismo "evaporacao" em `saltfines/physics.py`) |
| c_s, ω₀, ω_r | solubilidade da halita, salinidade da salmoura de formação e da salmoura residual (volume de cristal por volume de salmoura) |
| c_g, c_w, c_e | CO₂ dissolvido, água no gás e mineral dissolvido no equilíbrio (fechamentos constantes) |
| γ_diss, ε_diss, φ_max_ratio, D_max | fração carbonática (leitura do autor), escala da cinética mineral, teto relativo de porosidade, porosidade máxima criada |
| τ_salt, τ_strand | tempos de cristalização e de encalhe do sal |
| λ_fines, b_λ, lam_amp, g_pore, g_rock | coeficiente de captura de finos, amplificação pela retenção, fator de amplificação, portas de poro e de rocha |
| f\*_V, f\*_W | fração de volume de salmoura e de massa de água evaporada no início da halita |
| G, G_eq, G_fant, β | gás seco por volume inicial de salmoura; formas fechadas com o sal cristalizado antes da secagem e com o sal "evaporado"; posição na faixa |
| v_a, v_b, v_C, β_f | velocidades de RH da frente seca nos dois limites e com o estado medido; posição na faixa [v_b, v_a] |
| Π, Γ, r_front, n_int | CO₂ por volume seco (PV por PV), por massa de água; razão saltfines/PHREEQC; CO₂ por kgw entre aposentadorias no D3 |
| T_a, F_a, Sa_prev, law_ratio | inventário e fluxo de sal à frente da frente seca; patamar previsto pela RH; patamar/Sa_prev |
| R_líq, R_PQ | fração do cimento dissolvido que permanece (saltfines) e saldo do PHREEQC |
| E, Nc, x_E | fração de finos que escapa até x_E; número de captura ∫k dx |
| Cr, Da, α_num, Pe | número de Courant, de Damköhler por célula, dispersividade numérica e número de Péclet da malha |
| rel_P, rel_RH, RH_corr | desvio contra o PHREEQC, contra a RH nominal e RH com o CO₂ do poro criado |
| skin_k, skin_ap, k_glob | skin por permeabilidade, skin aparente e permeabilidade global relativa |
| PVI | volumes porosos injetados, u·t/(φ₀·L) |
| L9 a L13, L12b | pares (snes_rtol, snes_atol) do diagnóstico: (10⁻⁹, 10⁻¹¹) padrão, (10⁻¹⁰, 10⁻¹²), (10⁻¹¹, 10⁻¹³), (10⁻¹², 10⁻¹³), (10⁻¹³, 10⁻¹³) e (10⁻¹², 10⁻¹²) |
| S0 … S3A | conjuntos de parâmetros (seção 2.2) |
| D, M, C, E, spec | classes de erro (seção 2.4) |

## Anexo B. Arquivos

**Gerados nesta etapa.**

| Arquivo | Conteúdo |
|---|---|
| `RELATORIO_VALIDACAO.md` | este relatório |
| `comum/aplica_decisoes.py` | decisões do autor de 13/10/2026: regras de reclassificação (classe S, pH informativo, achado de modelo), com evidência e fonte de cada linha; aplicado por `comum/vcomum.py` e por `roda_tudo.py` |
| `comum/termo_dados.py` | varreduras do PHREEQC da seção 4.4: fechamentos do V01 em T × P na salinidade do modelo e calcita contra o CO₂ dissolvido em lote fechado; grava `resultados_gerais/termo/` (CSV, JSON, `pqi/`, `saida_phreeqc/`) |
| `comum/figuras_termo.py` | Figuras 2 a 7 (`resultados_gerais/figuras/termo_*.png`) e os PDF `phreeqc-thermo-*.pdf` da tese; números citados em `resultados_gerais/termo/numeros_figuras.json` |
| `resultados_gerais/termo/auditoria_figuras_termo.md` | auditoria independente das Figuras 2 a 7 e das conversões |
| `comum/gera_tabela_mestra.py` | lê os `veredito.json` e as auditorias e grava os quatro arquivos seguintes |
| `resultados_gerais/tabela_mestra.csv` | 1312 linhas de veredito com status e classe normalizados, nota e origem |
| `resultados_gerais/tabela_resumo.md` | contagens por teste, histórico de auditorias e linhas reclassificadas pelas decisões do autor (seção 4) |
| `resultados_gerais/auditorias.csv` | uma linha por relatório de auditoria (teste coberto, rodada, data, veredito) |
| `resultados_gerais/tempos_diagnostico_solver.csv` | tempos somados das repetições P3 por nível |
| `comum/tabelas_relatorio.py`, `resultados_gerais/tabelas_relatorio.md` | seleção das métricas decisivas por teste (seção 5) |
| `comum/gera_painel.py`, `resultados_gerais/figuras/painel_validacao.png` | figura 1 |
| `roda_tudo.py` | reexecução da bateria (seção 8) |

**Especificação e decisões.** `00_mapas/MATRIZ_VALIDACAO.md`, `00_mapas/matriz_validacao.json`, `00_mapas/M1_modelo_saltfines.md` a `M4_resultados_existentes.md`, `00_mapas/DECISAO_AUTOR_gamma_diss.md`, `00_mapas/DECISAO_AUTOR_escada.md` (decisões D1 a D3 de 13/10/2026; matriz, seção 9), `00_mapas/workflow/wf1_design.js`, `wf2_validacao.js`, `wf3_complemento.js`, `wf4_piso_solver.js`, `wf5_relatorio.js`.

**Infraestrutura comum.** `harness_saltfines.py` (P1, P2, P3, `run_fixed`, `Probe`, `newton_counter`), `selftest_harness.py`, `comum/vcomum.py`, `V01_ancoras/resultados/conjuntos.json`, `V01_ancoras/resultados/mapa_unidades.json`.

**Por teste** (em cada `Vxx_*/`): `LEIAME.md`; `pqi/`; `roda_phreeqc.py`, `roda_saltfines.py`, `compara.py` e scripts auxiliares; `resultados/veredito.json` (fonte de todas as tabelas); `resultados/auditoria_r*.md` (V07 r5 e r6 cobrem também o V12); `figuras/`. Diagnóstico do piso do solver: `V07_celula0D/roda_solver_tight.py`, `analisa_solver_tight.py`, `piso_residuo.py`, `criterio_parada.py`, `replay_veredito_tight.py`, `resultados/solver_tight/`; `V12_ponta_a_ponta/roda_solver_tight.py`, `analisa_solver_tight.py`, `diagnostico_piso_tight.py`, `resultados/solver_tight/`.
