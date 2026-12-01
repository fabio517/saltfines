# V01 — Auditoria adversarial, rodada 2

Data: 2026-10-07. Objeto: `V01_ancoras/` após a revisão r2 (`compara.py`, `LEIAME.md`, `resultados/`, `figuras/`, `../comum/vcomum.py`) e o relatório do implementador da rodada 2.
Veredito da auditoria: **confirmed**. Todas as métricas-chave foram recalculadas de forma independente e concordam. O ponto material da rodada 1 foi corrigido. Restam só pontos menores (seção 8). A reprovação de `dpH_max_caminho` continua valendo e, pela regra 2.7 da matriz, a escada segue parada até a decisão do autor. Este veredito confirma o relatório; ele não aprova V01.

Scripts e saídas desta auditoria (fora do projeto):
`/tmp/claude-1001/-home-labmec-Documentos/9eb07181-f416-4057-b498-a6985db7783e/scratchpad/aud2/`
(`audit2.py`, `audit2_out.json`, `extra2.py`, `extra3.py`, `tab/gen.py`, `ph/`, uma subpasta por `.pqi` rerodado, `selftest.log`).
`audit2.py` foi escrito do zero nesta rodada. Ele não importa `compara.py` nem o `audit.py` da rodada 1, usa outro estimador de f\* e escolhe os casos da ponte pelas condições (T, P, m), não pelo número do caso. Não alterei nenhum arquivo de V01, do pacote, da bateria nem dos resultados armazenados; o único arquivo gravado em V01 é este. `md5` de `veredito.json` antes e depois do autoteste de `vcomum`: `04724903928f4bfe41904d93088cbc06`, inalterado.

## 1. O que mudou entre r1 e r2 (diff de `compara.py`)

Comparei `compara.py` com a cópia da rodada 1 (`scratchpad/compara_r0.py`). O diff mostra só quatro grupos de mudança:

- piso de tolerância = largura total `(máx − mín)/central`, mais o bloco `piso_tolerancia_V05_V12_info` e a asserção de que o central está dentro da banda;
- métrica registrada `suavidade_c_g_ap_CLI_vs_JSON`;
- campo `convencao` em S1g e item `c_g_gas_alt_Vw`;
- fator `M_para_mol_mineral_por_kgw` com S_l, e campo `grupo="ferramenta"`.

Não mudou nenhuma fórmula de métrica com critério, nenhuma referência e nenhuma tolerância. As saídas brutas (`resultados/saida_phreeqc/`, 17:35) são anteriores à r1 e não foram regeneradas.

## 2. Conformidade com a especificação (item 1)

- Blocos (i)–(vi) da matriz estão presentes em `pqi/v01_ancoras_50C_150atm.pqi`. Conferi o manifesto (sim 2–26) contra o `.sel`. Os entregáveis `conjuntos.json` e `mapa_unidades.json` têm todas as chaves pedidas.
- **Desvio 12 (piso = largura total).** Segue a letra da matriz ("a largura de cada banda vira a tolerância mínima"). Os pisos de `mapa_unidades.json` e de `conjuntos.json` são idênticos entre si e iguais ao meu recálculo (seção 5). Como o central é uma das variantes, ele pertence à banda por construção; a asserção nova é correta, embora trivial.
- **Desvios 13–15.** São declarativos e não afrouxam nenhum critério. O campo `grupo` de `vcomum.veredito` (`comum/vcomum.py:437-453`) é opcional, com padrão `None`, e mantém a compatibilidade. `params_conjunto("S3")` recusa sem `experimental_ok=True`: verifiquei que dá `RuntimeError`.
- Os desvios 1–11 foram conferidos na r1 e continuam válidos.
- "Nenhum teste V02–V12 lia a chave antiga": é verdade, mas sem mérito, porque hoje não existe nenhuma pasta `V02`–`V12`. Só `V01_ancoras/` está em `07_validacao_saltfines/`.

## 3. Unidades e bases (item 2)

Rederivei todas as conversões. Os valores vêm de `audit2_out.json`, chave `anc`:

| Grandeza | Rederivação | Auditado | Relatado |
|---|---|---|---|
| c_s | m_sat·V_hal/(SOLN_VOL/TOT(water)), V_hal = 58,4428/2,165 | 0,148661403 | 0,148661 |
| c_s com CO2 | idem, sim 5 | 0,144104366 | 0,144104 |
| ω0 / ω0 com CO2 | m0·V_hal/v_b0; m0·V_hal/(SOLN_VOL por kgw inicial) | 0,0651345699 / 0,0634213875 | iguais |
| c_g aparente | 1 − V_seca/V_CO2 (sim 3) ⇔ n·V̄/(v_b0 + n·V̄) | 0,026302199; V̄ = 35,46951 | iguais |
| c_g gás | TOT(C(4))·[GAS_VM/(1 − y)]/(SOLN_VOL/TOT(water)), sim 8 | 0,0486492277 | 0,048649 |
| c_g gás alternativo | V_m,CO2 = (GAS_VM − y·V_w)/(1 − y) | 0,0485733937 (−0,156 %) | 0,048573 (−0,16 %) |
| c_w volume / forma exata | y·V_w/GAS_VM; r/(1 + r), r = [y/(1 − y)]V_w/V_m,CO2 | 0,00155879 / 0,00155637 | iguais |
| c_w massa | y·M_w/(y·M_w + (1 − y)·M_CO2) | 0,00232216 | 0,0023222 |
| c_e por ΔCa (calcita, SI −1) | (0,0397704 − 0,0051558)·36,9/v_b | 0,00117199 | 0,0011720 |
| c_e absoluto calcita / dolomita | Ca_eq·V/v_b (1 Ca por fórmula, V_dol = 64,5) | 0,00134656 / 0,00124838 | iguais |
| f\*_V, f\*_W (sem / com CO2) | 1 − ω0/c_s; 1 − m0/m_sat | 0,5618596 / 0,5953095; 0,5598927 / 0,5870176 | 0,56186 / 0,59531; **0,55988** / 0,58700 |
| W_res | φ0·s_wr/v_b0, φ0 = 0,30 e s_wr = 0,558 (`parameters.py:46,59`) | 0,157978 | 0,15798 |
| fator M → mol/kgw | M = c_eq·S_l no equilíbrio (`kinetics.py:116`, `drive = φ(c_eq S_l − M)`), logo n = M·v_b/(S_l·V_min) | conferido | corrigido na r2 |
| χ aparente → mol/kgw | de χ = nV̄/(v_b0 + nV̄): n = χ·v_b0/(V̄(1 − χ)) | conferido | igual |
| Sa → mol/m³ de rocha | 10⁶/V_hal (Sa por volume total) | 37044,77 | igual |
| `CO2_kg_por_kg_agua_para_secar` | kg de CO2 por kg de água = (1 − w)/w, com w = c_w,massa | **429,63** | **430,63** (= 1/w, kg de gás úmido) |
| pressão | `pressure 150` e `CO2(g) 2.176091` = log10 150, lidos em atm pelo PHREEQC | 150 atm | 150 atm |

Duas discrepâncias, ambas menores (seção 8, itens 1 e 2): o valor de f\*_V com CO2 escrito no LEIAME §4 e o rótulo do fator de secagem.

Uma observação de base, também menor (seção 8, item 3). As duas bases de c_g usam m_CO2 de estados diferentes:

- c_g aparente usa a sim 3 (`EQUILIBRIUM_PHASES`, P_CO2 = 150 atm): m_CO2 = 0,80701;
- c_g gás usa a sim 8 (gás úmido com P_total = 150 atm, P_CO2 = (1 − y)·150): m_CO2 = 0,80117.

Com m_CO2 e volume da sim 3, c_g gás seria 0,049002, ou +0,73 % (`extra2.py`). A escolha da sim 8 é fisicamente defensável e coincide com a receita de M3/matriz (0,0488). Ela não está declarada, mas a diferença é muito menor que a banda (57,7 %).

Os itens de transporte (efluente em t_n − dt/2 contra (n + ½)dt_P, face contra célula, Courant por portador, base de PV) não se aplicam: V01 não tem simulação nem transporte.

## 4. Entradas e saídas do PHREEQC (item 3)

- Rerodei os 11 `.pqi` de `pqi/` com o CLI 3.8.6, cada um no próprio diretório. Todos terminaram com código 0 e zero `ERROR`. O único aviso é "Database file from DATABASE keyword is used; command line argument ignored", um por rodada. Os 11 `.sel`/`.xls` saíram **idênticos byte a byte** aos de `resultados/saida_phreeqc/` (`cmp`).
- `checar_pqi.py`: OK em todos; `grep -P '[^\x00-\x7F]'`: nenhum caractere fora de ASCII.
- Bancos: `pitzer.dat` md5 `0cb9cd2a…` é a única cópia de 3.8.6 na máquina, igual à de `phreeqc-3.8.6-17100/database/`. `phreeqc.dat` aparece só nas variantes rotuladas. T = 50 °C e `pressure 150` em todos os blocos.
- Os blocos conferem com a matriz:
  - `GAS_PHASE -fixed_pressure -pressure 150` com CO2(g) e H2O(g) sobre água pura, m0 e salmoura saturada, e só CO2(g) para o CO2 puro;
  - formação com `Calcite`/`Dolomite` e `CO2(g) -1/-2/-3.5`, seguida de `USE solution 2x/3x` com `CO2(g) 2.176091`;
  - caminhos com `REACTION H2O -1` e `Halite 0 0`, com e sem CO2.
- Tabela de 71 pontos: regenerei com `saltfines.chemistry.phreeqc.build_input` e um parser próprio (`tab/gen.py`). A diferença relativa máxima entre a minha tabela e a `tabela_cli386_pitzer.json` do implementador é 2,5·10⁻¹⁶ (`extra3.py`).
- KINETICS e TRANSPORT não se aplicam.

## 5. Métricas recalculadas (item 5)

| Métrica | Relatado | Recalculado (`audit2.py`) | Concorda |
|---|---|---|---|
| rel_JSON | 5,06447e-5 (c_g,ap, m = 7) | 5,06447e-5 (m = 7); ρ 1,203e-6, a_w 4,84e-8, m_CO2 1,207e-5, ω 1,203e-6 | sim |
| dpH_max_caminho | 4,15422e-3 (m = 7) | 4,15422e-3 (m = 7); relativo 1,771e-3; máx. em m ≤ m_sat 3,560e-3; primeiro ponto da grade com dpH > 2e-3: m = 4,4 | sim |
| dpH_aquifero | 7,45107e-4 | 7,4512e-4 (interpolação linear de \|ΔpH\|; o implementador interpola o pH nas duas tabelas) | sim |
| suavidade c_g,ap | degrau −1,0434e-6; rms CLI 7,6e-10, JSON 1,7e-7 | degrau −1,04340e-6 (−4,82e-8 → −1,092e-6); rms CLI 7,637e-10, JSON 1,735e-7 | sim |
| e_msat / e_msat_co2 | 6,86454e-7 / 6,05281e-6 | 6,86454e-7 / 6,05281e-6 | sim |
| ponte m_CO2 | +0,518091 % | +0,518091 % (A1 caso 16, 0,82845/0,82418) | sim |
| ponte y_H2O / a_w / a_w sem CO2 / m_sat / m_sat com CO2 | −1,01155e-4 / −9,85686e-5 / 0 / 0 / −9,56145e-5 | iguais (A2 casos 9 e 21, escolhidos pelas condições) | sim |
| ponte_m3_01 / m3_03 | 0,012668 / 0,0041193 | 0,834621/0,82418 − 1 = 0,012668; 0,827575/0,82418 − 1 = 0,0041193 | sim |
| razões c_s / c_s com CO2 / ω0 | 1,74894 / 1,80425 / 1,99587 | 1,748941 / 1,804248 / 1,995868 | sim |
| razões c_g aparente / gás | 6,08314 / 3,28885 | 6,083142 / 3,288850 | sim |
| razões c_w volume / massa | 51,3218 / 34,4507 | 51,32180 / 34,45069 | sim |
| razões c_e absoluto calcita / dolomita | 11,1395 / 12,0156 | 11,13952 / 12,01559; variantes 11,154/12,031, 8,606/8,161, 8,618/8,175 | sim |
| razões c_e por ΔCa | 12,7987 / 13,7547 | 12,79872 / 13,75470 | sim |
| bandas [mín, máx], 10 constantes | `bandas.csv` | idênticas em todos os algarismos impressos | sim |
| **piso (largura total relativa)** | 3,440 % / 2,697 % / 52,85 % / 57,69 % / 26,94 % / 19,66 % / 62,04 % / 83,45 % / 46,36 % / 66,08 % | 3,4398 % / 2,6972 % / 52,853 % / 57,692 % / 26,936 % / 19,657 % / 62,039 % / 83,451 % / 46,361 % / 66,076 % | sim |
| desvios inferior e superior do central | tabela do LEIAME §7.3 | c_s −3,069/+0,371 %; ω0 −2,697/0; c_g,ap −50,31/+2,55; c_g,gás −53,16/+4,54; c_w,vol −19,51/+7,43; c_w,massa −18,71/+0,94; c_e,abs cal −32,60/+29,43; dol −36,22/+47,23; c_e,ΔCa cal −0,15/+46,21; dol −0,15/+65,93 | sim |
| f_star_V / f_star_W | 0,56186 / 0,595309 | 0,5618596 / 0,5953095 | sim |
| refino de f\* (Δm 0,1 → 0,025) | máx. 2,52e-5 | máx. 6,4e-7 com o meu estimador (raiz da quadrática de SI(m) nos três últimos pontos insaturados); f\* exato muda ≤ 5,1e-10 | sim (critério < 1e-4 satisfeito pelos dois estimadores) |
| variação c_g / c_w / c_s com CO2 | 0,501938 / 0,183112 / 0,0306538 | 0,501938 / 0,183112 / 0,0306538 (c_g gás: 0,501658) | sim |
| fechamento y ∝ a_w | +0,32 % / +0,88 % | +0,316 % / +0,882 % | sim |
| conjuntos_vs_matriz | 3,0896e-3 | \|0,0486492/0,0488 − 1\| = 3,0896e-3 (S1g); S1 9,45e-5; S1co2 3,9e-5; S2 1,34e-4 | sim |
| auditoria_cli_vs_versionada | 3,69814e-5 | 0,0263034571/0,0263024844 − 1 = 3,698e-5 (c_g); c_s 1,5e-6; ω0 4,4e-7 | sim |
| flash_identity | 2,22045e-16 | 2,220446e-16 (`facts.json`) | sim |
| selftest_harness | rc 0, 24,4 s | rc 0, 24,3 s, as 5 asserções com os mesmos números; md5 do harness `1f2d7197…` igual ao registrado | sim |

Os conjuntos foram carregados por `vcomum.params_conjunto` (S0, S1, S1co2, S1g, S2) e os valores coincidem com `conjuntos.json` e com as âncoras. O caso S1 vem da tabela versionada, e a diferença para o CLI é ≤ 3,7e-5.

## 6. Referências analíticas (item 6)

As formas fechadas foram derivadas de novo (seção 3) e conferem:

- c_s e ω0 em volume de cristal;
- c_g nas duas bases;
- c_w nas formas aproximada e exata;
- c_e por ΔCa e absoluto;
- f\*_V = 1 − (m0/m_sat)·v_sat/v_b0 e f\*_W = 1 − m0/m_sat;
- W_res;
- conversões de χ, Sa e M.

A direção da dimensão "PR − 6 %" é coerente: a PR do PHREEQC dá V_m do CO2 puro de 66,46 cm³/mol a 50 °C e 150 atm, acima do valor de Span-Wagner (cerca de 62–63 cm³/mol, estimado). Por isso V_m menor reduz c_g,gás e aumenta c_w,vol, como foi implementado.

## 7. Decisões, classes e afirmações do LEIAME (item 7)

- **dpH.** A reprovação literal é robusta. O implementador não alterou o critério e encaminhou a decisão ao autor, como manda a regra 2.7.
  - Testei uma causa alternativa que não estava no relatório: tolerância de convergência ou precisão do gerador (`ph/`). Com `-high_precision false`, `KNOBS -convergence_tolerance 1e-8` ou `1e-6`, o pH do CLI não muda no 4º decimal: 3,0856 / 2,8093 / 2,3416 em m = 0 / 2,5 / 7, contra 3,08577 / 2,80998 / 2,34571 no JSON. A convergência fica descartada como causa.
  - A diferença de pH aparece com TOT(C) igual a 2·10⁻⁷ (m = 0). Isso é compatível com diferença de banco ou de versão na especiação do H⁺, mas não a prova. O LEIAME trata essa explicação como hipótese, o que está correto.
- **Degrau de c_g,ap em m = 1,4.** A atribuição à tabela versionada se sustenta: o resíduo do ajuste de grau 5 é 230 vezes maior na série do JSON que na do CLI (fig. 1a conferida).
- **Classes.** C para as razões e para f\*_V, E para f\*_W e para as variações ao longo do caminho, D para o refino: estão justificadas. A dolomita (12,016 fora de [8, 12]) continua classe C, sem ajuste; a variante a 148 atm (12,031) também reprova.
- **Ajuste para passar.** Não encontrei nenhum indício. Referências, tolerâncias e centrais são os mesmos da r1, e a tolerância de 0,5 % das razões foi fixada antes da execução (desvio 6).
- **Figuras.** As 4 figuras têm 200 dpi, fundo branco (pixel de canto 255,255,255) e rótulos em inglês.
- **Afirmações numéricas do LEIAME.** Conferi as seções 4, 7.1–7.5, 8, 10 e 13. Todas batem, exceto o item 1 da seção 8.

## 8. Pontos menores (não alteram o veredito)

1. **LEIAME §4, linha 58.** Está escrito "f\*_V com CO₂: 0,55988". `ancoras.json` traz 0,5598927, que arredonda para 0,55989. É erro de arredondamento de 1,3·10⁻⁵. Corrigir o texto.
2. **`fatores.CO2_kg_por_kg_agua_para_secar` = 430,63** (em `mapa_unidades.json` e `conjuntos.json`). `compara.py:540` grava `1/c_w_massa`, que é kg de gás úmido por kg de água. Em kg de CO2 por kg de água, o valor é (1 − w)/w = 429,63 (−0,23 %). É pequeno perante qualquer piso de c_w (≥ 19,7 %), mas é um rótulo de unidade errado num entregável que V07 e V09 vão ler ("CO2 acumulado por kg de água"). Corrigir o valor ou renomear a chave.
3. **Base de m_CO2 em c_g,gás.** O valor vem do gás úmido com P_total = 150 atm (sim 8, m_CO2 = 0,80117), enquanto c_g,aparente e o pacote usam P_CO2 = 150 atm (sim 3, m_CO2 = 0,80701). Com a sim 3, c_g,gás = 0,049002 (+0,73 %). Convém declarar a escolha junto da `convencao` de S1g.
4. **Uso do piso a jusante.** O escalar `piso_tolerancia_V05_V12` é a largura total e será aplicado de forma simétrica. Quando o central está na borda (ω0, c_e por ΔCa), isso aceita desvios de 2,7 %, 46 % e 66 % do lado em que a banda não se estende. O relatório ao autor menciona o caso, mas a string `piso_tolerancia_V05_V12_definicao` não diz nada. Sugere-se acrescentar que, quando o sinal do desvio for conhecido, os testes usem `desvio_inf_rel`/`desvio_sup_rel` de `_info`.
5. **Pisos de c_g e c_w dominados pela posição no caminho.** Os pisos de c_g (53–58 %) e de c_w (20–27 %) vêm sobretudo da posição no caminho de evaporação, um efeito que o próprio V01 classifica como E. Está conforme a matriz (dimensão {aquífero, saturação}), mas os testes V05–V12 não devem usar esse piso para absorver uma discrepância estrutural já prevista. Fica como observação para o autor.
6. **Ponto final do caminho na fig. 2b.** O fim da curva (m ≈ 6,19, caminho com CO2) não é o mesmo estado da âncora "saturação" usada em `variacao_c_g_caminho` (sim 9, salmoura saturada sem CO2, m = 6,318). As duas leituras diferem por menos de 3 % em c_g e não mudam a conclusão.

## 9. Conclusão

Todas as métricas-chave foram recalculadas por um script novo e independente, a partir de saídas do PHREEQC rerodadas nesta auditoria (idênticas byte a byte às armazenadas), de uma regeneração própria da tabela de 71 pontos e dos CSV da bateria. Todas concordam com `veredito.json` até o último algarismo impresso.

O ponto material da rodada 1 foi corrigido conforme a letra da matriz e está declarado de forma consistente em `mapa_unidades.json`, `conjuntos.json`, `bandas.csv`, `veredito.json` e no LEIAME (§4, §7.3, §9 item 12, §13). As conversões de unidade e base estão corretas. A única exceção é o rótulo de um fator informativo (item 2 da seção 8), com efeito de 0,23 %.

As duas reprovações literais foram relatadas sem ajuste de critério. Pela regra 2.7, `dpH_max_caminho` (4,15·10⁻³ > 2·10⁻³) mantém a escada parada até a decisão do autor; a razão de c_e da dolomita (12,016) é classe C e não interrompe a escada. Testei a hipótese de convergência numérica para o dpH e ela foi descartada; a causa continua não identificada.
