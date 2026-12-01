# V01 — Auditoria adversarial, rodada 1

Data: 2026-10-07. Objeto: `V01_ancoras/` (scripts, `pqi/`, `resultados/`, `figuras/`, `LEIAME.md`) e o relatório do implementador.
Veredito da auditoria: **issues** (um ponto material; todas as métricas-chave foram recalculadas e concordam).

Scripts e saídas desta auditoria (fora do projeto, somente leitura nos arquivos de V01):
`/tmp/claude-1001/-home-labmec-Documentos/9eb07181-f416-4057-b498-a6985db7783e/scratchpad/aud/`
(`audit.py`, `extra.py`, `audit_out.json`, `tab/gen.py`, reexecuções do PHREEQC em subpastas, `selftest.log`).
Nenhum arquivo de V01, do pacote, da bateria ou de resultados armazenados foi alterado. O único arquivo gravado em V01 é este.

## 1. O que foi refeito de forma independente

1. **Reexecução do PHREEQC.** Os sete `.pqi` de V01 (`v01_ancoras_*` nas quatro variantes e os três caminhos) foram rodados de novo com o CLI 3.8.6 em diretórios próprios. Código de saída 0, nenhum `ERROR`. Os `.sel` de `v01_ancoras_50C_150atm` e `v01_caminho_dm0p025` saem idênticos byte a byte aos de `resultados/saida_phreeqc/` (`cmp`). `checar_pqi.py`: OK; nenhum caractere fora de ASCII nos `.pqi`.
2. **Tabela de 71 pontos do pacote.** Ela foi regenerada sem o `pqcli.py` do implementador: o texto de entrada sai de `saltfines.chemistry.phreeqc.build_input(Conditions(50, 150, "pitzer.dat"), default_molality_grid())`, roda no CLI e o `.sel` é lido por um parser próprio (`tab/gen.py`). A comparação com `chemistry/reference/brine_50C_150bar_pitzer.json` usa fórmulas próprias: ρ e a_w da linha seca; m_CO2 = TOT("C") da linha com CO2; c_g,ap = (V_CO2 − V_seca)/V_CO2; ω de cristal = m·V_hal·ρ/(1000 + 58,4428m).
3. **Âncoras, razões, bandas, caminho, f\* e ponte.** Foram recalculados por `audit.py` diretamente dos `.sel`/`.xls` brutos e dos CSV da bateria (`01_equilibrio_CO2_salmoura/resultados/A1_solubilidade_CO2_60C_rmrun.csv` e `A2_solubilidade_halita_rmrun.csv`), sem importar `compara.py`. O estimador de f\* na grade é outro: interpolação linear do SI em m, em vez da extrapolação em log m usada pelo implementador.
4. **Autotestes.** `selftest_harness.py` foi rodado de novo: código 0, 24 s, as cinco asserções com os mesmos números de `resultados/selftest_harness.json`. `python -m comum.vcomum`: autoteste OK, sem alterar `V01_ancoras/resultados/veredito.json`, cujo mtime continua 17:47:40.

## 2. Conformidade com a especificação (item 1)

- Blocos (i)–(vi) da matriz: todos presentes em `pqi/v01_ancoras_50C_150atm.pqi`. O manifesto liga cada simulação a um bloco (sim 2–26); a ordem foi conferida contra o `.pqi`.
- Os entregáveis `conjuntos.json` (S0, S1, S1co2, S1g, S2 e S3, este como experimental) e `mapa_unidades.json` (V_hal, V_cal, v_b0, v_bCO2, v_sat, W_res, V_w, V_m, y0, y_sat, c_e por ΔCa, f\*_V, f\*_W) existem e têm as chaves pedidas.
- As entradas m3_02, m3_04 e m3_05 de M3, que a matriz manda "reaproveitar", não foram usadas; o conteúdo delas foi refeito nos novos `.pqi`. Não enfraquece o teste.
- Os desvios 1–11 do LEIAME (§9) foram conferidos e estão justificados. Nenhum deles afrouxa um critério:
  - dpH foi avaliado no domínio mais exigente;
  - a faixa 8–12 de c_e foi aplicada sem arredondamento;
  - a ponte usa a entrada da bateria com só o banco trocado, que é a definição do viés de banco.
- **Desvio não declarado** (seção 6, ponto material): a "largura da banda" que vira piso de tolerância foi gravada como meia largura relativa ao valor central.

## 3. Unidades e bases (item 2)

Rederivações (valores de `audit.py`):

| Grandeza | Rederivação | Valor auditado | Relatado |
|---|---|---|---|
| Pressão | `Conditions.pressure_bar = 150` vai para `pressure 150` e `CO2(g) log10(150) = 2.176091`; o PHREEQC lê atm (`Pressure (atm) = 150.00` no `.pqo`). O alvo é a pressão parcial; φ = 0,476 aplicado internamente (SI impresso 1,854 = log10(150·0,476)). | 150 atm | 150 atm |
| 148,04 atm | m_CO2 −0,247 %; c_s −1,08·10⁻⁴ (relativo) | | −0,25 %; 1·10⁻⁴ |
| V_hal | 58,4428/2,165 | 26,994365 | 26,99436 (a matriz traz 26,9935, erro de digitação de 3·10⁻⁵) |
| c_s | m_sat·V_hal/(SOLN_VOL/TOT(water)); mesmo valor pela forma m·V_hal·ρ/(1000 + mM) | 0,1486614 | 0,148661 |
| ω0 | m0·V_hal/v_b0, v_b0 = 1059,640 cm³/kgw | 0,0651346 | 0,065135 |
| c_g aparente | (V_CO2 − V_seca)/V_CO2, definição de `phreeqc.py::_ponto`; V̄_CO2 = 35,4695 cm³/mol | 0,0263022 | 0,026302 |
| c_g em volume de gás | m_CO2·[GAS_VM/(1 − y)]/(SOLN_VOL/TOT(water)) | 0,0486492 | 0,048649 |
| receita de M3 | mesma, com SOLN_VOL sem dividir por TOT(water) = 0,99698 | 0,0487966 | 0,0488 (M3) |
| c_w volume | y·V_w/GAS_VM = 0,0056538 × 18,11597/65,7079 | 0,00155879 | 0,0015588 |
| c_w massa | y·M_w/(y·M_w + (1 − y)·M_CO2) | 0,00232216 | 0,0023222 |
| c_e por ΔCa (calcita, SI −1) | (0,0397704 − 0,0051558)·36,9/(SOLN_VOL/TOT(water)) | 0,00117199 | 0,0011720 |
| c_e absoluto | calcita 0,00134656; dolomita 0,00124838 (1 Ca por fórmula, V_dol 64,5) | | iguais |
| f\*_V, f\*_W | 1 − ω0/c_s = 1 − (m0/m_sat)·v_sat/v_b0; 1 − m0/m_sat | 0,5618596; 0,5953095 | 0,56186; 0,59531 |
| idem com CO2 | | 0,5598927; 0,5870176 | 0,55988; 0,58700 |
| W_res | 0,30 × 0,558/1,05964 (φ0 e s_wr de `parameters.py`) | 0,157978 kgw/L de rocha (0,153823 com v_bCO2) | 0,15798 (0,15382) |

A correção de c_g,gás em relação a M3 (−0,31 %) é inequívoca: m_CO2 é por kg de água e precisa do volume por kg de água. Ca_eq a 150 atm é igual para SI −1, −2 e −3,5 (0,0397704 nos três), porque calcita e CO2 abertos fixam o estado final só com Na, Cl, T e P. O achado 5 do LEIAME está correto.

Os itens de transporte da lista (efluente t_n − dt/2 contra (n + ½)dt_P, face contra célula, Courant por portador, base de PV) não se aplicam: V01 não tem transporte nem simulação.

## 4. Entradas e saídas do PHREEQC (item 3)

- Banco: `pitzer.dat`, md5 `0cb9cd2a566e256ff616982e5f2c2169`, igual à cópia em `phreeqc-3.8.6-17100/database/`. `phreeqc.dat` só nas variantes rotuladas.
- T = 50 °C em todos os blocos de V01. `GAS_PHASE -fixed_pressure -pressure 150 -volume 2`: cerca de 30 mol de gás por kgw, logo y e GAS_VM ficam bem definidos (são intensivos). A massa de água cai para 0,99698 kgw, o que justifica o uso de TOT(water).
- Caminho de evaporação: as quantidades cumulativas de `REACTION H2O -1` conferem com n = 55,508(1 − m0/m). Por exemplo, 2,08929 mol dá m = 2,6568, e o último valor da grade de 0,1 corresponde a m = 6,5568 (o LEIAME diz "até 6,6", diferença irrelevante). O caminho de 101 passos retira 34,00477 mol, o que dá m nominal 6,6.
- Avisos em todos os `.pqo`: só "Database file from DATABASE keyword is used; command line argument ignored" (11 ocorrências, uma por rodada), como o LEIAME afirma. Não aparece nenhuma falha de convergência.
- TRANSPORT e KINETICS não se aplicam.

## 5. Harness (item 4)

Nenhum `Model` é construído, logo não há P1/P2, n_cuts nem balanços; os cabeçalhos de `roda_saltfines.py` e `roda_phreeqc.py` declaram isso. A única substituição em tempo de execução, `pqcli.install()` em `roda_phreeqc.py`, está declarada no cabeçalho e no LEIAME §5. A auditoria regenerou a mesma tabela sem ela (seção 1, item 2). O autoteste do harness foi reproduzido.

## 6. Métricas recalculadas (item 5)

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| rel_JSON (máx. 71 pontos) | 5,06447e-5 (c_g,ap, m = 7) | 5,06447e-5 (c_g,ap, m = 7); ρ 1,20e-6, a_w 4,84e-8, m_CO2 1,21e-5, ω 1,20e-6 | sim |
| dpH_max_caminho | 4,15422e-3 (m = 7) | 4,15422e-3 (m = 7); dpH ≈ 6,38e-4·m − 6,4e-4 | sim |
| dpH_aquifero | 7,45107e-4 | 7,4512e-4 (interpolação linear entre 2,5 e 2,6) | sim |
| e_msat | 6,86454e-7 | 6,86454e-7 (m_sat = 6,3179143) | sim |
| e_msat_co2 | 6,05281e-6 | 6,05281e-6 (6,1910625) | sim |
| ponte_m_CO2 | +0,518091 % | +0,518091 % (0,82845/0,82418); nos 30 casos de A1, o viés vai de +0,41 % a +0,62 % | sim |
| ponte_y_H2O, a_w, a_w sem CO2, m_sat, m_sat com CO2 | −1,01e-4; −9,86e-5; 0; 0; −9,56e-5 | iguais | sim |
| razões c_s / c_s com CO2 / ω0 | 1,74894 / 1,80425 / 1,99587 | 1,748941 / 1,804248 / 1,995868 | sim |
| razões c_g aparente / gás | 6,08314 / 3,28885 | 6,083142 / 3,288850 | sim |
| razões c_w volume / massa | 51,3218 / 34,4507 | 51,32180 / 34,45069 | sim |
| razões c_e absoluto (calcita / dolomita) | 11,1395 / 12,0156 | 11,13952 / 12,01559; variantes 11,154/12,031 (148 atm) e 8,606/8,161, 8,618/8,175 (phreeqc.dat) | sim |
| razões c_e por ΔCa (calcita / dolomita) | 12,7987 / 13,7547 | 12,79872 / 13,75470 | sim |
| bandas [mín, máx] (10 constantes) | `bandas.csv` | idênticas até o 6º algarismo (`audit_out.json`, chave `bandas`) | sim |
| f_star_V / f_star_W | 0,56186 / 0,595309 | 0,5618596 / 0,5953095 | sim |
| refino de f\* (grade 0,1 → 0,025) | máx. 2,52e-5 | máx. 2,31e-5 com outro estimador (linear em m); f\* exato muda ≤ 5,1e-10 | sim (critério < 1e-4 satisfeito pelos dois estimadores) |
| variação c_g / c_w / c_s com CO2 | 0,501938 / 0,183112 / 0,0306538 | 0,501938 / 0,183112 / 0,030654 | sim |
| fechamento y ∝ a_w | +0,32 % / +0,88 % | +0,316 % / +0,882 % | sim |
| auditoria CLI × versionada | 3,698e-5 | 3,698e-5 (c_g: 0,02630346/0,02630248 − 1) | sim |
| selftest_harness | rc 0, 24,4 s | rc 0, 24 s | sim |
| flash_identity | 2,22e-16 | 2,220446e-16 (`facts.json`) | sim |

Afirmações secundárias do LEIAME, também conferidas: razão de c_e na saturação, 16,51 (calcita) e 18,82 (dolomita); c_e com `phreeqc.dat` contra pitzer, +29 % (calcita) e +47 % (dolomita), compatível com a faixa "30–47 %"; ΔCa entre 0,001172 e 0,001315 para SI de −1 a −3,5.

## 7. Referências analíticas (item 6)

As formas fechadas de f\*_V, f\*_W, c_s, ω0, c_g nas duas bases, c_w e c_e foram derivadas de novo (seção 3) e conferem. Duas observações de base, menores:

- **c_g em volume de gás.** O implementador usa V_m,CO2 = GAS_VM/(1 − y): todo o volume do gás é atribuído ao CO2. No saltfines o gás tem fração de água w_g = c_w, e a identidade do flash conta como CO2 só S_g(1 − w_g). Com c_w físico, a forma coerente é (GAS_VM − y·V_w)/(1 − y), que dá c_g,gás = 0,0485734 (−0,16 %). Com o c_w = 0,08 que S1g herda de S0, a conversão volume de C → mol muda 8 %. Ambas as diferenças ficam dentro da banda (29 %), mas a convenção deve ser declarada em `conjuntos.json` para S1g.
- **Fator M → mol/kgw.** Em `mapa_unidades.json`, `fatores.M_para_mol_mineral_por_kgw` = "n = M v_b/V_mineral". M é por volume poroso e o equilíbrio é M = c_eq·S_l (`kinetics.py:116`), logo a conversão por kg de água é n = M·v_b/(S_l·V_mineral). A forma gravada só vale com S_l = 1.

## 8. Decisões e classes (item 7)

- **dpH.** A falha literal (4,15·10⁻³ > 2·10⁻³) é robusta ao domínio: restrito a m ≤ m_sat, o máximo ainda é 3,6·10⁻³, e o critério é violado para m > 4,35. O implementador não alterou o critério e encaminhou a decisão ao autor, o que está correto. A afirmação de que o pH não entra no modelo nem nos testes seguintes foi verificada: fora de `chemistry/`, nenhum uso de `.ph` no pacote; zero ocorrências de pH nas entradas V02–V12 de `matriz_validacao.json`.
  - A atribuição à versão do gerador continua sendo hipótese, sem prova: só existe uma versão do `pitzer.dat` nesta máquina. A figura 1b mostra dpH ≈ 1,2·10⁻⁴ já em m = 0 e um mínimo perto de m = 1,1. Isso é compatível com uma diferença de banco, mas não a demonstra.
  - A suspeita de que o limiar 2·10⁻³ veio do valor relativo de M3 (1,8·10⁻³) é plausível: M3 §4.2 traz "pH 1,8·10⁻³" na coluna de diferença relativa. Pela regra 2.7, a escada fica parada até a decisão.
- **Classe "none" na linha dpH.** As classes D/M/C/E não cobrem falha de ferramenta, e a matriz manda tratá-la como interrupção. Rotular explicitamente como "ferramenta" deixaria o veredito mais legível. Ponto menor.
- **Dolomita 12,016 fora de [8, 12].** Classe C, sem efeito de interrupção, como a matriz prescreve. Não houve ajuste: o valor central é o da âncora pitzer/150 atm, e a variante a 148 atm (12,031) também falha.
- **Tolerância de 0,5 % nas razões.** Foi fixada pelo implementador; a matriz não dá tolerância. A maior diferença observada é 0,27 % (c_g,gás, 3,2888 contra 3,28), consequência da correção de M3. Não há indício de ajuste.
- **Salto em fig1a.** A diferença relativa de c_g,ap salta de cerca de 1·10⁻⁶ para 3·10⁻⁵ em m = 1,4. É um degrau na tabela versionada (volumes com diferença de ~1·10⁻⁶ a partir de m = 1,4), coerente com a mesma diferença de gerador que aparece no pH. Não muda o veredito (5·10⁻⁵ < 1·10⁻⁴), mas não é comentado no LEIAME.

## 9. Ponto material

**Piso de tolerância de V05–V12 gravado como meia largura relativa ao valor central, embora as bandas sejam fortemente assimétricas em torno desse valor.**

A matriz diz: "A largura de cada banda vira a tolerância mínima dos testes seguintes". `compara.py` grava em `mapa_unidades.json`, chave `piso_tolerancia_V05_V12`, o valor `meia_largura_rel = 0,5·(máx − mín)/central`. Os testes seguintes comparam contra o valor central (S1/S2), e o central fica na borda de várias bandas:

| Constante | Piso gravado | Desvio do central até o mín. | Até o máx. | Largura total/central |
|---|---|---|---|---|
| c_s | 1,72 % | −3,07 % | +0,37 % | 3,44 % |
| ω0 | 1,35 % | −2,70 % | 0 | 2,70 % |
| c_g aparente | 26,4 % | −50,3 % | +2,6 % | 52,9 % |
| c_g gás | 28,8 % | −53,2 % | +4,5 % | 57,7 % |
| c_w volume | 13,5 % | −19,5 % | +7,4 % | 26,9 % |
| c_w massa | 9,8 % | −18,7 % | +0,9 % | 19,7 % |
| c_e por ΔCa, calcita | 23,2 % | −0,15 % | +46,2 % | 46,4 % |
| c_e por ΔCa, dolomita | 33,0 % | −0,15 % | +65,9 % | 66,1 % |

O piso gravado é inconsistente com o próprio V01: `variacao_c_s_com_CO2` = 3,07 % é maior que o piso de c_s (1,72 %). Um teste posterior que compare S1 com um PHREEQC saturado em CO2 reprovaria por uma diferença que o próprio V01 já explicou. A troca de "largura" por "meia largura" não aparece nos desvios do LEIAME (§9). As bandas [mín, máx] estão corretas; o problema está só no escalar que os testes seguintes vão ler.

Correção pedida:
- gravar como piso a largura total relativa, conforme a letra da matriz, ou o maior desvio unilateral max(|mín − central|, |máx − central|)/central;
- manter a meia largura apenas como informação;
- registrar a escolha como desvio no LEIAME (§4, §7.3 e §9) e no veredito (notas das linhas `banda_*`).

## 10. Pontos menores

1. A convenção de V_m,CO2 em c_g,gás (GAS_VM/(1 − y) contra (GAS_VM − y·V_w)/(1 − y), −0,16 %) e a interação de S1g com c_w = 0,08 deveriam ser declaradas em `conjuntos.json`.
2. `fatores.M_para_mol_mineral_por_kgw` omite a divisão por S_l.
3. dpH com classe "none"; sugerido o rótulo "ferramenta".
4. O degrau de c_g,ap em m = 1,4 na comparação CLI × JSON não é comentado.
5. O texto do LEIAME diz que os caminhos vão "até m = 6,6". A grade de 0,1 termina em 6,5568 e a de 0,025 em 6,5818; só o caminho de 101 passos chega a 6,6. Irrelevante para f\*.
6. m3_02, m3_04 e m3_05 de M3 não foram reaproveitados; o conteúdo foi refeito, sem prejuízo.
7. O implementador relatou nproc = 1; nesta sessão `nproc` = 24. Sem efeito.

## 11. Conclusão

Todas as métricas-chave de V01 foram recalculadas a partir das saídas brutas, e de uma regeneração própria da tabela do pacote, e concordam com o relatado no 4º–6º algarismo. As entradas do PHREEQC representam o que o LEIAME afirma, e as conversões de unidade e base estão corretas. As duas reprovações literais foram relatadas sem ajuste de critério: dpH, que pela regra 2.7 aguarda decisão do autor, e a razão de c_e da dolomita (classe C). O ponto material está num entregável para os testes seguintes: o piso de tolerância derivado das bandas subestima até 2× o desvio unilateral em relação ao valor central e contradiz a variação de c_s com CO2 medida no próprio V01. Corrigido esse ponto, V01 fica confirmado, com a ressalva de gating do dpH.
