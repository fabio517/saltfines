# V01 — Âncoras termodinâmicas, mapa de unidades e conjuntos S0–S3 e S3A (N0)

Teste de base da matriz de validação (`00_mapas/MATRIZ_VALIDACAO.md`, seção V01; `matriz_validacao.json`, entrada `V01`). Data da execução: 2026-10-07; revisão 3 (conjuntos S3 e S3A conforme a decisão do autor): 2026-10-09; revisão 4 (decisões do autor sobre a escada, D1: o pH passa a informativo): 2026-10-13. Todos os números citados abaixo estão em arquivos de `resultados/`; o arquivo de origem é indicado entre parênteses.

## 1. Objetivo

1. Verificar se o PHREEQC CLI 3.8.6 com `pitzer.dat`, a 50 °C, 150 atm e NaCl 2,5568 mol/kgw, reproduz a tabela de salmoura versionada no pacote (`saltfines/chemistry/reference/brine_50C_150bar_pitzer.json`) com erro relativo ≤ 1·10⁻⁴.
2. Determinar, para cada fechamento constante de `Params` (`c_s`, `omega_0`, `c_g`, `c_w`, `c_e`), o valor físico em cada base possível, a razão declarado/físico e uma banda de incerteza explícita (banco, rótulo de pressão, presença de CO₂, posição no caminho de evaporação, equação de estado do gás).
3. Fixar os conjuntos de parâmetros S0, S1, S1co2, S1g, S2, S3 e S3A (sensibilidade) e a tabela única de conversão de unidades usada pelos testes V02–V12 (`resultados/conjuntos.json`, `resultados/mapa_unidades.json`).
4. Criar o módulo compartilhado `../comum/vcomum.py` e confirmar a pré-condição do harness (`../selftest_harness.py`).

## 2. Lado PHREEQC

Entradas em `pqi/` (ASCII puro, todas aprovadas por `00_ferramentas/checar_pqi.py`; ver `resultados/checagem_pqi.json`), geradas por `gera_pqi.py`. O mapa número de simulação → bloco está em `pqi/manifesto_pqi.json`.

| Arquivo | Conteúdo |
|---|---|
| `v01_ancoras_50C_150atm.pqi` | arquivo principal (pitzer.dat, 150 atm). Blocos: (i) água pura e salmoura m₀ sem CO₂ (linha `i_soln`) e com `EQUILIBRIUM_PHASES CO2(g) 2.176091` (linha `react`): SOLN_VOL, RHO, ACT("H2O"), TOT("C(4)"), pH; (ii) água pura + `Halite 0 10`, sem e com CO₂; salmoura saturada gravada (`SAVE solution 10`) e depois equilibrada com CO₂ sem halita; (iii) `GAS_PHASE -fixed_pressure 150` com CO2(g)+H2O(g) sobre água pura, salmoura m₀ e salmoura saturada (y_H2O, GAS_VM) e só com CO2(g) (V_m do CO₂ puro e seco); (iv) salmoura de formação m₀ + Calcite (ou Dolomite) + CO2(g) SI −1,0 (sensibilidades −2,0 e −3,5), seguida de Calcite (Dolomite) + CO2(g) a log₁₀150: Ca_form, ALK0, Ca_eq; e Ca absoluto em salmoura de NaCl puro (m₀ e saturada); (vi) volume molar da água pura = 18,0153/RHO |
| `v01_ancoras_50C_148p04atm.pqi` | idem a 148,04 atm (= 150 bar), sensibilidade |
| `v01_ancoras_phreeqcdat_50C_{150atm,148p04atm}.pqi` | idem com `phreeqc.dat`, sensibilidade rotulada |
| `v01_caminho_dm0p100.pqi`, `v01_caminho_dm0p025.pqi` | (v) evaporação de 1 kgw de salmoura m₀ por `REACTION H2O -1` com quantidades cumulativas que dão grade uniforme em molalidade nominal (passo 0,1 e 0,025 mol/kgw) até m nominal 6,6 (a grade de passo 0,1 termina em 6,5568 e a de 0,025 em 6,5818, ambas acima de m_sat), com `Halite 0 0`, sem e com `CO2(g) 2.176091` |
| `v01_caminho_101passos.pqi` | (v) mesma evaporação com `REACTION H2O -x ... in 101 steps` (água retirada uniforme), como na matriz |
| `A1_solubilidade_CO2_60C.pqi`, `A2_solubilidade_halita.pqi` | cópias da bateria (`01_equilibrio_CO2_salmoura/`); só a linha `DATABASE` foi trocada |
| `m3_01_co2_pitzer_60C_148p04atm_ponte_bateria.pqi`, `m3_03_gas_umido_pitzer_60C_148p04atm_ponte_bateria.pqi` | cópias sem alteração de `00_mapas/pqi/` (ponte de M3) |

Execução por `vcomum.run_pqi` (diretório temporário, linha `DATABASE` trocada, md5 do banco e versão gravados em cada `resultados/phreeqc_*.json`). `pitzer.dat` md5 `0cb9cd2a566e256ff616982e5f2c2169`, `phreeqc.dat` md5 `8962afe4…` (campo `meta.phreeqc_run.db_md5`). O único aviso do PHREEQC em todas as rodadas é "Database file from DATABASE keyword is used; command line argument ignored", esperado porque o banco vai na linha `DATABASE` e no comando.

O caminho de 71 pontos da tabela do pacote foi regenerado com a própria função `saltfines.chemistry.phreeqc.build_path`, com o backend CLI de `00_mapas/ferramentas/pqcli.py` injetado em tempo de execução (`resultados/tabela_cli386_pitzer.json`, `tabela_cli386_phreeqc.json`).

## 3. Lado saltfines

Sem simulação (`roda_saltfines.py`). Grava em `resultados/saltfines_lado.json`:

- `Params()` padrão completo;
- `unit_audit()` com a tabela versionada e com a tabela regenerada pelo CLI (`unit_audit(brine=...)`, argumento público); as correções diferem em no máximo 3,7·10⁻⁵;
- `cases.calibrated_case().overrides` (origem de S1);
- identidade do flash `S_g(1 − w_g) + S_l χ = C`: 2,2·10⁻¹⁶ (`cilamce_presentation/verificacao_numerica/facts.json`, `kinetic.flash_identity_err`, resultado armazenado).

Pré-condição do harness: `selftest_harness.py` rodou com código de saída 0 em 24,4 s, cinco asserções aprovadas (`resultados/selftest_harness.json`).

## 4. Mapeamento

Notação: m₀ = 2,5568 mol/kgw (13 %p), V_hal = 58,4428/2,165 = 26,99436 cm³/mol (`saltfines.chemistry.units.V_HALITA`), V_cal = 36,9 e V_dol = 64,5 cm³/mol (`-Vm` dos dois bancos), V_w = 18,0153/ρ_w. Volumes por kg de água (cm³/kgw) são SOLN_VOL/TOT("water"); v_bCO2 é o SOLN_VOL do sistema feito com 1 kgw inicial e saturado em CO₂.

| Grandeza | Fórmula | Valor central (pitzer, 150 atm) |
|---|---|---|
| c_s (cristal) | m_sat·V_hal/v_sat | 6,317914 × 26,99436/1147,23 = 0,148661 |
| c_s com CO₂ | m_sat,CO2·V_hal/v_sat,CO2 | 0,144104 (m_sat,CO2 = 6,191063) |
| ω₀ (cristal) | m₀·V_hal/v_b0 | 0,065135 (v_b0 = 1059,64) |
| ω₀ sobre salmoura com CO₂ | m₀·V_hal/v_bCO2 | 0,063421 (v_bCO2 = 1088,26) |
| base mássica | w = 58,4428m/(1000 + 58,4428m) | 0,13000 (m₀); 0,26967 (m_sat) |
| c_g aparente | (v_bCO2 − v_b0)/v_bCO2 (definição de `chemistry/phreeqc.py`) | 0,026302; V̄_CO2 = 35,470 cm³/mol |
| c_g volume de gás | n_CO2·V_m,CO2/V_salmoura, n_CO2 = TOT("C(4)")·TOT("water"), V_m,CO2 = GAS_VM/(1 − y) | 0,048649 |
| c_w volume | y·V_w/V_m,gás | 0,005654 × 18,1160/65,708 = 0,0015588 (forma exata c_w/(1 − c_w) = [y/(1 − y)]V_w/V_m,CO2: 0,0015564) |
| c_w massa | y·M_w/(y·M_w + (1 − y)M_CO2) | 0,0023222 |
| c_e por ΔCa (c_e de S3) | (Ca_eq − Ca_form)·V_cal/v_b, v_b = v_eq | (0,039770 − 0,005156) × 36,9/1089,84 = 0,0011720 (definição e banda: subseção 4.1) |
| c_e absoluto (limite superior) | Ca_eq·V_cal/v_b, salmoura de NaCl puro | 0,0013466 (calcita); 0,0012484 (dolomita) |
| f*_V | 1 − ω₀/c_s | 0,56186 (com CO₂: 0,55988) |
| f*_W | 1 − m₀/m_sat | 0,59531 (com CO₂: 0,58700) |
| W_res | φ₀·s_wr/v_b0 | 0,15798 kgw por L de rocha (0,15382 com v_bCO2) |

Bandas (`resultados/bandas.csv`): mínimo e máximo do valor físico sobre as dimensões aplicáveis a cada constante: banco {pitzer, phreeqc.dat} × pressão {150; 148,04 atm} × presença de CO₂ (c_s, ω₀) × posição {aquífero, saturação} (c_g, c_w, c_e absoluto) × EOS {PR, PR − 6 % em V_m} (c_g em volume de gás, c_w em volume) × SI(CO₂) da salmoura de formação {−1; −2; −3,5} (c_e por ΔCa). O piso de tolerância para V05–V12 é a **largura total relativa** da banda, (máx − mín)/central, conforme a matriz ("a largura de cada banda vira a tolerância mínima"); está em `mapa_unidades.json`, chave `piso_tolerancia_V05_V12`. O valor central pertence à banda em todos os casos (verificado por asserção em `compara.py`), de modo que a largura total é maior ou igual ao maior desvio unilateral do central. Os desvios inferior e superior, o maior desvio unilateral e a meia largura ficam em `piso_tolerancia_V05_V12_info` e em `bandas.csv`, apenas como informação. Na primeira versão deste teste gravou-se a meia largura; a correção está na seção 13.

Conversão do mineral por kg de água (`mapa_unidades.json`, `fatores`): M é volume de mineral por volume poroso e o equilíbrio é M = c_eq·S_l (`kinetics.py:116`), logo n [mol/kgw] = M·v_b/(S_l·V_mineral). A versão inicial omitia S_l.

### 4.1 c_e físico de S3 (decisão do autor de 09/10/2026)

`00_mapas/DECISAO_AUTOR_gamma_diss.md`: γ_diss é a fração carbonática da rocha (leitura de Wang et al., 2022) e c_e é volume de mineral dissolvido por volume de salmoura, comparável a ΔCa·V_cal/V_b do PHREEQC. Em S3 isso fixa a leitura de γ_diss (0,042 mantido); sobra incerteza só na base de c_e, documentada aqui (`resultados/ce_fisico.json`, métricas `S3_c_e_fisico` e `S3_c_e_banda`).

**Definição adotada.** c_e = (Ca_eq − Ca_form)·V_cal/V_b, onde Ca_form = 0,005156 mol/kgw é a salmoura de formação (NaCl 2,5568 m, calcita em equilíbrio, SI(CO₂) = −1), Ca_eq = 0,039770 mol/kgw é a mesma salmoura saturada em CO₂ a 150 atm com calcita (CO₂(g) fixo, sistema aberto, como em V01), V_cal = 36,9 cm³/mol, `pitzer.dat`, 50 °C. Valor: 0,0011720 (razão declarado/físico 12,80).

**Base de volume.** O modelo usa M = c_eq·S_l, com c_eq = c_e·χ/c_g (`kinetics.py:116`): c_eq·S_l é volume de mineral por volume poroso, e S_l·φ é o volume de líquido. No saltfines o líquido inclui o CO₂ dissolvido: χ e c_g são volume de CO₂ por volume de salmoura, e no bifásico ω = ω₀(1 − c_g) (M4; ω₀(1 − c_g) com c_g aparente é exatamente m₀·V_hal/v_bCO2). Logo a base coerente é o volume da salmoura em equilíbrio, com CO₂ e Ca dissolvidos, v_eq = SOLN_VOL/kgw = 1089,84 cm³/kgw (bloco `iv_eq_calcite_si-1.0`). É também a base com que V01 já calculava c_e por ΔCa; o valor numérico de c_e não muda em relação à antiga S3.

**Banda de incerteza** (alternativas isoladas a partir do central, `resultados/ce_fisico.json`):

| Eixo | Alternativa | c_e | Δ vs central |
|---|---|---|---|
| central | aberto, V_b = v_eq (1089,84) | 0,0011720 | 0 |
| base de volume | v_bCO2 = 1088,26 (CO₂ sem Ca) | 0,0011737 | +0,14 % |
| base de volume | v_b0 = 1059,64 (salmoura seca; base de ω₀, c_s e de n em V06) | 0,0012054 | +2,85 % |
| base de volume | salmoura de formação, 1059,94 | 0,0012051 | +2,82 % |
| aberto × fechado | Ca fechado da coluna V06 (0,0395096) − Ca_form, V_b = v_eq | 0,0011632 | −0,75 % |
| aberto × fechado | idem, V_b = v_b0 | 0,0011963 | +2,07 % |
| SI(CO₂) da formação | −2 / −3,5 | 0,0012637 / 0,0013154 | +7,83 % / +12,23 % |
| banco e pressão | `pitzer.dat` 148,04 atm | 0,0011702 | −0,15 % |
| banco e pressão | `phreeqc.dat` 150 / 148,04 atm | 0,0015548 / 0,0015525 | +32,66 % / +32,46 % |

Banda: [0,0011632, 0,0015548], largura total relativa 33,4 % (desvios −0,75 % / +32,7 %; o central fica na borda inferior, e o limite superior vem do `phreeqc.dat`, que não reproduz a tabela de CO₂ do pacote). Sem o `phreeqc.dat`, o maior desvio é +12,2 % (SI da formação). A base de volume (v_eq contra v_b0, 2,85 %) e o sistema aberto contra o fechado (−0,75 % a +2,07 %) são pequenos diante do SI da formação e do banco. A variante fechada é um híbrido (Ca fechado de V06, sem formação, menos Ca_form de V01): não foi rodada uma mistura fechada partindo da salmoura de formação. Fora do conceito de ΔCa, o c_e absoluto (sem subtrair Ca_form) vale 0,0013466 (aberto, v_eq, +14,9 %) e 0,0013758 (fechado, v_b0, +17,4 %); este último é o que V06 identificou como coerente com a frente da coluna C2, porque o influente não tem Ca. Os dois ficam dentro da banda. `mapa_unidades.json` guarda o piso de tolerância `c_e_S3` (33,4 %) para V05–V12.

**Escolha e ressalva.** Manteve-se ΔCa sobre a salmoura de formação em aberto, na base v_eq, como o autor descreve (formação saturada em CO₂ a 150 atm). Testes que comparem a velocidade da frente com a coluna fechada de V06 devem declarar a base de n: V06 converte n com v_b0, o que desloca Δc/n em até +2,85 % em relação a v_eq.

**Fator de desagregação (classe E).** Com γ_diss = 0,042, o volume de poro criado por volume de salmoura é c_eq/γ = 0,027905 (com χ = c_g), contra o volume de mineral dissolvido c_eq = 0,0011720; o fator é 1/γ = 23,81, e o volume desagregado que não se dissolve (origem dos finos) é c_eq(1 − γ)/γ = 0,026733. Em S0 (c_e = 0,015) o poro criado seria 0,3571 (R1 de V06: 265× o físico). Esse fator é uma hipótese de modelo (Wang et al.), fora do alcance do PHREEQC, que só fixa o volume de mineral dissolvido; é registrado como hipótese estrutural (métrica `S3_fator_desagregacao_1_sobre_gamma`, classe E), não como erro de calibração. Em S3A (γ = 1) o fator vale 1.

**Frente C2 na leitura do autor (algébrico, sem simulação).** n = γ·D_max/φ₀ = 0,042 × 0,015/0,30 = 0,0021 (φ_max_ratio = 1,05) e v_f/v = Δc/(n + Δc) = 0,3582 com c_e = 0,0011720 e c_inlet = c_g (extremos da banda de c_e: 0,3565 e 0,4254), sem o acoplamento C–φ de V06. Não é correspondência com a coluna do PHREEQC: esta tem 5 % vol de calcita, e a comparação exige converter o inventário γ·D_max para mol/kgw (decisão do autor, item 4). Métrica `S3_vf_v_RH_previsto`.

## 5. Patches e alterações de Params

- Nenhum patch P1/P2: não há `Model` construído neste teste.
- Nenhum `Params` alterado; os conjuntos só são gravados e validados por `Params().replace(**overrides)`.
- Substituição em tempo de execução, apenas em `roda_phreeqc.py`: `pqcli.install()` troca `saltfines.chemistry.phreeqc._run`, `available`, `require` e `_provenance` por versões que chamam o CLI. Nenhum arquivo do pacote, da bateria ou de resultados armazenados foi editado.

## 6. Como reproduzir

```
export OMP_NUM_THREADS=1
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V01_ancoras
/home/labmec/Documentos/venv-firedrake/bin/python gera_pqi.py        # pqi/ + checagem ASCII
/home/labmec/Documentos/venv-firedrake/bin/python roda_phreeqc.py    # ~1 s
/home/labmec/Documentos/venv-firedrake/bin/python roda_saltfines.py  # ~25 s (autoteste do harness)
/home/labmec/Documentos/venv-firedrake/bin/python compara.py         # métricas, conjuntos, figuras, tabela abaixo
cd .. && /home/labmec/Documentos/venv-firedrake/bin/python -m comum.vcomum   # autoteste do módulo comum
```

## 7. Resultados

### 7.1 Ferramenta: tabela do pacote contra o CLI 3.8.6

A diferença relativa máxima sobre os 71 pontos é 5,1·10⁻⁵ (c_g aparente em m = 7); densidade 1,2·10⁻⁶, a_w 4,8·10⁻⁸, CO₂ 1,2·10⁻⁵, ω de cristal 1,2·10⁻⁶ (`resultados/cli_vs_json.csv`). A saturação sai em 6,317914 mol/kgw (alvo 6,31791) e, com CO₂, em 6,191063 (alvo 6,1911). As correções da auditoria calculadas com as duas tabelas diferem em 3,7·10⁻⁵.

O pH não satisfaz o critério absoluto em todo o caminho. A diferença |pH_CLI − pH_JSON| cresce quase linearmente com a molalidade: 7,5·10⁻⁴ na salmoura do aquífero, 3,6·10⁻³ na saturação e 4,15·10⁻³ em m = 7 (1,77·10⁻³ em valor relativo). As outras colunas da mesma linha do PHREEQC (CO₂, volume) concordam a 10⁻⁵, o que sugere uma diferença no cálculo do pH (coeficiente de atividade do H⁺) entre o gerador da tabela e o CLI 3.8.6. Essa atribuição é hipótese, não foi demonstrada: a proveniência da tabela registra versões "desconhecida" e só existe uma versão de `pitzer.dat` nesta máquina para testá-la. A diferença já é 1,2·10⁻⁴ em m = 0 e passa por um mínimo perto de m = 1,1 (fig. 1b); mesmo restrita a m ≤ m_sat, o máximo é 3,6·10⁻³ e o critério é violado para m > 4,35. O pH não entra em nenhuma equação do saltfines (aparece só na tabela e em `UnitAudit.to_dict`) nem em nenhum mapeamento dos testes V02–V12.

A diferença relativa de c_g aparente dá um degrau perto de m = 1,4 (de ≈ 1·10⁻⁶ para ≈ 3·10⁻⁵ em fig. 1a). A origem está na tabela versionada: um ajuste polinomial de grau 5 em 0,8 ≤ m ≤ 2,4 deixa resíduo rms de 7,6·10⁻¹⁰ para a série do CLI e de 1,7·10⁻⁷ para a série da tabela, e a diferença (tabela − CLI) passa de −4,8·10⁻⁸ em m = 1,3 para −1,09·10⁻⁶ em m = 1,4 (`suavidade_c_g_ap_CLI_vs_JSON` no veredito). A densidade e a_w não têm degrau. O efeito é menor que o critério (máximo de 5,1·10⁻⁵ em todo o caminho) e não foi investigado mais.

![CLI x JSON](figuras/fig1_cli_vs_json.png)

### 7.2 Ponte com a bateria (60 °C, 150 bar = 148,04 atm, 2 m)

Com os próprios `.pqi` da bateria rerodados (só a linha `DATABASE` trocada), o CO₂ dissolvido fica +0,518 % acima do CSV da bateria (0,82845 contra 0,82418), dentro da faixa [+0,3 %; +0,7 %] do viés de banco. y_H2O (−0,010 %), a_w com CO₂ (−0,010 %), a_w sem CO₂ (0), m_sat sem CO₂ (0) e com CO₂ (−0,0096 %) ficam abaixo de 0,1 % (`resultados/ponte_bateria.csv`; o CSV da bateria tem cinco algarismos significativos). As entradas de ponte de M3, que montam o equilíbrio de outra forma, dão +1,27 % (fase de CO₂ puro por `EQUILIBRIUM_PHASES`) e +0,41 % (`GAS_PHASE` em uma etapa); são registradas, não avaliadas.

### 7.3 Razões declarado/físico e bandas

![razões](figuras/fig3_razoes_bandas.png)

| Constante | Declarado (S0) | Físico central | Razão | Banda da razão |
|---|---|---|---|---|
| c_s (cristal, sem CO₂) | 0,26 | 0,148661 | 1,749 | 1,742–1,804 |
| c_s (cristal, com CO₂) | 0,26 | 0,144104 | 1,804 | — |
| ω₀ (cristal) | 0,13 | 0,065135 | 1,996 | 1,996–2,051 |
| c_g aparente | 0,16 | 0,026302 | 6,083 | 5,93–12,2 |
| c_g volume de gás | 0,16 | 0,048649 | 3,289 | 3,15–7,02 |
| c_w volume | 0,08 | 0,0015588 | 51,32 | 47,8–63,8 |
| c_w massa | 0,08 | 0,0023222 | 34,45 | 34,1–42,4 |
| c_e calcita, Ca absoluto | 0,015 | 0,0013466 | 11,14 | 8,61–16,5 |
| c_e dolomita, Ca absoluto | 0,015 | 0,0012484 | 12,02 | 8,16–18,8 |
| c_e calcita, ΔCa | 0,015 | 0,0011720 | 12,80 | 8,75–12,8 |
| c_e dolomita, ΔCa | 0,015 | 0,0010905 | 13,75 | 8,29–13,8 |

(`resultados/razoes.csv`, `bandas.csv`.) Todas as razões de valor único reproduzem o valor esperado da matriz dentro de 0,5 %. A razão de c_e da dolomita com Ca absoluto, 12,016, fica 0,13 % acima do limite superior da faixa 8–12 da matriz; o critério foi aplicado sem arredondamento e a constante é classificada como erro de calibração (classe C), como a matriz prescreve.

Piso de tolerância para V05–V12 (`resultados/bandas.csv`; a banda é [mín, máx] e o central é o valor de S1/S2):

| Constante | Desvio até o mín. | Desvio até o máx. | **Largura total (piso)** | Meia largura (informação) |
|---|---|---|---|---|
| c_s | −3,07 % | +0,37 % | **3,44 %** | 1,72 % |
| ω₀ | −2,70 % | 0 | **2,70 %** | 1,35 % |
| c_g aparente | −50,3 % | +2,55 % | **52,9 %** | 26,4 % |
| c_g gás | −53,2 % | +4,54 % | **57,7 %** | 28,9 % |
| c_w volume | −19,5 % | +7,43 % | **26,9 %** | 13,5 % |
| c_w massa | −18,7 % | +0,94 % | **19,7 %** | 9,83 % |
| c_e calcita, Ca absoluto | −32,6 % | +29,4 % | **62,0 %** | 31,0 % |
| c_e dolomita, Ca absoluto | −36,2 % | +47,2 % | **83,4 %** | 41,7 % |
| c_e calcita, ΔCa | −0,15 % | +46,2 % | **46,4 %** | 23,2 % |
| c_e dolomita, ΔCa | −0,15 % | +65,9 % | **66,1 %** | 33,0 % |

O central fica na borda da banda para várias constantes (ω₀, c_e por ΔCa), por isso a meia largura subestimaria o desvio unilateral até duas vezes. Com a largura total, a variação de c_s causada pelo CO₂ (3,07 %, `variacao_c_s_com_CO2`) fica dentro do piso de c_s (3,44 %). As bandas de c_g e c_w são dominadas pela posição no caminho de evaporação, não pelo banco nem pela pressão.

### 7.4 Caminho de evaporação, início da halita e refino

![caminho](figuras/fig2_caminho_evaporacao.png)

Entre a salmoura do aquífero e a saturação em halita, c_g aparente cai 50,2 % (0,02630 → 0,01310), c_g em volume de gás cai 50,2 % (0,04865 → 0,02424) e c_w cai 18,3 % (0,001559 → 0,001273); c_s cai 3,1 % quando a salmoura está saturada em CO₂ (`resultados/caminho_evaporacao.csv`, veredito). O fechamento y_H2O ∝ a_w, usado para tabelar c_w ao longo do caminho, difere dos pontos diretos de `GAS_PHASE` em +0,32 % (m₀) e +0,88 % (saturação).

O início da halita é estimado na grade por extrapolação de SI(halita) em log₁₀ m a partir dos dois últimos pontos insaturados (mesma interpolação de `brine._si_halite`) e comparado com o valor exato do primeiro passo saturado. De Δm = 0,1 para 0,025 mol/kgw, f*_V e f*_W mudam no máximo 2,5·10⁻⁵ (sem CO₂) e 1,2·10⁻⁵ (com CO₂), abaixo de 1·10⁻⁴ (`resultados/fstar_refino.csv`). Os valores exatos não dependem do passo (diferença ≤ 5·10⁻¹⁰).

![refino](figuras/fig4_fstar_refino.png)

f*_V declarado (1 − 0,13/0,26 = 0,500) contra físico 0,5619 (volume de salmoura) e 0,5953/0,5870 (massa de água, sem/com CO₂): registrado. A diferença declarado/físico em volume é de calibração (S1 a elimina por construção); a diferença entre volume e massa de água é estrutural, porque o saltfines evapora volume de salmoura.

### 7.5 Conjuntos de parâmetros

`resultados/conjuntos.json` (lido por `vcomum.conjuntos()` e `vcomum.params_conjunto()`):

| Conjunto | Overrides de `Params` | Status |
|---|---|---|
| S0 | nenhum (c_s 0,26; ω₀ 0,13; c_g 0,16; c_w 0,08; c_e 0,015; γ 0,042) | ativo |
| S1 | c_s 0,148661177; ω₀ 0,065134056; c_g 0,026302484 (`cases.calibrated_case()`) | ativo |
| S1co2 | c_s 0,144104366; ω₀ 0,063421387; c_g 0,026302484 | ativo |
| S1g | como S1, c_g 0,048649228 | ativo |
| S2 | S1 + c_w 0,001558792 | ativo |
| S3 | S2 + c_e 0,001171992 (ΔCa, calcita, SI −1; subseção 4.1) + gamma_diss 0,042 (mantido) | ativo: leitura de γ_diss confirmada pelo autor (09/10/2026); incerteza restante só na base de c_e (banda [0,0011632; 0,0015548], subseção 4.1) |
| S3A | S2 + c_e 0,001171992 + gamma_diss 1,0 (antiga S3, leitura A) | sensibilidade rotulada: correspondência direta com a coluna C2 de calcita pura do PHREEQC, mas não é o modelo pretendido; `params_conjunto("S3A")` recusa sem `experimental_ok=True`; não define φ_max_ratio (a correspondência com C2 exige φ_max_ratio = 1 + n_vol, declarado pelo teste) |

S3 e S3A diferem só em γ_diss (verificado em `vcomum._autoteste`); as chaves de `overrides` são as mesmas de antes (c_s, omega_0, c_g, c_w, c_e, gamma_diss), de modo que os chamadores existentes de `vcomum.conjuntos()` seguem funcionando. Atenção: um teste que antes lia `conjuntos("S3")` esperando γ = 1 (leitura A) passa a receber γ = 0,042 e deve ler S3A (ver seção 10, item 8).

Convenção de S1g (`conjuntos.json`, S1g, chave `convencao`): V_m,CO2 = GAS_VM/(1 − y), isto é, todo o volume do gás é atribuído ao CO₂. Se o volume da água no gás for descontado, V_m,CO2 = (GAS_VM − y·V_w)/(1 − y), c_g,gás = 0,048573 (−0,16 %); a diferença está dentro da banda e não altera S1g. S1g não altera c_w e herda c_w = 0,08 de S0; como a identidade do flash conta como CO₂ só S_g(1 − w_g) com w_g = c_w, a conservação de CO₂ que motiva S1g só fica completa se c_w também for físico (S2). Um teste que use S1g deve declarar o c_w usado.

Desvio máximo contra os valores arredondados da tabela da matriz: 3,1·10⁻³ (S1g; ver seção 9, item 3); os demais ≤ 1,3·10⁻⁴.

## 8. Veredito

Tabela gerada de `resultados/veredito.json` por `compara.py` (`vcomum.tabela_veredito_md`). "registrado" = métrica sem critério de aprovação. Nas linhas de razão, a classe C indica a natureza da discrepância entre o valor declarado (S0) e o físico; a coluna "Passou" refere-se ao critério da matriz (reproduzir a razão esperada).

<!-- VEREDITO:INICIO -->
| Métrica | Valor | Referência | Critério | Passou | Classe | Nota |
|---|---|---|---|---|---|---|
| `rel_JSON` | 5.064e-05 | 0 | <= 1e-4 | sim | none [ferramenta] | pior campo c_g_ap em m = 7.0; rho 1.2e-06, a_w 4.8e-08, m_CO2 1.2e-05, c_g_ap 5.1e-05, omega_cr 1.2e-06 (71 pontos, pitzer.dat) |
| `dpH_max_caminho` | 0.0041542 | 0 | registrado (informativo, sem criterio de aprovacao); criterio anterior: <= 2e-3 (absoluto) | registrado | none [ferramenta] | maximo em m = 7.0; cresce linearmente com m; relativo max 1.77e-03. Diferenca de FERRAMENTA (grupo ferramenta da matriz 2.7), fora das classes D/M/C/E; excede o criterio de 2e-3. Causa nao identificada; hipotese: versao do gerador/banco da tabela versionada x CLI 3.8.6 (so ha um pitzer.dat nesta maquina, a hipotese nao foi testada); o pH nao entra em nenhuma equacao do saltfines nem em mapeamento de V02-V12 Decisao do autor D1 (13/10/2026): grandeza informativa, sem criterio de aprovacao (era reprovada contra 0.002); D1: o pH nao entra em nenhuma equacao do saltfines; densidade, a_w, CO2, omega e m_sat concordam a 1e-5 (V01 LEIAME, secao 8). O V01 deixa de interromper a escada. |
| `dpH_aquifero` | 7.451e-04 | 0 | <= 2e-3 (absoluto) | sim | none [ferramenta] | m0 = 2.5568 (interpolado nas duas tabelas); na saturacao dpH = 3.58e-03 |
| `suavidade_c_g_ap_CLI_vs_JSON` | -1.043e-06 | - | registrado | registrado | none [ferramenta] | degrau de c_g_ap (JSON - CLI) entre m = 1.3 e 1.4: -4.82e-08 -> -1.09e-06. Residuo rms de ajuste de grau 5 em 0.8 <= m <= 2.4: CLI 7.6e-10, JSON 1.7e-07; a serie do CLI e suave, a irregularidade (degrau ~1e-6 absoluto, ~3e-5 relativo) esta na tabela versionada; nao afeta rel_JSON (max 5.1e-5) |
| `e_msat` | 6.865e-07 | 6.3179 | <= 1e-4 | sim | none [ferramenta] | m_sat CLI = 6.317914 (Halite 0 10, sem CO2) |
| `e_msat_co2` | 6.053e-06 | 6.1911 | <= 1e-4 | sim | none [ferramenta] | m_sat CLI com CO2 = 6.191063 |
| `ponte_m_CO2` | 0.0051809 | [0.003, 0.007] | em [+0.3 %, +0.7 %] | sim | none | A1 caso 16 (60 C, 150 bar, 2 m) rerodado x CSV da bateria; vies sistematico de banco |
| `ponte_y_H2O` | -1.012e-04 | 0 | |.| <= 0.1 % | sim | none | local 0.0069194 x bateria 0.0069201 |
| `ponte_a_w` | -9.857e-05 | 0 | |.| <= 0.1 % | sim | none | local 0.91298 x bateria 0.91307 |
| `ponte_a_w_sem_CO2` | 0 | 0 | |.| <= 0.1 % | sim | none | local 0.93063 x bateria 0.93063 |
| `ponte_m_sat` | 0 | 0 | |.| <= 0.1 % | sim | none | local 6.3954 x bateria 6.3954 |
| `ponte_m_sat_co2` | -9.561e-05 | 0 | |.| <= 0.1 % | sim | none | local 6.2746 x bateria 6.2752 |
| `ponte_m3_01` | 0.012668 | - | registrado | registrado | none | m_CO2 EQUILIBRIUM_PHASES (m3_01 ponte): entrada diferente da A1 (ponte M3), contra a A1 da bateria |
| `ponte_m3_03` | 0.0041193 | - | registrado | registrado | none | m_CO2 GAS_PHASE 1 etapa (m3_03 ponte): entrada diferente da A1 (ponte M3), contra a A1 da bateria |
| `razao_c_s` | 1.7489 | 1.749 | |r/1.749 - 1| <= 0.5 % | sim | C | cristal, salmoura sem CO2; banda da razao [1.742, 1.804]; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_c_s_com_CO2` | 1.8042 | 1.804 | |r/1.804 - 1| <= 0.5 % | sim | C | cristal, halita + CO2 em equilibrio; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_omega_0` | 1.9959 | 1.996 | |r/1.996 - 1| <= 0.5 % | sim | C | cristal, salmoura seca; banda da razao [1.996, 2.051]; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_c_g_aparente` | 6.0831 | 6.08 | |r/6.08 - 1| <= 0.5 % | sim | C | inchamento da salmoura; banda da razao [5.932, 12.24]; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_c_g_gas` | 3.2888 | 3.28 | |r/3.28 - 1| <= 0.5 % | sim | C | volume de gas (conserva massa de CO2); banda da razao [3.146, 7.021]; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_c_w_volume` | 51.322 | 51.3 | |r/51.3 - 1| <= 0.5 % | sim | C | y V_w/V_m; banda da razao [47.77, 63.76]; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_c_w_massa` | 34.451 | 34.4 | |r/34.4 - 1| <= 0.5 % | sim | C | fracao massica de agua no gas; banda da razao [34.13, 42.38]; classe C = natureza da discrepancia declarado (S0) x fisico, corrigida nos conjuntos S1/S2 |
| `razao_c_e_calcita_abs` | 11.14 | [8, 12] | em [8, 12] (aquifero, 2 bancos x 2 pressoes) | sim | C | razoes por variante [11.14, 11.154, 8.606, 8.618]; na saturacao a razao sobe para 16.5 |
| `razao_c_e_dolomita_abs` | 12.016 | [8, 12] | em [8, 12] (aquifero, 2 bancos x 2 pressoes) | **não** | C | razoes por variante [12.016, 12.031, 8.161, 8.175]; na saturacao a razao sobe para 18.8 |
| `razao_c_e_dCa_calcita` | 12.799 | - | registrado | registrado | C | c_e por Delta Ca = 1.1720e-03 (SI -1); banda 1.1702e-03-1.7136e-03 |
| `razao_c_e_dCa_dolomita` | 13.755 | - | registrado | registrado | C | c_e por Delta Ca (dolomita) = 1.0905e-03 |
| `S3_c_e_fisico` | 0.001172 | 0.015 | registrado | registrado | C | c_e = (Ca_eq - Ca_form) V_cal/V_b = (0.039770 - 0.005156) x 36.9 / 1089.84 (Ca aberto, CO2(g) fixo; V_b = SOLN_VOL/kgw da salmoura em equilibrio, CO2 + Ca; formacao calcita SI -1; pitzer.dat, 150 atm); razao declarado/fisico 12.80; gamma_diss = 0.042 mantido (leitura do autor, DECISAO_AUTOR_gamma_diss.md); base escolhida porque no saltfines o liquido S_l*phi inclui o CO2 dissolvido (omega = omega_0 (1 - c_g) no bifasico, M4) |
| `S3_c_e_banda` | [0.0011632, 0.0015548] | 0.001172 | registrado | registrado | C | banda de incerteza de c_e (alternativas isoladas do central; desvios -0.75 % / +32.66 %, largura total 33.4 %); por eixo: base de volume +0.00 / +2.85 % (v_eq, v_bCO2, v_b0, v_form); aberto x fechado -0.75 / +2.07 % (Ca fechado da coluna V06 menos Ca_form, hibrido); SI da formacao +0.00 / +12.23 %; banco e pressao -0.15 / +32.66 %. Outras definicoes (sem subtrair Ca_form), dentro da banda: absoluto_aberto_v_eq 0.0013466 (+14.9 %); absoluto_fechado_v_b0 0.0013758 (+17.4 %) |
| `S3_fator_desagregacao_1_sobre_gamma` | 23.81 | 1 | registrado | registrado | E | hipotese de modelo (Wang et al. 2022) fora do alcance do PHREEQC, que so fixa o volume de mineral dissolvido: poro criado por volume de salmoura c_eq/gamma = 0.02790 contra mineral dissolvido c_eq = 0.0011720 (fator 1/gamma = 23.81; volume nao dissolvido, origem dos finos, 0.02673); em S0 (c_e = 0.015) o poro criado seria 0.3571; em S3A (gamma = 1) o fator vale 1. Reportar como hipotese estrutural, nao como erro de calibracao |
| `S3_vf_v_RH_previsto` | 0.35819 | - | registrado | registrado | none | ALGEBRICO (sem simulacao): v_f/v = dc/(n + dc), dc = c_e (c_inlet = c_g), n = gamma D_max/phi0 = 0.0021 (D_max = (1.05 - 1) 0.30 = 0.015); extremos da banda de c_e: 0.3565 / 0.4254; sem acoplamento C-phi (V06 achado 1). Referencia para V06/V12, nao e correspondencia com o PHREEQC (a coluna C2 usa 5 % vol de calcita) |
| `banda_c_s` | [0.1441, 0.14921] | 0.14866 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 3.44 % (desvios do central: -3.07 % / +0.37 %; meia largura 1.72 %, so informativa); banco x pressao x {sem, com CO2}; posicao: saturacao (definicao) |
| `banda_omega_0` | [0.063378, 0.065135] | 0.065135 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 2.70 % (desvios do central: -2.70 % / +0.00 %; meia largura 1.35 %, so informativa); banco x pressao x {salmoura seca, saturada em CO2}; posicao: aquifero (definicao) |
| `banda_c_g_aparente` | [0.01307, 0.026972] | 0.026302 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 52.85 % (desvios do central: -50.31 % / +2.55 %; meia largura 26.43 %, so informativa); banco x pressao x {aquifero, saturacao} |
| `banda_c_g_gas` | [0.022789, 0.050856] | 0.048649 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 57.69 % (desvios do central: -53.16 % / +4.54 %; meia largura 28.85 %, so informativa); banco x pressao x {aquifero, saturacao} x {PR, PR-6%} + {V_m do CO2 puro seco} |
| `banda_c_w_volume` | [0.0012547, 0.0016746] | 0.0015588 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 26.94 % (desvios do central: -19.51 % / +7.43 %; meia largura 13.47 %, so informativa); banco x pressao x {aquifero, saturacao} x {PR, PR-6%} |
| `banda_c_w_massa` | [0.0018876, 0.0023441] | 0.0023222 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 19.66 % (desvios do central: -18.71 % / +0.94 %; meia largura 9.83 %, so informativa); banco x pressao x {aquifero, saturacao} |
| `banda_c_e_calcita_abs` | [9.075e-04, 0.0017429] | 0.0013466 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 62.04 % (desvios do central: -32.60 % / +29.43 %; meia largura 31.02 %, so informativa); banco x pressao x {aquifero, saturacao} |
| `banda_c_e_dolomita_abs` | [7.962e-04, 0.001838] | 0.0012484 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 83.45 % (desvios do central: -36.22 % / +47.23 %; meia largura 41.73 %, so informativa); banco x pressao x {aquifero, saturacao} |
| `banda_c_e_dCa_calcita` | [0.0011702, 0.0017136] | 0.001172 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 46.36 % (desvios do central: -0.15 % / +46.21 %; meia largura 23.18 %, so informativa); banco x pressao x {SI(CO2) de formacao -1, -2, -3.5}; posicao: aquifero |
| `banda_c_e_dCa_dolomita` | [0.0010889, 0.0018095] | 0.0010905 | registrado | registrado | none | piso de tolerancia de V05-V12 = largura total relativa 66.08 % (desvios do central: -0.15 % / +65.93 %; meia largura 33.04 %, so informativa); banco x pressao x {SI(CO2) de formacao -1, -2, -3.5}; posicao: aquifero |
| `f_star_V` | 0.56186 | 0.5 | registrado | registrado | C | declarado 0.500 x fisico 0.5619; com CO2 0.5599; S1 reproduz o fisico por construcao |
| `f_star_W` | 0.59531 | 0.5 | registrado | registrado | E | base de massa de agua: 0.5953 (com CO2 0.5870); o saltfines evapora volume de salmoura, nao massa de agua (estrutural) |
| `refino_f_V_grade_seco` | 2.425e-05 | 0 | < 1e-4 (dm 0.1 -> 0.025) | sim | D | 0.561885 -> 0.561861; exato 0.561860 |
| `refino_f_W_grade_seco` | 2.518e-05 | 0 | < 1e-4 (dm 0.1 -> 0.025) | sim | D | 0.595336 -> 0.595311; exato 0.595309 |
| `refino_f_V_grade_com_co2` | 1.217e-05 | 0 | < 1e-4 (dm 0.1 -> 0.025) | sim | D | 0.559910 -> 0.559898; exato 0.559897 |
| `refino_f_W_grade_com_co2` | 1.222e-05 | 0 | < 1e-4 (dm 0.1 -> 0.025) | sim | D | 0.587031 -> 0.587018; exato 0.587018 |
| `variacao_c_g_caminho` | 0.50194 | - | registrado | registrado | E | c_g aparente 0.02630 (aquifero) -> 0.01310 (saturacao); base gas 0.04865 -> 0.02424 (50.2 %) |
| `variacao_c_w_caminho` | 0.18311 | - | registrado | registrado | E | c_w 0.001559 -> 0.001273; y ~ a_w nos pontos diretos: desvio +0.32 % (m0), +0.88 % (sat) |
| `variacao_c_s_com_CO2` | 0.030654 | - | registrado | registrado | E | c_s 0.14866 (sem CO2) -> 0.14410 (com CO2) |
| `conjuntos_vs_matriz` | 0.0030896 | 0 | <= 0.5 % | sim | none | S1 9.4e-05; S1co2 3.9e-05; S1g 3.1e-03; S2 1.3e-04 |
| `auditoria_cli_vs_versionada` | 3.698e-05 | 0 | <= 1e-4 | sim | none | unit_audit().corrections() com a tabela versionada x com a tabela CLI 3.8.6 |
| `flash_identity` | 2.220e-16 | 0 | registrado | registrado | none | verificacao_numerica/facts.json, kinetic.flash_identity_err (resultado armazenado) |
| `selftest_harness` | 0 | 0 | codigo de saida 0 | sim | none | 5 assercoes, 24.4 s |
<!-- VEREDITO:FIM -->

**Leitura.** Todos os critérios de ferramenta que envolvem grandezas usadas pelo saltfines (densidade, a_w, CO₂ dissolvido, c_g, ω, m_sat) passam com folga, assim como a ponte, o refino do caminho e as razões de valor único. Das duas diferenças que excediam o critério literal, uma é a do pH, hoje informativa (decisão D1 do autor, 13/10/2026), e a outra é a razão de c_e da dolomita:

1. `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³), **grandeza informativa, sem critério de aprovação** (decisão D1 do autor, 13/10/2026; ver a Escada abaixo). A diferença não é de unidade nem de base (bar × atm, massa × volume e salmoura com × sem CO₂ estão verificados pelas demais métricas a 10⁻⁵); é uma diferença restrita ao pH, de causa não identificada (hipótese: versão do gerador da tabela, não testada), e o pH não é usado por nenhuma equação ou mapeamento posterior. O valor medido e o critério de 2·10⁻³ ficam registrados na linha; o que muda com D1 é que a linha deixa de ser um critério de aprovação (`passou = null`), pelo que o V01 deixa de aparecer com reprovação de ferramenta.
2. `razao_c_e_dolomita_abs` (12,016 fora de [8, 12] por 0,13 %): classe C, sem efeito de interrupção.

**Escada (regra 2.7, leitura revista pelas decisões do autor de 13/10/2026; `00_mapas/DECISAO_AUTOR_escada.md`, matriz seção 9).** Decisão D1: o pH passa a **grandeza informativa**. `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³) fica registrado, sem critério de aprovação, porque o pH não entra em nenhuma equação do saltfines; densidade, a_w, CO₂ dissolvido, ω e m_sat concordam a 10⁻⁵. **O V01 deixa de interromper a escada.** A reclassificação é feita por `comum/aplica_decisoes.py` (chamado por `vcomum.veredito`, de modo que `compara.py` a reproduz); o valor, a referência e o critério numérico não mudaram, e o `passou` anterior (`false`) fica no campo `decisao` do `veredito.json`. Uma única reprovação restante, de classe C (`razao_c_e_dolomita_abs`), não aciona a regra.

## 9. Desvios em relação à especificação

1. **dpH.** A matriz não diz onde avaliar dpH. Avaliou-se o máximo sobre os 71 pontos (mesmo domínio de rel_JSON), critério de aprovação, e o valor na salmoura do aquífero (7,5·10⁻⁴, aprovado), como informação. O limite 2·10⁻³ parece ter sido tirado do valor de M3, 1,8·10⁻³, que é relativo; o critério absoluto foi mantido.
2. **V_hal.** A matriz escreve 26,9935 cm³/mol; o pacote usa 58,4428/2,165 = 26,99436 (diferença de 3·10⁻⁵). Usou-se o valor do pacote.
3. **c_g em volume de gás.** M3 calculou n_CO2 com a molalidade, sem multiplicar pela massa de água que resta depois que parte dela evapora para o gás (TOT("water") = 0,99698); daí 0,0488 em M3 contra 0,048649 aqui (−0,31 %). S1g usa o valor corrigido.
4. **Caminho de evaporação.** O refino pedido é em passo de molalidade (0,1 → 0,025 mol/kgw); "101 passos" uniformes em água retirada não têm passo de molalidade constante. Foram gerados os três caminhos; o refino usa as duas grades uniformes em m, e o de 101 passos entra na figura 4. Os caminhos vão além de m_sat, para incluir passos saturados (a grade de 0,1 termina em m = 6,5568, a de 0,025 em 6,5818; só o caminho de 101 passos chega a m nominal 6,6); só `pitzer.dat` a 150 atm.
5. **Estimador de f\*.** Com halita em equilíbrio, f* calculado no primeiro passo saturado é exato e independe do passo. Para que o refino meça algo, f* foi também estimado pela grade (extrapolação de SI em log m); o critério de 1·10⁻⁴ foi aplicado a esse estimador.
6. **Tolerância das razões.** A matriz dá valores esperados sem tolerância. Adotou-se 0,5 % para os valores únicos (arredondamento a 3–4 algarismos e diferenças de base de M3 de até 0,3 %), fixada antes da execução; a faixa 8–12 de c_e foi aplicada sem tolerância.
7. **c_w ao longo do caminho.** Tabelado com y = y_água pura·a_w(m) e V_m interpolado entre os três pontos diretos de `GAS_PHASE`, conferido nesses pontos (desvio ≤ 0,9 %).
8. **Ponte.** As métricas com critério usam os `.pqi` A1/A2 da bateria rerodados com só a linha `DATABASE` trocada, o que isola o efeito do banco. As entradas de ponte de M3 montam o equilíbrio de outra forma e são apenas registradas.
9. **Auditoria com o backend CLI.** `unit_audit()` lê uma tabela e não chama o PHREEQC; o backend CLI foi usado para regenerar a tabela (`roda_phreeqc.py`) e a auditoria foi refeita com `unit_audit(brine=tabela_CLI)`.
10. **Dimensões das bandas.** Cada banda usa só as dimensões fisicamente aplicáveis (seção 4); por exemplo, c_s é sempre avaliado na saturação e ω₀ no aquífero.
11. **`vcomum.veredito`.** A matriz diz "acrescenta"; o módulo substitui a linha de mesma métrica (e mesmo conjunto), para que reexecuções não dupliquem o veredito. Campos opcionais `criterio` e `conjunto` foram acrescentados.

12. **Piso de tolerância (revisão r2).** A matriz diz que a largura da banda vira a tolerância mínima. A primeira versão gravou a meia largura relativa ao central, sem declarar a troca. Corrigido: grava-se a largura total (seção 4, seção 7.3, notas `banda_*`); a meia largura e o maior desvio unilateral ficam como informação. Escolheu-se a largura total (letra da matriz) em vez do maior desvio unilateral porque, com o central dentro da banda, ela é maior ou igual a ele.
13. **Convenção de V_m,CO2 em c_g,gás (revisão r2).** Declarada em `conjuntos.json` (S1g), seção 7.5.
14. **Entradas de M3.** A matriz manda reaproveitar `m3_02`, `m3_04` e `m3_05`; o conteúdo delas foi refeito nos `.pqi` novos (`gera_pqi.py`), sem perda. Só `m3_01` e `m3_03` entram como cópias, na ponte.
15. **Rótulo da diferença de ferramenta (revisão r2; revisada em 13/10/2026).** A classe de `dpH_max_caminho` continua `none` (as classes D/M/C/E não cobrem ferramenta); o veredito traz o campo `grupo = "ferramenta"` (e a tabela mostra `none [ferramenta]`). Na r2 a matriz 2.7 tratava a falha desse grupo como interrupção da escada; pela decisão D1 do autor (13/10/2026) a linha é informativa e não interrompe nada.

16. **S3 e S3A (revisão 3).** A matriz (S3 = ΔCa e γ = 1, experimental) foi substituída pela decisão do autor de 09/10/2026: S3 = S2 + c_e físico com γ_diss = 0,042 mantido; a antiga S3 vira S3A. A escolha da base de c_e e a banda estão na subseção 4.1. A matriz (`MATRIZ_VALIDACAO.md`, linha de S3 da tabela de conjuntos) não foi editada e fica desatualizada neste ponto.

## 10. Achados para o autor do modelo

1. A tabela `brine_50C_150bar_pitzer.json` registra versões "desconhecida" para IPhreeqc e phreeqpython; o pH dela difere do CLI 3.8.6 em até 4,2·10⁻³ (crescendo com m), enquanto CO₂, volume e a_w concordam a ≤ 5·10⁻⁵. Convém regenerar a tabela com versão registrada ou declarar o pH como informativo. A tabela também tem uma irregularidade em c_g aparente perto de m = 1,4 (seção 7.1).
2. As constantes declaradas (S0) estão fora da física do PHREEQC por fatores de 1,75 (c_s), 2,00 (ω₀), 6,08 ou 3,29 (c_g, aparente ou gás), 51 ou 34 (c_w, volume ou massa) e 11–14 (c_e). Todas são discrepâncias de calibração (classe C).
3. c_g tem duas funções que uma constante não satisfaz: o inchamento da salmoura pede 0,0263 e a conservação da massa de CO₂ entre fases pede 0,0486.
4. Os fechamentos constantes variam ao longo da evaporação: c_g −50 %, c_w −18 % entre o aquífero e a saturação; c_s −3,1 % com CO₂. Esse erro não é removível por calibração de uma constante.
5. c_e físico deve ser o excesso sobre a salmoura de formação (ΔCa): 0,001172 (calcita, formação com pCO₂ = 0,1 atm), 13 % abaixo do Ca absoluto (0,001347). Como a calcita fica em contato nos dois estágios, Ca_eq a 150 atm não depende do pCO₂ de formação (0,039770 nos três casos); só Ca_form muda, e com ele ΔCa (0,001172 a 0,001315 entre SI −1 e −3,5).
6. O início da halita em volume de salmoura (f*_V = 0,5619) difere do início em massa de água (0,5953; 0,5870 com CO₂): efeito estrutural da evaporação por volume.
7. O fechamento y_H2O ∝ a_w da bateria vale a 0,3 % na salmoura do aquífero e a 0,9 % na saturação, nesta temperatura.
8. **S3 sob a leitura do autor (revisão 3).** c_e físico = 0,0011720 (volume de mineral dissolvido por volume de salmoura, 12,8× abaixo do declarado), com banda de 33,4 % (subseção 4.1), dominada pelo banco (`phreeqc.dat`) e pelo SI da formação, não pela base de volume (2,85 %) nem por aberto × fechado (−0,75 % a +2,07 %). O fator de desagregação 1/γ = 23,8 (poro criado 0,0279 por volume de salmoura contra 0,00117 de mineral dissolvido) é hipótese de modelo, classe E. **Para os testes que usam conjuntos:** V12 lê `conjuntos("S3")` e o rotula como leitura A experimental (`so_ceA` = c_e + γ de S3); com a nova definição, S3 tem γ = 0,042 e `so_ceA` coincide com `so_ce`. A leitura A passa a ser S3A. V08 lê só o c_e de S3, que não mudou numericamente.

## 11. Limitações

- V_m do gás vem da Peng-Robinson do PHREEQC; a incerteza de ~6 % contra Span-Wagner (CoolProp ausente) entra só como dimensão de banda (PR − 6 %), não como medida.
- `phreeqc.dat` é sensibilidade; ele não reproduz a tabela versionada de CO₂ (M3) e dá c_e 30–47 % maior.
- Os CSVs da bateria têm cinco algarismos significativos; desvios de ponte abaixo de ~1·10⁻⁴ não são resolvidos.
- Só calcita e dolomita puras; siderita e minerais acessórios não foram incluídos. A leitura de γ_diss de S3 está fixada pelo autor; a base de c_e permanece com a banda da subseção 4.1. A variante fechada dessa banda é um híbrido (Ca fechado de V06 menos Ca_form de V01). O fator 1/γ não é testável com o PHREEQC.
- Nenhuma simulação do saltfines foi feita: este teste valida ferramentas, unidades e calibração, não a dinâmica.

## 12. Arquivos

`gera_pqi.py`, `roda_phreeqc.py`, `roda_saltfines.py`, `compara.py`; `pqi/`; `resultados/` (`veredito.json`, `conjuntos.json`, `mapa_unidades.json`, `ancoras.json`, `cli_vs_json.csv`, `ponte_bateria.csv`, `razoes.csv`, `bandas.csv`, `caminho_evaporacao.csv`, `fstar_refino.csv`, `ce_fisico.json`, `phreeqc_*.json/csv`, `tabela_cli386_*.json`, `saltfines_lado.json`, `selftest_harness.json`, `checagem_pqi.json`, `auditoria_r1.md`, `saida_phreeqc/`); `figuras/fig1–fig4`. Módulo comum: `../comum/vcomum.py` (API documentada no docstring; autoteste `python -m comum.vcomum`).

## 13. Histórico de revisão

### Rodada 2 (após a auditoria r1, `resultados/auditoria_r1.md`)

Reexecução: apenas `compara.py` (1 s); as saídas do PHREEQC e do harness não mudaram. Todas as métricas com critério mantêm os valores da rodada 1; só mudaram o escalar do piso de tolerância, os campos de informação e as notas.

**Ponto material (aceito).** O piso de tolerância de V05–V12 estava gravado como meia largura relativa. O auditor mostrou que as bandas são assimétricas em torno do central e que o piso gravado (c_s 1,72 %) era menor que a variação de c_s com CO₂ medida no próprio V01 (3,07 %). Correção: `mapa_unidades.json[piso_tolerancia_V05_V12]` passa a conter a largura total relativa (tabela da seção 7.3: c_s 3,44 %, ω₀ 2,70 %, c_g 52,9 % e 57,7 %, c_w 26,9 % e 19,7 %, c_e por ΔCa 46,4 % e 66,1 %). Ficam como informação, em `piso_tolerancia_V05_V12_info`, `bandas.csv` e `conjuntos.json`, os desvios inferior e superior, o maior desvio unilateral e a meia largura. Adicionou-se a `compara.py` uma asserção de que o central pertence à banda. A troca foi registrada como desvio 12 (seção 9) e nas seções 4 e 7.3 e nas notas das linhas `banda_*`. Nenhum teste V02–V12 lia a chave antiga na data desta revisão (busca por `piso_tolerancia` nas pastas do projeto).

**Pontos menores.**

| Ponto do auditor | Ação |
|---|---|
| Convenção de V_m,CO2 em c_g,gás e interação de S1g com c_w = 0,08 | aceito; declarado em `conjuntos.json` (S1g, `convencao`), com o valor alternativo 0,048573 (−0,16 %); seção 7.5; `c_g_gas_alt_Vw` em `mapa_unidades.json` |
| `M_para_mol_mineral_por_kgw` sem S_l | aceito; corrigido para n = M·v_b/(S_l·V_mineral); seção 4 |
| dpH com classe `none` | parcialmente aceito: as classes D/M/C/E não cobrem ferramenta e a classe não foi alterada; acrescentou-se o campo opcional `grupo = "ferramenta"` a `vcomum.veredito` (retrocompatível) e às linhas rel_JSON, e_msat, e_msat_co2, dpH e suavidade; causa do dpH tratada como hipótese nas notas e nas seções 7.1 e 8 |
| Degrau de c_g,ap perto de m = 1,4 | aceito e investigado: o degrau está na tabela versionada, a série do CLI é suave (seção 7.1; métrica registrada `suavidade_c_g_ap_CLI_vs_JSON`) |
| "Até m = 6,6" | aceito; corrigido nas seções 2 e 9 (6,5568; 6,5818; 6,6 nominal) |
| `m3_02`, `m3_04`, `m3_05` não reaproveitados | já registrado como fato; agora também desvio 14 (seção 9) |
| Tolerância de 0,5 % fixada pelo implementador | sem mudança; permanece o desvio 6, e a maior diferença observada é 0,27 % |
| `nproc` = 1 contra 24 | sem efeito (todas as rodadas duram segundos); nenhuma ação |

**Pontos mantidos.** O critério de dpH não foi alterado: `dpH_max_caminho` continua reprovado (4,15·10⁻³ > 2·10⁻³) e a decisão sobre prosseguir a escada continua com o autor. `razao_c_e_dolomita_abs` continua em 12,016 (classe C). Os critérios, os valores centrais e as referências não foram ajustados em nenhuma das duas rodadas.

**Concordância com o auditor.** Todas as métricas recalculadas pelo auditor (seção 6 da auditoria) coincidem com as de `veredito.json`; não houve discordância de conteúdo.

### Rodada 3 (decisão do autor sobre γ_diss, 2026-10-09)

Origem: `00_mapas/DECISAO_AUTOR_gamma_diss.md`. Reexecução: apenas `compara.py` (25 s, inclui o autoteste do harness) e `python -m comum.vcomum`; as saídas do PHREEQC não foram regeneradas, nenhuma simulação do saltfines foi feita e nenhum critério, valor central ou referência das métricas anteriores mudou (comparação das saídas de `resultados/` antes e depois: só acréscimos).

| Mudança | Arquivo |
|---|---|
| S3 redefinido: S2 + c_e = 0,0011720 + γ_diss = 0,042 mantido; status `ativo`; campos `leitura_gamma_diss`, `incerteza_restante`, `banda_c_e`, `fator_desagregacao` | `resultados/conjuntos.json`, `compara.py` |
| S3A criado: antiga S3 (γ_diss = 1, leitura A), status `sensibilidade` | idem |
| `ce_fisico()` e `desagregacao()` em `compara.py`; novos campos `v_eq_*` e `v_form_*` em `ancoras.json`; novo `ce_fisico.json`; `mapa_unidades.json` ganha `c_e_S3`, `fator_desagregacao_S3` e o piso `c_e_S3` | `compara.py`, `resultados/` |
| Quatro métricas novas (todas registradas): `S3_c_e_fisico` (C), `S3_c_e_banda` (C), `S3_fator_desagregacao_1_sobre_gamma` (E), `S3_vf_v_RH_previsto` (sem classe, algébrica) | `resultados/veredito.json`, tabela da seção 8 |
| `params_conjunto` recusa também status `sensibilidade` sem `experimental_ok=True`; autoteste atualizado (S3 ativo com γ = 0,042, S3A sensibilidade com γ = 1, mesmas chaves) | `../comum/vcomum.py` |
| Texto: subseção 4.1, seção 7.5, desvio 16, achado 8, limitações, arquivos | este LEIAME |

Chamadores verificados (busca por `conjuntos`, `params_conjunto`, `"S3"` em todas as pastas V*): V05, V07, V10 só leem S0, S1, S1co2, S1g, S2; V06 usa o valor de c_e (parâmetro de S3, sensibilidade `A_dCa`), que não mudou; V08 lê `conjuntos()["conjuntos"]["S3"]["overrides"]["c_e"]` (inalterado) e chama `params_conjunto` com outros conjuntos; V12 lê `_ov("S3")` e monta `so_ceA` com o γ de S3, o que muda de sentido (ver achado 8). Nenhum arquivo fora de V01 e de `comum/vcomum.py` foi editado.

### Decisões do autor (13/10/2026)

Origem: `00_mapas/DECISAO_AUTOR_escada.md` (D1) e matriz, seção 9. Reexecução: só `compara.py` (as saídas do PHREEQC não foram regeneradas e nenhuma simulação do saltfines foi feita).

| Mudança | Onde |
|---|---|
| `dpH_max_caminho`: de reprovado (grupo ferramenta, interrompia a escada) para registrado, informativo; valor 4,15·10⁻³, referência e critério 2·10⁻³ inalterados; o estado anterior fica no campo `decisao` | `resultados/veredito.json`, tabela da seção 8 |
| Reclassificação aplicada por regra, não à mão | `../comum/aplica_decisoes.py`, chamado por `../comum/vcomum.py` (`veredito`) |
| Nota da linha: "Falha de FERRAMENTA (interrompe a escada)" trocada por "Diferença de FERRAMENTA", mais a frase da decisão | `compara.py` |
| Texto: cabeçalho, seção 8 (Leitura e Escada), desvio 15 | este LEIAME |

Efeito: o V01 deixa de interromper a escada (regra 2.7); nenhum outro valor ou critério mudou (comparação dos `veredito.json` antes e depois: só a linha do pH mudou de estado e recebeu a nota da decisão). A auditoria vinculante (r3) é anterior a esta revisão e não a cobre.
