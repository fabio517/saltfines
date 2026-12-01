# M3 — Calibração química do saltfines, cenário físico e ferramentas PHREEQC

Mapa de apoio à validação do saltfines com o PHREEQC. Escopo: o subpacote `saltfines/chemistry/`, o cenário físico que o caso base representa, o que as tabelas de referência contêm, as fórmulas de conversão entre as frações volumétricas do modelo e as grandezas do PHREEQC, a reprodução dos pontos de calibração com o PHREEQC 3.8.6 (CLI) e os valores que cada fechamento deveria ter.

Nenhum arquivo do saltfines foi alterado. Tudo o que foi escrito está em `07_validacao_saltfines/00_mapas/` (`pqi/`, `ferramentas/`, `saida/`).

## 0. Resumo

1. **Cenário do caso base:** 50 °C, 150 (atm no PHREEQC, rotulado "bar" no pacote), NaCl puro, `pitzer.dat`, sem rocha. A salmoura inicial é 13 % em massa de NaCl (2,5568 mol/kgw). Os valores de `c_s` e `omega_0` vieram de frações mássicas, mas as equações os usam como volumes.
2. **A tabela versionada de `pitzer.dat` é reproduzida pelo PHREEQC 3.8.6 com diferença relativa máxima de 5·10⁻⁵** em densidade, volume do sal, atividade da água, CO₂ (1,2·10⁻⁵) e fração volumétrica do CO₂ (5,1·10⁻⁵) ao longo de todo o caminho 0–7 mol/kgw (pH: 1,8·10⁻³ em valor relativo). A tabela de `phreeqc.dat` **não** é reproduzida para o CO₂: a diferença chega a +59 % na saturação, porque o `phreeqc.dat` instalado (maio de 2024) traz outro tratamento do CO₂ (salting-out de Rumpf e dímero (CO₂)₂) do que aquele usado para gerar o JSON.
3. **Razões declarado/físico** (convenção de cristal para o sal, volume aparente para o CO₂, `pitzer.dat`, 50 °C, 150 atm): `c_s` 1,75; `omega_0` 2,00; `c_g` 6,08 (3,3 se o volume do CO₂ dissolvido for contado como volume de gás); `c_w` 51 (volume) ou 34 (massa); `c_e` 11 (calcita) a 12 (dolomita).
4. **`python -m saltfines chemistry --benchmarks` não roda como está** (falta `phreeqpython`). O `phreeqpy 0.6.0` embarca o IPhreeqc 3.7.3, que **não carrega** os `pitzer.dat` nem `phreeqc.dat` instalados (formato 3.8). Um backend por CLI, injetado em tempo de execução (`ferramentas/pqcli.py`), faz rodar os casos-teste: 28 dos 29 testes de `test_chemistry.py` passam, e o que falha (`test_pitzer_diverge_de_debye_huckel_na_salmoura`) falha por mudança do banco, não do pacote.
5. **Ponte com a bateria:** o CLI 3.8.6 reproduz o BASE da bateria (60 °C, 148,04 atm, 2 m) com +0,5 % em CO₂ (0,83462 contra 0,8303) e +0,43 % no gás úmido (0,82758 contra 0,824), y(H₂O) = 0,006918 contra 0,00692.
6. **Achados que afetam o desenho da validação:** pressão rotulada "bar" mas passada em atm (efeito de 0,25 % no CO₂); o fechamento `c_eq = c_e·χ/c_g` é linear, e a calcita no PHREEQC não é (Ca ∝ CO₂ⁿ com n ≈ 0,3); `c_g`, `c_w` e `c_s` variam ao longo do caminho de evaporação (c_g cai 50 % entre a salmoura inicial e a saturação; c_w, 18 %).

## 1. O cenário físico do caso base

Fonte: `chemistry/brine.py` (`Conditions`), `chemistry/reference/*.json`, `chemistry/README.md`, `parameters.py`.

| Item | Valor | Onde está |
|---|---|---|
| Temperatura | 50 °C | `Conditions.temperature_c` |
| Pressão | 150 (rótulo `pressure_bar`); **o PHREEQC recebe 150 como atm** (`pressure 150` no `SOLUTION`, `log10(150) = 2,176091` como alvo de `EQUILIBRIUM_PHASES CO2(g)`) | `phreeqc.py::_BLOCO`, `Conditions.log_p_co2` |
| Pressão efetiva | 150 atm = 151,99 bar. Reproduzir o JSON exige 150 atm (a 148,04 atm o CO₂ muda −0,25 %) | M3.1 (seção 4) |
| Fase rica em CO₂ | CO₂ puro na pressão de poro; a fugacidade é aplicada pelo próprio PHREEQC (Peng-Robinson). Alvo informado = log₁₀ da pressão parcial | `Conditions` (docstring) |
| φ (PR) a 50 °C | 0,4768 (150 atm); 0,4807 (148,04 atm = 150 bar) | `units.py` |
| Banco de dados | `pitzer.dat` (padrão); `phreeqc.dat` como sensibilidade | `Conditions.database` |
| Sal | NaCl somente. Sem Ca, Mg, SO₄, HCO₃ iniciais. pH inicial 7,0 (arbitrário, o CO₂ o determina) | `phreeqc.py::_BLOCO` |
| Rocha | **não há rocha na química.** Calcita, dolomita e caulinita não entram em nenhuma tabela do JSON | — |
| Salinidade inicial | `omega_0 = 0,13` lido como fração **mássica**: 13 wt% NaCl = **2,5568 mol/kgw**, a_w = 0,9094, ρ = 1,0847 g/cm³ | `audit.py` (`assumed_mass_fraction` = `omega_0`) |
| Salinidade de saturação | halita, SI = 0 sem CO₂: **6,3179 mol/kgw = 26,967 wt%**, a_w = 0,7457, ρ = 1,1935 | JSON `saturation` |
| Grade do caminho | 71 pontos, m = 0 a 7,0 em passos de 0,1 mol/kgw; ponto de saturação por bisecção (tolerância 10⁻⁶) | `phreeqc.py::build_path` |
| Geração | 2026-09-11 (pitzer 00:40, phreeqc 01:12). Versões do IPhreeqc e do phreeqpython gravadas como "desconhecida" | `provenance` |

A tabela guarda, por ponto: molalidade, fração mássica, fração volumétrica aparente do sal, densidade, volume molar aparente do NaCl, a_w, SI da halita, CO₂ dissolvido (mol/kgw), fração volumétrica do CO₂, pH. Cada molalidade gera duas linhas no PHREEQC: a salmoura seca (sem CO₂), que fixa densidade, volume, a_w e SI; e a mesma salmoura equilibrada com CO₂, que fixa CO₂, pH e o incremento de volume.

## 2. Números calibrados nas tabelas versionadas

### 2.1 `brine_50C_150bar_pitzer.json`

| Grandeza | Água pura (m = 0) | Aquífero (m = 2,5568) | Saturação (m = 6,3179) |
|---|---|---|---|
| w (massa) | 0 | 0,13000 | 0,26967 |
| ρ da salmoura seca (g/cm³) | 0,99444 | 1,08473 | 1,19352 |
| V da salmoura seca (cm³/kgw) | 1005,59 | 1059,64 | 1147,22 |
| V_ap(NaCl) (cm³/mol) | — | 21,141 | 22,419 |
| ω aparente (V_ap·m/V) | 0 | 0,05101 | 0,12346 |
| ω cristal (V_halita·m/V) | 0 | 0,06513 | 0,14866 |
| a_w (seca) | 1,00000 | 0,90939 | 0,74567 |
| CO₂ dissolvido (mol/kgw) | 1,25770 | 0,80704 | 0,42928 |
| pH com CO₂ (escala MacInnes) | 3,086 | 2,804 | 2,415 |
| χ = c_g aparente (ΔV/V) | 0,04249 | 0,02630 | 0,01310 |

Valores do aquífero obtidos pela interpolação do próprio pacote (`at_mass_fraction(0,13)`). `V_HALITA = 58,4428/2,165 = 26,9935 cm³/mol`. O volume molar da halita nos bancos do PHREEQC é 27,1 cm³/mol (+0,4 %).

Razões fixas: salting-out do CO₂ (saturação/água pura) = **0,3413**; razão cristal/aparente no aquífero = 1,2768 (V_halita/V_ap = 26,9935/21,1405) — o README cita 1,204, que é a razão na saturação (26,9935/22,4185 = 1,204).

### 2.2 `brine_50C_150bar_phreeqc.json`

Saturação: m = 6,3449; w = 0,27051; ω cristal = 0,14921; a_w = 0,7843; CO₂ = 0,2886 mol/kgw; salting-out 0,233. As colunas de volume e a_w coincidem com as do CLI 3.8.6 (diferença < 10⁻⁶). As de CO₂ e pH não (seção 4.3).

### 2.3 Constantes do `Params` e a auditoria (`python -m saltfines chemistry`, executado)

| Parâmetro | Declarado | Mássico | Vol. aparente | Vol. cristal | Alvo | Decl./alvo | Evidência |
|---|---|---|---|---|---|---|---|
| `c_s` | 0,26000 | 0,26967 | 0,12346 | **0,14866** | cristal | 1,749 | independente |
| `omega_0` | 0,13000 | — | 0,05101 | **0,06513** | cristal | 1,996 | derivada (circular por construção) |
| `c_g` | 0,16000 | 0,03430 | 0,02630 | — | volume | 6,083 | independente |
| `c_w` | 0,08000 | 0,00197 | — | — | nenhum | — | externa (Spycher e Pruess 2005, y(H₂O) = 0,0048) |

Correções que a auditoria grava: `c_s = 0,14866`, `omega_0 = 0,06513`, `c_g = 0,02630` (arquivo `saida/calib_saltfines_audit.json`). `c_w` não é corrigido (o flash ficaria desbalanceado). Fator sobre o sal depositado: 1,996, que o caso `calibrado` confirma no modelo (Sa 2,046 vezes menor, desvio de 2,5 %; README).

`audit.py` usa, para `omega_0`, o volume molar aparente do ponto inicial (21,14) e não o da saturação (22,42); o teste `test_o_fator_usa_o_volume_molar_DO_PONTO_INICIAL` prende essa escolha (1,996 contra 2,117).

### 2.4 Parâmetros que a química não calibra (ficam como estão no `Params`)

`c_e = 0,015`, `gamma_diss = 0,042`, `alpha_diss = 0,075`, `eps_diss = 15`, `phi_max_ratio = 1,05`, `beta_a`, `beta_f` ("provisórios, pendentes de core-flood"). O README de `chemistry/` declara explicitamente que `c_e`, `gamma_diss` e `alpha_diss` **não foram auditados**.

## 3. Fórmulas de conversão

Notação: m = mol de NaCl por kgw; M_NaCl = 58,4428 g/mol; V_halita = 26,9935 cm³/mol; V_sol(m) = (1000 + 58,4428·m)/ρ(m) em cm³ por kgw de água.

| Grandeza do saltfines | Definição física | Fórmula |
|---|---|---|
| fração mássica w | massa de NaCl / massa de solução | w = 58,4428·m/(1000 + 58,4428·m); m = 1000·w/(58,4428·(1−w)) |
| ω (convenção de cristal, a que o modelo exige em `Psi`/`q`) | volume de halita por volume de salmoura | ω = m·V_halita/V_sol(m) |
| ω (convenção aparente, a que o balanço de água exige) | | ω_ap = m·V_ap/V_sol, com V_ap = (V_sol − V_água pura)/m; V_água pura = 1005,59 cm³/kgw |
| razão cristal/aparente | | V_halita/V_ap (1,277 no aquífero, 1,204 na saturação) |
| χ = c_g (aparente) | volume aparente do CO₂ dissolvido por volume de salmoura com CO₂ | χ = n·V_ap,CO₂/(V_seca + n·V_ap,CO₂), com V_ap,CO₂ = 35,47 cm³/mol (constante a 0,1 % em toda a faixa); n em mol/kgw |
| n em função de χ | | n = χ·V_seca/(V_ap,CO₂·(1−χ)) |
| χ (em volume de gás) | o CO₂ conserva o volume que tinha no gás | χ_g = n·V_m,CO₂/V_salmoura+CO₂; V_m,CO₂ = V_m,mistura/(1−y) ≈ 66,1 cm³/mol (PR) |
| χ (massa) | | n·44,0095/(1000 + n·44,0095) |
| M (mineral dissolvido) | volume de mineral por volume de salmoura | M = n_mineral·V_m,mineral/V_salmoura (calcita 36,9; dolomita 64,5 cm³/mol); n_mineral = Ca dissolvido (1 mol de calcita ou dolomita por mol de Ca) |
| w_g = c_w | volume de água líquida por volume de gás | c_w = y_H₂O·V_água/V_m,gás, com V_água = 18,1160 cm³/mol (ρ = 0,99444 g/cm³ a 150 atm) e V_m,gás = 65,71 cm³/mol (PR, gás úmido) |
| Sa, Sf | volume de sólido por volume total de rocha | Sa [mol NaCl/m³ de rocha] = Sa·10⁶/26,9935 (Sa = 0,01 → 370,4 mol/m³) |
| mol/kgw correspondente a um volume S de sólido (por volume total) | kgw por m³ de rocha = φ·S_l·10⁶/V_sol | n = S·V_sol/(V_m·φ·S_l), com V_sol em cm³/kgw e V_m em cm³/mol (usar a mesma base de volume da bateria, §4.3 e §5.4 do `00_LEIAME_GERAL.md`) |

Implementação testada em `ferramentas/m3_conversoes.py` (`w_to_omega`, `omega_to_m`, `chi_to_co2_molal`, `M_to_mineral_molal`, `sal_mol_por_m3_total`). Validação: ida e volta em w (erro < 10⁻⁵); χ = 0,0263 em m = 2,5568 devolve 0,80692 mol/kgw (PHREEQC: 0,80701).

Tabela de conversão w → ω (pitzer, 50 °C, 150 atm; arquivo `saida/m3_conversao_w_omega.csv`):

| w | m | ω cristal | ω aparente | ρ | V_ap | a_w | CO₂ (mol/kgw) | c_g |
|---|---|---|---|---|---|---|---|---|
| 0,05 | 0,9006 | 0,02375 | 0,01767 | 1,0283 | 20,09 | 0,9700 | 1,0738 | 0,03587 |
| 0,10 | 1,9012 | 0,04911 | 0,03784 | 1,0631 | 20,80 | 0,9344 | 0,9030 | 0,02973 |
| 0,13 | 2,5568 | 0,06513 | 0,05101 | 1,0847 | 21,14 | 0,9094 | 0,8070 | 0,02630 |
| 0,20 | 4,2777 | 0,10508 | 0,08495 | 1,1375 | 21,82 | 0,8382 | 0,6032 | 0,01910 |
| 0,26 | 6,0119 | 0,14237 | 0,11782 | 1,1855 | 22,34 | 0,7599 | 0,4516 | 0,01386 |
| 0,26967 | 6,3180 | 0,14866 | 0,12346 | 1,1935 | 22,42 | 0,7457 | 0,4293 | 0,01310 |

Observação: `c_s = 0,26` lido como fração mássica corresponde a ω cristal = 0,14237, que é 4,2 % menor que a saturação a 50 °C (0,14866). O valor 26 wt% está mais próximo da solubilidade a 25 °C (26,38 wt% calculado, 26,45 wt% experimental).

## 4. Ferramentas PHREEQC nesta máquina

### 4.1 O que roda e o que não roda

| Via | Estado | Evidência |
|---|---|---|
| `python -m saltfines chemistry` (auditoria) | roda, sem PHREEQC (lê o JSON) | saída reproduzida na seção 2.3 |
| `python -m saltfines chemistry --benchmarks` | **falha**: `ImportError: phreeqpython nao encontrado`, e em seguida imprime a auditoria | executado |
| `phreeqpy 0.6.0` (IPhreeqc 3.7.3 embarcado) | a API é suficiente (`run_string`, `get_selected_output_array`), mas a biblioteca **não carrega** os bancos instalados | `load_database` devolve dezenas de erros (82 em `phreeqc.dat`; vários em `pitzer.dat`), por exemplo (`Wrong number of species for a Pitzer parameter. H2O(g) CO2(g) 0.19`, `Equation has no equal sign. MEAN_GAMMAS`): os bancos são do 3.8 |
| PHREEQC CLI 3.8.6 (`/usr/local/bin/phreeqc`) | roda; é o caminho adotado | todos os resultados abaixo |
| `phreeqpython`, `phreeqcrm`, CoolProp | ausentes | — |

Só existe uma cópia de `pitzer.dat` na máquina (a de `/usr/local/share/doc/phreeqc/database/`, versão 3.8.6, igual à de `~/Documentos/phreeqc-3.8.6-17100/database/`).

### 4.2 Backend por CLI para o pacote (sem editar o saltfines)

`ferramentas/pqcli.py` substitui, **em tempo de execução**, `saltfines.chemistry.phreeqc._run` e `available` por versões que gravam o `.pqi`, chamam o CLI e leem o `SELECTED_OUTPUT`. Com ele rodam `build_path`, `refresh` (para outro caminho) e todos os `benchmarks.*`. Para o pytest, `-p pqcli_pytest` instala o backend antes da coleta:

```
cd saltfines
PYTHONPATH=<07_validacao_saltfines/00_mapas/ferramentas> python -m pytest tests/test_chemistry.py -q -p no:cacheprovider -p pqcli_pytest
```

Resultado do `test_chemistry.py`:

| Configuração | Resultado |
|---|---|
| sem PHREEQC | 25 passam, 5 pulados |
| com backend CLI 3.8.6 | 28 passam, 1 falha, 1 pulado (marcado `slow`) |
| falha | `test_pitzer_diverge_de_debye_huckel_na_salmoura`: `diverges_in_brine` exige > 20 % entre os bancos na saturação e o 3.8.6 dá 7,3 % |
| `--runslow` | `test_regenerar_a_tabela_reproduz_a_versionada` falha na tolerância de 10⁻⁹ (CO₂ em m = 0: 1,257698817 contra 1,257698574, diferença relativa 1,9·10⁻⁷); a de 10⁻⁶ na saturação passa |

Ressalvas do backend: o `phreeqpy` não é usado; o `phreeqc.log` que o CLI escreve no diretório de trabalho é redirecionado para um diretório temporário.

### 4.3 Reprodução da tabela versionada (`ferramentas/m3_reproduz_tabela.py`)

Caminho completo de 71 pontos regenerado com o CLI 3.8.6 (`saida/brine_50C_150bar_*_cli386.json`), comparado ponto a ponto com o JSON:

| Campo | `pitzer.dat`: diferença relativa máxima | `phreeqc.dat`: diferença relativa máxima |
|---|---|---|
| densidade | 1,2·10⁻⁶ | 1,1·10⁻⁷ |
| fração mássica | 0 | 0 |
| fração volumétrica do sal | 9,2·10⁻⁶ | 7,0·10⁻⁷ |
| V_ap(NaCl) | 9,2·10⁻⁶ | 8,1·10⁻⁷ |
| a_w | 4,8·10⁻⁸ | 6,0·10⁻¹⁴ |
| CO₂ (mol/kgw) | 1,2·10⁻⁵ | **0,668** (em m = 7) |
| fração volumétrica do CO₂ | 5,1·10⁻⁵ | **0,666** |
| pH | 1,8·10⁻³ | 1,5·10⁻² |

Saturação, pitzer: m = 6,317914 (JSON 6,317911), ω aparente 0,123461 (0,123462), CO₂ 0,429285 (0,429280), pH 2,41110 (2,41467).

`phreeqc.dat`, CO₂ em mol/kgw (JSON → CLI 3.8.6): m = 0, 1,2381 → 1,2382; m = 2,5568, 0,6882 → 0,8285 (+20,4 %); m = 6,3179, 0,2904 → 0,4605 (+58,6 %). O salting-out passa de 0,233 (JSON) para 0,372 (CLI); o do `pitzer.dat` é 0,341. A causa está no banco: o `phreeqc.dat` de 22/05/2024 inclui `-gamma 0 0.066` para o CO₂ (Rumpf et al. 1994) e a reação `2 CO2 = (CO2)2` ("activity correction for CO2 solubility at high P, T"). A razão phreeqc/pitzer em 2,5 m com o 3.8.6 é 1,027, dentro da faixa de 1,03–1,09 que a bateria mediu (`00_LEIAME_GERAL.md` §4.1). Consequência: **a coluna "phreeqc.dat" das tabelas 2 e 6 do README do `chemistry/` (32 % de divergência de CO₂ e 17 % em `c_g`) não é reproduzível com o banco atual**; a conclusão qualitativa (a correção de unidade é robusta, a de `c_g` não) permanece, mas os números mudam: `c_g` (aparente, m = 2,5568) fica 0,02697 em `phreeqc.dat` contra 0,02630 em `pitzer.dat` (2,5 %).

### 4.4 Casos-teste (`saida/m3_benchmarks_cli.txt`)

| Caso | Resultado CLI 3.8.6 |
|---|---|
| Convenção de fugacidade (EQUILIBRIUM_PHASES com log₁₀P contra GAS_PHASE a P fixa) | diferença máxima 2,5·10⁻⁷ (limite 10⁻⁴): passa. φ(PR) = 0,4808; gás ideal erraria +108 % |
| CO₂ em água pura, 50 °C, 150 atm | 1,2577 mol/kgw (faixa 1,15–1,35): passa, +0,6 % |
| Halita 25 °C, 1 atm | 6,1292 (pitzer) e 6,1306 (phreeqc.dat) contra 6,15: −0,34 % e −0,32 % |
| Pitzer contra `phreeqc.dat`, CO₂ em m = 0 / 2,5568 / 6,3179 | 1,2577/1,2382; 0,8070/0,8285; 0,4293/0,4605: diferenças 1,6 %, 2,7 %, 7,3 % (README: 1,6 %, 14,7 %, 32,4 %) |
| pH, pitzer contra `phreeqc.dat` | diferença máxima 0,60 (README: 0,56) |
| Constante de Setschenow implícita | 0,075 e 0,074 (faixa 0,05–0,20): passa |
| Peng-Robinson contra Span-Wagner | 4/4 dentro das faixas: φ = 0,690; 0,536; 0,481; 0,525 |

## 5. Pontos-chave do cenário com o CLI 3.8.6 (`pitzer.dat`, 50 °C, 150 atm)

Arquivos: `pqi/m3_01_*.pqi` a `m3_05_*.pqi`; resultados em `saida/m3_pqi_resultados.json` e `saida/m3_analise.json`. Gerador: `ferramentas/gerar_pqi_m3.py`; execução: `ferramentas/rodar_pqi_m3.py`; análise: `ferramentas/m3_analise.py` e `m3_fechamentos.py`.

### 5.1 CO₂, a_w, densidade, volume e V_ap: CLI contra JSON (pitzer)

| m | CO₂ CLI | CO₂ JSON | rel. | a_w CLI/JSON | ρ CLI/JSON | c_g CLI/JSON |
|---|---|---|---|---|---|---|
| 0 | 1,257699 | 1,257699 | 0 | 1,0000/1,0000 | 0,994443/0,994443 | 0,042488/0,042488 |
| 2,5568 | 0,807010 | 0,807039 | −3,6·10⁻⁵ | 0,909397/0,909394 | 1,084733/1,084730 | 0,026302/0,026302 |
| 6,3179 | 0,429286 | 0,429290 | −1,0·10⁻⁵ | 0,745672/0,745672 | 1,193520/1,193518 | 0,013100/0,013100 |

V_ap(NaCl) CLI: 21,140 (m = 2,5568) e 22,418 (m = 6,3179). V_ap(CO₂) = 35,47 cm³/mol em toda a faixa.

### 5.2 Efeito da pressão rotulada "bar" ser passada em atm

| m | CO₂, 150 atm | CO₂, 148,04 atm | rel. |
|---|---|---|---|
| 0 | 1,25770 | 1,25447 | −0,26 % |
| 2,5568 | 0,80701 | 0,80502 | −0,25 % |
| 6,3179 | 0,42929 | 0,42826 | −0,24 % |

Desprezível frente às outras incertezas, mas deve ser dito no relatório. Para igualar à bateria (150 bar = 148,04 atm), use 148,04.

### 5.3 Solubilidade da halita

| Condição | m_sat (mol/kgw) | wt% | a_w | ρ | V (cm³/kgw) | ω cristal (V_halita 26,9935) |
|---|---|---|---|---|---|---|
| pitzer, 50 °C, 150 atm, sem CO₂ | 6,3179 | 26,967 | 0,7457 | 1,1935 | 1147,2 | 0,14866 |
| pitzer, 50 °C, 150 atm, **com CO₂** (fase CO₂ pura) | **6,1911** | 26,569 | 0,7400 | 1,1909 | 1159,7 | **0,14411** |
| pitzer, 50 °C, 148,04 atm, sem / com CO₂ | 6,3175 / 6,1909 | 26,965 / 26,569 | 0,7457 / 0,7400 | — | — | 0,14865 / 0,14410 |
| phreeqc.dat, 50 °C, 150 atm, sem / com CO₂ | 6,3449 / 6,3447 | 27,051 / 27,050 | 0,7843 / 0,7767 | — | — | 0,14921 / 0,14713 |
| pitzer, 25 °C, 1 atm | 6,1292 | 26,374 | 0,7529 | 1,1976 | 1134,1 | 0,14589 |
| phreeqc.dat, 25 °C, 1 atm | 6,1306 | 26,378 | 0,7916 | — | — | 0,14592 |

Com CO₂, a halita satura 2,0 % antes (6,1911 contra 6,3179), efeito que a bateria também mede (−1,6 a −2,6 %, §5.2 do LEIAME). A salmoura saturada de CO₂ em m = 6,3179 está supersaturada (SI = +0,030). O `phreeqc.dat` não tem interação CO₂–íons (diferença < 0,1 %), outra razão pela qual a bateria usa `pitzer.dat`.

### 5.4 Fase CO₂ úmida (`GAS_PHASE CO2(g)+H2O(g)`, P fixa, 50 °C, 150 atm; pitzer)

| m | y(H₂O) | g H₂O / kg CO₂ | w(H₂O), massa | V_m,gás (cm³/mol) | ρ_gás (PR) | CO₂ aquoso (gás úmido) |
|---|---|---|---|---|---|---|
| 0 | 0,006230 | 2,566 | 0,002559 | 65,63 | 0,668 | 1,2492 |
| 2,5568 | **0,005654** | 2,328 | 0,002322 | 65,71 | 0,668 | 0,8012 |
| 6,3179 | 0,004628 | 1,903 | 0,001900 | 65,84 | 0,667 | 0,4261 |

- y(H₂O) é proporcional a a_w (fechamento da bateria): 0,005654/0,006230 = 0,9075 contra a_w = 0,9094; 0,004628/0,006230 = 0,743 contra 0,7457.
- O valor usado pela auditoria, y = 0,0048 (Spycher e Pruess 2005, "sobre salmoura concentrada"), cai entre os valores do aquífero (0,00565) e da saturação (0,00463); o PHREEQC dá +17,8 % no aquífero e −3,6 % na saturação.
- A PR do PHREEQC subestima a densidade do CO₂ em 5,6–7,0 % no BASE da bateria contra Span-Wagner; a 50 °C o viés não foi medido aqui (CoolProp ausente) e se admite de mesma ordem. V_m verdadeiro ≈ 65,7/1,06 ≈ 62 cm³/mol (estimativa, não verificada).
- O CO₂ aquoso em gás úmido é 0,7 % menor que em fase pura (0,8012 contra 0,8070 em m = 2,5568), como a bateria registra (+0,76 % no BASE).

### 5.5 Capacidade de dissolução de carbonato em salmoura saturada de CO₂ (sistema aberto)

Ca dissolvido em equilíbrio com calcita (ou dolomita) e CO₂ a 150 atm; `c_e` físico = n·V_m/V_salmoura (V_salmoura = volume com CO₂ e com o mineral dissolvido):

| Mineral/banco | m | Ca (mol/kgw) | C(4) (mol/kgw) | pH | V (cm³/kgw) | c_e (vol. mineral/vol. salmoura) |
|---|---|---|---|---|---|---|
| calcita, pitzer | 0 | 0,02390 | 1,2925 | 4,768 | 1050,2 | 0,000840 |
| calcita, pitzer | **2,5568** | **0,03977** | 0,8729 | 4,699 | 1089,1 | **0,001348** |
| calcita, pitzer | 6,3179 | 0,02866 | 0,4812 | 4,429 | 1163,5 | 0,000909 |
| calcita, phreeqc.dat | 2,5568 | 0,05156 | 0,9163 | 4,767 | 1090,6 | 0,001745 |
| dolomita, pitzer | 2,5568 | 0,02109 | 0,8769 | 4,714 | 1089,0 | 0,001249 |
| dolomita, phreeqc.dat | 2,5568 | 0,03111 | 0,9363 | 4,821 | 1090,5 | 0,001840 |

O `phreeqc.dat` dá 1,3 a 1,5 vezes mais carbonato dissolvido que o `pitzer.dat`, coerente com a banda de 0,94–1,26 (calcita) e 1,15–1,41 (dolomita) da bateria (§4.1); a bateria registra que não há dado experimental para arbitrar. Para comparação, a bateria (60 °C, 2 m, calcita) dá Ca_eq = 0,0361 mol/kgw (sistema fechado) e 0,0317 (Δ, descontado o Ca inicial).

**Linearidade do fechamento.** O modelo usa `c_eq = c_e·χ/c_g`, isto é, capacidade proporcional ao CO₂ dissolvido. No PHREEQC (calcita, pitzer, m = 2,5568, 50 °C):

| pCO₂ (atm) | CO₂ livre ≈ C(4) − 2·Ca (mol/kgw) | Ca (mol/kgw) | Ca / valor a 148 atm | CO₂ livre / valor a 148 atm | previsão linear de Ca (× 0,03972) |
|---|---|---|---|---|---|
| 148,04 | 0,7914 | 0,03972 | 1,000 | 1,000 | 0,03972 |
| 50 | 0,4322 | 0,03452 | 0,869 | 0,546 | 0,02169 |
| 20 | 0,1954 | 0,02769 | 0,697 | 0,247 | 0,00981 |
| 5 | 0,0518 | 0,01837 | 0,462 | 0,0655 | 0,00260 |
| 1 | 0,0105 | 0,01096 | 0,276 | 0,0133 | 0,00053 |

A dependência real é de potência (Ca ∝ CO₂ livre^≈0,28, perto do 1/3 da química carbonática), não linear. Quando a salmoura está parcialmente carbonatada (χ/c_g = 0,25), o fechamento linear subestima a capacidade por um fator 2,8; em χ/c_g = 0,07, por 7. Isso afeta a frente de dissolução, não o valor de `c_e` em χ = c_g.

### 5.6 Comparação com a condição de Wang et al. (2022)

Como `c_e` e `gamma_diss` do saltfines herdam de Wang et al. (J. Nat. Gas Sci. Eng. 100, 104472; Tab. 4: `c_e` = 0,0034 / 0,0053 / 0,0062 / 0,0063 em 0 / 0,17 / 0,51 / 1,03 M NaCl, 323 K, 10 MPa, dolomita + siderita, `phreeqc.dat`; `γ` = 0,028; α = 0,05), reproduziu-se a condição com `phreeqc.dat` 3.8.6 e dolomita pura:

| NaCl (m) | `c_e` de Wang | `c_e` volume de dolomita (CLI) | razão |
|---|---|---|---|
| 0 | 0,0034 | 0,001106 | 3,07 |
| 0,17 | 0,0053 | 0,001364 | 3,89 |
| 0,51 | 0,0062 | 0,001607 | 3,86 |
| 1,03 | 0,0063 | 0,001766 | 3,57 |

A tendência com a salinidade é a mesma, mas os valores de Wang são 3,1 a 3,9 vezes maiores que o volume de dolomita dissolvida, e a convenção de Wang ("concentração volumétrica, adimensional") não permite fechar a diferença sem o texto da modelagem do PHREEQC dele (a siderita não foi incluída aqui; seu efeito não foi testado). Em massa de dolomita por massa de salmoura, o CLI dá 0,0031 / 0,0039 / 0,0045 / 0,0048, razão de Wang 1,1 a 1,4. **A convenção de `c_e` do saltfines (0,015) é, portanto, ainda mais incerta que a de `c_s`**: não há base documental que permita dizer se ela é volume, massa ou outra.

## 6. O que cada fechamento deveria valer (aritmética)

Convenção do modelo, deduzida das equações (`state.py`, `kinetics.py`, `equations.py`): todos os "fechamentos" são frações **volumétricas** de componentes puros, com `S_g(1 − w_g) + S_l·χ = C` (CO₂), `agua = φ(S_g·w_g + S_l(1 − χ) − Y)` (água) e `Psi = φ(Y − c_s·S_l)` (sal). Volume de gás = volume de CO₂ + volume de água (líquida equivalente); volume de salmoura = água + CO₂ dissolvido + sal dissolvido.

### 6.1 `c_s`

- m_sat = 6,31791 mol/kgw (SI = 0, sem CO₂). Massa de solução = 1000 + 6,31791 × 58,4428 = 1369,2 g; ρ = 1,19352 g/cm³; V = 1147,2 cm³.
- Massa: w = 369,2/1369,2 = 0,26967.
- Cristal: V_NaCl = 6,31791 × 26,9935 = 170,54 cm³ → c_s = 170,54/1147,2 = **0,14866**.
- Aparente: 6,31791 × 22,4185 = 141,64 cm³ → 0,12346.
- Declarado/físico: 0,26/0,14866 = **1,749** (cristal); 0,26/0,26967 = 0,964 (massa).
- Com o volume da salmoura que contém CO₂ e halita em equilíbrio (m_sat = 6,1911; V = 1159,7 cm³/kgw): 6,1911 × 26,9935 = 167,12 → **0,14411**; razão 0,26/0,14411 = 1,804. A diferença de 3,1 % para o valor sem CO₂ é a que o modelo teria de absorver se `c_s` fosse tratado como a solubilidade em presença de gás.
- Faixa de banco: `phreeqc.dat` dá 0,14921 (+0,4 %).

### 6.2 `omega_0`

- Entrada do problema (não é constante medida). Lido como 13 wt% → m = 1000 × 0,13/(58,4428 × 0,87) = 2,5568 mol/kgw. Massa de NaCl 149,43 g; solução 1149,43 g; ρ = 1,08473 → V = 1059,6 cm³.
- Cristal: 2,5568 × 26,9935 = 69,02 cm³ → ω₀ = **0,06513**; razão 0,13/0,06513 = **1,996**.
- Aparente: 2,5568 × 21,141 = 54,05 → 0,05101.
- Se o volume da salmoura for o do aquífero já saturado de CO₂ (V = 1088,26 cm³/kgw): 69,02/1088,26 = 0,06342 (razão 2,050).
- Razão com `c_s` (o que governa o início da cristalização): declarado 0,130/0,260 = 0,500; cristal 0,06513/0,14866 = 0,4381; massa 0,13/0,26967 = 0,4821; molalidade 2,5568/6,3179 = 0,4047.
- Fração do **volume de salmoura** que evapora antes de cristalizar, f*_V = 1 − ω₀/c_s: declarado 0,500; físico 0,5619 (idêntico a 1 − (m₀/m_sat)·(V_sat/V₀) = 1 − 0,4047 × 1147,2/1059,6 = 0,5619). Em massa de água: 1 − 0,4047 = 0,5953 (0,5870 com o m_sat com CO₂).

### 6.3 `c_g`

Há duas leituras, e o modelo as mistura (o mesmo problema que a auditoria documenta para `Y`).

- **Aparente (convenção da auditoria):** salmoura com CO₂, 1088,26 cm³/kgw; seca, 1059,64. ΔV = 28,62 cm³ para 0,80701 mol, logo V_ap,CO₂ = 35,47 cm³/mol. χ = 28,62/1088,26 = **0,02630**; razão 0,16/0,02630 = **6,08**. Sobre o volume da salmoura seca: 28,62/1059,64 = 0,02701.
- **Em volume de gás (conservando o CO₂ entre fases):** o CO₂ que dissolve carrega o volume que tinha no gás. Gás úmido: V_m = 65,708 cm³/mol, y = 0,005654 → V_m,CO₂ = 65,708/(1 − 0,005654) = 66,08 cm³/mol; 0,80117 mol × 66,08 = 52,94 cm³; V_salmoura = 1084,96 → χ_g = **0,04880**; razão 0,16/0,04880 = **3,28**. Com a correção Span-Wagner estimada (−6 % em V_m): ≈ 0,0460 (razão 3,5).
- **Massa:** 0,80701 × 44,0095 = 35,52 g; 35,52/(1000 + 35,52) = 0,03430 (razão 4,66).
- Em qualquer leitura, `c_g` físico fica entre 0,026 e 0,049; o declarado, 0,16, supera esse intervalo em 3,3 a 6,1 vezes.
- Variação com a salinidade (c_g não é constante no PHREEQC): aparente 0,0425 (água pura), 0,0263 (aquífero), 0,0131 (saturação): queda de 50 % entre o aquífero e a saturação. A janela bifásica `a = 1 − c_w − c_g` é 0,760 (declarado) e 0,972 (aparente) ou 0,950 (gás).

### 6.4 `c_w`

- y(H₂O) = 0,005654 (m = 2,5568, gás úmido, 150 atm). V_água líquida = 18,0153/0,99444 = 18,116 cm³/mol.
- Volume de água por volume de gás: c_w = y·V_água/V_m,gás = 0,005654 × 18,116/65,708 = **0,001559** (0,001652 com V_m corrigido para Span-Wagner). Razão 0,08/0,001559 = **51,3**.
- Massa: 0,005654 × 18,0153/(0,005654 × 18,0153 + 0,994346 × 44,0095) = 0,10186/43,8626 = 0,002322; razão 34,4. Valor da auditoria: 0,00197 (y = 0,0048).
- Variação ao longo da evaporação (proporcional a a_w): 0,001720 (água pura), 0,001559 (aquífero), 0,001273 (saturação).
- Consequência direta: o volume de gás necessário para evaporar uma unidade de volume de salmoura é 1/c_w = 641 (físico) contra 12,5 (declarado). O CO₂ necessário por kg de água é 1/0,002322 = 431 kg/kg a 50 °C, contra 391 kg/kg que a bateria obtém a 60 °C com a_w decrescente (§5.2 do LEIAME). O modelo evapora, portanto, cerca de 50 vezes mais rápido que a física do PHREEQC para o mesmo volume de gás.

### 6.5 `c_e`

`c_e` é o volume de mineral dissolvido por volume de salmoura em equilíbrio com o mineral quando χ = c_g (CO₂ saturado), na salinidade inicial (m = 2,5568).

- Calcita, pitzer: 0,03977 mol/kgw × 36,9 cm³/mol = 1,4675 cm³; V_salmoura = 1089,06 cm³/kgw → **0,001348**. Razão 0,015/0,001348 = **11,1**.
- Dolomita, pitzer: 0,021093 × 64,5 = 1,3605 → 0,001249; razão 12,0.
- Calcita, `phreeqc.dat`: 0,05156 × 36,9 = 1,9026 → 0,001745; razão 8,6. Dolomita, `phreeqc.dat`: 0,03111 × 64,5 = 2,0065 → 0,001840; razão 8,15.
- Intervalo físico (bancos × minerais): 0,00125 a 0,00184, o declarado (0,015) é 8 a 12 vezes maior. A origem do 0,015 é incerta (seção 5.6).
- Dependência com a salinidade (calcita, pitzer): 0,00084 (m = 0) → 0,00135 (2,5568) → 0,00091 (6,3179).

### 6.6 `gamma_diss`

No código, `gamma_diss` só aparece em `drive/(eps_diss·gamma_diss)` e em `solute_source = gamma_diss·r_d`. O produto da taxa de soluto (`gamma·r_d = drive/eps`) **não depende** de `gamma_diss`; ele só escala `r_d`, isto é, a taxa de criação de poro `D` e de liberação de finos (`alpha_diss·r_d⁺`). Na formulação de Wang et al., γ é a **concentração volumétrica de carbonato na rocha** (Tab. 4: 0,028, "concentração dos carbonatos CaMg(CO₃)₂ e FeCO₃", Tab. 1 do artigo: 3,6 wt%), e é uma propriedade da rocha, não uma constante termodinâmica. Não vem do PHREEQC.

- Fórmula: γ = (w_c/ρ_c)/Σ(w_i/ρ_i), fração volumétrica de carbonato no sólido.
- `gamma_diss = 0,042` equivale a 4,3 wt% de calcita (ρ = 2,71) em matriz de ρ = 2,65 g/cm³ (resolvido numericamente: 0,04291).
- A bateria usa cimento de calcita = 5 %vol do volume total com φ = 0,20: γ = 0,05/(1 − 0,20) = **0,0625**. Para φ_saltfines = 0,30 e o mesmo 5 %vol, γ = 0,05/0,70 = 0,0714.
- A estequiometria dá a razão entre mol de calcita dissolvida e mol de Ca (1:1) e o volume molar de 36,93 cm³/mol (M = 100,09 g/mol; ρ = 2,71 g/cm³), o que converte `M` em mol/kgw (seção 3).

## 7. Ponte com a bateria (BASE: 60 °C, 148,04 atm, NaCl 2,0 m; `pitzer.dat`)

Rodado com o CLI 3.8.6 (`pqi/m3_01_*_ponte_bateria.pqi`, `m3_03_*_ponte_bateria.pqi`):

| Grandeza | CLI 3.8.6 | Bateria (PhreeqcRM 0.0.20, PHREEQCi 3.9) | rel. |
|---|---|---|---|
| CO₂, `EQUILIBRIUM_PHASES` (mol/kgw) | 0,83462 | 0,8303 | +0,52 % |
| CO₂, gás úmido | 0,82758 | 0,824 | +0,43 % |
| pH, fase CO₂ | 2,882 | 2,89 | — |
| a_w com CO₂ | 0,9128 | 0,913 | −0,02 % |
| y(H₂O) | 0,006918 (0,17205/24,8707) | 0,00692 | 0 |
| ρ seca / com CO₂ (kg/L) | 1,0612 / 1,0657 | 1,0612 / 1,0655 | +0,02 % |
| V seca (L/kgw) | 1,0525 | 1,0525 | 0 |
| V com CO₂ (L/kgw) | 1,0825 | 1,0826 | −0,01 % |

A diferença de +0,4 a +0,5 % em CO₂ é a "pequena diferença de versão" entre este CLI (3.8.6) e a bateria (PHREEQCi 3.9 / PhreeqcRM); a atribuição à versão do banco é provável, mas não foi isolada (os `pitzer.dat` 3.9 e do PhreeqcRM não estão nesta máquina). `phreeqc.dat` 3.8.6 a 60 °C: CO₂ = 0,8525 (razão phreeqc/pitzer 1,021).

## 8. Implicações para o desenho da validação

1. **A química do saltfines é a de NaCl + CO₂ a 50 °C, 150 atm, sem rocha.** Qualquer comparação com a bateria (60 °C, φ = 0,20, calcita 5 %vol, S_wr = 0,30) exige reexecutar o PHREEQC no cenário do saltfines. Os `.pqi` desta pasta já cobrem os pontos de equilíbrio; a transposição de resultados da bateria exige as quatro correções do cenário (T, P, φ, S_wr).
2. **Conjuntos de parâmetros para testar** (todos via `Params.replace`, sem alterar o modelo):
   - S0, declarado: `c_s = 0,26`, `omega_0 = 0,13`, `c_g = 0,16`, `c_w = 0,08`, `c_e = 0,015`.
   - S1, caso `calibrado` do pacote: `c_s = 0,14866`, `omega_0 = 0,06513`, `c_g = 0,02630`; `c_w` e `c_e` como em S0. Reproduz exatamente o início da cristalização em volume de salmoura (f*_V = 0,5619) e o inventário de sal por volume de salmoura.
   - S2, físico completo (proposta deste mapa): S1 mais `c_w = 0,00156` e `c_e = 0,00135` (calcita, pitzer, 2,5568 m). O flash passa a ter janela bifásica de 0,972 (contra 0,76), o que muda a escala de tempo do dry-out por um fator da ordem de 50 em volume de gás. A auditoria do pacote evita alterar `c_w` isolado ("o flash ficaria desbalanceado"), então S2 é um conjunto experimental, a ser rodado e inspecionado.
3. **Métricas de comparação que os números acima permitem:** f*_V (início da cristalização: 0,5619 ou 0,5953 em massa de água); razão entre o sal depositado e o inventário (1,996); volume de gás por volume de salmoura evaporada (1/c_w); volume de sal (cristal) por volume de salmoura inicial na secagem total (0,0651 para 13 wt%; a bateria dá 0,0501 no BASE de 2 m, 60 °C); χ/c_g na frente de dissolução; T e P conforme a seção 1.
4. **Banco e versão:** use o `pitzer.dat` 3.8.6 com o CLI. Para as comparações com a bateria, registre a diferença sistemática de +0,4 a +0,5 % em CO₂. Evite o `phreeqc.dat` como "reprodução" do JSON.
5. **Pressão:** adote 148,04 atm quando o objetivo for 150 bar; 150 atm só para reproduzir o JSON.
6. **Fechamentos constantes:** `c_g` cai 50 % e `c_w` 18 % entre o aquífero e a saturação. A validação deve registrar em que ponto do caminho (aquífero, saturação ou média) cada fechamento é calibrado, sob pena de erros de 20 a 50 % que não são do modelo.

## 9. Pendências e incertezas

- **Span-Wagner indisponível** (CoolProp ausente): V_m,CO₂ e, portanto, `c_w` (volume) e `c_g` em volume de gás têm incerteza de cerca de 6 % (viés PR relatado pela bateria a 60 °C).
- **`c_e` e `gamma_diss`:** sem convenção documental; a reprodução da condição de Wang et al. não fecha o valor de `c_e` (razão 3,1 a 3,9). Recomenda-se perguntar ao autor qual foi a entrada do PHREEQC de Wang antes de usar `c_e` como alvo.
- **Reprodução da tabela de `phreeqc.dat` não fecha** (seção 4.3). Não se sabe qual versão do `phreeqc.dat` gerou o JSON; o campo `iphreeqc` está "desconhecida".
- **Versão do CLI x bateria:** o CLI é 3.8.6; a bateria foi gerada em PHREEQCi 3.9 e PhreeqcRM 0.0.20. A diferença é pequena e sistemática (0,4 a 0,5 % em CO₂).
- **`omega_0` é entrada, não calibração:** escolher 13 wt% é decisão do cenário. A razão 1,996 é uma conversão, não um veredito (a auditoria do pacote já afirma isso).
- **Arredondamentos de pressão:** o JSON registra `log10_p_co2_bar = 2,17609` (pressão 150 lida como atm) e `fugacidade_co2_bar = 72,11`, calculado com 150 bar; os dois rótulos são incompatíveis por 1,3 %.
- Não foi verificada a validade da equação de estado do `GAS_PHASE` do `pitzer.dat` 3.8.6 para H₂O(g)+CO₂(g) além do que a bateria já relata (y(H₂O) com +13,8 % de viés a 75 °C).

## 10. Arquivos

| Caminho (relativo a `07_validacao_saltfines/00_mapas/`) | Conteúdo |
|---|---|
| `pqi/m3_01_co2_<banco>_50C_<P>atm.pqi` | CO₂ e propriedades da salmoura em m = 0, 2,5568, 6,3179 (seca e com CO₂) |
| `pqi/m3_02_halita_*.pqi` | solubilidade da halita (50 °C e 25 °C, com e sem CO₂) |
| `pqi/m3_03_gas_umido_*.pqi` | fase CO₂ úmida (y(H₂O), V_m do gás) |
| `pqi/m3_04_{calcite,dolomite}_*.pqi` | `c_e` (inclui a condição de Wang et al. 2022) |
| `pqi/m3_05_calcita_vs_pco2_*.pqi` | linearidade do fechamento de dissolução |
| `ferramentas/gerar_pqi_m3.py`, `rodar_pqi_m3.py` | geração (ASCII, `DATABASE` absoluto) e execução dos `.pqi` |
| `ferramentas/pqcli.py`, `pqcli_pytest.py` | backend CLI injetável no pacote |
| `ferramentas/shim/phreeqpython/` | shim sobre o `phreeqpy` (não utilizável: o IPhreeqc 3.7.3 não carrega os bancos 3.8; mantido para o caso de haver um banco compatível) |
| `ferramentas/m3_reproduz_tabela.py`, `m3_analise.py`, `m3_fechamentos.py`, `m3_conversoes.py` | reprodução da tabela, análise, razões e conversões |
| `saida/` | `.sel` e `.pqo` do PHREEQC; `m3_pqi_resultados.json`, `m3_analise.json`, `m3_fechamentos.json`, `m3_tabela_cli_vs_json.json`, `m3_benchmarks_cli.txt`, `m3_conversao_w_omega.csv`, `brine_*_cli386.json`, `calib_saltfines_audit.json` |

Todos os `.pqi` passam no `00_ferramentas/checar_pqi.py` (ASCII, `DATABASE` absoluto, sem `;` em linhas Basic).

## 11. Referências

As citadas em `chemistry/README.md` (Nordstrom e Campbell 2014; Appelo, Parkhurst e Post 2014; Appelo 2015; Duan e Sun 2003; Spycher e Pruess 2005; Palandri e Kharaka 2004); Wang, Y. et al. (2022), *J. Nat. Gas Sci. Eng.* 100, 104472 (`fines_migration_model_wang_2022_modified/wang_etal_2022 (1).pdf`, Tab. 4 e nomenclatura); Rumpf, Nicolaisen e Maurer (1994), citado no `phreeqc.dat`; `00_LEIAME_GERAL.md` desta bateria (§4.1, §4.2, §5, §5.4).
