# M2 — Catálogo da bateria PHREEQC e sua reprodução local, para validar o saltfines

Mapa de apoio à validação do saltfines com o PHREEQC. Escopo: os 34 casos da bateria `CCS_Injetividade` (A1–A5, B1–B6, C1–C5, D1–D4b, F1–F5, E1–E6), os números de referência, os grupos adimensionais que governam cada um, a reexecução local no PHREEQC CLI 3.8.6 e a avaliação de quanto cada caso pode validar de fato um campo, uma taxa ou um fechamento do saltfines.

**Marcas de evidência.** *[bateria]*: número lido no `00_LEIAME_GERAL.md`, nos `LEIAME.md` das pastas 01–06 ou nos CSV de `resultados/`. *[local]*: número obtido aqui, rodando o `.pqi` da bateria no CLI 3.8.6. *[cálc.]*: aritmética feita aqui sobre números das duas fontes anteriores. *[código]*: leitura do código do saltfines, sem rodar o caso. *[saltfines rodado]*: verificado rodando o saltfines (somente a API pública, 12 s). Nada na bateria nem no saltfines foi alterado.

**Arquivos deste mapa.** `M2_diferencas_local_vs_bateria.csv` (52 linhas, uma por `.pqi`) e `ferramentas/m2_rodar_bateria_local.py` (roda os 52 `.pqi` em paralelo e compara com os CSV; 10,6 s no total nesta máquina). O mapa irmão `M3_quimica_e_ferramentas.md` trata da calibração dos fechamentos (`c_s`, `c_g`, `c_w`, `c_e`, `gamma_diss`) a 50 °C e 150 bar; aqui só se remete a ele.

---

## 1. Resumo

1. **Os 52 `.pqi` da bateria rodam no PHREEQC CLI 3.8.6**, trocando só a linha `DATABASE` (o nome do banco vem da linha original: 46 `pitzer.dat`, 5 `phreeqc.dat`, 1 `phreeqc_rates.dat`). 0 ERROR em todos. Soma dos tempos individuais: 122 s; o maior é D2b (11,4 s). Os WARNING são de convergência e o PHREEQC os recupera: D4 652 (a bateria registra 628), B3 Ketzin 115, E5 70, D4b 12, B4 6, B3 BASE 3, B3 P&M 3, D3 3. Nenhum caso exige PhreeqcRM para rodar o `.pqi`; só os *geradores* em Python exigem (seção 3.5).
2. **A diferença entre o CLI e os CSV da bateria é pequena, sistemática e de origem conhecida.** Casos sem química (C1, C3 linear, F3): iguais até a precisão de impressão (≤ 1·10⁻⁵). Casos de equilíbrio com `pitzer.dat`: CO₂ dissolvido +0,5 %, pH −0,003 a −0,013, m_sat da halita −1·10⁻⁴, y(H₂O), a_w e ρ ≤ 2·10⁻⁴. Casos de balanço e estequiometria (D1, D2b, D3, B5b, F4 e a varredura de 12 casos): ≤ 2·10⁻³. Extremos de T e P (35 °C/75 bar e 98 °C/265 bar): Δ de calcita +2,9 % e −3,4 %. **`phreeqc.dat` não reproduz a bateria** (m_CO₂ −1,8 a −5 %; Δ de calcita +27 % no BASE); use só `pitzer.dat`.
3. **A causa não é a versão do motor.** O IPhreeqc 3.7.3 (do `phreeqpy`) e o CLI 3.8.6, com o mesmo `pitzer.dat`, dão CO₂ = 0,834634 mol/kgw nos oito primeiros algarismos, contra 0,8303 da bateria. O deslocamento vem do arquivo de banco (o da bateria é o do PHREEQCi 3.9.0-17591, que não está nesta máquina).
4. **Mapeabilidade.** Forte: C1 (verificado rodando o saltfines), F3, C3 (lei linear), B5/F2b (frente de redissolução), A2/B1 (`c_s` e início da cristalização), A1 (`c_g`, `c_w`). Parcial: A3/C2/B4/C4/B3/D1/D3/D4/F4 (exigem casar `c_e`, `c_w` ou o inventário de mineral antes de comparar). Não mapeável: A4, B2, D2/D2b, D4b, F1, F2a, F5 e todo o grupo E (o saltfines não tem K(P), sais múltiplos, refluxo capilar, troca iônica, DLVO nem acoplamento por passo).
5. **Duas razões de escala, ambas calculadas em M3 (a de `c_w` foi reconfirmada aqui), decidem o que um teste pode afirmar**: o gás carrega a água ~50 vezes mais rápido no saltfines que no PHREEQC (c_w declarado 0,08 contra ~1,6·10⁻³ equivalente), e a capacidade de dissolução por volume poroso de salmoura está 8 a 12 vezes acima da física (c_e 0,015 contra 1,2–1,8·10⁻³). Comparar números absolutos sem casar esses grupos mede a calibração, não o código.

---

## 2. Método

- **Leitura.** `00_LEIAME_GERAL.md` inteiro (727 linhas) e os seis `LEIAME.md` (01–06), mais os `.pqi` de todos os casos citados e os cabeçalhos dos CSV.
- **Execução.** Para cada `.pqi`: cópia em diretório de rascunho, `DATABASE` trocado por `/usr/local/share/doc/phreeqc/database/<banco>.dat`, `phreeqc arq.pqi arq.pqo` com `OMP_NUM_THREADS=1`, leitura do `SELECTED_OUTPUT` (`.xls`) e comparação linha a linha com o CSV de `resultados/` (as tabelas têm o mesmo número de linhas nos 52 casos). Os CSV da bateria foram gravados pelo `rmrun.py` (PhreeqcRM 0.0.20) com 5 algarismos; o `.xls` do CLI também sai com 5 algarismos, de modo que 1·10⁻⁵ é o piso de comparação.
- **Métricas.** (i) desvio máximo normalizado por coluna, |local − bateria| / máx|bateria| (CSV completo); (ii) para os casos representativos, números derivados recalculados nas duas séries do mesmo modo (posição de frente, massa dissolvida, vazão de CO₂ por célula seca etc.), para que a diferença local–bateria não dependa do método de extração.
- **Ambiente.** PHREEQC 3.8.6 (7/1/2025), `/usr/local/bin/phreeqc`; Python do venv do Firedrake para a análise; nada instalado.

---

## 3. Reprodutibilidade local

### 3.1 Resultado por família

| Família | Casos | Diferença local − bateria (derivados do mesmo modo nas duas séries) |
|---|---|---|
| Sem química | C1 degrau e pulso, C3 taxa linear, F3 | C/C₀: 1,0·10⁻⁵ (degrau), 1,0·10⁻⁷ (pulso); Ca do C3 linear: 0; c e S do F3: 0 a 1·10⁻⁶ |
| Equilíbrio, `pitzer.dat`, 60 °C | A1, A2, A3, B1, B3, B5a, E1, E2 | m_CO₂ +0,42 a +0,59 % (0–5,7 m, 50–300 bar); pH −0,003 a −0,013; y(H₂O) −1·10⁻⁴; a_w −2·10⁻⁴; ρ +2·10⁻⁴; μ +6·10⁻⁴ (A1) |
| Sal e secagem | B1, B3, D1, D3, D2b, E5 | m_sat 6,2746 contra 6,2752 (−9,6·10⁻⁵); halita final idêntica a 4 algarismos; D3: intervalos entre células secas 7974,9 e 7954,0 mol nas duas séries; D2b: halita por célula igual a 3·10⁻³ mol |
| Calcita em equilíbrio | A3, C2, E1, E2, D4, D4b | Ca_eq BASE 0,03615 contra 0,03605 (+0,28 %); frente: 5,0420 contra 5,0279 células (+0,28 %); Δ de calcita A3 +0,24 % (BASE), +2,9 % (35 °C/75 bar), −3,4 % (98 °C/265 bar) |
| Cinética | C3 PK, C5 | Ca/Ca_eq na célula 1 +1,6 %; t63·A (A = 1) −2,6 % (BASE), +3,8 % (35 °C/75 bar), −10,7 % (98 °C/265 bar) |
| Finos | F4 (base e varredura de 12 casos) | porcentagens retida e de saída: ≤ 0,02 ponto percentual nos 12 casos; halita total 8,1826 contra 8,1956 mol (−0,16 %); saldo de calcita −0,108 contra −0,119 mol (a bateria já registra variação numérica de −0,113 a −0,119 entre casos) |
| `phreeqc.dat` | A1/A2/A3/B1 `_phreeqc`, F2a | m_CO₂ −1,8 % (0 m) a −5 % (5,7 m); Δ de calcita BASE +27 % (0,0441 contra 0,0348), PV para remover o cimento 166,7 contra 211,5; F2a: contorno I = CSC a 1,2 mm da bateria, frente de Ca 4 % mais próxima do poço |
| Divergência localizada | B4 água do mar, B2 In Salah, F5b | B4 Utsira em f = 0,99: CO₂ 1,38 contra 1,20 mol/kgw (+15 %), alcalinidade +16 % (sais múltiplos, sulfatos); F5b: SI de silicatos até 0,7 unidade (banco `phreeqc_rates.dat` diferente) |

### 3.2 Casos representativos, número a número

(*local → bateria*; todos *[local]* e *[bateria]* extraídos do mesmo modo.)

| Caso | Grandeza | Local | Bateria | Rel. |
|---|---|---|---|---|
| A1 BASE (150 bar, 2 m, gás úmido) | m_CO₂ (mol/kgw) | 0,82845 | 0,82418 | +0,52 % |
| | y(H₂O); g H₂O/kg CO₂ | 0,00692; 2,8522 | 0,00692; 2,8525 | −0,01 % |
| | pH; a_w | 2,883; 0,91298 | 2,8906; 0,91307 | −0,003; −0,01 % |
| C2 (fase CO₂ pura) | CO₂ montante / jusante (mol/kgw) | 0,83463 / 0,87132 | 0,83033 / 0,86691 | +0,52 / +0,51 % |
| | dCa; pH jusante | 0,03615; 4,7225 | 0,03605; 4,7353 | +0,28 %; −0,013 |
| | células dissolvidas, 20 VP, α = 0 / 0,02 | 5,0420 / 5,0865 | 5,0279 / 5,0722 | +0,28 % |
| | excesso por α_num (0,02 m), 20 VP | +0,88 % | +0,88 % | idêntico |
| C2 acelerado | células dissolvidas, 2 VP, α = 0 / 0,015 / 0,03 | 12,718 / 13,703 / 14,149 | 12,682 / 13,670 / 14,109 | +0,28 / +0,23 / +0,28 % |
| C3 linear | erro máx. em relação à analítica (células 2–50, calculado aqui com Ca_eq = 0,036053), Da = 0,1 / 1 / 10 | 1,1·10⁻⁴ / 9,0·10⁻⁵ / 2·10⁻⁹ (de Ca_eq) | os mesmos | 0 |
| C3 PK | Ca na célula 1 (mol/kgw), Da = 0,1 / 1 / 10 | 0,00515 / 0,01673 / 0,03556 | 0,00506 / 0,01646 / 0,03540 | +1,8 / +1,6 / +0,5 % |
| C4 | 1º shift sem gás nas células 10 / 25 / 50 (sim A) | 54 / 136 / 272 | 54 / 136 / 273 | −1 shift |
| | v_f/v = c_sat/(n_bolha + c_sat) | 0,18347 | 0,1825 | +0,5 % |
| B1 pitzer | m_sat; a_w na saturação | 6,2746; 0,73854 | 6,2752; 0,73856 | −9,6·10⁻⁵; −3·10⁻⁵ |
| | halita a 99 % (mol/kgw), 0,6 / 2 / 4,2 / 5,7 m | 0,5375 / 1,9375 / 4,1375 / 5,6375 | iguais | 0 |
| D1 | W em 40 d; halita em 40 d; S_s | 0,00199; 1,98750; 0,01487 | 0,00199; 1,98750; 0,01487 | 0 |
| D3 | CO₂ acumulado quando as células 1–3 secam (mol) | 8932 / 16907 / 24861 | iguais | 0 |
| | perda da célula 2 quando a 1 seca | 12,18 % | 12,19 % | −0,01 pp |
| B5b / B5c | v_f/v = Δc/(n + Δc) | 0,51659 / 0,61031 | 0,51663 / 0,61033 | −8·10⁻⁵ |
| | desvio de posição da frente (células) | 0,09–0,50 | 0,09–0,50 | < 0,002 |
| F3 V1 | c_saída/c₀; massa retida em 2 PV (g) | 1,8316·10⁻²; 6,98866 | iguais | 0 |
| F4 base (β = 5, λ = 2, r_fc = 100) | liberados / retidos / móveis (g) | 131,53 / 112,35 / 15,99 | 131,37 / 112,22 / 15,98 | +0,12 % |
| | fração retida; fração que sai pelo poço (por diferença) | 0,854; 0,0242 | 0,854; 0,0242 | < 0,01 pp |
| E5 (2 m) | início da halita; desligamento (< 1 % de água) | flush 186; 284 | flush 186; 284 | 0 |
| D4b | perda de calcita na célula 10 (mmol/dia) | −31,76 | −31,68 | +0,25 % |
| D4 | saldo de calcita nas células secas (mmol) | +4,515 | +4,496 | +0,4 % |

### 3.3 Causa do deslocamento de +0,5 % em CO₂

1. *Experimento de versão* [local]: SOLUTION NaCl 2 m, 60 °C, 148,04 atm, `EQUILIBRIUM_PHASES CO2(g) 2.1704`. IPhreeqc 3.7.3 (biblioteca do `phreeqpy`, com uma cópia do `pitzer.dat` sem os blocos `GAS_BINARY_PARAMETERS` e `MEAN_GAMMAS`, que ele não lê) e CLI 3.8.6 (mesma cópia): TOT("C(4)") = 0,8346340 e 0,8346340. A versão do motor não explica a diferença.
2. O deslocamento é uniforme: +0,50 a +0,54 % de 0 a 5,7 m e +0,42 a +0,59 % de 50 a 300 bar (A1 pitzer), equivalente a Δlog K ≈ +0,002 na constante CO₂(g) = CO₂(aq); o fator φ_CO₂ de Peng-Robinson é idêntico (0,52924) e y(H₂O) também. O pH cai de 0,003 a 0,013 pelo mesmo motivo.
3. Terceira fonte: a tabela versionada do saltfines (`brine_50C_150bar_pitzer.json`, gerada por `phreeqpython` de versão não registrada) dá 1,2577 mol/kgw em água pura a 50 °C e `log10 p = 2,17609`; o CLI dá 1,2613 (+0,29 %). A m_sat sem CO₂ a 50 °C/148,04 atm é 6,3175 contra 6,3179 do JSON (−6,5·10⁻⁵). As três fontes concordam em 0,6 %, no pior caso.
4. **Conclusão operacional:** para comparar o saltfines com a bateria, trate +0,5 % em CO₂ e +0,3 % em Ca_eq como incerteza de banco, não como erro. Tolerâncias sugeridas para números que dependem só de `pitzer.dat` no CLI: 1 % em CO₂, Ca_eq, Δ de calcita; 0,1 % em m_sat, a_w, ρ, y(H₂O); 3,5 % nos pares 35/75 e 98/265. O `phreeqc.dat` do CLI (22/05/2024, com o salting-out de Rumpf e o dímero (CO₂)₂, segundo M3 §4) não reproduz o da bateria e não serve de sensibilidade equivalente.

### 3.4 Tempos e avisos

Tempos medidos com os 52 casos disparados juntos (20 processos simultâneos, 24 CPUs):

| Faixa de tempo | Casos |
|---|---|
| < 1 s | A1–A4, B1, B2, B3 BASE/Snøhvit/P&M, B4, B5, B6, E6, F1, F5a/b |
| 1–5 s | C1 (2,5–2,8 s), C4 (1,8), D1 (1,9), D3 (1,5), E1 (1,3), E5 (2,0), F2a (1,5), F3 (4,3), F4 (2,5), B3 Ketzin (3,7), D4 (3,2), E2 Cr 0,5–2 (3,2–5,0) |
| 5–12 s | C2 (9,4), C2 acelerado (6,3), C3 (8,5; 10,1), C5 (7,6), D2 (5,3), D2b (11,4), D4b (5,4), F2b (5,1), E2 Cr 5 (7,1) |

Com o `m2_rodar_bateria_local.py` (16 processos), os 52 casos terminam em 10,6 s de relógio. Os WARNING de D4, B3 Ketzin e E5 são os "Maximum iterations exceeded… Trying smaller step size" que a bateria já descreve (o PHREEQC reduz o passo e segue).

### 3.5 O que precisa de PhreeqcRM e o equivalente em CLI

| Item | Precisa do PhreeqcRM? | Equivalente puro-CLI |
|---|---|---|
| Os 52 `.pqi` | não | rodados aqui |
| Geradores `*_gera_*.py`, `G*_comum.py`, `rm_util.py`, A1/A2/A3/A4 `*.py`, A5 `A5_tabelas_lookup.py`, `C*_analise.py`, `D1/D2_varredura*.py`, `F*_gerar_pqi.py`, `F4_varredura.py`, `E*.py` | sim (`import phreeqcrm` ou `rmrun`) | os `.pqi` que eles geram estão em disco e rodam; a varredura F4 foi refeita sem PhreeqcRM trocando `-parms` (seção 3.6) |
| `C1_fem_referencia.py` (DG0 implícito de referência) | não, só `numpy` | rodado: variância = 2·α_num·v·t com erro ≤ 2·10⁻¹⁵ |
| `D3_analise_frente.py`, `A1_ref_spycher_pruess.py`, `A5_consulta_tabela.py` | não, só `numpy` | usáveis; as tabelas A5 (`tabelas/*.csv`) existem prontas |
| E1 (FEM explícito Cr = 1 + PhreeqcRM) | sim | `E1_advection_ref.pqi` (ADVECTION) cobre a referência; o acoplamento em si não tem equivalente CLI |
| E2/E3/E4/E6 (SNIA, SIA, regras de interface, BMI) | sim | só o lado PHREEQC (`E2_transport_Cr*.pqi`); o laço SNIA/SIA exige RM ou IPhreeqc com acoplamento manual |
| E5 com desligamento e `StateApply` | sim | `E5_dryout_batch_ref.pqi` (lote com GAS_PHASE nova a cada flush) rodou; ele não exercita o desligamento |
| A5 regenerar as tabelas | sim (`A5_tabelas_lookup.py`) | refazer com o CLI é possível (um `.pqi` por ponto), custo ~1,2 ms por célula |

### 3.6 Varredura F4 sem PhreeqcRM

Os 12 casos de `F4_varredura.csv` foram refeitos pelo CLI, trocando em cópias de `F4_prototipo_sal_finos.pqi` as duas linhas `-parms 2e-07 7.13 <r_fc>` e `-parms <λ> 5.787037e-06 <β>`. Fração retida e fração que sai pelo poço (por diferença liberados − retidos − móveis) diferem da bateria em ≤ 0,02 ponto percentual; liberados, retidos e móveis em ≤ 0,12 %. A "saída medida no efluente" da bateria não é recuperável do `.xls` (a bateria somou o Fn da célula 1 a cada shift; aqui o `-punch_frequency` é 10).

---

## 4. Convenções que o mapeamento exige

1. **Banco:** só `pitzer.dat`. **Pressão:** 150 bar = 148,04 atm; `EQUILIBRIUM_PHASES CO2(g)` recebe `log10(P_atm)` = 2,1704 (pressão parcial; o PHREEQC aplica Peng-Robinson). Passar 150 em atm (151,98 bar) muda o CO₂ em +0,25 % (M3 §5.2).
2. **Cenário da bateria ≠ cenário do saltfines.** Bateria: 60 °C, NaCl 2,0 m (≈ 10,5 %p), φ = 0,20, S_wr = 0,30, calcita 5 %vol. Saltfines (M3): 50 °C, 150 bar, ω₀ = 13 %p (2,557 m), φ = 0,30, s_wr = 0,558. Os pares T/P da bateria são 35/75, 50/120, 60/150, 98/265; **50/150 não existe**. Comparações quantitativas exigem reexecutar o `.pqi` no cenário do saltfines (os geradores aceitam T e P; as cópias em CLI aceitam edição direta de `temp`, `pressure` e do alvo `CO2(g)`).
3. **PV.** A bateria usa três PV (poro total φ·V; PV de gás = 70 % do poro; massa de CO₂ por kg de água). O saltfines usa `PVI = u t/(φ L)` (1 unidade de tempo = 1/30 PVI). Compare em **massa ou volume de CO₂ por volume de água residual**, não em PV sem definir (bateria §4.5).
4. **Tempo e posição.** TRANSPORT do PHREEQC: célula i após n shifts = média de célula em t = n·dt, centro em (i − ½)·dx; efluente em t = (n + ½)·dt; na cinética o valor impresso é o da *face de saída* (célula 1 recebe meio passo). DG0 implícito: efluente da célula N no passo n em t = (n − ½)·dt (bateria §7).
5. **Dispersão numérica.** α_num = dx(1 + Cr)/2 (2º momento exato). Cr do saltfines por fase: `Cr_l = u_l dt/(φ S_l dx)`, com velocidade intersticial do líquido `u (1 − f)/(φ S_l)`; em salmoura monofásica, `Cr = u dt/(φ dx)`.

---

## 5. Âncoras numéricas para o saltfines (50 °C, 148,04 atm, `pitzer.dat`, CLI 3.8.6)

Cálculos novos [local]/[cálc.], complementares a M3 (que traz `c_s`, `c_g`, `c_e`, `gamma_diss`). Arquivos em `scratchpad/m2/extra/` (efêmero; os `.pqi` são curtos e se refazem em minutos).

| Grandeza | Valor | Observação |
|---|---|---|
| m_sat da halita, sem CO₂ | 6,3175 mol/kgw = 26,965 %p; ρ 1,1935; a_w 0,7457 | JSON do saltfines: 6,31791; 26,967 %p |
| m_sat da halita, com CO₂(g) a 148,04 atm | 6,1909 mol/kgw = 26,569 %p; CO₂ 0,4374 mol/kgw | o CO₂ reduz m_sat em 2,0 % |
| Aquífero 13 %p = 2,557 m, saturado de CO₂ (fase pura) | m_CO₂ 0,8050; pH 2,80; a_w 0,8914 | a_w sem CO₂ 0,9094 (igual ao README do `chemistry/`) |
| Gás úmido, 2,557 m | y(H₂O) = 0,00562; 2,313 g H₂O/kg CO₂; V_m = 66,27 cm³/mol; ρ_gás (PR) 662 kg/m³; m_CO₂ = 0,8002 | Peng-Robinson; Span-Wagner indisponível (CoolProp ausente) |
| Água em volume líquido por volume de gás | 0,00562 · 18,015/66,27 = 1,53·10⁻³ | M3 §6.4 obtém 1,56·10⁻³ (outro V_m); declarado 0,08: razão ≈ 51 |
| f* (fração evaporada ao atingir c_s) | massa de água: 1 − 2,557/6,3175 = 0,595 (0,587 com CO₂); volume de salmoura: 0,562; saltfines declarado: 1 − 0,13/0,26 = 0,500 | M3 §6.2 |
| Variação de y(H₂O) com a salinidade | água pura 0,00619; 2,557 m 0,00562; 6,0 m 0,00469 | −17 % do aquífero a 6,0 m (a_w 0,891 → 0,749); `c_w` constante ignora isso |

---

## 6. Catálogo

Convenção em cada ficha: **Calcula**, **Condições**, **Números**, **Arquivos** (relativos a `CCS_Injetividade/`), **Grupo adimensional**, **Mapeamento** com a classificação *forte*, *parcial* ou *não mapeável*. Vocabulário do saltfines: campos C, Y, A, M, P, Sa, Sf, D, N (`equations.py`); taxas `cry`, `dis_susp`, `dis_ret`, `ret_salt`, `ret_fines`, `r_d`, `fines_release`, `detach` (`kinetics.py`); fechamentos `c_g`, `c_w`, `c_s`, `c_e`; flash em `state.py`.

### 6.1 Grupo 01 — equilíbrio CO₂–salmoura–minerais (0D)

#### A1 — solubilidade do CO₂, água no CO₂, pH, a_w, ρ, μ · **forte para `c_g` e `c_w` como entradas; sem dinâmica**
- **Calcula:** m_CO₂ (TOT("C(4)")), x e X do CO₂, y(H₂O), g H₂O/kg CO₂, φ_CO₂, pH, a_w, ρ e μ da salmoura com e sem CO₂; fechamento y = y₀·a_w/a_w0.
- **Condições:** grade de 300 pontos (T = 35–100 °C × P = 50–300 bar × NaCl = 0–5,7 m), `pitzer.dat` e `phreeqc.dat`; 8 cenários de campo; 64 pontos experimentais em água pura.
- **Números** *[bateria]* (BASE): m_CO₂ 0,824 mol/kgw; y(H₂O) 0,00692 (2,85 g/kg); pH 2,89; a_w 0,913; ρ 1,0655 kg/L; μ 0,612 mPa·s. Faixa: m_CO₂ 0,170–1,512; fechamento y₀·a_w/a_w0 com erro ≤ 1,19 %. *[local]* acima (seção 3.2). Contra experimentos: erro médio de 1,8 % em x_CO₂ e 8,3 % em y(H₂O) (viés +13,8 % a 75 °C).
- **Arquivos:** `01_*/A1_solubilidade_CO2_60C.pqi` (+`_phreeqc`), `A1_cenarios_campo.pqi`; `resultados/A1_*_rmrun.csv`, `A1_grade_CO2_salmoura.csv`.
- **Grupo:** `c_g,fís = χ` (volume de CO₂ dissolvido por volume de salmoura) e `c_w,fís = y·V_água/V_gás`; janela bifásica `a = 1 − c_w − c_g`.
- **Mapeamento:** `c_g` e `c_w` são parâmetros, não resultados: a comparação é uma *calibração*. Declarado/físico (M3): `c_g` 0,16 contra 0,026–0,049 (3,3 a 6,1 vezes); `c_w` 0,08 contra 1,5–1,7·10⁻³ (~51 vezes). ρ e μ da salmoura (1,06; 0,61 mPa·s a 60 °C) comparam com `visc_water = 0,55`; o PHREEQC não calcula μ do CO₂, então `visc_gas` não é mapeável.

#### A2 — halita: m_sat(T, P), com e sem CO₂; V_sal/V; S_s,max · **forte para `c_s`; parcial para o teto de sal**
- **Calcula:** m_sat, w_sat, c_sat, a_w na saturação, ρ; volume de halita por litro de salmoura seca; S_s,max = S_wr·V_sal/V; f_evap no início da halita.
- **Condições:** T = 25–120 °C, P = 1, 150, 300 bar; com CO₂ só a 150 e 300 bar; `pitzer.dat` e `phreeqc.dat`.
- **Números** *[bateria]* (60 °C/150 bar): m_sat 6,395 (sem CO₂), 6,275 (com CO₂, −1,9 %); c_sat 324/314 kg/m³; a_w sat 0,739; V_sal/V = 0,0153 (0,6 m), **0,0501 (2 m)**, 0,1013 (4,2 m), 0,1339 (5,7 m); S_s,max (S_wr = 0,3) = 0,0150 no BASE. De 1 a 300 bar: +1 %. *[local]*: m_sat −9,6·10⁻⁵ (com CO₂) e 0 (sem CO₂); a_w sat idêntica a 10⁻⁴.
- **Arquivos:** `A2_solubilidade_halita.pqi`, `A2_volume_sal_secagem.pqi`; `resultados/A2_*.csv`.
- **Grupo:** `f* = 1 − m₀/m_sat`; `S_s,max = S_wr·V_sal/V_salmoura`.
- **Mapeamento:** `c_s` (fração volumétrica de cristal, M3 §6.1: 0,14866 contra 0,26 declarado) e `omega_0` (0,06513 contra 0,13) são casados por conversão direta. O teto de sistema fechado `S_s,max` não é saída do saltfines (o sal que chega com a salmoura se soma); serve como cota inferior do sal nas células secas, `Sa ≳ φ·ω₀·s_wr`, a conferir [código, não rodado].

#### A3 — capacidade de dissolução de calcita e dolomita · **parcial (casar `c_e`, `gamma_diss` e o inventário de mineral)**
- **Calcula:** Δ = Ca(fim) − Ca(pré-injeção), ΔV por litro de salmoura, Δφ por PV, PV para remover 5 %vol, v_f/v = Δ/(n + Δ).
- **Condições:** pré-injeção em equilíbrio com calcita e log pCO₂ = −1; depois CO₂ a P; 204 casos × 2 bancos.
- **Números** *[bateria]* (BASE): Δ_calcita 0,0317 mol/kgw (dolomita 0,0162); ΔV = 1,08 cm³/L; Δφ = 2,16·10⁻⁴ por PV; **232 PV** para remover 5 %vol; v_f/v = 1/233; pH 6,70 → 4,73; faixa 0,012–0,036 (189 a 385 PV). Banda `pitzer`/`phreeqc` de 0,94–1,26. *[local]*: Δ 0,03173 (+0,24 %); PV 231,4; dolomita 0,01654 (+1,9 %); 98 °C/265 bar −3,4 %.
- **Arquivos:** `A3_capacidade_carbonatos.pqi` (+`_phreeqc`); `resultados/A3_*.csv`.
- **Grupo:** `PV_rem = D_max/(volume de rocha dissolvida por PV de salmoura)`; `v_f/v = Δ/(n + Δ)`.
- **Mapeamento:** no saltfines, `c_eq = c_e·χ/c_g` e `D_max = φ_max − φ₀ = (phi_max_ratio − 1)·φ₀ = 0,015` (bulk). Com `c_e = 0,015` e `gamma_diss = 0,042` [código], dissolver `D_max` exige `D_max/(φ c_e/γ) = 0,14` PV (se a criação de poro é soluto/γ) ou `D_max/(φ c_e) = 3,3` PV (se é o soluto), contra 232 PV na bateria. Interpretação de `gamma_diss` em M3 §6.6. **Valor físico de `c_e`: 1,25–1,84·10⁻³ (calcita/dolomita, dois bancos; M3 §6.5).**

#### A4 — efeito da pressão (-Vm) na solubilidade · **não mapeável**
- **Calcula:** m(P)/m(1 bar) para calcita, gipsita, anidrita, halita, quartzo. **Números:** ±30 bar mudam a solubilidade ≤ 1,6 % (calcita fechada ×1,085 a 150 bar; halita ×1,005). **Arquivo:** `A4_efeito_pressao.pqi`.
- **Mapeamento:** o saltfines não tem K(P); o resultado só justifica que `c_s`, `c_e` fiquem constantes em ±30 bar.

#### A5 — tabelas de consulta · **dado de entrada, não de validação**
- **Calcula:** 2420 linhas (CO₂-salmoura) e 340 (halita), 35–100 °C × 50–300 bar × 0–6 m; interpolação em log₁₀. **Números:** BASE m_CO₂ 0,8242, y 0,00692; erro de interpolação ≤ 0,21 % (m_CO₂, grade fina), 5,7 % em y(H₂O) perto do ponto crítico. **Arquivos:** `tabelas/A5_*.csv`, `A5_consulta_tabela.py`.
- **Mapeamento:** o saltfines mantém `c_g`, `c_w`, `c_s` constantes (M3 §6.3–6.4: `c_g` cai 50 % e `c_w` 18 % entre o aquífero e a saturação). A5 é a fonte para dizer *quanto* cada fechamento varia ao longo do caminho de evaporação, não um teste.

### 6.2 Grupo 02 — secagem e sal (0D)

#### B1 — evaporação de NaCl por remoção de água · **forte para início e curva da cristalização (grupo f*); parcial para valores**
- **Calcula:** halita(f), a_w, pH, CO₂ dissolvido, V_sal, f* = 1 − m₀/m_sat, com `REACTION H2O -1` e CO₂(g) presente.
- **Condições:** 60 °C, 148,04 atm, 0,6/2,0/4,2/5,7 m; `pitzer.dat` e `phreeqc.dat`; 51 passos até f = 0,99.
- **Números** *[bateria]*: f* = 0,904 / **0,681** / 0,331 / 0,092; halita(f) = m₀ − m_sat(1 − f) com erro < 10⁻³ mol/kgw; a_w de 0,913 a 0,739; `phreeqc.dat`: m_sat +2,3 %, a_w sat +4,9 %. *[local]*: m_sat 6,2746 contra 6,2752; halita a 99 % idêntica; CO₂ inicial +0,5 %.
- **Arquivos:** `B1_evap_NaCl_pitzer.pqi`, `B1_evap_NaCl_phreeqc.pqi`; `resultados/B1_evap_*.csv`, `B1_resumo.csv`.
- **Grupo:** `f*`; inclinação `dhalita/df = m_sat`.
- **Mapeamento:** no saltfines, a cristalização é `cry = max(Ψ, 0)/τ_s` com `Ψ = φ(Y − c_s S_l)`: no limite de relaxação rápida o início ocorre em `S_l = Y/c_s`, `f* = 1 − ω₀/c_s` (declarado 0,500; físico 0,562 em volume de salmoura; 0,595 em massa de água) [M3, cálc.]. A curva linear `Sa(f)` e a conservação `Y + A + Sa` são verificáveis numa célula que seca (série temporal de uma célula da zona seca). O valor muda 20 % entre as convenções: o teste deve declarar qual compara.

#### B2 — secagem de salmouras reais (Ketzin, In Salah, água do mar, P&M) · **não mapeável**
- **Calcula:** sequência de sais e volume final, para salmouras multicomponentes. **Números:** Ketzin: celestita, gipsita (f = 0,02), anidrita (0,26), halita (0,30), 105 cm³/L; água do mar: gipsita (0,62) a halita (0,91), 14 cm³/L; In Salah (CaCl₂) só seca até f = 0,84. **Arquivos:** `B2_secagem_*.pqi`, `resultados/B2_*.csv`. *[local]*: rodam, com desvio máximo em calcita e celestita (traços).
- **Mapeamento:** o saltfines tem um sal único. O `chemistry/README.md` registra a evaporação da água do mar como "próximo estágio".

#### B3 — pacotes de CO₂ seco: quanto CO₂ seca a salmoura · **parcial (grupo S_l/c_w, com viés de a_w conhecido)**
- **Calcula:** kg de CO₂ por kg de água até o início da halita e até 99 % de secagem; H₂O/CO₂; PV de CO₂.
- **Condições:** BASE, P&M (50 °C/120 bar, 5,7 m), Ketzin sem SO₄, Snøhvit (98 °C/265 bar, 2 m, salinidade hipotética); GAS_PHASE com CO₂(g) e H₂O(g) renovada a cada pacote.
- **Números** *[bateria]*: BASE **391** kg/kg (256 até a halita) = 179 PV (Span-Wagner); P&M 603 (269 PV); Snøhvit 143 (62 PV); Ketzin ~1503 (até f = 0,97); H₂O/CO₂ cai de 0,00693 a 0,00559; secar custa 12–13 % mais que 1/w₀ nas salmouras de 2 m. *[local]*: f final, w₀ e H₂O/CO₂ iguais a ≤ 3,2·10⁻⁴ nos quatro cenários; o cronograma de pacotes é o mesmo por construção (as colunas de CO₂ acumulado coincidem); CO₂ dissolvido inicial de −0,3 % (Ketzin) a +1,3 % (Snøhvit, 98 °C/265 bar).
- **Arquivos:** `B3_pacotes_CO2_*.pqi`; `resultados/B3_*.csv`, `B3_resumo.csv`.
- **Grupo:** `PV_gás por PV de salmoura residual = S_l/c_w` (saltfines: 0,558/0,08 = 7,0 por domínio inteiro) contra `1/w₀` mol de CO₂ por kg de água (PHREEQC: 391 kg/kg ≈ 161–179 PV de poro).
- **Mapeamento:** o saltfines usa `w_g = min(c_w, 1 − z)` (constante): ele não reproduz o *aumento de 12–13 %* de CO₂ necessário quando a_w cai de 0,91 para 0,74 (efeito de a_w, fora do modelo, M3 §9). Isto é uma diferença de formulação a documentar, não um erro a corrigir. Com `c_w` físico a evaporação desacelera ~51 vezes.

#### B4 — chegada do CO₂ e secagem em volume fechado, com calcita · **forte no invariante (saldo de cimento ≈ 0)**
- **Calcula:** dissolução de calcita na chegada do CO₂ e reprecipitação ao secar; saldo = +ALK₀·W₀/2.
- **Números** *[bateria]*: BASE chegada −0,0317, saldo final **+0,0043 mol/kgw** (+1,8·10⁻⁴ do cimento de 24,3 mol/kgw); Ketzin +0,0005; água do mar −0,0044 (Ca vai para sulfatos). *[local]*: BASE −0,03176 e +0,00430; Ketzin −0,0264 (chegada, +6 %) e +0,00050; água do mar −0,00526 (19 % maior em módulo, número pequeno), com CO₂ +15 % em f = 0,99.
- **Arquivos:** `B4_calcita_chegada_secagem.pqi`; `resultados/B4_calcita.csv`, `B4_resumo.csv`.
- **Mapeamento:** o saltfines declara, em `kinetics.py`, que o mesmo termo `r_d` dissolve (`drive > 0`) e reprecipita (`drive < 0`, quando `S_l → 0` e `M > 0`). O teste é um invariante: numa célula que seca por inteiro, `D(final) ≈ D(antes)` (resíduo ≲ 2·10⁻⁴ do inventário). Mapeia a *sinalização*, sem comparar valores. A parcela ALK₀ não existe no saltfines.

#### B5 — reumedecimento: capacidade e frente de redissolução da halita · **forte (grupo Δc/(n + Δc)), com condição inicial adaptada**
- **Calcula:** B5a: PV de líquido para redissolver S_s = 0,015/0,04/0,10/0,20; B5b/B5c: TRANSPORT 1D, 20 células de 0,05 m, halita 4,0 mol/kgw por célula, entra salmoura 2 m (B5b) ou água doce 0,01 m (B5c), ambas saturadas de CO₂.
- **Números** *[bateria]*: v_f/v = **0,5166** (2 m) e **0,6103** (água doce); frente numérica a < 1 célula da analítica; B5a: salmoura 2 m 0,14 PV (S_s = 0,015) a 1,87 PV (0,20); água doce 1,24 PV (0,20). *[local]*: 0,51659 / 0,61031; desvios de posição 0,09–0,50 célula (iguais).
- **Arquivos:** `B5a_capacidade_redissolucao.pqi`, `B5b_frente_halita_salmoura.pqi`, `B5c_frente_halita_agua_doce.pqi`; `resultados/B5*.csv`.
- **Grupo:** `v_f/v = Δc/(n + Δc)`, `Δc = m_sat − m_entrada`.
- **Mapeamento:** no saltfines, `Y` entra com valor 0 (`inlet` da linha Y) e `dis_susp/dis_ret` redissolvem quando `Ψ < 0`. Com `Sa` inicial uniforme (condição inicial a adaptar em tempo de execução, documentada), a frente de redissolução em salmoura monofásica (`c_inlet < c_g`) tem velocidade `(c_s S_l)/(Sa/φ + c_s S_l)` no limite τ_s → 0 [cálc., a verificar]. B5c (entrada sem sal) é o caso natural; B5b exige `Y_in ≠ 0`.

#### B6 — ficha de referência por cenário (13 linhas) · **parcial (tabela de fechamentos por cenário)**
- **Calcula:** CO₂ dissolvido, y(H₂O), pH, ρ, μ, m_sat, f*, V_sal, S_s,max, kg de CO₂ por kg de água, PV, raio seco R_d = √(M_CO₂ w/(π h φ S_w ρ_w)); comparação com Pruess & Müller (2009) e Zeidouni (2009).
- **Números** *[bateria]*: BASE 0,824; 2,85 g/kg; m_sat 6,275; f* 0,681; 50,1 cm³/L; 0,0150; 388 kg/kg; 178 PV; R_d = 17,1 m (1 ano), 54,1 m (10 anos). P&M eq. 6: 0,137 contra 0,134 (−1,9 %); Zeidouni eq. 14: 0,038 contra 0,0382. *[local]*: coluna mais afastada é a viscosidade (2,4 % do máximo da coluna; causa não isolada), seguida de pH (1,1·10⁻²) e CO₂ (1,0·10⁻²).
- **Arquivos:** `B6_ficha_cenarios.pqi`, `resultados/B6_ficha_cenarios.csv`, `B6_comparacao_literatura.csv`.
- **Mapeamento:** serve para dizer qual valor de `c_g`, `c_w`, `c_s` corresponde a cada T, P e salinidade, e para o teste "S_s ≤ S_w,eff·V_sal/V sem refluxo" (bateria §6, N3). R_d é balanço de massa 1D radial; o saltfines 1D linear só compara o análogo `x_seco/L = PVI·c_w/S_l,res`.

### 6.3 Grupo 03 — transporte reativo 1D (TRANSPORT)

#### C1 — traçador, degrau e pulso: dispersão numérica do DG0 implícito · **forte (verificado rodando o saltfines)**
- **Calcula:** efluente e perfis de um soluto conservativo, com α = 0, 0,015, 0,020 e 0,030 m (= α_num para Cr = 0,5, 1, 2); implementação de referência do DG0 implícito (`C1_fem_referencia.py`).
- **Condições:** 50 células × 0,02 m, v = 10⁻⁴ m/s, `-time_step 200 s`; Br 10⁻³ em NaCl 2 m; `pitzer.dat` (sem influência).
- **Números** *[bateria]*: variância do DG0 / (2 α_num v t) = 1,000000 (erro < 10⁻¹⁴); erro RMS FEM × PHREEQC(α_num) no perfil do degrau 0,0087 / 0,012 / 0,018; tempo médio de chegada L/v = 10 000 s; var_t FEM/PHREEQC/teórica 3,00/2,92/3,00 (Cr 0,5; 10⁶ s²). *[local]*: C/C₀ idêntico (≤ 1·10⁻⁵); `C1_fem_referencia.py` roda e dá erro ≤ 2·10⁻¹⁵.
- **Arquivos:** `C1_tracador_degrau.pqi`, `C1_tracador_pulso.pqi`, `C1_fem_referencia.py`, `C1_compara.py`; `resultados/C1_*.csv`.
- **Grupo:** `α_num = dx(1 + Cr)/2`, `σ² = 2 α_num v t`.
- **Mapeamento:** *[saltfines rodado]* o campo `C` em salmoura monofásica é um traçador: com `c_inlet = 0,10 < c_g`, `c_e = 0`, `alpha_diss = 0`, `sigma_ai = 0`, 200 células, `dt` fixo em 0,02 e 0,1 PVI, o perfil de `C` tem variância 5,666666665 contra `2 α_num v t` = 5,666666667 (α_num = dx(1 + Cr)/2, dx = 0,5, Cr = u dt/(φ dx) = 0,1333; v t = 10). Sem alterar o modelo nem o `inlet`. **É o primeiro teste da escada.**

#### C2 — frente de dissolução de calcita em equilíbrio e efeito químico da dispersão numérica · **parcial (casar `c_e` e o inventário)**
- **Calcula:** posição da frente de dissolução, patamares de pH, Ca e C, excesso de calcita dissolvida por α_num ("corrosão de mistura").
- **Condições:** BASE, calcita 7,13 mol/kgw (5 %vol, S_w = 1), 1000 shifts (20 VP); acelerado (0,25 mol/kgw, 100 shifts), α = 0, 0,015, 0,020, 0,030.
- **Números** *[bateria]*: dCa = 0,03605; v_f/v = **0,00503**; 5,028 contra 5,031 células (−0,06 %); acelerado 12,68 contra 12,60 (+0,6 %); excesso por dispersão em 2 VP: +6,9 / +7,8 / +9,2 %. *[local]*: dCa 0,03615; v_f/v 0,005045; 5,0420 células; excesso a 2 VP no acelerado +9,1 %, igual ao da bateria.
- **Arquivos:** `C2_frente_calcita_eq*.pqi`, `C2_analise.py`; `resultados/C2_*.csv`.
- **Grupo:** `v_f/v = Δ/(n + Δ)`; excesso por dispersão ∝ `α_num·curvatura de Ca_eq(pCO₂)`.
- **Mapeamento:** em `kinetics.py`, `c_eq = c_e χ/c_g` é *linear* em χ (e em S_l); a "corrosão de mistura" da bateria vem da concavidade de Ca_eq(pCO₂). Logo o saltfines *não deve* mostrar o excesso de +7,8 % em 2 VP: previsão a testar [código, não rodada]. A velocidade da frente depende de `c_e` e do inventário (`D_max`), ver A3. `eps_diss = 15` torna a reação lenta (Da por célula 0,002, seção 7): o limite de equilíbrio da bateria só se aproxima com `eps_diss` muito menor.

#### C3 — frente de calcita cinética (Da = 0,1, 1, 10 por célula) · **forte (lei linear), parcial (lei PK)**
- **Calcula:** perfil estacionário de Ca perto da entrada, comprimento de reação, erro do DG0 com Da ≥ 1.
- **Condições:** 50 × 0,02 m; lei linear `r = k(Ca_eq − Ca)` (k = 5·10⁻⁴, 5·10⁻³, 5·10⁻² s⁻¹) e lei PK sem termo P_CO₂ (A = 0,2093, 2,093, 20,93 m²/kgw).
- **Números** *[bateria]*: linear: Ca(i) = Ca_eq(1 − e^(−Da i)) na face de saída com erro ≤ 1,05·10⁻⁴; DG0: déficit (1 + Da)^(−i), L_r +4,9 % (Da = 0,1), +44 % (1), 4,2× (10); regra Da ≲ 0,3. *[local]*: linear idêntico (0); PK +1,6 % na célula 1, +0,28 % no patamar.
- **Arquivos:** `C3_taxa_linear.pqi`, `C3_frente_calcita_cinetica.pqi`, `C3_analise.py`; `resultados/C3_*.csv`.
- **Grupo:** `Da = (dx/v)/τ`; `L_r = v τ`.
- **Mapeamento:** `M` do saltfines obedece `φ dM/dt = φ(c_eq S_l − M)/ε`, ou seja, uma relaxação linear de tempo ε, o análogo exato de `C3_taxa_linear` (Ca_eq ↔ c_eq S_l). O mesmo vale para a cristalização (`Y → c_s S_l` com τ_s) e para a captura (`F3`). Com os padrões: Da_cris = (φ dx/u)/τ_s = 0,03/0,2 = 0,15; Da_diss = 0,03/15 = 0,002. O teste do erro (1 + Da)^(−i) exige `eps_diss` ou `tau_salt` ajustados para Da ≈ 0,1–10.

#### C4 — dissolução de CO₂ residual por salmoura fluindo · **parcial (exige `s_gr > 0` e condição inicial)**
- **Calcula:** frente de desaparecimento do gás residual, C na saída, balanço de CO₂; P uniforme e gradiente 150 → 140 bar.
- **Condições:** S_gr = 0,20 (hipótese), n_bolha = 3,715 mol/kgw, salmoura de entrada sem CO₂; 300 shifts.
- **Números** *[bateria]*: **4,48 VP por célula**; v_f/v = **0,1825**; gás some no shift 273 (analítico 274); com gradiente: exsolução (3,729 → 3,813 mol/kgw), 278 shifts. *[local]*: shift 272 (RH 272,5) e 277 com gradiente; v_f/v 0,18347 (+0,5 %, igual ao deslocamento de c_sat).
- **Arquivos:** `C4_dissolucao_CO2_residual.pqi`, `C4_analise.py`; `resultados/C4_*.csv`.
- **Grupo:** `v_f/v = (c_sat − c_in)/(n_bolha + c_sat − c_in)`.
- **Mapeamento:** `Params.s_gr` e `c_inlet` são livres; `C(0)` é nulo e exige adaptação. Com `c_g = 0,16` a capacidade de dissolução de CO₂ por volume poroso é 6 vezes a física (A1), o que muda `n_bolha/c_sat` em proporção.

#### C5 — cinética da calcita em batch, mapa de Damköhler · **calibração (não validação)**
- **Calcula:** t63, t90 (PK e PWP) por A, T/P, salinidade; L_r(r) para 1 Mt/ano. **Números** *[bateria]*: t63·A = 419 s·m²/kgw (BASE); PWP 30–100× mais rápida; L_r = 0,35 m·(1 m/r)·(1 m²/kgw)/A. *[local]*: A·t63 408,6 (−2,6 %), 989 (+3,8 %, 35/75), 135 (−10,7 %, 98/265).
- **Arquivos:** `C5_cinetica_batch.pqi`, `C5_mapa_damkohler.py`. **Mapeamento:** converter ε_diss (15 unidades de tempo) em segundos exige L e u físicos; é uma relação a escolher, não um teste.

### 6.4 Grupo 04 — mecanismos de dryout (1D)

#### D1 — salmoura residual imóvel secando · **parcial (célula fechada)**
- **Calcula:** halita(W) = máx(0, n_NaCl − m_sat W) numa célula `diffusion_only` com evaporação cinética; S_s ≤ c₀W₀.
- **Números** *[bateria]*: m_sat 6,2752; início da halita com 68,1 % da água evaporada (dia 7); erro da halita < 2·10⁻⁸ mol; S_s final 1,49 % (máx. 1,50 %); varredura 0,46–4,00 % do poro. *[local]*: idêntico (halita 1,98750; S_s 0,01487).
- **Arquivos:** `D1_salmoura_imovel_secando.pqi`, `D1_varredura_salinidade_TP.py`; `resultados/D1_*.csv`.
- **Mapeamento:** o saltfines não tem célula isolada; a cota é o "sal que a célula tinha". O análogo é `Sa_max ≈ φ·ω₀·s_wr` por volume total: 0,3 · 0,13 · 0,558 = 0,0218 com `omega_0` declarado, 0,0109 com o calibrado `omega_0 = 0,06513` [cálc., a confirmar rodando]. Em fração do poro: a bateria dá 1,5 % (S_wr = 0,30, 2 m); o saltfines, com `s_wr = 0,558`, daria 7,3 % (declarado) ou 3,6 % (calibrado).

#### D2 / D2b — refluxo capilar para o poço com evaporação · **não mapeável**
- **Calcula:** acúmulo de sal sem teto (23,6 % do poro em 30 dias) e a posição do depósito em função de Λ = evaporação/refluxo. **Números** *[bateria]*: dH/dt = q c_in − q_out m_sat: +1,1248 e +0,8686 mol/dia; Λ = 0,05 (sem depósito), 0,15 (só na célula do poço), 0,30 (meio), 1,0 (borda externa). *[local]*: taxas 1,1248/0,8686 mol/dia; halita por célula igual a 3·10⁻³ mol. **Arquivos:** `D2_refluxo_capilar_evaporacao.pqi`, `D2b_razao_evap_refluxo.pqi`.
- **Mapeamento:** o fluxo total `u` do saltfines é uniforme e positivo; não há contracorrente. Inverter o sinal de `u_darcy` inverte também o CO₂. O mecanismo não existe no modelo.

#### D3 — avanço do gás por salmoura imóvel · **parcial (grupo S_l/c_w, sem o efeito de a_w)**
- **Calcula:** frente de secagem, halita por célula, secagem a jusante, balanço de água.
- **Condições:** 5 células de 1 kgw, cadeia de 190 pacotes de CO₂ seco (30 000 mol), gás úmido repassado de célula em célula.
- **Números** *[bateria]*: **7966 mol de CO₂ por kgw por célula** (±0,2 %) = 230 PV de gás = 161 PV de poro; 12,2–12,6 % de secagem a jusante; halita 1,9887 mol por célula; balanço de água −0,19 %. *[local]*: 7974,9 e 7954,0 mol; perda a jusante 12,18 %; halita 1,9885 / 1,9881 / 1,9883.
- **Arquivos:** `D3_adveccao_gas_CO2.pqi`, `D3_gera_adveccao_gas.py` (requer RM), `D3_analise_frente.py`; `resultados/D3_*.csv`.
- **Grupo:** `Q = (W₀/M_H₂O)(1 − y₀)/y₀` mol de CO₂ por célula; no saltfines, `PVI_seco ≈ S_l,res/c_w`.
- **Mapeamento:** o fechamento `w_g = min(c_w, 1 − z)` não depende de a_w; o saltfines *não* produz a secagem a jusante de 12 %, e a frente anda a `1/c_w` exato. Comparar só a velocidade da frente após casar `c_w`.

#### D4 / D4b — D3 com calcita; fluxo de salmoura · **parcial (D4) e não mapeável (D4b)**
- **Números** *[bateria]*: D4: calcita dissolve 30,7–31,6 mmol/kgw na chegada do CO₂ e reprecipita; saldo **+4,50 mmol** (= ALK₀W₀/2); D4b: a célula onde a salmoura de formação encontra o CO₂ perde **31,7 mmol/dia**; as células 5–2 ganham 36,2 mmol/dia junto com a halita. *[local]*: D4 +4,515 mmol; D4b −31,76 mmol/dia e +36,3 mmol/dia nas células 2–5.
- **Arquivos:** `D4_adveccao_gas_CO2_calcita.pqi`, `D4b_calcita_com_fluxo_de_salmoura.pqi`; `resultados/D4*.csv`.
- **Mapeamento:** D4 é o análogo de B4 com gás fluindo (mesmo invariante). D4b depende do refluxo (ver D2). O princípio "a fonte de finos escala com o fluxo de salmoura × Δc, não com o volume de CO₂" é verificável: em `kinetics.py`, `fines_release = alpha_diss·max(r_d, 0)` e `r_d ∝ (c_eq S_l − M)`.

### 6.5 Grupo 05 — finos e troca iônica

#### F1 — variáveis químicas dos finos em 14 cenários · **não mapeável**
- **Calcula:** I, Debye, pH, Ca/Na, trocador, comparados com a CSC de Khilar & Fogler (0,070 M a 30 °C). **Números:** I/CSC de 8,2 a 72; Debye 0,13–0,39 nm contra 1,14 nm na CSC; BASE I/CSC 27,3 e pH 6,70 → 4,73 (com calcita) → 3,83 (sem). *[local]*: I/CSC 27,33; pH 6,687 / 4,716 / 3,814.
- **Arquivos:** `F1_quimica_finos_cenarios.pqi`, `F1_gerar_pqi.py`. **Mapeamento:** o saltfines não tem gatilho de salinidade; libera finos por dissolução (`alpha_diss·r_d⁺`) e por menisco. Serve de controle negativo: com I/CSC ≥ 8, nenhum gatilho DLVO pode ligar durante a injeção.

#### F2a — pré-lavagem com água doce (trocador, calcita) · **não mapeável**
- **Números:** contorno I = CSC a 0 a −2,9 cm de Ogata-Banks; frente de Ca a 0,29 v (caulinita) e 0,07 v (ilita); pH ~10. *[local]*: x_CSC 0,3279 / 0,7507 / 1,6450 m (0,3277 / 0,7500 / 1,6438 na bateria); frente de Ca (fCa = 0,5) 0,5003 m contra 0,5216 m em 2 PV. **Arquivo:** `F2a_prelavagem_agua_doce.pqi` (`phreeqc.dat`).
- **Mapeamento:** sem troca iônica no saltfines. A parte conservativa do contorno de salinidade é um traçador (C1).

#### F2b — lavagem da halita da zona seca · **parcial (frente de redissolução)**
- **Números** *[bateria]*: com S_s < ~15 %, a halita dissolve inteira no 1º volume poroso; com S_s = 30 %, some em 1,80 PV da zona (analítico 1,83); I < CSC na zona após 1,19/1,44/2,08 PV. **Arquivo:** `F2b_lavagem_halita.pqi`, `F2_analise.py`. *[local]*: 9720 linhas; halita 6,4·10⁻⁵ e I 5,4·10⁻⁵ do máximo; Debye e frações do trocador até 2 % (valores pequenos).
- **Mapeamento:** mesma estrutura de B5c; a parte iônica (I < CSC) não existe no saltfines.

#### F3 — filtração profunda: benchmark exato da equação de finos · **forte (verificação de código)**
- **Calcula:** `dc/dt + v dc/dx = −λ v c`, `dS/dt = λ v c`; solução exata `c = c₀ e^(−λx)`, `S = λ v c₀ e^(−λx)(t − x/v)`.
- **Condições:** 40 × 0,05 m, v = 1 m/d, c₀ = 0,1 g/kgw, λ = 2 m⁻¹ (λ dx = 0,1), 80 shifts; V1 sem dispersão, V2 com α = 0,05 m.
- **Números** *[bateria]*: células ≥ 2: c_i = c₀ exp(−λ i dx) (face de saída) com desvio < 5·10⁻⁵; massa retida em 2 PV: exata 6,945 g, PHREEQC 6,989 g, DG0 6,926 g; DG0 estacionário `c_i = c₀/(1 + λ dx)^i`, erro na saída **+20,6 %** (λ dx = 0,1); regra λ dx ≤ 0,01 para 2 %. *[local]*: idêntico a 10⁻⁶.
- **Arquivos:** `F3_filtracao_profunda.pqi`, `F3_comparar_DG0.py`; `resultados/F3_*.csv`.
- **Grupo:** `λ dx`; erro ≈ `exp(λ² L dx/2) − 1`.
- **Mapeamento:** `ret_salt` e `ret_fines` têm a forma `λ·lam_amp·|u|·ψ·X`; com `b_lambda = 0` e velocidade constante, a equação de A (ou P) é a de F3 com φ ≠ 1. O saltfines tem `λ dx = 0,05` por padrão (λ = 0,5, dx = 0,1), o que prevê +10,2 % na saída (tabela de F3). Exige injetar A ou P, o que o saltfines não faz (o `inlet` dessas linhas é 0): adaptação em tempo de execução.

#### F4 — protótipo sal + finos (hipótese da dissertação) · **parcial (estrutura e tendências)**
- **Calcula:** liberação ∝ calcita dissolvida (`r_fc·max(r_calcita, 0)`), captura `λ v c (1 + β·halita)`, refluxo + evaporação. **Os parâmetros de finos são arbitrários.**
- **Números** *[bateria]*: β = 0: 25,9 % saem pelo poço; β = 5: 2,4 %; β = 20: ≈ 0 (λ = 2); a célula com halita retém ~10× mais; resultado linear em `r_fc`; balanço fecha com resíduo ≤ 7·10⁻⁴ g. *[local]*: os 12 casos da varredura refeitos pelo CLI com ≤ 0,02 pp de diferença (seção 3.6).
- **Arquivos:** `F4_prototipo_sal_finos.pqi`, `F4_varredura.py`; `resultados/F4_*.csv`.
- **Mapeamento:** a estrutura (liberação ∝ dissolução, captura reforçada pelo sólido retido) é a do saltfines (`alpha_diss·max(r_d, 0)` e `lam_amp = 1 + b_lambda (Sa + Sf)/φ₀`). Diferenças: a amplificação do saltfines depende de `Sa + Sf` por volume, não de mol de halita por célula; o fluxo é contracorrente na bateria e para a frente no saltfines; a linearidade em `r_fc` só vale se `b_lambda·Sf` for desprezível. Compare *ordenação* (retenção cresce com β e com λ) e *fechamento* do balanço de finos, que o saltfines já fecha por construção (`balance_errors`).

#### F5 — silicatos e argilas sob CO₂ · **não mapeável (apoia uma hipótese)**
- **Números:** capacidade de dissolver caulinita 1·10⁻⁷ a 7·10⁻⁷ mol/kgw por PV (pior caso 2,4·10⁻⁴); 2·10⁴ a 2·10⁵ PV para 1 % dos finos. *[local]*: SI dos silicatos até 0,7 unidade distantes da bateria (banco `phreeqc_rates.dat` local; causa não isolada); a conclusão (finos inertes) não muda. **Arquivos:** `F5a_CO2_pitzer.pqi`, `F5b_silicatos_SI.pqi`.
- **Mapeamento:** sustenta que `P` não tenha termo de reação química, como no saltfines.

### 6.6 Grupo 06 — acoplamento FEM ↔ PhreeqcRM

O saltfines **não chama o PHREEQC**: a química entra por constantes de fechamento (`chemistry/README.md`). O grupo E é, portanto, **não mapeável** como validação do saltfines; o aproveitável:

| Caso | O que é | Utilidade |
|---|---|---|
| E1 | upwind explícito Cr = 1 + RM contra ADVECTION; 4,8928 células dissolvidas aos 1000 deslocamentos | `E1_advection_ref.pqi` roda no CLI (4,9065 células, +0,28 %); referência exata de malha para um esquema explícito, não para o saltfines (implícito monolítico) |
| E2 | SNIA implícito contra TRANSPORT(α_num), Cr 0,5–5 | o alargamento da frente (2,5 a 12,2 células) vem do *desacoplamento* entre transporte e reação, que o saltfines não tem |
| E3 | SNIA contra SIA, custo 21–150× | só RM |
| E4 | conservação de massa com φ, S_w variáveis | regras da interface PhreeqcRM |
| E5 | célula de dryout acoplada por GAS_PHASE; desligamento a 1 % de água | `E5_dryout_batch_ref.pqi` (284 flushes) reproduz o começo da halita no flush 186; é uma versão de B3 em base volumétrica |
| E6 | exemplo BMI/YAML | só RM |

---

## 7. Valores adimensionais do saltfines com os parâmetros padrão (para casar com os grupos acima)

Todos [código]: `Params` (dx = 0,1, 1000 células, u = 1, φ = 0,30, `dt_max` = 0,02) e `Model.length_scales()`.

| Grupo | Fórmula | Valor com o padrão | Referência na bateria |
|---|---|---|---|
| Cr do líquido, monofásico | u dt/(φ dx) | 0,667 (dt = 0,02) | C1: 0,5, 1, 2 |
| α_num | dx(1 + Cr)/2 | 0,0833 (0,83 dx) | C1, F2a |
| λ dx (sal e finos) | λ dx | 0,05 (comprimento 1/λ = 2, 20 células) | F3: 0,1; regra ≤ 0,01 |
| Da de cristalização | (φ dx/u)/τ_s | 0,15 (comprimento v τ_s = 0,667, 6,7 células) | C3: 0,1, 1, 10 |
| Da de dissolução | (φ dx/u)/ε | 0,002 | C3; comprimento v ε = 50 |
| Destacamento por menisco | u τ_men/φ | 0,333 (3,3 células) | sem equivalente |
| Volumes de gás por volume de salmoura evaporada | 1/c_w | 12,5 contra 641 físico | D3, B3 |
| PVI para secar o domínio | s_wr/c_w | 7,0 contra ~360 com `c_w` físico | B3: 179 PV (poro) |
| Início da cristalização | f* = 1 − ω₀/c_s | 0,500 declarado; 0,562 físico (vol.) | B1, D1 |
| Solubilidade do mineral, por volume de salmoura | c_e | 0,015 contra 1,25–1,84·10⁻³ (razão 8 a 12) | A3: ΔV = 1,08 cm³/L |
| PV de salmoura para esgotar `D_max` | D_max/(φ c_e/γ) ou D_max/(φ c_e) | 0,14 ou 3,3 (duas leituras de γ) | A3: 232 PV |

Nota sobre `Model.length_scales()`: a escala de dissolução impressa (`u ε γ/φ₀` = 2,1) usa ε γ, mas da lei em `kinetics.py` a relaxação de `M` tem tempo ε (`γ r_d = φ(c_eq S_l − M)/ε`), logo o comprimento seria `v ε` = 50. É conservador (exige malha mais fina do que o necessário); registro como observação para quem usar essa função como critério de resolução.

---

## 8. Matriz de mapeabilidade

| Elemento do saltfines | Casos da bateria | Classificação | Como |
|---|---|---|---|
| Transporte DG0 implícito, α_num (campo `C` monofásico) | C1 | **forte** | `c_inlet < c_g`; verificado rodando o saltfines |
| Filtração `ret_salt`, `ret_fines` | F3 | **forte** | solução exata e `c_i = c₀/(1 + λ dx)^i`; exige injetar A ou P |
| Relaxação linear (cristalização, dissolução) | C3 linear | **forte** | Da por célula e `(1 + Da)^(−i)`; exige Da ≈ 0,1–10 |
| Redissolução do sal (`dis_susp`, `dis_ret`) e frente | B5, F2b | **forte** (grupo), condição inicial adaptada | `v_f/v = Δc/(n + Δc)` |
| `c_s`, `omega_0`, f* | A2, B1, B6 | **forte** (conversão direta) | 1,749 e 1,996 (M3); f* depende da convenção |
| `c_g` | A1, B6, A5 | **forte** (conversão) | 0,026–0,049 contra 0,16 |
| `c_w` | A1, B3, D3 | **parcial** | 1,5–1,7·10⁻³ contra 0,08; sem efeito de a_w |
| `c_e`, `gamma_diss`, `D_max` (dissolução) | A3, C2, C5 | **parcial** | 1,25–1,84·10⁻³ contra 0,015; interpretação de γ |
| Reprecipitação ao secar (`r_d < 0`) | B4, D4 | **forte** no invariante, não nos valores | saldo ≈ 0 |
| Zona seca, frente e sal | B3, D1, D3 | **parcial** | S_l/c_w; teto `φ ω₀ s_wr` |
| Dissolução de CO₂ residual | C4 | **parcial** | `s_gr > 0` e `C(0)` adaptado |
| Estrutura sal + finos | F4 | **parcial** | tendências, balanço |
| K(P), múltiplos sais, refluxo capilar, troca iônica, DLVO, silicatos | A4, B2, D2/D2b/D4b, F1/F2a, F5 | **não mapeável** | mecanismo ausente |
| Acoplamento PHREEQC por passo | E1–E6 | **não mapeável** | o saltfines não acopla |

---

## 9. Riscos e decisões para quem desenhar os testes

1. **Cenário.** Bateria a 60 °C, saltfines a 50 °C. Compare grupos adimensionais; para números absolutos reexecute o PHREEQC a 50 °C (as âncoras da seção 5 são o ponto de partida).
2. **Banco.** Só `pitzer.dat`. Reserve +0,5 % em CO₂, +0,3 % em Ca_eq, +3 % nos extremos T/P; não use `phreeqc.dat`.
3. **Fechamentos constantes.** O saltfines não reproduz o aumento de 12–13 % de CO₂ para secar nem os 12 % de secagem a jusante (dependem de a_w); registre-os como diferença de formulação.
4. **Interpretação de `gamma_diss`.** Os dois leitos (soluto/γ ou soluto) mudam a capacidade de dissolução por volume poroso em 7 vezes; confirme com o autor antes de usar A3/C2 como alvo (M3 §9).
5. **Condições de contorno e iniciais.** O saltfines só aceita `c_inlet` por parâmetro; `Y`, `A`, `P` entram com 0 e `Sa`, `Sf`, `M`, `C` partem de 0 (exceto `Y = ω₀` e `N = σ_ai`). B5, F3 e C4 exigem uma adaptação em tempo de execução, a documentar no script da validação.
6. **Aviso sobre resíduo numérico.** O saldo de calcita do F4 varia 0,5 % entre casos por causa do integrador cinético (bateria); não use esse resíduo como alvo.

## 10. Reprodução

```
python 00_mapas/ferramentas/m2_rodar_bateria_local.py --saida /tmp/bateria_local --resumo /tmp/resumo.csv
python 00_mapas/ferramentas/m2_rodar_bateria_local.py --saida /tmp/x --casos C1_tracador_degrau F3_filtracao_profunda
```

O script copia cada `.pqi` para `--saida/<caso>/`, troca a linha `DATABASE` e compara com `resultados/`. Os números derivados (frentes, vazões de CO₂ por célula, varredura F4) vieram de scripts de análise em `scratchpad/m2/` (efêmero) que repetem as definições da bateria; as fórmulas estão nas fichas acima.
