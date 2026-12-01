# Matriz de validação do saltfines contra o PHREEQC

Versão final, consolidada a partir de três planos independentes (termodinâmica, numérica e mecanismos) e dos mapas M1–M4 desta pasta. Data: 2026-10-07.

O saltfines é um modelo volumétrico de fluxo fracionário com fechamentos constantes. O PHREEQC não simula esse escoamento. A comparação entre os dois só tem sentido por mapeamentos explícitos: conversão de unidades e casamento de grupos adimensionais. Cada teste abaixo declara o mapeamento usado, a métrica com definição exata, o critério numérico e o estudo de refino que separa o erro de discretização do erro de modelo e do erro de calibração.

Restrições respeitadas em todos os testes:

- o pacote `saltfines` (repositório compartilhado) não é editado nem recebe commit;
- as equações do modelo não mudam; os harnesses só fixam `Params`, chamam a API pública e, quando necessário, aplicam os patches de tempo de execução P1 e P2 de `harness_saltfines.py`, sempre documentados no cabeçalho do script;
- os `.pqi` são ASCII puro, conferidos por `00_ferramentas/checar_pqi.py`;
- os `.pqi` da bateria nunca são editados no lugar: são copiados para `Vxx_*/pqi/` e só a linha `DATABASE` muda (adaptações de cenário ficam em arquivos novos, com as mudanças listadas no LEIAME do teste).

---

## 1. Leitura rápida

| Teste | Nível | Título curto | Prioridade | Tempo (min) | Reaproveita resultados existentes |
|---|---|---|---|---|---|
| V01 | N0 | Âncoras termodinâmicas, mapa de unidades e conjuntos S0–S3 | essencial | 10 | M3 (pqi e saídas), auditoria do pacote |
| V02 | N1 | Traçador e dispersão numérica por portador (C1); convenções e truncamento | essencial | 15 | checagens de variância M1/M2; truncamento já medido |
| V03 | N1–N2 | Cinética linear e Damköhler por célula (C3): M e cristalização | essencial | 15 | — |
| V04 | N2 | Filtração profunda de finos (F3): lei discreta e viés λ·dx | essencial | 8 | F3 local = bateria (M2) |
| V05 | N2 | Frente de redissolução de halita (B5b/B5c) | importante | 15 | B5 local (M2) |
| V06 | N2 | Frente de dissolução de carbonato (C2) e o fechamento c_eq = c_e·χ/c_g | importante | 15 | C2 local (M2), m3_04/m3_05 |
| V07 | N3 | Célula 0D secando: início da halita, teto, CO2 por água, defeito de água (B1/D1/B3) | essencial | 12 | análise fechada M1 |
| V08 | N3 | Cimento numa célula que seca (B4/D4) | importante | 12 | VTU v3 (M, φ), relações M4 |
| V09 | N4 | Frente seca por salmoura residual (D3): velocidade, CO2 por volume seco, defeito de volume | essencial | 25 | v3 (contraste), checagem M1 |
| V10 | N4 | Depósito de sal na zona seca com salmoura móvel | essencial | 25 | VTU v3, CSVs M4, série de malhas do pacote |
| V11 | N5 | Captura de finos amplificada pelo sal retido (F3 amplificado, tendências do F4) | importante | 15 | perfil de Sa do v3 |
| V12 | N5 | Consequências ponta a ponta dos conjuntos calibrados | essencial | 30 | resultados_v3 como S0, série de malhas do pacote |

Total: cerca de 3 h de relógio se os testes forem rodados em sequência, com paralelismo interno (até 16 processos). As rodadas S1/S1g de V10 e V12 são as mesmas.

---

## 2. Convenções globais

### 2.1 Estrutura de pastas

```
07_validacao_saltfines/
  harness_saltfines.py        (existente: P1, P2, run_fixed, Probe, snapshot, ...)
  selftest_harness.py         (existente: 5 asserções)
  comum/vcomum.py             (novo, compartilhado; ver 2.2)
  00_mapas/                   (M1-M4, esta matriz, preliminares/)
  Vxx_<slug>/
    LEIAME.md                 (pt-BR: objetivo, mapeamento, patches, como rodar, veredito)
    pqi/                      (entradas PHREEQC, ASCII; geradas por gera_pqi.py quando parametricas)
    roda_phreeqc.py
    roda_saltfines.py         (harness; cabecalho lista Params alterados e patches P1/P2)
    compara.py                (metricas, criterios, figuras)
    resultados/               (CSV e JSON; veredito.json)
    figuras/                  (PNG)
```

Slugs sugeridos: `V01_ancoras`, `V02_tracador`, `V03_damkohler`, `V04_filtracao`, `V05_redissolucao`, `V06_dissolucao_mineral`, `V07_celula0D`, `V08_cimento_secagem`, `V09_frente_seca_residual`, `V10_deposito_sal`, `V11_captura_amplificada`, `V12_ponta_a_ponta`.

### 2.2 Módulo compartilhado `comum/vcomum.py`

- `PY`, `PHREEQC=/usr/local/bin/phreeqc`, `DB_PITZER=/usr/local/share/doc/phreeqc/database/pitzer.dat`, `DB_PHREEQC` (só sensibilidade).
- `run_pqi(caminho, db)`: copia para um diretório temporário (o CLI grava `phreeqc.log` no cwd), troca a linha `DATABASE`, roda, lê o `SELECTED_OUTPUT` e devolve tabela + metadados (versão 3.8.6, caminho e md5 do banco).
- `checa_ascii(caminho)`: chama `00_ferramentas/checar_pqi.py`.
- `conjuntos()`: lê `V01_ancoras/resultados/conjuntos.json` (S0, S1, S1co2, S1g, S2, S3).
- `le_v3(i)`: lê o snapshot i de `resultados_v3/v3_campos/*.vtu` com `vtk.vtkXMLUnstructuredGridReader` (não meshio), reaproveitando as funções de `00_mapas/existentes/m4_extrai_v3.py`.
- `grava(teste, nome, dados)`: CSV + JSON com metadados (Params completos, patches, dx, dt, n_steps, n_cuts, versões, data).
- `veredito(...)`: acrescenta a `resultados/veredito.json` uma linha `{metrica, valor, referencia, tolerancia, passou, classe, malha, dt, nota}`.
- `estilo()`: matplotlib com fundo branco (`figure.facecolor` e `axes.facecolor` brancos), rótulos em inglês, 200 dpi, paleta segura para daltonismo.

### 2.3 Execução

- `export OMP_NUM_THREADS=1`; Python do venv `/home/labmec/Documentos/venv-firedrake/bin/python`.
- No máximo 16 processos simultâneos (24 CPUs). Nenhum job passa de 30 min.
- Rodadas com dt fixo usam `fixed_dt_params` + `run_fixed` e exigem `n_cuts == 0`; se houver corte, a rodada é refeita com dt menor ou declarada adaptativa. Rodadas adaptativas registram `n_cuts` e a sequência de dt. Um teto de dt variável no tempo é imposto pelo próprio harness com `m.step(min(m.dt_next, teto(t)))`, sem patch.
- Com fluxo de entrada alterado por P1, os balanços vêm de `balances_with_inflow(m, Probe)`; `Model.balance_errors()` ignora o influxo.
- Domínio truncado [0, L'] só depois que V02(d) passar. Skin, k_glob e PVI de rodadas truncadas são recalculados offline com a inclinação radial original, (r_skin − r_w)/100, e com L = 100: o peso w_r do pacote depende de `domain_length`.

### 2.4 Cenário, banco e conjuntos de parâmetros

- Cenário saltfines: 50 °C, 150 atm (o pacote passa "150 bar" ao PHREEQC como atm; 148,04 atm só como sensibilidade, −0,25 % no CO2), NaCl 2,5568 mol/kgw (13 %p), `pitzer.dat` do CLI 3.8.6. `phreeqc.dat` só como sensibilidade rotulada (não reproduz a bateria nem o JSON do pacote).
- A bateria (60 °C, 148,04 atm, 2 m, φ = 0,20, S_wr = 0,30) entra só como ponte: os casos são rerodados no cenário do saltfines. Offset conhecido local × bateria: +0,4 a +0,6 % no CO2 (arquivo de banco, não versão do motor).
- Conjuntos (definidos uma vez em V01):

| Conjunto | c_s | ω0 | c_g | c_w | c_e, γ | Uso |
|---|---|---|---|---|---|---|
| S0 | 0,26 | 0,13 | 0,16 | 0,08 | 0,015; 0,042 | declarado (resultados_v3) |
| S1 | 0,14866 | 0,06513 | 0,0263 | 0,08 | padrão | caso calibrado do pacote (salmoura sem CO2) |
| S1co2 | 0,14411 | 0,06342 | 0,0263 | 0,08 | padrão | S1 na base da salmoura saturada em CO2 |
| S1g | 0,14866 | 0,06513 | 0,0488 | 0,08 | padrão | c_g na base de volume de gás (conserva massa de CO2) |
| S2 | como S1 | | 0,0263 | 0,001559 | padrão | S1 + c_w físico (y0 do aquífero) |
| S3 | como S2 | | | | c_e por ΔCa, γ = 1 (leitura A de V06) | experimental; só depois de V06 e de confirmação com o autor |

### 2.5 Unidades, bases e convenções de comparação

- **Por volume poroso:** C, Y, A, M, P. **Por volume total:** Sa, Sf, D, N. Salinidade da salmoura: ω = Y/S_l (o diagnóstico `omega` satura em 1 nas células secas; usar Y/S_l mascarado em S_l > 0,05).
- **Sal em volume de cristal:** ω = m·V_hal/V_b(m), V_hal = 26,9935 cm³/mol (pacote; 27,1 do PHREEQC como sensibilidade, +0,4 %). É a base que conserva massa de sal no saltfines (Y + A + Sa somados como volumes).
- **Volume de salmoura por kgw (pitzer, 50 °C/150 atm):** 1,0597 L sem CO2; 1,0883 L saturada em CO2; 1,1472 L saturada em halita sem CO2. Toda conversão mol/kgw → fração de volume declara qual delas usa (efeito de 2,7 %).
- **c_g tem duas bases e duas funções:** aparente 0,0263 (inchamento da salmoura, v_b0/v_bCO2 = 0,9737) e volume de gás 0,0488 (conserva a massa de CO2, porque o saltfines conserva C como volume entre as fases). Uma constante não satisfaz as duas.
- **c_w:** c_w/(1 − c_w) = [y/(1 − y)]·V_w/V_m,CO2, que coincide com y·V_w/V_m,mistura a 0,2 %: 0,005654 × 18,116/65,71 = 0,001559. V_m da Peng-Robinson do PHREEQC (±6 % contra Span-Wagner, não disponível).
- **c_e:** volume de mineral por volume de salmoura **acima da salmoura de formação**, c_e = (Ca_eq(150 atm) − Ca_form)·V_cal/V_b, porque no saltfines M = 0 quando χ = 0. O valor de M3 (0,001348) usa Ca_eq absoluto e é um limite superior.
- **Comparações de secagem:** em CO2 acumulado por kg de água (recomendação 4.5 e 7.10 da bateria). Com c_w calculado pelo mesmo V_m, a equação de estado se cancela.
- **Tempos:** perfis do saltfines em t_n, centro de célula (i − ½)dx; efluente do saltfines (fluxo do passo n) atribuído a t_n − dt/2; perfis do PHREEQC após n shifts em t = n·dt_P, centro (i − ½)dx; efluente do PHREEQC em (n + ½)dt_P (§7, item 5 do guia).
- **Valores de face:** o PHREEQC com cinética imprime a face de saída x = i·dx (célula i ≥ 2). Em regime permanente, o valor de célula do DG0 upwind é o próprio valor da face de saída; compara-se célula i com face i. Em transientes compara-se por momentos e integrais.
- **PV:** PVI = u·t/(φ0·L) com a porosidade inicial e o domínio inteiro. Frentes com gás residual ou sal presente declaram explicitamente a base (volume poroso inicial atrás da frente ou salmoura residente à frente), porque o PHREEQC mantém 1 kgw por célula nas duas regiões.
- **Courant por portador:** Cr_X = u·ψ_X·dt/(φ·dx); α_num,X = dx(1 + Cr_X)/2.

### 2.6 Classificação dos desvios (regra 7.11 do guia, ampliada)

| Classe | Critério |
|---|---|
| D — discretização | cai na ordem esperada com dx → dx/2, dt → dt/2 ou τ → τ/2 |
| M — modelo ou código | sobrevive ao refino e contradiz a forma fechada da própria lei do saltfines |
| C — calibração | o saltfines reproduz a própria forma fechada mas não o PHREEQC, e a diferença some ao trocar S0 por S1/S2 |
| E — estrutural | a diferença é prevista analiticamente por um efeito que o PHREEQC tem e o saltfines não (a_w, Ca_eq não linear, volume aparente × de cristal, poro ocupado por halita); é reportada, não reprovada |

### 2.7 Encadeamento da escada

- V01 reprovado: para tudo (erro de unidade ou de ferramenta).
- V02 ou V03 reprovados: nenhuma comparação de frente (V04–V06, V09–V11) é interpretada.
- V07 reprovado: as conclusões de sal de V09, V10 e V12 ficam suspensas.
- V09 e V10 alimentam as previsões de V12; V10 fornece o perfil de Sa para V11.

---

## 3. Achados preliminares obtidos durante o desenho

Rodadas exploratórias curtas foram feitas para conferir os mapeamentos antes de fixar os critérios. Scripts e saídas estão em `00_mapas/preliminares/` (`dryfront.py`, `cell0.py`, `trunc.py`, `prel_*.json*`). Os testes V02, V07 e V09 refazem tudo de forma persistente.

1. **Truncamento do domínio.** Com dt fixo (0,005, 300 passos, dx = 0,125, Params padrão), a rodada em L = 10 coincide com a de L = 100 em [0, 10] com |ΔZ| ≤ 4,8e-12 (campo C), 0 cortes. A busca de linha `bt` e o critério de parada do Newton são globais, então a identidade vale na tolerância do Newton, não à precisão da máquina.
2. **Célula 0D.** O CO2 necessário para secar (G, em volumes de gás por volume inicial de salmoura) fica entre duas formas fechadas: G_eq = [(1 − c_w)(1 − ω0) − c_g]/c_w, quando o sal cristaliza antes de a salmoura sumir, e G_fant = (1 − c_w − c_g)/c_w, quando o sal ainda dissolvido "evapora" junto com a água. Medido (S0, c_g = 0): 10,69 com τ = 0,2 e 10,05 com τ = 0,01, contra 10,005 e 11,5. Com S2 (c_w físico): 583,0 contra G_eq = 581,9 (+0,2 %).
3. **Frente seca por salmoura residual.** A velocidade medida fica entre v_a (Rankine-Hugoniot com o poro ocupado pelo sal liberando CO2) e v_b (sal formado depois da secagem, sem expulsar CO2). S0, c_g = 0: v_a = 0,512 e v_b = 0,449. Com τ = 0,2: 0,480, 0,472 e 0,467 em dx = 0,1, 0,05 e 0,025, com C/q nas células secas de 1,036, 1,046 e 1,052 e water_err de 3,7, 4,6 e 5,2 %. Com τ = 0,02: 0,5118 e 0,5096, C/q ≈ 1,000–1,003, water_err ≤ 0,3 %. O mecanismo é de contabilidade de volume: o flash trata o volume de sal dissolvido como evaporável; o Y que sobra numa célula com S_l = 0 cristaliza depois e ocupa poro já cheio de CO2, que não é expulso (C > q). Isso é a hipótese H3 com causa identificada. Com τ fixo, o refino de malha aproxima a velocidade de v_b, porque cada célula seca em dx/v_dry, mais rápido que τ.
4. **Lei do platô de sal com salmoura móvel.** O balanço de Rankine-Hugoniot do sal através da frente seca dá Sa_platô = T_a − F_a/v_dry, com T_a = φ_a(Y_a + A_a) + Sa_a e F_a = u·ψ_l,a·(Y_a + A_a) no estado à frente. Com os estados de M4 em t = 6 (S_l 0,664, f 0,9968, ω 0,109, v_dry 0,536) a previsão é 0,02107 contra 0,02118 medido (0,5 %). A forma "φ0·S_l,frente·ω_frente" dos planos omite o fluxo de salmoura que deixa a zona da frente (correção de cerca de 3 %).

---

## 4. Testes

### V01 — Âncoras termodinâmicas, mapa de unidades e conjuntos S0–S3 (N0)

**Prioridade:** essencial. **Tempo:** 10 min.

**Mecanismo.** Fechamentos constantes de `Params` (c_s, ω0, c_g, c_w, c_e, γ_diss) usados em `state.py` (χ = min(z, c_g), w_g = min(c_w, 1 − z), a = 1 − c_w − c_g) e `kinetics.py` (Ψ = φ(Y − c_s·S_l), c_eq = c_e·χ/c_g); auditoria de unidades do pacote.

**Pergunta.** O PHREEQC CLI 3.8.6 com pitzer.dat, a 50 °C/150 atm/2,5568 m, reproduz a tabela de referência do pacote com erro ≤ 1e-4? Em que base física cada constante é consistente, e qual a razão declarado/físico de cada uma, com banda de incerteza explícita?

**Reaproveita.** Entradas m3_01 a m3_05 e saídas em `00_mapas/saida/` (já rodadas e verificadas por M3); `chemistry.unit_audit().corrections()` com o backend CLI de `00_mapas/ferramentas/pqcli.py` injetado em tempo de execução; identidade do flash 2,2e-16 (verificacao_numerica/facts.json).

**Lado PHREEQC.** Novo `V01_ancoras/pqi/v01_ancoras_50C_150atm.pqi` (pitzer, ASCII) com:
- (i) salmoura 2,5568 m sem CO2 e com `EQUILIBRIUM_PHASES CO2(g) 2.17609`: SOLN_VOL, RHO, ACT("H2O"), TOT("C(4)");
- (ii) salmoura saturada em halita (`Halite 0 10`), com e sem CO2: m_sat, SOLN_VOL;
- (iii) `GAS_PHASE -fixed_pressure 150` com CO2(g) e H2O(g) sobre cada salmoura: y_H2O, GAS_VM; CO2 puro seco: V_m;
- (iv) salmoura de formação 2,5568 m + Calcite + CO2(g) SI −1,0 (sensibilidades −2,0 e −3,5): Ca_form, ALK0; Calcite + CO2(g) 2.17609: Ca_eq; dolomita como sensibilidade;
- (v) caminho de evaporação `REACTION H2O -x` de m0 até m_sat com `Halite 0 0` (101 passos, com e sem CO2), para tabelar c_g, c_w(a_w) e ω ao longo do caminho;
- (vi) volume molar da água pura a 50 °C/150 atm.

Ponte: m3_01/m3_03 `*_ponte_bateria` e A1/A2 da bateria rerodados localmente. Sensibilidades: phreeqc.dat e 148,04 atm.

**Lado saltfines.** Sem simulação. Grava `resultados/conjuntos.json` (S0, S1, S1co2, S1g, S2, S3) e `resultados/mapa_unidades.json` (V_hal, V_cal = 36,9, v_b0, v_bCO2, v_sat, W_res = φ0·s_wr/v_b, V_w, V_m, y0, y_sat, c_e por ΔCa, f*_V e f*_W). Roda `selftest_harness.py` (5 asserções, 25 s) como pré-condição do harness.

**Mapeamento.**
- c_s = m_sat·V_hal/V_b,sat; ω0 = m0·V_hal/V_b(m0), V_b = SOLN_VOL por kgw; base mássica w = 58,443m/(1000 + 58,443m).
- c_g,ap = m_CO2·V̄_CO2/V_b (V̄_CO2 = 35,47 cm³/mol); c_g,gás = m_CO2·V_m,CO2/V_b.
- c_w = y·V_w/V_m,gás.
- c_e = (Ca_eq − Ca_form)·V_cal/V_b.
- f*_V = 1 − ω0/c_s (fração do volume de salmoura evaporada no início da halita); f*_W = 1 − m0/m_sat (base de massa de água).

**Métricas.**
- rel_JSON = |X_CLI − X_JSON|/|X_JSON| para ρ, a_w, m_CO2, c_g,ap e ω de cristal, máximo nos 71 pontos do caminho;
- dpH = |pH_CLI − pH_JSON|;
- e_msat = |m_sat,CLI − 6,31791|/6,31791 (sem CO2) e valor com CO2 (alvo 6,1911);
- ponte = m_CO2,CLI(60 °C, 2 m)/m_CO2,bateria − 1, idem para y_H2O e m_sat;
- razão_k = declarado/físico para c_s, ω0, c_g (duas bases), c_w (volume e massa), c_e (calcita, dolomita, ΔCa);
- banda_k = [mín, máx] do valor físico sobre {pitzer, phreeqc.dat} × {150; 148,04 atm} × {com, sem CO2} × {aquífero, saturação} × {PR, PR − 6 %};
- variação de c_g e c_w ao longo do caminho de evaporação.

**Aceitação.**
- rel_JSON ≤ 1e-4 (M3 mediu ≤ 5,1e-5); dpH ≤ 2e-3; e_msat ≤ 1e-4;
- ponte em [+0,3 %, +0,7 %] para m_CO2 (offset de banco registrado como viés sistemático), ≤ 0,1 % para m_sat, y_H2O e a_w;
- razões dentro das bandas esperadas: c_s 1,749 (1,804 com CO2); ω0 1,996; c_g 6,08 (aparente) ou 3,28 (gás); c_w 51,3 (volume) ou 34,4 (massa); c_e 8–12 (absoluto) e o valor por ΔCa registrado;
- f*_V declarado 0,500 contra físico 0,5619 (volume) e 0,595/0,587 (massa de água): registrado, não reprovado.

Falha em rel_JSON, dpH ou e_msat é erro de ferramenta ou de base (bar × atm, massa × volume, salmoura com × sem CO2) e interrompe a escada. Razões fora da banda classificam a constante declarada como erro de calibração (classe C), nunca de modelo.

**Refino.** Não há discretização espacial. Passo do caminho de evaporação 0,1 → 0,025 mol/kgw (f* muda < 1e-4). A largura de cada banda vira a tolerância mínima dos testes seguintes.

---

### V02 — Traçador conservativo e dispersão numérica por portador (C1); convenção de efluente e truncamento (N1)

**Prioridade:** essencial. **Tempo:** 15 min.

**Mecanismo.** Transporte DG0 upwind com Euler implícito pelo portador da salmoura ψ_l = (1 − f)/S_l e pelo portador do gás ψ_g = f/S_g; contorno de entrada por fluxo fracionário; contabilidade do efluente pela `Probe`; α_num,X = dx(1 + Cr_X)/2; identidade de truncamento do domínio.

**Pergunta.** O saltfines reproduz à precisão da máquina o DG0 de referência da bateria (`C1_fem_referencia.py`), de modo que seu único erro contra a advecção exata seja a dispersão numérica com variância 2·α_num,X·v_X·t para cada portador? O tempo médio de chegada no efluente bate com 1 PV só com a convenção t_n − dt/2? Uma rodada em [0, L'] é idêntica à rodada em [0, L] restrita a [0, L']?

**Reaproveita.** Checagem de variância de M2 (5,666666665 contra 5,666666667) e checagem erfc de M1 (1,56e-3), refeitas aqui de forma persistente; identidade de truncamento já medida (seção 3, item 1).

**Lado PHREEQC.** `03_transporte_reativo_1D/C1_tracador_degrau.pqi` rerodado localmente (sims A–D; igual à bateria a 1e-5). Gerador `V02_tracador/gera_c1.py` escreve cópias com `-lengths dx_sf`, `-time_step dx_sf/v_X`, `-dispersivities 0` e `α_num,X`, `-diffusion_coefficient 0`, `-boundary_conditions flux flux`, `-correct_disp false`, N = 50, 100, 200, 400, 2 PV. `C1_fem_referencia.simula_dg0` (sem PhreeqcRM) com os mesmos dx e Cr. Extrair efluente contra PV = (STEP_NO + 0,5)/N e perfis a cada N/5 shifts.

**Lado saltfines.**
- (a) Portador da salmoura, L = 100, N = 50/100/200/400, dt fixo com Cr_l = 0,5, 1 e 2, horizonte 2 PV (t = 60):
  - traçador Y: `Params(c_inlet=0)` (água doce desloca salmoura; Y vai de ω0 a 0);
  - traçador C: `Params(c_inlet=0.10, c_e=0, alpha_diss=0, sigma_ai=0)` (C < c_g, monofásico).
- (b) Portador do gás, estado bifásico congelado. Patch P1 `initial={'C': C_from_sg(p, S_g)}` com S_g = 0,20 e 0,35 (ŝ < 0,442, k_rw > 0); `c_inlet` igual ao F_C desse estado, para que C fique uniforme; P1 `inlet={'P': 1e-3}` com `chi_gas_fines=1`, `lambda_fines=0`, `lambda_salt=0`, `sigma_ai=0`, `alpha_diss=0`, `c_e=0`; Y com entrada 0 serve de traçador simultâneo da salmoura. N = 100/200/400; dt para Cr_g = 0,5, 1 e 2; horizontes 0,8·L/v_g (P) e 0,8·L/v_l (Y). Sondagem já feita por um dos planos: S_g = 0,2 dá f = 0,8554, v_l = 0,603, v_g = 14,26.
- (c) Efluente: `Probe` em todas as rodadas de (a).
- (d) Truncamento: Params padrão, dt fixo 0,005, 300 passos, L = 100 contra L = 10 com o mesmo dx (0,25; 0,125; 0,0625).

**Mapeamento.** x e t nas unidades do saltfines; v_X = u·ψ_X/φ0; Cr_X = u·ψ_X·dt/(φ0·dx); PHREEQC com célula = dx_sf e time_step = dx_sf/v_X (sempre Cr = 1); para reproduzir o saltfines, dispersividade α_P = α_num,X; grupo casado Pe_X = L/α_num,X = 2N/(1 + Cr_X). Normalizações: C/C0 = 1 − Y/ω0 (Y), C/0,10 (C), P·ψ_g/G_P (P, porque a entrada é fluxo fracionário). Tempos do efluente: saltfines t_n − dt/2, PHREEQC (n + ½)dt_P.

**Métricas.**
- var_ratio_X = σ²_x/(2·α_num,X·v_X·t), com σ²_x o segundo momento central de −dc/dx do perfil;
- E_ref = máx |c_sf − c_DG0ref| sobre células e passos;
- t_mean = primeiro momento de dc/dt do efluente, em PV, com e sem a convenção de meio passo;
- RMS_α = RMS do efluente de c_sf − c_PQ(α_num); L1_0 = ∫|c_sf − c_PQ(α = 0)|dx em 1 PV;
- deriva do estado de fundo em (b): máx |C − C0|/C0 e máx |S_l − S_l0|;
- salt_err_in e fines_err_in (`balances_with_inflow`);
- e_trunc = máx sobre campos e células de [0, L'] de |Z_L' − Z_L|.

**Aceitação.**
- |var_ratio − 1| ≤ 1e-6 na salmoura e ≤ 1e-3 no gás (deriva de fundo ~1e-5); E_ref ≤ 1e-10;
- t_mean = 1 ± 1e-3 PV com a convenção; sem ela o viés deve ser dt/2 com 1 % de precisão;
- RMS_α ≤ 1,1 × valores do DG0 de referência da bateria (0,0087/0,012/0,018 para N = 50, Cr = 0,5/1/2), e o mesmo fator no gás ao mesmo Pe;
- deriva ≤ 1e-4; balanços ≤ 1e-12; e_trunc ≤ 1e-9 em valor relativo por campo.

Leitura das falhas: E_ref acima do limite é erro de código no fluxo de face ou no contorno de entrada (classe M). Y passa e P falha, ou o contrário: o portador daquela fase ou a sua avaliação a montante está errado. As duas falham pelo mesmo fator: normalização por φ ou S do portador. RMS acima do limite com variância correta é a assimetria do núcleo upwind (2 a 7 % pontuais), não defeito. e_trunc acima do limite obriga os testes V09–V11 a usar o domínio completo (custo cerca de 10 vezes maior).

**Refino.** N dobrando a Cr fixo: var_ratio no arredondamento em todos os níveis, L1_0 com ordem 0,5 ± 0,1 (degrau, solução descontínua). Varredura de Cr com N = 200: α_num linear em (1 + Cr), inclinação dx/2 a 1e-6. No gás, α_num,g varia com Cr_g e α_num,l permanece perto de dx/2, o que mostra que dt controla só a dispersão do portador rápido.

---

### V03 — Cinética linear e Damköhler por célula (C3): dissolução mineral M e relaxação da cristalização (N1–N2)

**Prioridade:** essencial. **Tempo:** 15 min.

**Mecanismo.**
- (a) M: φ·∂M/∂t + ∂(u·ψ_l·M)/∂x = γ·r_d = φ(c_eq·S_l − M)/ε. A fonte de soluto não depende de γ, e o tempo de relaxação de M é ε.
- (b) Cristalização em salmoura monofásica: com S_l = 1 − A e T = Y + A conservado na característica, Y relaxa para Y_eq = c_s(1 − T)/(1 − c_s) com taxa (1 − c_s)/τ_salt.
- (c) As escalas de `Model.length_scales()`.

**Pergunta.** O déficit permanente segue a lei do DG0, (1 + Da)^(−i), sem depender de dt, com Da = φ0·dx/(u·ε) em (a) e Da = (1 − c_s)·dx/(v·τ) em (b)? Converge em 1ª ordem para o exp(−Da·i) do PHREEQC? O comprimento de dissolução é v·ε (50 com os padrões) e não u·ε·γ/φ0 (2,1), como `length_scales` informa? O de cristalização é v·τ/(1 − c_s) (0,90 em S0; 0,78 em S1) e não v·τ (0,667)?

**Lado PHREEQC.** `03_transporte_reativo_1D/C3_taxa_linear.pqi` rerodado localmente (Calcite_lin, Da = 0,1/1/10, 50 células; faces a ≤ 1,1e-4 do analítico). Gerador `V03_damkohler/gera_c3.py` escreve cópias com N = 100, 200, 400 e o mesmo k·L/v (comprimento de reação físico fixo, Da por célula cai à metade a cada nível). Os mesmos arquivos servem a (b): a matemática é a mesma relaxação linear, só o mapeamento muda. Extrair Ca/Ca_eq nas faces.

**Lado saltfines.**
- (a) L = 10. `Params(c_inlet=0.10, c_e=0.016, alpha_diss=0, sigma_ai=0, gamma_diss=1e4, phi_max_ratio=3)`, de modo que c_eq = 0,016 × 0,10/0,16 = 0,010, D ≤ 3e-6 e g_rock ≥ 0,9995 (porosidade desacoplada; a fonte de soluto não depende de γ). ε = dx/(v·Da) para Da = 0,1/1/10 com N = 50 (ε = 0,6; 0,06; 0,006), mantido fixo no refino. Patch P1 `initial={'C': 0.10}` (a coluna começa acidificada, como no C3). N = 50/100/200/400; dt fixo com Cr = 0,25/0,5/1; horizonte 3 PV (t = 9). Caso adicional com ε = 15 padrão: L = 100, N = 200, t = 90.
- (b) L = 10. `Params(c_inlet=0, lambda_salt=0, sigma_ai=0, alpha_diss=0, c_e=0)`, P1 `inlet={'Y': 1.02*c_s}` (2 % de supersaturação: A ≤ 5e-3, linearização em S_l = 1 − A com erro < 1 %); τ_salt = (1 − c_s)·dx/(v·Da), mesma grade de N e Cr. Com S_l ≈ 1 > sl_film, θ_dry = 0 e não há encalhe.
- Extrair M, Y, A, D, g_rock, φ (`cell_values`) e `m.length_scales()`.

**Mapeamento.** PHREEQC Da = k·dx/v ↔ saltfines Da acima; célula i do saltfines ↔ face i do PHREEQC (regime permanente). (a) M/c_eq ↔ Ca/Ca_eq. (b) (Y − Y_eq)/(Y_in − Y_eq) ↔ 1 − Ca/Ca_eq, com T = Y_in (A_in = 0). Viés implícito no caso base armazenado: Da_cry = 0,139 (800 células) → comprimento de cristalização +6,8 %; Da_diss = 0,0025.

**Métricas.**
- d_i = déficit permanente por célula, contra Π_k (1 + Da_k)^(−1) com Da_k local (φ e g_rock da célula) e contra exp(−Da·i);
- L_r,fit pela inclinação de ln d_i, contra dx/ln(1 + Da) e contra o analítico (v·ε ou v·τ/(1 − c_s));
- Δ_dt = máx |d_i(Cr = 0,25) − d_i(Cr = 1)| em regime;
- `length_scales()` contra L_r,fit no caso ε = 15;
- monitores: g_rock mínimo, máx |φ − φ0|, máx A.

**Aceitação.**
- máx |d_i − Π(1 + Da_k)^(−1)| ≤ 1e-6 (≤ 1e-3 com o Da nominal);
- L_r,fit/(dx/ln(1 + Da)) = 1 ± 1e-3; Δ_dt ≤ 1e-8 (erro puramente espacial);
- L_r,fit/L_r,analítico − 1 igual a +4,9 %, +44 % e +317 % em Da = 0,1, 1 e 10 (1 % relativo), caindo em 1ª ordem com dx;
- PHREEQC local contra o analítico ≤ 1,1e-4.

Leitura: (a) com L_r,fit perto de 2,1 em vez de 50 indicaria que a cinética difere da documentação; (b) com L_r,fit = v·τ em vez de v·τ/(1 − c_s) indicaria que o acoplamento q = 1 − A não age como documentado. As diferenças entre `length_scales()` e as escalas medidas são achados de documentação e de regra de malha, reportados ao autor sem alterar o modelo.

**Refino.** dx → dx/2 a ε e τ físicos fixos (N = 50 → 400): ordem 1 no erro de L_r. dt → dt/2 a dx fixo: perfil permanente igual a 1e-8; erro transitório em x > v·t com ordem 1. Isso separa o déficit espacial do DG0 (que só o refino de dx corrige) do erro de integração no tempo.

---

### V04 — Filtração profunda de finos (F3): lei discreta exata e viés λ·dx (N2)

**Prioridade:** essencial. **Tempo:** 8 min.

**Mecanismo.** ret_fines = g_pore·λ_fines·lam_amp·|u|·ψ_fines·P, com lam_amp = 1 + b_λ(Sa + Sf)/φ0, e o par transporte-retenção P/Sf.

**Pergunta.** (a) O perfil permanente do saltfines é exatamente P_i = P_{i−1}/(1 + g_i·λ·lam_amp,i·dx) para qualquer dt, e o seu erro contra c0·exp(−λx) é o erro espacial de 1ª ordem em λ·dx? (b) Com b_λ > 0 o saltfines converge para a solução PHREEQC da mesma lei não linear? (c) Qual o viés no comprimento de penetração dos resultados armazenados?

**Reaproveita.** F3 local idêntico à bateria (M2: saída/c0 = 1,8316e-2 = e^(−4)).

**Lado PHREEQC.** `05_finos_e_troca_ionica/F3_filtracao_profunda.pqi` rerodado. Gerador `V04_filtracao/gera_f3.py`:
- cópias com N = 40/80/160/320 (λ·dx = 0,1 a 0,0125; λL = 4; 2 PV);
- `v04b_filtracao_amplificada.pqi`: taxa do F3 trocada por `-lam*vel*c*(1 + B*M)*TOT("water")*TIME`, com M o retido por kgw (reagente do KINETICS), B = 500, c0 = 1e-4, N = 40 a 320.
Extrair c nas faces, retido por célula e efluente.

**Lado saltfines.** Patch P1 de entrada de P, documentado.
- (a) `Params(c_inlet=0, chi_gas_fines=0, lambda_fines=0.04, b_lambda=0, sigma_ai=0, alpha_diss=0, c_e=0)`, L = 100 (λL = 4), `inlet={'P': 1e-6}` (Sf ≪ φ0 − φ_min, g_pore ≥ 1 − 1e-5); N = 40/80/160/320; dt fixo com Cr = 0,5 e 1; 2 PV.
- (b) Como (a), com b_λ = 500 e entrada P = 1e-4: B·Sf/φ0 = O(1) com Sf ≤ 6e-4, g_pore ≥ 0,997.
- (c) Sem rodada nova: a lei verificada em (a) dá o viés analítico λ·dx/ln(1 + λ·dx) − 1 com λ = 0,5: +12 % (200 células), +6,1 % (400), +3,1 % (800, o v3 armazenado), +2,5 % (1000), +1,6 % (1600).
- Extrair P, Sf, g_pore, efluente (`Probe`), fines_err_in.

**Mapeamento.** P (por volume poroso) ↔ c (por kgw; 1 kgw = volume poroso da célula); Sf (por volume total) ↔ φ0·M_ret; lam_amp = 1 + b_λ·Sf/φ0 ↔ 1 + B·M_ret, logo B = b_λ; λ do saltfines (por unidade de comprimento do modelo) ↔ λ do PHREEQC (1/m, com comprimentos do modelo lidos em m), casando λL e λ·dx; tempo em PV. Pontos de comparação: célula i do saltfines ↔ face x = i·dx do PHREEQC.

**Métricas.**
- e_code = máx_i |P_i(1 + g_i·λ·lam_amp,i·dx) − P_{i−1}|/c0 para t ≥ 1,5 PV;
- R_out = P_N/(c0·e^(−λL)) contra (1 + λ·dx)^(−N)·e^(λL);
- L_p = −1/inclinação de ln P(x) contra 1/λ e dx/ln(1 + λ·dx);
- Sf_i(t) contra g·λ·u·P_i·(t − t_chegada,i);
- (b) diferença L2 relativa do perfil de Sf, saltfines contra PHREEQC na mesma malha;
- fines_err_in.

**Aceitação.**
- e_code ≤ 1e-12 nos dois Cr (qualquer valor maior é erro de código no termo de retenção ou no portador);
- R_out igual a (1 + λ·dx)^(−N)·e^(λL) a 1e-8 (1,2063 em N = 40, os +20,6 % da bateria), e R_out − 1 com ordem 1,00 ± 0,05 em λ·dx;
- faces do PHREEQC contra e^(−λ·i·dx) ≤ 5e-5; fines_err_in ≤ 1e-12;
- (b) diferença L2 com ordem ≥ 0,8 e limite de Richardson ≤ 1 %; um patamar indicaria erro no acoplamento de lam_amp (classe M).

**Refino.** N dobrando (λ·dx de 0,1 a 0,0125) a Cr fixo: ordem 1. Cr = 0,5 contra 1 a N fixo: perfis permanentes iguais a 1e-10 (erro puramente espacial, como notado no C3/F3 da bateria).

---

### V05 — Frente de redissolução de halita (B5b/B5c) a 50 °C/150 atm (N2)

**Prioridade:** importante. **Tempo:** 15 min.

**Mecanismo.** Ramo de redissolução: dis_susp = min(max(−Ψ, 0), φA)/τ, dis_ret = min(max(−Ψ − φA, 0), Sa)/τ, Ψ = φ(Y − c_s·S_l); recuperação de porosidade φ = φ0 + D − Sa − Sf (o volume de cristal dissolvido vira poro e é preenchido por salmoura saturada).

**Pergunta.** Uma salmoura (ω_in = ω0) ou água doce entrando numa zona com halita redissolve o depósito na velocidade de Rankine-Hugoniot da própria lei do saltfines? Com o grupo casado, a velocidade é a do PHREEQC? Com a carga física de halita convertida do PHREEQC, a diferença restante é exatamente o produto dos fatores estruturais previstos?

**Reaproveita.** B5b/B5c locais (M2: v_f/v = 0,51659/0,61031, iguais à bateria), usados como ponte a 60 °C.

**Lado PHREEQC.** Novos `V05_redissolucao/pqi/v05_B5b_50C.pqi` e `v05_B5c_50C.pqi`, adaptados de `02_secagem_e_sal/B5b_frente_halita_salmoura.pqi` e `B5c_frente_halita_agua_doce.pqi`: 50 °C, 150 atm, pitzer, N = 20/40/80 células, `-dispersivities 0`, `-diffusion_coefficient 0`, `flux flux`; cada célula com 1 kgw de salmoura saturada em halita (sem CO2; com CO2(g) 2.17609 como sensibilidade) e `Halite 0 n`; influente 2,5568 m (B5b) ou 0,001 m (B5c). Valores de n: 1,6029 mol/kgw (teto D1 de S1, ver mapeamento), 3,324 (teto D1 de S0), 4,0 (ponte com a bateria) e o n do modo casado. Extrair a halita por célula a cada shift e a posição de massa x_f.

**Lado saltfines.** L = 10, N = 100/200/400/800, salmoura monofásica: `Params(c_inlet=0, sigma_ai=0, alpha_diss=0, c_e=0)`, constantes S1 e S0, τ_salt = 0,2/0,05/0,0125. Patches documentados: P2 `set_state(Sa=Sa0, Y=c_s)` (S_l = 1, φ = φ0 − Sa0, salmoura saturada) e P1 `inlet={'Y': ω_in}` (ω_in = ω0 do conjunto, ou 0). Cargas:
- (i) modo casado: Sa0 = G·φ0·Δc/(1 − c_s), com G = n/Δm do PHREEQC (verificação);
- (ii) modo físico: Sa0 = 0,010903 (teto de célula fechada de S1, φ0·s_wr·ω0) e 0,021762 (teto de S0).
Horizonte até a frente chegar a 0,8·L. Extrair Sa, Y, φ, efluente e salt_err_in.

**Mapeamento.**
- Frente de massa: x_f = L − ∫Sa dx/Sa0.
- Rankine-Hugoniot do saltfines (sal total φ(Y + A) + Sa, fluxo u·Y): v_f/v = Δc/[Δc + (Sa0/φ0)(1 − c_s)], Δc = c_s − ω_in, v = u/φ0 (base: volume poroso inicial atrás da frente).
- PHREEQC (1 kgw fixo por célula, sem variação de volume): v_f/v = Δm/(n + Δm), Δm = m_sat − m_in.
- Grupo casado: G_sf = (Sa0/φ0)(1 − c_s)/Δc ↔ G_PQ = n/Δm.
- Carga física: n = Sa0·v_sat/[(φ0 − Sa0)·V_hal] (halita por kgw de salmoura residente).
- No modo físico, G_sf/G_PQ = (1 − Sa0/φ0)·(1 − c_s)·[Δm·V_hal/v_sat]/Δc: poro ocupado pela halita (que o PHREEQC não representa), poro liberado e repreenchido com salmoura saturada, e base de volume de Δc (ω_in definido no volume da salmoura de entrada). Valores previstos com S1 e Sa0 = 0,010903: fatores 0,964 × 0,851 × 1,060 = 0,869 (salmoura) e 0,820 (água doce); v_f/v do saltfines 0,7297 contra 0,7012 do PHREEQC (+4,1 %), e 0,8277 contra 0,7976 (+3,8 %). Com o teto de S0: +8,3 % e +7,8 %.

**Métricas.**
- vf_code = v_f,medido/v_f,RH − 1 (ajuste linear de x_f(t) entre 0,2L e 0,8L);
- rel_P = (v_f/v)_sf/(v_f/v)_PQ − 1 no modo casado;
- δ_estr = razão medida entre os códigos no modo físico, comparada com o produto previsto;
- comparação S0 × S1 com a mesma carga física (S0 com brine: 0,829; com água doce: 0,906);
- offset = x_meia altura − x_inventário, contra v·τ;
- largura 10–90 % da frente contra α_num + v·τ;
- salt_err_in.

**Aceitação.**
- |vf_code| ≤ 0,5 % em 800 células e velocidade independente de τ a 0,5 % (falha: erro em dis_ret/dis_susp ou no acoplamento com φ; classe M);
- modo casado: |rel_P| ≤ 1 %;
- modo físico: razão medida igual ao produto estrutural previsto a 1 %; o desvio físico de +4 % (S1) ou +8 % (S0) é classe E e mostra que o saltfines representa o poro ocupado pela halita, que o PHREEQC ignora;
- offset → 0 em 1ª ordem com τ; salt_err_in ≤ 1e-12.

**Refino.** N = 100 → 800 a τ fixo: velocidade constante a 0,5 %, largura com ordem 1 em dx. τ = 0,2 → 0,0125 em 800 células: offset de ordem 1. dt → dt/2 num nível. PHREEQC com 20/40/80 células (discretude dos shifts < 1 célula). Registrar Da_dis = dx/(v·τ) de cada rodada, para atribuir mudanças de largura à cinética ou à dispersão numérica.

---

### V06 — Frente de dissolução de carbonato (C2) e o fechamento c_eq = c_e·χ/c_g (N2)

**Prioridade:** importante. **Tempo:** 15 min.

**Mecanismo.** r_d com a porta de capacidade g_rock = clip((φ_max − φ)/(φ_max − φ0)) e D_max = φ_max − φ0; combinação conservada φM − γD (fonte nula); c_eq linear em χ.

**Pergunta.** Com cinética rápida (Da por célula ≥ 3), a frente de dissolução do saltfines anda a v_f/v = Δc/(n + Δc) com n = γ·D_max/φ0, como a frente de calcita em equilíbrio do PHREEQC com o mesmo Δc/n? Qual leitura de γ_diss torna o mapeamento consistente? O fechamento linear em χ reproduz a dependência Ca_eq(pCO2) e a "corrosão de mistura" que o PHREEQC mostra sob dispersão?

**Reaproveita.** C2 local (M2: 5,0420 células em 20 VP; bateria 5,0279); m3_04 (calcita, dolomita) e m3_05 (Ca_eq contra pCO2).

**Lado PHREEQC.** C2 da bateria rerodado como checagem de procedimento. Novo `V06_dissolucao_mineral/pqi/v06_C2_50C.pqi`, adaptado de `C2_frente_calcita_eq.pqi`: 50 °C, 150 atm, Na = Cl = 2,5568; água inicial de formação em equilíbrio com calcita (CO2(g) SI −1, como em V01); influente saturado com CO2(g) 2.17609; Calcite n_cal = 4,787 mol/kgw (5 % do volume total com φ0 = 0,30, base da salmoura de formação: 0,05·10⁶/36,9 cm³ por m³, dividido por φ0/v_b0); células de dx_sf (N = 50 e 100 em L = 5); `-dispersivities 0` e α_num(N, Cr = 1); shifts até t = 20 equivalente. Variante de linearidade: influente com 25 % do CO2 total dissolvido. Extrair ΔCa, perfil de calcita, frente (calcita = n/2) e total dissolvido.

**Lado saltfines.** Sem patch (a frente de CO2 a v faz parte do teste). L = 5, `alpha_diss=0`, `sigma_ai=0`, `c_inlet = 0.999·c_g` (salmoura saturada, χ ≈ c_g). Três configurações:
- leitura A (soluto em volume de mineral): `gamma_diss=1`, `phi_max_ratio = 1 + n_vol = 1.1667` (n_vol = 0,05/0,30), `c_e = Δc_vol/0.999` com Δc_vol de V01 (≈ 0,0012–0,00135), `eps_diss = 5e-4` (Da ≥ 3 na malha mais fina);
- padrão (código): c_e = 0,015, γ = 0,042, φ_max_ratio = 1,05, ε pequeno; v_f/v previsto 0,877;
- linearidade: leitura A com c_inlet = 0,25·c_g.
N = 50/100/200 com Cr = 1 (dt = φ0·dx/u); horizonte t = 20 (x_f ≈ 0,53). Extrair D, M, φ e C a cada PV e o efluente de M.

**Mapeamento.**
- Rankine-Hugoniot de φM − γD (atrás: D = D_max, M = 0; à frente: D = 0, M = c_eq): v_f = u·c_eq/(γ·D_max + φ0·c_eq), logo v_f/v = Δc/(n + Δc) com Δc = c_eq e n = γ·D_max/φ0. O aumento de φ atrás da frente não entra, porque M = 0 ali.
- PHREEQC: v_f/v = ΔCa/(n_cal + ΔCa), v = 1 célula por shift ↔ u/φ0. Δc ↔ ΔCa·V_cal/V_b e n ↔ n_cal·V_cal/V_b com o mesmo V_b, logo a razão não depende da base. Previsto: 0,00802 (leitura A) contra 0,877 com os padrões.
- Leituras de γ: R1 (lei do pacote) porosidade criada por volume de salmoura = c_eq/γ (0,357 com os padrões); R2 (c_e como volume de mineral) = c_eq. Na leitura B (γ = 0,042 mantido), casar n exige D_max = n_vol·φ0/γ = 1,19, isto é φ_max_ratio ≈ 5 e φ > 1: inconsistência física documentada.
- Linearidade: c_eq(0,25·c_g)/c_eq(c_g) = 0,25 no saltfines contra a razão de ΔCa do PHREEQC (m3_05 indica ≈ 0,68 em Ca absoluto; V01 recalcula em ΔCa).
- Excesso de mistura: E = (dissolvido − dissolvido previsto pela RH)/previsto, no mesmo PV, nos dois códigos.

**Métricas.**
- v_f/v por ajuste linear de x_f(t) (inventário: x_f = ∫D dx/D_max) para t > 2 PV;
- rel_RH = (v_f/v)_sf/RH_sf − 1; rel_P = (v_f/v)_sf/(v_f/v)_PQ(α = 0) − 1;
- concordância entre posição de meia altura e de inventário;
- E_sf(N) e E_PQ(α_num(N));
- lin_ratio nos dois códigos;
- φ_max_ratio exigido pela leitura B.

**Aceitação.**
- |rel_RH| ≤ 0,5 % (falha: erro no acoplamento D/M ou na porta g_rock; classe M);
- |rel_P| ≤ 2 % (resíduo de Da finito e da base de Δc; falha com rel_RH passando aponta para V01);
- meia altura e inventário a menos de 1 célula;
- |E_sf| ≤ 0,5 % em todo N, enquanto E_PQ(α_num) > 0 e decrescente com N: diferença estrutural (classe E), com o sinal registrado (o saltfines libera menos finos ao longo da frente de CO2 do que uma química côncava com a mesma dispersão);
- lin_ratio do saltfines = 0,25 a 1e-6; a diferença para o PHREEQC é classe E e é reportada em χ/c_g = 0,25 e 0,07;
- as razões R1 e R2 com os valores declarados (≈ 265× e ≈ 11×) são classe C; qual leitura é a pretendida exige confirmação do autor antes de qualquer c_e ser adotado (S3).

**Refino.** N = 50 → 200: velocidade independente da malha a 0,5 % (choque fixado pela conservação); largura da frente com ordem 1 em α_num a ε fixo; E_PQ deve cair com N (item 8 do procedimento da bateria) enquanto E_sf fica em ~0. ε reduzido à metade uma vez para mostrar que a velocidade não depende de Da.

---

### V07 — Célula 0D secando por CO2 seco: início da halita, ramo, teto de sistema fechado, CO2 por água e defeito de água (B1, D1, B3 a 50 °C/150 atm) (N3)

**Prioridade:** essencial. **Tempo:** 12 min.

**Mecanismo.** Reator autônomo da célula 0: evaporação por w_g = min(c_w, 1 − z), Ψ = φ(Y − c_s·S_l), cristalização e redissolução com τ_salt, S_l = (1 − ŝ)(1 − A − P), encalhe A → Sa quando θ_dry > 0.

**Pergunta.** Numa célula de salmoura residual atravessada por CO2 seco, o saltfines começa a cristalizar em f*_V = 1 − ω0/c_s, termina exatamente no teto de sistema fechado φ0·s_wr·ω0 e precisa de quanto gás para secar, em relação às formas fechadas G_eq e G_fant (seção 3, item 2)? Com c_w mapeado do PHREEQC, a diferença para os pacotes B3 a 50 °C é a soma prevista de três efeitos: base de volume da água, efeito de a_w sobre y_H2O e fração de sal "evaporada" pela cinética?

**Reaproveita.** Análise de reator fechado de M1 (Y = Y_eq + (T0 − Y_eq)e^(−(1−c_s)t/τ), ordem 1 em dt: 2,31e-3, 5,86e-4, 1,47e-4); identidade 2 × 20 células (diferença 0,0); valores preliminares da seção 3, item 2.

**Lado PHREEQC.**
- `V07_celula0D/pqi/v07_B1_evap_50C.pqi`, de `02_secagem_e_sal/B1_evap_NaCl_pitzer.pqi`: 2,5568 m a 50 °C/150 atm, com e sem CO2(g) 2.17609, `REACTION H2O` de 0 a 99 % em 101 passos, `Halite 0 0`; extrair W, SOLN_VOL, EQUI("Halite"), m_Na, a_w, m_CO2.
- `v07_D1_50C.pqi`, de `04_dryout_1D_mecanismos/D1_salmoura_imovel_secando.pqi`: W0 = 1 kgw, halita(W) = max(0, n0 − m_sat·W).
- `v07_B3_pacotes_50C.pqi`, escrito por `gera_b3_50C.py` (porta do `B3_gera_pacotes_CO2.py` sem PhreeqcRM): 1 kgw de 2,5568 m pré-saturada em CO2, pacotes de CO2 seco com dn ≤ 200 mol e ≤ 8 % da água restante, `GAS_PHASE -fixed_pressure 150`, SAVE/USE; extrair n_CO2 acumulado no início da halita (n_on) e em 99 % de água removida (n_99), y_H2O por pacote, W(n), SOLN_VOL, GAS_VM.
- Ponte: B3 BASE da bateria rerodado (391 e 256 kg CO2/kgw a 60 °C).

**Lado saltfines.** Reator da célula 0: `mesh_cells=2`, `domain_length=1` (dx = 0,5); só a célula 0 é analisada (identidade com 20 células reconferida uma vez). Patch P2 `set_state(**residual_brine_state(p, omega=ω_r))` com S_l = s_wr e ω_r = ω0(1 − c_g) (salmoura residual saturada em CO2, mesma base do PHREEQC) e, como controle, ω_r = ω0. `c_inlet=1`, `sigma_ai=0`, `alpha_diss=0`, `c_e=0`. Conjuntos S0, S1 e S1co2, cada um com c_g ∈ {0, valor do conjunto}; c_w ∈ {0,08; 0,001559; c_w,ef do B3}; τ_salt ∈ {0,2; 0,05; 0,0125; 0,003} com τ_strand = min(0,05; τ/4). dt fixo = t_seca,est/1000, com t_seca,est = φ0·dx·s_wr·a/(u·c_w), e as metades dt/2 e dt/4; para τ ≤ 0,0125 com c_w declarado o controlador adaptativo é aceito, com n_cuts registrado. Horizonte: S_l(célula 0) < 1e-9 mais 5τ. Extrair a cada passo S_l, Y, A, Sa, C, φ, cry, dis_*, água líquida w = φ(S_l(1 − χ) − Y) e water_err.

**Mapeamento.**
- Fração de volume de salmoura evaporada: f_V = 1 − S_l/S_l0 ↔ 1 − V_soln/V_soln0. Fração de água: f_W = 1 − w/w0 ↔ 1 − W/W0.
- Cristal por volume inicial de salmoura: X = (φA + Sa)/(φ0·S_l0) ↔ EQUI("Halite")·V_hal/V_soln0.
- Gás por volume inicial de salmoura: G = u·t/(φ0·dx·S_l0) ↔ n_CO2·V_m,CO2(seco, PR)/V_soln0. Em massa: Γ = G·ρ_CO2/(fração de água·ρ_w), em kg CO2/kg água, ↔ n_CO2·M_CO2/W0.
- c_w,aq = y0·V_w/V_m; c_w,ef = (volume de água removido até 99 %)/(volume de CO2 seco passado), tirado do próprio B3.
- Formas fechadas do saltfines: f*_V = 1 − ω_r/c_s; teto Sa_final = φ0·s_wr·ω_r; G_eq = [(1 − c_w)(1 − ω_r) − c_g]/c_w; G_fant = (1 − c_w − c_g)/c_w; posição na faixa β = (G_seco − G_eq)/(G_fant − G_eq).
- Com S1/S1co2, f*_V e a inclinação do ramo coincidem algebricamente com o PHREEQC: os dois usam m_sat, V_hal e SOLN_VOL das mesmas tabelas. Essa parte é consistência da cadeia de calibração, não validação independente.
- Previsão para a comparação de vazão: G_eq(S2) = 583,0 com ω_r (581,9 com ω0, valor da prévia) contra G_PQ com y constante = 589,4 (fator de base da água ≈ 0,989: o saltfines evapora a fração (1 − ω_r − c_g) do volume de salmoura, o PHREEQC 1,0056 L de água por 1,0883 L de salmoura); o efeito de a_w multiplica G_PQ por ~1,1 (1,12 a 60 °C na bateria).

**Métricas.**
- d_fstar_code = |f_V(primeiro passo com cry > 0) − (1 − ω_r/c_s)|;
- d_fstar_PQ = f*_V,sf(S1co2) − f*_V,PQ(com CO2), e o par sem CO2;
- inclinação do ramo −dX/d(V/V0) depois do início, contra c_s e contra o PHREEQC;
- teto: Sa_final/(φ0·s_wr·ω_r) − 1 e salt_err;
- kin_dev(τ) = máx_t |X_sf(τ) − X_sf(τ → 0)| e sua lei de escala;
- G_seco, β(τ, c_w), G_99;
- r_ef = G_99,sf(c_w,ef)/G_99,PQ e r_aq = G_99,sf(c_w,aq)/G_99,PQ;
- fator_aw = G_99,PQ/G_99,PQ(y constante = y0), interno ao PHREEQC;
- water_err da célula, contra o volume "fantasma" previsto (Y presente quando S_l chega a 0).

**Aceitação.**
- Código (classe M se falhar): d_fstar_code ≤ |df_V/dt|·dt; |teto − 1| ≤ 1e-9 e salt_err ≤ 1e-12; G_seco ∈ [G_eq, G_fant] em todas as rodadas; β → 0 linearmente em τ, com G_seco a 0,5 % de G_eq em τ ≤ 0,01; inclinação do ramo a 1 % de c_s em τ = 0,003; ordem 1 em dt; water_err → 0 com τ → 0 (≤ 1e-3 em τ ≤ 0,01) e igual ao volume fantasma previsto a 5 % nos outros casos.
- Cadeia de calibração: |d_fstar_PQ| ≤ 0,003 com S1co2 contra o PHREEQC com CO2 (falha: erro de conversão em V01).
- Entre códigos: r_ef igual ao fator de base da água previsto (≈ 0,985–0,99 para S1, c_g = 0,0263) a 1 % no limite de τ pequeno; r_aq = r_ef/fator_aw a 1 %, o que confirma que a única diferença restante de um c_w constante em 0D é o efeito de a_w (classe E). Com c_w declarado a razão fica perto de 1/51 (classe C).

**Refino.** Malha: nenhuma (célula autônoma). dt em três níveis: ordem 1 para início e G_seco. τ em quatro níveis: separa o atraso cinético (cai com τ) do erro de fechamento (constante). PHREEQC: 101 contra 401 passos de evaporação e dn à metade nos pacotes (mudanças < 1e-4 em f* e < 0,2 % em n_99).

---

### V08 — Cimento numa célula que seca: dissolução bruta na chegada do CO2, saldo após a secagem e finos liberados (B4/D4 a 50 °C) (N3)

**Prioridade:** importante. **Tempo:** 12 min.

**Mecanismo.** Lei mineral com sinal r_d = max(drive, 0)·g_rock + min(drive, 0)·g_pore, drive = φ(c_eq·S_l − M)/(ε·γ); M sobrevive em células com S_l = 0; fines_release = α·max(r_d, 0) (sem reabsorção); D entra em φ e, por Kozeny-Carman, em κ. Em célula fechada vale φM − γD = constante.

**Pergunta.** Pelo PHREEQC, numa célula de salmoura imóvel que seca todo o cimento dissolvido na chegada do CO2 reprecipita, e o saldo é +ALK0·W0/2 (ligeira precipitação, D4). O saltfines devolve D a ≈ 0 na zona seca ou mantém D > 0 (o v3 mostra D = 0,0026–0,0038 e M = 0,0004–0,0005 em x = 0,5 com S_l = 0)? O excesso decai como exp(−g_pore·(t − t_seca)/ε), como a sua própria lei prevê? Quanto o D residual e os finos liberados pela dissolução bruta deslocam o skin?

**Reaproveita.** VTU do v3 (Mineral_dissolvido = M; Porosidade, Sal_retido, Finos_retidos → D = φ − φ0 + Sa + Sf) nos 19 instantes; relações de M4 (∫φM = γ·∫D = 0,06770 a PVI 0,35; finos 4,1223 = 4 + α·∫D). Isso dá D(x, t) antes e depois de S_l(x) → 0 sem rodada nova.

**Lado PHREEQC.** Novo `V08_cimento_secagem/pqi/v08_B4_50C.pqi`, adaptado de `02_secagem_e_sal/B4_calcita_chegada_secagem.pqi`: salmoura de formação 2,5568 m + Calcite + CO2(g) SI −1 a 50 °C (ALK0, Ca_form); chegada do CO2 a 150 atm (dissolução bruta dn_bruto); secagem por pacotes, reaproveitando o gerador de V07 com calcita presente, até 99 % (dn_líq, Ca e ALK contra W). Calcita em excesso (5 % do volume total, 4,8 mol/kgw; a de 23,8 mol/kgw da bateria como sensibilidade). Ponte: B4/D4 da bateria rerodados localmente (saldo +ALK0·W0/2).

**Lado saltfines.**
- (a) Reator da célula 0 como em V07 (P2 salmoura residual saturada em CO2, `c_inlet=1`), com c_e ∈ {0,015; c_e,ΔCa de V01}, γ = 0,042, α = 0,075, `sigma_ai=0`, φ_max_ratio ∈ {1,05 (porta ativa); 3,0 (porta inativa)}, ε ∈ {15; 1,5; 0,15; 0,015}, c_g do conjunto (S0 0,16; S1 0,0263), c_w ∈ {0,08; 0,001559}. Extrair D, M, S_l, g_pore, g_rock, ∫r_d⁺dt e P.
- (b) Pós-processamento do v3 armazenado.
- (c) Recalcular offline κ e o skin do perfil armazenado em PVI 0,35 com D := 0 nas células com S_l = 0 (fórmulas de `observables.py`, peso w_r de L = 100).
- (d) Opcional: 1D truncado L = 8, 400 células, S0, ε ∈ {15; 1,5}, até t = 10,5.

**Mapeamento.**
- Razão adimensional (independe da leitura de γ): R_líq = D_líq/D_bruto, com D_bruto = máx_t D(x, t) antes de S_l(x) < 1e-6 e D_líq = D(x, t) depois. Contraparte: R_PQ = −ALK0·W0/(2·dn_bruto) (≈ −0,13 a 60 °C; recalculado a 50 °C).
- Em célula fechada, D = φM/γ em todo instante (φM − γD = 0 inicialmente), e o limite de equilíbrio (ε → 0) dá D → φ·c_eq·S_l/γ → 0 quando S_l → 0. O saltfines não representa a alcalinidade inicial da salmoura de formação, então o seu limite é R = 0, não R_PQ; a diferença é classe E e pequena.
- Volume de mineral por volume total, se for preciso em absoluto: γ·D (soluto) ↔ dn·V_cal·W_res, W_res = φ0·s_wr/v_b.
- Finos: α·∫r_d⁺dt ↔ r_fc·∫max(r_cal, 0)dt do F4; numa célula com um só pulso de dissolução, G = ∫r_d⁺dt/D_bruto = 1 nos dois códigos.

**Métricas.**
- R_líq(t − t_seca) no reator e no v3, uma l_cry atrás da frente seca e no fim;
- erro da lei de decaimento: máx |D(t)/D(t_seca) − exp(−g_pore·(t − t_seca)/ε)| depois da secagem (porta inativa);
- identidade de célula fechada máx |φM − γD|;
- M_seco/c_e nas células sem água;
- PHREEQC: dn_bruto, dn_líq e |dn_líq − ALK0·W0/2|;
- orçamento de finos: (P + Sf + N − N0)/(α·∫r_d⁺dt);
- viés de skin: skin_k(armazenado) − skin_k(D := 0 nas células secas).

**Aceitação.**
- Código (classe M): identidade ≤ 1e-10; decaimento ≤ 1e-3; orçamento de finos = 1 a 1e-10.
- PHREEQC: |dn_líq − ALK0·W0/2| ≤ 1e-4 mol/kgw.
- Modelo contra PHREEQC: |R_líq − R_PQ| ≤ 0,1 uma l_cry atrás da frente seca. O resultado esperado com ε = 15 é reprovação, com R_líq ≈ 0,6–0,9. Ela é atribuída à escolha cinética (reprecipitação com tempo ε numa célula sem água), e não à discretização, se persistir com o refino e desaparecer com ε → 0. O viés de skin é reportado com sinal (D > 0 eleva φ na zona seca e baixa o skin).

**Refino.** dt em três níveis no reator (ordem 1 da lei de decaimento). Varredura de ε a malha fixa, mostrando R_líq → 0 com ε → 0. No 1D opcional, dx = 0,04/0,02/0,01. PHREEQC: pacote à metade, saldo muda < 1e-5 mol/kgw.

---

### V09 — Frente seca por salmoura residual imóvel: velocidade, CO2 por volume seco, defeito de volume e pré-secagem a jusante (D3 a 50 °C/150 atm) (N4)

**Prioridade:** essencial. **Tempo:** 25 min.

**Mecanismo.** Acoplamento 1D do fechamento de evaporação (w_g = c_w, sem a_w), do flash, do fluxo de C, da cristalização e do encalhe; contabilidade de volume quando o sal cristaliza depois da secagem (C > q).

**Pergunta.** Pela salmoura residual (k_rw = 0 para ŝ ≥ 0,442), a frente seca anda segundo a Rankine-Hugoniot de C com o estado seco efetivamente produzido pelo código? Em que posição da faixa [v_b, v_a] ela fica, e como isso depende de dx, τ e c_w? Com c_w = y0 (aquífero), o CO2 por volume seco bate com a cadeia de pacotes D3 no cenário do saltfines? A teoria de regime permanente prevê que o valor certo em 1D é y0 do aquífero, e não a média do caminho usada em 0D. Qual o tamanho da pré-secagem a jusante que o fechamento constante não produz?

**Reaproveita.** v3 armazenado como contraste com salmoura móvel (0,536 por unidade de tempo; 6,33–6,37 PV de CO2 por PV seco; RH com φ0 0,468); checagem de M1 (0,508/0,496 em 200/400 células, L = 100); valores preliminares da seção 3, item 3.

**Lado PHREEQC.** Novo gerador `V09_frente_seca_residual/gera_d3_50C.py` (sem PhreeqcRM; porta da lógica de `04_dryout_1D_mecanismos/D3_adveccao_gas_CO2.pqi`) que escreve `v09_D3_50C_150atm.pqi`: 10 células de 1 kgw de 2,5568 m saturada em CO2 (pitzer, 50 °C, 150 atm), `Halite 0 0`; pacotes de CO2 seco entram na primeira célula úmida e o gás úmido segue em cascata (SAVE/USE gas_phase); célula aposentada com W < 2 g; dn ≤ min(200 mol; 0,2·W/(M_w·y/(1 − y))); CO2 total para secar cerca de 7 células. Extrair por célula W(n), halita(n), y; n_int (mol de CO2 entre secagens sucessivas); W_{i+1}/W0 quando a célula i se aposenta; balanço global de água. Ponte: D3 da bateria rerodado (7974,9/7954,0 mol; 12,18 % a jusante).

**Lado saltfines.** Domínio truncado (após V02(d)): L = 4, N = 80/160/320 (dx = 0,05/0,025/0,0125) e uma rodada com N = 640. Patch P2 em todo o domínio: salmoura residual saturada em CO2 (S_l = s_wr, Y = ω_r·s_wr com ω_r = ω0(1 − c_g), C = C_from_sg(p, 1 − s_wr)). `c_inlet=1`, `sigma_ai=0`, `alpha_diss=0`, `c_e=0`. Varredura: c_w ∈ {0,08; 0,02; 0,005; 0,001559} × c_g ∈ {0; 0,0263}, constantes de sal S1 (e S0 com c_w = 0,08, para ligar a M1); τ_salt ∈ {0,2; 0,05; 0,0125} com τ_strand = min(0,05; τ/4). Horizonte t_fim = 0,75·L/v_a. Marcha adaptativa com teto dt ≤ min(0,02·0,08/c_w; 0,5); n_cuts registrado; dt à metade uma vez em c_w = 0,001559. Extrair x_dry(t) por três critérios (S_l = s_wr/2, S_l < 2·sl_film, última célula com S_l < 1e-6), C/q, Sa, Y e A nas células secas, S_l à frente, água no efluente (`Probe`) e water_err.

**Mapeamento.**
- Estado à frente: S_l = s_wr, ŝ = 0,442, F_a = 1 − c_w, φ0·C_a = φ0[(1 − s_wr)(1 − c_w) + s_wr·c_g].
- Limite a (sal formado antes da secagem; o poro ocupado pelo cristal sai do volume de CO2): φ_b·C_b = φ0(1 − s_wr·ω_r), F_b = 1, e v_a = u·c_w/(φ0·D_a), D_a = s_wr(1 − ω_r − c_g) + c_w(1 − s_wr).
- Limite b (sal ainda dissolvido quando S_l = 0; CO2 não expulso depois): φ_b·C_b = φ0, v_b = u·c_w/(φ0·D_b), D_b = s_wr(1 − c_g) + c_w(1 − s_wr).
- Velocidade de consistência: v_C = u(F_b − F_a)/(φ_b·C_b − φ0·C_a) com φ_b·C_b medido nas células secas.
- Vazão por volume seco: Π_sf = u/(φ0·v_dry) (PV de CO2 por PV seco, base do poro inicial). PHREEQC: n_int = (W0/M_w)(1 − y0)/y0 = 9762 mol/kgw (analítico); Π_PQ = n_int·V_m,CO2/V_poro,kgw, com V_poro,kgw = v_bCO2/s_wr = 1,950 L, o que dá 328,9 (PR).
- Base de massa (recomendada): Γ_sf = Π_sf·ρ_CO2/[s_wr(1 − ω_r − c_g)·ρ_w] ↔ Γ_PQ = n_int·M_CO2/1000 = 429,6 kg CO2/kg água. Com c_w calculado pelo mesmo V_m, a equação de estado se cancela.
- Previsões para S2 (c_g = 0,0263, ω_r = 0,06342): Π_a = 326,3 e Π_b = 349,0, contra Π_PQ = 328,9. A razão Π_a/Π_PQ = 0,992 vem da base de volume da água: s_wr(1 − ω_r − c_g) = 0,5079 contra 0,5156 físico (cristal × volume aparente do sal). Na base de massa a concordância é ~1/(1 − y0) por construção.
- Com c_w = y0, a concordância em velocidade é em boa parte circular. O conteúdo não circular está em três pontos: o deslocamento para v_b pelo artefato de volume (até +7 % em Π para S2, +14 % para S0), que o PHREEQC, conservando água, não tem; a pré-secagem a jusante; e a confirmação de que, em regime, o 1D usa y0 e não a média do caminho.
- Pré-secagem: δ_sf = 1 − S_l(i+1)/s_wr quando a célula i seca ↔ δ_PQ = 1 − W_{i+1}/W0 (previsão ~10 % a 50 °C, de y_sat/y0 = 0,819).

**Métricas.**
- v_dry por ajuste linear de x_dry(t) entre 0,15L e 0,75L, nos três critérios;
- c_RH = v_dry/v_C − 1 (consistência com o estado seco medido);
- β_f = (v_a − v_dry)/(v_a − v_b), contra dx, τ e c_w, e contra Da_cel = τ·v_dry/dx;
- C/q médio e máximo nas células secas;
- water_err contra o volume fantasma previsto, ∫φ(C − q)₊dx nas células secas;
- teto_1D = Sa médio nas células secas (fora da primeira célula e da zona de atraso)/(φ0·s_wr·ω_r);
- r_frente = Γ_sf/Γ_PQ no regime β_f < 0,05; também em PV, para registro;
- δ_sf e δ_PQ;
- PHREEQC: n_int/analítico − 1.

**Aceitação.**
- Código: |c_RH| ≤ 1 % na malha mais fina (falha: erro no fluxo de C ou no flash; classe M); v_dry ∈ [v_b, v_a] em todas as rodadas; β_f → 0 monotonamente com τ → 0 a dx fixo; teto_1D a 1e-3 de 1; water_err igual ao volume fantasma previsto a 5 %.
- Achado de modelo, reportado com valores: β_f na malha mais fina com τ = 0,2 e c_w físico (S2). Se β_f > 0,1, a velocidade da frente seca depende de dx e de τ pelo artefato de contabilidade de volume (classe M, hipótese H3 com causa identificada), e o skin dos resultados armazenados carrega esse viés.
- Entre códigos: r_frente ∈ [0,99; 1,02] na base de massa com c_w = y0 e β_f < 0,05 (falha com c_RH passando: erro de mapeamento ou de calibração); com c_w declarado a razão fica perto de 1/51 (classe C). Interno ao PHREEQC: n_int a 0,3 % do analítico.
- Pré-secagem: δ_sf ≤ 1e-3 (o fechamento constante não pré-seca); δ_PQ reportado como diferença estrutural (classe E): o c_w constante subestima em ~10 % o CO2 para secar a célula da frente e deixa a frente mais abrupta.

**Refino.** dx = 0,05/0,025/0,0125 (mais 0,00625 num caso): ordem de x_dry e limite de Richardson de v_dry a τ fixo; atenção, porque com τ fixo o limite dx → 0 vai para v_b e não para v_a. τ em três níveis a dx fixo. dt à metade em c_w = 0,001559: v_dry muda < 0,5 %. PHREEQC: dn à metade (n_int muda < 0,2 %) e 10 contra 15 células.

---

### V10 — Depósito de sal na zona seca com salmoura móvel: lei de Rankine-Hugoniot do sal, teto fechado, fator S0/S1, atraso cinético e célula 0 (N4)

**Prioridade:** essencial. **Tempo:** 25 min (rodadas compartilhadas com V12).

**Mecanismo.** Sal entregue à frente seca pela salmoura móvel (Y e A transportados por ψ_l), diluição de ω pelo CO2 dissolvido (ω_frente ≈ ω0(1 − c_g)), atraso de cristalização l_cry = u·τ/φ0, encalhe, e o fator de unidade de c_s/ω0. Platô armazenado: Sa = 0,02118 = 0,973·φ0·s_wr·ω0.

**Pergunta.** O platô é dado pela Rankine-Hugoniot do sal através da frente seca, Sa_platô = T_a − F_a/v_dry, e não pelo teto de célula fechada? A lei vale em S0, S1 e S1g? A razão S0/S1 do depósito segue dessa lei, e não só do fator de auditoria 1,996? O excesso da célula 0 (1,28× o platô) é legítimo? Quanto do perfil depende de τ_salt, que não tem contrapartida no PHREEQC?

**Reaproveita.** VTU do v3 (800 células, 19 instantes; Sa, A, S_l, ω, φ); CSVs de M4 (platô, célula 0 = 0,02704, zona de atraso); `v3_reproducao_perfis_pvi010/035.npz` (campos ocultos C, Y, D); série de malhas do pacote a PVI 0,30 (`v3_confere_conv_study_N125..N2000.json`: platô 0,021588 → 0,021159).

**Lado PHREEQC.** Novo `V10_deposito_sal/pqi/v10_teto_50C.pqi`: para frações de salmoura S_w,ef ∈ {0,558; 0,60; 0,66; 0,70; 1,0} de 2,5568 m, com e sem CO2, a 50 °C/150 atm, o teto por volume total S_s,max = φ0·S_w,ef·m0·V_hal/v_b (base SOLN_VOL), e a diluição v_b0/v_bCO2 = 0,9737. Halita final por célula seca = n0 a 5e-5 (de V07/D1 e V09/D3). O D2/D2b da bateria só é citado como razão de um depósito com salmoura móvel não ter teto no PHREEQC.

**Lado saltfines.**
- (a) S1 e S1g em 500/1000/2000 células até PVI 0,30, dt_max = 20/N (pareadas com a série S0 armazenada no mesmo protocolo; compartilhadas com V12).
- (b) S1 e S1g em 800 células com `v3_params.json` + sobrescritas, amostradas a cada 0,02 PVI até 0,35 (o protocolo de amostragem do v3, cuja sensibilidade à sequência de passos M4 mediu), pareadas com resultados_v3.
- (c) Atraso cinético: S0 e S1 em domínio truncado L = 6, τ_salt ∈ {0,2; 0,1; 0,05; 0,025} com τ_strand escalado (razão 0,25), dx = l_cry/5 (45 a 360 células) e uma rodada com dx = l_cry/10 em τ = 0,05; dt_max = dx/5; t = 9 (equivalente a PVI 0,30).
- (d) Célula 0: rerodar o v3 até PVI 0,10 em 800 células com registro passo a passo de Y, S_l, A e Sa das células 0 a 10 (script de M4, 40 s), e repetir em 400 e 1600.
- Extrair o platô (média das células secas fora das 2 primeiras e da zona de atraso), o estado à frente (primeira célula com S_l > 0,6 adiante de x_dry, e também o critério de M4: 4 células depois de S_l ≥ 0,30), Sa(célula 0) e a largura da zona de atraso.

**Mapeamento.**
- RH do sal: Sa_prev = T_a − F_a/v_dry, T_a = φ_a(Y_a + A_a) + Sa_a, F_a = u·ψ_l,a·(Y_a + A_a) (ψ_salt = ψ_l com χ_gas_salt = 0). Forma simplificada: Sa ≈ φ0·Y_a·[1 − u(1 − f_a)/(φ0·S_l,a·v_dry)] (≈ 0,970·φ0·Y_a no v3; prévia 0,02107 contra 0,02118).
- Diluição: ω_a/ω0 contra (1 − c_g) no saltfines e 0,9737 no PHREEQC. O c_g aparente (0,0263) reproduz o inchamento exatamente; o c_g de gás (0,0488) dilui 2,4 % a mais.
- Fator de conjunto: Sa(S0)/Sa(S1) previsto pela RH do sal de cada rodada; auditoria 1,996.
- Teto de célula fechada com salmoura residual saturada em CO2: φ0·s_wr·ω0(1 − c_g) = 0,018280 (S0) e 0,010616 (S1), que coincide com o PHREEQC com CO2 (φ0·s_wr·m0·V_hal/v_bCO2). Com salmoura móvel ele não é limite superior: a salmoura entrega sal à frente.
- Célula 0: não recebe sal do contorno (Y de entrada = 0), logo é sistema fechado para o sal e Sa(0) ≤ φ0·ω0 = 0,039 (S0) é limite estrito. O excesso sobre o platô vem de a evaporação começar enquanto a célula ainda tem S_l ≈ 1.
- Atraso: largura (de S_l = 0 até 95 % do platô) contra l_cry.

**Métricas.**
- razão_lei = Sa_platô/Sa_prev, por conjunto e malha;
- erro_diluição = ω_a/ω0 − (1 − c_g), e a contraparte física ω_a/ω0 − 0,9737;
- fator_med = Sa_platô(S0)/Sa_platô(S1) na mesma malha e protocolo; desvio contra a previsão pela RH e contra 1,996;
- fração_teto = Sa_platô/[φ0·s_wr·ω0(1 − c_g)] e o mesmo em mol/kgw de salmoura inicial;
- Sa(0)/(φ0·ω0) e Sa(0)/Sa_platô contra a malha;
- largura_atraso/l_cry; sens_τ = Sa_platô(τ = 0,05)/Sa_platô(τ = 0,2) − 1; extrapolação τ → 0;
- ordem observada e limite de Richardson do platô em S1;
- salt_err.

**Aceitação.**
- razão_lei ∈ [0,98; 1,02] em 1000 e 2000 células para S0, S1 e S1g (falha que persiste com o refino: erro de conservação, encalhe ou redissolução; classe M);
- erro_diluição ≤ 0,005; o desvio físico com S1g (−2,4 %) é classe C/E, porque um c_g não serve às duas funções;
- fator_med a 3 % da previsão pela RH; desvio contra 1,996 reportado (o CrossCheck do pacote tolera 10 %). Se a previsão pela RH falha e a auditoria passa, a concordância com a auditoria é coincidência;
- Sa(0) ≤ φ0·ω0 (estrito; violação é fonte espúria de sal, classe M); Sa(0)/Sa_platô não pode crescer com o refino (se crescer, artefato do contorno de entrada);
- largura_atraso/l_cry ∈ [0,7; 1,5]; sens_τ > 2 % é reportado como controle cinético do platô (τ_salt vira parâmetro de calibração sem contrapartida no PHREEQC);
- platô convergido a 0,1 % a partir de 1000 células (já observado em S0); salt_err ≤ 1e-12.

**Refino.** Série S0 armazenada (125 a 2000) e nova série S1/S1g (500, 1000, 2000) no mesmo protocolo: os fatores são formados malha a malha, e o erro de discretização de 1ª ordem se cancela (resíduo conferido pelo nível 2000). τ em quatro níveis com dx = l_cry/5, e uma rodada com dx = l_cry/10: o atraso é comparado entre τ só depois de convergido em dx e dt. Diagnóstico da célula 0 em 400/800/1600.

---

### V11 — Captura de finos amplificada pelo sal retido: lei de captura com perfil de Sa congelado e tendências do F4 (N5)

**Prioridade:** importante. **Tempo:** 15 min.

**Mecanismo.** ret_fines = g_pore·λ·lam_amp·|u|·ψ_fines·P com lam_amp = 1 + b_λ(Sa + Sf)/φ0 e g_pore = clip((φ − φ_min)/(φ0 − φ_min)); em regime o perfil não depende do portador (ψ_l ou ψ_g).

**Pergunta.** Sobre um perfil realista de sal na zona seca, o saltfines captura finos exatamente pela lei declarada (produto discreto G_i = G_0·Π_k 1/(1 + k_k·dx), k = g·λ·lam_amp)? Ele concorda com uma coluna PHREEQC independente que usa o mesmo coeficiente por célula? A tendência do F4 (fração de finos que escapa caindo de 25,9 % para 2,4 % e ≈ 0 com β = 0, 5, 20) aparece com a mesma estrutura e com a magnitude prevista ln E(b)/ln E(0) = 1 + b·⟨g·Sa⟩/(φ0·⟨g⟩)?

**Reaproveita.** Perfil Sal_retido do VTU v3 em PVI 0,35 (x < 8; platô 0,0212 até x ≈ 5,5) e perfil S1 de V10(b); F3 local idêntico à bateria; varredura F4 de 12 casos refeita por M2 (≤ 0,02 pp da bateria).

**Lado PHREEQC.** Gerador `V11_captura_amplificada/gera_f3amp.py` → `v11_F3amp.pqi`, a partir de `F3_filtracao_profunda.pqi`: N células de dx (unidades do modelo lidas como m), `-time_step dx/v` (v = u/φ0), `-dispersivities 0`, `-diffusion_coefficient 0`, `flux flux`. Taxa Fines_ret = lam·g·(1 + b·sa/φ0 + b·M)·vel·c·TOT("water"), com sa_i por célula em `-parms` (do perfil congelado do saltfines) e g_i = (φ0 − sa − φ0·M − φ_min)/(φ0 − φ_min) calculado no BASIC (inclui a realimentação por Sf). Variante sem o termo em M reproduz o F4 (amplificação só pelo sal). Extrair c nas faces e o retido M_i após 3 trânsitos.

**Lado saltfines.** Domínio truncado L = 8, N ∈ {80; 160; 320; 640}. `Params(c_inlet=0, tau_salt=1e9, c_e=0, alpha_diss=0, sigma_ai=0, use_meniscus=False, lambda_salt=0, chi_gas_fines=0, lambda_fines ∈ {0.5; 2.5}, b_lambda ∈ {0; 5; 20})`. Com τ_salt = 1e9 o sal fica congelado (dis_ret ~ 1e-9 do normal). Patches documentados: P2 `set_state(Sa=perfil interpolado)` e P1 `inlet={'P': 1e-5}` (e 1e-3 para ativar a realimentação por Sf). Horizonte 3 trânsitos (t = 3·L·φ0/u = 7,2). Variante (b), portador gás na zona seca: estado seco (S_l = 0, C = 1, Y = 0), `c_inlet=1`, `chi_gas_fines=1`, P injetado no gás, para testar a independência do portador. Extrair G = ψ·P, Sf, g_pore, efluente de P e fines_err_in.

**Mapeamento.**
- λ (1/unidade do modelo) ↔ 1/m; k_i = g_i·λ·lam_amp,i idêntico nos dois códigos por construção das PARMs.
- c do PHREEQC (por kgw = por volume poroso) ↔ G = ψ·P (fluxo fracionário) em regime; M_ret por kgw ↔ Sf/φ0.
- β do F4 (por mol de halita por kgw) ↔ b_λ·V_hal/(φ0·V_total), isto é, b·Sa/φ0 = β·n_hal.
- Número de captura N_c = ∫g·λ·lam_amp dx sobre a zona seca; E = G(x = 5,5)/G0; exato e^(−N_c) contra o DG0 Π(1 + k·dx)^(−1). A varredura F4 é comparada via N_c, não pelos seus parâmetros arbitrários.
- Só regime permanente: a água por célula do PHREEQC é fixa, enquanto o poro do saltfines é φ0 − Sa (a chegada transitória difere em até 7 %).

**Métricas.**
- identidade discreta: máx_i |G_i/G_{i−1} − 1/(1 + k_i·dx)| em regime;
- E no saltfines, no PHREEQC e e^(−N_c);
- razão de amplificação ln E(b)/ln E(0) contra 1 + b·⟨g·Sa⟩/(φ0·⟨g⟩);
- razão de Sf por volume dentro e fora da zona salina (F4: ~10× na célula com halita);
- independência do portador: máx |G_salmoura − G_gás|;
- realimentação: variação de E entre P0 = 1e-5 e 1e-3 (ausente no F4 original);
- orçamento de finos: injetado = efluente + P armazenado + Sf.

**Aceitação.**
- Código (classe M): identidade ≤ 1e-8; orçamento ≤ 1e-12 relativo; independência do portador ≤ 1e-8.
- E do PHREEQC a 1e-4 de e^(−N_c) (valores de face); E do saltfines igual ao DG0 analítico a 1e-8; a diferença saltfines − PHREEQC igual ao viés do DG0 (+10,2 % com λ·dx = 0,05), caindo em 1ª ordem. Se não cair, há erro de modelo ou de mapeamento (g_pore ou ψ diferentes do declarado).
- Razão de amplificação a 1 % na malha mais fina.
- Tendência: E(b) monótona e coerente com o F4 via N_c. As magnitudes do F4 não são alvo (parâmetros arbitrários, regra N5 da bateria).

**Refino.** dx = 0,1 → 0,0125 nos dois códigos com as mesmas células (λ·dx de 0,05 a 0,006 com λ = 0,5, até 0,25 com λ = 2,5). Ordem do erro de E contra e^(−N_c): 1 no saltfines e ~0 no PHREEQC (faces exatas). Regra da bateria: λ·dx ≤ 0,01 para erro de 2 %. dt à metade uma vez (perfil permanente independe de dt).

---

### V12 — Consequências ponta a ponta: conjuntos calibrados pelo PHREEQC contra o caso base armazenado, atribuição por constante e escala de tempo de c_w (N5)

**Prioridade:** essencial. **Tempo:** 30 min (rodadas em paralelo; S1/S1g compartilhadas com V10).

**Mecanismo.** Modelo completo: como cada fechamento (c_s e ω0, c_g, c_w, c_e/γ) se propaga para o depósito de sal, a velocidade da frente seca, a porosidade, κ, skin_k, skin_ap, k_glob e a chegada de CO2 na saída.

**Pergunta.** Rodando com as constantes calibradas (V01), as saídas mudam como preveem as leis de fechamento estabelecidas em V07, V09 e V10? Em particular: o fator de sal pela RH do sal (V10); a razão de velocidades da frente seca pela RH de C (V09); e, com c_w físico, a frente avançando por salmoura já drenada, de modo que o platô se aproxima do teto de célula fechada do D1 (V07), que passa a ser a referência PHREEQC relevante. Qual constante domina a mudança do skin, e qual a banda de incerteza de fechamento sobre skin e k_glob?

**Reaproveita.** S0 = resultados_v3 (800 células, `v3_params.json`, histórico e VTU) e a série de malhas do pacote a PVI 0,30 (125–2000; skin 115,70 → 103,27; Richardson ≈ 98); `tests/reference_v3.json`; skin_k histórico 51,62/83,12/105,75/115,18 em PVI 0,10/0,20/0,30/0,35.

**Lado PHREEQC.** Nenhuma rodada nova. Entram como constantes: conjuntos e bandas de V01 (c_g pitzer × phreeqc.dat ~17 %; c_w EOS 6 % e caminho 18 %); c_w,ef e fator_aw de V07; Π_PQ, v_a e v_b de V09; teto com CO2 de V07/V10; leitura de c_e de V06.

**Lado saltfines.**
- (a) Compartilhadas com V10: S1 e S1g em 800 (protocolo v3, PVI 0,35) e em 500/1000/2000 (PVI 0,30, dt_max = 20/N).
- (b) Um de cada vez a partir de S0, 800 células, protocolo v3: só c_s + ω0 (valores S1); só c_g = 0,0263; só c_g = 0,0488; só c_w = 0,001559; só c_e por ΔCa. Mais S2 e S3 completos (S3 só se V06 e o autor fixarem a leitura).
- (c) Longas, 400 células, até 10 PVI (t = 300): S0, S2 e c_w ∈ {0,02; 0,005} (demais S0). `dt_max=0.1` em Params e teto imposto pelo harness com `m.step(min(m.dt_next, teto))`: 0,02 até PVI 0,5 (saída do choque BL) e 0,1 depois; repetição de S2 com teto 0,05. n_cuts registrado. Uma rodada de c_w = 0,02 em 800 células.
- Histórico a cada 0,02 PVI (curtas) e 0,1 PVI (longas): skin_k, skin_ap, k_glob, J, x_dry (três critérios), platô de Sa, ∫Sa, ∫Sf, ∫D, κ_mín, estado à frente seca, chegada de CO2 em x = L (`Probe`), water_err, salt_err, fines_err.

**Mapeamento.**
- Mesmas unidades dos dois lados (todas as rodadas são saltfines); o PHREEQC entra pelas constantes e pelas leis fechadas.
- Sal: Sa(Sk)/Sa(S0) previsto pela RH do sal com os estados à frente de cada rodada (V10).
- Frente seca: com c_w físico (S2), o tempo para a frente avançar uma célula é ~51× maior. Perto do poço, S_l já caiu para perto de s_wr (k_rw → 0), e a frente avança por salmoura quase imóvel; a previsão é Sa_platô → T_a − F_a/v_dry com T_a → φ0·s_wr·ω0(1 − c_g). Como v_dry é pequeno, a correção F_a/v_dry pode passar de 5 % mesmo com 1 − f ~ 1e-4, e é medida.
- Equivalência de escala de tempo: x_dry(t; S2) contra x_dry(t·c_w,S2·D_S1/(c_w,S1·D_S2); S1), com D da RH de V09 avaliada no estado à frente medido.
- Chegada de CO2: PVI em que o CO2 aparece em x = L por conjunto (S0 ≈ 0,36–0,40).
- Skin: sem contrapartida no PHREEQC. Reportado como elasticidade E_k = Δln skin/Δln constante_k e como banda induzida pelas bandas de V01.

**Métricas.**
- fator_sal = ∫Sa(S0)/∫Sa(Sk) e razão de platôs em PVI 0,35, contra a previsão de V10 e contra 1,996;
- platô S2 (rodada longa, x_dry > 1) contra φ0·s_wr·ω0(1 − c_g) e contra a RH do sal; S_l à frente contra s_wr;
- razão de velocidades v_dry(S2)/v_dry(S1) contra a previsão;
- PVI para x_dry = 1 (S0 ≈ 0,07; S2 previsto ≈ 3–4);
- skin_k, skin_ap, k_glob e κ_mín em PVI 0,35 por conjunto; elasticidades E_k;
- interação = ln(skin(S2)/skin(S0)) − Σ_k ln(skin(k isolado)/skin(S0));
- invariância do skin a x_dry igual entre c_w (reportada, não critério);
- banda de skin em PVI 0,35 sobre as bandas de V01 (c_g 0,0263–0,0488; c_w aquífero/efetivo ±6 %).

**Aceitação.**
- A nova rodada S0 em 800 células reproduz o histórico armazenado (|Δskin_k| ≤ 1e-10; reprodutibilidade armazenada 2,2e-13), condição para qualquer razão.
- fator_sal a 3 % da previsão de V10 em 800 e 2000 células; a diferença para 1,996 é reportada.
- Platô de S2 a 3 % da RH do sal com o estado medido; a distância ao teto de célula fechada é reportada (prevista < 6 %), o que liga o resultado de campo ao D1 do PHREEQC.
- Razão de velocidades a 5 % da previsão; equivalência de tempo com x_dry a menos de 1 célula em 0 ≤ x_dry ≤ 3. Falha indica que c_w se acopla à estrutura BL/salmoura móvel e que os resultados com c_w declarado não podem ser reescalados no tempo (achado de modelo).
- Todas as rodadas com salt_err e fines_err ≤ 1e-12 e n_cuts reportado.
- Skin e k_glob não têm critério contra o PHREEQC. O teste passa se as elasticidades estiverem convergidas (1000 contra 2000 células a 5 %) e a interação for reportada. Diferenças declarado × calibrado maiores que a banda de skin são classe C do S0. Esperado: a parcela de sal no skin cai cerca de 2×, e o PVI para atingir uma dada zona seca sobe cerca de 50×.

**Refino.** S1/S1g em 500/1000/2000 com dt_max = 20/N, pareadas com a série S0 armazenada (ordem observada do skin p ≈ 0,45; Richardson por conjunto); todas as razões formadas na mesma malha e no mesmo protocolo. Longas: teto 0,1 contra 0,05 em S2 (x_dry e skin em 10 PVI a 1 %); c_w = 0,02 em 400 contra 800 células.

---

## 5. Correções de mapeamento feitas sobre os planos

1. **c_e por ΔCa.** No saltfines M = 0 quando χ = 0. O c_e físico é o excesso de Ca_eq sobre a salmoura de formação, não o Ca_eq absoluto (0,001348 de M3 é limite superior).
2. **Truncamento.** A busca de linha `bt` e o critério de parada são globais; a identidade vale na tolerância do Newton (medido 4,8e-12; critério 1e-9), não a 1e-10 em qualquer caso.
3. **Platô de sal com salmoura móvel.** A lei é a RH do sal, Sa = T_a − F_a/v_dry; a forma φ0·S_l·ω omite o fluxo de salmoura que deixa a frente (~3 % no v3, possivelmente > 5 % com c_w físico).
4. **Frente seca.** Há dois limites de RH (v_a, v_b), conforme o sal cristalize antes ou depois da secagem; a "similaridade em c_w" não é exata, porque τ e o artefato de volume a quebram. Os critérios usam o estado seco medido.
5. **Vazão de secagem em 0D.** O flash evapora o volume não-CO2 inteiro da salmoura (inclusive o sal dissolvido); as formas fechadas são G_eq e G_fant, e a comparação com o B3 precisa do fator de base da água (≈ 0,985–0,99) além do fator de a_w.
6. **Salmoura residual saturada em CO2.** O estado inicial de V07 e V09 usa ω_r = ω0(1 − c_g), mesma base da salmoura pré-saturada dos pacotes PHREEQC; com S1 o teto resultante coincide com o do PHREEQC com CO2 (0,010616).
7. **Redissolução (B5).** Além da correção de poro ocupado (1 − Sa0/φ0), entram o fator de poro liberado (1 − c_s) e a base de volume de Δc; o desvio físico esperado é +4 % (S1) e +8 % (S0), estrutural.
8. **Base de PV.** Em frentes com gás residual ou halita, o PHREEQC mantém 1 kgw por célula nas duas regiões e o saltfines não: o v de cada lado é declarado (no C4, descartado, o erro seria um fator 1/(1 − S_g0) = 1,25).
9. **Escalas de comprimento.** Dissolução v·ε (50), não u·ε·γ/φ0 (2,1); cristalização v·τ/(1 − c_s) (0,90 em S0), não v·τ (0,667). Achados de documentação para o autor, sem mudança no modelo.
10. **"Solubilidade efetiva c_s(1 − A − P)".** É por volume poroso. Por volume de salmoura a solubilidade continua c_s; as comparações usam Y/S_l.
11. **Onset f* com S1.** f*_V e a inclinação do ramo coincidem algebricamente entre os códigos quando S1 vem das mesmas tabelas; isso é consistência de calibração, não validação independente.
12. **Skin em domínio truncado.** O peso w_r depende de `domain_length`; skin e k_glob são recalculados offline com L = 100.

---

## 6. O que não é validável com o PHREEQC

- **Escoamento multifásico:** Brooks-Corey, s_wr = 0,558, razão de viscosidades, choque de Buckley-Leverett (≈ 79,8 em PVI 0,30), saturação da salmoura que chega à frente seca (S_l ≈ 0,66 no v3). O PHREEQC não tem mobilidade nem pressão; V09 e V10 usam estados em que uma fase é imóvel ou tomam S_l,frente do próprio saltfines.
- **Refluxo capilar e suprimento de sal à zona de evaporação (D2/D2b):** o saltfines não tem pressão capilar. O depósito do caso base é o limite sem capilaridade, e o skin correspondente é um limite inferior com respeito a esse mecanismo.
- **Dependência de y_H2O com a_w e variação dos fechamentos ao longo da evaporação** (c_g −50 %, c_w −18 % do aquífero à saturação; c_s −3 % com CO2): V07 e V09 medem o erro, mas um fechamento constante não o remove.
- **As duas funções de c_g** (massa de CO2 na base de gás, 0,0488; inchamento na base aparente, 0,0263): o PHREEQC mostra a inconsistência, mas não a resolve.
- **Cinética de cristalização e encalhe** (τ_salt, τ_strand, sl_film, θ_dry): a halita do PHREEQC está em equilíbrio. Só o limite τ → 0 é comparado.
- **Cinética mineral e propriedades da rocha** (ε_diss, γ_diss, φ_max_ratio, α_diss): não são termodinâmicas; a leitura de γ_diss precisa vir do autor; a convenção de c_e de Wang et al. (2022) fica 3–4× acima do volume de dolomita do PHREEQC.
- **Equilíbrio carbonático não linear e corrosão de mistura:** Ca_eq ~ f_CO2^0,28 contra c_eq linear em χ; V06 mede o tamanho do erro.
- **Física de finos:** destacamento por menisco (σ_ai, b_mrf, τ_men), arraste pelo gás (χ_gas_fines), valores físicos de λ_fines e b_λ. F3/F4 só verificam a forma da equação, o balanço e as tendências.
- **Dano e injetividade:** β_a, β_f (provisórios), n_kc, κ, skin_k, skin_ap, k_glob, J, RD, RP. Exigem dados de core-flood.
- **Conservação de água (H3):** o PHREEQC conserva água; ele só mede o tamanho do defeito do saltfines (V07, V09), cuja causa foi identificada (seção 3).
- **Equação de estado do gás:** Peng-Robinson do PHREEQC com ~6 % de viés contra Span-Wagner (CoolProp ausente); toda conversão em volume de gás carrega essa banda.
- **Gradientes de pressão, compressibilidade e exsolução** (C4 sim B), **salmouras multicomponentes e troca iônica** (F1, F2), **temperatura** (A4) e o **acoplamento SNIA** (E1–E6): fora do escopo de um modelo isotérmico, incompressível, de NaCl puro, que não chama o PHREEQC.
- **Concordância absoluta com os CSVs da bateria:** o pitzer.dat 3.8.6 difere em +0,4 a +0,6 % no CO2 do banco da bateria (PHREEQCi 3.9); o phreeqc.dat não reproduz a bateria. Comparações absolutas usam rerodadas locais.
- **Geometria radial/2D** (five-spot, captura dependente da velocidade perto do poço): o PHREEQC é 1D com velocidade uniforme, e o five-spot armazenado está incompleto (11 de 76 VTU indexados).

---

## 7. Testes descartados ou fundidos

| Origem | Destino | Motivo |
|---|---|---|
| termo V05 (C4, dissolução de CO2 residual) | descartado | a velocidade é fixada algebricamente por c_g; exige s_gr > 0, caminho de relperm ausente do caso base; o plano comparava v_f/v com v = u/φ0 de um lado e 1 kgw residente do outro (erro de base 1/(1 − S_g0)); a questão da base de c_g fica em V01 (analítica) e nas rodadas S1g de V10/V12 |
| mecanismos V06 (D2/D2b, co-injeção de salmoura) | descartado | a taxa de regime é a identidade de balanço de sal (já ≤ 1e-12 via `balances_with_inflow`); o limiar Λ* = 1 − ω_in/c_s é algebricamente o f* de V07; a posição do depósito contra Λ depende de refluxo capilar, ausente; co-injeção não está no caso base |
| numérica V11 (F4, linearidade da liberação) | parcialmente em V11 | a liberação é trivialmente linear em α com b_λ = 0; com b_λ > 0 a autoamplificação por Sf do saltfines não tem contrapartida no F4; as tendências de captura ficam em V11 |
| mecanismos V11, numérica V02/V03, termo V02 (parte C1) | V02 | mesmo traçador e mesma regra de α_num; portador de gás como item (b) |
| numérica V05, termo V02 (parte C3), mecanismos V08 (parte C3) | V03 | mesma relaxação linear |
| numérica V04, mecanismos V09 (parte F3) | V04 e V11 | F3 de código em N2; amplificação pelo sal em N5 |
| numérica V07, termo V06 | V05 | mesma frente B5; critérios corrigidos (item 7 da seção 5) |
| numérica V06, termo V09, mecanismos V12, mecanismos V08 (parte D4b) | V06 | mesma frente C2; perda por volume de salmoura = leitura R1 |
| termo V03/V04, numérica V08, mecanismos V02 | V07 | mesma célula 0D |
| mecanismos V07 | V08 | mantido |
| termo V07, numérica V09, mecanismos V03 | V09 | mesma frente seca; "similaridade em c_w ≤ 1 %" substituída pela RH com estado seco medido; extrapolação para c_w físico substituída por rodada direta |
| termo V08, numérica V10, mecanismos V04 e V05 | V10 | mesmo depósito; lei corrigida para a RH do sal |
| termo V10, mecanismos V10 | V12 | mesma propagação; invariância do skin a x_dry igual fica como métrica reportada (τ_men e ε quebram a invariância por construção) |
| numérica V04(c) (rodadas do caso base) | tabela analítica em V04 | a lei discreta verificada em (a) dá o viés sem rodada |
| todos: five-spot, E1–E6, A4, B2, F1, F2a/b | não validáveis | ver seção 6 |

---

## 8. Ordem de execução sugerida

1. V01 (10 min) e, em paralelo, a parte (d) de V02.
2. V02, V03 e V04 em paralelo (≈ 15 min).
3. V05, V06, V07 e V08 em paralelo (≈ 15 min).
4. V09 (≈ 25 min) em paralelo com as rodadas compartilhadas S1/S1g de V10/V12 (≈ 13 min de CPU cada conjunto; 2000 células é o mais longo, ~6,5 min).
5. V10 (análise) e V11.
6. V12 (rodadas longas e um de cada vez, ≈ 30 min em paralelo).

Cada LEIAME de teste termina com uma tabela de veredito (métrica, valor, referência, critério, passou, classe) gerada a partir de `resultados/veredito.json`.

---

## 9. Decisões do autor (13/10/2026)

Esta seção acrescenta, sem reescrever o que está acima, as três decisões que o autor tomou depois do relatório de validação (`../RELATORIO_VALIDACAO.md`, seção 6.0). O texto vinculante é `DECISAO_AUTOR_escada.md`. As seções 1 a 8 ficam como foram escritas em 07/10/2026; onde elas divergem desta seção (a tabela 2.6, a regra 2.7 e as classes pré-atribuídas nos blocos de cada teste), vale esta seção. Nenhum critério numérico, valor medido ou resultado de aprovação/reprovação dos testes mudou; mudaram a classe de algumas reprovações e a leitura do encadeamento.

### 9.1 Classe S (acrescentada à tabela 2.6)

| Classe | Critério |
|---|---|
| S: solver (tolerância da iteração não linear) | o erro cai com a tolerância de parada do Newton (`snes_rtol`, `snes_atol`), sem mudar a física, e não cai com dx, dt ou τ; o erro de balanço de cada passo é o resíduo remanescente do Newton |

S é distinta de D, porque o erro não cai com dx, dt ou τ pela metade, e de M, porque a forma fechada da lei do saltfines é conservativa: a identidade discreta do balanço vale a 10⁻¹⁵ (V07 e V12) e o esquema não tem defeito de conservação. Recebem S:

1. as reprovações de balanço de sal e de finos que se demonstrou, ou se atribuiu com evidência, virem do resíduo remanescente do Newton (V02, V04, V07, V08, V10, V11, V12; o V05 tem uma linha de mesma natureza, demonstrada na auditoria r3);
2. as reprovações do V02 que vêm do comportamento do Newton em meio virgem (cauda de E_ref e cortes do passo inicial, jacobiano degenerado em C = 0);
3. as linhas que o V07 e o V12 rotulavam, provisoriamente, "D [solver]".

Cada linha reclassificada registra a evidência: **demonstrada** (patch P3 no V07 e no V12; auditoria ou estudo que mostrou o erro cair com a tolerância no V02, V05 e V08) ou **atribuída** (causa documentada, sem repetição com a tolerância apertada: V02 `balancos_b`, V04, V10, V11). As 16 linhas que passaram a S (15 reprovadas e 1 registrada, esta do V07), mais o pH (D1) e a anotação do β_f (V09), estão com a evidência de cada uma na seção 3 de `resultados_gerais/tabela_resumo.md`, gerada do campo `decisao` dos `veredito.json` por `comum/aplica_decisoes.py`.

### 9.2 Leitura revista da regra 2.7

- **V01.** `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³) passa a ser grandeza informativa, registrada sem critério de aprovação (D1): o pH não entra em nenhuma equação do saltfines, e densidade, a_w, CO₂ dissolvido, ω e m_sat concordam a 10⁻⁵. **V01 deixa de interromper a escada.**
- **Gatilho.** A regra 2.7 só dispara por falha de **classe M de código ou modelo** de um teste que verifica o código. Uma reprovação de classe S ou D **não reprova o teste**. Com isso V07 não está reprovado e as conclusões de sal de V09, V10 e V12 deixam de estar suspensas. As falhas de classe C e E, e as sem classe (desvio de especificação, H3, ponte), nunca dispararam a regra.
- **V02 e V03 e as frentes (D2).** As comparações de frente de V04 a V06 e de V09 a V11 **são interpretadas com as ressalvas registradas no V02, no V03 e no V06**: conservação a cerca de 10⁻¹¹ e não à precisão da máquina; custo do Newton quando uma frente entra em região com C = 0 (V02); ordens pré-assintóticas que seguem a forma fechada (V03); cortes de passo da configuração DEF do V06 com Cr ≤ 1, ainda sem explicação e todos fora da janela de ajuste, que ficam como **pendência aberta**.
- **Achado de modelo β_f (V09).** O β_f = 0,434 do V09 continua classe M, mas é **achado de modelo** (hipótese H3: sal fantasma e defeito de água), não defeito de implementação. Ele não aciona a regra 2.7 contra o V09, porque a regra trata de testes que verificam o código.

### 9.3 Recomendação ao pacote (não aplicada)

Expor `snes_rtol` e `snes_atol` em `Params` e documentar que as verificações de conservação exigem `snes_rtol = 1e-12`. Não há par único de tolerâncias que sirva com folga ao V07 e ao V12 (V07 LEIAME, seção 6.6; V12 LEIAME, seção 6.7). O pacote não foi editado.

### 9.4 Efeito sobre a escada

| Ponto da seção 2.7 | Leitura de 07/10/2026 (seção 2.7) | Leitura revista (esta seção) |
|---|---|---|
| V01 reprovado: para tudo | falha de ferramenta no pH interrompia a escada | o pH é informativo; V01 não interrompe |
| V02 ou V03 reprovados: nenhuma comparação de frente é interpretada | letra da regra | as frentes de V04 a V06 e V09 a V11 são lidas com as ressalvas de V02, V03 e V06 |
| V07 reprovado: as conclusões de sal de V09, V10 e V12 ficam suspensas | falha do salt_err (M pela matriz) | salt_err é S e o início da cristalização como escrito é D; nenhum reprova o teste; sem suspensão |
| V09 e V10 alimentam V12; V10 fornece Sa para V11 | inalterado | inalterado |

Os blocos de cada teste (seção 4) conservam o texto original, inclusive "Código (classe M se falhar)" para o salt_err do V07: a classe de uma falha que se mostra tolerância do Newton é S, não M.

### 9.5 Reprodução

`comum/aplica_decisoes.py` contém as regras (teste, métrica, evidência, fonte) e é chamado por `comum.vcomum.veredito` a cada linha gravada; qualquer `compara.py` reexecutado reproduz a classificação. Como rede de segurança idempotente, `roda_tudo.py` o executa antes de `comum/gera_tabela_mestra.py`.
