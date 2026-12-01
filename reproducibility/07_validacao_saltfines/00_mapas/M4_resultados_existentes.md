# M4. Resultados saltfines já existentes e o que eles permitem validar

Mapeamento para os projetistas de teste da validação saltfines x PHREEQC. Fonte: leitura de
`resultados_v3/`, `resultados_fivespot/`, `cilamce_presentation/verificacao_numerica/`,
`saltfines/tests/reference_v3.json` e `compositional_salt/` (somente leitura; nada foi alterado em
`co2-injection/participants/fabio_martins`, nada foi commitado), mais extração própria dos 19 VTU do caso base v3
com `vtk` (nunca `meshio`).

Convenção: **[armazenado]** vem direto de arquivo já existente; **[extraído]** foi calculado aqui a partir dos
VTU armazenados; **[rodado]** exigiu uma execução nova do pacote nesta tarefa (curta, listada na seção 9);
**[derivado]** vem de leitura/álgebra e não foi conferido por execução.

Arquivos desta tarefa (pasta `00_mapas/existentes/`):

| arquivo | conteúdo |
|---|---|
| `m4_extrai_v3.py` | lê os 19 VTU com `vtk` e calcula as métricas por snapshot; não importa o `saltfines` |
| `v3_metricas_por_snapshot.csv` | 1 linha por snapshot (18 snapshots com t > 0 mais o inicial, 68 colunas): frentes, Sa, A, Y reconstruído, tetos, inventários de sal e CO₂, finos, mineral, φ, κ |
| `v3_zona_seca_perfis.csv` | perfil por célula (x, S_l, S_g, Sa, A, Y, φ, κ) da zona seca + 2 células, todos os snapshots |
| `v3_resumo_frente_seca.json` | posição da frente por 3 critérios, ajustes lineares de velocidade, estados de Rankine-Hugoniot, vazão de CO₂ |
| `m4_reproduz_e_campos_ocultos.py`, `v3_reproducao_campos_ocultos_pvi010.json`, `..._pvi035.json`, `v3_reproducao_perfis_pvi*.npz` | reexecução do caso base (800 células) para recuperar os campos que o VTU não grava (C, z, χ, w_g, Y) e provar que o VTU armazenado é reproduzível |
| `m4_confere_conv_study.py`, `v3_confere_conv_study_N{125,250,500,1000,2000}.json`, `v3_pacote_vs_script_serie_malha_pvi030.csv` | mesma série de malha do `verificacao_numerica`, mas com o **pacote** `saltfines`, mais o patamar de Sa que a série original não guarda |

Nenhum patch de execução foi usado: os dois scripts que rodam o modelo chamam só `Params`, `build_model`
(harness da pasta 07, sem `inlet`/`initial`) e `advance_to_pvi`/`observables`/`profile`/`snapshot`.

---

## 0. Resumo

1. O caso base v3 (800 células, PVI 0,35, parâmetros padrão) está completo em 19 VTU. Os 11 campos gravados
   são `Saturacao_gas, Saturacao_liquido, Salinidade_omega, Sal_suspenso, Sal_retido, Finos_suspensos,
   Finos_retidos, Finos_aderidos, Mineral_dissolvido, Porosidade, k_sobre_k0`. **Não** estão gravados `C`, `Y`, `D`,
   χ, `w_g`. `Y` e `D` se reconstroem (seção 2); χ e `w_g` na zona seca, não.
2. **Reprodutibilidade.** Reexecutar o pacote com `v3_params.json`, avançando nas amostras do histórico
   (0,02 PVI), reproduz o VTU armazenado em PVI 0,10 **exatamente** (diferença 0,0 nos sete campos comparados) e em
   PVI 0,35 com diferença ≤ 2,2·10⁻¹³ [rodado]. Os campos ocultos custam 2 min de CPU.
3. **Frente seca** (S_l cruza 0,30): x = 4,74 em PVI 0,30 e 5,52 em PVI 0,35. Velocidade ajustada
   0,536 por unidade de t (t ≥ 3), isto é 16,1 em x por PVI (0,161 L/PVI). Rankine-Hugoniot com os estados lidos
   nos campos dá 0,468 (φ₀) e 0,558 a 0,600 (φ da zona seca), e a medida cai entre os dois (seção 3).
   A velocidade secante entre snapshots oscila (0,48 a 0,58 com S_l = 0,30; 0,42 a 0,63 com a última célula seca)
   porque a frente anda em saltos de célula (Δx = 0,125): só os ajustes valem.
4. **CO₂ para secar:** 6,33 a 6,37 volumes porosos de CO₂ injetado por volume poroso de rocha seca (PVI ≥ 0,28);
   6,65 em PVI 0,10 (transitório). A estimativa simples `s_wr/c_w` = 6,975 fica 10 % acima; a estimativa com a
   água efetivamente presente à frente, `S_l(1 − c_g − ω)/c_w` = 6,0, fica 5 % abaixo.
5. **Sal retido na zona seca:** patamar `Sa` = 0,02118 a 0,02119 (mediana em 1 ≤ x ≤ x_seco − 1), constante no
   tempo e **independente da malha a 0,1 %** de 1000 células em diante. É 97,3 % do teto de sistema fechado
   φ₀ s_wr ω₀ = 0,021762 e 48,7 % de φ₀ s_wr c_s = 0,043524. Coincide (0,96 a 1,00) com φ₀·Y da salmoura à frente,
   que tem S_l ≈ 0,66 e ω ≈ 0,108, não s_wr e ω₀. A proximidade do teto `φ₀ s_wr ω₀` é parcialmente acidental
   (seção 4.2).
6. **Balanços** [extraído]: sal fecha em 0,085 % usando só os campos gravados (o resto é Y em células com ω
   saturado); finos e CO₂ fecham a 1e-12 (CO₂ conferido em [rodado]); água não fecha (−0,4 % a +2,0 %, hipótese H3).
7. **Verificação numérica.** A série 125 a 8000 células existe, mas foi rodada com o *script*
   `compositional_salt/3_phase_salt_and_fines_v3.py`, não com o pacote. Repetindo o protocolo com o pacote
   (125 a 2000 células) o `skin_k` fica 4,1 a 4,8 % menor, K_glob 0,1 a 1,6 % maior e `x_seco` 0,06 a 1,4 % diferente
   [rodado]. As ordens observadas e a conclusão qualitativa se mantêm; os valores absolutos do skin do script não
   devem ser citados como se fossem do pacote (seção 5).
8. Para a validação, o que dá para fazer **só com resultados armazenados** é: velocidade da frente seca contra
   Rankine-Hugoniot e contra o grupo `S_l/c_w`; teto de sal e sua origem; fechamento de massa; incerteza
   de malha da frente, do skin e do patamar de Sa. O que exige **rodada nova**: tudo que muda parâmetros
   (versão calibrada em unidades, `c_w` físico, `tau_salt` → 0 no pacote), célula 0D fechada (início da
   cristalização, f*), traçador (dispersão numérica), Da por célula, F3, B5, e qualquer perfil de Y ou CO₂ (seção 8).

---

## 1. Inventário

| pasta/arquivo | o que há | situação |
|---|---|---|
| `resultados_v3/v3_params.json` | `Params` do caso base: 800 células, `dt_max` 0,02, `c_g` 0,16, `c_w` 0,08, `c_s` 0,26, `omega_0` 0,13, `tau_salt` 0,2, `s_wr` 0,558 ... | completo; **não calibrado** (fechamentos declarados) |
| `resultados_v3/v3_campos.pvd` + `v3_campos/*.vtu` | 19 snapshots, t = 0 a 10,5 (PVI 0 a 0,35), a cada 0,6 de t (0,02 PVI), o último em 10,5 | 800 células DG0, 1600 pontos (2 por célula, mesmo valor), 11 campos |
| `resultados_v3/v3_historico.csv` | 19 linhas: `t, pvi, k_glob, J, skin_k, skin_ap, RD, RP, FD, IP_ratio, salt_err, fines_err, water_err` | final: `skin_k` 115,18, `k_glob` 0,11813, `J` 3,365, `RD` 15,83, `water_err` +0,0205 |
| `resultados_v3/v3_perfis.png`, `v3_skin.png`, `animacoes/` | figuras e dois GIFs (`anima_v3.py`) | só os 11 campos; nenhuma quantidade derivada |
| `resultados_fivespot/` | quarto de five-spot 2D, mesmos parâmetros (só `mesh_cells` difere: 1000 contra 800) | 11 linhas de histórico até PVI 0,20; `.pvd` lista 11 VTU, mas há 76 arquivos na pasta (65 sem índice); campos = os 11 + `velocidade`, `pressao` |
| `cilamce_presentation/verificacao_numerica/` | `README.md`, `results.json`, `facts.json`, `results_v2.json`, `conv_study.py`, `conv_v2.py`, `make_figs.py`, `figuras/` | rodado com o **script** v3, não com o pacote; perfis `prof_*.npz` citados no README **não** estão na pasta |
| `saltfines/tests/reference_v3.json` | observáveis de referência, 200 células, PVI 0,10, 153 passos | `sum_*` = soma sobre células **sem** peso dx (0,5·0,058661 = 0,02933 ≈ ∫Sa dx = 0,02953 a 800 células) [derivado] |
| `compositional_salt/` | scripts v2/v3, `anova/` e `Resultados_ANOVA_v2/` (campanha 2^(16-8), 256 rodadas, só `K_global_final`) | contexto; fechamentos diferentes (`params_base_v2.json`), sem perfis |

---

## 2. Os 11 campos do VTU e o que se recupera deles

Nomes exatos no VTU (ordem de gravação), símbolo do modelo e a notação do `anima_v3.py`:

| # | nome no VTU | símbolo do modelo | notação do `anima_v3.py` | base | observação |
|---|---|---|---|---|---|
| 1 | `Saturacao_gas` | S_g | S_g | por vol. poroso | |
| 2 | `Saturacao_liquido` | S_l | S_l | por vol. poroso | inclui CO₂ dissolvido e sal dissolvido; exatamente 0 na zona seca |
| 3 | `Salinidade_omega` | ω = min(Y/max(S_l, s_min), 1) | omega | – | diagnóstico; satura em 1 nas células de S_l ≈ 0 com Y > 0 |
| 4 | `Sal_suspenso` | A | A | por vol. poroso | |
| 5 | `Sal_retido` | Sa | sigma_s | por vol. total | |
| 6 | `Finos_suspensos` | P | c_f | por vol. poroso | |
| 7 | `Finos_retidos` | Sf | sigma_f | por vol. total | |
| 8 | `Finos_aderidos` | N | sigma_a | por vol. total | |
| 9 | `Mineral_dissolvido` | M | c_m | por vol. poroso | |
| 10 | `Porosidade` | φ = φ₀ + D − Sa − Sf | phi | – | |
| 11 | `k_sobre_k0` | κ | k/k0 | – | Kozeny-Carman / (1 + β_a Sa + β_f Sf) |

(A correspondência 4 a 9 com `sigma_s, c_f, ...` foi lida da ordem de `VTK_FIELDS` em `fivespot.py` e do docstring
de `anima_v3.py`; os símbolos do modelo vêm de M1.) O five-spot acrescenta `velocidade` e `pressao`.

Leitura: `vtk.vtkXMLUnstructuredGridReader`, coordenadas dos pontos pares/ímpares = faces esquerda/direita de cada
célula; verificado que os dois pontos de cada célula têm valor idêntico (diferença 0,0) e que as 800 células têm
Δx = 0,125 [extraído].

**Reconstruções usadas** (todas conferidas):

| grandeza | fórmula | limite |
|---|---|---|
| Y (sal dissolvido, por vol. poroso) | Y = ω·max(S_l, s_min) | só onde ω < 1; 0 a 4 células perto da frente têm ω saturado |
| D | D = φ − φ₀ + Sa + Sf | vale se φ não bateu em φ_min/φ_max (mínimo 0,2606, máximo 0,3116: não bateu) |
| χ (CO₂ dissolvido por vol. de salmoura) | χ = c_g = 0,16 onde S_g > 0 e S_l > 0 | em salmoura pura (S_g = 0) é desconhecido, entre 0 e c_g |
| C (CO₂ total por vol. poroso) | C = S_g(1 − c_w) + S_l c_g no bifásico (erro 5,6·10⁻¹⁷ contra o `snapshot`) | na zona seca só por fechamento ou por rerrodada |
| z, w_g na zona seca | não recuperáveis dos 11 campos | **[rodado]** em `m4_reproduz_e_campos_ocultos.py` |

Verificação do fechamento de sal com Y reconstruído: ∫[φ(Y + A) + Sa]dx + ω₀·u·t = φ₀ ω₀ L = 3,9, com ω₀ u t a
saída de salmoura com Y = ω₀ em x = L (o choque ainda não chegou: x_choque ≤ 92,75). O déficit é de 1,1·10⁻³ a
3,3·10⁻³ (≤ 0,085 % de 3,9) e corresponde ao Y das 0 a 4 células com ω saturado. Isso confirma a reconstrução e que
o sal só sai pelo efluente de salmoura.

---

## 3. Frente seca, velocidade e vazão de CO₂

### 3.1 Posição e velocidade

Três critérios dão a mesma velocidade dentro de 0,4 %: S_l cruza 0,30 (definição do `conv_study.py`), S_l cruza
2·sl_film = 0,04 (convenção do harness) e última célula com S_l = 0 exato. Resolução = Δx = 0,125.

Ajustes lineares x(t) [extraído]:

| critério | janela | v (por unidade de t) | v em x por PVI | intercepto |
|---|---|---:|---:|---:|
| S_l = 0,30 | t ≥ 3 (14 snapshots) | 0,5358 | 16,08 | −0,097 |
| S_l = 0,30 | t ≥ 6 (8 snapshots) | 0,5331 | 15,99 | −0,073 |
| S_l = 0,04 | t ≥ 3 | 0,5379 | 16,14 | −0,195 |
| última célula seca | t ≥ 3 | 0,5374 | 16,12 | −0,214 |

x/t desde a origem em PVI 0,30: 4,740/9 = 0,527 (o intercepto negativo é cerca de uma célula de atraso inicial).
A velocidade secante entre snapshots consecutivos oscila (0,48 a 0,58 com S_l = 0,30; alterna 0,417 e 0,625 com a última
célula seca: a frente avança 2 ou 3 células por intervalo de 0,6): **não use velocidade secante nem um único snapshot**.

### 3.2 Rankine-Hugoniot com os estados lidos nos campos

Estado à frente = 4 células depois da primeira célula com S_l ≥ 0,30 (a célula de transição oscila com a posição da
frente na malha e foi descartada); estado de trás = gás seco (z = 1, w_g = 0, C = q, F_C = 1). A fração
fracionária é recalculada com Brooks-Corey do caso base (s_gr 0, s_wr 0,558, n_g 3,2, n_w 2,9, krg_max 0,3319,
μ_g 0,014, μ_l 0,55): f ≈ 0,995 a 0,998 à frente, ou seja a salmoura à frente quase não anda (k_rw ≈ 0,014).

`v = u (F_C,seco − F_C,frente) / (φ_seco C_seco − φ_frente C_frente)`, F_C,seco = 1:

| variante | v | ressalva |
|---|---:|---|
| RH com φ₀ nos dois lados (fórmula do M1) | 0,468 a 0,469 | ignora a perda de φ por Sa e Sf |
| RH com φ medido (φ_seco 0,262 a 0,269; φ_frente 0,293 a 0,301) | 0,558 (PVI 0,14) a 0,600 (PVI 0,35) | supõe o depósito já formado na frente |
| medida (ajuste, t ≥ 3) | 0,536 | |
| limite τ_s → 0 do `verificacao_numerica` (script, 500 células, PVI 0,30) | x_seco 5,029 ⇒ x/t = 0,559 | cristalização instantânea, φ cai na frente |
| limite de malha (Richardson do script) | x_seco 4,29 ⇒ x/t = 0,477 | p ≈ 0,43, só ordem de grandeza |

Leitura **[derivado]**: a velocidade fica entre os dois limites de Rankine-Hugoniot (+14 % acima do de φ₀, 8 a 10 % abaixo
do de φ local) porque o depósito se forma com atraso de `l_cry = u τ_s/φ₀` = 0,67 atrás da frente. Isso é coerente com
a tendência de `x_seco` contra τ_s (4,44; 4,60; 4,79; 4,93; 5,03 para τ_s = 2; 0,5; 0,2; 0,1; 0,02), mas não foi
demonstrado com uma rodada que isole o efeito. Incerteza de malha na posição: o valor a 800 células está
≈ 10 % acima do limite extrapolado do script (4,74 contra 4,29) e ≈ 7 % acima do nível de 8000 células (4,437).

### 3.3 CO₂ para secar a salmoura

`VP_CO₂ = u·t/(φ₀ x_seco)` é o volume de CO₂ injetado (a vazão é u c_inlet, volume de reservatório) por volume
poroso (φ₀) de rocha já seca. Uma parte, ≈ 1,04 VP, fica armazenada no próprio poro seco (C/q médio 1,04, seção 4.3).

Tabela por snapshot [extraído] (colunas v_RH como acima; "água à frente / c_w" é `S_l(1 − c_g − ω)/c_w` com o estado
à frente, em volumes de gás por volume poroso):

| PVI | x_seco | v secante (S_l=0,30) | S_g à frente | S_l à frente | F_C à frente | v_RH (φ₀) | v_RH (φ seca local) | VP de CO₂ por VP seco | água à frente / c_w |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0,02 | 0,254 | – | – | – | – | – | – | 7,861 | 6,484 |
| 0,04 | 0,577 | 0,537 | – | – | – | – | – | 6,934 | 6,340 |
| 0,06 | 0,876 | 0,498 | – | – | – | – | – | 6,853 | 6,236 |
| 0,08 | 1,201 | 0,542 | – | – | – | – | – | 6,663 | 6,204 |
| 0,10 | 1,504 | 0,505 | 0,3222 | 0,6747 | 0,9165 | 0,4673 | – | 6,651 | 6,146 |
| 0,12 | 1,842 | 0,564 | 0,3236 | 0,6734 | 0,9167 | 0,4672 | – | 6,515 | 6,136 |
| 0,14 | 2,138 | 0,494 | 0,3281 | 0,6688 | 0,9171 | 0,4672 | 0,5581 | 6,547 | 6,093 |
| 0,16 | 2,486 | 0,579 | 0,3287 | 0,6683 | 0,9172 | 0,4672 | 0,5646 | 6,437 | 6,092 |
| 0,18 | 2,784 | 0,497 | 0,3326 | 0,6643 | 0,9176 | 0,4675 | 0,5691 | 6,465 | 6,055 |
| 0,20 | 3,123 | 0,564 | 0,3328 | 0,6643 | 0,9176 | 0,4675 | 0,5758 | 6,405 | 6,061 |
| 0,22 | 3,447 | 0,540 | 0,3329 | 0,6642 | 0,9176 | 0,4676 | 0,5823 | 6,383 | 6,069 |
| 0,24 | 3,756 | 0,515 | 0,3361 | 0,6609 | 0,9179 | 0,4680 | 0,5865 | 6,390 | 6,039 |
| 0,26 | 4,099 | 0,572 | 0,3359 | 0,6612 | 0,9178 | 0,4680 | 0,5894 | 6,343 | 6,047 |
| 0,28 | 4,394 | 0,492 | 0,3389 | 0,6581 | 0,9181 | 0,4685 | 0,5921 | 6,372 | 6,017 |
| 0,30 | 4,740 | 0,577 | 0,3387 | 0,6585 | 0,9181 | 0,4685 | 0,5949 | 6,329 | 6,025 |
| 0,32 | 5,039 | 0,498 | 0,3415 | 0,6555 | 0,9183 | 0,4690 | 0,5972 | 6,351 | 5,995 |
| 0,34 | 5,373 | 0,558 | 0,3413 | 0,6558 | 0,9182 | 0,4690 | 0,5992 | 6,328 | 6,003 |
| 0,35 | 5,517 | 0,478 | 0,3427 | 0,6544 | 0,9183 | 0,4693 | 0,6004 | 6,345 | 5,988 |

Resumo em PVI ≥ 0,28: **6,33 a 6,37** VP de CO₂ por VP seco (bruto), ≈ 5,3 descontado o armazenado.

| estimativa simples | valor | contra o medido (6,33) |
|---|---:|---:|
| `s_wr/c_w` (toda a salmoura residual vira vapor, 0,558/0,08) | 6,975 | +10 % |
| `S_l(1 − c_g − ω)/c_w` com o estado à frente (água líquida 0,479 a 0,482 por VP) | 6,00 | −5 % |
| RH com φ₀: 1/(φ₀·0,4685) | 7,11 | +12 % |
| medido em volumes de gás por volume de água retirada: 6,33/0,48 | 13,2 | contra 1/c_w = 12,5 (+5,5 %) |

Isto é uma comparação **de consistência interna** do modelo com o seu próprio `c_w` declarado. Com `c_w` físico
(≈ 1,5·10⁻³ em volume, M2 §5) o mesmo grupo daria ≈ 360 VP, e o cenário do PHREEQC (B3: 179 PV de poro; D3: 161 PV de poro)
só se compara por `S_l/c_w`, não em PV (M2 §4 item 3).

---

## 4. Sal, CO₂, finos, mineral

### 4.1 Tabela por snapshot (frente, sal, fechamento)

| PVI | x_seco (S_l=0,30) | x_choque BL | Sa máx (célula 0) | Sa patamar | ∫Sa dx | ∫φA dx | A máx | fech. sal |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0,02 | 0,254 | 5,38 | 0,02081 | – | 0,00327 | 0,00070 | 0,0134 | -2,2e-03 |
| 0,04 | 0,577 | 10,76 | 0,02667 | – | 0,00968 | 0,00050 | 0,0091 | -1,3e-03 |
| 0,06 | 0,876 | 16,14 | 0,02702 | – | 0,01618 | 0,00078 | 0,0131 | -2,5e-03 |
| 0,08 | 1,201 | 21,50 | 0,02704 | – | 0,02285 | 0,00053 | 0,0096 | -1,4e-03 |
| 0,10 | 1,504 | 26,85 | 0,02704 | – | 0,02953 | 0,00076 | 0,0129 | -2,4e-03 |
| 0,12 | 1,842 | 32,19 | 0,02704 | – | 0,03622 | 0,00059 | 0,0092 | -1,3e-03 |
| 0,14 | 2,138 | 37,52 | 0,02704 | – | 0,04308 | 0,00074 | 0,0130 | -2,2e-03 |
| 0,16 | 2,486 | 42,84 | 0,02704 | – | 0,04971 | 0,00075 | 0,0089 | -1,1e-03 |
| 0,18 | 2,784 | 48,15 | 0,02704 | 0,02119 | 0,05675 | 0,00064 | 0,0116 | -1,8e-03 |
| 0,20 | 3,123 | 53,45 | 0,02704 | 0,02119 | 0,06338 | 0,00087 | 0,0139 | -2,9e-03 |
| 0,22 | 3,447 | 58,74 | 0,02704 | 0,02119 | 0,07037 | 0,00056 | 0,0101 | -1,5e-03 |
| 0,24 | 3,756 | 64,01 | 0,02704 | 0,02119 | 0,07715 | 0,00078 | 0,0131 | -2,4e-03 |
| 0,26 | 4,099 | 69,27 | 0,02704 | 0,02118 | 0,08387 | 0,00061 | 0,0087 | -1,2e-03 |
| 0,28 | 4,394 | 74,51 | 0,02704 | 0,02118 | 0,09076 | 0,00068 | 0,0117 | -2,0e-03 |
| 0,30 | 4,740 | 79,74 | 0,02704 | 0,02118 | 0,09723 | 0,00079 | 0,0106 | -3,3e-03 |
| 0,32 | 5,039 | 84,95 | 0,02704 | 0,02118 | 0,10419 | 0,00061 | 0,0110 | -1,7e-03 |
| 0,34 | 5,373 | 90,16 | 0,02704 | 0,02117 | 0,11069 | 0,00084 | 0,0134 | -2,8e-03 |
| 0,35 | 5,517 | 92,75 | 0,02704 | 0,02117 | 0,11423 | 0,00068 | 0,0117 | -2,1e-03 |

`Sa patamar` = mediana de Sa em 1 ≤ x ≤ x_seco − 1 (definida só quando x_seco > 2,5). `fech. sal` é o déficit do
fechamento de sal com Y reconstruído (seção 2).

### 4.2 Estrutura do depósito na zona seca

Perfil em PVI 0,35 [extraído, `v3_zona_seca_perfis.csv`]:

| x | 0,0625 | 0,1875 | 0,4375 | 1,0625 | 2,0625 | 3,0625 | 4,0625 | 5,0625 | 5,1875 | 5,3125 | 5,4375 | 5,5625 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| S_l | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0,474 |
| Sa | 0,02704 | 0,02224 | 0,02142 | 0,02118 | 0,02120 | 0,02114 | 0,02101 | 0,02034 | 0,01920 | 0,01579 | 0,00627 | 0 |
| A | 2e-23 | 6e-23 | 6e-22 | 2e-19 | 2e-15 | 1e-11 | 8e-8 | 5,9e-4 | 1,8e-3 | 5,1e-3 | 1,2e-2 | 0 |

- **Célula 0** (entrada): Sa = 0,02704 desde PVI 0,08, 1,28× o patamar; a causa não foi diagnosticada.
  É o máximo global de Sa; as três primeiras células (0,0625; 0,1875; 0,4375) são as únicas fora da frente em que Sa
  difere do patamar por mais de 1 %.
- **Patamar** 0,02118 a 0,02119, formado uma vez e estável (PVI 0,18 a 0,35). Razões: 0,973 de φ₀ s_wr ω₀ (0,021762);
  0,487 de φ₀ s_wr c_s (0,043524); 0,96 a 1,00 de φ₀·Y_frente, com Y_frente = ω·S_l à frente = 0,0706 a 0,0740 por
  volume poroso. Ou seja: o depósito é o sal da salmoura que a frente encontra (S_l = 0,655 a 0,675, ω = 0,108 a 0,111,
  ω ≈ ω₀(1 − c_g) = 0,109), e não o de uma salmoura residual de s_wr: 0,66·0,108 = 0,0713 contra 0,558·0,13 = 0,0725 (1,7 %
  de diferença). A coincidência com o teto `φ₀ s_wr ω₀` é, portanto, a soma de dois efeitos que quase se cancelam
  (**[derivado]**; não separados por rodada).
- **Zona de atraso cinético:** nas últimas ≈ 5 células secas (comprimento ≈ 0,6, igual a `l_cry` = 0,67) Sa sobe de 0,006
  a 0,0207 enquanto A cai de 0,012 a ≈ 0, e células com S_l = 0 ainda guardam Y dissolvido (até 0,047 por vol. poroso,
  PVI 0,10; 0,039 em PVI 0,35). É um artefato da relaxação `tau_salt`: com equilíbrio a frente seria nítida.
- `A` máximo 0,009 a 0,014, sempre dentro da zona de atraso; ∫φA = 5·10⁻⁴ a 9·10⁻⁴ (0,6 a 0,9 % de ∫Sa).
- **Inventário depositado** (Sa + φA) contra `φ₀ s_wr ω₀ x_seco`: 0,926 (PVI 0,10), 0,950 (0,30), 0,957 (0,35). A fração
  que falta é a zona de atraso e a célula de transição.
- **Dependência de malha** (pacote, `dt_max = 20/N`, PVI 0,30, ver seção 5.3): patamar 0,021588; 0,021284; 0,021202;
  0,021158; 0,021159 (125; 250; 500; 1000; 2000 células): diferenças 3,0·10⁻⁴, 8·10⁻⁵, 4·10⁻⁵, 1·10⁻⁶, convergido
  a 0,1 % de 1000 células. ∫Sa (0,1027 a 0,0950) e Sa máx (0,02679 a 0,02745) **não** convergem nesse intervalo
  (ordens ≤ 0,25), porque seguem x_seco e o valor da célula 0.
- O teto com `c_s` serve só para decidir **quando** cristaliza (Y > c_s S_l), não **quanto** deposita: o depósito depende
  da massa de sal presente, que é 48,7 % do que a salmoura residual teria se estivesse saturada.
- ω = 0,102 a 0,111 no bifásico (contra ω₀ = 0,13 em salmoura): ω₀(1 − c_g) = 0,1092. Em unidades do modelo a salmoura
  com CO₂ já está diluída pelo volume de CO₂ dissolvido, convenção a casar com a molalidade do PHREEQC.

### 4.3 CO₂

Inventário de CO₂ (∫φC dx) = u·t exato em [rodado] (2,9999999999998743 contra 3,0 em PVI 0,10; 10,499999999999146
contra 10,5 em PVI 0,35: nenhum CO₂ sai antes da chegada do choque). Partição reconstruída dos campos:

| PVI | CO₂ injetado u·t | gás livre (bifásico) | dissolvido (bifásico, χ = c_g) | zona seca (por fechamento) | C/q médio na zona seca |
|---:|---:|---:|---:|---:|---:|
| 0,02 | 0,6 | 0,3343 | 0,1878 | 0,0779 | 1,1102 |
| 0,04 | 1,2 | 0,6818 | 0,3675 | 0,1508 | 1,0923 |
| 0,06 | 1,8 | 0,9957 | 0,5494 | 0,2548 | 1,0581 |
| 0,08 | 2,4 | 1,3423 | 0,7338 | 0,3239 | 1,0542 |
| 0,10 | 3,0 | 1,6538 | 0,9207 | 0,4254 | 1,0417 |
| 0,12 | 3,6 | 1,9972 | 1,1100 | 0,4929 | 1,0401 |
| 0,14 | 4,2 | 2,3045 | 1,2959 | 0,5996 | 1,0450 |
| 0,16 | 4,8 | 2,6469 | 1,4881 | 0,6650 | 1,0411 |
| 0,18 | 5,4 | 2,9526 | 1,6765 | 0,7709 | 1,0445 |
| 0,20 | 6,0 | 3,2613 | 1,8707 | 0,8680 | 1,0362 |
| 0,22 | 6,6 | 3,5998 | 2,0605 | 0,9397 | 1,0420 |
| 0,24 | 7,2 | 3,9056 | 2,2507 | 1,0438 | 1,0424 |
| 0,26 | 7,8 | 4,2454 | 2,4410 | 1,1136 | 1,0450 |
| 0,28 | 8,4 | 4,5512 | 2,6319 | 1,2168 | 1,0443 |
| 0,30 | 9,0 | 4,8925 | 2,8226 | 1,2849 | 1,0450 |
| 0,32 | 9,6 | 5,1989 | 3,0138 | 1,3873 | 1,0438 |
| 0,34 | 10,2 | 5,5064 | 3,2049 | 1,4887 | 1,0419 |
| 0,35 | 10,5 | 5,6763 | 3,2951 | 1,5287 | 1,0466 |

Pontos de atenção:
- χ = c_g = 0,16 é **fechamento constante**, logo o CO₂ dissolvido é 31 % do injetado em PVI 0,35 por construção.
- Na zona seca o VTU não diz quanto CO₂ há. O fechamento acima dá C/q médio **1,04** (1,02 em PVI 0,10 pela
  rerrodada), ou seja, 4 % acima da capacidade do poro: em células secas o modelo não limita C a q (z é recortado em 1, C não).
  A rerrodada confirma: C máx na zona seca 1,038 (PVI 0,10) e 1,049 (PVI 0,35); `w_g` = 0 na mediana da zona seca e
  só a célula de transição tem `w_g` > 0 (máx 0,024 em PVI 0,10; 0,008 em PVI 0,35). Isto é o que a água não conservada
  (hipótese H3) deixa no balanço de volume; a relação quantitativa com o defeito de água não foi demonstrada.
- Pé do choque: CO₂ em células com S_g = 0 e z > 0: 0,007 a 0,0085 (0,08 a 0,24 % do injetado), em 31 a 32 células.
- A água não é variável do modelo: `water_err` do histórico vai de −0,0041 a +0,0205 (mínimo em PVI ≈ 0,08, máximo em
  PVI 0,35), independente de Δx segundo o `verificacao_numerica` (1,39 a 1,64 % em PVI 0,30, 125 a 8000 células).

### 4.4 Finos, mineral, porosidade e permeabilidade

Snapshots alternados + o último [extraído]:

| PVI | k_glob | κ mín (x) | φ zona seca | κ zona seca | ∫φP | P máx (x) | Sf máx (x) | ∫Sf | D máx (x) | ∫D | M máx (x) | ∫φM | finos total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0,04 | 0,6022 | 0,0237 (0,1) | – | – | 0,01816 | 0,0719 (10,9) | 0,0105 (2,44) | 0,0954 | 0,0056 (0,69) | 0,0344 | 0,00075 (1,06) | 0,00144 | 4,0026 |
| 0,08 | 0,3922 | 0,0233 (0,1) | – | – | 0,01828 | 0,0617 (21,7) | 0,0184 (1,19) | 0,2242 | 0,0105 (1,44) | 0,1285 | 0,00144 (1,69) | 0,00540 | 4,0097 |
| 0,12 | 0,2916 | 0,0199 (1,3) | – | – | 0,01834 | 0,0692 (32,3) | 0,0257 (1,69) | 0,3545 | 0,0151 (2,56) | 0,2785 | 0,00207 (2,31) | 0,01170 | 4,0210 |
| 0,16 | 0,2323 | 0,0175 (1,9) | – | – | 0,01841 | 0,0617 (42,9) | 0,0311 (2,31) | 0,4858 | 0,0195 (3,69) | 0,4698 | 0,00264 (2,81) | 0,01973 | 4,0354 |
| 0,20 | 0,1930 | 0,0162 (2,6) | 0,2653 | 0,0182 | 0,01849 | 0,0663 (53,6) | 0,0349 (2,94) | 0,6179 | 0,0237 (4,06) | 0,6866 | 0,00317 (3,44) | 0,02884 | 4,0518 |
| 0,24 | 0,1650 | 0,0156 (3,1) | 0,2637 | 0,0170 | 0,01851 | 0,0614 (64,2) | 0,0377 (3,56) | 0,7506 | 0,0274 (4,06) | 0,9205 | 0,00366 (4,06) | 0,03866 | 4,0695 |
| 0,28 | 0,1442 | 0,0152 (3,3) | 0,2631 | 0,0161 | 0,01855 | 0,0630 (74,7) | 0,0395 (4,19) | 0,8838 | 0,0303 (4,44) | 1,1658 | 0,00409 (4,19) | 0,04896 | 4,0882 |
| 0,32 | 0,1281 | 0,0149 (3,4) | 0,2625 | 0,0154 | 0,01862 | 0,0636 (85,1) | 0,0407 (4,81) | 1,0177 | 0,0322 (5,06) | 1,4189 | 0,00438 (4,81) | 0,05959 | 4,1075 |
| 0,35 | 0,1181 | 0,0147 (3,4) | 0,2622 | 0,0151 | 0,01868 | 0,0575 (92,8) | 0,0412 (5,31) | 1,1184 | 0,0333 (5,56) | 1,6120 | 0,00453 (5,31) | 0,06770 | 4,1223 |

Relações de conservação úteis, conferidas nos dados:
- `∫φM dx = γ_diss ∫D dx`: 0,06770 contra 0,04200·1,6120 = 0,06770 em PVI 0,35 (nenhum M sai pelo efluente).
- Finos: inventário `∫(φP + Sf + N)dx` cresce de 4,0 (= σ_ai L) para 4,1223 em PVI 0,35. O excesso, 0,1223, é a
  liberação por dissolução do mineral: α_diss·∫D = 0,075·1,612 = 0,1209 (1 % de diferença: a liberação usa o
  máximo(r_d, 0), D já tem partes reprecipitadas). Isto confirma `fines_err` ~1e-13 do histórico como balanço **com fonte**.
- Sf máximo (0,0412) e M máximo (0,00453) estão na própria frente seca; P suspenso máximo (0,06 a 0,07) fica no choque
  de Buckley-Leverett (x ≈ x_choque). O choque anda a 8,825 por unidade de t (ajuste linear sobre 18 snapshots).
- φ da zona seca ≈ 0,262 (queda de 12 % do 0,30); κ da zona seca 0,015; k_glob = 0,1181 (PVI 0,35), idêntico ao
  histórico e ao recalculado da média harmônica dos campos (0,11813).
- Os parâmetros de dano (β_a = 1000, β_f = 500) são provisórios; k_glob, skin e RD não têm contrapartida no PHREEQC
  e só valem como observáveis internos.

Observáveis do histórico para citar [armazenado]: skin_k = 51,62 (PVI 0,10), 83,12 (0,20), 105,75 (0,30), 115,18 (0,35);
k_glob = 0,3344; 0,1930; 0,1358; 0,1181; RD = 7,65; 11,70; 14,61; 15,83; salt_err ≤ 1,9·10⁻¹⁴, fines_err ≤ 6,8·10⁻¹³.

---

## 5. O que o `verificacao_numerica` já estabelece

### 5.1 Resumo do estudo (script v3, 2026-09-21, PVI 0,30, 1 núcleo)

- **Protocolo:** malhas aninhadas de 125 a 8000 células, Δt_max = Δx/5 (Courant ≈ 0,67 na velocidade de
  φ₀), refino conjunto (esquema de 1ª ordem em x e t); diferenças entre níveis sem interpolação; Richardson
  com a ordem do trio mais fino.
- **Observáveis:** K_glob/k₀ (média harmônica), skin de Hawkins, x_seco (S_l = 0,30), x_choque (S_g na metade do patamar),
  J, balanços, iterações de Newton.
- **Ordens observadas** (trios sucessivos, do grosso ao fino): K_glob −2,38; −0,14; 0,08; 0,35; 0,47. skin 0,29; 0,28; 0,38;
  0,52; 0,56. x_seco −0,40; −2,03; 0,01; 0,75; 0,43. Choque BL 1,33; 0,61; 1,12; 1,14; 1,80. L¹ de perfis: S_g ≈ 0,05 a 0,58;
  κ 1,01 a 0,85; Sa 0,40 a 0,49.
- **Richardson, erro a 1000 células:** skin 102,45 (erro 7,4 %), K_glob/k₀ 0,14050 (3,6 %), x_seco 4,287 (9,1 %).
  Diferença medida 1000 contra 8000: skin 4,9 %, K_glob 2,2 %. O próprio estudo avisa que, com p < 1, o limite é só ordem de grandeza.
- **Conservação:** sal ≤ 1,6·10⁻¹², finos ≤ 2,1·10⁻¹³ (todas as malhas); água: defeito 1,39 a 1,64 %, independente de Δx;
  identidade do flash S_g(1 − w_g) + S_l χ = C: 2,2·10⁻¹⁶ em 2·10⁴ estados aleatórios.
- **Tempo** (500 células): amplitude relativa ao menor Δt de 1,19 % em K e 3,20 % em skin para Δt_max de 0,16 a 0,0025.
- **Newton:** 18,2 iterações em média a 1000 células (9 a 28), 0 passos rejeitados em 453; convergência quadrática no fim.
- **Limite cinético** (500 células, PVI 0,30): τ_s = 2; 0,5; 0,2; 0,1; 0,02 dá supersaturação residual 2,0·10⁻²; 6,0·10⁻³;
  3,5·10⁻³; 5,3·10⁻⁴; 2,2·10⁻⁵ e inventário de sal sólido 0,0735; 0,0922; 0,0991; 0,1026; 0,1071.
  x_seco 4,442; 4,604; 4,793; 4,926; 5,029.
- **Escala cinética:** `l_cry = u τ_s/φ₀ = 0,667` ⇒ Δx ≤ l/5 pede ≥ 750 células. Níveis de 125 a 500 células são pré-assintóticos.
- **Modelo v2 do artigo** (`results_v2.json`, flash instantâneo, 125 a 2000 células): K_glob com amplitude de 1,1 %, x_seco 4,84 a 5,07,
  x_choque ≈ 67,7. Não vale para o v3.

### 5.2 O que se pode citar sem rodar de novo

| o que se quer afirmar | citar | restrição |
|---|---|---|
| balanços de sal e finos fecham em ~1e-12 | `results.json`/`facts.json` (`conservation`), histórico v3 (≤ 1,9e-14 e 6,8e-13) | finos fecham **com a fonte** de liberação (seção 4.4) |
| defeito de água 1,4 a 2 % é estrutural, não de malha | `facts.json` (`water_min/max`), histórico | |
| identidade do flash | `results.json` (`kinetic.flash_identity_err`) | |
| choque BL converge a ~1ª ordem | série espacial (script) e série do pacote (5.3: p = 1,32; 0,56; 1,09) | |
| skin: ordem ≈ 0,45 a 0,56 e erro de malha de ≈ 5 a 7 % a 1000 células | série espacial (script, p = 0,56) e série do pacote (p = 0,45) | citar o valor do **pacote** em números absolutos |
| posição da frente seca: ±10 % de incerteza de malha a 800 a 1000 células | série do script (4,44 a 4,82; p ≈ 0,4) e do pacote (4,62 a 4,82, p = 0,24) | não-monotônica abaixo de 1000 células |
| escala cinética `l_cry` = 0,667, malha ≥ 750 | `facts.json` | |
| efeito de τ_s na frente e no inventário | tabela do limite cinético | só script, 500 células |
| erro de Δt | série temporal (500 células) | só script |
| Patamar de Sa independente de malha | **só** seção 5.3 (não está no estudo original) | |

Não há evidência armazenada sobre: perfil de Sa ou Y na malha fina, CO₂ na zona seca, dependência do patamar de Sa
com τ_s, nem reprodutibilidade da série do script pelo pacote (contraexemplo em 5.3).

### 5.3 O script e o pacote não coincidem em valores absolutos [rodado]

Mesmo protocolo do `conv_study.py` (Δt_max = 20/N, amostras a cada 0,02 PVI, PVI 0,30, parâmetros de `v3_params.json`
com `mesh_cells = N`), rodado com o pacote:

| células | Δx | Δt_max | skin_k (pacote) | skin_k (script) | K_glob/k₀ (pacote) | K_glob/k₀ (script) | x_seco (pacote) | x_seco (script) | x_choque (pacote) | Sa patamar (pacote) | ∫Sa (pacote) | Sa máx (pacote) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 125 | 0,8000 | 0,1600 | 115,70 | 121,48 | 0,13462 | 0,13257 | 4,791 | 4,800 | 79,21 | 0,021588 | 0,10269 | 0,02678 |
| 250 | 0,4000 | 0,0800 | 111,25 | 116,87 | 0,13432 | 0,13281 | 4,819 | 4,822 | 79,53 | 0,021284 | 0,10138 | 0,02683 |
| 500 | 0,2000 | 0,0400 | 107,72 | 113,11 | 0,13504 | 0,13408 | 4,799 | 4,793 | 79,66 | 0,021202 | 0,09893 | 0,02694 |
| 1000 | 0,1000 | 0,0200 | 105,15 | 110,01 | 0,13599 | 0,13548 | 4,702 | 4,676 | 79,75 | 0,021158 | 0,09687 | 0,02715 |
| 2000 | 0,0500 | 0,0100 | 103,27 | 107,63 | 0,13697 | 0,13680 | 4,621 | 4,559 | 79,79 | 0,021159 | 0,09495 | 0,02745 |

Diferenças pacote contra script: skin_k −4,8; −4,8; −4,8; −4,4; −4,1 % (125 a 2000 células); K_glob/k₀ +1,6; +1,1; +0,7; +0,4;
+0,1 %; x_seco −0,2; −0,06; +0,1; +0,6; +1,4 %. As ordens observadas do skin no pacote (0,33; 0,46; 0,45) e do choque
(1,32; 0,56; 1,09) concordam com as do script; K_glob e x_seco no pacote ainda não são monotônicos até 2000 células
(K_glob: ordens −1,25; −0,41; −0,06, e a extrapolação não é confiável). Limites de Richardson do pacote, **só como ordem de grandeza**:
skin 98,1 (a 1000 células o valor está 7,2 % acima), x_choque 79,82. Consistência com o caso armazenado:
skin_k do VTU de 800 células em PVI 0,30 = 105,75, entre 107,72 (500) e 105,15 (1000) do pacote.
A causa da diferença de 4 a 5 % no skin entre script e pacote não foi investigada (o K_glob concorda a ~1 %).

---

## 6. Outros resultados

- **Five-spot** (`resultados_fivespot`): 2D, IMPES, 11 linhas até PVI 0,20. Final: k_glob 0,883, J 0,721, skin −4,47 (skin_k +0,95,
  mobilidade −5,42), water_err −0,0049, salt_err 5,4·10⁻¹⁶. Dominado por mobilidade do CO₂ e geometria; **sem uso direto
  na validação com PHREEQC** (que é 0D e 1D). Útil só como evidência de que o mesmo modelo roda em 2D.
- **`tests/reference_v3.json`:** PVI 0,10, 200 células: max_Sa 0,02653, max_Sf 0,02055, max_S_g 0,99999817, k_glob 0,33571, skin_k 53,947, RD 7,945,
  153 passos, salt_err 1,7·10⁻¹². Serve de regressão do pacote; sem perfis.
- **Animações:** os GIFs mostram só os 11 campos e linhas de referência (c_s, ω₀, φ₀, s_wr, σ_ai).
- **`compositional_salt/`:** v2 e ANOVA são contexto (K_global_final de 256 rodadas), com fechamentos diferentes do pacote.

---

## 7. Observações e armadilhas encontradas

1. **A sequência de passos de tempo importa no nível da célula da frente.** Avançar de uma vez até PVI 0,10 (em vez de nas
   amostras de 0,02 PVI do histórico) muda S_l em até 0,015 e κ em até 0,029 (localizados na frente). Para comparar
   com o VTU, reproduza a mesma sequência de amostras (o script faz isso).
2. **A célula de transição da frente oscila** (S_l à frente de 0,39 a 0,66 conforme a posição na célula); estados de referência
   à frente devem ser lidos 4 células adiante.
3. **ω satura em 1** em 0 a 4 células perto da frente; Y delas só se obtém de fechamento ou rerrodada.
4. **C pode superar q em células secas** (seção 4.3).
5. **Valores de `c_s`, `omega_0`, `c_g` são massa tratada como volume** (M3: 1,749; 1,996; ×6). O patamar 0,0212 está em
   unidades do modelo; com `omega_0 = 0,06513` o depósito esperado cai ≈ pela metade (0,0109 em M2 §D1, [cálc., a confirmar rodando]).
6. O `verificacao_numerica/README.md` cita `prof_*.npz`; eles não existem na pasta. Perfis finos só se obtêm rodando de novo.
7. `.pvd` do five-spot indexa 11 de 76 VTU.

---

## 8. O que se pode comparar só com resultados armazenados e o que precisa de rodada nova

### 8.1 Só com armazenados (ou com reprocessamento dos VTU)

| comparação | como | dado |
|---|---|---|
| velocidade da frente seca contra `S_l/c_w` e contra Rankine-Hugoniot (M2 B3/D3 e M1 §3.e) | `v_RH` e VP/VP da seção 3 | 0,536 medido; 0,468 a 0,600 RH; 6,33 contra 6,0 a 7,0 |
| teto de sal `φ₀ s_wr ω₀` (M2 D1) | patamar de Sa | 0,02118 contra 0,021762 (97,3 %); leitura correta é φ₀·Y_frente |
| origem física do depósito (sal da salmoura à frente) | Y_frente = ω S_l | razão 0,96 a 1,00 |
| fechamento de massa: sal (0,085 %), finos com fonte, CO₂ (exato), M = γ ∫D | seções 2 e 4 | |
| dimensão da zona de cristalização contra `l_cry` | perfil de Sa e A na frente | ≈ 0,6 contra 0,67 |
| incerteza numérica da frente, do skin, do patamar | 5.1 a 5.3 | skin ≈ 5 a 7 % a 1000 células; patamar < 0,1 %; frente ±10 % |
| defeito de água (hipótese H3) | histórico | −0,4 % a +2,0 % |
| partição do CO₂ injetado (gás livre, dissolvido, zona seca) | seção 4.3 | com χ = c_g constante |

### 8.2 Precisam de rodada nova (ou de recuperar campos ocultos)

| comparação | por que não dá com o armazenado | observação |
|---|---|---|
| versão **calibrada** em unidades (`Params.from_json` do `chemistry`) contra PHREEQC a 50 °C/150 bar | só existe o caso declarado | rodar o v3 com `c_s` 0,14866, `omega_0` 0,06513, `c_g` 0,02630: 2 a 3 min a 800 células |
| `c_w` físico (≈ 0,002 em massa) | `c_w` = 0,08 em tudo | muda a janela bifásica `a = 1 − c_w − c_g` e a velocidade da frente em ≈ 51× (M2 §D3) |
| início da cristalização e f* (M2 B1, D1) | a frente passa em 1 a 3 células; o VTU não resolve a fração evaporada | célula 0D fechada (M1 §3.e), grande vantagem de custo |
| dispersão numérica α_num (M2 C1) | não há traçador armazenado | M1 já verificou α_num = Δx(1 + Cr)/2 |
| Da por célula (C3), F3 (filtração), B5 (reumedecimento), C4 | condições iniciais/entradas diferentes | exigem patch de execução documentado |
| dependência do patamar de Sa com τ_s | o estudo cinético guarda só inventário e x_seco | rodar com `tau_salt` = 0,02 no pacote |
| Y e CO₂ nos perfis finos (2000 a 8000 células) | `prof_*.npz` não guardados | 2000 células custa ≈ 6,5 min a PVI 0,30 |
| dissolução mineral contra calcita (A3/C2) | γ_diss e `c_e` não calibrados | só dá M, D (quantidades do modelo) |
| skin, K_glob contra PHREEQC | não existe contrapartida | β provisórios |

---

## 9. Reprodução

```bash
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/00_mapas/existentes
PY=/home/labmec/Documentos/venv-firedrake/bin/python
$PY m4_extrai_v3.py                           # CSV/JSON a partir dos VTU (segundos; so vtk e numpy)
$PY m4_reproduz_e_campos_ocultos.py 0.10      # 36 s; compara com o VTU e extrai C, z, w_g na zona seca
$PY m4_reproduz_e_campos_ocultos.py 0.35      # 117 s
for n in 125 250 500 1000 2000; do $PY m4_confere_conv_study.py $n & done; wait   # 15 s a 6,5 min cada
```

Tempos medidos (1 CPU): 125 células 15 s, 250 células 30 s, 500 células 64 s, 1000 células 148 s, 2000 células 389 s (PVI 0,30).
