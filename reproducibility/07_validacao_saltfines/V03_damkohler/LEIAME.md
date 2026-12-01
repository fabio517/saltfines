# V03 — Cinética linear e Damköhler por célula (C3): dissolução mineral M e relaxação da cristalização

Teste V03 da matriz de validação do saltfines contra o PHREEQC (níveis N1–N2). Data da execução: 2026-10-07; revisado em 2026-10-07 após a auditoria r1 (seção 13) e em 2026-10-13 pelas decisões do autor sobre a escada (seção 13, última entrada). Todos os números abaixo vêm de arquivos de `resultados/`; a tabela de veredito é gerada de `resultados/veredito.json` por `compara.py`.

## 1. Objetivo

Verificar se o saltfines (DG0 upwind, Euler implícito) reproduz, em regime permanente, a lei discreta de relaxação linear

- (a) dissolução mineral: φ ∂M/∂t + ∂(u ψ_l M)/∂x = φ g_rock (c_eq S_l − M)/ε, com Da = φ0 dx/(u ε) = dx/(v ε);
- (b) cristalização em salmoura monofásica, relaxação de Y para c_s S_l com tempo τ_salt;
- (c) as escalas de `Model.length_scales()`;

e como essa lei se compara com o `exp(−Da·i)` do PHREEQC (`C3_taxa_linear.pqi`, taxa linear no déficit de Ca). Perguntas: o déficit permanente segue (1 + Da)^(−i), independente de dt? Converge em 1ª ordem para o PHREEQC? Qual é o comprimento de reação medido em (a) e em (b)?

## 2. Resultado em uma página

1. **Lei do DG0 em (a): confirmada.** O déficit permanente de M segue o produto Π(1 + Da_k)^(−1) com Da_k local (φ e g_rock da célula) com desvio máximo de 1,7e-7 em 36 rodadas (N = 50–400, Cr = 0,25–1, Da = 0,1–10). Δ_dt ≤ 3,9e-12. L_fit/(dx/ln(1+Da)) = 1 ± 2,2e-5. O comprimento medido é v·ε (50 com os padrões), não u·ε·γ/φ0: com ε = 15 e γ = 1e4, L_fit = 50,25 (vício do DG0 de +0,5 %). O erro de L contra v·ε é +4,92 %, +44,3 % e +317,0 % em Da = 0,1, 1 e 10 (N = 50) e cai à metade a cada dobra de N (ordem 0,989–0,997 em Da = 0,1).
2. **`length_scales()["dissolucao"]` não descreve o perfil de M** (achado de documentação, registrado e não reprovado, como a matriz prevê). A função informa u·ε·γ/φ0 = v·ε·γ; o perfil de M tem comprimento v·ε, independente de γ, porque γ se cancela entre o termo de reação e a fonte de soluto. Varredura de γ com ε = 15, L = 100, N = 200 (Figura 6, `resultados/resumo.json`): L_fit = 50,25 (γ = 1e4), 50,24 (γ = 100) e 49,75 (γ = 1, onde φ sobe 6 % e a lei com φ local prevê 49,61), contra `length_scales` = 5e5, 5e3 e 50. Os dois valores só coincidem em γ = 1. Com o padrão γ = 0,042, `length_scales` informa 2,1 e o L_fit medido é 43,8, mas esse caso não é limpo: φ chega a 0,725 (com `phi_max_ratio = 3`, que não é o padrão) e a lei local do DG0 erra 0,023. Ele fica registrado por completude e não sustenta a conclusão; esta vem da varredura com φ ≈ φ0.
3. **Lei do DG0 em (b): confirmada, mas com Da e comprimento diferentes dos da matriz.** O déficit, definido por (Y/S_l − c_s)/(Y_in − c_s), segue Π(1 + Da_k)^(−1) com Da_k = φ S_l,k dx/(u τ) a 6,2e-10. O Da real é **S_l·dx/(v τ)**, não (1 − c_s)·dx/(v τ); com a calibração da grade, vale 0,135 / 1,35 / 13,5 por célula em N = 50 (Da50/(1 − c_s)), e não 0,1 / 1 / 10. O comprimento de cristalização medido em escoamento é **v τ/S_l ≈ v τ (0,667·1,005)**, que coincide com `length_scales()["cristalizacao"]` e **não** é v τ/(1 − c_s) (0,90 em S0; 0,78 em S1). O fator (1 − c_s) vale no reator fechado (confirmado aqui: taxa 3,686 contra (1 − c_s)/τ = 3,70, e não 1/τ = 5), mas some em escoamento porque os cristais suspensos são advectados com o mesmo portador 1/S_l da salmoura. Os critérios do V03 que usam v τ/(1 − c_s) como referência (7 linhas, grupo `ref_matriz`) não são satisfeitos; são tratados como **desvio de especificação** (classe `spec`), e não como reprovação do saltfines nem como classe E, porque a referência da matriz está errada para escoamento. Com a referência derivada das equações todos os critérios passam. Ver seção 5.2.
4. **PHREEQC:** `C3_taxa_linear.pqi` reproduzido localmente (erro máximo contra o analítico exato 1,05e-4 de Ca_eq nas células 2–N, para N = 50, 100, 200 e 400 com o mesmo k·L/v; 1,10e-4 na cópia verbatim da bateria).
5. **Reprovações restantes (3, todas classe D).** Ordem de convergência de L_fit em Da(N = 50) = 10 no último par da grade especificada (200 → 400): 0,879 em (a) e 0,864 em (b). Na revisão r1 acrescentou-se N = 800: o par 400 → 800 dá 0,914 em (a), dentro da faixa 1 ± 0,1, e 0,898 em (b), fora por 2e-3; a forma fechada com o Da real de (b) (1,69 → 0,84 por célula) dá 0,899. O erro medido segue a forma fechada Da/ln(1+Da) − 1 em todos os N (de 6e-5 a 3,2e-4 em (a); em (b), L_fit/(dx/⟨ln(1+Da_k)⟩) − 1 ≤ 2,9e-4), de modo que a queda de ordem é pré-assintótica e a classe D está demonstrada, não só inferida. O critério literal da lei de DG0 com c_eq nominal fixo (1,001e-6 contra 1e-6) não é contado como reprovação: o critério supõe c_eq uniforme, mas a porosidade criada dilui C em 1e-7 (seção 5.1), da ordem do próprio limite; é desvio de especificação (classe `spec`). Com c_eq local o desvio é 1,7e-7.
6. **Vício do DG0 no caso base armazenado.** A primeira versão afirmava +9,5 %; o valor estava errado e não constava de nenhum arquivo. Para salmoura monofásica (S_l = 1, f = 0) com 800 células (dx = 0,125, v = 3,333, τ = 0,2), Da = S_l dx/(v τ) = 0,1875 e Da/ln(1 + Da) − 1 = **+9,1 %** (`resultados/vies_caso_base.json`); o +6,8 % da matriz vem de usar (1 − c_s)·Da = 0,139. No caso base bifásico o Da local é φ S_l dx/(u (1 − f) τ) (portador ψ_l = (1 − f)/S_l), valor que o V03 não mediu. Seção 5.3.

## 3. Lado PHREEQC

Arquivos em `pqi/` (ASCII, conferidos por `00_ferramentas/checar_pqi.py`; resultado em `resultados/checagem_pqi.json`):

| arquivo | conteúdo |
|---|---|
| `C3_taxa_linear_bateria.pqi` | cópia de `03_transporte_reativo_1D/C3_taxa_linear.pqi`; só a linha `DATABASE` muda (`pitzer.dat` do CLI 3.8.6). 50 células, Da = 0,1 / 1 / 10, 60 shifts |
| `c3_N050.pqi` … `c3_N400.pqi` | geradas por `gera_c3.py`: coluna física fixa L = 1 m, v = 1e-4 m/s, k = 5e-4 / 5e-3 / 5e-2 s⁻¹, Ca_eq = 0,036053 mol/kgw (lei `Calcite_lin`), N = 50, 100, 200, 400; dx = 1/N, time_step = dx/v (Courant 1), shifts = N + 10. Da por célula = k dx/v = 0,1 / 1 / 10 em N = 50 e cai à metade a cada dobra de N |

Diferenças dos arquivos gerados em relação à bateria (além de N): sem `USER_GRAPH`; `SELECTED_OUTPUT` com `-high_precision true` e só o último shift; sem impressão de células; números de `SOLUTION`/`EQUILIBRIUM_PHASES` 1000/1001/1002 em vez de 100/101/102; `-m0` da calcita 1000 em vez de 7,13 mol/kgw. As duas últimas mudanças corrigem defeitos de escala da bateria, descobertos na primeira rodada: com N ≥ 100 as células 100–102 herdavam as fases de equilíbrio (erro de 0,9·Ca_eq na célula 101 com N = 200), e a célula 1 dissolve cerca de 0,026 mol/kgw por shift, de modo que 7,13 mol/kgw se esgotam em 276 shifts (com N = 400 a célula 1 parava de reagir no shift 278). A lei linear não depende de M. O estado permanente se forma em N shifts, exato porque α = 0 e não há mistura.

Comparação PHREEQC × analítico `Ca_eq(1 − e^(−Da·i))` na face de saída i (células 2–N; a célula 1 recebe meio passo de cinética): `resultados/tabela_phreeqc.csv`.

| arquivo | erro máx. / Ca_eq |
|---|---|
| bateria (N = 50, impressão de 5 algarismos) | 1,103e-4 contra o analítico exato; 1,110e-4 contra a coluna analítica impressa pela bateria (5 algarismos) |
| N = 50 gerado | 1,048e-4 |
| N = 100, 200, 400 | 1,048e-4 (máximo em Da por célula baixo ou intermediário; 8,4e-5 em N = 400, Da = 1,25) |

A bateria × gerado difere de 1,4e-5 (precisão de impressão). O critério "≤ 1,1e-4" da matriz é avaliado com dois algarismos significativos, porque o 1,1e-4 da matriz é o valor arredondado de 1,05e-4. A cópia verbatim da bateria passa só por esse arredondamento, qualquer que seja a referência (1,103e-4 contra o analítico exato, 1,110e-4 contra a coluna impressa); o valor primário do veredito é o primeiro.

## 4. Lado saltfines

Script `roda_saltfines.py` (cabeçalho com todos os Params e patches). Escalas: u = 1, φ0 = 0,30, v = u/φ0 = 3,333, L = 10, horizonte t = 9 (3 PV), dt fixo = Cr·dx/v com `fixed_dt_params`; a marcha é um laço próprio de `m.step(dt)` (o `run_fixed` do harness é o mesmo laço; aqui ele registra o `Probe` e o instantâneo em 0,9·t_end). n_cuts = 0 nas 92 rodadas (84 da primeira versão e 8 da revisão r1).

**(a) Dissolução mineral.** `Params(mesh_cells=N, domain_length=10, c_inlet=0.10, c_e=0.016, alpha_diss=0, sigma_ai=0, gamma_diss=1e4, phi_max_ratio=3, eps_diss=ε)`, com c_eq = c_e χ/c_g = 0,010 e ε = (L/50)/(v·Da50) = 0,6 / 0,06 / 0,006 fixo no refino. Patch **P1** `initial={'C': 0.10}`. N = 50/100/200/400 × Cr = 0,25/0,5/1 × Da50 = 0,1/1/10 (36 rodadas). Casos adicionais: ε = 15, L = 100, N = 200, t = 90 com γ = 1e4, 100 e 1 (limpos: φ_max/φ0 = 1,000, 1,001, 1,060) e com γ = 0,042 (padrão; φ_max/φ0 = 2,42), todos com `phi_max_ratio = 3`; família `tr_*` (transiente, ver 7.4). Revisão r1: N = 800, Cr = 0,5, Da50 = 0,1 / 1 / 10 em (a) e (b) (6 rodadas, ids `x800_*`) e os dois γ de varredura (`a_eps15_g1`, `a_eps15_g100`).

**(b) Cristalização.** `Params(mesh_cells=N, domain_length=10, c_inlet=0, lambda_salt=0, sigma_ai=0, alpha_diss=0, c_e=0, tau_salt=(1-c_s)*(L/50)/(v*Da50))`, S0 (c_s = 0,26, ω0 = 0,13, valores de `Params()`). Patch **P1** `inlet={'Y': 1.02*c_s}`. Mesma grade de N, Cr e Da50 (36 rodadas). Casos adicionais com τ = 0,2 (padrão), L = 10, N = 400 (26 células por comprimento), nos conjuntos S0 e S1 (`omega_0 = 0.06513`, `c_s = 0.14866`). Balanço de sal por `balances_with_inflow`: ≤ 7,6e-12. Reator fechado de contraste (`roda_saltfines.py fechado`): `mesh_cells=2, domain_length=1, u_darcy=0`, P1 `initial={'Y': 1.02*c_s}`.

Nenhum patch **P2** foi usado. Nenhum arquivo do pacote saltfines foi editado. Os Params acima são os únicos overrides.

## 5. Mapeamento e fórmulas

Célula i do saltfines ↔ face i do PHREEQC (permanente). Constantes: v = u/φ0, dx = L/N.

### 5.1 (a) Dissolução

Permanente, f = 0, S_l = 1, ψ_l = 1, balanço upwind na célula i: u (M_i − M_{i−1})/dx = φ_i g_i (c_eq,i − M_i)/ε. Logo

d_i = 1 − M_i/c_eq,i = Π_{k≤i} 1/(1 + Da_k), Da_k = φ_k g_rock,k dx/(u ε), Da_nom = dx/(v ε).

γ se cancela (drive tem 1/(ε γ) e a fonte tem γ). Comprimento do DG0: L_fit = dx/ln(1 + Da); contra o analítico v·ε, L_fit/(v ε) − 1 = Da/ln(1+Da) − 1 (≈ Da/2 para Da pequeno: ordem 1 em dx). PHREEQC: d_i = e^(−Da i) (face de saída).

Definição de L_fit: inclinação de ln d_i contra i nas células contíguas desde a 1 com d_i ≥ 1e-3.

Normalização por c_eq local: C cai de 0,1 para 0,1 − 1,0e-7 ao longo da coluna, porque a porosidade criada (D > 0) entra em ∂(φC)/∂t. O valor de 1e-7 é exato: ∫D′ dx = φ0 c_eq v/γ = 1e-6 e C/u = 0,1. Isso muda c_eq,i de 1e-6 em valor relativo. Por isso a matriz (c_eq = 0,010 fixo) dá desvio de 1,001e-6 contra a lei com Da local, apenas 0,1 % acima do limite 1e-6; com c_eq local o desvio é 1,7e-7. As duas linhas aparecem no veredito. A matriz anuncia D ≤ 3e-6; o valor medido é até 2,0e-4 (ε = 0,006): registrado, sem consequência para o teste.

### 5.2 (b) Cristalização

Permanente, f = 0, S_l = 1 − A, ψ_l = ψ_salt = 1/S_l (λ_salt = 0, θ_dry = 0). Com ω = Y/S_l (salinidade da salmoura), a = A/S_l:

Y_i/S_i − Y_{i−1}/S_{i−1} = −(φ dx/(u τ)) (Y_i − c_s S_i),

ω_i − c_s = (ω_{i−1} − c_s)/(1 + Da_i), Da_i = φ_i S_i dx/(u τ), com ω_0 = Y_in no contorno.

Logo d_i = (ω_i − c_s)/(Y_in − c_s) = Π 1/(1 + Da_k) **exato**, com Da ≈ dx/(v τ) (S_l ≥ 0,9948). O equilíbrio é ω = c_s (A_eq = (Y_in − c_s)/(1 + Y_in − c_s) = 5,17e-3), e a soma (Y + A)/S_l = Y_in é conservada. A matriz usa (1 − c_s)·dx/(v τ) e Y_eq = c_s(1 − T)/(1 − c_s) com T = Y_in. Isso vale em reator fechado: T = Y + A constante, Ψ/φ = (T − c_s) − (1 − c_s) A, taxa (1 − c_s)/τ. Em escoamento T = Y_in S_l não é constante, e o fator se cancela. O d da matriz, (Y − Y_eq)/(Y_in − Y_eq), nem decai a zero (patamar 0,07 em Da = 1).

Comprimento: L_fit/(v τ/⟨S_l⟩) − 1 = Da/ln(1+Da) − 1, com ⟨S_l⟩ e Da = ⟨Da_k⟩ médios sobre as células usadas no ajuste de L_fit (revisão r1; a primeira versão fazia a média sobre todas as células, o que muda os valores na terceira ou quarta casa e não altera nenhum veredito). Como S_l varia 0,5 % ao longo do perfil, o erro de L em Da pequeno (4e-3 em N = 800) é do tamanho dessa variação, e a forma fechada com ⟨S_l⟩ passa a depender da definição da média; a referência sem média, dx/⟨ln(1+Da_k)⟩, é a usada nos critérios de 1e-3.

Da real por célula em (b): Da_k = S_l dx/(v τ) = Da50·(dx/dx50)·S_l/(1 − c_s). Em N = 50, 100, 200, 400 e 800 vale 0,135, 0,068, 0,034, 0,017 e 0,0084 (Da50 = 0,1), 10 vezes e 100 vezes isso para Da50 = 1 e 10 (13,5 em N = 50, 1,69 em N = 400, 0,84 em N = 800). Os valores do cabeçalho "Da50" são os da matriz, não os reais.

### 5.3 Vício do DG0 no comprimento de cristalização do caso base armazenado

Lei verificada em V03(b), válida em salmoura monofásica (f = 0): L_DG0/L_cont = Da/ln(1 + Da), Da = S_l dx/(v τ). Caso base: L = 100, 800 células, dx = 0,125, u = 1, φ0 = 0,30, v = 3,333, τ = 0,2, c_s = 0,26 (`vies_caso_base.py`, `resultados/vies_caso_base.json`):

| hipótese | Da | vício de L |
|---|---|---|
| S_l = 1 (limite) | 0,1875 | +9,1 % (forma exata); Da/2 daria 9,4 % |
| S_l = 1 − A_eq = 0,9948 (valor do ensaio V03) | 0,1865 | +9,06 % |
| matriz, (1 − c_s)·Da | 0,1388 | +6,8 % (forma exata) |

O +9,5 % da primeira versão (Da = dx/(v τ S_l) = 0,188) não vem de nenhum arquivo e usava a fórmula de Da com S_l invertido. O número acima vale apenas para salmoura monofásica. No caso base a cristalização ocorre em região bifásica, onde ψ_l = (1 − f)/S_l e o Da local é φ S_l dx/(u (1 − f) τ); essa expressão não foi verificada em V03 e o vício bifásico não foi medido. Qualquer previsão de V09, V10 ou V12 que use esse viés deve ser conferida contra o Da local da região bifásica.

## 6. Como reproduzir

```bash
export OMP_NUM_THREADS=1
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V03_damkohler
PY=/home/labmec/Documentos/venv-firedrake/bin/python
$PY gera_c3.py                        # pqi/
$PY roda_phreeqc.py                   # ~5 min (3 processos CLI)
$PY roda_saltfines.py lista           # 92 trabalhos (84 + 8 da revisao r1)
$PY roda_saltfines.py worker &        # no maximo 2 trabalhadores; fila retomavel
$PY roda_saltfines.py worker &        # ~1 h de relogio com carga da maquina
$PY roda_saltfines.py fechado         # reator fechado, ~10 s
$PY compara.py                        # tabelas, veredito.json, figuras/, tabela abaixo
```

Primeira versão do transiente (L = 10, t = 1,5, máscara de 10 dx) foi descartada: a dispersão numérica da frente contaminava a região onde se mede o erro de dt (ordem 0,69 em N = 100). Foi refeita com L = 20, t = 1,2 e máscara de 6 σ_num, σ_num = sqrt(2 α_num v t) (arquivos `tr_L20_*`).

## 7. Resultados

### 7.1 Perfis e lei do DG0

![perfis](figuras/fig1_perfis_deficit.png)

Figura 1: déficit permanente em N = 50. (a) saltfines (círculos) sobre a lei (1 + Da)^(−i) (tracejado) e PHREEQC (×) sobre exp(−Da i) (contínuo). (b) saltfines sobre o produto exato (contínuo); o tracejado é a lei da matriz.

Dependência de dt: Δ_dt = máx |d(Cr = 0,25) − d(Cr = 1)| ≤ 3,9e-12 em (a) e ≤ 1,2e-9 em (b) (`tabela_dt.csv`, Figura 4 à esquerda); o perfil permanente é puramente espacial. As diferenças do estacionário entre t = 9 e t = 8,1 em (a) (8,2e-6) vêm do crescimento de φ, não de transiente.

### 7.2 Comprimento de reação e refino em dx

![L vs dx](figuras/fig2_erro_comprimento_vs_dx.png)

Valores de `resultados/tabela_ordem.csv`. Em (a), Da por célula = Da50·50/N; em (b), Da real por célula = Da50·50/(N (1 − c_s)) (13,5 / 1,35 / 0,135 em N = 50 para Da50 = 10 / 1 / 0,1).

| Da50 | N = 50 → 800 | (a) erro de L_fit contra v ε | (b) erro de L_fit contra v τ/⟨S_l⟩ |
|---|---|---|---|
| 0,1 | 50, 100, 200, 400, 800 | 0,0492; 0,0248; 0,01245; 0,00624; 0,00312 | 0,0662; 0,0336; 0,0170; 0,00867; 0,00449 |
| 1 | idem | 0,4427; 0,2331; 0,1203; 0,0613; 0,0309 | 0,5784; 0,3079; 0,1604; 0,0822; 0,0418 |
| 10 | idem | 3,170; 1,791; 0,996; 0,541; 0,287 | 4,036; 2,289; 1,283; 0,705; 0,378 |

Ordem entre os dois níveis mais finos, Da50 = 0,1 / 1 / 10: (a) 0,997 / 0,974 / 0,879 (200 → 400) e 0,999 / 0,986 / 0,914 (400 → 800); (b) 0,972 / 0,964 / 0,864 (200 → 400) e 0,951 / 0,977 / 0,898 (400 → 800). A queda é a da forma fechada Da/ln(1+Da) − 1 (concordância de 6e-5 a 3,2e-4 nos cinco N em (a)); em (b), com o Da real, a forma fechada dá 0,864 e 0,899 nos mesmos pares de Da50 = 10. Em (b) com Da50 = 0,1 a ordem cai de 0,98 para 0,95 em N = 800: o erro de L (4,5e-3) fica do tamanho da variação de S_l (0,5 %) e a média ⟨S_l⟩ passa a pesar; contra dx/⟨ln(1+Da_k)⟩ o desvio é 2,9e-4. Em Da por célula alto o erro ainda não está no regime assintótico (Da/ln(1+Da) − 1 ≈ Da/2 só para Da ≪ 1); o par 400 → 800 de (a) com Da50 = 10 (1,25 → 0,625 por célula) entra na faixa 1 ± 0,1, o que demonstra a classe D.

PHREEQC × saltfines no mesmo Da por célula (Figura 5): o PHREEQC tem L_fit/(dx/Da) = 0,9994 (comprimento exponencial exato); o saltfines tem 1 + O(Da/2) pelo vício do DG0.

![PHREEQC](figuras/fig5_phreeqc.png)

### 7.3 Comprimento de cristalização, tau padrão

![b](figuras/fig3_cristalizacao_comprimentos.png)

τ = 0,2, N = 400 (dx = 0,025):

| conjunto | L_fit | v τ = `length_scales` | v τ/⟨S_l⟩ (com vício DG0 de 1,85 %) | v τ/(1 − c_s) (matriz) |
|---|---|---|---|---|
| S0 | 0,6823 | 0,6667 | 0,6696 (×1,0186 = 0,6823) | 0,9009 |
| S1 | 0,6809 | 0,6667 | 0,6684 (×1,0186 = 0,6809) | 0,7831 |

### 7.4 Passo de tempo transiente

![dt](figuras/fig4_dt.png)

Em x > v t + 6σ_num (ε = 0,6, t = 1,2, L = 20), o erro de M contra c_eq(1 − e^(−t/ε)) cai com ordem 0,993 (N = 100) e 0,996 (N = 200), e o saltfines reproduz a fórmula do Euler implícito (1 + dt/ε)^(−n) a 9e-8.

### 7.5 Reator fechado (contraste)

Sem escoamento, a razão (Y_n − Y_eq)/(Y_{n−1} − Y_eq) é 1/(1 + (1 − c_s) dt/τ) a 2e-14, e Y_eq = c_s(1 − T)/(1 − c_s) = 0,258173. A taxa ajustada é 3,686 contra (1 − c_s)/τ = 3,700 (erro de Euler implícito com dt/τ = 0,01) e 1/τ = 5.

### 7.6 Varredura de γ em ε = 15 (revisão r1)

![gamma](figuras/fig6_gamma_length_scales.png)

L = 100, N = 200, ε = 15, t = 90, Cr = 0,5. `length_scales()["dissolucao"]` = v ε γ (veja Figura 6); L_fit independe de γ.

| γ | `length_scales` | L_fit | L_fit da lei com Da_k locais | φ_max/φ0 | D_max | erro da lei local | critérios aplicados |
|---|---|---|---|---|---|---|---|
| 1e4 | 5e5 | 50,250 | 50,250 | 1,000006 | 1,8e-6 | 8,2e-8 | sim (1 % e 1e-6): passam |
| 100 | 5e3 | 50,244 | 50,243 | 1,0006 | 1,8e-4 | 8,2e-6 | não (registrado) |
| 1 | 50 | 49,747 | 49,607 | 1,060 | 1,8e-2 | 7,6e-4 | não (registrado) |
| 0,042 (padrão) | 2,1 | 43,784 | 46,010 | 2,417 | 0,43 | 2,3e-2 | não (registrado; caso não limpo) |

O erro da lei local multiplicado por γ é constante (8,2e-4 em γ = 1e4 e 100; 7,6e-4 em γ = 1): o perfil é quase estacionário e o desvio vem do termo M ∂φ/∂t (φ cresce linearmente em t com taxa ∝ 1/γ), não de erro do esquema. O critério de 1e-6 e a comparação a 1 % foram formulados com a premissa D ≤ 3e-6 da matriz (porosidade desacoplada), que só vale em γ = 1e4 (D_max = 1,8e-6); fora dela as linhas ficam registradas, com os valores no veredito.

## 8. Veredito

Gerado de `resultados/veredito.json` (83 linhas: 56 passam, 3 reprovam, 24 sem critério de aprovação). Classes: D discretização, S solver (tolerância do Newton; matriz, seção 9), M modelo ou código, C calibração, E estrutural (convenção 2.6 da matriz; nenhuma linha do V03 é S). A coluna Classe só é preenchida nas reprovações. A classe `spec` marca **desvio de especificação**: critério literal da matriz que o saltfines não satisfaz porque a referência ou a premissa da matriz está errada; essas linhas aparecem como "n/a (desvio de spec)", mantêm o valor e o critério literais e não contam como reprovação nem como classe E. O grupo `ref_matriz` reúne as 7 cuja referência (v τ/(1 − c_s), Da = (1 − c_s) dx/(v τ)) não vale para a suspensão advectada; a oitava é a lei com c_eq nominal fixo (seção 5.1). "Registrado" indica métrica sem critério de aprovação (monitores, achados de documentação, varredura de γ fora da premissa).

<!-- VEREDITO:INICIO -->
| Métrica | Valor | Referência | Critério | Passou | Classe | Nota |
|---|---|---|---|---|---|---|
| `phreeqc_vs_analitico_N50` | 1.048e-04 | 1.100e-04 | <= 1.1e-4 (2 alg. sig.) | sim | none | Da = 0.1/1/10; celulas 2-50; |Ca - Ca_an|/Ca_eq; arquivo gerado (-high_precision) |
| `phreeqc_bateria_vs_analitico_N50` | 1.103e-04 | 1.100e-04 | <= 1.1e-4 (2 alg. sig.) | sim | none | copia verbatim da bateria (so DATABASE muda); Ca impresso com 5 algarismos; erro contra o analitico exato Ca_eq(1 - exp(-Da i)); contra a coluna analitica impressa pela bateria (5 algarismos) o valor e 1.1095e-04; nos dois casos passa so pelo arredondamento a 2 algarismos (1.10e-4 e 1.11e-4 -> 1.1e-4) |
| `phreeqc_bateria_vs_gerado_N50` | 1.373e-05 | 0 | <= 1e-4 | sim | none | mesma coluna, impressao de 5 algarismos (bateria) x 15 (gerado) |
| `phreeqc_vs_analitico_N100` | 1.048e-04 | 1.100e-04 | <= 1.1e-4 (2 alg. sig.) | sim | none | mesmo k L/v, Da por celula = 0.05/0.5/5 |
| `phreeqc_vs_analitico_N200` | 1.048e-04 | 1.100e-04 | <= 1.1e-4 (2 alg. sig.) | sim | none | mesmo k L/v, Da por celula = 0.025/0.25/2.5 |
| `phreeqc_vs_analitico_N400` | 1.048e-04 | 1.100e-04 | <= 1.1e-4 (2 alg. sig.) | sim | none | mesmo k L/v, Da por celula = 0.0125/0.125/1.25 |
| `a_cortes_Newton` | 0 | 0 | n_cuts == 0 | sim | none | 36 rodadas (a) de dt fixo |
| `a_lei_DG0_Da_local` | 1.676e-07 | 0 | max|d_i - prod(1+Da_k)^-1| <= 1e-6 | sim | none | pior caso a_Da10_N400_Cr0.25; d = 1 - M/c_eq,i (c_eq local), Da_k com phi e g_rock locais; max sobre 36 rodadas |
| `a_lei_DG0_Da_local_ceq_nominal` | 1.001e-06 | 0 | max|d_i - prod(1+Da_k)^-1| <= 1e-6 | n/a (desvio de spec) | spec | Criterio literal mal posto (c_eq uniforme): NAO satisfeito por 0.1 % do limite; nao e contado como reprovacao. literal da matriz (c_eq = 0.010 fixo): o desvio vem de C = 0.1 - O(1e-7) (D cresce); pior a_Da1_N400_Cr0.5; o criterio supoe c_eq uniforme, mas a porosidade criada dilui C em phi0 c_eq v C/(gamma u) = 1e-7, valor da ordem do limite (a matriz tambem supoe D <= 3e-6, medido ate 2.0e-4); a lei com c_eq local (linha acima) passa a 1.7e-7 |
| `a_lei_DG0_Da_nominal` | 8.180e-05 | 0 | max|d_i - (1+Da)^-i| <= 1e-3 | sim | none | pior caso a_Da10_N400_Cr1; Da_nom = dx/(v eps) |
| `a_Lfit_sobre_dx_ln1Da` | 2.132e-05 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | sim | none | max |razao - 1|; pior a_Da10_N400_Cr0.25 (razao 0.999979) |
| `a_monitor_estacionario_t9_vs_t8p1` | 8.218e-06 | 0 | registrado | registrado | none | max|M(9) - M(8.1)|/c_eq; pior a_Da10_N400_Cr1; a deriva restante e o crescimento de phi (D linear em t) e nao uma transiente: a lei local de Da_k (acima) usa phi do instante final |
| `a_Lfit_sobre_vEps_menos1_Da0.1` | 0.049205 | 0.049 | igual a +4.9 %/+44 %/+317 % (1 % relativo) | sim | none | N=50, Cr=0.5; esperado Da/ln(1+Da)-1 = 0.0492; L_fit = 2.0984, v eps = 2.0000 |
| `a_Lfit_sobre_vEps_menos1_Da1` | 0.44269 | 0.44 | igual a +4.9 %/+44 %/+317 % (1 % relativo) | sim | none | N=50, Cr=0.5; esperado Da/ln(1+Da)-1 = 0.4427; L_fit = 0.2885, v eps = 0.2000 |
| `a_Lfit_sobre_vEps_menos1_Da10` | 3.1703 | 3.17 | igual a +4.9 %/+44 %/+317 % (1 % relativo) | sim | none | N=50, Cr=0.5; esperado Da/ln(1+Da)-1 = 3.1703; L_fit = 0.0834, v eps = 0.0200 |
| `a_ordem_Lfit_dx_Da0.1` | 0.99716 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | sim | none | ordens N=50->100->200->400: 0.989, 0.994, 0.997; erros: 0.0492, 0.0248, 0.01245, 0.006236 |
| `a_erro_L_vs_forma_fechada_Da0.1` | 1.592e-04 | 0 | |erro medido/forma fechada - 1| <= 1e-3 | sim | none | erro de L_fit nos quatro N contra Da/ln(1+Da)-1 (Da por celula = 0.1, 0.05, 0.025, 0.0125); ordem da forma fechada 0.989, 0.994, 0.997 |
| `a_ordem_Lfit_dx_Da1` | 0.97404 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | sim | none | ordens N=50->100->200->400: 0.925, 0.954, 0.974; erros: 0.4427, 0.2331, 0.1203, 0.06127 |
| `a_erro_L_vs_forma_fechada_Da1` | 9.870e-05 | 0 | |erro medido/forma fechada - 1| <= 1e-3 | sim | none | erro de L_fit nos quatro N contra Da/ln(1+Da)-1 (Da por celula = 1, 0.5, 0.25, 0.125); ordem da forma fechada 0.925, 0.954, 0.974 |
| `a_ordem_Lfit_dx_Da10` | 0.87881 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | **não** | D | ordens N=50->100->200->400: 0.824, 0.847, 0.879; erros: 3.17, 1.791, 0.9956, 0.5414; regime pre-assintotico (Da por celula 10 -> 1.25): a ordem da forma fechada Da/ln(1+Da)-1 e 0.824, 0.847, 0.879 e tende a 1 com Da -> 0; com o refino a N=800: erro = 0.2873, ordem do par N=400->800 = 0.914 (forma fechada com o Da por celula da rodada: 0.914); ver as linhas _par_400_800 |
| `a_erro_L_vs_forma_fechada_Da10` | 6.069e-05 | 0 | |erro medido/forma fechada - 1| <= 1e-3 | sim | none | erro de L_fit nos quatro N contra Da/ln(1+Da)-1 (Da por celula = 10, 5, 2.5, 1.25); ordem da forma fechada 0.824, 0.847, 0.879 |
| `a_Delta_dt_Cr0p25_vs_1` | 3.860e-12 | 0 | <= 1e-8 | sim | none | d com c_eq nominal; pior Da50=10, N=400; com c_eq local 3.86e-12; da lei com Da_k locais 3.81e-12; ver tabela_dt.csv |
| `a_monitor_g_rock_min` | 0.99967 | 0.9995 | >= 0.9995 | sim | none | g_rock >= 0.9995 (matriz) |
| `a_monitor_D_max` | 2.001e-04 | 3.000e-06 | - | registrado | none | matriz anuncia D <= 3e-6; o valor cresce com 1/eps (eps = 0.006): D = O(phi0 c_eq t/(eps gamma)); registrado |
| `a_monitor_phi_dev_max` | 2.001e-04 | 0 | - | registrado | none | max|phi - phi0| ao fim |
| `a_monitor_C_desvio_max` | 1.000e-07 | 0 | - | registrado | none | max|C - 0.10| ao fim: o crescimento de phi (D>0) dilui C em O(1e-7) |
| `a_eps15_Lfit_sobre_vEps_gamma1` | 0.99493 | 1.005 | registrado (premissa D <= 3e-6 nao vale) | registrado | none | premissa D <= 3e-6 da matriz nao vale (D_max = 0.0181, g_rock_min = 0.9699): o perfil e quase estacionario com o termo M dphi/dt; L = 100, N = 200, eps = 15, gamma = 1, t = 90; L_fit = 49.747 contra v eps = 50.000; esperado (1 + Da/2...) = 1.00499; phi_max/phi0 = 1.0602; L_fit da lei com Da_k locais = 49.607 |
| `a_eps15_lei_DG0_local_gamma1` | 7.623e-04 | 0 | registrado | registrado | none | premissa D <= 3e-6 da matriz nao vale (D_max = 0.0181, g_rock_min = 0.9699): o perfil e quase estacionario com o termo M dphi/dt; max|d_i - prod(1+Da_k)^-1| com phi, g_rock e c_eq locais; gamma = 1; erro x gamma = 0.000762 |
| `a_eps15_Lfit_sobre_vEps_gamma100` | 1.0049 | 1.005 | registrado (premissa D <= 3e-6 nao vale) | registrado | none | premissa D <= 3e-6 da matriz nao vale (D_max = 0.000178, g_rock_min = 0.9997): o perfil e quase estacionario com o termo M dphi/dt; L = 100, N = 200, eps = 15, gamma = 100, t = 90; L_fit = 50.244 contra v eps = 50.000; esperado (1 + Da/2...) = 1.00499; phi_max/phi0 = 1.0006; L_fit da lei com Da_k locais = 50.243 |
| `a_eps15_lei_DG0_local_gamma100` | 8.172e-06 | 0 | registrado | registrado | none | premissa D <= 3e-6 da matriz nao vale (D_max = 0.000178, g_rock_min = 0.9997): o perfil e quase estacionario com o termo M dphi/dt; max|d_i - prod(1+Da_k)^-1| com phi, g_rock e c_eq locais; gamma = 100; erro x gamma = 0.000817 |
| `a_eps15_Lfit_sobre_vEps` | 1.005 | 1.005 | L_fit = v eps com o vies do DG0 (1 %) | sim | none | L = 100, N = 200, eps = 15, gamma = 10000, t = 90; L_fit = 50.250 contra v eps = 50.000; esperado (1 + Da/2...) = 1.00499; phi_max/phi0 = 1.0000; L_fit da lei com Da_k locais = 50.250 |
| `a_eps15_lei_DG0_local` | 8.177e-08 | 0 | <= 1e-6 | sim | none | max|d_i - prod(1+Da_k)^-1| com phi, g_rock e c_eq locais; gamma = 10000; erro x gamma = 0.000818 |
| `a_eps15_gamma0p042_Lfit_registro` | 0.87569 | 1.005 | registrado (premissa D <= 3e-6 nao vale) | registrado | none | premissa D <= 3e-6 da matriz nao vale (D_max = 0.425, g_rock_min = 0.2913): o perfil e quase estacionario com o termo M dphi/dt; L = 100, N = 200, eps = 15, gamma = 0.042, t = 90; L_fit = 43.784 contra v eps = 50.000; esperado (1 + Da/2...) = 1.00499; phi_max/phi0 = 2.4175; L_fit da lei com Da_k locais = 46.010; NAO mede v eps de forma limpa |
| `a_eps15_gamma0p042_lei_DG0_local_registro` | 0.023174 | 0 | registrado | registrado | none | premissa D <= 3e-6 da matriz nao vale (D_max = 0.425, g_rock_min = 0.2913): o perfil e quase estacionario com o termo M dphi/dt; max|d_i - prod(1+Da_k)^-1| com phi, g_rock e c_eq locais; gamma = 0.042; erro x gamma = 0.000973 |
| `a_eps15_length_scales_dissolucao_vs_Lfit_gamma1` | 1.0051 | 1 | length_scales()[dissolucao] = L_fit (registrado) | registrado | none | length_scales()['dissolucao'] = 50 (= v eps gamma = 50); L_fit = 49.747; L_fit*gamma/length_scales = 0.9949; achado de documentacao/regra de malha (matriz), registrado e nao reprovado |
| `a_eps15_length_scales_dissolucao_vs_Lfit_gamma100` | 99.514 | 1 | length_scales()[dissolucao] = L_fit (registrado) | registrado | none | length_scales()['dissolucao'] = 5000 (= v eps gamma = 5000); L_fit = 50.244; L_fit*gamma/length_scales = 1.0049; achado de documentacao/regra de malha (matriz), registrado e nao reprovado |
| `a_eps15_length_scales_dissolucao_vs_Lfit_gamma10000` | 9950.3 | 1 | length_scales()[dissolucao] = L_fit (registrado) | registrado | none | length_scales()['dissolucao'] = 500000 (= v eps gamma = 500000); L_fit = 50.250; L_fit*gamma/length_scales = 1.0050; achado de documentacao/regra de malha (matriz), registrado e nao reprovado |
| `a_eps15_Lfit_independe_de_gamma` | 0.01001 | 0 | registrado | registrado | none | L_fit(gamma)/L_fit(1e4) - 1 para gamma = 1: -1.00e-02, 100: -1.03e-04, 10000: +0.00e+00; em gamma = 1 phi sobe 6.0 % e a lei com Da_k locais explica o desvio (L_fit da lei local 49.607, 50.243, 50.250); gamma se cancela entre drive (1/(eps gamma)) e solute_source (gamma); length_scales() cresce com gamma |
| `transiente_ordem_dt_N100` | 0.99291 | 1 | ordem 1 em dt (+/- 0.1) | sim | none | erro em x > v t + 6 sigma_num contra c_eq(1 - e^(-t/eps)); Cr = 0.125, 0.25, 0.5, 1; erros 0.001688, 0.003369, 0.00671, 0.01331; ordens 0.997, 0.994, 0.988; max|M - Euler implicito exato| 8.97e-08 |
| `transiente_ordem_dt_N200` | 0.99644 | 1 | ordem 1 em dt (+/- 0.1) | sim | none | erro em x > v t + 6 sigma_num contra c_eq(1 - e^(-t/eps)); Cr = 0.125, 0.25, 0.5, 1; erros 0.000845, 0.001688, 0.003369, 0.00671; ordens 0.998, 0.997, 0.994; max|M - Euler implicito exato| 8.01e-08 |
| `b_cortes_Newton` | 0 | 0 | n_cuts == 0 | sim | none | 36 rodadas (b) de dt fixo |
| `b_lei_DG0_Da_local` | 6.222e-10 | 0 | max|d_i - prod(1+Da_k)^-1| <= 1e-6 | sim | none | d = (Y/S_l - c_s)/(Y_in - c_s); Da_k = phi S_l,k dx/(u tau) local; pior b_Da0.1_N400_Cr1; max sobre 36 rodadas |
| `b_lei_DG0_Da_nominal_matriz` | 0.10879 | 0 | max|d_i - (1+Da_nom)^-i| <= 1e-3 | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. Da_nom = (1 - c_s) dx/(v tau) (matriz) subestima o Da real dx S_l/(v tau) em ~1/(1 - c_s); pior b_Da0.1_N400_Cr0.25 |
| `b_Lfit_sobre_dx_ln1Da_real` | 2.851e-04 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | sim | none | referencia dx/<ln(1+Da_k)> com Da_k reais; pior b_Da0.1_N400_Cr0.25 (razao 1.000285) |
| `b_Lfit_sobre_dx_ln1Da_nominal_matriz` | 0.25492 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. referencia dx/ln(1+Da_nom) da matriz; pior b_Da0.1_N400_Cr1 (razao 0.7451) |
| `b_estacionario_t9_vs_t8p1` | 0 | 0 | <= 1e-9 (perfil estacionario atingido) | sim | none | max|Y(9) - Y(8.1)|; pior b_Da0.1_N100_Cr0.25 |
| `b_Lfit_sobre_vtau_1mcs_menos1_Da0.1_matriz` | -0.20755 | 0.049 | igual a +4.9 %/+44 %/+317 % (1 %) | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. N=50; L_an = v tau/(1-c_s) = 2.0000; L_fit = 1.5849 |
| `b_Lfit_sobre_vtau_sobre_Sl_menos1_Da0.1_derivado` | 0.066154 | 0.065855 | L_fit/L_an - 1 = Da/ln(1+Da) - 1 (1 % relativo) | sim | none | N=50; L_an = v tau/<S_l> = 1.4866; esperado Da/ln(1+Da)-1 com Da real = 0.0659 |
| `b_Lfit_sobre_vtau_1mcs_menos1_Da1_matriz` | 0.17354 | 0.44 | igual a +4.9 %/+44 %/+317 % (1 %) | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. N=50; L_an = v tau/(1-c_s) = 0.2000; L_fit = 0.2347 |
| `b_Lfit_sobre_vtau_sobre_Sl_menos1_Da1_derivado` | 0.57842 | 0.57811 | L_fit/L_an - 1 = Da/ln(1+Da) - 1 (1 % relativo) | sim | none | N=50; L_an = v tau/<S_l> = 0.1487; esperado Da/ln(1+Da)-1 com Da real = 0.5781 |
| `b_Lfit_sobre_vtau_1mcs_menos1_Da10_matriz` | 2.7449 | 3.17 | igual a +4.9 %/+44 %/+317 % (1 %) | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. N=50; L_an = v tau/(1-c_s) = 0.0200; L_fit = 0.0749 |
| `b_Lfit_sobre_vtau_sobre_Sl_menos1_Da10_derivado` | 4.0355 | 4.0352 | L_fit/L_an - 1 = Da/ln(1+Da) - 1 (1 % relativo) | sim | none | N=50; L_an = v tau/<S_l> = 0.0149; esperado Da/ln(1+Da)-1 com Da real = 4.0352 |
| `b_ordem_Lfit_dx_Da0.1` | 0.97213 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | sim | none | ordens N=50->100->200->400: 0.979, 0.980, 0.972; erros: 0.06615, 0.03356, 0.01701, 0.008673 |
| `b_ordem_Lfit_dx_Da1` | 0.96399 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | sim | none | ordens N=50->100->200->400: 0.910, 0.941, 0.964; erros: 0.5784, 0.3079, 0.1604, 0.0822 |
| `b_ordem_Lfit_dx_Da10` | 0.8639 | 1 | ordem observada 1 +/- 0.1 (ultimo par) | **não** | D | ordens N=50->100->200->400: 0.818, 0.835, 0.864; erros: 4.036, 2.289, 1.283, 0.7049; regime pre-assintotico: Da real por celula (N=50..400) = 13.5, 6.76, 3.38, 1.69; ordem da forma fechada com esse Da: 0.818, 0.836, 0.864; com o refino a N=800: erro = 0.3782, ordem do par N=400->800 = 0.898 (forma fechada com o Da por celula da rodada: 0.899); ver as linhas _par_400_800 |
| `b_Delta_dt_Cr0p25_vs_1` | 1.210e-09 | 0 | <= 1e-8 | sim | none | pior Da50=0.1, N=400; ver tabela_dt.csv |
| `b_monitor_A_max` | 0.0051731 | 0.005 | - | registrado | none | matriz anuncia A <= 5e-3; A_eq = (Y_in - c_s)/(1 + Y_in - c_s) = 0.00517 com c_s = 0.26 (registrado) |
| `b_monitor_balanco_sal` | 7.577e-12 | 0 | <= 1e-9 | sim | none | balances_with_inflow()['salt_err_in'] |
| `b_monitor_phi_dev` | 0 | 0 | - | registrado | none | max|phi - phi0| |
| `b_padrao_S0_Lfit_sobre_vtau_sobre_Sl` | 2.839e-04 | 0 | L_fit = v tau/<S_l> com o vies DG0 (1 %) | sim | none | tau = 0.2, L = 10, N = 400 (dx = 0.025); L_fit = 0.6823; length_scales()[cristalizacao] = 0.6667 (= v tau); v tau/<S_l> = 0.6696 com vies DG0 0.0186; v tau/(1-c_s) = 0.9009; L_fit/length_scales = 1.0234 |
| `b_padrao_S0_length_scales_vs_Lfit` | -0.0047226 | 0 | <= 2 % | sim | none | length_scales()[cristalizacao] = v tau contra L_fit sem o vies DG0 (a diferenca e v tau (1/<S_l> - 1) = 0.5 %) |
| `b_padrao_S0_Lfit_sobre_vtau_1mcs` | -0.24269 | 0 | L_fit = v tau/(1 - c_s) com o vies DG0 (1 %) | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. L_fit/(v tau/(1-c_s)) = 0.7573 (c_s = 0.26); a matriz previa 0.90 (S0) e 0.78 (S1) |
| `b_padrao_S0_lei_DG0_local` | 5.371e-10 | 0 | <= 1e-6 | sim | none | tau = 0.2 |
| `b_padrao_S1_Lfit_sobre_vtau_sobre_Sl` | 1.624e-04 | 0 | L_fit = v tau/<S_l> com o vies DG0 (1 %) | sim | none | tau = 0.2, L = 10, N = 400 (dx = 0.025); L_fit = 0.6809; length_scales()[cristalizacao] = 0.6667 (= v tau); v tau/<S_l> = 0.6684 com vies DG0 0.0186; v tau/(1-c_s) = 0.7831; L_fit/length_scales = 1.0214 |
| `b_padrao_S1_length_scales_vs_Lfit` | -0.0027063 | 0 | <= 2 % | sim | none | length_scales()[cristalizacao] = v tau contra L_fit sem o vies DG0 (a diferenca e v tau (1/<S_l> - 1) = 0.5 %) |
| `b_padrao_S1_Lfit_sobre_vtau_1mcs` | -0.13048 | 0 | L_fit = v tau/(1 - c_s) com o vies DG0 (1 %) | registrado | spec [ref_matriz] | Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. L_fit/(v tau/(1-c_s)) = 0.8695 (c_s = 0.14866); a matriz previa 0.90 (S0) e 0.78 (S1) |
| `b_padrao_S1_lei_DG0_local` | 4.340e-10 | 0 | <= 1e-6 | sim | none | tau = 0.2 |
| `fechado_razao_por_passo_vs_Euler_implicito` | 2.254e-14 | 0 | <= 1e-9 | sim | none | reator fechado (u = 0): (Y_n - Y_eq)/(Y_n-1 - Y_eq) = 1/(1 + (1-c_s) dt/tau) = 0.992654358; Y_eq = c_s(1 - T)/(1 - c_s) = 0.258173; Y(t=1) = 0.258349089 |
| `fechado_taxa_sobre_1mcs_tau` | 0.99632 | 1 | 1 +/- 2 % (a taxa vale (1 - c_s)/tau, nao 1/tau) | sim | none | taxa de decaimento ajustada 3.6864 contra (1-c_s)/tau = 3.7000 e 1/tau = 5.0000; o desvio e o erro de Euler implicito em dt/tau = 0.01 |
| `a_ordem_Lfit_dx_Da0.1_par_400_800` | 0.99874 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | sim | none | N=400->800 (Da50-equivalente por celula 0.0125 -> 0.00625; Cr = 0.5); erros 0.006236 -> 0.003121; ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada (nominal): 0.999 |
| `a_erro_L_vs_forma_fechada_Da0.1_N800` | 3.180e-04 | 0 | |erro medido/forma fechada - 1| <= 1e-3 | sim | none | erro de L_fit em N=800 contra Da/ln(1+Da)-1 = 0.0031218 |
| `a_ordem_Lfit_dx_Da1_par_400_800` | 0.98621 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | sim | none | N=400->800 (Da50-equivalente por celula 0.125 -> 0.0625; Cr = 0.5); erros 0.06127 -> 0.03093; ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada (nominal): 0.986 |
| `a_erro_L_vs_forma_fechada_Da1_N800` | 2.054e-04 | 0 | |erro medido/forma fechada - 1| <= 1e-3 | sim | none | erro de L_fit em N=800 contra Da/ln(1+Da)-1 = 0.030934 |
| `a_ordem_Lfit_dx_Da10_par_400_800` | 0.91431 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | sim | none | N=400->800 (Da50-equivalente por celula 1.25 -> 0.625; Cr = 0.5); erros 0.5414 -> 0.2873; ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada (nominal): 0.914 |
| `a_erro_L_vs_forma_fechada_Da10_N800` | 1.474e-04 | 0 | |erro medido/forma fechada - 1| <= 1e-3 | sim | none | erro de L_fit em N=800 contra Da/ln(1+Da)-1 = 0.28731 |
| `b_ordem_Lfit_dx_Da0.1_par_400_800` | 0.95134 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | sim | none | N=400->800 (Da50-equivalente por celula 0.0125 -> 0.00625; Cr = 0.5); erros 0.008673 -> 0.004485; ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada (real, 0.008385 -> 0.004198): 0.998 |
| `b_Lfit_sobre_dx_ln1Da_real_Da0.1_N800` | 2.855e-04 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | sim | none | N=800; referencia dx/<ln(1+Da_k)> (Da_k reais nas celulas do ajuste), independente da media de S_l; contra a forma fechada com <S_l> (media sobre as celulas do ajuste) a diferenca e 6.83e-02 |
| `b_ordem_Lfit_dx_Da1_par_400_800` | 0.97675 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | sim | none | N=400->800 (Da50-equivalente por celula 0.125 -> 0.0625; Cr = 0.5); erros 0.0822 -> 0.04177; ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada (real, 0.0819 -> 0.04148): 0.982 |
| `b_Lfit_sobre_dx_ln1Da_real_Da1_N800` | 2.810e-04 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | sim | none | N=800; referencia dx/<ln(1+Da_k)> (Da_k reais nas celulas do ajuste), independente da media de S_l; contra a forma fechada com <S_l> (media sobre as celulas do ajuste) a diferenca e 7.06e-03 |
| `b_ordem_Lfit_dx_Da10_par_400_800` | 0.89838 | 1 | ordem observada 1 +/- 0.1 (par 400->800) | **não** | D | N=400->800 (Da50-equivalente por celula 1.25 -> 0.625; Cr = 0.5); erros 0.7049 -> 0.3782; ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada (real, 0.7046 -> 0.3779): 0.899 |
| `b_Lfit_sobre_dx_ln1Da_real_Da10_N800` | 2.282e-04 | 0 | L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3 | sim | none | N=800; referencia dx/<ln(1+Da_k)> (Da_k reais nas celulas do ajuste), independente da media de S_l; contra a forma fechada com <S_l> (media sobre as celulas do ajuste) a diferenca e 8.33e-04 |
| `ext_N800_lei_DG0_local` | 1.355e-07 | 0 | <= 1e-6 | sim | none | max|d_i - prod(1+Da_k)^-1| nas 6 rodadas N = 800 (a: c_eq local; b: Da_k real) |
| `ext_cortes_Newton` | 0 | 0 | n_cuts == 0 | sim | none | 8 rodadas acrescentadas na revisao r1 (6 com N = 800 e 2 da varredura de gamma em eps = 15) |

<!-- VEREDITO:FIM -->

Leitura. Em (a), todos os critérios numéricos da matriz passam, exceto a ordem em Da = 10 no par 200 → 400 (pré-assintótico; no par 400 → 800 passa com 0,914) e a forma literal com c_eq nominal (desvio de especificação, seção 5.1). Em (b), a lei do DG0 e os comprimentos passam com a referência derivada das equações; as 7 linhas `ref_matriz` não são satisfeitas porque a referência da matriz está errada para escoamento, e ficam como desvio de especificação (a nota "classe M" da matriz, para L_fit = v τ, não se aplica: o código segue a própria lei exata a 6e-10). A ordem de (b) em Da50 = 10 reprova nos dois pares (0,864 e 0,898): a forma fechada com o Da real de (b) dá 0,864 e 0,899, logo o desvio é pré-assintótico (classe D). A comparação `length_scales()` × L_fit é achado de documentação, registrado (seção 7.6).

**Escada (regra 2.7, leitura revista pelas decisões do autor de 13/10/2026; `00_mapas/DECISAO_AUTOR_escada.md`, matriz seção 9).** As três reprovações do V03 são de classe **D** (ordens pré-assintóticas em Da alto, que seguem a forma fechada). Pela decisão D3, uma reprovação D ou S não reprova o teste para a regra 2.7: só falha de classe M de código ou modelo reprova, e o V03 não tem nenhuma. Pela decisão D2, as comparações de frente de V04 a V06 e de V09 a V11 **são interpretadas com as ressalvas registradas no V02, no V03 e no V06**; a ressalva do V03 é que as ordens de convergência de L_fit em Da alto são pré-assintóticas e seguem a forma fechada Da/ln(1 + Da) − 1 (de modo que a forma fechada, e não a ordem 1, é o que se espera nas malhas testadas). A regra literal anterior ("V03 reprovado: nenhuma comparação de frente é interpretada") deixa de valer.

## 9. Desvios em relação à especificação

1. **Referência (b).** Da = (1 − c_s) dx/(v τ) e L = v τ/(1 − c_s) (matriz) substituídos por Da = φ S_l dx/(u τ) e L = v τ/⟨S_l⟩ (seção 5.2). Os critérios literais foram avaliados e estão no veredito com o valor medido, como desvio de especificação (classe `spec`, grupo `ref_matriz`); na primeira versão estavam como reprovados de classe E, o que contraria a convenção 2.6 (E é efeito do PHREEQC ausente no saltfines). O d de (b) foi redefinido como (Y/S_l − c_s)/(Y_in − c_s); o literal (Y − Y_eq)/(Y_in − Y_eq) não decai a zero. A correção é inequívoca: o código segue a lei derivada a 6e-10 em 36 rodadas, e o reator fechado confirma o (1 − c_s).
2. **Normalização de d em (a)** por c_eq local, além da literal (c_eq = 0,010). Ambas reportadas. A literal fica como desvio de especificação: o critério supõe c_eq uniforme, e C cai 1e-7 pela criação de poro (seção 5.1).
3. **Ordem em dx**: critério da matriz mantido (1 ± 0,1) no último par da grade especificada (200 → 400) e reprovado em Da50 = 10; acrescentadas a linha "erro contra forma fechada" (≤ 1e-3) e, na revisão r1, as rodadas N = 800 com o par 400 → 800 (`*_par_400_800`).
4. **PHREEQC:** `-m0` 1000, números 1000+ e saída de alta precisão (seção 3); critério 1,1e-4 com dois algarismos significativos.
5. **Monitores da matriz** inconsistentes, registrados sem reprovar: D ≤ 3e-6 (medido 2,0e-4) e A ≤ 5e-3 (A_eq = 5,17e-3).
6. **Estacionário.** O horizonte t = 9 basta, mas em (a) o perfil continua a variar a 8,2e-6 de c_eq por causa de D.
7. **Transiente**: L = 20 e t = 1,2 em vez de os da primeira versão (seção 6).
8. A matriz cita Da_cry = 0,139 em 800 células (+6,8 %). Esse valor usa o fator (1 − c_s) do reator fechado. Em salmoura monofásica o Da é S_l dx/(v τ) = 0,1875 e o vício de L é +9,1 % (seção 5.3). A primeira versão deste LEIAME dizia +9,5 % com Da = dx/(v τ S_l); estava errado (revisão r1). Para o caso base bifásico o Da local é φ S_l dx/(u (1 − f) τ) e não foi medido.
9. **Premissa D ≤ 3e-6 na varredura de γ.** Os critérios de 1e-6 (lei local) e de 1 % (L_fit) em ε = 15 só são aplicados com γ = 1e4, onde a premissa vale; em γ = 100, 1 e 0,042 as linhas ficam registradas (seção 7.6). A comparação `length_scales()` × L_fit, que a primeira versão reprovava como classe M com γ = 0,042, passa a ser achado de documentação registrado, porque a matriz manda tratá-la assim e porque o caso γ = 0,042 não é limpo (φ chega a 0,725).
10. **Média de S_l em (b).** A referência v τ/⟨S_l⟩ e o Da da forma fechada passam a ser médias sobre as células do ajuste de L_fit (antes, sobre todas). Os valores mudam na terceira ou quarta casa (por exemplo, erro em Da50 = 1: 0,5778 → 0,5784; ordem em Da50 = 1: 0,970 → 0,964) e nenhum veredito muda.
11. O custo real foi maior que os 15 min previstos (cerca de 1 h de relógio para 84 rodadas, 2 processos, máquina carregada; as 8 rodadas da revisão r1 levaram cerca de 15 min).

## 10. Achados para o autor do modelo

1. `length_scales()["dissolucao"]` = u ε γ/φ0 (2,1 nos padrões) não é o comprimento do perfil de M, que é v ε (50): γ se cancela entre `drive` e `solute_source`. Varredura de γ em ε = 15 (seção 7.6): L_fit = 50,2 em γ = 1e4 e 100 e 49,7 em γ = 1, contra `length_scales` = 5e5, 5e3 e 50. Se a intenção era a escala de criação de poro, a documentação deve dizer isso; para a regra de malha (dx ≤ l/5) a dissolução não é limitante em nenhum dos dois valores.
2. O comprimento de cristalização em escoamento é v τ/S_l, igual ao de `length_scales()` a 0,5 %. O fator 1/(1 − c_s) é do reator fechado. O vício de DG0 em salmoura monofásica no caso armazenado (800 células, S0) é +9,1 % (Da = 0,1875); no caso base bifásico o Da local é φ S_l dx/(u (1 − f) τ) e não foi medido em V03. A matriz traz +6,8 %, que usa o fator (1 − c_s) do reator fechado.
3. Os cristais suspensos são advectados com o portador 1/S_l da salmoura. O fluxo total de volume fica u(1 + A/S_l) em vez de u (A_eq/S_l = 0,5 % aqui): é a hipótese H3 já conhecida (o balanço de água não fecha por construção).
4. O crescimento de porosidade pela dissolução dilui C (∂(φC)/∂t). Com γ = 1e4 o efeito é 1e-7; com γ = 0,042, φ chega a 0,725 em t = 90 e c_eq deixa de ser uniforme.

## 11. Limitações

- A lei do DG0 foi verificada para u uniforme, salmoura monofásica (f = 0, S_l ≈ 1) e φ ≈ φ0; o Da local da região bifásica do caso base, φ S_l dx/(u (1 − f) τ), não foi medido; o acoplamento com fases de gás, retenção de sal e zona seca é testado em V07 a V10.
- (b) usa sobressaturação de 2 % e S0 como caso principal; S1 só em τ = 0,2.
- O PHREEQC usa lei linear isolada do esquema químico completo (pitzer.dat, 60 °C, 148,04 atm): o teste é matemático.
- Célula 1 do PHREEQC: recebe meio passo de cinética (erro de 0,05 a 0,24 de Ca_eq em Da = 1) e foi excluída dos ajustes.
- A rodada N = 400 × Cr = 0,25 tem 4800 passos; todas as rodadas fecharam com n_cuts = 0.

## 12. Arquivos

- `gera_c3.py`, `pqi/`, `roda_phreeqc.py`, `roda_saltfines.py`, `compara.py`, `vies_caso_base.py` (cálculo do vício do caso base, seção 5.3).
- `resultados/`: `phreeqc_*.csv/json`, `saida_phreeqc/`, `sf/*.json` (92 rodadas, perfis completos, Params, patches, n_cuts), `vies_caso_base.json`, `auditoria_r1.md` e `auditoria_r1_scripts/` (auditoria independente), `roda_saltfines_r1_w*.log`, `tabela_a.csv`, `tabela_b.csv`, `tabela_phreeqc.csv`, `tabela_ordem.csv`, `tabela_dt.csv`, `tabela_transiente.csv`, `resumo.json`, `veredito.json`, `tabela_veredito.md`, logs.
- `figuras/`: `fig1`–`fig6` (fundo branco, eixos em inglês, 200 dpi).

## 13. Histórico de revisão

### r1 (2026-10-07), após a auditoria r1 (`resultados/auditoria_r1.md`)

Todas as métricas-chave da primeira versão foram recalculadas pelo auditor e concordam; a auditoria também reproduziu bit a bit uma rodada de cada família e uma saída do PHREEQC. O que mudou:

1. **Problema material: vício do caso base (+9,5 %).** Aceito. O número estava errado (a forma fechada dá +9,1 %, a origem do +9,5 % não é rastreável; Da/2 daria 9,4 %), não constava de nenhum arquivo e extrapolava a salmoura monofásica para o caso base bifásico. Corrigido em seções 2 (item 6), 5.3, 9 (desvio 8) e 10 (item 2), nos `findings_for_author` e nos pontos em aberto. O cálculo está em `vies_caso_base.py` e `resultados/vies_caso_base.json`. O Da local bifásico, φ S_l dx/(u(1 − f)τ), fica declarado como não medido.
2. **Classe E nas 7 linhas `ref_matriz`.** Aceito. Passam a ser desvio de especificação (classe `spec`, "n/a"), com valor e critério literais preservados. `vcomum.veredito` só aceita D/M/C/E/none; a reclassificação é feita em `compara.py` por edição do JSON do veredito, sem alterar o módulo compartilhado.
3. **`a_lei_DG0_Da_local_ceq_nominal` sem classe.** Aceito. A causa é a premissa de c_eq uniforme do critério literal (C cai 1e-7 pela criação de poro, da ordem do limite 1e-6). Classificada como desvio de especificação (critério mal posto).
4. **`length_scales` × L_fit com γ = 0,042.** Aceito. Foram rodados γ = 100 e γ = 1 (ε = 15, L = 100, N = 200), que mantêm φ ≈ φ0; o caso γ = 0,042 fica registrado com a lei local (erro 0,023, φ até 0,725), sem concluir dele. A classe M foi retirada: a matriz manda tratar a diferença como achado de documentação. A nota "20,8 (= 1/γ = 23,8)" foi removida; o produto L_fit·γ/`length_scales` vale 0,995, 1,005 e 1,005 nos três γ limpos. Resultado novo, que não estava na auditoria: nos γ = 100 e 1 a lei local erra 8,2e-6 e 7,6e-4 (proporcional a 1/γ, termo M ∂φ/∂t); por isso os critérios de 1e-6 e 1 % só se aplicam a γ = 1e4 e as demais linhas ficam registradas.
5. **Bateria (1,109e-4).** Aceito. O valor primário passa a ser contra o analítico exato (1,103e-4); contra a coluna impressa é 1,1095e-4. Passa nos dois casos só pelo arredondamento a 2 algarismos.
6. **Da real por célula em (b).** Aceito. Declarado na seção 5.2 e na tabela 7.2 (0,135 / 1,35 / 13,5 em N = 50).
7. **Cabeçalho de `roda_saltfines.py`.** Corrigido: a marcha é um laço próprio de `m.step`.
8. **Diferenças de definição da média de S_l (ordem de b em Da50 = 1: 0,964; L_fit/(v τ/⟨S_l⟩ · viés)).** Reconciliadas: a média passa a ser sobre as células do ajuste; os valores agora coincidem com os do auditor (ordem 0,964; +2,8e-4 em S0 contra +2,1e-4 do auditor, diferença só na definição do Da do viés).
9. **Figura 3, rótulos sobrepostos.** Corrigido (ticks fixos em dx = 0,025, 0,05, 0,1, 0,2).
10. **Classe D inferida em Da(N = 50) = 10.** Aceito. Foram rodados N = 800 (Da50 = 0,1 / 1 / 10, (a) e (b), 6 rodadas, n_cuts = 0). Em (a) o par 400 → 800 dá 0,914 e passa; em (b) dá 0,898 e falha por 2e-3, igual à forma fechada com o Da real (0,899). A ordem em Da50 = 10 continua reprovada no último par da grade especificada nos dois blocos, agora com a classe D demonstrada. Descoberta nesta rodada: a nota da primeira versão dizia que (b) tinha "a mesma sequência de Da por célula" que (a); isso estava errado, o Da real de (b) é 1/(1 − c_s) vezes maior. Corrigido no veredito.

Sem discordância com o auditor. As rodadas e figuras novas estão em `resultados/sf/x800_*`, `a_eps15_g1`, `a_eps15_g100` e `figuras/fig6_gamma_length_scales.png`; as rodadas originais não foram refeitas (tabelas e figuras são regeneradas por `compara.py`).

### Decisões do autor (13/10/2026)

Origem: `00_mapas/DECISAO_AUTOR_escada.md` (D2, D3) e matriz, seção 9. Só texto: o `veredito.json`, os valores, os critérios e as três reprovações de classe D não mudaram, e `compara.py` não foi reexecutado.

| Mudança | Onde |
|---|---|
| Escada: as três reprovações D não reprovam o teste (D3); as frentes de V04 a V06 e V09 a V11 são lidas com a ressalva das ordens pré-assintóticas (D2) | seção 8, parágrafo "Escada" |
| Convenção de classes da seção 8 inclui S | seção 8 |

A auditoria vinculante (r2) é anterior e não cobre esta revisão.
