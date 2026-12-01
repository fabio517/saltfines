# V10 — Depósito de sal na zona seca com salmoura móvel: lei de Rankine-Hugoniot do sal, teto fechado, fator S0/S1, atraso cinético e célula 0 (N4)

Teste da matriz de validação (`00_mapas/MATRIZ_VALIDACAO.md`, seção V10; `matriz_validacao.json`, entrada `V10`). Data da execução: 2026-10-07; revisão r4 (2026-10-09) após as auditorias r1, r2, r3 e r4 (seção 12); classe do piso de salt_err, estado do V07 e escada atualizados em 2026-10-13 pelas decisões do autor (seção 12, última entrada). Todos os números abaixo estão em arquivos de `resultados/`; o arquivo de origem aparece entre parênteses ou na tabela de veredito (`resultados/veredito.json`, que tem também a coluna de notas).

## 1. Objetivo

Responder, para o patamar de sal depositado atrás da frente seca quando a salmoura que chega à frente é móvel:

1. O patamar é dado pela lei de Rankine-Hugoniot (RH) do sal, Sa_prev = T_a − F_a/v_dry, e não pelo teto de célula fechada? A lei vale em S0, S1 e S1g?
2. A razão S0/S1 do depósito segue a RH de cada rodada e não apenas o fator de auditoria 1,996?
3. A salinidade à frente da frente seca segue a forma fechada do saltfines, ω_a/ω0 = (1 − c_w − c_g)/(1 − c_w) (a matriz usava 1 − c_g, ver seção 9, item 12), e o que a desvia na rodada completa?
4. O excesso da célula 0 (1,28× o patamar) é legítimo?
5. Quanto do perfil depende de τ_salt, que não tem contrapartida no PHREEQC (largura da zona de atraso e patamar)?

O PHREEQC entra apenas no teto de célula fechada, na diluição por CO2 e na halita final da célula seca (equilíbrio). Ele não tem escoamento nem salmoura móvel, portanto a lei de RH é verificada contra a forma fechada do próprio saltfines (equações do modelo) e o teto contra o PHREEQC.

## 2. Lado PHREEQC

Entrada `pqi/v10_teto_50C.pqi` (ASCII puro, aprovada por `00_ferramentas/checar_pqi.py`: `resultados/checagem_pqi.json`), gerada por `gera_pqi.py`; manifesto em `pqi/manifesto_pqi.json`. CLI 3.8.6, `pitzer.dat` (md5 `0cb9cd2a…`), 50 °C, 150 atm, NaCl 2,5568 mol/kgw. Blocos:

- (i) volumes de referência de 1 kgw de salmoura sem CO2 (v_b0) e saturada em CO2 (`EQUILIBRIUM_PHASES CO2(g) 2.176091 50`, v_bCO2);
- (ii) teto de célula fechada: 1 L de rocha com φ0 = 0,30 e fração de salmoura S_w,ef ∈ {0,558; 0,60; 0,66; 0,70; 1,0} do volume poroso. A massa de água é φ0·S_w,ef/v_b (v_b em L/kgw, de `V01_ancoras/resultados/ancoras.json`: v_b0 = 1,059640, v_bCO2 = 1,088264), com e sem CO2. A célula é levada à secura por `REACTION H2O` com quantidades cumulativas (21 passos, o último deixa 1·10⁻⁵ da água inicial) e `EQUILIBRIUM_PHASES Halite 0 0`; a halita final é `EQUI("Halite")`;
- (iii) o mesmo caminho em 1 kgw prolongado até 1·10⁻⁶ da água inicial, para mostrar a convergência da halita para n0.

Execução: `roda_phreeqc.py` (`vcomum.run_pqi`; saída em `resultados/phreeqc_v10_teto_50C.json/.csv` e `resultados/saida_phreeqc/`). O único aviso do CLI é o de que a linha `DATABASE` prevalece sobre o argumento de linha de comando (esperado). A massa molar da água que o PHREEQC usa é 18,016 g/mol (conferida contra `TOT("water")`); com 18,0153 a remoção cumulativa passava da água disponível e o CLI não convergia.

Resultados (`resultados/phreeqc_teto.csv`, `phreeqc_convergencia_halita.csv`):

| S_w,ef | S_s,max sem CO2 | S_s,max com CO2 |
|---:|---:|---:|
| 0,558 | 0,010903 | 0,010616 |
| 0,60 | 0,011724 | 0,011416 |
| 0,66 | 0,012896 | 0,012557 |
| 0,70 | 0,013678 | 0,013318 |
| 1,0 | 0,019540 | 0,019026 |

(S_s,max = volume de halita por volume total de rocha.) A halita final difere de n0 = m0·kgw por −2,47·10⁻⁵ (sem CO2) e −2,42·10⁻⁵ (com CO2), que é o NaCl que resta dissolvido na água residual (2,5 vezes a fração de água restante); em 1·10⁻⁶ da água a diferença é −2,4·10⁻⁶. A diluição v_b0/v_bCO2 vale 0,973698.

## 3. Lado saltfines

Todas as rodadas partem de `resultados_v3/v3_params.json` (Params do caso base v3) com o conjunto de `V01_ancoras/resultados/conjuntos.json` (S0, S1, S1g) e as sobrescritas abaixo. `roda_saltfines.py` (cabeçalho com todas as sobrescritas) e `lanca.py` (lançador com linha de comando própria, para que um `pkill` por nome de script de outro teste não encerre as rodadas) gravam `resultados/saltfines/<tag>.npz|json`. As séries f, g1, g2 foram acrescentadas na r1 por `roda_tudo.sh` (que pula rodadas prontas); as rodadas de 4000 células e de dx = l_cry/20 foram acrescentadas na r2 por `roda_r2.sh` e `roda_r2b.sh`.

| Série | Rodadas | Params alterados além do conjunto |
|---|---|---|
| (a) malha | S0, S1, S1g × 500/1000/2000 células (S0 também 125, da rodada de teste; 4000 células acrescentadas na r2) até PVI 0,30, amostras a cada 0,02 PVI | `mesh_cells = N`, `dt_max = 20/N` (protocolo de `m4_confere_conv_study.py`) |
| (b) protocolo do v3 | S0, S1, S1g, 800 células até PVI 0,35 (17 amostras de 0,02 PVI e o PVI 0,35 final, como o histórico armazenado) | nenhum (`dt_max = 0,02`) |
| (c) atraso cinético | S0 e S1, domínio truncado L = 6, τ_salt ∈ {0,2; 0,1; 0,05; 0,025} com dx = l_cry/5 (45, 90, 180, 360 células) e τ = 0,05 com dx = l_cry/10 (360 células) e dx = l_cry/20 (720 células, r2); t = 9 (amostras a cada 0,6) | `domain_length = 6`, `tau_salt = τ`, `tau_strand = 0,25 τ`, `mesh_cells = 6/dx` com l_cry = uτ/φ0, `dt_max = dx/5`, `dt_init = min(0,005, dt_max)` |
| (d) célula 0 | S0 × 400/800/1600 e S1, S1g × 800 células até PVI 0,10, registro passo a passo de Y, A, Sa, S_l, φ, ψ_l, ψ_salt das células 0 a 10 | nenhum (`dt_max = 0,02`) |
| (e) célula 0 isolada (acréscimo, ver desvio 5) | S0 e S1, `mesh_cells = 2`, `domain_length = 2dx`, dx de 0,5 a 0,015625, dt fixo de 0,02 a 0,00125; mais a conferência de autonomia | `dt_init = dt_max = dt` (`fixed_dt_params`) |
| (f) controle r1, φ constante | S0, S1, S1g × 500/1000/2000 células (4000 na r2) até PVI 0,30, S2 × 500 | como (a) com `c_e = 0` e `sigma_ai = 0` (sem dissolução mineral nem finos: φ = φ0 à frente da frente seca) |
| (g1), (g2) controles r1 | S0 e S1 × 500/1000 (r1) e 2000/4000 (r4, `roda_r4.sh`) | como (a) com só `c_e = 0` (g1, finos ativos) ou só `sigma_ai = 0` (g2, dissolução mineral ativa) |
| truncamento | τ = 0,2, dx = l_cry/5, L = 6 contra L = 12 | como (c) |

A revisão r3 não rodou o saltfines: todas as métricas novas partem dos `npz` e `json` gravados (rodadas das séries a, f, g1 e g2). A revisão r4 rodou só os controles g1 e g2 em 2000 e 4000 células, S0 e S1 (8 rodadas, `roda_r4.sh`, no máximo 2 processos Firedrake; 0 cortes em g2 e 3 a 4 cortes em g1; `resultados/saltfines/roda_r4.log`), para que a decomposição da deriva do estado à frente (seção 6.1) deixasse de depender de 500 e 1000 células. Sem patch P1 nem P2 e sem alteração de Params além das sobrescritas de g1 e g2 da r1.

**Patches de tempo de execução: nenhum P1 e nenhum P2.** Estado inicial e entrada são os padrões (C = 1 na entrada, Y = ω0 e C = 0 iniciais), `build_model(p)` sem argumentos extras. Na série (d) o método `step` da instância é envolvido por uma função que lê o estado depois de cada passo (receita da seção 3.d de M1); isso não altera o modelo. Nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi editado. As rodadas das séries (a)–(f) (incluindo as de 4000 células e a de l/20 da r2) e do truncamento tiveram `n_cuts = 0`; as oito rodadas do controle g1 (500 a 4000 células) tiveram 2 a 4 cortes cada, 24 no total (registrado em `n_cuts_controles_g`; são diagnóstico, fora dos critérios). A série (e) foi rerodada na r1 para gravar φ e o inventário da célula 0; o Sa(0) coincide com o da primeira execução com diferença 0 nas 50 combinações. Os controles f, g1, g2 usam só sobrescritas de `Params` (sem P1 nem P2).

## 4. Mapeamento e definições

Notação: u = 1, φ0 = 0,30, s_wr = 0,558, V_hal = 26,99436 cm³/mol (valor do pacote e de `ancoras.json`; as convenções globais da matriz citam 26,9935, diferença relativa de 3·10⁻⁵, sem efeito nos resultados), c_g de cada conjunto (S0 0,16; S1 0,026302; S1g 0,048649), ω0 (S0 0,13; S1 e S1g 0,065134).

- **Frente seca.** x_dry é o cruzamento linear de S_l = 0,30; i_dry é a primeira célula com S_l ≥ 0,30. v_dry é a inclinação do ajuste linear de x_dry(t) nas amostras com t ≥ 3 (PVI ≥ 0,10) até o instante analisado.
- **Estado à frente.** Primário: primeira célula a partir de i_dry com S_l > 0,6. Alternativo (regra de M4): célula i_dry + 4. Lidos na célula: Y (campo do modelo, nas rodadas novas; Y = ω·S_l no VTU armazenado), A, Sa, φ, ψ_l = (1 − f)/S_l.
- **RH do sal.** Sa_prev = T_a − F_a/v_dry, T_a = φ_a(Y_a + A_a) + Sa_a, F_a = u ψ_l,a (Y_a + A_a). Atrás da frente Y = A = 0 e só Sa se acumula; a conservação do inventário φ(Y + A) + Sa através de uma descontinuidade que anda com v_dry dá v_dry(T_b − T_a) = −F_a, logo T_b = T_a − F_a/v_dry. Forma simplificada da matriz: Sa ≈ φ0 Y_a[1 − u(1 − f_a)/(φ0 S_l,a v_dry)].
- **Patamar.** Mediana de Sa nas células com 1 ≤ x ≤ x_dry − 1 (definição de M4, a da série de malha armazenada); a média na mesma janela está em `tabela_a.csv` (`plateau_media`).
- **Termo de fluxo da RH (r2).** F_a/(v_dry T_a) é o termo de fluxo relativo ao inventário do estado à frente. A fração recuperada é (T_a − patamar)/(F_a/v_dry): vale 1 se a RH completa vale e 0 se o patamar é igual a T_a; com o estado do instante FINAL ela mistura a lei com a deriva temporal do estado à frente (seção 6.1, r3), e o teste da lei é o do instante de passagem. dk = k − i_dry é a célula escolhida à frente; as grandezas são calculadas para dk de 0 a 12 em `tabela_rh_dk.csv` (rodadas a, f e os controles g).
- **RH no instante de passagem (r3).** O patamar em x foi depositado quando a frente passou por x. Para cada amostra n com t_n ≥ 3 e 1 ≤ x_dry(t_n) ≤ x_dry(final) − 1 (janela do patamar), o depósito é a média do Sa final em x_dry(t_n) ± 0,25 e a previsão é T_a(t_n) − F_a(t_n)/v_n, com o estado em dk ≥ 2 células à frente de i_dry(t_n) e v_n a diferença central de x_dry(t). Registram-se law_ratio(t) = média de depósito/previsão, a fração recuperada média (T_a − depósito)/(F_a/v_n), F_a/(v T_a) e depósito/T_a nos instantes de passagem, a variante pontual em x, a deriva de T_a(dk = 4) entre a primeira amostra da janela (t = 3) e o instante final, e a deriva de Sa_prev (média dos Sa_prev de passagem dividida pelo Sa_prev final, menos 1). Implementação: `rh_historia` em `compara.py`.
- **law_ratio** = patamar/Sa_prev (com o estado à frente do instante final, salvo indicação contrária). **Diluição:** ω_a = Y_a/S_l,a. A forma fechada do saltfines vem das relações de Rankine-Hugoniot de C e Y através do choque de gás (M1, seções 1 e 1.1), com φ e q = 1 constantes e estado à frente ω = ω0, C = 0: ω_2f/ω0 = (1 − c_w − c_g)/(1 − c_w). Na região bifásica ω é então apenas advectado, sem mudar. Valores: 0,826087 (S0), 0,971410 (S1), 0,947120 (S1g). Erro = ω_a/ω0 − (1 − c_w − c_g)/(1 − c_w). A referência da matriz, 1 − c_g (0,84; 0,973698; 0,951351), é guardada em `erro_diluicao_matriz` e não é a forma fechada do modelo (seção 9, item 12). A contraparte física ω_a/ω0 − 0,9737 (PHREEQC, inchamento da salmoura) foi mantida. Com φ variável, a forma aproximada da seção 6.2 (r2) é registrada à parte (`erro_diluicao_H3_N*`), sem critério.
- **Teto fechado** = φ0 s_wr ω0 (1 − c_g) (S0 0,018280; S1 0,010617; S1g 0,010373). **fração_teto** = patamar/teto; em mol/kgw de salmoura inicial, n = Sa·v_b0/(φ0 V_hal) com v_b0 sem CO2; fração de salmoura equivalente S_w = patamar/[φ0 ω0 (1 − c_g)], que para S1 é diretamente comparável a S_w,ef do PHREEQC porque ω0(1 − c_g) = m0 V_hal/v_bCO2 (0,063421).
- **Célula 0.** Reator autônomo para o sal (Y de entrada nulo). Inventário I = φ(Y + A) + Sa, exportado por passo = u dt (ψ_l Y + ψ_salt A)/dx (fluxo de saída da célula 0 com o estado novo, regra do Model); I(t) − I0 + Σ exportado = 0 é o balanço de sal da célula, com I0 = φ0 ω0.
- **Zona de atraso.** Largura = x_fim − x_95: x_fim é a face direita da última célula contígua com S_l ≤ 10⁻⁹ e x_95 é onde Sa, vindo da entrada, cai abaixo de 0,95 do patamar. Escala prevista pela cinética (deduzida aqui): numa célula seca S_l = 0, Ψ = φY e cry = φY/τ, logo Y = Y0 e^(−t/τ); A cresce de Y/τ e é retido com τ_strand (θ_dry = 1), o que dá Sa/patamar(t) = 1 − [τ e^(−t/τ) − τ_s e^(−t/τ_s)]/(τ − τ_s). Com τ_s = τ/4 o instante de 95 % é t95 = 3,283 τ, e a célula passa a frente com velocidade v_dry: largura prevista = v_dry · 3,283 · τ. O comprimento l_cry = uτ/φ0 da matriz usa a velocidade intersticial da salmoura, que não é a escala da zona seca (Y é imóvel em células com S_l = 0).

## 5. Como reproduzir

```bash
export OMP_NUM_THREADS=1
PY=/home/labmec/Documentos/venv-firedrake/bin/python
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V10_deposito_sal
python3 gera_pqi.py
$PY roda_phreeqc.py
nohup setsid bash roda_tudo.sh > resultados/saltfines/roda_tudo.log 2>&1 &     # 2 processos por vez; ~65 min de relógio com a máquina carregada, mais ~35 min dos controles f, g1, g2 (r1)
nohup setsid bash roda_r2.sh  > resultados/saltfines/roda_r2.log  2>&1 &       # r2: 4000 células, séries a e f (~25 min por rodada, 2 por vez)
nohup setsid bash roda_r2b.sh > resultados/saltfines/roda_r2b.log 2>&1 &       # r2: τ = 0,05 com dx = l_cry/20 (espera roda_r2.sh terminar; ~7 min por rodada)
$PY compara.py                                                                 # métricas, veredito.json, veredito.md, figuras/
```

Rodadas isoladas: `$PY lanca.py a S1 2000`, `$PY lanca.py c S0 0.05 10`, `$PY lanca.py d S0 1600`, `$PY lanca.py e S0`, `$PY lanca.py f S1 1000`, `$PY lanca.py a S1 4000`, `$PY lanca.py c S0 0.05 20`, `$PY lanca.py g1 S1 1000`, `$PY lanca.py g2 S1 1000`, `$PY lanca.py g2 S0 4000` (r4; lote em `roda_r4.sh`), `$PY lanca.py f S2 500`, `$PY lanca.py trunc` (argumentos em `roda_saltfines.py`). Uma rodada com `npz` e `json` já gravados é pulada; apague `resultados/saltfines/<tag>.*` para repeti-la.

## 6. Resultados

### 6.1 Lei de RH do sal (figuras 1, 2, 3 e 11)

Patamares em PVI 0,30 (mediana em 1 ≤ x ≤ x_dry − 1; `tabela_a.csv`). A coluna de 4000 células é da revisão r2 (registrada; os critérios da matriz usam 1000 e 2000):

| Células | S0 | S1 | S1g |
|---:|---:|---:|---:|
| 125 | 0,021588 | – | – |
| 500 | 0,021202 | 0,012325 | 0,012036 |
| 1000 | 0,021158 | 0,012303 | 0,012018 |
| 2000 | 0,021159 | 0,012294 | 0,012010 |
| 4000 | 0,021143 | 0,012296 | 0,012014 |

A série S0 reproduz a série armazenada de `v3_confere_conv_study_N*.json` com diferença nula em 125, 500, 1000 e 2000 células, e a rodada (b) de S0 reproduz os VTU de `resultados_v3` com diferença 0,0 em Sa, S_l, S_g, A e φ (`reproducao_plato_S0_armazenado`, `reproducao_VTU_v3_S0_800`). O patamar converge a 0,1 % entre 1000 e 2000 células nos três conjuntos (6,6·10⁻⁵ em S0, −7,1·10⁻⁴ em S1, −6,2·10⁻⁴ em S1g). De 2000 para 4000 células (r2, registrado) ele muda −8,0·10⁻⁴ (S0), +2,0·10⁻⁴ (S1) e +2,8·10⁻⁴ (S1g), também dentro de 0,1 %. Em S1 e S1g a sequência 500, 1000, 2000, 4000 não é monotônica: o limite de Richardson calculado com (500, 1000, 2000) (S1 0,0122882 com ordem 1,34; S1g 0,0120051 com ordem 1,27) fica abaixo do valor de 4000 células (0,012296; 0,012014), isto é, o refino adicional não o confirmou, e a ordem observada com (1000, 2000, 4000) é indefinida nos três conjuntos (`ordem_plato_1000_2000_4000`). Só a convergência a 0,1 % é uma conclusão robusta; a ordem e o limite de Richardson não o são. Em S0 a sequência 125–2000 também não é monotônica (0,021588; 0,021202; 0,021158; 0,021159); a série armazenada tem ainda 250 células (0,021284, não rerodada), com a qual a sequência 125–1000 é monotônica e só o nível de 2000 células sobe (1,4·10⁻⁶), de modo que a conclusão "ordem indefinida" vale também com ela.

**law_ratio** = patamar/Sa_prev, com Sa_prev = T_a − F_a/v_dry. Estado à frente primário = primeira célula com S_l > 0,6 a partir de i_dry (índice i_dry + dk, com dk = 0 ou 1, que muda de rodada para rodada); regra de M4 = dk = 4. "Controle f" é a série de φ constante (c_e = 0, sigma_ai = 0), em que φ_a = φ0 exatamente (`tabela_f.csv`). Todos os valores vêm de `tabela_a.csv`, `tabela_f.csv` e `tabela_rh_dk.csv`:

| Conjunto | Rodada | estado | 500 | 1000 | 2000 | 4000 |
|---|---|---|---:|---:|---:|---:|
| S0 | completa | primário | 1,0157 | 1,0161 | 1,0188 | 1,0184 |
| S0 | completa | dk = 4 (M4) | 1,0196 | 1,0153 | 1,0141 | 1,0137 |
| S0 | controle f | primário | 1,0168 | 1,0118 | 1,0090 | 1,0079 |
| S0 | controle f | dk = 4 | 1,0076 | 1,0043 | 1,0026 | 1,0019 |
| S1 | completa | primário | 1,0194 | 1,0126 | 1,0161 | 1,0156 |
| S1 | completa | dk = 4 (M4) | 1,0139 | 1,0087 | 1,0065 | 1,0059 |
| S1 | controle f | primário | 1,0204 | 1,0151 | 1,0148 | 1,0131 |
| S1 | controle f | dk = 4 | 1,0083 | 1,0043 | 1,0026 | 1,0016 |
| S1g | completa | primário | 1,0161 | 1,0128 | 1,0155 | 1,0139 |
| S1g | completa | dk = 4 (M4) | 1,0143 | 1,0097 | 1,0075 | 1,0070 |
| S1g | controle f | primário | 1,0151 | 1,0134 | 1,0113 | 1,0150 |
| S1g | controle f | dk = 4 | 1,0086 | 1,0047 | 1,0028 | 1,0018 |

Os seis valores primários da rodada completa em 1000 e 2000 células estão na faixa [0,98; 1,02], com margem de 0,001 a 0,007, e os de 4000 células também (1,0184; 1,0156; 1,0139). A definição literal da matriz para o patamar (média das células secas a partir da 3.ª até o início da zona de atraso) dá 1,0119 a 1,0159 nas rodadas completas (a média na janela adotada está em `law_ratio_media`, `tabela_a.csv`). A conclusão da aprovação não depende da escolha do patamar.

**O que o critério confirma e o que não confirma (r2, mantido na r3).** A RH do sal é Sa_prev = T_a − F_a/v_dry. O que a distingue de "o patamar é o inventário T_a do estado à frente" é o termo de fluxo F_a/v_dry. No estado primário do instante final esse termo vale F_a/(v_dry T_a) = 1,30; 1,00; 0,95 % (S0), 1,63; 1,17; 1,17 % (S1) e 1,63; 1,20; 1,26 % (S1g) em 1000, 2000 e 4000 células (`rh_fluxo_sobre_Ta_primario_N*`; no controle f 1,5 a 2,2 %). É menor que a tolerância de 2 % do critério. A faixa [0,98; 1,02] confirma, portanto, que o patamar é igual a T_a dentro de 2 %, e não o termo de fluxo; a frase "o critério não pode testar o termo de fluxo" vale só para essa comparação com o estado primário final, e o termo é testado no instante de passagem da frente (adiante). O teto de célula fechada fica excluído, porque o patamar é 15,7 % maior que ele (fração do teto 1,157, adiante). Em 500 células o estado primário de S0 é dk = 0 e o termo vale só 0,24 % de T_a (`tabela_a.csv`), o que reforça que o estado primário é instável entre malhas.

**Comparação com o estado do instante final: mistura a lei com a deriva temporal do estado à frente (correção da r3).** A fração recuperada, (T_a − patamar)/(F_a/v_dry), vale 1 se a RH completa vale e 0 se o patamar é T_a. Calculada com o estado à frente do instante final (t = 9), em dk = 4 e dk = 8 (o termo vale 1,3 a 4,8 % de T_a; `tabela_rh_dk.csv`, figura 11):

| Conjunto | Rodada | F_a/(v_dry T_a), dk = 4 (1000; 2000; 4000) | recuperada, dk = 4 (500; 1000; 2000; 4000) | recuperada, dk = 8 (1000; 2000; 4000) | patamar/T_a, primário (1000; 2000; 4000) |
|---|---|---|---|---|---|
| S0 | completa | 2,09; 1,55; 1,32 % | +0,38; +0,28; +0,11; −0,03 | +0,41; +0,24; +0,07 | 1,0029; 1,0086; 1,0088 |
| S0 | controle f | 3,80; 3,58; 3,45 % | 0,82; 0,89; 0,93; 0,95 | 0,92; 0,95; 0,97 | 0,9904; 0,9868; 0,9858 |
| S1 | completa | 2,78; 2,35; 2,09 % | 0,65; 0,70; 0,73; 0,72 | 0,71; 0,74; 0,73 | 0,9962; 1,0042; 1,0038 |
| S1 | controle f | 3,96; 3,62; 3,48 % | 0,82; 0,90; 0,93; 0,95 | 0,91; 0,95; 0,97 | 0,9974; 0,9986; 0,9965 |
| S1g | completa | 2,70; 2,26; 1,99 % | 0,61; 0,65; 0,67; 0,65 | 0,67; 0,69; 0,66 | 0,9963; 1,0033; 1,0012 |
| S1g | controle f | 3,74; 3,49; 3,45 % | 0,81; 0,88; 0,92; 0,95 | 0,91; 0,95; 0,97 | 0,9940; 0,9920; 0,9997 |

Esses valores não testam a lei. O patamar em x foi depositado quando a frente passou por x, entre t = 3 e t ≈ 7 na janela do patamar, e a RH é uma relação local no tempo: o sal depositado em x depende de T_a e F_a do instante em que a frente passou por x. Se o estado à frente muda no tempo, a comparação com o estado de t = 9 mistura a lei com essa deriva. A leitura da r2, de que a RH completa só se verifica com φ constante e de que na rodada completa "o termo de fluxo não é recuperado em S0" e "cerca de 70 % em S1 e S1g", está retirada; assim também a de um "resíduo convergido que só existe com φ variável" como falha da lei, e a observação de que o depósito teria "mais sal por volume total que o estado à frente" (patamar/T_a = 1,009 na célula primária final).

**RH do sal no instante de passagem da frente (r3; `rh_historia` em `compara.py`, `tabela_rh_historia.csv`, `rh_historia_amostras.csv`, figura 12).** Para cada amostra n com t_n ≥ 3 e 1 ≤ x_dry(t_n) ≤ x_dry(final) − 1 (a janela do patamar; 7 amostras, 6 em `f_S1_N4000`), o depósito é a média do Sa FINAL em [x_dry(t_n) − 0,25; x_dry(t_n) + 0,25] (o Sa só se completa depois da zona de atraso: em `a_S0_N2000` e `a_S1_N2000` a média lida duas amostras depois ainda difere cerca de 1 % do valor final, três amostras depois 6·10⁻⁴ e quatro depois 5·10⁻⁵) e a previsão é T_a(t_n) − F_a(t_n)/v_n, com o estado em dk células à frente de i_dry(t_n) e v_n a diferença central de x_dry(t). A tabela dá a média sobre as amostras (dk = 2 e dk = 8 estão em `tabela_rh_historia.csv`):

| Conjunto | Rodada | law_ratio(t), dk = 4 (500; 1000; 2000; 4000) | fração recuperada, dk = 4 (500; 1000; 2000; 4000) | dk = 8 (4000) | F_a/(v T_a) em dk = 4, passagem → final (4000) | deriva de T_a (dk = 4), t = 3 → 9 (500; 1000; 2000; 4000) |
|---|---|---|---|---|---|---|
| S0 | completa | 1,0123; 1,0048; 1,0023; 1,0011 | 0,74; 0,85; 0,91; 0,95 | 0,92 | 2,3 % → 1,3 % | −3,7; −3,1; −2,9; −2,8 % |
| S0 | controle f | 1,0092; 1,0043; 1,0023; 1,0015 | 0,84; 0,90; 0,94; 0,96 | 0,98 | 3,6 % → 3,5 % | −1,8; −0,9; −0,7; −0,3 % |
| S1 | completa | 1,0132; 1,0053; 1,0021; 1,0012 | 0,77; 0,87; 0,93; 0,96 | 0,96 | 2,9 % → 2,1 % | −2,6; −2,3; −1,7; −1,7 % |
| S1 | controle f | 1,0114; 1,0047; 1,0023; 1,0016 | 0,82; 0,90; 0,94; 0,96 | 0,98 | 3,6 % → 3,5 % | −1,8; −0,9; −0,7; −0,2 % |
| S1g | completa | 1,0126; 1,0051; 1,0023; 1,0011 | 0,77; 0,87; 0,93; 0,96 | 0,95 | 2,8 % → 2,0 % | −2,7; −2,3; −1,9; −1,8 % |
| S1g | controle f | 1,0115; 1,0047; 1,0023; 1,0016 | 0,82; 0,90; 0,94; 0,96 | 0,97 | 3,6 % → 3,5 % | −1,9; −1,5; −0,7; −0,2 % |

Leitura:

- **A RH com o termo de fluxo vale na rodada completa, nos três conjuntos, como no controle f.** No instante da deposição law_ratio em dk = 4 cai à 1.ª ordem para 1: 1,0011; 1,0012; 1,0011 em 4000 células (controle f 1,0015; 1,0016; 1,0016), com ordem observada (1000, 2000, 4000) de 1,09; 1,74 e 1,34 e limites de Richardson de 1,0000; 1,0008 e 1,0004 (`R["rh_historia"]` em `metricas.json`). A fração recuperada converge para 1 com o refino (0,95; 0,96; 0,96 em 4000 células, dk = 4; em dk = 8 0,92; 0,96; 0,95), com os mesmos valores do controle f (0,96; 0,96; 0,96 em dk = 4; 0,98; 0,98; 0,97 em dk = 8); em S0, dk = 8, ela é de 0,92 contra 0,98 no controle f e cresce mais devagar com o refino (0,78; 0,86; 0,92 de 1000 a 4000 células, contra 0,90; 0,96; 0,98), de modo que a convergência da fração recuperada em S0 com dk = 8 é mais lenta (item em aberto da seção 11). O termo de fluxo F_a/(v T_a) vale, em média sobre as amostras e em dk = 4, 2,3 a 2,9 % de T_a na rodada completa (por amostra, 1,7 a 3,4 % em 4000 células) e 3,6 % no controle f (3,4 a 3,8 % por amostra), calculado de `rh_historia_amostras.csv`; o teste o enxerga (depósito/T_a = 0,978; 0,972; 0,973 na rodada completa, e não 1). Em 4000 células ainda faltam 4 a 5 % do termo, isto é, 0,1 % de T_a, da ordem do erro O(dx) residual. A variante pontual em x (mediana de Sa_final(x)/previsão interpolada no instante de passagem de x) dá 1,0012; 1,0013; 1,0012 em 4000 células e coincide com a média por amostras a 10⁻⁴. Nenhum critério de aprovação foi criado para este teste (a matriz não define tolerância; desvio 21); os valores são registrados.
- **O "paradoxo" da r2 desaparece.** No instante da deposição o depósito é menor que T_a, e não maior: em S0 com 4000 células e t = 3,6 o depósito é 0,021165 e T_a(dk = 4) é 0,021743 (`rh_historia_amostras.csv`; a auditoria r3 cita 0,021744 com outra célula de leitura).
- **A deriva do estado à frente (redação corrigida na r4).** T_a(dk = 4) cai de t = 3 a t = 9 em 2,8 % (S0), 1,7 % (S1) e 1,8 % (S1g) em 4000 células na rodada completa (S0: 3,7; 3,1; 2,9; 2,8 % de 500 a 4000 células, convergida), contra 0,3; 0,2; 0,2 % no controle f em 4000 células (no controle f a deriva também cai com o refino: S0 1,8; 0,9; 0,7; 0,3 %, isto é, é em parte erro de discretização). Como Sa_a = A_a = 0 à frente, T_a = φ_a S_l,a ω_a e a deriva se decompõe nesses três fatores. Em S0 com 4000 células, entre t = 3 e t = 9: S_l,a −3,0 %, φ_a +1,1 %, ω_a −0,9 % (Y_a −3,8 % e ψ_l,a −53 %); no controle f S_l,a e Y_a caem 0,3 % e ψ_l,a 7 %. **Em 4000 células a queda de T_a está, portanto, sobretudo em S_l,a, e o mecanismo dessa queda não foi isolado.** As versões r3 diziam que ela "muda quando φ muda" e que "domina a dissolução mineral"; os controles g1 (só finos) e g2 (só dissolução), rodados agora também em 2000 e 4000 células (r4; `tabela_rh_historia.csv`, linhas `deriva_dk4`; `tabela_deriva_aditividade.csv`; figura 13), não sustentam essas frases:

| Conjunto | Células | Rodada | T_a | φ_a | S_l,a | ω_a |
|---|---:|---|---:|---:|---:|---:|
| S0 | 1000 | controle f (φ constante) | −0,90 % | 0,00 % | −0,90 % | 0,00 % |
| S0 | 1000 | g1 (só finos) | −0,80 % | −3,96 % | −4,86 % | +8,56 % |
| S0 | 1000 | g2 (só dissolução) | −2,09 % | +1,59 % | −1,06 % | −2,59 % |
| S0 | 1000 | completa | −3,06 % | +1,99 % | −2,55 % | −2,46 % |
| S0 | 4000 | controle f (φ constante) | −0,33 % | 0,00 % | −0,33 % | 0,00 % |
| S0 | 4000 | g1 (só finos) | −0,22 % | −4,92 % | −5,16 % | +10,65 % |
| S0 | 4000 | g2 (só dissolução) | −1,67 % | +1,59 % | −0,65 % | −2,57 % |
| S0 | 4000 | completa | −2,77 % | +1,12 % | −2,99 % | −0,87 % |
| S1 | 1000 | controle f (φ constante) | −0,90 % | 0,00 % | −0,90 % | 0,00 % |
| S1 | 1000 | g1 (só finos) | −0,68 % | −4,27 % | −3,46 % | +7,47 % |
| S1 | 1000 | g2 (só dissolução) | −2,04 % | +1,56 % | −1,41 % | −2,17 % |
| S1 | 1000 | completa | −2,35 % | +1,51 % | −2,27 % | −1,56 % |
| S1 | 4000 | controle f (φ constante) | −0,21 % | 0,00 % | −0,21 % | 0,00 % |
| S1 | 4000 | g1 (só finos) | −0,16 % | −5,30 % | −3,51 % | +9,26 % |
| S1 | 4000 | g2 (só dissolução) | −0,95 % | +1,57 % | −0,33 % | −2,15 % |
| S1 | 4000 | completa | −1,68 % | +0,80 % | −1,93 % | −0,53 % |

  Os dados mostram quatro coisas (auditoria r4, seção 4, conferida aqui com código próprio de `compara.py` e estendida a 4000 células):

  1. **Em g2 a deriva de T_a passa por ω_a, e não por S_l,a.** Em 4000 células S_l,a cai −0,65 % (S0) e −0,33 % (S1), perto do controle f (−0,33 % e −0,21 %), e ω_a cai −2,6 % e −2,2 % com φ_a +1,6 %; a deriva total é −1,7 % e −0,95 %. O mesmo vale em 1000 células (S0: S_l,a −1,06 % contra −0,90 % no controle f; ω_a −2,59 %). O único controle em que S_l,a cai muito é g1 (−5,2 % e −3,5 % em 4000 células), e ali a queda é compensada por ω_a +10,7 % e +9,3 %, de modo que T_a cai só 0,2 %, como no controle f.
  2. **Nenhum controle isolado reproduz a rodada completa.** A queda de S_l,a da rodada completa (−3,0 % em S0 e −1,9 % em S1, 4000 células) fica entre a de g2 e a de g1, e o ω_a da rodada completa (−0,9 % e −0,5 %) cai bem menos que o de g2. Os efeitos sobre a deriva de T_a, medidos contra o controle f, não são aditivos (pontos percentuais de T_a; interação = (completa − f) − (g1 − f) − (g2 − f)):

| Conjunto | Células | g1 − f | g2 − f | completa − f | interação | interação / (completa − f) |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 500 | +0,65 | −0,97 | −1,84 | −1,51 | 82 % |
| S0 | 1000 | +0,10 | −1,19 | −2,16 | −1,07 | 49 % |
| S0 | 2000 | +0,28 | −1,09 | −2,18 | −1,37 | 63 % |
| S0 | 4000 | +0,11 | −1,34 | −2,44 | −1,21 | 50 % |
| S1 | 500 | +0,71 | −1,01 | −0,71 | −0,41 | 57 % |
| S1 | 1000 | +0,22 | −1,13 | −1,44 | −0,53 | 37 % |
| S1 | 2000 | +0,45 | −0,71 | −0,94 | −0,67 | 72 % |
| S1 | 4000 | +0,05 | −0,74 | −1,47 | −0,78 | 53 % |

     A interação vale de 37 a 82 % do efeito da rodada completa sobre o controle f (50 % em S0 e 53 % em S1 em 4000 células), e não é "contribuição menor dos finos" nem se reduz com o refino de modo claro (S0: −1,51; −1,07; −1,37; −1,21 pp; S1: −0,41; −0,53; −0,67; −0,78 pp).
  3. **A composição da deriva muda com a malha.** Na rodada completa de S0, ω_a vai de −3,1 % (500 células) a −0,9 % (4000), φ_a de +2,4 a +1,1 % e S_l,a fica em −2,5 a −3,0 %; em g1, ω_a sobe de +6,8 a +10,7 %; a deriva total de g2 cai de −2,8 a −1,7 % (S0), como a do controle f (−1,8 a −0,3 %). A atribuição feita em 1000 células não pode ser lida em 4000.
  4. **O que se pode afirmar.** Dos efeitos isolados sobre o controle f, o da dissolução é o maior em todas as malhas (−0,97 a −1,34 pp em S0, −0,71 a −1,13 pp em S1), contra +0,10 a +0,65 pp (S0) e +0,05 a +0,71 pp (S1) dos finos; "domina a dissolução" vale só nesse sentido, para o inventário total dos controles isolados, e não descreve a rodada completa, onde metade do efeito é interação. A deriva não está ligada, pelos dados, a c_e nem ao fator 1/γ do autor (desvio 23). A pergunta "qual combinação de finos e dissolução baixa S_l,a na frente" ficou aberta (seção 11).
- **A deriva do estado à frente é a origem do excesso de law_ratio da rodada completa fora da camada da frente seca.** A tabela compara o excesso do law_ratio do estado final (dk = 4) sobre o do instante de passagem com a deriva de Sa_prev = T_a − F_a/v_dry, definida como a média dos Sa_prev dos instantes de deposição dividida pelo Sa_prev final menos 1:

| Conjunto | Rodada | N | law_ratio final / law_ratio(t) − 1 | deriva de Sa_prev | deriva de T_a sozinha | F_a/(v T_a), passagem → final |
|---|---|---:|---:|---:|---:|---|
| S0 | completa | 2000 | 1,18 % | 1,16 % | 2,21 % | 2,55 % → 1,55 % |
| S0 | completa | 4000 | 1,26 % | 1,27 % | 2,26 % | 2,27 % → 1,32 % |
| S0 | controle f | 2000 | 0,04 % | 0,04 % | 0,35 % | 3,88 % → 3,58 % |
| S0 | controle f | 4000 | 0,03 % | 0,03 % | 0,23 % | 3,64 % → 3,45 % |
| S1 | completa | 2000 | 0,44 % | 0,43 % | 1,31 % | 3,19 % → 2,35 % |
| S1 | completa | 4000 | 0,48 % | 0,46 % | 1,29 % | 2,90 % → 2,09 % |
| S1 | controle f | 2000 | 0,02 % | 0,03 % | 0,38 % | 3,96 % → 3,62 % |
| S1 | controle f | 4000 | 0,00 % | 0,01 % | 0,10 % | 3,56 % → 3,48 % |
| S1g | completa | 2000 | 0,53 % | 0,52 % | 1,41 % | 3,11 % → 2,26 % |
| S1g | completa | 4000 | 0,59 % | 0,57 % | 1,42 % | 2,81 % → 1,99 % |
| S1g | controle f | 2000 | 0,06 % | 0,06 % | 0,45 % | 3,86 % → 3,49 % |
| S1g | controle f | 4000 | 0,01 % | 0,01 % | 0,13 % | 3,56 % → 3,45 % |

  O excesso observado e a deriva de Sa_prev fecham a conta a 0,02 ponto percentual em 2000 e 4000 células nos três conjuntos (1,26 contra 1,27 %; 0,48 contra 0,46 %; 0,59 contra 0,57 % em 4000), e valem 0,00 a 0,06 % no controle f. Ressalva da auditoria r4 (aceita): essa coincidência é quase uma identidade algébrica, e não uma confirmação física independente. Com o depósito uniforme (d_n = patamar), law_ratio final/law_ratio(t) = [patamar/média(d_n/Sa_prev,n)]/Sa_prev,final reduz-se à média harmônica dos Sa_prev de passagem dividida por Sa_prev,final, que é a deriva de Sa_prev (a auditoria a recalculou e achou a coincidência a 0,001 ponto em todas as rodadas, `resultados/auditoria_r4/recalc_r4.txt`, coluna `harm`; a dispersão do depósito entre as amostras é 0,03 a 0,15 %). Por isso escrevo "a decomposição fecha", e não "verifica": a evidência de que a lei vale é law_ratio(t) ≈ 1,001, não a coincidência. Uma ressalva em relação à formulação da auditoria r3: a deriva que explica o excesso é a de Sa_prev, e não a de T_a sozinha. A média de T_a nos instantes de deposição supera T_a final em 2,3 % (S0), 1,3 % (S1) e 1,4 % (S1g) em 4000 células, o que daria um excesso quase duas vezes maior; o termo de fluxo relativo, F_a/(v T_a), cai de 2,3 para 1,3 % (S0) ao longo do mesmo intervalo e compensa cerca de metade. O patamar guarda os Sa_prev dos instantes anteriores. Por isso, com o estado final, patamar/T_a em dk = 4 dá 1,0004 em S0 e a fração recuperada tende a 0: os dois efeitos se compensam, e não há falha da lei.
- **Diagnóstico independente nos dados gravados.** `law_ratio_vs_tempo.csv` (patamar local em x_dry − 1 a x_dry − 0,5 e estado primário do mesmo instante) dá 1,004 a 1,011 em `a_S0_N2000` (PVI 0,14 a 0,30) e 1,007 a 1,014 em `f_S0_N2000`: a rodada completa e o controle têm o mesmo nível, e não o excesso de +1,1 a +1,2 % do estado final (valores do estado primário, com ruído de cerca de ±0,5 %).
- **Origem do excesso do estado final, resumo.** No controle f o excesso é viés do estado primário na camada numérica da frente seca (S_l salta de 0,30–0,57 para 0,655 de dk = 0 para dk = 1; S0 em 4000 células: 1,0007 em dk = 0, 1,0079 em dk = 1, 1,0019 em dk = 4, 1,0011 em dk = 8) mais erro O(dx), e cai à 1.ª ordem para 1 fora da camada. Na rodada completa, fora da camada (dk ≥ 3), o estado final dá 1,014 em S0 (dk = 4: 1,0196; 1,0153; 1,0141; 1,0137), 1,006 em S1 e 1,007 em S1g (4000 células), e esse excesso é a deriva de Sa_prev acima, que só é grande com φ variável porque só então o estado à frente evolui no tempo. Nos controles de 1000 células só finos (g1) e só dissolução (g2) movem law_ratio do estado final em sentidos opostos (g1 0,9970 em S0 e 0,9938 em S1; g2 1,0124 e 1,0099; `law_ratio_dk4_g1_N1000`, `law_ratio_dk4_g2_N1000`), e no instante de passagem os dois ficam em 0,9996 a 1,0076 em 1000, 2000 e 4000 células (`rh_hist_law_ratio_dk4_g*_N*`; g1 0,9996 a 1,0004; g2 1,0075 e 1,0076 em 1000 células, 1,0040 e 1,0039 em 2000, 1,0028 e 1,0025 em 4000, caindo para 1 com o refino), de modo que o movimento é a deriva do estado à frente, não a lei. Nos controles de 4000 células o law_ratio do estado final em dk = 4 é 0,9963 e 0,9942 em g1 e 1,0088 e 1,0057 em g2 (S0 e S1). A diferença entre a rodada completa e o controle f em dk = 4 no estado final (+1,14; +0,40; +0,47 % em 2000 células e +1,19; +0,43; +0,52 % em 4000; `law_ratio_excesso_phi_dk4_N*`) é, assim, a diferença de deriva, e não um resíduo da lei.
- **Refino.** Em 4000 células o valor primário do estado final de S0 é 1,0184 (2000: 1,0188), de S1 é 1,0156 (1,0161) e de S1g 1,0139 (1,0155). A subida de S0 de 1,0161 (1000) para 1,0188 (2000) vem da célula primária (dk = 1) e não se repete. O risco declarado na r1 de passar de 2 % com o refino não se confirmou (malhas acima de 4000 não foram testadas).
- **Tempo.** `law_ratio_vs_tempo.csv` avalia law_ratio a cada amostra com o patamar local em (x_dry − 1; x_dry − 0,5). Essa janela só é patamar quando fica em x ≥ 1; antes (PVI ≤ 0,12 a 0,16, conforme a rodada) ela contém a célula 0 e o perfil de entrada, e valores como o 1,056 de PVI 0,06 citado na r1 são o excesso da entrada, não um transitório da lei. Com as janelas válidas (coluna `janela_valida`), S0 do controle f cai de 1,0142 (PVI 0,14) para 1,0092 (PVI 0,30) em 1000 células e de 1,0119 para 1,0075 em 2000; nas demais séries o valor oscila entre 1,001 e 1,018 sem tendência (cerca de ±0,5 %, porque v_dry local usa 5 amostras).

Observação sobre a regra primária: o estado à frente não é uniforme (S_l cresce de 0,634 para 0,68 nas 40 células seguintes, e law_ratio sobe de 1,01 para 1,02–1,03; figura 3), de modo que valores de dk muito maiores que 4 afastam law_ratio de 1 por não-uniformidade, não por defeito da lei. Os controles g1 e g2 movem law_ratio para 0,994–0,997 e 1,010–1,027 conforme dk e malha, isto é, a variação de φ muda law_ratio do estado final em cerca de ±1,5 %, pela deriva do estado à frente durante a formação do patamar (acima), e não pela lei. Nas rodadas armazenadas de 800 células o valor primário é 1,0221 (PVI 0,30) e 1,0206 (PVI 0,35) em S0, 1,0148/1,0174 em S1 e 1,0135/1,0172 em S1g (`law_ratio_VTU_v3_*` e `law_ratio_b800_*`, registrados, sem critério). O S0 de 800 células passaria de 1,02 no estado primário se o critério fosse aplicado a essa malha (a matriz define 1000 e 2000); com dk = 4 os valores são 1,0170 e 1,0183 em S0, 1,0098 e 1,0102 em S1, 1,0107 e 1,0115 em S1g (PVI 0,30 e 0,35). A reconstrução Y = ω S_l do VTU dá o mesmo valor que o Y real da rodada (b).

Em fração do teto fechado o patamar é 1,1575 (S0), 1,1580 (S1) e 1,1578 (S1g) em 2000 células; a fração de salmoura equivalente é S_w = 0,646 nos três (entre os casos 0,60 e 0,66 do PHREEQC; ver figura 7), e em mol/kgw de salmoura inicial o patamar vale 1,609 (S1), 1,572 (S1g) e 2,769 (S0, onde ω0 é 1,996 vezes o físico). O patamar não é o teto de célula fechada: é o sal da salmoura com S_l ≈ 0,634 que a frente encontra, e não o de uma salmoura residual de s_wr = 0,558. O teto de S1 (0,010617) coincide com o PHREEQC com CO2 em 8·10⁻⁶ (fórmula φ0 S_w,ef m0 V_hal/v_bCO2 com o v_b do PHREEQC) e em 1,6·10⁻⁵ contra a halita que o PHREEQC precipita (`teto_S1_sobre_PHREEQC_halita`). Essa comparação é quase tautológica: c_g e ω0 de S1 vêm das mesmas âncoras de volume do PHREEQC, e ela confere unidades, não física.

### 6.2 Diluição à frente

**Referência corrigida (r1).** A referência da matriz, ω0(1 − c_g), não é a forma fechada do saltfines. Das relações de Rankine-Hugoniot de C e Y através do choque de gás, com φ constante, ω_2f/ω0 = (1 − c_w − c_g)/(1 − c_w), e dentro da região bifásica ω só é advectado. Controle (série f, c_e = 0, sigma_ai = 0, φ = φ0 em todo o domínio): ω/ω0 na primeira célula com S_l > 0,6 é 0,82611 (S0), 0,97143 (S1), 0,94714 (S1g) contra 0,826087; 0,971410; 0,947120 (erros +1,9·10⁻⁵ a +2,4·10⁻⁵ em 500, 1000 e 2000 células, `erro_diluicao_controle_f_N*`, passa em 0,005), e a mediana bifásica é igual à forma fechada a menos de 10⁻⁴. Portanto o modelo segue a sua própria forma fechada, e as falhas da versão anterior (classe M) não se sustentam: o erro estava na referência.

Rodada completa, ω_a/ω0 no estado à frente (primeira célula com S_l > 0,6) contra a forma fechada:

| Conjunto | forma fechada | ω_a/ω0 (1000; 2000) | erro (1000; 2000) | erro contra 1 − c_g da matriz (1000; 2000) | regra M4, erro (1000; 2000) | controle f, erro |
|---|---:|---|---|---|---|---|
| S0 | 0,8261 | 0,8575; 0,8673 | +0,0314; +0,0412 | +0,0175; +0,0273 | +0,0119; +0,0288 | +2·10⁻⁵ |
| S1 | 0,9714 | 0,9954; 1,0057 | +0,0239; +0,0342 | +0,0217; +0,0320 | +0,0066; +0,0192 | +2·10⁻⁵ |
| S1g | 0,9471 | 0,9718; 0,9821 | +0,0247; +0,0350 | +0,0204; +0,0307 | +0,0071; +0,0198 | +2·10⁻⁵ |

O critério (|erro| ≤ 0,005) falha nos seis casos da rodada completa, com a referência corrigida também. A causa é o acoplamento com a porosidade, e não a lei. Os controles que isolam cada fonte de variação de φ (500 e 1000 células, `tabela_f.csv`):

| Rodada (1000 células) | φ_a à frente | ω_a/ω0, S0 | ω_a/ω0, S1 |
|---|---:|---:|---:|
| completa | 0,295 | 0,8575 | 0,9954 |
| φ constante (f) | 0,300 | 0,8261 | 0,9714 |
| só c_e = 0, finos ativos (g1) | 0,266 | 1,0326 | 1,1665 |
| só sigma_ai = 0, dissolução ativa (g2) | 0,314 | 0,7660 | 0,9109 |

Com φ_a menor (finos retidos, g1) ω sobe de +0,18 a +0,21; com φ_a maior (dissolução mineral, g2) ω cai 0,06; na rodada completa os dois efeitos têm sinais opostos e deixam +0,02 a +0,04 em 1000 e 2000 células (+0,037 a +0,044 em 4000, registrado em `erro_diluicao_N4000`: ω_a/ω0 = 0,8705 em S0, 1,0085 em S1 e 0,9848 em S1g). O erro cresce com o refino porque φ_a diminui (S1: φ_a = 0,2976; 0,2965; 0,2947; 0,2943 em 500, 1000, 2000 e 4000 células, e erro +0,017; +0,024; +0,034; +0,037).

**Forma fechada aproximada com φ variável (r2; proposta pela auditoria r2 e conferida na derivação abaixo).** Na região bifásica (q = 1, A = P = 0) valem C = b − a S_l e F_C = b − a(1 − f), com a = 1 − c_w − c_g e b = 1 − c_w (M1, seção 1.1). As equações ∂t(φ C) + ∂x F_C = 0 e ∂t(φ ω S_l) + ∂x[(1 − f) ω] = 0 dão ∂x f = ∂t(φ S_l) − (b/a) ∂t φ e, substituindo na segunda,

φ S_l ∂t ω + (1 − f) ∂x ω = −(b/a) ω ∂t φ  (exata nessa região, sem fonte de sal).

Com φ constante o segundo membro é nulo, ω só é advectado e a RH do choque de gás dá (1 − c_w − c_g)/(1 − c_w). Com φ variando no tempo, ao longo da trajetória da salmoura d ln ω = −(b/(a S_l)) (∂t φ/φ) dt. Aproximando a integral de (∂t φ/φ) dt pelo valor ln(φ_a/φ0) e S_l pelo S_l,a da célula à frente, obtém-se ω/ω0 ≈ [(1 − c_w − c_g)/(1 − c_w)] (φ_a/φ0)^(−b/(a S_l,a)). A integração ao longo da trajetória é aproximada (S_l varia ao longo dela e φ_a é o valor da célula escolhida), de modo que a forma não é exata e não foi usada como critério. Resultado (`omega_ref_H3`, `erro_H3` em `tabela_a.csv`, `tabela_f.csv`; linhas `erro_diluicao_H3_N*`):

| Rodada | forma de φ constante: erro | forma com φ variável: ω_a/ω0 previsto | observado | resíduo |
|---|---|---|---|---|
| S0, 1000; 2000; 4000 células | +0,031; +0,041; +0,044 | 0,8516; 0,8615; 0,8650 | 0,8575; 0,8673; 0,8705 | +0,0059; +0,0059; +0,0055 |
| S1, 1000; 2000; 4000 | +0,024; +0,034; +0,037 | 0,9899; 0,9999; 1,0024 | 0,9954; 1,0057; 1,0085 | +0,0054; +0,0058; +0,0061 |
| S1g, 1000; 2000; 4000 | +0,025; +0,035; +0,038 | 0,9663; 0,9762; 0,9787 | 0,9718; 0,9821; 0,9848 | +0,0055; +0,0059; +0,0061 |
| g1, S0 e S1, 500; 1000 | +0,18 a +0,21 | 1,0273; 1,0468; 1,1613; 1,1776 | 1,0142; 1,0326; 1,1498; 1,1665 | −0,013; −0,014; −0,012; −0,011 |
| g2, S0 e S1, 500; 1000 | −0,06 | 0,7603; 0,7600; 0,9050; 0,9046 | 0,7662; 0,7660; 0,9112; 0,9109 | +0,006 |

Nos controles de 2000 e 4000 células da r4 o erro de diluição de g1 é +0,218 e +0,224 em S0 e +0,208 e +0,258 em S1, e o de g2 é −0,060 (S0) e −0,061 (S1) nas duas malhas (`erro_diluicao_g1_N*`, `erro_diluicao_g2_N*`, registrados); a forma aproximada não foi reavaliada nessas malhas. A forma com φ variável reproduz o erro de diluição das rodadas completas até um resíduo de +0,005 a +0,006 (em 1000 células ou mais), estável de 1000 a 4000 células, e os de g1 e g2 até 0,6 a 1,4 % de ω. O resíduo é da ordem da tolerância de 0,005 do critério. A falha de `erro_diluicao` na rodada completa é, assim, um efeito do acoplamento φ–concentração sob H3 (velocidade total uniforme, sem balanço de água; interpretação: a redução do poro por finos comprime a salmoura em vez de expulsá-la, e a dissolução faz o inverso), que o PHREEQC não tem, e não uma violação da lei do modelo. O resíduo da forma aproximada, +0,0055 a +0,0061, ainda excede a tolerância de 0,005 do critério: a explicação é aproximada e não fecha o critério (r3). Classe: **none [H3]** (não é M porque a lei com φ variável não é contrariada; não é E no sentido da matriz, porque não é um efeito que o PHREEQC tem e o saltfines não). A matriz atribui à H3 a classe M quando há artefato de contabilidade de volume com causa identificada (V09), de modo que a leitura M com causa identificada é tão defensável quanto none [H3] (sobrevive ao refino e contraria a forma fechada de φ constante do próprio modelo) e, se o autor preferir M, a mudança é só de rótulo. O `veredito.json` grava `classe = none` e `grupo = H3`; a nota de cada linha repete a explicação para quem lê só o json.

Contraparte física (PHREEQC, v_b0/v_bCO2 = 0,973698):

- A forma fechada do saltfines no transporte com o c_w declarado (0,08) é 0,97141 em S1, 0,0023 abaixo do PHREEQC. O c_g aparente de S1 reproduz o inchamento do PHREEQC de modo exato só no teto de célula fechada (ω0(1 − c_g) = m0 V_hal/v_bCO2), e não no transporte, como a versão anterior afirmava.
- Com o c_w físico (S2, 0,001559), a forma fechada é 0,973656, a 4·10⁻⁵ do PHREEQC; a rodada de controle f com S2 (500 células, a frente seca ainda não se formou em PVI 0,30, e se usa a mediana bifásica) dá 0,973656 (`erro_diluicao_controle_f_S2_N500`, `erro_diluicao_fisico_controle_f_S2_N500`).
- S0 fica em −0,148 da contraparte física no controle (c_g declarado, classe C). S1g fica em −0,0266 (c_g de gás dilui mais que o inchamento, classe E).
- Nas rodadas completas as linhas `erro_diluicao_fisico` são: S0 −0,116 e −0,106 (C); S1 +0,022 e +0,032 (acoplamento com φ, classe none [H3]); S1g −0,0019 (passa por cancelamento entre os −0,0266 da forma fechada e o acoplamento com φ, marcado `none [cancelamento]` no veredito) e +0,0084 (E).

Em S1 ω/ω0 vai de 1,006 junto à frente a 0,94 quarenta células adiante (S0: de 0,87 a 0,80; `law_ratio_vs_celula.csv`, figura 3): essa não uniformidade segue a de φ (0,2947 junto à frente por finos, até 0,311 por dissolução, `a_S1_N2000.npz`).

### 6.3 Fator S0/S1 e a auditoria 1,996

| Células | fator medido | previsto pela RH | desvio | contra 1,996 | razão dos tetos fechados |
|---:|---:|---:|---:|---:|---:|
| 500 | 1,7203 | 1,7265 | −0,36 % | −13,8 % | 1,7218 |
| 1000 | 1,7198 | 1,7140 | +0,34 % | −13,8 % | 1,7218 |
| 2000 | 1,7211 | 1,7166 | +0,26 % | −13,8 % | 1,7218 |
| 4000 (r2, registrado) | 1,7194 | 1,7147 | +0,28 % | −13,9 % | 1,7218 |

O fator medido segue a RH de cada rodada a 0,4 % (critério 3 %). A concordância de 0,04 % com a razão dos tetos fechados (1,7218) é em parte coincidência: sem variação de φ (controle f) o fator é 1,709 (500, 1000, 2000 e 4000 células: 1,7091; 1,7086; 1,7084; 1,7081; RH 1,715 a 1,718), a 0,7 % da razão dos tetos, e a rodada completa soma efeitos de φ que se compensam. Não a apresento como estrutural. Ele não é 1,996: 1,996 é a razão de ω0 (1,9959), e o depósito também depende de 1 − c_g (0,84/0,9737), o que dá 1,722. O desvio de −13,8 % contra 1,996 excede o 10 % do CrossCheck do pacote, e a concordância de 1,996 com o depósito, que a matriz lembra como possível, não existe: o fator da RH passa e a auditoria não.

### 6.4 Célula 0 (figuras 6 e 8)

- Sa(0) ≤ φ0 ω0: razão máxima sobre todas as amostras salvas de todas as rodadas (séries a, b, c, d, f, g, truncamento e o histórico passo a passo da série d) 0,715 (S0, `a_S0_N4000`), 0,818 (S1, `a_S1_N4000`), 0,802 (S1g, `a_S1g_N4000`). Incluindo a série (e), cujo dt grosso (0,02) com dx pequeno é de propósito, o máximo é 0,919 (S0) e 0,981 (S1), em dx = 0,0156 e dt = 0,02, e cai com dt (0,68 e 0,78 com dt = 0,00125 em S0 e S1). A versão anterior citava 0,704; 0,804; 0,788 e dizia "todas as rodadas", mas usava só os instantes finais da série (a) e a série (d); o critério passa em qualquer dos dois universos.
- O balanço de sal da célula 0 passo a passo fecha em 5,9·10⁻¹² (400 células), 7,9·10⁻¹⁴ (800) e 1,8·10⁻¹³ (1600) de I0 em S0, e 8,5·10⁻¹⁴ e 7,8·10⁻¹⁴ em S1 e S1g. Não há fonte espúria de sal. Sa(0) final é igual ao inventário no instante em que a salmoura da célula fica imóvel (ψ_l = 0): 0,026779; 0,027037; 0,027338 em S0 (400, 800, 1600), e a célula exporta 0,01222; 0,01196; 0,01166 de I0 = 0,039 antes disso. Nesse instante S_l ≈ 0,52–0,55 e ω/ω0 = 1,27 a 1,32 em S0 (1,46 em S1): a evaporação concentra a salmoura enquanto ela ainda escoa. O inventário retido é 1,46 a 1,50 vezes o teto fechado em S0. O excesso sobre o patamar vem de a evaporação começar com S_l ≈ 1 em uma célula sem suprimento.
- Sa(0)/patamar cresce com o refino: S0 1,2407 (125), 1,2706 (500), 1,2834 (1000), 1,2971 (2000), 1,3198 (4000, r2); S1 1,2483; 1,2597; 1,2785; 1,3003 (500, 1000, 2000, 4000); S1g 1,2521; 1,2628; 1,2817; 1,3039. O critério (não crescer, avaliado em 500, 1000 e 2000) falha nos três conjuntos, e o crescimento continua de 2000 para 4000 células (+1,7 % nos três conjuntos, `Sa0_sobre_plato_4000_sobre_2000`).
- Série (e): com a célula 0 isolada (autonomia conferida: 2 células contra 800 e 1600 diferem de ≤ 1,8·10⁻¹³ em Sa(0)), Sa(0) a dt fixo 0,02 vai de 0,0265 (dx = 0,5) a 0,0359 (dx = 0,0156) em S0, mas converge com dt (ordem observada 0,7 a 1,0) para 0,0261; 0,0260; 0,0259; 0,0259; 0,0259 em dx = 0,5 a 0,0156 (dispersão de 0,67 %; S1: 0,01490 a 0,01500, 0,69 %). O limite em dt → 0 é independente de dx: razão ao patamar de 2000 células 1,228 (S0) e 1,215 (S1). Correção da r1: em t_fim = 1 + 3dx a célula ainda tem Y + A (até 1,2 % de Sa(0) em dx = 0,0156), que precipita depois (a célula é imóvel e seca), então o limite correto usa o inventário φ(Y + A) + Sa. Com ele, o limite dt → 0 fica em 0,02611; 0,02608; 0,02609; 0,02614; 0,02616 (S0, dx de 0,5 a 0,0156; dispersão de 0,30 %, ou 1,234 vezes o patamar) e em 0,01501 a 0,01506 (S1; 0,37 %; 1,222 vezes). A dispersão em dx diminui (de 0,67 e 0,69 %) e a conclusão é a mesma. O limite de 1ª ordem com ordem observada de 0,7 a 1,0 tem viés de até ≈ 0,5 %. O crescimento com a malha é um erro de passo de tempo, porque o tempo de secagem da célula 0 é proporcional a dx e o passo (dt_init = 0,005, dt_max de 0,02 a 0,01) deixa de resolvê-lo.
- Resposta: o excesso é legítimo (balanço fechado, inventário de uma célula sem entrada, limite contínuo 1,22–1,23× o patamar). O 1,28–1,32× das malhas de 1000 a 4000 células tem 4 a 7 % de erro de passo de tempo em relação ao limite 1,234× (S0).

### 6.5 Zona de atraso e τ_salt (figura 5)

Larguras em t = 9 (`tabela_c.csv`; l_cry = τ/0,3):

| τ (dx) | largura/l_cry S0 | largura/(v_dry·3,283·τ) S0 | largura/l_cry S1 | largura/(v_dry·3,283·τ) S1 |
|---|---:|---:|---:|---:|
| 0,2 (l/5) | 0,538 | 1,012 | 0,455 | 1,035 |
| 0,1 (l/5) | 0,498 | 0,934 | 0,460 | 1,044 |
| 0,05 (l/5) | 0,634 | 1,187 | 0,453 | 1,028 |
| 0,025 (l/5) | 0,624 | 1,167 | 0,409 | 0,926 |
| 0,05 (l/10) | 0,546 | 1,049 | 0,461 | 1,060 |
| 0,05 (l/20, r2) | 0,589 | 1,154 | 0,465 | 1,080 |

O critério como escrito (largura/l_cry em [0,7; 1,5]) falha: 0,41 a 0,63. Os valores seguem a escala v_dry·3,283·τ a −7 a +19 % em dx = l_cry/5 e a +5 a +6 % em l_cry/10 e a +15 % (S0) e +8 % (S1) em l_cry/20 (r2); a razão a l_cry é v_dry φ0 · 3,283/u = 0,53 (S0) e 0,43 (S1), independente de τ. Portanto o limite da matriz usa uma escala errada. Convergência em dx (r2: acrescentei τ = 0,05 com dx = l_cry/20, 720 células, S0 e S1; a r1 tinha só l/5 e l/10, e a auditoria r2 notou que a zona de atraso em l/5 tem apenas cerca de 3 células). Em τ = 0,05 a largura de S0 é 0,1057 (l/5, 3,2 células), 0,0910 (l/10, 5,5 células) e 0,0981 (l/20, 11,8 células), isto é, −14 % e depois +8 %: não monotônica, com dispersão de cerca de 10 % que o refino não eliminou, de modo que a largura de S0 não está convergida em dx. Em S1 é 0,0755; 0,0769; 0,0775 (+1,7 % e +0,8 %), convergida a cerca de 1 %. A razão à escala corrigida v_dry·3,283·τ passa de 1,19 (l/5) para 1,05 e 1,15 em S0, e de 1,03 para 1,06 e 1,08 em S1. O critério de largura/l_cry falha de qualquer modo (0,41 a 0,63 em todas as rodadas, incluindo l/20). A comparação entre τ continua feita em l/5.

O patamar quase não depende de τ: sens_τ = Sa(τ = 0,05)/Sa(τ = 0,2) − 1 = +0,113 % (S0) e +0,068 % (S1), com dx = l/10 e l/20 em τ = 0,05 o patamar muda −0,16 % e −0,30 % (S0; cada passo contra o anterior) e −0,01 % e −0,02 % (S1); a extrapolação linear a τ → 0 dá 0,021213 (S0, +0,13 % sobre τ = 0,2) e 0,012321 (S1, +0,12 %). Está abaixo de 2 %: τ_salt controla a largura da zona de atraso, não o patamar, e não vira parâmetro de calibração do depósito. Ressalva: em S0 o valor de sens_τ (+0,11 %) é menor que a mudança por refino de dx em τ = 0,05 (−0,16 % e −0,30 %), então não está resolvido acima do erro de discretização; em S1 (+0,07 % contra −0,01 % e −0,02 %) ele é maior que a mudança por dx, mas as duas são da ordem de 0,1 %. Só a conclusão |sens_τ| < 2 % é robusta para os dois conjuntos. O patamar em L = 6, t = 9 (0,02118 em S0, 0,01230 em S1, com τ = 0,2) coincide com o de L = 100, PVI 0,30 (0,02116; 0,01229). A identidade do truncamento (L = 6 contra L = 12, mesma discretização) é 4,35·10⁻¹³ (critério 10⁻⁹).

### 6.6 Conservação de sal

salt_err máximo (definição do Model), nas rodadas da matriz e do controle f: 1,15·10⁻¹¹ (em `c_S1_tau0.05_div20`, domínio truncado, 720 células, rodada da r2; 4,3·10⁻¹² na `c_S0_tau0.05_div20` e 2,58·10⁻¹² na maior das rodadas da r1, `c_S0_tau0.05_div5`), 1,22·10⁻¹² nas rodadas de L = 100 com N ≥ 400 (séries a, b, d, f, incluindo as de 4000 células; `a_S0_N500`; a rodada de teste `a_S0_N125` tem 1,31·10⁻¹² e fica fora por ter N < 400, como no texto do critério) e 6,9·10⁻¹³ nas truncadas referido ao inventário de L = 100 (o inventário inicial é 16,7 vezes menor em L = 6; passa em 10⁻¹², mas com menos folga que na r1, 1,5·10⁻¹³, por causa da rodada de 720 células). Nas séries a, b e d de L = 100 com 800 a 2000 células o máximo é 2,9·10⁻¹⁴; em 4000 células é 6,3·10⁻¹³ (S1), 2,6·10⁻¹³ (S1g) e 3,6·10⁻¹⁴ (S0), e os controles f chegam a 7,2·10⁻¹³ (`f_S1_N1000`) e 2,9·10⁻¹³ (`f_S1g_N1000`) (`resultados/salt_err.csv`; a frase da r1 "2,9·10⁻¹⁴ em todas as rodadas de L = 100 com N ≥ 800" valia só para as séries a, b e d). A origem é o critério de parada do Newton do pacote (atol 1e-11 no resíduo escalado), mesma origem registrada em V07; `reference_v3.json` do pacote tem 1,7·10⁻¹². Os controles diagnósticos g1 e g2 ficam fora do critério (g1_S0_N500 chega a 1,56·10⁻¹¹ com 3 cortes de dt; `salt_err_max_controles_g`). A classe é **S** (solver, tolerância da iteração não linear; classe M até a decisão D3 do autor de 13/10/2026), a mesma do salt_err do V07; a causa é a tolerância de parada do Newton do pacote (`snes_rtol = 1e-9`, `snes_atol = 1e-11`), não o esquema. A evidência é **atribuída**: no V07 o patch P3 mostrou que o erro é o resíduo remanescente do Newton e cai com a tolerância, mas o V10 não repetiu rodadas com o Newton apertado.

## 7. Figuras

- `figuras/fig1_perfis_sal.png`: Sa(x) em 2000 células, PVI 0,30, com RH, teto e patamar; zoom na frente com φA, φY e S_l.
- `figuras/fig2_lei_e_plateau_vs_malha.png`: law_ratio (as duas regras de estado à frente e o VTU armazenado) e patamar contra a malha.
- `figuras/fig3_estado_a_frente.png`: law_ratio, ω/ω0 e S_l contra a célula escolhida à frente (0 a 40).
- `figuras/fig4_fator_S0_S1.png`: fator medido, previsão da RH, razão dos tetos e 1,996.
- `figuras/fig5_atraso_cinetico.png`: Sa/patamar contra a distância à frente em unidades de l_cry, e patamar contra τ.
- `figuras/fig6_celula0.png`: célula 0 passo a passo (S0), ω da célula, Sa(0)/patamar contra a malha, perfil de Sa perto da entrada.
- `figuras/fig7_teto_PHREEQC.png`: S_s,max do PHREEQC, tetos e patamares do saltfines, e convergência da halita com a água restante.
- `figuras/fig8_celula0_passo_de_tempo.png`: Sa(0) contra dt para cada dx (série e).
- `figuras/fig9_controles_phi_constante.png` (r1): ω/ω0 e φ à frente da frente seca em 1000 células, rodada completa contra controles f, g1 e g2.
- `figuras/fig10_law_ratio_vs_tempo.png` (r1, corrigida na r2): law_ratio ao longo do tempo, rodada completa e controle f; só as amostras com janela de patamar em x ≥ 1.
- `figuras/fig11_rh_fluxo_vs_dk.png` (r2; título corrigido na r3): law_ratio e fração recuperada do termo de fluxo da RH contra a célula escolhida à frente (dk), 1000, 2000 e 4000 células, rodada completa e controle f, com o estado à frente do instante FINAL (mistura a lei com a deriva temporal do estado à frente; ver figura 12).
- `figuras/fig12_rh_instante_de_passagem.png` (r3): law_ratio e fração recuperada em dk = 4 contra a malha (500 a 4000 células), com o estado do instante de passagem da frente (linhas cheias) e com o do instante final (tracejadas), rodada completa e controle f.

- `figuras/fig13_deriva_decomposicao.png` (r4): deriva de T_a, φ_a, S_l,a e ω_a (dk = 4, t = 3 a 9) na rodada completa e nos controles f, g1 e g2, 1000 e 4000 células, S0 e S1.

A figura 3 passou a marcar a forma fechada (1 − c_w − c_g)/(1 − c_w) em vez de 1 − c_g.

Fundo branco, rótulos em inglês, 200 dpi.

## 8. Veredito

Gerado de `resultados/veredito.json` por `compara.py` (`resultados/veredito.md`; as notas completas, com os números de cada linha, estão no json). A coluna Conjunto vale para S0, S1 e S1g; linhas sem conjunto valem para todas as rodadas ou para o PHREEQC. "registrado" = valor gravado sem critério de aprovação na matriz. Classes: D discretização, M modelo ou código, C calibração, E estrutural, none = sem classe (aprovado, ferramenta ou critério mal especificado).

| Métrica | Conjunto | Malha | Valor | Referência | Critério | Passou | Classe |
|---|---|---|---|---|---|---|---|
| `halita_final_sobre_n0` | - | - | 2.473e-05 | 0 | \|n_hal/n0 - 1\| <= 5e-5 | sim | none |
| `conservacao_Na_PHREEQC` | - | - | 2.534e-10 | 0 | <= 1e-9 | sim | none [ferramenta] |
| `diluicao_PHREEQC` | - | - | 0.9737 | 0.9737 | \|v_b0/v_bCO2 - (1 - c_g,S1)\| <= 5e-4 | sim | none |
| `teto_S1_sobre_PHREEQC_CO2` | S1 | - | -8.184e-06 | 0 | \|razao - 1\| <= 5e-4 | sim | none |
| `teto_S1_sobre_PHREEQC_halita` | S1 | - | 1.606e-05 | 0 | \|razao - 1\| <= 5e-4 (contra a halita calculada pelo PHREEQC, nao a formula) | sim | none |
| `teto_S0_sobre_PHREEQC_CO2` | S0 | - | 0.72182 | 0 | registrado | registrado | C |
| `teto_S1g_sobre_PHREEQC_CO2` | S1g | - | -0.022958 | 0 | registrado | registrado | E |
| `reproducao_plato_S0_armazenado` | S0 | - | 0 | 0 | <= 1e-9 (absoluto) | sim | none [ferramenta] |
| `reproducao_VTU_v3_S0_800` | S0 | - | 0 | 0 | max \|dif\| <= 1e-9 | sim | none [ferramenta] |
| `truncamento_L6_vs_L12` | S0 | - | 4.350e-13 | 0 | max \|Z(L=6) - Z(L=12)\| <= 1e-9 | sim | none [ferramenta] |
| `law_ratio_N1000` | S0 | 1000 | 1.0161 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N1000` | S0 | 1000 | 0.031439 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N1000` | S0 | 1000 | 0.0059014 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N1000` | S0 | 1000 | -0.11617 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | C |
| `law_ratio_N2000` | S0 | 2000 | 1.0188 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N2000` | S0 | 2000 | 0.04122 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N2000` | S0 | 2000 | 0.0058501 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N2000` | S0 | 2000 | -0.10639 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | C |
| `law_ratio_N1000` | S1 | 1000 | 1.0126 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N1000` | S1 | 1000 | 0.023943 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N1000` | S1 | 1000 | 0.0054275 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N1000` | S1 | 1000 | 0.021655 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | none [H3] |
| `law_ratio_N2000` | S1 | 2000 | 1.0161 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N2000` | S1 | 2000 | 0.034241 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N2000` | S1 | 2000 | 0.0057786 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N2000` | S1 | 2000 | 0.031953 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | none [H3] |
| `law_ratio_N1000` | S1g | 1000 | 1.0128 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N1000` | S1g | 1000 | 0.024668 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N1000` | S1g | 1000 | 0.0054801 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N1000` | S1g | 1000 | -0.0019098 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | sim | none [cancelamento] |
| `law_ratio_N2000` | S1g | 2000 | 1.0155 | 1 | em [0.98, 1.02] | sim | none |
| `erro_diluicao_N2000` | S1g | 2000 | 0.034965 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 (forma fechada do saltfines, phi constante) | **não** | none [H3] |
| `erro_diluicao_H3_N2000` | S1g | 2000 | 0.0058736 | 0 | registrado (r2): omega_a/omega_0 - forma aproximada com phi variavel (H3); a forma nao e exata (integra d_t phi ao longo da trajetoria usando phi_a e S_l,a), sem tolerancia | registrado | none |
| `erro_diluicao_fisico_N2000` | S1g | 2000 | 0.0083871 | 0 | \|omega_a/omega_0 - 0.9737\| <= 0.005 | **não** | E |
| `law_ratio_N4000` | S0 | 4000 | 1.0184 | 1 | registrado (r2): refino alem das malhas da matriz | registrado | none |
| `erro_diluicao_N4000` | S0 | 4000 | 0.044403 | 0 | registrado (r2) | registrado | none [H3] |
| `law_ratio_N4000` | S1 | 4000 | 1.0156 | 1 | registrado (r2): refino alem das malhas da matriz | registrado | none |
| `erro_diluicao_N4000` | S1 | 4000 | 0.037048 | 0 | registrado (r2) | registrado | none [H3] |
| `law_ratio_N4000` | S1g | 4000 | 1.0139 | 1 | registrado (r2): refino alem das malhas da matriz | registrado | none |
| `erro_diluicao_N4000` | S1g | 4000 | 0.03771 | 0 | registrado (r2) | registrado | none [H3] |
| `law_ratio_VTU_v3_pvi0.30` | S0 | 800 | 1.0221 | 1 | registrado (resultado armazenado) | registrado | none |
| `law_ratio_VTU_v3_pvi0.35` | S0 | 800 | 1.0206 | 1 | registrado (resultado armazenado) | registrado | none |
| `law_ratio_b800_pvi0.30` | S0 | 800 | 1.0221 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.35` | S0 | 800 | 1.0206 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.30` | S1 | 800 | 1.0148 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.35` | S1 | 800 | 1.0174 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.30` | S1g | 800 | 1.0135 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_b800_pvi0.35` | S1g | 800 | 1.0172 | 1 | registrado (protocolo do v3) | registrado | none |
| `law_ratio_f_N500` | S0 | 500 | 1.0168 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N500` | S0 | 500 | 1.862e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N1000` | S0 | 1000 | 1.0118 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N1000` | S0 | 1000 | 1.921e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N2000` | S0 | 2000 | 1.009 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N2000` | S0 | 2000 | 1.903e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N4000` | S0 | 4000 | 1.0079 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N4000` | S0 | 4000 | 1.510e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N500` | S1 | 500 | 1.0204 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N500` | S1 | 500 | 2.361e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N1000` | S1 | 1000 | 1.0151 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N1000` | S1 | 1000 | 2.120e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N2000` | S1 | 2000 | 1.0148 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N2000` | S1 | 2000 | 1.991e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N4000` | S1 | 4000 | 1.0131 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N4000` | S1 | 4000 | 1.805e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N500` | S1g | 500 | 1.0151 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N500` | S1g | 500 | 2.338e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_f_N1000` | S1g | 1000 | 1.0134 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N1000` | S1g | 1000 | 1.974e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N2000` | S1g | 2000 | 1.0113 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_controle_f_N2000` | S1g | 2000 | 2.063e-05 | 0 | \|omega_a/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante | sim | none |
| `law_ratio_f_N4000` | S1g | 4000 | 1.015 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_f_N4000` | S1g | 4000 | 1.993e-05 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N500` | S0 | 500 | 0.99597 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N500` | S0 | 500 | 0.18815 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N1000` | S0 | 1000 | 0.99719 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N1000` | S0 | 1000 | 0.20647 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N2000` | S0 | 2000 | 0.99627 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N2000` | S0 | 2000 | 0.21804 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N4000` | S0 | 4000 | 0.99661 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N4000` | S0 | 4000 | 0.22351 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N500` | S1 | 500 | 0.99682 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N500` | S1 | 500 | 0.17837 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N1000` | S1 | 1000 | 0.99557 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N1000` | S1 | 1000 | 0.19507 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N2000` | S1 | 2000 | 0.99841 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N2000` | S1 | 2000 | 0.20764 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g1_N4000` | S1 | 4000 | 0.99534 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g1_N4000` | S1 | 4000 | 0.2582 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N500` | S0 | 500 | 1.027 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N500` | S0 | 500 | -0.059863 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N1000` | S0 | 1000 | 1.0237 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N1000` | S0 | 1000 | -0.060091 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N2000` | S0 | 2000 | 1.0163 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N2000` | S0 | 2000 | -0.060167 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N4000` | S0 | 4000 | 1.0175 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N4000` | S0 | 4000 | -0.060242 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N500` | S1 | 500 | 1.0204 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N500` | S1 | 500 | -0.060195 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N1000` | S1 | 1000 | 1.0175 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N1000` | S1 | 1000 | -0.060532 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N2000` | S1 | 2000 | 1.0147 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N2000` | S1 | 2000 | -0.060674 | 0 | registrado (controle r1) | registrado | none |
| `law_ratio_g2_N4000` | S1 | 4000 | 1.0185 | 1 | registrado (controle r1) | registrado | none |
| `erro_diluicao_g2_N4000` | S1 | 4000 | -0.060754 | 0 | registrado (controle r1) | registrado | none |
| `rh_fluxo_sobre_Ta_primario_N2000` | S0 | 2000 | 0.0099946 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N2000` | S0 | 2000 | 0.10583 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N2000` | S0 | 2000 | 0.92899 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N2000` | S0 | 2000 | 1.0026 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N2000` | S0 | 2000 | 0.011415 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N2000` | S0 | 2000 | 1.0141 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N4000` | S0 | 4000 | 0.0094983 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N4000` | S0 | 4000 | -0.028459 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N4000` | S0 | 4000 | 0.94802 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N4000` | S0 | 4000 | 1.0019 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N4000` | S0 | 4000 | 0.011868 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N4000` | S0 | 4000 | 1.0137 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N2000` | S1 | 2000 | 0.011724 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N2000` | S1 | 2000 | 0.7288 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N2000` | S1 | 2000 | 0.93175 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N2000` | S1 | 2000 | 1.0026 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N2000` | S1 | 2000 | 0.0039516 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N2000` | S1 | 2000 | 1.0065 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N4000` | S1 | 4000 | 0.011673 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N4000` | S1 | 4000 | 0.72191 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N4000` | S1 | 4000 | 0.95443 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N4000` | S1 | 4000 | 1.0016 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N4000` | S1 | 4000 | 0.0042912 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N4000` | S1 | 4000 | 1.0059 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N2000` | S1g | 2000 | 0.012005 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N2000` | S1g | 2000 | 0.67376 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N2000` | S1g | 2000 | 0.92131 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N2000` | S1g | 2000 | 1.0028 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N2000` | S1g | 2000 | 0.0046904 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N2000` | S1g | 2000 | 1.0075 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_fluxo_sobre_Ta_primario_N4000` | S1g | 4000 | 0.012557 | - | registrado (r2): F_a/(v_dry T_a) no estado primario, a comparar com a tolerancia de 2 % de law_ratio | registrado | none |
| `rh_fluxo_recuperado_dk4_N4000` | S1g | 4000 | 0.65452 | 1 | registrado (r2; leitura corrigida na r3): (T_a - plateau)/(F_a/v_dry) em dk = 4 com o estado a frente do INSTANTE FINAL | registrado | none [estado final (deriva)] |
| `rh_fluxo_recuperado_dk4_controle_f_N4000` | S1g | 4000 | 0.95042 | 1 | registrado (r2): controle f (phi constante), (T_a - plateau)/(F_a/v_dry) em dk = 4 | registrado | none |
| `law_ratio_dk4_controle_f_N4000` | S1g | 4000 | 1.0018 | 1 | registrado (r2): controle f, law_ratio com o estado a frente em dk = 4 (fora da camada da frente seca) | registrado | none |
| `law_ratio_excesso_phi_dk4_N4000` | S1g | 4000 | 0.0052436 | 0 | registrado (r2; leitura corrigida na r3): law_ratio(rodada completa, dk = 4) - law_ratio(controle f, dk = 4), estado do instante final | registrado | none [estado final (deriva)] |
| `law_ratio_dk4_N4000` | S1g | 4000 | 1.007 | 1 | registrado (r2): rodada completa, law_ratio com o estado a frente em dk = 4 (regra M4), estado do instante final | registrado | none [estado final (deriva)] |
| `rh_hist_law_ratio_dk4_N2000` | S0 | 2000 | 1.0023 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N2000` | S0 | 2000 | 0.90873 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N2000` | S0 | 2000 | 1.0023 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N2000` | S0 | 2000 | 0.94476 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N2000` | S0 | 2000 | -0.0289 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N2000` | S0 | 2000 | 0.011764 | 0.011646 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N4000` | S0 | 4000 | 1.0011 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N4000` | S0 | 4000 | 0.95002 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S0 | 4000 | 1.0015 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N4000` | S0 | 4000 | 0.95996 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N4000` | S0 | 4000 | -0.027663 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N4000` | S0 | 4000 | 0.012642 | 0.012736 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N2000` | S1 | 2000 | 1.0021 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N2000` | S1 | 2000 | 0.93471 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N2000` | S1 | 2000 | 1.0023 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N2000` | S1 | 2000 | 0.94396 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N2000` | S1 | 2000 | -0.016626 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N2000` | S1 | 2000 | 0.004389 | 0.0043002 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N4000` | S1 | 4000 | 1.0012 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N4000` | S1 | 4000 | 0.96065 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S1 | 4000 | 1.0016 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N4000` | S1 | 4000 | 0.95693 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N4000` | S1 | 4000 | -0.01679 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N4000` | S1 | 4000 | 0.0047689 | 0.0045737 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N2000` | S1g | 2000 | 1.0023 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N2000` | S1g | 2000 | 0.92922 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N2000` | S1g | 2000 | 1.0023 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N2000` | S1g | 2000 | 0.94372 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N2000` | S1g | 2000 | -0.019429 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N2000` | S1g | 2000 | 0.0052719 | 0.0052202 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_N4000` | S1g | 4000 | 1.0011 | 1 | registrado (r3): rodada completa, deposito final em x_dry(t_n) / [T_a(t_n) - F_a(t_n)/v_dry(t_n)], dk = 4, media das amostras da janela do patamar (v_dry local) | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_N4000` | S1g | 4000 | 0.96022 | 1 | registrado (r3): rodada completa, (T_a(t_n) - deposito)/(F_a(t_n)/v_dry(t_n)) em dk = 4, media das amostras (vale 1 se a RH com o termo de fluxo vale) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_controle_f_N4000` | S1g | 4000 | 1.0016 | 1 | registrado (r3): controle f (phi constante), mesmo teste de rh_hist_law_ratio_dk4 | registrado | none [instante de passagem] |
| `rh_hist_fracao_dk4_controle_f_N4000` | S1g | 4000 | 0.95557 | 1 | registrado (r3): controle f (phi constante), fracao recuperada no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_dk4_N4000` | S1g | 4000 | -0.018056 | 0 | registrado (r3): T_a(dk = 4) no instante final / T_a(dk = 4) na primeira amostra da janela do patamar (t = 3) - 1, rodada completa | registrado | none [instante de passagem] |
| `rh_hist_excesso_final_N4000` | S1g | 4000 | 0.0058761 | 0.0057241 | registrado (r3): law_ratio do estado final / law_ratio no instante de passagem - 1 (dk = 4), contra a deriva de Sa_prev = media dos Sa_prev de passagem / Sa_prev final - 1 (referencia) | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N1000` | S0 | 1000 | 0.99961 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N2000` | S0 | 2000 | 0.99975 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N4000` | S0 | 4000 | 0.99981 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N1000` | S1 | 1000 | 1.0004 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N2000` | S1 | 2000 | 0.99989 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g1_N4000` | S1 | 4000 | 0.99986 | 1 | registrado (r3): controle so c_e = 0 (finos ativos), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N1000` | S0 | 1000 | 1.0075 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N2000` | S0 | 2000 | 1.004 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N4000` | S0 | 4000 | 1.0028 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N1000` | S1 | 1000 | 1.0076 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N2000` | S1 | 2000 | 1.0039 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_law_ratio_dk4_g2_N4000` | S1 | 4000 | 1.0025 | 1 | registrado (r3): controle so sigma_ai = 0 (dissolucao ativa), law_ratio no instante de passagem, dk = 4 | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N500` | S0 | 500 | -0.015113 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N1000` | S0 | 1000 | -0.010678 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N2000` | S0 | 2000 | -0.01372 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N4000` | S0 | 4000 | -0.012069 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N500` | S1 | 500 | -0.0040583 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N1000` | S1 | 1000 | -0.0053161 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N2000` | S1 | 2000 | -0.0067035 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `rh_hist_deriva_Ta_aditividade_N4000` | S1 | 4000 | -0.0078046 | 0 | registrado (r4): interacao da deriva de T_a (dk = 4), (completa - f) - (g1 - f) - (g2 - f), em fracao de T_a | registrado | none [instante de passagem] |
| `law_ratio_dk4_g1_N1000` | S0 | 1000 | 0.99705 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N2000` | S0 | 2000 | 0.99645 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N4000` | S0 | 4000 | 0.99631 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N1000` | S1 | 1000 | 0.99382 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N2000` | S1 | 2000 | 0.99401 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g1_N4000` | S1 | 4000 | 0.99423 | 1 | registrado (r2): controle so c_e = 0 (finos ativos), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N1000` | S0 | 1000 | 1.0124 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N2000` | S0 | 2000 | 1.0099 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N4000` | S0 | 4000 | 1.0088 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N1000` | S1 | 1000 | 1.0099 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N2000` | S1 | 2000 | 1.0073 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `law_ratio_dk4_g2_N4000` | S1 | 4000 | 1.0057 | 1 | registrado (r2): controle so sigma_ai = 0 (dissolucao ativa), dk = 4 | registrado | none |
| `erro_diluicao_controle_f_S2_N500` | S2 | 500 | 9.992e-16 | 0 | \|omega_bif/omega_0 - (1 - c_w - c_g)/(1 - c_w)\| <= 0.005 com phi constante, c_w fisico (S2) | sim | none |
| `erro_diluicao_fisico_controle_f_S2_N500` | S2 | 500 | -4.135e-05 | 0 | \|omega_bif/omega_0 - 0.9737\| <= 0.005 (diluicao fisica do PHREEQC), phi constante, c_w fisico | sim | none |
| `fator_med_N500` | - | 500 | 1.7203 | 1.7265 | registrado (previsao da RH de cada rodada; o criterio da matriz e 1000 e 2000) | registrado | none |
| `fator_med_controle_f_N500` | - | 500 | 1.7091 | 1.7153 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N500` | - | 500 | 1.7203 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fator_med_N1000` | - | 1000 | 1.7198 | 1.714 | \|fator_med/fator_RH - 1\| <= 3 % | sim | none |
| `fator_med_controle_f_N1000` | - | 1000 | 1.7086 | 1.7143 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N1000` | - | 1000 | 1.7198 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fator_med_N2000` | - | 2000 | 1.7211 | 1.7166 | \|fator_med/fator_RH - 1\| <= 3 % | sim | none |
| `fator_med_controle_f_N2000` | - | 2000 | 1.7084 | 1.7183 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N2000` | - | 2000 | 1.7211 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fator_med_N4000` | - | 4000 | 1.7194 | 1.7147 | registrado (previsao da RH de cada rodada; o criterio da matriz e 1000 e 2000) | registrado | none |
| `fator_med_controle_f_N4000` | - | 4000 | 1.7081 | 1.7169 | registrado (controle r1, phi constante) | registrado | none |
| `fator_vs_auditoria_N4000` | - | 4000 | 1.7194 | 1.996 | registrado (CrossCheck do pacote: 10 %) | registrado | none |
| `fracao_teto_N2000` | S0 | 2000 | 1.1575 | 1 | registrado | registrado | none |
| `fracao_teto_N2000` | S1 | 2000 | 1.158 | 1 | registrado | registrado | none |
| `fracao_teto_N2000` | S1g | 2000 | 1.1578 | 1 | registrado | registrado | none |
| `plateau_convergido_1000_2000` | S0 | 2000 | 6.617e-05 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | sim | none |
| `ordem_plato` | S0 | - | - | - | registrado | registrado | none |
| `plateau_4000_sobre_2000` | S0 | 4000 | -8.006e-04 | 0 | registrado (r2): \|P(4000)/P(2000) - 1\|, a comparar com 0.1 % | registrado | none |
| `ordem_plato_1000_2000_4000` | S0 | - | - | - | registrado (r2) | registrado | none |
| `plateau_convergido_1000_2000` | S1 | 2000 | -7.130e-04 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | sim | none |
| `ordem_plato` | S1 | - | 1.3352 | - | registrado | registrado | none |
| `plateau_4000_sobre_2000` | S1 | 4000 | 2.038e-04 | 0 | registrado (r2): \|P(4000)/P(2000) - 1\|, a comparar com 0.1 % | registrado | none |
| `ordem_plato_1000_2000_4000` | S1 | - | - | - | registrado (r2) | registrado | none |
| `plateau_convergido_1000_2000` | S1g | 2000 | -6.215e-04 | 0 | \|P(2000)/P(1000) - 1\| <= 0.1 % | sim | none |
| `ordem_plato` | S1g | - | 1.2709 | - | registrado | registrado | none |
| `plateau_4000_sobre_2000` | S1g | 4000 | 2.833e-04 | 0 | registrado (r2): \|P(4000)/P(2000) - 1\|, a comparar com 0.1 % | registrado | none |
| `ordem_plato_1000_2000_4000` | S1g | - | - | - | registrado (r2) | registrado | none |
| `Sa0_ate_phi0_omega0` | S0 | - | 0.91934 | 1 | Sa(0) <= phi0 omega_0 (estrito) | sim | none |
| `Sa0_sobre_plato_cresce_com_refino` | S0 | - | 0.020839 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | **não** | D |
| `Sa0_sobre_plato_4000_sobre_2000` | S0 | 4000 | 0.017476 | 0 | registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau | registrado | D |
| `Sa0_ate_phi0_omega0` | S1 | - | 0.98075 | 1 | Sa(0) <= phi0 omega_0 (estrito) | sim | none |
| `Sa0_sobre_plato_cresce_com_refino` | S1 | - | 0.024233 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | **não** | D |
| `Sa0_sobre_plato_4000_sobre_2000` | S1 | 4000 | 0.017056 | 0 | registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau | registrado | D |
| `Sa0_ate_phi0_omega0` | S1g | - | 0.80165 | 1 | Sa(0) <= phi0 omega_0 (estrito) | sim | none |
| `Sa0_sobre_plato_cresce_com_refino` | S1g | - | 0.0236 | 0 | r(2000) <= r(1000) <= r(500), r = Sa(0)/plateau (sem tolerancia) | **não** | D |
| `Sa0_sobre_plato_4000_sobre_2000` | S1g | 4000 | 0.017305 | 0 | registrado (r2): r(4000)/r(2000) - 1, r = Sa(0)/plateau | registrado | D |
| `balanco_celula0_N400` | S0 | 400 | 5.921e-12 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N800` | S0 | 800 | 7.855e-14 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N1600` | S0 | 1600 | 1.776e-13 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N800` | S1 | 800 | 8.487e-14 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `balanco_celula0_N800` | S1g | 800 | 7.764e-14 | 0 | max \|I(t) - I0 + exportado\|/I0 <= 1e-8 (10 x rtol do Newton, 1e-9; fixado apos rodada piloto de 200 celulas: 9.9e-10) | sim | none [ferramenta] |
| `Sa0_limite_dt0_dispersao_em_dx` | S0 | - | 0.0066603 | 0 | registrado | registrado | none |
| `Sa0_limite_dt0_inventario_dispersao_em_dx` | S0 | - | 0.0029989 | 0 | registrado (r1) | registrado | none |
| `autonomia_celula0_N800` | S0 | 800 | 1.816e-13 | 0 | \|Sa(0) de 2 celulas - Sa(0) da serie d\| <= 1e-9 | sim | none [ferramenta] |
| `autonomia_celula0_N1600` | S0 | 1600 | 1.058e-13 | 0 | \|Sa(0) de 2 celulas - Sa(0) da serie d\| <= 1e-9 | sim | none [ferramenta] |
| `Sa0_limite_dt0_dispersao_em_dx` | S1 | - | 0.0068615 | 0 | registrado | registrado | none |
| `Sa0_limite_dt0_inventario_dispersao_em_dx` | S1 | - | 0.0037028 | 0 | registrado (r1) | registrado | none |
| `autonomia_celula0_N800` | S1 | 800 | 4.274e-15 | 0 | \|Sa(0) de 2 celulas - Sa(0) da serie d\| <= 1e-9 | sim | none [ferramenta] |
| `lag_sobre_l_cry` | S0 | - | [0.49784, 0.63403] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | **não** | none |
| `lag_sobre_prevista` | S0 | - | [0.934, 1.1874] | 1 | registrado (escala corrigida) | registrado | none |
| `sens_tau` | S0 | - | 0.0011292 | 0 | registrado; \|.\| > 2 % = controle cinetico | registrado | none |
| `extrapolacao_tau_0` | S0 | - | 0.021213 | 0.021186 | registrado | registrado | none |
| `lag_sobre_l_cry` | S1 | - | [0.4091, 0.46481] | [0.7, 1.5] | largura(S_l = 0 ate 95 % do plateau)/l_cry em [0.7, 1.5], todas as rodadas c | **não** | none |
| `lag_sobre_prevista` | S1 | - | [0.92619, 1.0801] | 1 | registrado (escala corrigida) | registrado | none |
| `sens_tau` | S1 | - | 6.829e-04 | 0 | registrado; \|.\| > 2 % = controle cinetico | registrado | none |
| `extrapolacao_tau_0` | S1 | - | 0.012321 | 0.012306 | registrado | registrado | none |
| `salt_err_max` | - | - | 1.153e-11 | 0 | \|salt_err\| <= 1e-12 em todas as amostras de todas as rodadas (definicao do Model) | **não** | S [solver] |
| `salt_err_max_L100` | - | - | 1.222e-12 | 0 | \|salt_err\| <= 1e-12 (series a, b, d, f: L = 100, N >= 400; exclui a_S0_N125 e os controles diagnosticos g1, g2) | **não** | S [solver] |
| `salt_err_max_truncado_normalizado_L100` | - | - | 6.920e-13 | 0 | \|salt_err\| x 6/100 <= 1e-12 (series c e trunc, dominio L = 6, erro absoluto sobre o inventario de L = 100) | sim | none |
| `salt_err_max_controles_g` | - | - | 1.563e-11 | 0 | registrado (controles diagnosticos g1, g2; fora do criterio global) | registrado | none [solver] |
| `n_cuts_total` | - | - | 0 | 0 | 0 cortes de dt em todas as rodadas da matriz e do controle f | sim | none [ferramenta] |
| `n_cuts_controles_g` | - | - | 24 | 0 | registrado (controles diagnosticos g1, g2) | registrado | none [ferramenta] |

Falhas e classificação:

- `law_ratio` (aprovado nos seis casos, classe none): a aprovação vale e não muda na r3. O critério [0,98; 1,02] tem o tamanho do termo de fluxo da RH no estado primário final (1,0 a 1,6 % de T_a) e por si só confirma patamar ≈ T_a. O termo de fluxo é verificado no teste do instante de passagem da frente (r3; seção 6.1, linhas `rh_hist_*`, registradas): a RH com o termo de fluxo vale na rodada completa e no controle f nos três conjuntos (law_ratio(t) em dk = 4 de 1,0011 a 1,0016 e fração recuperada de 0,95 a 0,96 em 4000 células, convergindo com o refino). O excesso de 1,4 % (S0) e 0,5 % (S1, S1g) do law_ratio do estado final, fora da camada da frente seca, é a deriva temporal de Sa_prev = T_a − F_a/v_dry durante a formação do patamar: os Sa_prev dos instantes de deposição superam o final em +1,27; +0,46; +0,57 % em 4000 células (contra +0,03; +0,01; +0,01 % no controle f), e a decomposição fecha com o excesso a 0,02 ponto (quase uma identidade algébrica; seção 6.1), e não uma violação da lei. A leitura da r2, de que a RH completa só se verifica com φ constante, está retirada.
- `erro_diluicao` (6 casos, referência corrigida na r1): falha, classe **none [H3]**. A referência da matriz, ω0(1 − c_g), não é a forma fechada do saltfines; a forma fechada com φ constante é (1 − c_w − c_g)/(1 − c_w) e o modelo a segue a 2·10⁻⁵ quando φ é constante (controle f, `erro_diluicao_controle_f_N1000/N2000`, passa). A rodada completa desvia +0,024 a +0,041 (+0,037 a +0,044 em 4000 células) por acoplamento com φ sob H3: a forma com φ variável da seção 6.2 reduz o desvio a +0,005 a +0,006 e explica g1 (só finos, φ_a = 0,266, +0,18 a +0,21) e g2 (só dissolução, φ_a = 0,314, −0,06) a 0,6–1,4 %. O resíduo da forma aproximada ainda excede a tolerância de 0,005 (r3), de modo que a explicação é aproximada. O desvio não contradiz a lei do modelo com φ variável, logo não é classe M (rótulo alternativo, tão defensável quanto: M com causa identificada, como a matriz trata a H3 em V09; só rótulo). O json grava `classe = none` e `grupo = H3`, e a nota de cada linha traz a explicação. A versão r1 dizia "sem classe" sem a dedução.
- `erro_diluicao_fisico`: S0 classe C (c_g declarado, forma fechada 0,826 contra 0,9737), S1 none [H3] (a forma fechada fica 0,0023 do PHREEQC com c_w declarado, dentro de 0,005; a falha da rodada completa é o acoplamento com φ), S1g classe E em 2000 células (c_g de gás dilui mais que o inchamento: forma fechada 0,947) e aprovada em 1000 células por cancelamento (`none [cancelamento]`: a forma fechada fica −0,0266 da contraparte física e o acoplamento com φ soma +0,025). A contraparte S2 (c_w físico, φ constante) passa a 4·10⁻⁵.
- `Sa0_sobre_plato_cresce_com_refino` (3 conjuntos): classe D. Causa identificada na série (e): passo de tempo grosso para o tempo de secagem da célula 0 (∝ dx); o limite com dt → 0 (por inventário) não depende de dx a 0,3–0,4 %. O crescimento continua em 4000 células (+1,7 %).
- `lag_sobre_l_cry` (S0 e S1): sem classe. Erro de especificação da escala de comprimento (seção 6.5); o modelo reproduz a sua própria forma fechada v_dry·3,283·τ (0,93 a 1,19 em S0 e 0,93 a 1,08 em S1, incluindo l/20; a largura de S0 não converge em dx).
- `salt_err_max` e `salt_err_max_L100`: classe **S** [solver] desde 13/10/2026 (antes M [solver]), como em V07 (piso do Newton do pacote, tolerância de parada `snes_rtol = 1e-9` e `snes_atol = 1e-11`, não o esquema; o V07 mostrou com o patch P3 que o erro cai com a tolerância, e aqui a atribuição é por analogia). O máximo global passou a 1,15·10⁻¹¹ (domínio truncado de 720 células, r2; absoluto, com inventário 16,7 vezes menor) e o de L = 100 continua 1,22·10⁻¹² (`a_S0_N500`). Normalizado pelo inventário de L = 100 as rodadas truncadas passam (6,9·10⁻¹³). A classe M da regra da matriz foi substituída por S pela decisão D3 do autor; a causa é limitação de ferramenta (tolerância do Newton).

## 9. Desvios da especificação

1. **Patamar:** mediana em 1 ≤ x ≤ x_dry − 1 (definição de M4 e da série armazenada) em vez de média das células secas fora das 2 primeiras e da zona de atraso. A média está em `tabela_a.csv`; a diferença para a mediana é de 0,45 % em 125 células e 0,05 % em 2000 células em S0. A média na janela adotada dá law_ratio de 1.0124 a 1.0182 nas rodadas completas de 1000 e 2000 células, e a definição literal da matriz (média das células secas a partir da 3.ª até o início da zona de atraso), calculada na auditoria r2, dá 1,0119 a 1,0159: nenhuma das duas muda a decisão.
2. **Estado à frente:** o critério primário é a primeira célula com S_l > 0,6 a partir de i_dry; a regra de M4 é reportada em paralelo. O estado não é uniforme (seção 6.1), então a escolha move law_ratio e o erro de diluição.
3. **Largura da zona de atraso:** o critério como escrito foi mantido e falha; acrescentei a escala corrigida v_dry·3,283·τ (derivada na seção 4) como linha registrada, sem tolerância.
4. **Rodadas S0 nas malhas de (a):** S0 foi rerodado em 500, 1000, 2000 (e 4000, r2) células (e 125 na rodada de teste) para ter Y e ψ_l, que a série armazenada não guarda; o patamar reproduz o armazenado exatamente. S0 em 250 células não foi rerodado.
5. **Série (e)** (célula 0 isolada, varredura de dx e dt) não está na matriz; foi acrescentada para decidir a classe do crescimento de Sa(0)/patamar. A autonomia da célula 0 foi conferida contra as séries (d).
6. **Séries (b):** o último instante é PVI 0,35 (o histórico do v3 não é múltiplo de 0,02).
7. **Halita final da célula seca:** calculada por caminho de `REACTION` em 5 frações de salmoura × sem/com CO2; não reaproveitei D1/D3 de V07/V09. Deixa 1·10⁻⁵ da água inicial, e o resíduo (−2,4·10⁻⁵ a −2,5·10⁻⁵) é NaCl dissolvido, abaixo do critério de 5·10⁻⁵.
8. **Truncamento:** a pré-condição V02(d) não foi aguardada; foi conferida aqui (L = 6 contra L = 12, 4,35·10⁻¹³). Skin, k_glob e PVI não são calculados neste teste.
9. **Tolerâncias minhas** (linhas de consistência que a matriz não define): 5·10⁻⁴ nas razões de teto e na diluição PHREEQC, 1·10⁻⁹ na conservação de Na, 1·10⁻⁹ nas reproduções, e 1·10⁻⁸ no balanço da célula 0 (10 vezes o rtol do Newton, fixada depois de uma rodada piloto de 200 células que deu 9,9·10⁻¹⁰). `Sa0_sobre_plato_cresce_com_refino` usa r(2000) ≤ r(1000) ≤ r(500) sem tolerância.
10. **salt_err:** critério de 10⁻¹² avaliado literalmente em todas as rodadas; as linhas normalizadas são acréscimos.
11. **Série (e) rerodada na r1** com φ e inventário gravados (o Sa(0) coincide com o da primeira execução, diferença 0), para calcular o limite dt → 0 pelo inventário φ(Y + A) + Sa.
12. **Erro de especificação da referência de diluição (r1).** A matriz usa ω_a/ω0 = 1 − c_g como lei do modelo e como "reprodução exata do inchamento" pelo c_g aparente. A forma fechada do saltfines através do choque de gás é (1 − c_w − c_g)/(1 − c_w) (0,826087; 0,971410; 0,947120), confirmada por controle com φ constante (série f, 2·10⁻⁵). O critério passou a usar essa referência; a da matriz fica em `erro_diluicao_matriz` (`tabela_a.csv`). O c_g aparente reproduz o inchamento do PHREEQC exatamente só no teto fechado.
13. **Controles f, g1, g2 e S2** (r1): não estão na matriz; foram acrescentados para testar a forma fechada sem variação de φ e separar a origem da variação (seções 6.1 e 6.2). g1 e g2 existem em 500 e 1000 células (r1) e em 2000 e 4000 (r4), só S0 e S1; S2 só em 500. Os controles não alimentam critérios, exceto `erro_diluicao_controle_f_*` (|erro| ≤ 0,005).
14. **Sa(0) ≤ φ0 ω0:** o máximo é agora sobre todas as amostras de todas as rodadas (o texto anterior dizia isso, mas o cálculo usava menos); a série (e), com dt grosso de propósito, é incluída e reportada à parte na nota.
15. **Estado das precondições da escada (seção 2.7), revisto em 13/10/2026 (decisões do autor).** V01: `dpH_max_caminho` é informativo (D1; pH não usado aqui) e a razão de c_e da dolomita é classe C (não usada). V07: o `salt_err` é classe S (tolerância do Newton, demonstrada com o patch P3) e o início da cristalização como escrito é classe D (excesso que cai com dt; o início está no passo certo); nenhuma das duas reprova o teste para a regra 2.7 (D3), de modo que **as conclusões de sal deste teto não estão suspensas**. V02 e V03: reprovações de classe S (V02) e D (as três ordens pré-assintóticas do V03, que seguem a forma fechada); as comparações de frente são lidas com as ressalvas registradas no V02, no V03 e no V06 (D2). Nas versões anteriores deste item o V07 aparecia com falha de classe M e o V03 com falhas de classe E e none; a primeira foi corrigida pela revisão 6 do V07 e pelas decisões, e as do V03 são hoje 3 de classe D (`V03_damkohler/resultados/veredito.json`).

16. **Rodadas acrescentadas na r2** (não estão na matriz): 4000 células nas séries a e f (S0, S1, S1g; mesmo protocolo, dt_max = 20/N, sem P1 nem P2, 0 cortes) e τ = 0,05 com dx = l_cry/20 (720 células; S0, S1). Só registradas, fora dos critérios (os da matriz usam 1000 e 2000 células e l/5 e l/10).
17. **Critério de law_ratio aplicado como escrito.** Não criei critério novo de aprovação para o termo de fluxo da RH: as linhas `rh_fluxo_*`, `law_ratio_dk4_*` e `law_ratio_excesso_phi_dk4_*` são registradas (sem aprovação ou reprovação), porque a matriz não define tolerância para elas.
18. **Forma de ω com φ variável** (seção 6.2): aproximada, usada só como diagnóstico registrado (`erro_diluicao_H3_N*`), sem tolerância. O critério `erro_diluicao` mantém a referência de φ constante; a classe `none [H3]` é rótulo.
19. **law_ratio no tempo** (`law_ratio_vs_tempo.csv`): as amostras cuja janela de patamar (x_dry − 1; x_dry − 0,5) fica em x < 1 foram marcadas (`janela_valida = False`) e excluídas dos resultados e da figura 10.
20. **V_hal = 26,99436 cm³/mol** (pacote e `ancoras.json`) em vez de 26,9935 das convenções globais (3·10⁻⁵ relativo, sem efeito).
21. **Teste da RH no instante de passagem (r3):** não está na matriz. Foi acrescentado porque o critério de law_ratio, aplicado com o estado do instante final, não separa a lei da deriva temporal do estado à frente. É só registrado, sem tolerância (a matriz não define uma e não a criei depois de ver os dados). Depósito lido no Sa final em x_dry(t_n) ± 0,25, v_dry local por diferença central, amostras da janela do patamar (7 por rodada).
22. **Rótulos do veredito (r3):** as linhas `rh_fluxo_recuperado_dk4_*`, `law_ratio_excesso_phi_dk4_*` e `law_ratio_dk4_*` (r2) passaram do grupo "phi variavel" para "estado final (deriva)"; os valores não mudaram, mudou a leitura (ver 6.1). A nota de `erro_diluicao_fisico_N*`, que citava o valor do próprio conjunto no lugar de S1, foi corrigida; o texto do critério de `salt_err_max_L100` não cita mais os controles g (já excluídos do cálculo).
23. **Decisão do autor sobre γ_diss (09/10/2026, `00_mapas/DECISAO_AUTOR_gamma_diss.md`; redação corrigida na r4):** não altera nenhum resultado de V10, que não usa S3. As rodadas completas usam c_e = 0,015 e γ_diss = 0,042 do v3; pela decisão, c_e é volume de mineral dissolvido por volume de salmoura (cerca de 11 vezes o valor físico do V06) e o poro criado por volume de salmoura é c_eq/γ, fator de desagregação que é hipótese de modelo (classe E) fora do alcance do PHREEQC. A magnitude da variação de φ à frente da frente seca (φ_a +0,8 a +2,4 % na rodada completa e +1,6 % em g2 entre t = 3 e t = 9) é a dos parâmetros declarados e não foi comparada com a física do PHREEQC. A versão r3 ligava também a deriva de T_a à dissolução e, por ela, a c_e e a 1/γ; a auditoria r4 mostrou que isso não tem base nos dados (seção 6.1: em 4000 células a deriva está sobretudo em S_l,a, o mecanismo não foi isolado, os efeitos de finos e dissolução não são aditivos), e a ligação foi retirada: a deriva de T_a não é atribuída a c_e nem a 1/γ.
24. **Controles g1 e g2 em 2000 e 4000 células (r4):** não estão na matriz; 8 rodadas acrescentadas para responder à auditoria r4 (seção 4) com dados na malha de 4000 células em vez de extrapolar de 500 e 1000. Só registrados, sem critério novo. Linhas novas do veredito: `law_ratio_g*_N*`, `erro_diluicao_g*_N*`, `law_ratio_dk4_g*_N*`, `rh_hist_law_ratio_dk4_g*_N*` (2000 e 4000) e `rh_hist_deriva_Ta_aditividade_N*` (interação da deriva de T_a, 500 a 4000 células); 40 linhas no total, todas registradas. Contagem: 272 linhas, 41 aprovadas, 18 reprovadas, 213 registradas.

## 10. Achados para o autor do modelo

1. A RH do sal com o termo de fluxo, Sa_prev = T_a − F_a/v_dry, vale na rodada completa e no controle f nos três conjuntos (S0, S1, S1g) quando o patamar é comparado com o estado à frente do instante em que a frente passou (r3): law_ratio(t) em dk = 4 de 1,0011 a 1,0012 em 4000 células (controle f 1,0015 a 1,0016), cai à 1.ª ordem para 1, e a fração recuperada do termo de fluxo é 0,95 a 0,96 (0,96 no controle f). O critério da matriz (law_ratio ∈ [0,98; 1,02] com o estado final, aprovado nos seis casos) não verifica o termo de fluxo, que vale só 1,0–1,6 % de T_a no estado primário final, abaixo da tolerância de 2 %. O excesso de 1–2 % do law_ratio do estado final tem dois componentes: viés da célula primária dentro da camada numérica da frente seca mais erro O(dx) (no controle f cai para 1), e um excesso convergido de 1,4 % (S0) e 0,5 % (S1, S1g) fora da camada, que é a deriva temporal do estado à frente durante a formação do patamar: os Sa_prev dos instantes de deposição superam o final em +1,27; +0,46; +0,57 % (contra +0,03; +0,01; +0,01 % com φ constante), e a decomposição fecha com o excesso medido a 0,02 ponto percentual (quase uma identidade algébrica, seção 6.1; a evidência da lei é law_ratio(t) ≈ 1,001). T_a(dk = 4) cai 2,8 % (S0), 1,7 % (S1) e 1,8 % (S1g) entre t = 3 e t = 9 em 4000 células (0,2 a 0,3 % com φ constante), sobretudo na queda de S_l,a na frente (−3,0 % em S0 com 4000 células), cujo mecanismo não foi isolado: com g1 e g2 em 500 a 4000 células, a deriva total é maior só com dissolução (−1,7 % em S0, 4000 células) que só com finos (−0,2 %), mas em g2 ela passa por ω_a, os efeitos não são aditivos (interação de 50 % do efeito da rodada completa em S0 e 53 % em S1, 4000 células) e a composição muda com a malha; a deriva não é atribuída a c_e nem a 1/γ (desvio 23). Não há ultrapassagem de 2 % com o refino (4000 células: 1,0184; 1,0156; 1,0139). A coincidência de 0,973 com φ0 s_wr ω0 do v3 é de S0: com c_g = 0,16 o teto é 0,84 φ0 s_wr ω0 e o patamar 1,157 vezes esse teto; em S1 o patamar é 1,128 φ0 s_wr ω0 (0,012294/0,010903) e 1,158 do teto com diluição.
2. O fator de auditoria 1,996 não vale para o depósito: o depósito S0/S1 é 1,72 (razão de ω0 vezes (1 − c_g)). O CrossCheck de 10 % do pacote reprovaria esse fator se aplicado ao depósito.
3. A salinidade na região bifásica segue exatamente a forma fechada do saltfines, ω0(1 − c_w − c_g)/(1 − c_w) (0,97141 ω0 em S1; 2·10⁻⁵ em controle com φ constante), e não ω0(1 − c_g) como a matriz supunha. Na rodada completa o desvio de +0,02 a +0,04 (até +0,044 em 4000 células) vem do acoplamento com φ (finos retidos elevam ω, dissolução mineral o reduz; controles g1 e g2). Com a forma aproximada com φ variável deduzida na seção 6.2, ∂t ω ao longo da salmoura = −(b/a) ω ∂t φ/(φ S_l), o desvio cai a +0,005–0,006. Isto é efeito do acoplamento φ–concentração sob H3, não defeito da lei; não foi isolado por uma rodada com H3 desligada (não há como desligá-la sem editar o pacote).
4. O excesso da célula 0 é real (balanço fechado, 1,22–1,23× o patamar com dt → 0 pelo inventário), mas o valor reportado nas malhas de 1000 a 4000 células inclui 4 a 7 % de erro de passo de tempo em relação ao limite 1,234× (S0): dt_max proporcional a dx não basta porque dt_init e a rampa fixam os primeiros passos; para resolver a célula 0 o passo deve cair com dx.
5. Escala do atraso cinético: v_dry·ln-equivalente·τ (3,283 τ com τ_strand = τ/4), não uτ/φ0; a razão a l_cry é 0,43 a 0,53 e independe de τ (a documentação de comprimento deve citar a velocidade da frente).
6. O patamar não depende de τ_salt (+0,07 a +0,11 % de 0,2 para 0,05); τ_salt não precisa ser calibrado para o depósito, só a zona de atraso depende dele.
7. salt_err de 1e-12 é inatingível com a tolerância atual do Newton em parte das rodadas (1,2·10⁻¹² em 500 células de L = 100, 1,2·10⁻¹¹ em 720 células de L = 6 com dx = l_cry/20); sugiro documentar o piso.
8. O teto de célula fechada de S1 coincide com o do PHREEQC com CO2 em 8·10⁻⁶ (0,010617; 1,6·10⁻⁵ contra a halita do PHREEQC), e a diluição física v_b0/v_bCO2 = 0,97370 é igual a 1 − c_g aparente de S1 só nesse teto. No transporte a forma fechada com c_w = 0,08 é 0,97141 (0,23 % abaixo do PHREEQC) e com o c_w físico (S2) 0,97366 (4·10⁻⁵). S1g (c_g de gás) tem teto 2,3 % abaixo do PHREEQC.

## 11. Limitações

- O PHREEQC não tem escoamento nem salmoura móvel; a lei de RH é conferida contra a forma fechada do próprio saltfines e só o teto, a diluição e a halita final são conferidos contra o PHREEQC.
- law_ratio depende da escolha da célula à frente (variação de ≈ 1 % entre as duas regras e de 1 a 3 % ao longo de 40 células). O critério de 2 % é do tamanho do termo de fluxo da RH no estado primário final e confirma patamar ≈ T_a; o termo de fluxo é verificado pelo teste do instante de passagem (r3, só registrado, sem tolerância da matriz), com fração recuperada de 0,95 a 0,96 em 4000 células que ainda sobe com o refino (faltam 4 a 5 % do termo, 0,1 % de T_a). Em 4000 células law_ratio do estado final não passa de 1,02 (1,0184; 1,0156; 1,0139); malhas mais finas que 4000 não foram testadas. O excesso convergido de 1,4 % (S0) e 0,5 % (S1, S1g) do estado final é igual à deriva de Sa_prev durante a formação do patamar (a decomposição fecha a 0,02 ponto percentual, quase uma identidade algébrica); a decomposição da deriva em mecanismos vem de g1 e g2 em 500 a 4000 células (S0 e S1), mas só separa efeitos isolados: a interação (cerca de metade) e o mecanismo da queda de S_l,a na rodada completa não foram isolados, e H3 não pode ser desligada sem editar o pacote. O depósito é lido no Sa final em x_dry(t_n) ± 0,25 e o teste usa 7 amostras de 0,6 de tempo; law_ratio(t) varia entre as amostras de 1,0005 a 1,0015 em S0 com 4000 células (v_dry local por diferença central).
- A fração recuperada do termo de fluxo em S0 com dk = 8 (0,92 em 4000 células contra 0,98 no controle f; 0,78; 0,86; 0,92 de 1000 a 4000 células) converge mais devagar que em dk = 4 e que nos outros conjuntos; malhas acima de 4000 não foram testadas.
- Ficou aberta a pergunta de qual combinação de finos e dissolução baixa S_l,a na frente da rodada completa: a interação é cerca de metade da deriva de T_a (seção 6.1) e o mecanismo não foi isolado.
- A forma da diluição com φ variável é aproximada (integra ∂t φ ao longo da trajetória usando φ_a e S_l,a da célula à frente) e deixa um resíduo de +0,005 a +0,006 em ω/ω0, da ordem da tolerância do critério; foi conferida contra a rodada completa, f, g1 e g2 (g1 e g2 só S0 e S1, em 500 e 1000 células nas verificações; 2000 e 4000 só registradas). H3 não foi isolada por rodada. Controles g1 têm cortes de dt (2 a 3 por rodada).
- Cenário único (50 °C, 150 atm, NaCl puro); sem S2 (c_w físico), que muda a velocidade da frente.
- A largura da zona de atraso de S0 não converge em dx até l_cry/20 (0,1057; 0,0910; 0,0981 em l/5, l/10, l/20); a de S1 converge a ≈ 1 % (0,0755; 0,0769; 0,0775). A ordem de grandeza da escala v_dry·3,283·τ (0,93 a 1,19) vale, mas o valor fino em S0 tem incerteza de cerca de 10 %.
- O limite de Richardson do patamar de S1 e S1g, calculado com 500, 1000 e 2000 células, não foi confirmado pela rodada de 4000 (o patamar sobe 2·10⁻⁴ de 2000 para 4000); só a convergência a 0,1 % é conclusão robusta.
- Extrapolação τ → 0 linear, com quatro níveis de τ.
- O dt da série (e) vai só até 0,00125 (ordem observada 0,7–1,0); o limite 1ª ordem tem incerteza de ≈ 0,5 % no valor de Sa(0).
- Domínio truncado em L = 6, t = 9 para a série (c): o estado à frente tem só 0,9 a 1,9 unidades de comprimento até o contorno de saída.
- Conclusões de sal: a condição da regra 2.7 (V07 reprovado suspende as conclusões de sal) não se cumpre depois das decisões do autor de 13/10/2026: o salt_err do V07 é classe S e o início como escrito é classe D, e nenhuma reprova o teste (matriz, seção 9). O piso de salt_err do próprio V10 (1,15·10⁻¹¹; classe S, evidência atribuída) é limite de ferramenta e não altera as conclusões.

## 12. Histórico de revisão

### r1 (2026-10-07), após `resultados/auditoria_r1.md`

Itens materiais da auditoria e o que foi feito:

1. **Referência de diluição (5.1).** Aceito. Derivação conferida (RH de C e Y, M1 seções 1 e 1.1) e reproduzida por rodadas próprias: série f (φ constante, S0, S1, S1g × 500, 1000, 2000 células), com erro de +1,9·10⁻⁵ a +2,4·10⁻⁵ contra (1 − c_w − c_g)/(1 − c_w). `erro_diluicao` usa agora essa referência; a da matriz é registrada como erro de especificação (seção 9, item 12) e em `erro_diluicao_matriz`. As seis falhas deixam de ser classe M (sem classe: referência errada, depois acoplamento com φ). `erro_diluicao_fisico`: S0 C, S1 sem classe, S1g E. Reescritos o achado 3 e a frase sobre o c_g aparente (seções 6.2 e 10). Acrescentei os controles g1 e g2 (só finos, só dissolução), que mostram o acoplamento com φ em sinais opostos, e S2 em 500 células, para que a forma fechada com c_w físico fosse conferida contra o PHREEQC (4·10⁻⁵). Não derivei a forma fechada com φ variável.
2. **Atribuição do excesso de law_ratio a φ_a (5.2).** Aceito. Controle f: o excesso persiste com φ_a = φ0 exato (1,0168; 1,0118; 1,0090 em S0; 1,0204; 1,0151; 1,0148 em S1; 1,0151; 1,0134; 1,0113 em S1g). Removida a atribuição das seções 6.1 e 10 e das notas do veredito; a concordância "com φ0" é compensação. A origem fica não identificada. Acrescentei o diagnóstico no tempo (figura 10, `law_ratio_vs_tempo.csv`): em S0 o controle cai de 1,056 em PVI 0,06 para 1,009 em PVI 0,30. A aprovação em [0,98; 1,02] permanece, com margem de 0,001 a 0,007.
3. **Limite de Richardson (5.3).** Aceito. Sinal corrigido em `compara.py` (`ordem_richardson`): S1 0,0122882 (ordem 1,335), S1g 0,0120051 (ordem 1,271); `veredito.json`, `metricas.json` e a seção 6.1 regerados.

Itens menores:

- `Sa0_ate_phi0_omega0`: máximo agora sobre todas as amostras de todas as rodadas (0,715 e 0,818 sem a série e, iguais aos da auditoria; 0,919 e 0,981 com a série e, dt grosso). Passa.
- salt_err L = 100: o texto da seção 6.6 e o critério citam N ≥ 400 e o valor de `a_S0_N125` (1,31·10⁻¹²).
- Série (e): limite dt → 0 recalculado pelo inventário φ(Y + A) + Sa (rerodada com φ gravado; dispersão em dx cai de 0,67 e 0,69 % para 0,30 e 0,37 %; razão ao patamar 1,234 e 1,222).
- sens_τ: ressalva de que o valor tem a mesma ordem que a mudança por refino de dx; a conclusão < 2 % não muda.
- Razão dos fatores 1,7211 contra 1,7218: declarada como em parte coincidência (controle f: 1,709).
- Teto de S1: linha nova contra a halita do PHREEQC (+1,6·10⁻⁵) e declaração de que a comparação é quase tautológica.
- salt_err classe M: **discordo em parte.** Mantive M pela regra da matriz e por coerência com V07, que usa a mesma classe com a mesma ressalva; marquei o grupo como [solver] e escrevi que a causa é limitação de ferramenta (tolerância atol 1e-11 do Newton). Se o autor preferir classificar como ferramenta, a mudança é só de rótulo.

Arquivos novos ou alterados: `roda_saltfines.py` (séries f, g1, g2; série e grava φ e inventário), `roda_tudo.sh`, `compara.py`, `resultados/saltfines/f_*`, `g1_*`, `g2_*`, `resultados/tabela_f.csv`, `law_ratio_vs_tempo.csv`, `figuras/fig9_*.png`, `fig10_*.png`, `fig3` (linha de referência). As rodadas de controle da auditoria (`resultados/auditoria_r1/`) não foram usadas como dados do teste; as da série f as reproduzem (law_ratio 1,0168; 1,0118; 1,0204; 1,0151 e erro de ω de 2·10⁻⁵).

### r2 (2026-10-07), após `resultados/auditoria_r2.md`

Nota da r3: as conclusões desta rodada sobre a RH completa "só confirmada com φ constante" e sobre o "resíduo convergido que só existe com φ variável" foram retiradas na r3 (ver adiante e seção 6.1); o texto abaixo é o registro histórico da r2.

Itens materiais da auditoria e o que foi feito:

1. **O critério de law_ratio não verifica o termo de fluxo da RH (5.1).** Aceito, sem discordância. Calculei em `compara.py` (código próprio, independente do da auditoria) F_a/(v_dry T_a), patamar/T_a e a fração recuperada (T_a − patamar)/(F_a/v_dry) contra dk e a malha (`resultados/tabela_rh_dk.csv`, linhas `rh_fluxo_*`, figura 11). Os valores coincidem com os da auditoria nas malhas que ela usou (por exemplo S0 em dk = 4, 1000 e 2000 células: 0,28 e 0,11; controle f: 0,89 e 0,93). Acrescentei rodadas próprias de 4000 células (séries a e f; S0, S1, S1g) em vez de citar as da auditoria: S0 em dk = 4 dá −0,03 (controle f 0,95), S1 0,72 (0,95), S1g 0,65 (0,95). As seções 6.1, 8 (falhas e classificação), 10 (achado 1) e 11 foram reescritas: a tolerância de 2 % é do tamanho do termo de fluxo no estado primário (1,0 a 1,6 % de T_a), o critério confirma patamar ≈ T_a e não o termo de fluxo, a RH completa só é confirmada com φ constante, e na rodada completa não se verifica em S0 e se verifica a cerca de 70 % em S1 e S1g. A decisão do critério (aprovado, seis casos) não mudou, e não criei critério novo de aprovação para o termo de fluxo (as linhas são registradas).
2. **Origem do excesso de law_ratio (5.2).** Aceito. A atribuição "origem não identificada / não causado por φ / transitório" foi substituída pelo diagnóstico da seção 6.1: no controle f, viés da célula primária dentro da camada numérica da frente seca mais erro O(dx), e a lei converge para 1 (dk = 4: 1,0019; 1,0016; 1,0018 em 4000 células); na rodada completa, resíduo convergido fora da camada de 1,4 % (S0) e 0,5 a 0,7 % (S1, S1g), que só existe com φ variável (rodada completa menos controle f em dk = 4: +1,19; +0,43; +0,52 % em 4000 células). Confirmei com rodadas próprias de 4000 células, e estendi o resultado a S1 e S1g: o valor primário não passa de 1,02 (1,0184; 1,0156; 1,0139), então o item em aberto "pode passar de 2 %" foi retirado (malhas acima de 4000 não foram testadas). Uma diferença menor: para S1 e S1g o resíduo em dk = 4 com 4000 células é 1,0059 e 1,0070, um pouco acima do 1,004–1,005 que a auditoria estimou a partir de 2000 células. O argumento do transitório foi restrito às amostras com janela em x ≥ 1 (a janela de PVI 0,06 a 0,12–0,16 continha a célula 0; o 1,056 da r1 era o excesso da entrada). Com as janelas válidas só o controle f de S0 decai (1,0142 a 1,0092 em 1000 células); as demais séries oscilam sem tendência.

Itens menores:

- salt_err (6.6): a frase "N ≥ 800, 2,9·10⁻¹⁴" foi restrita às séries a, b, d de 800 a 2000 células; incluí os valores dos controles f e das rodadas de 4000 células (S1 6,3·10⁻¹³). A rodada nova de 720 células (l/20) tem salt_err absoluto de 1,15·10⁻¹¹ no domínio truncado, o novo máximo global (normalizado, 6,9·10⁻¹³, passa). Classe M [solver] mantida, como na r1: discordo em parte do rótulo mais severo que o necessário, mantido pela regra da matriz e por coerência com V07; é só rótulo.
- `erro_diluicao` (rodada completa): a auditoria derivou a forma com φ variável; refiz a dedução (seção 6.2, equação exata na região bifásica e forma aproximada ao longo da trajetória), implementei-a em `compara.py` e registrei o resíduo (+0,005 a +0,006 em 1000 a 4000 células, `erro_diluicao_H3_N*`). A classe passou a `none [H3]`. Escolhi esse rótulo e não E porque a definição de E da matriz (efeito que o PHREEQC tem e o saltfines não) não se aplica; a matriz trata artefatos de H3 com causa identificada como M em V09, e deixei essa leitura alternativa escrita na seção 6.2 e em 8.
- `erro_diluicao_fisico` S1g 1000 células: classe `none [cancelamento]` no veredito, e S1 `none [H3]`.
- Tabela do fator (6.3): linha de 500 células preenchida (RH 1,7265, −0,36 %); linha de 4000 células acrescentada (1,7194; RH 1,7147; +0,28 %).
- Zona de atraso (6.5): rodadas novas com dx = l_cry/20 (720 células, τ = 0,05, S0 e S1). A largura de S0 não converge em dx (0,1057; 0,0910; 0,0981 em l/5, l/10, l/20); a de S1 converge a cerca de 1 %. O critério largura/l_cry segue reprovado e a conclusão sobre a escala v_dry·3,283·τ não muda. sens_τ: S1 (+0,07 %) passa a ser maior que a mudança por dx (−0,01 %, −0,02 %); S0 continua não resolvido.
- V_hal: declarado 26,99436 cm³/mol (pacote) contra 26,9935 das convenções globais (seção 4 e desvio 20).
- Série armazenada de S0 com 250 células: citada na seção 6.1; não foi rerodada.

Achados novos desta revisão: (i) o patamar de S1 e S1g em 4000 células (0,012296; 0,012014) fica acima do de 2000 e o limite de Richardson (0,0122882; 0,0120051) calculado com 500–2000 células não é confirmado (a ordem observada com 1000–2000–4000 é indefinida), de modo que ordem e limite não são conclusões robustas; (ii) Sa(0)/patamar continua a crescer de 2000 para 4000 células (+1,7 % nos três conjuntos), coerente com a classe D (passo de tempo na célula 0); (iii) em 4000 células o erro de diluição sobe a +0,037 a +0,044 porque φ_a continua a diminuir, e a forma com φ variável o acompanha.

Arquivos novos ou alterados: `compara.py` (tabela e linhas `rh_*`, H3, 4000 células, l/20, janela válida do tempo), `roda_r2.sh`, `roda_r2b.sh`, `resultados/saltfines/{a,f}_{S0,S1,S1g}_N4000.*`, `resultados/saltfines/c_{S0,S1}_tau0.05_div20.*`, `resultados/tabela_rh_dk.csv`, `law_ratio_vs_tempo.csv` (coluna `janela_valida`), `veredito.json/.md`, `metricas.json`, `figuras/fig11_rh_fluxo_vs_dk.png`, `fig10` (só janelas válidas), `fig2`, `fig5` (novas malhas). Os scripts e saídas da auditoria (`resultados/auditoria_r2/`) não foram usados como dados do teste; as rodadas de 4000 células da auditoria foram reproduzidas por rodadas próprias (salt_err 3,6·10⁻¹⁴ em S0, 5,7·10⁻¹⁵ no controle f, iguais às da auditoria, 0 cortes; o último perfil de S0 em 4000 células coincide com o da auditoria com diferença 0 em Sa, S_l, Y e φ).

### r3 (2026-10-09), após `resultados/auditoria_r3.md`

A auditoria r3 recalculou todas as métricas relatadas (seção 4 dela) e confirmou as aprovações e reprovações da matriz (41 aprovadas, 18 reprovadas; com as linhas novas, 173 registradas em vez de 133). Não rodei o saltfines: tudo parte dos `npz` e `json` gravados, e nenhum arquivo do pacote, da bateria ou dos resultados armazenados foi alterado.

Item material da auditoria e o que foi feito:

1. **A conclusão "a RH completa só é confirmada com φ constante" está errada (seção 5 da auditoria).** Aceito, com uma ressalva de formulação (adiante). Implementei `rh_historia` em `compara.py`, com código próprio (não usei os scripts da auditoria): depósito final em x_dry(t_n) contra T_a(t_n) − F_a(t_n)/v_n, dk = 2, 4 e 8, v_dry local por diferença central, amostras da janela do patamar. Registrei law_ratio(t), a fração recuperada, F_a/(v T_a) e depósito/T_a nos instantes de passagem, a variante pontual em x, a deriva de T_a(dk = 4) e a deriva de Sa_prev, por série (a, f e os controles g1, g2), conjunto e malha (`tabela_rh_historia.csv`, `rh_historia_amostras.csv`, linhas `rh_hist_*` do veredito, figura 12). Os números coincidem com os da auditoria: law_ratio(t) em dk = 4 de 1,0123; 1,0048; 1,0023; 1,0011 (S0, 500 a 4000 células), 1,0132 a 1,0012 (S1), 1,0126 a 1,0011 (S1g); fração recuperada 0,95; 0,96; 0,96 em 4000 células (S1 em 2000 células: 0,9347, arredondado 0,93 aqui e 0,94 na auditoria); deriva de T_a −2,8; −1,7; −1,8 % (rodada completa) e −0,3; −0,2; −0,2 % (controle f) em 4000 células; exemplo do "paradoxo" (S0, 4000 células, t = 3,6: depósito 0,021165 contra T_a 0,021743; a auditoria cita 0,021744).
2. **Reescritas** as seções 6.1 (nova leitura, tabelas do instante de passagem e do excesso, "paradoxo" retirado), 8 (bullets de `law_ratio` e `erro_diluicao`), 10 (achado 1; achado 4 de 5 % para 4 a 7 %), 11 (segundo e terceiro itens) e 4 (definições). As frases da seção 5.3 da auditoria foram retiradas; a frase "o critério não pode testar o termo de fluxo" foi restrita à comparação com o estado primário final. A decisão de `law_ratio` (aprovado, seis casos) não mudou.
3. **Reclassificação dos rótulos do veredito.** As linhas `rh_fluxo_recuperado_dk4_*`, `law_ratio_excesso_phi_dk4_*` e `law_ratio_dk4_*` deixaram o grupo "phi variavel" (que atribuía o excesso à falha da lei sob φ variável) e passaram a "estado final (deriva)", com notas que remetem ao teste do instante de passagem; os valores são os mesmos. As notas de `law_ratio_N1000/N2000` foram reescritas. Nenhuma linha mudou de aprovada para reprovada ou o contrário.

**Verificação da formulação da auditoria antes de adotá-la.** A auditoria pede escrever que "esta deriva [de T_a] é a origem do excesso de law_ratio da rodada completa". Os dados confirmam o diagnóstico, mas a grandeza que fecha a conta é a deriva de Sa_prev = T_a − F_a/v_dry, e não a de T_a sozinha: em S0 com 4000 células a média de T_a nos instantes de deposição supera T_a final em 2,26 %, enquanto o excesso medido (law_ratio do estado final dividido pelo do instante de passagem, menos 1) é 1,26 % e a deriva de Sa_prev é 1,27 %, porque o termo de fluxo relativo F_a/(v T_a) cai de 2,3 para 1,3 % no mesmo intervalo e compensa cerca de metade. A decomposição do excesso pela deriva de Sa_prev fecha a 0,02 ponto percentual (quase uma identidade algébrica, ver r4) em 2000 e 4000 células nos três conjuntos, e o controle f dá 0,00 a 0,06 % nos dois lados. Usei, portanto, a formulação com Sa_prev, e a de −2,8; −1,7; −1,8 % para T_a (primeira amostra contra o final, dk = 4, 4000 células) como medida de deriva. A auditoria diz também que "φ (e ω) à frente evolui no tempo": a decomposição (S0, 4000 células, t = 3 a 9, dk = 4) mostra φ_a +1,1 %, ω_a −0,9 %, S_l,a −3,0 % e ψ_l,a −53 %, de modo que, em 4000 células, a queda de T_a está sobretudo em S_l,a (a r3 acrescentava "que muda quando φ muda" e "domina a dissolução"; frases retiradas na r4 por não terem base nos dados, ver r4); nos controles de 1000 células a deriva de T_a é de −0,7 a −0,8 % só com finos (g1) e de −2,0 a −2,1 % só com dissolução (g2), contra −2,4 a −3,1 % na rodada completa, mas em g2 ela passa por ω_a e os efeitos não são aditivos. No controle f a deriva de T_a (−1,8; −0,9; −0,7; −0,3 % em S0 de 500 a 4000 células) também cai com o refino, isto é, é em parte erro de discretização, e a frase "−0,2 a −0,3 %" vale só para 4000 células.

Itens menores da auditoria:

- Nota de `erro_diluicao_fisico_N*`: o modelo de texto trocava o valor de S1 pelo do próprio conjunto. Corrigido; cada nota dá a distância da forma fechada do próprio conjunto ao PHREEQC com a classe e, à parte, a de S1 (forma fechada menos PHREEQC = −0,0023 sob c_w = 0,08).
- Critério de `salt_err_max_L100`: retirado "g" do texto (o cálculo já excluía os controles g; a tupla de prefixos em `compara.py` também foi limpa, sem mudar o valor 1,22·10⁻¹²).
- Achado 4: harmonizado com a seção 6.4 (4 a 7 %).
- `erro_diluicao` como `none [H3]`: acrescentado em 6.2, 8 e na nota do json que o resíduo da forma aproximada (+0,0055 a +0,0061) ainda excede 0,005, que a explicação é aproximada e que a leitura M com causa identificada é igualmente defensável (só rótulo).
- `veredito.json` com `classe = none` e `grupo = H3`: a nota de cada linha de `erro_diluicao_N*` traz agora "CLASSE none [H3]" com a explicação. Não mudei a classe (a auditoria não a exige); decisão de rótulo fica com o autor.
- 500 células, estado primário de S0 em dk = 0 com F_a/(v T_a) = 0,24 %: acrescentado em 6.1 (confere com `tabela_a.csv`).

Achado novo desta revisão (redação corrigida na r4): a decisão do autor sobre γ_diss (09/10/2026) não altera nenhum resultado de V10 (S3 não é usado). A r3 dizia que a deriva do estado à frente era "dominada pela dissolução mineral" e, por isso, dos parâmetros c_e = 0,015 e 1/γ (hipótese de modelo de classe E); a auditoria r4 mostrou que essa ligação não tem base nos dados, e foi retirada (seção r4 e desvio 23).

Arquivos novos ou alterados: `compara.py` (`rh_historia`, linhas `rh_hist_*`, notas e grupos, figura 12, título da figura 11), `resultados/tabela_rh_historia.csv`, `resultados/rh_historia_amostras.csv`, `resultados/veredito.json`, `veredito.md`, `metricas.json` (chave `rh_historia`), `figuras/fig11_rh_fluxo_vs_dk.png`, `figuras/fig12_rh_instante_de_passagem.png`, `LEIAME.md`. Os scripts e saídas da auditoria (`resultados/auditoria_r3/`) não foram usados como dados do teste.

### r4 (2026-10-09), após `resultados/auditoria_r4.md`

A auditoria r4 recalculou todas as métricas da r3 (todas concordam, inclusive a contagem 232: 41/18/173 e a identidade veredito.json × veredito.md × tabela do LEIAME) e deu os itens materiais anteriores por resolvidos. Restou um item material, a atribuição da deriva de T_a a mecanismos.

Item material e o que foi feito:

1. **A atribuição da deriva de T_a (seção 4 da auditoria).** Aceito integralmente. Conferi os números da auditoria com `compara.py` (linhas `deriva_dk4` de `tabela_rh_historia.csv`): em g2 (1000 células, S0) S_l,a −1,06 % e ω_a −2,59 %, contra −0,90 % de S_l,a no controle f; em g1 S_l,a −4,86 % com ω_a +8,56 %; interação −1,07 pp em S0 e −0,53 pp em S1 (1000 células); composição da rodada completa em S0 de ω_a −3,13 % (500) a −0,87 % (4000). Todos coincidem. Reescrevi as passagens listadas (seção 6.1, "A deriva do estado à frente"; seção 10, achado 1; seção 12, r3 "Achado novo" e o item 1 da r3; desvio 23; nota de `rh_hist_deriva_Ta_dk4_*`; seção 11; relatório), retirei "que muda quando φ muda" e limitei "domina a dissolução" ao inventário total dos controles isolados. A auditoria observava que a atribuição em 4000 células pedia g1 e g2 nessa malha, uma rodada nova a critério do autor; como o custo era baixo (8 rodadas, 2 a 25 minutos cada), rodei-as (desvio 24, `roda_r4.sh`). Resultado em 4000 células: o padrão de g2 se mantém (a deriva passa por ω_a, −2,6 % em S0, com S_l,a −0,65 %), g1 mantém S_l,a −5,2 % compensado por ω_a +10,7 %, e a interação é −1,21 pp em S0 (50 % do efeito da rodada completa sobre o controle f) e −0,78 pp em S1 (53 %). A atribuição em 4000 células continua não isolada: nenhum controle isolado reproduz a queda de S_l,a da rodada completa (−3,0 % em S0). Nenhum número já reportado, nenhuma aprovação e nenhuma reprovação mudou; o aumento de 232 para 272 linhas é só de linhas registradas (40 novas). Nada foi ajustado para passar.

Itens menores da auditoria:

- "Coincide a 0,02 ponto" entre o excesso do estado final e a deriva de Sa_prev: aceito. Deduzi a identidade algébrica (com depósito uniforme, o excesso é a média harmônica dos Sa_prev de passagem sobre o final) e reescrevi "verifica/coincide" como "a decomposição fecha" em 6.1, 8, 10, 11, na nota de `rh_hist_excesso_final_*` e na r3; a evidência da lei é law_ratio(t) ≈ 1,001. O valor numérico de 0,001 ponto é da auditoria (`recalc_r4.txt`); não o recalculei.
- Achado 1 da seção 10: sinal e verbo corrigidos ("os Sa_prev dos instantes de deposição superam o final em +1,27; +0,46; +0,57 %").
- Referência "desvio 17" em 6.1 trocada por 21.
- Máximo de law_ratio(t) em g1 e g2 corrigido para 1,0076 (1000 células; com 2000 e 4000 células o intervalo continua 0,9996 a 1,0076).
- "2,3 a 3,6 % de T_a" separado: média por amostras de 2,3 a 2,9 % na rodada completa (1,7 a 3,4 % por amostra em 4000 células) e 3,6 % no controle f (3,4 a 3,8 %), de `rh_historia_amostras.csv`.
- Fração recuperada em S0 com dk = 8 (0,92 contra 0,98 do controle f; 0,78; 0,86; 0,92 de 1000 a 4000 células): escrita explicitamente em 6.1 e na seção 11.

Contagem do veredito: 272 linhas, 41 aprovadas, 18 reprovadas, 213 registradas (133 na r2, 173 na r3). A tabela da seção 8 foi regerada de `veredito.md` e confere linha a linha.

Arquivos novos ou alterados: `roda_r4.sh`, `resultados/saltfines/{g1,g2}_{S0,S1}_N{2000,4000}.*`, `roda_r4.log`, `jobs_r4.txt`, `compara.py` (loops de g1 e g2 em 2000 e 4000 células, aditividade da deriva, figura 13, notas), `resultados/tabela_deriva_aditividade.csv`, `tabela_rh_historia.csv`, `rh_historia_amostras.csv`, `veredito.json`, `veredito.md`, `metricas.json` (chaves `deriva_aditividade`, `rh_historia`), `figuras/fig13_deriva_decomposicao.png`, `LEIAME.md`. Os scripts e saídas da auditoria (`resultados/auditoria_r4/`) não foram usados como dados do teste, só como conferência.

### Decisões do autor (13/10/2026)

Origem: `00_mapas/DECISAO_AUTOR_escada.md` (D2, D3) e matriz, seção 9. Reexecução: só `compara.py`; nenhuma simulação foi refeita e nenhum valor, critério ou resultado de aprovação mudou (comparação dos `veredito.json` antes e depois: só a classe e a nota das duas linhas abaixo).

| Mudança | Onde |
|---|---|
| `salt_err_max` e `salt_err_max_L100`: classe M [solver] → **S** [solver]; `passou = não` inalterado; evidência **atribuída** (por analogia com o V07, onde o P3 demonstrou a causa) | `resultados/veredito.json`, `veredito.md`, tabela da seção 8 (`comum/aplica_decisoes.py`) |
| Atribuição do piso ao `snes_atol` (6.6, desvio, nota de `compara.py`) trocada pela tolerância de parada do Newton (`snes_rtol` e `snes_atol`) | seção 6.6, desvios, `compara.py` |
| Desvio 15 (precondições da escada): V07 deixa de ter falha M; as falhas do V03 são 3 de classe D (e não "E e none"); conclusões de sal sem suspensão | seção 9, desvio 15; seção 11 |
| Classes e diluição (none [H3]), célula 0, zona de atraso: inalteradas | tabela da seção 8 |

Efeito: o V10 não reprova a regra 2.7 (nenhuma falha M); suas conclusões de sal e as comparações de frente deixam de estar condicionadas, com as ressalvas de D2. A auditoria vinculante (r5) é anterior e não cobre esta revisão.
