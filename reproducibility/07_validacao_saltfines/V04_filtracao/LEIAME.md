# V04 — Filtração profunda de finos (F3): lei discreta exata e viés λ·dx (N2)

Teste V04 da matriz de validação (`00_mapas/MATRIZ_VALIDACAO.md`, seção V04; `matriz_validacao.json`, entrada `V04`). Data da execução: 2026-10-07; classe do balanço de finos e escada revistas em 2026-10-13 (decisões do autor, seção 12). Todo número citado está em `resultados/` (o arquivo é indicado entre parênteses); a tabela de veredito da seção 7 é gerada de `resultados/veredito.json` por `compara.py`.

## 1. Objetivo

Verificar a lei de captura de finos do saltfines, `ret_fines = g_pore·λ_fines·lam_amp·|u|·ψ_fines·P`, com o par transporte–retenção P/Sf, em salmoura monofásica (sem gás, sem sal cristalizado, sem dissolução, sem destacamento):

- (a) o perfil permanente do saltfines segue a lei discreta `P_i = P_{i−1}/(1 + g_i·λ·lam_amp,i·dx)` para qualquer dt, e o erro contra `c0·exp(−λx)` é espacial, de 1ª ordem em λ·dx;
- (b) com `b_λ > 0` (`lam_amp = 1 + b_λ(Sa+Sf)/φ0`), o saltfines converge para a solução do PHREEQC da mesma lei não linear;
- (c) qual o viés no comprimento de penetração dos resultados armazenados (λ = 0,5; 800 células no v3).

Este é um teste código contra código: o PHREEQC resolve uma lei de taxa escrita em BASIC (`RATES`), sem física de partículas. Ele verifica a forma da equação, o balanço e o acoplamento `lam_amp`, não os valores físicos de λ_fines e b_λ.

## 2. Lado PHREEQC

Entradas em `pqi/` (ASCII puro; `00_ferramentas/checar_pqi.py` aprovou todas, ver `resultados/checagem_pqi.json`), geradas por `gera_f3.py`:

| Arquivo | Conteúdo |
|---|---|
| `F3_bateria_copia.pqi` | cópia fiel de `05_finos_e_troca_ionica/F3_filtracao_profunda.pqi`; só a linha `DATABASE` foi trocada (ponte com a bateria) |
| `v04a_F3_N{40,80,160,320}.pqi` | F3 linear: L = 2 m, λ = 2 m⁻¹ (λL = 4), v = 1 m/d, c0 = 0,1 g/kgw, dx = L/N (λ·dx = 0,1; 0,05; 0,025; 0,0125), 2N shifts (2 PV), 50 °C, 150 atm, NaCl 2,5568 mol/kgw, `pitzer.dat` |
| `v04b_filtracao_amplificada_N{40,80,160,320}.pqi` | taxa `-lam*vel*c*(1 + B*M)*TOT("water")*TIME`, `M = M/TOT("water")` (reagente retido por kgw), B = 500, c0 = 1·10⁻⁴ g/kgw, `-tol 1e-12` |
| `v04b_sens_tol{1e-10,1e-14}_N{40,160}.pqi` | variante amplificada com outros `-tol` (sensibilidade) |

Diferenças em relação ao F3 da bateria (também listadas no cabeçalho de `gera_f3.py`): malha N = 40–320 (a bateria tem N = 40); cenário do saltfines (50 °C, 150 atm, NaCl 2,5568 mol/kgw; a bateria usa 60 °C, 148,04 atm, 2 m; o pseudo-soluto Fn não tem química, e o resultado é idêntico, ver seção 6.1); sem a segunda simulação (V2, com dispersão) nem `USER_GRAPH`; `USER_PUNCH` com colunas brutas e `-high_precision true`; saída a cada 0,1 PV (`-punch_frequency N/10`) e impressão de células desligada (com `-print_frequency 1` o `.pqo` de N = 320 teria dezenas de milhões de linhas); sem os `COPY` de armazenamento.

Execução: `roda_phreeqc.py` (CLI 3.8.6, `pitzer.dat` md5 `0cb9cd2a566e256ff616982e5f2c2169`, diretório temporário por rodada, via `comum.vcomum.run_pqi`). O único aviso do PHREEQC é o esperado ("Database file from DATABASE keyword is used; command line argument ignored"). A rodada mais longa (N = 320) levou 18–53 s conforme a carga da máquina (`resultados/resumo_phreeqc.csv`).

## 3. Lado saltfines

`roda_saltfines.py` (cabeçalho lista tudo). Pacote não editado.

**Params alterados** em relação a `Params()`:

| Bloco | Alterações |
|---|---|
| a (linear) | `c_inlet = 0`, `chi_gas_fines = 0`, `lambda_fines = 0.04`, `b_lambda = 0`, `sigma_ai = 0`, `alpha_diss = 0`, `c_e = 0`, `mesh_cells = N` ∈ {40, 80, 160, 320}; `dt_init = dt_max = dt` (`fixed_dt_params`) com `dt = Cr·φ0·dx/u`, Cr ∈ {0,5; 1} |
| b (amplificado) | idem, com `b_lambda = 500` |

Mantidos: `domain_length = 100` (λL = 4), `porosidade = 0,30`, `u_darcy = 1` (1 PV = 30 unidades de tempo), `omega_0 = 0,13`, `c_s`, `c_g`, `c_w`, `tau_salt` etc. do padrão.

**Patches de tempo de execução** (`harness_saltfines.py`): somente P1, `build_model(p, inlet={'P': G_in})`, com `G_in = 1e-6` (bloco a) e `1e-4` (bloco b). P2 não é usado: o estado inicial uniforme do pacote (P = Sf = 0) já é o desejado. Nenhum patch no solver nem nas equações.

**Marcha:** `run_fixed` com dt fixo; as 16 rodadas têm `n_cuts = 0`. Bloco a até 4 PV (pontos de verificação em 1,5; 2; 3 e 4 PV); bloco b até 2 PV (0,5; 1; 1,5 e 2 PV). Registro a cada passo (`Probe`, erro das equações reconstruídas, resíduo de Newton). Dois processos Firedrake em paralelo (um por bloco), `OMP_NUM_THREADS=1`.

**O que o saltfines realmente resolve nesta configuração.** O sal cristalizado fica inerte (A = Sa = 0: Y ≤ ω0 < c_s) e C, M, D, N ficam identicamente nulos (`campos_inertes_bloco_a/b`). Y **não** é constante: a entrada de Y é 0 (água doce), então Y é um traçador passivo que desloca a salmoura inicial; ele não entra em q, φ nem g_pore. As equações efetivas por célula são

```
(φ_n P_n − φ_o P_o)/dt + u (G_n − G_up)/dx + g_n·λ·lam_n·u·G_n = 0
(Sf_n − Sf_o)/dt = g_n·λ·lam_n·u·G_n
G = ψ_fines·P,   ψ_fines = 1/S_l = 1/(1 − P)   (A = 0, C = 0, χ_fines = 0)
φ = φ0 − Sf,  g = (φ − φ_min)/(φ0 − φ_min),  lam = 1 + b_λ·Sf/φ0
```

Duas consequências, ausentes da forma simplificada da matriz, mas presentes no código: (i) o volume dos finos em suspensão sai de `q = 1 − A − P`, logo o portador é `ψ = 1/(1 − P)` e o P1 impõe o **fluxo** `G = ψP` na entrada; (ii) `φ` cai com `Sf` e entra na acumulação `φP`.

## 4. Mapeamento

| saltfines | PHREEQC | Fórmula |
|---|---|---|
| P (por volume poroso) | c (por kgw; 1 kgw = poro da célula) | P ↔ c; no regime linear G ↔ c |
| Sf (por volume total) | φ0·M_ret, M_ret = `KIN("Fines_ret")/TOT("water")` | Sf = φ0·M_ret |
| `lam_amp = 1 + b_λ·Sf/φ0` | `1 + B·M_ret` | B = b_λ = 500 |
| λ_fines = 0,04 (comprimento do modelo) | λ = 2 m⁻¹ | casam λ·L = 4 e λ·dx (N células iguais em ambos) |
| tempo `t` (u = 1, φ0 L = 30) | shifts (v·dt = dx) | 1 PV = 30 unidades = N shifts |
| célula i | face de saída x = i·dx (i ≥ 2) | PHREEQC imprime o valor da face de saída; a célula 1 recebe meio passo de cinética (c₁ = c0·exp(−λdx/2), confirmado a 2·10⁻¹², `phreeqc_celula1_meio_dx`) |

Fórmulas fechadas usadas (todas conferidas numericamente):

- regime permanente discreto: `G_i = G0·Π_j (1 + g_j·λ·lam_j·dx)⁻¹`; com g = lam = 1, `G_i = G0 (1+λdx)^−i`;
- razão de saída `R_out = P_N/(c0·e^{−λL}) = (1+λdx)^{−N}·e^{λL}` (1,2063 em N = 40);
- comprimento de penetração `L_p = −1/(inclinação de ln G contra x) = dx/ln(1+λdx)`, viés `λdx/ln(1+λdx) − 1` em relação a 1/λ;
- atraso de chegada da célula i no esquema (momento de 1ª ordem da resposta ao degrau, g = 1): `τ_i = i·φ0·dx/(u(1+λdx))`, confirmado a 10⁻¹⁵ por `ref_dg0.py`; o contínuo dá `i·φ0·dx/u`, ou seja, o atraso discreto é menor por 1/(1+λdx);
- retenção: `Sf_i(T) = g_i·λ·u·G_i·(T − τ_i)`.

**Reimplementação independente** (`ref_dg0.py`, numpy puro, sem Firedrake nem o pacote): resolve o sistema 2×2 (P, Sf) de cada célula por Newton com Jacobiana analítica, com os mesmos fechamentos (φ, ψ, g, lam), e uma versão `ideal=True` com ψ = g = 1, φ = φ0. Serve para separar o erro de código do efeito dos fechamentos.

## 5. Como reproduzir

```
export OMP_NUM_THREADS=1
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V04_filtracao
PY=/home/labmec/Documentos/venv-firedrake/bin/python
$PY gera_f3.py                          # pqi/ (ASCII, checar_pqi)
$PY roda_phreeqc.py                     # ~2 min (CLI 3.8.6)
$PY roda_saltfines.py --bloco a &       # ~12 min com a máquina carregada (8 rodadas)
$PY roda_saltfines.py --bloco b &       # ~8 min (8 rodadas)
wait
$PY compara.py                          # ~20 s: métricas, veredito.json, figuras, tabela da seção 7
```

Os dois blocos do saltfines rodam em dois processos (máximo permitido). Nota de procedimento: uma primeira tentativa foi interrompida de fora (um `pkill` de outro processo casou com o nome `roda_saltfines.py`); as rodadas N = 320 do bloco a e Cr = 1 do bloco b foram refeitas com o mesmo script chamado por links simbólicos de outro nome, após fixar `AQUI` no script. O código é o mesmo; o campo `meta.script` dessas rodadas mostra o caminho do link.

## 6. Resultados

### 6.1 Ponte com a bateria e PHREEQC linear

- F3 da bateria rerodado no CLI: saída/c0 = 1,8316·10⁻² (CSV da bateria 1,8316·10⁻²; e⁻⁴ = 1,83156·10⁻²) e massa retida em 2 PV de 6,98866 g, iguais ao CSV a 10⁻⁴ (`ponte_bateria.json`).
- Mesma entrada em 50 °C/150 atm/2,5568 m, N = 40: diferença ≤ 3,7·10⁻⁵, que é a precisão de impressão (5 algarismos) da cópia fiel da bateria (`ponte_cenario_independente`).
- Faces do PHREEQC contra `e^{−λ·i·dx}`: 4,1·10⁻⁹ (N = 40), 1,7·10⁻¹⁰, 7,3·10⁻¹², 3,7·10⁻¹⁰ (N = 320); critério 5·10⁻⁵ (`a_phreeqc_por_malha.csv`). Retido por célula contra `(n−i+1)·c0·e^{−λ(i−1)dx}(1−e^{−λdx})`: ≤ 2,8·10⁻⁹. O PHREEQC tem R_out = 1 em todas as malhas, ou seja, não tem erro espacial na lei linear.

### 6.2 (a) Lei discreta do saltfines

Figuras: `figuras/fig1_perfis_permanentes.png`, `figuras/fig2_Rout_e_transiente.png`.

![perfis](figuras/fig1_perfis_permanentes.png)
![R_out e transiente](figuras/fig2_Rout_e_transiente.png)

- **Razão de saída.** R_out medido (G_N/(G0·e^{−λL}), 4 PV): 1,20636; 1,10164; 1,05043; 1,02512 para N = 40–320, idêntico nos dois Cr (diferença ≤ 10⁻¹³ em G/G0, `a_cr_independencia.csv`). A lei dá 1,20634 em N = 40 (+20,6 % da bateria). Ordem de R_out − 1 em λ·dx: 1,022; 1,011; 1,005 (critério 1,00 ± 0,05).
- **Comprimento de penetração.** L_p·λ = 1,04921; 1,02480; 1,01245; 1,00624, iguais ao viés analítico `λdx/ln(1+λdx)` a 2,8·10⁻⁶ (esse resto é o efeito de g, ver abaixo).
- **Retenção.** `Sf_i/[g·λ·u·G_i·(T − τ_i)] − 1` ≤ 9,7·10⁻⁶ em 4 PV (a tolerância de 10⁻⁴ cobre a variação de g no tempo).
- **Independência de Cr.** Perfis permanentes de Cr = 0,5 e 1 iguais a 7,9·10⁻¹⁴ (critério 10⁻¹⁰): o erro é puramente espacial.
- **Código.** Os resíduos por passo das equações completas de P e Sf (φ, ψ, g, lam reconstruídos a partir dos campos) ficam em ≤ 2,3·10⁻¹³ para t ≥ 1,5 PV (critério 10⁻¹²); incluindo o primeiro passo chegam a 9·10⁻¹² (a) e 3,5·10⁻¹⁰ (b), valores que seguem a tolerância do Newton do pacote (`snes_atol = 1e-11` sobre resíduo escalado). A reimplementação independente reproduz P a 9·10⁻¹⁴·G0 e Sf a 1,1·10⁻¹¹ (relativo ao máximo) em todos os pontos e rodadas, e R_out e L_p a 6·10⁻¹⁴ e 1,2·10⁻¹⁴.
- **Balanço de finos.** `fines_err_in` vai de −5·10⁻¹⁵ (N = 40) a −8,6·10⁻¹² (N = 320, Cr = 0,5). O valor é reproduzido a 6·10⁻¹⁴ pelo resíduo de Newton acumulado das equações reconstruídas, `Σ dt·dx·Σ_i(r_P + r_Sf)/entrada` (`fines_err_in_menos_residuo_Newton`). O critério literal (10⁻¹²) falha por essa causa; ver seção 8.

**Onde as fórmulas literais da matriz não fecham.** Três leituras de `e_code` (4 PV):

| Leitura | N = 40 | N = 320 | Causa |
|---|---|---|---|
| literal, com P (matriz) | 8,4·10⁻⁷ | 9,8·10⁻⁷ | ψ = 1/(1−P): da ordem de G0 |
| com G = ψP | 7,3·10⁻⁸ | 1,2·10⁻⁸ | `(dx/u)·d(φP)/dt`, perda de porosidade e deriva de P, ∝ λdx·P |
| com G e a acumulação `(dx/u)·d(φP)/dt` somada (diferença finita 3–4 PV) | 1,2·10⁻¹³ | 2,9·10⁻¹⁴ | resolvido |

O resto do segundo caso é calculado e não ajustado: somar a acumulação reduz o resíduo por um fator ≥ 6·10⁵. Do mesmo modo, `R_out` literal (g = 1) desvia 1,55·10⁻⁵ da lei: o efeito de g_pore sozinho é 1,8·10⁻⁵ (Sf ≈ 4,8·10⁻⁶ em 4 PV, g_pore ≥ 0,99998) e ψ mais φ dão −2,7·10⁻⁶.

### 6.3 (b) Lei amplificada, saltfines contra PHREEQC

Figura: `figuras/fig3_filtracao_amplificada.png`.

![b](figuras/fig3_filtracao_amplificada.png)

Faixa de projeto: Sf máximo 2,89·10⁻⁴ (limite da matriz 6·10⁻⁴), g_pore mínimo 0,9988 (≥ 0,997), `lam_amp` máximo 1,482, isto é, B·Sf/φ0 = 0,48 na entrada (`b_faixa_de_projeto`).

Diferença L2 relativa do perfil de Sf em 2 PV, célula contra célula (Sf contra φ0·M_ret), `b_por_malha.csv`:

| N | λ·dx | Cr = 0,5 | Cr = 1 |
|---|---|---|---|
| 40 | 0,1 | 5,03·10⁻² | 4,96·10⁻² |
| 80 | 0,05 | 2,69·10⁻² | 2,65·10⁻² |
| 160 | 0,025 | 1,41·10⁻² | 1,39·10⁻² |
| 320 | 0,0125 | 7,34·10⁻³ | 7,23·10⁻³ |
| ordem (40–80, 80–160, 160–320) | | 0,90; 0,93; 0,94 | 0,90; 0,93; 0,94 |
| Richardson 1ª ordem, 2d(320) − d(160) | | 5,9·10⁻⁴ | 5,9·10⁻⁴ |

Leitura. A diferença cai com ordem 0,94 no par fino e a extrapolação de 1ª ordem dá 0,06 %, bem abaixo de 1 %: não há patamar. O esquema DG0 "ideal" (ψ = g = 1, φ = φ0), contra o mesmo PHREEQC, dá 5,0·10⁻² … 7,0·10⁻³, ordem 0,91; 0,95; 0,98 e extrapolada 2,4·10⁻⁴; a diferença entre o saltfines completo e o ideal (3,2–3,7·10⁻⁴ em todas as malhas) é o efeito dos fechamentos (φ, ψ, g) e fica constante, como deveria. O teste discrimina o acoplamento: a lei linear (b_λ = 0) contra o mesmo PHREEQC amplificado dista 11,7 % em N = 320, 16 vezes mais que a diferença do saltfines (`b_nao_linearidade_resolvida_*`). A reimplementação independente reproduz P e Sf do saltfines a 1,6·10⁻¹² e 3,1·10⁻¹¹ em todos os pontos. A sensibilidade do PHREEQC a `-tol` (10⁻¹⁰, 10⁻¹² e 10⁻¹⁴) é ≤ 1,6·10⁻⁹ em L2. A concentração de saída em 2 PV converge dos dois lados: c/c0 = 0,01829; 0,01664; 0,01584; 0,01544 (saltfines, Cr = 0,5) e 0,01501; 0,01503; 0,01504; 0,01504 (PHREEQC), N = 40–320. Sem a célula 1 do PHREEQC (meio passo de cinética) a diferença L2 é ligeiramente menor (4,4·10⁻² em N = 40, 7,2·10⁻³ em N = 320 para Cr = 0,5) e a ordem passa a 0,80; 0,88; 0,91.

### 6.4 (c) Viés de penetração dos resultados armazenados

Sem rodada nova. A lei verificada em (a) dá o viés de L_p, `λdx/ln(1+λdx) − 1`, com λ = 0,5 e L = 100: +12,0 % (200 células), +6,1 % (400), +3,1 % (800, o v3 armazenado), +2,5 % (1000), +1,6 % (1600); coincidem com a matriz a 0,05 ponto percentual (`c_vies_penetracao.csv`, figura `figuras/fig4_vies_penetracao.png`). Para o v3 (λdx = 0,0625) a frente de finos chega, além disso, mais cedo por 1/(1+λdx), ou seja, 6 % do atraso por célula.

## 7. Veredito

Tabela gerada de `resultados/veredito.json` (50 linhas; "registrado" = valor medido sem critério na matriz; classe conforme a seção 2.6 da matriz e a classe S da seção 9, acrescentada pela decisão D3 do autor de 13/10/2026).

<!-- VEREDITO:INICIO -->
| Métrica | Valor | Referência | Critério | Passou | Classe | Nota |
|---|---|---|---|---|---|---|
| `ponte_bateria_saida_c0` | 0.018316 | 0.018316 | |local/bateria - 1| <= 1e-4 (CSV com 5 algarismos) | sim | none | saida/c0: local 1.8316000e-02, CSV da bateria 1.83160e-02, e^-4 = 1.8315639e-02 (M2: 1,8316e-2) |
| `ponte_bateria_massa_retida_2PV` | 6.9887 | 6.9887 | |local/bateria - 1| <= 1e-4 | sim | none | g retidos em 2 PV: local 6.98866, CSV 6.98866, M2 6,98866 |
| `ponte_cenario_independente` | 3.668e-05 | 0 | max |c, S| (50 C, 2,5568 m, 15 algarismos) - (60 C, 2 m, 5 algarismos) <= 1e-4 (relativo) | sim | none | c: 4.72e-06 (rel. a c0); S: 3.67e-05 (rel.). A copia fiel da bateria imprime 5 algarismos; Fn nao tem quimica: o cenario so entra por TOT(water) |
| `phreeqc_faces_vs_exp` | 4.137e-09 | 0 | max_i |c_i/(c0 e^(-lambda i dx)) - 1| <= 5e-5, N = 40..320, 2 PV | sim | none | N=40: 4.1e-09; N=80: 1.7e-10; N=160: 7.3e-12; N=320: 3.7e-10. Limite do CLI: convergence_tolerance do PHREEQC |
| `phreeqc_celula1_meio_dx` | 2.117e-12 | 0 | - | registrado | none | celula 1: c_1 = c0 exp(-lambda dx/2) (cinetica da celula de entrada usa dt/2; manual p. 245); registrado, nao avaliado |
| `phreeqc_S_discreto` | 2.752e-09 | 0 | S_i = (n-i+1) c0 e^(-lambda(i-1)dx)(1-e^(-lambda dx)) <= 5e-5 | sim | none | retido por celula, i >= 2, 2 PV |
| `e_code_literal_Cr0.5` | 9.756e-07 | 0 | e_code como escrito na matriz: max_i |P_i(1 + g lambda lam dx) - P_(i-1)|/c0 <= 1e-12 (4 PV) | **não** | E | N=40: 8.36e-07; N=80: 9.10e-07; N=160: 9.53e-07; N=320: 9.76e-07. Desvio ~ G0 = 1e-6: a lei do saltfines transporta G = psi_fines P com psi_fines = 1/(1 - P) (volume dos finos em suspensao sai de S_l); a forma da matriz usa psi = 1 |
| `e_code_literal_Cr1` | 9.756e-07 | 0 | e_code como escrito na matriz: max_i |P_i(1 + g lambda lam dx) - P_(i-1)|/c0 <= 1e-12 (4 PV) | **não** | E | N=40: 8.36e-07; N=80: 9.10e-07; N=160: 9.53e-07; N=320: 9.76e-07. Desvio ~ G0 = 1e-6: a lei do saltfines transporta G = psi_fines P com psi_fines = 1/(1 - P) (volume dos finos em suspensao sai de S_l); a forma da matriz usa psi = 1 |
| `e_code_com_psi_Cr0.5` | 7.325e-08 | 0 | idem com G = psi_fines P no lugar de P (4 PV) | **não** | E | N=40: 7.33e-08; N=80: 4.27e-08; N=160: 2.31e-08; N=320: 1.20e-08. Resto = (dx/u) d(phi P)/dt: a perda de porosidade por Sf e a deriva de P no tempo, ~ lambda dx P |
| `e_code_explicado_Cr0.5` | 1.198e-13 | 7.325e-08 | residuo apos somar (dx/u) d(phi P)/dt (diferenca finita 3-4 PV) <= 1e-3 do residuo sem correcao | sim | none | N=40: 7.33e-08 -> 1.2e-13; N=80: 4.27e-08 -> 8.7e-14; N=160: 2.31e-08 -> 5.2e-14; N=320: 1.20e-08 -> 2.9e-14 |
| `e_code_com_psi_Cr1` | 7.325e-08 | 0 | idem com G = psi_fines P no lugar de P (4 PV) | **não** | E | N=40: 7.33e-08; N=80: 4.27e-08; N=160: 2.31e-08; N=320: 1.20e-08. Resto = (dx/u) d(phi P)/dt: a perda de porosidade por Sf e a deriva de P no tempo, ~ lambda dx P |
| `e_code_explicado_Cr1` | 1.190e-13 | 7.325e-08 | residuo apos somar (dx/u) d(phi P)/dt (diferenca finita 3-4 PV) <= 1e-3 do residuo sem correcao | sim | none | N=40: 7.33e-08 -> 1.2e-13; N=80: 4.27e-08 -> 8.6e-14; N=160: 2.31e-08 -> 5.2e-14; N=320: 1.20e-08 -> 2.9e-14 |
| `e_code_equacao_completa_t_ge_1p5PV` | 2.262e-13 | 0 | residuo por passo das equacoes completas de P e Sf (phi, psi, g, lam_amp reconstruidos) <= 1e-12, t >= 1,5 PV, 8 rodadas | sim | none | P: max 3.8e-14; Sf: max 2.3e-13 (P normalizado por u G0/dx, Sf por lambda u G0) |
| `e_code_transiente_N40` | [0.0020161, 0.0063962] | 0 | registrado: desvio relativo maximo de G_i ao permanente discreto (1 + lambda dx)^-i, N = 40, Cr = 0,5 e 1 | registrado | none | Cr=0.5: 1,5 PV 2.0e-03, 2 PV 6.7e-06, 3 PV 1.1e-05, 4 PV 1.5e-05; Cr=1: 1,5 PV 6.4e-03, 2 PV 6.8e-06, 3 PV 1.1e-05, 4 PV 1.5e-05. A 1,5 PV o regime nao foi atingido (e_code em G a 1,5 PV: 1.6e-05, 4.2e-05); ver desvio 1 |
| `R_out_literal_g1` | 1.553e-05 | 0 | |P_N/(c0 e^-lambda L) / [(1 + lambda dx)^-N e^(lambda L)] - 1| <= 1e-8 (forma literal, g = 1) | **não** | E | efeito de g_pore (Sf em 4 PV) sozinho: 1.83e-05; o resto e psi_fines e perda de porosidade (~1e-6). Tolerancia de 1e-8 incompativel com g_pore >= 1 - 1e-5 da propria matriz |
| `R_out_lei_g_medido` | 2.712e-06 | 0 | |R_out/[prod_i (1 + g_i lambda dx)^-1 e^(lambda L)] - 1| <= 1e-8, 8 rodadas, 4 PV | **não** | E | lei discreta com o g_pore medido, ainda sem psi e sem d(phi P)/dt; N=40,Cr=0.5: 2.2e-06; N=320,Cr=0.5: 2.7e-06; N=40,Cr=1: 2.2e-06; N=320,Cr=1: 2.7e-06 |
| `R_out_vs_ref_independente` | 5.906e-14 | 0 | |R_out_saltfines/R_out_ref - 1| <= 1e-8, ref = ref_dg0.py com os mesmos fechamentos (4 PV, 8 rodadas) | sim | none | a reimplementacao reproduz a pequena diferenca em relacao a lei nua (g, psi, phi) |
| `R_out_N40_1p2063` | 1.2064 | 1.2063 | R_out(N = 40) = 1,2063 (+20,6 % da bateria) a 5e-5 | sim | none | lei: 1.206342; medido (G): 1.206360 |
| `R_out_ordem_Cr0.5` | [1.0217, 1.0112, 1.0054] | 1 | ordem de R_out - 1 em lambda dx: 1,00 +- 0,05 em cada par de malhas | sim | none | pares 40-80, 80-160, 160-320; R_out - 1 = 0.2064, 0.1016, 0.0504, 0.0251 |
| `R_out_ordem_Cr1` | [1.0217, 1.0112, 1.0054] | 1 | ordem de R_out - 1 em lambda dx: 1,00 +- 0,05 em cada par de malhas | sim | none | pares 40-80, 80-160, 160-320; R_out - 1 = 0.2064, 0.1016, 0.0504, 0.0251 |
| `L_p_vs_dx_sobre_ln1_lambda_dx` | 2.812e-06 | 0 | |L_p/[dx/ln(1 + lambda dx)] - 1| <= 1e-4 (criterio acrescentado; a matriz so pede o registro) | sim | none | L_p = -1/inclinacao de ln G contra x (centros); L_p/(1/lambda) = 1.04921, 1.02480, 1.01245, 1.00624 (N = 40..320); analitico 1.04921, 1.02480, 1.01245, 1.00624; tolerancia cobre g (2e-5) e psi, phi (1e-6) |
| `L_p_vs_ref_independente` | 1.166e-14 | 0 | |L_p/L_p,ref - 1| <= 1e-8 (4 PV, 8 rodadas) | sim | none |  |
| `Sf_lei_retencao_atraso` | 9.744e-06 | 0 | max_i |Sf_i/[g lambda u G_i (T - tau_i)] - 1| <= 1e-4 (4 PV); tau_i = i phi0 dx/(u(1 + lambda dx)) | sim | none | tau_i derivado do momento de primeira ordem do esquema (confirmado a 1e-15 em ref_dg0.py); a tolerancia cobre g(t) variavel (1 - g <= 2e-5). O atraso discreto e 1/(1 + lambda dx) do contínuo. |
| `campos_inertes_bloco_a` | 0 | 0 | C, A, M, Sa, D, N identicamente nulos (max |campo| <= 1e-15) | sim | none | Y e um tracador passivo (entrada de Y = 0), nao e comparado |
| `n_cuts_bloco_a` | 0 | 0 | n_cuts == 0 nas 8 rodadas | sim | none |  |
| `Cr_independencia_perfil_permanente` | 7.920e-14 | 0 | max_i |G_i(Cr = 0,5) - G_i(Cr = 1)|/G0 <= 1e-10, 4 PV, cada N | sim | none | N=40: 7.9e-14; N=80: 4.3e-14; N=160: 2.3e-14; N=320: 1.2e-14. O g_pore difere entre Cr (Sf acumulado depende do atraso discreto), 1e-5 em g. |
| `fines_err_in` | 8.618e-12 | 0 | |fines_err_in| <= 1e-12 em todas as rodadas (a e b) | **não** | S | max bloco a 8.6e-12 (N = 320, Cr = 0,5), bloco b 2.8e-14. Origem: tolerancia do Newton do pacote (snes_atol 1e-11 sobre residuo escalado por 1e-6, o piso de escala de P com alpha_diss = c_e = 0), somada em 2560 passos com G0 = 1e-6; ver a linha seguinte Decisao do autor D3 (13/10/2026): classe S (solver, tolerancia da iteracao nao linear); era M. Evidencia atribuida: desvio reproduzido a 6,0e-14 pelo residuo de Newton acumulado (fines_err_in_menos_residuo_Newton); sem repeticao com a tolerancia apertada (V04 LEIAME 9.3). Uma reprovacao S nao reprova o teste para a regra 2.7. |
| `fines_err_in_menos_residuo_Newton` | 6.031e-14 | 0 | |fines_err_in - (soma dt dx sum_i (rP + rSf))/entrada| <= 1e-12, 16 rodadas | sim | none | o desvio de balanco e reproduzido pelo residuo de Newton acumulado das equacoes reconstruidas; nao ha defeito de conservacao no esquema |
| `e_code_equacao_completa_bloco_b_t_ge_1p5PV` | 1.448e-13 | 0 | residuo por passo das equacoes completas de P e Sf (com lam_amp), t >= 1,5 PV, 8 rodadas | sim | none | P: max 9.0e-16; Sf: max 1.4e-13. O maximo sobre todos os passos (1o passo) chega a 3,5e-10: tolerancia do Newton, ver linhas e_passo_* |
| `e_passo_P_max_bloco_a` | 9.053e-12 | 0 | - | registrado | none | max por passo e celula de |residuo da equacao de P reconstruido|*dx/(u G0); registrado |
| `e_passo_Sf_max_bloco_a` | 1.347e-11 | 0 | registrado (todos os passos, inclusive o 1o) | registrado | none | idem para a equacao de Sf, normalizado por lambda u G0 |
| `e_passo_P_max_bloco_b` | 3.409e-11 | 0 | - | registrado | none | max por passo e celula de |residuo da equacao de P reconstruido|*dx/(u G0); registrado |
| `e_passo_Sf_max_bloco_b` | 3.522e-10 | 0 | registrado (todos os passos, inclusive o 1o) | registrado | none | idem para a equacao de Sf, normalizado por lambda u G0 |
| `ref_independente_P_bloco_a` | 9.045e-14 | 0 | max |P_saltfines - P_ref|/G0 <= 1e-8, todos os PV, 8 rodadas | sim | none | ref = ref_dg0.py (numpy puro, mesmos fechamentos); tolerancia pelo SNES (rtol 1e-9, atol 1e-11) |
| `ref_independente_Sf_bloco_a` | 1.137e-11 | 0 | max |Sf_saltfines - Sf_ref|/max Sf_ref <= 1e-8, todos os PV, 8 rodadas | sim | none |  |
| `ref_independente_P_bloco_b` | 1.571e-12 | 0 | max |P_saltfines - P_ref|/G0 <= 1e-8, todos os PV, 8 rodadas | sim | none | ref = ref_dg0.py (numpy puro, mesmos fechamentos); tolerancia pelo SNES (rtol 1e-9, atol 1e-11) |
| `ref_independente_Sf_bloco_b` | 3.070e-11 | 0 | max |Sf_saltfines - Sf_ref|/max Sf_ref <= 1e-8, todos os PV, 8 rodadas | sim | none |  |
| `b_L2_Sf_ordem_Cr0.5` | [0.90234, 0.93489, 0.94067] | 0.8 | ordem do par fino (160-320) >= 0,8; pares 40-80, 80-160, 160-320 reportados | sim | none | d(N) = 5.032e-02, 2.692e-02, 1.408e-02, 7.336e-03 |
| `b_L2_Sf_extrapolada_Cr0.5` | 5.911e-04 | 0 | |2 d(320) - d(160)| <= 1 % (Richardson de 1a ordem) | sim | none | d(320) = 7.336e-03; sem a celula 1 (dt/2 do PHREEQC): extrapolada 8.261e-04, ordens 0.80, 0.88, 0.91 |
| `b_L2_Sf_esquema_ideal_Cr0.5` | [0.91121, 0.95251, 0.97536] | - | - | registrado | none | diagnostico: o mesmo esquema DG0 com psi = g = 1, phi = phi0 contra o PHREEQC: d(N) = 5.002e-02, 2.660e-02, 1.375e-02, 6.991e-03; ordens 0.91, 0.95, 0.98; extrapolada 2.368e-04 |
| `b_nao_linearidade_resolvida_Cr0.5` | 16.003 | - | - | registrado | none | d(lei linear, b = 0, vs PHREEQC amplificado) em N = 320: 1.174e-01; razao com d(320): 16.0. O acoplamento lam_amp muda o perfil de Sf em ~12 %; o teste o resolve |
| `b_L2_Sf_ordem_Cr1` | [0.90278, 0.93496, 0.94038] | 0.8 | ordem do par fino (160-320) >= 0,8; pares 40-80, 80-160, 160-320 reportados | sim | none | d(N) = 4.962e-02, 2.654e-02, 1.388e-02, 7.234e-03 |
| `b_L2_Sf_extrapolada_Cr1` | 5.857e-04 | 0 | |2 d(320) - d(160)| <= 1 % (Richardson de 1a ordem) | sim | none | d(320) = 7.234e-03; sem a celula 1 (dt/2 do PHREEQC): extrapolada 8.139e-04, ordens 0.81, 0.88, 0.91 |
| `b_L2_Sf_esquema_ideal_Cr1` | [0.91177, 0.95281, 0.97553] | - | - | registrado | none | diagnostico: o mesmo esquema DG0 com psi = g = 1, phi = phi0 contra o PHREEQC: d(N) = 4.933e-02, 2.622e-02, 1.355e-02, 6.889e-03; ordens 0.91, 0.95, 0.98; extrapolada 2.317e-04 |
| `b_nao_linearidade_resolvida_Cr1` | 16.23 | - | - | registrado | none | d(lei linear, b = 0, vs PHREEQC amplificado) em N = 320: 1.174e-01; razao com d(320): 16.2. O acoplamento lam_amp muda o perfil de Sf em ~12 %; o teste o resolve |
| `b_faixa_de_projeto` | [2.891e-04, 0.9988, 1.4818] | [6.000e-04, 0.997, -] | Sf <= 6e-4 e g_pore >= 0,997 (matriz); lam_amp maximo reportado | sim | none | Sf_max = 2.891e-04, g_pore_min = 0.99880, lam_amp_max = 1.482 (B Sf/phi0 = 0.48) |
| `b_PHREEQC_sensibilidade_tol` | 1.559e-09 | 0 | L2 relativo de S entre -tol 1e-10/1e-14 e 1e-12 <= 1e-6 | sim | none | N=40 tol=1e-10: 1.7e-10; N=40 tol=1e-14: 1.6e-09; N=160 tol=1e-10: 0.0e+00; N=160 tol=1e-14: 0.0e+00 |
| `n_cuts_bloco_b` | 0 | 0 | n_cuts == 0 nas 8 rodadas | sim | none |  |
| `campos_inertes_bloco_b` | 0 | 0 | C, A, M, Sa, D, N identicamente nulos (max |campo| <= 1e-15) | sim | none |  |
| `vies_Lp_resultados_armazenados` | 0.045513 | 0 | lambda dx/ln(1 + lambda dx) - 1 (lambda = 0,5) igual aos valores da matriz a 0,05 ponto percentual | sim | none | N=200: 12.04 %; N=400: 6.13 %; N=800: 3.09 %; N=1000: 2.48 %; N=1600: 1.55 %. Lei verificada em (a); sem rodada nova. v3 armazenado: N = 800 (+3,1 %) |
<!-- VEREDITO:FIM -->

Síntese: o código de retenção e do portador reproduz a sua própria lei a ≤ 2,3·10⁻¹³ por passo (t ≥ 1,5 PV) e a ≤ 10⁻¹¹ contra uma reimplementação independente, em todas as malhas e nos dois Cr; o erro contra `c0·e^{−λx}` é espacial de ordem 1,00; o acoplamento `lam_amp` converge para o PHREEQC com ordem 0,94. Das 50 linhas, 33 passam, 10 são só registradas e 7 falham: seis são formas literais da matriz (`e_code_literal_*`, `e_code_com_psi_*`, `R_out_literal_g1`, `R_out_lei_g_medido`; classe E) e uma é o balanço de finos a 10⁻¹² (`fines_err_in`; classe **S**, solver: tolerância do Newton, classe M até a decisão D3 do autor de 13/10/2026; evidência **atribuída**, porque o desvio é reproduzido a 6,0·10⁻¹⁴ pelo resíduo de Newton acumulado mas não houve repetição com a tolerância apertada). Nenhuma delas indica erro no termo de retenção ou no portador.

**Escada (regra 2.7, leitura revista pelas decisões do autor de 13/10/2026; `00_mapas/DECISAO_AUTOR_escada.md`, matriz seção 9).** Uma reprovação S ou E não reprova o teste para a regra 2.7, e o V04 não tem falha de classe M de código ou modelo: o teste não está reprovado. A comparação de frente com o PHREEQC (seção 6.3) é interpretada com as ressalvas registradas no V02, no V03 e no V06 (decisão D2): conservação a cerca de 10⁻¹¹, e não à precisão da máquina, e ordens pré-assintóticas que seguem a forma fechada. A lei verificada aqui é de regime permanente.

## 8. Desvios em relação à especificação

1. **Horizonte do regime permanente: 4 PV, não 1,5 PV.** O perfil permanente discreto do N = 40 só é atingido depois de ~3 PV: o desvio relativo máximo ao permanente é 2,0·10⁻³ (Cr = 0,5) e 6,4·10⁻³ (Cr = 1) em 1,5 PV, 7·10⁻⁶ em 2 PV (`e_code_transiente_N40`; o mesmo vale na recursão independente de `ref_dg0.py`). O bloco a foi estendido a 4 PV; as comparações com o PHREEQC (que é exato por translação) usam 2 PV. As leituras a 1,5; 2 e 3 PV estão em `a_saltfines_por_malha.csv`.
2. **Portador ψ_fines = 1/(1 − P) e fluxo imposto G = ψP.** O P1 impõe G0 = 10⁻⁶ (a concentração de entrada é G0/(1+G0)). A forma literal de `e_code` e de `R_out` usa ψ = 1 e não fecha em 10⁻¹²/10⁻⁸. As formas literais são avaliadas e reprovadas (classe E); acrescentei as formas com G e a verificação das equações completas (linhas `e_code_com_psi_*`, `e_code_explicado_*`, `e_code_equacao_completa_*`, `R_out_vs_ref_independente`).
3. **Tolerância de R_out (10⁻⁸) incompatível com g_pore ≥ 1 − 10⁻⁵** da própria matriz: o efeito de g sozinho vale 1,8·10⁻⁵. Mantive o critério literal (falha, classe E) e acrescentei a comparação com a reimplementação independente (5,9·10⁻¹⁴, passa).
4. **Critério de L_p acrescentado** (`|L_p/[dx/ln(1+λdx)] − 1| ≤ 10⁻⁴`; a matriz só pede o registro), com tolerância dimensionada pelos efeitos de g (2·10⁻⁵) e de ψ, φ (10⁻⁶).
5. **Richardson sobre as normas L2**, de 1ª ordem (`2d(320) − d(160)`), conforme a ordem esperada do esquema; a ordem é reportada nos três pares. L2 sobre todas as células; a variante sem a célula 1 do PHREEQC é reportada como sensibilidade.
6. **Cenário do PHREEQC** em 50 °C/150 atm/NaCl 2,5568 mol/kgw (seção 2) e `-tol 1e-12` na variante amplificada (a bateria usa 1e-10 no linear); sensibilidade a `-tol` ≤ 1,6·10⁻⁹. O F3 original foi mantido como ponte (tolerância 10⁻⁴ por causa da impressão em 5 algarismos).
7. **Y não é inerte** (traçador passivo, entrada nula), enquanto C, A, M, Sa, D, N são identicamente nulos. Nenhum efeito sobre P e Sf.
8. **Critério `fines_err_in ≤ 10⁻¹²`** mantido literalmente; falha (classe S desde 13/10/2026, antes M) por tolerância do Newton, explicada a 6·10⁻¹⁴ (seção 9, item 3). Não alterei a tolerância do solver (não é patch permitido) nem o critério.
9. **Reimplementação independente (`ref_dg0.py`)** e os resíduos por passo não constam da matriz; foram acrescentados porque a lei literal não separa erro de código de efeito dos fechamentos.

## 9. Achados para o autor do modelo

1. **Os fechamentos alteram a lei fechada da filtração em O(P).** O portador é `ψ_fines = 1/(1 − A − P)` (os finos em suspensão ocupam poro) e a acumulação é `φP` com φ decrescente. Em quantidades físicas (P ≲ 10⁻³) o efeito é ≲ 0,1 %, mas as fórmulas fechadas dos textos (`P_i = P_{i−1}/(1 + λ·dx)`) valem só a esse nível. Sugiro registrar no GUIA que o par transporte–retenção resolvido é o das equações da seção 3.
2. **O viés de discretização da penetração é de 1ª ordem e conhecido:** L_p é superestimado por `λdx/ln(1+λdx) − 1 ≈ λdx/2` e a razão de saída por `≈ 2λdx`. Para 1 % de erro em L_p vale λdx ≲ 0,02. No v3 (λ = 0,5, dx = 0,125) o viés é +3,1 %, e o atraso de chegada dos finos é 6 % menor que o contínuo.
3. **Piso de escala do Newton para P.** Com `alpha_diss = c_e = 0` a escala da equação de P cai no piso `_ESCALA_MIN = 10⁻⁶`; com `snes_atol = 10⁻¹¹` isso corresponde a 10⁻¹¹ relativo para P ~ 10⁻⁶. O balanço de finos fecha só a ~10⁻¹¹ em 2560 passos (8,6·10⁻¹²). No caso base (`alpha_diss·c_e = 1,1·10⁻³`) a escala é maior e o efeito não deve aparecer, mas é uma armadilha para testes com finos injetados em concentração muito baixa.
4. **O acoplamento `lam_amp` está correto** para B·Sf/φ0 ≤ 0,5: a reimplementação independente o reproduz a 3·10⁻¹¹ e o PHREEQC com a mesma lei o reproduz com diferença que cai a ordem 0,94. Isso não valida o valor físico de `b_λ`.

## 10. Limitações

- Código contra código: o PHREEQC executa uma lei de taxa escrita pelo usuário; não há validação física de λ_fines nem de b_λ.
- Só salmoura monofásica e finos injetados: sem gás, sem encalhe (θ_dry = 0), sem destacamento, sem sal, sem dissolução. A amplificação pelo sal é testada em V11.
- Velocidade uniforme e constante; no PHREEQC cada célula tem 1 kgw e φ é constante, no saltfines φ = φ0 − Sf (efeito ≤ 0,2 % no bloco b).
- A célula 1 do PHREEQC recebe meio passo de cinética (documentado pelo manual); não foi corrigida e entra na diferença L2 (o efeito é reportado).
- A verificação do regime permanente do bloco a usa 4 PV; a lei com g(t) variável é satisfeita a 10⁻⁵ (efeito de g), não a 10⁻¹².
- A reimplementação independente compartilha com o saltfines a leitura das equações; ela detecta erro de código, não de formulação.

## 11. Arquivos

| Arquivo | Conteúdo |
|---|---|
| `gera_f3.py`, `pqi/` | geração e entradas PHREEQC |
| `roda_phreeqc.py`, `roda_saltfines.py`, `ref_dg0.py`, `compara.py` | execução, referência independente, métricas |
| `resultados/phreeqc_*.csv/json`, `resultados/saltfines_*.csv/json` | saídas brutas e perfis; `*_serie.csv` por passo |
| `resultados/a_*.csv`, `b_*.csv`, `c_vies_penetracao.csv`, `ponte_bateria.json` | métricas por malha |
| `resultados/veredito.json` | veredito (fonte da tabela da seção 7) |
| `figuras/fig1…fig4` | figuras (fundo branco, eixos em inglês, 200 dpi) |

## 12. Histórico de revisão

### Decisões do autor (13/10/2026)

Origem: `00_mapas/DECISAO_AUTOR_escada.md` (D2, D3) e matriz, seção 9. Reexecução: só `compara.py` (a tabela da seção 7 foi regenerada); nenhuma simulação foi refeita e nenhum valor, critério ou resultado de aprovação mudou.

| Mudança | Onde |
|---|---|
| `fines_err_in`: classe M → **S** (solver), `passou = não` inalterado; evidência atribuída (desvio reproduzido a 6,0·10⁻¹⁴ pelo resíduo de Newton acumulado) | `resultados/veredito.json`, tabela da seção 7 (`comum/aplica_decisoes.py`) |
| Escada: V04 não reprova a regra 2.7; frente lida com as ressalvas de V02, V03 e V06 (D2) | seção 7, síntese |
| Classe da falha em desvio 8 | seção 8 |

Efeito: as seis formas literais (classe E) ficam como estavam. A auditoria vinculante (r1) é anterior e não cobre esta revisão.
