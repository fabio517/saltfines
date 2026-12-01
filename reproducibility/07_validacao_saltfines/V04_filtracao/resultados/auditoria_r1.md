# V04 — Auditoria adversarial, rodada 1

Data: 2026-10-07. Objeto: `V04_filtracao/` (LEIAME.md, gera_f3.py, roda_phreeqc.py, roda_saltfines.py, ref_dg0.py, compara.py, resultados/, figuras/). O pacote saltfines, a bateria e os resultados armazenados foram apenas lidos. Nenhum arquivo do implementador foi alterado; esta auditoria é o único arquivo escrito em `resultados/`.

Scripts e saídas da auditoria (escritos do zero, sem reaproveitar `compara.py` nem `ref_dg0.py`), no scratchpad da sessão:
`/tmp/claude-1001/-home-labmec-Documentos/9eb07181-f416-4057-b498-a6985db7783e/scratchpad/aud_v04/`
- `rec.py` → `rec.out`: recálculo de todas as métricas-chave a partir dos CSV brutos (PHREEQC e saltfines);
- `myref.py` → `myref.out`: reimplementação própria do esquema DG0 upwind + Euler implícito com os fechamentos do pacote (Newton 2×2 com Jacobiana por diferenças finitas, independente de `ref_dg0.py`);
- `rerun_fd.py` → `rerun.out`: reexecução Firedrake (harness, só P1) de 4 rodadas, com o resíduo por passo das equações completas calculado pelo auditor.

**Veredito: confirmado.** Todas as métricas-chave foram recalculadas e concordam com o relatado; as conclusões decorrem da evidência. Há problemas menores de classificação e de apresentação (seção 8), nenhum que altere um resultado.

## 1. Conformidade com a especificação

Conferido contra `MATRIZ_VALIDACAO.md` (linhas 270–307) e `matriz_validacao.json` (entrada V04).

- Params do bloco a: `c_inlet=0, chi_gas_fines=0, lambda_fines=0.04, b_lambda=0, sigma_ai=0, alpha_diss=0, c_e=0` (roda_saltfines.py:51–56; confirmado nos `meta.params` dos 16 JSON). Bloco b: idem com `b_lambda=500`. L = 100, N = 40/80/160/320, Cr = 0,5 e 1, `inlet={'P': 1e-6}` (a) e `1e-4` (b) (roda_saltfines.py:57). Conforme.
- PHREEQC: cópia fiel do F3 (diferença em relação ao original da bateria só na linha 1, `DATABASE`; verificado com `diff` após remover CR), cópias com N = 40–320, λL = 4, 2 PV, e a variante amplificada com a taxa `-lam*vel*c*(1 + B*M)*TOT("water")*TIME`, `mret = M/TOT("water")`, B = 500, c0 = 1e-4. Conforme.
- Desvios declarados (LEIAME §8), avaliados:
  1. Horizonte de 4 PV no bloco a: justificado. Recalculei o desvio máximo de G_i ao permanente discreto `G0(1+λdx)^(−i)`: em 1,5 PV, 2,02e-3 (N = 40, Cr = 0,5), 6,40e-3 (N = 40, Cr = 1), 1,2e-4 e 7,1e-4 (N = 80); em 2 PV, ≤ 7,3e-6 em todas as malhas (o resto é o efeito de g_pore). A extensão aumenta o efeito de g (Sf dobra) e portanto não enfraquece o teste.
  2. e_code e R_out com ψ_fines e acumulação φP: a correção é inequívoca (ver seção 6). A forma literal foi mantida e avaliada, e as formas corrigidas foram acrescentadas. Não enfraquece o teste.
  3. Tolerância 1e-8 de R_out incompatível com g_pore ≥ 1 − 1e-5: confirmado (seção 6). O critério literal continua reprovado; a comparação acrescentada contra a reimplementação não substitui a lei, ela a complementa.
  4–9. Critério de L_p acrescentado, Richardson de 1ª ordem, cenário 50 °C/150 atm, Y como traçador passivo e reimplementação independente: nenhum relaxa um critério da matriz.

## 2. Unidades e bases (rederivadas)

- P (por volume poroso) ↔ c (mol/kgw, Fn com gfw = 1, 1 kgw por célula): a equação de transporte por volume poroso é `φ ∂P/∂t + u ∂(ψP)/∂x = −λ u ψ P`; com ψ ≈ 1, `∂P/∂t + v ∂P/∂x = −λ v P`, v = u/φ, que é a lei do RATES (`vel` é a velocidade intersticial, dx/dt do PHREEQC). Conforme.
- Sf (por volume total) ↔ φ0·M_ret: `dSf/dt = λ u P = φ0 λ v P` e `dM/dt = λ v c`, logo Sf = φ0 M. `lam_amp = 1 + b_λ Sf/φ0 = 1 + B M` exige B = b_λ e o mesmo c0 numérico nos dois lados (1e-4), o que vale. Conforme.
- λ·dx: saltfines 0,04 × 100/N; PHREEQC 2 × 2/N. Iguais (0,1; 0,05; 0,025; 0,0125). λL = 4 nos dois.
- Tempo: 1 PV = φ0L/u = 30 no saltfines (`pvi_scale` = 1/30) e N shifts no PHREEQC; 2 PV = 2N shifts. Conforme.
- Entrada P1: impõe o fluxo G0 = ψP; a concentração de entrada é G0/(1+G0), diferença de 1e-6 (a) e 1e-4 (b) relativa, desprezível na comparação com o PHREEQC.
- Courant por portador: `Cr_fines` = 0,5/1,0 no `meta.resumo.Cr_harness` de cada rodada.
- Faces × células: o valor de regime permanente de uma célula DG0 upwind é o da sua face de saída; a célula i do saltfines é comparada com a face i·dx. Confirmei também a particularidade do PHREEQC na célula 1: c1/c0 = e^(−λdx/2) a 2,1e-12 (N = 40), contra 5,1e-2 se comparada a e^(−λdx); o CSV da bateria (`05_finos_e_troca_ionica/resultados/F3_perfis_2PV.csv`, c_PHREEQC = 0,095123 na célula 1) mostra o mesmo. A exclusão da célula 1 nas faces (i ≥ 2) é legítima.
- Nenhuma conversão de pressão, volume molar ou molalidade entra neste teste (Fn não tem química; a ponte de cenário confirma diferença ≤ 4,7e-6 em c/c0 e 3,7e-5 em S, que é a impressão de 5 algarismos da cópia fiel).

## 3. Entradas e saídas PHREEQC

- `.pqi` lidos: `pitzer.dat`, 50 °C, `pressure 150` (atm), NaCl 2,5568 mol/kgw; `-dispersivities N*0`, `-diffusion_coefficient 0`, `-correct_disp false`, `-boundary_conditions flux flux`, `-flow_direction forward`, `-shifts 2N`, `-time_step dx/v`, `-punch_frequency N/10`; KINETICS `-m 0`, `-formula Fn 1`, `-parms 2 1.157407e-5 B`, `-tol 1e-10` (linear) e `1e-12` (amplificada). O sinal está correto: SAVE negativo faz o reagente M crescer (retido) e retira Fn da solução.
- Os 13 `.pqo`: nenhuma ocorrência de "ERROR"; um único WARNING por arquivo, "Database file from DATABASE keyword is used; command line argument ignored", esperado. `water_kg` = 1 em todas as células (Fn não altera a massa de água). CLI 3.8.6, md5 de `pitzer.dat` 0cb9cd2a566e256ff616982e5f2c2169 (`resumo_phreeqc.csv`).
- Sensibilidade a `-tol`: recalculei 1,7e-10 e 1,56e-9 (N = 40) e 0 exato (N = 160). O zero exato indica que, com passos menores, o integrador aceita a primeira tentativa nas três tolerâncias; a verificação é fraca em N = 160, mas irrelevante diante de diferenças L2 de 1e-2.

## 4. Lado saltfines

- Só P1 (`build_model(p, inlet={'P': G0})`), declarado no cabeçalho (roda_saltfines.py:19–24) e no LEIAME §3. P2 não usado.
- `run_fixed` com `fixed_dt_params`; `n_cuts = 0` nas 16 rodadas (meta de cada JSON e logs); `newton_its_max = 2`.
- Balanço por `balances_with_inflow` (roda_saltfines.py:133), como exigido com influxo imposto.
- Repositório do pacote: `git status` mostra apenas `GUIA.md` modificado, com data de 2026-09-18, anterior a este teste; nenhum arquivo do pacote tem data posterior à da matriz.
- Reexecução do auditor (`rerun.out`) com o código atual do harness: N = 40 Cr = 0,5 (a), N = 40 Cr = 1 (b), N = 80 Cr = 1 (b) e N = 320 Cr = 0,5 (a) reproduzem **bit a bit** (diferença 0,0) os perfis P e Sf gravados em todos os pontos de verificação, com `n_cuts = 0`. Isso fecha a dúvida sobre as rodadas feitas antes da edição de `AQUI` (18:40) e sobre as feitas por links simbólicos (md5 dos links igual ao de roda_saltfines.py).

## 5. Métricas recalculadas de forma independente

| Métrica | Relatado | Recalculado (auditor) | Concorda |
|---|---|---|---|
| Faces PHREEQC × e^(−λ i dx), i ≥ 2, 2 PV | 4,1e-9 | 4,14e-9 (N = 40); 1,7e-10; 7,3e-12; 3,7e-10 | sim |
| S PHREEQC × fórmula discreta, i ≥ 2 | 2,75e-9 | 2,75e-9 | sim |
| R_out PHREEQC | 1 | 0,999999996 a 1,000000000 | sim |
| Ponte bateria: saída/c0; massa 2 PV | 1,8316e-2; 6,98866 | 1,831600e-2; 6,988664 (CSV da bateria: 0,018316; 6,9886639) | sim |
| R_out(N = 40) | 1,20636 | 1,2063597 (lei 1,2063422) | sim |
| \|R_out/lei − 1\| (literal, máx.) | 1,553e-5 | 1,555e-5 com G, 1,553e-5 com P (N = 320) | sim |
| \|R_out/lei com g medido − 1\| | 2,712e-6 | 2,712e-6 (N = 320); 2,233e-6 (N = 40) | sim |
| Ordem de R_out − 1 (os dois Cr) | 1,022; 1,011; 1,005 | 1,0217; 1,0112; 1,0054 | sim |
| Independência de Cr (máx. \|ΔG\|/G0) | 7,9e-14 | 7,92e-14; 4,33e-14; 2,28e-14; 1,18e-14 | sim |
| L_p·λ | 1,04921 … 1,00624 | 1,049209; 1,024800; 1,012451; 1,006240; desvio de dx/ln(1+λdx) ≤ 2,81e-6 | sim |
| e_code literal (P) | 9,76e-7 | 8,36e-7 (N = 40) a 9,76e-7 (N = 320) | sim |
| e_code com G = ψP | 7,33e-8 … 1,2e-8 | 7,325e-8; 4,265e-8; 2,307e-8; 1,200e-8 | sim |
| e_code com G e acumulação (3→4 PV) | 1,2e-13 … 2,9e-14 | 1,20e-13; 8,7e-14; 5,2e-14; 2,9e-14 | sim |
| Resíduo completo por passo, t ≥ 1,5 PV (a; b) | 2,3e-13; 1,4e-13 | séries: 2,26e-13; 1,45e-13. Reexecução própria: 2,8e-14 (a, N40), 2,26e-13 (a, N320), 1,0e-14 (b, N40 Cr1), 1,8e-14 (b, N80 Cr1) | sim |
| Resíduo completo, todos os passos (b) | 3,5e-10 | 3,52e-10 (b, N = 40, Cr = 1; reexecução própria) | sim |
| Lei de retenção Sf/[gλuG(T − τ_i)] − 1 | 9,7e-6 | 9,74e-6 | sim |
| fines_err_in (máx.) | −8,618e-12 | modelo reexecutado: −8,618e-12; balanço próprio (inventário + efluente − entrada): −8,557e-12 | sim |
| P e Sf contra reimplementação própria (7 rodadas) | ≤ 9e-14·G0; ≤ 3,1e-11 | ≤ 1,6e-12·G0; ≤ 3,07e-11 (`myref.out`) | sim |
| (b) d_L2(N), Cr = 0,5 | 5,03e-2; 2,69e-2; 1,41e-2; 7,34e-3 | 5,0316e-2; 2,6920e-2; 1,4081e-2; 7,3363e-3 | sim |
| (b) ordens, Cr = 0,5 / 1 | 0,90; 0,93; 0,94 (ambos) | 0,902; 0,935; 0,941 / 0,903; 0,935; 0,940 | sim |
| (b) Richardson 2d(320) − d(160) | 5,9e-4 | 5,911e-4 (Cr 0,5); 5,857e-4 (Cr 1) | sim |
| (b) sem a célula 1 | ordens 0,80; 0,88; 0,91 | 0,805; 0,884; 0,915; extrapolado 8,26e-4 | sim |
| (b) faixa: Sf máx., g mín., lam_amp máx. | 2,89e-4; 0,9988; 1,482 | 2,8903e-4; 0,99880; 1,4817 | sim |
| (b) lei linear × PHREEQC amplificado | 11,7 % | 11,3 % (PHREEQC linear escalado, N = 320; referência diferente da do implementador, mesma ordem) | sim |
| (c) viés de L_p, λ = 0,5 | 12,04; 6,13; 3,09; 2,48; 1,55 % | 12,036; 6,127; 3,093; 2,480; 1,554 % | sim |

## 6. Referências analíticas (derivadas pelo auditor)

- Regime permanente DG0 upwind (Euler implícito, ∂/∂t = 0): `u(G_i − G_{i−1})/dx + g_i λ lam_i u G_i = 0` ⇒ `G_i = G_{i−1}/(1 + g_i λ lam_i dx)`, independente de dt. Com g = lam = 1, `R_out = (1+λdx)^(−N) e^(λL)`; para N = 40, 1,1^(−40)e^4 = 1,206342. `R_out − 1 ≈ N(λdx)²/2 = λL·λdx/2` ⇒ ordem 1 em λdx (≈ 2λdx para λL = 4).
- Inclinação de ln G: −ln(1+λdx)/dx ⇒ `L_p = dx/ln(1+λdx)`, viés `λdx/ln(1+λdx) − 1 ≈ λdx/2`.
- Atraso discreto: no domínio z, a função de transferência de uma célula é `H(w) = (u/dx)/[φ/dt + u(1+λdx)/dx − φw/dt]`, w = z^(−1); o primeiro momento é `w H'/H|_{w=1}` = `φdx/[u dt (1+λdx)]` passos, ou seja, `τ = φ0 dx/[u(1+λdx)]` por célula, independente de dt. Confere com a fórmula do LEIAME e com a lei de retenção verificada (9,7e-6).
- Resto de e_code com G: em t ≥ 2 PV a acumulação é `(dx/u)·∂(φP)/∂t`, dominada por `P·∂φ/∂t = −P·λuG`; na célula 1, `dx·λ·G1²/c0` = 0,1 × 0,826e-6 ≈ 8,3e-8 (N = 40) e 0,0125 × 0,975e-6 ≈ 1,2e-8 (N = 320), menos a deriva de g. Os valores medidos (7,3e-8; 1,2e-8) seguem essa estimativa, e a correção pela diferença finita 3→4 PV reduz o resíduo a ≤ 1,2e-13.
- Resto da forma literal com P: o termo dominante está na célula 1, onde a fórmula literal usa P_0 = c0 = G0 (fluxo imposto) e P_1 = G_1/(1+G_1) (concentração): `|P_1(1+λdx) − G0|/c0` é da ordem de G0 = 1e-6 e tende a G0 quando λdx → 0 (8,36e-7 em N = 40, 9,76e-7 em N = 320, crescendo com N como esperado). Nas células internas (i ≥ 2) a forma literal dá 1,3e-7 (N = 40) a 2,4e-8 (N = 320).
- Efeito de g_pore em R_out: `Σ_j λdx(1 − g_j)/(1+λdx)` com `1 − g ≈ λuG0 e^(−λx)(T − φ0x/u)/(φ0 − φ_min)` dá ≈ λG0T/0,24 = 2e-5 em 4 PV (≈ 1e-5 em 2 PV). O valor relatado (1,83e-5) e o resto medido após incluir g (2,7e-6) são coerentes. A tolerância 1e-8 da matriz é de fato inalcançável com a própria faixa de projeto (g ≥ 1 − 1e-5), mesmo em 2 PV.
- (b) Os dois lados resolvem a mesma lei contínua; o PHREEQC é exato por translação na lei linear, mas na amplificada amostra M por célula e também tem erro O(dx). A convergência da diferença em 1ª ordem para ≈ 6e-4 (efeito constante dos fechamentos φ, ψ, g, ≈ 3,5e-4) é a esperada.

## 7. Decisões de aprovação/reprovação e classes

- Nenhum parâmetro foi ajustado: Params, G0, B e malhas são os da matriz; os critérios literais reprovados continuam no `veredito.json`.
- Contagem confirmada no `veredito.json`: 50 linhas, 33 aprovadas, 10 registradas, 7 reprovadas (6 classe E, 1 classe M).
- `fines_err_in` (classe M): o valor reprovado (8,6e-12) é real e foi reproduzido. A atribuição à tolerância do Newton é coerente: o resíduo por passo da equação de P normalizado (≤ 9,05e-12) está no nível de `snes_atol = 1e-11` aplicado ao resíduo escalado por `_ESCALA_MIN = 1e-6` (equations.py:41, 111; model.py:32), e o erro cresce com o número de passos. Observação: a igualdade entre fines_err_in e o resíduo acumulado `Σ dt·dx·Σ_i(r_P + r_Sf)` é uma identidade algébrica (a soma dos resíduos telescopa no balanço). Ela mostra que o desvio está no resíduo não linear, e não no esquema conservativo, mas não é uma confirmação independente da causa além disso.
- O LEIAME não afirma nada além da evidência sobre o código. A ressalva de que a reimplementação independente compartilha a leitura das equações (§10) está presente.

## 8. Problemas menores

1. **Classe E nas formas literais.** Pelas convenções globais, a classe E é uma diferença estrutural entre PHREEQC e saltfines, prevista analiticamente, e é "reportada, não reprovada". As seis linhas `e_code_literal_*`, `e_code_com_psi_*`, `R_out_literal_g1` e `R_out_lei_g_medido` medem outra coisa: o desvio do saltfines em relação a uma fórmula da matriz que omite os fechamentos do próprio saltfines (ψ = 1/(1−P), φ(t)P, g_pore). Isso é erro de especificação, com correção inequívoca, já registrado nos desvios 2 e 3. Marcá-las como `passou = false` com classe E contradiz a convenção (E não reprova) e infla a contagem de "7 falhas". Sugestão: `passou = null` (registrado, "forma da matriz incorreta") e as linhas corrigidas (`e_code_equacao_completa_*`, `e_code_explicado_*`, `R_out_vs_ref_independente`) como critérios decisivos, ou então manter a reprovação e explicar no LEIAME por que se afasta da convenção.
2. **Explicação de e_code literal imprecisa.** O LEIAME (§6.2 e veredito) atribui o desvio de 9,8e-7 a "ψ = 1/(1−P), da ordem de G0". O termo dominante está na célula 1 (P_0 = G0 é fluxo e P_1 é concentração); nas células i ≥ 2 a forma literal dá 2,4e-8 a 1,3e-7. A causa é a mesma (ψ), mas convém dizer que o máximo vem da fronteira de entrada.
3. **Linha `R_out_N40_1p2063`.** Aprova com |1,2063597/1,2063 − 1| = 4,95e-5 contra tolerância de 5e-5 (diferença absoluta 5,97e-5). Essa margem é a do arredondamento do valor de referência em 4 algarismos; a linha não acrescenta evidência à lei (que reprova a 1e-8 por causa de g). Sugestão: comparar com a lei (1,206342) ou rebaixar a linha a registro.
4. **Viés (c) para o v3.** O v3 armazenado tem `b_lambda = 5` (`resultados_v3/v3_params.json`) e escoamento bifásico; com lam_amp > 1 o λ efetivo é maior que 0,5, e +3,1 % é um limite inferior do viés de L_p nesse caso. A matriz formula (c) com λ = 0,5, e o LEIAME (§6.4, §9.2) segue a matriz, mas a frase "No v3 … o viés é +3,1 %" deveria trazer essa ressalva.
5. **Figura 2, painel direito.** A legenda mostra só "Cr=1" para as quatro malhas, enquanto há curvas cheias e tracejadas sem identificação (pelos valores, as tracejadas são Cr = 1 e as cheias Cr = 0,5). Na Fig. 2 (esquerda) e na Fig. 3 (centro), os rótulos menores do eixo log em λdx se sobrepõem. É cosmético.
6. **Sensibilidade a `-tol` em N = 160.** As diferenças são exatamente nulas, o que só mostra que as três tolerâncias geram os mesmos passos. Isso não afeta nenhuma conclusão.
7. Os itens já declarados pelo implementador (`|` dentro das células da tabela Markdown, caminhos de links em `meta.script`) foram conferidos e são cosméticos. A reexecução bit a bit da seção 4 mostra que o código é o mesmo.

## 9. Conclusão

As afirmações centrais do V04 se sustentam:
- (a) a lei discreta do saltfines, escrita com os fechamentos do próprio código (G = ψP, φ = φ0 − Sf, g_pore), é satisfeita no nível do resíduo do Newton;
- o erro contra c0·e^(−λx) é puramente espacial, de ordem 1 (ordens 1,02/1,01/1,005, independência de Cr a 8e-14);
- (b) o acoplamento lam_amp converge para o PHREEQC com ordem 0,94 e diferença extrapolada de 0,06 %;
- (c) os vieses analíticos estão corretos.

As reprovações relatadas são reais e estão bem explicadas. Os problemas encontrados são de classificação e apresentação (seção 8) e não alteram nenhum número nem conclusão.
