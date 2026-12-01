# V03 — Auditoria adversarial, rodada 1

Data: 2026-10-07. Objeto: `V03_damkohler/` (LEIAME.md, scripts, `resultados/`). Os scripts da auditoria estão em `resultados/auditoria_r1_scripts/` (`aud_phq.py`, `aud_sf.py`, `aud_b.py`, `aud_tr.py`, `rerun.py`). Eles leem só as saídas brutas (`saida_phreeqc/*.sel`, `C3_taxa_linear.xls`, `sf/*.json`) e não importam `compara.py`.

**Veredito: issues.** Todas as métricas-chave foram recalculadas e concordam com o relatado. A correção da referência de (b) está certa. Há um problema material, restrito ao texto: o vício de +9,5 % atribuído ao caso base armazenado está errado, não vem de nenhum arquivo e extrapola a evidência. Há também problemas menores de classificação e de redação.

## 1. Conformidade com a especificação

- Params de (a) e (b) conferidos campo a campo nos `params` gravados em cada `sf/*.json` (asserções em `aud_sf.py` e `aud_b.py`): c_inlet, c_e, alpha_diss, sigma_ai, gamma_diss = 1e4, phi_max_ratio = 3, eps_diss = 0,6/0,06/0,006 em (a); c_inlet = 0, lambda_salt = 0, sigma_ai = 0, alpha_diss = 0, c_e = 0, tau_salt = (1 − c_s)·dx50/(v·Da50) em (b). dt_init = dt_max = dt e n_steps·dt = t_end = 9 em todas as rodadas.
- Patches: P1 `initial={'C': 0.10}` em (a) e P1 `inlet={'Y': 1.02 c_s}` em (b) (`roda_saltfines.py:132,143`). Nenhum P2. O cabeçalho diz "run_fixed", mas o laço usa `m.step(dt)` diretamente (`roda_saltfines.py:149-155`). Isso equivale ao `run_fixed` do harness, que também é só um laço de `m.step`, e dt = dt_max. Inconsistência menor.
- A grade completa foi rodada: 36 (a) + 36 (b) + 2 eps15 + 2 b_pad + 8 tr = 84 rodadas, mais o reator fechado. n_cuts = 0 em todas (recontado).
- Desvios declarados. O desvio 1 (referência de (b)) está justificado (seção 6) e não enfraquece o teste: os critérios literais continuam no veredito como reprovados. Os desvios 2 a 7 (c_eq local, ordem, `-m0 1000`, numeração 1000+, monitores, transiente) estão justificados. Em particular, `-m0 1000` não altera a lei, porque `Calcite_lin` não depende de M. Conferi também o esgotamento: 7,13/(0,036·(1 − e^(−1,25))) ≈ 277 shifts, menor que os 410 shifts de N = 400. O desvio 8 está errado (seção 7).

## 2. Unidades e mapeamento

- (a): o acúmulo é φM (por volume poroso) e o fluxo é u ψ_l M com ψ_l = 1, porque C = 0,1 < c_g leva a f = 0 e S_l = 1. A fonte é γ r_d = φ g_rock (c_eq S_l − M)/ε (`kinetics.py:116-133`). Daí Da = φ g dx/(u ε) = dx/(v ε). c_eq = c_e χ/c_g com χ = min(C/q, c_g) = 0,1, logo c_eq = 0,010. O c_eq recalculado coincide com o `chi` gravado (diferença 0) e o g_rock recalculado coincide com `r_g_rock` (1e-16).
- (b): C = 0 dá s_hat = 0, S_l = q = 1 − A e f = 0. Com chi_gas_salt = 0, ψ_salt = ψ_l = 1/S_l (`state.py:135,148`). O S_l gravado é igual a 1 − A (diferença 0).
- Célula i do saltfines ↔ face de saída i do PHREEQC. A célula 1 do PHREEQC tem déficit e^(−Da/2), conferido nos .sel, e foi excluída corretamente.
- Ca_eq = 0,036053 mol/kgw; o PHREEQC roda a 60 °C e 148,04 atm, como a bateria. Para uma lei linear isso não importa, e está declarado em Limitações.

## 3. Entradas e saídas do PHREEQC

- A cópia da bateria difere do original só na linha `DATABASE` (`diff`).
- Arquivos gerados: `-dispersivities N*0`, `-diffusion_coefficient 0`, `-boundary_conditions flux flux`, `-correct_disp false`, time_step = dx/v (Courant 1), shifts = N + 10, `-punch_frequency` = shifts. Os .sel contêm só os shifts 0 e final.
- Os .pqo não têm ERROR. O único WARNING em cada um é "Database file from DATABASE keyword is used", que é esperado. As linhas com "error" são "Percent error … = 0.00" do balanço de carga.
- Reprodutibilidade: rerodei `c3_N050.pqi` em um cwd temporário. Os três .sel saíram idênticos byte a byte (`cmp`).

## 4. Harness

As rodadas de (b) usam `balances_with_inflow` (salt_err_in máximo 7,58e-12, recalculado). As rodadas de (a) não alteram o influxo de C, pois ele vem de Params, então não precisam desse balanço.

Também rerodei de forma independente `b_Da1_N50_Cr0.5` e `a_Da1_N50_Cr0.5` (`rerun.py`). Y, A e M coincidem bit a bit com os JSON armazenados e n_cuts = 0.

## 5. Métricas recalculadas

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| phreeqc_vs_analitico_N50/100/200/400 | 1,048e-4 | 1,0483e-4 (os quatro N) | sim |
| phreeqc_bateria_vs_analitico_N50 | 1,109e-4 | 1,1026e-4 contra o analítico exato (1,109e-4 contra a coluna analítica impressa com 5 algarismos) | sim (mesmo veredito) |
| phreeqc_bateria_vs_gerado_N50 | 1,373e-5 | 1,3727e-5 | sim |
| PHREEQC L_fit/(dx/Da) | 0,9994 | 0,99936–0,99944 | sim |
| a_cortes_Newton / b_cortes_Newton | 0 / 0 | 0 / 0 | sim |
| a_lei_DG0_Da_local | 1,676e-7 | 1,6764e-7 (a_Da10_N400_Cr0.25) | sim |
| a_lei_DG0_Da_local_ceq_nominal | 1,001e-6 | 1,00067e-6 (a_Da1_N400_Cr0.5) | sim |
| a_lei_DG0_Da_nominal | 8,18e-5 | 8,21e-5 (com d de c_eq local) | sim |
| a_Lfit_sobre_dx_ln1Da | 2,132e-5 | 2,1319e-5 | sim |
| a erro de L, Da = 0,1 / 1 / 10 (N = 50) | 0,0492 / 0,4427 / 3,170 | 0,049205 / 0,44269 / 3,17031 | sim |
| a ordens (último par) | 0,9972 / 0,9740 / 0,8788 | 0,99716 / 0,97404 / 0,87881 | sim |
| a erro contra forma fechada | 1,59e-4 / 9,87e-5 / 6,07e-5 | 1,5916e-4 / 9,870e-5 / 6,069e-5 | sim |
| a_Delta_dt | 3,86e-12 | 3,860e-12 | sim |
| a monitores g_rock min / D max / C desvio / deriva t9-t8,1 | 0,99967 / 2,001e-4 / 1,0e-7 / 8,218e-6 | 0,999666 / 2,0011e-4 / 9,99999e-8 / 8,2183e-6 | sim |
| a_eps15_Lfit_sobre_vEps (γ = 1e4) | 1,005 | 1,004991 (L_fit 50,2495; esperado 1,004992) | sim |
| a_eps15_lei_DG0_local | 8,18e-8 | 8,177e-8 | sim |
| length_scales/L_fit (γ = 0,042) | 0,04796 | 0,047962 (2,1/43,784) | sim |
| transiente ordem N = 100 / N = 200 | 0,9929 / 0,9964 (ordens por par 0,997, 0,994, 0,988) | ordens por par 0,997, 0,994, 0,988 / 0,998, 0,997, 0,994; \|M − Euler implícito\| ≤ 8,97e-8 | sim |
| b_lei_DG0_Da_local | 6,222e-10 | 6,2219e-10 (b_Da0.1_N400_Cr1) | sim |
| b_lei_DG0_Da_nominal_matriz | 0,1088 | 0,10879 | sim |
| b_Lfit_sobre_dx_ln1Da real / nominal | 2,851e-4 / 0,2549 | 2,8510e-4 / 0,25492 | sim |
| b_estacionario_t9_vs_t8p1 | 0 | 0 | sim |
| b erro contra v τ/(1 − c_s), N = 50 | −0,2076 / 0,1735 / 2,745 | −0,20755 / 0,17354 / 2,74493 | sim |
| b erro contra v τ/⟨S_l⟩, N = 50 | 0,06615 / 0,5778 / 4,035 | 0,06615 / 0,5784 / 4,0355 | sim (diferença na definição da média de S_l) |
| b ordens (último par) | 0,9721 / 0,9697 / 0,8644 | 0,9721 / 0,9640 / 0,8639 | sim (mesmo veredito) |
| b_Delta_dt | 1,21e-9 | 1,2103e-9 | sim |
| b_monitor_A_max | 5,173e-3 | 5,1731e-3 | sim |
| b_monitor_balanco_sal | 7,577e-12 | 7,577e-12 | sim |
| b_pad S0 / S1: L_fit | 0,6823 / 0,6809 | 0,68226 / 0,68090 | sim |
| b_pad S0 / S1: length_scales contra L_fit/viés | −0,00473 / −0,00271 | −0,00465 / −0,00266 | sim |
| b_pad S0 / S1: L_fit/(v τ/(1 − c_s)) | 0,7573 / 0,8695 | 0,75731 / 0,86952 | sim |
| b_pad lei local S0 / S1 | 5,37e-10 / 4,34e-10 | 5,371e-10 / 4,340e-10 | sim |
| fechado: razão por passo contra Euler implícito | 2,25e-14 | 2,3e-13 (todos os 500 passos, perto do equilíbrio) | sim |
| fechado: taxa/((1 − c_s)/τ) | 0,9963 | 0,99632 (taxa 3,68638 = ln(1 + (1 − c_s)dt/τ)/dt) | sim |

As pequenas diferenças em b_Da1 (ordem 0,964 contra 0,970) e em b_pad (−9,9e-5 contra +2,1e-4 para L_fit/(v τ/⟨S_l⟩·viés)) vêm da maneira de calcular ⟨S_l⟩ e o Da do viés. Nenhum veredito muda.

## 6. Referências analíticas (derivação independente)

- (a): o regime permanente upwind dá u(M_i − M_{i−1})/dx = φ_i g_i (c_eq − M_i)/ε, logo d_i = Π(1 + Da_k)^(−1). O contínuo dá L = u ε/φ = v ε. L_fit/(v ε) − 1 = Da/ln(1 + Da) − 1, que vale +4,92 %, +44,3 % e +317 % em Da = 0,1, 1 e 10. A matriz está certa aqui. γ se cancela, e por isso u ε γ/φ0 de `length_scales` não é o comprimento do perfil.
- Diluição de C: em regime quase permanente, ∫ r_d dx = u c_eq/γ, logo ΔC = C c_eq/γ = 1e-7. Confere com o relatado.
- (b): do código, ∂(φY)/∂t + ∂(uY/S_l)/∂x = −φ(Y − c_s S_l)/τ, e a mesma forma vale para A com sinal oposto. Em regime permanente, com ω = Y/S_l: u dω/dx = −φ S_l(ω − c_s)/τ. A versão upwind dá ω_i − c_s = (ω_{i−1} − c_s)/(1 + φ S_i dx/(u τ)), e o recálculo direto da recursão tem resíduo 1,8e-10. O invariante é (Y + A)/S_l = Y_in (máx. 3,9e-12), e não T = Y + A. O fator (1 − c_s) só aparece se Y + A for constante, ou seja, no reator fechado. A matriz levou o resultado do reator fechado (M1, §1.1) para o escoamento sem considerar que o portador 1/S_l mantém o fluxo de salmoura igual a u. Portanto a correção da referência de (b) é inequívoca, e a leitura "classe M" da matriz não se aplica: o acoplamento q = 1 − A age (Y_eq = c_s S_l), e o que muda é o portador.

## 7. Problemas

### Material

1. **Vício do caso base armazenado (+9,5 %): número errado, sem rastreio, e extrapolado.** Aparece em LEIAME §9 item 8, §10 item 2, findings_for_author item 2 e open_issues.
   - Aritmética: com dx = 100/800 = 0,125, v = 3,333 e τ = 0,2, Da = dx/(v τ) = 0,1875. A forma fechada do próprio teste dá Da/ln(1 + Da) − 1 = **+9,1 %**, e não +9,5 % (a aproximação Da/2 daria 9,4 %). A matriz usou a forma exata para o seu +6,8 % (0,139/ln 1,139 − 1 = 0,0680).
   - Rastreio: nenhum arquivo de `resultados/` contém 0,188 ou 9,5 % (`grep`).
   - Fórmula: o texto escreve "Da = dx/(v τ S_l)", mas a lei verificada é Da = S_l dx/(v τ) (§5.2 do próprio LEIAME).
   - Alcance: a lei foi verificada só em salmoura monofásica (f = 0, S_l ≈ 1). No caso base a cristalização ocorre na região bifásica, onde ψ_l = (1 − f)/S_l e o Da local é φ S_l dx/(u(1 − f)τ). O V03 não mede esse valor.

   Correção exigida: trocar por "+9,1 % em salmoura monofásica (S_l = 1, f = 0); no caso base bifásico o Da local é φ S_l dx/(u(1 − f) τ) e não foi medido aqui", corrigir a fórmula e gravar o cálculo em um arquivo de `resultados/`.

### Menores

2. Classe E usada para "referência da matriz errada" (7 linhas `ref_matriz`). Pela convenção 2.6, E é um efeito que o PHREEQC tem e o saltfines não tem, e não deve contar como reprovação. Sugestão: marcar essas linhas como desvio de especificação (classe "spec" ou "n/a"), não como E reprovado.
3. `a_lei_DG0_Da_local_ceq_nominal` está reprovado com classe "none". A regra exige classificar toda reprovação. A causa é a normalização: c_eq não é uniforme porque a criação de poro dilui C. Deve receber uma classe, ou o critério literal deve ser declarado como mal posto, com a justificativa.
4. A comparação `length_scales` × L_fit usa a rodada γ = 0,042 com phi_max_ratio = 3 (não padrão). Nessa rodada φ chega a 0,725 e a lei local do DG0 erra 0,023, um valor não reportado. L_fit = 43,8 não é uma medida limpa de v ε. A nota "20,8 (= 1/γ = 23,8)" não é uma igualdade. A classe M contradiz a matriz, que manda tratar o caso como achado de documentação. A rodada limpa (γ = 1e4, L_fit = 50,25 = v ε·1,005) já sustenta a conclusão.
5. O valor da bateria (1,109e-4) foi calculado contra a coluna analítica impressa com 5 algarismos. Contra o analítico exato o valor é 1,1026e-4. Nos dois casos a aprovação depende do arredondamento a 2 algarismos, como o próprio LEIAME declara.
6. Em (b) o Da real por célula em N = 50 é Da50·S_l/(1 − c_s) = 0,135 / 1,35 / 13,5, e não 0,1 / 1 / 10. Está implícito nas notas, mas deveria constar na tabela §7.2.
7. O cabeçalho de `roda_saltfines.py` diz "run_fixed", mas o código chama `m.step` em laço próprio. É equivalente, mas a descrição deve ser corrigida.
8. Na Figura 3 (esquerda), os rótulos do eixo x se sobrepõem (3×10⁻² e 4×10⁻²).
9. A ordem em Da(N = 50) = 10 foi reprovada como classe D sem a rodada N = 800. É aceitável, porque o erro coincide com a forma fechada a 6e-5, mas a classe D fica inferida, não demonstrada.

## 8. Conclusão

Os números do V03 conferem; as rodadas saltfines e PHREEQC se reproduzem bit a bit. As conclusões principais seguem da evidência:
- lei exata Π(1 + Da_k)^(−1) em (a) e (b), sem dependência de dt;
- comprimento v ε em (a);
- comprimento v τ/S_l em escoamento em (b), com o fator (1 − c_s) restrito ao reator fechado;
- PHREEQC a 1,05e-4 do analítico.

Falta corrigir a afirmação sobre o caso base (item 1) e acertar a classificação dos itens 2 e 3.
