# V03 — Auditoria adversarial, rodada 2

Data: 2026-10-07. Objeto: `V03_damkohler/` após a revisão r1 (LEIAME.md §13, `veredito.json` com 83 linhas, 8 rodadas novas `x800_*`, `a_eps15_g1`, `a_eps15_g100`, `vies_caso_base.py`).

Scripts desta auditoria: `resultados/auditoria_r2_scripts/`
- `aud2_sf.py`: lê só `sf/*.json` e não importa `compara.py`. Recalcula c_eq a partir de C (χ = min(C/q, c_g)), φ = φ0 + D − Sa, g_rock = clip((φ_max − φ)/(φ_max − φ0)) e S_l = 1 − A. Não usa os campos `chi`, `r_g_rock` e `S_l` gravados; usa-os só para conferir os valores.
- `aud2_phq.py`: lê os `.sel` e o `C3_taxa_linear.xls` de `saida_phreeqc/`, sem passar pelos csv do implementador.
- `aud2_tr.py`: transiente em dt.
- `rerun2.py`: rerodada independente pelo harness, sem `roda_saltfines.py`. Saídas em `rerun2_*.json` e `rerun2_*.log`.

**Veredito: confirmed.** Recalculei todas as métricas-chave, e elas concordam com o relatado nos algarismos publicados. As duas rodadas novas que rerodei saíram idênticas bit a bit. O problema material da r1 (vício de +9,5 %) foi corrigido: o valor agora é rastreável e tem alcance restrito. As reclassificações pedidas também foram feitas. Restam só pontos menores de redação e apresentação (seção 7).

## 1. Conformidade com a especificação

Os params foram conferidos por asserção em `aud2_sf.py` nas 92 rodadas e no reator fechado:
- (a): c_inlet = 0,10, c_e = 0,016, alpha_diss = 0, sigma_ai = 0 e phi_max_ratio = 3, com patch `P1 initial={'C': 0.10}`;
- (b): c_inlet = lambda_salt = sigma_ai = alpha_diss = c_e = 0, com P1 `inlet={'Y': 1.02 c_s}`;
- em todas: dt_init = dt_max = dt e n_steps·dt = t_end.

Não há P2. Os pontos a seguir foram avaliados quanto aos desvios declarados:

- **Desvio 1, referência de (b).** Refiz a derivação (seção 6) e o desvio é inequívoco. O critério literal continua no veredito com o valor medido (classe `spec`, grupo `ref_matriz`). Isso atende à regra de registrar desvios sem esconder o critério.
- **Desvio 2, c_eq local.** Está justificado. A diluição de C pela porosidade criada é exata: ΔC = C·∫r_d dx/u = C·c_eq/γ = 1e-7, e o recalculado é 9,99999e-8. A linha literal (1,0007e-6) está registrada como `spec`.
- **Desvios 3 e 9, ordem e premissa D ≤ 3e-6.** Ver a seção 7. A classe D está correta. Os critérios de ε = 15 foram aplicados só com γ = 1e4, onde D_max = 1,78e-6 ≤ 3e-6.
- **Reclassificações da r1** (classe E → `spec`; c_eq nominal → `spec`; `length_scales` como achado registrado). Seguem a convenção 2.6 e a "Leitura" da matriz. Nenhuma delas torna um critério que o saltfines poderia satisfazer em "aprovado".

O saltfines (repositório compartilhado) tem só `GUIA.md` modificado (`git status --short`). `kinetics.py`, `equations.py`, `state.py` e `model.py` são de 2026-09-17. O C3 da bateria (2026-09-24) e `resultados_v3/v3_params.json` (2026-09-17) não foram tocados.

## 2. Unidades e mapeamento (rederivados)

- **(a)** Com C = 0,1 < c_g = 0,16 valem z = 0,1, ŝ = 0, S_l = q = 1, f = 0 e ψ_l = 1. A fonte de M é γ r_d = φ g (c_eq S_l − M)/ε (`kinetics.py`: `drive/(eps·gamma)` × `gamma_diss`). Daí Da = φ g dx/(u ε) e L = v ε. c_eq = c_e χ/c_g = 0,010. `length_scales()["dissolucao"]` = v·ε·γ (`model.py:235`), e o rótulo "u eps gamma/phi0" é o mesmo valor.
- **(b)** Com C = 0, S_l = 1 − A e ψ_salt = ψ_l = 1/S_l (chi_gas_salt = 0). θ_dry = 0, porque S_l ≥ 0,9948 > sl_film = 0,02. O S_l recalculado é igual ao gravado (diferença 0). O inlet P1 é um fluxo fracionário: com A_in = 0 e S_l = 1 na entrada, ω_0 = Y_in.
- **Caso base armazenado.** `resultados_v3/v3_params.json` tem mesh_cells = 800, domain_length = 100, tau_salt = 0,2, u = 1 e φ0 = 0,30. Daí dx = 0,125, Da = dx/(v τ) = 0,1875 e Da/ln(1 + Da) − 1 = +9,107 %, igual a `vies_caso_base.json`. Da_diss = dx/(v ε) = 0,0025, como na matriz. O Da bifásico φ S_l dx/(u(1 − f)τ) vem de ψ_l = (1 − f)/S_l, com f localmente uniforme. Está declarado como não medido.
- **PHREEQC.** 148,04 atm = 150 bar/1,01325, 60 °C, `pitzer.dat`. time_step = dx/v (200/100/50/25 s), k fixo, logo k·L/v é fixo e Da por célula = 0,1·50/N etc. (conferido nos quatro `.pqi`). `-dispersivities N*0`, `-diffusion_coefficient 0`, `flux flux`, shifts = N + 10.
- **Comparação.** Regime permanente, célula i ↔ face i, sem convenção de tempo de efluente envolvida.
- **Courant por portador** (`courant` gravado): Cr_l = Cr_salt = 0,5026 em (b) (portador 1/S_l) e 0,5 nominal.

## 3. PHREEQC

- Os cinco `.pqo` têm 0 ocorrências de `ERROR`. O único aviso é "Database file from DATABASE keyword is used". Os `.pqi` são ASCII (0 bytes > 0x7F; `checagem_pqi.json` ok). A cópia da bateria difere do original só na linha `DATABASE`.
- O shift final é N + 10, e o estado permanente se forma em N shifts. Com `-m0 1000`, a calcita não se esgota.

## 4. Harness

- n_cuts = 0 nas 93 entradas de `sf/`: 92 rodadas mais `fechado`.
- (b) usa `balances_with_inflow`. O máximo de |salt_err_in| nas 36 rodadas da grade é 7,577e-12 (b_Da0.1_N400_Cr1). Nas 41 rodadas com inflow, incluídas as x800, o máximo é 1,036e-11 (x800_b_Da0.1).
- A lei invariante (Y + A)/S_l = Y_in se mantém a 3,9e-12.
- Rerodada independente (`rerun2.py`, harness direto, `run_fixed`):
  - `a_eps15_g1` (1200 passos): M, D, C e φ idênticos bit a bit (diferença 0,0);
  - `x800_b_Da10_Cr0.5` (4800 passos): Y e A idênticos bit a bit;
  - n_cuts = 0 nas duas.

## 5. Métricas recalculadas

| Métrica | Relatado | Recalculado (auditoria r2) | Concorda |
|---|---|---|---|
| phreeqc_vs_analitico N50/100/200/400 | 1,048e-4 | 1,04831e-4 / 1,04830e-4 / 1,04830e-4 / 1,04830e-4 | sim |
| phreeqc_bateria_vs_analitico_N50 (exato / coluna) | 1,103e-4 / 1,1095e-4 | 1,10259e-4 / 1,10948e-4 | sim |
| phreeqc_bateria_vs_gerado_N50 | 1,373e-5 | 1,3727e-5 | sim |
| a_cortes / b_cortes / ext_cortes | 0 / 0 / 0 | 0 / 0 / 0 (93 entradas) | sim |
| a_lei_DG0_Da_local | 1,676e-7 | 1,6764e-7 (a_Da10_N400_Cr0.25) | sim |
| a_lei_DG0_Da_local_ceq_nominal | 1,001e-6 | 1,00067e-6 (a_Da1_N400_Cr0.5) | sim |
| a_lei_DG0_Da_nominal | 8,18e-5 | 8,1802e-5 | sim |
| a_Lfit_sobre_dx_ln1Da | 2,132e-5 | 2,1319e-5 | sim |
| a_monitor_estacionario | 8,218e-6 | 8,2183e-6 | sim |
| a erro de L, N = 50, Da = 0,1 / 1 / 10 | 0,0492 / 0,4427 / 3,170 | 0,049205 / 0,44269 / 3,1703 | sim |
| a ordens 200→400 | 0,9972 / 0,9740 / 0,8788 | 0,9972 / 0,9740 / 0,8788 | sim |
| a ordens 400→800 | 0,9987 / 0,9862 / 0,9143 | 0,9987 / 0,9862 / 0,9143 | sim |
| a erro × forma fechada (N ≤ 400 / N = 800) | 1,59e-4 / 9,87e-5 / 6,07e-5; 3,2e-4 / 2,1e-4 / 1,5e-4 | 1,59e-4 / 9,87e-5 / 6,07e-5; 3,18e-4 / 2,05e-4 / 1,47e-4 | sim |
| a_Delta_dt | 3,86e-12 | 3,8600e-12 | sim |
| a monitores g_rock min / D max / φ dev / C dev | 0,99967 / 2,001e-4 / 2,001e-4 / 1,0e-7 | 0,999666 / 2,0011e-4 / 2,0011e-4 / 9,99999e-8 | sim |
| a_eps15 γ = 1e4: L_fit/(v ε); lei local | 1,005; 8,177e-8 | 1,00499 (L_fit 50,2495; esperado 1,004992); 8,177e-8 | sim |
| a_eps15 γ = 100 / 1: L_fit/(v ε) | 1,0049 / 0,9949 | 1,00489 / 0,99493 (L_fit 50,244 / 49,747; lei local 50,243 / 49,607) | sim |
| a_eps15 erro da lei local γ = 100 / 1 / 0,042 | 8,2e-6 / 7,6e-4 / 0,023 | 8,172e-6 / 7,623e-4 / 0,02317 (×γ: 8,17e-4 / 7,62e-4 / 9,7e-4) | sim |
| L_fit·γ/`length_scales` (γ = 1 / 100 / 1e4) | 0,995 / 1,005 / 1,005 | 0,9949 / 1,0049 / 1,0050 | sim |
| φ_max/φ0 (γ = 1e4 / 100 / 1 / 0,042) | 1,000006 / 1,0006 / 1,060 / 2,417 | 1,000006 / 1,000594 / 1,060248 / 2,417495 | sim |
| transiente ordem N = 100 / 200 (média dos 3 pares) | 0,9929 / 0,9964 | pares 0,9970, 0,9939, 0,9879 (média 0,9929) / 0,9984, 0,9970, 0,9939 (média 0,9964); \|M − Euler implícito\|/c_eq ≤ 8,97e-8 | sim |
| b_lei_DG0_Da_local | 6,222e-10 | 6,2219e-10 (b_Da0.1_N400_Cr1) | sim |
| b_Lfit_sobre_dx_ln1Da_real (grade / N = 800) | 2,851e-4 / 2,9e-4, 2,8e-4, 2,3e-4 | 2,8510e-4 / 2,85e-4, 2,81e-4, 2,28e-4 | sim |
| b_lei_DG0_Da_nominal_matriz / b_Lfit nominal | 0,1088 / 0,2549 | 0,10879 / 0,25492 | sim |
| b erro contra v τ/(1 − c_s), N = 50 | −0,2076 / 0,1735 / 2,745 | −0,20755 / 0,17354 / 2,7449 | sim |
| b erro contra v τ/⟨S_l⟩, N = 50 | 0,06615 / 0,5784 / 4,0355 | 0,066154 / 0,57842 / 4,0355 | sim |
| b ordens 200→400 | 0,9721 / 0,9640 / 0,8639 | 0,9721 / 0,9640 / 0,8639 | sim |
| b ordens 400→800 | 0,951 / 0,977 / 0,8984 | 0,9513 / 0,9768 / 0,8984 (forma fechada com Da real: 0,9980 / 0,9817 / 0,8990) | sim |
| b Da real por célula, Da50 = 10, N = 50…800 | 13,5 / 6,76 / 3,38 / 1,69 / 0,84 | 13,45 / 6,724 / 3,362 / 1,681 / 0,8407 | sim |
| b_Delta_dt | 1,21e-9 | 1,2103e-9 | sim |
| b_estacionario_t9_vs_t8p1 | 0 | 0 | sim |
| b_monitor_A_max / balanço de sal | 5,173e-3 / 7,577e-12 | 5,1731e-3 / 7,5773e-12 (grade) | sim |
| b_pad S0 / S1: L_fit | 0,6823 / 0,6809 | 0,68226 / 0,68090 | sim |
| b_pad S0 / S1: L_fit/(v τ/⟨S_l⟩·viés) − 1 | 2,84e-4 / 1,62e-4 | 2,839e-4 / 1,624e-4 | sim |
| b_pad S0 / S1: `length_scales` contra L_fit/viés | −0,00472 / −0,00271 | −0,0047226 / −0,0027063 | sim |
| b_pad S0 / S1: L_fit/(v τ/(1 − c_s)) | 0,7573 / 0,8695 | 0,75731 / 0,86952 | sim |
| b_pad lei local S0 / S1 | 5,37e-10 / 4,34e-10 | 5,371e-10 / 4,340e-10 | sim |
| ext_N800_lei_DG0_local | 1,355e-7 | 1,3553e-7 | sim |
| fechado: razão por passo × Euler implícito | 2,254e-14 | 2,2538e-14 (200 primeiros passos; 2,3e-13 em todos os 500) | sim |
| fechado: taxa/((1 − c_s)/τ) | 0,9963 (3,686) | 3,68638 = ln(1 + (1 − c_s)dt/τ)/dt → 0,99632; Y + A conservado a 2,8e-16 | sim |
| vies_caso_base (S_l = 1 / S_l = 0,9948 / matriz) | +9,1 % / +9,06 % / +6,8 % | +9,107 % / +9,061 % / +6,787 % | sim |
| contagem do veredito | 83: 56 / 3 D / 24 | 83: 56 True, 3 False (D), 16 None/none + 8 None/spec | sim |

## 6. Referências analíticas (derivação própria)

- **(a)** Em regime permanente com upwind: u(M_i − M_{i−1})/dx = φ_i g_i (c_eq,i − M_i)/ε, logo d_i = Π(1 + Da_k)^(−1). O contínuo dá L = v ε. Então L_fit/(v ε) = Da/ln(1 + Da), que vale +4,92 %, +44,27 % e +317,0 % em Da = 0,1, 1 e 10. A matriz está certa nesse ponto.

  A acumulação é ∂(φM)/∂t, e φ cresce a uma taxa r_d ∝ 1/γ. Por isso a lei estacionária ganha o termo M ∂φ/∂t e o erro relativo escala com M/γ. O produto erro × γ é constante (8,2e-4, 8,2e-4 e 7,6e-4), o que confirma a explicação do LEIAME.
- **(b)** O sistema é ∂(φY)/∂t + ∂(uY/S_l)/∂x = −φ(Y − c_s S_l)/τ, e a equação de A tem a mesma forma com sinal oposto. Em regime permanente, a soma dá (Y + A)/S_l = Y_in. Com ω = Y/S_l: u dω/dx = −φ S_l (ω − c_s)/τ. Logo Da = φ S_l dx/(u τ) e L = v τ/S_l.

  No reator fechado, T = Y + A é constante, e Y − c_s(1 − A) = (1 − c_s)Y − c_s(1 − T) dá a taxa (1 − c_s)/τ, com Y_eq = c_s(1 − T)/(1 − c_s). O d da matriz tem patamar (Y_eq,esc − Y_eq,mat)/(Y_in − Y_eq,mat), com Y_eq,esc = c_s/(1 + Y_in − c_s) = 0,258655 e Y_eq,mat = 0,258173. O resultado é 0,069, como o LEIAME diz ("0,07").

  A matriz transportou o resultado do reator fechado para o escoamento. A correção é inequívoca, e a "Leitura (classe M)" da matriz não se aplica, porque o código segue a lei derivada a 6,2e-10.
- **Ordem da forma fechada.** e(Da) = Da/ln(1 + Da) − 1. Entre Da e Da/2, a ordem log₂(e(Da)/e(Da/2)) vale 0,879 entre Da = 2,5 e 1,25, 0,914 entre 1,25 e 0,625, e 0,899 entre 1,681 e 0,841, que é o Da real de (b). A ordem só tende a 1 quando Da → 0. As três reprovações seguem essa curva a 6e-4 ou menos.

## 7. Problemas

### Materiais

Nenhum.

### Menores (sem efeito em nenhum veredito)

1. **Rótulo das linhas `spec` na tabela.** No LEIAME, as 7 linhas `ref_matriz` aparecem com "registrado" na coluna Passou. Só a linha de c_eq nominal aparece como "n/a (desvio de spec)". A causa é a substituição em `compara.py:658`, que casa apenas `| registrado | spec |` e não `| registrado | spec [ref_matriz] |`. O texto do §8 diz que essas linhas aparecem como "n/a (desvio de spec)".
2. **"24 sem critério de aprovação" (LEIAME §8).** Oito dessas 24 linhas têm critério literal não satisfeito (classe `spec`). Seria mais exato dizer "16 registradas sem critério e 8 desvios de especificação".
3. **Balanço de sal das rodadas x800.** `b_monitor_balanco_sal` cobre só as 36 rodadas da grade. Nas três rodadas `x800_b`, o máximo é 1,04e-11 (x800_b_Da0.1), ainda abaixo de 1e-9, mas não aparece em nenhum arquivo de veredito.
4. **Nota de `a_eps15_Lfit_independe_de_gamma`.** A nota diz que "a lei com Da_k locais explica o desvio" em γ = 1. Na verdade, a lei local prevê 49,607 (−1,28 %) e o medido é 49,747 (−1,00 %). Os 0,28 % que sobram vêm do termo M ∂φ/∂t, que age no sentido oposto. "Explica a maior parte" seria mais preciso.
5. **Ordem de (b) em Da50 = 0,1 no par 400 → 800 (0,951).** A causa é mais específica que "variação de S_l". O ajuste por mínimos quadrados de ln d_i, sobre um perfil com Da_k variável, deixa um desvio quase constante em N de 2,85e-4 em relação a dx/⟨ln(1 + Da_k)⟩ (`b_Lfit_sobre_dx_ln1Da_real`: 2,80e-4 a 2,85e-4 em todos os N). Esse desvio já é 6,8 % do erro em N = 800 e reduziria a ordem medida contra v τ/⟨S_l⟩ abaixo de 0,9 com mais refino. É um artefato da definição da referência, não do esquema. Convém dizê-lo, porque refinar além de 800 nesse caso não confirmaria a ordem 1.
6. **Critério de ordem em Da50 = 10.** O critério é inatingível por construção: nenhuma implementação DG0 correta dá ordem 1 ± 0,1 no par 200 → 400 com Da por célula de 2,5 → 1,25 (a forma fechada dá 0,879). Manter a reprovação com classe D é conservador e aceitável. O LEIAME poderia registrar que o critério é impossível nesse ponto da grade, em vez de atribuir a falha só ao "regime pré-assintótico".
7. **Erro do PHREEQC independente de N.** O erro de 1,048e-4 não depende de N, e L_fit/(dx/Da) = 0,99944 em todos os N: a cinética do PHREEQC é cerca de 5,6e-4 mais rápida que o k nominal. A origem não foi investigada. Uma hipótese é o consumo de água na dissolução de CaCO3 em água carbonatada (massa de água 0,9999 kg nos `.pqo`), mas ela não foi verificada. O erro não afeta o critério. A aprovação da cópia da bateria por arredondamento (1,1026e-4 contra 1,1e-4) é legítima, porque o 1,1e-4 da matriz é o valor arredondado, no M2 (linha 59), desse mesmo arquivo. O LEIAME já declara isso.
8. **Figura 2.** O eixo x tem um único rótulo (10⁻¹), o que dificulta ler dx. Os rótulos da Figura 3 foram corrigidos.

## 8. Conclusão

As conclusões do LEIAME r1 seguem da evidência:
- em (a) e (b), a lei exata do DG0 Π(1 + Da_k)^(−1) é seguida a 1,7e-7 e 6,2e-10, sem dependência de dt (≤ 1,2e-9);
- L = v ε em (a), independente de γ, enquanto `length_scales()` dá v ε γ;
- em escoamento, L = v τ/S_l em (b); o fator (1 − c_s) da matriz só vale no reator fechado (taxa 3,686, verificada);
- o PHREEQC fica a 1,05e-4 do analítico;
- as 3 reprovações são de classe D e seguem a forma fechada;
- o vício do caso base é +9,1 % em salmoura monofásica, e o caso bifásico está declarado como não medido.

Todos os números conferem, e as duas rodadas novas foram reproduzidas bit a bit. Os itens da seção 7 são de redação e apresentação e não alteram nenhum veredito.
