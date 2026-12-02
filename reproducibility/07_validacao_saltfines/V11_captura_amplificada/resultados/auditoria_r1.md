# V11 — Auditoria adversarial, rodada 1

Auditor independente. Data: 2026-10-09. Escopo: `V11_captura_amplificada/` (scripts, `pqi/`, `resultados/`, `LEIAME.md`) contra `00_mapas/MATRIZ_VALIDACAO.md` (seção V11) e `matriz_validacao.json` (entrada `V11`). Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado; os scripts do auditor estão num diretório temporário não arquivado (`audit_v11.py`, `ref_auditor.py`, `acc.py`, `fb.py`) e não importam `compara.py` nem `v11_comum.py`.

**Veredito: issues.** Todas as métricas-chave foram recalculadas a partir das saídas brutas e concordam com o reportado (tabela da seção 5). Os problemas estão na interpretação: uma atribuição de causa no LEIAME é contrariada pelos próprios dados (seção 7, item M1). Há ainda uma alegação de erro na especificação que não procede (item m1) e várias imprecisões menores.

## 1. Especificação contra implementação

| Item da matriz | Implementado | Situação |
|---|---|---|
| L = 8, N ∈ {80, 160, 320, 640}, 3 trânsitos (t = 7,2) | `roda_saltfines.py:205-225`; `t_final` = 7,2 nas 106 rodadas | conforme |
| `Params(c_inlet=0, tau_salt=1e9, c_e=0, alpha_diss=0, sigma_ai=0, use_meniscus=False, lambda_salt=0, chi_gas_fines=0, lambda_fines, b_lambda)` | conferido em `meta.params` das 106 rodadas (nenhuma divergência) | conforme |
| P2 `set_state(Sa = perfil)`, P1 `inlet={'P': G0}` (1e-5 e 1e-3) | `roda_saltfines.py:227-228`; cabeçalho `:166-171`; LEIAME §3 | conforme |
| Variante (b) gás: S_l = 0, C = 1, Y = 0, `c_inlet=1`, `chi_gas_fines=1` | bloco G; `estado` gravado: S_l = 0, f = 1, Y = 0 em t = 3T | conforme |
| PHREEQC: N células, `-time_step dx/v`, `-dispersivities 0`, `-diffusion_coefficient 0`, `flux flux` | `gera_f3amp.py:95-98`; conferido em `pqi/v11_F3amp_v3_full_l2.5_b20_N80_c1e-05.pqi` | conforme |
| Taxa `lam·g·(1 + b·sa/φ0 + b·M)·vel·c·W`, g com φ0·M, sa por `-parms` | `gera_f3amp.py:69-76, 86-87` | conforme |
| Variante sem M (F4) | variante `sal` | conforme |
| Perfil v3 PVI 0,35, platô 0,0212 | perfil relido pelo auditor do VTU com vtk (pontos por célula): 64 células idênticas a `perfil_Sa_v3.csv` (diferença 0), mediana do platô 0,021168 | conforme |
| dt à metade uma vez | Cr = 0,5 e 2, em (0,5; 5) e (2,5; 20) | conforme |
| E = G(5,5)/G0 | x_E = 1,5 em λ = 2,5 (desvio 1) | justificado (E(5,5) ≈ 1e-13 com b = 20) |

Desvios declarados (LEIAME §8): 1 a 6 e 8 a 9 estão justificados e não enfraquecem o teste. Os critérios literais da matriz foram avaliados, reprovados e mantidos como reprovados; a explicação acrescentada fica em linhas próprias. O desvio 7 não se sustenta (item m1).

## 2. Unidades, bases e mapeamentos (derivação própria)

- **Captura.** Na equação de P do pacote (`equations.py:107-113`, `kinetics.py:83-103`, `state.py:114,149`): acumulação φP, fluxo u·ψ_fines·P, fonte −g·λ·lam_amp·|u|·ψ·P. Em regime, dG/dx = −k G com k = g·λ·lam_amp e G = ψP. PHREEQC: dc/dt + v dc/dx = −k v c, com v = u/φ0, e daí dc/dx = −k c. A lei é a mesma. Em cada shift, a parcela reage por dt = dx/v, de modo que c_i = c_{i−1}·e^{−k_i dx}.
- **Retido.** dSf/dt = k u G (por volume total) e dM/dt = k v c (por kgw), logo M = Sf/φ0 e φ0·M = Sf em g. Conforme.
- **Portador.** Salmoura com C = 0: s_hat = 0, S_l = q = 1 − A − P, f = 0, ψ_l = 1/q. Gás seco: z = 1, S_g = q, f = 1, ψ_g = 1/q. São idênticos, portanto a independência do portador é exata a menos do Newton. O encalhe é anulado: θ_dry = 0 na salmoura e (1 − χ) = 0 no gás.
- **Courant.** `Cr_harness` = 1,099 para o portador ativo (u·dt/((φ0 − Sa)·dx)); o Cr nominal (φ0) é 1. Euler implícito, sem efeito no regime.
- **Tempo.** Os 3N shifts do PHREEQC e t = 3Lφ0/u do saltfines são o mesmo tempo físico. A chegada no saltfines é antecipada por Sa/φ0 ≈ 7 % (poro φ0 − Sa); isso foi registrado.
- **β ↔ b.** b·Sa/φ0 = β·n_hal e Sa/φ0 = n_hal·V_hal/v_b dão b = β·v_b/V_hal: 196,28 e 785,11 para β = 5 e 20 (recalculado). No F4, `EQUI("Halite")` está em mol por célula (`F4_prototipo_sal_finos.pqi:65`); o mapeamento vale com o volume poroso da célula igual ao de 1 kgw inicial (na célula 1, W = 0,297 kgw no fim). É só registro.

## 3. Entradas e saídas PHREEQC

- 104 entradas, CLI 3.8.6, `pitzer.dat` md5 `0cb9cd2a…`, 50 °C, `pressure 150` (atm), NaCl 2,5568. Nas 104 saídas: `n_error = 0` e um aviso único ("Database file from DATABASE keyword is used; command line argument ignored"), inofensivo. `checagem_pqi.json`: 104/104 ASCII.
- TRANSPORT: `-dispersivities N*0`, `-correct_disp false`, `-diffusion_coefficient 0`, `flux flux`, `-flow_direction forward`. Shifts: N + 5 (sal) e 3N com saída em N, 2N e 3N (full), conferidos em `smax` de cada CSV.
- Célula 1: c_1/c0 = e^{−k_1 dx/2} até 7,4e-13 (v3) e 9,6e-13 (S1). As células i ≥ 2 seguem c0·Π e^{−k_j dx} até 1,53e-7. A exclusão da célula 1 está correta.
- F4 local (12 casos): recalculei a diferença para `05_finos_e_troca_ionica/resultados/F4_varredura.csv` e obtive 0,02071 pp no máximo (caso 1). As frações 25,905 %, 2,427 % e 0,0137 % (λ = 2, r_fc = 100) e as razões ln E(β)/ln E(0) 2,75/6,58 (λ = 2) e 3,35/8,72 (λ = 10) conferem.

## 4. Harness

- `n_cuts = 0` nas 106 rodadas (a linha `n_cuts_total` diz "104 rodadas"; são 106).
- Fixed-dt: `dt_init = dt_max = Cr·φ0·dx/u` em todas as rodadas; `newton_its_max` ≤ 2.
- Balanço por `balances_with_inflow` (`roda_saltfines.py:282`), correto para inflow imposto por P1. Recalculei o balanço pelos perfis (∫(φP + Sf)dx + saída acumulada − P0·u·t)/entrada: 8,400e-12 (P0 = 1e-5) e 3,29e-13 (P0 = 1e-3), contra 8,402e-12 e 3,34e-13 reportados. A entrada acumulada do Probe coincide com P0·u·t a 2e-15.
- Deriva de Sa: 7,2e-9 relativa, igual a t/τ_salt.

## 5. Métricas recalculadas

| Métrica | Reportado | Auditor | Concorda |
|---|---|---|---|
| identidade literal (P0 = 1e-5) | 8,959e-6 (2,5; 20; 80) | 8,9592e-6 (2,5; 20; 80); com fator (1 − P): 8,9592e-6 | sim |
| identidade literal (P0 = 1e-3) | 6,35e-4 | 6,350e-4 | sim |
| fração não explicada pela acumulação | 1,834e-3 | 1,8337e-3 | sim |
| identidade/P0, variação 1e-7..1e-3 | 0,02224 | 0,02224 (0,0657; 0,0658; 0,0657; 0,0644) | sim |
| identidade com P0 = 1e-7 | 6,572e-9 | 6,5724e-9 | sim |
| resíduos por passo P / Sf (t ≥ 1T) | 6,244e-12 / 5,658e-11 | 6,2437e-12 / 5,6578e-11 (lidos dos resumos) | sim |
| G contra referência independente | 1,503e-11 | 1,5026e-11; reimplementação própria do auditor (Newton 2x2 com Jacobiana numérica): 4,5e-12, 2,8e-13 e 2,7e-15 em três casos, incluindo (2,5; 20; 80; 1e-3) | sim |
| E contra referência | 1,379e-11 | 1,3788e-11 | sim |
| E contra DG0 literal | 7,696e-3 | 7,6957e-3 (2,5; 20; 640) | sim |
| (E/E_DG0 − 1)/P0, variação | 0,02428 | 0,0241 a 0,0247 conforme o denominador (−24,30; −24,33; −24,28; −23,74) | sim |
| orçamento P0 = 1e-5 / 1e-3 | 8,402e-12 / 3,337e-13 | 8,400e-12 / 3,295e-13 (pelos perfis) | sim |
| portador | 1,291e-9 | 1,2911e-9; Sf: 1,72e-9 (normalizado pelo máximo) | sim |
| E independe de dt | 4,814e-9 | 4,8139e-9 | sim |
| PHREEQC faces contra Π e^{−k dx} | 1,531e-7 | 1,5313e-7 (v3), 1,27e-7 (S1) | sim |
| PHREEQC célula 1 | 9,59e-13 | 9,59e-13 | sim |
| PHREEQC E contra e^{−Σk dx} (v3 / S1) | 4,474e-10 / 3,374e-10 | 4,474e-10 / 3,373e-10 | sim |
| PHREEQC E contra e^{−Nc} contínuo, N = 640 (v3 / S1) | 2,123e-6 / 1,19e-6 | 2,1226e-6 / 1,1903e-6 (Nc integrado exatamente, Simpson por trecho linear) | sim |
| lacuna contra viés DG0, N = 640 | 5,077e-4 | 5,0767e-4; por malha 2,931e-3; 1,767e-3; 9,79e-4; 5,08e-4 | sim |
| ordem da diferença 320–640 | 0,9471 | 0,9471 | sim |
| ordem da lacuna (λ = 0,5 / 2,5) | 1,009 / 1,136 | 1,0091 / 1,1355 | sim |
| ordem do erro de E, v3 (λ = 0,5 / 2,5) | 1,040 / 1,156 | 1,0397 / 1,1561 | sim |
| ordem do erro de E, S1 (λ = 0,5 / 2,5) | 1,058 / 1,111 | 1,0581 / 1,1108 | sim |
| razão de amplificação v3, λ = 0,5 | 3,651e-3 | 3,651e-3 (b = 5: −0,086 %; b = 20: −0,365 %) | sim |
| razão de amplificação v3, λ = 2,5 | 1,856e-2 | 1,8562e-2; Richardson −0,063 %; PHREEQC 2,0e-7 | sim |
| razão de amplificação S1, λ = 0,5 / 2,5 | 1,727e-3 / 1,048e-2 | 1,727e-3 / 1,0483e-2 | sim |
| E monótona em b | 32/32 | 24/24 séries distintas (ver m4) | sim (conclusão) |
| E decresce com λ | 24/24 | 24/24 | sim |
| F4 contra bateria | 0,02071 pp | 0,020709 pp | sim |
| β → b | 196,3 / 785 | 196,28 / 785,11; b = 5 ↔ β = 0,127 | sim |
| realimentação (2,5; 20) saltfines / PHREEQC | −47,49 % / −49,78 % | −47,493 % / −49,783 % | sim |
| ∫Sf/(φ0∫M), b = 0, 5, 20 | 1,0064; 1,0049; 1,0028 | 1,00637; 1,00493; 1,00278 | sim |
| Sf dentro/fora da banda, b = 20 | 338,5 (PHREEQC 358,4) | 338,53 (358,42) | sim |
| Sf(b)/Sf(0) na célula 2 (λ = 0,5; P0 = 1e-5) | 1,444 / 2,750 | 1,4438 / 2,7500 | sim |

## 6. Referências analíticas (derivação do auditor)

- Exata: dG/dx = −kG, logo E = e^{−∫k dx}. DG0 implícito em regime: G_i = G_{i−1}/(1 + k_i dx). PHREEQC (lagrangiano por shift): e^{−k_i dx} por célula. Viés: E_DG0/E_exp = Π e^{k dx}/(1 + k dx). As três estão corretas em `v11_comum.py:94-101` e `compara.py:refs_E`.
- Razão de amplificação: ln E(b) = −λ(∫g + (b/φ0)∫g·Sa), logo ln E(b)/ln E(0) = 1 + b⟨g·Sa⟩/(φ0⟨g⟩). Exata no contínuo com Sf = 0; o PHREEQC (sal) a reproduz a 3,6e-7.
- Desvio da identidade literal: da equação discreta, G_i/G_{i−1} − 1/(1 + k dx) = −(dx/u)·d(φP)/dt/[G_{i−1}(1 + k dx)], com d(φP)/dt = φ dP/dt − P·k·u·G. Rederivei a expressão; ela coincide com `compara.py`. O termo P·k·u·G (fator 1 − P) é desprezível: a identidade com (1 − P) dá 8,9592e-6, igual à literal. O desvio vem de φ dP/dt, que não é nulo porque Sf cresce e muda k. É O(P0), como mostra a escala.

## 7. Problemas

### Material

**M1. A diferença de realimentação saltfines − PHREEQC é atribuída à causa errada; os dados em `resultados/` mostram que é discretização (classe D).** O LEIAME §6.6 diz que a diferença "até 2,3 pontos em λ = 2,5, b = 20" é "compatível com a diferença transitória de poro prevista na matriz; não foi isolada". O §10 e o `open_issues[0]` repetem isso, e o §6.3 atribui a diferença lacuna − viés ao "poro fixo do PHREEQC". Recalculei ln[E(1e-3)/E(1e-5)] por malha com os arquivos já gravados (`fb.py`):

| (λ, b) | saltfines N = 80 / 160 / 320 / 640 | PHREEQC (full) | diferença em ln | ordem |
|---|---|---|---|---|
| (2,5; 20) | −0,447 / −0,540 / −0,605 / −0,644 | −0,697 / −0,692 / −0,689 / −0,689 | 0,250; 0,152; 0,085; 0,045 | 0,72; 0,84; 0,93 |
| (2,5; 5) | −0,108 / −0,122 / −0,130 / −0,135 | −0,140 (todas) | 3,25e-2; 1,84e-2; 9,9e-3; 5,3e-3 | 0,82; 0,89; 0,92 |
| (2,5; 0) | 0,056 / 0,062 / 0,065 / 0,067 | 0,067 | −1,2e-2; −5,8e-3; −2,4e-3; −5,6e-4 | 1,0; 1,3; 2,1 |

O PHREEQC independe da malha e o saltfines converge para ele em 1ª ordem. A causa é a sensibilidade do DG0 a uma variação de k: δln E = −Σ δk·dx/(1 + k dx), contra −Σ δk·dx no exato. Com k·dx ≈ 0,069 no platô (N = 640), o fator 1/(1 + k dx) = 0,935 dá −0,689 × 0,935 = −0,644, exatamente o valor do saltfines. Em N = 80, o fator 0,645 dá −0,445, contra −0,447 observado. A diferença transitória de poro iria no sentido oposto: chegada antecipada, mais Sf, realimentação mais forte. Além disso, ela não cairia com N. Só em (0,5; 0) resta um resíduo que não cai (1,1e-3 em ln), da ordem de Nc·P, atribuível ao termo (1 − P)/acumulação, que é estrutural e O(P0).
*Correção exigida:* reescrever §6.3 (frase final), §6.6, §10 e o item de questões abertas, classificando a diferença como D (com a tabela acima ou uma linha de veredito "ordem da diferença de realimentação"). A frase "não foi isolada" deve sair: os dados já a isolam.

### Menores

- **m1. O desvio 7 / achado 4 ("fórmula β ↔ b da matriz dimensionalmente truncada") não procede.** A matriz escreve β ↔ b·V_hal/(φ0·V_total). Com V_total igual ao volume total associado a 1 kgw (v_b/φ0), isso dá β = b·V_hal/v_b, que é a mesma relação b = β·v_b/V_hal do implementador. A matriz também dá b·Sa/φ0 = β·n_hal. Os números (196, 785) estão corretos, mas o texto deve dizer "explicitado", não "corrigido", e não atribuir erro à especificação.
- **m2. Classes.** "E" (estrutural) está definida como um efeito que o PHREEQC tem e o saltfines não. As reprovações `identidade_discreta_literal` e `E_saltfines_vs_DG0_analitico_literal` são o contrário: a referência literal da matriz omite termos que o modelo declarado tem (Sf em g e lam_amp, φ dP/dt). Seria mais exato registrá-las como desvio da especificação (referência incompleta), com a substituta (`ref_dg0_sa.py`) como critério. A ponte `F4_refeito_vs_bateria_saida_pp` reprova com classe "none"; uma reprovação precisa de classe ou de justificativa.
- **m3. A ponte F4 compara definições distintas.** O 0,02 pp do M2 foi obtido com a saída por diferença e `-punch_frequency 10` (M2 §3.6). O V11 soma o Fn medido na célula 1 a cada shift. Os 0,0207 pp não são diretamente comparáveis ao limite do M2; vale registrar isso na nota.
- **m4. Contagem de monotonia.** "32 de 32" conta duas vezes as 8 séries v3 com P0 = 1e-5 (`compara.py:577-600`). São 24 séries distintas, todas monótonas.
- **m5. `n_cuts_total`** diz "104 rodadas lidas"; há 106 JSON e todos têm `n_cuts = 0`.
- **m6. `resultados/f4_perfis_final_local.csv`.** As colunas `caso, beta, lambda_1_m, r_fc_g_mol` são sobrescritas pelos valores fixos do `PUNCH 0, 5.0, 2.0, 100.0` do .pqi da bateria (`roda_f4.py:88`, `**d` depois de `caso`): os 12 casos aparecem rotulados como caso 0, β = 5. Não entra em nenhuma métrica, mas o arquivo está com rótulos errados.
- **m7. "≈ 24 no F4" (LEIAME §6.5) não é rastreável** a nenhum arquivo. Pelo `f4_celula1_serie.csv` (caso 8), 1 + β·n_hal na célula 1 vale 20,8 em média nos 60 shifts e 41,9 no fim.
- **m8. x_E do S1.** O desvio 1 e o §4 dizem "para o perfil S1, x_E = 5,5". O código usa x_E(λ) para os dois perfis, ou seja, 1,5 em S1 com λ = 2,5 (conferido: só assim os valores S1 λ = 2,5 se reproduzem).
- **m9. PHREEQC contra e^{−Nc} contínuo.** O "passa em N = 640" (2,1e-6, contra 1,0e-4 em N = 320) vem do alinhamento: com dx = 0,0125, os nós do perfil de 0,125 (0,0625 + 0,125j) caem nas faces e a regra do ponto médio fica exata nos trechos lineares; com dx = 0,025, eles caem nos centros. Não é convergência. O teste do PHREEQC é contra e^{−Σk dx} (4,5e-10 em todas as malhas). O LEIAME acerta ao chamar isso de erro de quadratura, mas deveria dizer que o critério contínuo depende do alinhamento.
- **m10. Gating.** O LEIAME cita só as reprovações de V02. V03 também reprova três ordens (classe D: 0,879; 0,864; 0,898 em `V03_damkohler/resultados/veredito.json`), e a regra de gating da matriz inclui V03.
- **m11. Tolerância da lacuna (1e-3).** É própria e passa só a partir de N = 320 (1,8e-3 em N = 160). A justificativa ("7 % × 1 %") é qualitativa. Com M1 corrigido, a razão natural é a ordem de 1ª ordem da diferença, que já está na linha seguinte.

## 8. O que se sustenta

- A lei de captura do pacote (`ret_fines`, ψ_fines, lam_amp, g_pore) é implementada como declarada. Há três evidências independentes: a referência do implementador (1,5e-11), a reimplementação do auditor (≤ 4,5e-12, Jacobiana numérica e código separado) e o PHREEQC com a forma fechada (4,5e-10).
- A lacuna saltfines − PHREEQC é o viés do DG0 (+0,7 % a +460 %), com resíduo de 1ª ordem.
- As reprovações de λ = 2,5 (ordens e razão de amplificação) são pré-assintóticas e se comportam como discretização: o Richardson leva a razão a −0,06 %.
- O orçamento de finos reprova 1e-12 por tolerância do Newton. O resíduo acumulado o reproduz (6,83e-12 contra 6,82e-12 na rodada (2,5; 20; 640)).
- Nada foi ajustado para passar: os critérios literais reprovados continuam reprovados no veredito.
