# V09 — Auditoria adversarial, rodada 1

Data: 2026-10-07. Auditor independente. Nada foi editado nos scripts, nos resultados do teste, no pacote saltfines ou na bateria. Os scripts e saídas da auditoria estão no diretório de rascunho da sessão (`.../scratchpad/v09aud/`: `pq_aud.py`, `sf_aud.py`, `sf_aud.csv`, `dt_aud.py`, `dt_N320_cap0.05.json`, `dt_N640_cap0.04.json`); os números abaixo vêm deles e dos arquivos de `resultados/`.

**Veredito: issues.** As métricas principais foram recalculadas e conferem (PHREEQC reproduzido do zero; v_dry, β_f, c_RH, teto, identidade da água, r_front e δ_sf recalculados dos `.npz`). Há dois pontos materiais. (1) A verificação "dt à metade em c_w = 0,001559" não reduziu o passo efetivo, e o LEIAME a apresenta como redução do passo à metade. (2) Os próprios dados do teste mostram que β_f depende de dt em c_w = 0,08 (de +0,13 a +0,14 com dt/16), e isso não aparece no LEIAME. O achado de modelo (β_f > 0,1 em S2) continua de pé, conforme as rodadas extras desta auditoria (seção 5): com o passo efetivo reduzido a 0,40–0,48 do original, β_f sobe de 0,292 para 0,332 (N = 320) e de 0,434 para 0,494 (N = 640), e v_dry cai 0,26 % e 0,40 % (dentro dos 0,5 % da matriz, mas 20 a 30 vezes a variação reportada).

## 1. Conformidade com a especificação

| Item da matriz | Implementação | Situação |
|---|---|---|
| L = 4, N = 80/160/320 (+640), P2 em todo o domínio, S_l = s_wr, Y = ω₀(1−c_g)s_wr, C = C_from_sg(1−s_wr) | `roda_saltfines.py:98-105`; `harness_saltfines.py:275-297` | conforme |
| c_inlet = 1, σ_ai = 0, α_diss = 0, c_e = 0; τ_strand = min(0,05; τ/4) | `roda_saltfines.py:89-91`; `params` gravado em cada `sf/*.json` | conforme |
| teto de dt min(0,02·0,08/c_w; 0,5), passo adaptativo, n_cuts registrado | `v09lib.py:47-48`, `roda_saltfines.py:117-121` | conforme (adaptativo declarado, como permite a convenção) |
| t_fim = 0,75 L/v_a | t_fim = 293,664 = 0,75·4/0,0102158 (S2) | conforme |
| varredura c_w × c_g × τ × N | produto completo só em τ = 0,2 (desvio 3, justificado por custo) | reduzida; as 12 séries de τ cobrem os casos que importam |
| D3 a 50 °C/150 atm, 10 células, regra de dn, W < 2 g, cerca de 7 células | `gera_d3_50C.py:47-82,128`; `.pqi` linhas 1-80 | conforme (porta fiel do original da bateria, mesmos KNOBS) |
| ponte D3 da bateria | cópia com só a linha DATABASE trocada (`roda_phreeqc.py:51-60`) | conforme |
| V02(d) antes do domínio truncado | não existia quando o teste rodou; verificação própria L = 4 contra L = 8 | aceitável. V02(d) foi aprovado depois (`V02_tracador/resultados/veredito.json`, e_trunc = 5,0e-11, 20:13). O LEIAME deveria citá-lo |
| v3 como contraste (0,536) e checagem M1 (0,508/0,496) | não comparados; o S0 é ligado ao preliminar (dx 0,05/0,025), não a M1 (dx 0,5/0,25) | omissão menor |

Desvios 1 a 10 do LEIAME: todos registrados. Os desvios 5, 6, 8 e 9 não enfraquecem o teste: o critério estrito de [v_b, v_a] continua registrado, e o de c_w declarado foi trocado por uma previsão exata e mais severa. O desvio 3 reduz a cobertura, mas não muda nenhum critério. A dependência da monotonicidade em τ em relação a dt é conservadora (as rodadas de τ pequeno têm dt efetivo menor, e dt menor aumenta β_f).

## 2. Unidades, bases e mapeamento (rederivados)

- Estado à frente: C_a = c_g + (1−s_wr)(1−c_w−c_g) = (1−s_wr)(1−c_w) + s_wr·c_g, que é o que `C_from_sg(p, 1−s_wr)` produz com A = 0. RH de C: v = u(F_b − F_a)/(φ_bC_b − φ₀C_a). Com F_b = 1 e φ_bC_b = φ₀(1 − s_wr·ω_r), o denominador fica φ₀[s_wr(1−ω_r−c_g) + c_w(1−s_wr)] = φ₀·D_a; com φ_bC_b = φ₀ fica φ₀·D_b. Confere com `v09lib.py:51-63`. S2: D_a = 0,508623, D_b = 0,544012, v_a = 0,0102158, v_b = 0,0095512 (iguais aos de `sf/*.json`).
- Π_a = D_a/c_w = 326,29; Π_b = 349,00. Π_PQ = n_int·V_m/V_poro = 9750,8 × 0,065708 / (1,08826/0,558) = 328,5. Π_a/Π_PQ = 0,9932; com o n_int analítico, 0,9920 (a matriz dá 0,992). Na forma fechada, Π_a/Π_PQ,an = D_a/[(1−y₀)·s_wr·V_w,kgw/v_bCO₂] = 0,50862/(0,99435 × 0,51562) = 0,9920. Confere.
- c_w = y₀·V_w/V_m = 0,0056538 × 18,116/65,708 = 0,0015588 (`ancoras.json: c_w_vol_m0`). ρ_CO₂/ρ_w = (44,0095/65,708)/(18,0153/18,116) = 0,67352. Confere.
- Base de massa: com Γ como definido na matriz (água líquida s_wr(1−ω_r−c_g) no denominador), Γ_a/Γ_PQ,an = [D_a/(s_wr(1−ω_r−c_g))]/(1−y₀) = 1,001357/0,994346 = 1,00705. Com o n_int medido, 1,0082. O valor de 0,71 % citado no LEIAME confere. A decomposição que o LEIAME não explicita: 0,57 % vêm de 1/(1−y₀) (no fechamento do saltfines o vapor não ocupa volume de gás, e o CO₂ injetado por mol de água removida é 1/y, contra (1−y)/y no PHREEQC); 0,14 % vêm do vapor à frente, c_w(1−s_wr), que entra em D_a mas não no denominador de Γ.
- c_w declarado: Γ_a(0,08)/Γ_PQ = (0,543296/0,08) × 0,67352/0,507936/429,13 = 0,020985. O 1/51,3 = 0,019485 da matriz supõe Γ por água total removida. Com a definição de Γ da matriz, a previsão correta é 1/47,7. O desvio 9 está correto.
- Pressão: 150 atm no `.pqi` (convenção global), temperatura de 50 °C na SOLUTION e na saturação. PHREEQC: banco `pitzer.dat` (md5 0cb9cd2a…, igual a V01).
- Convenções de tempo do efluente e de face contra média de célula não entram aqui: o efluente só é usado em integrais (balanço de água) e o PHREEQC é batelada.

## 3. Entradas e saídas do PHREEQC

Rerodei os quatro `.pqi` num diretório temporário (CLI 3.8.6, pitzer.dat) e extraí tudo com `pq_aud.py` (código próprio):

| Grandeza | Reportado | Recalculado |
|---|---|---|
| n_int médio (6 intervalos), base | 9750,8 | 9750,83 (9790; 9746; 9743; 9742; 9742; 9742) |
| n_int/analítico − 1 | −0,1174 % | −0,1174 % (no regime, −0,208 %) |
| dn à metade | 9749,0 (−0,019 %) | 9749,0 (−0,0188 %) |
| 15 células | idêntico | idêntico (439 pacotes, mesma sequência de dn) |
| δ_PQ, média das células 2 a 6 / célula 1 | 0,1272 / 0,1225 | 0,12720 / 0,12248 |
| balanço de água | −6,05e-5 | −6,05e-5 (395,316 contra 395,340 mol) |
| ponte: intervalos / perda a jusante | 7975,6 e 7953,0 / 0,1224 | 7975,6 e 7953,0 / 0,1224 |
| y_sat/y₀ | 0,8259 | 0,8259 |

- Zero `ERROR` nos quatro `.pqo`. Avisos: "Maximum iterations exceeded" e "Numerical method failed…/Trying…" (recuperados pelo próprio PHREEQC, perto da secagem), e um "viscosity < 0, reset" em célula quase seca, sem efeito no equilíbrio. Entendidos.
- O analítico usa W₀ = 1 kg. A célula aposentada guarda 1,65 g; com W₀ − W_ret, o analítico fica em 9746,2 mol e o regime medido (9742) fica a −0,04 %. Isso não muda nenhum veredito.
- A comparação de 15 contra 10 células é idêntica por construção: o gás só vai para jusante e as 10 primeiras células recebem a mesma sequência. É um teste fraco, mas foi o que a matriz pediu.
- Os três `.pqi` gravam o mesmo nome de `.sel` (`v09_D3_50C_150atm.sel`), e em `saida_phreeqc/` só sobra o da última execução. As tabelas completas estão em `pq_<tag>.csv`.

## 4. Lado saltfines: harness, patches e balanços

- Params e patches conferidos no `params` gravado em cada um dos 64 `sf/*.json` (por exemplo `S1_cw0.00155879_cg0.0263_tau0.2_N640.json`: c_s 0,148661, ω₀ 0,065134, c_g 0,026302, c_w 0,0015588, τ 0,2, τ_strand 0,05, σ_ai 0, α_diss 0, c_e 0, dt_max 0,5). Só P2, sem P1: o influxo é o padrão do Model, e `Model.balance_errors` é o balanço certo para a água. O balanço de sal com influxo (`salt_err_in`) fica ≤ 8,6e-11.
- As rodadas são adaptativas (declaradas assim); a exigência n_cuts = 0 vale só para dt fixo. Na verificação de truncamento com c_w físico houve 13 cortes nos dois domínios; isso está declarado. A diferença exatamente nula é compatível com o upwind (não há influência a montante), mas as frentes só chegaram a x = 1,375 e 0,225, e não à posição final (cerca de 3).
- Identidade da água, rederivada: no flash, C ≤ q dá W = φ(q − C − Y), e φq − φY = φ₀ − (sal total) quando P = Sf = 0. Com as conservações de C e de sal e F_C + F_água = 1 − ψ_lY na saída, chega-se a Δ∫W = −(água que sai) + (A que sai) quando não há fantasma; com C > q, W ganha φ(C − q)₊. Recalculei de forma independente o inventário final de água a partir dos campos do perfil final, W = φ(S_g·w_g + S_l(1−χ) − Y): (∫W + água que sai − inv₀) coincide com water_err·|inv₀| a ≤ 1,5e-13 relativo em todas as rodadas, e com ∫φ(C−q)₊dx + A_out a ≤ 3,1e-8. Confere.

## 5. Recálculo independente das métricas (`sf_aud.py`)

Ajuste linear próprio na janela [0,6; 3,0]. v_C calculado com um platô próprio (células secas em [0,1; 0,6]·x_frente, diferente da zona de atraso usada em `compara.py`) e com o estado à frente tomado a mais de 10 células da frente.

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| β_f S2 τ 0,2, N = 80/160/320/640 | 0,078/0,163/0,292/0,434 | 0,0780/0,1632/0,2923/0,4342 | sim |
| max \|c_RH\|, todas as rodadas | 1,3e-3 | 1,3e-3 (S1 c_w 0,08 τ 0,2 N 320) | sim |
| max \|c_RH\|, malha mais fina por configuração, S1 | 3,2e-4 | 6,1e-4 (c_w 0,005 τ 0,2 N 320, com outro platô) | sim (≪ 1 %) |
| c_RH S0, malha mais fina | 1,17e-4 | 1,0e-4 | sim |
| violações de [v_b, v_a] | 2 (β −0,0012 e −0,0043) | 2, as mesmas rodadas, dentro da dispersão dos estimadores (2,7e-6 e 6,1e-4) | sim |
| β_f monótono em τ | 12/12 | 12/12 | sim |
| \|teto_1D − 1\| máximo | 1,38e-4 | 8e-6 com o meu platô | sim (≤ 1e-3) |
| water_err contra o fantasma, desvio máximo | 3,1e-8 | 3,1e-8 | sim |
| r_front, β_f < 0,05 (6 rodadas) | 1,0082–1,0099 | 1,0082–1,0099 | sim |
| r_front com c_w declarado | 0,02098 | 0,0210 (previsão fechada 0,020985) | sim |
| Π_a/Π_PQ | 0,9932 | 0,9932 | sim |
| δ_sf S2 N 320 / N 80 dt/16 / N 160 dt/16 | 0,01464 / 5,1e-4 / 1,96e-3 | iguais | sim |
| ordem de δ_sf em dt (N 80 / N 160) | 1,89 / 1,72 | 1,892 / 1,719 | sim |
| dt à metade, maior Δv_dry | 1,4e-4 | 1,4e-4 (mas ver o ponto material 1) | número sim, interpretação não |
| reprodução do preliminar | 0,47214 / 0,46748 | iguais; jsonl 0,472336 / 0,467341 | sim |

### Ponto material 1: o "dt à metade" não reduziu o passo efetivo

Com c_w físico o passo é limitado pelos cortes de Newton, não pelo teto. Valores tirados dos `.npz` (dt médio; dt nos passos em que uma célula da janela seca):

| N | teto 0,5 | teto 0,25 ("dt/2") | razão do dt médio | dt nas secagens: base contra dt/2 |
|---|---|---|---|---|
| 80 | 0,273 | 0,194 | 0,71 | 0,0845 contra 0,0827 |
| 160 | 0,184 | 0,158 | 0,86 | 0,0550 contra 0,0613 |
| 320 | 0,120 | 0,122 | 1,01 | 0,0394 contra 0,0494 |

Em N = 320 o passo efetivo não mudou (e cresceu nos eventos de secagem); em N = 160 caiu 14 % no médio e cresceu nos eventos. A métrica "dt à metade… aprovado" (`veredito.json`, linha 16; LEIAME seção 6.3, tabela "v_dry (dt/2)") não mede uma redução de dt à metade. Para N = 640, a malha do achado, não há verificação de dt.

**Verificação da auditoria** (`dt_aud.py`: mesmos Params de S2, τ 0,2, só P2, teto abaixo do dt efetivo):

| N | teto | dt médio (razão contra a rodada do teste) | cortes | v_dry | Δv_dry | β_f (teste → auditoria) | r_front |
|---|---|---|---|---|---|---|---|
| 320 | 0,05 | 0,0479 (0,40) | 190 | 0,0099952 | −0,26 % | 0,292 → 0,332 | 1,028 → 1,031 |
| 640 | 0,04 | 0,0394 (0,48) | 87 | 0,0098878 | −0,40 % | 0,434 → 0,494 | 1,038 → 1,042 |

Com uma redução real do passo, a variação de v_dry fica dentro do critério da matriz (< 0,5 %), mas é 20 a 30 vezes a reportada (1,4e-4), e β_f sobe de 0,04 a 0,06 a cada redução do passo à metade. O achado de modelo continua de pé e fica mais forte (β_f > 0,1 com folga). O valor "β_f = 0,434" não está convergido em dt: é um limite inferior. O critério de 0,5 % passa nesta auditoria, mas a evidência no LEIAME não sustenta a afirmação, que é o que torna o ponto material.

### Ponto material 2: β_f depende de dt em c_w = 0,08, e isso não foi reportado

As rodadas `ddt` (sem cortes, dt fixo pelo teto) estão em `metricas_sf.csv` e só foram usadas para o δ_sf. Elas mostram:

| N | dt 0,0198 | dt 0,005 | dt 0,00125 | extrapolação em dt (ordem observada ≈ 0,8) |
|---|---|---|---|---|
| 80: v_dry (β_f) | 0,473651 (0,572) | 0,470804 (0,667) | 0,469864 (0,699) | cerca de 0,4694 (β_f ≈ 0,71) |
| 160: v_dry (β_f) | 0,470757 (0,669) | 0,467564 (0,775) | 0,466551 (0,809) | cerca de 0,4661 (β_f ≈ 0,82) |

v_dry muda 0,8 % (N = 80) e 0,9 % (N = 160) entre dt 0,02 e 0,00125. Isso é comparável à variação atribuída a dx na tabela da seção 6.3 (1,2 % de N = 80 a 640, a dt fixo). Os valores "β_f = 0,57–0,76 com c_w = 0,08" (LEIAME 6.4 e 9.1; `findings_for_author`) não estão convergidos em dt: os valores convergidos são maiores. A afirmação de que "β_f não é função única de Da_cel; é maior em c_w maior" (6.3) mistura c_w com dt/T e dt/τ, que diferem muito entre c_w = 0,08 (dt/T ≈ 1,3) e c_w físico (dt/T entre 13 e 44). A direção do efeito (dt menor puxa v_dry para v_b) reforça a conclusão qualitativa do achado, mas os números citados dependem do passo.

## 6. Referências analíticas

- v_a, v_b, Π_a, Π_b, Γ, a previsão com c_w declarado e o analítico de n_int foram rederivados acima e conferem.
- Previsão de δ_sf para dt ≫ T: com o dt dos passos de secagem (e não com o dt médio), dt·v/(2dx) dá 0,0158 contra 0,0146 medido (S2, N = 320), 0,0111 contra 0,0125 (N = 160) e 0,0086 contra 0,0093 (N = 80). Isso sustenta a classe D do δ_sf de S2. O valor "previsto 0,04823" na nota do veredito usa o dt médio (0,12) e é 3,3 vezes o medido; o texto o apresenta como previsão válida para dt ≫ T, o que confunde.
- δ_PQ: a previsão da matriz (cerca de 10 %) foi superada (12,7 %); o resultado está registrado como E, sem aprovação. Correto.

## 7. Decisões, classes e texto do LEIAME

- Classes justificadas: M para o achado de β_f (critério pré-definido pela matriz, causa medida por C/q > 1 e pela identidade da água); C para o c_w declarado; E para Π_a/Π_PQ e δ_PQ; D para as violações estritas de [v_b, v_a] (dentro da dispersão do ajuste) e para o δ_sf (ordem ≈ 1,7–1,9 em dt; para S2, com o dt dos eventos). Nenhum parâmetro foi ajustado para passar: as rodadas reprovadas estão registradas.
- O critério "β_f decresce monotonamente **até 0**" foi avaliado só como monotonicidade. Em τ = 0,0125, β_f ainda vale 0,228 (S0, N = 320) e 0,145 (S1 c_w 0,08, N = 320). As razões β(0,0125)/β(0,05) (0,52 e 0,40) são compatíveis com uma queda geométrica a zero, mas isso não foi mostrado. Menor.
- Erros de texto no LEIAME:
  - Seção 6.5: "water_err chega a 6,7 % (c_w = 0,08, τ = 0,2, N = 640)". O máximo de 6,67 % é de S0, c_g = 0, N = 320; S1 c_w 0,08 N = 640 tem 3,33 %.
  - Seção 6.2: "tende a v_a… e não por mudança do estado seco: C/q… vai de 1,0000 a 1,058". A frase se contradiz: a aproximação de v_a é justamente a mudança do estado seco (C/q → 1).
  - Seção 9.5: "1/47,7 do físico". 0,02098 é a razão contra o PHREEQC; contra o saltfines físico, Π(0,08)/Π(físico) = 1/48,0.

## 8. Correções exigidas

1. Substituir a métrica "dt à metade em c_w = 0,001559" por rodadas em que o passo efetivo de fato caia (teto abaixo do dt limitado pelos cortes) em N = 320 e N = 640, ou incorporar as rodadas desta auditoria. Reportar a razão do dt efetivo, e não a do teto. Corrigir a tabela e o texto da seção 6.3.
2. Reportar a dependência de v_dry e β_f em dt nas rodadas `ddt` (c_w = 0,08) e qualificar os valores "β_f = 0,57–0,76" e a leitura de β_f contra Da_cel e c_w (6.3, 6.4, 9.1). Registrar que a dependência em dx a dt fixo inclui a variação de dt/T.
3. Correções menores: o rótulo do water_err de 6,7 %, a frase da seção 6.2, o "1/47,7 do físico", a nota "previsto 0,04823" (usar o dt dos eventos de secagem), a citação de V02(d) agora aprovado, a menção a M1 (0,508/0,496) e ao contraste v3 (0,536) pedidos pela matriz, e nomes de `.sel` distintos por variante.
