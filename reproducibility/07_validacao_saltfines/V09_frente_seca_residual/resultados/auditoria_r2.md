# V09 — Auditoria adversarial, rodada 2

Data: 2026-10-07. Auditor independente. Nada foi editado nos scripts do teste, nos resultados, no pacote saltfines ou na bateria. Os scripts e as saídas desta auditoria estão no diretório de rascunho da sessão (`.../scratchpad/v09r2/`): `sf_r2.py` e `sf_r2.json|csv` (recálculo das 79 rodadas a partir dos `.npz`/`.json`, sem `compara.py` nem `v09lib.py`), `deriv_r2.py` (razões de dt, extrapolações, séries, verificações globais), `pq/` (rerodada do `.pqi` principal) e `m1/m1_aud.py` com `m1_*.json` (checagem de M1 com a receita literal de M1).

**Veredito: confirmado, com duas ressalvas menores.** As métricas novas da revisão 1 e as já auditadas na rodada 1 foram recalculadas e conferem. Os dois pontos materiais da rodada 1 foram tratados com rodadas novas, e o LEIAME descreve corretamente o que elas mostram. Ficam duas imprecisões que não mudam nenhuma conclusão: (1) o "aprovado" do critério de dt à metade depende de qual dt efetivo se usa; (2) o desvio 13 afirma que M1 não registra o dt, mas M1 registra dt = 0,05.

## 1. Conformidade com a especificação (alterações da revisão 1)

| Item | Implementação | Situação |
|---|---|---|
| dt à metade em c_w = 0,001559 | grupo `dteff` (`roda_saltfines.py:93-100`): teto absoluto 0,08/0,04/0,02 (dtf 0,16/0,08/0,04) em N = 80 a 640; métrica antiga mantida e marcada como invalidada (`veredito.json`, linha 16) | conforme; desvio 11 justificado |
| dependência em dt com c_w = 0,08 | grupo `ddt2` (`roda_saltfines.py:101-105`): N = 320 e 640, dtf 0,25 e 0,0625 | fora da matriz e declarado (desvio 12); só acrescenta informação |
| checagem de M1 (0,508/0,496) | `checa_M1.py` (S0, c_g = 0, L = 100, N = 200/400, P2, teto de dt 0,02 adaptativo, `tau_strand` 0,05) | feita, mas sem o dt de M1 (ressalva 2) |
| V02(d) | citado (e_trunc 4,96e-11) | conforme |
| `.sel` distintos | `-file v09_D3_50C_150atm[_tag].sel` nos três `.pqi` (linha 86) | conforme |

Params gravados em cada um dos 15 `.json` novos: `dt_max` = min(0,02·0,08/c_w; 0,5)·dtf (verificado nas 79 rodadas), `tau_strand` = min(0,05; τ/4), σ_ai = α_diss = c_e = 0, c_inlet = 1, só P2. t_fim é igual a 0,75·L/v_a em todas as rodadas (diferença 0), e `n_steps` coincide com o comprimento de `dt` no `.npz`. As rodadas `dteff` com teto 0,08 e 0,04 têm de 14 a 290 cortes. São adaptativas com teto, como declarado; a convenção n_cuts = 0 vale para dt fixo e não se aplica. As de teto 0,02 têm 0 ou 1 corte, e as `ddt2` têm 0. Não há influxo modificado (sem P1): `balance_errors` é o balanço correto para a água, e o `salt_err_in` das rodadas novas é ≤ 1,7e-10.

O repositório saltfines tem uma alteração local, só em `GUIA.md` (`git status`). Nenhum código do pacote foi alterado.

## 2. Unidades e mapeamento (rederivados de novo)

Com as constantes de `V01_ancoras/resultados/ancoras.json` (y₀ = 0,0056538, V_m = 65,708 cm³/mol, V_w = 18,116, v_bCO₂ = 1088,26 cm³):

- D_a = 0,508623, D_b = 0,544012, v_a = 0,0102158, v_b = 0,0095512 (S2). Π_a = 326,29, Π_b = 349,00, Π_PQ = 9750,83·65,708/1950,29 = 328,52, Π_a/Π_PQ = 0,99323.
- ρ_CO₂/ρ_w = 0,673518; Γ_PQ = 9750,83·0,0440095 = 429,13. Γ_a/Γ_PQ,analítico = 1,007050 = 1,005686 (1/(1−y₀)) × 1,001356 (vapor à frente). Confere com `analise_sf.json` (`decomp_r_fechada`).
- Previsão com c_w declarado: Γ_a(0,08)/Γ_PQ = 0,0209845. Π(0,08)/Π(físico) com as rodadas τ = 0,0125, N = 80: 0,020806 = 1/48,06. As frases "1/47,7 contra o PHREEQC" e "1/48,0 contra o saltfines físico" estão corretas.
- Analítico de n_int: 9762,30 mol (W₀ = 1 kg); com W₀ − W_ret (1,65 g), 9746,20 mol. Regime (intervalos 3 a 6): 9742,25 mol, −0,041 %.
- Previsão do δ_sf para dt ≫ T com o dt dos passos de secagem: 0,03938·0,0100215/(2·0,0125) = 0,01579 (N = 320), 0,01112 (N = 160), 0,00859 (N = 80). Conferem com a seção 6.7.
- dt/T com T = φ₀dx/u: 18,2/24,6/32,1/43,9 (c_w físico) e 1,32/2,65/5,29/10,6 (c_w = 0,08). Conferem.

## 3. PHREEQC

Rerodei `pqi/v09_D3_50C_150atm.pqi` num diretório temporário (CLI 3.8.6, pitzer.dat; 2,7 s). O `.sel` produzido é idêntico, byte a byte, ao de `saida_phreeqc/` (md5 5fdd6ef1…). Há 0 `ERROR`. Os avisos são os mesmos da rodada 1 ("Maximum iterations exceeded", "Numerical method failed… Trying…", um "viscosity < 0"), todos recuperados pelo próprio PHREEQC. Com código próprio sobre esse `.sel`: aposentadorias nos pacotes 68, 130, 191, 253, 315, 377 e 439; intervalos 9790/9746/9743/9742/9742/9742 (média 9750,83, −0,1175 % contra 9762,30); δ_PQ = 0,1225 (célula 1) e 0,12720 (média das células 2 a 6); H₂O(g) que sai da célula 10 = 395,316 mol. Os três `.pqi` são ASCII puro (0 caracteres fora de 0x00–0x7F). Os resultados de dn/2, de 15 células e da ponte não mudaram desde a rodada 1, em que foram recalculados.

## 4. Recálculo independente (saltfines)

v_dry por mínimos quadrados próprios (`lstsq`) sobre x_dry (critério S_l = s_wr/2) com x ∈ [0,6; 3,0]. Como estimador alternativo, usei os tempos de secagem célula a célula (`first_dry`) contra o centro da célula. v_a e v_b foram recalculados dos `params`, e não lidos de `estados`. c_RH foi calculado com um platô próprio (células secas em [0,1; 0,6]·x_frente; estado à frente a mais de 10 células).

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| razões de dt_med (dteff), N = 80 | 0,28/0,15/0,073 | 0,285/0,146/0,073 | sim |
| idem N = 160 / 320 / 640 | 0,41/0,22/0,11; 0,59/0,33/0,17; 0,48/0,24 | 0,412/0,216/0,108; 0,594/0,329/0,166; 0,478/0,243 | sim |
| "dt a ~metade": maior \|Δv_dry\| | 0,397 % (N = 640) | 0,3970 % (estimador de eventos: 0,396 %) | sim |
| maior \|Δv_dry\| entre todas as dteff | 0,5928 % | 0,5928 % | sim |
| β_f S2 N = 640: matriz / teto 0,04 / teto 0,02 | 0,434/0,493/0,523 | 0,4342/0,4935/0,5227 | sim |
| β_f no menor dt, N = 80/160/320 | 0,095/0,192/0,347 | 0,0946/0,1921/0,3466 | sim |
| β_f(dt→0), ordem 1, N = 80/160/320/640 | 0,100/0,204/0,364/0,553 | 0,1000/0,2041/0,3640/0,5529 | sim |
| ajuste de 3 pontos (N = 80; 640) | 0,103 (p 0,74); 0,559 (p 0,88) | 0,1026 (p 0,745); 0,5588 (p 0,876) | sim |
| c_w = 0,08: Δv_dry de dt 0,0198 a 0,00125, N = 80/160/320/640 | −0,80/−0,90/−1,11/−1,07 % | −0,799/−0,893/−1,116/−1,070 % | sim |
| c_w = 0,08: β_f(dt→0) ordem 1 | 0,71/0,82/0,89/0,94 | 0,709/0,820/0,894/0,939 | sim |
| Δv_dry de N = 80 a 640 com dt 0,0198 / 0,00125 | −1,18 % / −1,45 % | −1,176 % / −1,445 % | sim |
| dt nos passos de secagem (S2, base N = 80/160/320/640) | 0,0845/0,055/0,0394/0,0478 | 0,0845/0,0550/0,0394/0,0478 | sim |
| reprodução da rodada da auditoria r1 (N = 640, teto 0,04) | 7461 passos, 87 cortes, 0,0098878 | `.json`: 7461, 87; v_dry 0,0098878 | sim |
| C/q médio no platô, S2 N = 80…640 | 1,0025/1,0057/1,0102/1,0154 | 1,0025/1,0056/1,0102/1,0155 | sim |
| max \|c_RH\|, 79 rodadas | 1,3e-3 | 1,30e-3 (S1 c_w 0,08 τ 0,2 N 320) | sim |
| violações estritas de [v_b, v_a] | 2 (0,007 % e 0,03 %) | as mesmas 2 (7,6e-5 e 2,6e-4 relativo); 0 com a dispersão | sim |
| \|teto_1D − 1\| máximo | 1,38e-4 | 8,0e-6 (meu platô) | sim (≤ 1e-3) |
| water_err contra a identidade, desvio máximo | 3,1e-8 | 3,11e-8 | sim |
| maior water_err | 6,67 % (S0 c_g 0 N 320); S1 c_w 0,08 N 640: 3,33 % | 6,669 %; 3,327 % | sim |
| r_front no regime β_f < 0,05 (6 rodadas) | 1,0082–1,0099 | 1,0082–1,0099 | sim |
| r_front S2 τ 0,2, N = 80 e 640 | 1,0134; 1,0375 | 1,0134; 1,0375 | sim |
| r_front com c_w declarado | 0,02098 | 0,02098 (previsão 0,020985) | sim |
| δ_sf S2 N 320; N 80 e N 160 com dt 0,00125 | 0,01464; 5,1e-4; 1,96e-3 | 0,01464; 5,105e-4; 1,956e-3 | sim |
| ordem de δ_sf em dt (N 80 / 160) | 1,892 / 1,720 | 1,892 / 1,719 | sim |
| S_l/s_wr mínimo a mais de 2,5 células da frente | 0,9999999999999988 | 0,9999999999999988 | sim |
| CPU total / rodada mais longa | 6,0 h / 29 min | 6,05 h / 29,0 min | sim |
| contagem do veredito | 33 linhas: 24/4/5 | 33: 24 True, 4 False, 5 None | sim |

As afirmações qualitativas novas também conferem com os dados: β_f é monótono crescente quando dt_med cai em cada malha (desconsiderando o grupo antigo `dt`); o incremento de β_f na última redução de dt é +0,005/+0,012/+0,017 em N = 80/160/320; com dt reduzido, o r_front de N = 160 passa de 1,02 (1,0202 e 1,0210, com β_f de 0,180 e 0,192), coerente com o limiar de β_f ≈ 0,177 que deduzi para r_front = 1,02.

## 5. Checagem de M1 rerodada com a receita de M1

`M1_modelo_saltfines.md` (seção 3.e, linhas 484-515) define a frente 1D como a "mesma configuração" da célula fechada: `physics.only("evaporacao", "precipitacao_de_sal")`, `fixed_dt_params(…, 0.05)` e `build_model(p, initial=residual_brine_state(p))`, com N = 200/400 e L = 100. Rodei essa receita (`m1_aud.py`, dt fixo 0,05, 600 passos, 0 cortes) e, para comparação, os overrides do teste com dt 0,05:

| N | M1 | receita de M1 (dt 0,05), v_int | overrides do teste, dt 0,05 | `checa_M1.py` (teto 0,02) |
|---|---|---|---|---|
| 200 | 0,508 | 0,50797 | 0,50800 (23 cortes) | 0,50703 |
| 400 | 0,496 | 0,49807 | 0,49802 (32 cortes) | 0,49518 |

Com o dt de M1, N = 200 reproduz o valor de M1 com 3 algarismos, e N = 400 fica 0,4 % acima. Com dt = 0,02, v cai 0,19 % e 0,58 %, o mesmo sentido da dependência em dt medida no teste. O critério de 1 % passa nas duas versões. O desligamento do encalhe (`use_stranding` = False em `physics.only`) não muda v (0,50797 contra 0,50800).

## 6. Ressalvas

**Ressalva 1 (menor): o "aprovado" do dt à metade depende da medida de dt efetivo.** O teste escolhe por malha a rodada com razão de dt_med mais próxima de 0,5, como pedia a auditoria r1. Em N = 640 essa rodada (teto 0,04) reduz o dt médio a 0,48 do base. Já o dt nos passos em que as células secam cai só para 0,79 do base (0,0478 → 0,0376), enquanto o dt ponderado pelo tempo cai para 0,35 (0,114 → 0,040). A rodada que reduz à metade o dt dos passos de secagem é a de teto 0,02 (razão 0,42), com Δv_dry = −0,59 %, acima de 0,5 %. A extrapolação de ordem 1 do próprio teste dá v_dry(dt→0) = 0,0098483, isto é, o v_dry ao dt da matriz em N = 640 está −0,80 % fora do limite em dt (N = 320: −0,48 %; N = 160: −0,27 %; N = 80: −0,14 %). O LEIAME diz isso em texto ("v_dry não está convergido em dt ao nível de 0,5 % em N = 640") e registra os −0,59 % como D. Por isso a conclusão não muda. A linha 17 do veredito, porém, mostra um "sim" sem essa condição. **Correção sugerida:** acrescentar à nota da linha 17 (e à seção 6.3) que, medido pelo dt dos passos de secagem, a redução à metade em N = 640 dá −0,59 % e que o erro em dt estimado ao dt da matriz é de −0,8 %, ou registrar o critério como aprovado só na medida de dt_med.

**Ressalva 2 (menor): o desvio 13 e a seção 6.4 dizem que "M1 não registra o dt nem o P2 exato".** M1 registra dt = 0,05 fixo e o estado inicial `residual_brine_state(p)` (seção 5 acima). A concordância de −0,2 % "nos dois" vem de outro dt (teto 0,02). Com o dt de M1, a concordância é de 0,0 % e +0,4 %. **Correção sugerida:** corrigir a frase e citar os dois resultados. O veredito da checagem não muda.

**Observações sem exigência de correção.**
- A extrapolação de 3 pontos em N = 640 usa como abscissa o dt_med da rodada base, que é adaptativa e muito não uniforme (1311 cortes). A de ordem 1 usa só as duas rodadas de teto 0,04 e 0,02, quase uniformes, e é a mais robusta. Como a ordem observada é menor que 1 (0,75–0,88), a extrapolação de ordem 1 subestima um pouco o limite. O LEIAME já apresenta os dois valores (0,553 e 0,559).
- "+0,030" (N = 640, segunda redução) é +0,029 nos dados.
- A seção 9.1 estende o viés em dt ao skin do v3 ("qualquer skin calculado com dt do teto de v3"). O v3 tem salmoura móvel, que este teste não reproduz. A frase deveria ficar condicional, como na seção 6.4.

## 7. Decisões e classes

- Achado M (β_f > 0,1 em S2, τ 0,2, malha mais fina): sustentado e mais forte com dt menor. β_f > 0,1 já vale em N = 160 em todos os dt, e o valor de N = 640 é um limite inferior (0,523 medido, cerca de 0,55 extrapolado).
- A retirada da leitura "β_f maior em c_w maior a Da_cel fixo" é correta: dt/T difere por um fator de 4 a 14 entre os dois c_w.
- Classes D (faixa estrita, δ_sf de S2 e δ_sf em N = 160), C (c_w declarado) e E (Π_a/Π_PQ, δ_PQ): justificadas, como na rodada 1.
- Nenhum parâmetro foi ajustado para passar; as rodadas reprovadas e as dependências em dt contrárias à aprovação estão registradas.
- Pontos em aberto declarados no LEIAME (seção 10 e itens em aberto): séries de τ, S0 e r_front do regime β_f < 0,05 sem refino de dt; queda de β_f a zero não demonstrada; ordem em dx não interpretável. São limitações reconhecidas, não erros.
