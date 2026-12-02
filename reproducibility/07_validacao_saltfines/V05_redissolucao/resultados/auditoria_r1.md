# V05 — Auditoria adversarial, rodada 1

Data: 2026-10-07. Escopo: `V05_redissolucao/` (scripts, `pqi/`, `resultados/`, `figuras/`, `LEIAME.md`) contra a seção V05 de `00_mapas/MATRIZ_VALIDACAO.md` e a entrada `V05` de `00_mapas/matriz_validacao.json`. Nenhum arquivo do teste foi alterado; scripts e saídas da auditoria estão num diretório temporário não arquivado (`aud05/pq.py`, `pqa.py`, `sfa.py`, `xc.py`, `tr.py`, `tw.py`). `compara.py` não foi reutilizado.

**Veredito: issues.** Todas as métricas-chave foram recalculadas de forma independente e coincidem com o relatado. As falhas de classe D e a explicação por transitório de formação da onda se sustentam (verificação nova abaixo). Há dois pontos materiais: (1) a aprovação de `offset_ordem_tau_*` resulta de um critério trocado depois de ver resultados parciais, e a interpretação física do offset no LEIAME está errada; (2) o achado 3 para o autor (comprimento cinético v_f·τ, largura = 2,57 v_f·τ) é contrariado pelos próprios dados e pela solução de onda progressiva.

## 1. Conformidade com a matriz

- Lado PHREEQC: 50 °C, `pressure 150` (atm), `pitzer.dat` (md5 0cb9cd2a…), `-dispersivities N*0`, `-diffusion_coefficient 0`, `flux flux`, 1 kgw de salmoura saturada por célula (`SOLUTION 1001` + `Halite 0 10`, `COPY` para 1–N), `Halite 0 n`, influente 2,5568 / 0,001 mol/kgw, N = 20/40/80 (+160), sensibilidade com CO2(g) 2,176091. Conforme (`gera_pqi.py:153-232`).
- As cópias da bateria diferem do original só na linha `DATABASE` (conferido com `diff`, os dois arquivos).
- Lado saltfines: Params alterados e patches P1/P2 listados no cabeçalho (`roda_saltfines.py:4-21`) e conferidos nos metadados das 38 rodadas (`sf_*.json`): c_s/ω0 de S0/S1 exatos, `c_inlet = sigma_ai = alpha_diss = c_e = 0`, `tau_salt` e `mesh_cells` da tarefa, `dt_init = dt_max = dt`. `n_cuts = 0` nas 38 rodadas. Balanço por `balances_with_inflow` (`roda_saltfines.py:135`).
- Desvios declarados:
  - item 1, "+8,3/+7,8 %" = S1 com a carga do teto de S0: correto. Recalculado, S1/LS0 dá +8,30 % e +7,83 %; S0/LS0 dá +33,3 % e +26,5 %.
  - item 6, n casado = G_sf·Δm: razoável.
  - item 9, V_hal: diferença de 0,003 %.
  - A janela dev (0,6–0,8 L) é acrescentada, e a janela da matriz continua reprovada no veredito. Isso não enfraquece o teste. A afirmação de que a janela foi escolhida a priori não é verificável.
- O desvio 3 enfraquece o teste: ver a seção 7.

## 2. Unidades e bases (re-derivadas)

- c_s = m_sat·V_hal/v_sat = 6,317914 × 26,99436 / 1147,225 = 0,148661 (base: salmoura saturada). ω0 = 2,5568 × 26,99436 / 1059,64 = 0,065134 (base: salmoura do aquífero). Os dois valores conferem com `conjuntos.json`.
- RH do saltfines. T = φ(Y + A) + Sa e F = u·Y. À frente: φ0 − Sa0, Y = c_s. Atrás: φ0, Y = ω_in. Daí v_f = u·Δc/[φ0·Δc + Sa0(1 − c_s)], ou seja, (v_f/v) = 1/(1 + G_sf) com v = u/φ0. Confere com `casos.py:71-78` e `roda_saltfines.py:104`.
- PHREEQC: s[(m_sat + n) − m_in] = m_sat − m_in, logo v_f/v = Δm/(n + Δm). Confere.
- Carga física: n = Sa0·v_sat/[(φ0 − Sa0)·V_hal], com halita por volume total e kgw de salmoura residente saturada: 1,602862 e 3,323976. Confere.
- G_sf/G_PQ = (1 − Sa0/φ0)(1 − c_s)·Δm·V_hal/(v_sat·Δc). A identidade com o produto de fatores foi conferida por asserção em `xc.py` (erro < 1e-12). Fatores S1: 0,9637 × 0,8513 × 1,0595 = 0,8692 (salmoura) e × 0,9998 → 0,8203 (água doce).
- Tempo, PV e Courant. As inclinações não dependem da convenção de tempo (só deslocam o intercepto). v = u/φ0. Cr = u·dt/(φ0·dx) = 1. À frente φ < φ0, então Cr chega a 1,29 no caso S0/n = 4, sem efeito de estabilidade com Euler implícito. O efluente não entra nas métricas: Y acumulado 0,54839 contra c_s·t = 0,54856.

## 3. Entradas e saídas do PHREEQC

Os 64 `.pqi` foram rerodados em cwd temporários próprios (`aud05/pq.py`): código de retorno 0, nenhum ERROR, um único aviso por arquivo ("Database file from DATABASE keyword is used"). m_sat = 6,317914 (sem CO2) e 6,191063 (com CO2), iguais ao relatado. A série x_f(s) coincide com `phreeqc_*.json` (diferenças de 4e-8 célula, porque n tem 8 casas no `.pqi` e precisão total na análise).

- Discretude: desvio máximo de posição 0,9061 célula nas 44 corridas N = 20/40/80 (pior caso `v05_B5c_50C_nmS0LS1_N40`). Igual ao relatado.
- Ponte: razões analíticas locais 0,516593 e 0,610311 (m_sat = 6,2746 a 60 °C). Igual ao relatado.
- Inclinação medida (ajuste 0,2–0,8 N): o valor oscila com a inclusão de pontos de borda da escada. Recalculado: N = 20 → 1,46 % (relatado 2,25 %); N = 160 → 0,026 % (relatado 0,037 %). A causa é o deslocamento de 4e-8 citado acima, que muda pontos exatamente em 0,2N/0,8N. A referência usada é a analítica, então isso não afeta as conclusões (achado menor).

## 4. Harness saltfines

P1 por `build_model(inlet={'Y': ω_in})` e P2 por `set_state(Sa=Sa0, Y=c_s)`, que reinicia `_inv0` e os acumuladores. O fluxo de entrada acumulado é 0,24034 = ω0·u·t. `salt_err_in` é relativo (normalizado pela maior parcela, cerca de 0,55) (`harness_saltfines.py:251-262`).

## 5. Recálculo independente (de `sf_*_serie.json`, `sf_*_perfis.json` e dos .sel rerodados)

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| vf_code spec S1 salmoura N800 | +0,775 % | +0,7751 % | sim |
| vf_code spec S1 água doce N800 | +2,861 % | +2,8607 % | sim |
| vf_code dev S1 salmoura / água doce N800 | +0,006 / +0,428 % | +0,00598 / +0,4278 % | sim |
| max abs(vf_code dev), 20 rodadas N800 | 2,66 % (S0/B5c/LS1) | 2,6598 %; também S0/B5b/n4p0 −0,533 % | sim |
| max abs(vf_code spec), 20 rodadas | 5,10 % | 5,099 % | sim |
| spread em τ, spec (salmoura/água doce) | 0,773 / 2,83 % | 0,7730 / 2,8278 % | sim |
| spread em τ, dev | 0,006 / 0,427 % | 0,0060 / 0,4270 % | sim |
| spread em malha, dev | 0,203 / 0,977 % | 0,2035 / 0,9772 % | sim |
| ordem da largura em dx (200–800) | 0,853 / 0,823 | 0,8526 / 0,8228 | sim |
| ordens do offset em τ | [1,16; 1,69] / [1,11; 1,41] | [1,162; 1,688] / [1,108; 1,409] | sim |
| dt/2 (N = 400), dev / spec | 0,009 e 0,094 % / 0,119 e 0,039 % | −0,0089 e −0,0945 % / −0,1193 e −0,0391 % | sim |
| salt_err_in máx; rodadas acima de 1e-12 | −1,495e-11; 28/38 | −1,4948e-11; 28/38 | sim |
| invariantes | 2,6e-16 | max(Y − c_s) = 8,3e-17; max A = 2,6e-16; min Sa = 2e-103 | sim |
| rel_P dev, 12 casos com n da lista | max −0,533 % | −0,5329 % | sim |
| rel_P dev, n casado S0/B5c/LS1 | +2,66 % | +2,660 % | sim |
| δ_estr S1 (4 casos) | +0,126; −0,022; +0,021; −2,47 % | +0,126; −0,022; +0,021; −2,473 % | sim |
| δ_estr S0 máx | −27,6 % | −27,637 % | sim |
| desvio físico S1 (B5b/B5c × LS1/LS0) | +4,07; +4,22; +8,25; +7,82 % | +4,07; +4,22; +8,25; +7,82 % | sim |
| desvio físico S0 | +18,7; +16,6; +33,3; +27,0 % | +18,72; +16,64; +33,30; +26,98 % | sim |
| S0/S1 na mesma carga | 1,141; 1,232; 1,119; 1,178 | 1,1408; 1,2315; 1,1192; 1,1777 (RH 1,1355; 1,2310; 1,0949; 1,1732) | sim |
| diagnóstico L = 40 (5 casos), dev | ≤ 4e-5 %, um caso 0,035 % | 3e-5; −1e-5; 4e-5; 3,46e-2; 3e-5 % | sim |
| diag τ = 0,05, S0/B5c/LS1 | +0,106 % | +0,1061 % | sim |
| discretude PHREEQC | 0,906 célula | 0,9061 célula | sim |
| ponte 60 °C | 0,51659 / 0,61031 | 0,516593 / 0,610311 | sim |
| offset τ = 0,2/0,05/0,0125 (salmoura) | 0,0975; 0,0195; 0,00188 | 0,09750; 0,01947; 0,00188 | sim |

x_f da série coincide com L − ΣSa·dx/Sa0 recalculado dos perfis nos três instantes salvos (diferença 0).

**Verificação nova do transitório.** As rodadas S1/B5c/LS1 com N = 400 em L = 10 e N = 1600 em L = 40 têm o mesmo dx (0,025) e o mesmo dt. Suas trajetórias x_f(t) coincidem a 2,6e-7 até x_f = 7, e o ajuste em x_f ∈ [6, 8] dá +0,688 % (L = 10) e +0,689 % (L = 40). O excesso de velocidade na janela dev de L = 10 é, portanto, transitório de partida e não efeito de saída. O efeito de saída só aparece além de x_f ≈ 8 (Y_out − c_s = −2e-5 em 0,8 L). Em L = 40 a inclinação local cai para 0,029 % em [10, 16] e 0,0004 % em [16, 32]. A conclusão "a velocidade assintótica é a RH" está confirmada.

## 6. Referências analíticas (derivação própria)

As previsões da matriz (0,7297/0,7012, +4,1 %; 0,8277/0,7976, +3,8 %; S0: 0,829/0,906) foram reproduzidas. Também foi derivada a onda progressiva do modelo contínuo (`aud05/tw.py`). Com ξ = x − v_f·t, o invariante dá δ = c_s − Y = v_f(1 − c_s)·s/(u − v_f·φ), com s = Sa0 − Sa e φ = φ0 − Sa. A taxa é r = min(φδ, Sa)/τ e dSa/dξ = r/v_f. Há dois trechos:

- trecho de cauda, limitado por Sa: Sa ∝ exp(ξ/(v_f·τ));
- trecho de cabeça, limitado pelo déficit: comprimento λ = τ(u − v_f·φ)/[φ(1 − c_s)].

Resultados (largura 10–90 % / offset):

| Caso | Analítico | Medido (N = 800) |
|---|---|---|
| S1 salmoura LS1, τ = 0,2 | 1,206 / +0,106 | 1,251 / 0,0975 |
| S1 água doce LS1, τ = 0,2 | 1,260 / +0,150 | 1,310 / 0,143 |
| S1 salmoura n = 4, τ = 0,2 | 1,286 / −0,069 | 1,315 / −0,073 |

Extrapolada com a ordem 0,85, a largura da salmoura tende a 1,201, a 0,5 % do analítico. A forma da frente é, portanto, verificada, desde que a referência seja esta e não α_num + v·τ = 0,679 (a referência da matriz está errada e só foi registrada).

O offset contínuo é **exatamente** proporcional a τ, porque a onda escala com τ: 0,106; 0,0265; 0,0066 para τ = 0,2; 0,05; 0,0125.

## 7. Pontos materiais

1. **Offset em τ.** A matriz pede "offset → 0 em 1ª ordem com τ" (JSON: "linearly in tau"). O implementador fixou uma faixa bilateral de 0,7 a 1,3 e, depois de ver ordens 1,2 e 1,7, passou a usar uma faixa unilateral (≥ 0,7). Com a faixa original, o critério falha (LEIAME §8, item 3). Isso é troca de critério após resultado. O LEIAME (§6.1) também interpreta a ordem 1,4–1,7 como "componente que cai mais rápido que τ". Pela onda progressiva, o offset do modelo é linear em τ. Em τ = 0,0125 o medido (0,00188) está 72 % abaixo do analítico (0,0066), porque v_f·τ = 0,030 é só 2,4 dx (Da_dis = 0,30). A superlinearidade é, portanto, erro de discretização, não física.
   **Correção:** restaurar a faixa a priori (reprovado, classe D) ou comparar o offset com a onda analítica com refino de dx em τ = 0,0125, e corrigir o texto.
2. **Achado 3 para o autor.** "O comprimento cinético é v_f·τ, não v·τ; largura = 2,57 v_f·τ (salmoura)." Nos próprios dados, com τ = 0,2 e N = 800, a largura fica entre 1,25 e 1,31 enquanto v_f/v varia de 0,48 a 0,83: largura/(v_f·τ) vai de 2,57 (LS1) a 4,07 (S1/n = 4), e largura/(v·τ) de 1,88 a 1,97. Analiticamente, a largura combina a cauda v_f·τ com a cabeça τ(u − v_f·φ)/[φ(1 − c_s)].
   **Correção:** reescrever o achado com a forma analítica (ou retirá-lo) e substituir a referência α_num + v·τ pela largura da onda progressiva.

## 8. Pontos menores

- `salt_err_in_max` classificado como M. Pela tabela 2.6, M exige contradizer a forma fechada, e aqui o próprio texto diz que não é erro de modelo. O registro adequado é um desvio de especificação (critério de 1e-12 inviável com `snes_atol = 1e-11`), mantendo a reprovação. Além disso, "1,5 × snes_atol" compara um erro relativo com uma tolerância absoluta, e "cai com N" não vale: os valores por N são −9,9e-12, −1,5e-12, 8,6e-13 e 2,8e-12, sem monotonia.
- "Y ≤ c_s com excesso máximo 2,6e-16" (LEIAME §6.1): 2,6e-16 é max A; o máximo de Y − c_s é 8,3e-17.
- "O transitório decai com o refino de malha": na janela spec, a água doce converge para cerca de 2,86 % (4,04; 3,12; 2,88; 2,86). O transitório é do modelo contínuo com τ finito; o rótulo D só se apoia no refino de τ.
- O resumo cita os 12 casos com n do PHREEQC "dentro de 0,53 %" só na janela dev. Na janela spec, 2 dos 12 passam de 1 % (S1 e S0, água doce, n = 1,6029: +1,96 % e +2,03 %). Está em T3, mas não no resumo.
- Inclinação do PHREEQC em T5: sensível aos pontos de borda (seção 3).
- O piso de tolerância de V01 (largura da banda de c_s = 3,44 %) não é discutido. O desvio físico de S1 (+4 %) tem a mesma ordem da incerteza de calibração de c_s. A atribuição E é algébrica e vale para os valores centrais.
- Refino de malha e de τ só com S1. A matriz é ambígua quanto a isso.
