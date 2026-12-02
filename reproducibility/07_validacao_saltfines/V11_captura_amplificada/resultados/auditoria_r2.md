# V11: auditoria adversarial, rodada 2

Auditor independente. Data: 2026-10-09. Escopo: a versão 2 de `V11_captura_amplificada/` (LEIAME §6.3, §6.6, §7 a §12, linhas novas de `veredito.json`, `tabela_realimentacao_ln.csv`, fig. 10, `roda_f4.py` e saídas F4), mais a reconferência das métricas-chave a partir das saídas brutas. Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. Os scripts do auditor ficam num diretório temporário não arquivado (`aud2.py`, `aud3.py`, `aud4.py`, `teoria.py`), não importam `compara.py` nem `v11_comum.py` e leem só os CSV/JSON de `resultados/saltfines`, `resultados/phreeqc`, `perfil_Sa_*.csv`, `f4_*.csv` e o `F4_varredura.csv` da bateria. Não houve rodada nova de Firedrake nem de PHREEQC.

**Veredito: confirmed.** As métricas-chave recalculadas concordam com as reportadas (seção 2). O problema material da rodada 1 (M1) foi corrigido, e a correção se sustenta. Uma derivação analítica do auditor (seção 3) prevê o resíduo que não cai, sem nenhum ajuste, a ≤ 5·10⁻⁴ em ln nos 6 pares (λ, b). Ficam só imprecisões menores de redação (seção 4).

## 1. Especificação, unidades e entradas

- Especificação: os itens conferidos na rodada 1 não mudaram (scripts de rodada e `pqi/` com data anterior à auditoria r1; nenhuma rodada refeita). Os desvios 1 a 10 do LEIAME §8 estão justificados. O desvio 7 agora diz "explicitado", e as formas literais aparecem como desvio da especificação (classe `none`, rotulada na nota), como pedido.
- β ↔ b: b = β·v_b/V_hal = 5·1,05964/0,026994 = 196,27 e 785,09; b = 5 ↔ β = 0,1274. Confere com `mapa_beta_F4_para_b_lambda`.
- Tempo e posição: o PHREEQC full tem 3N shifts de dt = φ0·dx/u, ou seja, t = 7,2 (conferido `max(shift) = 3N` nas 48 entradas full v3). O saltfines tem `t_final` = 7,2. A célula i do PHREEQC (`dist_m` = (i − ½)dx) é a face i·dx, que é comparada com a célula i do saltfines (`i = round(x_E/dx) − 1`).
- Entrada do saltfines: `G_1(1 + k_1 dx)` = 1,0000054·10⁻³ em (0,5; 0; 640; 10⁻³), ou seja, o fluxo de entrada é G0 = P0 (não P0/(1 − P0)). E = G(x_E)/P0 está normalizado corretamente. A hipótese de que o resíduo de (0,5; 0) fosse esse fator, 1·10⁻³, foi testada e descartada.
- PHREEQC: nas 104 saídas, `n_error = 0` e há um único aviso ("Database file from DATABASE keyword is used…"), inofensivo. O F4 local também tem 0 erros. Nenhum caractere não ASCII em `pqi/*.pqi` e `pqi/f4/*.pqi`. Conferi `pqi/v11_F3amp_v3_full_l0.5_b0_N80_c0.001.pqi`: `-time_step 0.03` = dx/v, `-shifts 240` = 3N, `-punch_frequency 80`, `flux flux`, `-dispersivities 80*0`, `-diffusion_coefficient 0`, `temp 50`, `pressure 150` (atm), rate `SAVE −lam·g·amp·vel·c·W·TIME`, com M crescente a partir de `-m 0`.
- Harness: 106 JSON, soma de `n_cuts` = 0.

## 2. Métricas recalculadas (scripts próprios)

| Métrica | Reportado | Auditor | Concorda |
|---|---|---|---|
| identidade literal, P0 = 10⁻⁵ | 8,959e-6 | 8,961e-6 (2,5; 20; 80). A diferença de 2·10⁻⁴ relativa vem do piso aplicado a G_{i−1}, não a G_i | sim |
| identidade literal, P0 = 10⁻⁷ / 10⁻³ | 6,572e-9 / 6,35e-4 | 6,5724e-9 / 6,358e-4 | sim |
| identidade/P0, variação 10⁻⁷…10⁻³ | 0,02224 | 0,0657; 0,0658; 0,0657; 0,0644 → 0,0222 | sim |
| (E/E_DG0 − 1)/P0 | −24,30 … −23,74 | −24,304; −24,331; −24,277; −23,744 | sim |
| E_sf contra DG0 literal | 7,696e-3 | 7,6957e-3 | sim |
| lacuna contra viés DG0, por malha | 2,93e-3; 1,77e-3; 9,79e-4; 5,077e-4 | 2,931e-3; 1,767e-3; 9,788e-4; 5,0767e-4 | sim |
| ordem da diferença (320–640) | 0,9471 | 0,9471 | sim |
| ordem da lacuna λ = 0,5 / 2,5 | 1,009 / 1,136 | 1,0091 / 1,1355 | sim |
| ordem do erro de E, v3 λ = 0,5 / 2,5 | 1,040 / 1,156 | 1,0397 / 1,1561 | sim |
| ordem do erro de E, S1 λ = 0,5 / 2,5 | 1,058 / 1,111 | 1,0581 / 1,1108 | sim |
| PHREEQC faces contra Π e^{−k dx} | 1,531e-7 | 1,5313e-7 | sim |
| PHREEQC célula 1 (dx/2) | 9,59e-13 | 9,590e-13 | sim |
| PHREEQC E contra e^{−Σk dx} | 4,474e-10 | 4,474e-10 | sim |
| PHREEQC contra e^{−Nc} contínuo, N = 640 v3 / S1 | 2,123e-6 / 1,19e-6 | 2,1226e-6 / 1,1903e-6 (N = 320: 1,02e-4) | sim |
| razão de amplificação, N = 640 (v3 0,5 / 2,5; S1 0,5 / 2,5) | 3,651e-3 / 1,856e-2 / 1,727e-3 / 1,048e-2 | 3,651e-3 / 1,8562e-2 / 1,727e-3 / 1,0483e-2; Richardson (2,5; 20) −0,063 % | sim |
| monotonia em b (saltfines / PHREEQC) / em λ | 24/24, 16/16, 24/24 | 24/24, 16/16, 24/24 | sim |
| portador | 1,291e-9 (Sf 1,72e-9) | 1,2911e-9 (Sf 1,717e-9), 16 pares | sim |
| E independe de dt | 4,814e-9 | 4,8139e-9, 16 comparações | sim |
| orçamento P0 = 10⁻⁵ / 10⁻³ | 8,402e-12 / 3,337e-13 | JSON 8,402e-12 / 3,337e-13; pelos perfis ∫(φP + Sf)dx + saída − P0·u·t: 8,398e-12 / 3,27e-13 | sim |
| orçamento menos resíduo de Newton (P + Sf) | 1,09e-14 | ≤ 1,1e-14 (6,833e-12 contra 6,822e-12) | sim |
| n_cuts | 0 (106) | 0 (106) | sim |
| tabela de realimentação em ln (dlnE_sf, dlnE_ph, w, resíduo; 24 linhas) | `tabela_realimentacao_ln.csv` | reconstruída de `G`, `k` (saltfines) e `c_Fn` no shift 3N (PHREEQC); desvio relativo máximo 0 | sim |
| ordens da diferença (2,5; 20) / (2,5; 5) | 0,72; 0,84; 0,93 / 0,82; 0,89; 0,92 | 0,722; 0,837; 0,928 / 0,821; 0,890; 0,918 | sim |
| w·PHREEQC em (2,5; 20), N = 80…640 | −0,439; −0,534; −0,600; −0,641 | −0,4390; −0,5337; −0,6003; −0,6411 | sim |
| resíduo/(Nc·P0), máximo em N = 640 | 0,4495 | 1,129e-3/2,512e-3 = 0,4495 | sim |
| lacuna/diferença de realimentação, λ = 2,5 | 0,0103–0,0118 | reconstruída da mesma tabela; ver seção 3 para a razão ≈ 0,01·(linear/real) | sim |
| F4 saída (soma medida / por diferença) | 0,02071 / 0,02087 pp | 0,020709 (caso 1) / 0,020867 (caso 7); retida 0,0186 pp | sim |
| F4 frações (λ = 2, r_fc = 100) | 25,905 %; 2,427 %; 0,0137 % | 25,905 %; 2,4268 %; 0,0137 % | sim |
| F4 ln E(β)/ln E(0) | 2,75/6,58 (λ = 2); 3,35/8,72 (λ = 10) | 2,753/6,584; 3,354/8,720 | sim |
| F4 fator 1 + β·n_hal na célula 1 (caso 8) | 20,78 média; 41,9 final | 20,777 (shifts 0–59); 41,913 (shift 60) | sim |
| `f4_perfis_final_local.csv` (m6) | rótulos corrigidos | colunas `caso, beta, lambda_1_m, r_fc_g_mol` do caso; valores do PUNCH em `*_punch` | sim |

## 3. Origem da diferença de realimentação: derivação independente

A versão 2 atribui a parte que cai com a malha ao fator de sensibilidade do DG0, 1/(1 + k dx), e o resíduo de (0,5; 0) a um termo estrutural O(P0). Testei as duas afirmações com uma teoria de 1ª ordem em P0, no contínuo, feita sem os dados.

Sejam Sf(x, t) = k0·u·G_s(x)·(t − t_a(x)), com frente abrupta, e δk = (∂k/∂Sf)·Sf, onde ∂k/∂Sf = λ[−lam_amp/(φ0 − φ_min) + g·b/φ0]. A perturbação de ln G se propaga pela característica (φ/u)∂_t η + ∂_x η = −δk e dá η(x_E, t) = −(t − t_a(x_E))·∫_0^{x_E} (∂k/∂Sf)·k0·u·G_s dx. O tempo de chegada é φ0·x_E/u no PHREEQC e ∫(φ0 − Sa)dx/u no saltfines. O saltfines tem ainda o termo d(φP)/dt = φ ∂_t P − P·∂_t Sf, isto é, uma captura efetiva k(1 − P), que soma +∫kP dx ≈ P0(1 − E0) ao ln E. Com o fator 0,99, que desconta a rodada de 10⁻⁵ (`teoria.py`), obtive:

| (λ, b) | PHREEQC obs. N = 640 / teoria | estrutural previsto (poro + (1 − P)) | resíduo `sf − w·PH`, N = 640 | Richardson(sf) − PH |
|---|---|---|---|---|
| (0,5; 0) | +0,01052 / +0,01052 | +2,2e-4 + 9,1e-4 = +1,13e-3 | +1,13e-3 | +1,13e-3 |
| (0,5; 5) | −0,02486 / −0,02517 | −5,2e-4 + 9,6e-4 = +4,4e-4 | +4,0e-4 | +4,4e-4 |
| (0,5; 20) | −0,1347 / −0,1375 | −2,83e-3 + 9,9e-4 = −1,84e-3 | −2,37e-3 | −2,00e-3 |
| (2,5; 0) | +0,06724 / +0,06731 | +3,3e-4 + 9,6e-4 = +1,28e-3 | +1,29e-3 | +1,24e-3 |
| (2,5; 5) | −0,1398 / −0,1530 (não linear) | +2,4e-4 | −1,2e-5 | +6,2e-4 |
| (2,5; 20) | −0,689 / −0,816 (não linear) | −3,96e-3 + 9,9e-4 = −2,97e-3 | −3,08e-3 | (não assintótico) |

Conclusões:
- A teoria reproduz o PHREEQC a 2·10⁻⁵ em ln nos casos lineares, sem nenhum parâmetro livre.
- Nos 6 pares, a diferença saltfines − PHREEQC que não cai com a malha é a soma prevista de dois efeitos estruturais do modelo do saltfines que o PHREEQC (água fixa por célula) não tem: o termo (1 − P) da acumulação d(φP)/dt e a chegada antecipada pelo poro φ0 − Sa. A soma bate a ≤ 5·10⁻⁴ em ln. O resto cai em 1ª ordem com o fator w do DG0, como a versão 2 afirma. A classificação D da parte dependente da malha está correta.
- Em (0,5; 0), o resíduo de 1,1·10⁻³ é 80 % termo (1 − P) e 20 % poro. A atribuição do LEIAME ("termo estrutural O(P0) de (1 − P) e da acumulação") procede.
- O critério `resíduo ≤ Nc·P0` é frouxo, mas válido como cota: ∫kP dx ≤ Nc·P0. A previsão analítica acima poderia substituí-lo como critério a priori (sugestão, não exigência; o LEIAME já declara que a escala foi fixada depois de ver os dados).
- A razão `lacuna_P0_1e-5_proporcional_a_dif_de_realimentacao` ≈ 0,011 > 0,0101 = 0,01/0,99 em (2,5; 20) é coerente com a não linearidade em P0 = 10⁻³: a teoria linear dá −0,816 contra −0,689 observado, e 0,0101·0,816/0,689 = 0,012.

## 4. Problemas

### Material

Nenhum.

### Menores (redação; não mudam veredito nem classes)

- **n1. Papel do poro na realimentação.** O §6.6 diz que uma diferença transitória de poro "iria no sentido oposto … e não cairia com a malha", e o desvio 9 (§8) diz que "a diferença na realimentação não vem daqui". Isso vale para a parte que cai com a malha. Para o resíduo que fica, a seção 3 mostra que a chegada antecipada pelo poro φ0 − Sa é a parcela estrutural dominante em b = 20: −2,8·10⁻³ em (0,5; 20) e −4,0·10⁻³ em (2,5; 20), contra +1·10⁻³ do termo (1 − P). Sugestão: dizer que a parte dependente da malha é DG0 e que o piso estrutural é a soma dos termos (1 − P) e de poro.
- **n2. Causa do excesso da ponte F4.** O LEIAME atribui o excesso sobre os 0,02 pp de M2 ao arquivo do banco. M2 §3.6 também rodou o CLI local com o mesmo `pitzer.dat` contra a mesma bateria. O banco explica, portanto, a existência da diferença de ~0,02 pp local − bateria, não o excesso sobre M2. Esse excesso (0,0207 a 0,0209 pp) é compatível com o arredondamento do "≤ 0,02" de M2, que não guardou os valores da varredura (`M2_diferencas_local_vs_bateria.csv` tem só a linha de calcita do F4). A reprovação pode ficar registrada, mas a frase causal deve ser "valor de M2 arredondado; mesma diferença de banco em ambos".
- **n3. Linha `realimentacao_dif_sf_ph_ordem_par_320_640`.** Avalia um único par, (2,5; 20). O "passa" vale só para ele. A nota já lista os demais, e (2,5; 5) também ficaria na janela (0,92). A variável `grandes` em `compara.py:723` não é usada.
- **n4. Identidade literal.** O piso G/G0 ≥ 10⁻⁵ é aplicado a G_i (`compara.py:182`); com o piso em G_{i−1} o valor seria 8,961·10⁻⁶. A diferença é irrelevante para o critério.

## 5. O que se sustenta

- Lei de captura, portador e `lam_amp`: referência independente a 1,5·10⁻¹¹, PHREEQC a 4,5·10⁻¹⁰ da forma fechada, portador a 1,3·10⁻⁹, dt a 4,8·10⁻⁹.
- Lacuna saltfines − PHREEQC = viés do DG0, com resíduo de 1ª ordem (0,947). A diferença na realimentação por Sf também é de discretização, salvo um piso estrutural O(P0) que agora tem previsão analítica.
- As reprovações restantes estão classificadas corretamente: formas literais incompletas da matriz (desvio da especificação), orçamento a 10⁻¹² por tolerância do Newton (classe M, reproduzido pelo resíduo acumulado a 10⁻¹⁴), ordens e razão de amplificação pré-assintóticas em λ = 2,5 (classe D, Richardson −0,06 %) e ponte F4 (sem classe, n2).
- Nada foi ajustado para passar. O único critério definido depois dos dados (escala Nc·P0) está declarado como tal, e a seção 3 mostra que ele também passa contra uma previsão a priori.
