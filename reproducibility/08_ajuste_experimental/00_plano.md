# 08 — Ajuste do saltfines a ensaios de testemunho: plano (etapa 1)

Data: 2026-11-16. Estado: **aguardando aprovação do orquestrador**. Nada foi rodado além dos dois testes curtos da seção 5.
saltfines na revisão `0a5f861` (com `README.md` e `physics.py` modificados e não commitados no repositório; não toquei neles).
Páginas = página física do PDF em `remote/`.

## 1. Conjunto escolhido

Nenhum candidato cumpre os seis critérios. A escolha é a que deixa menos coisas fora do modelo, e o plano declara o que cada conjunto não permite concluir.

### 1.1 Principal (sal, β_a): Rostami et al. (2025), Energy Fuels 39(9), 4395–4411, EXP-1 com o controle EXP-3

- Periódico com revisão por pares. `rostami_etal_2025.pdf`, pp. 3–13.
- Condições: scCO2 seco a **50 °C e 160 bar**, praticamente o estado do TC-B (50 °C, 150 atm). Arenito Gassum (Stenlille), composto de dois plugues (C10 na entrada, C13 na saída; 144,2 mm; φ 25,46 %; k_gás 157,9 mD). 200 VP de CO2 em condição de reservatório.
- k medido **seco, a gás (N2), com o sal no lugar**, por plugue, antes da limpeza: é a grandeza que `k_glob` representa (média harmônica de k/k0).
- Tudo em tabela, por plugue: φ, k, volume de poro e massa seca antes e depois (Tab. 5, p. 7), água final (Tab. 6, p. 7), os mesmos itens depois de limpar o sal (Tab. 7, p. 7).
- O controle EXP-3 (CO2 úmido, **mesmos plugues**) dá, sem ajuste, a saturação de água remanescente só por deslocamento (48,2 %; 41,8 e 54,4 % por plugue; Tab. 9, p. 9) e o k_r do CO2 nesse ponto (0,40; Tab. 11, p. 14). A permeabilidade à salmoura é 121,2–123,6 mD (pp. 4, 10) e a viscosidade da salmoura, 0,798 cP (p. 3).
- Limites: um ensaio só, sem réplica. Salmoura de formação com Ca e Mg (NaCl é 81 % do TDS; 16,63 % em massa de NaCl equivalente), fora de "NaCl puro". Vazão em degraus de 200 a 1000 mL/h. **Sem finos**: "no signs of fine production" (p. 6), e depois da limpeza k muda −2,87 %, dentro do erro do permeâmetro (4 %, p. 4). Logo este conjunto fixa β_a e dá só um teto para o dano por finos.
- Inconsistência interna a tratar como incerteza: o ganho de massa seca (2,20 g, cerca de 1,0 mL de halita) e a perda de volume de poro (2,56 mL, Tab. 5) diferem por um fator 2,5. Depois da limpeza a massa fica 2,05 g **abaixo** da inicial (Tab. 7), atribuída a perda de grãos; se a perda ocorreu no ensaio, o sal seria 4,25 g.

### 1.2 Secundário (finos e série de salinidade): Md Yusof et al. (2021), SPE J. 26(3), 1455–1468, com o ponto de 0 ppm de Md Yusof et al. (2022), JPEPT 12, 2191–2202

- Periódicos com revisão. Berea B1 (183–203 mD, φ 20 %, 7,62 × 3,81 cm), 60 °C, scCO2, NaCl. Números no texto: RIC de 4,7 % (só salmoura saturada de CO2), 7,4 % (só scCO2) e 13,6 % (sequência) a 30 000 ppm (2021, p. 5); 6,0 e 27,3 % a 6 000 e 100 000 ppm (2021, p. 7); 5,3 % a 0 ppm (2022b, p. 6); 23,6 % a 5 cm³/min (2021, p. 6).
- **Problema de protocolo, que decide o papel deste conjunto.** k_f é permeabilidade ao **líquido**, medida injetando 30 VP da salmoura de origem depois do scCO2 (2021, p. 4; 2022b, p. 5, passo d). Essa salmoura está longe da saturação em halita e redissolve o sal. Na física do próprio modelo (redissolução com τ_s), o dano por sal seria nulo na hora da medida. Os autores atribuem a tendência com a salinidade ao sal. O modelo não tem como reproduzir essa leitura sem supor que k_f foi lido antes de o sal dissolver.
- Uso proposto: (i) β_f pelo ponto sem sal (0 ppm, 5,3 %), que é dano que a ressaturação não remove; (ii) teste **declarado como contrafactual**: se o sal ainda estivesse no lugar, o β_a de Rostami preveria a série de salinidade? A conta de ordem de grandeza diz que não: são precisos β_a ≈ 300 para dar os 22 pontos a 100 000 ppm, contra β_a ≲ 25 em Rostami. A divergência entre os dois conjuntos é um resultado e vai para o artigo como limitação.
- Fora do modelo: a pré-lavagem de 65 VP com salmoura carbonatada (a entrada do modelo é CO2; o influxo de sal dissolvido é nulo na tabela de equações); a pressão de poro não é dada com clareza ("12.4 MPa injection", 2021, p. 4); o máximo de dano em 5 cm³/min.

### 1.3 Teste do fechamento sem simulação: Bacci et al. (2011), Energy Procedia 4, 4450–4456

Quatro pares (Δφ, k/k0) medidos secos num mesmo testemunho (Tab. 2, p. 5). Com Δφ medido, a Eq. `eq:Rdmg` com Kozeny–Carman dá k/k0 sem rodar o modelo. Serve de previsão fora da amostra para o β_a ajustado em Rostami. Conta prévia: os quatro pares pedem β_a entre 10 e 22.

### 1.4 Por que não os outros

| Candidato | Motivo |
|---|---|
| Jeddizahed & Rostami (2016) | Só sal. k_gás final medido com S_w ≈ 41 % e comparado ao k seco inicial (p. 2–3, 6): mistura k_r com sal, sem ensaio-base. O vapor coletado (≈ 20 % da água em 140 VP, Fig. 2) é 3 a 4 vezes o do equilíbrio. Um testemunho reutilizado. |
| Keykhosravi et al. (2025) | Separa sal (gás) de finos (líquido) e tem tabela, mas usa CO2 **gasoso** a 22 °C e 2 MPa, com 10⁴–10⁵ VPI até secar; S_w residual 0,62–0,68 por dedilhamento. Uma salinidade; a razão ao gás vai de 1,0 a 5,4 entre rochas: seria um β por testemunho. Custo inviável (seção 5). |
| Keykhosravi (2026), Nguyen (2024a, b), Amir (2025) | Congresso, sem revisão por pares. Mesmos dados de Keykhosravi (2025) nos dois primeiros. |
| Sokama-Neuyam (2017) | Partículas artificiais em ensaios separados; o acoplamento é só do modelo deles. |
| Sokama-Neuyam (2023) | β mistura sal e k_r; valores só em figura sem unidade de eixo. |
| Sokama-Neuyam (2022), Yusof (2022c) | Revisões. |
| Peysson (2014) | N2, não CO2; refluxo capilar dominante. |
| Ott (2021) | Dolomito multiporoso; k efetiva; o dano vem do refluxo micro→macro (H5). |
| Othman (2018) | Sem evaporação (CO2 saturado de salmoura). |

## 2. Dados a extrair (→ `dados/*.json`, com página, valor e incerteza)

| Arquivo | Conteúdo | Fonte |
|---|---|---|
| `rostami2025_exp1.json` | por plugue e composto: L, φ, k, V_poro, massa seca antes/depois (com sal) e depois da limpeza; água final; vazões; 200 VP; precisão 1 % (φ) e 4 % (k) | Tabs. 1, 4, 5, 6, 7; pp. 3–7 |
| `rostami2025_exp3.json` | S_w remanescente por plugue, k_r do CO2, k à salmoura, viscosidade, composição da salmoura | Tabs. 2, 9, 11; pp. 3–4, 9, 14 |
| `yusof2021.json` | RIC por esquema, salinidade e vazão; geometria; T; k inicial por testemunho | texto pp. 4–7; Tab. 3 |
| `yusof2022b.json` | RIC a 0 ppm; passos do protocolo | pp. 5–6 |
| `bacci2011b.json` | quatro pares (Δφ, Δk), com a divergência entre tabela e texto | Tab. 2, pp. 5–6 |

Nenhuma digitalização é necessária para o ajuste. Só se o orquestrador quiser a série temporal da permeabilidade aparente ao CO2 de Rostami (Fig. 4, p. 7) é que haverá leitura de figura, com `pdftoppm -r 300` e incerteza registrada.

## 3. Mapeamento experimento → `Params`

### 3.1 Unidades de `Params`

Comprimento, tempo e velocidade são adimensionais e só entram por grupos. Com L = 100 e u = 1, um VPI dura φ0 L/u unidades de tempo (30 no TC-B; 25,46 com a porosidade de Rostami). `tau_*` e `eps_diss` estão nessa unidade de tempo; `lambda_*` em 1/comprimento; β e σ por volume total de rocha.

Grupos que definem o problema (valor no TC-B):

| Grupo | Definição | TC-B |
|---|---|---|
| Damköhler da cristalização | φ0 L/(u τ_s) | 150 |
| do encalhe | φ0 L/(u τ_strand) | 600 |
| do destacamento | φ0 L/(u τ_men) | 300 |
| da dissolução mineral | φ0 L/(u ε γ) | 47,6 |
| filtração | λ_s L, λ_f L | 50, 50 |
| volumes injetados | t u/(φ0 L) | 10 |
| termodinâmicos | c_w, c_g, ω0, c_s, c_e | PHREEQC |
| escoamento | μ_g/μ_l, S_wr, n_g, n_w, k_rg^max | Brooks–Corey |
| finos | σ_ai/φ0, B, b_λ, χ | 0,133; 1; 5; 1 |

Como farei: mantenho L = 100 e u = 1 e trabalho em VPI, de modo que o testemunho é "um domínio TC-B" com os mesmos grupos cinéticos. A tese não dá τ nem λ em unidades físicas, então não há como reescalá-los para 14 cm; isso é declarado, e os grupos cinéticos entram na sensibilidade (Da e λL divididos e multiplicados por 10). O VPI do modelo é comparado ao VP em condição de reservatório do artigo. A vazão em degraus não entra: com os grupos fixos o modelo não depende da vazão.

### 3.2 Origem de cada parâmetro

| Origem | Parâmetros |
|---|---|
| Artigo experimental | φ0; S_wr e k_rg^max (EXP-3); μ_l; VPI; posição da junta entre plugues; salinidade |
| PHREEQC 3.8.6, `pitzer.dat`, no estado do ensaio (procedimento de `PROPOSTA.md`, base mista) | ω0 (sem CO2), c_s (com CO2), c_g aparente, c_w; c_e; μ_g de correlação declarada |
| TC-B, sem mudança | n_g, n_w, cinéticas (τ, λ, ε), b_λ, χ, n_KC, pisos numéricos |
| Ajustados | β_a (Rostami); β_f (Yusof, 0 ppm) |
| Ligados ao dado, não ajustados | σ_ai e c_e: rodada com os do TC-B e rodada sem finos nem dissolução (Rostami não viu finos) |

Salmoura de Rostami: duas leituras, as duas no PHREEQC. (a) NaCl equivalente a 3,18 mol/L; (b) composição da Tab. 2, com o volume de sólidos na secagem total. A diferença entra como incerteza de ω0.

### 3.3 Observáveis

- k_pós/k_pré por plugue = média harmônica de k/k0 em cada metade do domínio, calculada a posteriori sobre os perfis salvos.
- O ensaio seca os plugues em estufa antes de medir. O sal ainda dissolvido no fim da rodada é somado a σ_s (correção de estufa), e o resultado é dado com e sem ela.
- Δφ por plugue, água final por plugue e massa de sal: saídas do modelo sem parâmetro ajustado.

## 4. Realimentação da permeabilidade (item 4 do pedido)

Lido no código: com `gas_damage_split = 0`, `R_dmg` só aparece em `krg_eff = krg / R^split` (`state.py`), que vira `krg`. β_a e β_f não entram em nenhum fluxo nem taxa: `lam_amp` usa σ, não β, e a velocidade é prescrita (`uniform_flow`). A porosidade depende de σ, mas não de β.

Teste numérico (`Params()` com 400 células, 2 VPI): rodadas com (β_a, β_f) = (1000, 500) e (10, 3) dão os nove campos idênticos (diferença máxima 0,0) e o mesmo número de passos (3003). `k_glob` recalculado a posteriori dos perfis reproduz o do modelo a 4·10⁻¹⁷ (0,120269 e 0,875482). Logo os β se ajustam sobre perfis salvos.

`k_glob` em `observables.py` é |domínio| / ∫(k0/k) dx, com k/k0 = (φ/φ0)^n [(1−φ0)/(1−φ)]² / R^(1−χ_d) e R = 1 + β_a σ_s + β_f σ_f: a média harmônica, que é o que um ensaio em série mede.

## 5. Custo medido

| Rodada | Passos | Tempo |
|---|---|---|
| 400 células, dt_max 0,02, 2 VPI | 3003 | 114 s (38 ms por passo) |
| 100 células, dt_max 0,2, 20 VPI (parâmetros de Rostami) | 3013, 3 cortes | 163 s (54 ms por passo) |
| 200 células, dt_max 0,1, 10 VPI (idem) | 3007, sem corte | 152 s (51 ms por passo) |

O custo por passo quase não depende da malha; o que manda é o número de passos. A 8 s por VPI (150 passos por VPI), 200 VPI levam cerca de 27 min por rodada, e 70 VPI (Yusof) cerca de 10 min. Com 16 processos, a campanha (cerca de 10 rodadas de Rostami e 10 de Yusof, mais a sensibilidade) cabe em 1 h a 1 h 15 de relógio. Vou testar dt_max maior antes de lançar. Keykhosravi pediria 10⁴ VPI por rodada (mais de um dia): fora do orçamento.

Sinal prévio (100 células): a zona seca cobre 3 % do domínio a 10 VPI e 8 % a 20 VPI, e a saturação média de água cai de 0,530 para 0,492. Extrapolando, em 200 VPI o modelo secaria algo como 60 % do testemunho, com incerteza grande; o ensaio terminou com 4 % de água. O plugue de entrada deve secar nos dois; o de saída, provavelmente só no ensaio. As duas malhas concordam a 10 VPI (3,0 e 3,5 % de zona seca).

## 6. Ajuste, previsão, métrica

- **β_a**: um parâmetro, ajustado ao k_pós/k_pré do plugue de **entrada** de Rostami (seco no modelo e no ensaio).
- **Retidos (previsão)**: k do plugue de saída e do composto; Δφ dos dois plugues; água final dos dois; massa de sal; os quatro pares de Bacci (fechamento); a série de salinidade de Yusof, como contrafactual.
- **β_f**: um parâmetro, pelo ponto de 0 ppm de Yusof. Um ponto para um parâmetro: é calibração por construção, sem resíduo, e será dito assim. Retidos: 4,7 % (só salmoura carbonatada) não é representável; 7,4 % (só scCO2) e a série de salinidade entram como comparação.
- **Incerteza**: Monte Carlo sobre a precisão declarada (4 % em k, 1 % em φ) e sobre as duas leituras da massa de sal; ajuste alternativo pelo plugue de saída (deixar um de fora). Correlação entre β_a e β_f só existe se os dois forem ajustados no mesmo dado; em Rostami o dano por finos entra como teto.
- **Métrica**: erro absoluto em k_pós/k_pré (pontos percentuais) e erro relativo nas grandezas de balanço.
- **Sensibilidade**: S_wr (0,418; 0,482; 0,544), τ_s e λ (×0,1 e ×10), malha (100, 200, 400), com e sem finos, as duas leituras da salmoura, n_KC (2 a 4).

## 7. Figura planejada

`calibration.pdf`, 17,8 cm, três painéis, em inglês, fundo branco, estilo de `base_case.py`.
(a) Rostami: perfis do modelo, σ_s(x) e S_w(x) a 200 VPI, com a junta dos plugues e as médias medidas por plugue.
(b) Rostami: k_pós/k_pré por plugue, medido contra modelo; marcador cheio no ponto ajustado e vazio nos previstos; barras repartidas em Kozeny–Carman, bloqueio por sal e finos; pontos de Bacci.
(c) Yusof: RIC contra salinidade, com os dados, a previsão com o β_a de Rostami e a curva com β_a aparente, rotulada como contrafactual.

## 8. Riscos

1. O ajuste de β_a é pouco informativo sobre o transporte: com o plugue seco, σ_s sai do balanço de sal e β_a sai do fechamento. O modelo entra na quantidade de sal retida e na extensão da secagem, que são previsões.
2. β_a pode ser compatível com zero em Rostami: só Kozeny–Carman com o Δφ medido já dá −18,7 % contra −21,3 % medidos no composto.
3. O modelo deve secar menos que o ensaio (60 % contra 96 %) e reter mais sal (≥ 48 % do inicial contra 29 a 56 % medidos), porque não tem refluxo capilar nem o deslocamento tardio das vazões altas.
4. Os dois conjuntos pedem β_a diferentes por uma ordem de grandeza ou mais. O artigo teria de dizer que β_a não é transferível e que o valor de 1000 da tese está acima do que os dados com k seco sustentam.
5. β_f fica apoiado em um ponto de um ensaio com pré-lavagem que o modelo não representa.
6. Salmoura de Rostami com Ca e Mg: os cloretos de Ca e Mg não secam como halita.
7. Prazo: se as rodadas de 200 VPI não convergirem com dt_max grande, reduzo a sensibilidade antes de reduzir a malha.

## 9. Alternativa, se o orquestrador preferir

Fazer de Yusof o conjunto principal (série de salinidade com sal e finos, sete pontos, ajuste de β_a e β_f em dois pontos e previsão dos demais). A conta prévia indica boa concordância (dano aproximadamente linear em ω0). Não recomendo: a concordância dependeria de supor que o sal estava no lugar numa medida feita depois de 30 VP de salmoura, e um árbitro veria isso.
