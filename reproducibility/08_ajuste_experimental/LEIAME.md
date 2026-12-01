# 08 — Ajuste do saltfines a ensaios de testemunho

Data: 2026-11-16. Etapa 2 do plano em [00_plano.md](00_plano.md), com os ajustes do orquestrador e do revisor (M5).
saltfines na revisão `0a5f861` (com `README.md` e `physics.py` modificados e não commitados, intocados). Nenhum arquivo do
pacote, da tese ou da pasta 07 foi alterado. Sem commits. Páginas = página física do PDF em `remote/`.
Notação: o artigo escreve **β_s**; no pacote e nos JSON o mesmo coeficiente é `beta_a`.

## 1. Resultado em uma página

| Item | Valor | Onde |
|---|---|---|
| β_s ajustado (k do composto de Rostami, σ_s do modelo, n = 3) | **9,4**; intervalo de 95 %: 0 a 21,5; 4,4 % dos sorteios no piso zero | `ajuste.json: beta_a` |
| Modelo nulo, β_s = 0 (só Kozeny–Carman) | k/k0 = 0,855 contra 0,777 ± 0,044 medido: 1,8 desvio padrão | `rostami.previsoes.classe_b` |
| β_s da tese (1000) | k/k0 = 0,073: rejeitado | idem |
| β_s implícito pelo Δφ medido, sem simulação | entrada 7,2; saída −3,7; composto 3,3 (95 %: −5,6 a 25; P(β ≤ 0) = 0,28) | `rostami.fechamento_direto` |
| β_s condicionado a n | 14,0 (n = 2); 9,4 (n = 3); 5,1 (n = 4) | `rostami.alternativas` |
| β_f (ponto de 0 ppm de Yusof, **com σ_ai = 0,004**) | 22,6 (12,6 a 33,0 para RIC ± 2 pontos) | `ajuste.json: beta_f` |
| β_f com o inventário do TC-B (σ_ai = 0,04) | no piso zero: só Kozeny–Carman já dá 32,1 % contra 5,3 % medidos | `yusof.inventario_TCB` |
| Skin do caso base TC-B em PVI 10 | tese (σ_ai = 0,04): s = 78,86, s_ap = 3,219. Par coerente (σ_ai = 0,004; β_s = 9,4; β_f = 22,6): s = 0,45, s_ap = −4,06. Com σ_ai = 0,04 e β_f no piso: s = 1,46, do qual o sal é 31 % | `caso_base_beta.json`, seção 9 |

**O que os dados sustentam.** Os dados com k medido seco rejeitam β_s = 1000. A perda de volume de poro (Kozeny–Carman)
explica a maior parte da perda de k. O bloqueio de gargantas que sobra não é resolvido por esses dados: β_s é pequeno,
compatível com zero no composto quando se usa o Δφ medido. β_s e n não se separam.

**O que o ajuste não é.** O valor 9,4 usa o σ_s do modelo, que é menor que o Δφ medido (0,0106 contra 0,0141). Parte
dele compensa o erro do modelo na quantidade de sal, como o revisor apontou. Com o σ_s medido, β_s cai para 3,3.

## 2. Arquivos e ordem de execução

```
PY=/home/labmec/Documentos/venv-firedrake/bin/python; export OMP_NUM_THREADS=1
$PY 01_phreeqc.py        # constantes termodinamicas  -> resultados/constantes_phreeqc.{json,md}, pqi/*.pqi
./lanca_rodadas.sh       # 15 rodadas, 15 processos   -> resultados/run_*.{json,npz}, resultados/logs/*.log
./lanca_rodadas2.sh      # 5 rodadas (Yusof, inventario de finos reduzido)
$PY 03_ajuste.py         # ajuste, previsoes, incerteza, sensibilidade, 36 assercoes -> resultados/ajuste.json, ajuste_resumo.md
$PY 06_roda_caso_base.py # TC-B com sigma_ai = 0,004 (11 min) -> resultados/TCB_sai004.{json,npz}
$PY 04_caso_base.py      # consequencia no caso base  -> resultados/caso_base_beta.json
$PY 05_figura.py         # figura -> artigo_ijggc/figures/calibration.pdf e resultados/calibration.png
```

`comum8.py` tem os caminhos e a revisão do pacote. `02_roda.py NOME` roda uma rodada (`--lista` dá os nomes).
`dados/*.json` traz os dados extraídos, cada valor com fonte (tabela e página) e incerteza. Nenhuma figura foi digitalizada.
Cada `run_*.json` traz os `Params` completos, a revisão do saltfines, passos, cortes e tempo de parede.

## 3. Dados

| Arquivo | Fonte | Conteúdo |
|---|---|---|
| `dados/rostami2025_exp1.json` | Rostami et al. (2025), Tabs. 1, 4, 5, 6, 7 (pp. 3–7) | φ, k, volume de poro e massa seca por plugue, antes, depois (com sal) e depois da limpeza; água final |
| `dados/rostami2025_exp3.json` | idem, Tabs. 2, 9, 11 (pp. 4, 9, 14) | controle com CO2 úmido: S_w remanescente 0,482; k_r do CO2 0,40; salmoura |
| `dados/yusof2021.json`, `dados/yusof2022b.json` | Md Yusof et al. (2021), pp. 4–7; (2022), pp. 5–6 | RIC por esquema, salinidade e vazão; protocolo |
| `dados/bacci2011b.json` | Bacci et al. (2011), Tab. 2 (p. 5) | quatro pares (Δφ, k/k0), com as duas leituras onde a tabela diverge do texto |

Rocha de Rostami, como o artigo a descreve: plugues "from the Stenlille-6 well", "Gassum formation in zone 3" (p. 3);
no título, "the Gassum Formation in the Stenlille aquifer, Denmark". Para o texto: *Gassum Formation sandstone from
the Stenlille site*. O sal visível na face de entrada está na p. 14 do PDF (p. 4408 do periódico).

Incertezas: permeâmetro 4 % e porosímetro 1 % (um desvio padrão, Rostami p. 4). A razão k_pós/k_pré tem 5,7 %.
Yusof não declara incerteza nem tem réplicas; adotei ± 2 pontos de RIC. Bacci: 3 % (precisão do método, p. 3).

O "composto" de Rostami na Tab. 5 é a média aritmética dos plugues (0,787). Uso a média harmônica ponderada pelo
comprimento, que é o que dois plugues em série medem: **0,777**.

## 4. PHREEQC: constantes no estado de cada ensaio

PHREEQC 3.8.6, `pitzer.dat`, procedimento de `07_.../caso_consistente/PROPOSTA.md` e `V01_ancoras/compara.py`: ω0 sem
CO2, c_s com CO2 (base mista), c_g aparente, c_w = y V_w/V_m, c_e = ΔCa V_cal/v. Nada foi ajustado.
`01_phreeqc.py` recalcula o estado do TC-B e confere, por asserção, que reproduz `Params()` a 2·10⁻⁴.

| Estado | T (°C) | P (atm) | m (mol/kgw) | ω0 | c_s | c_g | c_w | c_e |
|---|---|---|---|---|---|---|---|---|
| TC-B | 50 | 150,0 | 2,5568 | 0,06513 | 0,14410 | 0,02630 | 0,001559 | 0,001172 |
| Rostami, NaCl equivalente (central) | 50 | 157,9 | 3,4131 | 0,08541 | 0,14413 | 0,02263 | 0,001582 | 0,001113 |
| Rostami, só o NaCl | 50 | 157,9 | 2,6418 | 0,06720 | 0,14413 | 0,02613 | 0,001639 | 0,001174 |
| Yusof, 0 ppm | 60 | 122,4 | 0 | 0 | 0,14527 | 0,03848 | 0,001191 | 0,000630 |
| Yusof, 6 000 ppm | 60 | 122,4 | 0,1033 | 0,00275 | 0,14527 | 0,03773 | 0,001186 | 0,000733 |
| Yusof, 30 000 ppm | 60 | 122,4 | 0,5292 | 0,01398 | 0,14527 | 0,03480 | 0,001169 | 0,000919 |
| Yusof, 100 000 ppm | 60 | 122,4 | 1,9012 | 0,04882 | 0,14527 | 0,02684 | 0,001110 | 0,001057 |

O estado de Rostami difere do TC-B quase só na salinidade: ω0 sobe 31 %, c_g cai 14 %, c_w muda 1,5 %.
A salmoura de Rostami tem Ca e Mg (NaCl é 81 % do TDS). As duas leituras (NaCl equivalente e só o NaCl) dão o
intervalo de ω0; os cloretos de Ca e Mg não secam como halita, e isso fica fora do modelo.
A pressão de poro de Yusof não é clara no artigo ("12.4 MPa injection"); usei 12,4 MPa.

## 5. Mapeamento e rodadas

Unidades de `Params`: L = 100, u = 1; um VPI dura φ0 L/u unidades de tempo. Os grupos cinéticos do TC-B foram mantidos
(a tese não dá τ nem λ em unidades físicas): Damköhler da cristalização φ0 L/(u τ_s) = 127 em Rostami (150 no TC-B,
a diferença é a porosidade), λL = 50. O modelo não depende da vazão quando esses grupos são fixos; os degraus de
200 a 1000 mL/h do ensaio não entram.

| Origem | Rostami | Yusof |
|---|---|---|
| Artigo | φ0 = 0,2546; S_wr = 0,482 e k_rg^max = 0,40 (EXP-3); μ_l = 0,798 cP; 200 VPI; junta dos plugues em x/L = 0,485 | φ0 = 0,20; 70 VPI |
| PHREEQC | ω0, c_s, c_g, c_w (seção 4) | idem, por salinidade; c_e |
| Declarado, aproximado | μ_g = 0,060 cP | μ_g = 0,036 cP; μ_l = 0,50 cP; Brooks–Corey do TC-B |
| TC-B | n_g, n_w, cinéticas, n_KC = 3 | idem, mais finos (σ_ai variado) |
| Finos | **desligados** na rodada central (σ_ai = 0, α = 0, c_e = 0): o ensaio não viu finos | ligados |

Rodadas: 200 células e dt_max = 0,2 (central). Custo medido: 25 888 passos, 247 cortes, 28 min por rodada de
200 VPI; 7 000 passos e 9 a 13 min por rodada de 70 VPI. Balanço de sal fechado a 3·10⁻¹².

Observáveis, calculados a posteriori sobre os perfis (os β não realimentam o escoamento; teste na seção 4 do plano):
k_pós/k_pré de cada plugue é a média harmônica de k/k0 na sua parte do domínio. O ensaio seca os plugues em estufa
antes de medir, então o sal ainda dissolvido no fim da rodada é somado a σ_s ("correção de estufa"). Sem ela, β_s = 19,3.

## 6. Rostami: previsões e ajuste

### 6.1 Classe (a): previsões que não dependem de β (teste do transporte e da secagem)

| Grandeza | Medido | Modelo | Comentário |
|---|---|---|---|
| S_w final, plugue de entrada | 0,0005 | 0,000 | acerta |
| S_w final, plugue de saída | 0,072 | 0,287 | **falha** |
| S_w final, composto | 0,040 | 0,148 | **falha** |
| Fração da água deixada pelo deslocamento que saiu | 0,92 | 0,69 | **falha** |
| Massa de sal retida (g) | 2,20 (massa); 4,25 (se a perda de grãos foi no ensaio); 5,54 (volume de poro) | 3,72 | dentro da faixa das três leituras do dado |
| Δφ/φ, entrada | −6,9 % | −4,2 % | subestima |
| Δφ/φ, saída | −4,1 % | −4,2 % | acerta |
| Δφ/φ, composto | −5,5 % | −4,2 % | subestima |

**Balanço de água do ensaio (pedido 2).** O controle EXP-3 deixou S_w = 0,482 só por deslocamento; o EXP-1 terminou
com 0,040. A diferença são 16,8 g de água a evaporar. Duzentos VP de CO2 carregam no máximo 12,9 g em equilíbrio com
a salmoura inicial (c_w do PHREEQC; 1,574 g de água por litro de gás). A razão é 1,30. Só por evaporação o ensaio não
passaria de S_w = 0,143, e o modelo chega a 0,148, isto é, ao limite do equilíbrio. Logo o ensaio **deslocou mais
salmoura** que o controle, pelo menos 3,9 g, ou 10 % do volume de poro. As causas prováveis são os degraus de vazão
até 1000 mL/h e o fluxo capilar da salmoura para a zona seca. O modelo tem S_wr fixo e não tem pressão capilar (H5),
e não reproduz isso. É uma previsão que falha; nada foi ajustado para fechá-la.
A mesma causa explica a massa de sal: o modelo retém 49 % do sal inicial (o que S_wr manda) e a massa medida é 29 %.

### 6.2 Classe (b): k por plugue

| Plugue | Medido (± 1 dp) | β_s = 9,4 | β_s = 0 (nulo) | β_s = 1000 |
|---|---|---|---|---|
| Composto (**ajustado**) | 0,777 ± 0,044 | 0,777 | 0,855 (+1,8 dp) | 0,073 |
| Entrada (previsto) | 0,683 ± 0,039 | 0,778 (+9,4 pontos; +2,4 dp) | 0,856 (+4,5 dp) | 0,074 |
| Saída (previsto) | 0,892 ± 0,050 | 0,776 (−11,5 pontos; −2,3 dp) | 0,855 (−0,7 dp) | 0,073 |

O modelo dá aos dois plugues a mesma permeabilidade (diferença de 0,1 ponto); o ensaio mede 21 pontos de diferença.
A entrada fica subestimada em dano e a saída, superestimada. O artigo relata sal visível na face de entrada (p. 14).
Isso é acúmulo na face por refluxo capilar, fora de H5. No plugue de saída o modelo nulo é melhor que o ajustado.

**Por que o alvo é o composto.** Ajustar na entrada (β_s = 23,8) transfere para o coeficiente o acúmulo na face que
o modelo não tem. Ajustar na saída dá β_s = 0 (piso). O composto é a única medida que não depende de como o sal se
reparte entre os plugues.

### 6.3 Incerteza e identificabilidade de β_s

- Monte Carlo sobre o permeâmetro (20 000 sorteios, σ_s do modelo): mediana 9,4; 68 %: 3,8 a 15,5; 95 %: 0 a 21,5.
- Perfil da função objetivo: χ²(β_s = 0) = 2,9 com um dado. O modelo nulo não é rejeitado a 95 %.
- Fechamento direto, com o Δφ medido e n = 3 (conta do revisor, conferida): entrada 7,2; saída −3,7; composto 3,3
  (2,3 com o k aritmético da tabela). Monte Carlo no composto: 95 % entre −5,6 e 25; P(β_s ≤ 0) = 0,28.
- Com σ_s pela massa de sal (2,20 g): β_s = 27,6. Com σ_s pela perda de volume de poro (2,56 mL): 1,1. A
  inconsistência interna da Tab. 5 (fator 2,5) alarga o intervalo para cerca de **0 a 30**.
- β_s e n não se separam: 14,0; 9,4; 5,1 para n = 2; 3; 4 (modelo) e 7,6; 3,3; −0,9 (Δφ medido). Os dados
  restringem a combinação.
- Há um parâmetro e um dado no ajuste; não há resíduo nem correlação a reportar. A correlação que existe é entre β_s
  e n, dada acima.

### 6.4 Sensibilidade (β_s reajustado em cada rodada; k com o β_s central)

| Rodada | β_s | k composto com β_s = 9,4 | S_w final | Sal (g) |
|---|---|---|---|---|
| central | 9,4 | 0,777 | 0,148 | 3,72 |
| S_wr = 0,418 | 13,0 | 0,801 | 0,088 | 3,27 |
| S_wr = 0,544 | 6,7 | 0,755 | 0,206 | 4,15 |
| τ_s × 0,1 | 9,4 | 0,777 | 0,148 | 3,72 |
| τ_s × 10 | 9,4 | 0,777 | 0,151 | 3,72 |
| só o NaCl (ω0 = 0,0672) | 16,6 | 0,820 | 0,141 | 2,92 |
| 100 células, dt_max 0,4 | 9,4 | 0,777 | 0,149 | 3,72 |
| 400 células, dt_max 0,1 | 9,5 | 0,777 | 0,148 | 3,72 |
| com finos do TC-B | 0 (piso) | 0,418 | 0,024 | 3,86 |

Malha e passo, a 200 VPI: S_w = 0,1485; 0,1479; 0,1478 e β_s = 9,42; 9,45; 9,46 para 100, 200 e 400 células (dt_max 0,4; 0,2; 0,1).
A cinética da cristalização não influi (Damköhler de 13 a 1300). S_wr e ω0 mandam, porque fixam o sal retido.
Com os finos do TC-B ligados, só a perda de poro por finos retidos dá k/k0 = 0,556 depois de remover o sal; o ensaio
mede 0,971 depois da limpeza. O inventário σ_ai = 0,04 é incompatível com este arenito.

## 7. Bacci: teste do fechamento, sem simulação

Quatro pares medidos secos no mesmo testemunho (St. Bees, 7,78 mD, 45 °C e 80 bar, ciclos de saturação e secagem).
É teste da Eq. `eq:Rdmg` com Kozeny–Carman, não do transporte.

| Ciclo | σ_s medido | k/k0 medido | β_s = 9,4 | β_s = 0 | β_s = 1000 | β_s implícito |
|---|---|---|---|---|---|---|
| 1 | 0,0101 | 0,693 | 0,776 | 0,849 | 0,077 | 22,4 |
| 2 | 0,0315 | 0,403 | 0,454 | 0,589 | 0,018 | 14,6 (17,4) |
| 3 | 0,0432 | 0,331 | 0,337 | 0,475 | 0,011 | 10,0 |
| 4 | 0,0657 | 0,138 | 0,187 | 0,303 | 0,005 | 18,2 (10,8) |

Erro quadrático médio: 5,4 pontos com β_s = 9,4; 16,3 com β_s = 0; 40,3 com β_s = 1000. O melhor β_s para os quatro
pares é 15,1 (3,2 pontos). Entre parênteses, o β_s implícito com os valores absolutos da Tab. 2 onde eles divergem
das porcentagens (2,96 mD no ciclo 2; 15,10 % no ciclo 4). Com as porcentagens, que batem com o texto, não há
tendência monotônica (22, 15, 10, 18); com os valores absolutos, há queda (22, 17, 10, 11). **O dado não decide se a
forma com β constante falha.** Em Bacci o bloqueio é necessário (β_s = 0 erra por 16 pontos), ao contrário de Rostami.

## 8. Yusof: finos e série de salinidade

k_f é permeabilidade ao líquido depois de 30 VP da salmoura de origem, que redissolve a halita. O modelo não injeta
salmoura; a leitura do protocolo é feita a posteriori, removendo σ_s dos perfis ("sal dissolvido antes da medida").

**β_f vem de um ponto e é calibração por construção.** O ponto é o de 0 ppm (RIC = 5,3 %), sem resíduo.
O valor depende do inventário de finos:

| σ_ai | RIC só por Kozeny–Carman (%) | β_f | σ_f médio | β_f × σ_f médio |
|---|---|---|---|---|
| 0,04 (TC-B) | 32,1 | piso zero: não ajusta | 0,0215 | — |
| 0,008 | 4,2 | 2,7 | 0,0042 | 0,011 |
| 0,004 | 0,7 | 22,6 | 0,0022 | 0,049 |
| 0,002 | −1,1 | 58,8 | 0,0011 | 0,068 |

O dado restringe uma combinação de σ_ai e β_f. Ela não é o produto simples, porque os finos retidos também tiram
volume de poro. Com o inventário do TC-B não há β_f ≥ 0 que reproduza o dado. O que se pode dizer: σ_ai não passa muito de 0,008 e,
para σ_ai = 0,004, β_f = 22,6 (12,6 a 33,0). A pré-lavagem de 65 VP com salmoura carbonatada, que gera parte desse
dano (4,7 % no ensaio só com ela), não é representada.

Série de salinidade (σ_ai = 0,004; β_f = 22,6; zona seca em 15 % do testemunho a 70 VPI):

| NaCl (ppm) | RIC medido (%) | Modelo, sal dissolvido antes da medida | Modelo, sal no lugar, β_s = 9,4 | Sal no lugar, β_s = 1000 |
|---|---|---|---|---|
| 0 (**ajustado**) | 5,3 | 5,3 | 5,3 | 5,3 |
| 6 000 | 6,0 | 4,9 | 5,0 | 9,3 |
| 30 000 | 13,6 | 4,2 | 4,8 | 23,0 |
| 100 000 | 27,3 | 3,6 | 6,0 | 50,0 |

O modelo não reproduz a tendência com a salinidade em nenhuma das duas leituras. Para dar 27,3 % com o sal no lugar
seria preciso β_s = 339, contra 0 a 30 nos dados com k seco. Não forcei a concordância. Ou a medida de Yusof viu
sal ainda não dissolvido e concentrado na face, ou a salinidade age sobre os finos por um canal que o modelo não tem
(sal aderido a partículas, visto no efluente; 2021, p. 11). Os pontos a 5 e 10 cm³/min não são representáveis.

## 9. Consequência no caso base TC-B (`resultados/caso_base_beta.json`)

Duas rodadas de origem, as duas com 1000 células, 10 PVI, 210 amostras e vazão imposta:

- **σ_ai = 0,04** (TC-B da tese): `07_validacao_saltfines/caso_consistente/resultados/CP-vazao.npz`;
- **σ_ai = 0,004** (o inventário que o ponto de 0 ppm de Yusof admite; só σ_ai muda em relação a `Params()`):
  `resultados/TCB_sai004.{npz,json}`, de `06_roda_caso_base.py` (15 052 passos, sem cortes, 11 min; pacote do repositório).

`04_caso_base.py` recalcula s, s_ap, K_glob, RD e RD_ap de σ_s, σ_f, D e λ_t salvos. Em cada rodada **confere por
asserção**, antes de trocar os β, que reproduz as séries gravadas pelo modelo com β_s = 1000 e β_f = 500 (`skin_k` e
`skin_ap` das 210 amostras a 2·10⁻⁵, `k_glob` a 10⁻⁶). Na rodada da tese: s = 78,86 (obtido 78,857) e s_ap = 3,219
(obtido 3,2189) em PVI 10. (A tabela de convergência da tese traz 3,220, da rodada CV-N1000.)

Repartição do skin, exata: s = sal total + finos total + dissolução + não aditividade, com
sal total = (Kozeny–Carman só com σ_s) + bloqueio do sal, e o mesmo para os finos. "Kozeny–Carman só com X" é
∫(1/KC(φ0 − σ_X) − 1) w dr. A dissolução abre poro e entra com sinal negativo.

| Conjunto | σ_ai | β_s | β_f | s | s_ap | Sal total (KC + bloqueio) | Finos total (KC + bloqueio) | Dissolução | Não aditivo | K_glob | RD_ap |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `tese` | 0,04 | 1000 | 500 | 78,86 | 3,219 | 24,00 (0,22 + 23,78) | 55,09 (1,24 + 53,85) | −0,23 | 0,003 | 0,093 | 1,414 |
| `beta_s_ajustado_beta_f_tese` | 0,04 | 9,4 | 500 | 55,31 | 1,413 | 0,45 | 55,09 | −0,23 | 0,003 | 0,098 | 1,182 |
| `ajustado` | 0,04 | 9,4 | 0 (piso) | 1,46 | −3,979 | 0,45 (0,22 + 0,22) | 1,24 (1,24 + 0) | −0,23 | 0,003 | 0,869 | 0,488 |
| `ajustado_p97.5` | 0,04 | 21,5 | 0 (piso) | 1,74 | −3,957 | 0,74 | 1,24 | −0,23 | 0,003 | 0,863 | 0,490 |
| `nulo` | 0,04 | 0 | 0 | 1,23 | −3,997 | 0,22 | 1,24 | −0,23 | 0,003 | 0,873 | 0,486 |
| **`consistente`** | **0,004** | 9,4 | 22,6 | **0,45** | **−4,061** | 0,37 (0,21 + 0,17) | 0,33 (0,12 + 0,21) | −0,25 | −0,004 | 1,001 | 0,477 |
| `consistente_p97.5` | 0,004 | 21,5 | 33,0 | 0,76 | −4,034 | 0,59 | 0,43 | −0,25 | −0,004 | 0,977 | 0,481 |
| `nulo_inventario_reduzido` | 0,004 | 0 | 0 | 0,08 | −4,097 | 0,21 | 0,12 | −0,25 | −0,004 | 1,049 | 0,473 |
| `tese_inventario_reduzido` | 0,004 | 1000 | 500 | 22,27 | −2,245 | 17,72 | 4,81 | −0,25 | −0,004 | 0,443 | 0,711 |

O conjunto `beta_s_ajustado_beta_f_inventario_reduzido` (σ_ai = 0,04 com o β_f de σ_ai = 0,004; s = 3,89) continua no
JSON só para rastreio e está marcado como inconsistente. **O par coerente com a Seç. 5 é `consistente`.**

Leitura:
- A conta do revisor confere: no conjunto `ajustado`, o sal responde por 0,45 de s = 1,46, isto é, **31 %**. O resto
  é perda de poro pelos finos retidos (1,24), de um inventário que o dado rejeita, menos a dissolução (−0,23).
- Com o inventário coerente, s = 0,45 (0,08 a 0,76 entre o modelo nulo e os extremos superiores). Sal e finos pesam
  quase o mesmo (0,37 e 0,33) e a dissolução mineral cancela boa parte (−0,25).
- A não aditividade do Kozeny–Carman é desprezível (0,003 e −0,004).
- O skin aparente é negativo em todos os conjuntos com β ajustados (RD_ap ≈ 0,48): a mobilidade do CO2 que substitui a
  salmoura supera o dano. Só com os β da tese e σ_ai = 0,04 ele é positivo.
- A parcela do sal no skin cai de 24,0 (tese) para 0,45 ou 0,37.

**Formato do JSON.**
- `origens.<TCB|TCB_sai004>`: arquivos de campos e de séries, `sigma_ai`, revisão do saltfines e `params` da rodada.
- `assercoes`: reprodução das séries do modelo em cada rodada, os dois números da tese e os números do artigo
  (`ajustado_s`, `ajustado_fracao_do_sal_em_s`, `consistente_s`, `consistente_s_ap`, `consistente_sal_total`,
  `consistente_finos_total`), cada um com esperado, obtido e tolerância.
- `conjuntos.<nome>`: `beta_a` (= β_s), `beta_f`, `sigma_ai`, `origem`, `nota`;
  - `series`: listas de 210 valores: `pvi`, `s`, `s_ap`, `K_glob`, `RD`, `RD_ap`; a repartição `s_kc_sal`,
    `s_kc_finos`, `s_kc_dissolucao`, `s_kc_nao_aditivo`, `s_bloqueio_sal`, `s_bloqueio_finos`; e as somas
    `s_kozeny_carman` (as quatro parcelas de KC), `s_sal_total`, `s_finos_total`;
  - `pvi10`: os mesmos itens na última amostra;
  - `perfis_pvi10`: `x`, `phi`, `sigma_s`, `sigma_f`, `k_k0`, 1000 valores cada.

## 10. Figura

`/home/labmec/Documentos/artigo_ijggc/figures/calibration.pdf` (17,8 cm; texto ≥ 7 pt; inglês; fundo branco; estilo de
`base_case.py`). Conferência: `resultados/calibration.png`.
(a) Rostami, estado do testemunho a 200 VPI: σ_s e S_w do modelo e as médias medidas por plugue.
(b) k por plugue: medido (cheio = ajustado, vazio = retido) e modelo, com a perda repartida em Kozeny–Carman e bloqueio.
(c) Fechamento: Bacci e os plugues de Rostami contra σ_s medido, com β_s = 9,4 (faixa de 95 %), 0 e 1000.

Escolha do painel (c): Yusof ficou no texto e na tabela da seção 8. A comparação dele pede três leituras por ponto e
uma explicação de protocolo, e não se lê num relance. Bacci mostra de imediato as três curvas de β_s contra dado
independente. O caso base não entra nesta figura (vai na Fig. 6, de outro agente). Sem finos nas barras: a rodada
central não tem finos, porque o ensaio não os viu. As curvas do painel (c) usam a porosidade inicial de Bacci (0,2259).

## 11. Limitações

1. Um ensaio, sem réplica, para β_s; um ponto para β_f.
2. Sem pressão capilar (H5): o modelo não acumula sal na face de entrada, não desloca salmoura abaixo de S_wr e não
   depende da vazão. São essas as três falhas vistas (seções 6.1, 6.2 e 8).
3. A medida de Rostami é feita depois de estufa; a correção de estufa supõe que o sal dissolvido deposita onde está.
4. Salmoura de Rostami com Ca e Mg; pressão de poro de Yusof incerta; viscosidades do CO2 aproximadas.
5. Pré-lavagem com salmoura carbonatada e ressaturação final (Yusof) não são simuladas.
6. Partículas injetadas (Yusof 2022b, Sokama-Neuyam 2017) ficaram fora.
7. Os grupos cinéticos são os do TC-B, sem base física para a escala do testemunho; a sensibilidade a τ_s é nula aqui.
8. Bacci testa só o fechamento, em rocha de 7,8 mD e com sal posto por ciclos.

## 12. Referências

As quatro fontes já estão em `thesis/References.bib` e em `artigo_ijggc/refs.bib`: `rostami_etal_2025`,
`bacci_etal_2011b`, `yusof_etal_2021`, `yusof_etal_2022b`. DOIs conferidos no Crossref em 2026-11-16
(10.1021/acs.energyfuels.4c06131; 10.1016/j.egypro.2011.02.399; 10.2118/203843-PA; 10.1007/s13202-022-01453-w).
Nenhuma entrada nova é necessária.
