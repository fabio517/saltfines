# V10: auditoria adversarial, rodada 3

Data: 2026-10-07. Objeto: `V10_deposito_sal/` na revisão r2 (LEIAME.md, compara.py, roda_saltfines.py, roda_r2.sh, roda_r2b.sh, lanca.py, resultados/). Scripts e saídas desta auditoria em `resultados/auditoria_r3/`:

- `recalc_r3.py` → `recalc_r3.txt`, `recalc_r3.json`: séries a, f, g1, g2, b e a_S0_N125. Calcula patamar, x_dry, v_dry, estado à frente (primário e dk = 0 a 12), law_ratio, F_a/(v_dry T_a), fração recuperada do termo de fluxo, ω_a/ω0 e erros de diluição (forma fechada, física, forma H3), fator S0/S1, convergência e Richardson, Sa(0)/patamar e Sa(0)/(φ0ω0), fração do teto e salt_err;
- `recalc_c3.py` → `recalc_c3.txt`: série c (largura da zona de atraso, escala v_dry·t95·τ, sens_τ, τ → 0), salt_err de todas as rodadas, série e;
- `rh_historia.py`, `rh_historia2.py` e `rh_historia_tab.py` → `rh_historia*.txt`: teste novo da RH do sal, com o estado à frente do instante em que a frente passou por cada posição (seção 5).

Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado. `compara.py` só foi lido, para conferir as definições; não foi usado nos cálculos. Não rodei Firedrake: todas as conferências partem dos npz/json gravados.

**Veredito: issues.** Todas as métricas relatadas foram recalculadas com código próprio e coincidem com o relatado (seção 4). As decisões de aprovação e reprovação da matriz estão corretas. Há, porém, um problema material de interpretação, introduzido na r2: a conclusão central de que "a RH completa só é confirmada com φ constante; na rodada completa não se verifica em S0 e se verifica a cerca de 70 % em S1 e S1g", com um "resíduo convergido de 1,4 % / 0,5 % que só existe com φ variável". Ela é refutada pelos próprios dados do teste. O patamar em x foi depositado quando a frente passou por x. Comparado com o estado à frente daquele instante, e não com o do instante final, ele segue a RH com o termo de fluxo na rodada completa, nos três conjuntos, do mesmo modo que no controle f: fração recuperada 0,95 a 0,96 em 4000 células, convergindo com o refino. O "resíduo" é a deriva temporal do inventário à frente, T_a, durante a formação do patamar, e não uma falha da lei. (Essa redação foi pedida pela auditoria r2, que cometeu o mesmo erro de comparar o patamar com o estado final.)

## 1. Aderência à especificação

- As séries (a) a (d) seguem a matriz. Os Params lidos de cada `resultados/saltfines/*.json` são os seguintes (`recalc_r3.txt`; tabela de Params impressa no terminal):
  - (a): `mesh_cells = N` e `dt_max = 20/N` (0,04; 0,02; 0,01; 0,005);
  - (b) e (d): só a malha, com `dt_max = 0,02`;
  - (c): `domain_length = 6`, `tau_salt = τ`, `tau_strand = 0,25τ`, `dt_max = dx/5`, `dt_init = min(0,005; dt_max)`;
  - f: `c_e = 0` e `sigma_ai = 0`; g1: só `c_e = 0`; g2: só `sigma_ai = 0`;
  - f_S2: `c_w = 0,0015588`;
  - os conjuntos (c_s, ω0, c_g) são os de `V01_ancoras/resultados/conjuntos.json`.
- `n_cuts = 0` em todas as rodadas das séries a, b, c, d, f, trunc e nas novas da r2 (a_*_N4000, f_*_N4000, c_*_tau0.05_div20). A série e tem 0 cortes nas 50 combinações. Os controles g1 têm 3, 3, 2 e 2 cortes, como declarado.
- `patches = []` em todos os json; `roda_saltfines.py` não usa `inlet`, `initial` nem `set_state`. Sem entrada de sal, `balance_errors()` é o balanço correto.
- As rodadas próprias de 4000 células reproduzem as da auditoria r2 com diferença 0,0 no último perfil, em Sa, S_l, Y e φ (a_S0 e f_S0).
- Desvios declarados (LEIAME §9, itens 1 a 20): conferi as justificativas. As correções da referência de diluição e da escala do atraso são inequívocas e foram rededuzidas (seção 6). Nenhum desvio enfraquece um critério da matriz. As rodadas de 4000 células e de l_cry/20 são só registradas.

## 2. Unidades e bases

Rededuzidas sem mudança em relação à r2: PVI = u t/(φ0 L) = t/30; Sa por volume total, Y e A por volume poroso; inventário φ(Y + A) + Sa; fluxo de sal u(ψ_l Y + ψ_salt A), com ψ_salt − ψ_l ≤ 4·10⁻¹⁹ e A = 0 no estado à frente (`recalc_r3.txt`, colunas `dpsi` e `A`). Conferidos também:

- teto fechado φ0 s_wr ω0 (1 − c_g): 0,018280; 0,010617; 0,010373;
- V_hal = 26,99436 cm³/mol;
- v_b0/v_bCO2 = 1,05963995/1,08826367 = 0,973698.

Não há erro de unidade.

## 3. PHREEQC

- `pqi/v10_teto_50C.pqi` é ASCII puro (verificado com grep de bytes > 0x7F). Usa `DATABASE` pitzer.dat, `temp 50`, `pressure 150.0000` (atm), NaCl 2,5568 mol/kgw, `EQUILIBRIUM_PHASES CO2(g) 2.176091 50`, `Halite 0 0` e `REACTION` cumulativa; não tem TRANSPORT nem KINETICS.
- Rerodado num diretório temporário (CLI 3.8.6): 0 ERROR; o único WARNING é o da linha DATABASE; o `.sel` é idêntico byte a byte ao arquivado em `resultados/saida_phreeqc/`.
- Teto S1 com CO2: 0,0106167 (fórmula) contra 0,0106165 (halita do PHREEQC), isto é, −8,2·10⁻⁶ e +1,6·10⁻⁵. Halita/n0 − 1 = −2,47·10⁻⁵ e −2,42·10⁻⁵ (`phreeqc_teto.csv`).

## 4. Recálculo independente

Convenções próprias, as mesmas declaradas no LEIAME §4:

- x_dry é o primeiro cruzamento ascendente de S_l = 0,3, e v_dry o ajuste linear em t ≥ 3;
- o patamar é a mediana de Sa em 1 ≤ x ≤ x_dry − 1;
- o estado primário é a primeira célula com S_l > 0,6 a partir de i_dry;
- T_a = φ(Y + A) + Sa e F_a = ψ_l (Y + A).

| Métrica | Relatado | Recalculado (auditoria r3) | Concorda |
|---|---|---|---|
| law_ratio N1000 S0/S1/S1g | 1,0161/1,0126/1,0128 | 1,0161/1,0126/1,0128 | sim |
| law_ratio N2000 | 1,0188/1,0161/1,0155 | 1,0188/1,0161/1,0155 | sim |
| law_ratio N4000 | 1,0184/1,0156/1,0139 | 1,0184/1,0156/1,0139 | sim |
| law_ratio dk = 4, N1000 / N4000 | 1,0153/1,0087/1,0097 e 1,0137/1,0059/1,0070 | idem | sim |
| law_ratio controle f, dk = 4, N1000 / N4000 | 1,0043/1,0043/1,0047 e 1,0019/1,0016/1,0018 | idem | sim |
| F_a/(v_dry T_a), primário, 1000/2000/4000 | S0 1,30/1,00/0,95 %; S1 1,63/1,17/1,17 %; S1g 1,63/1,20/1,26 % | idem | sim |
| fração recuperada dk = 4 (500 a 4000), completa | S0 0,38/0,28/0,11/−0,03; S1 0,65/0,70/0,73/0,72; S1g 0,61/0,65/0,67/0,65 | +0,381/+0,285/+0,106/−0,028; 0,652/0,695/0,729/0,722; 0,614/0,651/0,674/0,655 | sim |
| idem, controle f | 0,82 a 0,95 | S0 0,824/0,892/0,929/0,948; S1 0,822/0,895/0,932/0,954; S1g 0,810/0,880/0,921/0,950 | sim |
| patamar/T_a, dk = 4, S0, 4000 | 1,0004 | 1,0004 | sim |
| completa − f em dk = 4, 2000 / 4000 | +1,14/+0,40/+0,47 % e +1,19/+0,43/+0,52 % | idem | sim |
| erro_diluicao N2000 | +0,0412/+0,0342/+0,0350 | +0,04122/+0,03424/+0,03496 | sim |
| erro_diluicao N4000 | +0,0444/+0,0370/+0,0377 | +0,04440/+0,03705/+0,03771 | sim |
| erro H3, 1000 a 4000 células | +0,0055 a +0,0061 | +0,00543 a +0,00615 | sim |
| erro H3, g1 / g2 | −0,011 a −0,014 / +0,006 | −0,0111 a −0,0142 / +0,0059 a +0,0063 | sim |
| erro_diluicao controle f | +1,9 a +2,4·10⁻⁵ (4000: 1,5 a 2,0·10⁻⁵) | +1,5·10⁻⁵ a +2,4·10⁻⁵ | sim |
| erro_diluicao_fisico N2000; S1g N1000 | −0,1064/+0,0320/+0,0084; −0,0019 | −0,10639/+0,03195/+0,00839; −0,00191 | sim |
| fator_med 500/1000/2000/4000 (RH) | 1,7203 (1,7265)/1,7198 (1,7140)/1,7211 (1,7166)/1,7194 (1,7147) | 1,72027 (1,72651)/1,71979 (1,71399)/1,72113 (1,71661)/1,71940 (1,71468) | sim |
| fator controle f; contra 1,996 | 1,709 (4000 1,7081); −13,8 % | 1,70912/1,70862/1,70843/1,70811; −13,8 % | sim |
| patamar 1000→2000 / 2000→4000 | 6,6·10⁻⁵/−7,1·10⁻⁴/−6,2·10⁻⁴ e −8,0·10⁻⁴/+2,0·10⁻⁴/+2,8·10⁻⁴ | 6,62·10⁻⁵/−7,13·10⁻⁴/−6,22·10⁻⁴ e −8,01·10⁻⁴/+2,04·10⁻⁴/+2,83·10⁻⁴ | sim |
| Richardson 500–1000–2000 | S1 0,0122882 (1,335); S1g 0,0120051 (1,271) | 0,0122882 (1,3352); 0,0120051 (1,2709); a razão das diferenças 1000–2000–4000 é negativa nos três conjuntos | sim |
| fracao_teto N2000 | 1,1575/1,1580/1,1578 | 1,1575/1,1580/1,1578 | sim |
| Sa(0)/(φ0ω0) máximo sem a série e / com ela | 0,715/0,818/0,802 e 0,919/0,981 | 0,7155/0,8183/0,8016 e 0,9193/0,9808 | sim |
| Sa(0)/patamar, r(2000)/r(500) − 1; 4000/2000 | +0,0208/+0,0242/+0,0236; +1,7 % | +0,0208/+0,0242/+0,0236; +1,75/+1,71/+1,73 % | sim |
| largura/l_cry | S0 [0,498; 0,634], S1 [0,409; 0,465] | idem (`recalc_c3.txt`) | sim |
| largura/(v_dry·3,283τ) | 0,93–1,19 / 0,93–1,08 | 0,934–1,187 / 0,926–1,080; t95/τ = 3,2834 | sim |
| largura S0 em l/5, l/10, l/20; S1 | 0,1057/0,0910/0,0981; 0,0755/0,0769/0,0775 | idem | sim |
| sens_τ; dx em τ = 0,05 | +0,113 %/+0,068 %; S0 −0,16/−0,30 %, S1 −0,01/−0,02 % | +0,113/+0,068 %; −0,164/−0,298 %, −0,009/−0,016 % | sim |
| salt_err máximo (todas, sem g) / L = 100, N ≥ 400 | 1,15·10⁻¹¹ (c_S1_tau0.05_div20) / 1,22·10⁻¹² (a_S0_N500) | 1,1533·10⁻¹¹ / 1,2222·10⁻¹² | sim |
| salt_err truncado normalizado; séries a, b, d 800–2000 | 6,9·10⁻¹³; 2,9·10⁻¹⁴ | 6,92·10⁻¹³; 2,83·10⁻¹⁴ | sim |
| salt_err 4000 células (S0/S1/S1g) | 3,6·10⁻¹⁴/6,3·10⁻¹³/2,6·10⁻¹³ | 3,64·10⁻¹⁴/6,34·10⁻¹³/2,58·10⁻¹³ | sim |
| teto S1/PHREEQC; diluição PHREEQC; halita/n0 | −8,2·10⁻⁶, +1,6·10⁻⁵; 0,973698; 2,47·10⁻⁵ | idem | sim |

Todos os números recalculados coincidem com o relatado.

## 5. Problema material: a conclusão "a RH completa não se verifica na rodada completa" está errada

### 5.1 O que a r2 compara

A fração recuperada (T_a − patamar)/(F_a/v_dry) e law_ratio comparam dois objetos de instantes diferentes:

- o patamar, mediana de Sa em 1 ≤ x ≤ x_dry − 1 no perfil final (t = 9). Ele foi depositado entre t ≈ 2 e t ≈ 7, quando a frente passou por cada x;
- o estado à frente no instante final, t = 9.

A RH é uma relação local no tempo: o sal depositado em x depende de T_a e F_a do instante em que a frente passou por x. Se o estado à frente muda no tempo, a comparação com o estado final mistura a lei com essa deriva.

### 5.2 Teste com o estado do instante de passagem (`rh_historia_tab.py`)

O teste usa as amostras n com t_n ≥ 3 e x_dry(t_n) ≤ x_dry(final) − 1, isto é, a mesma janela do patamar. Para cada uma:

- o depósito é a média do Sa final em [x_dry(t_n) − 0,25; x_dry(t_n) + 0,25];
- a previsão é T_a(t_n) − F_a(t_n)/v_dry(t_n), com o estado em dk = 2, 4 e 8 da amostra n e v_dry local por diferença central.

O Sa final é usado porque o depósito só se completa depois da zona de atraso: lido duas amostras depois, ainda difere 1 a 1,6 % (`rh_historia2.txt`). Médias sobre as 7 amostras:

| Rodada | LR(t) dk = 4: 500 / 1000 / 2000 / 4000 | fração recuperada dk = 4: 500 / 1000 / 2000 / 4000 | fração recuperada dk = 8, 4000 | deriva de T_a(dk = 4), t = 3 → 9, 4000 |
|---|---|---|---|---|
| completa S0 | 1,0123 / 1,0048 / 1,0023 / 1,0011 | 0,74 / 0,85 / 0,91 / **0,95** | 0,92 | **−2,8 %** |
| controle f S0 | 1,0092 / 1,0043 / 1,0023 / 1,0015 | 0,84 / 0,91 / 0,95 / 0,96 | 0,98 | −0,3 % |
| completa S1 | 1,0132 / 1,0053 / 1,0021 / 1,0012 | 0,77 / 0,87 / 0,94 / **0,96** | 0,96 | −1,7 % |
| controle f S1 | 1,0114 / 1,0047 / 1,0023 / 1,0016 | 0,82 / 0,90 / 0,94 / 0,96 | 0,98 | −0,2 % |
| completa S1g | 1,0126 / 1,0051 / 1,0023 / 1,0011 | 0,77 / 0,87 / 0,93 / **0,96** | 0,95 | −1,8 % |
| controle f S1g | 1,0115 / 1,0047 / 1,0023 / 1,0016 | 0,82 / 0,90 / 0,94 / 0,96 | 0,97 | −0,2 % |

Leitura:

- **A RH com o termo de fluxo vale na rodada completa, nos três conjuntos.** No instante da deposição, law_ratio em dk = 4 cai à 1.ª ordem para 1 (1,0011 a 1,0012 em 4000 células). A fração recuperada converge para ≈ 1 (0,95 a 0,96 em 4000 células) com os mesmos valores do controle f. O termo de fluxo vale 2 a 5 % de T_a em dk = 4, de modo que este teste o enxerga.
- **O "resíduo convergido de 1,2 % (S0) e 0,4 a 0,5 % (S1, S1g)" é deriva temporal do estado à frente.** Na rodada completa, T_a(dk = 4) cai 2,8 % (S0), 1,7 % (S1) e 1,8 % (S1g) de t = 3 a t = 9. No controle f, onde φ_a = φ0, a queda é de 0,2 a 0,3 %. O patamar guarda o T_a dos instantes anteriores, mais alto; por isso a comparação com o estado final dá patamar/T_a ≈ 1 em S0. É dessa forma, e só dessa, que o resíduo "só existe com φ variável": φ (e ω) à frente evolui no tempo.
- **O "paradoxo" do LEIAME §6.1 desaparece.** O texto diz que "o depósito tem mais sal por volume total que o estado à frente, embora o sal escoe da frente para a região adiante" (patamar/T_a = 1,009 na célula primária). No instante da deposição o depósito é menor que T_a. Em S0 com 4000 células e t = 3,6: 0,021165 contra 0,021744 (`rh_historia.txt`).
- O diagnóstico já estava nos dados gravados pelo próprio teste. `law_ratio_vs_tempo.csv` (janela local em x_dry − 1 a x_dry − 0,5, estado primário do mesmo instante) dá 1,004 a 1,012 em a_S0_N2000 e 1,007 a 1,014 no controle f_S0_N2000. A rodada completa e o controle têm o mesmo nível, e não o excesso de +1,1 a +1,2 % que a comparação com o estado final sugere. O LEIAME (§6.1, item "Tempo") registra essas amostras mas não tira a consequência.

### 5.3 Frases do LEIAME e do relatório refutadas

- §6.1: "Na rodada completa de S0 o termo de fluxo não é recuperado [...] patamar/T_a em dk = 4 tende a 1"; "a afirmação 'a RH do sal vale' fica restrita ao caso de φ constante"; "Em S1 e S1g cerca de 70 % [...] do termo é recuperado, e esse valor não muda de 2000 para 4000 células".
- §6.1, "Origem do excesso", item "Rodada completa": "resíduo convergido fora da camada [...] que só existe com φ variável [...] A origem do resíduo é, então, a variação de φ à frente da frente seca". A causa é a deriva temporal de T_a, não uma violação da lei.
- §8 (law_ratio), §10 achado 1, §11 (segundo item) e, no relatório, o primeiro item em aberto e os achados 1 e 2 ao autor.
- A frase "o critério não pode testar o termo de fluxo" vale só para a comparação do patamar com o estado primário final. Um teste no instante de passagem testa o termo de fluxo.

**Correção exigida.**

1. Acrescentar a `compara.py` o teste no instante de passagem: depósito final em x_dry(t_n) contra T_a(t_n) − F_a(t_n)/v_dry(t_n), com dk ≥ 2 e v_dry local. Registrar LR(t) e a fração recuperada por série, conjunto e malha, e a deriva de T_a entre o início da janela do patamar e o instante final.
2. Reescrever §6.1, §8, §10 (achados 1 e 2), §11 e os itens em aberto, dizendo:
   - que a RH do sal, com o termo de fluxo, é verificada na rodada completa e no controle f nos três conjuntos (fração recuperada 0,95 a 0,96 em 4000 células, convergindo com o refino);
   - que a comparação do patamar com o estado final mistura a lei com a deriva temporal do estado à frente (−2,8 %, −1,7 % e −1,8 % em T_a com φ variável, contra −0,2 a −0,3 % com φ constante);
   - que esta deriva é a origem do excesso de law_ratio da rodada completa fora da camada da frente seca.
3. Retirar as frases da seção 5.3.

A decisão do critério law_ratio (aprovado) não muda; o teste novo a reforça.

## 6. Referências analíticas (deduzidas aqui)

- **RH do sal.** ∂t[φ(Y + A) + Sa] + ∂x[u(ψ_l Y + ψ_salt A)] = 0. Para um choque com velocidade v, estado seco atrás (fluxo nulo) e estado "a" à frente: v(T_a − T_b) = F_a, logo T_b = T_a − F_a/v. A relação vale no instante de passagem; com estado à frente não estacionário, o perfil atrás registra a história de T_a(t) − F_a(t)/v(t) (seção 5).
- **Diluição, φ constante.** Na região bifásica, C = b − a S_l e F_C = b − a(1 − f), com a = 1 − c_w − c_g e b = 1 − c_w. A RH de C e Y contra a salmoura dá ω/ω0 = a/b: 0,826087; 0,971410; 0,947120; 0,973656 (S2).
- **Diluição, φ variável.** Das equações de C e Y: ∂x f = ∂t(φS_l) − (b/a)∂tφ, e daí φ S_l ∂tω + (1 − f)∂xω = −(b/a) ω ∂tφ. Conferi a dedução termo a termo; ela é exata na região bifásica com q = 1 e sem fonte de sal. A forma ao longo da trajetória, (a/b)(φ_a/φ0)^(−b/(a S_l,a)), é aproximada, como o LEIAME declara: ∂tφ é derivada a x fixo e foi integrada como d ln φ. A presença de P no gás (q < 1) também não entra.
- **Atraso.** Com Sa/I0 = 1 − [τ e^(−t/τ) − τ_s e^(−t/τ_s)]/(τ − τ_s) e τ_s = τ/4, a raiz de 95 % é t95 = 3,2834 τ. A escala v_dry·t95 está correta; a uτ/φ0 da matriz não está.

## 7. Problemas menores

1. Notas de `veredito.json` de `erro_diluicao_fisico_N*`: o modelo de texto põe o valor do próprio conjunto no lugar de S1. Em S0 lê-se "S1: −0,1476 do PHREEQC, dentro de 0,005" e em S1g "S1: −0,0266 do PHREEQC, dentro de 0,005". Os dois valores estão fora de 0,005 e não são de S1. Corrigir o modelo da nota.
2. O critério escrito de `salt_err_max_L100` cita "séries a, b, d, f, g". O valor 1,22·10⁻¹² exclui g, e g1_S0_N500 tem 1,56·10⁻¹¹. Retirar "g" do texto do critério.
3. O achado 4 (§10) fala em "até ≈ 5 % de erro de passo de tempo". A §6.4 dá 4 a 7 % (1,3198/1,234 = 1,070 em 4000 células). Harmonizar.
4. `erro_diluicao` como `none [H3]`: a forma com φ variável deixa +0,0055 a +0,0061, acima da tolerância de 0,005. A explicação é, portanto, aproximada, e não fecha o critério. Pela definição da matriz (M: sobrevive ao refino e contraria a forma fechada do próprio modelo), a leitura M com causa identificada é tão defensável quanto none [H3]. O LEIAME declara a alternativa; basta acrescentar que o resíduo da forma aproximada ainda excede a tolerância.
5. `veredito.json` grava `classe = "none"` e `grupo = "H3"` / `"cancelamento"`, e o `veredito.md` mostra "none [H3]". Está coerente, mas quem ler só o json vê "none".
6. Em 500 células o estado primário de S0 é dk = 0, com F_a/(v T_a) = 0,24 % (`recalc_r3.txt`). Isso reforça que o estado primário é instável entre malhas, como o LEIAME já diz.

## 8. Pontos confirmados

- Todos os números da seção 4 coincidem com o relatado. As aprovações e reprovações são coerentes com os valores e as tolerâncias de `veredito.json`: 41 aprovadas, 18 reprovadas, 133 registradas.
- Nenhum parâmetro foi ajustado para passar. Os controles usam só sobrescritas de Params declaradas, sem P1 nem P2, com 0 cortes fora de g1.
- As rodadas de 4000 células são idênticas às da auditoria r2. A afirmação "law_ratio não passa de 2 % em 4000 células" está correta.
- Diluição com φ constante a 2·10⁻⁵; S2 a 4·10⁻⁵ do PHREEQC; classes C (S0) e E (S1g) da contraparte física; cancelamento de S1g em 1000 células marcado.
- Célula 0:
  - Sa(0) ≤ φ0ω0 em todas as amostras (inventário máximo 0,992 em S1, série e);
  - o crescimento de Sa(0)/patamar continua em 4000 células (+1,7 %);
  - classe D sustentada pela série e.
- Patamar convergido a 0,1 %. A não confirmação do limite de Richardson pela rodada de 4000 células está correta.
- Escala corrigida do atraso, falta de convergência em dx da largura de S0 e |sens_τ| < 2 %.
- PHREEQC reproduzido byte a byte, sem erros.
