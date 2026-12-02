# V05: auditoria adversarial, rodada 2

Data: 2026-10-07. Escopo: `V05_redissolucao/` após a revisão r1 (scripts, `pqi/`, `resultados/`, `figuras/`, `LEIAME.md`), comparado com a seção V05 de `00_mapas/MATRIZ_VALIDACAO.md` e com a entrada `V05` de `00_mapas/matriz_validacao.json`. A auditoria não alterou nenhum arquivo do teste. `compara.py` e `roda_phreeqc.py` não foram reutilizados. Os scripts da auditoria estão num diretório temporário não arquivado (`aud05r2/`):

- `sweep.py`: reimplementação independente do esquema discreto;
- `sfa.py`, `s0s1.py`, `extra.py`, `bal.py`: métricas;
- `pq.py`, `pqa.py`: PHREEQC;
- `tw.py`: onda progressiva por derivação própria;
- `cont.py`, `cont2.py`: refino além de N = 800.

Nenhum processo Firedrake foi lançado pela auditoria.

**Veredito: issues.** Todas as métricas-chave relatadas foram recalculadas e coincidem com os valores do implementador. Dois pontos materiais, porém, invalidam afirmações do LEIAME e alteram decisões de aprovação:

1. A afirmação central de que o transitório "não cai com dx" e de que o erro "converge para 2,86 %" é refutada por refino além de N = 800, feito com um resolvedor independente que reproduz o saltfines a 2·10⁻¹⁰.
2. As métricas `delta_estr`, `S0_vs_S1` e `desvio_fisico` são julgadas apenas na janela exploratória 0,6–0,8 L. Na janela a priori (0,2–0,8 L), três aprovações de `S0_vs_S1` viram reprovações.

## 1. Conformidade com a matriz

- **Lado PHREEQC:** 50 °C, `pressure 150` (atm), `pitzer.dat`, `-dispersivities N*0`, `-diffusion_coefficient 0`, `flux flux`, `-punch_frequency 1`, 1 kgw de salmoura saturada por célula (SOLUTION 1001 + `Halite 0 10`, `COPY` para 1..N), `Halite 0 n` com n de 8 casas, influente 2,5568 ou 0,001 mol/kgw, N = 20/40/80 (+160). A sensibilidade com `CO2(g) 2.176091` e 1 mol residual também foi feita. Tudo conforme (os 64 `.pqi` foram lidos por expressão regular em `pq.py`). As cópias da bateria diferem do original apenas na linha `DATABASE` (`diff`).
- **Lado saltfines:**
  - Nas 55 rodadas, `params` e `patches` conferem com a tarefa (`sfa.py`, lista de não conformes vazia): c_s e ω₀ do conjunto exatos, `c_inlet = sigma_ai = alpha_diss = c_e = 0`, `tau_salt`, `mesh_cells` e `domain_length` da tarefa, `dt_init = dt_max = dt`, Cr = u·dt/(φ₀·dx) igual ao valor declarado, ω_in = ω₀ (salmoura) ou 0 (água doce).
  - Patches P1 e P2 declarados em `roda_saltfines.py:12-15` e gravados nos metadados.
  - `n_cuts = 0` em todas as rodadas.
  - Todas as rodadas passam de 0,8 L (mínimo de x_f final/L = 0,809).
  - O balanço vem de `balances_with_inflow` (`roda_saltfines.py:135`).
- **Desvios declarados:** os desvios 1 (S1 com a carga do teto de S0), 4, 5, 6, 8, 9 e 13 são razoáveis e não enfraquecem o teste. Os desvios 2 (janela) e 12 (referência de largura) são discutidos nas seções 6 e 7.

## 2. Unidades e bases (re-derivadas)

- **Constantes de volume:**
  - c_s = m_sat·V_hal/v_sat = 6,317914 × 26,99436/1147,225 = 0,148661: volume de cristal por volume de salmoura saturada;
  - ω₀ = 2,5568 × 26,99436/1059,64 = 0,065134: por volume de salmoura do aquífero.
- **Cargas:** Sa0(LS1) = φ₀·s_wr·ω₀ = 0,3 × 0,558 × 0,065134 = 0,0109034 e Sa0(LS0) = 0,021762.
- **Carga física:** n = Sa0·v_sat/[(φ₀ − Sa0)·V_hal], isto é, mols de halita por volume total divididos por kgw de salmoura saturada residente no poro restante. Dá 1,602862 e 3,323976. Confere.
- **RH do saltfines:** com sal total φ(Y + A) + Sa e fluxo u·Y,
  - v_f = u·Δc/[φ₀Δc + Sa0(1 − c_s)];
  - PHREEQC: v_f/v = Δm/(n + Δm), por balanço de sal com aquoso residente em m_sat à frente e m_in atrás;
  - a identidade G_sf/G_PQ = (1 − Sa0/φ₀)(1 − c_s)·Δm·V_hal/(v_sat·Δc) foi verificada por asserção (< 10⁻¹²) nas 8 combinações (`sfa.py`).
- **Previsões da matriz reproduzidas:**
  - S1/LS1: 0,9637 × 0,8513 × 1,0595 = 0,8692 (salmoura), 0,8203 (água doce); v_f/v 0,7297 contra 0,7012 e 0,8277 contra 0,7976;
  - S0 com a carga LS1: 0,8286 e 0,9063.
- **Tempo e Courant:**
  - as inclinações não dependem da convenção de tempo (t_n ou t_n − dt/2 só deslocam o intercepto);
  - v = u/φ₀;
  - Cr local chega a 1/(1 − Sa0/φ₀) = 1,29 no caso de carga máxima, sem efeito com Euler implícito.

## 3. Entradas e saídas do PHREEQC

Os 64 `.pqi` foram rerodados em cwd temporários (`pq.py`):

- código de retorno 0 em todos, nenhum ERROR, todos ASCII;
- único aviso: "Database file from DATABASE keyword is used";
- m_sat = 6,317914 (sem CO₂) e 6,191063 (com CO₂).

Recalculado em `pqa.py`:

- **Discretude:** desvio máximo de posição 0,8749 célula (N = 20) e 0,9061 célula (N = 40, 80 e 160), abaixo de 1 célula.
- **Inclinação, com os pontos de borda 0,2N e 0,8N:** 1,458 / 0,486 / 0,161 / 0,026 % para N = 20 / 40 / 80 / 160.
- **Inclinação, sem os pontos de borda:** 3,417 / 0,341 / 0,172 / 0,023 %. Igual à T5.
- **Sensibilidade ao CO₂:** v_f/v com n = 1,6029 na salmoura = 0,693942, isto é, −1,03 %. Confere.
- **Ponte com a bateria:** m_sat (60 °C, com CO₂) = 6,2746, logo v_f/v = 0,516593 e 0,610311, a 5,7·10⁻⁶ e 1,9·10⁻⁶ de 0,51659 e 0,61031.

## 4. Verificação independente do esquema do saltfines

`sweep.py` reimplementa em numpy/scipy o esquema discreto que o pacote resolve no caso A = 0, S_l = 1:

- Euler implícito, upwind DG0, campos Y e Sa;
- φ = φ₀ − Sa;
- taxa min(max(φ(c_s − Y), 0), Sa)/τ (`kinetics.py:69-74`; tabela de `equations.py`).

Como o fluxo é upwind com u > 0, o sistema é triangular, e cada célula é resolvida como uma equação escalar em Sa por `brentq`. As 55 rodadas foram refeitas com os mesmos dt e n_steps. A diferença máxima de x_f(t) em relação a `sf_*_serie.json` é 2,0·10⁻¹⁰ (S1/B5c/LS1/N100); nas demais rodadas fica entre 2·10⁻¹² e 1,8·10⁻¹⁰. Os dados gravados são, portanto, a solução do esquema declarado a menos da tolerância do Newton.

O balanço de sal foi conferido de forma independente com os perfis gravados e o efluente do `Probe`: (inventário − inventário inicial) − (entrada − saída) nos instantes x_f = 0,3, 0,5 e 0,7 L. O erro cresce linearmente no tempo e é compatível com o `salt_err_in` final:

| Rodada | Erro relativo em x_f = 0,7 L | `salt_err_in` final |
|---|---|---|
| S1/B5c/N100 | −1,10·10⁻¹¹ | −1,49·10⁻¹¹ |
| S1/B5b/N800 | 2,1·10⁻¹² | 2,8·10⁻¹² |

Como a solução exata do mesmo esquema discreto coincide com a do saltfines a 2·10⁻¹⁰ em x_f, a hipótese "erro de fechamento = tolerância do Newton" é plausível. Ela não foi testada com outro `snes_atol`, porque isso exigiria um patch fora de P1/P2.

## 5. Recálculo independente das métricas (de `sf_*.json`, `_serie.json`, `_perfis.json` e dos .sel rerodados)

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| vf_code spec S1 salmoura / água doce N800 | +0,775 / +2,861 % | +0,7751 / +2,8607 % | sim |
| vf_code dev S1 salmoura / água doce | +0,006 / +0,428 % | +0,00598 / +0,4278 % | sim |
| max vf_code dev / spec (20 rodadas N800) | +2,66 / +5,10 % | +2,6598 / +5,0990 % (S0/B5c/LS1); dev > 0,5 %: também S0/B5b/n4p0 −0,533 % | sim |
| spread em τ, spec (salmoura / água doce) | 0,773 / 2,83 % | 0,7730 / 2,8278 % | sim |
| spread em τ, dev | 0,006 / 0,427 % | 0,0060 / 0,4270 % | sim |
| spread em malha, dev | 0,203 / 0,977 % | 0,2035 / 0,9772 % | sim |
| S0: spread em malha e em τ (spec; dev) | 4/4 falham; 3/4 falham | spec 1,27; 2,93; 2,93; 4,86 %; dev 1,00; 0,47; 1,55; 2,59 % | sim |
| largura, ordem em dx (salmoura / água doce) | 0,853 / 0,823 | 0,8526 / 0,8228 | sim |
| largura extrapolada contra a onda, τ = 0,2 | −0,44 / −0,47 % | 1,20110 contra 1,20639 (−0,44 %); 1,25353 contra 1,25951 (−0,47 %) | sim |
| largura extrapolada, τ = 0,0125 L = 2,5 | −0,45 / −0,46 % | 0,075061 contra 0,07540 (−0,45 %); 0,078356 contra 0,07872 (−0,46 %) | sim |
| ordem do offset em τ, N800 | [1,16; 1,69] / [1,11; 1,41] | [1,162; 1,688] / [1,108; 1,409] | sim |
| offset extrapolado contra a onda, τ = 0,0125 | +1,18 / +0,56 %; ordens 0,81 / 0,78 | 0,006677 contra 0,00660 (+1,17 %), ordem 0,813; 0,009401 contra 0,00935 (+0,55 %), ordem 0,778 | sim |
| offset extrapolado, τ = 0,2 | +2,08 / +1,17 %; ordens 0,75 / 0,78 | 0,10778 (+2,08 %), ordem 0,747; 0,15134 (+1,17 %), ordem 0,780 | sim |
| cópia em escala (τ = 0,05, L = 10 contra τ = 0,0125, L = 2,5; N = 800) | razão 4 | 4,000000 (largura e offset) | sim |
| razão medido/onda (20 rodadas N800) | 1,018–1,055 | 1,018–1,055; largura/(v_f τ) 2,34–4,83; largura/(v τ) 1,87–2,34 | sim |
| dt/2 (N = 400) | 0,094 / 0,119 % | spec −0,0945, dev −0,0089 / spec −0,0391, dev −0,1193 % | sim |
| inclinações locais 0,2–0,4 / 0,4–0,6 / 0,6–0,8 L | +3,590 / +0,227 / +0,006; +7,732 / +2,193 / +0,428 | iguais | sim |
| transitório L10 contra L40, mesmo dx | 2,6·10⁻⁷; +0,688 / +0,689 % | 2,61·10⁻⁷; +0,688 / +0,689 % | sim |
| L40, janela dev (5 casos) | ≤ 4·10⁻⁵ %; 0,035 % | 3,3e-5; −1,3e-5; 3,6e-5; 3,46e-2; 3,0e-5 % | sim |
| rel_P dev / spec, 12 casos com n do PHREEQC | max −0,533 / +2,03 % | −0,533 / +2,032 % (S1/B5c/n1,6029: +1,964 %) | sim |
| Sa0 casado (12 casos) | T3 | idênticos a 6 casas | sim |
| delta_estr S1 (janela dev) | +0,126; −0,022; +0,021; −2,47 % | +0,126; −0,022; +0,021; −2,473 % | sim |
| delta_estr S0 máximo (dev) | −27,6 % | −27,637 % | sim |
| desvio físico S1 (dev) | +4,07; +4,22; +8,25; +7,82 % | iguais (previstos +4,07; +3,77; +8,30; +7,83 %) | sim |
| desvio físico S0 (dev) | +18,7; +16,6; +33,3; +27,0 % | +18,72; +16,64; +33,30; +26,98 % | sim |
| S0/S1 na mesma carga (dev) | 1,141; 1,232; 1,119; 1,178 | 1,1408; 1,2315; 1,1192; 1,1777 | sim |
| salt_err_in | máximo −1,495·10⁻¹¹; 39 de 55 acima de 10⁻¹² | −1,4948·10⁻¹¹; 39 de 55 | sim |
| invariantes | max(Y − c_s) = 8,3·10⁻¹⁷; max A = 2,6·10⁻¹⁶ | 8,33·10⁻¹⁷; 2,64·10⁻¹⁶; min Sa = 2·10⁻¹⁰³; min φ = 0,2333 | sim |
| discretude do PHREEQC; ponte | 0,906 célula; 0,51659 / 0,61031 | 0,9061; 0,516593 / 0,610311 | sim |
| veredito.json | 89 linhas, 25 reprovadas | 89 linhas: 25 False, 46 True, 18 registradas | sim |

As tabelas T1 a T8 do LEIAME coincidem linha a linha com `resultados/tabelas_leiame.md`. A única diferença é um acento no cabeçalho de T5.

## 6. Referências analíticas (derivação própria)

A onda progressiva foi derivada de forma independente (`tw.py`). O sal total integrado uma vez dá δ = c_s − Y = v_f(1 − c_s)(Sa0 − Sa)/(u − v_f φ). Daí dξ/dSa = v_f τ/min(φδ, Sa), e a largura e a posição de massa foram obtidas por quadratura (`quad`, com o ponto de troca de regime explícito), não por malha logística.

| Caso | Largura (τ = 0,2) | Offset (τ = 0,2) | Troca de regime (Sa/Sa0) |
|---|---|---|---|
| S1 salmoura LS1 | 1,20639 | +0,10558 | 0,678 |
| S1 água doce LS1 | 1,25951 | +0,14959 | 0,778 |
| S0 água doce LS1 | 1,33939 | +0,17556 | 0,843 |
| S1 salmoura LS0 | 1,22565 | +0,00249 | 0,513 |
| S0 salmoura LS0 | 1,28583 | +0,06949 | 0,608 |

- Os valores coincidem com `onda_progressiva.py` (T6/T7) e são exatamente proporcionais a τ.
- Os comprimentos de cauda (v_f τ) e de cabeça (λ = τ(u − v_f φ_f)/[φ_f(1 − c_s)]) estão corretos.
- As razões 0,158 v·τ e 0,224 v·τ do offset conferem.
- Substituir a referência α_num + v·τ (0,679) pela largura da onda é uma correção inequívoca. O limite de 5 % foi fixado depois de ver a série com τ = 0,2, o que está declarado; os valores extrapolados ficam a menos de 2,1 %.

Ressalva menor: os perfis em x_f = 0,7 L de L = 10 ainda não são os da onda desenvolvida. No mesmo dx (0,025), em L = 40 com x_f = 28, a largura é 1,3496 e o offset 0,1344, contra 1,3536 e 0,1368 em L = 10 (diferenças de 0,3 % e 1,8 %). As conclusões de forma não mudam.

## 7. Pontos materiais

### 7.1 "O transitório não cai com dx / converge para 2,86 %" é refutado pelo refino além de N = 800

O LEIAME afirma (§6.1):

> "Esse transitório não é um erro de discretização espacial: com o refino de dx o erro converge para um valor não nulo [...] é uma propriedade do modelo contínuo com τ = 0,2 num domínio de L = 10 [...] O refino de dx, sozinho, não o reduz."

O achado 2 para o autor (§9) diz "não cai com o refino de dx", e a nota de `vf_code_spec_*` diz "agua doce converge a 2.86 %". A base é a sequência 4,04; 3,12; 2,88; 2,86 % (N = 100 a 800), cujo último passo (−0,02 ponto) é uma inflexão, não convergência.

Com o resolvedor da seção 4, que reproduz o saltfines a 2·10⁻¹⁰ inclusive em N = 1600 e 3200, o refino continua (`cont.py`, `cont2.py`, `log_cont*.txt`):

| Caso (L = 10, τ = 0,2) | N = 800 | 1600 | 3200 | 6400 |
|---|---|---|---|---|
| S1 água doce LS1, janela spec | +2,861 | +2,765 | +2,615 | +2,466 |
| S1 água doce LS1, janela dev | +0,428 | +0,204 | +0,111 | +0,080 |
| S1 salmoura LS1, janela spec | +0,775 | +0,686 | +0,637 | — |
| S0 água doce LS1, janela spec | +5,099 | +5,592 | +6,238 | — |
| S0 água doce LS1, janela dev | +2,660 | +2,977 | +3,226 | — |

- O erro na janela da matriz não está convergido em dx a N = 800. Em S1 água doce ele continua caindo (0,15 ponto por duplicação). Em S0 água doce ele **cresce** com o refino.
- Na janela dev, S1 água doce cai em ordem próxima de 1 (0,69 em N = 400; 0,43; 0,20; 0,11; 0,08).
- O valor a N = 800 não é, portanto, "o valor do modelo contínuo", e o sinal da dependência em dx muda de caso para caso.
- A interpretação de transitório de partida se mantém: o erro decai com a distância percorrida. Em L = 40, S0/água doce dá, na janela dev, 0,035 % com dx = 0,025 (saltfines), 0,0061 % com dx = 0,0125 e 0,0005 % com dx = 0,00625 (auditoria). A conclusão "a velocidade assintótica é a RH" está confirmada.
- O que não se sustenta é a separação feita no LEIAME entre efeito do contínuo e efeito de discretização. A amplitude do transitório em L = 10 depende de dx de modo não monotônico.

**Correção exigida:**
- retirar a afirmação "não cai com dx / converge para 2,86 %" (§6.1, §9 achado 2, notas de `vf_code_spec_*` no veredito);
- declarar que o transitório em L = 10 depende tanto de dx quanto de τ e de L e que, a N = 800, não está convergido em malha (por exemplo, citando estes valores ou rodadas próprias com N ≥ 1600);
- revisar a recomendação ao autor ("colunas curtas precisam de L > 20 ou τ menor"): em L = 10 a malha também altera o resultado, nos dois sentidos.

A classe D pode ser mantida pela convenção (o erro cai com τ e com a distância percorrida), mas a justificativa precisa ser reescrita.

### 7.2 Critérios cruzados julgados só na janela exploratória

Na r1, o implementador declarou que a janela 0,6–0,8 L é diagnóstico exploratório, sem registro a priori, e que a janela da matriz (0,2–0,8 L) é a que governa. Ele aplica isso a `vf_code` e a `rel_P` (as duas versões estão no veredito). Já `delta_estr_max_*`, `S0_vs_S1_*` e `desvio_fisico_*` são avaliados e aprovados ou reprovados **apenas** na janela dev (`veredito.json`; T4; §6.1). Recalculado na janela da matriz (`sfa.py`, `s0s1.py`):

| Métrica | Janela dev (relatada) | Janela 0,2–0,8 L |
|---|---|---|
| S0/S1 salmoura LS1 (RH 1,1355) | 1,1408 (+0,46 %, passa) | 1,1603 (+2,18 %, **falha**) |
| S0/S1 salmoura LS0 (RH 1,2310) | 1,2315 (+0,04 %, passa) | 1,2380 (+0,57 %, passa) |
| S0/S1 água doce LS1 (RH 1,0949) | 1,1192 (falha) | 1,1187 (+2,18 %, falha) |
| S0/S1 água doce LS0 (RH 1,1732) | 1,1777 (+0,38 %, passa) | 1,2014 (+2,41 %, **falha**) |
| delta_estr S1: B5b/LS1; B5b/LS0; B5c/LS1; B5c/LS0 | −0,022; +0,126; −2,47; +0,021 % | −2,85; −0,30; −16,1; −1,94 % |
| delta_estr S0 máximo | −27,6 % | −51,8 % |
| desvio físico S1 (B5b/LS1, B5c/LS1, B5b/LS0, B5c/LS0) | +4,07; +4,22; +8,25; +7,82 % | +4,87; +6,74; +8,44; +8,44 % |

- Na janela a priori, `S0_vs_S1` passa em 1 de 4 casos, não em 3 de 4.
- `delta_estr_max_S1` falha nos dois casos, mas o valor relatado (−2,47 %) e a frase "outros 3 casos +0,126, −0,022, +0,021 %" valem só para a janela exploratória.
- A afirmação do resumo de que "o produto de fatores estruturais prevê o desvio com 0,13 % de erro nos casos sem transitório" vale apenas na janela dev.
- O §8 item 2 declara o uso da janela dev para as comparações entre códigos, mas a tabela de veredito trata `S0_vs_S1_*` como critério da matriz aprovado.

**Correção exigida:**
- avaliar `delta_estr`, `S0_vs_S1` e `desvio_fisico` também na janela 0,2–0,8 L, como linhas de critério, e reclassificar `S0_vs_S1_brine_LS1` e `S0_vs_S1_fresh_LS0` como reprovados (D, mesmo transitório);
- marcar as versões dev como diagnóstico, como já é feito para `vf_code`;
- ajustar o texto do §6.1, do §7 (resumo) e da Fig. 4.

## 8. Pontos menores

- `transitorio_L10_vs_L40_mesmo_dx` (2,6·10⁻⁷) é garantido por construção: com upwind e u > 0 nenhuma célula recebe informação de jusante, e a diferença é só o déficit da cabeça além de x = 10 contado em L = 40. O teste confirma a ausência de efeito de saída, mas não traz informação além disso.
- Por invariância de escala, "cai com τ" (τ = 0,05 em L = 10) equivale a "cai com L/(v_f τ)" com malha relativa mais grossa. τ e L não são evidências independentes. Além disso, a queda com τ (0,775 % → 0,0005 %) é muito mais rápida que ordem 1, então a parte "na ordem esperada" da definição de D não é verificada.
- Fig. 4: o painel esquerdo (modo casado) não informa a janela usada (dev).
- Os perfis de forma em x_f = 0,7 L de L = 10 ainda não são de onda desenvolvida (offset 1,8 % acima do valor em L = 40 no mesmo dx). Não muda a aprovação contra a onda.
- O limite de 5 % e a faixa de ordem 0,7–1,3 da comparação com a onda foram fixados depois da série com τ = 0,2. Isso está declarado. A ordem observada do offset com τ = 0,2 (0,747) fica perto do limite inferior.
- `salt_err_in`: o tratamento como desvio de especificação, reprovado e sem classe, é adequado. A evidência da seção 4 (solução exata do esquema contra saltfines, 2·10⁻¹⁰) pode ser citada em apoio à hipótese da tolerância do Newton.
- Cabeçalho de T5 no LEIAME com acento diferente de `tabelas_leiame.md` (trivial).

## 9. O que se confirma

- O ramo `dis_ret`/`dis_susp` e o acoplamento φ = φ₀ − Sa resolvem exatamente o esquema declarado (2·10⁻¹⁰).
- A velocidade assintótica é a RH (L = 40, com refino até dx = 0,00625).
- A forma da frente converge para a onda progressiva do modelo contínuo.
- As previsões estruturais do modo físico e as razões S0/S1 batem nos casos de onda desenvolvida.
- Os .pqi e as saídas do PHREEQC estão corretos.
- Todas as métricas relatadas foram reproduzidas numericamente.

As correções exigidas tratam da interpretação (7.1) e da coerência da janela nos critérios cruzados (7.2); não exigem novas rodadas Firedrake.
