# V07: auditoria adversarial, rodada 2

Data: 2026-10-07. Objeto: `V07_celula0D/` na versão revisada após a rodada 1 (`LEIAME.md`, `resultados/veredito.json`, `resultados/saltfines_metricas.csv`, scripts). Nada foi rerodado no Firedrake nem no PHREEQC. Todas as métricas foram recalculadas a partir das saídas gravadas (`resultados/series/*.csv.gz` e `*.json`, `resultados/saida_phreeqc/*.sel` e `.xls`, `V01_ancoras/resultados/conjuntos.json` e `ancoras.json`, `02_secagem_e_sal/resultados/B3_resumo.csv`). Os scripts são novos e não importam `compara.py`, `metricas.py`, `casos.py` nem os scripts da rodada 1. O flash foi reescrito a partir de (C, Y, A, Sa) e os fluxos de água e de CO2 foram reacumulados. Scripts e saídas estão em `resultados/auditoria_r2_scripts/`:

- `a2_saltfines.py` → `a2_saltfines.out` e `a2_runs.json`;
- `a2_extra.py` → `a2_extra.out`;
- `a2_g99.py` → `a2_g99.out`;
- `a2_phreeqc.py` → `a2_phreeqc.out`;
- `a2_salt_refino.out`.

**Veredito: issues.** Todos os números do veredito foram reproduzidos (seção 1), e as correções pedidas na rodada 1 foram feitas. Resta um problema de interpretação no único critério de código que falha como D, o início da cristalização (seção 2). Os demais pontos são menores (seção 3).

## 1. Métricas recalculadas

Conferências de base (`a2_saltfines.out`):
- o flash refeito coincide com as colunas S_l, z, φ e inv_w gravadas (diferença 0) e com cry (0);
- out_w reacumulado difere da coluna em 1,3·10⁻¹⁴, e dt difere de diff(t) em 3,5·10⁻¹⁵;
- nas 108 rodadas, os Params seguem a matriz: c_inlet = 1, σ_ai = α_diss = c_e = 0, dx = 0,5, τ_strand = min(0,05; τ/4);
- dt = φ0·dx·s_wr·a/(u·c_w)/1000/2^nível e o estado inicial do P2 (S_l = s_wr, Y = ω_r·s_wr) também conferem;
- as 108 rodadas secam.

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| razão do início, máx. (cota de 5 passos e de 1 passo) | 1,4133 | 1,41328 nas duas (S0_cgS_omr_cwef_tau0.003_d0) | sim |
| idem, dt/τ ≤ 0,1 (42 rodadas) | 1,0197; mín. 0,11 | 1,01969; mín. 0,1074 | sim |
| excesso da razão nas combinações com refino (dt0, dt0/2, dt0/4) | 6,7e-2; 3,7e-2; 2,0e-2 | 6,74e-2; 3,73e-2; 1,97e-2 | sim |
| rodadas com início diferente (cry > 0 × cry > 1e-12) | 12 | 12 (S0_cg0_om0_cwdecl d1/d2 e S0_cgS_omr_cwaq d0) | sim |
| teto, máx. | 4,334e-10 | 4,3343e-10 | sim |
| teto a 5τ | 5,7e-3 | 5,687e-3 | sim |
| salt_err (modelo), máx.; τ ≤ 0,05 | 4,042e-10; 8,1e-11 | 4,0417e-10; 8,113e-11 | sim |
| deriva de sal somada antes/depois da secagem | +5,2e-10/−2,2e-10; +4,7e-9/−2,4e-13 | +5,221e-10/−2,195e-10; +4,655e-9/−2,448e-13 | sim |
| maior passo de deriva | 1,7e-10 | 1,717e-10 (S1_cgS_omr_cwdecl_tau0.2_d2) | sim |
| β mín./máx. (quantizado) | 1,762e-4; 0,54611 | 1,762e-4; 0,546106; G_eq ≤ G_seco ≤ G_fant em 108/108 | sim |
| inclinação de β(τ), refino, interpolado, dt0/4 | 0,99818; 0,99872 | 0,99818; 0,99872 | sim |
| idem, 9 combinações | 0,985 a 0,999 | 0,9846 a 0,9988 | sim |
| idem, quantizado (refino; 9 combinações) | [0,953; 0,895]; [0,663; 1,002] | [0,95286; 0,89537]; [0,6633; 1,0024] | sim |
| G_seco/G_eq − 1 em τ = 0,003, máx. | 2,8107e-3 | 2,8107e-3 (S0_cgS_om0_cwdecl_tau0.003_d0) | sim |
| inclinação do ramo/c_s − 1, τ = 0,003 | 2,074e-7 | 2,0738e-7 (mín. 172 pontos na janela) | sim |
| ordem de X(t\*), dt0/τ ≤ 1 | [0,88437; 1,1259] | [0,8844; 1,1259]; fora do domínio 0,967; 2,348; 3,034 | sim |
| cortes antes de t\* nas rodadas do estudo de ordem | 0 | 0 em todas as 36 | sim |
| water_err da célula, τ = 0,003, máx. | 8,598e-12 | 8,678e-12 (out_w reacumulado; 8·10⁻¹⁴ de diferença) | sim |
| critério de água da matriz, desvio relativo, τ > 0,01 | [0,741; 1,0] | [0,7413; 1,0000] (81 rodadas) | sim |
| defeito de água final, τ > 0,01, máx. | 0,017267 | 0,0172674; C_fim máx. 1,00803 | sim |
| defeito em dt0, dt0/2, dt0/4 (S0, c_g = 0, τ = 0,2) | 1,0773e-2; 1,0782e-2; 1,0786e-2 | 1,07732e-2; 1,07819e-2; 1,07862e-2 | sim |
| identidade water_err = φ_fim(C_fim − 1)/w0 | 3,051e-10 | 3,0511e-10 | sim |
| excesso de gás: interpolado (40 rodadas); quantizado; todas τ > 0,01 | 0,44391 %; 51 %; 157,9 % | 0,44391 %; 51,30 %; 157,86 % | sim |
| G_99, variação máx. com c_w físico; c_g = 0; c_w = 0,08 e c_g > 0 | 9,813e-7; ≤ 6,5e-12; 1,9e-3 | 9,8132e-7; 6,52e-12; 1,939e-3 | sim |
| balanço de CO2 da célula | 2,118e-11 | 2,119e-11 (fluxos reacumulados) | sim |
| identidade 2 × 20 células | 3,331e-16 em 1180 de 1190 passos | 3,331e-16 em 1180 de 1190 | sim |
| cortes: rodadas; cortes; passos cortados (ramo, cauda) | 67; 294; 158 (85, 73) | 67; 294; 158 (85, 73); 0 antes do início; 27 de 27 rodadas com τ = 0,003 | sim |
| rodadas sem corte, razão do início máx. | 1,067 | 1,0672 | sim |
| kin_dev, inclinação | 0,968 a 0,997 | 0,9681 a 0,9973 | sim |
| f\*_V PHREEQC com CO2 (101 pontos); 401 pontos | 0,559857; dif. 3,459e-5 | 0,559857; 0,559891 (dif. 3,459e-5) | sim |
| d_fstar_PQ: S1co2; S1 sem CO2; S1 com ω0(1 − c_g); S0 | 3,585e-5; 8,469e-5; 0,01353; −0,059857 | 3,5848e-5; 8,4686e-5; 0,01353; −0,059857 | sim |
| teto S1 × PHREEQC | −7,568e-6 | −7,57e-6 com V0 do bloco B1 (−8,2e-6 com V0 do V01) | sim |
| ramo PHREEQC/c_s(S1co2) − 1 | −1,785e-8 | −1,785e-8 | sim |
| B3: n_99; n_on; G_99; Γ_99 | 10897,2; 6129,84; 665,44; 479,6 | 10897,16; 6129,84; 665,441; 479,60 | sim |
| refino dn/2: n_99; n_on | 8,714e-4; 1,55e-3 | 8,707e-4; 1,548e-3 | sim |
| fator_aw (y0 do V01; y do 1º pacote) | 1,1276; 1,1253 | 1,12756; 1,12532 | sim |
| c_w,ef | 1,37466e-3 | 1,37466e-3 | sim |
| r_ef e previsto | 0,98376; 0,98515 | 0,98376; 0,98515 (−0,141 %) | sim |
| r_aq e r_ef/fator_aw | 0,86739; 0,87246 | 0,86739; 0,87246 (−0,582 %) | sim |
| r_decl; 1/r_decl; decomposição | 0,015535; 64,4; 51,32 × 1,088 × 1,153 | 0,015535; 64,370; 51,322 × 1,0879 × 1,1529 = 64,370 | sim |
| ponte B3 BASE 60 °C | 6,768e-5 | kg_99 390,692 (6,77e-5); kg_on 255,846 (5,83e-5) | sim |
| G_eq(S2); G_PQ com y0 constante | 583,03; 590,2 | 583,026; 590,157 | sim |
| figuras; .pqi | 200 dpi, fundo branco; ASCII | 200 dpi, pixel (255,255,255); 0 bytes > 0x7F | sim |

Estado das correções pedidas na rodada 1:
- reclassificação do critério de água: feita;
- identidade do excesso de gás rebaixada a consistência: feita;
- resposta à terceira parcela da pergunta: feita;
- rtol no lugar de atol: feito;
- escada registrada como proposta: feito;
- limiares do executor declarados: feito;
- r_decl registrado (C): feito;
- avisos do PHREEQC citados: feito.

## 2. Problema material

### 2.1 A falha do início (razão até 1,41, classe D) vem do alinhamento de f\* com a grade de passos, não da posição do início no código

Com dt0 = t_seca,est/1000, antes do início f_V avança exatamente 1/(1000·2^nível) por passo: df_V/dt = c_w·u/(a·φ0·dx·s_wr) = 1/t_seca,est. No S0, f\* = 1 − ω_r/c_s vale 0,5 (ω_r = 0,13) ou 0,58 (ω_r = 0,1092). As duas são múltiplos inteiros do passo nos três níveis de dt. Nas 36 rodadas do S0, portanto, f_V(n\*) = f\* exatamente e Ψ(n\*) = 0 a menos do arredondamento. O saltfines começa a cristalizar no passo n\* + 1, que é o comportamento correto. A métrica, porém, conta como δ o incremento inteiro desse passo. Como a cristalização reduz q = 1 − A, o passo n\* + 1 é acelerado: a razão é ≥ 1 em todas essas rodadas, para qualquer dt. Em equilíbrio dentro do passo o limite é a/(a − c_s(1 − c_w)) = 1,448 para S0, c_g = 0,16 e c_w,ef, contra 1,413 medido em dt/τ = 17.

Recalculado em `a2_extra.out`:

| Rodadas | n | razão máx. | n com razão > 1 |
|---|---|---|---|
| S0 (f\* sobre a grade) | 36 | 1,4133 | 36 |
| S1 e S1co2 (f\* fora da grade) | 72 | 0,718 (S1_cgS_omr_cwef_tau0.003_d0, dt/τ = 20) | 0 |
| S1 e S1co2, dt/τ ≤ 0,1 | 26 | 0,620 | 0 |

Assim, o critério d ≤ |df_V/dt|·dt passa em todas as 72 rodadas em que f\* não cai num nó da grade, inclusive com dt/τ = 20. Ele não pode passar estritamente quando f\* cai num nó. Nas 42 rodadas com dt/τ ≤ 0,1, a falha (pior 1,0197) e o excesso das combinações com refino (6,7·10⁻²; 3,7·10⁻²; 2,0·10⁻², todos de S0_cg0_om0_cwdecl) também vêm só do S0. O LEIAME (6.1 e desvio 4) e a linha do veredito apresentam a falha de outra forma, em três pontos:

- a seção 6.1 atribui o pior caso (1,413) a dt/τ = 17. dt/τ grande só aumenta o excesso quando f\* está na grade: com f\* fora da grade e dt/τ = 20 a razão é 0,72;
- a seção 6.1 diz que f\* cai numa fronteira da grade "com c_g = 0 e S0", e o desvio 4 cita só `S0_cg0_om0_cwdecl` e `S0_cgS_omr_cwaq`. Na verdade f\* está na grade nas 36 rodadas do S0 (as três combinações S0, todos os c_w e todos os níveis de dt). As 12 rodadas citadas são só aquelas em que o sinal de Ψ ≈ ±10⁻¹⁷ faz cry > 0 e cry > 10⁻¹² discordarem. Com cry > 0 literal, essas 12 têm razão ≈ 10⁻¹⁰ (`a2_saltfines.out`);
- o resumo ("Falham: início (D, 1,41; cai com dt)") e o achado 5 levam o leitor a entender que o início do código erra por discretização. Os dados mostram o contrário: o início está no passo certo em todas as rodadas. O que excede a cota é a medida no caso de alinhamento exato.

A classe D do excesso não está errada: o excesso cai com dt, ∝ dt/τ. Mas a leitura correta é outra: o critério só falha nas rodadas com f\* sobre a grade, onde a desigualdade estrita é inatingível. Isso é efeito do desenho da rodada (dt0 = t_seca,est/1000 com f\* racional), não defeito do código.

**Correção pedida (sem rerodar):**
- registrar no veredito a razão máxima nas 72 rodadas com f\* fora da grade (0,718; passa) e o número de rodadas com f\* sobre a grade (36, todas do S0);
- corrigir a seção 6.1 e o desvio 4 para dizer que f\* está sobre a grade em todas as rodadas do S0 e que só nelas a razão excede 1;
- reescrever o resumo do veredito e a seção 9 nesse sentido. A falha como escrita pode continuar registrada como D, com a observação de que o critério é inatingível estritamente quando f\* coincide com um nó da grade.

Uma rodada adicional com dt0 levemente deslocado (por exemplo t_seca,est/1001) no S0 confirmaria isso, mas os números acima já bastam.

## 3. Problemas menores

1. **O salt_err falha mesmo sem a cauda estendida.** A deriva somada está concentrada depois da secagem (4,7·10⁻⁹ contra 5,2·10⁻¹⁰), como diz o LEIAME. O critério de 10⁻¹², porém, falharia também com o horizonte literal da matriz:
   - no passo da secagem, o sal da célula já excede 10⁻¹² em 48 de 108 rodadas (máx. 1,21·10⁻¹⁰, S0_cg0_om0_cwdecl_tau0.0125_d2);
   - em t_seca + 5τ, excede em 63 de 108.

   O salt_err também não cai com dt (por exemplo 2,76; 2,84 e 2,88·10⁻¹⁰ em S0_cg0_om0_cwdecl_tau0.2 d0, d1 e d2, `a2_salt_refino.out`). A classe M (sobrevive ao refino) fica justificada. Convém escrever isso para que a falha não pareça artefato do horizonte de 30τ.

2. **O resíduo de G_99 com c_w = 0,08 e c_g > 0 pode ser isolado.** O LEIAME diz que o mecanismo não foi isolado. Pelos balanços de CO2 e de sal e pelo flash (enquanto z ≤ 1 − c_w):

   w_liq = φ0(1 − Y0) − φC(1 + c_w/a) + (c_w·c_g/a)·[φ0(1 − Y0) + φY].

   A identidade vale a 10⁻¹⁴ em todas as rodadas testadas (`a2_g99.out`). O último termo é a água no gás retido na célula (φ·S_g·w_g), que depende do sal ainda dissolvido (φY) quando c_g > 0. Em f_W = 0,99 esse termo vale 2,04·10⁻³ de w0 (S0, c_g = 0,16, ω_r = ω0, τ = 0,2) contra 1,18·10⁻⁴ (τ = 0,003); a diferença, 1,9·10⁻³, é a variação medida de G_99 (1,94·10⁻³). Com c_w físico o termo cai para cerca de 10⁻⁶ e explica a variação de 9,8·10⁻⁷. Duas consequências:
   - a frase "o sal ainda dissolvido não muda f_W" (seção 6.5) é exata só para c_g = 0;
   - para c_g > 0 o efeito é de ordem c_w·c_g·φY, o que ainda torna a parcela cinética desprezível no G_99 com c_w físico.

   A pendência "resíduo não isolado" pode sair dos itens em aberto.

3. **A ordem em dt do início e do G_seco não foi demonstrada, e o LEIAME deve dizer isso.** A matriz pede "ordem 1 em dt para início e G_seco". O teste mede a ordem em X(t\*). Isso está declarado no desvio 7(a), com a ordem do G_seco registrada sem critério ([−32,5; 34,3] quantizado, [0,62; 4,95] interpolado). Recalculei a ordem de δ_início:
   - S0_cg0: 1,00 a 1,06, porque δ é um passo inteiro (seção 2.1);
   - S1: de 7 a 15, sem significado, porque a posição de f\* dentro do passo muda com dt.

   Nenhuma das duas grandezas pedidas pela matriz verifica a ordem 1. A variação de G_seco entre níveis de dt (10⁻⁵ relativo) fica no nível do ruído dos cortes. A substituição por X(t\*) é razoável, mas deve ser descrita como substituição do observável da matriz, e não só como domínio.

4. **O desvio de 0,58 % em r_aq vem quase todo da base do c_w,aq do V01.** Recalculado: r_aq/r_ef = 0,88171 e c_w,ef/c_w,aq = 0,88188 = (V_m,úmido/V_m,seco)/fator_aw. A fórmula do S2, c_w/(1 − c_w) = [y/(1 − y)]·V_w/V_m,úmido, mede o gás com V_m úmido. Já G e c_w,ef usam V_m seco, que é a base do gás injetado (c_inlet = 1). Com V_m seco nos dois lados o desvio seria 0,02 %. O LEIAME descreve o efeito (0,56 %); falta classificá-lo como inconsistência de mapeamento herdada do V01 (C), que consome mais da metade da tolerância de 1 %.

5. **Inconsistências de texto.**
   - O desvio 7 termina com "as linhas fora dos domínios ficam registradas no veredito (D)", mas a linha "mesmo desvio em todas as rodadas com τ > 0,01" está agora com classe none (grupo `identidade`).
   - Na seção 6.5, φ0(1 − Y0 − C) só vale antes do encalhe (φ = φ0). A forma geral é φ0(1 − Y0) − φC.

## 4. Pontos verificados sem ressalva

- **Especificação e desvios 1, 3, 5, 6, 8, 9 e 10.**
  - Desvio 1 (ω_r do S1co2 = ω0): inequívoco, porque ω0(S1)·(1 − c_g) = 0,0634209 ≈ ω0(S1co2) = 0,0634214. Com S1co2 contra o PHREEQC de 401 pontos, f\* coincide a 1,3·10⁻⁶; o d_fstar_PQ de 3,6·10⁻⁵ é erro de interpolação da grade de 101 pontos do PHREEQC.
  - Desvio 3 (horizonte): o decaimento e^(−t/τ) exige cerca de 20,7τ para 10⁻⁹. A troca para 30τ corrige uma especificação inatingível e não favorece o salt_err, que piora com a cauda mais longa.
- **Formas fechadas, refeitas.**
  - G_eq: sai de c_w·G·φ0·S_l0 = φC − φ0C0, com C0 = c_g + a(1 − s_wr), C_seco = (1 − c_w)(1 − A) e φ(Y + A) + Sa = φ0Y0. Dá [(1 − c_w)(1 − ω_r) − c_g]/c_w.
  - G_fant: com A = 0, dá a/c_w.
  - Água: inv_w = φ(1 − A − C − Y) = φ0(1 − Y0) − φC, logo water_err ≡ 0 enquanto C ≤ q. Quando C > q, o defeito é φ(C − q).
  - Trajetória em τ → 0: C_on = (1 − c_w) − a·ω_r·s_wr/c_s.
  - G_99,sf ≈ 0,99(1 − c_g − ω_r)/c_w no limite de c_w pequeno.
  - Tudo confere com o LEIAME.
- **Unidades.**
  - G = u·t/(φ0·dx·S_l0) ↔ n_CO2·V_m,seco/V0, com V0 = 1088,264 cm³/kgw (salmoura com CO2) e V_m = 66,455 cm³/mol.
  - c_w,ef = 0,99·N_w0·V_w/(n_99·V_m,seco), com o mesmo V_m de G_PQ: a EOS se cancela em r_ef.
  - Fator de base previsto: (1 − ω_r − c_g)/(N_w0·V_w/V0) = 0,910279/0,923990 = 0,98515.
  - 150 atm em todos os .pqi do cenário: CO2(g) com log10(150) = 2,176091 e `-pressure 150` em GAS_PHASE.
  - O teto do PHREEQC usa n0 = 2,5568 mol (Na total), correto mesmo com W0 = 0,99998 kg depois da saturação em CO2.
- **PHREEQC.**
  - pitzer.dat; B1 com 4 blocos (101, 101, 67, 67 pontos); D1 com `-diffusion_coefficient 1e-15`, `-dispersivities 2*0`, `closed closed`, `-punch_cells 1`, `-punch_frequency 1`.
  - B3 com GAS_PHASE nova por pacote (descartada; só a solução e a halita são salvas), dn ≤ 200 mol e água removida por pacote ≤ 8,00 % da restante (≤ 4,00 % no refino).
  - Ponte idêntica à bateria fora da linha DATABASE (`diff` vazio).
  - Avisos "Maximum iterations exceeded, 800" só em dnmeio e na ponte, numa etapa de reação recuperada com passo menor; nenhuma linha começa com ERROR.
- **Harness.** Só P2 (`set_state(**residual_brine_state(p, omega=ω_r))`); P1 não é usado, então `Model.balance_errors` é válido sem `balances_with_inflow`. dt explícito em `m.step(dt)`; os cortes estão declarados (n_cuts > 0 em 67 rodadas), como a convenção 2.3 permite. A reconstrução numpy é conferida contra `harness.snapshot` (1,1·10⁻¹⁶).
- **Origem do salt_err.** Não testei tolerância mais apertada: alterar `m.solver` em tempo de execução estaria fora de P1/P2. Concordo que fica como não demonstrado e proposta ao autor.

## 5. Resumo

Os valores do V07 se sustentam: refiz de forma independente todas as métricas do veredito e do LEIAME e elas concordam até a precisão gravada. As correções da rodada 1 estão incorporadas. O ponto material que resta é de interpretação: a única falha D, o início, ocorre só nas 36 rodadas do S0, em que f\* cai exatamente num nó da grade de passos por construção de dt0. Nas 72 rodadas com f\* fora da grade o critério passa (razão ≤ 0,72, inclusive com dt/τ = 20). O LEIAME deve dizer isso e corrigir o desvio 4. Os itens menores tratam de:

- a robustez da falha do salt_err ao horizonte;
- o mecanismo do resíduo de G_99, isolado aqui;
- a ordem em dt do início e do G_seco, que não foi verificada como a matriz pede;
- a base de V_m do c_w,aq;
- duas inconsistências de texto.

Nenhuma correção exige rerodar o Firedrake ou o PHREEQC. A reprovação do V07 pela regra 2.7 (salt_err, M) e a suspensão de V09/V10/V12 até decisão do autor não mudam.
