# V07: auditoria adversarial, rodada 3

Data: 2026-10-07. Objeto: `V07_celula0D/` na versão revisada após a rodada 2 (`LEIAME.md`, `resultados/veredito.json` com 55 linhas, `resultados/series/` com 108 + 14 rodadas, `comparacao_controle_alinhamento.json`, `comparacao_g99_termo_gas.json`). Scripts e saídas desta auditoria estão em `resultados/auditoria_r3_scripts/`. Nenhum deles importa `compara.py`, `metricas.py`, `casos.py` nem os scripts das rodadas 1 e 2:

- `a3_saltfines.py` → `a3_runs.json`: reconstrução do flash a partir de (C, Y, A, Sa) e métricas por rodada, nas 122 séries;
- `a3_onset.py` → `a3_onset.out`: início, posição de f\* na grade, razão;
- `a3_resumo.py` → `a3_resumo.out`: teto, sal, β, ramo, água, CO2, w_liq, G_99, cortes;
- `a3_beta.py` → `a3_beta.out` e `a3_ordem.out`: β(τ) interpolado e ordem de X(t\*);
- `a3_pq.py` → `a3_pq.out` e `a3_ratios.out`: lado PHREEQC e razões entre códigos;
- `a3_onset_eps.py` → `a3_onset_eps.jsonl`: **6 rodadas Firedrake novas e curtas**, até 2 passos depois do início. Usam os mesmos Params das rodadas de referência, só o patch P2 e nenhum corte de passo. Só dt muda, para pôr f\* numa fração ε escolhida do passo. Nada foi gravado em `series/`.

**Veredito: issues.** Os números do veredito foram reproduzidos (seção 1). A nova leitura do início da cristalização, que a revisão apresenta como o ponto material corrigido, generaliza além dos dados e é refutada por rodadas novas (seção 2). O veredito final do V07 não muda: reprovado pelo salt_err (M), com a suspensão de V09/V10/V12.

## 1. Métricas recalculadas

Conferências de base (`a3_resumo.out`, `a3_onset.out`):
- o flash refeito coincide com as colunas S_l, inv_w, out_w e w_liq gravadas e com cry (diferença 0);
- o passo de f_V antes do início é exatamente Δf_V = dt·c_w·u/(a·φ0·dx·s_wr), com desvio máximo de 5·10⁻¹⁶;
- não há corte antes do início nas 108 rodadas nem nas 14 extras.

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| razão do início, máx. (108) | 1,4133 | 1,41328 (S0_cgS_omr_cwef_tau0.003_d0, dt/τ = 17,0) | sim |
| rodadas com f\* sobre a grade; razão máx. nelas | 36 (S0); 1,4133 | 36, todas do S0; 1,41328 | sim |
| razão máx., f\* fora da grade (72) | 0,71784; 0 > 1; 0,620 com dt/τ ≤ 0,1 (26) | 0,717838 (S1_cgS_omr_cwef_tau0.003_d0); 0; 0,62013 (26) | sim |
| início ≠ floor(f\*/Δf_V) + 1 | 0 de 108 | 0 de 108; 0 de 14 extras; 0 de 6 rodadas novas | sim |
| controle /1000,7, razão máx. | 0,8395 | 0,839473 (ε = 0,406) | sim |
| razão máx. com dt/τ ≤ 0,1 (42) | 1,0197 | 1,019687 (S0_cg0_om0_cwdecl_tau0.003_d2) | sim |
| cry > 0 × cry > 1e-12, rodadas diferentes | 12 | 12 | sim |
| teto, máx.; a 5τ | 4,334e-10; 5,7e-3 | 4,3343e-10; 5,6867e-3 | sim |
| salt_err (modelo), máx.; τ ≤ 0,05 | 4,042e-10; 8,1e-11 | 4,0417e-10; 8,1134e-11 | sim |
| sal da célula > 1e-12 no passo da secagem; em t_seca + 5τ | 48; 63 | 48 (máx. 1,2065e-10); 63 | sim |
| salt_err em dt0, dt0/2, dt0/4 (S0 cg0; S1 decl; S1 ef; τ = 0,2) | 2,76/2,84/2,88e-10; 3,76/3,86/3,28e-10; 2,5/4,9/14e-12 | 2,764/2,837/2,876e-10; 3,758/3,856/3,276e-10; 2,516/4,876/14,04e-12 | sim |
| β mín./máx.; 0 ≤ β ≤ 1 | 1,762e-4; 0,54611 | 1,7621e-4; 0,546106; 108/108 | sim |
| inclinação de β(τ), cruzamento z = 1 − c_w interpolado (refino) | 0,99818; 0,99872 | 0,99818; 0,99872; 9 combinações 0,98456 a 0,99881 | sim |
| idem, quantizado (refino; 9 combinações em dt0) | [0,953; 0,895]; [0,663; 1,002] | [0,95286; 0,89537]; [0,6633; 1,0024] | sim |
| G_seco/G_eq − 1 em τ = 0,003 | 2,8107e-3 | 2,81074e-3 | sim |
| inclinação do ramo/c_s − 1, τ = 0,003 | 2,074e-7 | 2,0738e-7 (≥ 172 pontos) | sim |
| ordem de X(t\*), dt0/τ ≤ 1 | [0,88437; 1,1259] | [0,8844; 1,1259]; fora do domínio 0,967; 2,348; 3,034 | sim |
| water_err τ = 0,003; τ > 0,01; C_fim máx. | 8,598e-12; 0,017267; 1,0080 | 8,5976e-12; 0,0172674; 1,008034 | sim |
| identidade water_err = φ_fim(C_fim − 1)/w0 | 3,051e-10 | 3,0508e-10 | sim |
| critério de água da matriz, desvio relativo (81) | [0,741; 1,0] | [0,74125; 1,0000] | sim |
| identidade de w_liq (z ≤ 1 − c_w) | 2,710e-12 | 2,7105e-12 (S0_cg0_om0_cwdecl_tau0.0125_d2) | sim |
| G_99, variação máx., c_w físico; c_g = 0 | 9,813e-7; ≤ 6,5e-12 | 9,8132e-7; 6,52e-12 | sim |
| G_99 × termo do gás retido, S0_cgS_om0_cwdecl | 1,940e-3 × 1,921e-3 (1,010) | 1,9400e-3 × 1,9148e-3 (1,013, termo interpolado em f_W = 0,99) | sim (ver 3.1) |
| balanço de CO2 da célula | 2,118e-11 | 2,1175e-11 | sim |
| identidade 2 × 20 células | 3,331e-16, 1180 de 1190 passos | 3,331e-16; primeiro passo com t diferente: 1180 | sim |
| rodadas com corte; cortes; passos | 67; 294; 168 188 | 67; 294; 168 188 | sim |
| f\*_V PHREEQC com CO2; d_fstar_PQ S1co2 | 0,559857; 3,585e-5 | 0,5598929 por extrapolação linear da halita; d = −2,6e-7 (ver 3.2) | sim (critério 0,003) |
| d_fstar_PQ S1 sem CO2; S1 ω0(1 − c_g); S0 | 8,469e-5; 0,01353; −0,0599 | 6,55e-5; 0,01349; −0,05989 | sim |
| teto S1 × PHREEQC | −7,568e-6 | −7,568e-6 | sim |
| B3: n_99; G_99,PQ; Γ_99; dn máx.; água por pacote | 10 897,2; 665,44; 479,6; 200; ≤ 8 % | 10 897,16; 665,440; 479,59; 200; 8,003 % | sim |
| fator_aw; c_w,ef | 1,1276; 1,37466e-3 | 1,12754; 1,37469e-3 (W0 = 0,99998 kg) | sim |
| r_ef; previsto | 0,98376; 0,98515 | 0,983761; 0,985133 (−0,139 %) | sim |
| r_aq; r_ef/fator_aw; com V_m corrigido | 0,86739; 0,87246; −1,9e-4 | 0,867390; 0,872481; −2,1e-4 | sim |
| r_decl; 1/r_decl; razão dos c_w | 0,015535; 64,4; 51,32 | 0,0155348; 64,371; 51,322 | sim |

PHREEQC: os `.pqi` usam pitzer.dat, `temp 50`, `pressure 150` e `CO2(g) 2.176091` (log10 de 150 atm). O B3 tem GAS_PHASE `-fixed_pressure`, `-pressure 150` e é descartado a cada pacote. Os `.pqi` só têm bytes ASCII. Nenhuma linha de ERROR nas `.pqo`. Fora o aviso de DATABASE, os únicos avisos são "Maximum iterations exceeded, 800" em `dnmeio` e na ponte, recuperados com passo menor; estão declarados.

Formas fechadas, refeitas à mão:
- G_eq = [(1 − c_w)(1 − ω_r) − c_g]/c_w e G_fant = a/c_w, a partir de c_w·G·φ0·S_l0 = φC − φ0C0, com C_seco = (1 − c_w)(1 − A) e φ(Y + A) + Sa = φ0Y0;
- f\*_V = 1 − ω_r/c_s;
- inclinação do ramo c_s, com φ = φ0 na janela (S_l ≥ 0,056 > sl_film);
- inv_w = φ(1 − A − C − Y), e daí water_err ≡ 0 enquanto z < 1;
- fator de aceleração no passo do início K = a/(a − c_s(1 − c_w)), de dS_l = −dC/(a − c_s(1 − c_w)) contra −dC/a antes do início.

Tudo confere com o LEIAME.

## 2. Problema material

### 2.1 A razão do início não depende de "sobre a grade" contra "fora da grade": depende de ε e de dt/τ, e falha também fora da grade

O LEIAME afirma que a razão δ/(|df_V/dt|·dt) excede 1 só quando f\*_V cai exatamente num nó da grade e que, fora da grade, o critério passa. A afirmação aparece em seis lugares:
- seção 6.1;
- seção 7 ("Resumo"): "só nas 36 rodadas do S0 [...] a desigualdade estrita é inatingível por desenho das rodadas";
- seção 8, item 4: "as 72 rodadas de S1 e S1co2, fora da grade, passam";
- seção 9, item 7: "excede 1 só quando f\*_V cai exatamente num nó";
- linha nova do veredito "razão [...] f\* fora da grade [...] passou: sim";
- relatório do executor: "dt/tau=17 deixa de ser apontado como causa".

Os dados mostram uma relação exata, mais simples e diferente. Seja ε = f\*/Δf_V − floor(f\*/Δf_V) a posição de f\* dentro do passo, com ε = 0 sobre o nó. Seja R0(dt/τ) a razão medida sobre o nó para o mesmo caso. Então:

razão = (1 − ε)·R0(dt/τ), com R0 → K = a/(a − c_s(1 − c_w)) para dt/τ ≫ 1 e R0 → 1 para dt/τ → 0.

Conferência com os números do próprio executor:
- 0,594 × 1,41328 = 0,83949, contra 0,83947 medido (controle `S0_cgS_omr_cwef_tau0.003_d0x`, ε = 0,406);
- 0,6 × 1,01969 = 0,61181, contra 0,61180 (`S0_cg0_om0_cwdecl_tau0.003_d2x`, ε = 0,4).

Nas 72 rodadas de S1/S1co2, ε vale 0,386; 0,546; 0,773; 0,862 ou 0,893 (`a3_onset.out`), e 0,718 = (1 − 0,3865) × 1,170. As 72 rodadas passam porque o f\* do S1 cai, por acaso, no meio ou no fim do passo. Isso não decorre de f\* estar fora da grade. O controle /1000,7 não testa a hipótese, porque põe f\* em ε entre 0,35 e 0,62 em todas as 14 rodadas.

Rodadas novas (`a3_onset_eps.py`, `a3_onset_eps.jsonl`): mesmos Params, só P2 e 0 cortes; em todas o início cai no passo floor(f\*/Δf_V) + 1.

| Referência | ε | dt/τ | razão | (1 − ε)·R0 |
|---|---|---|---|---|
| S0_cgS_omr_cwef_tau0.003_d0 (reproduz o controle) | 0,406 | 17,0 | 0,8395 | 0,8395 |
| S0_cgS_omr_cwef_tau0.003_d0 | 0,100 | 17,0 | **1,2719** | 1,2720 |
| S1_cgS_omr_cwef_tau0.003_d0 | 0,050 | 19,7 | **1,1115** | 1,1115 (R0 = 1,170) |
| S1_cgS_omr_cwef_tau0.003_d0 | 0,600 | 19,7 | 0,4680 | 0,4680 |
| S0_cg0_om0_cwdecl_tau0.003_d2 | 0,010 | 0,080 | **1,0095** | 1,0095 |
| S1_cgS_omr_cwdecl_tau0.003_d2 | 0,010 | 0,078 | **1,0011** | (R0 = 1,0112) |

Consequências:
- **O critério falha fora da grade sempre que ε < 1 − 1/R0.** Isso vale também no S1, que o LEIAME diz passar. Com dt/τ ≈ 20, a falha ocorre para ε < 0,29 (S0, c_g = 0,16, c_w,ef) ou ε < 0,15 (S1). Com dt/τ ≈ 0,08, ocorre para ε < 0,02.
- **dt/τ é o que fixa o tamanho do excesso** (R0 de 1,001 em dt/τ = 0,005 a 1,413 em dt/τ = 17). Retirar dt/τ como causa está errado. A grade só determina ε.
- **O que se sustenta:**
  - o início está no passo certo em todas as rodadas (108 + 14 + 6);
  - o critério da matriz, uma cota de um passo, não é adequado para Euler implícito com aceleração dentro do passo;
  - a sugestão "início no passo floor(f\*/Δf_V) + 1" é a correta. A alternativa |δ| ≤ 2|df_V/dt|·dt só vale porque K ≤ 1,45 nestes conjuntos; a cota geral é K·|df_V/dt|·dt, com K = a/(a − c_s(1 − c_w)).
- **A linha "f\* fora da grade, passou"** não é evidência de aprovação. É uma amostra de ε favorável e deve ser rebaixada a registro ou reescrita como função de ε.

**Correção pedida (sem rerodar as 108):**
- substituir em 6.1, 7, 8.4 e 9.7 a dicotomia "sobre a grade/fora da grade" pela relação razão = (1 − ε)·R0(dt/τ), citando as rodadas desta auditoria;
- rebaixar a linha "fora da grade, passou" a registrada, ou acrescentar uma linha com ε pequeno que falha;
- restituir dt/τ como o fator que fixa R0;
- reformular a recomendação para a matriz como cota K·|df_V/dt|·dt ou como passo do início.

A classe D da falha como escrita e a conclusão "não é erro de posição do início no código" ficam.

## 3. Problemas menores

1. **Razão G_99 × termo do gás retido com c_w físico.** O LEIAME (6.5) e o histórico (rodada 2, item 2) citam razão de 1,12 a 1,14 para S0 com c_w físico. O CSV `comparacao_g99_termo_gas.csv` tem 0,908 a 1,300 com c_w físico. Esses valores vêm de avaliar o termo no primeiro passo depois de f_W = 0,99, sem interpolar (`metricas.py`, linha 198). Interpolado em f_W = 0,99, o termo dá razão de 1,0101 a 1,0131 nas 12 combinações com c_g > 0, inclusive com c_w físico (`a3_resumo.out`). O mecanismo fica mais bem demonstrado do que o texto diz, mas o número 1,12 a 1,14 é um artefato do estimador e deve ser corrigido. O relatório do executor cita ainda "1,05 a 1,30", que não confere com o CSV (mínimo 0,908).
2. **f\*_V do PHREEQC e refino 101/401.** Extrapolando linearmente a halita dos dois primeiros pontos com halita, o PHREEQC com CO2 dá f\*_V = 0,5598929 em 101 e em 401 passos (diferença 2,4·10⁻¹³). O valor 0,559857 e a diferença 101/401 de 3,46·10⁻⁵ medem o erro do estimador por cruzamento de SI, não do PHREEQC. Com esse estimador, d_fstar_PQ(S1co2) = −2,6·10⁻⁷. Nada muda nos critérios; convém dizer que a linha "101 contra 401" testa o estimador.
3. **Cortes nas 14 rodadas de controle.** 8 das 14 rodadas `*x` têm n_cuts > 0, de 2 a 13 cortes (log `roda_saltfines_extra.log`). Nenhum ocorre antes do início (`a3_onset.out`), então a razão não é afetada. O LEIAME, porém, não declara esses cortes como faz para as 108 rodadas.
4. **Classe D da falha como escrita.** Sobre o nó (ε = 0), a razão tende a 1 por cima quando dt/τ → 0 e nunca fica ≤ 1 por refino; a falha não "cai a zero" com dt. A classe D é aceitável só como rótulo do excesso (R0 − 1 ∝ dt/τ). O LEIAME já diz que o critério é inatingível sobre o nó; basta não sugerir que o refino em dt o faria passar.

## 4. Pontos verificados sem ressalva

- Params e patch: as 122 séries têm os Params declarados (c_inlet = 1, σ_ai = α_diss = c_e = 0, dx = 0,5, τ_strand = min(0,05; τ/4)) e só o P2. Sem P1, `Model.balance_errors` vale sem `balances_with_inflow`. Os cortes estão declarados nas 108.
- Desvios 1 a 10 da seção 8: justificados como na rodada 2. O controle /1000,7 só usa P2 e está fora das 108.
- salt_err (M): a falha não depende do horizonte nem cai com dt. A origem no `snes_rtol = 1e-9` (`model.py`, linha 31) é plausível. Não há API pública para mudar `SOLVER_PARAMETERS`: `Model.__init__` só recebe p, mesh e flow. Fica como não demonstrado, como declarado.
- Volume fantasma e água: as identidades conferem, e a classificação da água (erro de especificação na 0D; defeito C > 1 como M) é coerente com a álgebra.
- Lado entre códigos: r_ef e r_aq conferem a 10⁻⁵. Observação: os dois critérios de 1 % são quase identidades de construção. c_w,ef é definido pelo próprio n_99 do B3, e r_aq/(r_ef/fator_aw) só mede a base de V_m do c_w,aq. O LEIAME já descreve isso como consistência.

## 5. Resumo

Todos os números do veredito foram recalculados de forma independente e concordam. O ponto material desta rodada é a nova interpretação do início. Rodadas novas mostram que a razão do critério é exatamente (1 − ε)·R0(dt/τ) e que ela excede 1 também com f\* fora da grade:
- 1,27 com ε = 0,1 no S0;
- 1,11 com ε = 0,05 no S1;
- 1,001 e 1,009 com ε = 0,01 em dt/τ ≈ 0,08.

A linha "fora da grade, passa" e as frases que retiram dt/τ como causa precisam ser corrigidas. O início no passo correto e a reprovação do V07 pelo salt_err (M), com a suspensão de V09/V10/V12, se mantêm.
