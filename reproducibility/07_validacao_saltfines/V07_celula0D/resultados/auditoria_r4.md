# V07: auditoria adversarial, rodada 4

Data: 2026-10-09. Objeto: `V07_celula0D/` na versão revisada após a rodada 3. Arquivos examinados: `LEIAME.md` e `LEIAME.tpl`; `resultados/veredito.json`, com 61 linhas; `resultados/onset_eps/`, com 56 JSON; `comparacao_onset_eps.json`, `comparacao_controle_alinhamento.json` e `comparacao_g99_termo_gas.json`; `metricas.py`, `compara.py`, `roda_onset_eps.py` e `figuras/fig6_inicio_eps.png`.

Scripts e saídas desta auditoria estão em `resultados/auditoria_r4_scripts/`. Nenhum deles importa `compara.py`, `metricas.py`, `casos.py` nem os scripts das auditorias anteriores. As constantes vêm dos Params gravados em `series/<id>.json`.

- `a4_onset.py` → `a4_onset.out` e `a4_onset.json`: recalcula das séries brutas (108 + 14) os seguintes itens: início, ε, Δf_V, razão, K, R0, desvio contra (1 − ε)·R0, cortes até o início e ε crítico. Recalcula também a varredura a partir de `f_V_on` dos 56 JSON, com Δf_V, ε e R0 refeitos a partir dos Params.
- `a4_fd.py` → `a4_fd.jsonl` (logs `a4_fd_A.log` e `a4_fd_B.log`): **9 rodadas Firedrake novas e curtas**, escritas de forma independente de `roda_onset_eps.py`. Usam só o patch P2, passo fixo e no máximo 2 processos simultâneos, e nada foi gravado em `series/` nem em `onset_eps/`. Quatro rodadas reconferem casos da varredura. Cinco testam a relação em combinações fora das 7 referências. As rodadas gravam também Ψ no fim do passo do início e o cristal formado nele, o que confere os passos 2 e 3 da dedução de R0.
- `a4_cortes.py` → `a4_cortes.out`: as 2 rodadas da varredura com corte no passo do início.
- `a4_g99_pq.py` → `a4_g99_pq.out`: razão dG_99/dtermo com o termo interpolado, e f\*_V do PHREEQC por extrapolação da halita em 101 e 401 passos.
- `a4_resto.py` → `a4_resto.out`: salt_err, teto, G_seco/G_eq, balanço de CO2 e cry > 0 contra cry > 10⁻¹² (linhas que não mudaram).

**Veredito: confirmed.** As métricas novas ou alteradas foram recalculadas de forma independente e concordam (seção 2). O problema material da rodada 3 e os quatro problemas menores estão resolvidos com evidência (seção 1). A relação razão = (1 − ε)·R0(dt/τ) foi deduzida de novo e confirmada por rodadas novas fora do domínio da varredura (seção 3). O veredito do V07 continua o mesmo: reprovado pelo salt_err (classe M), com as conclusões de sal de V09, V10 e V12 suspensas. Restam observações menores (seção 4), nenhuma das quais altera números ou conclusões.

## 1. Resolução dos problemas das auditorias anteriores

| Auditoria, item | Pedido | Situação |
|---|---|---|
| r1 2.1 (água, classe E sem base) | registrar como erro de especificação; defeito C > 1 como M | resolvido na rodada 2 e reconferido na r3; inalterado (linhas 25 a 28 do veredito) |
| r1 2.2 (terceiro efeito no G_99) | responder | resolvido (identidade da água líquida, 2,7·10⁻¹²); a razão foi corrigida nesta revisão (abaixo) |
| r2 2.1 (início como falha D) | separar posição do início × alinhamento | superado pela r3 2.1 (abaixo); início no passo certo em 178 de 178 rodadas (recalculado) |
| **r3 2.1 (razão = (1 − ε)·R0; falha também fora da grade)** | trocar a dicotomia grade/fora da grade pela relação; rebaixar "fora da grade, passou"; restituir dt/τ; recomendar cota K·\|df_V/dt\|·dt ou passo do início | **resolvido** (ver o detalhe abaixo da tabela) |
| r3 menor 1 (G_99 × termo, "1,12 a 1,14") | corrigir o estimador | resolvido: o termo agora é interpolado em f_W = 0,99, com razão de 1,0101 a 1,0131 (recalculado); o "1,12 a 1,14" fica só no histórico da rodada 2 e é corrigido na rodada 3 |
| r3 menor 2 (f\*_V PHREEQC 101/401) | dizer que a linha testa o estimador | resolvido: linhas 39 e 46 novas, linha 45 redescrita; d = −2,633·10⁻⁷ e 2,38·10⁻¹³ (recalculados) |
| r3 menor 3 (cortes nas 14 de controle) | declarar | resolvido: seções 3.1, 6.1 e 6.4 e linha 11; 8 de 14 rodadas, 2 a 13 cortes, 43 em 31 761 passos, nenhum antes do início (recalculado) |
| r3 menor 4 (classe D) | não sugerir que o refino faz passar | resolvido: seção 6.1, linhas 0 e 2 e achado 7 dizem que, sobre o nó, a razão tende a 1 por cima e nunca fica ≤ 1 |

Detalhe da resolução de r3 2.1:
- A relação razão = (1 − ε)·R0(dt/τ) substitui a dicotomia "sobre a grade/fora da grade" nos lugares pedidos: seções 6.1 e 7 (resumo), desvio 4, achado 7 e linha 0 do veredito.
- A linha "fora da grade, passou" (linha 1) foi rebaixada a registrada. Foi acrescentada a linha 2, que falha (D), com ε pequeno.
- dt/τ foi restituído como o fator que fixa R0.
- A recomendação passou a ser "início no passo floor(f\*/Δf_V) + 1" ou a cota K·|df_V/dt|·dt, com a linha 4 (razão/K ≤ 0,991).
- O controle /1000,7 também foi rebaixado a registrado (linha 11).

Não encontrei no LEIAME nenhuma frase que ainda afirme que fora da grade o critério passa, nem que o refino em dt o faz passar. A busca foi feita por "fora da grade", "sobre a grade", "refino em dt", "1,12 a 1,14" e "1,05 a 1,30".

## 2. Métricas recalculadas

| Métrica | Reportado | Recalculado | Concorda |
|---|---|---|---|
| razão máx. do critério como escrito (108) | 1,4133 (S0_cgS_omr_cwef_tau0.003_d0, dt/τ = 17, ε = 0) | 1,413277 (mesma rodada; r = 17,02; ε = 0) | sim |
| idem, dt/τ ≤ 0,1 (42 rodadas) | 1,0197 | 1,019687 (S0_cg0_om0_cwdecl_tau0.003_d2) | sim |
| rodadas sobre o nó; > 1 entre elas | 36 (S0); 36 | 36, todas do S0; 36 | sim |
| razão máx. fora da grade (72); > 1; dt/τ ≤ 0,1 | 0,7178 (ε = 0,386); 0; 0,620 | 0,717838 (ε = 0,38648); 0; 0,620127 (26) | sim |
| ε das 72 (contagens) | 0,386 (12), 0,469 (4), 0,546 (8), 0,773 (8), 0,862 (16), 0,893 (24) | idênticas | sim |
| ε crítico 1 − 1/R0 nas 72 | 1,8·10⁻⁴ a 0,145 | 1,787·10⁻⁴ a 0,1453 | sim |
| varredura: razão máx.; > 1; ε ≤ 0,05 com > 1 | 1,4119 (S0, ε = 0,001); 22 de 54; 17 de 21 | 1,411863; 22 de 54; 17 de 21 | sim |
| varredura: 1,2719 / 1,1115 / 1,0095 / 1,0011 | idem | 1,2719 / 1,1115 / 1,0095 / 1,0011 (Δf_V e razão refeitos dos Params: diferença 0 contra os JSON) | sim |
| desvio relativo máx. contra (1 − ε)·R0 (108 + 14 + 54) | 2,33·10⁻⁹ | 2,329·10⁻⁹ (principal 7,5·10⁻¹⁰; controle 6,4·10⁻¹⁰; varredura 2,33·10⁻⁹) | sim |
| razão/K máx. (176); faixa de K | 0,9907; 1,17 a 1,46 | 0,99071; K de 1,1684 a 1,4593 | sim |
| início ≠ floor(f\*/Δf_V) + 1 | 0 de 178 | 0 de 108, 0 de 14, 0 de 56 (e 0 das 9 rodadas desta auditoria) | sim |
| cortes até o passo do início [principal, controle, varredura] | [0, 0, 2] | [0, 0, 2] | sim |
| avanço de f_V por passo antes do início = Δf_V | (premissa) | desvio relativo máx. 1,9·10⁻¹² (122 séries) | sim |
| controle /1000,7: razão máx.; faixa; ε | 0,8395; 0,38 a 0,84; 0,35 a 0,62 | 0,839473; 0,3765 a 0,8395; 0,350 a 0,624 | sim |
| controle: rodadas com corte; cortes; passos | 8 de 14; 43; 31 761 | 8; 43 (2, 2, 3, 4, 4, 6, 9, 13); 31 761 | sim |
| R0 por referência (ε crítico) | 1,4133 (0,292); 1,170 (0,145); 1,164 (0,141); 1,144 (0,126); 1,0197 (0,0193); 1,0112 (0,0111); 1,0012 (0,00124) | iguais | sim |
| G_99: razão dG_99/dtermo, 12 combinações com c_g > 0 | 1,0101 a 1,0131; c_w físico 1,01010 a 1,01014 | 1,01010 a 1,01313; c_w físico 1,010103 a 1,010145 (1/0,99 = 1,010101) | sim |
| idem, estimador antigo (1º passo com f_W ≥ 0,99) | 0,908 a 1,300 | 0,9076 a 1,2997 | sim |
| linha 33 (S0_cgS_om0_cwdecl): dG_99; dtermo | 1,940·10⁻³; 1,9148·10⁻³ | 1,9400·10⁻³; 1,9148·10⁻³ | sim |
| f\*_V PHREEQC (com CO2), extrapolação da halita, 101 / 401 | 0,5598929 / 0,5598929; diferença 2,38·10⁻¹³ | 0,559892937 / 0,559892937; −2,38·10⁻¹³ (ajuste quadrático em 3 pontos: idêntico) | sim |
| idem sem CO2; diferença 101/401 | 0,5617968; 8,8·10⁻¹¹ | 0,561796825; −8,78·10⁻¹¹ | sim |
| d_fstar_PQ S1co2 (extrapolação) | −2,63·10⁻⁷ | −2,6332·10⁻⁷ | sim |
| d_fstar_PQ S1 sem CO2 (extrapolação) | 6,55·10⁻⁵ | 6,5544·10⁻⁵ | sim |
| salt_err (modelo) máx. | 4,042·10⁻¹⁰ | 4,0417·10⁻¹⁰ | sim |
| teto máx. | 4,334·10⁻¹⁰ | 4,3343·10⁻¹⁰ | sim |
| G_seco/G_eq − 1 em τ = 0,003 | 2,81·10⁻³ | 2,8107·10⁻³ | sim |
| balanço de CO2 da célula | 2,118·10⁻¹¹ | 2,1175·10⁻¹¹ | sim |
| cry > 0 × cry > 10⁻¹² em passos diferentes | 12 | 12 | sim |
| veredito.json × tabela do LEIAME | 61 = 61 | `vc.tabela_veredito_md('V07')` regenerada agora: 63 linhas de tabela (cabeçalho, separador e 61 linhas de dados), as 63 presentes literalmente no LEIAME; falham 3 (linhas 0 e 2, D; linha 14, M) | sim |

As linhas que a revisão diz não terem mudado não foram todas recalculadas de novo. A r3 reproduziu as 55 linhas anteriores, e as cinco reconferidas aqui (salt_err, teto, G_seco/G_eq, CO2 e cry) coincidem com ela. As datas dos arquivos protegidos não mudaram: as 122 + 1 séries, os `.pqi`, os CSV do PHREEQC e `auditoria_r1.md` a `auditoria_r3.md` são de 2026-10-07, e o harness é de 2026-10-07 15:19. Nenhum `.py` do pacote em `co2-injection` é mais novo que a auditoria r3.

## 3. Rederivação de R0 e rodadas Firedrake independentes

**Dedução.** Refiz a dedução com o flash linear por partes. Valem S_l = [(1 − A)(1 − c_w) − C]/a, C fixado pelo balanço de CO2 e φ = φ0 na janela do início. Ψ = φ(Y − c_s·S_l) é nulo em f\*_V.

No passo que cruza f\*_V, o excesso sem cristal é (1 − ε)·Δf_V e Ψ₀ = φ0·c_s·S_l0·(1 − ε)·Δf_V. Em Euler implícito, o cristal do passo é φ0·ΔA = r·Ψ, com Ψ avaliado no fim do passo. Cada unidade de ΔA tira ΔA de Y e reduz S_l em ΔA·(1 − c_w)/a, o que dá Ψ = Ψ₀ − φ0·ΔA/K. Segue:
- Ψ = Ψ₀/(1 + r/K);
- excesso = (1 − ε)·Δf_V·[1 + (K − 1)·r/(K + r)] = (1 − ε)·R0·Δf_V, com R0 = K(1 + r)/(K + r).

Isso coincide com a seção 6.1 do LEIAME. Duas consequências são exatas:
- (1 − ε)·R0 < K para r finito, de modo que a cota K·|df_V/dt|·dt nunca é atingida. A linha 4 está corretamente só registrada; ela é uma identidade e não um teste.
- O ε crítico é 1 − 1/R0.

**Rodadas novas** (`a4_fd.jsonl`). O dt foi escolhido como dt = f\*/((k + ε)·c_w·u/(a·φ0·dx·s_wr)), com k = floor(f\*/Δf_V,ref). É uma construção diferente da de `roda_onset_eps.py`, que usa N0 = t_seca/dt_ref.

| Referência (Params) | ε | dt/τ | K | razão | (1 − ε)·R0 | desvio | Ψ_fim/[Ψ₀/(1 + r/K)] − 1 |
|---|---|---|---|---|---|---|---|
| S0_cgS_omr_cwef_tau0.003_d0 | 0,001 | 17,05 | 1,448 | 1,41192 | 1,41192 | 1,8·10⁻¹¹ | 1,6·10⁻¹¹ |
| S1_cgS_omr_cwdecl_tau0.003_d2 | 0,001 | 0,078 | 1,181 | 1,01018 | 1,01018 | 3,4·10⁻¹⁰ | 3,4·10⁻¹⁰ |
| S1_cgS_omr_cwef_tau0.003_d0 | 0,30 | 19,74 | 1,180 | 0,81902 | 0,81902 | 7,1·10⁻¹¹ | 7,4·10⁻¹¹ |
| S1_cgS_omr_cwef_tau0.0125_d0 | 0,24 | 4,74 | 1,180 | 0,86964 | 0,86964 | 4,3·10⁻¹¹ | 4,4·10⁻¹¹ |
| *S0_cg0_om0_cwaq_tau0.05_d0 (nova)* | 0,002 | 1,07 | 1,351 | **1,15331** | 1,15331 | 2,4·10⁻¹¹ | 2,4·10⁻¹¹ |
| *S0_cgS_omr_cwdecl_tau0.0125_d0 (nova, K máx.)* | 0,02 | 0,064 | 1,459 | 0,99880 | 0,99880 | 9,9·10⁻¹² | 1,0·10⁻¹¹ |
| *S0_cgS_omr_cwdecl_tau0.003_d0 (nova)* | 0,15 | 0,265 | 1,459 | 0,90900 | 0,90900 | 1,1·10⁻¹⁰ | 1,1·10⁻¹⁰ |
| *S1co2_cgS_om0_cwdecl_tau0.2_d0 (nova)* | 0,02 | 0,0047 | 1,174 | 0,98068 | 0,98068 | 2,5·10⁻¹¹ | 2,5·10⁻¹¹ |
| S1_cgS_omr_cwef_tau0.003_d0 (corte) | 0,25 | 19,74 | 1,180 | 0,290237 | 0,877522 (dt inteiro) | (ver abaixo) | |

Resultados das rodadas:
- Nas 8 rodadas sem corte, a relação vale a 3,4·10⁻¹⁰ ou melhor. Isso inclui quatro combinações que a varredura não cobre: c_g = 0 com c_w do aquífero e dt/τ ≈ 1, o K máximo de 1,459, e S1co2 com c_w = 0,08 e τ = 0,2.
- O cristal formado no passo do início coincide com r·Ψ₀/(1 + r/K) com a mesma precisão. Os passos 2 e 3 da dedução ficam conferidos diretamente, e não só pelo resultado final.
- O início cai em floor(f\*/Δf_V) + 1 nas 9 rodadas.
- A falha com ε pequeno se reproduz numa combinação nova: 1,153 com ε = 0,002 em S0_cg0_om0_cwaq, dt/τ = 1,07.

**As 2 rodadas com corte da varredura** (`a4_cortes.out`):
- O corte em S1_cgS_omr_cwef_tau0.003_d0 com ε = 0,25 é determinístico. Reproduzi a razão bit a bit (0,29023723817532254). Com ε = 0,24 e ε = 0,30, na mesma combinação e na vizinha, não há corte.
- As duas rodadas com corte obedecem à mesma relação quando se usa o passo realmente dado (dt/2). A razão é (1/2 − ε)·R0(r/2): 0,290237 e 0,280068, contra 0,290237 e 0,280068 medidos (desvio de 1,4·10⁻¹¹ e 1,5·10⁻¹¹).
- Excluí-las das estatísticas não esconde nenhuma discordância, e as duas estão abaixo de 1. Ver a observação 1 da seção 4.

**Tuning.** Nenhum critério da matriz foi afrouxado:
- As duas mudanças de status foram rebaixamentos (linhas 1 e 11 passaram a registradas).
- A linha nova da varredura (linha 2) falha.
- O limite de 10⁻⁶ da linha 3 (identidade) está declarado como fixado depois de ver os dados (desvio 9). A linha não substitui nenhum critério da matriz.
- A exclusão das 2 rodadas com corte não muda o máximo nem a classe da linha 2.

## 4. Observações menores (não alteram números nem conclusões)

1. **Rodadas com corte no passo do início.** O LEIAME (seção 6.1) e a linha 7 do veredito dizem que "a relação não se aplica" ao passo cortado. Mais preciso: a relação vale com o passo efetivo. Para um passo meio, a razão é (h'/h − ε)·R0(r·h'/h) (a 1,5·10⁻¹¹, seção 3). Convém trocar a frase e citar esses dois números. A exclusão das estatísticas pode ficar.
2. **Rastreabilidade de 1 das 56 rodadas da varredura.** `roda_onset_eps.log` começa com "55 rodadas, 2 processos". A rodada `S0_cgS_omr_cwef_tau0.003_d0__eps0.001.json`, gravada às 11:38:58, foi feita antes desse lançamento e não aparece no log. Ela é o pior caso da linha 2 (1,41186). O JSON é coerente: refiz Δf_V, ε e a razão a partir dos Params (diferença 0). Uma rodada independente desta auditoria, com dt ligeiramente diferente, dá 1,41192 = (1 − ε)·R0 a 1,8·10⁻¹¹. Convém registrar a origem dessa rodada no histórico.
3. **Escapes literais no histórico da rodada 3** (seção 12). Aparecem `\"sobre a grade/fora da grade\"`, `\"fora da grade, passou\"` e `floor(f\\*/Δf_V)`. Em Markdown, a sequência `\\*` deixa uma barra invertida visível. São sobras de serialização a corrigir no `LEIAME.tpl`.
4. **`comum/vcomum.py`** tem data de modificação 2026-10-09 11:40:22, dentro da janela desta revisão (`metricas.py` 11:39, `compara.py` 11:56). O relatório do executor diz que não o tocou. Outros processos estavam ativos na mesma hora (por exemplo, `V01_ancoras/resultados/veredito.json` foi modificado às 11:41), e não há controle de versão para atribuir a mudança. A tabela do V07 regenerada agora com `vc.tabela_veredito_md` coincide com a do LEIAME, de modo que o V07 não é afetado. Fica registrado para quem coordena a matriz.
5. **Redação "passam porque o ε delas é alto"** (desvio 4 e achado 7). A condição exata é ε > 1 − 1/R0. Nas 72 rodadas de S1 e S1co2, o ε mínimo (0,386) supera o ε crítico máximo (0,145). O texto da seção 6.1 já diz isso, e os outros dois lugares poderiam repetir a condição.

## 5. Resumo

O problema material da rodada 3 está resolvido:
- A razão do critério do início é tratada como (1 − ε)·R0(dt/τ), com R0 = K(1 + r)/(K + r).
- A forma fechada de R0, dedução do executor, foi rederivada aqui. Ela vale a 2,3·10⁻⁹ nas 176 rodadas sem corte e a 3,4·10⁻¹⁰ em 8 rodadas Firedrake independentes, 4 delas em combinações novas.
- As linhas "fora da grade" e do controle foram rebaixadas a registradas, e a nova linha da varredura em ε falha (D).
- dt/τ foi restituído como o fator do excesso, e a recomendação para a matriz é a cota K·|df_V/dt|·dt ou o passo do início.

Os quatro problemas menores também foram resolvidos:
- a razão do G_99 é de 1,0101 a 1,0131;
- f\*_V do PHREEQC por extrapolação da halita coincide em 101 e 401 passos a 2,4·10⁻¹³, com d = −2,6·10⁻⁷;
- os cortes das 14 rodadas de controle estão declarados;
- a classe D está bem redigida.

Todas as métricas novas ou alteradas foram recalculadas e concordam. `veredito.json`, a tabela do LEIAME e as métricas devolvidas são consistentes (61 linhas; falham início D, varredura D e salt_err M). V07 continua reprovado pelo salt_err (M, 4,0·10⁻¹⁰ contra 10⁻¹²) pela regra 2.7, e as conclusões de sal de V09, V10 e V12 ficam suspensas até a decisão do autor.
