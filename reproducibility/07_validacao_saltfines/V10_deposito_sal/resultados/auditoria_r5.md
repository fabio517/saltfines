# V10: auditoria adversarial, rodada 5

Data: 2026-10-09. Objeto: `V10_deposito_sal/` na revisão r4 (LEIAME.md, compara.py, roda_r4.sh, resultados/veredito.json, veredito.md, metricas.json, tabela_deriva_aditividade.csv, tabela_rh_historia.csv, rh_historia_amostras.csv, figura 13 e as 8 rodadas novas `resultados/saltfines/{g1,g2}_{S0,S1}_N{2000,4000}.*`). Foco: a resolução do item material da auditoria r4 (atribuição da deriva de T_a a mecanismos) e a situação dos itens materiais das rodadas r1 a r3, em particular o teste da RH do sal no instante de passagem pedido na r3.

Scripts e saídas desta auditoria em `resultados/auditoria_r5/`:

- `recalc_r5.py` → `recalc_r5.txt`, `recalc_r5.json`. Lê só `resultados/saltfines/*.npz|json` e não importa `compara.py` nem os scripts das auditorias anteriores. Para as séries a, f, g1 e g2 (S0, S1, S1g; 500 a 4000 células) recalcula: x_dry(t) do perfil de S_l (comparado com o gravado), patamar, v_dry, law_ratio primário e em dk = 4 do estado final, erros de diluição (forma fechada, física e forma aproximada H3), o teste do instante de passagem (dk = 2, 4, 8: law_ratio(t), fração recuperada, F_a/(v T_a) médio e por amostra, depósito/T_a), excesso do estado final, deriva de Sa_prev (média aritmética e harmônica), deriva de T_a da primeira amostra da janela ao final e sua decomposição em φ_a, S_l,a, ω_a, Y_a e ψ_l,a, a tabela de aditividade, salt_err e cortes.
- `recalc_r5_herdadas.py` → `recalc_r5_herdadas.txt`: Sa(0)/patamar, largura da zona de atraso/l_cry (série c) e salt_err máximo de todas as rodadas, com código próprio.

Não rodei Firedrake nem o `compara.py`, que regravaria `resultados/`. Nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados foi alterado.

**Veredito: confirmed.** O item material da r4 está resolvido, e com dados novos (g1 e g2 em 2000 e 4000 células) em vez de só redação. Todas as métricas novas ou alteradas da r4 e as métricas-chave herdadas foram recalculadas de forma independente e coincidem com o relatado. veredito.json, veredito.md, a tabela da seção 8 do LEIAME e as métricas devolvidas no relatório concordam (272 linhas: 41 aprovadas, 18 reprovadas, 213 registradas). As conclusões reescritas seguem dos dados. Restam só itens menores (seção 5), nenhum dos quais muda um número, uma aprovação, uma reprovação ou uma conclusão.

## 1. Itens materiais das auditorias anteriores

| Auditoria | Item | Situação na r4 | Evidência conferida nesta rodada |
|---|---|---|---|
| r1 5.1 | Referência de diluição 1 − c_g errada | Resolvido | Controle f a +2·10⁻⁵ de (1 − c_w − c_g)/(1 − c_w) em todas as malhas (`recalc_r5.txt`) |
| r1 5.2 | Excesso de law_ratio atribuído a φ_a | Substituído (r2/r3) | Ver r3 5 abaixo |
| r1 5.3 | Sinal do limite de Richardson | Resolvido | Inalterado desde a r3, conferido nas auditorias r3 e r4 |
| r2 5.1 | O critério não testa o termo de fluxo | Resolvido | Teste do instante de passagem: depósito/T_a = 0,9783/0,9722/0,9730 em 4000 células, não 1 |
| r2 5.2 | Origem do excesso | Resolvido | Excesso do estado final = deriva de Sa_prev; LR(t) → 1 |
| r3 5 | "RH completa só com φ constante" refutada; pedido: teste com estado do instante de passagem, v_dry local, fração recuperada, deriva de T_a, conclusões reescritas | **Resolvido** | Recalculado de novo aqui (seção 3): LR(t), fração recuperada, deriva de T_a e excesso coincidem. Frases da r2 retiradas de 6.1, 8, 10, 11 e do relatório; só restam em contexto de retirada |
| r4 4 | Atribuição da deriva de T_a a mecanismos além dos dados | **Resolvido** | Seção 4 |

Itens menores da r4:

1. "A decomposição fecha" em vez de "verifica": feito em 6.1, 8, 10, 11, histórico r3 e na nota de `rh_hist_excesso_final_*`. Recalculei a diferença entre a média harmônica e a aritmética dos Sa_prev de passagem: no máximo 0,003 ponto em todas as rodadas (500 a 4000 células, a, f, g1, g2) e ≤ 0,0005 ponto nas rodadas a de 2000 e 4000 células. Confirma a quase identidade e preenche o item em aberto 2 do relatório (que dizia não ter recalculado o valor).
2. Sinal e verbo do achado 1: corrigidos ("os Sa_prev dos instantes de deposição superam o final em +1,27; +0,46; +0,57 %").
3. "Desvio 17" → 21: corrigido.
4. 1,0076: corrigido (1,00758 recalculado).
5. Termo de fluxo separado: média por amostras 2,27/2,90/2,81 % na rodada completa de 4000 células (por amostra 1,72 a 3,39 %) e 3,64/3,56/3,56 % no controle f (3,44 a 3,78 %). Confere com o texto (2,3 a 2,9 %; 1,7 a 3,4 %; 3,6 %; 3,4 a 3,8 %).
6. S0 com dk = 8: 0,777/0,864/0,922 (1000 a 4000) contra 0,902/0,955/0,977 no controle f. Confere com 6.1 e 11.

Os seis estão resolvidos.

## 2. Referências e mapeamentos rededuzidos

- **RH do sal, local no tempo.** ∂t[φ(Y + A) + Sa] + ∂x[u(ψ_l Y + ψ_salt A)] = 0. Com fluxo nulo atrás e choque a v(t): T_b = T_a(t) − F_a(t)/v(t) no instante de passagem. A implementação de `rh_historia` (depósito final em x_dry(t_n) ± 0,25, v_n por diferença central, janela t ≥ 3 e 1 ≤ x_dry(t_n) ≤ x_dry,fim − 1) é a forma correta, e meu código, escrito sem consultar o dela, reproduz os números.
- **Decomposição.** À frente Sa_a = A_a = 0, logo T_a = φ_a S_l,a ω_a e (1 + δT) = (1 + δφ)(1 + δS_l)(1 + δω). O produto fecha a 0,01 ponto em todas as 40 rodadas (`recalc_r5.txt`, coluna entre parênteses).
- **Aditividade.** Interação = (a − f) − (g1 − f) − (g2 − f), em pontos percentuais de deriva de T_a. A definição é a usual de um planejamento fatorial 2×2 incompleto (falta só o "f" ser o canto sem nenhum dos dois efeitos, o que ele é: c_e = 0 e sigma_ai = 0).
- **Controles.** Params lidos dos json novos: g1 difere da rodada a da mesma malha só em `c_e = 0`; g2 só em `sigma_ai = 0`; `dt_max = 20/N`; `patches = []`. Cortes: g2 0 nas 8 rodadas; g1 3, 3, 4, 4 nas novas (2000 e 4000; S0, S1), total de g1 em 500 a 4000 células = 24, igual a `n_cuts_controles_g`.
- **Integridade.** Os npz/json antigos de `resultados/saltfines/` têm data de 2026-10-07; só os 8 novos são de 2026-10-09. Nenhum arquivo de `co2-injection/participants/fabio_martins/saltfines/` mudou depois de 2026-09-18 (`GUIA.md`, modificação anterior, não commitada, alheia a V10). A mudança do mtime de `co2-injection/.git` às 12:46:02 é do `git status --porcelain` que `vcomum._git_rev` executa ao gravar metricas.json; HEAD continua em 28ee03a (2026-09-18) e não houve commit.

## 3. Recálculo independente

x_dry recalculado do perfil coincide com o gravado em todas as 40 rodadas (diferença máxima 0). Janela: 7 amostras, exceto f_S1_N4000 (6), g1_S0 (8) e g2_S1 (6), em todas as malhas.

| Métrica | Relatado | Recalculado (r5) | Concorda |
|---|---|---|---|
| law_ratio primário 1000 (S0/S1/S1g) | 1,0161/1,0126/1,0128 | 1,01605/1,01262/1,01277 | sim |
| law_ratio primário 2000 | 1,0188/1,0161/1,0155 | 1,01876/1,01608/1,01554 | sim |
| law_ratio primário 4000 (registrado) | 1,0184/1,0156/1,0139 | 1,01843/1,01564/1,01394 | sim |
| LR(t) dk = 4, S0, 500 a 4000 | 1,0123/1,0048/1,0023/1,0011 | 1,01233/1,00481/1,00226/1,00107 | sim |
| LR(t) dk = 4, S1 | 1,0132/1,0053/1,0021/1,0012 | 1,01325/1,00534/1,00212/1,00116 | sim |
| LR(t) dk = 4, S1g | 1,0126/1,0051/1,0023/1,0011 | 1,01255/1,00509/1,00225/1,00113 | sim |
| LR(t) controle f, 4000 | 1,0015/1,0016/1,0016 | 1,00151/1,00159/1,00164 | sim |
| LR(t) g1, 1000/2000/4000 (S0; S1) | 0,9996 a 1,0004 | 0,99961/0,99975/0,99981; 1,00038/0,99989/0,99986 | sim |
| LR(t) g2, 1000/2000/4000 (S0; S1) | 1,0075/1,0040/1,0028; 1,0076/1,0039/1,0025 | 1,00747/1,00404/1,00282; 1,00758/1,00395/1,00247 | sim |
| Fração recuperada dk = 4, S0/S1/S1g (500 a 4000) | 0,74/0,85/0,91/0,95; 0,77/0,87/0,93/0,96; 0,77/0,87/0,93/0,96 | 0,736/0,846/0,909/0,950; 0,766/0,870/0,935/0,961; 0,771/0,870/0,929/0,960 | sim |
| Fração recuperada dk = 8, 4000 | 0,92/0,96/0,95 | 0,922/0,957/0,954 | sim |
| Controle f, 4000, dk = 4 / dk = 8 | 0,96/0,96/0,96; 0,98/0,98/0,97 | 0,960/0,957/0,956; 0,977/0,975/0,974 | sim |
| Deriva de T_a dk = 4, 4000 (a; f) | −2,77/−1,68/−1,81 %; −0,33/−0,21/−0,22 % | −2,77/−1,68/−1,81 %; −0,33/−0,21/−0,22 % | sim |
| Decomposição S0 4000, rodada completa (S_l, φ, ω) | −2,99; +1,12; −0,87 % | −2,99; +1,12; −0,87 % | sim |
| Decomposição g1 4000 S0; S1 (T_a, φ, S_l, ω) | −0,22, −4,92, −5,16, +10,65; −0,16, −5,30, −3,51, +9,26 % | idem | sim |
| Decomposição g2 4000 S0; S1 | −1,67, +1,59, −0,65, −2,57; −0,95, +1,57, −0,33, −2,15 % | idem | sim |
| Decomposição completa S1 4000 | −1,68, +0,80, −1,93, −0,53 % | idem | sim |
| Aditividade S0 500/1000/2000/4000 (interação, pp) | −1,51/−1,07/−1,37/−1,21 | −1,51/−1,07/−1,37/−1,21 | sim |
| Aditividade S1 | −0,41/−0,53/−0,67/−0,78 | −0,41/−0,53/−0,67/−0,78 | sim |
| Interação/(completa − f) | 82/49/63/50 %; 57/37/72/53 % | 82/49/63/50 %; 57/37/72/53 % | sim |
| g1 − f e g2 − f (faixas) | S0 +0,10 a +0,65 e −0,97 a −1,34; S1 +0,05 a +0,71 e −0,71 a −1,13 pp | idem | sim |
| Composição da rodada completa S0 (500 → 4000) | ω_a −3,1 → −0,9 %; φ_a +2,4 → +1,1 %; S_l,a −2,5 a −3,0 % | −3,13 → −0,87; +2,41 → +1,12; −2,55 a −2,99 % | sim |
| g1 ω_a (500 → 4000, S0); g2 T_a (S0) | +6,8 → +10,7 %; −2,8 → −1,7 % | +6,79 → +10,65 %; −2,80 → −1,67 % | sim |
| Excesso do estado final / deriva de Sa_prev, 4000 | +1,26/+0,48/+0,59 % e +1,27/+0,46/+0,57 % | +1,264/+0,477/+0,588 % e +1,274/+0,457/+0,572 % | sim |
| Idem, 2000 | 1,18/1,16; 0,44/0,43; 0,53/0,52 % | 1,176/1,165; 0,439/0,430; 0,527/0,522 % | sim |
| Excesso controle f, 4000 | +0,03/+0,00/+0,01 % | +0,035/+0,005/+0,013 % | sim |
| law_ratio_g1 primário (S0 500 a 4000; S1) | 0,99597/0,99719/0,99627/0,99661; 0,99682/0,99557/0,99841/0,99534 | idem | sim |
| law_ratio_g2 primário | 1,02703/1,02373/1,01635/1,01754; 1,02039/1,01752/1,01472/1,01849 | idem | sim |
| law_ratio_dk4 g1/g2, 4000 (S0; S1) | 0,9963; 0,9942 / 1,0088; 1,0057 | 0,99631; 0,99423 / 1,00875; 1,00574 | sim |
| erro_diluicao g1, 2000/4000 (S0; S1) | +0,218/+0,224; +0,208/+0,258 | +0,21804/+0,22351; +0,20764/+0,25820 | sim (ver 5.2) |
| erro_diluicao g2, 2000/4000 | −0,060; −0,061 | −0,06017/−0,06024; −0,06067/−0,06075 | sim |
| erro_diluicao 1000/2000 (S0; S1; S1g) | +0,0314/+0,0412; +0,0239/+0,0342; +0,0247/+0,0350 | +0,03144/+0,04122; +0,02394/+0,03424; +0,02467/+0,03496 | sim |
| erro_diluicao_fisico 1000/2000 | S0 −0,116/−0,106; S1 +0,022/+0,032; S1g −0,0019/+0,0084 | −0,11617/−0,10639; +0,02166/+0,03195; −0,00191/+0,00839 | sim |
| Resíduo H3, 1000 a 4000 | +0,0055 a +0,0061 | +0,00543 a +0,00615 | sim (arredondamento, 5.4) |
| Sa(0)/patamar r(2000)/r(500) − 1; 4000/2000 | +0,0208/+0,0242/+0,0236; +1,7 % | +0,0208/+0,0242/+0,0236; +1,75/+1,71/+1,73 % | sim |
| largura/l_cry S0; S1 | [0,498; 0,634]; [0,409; 0,465] | [0,498; 0,634]; [0,409; 0,465] | sim |
| salt_err máx. (sem g) / L = 100, N ≥ 400 | 1,15·10⁻¹¹ / 1,22·10⁻¹² | 1,1533·10⁻¹¹ (c_S1_tau0.05_div20) / 1,2222·10⁻¹² (a_S0_N500) | sim |
| salt_err controles g (todos; 8 novos) | 1,56·10⁻¹¹ (g1_S0_N500); 1,33·10⁻¹² (g2_S1_N4000) | 1,5633·10⁻¹¹; 1,3300·10⁻¹² | sim |
| n_cuts_controles_g | 24 | 24 | sim |
| Contagem do veredito | 272: 41/18/213 | 272: 41 True, 18 False, 213 None | sim |
| veredito.md × tabela do LEIAME 8 × json | diff vazio | 272 linhas idênticas md × LEIAME; nome, "Passou" e valor (4 algarismos) coincidem com o json linha a linha | sim |

As 40 linhas novas da r4 são todas registradas (`passou = None`), sem tolerância. Os valores das 232 linhas anteriores que recalculei (law_ratio, diluição, RH no instante de passagem, Sa(0), largura, salt_err) são os mesmos das auditorias r3 e r4; nenhuma aprovação ou reprovação mudou.

## 4. O item material da r4 (atribuição da deriva de T_a)

A r4 pediu cinco pontos. Situação:

1. *"Em 4000 células a queda de T_a está sobretudo em S_l,a; o mecanismo não foi isolado."* Escrito em 6.1 (em negrito), achado 1, seção 11, nota do json e relatório. Confere: S0 S_l,a −2,99 % de −2,77 % de T_a.
2. *"Nos controles de 1000 células a deriva é maior com só dissolução, mas em g2 ela passa por ω_a."* Escrito, e agora sustentado também em 4000 células com rodadas próprias: g2 S_l,a −0,65 % (S0) e −0,33 % (S1), perto do controle f (−0,33 %; −0,21 %), com ω_a −2,57 % e −2,15 %.
3. *"Efeitos não aditivos, interação de cerca de metade em S0."* Escrito com a tabela completa (500 a 4000 células); 50 % e 53 % em 4000 células, recalculados.
4. *"Composição de 1000 difere da de 4000."* Escrito (ω_a da rodada completa −3,1 → −0,9 %).
5. *Retirar "que muda quando φ muda"; "dominada pela dissolução" só para o inventário total.* A primeira frase só aparece entre aspas, em contexto de retirada (6.1, 12 r3, 12 r4). "Domina a dissolução" ficou restrito aos efeitos isolados dos controles sobre o controle f, agora em todas as malhas; com g1 e g2 em 2000 e 4000 células a restrição "só em 1000 células" pedida pela r4 deixa de ser necessária, porque |g2 − f| > |g1 − f| nas oito combinações (recalculado). A ligação com c_e e 1/γ foi retirada do desvio 23 e do "Achado novo" da r3.

Afirmações adicionais conferidas contra os dados:

- "Nenhum controle isolado reproduz a queda de S_l,a da rodada completa": correta (S0, 4000: f −0,33, g2 −0,65, completa −2,99, g1 −5,16 %; a completa fica entre g2 e g1 sem coincidir com nenhum).
- "A interação não se reduz com o refino de modo claro": correta (S0 −1,51/−1,07/−1,37/−1,21; S1 −0,41/−0,53/−0,67/−0,78 pp).
- A decomposição em fatores é multiplicativa e exata (seção 2); a leitura "sobretudo em S_l,a" é descritiva e o texto não lhe atribui causa.
- Nada foi ajustado para passar: as rodadas novas usam só as sobrescritas de g1 e g2 da r1, sem P1 nem P2; nenhuma tolerância foi criada; nenhum critério da matriz usa os controles g.

O item está resolvido.

## 5. Problemas menores

1. **Seção 11, quinto item:** "Controles g1 têm cortes de dt (2 a 3 por rodada)". Com as rodadas da r4 são 2 a 4 por rodada (24 no total), como a seção 3 já diz. Harmonizar.
2. **`erro_diluicao_g1_N4000` de S1 (+0,258, contra +0,208 em 2000) e o resíduo H3 correspondente (+0,022, de sinal oposto aos −0,011 a −0,016 dos outros g1) são artefato da escolha do estado primário.** Em g1_S1_N4000 a primeira célula com S_l > 0,6 é dk = 0, com S_l = 0,6004, ainda dentro da camada da frente seca (ω/ω0 = 1,230 contra 1,182 em dk = 1); em 2000 células o primário de S1 também é dk = 0, mas com S_l = 0,626. O LEIAME (6.2) registra +0,208 e +0,258 sem comentar o salto. As linhas são só registradas e o texto declara que a forma aproximada não foi reavaliada nessas malhas, de modo que nenhuma conclusão muda; convém uma frase dizendo que o salto de S1 em 4000 células vem da célula primária (instabilidade já declarada do estado primário entre malhas).
3. **Nota de `rh_hist_excesso_final_*` (gerada em `compara.py`, linha 991):** "a deriva de T_a sozinha, media dos depositos / T_a final − 1". A grandeza calculada (linha 454) é a média de T_a nos instantes de passagem sobre T_a final, como diz o LEIAME. Trocar "media dos depositos" por "media de T_a nos instantes de deposito".
4. **Faixa do resíduo H3:** o texto diz "+0,0055 a +0,0061", mas o mínimo é +0,00543 (S1, 1000 células; a própria tabela de 6.2 mostra +0,0054). Trocar por "+0,0054 a +0,0061". Herdado da r2; sem efeito.
5. **Item em aberto 2 do relatório** ("não recalculei a coincidência de 0,001 ponto"): esta auditoria a recalculou (seção 1, item 1; máximo 0,003 ponto em todas as rodadas, ≤ 0,0005 nas rodadas a de 2000 e 4000 células). O item pode ser fechado citando `auditoria_r5/recalc_r5.txt`.

## 6. Pontos confirmados

- O item material da r4 foi resolvido com rodadas novas e corretamente configuradas (8 controles g, só `c_e = 0` ou `sigma_ai = 0`, sem patches, 0 cortes em g2). Todas as métricas novas foram recalculadas com código próprio e coincidem.
- O item material da r3 continua resolvido: a RH com o termo de fluxo vale no instante de passagem, na rodada completa e no controle f nos três conjuntos (LR(t) 1,0011 a 1,0012 e fração recuperada 0,95 a 0,96 em 4000 células). O excesso do estado final é a deriva de Sa_prev, e o LEIAME diz corretamente que essa coincidência é quase identidade algébrica e que a evidência da lei é LR(t) ≈ 1,001.
- As conclusões de 6.1, 8, 9 (desvios 23 e 24), 10 e 11 não vão além dos dados: a deriva de T_a não é atribuída a c_e nem a 1/γ, o mecanismo da queda de S_l,a é declarado não isolado e a pergunta fica aberta ao autor. A decisão do autor sobre γ_diss foi registrada corretamente como sem efeito nos números de V10.
- veredito.json, veredito.md, a tabela do LEIAME e as métricas devolvidas concordam (272; 41/18/213). As classes das falhas (D, C, E, M [solver], none [H3], none de especificação) não mudaram e seguem coerentes com as justificativas.
- A figura 13 tem fundo branco, rótulos em inglês e valores iguais aos da tabela de 6.1.
- Pacote, bateria PHREEQC e resultados armazenados não foram alterados; não houve git add, commit ou push.
