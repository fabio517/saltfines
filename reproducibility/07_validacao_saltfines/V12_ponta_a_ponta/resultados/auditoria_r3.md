# V12: auditoria adversarial, rodada 3

Data: 2026-10-09. Objeto: `V12_ponta_a_ponta/` na revisão r3 (aplicação de `00_mapas/DECISAO_AUTOR_gamma_diss.md`): `roda_saltfines.py`, `roda_tudo.sh`, `compara.py`, `LEIAME.tpl`/`LEIAME.md`, `resultados/` (veredito.json, metricas.json, tabelas, CSV, 52 rodadas em `resultados/saltfines/`) e figuras 1, 7, 8, 10 e 11. Auditorias anteriores: `resultados/auditoria_r1.md` e `resultados/auditoria_r2.md`.

Foco desta rodada: S3 com a leitura do autor (γ_diss = 0,042, c_e físico), protocolo idêntico ao dos demais conjuntos, renomeação S3 → S3A, atribuição recalculada e banda de incerteza.

Método: scripts próprios em `resultados/auditoria_r3_scripts/`, que não importam `compara.py` nem os scripts da r1 e da r2:

- `c1.py`: recálculo, a partir dos `.json`/`.npz`, do skin_k e do k_glob offline (pesos de Hawkins integrados exatamente por célula, k_glob = L/Σ(dx/κ)), de ∫D, ∫Sf, da parcela de sal, da atribuição em 800, 1000 e 2000 células, das bandas centradas em S2 e em S3, do estado da rocha em x ≈ 5, da chegada do CO2 (primeiro passo com fluxo > 10⁻⁶ em x = L, em t_n − dt/2), da série de malha de S3 (com e sem o termo de sal) e de balanços e cortes nas 52 rodadas;
- `c2.py`: comparação linha a linha de `veredito.json` com a cópia da r2 (`tmp/resultados_r2/veredito.json`, de 2026-10-08 00:18) e do `B_S3A.json` com a cópia do `B_S3.json` original (`tmp/B_S3_antigo.json.bak`, de 2026-10-07 23:33, mesma data do `.npz`). As duas cópias estão num diretório temporário, não arquivado;
- `c3.py`: sobrescritas das 10 rodadas S3/S3A contra `V01_ancoras/resultados/conjuntos.json` e `V07_celula0D/resultados/phreeqc_derivados.json`, e porta de dissolução g_rock em PVI 0,35.

Nenhuma rodada nova do Firedrake foi necessária. Os dados brutos bastaram para todas as verificações.

**Veredito: confirmado.** Todas as métricas novas ou alteradas foram recalculadas e conferem, em geral até o último algarismo publicado. A decisão do autor foi aplicada corretamente: os parâmetros vêm de V01, o protocolo é o mesmo dos outros conjuntos, a renomeação não altera o conteúdo e os 29 critérios ficam inalterados. As conclusões da r3 decorrem da evidência. Ficam questões menores (seção 5). Entre elas estão seis itens menores da r2 que a r3 não tratou nem respondeu, e três deles deixam no LEIAME frases que a evidência da r2 contradiz (5.1). Nenhum desses itens muda um critério ou uma conclusão da r3, mas devem ser corrigidos.

## 1. Questões anteriores

| Origem | Item | Situação na r3 |
|---|---|---|
| r1 M1 | skin a x_dry igual e c_w | resolvido na r2 (confirmado na auditoria r2); texto inalterado na r3 |
| r1 M2 | critério do inventário | resolvido na r2; inalterado |
| r2 menor 1 | cabeçalho "sem rodadas novas" | **resolvido** (linha 3: "só pós-processamento e 3 rodadas de banda") |
| r2 menor 2 | so_cg2 em 800 células atribuído à malha | **não tratado**: §6.2 ainda diz "depende da malha (c_RH da amostra −5,5 %...)". A r2 mostrou que, com a regra dk4, o desvio é +0,08 % na mesma malha |
| r2 menor 3 | causa do piso de salt_err "exige editar o pacote" | **não tratado**: §6.7, §7 e achado 7 ainda dizem "não demonstrada... exige editar o pacote". A r2 (`r_tol.py`) demonstrou a causa trocando a tolerância em memória |
| r2 menor 4 | rótulo do "restante" (finos, dissolução, porosidade) | **não tratado** (§4, §6.4, legenda da tabela F, achado 4) |
| r2 menor 5 | "só S1 é mais grossa" na interpolação | **não tratado** (§4, §10) |
| r2 menor 6 | banda longa em PVI 1 e 2 dominada pela quantização da primeira célula | **não tratado** (§6.5, tabela H) |
| r2 menor 7 | achado 3 sem a ressalva da compensação | **não tratado** (achado 3 ainda diz "o depósito é o teto fechado" e "0,9 % do D3" sem ressalva) |
| r2 menor 8 | logs perdidos | só observação; registrado em §3 |

As questões materiais anteriores (M1 e M2 da r1) estão resolvidas, e a r2 não teve questões materiais. Os itens menores 2 a 7 da r2 não aparecem no histórico da r3 nem foram respondidos.

## 2. Aplicação da decisão do autor (rederivada)

- **Parâmetros.** As 10 rodadas S3/S3A têm exatamente as sobrescritas esperadas (`c3.py`): S3 = S2 + c_e 0,0011719917970174425, γ_diss 0,042; S3A = idem com γ_diss 1; S3cemin/S3cemax com c_e = `banda_c_e` min/max de V01 (0,0011632; 0,0015548); S3g com c_g 0,048649; S3cwlo = 0,94 × 0,00137465968673492 (c_w,ef de V07); S3cwhi = 1,06 × c_w,aq. Malhas e dt_max: 800/0,02 (B), 500/0,04, 1000/0,02 e 2000/0,01 (A, dt_max = 20/N), como em S0, S1 e S1g.
- **Protocolo idêntico.** `B_S3` usa as mesmas 22 amostras (0,02k até 0,34, 0,35, 0,36 a 0,42) e dá 633 passos, como `B_S2` e `B_S3A`. `A_S3_N*` usa as amostras 0,02k até 0,30, como as demais séries A. Nenhum P1/P2; a instrumentação de `m.step` é a mesma das outras rodadas.
- **Renomeação.** `B_S3A.npz` mantém a data de 2026-10-07 23:33. O `B_S3A.json` difere da cópia original só nos campos `tag`, `conjunto` e `renomeado_de` (`c2.py`). As linhas do veredito renomeadas (observáveis de S3A, quatro linhas de fator de sal de so_ceA e os observáveis de so_ceA) têm os mesmos valores e referências da r2.
- **so_ce não refeito.** O c_e de `B_so_ce.json` é 0,0011719917970174425 com γ_diss 0,042, idêntico ao da S3 redefinida. A justificativa está correta.
- **Mecanismo do fator 1/γ (código do pacote, `kinetics.py:115-136`).** drive = φ(c_eq·S_l − M)/(ε_diss·γ), solute_source = γ·r_d, D acumula r_d. Logo a fonte de M não depende de γ, e r_d (o poro criado) escala com 1/γ. Em S3 e S3A a porta g_rock vale 1 em todas as células em PVI 0,35 (φ máx. 0,2998 e 0,2982 < φ0; `c3.py`). Por isso ∫D(S3)/∫D(S3A) = 1/γ, a menos da realimentação de φ no drive: 23,94 contra 23,81 (+0,55 %). O acordo é uma identidade da implementação e não testa a hipótese de Wang et al. A classe E está correta (questão menor 5.2).
- **S3A e φ_max_ratio.** A decisão define a leitura A com φ_max_ratio = 1 + n_vol, e S3A foi rodada com 1,05. Como g_rock = 1 em todo o domínio de S3A em PVI 0,35, a escolha não muda nenhum número desta rodada. O LEIAME, porém, não a declara (questão menor 5.3).

## 3. Métricas recalculadas

| Métrica | Reportado | Recalculado (`c1.py`) | Concorda |
|---|---|---|---|
| skin_k / skin_ap / k_glob / κ_mín S3, PVI 0,35, 800 | 25,956 / 4,760 / 0,1504 / 0,1169 | 25,95569 (offline 25,95569) / 4,7602 / 0,150438 (offline idem) / 0,1169 | sim |
| idem S3A | 26,667 / 4,805 / 0,1476 / 0,1140 | 26,66681 / 4,8046 / 0,147596 / 0,1140 | sim |
| idem S2 (referência) | 21,069 / 4,196 / 0,1755 / 0,1421 | 21,06876 / 4,1960 / 0,175510 / 0,1421 | sim |
| x_dry S2, S3, S3A (S_l = 0,30) | 0,085; 0,095; 0,096 | 0,08544; 0,09489; 0,09624 | sim |
| parcela de sal S3 | 0 (−7,1e-15) | −7,1e-15 | sim |
| ∫D S2 / S3 / S3A; ∫Sf S3 | 2,126 / 0,2224 / 0,009291; 1,00 | 2,1263 / 0,22244 / 0,0092914; 1,000 | sim |
| fator ∫D(S3)/∫D(S3A) | 23,94 (1/γ 23,81; +0,55 %) | 23,9407 (+0,551 %) | sim |
| ln(S3/S3A) skin_k; k_glob S3/S3A − 1 | −0,027; +1,9 % | −0,0270; +1,93 % | sim |
| ln(S3/S2) skin_k, skin_ap, k_glob | +0,2086; +0,1262; −0,1541 | +0,2086; +0,1262; −0,1541 | sim |
| ln(so_ce/S0) skin_k, skin_ap, k_glob | +0,2258; +0,1505; −0,2394 | idem | sim |
| parcela de c_e sobre S2 contra sobre S0 | 8 % menor (skin_k), 36 % (k_glob) | 7,6 %; 35,6 % | sim |
| atribuição S3 800 (total; cs; cg; cw; ce; interação) | −1,490; −0,4535; +0,0436; −1,713; +0,2258; +0,4073 | −1,4901; −0,4535; +0,0436; −1,7132; +0,2258; +0,4073 | sim |
| atribuição S3 800 skin_ap / k_glob (interação) | +0,2025 / −0,1019 | +0,2025 / −0,1019 | sim |
| atribuição S2 800 (interação skin_k, skin_ap, k_glob) | +0,4244; +0,2269; −0,1871 | idem | sim |
| atribuição S3A 800 (total; ce; interação) | −1,463; +0,2458; +0,4143 | −1,4631; +0,2458; +0,4143 | sim |
| atribuição S3 1000 (PVI 0,30): total; ce; interação | −1,421; +0,2152; +0,4325 | −1,4206; +0,2152; +0,4325 | sim |
| atribuição S3 2000 (PVI 0,30): total; ce; interação | −1,373; +0,2161; +0,3883 | −1,3731; +0,2161; +0,3883 | sim |
| banda S3 skin_k: meia (cg; cw; ce); faixa | 0,01436 (0,000782; 0,004322; 0,009253); 25,72–26,00 | 0,014357 (0,000782; 0,004322; 0,009253); 25,7166–25,9973 | sim |
| banda S3 k_glob | 0,007329 (0,000428; 0,000397; 0,006504); 0,15037–0,15142 | idem | sim |
| banda S3 skin_ap | 0,007161 (0,001435; 0,002493; 0,003233); 4,745–4,767 | idem (4,74486–4,76706) | sim |
| fração de c_e na meia largura (skin_k; k_glob) | 64 %; 89 % | 64,4 %; 88,7 % | sim |
| banda S3/banda S2 (skin_k; k_glob) | 3,2; 5,2 | 3,223; 5,153 | sim |
| \|ln(S3/S2)\| / banda S2 (skin_k; k_glob; skin_ap) | 47; 108; 6,0 | 46,8; 108,4; 6,0 | sim |
| declarado × calibrado com S3 (\|ln S0/S3\|; vezes): skin_k, k_glob, skin_ap | 1,490 (104×); 0,242 (33×); 0,833 (116×) | 1,4901 (103,8×); 0,2417 (33,0×); 0,8328 (116,3×) | sim |
| banda S2 (sem mudança): skin_k, k_glob, skin_ap | 0,004454 (381×); 0,001422 (278×); 0,02114 (45×) | 0,004454 (381,4×); 0,001422 (278,3×); 0,021141 (45,4×) | sim |
| estado em x ≈ 5 (x = 4,9375), S3: D, Sf, φ, κ | 0,002834; 0,01292; 0,2899; 0,1176 | 0,0028337; 0,0129212; 0,289912; 0,117554 | sim |
| φ em x ≈ 5, S2 | 0,3119 | 0,311943 | sim |
| série de malha S3, skin_k PVI 0,30 (500/1000/2000) | 25,337; 25,400; 26,162 | 25,3369; 25,3999; 26,1615 | sim |
| ordem de Richardson do skin_k de S3 | −3,6 | −3,597 | sim |
| skin sem sal S3 (500/1000/2000); ordem; limite | 25,337; 25,400; 25,449; 0,363; 25,62 | 25,3369; 25,3999; 25,4488; 0,3629; 25,6199 | sim |
| termo de sal em 2000 células; Sa da 1.ª célula; x_dry0 | 0,71; 0,0125; 0,05 (0 em 500 e 1000) | 0,7127; 0,012488; 0,05 (0,0 e 0,0) | sim |
| k_glob S3 500/1000/2000 | 0,1542; 0,1539; 0,1535 | 0,15421; 0,15385; 0,15348 | sim |
| skin(S3)/skin(S0), 500/1000/2000 | 0,235; 0,242; 0,253 | 0,2352; 0,2416; 0,2533 | sim |
| chegada do CO2: S3; S3A; S3g; S3cwlo; S3cwhi; S3cemin; S3cemax | 0,245; 0,2443; 0,2637; 0,2443; 0,245; 0,245; 0,245 | 0,24500; 0,24433; 0,26367; 0,24433; 0,24500; 0,24500; 0,24500 | sim |
| chegada do CO2 S2; S0; S1g (sem mudança) | 0,2463; 0,3703; 0,2697 | 0,24633; 0,37033; 0,26967 | sim |
| salt_err e fines_err máx. das rodadas S3/S3A | ≤ 7,3e-13; ≤ 1,9e-13 | 7,27e-13 (A_S3_N500); 1,88e-13 (B_S3cwhi) | sim |
| salt_err_max_todas; fines_err_max_todas | 2,106e-12; 1,021e-12 | 2,1059e-12 (A_so_cs_N2000); 1,0212e-12 (B_so_ceA) | sim |
| rodadas acima de 1e-12 | 3 (salt) + 1 (fines) de 52 | A_S0_N500, A_so_cs_N2000, L_S0_N400 (salt); B_so_ceA (fines); 52 rodadas | sim |
| n_cuts_total | 12 em 8 rodadas | 12 em 8 (novos: A_S3_N1000 1, A_S3_N2000 1); len(p_t) = n_steps em todas as S3 | sim |
| CPU total; rodada mais longa | 150 min; 7,2 min | 150,3 min; 7,22 min | sim |
| veredito: linhas, passam, falham, registradas | 254; 27; 2; 225 | 254; 27; 2; 225 (tabela do LEIAME: 254 linhas, 27 "sim", 2 "não") | sim |
| critérios inalterados contra a r2 | idênticos; só mudam chegada de B_S3 e n_cuts_total | `c2.py`: os 29 critérios têm valor, referência, passou e classe idênticos; as únicas linhas registradas com valor alterado são `chegada_CO2_pvi` B_S3 (0,24433 → 0,24500) e `n_cuts_total` (10 → 12); 6 linhas só renomeadas, 41 novas (todas registradas; classe E em 1, classe C em 3) | sim |

## 4. Verificação das conclusões

- **"Dry zone not formed; sem termo de sal" (S2 e S3, 800, PVI 0,35).** Confirmado: x_dry < 0,125 e parcela de sal nula. A estimativa de cerca de 3 % para o termo omitido vem de 2000 células em PVI 0,30 (0,71/25,45). Em PVI 0,35 a zona seca é um pouco maior (0,095 contra 0,083), então o valor é uma ordem de grandeza e não um limite (questão menor 5.6).
- **"S3 e S3A diferem só 2,7 % apesar de ∫D 23,9×".** Confirmado. O mecanismo declarado (D de S3 pequeno frente a Sf, φ < φ0) confere com os perfis e com a figura 11. A causa adicional, não citada, é que S2 tem a dissolução limitada pela porta g_rock (φ_max = 1,05·φ0; g_rock < 1 em todas as células, mínimo 0,105), e S3 e S3A não têm (g_rock = 1). Isso também explica por que a parcela de c_e sobre S2 é menor que sobre S0 (efeitos não aditivos). Ver questão menor 5.4.
- **"c_e domina a banda de S3".** Confirmado, com a ressalva de que a banda_c_e de V01 é assimétrica (−0,75 %, +32,7 %): a parcela de c_e vem quase só de S3cemax.
- **Classe C de S0 mantida com S3.** Confirmado (104×, 33× e 116×).
- **Classe D da série de malha de S3.** Confirmado: o salto de 1000 para 2000 células é o termo de sal da célula que seca só com 2000. Sem esse termo a série é monótona, com ordem 0,363.
- **Chegada do CO2 depende só de c_g.** Confirmado (0,244 a 0,245 para c_w e c_e, 0,264 para c_g).
- **Nada ajustado para passar.** As rodadas novas só acrescentam linhas registradas, os critérios não mudaram, e a definição da banda de S3 é a mesma de S2 com a parcela de c_e (máximo entre os extremos de V01) acrescentada antes de ver os resultados (`roda_saltfines.py`, `CE_BANDA`).
- **Figuras.** As 11 figuras têm fundo branco (pixel (2,2) = 255, 255, 255), 200 dpi e rótulos em inglês. As figuras 10 e 11 conferem com as tabelas I e A e com os perfis.

## 5. Questões menores

1. **Itens menores 2 a 7 da r2 não tratados nem respondidos** (seção 1). Três deles deixam no LEIAME afirmações que a evidência contradiz: (a) §6.7, §7 e achado 7, "não demonstrada... exige editar o pacote", quando `auditoria_r2_scripts/r_tol.py` demonstrou a causa sem editar o pacote; (b) §6.2, "so_cg2 em 800 células depende da malha", quando a dependência é da regra do estado à frente (+0,08 % com dk4 na mesma malha); (c) achado 3, título "o depósito é o teto fechado" e "0,9 % do D3" sem a ressalva de compensação que a §6.3 já faz. Corrigir ou responder cada item no histórico de revisão.
2. **O fator 1/γ é identidade do código, não medida independente.** Com drive ∝ 1/γ e solute_source = γ·r_d (`kinetics.py:116,133`), e com g_rock = 1, ∫D(S3)/∫D(S3A) = 1/γ por construção. Os +0,55 % são a realimentação de φ. A §6.5, o achado 8, o histórico ("medido no modelo") e a linha `fator_desagregacao_intD_S3_sobre_S3A` devem dizer que é uma checagem de consistência da implementação da hipótese, e não evidência dela. A classe E está correta.
3. **φ_max_ratio de S3A.** A decisão (item 2) define a leitura A com φ_max_ratio = 1 + n_vol, e S3A foi rodada com 1,05. A escolha é irrelevante em PVI 0,35, porque g_rock = 1 em todas as células de S3A (`c3.py`). Mesmo assim, o LEIAME (§3 e §2) deve declarar isso e atenuar "correspondência com a coluna C2", que exigiria o φ_max da decisão e o inventário n_vol.
4. **Mecanismo da não aditividade.** Em S2 a dissolução está estrangulada pela porta g_rock (φ chega a 0,3134 contra φ_max = 0,315; g_rock entre 0,105 e 1, abaixo de 1 em todas as células), e em S3 não. Convém citar em §6.5 e no achado 8 como parte da explicação de por que a parcela de c_e sobre S2 (0,209) é menor que sobre S0 (0,226), e de por que k_glob cai 36 % menos.
5. **§10 desatualizada.** "A interação foi medida só em 800 células" contradiz a r3, que mede a interação de S3 em 1000 e 2000 células (tabela I).
6. **Termo de sal omitido em PVI 0,35.** "Cerca de 3 %" é extrapolado de PVI 0,30 e 2000 células. Escrever "estimativa de ordem de grandeza (PVI 0,30, 2000 células)" em §6.5, achado 10 e §10.
7. **Tabela C.** A ordem do k_glob de S3 (−0,028) e o "limite de Richardson" de 0,1729 não têm sentido, porque as diferenças entre malhas quase não mudam. O mesmo vale para o k_glob de S1 (−2,8). Imprimir "n/a" quando p ≤ 0 ou não é finito, como o texto já faz para o skin_k.
8. **Cosmético.** A legenda da figura 10 cobre a barra de S3A. A parcela de sal de S3 na tabela A aparece como −7,105e-15 (imprimir 0). `compara.py` usa a própria `tabela_veredito`, e não `vcomum.tabela_veredito_md`, que existe (`comum/vcomum.py:473`). A consistência foi conferida (254 linhas, 27/2/225), então isso fica só como observação de padronização.
9. **Rastreabilidade da renomeação.** A prova de que só `tag`, `conjunto` e `renomeado_de` mudaram depende de uma cópia num diretório temporário não arquivado (`B_S3_antigo.json.bak`), que é temporária. Convém guardar uma soma de verificação do `.npz` e um diff do `.json` no histórico.

## 6. Itens sem problema

- Decisão do autor aplicada como escrita: S3 = S2 + c_e físico com γ = 0,042, sem experimental; S3A e so_ceA rotuladas como sensibilidade em `rodadas.csv`, tabelas, veredito e figuras.
- Protocolo de S3 idêntico ao dos demais conjuntos; parâmetros iguais aos de V01 e V07 até o último bit.
- Os 27 critérios aprovados e os 2 reprovados (salt_err e fines_err, M [solver]) não mudaram em valor nem em classe.
- Todos os números novos do LEIAME (§3, §6.2, §6.5, §6.6, §6.7, §7, §9 achados 8 a 11, tabelas A, C, I e J) conferem com o recálculo independente.
- Os desvios 15 (rodadas além do pedido) e as open issues estão declarados honestamente: não há rodada longa de S3; a banda com a zona seca formada continua só em S2; a causa da queda da parcela de c_g no skin_ap não foi investigada; a frente C2 fica em V06.

## 7. Arquivos da auditoria

- `resultados/auditoria_r3_scripts/c1.py`: observáveis offline e do pacote, atribuição, bandas, estado da rocha, chegada do CO2, série de malha de S3, balanços e cortes.
- `c2.py`: veredito r3 contra a r2, linhas renomeadas e `B_S3A.json` contra o `B_S3.json` original (argumentos: caminhos das cópias num diretório temporário).
- `c3.py`: sobrescritas das rodadas S3/S3A contra V01 e V07, e porta g_rock em PVI 0,35 (S2, S3, S3A).
