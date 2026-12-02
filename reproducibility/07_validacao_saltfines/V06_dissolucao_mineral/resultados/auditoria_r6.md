# V06: auditoria adversarial, rodada 6 (pontos de contabilidade da r4, regra 2.7 e contagens)

Fiz esta auditoria de forma independente. Em `V06_dissolucao_mineral/` só criei este arquivo. Removi também um `__pycache__/roda_W.cpython-312.pyc` que a minha importação de `roda_W.py` tinha gerado. Meus scripts e saídas ficam fora do repositório, em `v06r6/` num diretório temporário não arquivado:

- `aud6.py`: lê os `sf_*_serie.csv/json` das 23 rodadas e recalcula o balanço |φM − γD + saída|/(γ·D_tot,max) a partir das colunas M_tot, D_tot e M_saida_acum, com o γ do `meta`. Lê também `n_cuts` e `patches` do `meta`, e os passos com dt reduzido a partir das diferenças de `t`.
- `aud6b.py`: compara linha a linha o `veredito.json` atual com a cópia anterior à rodada 5 (`v06r5/bak/`, de 13:01 a 13:03, isto é, o estado auditado na r5). Compara também `metricas_*.json` (dados e `meta`, sem o carimbo de data) e as figuras (md5). Por fim, refaz as contagens.
- `regen.py`: regenera o veredito e as figuras rodando `compara.py` sobre uma **cópia** da pasta, com `vcomum.pasta_teste` redirecionado para a cópia. Nada foi gravado em `resultados/`; conferi isso com `find -newer`.
- `diag_cuts.py`: diagnóstico do Newton nos 6 primeiros passos de DEF, A e W com N = 50. Usa `harness.newton_counter`, que só mede, e roda com tolerâncias e Params idênticos aos de `roda_saltfines.py`/`roda_W.py`, sem gravar nada. Foram no máximo 2 processos Firedrake ao mesmo tempo, com `OMP_NUM_THREADS=1`.
- Para a regra 2.7, li diretamente `V02_tracador/resultados/veredito.json`, `V03_damkohler/resultados/veredito.json` e os dois LEIAME.

**Veredito: `issues`.**

O que confere:

- O patch da rodada 5 é exatamente o declarado: só mudaram 8 campos `nota`, e os números, classes e contagens não mudaram.
- Os dois pontos de contabilidade da r4 continuam resolvidos: `W_rel_P_decomp_identidade` está registrada e `W_rel_RH_N*` tem classe E.
- As contagens são consistentes entre `veredito.json`, o LEIAME e o resultado devolvido.
- O veredito se regenera de forma idêntica a partir dos scripts atuais.
- A nova seção 1.1 cumpre o ponto material da r5. O estado do V02 e do V03, a consequência literal da regra 2.7 e a dependência da decisão do autor estão corretos.

Resta um ponto material novo, introduzido nesta rodada e corrigível só com texto. A ressalva 2 da seção 1.1 atribui os cortes de dt de DEF ao "caso (2) do V02" (frente de C entrando em meio com C = 0). Medi as iterações do Newton, e o mecanismo não é esse (seção 2).

## 1. Pontos anteriores

### 1.1 Pontos de contabilidade da r4

- **`W_rel_P_decomp_identidade` (r4, 2.1).** Continua com `passou = null`, sem referência nem tolerância, `grupo = mapeamento` e nota "exata por construção". O 13.4 a descreve como "linha **registrada**, não é teste". Mantido.
- **`W_rel_RH_N*` (r4, 2.2).** As três linhas reprovam com classe E e `grupo = especificacao`. A nota nova diz que a classe E vem do item 3 da decisão do autor, e não da definição literal da 2.6. Diz também que a matriz atribuiria a falha à classe M, e por que M não se aplica. Conferi a matriz: no V06, o critério diz "|rel_RH| ≤ 0,5 % (falha: erro no acoplamento D/M ou na porta g_rock; classe M)". A atribuição é correta, e a frase deixou de ser ambígua (ponto menor 1 da r5, resolvido). A divergência de convenção em relação ao V03 e ao V11 está declarada no 13.4, no 13.6 item 4, no Histórico e nos `open_issues`. Aceito.

### 1.2 Ponto material da r5 (regra 2.7): resolvido no essencial

A seção 1.1 existe e o ponteiro aparece na abertura e no início das seções 7, 10, 13.4 e 13.7. Conferi os fatos citados:

- **V02.** `veredito.json` tem 9 reprovações:
  - cinco de classe M: `balancos_a_Y` (1,419·10⁻¹¹), `balancos_a_C` (1,419·10⁻¹¹), `E_ref_a_C` (1,863·10⁻⁹), `n_cuts_a_C` (4) e `balancos_b` (2,514·10⁻¹²);
  - quatro de classe E, nas linhas `*_G_P_literal_1e-3`.

  O texto confere. O mecanismo citado (passos aceitos com 0 iterações por `snes_atol` = 10⁻¹¹, e jacobiano degenerado em C = 0) confere com o V02, seção 6.5 e Leitura da seção 8. O parágrafo sobre o encadeamento existe no LEIAME do V02, na seção 8, como "proposta do executor, a confirmar".
- **V03.** Há três reprovações D: 0,87881, 0,86390 e 0,89838. Confere.
- **V06.** A consequência literal (as comparações de frente não são interpretadas) e a condição "se o autor confirmar a proposta do V02, valem com as ressalvas" estão corretas. Também está correta a afirmação de que nenhum número nem nenhuma classe muda.

A ressalva 2 tem um erro de mecanismo (seção 2). As demais observações estão nos pontos menores.

### 1.3 Pontos menores da r5

1. Classe E de `W_rel_RH_N*`: resolvido (1.1 acima).
2. "Serrilhado, tratado como D": está nas notas de `W_form_rel_P_N*` e `W_PQ_vf_v_contra_RH_N50`, no 13.4 e no 13.6 5(iv). A frase de `W_PQ_vf_v_contra_RH_N50` só aparece quando |rel_q| > 0,5 %, isto é, só em N = 50, que reprova, como declarado. **Falta o resumo da 13.5** (ponto menor 1 abaixo).
3. Analítico de 1/γ: −1,6845 % no 13.4 e na nota. Confere com −1,684476 %.
4. Sete reprovações com `none`: registradas no Histórico, sem mudança. Aceito.

## 2. Ponto material desta rodada

### 2.1 A ressalva 2 da seção 1.1 atribui os cortes de DEF a um mecanismo que as medidas excluem

O texto diz: "Nas rodadas de dt fixo (Cr = 1, abaixo do limite de cerca de 1,5 que o V02 indica para o passo inicial) `n_cuts` = 0 [...]. A configuração DEF [...] tem cortes só nos passos iniciais, em que a frente entra em meio virgem (C = 0), que é o caso (2) do V02". O Histórico da rodada 5 repete a ideia.

Pelo V02 (seção 6.5 e linha 144 do LEIAME), o custo do caso (2) depende **só de Cr_l**: cerca de ln(10⁻⁹)/ln(Cr/(1 + Cr)) iterações, isto é, 29,9 com Cr = 1, 18,9 com 0,5, 12,9 com 0,25 e 9,4 com 0,125. O corte só aparece com Cr_l ≳ 1,5 a 2. No V06, porém:

- **A, W e DEF têm o mesmo Cr = 1 e a mesma frente de CO2 entrando em meio com C = 0** (estado inicial padrão do pacote, sem patch). Mesmo assim, só DEF corta.
- **DEF, N = 50, passo 1:** as tentativas com dt = 0,03, 0,015 e 0,0075 (Cr = 1; 0,5; 0,25) falham as três por atingir `snes_max_it` = 40. O total de iterações das 4 falhas é 160, ou seja, 40 em cada uma. A tentativa com dt = 0,00375 (Cr = 0,125) converge com 25 iterações. O mecanismo do V02 prevê 12,9 iterações com Cr = 0,25 e 9,4 com Cr = 0,125.
- **DEF, N = 50, passos 2 a 6** (Cr = 1, a frente de C já dentro do domínio): 30, 19, falha com 40 e depois 13 em dt/2, 25 e 19 iterações. O 4º corte (passo 4) acontece com Cr = 1.
- **A, N = 50:** 37, 5, 4, 4, 2 e 2 iterações, sem falha. **W, N = 50:** 38, 6, 12, 5, 11 e 11, sem falha.
- O DEF reproduz exatamente os cortes gravados: 3 no passo 1 (dt = 0,00375) e 1 no passo 4 (t = 0,07875, dt = 0,015).

W e DEF diferem só no c_e: 0,0011720 em W e 0,015 em DEF. γ, φ_max_ratio e eps_diss são os mesmos. Logo, os cortes de DEF vêm da fonte de dissolução de DEF, cerca de 13 vezes mais forte, e não da degenerescência do jacobiano em C = 0 que o V02 descreve. Esse mecanismo também está presente, mas não basta para explicar os cortes.

Há uma consequência menor. No passo 1 com Cr = 1, A e W gastam 37 e 38 iterações, contra 29 no V02. A margem até o corte é de 2 a 3 iterações, e não a margem de Cr 1 → 1,5 que o texto sugere.

Nenhum número, classe ou contagem depende disso. Os cortes de DEF continuam fora da janela [0,45; 1,35], o que confere: todos antes de t = 0,079. Mas a seção 1.1 é exatamente onde o V06 diz quais ressalvas do V02 se aplicam a ele, e a frase dá como coberto pelo V02 um fenômeno que o V02 não cobre.

**Correção exigida (só de texto):**

- Na ressalva 2 da seção 1.1 e no Histórico da rodada 5, retirar "que é o caso (2) do V02".
- Dizer que os cortes de DEF ocorrem com Cr ≤ 1. No passo 1, com N = 50, até com Cr = 0,25 a tentativa atinge `snes_max_it` = 40 (o V02 prevê cerca de 13 iterações). W, que tem o mesmo γ e o mesmo φ_max mas um c_e 13 vezes menor, não corta. Portanto os cortes são próprios de DEF e não estão explicados.
- Opcionalmente, registrar que, com Cr = 1, o passo inicial de A e W usa 37 a 38 das 40 iterações permitidas.

## 3. Pontos menores

1. **Resumo da 13.5:** a linha de `W_PQ_vf_v_contra_RH_N50` ainda diz só "classe D, procedimento do lado PHREEQC (serrilhado ...)". A nota, o 13.4 e o 13.6 já dizem "tratado como D, não convergente monotonamente com N". Convém alinhar o resumo.
2. **Item 3 da 1.1:** cita `W_PQ_vf_v_contra_RH_N50` como exemplo de rótulo D a ler "à luz das ordens pré-assintóticas do V03". Essa linha é do lado PHREEQC (serrilhado de amostragem), e as ordens do V03 são do L_fit do saltfines. O exemplo não se aplica. Há ainda uma contradição: o 13.4 diz que ao adendo se aplicam só os itens 1 e 2 da 1.1, mas a 1.1 cita uma linha do adendo no item 3. Basta retirar o exemplo, ou dizer que o rótulo D dessa linha já é convencional pelo serrilhado.
3. **Item 1 da 1.1:** a ressalva (1) do V02 inclui também o piso de cauda do C, de cerca de 2·10⁻⁹, e a ressalva (3) (elevar `snes_rtol` só resolve com `snes_max_it` elevado). O V06 cita só o piso de 10⁻¹¹. O efeito é desprezível diante das diferenças de 10⁻⁶ que o texto interpreta, mas a lista de ressalvas do V02 fica incompleta.
4. **Alcance do ponteiro da regra 2.7:** os resumos das seções 8 e 13.5 também atribuem classes (C, D, E) a comparações de frente, o que pela letra da 2.7 também é interpretação. A 1.1 diz que "nenhuma classe muda", e isso é correto como registro. Mas o ponteiro de leitura condicionada só aparece em 7, 10, 13.4 e 13.7. Sugiro estendê-lo às linhas "Resumo" de 8 e 13.5.
5. **"5,7·10⁻¹³ (A, DEF)" no resultado devolvido e no Histórico:** o máximo de `balanco_phiM_menos_gammaD` é o de DEF, N = 400 (5,741·10⁻¹³). Nas rodadas A o máximo é 9,9·10⁻¹⁴ (A_lin25, N = 200). O LEIAME 1.1 ("no máximo 5,7·10⁻¹³ nas rodadas A e DEF") está correto como máximo do conjunto. A forma "de 6,2·10⁻¹⁴ (W, ...) a 5,7·10⁻¹³ (A, DEF)" sugere que A chega a 5,7·10⁻¹³.

## 4. Conferência do patch e das contagens

| Item | Reportado | Recomputado | Confere |
|---|---|---|---|
| diff do `veredito.json` contra a r5 | 8 notas em 8 linhas | 136 = 136 métricas, mesma ordem; só `nota` muda, em `W_PQ_vf_v_contra_RH_N50`, `W_rel_RH_N50/100/200`, `W_rel_P_decomp_C_phi_1_sobre_gamma` e `W_form_rel_P_N50/100/200` | sim |
| diff do `compara_W.py` | 4 notas | 4 linhas mudadas (241, 250, 376, 404), só em f-strings de nota; `compara.py` idêntico | sim |
| regeneração | `compara.py`, sobre resultados armazenados | regenerado numa cópia: `veredito.json` idêntico, exceto `data`; figuras 1 a 11 idênticas (md5) | sim |
| `metricas_*.json` | dados idênticos | 4 arquivos: dados e `meta` iguais, exceto a data | sim |
| figuras 1 a 11 | idênticas byte a byte | md5 iguais aos de `bak/` | sim |
| veredito total | 136: 76 / 26 / 34 | 136: 76 / 26 / 34; sem duplicatas | sim |
| linhas W | 57: 28 / 11 / 18 | 57: 28 / 11 / 18; linhas não W, 79: 48 / 15 / 16 (= resumo da seção 8) | sim |
| classes das reprovações | — | C 11, none 7, D 5, E 3 | sim |
| reprovações W | 11 | `W_rel_RH_N*` (E, 3), `W_rel_P_N*` (C, 3), `W_posicao_frente_*` (C, 3), `W_mineral_dissolvido_*` (C), `W_PQ_vf_v_contra_RH_N50` (D) | sim |
| reprovações com `none` | 7 | `lin_ratio_sf_literal_N50/100/200` e `rel_RH_DEF_N100…N800` | sim |
| tabela do LEIAME | 136 linhas, cada uma uma vez | 136 de 136 linhas de `tabela_veredito_md('V06')` aparecem exatamente uma vez | sim |
| contagens no texto | 76/26/34; W 28/11/18 | abertura do Histórico r5, resumo da 13.5, Histórico r4; o 77/26/33 só aparece na narrativa histórica da rodada 3 | sim |

## 5. Métricas recomputadas

| Métrica | Reportado | Recomputado | Confere |
|---|---|---|---|
| V02: reprovações M | 5: 1,4·10⁻¹¹; 1,4·10⁻¹¹; 1,9·10⁻⁹; 4; 2,5·10⁻¹² | 1,419·10⁻¹¹; 1,419·10⁻¹¹; 1,863·10⁻⁹; 4; 2,514·10⁻¹² | sim |
| V02: reprovações E (G_P literal) | 4 | 4 (`deriva_b_C`, `deriva_b_Sl`, `var_ratio_b_P`, `E_ref_b_P`) | sim |
| V03: reprovações D | 0,879; 0,864; 0,898 | 0,87881; 0,86390; 0,89838 | sim |
| balanço φM − γD, A + DEF | 5,7·10⁻¹³ | 5,741·10⁻¹³ (DEF N = 400); A ≤ 9,87·10⁻¹⁴; recomputado das colunas igual à coluna gravada | sim (ponto menor 5) |
| balanço φM − γD, W/G1/W_eps2/W_cabs | 6,2·10⁻¹⁴ | 6,177·10⁻¹⁴ (W N = 200) | sim |
| n_cuts em A, A_eps2, A_dCa, A_vb0, A_vb0open, A_lin25, W, W_eps2, W_cabs, G1 | 0 | 0 em todas; `patches = []`; Cr = 1 | sim |
| cortes em DEF, N = 50…800 | 4, 2, 2, 1, 0 | 4, 2, 2, 1, 0; passos reduzidos: N = 50, passos 1 (dt 0,00375) e 4 (t 0,07875, dt 0,015); N = 100, 200, 400, só o passo 1; todos com t ≤ 0,079 | sim |
| mecanismo dos cortes de DEF | "caso (2) do V02" | falha com 40 iterações em Cr = 1, 0,5 e 0,25 no passo 1 e em Cr = 1 no passo 4; A e W não cortam (37 e 38 iterações no passo 1) | **não (2.1)** |
| analítico de 1/γ | −1,6845 % | −1,684476 % (r5; inalterado) | sim |
| W/G1 − 1 por malha | −1,687 / −1,685 / −1,684 % | nas notas regeneradas: −1,687 / −1,685 / −1,684 % | sim |
