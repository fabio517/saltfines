# V06: auditoria adversarial, rodada 5 (pontos de rotulagem e contagem da r4)

Fiz esta auditoria de forma independente. Em `V06_dissolucao_mineral/` só criei este arquivo. Não rodei o saltfines nem o PHREEQC: a rodada 4 não mudou entradas nem rodadas, e as rerodadas da r4 já mostraram que os resultados gravados se reproduzem até o último dígito. Meus scripts ficam fora do repositório, em `v06r5/` num diretório temporário não arquivado:

- `aud5.py` lê diretamente:
  - os `sf_{W,G1}_N*_serie.csv`, com o ajuste próprio de x_f(t) na janela [1,5 − 10⁻⁹; 3,3 + 10⁻⁹];
  - os `.sel` brutos de `saida_phreeqc/` (`v06_W_N*_a0` e `v06_W_N*_form_a0`);
  - `manifesto_pqi_W.json` e o V01.
- A RH_corr é resolvida por brentq a partir da minha própria dedução dos saltos de φM − γD e de φC.
- O script não importa `compara.py`, `compara_W.py` nem `vcomum`. Usei `vcomum` só para conferir a tabela do LEIAME.

Para conferir o patch, comparei com as cópias anteriores à rodada 4, de 12:21, guardadas pelo executor num diretório temporário (`bak/`). São estas:

- `compara_W.py`, `compara.py` e `veredito.json`;
- `metricas_*.json`;
- as figuras.

**Veredito: `issues`.** Os dois pontos materiais da r4 foram resolvidos exatamente como documentado. Nenhum número medido mudou e as contagens estão consistentes entre `veredito.json`, o LEIAME e o resultado devolvido. Resta um ponto material que já existia antes e que nenhuma rodada anterior levantou: o LEIAME do V06 não menciona a regra 2.7 da matriz, embora o V02 tenha reprovações (seção 2). É uma correção só de texto e não muda nenhum número nem nenhuma classe.

## 1. Pontos materiais da rodada 4

### 1.1 `W_rel_P_decomp_identidade` (r4, 2.1): resolvido

O diff de `compara_W.py` contra a cópia de 12:21 mostra só o que foi declarado:

- a linha passa a `passou = None`, `referencia`/`tolerancia = None` e `grupo = "mapeamento"`, com o critério "registrado (contabilidade multiplicativa, exata por construção ...)";
- a nota diz que é a decomposição multiplicativa exata por construção e cita as três checagens não triviais;
- as chaves de `metricas_W.json` foram renomeadas.

Recomputei a decomposição com os fatores (RH_sf/RH_PQ)(v_G1/RH)(v_W/v_G1)(RH_PQ/v_PQ). Ela telescopa: o resíduo é de −1,1·10⁻¹⁶ a −2,2·10⁻¹⁶ com o n do manifesto. O valor gravado, 1,4·10⁻¹³, é arredondamento entre o n do `meta` e o n_cal do manifesto, e o próprio texto o descreve assim.

`metricas_W.json` novo, depois de desfazer as três renomeações e tirar o carimbo de data, é **idêntico** ao anterior nos dados. A única diferença está em `meta`: o caminho do script e a versão do matplotlib.

O LEIAME (13.4, resumo da 13.5, Histórico da rodada 4) não usa mais "identidade fechada". A frase "reproduz rel_RH de W" agora diz "exato por construção" na nota de `W_rel_P_decomp_C_phi_1_sobre_gamma` e no 13.4.

### 1.2 `W_rel_RH_N*` com classe `none` (r4, 2.2): resolvido

A classe agora é `"none" if ok_rh else "E"`. Como as três linhas reprovam, todas ficam E, com o grupo `especificacao` e a nota sobre RH_corr mantidos. O que sustenta a atribuição foi recomputado:

- rel_RH = −1,7581 / −1,7581 / −1,7582 %;
- G1 contra a RH nominal: −0,0721 / −0,0742 / −0,0753 %, abaixo de 0,5 %, de modo que a linha passaria sem 1/γ;
- W/G1 − 1 = −1,6872 / −1,6851 / −1,6842 % (analítico −1,684476 %);
- a fração do desvio devida a 1/γ é de 95,8 a 96,0 %.

O 13.4, o resumo da 13.5 e o item 4 da 13.6 foram ajustados. A observação recomendada para `rel_RH_DEF_N*` está no Histórico (rodada 4) e no 13.4, com a classe `none` mantida e declarada como decisão pendente do responsável. Aceito.

### 1.3 Diferenças linha a linha em `veredito.json`

Mesmas 136 métricas, na mesma ordem, sem duplicatas. Fora o campo `data`, só mudaram:

- `W_rel_RH_N50/100/200`: classe e nota;
- `W_rel_P_decomp_identidade`: passou, referência, tolerância, grupo, critério e nota;
- `W_rel_P_decomp_C_phi_1_sobre_gamma`: nota;
- `W_form_rel_P_N50/100/200`: nota.

Nenhum `valor` mudou. `metricas_phreeqc.json`, `metricas_saltfines.json` e `metricas_comparacao.json` são iguais nos dados à cópia anterior. As figuras 1 a 9 são idênticas byte a byte; só as figuras 10 e 11 mudaram. É exatamente o que o Histórico (rodada 4) e o resultado devolvido declaram.

## 2. Ponto material desta rodada

### 2.1 A regra 2.7 (encadeamento da escada) não aparece no LEIAME do V06

A regra 2.7 da matriz diz: "V02 ou V03 reprovados: nenhuma comparação de frente (V04–V06, V09–V11) é interpretada". A situação dos dois testes é esta:

- O `veredito.json` do V02 tem cinco reprovações de classe M: `balancos_a_Y`, `balancos_a_C`, `E_ref_a_C`, `n_cuts_a_C` e `balancos_b`.
- O do V03 tem três reprovações de classe D, nas ordens de L_fit.
- O próprio V02 (LEIAME, linha 248) registra que a decisão de ler V04–V06 e V09–V11 é do autor. Ele propõe prosseguir com duas ressalvas: a precisão de conservação de ~10⁻¹¹, e o custo e o risco de corte de dt nas frentes que entram em região com C = 0.

O LEIAME do V06 não menciona a regra 2.7, o V02 nem o V03. Mesmo assim, interpreta as comparações de frente sem condição nenhuma:

- seção 7;
- seção 10;
- 13.4;
- 13.7: "O acoplamento D/M da lei de dissolução está correto", "achados para o autor".

O V11 trata exatamente essa situação na sua seção 1. O V06 tem rodadas com cortes de dt: DEF com 1 a 2 cortes, que é a ressalva (2) do V02. O ponto não é desta rodada, porque vem da primeira versão, mas a tarefa pede a conferência contra a regra 2.7, e a omissão contraria uma regra fixa da matriz.

**Correção exigida (só de texto, sem mudar números nem classes):**

- Acrescentar ao LEIAME, de preferência no início ou numa seção de dependências, um parágrafo que diga:
  - o estado do V02 (cinco reprovações M de tolerância do solver) e do V03 (três reprovações D de ordem pré-assintótica);
  - a consequência literal da regra 2.7;
  - que as interpretações das seções 7, 10, 13.4 e 13.7 dependem da decisão do autor proposta no V02;
  - as ressalvas que se aplicam ao V06: balanços na casa de 10⁻¹¹ a 10⁻¹⁴ e n_cuts = 0 em W, G1, W_eps2 e W_cabs, mas com cortes em DEF.
- Registrar a mudança no Histórico.

## 3. Pontos menores

1. **Convenção de classe para desvios de especificação.** A classe E de `W_rel_RH_N*` se apoia na decisão do autor, item 3 ("hipótese estrutural (classe E)"), e é defensável. Ela se afasta, porém, de três coisas:
   - da definição literal da 2.6, segundo a qual E é um efeito que o PHREEQC tem e o saltfines não, e é "reportada, não reprovada";
   - da convenção já usada no projeto para uma referência da matriz que omite um termo do próprio modelo: no V03 (linha 275) isso é `spec` e não conta como reprovação, e no V11 (linha 182) é "desvio da especificação, não classe E";
   - das demais linhas do grupo `especificacao` do próprio V06 (`rel_RH_DEF_N*` e `lin_ratio_sf_literal_N*`), que reprovam com `none`.

   A afirmação da r4 de que "toda reprovação deve ter classe D, M, C ou E" não está na matriz. O V05 (linha 563) também usa `none` para desvio de especificação, porque `vcomum` só aceita D/M/C/E/none. Sugiro uma frase no item 4 da 13.6 dizendo que a classe E vem do item 3 da decisão, e não da definição da 2.6. Sugiro também reescrever a frase "Não é erro de código (a matriz classificaria como M)" do 13.4, que é ambígua: a matriz atribui a falha de rel_RH à classe M, e o texto deve dizer por que ela não é M.
2. **"Classe D" da parcela da coluna em `W_form_rel_P_N*` e em 13.6 5(iv).** A autoconsistência das colunas não cai monotonamente com N:
   - `form_a0`: −0,137 / −0,135 / −0,038 %;
   - `a0`: −0,628 / −0,026 / −0,095 %.

   O critério D da 2.6 ("cai na ordem esperada com dx → dx/2") não fica demonstrado, porque o mecanismo descrito é serrilhado de amostragem. Sugiro "serrilhado do PHREEQC, tratado como D (não convergente monotonamente)". O mesmo vale para `W_PQ_vf_v_contra_RH_N50`, que é anterior a esta rodada.
3. **Valor analítico de 1/γ.** O analítico é −1,684476 %. O 13.4 e a nota escrevem "−1,684 %" e o Histórico da rodada 4 escreve "−1,6845 %". Os dois estão corretos, mas convém usar uma só precisão.
4. **Ca do influente das colunas `form_a0` (ponto menor 1 da r4):** conferido. Na célula 1 do último shift o Ca é 0,005155777220, contra Ca_form = 0,005155763997 (+2,56·10⁻⁶ relativo). Ler o Ca na célula 1 muda ΔCa em −3,85·10⁻⁷ relativo. O texto do 13.2 está correto.
5. **"+9,8·10⁻⁶" (ponto menor 3 da r4):** o texto passou a "cerca de +5·10⁻⁶, ≤ 1·10⁻⁵", com a fonte e a ressalva. Aceito.
6. **Figuras 10 e 11 (ponto menor 4 da r4):**
   - A figura 10 usa pontos, com o eixo y truncado e indicado no rótulo. As diferenças de 1,7 % e 9,6 % ficam visíveis.
   - Na figura 11, a última barra diz "product of the factors (= rel_P by construction)", e as classes C/E estão nos rótulos.
   - Aceito.

## 4. Conferência das contagens

| Item | Reportado | Recomputado | Confere |
|---|---|---|---|
| veredito total | 136: 76 / 26 / 34 | 136: 76 / 26 / 34 (antes 77 / 26 / 33) | sim |
| linhas W | 57: 28 / 11 / 18 | 57: 28 / 11 / 18 (antes 29 / 11 / 17) | sim |
| reprovações W | 11 | `W_rel_RH_N*` (E, 3), `W_rel_P_N*` (C, 3), `W_posicao_frente_*` (C, 3), `W_mineral_dissolvido_*` (C), `W_PQ_vf_v_contra_RH_N50` (D); igual à lista do resumo da 13.5 | sim |
| registradas W | 18 | a lista do resumo da 13.5 cobre as 18 | sim |
| tabela do LEIAME | 136 linhas | as 136 linhas de `tabela_veredito_md('V06')` aparecem literalmente, cada uma uma vez: 79 na seção 8 e 57 na 13.5 | sim |
| reprovações sem classe | não declarado | 7 com `none`: `lin_ratio_sf_literal_N*` (3) e `rel_RH_DEF_N100…800` (4), ambas do grupo `especificacao` e anteriores à rodada | registro (ponto menor 1) |

## 5. Métricas recomputadas

| Métrica | Reportado | Recomputado | Confere |
|---|---|---|---|
| v_f/v sf W (N = 50/100/200) | 0,351666 / 0,351666 / 0,351665 | 0,3516659 / 0,3516658 / 0,3516654 (61/121/241 pontos) | sim |
| rel_RH W | −1,758 % | −1,7581 / −1,7581 / −1,7582 % | sim |
| rel_RH_corr W | +2,5·10⁻⁶ / +2,1·10⁻⁶ / +9,4·10⁻⁷ | +2,45·10⁻⁶ / +2,08·10⁻⁶ / +9,38·10⁻⁷ | sim |
| G1 contra RH_corr(G1) | 3·10⁻⁵ / 8,7·10⁻⁶ / −1,6·10⁻⁶ | +3,03·10⁻⁵ / +8,70·10⁻⁶ / −1,62·10⁻⁶ | sim |
| G1 contra a RH nominal ("sem 1/γ") | −0,074 % (passaria) | −0,0721 / −0,0742 / −0,0753 % | sim |
| W/G1 − 1 (1/γ, E) | −1,6872 / −1,6851 / −1,6842 %; analítico −1,6845 % | iguais; analítico −1,684476 % | sim |
| fração de rel_RH devida a 1/γ | −1,685 de −1,758 % | 95,8 a 96,0 % | sim |
| resíduo do produto (linha registrada) | 1,4·10⁻¹³ | ≤ 2,2·10⁻¹⁶ com o n do manifesto; 1,4·10⁻¹³ é arredondamento meta/manifesto | sim |
| rel_P W | −9,056 / −9,604 / −9,542 % | −9,0564 / −9,6042 / −9,5420 % | sim |
| v_f/v PHREEQC C2 | 0,38669 / 0,38903 / 0,38876 | 0,3866855 / 0,3890287 / 0,3887611 | sim |
| v_f/v PHREEQC form | 0,35614 / 0,35615 / 0,35649 | 0,3561373 / 0,3561463 / 0,3564936 | sim |
| Ca do influente form_a0 | 0,005155777220 contra 0,005155764 (2,6·10⁻⁶) | 0,005155777220 contra 0,005155763997 (+2,56·10⁻⁶) | sim |
| efeito em ΔCa | 3,8·10⁻⁷ | −3,85·10⁻⁷ (ΔCa = 0,03438008) | sim |
| dados dos metricas_*.json | iguais, só muda a data | iguais (W após desfazer as renomeações) | sim |
| figuras 1 a 9 | inalteradas | idênticas byte a byte | sim |
