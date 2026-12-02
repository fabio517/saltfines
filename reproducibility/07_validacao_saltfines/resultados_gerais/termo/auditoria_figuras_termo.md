# Auditoria independente das figuras termodinâmicas (Figuras 2 a 7 do relatório; `phreeqc-thermo-*` da tese)

**Data:** 15/10/2026, das 14h53 às 15h25.
**Objeto:** `comum/termo_dados.py`, `comum/figuras_termo.py`, `resultados_gerais/termo/{termo_TP.csv, termo_carbonato.csv, numeros_figuras.json}`, `resultados_gerais/figuras/termo_*.png` e `/home/labmec/Documentos/thesis/Figures/phreeqc-thermo-*.pdf`.
**Regra:** nenhum arquivo do projeto foi editado. Os scripts de conferência ficaram fora do projeto, num diretório temporário (não arquivado).

**Versões auditadas (md5):**

| arquivo | md5 |
|---|---|
| `comum/termo_dados.py` | `f105e0f68f57f4aebeb36153f8d4e025` |
| `comum/figuras_termo.py` | `b026290661dfba5f9422beb89bd9c8a9` (gravado às 14h51min52s; a versão lida às 14h49 diferia só nos rótulos "S–P model, … γ") |
| `termo_TP.csv` | `5c29c8c41d82fc31feb5308da69e6d99` |
| `termo_carbonato.csv` | `fde3cb3be45dd6b47c88dd2fc4fd0f66` |
| `numeros_figuras.json` | `bb9e7f557bcc213d267fda46f7cc6c37` |
| PNG `termo_referencia`, `_caminho`, `_janela`, `_secagem`, `_carbonato`, `_perfis` | `0c791044…`, `dbf83bdf…`, `9c18bb8f…`, `ef026928…`, `02ab7b27…`, `b1506e0c…` |

Os PDF da tese saíram do mesmo processo (14h51min53s a 14h51min54s). O texto extraído deles com `pdftotext` tem os mesmos rótulos dos PNG. A tese (`Chapters/Chp3.tex`, 14h54) e o relatório (`RELATORIO_VALIDACAO.md`, 14h56) foram editados durante a auditoria. As linhas citadas abaixo se referem a essas versões.

**Método.**

1. Rodei o PHREEQC 3.8.6 com uma entrada própria, escrita do zero (sem `gera_pqi.py` e sem `deriva`), em cinco pontos da janela.
2. Li diretamente os `.sel` e `.pqo` gerados pelo script.
3. Importei `figuras_termo.py` e executei as seis funções `fig_*` com `tese=""` e os PNG gravados num diretório temporário. Depois comparei `NUM` e os PNG com os armazenados.
4. Recalculei cada número citado a partir das fontes primárias (grupos A1, A5 e B6 da bateria; V01, V06, V07 e V12), com numpy/scipy.
5. Inspecionei os PNG em recortes ampliados.

## Veredito

- **Não há erro numérico.**
  - Os 63 números de `numeros_figuras.json` se reproduzem exatamente na reexecução e foram todos recalculados de forma independente.
  - Os seis PNG armazenados são idênticos, byte a byte, aos que a versão auditada do script gera.
- **Definições e cálculos de base estão corretos.**
  - A janela T×P usa as definições do V01. Conferi com um PHREEQC independente em cinco pontos.
  - A conversão de bar para atm está correta.
  - O lote fechado é o análogo certo da zona monofásica e reproduz o V06.
- **Há três pontos materiais**, todos de apresentação ou semântica:
  - M1: perfis, painel (b). É o único que muda uma afirmação já escrita na tese e no relatório.
  - M2: referência, painel (c).
  - M3: secagem, painel (a).

Critério usado: é **material** o ponto que precisa ser corrigido antes de usar a figura ou o número, por mostrar conteúdo errado ou enganoso ou por tornar ilegível um elemento principal. É **menor** o ponto de precisão, documentação ou estética que não muda nenhuma conclusão.

---

## 1. Pontos materiais

### M1. `phreeqc-thermo-profiles`, painel (b): a curva de c_w do S1 não mostra "o erro de fechamento da simulação", e as cores contradizem o painel (a)

**Evidência.**

1. **O denominador do c_w é o do S2 nos dois casos.**
   - `fig_perfis` (l. 607 a 613) divide c_w(m_local) por `cw0 = c_w_aw(m0) = 0,0015619` tanto no S2 quanto no S1.
   - O caso S1 (`V12_ponta_a_ponta/resultados/saltfines/B_S1.json`) roda com o c_w declarado, `c_w = 0.08`.
   - Para a curva tracejada laranja com quadrados (S1), o título "(b) Closure error experienced by the simulation" e o eixo "physical closure / calibrated constant" indicam que a simulação S1 erra c_w em no máximo 18 %.
   - O erro real da simulação S1 é c_w,físico/c_w,S1 = 0,0015619/0,08 = **0,0195 (1/51) no aquífero** e 0,00128/0,08 = **0,016 (1/63) na célula que seca**.
2. **O número e os textos herdam o erro.**
   - `perfis_S1_cw_fis_sobre_const_min = 0,8188` tem o mesmo rótulo enganoso.
   - Tese, `Chp3.tex` l. 1338 e 1339: "a single cell in both runs, where the physical c_g is half the constant and c_w is 18% below it".
   - Relatório, l. 311: "Ali o c_g físico vale 0,511 da constante e o c_w, 0,819".
   - Os dois textos estendem a afirmação às duas rodadas, o que é falso para o S1.
3. **As cores trocam de significado.**
   - No painel (a), e em todas as outras figuras, azul é o S1 e laranja é o S2.
   - No painel (b), azul passa a ser c_g e laranja c_w. O conjunto só aparece no traço e no marcador.
4. **Marcadores escondidos e legenda sobre os dados.**
   - Os mínimos do S1 e do S2 coincidem: 0,5107 e 0,8188 são os extremos do caminho (ver m2). Por isso os círculos do S2 ficam escondidos sob os quadrados do S1.
   - As amostras da legenda começam em x/x_D ≈ 1,0, encostam nos segmentos verticais da queda em x/x_D = 1 e parecem dados.

**Correção exata** (`figuras_termo.py`, `fig_perfis`, no laço dos casos):

```python
cg_k, cw_k = SET[conj]["c_g"], SET[conj]["c_w"]
rg = np.interp(m_loc, m_c, cg_c) / cg_k                      # S1 e S2: c_g calibrado (= cg0 a 1e-5)
rg[np.isnan(om)] = np.nan
ax[1].plot(xi, rg, color=COR[conj], linestyle="-", marker=mk, ms=2.4)
if not math.isclose(cw_k, SET["S0"]["c_w"]):                 # so o S2 tem c_w calibrado
    rw = np.interp(m_loc, m_s, cw_s) / cw_k
    rw[np.isnan(om)] = np.nan
    ax[1].plot(xi, rw, color=COR[conj], linestyle="--", marker=mk, mfc="white", ms=2.4)
```

- **Legenda.** Usar as cores do conjunto e rótulos curtos ("$c_g$ (solid)", "$c_w$, S2 only (dashed)", "S2, PVI 10", "S1, PVI 0.35"). Colocá-la na zona seca, onde (b) não tem dados: `ax[1].legend(loc="lower left", bbox_to_anchor=(0.0, 0.1), ...)`.
- **Nota no painel:** "S1 uses the declared $c_w$ = 0.08: physical/constant = 1/51 to 1/63 (off scale)".
- **Título:** "(b) Physical closures at the local salinity". Outra opção é manter "closure error", restrito ao que o painel mostra.
- **`NUM`:** trocar `perfis_S1_cw_fis_sobre_const_min` por `perfis_S1_cw_fis_sobre_cw_decl = [0.0195, 0.0160]` (aquífero e célula que seca).
- **Tese, l. 1338 e 1339:** "...where the physical $c_g$ is half the calibrated constant and, in S2, $c_w$ is 18\% below its constant (with the declared $c_w = 0.08$ of S1 the physical value is 1/63 of the constant)".
- **Relatório, l. 311:** fazer a mesma correção.

### M2. `phreeqc-thermo-reference`, painel (c): o rótulo "S0 (declared)" fica impresso sobre a entrada "S–P model, Rumpf γ" da legenda

**Evidência.**

- No recorte ampliado do PNG, o "S0" cobre "Rumpf".
- No PDF da tese, o texto extraído sai intercalado: "S–P model, Rumpf S0 γ(declared)".
- Causa: o rótulo é posto em `n[-1]·1,08` ≈ 6,6 mol/kg, com `ha="right"` a partir de m = 6,18 (l. 200). Isso cai dentro da caixa da legenda `upper left`, cuja última linha fica em cerca de 7 a 8 mol/kg.

**Correção exata** (l. 200):

```python
acima = conj == "S1"
ax[2].text(m_[ok][-1], n[-1] * (1.1 if acima else 0.88), rot, ha="right",
           va="bottom" if acima else "top", fontsize=7.0, color=COR[conj])
```

O rótulo do S0 passa para baixo da reta, na faixa de 4,0 a 5,4 mol/kg, onde não há curvas: o PHREEQC fica abaixo de 1,25 e o S1 abaixo de 0,88. Outra opção é `ax[2].set_ylim(0.3, 100)`.

### M3. `phreeqc-thermo-drying`, painel (a): abaixo de G = 12,2 a curva "PHREEQC (B3)" não é dado do PHREEQC

**Evidência.**

- O primeiro pacote do B3 está em n = 200 mol, G = 12,21 e f_W = 0,02043 (`V07_celula0D/resultados/phreeqc_derivados.json`, `B3.curva`).
- A linha 448 antepõe o ponto artificial (10⁻³, 0). O matplotlib liga os dois pontos por um segmento reto no eixo log.
- O traço desenhado vale f_W = 0,0135 em G = 0,5 e 0,0185 em G = 5. O valor físico, linear em G dentro do primeiro pacote, é 0,00084 e 0,0084: 16 e 2,2 vezes menor.
- Assim, em 1,4 das 3,5 décadas do eixo, a curva rotulada PHREEQC fica acima da do S2, quando as duas deveriam coincidir. A tese afirma que "the drying curve of set S2 follows PHREEQC".
- O defeito não afeta G₉₉ nem nenhuma razão.

**Correção exata** (l. 448):

```python
G0 = np.geomspace(0.3, Gpq[0], 30, endpoint=False)          # trecho inicial: f_W linear em G (1o pacote)
ax[0].plot(np.r_[G0, Gpq], np.r_[fWpq[0] * G0 / Gpq[0], fWpq], label="PHREEQC (B3)", **REF)
```

Outra opção é desenhar só a partir do primeiro pacote e marcar G = 12,2.

---

## 2. Pontos menores

### m1. Casos de campo: o c_g aparente mistura duas bases de CO2 (B6)

- `kgw_por_L_salmoura` é o primeiro ponto do bloco de secagem do B6 (`02_secagem_e_sal/B6_ficha_cenarios.py`, l. 216, `kgwL = ini['kgw_por_L']`). Esse bloco usa salmoura saturada com fase CO2 **pura**: `mCO2_eqphase` = 0,8303 no BASE.
- Já `casos_campo` (l. 338) desconta `mCO2_molkgw`, do gás úmido (0,82404).
- O TDS reconstruído sai com erro: 117,21 g/kgw no BASE e 117,71 no Snøhvit, quando o valor verdadeiro é 116,89 (2 mol/kg de NaCl). Com `mCO2_eqphase` o TDS fica 116,93 e 116,89, este último exato.
- Com a correção, o c_g aparente sobe de 0,2 % (Ketzin) a 2,3 % (Snøhvit):

  | caso | c_g gravado | c_g corrigido |
  |---|---|---|
  | BASE | 0,02752 | 0,02776 |
  | In Salah | 0,01821 | 0,01853 |
  | Snøhvit | 0,02975 | 0,03047 |
  | Rio Bonito | 0,03574 | 0,03609 |

- A diferença não se vê no eixo log. Mas `janela_casos_campo` fica numa base diferente da das isóbaras, que usam `EQUILIBRIUM_PHASES` com fase pura.
- **Correção:** na l. 338, usar `f(r, "mCO2_eqphase")`. No comentário da l. 336, escrever "salmoura saturada com fase CO2 pura (bloco de secagem do B6)".

### m2. Perfis, painel (b): a conversão de ω em molalidade usa o caminho sem CO2 e recorta os valores (l. 607)

- Na zona bifásica a salmoura está saturada em CO2. Ali ω₀(1 − c_g) = m₀V_hal/v_bCO2 = 0,063421, exatamente (V10). Para converter ω em molalidade de forma coerente, é preciso usar o caminho com CO2 (`omega_cr_com` contra `m_com`).
- Pelo caminho sem CO2, todo ω < 0,065135 é levado a m₀, e a razão vale 1,000 por construção. O efeito disso:

  | posição | ω/c_s | m pelo caminho com CO2 | c_g físico/constante | c_w físico/constante |
  |---|---|---|---|---|
  | platô à frente, S2 | 0,397 | 2,368 | 1,035 | 1,008 |
  | platô à frente, S1 | 0,404 | 2,413 | 1,027 | 1,006 |
  | 1ª célula após a frente, S1 | 0,4355 | — | 0,990 (o script dá 1,000) | — |

- Na célula que seca o resultado não muda, porque o recorte cai na saturação nos dois caminhos. Há só uma mistura de bases: o recorte leva m a m_sat sem CO2 (6,3179), e depois c_g é avaliado no último ponto não saturado do caminho com CO2 (m = 6,1822).
- A afirmação "the calibrated constants hold there" continua valendo, com margem de 3,5 %.
- **Correção:** converter por `om_c, m_c` e dizer na legenda como se trata ω abaixo de ω₀(1 − c_g) (recorte em m₀).

### m3. A diluição à frente da frente seca (pergunta 2e)

**Valores no platô** (1,5 < x/x_D < 3), com χ = c_g nos dois casos:

| caso | ω/ω₀ medido | φ/φ₀ | S_ℓ | ω₀(1 − c_g)φ₀/φ | forma do V10 |
|---|---|---|---|---|---|
| S2, PVI 10 | 0,9050 | 1,0496 | 0,595 | 0,9277 | 0,8956 |
| S1, PVI 0,35 | 0,9214 | 1,0383 | 0,703 | 0,9377 | 0,9194 |

- A forma simples ω₀(1 − c_g)φ₀/φ **não fecha**: fica 2,4 % (S2) e 1,7 % (S1) acima do medido.
- A forma aproximada do V10 (revisão r2, `V10_deposito_sal/LEIAME.md` 6.2), [(1 − c_w − c_g)/(1 − c_w)](φ/φ₀)^(−b/(a S_ℓ)), reproduz cada célula com resíduo de +0,8 a +1,2 % (S2) e de +0,2 a +0,4 % (S1).
- O poro aberto pela dissolução responde por cerca de três quartos do déficit no S2 e dois terços no S1; o resto é o fator do CO2, (1 − c_w − c_g)/(1 − c_w) = 0,9737 (S2) e 0,9714 (S1). Esse poro existe porque S1 e S2 herdam o c_e = 0,015 e o γ = 0,042 declarados: φ chega ao teto φ_max/φ₀ = 1,05.
- Com o c_e físico o sinal se inverte. No S3 (`A_S3_N1000`, PVI 0,3, 2 < x < 10) vale ω/c_s = 0,4465 > 0,438 e φ/φ₀ = 0,967, por causa dos finos retidos.
- **Texto sugerido** (tese l. 1335 e 1336; relatório l. 310): "...diluted by the dissolved CO$_2$ and, in these two runs, by the pore volume opened by the declared calcite dissolution ($c_e = 0.015$, $\gamma = 0.042$, $\phi/\phi_0 \to 1.05$) through the $\phi$–concentration coupling of V10; with the $c_e$ of S3 the brine ahead is 2\% above the aquifer salinity."

### m4. Carbonato: x é fração molar, não exatamente χ/c_g, e `x_conferido` não confere a conversão

- No script, x = n/n_sat (em mols). Na base aparente do pacote, χ/c_g = x(v_b0 + n_sat V̄)/(v_b0 + x n_sat V̄). Por isso χ/c_g é 2,5 % maior que x em x = 0,07 e 2,0 % maior em x = 0,25.
- Lidos em χ/c_g, os fatores do painel (b) passam de ×5,29 para ×5,22 (em 0,07) e de ×2,60 para ×2,58 (em 0,25).
- `x_conferido = c4_ref/n_sat` só confirma que a REACTION adicionou os mols. O valor 1,000019 em x = 1 é a água consumida na especiação.
- A conferência que importa, que x = 1 corresponde à saturação, passa: o SI(CO2(g)) do bloco `ref` em x = 1 vale 1,8541, igual ao do V01 saturado. Esse valor, porém, não está gravado no CSV.
- **Correção:** gravar `si_co2_ref` e uma coluna `x_chi`, ou rotular o eixo "fraction of the saturation molality (≈ χ/c_g)".

### m5. Caminho: o extremo "na saturação" e os números citados no texto

- `cg_sat` (l. 246) interpola em m_sat,CO2 = 6,1911, além do último ponto não saturado (6,1822). O `np.interp` devolve o valor em 6,1822; a diferença é −0,17 %.
- Com isso, a figura e o relatório (l. 271 e 272) dão quedas de 48,9 % para c_g e 18,1 % para c_w.
- A tese (`Chp3.tex` l. 809, 810 e 1392) cita 50,2 % e 18,3 %. Esses são os valores das âncoras do V01: `c_g_ap_sat`, calculado na m_sat sem CO2 (6,318) com CO2 e sem halita, e `c_w_vol_sat` direto.
- As duas definições são legítimas, mas figura e texto ficam com números diferentes para a mesma queda.
- **Correção:** citar um só par e dizer qual extremo ele usa.

### m6. Referência, painéis (a) e (b): contagens e o "viés" do y_H2O

- **Contagens.**
  - As médias de 1,84 % e 8,32 % são calculadas sobre 46 e 43 pontos (P ≥ 45 bar), não sobre os 50 anunciados no painel.
  - `NUM` não grava `ref_y_n_P45` (que vale 43).
  - A docstring fala em 64 pontos, mas a fonte (`A1_exp_spycher2003_appA.csv`) tem 65 linhas, com 60 pares (T, P) distintos.
- **"Viés".** A tese (l. 685) chama de "bias" o desvio absoluto médio de 8,3 % do y_H2O. Os desvios com sinal são outros:

  | recorte | desvio com sinal | n |
  |---|---|---|
  | todos (P ≥ 45 bar) | +1,55 % | 43 |
  | 50 °C | −3,6 % (mediana +0,6 %) | 22 |
  | 75 °C | +13,8 % | 13 |
  | 100 °C | −12,5 % | 2 |

  A média absoluta é dominada pela dispersão dos dados antigos; a mediana do desvio absoluto é 3,2 %.
- **Sugestões.** No painel, escrever "(46 of them at P ≥ 45 bar)". No texto: "a mean absolute deviation of 8.3%, with a temperature-dependent bias (−4% at 50 °C, +14% at 75 °C)".

### m7. Referência, painel (c): as curvas comparadas usam bases diferentes

- A curva do PHREEQC é a grade A1 da bateria: gás úmido, 148,04 atm, cinco salinidades até 5,7 mol/kg.
- A curva implícita do S1 usa o V01: fase CO2 pura, 150 atm. A diferença de base é de cerca de 1 % e não se vê.
- O valor "0,44 na saturação de halita" citado no texto e no relatório (0,43905 em m = 6,1822) vem do caminho do V01 e não aparece na figura: a curva do PHREEQC termina em 0,471, em m = 5,7.
- **Sugestão:** acrescentar `m_CO2` contra `m_com` de `caminho_evaporacao.csv` (V01) até m_sat, com o rótulo "PHREEQC, path (V01)".

### m8. Janela: legibilidade e uma nota sobre a região quase crítica

- O rótulo "75 bar" (cor #cfceca) tem pouco contraste nos quatro painéis e, em (a), fica sob a reta do S1.
- Em (b), o losango do Snøhvit cobre o "3" de "300 bar".
- A legenda de (a) lista "field cases", que não aparecem em (a).
- Entre 35 e 65 °C, as isóbaras de 75 e 100 bar atravessam a região quase crítica (V_m de 155 a 162 cm³/mol). Ali a Peng–Robinson erra a densidade de −8 % a +3,5 % (`00_LEIAME_GERAL.md`, 5.1). Vale uma nota na legenda.
- A estrela (150 atm) e a isóbara de 150 bar diferem 1,5 % em c_w (0,0015588 contra 0,0015359). A diferença não se vê.

### m9. Secagem: legendas, seta e convenção de traço

- **Painel (a).**
  - A legenda (`bbox_to_anchor=(0.3, 0.78)`) encosta nas curvas do S0 e do S1 entre f_W = 0,55 e 0,85.
  - A ponta esquerda da seta "×82" para 2 pt antes da curva do S0 e parece apontar para o S1, para o qual a razão é ×64.
  - O S0 aparece em linha cheia preta, contra a convenção "S0 preto tracejado" das outras figuras.
- **Painel (b).** O marcador cinza de "model runs" na legenda não corresponde aos pontos, que estão nas cores dos conjuntos.
- **Correção:** `bbox_to_anchor=(0.45, 0.8)`, `arrowprops=dict(..., shrinkA=0, shrinkB=0)`, S0 tracejado e marcadores da legenda nas cores dos conjuntos.

### m10. Perfis: a definição de x_D e a supersaturação do S2

- `perfil` usa como x_D o centro da última célula com S_ℓ < 0,30 (2,875 no S2 e 4,5625 no S1).
- O resto da tese define x_D como o cruzamento interpolado x_dry30 do V12, "the crossing of S_ℓ = 0.30" (2,971 e 4,604; diferenças de −3,2 % e −0,9 %).
- Com x_dry30, a célula que seca do S2 cairia em x/x_D = 0,968, dentro da faixa sombreada "dry zone".
- A célula que seca do S2 também está supersaturada (ω/c_s = 1,0485). A tese (l. 1340, "that cell is also supersaturated") dá a entender que não.
- **Correção:** declarar a definição de x_D na legenda, ou usar `x_dry30` do json, e citar 1,05 para o S2.

### m11. Robustez: o arquivo de números é sempre sobrescrito

`numeros_figuras.json` é gravado num caminho fixo (l. 670), mesmo com `--tese '' --png ''`. Uma rodada de teste sobrescreve os números citados. **Sugestão:** criar uma opção `--num`.

### m12. Herdado do V01, não deste script

Em `V01_ancoras/gera_pqi.py`, `P_BAR = 148.0431`, mas 150 bar valem 148,0385 atm. É daí que vem o resíduo de até 3,5·10⁻⁵ entre o ponto 50 °C/150 bar desta janela e as âncoras "148,04 atm" do V01.

### m13. Nome de coluna enganoso na fonte do V07

Em `phreeqc_v07_B3_pacotes_50C.csv`, a coluna `gas_vm_cm3` contém L/mol (0,0657). O script multiplica por 1000 corretamente (l. 255), mas o nome confunde.

### m14. V_hal constante na janela (só registro)

O V_hal é mantido constante (26,994 cm³/mol, densidade 2,165 g/cm³ a 25 °C) em toda a janela. Com a expansão térmica da halita (≈ 1,2·10⁻⁴ K⁻¹), o c_s em volume de cristal a 100 °C seria cerca de 0,9 % maior. É a convenção do V01 e do pacote.

---

## 3. Conferências que passaram

### 3.1 Janela T×P (`termo_dados.py`; pergunta 1)

**Definições.**

- O script importa `gera_pqi.ancoras` e `compara.deriva` do V01, sem reimplementar nada.
- A temperatura é trocada no módulo (`gp.T`). Os `.pqi` gerados têm `temp`, `pressure` e o `-temperature` do GAS_PHASE no ponto certo. Exemplo, `termo_TP_T80C_P250bar.pqi`: 80 °C, 246,7308 atm, `CO2(g) 2.392223`.
- As definições coincidem com as do V01:
  - c_s = m_sat V_hal/v_sat (volume de cristal, sem CO2);
  - c_g aparente = (v_bCO2 − v_b0)/v_bCO2, além do c_g em volume de gás;
  - c_w = y V_w/V_m (gás úmido);
  - c_e = ΔCa V_cal/v_eq.

**Recálculo independente.** Rodei uma entrada PHREEQC própria, com o mesmo banco (md5 `0cb9cd2a…`). Todos os valores coincidem nos dígitos gravados:

| T (°C) | P (bar) | m_CO2 | c_s | c_g ap. | y_H2O | V_m (cm³/mol) | c_w | c_e |
|---|---|---|---|---|---|---|---|---|
| 35 | 75 | 0,803343 | 0,146950 | 0,025836 | 0,001881 | 155,705 | 2,18278·10⁻⁴ | 1,24706·10⁻³ |
| 50 | 150 | 0,805013 | 0,148645 | 0,026239 | 0,005618 | 66,266 | 1,53586·10⁻³ | 1,17021·10⁻³ |
| 65 | 100 | 0,634425 | 0,149646 | 0,021074 | 0,005749 | 162,069 | 6,4892·10⁻⁴ | 9,58168·10⁻⁴ |
| 80 | 250 | 0,806908 | 0,152346 | 0,027008 | 0,012575 | 65,381 | 3,52614·10⁻³ | 9,46438·10⁻⁴ |
| 100 | 300 | 0,841546 | 0,154783 | 0,028725 | 0,019656 | 66,955 | 5,4415·10⁻³ | 8,02837·10⁻⁴ |

**Pressão.** P_atm = P_bar/1,01325, de modo que 150 bar = 148,0385 atm. Correto.

**Ponto 50 °C/150 bar contra o V01.**

- Contra as âncoras de 148,04 atm: |Δ| ≤ 3,5·10⁻⁵ em termos relativos (a origem é a m12).
- Contra as de 150 atm: c_w −1,47 %, c_g aparente −0,24 %, c_e −0,15 %, c_s −0,011 % e m_CO2 −0,25 %. É o esperado para 148,04 contra 150 atm.

**Execução.**

- Os 30 pontos têm status `ok`.
- O único WARNING de cada saída é o da linha DATABASE, que é benigno.
- Não há nenhuma linha ERROR. As linhas "Percent error" são do balanço de carga da água pura.
- O V01 ficou intacto: `V01_ancoras/pqi/` não muda desde 07/10, porque o script redireciona `gp.PQI`.

### 3.2 Lote fechado de calcita (pergunta 1)

**O sistema fechado é o análogo certo.**

- Na zona monofásica não há fase gasosa para tamponar o CO2: o carbono total é conservado e a dissolução consome CO2(aq). O lote fechado com CO2 adicionado por REACTION é, portanto, a função de estado c_eq(χ) que o fechamento do modelo representa, já que o modelo transporta M e χ em separado.
- Na zona bifásica (χ = c_g) vale o sistema aberto, que é a base do c_e do V01/S3. Os dois coincidem em x = 1: c_eq(form) = 0,0011661 contra c_e(S3) = 0,0011720, diferença de −0,50 %.
- A variante `form` mede x a partir da salmoura de formação, que já tem C(4) = 0,0113 mol/kgw (1,4 % de n_sat). Isso é coerente com χ = 0 na formação e com o c_e "acima da formação" do S3.
- A concavidade da curva implica que a mistura de salmouras dissolve mais (corrosão por mistura), efeito que um fechamento linear não produz.

**Reprodução do V06.** O Ca da variante `livre` vale 0,016872, 0,026820, 0,033185 e 0,039510 em x = 0,07, 0,25, 0,5 e 1. São iguais aos de `V06_dissolucao_mineral/resultados/metricas_phreeqc.json` (0,0168724; 0,0268199; 0,0331852; 0,0395098) com diferença menor que 10⁻⁶. A razão entre x = 0,25 e x = 1 é 0,678816.

**x = 1 é a saturação.** O SI(CO2) do bloco `ref` vale 1,8541, igual ao do V01 (ver m4).

**Números da figura.**

| grandeza | valor |
|---|---|
| expoente médio | 0,47994 |
| fatores do painel (b) | ×5,2904 (x = 0,07) e ×2,6005 (x = 0,25) |
| normalizados, formação | 0,37033 (0,07) e 0,65012 (0,25) |
| normalizados, sem Ca | 0,43791 (0,07) e 0,69262 (0,25) |
| cruzamento do S0 com a formação | entre x = 0,00398 e 0,00501 |

### 3.3 Conversões de `figuras_termo.py` (pergunta 2)

**(a) CO2 dissolvido implícito, n = χ v_b(m)/[V̄(1 − χ)].**

- É a inversão exata de χ = nV̄/(v_b + nV̄), na base aparente do pacote, com v_b igual ao volume de salmoura sem CO2 por kgw no ponto do caminho.
- Tomar V̄ constante é exato no `pitzer.dat`: ao longo do caminho, V̄ vai de 35,469 a 35,473 cm³/mol.
- Valores:

  | conjunto | em m₀ | em m = 6,1821 |
  |---|---|---|
  | S1 | 0,807004 (o V01 dá m_CO2 = 0,807010) | 0,871225 |
  | S0 | 5,6904 | 6,1433 |

- O PHREEQC (caminho do V01) dá 0,43905 em m = 6,1822.

**(b) Casos de campo.**

- Reproduzi todos exatamente, com uma interpolação bilinear própria (scipy).
- `rho_CO2_PR` = 44,0095/GAS_VM do gás úmido (`B6_ficha_cenarios.py`, l. 234). No BASE, `00_LEIAME_GERAL.md` 5.4 dá 570,3 kg/m³, isto é, V_m = 77,17 cm³/mol. Logo M_CO2/rho_CO2_PR é o volume molar do gás úmido, como no V01.
- `kgw_por_L_salmoura` = 0,92373 no BASE corresponde à salmoura saturada em CO2 (`00_LEIAME_GERAL.md` 4.2: 1,0826 L/kgw), mas com fase CO2 pura (ver m1).
- V_w vem da densidade da água pura da tabela A5 e coincide com a do PHREEQC na janela (ex.: 18,0654 cm³/mol a 35 °C/75 bar).

  | caso | T (°C) | P (bar) | V_m (cm³/mol) | y_H2O | c_w | c_g aparente |
  |---|---|---|---|---|---|---|
  | BASE (BB) | 60 | 150 | 77,167 | 0,006920 | 1,63257·10⁻³ | 0,027516 |
  | Utsira | 37 | 100 | 69,987 | 0,003864 | 9,97086·10⁻⁴ | 0,038304 |
  | Ketzin | 35 | 75 | 155,810 | 0,001727 | 2,00214·10⁻⁴ | 0,018397 |
  | In Salah | 95 | 178 | 101,490 | 0,014796 | 2,70792·10⁻³ | 0,018211 |
  | Snøhvit | 98 | 265 | 71,848 | 0,018871 | 4,86951·10⁻³ | 0,029755 |
  | PM2009 | 50 | 120 | 81,156 | 0,004113 | 9,19387·10⁻⁴ | 0,014005 |
  | Zeidouni | 45 | 120 | 72,049 | 0,004428 | 1,11236·10⁻³ | 0,023887 |
  | Rio Bonito | 60 | 150 | 77,103 | 0,007290 | 1,72138·10⁻³ | 0,035743 |

**(c) Secagem.**

- As duas grandezas G são a mesma coisa, gás seco por volume inicial de salmoura com CO2:
  - PHREEQC: G = n V_m,seco(PR)/V0, com V_m,seco = 66,455 cm³/mol e V0 = 1088,264 cm³/kgw (salmoura saturada em CO2);
  - modelo: G = u t/(φ₀ dx S_ℓ0).
- A razão S2/PHREEQC não depende da equação de estado, porque c_w e G usam o mesmo V_m.
- f_W é 1 − W/W0 no PHREEQC e 1 − w/w0 no modelo, com w = φ(S_ℓ(1 − χ) − Y).
- G₉₉ recalculados:

  | caso | G₉₉ | forma fechada G_eq (V07) |
  |---|---|---|
  | PHREEQC | 665,4407 (= V07) | — |
  | S2 | 577,1961 | 583,0 |
  | S1 | 10,3376 | 10,44 |
  | S0 | 8,1638 | 8,24 |

- Razões: S2/PHREEQC = 0,86739; PHREEQC/S0 = 81,51 (rótulo ×82); PHREEQC/S1 = 64,37; S1/S0 = 1,2663.

**(d) Halita.**

- X = max(0, ω₀ − c_s(1 − f_V)) é uma identidade do balanço de sal com as definições do B1: f_V = 1 − SOLN_VOL/SOLN_VOL0 e X = EQUI(Halite) V_hal/SOLN_VOL0.
- S1 contra B1 sem CO2: |ΔX| ≤ 9,8·10⁻⁶, ou 1,5·10⁻⁴ do teto. f_V* vale 0,561862 contra 0,561778, e o teto 0,065134 contra 0,065132.
- Rodadas do V07 (τ = 0,003) contra a forma fechada: |ΔX| ≤ 1,1·10⁻³ no S0 e 5,4·10⁻⁴ no S1, que é o atraso cinético.

**(e) Perfis.** Os números reproduzem; as ressalvas estão em M1, m2, m3 e m10.

| grandeza | S2 | S1 |
|---|---|---|
| x_D | 2,875 | 4,5625 |
| dx/x_D | 0,08696 | 0,02740 |
| ω/c_s máximo | 1,0485 | 1,9394 |
| ω/c_s mediano à frente | 0,39651 | 0,40372 |
| células acima de 1,05 ω₀ | 1 | 1 |

Os mínimos 0,51067 (c_g) e 0,81883 (c_w) são os extremos do caminho.

**(f) Paridade experimental.**

- São 50 pontos de x e 50 de y. Com P ≥ 45 bar ficam 46 e 43, com média do desvio absoluto de 1,8411 % e 8,3243 %.
- Recalculei a partir das frações, não da coluna de desvio; a diferença máxima é de 4·10⁻⁴ ponto percentual.
- O modelo de Spycher–Pruess, nos mesmos pontos, dá 1,75 % e 8,10 %.

**Caminho, painel (b).** Os 30 pacotes do B3 até m_sat,CO2 ficam a no máximo 0,26 % do fechamento y ∝ a_w.

### 3.4 Semântica, unidades e cores, figura a figura (pergunta 3)

| figura | rótulos e unidades | cores dos conjuntos | problemas |
|---|---|---|---|
| reference | corretos (x_CO2, y_H2O, mol kg⁻¹) | S0 preto tracejado, S1 azul | M2; m6; m7 |
| path | corretos (vol./vol. de salmoura; vol. de água/vol. de gás; cristal/salmoura) | S0, S1, S1g (azul pontilhado) e S2 corretos | m5 |
| window | corretos; estrela em 150 atm, isóbaras em bar (declarado) | S0, S1, S2 e S3 corretos | m1; m8 |
| drying | corretos (G, f_W, f_V, X) | painel (a): S0 em linha cheia | M3; m9 |
| carbonate | corretos; eixo x aproximado (m4) | S0 preto, S3 verde | m4 |
| profiles | painel (b) enganoso para o S1 | painel (b) troca o significado das cores | M1; m2; m3; m10 |

### 3.5 `numeros_figuras.json` (pergunta 4)

- Os 63 itens se reproduzem exatamente na reexecução, sem chaves a mais ou a menos e com diferença nula.
- Cada um foi também recalculado de forma independente, com os valores das seções 3.1 a 3.3.
- Ressalvas de rótulo: `perfis_S1_cw_fis_sobre_const_min` (M1) e `caminho_c_g_ap_sat`, que está em m = 6,1822 (m5).
- Os números que a tese e o relatório já citam conferem, exceto:
  - "c_w is 18% below it" e "o c_w, 0,819" aplicados ao S1 (M1);
  - o par 50,2 %/18,3 % da tese contra 48,9 %/18,1 % da figura (m5);
  - "bias" para 8,3 % (m6).
