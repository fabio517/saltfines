# Caso de teste termodinamicamente consistente (TC): proposta

**Data:** 16/10/2026. **Estado:** o TC-B foi adotado como o caso padrão do saltfines no mesmo dia (`Params()` e `caso_base.json` são exatamente o `caso_TC_B.json`; o padrão anterior virou `Params.legado()`). As rodadas foram feitas em 20/10/2026: resultados em [RESULTADOS.md](RESULTADOS.md). O texto abaixo é a proposta como foi escrita, antes delas. Os arquivos `caso_TC_A.json` e `caso_TC_B.json` estão no formato de caixa-preta do saltfines (`python -m saltfines evaluate`) e passam nas restrições de `Params`.

## 1. O que "termodinamicamente consistente" quer dizer aqui

O saltfines usa fechamentos constantes, em frações de volume: c_s, ω₀, c_g, c_w e c_e. Um caso é consistente quando:

1. todos esses fechamentos saem do PHREEQC no mesmo estado (50 °C, 150 atm, NaCl 2,5568 mol/kgw, `pitzer.dat` 3.8.6);
2. cada um está na base de volume em que o modelo o usa;
3. os parâmetros numéricos e cinéticos, que não são termodinâmicos, não introduzem artefatos que contradigam a termodinâmica, como o sal fantasma da hipótese H3.

O que não depende de termodinâmica fica como no caso-base e é declarado: permeabilidades relativas, cinéticas, finos e dano.

## 2. O ponto central: a base mista ω₀ (sem CO₂) com c_s (com CO₂)

Nenhum dos conjuntos anteriores é coerente na salinidade.

- O modelo dilui a salinidade da salmoura quando o CO₂ se dissolve. Pela forma fechada do V10, na salmoura saturada de CO₂ vale ω_r = ω₀ (1 − c_w − c_g)/(1 − c_w).
- A halita precipita onde a salmoura já está saturada de CO₂, isto é, na zona bifásica e nas células que secam.

Logo o par coerente é ω₀ na base **sem** CO₂ (o estado inicial do aquífero) com c_s na base **com** CO₂:

| Conjunto | ω₀ | c_s | ω_r na salmoura com CO₂ | Início da halita, f*_V | PHREEQC (B1 com CO₂) |
|---|---|---|---|---|---|
| S1 | 0,065134 (sem CO₂) | 0,148661 (sem CO₂) | 0,063419 | 0,5734 (+2,4 %) | 0,55989 |
| S1co2 | 0,063421 (com CO₂) | 0,144104 (com CO₂) | 0,061751 (diluição contada duas vezes) | 0,5715 | 0,55989 |
| **TC** | **0,065135 (sem CO₂)** | **0,144104 (com CO₂)** | **0,063419** (PHREEQC: 0,063421; −4·10⁻⁵) | **0,55991** (+2·10⁻⁵) | 0,55989 |

## 3. Parâmetros do caso TC

| Parâmetro | Valor | Base | Fonte |
|---|---|---|---|
| ω₀ | 0,0651346 | volume de cristal / volume de salmoura sem CO₂ | V01 (`mapa_unidades.json`, omega_0) |
| c_s | 0,1441044 | cristal / salmoura **saturada em CO₂** | V01 (`ancoras.json`, c_s_cr_co2) |
| c_g | 0,0263022 | aparente (inchamento da salmoura) | V01 (c_g_aparente) |
| c_w | 0,0015588 | y₀ V_w/V_m, gás úmido sobre a salmoura do aquífero | V01 (c_w_volume) |
| c_e (só TC-B) | 0,0011720 | ΔCa da calcita acima da água de formação, volume de mineral / volume de salmoura | V01 (c_e_dCa_calcita; S3) |
| γ_diss (só TC-B) | 0,042 | fração carbonática da rocha (leitura de Wang) | decisão do autor de 09/10/2026 |
| τ_s | 0,2 | cinético | caso-base; fica na janela τ_s v_D ≪ Δx ≪ u τ_s/φ₀ |
| malha | L = 100, 1000 células (Δx = 0,1) | — | l_cry/Δx = 6,7 (≥ 5) e τ_s v_D/Δx = 0,020 |
| c_inlet | 1 | CO₂ puro e seco | como os pacotes do PHREEQC |
| porosidade, s_wr, Brooks–Corey, viscosidades, cinéticas, β | como no caso-base | não termodinâmicos | declarados; ver a seção 5 |

## 4. Duas configurações

- **TC-A, núcleo termodinâmico** (`caso_TC_A.json`).
  - Sal e secagem, sem dissolução mineral (c_e = 0) e sem finos (σ_ai = 0).
  - Com φ constante a não ser pelo sal, as formas fechadas do V07, V09 e V10 valem sem a diluição pelo poro criado, e a comparação com o PHREEQC (B1, D1, D3) é direta.
  - É o teste de consistência propriamente dito.
- **TC-B, caso completo** (`caso_TC_B.json`).
  - TC-A mais o c_e físico com γ = 0,042, e finos e dano como declarados.
  - Serve para a injetividade com os fechamentos corrigidos. O skin continua condicionado aos β provisórios.

Horizonte: PVI = 10, com amostras a cada 0,25 PVI. A frente seca chega a x_D ≈ 3, ou 30 células na zona seca.

## 5. Previsões *a priori* e critérios (TC-A)

| # | Grandeza | Previsão | Referência | Critério proposto |
|---|---|---|---|---|
| 1 | Salinidade da salmoura na zona bifásica, ω = Y/S_ℓ | 0,063419 | PHREEQC, salmoura saturada em CO₂: 0,063421 | ≤ 0,1 % |
| 2 | Salinidade no início da cristalização | c_s = 0,1441 | PHREEQC, m_sat com CO₂ = 6,191 mol/kgw | ≤ 0,1 %, medida na célula que começa a cristalizar |
| 3 | Velocidade da frente seca, v_D | entre v_sol = 0,2865 e v_cry = 0,3065 por PVI | eq. de limites do V09; a rodada longa do S2 dá 0,297 | dentro do intervalo (Rankine–Hugoniot do CO₂ com o estado seco medido a 10⁻³) |
| 4 | CO₂ por massa de água na frente | igual à cadeia D3 a 50 °C (9750,8 mol/kgw por célula) | V09 | ≤ 2 % (lembrar que a concordância é em parte construída: c_w vem do mesmo y₀) |
| 5 | Patamar de sal atrás da frente | lei de Rankine–Hugoniot do sal (V10), perto do teto fechado φ₀ S_wr ω_r = 0,010616 (3,54 % do poro) | V10 e V12 (o S2 fica +0,57 % acima do teto) | patamar/previsão de RH a ≤ 2 % |
| 6 | Sal fantasma, ϑ (fração do sal que cristaliza depois de S_ℓ = 0) | ≲ 0,05 | V09 (escala com τ_s v_D/Δx) | ≤ 0,05, com Δx e Δt refinados |
| 7 | Defeito de água (H3) | ≲ 10⁻³ | V07 com c_w físico: 10⁻¹² a 6·10⁻⁴ | ≤ 10⁻³ |
| 8 | Balanço de sal | ≤ 10⁻¹⁰ com o Newton padrão (classe S); ≤ 10⁻¹² com o Newton apertado (patch P3) | V07 e V12 | idem |
| 9 | Refino (Δx = 0,1 → 0,05; dt_max = 0,02 → 0,01) | variação de v_D, do patamar e de ϑ | — | ≤ 2 % em v_D e no patamar |

No TC-B, comparar com o S3 e com a rodada longa do S2 (V12). À frente da frente, a salinidade deve ficar cerca de 2 % acima da do aquífero (no S3, ω/ω₀ = 1,019), em vez da diluição de cerca de 9 % do S1 e do S2. O skin é registrado como condicionado aos β provisórios.

## 6. Variantes de sensibilidade (sem rodar)

| Variante | Mudança sobre o TC-A | O que mostra |
|---|---|---|
| TC-g | c_g = 0,048649 (volume de gás; conserva a massa de CO₂) | A ambiguidade estrutural de c_g. Dá ω_r = 0,061961 (−2,3 %) e f*_V = 0,5700. Na rodada de L = 100, a chegada do gás passa de 0,248 para 0,270 PVI. |
| TC-τ | τ_s = 0,05, com Δx ≤ l_cry/5 = 0,033 (3000 células, ou domínio truncado) | O controle do sal fantasma pela janela de τ_s. |
| TC-μ | viscosidade da salmoura do PHREEQC: 0,764 mPa·s com CO₂ (A1 interpolado em 2,5568 mol/kg; o declarado, 0,55, é o da água pura a 50 °C); viscosidade do CO₂ denso de literatura (cerca de 0,057 mPa·s a 50 °C e 150 bar, **valor a conferir**: o PHREEQC não calcula viscosidade de gás) | Consistência termofísica do escoamento. Muda a razão de mobilidades (de 39 para cerca de 13) e, com ela, o S_ℓ que a frente encontra. As permeabilidades relativas de Kamyabi foram ajustadas com as viscosidades declaradas, então é sensibilidade, não correção. |

## 7. O que continua inconsistente e não se corrige por parâmetro

1. **c_g tem duas funções.** O inchamento da salmoura pede 0,0263 e a massa de CO₂ pede 0,0486, e o modelo tem uma constante só (variante TC-g).
2. **Fechamentos constantes ao longo da evaporação (H7).** Até a saturação, c_g cai à metade e c_w 17–18 %. O erro fica nas células que secam e muda a forma da frente, não a velocidade (V09).
3. **Efeito de a_w.** Na célula isolada custa um fator 1,128 no gás; a pré-secagem de 12,7 % da célula seguinte não é reproduzida.
4. **Volume do sal dissolvido.** O sal dissolvido é contado em volume de cristal, que é 1,28 vez o volume aparente; o erro no balanço de água é da ordem de 1 % do poro.
5. **Carbonato (TC-B).** O fechamento linear em χ subestima o equilíbrio 2,6 vezes a ¼ da saturação. O modelo também não tem alcalinidade: a reprecipitação extra de 14,9 % do PHREEQC não aparece.
6. **Incertezas do próprio PHREEQC.**
   - O V_m da Peng–Robinson tem banda de ±6 % e entra em c_w.
   - A água no gás tem viés de +14 % a 75 °C.
   - O arquivo `pitzer.dat` local fica +0,5 % acima no CO₂.
7. **Escopo.** Um único estado (50 °C, 150 atm, NaCl), 1D, isotérmico, com velocidade total uniforme e sem pressão capilar. O depósito sem refluxo capilar é limite inferior.

## 8. Custo e execução (quando for autorizado)

- **Tempo:** com 1000 células e dt_max = 0,02, PVI 10 são cerca de 15 000 passos, ou cerca de 80 min por rodada. As rodadas são independentes e podem correr em paralelo.
- **Domínio truncado (alternativa barata para o refino):**
  - em L′ = 12, a identidade de truncamento vale à tolerância do Newton (V02);
  - o `pvi` do JSON passa a ser relativo a L′ (PVI_100 = 10 corresponde a pvi = 83,3);
  - o skin precisa ser recalculado com a inclinação radial de L = 100, como no V12.
- **Instrumentação necessária:**
  - x_D por cruzamento de S_ℓ = 0,30;
  - patamar de Sa e estado logo à frente da frente (para a lei de RH do V10);
  - ϑ por célula (Y no instante em que S_ℓ chega a zero);
  - water_err, salt_err e estatísticas do Newton.
  - O harness e os scripts do V09, V10 e V12 já fazem tudo isso.

```
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/caso_consistente
export OMP_NUM_THREADS=1
/home/labmec/Documentos/venv-firedrake/bin/python -m saltfines evaluate caso_TC_A.json
/home/labmec/Documentos/venv-firedrake/bin/python -m saltfines evaluate caso_TC_B.json
```
