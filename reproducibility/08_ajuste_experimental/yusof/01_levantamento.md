# Yusof (UTP): dados que ele reporta, como valida e o que falta ao saltfines

Data: 2026-11-16. Pedido do Fábio: deixar o modelo "pronto" para os dados de M. A. Md Yusof, possível coautor.
Só leitura no pacote, na tese, em `remote/` e na pasta 08 (fora de `yusof/`). Nenhum commit. Nenhum PDF baixado (ver seção 7).

Convenções:
- Página = página física do PDF em `remote/`. Em `yusof_etal_2021.pdf`, p. 1 = p. 1455 do periódico; em `yusof_etal_2022b.pdf`, p. 1 = p. 2191; em `ahamed_etaL_2021.pdf`, p. 1 = p. 55.
- **[M]** = medido e reportado por ele. **[I-a]** = interpretação dos autores. **[I-n]** = inferência nossa.
- "Resumo, DOI" = lido só do resumo (Crossref ou `thesis/bibliometrics/data/records.json`); não foi conferido no texto.

---

## 1. Bibliografia (2019 até hoje)

Fontes: Crossref (`query.author` + `query.bibliographic`, 6 consultas, 38 registros com Md Yusof entre os autores), OpenAlex (situação de acesso) e `records.json` (22 registros). Coluna "Aberto": situação no OpenAlex e licença no Crossref.

### 1.1 Núcleo: injetividade, sal e finos em ensaio de testemunho

| # | Trabalho | Veículo, ano | Tipo | DOI | Aberto | Em `remote/` |
|---|---|---|---|---|---|---|
| 1 | Md Yusof et al., Petrophysical changes of sandstone due to salt precipitation and fines migration during CO2 injection | J. Comput. Theor. Nanosci. 17, 1207–1213, 2020 | periódico | 10.1166/jctn.2020.8791 | não | não |
| 2 | Md Yusof et al., Effects of CO2/rock/formation brine parameters on CO2 injectivity for sequestration | OTC Asia 2020 | congresso | 10.4043/30157-MS | não | não (é a versão de congresso do nº 3; corpus R441, lá sem DOI) |
| 3 | Idem | SPE J. 26(3), 1455–1468, 2021 (online 2020) | periódico | 10.2118/203843-PA | não | **sim**, `yusof_etal_2021.pdf` |
| 4 | Md Yusof et al., Predictive modelling of CO2 injectivity impairment due to salt precipitation and fines migration during sequestration | IPTC 2021 | congresso | 10.2523/IPTC-21483-MS | não | não (corpus R036) |
| 5 | Md Yusof, Mohamed, Md Akhir, Ibrahim, Mardhatillah, Combined impact of salt precipitation and fines migration on CO2 injectivity impairment | **IJGGC** 110, 103422, 2021 | periódico | 10.1016/j.ijggc.2021.103422 | não | não (corpus R166) |
| 6 | Ziaudin Ahamed, Mohamed, Md Yusof et al., Modeling the combined effect of salt precipitation and fines migration on CO2 injectivity changes in sandstone formation | J. Pet. Geotherm. Technol. 2(2), 55–67, 2021 | periódico regional | 10.31315/jpgt.v2i2.5421 | sim (CC) | **sim**, `ahamed_etaL_2021.pdf` |
| 7 | Md Yusof et al., Influence of brine–rock parameters on rock physical changes during CO2 sequestration in saline aquifer | Arab. J. Sci. Eng. 47, 11345–11359, 2022 (online 2021) | periódico | 10.1007/s13369-021-06110-8 | não | **sim**, `yusof_etal_2022a.pdf` |
| 8 | Md Yusof, Sokama Neuyam et al., Experimental study of CO2 injectivity impairment in sandstone due to salt precipitation and fines migration | J. Pet. Explor. Prod. Technol. 12, 2191–2202, 2022 | periódico | 10.1007/s13202-022-01453-w | sim (CC BY) | **sim**, `yusof_etal_2022b.pdf` |
| 9 | Md Yusof et al., Fines migration during CO2 injection: a review of the phenomenon and new breakthrough | SPE Oman Petroleum & Energy Show 2022 | congresso, revisão | 10.2118/200134-MS | não | **sim**, `yusof_etal_2022c.pdf` (cópia do ResearchGate) |
| 10 | Md Yusof, Mohammad Fuad et al., Experimental investigation, porosity-permeability modelling, and artificial neural network prediction of CO2 injectivity change for sequestration | OTC Asia 2022 | congresso | 10.4043/31666-MS | não | não (corpus R160) |
| 11 | Mardhatillah, Md Yusof et al., Predictive modelling of carbon dioxide injectivity using SVR-hybrid | OTC Asia 2022 | congresso | 10.4043/31472-MS | não | não (corpus R489) |
| 12 | Mardhatillah, Md Yusof et al., The CO2 injectivity impairment prediction model based on support vector regression with genetic algorithm... | SSRN, 2023 | preprint | 10.2139/ssrn.4454274 | sim (página do SSRN) | não |
| 13 | Sokama-Neuyam, Yusof et al., CO2 injectivity in deep saline formations: the impact of salt precipitation and fines mobilization | Carbon Sequestration, IntechOpen, 2022 | capítulo | 10.5772/intechopen.104854 | sim (CC) | **sim**, `sokamaneuyam_etal_2022.pdf` |
| 14 | Sokama-Neuyam, Yusof et al., Experimental and theoretical investigation of the mechanisms of drying during CO2 injection into saline reservoirs | Sci. Rep. 13, 9155, 2023 | periódico | 10.1038/s41598-023-36419-3 | sim (CC BY) | **sim**, `sokamaneuyam_etal_2023.pdf` |
| 15 | Mardhatillah, Md Yusof et al., Analysis of CO2 injectivity by change of pressure, temperature, and CO2 phase in saline aquifer | OTC Asia 2024 | congresso | 10.4043/34792-MS | não | não (corpus R274) |
| 16 | Radzali, Md Yusof et al., Effect of temperature and salinity on carbon dioxide injectivity impairment in saline aquifer | Lect. Notes Civ. Eng. 728, 117–130, 2026 | capítulo de anais | 10.1007/978-981-95-0716-0_8 | não | não (corpus R013) |
| 17 | Mahamad Amir, Yusof, ..., Bedrikovetsky et al., Joule Thomson cooling effects on rock dry-out, salt precipitation and fines migration... | SPE APAC CCUS 2025 | congresso | 10.2118/225911-MS | não | **sim**, `amir_etal_2025.pdf` |

Observação sobre autoria nos PDFs que o pedido mandou conferir: Yusof **é** autor de yusof_etal_2021, 2022a, 2022b, 2022c e de ahamed_etaL_2021 (3º autor, p. 1). **Não é** autor de `matrazali_etal_2022.pdf` (PETRONAS Research; carbonato) nem de `mim_etal_2023.pdf` (minirrevisão da UTP, Mim, Negash, Jufar e Ali); os dois ficam fora deste levantamento.

### 1.2 Remediação e prevenção de sal (mesmo laboratório, mesmo protocolo de k antes/depois)

| # | Trabalho | Veículo, ano | Tipo | DOI | Aberto | Em `remote/` |
|---|---|---|---|---|---|---|
| 18 | Darkwah-Owusu, Yusof et al., Investigating the extent of the impact of acetic acid as halite precipitation reduction agent... | SPE Formation Damage Control 2024 | congresso | 10.2118/217884-MS | não | não (R476) |
| 19 | Darkwah-Owusu, Yusof et al., ...low salinity water and hydrochloric acid solutions as halite precipitation reduction agents... | OTC Asia 2024 | congresso | 10.4043/34798-MS | não | não (R097) |
| 20 | Darkwah-Owusu, Md Yusof et al., Assessment of advanced remediation techniques for enhanced CO2 injectivity... | Energy Fuels 38, 8895–8908, 2024 | periódico | 10.1021/acs.energyfuels.4c00949 | não | não (R114) |
| 21 | Darkwah-Owusu, Yusof et al., A comprehensive review of remediation strategies for mitigating salt precipitation... | Sci. Total Environ. 950, 175232, 2024 | revisão | 10.1016/j.scitotenv.2024.175232 | não | **sim**, `darkwahowusu_etal_2024.pdf` |
| 22 | Darkwah-Owusu, Md Yusof et al., Integrated geochemical modeling and experimental study of acid treatments for enhancing CO2 injectivity... | Geoenergy Sci. Eng. 249, 213793, 2025 | periódico | 10.1016/j.geoen.2025.213793 | preprint aberto: 10.2139/ssrn.5060093 | não (R148) |
| 23 | Victor D.-O., Md Yusof, Nguku, Optimizing CO2 storage efficiency using formic acid intervention... | Mater. Res. Proc., 2025 | anais | 10.21741/9781644903575-12 | **sim** (PDF do editor) | não (R143) |
| 24 | Suhaili, Md Yusof et al., Evaluation of salt dissolvers for CO2 injectivity improvement | SPE APAC CCUS 2025 | congresso | 10.2118/225858-MS e 10.2118/225794-MS (dois DOIs) | não | não (R191, R467) |
| 25 | Darkwah-Owusu, Md Yusof et al., Reactive transport modeling and experimental evaluation of formic and acetic acid for mitigating the coupled... | OTC Asia 2026 | congresso | 10.4043/36627-MS | não | não |
| 26 | Baafi, Md Yusof et al., Preventive strategy for salt precipitation control during supercritical CO2 injection... using nonionic surfactants | Energy Fuels 40, 17011–17031, 2026 | periódico | 10.1021/acs.energyfuels.6c00697 | não | não (R216) |
| 27 | Zainudin, Yusof et al., ...potassium ferricyanide for salt precipitation inhibition... | Malays. J. Chem. 28(2), 2026 | periódico | 10.55373/mjchem.v28i2.299 | OpenAlex diz "closed"; conferir no site da revista | não (R309) |

### 1.3 Periféricos (fora do escopo, só para registro)

Turkson, Md Yusof et al.: revisão de água carbonatada (Energy Fuels 2024, 10.1021/acs.energyfuels.3c04423, R116); ensaios de água carbonatada com óleo e aprendizado de máquina (SPE 2025, 10.2118/225022-MS e ADIPEC 10.2118/229236-MS); tensão interfacial CO2–salmoura por aprendizado de máquina (vários). Nanopartículas de sílica em fluido de perfuração (Ibrahim et al. 2023, Geoenergy e Colloids Surf. A): é a origem das partículas de 5 e 15 nm que ele usa como "finos".

---

## 2. Dados que ele reporta

### 2.1 yusof_etal_2021 (SPE J.): o conjunto mais completo de protocolo

| Item | O que há | Página |
|---|---|---|
| Rocha | Dois arenitos de afloramento: **B1** (183–203 mD) e **K1** (61 mD); φ média 20 %; plugues de 7,62 × 3,81 cm. [M] | 2 |
| Garganta e área | Porosimetria de mercúrio: média 1,418 µm e 0,399 m²/g (B1); 0,898 µm e 0,32 m²/g (K1). [M] O PDF traz "mm" por perda do símbolo µ. | 2 |
| Mineralogia | FRX (Tab. 1) e DRX (Tab. 2). B1: quartzo 92,07 %, K-feldspato 1,79 %, muscovita 4,46 %, **caulinita 1,06 %**, biotita 0,47 %, zircônia 0,15 %, calcita "Traced". K1 não tem caulinita. [M] | 3 |
| Fluidos | Água deionizada + NaCl, KCl ou CaCl2 (99 %). NaCl a 6 000, 30 000 e 100 000 ppm; KCl e CaCl2 a 30 000 ppm. CO2 99,9 %. A base do "ppm" não é dita. | 3–4 |
| Condições | 60 °C; confinante 17,2 MPa; "12.4 MPa injection" (lida como pressão de poro). Salmoura carbonatada: acumulador de pistão, "pressurizing it with CO2 under the experimental conditions". | 4 |
| Equipamento | TEMCO RPS-800, porta-testemunho Hassler, tubos de Hastelloy; transmissor diferencial entre entrada e saída; bomba ISCO 1000D alimentando acumuladores de pistão. | 4 |
| Protocolo | (1) 30 VP da salmoura "designada": tira gás aprisionado e mede k_i. (2) Um de três esquemas a 2 cm³/min até 135 VP: só salmoura carbonatada; só scCO2; ou 65 VP de salmoura carbonatada + 70 VP de scCO2. (3) 30 VP da salmoura designada: mede k_f. ΔP gravado a cada 30 s. | 4 |
| Variações | Vazão do scCO2: 2, 5 e 10 cm³/min ("12.6 and 25.3 ft/D" para 5 e 10). Salinidade, tipo de sal e rocha: um fator por vez, um testemunho por ponto (Tab. 3, 10 ensaios). | 4–5 |
| RIC | I = q/ΔP; RIC = (I_i − I_f)/I_i = 1 − k_f/k_i, com q_i = q_f e o mesmo fluido (Eqs. 1–6). k_i e k_f são **ao líquido** (salmoura). | 4–5 |
| Resultados em número | 30 000 ppm, 2 cm³/min: 4,7 % (só salmoura carbonatada), 7,4 % (só scCO2), 13,6 % (sequência). Vazão: 23,6 % a 5 cm³/min e "approximately 5%" menos a 10. Salinidade: 6 a 27,3 %. Sal: KCl 6,0 %, CaCl2 −6,9 %. Rocha: K1 1,0 %. [M] | 5–10 |
| Série ΔP × t | **Só em figura** (Fig. 5): scCO2 a 2, 5 e 10 cm³/min, 0 a 60 min, em kPa. | 7 |
| Efluente | FESEM-EDX qualitativo: 0,1 a 200 µm, "most ... were quartz", caulinita, pouco CaCO3; halita de 0,5 a 2 µm aderida a grãos de sílica (Figs. 12–14). **Sem massa, sem distribuição de tamanho.** [M] | 11–12 |
| Imagens | Fotos da face de injeção antes e depois (Fig. 4); FESEM do testemunho (Figs. 9–10). Sal cobre "approximately 85%" da face de B1 e "less than 10%" da de K1 (estimativa visual). | 7, 9–10 |
| Δφ, k pós | "post-injection, porosity, and permeability of the core samples were measured and compared with the preinjection data": **medidos e não publicados**. | 4 |
| pH | 3,5 a 4 (ensaio com CaCl2). | 10 |
| Réplicas, incerteza | Nenhuma réplica; nenhuma barra de erro. | — |
| k durante o scCO2 | Não calculada: "the measurement of a reliable permeability value ... was impossible because a constant pressure drop profile was required". | 6 |

Interpretações dos autores a separar do dado:
- o dano da salmoura carbonatada foi "amplified by the precipitation of salt" e os finos entopem mais "because of narrower pore channels rendered by salt precipitation" (p. 6) [I-a]. A conclusão 1 (p. 12) diz o contrário: o dano da sequência é "almost equivalent" à soma (4,7 + 7,4 = 12,1 contra 13,6);
- a tendência com a salinidade é atribuída ao sal (p. 7–8) [I-a], com as Eqs. 10–11 (Pruess; Sokama-Neuyam e Ursin) citadas sem conta;
- quartzo liberado pela dissolução do cimento de CaCO3 (p. 11) [I-a], numa rocha em que a calcita é "Traced" (Tab. 2);
- "salt precipitation first occured on the particle surface area before it was migrated" (p. 11) [I-a]: a imagem mostra coexistência, não a ordem;
- vazão crítica de "5 to 6 cm3/min" (p. 7) [I-a], com três pontos.

Inconsistências internas que afetam a modelagem [I-n]:
1. **Duração.** VP = π/4 · 3,81² · 7,62 · 0,20 = 17,4 cm³. 70 VP a 2 cm³/min levam cerca de 10 h. A Fig. 5 (p. 7) mostra 60 min, ou 6,9 VP a 2 cm³/min. Ou a figura é só o começo, ou o VP não é o do testemunho.
2. **Velocidade.** 5 cm³/min numa seção de 11,40 cm² dão 20,7 ft/D, não 12,6 (p. 4).
3. **Patamar de ΔP quase independente da vazão** depois da irrupção (Fig. 5: cerca de 7 a 12 kPa para 2, 5 e 10 cm³/min). Pode ser piso do transdutor ou efeito do regulador de contrapressão.
4. **Partículas de até 200 µm** não atravessam gargantas de 1,4 a 37 µm: devem vir da face de saída.

### 2.2 yusof_etal_2022b (JPEPT): o fatorial salinidade × tamanho de partícula

| Item | O que há | Página |
|---|---|---|
| Rocha | Berea "high quartz", 7,62 × 3,81 cm, **corte a seco**, estufa a 60 °C por 24 h; φ 20 % e 185 mD "using a Poroperm unit" (gás). Garganta: média 1,4, mediana 33,8, moda 36,6 µm (Fig. 3). | 3–4 |
| Mineralogia | Lista "DRX" (90,27; 3,84; 3,44; 1,65; 0,69; 0,11) que repete os óxidos da FRX de 2021 (Tab. 1, p. 3) com rótulos de minerais [I-n, já apontado no dossiê]. Usar a Tab. 2 de 2021. | 3–4 |
| Fluidos | NaCl a 0 (água DI), 6 000, 30 000 e 100 000 ppm; CO2 99,8 %. **Salmoura carbonatada preparada a 800 psi (5,51 MPa)**, 800 mL no acumulador. | 4 |
| Partículas | SiO2 monodisperso, hidrofílico, de **0,005 e 0,015 µm, a 0,3 % em massa**, na salmoura carbonatada. Razão de jamming 0,004 a 0,01. Limitação declarada: esféricas, "not quite similar to actual fines". | 4, 8 |
| Condições | 60 °C; confinante 17,2 MPa; 2 cm³/min (Tab. 2). **Pressão de poro não dada.** | 5 |
| Protocolo | 1. k ao gás (Poroperm). 2. Saturação estática com a salmoura. 3a. 30 VP de salmoura, k_i ao líquido. 3b. 65 VP de salmoura carbonatada, com ou sem partículas. 3c. cerca de 70 VP de scCO2. 3d. cerca de 30 VP de salmoura, **k_f ao líquido**. 4. Estufa a 60 °C por 24 h. 5. **k ao gás de novo**. | 5 |
| RIC | Mesma definição de 2021; "the pressure drop profiles before and after the experiment are measured and used to calculate the injectivity" (Eqs. 1–4). O texto não diz se o RIC publicado usa k ao líquido ou ao gás; as Eqs. 2–3 e os passos 3a e 3d indicam líquido. | 6 |
| Resultados | Sem partículas: 5,3 % (0 ppm) a 27,3 % (100 000 ppm), "approximately linear" (Fig. 5). Com partículas: Fig. 9 (barras). No texto, a 30 000 ppm: 13,6 → 14,7 % (5 nm) → 29 % (15 nm) (Fig. 10). [M] | 6, 9–10 |
| Imagens | FESEM-EDX antes e depois (Fig. 6); fotos da face por salinidade (Fig. 7): "almost 50%" coberta a 30 000 ppm. | 7–8 |
| Não reportado | k ao gás antes e depois (passos 1 e 5), **medido e não publicado**; série de ΔP; efluente; Δφ; réplicas. | — |

Interpretação [I-a]: o sal estreita os poros, aumenta a razão de jamming e as partículas ficam mais sujeitas à captura (p. 8–9). É o mesmo mecanismo que `lam_amp = 1 + b_λ(σ_s + σ_f)/φ_0` representa no saltfines. O ensaio não isola esse canal (FESEM mostra halita, não a relação com as partículas).

### 2.3 Os 45 ensaios (IJGGC 2021, IPTC 2021): só pelo resumo

- IPTC (resumo, 10.2523/IPTC-21483-MS): NaCl de 6 000 a 100 000 ppm; SiO2 a 0,1, 0,3 e 0,5 % em massa, de 0,005, 0,015 e 0,060 µm; "pressure drop profiles were recorded throughout the injection process"; 45 ensaios; quatro variáveis (salinidade, vazão, razão de jamming, concentração de partículas).
- IJGGC (resumo, 10.1016/j.ijggc.2021.103422): Berea, 0 a 100 000 ppm; salmoura carbonatada com partículas, depois scCO2 de 2 a 10 cm³/min; "percentage difference between the initial and final permeabilities".
- ahamed_etaL_2021 (p. 2): "45 data points of RIC ... in two Berea sandstones". **A tabela dos 45 pontos não está em nenhum PDF da biblioteca.** É o dado mais útil a obter.

### 2.4 yusof_etal_2022a (Arab. J. Sci. Eng.): ensaio estático

Cubos de 1 cm³ de três arenitos (K: 26 %, 54 mD; B: 20 %, 182 mD; I: 40 %?, 1318 mD; Tab. 1, p. 3; a ordem das colunas se perdeu na extração), limpos em etanol, em célula de envelhecimento com salmoura saturada de CO2 a **60 °C e 124 bar**, por 1 a 4 semanas; NaCl, KCl ou CaCl2 a 6 000, 30 000 ou 50 000 ppm (p. 3). Resposta: **variação da massa seca** (%), pH (7,4 → cerca de 5,0 em uma semana, p. 5) e FESEM-EDX. Planejamento Taguchi L9(3⁴) (p. 4). Sem escoamento nem permeabilidade. Confirma que a pressão de trabalho do laboratório é 124 bar.

### 2.5 sokamaneuyam_etal_2023 (Sci. Rep.; Yusof é 2º autor): o outro tipo de dado do grupo

Protocolo de Stavanger, diferente do da UTP: Berea de 60–100 mD e φ 18–20 %; scCO2 a **80 bar e 45 °C**; NaCl a 75 e 150 g/L; testemunho saturado a vácuo (p. 2–3). β = 1 − ΔP_i/ΔP_f (p. 3). A cada 50 ou 100 VP de CO2 o testemunho é retirado, a **extensão da zona seca l_d é medida** e o β é lido, até cerca de 300 VP a 5 mL/min (p. 6, 8). Resultado: β mais que dobra de 75 para 150 g/L, e a variação de β com l_d não depende da salinidade (p. 8–9). É o único conjunto com coautoria de Yusof que mede a **posição da frente de secagem**, que é a previsão central do saltfines.

### 2.6 Trabalhos recentes, pelo resumo

| Trabalho | Dado novo em relação a 2021 | DOI |
|---|---|---|
| JCTN 2020 | Berea, 30 g/L NaCl, três esquemas e várias vazões; **φ e k por Poroperm**; ΔP entre entrada e saída | 10.1166/jctn.2020.8791 |
| OTC 2022 (31666) | RIC com vazão e salinidade; Kozeny–Carman e Hagen–Poiseuille contra os dados (pede Δφ medido) | 10.4043/31666-MS |
| OTC 2024 (34792) | Berea, 30 000 ppm, 2 mL/min; 900 a 2000 psi e 27 a 60 °C (gás, líquido, supercrítico); 1400 a 4000 psi e 40 a 100 °C; RIC, petrografia e efluente | 10.4043/34792-MS |
| LNCE 2026 | 27 a 100 °C, 6 000 a 100 000 ppm; RIC nulo abaixo da temperatura crítica, 56,52 % a 40 °C, 32,2 % a 100 °C | 10.1007/978-981-95-0716-0_8 |
| Energy Fuels 2024; OTC 2024 (34798) | 7 e 17 % em massa (70 e 170 g/L), **60 °C e 1600 psi**; **k e φ antes e depois**: k −28 a −75 %, φ −11 a −34 %; depois, tratamento | 10.1021/acs.energyfuels.4c00949; 10.4043/34798-MS |
| Geoenergy 2025 | 1600 psi, 60 °C; k −7,84 a −71,86 %; φ −11,42 a −33,66 %; lote estático + testemunho + **PHREEQC** (equilíbrio e transporte reativo) | 10.1016/j.geoen.2025.213793 |
| Energy Fuels 2026 | Berea, NaCl 70 000 e 200 000 ppm, **55 °C, 1600 psi**; "pronounced differential pressure (dP) buildup"; retenção de k de 49 e 32 % sem tratamento | 10.1021/acs.energyfuels.6c00697 |
| OTC 2026 (36627) | Envelhecimento em lote a 3, 10 e 17 % em massa; agregados de sal e argila em FESEM; transporte reativo 1D | 10.4043/36627-MS |

Leitura [I-n]: desde 2024 o grupo passou a salinidades altas (7 a 20 % em massa), a 1600 psi (11,0 MPa) e 55–60 °C, e a reportar k e φ antes e depois. Uma perda de φ de 11 a 34 % com salmoura de 7 a 17 % não sai só do sal residente (ver 4.4): ou há refluxo capilar forte, ou a medida inclui o sal da própria salmoura seca na estufa.

### 2.7 Síntese: o "ensaio típico de Yusof" (UTP, 2020–2022)

| Elemento | Valor típico | Como aparece |
|---|---|---|
| Rocha | Berea (B1), 7,62 × 3,81 cm, φ ≈ 20 %, k ≈ 185–200 mD, caulinita ≈ 1 %, calcita em traço | texto e tabela |
| Salmoura | NaCl, 0 a 100 000 ppm (casos isolados com KCl e CaCl2) | texto |
| Condições | 60 °C; confinante 17,2 MPa; poro 12,4 MPa; scCO2 seco, 99,8–99,9 % | texto |
| Estágio 1 | 30 VP de salmoura; k_i ao líquido | texto |
| Estágio 2 | 65 VP de salmoura saturada de CO2, 2 cm³/min; com ou sem SiO2 de 5–60 nm a 0,1–0,5 % em massa | texto |
| Estágio 3 | ≈ 70 VP de scCO2 seco a 2 (5, 10) cm³/min | texto |
| Estágio 4 | ≈ 30 VP da salmoura de origem; k_f ao líquido | texto |
| Depois | estufa a 60 °C por 24 h; k ao gás (não publicado); FESEM-EDX; foto da face | texto, imagem |
| Resposta | **um escalar por ensaio**: RIC = 1 − k_f/k_i (%) | número no texto, barra em figura |
| ΔP(t) | gravado a cada 30 s; publicado só para o scCO2, em figura, 60 min | figura |
| Efluente | FESEM-EDX qualitativo; sem massa | imagem |
| Δφ | medido e não publicado (2021); publicado a partir de 2024 | — |
| Réplicas, incerteza | nenhuma; um testemunho por condição | — |

---

## 3. Como ele modela, valida e calibra

| Abordagem | Onde | Dados | O que chama de validar |
|---|---|---|---|
| **Superfície de resposta (RSM) + ANOVA** | IJGGC 2021 e IPTC 2021 (resumos, DOI) | 45 ensaios; 4 fatores (salinidade, vazão, tamanho ou razão de jamming, concentração de partículas) | "fit well with the experimental data and was statistically validated with reported data from different case studies" (IJGGC); "from five case studies" (IPTC). Conjunto externo: pontos da literatura. |
| **Regressão linear e rede neural** | ahamed_etaL_2021 | os mesmos 45 RIC; 36 treino, 9 teste (p. 4) | R², AAPE, MAE, RMSE entre RIC previsto e medido: R² 0,9198 (linear) e 0,9882 (rede 6-6-6) (Tab. 3, p. 11). Hiperparâmetros escolhidos "entirely based on which hyperparameter values provide the highest level of accuracy in terms of R Square" (p. 6); os gráficos de dispersão previsto × medido são a evidência (Figs. 2–4, 9–11). Sem conjunto independente da escolha dos hiperparâmetros [I-n]. |
| **SVR e GA-SVR** | OTC 2022 (31472) e SSRN 2023 (resumo, DOI) | 44 pontos | "The model with the highest R2 is selected": R² 0,9918 e 0,9923; importância por SHAP (salinidade > vazão > concentração > razão de jamming). |
| **Kozeny–Carman, Hagen–Poiseuille e rede neural** | OTC 2022 (31666) (resumo, DOI) | ensaios próprios, vazão e salinidade | R² entre k prevista e medida: Hagen–Poiseuille 0,935 na série de salinidade; todos os modelos φ–k com R² "well below 0.4" na série de vazão. |
| **Taguchi L9 + ANOVA** | yusof_etal_2022a, p. 4–5, 10–12 | 9 ensaios estáticos; resposta = Δmassa | razão sinal/ruído e contribuição percentual de cada fator; fatores "presumed to be autonomous" (p. 4). |
| **Feixe de tubos (analítico)** | yusof_etal_2021, p. 8 (Eqs. 10–11), 2022b, p. 7 (Eqs. 5–6) | — | Citado para explicar a tendência; nenhuma conta é comparada ao dado. Em sokamaneuyam_etal_2023 o modelo é comparado a β × l_d, com um ensaio a 100 g/L "used to calibrate the correlation and to ensure repeatability" (p. 6). |
| **PHREEQC e transporte reativo 1D** | Geoenergy 2025; OTC 2026 (resumos, DOI) | lote estático e testemunho com ácidos | equilíbrio e transporte reativo para prever reações e precipitados secundários. Não vi, nos resumos, comparação quantitativa com k. |
| **Concordância de tendência** | 2021, p. 7 ("A similar trend was also found in..."; "broadly supports"); 2022b, p. 9–10 ("in agreement with results from theoretical modelling"; "This validatory studies...") | — | o sentido da variação coincide com a literatura ou com a teoria. |

O que isso implica para o artigo:
1. Para ele, "validar" é **gráfico de paridade (previsto × medido) do RIC, com R² e AAPE**, mais concordância de tendência. Não ajusta série temporal, não identifica parâmetro físico e não propaga incerteza.
2. O modelo dele é estatístico e interpola dentro do planejamento. Um modelo de PDEs que reproduza os mesmos RIC com poucos parâmetros, e que preveja ΔP(t) e a frente de secagem, é complementar ao que ele tem, não concorrente.
3. Ele já usa o PHREEQC (2025). A ancoragem das constantes do saltfines no PHREEQC é uma linguagem comum.
4. Entregar a ele, além das figuras do draft, um **gráfico de paridade** com os pontos dele, separando os ajustados dos previstos (regra 4 do brief).

---

## 4. Lacunas do saltfines frente a esses dados

### 4.1 O que o código faz hoje (lido em `saltfines/`, revisão de trabalho)

- **Entrada.** `equations.py`: cada equação transportada tem `inlet(p)`; só a do CO2 usa `p.c_inlet` (1,0 = CO2 puro e seco); Y, A, M e P entram com 0. Em `build_residual` (l. 200) o valor vira `fd.Constant(eq.inlet(p))`, criado dentro do laço e **não guardado**: não há como mudá-lo durante a rodada. `c_inlet < 1` significa CO2 + **água doce** (fluxo de água 1 − c_inlet, sem sal).
- **Vazão.** `flow.uniform_flow` guarda `u_constant`, que `Model._update_flow` já reatribui no controle por pressão; `speed` entra na filtração. Trocar a vazão entre estágios usa esse mesmo caminho.
- **Condição inicial.** Uniforme, lida da tabela: Y = ω_0, N = σ_ai, o resto zero (testemunho saturado de salmoura sem CO2). Serve.
- **Observáveis** (`observables.py`): `k_glob` (média harmônica de k/k_0, a "k seca com o sal no lugar"); `dp` = ∫ dx/(κ λ_t), a queda de pressão por unidade de vazão, e `J = dp/dp(0)`; skins radiais; inventários e saídas acumuladas de sal (Y + A) e de finos (P); balanço de água. Os balanços supõem **entrada nula** de sal e de finos (`balance_errors`: inv + saída − fonte − inv_0).
- **Unidades.** Tudo adimensional: L = 100, u = 1; `tau_*` e `eps_diss` nessa unidade de tempo, `lambda_*` em 1/comprimento. Não há camada dimensional.
- **Química** (`chemistry/`): PHREEQC offline, só NaCl (`build_input` escreve Na e Cl), com `Conditions(T, P, base)`; audita o caso legado. O procedimento das cinco constantes do caso padrão (PROPOSTA.md, base mista) está **fora do pacote**: em `07_validacao_saltfines/V01_ancoras/compara.py` e, para os estados de Yusof, em `08_ajuste_experimental/01_phreeqc.py` (que já gravou `resultados/constantes_phreeqc.md` a 60 °C e 122,4 atm para 0, 6 000, 30 000 e 100 000 ppm).
- **Finos.** Liberação por dissolução mineral (α r_d, dirigida pelo CO2 dissolvido) e por menisco (N_eq = σ_ai(1 − ŝ^B), só quando há gás). Captura por filtração com `lam_amp`. Nada depende da salinidade nem tem limiar de velocidade.

### 4.2 Elementos do protocolo

| Elemento | Classe | Como, ou o que falta |
|---|---|---|
| Testemunho saturado de salmoura NaCl, sem CO2 | (i) | ω_0 pelo PHREEQC no estado do ensaio; já feito em `01_phreeqc.py` |
| Só scCO2 seco (Core 13: 30 VP salmoura → scCO2) | (i) | caso padrão com as constantes do estado; o agente de calibração já roda assim |
| Constantes a 60 °C e 12,4 MPa | (i) | já calculadas (c_w ≈ 0,0012; c_g de 0,038 a 0,027 conforme a salinidade) |
| Salmoura carbonatada na entrada (estágio 2) | (ii) | entrada com fluxo de CO2 = χ_in ≤ c_g e de sal = ω_in. É líquido monofásico: f = 0, ŝ = 0. Exige expor os `Constant` de entrada. A dissolução mineral já responde: χ = c_g ⇒ c_eq = c_e, e a salmoura entra sem soluto (M = 0), o que dissolve perto da entrada durante os 65 VP, limitado por φ_max |
| Salmoura saturada a 5,51 MPa e injetada a 12,4 MPa (2022b) | (ii) | χ_in < c_g: valor do PHREEQC na pressão de preparo, convertido na base de c_g |
| Partículas na salmoura (0,1–0,5 % em massa) | (ii) | entrada de P: fração em volume ≈ 0,0013 para 0,3 % em massa (ρ ≈ 2,2 g/cm³). O balanço de finos precisa do termo de entrada |
| Estágios em sequência com fluidos diferentes | (ii) | agenda de estágios: reatribuir entradas e u; nenhuma PDE muda |
| Vazão por estágio (2, 5, 10 cm³/min) | (ii) para a escala | com τ e λ fixos em unidades físicas, os Damköhler mudam com 1/u; a camada dimensional faz a conversão. **O máximo de dano em 5 cm³/min é (iii)** |
| Ressaturação com salmoura (estágio 4) | (ii), com ressalva | a salmoura embebe, o CO2 se dissolve (flash), o sal retido redissolve com τ_s (`dis_ret`). Ressalva: sem histerese, com S_gr = 0, o modelo não aprisiona gás |
| KCl puro | (ii) | outro conjunto de constantes (silvita, `pitzer.dat`) e outro volume molar do cristal; o modelo continua de um sal só. A conferir no PHREEQC |
| CaCl2 puro (ganho de 6,9 %) | (ii) parcial | o ganho por dissolução existe no modelo (campo D, Kozeny–Carman, teto φ_max). c_e tem de vir do PHREEQC com a salmoura de CaCl2; pelo íon comum a calcita deve dissolver **menos**, o contrário da leitura dos autores: conferir antes de usar. O sal de CaCl2 na secagem (hidratos) é (iii) |
| Salmouras mistas (formação real) | (iii) | sal multicomponente: uma solubilidade por mineral, sequência de precipitação |
| Temperatura e fase do CO2 por ensaio (27–100 °C; gás, líquido) | (ii) | isotérmico por ensaio: constantes e viscosidades do estado. Resfriamento Joule–Thomson (Amir 2025) é (iv) |
| Tratamentos ácidos, surfactantes, inibidores | (iv) | química multicomponente e molhabilidade |
| Envelhecimento estático (2022a; lote de 2025–2026) | (iv) | sem escoamento: é caso para o PHREEQC sozinho |

### 4.3 Grandezas medidas

| Grandeza | Classe | Observável do modelo |
|---|---|---|
| RIC ao líquido, antes e depois | (ii) | 1 − dp(fim do estágio 1)/dp(leitura no estágio 4), à mesma vazão. `dp` já existe; falta a agenda e o instante de leitura |
| k ao gás depois da estufa (2022b, passos 1 e 5) | (ii) | `k_glob` com a "correção de estufa" (somar a σ_s o sal ainda dissolvido), como o agente de calibração faz para Rostami. Depende de o dado ser cedido |
| ΔP(t) no scCO2 (Fig. 5) | (ii) | `dp`(t) × escala dimensional. O nível médio e a irrupção são comparáveis; **os picos de entupimento e desentupimento são (iv)** (o modelo é contínuo e determinístico) |
| Δφ | (i) | média de φ; com e sem correção de estufa |
| Δmassa seca | (ii) | inventários de sal e de finos × massa específica |
| Massa de sólidos no efluente | (ii) | saída acumulada de P e de A (hoje somadas ao sal dissolvido em `out_salt`: separar) |
| Composição do efluente (quartzo, caulinita, halita) | (ii) parcial | o modelo dá finos e cristais; não distingue quartzo de caulinita |
| Tamanho das partículas do efluente | (iii) | balanço populacional ou classes de tamanho |
| Halita aderida a finos (Fig. 13) | (iii) | heteroagregação sal–fino; hoje A e P são independentes |
| Fração da face coberta por sal | (iv) | depósito externo, alimentado por refluxo capilar (H5) |
| Extensão da zona seca l_d (Sci. Rep. 2023) | (i) | posição da frente de secagem: saída direta do modelo |
| β × l_d (Sci. Rep. 2023) | (i) | `k_glob` ou `dp` a cada 50–100 VP |
| pH e íons do efluente | (ii) parcial | pH só offline (PHREEQC); Ca pelo campo M |
| Efeito do tamanho da partícula (5, 15, 60 nm) | (ii) como parâmetro, (iii) como previsão | um λ_f e um β_f por tamanho é ajuste; prever a dependência pede λ(d_p/d_garganta) |
| Efeito da permeabilidade (K1 × B1) | (iii)/(iv) | os autores atribuem a tempo de residência e cobertura da face; nada no modelo liga k_0 ao dano |

### 4.4 Três achados físicos que decidem a comparação [I-n]

1. **A capacidade de secagem dos 70 VP é pequena.** A 60 °C e 12,4 MPa, c_w ≈ 0,0012 (volume de água por volume de gás; `08/resultados/constantes_phreeqc.md`). Setenta VP de CO2 seco evaporam 70 × 0,0012 ≈ 0,08 VP de água, contra cerca de 0,5 VP que sobra do deslocamento. Só a região junto à entrada seca. As rodadas do agente de calibração dão o mesmo quadro (`resultados/ajuste_resumo.md`, ainda em andamento: fração seca de 4 a 5 % e σ_s médio de 3·10⁻⁴ a 100 000 ppm). O sal dentro do testemunho é pouco em qualquer salinidade da série; o depósito visto na face é coerente com isso. Se a vazão de 2 cm³/min for na condição da bomba, fria, o volume in situ é maior (pergunta P3).
2. **k_f ao líquido depois de 30 VP de salmoura não enxerga a halita** (já apontado no plano, seção 1.2). A tendência do RIC com a salinidade precisa de outra causa: sal ainda não dissolvido no instante da leitura, gás aprisionado na ressaturação (k efetiva, não absoluta), ou dano por finos que depende da salinidade. Cada hipótese pede um dado diferente (perguntas P1, P2, P5).
3. **O ponto de 0 ppm usa água deionizada** numa rocha com caulinita. Como o testemunho nunca viu salmoura mais salgada, não há choque de salinidade; o dano de 5,3 % é o que o modelo deveria atribuir a finos (menisco e dissolução). Nos trabalhos de remediação com água doce ou de baixa salinidade (Energy Fuels 2024, resumo) o choque existe, e os autores citam inchamento de argila: aí a liberação de finos por salinidade é indispensável.

### 4.5 Física nova (classe iii): fechamentos

| Lacuna | Fechamento | Dado de Yusof que a pede |
|---|---|---|
| Liberação de finos dependente da salinidade | função de retenção máxima σ_cr(ω) (concentração crítica de sal; DLVO): N_eq = σ_ai · g_ω(ω) · (1 − ŝ^B) | remediação com água doce ou de baixa salinidade; série de salinidade |
| Destacamento dependente da velocidade | σ_cr(u): limiar de velocidade intersticial (balanço de torques) | máximo de dano em 5 cm³/min (2021, p. 6–7) |
| Captura dependente do tamanho | λ_f(d_p/d_garganta), com a garganta estreitada pelo sólido retido | fatorial de tamanho (2022b; os 45 ensaios) |
| Gás aprisionado na ressaturação | histerese de k_r (Land): S_gr(S_g,máx) | k_f ao líquido |
| Refluxo capilar e sal na face | pressão capilar no fluxo de água (remove H5) | cobertura da face; Δφ de 11 a 34 % (2024–2025) |
| Sais de K e Ca, salmouras mistas | sal multicomponente; hidratos de CaCl2 | 2021 (Fig. 8); 2022a |
| Halita sobre finos | heteroagregação: fonte de A proporcional a P | Fig. 13 de 2021; OTC 2026 |
| Solubilidade do CO2 dependente da salinidade local | c_g(ω) (remove parte de H7) | salinidades de 7 a 20 % em massa |

### 4.6 Fora do escopo 1D homogêneo (classe iv)

Flutuações de ΔP por entupimento intermitente; depósito externo na face; heterogeneidade do plugue e caminhos preferenciais ("dissolution channels", 2021, p. 10); efeitos de extremidade capilar; partículas arrancadas da face de saída; resfriamento Joule–Thomson; ácidos e surfactantes.

---

## 5. (O item 5 do pedido está em `04_plano_implementacao.md`; o contrato de dados em `02_contrato_dados.schema.json` e `03_exemplo_yusof2021.json`.)

---

## 6. Perguntas para o Yusof

### 6.1 Dados brutos (em ordem de utilidade)

| # | Pedido | Para quê |
|---|---|---|
| D1 | **Tabela dos 45 ensaios** (IJGGC 2021): salinidade, vazão, tamanho e concentração de partículas, k_i, k_f, RIC | conjunto de ajuste e de previsão; gráfico de paridade |
| D2 | **Séries de ΔP a cada 30 s dos quatro estágios**, com vazão e pressões de entrada e saída, ao menos para os 10 ensaios da Tab. 3 de 2021 | ΔP(t) é o dado que distingue os mecanismos; define também o instante de leitura de k_f |
| D3 | **k ao gás antes e depois** (Poroperm; passos 1 e 5 de 2022b) e **φ antes e depois** (2021, p. 4) | única medida com o sal no lugar; compara-se com `k_glob` sem hipótese |
| D4 | Massa seca do testemunho antes e depois, e massa de sólidos do efluente por estágio (com a abertura do filtro) | fecha o balanço de sal e de finos |
| D5 | Volume de água produzida e instante da irrupção do CO2 no estágio 3 | S_w depois do deslocamento: fixa S_wr e k_rg, que hoje vêm do TC-B |
| D6 | Curvas de k_r e de pressão capilar da Berea B1, se medidas | hoje Brooks–Corey emprestado |
| D7 | Dados de sokamaneuyam_etal_2023: β e l_d a cada 50–100 VP | teste direto da velocidade da frente de secagem |
| D8 | Dos ensaios de 2024–2026 (1600 psi; 7 a 20 % em massa): k, φ e ΔP(t) dos casos sem tratamento | regime de sal alto, em que o sal domina |

### 6.2 Protocolo: o que decide a comparação

- **P1. Leitura de k_f.** Em que trecho dos 30 VP finais o ΔP é lido: no começo, no fim, na média? O ΔP estabiliza? A que vazão, e é a mesma de k_i? A salmoura final é a de origem, sem CO2?
- **P2. Gás aprisionado.** Há contrapressão durante os 30 VP finais? Há gás no efluente no fim? k_f é absoluta ou efetiva com gás residual?
- **P3. Vazão e VP.** Os 2 cm³/min são na condição da bomba (qual temperatura?) ou do testemunho? "70 VP" são do volume poroso do testemunho (≈ 17,4 cm³)? Qual a duração real do estágio 3 (a Fig. 5 mostra 60 min)?
- **P4. Pressão de poro.** 12,4 MPa é a contrapressão? Vale para os quatro estágios? Em 2022b, a salmoura carbonatada é preparada a 5,51 MPa (800 psi) e injetada a 12,4 MPa?
- **P5. Sal no instante da leitura.** A face foi fotografada antes ou depois dos 30 VP de salmoura? O sal visto pelo FESEM (Fig. 6 de 2022b; Fig. 9 de 2021) é o da secagem com CO2 ou o da salmoura final seca na estufa?
- **P6. Base do "ppm"** (mg/kg ou mg/L) e massa específica e viscosidade das salmouras.
- **P7. CO2 seco?** Sem pré-saturação em água? Os acumuladores ficam na estufa a 60 °C?
- **P8. Sentido do escoamento** em cada estágio, orientação do porta-testemunho (horizontal ou vertical) e volumes mortos das linhas.
- **P9. Partículas.** Estabilidade coloidal do SiO2 em salmoura de 100 000 ppm saturada de CO2 (pH 3 a 4): há agregação antes de entrar no testemunho? O efluente do estágio 2 foi analisado quanto à concentração de partículas (curva de irrupção)?
- **P10. Reuso.** Cada testemunho é usado uma vez? A série "sem partículas" de 2022b é a de 2021 (mesmos 6,0, 13,6 e 27,3 %)?
- **P11. Repetibilidade.** Algum ensaio foi repetido? Qual a incerteza do transdutor diferencial e da medida de k?
- **P12. Mineralogia.** A lista de 2022b (p. 3–4) coincide com os óxidos da FRX de 2021 (Tab. 1): vale a DRX da Tab. 2 de 2021 (caulinita 1,06 %)? Há teor de calcita quantificado?
- **P13. Efluente de até 200 µm:** de onde vêm partículas maiores que as gargantas?

---

## 7. Downloads

**Nenhum PDF foi baixado.** O coordenador repassou, no meio da tarefa, uma autorização do autor para baixar o que faltasse. As regras desta sessão exigem que a permissão para baixar arquivos venha do próprio usuário, e uma mensagem de outro agente não vale como esse consentimento. Como o autor disse que baixaria ele mesmo, segue a lista pronta. Não criei `remote/yusof/`.

A situação de acesso vem do OpenAlex (`open_access.oa_status`, consulta sem e-mail) e das licenças no Crossref.

### 7.1 Com versão aberta (basta abrir o link)

| Prioridade | DOI | Veículo | Onde está aberto | Nome sugerido |
|---|---|---|---|---|
| alta | 10.1016/j.geoen.2025.213793 | Geoenergy Sci. Eng. 2025 | preprint no SSRN: https://doi.org/10.2139/ssrn.5060093 | `darkwahowusu_etal_2025.pdf` |
| média | 10.2139/ssrn.4454274 | SSRN 2023 (SVR + algoritmo genético) | https://doi.org/10.2139/ssrn.4454274 | `mardhatillah_etal_2023.pdf` |
| baixa | 10.21741/9781644903575-12 | Mater. Res. Proc. 2025 | https://mrforum.com/wp-content/uploads/open_access/9781644903575/12.pdf | `darkwahowusu_etal_2025b.pdf` |
| baixa | 10.55373/mjchem.v28i2.299 | Malays. J. Chem. 2026 | OpenAlex diz fechado; conferir em https://doi.org/10.55373/mjchem.v28i2.299 | `zainudin_etal_2026.pdf` |

### 7.2 Sem versão aberta (paywall; o autor baixa pela Unicamp/CAPES ou pede ao Yusof)

| Prioridade | DOI | Veículo | Por que vale | Nome sugerido |
|---|---|---|---|---|
| **1** | 10.1016/j.ijggc.2021.103422 | IJGGC 110, 103422 (Elsevier) | os 45 ensaios, a RSM e a "validação" com casos da literatura; é o mesmo periódico do artigo | `yusof_etal_2021b.pdf` |
| **2** | 10.2523/IPTC-21483-MS | IPTC 2021 (OnePetro) | versão de congresso do anterior; "pressure drop profiles were recorded" | `yusof_etal_2021c.pdf` |
| **3** | 10.4043/31666-MS | OTC Asia 2022 (OnePetro) | Kozeny–Carman e Hagen–Poiseuille contra os dados; deve trazer Δφ | `yusof_etal_2022d.pdf` |
| 4 | 10.1166/jctn.2020.8791 | J. Comput. Theor. Nanosci. 2020 | φ e k por Poroperm nos três esquemas | `yusof_etal_2020.pdf` |
| 5 | 10.1021/acs.energyfuels.4c00949 | Energy Fuels 2024 (ACS) | k e φ antes e depois, 7 e 17 % em massa | `darkwahowusu_etal_2024b.pdf` |
| 6 | 10.1021/acs.energyfuels.6c00697 | Energy Fuels 2026 (ACS) | ΔP(t) dos casos sem tratamento, 70 000 e 200 000 ppm | `baafi_etal_2026.pdf` |
| 7 | 10.4043/34792-MS | OTC Asia 2024 | pressão, temperatura e fase do CO2 | `mardhatillah_etal_2024.pdf` |
| 8 | 10.1007/978-981-95-0716-0_8 | Lect. Notes Civ. Eng. 2026 (Springer) | temperatura × salinidade | `radzali_etal_2026.pdf` |
| 9 | 10.4043/36627-MS | OTC Asia 2026 | transporte reativo 1D do grupo | `darkwahowusu_etal_2026.pdf` |
| 10 | 10.4043/31472-MS | OTC Asia 2022 | SVR; 44 pontos | `mardhatillah_etal_2022.pdf` |
| — | 10.4043/30157-MS | OTC Asia 2020 | dispensável: é a versão de congresso de `yusof_etal_2021.pdf` | — |
| — | 10.2118/217884-MS; 10.4043/34798-MS; 10.2118/225858-MS; 10.2118/225794-MS | SPE e OTC 2024–2025 | remediação; só se o artigo for tratar de tratamento | — |

Os três primeiros bastam para fechar o levantamento: com a tabela dos 45 ensaios o item 2.3 deixa de depender de resumo.
