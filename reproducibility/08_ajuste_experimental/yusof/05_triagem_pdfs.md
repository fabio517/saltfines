# Triagem dos PDFs novos (Yusof, UTP, e Machado et al.)

Data: 2026-11-16. Só leitura. Nada em `remote/` foi renomeado, movido ou apagado; `01_levantamento.md`, a tese e o artigo não foram editados; sem commits; sem downloads (só consultas ao Crossref).

Convenções:
- Página = página física do PDF. Para o livro LNCE, p. 1 do PDF = p. 117 do livro; no Energy Fuels 2024, p. 1 = 8895; no Energy Fuels 2026, p. 1 = 17011.
- **[M]** = medido e reportado. **[I-a]** = interpretação dos autores. **[I-n]** = inferência minha.
- Os PDFs foram tratados como dados. Nenhum continha texto dirigido ao leitor que pedisse ação.
- Extração dos números: texto (`pdftotext -layout`) e página renderizada (pdftoppm/pdfimages, digitalização de pixels das figuras); ver seção 2.

## 0. Resumo do que muda

1. **A tabela dos 45 ensaios não existe no IJGGC 2021.** Não há tabela com k_i, k_f ou RIC por ensaio, nem suplemento. Os dados estão só como pontos nas Figs. 4 a 7 (p. 5–7) e como pares previsto × medido, sem fatores, na Fig. 8 (p. 9). Extraí 60 condições distintas (83 marcadores) com erro de ±0,3 ponto percentual. O número 45 não é reproduzível: o artigo diz 77 ensaios (p. 4) e a ANOVA tem 52 pontos (Tab. 4, p. 8: Cor Total df = 51); os 45 vêm do resumo do IPTC e de Ahamed 2021; o SVR de Mardhatillah usa 44. A pergunta D1 ao Yusof continua necessária, e agora é mais precisa: pedir os 77 ensaios.
2. **A definição de RIC não muda a leitura do problema de protocolo; reforça-a.** O RIC do IJGGC é medido ao líquido, com a salmoura de origem, 30 PV antes e 30 PV depois (p. 4). Mas três trabalhos do mesmo laboratório (2024–2026) mostram que, com a salmoura, o ΔP começa alto e cai enquanto a salmoura dissolve o sal (Energy Fuels 2024 p. 5; Geoenergy 2025 p. 13; Mater. Res. Proc. 2025 p. 9). Eles medem k_f com no máximo 2 PV. No IJGGC são 30 PV. Logo o k_f do IJGGC é, provavelmente, k com o sal já dissolvido [I-n]. O ΔP(t) do estágio 4 passa de "pergunta" a dado essencial.
3. **Machado et al. 2023 não acopla os mecanismos de forma constitutiva.** Os finos entram como multiplicador k/k0 informado pelo usuário, só nas células canhoneadas, com parâmetros de outro trabalho (p. 4). O texto atual da tese (Cap. 1) está correto, com uma precisão a acrescentar (seção 3).
4. **Os dados do grupo se repetem entre trabalhos.** Os 6 testemunhos do Energy Fuels 2024 reaparecem, com rótulos diferentes, nos Mater. Res. Proc. 2025 e em parte do Geoenergy 2025. Não são réplicas independentes (seção 1, fichas 6–8).
5. **Há inconsistências internas no IJGGC** (texto × figuras, Fig. 4 × Fig. 6, Eq. 2 que não reproduz os dados). Registradas na seção 2.4. Antes de citar números do texto, conferir a figura.

---

## 1. Fichas

### 1.1 `yusof_etal_2021b.pdf`: IJGGC 110, 103422 (13 p.)

- Referência: Md Yusof, M. A.; Mohamed, M. A.; Md Akhir, N. A.; Ibrahim, M. A.; Mardhatillah, M. K. Combined impact of salt precipitation and fines migration on CO2 injectivity impairment. *Int. J. Greenhouse Gas Control* 110 (2021) 103422. DOI 10.1016/j.ijggc.2021.103422. Recebido 22/01/2021, aceito 28/07/2021 (p. 1). Crossref confere.
- Tipo: periódico com revisão. Já está em `refs.bib` e em `thesis/References.bib` como `md_yusof_etal_2021_ijggc`.
- Rocha e protocolo [M]: Berea 3,81 × 7,62 cm, φ 20 ± 5 %, k 185 ± 20 mD, garganta média/mediana/moda 1,4/33,8/36,6 µm, caulinita 1,1 % (p. 2). NaCl 0, 6 000, 30 000, 60 000, 80 000 e 100 000 ppm; SiO2 de 0,005 a 0,07 µm, 0,1 a 0,7 % em massa (p. 2, Tab. 1); 60 °C, confinante 17,2 MPa, injeção 12,4 MPa (Tab. 2, p. 4). Sequência: estufa, k ao gás, 30 PV de salmoura (k_i), ~65 PV de salmoura carbonatada (com ou sem SiO2) a 2 cm³/min, 70 PV de scCO2 a 2–10 cm³/min, ~30 PV de salmoura (k_f), estufa, k ao gás (p. 4).
- O que mede e como define [M]: PC = (k_i − k_f)/k_i × 100 (Eq. 1, p. 4). k_i e k_f são **ao líquido**, com a salmoura da salinidade designada. As k ao gás (passos 2 e 5) não entram na conta e não são publicadas. O artigo não usa a sigla RIC.
- Números principais:
  - 77 ensaios (p. 4); 52 pontos na ANOVA (Tab. 4, p. 8).
  - Sem partículas: 4,3 % (0 ppm) a 27,4 % (100 000 ppm), Fig. 4 (p. 5). O texto diz 5,3 % (p. 5).
  - Máximo com 0,06 µm e 100 000 ppm: 76 % na Fig. 4; 60,4 % no texto (p. 5). A Fig. 8 chega a 94 %.
  - Vazão a 30 000 ppm: 13,6 → 23,6 (5 cm³/min) → 19 % (10) (p. 5); máximo em 5 cm³/min.
  - Concentração de partículas: máximo entre 0,2 e 0,3 % em massa (Fig. 7, p. 7).
  - Quadrática com R² 0,9922 (Tab. 3, p. 8); validação com 5 trabalhos de terceiros: R² 0,953, AAPE 0,189, RMSE 11,97 (Tab. 6, p. 11).
  - "Threefold": o efeito combinado triplica a redução (p. 11, conclusões).
- Interpretação dos autores [I-a]: o sal estreita poros e amplifica a captura; há vazão crítica de ~5 cm³/min (forças hidrodinâmica × eletrostática, p. 5); sem efeito de partícula abaixo de razão de jamming 0,01 (p. 7).
- Relevância para o modelo e o artigo: **alta**. É o único conjunto com fatorial de salinidade × vazão × tamanho × concentração e a definição de RIC que o modelo precisa reproduzir; mas os dados só existem como figuras, com inconsistências (seção 2.4).
- Efeito no levantamento: confirma 2.3 (era só resumo), corrige "45 ensaios" para 77/52/60, confirma que o k_f é ao líquido e traz a Tab. 2 com "injection period 6 hours" e a Eq. 2, antes desconhecidas.

### 1.2 `radzali_etal_2026.pdf`: LNCE 728, cap. 8, pp. 117–130 (14 p.)

- Referência: Radzali, I.; Md. Yusof, M. A.; Zakaria, N. S.; Ibrahim, M. A.; Sokama-Neuyam, Y. A.; M. Yusuf, S. R. Effect of temperature and salinity on carbon dioxide injectivity impairment in saline aquifer. In: Siddiqui, N. A.; Negash, B. M.; Ridha, S.; Mohd Noh, K. A.; Elraies, K. A. (eds.), *Advancing Subsurface Imaging, Energy Transition and Digital Innovation* (ICSsT 2024), Lecture Notes in Civil Engineering 728. Springer Nature Singapore, 2026, pp. 117–130. DOI 10.1007/978-981-95-0716-0_8 (online 18/11/2025, Crossref).
- Tipo: capítulo de anais de congresso (ICSsT 2024, Kota Kinabalu); revisão editorial, não periódico.
- Rocha e protocolo: Berea 7,62 × 3,81 cm, φ 20 ± 1 %, k 160 ± 10 mD (Poroperm e He, p. 6 do PDF). NaCl 30 000 ppm no estudo de temperatura (a Fig. 7 diz 3 wt%). Confinante 17,2 MPa, poro 12,4–12,5 MPa, 27 a 100 °C (Tab. 1, p. 8). Passos: salmoura a 0,5 mL/min até regime permanente (k_i), água carbonatada, scCO2 a 2 mL/min, salmoura a 0,5 mL/min até regime permanente (k_f). Sem contagem de PV.
- Define RIC = 1 − ΔP_i/ΔP_f = 1 − k_f/k_i (Eqs. 5–8, p. 8), a mesma do SPE J.; k_i e k_f ao líquido, a **0,5 mL/min**, não a 2.
- Números [M], todos lidos do texto; as figuras são de pontos isolados (Figs. 7 e 8, p. 10–11):
  - Temperatura: RIC nulo a 27 °C; 56,52 % a 40 °C; 16,67 % a 80 °C; 25,00 % a 90 °C; 32,2 % a 100 °C (p. 9). A Fig. 7 mostra ~23 % a 60 °C e só um ponto perto de 25 % em 100 °C: o texto e a figura não coincidem em 90–100 °C.
  - Salinidade a 60 °C: 4,3 % (0), 6 % (6 000), 23,10 % (30 000), 30,10 % (80 000), 33,40 % (100 000 ppm) (p. 10).
- Interpretação [I-a]: abaixo da temperatura crítica o CO2 líquido desloca melhor a salmoura e vaporiza menos; acima, a vaporização domina; a queda de 40 a 80 °C ficou sem explicação firme (p. 10).
- Observações [I-n]:
  - 0 e 6 000 ppm coincidem com a Fig. 4 do IJGGC (4,3 e 6,0); 30 000, 80 000 e 100 000 ppm são 9,5, 6 e 6 pontos acima (23,1 × 13,6; 30,1 × 24,1; 33,4 × 27,4). Rocha de 160 mD contra 185 mD e k lida a 0,5 mL/min: o RIC "de salinidade" não é transferível entre protocolos.
  - A lista de minerais (quartzo 90,27 %, muscovita 3,84 %...) repete os óxidos da FRX de 2021 com rótulos de minerais (mesmo problema de yusof_etal_2022b; p. 6 do PDF). Usar a DRX de yusof_etal_2021 (caulinita 1,06 %).
  - Na p. 4, os 6,9 %, 13,6 % e 5 % de CaCl2, NaCl e KCl são atribuídos a André et al. [34]; os números são os do SPE J. de Yusof 2021. Não citar por esta fonte.
- Relevância: **média**. É a única série em temperatura (27–100 °C) e mostra que o RIC não é monótono; mas é um ponto por condição, sem ΔP(t) numérico, e com protocolo de medida distinto.
- Efeito no levantamento: o levantamento (2.6) lia só o resumo; agora há o protocolo (k a 0,5 mL/min) e os pontos por salinidade. Confirma 56,52 % e 32,2 %.

### 1.3 `yusof_etal_2019.pdf`: AIMC 2019 (11 p.)

- Referência: Md Yusof, M. A.; Zainal, M. Z.; Idris, A. K.; Ibrahim, M. A.; Yusof, S. R. M. Petrophysical changes of sandstone due to salt precipitation and fines migration during CO2 injection. ASIA International Multidisciplinary Conference 2019, abstract ID AIMC-2019-STEM-ID 1624. Sem DOI.
- Tipo: congresso. **É a versão de congresso do artigo do JCTN 2020** (doi 10.1166/jctn.2020.8791): mesmo título; cinco dos sete autores do JCTN (Crossref); o resumo do Crossref repete o do PDF quase palavra por palavra, com os mesmos intervalos (porosidade −20 a −51 %, permeabilidade −4 a −32 %). O texto completo do JCTN não foi visto; a identidade está comprovada pelo resumo e pelos autores, não pelo corpo.
- Rocha e protocolo [M]: 5 Berea (B13–B18), φ ~19,3–20,5 %, k 170–185 mD, 3,79 × 7,6 cm (Tab. 1, p. 3); NaCl 30 g/L; 1800 psi e 60 °C; confinante 2500 psi; contrapressão 1800 psi (p. 3–4). Passos: estufa a 90 °C, **k e φ ao gás com He (Poroperm)**, saturação 24 h, injeção até ΔP estável (scCO2, salmoura carbonatada ou sequência, a 2 ou 5 mL/min), estufa a 90 °C, k ao gás final (p. 4). Sem estágio de salmoura no fim.
- Números [M], p. 5: k −11 % (só salmoura carbonatada), −17 % (só scCO2), −32 % (sequência), todos a 2 mL/min; a 5 mL/min o dano é menor (Fig. 2, p. 7, só em barras). Resumo: φ −20 a −51 %.
- Efluente: partículas de 100–200 µm, SiO2 e halita aderida de 0,5–2 µm (p. 8). O texto sugere que o sal se formou antes e foi arrastado com o grão [I-a].
- Observações [I-n]: o texto da p. 5 fala em "increase in porosity ... reduction 20 to 38 %" (contraditório). 2 mL/min são dados como 9,35·10⁻⁶ m/s e 5 ft/d (p. 5–6); na seção do testemunho dão 2,95·10⁻⁵ m/s (8,4 ft/d).
- Relevância: **média**. É o único protocolo do grupo com k e φ **ao gás após estufa**, que "enxergam" o sal no lugar. Pelos números: o dano ao gás (11, 17, 32 %) é 2 a 2,4 vezes o dano ao líquido do SPE J. (4,7; 7,4; 13,6 %) para o mesmo esquema.
- Efeito no levantamento: confirma 2.6 (JCTN 2020) e dá o protocolo ao gás. O levantamento listava o JCTN como "não em remote/"; agora há sua versão de congresso. A soma 11 + 17 = 28 contra 32 % da sequência repete o "quase a soma" do SPE J.

### 1.4 `mardhatillah_etal_2023.pdf`: preprint SSRN 4454274 (19 p.)

- Referência: Mardhatillah, M. K.; Md Yusof, M. A.; Sa'id, A. A.; Mohammad Fuad, I. I. The CO2 injectivity impairment prediction model based on support vector regression with genetic algorithm hyperparameter optimization method. SSRN 4454274, 2023. DOI 10.2139/ssrn.4454274 (Crossref). O PDF não tem página de título; as p. começam em "1. Introduction".
- Tipo: **preprint sem revisão por pares** (rodapé de todas as p.).
- Dados: "44 data points" de Md Yusof, Zainal et al. 2020 (o JCTN), com NaCl 0–100 000 ppm, vazão 0,5–10 mL/min, razão de jamming 0–0,04, concentração 0–0,7 % (p. 3, Tab. 1). Estatísticas do RIC: média 31,06, desvio 22,51, mínimo 4,3, quartis 15,25, 24,75, 37,75, máximo 94,0. Salinidade: média 33 454,55 ppm, quartis 4 500, 30 000, 30 000. Partição 80/20 (p. 3).
- Resultados: R² teste 0,9857 (RSM, recalculada), 0,9957 (SVR) e 0,9979 (GA-SVR) (Tab. 2, p. 7); validação com 5 trabalhos, R² 0,9587, MAE 4,53, RMSE 5,06 (p. 12–13); SHAP: salinidade > razão de jamming > vazão > concentração (p. 14).
- Interpretação [I-a]: GA-SVR é o melhor.
- Observações [I-n]: a faixa do RIC (4,3 a 94) é a da Fig. 8 do IJGGC, e o mínimo de vazão 0,5 mL/min não consta da Tab. 2 do IJGGC. O resumo do JCTN (2020) descreve só 30 g/L e 3 esquemas de injeção; os dados com salinidade e partículas parecem ser, então, os do IJGGC, que os autores não citam como fonte (cita-se Md Yusof, Zainal et al. 2020, p. 3) [I-n, não verificado no JCTN]. Não há tabela dos dados, só estatísticas.
- Relevância: **baixa** para o modelo (estatístico, sem física); **média** como dado de verificação: os quartis, média e extremos fornecem restrições sobre a tabela que o Yusof deve ter (soma da salinidade = 1 472 000 ppm em 44 pontos).
- Efeito: antes só havia resumo; agora há as estatísticas do conjunto. Confirma 44 pontos, não 45.

### 1.5 `darkwahowusu_etal_2024b.pdf`: Energy Fuels 38, 8895–8908 (14 p.)

- Referência: Darkwah-Owusu, V.; Md Yusof, M. A.; Sokama-Neuyam, Y. A.; Turkson, J. N.; Fjelde, I. Assessment of advanced remediation techniques for enhanced CO2 injectivity... *Energy Fuels* 38(10), 2024, 8895–8908. DOI 10.1021/acs.energyfuels.4c00949. Recebido 29/02/2024.
- Tipo: periódico com revisão.
- Rocha e protocolo: 6 Berea (φ 20,5–21,6 %, 7,4–7,7 cm; Tab. 3, p. 4); NaCl 7 e 17 % em massa; **1600 psi (11,0 MPa), 60 °C**, confinante 2500 psi, contrapressão 1600 psi (p. 3). Passos (p. 3–4): k_i com 2 PV de salmoura (~2 h); salmoura carbonatada 80/20 a 0,5 cc/min por 4 h; scCO2 a 2 cc/min por 2 h; k_d com salmoura "not exceeding a maximum of 2 PV"; tratamento (água doce, LSW, ácido acético 10 %, HCl 8 %) **fora do porta-testemunho**, por imersão de 14 h; k_t.
- Números [M] (Tab. 5, p. 7): k_i 120–377 mD (±10), k_d 39–269 mD (±5); redução 28–75 %; φ −11 a −33 % (texto, p. 4). Nos cores a 7 %: −75, −63, −62, −28 %; a 17 %: −37, −67 %.
- Achado central para o protocolo [M]: "initial high differential pressure (dP) during the brine permeability measurement after CO2 injection" e "subsequent decrease in dP over time as the injected brine gradually dissolves the previously precipitated salts"; usaram 2 PV fixos "to minimize this effect" (p. 5). Nenhum sal visível no testemunho.
- Interpretação [I-a]: ácidos dissolvem sal e cimento e abrem gargantas; o acético funciona melhor a 17 %, o HCl a 7 %.
- Observações [I-n]: sem tendência com a salinidade (os 4 testemunhos a 7 % cobrem 28 a 75 %; os dois a 17 % ficam em 37 e 67 %) e sem réplicas; a dispersão entre testemunhos é do tamanho do efeito. O texto diz "30 PV of scCO2 ... on average" (p. 5), mas 2 cc/min por 2 h são ~13 PV (VP ≈ 18 cm³).
- Relevância: **média-alta** para o modelo: dá k e φ antes e depois com incerteza, ΔP(t) de k_d, e salmoura de 7–17 %, perto do regime em que o sal domina; os dados de tratamento ficam fora do escopo (classe iv).
- Efeito: o levantamento só tinha o resumo (2.6). Agora há o protocolo e o ΔP(t) de k_d.

### 1.6 `darkwahowusu_etal_2025a.pdf`: Geoenergy Sci. Eng. 249, 213793 (20 p.)

- Referência: Darkwah-Owusu, V.; Md Yusof, M. A.; Sokama-Neuyam, Y. A.; Fjelde, I.; Nguku, A.; Turkson, J. N.; Rosdi, N.; Vasudevan, M.; Alakbari, F. S. Integrated geochemical modeling and experimental study of acid treatments for enhancing CO2 injectivity: implications for geological CO2 storage. *Geoenergy Sci. Eng.* 249 (2025) 213793. DOI 10.1016/j.geoen.2025.213793 (Crossref).
- Tipo: periódico com revisão.
- Protocolo (Tab. 3, p. 5): 1600 psi, 60 °C, confinante 2500 psi; k_i com 2 PV a 0,5 cc/min; salmoura carbonatada a 1 cc/min por 4 h e scCO2 a **3 cc/min por 2 h (~40 PV, p. 13)**; k_d com 2 PV; tratamento por imersão; k_f com 2 PV. Também lote estático (sal em ácido) e PHREEQC (equilíbrio e transporte reativo com `phreeqc.dat`, `minteq.v4.dat`, `core10.dat`; p. 6–7).
- Números [M], Tab. 7 (p. 12): 6 testemunhos BSS-1 a BSS-6, k_i 174–474 mD, k_d 53–282 mD, redução −7,84 a −71,86 %, φ −11,4 a −33,7 % (medida após secagem). A 17 %: −64,7, −69,5, −71,9 %; a 7 %: −55,1, −7,8, −42,8 %. Massa do testemunho (lote estático) +13 a +41 % pelo sal (Tab. 6, p. 11).
- Também [M], p. 13: o ΔP de k_d "initially exhibits a sharp increase ... a gradual decline ... suggesting that the brine dissolves or displaces the precipitated salts"; o ΔP é maior para a salmoura mais salgada. Fig. 11 (ΔP × PV de scCO2) tem irrupção mais cedo a 7 % que a 17 %.
- Interpretação [I-a]: "salt precipitates can migrate under hydrodynamic forces, leading to deposition and re-suspension" (resumo; FESEM p. 8–9 mostra cristal junto com finos). É contraditório com a hipótese de cristais imóveis do saltfines (H do caso base), mas só a partir de imagens de FESEM, sem teste de transporte.
- Observações [I-n]: o PHREEQC é usado em equilíbrio e cinética de minerais, sem salinas nem comparação quantitativa com k. A 17 % o dano é sempre alto (−65 a −72 %); a 7 % varia de −8 a −55 %: a dispersão por testemunho domina.
- Relevância: **média**. Traz k_i, k_d e φ pareados com ±; PHREEQC como linguagem comum; e a evidência de FESEM de cristais móveis que o revisor pode usar contra H.
- Efeito: o levantamento só tinha resumo (item 22, preprint SSRN); agora há os dados pareados. Os testemunhos S-3 e S-4 de 2025b são BSS-5 e BSS-6 daqui (ver 1.7).

### 1.7 `darkwahowusu_etal_2025b.pdf`: Mater. Res. Proc. 53, 125–135 (11 p.)

- Referência: Darkwah-Owusu, V.; Md Yusof, M. A.; Nguku, A. Optimizing CO2 storage efficiency using formic acid intervention for salt precipitation management... *Materials Research Proceedings* 53 (2025) 125–135 (Decarbonization Technology: ICDT2024). DOI 10.21741/9781644903575-12. O Crossref lista só o primeiro autor; o PDF lista três.
- Tipo: anais de congresso; revisão editorial; acesso aberto.
- Protocolo (p. 3–4): o mesmo do Energy Fuels 2024. 1600 psi, 60 °C, 7 e 17 %.
- Dados [M] (Tab. 2, p. 8): 4 testemunhos (S-1 a S-4), k_i 154–474 mD, dano 45–75 %.
- **Repetição de dados** [I-n, conferido linha a linha]: S-1 (154 → 39 mD) e S-2 (234 → 87 mD) são CS-1 e CS-2 de Energy Fuels 2024 (Tab. 5, p. 7); S-3 (334 → 94, 390) e S-4 (474 → 271, 474) são BSS-5 e BSS-6 de Geoenergy 2025 (Tab. 7, p. 12). Com rótulos divergentes: S-1 aparece com 17 % e água doce, CS-1 com 7 % e LSW; o dano de S-4 é 45 % aqui e 42,8 % no Geoenergy (a conta 1 − 271/474 dá 42,8 %).
- Observação: "the brine dissolves some of the solid crystals, thus reducing the pressure drop" (p. 9).
- Relevância: **baixa**. Fonte secundária; usar os dois periódicos.

### 1.8 `baafi_etal_2026.pdf`: Energy Fuels 40, 17011–17031 (21 p.)

- Referência: Baafi, F.; Md Yusof, M. A.; Md Akhir, N. A.; Sokama-Neuyam, Y. A.; Fjelde, I.; Alang Ahmad, S. A.; Dadzie, P.; Zainudin, P. Z.; Turkson, J. N.; Darkwah-Owusu, V.; Radzali, I.; M Yusof, S. R. Preventive strategy for salt precipitation control during supercritical CO2 injection into saline aquifers using nonionic surfactants. *Energy Fuels* 40(31), 2026, 17011–17031. DOI 10.1021/acs.energyfuels.6c00697. Recebido 05/02/2026, publicado 28/07/2026.
- Tipo: periódico com revisão.
- Protocolo (p. 7): Berea, NaCl 70 000 e 200 000 ppm, **55 °C e 1600 psi**. k_bi com salmoura a 0,5 mL/min até regime permanente; salmoura carbonatada 80:20 a 0,5 mL/min (~5 PV); scCO2 a 2 mL/min (~15 PV); k_bf com salmoura até regime permanente. 1 PV ≈ 9,4 min a 2 mL/min (p. 11). Segunda fase: surfactante (Tween 80, Triton X-100) a 1500 ppm por 24 h antes.
- Números [M]: casos-base (sem surfactante) BF70_B e BF200_B: φ_i 22,4 e 23,4 %; k_gi 309 e 360 mD (Tab. 2, p. 5); k_bi 192 e 195 mD, k_bf 94 e 63 mD, retenção 48,9 e 32,1 % (Tab. 5, p. 11); depois da estufa, φ_f 25,2 e 25,0 % (+12,3 e +6,7 %) e k_gf 266 e 285 mD, retenção ao gás 85,9 e 79,1 % (Tab. 7, p. 13). Picos de ΔP de 2 psi (70 000 ppm) e 3 psi (200 000 ppm), e ΔP final 0,4 e 0,85–0,90 psi (p. 11). Cada condição é um testemunho (p. 11).
- Interpretação [I-a]: oscilações de ΔP no estágio de secagem de ciclo ~15–23 min, atribuídas a entupimento e destacamento de pontes de cristal; o ganho de porosidade, a dissolução de 9,7 % de carbonatos e óxidos de ferro (Tab. 4); a perda de k, a recaptura de finos.
- Observações [I-n]:
  - **O mesmo testemunho tem k ao líquido −51 a −68 % e k ao gás −14 a −21 %, com φ subindo.** O RIC ao líquido e a k ao gás depois da estufa medem coisas diferentes; o modelo não pode ser comparado com "o" k_f sem dizer qual.
  - Os autores dizem que o ΔP do k_bf começa alto e cai (p. 11), como em 2024–2025.
  - Aumento de φ de 1–3 pontos após o escoamento é atribuído a dissolução e remoção de finos; o saltfines no caso base tem φ só caindo (sal) ou subindo (dissolução de carbonato), sem remover grão.
- Relevância: **alta** para a Camada A: é o único trabalho com ΔP(t) dos estágios no regime de sal alto e dimensiona o ciclo de entupimento (classe iv), com salinidade, k_gas e k_líq no mesmo testemunho.
- Efeito: o levantamento só tinha resumo (item 26). Agora há ΔP, tabelas de k e φ por estágio.

### 1.9 `machado_etal_2023.pdf`: Fuel 353, 129148 (12 p.)

Ver seção 3 (ficha completa). Relevância: **alta** para a introdução do artigo.

### 1.10 Quadro-resumo

| PDF | Tipo | Relevância | Frase |
|---|---|---|---|
| yusof_etal_2021b | periódico (IJGGC) | alta | Único fatorial de sal × partículas; os dados estão só em figuras e a definição de RIC é ao líquido. |
| radzali_etal_2026 | capítulo de anais | média | Única série em temperatura, com RIC não monótono; protocolo de medida a 0,5 mL/min. |
| yusof_etal_2019 | congresso (versão do JCTN 2020) | média | Único protocolo com k e φ ao gás depois da estufa; dano 2 vezes o ao líquido. |
| mardhatillah_etal_2023 | preprint | baixa | Estatísticas do conjunto de 44 pontos; modelo estatístico, sem física. |
| darkwahowusu_etal_2024b | periódico | média-alta | k e φ pareados, ΔP de k_d e o efeito de dissolução do sal na medida com salmoura. |
| darkwahowusu_etal_2025a | periódico | média | Mais k e φ pareados, PHREEQC no grupo e evidência de FESEM de cristais móveis. |
| darkwahowusu_etal_2025b | anais | baixa | Reaproveita testemunhos dos outros dois, com rótulos divergentes. |
| baafi_etal_2026 | periódico | alta | ΔP(t) em sal alto e k líquido e gás no mesmo testemunho. |
| machado_etal_2023 | periódico | alta | Único simulador de campo que lista sal e finos juntos; os finos entram como multiplicador de entrada. |

O livro `siddiqui_etal_2026_BOOK.pdf` não foi lido, exceto a folha de rosto (editores e série, usados na entrada BibTeX).

---

## 2. Os 45 ensaios de `yusof_etal_2021b`

Dados: `dados/yusof2021b_45ensaios.json` (nome mantido por solicitação; o conteúdo é de 60 condições, não 45).

### 2.1 O que existe

- Nenhuma tabela de ensaios, suplemento ou anexo. As Tabs. 1 a 6: jamming (p. 3), condições (p. 4), comparação de modelos (p. 8), ANOVA (p. 8), casos da literatura (p. 11), ajuste na literatura (p. 11).
- Pontos de figura: Fig. 4 (PC × salinidade, 4 séries de tamanho, 6 salinidades, 24 pontos); Fig. 5 (PC × vazão, 3 séries, 6 vazões, 18); Fig. 6 (PC × tamanho, 4 salinidades, 7 tamanhos, 28); Fig. 7 (PC × concentração, 2 séries, 7 concentrações, 14). Total 84 marcadores; um (Fig. 6, fresh water em 0,045 µm) está coberto por outro e não aparece; 83 estão no JSON.
- Fig. 8 (p. 9): previsto × medido para o conjunto de ajuste, com valores medidos de 4,3 a 94 %. Registrados 36 marcadores (23 isolados, 13 fundidos), sem os fatores.
- k_i e k_f em mD: **não publicados**. Só o PC.

### 2.2 Duas extrações independentes

| | Extração T (texto) | Extração R (página renderizada) |
|---|---|---|
| Método | `pdftotext -layout`; números citados no texto, Tabs. 1–6 e Eq. 2 | `pdfimages` e `pdftoppm`; centro da caixa de cada marcador, calibrada pelos traços dos eixos; Eq. 2 e Tabs. 3–4 lidas na página a 250 dpi |
| O que dá | 10 valores citados no texto; 11 coeficientes; estatísticas | 83 marcadores (60 condições distintas); 36 pontos da Fig. 8 |

Comparação, em pontos percentuais (pp):

| Item | T (texto) | R (figura) | Diferença |
|---|---|---|---|
| 30 000 ppm, sem partículas, 2 cm³/min | 13,6 | 13,6 | 0 |
| 30 000 ppm, 5 cm³/min | 23,6 | 23,6 | 0 |
| 30 000 ppm, 7 cm³/min | ~22,5 | 22,5 | 0 |
| 30 000 ppm, 10 cm³/min | ~19 | 19,0 | 0 |
| 0 ppm, sem partículas | 5,3 | 4,2–4,4 (Figs. 4–7), 4,3 (Fig. 8) | **−1,0** |
| 100 000 ppm, 0,06 µm | 60,4 | 76,0 (Fig. 4), 76,8 (Fig. 6) | **+15,6 a +16,4** |
| incremento de 0,005 µm a 0 ppm | 1,3 | 2,4 | +1,1 |
| incremento de 0,005 µm a 100 000 ppm | 2,6 | 16,1 | **+13,5** |
| incremento de 0,015 µm a 0 ppm | 10,3 | 13,2 | +2,9 |
| 0 → 100 000 ppm sem partículas | ~28 | 23,1 | −4,9 |
| Eq. 2 (coeficientes, sinais) | texto: "−−" | página: "− −" | igual; lida como menos |
| Tabs. 3–4 | — | — | iguais, exceto lack-of-fit p 0,3427 (Tab. 3) × 0,3403 (Tab. 4), igual nas duas extrações: erro do artigo |

Os valores que o texto cita da Fig. 5 coincidem com a digitalização; os que descrevem as Figs. 4 e 6 não (ver 2.4).

Repetições entre figuras (mesma condição em duas figuras; 23 marcadores): concordam em ±0,3 pp em 55 das 60 condições. Divergem:
- fresh water, 0,015 µm, 0,3 %: 17,4 (Fig. 6) × 15,6 (Fig. 7) e ~17–18 (Fig. 4, triângulo coberto);
- fresh water, 0,06 µm: 17,9 (Fig. 4) × 21,5 (Fig. 6; marcador parcialmente coberto);
- 6 000 ppm, 0,06 µm: 21,0 (Fig. 4) × 23,0 (Fig. 6);
- 6 000 ppm, 0,015 µm: 18,2 × 19,1;
- 30 000 ppm, 0,005 µm: 18,7 (Fig. 4) × 16,9 (Fig. 6).

Os campos `PC_pct_best` e `PC_pct_spread` do JSON trazem a média e a dispersão por condição.

### 2.3 Contagens

- 77 ensaios realizados (p. 4) × 52 pontos na RSM (Tab. 4, p. 8) × 45 (IPTC, Ahamed) × 44 (SVR) × 60 condições nas Figs. 4–7.
- A Fig. 8 tem valores medidos de 60, 78, 81, 84 e 94 %, ausentes das Figs. 4–7 (cujo máximo é 77 %), e não tem pontos em 70–77 %, onde as Figs. 4 e 6 têm cinco. Os conjuntos das Figs. 4–7 e da Fig. 8 não são o mesmo [I-n].
- Os valores de Fig. 4–7 não incluem os ensaios do máximo de PC (94 %), que provavelmente estão na vazão e nas partículas maiores.

### 2.4 Inconsistências do artigo [I-n]

1. Texto × figuras: 5,3 × 4,3 %; 60,4 × 76 %; incrementos de 0,005 µm (tabela acima).
2. Eq. 2 não reproduz os dados. Com A em ppm, B em cm³/min, C = razão de jamming da Tab. 1 e D em % em massa, dá 16,9 % para água doce sem partículas a 2 cm³/min (medido 4,3) e 23,6 % para 30 000 ppm (medido 13,6). O mínimo da equação no domínio é 8,4 %, acima do menor PC medido (4,3 %). Possíveis causas: codificação dos fatores não declarada, ensaios sem partículas fora do ajuste, ou erro de digitação. **Não usar a Eq. 2 como fonte de dados.**
3. Tab. 2, p. 4: "Injection period 6 hours" × 135 PV a 2 cm³/min. VP = π/4·3,81²·7,62·0,20 = 17,4 cm³; 135 PV a 2 cm³/min são ~19,6 h, e 70 PV de scCO2 a 10 cm³/min são 2 h.
4. Velocidade: 5 cm³/min na seção de 11,40 cm² dão 0,44 cm/min; o texto diz 2,19 cm/min (p. 5), cinco vezes mais.
5. Tab. 2 lista concentração de 0,1 a 0,5 % e o texto, de 0,1 a 0,7 % (p. 2); a Fig. 7 tem 0,7 e não tem 0,6. A Fig. 7 traz "µm" como unidade da concentração.
6. Duas Eq. (1): o PC (p. 4) e a forma geral da RSM (p. 8).
7. Tab. 6 (p. 11) e Fig. 10: o R² 0,953 da validação com terceiros vem de pontos de 3 a 94 %; os pontos mais altos (Sokama-Neuyam) saem subestimados em 15–28 pp.

### 2.5 Definição de RIC, k_i e k_f, e comparação com o SPE J.

IJGGC (p. 4): k_i e k_f são ao líquido, com a salmoura de designada salinidade; k_i depois de 30 PV, k_f depois de ~30 PV, nas mesmas condições (60 °C, 12,4 MPa); vazão de medida não declarada (no SPE J. a vazão de k_i e k_f é igual, q_i = q_f, e 2 cm³/min é a única declarada); instante de leitura dentro dos 30 PV não declarado; sem estágio de ressaturação com CO2 dissolvido.

SPE J. (p. 4–5 do PDF = pp. 1458–1459): mesmo desenho, RIC = (I_i − I_f)/I_i = 1 − k_f/k_i com I = q/ΔP (Eqs. 1–6). Os dois concordam em k ao líquido. Diferem em: o IJGGC adiciona k ao gás antes e depois (passos 2, 4 e 5) e a estufa final; declara 6 h de injeção; define PC direto por k. O SPE J. menciona φ e k pós-ensaio, sem números.

O IJGGC admite (p. 4) um "imbibition scenario" no passo 3d, com CO2 residual que superestima PC, e afirma que 30 PV a 2 cm³/min dissolvem o residual. Não mostra medida.

### 2.6 O que os trabalhos do mesmo laboratório dizem sobre o instante de leitura

- 2024–2026: k_i e k_f com 2 PV de salmoura (Energy Fuels 2024 p. 3; Geoenergy 2025 p. 5), ou até regime permanente (Baafi 2026 p. 7, a 0,5 mL/min). O ΔP começa alto e cai quando o sal se dissolve (Energy Fuels 2024 p. 5; Geoenergy 2025 p. 13; Baafi p. 11; Mater. Res. Proc. p. 9).
- IJGGC 2021: ~30 PV a 2 cm³/min, sem curva de ΔP publicada para o estágio 4.
- Leitura [I-n]: o k_f do IJGGC é o k depois de a salmoura ter dissolvido boa parte do sal retido. A tendência de PC com a salinidade (4,3 a 27 %) precisa vir de sal ainda não dissolvido, gás residual ou dano por finos; Baafi (k_gás depois da estufa: −14 a −21 %; k_líquido: −51 a −68 %) e o AIMC 2019 (k_gás −32 % contra −13,6 % ao líquido) mostram que a medida ao gás, com o sal no lugar, dá dano maior.

---

## 3. Machado, Delshad e Sepehrnoori 2023: ficha para a introdução

- Referência: Machado, M. V. B.; Delshad, M.; Sepehrnoori, K. Injectivity assessment for CCS field-scale projects with considerations of salt deposition, mineral dissolution, fines migration, hydrate formation, and non-Darcy flow. *Fuel* 353 (2023) 129148. DOI 10.1016/j.fuel.2023.129148. Recebido 12/04/2023, aceito 28/06/2023 (p. 1). Já está em `refs.bib`.
- Tipo: periódico com revisão. Autores da Petrobras e da UT Austin.

**O que modela (pp. 2–9)**
- Simulador: CMG-GEM (composicional, Peng–Robinson) para salmoura, sal, dissolução e finos; CMG-STARS só para hidrato; o resultado do STARS é levado ao GEM zerando a permeabilidade da célula onde o hidrato se forma (p. 5). GEM "can model all those mechanisms except the hydrate formation and dissolution reactions" (p. 2); as reações de dissolução entram com cinética de banco de dados PHREEQC (p. 3).
- Sal: vaporização por flash em duas fases e reação Halite = Cl⁻ + Na⁺ (Eq. 4, p. 3); a perda de permeabilidade por **Kozeny–Carman**. Efeito: a injetividade cai a 91,3 % do valor sem sal (150 000 ppm, 10 mD; p. 3) e só 1 % a 40 000 ppm (p. 4).
- Dissolução: calcita e dolomita (Eqs. 1–2, p. 3), também por Kozeny–Carman; recupera a injetividade de 91,3 para 92 % (p. 4).
- Finos: **"dynamic reduction multiplier (k/k0), as a user input parameter, applied to the permeabilities of the perforated gridblocks according to the analytical model validated with laboratory data by Wang et al."** (p. 4), com k/k0 = 1/[1 + β_s σ_s − β(φ − φ_i)] (Eq. 5) e β, β_s, σ_s "characterized according to the values obtained by Wang et al. for the same brine salinity" (p. 4). Não há equação de transporte, liberação nem captura dos finos; "yes or no" é uma chave na análise de sensibilidade (p. 6). Mineral que gera os finos: calcita/dolomita no sintético; plagioclásio e K-feldspato no campo (p. 9).
- Hidrato: reações de formação e dissociação do STARS (Eqs. 6–7, p. 5); no sintético, com injeção a 10 °C, reduz à metade a permeabilidade da célula e depois a tampa; injetividade 73 % (p. 5). No campo, não se forma (p. 9).
- Não-Darcy: Forchheimer b = 10¹⁰ k_e^−1,25 [φ(1 − S_w)]^−0,75 (Eq. 8, p. 6); **sem efeito** de 0,05 a 25 t/d (p. 6) e no campo (p. 9).
- Também: histerese de Land e número de aprisionamento (p. 6–7), com efeito pequeno.
- Escala: **campo**. Sintético 2D de 20 camadas, células 10 × 10 × 5 m, 10 mD, 0,5 t/d, 150 000 ppm, 64 °C, 11,8 MPa (Tab. 1, p. 3); modelo 3D da Bacia de Campos, 300 000 t/ano por 3 anos, salinidade < 60 000 ppm (p. 3, 9). **Não há escala de testemunho.**
- Acoplamento: os mecanismos entram **em sequência e cumulativamente** (Figs. 9 e 11): sal, depois + dissolução, + finos, + hidrato. Sal e dissolução compartilham φ e Kozeny–Carman, portanto interagem por porosidade; os finos entram por um multiplicador com parâmetros externos e dependente de σ_s informado, não calculado; o hidrato é passado por um arquivo e zera a permeabilidade. **Não são acoplados constitutivamente** em um sistema único em que o sal altere a captura ou a liberação dos finos [I-n]. Resultado combinado: a injetividade cai a 87 % do valor-base (sal + dissolução + finos, p. 8, "case 3 in Fig. 11 ... 87%"), e o resumo diz que os finos reduzem a injetividade em "at least 10%" em 5 anos.
- Skin: **não calcula skin.** O índice é I = ṁ/(p_bh − p_R) em t/(ano·kPa) (Eq. 3, p. 3). A palavra "skin" não aparece no texto.
- Comparação com dados: **não ajusta nem compara com dados de injetividade.** Compara densidade e viscosidade do CO2 com dados de laboratório (Fig. 2, p. 4), e a tendência de salinidade apenas qualitativamente com a literatura ("in agreement with the lab data from the literature", resumo; "consistent with published experimental work", p. 4). O modelo de campo "validado" (p. 2) é teste de método, não de dados.
- Resultados de campo (p. 9): 99,3 % com sal (isotérmico); 95,5 % com resfriamento; 52,7 % do valor-base com resfriamento e finos juntos.
- Pressupostos declarados (p. 2): sem geomecânica, CO2 puro, sem impurezas, sem água livre.

**Frases curtas para a introdução (até 25 palavras)**
- "dynamic reduction multiplier (k/k0), as a user input parameter, applied to the permeabilities of the perforated gridblocks" (p. 4; 14 palavras).
- "the mineral dissolution can compensate for part of the injectivity loss due to salt deposition in the dry-out zone" (resumo, p. 1).
- "there is a lack of 3D numerical studies on field scale integrating the different mechanisms" (p. 2).
- "non-Darcy models do not affect the injectivity index in this case" (p. 9).

**Confirmação ou correção da afirmação da tese**
- Cap. 1, `Chp1.tex` l. 543–546: o estudo inclui os dois mecanismos em simulações de campo do índice de injetividade, "with the fines arising from mineral dissolution"; "does not describe how the fines are captured or how the permeability is damaged" (do resumo). Tabela l. 581: "not stated (fines arise from dissolution)", dano sobre o fluxo "yes (coded)", "injectivity well index", "field cases". L. 975–979: o único registro numérico com retroalimentação do dano.
- **Confirmado, com uma correção de detalhe.** Pelo texto completo: (i) os finos vêm da dissolução (p. 3, 9), correto; (ii) como o dano age: multiplicador k/k0 informado pelo usuário, com parâmetros de Wang et al., só nas células canhoneadas (p. 4): a coluna "not stated" pode virar "user-input multiplier from Wang et al. (p. 4)"; (iii) "Expressed at the well as injectivity well index": confirmado (Eq. 3); (iv) o modelo não tem captura nem liberação de finos, de modo que "Interaction of the solids" fica **"none; sequential application"**, não "not stated". (v) O texto do artigo (`main.tex` l. 109–115) diz que o estudo "includes both among several mechanisms, with the fines arising from mineral dissolution". Confere. O `\todo` de "read in abstract only" pode ser retirado para Machado.
- Frase sugerida para a lacuna: nos campos, os finos entram como multiplicador de permeabilidade com parâmetros externos e sem transporte; o sal não altera a captura.

---

## 4. O que muda no levantamento e no plano da Camada A

### 4.1 Levantamento (`01_levantamento.md`)

| Seção | Antes | Agora |
|---|---|---|
| 1.1 nº 5 e 2.3 | IJGGC só pelo resumo; "45 ensaios" | texto lido: 77 ensaios, 52 na RSM, sem tabela; o dado está em figuras |
| 1.1 nº 1 | JCTN 2020 "não em remote/" | a versão de congresso (AIMC 2019) está em `remote/yusof/`; protocolo ao gás |
| 1.1 nº 16 | LNCE 2026 só pelo resumo | protocolo (k a 0,5 mL/min), pontos por salinidade, e incoerências texto × figura |
| 1.2 nº 20, 22, 23, 26 | só resumos | k e φ pareados e ΔP(t); testemunhos repetidos entre trabalhos |
| 2.1, itens "Inconsistências" 1 e 2 | duração (60 min × 70 PV) e velocidade | o IJGGC declara 6 h (Tab. 2) e erra a velocidade (2,19 cm/min); a duração no SPE J. continua a ver |
| 4.4 (2) | "k_f ao líquido depois de 30 PV não enxerga a halita" [I-n] | corroborado pelos trabalhos de 2024–2026 (ΔP alto que decai, k_f com 2 PV) |
| 6.1 D1 | pedir "a tabela dos 45 ensaios" | pedir os **77 ensaios** do IJGGC, com k_i e k_f em mD; os 52 da RSM; e a vazão de medida |
| 7 (downloads) | prioridades 1 a 8 e 12 por baixar | já em `remote/yusof/`: IJGGC 2021 (1), AIMC 2019 (versão do JCTN, 4), Energy Fuels 2024 e 2026 (5, 6), LNCE 2026 (8), SSRN 2023 (12), Geoenergy 2025 e Mater. Res. Proc. 2025; ainda faltam IPTC 2021 (21483), OTC Asia 2022 (31666) e OTC Asia 2024 (34792) |

### 4.2 Plano da Camada A (`04_plano_implementacao.md`)

- **A5 (observáveis).** O "RIC ao líquido = 1 − dp_i/dp_f à mesma vazão" continua correto como definição. Mas o instante de leitura de dp_f deve ser parâmetro da agenda: leitura nos primeiros PV (2 PV, estilo 2024–2026) e depois de 30 PV (estilo IJGGC). O modelo deve dar as duas, porque a diferença entre elas é o sal dissolvido durante a medida. Acrescentar o RIC ao gás seco (já previsto) como o análogo do AIMC 2019 e de Baafi 2026.
- **A3 (agenda).** O estágio 4 precisa gravar dp(t), não só o valor final, para comparar com as curvas de ΔP de 2024–2026 (2 PV, a 0,5 mL/min; 30 PV, a 2 cm³/min).
- **A4 (camada dimensional).** A velocidade de medida e a de scCO2 diferem (0,5 × 2 mL/min em Radzali, 2024–2026); `CoreScale` precisa de q por estágio. O exemplo de Yusof 2021 usa 17,4 cm³ de VP; o de Baafi, 18,8 cm³ (9,4 min a 2 mL/min).
- **A6.** As constantes do PHREEQC para 1600 psi e 55–60 °C, e para 70 000 e 200 000 ppm, devem entrar na lista de estados (Energy Fuels 2024, 2026; Geoenergy 2025), além dos de 12,4 MPa e 0–100 000 ppm.
- **A7 (CLI e "ajustado × previsto").** O conjunto de ajuste mais usável hoje são os **pares pareados com incerteza** de 2024–2026 (k_i, k_d ± 5–10 mD, φ antes e depois), não os 45 ensaios. Os pontos das Figs. 4–7 servem como verificação de tendência, com ±0,3 pp de digitalização e as inconsistências da seção 2.4, e **não** como alvo de ajuste numérico fino. Separar no JSON: série de salinidade a 0,3 %/2 cm³/min (Fig. 4 ou 6, 4 tamanhos), série de vazão (Fig. 5) e série de concentração (Fig. 7).
- **Core-a-core.** Energy Fuels 2024 e Geoenergy 2025 mostram que o dano a 7 % varia de −8 a −75 % entre testemunhos: o erro de medida (±5–10 mD) é pequeno diante do da amostra. O resíduo aceitável do ajuste não deve ser menor que essa dispersão.
- **Classe iii/iv.** Acrescentar: cristais móveis (Geoenergy 2025, FESEM) contra H (cristais imóveis); aumento de φ (1–3 pontos, Baafi p. 13) com perda de k_líq, que o caso base não gera; ciclo de entupimento de 15–23 min (Baafi p. 11), classe iv.
- **Perguntas ao Yusof (acréscimo).** (i) Os 77 ensaios do IJGGC: onde estão os 25 que não entram na RSM e os 94 %? (ii) A Eq. 2 foi ajustada com que codificação dos fatores? (iii) A vazão e o instante de leitura de k_i e k_f no IJGGC. (iv) Por que a Fig. 4 e a Fig. 6 diferem em 2–3 pp para a mesma condição? (v) Os testemunhos S-1 a S-4 do Mater. Res. Proc. são os CS-1, CS-2, BSS-5 e BSS-6? (vi) A série de salinidade de Radzali (30 000 ppm: 23,1 %) e a do IJGGC (13,6 %) usam os mesmos testemunhos?

### 4.3 Para o artigo

- Citar o IJGGC (`md_yusof_etal_2021_ijggc`) pelo que ele mede (PC ao líquido, 60 °C, 12,4 MPa, 30 PV), não pelos "45 ensaios".
- Nunca citar o texto sem conferir a figura (5,3 × 4,3 % e 60,4 × 76 %).
- Os dados do grupo para 2024–2026 não são independentes (testemunhos repetidos em 3 trabalhos).
- BibTeX das obras novas: `notas/bib_novos.bib` (8 entradas; `yusof_etal_2021b` é alias de `md_yusof_etal_2021_ijggc`).
