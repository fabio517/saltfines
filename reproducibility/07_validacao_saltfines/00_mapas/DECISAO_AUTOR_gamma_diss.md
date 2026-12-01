# Decisão do autor: leitura de γ_diss e c_e

**Data:** 09/10/2026. **Fonte:** resposta do autor do modelo (Fábio Martins) à pergunta aberta por MATRIZ_VALIDACAO.md (V06, conjunto S3).

## Pergunta

Na lei de dissolução do saltfines, `solute_source = γ·r_d`, com `r_d` igual ao volume de poro criado (volume de rocha dissolvida, por volume total). Com os valores declarados (c_e = 0,015, γ = 0,042), uma salmoura saturada cria c_eq/γ = 0,357 de poro por volume de salmoura. A calcita no PHREEQC, a 50 °C e 150 atm, dissolve cerca de 0,00135 de volume de mineral por volume de salmoura.

## Resposta

**γ_diss é a fração carbonática da rocha** (leitura de Wang et al., 2022):

- o volume `r_d` de rocha se desagrega; só a fração γ entra em solução como M (soluto, em volume de mineral);
- o restante (1 − γ) do volume desagregado não se dissolve e é a origem dos finos liberados (`fines_release = α·r_d⁺`);
- **c_e é volume de mineral dissolvido por volume de salmoura**, comparável a ΔCa·V_cal/V_b do PHREEQC. A razão declarada/física é de cerca de 11× (R2 do V06).

## Consequências para a validação

1. **S3 passa a ser** S2 + c_e por ΔCa (0,0011720 no V01, ou o valor coerente com a base de volume que o V06 identificou), **com γ_diss = 0,042 mantido**. Deixa de ser experimental quanto à leitura de γ, mas continua dependente da escolha de ΔCa e da base de volume, que o V01 e o V06 documentam.
2. **A antiga S3 (leitura A: γ = 1, φ_max_ratio = 1 + n_vol) vira S3A**, uma sensibilidade. Ela é a correspondência direta com a coluna C2 de calcita pura do PHREEQC, mas não é o modelo pretendido.
3. Na leitura do autor, o poro criado por volume de salmoura é c_eq/γ, ou seja 1/γ ≈ 24× o volume de mineral dissolvido. Esse fator de desagregação é uma **hipótese de modelo** (Wang et al.), fora do alcance do PHREEQC, que só fixa o volume de mineral dissolvido. Ele deve ser reportado como hipótese estrutural (classe E), não como erro de calibração.
4. **Correspondência com a frente C2 na leitura do autor.** O inventário de carbonato disponível é γ·D_max (por volume total), com D_max = (φ_max_ratio − 1)·φ0. Logo n = γ·D_max/φ0 em volume de mineral por volume de poro. A coluna do PHREEQC comparável tem esse inventário de calcita convertido para mol/kgw, e não os 5 %vol de cimento da bateria. Com os padrões (φ_max_ratio = 1,05), n = 0,042·0,015/0,30 = 0,0021, e com c_e físico ≈ 0,00117 a frente andaria a v_f/v = Δc/(n + Δc) ≈ 0,36.
