# 10 · Verificação do saltfines com o MRST

Feito em 20/11/2026, depois da terceira rodada de revisão cega do artigo (`artigo_ijggc`), para responder à pergunta
"é possível validar algum resultado com o MRST?". Nada aqui altera o pacote `saltfines` nem os arquivos do MRST.

**O que isto é e o que não é.** É uma verificação código contra código: outro simulador, com equação de pressão,
geometria radial de verdade e velocidade que conserva volume, resolve a parte do modelo que ele sabe resolver e os
números são comparados. Não é validação contra medida. O MRST não tem halita, finos nem dissolução mineral: o sal foi
acrescentado aqui por separação de operadores sobre o escoamento do MRST, de modo que a parte do sal é uma segunda
implementação independente, não um recurso do MRST. Finos, dissolução e coeficientes de dano ficam fora.

## Como o problema foi posto no MRST

- Modelo black-oil com duas fases, O = salmoura e G = fase rica em CO₂, com `disgas` (CO₂ dissolvido na salmoura) e
  `vapoil` (água vaporizada no gás). Com fatores de volume constantes, `bO = 1/(1 + rs)`, `bG = 1/(1 + rv)`,
  `rsSat = c_g/(1 − c_g)` e `rvSat = c_w/(1 − c_w)`, o balanço do componente gás do MRST é o balanço de CO₂ do saltfines
  (hipótese A2 do artigo), e o MRST resolve também o balanço de água e a pressão (`bo_fluido.m`).
- Caso linear (`bo_linear.m`): mesma malha, mesmo passo e mesmas amostras da rodada do saltfines.
- Caso radial (`bo_radial.m`): anel de 0,1 a 10 m, malha uniforme em ln r, volumes porosos e transmissibilidades radiais
  exatos, poço com vazão imposta (1 Mt/ano em 50 m) e pressão imposta em r_s. O skin aparente sai da pressão no poço.
- Sal (dentro de `bo_radial.m`, depois de cada passo convergido): transporte da halita dissolvida com o fluxo da
  salmoura, precipitação do que excede a solubilidade, retirada do volume do cristal do componente salmoura e do volume
  poroso, e permeabilidade `KC(φ)/(1 + β_s σ_s)` realimentada nas transmissibilidades.
- Referências do saltfines sem finos e sem dissolução (`roda_referencia.py`): `vAGUA` (só CO₂ e água) e `vSAL`, e as
  mesmas na malha uniforme em ln r, `vGAGUA` e `vGSAL` (mais `vGSAL500` e `vGSAL2000`).

## Resultados (caso base do artigo, 10 volumes porosos)

**Constantes de equilíbrio** (`termo.m`, modelo de Spycher e Pruess de `co2lab-mit`, a 50 °C, 150 atm e 2,5568 mol/kg):

| | PHREEQC (artigo) | MRST | razão |
|---|---|---|---|
| fração molar de água no gás | 0,00565 | 0,00582 | 1,030 |
| volume molar do gás (cm³/mol) | 65,71 | 64,56 | 0,983 |
| c_w | 0,001559 | 0,001634 | 1,049 |
| CO₂ dissolvido (mol/kg) | 0,807 | 0,751 | 0,931 |

O desvio de c_w fica dentro do "cerca de um décimo" que o artigo já declara.

**Núcleo CO₂–água, domínio linear, 1000 células, mesmo passo** (`compara_linear.py`):

| | analítico | saltfines `vAGUA` | MRST |
|---|---|---|---|
| frente de deslocamento (unid./VP) | 331,5 | 332,28 | 332,29 |
| posição da frente de evaporação a 10 VP | — | 2,8014 | 2,8014 |
| velocidade da frente de evaporação (7 a 10 VP) | 0,28147 | 0,28111 | 0,28111 |
| salmoura à frente | 0,5731 | 0,5732 | 0,5732 |

Os perfis de saturação diferem em no máximo 0,012, numa única célula, a da frente. Com 500 e 2000 células o MRST dá
0,28145 e 0,28143.

**Anel radial com sal, 1000 células uniformes em ln r** (`compara_radial.py`):

| | forma fechada | saltfines `vGSAL` | MRST |
|---|---|---|---|
| velocidade da frente de evaporação | 0,30105 | 0,29691 | 0,30082 |
| raio seco a 10 VP (m) | 1,738 | 1,715 | 1,738 |
| patamar de sal retido | 0,010814 | 0,01081 | 0,01082 |
| sal retido na primeira célula | — | 0,01216 | 0,01211 |
| skin do sal | 0,7674 | 0,7641 | 0,7677 |
| skin aparente | — | −3,2502 | −3,2499 (pressão no poço) |
| skin aparente sem dano | — | −3,4233 | −3,4234; −3,4230 pela pressão, na rodada sem dano |
| parcela do dano no skin aparente | — | 0,1731 | 0,1734 |
| skin aparente com k_rg subindo até 1 | — | −3,7962 | −3,7986 |
| o mesmo, sem dano | — | −3,8536 | −3,8555 |

Com 500 e 2000 células o MRST dá 0,30081 e 0,30084 para a frente e 0,7682 e 0,7675 para o skin do sal; o saltfines só com sal,
0,2990 e 0,2935 para a frente e 0,7660 e 0,7622 para o skin. A queda de pressão no anel é 16,60 bar com o dano
do sal e 14,48 bar sem dano (56,40 bar para a salmoura sozinha): o sal a eleva em 14,6 %.

Balanços no MRST: CO₂ fechado a 5×10⁻⁹ e sal a 4×10⁻¹⁵ (relativos).

**O que a comparação mostra além da concordância.** No saltfines a frente de evaporação se atrasa com o refino da malha
(0,2990, 0,2969 e 0,2935 com 500, 1000 e 2000 células, só com sal; 0,2983, 0,2953 e 0,2916 no modelo completo do artigo).
No MRST, em que a velocidade conserva volume e o sal precipita em equilíbrio, ela fica em 0,3008 nas três malhas, a 0,1 %
da tangente analítica. Isso confirma o diagnóstico da seção de verificação do artigo: o atraso é um efeito da velocidade
uniforme combinada com a cinética de cristalização, não da física. O skin do sal e o skin aparente quase não sentem
esse atraso (0,5 % e 0,01 %).

Figura: `resultados/comparacao_mrst.png` e `.pdf` (`figura.py`). Números: `resultados/compara_linear.json`,
`resultados/compara_radial.json`, `resultados/termo.json`.

## Para refazer

```bash
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/10_verificacao_mrst
OMP_NUM_THREADS=1 /home/labmec/Documentos/venv-firedrake/bin/python roda_referencia.py vGSAL      # e vAGUA, vSAL, vGAGUA, vGSAL500, vGSAL2000
./roda_matlab.sh "termo" termo
./roda_matlab.sh "o = bo_linear(caso_base(), 1000, 1/1500, 10, 'lin_N1000');" lin_N1000          # e N500 (1/750), N2000 (1/3000)
./roda_matlab.sh "roda_rad('rad_t1_N1000', 1000, 't1')" rad_t1_N1000                             # e 'agua', 'krg'; N500, N2000
/home/labmec/Documentos/venv-firedrake/bin/python compara_linear.py
/home/labmec/Documentos/venv-firedrake/bin/python compara_radial.py
/home/labmec/Documentos/venv-firedrake/bin/python figura.py
```

Cada rodada de 1000 células leva de 12 a 20 minutos num núcleo, nos dois códigos; as de 2000 células, cerca de 38 minutos.

## Cuidados com o MRST e o MATLAB desta máquina

- `matlab -batch ... | tail` não retorna: o MathWorksServiceHost herda a saída e mantém o pipe aberto. `roda_matlab.sh`
  grava em arquivo.
- `pvtBrineWithCO2BlackOil` chama `getDatasetPath('co2labmit')`, que pode tentar baixar dados; `sombra/getDatasetPath.m`
  impede isso em `termo.m`.
- Modelos O/G sem fase água param com erro de índice em `ThreePhaseBlackOilModel.initStateAD` quando uma célula tem
  `sO = 0` e `rv = 0`. `ModeloOG.m` põe um piso de 10⁻¹² em `rv`.
- O estado convergido guarda `ComponentTotalMass` e o MRST o reusa como massa do passo anterior. Depois de mexer em
  saturações, `rs`, `rv` ou no volume poroso é preciso `model.reduceState(state, true)`; sem isso a alteração é desfeita
  em silêncio.
- `state.flux` só guarda o fluxo do último subpasso. Por isso `bo_radial.m` desliga os cortes internos de passo e
  refaz o passo pela metade quando o Newton não converge.
- Uma condição de contorno de fluxo injetaria gás com a umidade da primeira célula; a injeção de CO₂ seco é feita por
  poço com `compi = [0 1]`.

## Pressão capilar (20/11/2026, segunda parte)

Pergunta: os resultados acima justificam a ausência de capilaridade no modelo? Eles sozinhos não: nenhuma das rodadas
comparadas tem pressão capilar. O teste que responde é rodar o caso base com ela, e é o que está aqui.

**Como.** `bo_cap.m` é `bo_radial.m` com o papel das fases trocado no black-oil (CO₂ como "óleo", salmoura como "gás"),
de modo que a pressão primária é a do CO₂ e a da salmoura é `p − Pc(S_l)`. Com a salmoura como referência a pressão
primária caía a −10⁹ Pa nas células secas e o Newton travava. A curva é a de van Genuchten (m = 0,5) com a extensão de
Webb, como em Kelly e Mathias (2018); `pc_webb.m` reproduz a Tabela 1 deles (`teste_pc.m`). O sal retido redissolve
quando a salmoura que o toca fica abaixo da solubilidade. A fronteira externa foi levada a 1000 m (4 décadas, 1000
células uniformes em ln r, das quais 500 no anel de 0,1 a 10 m; primeira célula de 0,93 mm), para que a pluma de CO₂ não
a alcance. Sem pressão capilar `bo_cap.m` repete `bo_radial.m` (skin 0,7682 e skin aparente −3,2500 a 10 VP).

**Número capilar.** É o deles, `Ca = Q μ_g/(4π H k Pc0)`: 2,35 no caso base (1 Mt/ano em 50 m, 100 mD, Pc0 = 19,6 kPa,
pressão de secagem de Webb 10⁹ Pa). Os outros valores de Ca escalam juntas a pressão de entrada e a de secagem
(ψ_d = Pcd/Pc0 = 51 020 fixo, `caso_cap.m`), de modo que a curva adimensional é a mesma: isso equivale a mudar a vazão por
metro na mesma rocha, que é como Kelly e Mathias leem o número capilar. Em vazão por metro, Ca = 1 é 1 Mt/ano em 118 m e
Ca = 0,5 em 235 m. A primeira varredura mantinha a pressão de secagem fixa em 10⁹ Pa, o que achatava a curva nos números
capilares baixos (ψ_d = 4 300 em Ca = 0,2) e subestimava a correção; a auditoria da versão 0.4 do artigo apontou isso, e
esses resultados ficaram em `resultados/pcd_fixo/`.

**Conferência contra Kelly e Mathias** (cenário da Tabela 2 deles, propriedades de 1000 m, 5 VP; fração de sal na região
seca dividida pelo valor sem pressão capilar; no MRST, patamar local: mediana de σ_s/φ₀ na metade externa, em ln r, da
região seca; curvas deles extraídas do traçado vetorial do PDF por `km2018_vetor.py`, em
`resultados/km2018_digitalizado.json`):

| conjunto de permeabilidades relativas | Ca | MRST | Kelly e Mathias |
|---|---|---|---|
| Tabela 2 deles (Fig. 6) | 1,7 | 1,019 | 1,013 |
| | 0,5 | 1,158 | 1,132 |
| | 0,3 | 1,451 | 1,366 |
| Otway (as do caso base) | 2,35 | 1,006 | 1,012 na curva rotulada "Viking no. 1"; 1,027 na rotulada "Otway" |
| | 1 | 1,022 | 1,028; 1,163 |
| | 0,5 | 1,094 | 1,092; 1,595 |
| | 0,3 | 1,313 | 1,273; 2,859 |
| Viking no. 1 | 1 | 1,222 | 1,028 na rotulada "Viking no. 1"; 1,163 na rotulada "Otway" |
| | 0,5 | 1,815 | 1,092; 1,595 |

Com os rótulos trocados, o MRST fica a menos de 3,1 % das curvas deles enquanto a razão é menor que 1,35 (a exceção é o
conjunto Viking em Ca = 1, 5 % acima), 6 % acima em 1,45 e 14 % acima em 1,8. As rodadas em Ca = 0,2 (conjunto da
Tabela 2 e Otway) e em Ca = 0,3 (Viking; refeita com a curva fixa, para em 0,022 VP) não convergem: o sal ocupa quase
todo o poro na face do poço.

**As legendas "Otway" e "Viking no. 1" da Fig. 7 deles parecem trocadas** (ou as linhas correspondentes da Tabela 4).
Dois indícios independentes: (i) sem pressão capilar, o balanço da frente dá, com os parâmetros da Tabela 4, 0,041 para o
conjunto Otway e 0,032 para o Viking, e os patamares das curvas são 0,031 na rotulada "Otway" e 0,037 na rotulada "Viking"
(nos outros quatro conjuntos a razão entre o patamar da figura e o do balanço fica entre 0,86 e 0,97; com as legendas como
impressas, estes dois dariam 0,77 e 1,15; trocadas, 0,90 e 0,97); (ii) as rodadas do MRST com cada conjunto caem sobre a
curva do outro rótulo (tabela acima). Consequência para o artigo: a frase da versão 0.3 que dizia que a curva Otway sobe
abaixo de Ca ≈ 1 e dobra perto de 0,5 descrevia a resposta dos parâmetros Viking. Com os parâmetros Otway, que são os do
caso base, a subida começa abaixo de 0,5 e o dobro fica perto de 0,18.

**Caso base do artigo com pressão capilar** (só sal, dano com β_s ajustado, 10 VP, malha de 1000 células):

| Ca | raio seco (m) | patamar de sal | sal no 1º mm | sal no 1º cm | skin do sal | skin aparente |
|---|---|---|---|---|---|---|
| sem Pc | 1,738 | 1 | 0,04 | 0,037 | 0,768 | −3,250 |
| 2,35 (caso base) | 1,731 | 1,007 | 0,08 | 0,042 | 0,778 (+1,3 %) | −3,234 |
| 1 | 1,716 | 1,025 | 0,13 | 0,050 | 0,802 (+4,4 %) | −3,211 |
| 0,5 | 1,659 | 1,097 | 0,23 | 0,068 | 0,886 (+15 %) | −3,162 |
| 0,3 | 1,527 | 1,294 | 0,45 | 0,105 | 1,19 (+55 %; depende da malha) | −3,058 |
| 0,2 | 1,303 | 1,778 | 0,93 | 0,191 | entupimento (9,0 nesta malha) | −1,25 |

"Patamar de sal" é a razão para o valor sem Pc; "sal no 1º mm" e "no 1º cm" são a fração do poro ocupada por sal entre o
poço e 1 mm ou 1 cm (o 1º mm é a primeira célula). A razão do skin em Ca = 2,35 cai devagar com o tempo (1,022 a 1 VP,
1,018 a 4 VP, 1,013 a 10 VP). No skin, a correção passa de 5 % abaixo de Ca ≈ 0,96 e de 10 % abaixo de 0,70.

**Malha** (`compara_cap_malha.py`: 2000 células contra 1000, a 0,5, 1 e 1,5 VP). As grandezas de volume convergem em
todo Ca: patamar (diferença de até 0,8 %), raio seco (0,4 %) e a quantidade de sal no primeiro milímetro e no primeiro
centímetro (6 % e 2 %; em fração do poro, no máximo 0,016). O skin converge onde o depósito junto ao poço é pequeno: as razões das duas malhas diferem 0,4 %
em Ca = 2,35 e 0,3 % em Ca = 1; em Ca = 0,5 a malha fina dá 3 a 4 % mais (a 1,5 VP, +20 % em vez de +17 %); em Ca = 0,3
não converge (3,9 contra 1,6 vezes o skin sem Pc a 1,5 VP). O motivo: a mesma quantidade de sal se concentra numa camada
cada vez mais fina na face do poço (a primeira célula, de 0,93 ou 0,46 mm, tem 8 e 11 % do poro ocupado em Ca = 2,35,
23 e 37 % em 0,5, 45 e 74 % em 0,3), e a lei de permeabilidade é fortemente não linear. Abaixo de Ca ≈ 0,3 o que o
modelo indica é o entupimento da face do poço, não um valor de skin. Em Ca = 0,2 só há a rodada de 1000 células (93 %
do poro ocupado no primeiro milímetro, com a lei de permeabilidade no piso φ_min/φ₀ = 0,2, que é o que fixa o skin de
9,0; o skin aparente ainda é −1,25); a de 2000 células (`base_0p2_N2000`) deixa de convergir em 0,009 VP, quando a
primeira célula enche. O teste de malha vale, portanto, de Ca = 2,35 a 0,3.

Outras sensibilidades em Ca = 2,35: fronteira externa a 100 m em vez de 1000 m, nenhum efeito a 4 VP; pressão de secagem
de Webb de 10⁸ Pa em vez de 10⁹ Pa, +1,1 % em vez de +1,8 % no skin a 4 VP.

**O que isto permite afirmar.** No número capilar do caso base a pressão capilar muda o skin do sal em 1 a 2 %, o raio
seco em menos de 0,5 % e o skin aparente em 0,02: desprezá-la é justificável nesse caso, e o "limite inferior" do artigo
fica quantificado. A correção é de 4 % em Ca = 1 e de 15 a 20 % em 0,5; abaixo de 0,3 o depósito se localiza na face do
poço e o limite inferior deixa de valer.

**O que não permite.** A curva de pressão capilar é suposta (não há curva medida para o caso base; 19,6 kPa é alto para
100 mD, o que joga a favor: Kelly e Mathias citam 1,3 a 7,1 kPa medidos). O modelo com pressão capilar só tem o sal: os
finos e a dissolução ficam de fora. A pressão capilar não é reescalada com a queda de porosidade e permeabilidade. O
meio é homogêneo, unidimensional e sem gravidade. E continua sendo comparação entre modelos, não contra medida.

Arquivos: `bo_cap.m`, `caso_cap.m`, `roda_cap.m`, `pc_webb.m`, `teste_pc.m`, `km2018_vetor.py`, `compara_cap.py`,
`compara_cap_malha.py`, `figura_cap.py`; `resultados/compara_cap.json`, `compara_cap_malha.json`,
`capilaridade_mrst.png` e `.pdf`. Para refazer uma rodada:

```bash
./roda_matlab.sh "roda_cap('base_2p35', 'base', 2.35, 1000, 1000, 10, 1/750)" base_2p35
./roda_matlab.sh "roda_cap('base_0p5_N2000', 'base', 0.5, 2000, 1000, 1.5, 1/1500)" base_0p5_N2000
```
