# saltfines.chemistry

Calibração hidrogeoquímica das constantes de equilíbrio do modelo, pelo
PHREEQC 3.

> **Qual caso é auditado.** A auditoria abaixo é das constantes do **caso
> legado** (`Params.legado()`), o caso padrão até 16/10/2026 e o dos
> resultados publicados. Desde então o caso padrão do pacote é
> termodinamicamente consistente: as cinco constantes saem do PHREEQC nas bases
> de volume que as equações usam, pelo teste V01 da validação contra o PHREEQC.
> A diferença em
> relação às correções desta auditoria está em `c_s`: aqui ele é convertido na
> salmoura **sem** CO₂ (0,14866), e o caso padrão usa a salmoura **saturada em
> CO₂** (0,14410), porque o modelo dilui `omega` pelo CO₂ dissolvido. O caso
> padrão também usa `c_w` e `c_e` físicos, que esta auditoria não corrige.
> `unit_audit(Params(), assumed_mass_fraction=0.13)` confirma que ele já está
> nas bases certas (`test_o_caso_padrao_passa_na_auditoria`).

## A decisão de arquitetura

O PHREEQC roda **uma vez, offline**, e grava uma tabela versionada. O modelo de
transporte lê constantes dessa tabela e nunca chama o PHREEQC.

A alternativa seria acoplar por passo de tempo, como faz o PHAST. Isso quebraria
o Newton semissuave monolítico e a conservação na precisão da máquina que os
testes garantem, em troca de uma generalidade que este problema não usa: existe
uma única salmoura inicial, e a evaporação é um caminho de **um parâmetro**.
Toda a química do sal, inclusive uma assembleia multimineral, colapsa em curvas
de uma variável sem perda de informação.

A ressalva está registrada em `brine.py` e vem da seção 7.2.8.8 de Nordstrom e
Campbell (2014): cristalização fracionada e cristalização em equilíbrio produzem
sequências diferentes, e a redissolução não percorre o caminho inverso quando os
cristais se separam do fluido. No nosso modelo os cristais viajam e são retidos,
ou seja, há separação. A tabela é exata no ramo de precipitação e aproximada no
de redissolução.

## Uso

```bash
python -m saltfines chemistry                          # a auditoria (do legado)
python -m saltfines chemistry --benchmarks             # os casos-teste
python -m saltfines chemistry --refresh                # regenera a tabela
python -m saltfines chemistry --calibration calib.json # grava as correções
```

```python
from saltfines import Params
from saltfines.chemistry import unit_audit

a = unit_audit()                    # por padrão, o caso legado
a.by_name("c_s").inferred_basis     # 'massica'
a.salt_inventory_factor             # 1.996
a.corrected_params()                # o legado na convenção que ele declara

unit_audit(Params(), assumed_mass_fraction=0.13).salt_inventory_factor  # 1.000
```

As correções gravadas por `--calibration` valem sobre o legado: lidas com
`Params.from_json`, completam o caso **padrão**, que já tem outras constantes.
Para o cenário `calibrado`, use `cases.calibrated_case()`.

Nem o Firedrake nem o PHREEQC são necessários para isso: a auditoria lê o JSON
versionado. O `phreeqpython` só é preciso para `--refresh` e `--benchmarks`.

```bash
pip install phreeqpython
```

## O achado

### A evidência é documental, não inferida

O docstring de `Params` afirmava que "todas as frações são VOLUMÉTRICAS
(inclusive `omega` e `c_s`)". A fonte do modelo diz o contrário, com todas as
letras:

| arquivo | texto |
|---|---|
| `main.tex:229` | "salt is soluble in brine up to the **mass fraction** $c_s$" |
| `main.tex:239` | "$\omega$ is the salt **mass fraction** in brine" |
| `main.tex:457` | "$c_s = 0.26$ ($\sim$ NaCl, **26 wt%**)" |
| `3_phase_salt_and_fines_v2.py:50` | "solubilidade do sal na salmoura (~NaCl **26 wt%**)" |

Ou seja: os **valores** estão certos como frações mássicas, e quem estava errado
era o docstring do pacote refatorado. Isso já foi corrigido em
`parameters.py`.

O assunto não se encerra aí, porque as equações exigem **volumes** em três
lugares:

```
phi  = phi0 + D - Sa - Sf                     porosidade
q    = 1 - A - P                              fração de poro com fluido
agua = phi (S_g w_g + S_l (1-chi) - Y)        balanço de volume da salmoura
```

Um modelo que declara frações mássicas e as usa onde volumes são exigidos é
dimensionalmente inconsistente, e é isso que a auditoria mede.

### Os números, a 50 °C e 150 bar

| parâmetro | declarado | mássico | vol. aparente | vol. cristal | alvo | decl/alvo | evidência |
|---|---|---|---|---|---|---|---|
| `c_s` | 0,26000 | 0,26967 | 0,12346 | **0,14866** | cristal | 1,749× | independente |
| `omega_0` | 0,13000 | — | 0,05101 | **0,06513** | cristal | 1,996× | derivada |
| `c_g` | 0,16000 | 0,03430 | 0,02630 | — | volume | 6,083× | independente |
| `c_w` | 0,08000 | 0,00197 | — | — | nenhum | — | externa |

**Só `c_s` carrega evidência independente.** É uma solubilidade, e o PHREEQC a
calcula sem saber o que o modelo declarou: 26,97 wt%, contra os 26 wt% que o
artigo anota.

**`omega_0` não carrega evidência nenhuma.** Ele descreve o aquífero, é uma
*entrada* e não uma constante mensurável. O valor físico só pode ser obtido
lendo o declarado como fração mássica, o que torna a comparação circular por
construção: daria razão 1,0000 para qualquer entrada. O campo sai marcado como
`derivada` e produz uma **conversão**, não um veredito. Uma versão anterior
desta auditoria apresentava essa tautologia como achado;
`test_omega_0_nao_carrega_evidencia_e_esta_marcado_como_tal` existe para
impedir que volte.

**`c_g` e `c_w` não reproduzem base alguma.** São valores agregados, escolhidos
para dar uma janela bifásica larga (`a = 1 − c_w − c_g = 0,76`, contra ≈0,96
físico). Tratar o quarteto como um único "erro de unidade" seria errado.

### As duas convenções de volume, e por que o modelo precisa das duas

Um soluto dissolvido pode receber o volume do **cristal** (26,99 cm³/mol) ou o
volume **aparente**,

```
V_ap = (V_solução − V_solvente_puro) / n_soluto,
```

que satisfaz `V_solução = V_solvente + n·V_ap` por construção (21,1 cm³/mol na
salinidade do aquífero, 22,4 na saturação).

O modelo usa `Y` nos **dois** sentidos:

- no balanço de água, `Y` é subtraído do volume de salmoura → volume
  **dissolvido**;
- em `Psi = phi(Y − c_s·S_l)`, `Y` vira `A` na razão 1:1, e `A` desloca fluido
  em `q = 1 − A − P` → volume de **cristal**.

Os dois diferem por 1,28 na salinidade do aquífero. Como o modelo conserva
**volume** de sal (a soma das fontes de `Y`, `A` e `Sa` em `equations.py` é
identicamente nula), não existe constante que honre as duas leituras. Seria
preciso conservar **mol**, com duas conversões de volume distintas. Isso é uma
decisão de formulação, não um ajuste.

As correções adotam a convenção de **cristal**, porque o depósito sólido é o
que fecha o poro e alimenta o dano, enquanto o erro que isso deixa no balanço
de água é da ordem de 1% do volume poroso.

**Fator sobre o sal depositado: 1,996.** Uma versão anterior dizia 2,117, por
usar o volume molar aparente da *saturação* (22,42) para converter o ponto do
*aquífero* (21,14). São seis por cento, e
`test_o_fator_usa_o_volume_molar_DO_PONTO_INICIAL` prende o erro.

### O que isso NÃO significa

`beta_a` e `beta_f` são declarados provisórios em `parameters.py` ("valores
provisórios, pendentes de core-flood") e como *mock* na Tabela 1 do artigo.
Como o dano entra por `R = 1 + beta_a·Sa + beta_f·Sf`, um fator dois em `Sa` é
absorvido por `beta_a/2`: enquanto nenhum dos dois estiver calibrado, só o
**produto** tem significado.

O canal sem parâmetro livre é a porosidade, `phi = phi0 + D − Sa − Sf`, e esse
sim muda. A correção arruma a contabilidade de volume e a base para uma
calibração futura de `beta_a`; ela não "desinfla o dano previsto".

## Casos-teste

Nordstrom e Campbell (2014), seção 7.2.8.9, sustentam que casos-teste deveriam
ser prática padrão ao usar códigos geoquímicos. `python -m saltfines chemistry
--benchmarks`:

**1. Convenção de fugacidade.** O PHREEQC 3 aplica Peng-Robinson internamente:
o alvo de `EQUILIBRIUM_PHASES CO2(g)` é o log₁₀ da pressão **parcial**, não da
fugacidade. Informar a fugacidade já corrigida conta a correção duas vezes e
subestima a solubilidade em cerca de 40%. Foi o erro cometido na primeira versão
de `phreeqc.py`, e este caso o prende: o alvo em log₁₀(P) reproduz um
`GAS_PHASE` a pressão fixa com diferença de 2,5·10⁻⁷. Tratar o CO₂ como gás
ideal erraria por 108%.

**2. Pitzer contra Debye-Hückel estendida.** O aviso de Allen et al. (2005),
reproduzido nas nossas condições:

| m(NaCl) | CO₂ pitzer | CO₂ phreeqc.dat | diferença | pH pitzer | pH phreeqc.dat |
|---|---|---|---|---|---|
| 0,000 | 1,2577 | 1,2381 | 1,6% | 3,086 | 3,085 |
| 2,557 | 0,8070 | 0,6881 | 14,7% | 2,804 | 2,995 |
| 6,318 | 0,4293 | 0,2904 | **32,4%** | 2,415 | 2,975 |

As bases concordam em água doce, onde a escolha não importa, e divergem na
salmoura saturada, que é onde o nosso problema acontece. Meia unidade de pH são
3,5× em atividade de H⁺, que é o motor da dissolução mineral que libera os
finos. É por isso que `pitzer.dat` é o padrão, seguindo a conclusão (v) de
Grenthe et al. (1997) citada na seção 7.2.5.

**3. Contra referência experimental.**

| grandeza | calculado | referência | erro |
|---|---|---|---|
| CO₂ em água pura, 50 °C e 150 bar | 1,2577 mol/kgw | faixa 1,15–1,35 (Duan e Sun, 2003) | +0,6% |
| halita a 25 °C e 1 bar | 6,1292 mol/kgw | 6,15 (26,45% em massa) | −0,3% |

O segundo é o número que sustenta `c_s`.

**4. Peng-Robinson** contra Span e Wagner (1996), em quatro pontos.

### O achado é insensível à base de dados

O capítulo aponta a escolha da base como a maior fonte de divergência entre
códigos, e o caso-teste 2 mede 32% no CO₂ dissolvido. Vale então perguntar se a
conclusão da auditoria sobrevive à troca. Sobrevive, e sem mexer:

| | `pitzer.dat` | `phreeqc.dat` | diferença |
|---|---|---|---|
| `c_s` (vol. cristal) | 0,14866 | 0,14921 | 0,4% |
| `omega_0` (vol. cristal) | 0,06513 | 0,06513 | 0,0% |
| razão cristal/dissolvido | 1,204 | 1,204 | 0,0% |
| fator sobre o sal depositado | 1,996 | 1,996 | 0,0% |
| `c_g` volumétrico | 0,02630 | 0,02249 | **17%** |
| salting-out do CO₂ | 0,341 | 0,233 | **46%** |

A razão é que as frações volumétricas saem do modelo de **volume** (os
parâmetros `-Vm` de Appelo, 2015), praticamente idêntico nas duas bases, e não
dos coeficientes de atividade. O `c_g` sai do equilíbrio químico e carrega toda
a divergência.

A separação é o resultado útil: **a correção de unidade é robusta; a calibração
de `c_g` não é** e precisa carregar uma faixa de incerteza quando for usada. As
duas tabelas estão versionadas em `reference/`, e a comparação roda sem PHREEQC
(`test_o_achado_nao_depende_do_modelo_de_atividade`).

## O efeito medido no modelo

O caso `calibrado` do lote de cenários (ver `cases.py`) roda o caso legado com
as constantes convertidas. Perfil rápido, contra o caso `completo` (o legado):

| | completo | calibrado | razão |
|---|---|---|---|
| `Sa` (sal retido) | 0,02944 | 0,01439 | **2,046** |
| `Sf` (finos retidos) | 0,15903 | 0,15417 | 1,03 |
| skin | 131,20 | 76,60 | 1,71 |
| `K_glob/k₀` | 0,0825 | 0,1075 | 0,77 |
| `k/k₀` mínimo | 0,0194 | 0,0329 | 0,59 |
| frente seca | 1,45 | 1,15 | 1,26 |

**A auditoria prevê o resultado dentro de 2,5%**: fator medido 2,046 contra
1,996 previsto a partir de densidades e volumes molares. O `CrossCheck`
correspondente confere isso automaticamente com tolerância de 10%, o que fecha
o ciclo entre a química e o transporte: um desvio grande apontaria erro em um
dos dois lados.

O skin responde menos que o sal (1,71 contra 2,05) porque `k/k₀ = KC(φ)/R`
amortece e porque a parcela de finos quase não muda.

## O que fica pendente

Registrado aqui em vez de silenciado, no espírito da seção 7.2.9 do capítulo.

- **`c_w` continua sem calibração nesta auditoria.** O teor de água da fase
  rica em CO₂ exige um modelo de solubilidade mútua com equação de estado para a
  fase não aquosa. O valor usado na auditoria vem de Spycher e Pruess (2005) e
  entra marcado como externo. `corrections()` não o inclui, porque alterar só
  ele deixaria o flash desbalanceado. (O caso padrão usa o `c_w` do teste V01 da
  validação, com o `GAS_PHASE` do PHREEQC 3.8.6 sobre a salmoura do aquífero.)
- **`c_e`, `gamma_diss` e `alpha_diss`** (dissolução mineral) não foram
  auditados aqui. (O caso padrão usa o `c_e` do V01, ΔCa da calcita, com
  `gamma_diss` lido como fração carbonática da rocha.) `gamma_diss` sai exatamente da estequiometria e do volume molar do
  mineral; `c_e` sai da condição SI = 0 sob acidificação, com lei de taxa de
  Palandri e Kharaka (2004); `alpha_diss` não sai da termodinâmica e permanece
  empírico.
- **Os fechamentos continuam constantes.** `c_g`, `c_w` e `c_s` variam ao longo
  do caminho de evaporação (a tabela já traz essa variação), mas o modelo usa um
  valor único para cada. Tornar `c_w` função da atividade da água daria à
  evaporação um mecanismo de autolimitação que hoje não existe: a₍w₎ cai de
  0,9094 no aquífero para 0,7457 na saturação.
- **Evaporação da água do mar** (Figura 16 do capítulo, dolomita → gipsita →
  anidrita → halita) não está entre os casos-teste. Ela validaria o caminho
  multimineral, que é o próximo estágio e não este.
- **`beta_a` e `beta_f`** são petrofísica, não química, e continuam pendentes de
  core-flood.

## Organização

| módulo | conteúdo |
|---|---|
| `units.py` | conversão massa / molalidade / volume, e Peng-Robinson. Aritmética pura, sem dependências. |
| `brine.py` | `BrinePath`: o caminho de evaporação tabelado, com proveniência. |
| `phreeqc.py` | backend **opcional** que gera a tabela. O único módulo que importa o PHREEQC, e nunca chamado em produção. |
| `audit.py` | a auditoria de unidades e o JSON de calibração. |
| `benchmarks.py` | os casos-teste acima. |
| `reference/` | as tabelas versionadas, uma por (T, P, base de dados). |

A tabela guarda a própria proveniência: base de dados, versão do IPhreeqc e do
phreeqpython, T, P, fugacidade e data. Uma troca de base de dados aparece como
alteração versionada, e não como um resultado que mudou sozinho.

## A convenção de volume

Há duas maneiras de atribuir volume a um soluto dissolvido: o volume do cristal
(M/ρ) ou o volume **aparente**,

```
V_ap = (V_solução − V_solvente_puro) / n_soluto,
```

que satisfaz `V_solução = V_solvente + n·V_ap` por construção. A segunda é a
única compatível com um modelo composicional volumétrico, em que o volume de
fluido precisa ser a soma dos volumes dos componentes. É a usada aqui, e
`test_volume_da_solucao_e_aditivo_por_construcao` verifica a identidade.

A diferença entre as duas não é contabilidade: é exatamente o fator 1,204 que o
modelo precisa conhecer ao cristalizar.

## Referências

- Nordstrom, D. K. e Campbell, K. M. (2014). *Modeling Low-Temperature
  Geochemical Processes*. Treatise on Geochemistry, 2ª ed., vol. 7, pp. 27–68.
  Dá a divisão entre o que assumir em equilíbrio e o que tratar como cinético
  (Fig. 4), a escolha de Pitzer para salmoura (seç. 7.2.5) e a insistência em
  casos-teste (seç. 7.2.8.9).
- Appelo, C. A. J., Parkhurst, D. L. e Post, V. E. A. (2014). *Equations for
  calculating hydrogeochemical reactions of minerals and gases such as CO₂ at
  high pressures and temperatures*. Geochim. Cosmochim. Acta 125, 49–67.
- Appelo, C. A. J. (2015). *Principles, caveats and improvements in databases
  for calculating hydrogeochemical reactions in saline waters from 0 to 200 °C
  and 1 to 1000 atm*. Applied Geochemistry 55, 62–71. Base do modelo de volume.
- Duan, Z. e Sun, R. (2003). Chemical Geology 193, 257–271.
- Spycher, N. e Pruess, K. (2005). Geochim. Cosmochim. Acta 69, 3309–3320.
- Palandri, J. L. e Kharaka, Y. K. (2004). USGS Open-File Report 2004-1068.
