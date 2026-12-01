# saltfines

Injeção de CO₂ em aquífero salino com precipitação **cinética** de sal e
migração de finos acopladas. Modelo 1D, volumes finitos DG0 com upwind de um
ponto, Euler implícito e Newton semissuave monolítico sobre nove campos,
implementado em Firedrake.

O sal precipitado é descrito com a **mesma estrutura dos finos**: liberação,
transporte na fase que efetivamente o carrega, e captura por filtração
profunda. Os dois canais se compõem, porque o coeficiente de filtração cresce
com o sólido já retido.

O poço opera com vazão imposta, o padrão, ou com a vazão limitada por um teto
de pressão no fundo do poço. No segundo modo o dano aparece como perda de
vazão, e não como alta de pressão (seção
[Injeção limitada por pressão](#injeção-limitada-por-pressão)).

> **Chegou agora?** Comece pelo **[GUIA.md](GUIA.md)**, que explica o que o
> modelo faz, o catálogo de físicas e como descrever um problema novo. Três
> comandos para se situar:
>
> ```bash
> python -m saltfines physics                  # o que o modelo tem, e como desligar cada peça
> python -m saltfines cases                    # os cenários prontos
> python -m saltfines batch --quick --group escada
> ```
>
> **Vai rodar uma análise de sensibilidade (ANOVA)?** O modelo funciona como
> caixa preta: um caso em JSON entra, o skin sai. Leia
> **[SENSIBILIDADE.md](SENSIBILIDADE.md)**.

## Caso padrão e caso legado

Desde 16/10/2026 o caso padrão (`Params()`, `caso_base.json`, `saltfines run`)
é **termodinamicamente consistente**. As cinco constantes de equilíbrio saem do
PHREEQC 3.8.6 (`pitzer.dat`) num único estado, 50 °C, 150 atm e NaCl
2,5568 mol/kgw, cada uma na base de volume em que as equações a usam:

| constante | padrão | legado | base no caso padrão |
|---|---:|---:|---|
| `omega_0` | 0,065135 | 0,13 | volume de cristal de halita por volume de salmoura sem CO₂ |
| `c_s` | 0,14410 | 0,26 | volume de cristal por volume de salmoura saturada em CO₂ |
| `c_g` | 0,026302 | 0,16 | inchamento aparente da salmoura pelo CO₂ dissolvido |
| `c_w` | 0,0015588 | 0,08 | água no gás, y_H₂O·V_w/V_m sobre a salmoura do aquífero |
| `c_e` | 0,0011720 | 0,015 | ΔCa da calcita sobre a água de formação, em volume de mineral |

O par `omega_0`/`c_s` está em base mista de propósito. O modelo dilui a
salinidade por `(1 − c_w − c_g)/(1 − c_w)` quando o CO₂ se dissolve, e a halita
precipita onde a salmoura já está saturada de CO₂; com o par misto, a fração de
água que precisa evaporar até a halita precipitar concorda com o PHREEQC a
2·10⁻⁵. Os valores e a justificativa vêm da validação contra o PHREEQC
(teste V01 e `caso_consistente/PROPOSTA.md` do material da validação). O que não é termodinâmico (permeabilidades
relativas, viscosidades, cinéticas, finos e dano) ficou como estava.

Com a água no gás no valor físico, a zona seca avança cerca de 0,3 % do domínio
por PVI, contra cerca de 14 % no legado. Por isso o horizonte padrão passou a
10 PVI, e um caso leva cerca de 22 min com 1000 células (medido em 20/10/2026).

O **caso legado** é o caso padrão anterior, o dos resultados publicados (artigo
CILAMCE, dissertação, `resultados_v3`): `Params.legado()` e
[`exemplos/caso_legado.json`](exemplos/caso_legado.json) o reproduzem
exatamente. O catálogo de cenários, a verificação numérica e os testes que
simulam rodam sobre ele, porque com `c_w = 0,08` a zona seca se forma em
frações de PVI. Os números medidos citados abaixo são do legado.

## Instalação

O Firedrake precisa existir no ambiente (ele não é instalado pelo `pip`).
Com o ambiente virtual do Firedrake ativo:

```bash
git clone https://github.com/fabio517/saltfines
cd saltfines                # raiz do repositório, onde está o pyproject.toml
pip install -e .            # instala o pacote e o comando `saltfines`
saltfines --help
```

Sem instalar, rode da raiz do repositório com `python -m saltfines`. Use `OMP_NUM_THREADS=1`.

## Uso

```bash
python -m saltfines template caso.json    # caso padrão em JSON, para editar
python -m saltfines evaluate caso.json    # um caso -> skin (caixa preta)
python -m saltfines campaign caso.json matriz.txt --out resultados.csv
python -m saltfines fivespot --mesh saltfines/exemplos/fivespot.msh --pvi 0.3 --params saltfines/exemplos/caso_legado.json
python -m saltfines run --outdir resultados              # caso padrão, 10 PVI
python -m saltfines run --params saltfines/exemplos/caso_legado.json --pvi 0.35 --sample 0.02
python -m saltfines run --set tau_salt=0.5 --set beta_a=2000
python -m saltfines run --set use_pressure_control=true --set pressure_ceiling=1.5
python -m saltfines verify --quick        # segundos
python -m saltfines verify                # inclui convergência, ~20 min
python -m saltfines resolution --cells 300
python -m saltfines params --json caso.json
python -m saltfines physics                # catálogo de mecanismos
python -m saltfines physics --mechanism encalhe
python -m saltfines cases --case sal_retido
python -m saltfines batch --quick --csv lote.csv
python -m saltfines chemistry              # auditoria de unidades das constantes
```

Como biblioteca:

```python
from saltfines import Model, Params

m = Model(Params())                  # caso padrão; Params.legado() para o anterior
m.advance_to_pvi(10.0)
obs = m.observables()
print(obs["skin_k"], obs["RD"], obs["salt_err"])
```

Para campanhas de sensibilidade, como caixa preta ([SENSIBILIDADE.md](SENSIBILIDADE.md)):

```python
from saltfines import evaluate, run_campaign
r = evaluate("caso.json", {"beta_a": 1500.0})          # r.resposta e o skin
run_campaign("caso.json", "matriz.txt", "resultados.csv", workers=4)
```

`solve_k` (em `campaign.py`) continua disponível para o critério antigo de
observável estabilizado:

```python
from saltfines import solve_k, factor_defaults
k = solve_k(t_end_pvi=15.0, observable="k_glob", beta_a=1500.0, tau_salt=0.4)
```

## Injeção limitada por pressão

Por padrão a **vazão é imposta**: `u = u_darcy` durante todo o histórico, e o
dano aparece como aumento de pressão no poço, sem limite. Um poço real não
opera assim. A pressão de fundo tem um teto, tipicamente 70–90 % da pressão de
fratura, e quando o dano a leva até ele a pressão para de subir e é a **vazão
que cai**. O interruptor `use_pressure_control` reproduz esse modo de operação
no modelo 1D.

### Uso

```bash
python -m saltfines run --set use_pressure_control=true --set pressure_ceiling=1.5
```

```python
from saltfines import Model, Params

m = Model(Params(use_pressure_control=True, pressure_ceiling=1.5))
m.advance_to_pvi(10.0)            # o alvo é o volume injetado, não o tempo
obs = m.observables()
print(obs["u_ratio"], obs["p_ratio"], m.t, m.pvi)
```

Na caixa preta os dois campos ficam no grupo `injecao` do JSON do caso, como
qualquer outro parâmetro, e podem ser fatores de uma campanha.

| parâmetro | padrão | significado |
|---|---|---|
| `use_pressure_control` | `false` | troca a vazão imposta pela vazão limitada pela pressão no poço |
| `pressure_ceiling` | `2.0` | teto Π da sobrepressão no poço, em múltiplos da sobrepressão inicial à vazão nominal; só é lido com o interruptor ligado |

### A lei de controle

A cada passo, a velocidade é a maior que mantém a sobrepressão no poço abaixo
do teto:

$$
u(t) = \min\left(u_0,\; u_0\,\frac{\Pi}{RD_{ap}(t)}\right),
\qquad
\frac{(p_w-\bar p)(t)}{(p_w-\bar p)_0} = \frac{u(t)}{u_0}\,RD_{ap}(t)
$$

em que $u_0$ é `u_darcy`, a vazão nominal, e $RD_{ap}$ é a razão de dano
aparente do regime pseudopermanente, calculada com o skin aparente $s_{ap}$, que
inclui a mobilidade total:

$$
RD_{ap} = 1 + \frac{s_{ap}}{\ln(r_e/r_w) - 3/4}.
$$

O teto se escreve a partir dos dados do sítio como
$\Pi = (\alpha\,p_{\mathrm{frac}} - \bar p)/(p_w - \bar p)_0$, com
$\alpha \approx 0{,}7$–$0{,}9$: é quantas vezes a sobrepressão inicial o poço
ainda tolera. O padrão 2,0 é só um exemplo.

Com a vazão variando, o volume injetado deixa de ser proporcional ao tempo:

$$
\mathrm{PVI}(t) = \frac{1}{\phi_0 L}\int_0^t u\,d\tau .
$$

### O que muda e o que não muda

| | vazão imposta (padrão) | pressão limitada |
|---|---|---|
| condição de entrada | $u = u_0$ | $u(t) = \min(u_0,\ u_0\,\Pi/RD_{ap})$ |
| equações do transporte, closures, discretização | — | **as mesmas** |
| $u$ no espaço | uniforme (hipótese 3) | uniforme (hipótese 3) |
| $u$ no tempo | constante | muda a cada passo |
| volume injetado | `m.pvi` = $t\,u_0/(\phi_0 L)$ | `m.pvi` = $\int u\,dt/(\phi_0 L)$ |
| o dano aparece como | alta de pressão: `p_ratio = RD_ap` | queda de vazão: `u_ratio < 1` |

Nada nas nove leis de conservação muda. O que muda é a condição de contorno da
entrada, que passa de vazão imposta a pressão limitada. No modelo 1D
incompressível isso faz de $u$ uma incógnita escalar no tempo, fixada pela
restrição acima.

### Observáveis

`Model.observables()` traz, no modelo 1D e nos dois modos:

* `u_ratio`: $u/u_0$ no último passo; vale 1 com vazão imposta;
* `p_ratio`: sobrepressão relativa no poço, `u_ratio * RD_ap`; com vazão
  imposta, é o próprio `RD_ap`.

`J` e `RD_ap` continuam sendo medidas **por unidade de vazão**. O histórico CSV
de `saltfines run` grava as duas colunas novas **no fim**, para não deslocar as
colunas de quem lê por posição, e a linha de progresso mostra `u/u0`, `p/p0` e o
tempo quando o interruptor está ligado.

### Implementação

* **Acoplamento defasado.** A velocidade de cada passo é calculada com o
  `RD_ap` do estado no início dele (`Model._update_flow`) e fica fixa durante o
  passo. A sobrepressão ao fim do passo pode passar do teto pelo que `RD_ap`
  cresceu no passo, um erro O(Δt). No caso legado com teto 1,3 esse excesso é de
  2,6 % com o `dt_max` padrão e de 0,75 % com `dt_max/4`. O Newton e a
  discretização não mudaram.
* **Sem recompilar.** A velocidade 1D é um `Constant` exposto em
  `Flow.u_constant`. Reatribuí-lo muda o valor que o resíduo lê sem remontar
  nem recompilar formas, e com o interruptor desligado o grafo UFL é o de
  antes.
* **Marcha em PVI.** `advance_to_pvi` dimensiona cada passo com a velocidade
  que ele vai usar e fecha o alvo em volume injetado. `Params.pvi_scale` vale
  só à vazão nominal; use `m.pvi`.
* **Só no 1D.** No quarto de five-spot a vazão do poço vem do solver de Darcy,
  e o modelo recusa o interruptor com `NotImplementedError`.
* **Campanhas antigas continuam retomáveis.** O `.caso.json` de uma tabela
  gravada antes destes dois campos é completado com os valores que reproduzem o
  comportamento anterior (`blackbox.CAMPOS_POSTERIORES`) antes da comparação.

### O que esperar

Em 1D, com $u$ uniforme, os perfis em função do **volume injetado** quase não
mudam, porque a solução só depende do PVI, a não ser pelas cinéticas. Mudam
duas coisas:

1. **A história operacional.** Injetar o mesmo volume leva mais tempo, e a
   vazão acompanha o skin aparente.
2. **O peso das cinéticas.** `tau_salt`, `tau_men` e a dissolução são tempos.
   Injetar mais devagar equivale a cinética mais rápida.

O dano não redistribui o escoamento no espaço em 1D; essa realimentação existe
só no five-spot.

### Exemplo: o caso padrão sob teto de pressão

Caso padrão (TC-B), 1000 células, até 10 PVI:

```python
from saltfines import Model, Params

for teto in (None, 1.5, 1.3):
    extra = {} if teto is None else dict(use_pressure_control=True,
                                         pressure_ceiling=teto)
    m = Model(Params(**extra))
    m.advance_to_pvi(10.0)                    # cerca de 13 min cada
    obs = m.observables()
    print(teto, m.t, obs["u_ratio"], obs["p_ratio"], obs["skin_k"])
```

| | vazão imposta | teto Π = 1,5 | teto Π = 1,3 |
|---|---|---|---|
| teto ativo (PVI) | — | 0,04 a 0,5 | 0,02 a 1,45 e 5,8 a 10 |
| menor vazão `u/u0` | 1 | 0,86 (PVI 0,25) | 0,75 (PVI 0,25) |
| vazão em PVI 10 | 1 | 1 | 0,92 |
| tempo para injetar 10 PVI | 300 | +0,4 % | +3,5 % |
| skin `s` em PVI 10 | 78,86 | diferença < 0,01 % | diferença < 0,01 % |

Com vazão imposta, a sobrepressão relativa (`RD_ap`) sobe para 1,74 em
PVI 0,25, quando o choque chega à saída e as duas fases dividem o poro junto ao
poço. Cai para 1,25 em PVI 3, porque a região bifásica junto ao poço drena até
a saturação residual de salmoura e o CO₂, muito mais móvel do que a salmoura
que substituiu, passa a carregar o escoamento. Volta a 1,41 em PVI 10 com o
avanço da zona seca: abaixo de `s_wr` a permeabilidade relativa ao gás já está
no ponto final, de modo que secar quase não acrescenta mobilidade e acrescenta
o sal e os finos. Por isso o teto limita a vazão onde o skin aparente é alto,
no deslocamento, e não onde o dano de formação se acumula. O dano em si quase não muda, e o modo de operação só
troca a forma como ele aparece no poço: alta de pressão ou perda de vazão. Os
coeficientes de dano do caso padrão ainda são provisórios, e os números valem
como ilustração.

## Organização

| módulo | responsabilidade |
| --- | --- |
| `parameters.py` | `Params`: o único ponto de configuração, validado na construção |
| `relperm.py` | permeabilidades relativas (contrato + Brooks–Corey) |
| `state.py` | flash gás–salmoura, mobilidades e portadores, sem ramos condicionais |
| `kinetics.py` | taxas de cristalização, captura, dissolução e destacamento |
| `equations.py` | as nove leis de conservação como **tabela**, e o resíduo |
| `observables.py` | dano, skin e balanços, derivados da mesma tabela |
| `flow.py` | velocidade total: uniforme (1D) ou Darcy misto RT–DG0 (2D) |
| `model.py` | malha, solver e marcha adaptativa |
| `fivespot.py` | o mesmo modelo num quarto de five-spot, com pressão acoplada |
| `physics.py` | catálogo dos mecanismos e como desligar cada um |
| `cases.py` | cenários nomeados, invariantes e o executor do lote |
| `blackbox.py` | caixa preta: caso em JSON → resposta; campanhas sobre matrizes de ensaio, com tabela CSV retomável |
| `campaign.py` | `solve_k` para planejamentos fatoriais com observável estabilizado |
| `chemistry/` | calibração das constantes de equilíbrio pelo PHREEQC (offline) |
| `verification.py` | testes que devolvem **dados**, não texto |
| `outputs.py` | CSV, VTK e figuras (o único módulo que escreve em disco) |
| `cli.py` | formatação e linha de comando |

A física não imprime nada e não escreve arquivos. A verificação devolve
dataclasses. A formatação vive só em `cli.py`. Isso permite usar os mesmos
resultados num relatório, numa asserção de `pytest` e numa tabela da
dissertação.

## As equações são dados

O sistema tem nove equações com três estruturas apenas, e `equations.py` as
declara como tabela:

```python
Equation("A", "cristais de sal em suspensão, por volume poroso",
         accumulation="pore", carrier="psi_salt",
         scale=lambda p: max(p.omega_0, 1e-3),
         source=lambda r: r.cry - r.dis_susp - r.ret_salt),
```

Consequências práticas: um erro de sinal fica visível na leitura, porque as
fontes aparecem lado a lado; acrescentar uma espécie (um segundo mineral, um
traçador) é acrescentar uma linha; e os balanços de massa de `observables.py`
são derivados desta mesma tabela, de modo que diagnóstico e resíduo não podem
discordar.

A soma das fontes de `Y`, `A` e `Sa` é identicamente nula, o que faz do sal uma
quantidade conservada por construção. `test_equations.py` verifica isso
numericamente sobre um estado arbitrário, sem rodar simulação.

### Acrescentar uma espécie

1. Uma linha em `EQUATIONS`.
2. Se houver reação nova, um campo em `Rates` e o seu cálculo em
   `compute_rates`.
3. Se ela integrar um inventário conservado, incluí-la nos `members` do
   `Balance` correspondente.

Nada mais. O espaço misto, a condição inicial, o escalonamento do Newton, o
upwind, a acumulação no tempo e os balanços saem da tabela.

## Quarto de five-spot (2D)

A física de `equations.py` não muda ao passar para duas dimensões. O que muda é
o escoamento: em vez de velocidade prescrita, ela vem de um solver de Darcy que
enxerga o dano, o que fecha o acoplamento de duas vias que o modelo 1D não
tinha.

```python
from saltfines import Params
from saltfines.fivespot import FiveSpotModel

# caso legado: no caso padrao, a 0,3 PVI o anel seco ainda e mais fino que
# uma celula da malha
m = FiveSpotModel(Params.legado(porosidade=0.2), "fivespot.msh", rate=1.0)
m.advance_to_pvi(0.3)
print(m.observables()["skin"])
```

Três decisões merecem registro.

**Pressão em formulação mista.** Raviart–Thomas para a velocidade e DG0 para a
pressão, e não uma pressão contínua diferenciada. O fluxo normal nas facetas
fica exatamente conservativo, e sem isso o transporte DG0 perderia a
conservação na precisão da máquina que o modelo 1D garante. Medido: vazão
injetada igual à produzida a 1e-14, parede impermeável a 1e-16, inventários de
sal e finos fechando em 1e-12.

**Parede deduzida por complemento.** A malha do repositório marca apenas os dois
poços; a fronteira externa fica sem marcador e, na formulação mista, o fluxo é
condição essencial e precisa de um. `label_walls` constrói a parede como
complemento exato dos marcadores existentes, sem tolerância geométrica.

**Skin sem intermediários.** Em 1D o skin precisava ser lido sobre um anel por
um mapeamento de Hawkins. Aqui a pressão no injetor é o dado, e o skin sai da
definição de van Everdingen com o fator de forma do domínio medido, não
tabelado. O modelo separa a parcela da permeabilidade absoluta da parcela da
mobilidade resolvendo, em paralelo, um campo de pressão sem dano.

### Escala das constantes cinéticas

As constantes do caso base foram ajustadas na escala 1D (`L = 100`, `u = 1`),
onde o tempo de trânsito é 30. O quarto de five-spot de lado unitário tem
trânsito da ordem de 0,2, cerca de 150 vezes menor: usar os mesmos valores ali
congela a cinética e o depósito de sal sai uma ordem de grandeza abaixo do
inventário disponível. `FiveSpotModel` reescala por padrão preservando os
números adimensionais (Damköhler e `λ·L`) e imprime a conversão. Com isso o 2D
reproduz o 1D de perto: `k/k₀ ≈ 0,013` no anel seco contra 0,016 em 1D, e 0,17
no banco contra 0,18 (medido no caso legado).

A malha de 1796 células **não resolve** o comprimento de cristalização
resultante (0,016 contra célula média de 0,034). O modelo avisa e estima o
refino necessário; os perfis junto ao poço ficam difusos, embora os indicadores
de poço, que integram a pressão, sejam bem menos sensíveis.

## Desligar cada física

Cada processo do modelo é um **mecanismo** nomeado em
[`physics.py`](physics.py), com a lei que o implementa, os parâmetros que o
controlam e os valores que o desligam. Dezesseis dos dezessete são desligáveis;
o escoamento não é, por ser o substrato.

```python
from saltfines import Params, physics

p = Params(**physics.disable("dissolucao_mineral", "inventario_de_finos"))
physics.active(p)      # o que sobrou ligado
```

A coluna "zera" do catálogo é um **contrato testado**: se um mecanismo declara
que anula um inventário, [`test_physics.py`](tests/test_physics.py) simula e
confere, e confere também que o mesmo inventário é não nulo com o mecanismo
ligado, para que o teste não passe por vacuidade.

## Lote de cenários

[`cases.py`](cases.py) traz dezesseis cenários em três grupos, todos sobre o
caso legado. A **escada de
desenvolvimento** reproduz a ordem em que o modelo foi construído, um mecanismo
por degrau, e cada degrau declara invariantes que o `pytest` verifica. É
documentação executável: se um degrau deixar de fazer o que o texto dele afirma,
o teste que falha diz qual afirmação caiu.

```bash
python -m saltfines batch --quick --group escada
python -m saltfines batch --csv resultados/lote.csv
```

Alguns resultados que o lote produz (perfil rápido, skin):

| cenário | skin | o que mostra |
|---|---|---|
| `sal_danoso` | 76,7 | só o canal do sal |
| `rocha_dissolve` | 72,6 | dissolver a rocha **reduz** o dano: abre poro |
| `finos_retidos` | 73,2 | finos da dissolução acrescentam pouco |
| `completo` | 115,6 | o menisco é o que faz os finos dominarem |
| `so_sal` + `so_finos` | 76,7 + 27,9 | isolados somam 104,6 |
| `sem_dano` | 0,0 | com `Sa` e `Sf` depositados, `k/k₀ ≡ 1` |

Os dois canais **se compõem**: juntos dão 115,6 contra os 104,6 da soma. A
amplificação de `lambda` responde por 3,4 desse excesso de 11; o resto
vem da não linearidade de `k/k₀ = KC(φ)/R` nos dois sólidos ao mesmo tempo.

## Calibração hidrogeoquímica

O subpacote [`chemistry/`](chemistry/README.md) audita `c_g`, `c_w`, `c_s` e
`omega_0` pelo PHREEQC 3. O PHREEQC roda **offline** e grava uma tabela
versionada; o modelo lê constantes dessa tabela e nunca chama o PHREEQC durante
a simulação, o que preserva o Newton monolítico e a conservação na precisão da
máquina.

A auditoria é das constantes do caso legado, e as correções que ela grava são
as do cenário `calibrado` (legado com `omega_0`, `c_s` e `c_g` convertidos). O
caso padrão não sai daqui: ele usa as constantes da validação contra o PHREEQC,
com `c_s` na salmoura saturada em CO₂, que a tabela do pacote não calcula.

```bash
python -m saltfines chemistry                          # a auditoria do legado
python -m saltfines chemistry --benchmarks             # os casos-teste
python -m saltfines chemistry --calibration calib.json # as correções do legado
```

A auditoria e os casos-teste rodam sem o Firedrake: os nomes que dependem dele
são carregados sob demanda (PEP 562) em `__init__.py`. O `phreeqpython` é
dependência **opcional**, necessária só para `--refresh` e `--benchmarks`.

## Resolução exigida pela cinética

Diferença numérica mais importante em relação a uma formulação com
precipitação instantânea: a cinética introduz **escalas de comprimento**. O
cristal percorre `u·τ_s/φ₀` antes de nuclear e `1/λ` antes de ser capturado, e
a malha precisa resolvê-las (`dx ≤ ℓ/5`). Abaixo disso os observáveis convergem
de forma não monótona e a "ordem observada" sai negativa, o que não é uma
ordem.

`python -m saltfines resolution` lista as escalas, aponta a limitante e sugere
o número de células. Com as escalas resolvidas a ordem fica em torno de 0.5,
que é o limite de Kuznetsov para esquemas monótonos de primeira ordem em
soluções com choque, e não um defeito de implementação.

## Testes

```bash
python -m pytest saltfines/tests -q              # ~4 min
python -m pytest saltfines/tests -q --runslow    # inclui convergência
```

Cobrem: validação de `Params`; a caixa preta (leitura e validação de casos e
matrizes, tabela, retomada, abortagem por erro sistemico, e um ciclo completo
num perfil minúsculo); a consistência do catálogo de mecanismos e o
contrato de cada desligamento; as invariantes de cada cenário e as comparações
entre cenários (com `--runslow`); a conversão massa/molalidade/volume e a
auditoria de unidades (sem PHREEQC); a identidade do flash avaliada no código UFL
real, e não numa reimplementação; as identidades de conservação da tabela de
equações; conservação de sal e finos na precisão da máquina ao longo de uma
marcha; o limite singular `τ_s → 0`; e uma **regressão** travada nos
observáveis da versão monolítica anterior, com tolerância relativa de 1e-9.

A injeção limitada por pressão tem testes próprios
([`tests/test_controle_pressao.py`](tests/test_controle_pressao.py)):

* com teto inatingível, o resultado é o da vazão imposta;
* a lei de controle vale no início de cada passo, e o teto de fato passa a
  valer, para que o teste não passe por vacuidade;
* o PVI é a integral de `u dt`, e a marcha fecha o alvo em volume injetado;
* sal e finos continuam conservados na precisão da máquina com `u` variável;
* o excesso de pressão permitido pela defasagem cai com o passo de tempo
  (`--runslow`);
* o five-spot recusa o interruptor;
* campanhas gravadas antes dos campos novos continuam retomáveis, e uma tabela
  antiga é recusada se o controle for ligado.

## Compatibilidade

No repositório de desenvolvimento (não distribuído aqui),
`../run_saltfines.py` é a camada fina de compatibilidade, sem física, para os
drivers de campanha que carregam o modelo por caminho e leem as constantes em
maiúsculas por `getattr`. Desde 16/10/2026 ela entrega o **caso legado**
(constantes, `main`, `solve_k`, `run_to_pvi` e a linha de comando antiga), que
é o que esses drivers esperam. A implementação monolítica anterior continua em
`../compositional_salt/3_phase_salt_and_fines_v3.py`. Código novo deve importar
o pacote.

## Hipóteses do modelo

1. Domínio 1D horizontal, homogêneo e isotérmico.
2. Fases incompressíveis com mistura aditiva em volume; todas as frações são
   volumétricas. O caso padrão cumpre isso desde 16/10/2026 (seção "Caso
   padrão e caso legado"). **O caso legado não cumpre**: `omega_0` e `c_s`
   estão na base mássica, o que infla o sal precipitado por ≈2,0×. Ver
   [`chemistry/`](chemistry/README.md) e `python -m saltfines chemistry`.
3. Velocidade de Darcy total uniforme no espaço. É a única aproximação do
   escoamento, e é **medida**: o defeito do balanço de água quantifica o volume
   que as reações criam ou consomem e que um `u` uniforme não acomoda. No tempo,
   `u` é constante com vazão imposta (o padrão) ou limitada pela pressão no poço
   com `use_pressure_control` (seção "Injeção limitada por pressão").
4. Equilíbrio local apenas na partição gás–salmoura; sal e mineral são
   cinéticos.
5. Pressão capilar e dispersão desprezadas.
6. Sólidos suspensos viajam na velocidade intersticial da fase que os carrega.
