# Guia do usuário

Como descrever um problema novo com as físicas que este modelo já tem, e como
acrescentar uma que ele ainda não tem.

Se você chegou agora, leia as três primeiras seções e rode os três comandos da
segunda. Dá para entender o que o modelo faz em uns dez minutos.

Se o que você quer é **rodar uma análise de sensibilidade** sem entrar no
código, o documento certo é o [SENSIBILIDADE.md](SENSIBILIDADE.md): o modelo
como caixa preta, um caso em JSON entra e o skin sai.

---

## 1. O que o modelo faz

CO₂ é injetado num aquífero salino. Oito processos acontecem ao mesmo tempo, e
o modelo resolve os oito acoplados:

1. **Deslocamento.** O CO₂ empurra a salmoura. A frente é um choque de
   Buckley–Leverett.
2. **Dissolução de CO₂.** Parte do CO₂ entra na fase líquida e acidifica a
   salmoura.
3. **Evaporação.** O gás carrega água. A água que o escoamento não consegue
   deslocar vai sendo removida, e forma-se a **zona seca** junto ao poço.
4. **Precipitação.** Na zona de secagem a salinidade sobe até a solubilidade e
   o sal cristaliza. Os cristais viajam com o escoamento.
5. **Captura do sal.** Os cristais são retidos, por filtração profunda ao longo
   do caminho e por encalhe onde a água acaba.
6. **Dissolução mineral.** A salmoura acidificada dissolve parte da rocha. Isso
   *abre* poro.
7. **Migração de finos.** Dissolver a matriz solta as partículas que ela
   cimentava; o menisco da drenagem arranca mais. Elas viajam na água e no gás,
   e são capturadas.
8. **Dano.** Sal e finos retidos fecham gargantas e reduzem a porosidade. A
   permeabilidade cai e aparece o *skin*.

O acoplamento que interessa é que os dois canais de dano **se compõem** em vez
de apenas somarem. Medido no lote de cenários (que roda sobre o caso legado,
ver abaixo): isolados dão skin 76,7 (sal) e 27,9 (finos); juntos dão 115,6, e
não 104,6.

**Dois casos de referência.** O caso padrão (`Params()`, `caso_base.json`) é
termodinamicamente consistente desde 16/10/2026: as constantes de equilíbrio
saem do PHREEQC (50 °C, 150 atm, NaCl 2,5568 mol/kgw) nas bases de volume que
as equações usam, e o horizonte é de 10 PVI, porque com a água no gás no valor
físico a zona seca demora a se formar. O caso anterior é o **caso legado**
(`Params.legado()`, `exemplos/caso_legado.json`), o dos resultados publicados.
O catálogo de cenários, a verificação numérica e os testes que simulam rodam
sobre o legado: com `c_w = 0,08` a zona seca se forma em frações de PVI, e
cada mecanismo aparece em segundos.

---

## 2. Primeiros comandos

O Firedrake precisa estar disponível (num venv próprio); veja
`docs/INSTALL.md` na raiz do repositório.

```bash
python -m saltfines physics      # o catálogo de físicas, e como desligar cada uma
python -m saltfines cases        # os cenários prontos
python -m saltfines batch --quick --group escada
```

O terceiro roda a **escada de desenvolvimento**: dez cenários, cada um
acrescentando um mecanismo ao anterior, com as invariantes conferidas ao final.
É a forma mais rápida de ver o que cada física acrescenta.

Para um caso só:

```bash
python -m saltfines run                          # caso padrão, 10 PVI
python -m saltfines run --params saltfines/exemplos/caso_legado.json --pvi 0.35 --sample 0.02
python -m saltfines cases --case sal_retido      # o que este cenário mostra
python -m saltfines physics --mechanism encalhe  # o detalhe de um mecanismo
```

---

## 3. O catálogo de físicas

Cada processo é um **mecanismo** nomeado, declarado em
[`physics.py`](physics.py). O catálogo diz, para cada um: o que é fisicamente,
a lei implementada, onde ela mora no código, quais parâmetros a controlam, e
**quais valores a desligam**.

| mecanismo | desliga com | zera |
|---|---|---|
| `deslocamento` | (não desligável) | — |
| `dissolucao_co2` | `c_g=0` | `M`, `D` |
| `evaporacao` | `c_w=0` | `A`, `Sa` |
| `precipitacao_de_sal` | `omega_0=0` | `Y`, `A`, `Sa` |
| `filtracao_de_sal` | `lambda_salt=0` | — |
| `encalhe` | `use_stranding=False` | — |
| `dissolucao_mineral` | `c_e=0` | `M`, `D` |
| `liberacao_de_finos` | `alpha_diss=0` | — |
| `inventario_de_finos` | `sigma_ai=0` | `N` |
| `destacamento_por_menisco` | `use_meniscus=False` | — |
| `filtracao_de_finos` | `lambda_fines=0` | — |
| `arraste_pelo_gas` | `chi_gas_fines=0` | — |
| `amplificacao_da_filtracao` | `b_lambda=0` | — |
| `dano_por_sal` | `beta_a=0` | — |
| `dano_por_finos` | `beta_f=0` | — |
| `kozeny_carman` | `use_kozeny_carman=False` | — |
| `dano_seletivo_ao_gas` | `gas_damage_split=0` (já é o padrão) | — |

A coluna "zera" é um **contrato testado**, não um comentário: se o mecanismo
declara que anula um inventário,
[`test_physics.py`](tests/test_physics.py) simula e confere, e confere também
que o mesmo inventário é não nulo com o mecanismo ligado (senão o teste
passaria por vacuidade).

### Dois processos não têm interruptor

E a razão é a mesma nos dois casos: são consequência de conservação, não
mecanismos independentes.

- **O transporte dos cristais suspensos.** Eles viajam no portador `psi_salt`,
  que é a velocidade intersticial da fase que os carrega. Não há como zerar
  isso sem parar o escoamento.
- **A precipitação quando a salmoura seca.** Com sal presente e água saindo, o
  sal *precisa* precipitar. Por isso `precipitacao_de_sal` é desligado tirando
  o sal (`omega_0 = 0`), e a outra via é desligar a `evaporacao`. É por isso
  também que um depende do outro no catálogo.

---

## 4. Descrever um problema novo

### 4.1 O jeito rápido: sobrepor parâmetros

```bash
python -m saltfines run --set omega_0=0.10 --set beta_a=2000 --pvi 2
```

```python
from saltfines import Model, Params

m = Model(Params(omega_0=0.10, beta_a=2000.0, mesh_cells=800))
m.advance_to_pvi(2.0)
print(m.observables()["skin_k"])
```

No caso padrão `c_s = 0,1441`, então `omega_0` precisa ficar abaixo disso; no
caso legado (`Params.legado(...)`) o teto é 0,26.

`Params` valida na construção. Uma combinação mal posta (porosidade fora de
(0,1), salinidade acima da solubilidade, faixa de `dt` vazia) falha ali, e não
depois de horas de campanha.

### 4.2 O jeito recomendado: descrever por mecanismos

Os cenários do catálogo partem do caso legado (`Case.params()` chama
`Params.legado()`), por isso o exemplo abaixo pode usar `omega_0 = 0,22`.
Escrever `off=("dissolucao_mineral", "inventario_de_finos")` diz o que o
cenário **investiga**. Escrever `c_e=0, sigma_ai=0` diz apenas o que ele
**configura**. A diferença aparece quando alguém volta ao caso meses depois, ou
quando um mecanismo passa a ser controlado por outro parâmetro.

```python
from saltfines import cases, physics

meu = cases.Case(
    name="salmoura_concentrada",
    doc="Aquífero perto da saturação, para ver se o dano satura junto "
        "com o inventário de sal disponível.",
    off=("dissolucao_mineral", "inventario_de_finos"),   # sem finos
    overrides={"omega_0": 0.22, "mesh_cells": 1200},
    pvi=0.5,
    checks=(
        cases.Check("há sal retido e há dano",
                    lambda r: r.totals["Sa"] > 0 and r.minimum["kappa"] < 1),
        cases.Check("nenhum fino aparece",
                    lambda r: r.totals["Sf"] == 0.0),
    ),
)

r = cases.run(meu)
print(r.summary())
print(r.failures())        # invariantes que não passaram, vazio se tudo bem
```

`physics.disable(*nomes)` devolve os overrides correspondentes, e levanta se
dois mecanismos discordarem sobre o mesmo parâmetro. `physics.only(*nomes)` faz
o contrário: deixa ligados **somente** os que você pedir.

```python
from saltfines import Params, physics

# só a precipitação de sal, sem nenhum canal de finos
p = Params(**physics.only("evaporacao", "precipitacao_de_sal",
                          "encalhe", "filtracao_de_sal", "dano_por_sal"))
print(physics.active(p))
```

### 4.3 As invariantes são o ponto

Um cenário sem `checks` roda, mas não afirma nada. As invariantes são o que
transforma o cenário em documentação executável: se a física mudar e o cenário
deixar de fazer o que o `doc` dele diz, o teste que falha aponta **qual
afirmação caiu**.

Escreva-as **qualitativas**: o que zera, o que aparece, qual sinal, qual ordem.
Valores numéricos travados pertencem ao teste de regressão, que já existe em
[`test_model.py`](tests/test_model.py) com tolerância de 1e-9.

Para comparar cenários entre si, use `CrossCheck`:

```python
cases.CrossCheck(
    doc="salmoura mais concentrada deposita mais sal",
    cases=("completo", "salmoura_concentrada"),
    test=lambda r: (r["salmoura_concentrada"].totals["Sa"]
                    > r["completo"].totals["Sa"]),
)
```

### 4.4 Rodar barato enquanto desenvolve

`Case.quick()` encolhe o domínio e o horizonte **mantendo `dx` constante**, o
que preserva as escalas de comprimento da cinética e portanto as propriedades
qualitativas. Os valores não são comparáveis entre os dois perfis; as
invariantes são.

```bash
python -m saltfines batch --quick --case completo --case calibrado
python -m saltfines batch --csv resultados/lote.csv     # perfil completo
```

### 4.5 Vazão imposta ou pressão limitada

Por padrão a vazão é imposta (`u_darcy`), e o dano aparece como aumento de
pressão no poço, sem limite. Um poço real opera com teto de pressão: atingido o
teto, a pressão para de subir e a vazão cai. O interruptor
`use_pressure_control` faz isso no modelo 1D.

```bash
python -m saltfines run --set use_pressure_control=true --set pressure_ceiling=1.5
```

```python
m = Model(Params(use_pressure_control=True, pressure_ceiling=1.5))
m.advance_to_pvi(10.0)
obs = m.observables()
print(obs["u_ratio"], obs["p_ratio"], m.t)
```

- **O que muda.** Só a condição de contorno da entrada. A cada passo,
  `u = min(u_darcy, u_darcy * pressure_ceiling / RD_ap)`, com o `RD_ap` do
  estado no início do passo. As equações do transporte, as closures e a
  discretização são as mesmas. `u` continua uniforme no espaço (H3) e passa a
  variar no tempo.
- **O teto.** `pressure_ceiling` é a sobrepressão máxima no poço em múltiplos da
  inicial à vazão nominal: `(α p_frac − p_médio) / (p_w − p_médio)` no início da
  injeção, com α ≈ 0,7–0,9. O valor depende do sítio, e o padrão 2,0 é só um
  exemplo.
- **O PVI deixa de ser proporcional ao tempo.** Use `m.pvi`, que acumula
  `∫ u dt / (φ₀ L)`. `advance_to_pvi` fecha o alvo em PVI. `p.pvi_scale` vale só
  à vazão nominal.
- **Observáveis.** `u_ratio` é a vazão do último passo sobre a nominal, e
  `p_ratio = u_ratio * RD_ap` é a sobrepressão relativa no poço. O histórico
  CSV de `saltfines run` traz as duas no fim. Com vazão imposta, `u_ratio = 1`
  e `p_ratio = RD_ap`.
- **A defasagem.** `u` fica fixo durante o passo, então a sobrepressão ao fim
  dele passa do teto pelo que `RD_ap` cresceu no passo, um erro O(Δt). No caso
  legado com teto 1,3 o excesso é de cerca de 2,6 % com o `dt_max` padrão e de
  0,75 % com `dt_max/4` (`test_controle_pressao.py`).
- **O que esperar em 1D.** Com `u` uniforme, os perfis em função do PVI quase não
  mudam. Mudam o tempo para injetar um dado volume e o peso relativo das
  cinéticas (`tau_salt`, `tau_men`, dissolução), porque injetar mais devagar
  equivale a cinética mais rápida. A realimentação espacial do dano no
  escoamento existe só no five-spot.
- **Só no 1D.** No five-spot a vazão do poço vem do solver de Darcy, e o modelo
  recusa o interruptor (`NotImplementedError`).

---

## 5. Outra geometria

### 5.1 Quarto de five-spot

```bash
python -m saltfines fivespot --mesh saltfines/exemplos/fivespot.msh --pvi 0.3 \
    --params saltfines/exemplos/caso_legado.json
```

O exemplo usa o caso legado: com o `c_w` físico do caso padrão, a 0,3 PVI o anel
seco junto ao injetor ainda é mais fino que uma célula da malha.

O modelo 2D é o mesmo, com a pressão acoplada por Darcy misto RT–DG0, que é o
que preserva a conservação de máquina no transporte DG0. Detalhes e armadilhas
(marcadores da malha, reescalonamento das constantes cinéticas) estão no README
principal.

### 5.2 Sua própria malha

`FiveSpotModel` espera marcadores para injetor e produtor; a parede é deduzida
como complemento exato dos marcadores existentes, então a sua malha só precisa
marcar os poços.

```python
from saltfines import Params
from saltfines.fivespot import FiveSpotModel

m = FiveSpotModel(Params(porosidade=0.2), "minha_malha.msh",
                  rate=1.0, well_radius=0.1)
m.advance_to_pvi(0.3)
```

Se a velocidade junto ao poço for muito maior que a média, deixe `courant` no
padrão: o passo de tempo sai de `min(φh/|u|)` e evita que o Newton gaste em
iterações o que se economizaria em passos.

---

## 6. Acrescentar física

### 6.1 Uma espécie nova

As nove leis de conservação são uma **tabela** em
[`equations.py`](equations.py). Acrescentar uma espécie é acrescentar uma
linha:

```python
Equation(
    "T", "tracador conservativo, por volume poroso",
    accumulation="pore",      # "pore" para phi*X, "bulk" para X
    carrier="psi_l",          # a fase que o transporta
    inlet=lambda p: 1.0,      # o que entra no contorno
    scale=lambda p: 1.0,      # ordem de grandeza, para o Newton
    source=None,              # ou uma soma de taxas nomeadas de `Rates`
)
```

Os balanços de massa em [`observables.py`](observables.py) são derivados da
mesma tabela, então o diagnóstico e o resíduo não têm como discordar.

### 6.2 Um mecanismo novo

1. Implemente a taxa em [`kinetics.py`](kinetics.py) e acrescente o campo
   correspondente a `Rates`.
2. Ligue-a na tabela de `equations.py`, como fonte de alguma linha.
3. Acrescente o parâmetro que a controla em [`parameters.py`](parameters.py),
   **com um valor padrão que preserve o comportamento atual**.
4. Declare o mecanismo em [`physics.py`](physics.py), incluindo `off` e, quando
   houver, `silences`.
5. Rode `python -m pytest saltfines/tests -q`. O teste de regressão em
   `test_model.py` confirma que o caso legado não mudou, e o contrato de
   `test_physics.py` confirma que o interruptor faz o que promete.

O passo 4 não é burocracia: sem ele o mecanismo fica invisível para a CLI, para
os cenários e para os testes, e volta a ser um valor mágico espalhado por
scripts.

### 6.3 Um interruptor que não existe ainda

Nem todo mecanismo se desliga por um parâmetro que já existe. Dois precisaram
de um booleano novo (`use_stranding`, `use_kozeny_carman`). O padrão é sempre
`True`, de modo que nenhum dos dois casos de referência muda, e a mudança no
código é uma linha:

```python
if not p.use_stranding:          # ramo de Python: ligado, o grafo UFL
    return g_pore * filtracao    # e identico ao de antes do interruptor
```

---

## 7. Verificar o que você fez

```bash
python -m pytest saltfines/tests -q              # ~5 min
python -m pytest saltfines/tests -q --runslow    # inclui o lote e a convergência
python -m saltfines verify --quick               # relatório de verificação
python -m saltfines resolution --cells 300       # a malha resolve a cinética?
python -m saltfines batch --quick                # o lote, com as invariantes
```

`resolution` merece atenção. A precipitação **cinética** introduz escalas de
comprimento que uma formulação com precipitação instantânea não tem: o cristal
percorre `u·τ_s/φ₀` antes de nuclear e `1/λ` antes de ser capturado. Se a malha
não resolver a menor delas (`dx ≤ ℓ/5`), os observáveis convergem de forma não
monótona e a "ordem observada" sai negativa, o que não é uma ordem. O comando
lista as escalas, aponta a limitante e sugere o número de células.

---

## 8. Mapa dos arquivos

| arquivo | o que tem |
|---|---|
| [`parameters.py`](parameters.py) | `Params`: o único ponto de configuração, validado na construção |
| [`physics.py`](physics.py) | o catálogo de mecanismos e como desligar cada um |
| [`cases.py`](cases.py) | cenários nomeados, invariantes e o executor do lote |
| [`blackbox.py`](blackbox.py) | caixa preta para sensibilidade: caso em JSON, matriz de ensaios, tabela CSV |
| [`state.py`](state.py) | flash gás–salmoura, mobilidades e portadores, sem ramos |
| [`kinetics.py`](kinetics.py) | as taxas: cristalização, captura, dissolução, destacamento |
| [`equations.py`](equations.py) | as nove leis de conservação como tabela, e o resíduo |
| [`observables.py`](observables.py) | dano, skin e balanços, derivados da mesma tabela |
| [`flow.py`](flow.py) | velocidade total: uniforme (1D) ou Darcy misto RT–DG0 (2D) |
| [`model.py`](model.py) | malha, solver e marcha adaptativa |
| [`fivespot.py`](fivespot.py) | o mesmo modelo em 2D, com pressão acoplada |
| [`chemistry/`](chemistry/README.md) | calibração das constantes de equilíbrio pelo PHREEQC |
| [`verification.py`](verification.py) | testes que devolvem dados, não texto |
| [`cli.py`](cli.py) | toda a formatação e a linha de comando |

A física não imprime nada e não escreve arquivos. A verificação devolve
dataclasses. A formatação vive só em `cli.py`. É o que permite usar o mesmo
resultado num relatório, numa asserção de `pytest` e numa tabela da
dissertação.

---

## 9. Armadilhas conhecidas

**No caso legado, `omega_0` e `c_s` estão em base mássica.** O artigo que
originou o modelo declara isso explicitamente, mas as equações de porosidade e
de volume de poro exigem volumes. O legado foi mantido sem correção, para
reproduzir os resultados já publicados; `python -m saltfines chemistry` mostra o
tamanho do efeito (fator ≈ 2 no sal depositado). Detalhes em
[`chemistry/README.md`](chemistry/README.md). O caso padrão não tem esse
problema: suas constantes estão nas bases de volume, com `omega_0` na salmoura
sem CO₂ e `c_s` na salmoura saturada em CO₂ (ver o docstring de `Params`).

**Os números medidos deste guia são do caso legado.** Os skins do lote, os
efeitos da dissolução e do menisco abaixo e a ordem de convergência foram
medidos sobre o legado. No caso padrão, com `c_e` 13 vezes menor e a secagem
51 vezes mais lenta, os valores mudam e ainda precisam ser medidos.

**`beta_a` e `beta_f` são provisórios.** Estão declarados como tal em
`parameters.py` e como *mock* na Tabela 1 do artigo. Como o dano entra por
`R = 1 + beta_a·Sa + beta_f·Sf`, só o produto tem significado enquanto nenhum
dos dois estiver calibrado contra core-flood.

**Dissolver a rocha *reduz* o dano.** Medido: o skin cai de 76,7 para 72,6 ao
ligar `dissolucao_mineral` sozinha, porque abrir poro compensa. O efeito
líquido da dissolução só vira dano pelos finos que ela solta.

**O menisco domina o canal dos finos.** Os finos liberados pela dissolução
depositam `Sf = 0,006`; com o destacamento por menisco ligado, `Sf = 0,159`,
vinte e sete vezes mais. Se você desligar `destacamento_por_menisco`, o canal
dos finos praticamente some.

**A ordem de convergência é 0,5, não 1.** É o limite de Kuznetsov para esquemas
monótonos de primeira ordem em soluções com choque, e não um defeito de
implementação. Para segunda ordem seria preciso DG1 com limitador de
inclinação, que o resíduo já admite sem reescrita.

**O balanço de água não fecha, e isso é de propósito.** Em 1D a velocidade
total é uniforme, e o defeito do balanço de água *mede* essa hipótese: é
exatamente o volume que as reações criam ou consomem e que um `u` uniforme não
acomoda. Sal e finos, esses sim, fecham na precisão da máquina.
