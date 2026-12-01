# Análise de sensibilidade com o saltfines

Como usar o modelo como uma **caixa preta**: entram parâmetros, sai um número
(o *skin* de dano de formação). Este guia é para quem vai planejar e rodar uma
campanha de sensibilidade (ANOVA, planejamento fatorial) e não precisa ler o
código. Quem quiser entender o modelo por dentro tem o [README](README.md) e
o [GUIA](GUIA.md).

---

## 1. O que o modelo calcula

CO₂ seco é injetado num aquífero salino unidimensional. A água evapora para o
gás, o sal cristaliza e é capturado, a salmoura acidificada dissolve parte da
rocha e solta partículas finas, que também são capturadas. Sal e finos retidos
fecham gargantas e reduzem a porosidade; a permeabilidade cai e aparece o
*skin* no poço injetor. Tudo isso é resolvido de forma acoplada, e a
formulação está descrita nos Capítulos 2 e 3 da dissertação.

Para uma campanha, o que interessa é: **um caso é um conjunto de parâmetros;
o resultado é um observável ao final da injeção** (por padrão 10 volumes
porosos injetados, PVI; ver a seção 1.1). O observável padrão é `skin_k`, o skin calculado pela
permeabilidade absoluta (fórmula de Hawkins). Os outros observáveis saem
sempre junto, na mesma tabela.

| resposta   | o que é |
|------------|---------|
| `skin_k`   | skin pela permeabilidade absoluta: o dano de formação no sentido de Hawkins (**padrão**) |
| `skin_ap`  | skin aparente, que inclui a mobilidade total: o que um teste de pressão no poço mediria |
| `RD`, `RD_ap` | razão de dano, `1 + s/(ln(r_e/r_w) − 3/4)`, a partir de `skin_k` e de `skin_ap` |
| `RP`, `IP_ratio` | razão de produtividade e razão de injetividade, ambas `1/RD` |
| `FD`       | fator de dano, `1 − 1/RD` (fração da injetividade perdida) |
| `k_glob`   | média harmônica de `k/k0` no domínio |
| `J`        | impedância da coluna, relativa ao instante inicial |

### 1.1 O caso padrão e o caso legado

Desde 16/10/2026 o caso padrão (`saltfines template`, `caso_base.json`) é
**termodinamicamente consistente**. As cinco constantes de equilíbrio (`c_s`,
`omega_0`, `c_g`, `c_w`, `c_e`) saem do PHREEQC num único estado (50 °C,
150 atm, NaCl 2,5568 mol/kgw), cada uma na base de volume em que as equações a
usam (seção 5). Com a água no gás no valor físico (`c_w` 51 vezes menor que o
anterior), a secagem junto ao poço é lenta: a zona seca avança cerca de 0,3 %
do domínio por PVI. Por isso o horizonte padrão passou de 0,35 para 10 PVI.
Os números do caso padrão ainda não foram medidos.

O caso anterior continua disponível como **caso legado**, em
[`exemplos/caso_legado.json`](exemplos/caso_legado.json): é o dos resultados
publicados (artigo CILAMCE, dissertação). Nele, com 1000 células e PVI 0,35, o
modelo dá `skin_k = 114,5`, `skin_ap = 10,9`, `RD = 15,7` e `FD = 0,94`.

---

## 2. Instalação

O modelo roda sobre o [Firedrake](https://www.firedrakeproject.org/), que
precisa estar instalado antes (ele não é instalado pelo `pip` abaixo). Em geral
ele vive num ambiente virtual próprio; ative-o e instale o pacote
uma única vez:

```bash
source /caminho/para/venv-firedrake/bin/activate
git clone https://github.com/fabio517/saltfines
cd saltfines                # raiz do repositório, onde está o pyproject.toml
pip install -e .
saltfines --help
```

A partir daí o comando `saltfines` funciona em qualquer diretório. Sem
instalar, a alternativa é rodar sempre da raiz do repositório, com `python -m saltfines` no lugar de
`saltfines`.

O `pip install -e .` baixa o `setuptools` para construir o pacote; numa
máquina sem acesso à rede, instale o `setuptools` antes e use
`pip install --no-build-isolation -e .`.

Sem o Firedrake, o pacote ainda instala e os comandos que não simulam
funcionam: `template`, `campaign --check`, `physics`, `cases` e `chemistry`.
Isso permite preparar e validar o caso e a matriz num computador comum e
levar os arquivos para a máquina que tem o Firedrake.

Recomendação para campanhas: `export OMP_NUM_THREADS=1` antes de rodar. O
Firedrake não ganha com várias threads por processo; o paralelismo útil é
entre casos (seção 4.5).

---

## 3. Um caso em cinco minutos

```bash
saltfines template caso.json        # 1. gera o caso padrão para editar
# 2. abra caso.json e altere o que quiser
saltfines evaluate caso.json        # 3. roda (cerca de 20 min) e imprime o skin
```

Para experimentar o fluxo em poucos minutos, use o caso legado
(`saltfines evaluate saltfines/exemplos/caso_legado.json`, a partir da
raiz do repositório, cerca de 2,5 min) ou encurte
o horizonte (`--pvi 1`). A saída termina com uma linha do tipo
`skin_k = 114.494` (este valor é o do caso legado). Com `--out
resultado.json` a avaliação completa é gravada: todos os observáveis, os
erros de balanço de massa, os parâmetros efetivamente usados, o número de
passos e o histórico da resposta ao longo da injeção.

Sobreposições rápidas, sem editar o arquivo:

```bash
saltfines evaluate caso.json --set beta_a=2000 --set tau_salt=0.5
saltfines evaluate caso.json --cells 500 --pvi 0.2
```

Um nome de parâmetro errado é recusado na hora, com a lista dos nomes
válidos; uma combinação fisicamente inválida (por exemplo `omega_0` acima de
`c_s`) também.

---

## 4. Uma campanha

### 4.1 O arquivo de caso

`saltfines template` grava um JSON com esta estrutura:

```json
{
  "_leia_me": ["..."],
  "versao": 1,
  "descricao": "Caso padrao do saltfines, termodinamicamente consistente (...)",
  "resposta": "skin_k",
  "pvi": 10.0,
  "amostragem_pvi": 0.25,
  "parametros": {
    "dominio_e_numerica": {"domain_length": 100.0, "mesh_cells": 1000, "...": "..."},
    "petrofisica_e_fluidos": {"porosidade": 0.3, "...": "..."},
    "...": "..."
  },
  "variacao": 0.5,
  "fatores": {
    "A": {"parametro": "porosidade", "baixo": 0.15, "alto": 0.45, "descricao": "porosidade inicial phi0"},
    "B": {"parametro": "visc_gas", "baixo": 0.007, "alto": 0.021, "descricao": "viscosidade do CO2"},
    "...": "..."
  }
}
```

* `parametros`: todos os parâmetros do modelo, agrupados só para leitura (os
  nomes dos grupos não importam; o que vale é o nome de cada parâmetro). O
  arquivo é completo de propósito: guardado junto dos resultados, ele os
  reproduz.
* `fatores`: a correspondência entre as colunas da matriz de ensaios (`A`,
  `B`, ...) e os parâmetros, com os valores físicos dos níveis `-1` (`baixo`)
  e `+1` (`alto`). O modelo grava dezesseis fatores típicos, com níveis a
  ±50 % do caso padrão; apague os que não entram no seu planejamento e ajuste
  os níveis dos que ficam. Um nível `null` usa a regra `base × (1 ∓ variacao)`.
* `resposta`: qual observável vai para a coluna `resposta` da tabela.
* `pvi`: o horizonte. `amostragem_pvi` é a cadência com que a resposta é
  amostrada; deixe como está, é a mesma do resto do pacote.

Chaves iniciadas por `_` são comentários e podem ser acrescentadas à vontade.

### 4.2 A matriz de ensaios

É a que o Design-Expert exporta e que o grupo já usa: uma linha por ensaio,
sem cabeçalho, colunas `StdOrder`, `RunOrder` e uma por fator, na ordem em que
o caso os declara, com os níveis codificados `-1`/`+1`:

```
1	262	-1	-1	-1	-1
2	7	1	-1	-1	1
...
```

Tabulação, ponto e vírgula, vírgula ou espaços servem como separador; vírgula
decimal é aceita, assim como as codificações que o Excel produz (UTF-8,
"Texto Unicode" em UTF-16 e cp1252). Com cabeçalho, as colunas são
reconhecidas pelo nome, o que
permite duas coisas a mais: usar só algumas letras, e dar **valores físicos
diretamente**, sem codificação, com o nome do parâmetro na coluna:

```
StdOrder;porosidade;beta_a
1;0,25;1500
2;0,35;800
```

Um exemplo completo está em [`exemplos/`](exemplos/): `caso_3_fatores.json`
(três fatores, 250 células) e `matriz_2_3.txt` (o fatorial 2³
correspondente). O exemplo usa as constantes do caso legado, para que a
campanha inteira rode em minutos; para resultados, parta de `caso_base.json`.

### 4.3 Conferir e rodar

```bash
saltfines campaign caso.json matriz.txt --out resultados.csv --check
saltfines campaign caso.json matriz.txt --out resultados.csv
```

Com `--check` nada é simulado: o caso e a matriz são validados e o comando
lista, ensaio por ensaio, os valores físicos que cada um vai usar. Vale a
pena olhar essa lista antes de deixar uma campanha de horas rodando.

Sem `--check`, antes de simular qualquer coisa todos os ensaios são
convertidos em parâmetros e validados; um nível impossível é apontado pelo
`StdOrder` e nada roda. Depois, a cada ensaio concluído:

* a tabela é reescrita inteira, ordenada por `StdOrder`;
* uma linha de progresso mostra o valor, o tempo do ensaio e a estimativa de
  término (mediana dos tempos × ensaios restantes).

O caso resolvido é gravado ao lado da tabela (`resultados.caso.json`). Guarde
os dois juntos: é o que permite reproduzir a campanha meses depois.

### 4.4 A tabela de resultados

Uma linha por ensaio, na ordem de `StdOrder`, com as colunas:

| coluna | conteúdo |
|--------|----------|
| `StdOrder`, `RunOrder` | copiados da matriz |
| `A`, `B`, ... | os níveis codificados (ou os valores físicos, se a matriz era de valores) |
| `resposta` | **o número que vai para a ANOVA**: o observável escolhido em `resposta` |
| `k_glob`, `J`, `skin_k`, `skin_ap`, `RD`, `RD_ap`, `RP`, `FD`, `IP_ratio` | todos os observáveis, sempre |
| `salt_err`, `fines_err`, `water_err` | erros relativos de balanço; sal e finos devem ficar em ~1e-12; a água não fecha por hipótese do modelo (~1e-2) |
| `pvi_final`, `passos`, `cortes`, `tempo_s` | diagnóstico numérico do ensaio |
| `status`, `erro` | `ok` ou `falhou`, com a mensagem |

Por padrão a tabela usa `;` como separador e vírgula decimal, que é o que o
Excel e o Minitab em português leem diretamente, e o mesmo formato das
tabelas anteriores do grupo. Para vírgula como separador e ponto decimal (R,
pandas), use `--formato en`.

Um ensaio que falha recebe `status = falhou`, resposta vazia e a mensagem de
erro; a campanha segue e, ao final, o comando termina com código de saída 2
(útil em scripts). Três falhas seguidas em menos de cinco segundos cada
indicam um erro de configuração e não um ponto ruim do planejamento, e a
campanha é abortada (desative com `--no-fail-fast`).

Se a tabela for gravada dentro do repositório, lembre que arquivos `.csv`
não estão no `.gitignore` do grupo: coloque-a numa pasta `resultados/`
(ignorada) ou faça o commit de propósito.

### 4.5 Retomar, paralelizar, estimar o custo

**Retomada.** Rodar o mesmo comando de novo refaz só o que falta: os ensaios
com `status = ok` na tabela existente são mantidos, os que falharam são
refeitos. A retomada é recusada quando a tabela existente foi gerada por
outro caso (qualquer parâmetro, `--cells`, `--pvi`, `--set`, a resposta ou
os níveis diferentes) ou por outra matriz, porque misturar resultados de dois
casos numa tabela é uma forma silenciosa de corromper a análise; nesses
casos use outro `--out`, ou `--no-resume` para refazer tudo. Um arquivo
`resultados.csv.lock` existe enquanto a campanha roda e impede que uma
segunda sessão grave a mesma tabela.

**Paralelismo.** `--workers N` roda `N` ensaios ao mesmo tempo, cada um num
processo próprio com o seu Firedrake (cerca de 360 MB de memória cada). Numa
máquina de oito núcleos, `--workers 8` divide o tempo total por oito.

**Custo.** Medido no caso padrão (PVI 10, um processo, 20/10/2026): com 1000
células são 15 000 passos de tempo (`dt_max = 0,02`) e 22 min por ensaio
(`skin_k = 78,9`); com 400 células, 17,7 min (`skin_k = 78,4`, 0,6 % abaixo,
mas com o comprimento de cristalização em 2,7 células, abaixo das 5
recomendadas). O número de passos é fixado pelo horizonte e por `dt_max`, não
pela malha, e cada passo é barato (cerca de 0,09 s, com duas iterações de
Newton em média), de modo que reduzir a malha economiza pouco. Para 256
ensaios: cerca de 94 h num processo e 5 h com 20.

Medido no caso legado (PVI 0,35, um processo):

| células | tempo por ensaio | `skin_k` | 256 ensaios | 512 ensaios |
|--------:|-----------------:|---------:|------------:|------------:|
| 1000    | 2,6 min          | 114,5    | 11 h        | 22 h        |
| 500     | 1,2 min          | 116,8    | 5 h         | 10 h        |
| 250     | 0,55 min         | 120,4    | 2,4 h       | 4,7 h       |

A malha de 1000 células é a do caso base da dissertação e a do caso padrão.
No caso legado, para uma triagem de efeitos principais, 500 células custam
metade com um desvio sistemático de 2 % no skin, que se cancela em grande parte na estimativa dos efeitos; abaixo
disso a malha deixa de resolver a escala de comprimento da cristalização.
`saltfines resolution --params caso.json --cells N` diz se a malha resolve as
escalas do seu caso (os parâmetros cinéticos mudam as escalas). Escolha o
número de células no próprio caso (`mesh_cells`) ou com `--cells N` na linha
de comando, que vale para todos os ensaios.

---

## 5. Referência dos parâmetros

Todas as grandezas são adimensionais e coerentes entre si: com `u_darcy = 1` e
`domain_length = 100`, uma unidade de tempo corresponde a `u/(φ0 L) = 1/30`
de volume poroso injetado. Frações são volumétricas nas equações; a origem
das constantes de equilíbrio do caso padrão está no fim desta seção.

**Domínio e numérica** (`dominio_e_numerica`)

| parâmetro | base | significado |
|---|---:|---|
| `domain_length` | 100 | comprimento do domínio 1D |
| `mesh_cells` | 1000 | número de células (Δx = L/N); ver a tabela de custo |
| `dt_init` | 0,005 | passo de tempo inicial; o controlador ajusta |
| `dt_min` | 1e-7 | passo mínimo; abaixo dele o ensaio é declarado falho |
| `dt_max` | 0,02 | teto do passo adaptativo |

**Petrofísica e fluidos** (`petrofisica_e_fluidos`)

| parâmetro | base | significado |
|---|---:|---|
| `porosidade` | 0,30 | porosidade inicial φ0 |
| `visc_gas` | 0,014 | viscosidade do CO₂ |
| `visc_water` | 0,55 | viscosidade da salmoura |
| `u_darcy` | 1,0 | velocidade de Darcy total, uniforme; fixa a escala de tempo |

**Equilíbrio gás–salmoura** (`equilibrio`)

| parâmetro | base | legado | significado |
|---|---:|---:|---|
| `c_g` | 0,026302 | 0,16 | CO₂ dissolvido na salmoura saturada, como inchamento aparente da salmoura |
| `c_w` | 0,0015588 | 0,08 | água carregada pelo gás saturado (vapor), em volume |
| `c_s` | 0,14410 | 0,26 | solubilidade da halita, em volume de cristal por volume de salmoura **saturada em CO₂** |
| `omega_0` | 0,065135 | 0,13 | salinidade inicial do aquífero, em volume de cristal por volume de salmoura **sem CO₂**; precisa ser ≤ `c_s` |

**Permeabilidades relativas, Brooks–Corey** (`brooks_corey`)

| parâmetro | base | significado |
|---|---:|---|
| `s_gr`, `s_wr` | 0; 0,558 | saturações residuais de gás e de água |
| `n_g`, `n_w` | 3,2; 2,9 | expoentes do gás e da água |
| `krg_max`, `krw_max` | 0,3319; 1,0 | pontos finais |

**Cinética do sal** (`cinetica_do_sal`)

| parâmetro | base | significado |
|---|---:|---|
| `tau_salt` | 0,2 | tempo de relaxação da cristalização e da redissolução; define a escala `u·τ/φ0` que a malha precisa resolver |
| `lambda_salt` | 0,5 | coeficiente de filtração dos cristais (1/comprimento) |
| `tau_strand` | 0,05 | tempo do encalhe dos suspensos quando a água seca |
| `sl_film` | 0,02 | saturação de água abaixo da qual o encalhe atua |
| `chi_gas_salt` | 0,0 | fração dos cristais transportada pelo gás (0 a 1) |
| `use_stranding` | true | liga ou desliga o encalhe |

**Finos** (`finos`)

| parâmetro | base | significado |
|---|---:|---|
| `sigma_ai` | 0,04 | inventário inicial de finos aderidos à rocha |
| `b_mrf` | 1,0 | expoente da função de retenção máxima |
| `tau_men` | 0,1 | tempo do destacamento pelo menisco |
| `use_meniscus` | true | liga ou desliga o destacamento pelo menisco |
| `lambda_fines` | 0,5 | coeficiente de filtração dos finos (1/comprimento) |
| `b_lambda` | 5,0 | amplificação da filtração pelo sólido já retido |
| `chi_gas_fines` | 1,0 | fração dos finos transportada pelo gás (0 a 1) |

**Dissolução mineral** (`dissolucao_mineral`)

| parâmetro | base | significado |
|---|---:|---|
| `c_e` | 0,0011720 | mineral dissolvido por volume de salmoura saturada em CO₂ (calcita; legado: 0,015) |
| `gamma_diss` | 0,042 | soluto liberado por volume de rocha dissolvida; lido como a fração carbonática da rocha |
| `alpha_diss` | 0,075 | finos liberados por volume de rocha dissolvida |
| `eps_diss` | 15,0 | tempo característico da reação |
| `phi_max_ratio` | 1,05 | teto de porosidade, φmax/φ0, que limita a dissolução |
| `phi_min_ratio` | 0,20 | piso de porosidade, φmin/φ0, que limita a deposição |

**Dano** (`dano`)

| parâmetro | base | significado |
|---|---:|---|
| `beta_a` | 1000 | coeficiente de dano do sal retido (provisório, pendente de calibração) |
| `beta_f` | 500 | coeficiente de dano dos finos retidos (idem) |
| `n_kc` | 3,0 | expoente de Kozeny–Carman |
| `use_kozeny_carman` | true | liga ou desliga a parcela do dano pela perda de porosidade |
| `gas_damage_split` | 0,0 | fração do dano que recai sobre a permeabilidade relativa ao gás (0 = toda na absoluta) |

**Geometria do skin** (`geometria_do_skin`)

| parâmetro | base | significado |
|---|---:|---|
| `r_w` | 0,1 | raio do poço |
| `r_skin` | 10 | raio que o domínio 1D representa |
| `r_e` | 500 | raio de drenagem |

**Injeção** (`injecao`): `c_inlet` (1,0), fração de CO₂ na corrente injetada;
`use_pressure_control` (false), que troca a vazão imposta por vazão limitada
pela pressão no poço; e `pressure_ceiling` (2,0), o teto dessa pressão em
múltiplos da sobrepressão inicial, lido só com o interruptor ligado (ver
`GUIA.md`, seção 4.5). Uma tabela de campanha gravada antes desses dois campos
continua retomável: o `.caso.json` antigo é completado com os valores acima.

**Salvaguardas numéricas** (`salvaguardas_numericas`): `s_min`, `q_floor`,
`tiny` são pisos numéricos e não devem entrar num planejamento.

**Interruptores como fatores.** Um parâmetro `use_*` pode ser fator: os
níveis são `false` (−1) e `true` (+1), e só esses dois; um ponto central não
tem sentido para um interruptor e é recusado. Parâmetros cuja base é zero
(`chi_gas_salt`, `s_gr`, `gas_damage_split`) exigem `baixo` e `alto`
explícitos, porque a regra multiplicativa daria dois níveis iguais; o caso é
recusado ao carregar, e não depois de horas de simulação.

**De onde vêm as constantes de equilíbrio.** No caso padrão, as cinco saem do
PHREEQC 3.8.6 (`pitzer.dat`) a 50 °C, 150 atm e NaCl 2,5568 mol/kgw (13 % em
massa), pelo teste V01 da validação contra o PHREEQC. O par
`omega_0`/`c_s` está em base mista de propósito: o modelo dilui a salinidade
pelo CO₂ dissolvido, e a halita precipita onde a salmoura já está saturada de
CO₂. Assim, a fração de água que precisa evaporar até a halita precipitar
concorda com o PHREEQC a 2·10⁻⁵ (com as duas constantes sem CO₂ o erro seria
de 2,4 %). Ao variar `omega_0` numa campanha, mantenha a mesma base.

Nem tudo ficou consistente. As viscosidades e as permeabilidades relativas
são as declaradas (`visc_water = 0,55` é a da água pura a 50 °C; a salmoura
com CO₂ tem cerca de 0,76 mPa·s), as constantes não variam ao longo da
evaporação, e `c_g` faz dois papéis (inchamento da salmoura e massa de CO₂)
com um valor só. Os `beta_*` continuam provisórios.

No caso legado, `c_s` e `omega_0` vieram da fonte em fração mássica (26 % em
massa para `c_s`), o que infla o sal depositado por um fator de cerca de dois,
e `c_g`, `c_w` e `c_e` são valores agregados. `saltfines chemistry` audita
essas constantes.

---

## 6. Como biblioteca

```python
from saltfines import evaluate, run_campaign, CaseFile

r = evaluate("caso.json", {"beta_a": 1500.0})
print(r.resposta, r.observaveis["skin_ap"], r.status)

resumo = run_campaign("caso.json", "matriz.txt", "resultados.csv",
                      workers=4, formato="en")
print(resumo.concluidos, resumo.falhas)

caso = CaseFile.load("caso.json")
caso.values_for({"A": -1, "B": 1})     # niveis codificados -> parametros
```

`evaluate` nunca levanta exceção numa campanha: devolve `status = "falhou"` e
resposta `NaN`. Para depurar um caso, `evaluate(..., on_fail="raise")`.

---

## 7. Problemas comuns

* **`No module named saltfines`**: o ambiente virtual do Firedrake não está
  ativo, ou o pacote não foi instalado (`pip install -e .`), ou o comando foi
  rodado de fora da raiz do repositório sem instalar.
* **`parametro(s) desconhecido(s)`**: nome errado no JSON, na matriz ou no
  `--set`; a mensagem lista os nomes válidos.
* **`a matriz tem N coluna(s) de fator ... mas o caso declara M`**: a matriz
  sem cabeçalho precisa ter exatamente um fator por letra declarada no caso;
  apague do caso os fatores que não usa ou acrescente um cabeçalho à matriz.
* **`foi gerada por outro caso`** ou **`a matriz mudou`**: a tabela em `--out`
  veio de outra campanha; use outro `--out` ou `--no-resume`.
* **`outra sessao parece estar gravando nesta tabela`**: há um
  `resultados.csv.lock` de uma campanha em andamento ou interrompida à força;
  confirme que nada está rodando e apague o `.lock`.
* **`nao foi possivel gravar ... aberto em outro programa`**: a tabela está
  aberta no Excel; feche-a e rode de novo, a campanha retoma de onde parou.
* **`Newton falhou com dt < dt_min`**: o ensaio não convergiu; aparece como
  `falhou` na tabela. Costuma vir de níveis extremos (viscosidades muito
  baixas, `tau_salt` muito pequeno). Verifique o ensaio isolado com
  `evaluate --set ...` antes de estreitar os níveis.
* **Ensaios muito lentos**: `tau_salt` pequeno e `dt_max` grande fazem o
  controlador cortar o passo repetidas vezes (`cortes` alto na tabela). Reduza
  `dt_max` no caso ou aumente o número de células apenas se a resolução
  exigir.
