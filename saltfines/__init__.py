"""saltfines: injecao de CO2 em aquifero salino com dano de formacao acoplado.

O sal precipitado e descrito com a MESMA estrutura dos finos, em tres estagios:
liberacao (supersaturacao ou destacamento por menisco), transporte na fase que
efetivamente o carrega, e captura por filtracao profunda. Os dois canais se
compoem porque o coeficiente de filtracao cresce com o solido ja retido.

Volumes finitos DG0 com upwind de um ponto, Euler implicito e Newton semisuave
monolitico sobre nove campos, implementado em Firedrake. O mesmo residuo roda
em uma dimensao, com velocidade prescrita, e num quarto de five-spot 2D, onde a
velocidade vem de um Darcy misto que enxerga o dano e fecha o acoplamento de
duas vias entre permeabilidade e escoamento.

Organizacao
-----------
    parameters   Params: o unico ponto de configuracao, validado na construcao
    relperm      permeabilidades relativas (contrato + Brooks-Corey)
    state        flash gas-salmoura, mobilidades e portadores, sem ramos
    kinetics     taxas de cristalizacao, captura, dissolucao e destacamento
    equations    as nove leis de conservacao como TABELA, e o residuo
    observables  dano, skin e balancos derivados da mesma tabela
    model        malha, solver e marcha adaptativa
    flow         velocidade: prescrita em 1D, Darcy misto em 2D
    fivespot     quarto de five-spot 2D com pressao de poco e skin medido
    physics      catalogo dos mecanismos e como desligar cada um
    cases        cenarios nomeados, invariantes e o executor do lote
    blackbox     caixa preta: caso em JSON -> resposta; campanhas em CSV
    campaign     solve_k para planejamentos fatoriais (criterio estabilizado)
    chemistry    calibracao das constantes de equilibrio (PHREEQC offline)
    verification testes que devolvem dados, nao texto
    outputs      CSV, VTK e figuras
    cli          formatacao e linha de comando

Uso rapido
----------
    from saltfines import Model, Params

    m = Model(Params())                    # caso padrao (docstring de Params)
    m.advance_to_pvi(10.0)                 # o horizonte do caso padrao
    obs = m.observables()
    print(obs["skin_k"], obs["RD"], obs["salt_err"])

O caso padrao e termodinamicamente consistente: as constantes de equilibrio
saem do PHREEQC (50 C, 150 atm, NaCl 2,5568 mol/kgw) nas bases de volume que
as equacoes usam. O caso anterior, dos resultados publicados, continua
disponivel em `Params.legado()` e em `exemplos/caso_legado.json`.

No quarto de five-spot, com a malha vinda de arquivo:

    from saltfines import FiveSpotModel, Params

    m = FiveSpotModel(Params.legado(), "fivespot.msh")    # ver fivespot.py
    m.advance_to_pvi(0.2)
    print(m.observables()["skin"])

Como caixa preta, para analise de sensibilidade (ver SENSIBILIDADE.md):

    from saltfines import evaluate, run_campaign

    r = evaluate("caso.json", {"beta_a": 1500.0})
    print(r.resposta)                      # skin_k, por padrao
    run_campaign("caso.json", "matriz.txt", "resultados.csv")

Ou pela linha de comando:

    saltfines run                         # caso padrao, 10 PVI
    saltfines fivespot --mesh fivespot.msh --pvi 0.2 \
        --params saltfines/exemplos/caso_legado.json
    saltfines verify --quick
    saltfines template caso.json
    saltfines evaluate caso.json
    saltfines campaign caso.json matriz.txt --out resultados.csv

Dependencia do Firedrake
------------------------
So o que simula precisa do Firedrake. `Params`, a caixa preta (ler, validar e
converter casos e matrizes), o catalogo de mecanismos, os cenarios e a
auditoria quimica funcionam sem ele. Os nomes que dependem dele (`Model`,
`FiveSpotModel`, `solve_k`, ...) sao carregados sob demanda (PEP 562): o
import falha na primeira vez que um deles e usado, nao ao importar o pacote.
"""

import importlib

from .blackbox import (RESPONSES, CaseFile, Evaluation, Factor, evaluate,
                       run_campaign)
from .parameters import (AMOSTRAGEM_PADRAO, LEGADO, PVI_PADRAO, Params,
                         default_constants)

__version__ = "3.1"

# nome exportado -> modulo que o define, para os que importam o Firedrake
_LAZY = {
    "OBSERVABLES": ".campaign", "CampaignResult": ".campaign",
    "factor_defaults": ".campaign", "solve_k": ".campaign",
    "EQUATIONS": ".equations", "FIELD_NAMES": ".equations",
    "Equation": ".equations", "build_residual": ".equations",
    "FiveSpotModel": ".fivespot", "FiveSpotRecorder": ".fivespot",
    "Rates": ".kinetics", "compute_rates": ".kinetics",
    "Model": ".model",
    "BALANCES": ".observables", "Balance": ".observables",
    "Diagnostics": ".observables", "permeability_ratio": ".observables",
    "Constants": ".state", "State": ".state", "phase_state": ".state",
}


def __getattr__(name):
    if name in _LAZY:
        modulo = importlib.import_module(_LAZY[name], __name__)
        valor = getattr(modulo, name)
        globals()[name] = valor            # proximo acesso nao passa por aqui
        return valor
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(_LAZY))


__all__ = [
    "CaseFile", "Evaluation", "Factor", "RESPONSES", "evaluate",
    "run_campaign",
    "Params", "default_constants", "LEGADO", "PVI_PADRAO",
    "AMOSTRAGEM_PADRAO",
    "Model",
    "FiveSpotModel", "FiveSpotRecorder",
    "State", "Constants", "phase_state",
    "Rates", "compute_rates",
    "Equation", "EQUATIONS", "FIELD_NAMES", "build_residual",
    "Balance", "BALANCES", "Diagnostics", "permeability_ratio",
    "solve_k", "CampaignResult", "OBSERVABLES", "factor_defaults",
    "__version__",
]
