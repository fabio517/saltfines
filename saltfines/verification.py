"""Verificacao: o sistema discreto resolve as equacoes pretendidas?

As funcoes deste modulo devolvem DADOS, nunca texto. A formatacao fica em
`cli.py` e a decisao de aprovar ou reprovar fica na suite de testes, o que
permite usar os mesmos resultados nas tres situacoes em que eles sao
necessarios: um relatorio de linha de comando, uma asserção de `pytest` e uma
tabela da dissertacao.

Os estudos que simulam (limite cinetico, refinamento, balancos) rodam sobre
o caso LEGADO, `Params.legado()`, e nao sobre o caso padrao. A verificacao e
numerica: pergunta se o sistema discreto resolve as equacoes, e para isso
precisa de um caso que forme a zona seca e exercite todos os mecanismos em
fracoes de PVI. O legado faz isso com `c_w = 0.08`; com o `c_w` fisico do
caso padrao a zona seca so aparece depois de alguns PVI, e os mesmos estudos
custariam dezenas de vezes mais. `run_to_pvi` continua partindo do caso
padrao quando chamado sem `base`.
"""

import math
from dataclasses import dataclass
from typing import Dict, Sequence, Tuple

import numpy as np

from .model import Model
from .parameters import Params


# ---------------------------------------------------------------------------
# 1. Consistencia do flash
# ---------------------------------------------------------------------------
def flash_identity_error(n: int = 20000, seed: int = 0,
                         p: Params = None) -> float:
    """Erro maximo da identidade  S_g (1 - w_g) + S_l chi == C.

    O flash e reproduzido em numpy sobre estados sorteados nos tres regimes.
    Ser uma identidade EXATA, e nao uma aproximacao, e o que permite eliminar
    os ramos condicionais do residuo; um erro acima do epsilon da maquina
    indicaria que alguma saturacao foi introduzida no lugar errado.
    """
    p = p or Params()
    rng = np.random.default_rng(seed)
    q = rng.uniform(0.5, 1.0, n)                 # fracao de poro com fluido
    C = rng.uniform(0.0, 1.0, n) * q             # cobre os tres regimes
    a = 1.0 - p.c_w - p.c_g

    z = np.clip(C / q, 0.0, 1.0)
    s = np.clip((z - p.c_g) / a, 0.0, 1.0)
    S_g, S_l = s * q, (1.0 - s) * q
    chi = np.minimum(z, p.c_g)
    w_g = np.minimum(p.c_w, 1.0 - z)
    return float(np.max(np.abs(S_g * (1.0 - w_g) + S_l * chi - C)))


# ---------------------------------------------------------------------------
# 2. Utilitario comum
# ---------------------------------------------------------------------------
def run_to_pvi(pvi: float, base: Params = None, **overrides) -> Model:
    """Roda um caso ate `pvi` e devolve o modelo.

    `base` e o caso sobre o qual `overrides` age; o padrao e o caso padrao.
    """
    p = (base or Params()).replace(**overrides)
    m = Model(p)
    m.advance_to_pvi(pvi)
    return m


# ---------------------------------------------------------------------------
# 3. Limite singular tau_salt -> 0
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class KineticLimitPoint:
    tau: float
    solid: float            # massa total de sal solido
    suspended_fraction: float
    deposit_offset: float   # centroide do deposito menos a frente de secagem


def kinetic_limit(pvi: float = 0.2,
                  taus: Sequence[float] = (2.0, 0.5, 0.1, 0.02),
                  cells: int = 200) -> Tuple[KineticLimitPoint, ...]:
    """A cinetica deve degenerar na precipitacao instantanea quando tau -> 0.

    Duas metricas capturam a degeneracao. A fracao suspensa deve ir a zero,
    porque no limite o cristal e capturado onde nasce. E o deslocamento do
    deposito em relacao a frente de secagem deve convergir, porque e a
    distancia media percorrida antes da captura.
    """
    pontos = []
    for tau in taus:
        m = run_to_pvi(pvi, base=Params.legado(), mesh_cells=cells,
                       tau_salt=tau)
        phi, A, sigma_s, S_l = (m.field(n) for n in ("phi", "A", "Sa", "S_l"))
        suspenso, retido = phi * A, sigma_s
        solido = suspenso + retido
        massa = float(solido.sum())

        seco = m.x[S_l < 2.0 * m.p.sl_film]
        x_seco = float(seco.max()) if seco.size else float("nan")
        centro = (float((solido * m.x).sum() / massa) if massa > 1e-14
                  else float("nan"))
        pontos.append(KineticLimitPoint(
            tau=tau, solid=massa,
            suspended_fraction=float(suspenso.sum()) / max(massa, 1e-30),
            deposit_offset=centro - x_seco))
    return tuple(pontos)


# ---------------------------------------------------------------------------
# 4. Refinamento conjunto dt ~ dx
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class GridLevel:
    cells: int
    dt: float
    k_glob: float
    skin: float


def grid_refinement(pvi: float = 0.3,
                    cells: Sequence[int] = (150, 300, 600),
                    dt_ref: float = 8.0) -> Tuple[GridLevel, ...]:
    """Refina dt JUNTO com dx, a Courant constante (dt = dt_ref/n).

    Este e o protocolo correto: o esquema e de primeira ordem no espaco e no
    tempo, e refinar apenas a malha com dt fixo mistura as duas fontes de erro
    e mascara a ordem. O nivel mais grosseiro precisa ainda assim resolver a
    zona de dry-out, sob pena de a ordem observada nao significar nada.
    """
    niveis = []
    for n in cells:
        dt = dt_ref / n
        obs = run_to_pvi(pvi, base=Params.legado(), mesh_cells=n, dt_max=dt,
                         dt_init=min(dt, 5.0e-3)).observables()
        niveis.append(GridLevel(n, dt, obs["k_glob"], obs["skin_k"]))
    return tuple(niveis)


def observed_order(valores: Sequence[float]) -> float:
    """Ordem de convergencia por Richardson em tres niveis de razao dois.

    Um valor negativo significa que os incrementos CRESCEM com o refino, o que
    nao e uma ordem: indica que os niveis usados nao resolvem alguma escala do
    problema e estao fora da faixa assintotica.
    """
    if len(valores) < 3:
        return float("nan")
    d1, d2 = valores[1] - valores[0], valores[2] - valores[1]
    return math.log2(abs(d1 / d2)) if abs(d2) > 1.0e-30 else float("nan")


# ---------------------------------------------------------------------------
# 5. Balancos de massa
# ---------------------------------------------------------------------------
def mass_balance(pvi: float = 0.2, cells: int = 400) -> Dict[str, float]:
    """Erros relativos dos inventarios conservados.

    Sal e finos devem fechar na precisao da maquina. A agua nao fecha, e o seu
    defeito e a medida quantitativa da hipotese de velocidade total uniforme.
    """
    return run_to_pvi(pvi, base=Params.legado(),
                      mesh_cells=cells).balance_errors()
