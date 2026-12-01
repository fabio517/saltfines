"""Interface para campanhas de sensibilidade (ANOVA).

Uma campanha precisa de uma funcao que receba os fatores como argumentos
nomeados e devolva UM numero. `solve_k` marcha ate o observavel estabilizar e
devolve o valor convergido, ou NaN se o caso falhar, para que um ponto ruim do
planejamento nao derrube a campanha inteira.
"""

import math
from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np

from .blackbox import RESPONSES
from .model import Model
from .parameters import Params

# Observaveis aceitos. Manter a lista explicita evita que um erro de digitacao
# em um script de campanha so apareca depois de horas de simulacao. A lista
# vive em `blackbox.py`, que nao importa o Firedrake.
OBSERVABLES = RESPONSES


@dataclass
class CampaignResult:
    """Historico completo de um caso, para inspecao ou replotagem."""

    value: float
    converged: bool
    pvi: np.ndarray
    history: np.ndarray
    n_steps: int
    n_cuts: int
    model: Optional[Model] = None


def solve_k(t_end_pvi: float = 15.0,
            tol: float = 1.0e-5,
            t_min_check_pvi: float = 1.0,
            window: int = 25,
            sample_pvi: float = 0.01,
            observable: str = "k_glob",
            on_fail: str = "nan",
            verbose: bool = True,
            full_output: bool = False,
            progress=None,
            base: Optional[Params] = None,
            **overrides):
    """Marcha ate a estabilizacao e devolve o observavel convergido.

    Criterio de parada: o observavel e amostrado a cada `sample_pvi`; depois de
    `t_min_check_pvi`, a marcha para quando a amplitude das ultimas `window`
    amostras cai abaixo de `tol`, com teto duro em `t_end_pvi`.

    `base` e o caso sobre o qual `overrides` age (padrao: o caso padrao). Os
    padroes do criterio foram dimensionados para o caso legado, em que a zona
    seca varre o dominio em cerca de 7 PVI e o observavel fica constante. No
    caso padrao, com o `c_w` fisico, a frente seca avanca cerca de 0,3 por PVI
    e o observavel nao estabiliza antes do teto: `solve_k` devolve o valor em
    `t_end_pvi`, com `converged = False`. Para uma resposta num horizonte fixo,
    use `blackbox.evaluate`.

    `on_fail="nan"` converte qualquer excecao em NaN, o comportamento adequado
    numa campanha; `on_fail="raise"` propaga, o adequado ao depurar um caso.
    """
    if observable not in OBSERVABLES:
        raise ValueError(f"observavel desconhecido: {observable!r}; "
                         f"use um de {OBSERVABLES}")

    p = (base or Params()).replace(**overrides)
    m = Model(p)
    historico: List[float] = []
    pvis: List[float] = []
    valor, convergiu = float("nan"), False

    if progress is None and verbose:
        def progress(pvi, val, passos):
            print(f"\r[solve_k] PVI {pvi:8.4f} | {observable} {val:12.6g} | "
                  f"passos {passos:6d}", end="", flush=True)

    # Amostragem por INDICE e nao por comparacao de floats: um alvo ja atingido
    # dentro da tolerancia faria `advance_to` nao dar passo algum, e um laco
    # guiado por `t < t_final` giraria para sempre.
    n_amostras = max(1, int(round(t_end_pvi / sample_pvi)))
    try:
        for i in range(1, n_amostras + 1):
            m.advance_to_pvi(min(i * sample_pvi, t_end_pvi))
            obs = m.observables()
            valor, pvi = obs[observable], obs["pvi"]
            historico.append(valor)
            pvis.append(pvi)
            if progress is not None:
                progress(pvi, valor, m.n_steps)

            if pvi >= t_min_check_pvi and len(historico) >= window:
                janela = historico[-window:]
                if max(janela) - min(janela) < tol:
                    convergiu = True
                    break
    except Exception as exc:                              # noqa: BLE001
        if on_fail == "raise":
            raise
        if verbose:
            print(f"\n[solve_k] FALHA em PVI {m.pvi:.4f}: {exc}")
        valor, convergiu = float("nan"), False

    if verbose:
        if convergiu:
            print(f"\n[solve_k] convergiu em PVI {pvis[-1]:.3f}: "
                  f"{observable} = {valor:.6g}")
        elif math.isfinite(valor):
            print(f"\n[solve_k] teto de {t_end_pvi:g} PVI atingido sem fechar "
                  f"a janela; {observable} = {valor:.6g}")

    if full_output:
        return CampaignResult(float(valor), convergiu, np.asarray(pvis),
                              np.asarray(historico), m.n_steps, m.n_cuts, m)
    return float(valor)


def factor_defaults() -> Dict[str, float]:
    """Valores base dos fatores tipicos de uma campanha.

    Os nomes sao os mesmos argumentos aceitos por `solve_k`, de modo que um
    planejamento fatorial pode ser montado diretamente sobre este dicionario.
    """
    p = Params()
    fatores = (
        # petrofisica e fluidos
        "porosidade", "visc_gas", "visc_water", "omega_0",
        # cinetica do sal
        "tau_salt", "lambda_salt",
        # finos
        "sigma_ai", "lambda_fines", "b_lambda", "chi_gas_fines",
        # dissolucao mineral
        "c_e", "gamma_diss", "alpha_diss", "eps_diss",
        # dano
        "beta_a", "beta_f",
    )
    return {n: getattr(p, n) for n in fatores}
