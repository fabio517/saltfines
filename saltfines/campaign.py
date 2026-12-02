"""Interface for sensitivity campaigns (ANOVA).

A campaign needs a function that takes the factors as keyword arguments and
returns ONE number. `solve_k` marches until the observable stabilizes and
returns the converged value, or NaN if the case fails, so that one bad point
of the design does not bring down the whole campaign.
"""

import math
from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np

from .blackbox import RESPONSES
from .model import Model
from .parameters import Params

# Accepted observables. Keeping the list explicit prevents a typo in a
# campaign script from surfacing only after hours of simulation. The list
# lives in `blackbox.py`, which does not import Firedrake.
OBSERVABLES = RESPONSES


@dataclass
class CampaignResult:
    """Full history of a case, for inspection or re-plotting."""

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
    """March until stabilization and return the converged observable.

    Stopping criterion: the observable is sampled every `sample_pvi`; after
    `t_min_check_pvi`, the march stops when the range of the last `window`
    samples falls below `tol`, with a hard cap at `t_end_pvi`.

    `base` is the case that `overrides` acts on (default: the default case).
    The criterion defaults were sized for the legacy case, in which the dry
    zone sweeps the domain in about 7 PVI and the observable becomes constant.
    In the default case, with the physical `c_w`, the dry front advances about
    0.3 per PVI and the observable does not stabilize before the cap:
    `solve_k` returns the value at `t_end_pvi`, with `converged = False`. For a
    response at a fixed horizon, use `blackbox.evaluate`.

    `on_fail="nan"` turns any exception into NaN, the appropriate behaviour in
    a campaign; `on_fail="raise"` propagates it, the appropriate one when
    debugging a case.
    """
    if observable not in OBSERVABLES:
        raise ValueError(f"unknown observable: {observable!r}; "
                         f"use one of {OBSERVABLES}")

    p = (base or Params()).replace(**overrides)
    m = Model(p)
    historico: List[float] = []
    pvis: List[float] = []
    valor, convergiu = float("nan"), False

    if progress is None and verbose:
        def progress(pvi, val, passos):
            print(f"\r[solve_k] PVI {pvi:8.4f} | {observable} {val:12.6g} | "
                  f"steps {passos:6d}", end="", flush=True)

    # Sampling by INDEX rather than by float comparison: a target already
    # reached within tolerance would make `advance_to` take no step at all,
    # and a loop driven by `t < t_final` would spin forever.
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
            print(f"\n[solve_k] FAILURE at PVI {m.pvi:.4f}: {exc}")
        valor, convergiu = float("nan"), False

    if verbose:
        if convergiu:
            print(f"\n[solve_k] converged at PVI {pvis[-1]:.3f}: "
                  f"{observable} = {valor:.6g}")
        elif math.isfinite(valor):
            print(f"\n[solve_k] cap of {t_end_pvi:g} PVI reached without "
                  f"closing the window; {observable} = {valor:.6g}")

    if full_output:
        return CampaignResult(float(valor), convergiu, np.asarray(pvis),
                              np.asarray(historico), m.n_steps, m.n_cuts, m)
    return float(valor)


def factor_defaults() -> Dict[str, float]:
    """Base values of the typical factors of a campaign.

    The names are the same keyword arguments accepted by `solve_k`, so a
    factorial design can be built directly on this dictionary.
    """
    p = Params()
    fatores = (
        # petrophysics and fluids
        "porosidade", "visc_gas", "visc_water", "omega_0",
        # salt kinetics
        "tau_salt", "lambda_salt",
        # fines
        "sigma_ai", "lambda_fines", "b_lambda", "chi_gas_fines",
        # mineral dissolution
        "c_e", "gamma_diss", "alpha_diss", "eps_diss",
        # damage
        "beta_a", "beta_f",
    )
    return {n: getattr(p, n) for n in fatores}
