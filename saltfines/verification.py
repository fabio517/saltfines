"""Verification: does the discrete system solve the intended equations?

The functions in this module return DATA, never text. Formatting lives in
`cli.py` and the pass/fail decision lives in the test suite, which allows the
same results to be used in the three situations where they are needed: a
command-line report, a `pytest` assertion and a table in the dissertation.

The studies that simulate (kinetic limit, refinement, balances) run on the
LEGACY case, `Params.legado()`, and not on the default case. Verification is
numerical: it asks whether the discrete system solves the equations, and for
that it needs a case that forms the dry zone and exercises all mechanisms
within fractions of a PVI. The legacy case does this with `c_w = 0.08`; with
the physical `c_w` of the default case the dry zone only appears after a few
PVI, and the same studies would cost tens of times more. `run_to_pvi` still
starts from the default case when called without `base`.
"""

import math
from dataclasses import dataclass
from typing import Dict, Sequence, Tuple

import numpy as np

from .model import Model
from .parameters import Params


# ---------------------------------------------------------------------------
# 1. Flash consistency
# ---------------------------------------------------------------------------
def flash_identity_error(n: int = 20000, seed: int = 0,
                         p: Params = None) -> float:
    """Maximum error of the identity  S_g (1 - w_g) + S_l chi == C.

    The flash is reproduced in numpy on states drawn at random in the three
    regimes. Being an EXACT identity, and not an approximation, is what allows
    the conditional branches of the residual to be eliminated; an error above
    machine epsilon would indicate that some saturation was introduced in the
    wrong place.
    """
    p = p or Params()
    rng = np.random.default_rng(seed)
    q = rng.uniform(0.5, 1.0, n)                 # pore fraction filled with fluid
    C = rng.uniform(0.0, 1.0, n) * q             # covers the three regimes
    a = 1.0 - p.c_w - p.c_g

    z = np.clip(C / q, 0.0, 1.0)
    s = np.clip((z - p.c_g) / a, 0.0, 1.0)
    S_g, S_l = s * q, (1.0 - s) * q
    chi = np.minimum(z, p.c_g)
    w_g = np.minimum(p.c_w, 1.0 - z)
    return float(np.max(np.abs(S_g * (1.0 - w_g) + S_l * chi - C)))


# ---------------------------------------------------------------------------
# 2. Common utility
# ---------------------------------------------------------------------------
def run_to_pvi(pvi: float, base: Params = None, **overrides) -> Model:
    """Run a case up to `pvi` and return the model.

    `base` is the case on which `overrides` acts; it defaults to the default
    case.
    """
    p = (base or Params()).replace(**overrides)
    m = Model(p)
    m.advance_to_pvi(pvi)
    return m


# ---------------------------------------------------------------------------
# 3. Singular limit tau_salt -> 0
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class KineticLimitPoint:
    tau: float
    solid: float            # total mass of solid salt
    suspended_fraction: float
    deposit_offset: float   # deposit centroid minus the drying front


def kinetic_limit(pvi: float = 0.2,
                  taus: Sequence[float] = (2.0, 0.5, 0.1, 0.02),
                  cells: int = 200) -> Tuple[KineticLimitPoint, ...]:
    """The kinetics must degenerate to instantaneous precipitation as tau -> 0.

    Two metrics capture the degeneration. The suspended fraction must go to
    zero, because in the limit the crystal is captured where it is born. And
    the offset of the deposit relative to the drying front must converge,
    because it is the mean distance travelled before capture.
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
# 4. Joint refinement dt ~ dx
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
    """Refine dt TOGETHER with dx, at constant Courant (dt = dt_ref/n).

    This is the correct protocol: the scheme is first order in space and in
    time, and refining only the mesh with fixed dt mixes the two error sources
    and masks the order. The coarsest level must nevertheless resolve the
    dry-out zone, otherwise the observed order means nothing.
    """
    niveis = []
    for n in cells:
        dt = dt_ref / n
        obs = run_to_pvi(pvi, base=Params.legado(), mesh_cells=n, dt_max=dt,
                         dt_init=min(dt, 5.0e-3)).observables()
        niveis.append(GridLevel(n, dt, obs["k_glob"], obs["skin_k"]))
    return tuple(niveis)


def observed_order(valores: Sequence[float]) -> float:
    """Convergence order by Richardson over three levels with ratio two.

    A negative value means that the increments GROW with refinement, which is
    not an order: it indicates that the levels used do not resolve some scale
    of the problem and lie outside the asymptotic range.
    """
    if len(valores) < 3:
        return float("nan")
    d1, d2 = valores[1] - valores[0], valores[2] - valores[1]
    return math.log2(abs(d1 / d2)) if abs(d2) > 1.0e-30 else float("nan")


# ---------------------------------------------------------------------------
# 5. Mass balances
# ---------------------------------------------------------------------------
def mass_balance(pvi: float = 0.2, cells: int = 400) -> Dict[str, float]:
    """Relative errors of the conserved inventories.

    Salt and fines must close to machine precision. Water does not close, and
    its defect is the quantitative measure of the uniform total velocity
    hypothesis.
    """
    return run_to_pvi(pvi, base=Params.legado(),
                      mesh_cells=cells).balance_errors()
