"""saltfines: CO2 injection in a saline aquifer with coupled formation damage.

Precipitated salt is described with the SAME structure as the fines, in three
stages: release (supersaturation or meniscus detachment), transport in the
phase that actually carries it, and capture by deep-bed filtration. The two
channels compound because the filtration coefficient grows with the solid
already retained.

DG0 finite volumes with single-point upwind, implicit Euler and a monolithic
semismooth Newton on nine fields, implemented in Firedrake. The same residual
runs in one dimension, with prescribed velocity, and in a 2D quarter
five-spot, where the velocity comes from a mixed Darcy solver that sees the
damage and closes the two-way coupling between permeability and flow.

Organization
------------
    parameters   Params: the single configuration point, validated when built
    relperm      relative permeabilities (contract + Brooks-Corey)
    state        gas-brine flash, mobilities and carriers, branch-free
    kinetics     crystallization, capture, dissolution and detachment rates
    equations    the nine conservation laws as a TABLE, and the residual
    observables  damage, skin and balances derived from the same table
    model        mesh, solver and adaptive time marching
    flow         velocity: prescribed in 1D, mixed Darcy in 2D
    fivespot     2D quarter five-spot with well pressure and measured skin
    physics      catalogue of the mechanisms and how to switch each one off
    cases        named scenarios, invariants and the batch runner
    blackbox     black box: JSON case -> response; campaigns in CSV
    campaign     solve_k for factorial designs (stabilized criterion)
    chemistry    calibration of the equilibrium constants (offline PHREEQC)
    verification tests that return data, not text
    outputs      CSV, VTK and figures
    cli          formatting and command line

Quick start
-----------
    from saltfines import Model, Params

    m = Model(Params())                    # default case (Params docstring)
    m.advance_to_pvi(10.0)                 # the horizon of the default case
    obs = m.observables()
    print(obs["skin_k"], obs["RD"], obs["salt_err"])

The default case is thermodynamically consistent: the equilibrium constants
come from PHREEQC (50 C, 150 atm, NaCl 2.5568 mol/kgw) on the volume bases
that the equations use. The previous case, of the published results, is
still available as `Params.legado()` and in `exemplos/caso_legado.json`.

In the quarter five-spot, with the mesh read from a file:

    from saltfines import FiveSpotModel, Params

    m = FiveSpotModel(Params.legado(), "fivespot.msh")    # see fivespot.py
    m.advance_to_pvi(0.2)
    print(m.observables()["skin"])

As a black box, for sensitivity analysis (see SENSIBILIDADE.md):

    from saltfines import evaluate, run_campaign

    r = evaluate("caso.json", {"beta_a": 1500.0})
    print(r.resposta)                      # skin_k, by default
    run_campaign("caso.json", "matriz.txt", "resultados.csv")

Or from the command line:

    saltfines run                         # default case, 10 PVI
    saltfines fivespot --mesh fivespot.msh --pvi 0.2 \
        --params saltfines/exemplos/caso_legado.json
    saltfines verify --quick
    saltfines template caso.json
    saltfines evaluate caso.json
    saltfines campaign caso.json matriz.txt --out resultados.csv

Dependency on Firedrake
-----------------------
Only what simulates needs Firedrake. `Params`, the black box (reading,
validating and converting cases and matrices), the mechanism catalogue, the
scenarios and the chemistry audit work without it. The names that depend on
it (`Model`, `FiveSpotModel`, `solve_k`, ...) are loaded on demand (PEP 562):
the import fails the first time one of them is used, not when the package is
imported.
"""

import importlib

from .blackbox import (RESPONSES, CaseFile, Evaluation, Factor, evaluate,
                       run_campaign)
from .parameters import (AMOSTRAGEM_PADRAO, LEGADO, PVI_PADRAO, Params,
                         default_constants)

__version__ = "3.1"

# exported name -> module defining it, for those that import Firedrake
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
        globals()[name] = valor            # next access skips this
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
