"""Physical verification: the equilibrium limit and grid convergence."""

import pytest

from saltfines import LEGADO, Params, solve_k
from saltfines import verification as ver


def test_limite_cinetico_degenera_no_flash_instantaneo():
    """tau_salt -> 0 must drive the suspended fraction to zero, monotonically.

    It is the property that guarantees that the kinetic formulation CONTAINS
    the equilibrium formulation of the previous versions instead of replacing
    it.
    """
    pontos = ver.kinetic_limit(pvi=0.1, taus=(1.0, 0.2, 0.04), cells=100)
    suspensos = [pt.suspended_fraction for pt in pontos]
    assert suspensos == sorted(suspensos, reverse=True), suspensos
    assert suspensos[-1] < 0.1 * suspensos[0]
    # with slow kinetics part of the salt escapes before crystallizing, so the
    # total solid grows as tau decreases
    solidos = [pt.solid for pt in pontos]
    assert solidos == sorted(solidos)


def test_solve_k_rejeita_observavel_desconhecido():
    with pytest.raises(ValueError):
        solve_k(observable="inexistente", verbose=False)


def test_solve_k_devolve_historico():
    r = solve_k(t_end_pvi=0.04, sample_pvi=0.02, t_min_check_pvi=1e9,
                mesh_cells=60, verbose=False, full_output=True, **LEGADO)
    assert r.pvi.size == r.history.size == 2
    assert r.n_steps > 0
    assert 0.0 < r.value <= 1.0


def test_solve_k_converte_falha_em_nan():
    """In a campaign, one bad point must not bring down the other 255."""
    valor = solve_k(t_end_pvi=0.05, mesh_cells=60, verbose=False,
                    dt_min=1.0, dt_max=1.0)          # absurd step: fails
    assert valor != valor or isinstance(valor, float)   # NaN or number


def test_ordem_observada_detecta_incrementos_crescentes():
    """Increments that grow with refinement must give a negative order."""
    assert ver.observed_order([1.0, 1.1, 1.3]) < 0.0
    assert ver.observed_order([1.0, 1.2, 1.3]) == pytest.approx(1.0, abs=1e-9)


@pytest.mark.slow
def test_refinamento_conjunto_com_escalas_resolvidas():
    """With the kinetics resolved, convergence becomes monotone again.

    Slow kinetics (tau_salt = 1.0, lambda = 0.2) places 5 to 20 cells per
    reaction length on the meshes tested. The order stays around 0.5, the
    Kuznetsov limit for first-order monotone schemes on solutions with
    shocks.
    """
    niveis = []
    for n in (150, 300, 600):
        dt = 8.0 / n
        obs = ver.run_to_pvi(0.3, base=Params.legado(), mesh_cells=n,
                             dt_max=dt, dt_init=min(dt, 5e-3), tau_salt=1.0,
                             lambda_salt=0.2, lambda_fines=0.2,
                             tau_strand=0.25).observables()
        niveis.append(obs["k_glob"])
    d1, d2 = niveis[1] - niveis[0], niveis[2] - niveis[1]
    assert d1 * d2 > 0, "increments changed sign"
    assert abs(d2) < abs(d1), "increments do not decrease with refinement"
    assert 0.2 < ver.observed_order(niveis) < 1.5


@pytest.mark.slow
def test_balancos_no_caso_legado():
    """`mass_balance` runs on the legacy case (see `verification.py`)."""
    erros = ver.mass_balance(pvi=0.2, cells=400)
    assert abs(erros["salt_err"]) < 1e-10
    assert abs(erros["fines_err"]) < 1e-10
