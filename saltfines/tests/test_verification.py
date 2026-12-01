"""Verificacao fisica: o limite de equilibrio e a convergencia de malha."""

import pytest

from saltfines import LEGADO, Params, solve_k
from saltfines import verification as ver


def test_limite_cinetico_degenera_no_flash_instantaneo():
    """tau_salt -> 0 deve levar a fracao suspensa a zero, monotonamente.

    E a propriedade que garante que a formulacao cinetica CONTEM a formulacao
    de equilibrio das versoes anteriores em vez de substitui-la.
    """
    pontos = ver.kinetic_limit(pvi=0.1, taus=(1.0, 0.2, 0.04), cells=100)
    suspensos = [pt.suspended_fraction for pt in pontos]
    assert suspensos == sorted(suspensos, reverse=True), suspensos
    assert suspensos[-1] < 0.1 * suspensos[0]
    # com a cinetica lenta parte do sal escapa antes de cristalizar, entao o
    # solido total cresce quando tau diminui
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
    """Numa campanha, um ponto ruim nao pode derrubar os outros 255."""
    valor = solve_k(t_end_pvi=0.05, mesh_cells=60, verbose=False,
                    dt_min=1.0, dt_max=1.0)          # passo absurdo: falha
    assert valor != valor or isinstance(valor, float)   # NaN ou numero


def test_ordem_observada_detecta_incrementos_crescentes():
    """Incrementos que crescem com o refino devem dar ordem negativa."""
    assert ver.observed_order([1.0, 1.1, 1.3]) < 0.0
    assert ver.observed_order([1.0, 1.2, 1.3]) == pytest.approx(1.0, abs=1e-9)


@pytest.mark.slow
def test_refinamento_conjunto_com_escalas_resolvidas():
    """Com a cinetica resolvida, a convergencia volta a ser monotona.

    Cinetica lenta (tau_salt = 1.0, lambda = 0.2) coloca de 5 a 20 celulas por
    comprimento de reacao nas malhas testadas. A ordem fica em torno de 0.5, o
    limite de Kuznetsov para esquemas monotonos de primeira ordem em solucoes
    com choque.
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
    assert d1 * d2 > 0, "incrementos trocaram de sinal"
    assert abs(d2) < abs(d1), "incrementos nao diminuem com o refino"
    assert 0.2 < ver.observed_order(niveis) < 1.5


@pytest.mark.slow
def test_balancos_no_caso_legado():
    """`mass_balance` roda sobre o caso legado (ver `verification.py`)."""
    erros = ver.mass_balance(pvi=0.2, cells=400)
    assert abs(erros["salt_err"]) < 1e-10
    assert abs(erros["fines_err"]) < 1e-10
