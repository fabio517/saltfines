"""Model: initial condition, conservation, step control and regression."""

import json
from pathlib import Path

import numpy as np
import pytest

from saltfines import Model, Params

REFERENCIA = Path(__file__).with_name("reference_v3.json")
REFERENCIA_PADRAO = Path(__file__).with_name("reference_padrao.json")


@pytest.fixture(scope="module")
def modelo_curto():
    """Small legacy case taken to PVI 0.1, reused by several tests.

    It is the legacy case, and not the default one, because it is the one
    `reference_v3.json` records and because in it the dry zone and the
    deposits already form by PVI 0.1.
    """
    m = Model(Params.legado(mesh_cells=200))
    m.advance_to_pvi(0.1)
    return m


def test_condicao_inicial_vem_da_tabela():
    m = Model(Params(mesh_cells=40))
    assert np.allclose(m.field("Y"), m.p.omega_0)
    assert np.allclose(m.field("N"), m.p.sigma_ai)
    assert np.allclose(m.field("C"), 0.0)
    assert np.allclose(m.field("phi"), m.p.porosidade)


def test_conservacao_de_sal_e_finos(modelo_curto):
    """Property of the discrete system, not an approximation: machine precision."""
    erros = modelo_curto.balance_errors()
    assert abs(erros["salt_err"]) < 1.0e-10
    assert abs(erros["fines_err"]) < 1.0e-10


def test_defeito_de_agua_mede_a_hipotese_h3(modelo_curto):
    """Water does NOT close: the defect is the volume created by dissolution.

    The test fixes the expected order of magnitude. A jump to 1e-1 would
    indicate that the uniform total velocity hypothesis is no longer
    acceptable.
    """
    assert 1.0e-5 < abs(modelo_curto.balance_errors()["water_err"]) < 5.0e-2


def test_saturacoes_permanecem_fisicas(modelo_curto):
    for nome in ("S_g", "S_l"):
        v = modelo_curto.field(nome)
        assert v.min() > -1.0e-12 and v.max() < 1.0 + 1.0e-12
    assert modelo_curto.field("phi").min() > 0.0
    assert modelo_curto.field("kappa").min() > 0.0


def test_inventario_de_finos_nao_excede_o_disponivel(modelo_curto):
    """No s_hat path releases more than sigma_ai."""
    N = modelo_curto.field("N")
    assert N.max() <= modelo_curto.p.sigma_ai + 1.0e-12
    assert N.min() >= -1.0e-12


def test_marcha_fecha_o_alvo_exatamente():
    m = Model(Params(mesh_cells=40))
    alvo = 0.02 / m.p.pvi_scale
    m.advance_to(alvo)
    assert m.t == pytest.approx(alvo, rel=1e-12)
    # a target already reached must not produce a degenerate step
    passos = m.n_steps
    m.advance_to(alvo)
    assert m.n_steps == passos


def test_controlador_cresce_e_respeita_o_teto():
    m = Model(Params(mesh_cells=40, dt_init=1e-3, dt_max=5e-3))
    for _ in range(20):
        m.step()
    assert m.dt_next <= m.p.dt_max + 1e-15
    assert m.dt_next > m.p.dt_init          # it grew


def test_escalas_de_comprimento():
    m = Model(Params(mesh_cells=1000))
    limitante = m.limiting_scale()
    assert limitante.limiting
    # in the base case crystallization is the shortest scale that demands mesh
    assert "crystallization" in limitante.name
    assert limitante.cells == pytest.approx(
        m.p.u_darcy * m.p.tau_salt / m.p.porosidade / m.p.dx)
    assert m.cells_recommended(5.0) > 0


def test_regressao_contra_a_implementacao_anterior(modelo_curto):
    """Lock the observables of the short case, with a tolerance of 1e-9.

    It was born as the safety net of the refactor -- reorganizing into a
    package could not change the physics -- and still serves the same purpose:
    no change may move these numbers by accident.

    The reference was REGENERATED once, on 02/09/2026, when adopting the convex
    partition of the carriers (psi = (1-chi) psi_l + chi psi_g, instead of the
    sum) and weighting stranding by the fraction carried by the brine. The
    change is deliberate and affects only the fines channel: with chi_salt = 0
    the convex form returns psi_l and stranding keeps weight 1, so the salt is
    unchanged (max_Sa varied 0.00%). The fines are more suspended
    (sum_P +14.9%) and less retained (max_Sf -6.5%), because with
    chi_fines = 1 nothing strands them, and the global damage drops
    (k_glob 0.3295 -> 0.3357, skin_k 57.91 -> 53.95).

    On 16/10/2026 the package's default case became the thermodynamically
    consistent one. The reference was NOT regenerated: the test now runs on
    `Params.legado()`, which is exactly the case it records, and keeps guarding
    the implementation. A reference for the default case should be added when
    it is run for the first time.

    If this test fails again, the right question is whether the change was
    intentional -- not whether the reference should be updated.
    """
    _confere(modelo_curto, REFERENCIA)


def _confere(modelo, arquivo):
    ref = json.loads(arquivo.read_text(encoding="utf-8"))
    obs = modelo.observables()
    for chave in ("k_glob", "J", "skin_k", "skin_ap", "RD", "FD", "IP_ratio"):
        assert obs[chave] == pytest.approx(ref[chave], rel=1e-9), chave
    assert modelo.n_steps == ref["n_steps"]
    for nome in ("S_g", "S_l", "A", "Sa", "P", "Sf", "N", "phi", "kappa"):
        campo = modelo.field(nome)
        assert campo.max() == pytest.approx(ref["max_" + nome], rel=1e-9), nome
        assert campo.sum() == pytest.approx(ref["sum_" + nome], rel=1e-9), nome


def test_regressao_do_caso_padrao():
    """Lock the default case on the same short profile (200 cells, PVI 0.1).

    Generated on 20/10/2026 (`make_reference --caso padrao`), in the first run
    of the thermodynamically consistent case. At PVI 0.1 the dry zone does not
    exist yet and there is no salt (A = Sa = 0): the test guards the flow, the
    fines and the equilibrium constants of the default case, and fails if any
    of them changes unintentionally.
    """
    m = Model(Params(mesh_cells=200))
    m.advance_to_pvi(0.1)
    _confere(m, REFERENCIA_PADRAO)
