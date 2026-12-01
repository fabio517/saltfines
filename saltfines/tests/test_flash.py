"""Flash gas-salmoura: a identidade que dispensa os ramos condicionais.

O teste principal avalia o codigo REAL (`state.phase_state`, em UFL, sobre uma
malha) e nao uma reimplementacao. Isso importa: uma copia em numpy verificaria
apenas que a copia concorda consigo mesma.
"""

import firedrake as fd
import numpy as np
import pytest

from saltfines import Constants, Params, phase_state
from saltfines.verification import flash_identity_error


@pytest.fixture(scope="module")
def malha_dg0():
    n = 300
    mesh = fd.IntervalMesh(n, 1.0)
    return mesh, fd.FunctionSpace(mesh, "DG", 0), n


def _estado_sorteado(V, n, seed=1):
    """Campos que varrem os tres regimes: liquido, bifasico e dry-out."""
    rng = np.random.default_rng(seed)
    q = rng.uniform(0.6, 1.0, n)
    C = rng.uniform(0.0, 1.0, n) * q
    campos = {}
    for nome, valores in (("C", C), ("A", np.zeros(n)), ("P", np.zeros(n))):
        f = fd.Function(V)
        f.dat.data[:] = valores
        campos[nome] = f
    for nome in ("Y", "M", "Sa", "Sf", "D", "N"):
        campos[nome] = fd.Function(V)
    # A e P ocupam poro: q = 1 - A - P. Sorteia-os para que o teste cubra
    # tambem o caso em que os solidos suspensos reduzem o volume de fluido.
    campos["A"].dat.data[:] = (1.0 - q) * 0.5
    campos["P"].dat.data[:] = (1.0 - q) * 0.5
    return campos, C


def test_identidade_do_flash_na_implementacao_ufl(malha_dg0):
    """S_g (1 - w_g) + S_l chi == C nos tres regimes, na precisao da maquina."""
    mesh, V, n = malha_dg0
    campos, C = _estado_sorteado(V, n)
    k = Constants.from_params(Params())
    st = phase_state(campos, k)

    reconstruido = fd.Function(V).interpolate(
        st.S_g * (1.0 - st.w_g) + st.S_l * st.chi)
    assert np.max(np.abs(reconstruido.dat.data_ro - C)) < 1.0e-14


def test_saturacoes_particionam_o_poro(malha_dg0):
    """S_g + S_l + A + P = 1, que e a definicao de q."""
    mesh, V, n = malha_dg0
    campos, _ = _estado_sorteado(V, n, seed=3)
    k = Constants.from_params(Params())
    st = phase_state(campos, k)
    soma = fd.Function(V).interpolate(
        st.S_g + st.S_l + campos["A"] + campos["P"])
    assert np.allclose(soma.dat.data_ro, 1.0, atol=1.0e-12)


def test_regimes_extremos(malha_dg0):
    """Sem CO2 nao ha gas; com CO2 puro nao ha salmoura."""
    mesh, V, n = malha_dg0
    k = Constants.from_params(Params())
    for valor_C, s_esperado in ((0.0, 0.0), (1.0, 1.0)):
        campos = {nome: fd.Function(V)
                  for nome in ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N")}
        campos["C"].assign(fd.Constant(valor_C))
        st = phase_state(campos, k)
        s_hat = fd.Function(V).interpolate(st.s_hat)
        assert np.allclose(s_hat.dat.data_ro, s_esperado, atol=1.0e-12)


def test_versao_numpy_concorda_com_a_referencia():
    """A reimplementacao usada nos relatorios tem o mesmo erro nulo."""
    assert flash_identity_error(n=5000) < 1.0e-14
