"""The equation table and the structural properties it guarantees.

Conservation of salt and fines is not a numerical consequence: it is an
algebraic identity among the sources of the table. Testing it here, on an
arbitrary state, catches a sign error without having to run a simulation.
"""

import firedrake as fd
import numpy as np
import pytest

from saltfines import EQUATIONS, FIELD_NAMES, Constants, Params, phase_state
from saltfines.kinetics import compute_rates
from saltfines.observables import BALANCES
from saltfines.equations import BY_NAME


def test_tabela_e_coerente():
    nomes = [eq.field for eq in EQUATIONS]
    assert len(nomes) == len(set(nomes)), "repeated field in the table"
    assert FIELD_NAMES == tuple(nomes)
    for eq in EQUATIONS:
        assert eq.accumulation in ("pore", "bulk")
        # CO2 is the only one with its own flux; the others use a carrier
        assert not (eq.flux and eq.carrier), f"{eq.field}: duplicated flux"
        if eq.accumulation == "bulk":
            assert not eq.transported, f"{eq.field}: retained solid advected"
        assert eq.doc, f"{eq.field}: no description"


def test_membros_dos_balancos_existem():
    for b in BALANCES:
        for nome in b.members:
            assert nome in BY_NAME, f"{b.name}: field {nome} not in table"


@pytest.fixture(scope="module")
def taxas_em_estado_arbitrario():
    """Rates evaluated on a state that activates every term."""
    n = 200
    mesh = fd.IntervalMesh(n, 1.0)
    V = fd.FunctionSpace(mesh, "DG", 0)
    rng = np.random.default_rng(7)
    p = Params()

    campos = {nome: fd.Function(V) for nome in FIELD_NAMES}
    # values covering supersaturation and undersaturation, with nonzero
    # suspended and retained stocks, so that every min/max branch is exercised
    campos["C"].dat.data[:] = rng.uniform(0.0, 0.9, n)
    campos["Y"].dat.data[:] = rng.uniform(0.0, 0.4, n)
    campos["A"].dat.data[:] = rng.uniform(0.0, 0.05, n)
    campos["M"].dat.data[:] = rng.uniform(0.0, 0.02, n)
    campos["P"].dat.data[:] = rng.uniform(0.0, 0.01, n)
    campos["Sa"].dat.data[:] = rng.uniform(0.0, 0.03, n)
    campos["Sf"].dat.data[:] = rng.uniform(0.0, 0.03, n)
    campos["D"].dat.data[:] = rng.uniform(0.0, 0.01, n)
    campos["N"].dat.data[:] = rng.uniform(0.0, p.sigma_ai, n)

    k = Constants.from_params(p)
    st = phase_state(campos, k)
    return V, compute_rates(campos, st, p, k)


def _soma_das_fontes(V, membros, rates):
    total = sum(BY_NAME[nome].source(rates) for nome in membros)
    return fd.Function(V).interpolate(total).dat.data_ro


def test_fontes_do_sal_somam_zero(taxas_em_estado_arbitrario):
    """Y + A + Sa: crystallization, redissolution, capture only move salt."""
    V, rates = taxas_em_estado_arbitrario
    assert np.max(np.abs(_soma_das_fontes(V, ("Y", "A", "Sa"), rates))) < 1e-12


def test_fontes_dos_finos_somam_apenas_a_liberacao(taxas_em_estado_arbitrario):
    """P + Sf + N: mineral dissolution is the only external input."""
    V, rates = taxas_em_estado_arbitrario
    soma = _soma_das_fontes(V, ("P", "Sf", "N"), rates)
    liberacao = fd.Function(V).interpolate(rates.fines_release).dat.data_ro
    assert np.max(np.abs(soma - liberacao)) < 1e-12


def test_taxas_tem_o_sinal_certo(taxas_em_estado_arbitrario):
    """Crystallization, redissolution, capture and detachment are >= 0."""
    V, rates = taxas_em_estado_arbitrario
    for nome in ("cry", "dis_susp", "dis_ret", "ret_salt", "ret_fines",
                 "detach", "fines_release"):
        valores = fd.Function(V).interpolate(getattr(rates, nome)).dat.data_ro
        assert valores.min() >= -1e-14, f"{nome} became negative"


def test_redissolucao_limitada_pelo_estoque(taxas_em_estado_arbitrario):
    """No more crystal can be dissolved than exists in the step."""
    V, rates = taxas_em_estado_arbitrario
    p = Params()
    dis = fd.Function(V).interpolate(rates.dis_ret).dat.data_ro
    # r_dis_ret <= sigma_s/tau by construction (min with the retained stock)
    assert np.all(dis <= 0.03 / p.tau_salt + 1e-12)
