"""A tabela de equacoes e as propriedades estruturais que ela garante.

Conservacao do sal e dos finos nao e uma consequencia numerica: e uma
identidade algebrica entre as fontes da tabela. Testa-la aqui, sobre um estado
arbitrario, detecta um erro de sinal sem precisar rodar uma simulacao.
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
    assert len(nomes) == len(set(nomes)), "campo repetido na tabela"
    assert FIELD_NAMES == tuple(nomes)
    for eq in EQUATIONS:
        assert eq.accumulation in ("pore", "bulk")
        # o CO2 e o unico com fluxo proprio; os demais usam portador
        assert not (eq.flux and eq.carrier), f"{eq.field}: fluxo duplicado"
        if eq.accumulation == "bulk":
            assert not eq.transported, f"{eq.field}: solido retido nao advecta"
        assert eq.doc, f"{eq.field}: sem descricao"


def test_membros_dos_balancos_existem():
    for b in BALANCES:
        for nome in b.members:
            assert nome in BY_NAME, f"{b.name}: campo {nome} nao esta na tabela"


@pytest.fixture(scope="module")
def taxas_em_estado_arbitrario():
    """Taxas avaliadas sobre um estado que ativa todos os termos."""
    n = 200
    mesh = fd.IntervalMesh(n, 1.0)
    V = fd.FunctionSpace(mesh, "DG", 0)
    rng = np.random.default_rng(7)
    p = Params()

    campos = {nome: fd.Function(V) for nome in FIELD_NAMES}
    # valores que cobrem supersaturacao e subsaturacao, com estoque suspenso e
    # retido nao nulos, para que todos os ramos de min/max sejam exercitados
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
    """Y + A + Sa: cristalizacao, redissolucao e captura apenas realocam sal."""
    V, rates = taxas_em_estado_arbitrario
    assert np.max(np.abs(_soma_das_fontes(V, ("Y", "A", "Sa"), rates))) < 1e-12


def test_fontes_dos_finos_somam_apenas_a_liberacao(taxas_em_estado_arbitrario):
    """P + Sf + N: a dissolucao mineral e a unica entrada externa."""
    V, rates = taxas_em_estado_arbitrario
    soma = _soma_das_fontes(V, ("P", "Sf", "N"), rates)
    liberacao = fd.Function(V).interpolate(rates.fines_release).dat.data_ro
    assert np.max(np.abs(soma - liberacao)) < 1e-12


def test_taxas_tem_o_sinal_certo(taxas_em_estado_arbitrario):
    """Cristalizacao, redissolucao, captura e destacamento nao sao negativos."""
    V, rates = taxas_em_estado_arbitrario
    for nome in ("cry", "dis_susp", "dis_ret", "ret_salt", "ret_fines",
                 "detach", "fines_release"):
        valores = fd.Function(V).interpolate(getattr(rates, nome)).dat.data_ro
        assert valores.min() >= -1e-14, f"{nome} ficou negativa"


def test_redissolucao_limitada_pelo_estoque(taxas_em_estado_arbitrario):
    """Nao se pode dissolver mais cristal do que existe no passo."""
    V, rates = taxas_em_estado_arbitrario
    p = Params()
    dis = fd.Function(V).interpolate(rates.dis_ret).dat.data_ro
    # r_dis_ret <= sigma_s/tau por construcao (min com o estoque retido)
    assert np.all(dis <= 0.03 / p.tau_salt + 1e-12)
