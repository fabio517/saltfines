"""Pressure-controlled injection (`Params.use_pressure_control`).

With the switch off, which is the default, nothing changes: the rate is
imposed. The tests that simulate use the LEGACY case on 100 cells, where the
dry zone and the damage already appear at PVI 0.1 and a ceiling of 1.3 kicks
in early (RD_ap reaches about 2 at PVI 0.15); each one takes a few seconds.

What is tested is the control law and what it must not break:

* with an unreachable ceiling, the result is that of the imposed rate;
* at the start of each step, u = min(u_nom, u_nom Pi / RD_ap);
* the PVI is the integral of u dt, and the marching lands on the PVI target;
* salt and fines remain conserved to machine precision;
* the overpressure at the end of the step exceeds the ceiling only by the
  error of the lagged coupling, which decreases with the time step;
* campaign tables written before the switch existed can still be resumed.
"""

from dataclasses import fields, replace

import numpy as np
import pytest

from saltfines import LEGADO, Params
from saltfines import blackbox as bb

TETO = 1.3
ALVO = 0.15
CHAVES = ("k_glob", "J", "skin_k", "skin_ap", "RD", "RD_ap", "FD", "IP_ratio")
MINUSCULO = {"domain_length": 12.0, "mesh_cells": 120, **LEGADO}


def _legado(**kw):
    return Params.legado(mesh_cells=100, **kw)


def _controlado(**kw):
    from saltfines import Model

    return Model(_legado(use_pressure_control=True, pressure_ceiling=TETO,
                         **kw))


# ------------------------------------------------------- parameters (pure)
def test_interruptor_desligado_por_padrao():
    assert Params().use_pressure_control is False
    assert Params.legado().use_pressure_control is False


def test_teto_e_vazao_nominal_sao_validados():
    with pytest.raises(ValueError, match="pressure_ceiling"):
        Params(pressure_ceiling=0.0)
    with pytest.raises(ValueError, match="u_darcy"):
        Params(use_pressure_control=True, u_darcy=0.0)


def test_campos_novos_estao_no_grupo_injecao_com_o_valor_de_antes():
    novos = {"use_pressure_control", "pressure_ceiling"}
    assert novos <= set(bb.GROUPS["injecao"])
    assert set(bb.CAMPOS_POSTERIORES) == novos
    for nome, valor in bb.CAMPOS_POSTERIORES.items():
        assert getattr(Params(), nome) == valor, nome


# --------------------------------------------- campaign resumption (pure)
def _escreve(tmp_path, nome, texto):
    arquivo = tmp_path / nome
    arquivo.write_text(texto, encoding="utf-8")
    return arquivo


def _avaliacao(valor):
    return bb.Evaluation(
        resposta=valor, resposta_nome="skin_k",
        observaveis={"skin_k": valor, "k_glob": 0.5, "pvi": 0.2},
        parametros={}, pvi_final=0.2, passos=10, cortes=0, tempo_s=1.5,
        status="ok", erro="")


def _tabela_antiga(tmp_path):
    """Complete table and the `.caso.json` that a campaign used to write.

    Both runs are already done, so resuming simulates nothing: what is tested
    is only the comparison of the saved case with the current one.
    """
    caso = bb.CaseFile(parametros=dict(MINUSCULO), pvi=0.2,
                       fatores={"A": bb.Factor("beta_a")})
    matriz = _escreve(tmp_path, "m.txt", "1\t1\t-1\n2\t2\t1\n")
    ensaios = bb.read_matrix(matriz, caso)
    bb.write_results(tmp_path / "r.csv", ensaios,
                     {1: _avaliacao(10.5), 2: _avaliacao(11.0)}, "br")
    resolvido = replace(caso, parametros=caso.params().to_dict())
    antigo = replace(resolvido, parametros={
        n: v for n, v in resolvido.parametros.items()
        if n not in bb.CAMPOS_POSTERIORES})
    antigo.save(tmp_path / "r.caso.json")
    return caso, matriz


def test_retomada_aceita_tabela_anterior_ao_interruptor(tmp_path):
    caso, matriz = _tabela_antiga(tmp_path)
    resumo = bb.run_campaign(caso, matriz, tmp_path / "r.csv")
    assert (resumo.total, resumo.recuperados) == (2, 2)
    gravado = bb.CaseFile.load(tmp_path / "r.caso.json")
    assert set(gravado.parametros) == {f.name for f in fields(Params)}


def test_retomada_recusa_tabela_antiga_com_o_controle_ligado(tmp_path):
    caso, matriz = _tabela_antiga(tmp_path)
    ligado = replace(caso, parametros={**caso.parametros,
                                       "use_pressure_control": True})
    with pytest.raises(ValueError, match="another case"):
        bb.run_campaign(ligado, matriz, tmp_path / "r.csv")


# ------------------------------------------------------------ simulating
@pytest.fixture(scope="module")
def controlado():
    """Legacy case with ceiling 1.3, taken to PVI 0.15 by PVI marching."""
    m = _controlado()
    m.advance_to_pvi(ALVO)
    return m


def test_vazao_imposta_relata_u_unitario_e_p_igual_a_rd_ap():
    from saltfines import Model

    m = Model(Params.legado(mesh_cells=40))
    m.advance_to_pvi(0.02)
    obs = m.observables()
    assert obs["u_ratio"] == 1.0
    assert obs["p_ratio"] == obs["RD_ap"]
    assert obs["pvi"] == m.pvi == m.t * m.p.pvi_scale


def test_teto_inatingivel_reproduz_a_vazao_imposta():
    from saltfines import Model

    imposta = Model(_legado())
    imposta.advance_to_pvi(0.05)
    livre = Model(_legado(use_pressure_control=True, pressure_ceiling=1.0e6))
    livre.advance_to_pvi(0.05)
    assert livre.u == livre.u_nominal
    assert livre.n_steps == imposta.n_steps
    oi, ol = imposta.observables(), livre.observables()
    for chave in CHAVES + ("pvi",):
        assert ol[chave] == pytest.approx(oi[chave], rel=1e-10), chave
    for nome in ("S_g", "Sa", "Sf", "kappa"):
        assert np.allclose(livre.field(nome), imposta.field(nome),
                           rtol=1e-10, atol=1e-14), nome


def test_lei_de_controle_vale_no_inicio_de_cada_passo():
    m = _controlado()
    por_tempo = 1.0 / (m.p.porosidade * m.p.domain_length)
    integral, amarrados, pior_excesso = 0.0, 0, 0.0
    while m.pvi < 0.1:
        rd = m.diag.apparent_damage_ratio()          # state at the start
        dt = m.step()
        esperado = min(m.u_nominal, m.u_nominal * TETO / rd)
        assert m.u == pytest.approx(esperado, rel=1e-14)
        amarrados += m.u < m.u_nominal
        integral += m.u * dt * por_tempo
        p_fim = m.u / m.u_nominal * m.diag.apparent_damage_ratio()
        pior_excesso = max(pior_excesso, p_fim / TETO - 1.0)
    assert amarrados > 0, "ceiling never active: the test would pass vacuously"
    assert m.pvi == pytest.approx(integral, rel=1e-12)
    # The lag lets the overpressure exceed the ceiling by as much as RD_ap
    # grows in one step: about 2.6 % with the default dt_max, 0.75 % with
    # dt_max / 4.
    assert pior_excesso < 0.05


def test_marcha_fecha_o_alvo_em_pvi_e_leva_mais_tempo(controlado):
    m = controlado
    assert m.pvi == pytest.approx(ALVO, abs=1.0e-9)
    assert m.observables()["pvi"] == m.pvi
    assert m.u < m.u_nominal
    # with the reduced rate, the same volume takes longer to enter
    assert m.t > 1.1 * ALVO / m.p.pvi_scale


def test_conservacao_com_vazao_variavel(controlado):
    """Salt and fines close to machine precision also with varying u."""
    erros = controlado.balance_errors()
    assert abs(erros["salt_err"]) < 1.0e-10
    assert abs(erros["fines_err"]) < 1.0e-10


def test_sobrepressao_relatada_fica_no_teto(controlado):
    obs = controlado.observables()
    assert obs["p_ratio"] == pytest.approx(obs["u_ratio"] * obs["RD_ap"],
                                           rel=1e-14)
    assert obs["p_ratio"] == pytest.approx(TETO, rel=0.05)


def test_controle_exige_a_velocidade_uniforme_do_1d():
    """In the five-spot the rate comes from Darcy: the mode does not apply."""
    import firedrake as fd
    from saltfines import Model
    from saltfines.flow import Flow

    fluxo = Flow(velocity=fd.as_vector([fd.Constant(1.0)]),
                 speed=fd.Constant(1.0))
    with pytest.raises(NotImplementedError, match="1D"):
        Model(Params.legado(mesh_cells=20, use_pressure_control=True),
              flow=fluxo)


@pytest.mark.slow
def test_defasagem_cai_com_o_passo_de_tempo():
    """The excess over the ceiling at the end of the step is the error of the
    lagged coupling: with dt_max four times smaller it drops below half."""
    def pior_excesso(dt_max):
        m = _controlado(dt_max=dt_max)
        pior = 0.0
        while m.pvi < ALVO:
            m.step()
            p_fim = m.u / m.u_nominal * m.diag.apparent_damage_ratio()
            pior = max(pior, p_fim / TETO - 1.0)
        return pior

    grosso, fino = pior_excesso(0.02), pior_excesso(0.005)
    assert 0.0 < fino < 0.5 * grosso
