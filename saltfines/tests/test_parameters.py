"""Params: validacao, derivadas e ida e volta em JSON."""

import pytest

from saltfines import LEGADO, Params

# Referencias do PHREEQC 3.8.6 (pitzer.dat, 50 C, 150 atm, NaCl 2,5568
# mol/kgw), do teste V01 da validacao (`ancoras.json`): salinidade da salmoura
# saturada em CO2 e solubilidade da halita nela, ambas em volume de cristal
# por volume de salmoura com CO2.
OMEGA_CO2_PHREEQC = 0.06342138746804901       # omega0_cr_co2
C_S_CO2_PHREEQC = 0.1441043664854804          # c_s_cr_co2


def test_caso_base_e_valido():
    p = Params()
    assert p.phi_min < p.porosidade < p.phi_max
    assert p.dx == pytest.approx(p.domain_length / p.mesh_cells)
    # uma unidade de tempo corresponde a u/(phi0 L) volumes porosos
    assert p.pvi_scale == pytest.approx(1.0 / 30.0)


@pytest.mark.parametrize("override", [
    {"porosidade": 0.0},                 # porosidade nula
    {"porosidade": 1.5},                 # porosidade acima de um
    {"c_g": 0.7, "c_w": 0.5},            # nao sobra volume para o flash
    {"omega_0": 0.9},                    # salinidade acima da solubilidade
    {"mesh_cells": 1},                   # malha degenerada
    {"tau_salt": 0.0},                   # relaxacao instantanea sem limite
    {"gas_damage_split": 1.5},           # reparticao fora de [0, 1]
    {"s_wr": 0.8, "s_gr": 0.3},          # residuais somam mais de um
    {"dt_min": 1.0, "dt_max": 1.0e-3},   # faixa de dt vazia
])
def test_combinacoes_invalidas_falham_na_construcao(override):
    """Falhar cedo custa milissegundos; falhar tarde custa uma campanha."""
    with pytest.raises(ValueError):
        Params(**override)


def test_ida_e_volta_em_json(tmp_path):
    original = Params(mesh_cells=321, tau_salt=0.37, beta_a=1234.0)
    arquivo = tmp_path / "caso.json"
    original.to_json(arquivo)
    assert Params.from_json(arquivo) == original


def test_json_parcial_preenche_com_o_caso_base(tmp_path):
    """Uma calibracao PHREEQC entrega so as constantes de equilibrio."""
    arquivo = tmp_path / "phreeqc.json"
    arquivo.write_text('{"c_g": 0.2, "c_s": 0.3, "irrelevante": 7}',
                       encoding="utf-8")
    p = Params.from_json(arquivo)
    assert (p.c_g, p.c_s) == (0.2, 0.3)
    assert p.porosidade == Params.porosidade      # o resto veio do caso base


def test_replace_revalida():
    p = Params()
    assert p.replace(mesh_cells=50).mesh_cells == 50
    with pytest.raises(ValueError):
        p.replace(porosidade=-0.1)


def test_o_caso_padrao_e_termodinamicamente_consistente():
    """A base mista omega_0 (sem CO2) + c_s (com CO2) reproduz o PHREEQC.

    O modelo dilui a salinidade por (1 - c_w - c_g)/(1 - c_w) quando o CO2 se
    dissolve. Com o par misto, a salmoura bifasica tem a salinidade que o
    PHREEQC calcula para a salmoura saturada em CO2, e a fracao de agua que
    precisa evaporar ate a halita precipitar (f*) bate com a dele. Trocar a
    base de uma delas quebra o acordo: com c_s na salmoura sem CO2, f* sai
    2,4 % acima; com as duas na base massica (o legado), 4,8 % acima.
    """
    p = Params()
    omega_r = p.omega_0 * (1.0 - p.c_w - p.c_g) / (1.0 - p.c_w)
    assert omega_r == pytest.approx(OMEGA_CO2_PHREEQC, rel=1e-4)
    f_modelo = 1.0 - omega_r / p.c_s
    f_phreeqc = 1.0 - OMEGA_CO2_PHREEQC / C_S_CO2_PHREEQC
    assert f_modelo == pytest.approx(f_phreeqc, abs=1e-4)
    # o legado, com as duas constantes em base massica, erra f* em 0.027
    q = Params.legado()
    f_legado = 1.0 - q.omega_0 * (1.0 - q.c_w - q.c_g) / (1.0 - q.c_w) / q.c_s
    assert abs(f_legado - f_phreeqc) > 0.02


def test_legado_e_o_caso_anterior_inteiro():
    """`Params.legado()` muda so as constantes de equilibrio do padrao."""
    q = Params.legado()
    assert {n: getattr(q, n) for n in LEGADO} == {
        "c_g": 0.16, "c_w": 0.08, "c_s": 0.26, "omega_0": 0.13, "c_e": 0.015}
    assert q.replace(**{n: getattr(Params(), n) for n in LEGADO}) == Params()
    assert Params.legado(mesh_cells=200).mesh_cells == 200
    with pytest.raises(TypeError):
        LEGADO["c_s"] = 0.1            # o registro do legado e imutavel


def test_constantes_em_maiusculas_para_os_drivers():
    from saltfines import default_constants
    consts = default_constants()
    assert consts["POROSIDADE"] == Params.porosidade
    assert consts["TAU_SALT"] == Params.tau_salt
