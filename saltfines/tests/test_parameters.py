"""Params: validation, derived quantities and JSON round trip."""

import pytest

from saltfines import LEGADO, Params

# PHREEQC 3.8.6 references (pitzer.dat, 50 C, 150 atm, NaCl 2.5568
# mol/kgw), from validation test V01 (`ancoras.json`): salinity of the
# CO2-saturated brine and halite solubility in it, both in crystal volume per
# volume of brine with CO2.
OMEGA_CO2_PHREEQC = 0.06342138746804901       # omega0_cr_co2
C_S_CO2_PHREEQC = 0.1441043664854804          # c_s_cr_co2


def test_caso_base_e_valido():
    p = Params()
    assert p.phi_min < p.porosidade < p.phi_max
    assert p.dx == pytest.approx(p.domain_length / p.mesh_cells)
    # one time unit corresponds to u/(phi0 L) pore volumes
    assert p.pvi_scale == pytest.approx(1.0 / 30.0)


@pytest.mark.parametrize("override", [
    {"porosidade": 0.0},                 # zero porosity
    {"porosidade": 1.5},                 # porosity above one
    {"c_g": 0.7, "c_w": 0.5},            # no volume left for the flash
    {"omega_0": 0.9},                    # salinity above solubility
    {"mesh_cells": 1},                   # degenerate mesh
    {"tau_salt": 0.0},                   # instantaneous relaxation, no limit
    {"gas_damage_split": 1.5},           # split outside [0, 1]
    {"s_wr": 0.8, "s_gr": 0.3},          # residuals sum to more than one
    {"dt_min": 1.0, "dt_max": 1.0e-3},   # empty dt range
])
def test_combinacoes_invalidas_falham_na_construcao(override):
    """Failing early costs milliseconds; failing late costs a campaign."""
    with pytest.raises(ValueError):
        Params(**override)


def test_ida_e_volta_em_json(tmp_path):
    original = Params(mesh_cells=321, tau_salt=0.37, beta_a=1234.0)
    arquivo = tmp_path / "caso.json"
    original.to_json(arquivo)
    assert Params.from_json(arquivo) == original


def test_json_parcial_preenche_com_o_caso_base(tmp_path):
    """A PHREEQC calibration delivers only the equilibrium constants."""
    arquivo = tmp_path / "phreeqc.json"
    arquivo.write_text('{"c_g": 0.2, "c_s": 0.3, "irrelevante": 7}',
                       encoding="utf-8")
    p = Params.from_json(arquivo)
    assert (p.c_g, p.c_s) == (0.2, 0.3)
    assert p.porosidade == Params.porosidade      # rest from the base case


def test_replace_revalida():
    p = Params()
    assert p.replace(mesh_cells=50).mesh_cells == 50
    with pytest.raises(ValueError):
        p.replace(porosidade=-0.1)


def test_o_caso_padrao_e_termodinamicamente_consistente():
    """The mixed basis omega_0 (CO2-free) + c_s (with CO2) reproduces PHREEQC.

    The model dilutes the salinity by (1 - c_w - c_g)/(1 - c_w) when CO2
    dissolves. With the mixed pair, the two-phase brine has the salinity that
    PHREEQC computes for the CO2-saturated brine, and the water fraction that
    must evaporate before halite precipitates (f*) matches PHREEQC's. Changing
    the basis of either breaks the agreement: with c_s in CO2-free brine, f*
    comes out 2.4 % higher; with both on a mass basis (the legacy), 4.8 %
    higher.
    """
    p = Params()
    omega_r = p.omega_0 * (1.0 - p.c_w - p.c_g) / (1.0 - p.c_w)
    assert omega_r == pytest.approx(OMEGA_CO2_PHREEQC, rel=1e-4)
    f_modelo = 1.0 - omega_r / p.c_s
    f_phreeqc = 1.0 - OMEGA_CO2_PHREEQC / C_S_CO2_PHREEQC
    assert f_modelo == pytest.approx(f_phreeqc, abs=1e-4)
    # the legacy, with both constants on a mass basis, misses f* by 0.027
    q = Params.legado()
    f_legado = 1.0 - q.omega_0 * (1.0 - q.c_w - q.c_g) / (1.0 - q.c_w) / q.c_s
    assert abs(f_legado - f_phreeqc) > 0.02


def test_legado_e_o_caso_anterior_inteiro():
    """`Params.legado()` changes only the default's equilibrium constants."""
    q = Params.legado()
    assert {n: getattr(q, n) for n in LEGADO} == {
        "c_g": 0.16, "c_w": 0.08, "c_s": 0.26, "omega_0": 0.13, "c_e": 0.015}
    assert q.replace(**{n: getattr(Params(), n) for n in LEGADO}) == Params()
    assert Params.legado(mesh_cells=200).mesh_cells == 200
    with pytest.raises(TypeError):
        LEGADO["c_s"] = 0.1            # the legacy record is immutable


def test_constantes_em_maiusculas_para_os_drivers():
    from saltfines import default_constants
    consts = default_constants()
    assert consts["POROSIDADE"] == Params.porosidade
    assert consts["TAU_SALT"] == Params.tau_salt
