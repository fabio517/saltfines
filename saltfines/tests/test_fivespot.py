"""2D model in the quarter five-spot.

The tests focus on the properties that the move to two dimensions could
break: the labelling of the wall, the conservation of the Darcy flux and,
consequently, the conservation of the inventories in transport.
"""

import os
from pathlib import Path

import firedrake as fd
import numpy as np
import pytest

from saltfines import Params

# Mesh shipped with the package (exemplos/fivespot.msh); the environment
# variable SALTFINES_FIVESPOT_MSH points to another one, if needed.
MSH = Path(os.environ.get(
    "SALTFINES_FIVESPOT_MSH",
    Path(__file__).resolve().parents[1] / "exemplos" / "fivespot.msh"))
pytestmark = pytest.mark.skipif(not MSH.exists(),
                                reason=f"mesh not found: {MSH}")

RATE = 1.0


@pytest.fixture(scope="module")
def modelo():
    from saltfines.fivespot import FiveSpotModel
    return FiveSpotModel(Params(porosidade=0.2), MSH, rate=RATE)


# ----------------------------------------------------------------- mesh
def test_parede_marcada_como_complemento():
    """The mesh has only the wells; the inferred wall closes the boundary."""
    from saltfines.flow import label_walls

    bruta = fd.Mesh(str(MSH))
    assert sorted(int(m) for m in bruta.exterior_facets.unique_markers) == [1, 2]

    malha = label_walls(bruta, (1, 2), 3)
    um = fd.Function(fd.FunctionSpace(malha, "DG", 0)).assign(1.0)
    partes = {int(mk): fd.assemble(um * fd.ds(int(mk)))
              for mk in malha.exterior_facets.unique_markers}
    assert sorted(partes) == [1, 2, 3]
    total = fd.assemble(um * fd.ds)
    assert sum(partes.values()) == pytest.approx(total, rel=1e-12)
    # unit domain with two quarter discs of radius 0.1 removed
    assert partes[3] == pytest.approx(3.6, rel=1e-9)
    assert partes[1] == pytest.approx(partes[2], rel=1e-9)


def test_relabel_e_idempotente():
    from saltfines.flow import label_walls

    m1 = label_walls(fd.Mesh(str(MSH)), (1, 2), 3)
    assert label_walls(m1, (1, 2), 3) is m1


# ---------------------------------------------------------------- Darcy
def test_darcy_conserva_a_vazao(modelo):
    """Injected = produced, and impermeable wall: this is what makes the
    DG0 transport conservative to machine precision."""
    q_in, q_out, q_wall = modelo.darcy.rates()
    assert q_in == pytest.approx(RATE, rel=1e-10)
    assert q_out == pytest.approx(RATE, rel=1e-10)
    assert abs(q_wall) < 1e-12


def test_divergente_nulo_por_celula(modelo):
    div = fd.Function(modelo.V).interpolate(fd.div(modelo.darcy.velocity))
    assert np.max(np.abs(div.dat.data_ro)) < 1e-8


def test_fator_de_forma_e_medido(modelo):
    """G = 2 pi lambda_ref dp_0 / Q, with dp_0 taken from the solver itself."""
    lam_ref = modelo.p.krw_max / modelo.p.visc_water
    esperado = 2 * np.pi * lam_ref * modelo.dp_0 / RATE
    assert modelo.shape_factor == pytest.approx(esperado, rel=1e-12)
    assert modelo.dp_0 > 0.0


def test_estado_inicial_sem_dano(modelo):
    obs = modelo.observables()
    assert obs["J"] == pytest.approx(1.0, rel=1e-12)
    assert abs(obs["skin"]) < 1e-9
    assert obs["k_glob"] == pytest.approx(1.0, rel=1e-9)
    assert obs["II_ratio"] == pytest.approx(1.0, rel=1e-12)


def test_pvi_usa_o_volume_poroso_do_dominio(modelo):
    assert modelo.pore_volume == pytest.approx(
        modelo.p.porosidade * modelo.diag.domain_measure, rel=1e-12)
    assert modelo.pvi_scale == pytest.approx(RATE / modelo.pore_volume,
                                             rel=1e-12)


def test_passo_de_tempo_vem_do_courant_local(modelo):
    """The 1D dt_max would give Courant ~50 on the refined mesh."""
    assert modelo.p.dt_max == pytest.approx(2.0 * modelo.local_time_scale(),
                                            rel=1e-9)
    assert modelo.p.dt_max < Params().dt_max


# ------------------------------------------------------------- transport
def test_conservacao_apos_alguns_passos():
    """The central property: salt and fines close to machine precision in
    2D as well, because the RT velocity is exactly conservative."""
    from saltfines.fivespot import FiveSpotModel

    m = FiveSpotModel(Params(porosidade=0.2), MSH, rate=RATE,
                      reference_skin=False)
    for _ in range(3):
        m.step()
    erros = m.balance_errors()
    assert abs(erros["salt_err"]) < 1e-10
    assert abs(erros["fines_err"]) < 1e-10
    assert abs(erros["water_err"]) < 1e-2      # defect of hypothesis H3

    campos = {n: m.field(n) for n in ("S_g", "S_l", "phi", "kappa")}
    assert campos["S_g"].min() > -1e-12
    assert campos["S_l"].max() < 1.0 + 1e-12
    assert campos["phi"].min() > 0.0
    assert campos["kappa"].min() > 0.0


@pytest.mark.slow
def test_dano_reduz_a_permeabilidade_e_aparece_no_skin():
    """After injection, the absolute-permeability skin must be positive and
    the mobility skin negative: CO2 is more mobile than the brine."""
    from saltfines.fivespot import FiveSpotModel

    # legacy case: with the physical c_w of the default case the dry ring
    # has not yet formed at PVI 0.1, and the test was set up with the legacy
    m = FiveSpotModel(Params.legado(porosidade=0.2), MSH, rate=RATE)
    m.advance_to_pvi(0.1)
    obs = m.observables()
    assert obs["skin_k"] > 0.0
    assert obs["skin_mob"] < 0.0
    assert obs["skin"] == pytest.approx(obs["skin_k"] + obs["skin_mob"],
                                        rel=1e-9)
    assert m.field("Sa").max() > 0.0           # there is retained salt
    assert m.field("kappa").min() < 1.0        # there is damage
