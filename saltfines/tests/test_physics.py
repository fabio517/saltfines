"""The mechanism catalogue: consistency and switch-off contract.

Two layers. The first is pure and runs in milliseconds: it checks that the
catalogue is well formed, that every switch-off produces a valid `Params` and
that the dependency relations close. The second simulates, and checks the
CONTRACT: when a mechanism declares that it zeroes an inventory, it must
actually zero it.

The second layer is what keeps the catalogue from becoming outdated
documentation. A mechanism that comes to be controlled by another parameter,
or a rate that gains a second feeding path, breaks the test instead of going
unnoticed.
"""

from dataclasses import fields

import pytest

from saltfines import Params, physics

# Short profile for the tests that simulate, on the LEGACY case: same dx as
# the base case, domain of 10 and t = 2, enough for the dry zone to form and
# the inventories to appear. With the physical c_w of the default case nothing
# would dry out by t = 2, and the second half of the contract (the field is
# non-zero with the mechanism on) would fail vacuously.
CURTO = {"domain_length": 10.0, "mesh_cells": 100}
CURTO_PVI = 0.6
ZERO = 1.0e-12

CAMPOS_PARAMS = {f.name for f in fields(Params)}


# --------------------------------------------------- well-formed catalogue
def test_nomes_sao_unicos():
    nomes = [m.name for m in physics.MECHANISMS]
    assert len(nomes) == len(set(nomes))
    assert set(nomes) == set(physics.BY_NAME)


@pytest.mark.parametrize("m", physics.MECHANISMS, ids=lambda m: m.name)
def test_mecanismo_referencia_parametros_reais(m):
    """A `knob` or an `off` with a wrong name would make the catalogue lie."""
    assert m.knobs, f"{m.name} declares no parameter"
    for k in m.knobs:
        assert k in CAMPOS_PARAMS, f"{m.name}: nonexistent knob {k!r}"
    for k in (m.off or {}):
        assert k in CAMPOS_PARAMS, f"{m.name}: off with nonexistent field {k!r}"
    for d in m.needs:
        assert d in physics.BY_NAME, f"{m.name}: depends on {d!r}, which does not exist"
    assert m.doc and m.law and m.where


@pytest.mark.parametrize("m", physics.MECHANISMS, ids=lambda m: m.name)
def test_desligar_produz_params_valido(m):
    """Every switch-off must pass the `Params` validation."""
    if not m.switchable:
        with pytest.raises(ValueError, match="is not switchable"):
            physics.disable(m.name)
        return
    p = Params(**physics.disable(m.name))
    assert physics.is_off(m, p)
    assert m.name in physics.inactive(p)


def test_desligar_tudo_de_uma_vez_tambem_e_valido():
    """The extreme case: no physics beyond the flow."""
    p = Params(**physics.disable(*physics.SWITCHABLE))
    assert set(physics.inactive(p)) == set(physics.SWITCHABLE)
    assert physics.active(p) == ("deslocamento",)


def test_caso_base_tem_tudo_ligado_menos_o_dano_seletivo():
    for p in (Params(), Params.legado()):
        assert physics.inactive(p) == ("dano_seletivo_ao_gas",)


def test_closure_fecha_as_dependencias():
    assert physics.closure(["dissolucao_mineral"]) == (
        "dissolucao_mineral", "liberacao_de_finos")
    # transitive: without dissolved CO2 there is no acidification, hence no fines
    assert physics.closure(["dissolucao_co2"]) == (
        "dissolucao_co2", "dissolucao_mineral", "liberacao_de_finos")
    # idempotent
    uma = physics.closure(["dissolucao_co2"])
    assert physics.closure(uma) == uma


def test_closure_nao_tem_ciclo():
    """A cycle in `needs` would make `closure` spin forever."""
    for m in physics.MECHANISMS:
        assert m.name not in m.needs
        if m.switchable:
            assert physics.closure([m.name])          # terminates


def test_disable_detecta_conflito():
    """Does not occur in the current catalogue, but a future addition could create it."""
    a = physics.Mechanism(name="_a", title="", doc="d", law="l", where="w",
                          knobs=("c_g",), off={"c_g": 0.0})
    b = physics.Mechanism(name="_b", title="", doc="d", law="l", where="w",
                          knobs=("c_g",), off={"c_g": 0.5})
    guardado = dict(physics.BY_NAME)
    physics.BY_NAME.update({"_a": a, "_b": b})
    try:
        with pytest.raises(ValueError, match="conflict"):
            physics.disable("_a", "_b")
    finally:
        physics.BY_NAME.clear()
        physics.BY_NAME.update(guardado)


def test_only_deixa_ligado_exatamente_o_pedido():
    p = Params(**physics.only("evaporacao", "precipitacao_de_sal"))
    ligados = set(physics.active(p))
    assert ligados == {"deslocamento", "evaporacao", "precipitacao_de_sal"}


def test_active_e_inactive_particionam_o_catalogo():
    for p in (Params(), Params(**physics.disable(*physics.SWITCHABLE))):
        assert (set(physics.active(p)) | set(physics.inactive(p))
                == set(physics.BY_NAME))
        assert not set(physics.active(p)) & set(physics.inactive(p))


def test_nome_errado_da_mensagem_util():
    with pytest.raises(KeyError, match="available"):
        physics.get("fitracao_de_finos")           # typo


# ------------------------------------------------------ switch-off contract
def _rodar(**over):
    from saltfines import Model

    m = Model(Params.legado(**{**CURTO, **over}))
    m.advance_to_pvi(CURTO_PVI)
    return m


@pytest.fixture(scope="module")
def base_curto():
    """The legacy case on the short profile, to confirm that the fields the
    mechanisms promise to zero are NON-zero when they are switched on."""
    return _rodar()


COM_SILENCES = [m for m in physics.MECHANISMS if m.silences]


@pytest.mark.parametrize("m", COM_SILENCES, ids=lambda m: m.name)
def test_o_que_o_mecanismo_promete_zerar_de_fato_zera(m, base_curto):
    """The contract: switching the mechanism off must nullify the declared
    fields.

    The second half of the test matters as much as the first: the same fields
    must be NON-zero with the mechanism on. Without that, a field that never
    activates would pass the test vacuously.
    """
    p = Params.legado(**{**CURTO, **physics.disable(m.name)})
    modelo = _rodar(**physics.disable(m.name))
    for campo in m.silences:
        total = float(modelo.field(campo).sum()) * p.dx
        assert abs(total) < ZERO, f"{m.name} off, but {campo} = {total:g}"
        ativo = float(base_curto.field(campo).sum()) * base_curto.p.dx
        assert abs(ativo) > ZERO, (
            f"{campo} is also zero in the legacy case: the test would pass "
            "vacuously")


@pytest.mark.slow
def test_sem_nenhuma_fisica_a_permeabilidade_fica_intacta():
    """With everything off, the problem becomes Buckley-Leverett and there is
    no damage at all.

    It is the strongest test of the catalogue: if any damage path survived
    switching off the sixteen mechanisms, it would show up here.
    """
    modelo = _rodar(**physics.disable(*physics.SWITCHABLE))
    assert float(modelo.field("kappa").min()) > 1.0 - 1e-12
    assert abs(modelo.observables()["skin_k"]) < 1e-9
    for campo in ("Y", "A", "P", "Sa", "Sf", "D", "M", "N"):
        assert abs(float(modelo.field(campo).sum())) < ZERO, campo
