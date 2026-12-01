"""O catalogo de mecanismos: consistencia e contrato de desligamento.

Duas camadas. A primeira e pura e roda em milissegundos: verifica que o
catalogo esta bem formado, que todo desligamento produz um `Params` valido e
que as relacoes de dependencia fecham. A segunda simula, e verifica o CONTRATO:
quando um mecanismo declara que zera um inventario, ele precisa de fato zerar.

A segunda camada e o que impede o catalogo de virar documentacao desatualizada.
Um mecanismo que passa a ser controlado por outro parametro, ou uma taxa que
ganha um segundo caminho de alimentacao, quebra o teste em vez de passar
despercebido.
"""

from dataclasses import fields

import pytest

from saltfines import Params, physics

# Perfil curto para os testes que simulam, sobre o caso LEGADO: mesmo dx do
# caso base, dominio de 10 e t = 2, o suficiente para a zona seca se formar e
# os inventarios aparecerem. Com o c_w fisico do caso padrao nada secaria em
# t = 2, e a segunda metade do contrato (o campo e nao nulo com o mecanismo
# ligado) falharia por vacuidade.
CURTO = {"domain_length": 10.0, "mesh_cells": 100}
CURTO_PVI = 0.6
ZERO = 1.0e-12

CAMPOS_PARAMS = {f.name for f in fields(Params)}


# ------------------------------------------------------- catalogo bem formado
def test_nomes_sao_unicos():
    nomes = [m.name for m in physics.MECHANISMS]
    assert len(nomes) == len(set(nomes))
    assert set(nomes) == set(physics.BY_NAME)


@pytest.mark.parametrize("m", physics.MECHANISMS, ids=lambda m: m.name)
def test_mecanismo_referencia_parametros_reais(m):
    """Um `knob` ou um `off` com nome errado tornaria o catalogo mentiroso."""
    assert m.knobs, f"{m.name} nao declara nenhum parametro"
    for k in m.knobs:
        assert k in CAMPOS_PARAMS, f"{m.name}: knob inexistente {k!r}"
    for k in (m.off or {}):
        assert k in CAMPOS_PARAMS, f"{m.name}: off com campo inexistente {k!r}"
    for d in m.needs:
        assert d in physics.BY_NAME, f"{m.name}: depende de {d!r}, que nao existe"
    assert m.doc and m.law and m.where


@pytest.mark.parametrize("m", physics.MECHANISMS, ids=lambda m: m.name)
def test_desligar_produz_params_valido(m):
    """Todo desligamento tem de passar pela validacao de `Params`."""
    if not m.switchable:
        with pytest.raises(ValueError, match="nao e desligavel"):
            physics.disable(m.name)
        return
    p = Params(**physics.disable(m.name))
    assert physics.is_off(m, p)
    assert m.name in physics.inactive(p)


def test_desligar_tudo_de_uma_vez_tambem_e_valido():
    """O caso extremo: nenhuma fisica alem do escoamento."""
    p = Params(**physics.disable(*physics.SWITCHABLE))
    assert set(physics.inactive(p)) == set(physics.SWITCHABLE)
    assert physics.active(p) == ("deslocamento",)


def test_caso_base_tem_tudo_ligado_menos_o_dano_seletivo():
    for p in (Params(), Params.legado()):
        assert physics.inactive(p) == ("dano_seletivo_ao_gas",)


def test_closure_fecha_as_dependencias():
    assert physics.closure(["dissolucao_mineral"]) == (
        "dissolucao_mineral", "liberacao_de_finos")
    # transitiva: sem CO2 dissolvido nao ha acidificacao, logo nem finos
    assert physics.closure(["dissolucao_co2"]) == (
        "dissolucao_co2", "dissolucao_mineral", "liberacao_de_finos")
    # idempotente
    uma = physics.closure(["dissolucao_co2"])
    assert physics.closure(uma) == uma


def test_closure_nao_tem_ciclo():
    """Um ciclo em `needs` faria `closure` girar para sempre."""
    for m in physics.MECHANISMS:
        assert m.name not in m.needs
        if m.switchable:
            assert physics.closure([m.name])          # termina


def test_disable_detecta_conflito():
    """Nao ocorre no catalogo atual, mas uma adicao futura poderia criar."""
    a = physics.Mechanism(name="_a", title="", doc="d", law="l", where="w",
                          knobs=("c_g",), off={"c_g": 0.0})
    b = physics.Mechanism(name="_b", title="", doc="d", law="l", where="w",
                          knobs=("c_g",), off={"c_g": 0.5})
    guardado = dict(physics.BY_NAME)
    physics.BY_NAME.update({"_a": a, "_b": b})
    try:
        with pytest.raises(ValueError, match="conflito"):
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
    with pytest.raises(KeyError, match="disponiveis"):
        physics.get("fitracao_de_finos")           # erro de digitacao


# --------------------------------------------------- contrato de desligamento
def _rodar(**over):
    from saltfines import Model

    m = Model(Params.legado(**{**CURTO, **over}))
    m.advance_to_pvi(CURTO_PVI)
    return m


@pytest.fixture(scope="module")
def base_curto():
    """O caso legado no perfil curto, para confirmar que os campos que os
    mecanismos prometem zerar sao NAO nulos quando eles estao ligados."""
    return _rodar()


COM_SILENCES = [m for m in physics.MECHANISMS if m.silences]


@pytest.mark.parametrize("m", COM_SILENCES, ids=lambda m: m.name)
def test_o_que_o_mecanismo_promete_zerar_de_fato_zera(m, base_curto):
    """O contrato: desligar o mecanismo tem de anular os campos declarados.

    A segunda metade do teste importa tanto quanto a primeira: os mesmos campos
    precisam ser NAO nulos com o mecanismo ligado. Sem isso, um campo que nunca
    se ativa passaria no teste por vacuidade.
    """
    p = Params.legado(**{**CURTO, **physics.disable(m.name)})
    modelo = _rodar(**physics.disable(m.name))
    for campo in m.silences:
        total = float(modelo.field(campo).sum()) * p.dx
        assert abs(total) < ZERO, f"{m.name} desligado, mas {campo} = {total:g}"
        ativo = float(base_curto.field(campo).sum()) * base_curto.p.dx
        assert abs(ativo) > ZERO, (
            f"{campo} tambem e nulo no caso legado: o teste passaria por "
            "vacuidade")


@pytest.mark.slow
def test_sem_nenhuma_fisica_a_permeabilidade_fica_intacta():
    """Desligado tudo, o problema vira Buckley-Leverett e nao ha dano algum.

    E o teste mais forte do catalogo: se algum caminho de dano sobrevivesse a
    desligar os dezesseis mecanismos, apareceria aqui.
    """
    modelo = _rodar(**physics.disable(*physics.SWITCHABLE))
    assert float(modelo.field("kappa").min()) > 1.0 - 1e-12
    assert abs(modelo.observables()["skin_k"]) < 1e-9
    for campo in ("Y", "A", "P", "Sa", "Sf", "D", "M", "N"):
        assert abs(float(modelo.field(campo).sum())) < ZERO, campo
