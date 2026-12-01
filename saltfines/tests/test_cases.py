"""O lote de cenarios: estrutura do catalogo e invariantes da fisica.

Duas camadas, como em `test_physics.py`. A primeira nao simula e roda em
milissegundos: verifica que a escada e de fato cumulativa, que o ultimo degrau
reproduz o caso legado (a base do catalogo, ver `cases.py`) e que todo
cenario produz um `Params` valido. A segunda
roda o lote inteiro no perfil rapido e transforma cada invariante declarada em
`cases.py` num teste com nome proprio.

A segunda camada e marcada como lenta (cerca de nove minutos). Ela e a
documentacao executavel do modelo: se um degrau deixar de fazer o que o
`doc` dele afirma, o teste que falha diz exatamente qual afirmacao caiu.

    python -m pytest saltfines/tests/test_cases.py -q            # so a estrutura
    python -m pytest saltfines/tests/test_cases.py -q --runslow  # o lote inteiro
"""

import pytest

from saltfines import LEGADO, Params, cases, physics


# ------------------------------------------------------ estrutura do catalogo
def test_a_escada_e_cumulativa():
    """Cada degrau liga tudo o que o anterior ligava, mais o que declara."""
    anterior = set()
    for c in cases.ESCADA:
        ligados = set(c.on) - {"deslocamento"}
        assert anterior <= ligados, (
            f"{c.name} desligou algo que {len(anterior)} degraus antes ligaram")
        assert ligados - anterior == set(c.adds), (
            f"{c.name} diz acrescentar {c.adds} mas acrescentou "
            f"{ligados - anterior}")
        anterior = ligados


def test_o_primeiro_degrau_e_deslocamento_puro():
    p = cases.ESCADA[0].params()
    assert physics.active(p) == ("deslocamento",)
    assert (p.c_g, p.c_w, p.omega_0, p.c_e, p.sigma_ai) == (0.0,) * 5


def test_o_ultimo_degrau_e_exatamente_o_caso_legado():
    """Se isto falhar, a escada deixou de descrever o modelo que existe.

    O catalogo parte do caso legado, e nao do padrao: as invariantes foram
    estabelecidas com ele (ver o docstring de `cases.py`).
    """
    assert cases.ESCADA[-1].params() == Params.legado()


@pytest.mark.parametrize("c", cases.all_cases(False),
                         ids=lambda c: c.name)
def test_todo_cenario_produz_params_valido(c):
    p = c.params()
    assert isinstance(p, Params)
    assert set(c.off) <= set(physics.BY_NAME)
    assert c.checks, f"{c.name} nao declara nenhuma invariante"
    assert c.doc


@pytest.mark.parametrize("c", cases.all_cases(False), ids=lambda c: c.name)
def test_o_perfil_rapido_preserva_dx_e_a_fisica(c):
    """O perfil rapido so pode mexer em dominio e malha.

    Mexer numa constante fisica invalidaria as invariantes: elas seriam
    verificadas sobre um problema diferente do que o caso descreve.
    """
    cheio, rapido = c.params(), c.quick().params()
    assert rapido.dx == pytest.approx(cheio.dx, rel=1e-9)
    assert rapido.domain_length < cheio.domain_length
    livres = {"domain_length", "mesh_cells"}
    for campo in cheio.to_dict():
        if campo not in livres:
            assert getattr(rapido, campo) == getattr(cheio, campo), campo


def test_nome_errado_da_mensagem_util():
    with pytest.raises(KeyError, match="disponiveis"):
        cases.get("complete")


def test_o_caso_calibrado_carrega_as_correcoes_do_phreeqc():
    c = cases.calibrated_case()
    assert set(c.overrides) == {"omega_0", "c_s", "c_g"}
    p = c.params()
    assert p.omega_0 < LEGADO["omega_0"] and p.c_s < LEGADO["c_s"]
    assert p.c_w == LEGADO["c_w"] and p.c_e == LEGADO["c_e"]
    assert p != Params()          # o calibrado nao e o caso padrao


# --------------------------------------------------------------- o lote
@pytest.fixture(scope="module")
def lote():
    """Roda o lote inteiro uma vez, no perfil rapido."""
    return cases.run_batch(quick=True)


_PARES = [(c, chk) for c in cases.all_cases(False) for chk in c.checks]


@pytest.mark.slow
@pytest.mark.parametrize("caso,verificacao", _PARES,
                         ids=[f"{c.name}::{chk.doc[:48]}"
                              for c, chk in _PARES])
def test_invariante_do_caso(caso, verificacao, lote):
    r = lote[caso.name]
    assert verificacao.test(r), (
        f"{caso.name}: {verificacao.doc}\n"
        f"  skin={r.skin:.4f} kappa_min={r.minimum['kappa']:.5f} "
        f"Sa={r.totals['Sa']:.6f} Sf={r.totals['Sf']:.6f} "
        f"A={r.totals['A']:.3e} P={r.totals['P']:.3e} "
        f"S_l_min={r.minimum['S_l']:.4f}")


@pytest.mark.slow
@pytest.mark.parametrize("cc", cases.CROSS_CHECKS,
                         ids=[cc.doc[:56] for cc in cases.CROSS_CHECKS])
def test_invariante_entre_casos(cc, lote):
    faltando = [n for n in cc.cases if n not in lote]
    if faltando:
        pytest.skip(f"casos ausentes do lote: {faltando}")
    assert cc.test(lote), (
        cc.doc + "\n  " + ", ".join(
            f"{n}: skin={lote[n].skin:.3f} Sa={lote[n].totals['Sa']:.5f} "
            f"Sf={lote[n].totals['Sf']:.5f}" for n in cc.cases))


@pytest.mark.slow
def test_a_conservacao_sobrevive_a_desligar_mecanismos(lote):
    """Sal e finos continuam fechando na precisao da maquina em todo cenario.

    E o que garante que os interruptores nao introduziram nenhum caminho que
    cria ou destroi massa.
    """
    for nome, r in lote.items():
        assert abs(r.observables["salt_err"]) < 1e-9, nome
        assert abs(r.observables["fines_err"]) < 1e-9, nome


@pytest.mark.slow
def test_a_escada_nao_produz_dano_antes_do_degrau_que_o_introduz(lote):
    """Os cinco primeiros degraus nao tem nenhuma parcela de dano ligada, e
    portanto k/k0 tem de ser exatamente 1 em todos eles."""
    for c in cases.ESCADA:
        r = lote[c.name]
        if "dano_por_sal" in c.off and "kozeny_carman" in c.off:
            assert r.minimum["kappa"] > 1.0 - 1e-9, c.name
            assert abs(r.skin) < 1e-9, c.name
        else:
            break
