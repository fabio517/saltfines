"""The scenario batch: catalogue structure and physics invariants.

Two layers, as in `test_physics.py`. The first does not simulate and runs in
milliseconds: it checks that the ladder is indeed cumulative, that the last
step reproduces the legacy case (the basis of the catalogue, see `cases.py`)
and that every scenario produces a valid `Params`. The second runs the whole
batch in the quick profile and turns each invariant declared in `cases.py`
into a test with its own name.

The second layer is marked as slow (about nine minutes). It is the executable
documentation of the model: if a step stops doing what its `doc` states, the
failing test says exactly which statement fell.

    python -m pytest saltfines/tests/test_cases.py -q            # structure only
    python -m pytest saltfines/tests/test_cases.py -q --runslow  # whole batch
"""

import pytest

from saltfines import LEGADO, Params, cases, physics


# --------------------------------------------------- catalogue structure
def test_a_escada_e_cumulativa():
    """Each step switches on everything the previous one did, plus what it
    declares."""
    anterior = set()
    for c in cases.ESCADA:
        ligados = set(c.on) - {"deslocamento"}
        assert anterior <= ligados, (
            f"{c.name} switched off something that {len(anterior)} earlier "
            f"steps had switched on")
        assert ligados - anterior == set(c.adds), (
            f"{c.name} claims to add {c.adds} but added "
            f"{ligados - anterior}")
        anterior = ligados


def test_o_primeiro_degrau_e_deslocamento_puro():
    p = cases.ESCADA[0].params()
    assert physics.active(p) == ("deslocamento",)
    assert (p.c_g, p.c_w, p.omega_0, p.c_e, p.sigma_ai) == (0.0,) * 5


def test_o_ultimo_degrau_e_exatamente_o_caso_legado():
    """If this fails, the ladder no longer describes the existing model.

    The catalogue starts from the legacy case, not from the default one: the
    invariants were established with it (see the docstring of `cases.py`).
    """
    assert cases.ESCADA[-1].params() == Params.legado()


@pytest.mark.parametrize("c", cases.all_cases(False),
                         ids=lambda c: c.name)
def test_todo_cenario_produz_params_valido(c):
    p = c.params()
    assert isinstance(p, Params)
    assert set(c.off) <= set(physics.BY_NAME)
    assert c.checks, f"{c.name} declares no invariant"
    assert c.doc


@pytest.mark.parametrize("c", cases.all_cases(False), ids=lambda c: c.name)
def test_o_perfil_rapido_preserva_dx_e_a_fisica(c):
    """The quick profile may only touch the domain and the mesh.

    Touching a physical constant would invalidate the invariants: they would
    be checked on a problem different from the one the case describes.
    """
    cheio, rapido = c.params(), c.quick().params()
    assert rapido.dx == pytest.approx(cheio.dx, rel=1e-9)
    assert rapido.domain_length < cheio.domain_length
    livres = {"domain_length", "mesh_cells"}
    for campo in cheio.to_dict():
        if campo not in livres:
            assert getattr(rapido, campo) == getattr(cheio, campo), campo


def test_nome_errado_da_mensagem_util():
    with pytest.raises(KeyError, match="available"):
        cases.get("complete")


def test_o_caso_calibrado_carrega_as_correcoes_do_phreeqc():
    c = cases.calibrated_case()
    assert set(c.overrides) == {"omega_0", "c_s", "c_g"}
    p = c.params()
    assert p.omega_0 < LEGADO["omega_0"] and p.c_s < LEGADO["c_s"]
    assert p.c_w == LEGADO["c_w"] and p.c_e == LEGADO["c_e"]
    assert p != Params()          # the calibrated case is not the default case


# ------------------------------------------------------------ the batch
@pytest.fixture(scope="module")
def lote():
    """Run the whole batch once, in the quick profile."""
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
        pytest.skip(f"cases missing from the batch: {faltando}")
    assert cc.test(lote), (
        cc.doc + "\n  " + ", ".join(
            f"{n}: skin={lote[n].skin:.3f} Sa={lote[n].totals['Sa']:.5f} "
            f"Sf={lote[n].totals['Sf']:.5f}" for n in cc.cases))


@pytest.mark.slow
def test_a_conservacao_sobrevive_a_desligar_mecanismos(lote):
    """Salt and fines still balance to machine precision in every scenario.

    This guarantees that the switches did not introduce any path that
    creates or destroys mass.
    """
    for nome, r in lote.items():
        assert abs(r.observables["salt_err"]) < 1e-9, nome
        assert abs(r.observables["fines_err"]) < 1e-9, nome


@pytest.mark.slow
def test_a_escada_nao_produz_dano_antes_do_degrau_que_o_introduz(lote):
    """The first five steps have no damage term switched on, and therefore
    k/k0 has to be exactly 1 in all of them."""
    for c in cases.ESCADA:
        r = lote[c.name]
        if "dano_por_sal" in c.off and "kozeny_carman" in c.off:
            assert r.minimum["kappa"] > 1.0 - 1e-9, c.name
            assert abs(r.skin) < 1e-9, c.name
        else:
            break
