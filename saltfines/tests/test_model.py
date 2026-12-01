"""Modelo: condicao inicial, conservacao, controle de passo e regressao."""

import json
from pathlib import Path

import numpy as np
import pytest

from saltfines import Model, Params

REFERENCIA = Path(__file__).with_name("reference_v3.json")
REFERENCIA_PADRAO = Path(__file__).with_name("reference_padrao.json")


@pytest.fixture(scope="module")
def modelo_curto():
    """Caso legado pequeno levado a PVI 0.1, reutilizado por varios testes.

    E o caso legado, e nao o padrao, porque e o que `reference_v3.json`
    registra e porque nele a zona seca e os depositos se formam ja em PVI 0.1.
    """
    m = Model(Params.legado(mesh_cells=200))
    m.advance_to_pvi(0.1)
    return m


def test_condicao_inicial_vem_da_tabela():
    m = Model(Params(mesh_cells=40))
    assert np.allclose(m.field("Y"), m.p.omega_0)
    assert np.allclose(m.field("N"), m.p.sigma_ai)
    assert np.allclose(m.field("C"), 0.0)
    assert np.allclose(m.field("phi"), m.p.porosidade)


def test_conservacao_de_sal_e_finos(modelo_curto):
    """Propriedade do sistema discreto, nao aproximacao: precisao de maquina."""
    erros = modelo_curto.balance_errors()
    assert abs(erros["salt_err"]) < 1.0e-10
    assert abs(erros["fines_err"]) < 1.0e-10


def test_defeito_de_agua_mede_a_hipotese_h3(modelo_curto):
    """A agua NAO fecha: o defeito e o volume criado pela dissolucao.

    O teste fixa a ordem de grandeza esperada. Um salto para 1e-1 indicaria que
    a hipotese de velocidade total uniforme deixou de ser aceitavel.
    """
    assert 1.0e-5 < abs(modelo_curto.balance_errors()["water_err"]) < 5.0e-2


def test_saturacoes_permanecem_fisicas(modelo_curto):
    for nome in ("S_g", "S_l"):
        v = modelo_curto.field(nome)
        assert v.min() > -1.0e-12 and v.max() < 1.0 + 1.0e-12
    assert modelo_curto.field("phi").min() > 0.0
    assert modelo_curto.field("kappa").min() > 0.0


def test_inventario_de_finos_nao_excede_o_disponivel(modelo_curto):
    """Nenhum caminho de s_hat libera mais do que sigma_ai."""
    N = modelo_curto.field("N")
    assert N.max() <= modelo_curto.p.sigma_ai + 1.0e-12
    assert N.min() >= -1.0e-12


def test_marcha_fecha_o_alvo_exatamente():
    m = Model(Params(mesh_cells=40))
    alvo = 0.02 / m.p.pvi_scale
    m.advance_to(alvo)
    assert m.t == pytest.approx(alvo, rel=1e-12)
    # o alvo ja atingido nao deve gerar passo degenerado
    passos = m.n_steps
    m.advance_to(alvo)
    assert m.n_steps == passos


def test_controlador_cresce_e_respeita_o_teto():
    m = Model(Params(mesh_cells=40, dt_init=1e-3, dt_max=5e-3))
    for _ in range(20):
        m.step()
    assert m.dt_next <= m.p.dt_max + 1e-15
    assert m.dt_next > m.p.dt_init          # cresceu


def test_escalas_de_comprimento():
    m = Model(Params(mesh_cells=1000))
    limitante = m.limiting_scale()
    assert limitante.limiting
    # no caso base a cristalizacao e a escala mais curta que exige malha
    assert "cristalizacao" in limitante.name
    assert limitante.cells == pytest.approx(
        m.p.u_darcy * m.p.tau_salt / m.p.porosidade / m.p.dx)
    assert m.cells_recommended(5.0) > 0


def test_regressao_contra_a_implementacao_anterior(modelo_curto):
    """Trava os observaveis do caso curto, com tolerancia de 1e-9.

    Nasceu como rede de seguranca do refactor -- reorganizar em pacote nao
    podia mudar a fisica -- e continua servindo para o mesmo fim: nenhuma
    alteracao pode mover estes numeros por acidente.

    A referencia foi REGERADA uma vez, em 02/09/2026, ao adotar a particao
    convexa dos portadores (psi = (1-chi) psi_l + chi psi_g, no lugar da soma)
    e ao pesar o encalhe pela fracao carregada pela salmoura. A mudanca e
    deliberada e afeta so o canal dos finos: com chi_salt = 0 a forma convexa
    devolve psi_l e o encalhe mantem peso 1, de modo que o sal fica inalterado
    (max_Sa variou 0.00%). Os finos ficam mais suspensos (sum_P +14.9%) e
    menos retidos (max_Sf -6.5%), porque com chi_fines = 1 nada os encalha, e
    o dano global cai (k_glob 0.3295 -> 0.3357, skin_k 57.91 -> 53.95).

    Em 16/10/2026 o caso padrao do pacote passou a ser o termodinamicamente
    consistente. A referencia NAO foi regerada: o teste passou a rodar sobre
    `Params.legado()`, que e exatamente o caso que ela registra, e continua
    guardando a implementacao. Uma referencia do caso padrao deve ser
    acrescentada quando ele for rodado pela primeira vez.

    Se este teste falhar de novo, a pergunta certa e se a mudanca era
    intencional -- e nao se a referencia deve ser atualizada.
    """
    _confere(modelo_curto, REFERENCIA)


def _confere(modelo, arquivo):
    ref = json.loads(arquivo.read_text(encoding="utf-8"))
    obs = modelo.observables()
    for chave in ("k_glob", "J", "skin_k", "skin_ap", "RD", "FD", "IP_ratio"):
        assert obs[chave] == pytest.approx(ref[chave], rel=1e-9), chave
    assert modelo.n_steps == ref["n_steps"]
    for nome in ("S_g", "S_l", "A", "Sa", "P", "Sf", "N", "phi", "kappa"):
        campo = modelo.field(nome)
        assert campo.max() == pytest.approx(ref["max_" + nome], rel=1e-9), nome
        assert campo.sum() == pytest.approx(ref["sum_" + nome], rel=1e-9), nome


def test_regressao_do_caso_padrao():
    """Trava o caso padrao no mesmo perfil curto (200 celulas, PVI 0.1).

    Gerada em 20/10/2026 (`make_reference --caso padrao`), na primeira rodada
    do caso termodinamicamente consistente. Em PVI 0.1 a zona seca ainda nao
    existe e nao ha sal (A = Sa = 0): o teste guarda o escoamento, os finos e
    as constantes de equilibrio do caso padrao, e falha se alguma delas mudar
    sem que se queira.
    """
    m = Model(Params(mesh_cells=200))
    m.advance_to_pvi(0.1)
    _confere(m, REFERENCIA_PADRAO)
