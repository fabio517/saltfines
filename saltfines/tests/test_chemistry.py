"""Calibracao hidrogeoquimica: algebra, tabela, auditoria e casos-teste.

Os testes se dividem em tres camadas, e a divisao e proposital. A algebra de
conversao e a tabela versionada rodam sem o PHREEQC e sem o Firedrake, o que
mantem a auditoria utilizavel em qualquer ambiente. So os casos-teste da
calibracao exigem o `phreeqpython`, e eles sao pulados quando ele falta.
"""

import json
import math

import pytest

from saltfines import Params
from saltfines.chemistry import (BrinePath, SoluteVolume,
                                 mass_fraction_from_molality,
                                 molality_from_mass_fraction,
                                 peng_robinson_fugacity_coefficient,
                                 unit_audit, write_calibration)
from saltfines.chemistry import benchmarks as bm
from saltfines.chemistry import phreeqc, units

sem_phreeqc = pytest.mark.skipif(not phreeqc.available(),
                                 reason="phreeqpython nao instalado")


# ---------------------------------------------------------------- algebra
@pytest.mark.parametrize("w", [0.0, 0.01, 0.13, 0.2644, 0.35])
def test_massa_e_molalidade_sao_inversas(w):
    assert mass_fraction_from_molality(
        molality_from_mass_fraction(w)) == pytest.approx(w, rel=1e-12)


def test_volume_da_solucao_e_aditivo_por_construcao():
    """V_solucao == V_solvente + n V_ap e uma IDENTIDADE, nao um ajuste.

    E o que torna a convencao de volume aparente a unica compativel com um
    modelo composicional volumetrico, no qual o volume de fluido precisa ser a
    soma dos volumes dos componentes.
    """
    v = SoluteVolume(molality=6.3179, molar_mass=units.M_NACL,
                     solution_density=1.1935, solvent_volume=1012.0)
    assert (v.solvent_volume + v.molality * v.apparent_molar_volume
            == pytest.approx(v.solution_volume, rel=1e-12))
    assert v.volume_fraction == pytest.approx(
        v.molality * v.apparent_molar_volume / v.solution_volume, rel=1e-12)


def test_fracao_volumetrica_fica_abaixo_da_massica():
    """O sal dissolvido ocupa 22 cm3/mol, bem menos que os 49 cm3/mol que a
    sua massa ocuparia na densidade da solucao. A fracao volumetrica e,
    portanto, sempre a menor das duas."""
    v = SoluteVolume(molality=6.3179, molar_mass=units.M_NACL,
                     solution_density=1.1935, solvent_volume=1012.0)
    assert v.volume_fraction < v.mass_fraction
    assert v.apparent_molar_volume < units.M_NACL / v.solution_density


def test_cristalizar_aumenta_o_volume_solido():
    """22.4 cm3/mol dissolvida contra 27.0 cm3/mol como halita."""
    razao = units.crystal_volume_ratio(22.419)
    assert razao == pytest.approx(units.V_HALITA / 22.419, rel=1e-12)
    assert 1.15 < razao < 1.25


# ------------------------------------------------------------ Peng-Robinson
def test_peng_robinson_tende_ao_gas_ideal_a_baixa_pressao():
    for p in (1.0, 0.1, 0.01):
        assert peng_robinson_fugacity_coefficient(50.0, p) == pytest.approx(
            1.0, abs=2.0e-2 * p)


def test_peng_robinson_bate_com_span_e_wagner():
    for chk in bm.peng_robinson_check():
        assert chk.passed, (f"{chk.temperature_c} C, {chk.pressure_bar} bar: "
                            f"phi = {chk.phi:.4f} fora de {chk.expected_band}")


def test_raiz_da_cubica_e_a_maior_real():
    """A raiz de maior valor e a da fase vapor, que e a que interessa.

    A tolerancia e frouxa por causa do ultimo caso: num zero duplo o
    `numpy.roots`, que diagonaliza a matriz companheira, perde metade dos
    digitos (erro da ordem de sqrt(eps)). Cardano e a forma trigonometrica dao
    o valor exato ali, entao quem define a tolerancia e a referencia.
    """
    numpy = pytest.importorskip("numpy")
    casos = [
        (1.0, -6.0, 11.0, -6.0),        # raizes 1, 2, 3
        (1.0, -1.0, 0.0, -2.0),         # uma real
        (2.0, 3.0, -11.0, -6.0),        # coeficiente lider != 1
        (1.0, 0.0, -3.0, 2.0),          # raiz dupla em 1, simples -2
        # Os casos abaixo sao os que pegam o defeito do discriminante: neles a
        # soma (q/2)^2 + (p/3)^3 nao cai exatamente em zero e uma comparacao
        # exata contra zero mandaria o caso ao ramo de raiz unica, devolvendo a
        # raiz SIMPLES em vez da DUPLA, que e a maior.
        (1.0, -1.0, -1.0, 1.0),         # (x-1)^2 (x+1): maior = 1, simples = -1
        (1.0, -0.7, 0.05, 0.075),       # raizes 0.5, 0.5, -0.3
        (2.0, -4.0, 2.34, -0.324),      # raizes 0.9, 0.9, 0.2
        (1.0, 4.0, 0.0, 0.0),           # raiz dupla em 0, simples -4
        # tres raizes DISTINTAS quase coincidentes: a falha nao exige
        # degenerescencia exata, o cancelamento estraga disc ate ~sqrt(eps)
        (1.0, -4.50000001, 6.000000025, -2.00000001),
    ]
    for coef in casos:
        reais = [r.real for r in numpy.roots(coef) if abs(r.imag) < 1e-6]
        assert units._largest_real_root(*coef) == pytest.approx(
            max(reais), abs=1e-6), f"cubica {coef}"


# ------------------------------------------------------------------ tabela
@pytest.fixture(scope="module")
def tabela():
    return BrinePath.load()


def test_tabela_de_referencia_e_coerente(tabela):
    ms = [p.molality for p in tabela.points]
    assert ms == sorted(ms)
    for chave in ("mass_fraction", "volume_fraction", "density"):
        vals = [getattr(p, chave) for p in tabela.points]
        assert vals == sorted(vals), f"{chave} nao e monotono"
    # o CO2 cai monotonamente com a salinidade: e o salting-out
    co2 = [p.co2_molality for p in tabela.points]
    assert co2 == sorted(co2, reverse=True)
    assert tabela.saturation.si_halite == pytest.approx(0.0, abs=1e-4)


def test_tabela_traz_a_propria_proveniencia(tabela):
    for chave in ("database", "iphreeqc", "gerado_em", "log10_p_co2_bar"):
        assert chave in tabela.provenance, f"proveniencia sem {chave}"
    assert tabela.provenance["database"] == tabela.conditions.database


def test_consulta_por_fracao_massica_e_volumetrica(tabela):
    p = tabela.at_mass_fraction(0.13)
    assert p.molality == pytest.approx(molality_from_mass_fraction(0.13),
                                       rel=1e-6)
    q = tabela.at_volume_fraction(p.volume_fraction)
    assert q.molality == pytest.approx(p.molality, rel=1e-5)


def test_atividade_da_agua_cai_com_a_evaporacao(tabela):
    """De ~0.91 no aquifero para ~0.75 na saturacao. E o que faria a
    evaporacao se autolimitar, caso `c_w` deixasse de ser constante."""
    a0 = tabela.at_mass_fraction(0.13).water_activity
    assert 0.88 < a0 < 0.93
    assert 0.72 < tabela.saturation.water_activity < 0.78
    assert tabela.saturation.water_activity < a0


# --------------------------------------------------------------- auditoria
@pytest.fixture(scope="module")
def auditoria(tabela):
    """A auditoria e das constantes do caso legado (ver `chemistry/audit.py`)."""
    return unit_audit(Params.legado(), tabela)


def test_c_s_reproduz_a_base_massica_com_evidencia_independente():
    """`c_s` e o UNICO do quarteto com evidencia independente: e uma
    solubilidade, e o PHREEQC a calcula sem saber o que o modelo declarou.
    O artigo anota o valor como 26 wt% (main.tex:457)."""
    a = unit_audit()
    f = a.by_name("c_s")
    assert f.evidence == "independente"
    assert f.inferred_basis == "massica"
    assert f.mass_basis == pytest.approx(0.2697, abs=5e-4)
    assert not f.consistent          # o alvo do modelo e volume, nao massa


def test_omega_0_nao_carrega_evidencia_e_esta_marcado_como_tal():
    """A armadilha que este teste prende.

    O valor fisico de `omega_0` so pode ser obtido LENDO o declarado como
    fracao massica. Comparar um com o outro seria circular: daria razao 1.0000
    para qualquer valor. O campo tem de sair marcado como derivado, e a base
    inferida como indeterminada, para que o relatorio nao apresente uma
    tautologia como achado.
    """
    a = unit_audit()
    f = a.by_name("omega_0")
    assert f.evidence == "derivada"
    assert f.inferred_basis == "indeterminada"
    assert math.isnan(f.mass_basis)

    # e a razao contra a base massica seria 1.0 para qualquer entrada
    for w in (0.02, 0.05, 0.13, 0.20):
        g = unit_audit(Params.legado(omega_0=w)).by_name("omega_0")
        assert math.isnan(g.mass_basis)


def test_a_validacao_de_params_nao_pega_a_troca_de_base():
    """omega_0 <= c_s sobrevive a troca de base, por ser uma razao. E por isso
    que a inconsistencia passou pela validacao que falha cedo."""
    p = Params.legado()
    assert p.omega_0 <= p.c_s
    Params(omega_0=0.13, c_s=0.26)       # nao levanta


def test_o_fator_usa_o_volume_molar_DO_PONTO_INICIAL():
    """O erro que este teste prende: usar o volume molar aparente da SATURACAO
    (22.42 cm3/mol) para converter o ponto do AQUIFERO (21.14) infla o fator de
    1.996 para 2.117, seis por cento."""
    a = unit_audit()
    inicial = a.initial_point
    assert a.salt_inventory_factor == pytest.approx(
        a.by_name("omega_0").declared / inicial.crystal_fraction, rel=1e-12)
    assert a.crystal_volume_ratio == pytest.approx(
        inicial.crystal_volume_ratio, rel=1e-12)
    assert a.salt_inventory_factor == pytest.approx(1.996, abs=0.02)
    # o valor errado, com o V_ap da saturacao, ficaria acima de 2.1
    errado = (a.by_name("omega_0").declared
              / (inicial.volume_fraction
                 * a.saturation_point.crystal_volume_ratio))
    assert errado > 2.1 > a.salt_inventory_factor


def test_as_duas_convencoes_de_volume_estao_ambas_disponiveis():
    """O modelo usa Y nos dois sentidos, entao a auditoria precisa dos dois
    numeros. A convencao de cristal e sempre a maior."""
    a = unit_audit()
    for nome in ("c_s", "omega_0"):
        f = a.by_name(nome)
        assert f.crystal_basis > f.volume_basis > 0.0
        assert f.target == "crystal"
        assert f.corrected == f.crystal_basis
    # sob a convencao de cristal o aquifero NAO esta supersaturado, o que
    # derruba um argumento que uma versao anterior desta auditoria usava
    assert (a.by_name("omega_0").declared
            < a.by_name("c_s").crystal_basis)


def test_c_w_fica_marcado_como_externo():
    """O PHREEQC nao modela a fase nao aquosa. Fabricar um numero aqui seria
    pior do que declarar a origem."""
    a = unit_audit()
    f = a.by_name("c_w")
    assert f.source == "literatura" and f.evidence == "externa"
    assert math.isnan(f.volume_basis)
    assert f.name not in a.corrections()


def test_c_g_nao_reproduz_base_alguma():
    """`c_g` e `c_w` sao valores agregados, nao medidas. Tratar o quarteto como
    um unico erro de unidade seria errado: so `c_s` tem origem massica."""
    a = unit_audit()
    assert a.by_name("c_g").inferred_basis == "nenhuma"
    assert a.by_name("c_g").ratio_target > 3.0


def test_salmoura_inicial_acima_da_saturacao_e_recusada(tabela):
    """Sem a guarda, corrected_params() geraria omega_0 > c_s e falharia na
    validacao de Params com uma mensagem que nao apontaria a causa."""
    with pytest.raises(ValueError, match="acima da saturacao"):
        unit_audit(Params.legado(), tabela, assumed_mass_fraction=0.30)


def test_params_corrigido_e_valido(auditoria):
    """As correcoes adotam a convencao de CRISTAL, porque o deposito solido e o
    que fecha o poro. A de volume aparente acertaria o balanco de agua e
    subestimaria o deposito em 28%."""
    corrigido = auditoria.corrected_params()
    assert corrigido.omega_0 <= corrigido.c_s
    assert corrigido.c_s == pytest.approx(
        auditoria.saturation_point.crystal_fraction, rel=1e-12)
    assert corrigido.omega_0 == pytest.approx(
        auditoria.initial_point.crystal_fraction, rel=1e-12)
    # o que nao foi auditado precisa ficar intacto
    base = Params.legado()
    for campo in ("porosidade", "beta_a", "tau_salt", "sigma_ai", "c_w"):
        assert getattr(corrigido, campo) == getattr(base, campo)


def test_o_caso_padrao_passa_na_auditoria(tabela):
    """O caso padrao ja esta nas bases de volume que o modelo exige.

    `omega_0` e `c_g` reproduzem a tabela versionada do proprio pacote, e o
    fator sobre o sal depositado vale 1. `c_s` fica 3 % abaixo do valor da
    tabela, que e o da salmoura SEM CO2: o caso padrao usa a solubilidade na
    salmoura saturada em CO2, de proposito (docstring de `Params`). O
    `omega_0` do padrao ja e volume de cristal, entao a salinidade massica do
    aquifero (13 %) tem de ser dada.
    """
    a = unit_audit(Params(), tabela, assumed_mass_fraction=0.13)
    assert a.salt_inventory_factor == pytest.approx(1.0, abs=1e-3)
    assert a.by_name("omega_0").ratio_target == pytest.approx(1.0, abs=1e-3)
    assert a.by_name("c_g").ratio_target == pytest.approx(1.0, abs=1e-3)
    assert 0.96 < a.by_name("c_s").ratio_target < 0.98
    assert not a.inconsistent


def test_calibracao_volta_por_from_json(auditoria, tmp_path):
    """Fecha o ciclo com o gancho que `Params.from_json` ja oferecia."""
    arq = tmp_path / "calib.json"
    write_calibration(auditoria, arq)
    dados = json.loads(arq.read_text(encoding="utf-8"))
    assert "_proveniencia" in dados               # de onde vieram os numeros

    p = Params.from_json(arq)
    for nome, valor in auditoria.corrections().items():
        assert getattr(p, nome) == pytest.approx(valor, rel=1e-12)
    assert p.porosidade == Params.porosidade      # o resto veio do caso base


# --------------------------------------------- casos-teste (exigem PHREEQC)
@sem_phreeqc
def test_convencao_de_fugacidade():
    """O PHREEQC 3 aplica Peng-Robinson internamente: o alvo de
    EQUILIBRIUM_PHASES e a PRESSAO parcial. Informar a fugacidade ja corrigida
    conta a correcao duas vezes, e foi o erro da primeira versao do backend."""
    chk = bm.fugacity_convention()
    assert chk.passed, (f"eq_phases {chk.equilibrium_phases} != "
                        f"gas_phase {chk.gas_phase}")
    assert chk.ideal_gas_error > 0.7      # gas ideal erraria por mais de 70%


@sem_phreeqc
def test_pitzer_diverge_de_debye_huckel_na_salmoura():
    """O aviso de Allen et al. (2005), reproduzido nas nossas condicoes: as
    bases concordam onde a escolha nao importa e divergem onde importa."""
    comp = bm.database_comparison()
    assert comp.agrees_in_fresh_water
    assert comp.diverges_in_brine
    assert max(comp.ph_difference()) > 0.3     # meia unidade de pH


@sem_phreeqc
def test_solubilidades_contra_referencia_experimental():
    assert bm.co2_solubility_check().passed
    assert bm.halite_solubility_check().passed


@sem_phreeqc
def test_setschenow_tem_a_ordem_de_grandeza_certa():
    ks = bm.salting_out_setschenow(bm.database_comparison())
    assert all(0.05 < k < 0.20 for k in ks[1:])


@sem_phreeqc
@pytest.mark.slow
def test_regenerar_a_tabela_reproduz_a_versionada(tabela):
    """A proveniencia so vale se for reproduzivel."""
    nova = phreeqc.build_path(tabela.conditions)
    assert len(nova.points) == len(tabela.points)
    assert nova.saturation.molality == pytest.approx(
        tabela.saturation.molality, rel=1e-6)
    for a, b in zip(nova.points, tabela.points):
        assert a.volume_fraction == pytest.approx(b.volume_fraction, abs=1e-9)
        assert a.co2_molality == pytest.approx(b.co2_molality, rel=1e-9)
