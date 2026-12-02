"""Hydrogeochemical calibration: algebra, table, audit and test cases.

The tests are split into three layers, and the split is deliberate. The
conversion algebra and the versioned table run without PHREEQC and without
Firedrake, which keeps the audit usable in any environment. Only the
calibration test cases require `phreeqpython`, and they are skipped when it is
missing.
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
                                 reason="phreeqpython not installed")


# ---------------------------------------------------------------- algebra
@pytest.mark.parametrize("w", [0.0, 0.01, 0.13, 0.2644, 0.35])
def test_massa_e_molalidade_sao_inversas(w):
    assert mass_fraction_from_molality(
        molality_from_mass_fraction(w)) == pytest.approx(w, rel=1e-12)


def test_volume_da_solucao_e_aditivo_por_construcao():
    """V_solution == V_solvent + n V_ap is an IDENTITY, not a fit.

    It is what makes the apparent-volume convention the only one compatible
    with a volumetric compositional model, in which the fluid volume must be
    the sum of the component volumes.
    """
    v = SoluteVolume(molality=6.3179, molar_mass=units.M_NACL,
                     solution_density=1.1935, solvent_volume=1012.0)
    assert (v.solvent_volume + v.molality * v.apparent_molar_volume
            == pytest.approx(v.solution_volume, rel=1e-12))
    assert v.volume_fraction == pytest.approx(
        v.molality * v.apparent_molar_volume / v.solution_volume, rel=1e-12)


def test_fracao_volumetrica_fica_abaixo_da_massica():
    """Dissolved salt occupies 22 cm3/mol, much less than the 49 cm3/mol its
    mass would occupy at the solution density. The volume fraction is
    therefore always the smaller of the two."""
    v = SoluteVolume(molality=6.3179, molar_mass=units.M_NACL,
                     solution_density=1.1935, solvent_volume=1012.0)
    assert v.volume_fraction < v.mass_fraction
    assert v.apparent_molar_volume < units.M_NACL / v.solution_density


def test_cristalizar_aumenta_o_volume_solido():
    """22.4 cm3/mol dissolved against 27.0 cm3/mol as halite."""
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
                            f"phi = {chk.phi:.4f} outside {chk.expected_band}")


def test_raiz_da_cubica_e_a_maior_real():
    """The largest root is that of the vapour phase, which is the one of interest.

    The tolerance is loose because of the last case: at a double zero
    `numpy.roots`, which diagonalizes the companion matrix, loses half of the
    digits (error of order sqrt(eps)). Cardano and the trigonometric form give
    the exact value there, so it is the reference that sets the tolerance.
    """
    numpy = pytest.importorskip("numpy")
    casos = [
        (1.0, -6.0, 11.0, -6.0),        # roots 1, 2, 3
        (1.0, -1.0, 0.0, -2.0),         # one real
        (2.0, 3.0, -11.0, -6.0),        # leading coefficient != 1
        (1.0, 0.0, -3.0, 2.0),          # double root at 1, simple -2
        # The cases below are the ones that catch the discriminant defect: in
        # them the sum (q/2)^2 + (p/3)^3 does not fall exactly on zero and an
        # exact comparison against zero would send the case to the single-root
        # branch, returning the SIMPLE root instead of the DOUBLE one, which
        # is the largest.
        (1.0, -1.0, -1.0, 1.0),         # (x-1)^2 (x+1): largest = 1, simple = -1
        (1.0, -0.7, 0.05, 0.075),       # roots 0.5, 0.5, -0.3
        (2.0, -4.0, 2.34, -0.324),      # roots 0.9, 0.9, 0.2
        (1.0, 4.0, 0.0, 0.0),           # double root at 0, simple -4
        # three DISTINCT nearly coincident roots: the failure does not require
        # exact degeneracy, cancellation spoils disc up to ~sqrt(eps)
        (1.0, -4.50000001, 6.000000025, -2.00000001),
    ]
    for coef in casos:
        reais = [r.real for r in numpy.roots(coef) if abs(r.imag) < 1e-6]
        assert units._largest_real_root(*coef) == pytest.approx(
            max(reais), abs=1e-6), f"cubic {coef}"


# ------------------------------------------------------------------- table
@pytest.fixture(scope="module")
def tabela():
    return BrinePath.load()


def test_tabela_de_referencia_e_coerente(tabela):
    ms = [p.molality for p in tabela.points]
    assert ms == sorted(ms)
    for chave in ("mass_fraction", "volume_fraction", "density"):
        vals = [getattr(p, chave) for p in tabela.points]
        assert vals == sorted(vals), f"{chave} is not monotonic"
    # CO2 decreases monotonically with salinity: that is salting-out
    co2 = [p.co2_molality for p in tabela.points]
    assert co2 == sorted(co2, reverse=True)
    assert tabela.saturation.si_halite == pytest.approx(0.0, abs=1e-4)


def test_tabela_traz_a_propria_proveniencia(tabela):
    for chave in ("database", "iphreeqc", "gerado_em", "log10_p_co2_bar"):
        assert chave in tabela.provenance, f"provenance without {chave}"
    assert tabela.provenance["database"] == tabela.conditions.database


def test_consulta_por_fracao_massica_e_volumetrica(tabela):
    p = tabela.at_mass_fraction(0.13)
    assert p.molality == pytest.approx(molality_from_mass_fraction(0.13),
                                       rel=1e-6)
    q = tabela.at_volume_fraction(p.volume_fraction)
    assert q.molality == pytest.approx(p.molality, rel=1e-5)


def test_atividade_da_agua_cai_com_a_evaporacao(tabela):
    """From ~0.91 in the aquifer to ~0.75 at saturation. It is what would make
    evaporation self-limiting, if `c_w` were no longer constant."""
    a0 = tabela.at_mass_fraction(0.13).water_activity
    assert 0.88 < a0 < 0.93
    assert 0.72 < tabela.saturation.water_activity < 0.78
    assert tabela.saturation.water_activity < a0


# ------------------------------------------------------------------- audit
@pytest.fixture(scope="module")
def auditoria(tabela):
    """The audit is of the legacy-case constants (see `chemistry/audit.py`)."""
    return unit_audit(Params.legado(), tabela)


def test_c_s_reproduz_a_base_massica_com_evidencia_independente():
    """`c_s` is the ONLY one of the quartet with independent evidence: it is a
    solubility, and PHREEQC computes it without knowing what the model
    declared. The paper states the value as 26 wt% (main.tex:457)."""
    a = unit_audit()
    f = a.by_name("c_s")
    assert f.evidence == "independente"
    assert f.inferred_basis == "massica"
    assert f.mass_basis == pytest.approx(0.2697, abs=5e-4)
    assert not f.consistent          # the model's target is volume, not mass


def test_omega_0_nao_carrega_evidencia_e_esta_marcado_como_tal():
    """The trap this test catches.

    The physical value of `omega_0` can only be obtained by READING the
    declared one as a mass fraction. Comparing one with the other would be
    circular: it would give a ratio of 1.0000 for any value. The field must
    come out marked as derived, and the inferred basis as undetermined, so
    that the report does not present a tautology as a finding.
    """
    a = unit_audit()
    f = a.by_name("omega_0")
    assert f.evidence == "derivada"
    assert f.inferred_basis == "indeterminada"
    assert math.isnan(f.mass_basis)

    # and the ratio against the mass basis would be 1.0 for any input
    for w in (0.02, 0.05, 0.13, 0.20):
        g = unit_audit(Params.legado(omega_0=w)).by_name("omega_0")
        assert math.isnan(g.mass_basis)


def test_a_validacao_de_params_nao_pega_a_troca_de_base():
    """omega_0 <= c_s survives the change of basis, since it is a ratio. That
    is why the inconsistency got past the fail-early validation."""
    p = Params.legado()
    assert p.omega_0 <= p.c_s
    Params(omega_0=0.13, c_s=0.26)       # does not raise


def test_o_fator_usa_o_volume_molar_DO_PONTO_INICIAL():
    """The error this test catches: using the apparent molar volume at
    SATURATION (22.42 cm3/mol) to convert the AQUIFER point (21.14) inflates
    the factor from 1.996 to 2.117, six percent."""
    a = unit_audit()
    inicial = a.initial_point
    assert a.salt_inventory_factor == pytest.approx(
        a.by_name("omega_0").declared / inicial.crystal_fraction, rel=1e-12)
    assert a.crystal_volume_ratio == pytest.approx(
        inicial.crystal_volume_ratio, rel=1e-12)
    assert a.salt_inventory_factor == pytest.approx(1.996, abs=0.02)
    # the wrong value, with the saturation V_ap, would be above 2.1
    errado = (a.by_name("omega_0").declared
              / (inicial.volume_fraction
                 * a.saturation_point.crystal_volume_ratio))
    assert errado > 2.1 > a.salt_inventory_factor


def test_as_duas_convencoes_de_volume_estao_ambas_disponiveis():
    """The model uses Y in both senses, so the audit needs both numbers. The
    crystal convention is always the larger one."""
    a = unit_audit()
    for nome in ("c_s", "omega_0"):
        f = a.by_name(nome)
        assert f.crystal_basis > f.volume_basis > 0.0
        assert f.target == "crystal"
        assert f.corrected == f.crystal_basis
    # under the crystal convention the aquifer is NOT supersaturated, which
    # overturns an argument that an earlier version of this audit used
    assert (a.by_name("omega_0").declared
            < a.by_name("c_s").crystal_basis)


def test_c_w_fica_marcado_como_externo():
    """PHREEQC does not model the non-aqueous phase. Fabricating a number here
    would be worse than declaring the origin."""
    a = unit_audit()
    f = a.by_name("c_w")
    assert f.source == "literatura" and f.evidence == "externa"
    assert math.isnan(f.volume_basis)
    assert f.name not in a.corrections()


def test_c_g_nao_reproduz_base_alguma():
    """`c_g` and `c_w` are lumped values, not measurements. Treating the
    quartet as a single unit error would be wrong: only `c_s` has a mass-basis
    origin."""
    a = unit_audit()
    assert a.by_name("c_g").inferred_basis == "nenhuma"
    assert a.by_name("c_g").ratio_target > 3.0


def test_salmoura_inicial_acima_da_saturacao_e_recusada(tabela):
    """Without the guard, corrected_params() would produce omega_0 > c_s and
    fail in the Params validation with a message that would not point to the
    cause."""
    with pytest.raises(ValueError, match="above saturation"):
        unit_audit(Params.legado(), tabela, assumed_mass_fraction=0.30)


def test_params_corrigido_e_valido(auditoria):
    """The corrections adopt the CRYSTAL convention, because the solid deposit
    is what closes the pore. The apparent-volume one would get the water
    balance right and underestimate the deposit by 28%."""
    corrigido = auditoria.corrected_params()
    assert corrigido.omega_0 <= corrigido.c_s
    assert corrigido.c_s == pytest.approx(
        auditoria.saturation_point.crystal_fraction, rel=1e-12)
    assert corrigido.omega_0 == pytest.approx(
        auditoria.initial_point.crystal_fraction, rel=1e-12)
    # what was not audited must stay intact
    base = Params.legado()
    for campo in ("porosidade", "beta_a", "tau_salt", "sigma_ai", "c_w"):
        assert getattr(corrigido, campo) == getattr(base, campo)


def test_o_caso_padrao_passa_na_auditoria(tabela):
    """The default case is already in the volume bases the model requires.

    `omega_0` and `c_g` reproduce the package's own versioned table, and the
    factor on the deposited salt equals 1. `c_s` is 3 % below the table
    value, which is that of the brine WITHOUT CO2: the default case uses the
    solubility in the CO2-saturated brine, on purpose (docstring of
    `Params`). The default `omega_0` is already crystal volume, so the
    aquifer mass salinity (13 %) has to be given.
    """
    a = unit_audit(Params(), tabela, assumed_mass_fraction=0.13)
    assert a.salt_inventory_factor == pytest.approx(1.0, abs=1e-3)
    assert a.by_name("omega_0").ratio_target == pytest.approx(1.0, abs=1e-3)
    assert a.by_name("c_g").ratio_target == pytest.approx(1.0, abs=1e-3)
    assert 0.96 < a.by_name("c_s").ratio_target < 0.98
    assert not a.inconsistent


def test_calibracao_volta_por_from_json(auditoria, tmp_path):
    """Closes the loop with the hook that `Params.from_json` already offered."""
    arq = tmp_path / "calib.json"
    write_calibration(auditoria, arq)
    dados = json.loads(arq.read_text(encoding="utf-8"))
    assert "_proveniencia" in dados               # where the numbers came from

    p = Params.from_json(arq)
    for nome, valor in auditoria.corrections().items():
        assert getattr(p, nome) == pytest.approx(valor, rel=1e-12)
    assert p.porosidade == Params.porosidade      # the rest came from the base case


# ------------------------------------------ test cases (require PHREEQC)
@sem_phreeqc
def test_convencao_de_fugacidade():
    """PHREEQC 3 applies Peng-Robinson internally: the target of
    EQUILIBRIUM_PHASES is the partial PRESSURE. Supplying the already corrected
    fugacity counts the correction twice, and was the error of the first
    version of the backend."""
    chk = bm.fugacity_convention()
    assert chk.passed, (f"eq_phases {chk.equilibrium_phases} != "
                        f"gas_phase {chk.gas_phase}")
    assert chk.ideal_gas_error > 0.7      # an ideal gas would be off by more than 70%


@sem_phreeqc
def test_pitzer_diverge_de_debye_huckel_na_salmoura():
    """The warning of Allen et al. (2005), reproduced at our conditions: the
    databases agree where the choice does not matter and diverge where it
    does."""
    comp = bm.database_comparison()
    assert comp.agrees_in_fresh_water
    assert comp.diverges_in_brine
    assert max(comp.ph_difference()) > 0.3     # half a pH unit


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
    """Provenance is only worth something if it is reproducible."""
    nova = phreeqc.build_path(tabela.conditions)
    assert len(nova.points) == len(tabela.points)
    assert nova.saturation.molality == pytest.approx(
        tabela.saturation.molality, rel=1e-6)
    for a, b in zip(nova.points, tabela.points):
        assert a.volume_fraction == pytest.approx(b.volume_fraction, abs=1e-9)
        assert a.co2_molality == pytest.approx(b.co2_molality, rel=1e-9)
