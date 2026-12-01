"""Casos-teste da calibracao quimica.

Nordstrom e Campbell (2014), secao 7.2.8.9, sustentam que casos-teste deveriam
ser pratica padrao ao usar codigos geoquimicos, e listam as tres coisas que
costumam explicar as divergencias entre eles: a base de dados, a forma dos
coeficientes de atividade e as hipoteses sobre as fases. Os casos abaixo medem
exatamente essas tres.

Como em `verification.py`, cada funcao devolve DADOS. O criterio de aprovacao
mora na propria estrutura devolvida, para que o relatorio de linha de comando,
a assercao de `pytest` e a tabela da dissertacao usem o mesmo numero.
"""

import math
from dataclasses import dataclass
from typing import Optional, Sequence, Tuple

from .brine import Conditions
from .units import peng_robinson_fugacity_coefficient

# Molalidades de NaCl que percorrem o caminho: doce, aquifero, saturada.
CAMINHO = (0.0, 2.5568, 6.3179)

# Solubilidade do CO2 em agua pura a 50 C e 150 bar. Faixa de sanidade, larga
# de proposito, a partir da compilacao de Duan e Sun (2003). Serve para
# prender um erro de convencao (gas ideal, ou fugacidade contada duas vezes),
# nao para aferir a base de dados.
CO2_AGUA_PURA_50C_150BAR = (1.15, 1.35)

# Solubilidade da halita em agua pura a 25 C e 1 bar, experimental.
HALITA_25C = 6.15


@dataclass(frozen=True)
class FugacityConvention:
    """EQUILIBRIUM_PHASES com log10(P) reproduz um GAS_PHASE a pressao fixa?

    O PHREEQC 3 aplica Peng-Robinson internamente. Informar a fugacidade ja
    corrigida conta a correcao duas vezes e subestima a solubilidade em cerca
    de 40% a 150 bar. Este caso existe porque foi o erro cometido na primeira
    versao de `phreeqc.py`.
    """

    conditions: Conditions
    molalities: Tuple[float, ...]
    equilibrium_phases: Tuple[float, ...]
    gas_phase: Tuple[float, ...]
    fugacity_coefficient: float

    @property
    def max_relative_difference(self) -> float:
        return max(abs(a - b) / b for a, b in
                   zip(self.equilibrium_phases, self.gas_phase) if b > 0.0)

    @property
    def ideal_gas_error(self) -> float:
        """Erro que se cometeria tratando o CO2 como gas ideal."""
        return 1.0 / self.fugacity_coefficient - 1.0

    @property
    def passed(self) -> bool:
        return self.max_relative_difference < 1.0e-4


def fugacity_convention(conditions: Optional[Conditions] = None,
                        molalities: Sequence[float] = CAMINHO
                        ) -> FugacityConvention:
    from . import phreeqc

    c = conditions or Conditions()
    return FugacityConvention(
        conditions=c, molalities=tuple(molalities),
        equilibrium_phases=phreeqc.co2_solubility(c, molalities, False),
        gas_phase=phreeqc.co2_solubility(c, molalities, True),
        fugacity_coefficient=peng_robinson_fugacity_coefficient(
            c.temperature_c, c.pressure_bar),
    )


@dataclass(frozen=True)
class DatabaseComparison:
    """A divergencia entre Debye-Huckel estendida e Pitzer, medida.

    Reproduz, nas nossas proprias condicoes, o resultado que Allen et al.
    (2005) obtiveram a 308 K e 30 MPa e que a secao 7.2.8.9 cita: codigos ou
    bases diferentes dao solubilidades de CO2 consideravelmente diferentes.

    A leitura importante e que a divergencia CRESCE com a forca ionica. As
    duas bases concordam em agua doce, onde a escolha nao importa, e divergem
    na salmoura saturada, que e onde o nosso problema acontece.
    """

    conditions: Conditions
    molalities: Tuple[float, ...]
    pitzer_co2: Tuple[float, ...]
    davies_co2: Tuple[float, ...]
    pitzer_ph: Tuple[float, ...]
    davies_ph: Tuple[float, ...]

    def relative_difference(self) -> Tuple[float, ...]:
        return tuple(abs(a - b) / a for a, b in
                     zip(self.pitzer_co2, self.davies_co2))

    def ph_difference(self) -> Tuple[float, ...]:
        return tuple(abs(a - b) for a, b in zip(self.pitzer_ph, self.davies_ph))

    @property
    def agrees_in_fresh_water(self) -> bool:
        return self.relative_difference()[0] < 0.02

    @property
    def diverges_in_brine(self) -> bool:
        return self.relative_difference()[-1] > 0.20


def database_comparison(conditions: Optional[Conditions] = None,
                        molalities: Sequence[float] = CAMINHO
                        ) -> DatabaseComparison:
    from . import phreeqc

    c = conditions or Conditions()
    grade = tuple(molalities)
    pitzer = phreeqc._run(c.__class__(c.temperature_c, c.pressure_bar,
                                      "pitzer.dat"), grade)
    davies = phreeqc._run(c.__class__(c.temperature_c, c.pressure_bar,
                                      "phreeqc.dat"), grade)
    return DatabaseComparison(
        conditions=c, molalities=grade,
        pitzer_co2=tuple(r["co2"]["c_tot"] for r in pitzer),
        davies_co2=tuple(r["co2"]["c_tot"] for r in davies),
        pitzer_ph=tuple(r["co2"]["ph"] for r in pitzer),
        davies_ph=tuple(r["co2"]["ph"] for r in davies),
    )


@dataclass(frozen=True)
class SolubilityCheck:
    """Um valor calculado contra uma faixa de referencia."""

    name: str
    computed: float
    reference: float
    band: Tuple[float, float]
    source: str

    @property
    def relative_error(self) -> float:
        return (self.computed - self.reference) / self.reference

    @property
    def passed(self) -> bool:
        return self.band[0] <= self.computed <= self.band[1]


def co2_solubility_check(conditions: Optional[Conditions] = None
                         ) -> SolubilityCheck:
    """Solubilidade do CO2 em agua pura contra a faixa experimental."""
    from . import phreeqc

    c = conditions or Conditions()
    (valor,) = phreeqc.co2_solubility(c, (0.0,))
    referencia = 0.5 * sum(CO2_AGUA_PURA_50C_150BAR)
    return SolubilityCheck(
        name="CO2 em agua pura, 50 C e 150 bar",
        computed=valor, reference=referencia,
        band=CO2_AGUA_PURA_50C_150BAR,
        source="faixa compilada por Duan e Sun (2003)")


def halite_solubility_check(database: str = "pitzer.dat") -> SolubilityCheck:
    """Solubilidade da halita a 25 C e 1 bar contra o valor experimental.

    E o numero que sustenta `c_s`, e o mineral que a Figura 4 de Nordstrom e
    Campbell classifica como reativo e de estequiometria simples, isto e,
    aquele para o qual o equilibrio e esperado.
    """
    from . import phreeqc

    c = Conditions(temperature_c=25.0, pressure_bar=1.0, database=database)
    ponto = phreeqc._saturation_point(
        c, phreeqc.build_path(c, molalities=tuple(
            round(0.5 * i, 3) for i in range(15))).points)
    return SolubilityCheck(
        name=f"halita a 25 C ({database})",
        computed=ponto.molality, reference=HALITA_25C,
        band=(HALITA_25C * 0.98, HALITA_25C * 1.02),
        source="solubilidade experimental do NaCl, 26.45% em massa")


@dataclass(frozen=True)
class PengRobinsonCheck:
    """A nossa implementacao de Peng-Robinson contra a interna do PHREEQC.

    A comparacao e indireta: se as duas coincidissem exatamente, a razao entre
    a solubilidade obtida com alvo em log10(P) e a obtida com alvo em log10(f)
    seria a razao das proprias fugacidades. O que se verifica aqui e a ordem de
    grandeza do coeficiente, o suficiente para pegar uma constante critica
    trocada ou uma raiz errada da cubica.
    """

    temperature_c: float
    pressure_bar: float
    phi: float
    expected_band: Tuple[float, float]

    @property
    def passed(self) -> bool:
        return self.expected_band[0] <= self.phi <= self.expected_band[1]


def peng_robinson_check() -> Tuple[PengRobinsonCheck, ...]:
    """Coeficiente de fugacidade do CO2 puro em pontos conhecidos.

    As faixas vem da equacao de estado de Span e Wagner (1996), que e a
    referencia para o CO2. Peng-Robinson erra a densidade em alguns por cento
    mas acerta o coeficiente de fugacidade dentro destas faixas.
    """
    pontos = ((25.0, 60.0, (0.60, 0.80)),
              (35.0, 100.0, (0.45, 0.65)),
              (50.0, 150.0, (0.40, 0.58)),
              (100.0, 300.0, (0.45, 0.62)))
    return tuple(
        PengRobinsonCheck(
            temperature_c=t, pressure_bar=p,
            phi=peng_robinson_fugacity_coefficient(t, p), expected_band=faixa)
        for t, p, faixa in pontos)


def salting_out_setschenow(comparison: DatabaseComparison) -> Tuple[float, ...]:
    """Constante de Setschenow implicita, log10(m_0/m) / I.

    Deve ficar em torno de 0.1 por molal para o par CO2-NaCl. Um valor fora
    dessa ordem indicaria que o salting-out nao esta sendo capturado.
    """
    doce = comparison.pitzer_co2[0]
    return tuple(math.log10(doce / m) / i if i > 0.0 and m > 0.0 else float("nan")
                 for i, m in zip(comparison.molalities, comparison.pitzer_co2))
