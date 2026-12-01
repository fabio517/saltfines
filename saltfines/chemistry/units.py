"""Conversao entre as bases massica, molal e volumetrica.

O modelo de transporte trabalha em fracoes VOLUMETRICAS. A quimica de solucao
trabalha em molalidade, e a literatura de salmoura reporta fracao MASSICA. As
tres coincidem no limite diluido e divergem por mais de um fator de dois na
salmoura saturada, que e exatamente onde o nosso problema acontece.

Este modulo isola essa algebra por dois motivos. Ele fica testavel sem o
PHREEQC, e a CONVENCAO de volume fica declarada num unico lugar.

A convencao de volume
---------------------
Ha duas maneiras de atribuir um volume a um soluto dissolvido. A primeira usa o
volume do cristal, M/rho_cristal. A segunda usa o volume APARENTE, definido por

    V_ap = (V_solucao - V_solvente_puro) / n_soluto,

que satisfaz  V_solucao = V_solvente + n V_ap  por construcao. A segunda e a
unica compativel com um modelo composicional volumetrico, no qual o volume de
fluido precisa ser a soma dos volumes dos componentes. Usamos essa.

A diferenca entre as duas nao e um detalhe de contabilidade: e justamente o que
o modelo precisa saber ao cristalizar. Uma mole de NaCl ocupa cerca de 22 cm3
dissolvida e 27 cm3 como halita, de modo que precipitar AUMENTA o volume solido
em cerca de 20%. Um modelo que move volume 1:1 do dissolvido para o cristal
perde esse fator.
"""

import cmath
import math
from dataclasses import dataclass
from typing import Tuple

# ---- massas molares (g/mol) e densidades (g/cm3) --------------------------
M_NACL = 58.4428
M_H2O = 18.0153
M_CO2 = 44.0095
RHO_HALITA = 2.1650             # halita a 25 C, 1 bar

# volume molar da halita cristalina, cm3/mol
V_HALITA = M_NACL / RHO_HALITA

# constante dos gases em cm3 bar / (mol K)
R_GAS = 83.14462618

# CO2 puro: constantes criticas e fator acentrico (Span e Wagner, 1996)
CO2_TC = 304.1282               # K
CO2_PC = 73.773                 # bar
CO2_OMEGA = 0.22394


# ---------------------------------------------------------------------------
# Massa e molalidade
# ---------------------------------------------------------------------------
def molality_from_mass_fraction(w: float, molar_mass: float = M_NACL) -> float:
    """Molalidade (mol por kg de AGUA) de um soluto de fracao massica `w`."""
    if not 0.0 <= w < 1.0:
        raise ValueError(f"fracao massica fora de [0, 1): {w}")
    return 1000.0 * w / (molar_mass * (1.0 - w))


def mass_fraction_from_molality(m: float, molar_mass: float = M_NACL) -> float:
    """Inversa de `molality_from_mass_fraction`."""
    if m < 0.0:
        raise ValueError(f"molalidade negativa: {m}")
    return m * molar_mass / (1000.0 + m * molar_mass)


# ---------------------------------------------------------------------------
# Volume
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SoluteVolume:
    """Reparticao de volume de um soluto numa base de 1 kg de agua.

    Todos os volumes em cm3, as densidades em g/cm3.
    """

    molality: float
    molar_mass: float
    solution_density: float
    solvent_volume: float           # cm3 de agua pura na mesma T e P

    @property
    def solution_mass(self) -> float:
        return 1000.0 + self.molality * self.molar_mass

    @property
    def solution_volume(self) -> float:
        return self.solution_mass / self.solution_density

    @property
    def mass_fraction(self) -> float:
        return self.molality * self.molar_mass / self.solution_mass

    @property
    def apparent_molar_volume(self) -> float:
        """V_ap = (V_solucao - V_solvente) / n. Indefinido a diluicao nula."""
        if self.molality <= 0.0:
            return float("nan")
        return (self.solution_volume - self.solvent_volume) / self.molality

    @property
    def volume_fraction(self) -> float:
        """Fracao do volume de SOLUCAO ocupada pelo soluto, na convencao
        aparente. Esta e a grandeza que o modelo chama de `omega` e `c_s`."""
        return (self.solution_volume - self.solvent_volume) / self.solution_volume


def crystal_volume_ratio(apparent_molar_volume: float,
                         crystal_molar_volume: float = V_HALITA) -> float:
    """Quanto o volume solido CRESCE ao cristalizar, por unidade de volume
    que o soluto ocupava em solucao.

    E o fator que falta em `Psi = phi (Y - c_s S_l)`, que converte volume
    dissolvido em volume de cristal na razao 1:1.
    """
    if apparent_molar_volume <= 0.0:
        raise ValueError("volume molar aparente nao positivo")
    return crystal_molar_volume / apparent_molar_volume


# ---------------------------------------------------------------------------
# Fugacidade do CO2 puro
# ---------------------------------------------------------------------------
def peng_robinson_fugacity_coefficient(
        temperature_c: float, pressure_bar: float,
        tc: float = CO2_TC, pc: float = CO2_PC,
        acentric: float = CO2_OMEGA) -> float:
    """Coeficiente de fugacidade de um gas puro por Peng-Robinson (1976).

    Serve para converter a pressao do reservatorio na FUGACIDADE que o PHREEQC
    espera em `EQUILIBRIUM_PHASES CO2(g)`. Nas condicoes de armazenamento o
    CO2 esta longe do gas ideal (phi da ordem de 0.5 a 50 C e 150 bar), e usar
    a pressao parcial no lugar da fugacidade e uma das fontes de discrepancia
    que Rosenqvist et al. (2012) identificaram entre codigos.
    """
    t = temperature_c + 273.15
    tr = t / tc
    kappa = 0.37464 + 1.54226 * acentric - 0.26992 * acentric ** 2
    alpha = (1.0 + kappa * (1.0 - math.sqrt(tr))) ** 2
    a = 0.45724 * R_GAS ** 2 * tc ** 2 / pc * alpha
    b = 0.07780 * R_GAS * tc / pc

    A = a * pressure_bar / (R_GAS * t) ** 2
    B = b * pressure_bar / (R_GAS * t)

    # Z^3 - (1-B) Z^2 + (A - 3B^2 - 2B) Z - (AB - B^2 - B^3) = 0
    z = _largest_real_root(1.0, -(1.0 - B), A - 3.0 * B ** 2 - 2.0 * B,
                           -(A * B - B ** 2 - B ** 3))
    raiz2 = math.sqrt(2.0)
    ln_phi = (z - 1.0 - math.log(z - B)
              - A / (2.0 * raiz2 * B)
              * math.log((z + (1.0 + raiz2) * B) / (z + (1.0 - raiz2) * B)))
    return math.exp(ln_phi)


def log10_fugacity_co2(temperature_c: float, pressure_bar: float) -> float:
    """log10 da fugacidade do CO2 puro, em bar. Entrada direta do PHREEQC."""
    phi = peng_robinson_fugacity_coefficient(temperature_c, pressure_bar)
    return math.log10(phi * pressure_bar)


def _largest_real_root(a3: float, a2: float, a1: float, a0: float) -> float:
    """Maior raiz real de uma cubica, por Cardano.

    A raiz maior e a da fase vapor ou supercritica, que e a que interessa. Um
    solver polinomial generico traria uma dependencia de numpy neste modulo,
    que de resto e aritmetica pura.
    """
    b, c, d = a2 / a3, a1 / a3, a0 / a3
    p = c - b ** 2 / 3.0
    q = 2.0 * b ** 3 / 27.0 - b * c / 3.0 + d
    disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
    if p == 0.0:                          # raiz tripla, ou cubica pura
        return math.copysign(abs(q) ** (1.0 / 3.0), -q) - b / 3.0

    # O discriminante e a SOMA de duas parcelas que quase se cancelam perto de
    # uma raiz dupla, entao compara-lo exatamente com zero e errado: um zero
    # duplo costuma dar disc da ordem de +1e-17 e cairia no ramo de raiz unica,
    # que devolveria a raiz SIMPLES em vez da dupla (que e a maior). A banda
    # ruim nao e de um ULP: o cancelamento estraga disc para separacoes de raiz
    # da ordem de sqrt(eps). Dentro do ruido usamos o ramo trigonometrico, que
    # trata corretamente raizes coincidentes ou quase coincidentes. Ali p < 0
    # necessariamente, porque com p > 0 as duas parcelas sao positivas e nao ha
    # cancelamento possivel.
    ruido = 1.0e-12 * max((q / 2.0) ** 2, abs(p / 3.0) ** 3)
    if disc > ruido:                      # uma unica raiz real
        raiz = math.sqrt(disc)
        u = math.copysign(abs(-q / 2.0 + raiz) ** (1.0 / 3.0), -q / 2.0 + raiz)
        v = math.copysign(abs(-q / 2.0 - raiz) ** (1.0 / 3.0), -q / 2.0 - raiz)
        return u + v - b / 3.0
    # Tres raizes reais, eventualmente coincidentes. A forma trigonometrica
    # devolve as tres; a de Cardano devolveria so uma delas, e nao
    # necessariamente a maior (o caso de raiz dupla e o contraexemplo).
    raizes = []
    for k in range(3):
        z = 2.0 * cmath.sqrt(-p / 3.0) * cmath.cos(
            (cmath.acos(3.0 * q / (2.0 * p) * cmath.sqrt(-3.0 / p))
             - 2.0 * math.pi * k) / 3.0)
        raizes.append(z.real - b / 3.0)
    return max(raizes)


# ---------------------------------------------------------------------------
# Reparticao gas-salmoura
# ---------------------------------------------------------------------------
def mole_to_mass_fraction(y: float, molar_mass: float,
                          other_molar_mass: float) -> float:
    """Fracao massica de um binario a partir da fracao molar."""
    return y * molar_mass / (y * molar_mass + (1.0 - y) * other_molar_mass)


def basis_ratio(declared: float, mass_basis: float,
                volume_basis: float) -> Tuple[float, float]:
    """Razoes entre o valor declarado e os dois valores fisicos possiveis."""
    def razao(referencia: float) -> float:
        return declared / referencia if referencia > 0.0 else float("inf")
    return razao(mass_basis), razao(volume_basis)
