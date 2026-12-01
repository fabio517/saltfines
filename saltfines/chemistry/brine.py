"""O caminho de evaporacao da salmoura, tabelado.

Por que uma TABELA e nao chamadas ao PHREEQC durante a simulacao
---------------------------------------------------------------
Ha uma propriedade do nosso problema que torna a tabela suficiente. Existe uma
unica salmoura inicial, e a evaporacao e um caminho de UM parametro. Toda a
quimica do sal, inclusive uma assembleia multimineral, colapsa em curvas de uma
variavel sem perda de informacao. Nao ha, portanto, motivo para pagar uma
chamada ao PHREEQC por celula e por passo de tempo, nem para quebrar o Newton
semisuave monolitico e a conservacao na precisao da maquina que ele garante.

A ressalva e a da secao 7.2.8.8 de Nordstrom e Campbell (2014): cristalizacao
fracionada e cristalizacao em equilibrio produzem sequencias diferentes, e a
redissolucao nao percorre o caminho inverso quando os cristais se separam do
fluido. No nosso modelo os cristais viajam e sao retidos, ou seja, ha
separacao. A tabela e exata no ramo de precipitacao e aproximada no de
redissolucao.

A tabela e gravada em JSON com a sua PROVENIENCIA (base de dados, T, P,
fugacidade, versao do PHREEQC). Isso permite tres coisas: que a auditoria e os
testes rodem sem o PHREEQC instalado, que os numeros da dissertacao sejam
reproduziveis, e que uma troca de base de dados apareca como uma alteracao
versionada em vez de um resultado que mudou sozinho.
"""

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

from .units import (M_NACL, V_HALITA, log10_fugacity_co2,
                    molality_from_mass_fraction)

REFERENCE_DIR = Path(__file__).resolve().parent / "reference"

# O PHREEQC devolve -999 (ou -99.99, conforme a versao) quando o indice de
# saturacao e indefinido. Isso acontece no primeiro ponto do caminho, em agua
# pura, onde nao ha Na nem Cl. E um sentinela, nao um numero: interpola-lo
# linearmente espalharia valores sem sentido por todo o primeiro intervalo.
SENTINELA_SI = -99.0


@dataclass(frozen=True)
class Conditions:
    """Ponto termodinamico de referencia da calibracao.

    O caso base corresponde a um aquifero salino de armazenamento tipico. A
    fase rica em CO2 e tomada como CO2 puro na pressao de poro, de modo que a
    pressao parcial coincide com a pressao total.

    ATENCAO a convencao do PHREEQC. O alvo de `EQUILIBRIUM_PHASES CO2(g)` e o
    log10 da PRESSAO PARCIAL, e o proprio PHREEQC aplica Peng-Robinson para
    obter a fugacidade quando a base traz as constantes criticas e a solucao
    declara `pressure`. Passar a fugacidade ja corrigida conta a correcao duas
    vezes e subestima a solubilidade em cerca de 40% a 150 bar. O caso-teste
    `benchmarks.fugacity_convention` existe para prender esse erro: ele
    verifica que o alvo em log10(P) reproduz um `GAS_PHASE` a pressao fixa.
    """

    temperature_c: float = 50.0
    pressure_bar: float = 150.0
    database: str = "pitzer.dat"

    @property
    def log_p_co2(self) -> float:
        """Alvo do PHREEQC: log10 da pressao parcial de CO2, em bar."""
        return math.log10(self.pressure_bar)

    @property
    def fugacity_co2(self) -> float:
        """Fugacidade do CO2 puro por Peng-Robinson, em bar.

        NAO entra na montagem da entrada. Serve para reportar em que regime se
        esta trabalhando e para conferir a correcao interna do PHREEQC.
        """
        return 10.0 ** log10_fugacity_co2(self.temperature_c, self.pressure_bar)

    def label(self) -> str:
        return (f"{self.temperature_c:g}C_{self.pressure_bar:g}bar_"
                f"{Path(self.database).stem}")


@dataclass(frozen=True)
class BrinePoint:
    """Um ponto do caminho de evaporacao, na base de 1 kg de agua.

    `volume_fraction` e a fracao do volume de SALMOURA ocupada pelo sal na
    convencao de volume aparente (ver `units`), que e a grandeza que o modelo
    chama de `omega`. `mass_fraction` e a grandeza que a literatura reporta.
    """

    molality: float                 # mol NaCl / kg de agua
    mass_fraction: float
    volume_fraction: float
    density: float                  # g/cm3
    apparent_molar_volume: float    # cm3/mol
    water_activity: float
    si_halite: float
    co2_molality: float             # mol CO2 / kg de agua, em equilibrio
    co2_volume_fraction: float      # do volume de salmoura
    ph: float

    @property
    def crystal_volume_ratio(self) -> float:
        """V_halita / V_aparente: o ganho de volume solido ao cristalizar.

        Varia ao longo do caminho, porque o volume molar aparente varia (21.1
        cm3/mol na salinidade do aquifero, 22.4 na saturacao). Usar o valor de
        um ponto para converter o de outro introduz alguns por cento de erro.
        """
        return V_HALITA / self.apparent_molar_volume

    @property
    def crystal_fraction(self) -> float:
        """Volume que o sal ocuparia COMO CRISTAL, por volume de salmoura.

        E a grandeza certa para dimensionar o deposito: o que fecha o poro e
        halita solida, nao o volume que o sal ocupava dissolvido. Vale
        `volume_fraction` vezes `crystal_volume_ratio` DO MESMO PONTO, e e
        exposta separadamente justamente para que essa combinacao nao precise
        ser refeita (e errada) por quem chama.
        """
        return self.volume_fraction * self.crystal_volume_ratio

    @property
    def si_defined(self) -> bool:
        """O indice de saturacao deste ponto e um numero, nao um sentinela?"""
        return self.si_halite > SENTINELA_SI


def _interp(x: float, x0: float, x1: float, y0: float, y1: float) -> float:
    if x1 == x0:
        return y0
    t = (x - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)


def _si_halite(m: float, a: BrinePoint, b: BrinePoint) -> float:
    """Indice de saturacao interpolado em log10(m), e nao em m.

    Duas razoes. A primeira e fisica: para um sal 1:1,
    SI = log10(a_Na a_Cl / K) ~ 2 log10(m) + 2 log10(gamma) - log10(K), ou seja,
    e log(m) que entra de forma quase linear, nao m. A segunda e que o primeiro
    ponto do caminho e agua pura, onde o PHREEQC devolve o sentinela de "SI
    indefinido"; interpola-lo linearmente produzia numeros como -51.9 em
    m = 0.05, onde o valor fisico esta perto de -4.5.

    Em agua pura o valor honesto e menos infinito, que e o limite de
    2 log10(m) quando m -> 0.
    """
    if m <= 0.0:
        return float("-inf")
    if not a.si_defined:
        # abaixo do primeiro ponto com SI definido: inclinacao do limite diluido
        if not b.si_defined:
            return float("-inf")
        return b.si_halite + 2.0 * (math.log10(m) - math.log10(b.molality))
    if not b.si_defined or b.molality <= 0.0:
        return a.si_halite
    return _interp(math.log10(m), math.log10(a.molality),
                   math.log10(b.molality), a.si_halite, b.si_halite)


@dataclass(frozen=True)
class BrinePath:
    """Caminho de evaporacao amostrado em molalidade crescente."""

    conditions: Conditions
    solvent_density: float          # g/cm3 da agua pura em T e P
    solvent_volume: float           # cm3 por kg de agua
    points: Tuple[BrinePoint, ...]
    saturation: BrinePoint          # ponto com SI(halita) = 0
    provenance: Mapping[str, Any] = field(default_factory=dict)

    # ------------------------------------------------------------- consulta
    def at_molality(self, m: float) -> BrinePoint:
        """Interpolacao linear entre os pontos vizinhos.

        O caminho e monotono e finamente amostrado, de modo que a interpolacao
        linear fica muito abaixo da incerteza do proprio modelo de atividade.
        """
        pts = self.points
        if m <= pts[0].molality:
            return pts[0]
        if m >= pts[-1].molality:
            return pts[-1]
        i = max(j for j, p in enumerate(pts) if p.molality <= m)
        a, b = pts[i], pts[min(i + 1, len(pts) - 1)]
        campos = {}
        for nome in BrinePoint.__dataclass_fields__:
            campos[nome] = _interp(m, a.molality, b.molality,
                                   getattr(a, nome), getattr(b, nome))
        campos["si_halite"] = _si_halite(m, a, b)
        return BrinePoint(**campos)

    def at_mass_fraction(self, w: float) -> BrinePoint:
        return self.at_molality(molality_from_mass_fraction(w, M_NACL))

    def at_volume_fraction(self, v: float) -> BrinePoint:
        """Inverte a fracao volumetrica por bissecao.

        Devolve o ponto de saturacao quando `v` excede o que a salmoura
        consegue conter; quem chama deve checar `si_halite` para saber se
        houve saturacao do pedido.
        """
        if v <= 0.0:
            return self.points[0]
        if v >= self.points[-1].volume_fraction:
            return self.points[-1]
        lo, hi = 0.0, self.points[-1].molality
        for _ in range(80):
            meio = 0.5 * (lo + hi)
            if self.at_molality(meio).volume_fraction < v:
                lo = meio
            else:
                hi = meio
        return self.at_molality(0.5 * (lo + hi))

    def co2_salting_out(self) -> float:
        """Razao entre a solubilidade do CO2 na saturacao e em agua pura."""
        doce = self.points[0].co2_molality
        return self.saturation.co2_molality / doce if doce > 0.0 else float("nan")

    # ------------------------------------------------------- serializacao
    def to_dict(self) -> Dict[str, Any]:
        return {
            "provenance": dict(self.provenance),
            "conditions": asdict(self.conditions),
            "solvent": {"density": self.solvent_density,
                        "volume_cm3_per_kgw": self.solvent_volume},
            "saturation": asdict(self.saturation),
            "points": [asdict(p) for p in self.points],
        }

    def to_json(self, path) -> None:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, indent=1, sort_keys=True)

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "BrinePath":
        return cls(
            conditions=Conditions(**data["conditions"]),
            solvent_density=data["solvent"]["density"],
            solvent_volume=data["solvent"]["volume_cm3_per_kgw"],
            points=tuple(BrinePoint(**p) for p in data["points"]),
            saturation=BrinePoint(**data["saturation"]),
            provenance=data.get("provenance", {}),
        )

    @classmethod
    def from_json(cls, path) -> "BrinePath":
        with open(path, encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))

    # --------------------------------------------------------- tabela padrao
    @classmethod
    def reference_path(cls, conditions: Optional[Conditions] = None) -> Path:
        c = conditions or Conditions()
        return REFERENCE_DIR / f"brine_{c.label()}.json"

    @classmethod
    def load(cls, conditions: Optional[Conditions] = None) -> "BrinePath":
        """Le a tabela versionada do disco.

        Levanta `FileNotFoundError` com a instrucao de regeneracao, porque a
        alternativa (chamar o PHREEQC silenciosamente) esconderia o fato de que
        um numero da dissertacao passou a vir de um lugar diferente.
        """
        c = conditions or Conditions()
        arq = cls.reference_path(c)
        if not arq.exists():
            raise FileNotFoundError(
                f"tabela de referencia ausente: {arq.name}\n"
                f"gere com: python -m saltfines chemistry --refresh "
                f"--temperature {c.temperature_c:g} "
                f"--pressure {c.pressure_bar:g} --database {c.database}\n"
                "(requer phreeqpython; veja chemistry/README.md)")
        return cls.from_json(arq)


def default_molality_grid(m_max: float = 7.0, step: float = 0.1) -> Tuple[float, ...]:
    """Malha de amostragem do caminho, de agua doce ate acima da saturacao."""
    n = int(round(m_max / step))
    return tuple(round(i * step, 6) for i in range(n + 1))


def summarise(path: BrinePath, mass_fractions: Sequence[float]) -> Tuple[BrinePoint, ...]:
    """Pontos do caminho nas fracoes MASSICAS pedidas, para tabelas."""
    return tuple(path.at_mass_fraction(w) for w in mass_fractions)
