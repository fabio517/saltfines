"""Auditoria de unidades das constantes de equilibrio.

Qual caso e auditado
--------------------
As constantes auditadas sao as do caso LEGADO (`Params.legado()`), o caso
padrao do pacote ate 16/10/2026 e a base dos resultados publicados. Desde
entao o caso padrao e termodinamicamente consistente: as cinco constantes saem
do PHREEQC nas bases de volume que as equacoes usam (docstring de `Params`).
Esta auditoria continua sendo o registro de por que o legado nao era, e e o
que o caso `calibrado` de `cases.py` corrige. Note que ela converte `c_s` na
salmoura SEM CO2 (0.1487), enquanto o caso padrao usa a salmoura saturada em
CO2 (0.1441), porque o modelo dilui `omega` pelo CO2 dissolvido.

O que esta em questao
---------------------
O docstring de `Params` afirmava que "todas as fracoes sao VOLUMETRICAS
(inclusive `omega` e `c_s`)". A fonte do modelo diz o contrario, com todas as
letras:

    main.tex:229  "salt is soluble in brine up to the mass fraction $c_s$"
    main.tex:239  "$\\omega$ is the salt mass fraction in brine"
    main.tex:457  "$c_s = 0.26$ ($\\sim$ NaCl, 26 wt%)"
    3_phase_salt_and_fines_v2.py:50  "(~NaCl 26 wt%)"

Ou seja, os VALORES do legado estao certos como fracoes massicas e quem
estava errado era o docstring do pacote refatorado. Isso nao encerra o assunto, porque as equacoes
precisam de VOLUMES em tres lugares:

    phi = phi0 + D - Sa - Sf        porosidade: Sa e Sf tem de ser volume/volume
    q   = 1 - A - P                 fracao de poro ocupada por fluido
    agua = phi (S_g w_g + S_l (1-chi) - Y)   balanco de volume da salmoura

Um modelo que declara fracoes massicas e as usa onde volumes sao exigidos e
dimensionalmente inconsistente, e e isso que esta auditoria mede.

A inconsistencia interna do proprio Y
-------------------------------------
Ha uma segunda camada, e ela explica por que nenhuma constante isolada resolve
o problema. O campo `Y` e usado em DOIS sentidos incompativeis:

* no balanco de agua, `Y` e subtraido do volume de salmoura, ou seja, e o
  volume que o sal ocupa DISSOLVIDO (volume molar aparente, 21.1 cm3/mol na
  salinidade do aquifero);
* em `Psi = phi (Y - c_s S_l)`, `Y` vira `A` na razao 1:1, e `A` desloca fluido
  em `q = 1 - A - P`, ou seja, e volume de CRISTAL (26.99 cm3/mol).

Os dois diferem por 1.28 na salinidade do aquifero. Como o modelo conserva
VOLUME de sal (a soma das fontes de Y, A e Sa em `equations.py` e identicamente
nula), nao ha como honrar as duas leituras ao mesmo tempo: seria preciso
conservar MOL, com duas conversoes de volume distintas.

A auditoria reporta as duas convencoes e adota a de CRISTAL nas correcoes,
porque o deposito solido e o que fecha o poro e alimenta o dano, enquanto o
erro que isso introduz no balanco de agua e da ordem de 1% do volume poroso.

O limite do que isto significa
------------------------------
`beta_a` e `beta_f` sao declarados provisorios em `parameters.py` ("valores
provisorios, pendentes de core-flood") e na Tabela 1 do artigo ("mock"). Como o
dano entra por `R = 1 + beta_a Sa + beta_f Sf`, um fator dois em `Sa` e
absorvido por `beta_a / 2`: so o PRODUTO tem significado enquanto nenhum dos
dois estiver calibrado. O canal sem parametro livre e a porosidade,
`phi = phi0 + D - Sa - Sf`, e esse sim muda. A correcao, portanto, arruma a
contabilidade de volume e a base para uma calibracao futura de `beta_a`, e nao
deve ser lida como "o dano previsto estava inflado por dois".

O que NAO e evidencia
---------------------
`omega_0` descreve o aquifero: e uma ENTRADA, nao uma constante mensuravel. O
PHREEQC nao tem o que dizer sobre qual salinidade o aquifero tem. Qualquer
comparacao do tipo "o valor declarado bate com o valor fisico" para `omega_0`
seria circular, porque o valor fisico so pode ser obtido assumindo uma base
para o declarado. Por isso o campo entra marcado como `derivada`: dele sai uma
CONVERSAO sob a base que `c_s` estabelece, e nao um veredito.
"""

from dataclasses import dataclass
from typing import Any, Dict, Optional, Tuple

from ..parameters import Params
from .brine import BrinePath, BrinePoint, Conditions
from .units import M_CO2, M_H2O, mole_to_mass_fraction

# Tolerancia relativa para declarar que um valor reproduz uma base.
TOL_BASE = 0.10

# Teor de agua da fase rica em CO2. O PHREEQC nao modela a fase nao aquosa;
# vem de Spycher e Pruess (2005) a 50 C e 150 bar sobre salmoura concentrada.
Y_H2O_NA_FASE_CO2 = 0.0048          # fracao MOLAR

NAN = float("nan")


@dataclass(frozen=True)
class Finding:
    """Uma constante auditada.

    evidence   "independente"  o valor fisico nao depende do declarado, entao a
                               comparacao e um veredito
               "derivada"      o valor fisico so foi obtido assumindo uma base
                               para o declarado: a comparacao seria circular e
                               o que sai e uma conversao
               "externa"       valor fisico de fora do PHREEQC
    target     qual base o modelo de fato exige neste campo
    """

    name: str
    doc: str
    declared: float
    mass_basis: float
    volume_basis: float             # convencao de volume aparente
    crystal_basis: float            # convencao de volume de cristal
    evidence: str
    source: str
    target: str = "volume"          # "volume", "crystal" ou "nenhum"
    note: str = ""

    def _razao(self, referencia: float) -> float:
        if referencia != referencia or referencia <= 0.0:
            return NAN
        return self.declared / referencia

    @property
    def ratio_mass(self) -> float:
        return self._razao(self.mass_basis)

    @property
    def ratio_volume(self) -> float:
        return self._razao(self.volume_basis)

    @property
    def ratio_target(self) -> float:
        """Razao contra a base que o modelo exige neste campo."""
        return self._razao(self.corrected)

    @property
    def inferred_basis(self) -> str:
        """Qual base o valor declarado reproduz.

        Devolve "indeterminada" quando a evidencia e derivada, porque ali a
        comparacao nao carrega informacao.
        """
        if self.evidence == "derivada":
            return "indeterminada"

        def bate(r: float) -> bool:
            return r == r and abs(r - 1.0) <= TOL_BASE

        m, v = bate(self.ratio_mass), bate(self.ratio_volume)
        if m and not v:
            return "massica"
        if v and not m:
            return "volumetrica"
        if m and v:
            return "ambas"
        return "nenhuma"

    @property
    def corrected(self) -> float:
        """Valor sob a base que o modelo exige neste campo."""
        if self.target == "crystal":
            return self.crystal_basis
        if self.target == "volume":
            return self.volume_basis
        return NAN

    @property
    def consistent(self) -> bool:
        """O valor declarado ja esta na base que o modelo exige?"""
        r = self.ratio_target
        return r == r and abs(r - 1.0) <= TOL_BASE


@dataclass(frozen=True)
class UnitAudit:
    """Resultado da auditoria. Dados, nunca texto."""

    conditions: Conditions
    findings: Tuple[Finding, ...]
    initial_point: BrinePoint
    saturation_point: BrinePoint
    crystal_volume_ratio: float          # no ponto INICIAL, que e onde se usa
    salt_inventory_factor: float
    co2_salting_out: float

    def by_name(self, nome: str) -> Finding:
        for f in self.findings:
            if f.name == nome:
                return f
        raise KeyError(nome)

    @property
    def inconsistent(self) -> Tuple[Finding, ...]:
        return tuple(f for f in self.findings
                     if f.target != "nenhum" and not f.consistent)

    @property
    def documented_basis(self) -> str:
        """A base que a FONTE do modelo declara, independente de medicao.

        Vem do artigo CILAMCE (main.tex:229, 239, 457) e do codigo v2, nao de
        inferencia numerica. E a evidencia mais forte que existe sobre a
        intencao original, e ela nao depende de nenhuma tabela.
        """
        return "massica"

    def corrections(self) -> Dict[str, float]:
        """Constantes sob a base que o modelo exige, apenas as medidas."""
        return {f.name: f.corrected for f in self.findings
                if f.source == "phreeqc" and f.corrected == f.corrected}

    def corrected_params(self, p: Optional[Params] = None) -> Params:
        """`Params` com as constantes convertidas, por padrao sobre o legado.

        Corrige so o que a auditoria mede (`omega_0`, `c_s`, `c_g`); `c_w` e
        `c_e` ficam os de `p`. O caso padrao do pacote nao vem daqui: ele usa
        as constantes do teste V01 da validacao, com `c_s` na salmoura
        saturada em CO2 (ver o docstring de `Params`).
        """
        return (p or Params.legado()).replace(**self.corrections())

    def to_dict(self) -> Dict[str, Any]:
        return {
            "conditions": {
                "temperature_c": self.conditions.temperature_c,
                "pressure_bar": self.conditions.pressure_bar,
                "database": self.conditions.database,
                "log10_p_co2_bar": self.conditions.log_p_co2,
                "fugacidade_co2_bar": self.conditions.fugacity_co2,
            },
            "documented_basis": self.documented_basis,
            "findings": [
                {"name": f.name, "doc": f.doc, "declared": f.declared,
                 "mass_basis": f.mass_basis, "volume_basis": f.volume_basis,
                 "crystal_basis": f.crystal_basis, "target": f.target,
                 "corrected": f.corrected, "ratio_target": f.ratio_target,
                 "inferred_basis": f.inferred_basis, "evidence": f.evidence,
                 "source": f.source, "note": f.note}
                for f in self.findings],
            "derived": {
                "crystal_volume_ratio_inicial": self.crystal_volume_ratio,
                "salt_inventory_factor": self.salt_inventory_factor,
                "co2_salting_out": self.co2_salting_out,
                "water_activity_initial": self.initial_point.water_activity,
                "water_activity_saturation": self.saturation_point.water_activity,
                "ph_saturation": self.saturation_point.ph,
            },
            "corrections": self.corrections(),
        }


# ---------------------------------------------------------------------------
def unit_audit(p: Optional[Params] = None,
               brine: Optional[BrinePath] = None,
               assumed_mass_fraction: Optional[float] = None) -> UnitAudit:
    """Audita as constantes de equilibrio de `p` contra a tabela `brine`.

    `p` e, por padrao, o caso legado (`Params.legado()`), cujas constantes
    vieram da fonte em base massica. Auditar o caso padrao exige passar
    `assumed_mass_fraction=0.13`, porque o `omega_0` dele ja e volume de
    cristal e nao pode ser lido como fracao massica.

    `assumed_mass_fraction` e a salinidade massica suposta para o aquifero. O
    padrao e ler o proprio `omega_0` como fracao massica, que e a base que a
    fonte do modelo declara. Note que isso torna a comparacao de `omega_0`
    CIRCULAR por construcao, e o campo e marcado como `derivada` justamente por
    isso: dele sai uma conversao, nao um veredito.
    """
    p = p or Params.legado()
    tab = brine or BrinePath.load()

    w0 = assumed_mass_fraction if assumed_mass_fraction is not None else p.omega_0
    inicial = tab.at_mass_fraction(w0)
    sat = tab.saturation

    if inicial.molality > sat.molality:
        raise ValueError(
            f"salmoura inicial acima da saturacao: fracao massica {w0:g} da "
            f"m = {inicial.molality:.3f} mol/kgw, contra {sat.molality:.3f} na "
            f"saturacao em halita a {tab.conditions.temperature_c:g} C. "
            "Passe `assumed_mass_fraction` com a salinidade pretendida.")

    w_h2o_gas = mole_to_mass_fraction(Y_H2O_NA_FASE_CO2, M_H2O, M_CO2)
    co2_massica = (inicial.co2_molality * M_CO2
                   / (1000.0 + inicial.co2_molality * M_CO2))

    achados = (
        Finding(
            name="c_s",
            doc="solubilidade do sal (omega de equilibrio)",
            declared=p.c_s,
            mass_basis=sat.mass_fraction,
            volume_basis=sat.volume_fraction,
            crystal_basis=sat.crystal_fraction,
            evidence="independente",
            source="phreeqc",
            target="crystal",
            note=f"SI(halita) = 0 em m = {sat.molality:.3f} mol/kgw, "
                 f"rho = {sat.density:.4f} g/cm3, "
                 f"V_ap = {sat.apparent_molar_volume:.2f} cm3/mol. O artigo "
                 f"anota este valor como 26 wt% (main.tex:457), e o calculado "
                 f"e {100 * sat.mass_fraction:.2f} wt%.",
        ),
        Finding(
            name="omega_0",
            doc="salinidade inicial do aquifero",
            declared=p.omega_0,
            mass_basis=NAN,           # nao ha referencia independente
            volume_basis=inicial.volume_fraction,
            crystal_basis=inicial.crystal_fraction,
            evidence="derivada",
            source="phreeqc",
            target="crystal",
            note=f"entrada do problema, nao constante mensuravel: o PHREEQC "
                 f"nao diz qual salinidade o aquifero tem. Lido como "
                 f"{100 * w0:.2f} wt%, da m = {inicial.molality:.3f} mol/kgw e "
                 f"a_w = {inicial.water_activity:.4f}.",
        ),
        Finding(
            name="c_g",
            doc="CO2 dissolvido na salmoura saturada de gas",
            declared=p.c_g,
            mass_basis=co2_massica,
            volume_basis=inicial.co2_volume_fraction,
            crystal_basis=NAN,        # o CO2 dissolvido nao cristaliza
            evidence="independente",
            source="phreeqc",
            target="volume",
            note=f"na salinidade inicial; cai para "
                 f"{sat.co2_volume_fraction:.5f} na saturacao em halita "
                 f"(salting-out de {tab.co2_salting_out():.2f}). Nao reproduz "
                 f"base alguma: e um valor agregado, escolhido para dar uma "
                 f"janela bifasica larga.",
        ),
        Finding(
            name="c_w",
            doc="agua na fase rica em CO2",
            declared=p.c_w,
            mass_basis=w_h2o_gas,
            volume_basis=NAN,
            crystal_basis=NAN,
            evidence="externa",
            source="literatura",
            target="nenhum",
            note="o PHREEQC nao modela a fase nao aquosa; fracao molar "
                 f"{Y_H2O_NA_FASE_CO2:g} de Spycher e Pruess (2005). Para um "
                 "componente diluido as duas bases diferem menos de 30%, "
                 "entao a discrepancia independe da base. Como c_g, e um valor "
                 "agregado e nao uma medida.",
        ),
    )

    # Fator sobre o VOLUME DE HALITA depositado. Usa o volume molar aparente do
    # PROPRIO ponto inicial (21.1 cm3/mol); usar o da saturacao (22.4) daria
    # 2.12 em vez de 2.00, uma diferenca de 6%.
    fator = (p.omega_0 / inicial.crystal_fraction
             if inicial.crystal_fraction > 0.0 else NAN)

    return UnitAudit(
        conditions=tab.conditions,
        findings=achados,
        initial_point=inicial,
        saturation_point=sat,
        crystal_volume_ratio=inicial.crystal_volume_ratio,
        salt_inventory_factor=fator,
        co2_salting_out=tab.co2_salting_out(),
    )


def write_calibration(audit: UnitAudit, path) -> str:
    """Grava o JSON de calibracao que `Params.from_json` ja sabe ler."""
    import json
    from pathlib import Path as _Path

    dados: Dict[str, Any] = dict(audit.corrections())
    dados["_proveniencia"] = audit.to_dict()["conditions"]
    dados["_convencao"] = ("volume de cristal para omega_0 e c_s; ver "
                           "chemistry/README.md")
    dados["_gerado_por"] = "python -m saltfines chemistry --calibration ARQ"
    _Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(dados, fh, indent=2, sort_keys=True)
    return str(path)
