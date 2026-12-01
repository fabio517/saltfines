"""Cenarios nomeados, invariantes verificaveis, e o executor do lote.

Um `Case` e um problema descrito em termos dos MECANISMOS de `physics.py`, e
nao de valores soltos de parametros. Escrever

    Case("so_sal", "...", off=("dissolucao_mineral", "inventario_de_finos"))

diz o que o cenario investiga; escrever `c_e=0, sigma_ai=0` diria apenas o que
ele configura. A diferenca importa quando alguem volta ao caso seis meses
depois, ou quando um mecanismo passa a ser controlado por outro parametro.

Os tres grupos
--------------
ESCADA      reproduz a ordem em que o modelo foi construido, um mecanismo por
            degrau. E documentacao executavel: cada degrau declara o que
            acrescenta e o que isso deve provocar, e o `pytest` verifica.
ISOLAMENTO  liga um canal de dano por vez, para atribuir o efeito.
REFERENCIA  casos com resposta conhecida (sem dano, limite de equilibrio) e o
            caso com as constantes calibradas pelo PHREEQC.

As invariantes
--------------
Cada caso traz `checks`, predicados sobre o resultado. Cada um e um teste do
`pytest`, com nome legivel. Alem deles, `CROSS_CHECKS` compara casos entre si:
"o skin cresce quando os finos entram" so faz sentido com dois resultados na
mao.

As invariantes sao QUALITATIVAS de proposito (o que zera, o que aparece, qual
sinal, qual ordem), de modo que continuem valendo no perfil rapido usado pela
suite. Valores numericos travados pertencem ao teste de regressao, que ja
existe em `test_model.py`.

A base do catalogo e o caso LEGADO
----------------------------------
Todo cenario parte de `Params.legado()`, e nao do caso padrao. As invariantes
foram estabelecidas com ele, e com `c_w = 0.08` a zona seca se forma em
fracoes de PVI, o que faz cada mecanismo aparecer no perfil rapido em
segundos. Com o `c_w` fisico do caso padrao (0.0016) a frente seca anda cerca
de 50 vezes mais devagar: no perfil rapido nada secaria, e as invariantes do
sal passariam a falhar por falta de fisica, nao por defeito. Levar o catalogo
para o caso padrao exige um horizonte de alguns PVI e restabelecer as
invariantes rodando o lote.

Custo
-----
`quick()` encolhe o dominio e o horizonte mantendo dx constante, o que preserva
as escalas adimensionais e portanto as propriedades qualitativas. Os VALORES
nao sao comparaveis entre os dois perfis.
"""

from dataclasses import dataclass, field, replace
from typing import (Any, Callable, Dict, Mapping, Optional, Sequence, Tuple)

from . import physics
from .parameters import Params

# Perfil rapido: MESMO dx do caso completo (0.1), dominio e tempo menores.
#
# Manter dx e o que preserva as escalas de comprimento da cinetica, sem as
# quais os perfis ficariam difusos e as invariantes qualitativas deixariam de
# valer. O dominio de 12 comporta a frente de secagem, que no caso legado
# avanca a u c_w / (phi0 S_wr) = 0.48 por unidade de tempo e chega a ~1.4 em
# t = 3. No caso padrao, com o c_w fisico, chegaria a 0.03, menos de uma
# celula.
QUICK: Mapping[str, Any] = {"domain_length": 12.0, "mesh_cells": 120}
QUICK_PVI = 0.8333              # t = 3.0, contra t = 10.5 do caso completo

# Tolerancia para "identicamente nulo". Nao e o epsilon da maquina porque os
# campos passam por um solver nao linear; e pequeno o bastante para distinguir
# "o mecanismo esta desligado" de "o mecanismo produziu pouco".
ZERO = 1.0e-12


@dataclass(frozen=True)
class Check:
    """Uma invariante verificavel de um caso."""

    doc: str
    test: Callable[["CaseResult"], bool]


@dataclass(frozen=True)
class CrossCheck:
    """Uma invariante que compara casos."""

    doc: str
    cases: Tuple[str, ...]
    test: Callable[[Mapping[str, "CaseResult"]], bool]


@dataclass(frozen=True)
class Case:
    """Um cenario.

    name       identificador, usado na CLI e nos arquivos de saida
    doc        o que este caso mostra
    off        mecanismos desligados, por nome de `physics.py`
    overrides  ajustes fora do catalogo de mecanismos
    pvi        horizonte em volumes porosos injetados
    group      "escada", "isolamento" ou "referencia"
    adds       no grupo escada, o que este degrau acrescenta ao anterior
    checks     invariantes verificadas pela suite
    """

    name: str
    doc: str
    off: Tuple[str, ...] = ()
    overrides: Mapping[str, Any] = field(default_factory=dict)
    pvi: float = 0.35
    group: str = "escada"
    adds: Tuple[str, ...] = ()
    checks: Tuple[Check, ...] = ()

    # -------------------------------------------------------------- params
    def params(self, **extra) -> Params:
        """`Params` do caso, sobre o caso legado. `extra` tem a ultima palavra."""
        valores: Dict[str, Any] = {}
        valores.update(physics.disable(*self.off))
        valores.update(self.overrides)
        valores.update(extra)
        return Params.legado(**valores)

    def quick(self) -> "Case":
        """Versao barata, para a suite de testes."""
        return replace(self, overrides={**QUICK, **dict(self.overrides)},
                       pvi=QUICK_PVI)

    # ------------------------------------------------------------ relatorio
    @property
    def silenced(self) -> Tuple[str, ...]:
        """Inventarios que o catalogo garante nulos neste caso."""
        return physics.silenced_fields(self.off)

    @property
    def off_closure(self) -> Tuple[str, ...]:
        """Desligados, incluindo os que dependem deles."""
        return physics.closure(self.off)

    @property
    def on(self) -> Tuple[str, ...]:
        return physics.active(self.params())


# ---------------------------------------------------------------------------
# Predicados reutilizaveis
# ---------------------------------------------------------------------------
def _nulo(*campos: str) -> Callable[["CaseResult"], bool]:
    return lambda r: all(abs(r.totals[c]) < ZERO for c in campos)


def _positivo(*campos: str) -> Callable[["CaseResult"], bool]:
    return lambda r: all(r.totals[c] > ZERO for c in campos)


def _sem_dano(r: "CaseResult") -> bool:
    return r.minimum["kappa"] > 1.0 - 1.0e-9 and abs(r.skin) < 1.0e-9


def _com_dano(r: "CaseResult") -> bool:
    return r.minimum["kappa"] < 1.0 - 1.0e-6 and r.skin > 0.0


def _bate_com_a_auditoria(medido: float, tol: float = 0.10) -> bool:
    """O fator medido bate com o que a auditoria de unidades preve?

    E o fechamento do ciclo: a auditoria calcula, a partir de densidades e
    volumes molares, quanto sal a menos o caso calibrado deve depositar, e o
    modelo confirma. Um desvio grande apontaria erro em um dos dois lados.
    """
    from .chemistry import unit_audit

    previsto = unit_audit().salt_inventory_factor
    return abs(medido / previsto - 1.0) < tol


# ---------------------------------------------------------------------------
# A escada: cada degrau acrescenta um mecanismo ao anterior
# ---------------------------------------------------------------------------
_DEGRAUS = (
    ("imiscivel", (),
     "Deslocamento bifasico puro. Nenhuma especie atravessa a interface: o CO2 "
     "nao dissolve e a agua nao evapora. E um problema de Buckley-Leverett, e "
     "serve de linha de base para todo o resto.",
     (Check("nao ha nenhum solido no dominio", _nulo("A", "P", "Sa", "Sf")),
      Check("nao ha sal nem mineral dissolvido", _nulo("Y", "M", "D", "N")),
      Check("a permeabilidade fica intacta", _sem_dano),
      Check("a agua residual NAO e removida: sem evaporacao ela apenas para "
            "de escoar quando krw zera",
            lambda r: r.minimum["S_l"] > 0.3))),
    ("miscivel", ("dissolucao_co2",),
     "O CO2 passa a dissolver na salmoura. A frente deixa de ser um choque "
     "puro porque parte do CO2 viaja na fase liquida, mas ainda nao ha nada "
     "que se precipite.",
     (Check("continua sem solidos e sem dano", _nulo("A", "P", "Sa", "Sf")),
      Check("a permeabilidade fica intacta", _sem_dano),
      Check("a agua residual continua no lugar",
            lambda r: r.minimum["S_l"] > 0.3))),
    ("secagem", ("evaporacao",),
     "O gas passa a carregar agua. A agua imovel, que o escoamento nao "
     "conseguia deslocar, vai sendo evaporada e forma-se a zona seca junto a "
     "entrada. O aquifero ainda e de agua doce.",
     (Check("a zona seca aparece: S_l cai praticamente a zero",
            lambda r: r.minimum["S_l"] < 0.05),
      Check("a frente de secagem tem posicao definida",
            lambda r: r.dry_front > 0.0),
      Check("sem sal no aquifero, nada precipita", _nulo("A", "Sa", "Y")),
      Check("a permeabilidade fica intacta", _sem_dano))),
    ("sal_movel", ("precipitacao_de_sal",),
     "O aquifero passa a ter sal. A salinidade sobe na zona de secagem ate a "
     "solubilidade e o sal cristaliza. Nada o retem ainda: os cristais viajam "
     "com o escoamento.",
     (Check("ha sal dissolvido e cristais em suspensao", _positivo("Y", "A")),
      Check("nada foi retido, porque filtracao e encalhe estao desligados",
            _nulo("Sa", "Sf")),
      Check("a salinidade alcanca a solubilidade em algum ponto",
            lambda r: r.maximum["omega"] > 0.99 * r.case.params().c_s),
      Check("a permeabilidade fica intacta", _sem_dano))),
    ("sal_retido", ("encalhe", "filtracao_de_sal"),
     "Os cristais passam a ser capturados: por encalhe onde a agua seca, e por "
     "filtracao profunda ao longo do caminho.",
     (Check("ha sal retido no meio poroso", _positivo("Sa")),
      Check("a porosidade cai onde o sal ficou",
            lambda r: r.minimum["phi"] < r.case.params().porosidade),
      Check("ainda sem dano, porque beta_a e Kozeny-Carman estao desligados",
            _sem_dano))),
    ("sal_danoso", ("dano_por_sal", "kozeny_carman"),
     "O sal retido passa a reduzir a permeabilidade, por bloqueio de gargantas "
     "e pela perda de espaco poroso. Aparece o primeiro skin.",
     (Check("a permeabilidade cai e o skin fica positivo", _com_dano),
      Check("o dano vem so do sal: nao ha finos", _nulo("Sf", "P")))),
    ("rocha_dissolve", ("dissolucao_mineral",),
     "A salmoura acidificada passa a dissolver a rocha. A porosidade SOBE na "
     "zona reativa, o que isoladamente reduz o dano; o efeito que importa vem "
     "no degrau seguinte.",
     (Check("ha mineral dissolvido e poro criado", _positivo("M", "D")),
      Check("a porosidade supera a inicial em algum ponto",
            lambda r: r.maximum["phi"] > r.case.params().porosidade),
      Check("dissolver nao libera finos por si so", _nulo("P", "Sf")))),
    ("finos_livres", ("inventario_de_finos", "liberacao_de_finos",
                      "arraste_pelo_gas"),
     "A dissolucao passa a soltar as particulas que a matriz cimentava. Com "
     "chi_gas_fines = 1 elas viajam no gas, o que as leva ate "
     "dentro da zona seca; como nada viaja na salmoura, o encalhe nao as "
     "deposita, e ainda nao ha filtracao nem dano por finos.",
     (Check("ha finos em suspensao", _positivo("P")),
      Check("os finos ainda nao danificam: o skin e o do degrau anterior",
            lambda r: r.totals["Sf"] < 1.0e-4),
      Check("o inventario aderido esta intacto: o menisco ainda nao age",
            lambda r: r.minimum["N"] > (1.0 - 1e-9)
            * r.case.params().sigma_ai))),
    ("finos_retidos", ("filtracao_de_finos", "dano_por_finos"),
     "Os finos passam a ser capturados e a danificar. Os dois canais de dano "
     "coexistem, mas ainda apenas somam.",
     (Check("ha finos retidos", _positivo("Sf")),
      Check("o dano continua presente", _com_dano))),
    ("completo", ("destacamento_por_menisco", "amplificacao_da_filtracao"),
     "O menisco passa a arrancar finos durante a drenagem, e o solido ja "
     "retido passa a facilitar a captura do que vem depois. Os dois canais "
     "deixam de somar e passam a se compor. E o caso legado completo "
     "(Params.legado()), base deste catalogo.",
     (Check("o inventario aderido foi consumido pelo menisco",
            lambda r: r.minimum["N"] < r.case.params().sigma_ai),
      Check("nenhum caminho libera mais finos do que o inventario tinha",
            lambda r: r.maximum["N"] <= r.case.params().sigma_ai + 1e-12),
      Check("sal e finos coexistem retidos", _positivo("Sa", "Sf")),
      Check("o dano continua presente", _com_dano))),
)


def _escada() -> Tuple[Case, ...]:
    """Monta a escada acumulando os mecanismos ligados a cada degrau."""
    ligados: list = []
    casos = []
    for nome, acrescenta, doc, checks in _DEGRAUS:
        ligados.extend(acrescenta)
        desligados = tuple(
            m.name for m in physics.MECHANISMS
            if m.switchable and not m.off_by_default and m.name not in ligados)
        casos.append(Case(name=nome, doc=doc, off=desligados, group="escada",
                          adds=acrescenta, checks=checks))
    return tuple(casos)


ESCADA: Tuple[Case, ...] = _escada()


# ---------------------------------------------------------------------------
# Isolamento e referencia
# ---------------------------------------------------------------------------
ISOLAMENTO: Tuple[Case, ...] = (
    Case(
        name="so_sal",
        doc="Somente o canal do sal. Os finos saem do problema (inventario "
            "nulo e dissolucao desligada), de modo que todo o dano observado e "
            "atribuivel a precipitacao.",
        off=("dissolucao_mineral", "inventario_de_finos", "dano_por_finos"),
        group="isolamento",
        checks=(Check("nao ha finos, nem livres nem retidos",
                      _nulo("P", "Sf", "N")),
                Check("ha sal retido e ha dano", lambda r: (
                    r.totals["Sa"] > ZERO and _com_dano(r)))),
    ),
    Case(
        name="so_finos",
        doc="Somente o canal dos finos. O aquifero e de agua doce, entao nada "
            "precipita, mas a drenagem e a dissolucao continuam liberando "
            "particulas.",
        off=("precipitacao_de_sal", "dano_por_sal"),
        group="isolamento",
        checks=(Check("nao ha sal em nenhuma forma", _nulo("Y", "A", "Sa")),
                Check("ha finos retidos e ha dano", lambda r: (
                    r.totals["Sf"] > ZERO and _com_dano(r)))),
    ),
    Case(
        name="sem_acoplamento",
        doc="Os dois canais ligados, mas sem a amplificacao do coeficiente de "
            "filtracao. Comparado ao caso completo, mede quanto o acoplamento "
            "acrescenta alem da soma dos dois danos.",
        off=("amplificacao_da_filtracao",),
        group="isolamento",
        checks=(Check("os dois solidos estao presentes", _positivo("Sa", "Sf")),
                Check("ha dano", _com_dano)),
    ),
)

REFERENCIA: Tuple[Case, ...] = (
    Case(
        name="sem_dano",
        doc="Toda a fisica de transporte ligada, nenhuma parcela de dano. Por "
            "mais sal e finos que se depositem, a permeabilidade tem de ficar "
            "exatamente igual a inicial. E o teste de que o dano vem so dos "
            "mecanismos de dano, e nao vaza por outro caminho.",
        off=("dano_por_sal", "dano_por_finos", "kozeny_carman"),
        group="referencia",
        checks=(Check("ha deposito de sal e de finos", _positivo("Sa", "Sf")),
                Check("e ainda assim k/k0 e identicamente 1 e o skin e nulo",
                      _sem_dano)),
    ),
    Case(
        name="equilibrio",
        doc="Cinetica de cristalizacao e de encalhe muito rapidas. Recupera o "
            "limite de precipitacao instantanea, que e a formulacao classica: "
            "o cristal e capturado praticamente onde nasce.",
        overrides={"tau_salt": 0.005, "tau_strand": 0.005},
        group="referencia",
        checks=(Check("quase todo o sal solido esta retido, nao suspenso",
                      lambda r: r.totals["A"]
                      < 0.05 * max(r.totals["Sa"], ZERO)),),
    ),
    Case(
        name="calibrado",
        doc="Caso legado completo com as constantes de equilibrio corrigidas "
            "pela auditoria de unidades (ver `chemistry/`): omega_0, c_s e c_g "
            "passam a ser de fato volumetricos, c_w e c_e ficam os do legado, "
            "e o sal depositado cai. Nao e o caso padrao, que tem tambem c_w "
            "e c_e fisicos e c_s na salmoura saturada em CO2.",
        group="referencia",
        checks=(Check("os dois solidos continuam presentes",
                      _positivo("Sa", "Sf")),
                Check("ha dano", _com_dano)),
    ),
)


# ---------------------------------------------------------------------------
# Invariantes entre casos
# ---------------------------------------------------------------------------
CROSS_CHECKS: Tuple[CrossCheck, ...] = (
    CrossCheck(
        doc="dissolver CO2 na salmoura muda a frente, mesmo sem dano",
        cases=("imiscivel", "miscivel"),
        test=lambda r: abs(r["imiscivel"].totals["C"]
                           - r["miscivel"].totals["C"]) > 1e-6),
    CrossCheck(
        doc="a evaporacao e o que cria a zona seca",
        cases=("miscivel", "secagem"),
        test=lambda r: (r["secagem"].minimum["S_l"]
                        < 0.2 * r["miscivel"].minimum["S_l"])),
    CrossCheck(
        doc="reter o sal e o que transforma precipitacao em deposito",
        cases=("sal_movel", "sal_retido"),
        test=lambda r: (r["sal_movel"].totals["Sa"] < ZERO
                        < r["sal_retido"].totals["Sa"])),
    CrossCheck(
        doc="dissolver a rocha REDUZ o dano: abrir poro compensa, e o efeito "
            "liquido da dissolucao so vira dano pelos finos que ela solta",
        cases=("sal_danoso", "rocha_dissolve"),
        test=lambda r: r["rocha_dissolve"].skin < r["sal_danoso"].skin),
    CrossCheck(
        doc="reter finos aumenta o dano em relacao ao degrau anterior",
        cases=("finos_livres", "finos_retidos"),
        test=lambda r: r["finos_retidos"].skin > r["finos_livres"].skin),
    CrossCheck(
        doc="o menisco domina o canal dos finos: ele retem uma ordem de "
            "grandeza mais do que a dissolucao sozinha libera",
        cases=("finos_retidos", "completo"),
        test=lambda r: (r["completo"].totals["Sf"]
                        > 10.0 * r["finos_retidos"].totals["Sf"])),
    CrossCheck(
        doc="o menisco e a amplificacao acrescentam dano sobre os dois canais",
        cases=("finos_retidos", "completo"),
        test=lambda r: r["completo"].skin > r["finos_retidos"].skin),
    CrossCheck(
        doc="a amplificacao do coeficiente de filtracao acrescenta dano",
        cases=("sem_acoplamento", "completo"),
        test=lambda r: r["completo"].skin > r["sem_acoplamento"].skin),
    CrossCheck(
        doc="os dois canais se COMPOEM: juntos danificam mais do que a soma "
            "dos dois isolados",
        cases=("so_sal", "so_finos", "completo"),
        test=lambda r: (r["completo"].skin
                        > r["so_sal"].skin + r["so_finos"].skin)),
    CrossCheck(
        doc="e a maior parte dessa composicao NAO vem da amplificacao de "
            "lambda: desligar b_lambda remove menos de metade do excesso "
            "sobre a soma (cerca de um terco no perfil rapido: 3,4 de 11). O "
            "resto vem da nao linearidade de k/k0 = KC(phi)/R nos dois "
            "solidos ao mesmo tempo",
        cases=("so_sal", "so_finos", "completo", "sem_acoplamento"),
        test=lambda r: (
            (r["completo"].skin - r["sem_acoplamento"].skin)
            < 0.5 * (r["completo"].skin - r["so_sal"].skin
                     - r["so_finos"].skin))),
    CrossCheck(
        doc="a cinetica rapida aproxima o flash instantaneo: menos suspensao",
        cases=("equilibrio", "completo"),
        test=lambda r: (r["equilibrio"].totals["A"] / r["equilibrio"].totals["Sa"]
                        < r["completo"].totals["A"] / r["completo"].totals["Sa"])),
    CrossCheck(
        doc="a calibracao do PHREEQC reduz o sal depositado pelo fator que a "
            "auditoria de unidades PREVE, dentro de 10%",
        cases=("calibrado", "completo"),
        test=lambda r: _bate_com_a_auditoria(
            r["completo"].totals["Sa"] / r["calibrado"].totals["Sa"])),
)


# ---------------------------------------------------------------------------
# Acesso
# ---------------------------------------------------------------------------
def calibrated_case() -> Case:
    """O caso `calibrado`, com as correcoes lidas da tabela do PHREEQC.

    Separado porque depende da tabela versionada de `chemistry/`. Falha com a
    instrucao de regeneracao em vez de rodar com os valores nao corrigidos.
    """
    from .chemistry import unit_audit

    base = next(c for c in REFERENCIA if c.name == "calibrado")
    return replace(base, overrides=dict(unit_audit().corrections()))


def all_cases(include_calibrated: bool = True) -> Tuple[Case, ...]:
    """O lote completo, em ordem de catalogo."""
    casos = list(ESCADA) + list(ISOLAMENTO)
    for c in REFERENCIA:
        if c.name == "calibrado":
            if not include_calibrated:
                continue
            try:
                c = calibrated_case()
            except Exception:
                continue          # tabela ausente: o caso nao entra no lote
        casos.append(c)
    return tuple(casos)


_POR_NOME: Dict[str, Case] = {
    c.name: c for c in list(ESCADA) + list(ISOLAMENTO) + list(REFERENCIA)}


def names() -> Tuple[str, ...]:
    return tuple(_POR_NOME)


def get(name: str) -> Case:
    if name == "calibrado":
        return calibrated_case()
    try:
        return _POR_NOME[name]
    except KeyError:
        raise KeyError(f"caso desconhecido: {name!r}\n"
                       f"disponiveis: {', '.join(_POR_NOME)}") from None


# ---------------------------------------------------------------------------
# Execucao
# ---------------------------------------------------------------------------
INVENTARIOS = ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N")
EXTREMOS = ("phi", "kappa", "S_l", "S_g", "omega", "N", "Sa", "Sf")


@dataclass(frozen=True)
class CaseResult:
    """O que um caso produziu. Dados, nunca texto."""

    case: Case
    observables: Mapping[str, float]
    totals: Mapping[str, float]        # integral de cada campo no dominio
    minimum: Mapping[str, float]
    maximum: Mapping[str, float]
    dry_front: float                   # posicao da frente de secagem
    steps: int

    @property
    def skin(self) -> float:
        return float(self.observables.get("skin_k", float("nan")))

    def summary(self) -> Dict[str, float]:
        """As grandezas que entram na tabela comparativa."""
        return {
            "skin": self.skin,
            "k_glob": float(self.observables.get("k_glob", float("nan"))),
            "kappa_min": self.minimum["kappa"],
            "Sa": self.totals["Sa"],
            "Sf": self.totals["Sf"],
            "A": self.totals["A"],
            "P": self.totals["P"],
            "D": self.totals["D"],
            "phi_max": self.maximum["phi"],
            "S_l_min": self.minimum["S_l"],
            "dry_front": self.dry_front,
            "steps": float(self.steps),
        }

    def failures(self) -> Tuple[str, ...]:
        """Invariantes do caso que NAO passaram."""
        return tuple(c.doc for c in self.case.checks if not c.test(self))


def run(case: Case, quick: bool = False, **extra) -> CaseResult:
    """Roda um caso e devolve o resultado. Importa o Firedrake sob demanda."""
    from .model import Model

    c = case.quick() if quick else case
    p = c.params(**extra)
    m = Model(p)
    m.advance_to_pvi(c.pvi)

    campos = {n: m.field(n) for n in set(INVENTARIOS) | set(EXTREMOS)}
    seco = m.x[campos["S_l"] < 2.0 * p.sl_film]
    return CaseResult(
        case=c,
        observables={k: float(v) for k, v in m.observables().items()},
        totals={n: float(campos[n].sum()) * p.dx for n in INVENTARIOS},
        minimum={n: float(campos[n].min()) for n in EXTREMOS},
        maximum={n: float(campos[n].max()) for n in EXTREMOS},
        dry_front=float(seco.max()) if seco.size else 0.0,
        steps=m.n_steps,
    )


def run_batch(cases: Optional[Sequence[Case]] = None, quick: bool = False,
              echo=None) -> Dict[str, CaseResult]:
    """Roda um lote. `echo(case, result)` recebe cada caso ao terminar."""
    alvo = tuple(cases) if cases is not None else all_cases()
    saida: Dict[str, CaseResult] = {}
    for c in alvo:
        r = run(c, quick=quick)
        saida[c.name] = r
        if echo is not None:
            echo(c, r)
    return saida


def cross_failures(resultados: Mapping[str, CaseResult]) -> Tuple[str, ...]:
    """Invariantes entre casos que nao passaram, entre as aplicaveis."""
    ruins = []
    for cc in CROSS_CHECKS:
        if all(n in resultados for n in cc.cases) and not cc.test(resultados):
            ruins.append(cc.doc)
    return tuple(ruins)
