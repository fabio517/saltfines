"""Catalogo dos mecanismos fisicos, e como desligar cada um.

Por que isto existe
-------------------
O modelo acopla oito processos. Quando o resultado surpreende, a primeira
pergunta e sempre "qual parcela esta fazendo isso?", e responde-la exige
desligar mecanismos um a um. Sem um catalogo, essa operacao vira uma colecao de
valores magicos espalhados por scripts (`beta_a=0` aqui, `use_meniscus=False`
ali) que ninguem sabe se estao completos.

Aqui cada mecanismo e um DADO com quatro coisas: o que ele e fisicamente, a lei
que o implementa, os parametros que o controlam, e os valores que o desligam por
completo. Uma unica tabela serve entao a quatro usos:

* `python -m saltfines physics` imprime o catalogo para quem chega ao projeto;
* `cases.py` compoe cenarios pedindo mecanismos pelo nome;
* `tests/test_physics.py` verifica que cada desligamento faz o que promete;
* quem quiser um problema novo le a tabela e escolhe o que ligar.

O contrato testavel
-------------------
`silences` lista os inventarios que ficam IDENTICAMENTE NULOS quando o mecanismo
e desligado. E um contrato verificado por simulacao, nao uma promessa no
comentario; o teste roda sobre o caso legado, em que esses inventarios sao
nao nulos com o mecanismo ligado. Mecanismos cujo desligamento nao zera nada trazem
`silences` vazio e explicam em `note` por que (tipicamente porque outro caminho
alimenta o mesmo campo).

`needs` registra dependencia: desligar um mecanismo desliga na pratica os que
dependem dele. `closure()` fecha essa relacao.

O que NAO e desligavel
----------------------
Dois processos nao tem interruptor, e a razao e a mesma nos dois casos: eles sao
consequencia de conservacao, nao mecanismos independentes.

* O TRANSPORTE dos cristais suspensos. Eles viajam no portador `psi_salt`, que
  e a velocidade intersticial da fase que os carrega. Nao ha como zerar isso
  sem parar o escoamento.
* A PRECIPITACAO quando a salmoura seca. Com sal presente e agua saindo, o sal
  precisa precipitar: e o balanco de massa, nao uma cinetica opcional. Por isso
  `precipitacao_de_sal` e desligado tirando o SAL (`omega_0 = 0`), e nao
  proibindo a reacao. O outro caminho e desligar a `evaporacao`, e e por isso
  que um depende do outro.
"""

from dataclasses import dataclass
from typing import Any, Dict, Iterable, Mapping, Tuple

from .parameters import Params


@dataclass(frozen=True)
class Mechanism:
    """Um processo fisico do modelo.

    name      identificador curto, usado na CLI e em `cases.py`
    title     nome legivel
    doc       o que acontece, fisicamente
    law       a expressao implementada, como aparece no codigo
    where     modulo e funcao onde mora
    knobs     parametros de `Params` que o controlam
    off       overrides que o desligam por completo; None se nao desligavel
    silences  inventarios que ficam nulos quando desligado (contrato testado)
    needs     mecanismos sem os quais este nao opera
    note      ressalva, tipicamente por que `silences` esta vazio
    """

    name: str
    title: str
    doc: str
    law: str
    where: str
    knobs: Tuple[str, ...]
    off: Mapping[str, Any] = None
    silences: Tuple[str, ...] = ()
    needs: Tuple[str, ...] = ()
    note: str = ""
    off_by_default: bool = False

    @property
    def switchable(self) -> bool:
        return self.off is not None


MECHANISMS: Tuple[Mechanism, ...] = (
    Mechanism(
        name="deslocamento",
        title="Deslocamento bifasico com fluxo fracionario",
        doc="O CO2 injetado empurra a salmoura. A frente e um choque de "
            "Buckley-Leverett, e e o substrato sobre o qual todo o resto "
            "acontece.",
        law="f = lam_g / (lam_g + lam_l), com Brooks-Corey",
        where="state.phase_state, relperm",
        knobs=("u_darcy", "visc_gas", "visc_water", "krg_max", "krw_max",
               "n_g", "n_w", "s_gr", "s_wr", "use_pressure_control",
               "pressure_ceiling"),
        off=None,
        note="nao desligavel: e o escoamento. Para um caso puramente "
             "advectivo, desligue todos os demais. Com "
             "use_pressure_control a vazao deixa de ser imposta e passa a "
             "ser limitada pela sobrepressao no poco (pressure_ceiling).",
    ),
    Mechanism(
        name="dissolucao_co2",
        title="CO2 dissolvido na salmoura",
        doc="Parte do CO2 entra na fase liquida. E o que acidifica a salmoura "
            "e, portanto, o que move a dissolucao da rocha.",
        law="chi = min(z, c_g)",
        where="state.phase_state",
        knobs=("c_g",),
        off={"c_g": 0.0},
        silences=("M", "D"),
        note="desligar tambem mata a dissolucao mineral: sem CO2 dissolvido "
             "nao ha acidificacao, e kinetics impoe c_eq = 0. E uma chave, "
             "nao um limite: para todo c_g > 0, c_eq = c_e chi / c_g vale "
             "c_e onde a salmoura esta saturada de CO2 (chi = c_g), entao "
             "reduzir c_g nao enfraquece a acidificacao, que so depende de "
             "c_e.",
    ),
    Mechanism(
        name="evaporacao",
        title="Evaporacao da agua para a fase gas (dry-out)",
        doc="O CO2 carrega agua. A agua imovel vai sendo removida, a salinidade "
            "sobe e forma-se a zona seca junto ao poco.",
        law="w_g = min(c_w, 1 - z)",
        where="state.phase_state",
        knobs=("c_w",),
        off={"c_w": 0.0},
        silences=("A", "Sa"),
        note="sem evaporacao a salmoura nunca concentra, entao nao ha "
             "precipitacao: omega permanece em omega_0 < c_s.",
    ),
    Mechanism(
        name="precipitacao_de_sal",
        title="Cristalizacao cinetica do sal",
        doc="Quando a salinidade passa da solubilidade, o excesso cristaliza "
            "com tempo de relaxacao tau_salt. No limite tau -> 0 recupera-se o "
            "flash instantaneo.",
        law="cry = max(phi (Y - c_s S_l), 0) / tau_salt",
        where="kinetics.compute_rates",
        knobs=("omega_0", "c_s", "tau_salt"),
        off={"omega_0": 0.0},
        silences=("Y", "A", "Sa"),
        needs=("evaporacao",),
        note="desligado tirando o SAL, nao proibindo a reacao: com sal presente "
             "e agua saindo, precipitar e consequencia do balanco de massa.",
    ),
    Mechanism(
        name="filtracao_de_sal",
        title="Captura dos cristais por filtracao profunda",
        doc="Os cristais suspensos sao retidos nas gargantas de poro a uma taxa "
            "proporcional ao fluxo de particulas.",
        law="lambda_salt * lam_amp * |u| * psi_salt * A",
        where="kinetics.compute_rates, funcao `captura`",
        knobs=("lambda_salt",),
        off={"lambda_salt": 0.0},
        note="nao zera Sa sozinho: o encalhe na secagem ainda deposita. "
             "Para Sa = 0 desligue tambem `encalhe`.",
    ),
    Mechanism(
        name="encalhe",
        title="Encalhe dos suspensos quando a agua seca",
        doc="O portador liquido desaparece na zona seca. O que estava suspenso "
            "nele precisa ser depositado, sob pena de ficar suspenso numa fase "
            "que ja nao existe.",
        law="phi X theta_dry / tau_strand, com theta_dry = clip(1 - S_l/sl_film)",
        where="kinetics.compute_rates, funcao `captura`",
        knobs=("use_stranding", "tau_strand", "sl_film"),
        off={"use_stranding": False},
        note="a mesma lei de captura vale para sal e finos, com peso "
             "(1 - chi_gas_*) sobre a fracao que viaja na salmoura. No caso "
             "base chi_gas_salt = 0 e chi_gas_fines = 1, logo o encalhe age "
             "integralmente sobre os cristais e nao age sobre os finos.",
    ),
    Mechanism(
        name="dissolucao_mineral",
        title="Dissolucao da rocha pela acidificacao",
        doc="A salmoura acidificada dissolve parte da rocha. Um unico termo com "
            "sinal cobre dissolucao, re-precipitacao na secagem e "
            "re-precipitacao ao encontrar agua nao acidificada.",
        law="r_d = (c_eq S_l - M) phi / (eps_diss gamma_diss), c_eq = c_e chi/c_g",
        where="kinetics.compute_rates",
        knobs=("c_e", "eps_diss", "gamma_diss", "phi_max_ratio"),
        off={"c_e": 0.0},
        silences=("M", "D"),
        needs=("dissolucao_co2",),
    ),
    Mechanism(
        name="liberacao_de_finos",
        title="Liberacao de finos pela dissolucao",
        doc="Dissolver a matriz solta as particulas que ela cimentava. So a "
            "parte positiva da taxa libera: re-precipitar nao reabsorve finos.",
        law="alpha_diss * max(r_d, 0)",
        where="kinetics.compute_rates",
        knobs=("alpha_diss",),
        off={"alpha_diss": 0.0},
        needs=("dissolucao_mineral",),
        note="nao zera P sozinho: o destacamento por menisco ainda libera.",
    ),
    Mechanism(
        name="inventario_de_finos",
        title="Finos aderidos a rocha",
        doc="O estoque de particulas que ja estao no poro, aderidas ao grao, "
            "esperando uma causa para se soltar. E uma incognita conservada, o "
            "que impede qualquer caminho de liberar mais do que existe.",
        law="N(0) = sigma_ai",
        where="equations.EQUATIONS, linha N",
        knobs=("sigma_ai",),
        off={"sigma_ai": 0.0},
        silences=("N",),
    ),
    Mechanism(
        name="destacamento_por_menisco",
        title="Destacamento por menisco (funcao de retencao maxima)",
        doc="O avanco da drenagem faz o menisco varrer a superficie do grao e "
            "arrancar os finos aderidos. A retencao maxima admissivel cai com a "
            "saturacao de gas e o excedente e liberado.",
        law="detach = max(N - sigma_ai (1 - s^b_mrf), 0) / tau_men",
        where="kinetics.compute_rates",
        knobs=("use_meniscus", "b_mrf", "tau_men", "sigma_ai"),
        off={"use_meniscus": False},
        needs=("inventario_de_finos",),
        note="desligado, N permanece em sigma_ai: o inventario fica intacto em "
             "vez de inexistente.",
    ),
    Mechanism(
        name="filtracao_de_finos",
        title="Captura dos finos por filtracao profunda",
        doc="Mesma lei dos cristais, com o seu proprio coeficiente. E o canal "
            "classico de dano por migracao de finos.",
        law="lambda_fines * lam_amp * |u| * psi_fines * P",
        where="kinetics.compute_rates, funcao `captura`",
        knobs=("lambda_fines",),
        off={"lambda_fines": 0.0},
        note="nao zera Sf sozinho: o encalhe ainda deposita.",
    ),
    Mechanism(
        name="arraste_pelo_gas",
        title="Arraste dos finos pela fase gas",
        doc="Ao contrario dos cristais de sal, os finos continuam se movendo "
            "onde a agua ja secou, porque o gas os carrega. Sem isso eles "
            "parariam junto com a agua e nao alcancariam a zona seca.",
        law="psi_fines = (1 - chi_gas_fines) psi_l + chi_gas_fines psi_g",
        where="state.phase_state",
        knobs=("chi_gas_fines", "chi_gas_salt"),
        off={"chi_gas_fines": 0.0},
    ),
    Mechanism(
        name="amplificacao_da_filtracao",
        title="Amplificacao do coeficiente de filtracao",
        doc="O solido ja retido estreita as gargantas e aumenta a probabilidade "
            "de captura do que vem depois. E o acoplamento que faz os dois "
            "canais de dano se comporem em vez de apenas somarem.",
        law="lam_amp = 1 + b_lambda (Sa + Sf) / phi0",
        where="kinetics.compute_rates",
        knobs=("b_lambda",),
        off={"b_lambda": 0.0},
    ),
    Mechanism(
        name="dano_por_sal",
        title="Bloqueio de gargantas pelo sal retido",
        doc="O sal depositado reduz a permeabilidade alem do que a perda de "
            "porosidade explica.",
        law="R = 1 + beta_a Sa + beta_f Sf",
        where="state.phase_state, observables.permeability_ratio",
        knobs=("beta_a",),
        off={"beta_a": 0.0},
    ),
    Mechanism(
        name="dano_por_finos",
        title="Bloqueio de gargantas pelos finos retidos",
        doc="Mesma forma, com o seu proprio coeficiente.",
        law="R = 1 + beta_a Sa + beta_f Sf",
        where="state.phase_state, observables.permeability_ratio",
        knobs=("beta_f",),
        off={"beta_f": 0.0},
    ),
    Mechanism(
        name="kozeny_carman",
        title="Dano pela reducao de porosidade",
        doc="A parcela do dano que a propria perda de espaco poroso explica, "
            "sem parametro livre. Desligada, k/k0 responde so ao bloqueio de "
            "gargantas, o que permite separar as duas contribuicoes.",
        law="(phi/phi0)^n_kc [(1-phi0)/(1-phi)]^2",
        where="observables.permeability_ratio",
        knobs=("use_kozeny_carman", "n_kc"),
        off={"use_kozeny_carman": False},
    ),
    Mechanism(
        name="dano_seletivo_ao_gas",
        title="Parcela do dano que recai sobre krg",
        doc="Reparte a resistencia entre a permeabilidade absoluta e a "
            "permeabilidade relativa ao gas. Os expoentes somam um, de modo que "
            "a resistencia total vista pelo gas nao depende da reparticao.",
        law="krg_eff = krg / R^chi_d,  k/k0 = KC / R^(1-chi_d)",
        where="state.phase_state, observables.permeability_ratio",
        knobs=("gas_damage_split",),
        off={"gas_damage_split": 0.0},
        off_by_default=True,
        note="ja desligado no caso base (chi_d = 0): todo o dano recai sobre a "
             "permeabilidade absoluta.",
    ),
)

BY_NAME: Dict[str, Mechanism] = {m.name: m for m in MECHANISMS}
SWITCHABLE: Tuple[str, ...] = tuple(m.name for m in MECHANISMS if m.switchable)


# ---------------------------------------------------------------------------
def get(name: str) -> Mechanism:
    """Busca por nome, com mensagem util quando erra."""
    try:
        return BY_NAME[name]
    except KeyError:
        raise KeyError(
            f"mecanismo desconhecido: {name!r}\n"
            f"disponiveis: {', '.join(sorted(BY_NAME))}") from None


def closure(names: Iterable[str]) -> Tuple[str, ...]:
    """Fecha o conjunto sob `needs`: desligar X desliga quem depende de X.

    Devolve em ordem de catalogo, para que a saida seja estavel.
    """
    alvo = {get(n).name for n in names}
    mudou = True
    while mudou:
        mudou = False
        for m in MECHANISMS:
            if m.name not in alvo and any(d in alvo for d in m.needs):
                alvo.add(m.name)
                mudou = True
    return tuple(m.name for m in MECHANISMS if m.name in alvo)


def disable(*names: str) -> Dict[str, Any]:
    """Overrides de `Params` que desligam os mecanismos pedidos.

    Nao aplica `closure`: desligar `dissolucao_mineral` ja anula na pratica a
    `liberacao_de_finos`, e forcar `alpha_diss = 0` por cima apenas esconderia
    do usuario o que ele de fato pediu. Use `closure()` para RELATAR o efeito.

    Levanta se dois mecanismos discordarem sobre o mesmo parametro, situacao que
    nao ocorre no catalogo atual mas que uma adicao futura poderia criar.
    """
    saida: Dict[str, Any] = {}
    origem: Dict[str, str] = {}
    for nome in names:
        m = get(nome)
        if not m.switchable:
            raise ValueError(
                f"mecanismo {m.name!r} nao e desligavel: {m.note or m.doc}")
        for chave, valor in m.off.items():
            if chave in saida and saida[chave] != valor:
                raise ValueError(
                    f"conflito em {chave!r}: {origem[chave]} pede "
                    f"{saida[chave]!r}, {m.name} pede {valor!r}")
            saida[chave] = valor
            origem[chave] = m.name
    return saida


def is_off(m: Mechanism, p: Params) -> bool:
    """O mecanismo esta desligado neste `Params`?"""
    if not m.switchable:
        return False
    return all(getattr(p, chave) == valor for chave, valor in m.off.items())


def active(p: Params) -> Tuple[str, ...]:
    """Mecanismos ligados num dado `Params`, em ordem de catalogo."""
    return tuple(m.name for m in MECHANISMS if not is_off(m, p))


def inactive(p: Params) -> Tuple[str, ...]:
    return tuple(m.name for m in MECHANISMS if is_off(m, p))


def silenced_fields(names: Iterable[str]) -> Tuple[str, ...]:
    """Inventarios que devem zerar ao desligar os mecanismos pedidos."""
    campos = set()
    for n in closure(names):
        campos.update(get(n).silences)
    return tuple(sorted(campos))


def only(*keep: str) -> Dict[str, Any]:
    """Overrides que deixam ligados SOMENTE os mecanismos pedidos.

    Atalho para casos de isolamento: `only("evaporacao",
    "precipitacao_de_sal", "encalhe", "dano_por_sal")` da um caso em que o
    unico dano vem do sal.
    """
    manter = {get(n).name for n in keep}
    desligar = [m.name for m in MECHANISMS
                if m.switchable and not m.off_by_default
                and m.name not in manter]
    return disable(*desligar)


def catalogue() -> Tuple[Mechanism, ...]:
    """O catalogo completo, para relatorios."""
    return MECHANISMS
