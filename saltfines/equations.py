"""As leis de conservacao, declaradas como tabela, e o residuo que as monta.

O sistema tem nove equacoes com tres estruturas apenas:

    campo | acumulacao | fluxo             | fonte
    ------+------------+-------------------+------------------------------
    C     | phi C      | u F_C             | 0
    Y     | phi Y      | u psi_l   Y       | -cry + dis_susp + dis_ret
    A     | phi A      | u psi_salt  A     | +cry - dis_susp - ret_salt
    M     | phi M      | u psi_l   M       | +solute_source
    P     | phi P      | u psi_fines P     | +fines_release + detach - ret_fines
    Sa    | Sa         | (imovel)          | +ret_salt - dis_ret
    Sf    | Sf         | (imovel)          | +ret_fines
    D     | D          | (imovel)          | +dissolution
    N     | N          | (imovel)          | -detach

Escrever isso como uma TABELA em vez de nove blocos de residuo quase iguais tem
tres consequencias praticas. Um erro de sinal fica visivel na leitura, porque
as fontes aparecem lado a lado. Acrescentar uma especie (um segundo mineral,
um tracador) e acrescentar uma linha. E os balancos de massa de
`observables.py` sao derivados desta mesma tabela, de modo que nao ha como o
diagnostico e o residuo discordarem.

A soma das fontes das linhas Y, A e Sa e identicamente nula, o que faz do sal
uma quantidade conservada por construcao. O mesmo vale para P, Sf e N a menos
de `fines_release`, que e a unica entrada externa de finos.
"""

from dataclasses import dataclass
from typing import Any, Callable, Mapping, Optional, Tuple

import firedrake as fd

from .kinetics import Rates, compute_rates
from .parameters import Params
from .state import Constants, State, phase_state, porosity_of
from .uflutils import upwind, upwind_selector

# Piso das escalas de referencia do Newton, para que um parametro anulado
# (por exemplo sigma_ai = 0) nao gere divisao por zero.
_ESCALA_MIN = 1.0e-6


@dataclass(frozen=True)
class Equation:
    """Uma lei de conservacao.

    field        nome do campo, tambem usado no espaco misto e nas saidas
    accumulation "pore" para `phi X` (concentracoes por volume poroso) ou
                 "bulk" para `X` (solidos retidos, ja por volume total)
    carrier      atributo de `State` que transporta a especie; None se imovel
    flux         atributo de `State` com o fluxo fracionario ja pronto,
                 usado apenas pelo CO2, cujo fluxo nao e do tipo portador x
                 concentracao
    inlet        valor do fluxo fracionario imposto no contorno de entrada
    source       soma de taxas nomeadas de `Rates`; None quando nao ha fonte
    scale        divisor do residuo, da ordem de grandeza esperada do campo
    initial      valor inicial uniforme
    """

    field: str
    doc: str
    accumulation: str
    scale: Callable[[Params], float]
    initial: Callable[[Params], float] = lambda p: 0.0
    carrier: Optional[str] = None
    flux: Optional[str] = None
    inlet: Callable[[Params], float] = lambda p: 0.0
    source: Optional[Callable[[Rates], Any]] = None

    @property
    def transported(self) -> bool:
        return self.carrier is not None or self.flux is not None

    def flux_expr(self, st: State, fields: Mapping[str, Any]):
        """Fluxo fracionario da especie, avaliado no estado dado."""
        if self.flux is not None:
            return getattr(st, self.flux)
        return getattr(st, self.carrier) * fields[self.field]


EQUATIONS: Tuple[Equation, ...] = (
    Equation(
        "C", "CO2 total (dissolvido + gasoso), por volume poroso",
        accumulation="pore", flux="F_C",
        inlet=lambda p: p.c_inlet,
        scale=lambda p: 1.0,
    ),
    Equation(
        "Y", "sal dissolvido, por volume poroso",
        accumulation="pore", carrier="psi_l",
        initial=lambda p: p.omega_0,
        scale=lambda p: max(p.omega_0, 1.0e-3),
        source=lambda r: -r.cry + r.dis_susp + r.dis_ret,
    ),
    Equation(
        "A", "cristais de sal em suspensao, por volume poroso",
        accumulation="pore", carrier="psi_salt",
        scale=lambda p: max(p.omega_0, 1.0e-3),
        source=lambda r: r.cry - r.dis_susp - r.ret_salt,
    ),
    Equation(
        "M", "mineral dissolvido, por volume poroso",
        accumulation="pore", carrier="psi_l",
        scale=lambda p: max(p.c_e, _ESCALA_MIN),
        source=lambda r: r.solute_source,
    ),
    Equation(
        "P", "finos em suspensao, por volume poroso",
        accumulation="pore", carrier="psi_fines",
        scale=lambda p: max(p.alpha_diss * p.c_e, _ESCALA_MIN),
        source=lambda r: r.fines_release + r.detach - r.ret_fines,
    ),
    Equation(
        "Sa", "sal cristalizado retido, por volume total",
        accumulation="bulk",
        scale=lambda p: max(p.porosidade * p.omega_0, 1.0e-4),
        source=lambda r: r.ret_salt - r.dis_ret,
    ),
    Equation(
        "Sf", "finos retidos, por volume total",
        accumulation="bulk",
        scale=lambda p: max(p.sigma_ai, 1.0e-4),
        source=lambda r: r.ret_fines,
    ),
    Equation(
        "D", "volume de poro criado por dissolucao, por volume total",
        accumulation="bulk",
        scale=lambda p: max(p.phi_max - p.porosidade, 1.0e-4),
        source=lambda r: r.dissolution,
    ),
    Equation(
        "N", "finos ainda aderidos a rocha, por volume total",
        accumulation="bulk",
        initial=lambda p: p.sigma_ai,
        scale=lambda p: max(p.sigma_ai, 1.0e-4),
        source=lambda r: -r.detach,
    ),
)

FIELD_NAMES: Tuple[str, ...] = tuple(eq.field for eq in EQUATIONS)
BY_NAME = {eq.field: eq for eq in EQUATIONS}


def build_residual(Z, Z_old, W, mesh, dt, p: Params, k: Constants, flow=None):
    """Residuo totalmente implicito do sistema, em volumes finitos DG0.

    Para cada celula e cada campo X,

        [ (a X)^{n+1} - (a X)^n ] |K| / dt
            + soma_facetas [ u G_X(estado a montante) n ]^{n+1}
            - S_X^{n+1} |K|   =   0,

    com `a` igual a `phi` ou a 1 conforme a acumulacao. A avaliacao dos
    fechamentos no estado A MONTANTE (e nao apenas da concentracao) e o que
    torna o esquema um upwind de composicao, estavel nas frentes.

    Cada equacao e dividida pela sua escala de referencia. Sem isso a norma do
    Newton fica dominada pelo CO2, que e O(1), e o criterio de convergencia
    fica cego aos finos, que sao O(1e-3).

    `flow` fornece a velocidade total; omitido, usa a velocidade uniforme de
    `Params`. O tratamento do contorno e o mesmo em qualquer dimensao: onde
    u.n < 0 impoe-se a composicao injetada, onde u.n > 0 sai o estado interno,
    e numa parede impermeavel u.n = 0 anula os dois termos sem precisar de
    marcador.

    Devolve (residuo, estado de celula, taxas) porque os diagnosticos precisam
    das MESMAS expressoes usadas aqui.
    """
    from .flow import uniform_flow

    flow = flow if flow is not None else uniform_flow(p)
    tests = fd.TestFunctions(W)
    cur = dict(zip(FIELD_NAMES, fd.split(Z)))
    old = dict(zip(FIELD_NAMES, fd.split(Z_old)))

    st = phase_state(cur, k)
    phi, phi_old = st.phi, porosity_of(old, k)
    rates = compute_rates(cur, st, p, k, speed=flow.speed)

    un = fd.dot(flow.velocity, fd.FacetNormal(mesh))
    selector = upwind_selector(un)
    cur_up = {n: upwind(x, selector) for n, x in cur.items()}
    st_up = phase_state(cur_up, k)
    inflow = fd.lt(un, 0.0)

    residuo = None
    for eq, v in zip(EQUATIONS, tests):
        X, X_old = cur[eq.field], old[eq.field]
        if eq.accumulation == "pore":
            acumulacao = phi * X - phi_old * X_old
        else:
            acumulacao = X - X_old
        forma = acumulacao / dt * v * fd.dx

        if eq.transported:
            g_cell = eq.flux_expr(st, cur)
            g_up = eq.flux_expr(st_up, cur_up)
            entrada = fd.Constant(eq.inlet(p))
            forma += (g_up * un("+") * fd.jump(v) * fd.dS
                      + fd.conditional(inflow, entrada * un * v,
                                       g_cell * un * v) * fd.ds)

        if eq.source is not None:
            forma -= eq.source(rates) * v * fd.dx

        forma = fd.Constant(1.0 / eq.scale(p)) * forma
        residuo = forma if residuo is None else residuo + forma

    return residuo, st, rates
