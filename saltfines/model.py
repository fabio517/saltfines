"""O modelo: malha, espacos, solver nao linear e marcha adaptativa."""

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import firedrake as fd
import numpy as np

from .equations import EQUATIONS, FIELD_NAMES, build_residual
from .flow import uniform_flow
from .observables import BALANCES, Diagnostics
from .parameters import Params
from .state import Constants
from .uflutils import geometric_dimension

try:                                  # Firedrake >= 2023
    from firedrake.exceptions import ConvergenceError
except ImportError:                   # pragma: no cover
    ConvergenceError = Exception


# Newton semisuave amortecido + LU direto. Em 1D o sistema e estreitamente
# bandado e a fatoracao e barata, entao nao ha razao para um solver iterativo.
# `snes_stol = 0` desativa a convergencia por tamanho de passo: sem isso uma
# busca linear estagnada e reportada como sucesso e o passo e aceito com
# residuo grande.
SOLVER_PARAMETERS = {
    "snes_type": "newtonls",
    "snes_linesearch_type": "bt",
    "snes_max_it": 40,
    "snes_rtol": 1.0e-9,
    "snes_atol": 1.0e-11,
    "snes_stol": 0.0,
    "ksp_type": "preonly",
    "pc_type": "lu",
    "mat_type": "aij",
}

# Controlador de passo: fator de crescimento apos sucesso e de corte apos
# falha. A subida e deliberadamente lenta porque o custo de um corte e uma
# fatoracao LU inteira perdida.
_CRESCIMENTO = 1.4
_CORTE = 0.5


@dataclass(frozen=True)
class LengthScale:
    """Uma escala de comprimento imposta pela cinetica."""

    name: str
    length: float
    cells: float
    limiting: bool      # se controla um transporte e portanto exige malha
    note: str = ""


class Model:
    """Estado, solver e diagnosticos de um caso.

    Uso tipico:

        m = Model(Params())                    # caso padrao
        m.advance_to(10.0 / m.p.pvi_scale)     # 10 PVI, o horizonte dele
        print(m.observables()["skin_k"])
    """

    def __init__(self, p: Params, mesh=None, flow=None):
        self.p = p
        self.mesh = (mesh if mesh is not None
                     else fd.IntervalMesh(p.mesh_cells, p.domain_length))
        self.V = fd.FunctionSpace(self.mesh, "DG", 0)
        self.W = fd.MixedFunctionSpace([self.V] * len(EQUATIONS))
        self.k = Constants.from_params(p)
        self.flow = flow if flow is not None else uniform_flow(p)

        if geometric_dimension(self.mesh) == 1:
            xs = fd.Function(self.V).interpolate(
                fd.SpatialCoordinate(self.mesh)[0])
            self.x = xs.dat.data_ro.copy()
            self.order = np.argsort(self.x)   # celulas em ordem de x, p/ plotar
        else:
            self.x = self.order = None

        # --- estado e condicao inicial, lidos da tabela de equacoes ---------
        self.Z = fd.Function(self.W, name="estado")
        self.Z_old = fd.Function(self.W)
        for i, eq in enumerate(EQUATIONS):
            valor = eq.initial(p)
            if valor != 0.0:
                self.Z.sub(i).assign(fd.Constant(valor))
        self.Z_old.assign(self.Z)

        # --- residuo e solver ------------------------------------------------
        self.dt = fd.Constant(p.dt_init)
        residuo, self.state, self.rates = build_residual(
            self.Z, self.Z_old, self.W, self.mesh, self.dt, p, self.k,
            flow=self.flow)
        problema = fd.NonlinearVariationalProblem(residuo, self.Z)
        self.solver = fd.NonlinearVariationalSolver(
            problema, solver_parameters=dict(SOLVER_PARAMETERS))

        # --- diagnosticos e acumuladores -------------------------------------
        self.diag = Diagnostics(self.Z, self.mesh, p, self.k,
                                self.state, self.rates, flow=self.flow)
        self._accum: Dict[str, float] = {n: 0.0
                                         for n in self.diag.flux_names()}
        self._inv0: Dict[str, float] = {n: self.diag.assemble(n)
                                        for n in self.diag.inventory_names()}
        self._dp0 = (self.diag.assemble("dp")
                     if "dp" in self.diag.forms else 1.0)

        # --- controle de injecao ---------------------------------------------
        # `u_nominal` e a vazao imposta, ou o teto dela com controle por
        # pressao; `u` e a do passo corrente. O PVI e acumulado passo a passo
        # porque, com u variavel, deixa de ser proporcional a t.
        self.u_nominal = p.u_darcy
        self.u = p.u_darcy
        self._pvi = 0.0
        if p.use_pressure_control and (self.flow.u_constant is None
                                       or "skin_ap" not in self.diag.forms):
            raise NotImplementedError(
                "use_pressure_control so esta implementado no modelo 1D com "
                "velocidade uniforme: no five-spot a vazao do poco vem do "
                "solver de Darcy")

        self.t = 0.0
        self.dt_next = p.dt_init
        self.n_steps = 0
        self.n_cuts = 0

    # ------------------------------------------------------------- marcha
    def step(self, dt_target: Optional[float] = None) -> float:
        """Um passo implicito. Devolve o dt efetivamente aceito.

        Falha do Newton nao aborta: o estado e restaurado, o passo e cortado
        pela metade e a tentativa se repete ate `dt_min`.
        """
        p = self.p
        dt = float(dt_target if dt_target is not None else self.dt_next)
        dt = min(max(dt, p.dt_min), p.dt_max)
        cortou = False
        self._update_flow()

        while True:
            self.dt.assign(dt)
            try:
                self.solver.solve()
                break
            except ConvergenceError:
                self.n_cuts += 1
                cortou = True
                self.Z.assign(self.Z_old)          # descarta a tentativa
                dt *= _CORTE
                if dt < p.dt_min:
                    raise RuntimeError(
                        f"Newton falhou com dt < dt_min em t = {self.t:g}")

        # O controlador cresce a partir do SEU proprio estado: um passo curto
        # pedido apenas para fechar um alvo de amostragem nao deve rebaixar a
        # cadencia. Uma falha, sim, adota o passo reduzido.
        self.dt_next = dt if cortou else min(_CRESCIMENTO * self.dt_next,
                                             p.dt_max)

        for nome in self._accum:
            self._accum[nome] += dt * self.diag.assemble(nome)
        self.Z_old.assign(self.Z)
        self.t += dt
        self._pvi += self.u * dt / (p.porosidade * p.domain_length)
        self.n_steps += 1
        return dt

    def _update_flow(self) -> None:
        """Gancho chamado antes de cada passo.

        Com vazao imposta (o padrao) a velocidade do modelo 1D e prescrita e
        nao ha o que fazer. Com `use_pressure_control`, a condicao de entrada
        passa de vazao imposta a pressao limitada: u e a maior velocidade que
        mantem a sobrepressao relativa no poco, (u/u_nom) RD_ap, abaixo do
        teto Pi,

            u = min(u_nom, u_nom Pi / RD_ap),

        com RD_ap do estado no inicio do passo. O acoplamento e defasado: u
        fica constante durante o passo, e a sobrepressao ao fim dele pode
        passar do teto pelo que RD_ap cresceu no passo, um erro O(dt). As
        equacoes do transporte nao mudam; so o valor de u que elas leem.

        O modelo five-spot sobrescreve este metodo para reresolver a pressao
        com o dano corrente, que e o acoplamento de duas vias entre dano e
        escoamento.
        """
        if not self.p.use_pressure_control:
            return
        rd = self.diag.apparent_damage_ratio()
        if not rd > 0.0:
            raise RuntimeError(f"RD_ap = {rd:g} <= 0 em t = {self.t:g}: o teto "
                               "de pressao nao tem sentido nesse estado")
        u = min(self.u_nominal, self.u_nominal * self.p.pressure_ceiling / rd)
        if u != self.u:
            self.u = u
            self.flow.u_constant.assign(u)
            self.flow.speed.assign(abs(u))

    def advance_to(self, t_end: float) -> None:
        """Marcha ate t_end sem gerar um ultimo passo degenerado."""
        eps = max(self.p.dt_min, 1.0e-12 * max(1.0, abs(t_end)))
        while t_end - self.t > eps:
            restante, dt = t_end - self.t, self.dt_next
            if restante <= 1.05 * dt:
                dt = restante           # cabe em um passo: fecha o alvo
            elif restante < 2.0 * dt:
                dt = 0.5 * restante     # dois passos iguais, sem sobra
            self.step(dt)

    def advance_to_pvi(self, pvi: float) -> None:
        """Idem, com o alvo em volumes porosos injetados.

        Com controle por pressao a relacao entre tempo e PVI so e conhecida
        passo a passo: cada passo e dimensionado com a velocidade que vai
        usar, e o ultimo fecha o alvo em PVI, nao em tempo.
        """
        if not self.p.use_pressure_control:
            self.advance_to(pvi / self.p.pvi_scale)
            return
        por_tempo = 1.0 / (self.p.porosidade * self.p.domain_length)
        eps = max(self.p.dt_min * self.u_nominal * por_tempo,
                  1.0e-12 * max(1.0, abs(pvi)))
        while pvi - self._pvi > eps:
            self._update_flow()            # u do proximo passo
            restante = (pvi - self._pvi) / (self.u * por_tempo)
            dt = self.dt_next
            if restante <= 1.05 * dt:
                dt = restante              # cabe em um passo: fecha o alvo
            elif restante < 2.0 * dt:
                dt = 0.5 * restante        # dois passos iguais, sem sobra
            self.step(dt)

    @property
    def pvi(self) -> float:
        """Volumes porosos injetados ate o instante corrente.

        Com vazao imposta e t u/(phi0 L), exatamente como sempre foi; com
        controle por pressao, a integral de u dt acumulada a cada passo.
        """
        if self.p.use_pressure_control:
            return self._pvi
        return self.t * self.p.pvi_scale

    # -------------------------------------------------------- diagnosticos
    def balance_errors(self) -> Dict[str, float]:
        """Erro relativo de cada inventario conservado.

        Sal e finos devem fechar na precisao da maquina, porque a conservacao e
        uma propriedade do sistema discreto. A agua nao fecha: o seu defeito
        mede a hipotese de velocidade total uniforme (H3).
        """
        erros = {}
        for nome in ("water",) + tuple(b.name for b in BALANCES):
            inv = self.diag.assemble(f"inv_{nome}")
            saida = self._accum.get(f"out_{nome}", 0.0)
            fonte = self._accum.get(f"src_{nome}", 0.0)
            inv0 = self._inv0[f"inv_{nome}"]
            erros[f"{nome}_err"] = (inv + saida - fonte - inv0) / max(abs(inv0),
                                                                      1.0e-30)
        return erros

    def observables(self) -> Dict[str, float]:
        """Indicadores de injetividade e erros de balanco.

        No modelo 1D vem tambem `u_ratio`, a vazao do ultimo passo sobre a
        nominal, e `p_ratio`, a sobrepressao relativa no poco, u_ratio RD_ap,
        que o controle por pressao mantem no teto. Com vazao imposta,
        u_ratio = 1 e p_ratio = RD_ap. `J` e `RD_ap` continuam medidas por
        unidade de vazao.
        """
        obs = {**self.diag.injectivity(self.t, self._dp0),
               **self.balance_errors()}
        if self.p.use_pressure_control:
            obs["pvi"] = self._pvi
        if self.flow.u_constant is not None:
            obs["u_ratio"] = (self.u / self.u_nominal if self.u_nominal
                              else 1.0)
            if "RD_ap" in obs:
                obs["p_ratio"] = obs["u_ratio"] * obs["RD_ap"]
        return obs

    def field(self, name: str) -> np.ndarray:
        """Campo interpolado em DG0, na ordem natural das celulas."""
        f = fd.Function(self.V).interpolate(self.diag.expr[name])
        return f.dat.data_ro.copy()

    def profile(self, *names: str) -> Dict[str, np.ndarray]:
        """Campos ordenados por x, prontos para plotar."""
        saida = {"x": self.x[self.order]}
        saida.update({n: self.field(n)[self.order] for n in names})
        return saida

    # ---------------------------------------------------- resolucao exigida
    def length_scales(self) -> Tuple[LengthScale, ...]:
        """Escalas de comprimento que a cinetica impoe a malha.

        E a diferenca numerica mais importante em relacao a uma formulacao com
        precipitacao instantanea: la nao havia escala propria e bastava
        resolver as frentes. Aqui cada cinetica define uma distancia percorrida
        antes de reagir ou de ser capturada, e a malha precisa resolve-la
        (regra pratica dx <= l/5) ou os observaveis convergem de forma nao
        monotona, porque a media harmonica e dominada pela zona seca, que e
        justamente onde essas escalas vivem.
        """
        p = self.p
        dx = p.dx
        v = abs(p.u_darcy) / p.porosidade          # velocidade intersticial
        bruto = (
            ("cristalizacao   u tau_s/phi0", v * p.tau_salt, True, ""),
            ("filtracao sal          1/lam", 1.0 / max(p.lambda_salt, 1e-30),
             True, ""),
            ("filtracao finos        1/lam", 1.0 / max(p.lambda_fines, 1e-30),
             True, ""),
            ("dissolucao  u eps gamma/phi0", v * p.eps_diss * p.gamma_diss,
             True, ""),
            # tau_men nao limita a malha: e a regularizacao de um fechamento de
            # equilibrio (a MRF vale instantaneamente) e no limite tau_men -> 0
            # a fonte vira um delta na frente, que o upwind absorve.
            ("destacamento  u tau_men/phi0", v * p.tau_men, False,
             "regularizacao, nao limita"),
        )
        return tuple(LengthScale(n, l, l / dx, lim, nota)
                     for n, l, lim, nota in bruto)

    def limiting_scale(self) -> LengthScale:
        return min((s for s in self.length_scales() if s.limiting),
                   key=lambda s: s.cells)

    def cells_recommended(self, min_cells: float = 5.0) -> int:
        """Malha minima para que a escala limitante tenha `min_cells` celulas."""
        s = self.limiting_scale()
        return int(np.ceil(self.p.domain_length * min_cells / s.length))
