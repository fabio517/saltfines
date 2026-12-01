"""Campo de velocidade total: uniforme (1D) ou Darcy misto (2D).

O transporte so precisa de duas coisas do escoamento: o vetor velocidade, que
entra nos fluxos, e o modulo da velocidade, que entra na lei de filtracao. Um
`Flow` empacota as duas e permite que o mesmo residuo sirva ao caso 1D com
velocidade prescrita e ao five-spot, onde a velocidade vem de um solver de
pressao e MUDA a cada passo porque o dano realimenta a permeabilidade.

Para o caso 2D a pressao e resolvida na formulacao MISTA (Raviart-Thomas para a
velocidade, DG0 para a pressao). A escolha nao e estetica: o fluxo normal nas
facetas fica exatamente conservativo, e sem isso o transporte DG0 perderia a
conservacao na precisao da maquina que o modelo 1D garante. Uma velocidade
obtida por diferenciacao de uma pressao continua nao teria essa propriedade.
"""

from dataclasses import dataclass
from typing import Any, Optional

import firedrake as fd

from .parameters import Params


@dataclass(frozen=True)
class Flow:
    """Velocidade total vista pelo transporte.

    `u_constant` e o `Constant` da velocidade uniforme do modelo 1D, exposto
    para que o controle por pressao reatribua u a cada passo sem remontar o
    residuo. Em 2D a velocidade vem do solver de Darcy e o campo fica None.
    """

    velocity: Any        # vetor UFL (constante ou Function em RT)
    speed: Any           # |u|, escalar UFL
    u_constant: Any = None   # Constant de u no 1D; None quando u vem de Darcy


def uniform_flow(p: Params) -> Flow:
    """Velocidade uniforme no sentido +x, usada pelo modelo 1D.

    O grafo UFL e o de sempre: um `Constant` dentro do vetor velocidade e
    outro no modulo. A unica novidade e guardar a referencia ao primeiro, para
    que o controle por pressao mude o valor sem recompilar nada.
    """
    u = fd.Constant(p.u_darcy)
    return Flow(velocity=fd.as_vector([u]),
                speed=fd.Constant(abs(p.u_darcy)), u_constant=u)


class MixedDarcy:
    """Pressao e velocidade total num dominio 2D com poco injetor e produtor.

    Resolve, na forma mista,

        K^{-1} u + grad p = 0 ,      div u = 0 ,      K = k0 kappa lambda_t

    com vazao imposta no injetor (essencial sobre u.n), pressao imposta no
    produtor (natural) e parede impermeavel. A mobilidade `lambda_t` e o dano
    `kappa` sao expressoes UFL do estado do transporte, o que fecha o
    acoplamento de duas vias: o dano altera o campo de velocidade, que por sua
    vez transporta o dano.

    A amplitude do campo imposto no injetor e CALIBRADA numericamente para que
    a vazao discreta seja exatamente `rate`. Interpolar o campo radial
    analitico nas facetas retas da malha daria uma vazao alguns decimos de por
    cento menor, e esse erro apareceria depois como desbalanco de massa.
    """

    def __init__(self, mesh, rate: float, well_radius: float,
                 inlet_id: int = 1, outlet_id: int = 2, wall_id: int = 3,
                 inlet_center=(0.0, 0.0), outlet_pressure: float = 0.0,
                 solver_parameters: Optional[dict] = None):
        self.mesh = mesh
        self.rate = rate
        self.ids = (inlet_id, outlet_id, wall_id)

        x = fd.SpatialCoordinate(mesh)
        self.n = fd.FacetNormal(mesh)
        centro = fd.as_vector([fd.Constant(c) for c in inlet_center])
        # campo radial saindo do centro do poco: na parede do poco o seu
        # oposto e a normal externa do dominio, logo u.n < 0 (entrada)
        radial = (fd.as_vector([x[0], x[1]]) - centro) / fd.Constant(well_radius)

        V = fd.FunctionSpace(mesh, "BDM", 1)
        P = fd.FunctionSpace(mesh, "DG", 0)
        self.W = V * P
        self.state = fd.Function(self.W, name="darcy")
        self.velocity, self.pressure = self.state.subfunctions
        self.velocity.rename("velocidade")
        self.pressure.rename("pressao")
        # O modulo da velocidade entra na lei de filtracao. Guarda-lo como
        # Function DG0, e nao como expressao sqrt(u.u), mantem o residuo
        # polinomial: a raiz elevaria o grau de quadratura estimado a 12 e
        # encareceria cada montagem sem ganho algum num modelo DG0.
        self.speed = fd.Function(P, name="modulo_velocidade")

        # calibracao da amplitude
        prova = fd.Function(V)
        fd.DirichletBC(V, radial, inlet_id).apply(prova)
        vazao_unitaria = -fd.assemble(fd.dot(prova, self.n) * fd.ds(inlet_id))
        if abs(vazao_unitaria) < 1.0e-14:
            raise RuntimeError("campo do injetor com vazao nula: verifique "
                               "inlet_center, well_radius e o marcador")
        self.amplitude = rate / vazao_unitaria

        self._bcs = [
            fd.DirichletBC(self.W.sub(0), self.amplitude * radial, inlet_id),
            fd.DirichletBC(self.W.sub(0), fd.as_vector([fd.Constant(0.0)] * 2),
                           wall_id),
        ]
        self._p_out = fd.Constant(outlet_pressure)
        self._params = solver_parameters or {
            "ksp_type": "preonly", "pc_type": "lu", "mat_type": "aij",
            "pc_factor_mat_solver_type": "mumps",
        }
        self._solver = None

        # medidas de contorno, para as pressoes medias de poco
        um = fd.Function(P).assign(1.0)
        self.len_inlet = fd.assemble(um * fd.ds(inlet_id))
        self.len_outlet = fd.assemble(um * fd.ds(outlet_id))

    # ------------------------------------------------------------------ uso
    def build(self, mobility) -> None:
        """Monta o solver para uma mobilidade `K = kappa lambda_t` dada.

        A forma e linear em (u, p) e a mobilidade e uma expressao do estado do
        transporte, entao o mesmo solver e reaproveitado a cada passo: so a
        matriz e remontada.
        """
        u, p = fd.TrialFunctions(self.W)
        v, q = fd.TestFunctions(self.W)
        a = (fd.inner(u, v) / mobility - p * fd.div(v)
             + fd.div(u) * q) * fd.dx
        L = -self._p_out * fd.dot(v, self.n) * fd.ds(self.ids[1])
        problema = fd.LinearVariationalProblem(a, L, self.state, bcs=self._bcs,
                                               constant_jacobian=False)
        self._solver = fd.LinearVariationalSolver(
            problema, solver_parameters=self._params)

    def solve(self) -> None:
        if self._solver is None:
            raise RuntimeError("chame build(mobility) antes de solve()")
        self._solver.solve()
        self.speed.interpolate(fd.sqrt(fd.dot(self.velocity, self.velocity)))

    def as_flow(self) -> Flow:
        return Flow(velocity=self.velocity, speed=self.speed)

    # --------------------------------------------------------- diagnosticos
    def well_pressures(self):
        """Pressoes medias no injetor e no produtor."""
        p_in = fd.assemble(self.pressure * fd.ds(self.ids[0])) / self.len_inlet
        p_out = fd.assemble(self.pressure * fd.ds(self.ids[1])) / self.len_outlet
        return float(p_in), float(p_out)

    def rates(self):
        """Vazoes discretas: injetada, produzida e pela parede.

        A terceira deve ser nula na precisao da maquina; se nao for, a condicao
        de contorno de parede nao esta sendo imposta.
        """
        un = fd.dot(self.velocity, self.n)
        return (-float(fd.assemble(un * fd.ds(self.ids[0]))),
                float(fd.assemble(un * fd.ds(self.ids[1]))),
                float(fd.assemble(un * fd.ds(self.ids[2]))))


def label_walls(mesh, well_ids=(1, 2), wall_id: int = 3):
    """Devolve a malha com as facetas de parede marcadas como `wall_id`.

    Malhas de five-spot geradas com grupos fisicos apenas nos pocos deixam a
    fronteira externa sem marcador, e sem ele nao ha como impor a condicao de
    parede impermeavel na formulacao mista, onde o fluxo e essencial.

    A parede e construida como COMPLEMENTO exato dos marcadores existentes,
    e nao por proximidade geometrica: o criterio nao depende de raio de poco
    nem de tolerancia, e as facetas de parede vizinhas aos pocos, que um corte
    por distancia perderia, entram corretamente.
    """
    if wall_id in set(int(m) for m in mesh.exterior_facets.unique_markers):
        return mesh                            # ja marcada
    T = fd.FunctionSpace(mesh, "HDiv Trace", 0)
    um = fd.Constant(1.0)
    toda, pocos = fd.Function(T), fd.Function(T)
    fd.DirichletBC(T, um, "on_boundary").apply(toda)
    fd.DirichletBC(T, um, tuple(well_ids)).apply(pocos)
    parede = fd.Function(T).assign(toda - pocos)
    return fd.RelabeledMesh(mesh, [parede], [wall_id])
