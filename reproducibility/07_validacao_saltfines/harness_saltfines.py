# -*- coding: utf-8 -*-
"""Utilitarios de harness para validar o saltfines contra o PHREEQC.

Nao altera o pacote saltfines (repositorio compartilhado, somente leitura).
Tudo o que muda o comportamento padrao acontece EM TEMPO DE EXECUCAO, dentro
deste arquivo, e esta documentado abaixo:

 (P1) `build_model(..., inlet=..., initial=...)`: substitui temporariamente
      entradas de `saltfines.equations.EQUATIONS` (e do alias importado em
      `saltfines.model`) por copias via `dataclasses.replace`, apenas durante
      a construcao do `Model`. O fluxo de entrada e a condicao inicial
      uniforme ficam "assados" no residuo/estado; os modulos originais sao
      restaurados ao sair. Nenhum arquivo do pacote e editado.
 (P2) `set_state(m, ...)`: grava valores (uniformes ou funcao de x) nas
      Functions do Model depois de construido, refaz Z_old e REINICIA as
      referencias de balanco (`_inv0`, `_dp0`, `_accum`), que o Model fixa na
      construcao. Sem esse reinicio os `*_err` ficam sem sentido.

Uso (executar sempre com OMP_NUM_THREADS=1):

    export OMP_NUM_THREADS=1
    python3 seu_script.py
"""
import contextlib
import dataclasses

import numpy as np
import firedrake as fd

from saltfines import Model, Params
from saltfines import equations as _eq
from saltfines import model as _model

FIELDS = tuple(_eq.FIELD_NAMES)            # C Y A M P Sa Sf D N
IDX = {n: i for i, n in enumerate(FIELDS)}
PORE_FIELDS = tuple(e.field for e in _eq.EQUATIONS if e.accumulation == "pore")


# ---------------------------------------------------------------------------
# (P1) construcao com fluxo de entrada / estado inicial uniformes alterados
# ---------------------------------------------------------------------------
@contextlib.contextmanager
def _patched(inlet=None, initial=None):
    inlet, initial = dict(inlet or {}), dict(initial or {})
    bad = (set(inlet) | set(initial)) - set(FIELDS)
    if bad:
        raise KeyError(f"campo(s) desconhecido(s): {sorted(bad)}")
    orig_tuple, orig_model_tuple = _eq.EQUATIONS, _model.EQUATIONS
    orig_by = dict(_eq.BY_NAME)
    novo = []
    for e in orig_tuple:
        kw = {}
        if e.field in inlet:
            v = float(inlet[e.field])
            kw["inlet"] = (lambda p, v=v: v)
        if e.field in initial:
            v = float(initial[e.field])
            kw["initial"] = (lambda p, v=v: v)
        novo.append(dataclasses.replace(e, **kw) if kw else e)
    novo = tuple(novo)
    try:
        _eq.EQUATIONS = novo          # lido por build_residual
        _model.EQUATIONS = novo       # lido por Model.__init__ (estado inicial)
        _eq.BY_NAME.clear()
        _eq.BY_NAME.update({e.field: e for e in novo})
        yield
    finally:
        _eq.EQUATIONS = orig_tuple
        _model.EQUATIONS = orig_model_tuple
        _eq.BY_NAME.clear()
        _eq.BY_NAME.update(orig_by)


def build_model(p: Params, inlet=None, initial=None, **model_kw) -> Model:
    """Model com `inlet` (fluxo fracionario de entrada por campo) e `initial`
    (valor inicial uniforme por campo) sobrescritos.

    ATENCAO inlet: e o FLUXO fracionario G_X = psi_X * X (mesma unidade de
    `c_inlet`, que e o fluxo fracionario de CO2), nao a concentracao. Em
    salmoura monofasica com portador psi_l = 1, G_Y = concentracao de Y.
    Campos nao listados mantem os padroes da tabela (C: p.c_inlet; demais 0).
    """
    with _patched(inlet, initial):
        m = Model(p, **model_kw)
        # registra o que foi imposto: a Probe nao pode reler a tabela depois
        # que o contexto restaura os modulos originais
        m._inlet_G = {e.field: float(e.inlet(p)) for e in _eq.EQUATIONS
                      if e.transported}
    return m


# ---------------------------------------------------------------------------
# (P2) estado inicial nao uniforme depois da construcao
# ---------------------------------------------------------------------------
def set_state(m: Model, **valores):
    """Sobrescreve campos conservados: escalar, vetor (ordem de celula) ou
    callable(x_celulas) -> vetor. Exemplo: set_state(m, Sa=0.02, Y=lambda x: ...)

    Reinicia Z_old e as referencias de balanco do Model.
    """
    for nome, v in valores.items():
        f = m.Z.subfunctions[IDX[nome]]
        val = v(m.x) if callable(v) else v
        f.dat.data[:] = val
    m.Z_old.assign(m.Z)
    reset_references(m)


def reset_references(m: Model):
    """Reinicia inventario inicial, dp de referencia e acumuladores."""
    m._inv0 = {n: m.diag.assemble(n) for n in m.diag.inventory_names()}
    m._dp0 = m.diag.assemble("dp") if "dp" in m.diag.forms else 1.0
    m._accum = {n: 0.0 for n in m.diag.flux_names()}
    m.t = 0.0
    m.n_steps = 0
    m.n_cuts = 0


# ---------------------------------------------------------------------------
# (P3) tolerancia do Newton apertada em tempo de execucao (diagnostico)
# ---------------------------------------------------------------------------
@contextlib.contextmanager
def tight_solver(rtol=1.0e-12, atol=1.0e-13, **extra):
    """Aperta `snes_rtol`/`snes_atol` (e, se pedido, outros parametros do SNES
    via **extra) para os Model construidos dentro do bloco `with`. NAO altera
    equacoes, fechamentos nem discretizacao; so o criterio de parada do
    Newton. Restaura `saltfines.model.SOLVER_PARAMETERS` ao sair.

        with H.tight_solver(1e-12, 1e-13):
            m = H.build_model(p)      # solver construido com a tolerancia nova
        # (o solver ja construido mantem a tolerancia; sair do bloco nao a desfaz)

    `tight_solver(1e-9, 1e-11)` reproduz o padrao do pacote.

    Escolha dos valores (V07 e V12): o residuo do Model e (acumulo novo - velho)/dt - fluxos - fontes, escalado por equacao, de modo que o ruido
    de arredondamento da sua norma cresce como eps/dt e com o tamanho do dominio, e depende do estado. snes_atol = 1e-15 e 1e-14 NAO sao
    atingiveis (o Newton estagna em ~1e-14 no V07 com dt = 1e-3 e o Model corta o passo ate esgotar). Pares testados nas 108 rodadas do V07 e
    em 8 do V12: (1e-13, 1e-13) falha em 2 de 14 do V07 e em B_S3 (V12); (1e-12, 1e-13) completa 107 de 108 do V07 e 7 de 8 do V12 e leva o erro
    de balanco a <= 3e-13; (1e-12, 1e-12) completa todas, mas deixa 1,5e-12 na pior rodada do V07 (criterio 1e-12). O padrao do diagnostico e
    (1e-12, 1e-13), com (1e-12, 1e-12) onde o primeiro nao completa. Detalhes: V07/LEIAME.md secao 6.6 e V12/LEIAME.md secao 6.7."""
    orig = _model.SOLVER_PARAMETERS
    _model.SOLVER_PARAMETERS = {**orig, "snes_rtol": float(rtol), "snes_atol": float(atol), **extra}
    try:
        yield dict(_model.SOLVER_PARAMETERS)
    finally:
        _model.SOLVER_PARAMETERS = orig


def solver_tolerances(m: Model) -> dict:
    """Tolerancias efetivamente ativas no SNES de `m` (confere o patch P3)."""
    rtol, atol, stol, maxit = m.solver.snes.getTolerances()
    return {"rtol": rtol, "atol": atol, "stol": stol, "max_it": maxit}


def newton_counter(m: Model, residual_identity: bool = False) -> dict:
    """Envolve `m.solver.solve` para contar iteracoes de Newton e solves
    (medida pura: o estado e a sequencia de passos nao mudam). Devolve o
    dicionario de contadores, que tambem fica em `m._newton`:
    solves, fails (ConvergenceError), its (iteracoes dos solves bem sucedidos),
    its_fail (iteracoes dos que falharam), its_max, e a lista `its_list`
    (uma entrada por solve bem sucedido).

    residual_identity=True registra, a cada solve aceito, a IDENTIDADE DO
    BALANCO DISCRETO: o residuo do Newton testado com v = 1 nas equacoes de Y,
    A, Sa (sal) e de P, Sf, N (finos) reproduz exatamente a variacao de
    inventario do passo,
        dt * sum(F_linhas) = (inv_novo - inv_velho) + dt*out_novo [- dt*src_novo (finos)],
    de modo que o erro de balanco por passo e o residuo remanescente do Newton
    e nada mais. Guarda, por solve, `res_salt` e `res_fines` (= dt*sum(F),
    medidos no residuo) e `drf_salt`, `drf_fines` (lado direito, medido pelos
    diagnosticos do Model), `dt` e `inv0_*` na lista de dicts c["ident"].
    Chamar ANTES de run/advance (usa o estado como estava no inicio do solve).
    """
    c = {"solves": 0, "fails": 0, "its": 0, "its_fail": 0, "its_max": 0, "its_list": []}
    if residual_identity:
        c["ident"] = []
    orig = m.solver.solve
    ConvErr = _model.ConvergenceError
    F = m.solver._problem.F if residual_identity else None
    d = m.diag

    def solve(*a, **k):
        c["solves"] += 1
        if residual_identity:
            ini = (d.assemble("inv_salt"), d.assemble("inv_fines"))
        try:
            r = orig(*a, **k)
        except ConvErr:
            c["fails"] += 1
            c["its_fail"] += int(m.solver.snes.getIterationNumber())
            raise
        n = int(m.solver.snes.getIterationNumber())
        c["its"] += n
        c["its_list"].append(n)
        c["its_max"] = max(c["its_max"], n)
        if residual_identity:
            dt = float(m.dt)
            Fv = fd.assemble(F)
            # o residuo do Model divide cada equacao pela sua escala (eq.scale)
            lin = {nm: float(Fv.subfunctions[IDX[nm]].dat.data_ro.sum()) * float(_eq.BY_NAME[nm].scale(m.p))
                   for nm in FIELDS}
            fin = (d.assemble("inv_salt"), d.assemble("inv_fines"))
            out_s, out_f, src_f = (d.assemble("out_salt"), d.assemble("out_fines"),
                                   d.assemble("src_fines"))
            c["ident"].append({
                "dt": dt, "res_salt": dt * (lin["Y"] + lin["A"] + lin["Sa"]),
                "res_fines": dt * (lin["P"] + lin["Sf"] + lin["N"]),
                "drf_salt": fin[0] - ini[0] + dt * out_s,
                "drf_fines": fin[1] - ini[1] + dt * (out_f - src_f)})
        return r

    m.solver.solve = solve
    m._newton = c
    return c


@contextlib.contextmanager
def tight_build(rtol=1.0e-12, atol=1.0e-13, identity=True):
    """Para rodar um script de teste existente com o solver apertado SEM editar
    o script: dentro do bloco, `harness_saltfines.build_model` constroi o
    Model sob `tight_solver(rtol, atol)` e o instrumenta com `newton_counter`
    (contagem de iteracoes e, se `identity`, identidade do balanco discreto).
    Vale para scripts que chamam `H.build_model(...)` ou importam
    `build_model` do harness DENTRO da funcao de rodada (resolvido na chamada).
    Rende a lista `construidos` com (m, tolerancias efetivas, contadores) de
    cada Model construido no bloco."""
    global build_model
    orig = build_model
    construidos = []

    def bm(p, inlet=None, initial=None, **model_kw):
        with tight_solver(rtol, atol):
            m = orig(p, inlet=inlet, initial=initial, **model_kw)
        tol = solver_tolerances(m)
        cnt = newton_counter(m, residual_identity=identity)
        construidos.append((m, tol, cnt))
        return m

    build_model = bm
    try:
        yield construidos
    finally:
        build_model = orig


# ---------------------------------------------------------------------------
# Marcha com dt fixo
# ---------------------------------------------------------------------------
def fixed_dt_params(p: Params, dt: float) -> Params:
    """Params com dt_init = dt_max = dt (dt_min intacto: corte so em falha)."""
    return p.replace(dt_init=dt, dt_max=dt, dt_min=min(p.dt_min, dt))


def run_fixed(m: Model, n_steps: int, dt: float, on_step=None) -> None:
    """Exatamente `n_steps` passos de tamanho `dt` (nao usa advance_to, que
    encurta/reparte o ultimo passo). Requer dt <= p.dt_max; se o Newton
    falhar o Model corta o passo e o dt efetivo deixa de ser fixo: confira
    m.n_cuts == 0.
    """
    if dt > m.p.dt_max * (1 + 1e-12):
        raise ValueError("dt > dt_max: o Model truncaria o passo")
    for _ in range(n_steps):
        got = m.step(dt)
        if on_step is not None:
            on_step(m, got)


# ---------------------------------------------------------------------------
# Extracao: perfis, inventarios, efluente
# ---------------------------------------------------------------------------
def x_centres(m: Model) -> np.ndarray:
    return m.x[m.order]


def cell_values(m: Model, expr) -> np.ndarray:
    """Interpola qualquer expressao UFL em DG0 e devolve em ordem de x."""
    f = fd.Function(m.V).interpolate(expr)
    return f.dat.data_ro.copy()[m.order]


def snapshot(m: Model, extra_rates=True) -> dict:
    """Perfis (ordem de x) de campos, saturacoes, phi, kappa e taxas."""
    d = {"t": m.t, "pvi": m.t * m.p.pvi_scale, "x": x_centres(m)}
    for n in FIELDS + ("S_g", "S_l", "s_hat", "omega", "phi", "kappa", "lam_t"):
        d[n] = m.field(n)[m.order]
    st = m.state
    for n in ("z", "chi", "w_g", "f", "psi_l", "psi_g", "psi_salt",
              "psi_fines", "krg", "krw"):
        d[n] = cell_values(m, getattr(st, n))
    if extra_rates:
        r = m.rates
        for n in ("cry", "dis_susp", "dis_ret", "ret_salt", "ret_fines",
                  "dissolution", "solute_source", "fines_release", "detach",
                  "g_pore", "g_rock", "theta_dry"):
            d["r_" + n] = cell_values(m, getattr(r, n))
    return d


def inventories(m: Model) -> dict:
    """Integral de cada campo no dominio (pore: phi*X; bulk: X) e do CO2/agua.
    Unidades: volume (adimensional x comprimento adimensional)."""
    dx = m.p.dx
    phi = m.field("phi")
    out = {}
    for n in FIELDS:
        v = m.field(n)
        out[n] = float(((phi * v) if n in PORE_FIELDS else v).sum() * dx)
    out["water"] = m.diag.assemble("inv_water")
    return out


def dry_front(m: Model) -> float:
    """Posicao da frente de secagem (convencao de cases.run): maior x com
    S_l < 2*sl_film; 0 se nao ha zona seca."""
    sl = m.field("S_l")
    seco = m.x[sl < 2.0 * m.p.sl_film]
    return float(seco.max()) if seco.size else 0.0


def courant(m: Model, dt: float) -> dict:
    """Courant maximo por portador: Cr_X = |u| psi_X dt / (phi dx).
    `total` = |u| dt/(phi0 dx) (velocidade intersticial total na rocha intacta)."""
    u = abs(m.p.u_darcy)
    phi = cell_values(m, m.state.phi)
    out = {"total": u * dt / (m.p.porosidade * m.p.dx)}
    for n in ("psi_l", "psi_g", "psi_salt", "psi_fines"):
        psi = cell_values(m, getattr(m.state, n))
        out["Cr_" + n[4:]] = float(np.max(u * psi * dt / (phi * m.p.dx)))
    return out


class Probe:
    """Acumula, com a MESMA regra do Model (dt * forma no estado novo),
    o efluente por especie em x = L e o influxo em x = 0.

    Uso:  pr = Probe(m);  run_fixed(m, n, dt, on_step=pr)   # ou pr(m, dt)
    Atributos: out[field] (integral de G_X u dt em x=L), inn[field],
    hist (lista de dicts t, G_X(L) instantaneo por campo).
    G_X = fluxo fracionario da especie (C: F_C; Y: psi_l Y; A: psi_salt A; ...).
    """

    def __init__(self, m: Model):
        fields = dict(zip(FIELD_NAMES_, fd.split(m.Z)))
        u = float(m.p.u_darcy)
        self.u = u
        self.forms = {}
        self.G = {}
        for e in _eq.EQUATIONS:
            if e.transported:
                g = e.flux_expr(m.state, fields)
                self.G[e.field] = g
                self.forms[e.field] = u * g * fd.ds(2)
        self.forms["water"] = u * (
            m.state.f * m.state.w_g + (1 - m.state.f) * (1 - m.state.chi)
            - m.state.psi_l * fields["Y"]) * fd.ds(2)
        self.out = {k: 0.0 for k in self.forms}
        self.inn = {e.field: 0.0 for e in _eq.EQUATIONS if e.transported}
        self.inlet_G = dict(getattr(m, "_inlet_G", None) or
                            {e.field: float(e.inlet(m.p))
                             for e in _eq.EQUATIONS if e.transported})
        self.hist = []

    def __call__(self, m: Model, dt: float):
        inst = {}
        for k, form in self.forms.items():
            v = float(fd.assemble(form))
            inst[k] = v                      # fluxo volumetrico em x=L
            self.out[k] += dt * v
        for k in self.inn:
            self.inn[k] += dt * self.u * self.inlet_G[k]
        inst["t"] = m.t
        self.hist.append(inst)


FIELD_NAMES_ = _eq.FIELD_NAMES


def balances_with_inflow(m: Model, pr: Probe) -> dict:
    """Erros relativos de sal e finos INCLUINDO o influxo de entrada, que
    `Model.balance_errors()` ignora (so contabiliza saidas e a fonte
    fines_release). Normalizados pela maior das parcelas (o denominador do
    Model, |inv0|, explode quando o inventario inicial e nulo)."""
    d = m.diag
    e = {}
    inv0 = m._inv0["inv_salt"]
    inv = d.assemble("inv_salt")
    in_salt = pr.inn["Y"] + pr.inn["A"]
    esc = max(abs(inv0), abs(inv), abs(in_salt), abs(m._accum["out_salt"]), 1e-30)
    e["salt_err_in"] = (inv + m._accum["out_salt"] - in_salt - inv0) / esc
    inv0f = m._inv0["inv_fines"]
    invf = d.assemble("inv_fines")
    escf = max(abs(inv0f), abs(invf), abs(pr.inn["P"]), abs(m._accum["out_fines"]),
               abs(m._accum["src_fines"]), 1e-30)
    e["fines_err_in"] = (invf + m._accum["out_fines"] - m._accum["src_fines"]
                         - pr.inn["P"] - inv0f) / escf
    return e


# ---------------------------------------------------------------------------
# Construcao de estados iniciais fisicamente coerentes
# ---------------------------------------------------------------------------
def C_from_sg(p: Params, S_g: float, A: float = 0.0, P: float = 0.0) -> float:
    """Valor do campo C que reproduz a saturacao de gas S_g (por volume
    poroso) no flash: q = 1-A-P, s_hat = S_g/q, z = c_g + s_hat (1-c_w-c_g),
    C = z q.  Valido para 0 <= S_g <= q."""
    q = max(1.0 - A - P, p.q_floor)
    s_hat = S_g / q
    z = p.c_g + s_hat * (1.0 - p.c_w - p.c_g)
    return z * q


def Y_from_omega(omega: float, S_l: float) -> float:
    """Campo Y (sal dissolvido por volume poroso) para salinidade `omega`
    (omega = Y/S_l) numa celula com saturacao liquida S_l."""
    return omega * S_l


def residual_brine_state(p: Params, S_l: float = None, omega: float = None):
    """Dict para set_state/initial: salmoura imovel S_l (padrao s_wr, onde
    krw = 0) com salinidade omega (padrao omega_0), gas preenchendo o resto.
    Nao toca em N (use sigma_ai = 0 se quiser evitar o destacamento)."""
    S_l = p.s_wr if S_l is None else S_l
    omega = p.omega_0 if omega is None else omega
    return {"C": C_from_sg(p, 1.0 - S_l), "Y": Y_from_omega(omega, S_l)}
