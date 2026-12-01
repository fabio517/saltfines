# -*- coding: utf-8 -*-
"""Autoteste do harness (rodar antes de qualquer campanha de validacao).

    export OMP_NUM_THREADS=1
    python3 selftest_harness.py

Cada bloco reproduz um resultado verificado no mapeamento M1 (ver
00_mapas/M1_modelo_saltfines.md). Tempo total ~40 s (inclui compilacao).
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from harness_saltfines import *            # noqa: E402,F401,F403
from saltfines import physics, equations   # noqa: E402
from scipy.special import erfc             # noqa: E402

t00 = time.time()

# ---- 1. traçador conservativo: agua doce em salmoura (c_inlet = 0) ---------
dt = 0.1
p = fixed_dt_params(Params.legado(mesh_cells=200, c_inlet=0.0), dt)
m = build_model(p)
pr = Probe(m)
run_fixed(m, 150, dt, on_step=pr)                       # t = 15 (0.5 PVI)
assert m.n_cuts == 0
s = snapshot(m)
for f in ("C", "A", "M", "P", "Sa", "Sf", "D", "S_g"):
    assert np.abs(s[f]).max() == 0.0, f                  # nada reage
assert np.allclose(s["N"], p.sigma_ai, rtol=0, atol=0)    # sem destacamento
assert abs(s["kappa"].min() - 1.0) == 0.0
v = p.u_darcy / p.porosidade
Cr = v * dt / p.dx
Dnum = v * p.dx * (1 + Cr) / 2                            # difusao numerica
xf = v * m.t
ana = p.omega_0 * 0.5 * erfc((xf - s["x"]) / (2 * np.sqrt(Dnum * m.t)))
err = np.abs(s["Y"] - ana).max()
print(f"[1] traçador: max|Y-erfc| = {err:.2e} (Cr={Cr:.3f})")
assert err < 3e-3
assert abs(m.balance_errors()["salt_err"]) < 1e-12

# ---- 2. influxo de Y e P: o balanco do Model ignora o influxo --------------
p = fixed_dt_params(Params.legado(mesh_cells=100, domain_length=50.0, c_inlet=0.0,
                           omega_0=0.05), 0.1)
m = build_model(p, inlet={"Y": 0.20})
pr = Probe(m)
run_fixed(m, 100, 0.1, on_step=pr)
e_model = m.balance_errors()["salt_err"]
e_in = balances_with_inflow(m, pr)["salt_err_in"]
print(f"[2a] Y injetado: salt_err do Model = {e_model:.3g} ; com influxo = {e_in:.1e}")
assert abs(e_model) > 1.0 and abs(e_in) < 1e-12
assert equations.EQUATIONS[1].inlet(p) == 0.0             # modulo restaurado

p = fixed_dt_params(Params.legado(mesh_cells=100, domain_length=50.0, c_inlet=0.0,
                           chi_gas_fines=0.0, sigma_ai=0.0), 0.1)
m = build_model(p, inlet={"P": 1.0e-3})
pr = Probe(m)
run_fixed(m, 100, 0.1, on_step=pr)
assert m.field("Sf").max() > 1e-3
e_in = balances_with_inflow(m, pr)["fines_err_in"]
print(f"[2b] P injetado: fines_err com influxo = {e_in:.1e}; Sf_max = {m.field('Sf').max():.3e}")
assert abs(e_in) < 1e-11

# ---- 3. estado inicial nao uniforme + reinicio das referencias de balanco ---
p = fixed_dt_params(Params.legado(mesh_cells=100, domain_length=50.0, c_inlet=0.0), 0.1)
m = build_model(p)
set_state(m, Sa=lambda x: np.where(x < 10, 0.05, 0.0), M=0.002,
          C=lambda x: np.where(x > 40, C_from_sg(p, 0.3), 0.0))
s = snapshot(m, extra_rates=False)
assert abs(s["S_g"].max() - 0.3) < 1e-12 and abs(s["phi"].min() - 0.25) < 1e-12
run_fixed(m, 20, 0.1)
print(f"[3] Sa inicial nao uniforme: salt_err = {m.balance_errors()['salt_err']:.1e}")
assert abs(m.balance_errors()["salt_err"]) < 1e-11

# ---- 4. celula 0D = celula 0 de qualquer malha (mesmo dx) -------------------
off = physics.only("evaporacao", "precipitacao_de_sal")


def cel0(cells, L, dt=0.05, n=40):
    p = fixed_dt_params(Params.legado(mesh_cells=cells, domain_length=L, c_inlet=1.0, **off), dt)
    m = build_model(p, initial=residual_brine_state(p))
    h = []
    run_fixed(m, n, dt, on_step=lambda m, g: h.append(
        [m.t] + [m.field(k)[m.order][0] for k in ("S_l", "Y", "A")]))
    return np.array(h)


d = np.abs(cel0(2, 1.0) - cel0(20, 10.0)).max()
print(f"[4] celula 0: |2 celulas - 20 celulas| = {d:.1e}")
assert d < 1e-12

# ---- 5. reator fechado (u_darcy = 0): relaxacao cinetica da cristalizacao ---
p = Params.legado(mesh_cells=2, domain_length=1.0, u_darcy=0.0, c_inlet=0.0, **off)
cs, tau, T0 = p.c_s, p.tau_salt, 0.40
Yeq = cs * (1 - T0) / (1 - cs)          # S_l = q = 1 - A: o cristal ocupa poro
erros = []
for dt in (0.02, 0.005):
    m = build_model(fixed_dt_params(p, dt), initial={"Y": T0})
    run_fixed(m, int(round(0.4 / dt)), dt)
    ana = Yeq + (T0 - Yeq) * np.exp(-(1 - cs) * 0.4 / tau)
    erros.append(m.field("Y")[0] - ana)
print(f"[5] reator fechado: erro(dt=0.02)={erros[0]:+.2e}, erro(dt=0.005)={erros[1]:+.2e} (ordem 1)")
assert 3.5 < erros[0] / erros[1] < 4.5

# ---- 6. P3: tight_solver aperta so a tolerancia, restaura o modulo, e o balanco discreto fecha no residuo ---
from saltfines import model as _smod       # noqa: E402
_orig_sp = dict(_smod.SOLVER_PARAMETERS)
p = fixed_dt_params(Params.legado(mesh_cells=20, domain_length=10.0, sigma_ai=0.0, alpha_diss=0.0, c_e=0.0), 0.01)
with tight_solver(1e-12, 1e-12):
    assert _smod.SOLVER_PARAMETERS["snes_rtol"] == 1e-12 and _smod.SOLVER_PARAMETERS["snes_atol"] == 1e-12
    m = build_model(p, initial={"Y": 0.05})
assert _smod.SOLVER_PARAMETERS == _orig_sp                      # restaurado
tol = solver_tolerances(m)
assert tol["rtol"] == 1e-12 and tol["atol"] == 1e-12 and tol["stol"] == 0.0
cnt = newton_counter(m, residual_identity=True)
run_fixed(m, 30, 0.01)
dif = max(abs(x["res_salt"] - x["drf_salt"]) for x in cnt["ident"]) / abs(m._inv0["inv_salt"])
print(f"[6] P3: tolerancias {tol['rtol']:g}/{tol['atol']:g}, {cnt['its']} iteracoes em {cnt['solves']} solves, identidade do balanco de sal = {dif:.1e}")
assert dif < 1e-13 and cnt["solves"] == 30

print(f"OK ({time.time() - t00:.0f} s)")
