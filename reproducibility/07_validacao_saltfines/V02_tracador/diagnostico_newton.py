# -*- coding: utf-8 -*-
"""V02 (revisao 1) - diagnostico do Newton: iteracoes por passo, ativacao celula a celula em C = 0 e passos
aceitos com 0 iteracoes. Responde a auditoria r1 (secao 4.1 e item 1 das questoes menores).

Uso:
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V02_tracador
    python3 diagnostico_newton.py     # ~10 min, 1 processo

SOMENTE LEITURA. Nenhum patch alem dos Params de V02 (a): nem P1 nem P2; as tolerancias do SNES NAO sao
alteradas (o diagnostico com tolerancia mais estrita foi feito pela auditoria, ver LEIAME, secao 6.5). Le
`m.solver.snes.getIterationNumber()` e `getFunctionNorm()` apos cada `m.step`.

Casos
  D1  traçador C, N = 50, 3 primeiros passos nominais para Cr = 0,25; 0,5; 1; 1,25; 1,5; 2 (mesma marcha de
      roda_saltfines.run_a, com completamento por sub-passos se o Model cortar). Registra iteracoes, cortes e o
      perfil do passo 1 contra o DG0 de referencia. Previsao a priori (sem ajuste): se cada iteracao ativa uma
      celula virgem, o residuo cai por (Cr/(1+Cr)) por iteracao e o numero de iteracoes e
      n_it ~ ln(rtol)/ln(Cr/(1+Cr)), rtol = 1e-9 (SOLVER_PARAMETERS); corte se n_it > snes_max_it = 40.
  D1b traçador C, N = 100, Cr = 1: o padrao por indice de celula nao depende de N.
  D2  traçador Y, N = 50, Cr = 0,5; 1; 2, 3 passos: iteracoes do primeiro passo (jacobiano nao degenerado).
  D3  traçador Y, N = 100, 200, 400, Cr = 1, todos os passos (2 PV): passos aceitos com 0 iteracoes
      (||F(Z_old)|| < snes_atol = 1e-11), normas, balancos e E_ref.
"""
import json
import math
import sys
import time

import numpy as np

import v02_util as U
from v02_util import vc


def arr(m, campo):
    from harness_saltfines import IDX
    return m.Z.subfunctions[IDX[campo]].dat.data_ro[m.order].copy()


def snes_info(m):
    s = m.solver.snes
    try:
        nrm = float(s.getFunctionNorm())
    except Exception:                    # noqa: BLE001
        nrm = float("nan")
    return int(s.getIterationNumber()), nrm, int(s.getConvergedReason())


def passo_nominal(m, dt):
    """Um passo nominal dt (sub-passos se o Model cortar). Devolve (sequencia de dt, [(iteracoes, norma, motivo)])."""
    resto, seq, info = dt, [], []
    while resto > 1.0e-9 * dt:
        got = m.step(resto)
        info.append(snes_info(m))
        seq.append(got)
        resto -= got
    return seq, info


def caso_C(N, cr, n_passos):
    import harness_saltfines as H
    from saltfines import Params
    dx = U.L / N
    dt = cr * U.PHI0 * dx / U.U
    p = H.fixed_dt_params(Params.legado(mesh_cells=N, c_inlet=U.C_TRACER, c_e=0.0, alpha_diss=0.0, sigma_ai=0.0), dt)
    m = H.build_model(p)
    dg = U.dg0()
    c_ref = np.zeros(N)
    passos = []
    for n in range(1, n_passos + 1):
        cuts0 = m.n_cuts
        seq, info = passo_nominal(m, dt)
        for got in seq:
            c_ref = dg.passo_dg0(c_ref, 1.0, cr * got / dt, 0.0)
        c = arr(m, "C") / U.C_TRACER
        e = np.abs(c - c_ref)
        reg = {"n": n, "sub_dt_sobre_dt": [g / dt for g in seq], "iteracoes": [i[0] for i in info], "norma_final": [i[1] for i in info],
               "cortes_no_passo": m.n_cuts - cuts0, "E_ref_passo": float(e.max()), "i_E_ref": int(e.argmax())}
        if n == 1:
            ativas = int(np.sum(c > 0.0))
            primeira_zero = int(np.argmax(c == 0.0)) if np.any(c == 0.0) else None
            reg.update({"celulas_c_positivo": ativas, "primeira_celula_zero_exato": primeira_zero,
                        "c_celulas_0_a_31": c[:32].tolist(), "c_ref_celulas_0_a_31": c_ref[:32].tolist(),
                        "razao_c_sobre_ref_celulas_0_a_31": [float(c[i] / c_ref[i]) if c_ref[i] > 0 else None for i in range(min(32, N))]})
        passos.append(reg)
    p_ = cr / (1.0 + cr)
    return {"traçador": "C", "N": N, "Cr": cr, "dt": dt, "p_geom": p_, "n_it_previsto": math.log(1.0e-9) / math.log(p_),
            "n_cuts": m.n_cuts, "passos": passos}


def caso_Y(N, cr, n_passos):
    import harness_saltfines as H
    from saltfines import Params
    dx = U.L / N
    dt = cr * U.PHI0 * dx / U.U
    p = H.fixed_dt_params(Params.legado(mesh_cells=N, c_inlet=0.0), dt)
    m = H.build_model(p)
    pr = H.Probe(m)
    dg = U.dg0()
    c_ref = np.zeros(N)
    its, normas, e_max, e_pos = [], [], 0.0, None
    for n in range(1, n_passos + 1):
        got = m.step(dt)
        pr(m, got)
        it, nrm, _ = snes_info(m)
        its.append(it)
        normas.append(nrm)
        c_ref = dg.passo_dg0(c_ref, 1.0, cr, 0.0)
        e = np.abs((1.0 - arr(m, "Y") / U.OMEGA0) - c_ref)
        if e.max() > e_max:
            e_max, e_pos = float(e.max()), (n, int(e.argmax()))
    bal = H.balances_with_inflow(m, pr)
    its = np.array(its)
    zero = np.where(its == 0)[0] + 1
    return {"traçador": "Y", "N": N, "Cr": cr, "dt": dt, "n_passos": n_passos, "n_cuts": m.n_cuts,
            "iteracoes_primeiro_passo": int(its[0]), "iteracoes_max": int(its.max()),
            "histograma_iteracoes": np.bincount(its).tolist(), "n_passos_0_iteracoes": int(len(zero)),
            "primeiro_passo_0_iteracoes": int(zero[0]) if len(zero) else None,
            "norma_max_nos_passos_0_it": float(np.nanmax(np.array(normas)[its == 0])) if len(zero) else None,
            "snes_atol": 1.0e-11, "E_ref": e_max, "pos_E_ref(passo, celula)": e_pos, "balancos": bal}


def main():
    t0 = time.time()
    out = {"D1": [], "D1b": [], "D2": [], "D3": []}
    for cr in (0.25, 0.5, 1.0, 1.25, 1.5, 2.0):
        r = caso_C(50, cr, 3)
        out["D1"].append(r)
        p1 = r["passos"][0]
        print(f"D1 C N=50 Cr={cr:g}: previsto {r['n_it_previsto']:.1f} it; it passo 1 = {p1['iteracoes']} cortes={p1['cortes_no_passo']} "
              f"E_ref(passo1) = {p1['E_ref_passo']:.2e} (celula {p1['i_E_ref']}); it passos 2-3 = {[q['iteracoes'] for q in r['passos'][1:]]}", flush=True)
    out["D1b"].append(caso_C(100, 1.0, 3))
    p1 = out["D1b"][0]["passos"][0]
    print(f"D1b C N=100 Cr=1: it passo 1 = {p1['iteracoes']} E_ref = {p1['E_ref_passo']:.2e} celula {p1['i_E_ref']}", flush=True)
    for cr in (0.5, 1.0, 2.0):
        r = caso_Y(50, cr, 3)
        out["D2"].append(r)
        print(f"D2 Y N=50 Cr={cr:g}: it = {r['iteracoes_primeiro_passo']} (max {r['iteracoes_max']}), cortes = {r['n_cuts']}", flush=True)
    for N in (100, 200, 400):
        n = int(round(60.0 / (U.PHI0 * U.L / N)))
        r = caso_Y(N, 1.0, n)
        out["D3"].append(r)
        print(f"D3 Y N={N} Cr=1: passos com 0 it = {r['n_passos_0_iteracoes']} de {n}; norma max {r['norma_max_nos_passos_0_it']}; "
              f"E_ref = {r['E_ref']:.2e} em {r['pos_E_ref(passo, celula)']}; bal = {r['balancos']}", flush=True)
    out["tempo_s"] = round(time.time() - t0, 1)
    vc.grava(U.TESTE, "diagnostico_newton", out, patches=[], csv=False,
             meta={"nota": "somente leitura de iteracoes/normas do SNES; tolerancias do pacote intactas"})


if __name__ == "__main__":
    sys.argv = sys.argv[:1]
    main()
