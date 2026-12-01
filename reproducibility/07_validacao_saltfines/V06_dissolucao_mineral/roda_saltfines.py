# -*- coding: utf-8 -*-
"""V06 - lado saltfines: frente de dissolucao de carbonato (C2) em salmoura monofasica saturada em CO2.

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake simultaneos):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V06_dissolucao_mineral
    PY=python3
    $PY roda_saltfines.py run A 100          # uma rodada: configuracao A, N = 100
    $PY roda_saltfines.py all                # todas as rodadas que faltam, 2 processos em paralelo (subprocessos)
    $PY roda_saltfines.py all --refazer      # refaz todas

PATCHES P1/P2 do harness: NENHUM. (build_model sem inlet/initial; set_state nao e chamado.) A frente de CO2
em v = u/phi0 faz parte do teste; o fluxo de entrada e o estado inicial sao os padroes do pacote
(inlet de C = c_inlet, de M = 0, de Y = 0; estado inicial uniforme omega_0, tudo o mais 0).
O pacote saltfines nao e editado.

Params alterados em TODAS as rodadas (alem de cada configuracao):
    domain_length = 5.0, mesh_cells = N (dx = 5/N), alpha_diss = 0.0, sigma_ai = 0.0,
    c_inlet = fracao * c_g (c_g padrao 0.16), dt_init = dt_max = dt = phi0*dx/u (Cr = 1; fixed_dt_params).
    Rodadas a dt fixo, exigem n_cuts == 0 (excecao: DEF, ver abaixo). Horizonte t = 20.1 (670, 1340 e 2680 passos para N = 50, 100, 200).

Configuracoes (CONFIGS abaixo):
    A        leitura A (soluto em volume de mineral): gamma_diss = 1, phi_max_ratio = 1 + 0.05/0.30,
             c_e = c_e_abs(V01, calcita, Ca absoluto, pitzer 150 atm)/0.999, eps_diss = 5e-4, c_inlet = 0.999 c_g.
    A_eps2   igual a A com eps_diss = 2.5e-4 (N = 100): a velocidade nao depende de Da.
    A_dCa    igual a A com c_e = c_e por Delta Ca de V01 (parametro do conjunto S3A, leitura A com gamma = 1; a S3 atual tem gamma = 0.042), N = 100 (sensibilidade da convencao).
    A_vb0    DIAGNOSTICO (nao entra no veredito): igual a A com c_e = dCa_PHREEQC(coluna) * V_cal / v_b0 / 0.999,
             mesma base de volume de salmoura de n (v_b0 = salmoura de formacao sem CO2), N = 100.
    A_vb0open DIAGNOSTICO (auditoria r1; nao entra no veredito): igual a A com c_e = Ca_aberto(V01) * V_cal / v_b0 / 0.999,
             isto e, so a BASE de volume de salmoura de c_e e trocada (V_b = 1089.8 -> v_b0 = 1059.6), mantendo o Ca de
             sistema aberto de V01 (calcita + CO2(g) fixo). Isola o efeito de base (A_vb0 troca base e Ca ao mesmo tempo).
    A_lin25  igual a A com c_inlet = 0.25 c_g (linearidade).
    DEF      padroes do codigo: c_e = 0.015, gamma_diss = 0.042, phi_max_ratio = 1.05, eps_diss = 5e-4;
             horizonte t = 1.8 (a frente sai do dominio em t ~ 1.7). Com N = 200 o Newton corta o primeiro
             passo duas vezes (dt = 0.001875 em t = 0, depois dt = 0.0075): rodada declarada adaptativa so
             nesse passo; o tempo real de cada passo esta em `t` da serie.

Saidas (resultados/):
    sf_<cfg>_N<N>_serie.csv/json   por passo: t, x_f (inventario), x_f (meia altura), D total, M total,
                                    balanco de phi M - gamma D, M no efluente, plato de M
    sf_<cfg>_N<N>_perfis.csv/json  perfis x, D, M, phi, C, g_rock a cada PV (e a cada 0.3 em DEF)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import subprocess
import sys
import time

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
TESTE = "V06"
PY = vc.PY

L = 5.0
N_VOL = 0.05 / 0.30
V_CAL = 36.9
PHI0 = 0.30
U = 1.0
T_END = 20.1
FRAC_SAT = 0.999


def v01():
    d = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]["pitzer_150atm"]
    return d


def dca_pq_coluna():
    """Delta Ca (plato a jusante) da coluna PHREEQC, N = 100, alpha = 0 (roda_phreeqc.py deve ter rodado)."""
    arq = os.path.join(RES, "phreeqc_v06_C2_50C_N100_a0.json")
    if not os.path.exists(arq):                       # nome antigo (duas simulacoes por arquivo)
        arq = os.path.join(RES, "phreeqc_v06_C2_50C_N100.json")
    d = json.load(open(arq))["dados"]
    ult = max(r["shift"] for r in d)
    linhas = [r for r in d if r["shift"] == ult and r["alpha_m"] == 0.0]
    linhas.sort(key=lambda r: r["cell"])
    return linhas[-1]["Ca_mol/kgw"]


def configs():
    d = v01()
    c_e_abs = d["c_e_abs_calcite_m0"]
    c_e_dca = d["c_e_dCa_calcite_si-1.0"]
    ratio_A = 1.0 + N_VOL
    A = dict(gamma_diss=1.0, phi_max_ratio=ratio_A, c_e=c_e_abs / FRAC_SAT, eps_diss=5e-4, frac=FRAC_SAT,
             t_end=T_END, snap=1.5, Ns=(50, 100, 200))
    cf = {"A": A,
          "A_eps2": dict(A, eps_diss=2.5e-4, Ns=(100,)),
          "A_dCa": dict(A, c_e=c_e_dca / FRAC_SAT, Ns=(100,)),
          "A_lin25": dict(A, frac=0.25),
          "DEF": dict(gamma_diss=0.042, phi_max_ratio=1.05, c_e=0.015, eps_diss=5e-4, frac=FRAC_SAT,
                      t_end=1.8, snap=0.3, Ns=(50, 100, 200, 400, 800))}
    try:
        dca = dca_pq_coluna()
        cf["A_vb0"] = dict(A, c_e=dca * V_CAL / d["v_b0"] / FRAC_SAT, Ns=(100,), dCa_PQ=dca, v_b0=d["v_b0"])
    except (OSError, KeyError):
        pass
    try:
        cf["A_vb0open"] = dict(A, c_e=d["Ca_abs_calcite_m0"] * V_CAL / d["v_b0"] / FRAC_SAT, Ns=(100,),
                               Ca_aberto_V01=d["Ca_abs_calcite_m0"], v_b0=d["v_b0"])
    except (OSError, KeyError):
        pass
    return cf


# ---------------------------------------------------------------------------
def frente_meia_altura(x, D, Dmax, dx):
    """Primeiro cruzamento (a partir da entrada) de D = Dmax/2, interpolado entre centros de celula."""
    idx = np.where(D < 0.5 * Dmax)[0]
    if idx.size == 0:
        return float(x[-1] + 0.5 * dx)
    i = int(idx[0])
    if i == 0:
        return 0.0
    return float(x[i - 1] + (D[i - 1] - 0.5 * Dmax) / (D[i - 1] - D[i]) * dx)


def run_case(cfgname, N):
    from harness_saltfines import (Params, Probe, build_model, fixed_dt_params, courant, run_fixed)  # noqa: F401
    cfg = configs()[cfgname]
    p0 = Params.legado()
    kw = dict(domain_length=L, mesh_cells=N, alpha_diss=0.0, sigma_ai=0.0, c_inlet=cfg["frac"] * p0.c_g,
              gamma_diss=cfg["gamma_diss"], phi_max_ratio=cfg["phi_max_ratio"], c_e=cfg["c_e"],
              eps_diss=cfg["eps_diss"])
    dx = L / N
    dt = p0.porosidade * dx / U
    n_steps = int(round(cfg["t_end"] / dt))
    p = fixed_dt_params(p0.replace(**kw), dt)
    m = build_model(p)
    pr = Probe(m)
    Dmax = p.phi_max - p.porosidade
    v = U / p.porosidade
    snap_every = int(round(cfg["snap"] / dt))
    serie, perfis = [], []
    x = m.x[m.order]
    t0 = time.time()
    state = {"k": 0}

    def reg(mm, got):
        state["k"] += 1
        D = mm.field("D")[mm.order]
        M = mm.field("M")[mm.order]
        phi = mm.field("phi")[mm.order]
        xf_inv = float(D.sum() * dx / Dmax)
        xf_half = frente_meia_altura(x, D, Dmax, dx)
        i_f = int(np.searchsorted(x, xf_half)) + 4
        plato = float(np.median(M[i_f:])) if i_f < N - 2 else float("nan")
        pm = float(np.sum(phi * M) * dx)
        bal = pm - p.gamma_diss * float(D.sum() * dx) + pr.out["M"]       # phi M - gamma D + saida = 0
        serie.append(dict(passo=state["k"], t=mm.t, pv=mm.t * p.pvi_scale, xf_inv=xf_inv, xf_half=xf_half,
                          D_tot=float(D.sum() * dx), M_tot=pm, M_saida_acum=pr.out["M"],
                          balanco_phiM_gD=bal, M_saida=pr.hist[-1]["M"] / U if pr.hist else float("nan"),
                          M_plato=plato, D_max_campo=float(D.max()), D_min_campo=float(D.min()),
                          phi_max_campo=float(phi.max())))
        if state["k"] % snap_every == 0:
            C = mm.field("C")[mm.order]
            gr = np.clip((p.phi_max - phi) / (p.phi_max - p.porosidade), 0.0, 1.0)
            for i in range(N):
                perfis.append(dict(t=mm.t, pv=mm.t * p.pvi_scale, x=float(x[i]), D=float(D[i]), M=float(M[i]),
                                   phi=float(phi[i]), C=float(C[i]), g_rock=float(gr[i])))

    def cb(mm, got):
        pr(mm, got)
        reg(mm, got)

    run_fixed(m, n_steps, dt, on_step=cb)
    cr = courant(m, dt)
    bal_in = {k: float(v_) for k, v_ in m.balance_errors().items()}
    c_eq_nom = cfg["c_e"] * p.c_inlet / p.c_g
    meta = dict(cfg=cfgname, N=N, dt=dt, n_steps=n_steps, n_cuts=m.n_cuts, t_end=m.t, Dmax=Dmax, v=v,
                c_eq_nominal=c_eq_nom, n_saltfines=p.gamma_diss * Dmax / p.porosidade,
                RH=c_eq_nom / (p.gamma_diss * Dmax / p.porosidade + c_eq_nom),
                Da_celula=dt / p.eps_diss, courant=cr, balance_errors=bal_in,
                cfg_params={k: v_ for k, v_ in cfg.items() if k != "Ns"}, tempo_s=time.time() - t0)
    nome = f"sf_{cfgname}_N{N:03d}"
    vc.grava(TESTE, nome + "_serie", serie, params=p, patches=[], dx=dx, dt=dt, n_steps=n_steps, n_cuts=m.n_cuts,
             meta=meta)
    vc.grava(TESTE, nome + "_perfis", perfis, params=p, patches=[], dx=dx, dt=dt, n_steps=n_steps,
             n_cuts=m.n_cuts, meta=meta)
    print(f"{nome}: t={m.t:.3f} n_cuts={m.n_cuts} xf_inv={serie[-1]['xf_inv']:.5f} "
          f"RH={meta['RH']:.6f} tempo={meta['tempo_s']:.0f}s", flush=True)
    if m.n_cuts and cfgname != "DEF":
        raise RuntimeError(f"{nome}: n_cuts = {m.n_cuts} (dt nao e fixo)")
    # DEF (padroes do codigo): o primeiro passo (t = 0, frente de CO2 e de dissolucao nascendo) pode cortar dt;
    # a rodada e declarada ADAPTATIVA no primeiro passo (os dt reais saem das diferencas de `t` na serie).


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "run":
        run_case(sys.argv[2], int(sys.argv[3]))
        return
    if len(sys.argv) >= 2 and sys.argv[1] == "all":
        cf = configs()
        refazer = "--refazer" in sys.argv
        trabalhos = [(c, N) for c, v_ in cf.items() for N in v_["Ns"]
                     if refazer or not os.path.exists(os.path.join(RES, f"sf_{c}_N{N:03d}_serie.json"))]
        # as rodadas mais longas primeiro
        trabalhos.sort(key=lambda cn: -(cf[cn[0]]["t_end"] * cn[1] ** 2))
        ativos = []
        os.makedirs(os.path.join(RES, "logs"), exist_ok=True)
        env = dict(os.environ, OMP_NUM_THREADS="1")
        while trabalhos or ativos:
            ativos = [a for a in ativos if a[0].poll() is None]
            while trabalhos and len(ativos) < 2:
                c, N = trabalhos.pop(0)
                log = open(os.path.join(RES, "logs", f"sf_{c}_N{N:03d}.log"), "w")
                pp = subprocess.Popen([PY, os.path.abspath(__file__), "run", c, str(N)], stdout=log,
                                      stderr=subprocess.STDOUT, env=env, cwd=AQUI)
                ativos.append((pp, c, N))
            time.sleep(2)
        print("todas as rodadas terminaram")
        return
    print(__doc__)


if __name__ == "__main__":
    main()
