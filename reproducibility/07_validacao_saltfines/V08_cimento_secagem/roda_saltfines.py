# -*- coding: utf-8 -*-
"""V08 - lado saltfines: reator da celula 0 (item (a)) e 1D truncado opcional (item (d)).

Uso (OMP_NUM_THREADS=1; no maximo 2 processos Firedrake simultaneos):
    export OMP_NUM_THREADS=1
    PY=python3
    $PY roda_saltfines.py reator 0 2 &      # trabalhador 0 de 2 (jobs j, j+2, ...)
    $PY roda_saltfines.py reator 1 2 &      # trabalhador 1 de 2
    $PY roda_saltfines.py 1d 0 2 & $PY roda_saltfines.py 1d 1 2 &
As rodadas ja existentes em resultados/reator/ ou resultados/1d/ sao puladas (retomavel).

Params ALTERADOS (sobre Params.legado() ou o conjunto S0/S1 de V01, via vcomum.params_conjunto)
  Reator (cada rodada):
    mesh_cells = 2, domain_length = 1.0 (dx = 0,5; so a celula 0 e analisada), c_inlet = 1.0 (padrao),
    sigma_ai = 0.0 (sem N nem destacamento por menisco), alpha_diss = 0.075 e gamma_diss = 0.042 (padroes, fixados),
    c_e em {0.015 (padrao); 0.0011719917970174425 (c_e por delta Ca, conjunto S3 de V01; so o valor de c_e,
    S3 nao e usado como conjunto)}, eps_diss em {15; 1.5; 0.15; 0.015}, phi_max_ratio em {1.05 (porta ativa);
    3.0 (porta inativa)}, c_w em {0.08; 0.0015587918200960975 (S2)}, conjunto S0 (c_g 0.16) ou S1 (c_s, omega_0,
    c_g de V01), tau_salt = 0.2 e tau_strand = 0.05 (padroes).
    dt_init = dt0, dt_max = 1.0, dt_min = 1e-9 (o dt e imposto por m.step(dt); n_cuts registrado em cada rodada).
  1D truncado (item (d)): domain_length = 8.0, mesh_cells em {200; 400; 800}, S0, eps_diss em {15; 1.5},
    demais Params padrao; variantes de atribuicao do skin: alpha_diss = 0 e c_e = 0 (eps_diss = 15, 400 celulas).
    dt adaptativo do proprio Model (dt_init 0.005, dt_max 0.02), n_cuts registrado.
OPCAO DE EXECUCAO (revisao r2; nao e P1/P2): no modo `tol`, reator.roda_reator troca snes_rtol/snes_atol em
  saltfines.model.SOLVER_PARAMETERS so durante build_model (o Model copia o dicionario ao construir o solver) e restaura
  o dicionario depois. Pares (rtol, atol): frouxa (1e-7, 1e-9), padrao do pacote (1e-9, 1e-11), intermediaria (1e-10, 1e-12), apertada (1e-11, 1e-13),
  muito_apertada (1e-13, 1e-15). Cinco rodadas do reator (reator.IDS_TOL) x quatro tolerancias, mesmos dt impostos.
PATCHES do harness
  P1 (build_model inlet/initial): NAO usado (c_inlet = 1 e o fluxo de entrada padrao; condicao inicial por P2).
  P2 (set_state): usado no reator com residual_brine_state(p, omega = omega_0 (1 - c_g)): salmoura residual
    S_l = s_wr saturada em CO2, gas no resto do poro (mesma base do PHREEQC com CO2); reinicia as referencias de balanco.
  1D truncado: nenhum patch (estado inicial padrao do pacote).
Esquema de dt do reator (nivel L = 0, 1, 2; a grade principal usa L = 1):
    antes de S_l(celula 0) < 1e-6: dt0 = t_seca_est/(250 2^L), t_seca_est = phi0 dx s_wr (1 - c_w - c_g)/(u c_w);
    depois (e = t - t_seca): dt = min(dt_c, dt_B), dt_c = dt0 ate e = 5 tau_salt e depois cresce 1,3x por passo ate 0,2/2^L;
    dt_B = eps/(100 2^L) ate e = 5 eps e infinito depois; horizonte e = max(5 eps, 10, 1,25 l_cry t_seca/dx), com l_cry = u tau_salt/(phi0 (1 - c_s)).
Saidas: resultados/reator/<id>.npz (t, dt, campos C Y A M P Sa Sf D N das 2 celulas a cada passo) e <id>.json (meta).
"""
import json
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import reator as R  # noqa: E402

RES = R.RES
RES_1D = os.path.join(RES, "1d")
T_FIM_1D = 10.5


def trabalho_reator(k, n):
    jobs = R.lista_jobs()
    meus = jobs[k::n]
    for cfg in meus:
        if os.path.exists(os.path.join(R.RES_REATOR, cfg["id"] + ".json")):
            continue
        R.roda_reator(cfg, verbose=True)


# ---------------------------------------------------------------------------
# 1D truncado
# ---------------------------------------------------------------------------
def jobs_1d():
    j = []
    for eps in (15.0, 1.5):
        for N in (400, 200, 800):
            j.append({"id": f"S0_eps{R._tag(eps)}_N{N}", "eps": eps, "N": N, "alpha": 0.075, "c_e": 0.015})
    j.append({"id": "S0_eps15_N400_alpha0", "eps": 15.0, "N": 400, "alpha": 0.0, "c_e": 0.015})
    j.append({"id": "S0_eps15_N400_ce0", "eps": 15.0, "N": 400, "alpha": 0.075, "c_e": 0.0})
    return j


def roda_1d(job):
    from comum import vcomum as vc
    from harness_saltfines import build_model
    os.makedirs(RES_1D, exist_ok=True)
    p = vc.params_conjunto("S0", mesh_cells=job["N"], domain_length=8.0, eps_diss=job["eps"],
                           alpha_diss=job["alpha"], c_e=job["c_e"])
    m = build_model(p)
    subs = list(m.Z.subfunctions)
    order = m.order
    names = ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N")

    def le():
        return np.array([subs[i].dat.data_ro[order] for i in range(len(names))])

    reg_t, reg_F = [0.0], [le()]
    t0 = time.time()
    while m.t < T_FIM_1D - 1e-12:
        restante = T_FIM_1D - m.t
        dt = m.dt_next
        if restante <= 1.05 * dt:
            dt = restante
        elif restante < 2.0 * dt:
            dt = 0.5 * restante
        m.step(dt)
        reg_t.append(m.t)
        reg_F.append(le())
    obs = m.observables()
    meta = {"job": job, "n_steps": m.n_steps, "n_cuts": m.n_cuts, "t_final": m.t, "tempo_parede_s": time.time() - t0,
            "observaveis_dominio_truncado": {k: float(v) for k, v in obs.items()},
            "dx": p.dx, "nota": "skin/k_glob do dominio truncado NAO valem para L = 100 (peso w_r depende de domain_length); "
                                "recalcular offline em compara.py",
            "params": {k: getattr(p, k) for k in ("c_s", "omega_0", "c_g", "c_w", "c_e", "gamma_diss", "alpha_diss",
                                                  "eps_diss", "phi_max_ratio", "sigma_ai", "tau_salt", "tau_strand",
                                                  "porosidade", "s_wr", "u_darcy", "mesh_cells", "domain_length",
                                                  "dt_init", "dt_max")}}
    np.savez_compressed(os.path.join(RES_1D, job["id"] + ".npz"), t=np.array(reg_t), F=np.array(reg_F),
                        x=m.x[m.order])
    json.dump(meta, open(os.path.join(RES_1D, job["id"] + ".json"), "w"), indent=1)
    print(job["id"], m.n_steps, m.n_cuts, round(meta["tempo_parede_s"], 1), flush=True)


def trabalho_1d(k, n):
    for job in jobs_1d()[k::n]:
        if os.path.exists(os.path.join(RES_1D, job["id"] + ".json")):
            continue
        roda_1d(job)


def trabalho_tol(k, n):
    """Estudo de sensibilidade do orcamento de finos a tolerancia do Newton (revisao r2): 5 rodadas de IDS_TOL,
    cada uma com tolerancia frouxa, intermediaria, apertada e muito_apertada, mesmos dt impostos. Saida em resultados/reator_tol/."""
    for cfg in R.jobs_tol()[k::n]:
        if os.path.exists(os.path.join(R.RES_TOL, cfg["id"] + ".json")):
            continue
        try:
            R.roda_reator(cfg, pasta=R.RES_TOL, verbose=True)
        except Exception as exc:                       # Newton nao converge com dt_min: a falha e um resultado
            os.makedirs(R.RES_TOL, exist_ok=True)
            json.dump({"cfg": cfg, "falha": f"{type(exc).__name__}: {exc}"},
                      open(os.path.join(R.RES_TOL, cfg["id"] + ".falha.json"), "w"), indent=1)
            print(cfg["id"], "FALHOU:", exc, flush=True)


def replica():
    """Conferencia da replica numpy (estado_np) contra as expressoes UFL, inclusive os portadores psi_l e psi_fines,
    num regime de salmoura movel (c_e = 0,015, eps = 0,015, porta inativa): 400 passos do reator."""
    cfg = R.monta_cfg("S0", 0.08, "ce0p015", "3p0", 0.015, 1)
    cfg["id"] = "replica_" + cfg["id"]
    meta = R.roda_reator(cfg, pasta=os.path.join(RES, "replica"), max_steps=400, ctrl_steps=(1, 5, 10, 25, 50, 100, 200, 300, 400))
    json.dump(meta["controle_replica_numpy"], open(os.path.join(RES, "replica_numpy_ufl.json"), "w"), indent=1)
    print(max(max(c[k] for k in c if k not in ("passo", "t", "rotulo")) for c in meta["controle_replica_numpy"]))


if __name__ == "__main__":
    modo = sys.argv[1] if len(sys.argv) > 1 else "reator"
    k = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    if modo == "reator":
        trabalho_reator(k, n)
    elif modo == "1d":
        trabalho_1d(k, n)
    elif modo == "tol":
        trabalho_tol(k, n)
    elif modo == "replica":
        replica()
    else:
        raise SystemExit("modo: reator | 1d | tol | replica")
