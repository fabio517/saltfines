# -*- coding: utf-8 -*-
"""V06, adendo "Leitura do autor (Wang)" - lado saltfines (configuracao W).

Decisao do autor: 00_mapas/DECISAO_AUTOR_gamma_diss.md, item 4. gamma_diss e a fracao carbonatica da rocha; c_e e
volume de mineral dissolvido por volume de salmoura; S3 = S2 + c_e fisico com gamma_diss = 0.042.

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake simultaneos):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V06_dissolucao_mineral
    PY=python3
    $PY roda_W.py run W 100          # uma rodada
    $PY roda_W.py all                # as que faltam, 2 processos (subprocessos); --refazer refaz todas

Requer gera_pqi_W.py e roda_phreeqc_W.py (a configuracao W_cabs le o dCa da coluna W, N = 100, alpha = 0).

PATCHES P1/P2 do harness: NENHUM (build_model sem inlet/initial; set_state nao e chamado). O pacote saltfines nao e editado.
Params alterados em todas as rodadas: domain_length = 5, mesh_cells = N, alpha_diss = 0, sigma_ai = 0,
c_inlet = 0.999 c_g (c_g padrao 0.16), dt_init = dt_max = dt = phi0 dx/u (Cr = 1, fixed_dt_params + run_fixed).

Configuracoes:
    W        gamma_diss = 0.042 (S3), phi_max_ratio = 1.05 (padrao; D_max = 0.015), c_e = c_e fisico de S3
             (V01 conjuntos.json, 0.0011719918; c_eq = c_e 0.999), alpha_diss = 0, sigma_ai = 0, eps_diss = 5e-4
             (Da por celula = 60/30/15 para N = 50/100/200), N = 50/100/200, horizonte t = 3.3.
    W_eps2   igual a W com eps_diss = 2.5e-4 (N = 100): independencia de Da.
    G1       CONTROLE (auditoria r3): igual a W, mas gamma_diss = 1 e phi_max_ratio = 1 + n = 1.0021 (D_max_eq = gamma D_max =
             0.00063): MESMO inventario n = gamma D_max/phi0 = 0.0021 e MESMO c_e, mas poro criado igual ao mineral dissolvido
             (sem o fator 1/gamma). Separa o C-phi de "poro = mineral" do amplificado por 1/gamma (classe E). N = 50, 100, 200.
    W_cabs   DIAGNOSTICO (fora do veredito): igual a W com c_e = dCa_PHREEQC(coluna W, fechado) V_cal/V_b/0.999, na
             mesma base V_b de n (o que o V06 identificou como o c_e coerente com a frente); N = 100.
Os demais parametros ficam nos padroes (conjunto S0); nesta coluna monofasica sem sal so entram gamma_diss, phi_max_ratio,
c_e, eps_diss e a razao c_inlet/c_g = 0.999 (c_s, omega_0, c_w e A, P, Sa, Sf nao participam).
Como DEF, o Newton pode cortar dt nos primeiros passos; a rodada e declarada adaptativa nesses passos e n_cuts e
reportado (o t real de cada passo esta em `t` da serie).

Reproducao da rodada 4: `roda_W.py all` (pula as ja gravadas) ou `roda_W.py all --refazer`. W_cabs le o dCa da
coluna PHREEQC W (N = 100, alpha = 0), entao deve ser refeita (`run W_cabs 100`) se o PHREEQC for rodado de novo.

Saidas (resultados/): sf_<cfg>_N<N>_serie.csv/json e sf_<cfg>_N<N>_perfis.csv/json (como roda_saltfines.py, mais C_plato).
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
sys.path.insert(0, AQUI)
import roda_saltfines as rs  # noqa: E402  (frente_meia_altura, constantes; nada e executado)

RES = rs.RES
TESTE = "V06"
PY = vc.PY
L = rs.L
V_CAL = rs.V_CAL
FRAC_SAT = rs.FRAC_SAT
T_END_W = 3.3


def configs():
    s3 = vc.conjuntos("S3")["overrides"]
    anc = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]["pitzer_150atm"]
    W = dict(gamma_diss=s3["gamma_diss"], phi_max_ratio=1.05, c_e=s3["c_e"], eps_diss=5e-4, frac=FRAC_SAT,
             t_end=T_END_W, snap=0.3, Ns=(50, 100, 200))
    n_inv = W["gamma_diss"] * (W["phi_max_ratio"] - 1.0)          # n = gamma D_max/phi0 = gamma (phi_max_ratio - 1)
    cf = {"W": W, "W_eps2": dict(W, eps_diss=2.5e-4, Ns=(100,)),
          "G1": dict(W, gamma_diss=1.0, phi_max_ratio=1.0 + n_inv)}
    arq = os.path.join(RES, "phreeqc_v06_W_N100_a0.json")
    if os.path.exists(arq):
        d = json.load(open(arq))["dados"]
        ult = max(r["shift"] for r in d)
        lin = sorted([r for r in d if r["shift"] == ult and r["alpha_m"] == 0.0], key=lambda r: r["cell"])
        dca = lin[-1]["Ca_mol/kgw"]
        v_b = anc["v_eq_calcite_si-1.0"]
        cf["W_cabs"] = dict(W, c_e=dca * V_CAL / v_b / FRAC_SAT, Ns=(100,), dCa_PQ=dca, V_b=v_b)
    return cf


def run_case(cfgname, N):
    from harness_saltfines import (Params, Probe, build_model, fixed_dt_params, courant, run_fixed)  # noqa: F401
    cfg = configs()[cfgname]
    p0 = Params.legado()
    kw = dict(domain_length=L, mesh_cells=N, alpha_diss=0.0, sigma_ai=0.0, c_inlet=cfg["frac"] * p0.c_g,
              gamma_diss=cfg["gamma_diss"], phi_max_ratio=cfg["phi_max_ratio"], c_e=cfg["c_e"],
              eps_diss=cfg["eps_diss"])
    dx = L / N
    dt = p0.porosidade * dx / rs.U
    n_steps = int(round(cfg["t_end"] / dt))
    p = fixed_dt_params(p0.replace(**kw), dt)
    m = build_model(p)
    pr = Probe(m)
    Dmax = p.phi_max - p.porosidade
    v = rs.U / p.porosidade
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
        C = mm.field("C")[mm.order]
        xf_inv = float(D.sum() * dx / Dmax)
        xf_half = rs.frente_meia_altura(x, D, Dmax, dx)
        i_f = int(np.searchsorted(x, xf_half)) + 4
        plato = float(np.median(M[i_f:])) if i_f < N - 2 else float("nan")
        plato_C = float(np.median(C[i_f:])) if i_f < N - 2 else float("nan")
        pm = float(np.sum(phi * M) * dx)
        bal = pm - p.gamma_diss * float(D.sum() * dx) + pr.out["M"]
        serie.append(dict(passo=state["k"], t=mm.t, pv=mm.t * p.pvi_scale, xf_inv=xf_inv, xf_half=xf_half,
                          D_tot=float(D.sum() * dx), M_tot=pm, M_saida_acum=pr.out["M"],
                          balanco_phiM_gD=bal, M_saida=pr.hist[-1]["M"] / rs.U if pr.hist else float("nan"),
                          M_plato=plato, C_plato=plato_C, D_max_campo=float(D.max()), D_min_campo=float(D.min()),
                          phi_max_campo=float(phi.max())))
        if state["k"] % snap_every == 0:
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


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "run":
        run_case(sys.argv[2], int(sys.argv[3]))
        return
    if len(sys.argv) >= 2 and sys.argv[1] == "all":
        cf = configs()
        refazer = "--refazer" in sys.argv
        trabalhos = [(c, N) for c, v_ in cf.items() for N in v_["Ns"]
                     if refazer or not os.path.exists(os.path.join(RES, f"sf_{c}_N{N:03d}_serie.json"))]
        trabalhos.sort(key=lambda cn: -cn[1])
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
