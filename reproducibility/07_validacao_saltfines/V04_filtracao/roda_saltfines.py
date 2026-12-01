# -*- coding: utf-8 -*-
"""V04 - lado saltfines: filtracao profunda de finos em salmoura monofasica (lei discreta exata e lam_amp).

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V04_filtracao
    python3 roda_saltfines.py --bloco a
    python3 roda_saltfines.py --bloco b
    (opcoes: --ns 40,80,160,320  --crs 0.5,1)

Params alterados em relacao a Params.legado() (pacote, nao editado):
  bloco a:  c_inlet = 0 ; chi_gas_fines = 0 ; lambda_fines = 0.04 ; b_lambda = 0 ; sigma_ai = 0 ;
            alpha_diss = 0 ; c_e = 0 ; mesh_cells = N (40/80/160/320) ;
            dt_init = dt_max = dt (fixed_dt_params), dt = Cr * phi0 * dx / u, Cr = 0.5 e 1.
  bloco b:  igual ao bloco a, com b_lambda = 500.
  Mantidos do padrao: domain_length = 100 (lambda L = 4), porosidade = 0.30, u_darcy = 1, omega_0 = 0.13,
  c_g, c_w, c_s, tau_salt, ... (o sal cristalizado e inerte: A = Sa = 0 porque Y <= omega_0 < c_s; Y e apenas
  um tracador passivo, pois o fluxo de entrada de Y e 0 e a salmoura inicial e deslocada).
Patches P1/P2 de harness_saltfines.py:
  P1 (build_model com inlet): inlet = {'P': 1e-6} no bloco a e {'P': 1e-4} no bloco b. E o FLUXO fracionario
      G_P = psi_fines * P imposto em x = 0 (nao a concentracao: com chi_gas_fines = 0, psi_fines = 1/S_l =
      1/(1 - P) em salmoura monofasica, porque o volume dos finos em suspensao sai de q = 1 - A - P).
  P2 (set_state): NAO usado (o estado inicial uniforme do pacote ja e o desejado: P = Sf = 0).
Sem patch no solver nem em equacoes. Marcha com dt fixo: harness.run_fixed; exige n_cuts == 0.

Horizonte: bloco a ate 4 PV (o regime permanente discreto do N = 40 so e atingido apos ~3 PV; ver LEIAME,
  desvio 1); bloco b ate 2 PV (comparacao com o PHREEQC em 2 PV). Tempo adimensional t = 30 PV (u = 1,
  phi0 L / u = 30).

Saidas (resultados/):
  saltfines_<bloco>_N<N>_Cr<Cr>.json / .csv   perfis nos pontos de verificacao (P, Sf, g_pore, psi, lam_amp,
        G = psi P), identidades por passo, efluente, balanco de finos, inercia dos demais campos
  saltfines_<bloco>_N<N>_Cr<Cr>_serie.csv     serie por passo: t, PV, erros por passo, fluxo de saida
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import os
import sys
import time

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402
import harness_saltfines as H  # noqa: E402
from saltfines import Params  # noqa: E402

AQUI = os.path.join(RAIZ, "V04_filtracao")
TESTE = "V04"
LAMBDA = 0.04
PARAMS = {
    "a": dict(c_inlet=0.0, chi_gas_fines=0.0, lambda_fines=LAMBDA, b_lambda=0.0, sigma_ai=0.0,
              alpha_diss=0.0, c_e=0.0),
    "b": dict(c_inlet=0.0, chi_gas_fines=0.0, lambda_fines=LAMBDA, b_lambda=500.0, sigma_ai=0.0,
              alpha_diss=0.0, c_e=0.0),
}
P_IN = {"a": 1.0e-6, "b": 1.0e-4}
PV_CHECK = {"a": [1.5, 2.0, 3.0, 4.0], "b": [0.5, 1.0, 1.5, 2.0]}
PV_FIM = {"a": 4.0, "b": 2.0}
PATCHES = ["P1: build_model(inlet={'P': G_in}) - fluxo fracionario de finos na entrada",
           "P2: nao usado"]


def tag(pv):
    return f"{pv:g}".replace(".", "p")


def run_one(bloco, N, Cr):
    t0 = time.time()
    over = dict(PARAMS[bloco])
    p0 = Params.legado(mesh_cells=N, **over)
    dx = p0.dx
    dt = Cr * p0.porosidade * dx / abs(p0.u_darcy)
    p = H.fixed_dt_params(p0, dt)
    t_end = PV_FIM[bloco] / p.pvi_scale
    n_steps = int(round(t_end / dt))
    assert abs(n_steps * dt - t_end) < 1e-9 * t_end, (n_steps, dt, t_end)
    G0 = P_IN[bloco]
    m = H.build_model(p, inlet={"P": G0})
    pr = H.Probe(m)
    cr = H.courant(m, dt)
    phi0, phimin = p.porosidade, p.phi_min
    u, lam, b = abs(p.u_darcy), p.lambda_fines, p.b_lambda
    iP, iSf, iA, iSa = H.IDX["P"], H.IDX["Sf"], H.IDX["A"], H.IDX["Sa"]

    def arr(i):
        return m.Z.subfunctions[i].dat.data_ro[m.order].copy()

    P_old, Sf_old = arr(iP), arr(iSf)
    ck_steps = {pv: int(round(pv / p.pvi_scale / dt)) for pv in PV_CHECK[bloco]}
    serie = []
    ck = {}
    st = {"eP_max": 0.0, "eSf_max": 0.0, "res_P": 0.0, "res_Sf": 0.0, "iters_max": 0, "P_old": P_old, "Sf_old": Sf_old, "k": 0}

    def clip01(x):
        return np.minimum(np.maximum(x, 0.0), 1.0)

    def on_step(mm, got):
        pr(mm, got)
        st["k"] += 1
        Pn, Sfn, An, San = arr(iP), arr(iSf), arr(iA), arr(iSa)
        q = np.maximum(1.0 - An - Pn, p.q_floor)
        psi = 1.0 / q                                  # S_l = q em salmoura monofasica; psi_fines = psi_l
        G = psi * Pn
        Gup = np.concatenate(([G0], G[:-1]))
        phi_n = np.maximum(phi0 - San - Sfn, phimin)
        phi_o = np.maximum(phi0 - San - st["Sf_old"], phimin)
        g = clip01((phi_n - phimin) / (phi0 - phimin))
        lamamp = 1.0 + b * (San + Sfn) / phi0
        rP = (phi_n * Pn - phi_o * st["P_old"]) / got + u * (G - Gup) / dx + g * lam * lamamp * u * G
        rSf = (Sfn - st["Sf_old"]) / got - g * lam * lamamp * u * G
        eP = float(np.max(np.abs(rP)) * dx / (u * G0))
        eSf = float(np.max(np.abs(rSf)) / (lam * u * G0))
        # residuo de Newton acumulado: dt * dx * soma_i r_i (explica o desvio de balanco de finos)
        st["res_P"] += got * dx * float(np.sum(rP))
        st["res_Sf"] += got * dx * float(np.sum(rSf))
        its = int(mm.solver.snes.getIterationNumber())
        st["eP_max"], st["eSf_max"] = max(st["eP_max"], eP), max(st["eSf_max"], eSf)
        st["iters_max"] = max(st["iters_max"], its)
        out_flux = pr.hist[-1]["P"]
        serie.append({"passo": st["k"], "t": mm.t, "pv": mm.t * p.pvi_scale, "e_passo_P": eP, "e_passo_Sf": eSf,
                      "newton_its": its, "fluxo_saida_P": out_flux, "G_ultima_celula": float(G[-1])})
        st["P_old"], st["Sf_old"] = Pn, Sfn
        for pv, kk in ck_steps.items():
            if st["k"] == kk:
                s = H.snapshot(mm, extra_rates=True)
                s["G"] = s["psi_fines"] * s["P"]
                s["lam_amp"] = 1.0 + b * (s["Sa"] + s["Sf"]) / phi0
                ck[pv] = s
                ck[pv]["t_real"] = mm.t

    H.run_fixed(m, n_steps, dt, on_step=on_step)
    bal = H.balances_with_inflow(m, pr)
    s_fim = ck[PV_CHECK[bloco][-1]]
    # Y NAO e inerte: o fluxo de entrada de Y e 0 (agua doce), logo Y e um tracador passivo que desloca a
    # salmoura inicial (omega_0 = 0.13); nao entra em q = 1 - A - P, em phi nem em g_pore. Reportam-se o
    # minimo e o maximo de Y; os demais campos devem ficar identicamente nulos.
    inerte = {f: float(np.max(np.abs(s_fim[f]))) for f in ("C", "A", "M", "Sa", "D", "N")}
    inerte["Y_min"], inerte["Y_max"] = float(np.min(s_fim["Y"])), float(np.max(s_fim["Y"]))
    out = {
        "bloco": bloco, "N": N, "Cr_nominal": Cr, "Cr_harness": cr, "dx": dx, "dt": dt, "n_steps": n_steps,
        "n_cuts": m.n_cuts, "t_final": m.t, "pv_final": m.t * p.pvi_scale, "G_in": G0,
        "fines_err_in": bal["fines_err_in"], "newton_its_max": st["iters_max"],
        "e_passo_P_max": st["eP_max"], "e_passo_Sf_max": st["eSf_max"],
        "residuo_acumulado_P": st["res_P"], "residuo_acumulado_Sf": st["res_Sf"],
        "inercia_max_desvio": inerte, "saida_acumulada_P": pr.out["P"], "entrada_acumulada_P": pr.inn["P"],
        "tempo_s": time.time() - t0, "pontos": sorted(ck_steps),
    }
    cols = {"x": ck[PV_CHECK[bloco][-1]]["x"]}
    for pv in PV_CHECK[bloco]:
        s = ck[pv]
        for nome, k in (("P", "P"), ("Sf", "Sf"), ("g_pore", "r_g_pore"), ("psi", "psi_fines"),
                        ("G", "G"), ("lam_amp", "lam_amp"), ("ret_fines", "r_ret_fines"), ("phi", "phi")):
            cols[f"{nome}_{tag(pv)}PV"] = s[k]
    nome = f"saltfines_{bloco}_N{N}_Cr{Cr:g}"
    vc.grava(TESTE, nome, cols, params=p, patches=PATCHES, dx=dx, dt=dt, n_steps=n_steps, n_cuts=m.n_cuts,
             meta={"resumo": out})
    vc.grava(TESTE, nome + "_serie", serie, params=p, patches=PATCHES, dx=dx, dt=dt, n_steps=n_steps,
             n_cuts=m.n_cuts)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bloco", required=True, choices=["a", "b"])
    ap.add_argument("--ns", default="40,80,160,320")
    ap.add_argument("--crs", default="0.5,1")
    a = ap.parse_args()
    for N in [int(x) for x in a.ns.split(",")]:
        for Cr in [float(x) for x in a.crs.split(",")]:
            o = run_one(a.bloco, N, Cr)
            print(f"[{a.bloco}] N={N:4d} Cr={Cr:g} passos={o['n_steps']:5d} cortes={o['n_cuts']} "
                  f"e_passo_P={o['e_passo_P_max']:.2e} e_passo_Sf={o['e_passo_Sf_max']:.2e} "
                  f"fines_err_in={o['fines_err_in']:.2e} its<={o['newton_its_max']} {o['tempo_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
