# -*- coding: utf-8 -*-
"""V09 - lado saltfines: frente seca por salmoura residual imovel (D3 a 50 C / 150 atm), dominio truncado L = 4.

Uso:
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V09_frente_seca_residual
    PY=python3
    $PY roda_saltfines.py --lista                     # imprime a lista de rodadas e sai
    $PY roda_saltfines.py --grupo principal --jobs 2  # rodadas do grupo (pula as que ja existem)
    $PY roda_saltfines.py --ids <id1> <id2>           # rodadas especificas
    $PY roda_saltfines.py --truncamento               # verificacao de truncamento L=4 contra L=8, dt fixo
Grupos: principal (S1, tau 0,2, N 80/160/320, 4 c_w x 2 c_g), tau (S1, tau 0,05 e 0,0125), fino (N = 640),
        S0 (constantes declaradas, ligacao com M1), dt (dt a metade em c_w = 0,001559),
        ddt (dt/4 e dt/16 em c_w = 0,08, N = 80 e 160, para o pre-secamento delta_sf),
        dteff (revisao 1: teto absoluto 0,08/0,04/0,02 em c_w fisico, N 80..640), ddt2 (revisao 1: dt/4 e dt/16 em c_w = 0,08, N 320 e 640).

Params alterados em relacao a Params.legado(), o padrao do pacote ate 16/10/2026 (todas as rodadas):
    domain_length = 4.0, mesh_cells = N (80/160/320/640), c_inlet = 1.0 (padrao), sigma_ai = 0.0,
    alpha_diss = 0.0, c_e = 0.0, c_w in {0.08, 0.02, 0.005, 0.0015587918}, c_g in {0, 0.0263025},
    tau_salt = tau in {0.2, 0.05, 0.0125}, tau_strand = min(0.05, tau/4),
    dt_init = min(5e-3, teto), dt_max = teto = min(0.02*0.08/c_w, 0.5) (x 0.5 no grupo dt), dt_min padrao.
    Conjunto de sal S1: c_s = 0.14866118, omega_0 = 0.06513406 (V01/conjuntos.json); conjunto S0: Params.legado(), o padrao do pacote ate 16/10/2026
    (c_s = 0.26, omega_0 = 0.13). c_g e c_w sao os do cenario, nao os de S0/S1.
Patches de tempo de execucao (harness_saltfines.py):
    P1: NAO usado (fluxo de entrada padrao: c_inlet = 1, demais campos 0).
    P2: set_state(m, **residual_brine_state(p, S_l=s_wr, omega=omega_0*(1-c_g))) em todo o dominio:
        S_l = s_wr, Y = omega_r s_wr, C = C_from_sg(p, 1 - s_wr). Reinicia as referencias de balanco.
Marcha: adaptativa com teto, m.step(min(m.dt_next, teto, t_fim - t)); n_cuts registrado (nunca usado para
    ajustar parametros). Horizonte t_fim = 0,75 L / v_a (v_a do mapeamento, com omega_r da rodada).
Saidas (resultados/sf/<id>.npz e <id>.json): serie no tempo (t, x_dry pelos 3 criterios e pela integral,
    agua do efluente, eventos de secagem celula a celula) e perfis em t_fim/2 e t_fim.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import json
import multiprocessing as mp
import os
import sys
import time
import traceback

import numpy as np

sys.path.insert(0, (RP.CCS_STR + "/07_validacao_saltfines"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v09lib as V  # noqa: E402


def manifesto():
    R = {}

    def add(grupo, conj, cw, cg, tau, N, dtf=1.0):
        R[V.run_id(conj, cw, cg, tau, N, dtf)] = dict(grupo=grupo, conj=conj, cw=cw, cg=cg, tau=tau, N=N, dtf=dtf)

    for cw in V.CW_LISTA:
        for cg in (0.0, V.CG_APARENTE):
            for N in V.N_LISTA:
                add("principal", "S1", cw, cg, 0.2, N)
    # varredura de tau (custo: cada corte de Newton refaz o passo; c_w pequeno e malha fina sao os mais caros):
    #   c_g aparente, c_w = 0,08 e c_w fisico nas tres malhas; c_w = 0,02 e 0,005 so em N = 160 (dx fixo);
    #   c_g = 0, c_w = 0,08, N = 160 (liga ao preliminar de M1)
    for tau in (0.05, 0.0125):
        for cw in (0.08, V.CW_FISICO):
            for N in V.N_LISTA:
                add("tau", "S1", cw, V.CG_APARENTE, tau, N)
        for cw in (0.02, 0.005):
            add("tau", "S1", cw, V.CG_APARENTE, tau, 160)
        add("tau", "S1", 0.08, 0.0, tau, 160)
    for tau in V.TAU_LISTA:
        for N in V.N_LISTA:
            add("S0", "S0", 0.08, 0.0, tau, N)
    for N in V.N_LISTA:
        add("S0", "S0", 0.08, 0.16, 0.2, N)
    for N in V.N_LISTA:                      # dt a metade em c_w fisico, tau 0,2
        add("dt", "S1", V.CW_FISICO, V.CG_APARENTE, 0.2, N, 0.5)
    # refino de dt para o pre-secamento delta_sf (c_w = 0,08, c_g aparente, tau 0,2)
    for N in (80, 160):
        for dtf in (0.25, 0.0625):
            add("ddt", "S1", 0.08, V.CG_APARENTE, 0.2, N, dtf)
    # [revisao 1] dt efetivo reduzido: com c_w fisico o passo e limitado pelos cortes de Newton, nao pelo teto, de modo
    # que o grupo "dt" (teto 0,25) nao reduziu o passo medio (razoes 0,71/0,86/1,01). Aqui o teto absoluto vale 0,08;
    # 0,04 e 0,02 (dtf = teto/0,5) nas quatro malhas (S2, tau 0,2); a razao dt_med/dt_med(base) e reportada.
    for N in (80, 160, 320, 640):
        for dtf in (0.16, 0.08, 0.04):
            if N == 640 and dtf == 0.16:      # teto 0,08 ~ dt_med da rodada base (0,082): sem informacao nova
                continue
            add("dteff", "S1", V.CW_FISICO, V.CG_APARENTE, 0.2, N, dtf)
    # [revisao 1] dependencia de v_dry e beta_f em dt e dx em c_w = 0,08 (S1, c_g aparente, tau 0,2): completa
    # as rodadas ddt (N = 80 e 160) com N = 320 e 640
    for N, dtfs in ((320, (0.25, 0.0625)), (640, (0.25, 0.0625))):
        for dtf in dtfs:
            add("ddt2", "S1", 0.08, V.CG_APARENTE, 0.2, N, dtf)
    # N = 640: caso do achado (c_w fisico, tau 0,2), c_w = 0,08 e o menor tau no c_w fisico
    for cw, cg, tau in [(V.CW_FISICO, V.CG_APARENTE, 0.2), (0.08, V.CG_APARENTE, 0.2),
                        (V.CW_FISICO, V.CG_APARENTE, 0.0125)]:
        add("fino", "S1", cw, cg, tau, 640)
    return R


def params_da_rodada(r, L=V.L_DOM, N=None, dt_fixo=None):
    from saltfines import Params
    cap = V.dt_cap(r["cw"], r["dtf"])
    tau = r["tau"]
    p = Params.legado(**V.sal_conj(r["conj"]), domain_length=L, mesh_cells=int(N or r["N"]), c_inlet=1.0,
               sigma_ai=0.0, alpha_diss=0.0, c_e=0.0, c_w=r["cw"], c_g=r["cg"], tau_salt=tau,
               tau_strand=min(0.05, tau / 4.0), dt_init=min(5e-3, cap), dt_max=cap)
    return p


def roda(rid, r):
    import harness_saltfines as H
    t0 = time.time()
    p = params_da_rodada(r)
    est = V.estados(p)
    L = p.domain_length
    t_fim = 0.75 * L / est["v_a"]
    cap = p.dt_max
    m = H.build_model(p)                                                        # sem P1
    om_r = est["omega_r"]
    H.set_state(m, **H.residual_brine_state(p, S_l=p.s_wr, omega=om_r))         # P2
    pr = H.Probe(m)
    x = H.x_centres(m)
    N = len(x)
    dx = p.dx
    T, X1, X2, X3, XI, ND = [], [], [], [], [], []
    first_dry = np.full(N, -1.0)           # tempo em que S_l < 1e-6 pela 1a vez em cada celula
    sl_next = np.full(N, np.nan)           # S_l/s_wr da celula i+1 no passo em que a celula i seca
    dts = []
    snaps = {}
    marcas = [0.5 * t_fim, t_fim]
    kmarca = 0
    while m.t < t_fim * (1 - 1e-12):
        dt_try = min(m.dt_next, cap, t_fim - m.t)
        if dt_try < 1e-9 * t_fim:
            break
        dt = m.step(dt_try)
        pr(m, dt)
        dts.append(dt)
        sl = m.field("S_l")[m.order]
        T.append(m.t)
        c1, c2, c3 = sl < p.s_wr / 2, sl < 2 * p.sl_film, sl < 1e-6
        X1.append(float(x[c1].max()) if c1.any() else 0.0)
        X2.append(float(x[c2].max()) if c2.any() else 0.0)
        X3.append(float(x[c3].max()) if c3.any() else 0.0)
        XI.append(float(np.sum(1.0 - sl / p.s_wr) * dx))
        novo = c3 & (first_dry < 0)
        for i in np.nonzero(novo)[0]:
            first_dry[i] = m.t
            if i + 1 < N:
                sl_next[i] = sl[i + 1] / p.s_wr
        if kmarca < len(marcas) and m.t >= marcas[kmarca] * (1 - 1e-12):
            snaps[kmarca] = H.snapshot(m, extra_rates=False)
            kmarca += 1
    while kmarca < len(marcas):        # garante o instante final
        snaps[kmarca] = H.snapshot(m, extra_rates=False)
        kmarca += 1
    be = m.balance_errors()
    bi = H.balances_with_inflow(m, pr)
    fin = H.snapshot(m, extra_rates=True)
    phi_int = lambda s: float(np.sum(s["phi"]) * dx)
    inv_w0 = m._inv0["inv_water"]
    fant = float(np.sum(np.maximum(fin["phi"] * (fin["C"] - (1 - fin["A"] - fin["P"])), 0.0)) * dx)
    out = dict(
        id=rid, **{k: r[k] for k in ("grupo", "conj", "cw", "cg", "tau", "N", "dtf")},
        L=L, dx=dx, t_fim=m.t, t_fim_alvo=t_fim, n_steps=m.n_steps, n_cuts=m.n_cuts, dt_cap=cap,
        dt_med=float(np.mean(dts)), dt_min_usado=float(np.min(dts)), tempo_s=time.time() - t0,
        estados=est, water_err=be["water_err"], salt_err=be["salt_err"], salt_err_in=bi["salt_err_in"],
        inv_water0=inv_w0, out_water=float(pr.out["water"]), out_A=float(pr.out["A"]),
        out_Y=float(pr.out["Y"]), out_C=float(pr.out["C"]), in_C=float(pr.inn["C"]),
        fantasma_int=fant, params=p.to_dict(), patches=["P2"])
    d = dict(t=np.array(T), x_crit1=np.array(X1), x_crit2=np.array(X2), x_crit3=np.array(X3),
             x_int=np.array(XI), dt=np.array(dts), first_dry=first_dry, sl_next=sl_next, x=x)
    for k, s in snaps.items():
        for nome in H.FIELDS + ("S_l", "S_g", "phi", "z", "chi", "w_g", "f", "F_C" if "F_C" in s else "psi_l"):
            if nome in s:
                d[f"s{k}_{nome}"] = np.asarray(s[nome])
        d[f"s{k}_t"] = np.array(s["t"])
    os.makedirs(V.SFDIR, exist_ok=True)
    np.savez_compressed(os.path.join(V.SFDIR, rid + ".npz"), **d)
    json.dump(out, open(os.path.join(V.SFDIR, rid + ".json"), "w"), indent=1)
    return out


def _worker(args):
    rid, r = args
    try:
        o = roda(rid, r)
        return rid, "ok", f"{o['tempo_s']:.0f}s steps={o['n_steps']} cuts={o['n_cuts']}"
    except Exception:
        return rid, "ERRO", traceback.format_exc()[-800:]


def truncamento():
    """L = 4 contra L = 8 com a mesma dx e dt fixo; compara os campos em [0, 4]."""
    import harness_saltfines as H
    from saltfines import Params
    res = {}
    for cw, dt, n in [(0.08, 0.02, 150), (V.CW_FISICO, 0.1, 300)]:
        Z = {}
        for L, N in [(4.0, 80), (8.0, 160)]:
            r = dict(conj="S1", cw=cw, cg=V.CG_APARENTE, tau=0.2, N=N, dtf=1.0)
            p = params_da_rodada(r, L=L, N=N)
            p = H.fixed_dt_params(p, dt)
            est = V.estados(p)
            m = H.build_model(p)
            H.set_state(m, **H.residual_brine_state(p, S_l=p.s_wr, omega=est["omega_r"]))
            H.run_fixed(m, n, dt)
            s = H.snapshot(m, extra_rates=False)
            Z[L] = (s, m.n_cuts, m.t)
        s4, s8 = Z[4.0][0], Z[8.0][0]
        mask = s8["x"] < 4.0
        dif = {k: float(np.max(np.abs(np.asarray(s4[k]) - np.asarray(s8[k])[mask]))) for k in H.FIELDS}
        res[f"cw{cw:.6g}"] = dict(dt=dt, n_steps=n, t=Z[4.0][2], cortes_L4=Z[4.0][1], cortes_L8=Z[8.0][1],
                                  x_frente_L4=float(s4["x"][s4["S_l"] < 1e-6].max()) if (s4["S_l"] < 1e-6).any() else 0.0,
                                  max_diff=dif, max_diff_todos=max(dif.values()))
        print(cw, res[f"cw{cw:.6g}"]["max_diff_todos"], flush=True)
    json.dump(res, open(os.path.join(V.RES, "truncamento_L4_L8.json"), "w"), indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lista", action="store_true")
    ap.add_argument("--grupo", nargs="*")
    ap.add_argument("--ids", nargs="*")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--refaz", action="store_true")
    ap.add_argument("--truncamento", action="store_true")
    a = ap.parse_args()
    R = manifesto()
    if a.lista:
        for k, r in R.items():
            print(r["grupo"], k)
        print(len(R), "rodadas")
        return
    if a.truncamento:
        truncamento()
        return
    sel = [k for k, r in R.items() if (a.grupo and r["grupo"] in a.grupo) or (a.ids and k in a.ids)]
    if not a.refaz:
        sel = [k for k in sel if not os.path.exists(os.path.join(V.SFDIR, k + ".json"))]
    print(len(sel), "rodadas a fazer", flush=True)
    tarefas = [(k, R[k]) for k in sel]
    with mp.get_context("spawn").Pool(a.jobs) as pool:
        for rid, st, msg in pool.imap_unordered(_worker, tarefas):
            print(st, rid, msg, flush=True)


if __name__ == "__main__":
    main()
