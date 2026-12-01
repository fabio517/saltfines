# -*- coding: utf-8 -*-
"""V05 - lado saltfines: frente de redissolucao de halita (B5b/B5c) em salmoura monofasica.

Params alterados em TODAS as rodadas (relativos a Params.legado() do pacote):
    domain_length = 10.0           (L da V05; 40.0 nas rodadas de diagnostico _L40, N = 1600; 2.5 nas rodadas tau = 0.0125 _L2.5, N = 400-3200)
    mesh_cells    = N              (100/200/400/800)
    c_inlet       = 0.0            (sem CO2; salmoura monofasica, C = 0, S_l = 1)
    sigma_ai      = 0.0            (sem finos aderidos: sem destacamento)
    alpha_diss    = 0.0            (sem finos liberados por dissolucao mineral)
    c_e           = 0.0            (sem dissolucao mineral)
    tau_salt      = tau            (0.2 / 0.05 / 0.0125)
    c_s, omega_0, c_g              do conjunto S1 (cases.calibrated_case) ou S0 (Params.legado(), o padrao do pacote ate 16/10/2026): V01 conjuntos.json
    dt_init = dt_max = dt          (fixed_dt_params; dt_min intacto); n_cuts == 0 exigido (senao a rodada e refeita)
Patches de tempo de execucao (harness_saltfines.py; nenhum arquivo do pacote e editado):
    P1  build_model(p, inlet={'Y': omega_in})   fluxo de entrada de Y = omega_in (omega_0 do conjunto na salmoura,
                                                0 na agua doce); sem P1 o fluxo de entrada de Y e 0
    P2  set_state(m, Sa=Sa0, Y=c_s)             carga de sal retido uniforme e salmoura saturada (S_l = 1,
                                                phi = phi0 - Sa0); reinicia Z_old, _inv0, _dp0, _accum, t
Balanco de sal com influxo: balances_with_inflow(m, Probe) (Model.balance_errors() ignora o influxo).
Passo: dt = Cr_ref * phi0 * dx / u, Cr_ref = 1 (a menos de rodada marcada 'dt/2').
Cada rodada tem n_steps = ceil(t_fim/dt), t_fim = (0.8 L + 2 v_f,RH tau)/v_f,RH (a frente de massa passa de 0.8 L).

Revisao r2: grupos 'refino_N_r2' (N = 1600/3200 para S1 e S0, 6400 para S1/agua doce, L = 10, tau = 0.2) e 'diag_L40_r2' (L = 40, N = 1600,
    6 casos); rodar com --grupo <nome>. Nenhum patch novo (P1 e P2 apenas).

Uso (a partir desta pasta):
    export OMP_NUM_THREADS=1
    python roda_saltfines.py --nworkers 2 --worker 0 &   python roda_saltfines.py --nworkers 2 --worker 1
    (retoma: rodadas ja gravadas em resultados/sf_<id>.json sao puladas; --force refaz)
Saidas por rodada (resultados/): sf_<id>_serie.csv (t, x_f, Ymax, ...), sf_<id>_perfis.csv (perfis em x_f = 0.3/0.5/0.7 L),
    sf_<id>.json (metadados, Params, patches, n_steps, n_cuts, salt_err_in, efluente acumulado).
"""
import argparse
import json
import os
import sys
import time

import numpy as np

import casos as cs
sys.path.insert(0, cs.RAIZ)
from harness_saltfines import (Params, Probe, balances_with_inflow, build_model, fixed_dt_params,  # noqa: E402
                               run_fixed, set_state, snapshot, x_centres)
from comum import vcomum as vc  # noqa: E402

RES = os.path.join(cs.AQUI, "resultados")
CR_REF = 1.0
FRACS = (0.3, 0.5, 0.7)

OVERRIDES_COMUNS = dict(domain_length=cs.L, c_inlet=0.0, sigma_ai=0.0, alpha_diss=0.0, c_e=0.0)
PATCHES = ["P1 build_model(inlet={'Y': omega_in})", "P2 set_state(Sa=Sa0, Y=c_s)"]


def tarefas():
    """Lista de dicts {id, conj, infl, sa0, carga, N, tau, cr, grupo}."""
    T = []

    def add(conj, infl, sa0, carga, N, tau, cr=CR_REF, grupo="", Lx=cs.L):
        i = f"{conj}_{infl}_{carga}_N{N}_tau{tau:g}" + ("" if cr == CR_REF else f"_Cr{cr:g}") + ("" if Lx == cs.L else f"_L{Lx:g}")
        if all(t["id"] != i for t in T):
            T.append({"id": i, "conj": conj, "infl": infl, "sa0": sa0, "carga": carga, "N": N, "tau": tau,
                      "cr": cr, "grupo": grupo, "L": Lx})

    L1, L0 = cs.SA0_S1, cs.SA0_S0
    for infl in ("B5b", "B5c"):
        # refino de malha (S1, carga S1), tau fixo
        for N in (100, 200, 400, 800):
            add("S1", infl, L1, "LS1", N, 0.2, grupo="malha")
        # refino de tau em 800 celulas
        for tau in (0.05, 0.0125):
            add("S1", infl, L1, "LS1", 800, tau, grupo="tau")
        # dt/2 em 400 celulas
        add("S1", infl, L1, "LS1", 400, 0.2, cr=CR_REF / 2, grupo="dt")
        # carga fisica nos dois conjuntos (800 celulas, tau = 0.2)
        add("S1", infl, L0, "LS0", 800, 0.2, grupo="fisico")
        add("S0", infl, L1, "LS1", 800, 0.2, grupo="fisico")
        add("S0", infl, L0, "LS0", 800, 0.2, grupo="fisico")
        # modo casado (i): Sa0 = G phi0 dc/(1-c_s), G = n/dm do PHREEQC
        for cj in ("S1", "S0"):
            for tag, n in (("n1p6029", cs.N_FIS_S1), ("n3p324", cs.N_FIS_S0), ("n4p0", cs.N_PONTE)):
                add(cj, infl, cs.sa0_casado(cj, infl, n), tag, 800, 0.2, grupo="casado")
    # diagnostico do transitorio de formacao da onda (extensao da matriz): dominio 4x maior, mesmo dx de N = 400 (L = 10)
    for conj, infl, ld, sa0 in (("S1", "B5c", "LS1", L1), ("S0", "B5c", "LS1", L1), ("S0", "B5b", "LS1", L1), ("S0", "B5c", "LS0", L0)):
        add(conj, infl, sa0, ld, 1600, 0.2, grupo="diag_L40", Lx=40.0)
    add("S0", "B5c", L1, "LS1", 800, 0.05, grupo="diag_tau")
    add("S0", "B5b", cs.sa0_casado("S0", "B5b", cs.N_PONTE), "n4p0", 1600, 0.2, grupo="diag_L40", Lx=40.0)
    # ---- acrescentadas na revisao (rodada de auditoria 1) ------------------------------------------------------
    # (a) refino em dx com tau pequeno (0,0125): por invariancia de escala (x, t, tau -> x/4, t/4, tau/4) o caso
    #     tau = 0,0125, L = 2,5 e N celulas e a copia reduzida de tau = 0,05, L = 10, N celulas; N = 400/800/1600 da
    #     dx/(v_f tau) = 0,5/0,25/0,125 (v_f tau no regime do S1/salmoura LS1) e permite medir o offset e a largura
    #     contra a onda progressiva analitica (onda_progressiva.py) com refino de dx no tau pequeno.
    for infl in ("B5b", "B5c"):
        for N in (400, 800, 1600, 3200):
            add("S1", infl, L1, "LS1", N, 0.0125, grupo="tau_pequeno", Lx=2.5)
    # (b) refino de malha e de tau tambem com as constantes S0 (carga LS1): a matriz nao diz com qual conjunto
    for infl in ("B5b", "B5c"):
        for N in (100, 200, 400):
            add("S0", infl, L1, "LS1", N, 0.2, grupo="malha_S0")
        for tau in (0.05, 0.0125):
            add("S0", infl, L1, "LS1", 800, tau, grupo="tau_S0")
    # ---- acrescentadas na revisao r2 (auditoria r2) ------------------------------------------------------------
    # (c) refino de malha alem de N = 800 em L = 10, tau = 0,2 (a auditoria r2 mostrou, com um resolvedor independente, que o
    #     erro da janela da matriz nao esta convergido em dx a N = 800): N = 1600 e 3200 para S1 e S0 (salmoura e agua doce,
    #     carga LS1), e N = 6400 para S1/agua doce.
    for conj in ("S1", "S0"):
        for infl in ("B5b", "B5c"):
            for N in (1600, 3200):
                add(conj, infl, L1, "LS1", N, 0.2, grupo="refino_N_r2")
    add("S1", "B5c", L1, "LS1", 6400, 0.2, grupo="refino_N_r2")
    # (d) diagnostico L = 40, N = 1600 (dx = 0,025) para todos os casos fisicos e para os casos do modo casado que falham na
    #     janela da matriz e ainda nao tinham diagnostico
    for conj, infl, ld, sa0 in (("S1", "B5b", "LS1", L1), ("S1", "B5b", "LS0", L0), ("S1", "B5c", "LS0", L0), ("S0", "B5b", "LS0", L0)):
        add(conj, infl, sa0, ld, 1600, 0.2, grupo="diag_L40_r2", Lx=40.0)
    for conj in ("S1", "S0"):
        add(conj, "B5c", cs.sa0_casado(conj, "B5c", cs.N_FIS_S1), "n1p6029", 1600, 0.2, grupo="diag_L40_r2", Lx=40.0)
    return T


def run(t, force=False):
    dest = os.path.join(RES, f"sf_{t['id']}.json")
    if os.path.exists(dest) and not force:
        return None
    c = cs.conj(t["conj"])
    om_in = c["omega_0"] if t["infl"] == "B5b" else 0.0
    N, tau, sa0 = t["N"], t["tau"], t["sa0"]
    Lx = t.get("L", cs.L)
    dx = Lx / N
    dt = t["cr"] * cs.PHI0 * dx / cs.U
    ov = dict(OVERRIDES_COMUNS)
    ov['domain_length'] = Lx
    ov.update(c["overrides"])
    ov.update(mesh_cells=N, tau_salt=tau)
    p = fixed_dt_params(Params.legado().replace(**ov), dt)
    v = cs.U / cs.PHI0
    vf_rh = v / (1.0 + (sa0 / cs.PHI0) * (1 - c["c_s"]) / (c["c_s"] - om_in))      # Rankine-Hugoniot (abs.)
    t_fim = (0.8 * Lx + 2.0 * vf_rh * tau) / vf_rh
    n_steps = int(np.ceil(t_fim / dt))
    m = build_model(p, inlet={"Y": om_in})                       # P1
    set_state(m, Sa=sa0, Y=c["c_s"])                             # P2
    pr = Probe(m)
    xs = x_centres(m)
    ser = {k: [] for k in ("t", "x_f", "Ymax", "Ymin", "Amax", "Sa_min", "Sa_max", "phi_min", "phi_max", "Yout")}
    perfis = {}
    alvo = list(FRACS)

    def cb(mm, got):
        pr(mm, got)
        Sa = mm.field("Sa")[mm.order]
        Y = mm.field("Y")[mm.order]
        A = mm.field("A")[mm.order]
        phi = mm.field("phi")[mm.order]
        xf = Lx - Sa.sum() * dx / sa0
        ser["t"].append(mm.t); ser["x_f"].append(xf)
        ser["Ymax"].append(Y.max()); ser["Ymin"].append(Y.min()); ser["Amax"].append(A.max())
        ser["Sa_min"].append(Sa.min()); ser["Sa_max"].append(Sa.max())
        ser["phi_min"].append(phi.min()); ser["phi_max"].append(phi.max())
        ser["Yout"].append(pr.hist[-1]["Y"])
        if alvo and xf >= alvo[0] * Lx:
            f = alvo.pop(0)
            s = snapshot(mm, extra_rates=True)
            perfis[f] = {k: s[k] for k in ("t", "x", "Sa", "Y", "A", "phi", "S_l", "r_dis_ret", "r_dis_susp", "r_cry")}

    t0 = time.time()
    run_fixed(m, n_steps, dt, on_step=cb)
    tempo = time.time() - t0
    bal = balances_with_inflow(m, pr)
    serie = {k: np.array(v) for k, v in ser.items()}
    vc.grava(cs.TESTE, f"sf_{t['id']}_serie", {k: v.tolist() for k, v in serie.items()}, params=p, patches=PATCHES,
             dx=dx, dt=dt, n_steps=n_steps, n_cuts=m.n_cuts, meta={"tarefa": t})
    linhas = []
    for f, d in perfis.items():
        for i in range(len(d["x"])):
            linhas.append({"frac": f, "t": d["t"], "x": d["x"][i], "Sa": d["Sa"][i], "Y": d["Y"][i], "A": d["A"][i],
                           "phi": d["phi"][i], "S_l": d["S_l"][i], "r_dis_ret": d["r_dis_ret"][i],
                           "r_dis_susp": d["r_dis_susp"][i], "r_cry": d["r_cry"][i]})
    vc.grava(cs.TESTE, f"sf_{t['id']}_perfis", linhas, params=p, patches=PATCHES, dx=dx, dt=dt,
             n_steps=n_steps, n_cuts=m.n_cuts, meta={"tarefa": t})
    resumo = {"tarefa": t, "omega_in": om_in, "c_s": c["c_s"], "omega_0_conjunto": c["omega_0"], "Sa0": sa0,
              "dx": dx, "dt": dt, "n_steps": n_steps, "t_final": m.t, "n_cuts": m.n_cuts,
              "v": v, "vf_RH_abs": vf_rh, "vf_RH_rel": vf_rh / v, "t_fim_previsto": t_fim,
              "Da_dis": dx / (vf_rh * tau), "Cr_tot": cs.U * dt / (cs.PHI0 * dx),
              "salt_err_in": bal["salt_err_in"], "fines_err_in": bal["fines_err_in"],
              "efluente_Y_acum": pr.out["Y"], "influxo_Y_acum": pr.inn["Y"], "efluente_A_acum": pr.out["A"],
              "x_f_final": float(serie["x_f"][-1]), "tempo_cpu_s": tempo,
              "Ymax": float(serie["Ymax"].max()), "Ymin": float(serie["Ymin"].min()),
              "Amax": float(serie["Amax"].max()), "Sa_min": float(serie["Sa_min"].min())}
    vc.grava(cs.TESTE, f"sf_{t['id']}", resumo, params=p, patches=PATCHES, dx=dx, dt=dt, n_steps=n_steps,
             n_cuts=m.n_cuts, csv=False)
    print(f"[{t['id']}] n_steps={n_steps} cuts={m.n_cuts} x_f_final={resumo['x_f_final']:.3f} "
          f"salt_err_in={bal['salt_err_in']:.2e} cpu={tempo:.0f}s", flush=True)
    return resumo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", type=int, default=0)
    ap.add_argument("--nworkers", type=int, default=1)
    ap.add_argument("--only", default="")
    ap.add_argument("--grupo", default="", help="roda so as tarefas deste grupo (ex.: refino_N_r2, diag_L40_r2)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--lista", action="store_true")
    a = ap.parse_args()
    T = tarefas()
    if a.lista:
        for t in T:
            print(t["id"], t["grupo"])
        print(len(T), "rodadas")
        return
    # mais caras primeiro, intercaladas entre os workers
    if a.grupo:
        T = [t for t in T if t["grupo"] == a.grupo]
    T = sorted(T, key=lambda t: -t["N"] * (1 / t["cr"]))
    for i, t in enumerate(T):
        if i % a.nworkers != a.worker or a.only not in t["id"]:
            continue
        run(t, a.force)


if __name__ == "__main__":
    main()
