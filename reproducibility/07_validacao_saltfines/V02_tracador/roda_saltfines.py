# -*- coding: utf-8 -*-
"""V02 - lado saltfines: traçador conservativo por portador, estado bifasico congelado e truncamento.

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake):
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V02_tracador
    PY=python3
    $PY gera_c1.py                               # (gera resultados/estados_bifasicos.json)
    nohup $PY roda_saltfines.py --tudo > resultados/roda_saltfines.log 2>&1 &   # 2 workers
    $PY roda_saltfines.py --lista                # lista as tarefas
    $PY roda_saltfines.py --tarefa a_Y_N50_Cr1   # uma tarefa
  --refazer sobrescreve resultados existentes (padrao: pula tarefas ja gravadas).
  --prefixos byl,bs5 restringe as tarefas aos ids com esses prefixos (revisao 1).
  REVISAO 1 (auditoria r1): familias acrescentadas, mesmo patch P1 de (b) e mesmos Params:
    byl_Sg020_N{100,200,400}_Cr{0.5,1,2}: G_P = 0, salmoura ate 0,8 L/v_l (so a salmoura e traçador);
    bs5_Sg020_N100_Cr1: G_P = 1e-5, horizonte 0,8 L/v_g (ponto de escala em G_P). Nenhum Params novo.

PARAMS ALTERADOS (todos os demais sao os de Params.legado(), o padrao do pacote ate 16/10/2026; L = 100, u = 1, phi0 = 0,3)
  (a) tracador Y (salmoura):  Params.legado(mesh_cells=N, c_inlet=0.0)  [+ dt_init = dt_max = dt, dt_min <= dt]
  (a) tracador C (salmoura):  Params.legado(mesh_cells=N, c_inlet=0.10, c_e=0.0, alpha_diss=0.0, sigma_ai=0.0)
  (b) gas (estado bifasico congelado), S_g = 0,20 e 0,35:
        Params.legado(mesh_cells=N, c_inlet=F_C(S_g), chi_gas_fines=1.0, lambda_fines=0.0, lambda_salt=0.0,
               sigma_ai=0.0, alpha_diss=0.0, c_e=0.0)  [+ dt fixo]
      F_C(S_g) = fluxo fracionario de CO2 do estado inicial (lido de resultados/estados_bifasicos.json).
  (d) truncamento: Params.legado(domain_length=L, mesh_cells=L/dx) padrao [+ dt_init = dt_max = 0,005]
  dt fixo por harness_saltfines.fixed_dt_params; marcha por passos nominais com m.step(dt) (equivalente a
  run_fixed); em (a), se o Newton falhar, o passo nominal e completado com sub-passos e n_cuts > 0 e registrado.

PATCHES DE TEMPO DE EXECUCAO (harness_saltfines.py; nada e editado no pacote)
  (a) tracadores: nenhum (nem P1 nem P2).
  (b) P1 build_model(initial={'C': C_from_sg(p, S_g)}, inlet={'P': G_P}): estado bifasico uniforme
      e fluxo fracionario de entrada de P (G_P = psi_g P_in; G_P = 1e-5 nas tarefas b_* e bs5_*, 1e-3 (valor
      literal da matriz) nas bl_*, 1e-4 nas bs_* e 0 nas by_* e byl_*, onde so a salmoura e traçador; ver LEIAME, secao de desvios). O fluxo de entrada de C e
      c_inlet = F_C do estado (Params), de modo que C permanece uniforme. Y entra com 0 (padrao).
  (d) nenhum.
  P2 (set_state): nao usado.

Saidas (resultados/): sf_<tarefa>.json (config, metricas por rodada, perfis nos instantes de interesse,
  balancos) e sf_efl_<tarefa>.csv (efluente em t_n - dt/2) para as tarefas (a).
"""
import argparse
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

import v02_util as U
from v02_util import vc

PATCH_B = ["P1: build_model(initial={'C': C_from_sg(p, S_g)}, inlet={'P': G_P})  [G_P = 1e-5 nas tarefas b_* e bs5_*, 1e-3 nas bl_*, 1e-4 nas bs_*, 0 nas by_* e byl_* (so salmoura)]"]
F_PERFIL_A = (0.1, 0.2, 0.4, 0.6, 0.8, 1.0)        # perfis em fracao de PV (quando n e inteiro)
F_PERFIL_G = (0.1, 0.2, 0.4, 0.6, 0.8)             # perfis do portador do gas: fracao de L/v_g
F_PERFIL_L = (0.1, 0.2, 0.4, 0.6, 0.8)             # perfis da salmoura no estado bifasico: fracao de L/v_l (os que cabem no horizonte)
PIN_B = 1.0e-5                                     # G_P da familia principal de (b) (spec: 1e-3, ver LEIAME)
PASSOS_INICIAIS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256)
HORIZ_L = 0.4                                      # horizonte da salmoura com P presente em (b), S_g = 0,20 (spec: 0,8)
HORIZ_L_BYL = 0.8                                  # familia byl_ (sem P, S_g = 0,20): horizonte completo da especificacao


# --------------------------------------------------------------------------- tarefas
def lista_tarefas():
    T = []
    for tr in ("Y", "C"):
        for N in U.NS_A:
            for cr in U.CRS:
                n = round(60.0 / (cr * U.PHI0 * U.L / N))
                T.append({"id": f"a_{tr}_N{N}_Cr{cr:g}", "grupo": "a", "tr": tr, "N": N, "Cr": cr, "custo": n * (0.07 + 2e-4 * N)})
    for cr in (0.25, 4.0):
        N = 200
        n = round(60.0 / (cr * U.PHI0 * U.L / N))
        T.append({"id": f"a_Y_N{N}_Cr{cr:g}", "grupo": "a", "tr": "Y", "N": N, "Cr": cr, "custo": n * (0.07 + 2e-4 * N)})
    est = U.estados_bifasicos()
    for Sg in U.SG_B:
        e = est[f"{Sg:.2f}"]
        for N in U.NS_B:
            for cr in U.CRS:
                n = 0.8 * N / cr
                nl = n
                if Sg < 0.3:
                    nl = max(n, HORIZ_L * N * (e["v_g"] / e["v_l"]) / cr)
                # principal: P_in pequeno (deriva de fundo ~1e-5, ver LEIAME); horizonte longo da salmoura em S_g = 0,20
                T.append({"id": f"b_{U.tag_sg(Sg)}_N{N}_Cr{cr:g}", "grupo": "b", "Sg": Sg, "N": N, "Cr": cr, "pin": PIN_B,
                          "custo": nl * (0.12 + 3e-4 * N)})
                # literal da matriz (G_P = 1e-3), horizonte do gas apenas
                T.append({"id": f"bl_{U.tag_sg(Sg)}_N{N}_Cr{cr:g}", "grupo": "b", "Sg": Sg, "N": N, "Cr": cr, "pin": U.G_P,
                          "so_gas": True, "custo": n * (0.12 + 3e-4 * N)})
        # so a salmoura (P_in = 0): portador da salmoura num estado bifasico sem a deriva causada por P
        for N in U.NS_B:
            for cr in U.CRS:
                T.append({"id": f"by_{U.tag_sg(Sg)}_N{N}_Cr{cr:g}", "grupo": "b", "Sg": Sg, "N": N, "Cr": cr, "pin": 0.0,
                          "so_gas": True, "custo": 0.8 * N / cr * (0.12 + 3e-4 * N)})
        # escala da deriva com P_in (N = 100, Cr = 1)
        T.append({"id": f"bs_{U.tag_sg(Sg)}_N100_Cr1", "grupo": "b", "Sg": Sg, "N": 100, "Cr": 1.0, "pin": 1.0e-4, "so_gas": True,
                  "custo": 80 * 0.15})
    # --- acrescentadas na revisao 1 (auditoria r1)
    # (i) ponto G_P = 1e-5 de S_g = 0,20 no mesmo horizonte das rodadas bs_ (a familia principal tem outro horizonte)
    T.append({"id": "bs5_Sg020_N100_Cr1", "grupo": "b", "Sg": 0.20, "N": 100, "Cr": 1.0, "pin": 1.0e-5, "so_gas": True, "custo": 80 * 0.15})
    # (ii) salmoura sem P em S_g = 0,20 ate 0,8 L/v_l (frente em x = 80), horizonte completo da especificacao
    e20 = est[f"{0.20:.2f}"]
    for N in U.NS_B:
        for cr in U.CRS:
            dt_ = cr * U.PHI0 * (U.L / N) / (U.U * e20["psi_g"])
            nl = HORIZ_L_BYL * U.L / (e20["v_l"] * dt_)
            T.append({"id": f"byl_Sg020_N{N}_Cr{cr:g}", "grupo": "b", "Sg": 0.20, "N": N, "Cr": cr, "pin": 0.0,
                      "horiz_l": HORIZ_L_BYL, "custo": nl * (0.05 + 1e-4 * N)})
    for dx in (0.25, 0.125, 0.0625):
        N = int(round(100.0 / dx))
        T.append({"id": f"d_dx{dx:g}", "grupo": "d", "dx": dx, "custo": 300 * (0.07 + 3e-4 * N) * 1.3})
    return T


# --------------------------------------------------------------------------- utilidades
def arr(m, campo):
    from harness_saltfines import IDX
    return m.Z.subfunctions[IDX[campo]].dat.data_ro[m.order].copy()


def perfis_a(N, cr, n_total):
    """Passos (n) em que ha perfil: f*N/cr inteiro."""
    out = {}
    for f in F_PERFIL_A:
        nf = f * N / cr
        if abs(nf - round(nf)) < 1e-9 and 1 <= round(nf) <= n_total:
            out[int(round(nf))] = f
    for ne in PASSOS_INICIAIS:                       # perfis iniciais (janela sem truncamento da cauda direita)
        if 1 <= ne <= n_total and ne not in out:
            out[ne] = ne * cr / N                    # fracao de PV efetiva
    return out


def grava_tarefa(tid, dados, params, patches, dx, dt, n_steps, n_cuts, extra_meta=None):
    meta = {"tarefa": tid}
    if extra_meta:
        meta.update(extra_meta)
    vc.grava(U.TESTE, "sf_" + tid, dados, params=params, patches=patches, dx=dx, dt=dt, n_steps=n_steps,
             n_cuts=n_cuts, meta=meta, csv=False)


# --------------------------------------------------------------------------- (a)
def run_a(t):
    """Marcha por passos NOMINAIS de tamanho dt (equivalente a run_fixed). Se o Newton falhar, o proprio
    Model corta o passo; o passo nominal e entao completado com sub-passos (m.step(restante)), de modo que
    os instantes t_n = n dt permanecem alinhados. O DG0 de referencia e avancado com a mesma sequencia de
    sub-passos. Os cortes ficam registrados (n_cuts, `subpassos`)."""
    import harness_saltfines as H
    from saltfines import Params
    tr, N, cr = t["tr"], t["N"], t["Cr"]
    dx = U.L / N
    dt = cr * U.PHI0 * dx / U.U
    if tr == "Y":
        p0 = Params.legado(mesh_cells=N, c_inlet=0.0)
    else:
        p0 = Params.legado(mesh_cells=N, c_inlet=U.C_TRACER, c_e=0.0, alpha_diss=0.0, sigma_ai=0.0)
    p = H.fixed_dt_params(p0, dt)
    n_total = int(round(60.0 / dt))
    assert abs(n_total * dt - 60.0) < 1e-9
    dg = U.dg0()
    c_ref = np.zeros(N)
    campo, esc = ("Y", U.OMEGA0) if tr == "Y" else ("C", U.C_TRACER)
    snaps_n = perfis_a(N, cr, n_total)
    t0 = time.time()
    m = H.build_model(p)
    pr = H.Probe(m)
    cr_obs = H.courant(m, dt)["Cr_l"]
    e_ref, e_bulk, e_cauda = 0.0, 0.0, 0.0            # todas as celulas; c_ref > 1e-3; c_ref <= 1e-3
    perfis, c_last, efl_t, efl_flux, subpassos = {}, [], [], [], {}
    for n in range(1, n_total + 1):
        resto, seq, fluxo = dt, [], 0.0
        while resto > 1.0e-9 * dt:
            got = m.step(resto)
            pr(m, got)
            fluxo += got * pr.hist[-1][campo]
            c_ref = dg.passo_dg0(c_ref, 1.0, cr * got / dt, 0.0)
            seq.append(got)
            resto -= got
        if len(seq) > 1:
            subpassos[str(n)] = seq
        a = arr(m, campo)
        c = (1.0 - a / esc) if tr == "Y" else a / esc
        ee = np.abs(c - c_ref)
        bulk = c_ref > 1.0e-3
        e_ref = max(e_ref, float(np.max(ee)))
        if bulk.any():
            e_bulk = max(e_bulk, float(np.max(ee[bulk])))
        if (~bulk).any():
            e_cauda = max(e_cauda, float(np.max(ee[~bulk])))
        c_last.append(float(c[-1]))
        efl_t.append(n * dt - dt / 2.0)
        efl_flux.append(fluxo / dt)
        if n in snaps_n:
            perfis[str(n)] = {"f_PV": snaps_n[n], "t": m.t, "c": c.tolist()}
    bal = H.balances_with_inflow(m, pr)
    fl = np.array(efl_flux) / U.U
    efl_c = (1.0 - fl / esc) if tr == "Y" else fl / esc
    c_cell = np.array(c_last)
    espurio = {k: float(np.max(np.abs(arr(m, k)))) for k in ("A", "M", "P", "Sa", "Sf", "D")}
    if tr == "Y":
        espurio["C"] = float(np.max(np.abs(arr(m, "C"))))
    dados = {"tr": tr, "N": N, "dx": dx, "Cr": cr, "Cr_obs": cr_obs, "dt": dt, "n_steps": n_total, "n_substeps": m.n_steps,
             "n_cuts": m.n_cuts, "subpassos": subpassos, "t_final": m.t, "E_ref": e_ref, "E_ref_bulk": e_bulk, "E_ref_cauda": e_cauda,
             "balancos": bal, "espurio": espurio, "E_efl_probe_vs_celula": float(np.max(np.abs(efl_c - c_cell))),
             "perfis": perfis, "tempo_s": round(time.time() - t0, 1), "alpha_num": U.alpha_num(dx, cr), "v": U.U / U.PHI0}
    grava_tarefa(t["id"], dados, p, [], dx, dt, n_total, m.n_cuts)
    vc.grava(U.TESTE, "sf_efl_" + t["id"], {"n": list(range(1, n_total + 1)), "t_n": [n * dt for n in range(1, n_total + 1)],
                                            "t_eff": efl_t, "c": efl_c.tolist(), "c_celula_N": c_cell.tolist()})
    return dados


# --------------------------------------------------------------------------- (b)
def run_b(t):
    import harness_saltfines as H
    from saltfines import Params
    Sg, N, cr, pin = t["Sg"], t["N"], t["Cr"], t["pin"]
    est = U.estados_bifasicos()[f"{Sg:.2f}"]
    dx = U.L / N
    dt = cr * U.PHI0 * dx / (U.U * est["psi_g"])
    cr_g = U.U * est["psi_g"] * dt / (U.PHI0 * dx)
    cr_l = U.U * est["psi_l"] * dt / (U.PHI0 * dx)
    p0 = Params.legado(mesh_cells=N, c_inlet=est["F_C"], chi_gas_fines=1.0, lambda_fines=0.0, lambda_salt=0.0,
                sigma_ai=0.0, alpha_diss=0.0, c_e=0.0)
    p = H.fixed_dt_params(p0, dt)
    n_P = int(round(0.8 * N / cr))
    n_total = n_P
    horiz_l = t.get("horiz_l", HORIZ_L)
    if Sg < 0.3 and not t.get("so_gas"):
        n_total = max(n_P, int(round(horiz_l * U.L / (est["v_l"] * dt))))
    # instantes de perfil
    snaps = {}
    for f in F_PERFIL_G:
        nf = f * N / cr
        if abs(nf - round(nf)) < 1e-9:
            snaps.setdefault(int(round(nf)), []).append(("g", f))
    for ne in PASSOS_INICIAIS:
        if 1 <= ne <= n_total:
            snaps.setdefault(ne, []).append(("e", ne))
    if not t.get("so_gas"):
        for f in F_PERFIL_L:
            nf = int(round(f * U.L / (est["v_l"] * dt)))
            if 1 <= nf <= n_total and f <= horiz_l + 1e-12:
                snaps.setdefault(nf, []).append(("l", f))
        snaps.setdefault(n_P, []).append(("fim_gas", 0.8))
        snaps.setdefault(n_total, []).append(("fim", None))
    refP = U.ref_dg0(N, cr_g, n_total)
    refY = U.ref_dg0(N, cr_l, n_total)
    t0 = time.time()
    m = H.build_model(p, inlet={"P": pin}, initial={"C": est["C0"]})     # pin = 0: so a salmoura (P nao entra)
    pr = H.Probe(m)
    cr_obs = H.courant(m, dt)
    est_t0 = {n: float(H.cell_values(m, getattr(m.state, n))[0]) for n in ("psi_g", "psi_l", "f", "S_l", "S_g")}
    C0, Sl0 = est["C0"], est["S_l"]
    acc = {"E_P": 0.0, "E_Y": 0.0, "drift_C": 0.0, "drift_Sl": 0.0, "drift_Sg": 0.0}
    perfis = {}

    def tira_perfil(mm):
        n = mm.n_steps
        return {"n": n, "t": mm.t, "tags": [list(x) for x in snaps.get(n, [])],
                "P": arr(mm, "P").tolist(), "Y": arr(mm, "Y").tolist(),
                "psi_g": H.cell_values(mm, mm.state.psi_g).tolist(), "psi_l": H.cell_values(mm, mm.state.psi_l).tolist(),
                "S_l": H.cell_values(mm, mm.state.S_l).tolist(), "S_g": H.cell_values(mm, mm.state.S_g).tolist()}

    def on_step(mm, got):
        n = mm.n_steps
        P = arr(mm, "P")
        Y = arr(mm, "Y")
        Cc = arr(mm, "C")
        if pin > 0:
            acc["E_P"] = max(acc["E_P"], float(np.max(np.abs(P * est["psi_g"] / pin - refP[n]))))
        acc["E_Y"] = max(acc["E_Y"], float(np.max(np.abs((1.0 - Y / U.OMEGA0) - refY[n]))))
        acc["drift_C"] = max(acc["drift_C"], float(np.max(np.abs(Cc - C0)) / C0))
        pr(mm, got)
        if n in snaps or n % 20 == 0:
            if n in snaps:
                perfis[str(n)] = tira_perfil(mm)
                sl, sg = np.array(perfis[str(n)]["S_l"]), np.array(perfis[str(n)]["S_g"])
            else:
                sl = H.cell_values(mm, mm.state.S_l)
                sg = H.cell_values(mm, mm.state.S_g)
            acc["drift_Sl"] = max(acc["drift_Sl"], float(np.max(np.abs(sl - Sl0))))
            acc["drift_Sg"] = max(acc["drift_Sg"], float(np.max(np.abs(sg - est["S_g"]))))

    H.run_fixed(m, n_total, dt, on_step=on_step)
    bal = H.balances_with_inflow(m, pr)
    espurio = {k: float(np.max(np.abs(arr(m, k)))) for k in ("A", "M", "Sa", "Sf", "D", "N")}
    dados = {"Sg": Sg, "N": N, "dx": dx, "Cr_g": cr, "Cr_g_obs": cr_obs["Cr_g"], "Cr_l_obs": cr_obs["Cr_l"], "Cr_l_nominal": cr_l,
             "dt": dt, "n_steps": m.n_steps, "n_P": n_P, "n_total": n_total, "n_cuts": m.n_cuts, "t_final": m.t,
             "pin": pin, "estado": est, "estado_t0_modelo": est_t0, "E_ref_P": acc["E_P"], "E_ref_Y": acc["E_Y"],
             "drift_C": acc["drift_C"], "drift_Sl": acc["drift_Sl"], "drift_Sg": acc["drift_Sg"],
             "balancos": bal, "espurio": espurio, "perfis": perfis, "v_g": est["v_g"], "v_l": est["v_l"],
             "alpha_num_g": U.alpha_num(dx, cr_g), "alpha_num_l": U.alpha_num(dx, cr_l),
             "tempo_s": round(time.time() - t0, 1)}
    grava_tarefa(t["id"], dados, p, PATCH_B, dx, dt, m.n_steps, m.n_cuts,
                 {"inlet_P": pin, "initial_C": est["C0"]})
    return dados


# --------------------------------------------------------------------------- (d)
def run_d(t):
    import harness_saltfines as H
    from saltfines import Params
    dx = t["dx"]
    dt, n = 0.005, 300
    out = {"dx": dx, "dt": dt, "n_passos": n}
    snaps = {}
    t0 = time.time()
    for rotulo, Ld in (("L100", 100.0), ("L10", 10.0)):
        N = int(round(Ld / dx))
        p = H.fixed_dt_params(Params.legado(domain_length=Ld, mesh_cells=N), dt)
        m = H.build_model(p)
        H.run_fixed(m, n, dt)
        s = H.snapshot(m, extra_rates=False)
        snaps[rotulo] = {k: np.asarray(s[k]) for k in H.FIELDS + ("S_l", "S_g", "x")}
        out[rotulo] = {"N": N, "n_cuts": m.n_cuts, "t": m.t,
                       "x_frente_CO2": float(s["x"][np.asarray(s["C"]) > 1e-3 * p.c_inlet].max())}
        if rotulo == "L10":
            p10 = p
    nL = out["L10"]["N"]
    e_abs, e_rel, ref = {}, {}, {}
    for k in H.FIELDS + ("S_l", "S_g"):
        zl = snaps["L100"][k][:nL]
        zs = snaps["L10"][k]
        d = float(np.max(np.abs(zs - zl)))
        den = float(np.max(np.abs(zl)))
        e_abs[k] = d
        ref[k] = den
        e_rel[k] = d / den if den > 0 else None
    out.update({"e_trunc_abs": e_abs, "max_abs_campo": ref, "e_trunc_rel": e_rel,
                "e_trunc": max(v for v in e_rel.values() if v is not None),
                "campos_identicamente_nulos": [k for k, v in ref.items() if v == 0.0],
                "x_max_comparado": float(snaps["L100"]["x"][nL - 1]), "tempo_s": round(time.time() - t0, 1)})
    grava_tarefa(t["id"], out, p10, [], dx, dt, n, out["L100"]["n_cuts"] + out["L10"]["n_cuts"])
    return out


RUN = {"a": run_a, "b": run_b, "d": run_d}


def executa(t, refazer=False):
    destino = os.path.join(U.RES, "sf_" + t["id"] + ".json")
    if os.path.exists(destino) and not refazer:
        print("pula", t["id"], flush=True)
        return
    t0 = time.time()
    try:
        r = RUN[t["grupo"]](t)
        print(f"ok {t['id']} ({time.time() - t0:.0f} s) n_cuts={r.get('n_cuts', r.get('L100', {}).get('n_cuts'))}", flush=True)
    except Exception as exc:               # noqa: BLE001
        print(f"FALHOU {t['id']}: {type(exc).__name__}: {exc}", flush=True)
        vc.grava(U.TESTE, "sf_FALHA_" + t["id"], {"erro": f"{type(exc).__name__}: {exc}", "tarefa": t}, csv=False)


def particiona(tarefas, nw):
    cargas = [0.0] * nw
    grupos = [[] for _ in range(nw)]
    for t in sorted(tarefas, key=lambda x: -x["custo"]):
        i = cargas.index(min(cargas))
        grupos[i].append(t)
        cargas[i] += t["custo"]
    return grupos, cargas


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lista", action="store_true")
    ap.add_argument("--tudo", action="store_true")
    ap.add_argument("--tarefa")
    ap.add_argument("--grupo")
    ap.add_argument("--prefixos", help="lista separada por virgula: so tarefas cujo id comeca por um destes prefixos")
    ap.add_argument("--worker", type=int)
    ap.add_argument("--nworkers", type=int, default=2)
    ap.add_argument("--refazer", action="store_true")
    a = ap.parse_args()
    sys.argv = sys.argv[:1]          # o PETSc nao deve ver as opcoes deste script
    T = lista_tarefas()
    if a.grupo:
        T = [t for t in T if t["grupo"] == a.grupo]
    if a.prefixos:
        pf = tuple(a.prefixos.split(","))
        T = [t for t in T if t["id"].startswith(pf)]
    if a.lista:
        g, c = particiona(T, a.nworkers)
        for t in T:
            print(t["id"], round(t["custo"]))
        print("carga estimada por worker (s):", [round(x) for x in c])
        return
    if a.tarefa:
        for t in T:
            if t["id"] == a.tarefa:
                executa(t, True)
        return
    if a.worker is not None:
        g, _ = particiona(T, a.nworkers)
        for t in g[a.worker]:
            executa(t, a.refazer)
        return
    if a.tudo:
        env = dict(os.environ, OMP_NUM_THREADS="1")
        extra = (["--refazer"] if a.refazer else []) + (["--grupo", a.grupo] if a.grupo else []) + (["--prefixos", a.prefixos] if a.prefixos else [])
        procs = [subprocess.Popen([vc.PY, os.path.abspath(__file__), "--worker", str(i), "--nworkers", str(a.nworkers)] + extra,
                                  env=env) for i in range(a.nworkers)]
        for p_ in procs:
            p_.wait()
        print("todos os workers terminaram", [p_.returncode for p_ in procs])


if __name__ == "__main__":
    main()
