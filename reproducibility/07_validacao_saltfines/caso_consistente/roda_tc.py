# -*- coding: utf-8 -*-
"""Rodadas do caso termodinamicamente consistente (TC), o caso padrao do saltfines desde 16/10/2026.

Uso:
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/caso_consistente
    PY=python3
    $PY roda_tc.py --lista              # rodadas e saidas, sem rodar
    $PY roda_tc.py --id TC-B            # uma rodada (um processo por rodada; ver lanca_tc.sh)

Rodadas (PROPOSTA.md, secoes 4, 5 e 8):
    TC-B                 caso_TC_B.json (= Params() do pacote), L = 100, 1000 celulas, 10 PVI
    TC-A                 caso_TC_A.json (sigma_ai = 0, c_e = 0), idem: o nucleo termodinamico
    TC-A_L12_N120_dt0.02 TC-A no dominio truncado L' = 12 com dx = 0,1 e dt_max = 0,02 (identidade de truncamento)
    TC-A_L12_N240_dt0.02 dx = 0,05
    TC-A_L12_N120_dt0.01 dt_max = 0,01
    TC-A_L12_N240_dt0.01 dx = 0,05 e dt_max = 0,01 (refino conjunto)
    TC-A_L12_N480_dt0.005 dx = 0,025 e dt_max = 0,005 (tendencia do sal fantasma)
    TC-B_V12B_N800       TC-B no protocolo do caso base do V12 (800 celulas, amostras de 0,02 PVI com 0,35, ate 0,42)
    TC-B_V12L_N400       TC-B no protocolo das rodadas longas do V12 (400 celulas, 0,02 ate 0,5 e 0,1 ate 10 PVI)
    CV-N{125..8000}      estudo de convergencia em malhas aninhadas, dt_max = 20/N, monitor do Newton (Secao 3.2 da tese)
Todas as rodadas param em t = 300 (10 PVI do dominio de L = 100) e amostram nos MESMOS instantes do
caso padrao, t_i = min(0,25 i, 10)/(1/30). A marcha copia a regra de `Model.advance_to` (fecha cada alvo sem
passo degenerado), de modo que TC-B reproduz `saltfines evaluate caso_base.json` passo a passo, e as
rodadas truncadas tem a mesma sequencia de dt da rodada completa enquanto nao houver corte de Newton.

Params: os do JSON do caso; nas truncadas, domain_length = 12, mesh_cells = N, dt_max (e dt_init <= dt_max).
Nenhum patch de tempo de execucao: o Model e o do pacote. Do harness so se usam leituras (Probe, snapshot).

Saidas (resultados/):
    <id>.npz   serie por passo (t, dt, iteracoes de Newton, posicoes da frente seca por quatro criterios,
               omega maximo / c_s, estado das tres primeiras celulas), eventos por celula (secagem,
               inicio da cristalizacao) e perfis em todas as amostras
    <id>.json  metadados, Params completos, observaveis e balancos em cada amostra, balancos finais
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import json
import os
import sys
import time

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
sys.path.insert(0, RAIZ)
RES = os.path.join(AQUI, "resultados")

PVI_FIM = 10.0
AMOSTRA = 0.25
PVI_ESCALA = 1.0 / 30.0          # u/(phi0 L) do dominio de L = 100: PVI -> t


def rodadas():
    R = {"TC-B": dict(caso="caso_TC_B.json"), "TC-A": dict(caso="caso_TC_A.json")}
    for N, dt in ((120, 0.02), (240, 0.02), (120, 0.01), (240, 0.01), (480, 0.005)):
        R[f"TC-A_L12_N{N}_dt{dt:g}"] = dict(caso="caso_TC_A.json", L=12.0, N=N, dt_max=dt)
    b = [round(0.02 * i, 10) for i in range(1, 18)] + [0.35] + [round(0.36 + 0.02 * i, 10) for i in range(4)]
    lg = [round(0.02 * i, 10) for i in range(1, 26)] + [round(0.5 + 0.1 * k, 10) for k in range(1, 96)]
    R["TC-B_V12B_N800"] = dict(caso="caso_TC_B.json", N_cheio=800, alvos_pvi=b)
    R["TC-B_V12L_N400"] = dict(caso="caso_TC_B.json", N_cheio=400, alvos_pvi=lg)
    # --- tese, caso base = TC-B (20/10/2026): historico fino e verificacao refeita com o caso consistente
    R["BC-hist_N1000"] = dict(caso="caso_TC_B.json", N_cheio=1000, alvos_pvi=lg)
    for tau in (2.0, 0.5, 0.1, 0.02):                                  # limite cinetico tau_s -> 0
        R[f"VK-tau{tau:g}"] = dict(caso="caso_TC_B.json", over=dict(tau_salt=tau), leve=True)
    lento = dict(tau_salt=1.0, lambda_salt=0.2, lambda_fines=0.2, tau_strand=0.25)
    for N in (150, 300, 600):                                          # refino conjunto dt = 8/N
        dt = 8.0 / N
        R[f"VR-base_N{N}"] = dict(caso="caso_TC_B.json", N_cheio=N, over=dict(dt_max=dt, dt_init=min(dt, 5e-3)), leve=True)
        R[f"VR-lento_N{N}"] = dict(caso="caso_TC_B.json", N_cheio=N, over=dict(lento, dt_max=dt, dt_init=min(dt, 5e-3)), leve=True)
    for N, dt in ((500, 0.04), (2000, 0.01), (4000, 0.005)):           # o proprio caso base, Courant constante
        R[f"VR-bc_N{N}"] = dict(caso="caso_TC_B.json", N_cheio=N, over=dict(dt_max=dt, dt_init=min(dt, 5e-3)), leve=True)
    for dt in (0.08, 0.04, 0.02, 0.01):                                # teto de dt, 200 celulas
        R[f"VT-dt{dt:g}"] = dict(caso="caso_TC_B.json", N_cheio=200, over=dict(dt_max=dt, dt_init=min(dt, 5e-3)), leve=True)
    # --- estudo de convergencia em malhas aninhadas (como no artigo do EMC 2027, agora com o caso base TC-B):
    #     N = 125 * 2^m, dt_max = 20/N (Courant constante), amostras no deslocamento (0,05 a 0,20) e a cada 0,25 ate 10;
    #     o monitor do SNES grava a norma do residuo de cada iteracao de Newton
    cv = [0.05, 0.10, 0.15, 0.20] + [round(0.25 * i, 10) for i in range(1, 41)]
    for m_ in range(7):
        N = 125 * 2 ** m_
        dt = 20.0 / N
        R[f"CV-N{N}"] = dict(caso="caso_TC_B.json", N_cheio=N, over=dict(dt_max=dt, dt_init=min(dt, 5e-3)),
                             leve=True, monitor=True, alvos_pvi=cv)
    return R


def params_da_rodada(r):
    from saltfines import CaseFile, Params
    c = CaseFile.load(os.path.join(AQUI, r["caso"]))
    p = c.params()
    if r["caso"] == "caso_TC_B.json":
        assert p == Params(), "caso_TC_B.json deixou de ser o caso padrao do pacote"
    if "L" in r:
        p = p.replace(domain_length=r["L"], mesh_cells=r["N"], dt_max=r["dt_max"],
                      dt_init=min(p.dt_init, r["dt_max"]))
    if "N_cheio" in r:
        p = p.replace(mesh_cells=r["N_cheio"])
    if "over" in r:
        p = p.replace(**r["over"])
    return c, p


def alvos(r=None):
    if r is not None and "alvos_pvi" in r:
        return [v / PVI_ESCALA for v in r["alvos_pvi"]]
    n = int(round(PVI_FIM / AMOSTRA))
    return [min(i * AMOSTRA, PVI_FIM) / PVI_ESCALA for i in range(1, n + 1)]


def cruzamento(x, s, nivel):
    """Primeiro x (a partir da entrada) em que s sobe atraves de `nivel`, interpolado; 0 se s >= nivel em x[0]."""
    abaixo = s < nivel
    if not abaixo[0]:
        return 0.0
    k = int(np.argmax(~abaixo)) if (~abaixo).any() else len(s) - 1
    if k == 0 or abaixo[k]:
        return float(x[-1])
    x0, x1, s0, s1 = x[k - 1], x[k], s[k - 1], s[k]
    return float(x0 + (nivel - s0) * (x1 - x0) / (s1 - s0))


def roda(rid, r):
    from saltfines import Model
    import harness_saltfines as H

    t0 = time.time()
    c, p = params_da_rodada(r)
    m = Model(p)
    pr = H.Probe(m)
    x = H.x_centres(m)
    N, dx = len(x), p.dx
    snes = m.solver.snes

    serie = {k: [] for k in ("t", "dt", "its", "x_crit1", "x_crit2", "x_crit3", "x_030", "omega_max_cs",
                             "c0_S_l", "c0_omega", "c0_Y", "c0_A", "c0_Sa",
                             "c1_S_l", "c1_omega", "c1_Sa", "c2_S_l", "c2_omega", "c2_Sa")}
    first_dry = np.full(N, -1.0)            # S_l < 1e-6 pela primeira vez
    sl_next = np.full(N, np.nan)            # S_l/s_wr da celula seguinte nesse passo
    onset_t = np.full(N, -1.0)              # primeiro cristal (phi A + Sa > 1e-10)
    onset_omega = np.full(N, np.nan)        # omega nesse passo
    onset_omega_prev = np.full(N, np.nan)   # omega no passo anterior (cerca o instante de inicio)
    omega_prev = None

    leve = bool(r.get("leve"))

    # monitor do Newton: norma do residuo em cada iteracao de cada tentativa de passo (inclusive as cortadas)
    res_norma, res_tentativa, tentativa = [], [], [0]
    if r.get("monitor"):
        def _monitor(snes_, it, rnorm):
            if it == 0:
                tentativa[0] += 1
            res_norma.append(float(rnorm))
            res_tentativa.append(tentativa[0])
        snes.setMonitor(_monitor)
        serie["tentativa"] = []

    def gancho(dt):
        if "tentativa" in serie:
            serie["tentativa"].append(tentativa[0])          # tentativa que produziu o passo aceito
        if leve:              # verificacao: so a marcha e o Newton; perfis e observaveis nas amostras
            serie["t"].append(m.t)
            serie["dt"].append(dt)
            serie["its"].append(snes.getIterationNumber())
            return None
        pr(m, dt)
        sl = m.field("S_l")[m.order]
        om = m.field("omega")[m.order]
        A = m.field("A")[m.order]
        Sa = m.field("Sa")[m.order]
        phi = m.field("phi")[m.order]
        Y = m.field("Y")[m.order]
        serie["t"].append(m.t)
        serie["dt"].append(dt)
        serie["its"].append(snes.getIterationNumber())
        c1, c2, c3 = sl < p.s_wr / 2, sl < 2 * p.sl_film, sl < 1e-6
        serie["x_crit1"].append(float(x[c1].max()) if c1.any() else 0.0)
        serie["x_crit2"].append(float(x[c2].max()) if c2.any() else 0.0)
        serie["x_crit3"].append(float(x[c3].max()) if c3.any() else 0.0)
        serie["x_030"].append(cruzamento(x, sl, 0.30))
        molhado = sl > 1e-3
        serie["omega_max_cs"].append(float(om[molhado].max() / p.c_s) if molhado.any() else np.nan)
        for j, nome in ((0, "c0"), (1, "c1"), (2, "c2")):
            serie[f"{nome}_S_l"].append(float(sl[j]))
            serie[f"{nome}_omega"].append(float(om[j]))
            serie[f"{nome}_Sa"].append(float(Sa[j]))
        serie["c0_Y"].append(float(Y[0]))
        serie["c0_A"].append(float(A[0]))
        novo = c3 & (first_dry < 0)
        for i in np.nonzero(novo)[0]:
            first_dry[i] = m.t
            if i + 1 < N:
                sl_next[i] = sl[i + 1] / p.s_wr
        cristal = (phi * A + Sa) > 1e-10
        novo = cristal & (onset_t < 0)
        for i in np.nonzero(novo)[0]:
            onset_t[i] = m.t
            onset_omega[i] = om[i]
            if omega_prev is not None:
                onset_omega_prev[i] = omega_prev[i]
        return om

    # marcha: a regra de Model.advance_to, com o gancho a cada passo aceito
    amostras = []
    perfis = []
    for t_alvo in alvos(r):
        eps = max(p.dt_min, 1.0e-12 * max(1.0, abs(t_alvo)))
        while t_alvo - m.t > eps:
            restante, dt = t_alvo - m.t, m.dt_next
            if restante <= 1.05 * dt:
                dt = restante
            elif restante < 2.0 * dt:
                dt = 0.5 * restante
            dt_ac = m.step(dt)
            omega_prev = gancho(dt_ac)
        obs = {k: float(v) for k, v in m.observables().items()}
        obs.update(n_steps=m.n_steps, n_cuts=m.n_cuts, t=m.t, pvi_100=m.t * PVI_ESCALA,
                   tempo_s=time.time() - t0)
        amostras.append(obs)
        perfis.append(H.snapshot(m, extra_rates=True))
        print(f"[{rid}] PVI_100 {m.t * PVI_ESCALA:6.2f} | skin_k {obs['skin_k']:10.4f} | k_glob "
              f"{obs['k_glob']:.5f} | x_030 {(serie['x_030'][-1] if serie['x_030'] else float('nan')):.3f} | "
              f"passos {m.n_steps} | cortes {m.n_cuts} "
              f"| {obs['tempo_s'] / 60:.1f} min", flush=True)

    be = m.balance_errors()
    bi = (H.balances_with_inflow(m, pr) if not leve
          else {"salt_err_in": float("nan"), "fines_err_in": float("nan")})   # modo leve: Probe nao acumulou
    fin = perfis[-1]
    fantasma = float(np.sum(np.maximum(fin["phi"] * (fin["C"] - (1 - fin["A"] - fin["P"])), 0.0)) * dx)
    meta = dict(id=rid, caso=r["caso"], L=p.domain_length, N=N, dx=dx, dt_max=p.dt_max,
                pvi_fim_100=alvos(r)[-1] * PVI_ESCALA,
                alvos_pvi_100=[a * PVI_ESCALA for a in alvos(r)], t_fim=m.t, n_steps=m.n_steps, n_cuts=m.n_cuts,
                tempo_s=time.time() - t0, params=p.to_dict(), amostras=amostras,
                balancos_finais=dict(**be, **bi), inv_water0=m._inv0["inv_water"],
                out_water=float(pr.out["water"]), out_A=float(pr.out["A"]), out_Y=float(pr.out["Y"]),
                out_C=float(pr.out["C"]), in_C=float(pr.inn["C"]), fantasma_int=fantasma,
                its_media=float(np.mean(serie["its"])), its_max=int(np.max(serie["its"])),
                saltfines_git=_git_rev())
    d = {k: np.asarray(v) for k, v in serie.items()}
    d.update(x=x, first_dry=first_dry, sl_next=sl_next, onset_t=onset_t, onset_omega=onset_omega,
             onset_omega_prev=onset_omega_prev, amostra_t=np.array([s["t"] for s in perfis]))
    if r.get("monitor"):
        d.update(res_norma=np.asarray(res_norma), res_tentativa=np.asarray(res_tentativa, dtype=np.int64))
    for nome in perfis[0]:
        if nome in ("t", "pvi", "x"):
            continue
        d["p_" + nome] = np.stack([np.asarray(s[nome]) for s in perfis])
    os.makedirs(RES, exist_ok=True)
    np.savez_compressed(os.path.join(RES, rid + ".npz"), **d)
    with open(os.path.join(RES, rid + ".json"), "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1, ensure_ascii=False)
    print(f"[{rid}] fim: {m.n_steps} passos, {m.n_cuts} cortes, {meta['tempo_s'] / 60:.1f} min; salt_err "
          f"{be['salt_err']:.2e}, water_err {be['water_err']:.2e}", flush=True)
    return meta


def _git_rev():
    import subprocess
    try:
        rev = subprocess.run(["git", "-C", RP.SALTFINES_SRC_STR, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True).stdout.strip()
        sujo = subprocess.run(["git", "-C", RP.SALTFINES_SRC_STR, "status", "--porcelain",
                               "participants/fabio_martins/saltfines"], capture_output=True, text=True).stdout
        return rev + (" + alteracoes locais (troca do caso padrao, 16/10/2026)" if sujo.strip() else "")
    except Exception:
        return "desconhecida"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--lista", action="store_true")
    ap.add_argument("--id")
    a = ap.parse_args()
    R = rodadas()
    if a.lista or not a.id:
        for k, v in R.items():
            print(k, v)
        sys.exit(0)
    roda(a.id, R[a.id])
