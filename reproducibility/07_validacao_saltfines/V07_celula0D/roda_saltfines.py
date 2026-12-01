# -*- coding: utf-8 -*-
"""V07 - lado saltfines: reator autonomo da celula 0 (salmoura residual secando por CO2 seco).

Uso (depois de gera_pqi.py, gera_b3_50C.py e roda_phreeqc.py, que fornecem c_w,ef):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V07_celula0D
    nohup python3 roda_saltfines.py --workers 2 > resultados/roda_saltfines.log 2>&1 &
  (retoma de onde parou: pula as rodadas cujo resultados/series/<id>.json ja existe; --force refaz tudo;
   --only <texto> filtra por id; --listar so imprime a matriz.)

PARAMS ALTERADOS (todos os demais: Params.legado(), o padrao do pacote ate 16/10/2026)
    domain_length = 1.0, mesh_cells = 2         (dx = 0.5; so a celula 0 e analisada)
    c_inlet = 1.0 (padrao), sigma_ai = 0.0, alpha_diss = 0.0, c_e = 0.0
    c_s, omega_0, c_g                           do conjunto S0 / S1 / S1co2 (V01/conjuntos.json); c_g = 0 ou o valor do conjunto
    c_w                                         0.08 (declarado) | c_w do S2 | c_w,ef do B3 a 50 C
    tau_salt in {0.2, 0.05, 0.0125, 0.003}, tau_strand = min(0.05, tau_salt/4)
    dt_init = dt (fixo), dt_max = max(dt, dt_pos), dt_min = min(1e-7, dt)
        dt = t_seca,est/1000 / 2^nivel, t_seca,est = phi0 dx s_wr (1 - c_w - c_g)/(u c_w)
        dt_pos = max(dt, 0.01): passo depois da secagem (ver abaixo)
PATCHES (harness_saltfines.py)
    P1 (build_model(inlet=..., initial=...)): NAO usado.
    P2 set_state(m, **residual_brine_state(p, omega=omega_r)): usado em todas as rodadas. S_l = s_wr (padrao de
        residual_brine_state) e Y = omega_r S_l; omega_r = omega_0 (1 - c_g) ('r') ou omega_0 ('0'). O gas preenche
        o resto (C = C_from_sg). set_state reinicia as referencias de balanco do Model.
SEM outro patch: nenhum arquivo do pacote e editado; nenhuma funcao do pacote e substituida.

Marcha: passo FIXO dt (m.step(dt) com dt explicito; n_cuts registrado em cada rodada) ate o primeiro passo com
S_l < 1e-9 (t_seca). Depois da secagem o passo passa a dt_pos = max(dt, 0.01) ate t_seca + max(30 tau, 3):
a relaxacao do sal (Y e A viram Sa) leva ~20 tau para chegar a 1e-9 do teto, e a descarga do gas (constante de
tempo phi0 dx/u = 0.15) ~3 unidades de tempo. O passo maior nao altera nenhum numero da fase umida (t_seca,
G_seco, inicio da cristalizacao, ramo); desvio documentado no LEIAME (a matriz fala em 'S_l < 1e-9 mais 5 tau').

Extracao a cada passo (somente a celula 0, indice m.order[0]): leitura direta de m.Z e reconstrucao em numpy do
flash e das taxas (state.phase_state e kinetics.compute_rates). A reconstrucao e conferida contra
harness.snapshot em 4 instantes por rodada (erro maximo gravado em checagem_snapshot).

Saidas (resultados/series/): <id>.csv.gz (serie temporal) e <id>.json (Params, contadores, checagens).
--identidade: refaz um caso com mesh_cells = 20, domain_length = 10 (mesmo dx) para a identidade 2 x 20 celulas
(sufixo __20celulas; mesmos Params, mesmo patch P2).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import casos as CS  # noqa: E402

SERIES = os.path.join(AQUI, "resultados", "series")
COLUNAS = ["t", "dt", "C", "Y", "A", "Sa", "S_l", "z", "phi", "cry", "dis_susp", "dis_ret", "ret_salt",
           "inv_w", "out_w", "w_liq"]
PATCHES = ["P2: set_state(m, **residual_brine_state(p, omega=omega_r)), S_l = s_wr"]


def derive(p, C, Y, A, Sa, P=0.0, Sf=0.0, D=0.0):
    """Estado e taxas da celula reconstruidos em numpy (mesmas formulas de state.py e kinetics.py)."""
    phi0 = p.porosidade
    phi = max(phi0 + D - Sa - Sf, p.phi_min)
    q = max(1.0 - A - P, p.q_floor)
    z = min(max(C / q, 0.0), 1.0)
    a = 1.0 - p.c_w - p.c_g
    s_hat = min(max((z - p.c_g) / a, 0.0), 1.0)
    S_g, S_l = s_hat * q, (1.0 - s_hat) * q
    chi = min(z, p.c_g)
    w_g = min(p.c_w, 1.0 - z)
    Psi = phi * (Y - p.c_s * S_l)
    tau = p.tau_salt
    cry = max(Psi, 0.0) / tau
    dis_susp = min(max(-Psi, 0.0), phi * A) / tau
    dis_ret = min(max(-Psi - phi * A, 0.0), Sa) / tau
    g_pore = min(max((phi - p.phi_min) / (phi0 - p.phi_min), 0.0), 1.0)
    theta = min(max(1.0 - S_l / p.sl_film, 0.0), 1.0)
    # f = 1 na salmoura residual (krw = 0): o portador psi_l e psi_salt sao 0 e a filtracao nao age; conferido no snapshot
    ret_salt = g_pore * ((1.0 - p.chi_gas_salt) * phi * A * theta / p.tau_strand)
    inv_w = phi * (S_g * w_g + S_l * (1.0 - chi) - Y)
    w_liq = phi * (S_l * (1.0 - chi) - Y)
    return dict(phi=phi, q=q, z=z, S_g=S_g, S_l=S_l, chi=chi, w_g=w_g, cry=cry, dis_susp=dis_susp,
                dis_ret=dis_ret, ret_salt=ret_salt, inv_w=inv_w, w_liq=w_liq)


def roda_caso(c, mesh_cells=2, domain_length=1.0, sufixo=""):
    import harness_saltfines as H
    from saltfines import Params
    t_ini = time.time()
    dt = c["dt"]
    dt_pos = max(dt, CS.DT_POS_MIN)
    tau = c["tau"]
    p = Params.legado(domain_length=domain_length, mesh_cells=mesh_cells, c_inlet=1.0, c_s=c["c_s"], omega_0=c["omega_0"], c_g=c["c_g"],
               c_w=c["c_w"], c_e=0.0, sigma_ai=0.0, alpha_diss=0.0, tau_salt=tau, tau_strand=min(0.05, tau / 4.0),
               dt_init=dt, dt_max=max(dt, dt_pos), dt_min=min(1e-7, dt))
    m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, omega=c["omega_r"]))
    i0 = int(m.order[0])
    idx = H.IDX

    def le():
        Z = [f.dat.data_ro for f in m.Z.subfunctions]
        return (float(Z[idx["C"]][i0]), float(Z[idx["Y"]][i0]), float(Z[idx["A"]][i0]), float(Z[idx["Sa"]][i0]))

    def checa(passo):
        """Compara a reconstrucao com o snapshot do harness (celula 0)."""
        s = H.snapshot(m)
        C, Y, A, Sa = le()
        d = derive(p, C, Y, A, Sa)
        pares = [("S_l", d["S_l"], s["S_l"][0]), ("S_g", d["S_g"], s["S_g"][0]), ("phi", d["phi"], s["phi"][0]),
                 ("chi", d["chi"], s["chi"][0]), ("w_g", d["w_g"], s["w_g"][0]), ("z", d["z"], s["z"][0]),
                 ("cry", d["cry"], s["r_cry"][0]), ("dis_susp", d["dis_susp"], s["r_dis_susp"][0]),
                 ("dis_ret", d["dis_ret"], s["r_dis_ret"][0]), ("ret_salt", d["ret_salt"], s["r_ret_salt"][0]),
                 ("f", 1.0, s["f"][0]), ("psi_salt", 0.0, s["psi_salt"][0])]
        return {"passo": passo, **{k: abs(a_ - b_) for k, a_, b_ in pares}}

    inv0 = None
    sal0 = None
    rows = []
    out_w = 0.0
    t_dry = None
    t_fim = None
    checagens = []
    n = 0
    n_max = 400000
    C, Y, A, Sa = le()
    d = derive(p, C, Y, A, Sa)
    inv0, sal0 = d["inv_w"], d["phi"] * (Y + A) + Sa
    rows.append([0.0, 0.0, C, Y, A, Sa, d["S_l"], d["z"], d["phi"], d["cry"], d["dis_susp"], d["dis_ret"],
                 d["ret_salt"], d["inv_w"], 0.0, d["w_liq"]])
    marcos = set()
    while True:
        passo = dt if t_dry is None else dt_pos
        t_antes = m.t
        got = m.step(passo)
        n += 1
        C, Y, A, Sa = le()
        d = derive(p, C, Y, A, Sa)
        out_w += got * (CS.U / CS.DX) * d["w_g"]            # f = 1: fluxo de agua na face = w_g
        rows.append([m.t, got, C, Y, A, Sa, d["S_l"], d["z"], d["phi"], d["cry"], d["dis_susp"], d["dis_ret"],
                     d["ret_salt"], d["inv_w"], out_w, d["w_liq"]])
        if n == 1 or (t_dry is None and n == 400):
            checagens.append(checa(n))
        if t_dry is None and d["S_l"] < 1e-9:
            t_dry = m.t
            t_fim = t_dry + max(CS.POST_TAUS * tau, CS.POST_MIN)
            checagens.append(checa(n))
        if t_dry is not None and m.t >= t_fim - 1e-12:
            break
        if n >= n_max or (t_dry is None and m.t > 50.0 * c["dt0"] * 1000.0):
            break
    checagens.append(checa(n))
    err = m.balance_errors()
    meta = {"caso": c, "params": {k: getattr(p, k) for k in
                                  ("domain_length", "mesh_cells", "c_inlet", "c_s", "omega_0", "c_g", "c_w", "c_e",
                                   "sigma_ai", "alpha_diss", "tau_salt", "tau_strand", "dt_init", "dt_max", "dt_min",
                                   "porosidade", "s_wr", "sl_film", "u_darcy", "phi_min_ratio", "q_floor")},
            "patches": PATCHES, "dt": dt, "dt_pos": dt_pos, "dx": p.dx, "n_steps": m.n_steps, "n_cuts": m.n_cuts,
            "t_dry": t_dry, "t_fim": m.t, "completo": t_dry is not None,
            "balance_errors_modelo_global": {k: float(v) for k, v in err.items()},
            "inv_w0_celula": inv0, "inv_sal0_celula": sal0,
            "checagem_snapshot": checagens,
            "checagem_snapshot_max": max(max(v for k, v in ch.items() if k != "passo") for ch in checagens),
            "tempo_s": round(time.time() - t_ini, 2), "data": time.strftime("%Y-%m-%dT%H:%M:%S")}
    os.makedirs(SERIES, exist_ok=True)
    np.savetxt(os.path.join(SERIES, c["id"] + sufixo + ".csv.gz"), np.array(rows), delimiter=",", header=",".join(COLUNAS),
               comments="", fmt="%.17g")
    json.dump(meta, open(os.path.join(SERIES, c["id"] + sufixo + ".json"), "w"), indent=1)
    return meta


def custo(c):
    dt_pos = max(c["dt"], CS.DT_POS_MIN)
    return 1000 * 2 ** c["nivel_dt"] * 1.1 + max(CS.POST_TAUS * c["tau"], CS.POST_MIN) / dt_pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--worker", type=int, default=None)
    ap.add_argument("--only", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--listar", action="store_true")
    ap.add_argument("--extra", action="store_true",
                    help="controle de alinhamento (rodada 3): casos de CS.lista_extra(), dt0 = t_seca,est/1000.7")
    ap.add_argument("--identidade", action="store_true",
                    help="refaz S0_cg0_om0_cwdecl_tau0.05_d0 com 20 celulas (domain_length = 10, dx = 0.5)")
    a = ap.parse_args()
    casos = CS.lista_extra() if a.extra else CS.lista_casos()
    if a.identidade:
        c = [x for x in casos if x["id"] == "S0_cg0_om0_cwdecl_tau0.05_d0"][0]
        meta = roda_caso(c, mesh_cells=20, domain_length=10.0, sufixo="__20celulas")
        print("identidade 20 celulas:", meta["n_steps"], meta["n_cuts"], meta["tempo_s"], "s")
        return
    if a.only:
        casos = [c for c in casos if a.only in c["id"]]
    if not a.force:
        casos = [c for c in casos if not os.path.exists(os.path.join(SERIES, c["id"] + ".json"))]
    casos.sort(key=custo, reverse=True)
    if a.listar:
        for c in casos:
            print(c["id"], f"dt={c['dt']:.3g}", f"custo~{custo(c):.0f} passos")
        print(len(casos), "casos; custo total ~", int(sum(custo(c) for c in casos)), "passos")
        return
    if a.worker is None:
        os.makedirs(SERIES, exist_ok=True)
        print(f"{len(casos)} rodadas, {a.workers} processos", flush=True)
        env = dict(os.environ, OMP_NUM_THREADS="1")
        fl = ["--force"] if a.force else []
        so = (["--only", a.only] if a.only else []) + (["--extra"] if a.extra else [])
        procs = [subprocess.Popen([sys.executable, os.path.abspath(__file__), "--worker", str(k), "--workers",
                                   str(a.workers)] + fl + so, env=env) for k in range(a.workers)]
        rc = [p.wait() for p in procs]
        print("workers terminaram, codigos:", rc, flush=True)
        sys.exit(max(rc))
    minhas = casos[a.worker::a.workers]
    for k, c in enumerate(minhas):
        try:
            meta = roda_caso(c)
            print(f"[w{a.worker}] {k + 1}/{len(minhas)} {c['id']}: passos={meta['n_steps']} cortes={meta['n_cuts']} "
                  f"t_seca={meta['t_dry']} {meta['tempo_s']} s", flush=True)
        except Exception as exc:                      # noqa: BLE001
            print(f"[w{a.worker}] FALHOU {c['id']}: {exc!r}", flush=True)


if __name__ == "__main__":
    main()
