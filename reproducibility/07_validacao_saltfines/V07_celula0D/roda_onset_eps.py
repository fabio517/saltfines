# -*- coding: utf-8 -*-
"""V07 - varredura da posicao de f*_V dentro do passo (epsilon) no inicio da cristalizacao (revisao da rodada 3).

Motivo (auditoria r3, secao 2.1): a razao do criterio da matriz, delta/(|df_V/dt| dt), obedece a
        razao = (1 - eps) R0(dt/tau),     eps = f*_V/Delta f_V - floor(f*_V/Delta f_V),
e nao a dicotomia 'f* sobre a grade / fora da grade'. A auditoria fez 6 rodadas curtas para mostrar isso; este script as refaz
(com as mesmas referencias) e as estende a uma varredura em eps para varios casos e dt/tau.

Cada rodada e curta: usa os Params de uma rodada de referencia (lidos de resultados/series/<ref>.json), o patch P2
(set_state(**residual_brine_state(p, omega=omega_r))) e nenhum outro (P1 nao e usado), passo FIXO dt, e para 2 passos depois
do inicio (cry > 1e-12). So muda dt, escolhido para por f*_V a uma fracao eps do passo:
        N = (k + eps)/f*,  k = floor(f* N0),  N0 = t_seca,est/dt_ref,  dt = t_seca,est/N   (=> f*/Delta f_V = k + eps).
Nada e gravado em resultados/series/. Saida: resultados/onset_eps/<ref>__eps<eps>.json (uma por rodada).

Uso:
    export OMP_NUM_THREADS=1
    cd .../V07_celula0D
    nohup python3 roda_onset_eps.py --workers 2 > resultados/roda_onset_eps.log 2>&1 &
  (retoma de onde parou; --force refaz; --listar so imprime)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import json
import math
import os
import subprocess
import sys
import time

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import casos as CS  # noqa: E402

SERIES = os.path.join(AQUI, "resultados", "series")
SAIDA = os.path.join(AQUI, "resultados", "onset_eps")
CRY_MIN = 1e-12

# (id da rodada de referencia, papel). dt/tau de referencia: 17,0; 19,7; 19,7; 4,7; 0,080; 0,078; 0,005
REFS = [
    "S0_cgS_omr_cwef_tau0.003_d0",       # dt/tau = 17,0  (limite K = 1,448)
    "S1_cgS_omr_cwef_tau0.003_d0",       # dt/tau = 19,7  (K = 1,180)
    "S1co2_cgS_om0_cwef_tau0.003_d0",    # dt/tau = 19,7  (S1co2, c_s e omega_0 diferentes)
    "S1_cgS_omr_cwef_tau0.0125_d0",      # dt/tau = 4,7   (intermediario)
    "S0_cg0_om0_cwdecl_tau0.003_d2",     # dt/tau = 0,080
    "S1_cgS_omr_cwdecl_tau0.003_d2",     # dt/tau = 0,078
    "S0_cg0_om0_cwdecl_tau0.2_d0",       # dt/tau = 0,005
]
EPS = (0.001, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.95)


def lista():
    return [(r, e) for r in REFS for e in EPS]


def nome(ref, eps):
    return f"{ref}__eps{eps:g}"


def roda_um(ref, eps):
    import harness_saltfines as H
    from saltfines import Params
    t0 = time.time()
    meta = json.load(open(os.path.join(SERIES, ref + ".json")))
    pp, c = meta["params"], meta["caso"]
    cs, cg, cw, om, tau = pp["c_s"], pp["c_g"], pp["c_w"], c["omega_r"], pp["tau_salt"]
    a = 1.0 - cw - cg
    phi0, dx, u, swr = CS.PHI0, CS.DX, CS.U, CS.S_WR
    tsec = phi0 * dx * swr * a / (u * cw)
    fs = 1.0 - om / cs
    N0 = tsec / meta["dt"]
    k = math.floor(fs * N0)
    N = (k + eps) / fs
    dt = tsec / N
    p = Params.legado(**{kk: pp[kk] for kk in ("domain_length", "mesh_cells", "c_inlet", "c_s", "omega_0", "c_g", "c_w", "c_e",
                                        "sigma_ai", "alpha_diss", "tau_salt", "tau_strand")},
               dt_init=dt, dt_max=dt, dt_min=min(1e-7, dt))
    m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, omega=om))
    i0 = int(m.order[0])
    idx = H.IDX

    def cel():
        Z = [f.dat.data_ro for f in m.Z.subfunctions]
        C, Y, A, Sa = (float(Z[idx[n]][i0]) for n in ("C", "Y", "A", "Sa"))
        phi = max(phi0 - Sa, phi0 * p.phi_min_ratio)
        q = max(1.0 - A, p.q_floor)
        z = min(max(C / q, 0.0), 1.0)
        sh = min(max((z - cg) / a, 0.0), 1.0)
        Sl = (1.0 - sh) * q
        return Sl, phi * (Y - cs * Sl)

    h = dt * cw * u / (a * phi0 * dx * swr)
    n, cortes, on, fV = 0, 0, None, []
    while True:
        got = m.step(dt)
        n += 1
        if abs(got - dt) > 1e-12 * dt:
            cortes += 1
        Sl, Psi = cel()
        fV.append(1.0 - Sl / swr)
        if on is None and Psi / tau > CRY_MIN:
            on = n
        if on is not None and n >= on + 2:
            break
        if n > 3 * int(N) + 10:
            break
    K = a / (a - cs * (1.0 - cw))
    r = dt / tau
    out = {"ref": ref, "eps_pedido": eps, "N": N, "dt": dt, "dt_sobre_tau": r, "tau": tau, "f_star": fs, "passo_fV": h,
           "eps_real": fs / h - math.floor(fs / h), "n_on": on, "n_previsto": math.floor(fs / h) + 1,
           "f_V_on": fV[on - 1] if on else None,
           "razao": abs(fV[on - 1] - fs) / h if on else None,
           "cota_5passos": (fV[on - 2] - fV[on - 7]) / 5.0 if on and on > 7 else None,
           "K": K, "R0_fechado": K * (1.0 + r) / (K + r), "razao_fechada": (1.0 - (fs / h - math.floor(fs / h))) * K * (1.0 + r) / (K + r),
           "cortes_nesta_rodada": cortes, "n_cuts_modelo": m.n_cuts, "n_passos": n,
           "conjunto": c["conjunto"], "c_s": cs, "c_g": cg, "c_w": cw, "omega_r": om, "a": a,
           "patches": ["P2: set_state(m, **residual_brine_state(p, omega=omega_r))"], "tempo_s": round(time.time() - t0, 2),
           "data": time.strftime("%Y-%m-%dT%H:%M:%S")}
    os.makedirs(SAIDA, exist_ok=True)
    json.dump(out, open(os.path.join(SAIDA, nome(ref, eps) + ".json"), "w"), indent=1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--worker", type=int, default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--listar", action="store_true")
    a = ap.parse_args()
    todas = lista()
    if not a.force:
        todas = [(r, e) for r, e in todas if not os.path.exists(os.path.join(SAIDA, nome(r, e) + ".json"))]
    if a.listar:
        for r, e in todas:
            print(nome(r, e))
        print(len(todas), "rodadas")
        return
    if a.worker is None:
        os.makedirs(SAIDA, exist_ok=True)
        print(f"{len(todas)} rodadas, {a.workers} processos", flush=True)
        env = dict(os.environ, OMP_NUM_THREADS="1")
        fl = ["--force"] if a.force else []
        procs = [subprocess.Popen([sys.executable, os.path.abspath(__file__), "--worker", str(k), "--workers", str(a.workers)] + fl,
                                  env=env) for k in range(a.workers)]
        rc = [p.wait() for p in procs]
        print("workers terminaram, codigos:", rc, flush=True)
        sys.exit(max(rc))
    for j, (r, e) in enumerate(todas[a.worker::a.workers]):
        try:
            o = roda_um(r, e)
            print(f"[w{a.worker}] {nome(r, e)}: eps={o['eps_real']:.4f} n_on={o['n_on']} (previsto {o['n_previsto']}) razao={o['razao']:.5f} "
                  f"fechada={o['razao_fechada']:.5f} cortes={o['cortes_nesta_rodada']} {o['tempo_s']} s", flush=True)
        except Exception as exc:                      # noqa: BLE001
            print(f"[w{a.worker}] FALHOU {nome(r, e)}: {exc!r}", flush=True)


if __name__ == "__main__":
    main()
