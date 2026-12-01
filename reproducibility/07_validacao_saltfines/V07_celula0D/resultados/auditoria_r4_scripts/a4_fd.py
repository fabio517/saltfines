# -*- coding: utf-8 -*-
"""Auditoria r4: rodadas Firedrake curtas, independentes de roda_onset_eps.py, para reconferir a varredura em eps e testar
(1 - eps) R0 em combinacoes fora das 7 referencias. Mesmos Params da rodada de referencia (series/<ref>.json), so P2,
passo fixo; so dt muda. Nada e gravado em series/ nem em onset_eps/. Saida: a4_fd.jsonl (append).
Uso: OMP_NUM_THREADS=1 venv-python a4_fd.py ref1:eps1 ref2:eps2 ..."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, math, os, sys, time
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
import harness_saltfines as H
from saltfines import Params
S = RAIZ + "/V07_celula0D/resultados/series"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "a4_fd.jsonl")
for job in sys.argv[1:]:
    ref, eps = job.split(":"); eps = float(eps)
    t0 = time.time()
    meta = json.load(open(f"{S}/{ref}.json")); pp, c = meta["params"], meta["caso"]
    cs, cg, cw, om, tau = pp["c_s"], pp["c_g"], pp["c_w"], c["omega_r"], pp["tau_salt"]
    phi0, swr, u, dx = pp["porosidade"], pp["s_wr"], pp["u_darcy"], meta["dx"]
    a = 1 - cw - cg
    fs = 1 - om / cs
    hfac = cw * u / (a * phi0 * dx * swr)            # passo de f_V por unidade de dt
    k = math.floor(fs / (meta["dt"] * hfac))
    dt = fs / ((k + eps) * hfac)                      # => f*/h = k + eps
    p = Params.legado(**{kk: pp[kk] for kk in ("domain_length", "mesh_cells", "c_inlet", "c_s", "omega_0", "c_g", "c_w", "c_e",
                                        "sigma_ai", "alpha_diss", "tau_salt", "tau_strand")}, dt_init=dt, dt_max=dt, dt_min=min(1e-7, dt))
    m = H.build_model(p)
    H.set_state(m, **H.residual_brine_state(p, omega=om))
    i0 = int(m.order[0]); I = H.IDX
    def st():
        Z = [f.dat.data_ro for f in m.Z.subfunctions]
        C, Y, A, Sa = (float(Z[I[n]][i0]) for n in ("C", "Y", "A", "Sa"))
        phi = max(phi0 - Sa, phi0 * p.phi_min_ratio); q = max(1 - A, p.q_floor)
        z = min(max(C / q, 0), 1); sh = min(max((z - cg) / a, 0), 1); Sl = (1 - sh) * q
        return dict(C=C, Y=Y, A=A, Sa=Sa, phi=phi, Sl=Sl, Psi=phi * (Y - cs * Sl))
    h = dt * hfac
    hist = [st()]; n = 0; on = None; dts = []
    while True:
        got = m.step(dt); n += 1; dts.append(got); s = st(); hist.append(s)
        if on is None and s["Psi"] / tau > 1e-12:
            on = n
        if on is not None and n >= on + 2:
            break
        if n > 2 * (k + 5):
            break
    fV = [1 - s["Sl"] / swr for s in hist]
    K = a / (a - cs * (1 - cw)); r = dt / tau; R0 = K * (1 + r) / (K + r)
    q = fs / h; e_real = q - math.floor(q)
    s1, s0 = hist[on], hist[on - 1]
    psi0 = phi0 * cs * swr * (1 - e_real) * h          # supersaturacao sem cristal (passo 1 da deducao)
    out = dict(ref=ref, eps_pedido=eps, eps_real=e_real, dt=dt, r=r, K=K, R0=R0, n_on=on, n_prev=math.floor(q) + 1,
               razao=abs(fV[on] - fs) / h, pred=(1 - e_real) * R0, cortes=sum(abs(g - dt) > 1e-12 * dt for g in dts),
               dt_on=dts[on - 1], Psi_on=s1["Psi"], Psi_pred=psi0 / (1 + r / K),
               dcrist=(s1["phi"] * s1["A"] + s1["Sa"]) - (s0["phi"] * s0["A"] + s0["Sa"]), dcrist_pred=r * psi0 / (1 + r / K),
               phi_on=s1["phi"], Sl_on=s1["Sl"], tempo_s=round(time.time() - t0, 1))
    out["dev"] = abs(out["razao"] / out["pred"] - 1)
    print(json.dumps(out), flush=True)
    with open(OUT, "a") as f:
        f.write(json.dumps(out) + "\n")
