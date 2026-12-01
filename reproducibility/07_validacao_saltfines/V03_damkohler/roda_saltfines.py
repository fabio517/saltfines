# -*- coding: utf-8 -*-
"""V03 - lado saltfines: cinetica linear e Damkohler por celula (C3). Uma rodada por trabalho; os trabalhos
sao independentes, gravam resultados/sf/<id>.json e sao puxados de uma fila por ate 2 processos.

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V03_damkohler
    PY=python3
    $PY roda_saltfines.py lista              # imprime a fila de trabalhos (com custo estimado)
    $PY roda_saltfines.py worker &           # um processo trabalhador (rode no maximo 2 ao mesmo tempo)
    $PY roda_saltfines.py worker &
    $PY roda_saltfines.py um <id>            # roda um unico trabalho (sobrescreve)
    $PY roda_saltfines.py fechado            # reator fechado (u = 0): contraste da cristalizacao, ~10 s
Cada trabalhador reivindica um trabalho criando resultados/sf/<id>.claim (O_EXCL) e pula os ja gravados;
a fila e retomavel.

Params alterados em relacao a Params.legado() (L = 10 (20 nos trabalhos tr_*), u = 1, phi0 = 0.30, v = u/phi0 = 3.333; N, dt e eps/tau por trabalho):
  familia (a) dissolucao mineral M  [ids a_*]:
      mesh_cells = N, domain_length = L, c_inlet = 0.10, c_e = 0.016 (c_eq = c_e*chi/c_g = 0.010),
      alpha_diss = 0.0, sigma_ai = 0.0, gamma_diss = 1e4, phi_max_ratio = 3.0,
      eps_diss = dx50/(v*Da50) com dx50 = L/50: eps = 0.6 / 0.06 / 0.006 para Da = 0.1 / 1 / 10 (fixo no refino),
      dt_init = dt_max = dt = Cr*dx/v (fixed_dt_params).
      Trabalhos tr_L20_N*_Cr*: transiente do erro em dt; L = 20, eps_diss = 0.6, t = 1.2 (a frente numerica,
      de largura ~ sqrt(2 alpha_num v t), nao pode contaminar a regiao x > v t onde se mede o erro de dt);
      N = 100 e 200 (dx = 0.2 e 0.1), Cr = 0.125, 0.25, 0.5, 1.
      Caso adicional a_eps15_*: L = 100, N = 200, eps_diss = 15 (padrao), horizonte t = 90; "g1e4" com
      gamma_diss = 1e4, "gdef" com gamma_diss = 0.042 (padrao) e phi_max_ratio = 3.
  familia (b) cristalizacao [ids b_*]:
      mesh_cells = N, domain_length = L, c_inlet = 0.0, lambda_salt = 0.0, sigma_ai = 0.0, alpha_diss = 0.0,
      c_e = 0.0, tau_salt = (1 - c_s)*dx50/(v*Da50) (c_s = 0.26 em S0; 0.14866 no caso S1), fixo no refino.
      Casos adicionais b_pad_*: tau_salt = 0.2 (padrao), L = 10, N = 400, conjuntos S0 e S1 (c_s, omega_0 do
      conjunto), para comparar com length_scales().
Patches de tempo de execucao (harness_saltfines.py; nenhum arquivo do pacote e editado):
  (a)  P1  build_model(p, initial={'C': 0.10})   (a coluna comeca acidificada, como no C3; o fluxo de entrada
           c_inlet = 0.10 vem de Params, nao de patch)
  (b)  P1  build_model(p, inlet={'Y': 1.02*c_s})  (salmoura 2 % supersaturada entrando; fluxo fracionario de Y)
  reator fechado (comando "fechado"): Params.legado(mesh_cells = 2, domain_length = 1, u_darcy = 0, c_inlet = 0,
      lambda_salt = 0, sigma_ai = 0, alpha_diss = 0, c_e = 0, tau_salt = 0.2), P1 initial={'Y': 1.02*c_s};
      dt = 0.002 fixo, t ate 1.0. Serve so para mostrar que a taxa (1 - c_s)/tau vale sem escoamento.
  P2 (set_state): nao usado.
Marcha: laco proprio de m.step(dt) com dt fixo (equivalente ao run_fixed do harness, que e o mesmo laco; usado aqui
para registrar o Probe e o instantaneo em 0.9 t_end); fixed_dt_params fixa dt_init = dt_max = dt. Registra n_cuts.

Revisao (auditoria r1) - trabalhos acrescentados ao final da fila, sem alterar os 84 originais:
  x800_a_Da{10,1,0.1}_Cr0.5, x800_b_Da{10,1,0.1}_Cr0.5: N = 800 (dx = L/800), Cr = 0.5, mesmos Params de (a)/(b);
      servem para mostrar que a ordem de L_fit em Da(N=50) = 10 entra na faixa 1 +/- 0.1 com o refino (par 400->800).
  a_eps15_g1, a_eps15_g100: como a_eps15_g1e4 (L = 100, N = 200, eps = 15, t = 90, phi_max_ratio = 3), com
      gamma_diss = 1 e 100: varredura de gamma para comparar length_scales()['dissolucao'] (= v eps gamma) com L_fit
      sem que phi cresca muito (phi_max/phi0 < 1.1).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys
import time

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
AQUI = os.path.dirname(os.path.abspath(__file__))
SF = os.path.join(AQUI, "resultados", "sf")

U, PHI0, L0 = 1.0, 0.30, 10.0
V = U / PHI0
T_END = 9.0                       # 3 PV com L = 10
DAS = [0.1, 1.0, 10.0]            # Da por celula em N = 50
NS = [50, 100, 200, 400]
CRS = [0.5, 1.0, 0.25]
CS_S0, CS_S1, OM_S1 = 0.26, 0.14866, 0.06513
CEQ_NOM = 0.016 * 0.10 / 0.16


def jobs():
    """Fila ordenada por prioridade: cada item e um dict com id, familia e parametros."""
    J = []

    def a(da, n, cr):
        L = L0
        dx = L / n
        eps = (L / 50) / (V * da)
        dt = cr * dx / V
        J.append(dict(id=f"a_Da{da:g}_N{n}_Cr{cr:g}", fam="a", Da50=da, N=n, Cr=cr, L=L, eps=eps, dt=dt,
                      t_end=T_END, gamma=1e4, cost=round(T_END / dt * (0.03 + 0.00022 * n), 1)))

    def b(da, n, cr, cs=CS_S0, om=None, tag="b", tau=None, L=L0):
        dx = L / n
        if tau is None:
            tau = (1 - cs) * (L0 / 50) / (V * da)
        dt = cr * dx / V
        J.append(dict(id=f"{tag}_Da{da:g}_N{n}_Cr{cr:g}" if tag == "b" else f"{tag}_N{n}_Cr{cr:g}",
                      fam="b", Da50=da, N=n, Cr=cr, L=L, tau=tau, c_s=cs, omega_0=om, dt=dt, t_end=T_END,
                      cost=round(T_END / dt * (0.03 + 0.00022 * n), 1)))

    for cr in (0.5, 1.0):
        for n in NS:
            for da in DAS:
                a(da, n, cr)
                b(da, n, cr)
    # casos adicionais
    dt15 = 0.5 * (100.0 / 200) / V
    for g, tag in ((1e4, "g1e4"), (0.042, "gdef")):
        J.append(dict(id=f"a_eps15_{tag}", fam="a", Da50=None, N=200, Cr=0.5, L=100.0, eps=15.0, dt=dt15,
                      t_end=90.0, gamma=g, cost=round(90.0 / dt15 * 0.07, 1)))
    for nome, cs, om in (("S0", CS_S0, None), ("S1", CS_S1, OM_S1)):
        b(None, 400, 0.5, cs=cs, om=om, tag=f"b_pad_{nome}", tau=0.2)
    # transiente: eps = 0.6 (Da por celula 0.1 em dx = 0.2), L = 20, t = 1.2; N = 100 e 200, Cr = 0.125 ... 1
    for n in (100, 200):
        for cr in (0.125, 0.25, 0.5, 1.0):
            L = 20.0
            dx = L / n
            dt = cr * dx / V
            J.append(dict(id=f"tr_L20_N{n}_Cr{cr:g}", fam="a", Da50=None, N=n, Cr=cr, L=L, eps=0.6, dt=dt,
                          t_end=1.2, gamma=1e4, cost=round(1.2 / dt * (0.03 + 0.00022 * n), 1)))
    for n in NS[:3]:
        for da in DAS:
            a(da, n, 0.25)
            b(da, n, 0.25)
    for da in DAS:
        a(da, 400, 0.25)
        b(da, 400, 0.25)
    # revisao r1: N = 800 em Da50 = 10 e varredura de gamma em eps = 15
    for da in (10.0, 1.0, 0.1):
        n, cr, L = 800, 0.5, L0
        dx = L / n
        dt = cr * dx / V
        eps = (L / 50) / (V * da)
        J.append(dict(id=f"x800_a_Da{da:g}_Cr{cr:g}", fam="a", Da50=da, N=n, Cr=cr, L=L, eps=eps, dt=dt,
                      t_end=T_END, gamma=1e4, cost=round(T_END / dt * (0.03 + 0.00022 * n), 1)))
        tau = (1 - CS_S0) * (L0 / 50) / (V * da)
        J.append(dict(id=f"x800_b_Da{da:g}_Cr{cr:g}", fam="b", Da50=da, N=n, Cr=cr, L=L, tau=tau, c_s=CS_S0,
                      omega_0=None, dt=dt, t_end=T_END, cost=round(T_END / dt * (0.03 + 0.00022 * n), 1)))
    for g in (1.0, 100.0):
        J.append(dict(id=f"a_eps15_g{g:g}", fam="a", Da50=None, N=200, Cr=0.5, L=100.0, eps=15.0, dt=dt15,
                      t_end=90.0, gamma=g, cost=round(90.0 / dt15 * 0.07, 1)))
    vistos, out = set(), []
    for j in J:
        if j["id"] not in vistos:
            vistos.add(j["id"])
            out.append(j)
    return out


def roda_um(job):
    from harness_saltfines import (Params, Probe, balances_with_inflow, build_model, courant, fixed_dt_params,
                                   run_fixed, snapshot)
    n, L, dt = job["N"], job["L"], job["dt"]
    ns = int(round(job["t_end"] / dt))
    assert abs(ns * dt - job["t_end"]) < 1e-9 * job["t_end"], (ns, dt, job["t_end"])
    n_prev = int(round(0.9 * ns))
    if job["fam"] == "a":
        kw = dict(mesh_cells=n, domain_length=L, c_inlet=0.10, c_e=0.016, alpha_diss=0.0, sigma_ai=0.0,
                  gamma_diss=job["gamma"], phi_max_ratio=3.0, eps_diss=job["eps"])
        p = fixed_dt_params(Params.legado(**kw), dt)
        m = build_model(p, initial={"C": 0.10})
        patches = ["P1 initial={'C': 0.10}"]
        pr = None
    else:
        cs = job["c_s"]
        kw = dict(mesh_cells=n, domain_length=L, c_inlet=0.0, lambda_salt=0.0, sigma_ai=0.0, alpha_diss=0.0,
                  c_e=0.0, tau_salt=job["tau"], c_s=cs)
        if job.get("omega_0") is not None:
            kw["omega_0"] = job["omega_0"]
        p = fixed_dt_params(Params.legado(**kw), dt)
        yin = 1.02 * cs
        m = build_model(p, inlet={"Y": yin})
        patches = [f"P1 inlet={{'Y': 1.02*c_s = {yin!r}}}"]
        pr = Probe(m)
    campos = ("M", "Y", "A", "D", "Sa", "C", "phi", "S_l", "chi", "r_g_rock", "r_cry", "r_dissolution")
    prev = {}
    t0 = time.time()
    for k in range(1, ns + 1):
        got = m.step(dt)
        if pr is not None:
            pr(m, got)
        if k == n_prev:
            s0 = snapshot(m)
            prev = {c: s0[c].tolist() for c in ("M", "Y", "A")}
    t_wall = time.time() - t0
    s = snapshot(m)
    out = dict(job=job, params=p.to_dict(), patches=patches, dt=dt, n_steps=ns, n_cuts=int(m.n_cuts),
               t_final=float(m.t), t_wall_s=t_wall, v=V, dx=L / n, Cr_tot=U * dt / (PHI0 * (L / n)),
               courant=courant(m, dt), x=s["x"].tolist(), prev=prev, t_prev=n_prev * dt,
               perfis={c: s[c].tolist() for c in campos},
               length_scales=[dict(name=ls.name.strip(), length=ls.length, cells=ls.cells, limiting=ls.limiting)
                              for ls in m.length_scales()])
    if pr is not None:
        out["balancos"] = balances_with_inflow(m, pr)
    return out


def caminho(jid, ext="json"):
    return os.path.join(SF, jid + "." + ext)


def trabalha(job, forcar=False):
    os.makedirs(SF, exist_ok=True)
    if not forcar:
        if os.path.exists(caminho(job["id"])):
            return False
        cl = caminho(job["id"], "claim")
        if os.path.exists(cl):                      # reivindicacao de um processo que morreu: assume
            try:
                os.kill(int(open(cl).read().strip() or 0), 0)
                return False
            except (OSError, ValueError):
                os.remove(cl)
        try:
            fd = os.open(cl, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, str(os.getpid()).encode())
            os.close(fd)
        except FileExistsError:
            return False
    r = roda_um(job)
    tmp = caminho(job["id"], "tmp")
    json.dump(r, open(tmp, "w"))
    os.replace(tmp, caminho(job["id"]))
    try:
        os.remove(caminho(job["id"], "claim"))
    except OSError:
        pass
    print(f"{job['id']}: {r['n_steps']} passos, cortes={r['n_cuts']}, {r['t_wall_s']:.0f} s", flush=True)
    return True


def fechado():
    """Cristalizacao em reator fechado (sem escoamento): Y relaxa a Y_eq = c_s (1 - T)/(1 - c_s) com taxa (1 - c_s)/tau."""
    from harness_saltfines import Params, build_model, fixed_dt_params, run_fixed, snapshot
    cs, tau, dt, ns = CS_S0, 0.2, 0.002, 500
    p = fixed_dt_params(Params.legado(mesh_cells=2, domain_length=1.0, u_darcy=0.0, c_inlet=0.0, lambda_salt=0.0,
                               sigma_ai=0.0, alpha_diss=0.0, c_e=0.0, tau_salt=tau), dt)
    y0 = 1.02 * cs
    m = build_model(p, initial={"Y": y0})
    t, Y, A = [0.0], [y0], [0.0]
    for k in range(ns):
        m.step(dt)
        s = snapshot(m)
        t.append(m.t)
        Y.append(float(s["Y"][0]))
        A.append(float(s["A"][0]))
    out = dict(params=p.to_dict(), patches=["P1 initial={'Y': 1.02*c_s}"], dt=dt, n_steps=ns, n_cuts=int(m.n_cuts),
               t=t, Y=Y, A=A, c_s=cs, tau=tau, Y0=y0)
    os.makedirs(SF, exist_ok=True)
    json.dump(out, open(os.path.join(SF, "fechado.json"), "w"))
    print("reator fechado gravado", flush=True)


def main(argv):
    cmd = argv[0] if argv else "lista"
    if cmd == "fechado":
        return fechado()
    J = jobs()
    if cmd == "lista":
        tot = 0.0
        for j in J:
            print(f"{j['id']:32s} N={j['N']:4d} dt={j['dt']:.5g} custo~{j['cost']:7.1f} s")
            tot += j["cost"]
        print(len(J), "trabalhos; custo total estimado", round(tot), "s")
    elif cmd == "worker":
        for j in J:
            trabalha(j)
    elif cmd == "um":
        j = next(x for x in J if x["id"] == argv[1])
        trabalha(j, forcar=True)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
