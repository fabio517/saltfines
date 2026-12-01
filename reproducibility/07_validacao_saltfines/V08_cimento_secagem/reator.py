# -*- coding: utf-8 -*-
"""V08 - reator da celula 0 (biblioteca de roda_saltfines.py e compara.py).

Contem:
  * monta_cfg / lista_jobs : a grade de rodadas do reator (item (a) da matriz) e o estudo de dt;
  * roda_reator(cfg)       : uma rodada (precisa de Firedrake; importa o harness so aqui dentro);
  * estado_np(F, p)        : replica em numpy das expressoes do pacote (phi, q, z, S_l, chi, g_pore, g_rock, r_d),
                             usada para extrair taxas sem custo de interpolacao UFL em cada passo; a replica e
                             conferida contra as expressoes do pacote (cell_values) em pontos de controle.
Nenhuma equacao do pacote e alterada. Patch usado: apenas P2 (set_state) do harness; P1 nao e usado.
Opcao de execucao (revisao r2, NAO e patch P1/P2): `tol_solver(nome)` troca, so durante a construcao do Model,
snes_rtol/snes_atol no dicionario `saltfines.model.SOLVER_PARAMETERS` (o Model copia o dicionario ao construir o
solver) e o restaura ao sair. Serve ao estudo de sensibilidade do orcamento de finos a tolerancia do Newton.
Nenhum arquivo do pacote e editado.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
if RAIZ not in sys.path:
    sys.path.insert(0, RAIZ)

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
RES_REATOR = os.path.join(RES, "reator")

FIELDS = ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N")      # ordem de harness_saltfines.FIELDS
CW_FIS = 0.0015587918200960975        # S2 (V01): c_w fisico, y0*V_w/V_m
CE_DCA = 0.0011719917970174425        # S3 (V01): c_e por delta Ca da calcita (lido de conjuntos.json em roda_reator)
EPS_LISTA = (15.0, 1.5, 0.15, 0.015)
# tolerancias do Newton (snes_rtol, snes_atol). "padrao" = valores do pacote (model.py:31-32); as demais so no estudo r2.
TOLS = {"frouxa": (1.0e-7, 1.0e-9), "padrao": (1.0e-9, 1.0e-11), "intermediaria": (1.0e-10, 1.0e-12),
        "apertada": (1.0e-11, 1.0e-13), "muito_apertada": (1.0e-13, 1.0e-15)}
RES_TOL = os.path.join(RES, "reator_tol")
# rodadas do estudo de tolerancia: as de maior residuo de orcamento de finos (fim da rodada ou maximo no tempo)
IDS_TOL = ("S1_cw0p00155879_ceDCa_pm1p05_eps0p015_L1", "S1_cw0p08_ce0p015_pm1p05_eps0p15_L1",
           "S0_cw0p00155879_ce0p015_pm1p05_eps1p5_L1", "S0_cw0p08_ceDCa_pm3p0_eps0p015_L0",
           "S0_cw0p08_ce0p015_pm3p0_eps0p15_L2")
PORTA = {"1p05": 1.05, "3p0": 3.0}    # phi_max_ratio: porta ativa / inativa
DX_REATOR = 0.5                       # mesh_cells = 2, domain_length = 1
OUT_CRY = None                        # (definido em compara: depende do conjunto)


def _tag(x):
    return ("%g" % x).replace(".", "p").replace("-", "m")


def monta_cfg(conj, cw, ce_nome, porta, eps, nivel):
    """Dicionario de uma rodada. nivel 0/1/2 = dt0 de t_seca,est/250, /500, /1000 e dt_B de eps/100, /200, /400."""
    return {"id": f"{conj}_cw{_tag(cw)}_{ce_nome}_pm{porta}_eps{_tag(eps)}_L{nivel}",
            "conjunto": conj, "c_w": cw, "c_e_nome": ce_nome, "porta": porta, "eps": eps, "nivel": nivel}


def cfg_de_id(rid):
    """Reconstroi o cfg de uma rodada a partir do id (usado no estudo de tolerancia)."""
    import re
    m = re.match(r"(S\d)_cw([0-9p]+)_(ce0p015|ceDCa)_pm(1p05|3p0)_eps([0-9p]+)_L(\d)$", rid)
    conj, cw, ce, pm, eps, L = m.groups()
    return monta_cfg(conj, float(cw.replace("p", ".")) if cw == "0p08" else CW_FIS, ce, pm, float(eps.replace("p", ".")), int(L))


def jobs_tol():
    """Cada rodada de IDS_TOL repetida com as tolerancias frouxa, intermediaria, apertada e muito_apertada (mesmos dt
    impostos). A muito_apertada (atol 1e-15) esta abaixo do piso de arredondamento do residuo e e esperada falhar."""
    out = []
    for rid in IDS_TOL:
        for nome in ("frouxa", "intermediaria", "apertada", "muito_apertada"):
            c = cfg_de_id(rid)
            c["tol"] = nome
            c["id"] = rid + "_tol" + nome
            out.append(c)
    return out


def lista_jobs():
    """Ordem de execucao: primeiro a configuracao principal (S0, c_w 0,08, c_e 0,015, porta inativa) nos tres
    niveis de dt, depois a grade completa no nivel 1."""
    jobs = []
    for eps in EPS_LISTA:
        for nivel in (1, 0, 2):
            jobs.append(monta_cfg("S0", 0.08, "ce0p015", "3p0", eps, nivel))
    for conj in ("S0", "S1"):
        for cw in (0.08, CW_FIS):
            for ce in ("ce0p015", "ceDCa"):
                for porta in ("3p0", "1p05"):
                    for eps in EPS_LISTA:
                        c = monta_cfg(conj, cw, ce, porta, eps, 1)
                        if c not in jobs:
                            jobs.append(c)
    # refino em dt tambem para c_e por delta Ca (celula fechada: a lei de decaimento em D vale)
    for eps in EPS_LISTA:
        for nivel in (0, 2):
            jobs.append(monta_cfg("S0", 0.08, "ceDCa", "3p0", eps, nivel))
    return jobs


def estado_np(F, p):
    """F: dict campo -> array por celula. Devolve phi, q, z, s_hat, S_l, S_g, chi, g_pore, g_rock, drive, r_d."""
    phi0, phi_min, phi_max = p.porosidade, p.phi_min, p.phi_max
    phi = np.maximum(phi0 + F["D"] - F["Sa"] - F["Sf"], phi_min)
    q = np.maximum(1.0 - F["A"] - F["P"], p.q_floor)
    z = np.clip(F["C"] / q, 0.0, 1.0)
    a = 1.0 - p.c_w - p.c_g
    s_hat = np.clip((z - p.c_g) / a, 0.0, 1.0)
    S_g, S_l = s_hat * q, (1.0 - s_hat) * q
    chi = np.minimum(z, p.c_g)
    g_pore = np.clip((phi - phi_min) / (phi0 - phi_min), 0.0, 1.0)
    g_rock = np.clip((phi_max - phi) / (phi_max - phi0), 0.0, 1.0)
    c_eq = p.c_e * chi / p.c_g if p.c_g > 0.0 else 0.0 * chi
    drive = phi * (c_eq * S_l - F["M"]) / (p.eps_diss * p.gamma_diss)
    r_d = np.maximum(drive, 0.0) * g_rock + np.minimum(drive, 0.0) * g_pore
    # mobilidades (Brooks-Corey do pacote, gas_damage_split = 0) e portadores
    span = 1.0 - p.s_gr - p.s_wr
    eg = np.maximum(0.0, (s_hat - p.s_gr) / span)
    ew = np.maximum(0.0, ((1.0 - s_hat) - p.s_wr) / span)
    krg = np.minimum(p.krg_max, p.krg_max * eg ** p.n_g)
    krw = np.minimum(p.krw_max, p.krw_max * ew ** p.n_w)
    lam_g, lam_l = krg / p.visc_gas, krw / p.visc_water
    f = lam_g / np.maximum(lam_g + lam_l, p.tiny)
    psi_l = (1.0 - f) / np.maximum(S_l, p.s_min)
    psi_g = f / np.maximum(S_g, p.s_min)
    psi_fines = (1.0 - p.chi_gas_fines) * psi_l + p.chi_gas_fines * psi_g
    return {"phi": phi, "q": q, "z": z, "s_hat": s_hat, "S_g": S_g, "S_l": S_l, "chi": chi, "g_pore": g_pore,
            "g_rock": g_rock, "drive": drive, "r_d": r_d, "krw": krw, "f": f, "psi_l": psi_l, "psi_g": psi_g,
            "psi_fines": psi_fines}


def params_do_job(cfg):
    from comum import vcomum as vc
    cj = vc.conjuntos()
    ce = 0.015 if cfg["c_e_nome"] == "ce0p015" else cj["conjuntos"]["S3"]["overrides"]["c_e"]
    p = vc.params_conjunto(cfg["conjunto"], mesh_cells=2, domain_length=1.0, c_inlet=1.0, sigma_ai=0.0,
                           alpha_diss=0.075, gamma_diss=0.042, c_e=ce, eps_diss=cfg["eps"],
                           phi_max_ratio=PORTA[cfg["porta"]], c_w=cfg["c_w"])
    return p, ce


def roda_reator(cfg, pasta=RES_REATOR, verbose=False, max_steps=None, ctrl_steps=(1, 10, 100)):
    """Uma rodada do reator da celula 0 (2 celulas, dx = 0,5). Grava <pasta>/<id>.npz e <id>.json.
    cfg["tol"] (opcional) escolhe o par (snes_rtol, snes_atol) de TOLS; ausente = padrao do pacote."""
    import contextlib
    import time
    from harness_saltfines import (build_model, set_state, residual_brine_state, cell_values, IDX)
    from harness_saltfines import _model as _sfmodel

    @contextlib.contextmanager
    def tol_solver(nome):
        rt, at = TOLS[nome]
        orig = dict(_sfmodel.SOLVER_PARAMETERS)
        _sfmodel.SOLVER_PARAMETERS.update(snes_rtol=rt, snes_atol=at)
        try:
            yield
        finally:
            _sfmodel.SOLVER_PARAMETERS.clear()
            _sfmodel.SOLVER_PARAMETERS.update(orig)

    os.makedirs(pasta, exist_ok=True)
    p, ce = params_do_job(cfg)
    L = cfg["nivel"]
    a = 1.0 - p.c_w - p.c_g
    t_seca_est = p.porosidade * DX_REATOR * p.s_wr * a / (abs(p.u_darcy) * p.c_w)
    dt0 = t_seca_est / (250.0 * 2 ** L)
    dtB = p.eps_diss / (100.0 * 2 ** L)
    dt_tarde = 0.2 / 2 ** L
    tau = p.tau_salt
    l_cry = abs(p.u_darcy) * p.tau_salt / (p.porosidade * (1.0 - p.c_s))     # item 9 da secao 5 da matriz
    horizonte = max(5.0 * p.eps_diss, 10.0)                                   # reajustado quando a celula seca
    pp = p.replace(dt_init=dt0, dt_max=1.0, dt_min=1e-9)
    tol_nome = cfg.get("tol", "padrao")
    with tol_solver(tol_nome):                                 # so a construcao copia o dicionario de opcoes do Newton
        m = build_model(pp)                                    # sem P1: c_inlet = 1 e condicao inicial padrao
    om_r = p.omega_0 * (1.0 - p.c_g)                           # salmoura residual saturada em CO2 (P2)
    set_state(m, **residual_brine_state(pp, omega=om_r))       # P2
    subs = list(m.Z.subfunctions)
    order = m.order

    def le():
        return np.array([subs[i].dat.data_ro[order] for i in range(len(FIELDS))])   # (9, 2)

    reg_t, reg_dt, reg_F = [0.0], [0.0], [le()]
    inv_f0 = m.diag.assemble("inv_fines")
    inv_s0 = m.diag.assemble("inv_salt")
    t_seca, dt_prev = None, dt0
    ctrl = []                                                   # conferencia da replica numpy
    t_wall = time.time()
    while True:
        if t_seca is None:
            dt = dt0
        else:
            e = m.t - t_seca
            dtc = dt0 if e < 5.0 * tau else min(1.3 * dt_prev, dt_tarde)
            dtb = dtB if e < 5.0 * p.eps_diss else np.inf
            dt = min(dtc, dtb)
        got = m.step(dt)
        dt_prev = got
        F = le()
        reg_t.append(m.t)
        reg_dt.append(got)
        reg_F.append(F)
        recem_seco = False
        if t_seca is None:
            Fd = dict(zip(FIELDS, F))
            if estado_np(Fd, p)["S_l"][0] < 1e-6:
                t_seca = m.t
                recem_seco = True
                # uma l_cry atras da frente: l_cry / v_seca, com v_seca = dx / t_seca (cada celula seca em dx/v)
                horizonte = max(horizonte, 1.25 * l_cry / DX_REATOR * t_seca)
        n = len(reg_t) - 1
        if n in ctrl_steps or recem_seco:
            Fd = dict(zip(FIELDS, F))
            est = estado_np(Fd, p)
            r = m.rates
            cv = {"r_d": cell_values(m, r.dissolution), "g_pore": cell_values(m, r.g_pore),
                  "g_rock": cell_values(m, r.g_rock), "S_l": cell_values(m, m.state.S_l),
                  "phi": cell_values(m, m.state.phi)}
            cv["psi_l"] = cell_values(m, m.state.psi_l)
            cv["psi_fines"] = cell_values(m, m.state.psi_fines)
            ctrl.append({"passo": n, "t": m.t, "rotulo": "seca" if recem_seco else "",
                         **{k: float(np.max(np.abs(cv[k] - est[k]))) for k in cv}})
        if t_seca is not None and (m.t - t_seca) >= horizonte:
            break
        if max_steps is not None and n >= max_steps:
            break
        if n > 60000:
            raise RuntimeError(f"{cfg['id']}: mais de 60000 passos")
    t_wall = time.time() - t_wall
    meta = {"cfg": cfg, "tol_newton": {"nome": tol_nome, "snes_rtol": TOLS[tol_nome][0], "snes_atol": TOLS[tol_nome][1]},
            "c_e": ce, "dt0": dt0, "dt_B": dtB, "dt_tarde": dt_tarde, "t_seca_est": t_seca_est,
            "t_seca": t_seca, "horizonte": horizonte, "l_cry": l_cry,
            "dt_cry": (l_cry / DX_REATOR * t_seca if t_seca is not None else None), "n_steps": m.n_steps, "n_cuts": m.n_cuts,
            "t_final": m.t, "tempo_parede_s": t_wall,
            "inv_fines0": inv_f0, "inv_fines_fim": m.diag.assemble("inv_fines"),
            "inv_salt0": inv_s0, "inv_salt_fim": m.diag.assemble("inv_salt"),
            "accum": {k: float(v) for k, v in m._accum.items()}, "controle_replica_numpy": ctrl,
            "omega_r": om_r, "params": {k: getattr(p, k) for k in
                                         ("c_s", "omega_0", "c_g", "c_w", "c_e", "gamma_diss", "alpha_diss",
                                          "eps_diss", "phi_max_ratio", "sigma_ai", "tau_salt", "tau_strand",
                                          "porosidade", "s_wr", "u_darcy", "mesh_cells", "domain_length")}}
    np.savez_compressed(os.path.join(pasta, cfg["id"] + ".npz"), t=np.array(reg_t), dt=np.array(reg_dt),
                        F=np.array(reg_F))
    json.dump(meta, open(os.path.join(pasta, cfg["id"] + ".json"), "w"), indent=1)
    if verbose:
        print(cfg["id"], m.n_steps, m.n_cuts, round(t_wall, 1), flush=True)
    return meta

