# -*- coding: utf-8 -*-
"""V11 - lado saltfines: captura de finos amplificada pelo sal retido (perfil de Sa congelado).

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake simultaneos):
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V11_captura_amplificada
    python3 extrai_perfis.py          # perfis de Sa (uma vez)
    python3 roda_saltfines.py --bloco A    # v3, brine, Cr = 1
    python3 roda_saltfines.py --bloco S    # perfil S1 de V10(b)
    python3 roda_saltfines.py --bloco T    # dt/2 (Cr = 0,5) e dt x 2
    python3 roda_saltfines.py --bloco G    # portador gas, zona seca
    python3 roda_saltfines.py --bloco Z    # P0 = 1e-7 (escala do desvio)
    (opcoes: --ns 80,160,320,640  --so "v3|brine|0.5|5|80|1e-05|1" para uma rodada)

Params alterados em relacao a Params.legado() (pacote, nao editado), em TODAS as rodadas:
    domain_length = 8 ; mesh_cells = N (80/160/320/640) ; dx = 8/N
    tau_salt = 1e9 (sal congelado: dis_ret = min(deficit, Sa)/tau = Sa/1e9 por unidade de tempo,
                    deriva relativa <= 7,2e-9 em t = 7,2; o inlet de Y e 0, logo ha sempre deficit)
    c_e = 0 ; alpha_diss = 0 ; sigma_ai = 0 ; use_meniscus = False ; lambda_salt = 0
    lambda_fines in {0.5, 2.5} ; b_lambda in {0, 5, 20}
    dt_init = dt_max = dt (fixed_dt_params), dt = Cr phi0 dx/u (Cr = 1 por padrao: 3 transitos = 3N passos,
    o mesmo numero de shifts do PHREEQC); exige n_cuts == 0.
  portador salmoura (padrao):  c_inlet = 0 ; chi_gas_fines = 0 ; estado inicial do pacote (C = 0, Y = omega_0):
                    salmoura monofasica em toda a coluna (S_l = q, f = 0, theta_dry = 0 : sem encalhe).
  portador gas (bloco G):      c_inlet = 1 ; chi_gas_fines = 1 ; estado inicial seco C = 1, Y = 0 (S_l = 0, f = 1).
Mantidos do padrao: porosidade 0,30, u_darcy 1, phi_min_ratio 0,2, tau_strand, c_g, c_w, c_s, omega_0, use_stranding.
Patches de tempo de execucao (harness_saltfines.py):
    P1  build_model(inlet={'P': G0}) - fluxo fracionario de finos G0 = psi P imposto em x = 0
        (G0 = P0 = 1e-5, 1e-3 ou 1e-7; a concentracao de entrada e G0/(1 + G0))
        [bloco G: build_model(..., initial={'C': 1.0, 'Y': 0.0}) - estado inicial seco uniforme]
    P2  set_state(m, Sa = perfil interpolado nos centros de celula) - perfil de sal congelado
Sem patch no solver nem nas equacoes. Perfis de Sa: resultados/perfil_Sa_{v3,S1}.csv (extrai_perfis.py).

Horizonte: 3 transitos, t = 3 L phi0/u = 7,2. Em cada passo reconstroi-se o residuo das equacoes de P e Sf
(V04) para medir o erro de codigo; em t = 1, 2 e 3 transitos gravam-se G, P, Sf, Sa, g_pore, lam_amp.

Saidas (resultados/saltfines/): <tag>.json (resumo + metadados) e <tag>.csv (perfis em t = 3 transitos, G em
2 transitos); tag = <perfil>_<portador>_l<lambda>_b<b>_N<N>_P<P0>_Cr<Cr>.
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
sys.path.insert(0, os.path.join(RAIZ, "V11_captura_amplificada"))
from comum import vcomum as vc  # noqa: E402
import harness_saltfines as H  # noqa: E402
import v11_comum as V  # noqa: E402
from saltfines import Params  # noqa: E402

TESTE = "V11"
SAIDA = os.path.join(V.RES, "saltfines")
PATCHES = ["P1: build_model(inlet={'P': G0}) - fluxo fracionario de finos na entrada",
           "P1 (so portador gas): build_model(initial={'C': 1.0, 'Y': 0.0}) - estado inicial seco",
           "P2: set_state(Sa = perfil interpolado) - sal congelado"]


def tag_de(prof, carrier, lam, b, N, P0, Cr):
    return f"{prof}_{carrier}_l{lam:g}_b{b:g}_N{N}_P{P0:g}_Cr{Cr:g}"


def params_de(carrier, lam, b, N):
    kw = dict(domain_length=V.L, mesh_cells=N, tau_salt=1.0e9, c_e=0.0, alpha_diss=0.0, sigma_ai=0.0,
              use_meniscus=False, lambda_salt=0.0, lambda_fines=lam, b_lambda=b)
    if carrier == "brine":
        kw.update(c_inlet=0.0, chi_gas_fines=0.0)
    else:
        kw.update(c_inlet=1.0, chi_gas_fines=1.0)
    return Params.legado(**kw)


def run_one(prof, carrier, lam, b, N, P0, Cr, force=False):
    tag = tag_de(prof, carrier, lam, b, N, P0, Cr)
    if not force and os.path.exists(os.path.join(SAIDA, tag + ".json")):
        return None
    t0 = time.time()
    p0 = params_de(carrier, lam, b, N)
    dx = p0.dx
    dt = Cr * p0.porosidade * dx / abs(p0.u_darcy)
    p = H.fixed_dt_params(p0, dt)
    n_steps = int(round(V.T_END / dt))
    assert abs(n_steps * dt - V.T_END) < 1e-9 * V.T_END, (n_steps, dt)
    init = {"C": 1.0, "Y": 0.0} if carrier == "gas" else None
    m = H.build_model(p, inlet={"P": P0}, initial=init)                       # P1
    H.set_state(m, Sa=lambda x: V.sa_em(prof, np.asarray(x)))                 # P2
    pr = H.Probe(m)
    cr = H.courant(m, dt)
    phi0, phimin = p.porosidade, p.phi_min
    u = abs(p.u_darcy)
    iP, iSf, iA, iSa = H.IDX["P"], H.IDX["Sf"], H.IDX["A"], H.IDX["Sa"]
    ib = V.i_band(N)

    def arr(i):
        return m.Z.subfunctions[i].dat.data_ro[m.order].copy()

    st = {"P": arr(iP), "Sf": arr(iSf), "Sa": arr(iSa), "k": 0, "eP": 0.0, "eSf": 0.0, "eP_tarde": 0.0,
          "eSf_tarde": 0.0, "its": 0, "res_P": 0.0, "res_Sf": 0.0, "psi_dev": 0.0}
    sa_ini = st["Sa"].copy()
    ck_steps = {tr: int(round(tr * V.L * phi0 / u / dt)) for tr in (1, 2, 3)}
    ck = {}
    serie = []
    clip01 = lambda a: np.minimum(np.maximum(a, 0.0), 1.0)  # noqa: E731

    def on_step(mm, got):
        pr(mm, got)
        st["k"] += 1
        Pn, Sfn, San, An = arr(iP), arr(iSf), arr(iSa), arr(iA)
        q = np.maximum(1.0 - An - Pn, p.q_floor)
        psi = 1.0 / q                       # S_l = q (salmoura) ou S_g = q (gas seco): psi_fines = 1/q
        G = psi * Pn
        Gup = np.concatenate(([P0], G[:-1]))
        phi_n = np.maximum(phi0 - San - Sfn, phimin)
        phi_o = np.maximum(phi0 - st["Sa"] - st["Sf"], phimin)
        g = clip01((phi_n - phimin) / (phi0 - phimin))
        lamamp = 1.0 + p.b_lambda * (San + Sfn) / phi0
        k = g * p.lambda_fines * lamamp
        rP = (phi_n * Pn - phi_o * st["P"]) / got + u * (G - Gup) / dx + k * u * G
        rSf = (Sfn - st["Sf"]) / got - k * u * G
        eP = float(np.max(np.abs(rP)) * dx / (u * P0))
        eSf = float(np.max(np.abs(rSf)) / (max(p.lambda_fines, 1e-30) * u * P0))
        its = int(mm.solver.snes.getIterationNumber())
        st["eP"], st["eSf"] = max(st["eP"], eP), max(st["eSf"], eSf)
        if st["k"] >= ck_steps[1]:
            st["eP_tarde"], st["eSf_tarde"] = max(st["eP_tarde"], eP), max(st["eSf_tarde"], eSf)
        st["its"] = max(st["its"], its)
        st["res_P"] += got * dx * float(np.sum(rP))
        st["res_Sf"] += got * dx * float(np.sum(rSf))
        serie.append((st["k"], mm.t, float(G[ib]), float(G[-1]), eP, eSf, its))
        for tr, kk in ck_steps.items():
            if st["k"] == kk:
                s = H.snapshot(mm, extra_rates=True)
                s["G"] = s["psi_fines"] * s["P"]
                s["lam_amp"] = 1.0 + p.b_lambda * (s["Sa"] + s["Sf"]) / phi0
                st["psi_dev"] = max(st["psi_dev"], float(np.max(np.abs(s["psi_fines"] - psi))))
                ck[tr] = s
        st["P"], st["Sf"], st["Sa"] = Pn, Sfn, San

    H.run_fixed(m, n_steps, dt, on_step=on_step)
    bal = H.balances_with_inflow(m, pr)
    s3 = ck[3]
    # estado do campo de cada carrier no fim (checagem de que a coluna continua no estado pretendido)
    estado = {"S_l_min": float(s3["S_l"].min()), "S_l_max": float(s3["S_l"].max()),
              "S_g_min": float(s3["S_g"].min()), "S_g_max": float(s3["S_g"].max()),
              "f_min": float(s3["f"].min()), "f_max": float(s3["f"].max()),
              "Y_max": float(s3["Y"].max()), "A_max": float(np.abs(s3["A"]).max()),
              "C_min": float(s3["C"].min()), "C_max": float(s3["C"].max()),
              "r_theta_dry_max": float(s3["r_theta_dry"].max())}
    sa_fim = s3["Sa"]
    deriva_Sa = float(np.max(np.abs(sa_fim - sa_ini)) / max(float(sa_ini.max()), 1e-30))
    k3 = s3["r_g_pore"] * p.lambda_fines * s3["lam_amp"]
    G3 = s3["G"]
    out = {
        "tag": tag, "perfil": prof, "portador": carrier, "lambda": lam, "b": b, "N": N, "P0": P0,
        "Cr_nominal": Cr, "Cr_harness": cr, "dx": dx, "dt": dt, "n_steps": n_steps, "n_cuts": m.n_cuts,
        "t_final": m.t, "i_band": ib, "fines_err_in": bal["fines_err_in"],
        "newton_its_max": st["its"], "e_passo_P_max": st["eP"], "e_passo_Sf_max": st["eSf"],
        "e_passo_P_max_t_ge_1T": st["eP_tarde"], "e_passo_Sf_max_t_ge_1T": st["eSf_tarde"],
        "residuo_acumulado_P": st["res_P"], "residuo_acumulado_Sf": st["res_Sf"],
        "psi_dev_max": st["psi_dev"], "deriva_Sa_rel": deriva_Sa,
        "E_band": float(G3[ib] / P0), "E_L": float(G3[-1] / P0),
        "E_band_2T": float(ck[2]["G"][ib] / P0), "E_L_2T": float(ck[2]["G"][-1] / P0),
        "E_band_1T": float(ck[1]["G"][ib] / P0),
        "Sf_max": float(s3["Sf"].max()), "g_pore_min": float(s3["r_g_pore"].min()),
        "saida_acumulada_P": pr.out["P"], "entrada_acumulada_P": pr.inn["P"],
        "estado": estado, "tempo_s": time.time() - t0,
    }
    # armazenado = P integrado (phi P) + Sf integrado, em volume (para o orcamento reportado)
    cols = {"x": s3["x"], "Sa": s3["Sa"], "P": s3["P"], "Sf": s3["Sf"], "G": G3,
            "G_2T": ck[2]["G"], "G_1T": ck[1]["G"], "psi": s3["psi_fines"], "g_pore": s3["r_g_pore"],
            "lam_amp": s3["lam_amp"], "k": k3, "ret_fines": s3["r_ret_fines"], "phi": s3["phi"]}
    vc.grava(TESTE, "saltfines/" + tag, cols, params=p, patches=PATCHES,
             dx=dx, dt=dt, n_steps=n_steps, n_cuts=m.n_cuts, meta={"resumo": out})
    return out


def lista_blocos(bloco, ns):
    L5 = [(0.5, 0.0), (0.5, 5.0), (0.5, 20.0), (2.5, 0.0), (2.5, 5.0), (2.5, 20.0)]
    runs = []
    if bloco == "A":
        for P0 in (1e-5, 1e-3):
            for lam, b in L5:
                for N in ns:
                    runs.append(("v3", "brine", lam, b, N, P0, 1.0))
    elif bloco == "S":
        for lam, b in L5:
            for N in ns:
                runs.append(("S1", "brine", lam, b, N, 1e-5, 1.0))
    elif bloco == "T":
        for lam, b in ((0.5, 5.0), (2.5, 20.0)):
            for N in ns:
                runs.append(("v3", "brine", lam, b, N, 1e-5, 0.5))
                runs.append(("v3", "brine", lam, b, N, 1e-5, 2.0))
    elif bloco == "G":
        for lam, b in ((0.5, 5.0), (2.5, 20.0)):
            for N in ns:
                for P0 in (1e-5, 1e-3):
                    runs.append(("v3", "gas", lam, b, N, P0, 1.0))
    elif bloco == "Z":
        for P0 in (1e-7, 1e-4):
            runs.append(("v3", "brine", 0.5, 5.0, 160, P0, 1.0))
    return runs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bloco", choices=list("ASTGZ"))
    ap.add_argument("--ns", default="80,160,320,640")
    ap.add_argument("--so", default=None, help="perfil|portador|lambda|b|N|P0|Cr")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    os.makedirs(SAIDA, exist_ok=True)
    if a.so:
        pf, ca, lam, b, N, P0, Cr = a.so.split("|")
        runs = [(pf, ca, float(lam), float(b), int(N), float(P0), float(Cr))]
    else:
        runs = lista_blocos(a.bloco, [int(x) for x in a.ns.split(",")])
    for r in runs:
        o = run_one(*r, force=a.force)
        if o is None:
            print("pulada (ja existe):", tag_de(*r), flush=True)
            continue
        print(f"{o['tag']:44s} passos={o['n_steps']:5d} cortes={o['n_cuts']} E5.5={o['E_band']:.8f} "
              f"eP={o['e_passo_P_max_t_ge_1T']:.1e} eSf={o['e_passo_Sf_max_t_ge_1T']:.1e} "
              f"err_in={o['fines_err_in']:.1e} its<={o['newton_its_max']} {o['tempo_s']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
