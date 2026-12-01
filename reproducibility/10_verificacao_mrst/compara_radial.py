# -*- coding: utf-8 -*-
"""Anel radial com sal: MRST (black-oil O/G com equacao de pressao, geometria radial, sal por separacao de operadores) contra
o saltfines (dominio linear lido no mapa de volume, malha uniforme em ln r) e contra as formas fechadas do artigo.

  rad_t1_N*      MRST, sal com o volume do cristal            <->  vGSAL    saltfines sem finos e sem dissolucao
  rad_agua_N1000 MRST, sal passivo e sem dano                 <->  vGAGUA   saltfines so com o nucleo CO2-agua
  rad_krg_N1000  MRST, k_rg subindo ate 1 na regiao seca      <->  vGSAL com lam_estendida (pos-processamento do artigo)
  vG1000 (09_revisao_artigo) e o caso base do artigo, com finos e dissolucao: so para situar os numeros publicados.

Uso: python3 compara_radial.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
sys.path.insert(0, RP.ANALISE_STR)
import comum_an as ca          # noqa: E402
from compara_linear import analitico   # noqa: E402

BS = 9.445039518784661          # beta_s ajustado (analise/skin_reanalise.py); beta_f nao entra: nao ha finos nestas rodadas


def tangente(p, theta):
    """Frente de evaporacao analitica e patamar de sal (verifica_sensibilidade.frente_tangente, com theta = 0 ou 1)."""
    cw, cg = p["c_w"], p["c_g"]
    om = p["omega_0"] * (1 - cw - cg) / (1 - cw)
    Sl = np.linspace(p["s_wr"] * 0.9, 0.80, 400001)
    Se = np.clip((1 - Sl - p["s_gr"]) / (1 - p["s_gr"] - p["s_wr"]), 0, 1)
    krg, krw = p["krg_max"] * Se ** p["n_g"], p["krw_max"] * (1 - Se) ** p["n_w"]
    f = (krg / p["visc_gas"]) / (krg / p["visc_gas"] + krw / p["visc_water"])
    F = f * (1 - cw) + (1 - f) * cg
    v = (1 - F) / (Sl * (1 - cg - theta * om) + (1 - Sl) * cw)
    i = int(np.argmin(v))
    return {"v_D": float(v[i] * p["domain_length"]), "S_l": float(Sl[i]), "sigma_s": float(p["porosidade"] * om * (Sl[i] - (1 - f[i]) / v[i]))}


def skin_fechado(p, sigma, xD, bs=BS):
    """Forma fechada do skin do sal: (k0/k - 1) ln(r_D/r_w), com k/k0 = KC(phi0 - sigma)/(1 + beta_s sigma)."""
    k = ca.kc(np.array([p["porosidade"] - sigma]), p)[0] / (1 + bs * sigma)
    rD = math.sqrt(p["r_w"] ** 2 + (p["r_skin"] ** 2 - p["r_w"] ** 2) * xD / p["domain_length"])
    return (1 / k - 1) * math.log(rD / p["r_w"]), rD


BF = 22.596339577883995         # beta_f ajustado: so entra na linha do caso base do artigo (vG1000), que tem finos


def do_saltfines(base, estendido=False, bf=0.0):
    d, p, am, j = ca.carrega(base)
    x = d["x"]
    pv = np.array([a["pvi"] for a in am])
    xD = np.array([ca.x_frente(x, s) for s in d["p_S_l"]])
    aj = lambda a, b: float(np.polyfit(pv[(pv >= a - 1e-9) & (pv <= b + 1e-9)], xD[(pv >= a - 1e-9) & (pv <= b + 1e-9)], 1)[0])
    S, SAP, SAP0 = [], [], []
    for i in range(len(am)):
        lam = ca.lam_estendida(d["p_lam_t"][i], d["p_S_l"][i], p) if estendido else d["p_lam_t"][i]
        q = ca.indicadores(x, d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], lam, p, BS, bf, "volume")
        S.append(q["s"]); SAP.append(q["s_ap"]); SAP0.append(q["s_ap_sem_dano"])
    i = len(am) - 1
    Sl, Sa = d["p_S_l"][i], d["p_Sa"][i]
    seco = Sl < 1e-9
    k = int(np.argmax(Sl >= 0.30))
    r = {"celulas": int(len(x)), "passos": j["passos"], "tempo_s": j["tempo_s"], "x_D_10": float(xD[i]), "v_D_7a10": aj(7, 10), "v_D_1a4": aj(1, 4),
         "S_l_a_frente": float(Sl[min(k + 4, len(x) - 1)]),
         "sigma_s_patamar": float(np.median(Sa[seco][1:])) if seco.sum() > 2 else float("nan"), "sigma_s_primeira_celula": float(Sa[0]),
         "s": S[-1], "s_sal": q["s_sal"], "s_ap": SAP[-1], "s_ap_sem_dano": SAP0[-1], "dano_em_s_ap": SAP[-1] - SAP0[-1],
         "water_err": am[-1]["water_err"], "salt_err": am[-1]["salt_err"]}
    return r, {"pvi": pv, "x_D": xD, "s": np.array(S), "s_ap": np.array(SAP), "s_ap0": np.array(SAP0), "x": x, "r": ca.raio(x, p, "volume"),
               "S_l": Sl, "sigma_s": Sa}, p


def do_mrst(nome):
    o = sio.loadmat(RES / f"{nome}.mat", squeeze_me=True, struct_as_record=False)
    h, x, pvi = o["hist"], o["x"], o["pvi"]
    aj = lambda a, b: float(np.polyfit(h[(h[:, 0] >= a - 1e-9) & (h[:, 0] <= b + 1e-9), 0], h[(h[:, 0] >= a - 1e-9) & (h[:, 0] <= b + 1e-9), 7], 1)[0])
    i = len(pvi) - 1
    Sl, Sa = o["S_l"][i], o["sigma_s"][i]
    seco = Sl < 1e-9
    k = int(np.argmax(Sl >= 0.30))
    b = o["bal"]
    r = {"celulas": int(o["N"]), "passos": int(o["passos"]), "iteracoes": int(o["iteracoes"]), "cortes": int(o["cortes"]), "tempo_s": float(o["tempo_s"]),
         "x_D_10": float(h[-1, 7]), "v_D_7a10": aj(7, 10), "v_D_1a4": aj(1, 4), "S_l_a_frente": float(Sl[min(k + 4, len(x) - 1)]),
         "sigma_s_patamar": float(np.median(Sa[seco][1:])) if seco.sum() > 2 else float("nan"), "sigma_s_primeira_celula": float(Sa[0]),
         "s": float(h[-1, 3]), "s_ap_pressao": float(h[-1, 4]), "s_ap_formula": float(h[-1, 5]), "s_ap_sem_dano_formula": float(h[-1, 6]),
         "dano_em_s_ap_pressao": float(h[-1, 4] - h[-1, 6]), "dp_poco_bar": float((h[-1, 1] - 150 * 101325.0) / 1e5), "dp0_bar": float(o["dp0"] / 1e5),
         "co2_erro_rel_max": float(np.abs((b[:, 3] - (b[:, 1] - b[:, 2])) / b[:, 1]).max()), "sal_erro_rel_max": float(np.abs(b[:, 4]).max()),
         "dividas_fracao_do_sal": float(o["divida_vol"] / max(o["sal_solido_fim"], 1e-300))}
    # nas amostras do saltfines
    idx = [int(np.argmin(np.abs(h[:, 0] - pv))) for pv in pvi]
    return r, {"pvi": pvi, "x_D": h[idx, 7], "s": h[idx, 3], "s_ap": h[idx, 4], "s_ap_f": h[idx, 5], "s_ap0": h[idx, 6], "x": x, "r": o["r"], "S_l": Sl,
               "sigma_s": Sa, "hist": h}


def main():
    R, series = {}, {}
    R["saltfines_vGSAL"], series["vGSAL"], p = do_saltfines(RES / "vGSAL")
    R["saltfines_vGSAL_krg_estendido"], series["vGSALe"], _ = do_saltfines(RES / "vGSAL", estendido=True)
    R["saltfines_vGAGUA"], series["vGAGUA"], pA = do_saltfines(RES / "vGAGUA")
    R["saltfines_vG1000_caso_base_do_artigo"], series["vG1000"], _ = do_saltfines(ca.R09 / "vG1000", bf=BF)
    for n in (500, 2000):                                    # convergencia da rodada so com sal
        if (RES / f"vGSAL{n}.json").exists():
            R[f"saltfines_vGSAL{n}"], series[f"vGSAL{n}"], _ = do_saltfines(RES / f"vGSAL{n}")
    for n, rid in ((500, "vG500"), (2000, "vG2000")):       # as do artigo (modelo completo), para situar
        R[f"saltfines_{rid}_caso_base_do_artigo"], _, _ = do_saltfines(ca.R09 / rid, bf=BF)
    for nome in ("rad_t1_N500", "rad_t1_N1000", "rad_t1_N2000", "rad_agua_N1000", "rad_krg_N1000"):
        if (RES / f"{nome}.mat").exists():
            R["mrst_" + nome], series[nome] = do_mrst(nome)
    t1, t0 = tangente(p, 1), tangente(p, 0)
    R["analitico"] = {"theta1": t1, "theta0": t0, "omega0_nulo": analitico(pA)}
    for k in list(R):
        if k.startswith(("saltfines_vGSAL", "mrst_rad_t1", "mrst_rad_krg")) and "krg_estendido" not in k:
            r = R[k]
            sf, rd = skin_fechado(p, r["sigma_s_patamar"], r["x_D_10"])
            r["s_fechado_com_o_proprio_patamar"], r["r_D_10"] = float(sf), float(rd)
    sf, rd = skin_fechado(p, t1["sigma_s"], 10 * t1["v_D"])
    R["analitico"]["s_fechado_10PVI"], R["analitico"]["r_D_10"] = float(sf), float(rd)
    (RES / "compara_radial.json").write_text(json.dumps(R, indent=1), encoding="utf-8")
    np.savez_compressed(RES / "compara_radial_series.npz", **{f"{a}__{b}": v for a, s in series.items() for b, v in s.items()})
    arr = lambda v: (round(v, 5) if isinstance(v, float) else v)
    for k, r in R.items():
        print(k)
        print("   ", {a: arr(b) if not isinstance(b, dict) else {c: arr(e) for c, e in b.items()} for a, b in r.items()})


if __name__ == "__main__":
    main()
