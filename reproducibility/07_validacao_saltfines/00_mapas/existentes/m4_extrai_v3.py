"""M4 - extracao de metricas por snapshot do caso base v3 do saltfines (somente leitura).

Le os 19 VTU de `resultados_v3/v3_campos/` com vtk (NAO meshio), reconstroi
perfis por celula (o VTU do Firedrake escreve 2 pontos por celula DG0, com o
mesmo valor) e calcula, por PVI, as quantidades que uma comparacao com o PHREEQC
precisa. Nada sob `co2-injection/participants/fabio_martins` e modificado e o
pacote `saltfines` NAO e importado (a lei de Brooks-Corey e reescrita aqui).

Uso (venv do Firedrake basta; so precisa de vtk e numpy):
    OMP_NUM_THREADS=1 python3 m4_extrai_v3.py

Saidas (nesta pasta):
    v3_metricas_por_snapshot.csv   uma linha por snapshot
    v3_zona_seca_perfis.csv        x, S_l, S_g, Sa, A, Y, phi por celula da zona seca (+2 celulas)
    v3_resumo_frente_seca.json     velocidade da frente (ajustes), Rankine-Hugoniot, vazao de CO2

Reconstrucoes feitas a partir dos 11 campos gravados (ver nota no .md):
    Y      = omega * max(S_l, s_min)      (so onde omega < 1; omega satura em 1)
    D      = phi - phi0 + Sa + Sf         (phi = phi0 + D - Sa - Sf, sem recorte phi_min/phi_max)
    chi    = c_g onde S_g > 0 e S_l > 0   (bifasico); desconhecido em salmoura pura (S_g = 0)
    C      = S_g (1 - c_w) + S_l chi      (bifasico/salmoura); na zona seca (S_l = 0) so por fechamento
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import os
import sys

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n

BASE = RP.V3_DIR_STR
OUT = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(f"{BASE}/v3_params.json"))
HIST = list(csv.DictReader(open(f"{BASE}/v3_historico.csv")))

PHI0, L, U = P["porosidade"], P["domain_length"], P["u_darcy"]
C_G, C_W, C_S, OM0 = P["c_g"], P["c_w"], P["c_s"], P["omega_0"]
S_WR, S_MIN = P["s_wr"], P["s_min"]
PVI_SCALE = 1.0 / 30.0            # 1 PVI = t 30 (phi0 L / u)
SIG_AI = P["sigma_ai"]

NOMES = {"S_g": "Saturacao_gas", "S_l": "Saturacao_liquido", "omega": "Salinidade_omega",
         "A": "Sal_suspenso", "Sa": "Sal_retido", "P": "Finos_suspensos", "Sf": "Finos_retidos",
         "N": "Finos_aderidos", "M": "Mineral_dissolvido", "phi": "Porosidade",
         "kappa": "k_sobre_k0"}


def pvd_entries():
    import re
    out = []
    for ln in open(f"{BASE}/v3_campos.pvd"):
        m = re.search(r'timestep="([^"]+)" file="([^"]+)"', ln)
        if m:
            out.append((float(m.group(1)), f"{BASE}/{m.group(2)}"))
    return out


def le_vtu(path):
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    o = r.GetOutput()
    X = v2n(o.GetPoints().GetData())[:, 0]
    pd = o.GetPointData()
    raw = {pd.GetArrayName(k): v2n(pd.GetArray(k)) for k in range(pd.GetNumberOfArrays())}
    xl, xr = X[0::2], X[1::2]
    xc = 0.5 * (xl + xr)
    o_ = np.argsort(xc)
    dx = float(np.median(xr - xl))
    d = {k: a[0::2][o_] for k, a in raw.items()}
    # DG0: os dois pontos da celula devem ter o mesmo valor
    assert max(np.abs(a[0::2] - a[1::2]).max() for a in raw.values()) == 0.0
    return xc[o_], dx, {k: d[NOMES[k]] for k in NOMES}


def cross(x, y, thr, rising=True):
    for i in range(len(y) - 1):
        if (rising and y[i] < thr <= y[i + 1]) or ((not rising) and y[i] >= thr > y[i + 1]):
            return float(x[i] + (thr - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))
    return float("nan")


def brooks_corey(s_hat):
    """krg, krw do caso base (s_gr = 0, s_wr = 0.558, n_g = 3.2, n_w = 2.9, krg_max = 0.3319, krw_max = 1)."""
    span = 1.0 - P["s_gr"] - S_WR
    eg = np.maximum(0.0, (s_hat - P["s_gr"]) / span)
    ew = np.maximum(0.0, ((1.0 - s_hat) - S_WR) / span)
    return (np.minimum(P["krg_max"], P["krg_max"] * eg ** P["n_g"]),
            np.minimum(P["krw_max"], P["krw_max"] * ew ** P["n_w"]))


def fluxo_frac(S_g, S_l):
    q = S_g + S_l
    s_hat = np.where(q > 0, S_g / q, 0.0)
    krg, krw = brooks_corey(s_hat)       # chi_d = 0 (sem dano seletivo ao gas)
    lg, ll = krg / P["visc_gas"], krw / P["visc_water"]
    return lg / np.maximum(lg + ll, P["tiny"])


def metricas(t, xc, dx, f):
    S_g, S_l, om = f["S_g"], f["S_l"], f["omega"]
    A, Sa, Pf, Sf, N, M, phi, kap = (f[k] for k in ("A", "Sa", "P", "Sf", "N", "M", "phi", "kappa"))
    m = {"t": t, "pvi": t * PVI_SCALE}
    # --- frentes -----------------------------------------------------------------------
    m["x_dry_Sl030"] = cross(xc, S_l, 0.30, True)                  # definicao do conv_study.py
    m["x_dry_Sl_2film"] = cross(xc, S_l, 2 * P["sl_film"], True)   # limiar 2 sl_film (convencao de cases.run)
    seco = S_l < 1e-9                                              # S_l exatamente 0 (z >= 1 - c_w)
    iseco = np.where(seco)[0]
    m["x_seco_ultima_celula"] = float(xc[iseco.max()]) if iseco.size else float("nan")
    m["n_celulas_secas"] = int(seco.sum())
    m["n_celulas_secas_contiguas"] = int(np.argmax(~seco)) if (~seco).any() else int(seco.size)
    two = (S_l > 0.30) & (S_g > 0.05) & (S_g < 0.9)
    plateau = float(np.median(S_g[two])) if two.any() else float("nan")
    m["Sg_patamar"] = plateau
    m["x_choque_BL"] = cross(xc, S_g, 0.5 * plateau, False) if np.isfinite(plateau) else float("nan")
    xd = m["x_dry_Sl030"]
    # --- sal retido Sa e suspenso A ----------------------------------------------------
    m["Sa_max"] = float(Sa.max()); m["Sa_max_x"] = float(xc[Sa.argmax()])
    m["Sa_int"] = float(Sa.sum() * dx)
    m["A_max"] = float(A.max()); m["A_max_x"] = float(xc[A.argmax()])
    m["phiA_int"] = float((phi * A).sum() * dx)
    ok = np.isfinite(xd) and xd > 2.5
    jan = (xc >= 1.0) & (xc <= xd - 1.0) if ok else np.zeros_like(xc, bool)
    zs = xc < xd if np.isfinite(xd) else np.zeros_like(xc, bool)
    m["Sa_patamar_mediana"] = float(np.median(Sa[jan])) if jan.any() else float("nan")
    m["Sa_patamar_min"] = float(Sa[jan].min()) if jan.any() else float("nan")
    m["Sa_patamar_max"] = float(Sa[jan].max()) if jan.any() else float("nan")
    m["Sa_media_zona_seca"] = float(Sa[zs].mean()) if zs.any() else float("nan")
    m["Sa_celula0"] = float(Sa[0])
    # --- Y reconstruido -------------------------------------------------------------------
    cap = om >= 1.0 - 1e-9
    Y = np.where(cap, np.nan, om * np.maximum(S_l, S_MIN))
    m["n_celulas_omega_saturado"] = int(cap.sum())
    m["phiY_int_reconstruido"] = float(np.nansum(phi * Y) * dx)
    inv_salt = float(((phi * (np.nan_to_num(Y) + A)) + Sa).sum() * dx)
    salt0 = PHI0 * OM0 * L
    out_salt_teorico = OM0 * U * t        # salmoura de omega_0 saindo em x = L (psi_l = 1, Y = omega_0) antes do choque
    m["inv_sal_total_reconstruido"] = inv_salt
    m["inv_sal_inicial"] = salt0
    m["inv_sal_saida_teorica_omega0_u_t"] = out_salt_teorico
    m["fechamento_sal_reconstruido"] = inv_salt + out_salt_teorico - salt0   # ~ -(Y das celulas com omega saturado)
    # --- tetos de sistema fechado ------------------------------------------------------------
    teto_swr = PHI0 * S_WR * OM0                       # phi0 s_wr omega_0 (por vol. total)
    teto_cs = PHI0 * S_WR * C_S
    m["teto_phi0_swr_omega0"] = teto_swr
    m["teto_phi0_swr_cs"] = teto_cs
    m["Sa_patamar_sobre_teto_omega0"] = m["Sa_patamar_mediana"] / teto_swr if jan.any() else float("nan")
    m["Sa_patamar_sobre_teto_cs"] = m["Sa_patamar_mediana"] / teto_cs if jan.any() else float("nan")
    # sal que a salmoura tinha na primeira celula umida logo a frente da frente seca
    if np.isfinite(xd):
        # celula de referencia 'a frente': 4 celulas depois da primeira celula umida (S_l >= 0.30), fora da
        # transicao (a celula de transicao oscila com a posicao da frente dentro da malha, ver .md)
        iw = int(np.argmax(S_l >= 0.30)) + 4
        Yw = om[iw] * S_l[iw]
        m["x_celula_umida_frente"] = float(xc[iw])
        m["Sl_frente"] = float(S_l[iw]); m["Sg_frente"] = float(S_g[iw]); m["omega_frente"] = float(om[iw])
        m["Y_frente_por_poro"] = float(Yw)
        m["teto_local_phi0_Y_frente"] = float(PHI0 * Yw)
        m["Sa_patamar_sobre_teto_local"] = m["Sa_patamar_mediana"] / (PHI0 * Yw) if jan.any() else float("nan")
        m["phi_zona_seca_mediana"] = float(np.median(phi[jan])) if jan.any() else float("nan")
        m["kappa_zona_seca_mediana"] = float(np.median(kap[jan])) if jan.any() else float("nan")
        m["kappa_minimo"] = float(kap.min()); m["kappa_minimo_x"] = float(xc[kap.argmin()])
    # --- CO2 -------------------------------------------------------------------------------
    bif = (S_g > 0) & (S_l > 0)
    sal_pura = (S_g == 0) & (S_l > 0)
    C_cel = np.where(bif, S_g * (1 - C_W) + S_l * C_G, 0.0)   # salmoura pura: chi desconhecido, tomado 0
    wet = bif | sal_pura
    inv_wet = float((phi * C_cel)[wet].sum() * dx)
    inv_diss_bif = float((phi * S_l * C_G)[bif].sum() * dx)
    inv_gas_bif = float((phi * S_g * (1 - C_W))[bif].sum() * dx)
    m["CO2_injetado_u_t"] = U * P["c_inlet"] * t
    m["CO2_inv_gas_bifasico"] = inv_gas_bif
    m["CO2_inv_dissolvido_bifasico"] = inv_diss_bif
    m["CO2_inv_zona_seca_por_fechamento"] = m["CO2_injetado_u_t"] - inv_wet
    q_seco = float((phi * S_g)[seco].sum() * dx)
    m["CO2_z_medio_zona_seca"] = m["CO2_inv_zona_seca_por_fechamento"] / q_seco if q_seco > 0 else float("nan")
    m["CO2_wg_medio_zona_seca"] = 1.0 - m["CO2_z_medio_zona_seca"] if q_seco > 0 else float("nan")
    # --- finos, mineral, porosidade --------------------------------------------------------
    m["P_max"] = float(Pf.max()); m["P_max_x"] = float(xc[Pf.argmax()])
    m["phiP_int"] = float((phi * Pf).sum() * dx)
    m["Sf_max"] = float(Sf.max()); m["Sf_max_x"] = float(xc[Sf.argmax()]); m["Sf_int"] = float(Sf.sum() * dx)
    m["N_int"] = float(N.sum() * dx); m["N_min"] = float(N.min())
    m["inv_finos_total"] = m["phiP_int"] + m["Sf_int"] + m["N_int"]
    m["inv_finos_inicial"] = SIG_AI * L
    m["M_max"] = float(M.max()); m["M_max_x"] = float(xc[M.argmax()]); m["phiM_int"] = float((phi * M).sum() * dx)
    D = phi - PHI0 + Sa + Sf
    m["D_max"] = float(D.max()); m["D_max_x"] = float(xc[D.argmax()]); m["D_int"] = float(D.sum() * dx)
    m["phi_min"] = float(phi.min()); m["phi_max"] = float(phi.max())
    m["kappa_glob_harmonica"] = float(L / (np.sum(1.0 / kap) * dx))
    m["Sg_max"] = float(S_g.max()); m["Sl_min_nao_seca"] = float(S_l[S_l > 1e-9].min()) if (S_l > 1e-9).any() else float("nan")
    return m, Y


def main():
    entradas = pvd_entries()
    linhas, perfis = [], []
    for t, path in entradas:
        xc, dx, f = le_vtu(path)
        m, Y = metricas(t, xc, dx, f)
        linhas.append(m)
        xd = m["x_dry_Sl030"]
        if np.isfinite(xd):
            sel = np.where(xc <= xd + 2 * dx)[0]
            for j in sel:
                perfis.append({"pvi": m["pvi"], "t": t, "x": xc[j], "S_l": f["S_l"][j], "S_g": f["S_g"][j],
                               "Sa": f["Sa"][j], "A": f["A"][j], "Y": Y[j], "phi": f["phi"][j],
                               "kappa": f["kappa"][j]})
    cols = []
    for m in linhas:
        for k in m:
            if k not in cols:
                cols.append(k)
    with open(f"{OUT}/v3_metricas_por_snapshot.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for m in linhas:
            w.writerow({k: (f"{m[k]:.10g}" if isinstance(m.get(k), float) else m.get(k, "")) for k in cols})
    with open(f"{OUT}/v3_zona_seca_perfis.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(perfis[0].keys()))
        w.writeheader()
        for r in perfis:
            w.writerow({k: f"{x:.10g}" for k, x in r.items()})

    # --- velocidade da frente seca ---------------------------------------------------------------
    t = np.array([m["t"] for m in linhas])
    res = {"dx": dx, "n_snapshots": len(linhas)}
    for chave in ("x_dry_Sl030", "x_dry_Sl_2film", "x_seco_ultima_celula"):
        x = np.array([m[chave] for m in linhas])
        good = np.isfinite(x) & (t > 0)
        diffs = np.diff(x[good]) / np.diff(t[good])
        res[chave] = {
            "t": t[good].tolist(), "x": x[good].tolist(),
            "v_secante_por_unidade_de_t": diffs.tolist(),
            "v_media_x_sobre_t": (x[good] / t[good]).tolist(),
        }
        for t_min in (3.0, 6.0):
            g = good & (t >= t_min)
            if g.sum() >= 3:
                a, b = np.polyfit(t[g], x[g], 1)
                res[chave][f"ajuste_linear_t>={t_min}"] = {"v": a, "intercepto": b, "v_por_PVI": a / PVI_SCALE,
                                                           "n": int(g.sum())}
    # --- Rankine-Hugoniot da frente seca com os estados lidos nos campos ---------------------------
    rh = []
    for t_, path in entradas:
        if t_ < 3.0:
            continue
        xc, dx_, f = le_vtu(path)
        S_g, S_l, om, phi = f["S_g"], f["S_l"], f["omega"], f["phi"]
        xd = cross(xc, S_l, 0.30, True)
        iw = int(np.argmax(S_l >= 0.30)) + 4      # 4 celulas depois da primeira celula umida (fora da transicao)
        # estado a frente (umido): bifasico com chi = c_g, w_g = c_w
        Sg_w, Sl_w, phi_w = S_g[iw], S_l[iw], phi[iw]
        C_w = Sg_w * (1 - C_W) + Sl_w * C_G
        ff = float(fluxo_frac(np.array([Sg_w]), np.array([Sl_w]))[0])
        F_w = ff * (1 - C_W) + (1 - ff) * C_G
        # estado seco: gas seco z = 1 (w_g = 0): C = q, F_C = 1 ; usa-se phi local da zona seca
        phi_d = float(np.median(phi[(xc >= 1.0) & (xc <= xd - 1.0)]))
        q = 1.0 - f["A"][iw] - f["P"][iw]
        v_phi0 = U * (1.0 - F_w) / (PHI0 * (1.0 - C_w))
        v_phi_loc = U * (1.0 - F_w) / (phi_d * 1.0 - phi_w * C_w)
        # variante "so gas de c_w saturado como estado seco" (z = 1 - c_w): F = 1 - c_w => fluxo igual: velocidade 0
        rh.append({"t": t_, "pvi": t_ * PVI_SCALE, "x_dry": xd, "Sg_frente": float(Sg_w), "Sl_frente": float(Sl_w),
                   "f_gas_frente": ff, "F_C_frente": F_w, "C_frente": C_w, "phi_frente": float(phi_w),
                   "phi_seca_mediana": phi_d, "v_RH_phi0": v_phi0, "v_RH_phi_local": v_phi_loc})
    res["RH_frente_seca"] = rh
    sel = [r_ for r_ in rh if np.isfinite(r_["v_RH_phi_local"])]
    res["RH_resumo"] = {"v_RH_phi0_media": float(np.mean([r_["v_RH_phi0"] for r_ in rh])),
                        "v_RH_phi_local_media": float(np.mean([r_["v_RH_phi_local"] for r_ in sel])) if sel else None,
                        "nota": "estado a frente lido 4 celulas depois da primeira celula com S_l >= 0.30; estado seco z = 1 (C = q)"}
    # --- vazao de CO2 por volume poroso de rocha seca ----------------------------------------------
    vaz = []
    for m in linhas:
        if m["t"] <= 0 or not np.isfinite(m["x_dry_Sl030"]):
            continue
        xd = m["x_dry_Sl030"]
        Rb = U * m["t"] / (PHI0 * xd)        # volumes porosos de CO2 injetados por VP de rocha seca (phi0)
        # agua evaporada por VP seco: usa estado a frente
        Sl, om = m["Sl_frente"], m["omega_frente"]
        agua_frente = Sl * (1.0 - C_G - om)  # agua por vol. poroso (S_l = agua + sal + CO2 dissolvido)
        vaz.append({"t": m["t"], "pvi": m["pvi"], "x_dry": xd, "VP_CO2_por_VP_seco": Rb,
                    "VP_CO2_liquido_do_armazenado": (U * m["t"] - PHI0 * xd) / (PHI0 * xd),
                    "est_swr_sobre_cw": S_WR / C_W,
                    "est_agua_frente_sobre_cw": agua_frente / C_W,
                    "agua_frente_por_poro": agua_frente})
    res["vazao_CO2"] = vaz
    json.dump(res, open(f"{OUT}/v3_resumo_frente_seca.json", "w"), indent=1)
    print("snapshots:", len(linhas), "dx:", dx)
    print("escrito:", OUT)


if __name__ == "__main__":
    sys.exit(main())
