# -*- coding: utf-8 -*-
"""Auditoria r3 do V07: recalculo independente a partir de resultados/series (nao importa compara/metricas/casos)."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import glob, gzip, json, math, os, sys
import numpy as np

S = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados/series")
PHI0, DX, U, SWR = 0.3, 0.5, 1.0, 0.558


def le(idr):
    meta = json.load(open(os.path.join(S, idr + ".json")))
    with gzip.open(os.path.join(S, idr + ".csv.gz"), "rt") as f:
        cab = f.readline().strip().split(",")
        arr = np.loadtxt(f, delimiter=",")
    return meta, {k: arr[:, i] for i, k in enumerate(cab)}


def flash(p, C, Y, A, Sa):
    phi = np.maximum(PHI0 - Sa, PHI0 * p["phi_min_ratio"])
    q = np.maximum(1 - A, p["q_floor"])
    z = np.clip(C / q, 0, 1)
    a = 1 - p["c_w"] - p["c_g"]
    sh = np.clip((z - p["c_g"]) / a, 0, 1)
    Sg, Sl = sh * q, (1 - sh) * q
    chi = np.minimum(z, p["c_g"])
    wg = np.minimum(p["c_w"], 1 - z)
    return dict(phi=phi, q=q, z=z, Sg=Sg, Sl=Sl, chi=chi, wg=wg)


def analisa(idr):
    meta, d = le(idr)
    p = meta["params"]; c = meta["caso"]
    cs, cg, cw, om, tau = p["c_s"], p["c_g"], p["c_w"], c["omega_r"], p["tau_salt"]
    a = 1 - cw - cg
    t, dt = d["t"], d["dt"]
    fl = flash(p, d["C"], d["Y"], d["A"], d["Sa"])
    r = {"id": idr, "conj": c["conjunto"], "tau": tau, "nivel": c["nivel_dt"], "cw": cw, "cg": cg, "om": om,
         "n_cuts": meta["n_cuts"]}
    r["flash_dSl"] = float(np.max(np.abs(fl["Sl"] - d["S_l"])))
    Psi = fl["phi"] * (d["Y"] - cs * fl["Sl"])
    r["cry_d"] = float(np.max(np.abs(np.maximum(Psi, 0) / tau - d["cry"])))
    dtn = meta["dt"]
    fV = 1 - fl["Sl"] / SWR
    fs = 1 - om / cs
    h = dtn * cw * U / (a * PHI0 * DX * SWR)          # passo de f_V antes do inicio
    ion = int(np.argmax(d["cry"] > 1e-12)); ion0 = int(np.argmax(d["cry"] > 0))
    r["ion"], r["ion0"] = ion, ion0
    x = fs / h
    r["eps"] = x - math.floor(x + 1e-9)               # posicao de f* dentro do passo (0 = no da grade)
    r["n_prev"] = math.floor(x + 1e-9) + 1
    r["ion_ok"] = (ion == r["n_prev"])
    # cortes antes do inicio
    r["cortes_antes_on"] = int(np.sum(np.abs(dt[1:ion + 1] - dtn) > 1e-12 * dtn))
    r["h_med"] = float(np.max(np.abs(np.diff(fV[:ion]) - h))) if ion > 1 else 0.0
    r["razao"] = abs(fV[ion] - fs) / h
    r["razao0"] = abs(fV[ion0] - fs) / h
    r["dt_tau"] = dtn / tau
    # equilibrio dentro do passo: fator K = a/(a - c_s(1 - c_w))
    r["K_eq"] = a / (a - cs * (1 - cw))
    # secagem
    idry = int(np.argmax(fl["Sl"] < 1e-9)); r["idry"] = idry
    tdry = t[idry]
    G = U * t / (PHI0 * DX * SWR)
    Geq = ((1 - cw) * (1 - om) - cg) / cw
    Gf = (1 - cw - cg) / cw
    r["Gdry"] = G[idry]; r["Geq"] = Geq; r["Gf"] = Gf
    r["beta"] = (G[idry] - Geq) / (Gf - Geq)
    # interpolado: S_l linear entre idry-1 e idry ate 0
    s1, s2 = fl["Sl"][idry - 1], fl["Sl"][idry]
    ti = t[idry - 1] + (t[idry] - t[idry - 1]) * s1 / (s1 - s2)
    r["Gdry_i"] = U * ti / (PHI0 * DX * SWR); r["beta_i"] = (r["Gdry_i"] - Geq) / (Gf - Geq)
    # sal
    sal = fl["phi"] * (d["Y"] + d["A"]) + d["Sa"]
    sal0 = sal[0]
    r["sal_dry"] = abs(sal[idry] / sal0 - 1)
    i5 = int(np.argmax(t >= tdry + 5 * tau - 1e-12)) if np.any(t >= tdry + 5 * tau - 1e-12) else len(t) - 1
    r["sal_5tau"] = abs(sal[i5] / sal0 - 1)
    r["sal_fim"] = abs(sal[-1] / sal0 - 1)
    r["salt_err_mod"] = meta["balance_errors_modelo_global"]["salt_err"]
    teto = PHI0 * SWR * om
    r["teto"] = abs(d["Sa"][-1] / teto - 1)
    r["teto5"] = abs(d["Sa"][i5] / teto - 1)
    # CO2 da celula: d(phi C)/dt = u/dx (1 - (1 - w_g)) = u w_g /dx (f = 1)
    co2 = fl["phi"] * d["C"] - fl["phi"][0] * d["C"][0] - np.cumsum(dt * U / DX * fl["wg"])
    r["co2"] = float(np.max(np.abs(co2)))
    # agua
    invw = fl["phi"] * (fl["Sg"] * fl["wg"] + fl["Sl"] * (1 - fl["chi"]) - d["Y"])
    outw = np.cumsum(dt * U / DX * fl["wg"])
    r["d_invw"] = float(np.max(np.abs(invw - d["inv_w"])))
    r["d_outw"] = float(np.max(np.abs(outw - d["out_w"])))
    werr = (invw[-1] + outw[-1] - invw[0]) / invw[0]
    r["werr"] = werr
    r["werr_id"] = abs(werr - fl["phi"][-1] * (d["C"][-1] - 1) / invw[0])
    r["C_fim"] = d["C"][-1]
    # fantasma da matriz
    Yd = d["Y"][idry]
    r["fant_matriz"] = fl["phi"][idry] * Yd / invw[0]
    # identidade w_liq (z <= 1 - c_w)
    wl = fl["phi"] * (fl["Sl"] * (1 - fl["chi"]) - d["Y"])
    Y0 = d["Y"][0]
    ide = PHI0 * (1 - Y0) - fl["phi"] * d["C"] * (1 + cw / a) + (cw * cg / a) * (PHI0 * (1 - Y0) + fl["phi"] * d["Y"])
    msk = fl["z"] <= 1 - cw
    r["wliq_id"] = float(np.max(np.abs((wl - ide)[msk])))
    r["d_wliq"] = float(np.max(np.abs(wl - d["w_liq"])))
    # G_99 (f_W = 1 - w_liq/w0 = 0.99) interpolado
    fW = 1 - wl / wl[0]
    j = int(np.argmax(fW >= 0.99))
    tt = t[j - 1] + (t[j] - t[j - 1]) * (0.99 - fW[j - 1]) / (fW[j] - fW[j - 1])
    r["G99"] = U * tt / (PHI0 * DX * SWR)
    # termo de agua no gas retido em f_W = 0.99 (interpolado)
    term = (cw * cg / a) * fl["phi"] * d["Y"] / wl[0]
    r["term99"] = term[j - 1] + (term[j] - term[j - 1]) * (0.99 - fW[j - 1]) / (fW[j] - fW[j - 1])
    # ramo: -dX/d(V/V0) em tau = 0.003, janela V/V0 em [0.2, 0.8] omega_r/c_s
    X = (fl["phi"] * d["A"] + d["Sa"]) / (PHI0 * SWR)
    V = fl["Sl"] / SWR
    w = (V >= 0.2 * om / cs) & (V <= 0.8 * om / cs)
    if w.sum() > 5:
        r["ramo"] = -np.polyfit(V[w], X[w], 1)[0] / cs - 1
        r["ramo_n"] = int(w.sum())
    # X(t*) com t* = t_on + tau, interpolado (t_on = instante de cruzamento de f*)
    r["t_on"] = t[ion - 1] + (fs - fV[ion - 1]) / (fV[ion] - fV[ion - 1]) * (t[ion] - t[ion - 1]) if False else (fs / h) * dtn
    ts = r["t_on"] + tau
    r["Xts"] = float(np.interp(ts, t, X))
    r["passos"] = len(t) - 1
    r["dt_cortes"] = int(np.sum(np.abs(dt[1:] - np.where(t[1:] <= tdry + 1e-15, dtn, max(dtn, 0.01))) > 1e-9 * dtn))
    return r


if __name__ == "__main__":
    ids = sorted(os.path.basename(x)[:-5] for x in glob.glob(S + "/*.json"))
    ids = [i for i in ids if "__20" not in i]
    R = [analisa(i) for i in ids]
    json.dump(R, open(os.path.join(os.path.dirname(__file__), "a3_runs.json"), "w"), indent=0, default=float)
    print(len(R), "rodadas")
