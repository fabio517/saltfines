import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria independente V07 (nao reusa compara.py nem metricas.py)
import glob, json, os, gzip, math
import numpy as np

R = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
S = R + "/series"
PHI0, DX, U = 0.30, 0.5, 1.0

def load(cid):
    d = np.genfromtxt(f"{S}/{cid}.csv.gz", delimiter=",", names=True)
    m = json.load(open(f"{S}/{cid}.json"))
    return m, d

def flash(p, C, Y, A, Sa):
    phi = np.maximum(PHI0 - Sa, p["porosidade"] * p["phi_min_ratio"])
    q = np.maximum(1 - A, p["q_floor"])
    z = np.clip(C / q, 0, 1)
    a = 1 - p["c_w"] - p["c_g"]
    sh = np.clip((z - p["c_g"]) / a, 0, 1)
    Sg, Sl = sh * q, (1 - sh) * q
    chi = np.minimum(z, p["c_g"])
    wg = np.minimum(p["c_w"], 1 - z)
    return phi, Sl, Sg, chi, wg, z

ids = sorted(os.path.basename(x)[:-5] for x in glob.glob(S + "/*.json") if "__20" not in x)
print(len(ids), "rodadas")
out = {}
for cid in ids:
    m, d = load(cid)
    p = m["params"]; c = m["caso"]
    t, dt = d["t"], d["dt"]
    C, Y, A, Sa = d["C"], d["Y"], d["A"], d["Sa"]
    phi, Sl, Sg, chi, wg, z = flash(p, C, Y, A, Sa)
    r = {"id": cid, "tau": c["tau"], "dt": m["dt"], "cw": p["c_w"], "cg": p["c_g"], "cs": p["c_s"], "om": c["omega_r"],
         "n_cuts": m["n_cuts"], "nivel": c["nivel_dt"], "conj": c["conjunto"], "cwn": c["cw_nome"]}
    # consistencia da reconstrucao gravada
    r["rec_Sl"] = float(np.max(np.abs(Sl - d["S_l"])))
    # passo efetivo: dt gravado vs diff(t)
    r["dt_cons"] = float(np.max(np.abs(np.diff(t) - dt[1:])))
    cutsteps = np.where(np.abs(dt[1:] - m["dt"]) > 1e-12 * m["dt"])[0] + 1
    Sl0 = Sl[0]
    om = c["omega_r"]; cs, cw, cg = p["c_s"], p["c_w"], p["c_g"]
    a = 1 - cw - cg
    fV = 1 - Sl / Sl0
    X = (phi * A + Sa) / (PHI0 * Sl0)
    G = U * t / (PHI0 * DX * Sl0)
    fstar = 1 - om / cs
    teto = PHI0 * Sl0 * om
    Geq = ((1 - cw) * (1 - om) - cg) / cw
    Gf = a / cw
    # onset
    for thr, key in ((0.0, "on0"), (1e-12, "on12")):
        idx = np.where(d["cry"] > thr)[0]
        if idx.size:
            i = idx[0]
            dlt = abs(fV[i] - fstar)
            b1 = abs(fV[i - 1] - fV[i - 2])          # incremento de 1 passo antes do inicio
            r[key + "_ratio"] = dlt / b1
            r[key + "_d"] = dlt
            r[key + "_i"] = int(i)
            r[key + "_cut_near"] = bool(np.any(np.abs(cutsteps - i) <= 2))
    # dry
    idry = int(np.argmax(Sl < 1e-9))
    r["G_seco"] = float(G[idry]); r["Geq"] = Geq; r["Gf"] = Gf
    r["beta"] = (G[idry] - Geq) / (Gf - Geq)
    # cruzamento: interpolacao de S_l -> 0 entre idry-1 e idry (S_l(idry)=0)
    zc = 1 - cw
    th = (zc - z[idry - 1]) / (z[idry] - z[idry - 1]); th = min(max(th, 0.0), 1.0)
    Gx = G[idry - 1] + th * (G[idry] - G[idry - 1])
    r["beta_x"] = (Gx - Geq) / (Gf - Geq)
    r["dGrel"] = G[idry] / Geq - 1
    r["dt_over_tau"] = m["dt"] / c["tau"]
    # excesso de gas: identidade no cruzamento interpolado
    Yx = Y[idry - 1] + th * (Y[idry] - Y[idry - 1]); phx = phi[idry - 1] + th * (phi[idry] - phi[idry - 1])
    pred = (1 - cw) * (phx / PHI0) * Yx / (cw * Sl0)
    r["exc_dev"] = abs((Gx - Geq) - pred) / pred if pred > 0 else np.nan
    # teto
    r["ceil"] = abs(Sa[-1] / teto - 1)
    j5 = int(np.argmax(t >= t[idry] + 5 * c["tau"]))
    r["ceil5"] = abs(Sa[j5] / teto - 1)
    # sal da celula
    inv_s = phi * (Y + A) + Sa
    r["salt_cell"] = float(np.max(np.abs(inv_s / inv_s[0] - 1)))
    r["salt_glob"] = abs(m["balance_errors_modelo_global"]["salt_err"])
    dsalt = np.diff(inv_s)
    r["salt_step_max"] = float(np.max(np.abs(dsalt)))
    cr = d["cry"][1:]
    r["salt_drift_corr"] = float(np.corrcoef(np.abs(dsalt), cr)[0, 1]) if np.std(cr) > 0 else np.nan
    # CO2: phi C - phi0 C0 = sum dt (u/dx) w_g
    outw = np.concatenate([[0.0], np.cumsum(dt[1:] * (U / DX) * wg[1:])])
    r["co2"] = float(np.max(np.abs(phi * C - phi[0] * C[0] - outw)))
    # agua: inv_w = phi (S_g w_g + S_l (1 - chi) - Y)
    invw = phi * (Sg * wg + Sl * (1 - chi) - Y)
    werr = (invw + outw - invw[0]) / invw[0]
    r["werr_fim"] = float(werr[-1]); r["werr_max"] = float(np.max(np.abs(werr)))
    r["werr_id"] = abs(werr[-1] - phi[-1] * (C[-1] - 1) / invw[0])
    r["C_fim"] = float(C[-1])
    # criterio de agua como escrito: fantasma phi Y(S_l=0)/w0
    w0 = phi[0] * (Sl[0] * (1 - chi[0]) - Y[0])
    fant = phi[idry] * Y[idry] / w0
    r["fant"] = fant
    r["wcrit_dev"] = abs(werr[-1] - fant) / fant if fant > 0 else np.nan
    # ramo
    Vr = Sl / Sl0; Vst = om / cs
    io = r.get("on12_i", 0)
    sel = (Vr <= 0.8 * Vst) & (Vr >= 0.2 * Vst) & (np.arange(len(t)) > io)
    if sel.sum() > 5:
        r["slope_rel"] = -np.polyfit(Vr[sel], X[sel], 1)[0] / cs - 1
    # estado em t* = t_on(eq) + tau
    C0 = C[0]
    # inicio em tau->0: S_pre = ((1-cw) - C)/a = Y0/cs  ; Y0 = om Sl0
    Con = (1 - cw) - a * om * Sl0 / cs
    ton = (Con - C0) * PHI0 * DX / (cw * U)
    r["ton_eq"] = ton
    r["X_star"] = float(np.interp(ton + c["tau"], t, X))
    # f_W e G_99
    wl = phi * (Sl * (1 - chi) - Y)
    fW = 1 - wl / wl[0]
    k = int(np.argmax(fW >= 0.99))
    r["G99"] = float(G[k - 1] + (0.99 - fW[k - 1]) * (G[k] - G[k - 1]) / (fW[k] - fW[k - 1]))
    out[cid] = r

json.dump(out, open(os.path.dirname(__file__) + "/aud_v07_runs.json", "w"), indent=0, default=float)
L = list(out.values())
def mx(key, filt=lambda r: True):
    v = [(r[key], r["id"]) for r in L if filt(r) and key in r and np.isfinite(r[key])]
    return max(v) if v else None
def mn(key, filt=lambda r: True):
    v = [(r[key], r["id"]) for r in L if filt(r) and key in r and np.isfinite(r[key])]
    return min(v) if v else None
print("rec_Sl max", mx("rec_Sl"), "dt_cons", mx("dt_cons"))
print("onset ratio (cry>1e-12, 1-step bound) max", mx("on12_ratio"))
print("onset ratio (cry>0) max", mx("on0_ratio"))
print("onset ratio dt/tau<=0.1", mx("on12_ratio", lambda r: r["dt_over_tau"] <= 0.1))
print("onset: runs with cut within 2 steps of onset:", sum(r.get("on12_cut_near", False) for r in L))
print("onset differs cry>0 vs >1e-12:", [r["id"] for r in L if r.get("on0_i") != r.get("on12_i")])
print("ceil max", mx("ceil"), "ceil5 max", mx("ceil5"))
print("salt_glob max", mx("salt_glob"), "salt_cell max", mx("salt_cell"), "salt_step max", mx("salt_step_max"))
print("salt_glob tau<=0.05 max", mx("salt_glob", lambda r: r["tau"] <= 0.05))
print("beta min/max", mn("beta"), mx("beta"))
print("dGrel tau=0.003 max", mx("dGrel", lambda r: r["tau"] == 0.003))
print("slope_rel tau=0.003 max abs", max((abs(r["slope_rel"]), r["id"]) for r in L if r["tau"] == 0.003 and "slope_rel" in r))
print("werr_fim tau=0.003 max", max((abs(r["werr_fim"]), r["id"]) for r in L if r["tau"] == 0.003))
print("werr_fim tau<=0.05 max", max((abs(r["werr_fim"]), r["id"]) for r in L if r["tau"] <= 0.05))
print("werr identity max", mx("werr_id"))
print("water crit as written (tau>0.01) min/max", mn("wcrit_dev", lambda r: r["tau"] > 0.01), mx("wcrit_dev", lambda r: r["tau"] > 0.01))
print("excess dev tau>0.01 dt/tau<=0.1", mx("exc_dev", lambda r: r["tau"] > 0.01 and r["dt_over_tau"] <= 0.1),
      sum(1 for r in L if r["tau"] > 0.01 and r["dt_over_tau"] <= 0.1))
print("excess dev tau>0.01 all", mx("exc_dev", lambda r: r["tau"] > 0.01))
print("co2 max", mx("co2"))
print("n_cuts: runs", sum(r["n_cuts"] > 0 for r in L), "total", sum(r["n_cuts"] for r in L))
print("tau=0.003 runs without cuts:", [r["id"] for r in L if r["tau"] == 0.003 and r["n_cuts"] == 0])
# beta slope (refined combos, d2), my S_l crossing estimator
for combo in ("S0_cg0_om0_cwdecl", "S1_cgS_omr_cwdecl"):
    for est in ("beta_x", "beta"):
        taus = [0.05, 0.0125, 0.003]
        b = [out[f"{combo}_tau{tt:g}_d2"][est] for tt in taus]
        s = np.polyfit(np.log(taus), np.log(b), 1)[0]
        print("beta slope", combo, est, b, round(s, 5))
for combo in ["S0_cg0_om0_cwdecl", "S0_cgS_omr_cwdecl", "S0_cgS_om0_cwdecl", "S1_cg0_om0_cwdecl", "S1_cgS_omr_cwdecl",
              "S1_cgS_om0_cwdecl", "S1co2_cg0_om0_cwdecl", "S1co2_cgS_omr_cwdecl", "S1co2_cgS_om0_cwdecl"]:
    taus = [0.05, 0.0125, 0.003]
    def best(tt):
        for nv in (2, 0):
            k = f"{combo}_tau{tt:g}_d{nv}"
            if k in out: return out[k]["beta_x"]
    b = [best(tt) for tt in taus]
    print("  slope", combo, round(np.polyfit(np.log(taus), np.log(b), 1)[0], 4))
# ordem em dt de X(t*)
for combo in ("S0_cg0_om0_cwdecl", "S1_cgS_omr_cwdecl", "S1_cgS_omr_cwef"):
    for tt in (0.2, 0.05, 0.0125, 0.003):
        Xs = [out[f"{combo}_tau{tt:g}_d{nv}"]["X_star"] for nv in (0, 1, 2)]
        cuts = [out[f"{combo}_tau{tt:g}_d{nv}"]["n_cuts"] for nv in (0, 1, 2)]
        pp = math.log2(abs((Xs[0] - Xs[1]) / (Xs[1] - Xs[2])))
        dt0t = out[f"{combo}_tau{tt:g}_d0"]["dt_over_tau"]
        print(f"order {combo} tau={tt} dt0/tau={dt0t:.3g} p={pp:.4f} X={Xs} cuts={cuts}")
# onset excess in refined combos
for nv in (0, 1, 2):
    ex = max(out[f"{cb}_tau{tt:g}_d{nv}"]["on12_ratio"] - 1 for cb in ("S0_cg0_om0_cwdecl", "S1_cgS_omr_cwdecl", "S1_cgS_omr_cwef") for tt in (0.2, 0.05, 0.0125, 0.003))
    print("onset excess level", nv, ex)
