# -*- coding: utf-8 -*-
"""Auditoria r3 do V10: recalculo independente (nao usa compara.py) a partir dos npz/json de resultados/saltfines.
Uso: python3 recalc_r3.py > recalc_r3.txt
Somente numpy; nenhum Firedrake."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, os, glob
import numpy as np

SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
PHI0 = 0.30
OUT = {}


def load(tag):
    z = np.load(os.path.join(SF, tag + ".npz"))
    j = json.load(open(os.path.join(SF, tag + ".json")))
    return {k: z[k] for k in z.files}, j


def xcross(x, s, thr=0.30):
    # primeiro cruzamento ascendente de S_l = thr
    i = np.nonzero((s[:-1] < thr) & (s[1:] >= thr))[0]
    if i.size == 0:
        return np.nan
    i = i[0]
    return x[i] + (thr - s[i]) / (s[i + 1] - s[i]) * (x[i + 1] - x[i])


def analisa(tag, idx=-1, dks=range(0, 13)):
    z, j = load(tag)
    p = j["params"]
    cw, cg, om0 = p["c_w"], p["c_g"], p["omega_0"]
    x, t = z["x"], z["t"]
    n = len(t)
    idx = idx % n
    xd = np.array([xcross(x, z["S_l"][k]) for k in range(n)])
    sel = (t >= 3 - 1e-9) & (t <= t[idx] + 1e-9) & np.isfinite(xd)
    v = np.polyfit(t[sel], xd[sel], 1)[0]
    S = z["S_l"][idx]
    xdry = xd[idx]
    win = (x >= 1.0) & (x <= xdry - 1.0)
    plat = np.median(z["Sa"][idx][win])
    idry = int(np.nonzero(S >= 0.30)[0][0])
    kprim = idry + int(np.nonzero(S[idry:] > 0.6)[0][0])
    res = {"tag": tag, "N": len(x), "pvi": float(z["pvi"][idx]), "x_dry": xdry, "v_dry": v, "plat": plat,
           "plat_mean": float(np.mean(z["Sa"][idx][win])), "dk_prim": kprim - idry, "n_cuts": j["n_cuts"],
           "Sa0": float(z["Sa"][idx][0]), "Sa0_max_all": float(np.max(z["Sa"][:, 0])) / (PHI0 * om0)}

    def st(k):
        ph, Y, A, Sa, psi = (z[f][idx][k] for f in ("phi", "Y", "A", "Sa", "psi_l"))
        T = ph * (Y + A) + Sa
        F = psi * (Y + A)
        return dict(T=T, F=F, pred=T - F / v, lr=plat / (T - F / v), frac=(T - plat) / (F / v), FvT=F / v / T,
                    pT=plat / T, phi=ph, Sl=S[k], om=Y / S[k] / om0, psis=z["psi_salt"][idx][k], psil=psi, A=A)
    prim = st(kprim)
    res.update({"lr_prim": prim["lr"], "FvT_prim": prim["FvT"], "pT_prim": prim["pT"], "frac_prim": prim["frac"],
                "om_prim": prim["om"], "phi_prim": prim["phi"], "Sl_prim": prim["Sl"], "A_prim": prim["A"],
                "psis_minus_psil_prim": prim["psis"] - prim["psil"]})
    a, b = 1 - cw - cg, 1 - cw
    res["closed"] = a / b
    res["err_dil"] = prim["om"] - a / b
    res["err_fis"] = prim["om"] - 0.9736977
    res["H3"] = a / b * (prim["phi"] / PHI0) ** (-b / (a * prim["Sl"]))
    res["err_H3"] = prim["om"] - res["H3"]
    res["dk"] = {dk: st(idry + dk) for dk in dks}
    res["Sa0_over_plat"] = res["Sa0"] / plat
    res["teto"] = PHI0 * 0.558 * om0 * (1 - cg)
    res["frac_teto"] = plat / res["teto"]
    res["salt_err_max"] = max(abs(l["salt_err"]) for l in j["amostras"])
    return res, z, j, v


def fmt(r):
    d4 = r["dk"][4]; d8 = r["dk"][8]
    return (f"{r['tag']:14s} N={r['N']:5d} cuts={r['n_cuts']} xdry={r['x_dry']:.4f} v={r['v_dry']:.5f} plat={r['plat']:.7f} "
            f"dkp={r['dk_prim']} LRp={r['lr_prim']:.4f} FvTp={100*r['FvT_prim']:.2f}% pTp={r['pT_prim']:.4f} "
            f"LR4={d4['lr']:.4f} fr4={d4['frac']:+.3f} FvT4={100*d4['FvT']:.2f}% pT4={d4['pT']:.4f} LR8={d8['lr']:.4f} fr8={d8['frac']:+.3f} "
            f"om={r['om_prim']:.5f} edil={r['err_dil']:+.5f} efis={r['err_fis']:+.5f} H3={r['H3']:.5f} eH3={r['err_H3']:+.5f} "
            f"Sa0/pl={r['Sa0_over_plat']:.4f} Sa0max/(phi0w0)={r['Sa0_max_all']:.4f} fteto={r['frac_teto']:.4f} serr={r['salt_err_max']:.2e} "
            f"phia={r['phi_prim']:.4f} Sla={r['Sl_prim']:.4f} A={r['A_prim']:.2e} dpsi={r['psis_minus_psil_prim']:.1e}")


R = {}
for ser in ("a", "f"):
    for c in ("S0", "S1", "S1g"):
        for N in (500, 1000, 2000, 4000):
            tag = f"{ser}_{c}_N{N}"
            r, z, j, v = analisa(tag)
            R[tag] = r
            print(fmt(r))
for tag in ("g1_S0_N1000", "g1_S1_N1000", "g2_S0_N1000", "g2_S1_N1000", "g1_S0_N500", "g1_S1_N500", "g2_S0_N500", "g2_S1_N500",
            "b_S0_N800", "b_S1_N800", "b_S1g_N800", "a_S0_N125"):
    r, z, j, v = analisa(tag)
    R[tag] = r
    print(fmt(r))

print("\n# fator S0/S1 e previsao RH")
for ser in ("a", "f"):
    for N in (500, 1000, 2000, 4000):
        a0, a1 = R[f"{ser}_S0_N{N}"], R[f"{ser}_S1_N{N}"]
        fm = a0["plat"] / a1["plat"]
        fp = (a0["plat"] / a0["lr_prim"]) / (a1["plat"] / a1["lr_prim"])
        print(f"{ser} N={N}: medido {fm:.5f} RH {fp:.5f} desvio {100*(fm/fp-1):+.2f}% vs1.996 {100*(fm/1.996-1):+.2f}%")

print("\n# convergencia do patamar")
for c in ("S0", "S1", "S1g"):
    p = [R[f"a_{c}_N{N}"]["plat"] for N in (500, 1000, 2000, 4000)]
    print(c, ["%.7f" % q for q in p], "1000->2000 %.2e" % (p[2] / p[1] - 1), "2000->4000 %.2e" % (p[3] / p[2] - 1))
    p1, p2, p3 = p[0], p[1], p[2]
    r = (p1 - p2) / (p2 - p3)
    if r > 0:
        o = np.log(r) / np.log(2)
        lim = p3 - (p2 - p3) / (2 ** o - 1)
        print("   Richardson 500-1000-2000: ordem %.4f lim %.7f" % (o, lim))
    r2 = (p[1] - p[2]) / (p[2] - p[3])
    print("   razao (1000-2000)/(2000-4000) = %.3f" % r2)

print("\n# Sa(0)/patamar vs malha")
for c in ("S0", "S1", "S1g"):
    q = [R[f"a_{c}_N{N}"]["Sa0_over_plat"] for N in (500, 1000, 2000, 4000)]
    print(c, ["%.4f" % v for v in q], "r2000/r500-1 = %+.4f" % (q[2] / q[0] - 1), "r4000/r2000-1 = %+.4f" % (q[3] / q[2] - 1))

print("\n# excesso com phi variavel em dk=4 (completa - f)")
for N in (2000, 4000):
    print(N, ["%s %+.2f%%" % (c, 100 * (R[f"a_{c}_N{N}"]["dk"][4]["lr"] - R[f"f_{c}_N{N}"]["dk"][4]["lr"])) for c in ("S0", "S1", "S1g")])

json.dump({k: {kk: (vv if not isinstance(vv, dict) else {str(a): {b: float(c) for b, c in d.items()} for a, d in vv.items()})
               for kk, vv in r.items()} for k, r in R.items()},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "recalc_r3.json"), "w"), indent=1, default=float)
