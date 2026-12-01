import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 do V10: recalculo independente a partir de resultados/saltfines/*.npz|json (nao usa compara.py).
import json, glob, os
import numpy as np
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
PHI0, SWR = 0.3, 0.558
CW = 0.08
SETS = {"S0": dict(om=0.13, cg=0.16, cw=0.08, cs=0.26),
        "S1": dict(om=0.06513405589264168, cg=0.026302484367808097, cw=0.08, cs=0.14866117705079387),
        "S1g": dict(om=0.06513405589264168, cg=0.048649227736172106, cw=0.08, cs=0.14866117705079387),
        "S2": dict(om=0.06513405589264168, cg=0.026302484367808097, cw=0.0015587918200960975, cs=0.14866117705079387)}
VB = 1.059640 / 1.088264

def load(tag):
    z = np.load(os.path.join(SF, tag + ".npz")); j = json.load(open(os.path.join(SF, tag + ".json")))
    return {k: z[k] for k in z.files}, j

def xcross(x, s, thr=0.3):
    idx = np.where((s[:-1] < thr) & (s[1:] >= thr))[0]
    if idx.size == 0: return np.nan
    i = idx[0]
    return x[i] + (thr - s[i]) * (x[i+1] - x[i]) / (s[i+1] - s[i])

def anal(tag, conj, k=-1, rule="first"):
    D, j = load(tag)
    x = D["x"]; t = D["t"]
    xd = np.array([xcross(x, D["S_l"][n]) for n in range(len(t))])
    sel = (t >= 3 - 1e-9) & (t <= t[k] + 1e-9) & np.isfinite(xd)
    v = np.polyfit(t[sel], xd[sel], 1)[0]
    S = D["S_l"][k]
    idry = np.nonzero(S >= 0.3)[0][0]
    ka = idry + np.nonzero(S[idry:] > 0.6)[0][0] if rule == "first" else idry + 4
    Y, A, Sa, ph, psl = (D[f][k][ka] for f in ("Y", "A", "Sa", "phi", "psi_l"))
    T = ph * (Y + A) + Sa; F = psl * (Y + A)
    pred = T - F / v
    w = (x >= 1) & (x <= xd[k] - 1)
    plat = np.median(D["Sa"][k][w])
    s = SETS[conj]
    om = Y / S / s["om"] if False else Y / D["S_l"][k][ka] / s["om"]
    cf = (1 - s["cw"] - s["cg"]) / (1 - s["cw"])
    return dict(tag=tag, v=v, xdry=xd[k], plat=plat, pred=pred, lr=plat / pred, om=om, dil=om - cf, dil_mat=om - (1 - s["cg"]),
                dil_fis=om - VB, phia=ph, Sl_a=D["S_l"][k][ka], dk=ka - idry, Sa0=D["Sa"][k][0], ncuts=j["n_cuts"],
                teto=plat / (PHI0 * SWR * s["om"] * (1 - s["cg"])), mean=D["Sa"][k][w].mean(), nwin=int(w.sum()),
                pred_phi0=PHI0 * (Y + A) + Sa - F / v)

out = {}
print("== series a/f/g: law_ratio, dilution ==")
for ser in ("a", "f", "g1", "g2"):
    for conj in ("S0", "S1", "S1g"):
        for N in (125, 500, 1000, 2000):
            tag = f"{ser}_{conj}_N{N}"
            if not os.path.exists(os.path.join(SF, tag + ".npz")): continue
            r = anal(tag, conj); out[tag] = r
            rm = anal(tag, conj, rule="m4")
            print(f"{tag:14s} v={r['v']:.5f} xdry={r['xdry']:.4f} plat={r['plat']:.6f} mean={r['mean']:.6f} pred={r['pred']:.6f} LR={r['lr']:.4f} "
                  f"LRm4={rm['lr']:.4f} LRphi0={r['plat']/r['pred_phi0']:.4f} om/om0={r['om']:.5f} dil={r['dil']:+.5f} dilmat={r['dil_mat']:+.5f} "
                  f"dilfis={r['dil_fis']:+.5f} dilm4={rm['dil']:+.5f} phia={r['phia']:.4f} Sla={r['Sl_a']:.3f} dk={r['dk']} teto={r['teto']:.4f} Sa0/plat={r['Sa0']/r['plat']:.4f} cuts={r['ncuts']}")
print("== factor S0/S1 ==")
for ser in ("a", "f"):
    for N in (500, 1000, 2000):
        a, b = out[f"{ser}_S0_N{N}"], out[f"{ser}_S1_N{N}"]
        print(ser, N, "meas", a["plat"] / b["plat"], "RH", a["pred"] / b["pred"], "dev", a["plat"] / b["plat"] / (a["pred"] / b["pred"]) - 1,
              "vs1.996", a["plat"] / b["plat"] / 1.996 - 1)
print("ceiling ratio", (0.13 * 0.84) / (SETS["S1"]["om"] * (1 - SETS["S1"]["cg"])))
print("== plateau convergence / Richardson ==")
for conj in ("S0", "S1", "S1g"):
    p1, p2, p3 = (out[f"a_{conj}_N{N}"]["plat"] for N in (500, 1000, 2000))
    d1, d2 = p1 - p2, p2 - p3
    print(conj, "P2000/P1000-1", p3 / p2 - 1, end=" ")
    if d1 * d2 > 0:
        p = np.log(d1 / d2) / np.log(2); lim = p3 - d2 / (2 ** p - 1)
        print("order", p, "lim", lim)
    else: print("non-monotonic")
print("== Sa0/plateau growth ==")
for conj in ("S0", "S1", "S1g"):
    r = [out[f"a_{conj}_N{N}"]["Sa0"] / out[f"a_{conj}_N{N}"]["plat"] for N in (500, 1000, 2000)]
    print(conj, r, "r2000/r500-1", r[2] / r[0] - 1)
print("== Sa0/(phi0 om0) max over all samples ==")
for conj in ("S0", "S1", "S1g"):
    mx, wh, mx2, wh2 = 0, None, 0, None
    for f in glob.glob(os.path.join(SF, "*.npz")):
        b = os.path.basename(f)[:-4]
        if f"_{conj}_" not in b + "_": continue
        if b.endswith("_passos"):
            z = np.load(f); v = z["Sa"][:, 0].max()
        else:
            z = np.load(f); v = z["Sa"][:, 0].max()
        rr = v / (PHI0 * SETS[conj]["om"])
        if rr > mx: mx, wh = rr, b
    e = os.path.join(SF, f"e_{conj}.json")
    if os.path.exists(e):
        J = json.load(open(e))
        for l in J["linhas"]:
            rr = l["Sa0_final"] / (PHI0 * SETS[conj]["om"])
            # also inventory
            if rr > mx2: mx2, wh2 = rr, (l["dx"], l["dt"])
    print(conj, "npz max", mx, wh, "| series e max (final)", mx2, wh2)
print("== salt_err ==")
m_all, m_100, who = 0, 0, None
for f in glob.glob(os.path.join(SF, "*.json")):
    b = os.path.basename(f)[:-5]
    if b.startswith(("e_", "trunc_dif", "g1", "g2")): continue
    J = json.load(open(f))
    v = max(abs(a["salt_err"]) for a in J["amostras"])
    if v > m_all: m_all, who = v, b
    if b[0] in "abdf" and J["params"]["mesh_cells"] >= 400 and J["params"]["domain_length"] == 100:
        m_100 = max(m_100, v)
print("max all", m_all, who, "max L100 N>=400", m_100)
json.dump({k: {kk: float(vv) if not isinstance(vv, str) else vv for kk, vv in r.items()} for k, r in out.items()},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "recalc_r2.json"), "w"), indent=1)
