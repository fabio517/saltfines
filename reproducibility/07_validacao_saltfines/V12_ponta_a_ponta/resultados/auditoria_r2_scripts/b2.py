import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - b2: fator de sal (patamar e inventario com tres referencias), reimplementado
# a partir do texto do LEIAME secao 4 (nao importa compara.py).
import json, math
import numpy as np

SF = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines")
PHI0 = 0.30


def load(tag):
    j = json.load(open(f"{SF}/{tag}.json"))
    z = np.load(f"{SF}/{tag}.npz")
    return j, {k: z[k] for k in z.files}


def xdry_series(j):
    out = []
    for a in j["amostras"]:
        v = a["x_dry30"]
        if v is None or not np.isfinite(v):
            v = 100.0 if (a["x_dry0"] or 0) >= 50 else 0.0
        out.append(v)
    return np.array(out)


def state(z, i, k):
    g = {n: float(z[n][i][k]) for n in ("phi", "C", "Y", "A", "Sa", "psi_l", "f", "w_g", "chi", "S_l")}
    g["FC"] = g["f"] * (1 - g["w_g"]) + (1 - g["f"]) * g["chi"]
    return g


def analyse(tag, pvi, rule="primeiro"):
    j, z = load(tag)
    p = j["params"]
    i = int(np.argmin(np.abs(z["pvi"] - pvi)))
    assert abs(z["pvi"][i] - pvi) < 1e-9
    x = z["x"]
    dx = x[1] - x[0]
    xd = xdry_series(j)
    t = z["t"]
    sel = (t >= 3.0 - 1e-9) & (t <= t[i] + 1e-9)
    v = np.polyfit(t[sel], xd[sel], 1)[0]
    Sl = z["S_l"][i]
    idry = int(np.argmax(Sl >= 0.30))
    if rule == "primeiro":
        ka = idry + int(np.argmax(Sl[idry:] > 0.6))
    else:
        ka = idry + 4
    nb = math.ceil((5 * v * (p["tau_salt"] + p["tau_strand"]) + 3 * dx) / dx)
    kb = max(idry - 1 - nb, 1)
    ea, eb = state(z, i, ka), state(z, i, kb)
    Ta = ea["phi"] * (ea["Y"] + ea["A"]) + ea["Sa"]
    Fa = ea["psi_l"] * (ea["Y"] + ea["A"])
    Sp = Ta - Fa / v
    win = (x >= 1.0) & (x <= xd[i] - 1.0)
    pl = float(np.median(z["Sa"][i][win]))
    inv = float(z["Sa"][i].sum() * dx)
    vC = (eb["FC"] - ea["FC"]) / (eb["phi"] * eb["C"] - ea["phi"] * ea["C"])
    return dict(pl=pl, Sp=Sp, inv=inv, xd=xd[i], v=v, vC=vC, Fa_frac=Fa / (v * Ta), ka=ka - idry, kb=kb)


rows = []
for N, pvi, pre in ((800, 0.35, "B_{}"), (2000, 0.30, "A_{}_N2000"), (1000, 0.30, "A_{}_N1000")):
    for rule in ("primeiro", "dk4"):
        s0 = analyse(pre.format("S0"), pvi, rule)
        for c in ("S1", "S1g", "so_cs", "so_cg1", "so_cg2", "so_ce"):
            tag = pre.format(c)
            try:
                sk = analyse(tag, pvi, rule)
            except Exception as e:  # noqa
                continue
            fpl = s0["pl"] / sk["pl"]
            frh = s0["Sp"] / sk["Sp"]
            fint = s0["inv"] / sk["inv"]
            ref_x = frh * s0["xd"] / sk["xd"]
            ref_v = frh * s0["vC"] / sk["vC"]
            print(f"N{N} {rule:8s} {c:7s} plato {fpl:.5f} RH {frh:.5f} dev {100*(fpl/frh-1):+.2f}% | int {fint:.5f} "
                  f"lit {100*(fint/frh-1):+.2f}% xdmed {100*(fint/ref_x-1):+.2f}% vC {100*(fint/ref_v-1):+.2f}% "
                  f"| xd ratio {s0['xd']/sk['xd']:.4f} vC ratio {s0['vC']/sk['vC']:.4f} vfit ratio {s0['v']/sk['v']:.4f}")
