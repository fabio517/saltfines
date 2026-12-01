import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r3: sobrescritas das rodadas novas contra conjuntos.json (V01) e V07; porta g_rock em PVI 0.35.
import json, numpy as np
R = (RP.CCS_STR + "/07_validacao_saltfines/")
S = R + "V12_ponta_a_ponta/resultados/saltfines/"
cj = json.load(open(R + "V01_ancoras/resultados/conjuntos.json"))["conjuntos"]
S3 = cj["S3"]["overrides"]; b = cj["S3"]["banda_c_e"]; cg2 = cj["S1g"]["overrides"]["c_g"]
cwef = json.load(open(R + "V07_celula0D/resultados/phreeqc_derivados.json"))
def find(d, k):
    if isinstance(d, dict):
        for kk, v in d.items():
            if kk == k: return v
            r = find(v, k)
            if r is not None: return r
cw_ef = find(cwef, "c_w_ef")
print("c_w_ef V07", cw_ef)
esp = {"B_S3": S3, "A_S3_N500": S3, "A_S3_N1000": S3, "A_S3_N2000": S3, "B_S3g": dict(S3, c_g=cg2),
       "B_S3cwlo": dict(S3, c_w=0.94 * 0.00137465968673492), "B_S3cwhi": dict(S3, c_w=1.06 * S3["c_w"]),
       "B_S3cemin": dict(S3, c_e=b["min"]), "B_S3cemax": dict(S3, c_e=b["max"]), "B_S3A": cj["S3A"]["overrides"]}
for t, e in esp.items():
    P = json.load(open(S + t + ".json"))["params"]
    dif = {k: (P[k], v) for k, v in e.items() if abs(P[k] - v) > 1e-15 * max(1, abs(v))}
    print(t, "OK" if not dif else dif, "mesh", P["mesh_cells"], "dt_max", P["dt_max"], "phi_max_ratio", P["phi_max_ratio"])
for t in ("B_S2", "B_S3", "B_S3A"):
    z = np.load(S + t + ".npz"); i = int(np.argmin(abs(z["pvi"] - 0.35)))
    phi = z["phi"][i]; pm = 1.05 * 0.30
    g = np.clip((pm - phi) / (pm - 0.30), 0, 1)
    print(t, "g_rock min", g.min(), "frac celulas g<1", np.mean(g < 1))
