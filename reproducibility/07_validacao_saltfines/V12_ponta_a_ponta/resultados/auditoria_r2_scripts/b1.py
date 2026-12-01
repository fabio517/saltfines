import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - b1: pre-condicoes, balancos, cortes, tetos de dt e parametros das rodadas novas.
# Independente de compara.py (nao importa nada de V12).
import csv, glob, json, os
import numpy as np

R = (RP.CCS_STR + "/07_validacao_saltfines")
SF = R + "/V12_ponta_a_ponta/resultados/saltfines"
V3 = RP.V3_DIR_STR


def J(tag):
    return json.load(open(f"{SF}/{tag}.json"))


def Z(tag):
    z = np.load(f"{SF}/{tag}.npz")
    return {k: z[k] for k in z.files}


# 1. historico v3
h = list(csv.DictReader(open(V3 + "/v3_historico.csv")))
j = J("B_S0")
mx = {}
n = 0
for a in j["amostras"]:
    for r in h:
        if abs(float(r["pvi"]) - a["pvi"]) < 1e-9:
            n += 1
            for k in ("skin_k", "skin_ap", "k_glob", "J", "water_err"):
                mx[k] = max(mx.get(k, 0.0), abs(a[k] - float(r[k])))
print("v3 historico: amostras pareadas", n, "max dif", mx)

# 2. serie de malha
for N in (500, 1000, 2000):
    ref = json.load(open(f"{R}/00_mapas/existentes/v3_confere_conv_study_N{N}.json"))["serie"]
    a = J(f"A_S0_N{N}")["amostras"]
    d = 0.0
    m = 0
    for s in ref:
        for l in a:
            if abs(l["pvi"] - s["pvi"]) < 1e-9:
                m += 1
                d = max(d, abs(l["skin_k"] - s["skin_k"]), abs(l["k_glob"] - s["k_glob"]))
    print(f"serie malha N{N}: pares {m} max dif {d}")

# 3. V10
V10 = R + "/V10_deposito_sal/resultados/saltfines"
pares = [("B_S0", "b_S0_N800"), ("B_S1", "b_S1_N800"), ("B_S1g", "b_S1g_N800")]
for c in ("S0", "S1", "S1g"):
    for N in (500, 1000, 2000):
        pares.append((f"A_{c}_N{N}", f"a_{c}_N{N}"))
dm = 0.0
for a, b in pares:
    za, zb = Z(a), np.load(f"{V10}/{b}.npz")
    for i, p in enumerate(zb["pvi"]):
        k = np.nonzero(np.abs(za["pvi"] - p) < 1e-9)[0]
        if k.size == 0:
            continue
        for f in ("Sa", "S_l", "Y", "A", "phi"):
            dm = max(dm, float(np.max(np.abs(za[f][k[0]] - zb[f][i]))))
print("V10: pares", len(pares), "max dif", dm)

# 4. balancos, cortes, passos
tags = sorted(os.path.basename(f)[:-5] for f in glob.glob(SF + "/*.json"))
print("rodadas", len(tags))
se = []
fe = []
cuts = []
for t in tags:
    j = J(t)
    s = max(abs(a["salt_err"]) for a in j["amostras"])
    f = max(abs(a["fines_err"]) for a in j["amostras"])
    se.append((s, t))
    fe.append((f, t))
    if j["n_cuts"]:
        cuts.append((t, j["n_cuts"]))
    z = Z(t)
    # cortes por passo e passos gravados
    assert len(z["p_t"]) == j["n_steps"], (t, len(z["p_t"]), j["n_steps"])
se.sort(reverse=True)
fe.sort(reverse=True)
print("salt_err > 1e-12:", [(t, f"{s:.3e}") for s, t in se if s > 1e-12])
print("fines_err > 1e-12:", [(t, f"{s:.3e}") for s, t in fe if s > 1e-12])
print("cortes:", cuts, "total", sum(c for _, c in cuts))
for t in ("L_S2g_N400", "L_S2cwlo_N400", "L_S2cwhi_N400"):
    j = J(t)
    print(t, "salt_err max", f"{max(abs(a['salt_err']) for a in j['amostras']):.2e}",
          "fines_err max", f"{max(abs(a['fines_err']) for a in j['amostras']):.2e}")

# 5. tetos de dt e t final nas longas
for t in [x for x in tags if x.startswith("L_")]:
    j, z = J(t), Z(t)
    ps = 1.0 / 30.0
    tt, dt = z["p_t"], z["p_dt"]
    tm = tt - dt
    a = dt[tm * ps < 0.5 - 1e-9].max()
    b = dt[tm * ps >= 0.5 - 1e-9].max() if np.any(tm * ps >= 0.5 - 1e-9) else float("nan")
    print(f"{t}: t_fim {tt[-1]:.6f} dt_max(PVI<0.5) {a:.6g} dt_max(depois) {b:.6g} teto_L {j['teto_L']} "
          f"dt_max_Params {j['params']['dt_max']} N {j['params']['mesh_cells']}")

# 6. parametros das rodadas novas contra S2
p2 = J("L_S2_N400")["params"]
cwef = json.load(open(R + "/V07_celula0D/resultados/phreeqc_derivados.json"))["dados"]["c_w_ef"]["valor"]
cs = json.load(open(R + "/V01_ancoras/resultados/conjuntos.json"))
for t in ("L_S2g_N400", "L_S2cwlo_N400", "L_S2cwhi_N400"):
    p = J(t)["params"]
    dif = {k: (p2[k], p[k]) for k in p if p[k] != p2[k]}
    print(t, dif)
print("0.94 c_w,ef =", 0.94 * cwef, " 1.06 c_w,aq =", 1.06 * p2["c_w"])
