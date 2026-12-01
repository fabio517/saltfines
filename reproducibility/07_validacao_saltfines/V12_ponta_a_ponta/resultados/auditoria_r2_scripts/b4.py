import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - b4: elasticidades, Richardson, interacao, bandas (PVI 0,35 e longas), declarado x calibrado,
# ordem de malha, refino de teto e de malha das longas. Reimplementado.
import json, math
import numpy as np

SF = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines")


def J(tag):
    return json.load(open(f"{SF}/{tag}.json"))


def obs(tag, pvi):
    for a in J(tag)["amostras"]:
        if abs(a["pvi"] - pvi) < 1e-9:
            return a
    raise KeyError((tag, pvi))


S0p = J("B_S0")["params"]
const = {"so_cs": "omega_0", "so_cg1": "c_g", "so_cg2": "c_g", "so_cw": "c_w", "so_ce": "c_e"}
E = {}
for N, pre, pvi in ((800, "B_{}", 0.35), (1000, "A_{}_N1000", 0.30), (2000, "A_{}_N2000", 0.30)):
    b = obs(pre.format("S0"), pvi)
    for so, cn in const.items():
        a = obs(pre.format(so), pvi)
        dl = math.log(J(pre.format(so))["params"][cn] / S0p[cn])
        E[(so, N)] = {q: math.log(a[q] / b[q]) / dl for q in ("skin_k", "skin_ap", "k_glob")}
for so in const:
    e1, e2 = E[(so, 1000)]["skin_k"], E[(so, 2000)]["skin_k"]
    ext = {p: e2 + (e2 - e1) / (2 ** p - 1) for p in (0.37, 0.45, 0.56)}
    print(f"{so}: E800 {E[(so,800)]['skin_k']:.5f} E1000 {e1:.5f} E2000 {e2:.5f} rel {e2/e1-1:+.4%} "
          f"ext {ext[0.37]:.5f}/{ext[0.45]:.5f}/{ext[0.56]:.5f} E2000/ext(0.45)-1 {e2/ext[0.45]-1:+.3f}"
          f" | skin_ap rel {E[(so,2000)]['skin_ap']/E[(so,1000)]['skin_ap']-1:+.4f} k_glob rel {E[(so,2000)]['k_glob']/E[(so,1000)]['k_glob']-1:+.4f}")

# interacao
L = lambda t, q="skin_k": math.log(obs(t, 0.35)[q] / obs("B_S0", 0.35)[q])  # noqa: E731
for q in ("skin_k", "skin_ap", "k_glob"):
    tot = L("B_S2", q)
    parts = [L("B_so_cs", q), L("B_so_cg1", q), L("B_so_cw", q)]
    print(f"interacao {q}: total {tot:.5f} partes {[round(v,5) for v in parts]} inter {tot-sum(parts):.5f}")

# banda PVI 0.35
for q in ("skin_k", "k_glob", "skin_ap"):
    s2 = obs("B_S2", 0.35)[q]
    g = abs(math.log(obs("B_S2g", 0.35)[q] / s2))
    w = max(abs(math.log(obs("B_S2cwlo", 0.35)[q] / s2)), abs(math.log(obs("B_S2cwhi", 0.35)[q] / s2)))
    vals = [obs(t, 0.35)[q] for t in ("B_S2", "B_S2g", "B_S2cwlo", "B_S2cwhi")]
    d = math.log(obs("B_S0", 0.35)[q] / s2)
    print(f"banda 0.35 {q}: [{min(vals):.5g},{max(vals):.5g}] S2 {s2:.5g} meia {g+w:.6f} ln(S0/S2) {d:.5f} vezes {abs(d)/(g+w):.1f}")

# banda longa
for pvi in (0.5, 1.0, 2.0, 5.0, 10.0):
    for q in ("skin_k", "k_glob"):
        s2 = obs("L_S2_N400", pvi)[q]
        g = abs(math.log(obs("L_S2g_N400", pvi)[q] / s2))
        wl = abs(math.log(obs("L_S2cwlo_N400", pvi)[q] / s2))
        wh = abs(math.log(obs("L_S2cwhi_N400", pvi)[q] / s2))
        vals = [obs(t, pvi)[q] for t in ("L_S2_N400", "L_S2g_N400", "L_S2cwlo_N400", "L_S2cwhi_N400")]
        d = math.log(obs("L_S0_N400", pvi)[q] / s2)
        print(f"banda longa PVI {pvi} {q}: S2 {s2:.5g} [{min(vals):.5g},{max(vals):.5g}] |dln| g {g:.4f} cwlo {wl:.4f} "
              f"cwhi {wh:.4f} meia {g+max(wl,wh):.5f} ln(S0/S2) {d:.4f} vezes {abs(d)/(g+max(wl,wh)):.1f} "
              f"x_dry S2 {obs('L_S2_N400', pvi)['x_dry30']}")

# ordem de malha
for c in ("S0", "S1", "S1g"):
    s = [obs(f"A_{c}_N{N}", 0.30)["skin_k"] for N in (500, 1000, 2000)]
    d1, d2 = s[0] - s[1], s[1] - s[2]
    p = math.log(d1 / d2) / math.log(2)
    print(f"ordem {c}: {s} p {p:.4f} Rich {s[2]-d2/(2**p-1):.3f}")

# refinos das longas
for q in ("x_dry30", "skin_k"):
    a, b = obs("L_S2_N400", 10.0)[q], obs("L_S2_N400_teto0.05", 10.0)[q]
    print(f"teto 0.05/0.1 {q}: {b/a-1:+.4e}")
    a, b = obs("L_cw02_N400", 10.0)[q], obs("L_cw02_N800", 10.0)[q]
    print(f"cw02 800/400 {q}: {b/a-1:+.4e}")
print("skin_k PVI10:", {t: obs(t, 10.0)["skin_k"] for t in ("L_S0_N400", "L_cw02_N400", "L_cw005_N400", "L_S2_N400")})
