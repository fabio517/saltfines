import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - b5: skin_k a x_dry igual por familia, decomposicao (parcela de sal x restante) e decomposicoes
# alternativas (sal sem o fator 1/KC; restante separado em finos e Kozeny-Carman). Reimplementado a partir do modelo:
# 1/kappa = R/KC, R = 1 + beta_a Sa + beta_f Sf, KC = (phi/phi0)^n ((1-phi0)/(1-phi))^2, skin_k = sum (1/kappa - 1) W_i,
# W_i = ln((r_w + s x_{i+1/2})/(r_w + s x_{i-1/2})), s = (r_skin - r_w)/L.
import json
import numpy as np

SF = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines")


def load(tag):
    j = json.load(open(f"{SF}/{tag}.json"))
    z = np.load(f"{SF}/{tag}.npz")
    return j, {k: z[k] for k in z.files}


def parts(p, x, dx, Sa, Sf, phi, kappa):
    s = (p["r_skin"] - p["r_w"]) / p["domain_length"]
    W = np.log((p["r_w"] + s * (x + dx / 2)) / (p["r_w"] + s * (x - dx / 2)))
    p0, n = p["porosidade"], p["n_kc"]
    KC = (phi / p0) ** n * ((1 - p0) / (1 - phi)) ** 2
    Rr = 1 + p["beta_a"] * Sa + p["beta_f"] * Sf
    sk_pkg = float(np.sum((1 / kappa - 1) * W))
    sk = float(np.sum((Rr / KC - 1) * W))
    sal = float(np.sum(p["beta_a"] * Sa / KC * W))          # definicao do LEIAME (retira beta_a Sa de R)
    sal_nokc = float(np.sum(p["beta_a"] * Sa * W))          # alternativa: sem o fator 1/KC
    fin = float(np.sum(p["beta_f"] * Sf / KC * W))
    kc = float(np.sum((1 / KC - 1) * W))
    return dict(sk_pkg=sk_pkg, sk=sk, sal=sal, sal_nokc=sal_nokc, fin=fin, kc=kc, resto=sk - sal)


def series(tag):
    j, z = load(tag)
    p = j["params"]
    x = z["x"]
    dx = x[1] - x[0]
    xs = []
    for a in j["amostras"]:
        v = a["x_dry30"]
        xs.append(v if (v is not None and np.isfinite(v)) else (100.0 if a["x_dry0"] >= 50 else 0.0))
    rows = []
    for i in range(len(xs)):
        d = parts(p, x, dx, z["Sa"][i], z["Sf"][i], z["phi"][i], z["kappa"][i])
        d["skin_json"] = j["amostras"][i]["skin_k"]
        d["intSa"] = float(z["Sa"][i].sum() * dx); d["intSf"] = float(z["Sf"][i].sum() * dx); d["intD"] = float(z["D"][i].sum() * dx)
        d["pvi"] = float(z["pvi"][i])
        rows.append(d)
    return np.array(xs), rows


def at(xs, rows, alvo, key):
    k = np.nonzero(xs >= alvo)[0]
    if k.size == 0 or k[0] == 0:
        return float("nan")
    k = k[0]
    w = (alvo - xs[k - 1]) / (xs[k] - xs[k - 1])
    return rows[k - 1][key] + w * (rows[k][key] - rows[k - 1][key])


S = {t: series(t) for t in ("L_S0_N400", "L_cw02_N400", "L_cw005_N400", "L_S1_N400_pvi0.5", "L_S2_N400", "L_cw02_N800")}
for t, (xs, rows) in S.items():
    e = max(abs(r["sk"] / r["skin_json"] - 1) for r in rows if r["skin_json"] > 1)
    e2 = max(abs(r["sk_pkg"] / r["skin_json"] - 1) for r in rows if r["skin_json"] > 1)
    print(f"{t}: skin offline vs pacote max rel {e:.2e} (com kappa do pacote {e2:.2e}); passo de x_dry entre amostras "
          f"ate x_dry 3: max {np.max(np.diff(xs[xs <= 3.2])):.3f}")
fam = ("L_S0_N400", "L_cw02_N400", "L_cw005_N400")
for alvo in (0.5, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0):
    v = [at(*S[t], alvo, "sk") for t in fam]
    s1, s2 = at(*S["L_S1_N400_pvi0.5"], alvo, "sk"), at(*S["L_S2_N400"], alvo, "sk")
    print(f"x_dry {alvo}: so-c_w {[round(a,2) for a in v]} disp {max(v)/min(v)-1:+.4f} | S1 {s1:.2f} S2 {s2:.2f} S2/S1-1 {s2/s1-1:+.4f}")
for alvo in (1.0, 2.0):
    print(f"--- x_dry {alvo}")
    for t in fam + ("L_S1_N400_pvi0.5", "L_S2_N400"):
        g = {k: at(*S[t], alvo, k) for k in ("pvi", "sk", "sal", "resto", "sal_nokc", "fin", "kc", "intSa", "intSf", "intD")}
        print(f"  {t:18s} PVI {g['pvi']:.4f} skin {g['sk']:.2f} sal {g['sal']:.2f} resto {g['resto']:.2f} | sal sem 1/KC "
              f"{g['sal_nokc']:.2f} finos {g['fin']:.2f} KC {g['kc']:.2f} | intSa {g['intSa']:.5f} intSf {g['intSf']:.4f} intD {g['intD']:.4f}")
for alvo in (0.5, 1.0, 1.5, 2.0):
    a, b = at(*S["L_cw02_N400"], alvo, "sk"), at(*S["L_cw02_N800"], alvo, "sk")
    print(f"cw02 800/400 x_dry {alvo}: {b/a-1:+.4f}")
