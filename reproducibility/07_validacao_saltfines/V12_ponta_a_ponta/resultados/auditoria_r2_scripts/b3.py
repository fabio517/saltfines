import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - b3: patamar de S2 (longa), teto, faixa de V09, Pi, razao de velocidades, equivalencia de
# tempo, PVI para x_dry = 1, chegada do CO2. Reimplementado (nao importa compara.py).
import csv, json, math
import numpy as np

R = (RP.CCS_STR + "/07_validacao_saltfines")
SF = R + "/V12_ponta_a_ponta/resultados/saltfines"
PHI0, SWR = 0.30, 0.558


def load(tag):
    j = json.load(open(f"{SF}/{tag}.json"))
    z = np.load(f"{SF}/{tag}.npz")
    return j, {k: z[k] for k in z.files}


def fix(a, a0, L=100.0):
    a = np.array(a, dtype=float)
    a0 = np.array(a0, dtype=float)
    b = ~np.isfinite(a)
    a[b & (a0 >= L / 2)] = L
    a[~np.isfinite(a)] = 0.0
    return a


def st(z, i, k):
    g = {n: float(z[n][i][k]) for n in ("phi", "C", "Y", "A", "Sa", "psi_l", "f", "w_g", "chi", "S_l")}
    g["FC"] = g["f"] * (1 - g["w_g"]) + (1 - g["f"]) * g["chi"]
    return g


def idry(z, i):
    return int(np.argmax(z["S_l"][i] >= 0.30))


def kb_(z, i, v, p, dx):
    return max(idry(z, i) - 1 - math.ceil((5 * v * (p["tau_salt"] + p["tau_strand"]) + 3 * dx) / dx), 1)


# --- S2 longa
j, z = load("L_S2_N400")
p = j["params"]
x = z["x"]
dx = x[1] - x[0]
xs = fix([a["x_dry30"] for a in j["amostras"]], [a["x_dry0"] for a in j["amostras"]])
px = fix(z["p_xd30"], z["p_xd0"])
pt = z["p_t"]
xf = xs[-1]
win = (x >= 1) & (x <= xf - 1)
pl = float(np.median(z["Sa"][-1][win]))
sel = (px >= 1) & (px <= xf - 1 + 1e-12)
tlo, thi = pt[sel].min(), pt[sel].max()
vpl = np.polyfit(pt[sel], px[sel], 1)[0]
ii = [i for i, t in enumerate(z["t"]) if tlo - 1e-9 <= t <= thi + 1e-9]
T, F, Sl, ff = [], [], [], []
for i in ii:
    e = st(z, i, idry(z, i) + 4)
    T.append(e["phi"] * (e["Y"] + e["A"]) + e["Sa"])
    F.append(e["psi_l"] * (e["Y"] + e["A"]))
    Sl.append(e["S_l"]); ff.append(e["f"])
Tm, Fm = np.mean(T), np.mean(F)
Sp = Tm - Fm / vpl
teto = PHI0 * SWR * p["omega_0"] * (1 - p["c_g"])
tq = [float(r["S_s_max_PHREEQC"]) for r in csv.DictReader(open(R + "/V10_deposito_sal/resultados/phreeqc_teto.csv"))
      if r["co2"] == "comCO2" and abs(float(r["S_w_ef"]) - 0.558) < 1e-9][0]
print(f"S2 longa: x_dry {xf:.4f} n janela {win.sum()} patamar {pl:.7f} janela t [{tlo:.2f},{thi:.2f}] n_amostras {len(ii)}")
print(f"  v_pl {vpl:.7f} Sa_prev {Sp:.7f} law {pl/Sp:.5f} frac fluxo {Fm/(vpl*Tm)*100:.3f}% S_l,a {np.mean(Sl):.5f} "
      f"(/s_wr-1 {np.mean(Sl)/SWR-1:+.4f}) 1-f {1-np.mean(ff):.2e}")
print(f"  teto {teto:.7f} plat/teto-1 {pl/teto-1:+.5f}  teto PQ {tq:.7f} plat/PQ-1 {pl/tq-1:+.5f}")
cw, cg, om = p["c_w"], p["c_g"], p["omega_0"]
omr = om * (1 - cg)
Da = SWR * (1 - omr - cg) + cw * (1 - SWR)
Db = SWR * (1 - cg) + cw * (1 - SWR)
print(f"  v_a {cw/(PHI0*Da):.7f} v_b {cw/(PHI0*Db):.7f}")
an = json.load(open(R + "/V01_ancoras/resultados/ancoras.json"))["dados"]["pitzer_150atm"]
q9 = json.load(open(R + "/V09_frente_seca_residual/resultados/pq_resumo_base.json"))["dados"]
PiPQ = q9["n_int_medio_mol"] * an["Vm_mix_m0"] / (an["v_bCO2"] / SWR)
print(f"  Pi_sf {1/(PHI0*vpl):.3f} Pi_PQ {PiPQ:.3f} rel {1/(PHI0*vpl)/PiPQ-1:+.4f}")
# sensibilidade: regra do estado a frente
for dk in (2, 3, 4, 5, 6, 8):
    Ts = []; Fs = []
    for i in ii:
        e = st(z, i, idry(z, i) + dk)
        Ts.append(e["phi"] * (e["Y"] + e["A"]) + e["Sa"]); Fs.append(e["psi_l"] * (e["Y"] + e["A"]))
    print(f"   dk {dk}: Sa_prev {np.mean(Ts)-np.mean(Fs)/vpl:.6f} law {pl/(np.mean(Ts)-np.mean(Fs)/vpl):.4f}")

# --- razao de velocidades
sel2 = px >= 1.0
v2 = np.polyfit(pt[sel2], px[sel2], 1)[0]
t2lo = pt[sel2].min()
vc2 = []; D2 = []; dF2 = []
for i, t in enumerate(z["t"]):
    if t >= t2lo - 1e-9 and xs[i] >= 1:
        eb, ea = st(z, i, kb_(z, i, v2, p, dx)), st(z, i, idry(z, i) + 4)
        vc2.append((eb["FC"] - ea["FC"]) / (eb["phi"] * eb["C"] - ea["phi"] * ea["C"]))
        D2.append((eb["phi"] * eb["C"] - ea["phi"] * ea["C"]) / PHI0); dF2.append(eb["FC"] - ea["FC"])
print(f"S2: v_dry {v2:.6f} v_C {np.mean(vc2):.6f} D {np.mean(D2):.4f} dF {np.mean(dF2):.6f} n {len(vc2)}")
for tag1, rule in (("L_S1_N400_pvi0.5", "dk4"), ("L_S1_N400_pvi0.5", "primeiro"), ("B_S1", "primeiro"), ("B_S1", "dk4")):
    j1, z1 = load(tag1)
    p1 = j1["params"]
    dx1 = z1["x"][1] - z1["x"][0]
    xs1 = fix([a["x_dry30"] for a in j1["amostras"]], [a["x_dry0"] for a in j1["amostras"]])
    t1 = z1["t"]
    s = (t1 >= 3 - 1e-9) & (t1 <= 10.5 + 1e-9)
    v1 = np.polyfit(t1[s], xs1[s], 1)[0]
    vc1 = []; D1 = []
    for i in np.nonzero(s)[0]:
        i0 = idry(z1, i)
        ka = i0 + 4 if rule == "dk4" else i0 + int(np.argmax(z1["S_l"][i][i0:] > 0.6))
        eb, ea = st(z1, i, kb_(z1, i, v1, p1, dx1)), st(z1, i, ka)
        vc1.append((eb["FC"] - ea["FC"]) / (eb["phi"] * eb["C"] - ea["phi"] * ea["C"]))
        D1.append((eb["phi"] * eb["C"] - ea["phi"] * ea["C"]) / PHI0)
    meas = v2 / v1
    pred = np.mean(vc2) / np.mean(vc1)
    lit = (p["c_w"] / np.mean(D2)) / (p1["c_w"] / np.mean(D1))
    print(f"S1 {tag1} {rule}: v1 {v1:.5f} vC1 {np.mean(vc1):.5f} D1 {np.mean(D1):.4f} meas {meas:.6f} pred {pred:.6f} "
          f"dev {meas/pred-1:+.4f} lit {lit:.6f} dev_lit {meas/lit-1:+.4f}")
    if tag1 == "L_S1_N400_pvi0.5" and rule == "dk4":
        x2s, t2s = px, pt
        x1s = fix(z1["p_xd30"], z1["p_xd0"]); t1s = z1["p_t"]
        for nm, r in (("pred", pred), ("lit", lit)):
            m = (x2s <= 3.0) & (r * t2s <= t1s[-1])
            d = x2s[m] - np.interp(r * t2s[m], t1s, x1s)
            print(f"   equivalencia {nm}: max |dx| {np.abs(d).max():.4f} ({np.abs(d).max()/0.25:.2f} celula), n {m.sum()}")

# --- PVI para x_dry = 1 e chegada do CO2


def pvi_x(tag, alvo=1.0):
    j, z = load(tag)
    xx = fix(z["p_xd30"], z["p_xd0"])
    t = z["p_t"]
    k = np.nonzero(xx >= alvo)[0]
    if k.size == 0:
        return float("nan")
    k = k[0]
    return (t[k - 1] + (alvo - xx[k - 1]) * (t[k] - t[k - 1]) / (xx[k] - xx[k - 1])) / 30.0


def bt(tag, thr=1e-6):
    j, z = load(tag)
    k = np.nonzero(z["p_FCL"] > thr)[0]
    return (z["p_t"][k[0]] - 0.5 * z["p_dt"][k[0]]) / 30.0 if k.size else float("nan")


for tag in ("B_S0", "B_S1", "L_S0_N400", "L_S1_N400_pvi0.5", "L_cw02_N400", "L_cw005_N400", "L_S2_N400"):
    print(f"PVI x_dry=1 {tag}: {pvi_x(tag):.5f}")
print("razao S2/S1 (400):", pvi_x("L_S2_N400") / pvi_x("L_S1_N400_pvi0.5"), " S2/S0:", pvi_x("L_S2_N400") / pvi_x("L_S0_N400"))
for tag in ("B_S0", "B_S1", "B_S1g", "B_S2", "B_so_cg1", "B_so_cg2", "B_so_cs", "B_so_cw", "B_so_ce", "L_S0_N400",
            "L_S2g_N400", "L_S2cwlo_N400", "L_S2cwhi_N400"):
    print(f"chegada {tag}: {bt(tag):.5f} (>0.5: {bt(tag, 0.5):.5f})")
