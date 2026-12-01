# Auditoria r2 do V03: recalculo independente a partir de resultados/sf/*.json (nao importa compara.py).
import json, glob, os, math
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SF = os.path.join(R, "sf")
u, phi0 = 1.0, 0.30
v = u / phi0
def load(i): return json.load(open(os.path.join(SF, i + ".json")))
def fitL(d, dx, dmin=1e-3):
    n = 0
    while n < len(d) and d[n] >= dmin: n += 1
    i = np.arange(1, n + 1)
    # minimos quadrados escritos a mao
    y = np.log(d[:n]); im = i.mean(); s = ((i - im) * (y - y.mean())).sum() / ((i - im) ** 2).sum()
    return -dx / s, n
def A_(r):
    p = r["params"]; P = {k: np.array(x) for k, x in r["perfis"].items()}
    N = p["mesh_cells"]; dx = p["domain_length"] / N; eps = p["eps_diss"]
    # c_eq a partir de C (z = C/q, q = 1 - A - P, chi = min(z, c_g)); nao uso o campo chi gravado
    q = 1 - P["A"]; chi = np.minimum(P["C"] / q, p["c_g"]); ceq = p["c_e"] * chi / p["c_g"]
    phimax = p["phi_max_ratio"] * phi0
    phi = phi0 + P["D"] - P["Sa"]
    g = np.clip((phimax - phi) / (phimax - phi0), 0, 1)
    Dak = phi * g * dx / (u * eps)
    law = np.cumprod(1 / (1 + Dak))
    dl = 1 - P["M"] / ceq; dn = 1 - P["M"] / (p["c_e"] * 0.10 / p["c_g"])
    Danom = dx / (v * eps)
    Lf, n = fitL(dl, dx)
    return dict(N=N, dx=dx, eps=eps, Danom=Danom, eloc=np.abs(dl - law).max(), elit=np.abs(dn - law).max(),
                enom=np.abs(dn - (1 + Danom) ** -np.arange(1, N + 1)).max(), Lf=Lf, n=n,
                rdxln=Lf / (dx / math.log1p(Danom)), Lerr=Lf / (v * eps) - 1, cf=Danom / math.log1p(Danom) - 1,
                gmin=g.min(), Dmax=P["D"].max(), dphi=np.abs(phi - phi0).max(), Cdev=np.abs(P["C"] - 0.1).max(),
                chk_phi=np.abs(phi - P["phi"]).max(), chk_g=np.abs(g - P["r_g_rock"]).max(),
                estac=np.abs(P["M"] - np.array(r["prev"]["M"])).max() / 0.01, cuts=r["n_cuts"],
                Lf_law=fitL(law, dx)[0], phimax_ratio=P["phi"].max() / phi0,
                ls=[x for x in r["length_scales"] if x["name"].startswith("dissol")][0]["length"], dl=dl)
def B_(r):
    p = r["params"]; P = {k: np.array(x) for k, x in r["perfis"].items()}
    N = p["mesh_cells"]; dx = p["domain_length"] / N; tau = p["tau_salt"]; cs = p["c_s"]; yin = 1.02 * cs
    Sl = 1 - P["A"]  # C = 0 -> s_hat = 0 -> S_l = q = 1 - A - P (P = 0)
    phi = phi0 + P["D"] - P["Sa"]
    om = P["Y"] / Sl; d = (om - cs) / (yin - cs)
    Dak = phi * Sl * dx / (u * tau); law = np.cumprod(1 / (1 + Dak))
    Lf, n = fitL(d, dx)
    Sm = Sl[:n].mean(); Dam = Dak[:n].mean()
    Danm = (1 - cs) * dx / (v * tau)
    return dict(N=N, dx=dx, tau=tau, cs=cs, eloc=np.abs(d - law).max(), Lf=Lf, n=n,
                enm=np.abs(d - (1 + Danm) ** -np.arange(1, N + 1)).max(),
                rtrue=Lf / (dx / np.log1p(Dak[:n]).mean()), rnom=Lf / (dx / math.log1p(Danm)),
                Lerr_der=Lf / (v * tau / Sm) - 1, cf_der=Dam / math.log1p(Dam) - 1, Dam=Dam,
                Lerr_mat=Lf / (v * tau / (1 - cs)) - 1, Amax=P["A"].max(), chkSl=np.abs(Sl - P["S_l"]).max(),
                inv=np.abs((P["Y"] + P["A"]) / Sl - yin).max(), salt=r.get("balancos", {}).get("salt_err_in"),
                estac=np.abs(P["Y"] - np.array(r["prev"]["Y"])).max(), cuts=r["n_cuts"], d=d,
                ls=[x for x in r["length_scales"] if x["name"].startswith("crist")][0]["length"], dphi=np.abs(phi - phi0).max())
out = {}
ids = sorted(os.path.basename(f)[:-5] for f in glob.glob(SF + "/*.json"))
print("rodadas:", len(ids), "cortes totais:", sum(load(i).get("n_cuts", 0) for i in ids))
# checagem de params
for i in ids:
    r = load(i)
    if i == "fechado": continue
    p = r["params"]; j = r["job"]
    assert p["dt_init"] == p["dt_max"] == r["dt"], i
    assert abs(r["n_steps"] * r["dt"] - j["t_end"]) < 1e-9, i
    if j["fam"] == "a":
        assert (p["c_inlet"], p["c_e"], p["alpha_diss"], p["sigma_ai"], p["phi_max_ratio"]) == (0.1, 0.016, 0.0, 0.0, 3.0), i
        assert r["patches"] == ["P1 initial={'C': 0.10}"], i
    else:
        assert (p["c_inlet"], p["lambda_salt"], p["sigma_ai"], p["alpha_diss"], p["c_e"]) == (0, 0, 0, 0, 0), i
        assert "inlet" in r["patches"][0]
print("params ok")
FA = {i: A_(load(i)) for i in ids if (i.startswith("a_Da") or i.startswith("x800_a"))}
FB = {i: B_(load(i)) for i in ids if (i.startswith("b_Da") or i.startswith("x800_b"))}
grid = lambda F, pre: {k: x for k, x in F.items() if k.startswith(pre)}
GA, GB = grid(FA, "a_Da"), grid(FB, "b_Da")
print("len a,b", len(GA), len(GB))
def mx(F, key):
    k = max(F, key=lambda k: F[k][key]); return F[k][key], k
for key in ("eloc", "elit", "enom", "gmin", "Dmax", "dphi", "Cdev", "estac", "chk_phi", "chk_g"):
    print("a", key, mx(GA, key), "min g" if key == "gmin" else "")
print("a gmin", min(x["gmin"] for x in GA.values()))
print("a |rdxln-1|", max((abs(x["rdxln"] - 1), k) for k, x in GA.items()))
print("a cuts", sum(x["cuts"] for x in GA.values()))
for key in ("eloc", "enm", "Amax", "chkSl", "inv", "salt", "estac", "dphi"):
    print("b", key, mx(GB, key))
print("b |rtrue-1|", max((abs(x["rtrue"] - 1), k) for k, x in GB.items()), "|rnom-1|", max((abs(x["rnom"] - 1), k) for k, x in GB.items()))
print("b cuts", sum(x["cuts"] for x in GB.values()))
# Delta_dt
for fam, F in (("a", GA), ("b", GB)):
    w = 0
    for k, x in F.items():
        if k.endswith("Cr0.25"):
            k1 = k.replace("Cr0.25", "Cr1"); w = max(w, np.abs(x["dl" if fam == "a" else "d"] - F[k1]["dl" if fam == "a" else "d"]).max())
    print(fam, "Delta_dt", w)
# erros N=50, ordens, forma fechada
for fam, F, key, cfk in (("a", FA, "Lerr", "cf"), ("b", FB, "Lerr_der", "cf_der")):
    for da in ("0.1", "1", "10"):
        es = [F[f"{fam}_Da{da}_N{n}_Cr0.5"] for n in (50, 100, 200, 400)] + [F[f"x800_{fam}_Da{da}_Cr0.5"]]
        e = [x[key] for x in es]; cf = [x[cfk] for x in es]
        o = [math.log2(e[i] / e[i + 1]) for i in range(4)]; ocf = [math.log2(cf[i] / cf[i + 1]) for i in range(4)]
        print(fam, da, "err", ["%.5g" % z for z in e], "ordens", ["%.4f" % z for z in o], "ordens cf", ["%.4f" % z for z in ocf],
              "dev cf", ["%.3g" % abs(e[i] / cf[i] - 1) for i in range(5)])
        if fam == "b":
            print("   b rtrue-1", ["%.3g" % (x["rtrue"] - 1) for x in es], "Lerr_mat N50 %.5g" % es[0]["Lerr_mat"], "Da real", ["%.4g" % x["Dam"] for x in es])
X8 = {k: x for k, x in list(FA.items()) + list(FB.items()) if k.startswith("x800")}
print("N800 eloc max", max(x["eloc"] for x in X8.values()), "cuts", sum(x["cuts"] for x in X8.values()))
# eps15
for g in ("g1e4", "g100", "g1", "gdef"):
    x = A_(load("a_eps15_" + g)); r = load("a_eps15_" + g)
    print("eps15", g, "gamma", r["params"]["gamma_diss"], "Lf %.4f" % x["Lf"], "Lf/(v eps) %.5f" % (x["Lf"] / (v * 15)), "eloc %.4g" % x["eloc"],
          "Lf_law %.4f" % x["Lf_law"], "phimax/phi0 %.6f" % x["phimax_ratio"], "Dmax %.3g" % x["Dmax"], "ls %.4g" % x["ls"],
          "Lf*g/ls %.4f" % (x["Lf"] * r["params"]["gamma_diss"] / x["ls"]), "eloc*g %.3g" % (x["eloc"] * r["params"]["gamma_diss"]), "cuts", x["cuts"],
          "expected Da/ln(1+Da) %.6f" % (x["Danom"] / math.log1p(x["Danom"])))
for s in ("S0", "S1"):
    x = B_(load(f"b_pad_{s}_N400_Cr0.5"))
    print("pad", s, "cs", x["cs"], "Lf %.5f" % x["Lf"], "Lf/(v tau/<Sl>)/(cf) -1 = %.4g" % ((x["Lf"] / (v * x["tau"] / (x["Lf"] and 1) ) )),
          "Lerr_der %.5g cf %.5g -> %.4g" % (x["Lerr_der"], x["cf_der"], (1 + x["Lerr_der"]) / (1 + x["cf_der"]) - 1),
          "ls %.5f" % x["ls"], "Lf/((v tau/(1-cs))) %.5f" % (x["Lf"] / (v * x["tau"] / (1 - x["cs"]))), "eloc %.4g" % x["eloc"],
          "ls vs Lf/(1+cf): %.5g" % (x["ls"] / (x["Lf"] / (1 + x["cf_der"])) - 1), "cuts", x["cuts"])
# reator fechado
f = load("fechado"); Y = np.array(f["Y"]); A = np.array(f["A"]); cs = f["c_s"]; tau = f["tau"]; dt = f["dt"]
T = Y[0]; Yeq = cs * (1 - T) / (1 - cs)
rat = (Y[1:] - Yeq) / (Y[:-1] - Yeq); th = 1 / (1 + (1 - cs) * dt / tau)
dev = Y - Yeq
print("fechado Yeq", Yeq, "razao max dev (primeiros 200)", np.abs(rat[:200] - th).max(), "todos", np.abs(rat - th).max(),
      "taxa ln(1+(1-cs)dt/tau)/dt", math.log1p((1 - cs) * dt / tau) / dt, "fit", -np.polyfit(np.array(f["t"][:200]), np.log(dev[:200]), 1)[0], "cuts", f["n_cuts"],
      "T conservado", np.abs(Y + A - T).max())
