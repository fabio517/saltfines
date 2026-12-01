import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r3 de V12: recalculo independente (nao importa compara.py nem scripts anteriores).
import json, numpy as np, os
S = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/saltfines/")
RW, RSK, L = 0.1, 10.0, 100.0
def load(t):
    return json.load(open(S+t+".json")), np.load(S+t+".npz")
def offline(z, i, sem_sal=False, P=None):
    x = z["x"]; n = len(x); dx = L/n
    xl = x - dx/2; xr = x + dx/2
    s = (RSK-RW)/L
    w = np.log((RW+s*xr)/(RW+s*xl))
    inv = 1.0/z["kappa"][i]
    if sem_sal:
        Sa, Sf = z["Sa"][i], z["Sf"][i]
        inv = inv*(1+P["beta_f"]*Sf)/(1+P["beta_a"]*Sa+P["beta_f"]*Sf)
    return float(np.sum((inv-1)*w)), float(L/np.sum(inv*dx))
def amostra(d, pvi):
    for a in d["amostras"]:
        if abs(a["pvi"]-pvi) < 1e-9: return a
def idx(z, pvi): return int(np.argmin(abs(z["pvi"]-pvi)))
R = {}
tags800 = ["B_S0","B_S1","B_S1g","B_S2","B_S2g","B_S2cwlo","B_S2cwhi","B_S3","B_S3A","B_S3g","B_S3cwlo","B_S3cwhi","B_S3cemin","B_S3cemax",
           "B_so_cs","B_so_cg1","B_so_cg2","B_so_cw","B_so_ce","B_so_ceA"]
print("== 800 celulas, PVI 0.35: json vs offline")
for t in tags800:
    d, z = load(t); a = amostra(d, 0.35); i = idx(z, 0.35)
    sk, kg = offline(z, i); ss, _ = offline(z, i, True, d["params"])
    dx = L/len(z["x"]); intD = float(np.sum(z["D"][i])*dx); intSf = float(np.sum(z["Sf"][i])*dx)
    R[t] = dict(skin_k=a["skin_k"], skin_ap=a["skin_ap"], k_glob=a["k_glob"], kmin=float(z["kappa"][i].min()),
                xd=a["x_dry30"], intD=intD, intSf=intSf, sal=sk-ss)
    print(f"{t:10s} skin_k {a['skin_k']:.5f} off {sk:.5f} | k_glob {a['k_glob']:.6f} off {kg:.6f} | skin_ap {a['skin_ap']:.4f} kmin {z['kappa'][i].min():.4f} "
          f"x_dry {a['x_dry30']:.5f} intD {intD:.5g} intSf {intSf:.4g} sal {sk-ss:.3g}")
ln = np.log
def lnr(a, b, q="skin_k"): return ln(R[a][q]/R[b][q])
print("\n== S3 vs S2, S3A")
for q in ("skin_k","skin_ap","k_glob"):
    print(q, "ln(S3/S2)", round(lnr("B_S3","B_S2",q),4), "ln(so_ce/S0)", round(lnr("B_so_ce","B_S0",q),4),
          "ln(S3/S3A)", round(lnr("B_S3","B_S3A",q),4), "S3/S3A-1", round(R["B_S3"][q]/R["B_S3A"][q]-1,4))
print("intD S3/S3A", R["B_S3"]["intD"]/R["B_S3A"]["intD"], "1/g", 1/0.042, "dev", R["B_S3"]["intD"]/R["B_S3A"]["intD"]*0.042-1)
print("\n== atribuicao 800")
for tot, ks in (("B_S2", ["B_so_cs","B_so_cg1","B_so_cw"]), ("B_S3", ["B_so_cs","B_so_cg1","B_so_cw","B_so_ce"]),
                ("B_S3A", ["B_so_cs","B_so_cg1","B_so_cw","B_so_ceA"])):
    for q in ("skin_k","skin_ap","k_glob"):
        T = lnr(tot,"B_S0",q); parts = [lnr(k,"B_S0",q) for k in ks]
        print(tot, q, "total", round(T,4), "parcelas", [round(p,4) for p in parts], "inter", round(T-sum(parts),4))
print("\n== banda (soma |dln| cg + max cw + max ce)")
for c, g, cws, ces in (("B_S2","B_S2g",["B_S2cwlo","B_S2cwhi"],[]), ("B_S3","B_S3g",["B_S3cwlo","B_S3cwhi"],["B_S3cemin","B_S3cemax"])):
    for q in ("skin_k","k_glob","skin_ap"):
        pg = abs(lnr(g,c,q)); pw = max(abs(lnr(k,c,q)) for k in cws); pe = max([abs(lnr(k,c,q)) for k in ces], default=0)
        h = pg+pw+pe; vals = [R[k][q] for k in [c,g]+cws+ces]
        dS0 = abs(lnr("B_S0",c,q))
        print(c, q, "meia", round(h,6), "cg", round(pg,6), "cw", round(pw,6), "ce", round(pe,6), "faixa", round(min(vals),5), round(max(vals),5),
              "|ln S0/c|", round(dS0,4), "vezes", round(dS0/h,1), "frac ce", round(pe/h,3) if h else 0)
        R[(c,q)] = h
for q in ("skin_k","k_glob","skin_ap"):
    print(q, "banda S3/S2", round(R[("B_S3",q)]/R[("B_S2",q)],3), "|ln S3/S2|/banda S2", round(abs(lnr("B_S3","B_S2",q))/R[("B_S2",q)],1))
print("\n== estado em x~5, PVI 0.35")
for t in ("B_S2","B_S3","B_S3A"):
    d, z = load(t); i = idx(z, 0.35); j = int(np.argmin(abs(z["x"]-5)))
    print(t, "x", z["x"][j], "D", z["D"][i][j], "Sf", z["Sf"][i][j], "Sa", z["Sa"][i][j], "phi", z["phi"][i][j], "kappa", z["kappa"][i][j],
          "phi max dominio", z["phi"][i].max(), "D max", z["D"][i].max())
print("\n== chegada CO2 (primeiro passo com fluxo > 1e-6, t_n - dt/2)/30")
for t in ("B_S2","B_S3","B_S3A","B_S3g","B_S3cwlo","B_S3cwhi","B_S3cemin","B_S3cemax","B_S0","B_S1g"):
    d, z = load(t); k = int(np.nonzero(z["p_FCL"] > 1e-6)[0][0])
    print(t, round((z["p_t"][k]-z["p_dt"][k]/2)/30, 5))
print("\n== serie de malha S3 (PVI 0.30) e S0, S1")
def rich(v):
    a, b, c = v; p = np.log2((a-b)/(b-c)) if (a-b)*(b-c) > 0 else float("nan")
    return p, (c + (c-b)/(2**p-1)) if p == p else float("nan")
for c in ("S3","S0","S1"):
    sk=[]; ss=[]; kg=[]; xs=[]
    for N in (500,1000,2000):
        d, z = load(f"A_{c}_N{N}"); i = idx(z, 0.30); a = amostra(d, 0.30)
        s1, k1 = offline(z, i); s2, _ = offline(z, i, True, d["params"])
        sk.append(a["skin_k"]); ss.append(s2); kg.append(a["k_glob"])
        xs.append((a["x_dry30"], a["x_dry0"], float(z["Sa"][i][0]), s1 - a["skin_k"]))
    print(c, "skin_k", [round(v,4) for v in sk], "ordem/limite", rich(sk), "sem sal", [round(v,4) for v in ss], rich(ss),
          "k_glob", [round(v,5) for v in kg], "x_dry30/x_dry0/Sa1/offerr", xs)
    R["m_"+c] = sk
print("razao S3/S0", [round(a/b,4) for a,b in zip(R["m_S3"],R["m_S0"])], "S1/S0", [round(a/b,4) for a,b in zip(R["m_S1"],R["m_S0"])])
print("\n== atribuicao 1000/2000 PVI 0.30 (S3)")
for N in (1000,2000):
    def v(c, q):
        d, z = load(f"A_{c}_N{N}"); return amostra(d, 0.30)[q]
    for q in ("skin_k","skin_ap","k_glob"):
        T = ln(v("S3",q)/v("S0",q)); parts = [ln(v(c,q)/v("S0",q)) for c in ("so_cs","so_cg1","so_cw","so_ce")]
        print(N, q, round(T,4), [round(p,4) for p in parts], "inter", round(T-sum(parts),4))
print("\n== balancos e cortes")
mx_s = mx_f = 0; cuts = {}; acima = []
for f in sorted(os.listdir(S)):
    if not f.endswith(".json"): continue
    d = json.load(open(S+f)); t = d["tag"]
    ms = max(abs(a["salt_err"]) for a in d["amostras"]); mf = max(abs(a["fines_err"]) for a in d["amostras"])
    if ms > 1e-12 or mf > 1e-12: acima.append((t, ms, mf))
    mx_s = max(mx_s, ms); mx_f = max(mx_f, mf)
    if d["n_cuts"]: cuts[t] = d["n_cuts"]
    if "S3" in t: print(t, "salt", f"{ms:.2e}", "fines", f"{mf:.2e}", "cuts", d["n_cuts"], "steps", d["n_steps"], len(np.load(S+t+".npz")["p_t"]))
print("n rodadas", len([f for f in os.listdir(S) if f.endswith(".json")]), "max salt", mx_s, "max fines", mx_f, "acima", acima)
print("cortes", sum(cuts.values()), cuts)
