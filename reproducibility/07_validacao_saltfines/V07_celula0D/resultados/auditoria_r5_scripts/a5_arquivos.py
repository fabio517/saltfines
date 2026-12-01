import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r5: rechecagem dos arquivos gravados (sem importar compara/metricas/analisa_*). Uso: python a5_arquivos.py
import json, glob, gzip, os, numpy as np
V07 = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
V12 = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados")
os.chdir(V07)
base = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob("series/*.json")}
lv = {L: {json.load(open(f))["id"]: json.load(open(f)) for f in glob.glob(f"solver_tight/{L}/*.newton.json")}
      for L in ["L9", "L10", "L11", "L12", "L12b", "L13"]}
for L, d in lv.items():
    print(L, len(d), {(x["tol_efetiva_snes"]["rtol"], x["tol_efetiva_snes"]["atol"]) for x in d.values()})
print("L9 == armazenado:", all(d["salt_err_modelo"] == base[k]["balance_errors_modelo_global"]["salt_err"]
                               and d["n_steps"] == base[k]["n_steps"] for k, d in lv["L9"].items()))
mer = {**lv["L12b"], **lv["L12"]}
mx = max(mer.values(), key=lambda d: d["salt_err_modelo"])
print("108 tight max", mx["id"], mx["nivel"], mx["salt_err_modelo"], "| L12b max", max(d["salt_err_modelo"] for d in lv["L12b"].values()))
print("padrao max", max(base[k]["balance_errors_modelo_global"]["salt_err"] for k in mer))
print("identidade max", max(d["ident_max_abs_diff"] for L in lv for d in lv[L].values()))
same = [k for k, d in mer.items() if d["n_steps"] == base[k]["n_steps"] and d["n_cuts"] == base[k]["n_cuts"]]
print("mesma sequencia", len(same), "cortes", sum(base[k]["n_cuts"] for k in mer), "->", sum(d["n_cuts"] for d in mer.values()),
      "passos", sum(base[k]["n_steps"] for k in mer), "->", sum(d["n_steps"] for d in mer.values()))
hdr = gzip.open(glob.glob("series/*.csv.gz")[0], "rt").readline().lstrip("# ").strip().split(",")
w = {}
for k in same:
    A = np.loadtxt(f"series/{k}.csv.gz", delimiter=",", skiprows=1)
    B = np.loadtxt(f"solver_tight/{mer[k]['nivel']}/{k}.csv.gz", delimiter=",", skiprows=1)
    for j, h in enumerate(hdr):
        s = np.abs(A[:, j]).max()
        if s and A.shape == B.shape:
            w[h] = max(w.get(h, 0), np.abs(A[:, j] - B[:, j]).max() / s)
print("series alinhadas, desvio max/escala:", {h: f"{v:.1e}" for h, v in w.items()})
its = lambda D, ks: sum(D[k]["its"] for k in ks) / sum(D[k]["solves"] for k in ks)
print("its/solve 14 sel", its(lv["L9"], lv["L9"]), its(lv["L12"], lv["L9"]), "| 108", its(mer, mer))
os.chdir(V12)
for f in sorted(glob.glob("solver_tight/L12b/*.json")):
    if f.endswith("newton.json"):
        continue
    a = json.load(open(f))["amostras"]; t = os.path.basename(f)[:-5]
    b = json.load(open(f"saltfines/{t}.json"))["amostras"]
    print("V12", t, "salt %.2e fines %.2e" % (max(abs(x["salt_err"]) for x in b), max(abs(x["fines_err"]) for x in b)), "->",
          "%.2e %.2e" % (max(abs(x["salt_err"]) for x in a), max(abs(x["fines_err"]) for x in a)),
          "dskin %.1e dkglob %.1e" % (max(abs(x["skin_k"] / y["skin_k"] - 1) for x, y in zip(a, b) if y["skin_k"]),
                                      max(abs(x["k_glob"] / y["k_glob"] - 1) for x, y in zip(a, b))))
