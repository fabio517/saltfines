# Auditoria r2 V07: checagens adicionais (inicio por conjunto, cortes pos-secagem com dt_pos, sal antes da secagem)
import json, os, gzip
import numpy as np
AQUI = os.path.dirname(os.path.abspath(__file__)); SER = os.path.join(AQUI, "..", "series")
runs = json.load(open(os.path.join(AQUI, "a2_runs.json")))
R = {k: r for k, r in runs.items() if "__20" not in k}
out = []
def P(*a):
    s = " ".join(str(x) for x in a); out.append(s); print(s)
for conj in ("S0", "S1", "S1co2"):
    v = [(r["rat5_1e12"], k) for k, r in R.items() if r["conj"] == conj]
    P(conj, "razao do inicio max", max(v), " n>1:", sum(x > 1 for x, _ in v), "de", len(v))
# f* alinhado com a grade: f_V(n) = n/1000 * 2^-niv antes do inicio
for k, r in sorted(R.items()):
    fs = r["fstar"]; nstep = fs * 1000 * 2 ** r["niv"]
    r["alinhado"] = abs(nstep - round(nstep)) < 1e-9
al = [(r["rat5_1e12"], k) for k, r in R.items() if r["alinhado"]]
na = [(r["rat5_1e12"], k) for k, r in R.items() if not r["alinhado"]]
P("f* sobre a grade de passos: n=%d, razao max %s" % (len(al), max(al)))
P("f* fora da grade: n=%d, razao max %s ; n>1: %d" % (len(na), max(na), sum(x > 1 for x, _ in na)))
P("   fora da grade e dt/tau<=0.1: max", max((x, k) for x, k in na if R[k]["dt"] / R[k]["tau"] <= 0.1))
# cortes reais com dt nominal correto (dt antes da secagem, dt_pos depois)
tot_br = tot_post = tot_rows = 0
for k, r in R.items():
    meta = json.load(open(os.path.join(SER, k + ".json")))
    A = np.loadtxt(os.path.join(SER, k + ".csv.gz"), delimiter=",", skiprows=1)
    dtc = A[1:, 1]; i_dry = r["i_dry"]; idx = np.arange(1, len(A))
    nom = np.where(idx <= i_dry, meta["dt"], meta["dt_pos"])
    cut = idx[dtc < nom * (1 - 1e-9)]
    tot_rows += cut.size
    tot_br += np.sum((cut > r["i_on_1e12"]) & (cut <= i_dry)); tot_post += np.sum(cut > i_dry)
    # sal antes da secagem: passos com |deriva| > 1e-13
    s = A[:, 8] * (A[:, 3] + A[:, 4]) + A[:, 5]
    r["sal_seca"] = s[i_dry] / s[0] - 1
P("passos cortados (dt nominal correto):", tot_rows, " no ramo:", tot_br, " pos-secagem:", tot_post)
v = sorted(((abs(r["sal_seca"]), k) for k, r in R.items()), reverse=True)[:6]
P("maiores |sal(t_seca)/sal0 - 1|:", v)
P("rodadas com |sal(t_seca)-1|>1e-12 por tau:", {t: sum(abs(r["sal_seca"]) > 1e-12 for r in R.values() if r["tau"] == t) for t in (0.2, 0.05, 0.0125, 0.003)})
open(os.path.join(AQUI, "a2_extra.out"), "w").write("\n".join(out) + "\n")
# (acrescentado) contagem das rodadas fora da grade com dt/tau <= 0.1
P("fora da grade com dt/tau<=0.1: n=", sum(1 for k, r in R.items() if not r["alinhado"] and r["dt"] / r["tau"] <= 0.1))
open(os.path.join(AQUI, "a2_extra.out"), "w").write("\n".join(out) + "\n")
