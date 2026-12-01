# Auditoria r2: transiente em dt (tr_L20_*), recalculo independente.
import os, json, math
import numpy as np
SF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sf")
v = 1 / 0.3
for N in (100, 200):
    E = []; Eie = []
    for cr in (0.125, 0.25, 0.5, 1):
        r = json.load(open(os.path.join(SF, f"tr_L20_N{N}_Cr{cr:g}.json")))
        p = r["params"]; P = {k: np.array(x) for k, x in r["perfis"].items()}
        x = np.array(r["x"]); dx = r["dx"]; t = r["t_final"]; dt = r["dt"]; n = r["n_steps"]; eps = p["eps_diss"]
        ceq = p["c_e"] * np.minimum(P["C"], p["c_g"]) / p["c_g"]
        # mascara conservadora: alcance da frente + 6 sigma com a difusao numerica do upwind implicito v dx (1 + Cr)/2
        sig = math.sqrt(2 * (v * dx * (1 + cr) / 2) * t)
        m = x > v * t + 6 * sig
        ex = ceq * (1 - math.exp(-t / eps)); ie = ceq * (1 - (1 + dt / eps) ** (-n))
        E.append(np.abs(P["M"] - ex)[m].max() / 0.01); Eie.append(np.abs(P["M"] - ie)[m].max())
        assert r["n_cuts"] == 0
    o = [math.log2(E[i + 1] / E[i]) for i in range(3)]
    print(N, "err", ["%.4g" % e for e in E], "ordens", ["%.4f" % z for z in o], "max|M-EI|", "%.3g" % max(Eie), "celulas na mascara", int(m.sum()))
