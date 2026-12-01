"""M4 - confere se os numeros de verificacao_numerica/results.json (rodados com o SCRIPT
compositional_salt/3_phase_salt_and_fines_v3.py) valem para o PACOTE saltfines: roda o pacote com o mesmo
protocolo (malha N, dt_max = 20/N, amostras a cada 0.02 PVI ate 0.30) e imprime skin_k, k_glob e x_dry.

Uso: OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python m4_confere_conv_study.py N
"""
import json, os, sys, time
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from harness_saltfines import build_model
from saltfines import Params
sys.path.insert(0, HERE)
import m4_extrai_v3 as ex

N = int(sys.argv[1])
P = json.load(open(f"{ex.BASE}/v3_params.json"))
P.update(mesh_cells=N, dt_max=20.0 / N)
m = build_model(Params.legado(**P))
t0 = time.time()
serie = []
for k in range(1, 16):
    m.advance_to_pvi(0.02 * k)
    o = m.observables()
    pr = m.profile("S_l", "S_g")
    serie.append({"pvi": 0.02 * k, "skin_k": o["skin_k"], "k_glob": o["k_glob"],
                  "x_dry": ex.cross(pr["x"], pr["S_l"], 0.30, True)})
res = {"N": N, "dt_max": 20.0 / N, "n_steps": getattr(m, "n_steps", None), "wall_s": time.time() - t0, "serie": serie}
json.dump(res, open(f"{HERE}/v3_confere_conv_study_N{N}.json", "w"), indent=1)
# perfil final: plateau de Sa na zona seca, integral e maximo (nao estao em results.json)
pr = m.profile("S_l", "S_g", "Sa", "A", "phi")
x = pr["x"]; dx = x[1] - x[0]; xd = serie[-1]["x_dry"]
jan = (x >= 1.0) & (x <= xd - 1.0)
res.update({"Sa_patamar_mediana": float(np.median(pr["Sa"][jan])), "Sa_max": float(pr["Sa"].max()),
            "Sa_int": float(pr["Sa"].sum() * dx), "phiA_int": float((pr["phi"] * pr["A"]).sum() * dx),
            "A_max": float(pr["A"].max()), "x_choque": ex.cross(x, pr["S_g"], 0.5 * float(np.median(pr["S_g"][(pr["S_l"] > 0.3) & (pr["S_g"] > 0.05) & (pr["S_g"] < 0.9)])), False)})
json.dump(res, open(f"{HERE}/v3_confere_conv_study_N{N}.json", "w"), indent=1)
f = serie[-1]
print("Sa patamar %.6f  Sa max %.6f  Sa int %.5f  x_choque %.3f" % (res["Sa_patamar_mediana"], res["Sa_max"], res["Sa_int"], res["x_choque"]))
print(N, "PVI 0.30: skin_k %.4f  k_glob %.6f  x_dry %.4f  (%.0f s)" % (f["skin_k"], f["k_glob"], f["x_dry"], res["wall_s"]))
print("PVI 0.10: skin_k %.4f" % serie[4]["skin_k"])
