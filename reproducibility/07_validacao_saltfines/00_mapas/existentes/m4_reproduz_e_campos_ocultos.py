"""M4 - reproduz o caso base v3 (800 celulas, params de resultados_v3/v3_params.json) ate PVI 0.10 e compara com o
VTU armazenado; devolve os campos que o VTU nao grava (C, Y, chi, w_g, z) na zona seca e no pe do choque.

Nao altera o modelo nem o pacote: usa apenas a API publica (Model, Params) e o harness da pasta 07.
Uso:  OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python m4_reproduz_e_campos_ocultos.py [PVI]
Tempo: ~40 s para PVI 0.10 (1 CPU).
"""
import json, os, sys, time
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))     # pasta 07_validacao_saltfines (harness)
from harness_saltfines import build_model, snapshot, inventories
from saltfines import Params
sys.path.insert(0, HERE)
import m4_extrai_v3 as ex

pvi = float(sys.argv[1]) if len(sys.argv) > 1 else 0.10
P = json.load(open(f"{ex.BASE}/v3_params.json"))
p = Params.legado(**P)
t0 = time.time()
m = build_model(p)
passo_amostra = 0.02            # o caso armazenado foi gravado a cada 0.02 PVI; o controlador de dt reinicia a cada amostra
amostras = [float(r["pvi"]) for r in ex.HIST if 0 < float(r["pvi"]) <= pvi + 1e-9]   # mesmas amostras do historico
for a in amostras:
    m.advance_to_pvi(a)
s = snapshot(m)
x = m.x[m.order]
print(f"rodou ate PVI {pvi} (t = {m.t:.4f}) em {time.time()-t0:.0f} s; passos = {m.n_steps if hasattr(m,'n_steps') else '?'}")

# compara com o VTU armazenado mais proximo
ent = ex.pvd_entries()
k = int(np.argmin([abs(t - m.t) for t, _ in ent]))
xc, dx, f = ex.le_vtu(ent[k][1])
print(f"VTU de comparacao: t = {ent[k][0]:.4f}  (m.t = {m.t:.4f})")
res = {"pvi": pvi, "t_modelo": m.t, "t_vtu": ent[k][0]}
for nome, chave in (("S_g", "S_g"), ("S_l", "S_l"), ("Sa", "Sa"), ("A", "A"), ("Sf", "Sf"), ("phi", "phi"), ("kappa", "kappa")):
    a = np.asarray(s[chave]); b = f[nome]
    res[f"max_abs_dif_{nome}"] = float(np.abs(a - b).max())
print({k: v for k, v in res.items() if k.startswith("max_abs")})

C, z, chi, wg, Y = (np.asarray(s[k]) for k in ("C", "z", "chi", "w_g", "Y"))
S_l, S_g, phi = np.asarray(s["S_l"]), np.asarray(s["S_g"]), np.asarray(s["phi"])
seco = S_l < 1e-9
res["n_celulas_secas"] = int(seco.sum())
res["z_zona_seca_min"] = float(z[seco].min()); res["z_zona_seca_max"] = float(z[seco].max())
res["w_g_zona_seca_max"] = float(wg[seco].max())
res["w_g_zona_seca_mediana"] = float(np.median(wg[seco]))
res["x_w_g_zona_seca_max"] = float(x[seco][wg[seco].argmax()])
res["Y_zona_seca_max"] = float(Y[seco].max())
# pe do choque: chi onde S_g = 0 e z > 0
pe = (S_g == 0) & (z > 1e-12)
res["n_celulas_pe_do_choque_chi_positivo"] = int(pe.sum())
res["inv_CO2_pe_do_choque"] = float((phi * C)[pe].sum() * (x[1] - x[0]))
res["inv_CO2_total"] = float((phi * C).sum() * (x[1] - x[0]))
res["C_max_zona_seca"] = float(C[seco].max()); res["C_medio_zona_seca"] = float(C[seco].mean()); res["C_sobre_q_medio_zona_seca"] = float((C[seco] / (S_g[seco] + S_l[seco])).mean())
res["CO2_injetado_u_t"] = float(P["u_darcy"] * m.t)
# efluente de CO2 em x = L (fluxo F_C da ultima celula)
print({k: v for k, v in res.items() if not k.startswith("max_abs")})
json.dump(res, open(f"{HERE}/v3_reproducao_campos_ocultos_pvi{int(round(pvi*100)):03d}.json", "w"), indent=1)
# perfis das celulas da zona seca (z, w_g, Y, C)
np.savez(f"{HERE}/v3_reproducao_perfis_pvi{int(round(pvi*100)):03d}.npz", x=x, z=z, chi=chi, w_g=wg, Y=Y, C=C, S_l=S_l, S_g=S_g)
