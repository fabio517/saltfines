# Forma fechada aproximada de omega com phi variavel (H3): ao longo da caracteristica da salmoura na regiao bifasica,
# d ln(omega) = -(b/(a S_l)) d ln(phi), b = 1 - c_w, a = 1 - c_w - c_g  (deducao em auditoria_r2.md, secao 6)
import json, numpy as np
R = json.load(open("recalc_r2.json"))
SETS = {"S0": (0.08, 0.16), "S1": (0.08, 0.026302484367808097), "S1g": (0.08, 0.048649227736172106)}
for tag, r in R.items():
    if tag.endswith("N125"): continue
    conj = tag.split("_")[1]; cw, cg = SETS[conj]; a, b = 1 - cw - cg, 1 - cw
    cf = a / b
    pred = cf * (r["phia"] / 0.3) ** (-b / (a * r["Sl_a"]))
    print(f"{tag:14s} phi_a={r['phia']:.4f} S_l,a={r['Sl_a']:.3f} omega/om0 obs={r['om']:.4f} pred(phi)={pred:.4f} obs/pred-1={r['om']/pred-1:+.4f} (closed form const phi {cf:.4f}, obs/cf-1={r['om']/cf-1:+.4f})")
