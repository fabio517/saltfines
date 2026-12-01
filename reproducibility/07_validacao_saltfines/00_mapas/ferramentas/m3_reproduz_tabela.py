"""Regenera a tabela de salmoura do saltfines com o PHREEQC 3.8.6 (CLI) e compara com o JSON versionado."""
import json, math, sys
import pqcli; pqcli.install()
from saltfines.chemistry import phreeqc as P
from saltfines.chemistry.brine import BrinePath, Conditions
import os
OUT = os.path.join(os.path.dirname(__file__), "..", "saida")
res = {}
for db in ("pitzer.dat", "phreeqc.dat"):
    c = Conditions(50.0, 150.0, db)
    ref = BrinePath.load(c)
    new = P.build_path(c)
    new.to_json(os.path.join(OUT, f"brine_50C_150bar_{db[:-4]}_cli386.json"))
    campos = ["density", "mass_fraction", "volume_fraction", "apparent_molar_volume",
              "water_activity", "co2_molality", "co2_volume_fraction", "ph"]
    stats = {}
    for k in campos:
        mx, at = 0.0, None
        for a, b in zip(new.points, ref.points):
            va, vb = getattr(a, k), getattr(b, k)
            if vb != vb or va != va or vb == 0: continue
            d = abs(va - vb) / abs(vb)
            if d > mx: mx, at = d, b.molality
        stats[k] = (mx, at)
    sat_n, sat_r = new.saturation, ref.saturation
    satd = {k: (getattr(sat_n, k), getattr(sat_r, k)) for k in
            ["molality", "mass_fraction", "volume_fraction", "density", "apparent_molar_volume",
             "water_activity", "co2_molality", "co2_volume_fraction", "ph"]}
    res[db] = {"max_rel_diff_over_path": stats, "saturation_cli_vs_json": satd,
               "solvent": [new.solvent_volume, ref.solvent_volume]}
    print("====", db)
    for k, (m, at) in stats.items(): print(f"  max rel diff {k:24s} {m:.3e} at m={at}")
    for k, (a, b) in satd.items(): print(f"  sat {k:24s} cli={a:.6f} json={b:.6f} rel={(a-b)/b:+.2e}")
json.dump(res, open(os.path.join(OUT, "m3_tabela_cli_vs_json.json"), "w"), indent=1)
