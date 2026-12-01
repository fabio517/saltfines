import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r4: metricas inalteradas reconferidas nas series (salt_err, teto, G_seco/G_eq em tau = 0,003, CO2, cry>0 x cry>1e-12)
import glob, gzip, json, os
import numpy as np
R = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
se, te, dg, co2, dif = [], [], [], [], 0
for fj in sorted(glob.glob(R + "/series/*.json")):
    cid = os.path.basename(fj)[:-5]
    if cid.endswith("x") or "20celulas" in cid: continue
    m = json.load(open(fj)); pp = m["params"]; c = m["caso"]
    d = np.genfromtxt(gzip.open(fj[:-5] + ".csv.gz", "rt"), delimiter=",", names=True)
    se.append(abs(m["balance_errors_modelo_global"]["salt_err"]))
    teto = pp["porosidade"] * pp["s_wr"] * c["omega_r"]; te.append(abs(d["Sa"][-1] / teto - 1))
    cw, cg, om = pp["c_w"], pp["c_g"], c["omega_r"]
    Geq = ((1 - cw) * (1 - om) - cg) / cw
    i = int(np.argmax(d["S_l"] < 1e-9)); G = pp["u_darcy"] * d["t"] / (pp["porosidade"] * m["dx"] * d["S_l"][0])
    if pp["tau_salt"] == 0.003: dg.append(G[i] / Geq - 1)
    co2.append(np.max(np.abs(d["phi"] * d["C"] - d["phi"][0] * d["C"][0] - d["out_w"])))
    dif += int(np.argmax(d["cry"] > 0)) != int(np.argmax(d["cry"] > 1e-12))
print("n", len(se), "salt_err max %.4e" % max(se), "teto max %.4e" % max(te), "G_seco/G_eq-1 tau=0.003 max %.4e" % max(dg), "CO2 max %.4e" % max(co2), "cry>0 != cry>1e-12:", dif)
