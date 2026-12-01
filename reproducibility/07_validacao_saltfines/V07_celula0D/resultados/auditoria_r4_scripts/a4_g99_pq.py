# -*- coding: utf-8 -*-
"""Auditoria r4: (a) razao dG_99/dtermo do gas retido com o termo interpolado em f_W = 0,99; (b) f*_V do PHREEQC por
extrapolacao da halita (2 e 3 pontos) e por cruzamento de SI, 101 e 401 passos; d_fstar_PQ. Sem importar compara/metricas/casos."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv, glob, gzip, json, os
import numpy as np
R = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
def load(cid):
    meta = json.load(open(f"{R}/series/{cid}.json"))
    d = np.genfromtxt(gzip.open(f"{R}/series/{cid}.csv.gz", "rt"), delimiter=",", names=True)
    return meta, d
def cross(x, y, alvo):
    i = int(np.argmax(y >= alvo)); return x[i - 1] + (alvo - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1]), i
def g99(cid):
    meta, d = load(cid); pp = meta["params"]
    cw, cg = pp["c_w"], pp["c_g"]; a = 1 - cw - cg
    G = pp["u_darcy"] * d["t"] / (pp["porosidade"] * meta["dx"] * d["S_l"][0])
    w0 = d["w_liq"][0]; fW = 1 - d["w_liq"] / w0
    G99, i = cross(G, fW, 0.99)
    th = (0.99 - fW[i - 1]) / (fW[i] - fW[i - 1])
    phiY = d["phi"] * d["Y"]
    t_int = (cw * cg / a) * (phiY[i - 1] + th * (phiY[i] - phiY[i - 1])) / w0
    t_q = (cw * cg / a) * phiY[i] / w0
    return G99, t_int, t_q
combos = sorted({os.path.basename(f).split("_tau")[0] for f in glob.glob(R + "/series/*_cgS_*_tau0.2_d0.json")})
print("combinacoes c_g > 0:", len(combos))
rz, rzq, rows = [], [], []
for cb in combos:
    A = g99(cb + "_tau0.2_d0"); B = g99(cb + "_tau0.003_d0")
    dg = (A[0] - B[0]) / B[0]; dt_ = A[1] - B[1]; dq = A[2] - B[2]
    rz.append(dg / dt_); rzq.append(dg / dq); rows.append((cb, dg, dt_, dg / dt_, dg / dq))
    print(f"{cb:28s} dG99 {dg:.4e} dtermo {dt_:.4e} razao {dg/dt_:.5f} (quant {dg/dq:.4f})")
print("razao interp [%.5f, %.5f]; quant [%.4f, %.4f]" % (min(rz), max(rz), min(rzq), max(rzq)))
fis = [r[3] for r in rows if "cwdecl" not in r[0]]; print("c_w fisico: [%.6f, %.6f]; 1/0.99 = %.6f" % (min(fis), max(fis), 1 / 0.99))
# PHREEQC
def tab(fn):
    return [dict((k, (v if k == "state" else float(v))) for k, v in r.items()) for r in csv.DictReader(open(fn))]
def fstar(T, sim):
    a = [r for r in T if int(r["sim"]) == sim and r["state"] == "react"]
    v0 = a[0]["vol_L"]; fV = np.array([1 - r["vol_L"] / v0 for r in a]); hal = np.array([r["hal_mol"] for r in a]); si = np.array([r["si_hal"] for r in a])
    p = np.where(hal > 1e-9)[0]
    lin = fV[p[0]] - hal[p[0]] * (fV[p[1]] - fV[p[0]]) / (hal[p[1]] - hal[p[0]])
    c2 = np.polyfit(hal[p[:3]], fV[p[:3]], 2); quad = np.polyval(c2, 0.0)
    j = p[0]   # SI cruza 0 entre j-1 e j
    sicross = fV[j - 1] + (0 - si[j - 1]) * (fV[j] - fV[j - 1]) / (si[j] - si[j - 1])
    return lin, quad, sicross
T101 = tab(R + "/phreeqc_v07_B1_evap_50C.csv"); T401 = tab(R + "/phreeqc_v07_B1_evap_50C_401.csv")
for sim in (2, 3):
    a, b = fstar(T101, sim), fstar(T401, sim)
    print(f"sim {sim}: 101 lin {a[0]:.9f} quad {a[1]:.9f} SI {a[2]:.9f} | 401 lin {b[0]:.9f} quad {b[1]:.9f} SI {b[2]:.9f} | 101-401 lin {a[0]-b[0]:.2e} SI {a[2]-b[2]:.2e}")
m = json.load(open(R + "/series/S1co2_cgS_om0_cwdecl_tau0.2_d0.json")); cs, om = m["params"]["c_s"], m["caso"]["omega_r"]
m1 = json.load(open(R + "/series/S1_cgS_om0_cwdecl_tau0.2_d0.json")); cs1, om1 = m1["params"]["c_s"], m1["caso"]["omega_r"]
fsf = 1 - om / cs; fsf1 = 1 - om1 / cs1
a3 = fstar(T101, 3); a2 = fstar(T101, 2)
print("f*_sf S1co2 %.9f -> d_lin %.4e d_SI %.4e ; S1 (sem CO2) %.9f -> d_lin %.4e d_SI %.4e" % (fsf, fsf - a3[0], fsf - a3[2], fsf1, fsf1 - a2[0], fsf1 - a2[2]))
