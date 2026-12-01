# Auditoria r2 V07: mecanismo do residuo de tau-dependencia do G_99 (c_w = 0.08, c_g > 0).
# Identidade (z <= 1 - c_w): w_liq = phi0(1-Y0) - phi C (1 + c_w/a) + (c_w c_g/a)(phi0(1-Y0) + phi Y)
import json, os, glob
import numpy as np
AQUI = os.path.dirname(os.path.abspath(__file__)); SER = os.path.join(AQUI, "..", "series")
out = []
def P(*a):
    s = " ".join(str(x) for x in a); out.append(s); print(s)
for k in ("S0_cgS_om0_cwdecl", "S0_cgS_omr_cwdecl", "S1_cgS_omr_cwdecl", "S0_cgS_omr_cwaq", "S0_cg0_om0_cwdecl"):
    G99, term = [], []
    for f in sorted(glob.glob(os.path.join(SER, k + "_tau*_d0.json"))):
        m = json.load(open(f)); p = m["params"]; om = m["caso"]["omega_r"]
        A = np.loadtxt(f[:-5] + ".csv.gz", delimiter=",", skiprows=1)
        t, C, Y, Al, Sa, Sl, z, phi, wl = A[:, 0], A[:, 2], A[:, 3], A[:, 4], A[:, 5], A[:, 6], A[:, 7], A[:, 8], A[:, 15]
        cw, cg = p["c_w"], p["c_g"]; a = 1 - cw - cg; phi0 = p["porosidade"]; Y0 = om * p["s_wr"]
        pred = phi0 * (1 - Y0) - phi * C * (1 + cw / a) + (cw * cg / a) * (phi0 * (1 - Y0) + phi * Y)
        sel = z <= 1 - cw - 1e-12
        err = np.max(np.abs(pred[sel] - wl[sel]))
        G = t / (phi0 * 0.5 * p["s_wr"]); fW = 1 - wl / wl[0]
        i = np.where(fW >= 0.99)[0][0]
        g = G[i - 1] + (0.99 - fW[i - 1]) * (G[i] - G[i - 1]) / (fW[i] - fW[i - 1])
        G99.append(g); term.append((cw * cg / a) * phi[i] * Y[i] / wl[0])
        P(f"{os.path.basename(f)[:-5]}: |w_liq - identidade| max {err:.2e}; G_99 {g:.6f}; termo c_w c_g phi Y/(a w0) em f_W=0.99: {term[-1]:.3e}")
    G99 = np.array(G99)
    P(f"   {k}: variacao relativa de G_99 entre tau {(G99.max()-G99.min())/G99.mean():.3e}")
open(os.path.join(AQUI, "a2_g99.out"), "w").write("\n".join(out) + "\n")
