# Auditoria r2: erro PHREEQC x analitico direto dos .sel/.xls (nao usa compara.py nem os csv do implementador).
import os, glob, math
import numpy as np
S = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "saida_phreeqc")
CAEQ = 0.036053
def le(f):
    L = open(f).read().split("\n"); h = L[0].split(); rows = [list(map(float, l.split())) for l in L[1:] if l.strip()]
    return h, np.array(rows)
def avalia(rows, h, ultimo=None):
    c = {k: h.index(k) for k in h}
    out = []
    for sim in sorted(set(rows[:, c["sim"]])):
        R = rows[rows[:, c["sim"]] == sim]
        sh = R[:, c["shift"]].max() if ultimo is None else ultimo
        R = R[R[:, c["shift"]] == sh]
        Da = R[0, c["Da"]]; i = R[:, c["cell"]]; ca = R[:, c["Ca_mol/kgw"]]
        an = CAEQ * (1 - np.exp(-Da * i))
        m = i >= 2
        e = np.abs(ca - an)[m] / CAEQ; e_col = np.abs(ca - R[:, c["Ca_analit_linear"]])[m] / CAEQ
        d = 1 - ca / CAEQ; k = (d >= 1e-3) & m
        sl = np.polyfit(i[k], np.log(d[k]), 1)[0] if k.sum() > 2 else float("nan")
        imax = int(i[m][np.argmax(e)])
        out.append((sim, Da, int(sh), e.max(), e_col.max(), imax, -Da / sl if k.sum() > 2 else float("nan"),
                    abs(1 - ca[0] / CAEQ - math.exp(-Da / 2))))
    return out
gera = {}
for N in (50, 100, 200, 400):
    for s in (1, 2, 3):
        h, r = le(os.path.join(S, f"c3_N{N:03d}_sim{s}.sel"))
        for o in avalia(r, h):
            print(f"N={N} sim={o[0]:.0f} Da={o[1]:g} shift={o[2]} err_exato={o[3]:.5e} err_col={o[4]:.5e} celula_max={o[5]} Lfit/(dx/Da)={o[6]:.5f} |d1-e^-Da/2|={o[7]:.2e}")
            if N == 50: gera[o[1]] = o
h, r = le(os.path.join(S, "C3_taxa_linear.xls"))
print("bateria:")
for o in avalia(r, h):
    print(f"  sim={o[0]:.0f} Da={o[1]:g} shift={o[2]} err_exato={o[3]:.5e} err_col={o[4]:.5e} celula_max={o[5]}")
# bateria x gerado (N=50)
c = h.index
hb = h
for s in (1, 2, 3):
    hg, g = le(os.path.join(S, f"c3_N050_sim{s}.sel")); g = g[g[:, hg.index("shift")] == g[:, hg.index("shift")].max()]
    Da = g[0, hg.index("Da")]
    B = r[(r[:, c("Da")] == Da) & (r[:, c("shift")] == 60)]
    print("  bateria x gerado Da", Da, np.abs(B[:, c("Ca_mol/kgw")] - g[:, hg.index("Ca_mol/kgw")]).max() / CAEQ)
