"""Caso base TC-B com o inventario de finos reduzido (sigma_ai = 0,004), todo o resto de `Params()`.

1000 celulas, ate 10 PVI, com a amostragem de 07_.../caso_consistente/roda_controle.py (CP-vazao): de 0,005 em 0,005 ate
0,5 PVI, de 0,05 em 0,05 ate 2, de 0,1 em 0,1 ate 10 (210 amostras). Pacote do repositorio (co2-injection, sem alteracao).
Saida: resultados/TCB_sai004.json (Params completos, revisao, amostras com skin_k, skin_ap, k_glob, RD, RD_ap) e
resultados/TCB_sai004.npz (x, amostra_t, p_Sa, p_Sf, p_D, p_phi, p_lam_t, p_S_l), no leiaute de CP-vazao.npz.
Uso: OMP_NUM_THREADS=1 python 06_roda_caso_base.py
"""
import time
import numpy as np
import comum8 as c8
from saltfines.parameters import Params
from saltfines.model import Model

SIGMA_AI = 0.004
CAMPOS = ("Sa", "Sf", "D", "phi", "lam_t", "S_l")
CHAVES = ("t", "pvi", "RD_ap", "skin_ap", "skin_k", "RD", "k_glob", "salt_err", "fines_err", "water_err")

def alvos():
    a = np.r_[np.arange(1, 101) * 0.005, 0.5 + np.arange(1, 31) * 0.05, 2.0 + np.arange(1, 81) * 0.1]
    return [round(float(x), 6) for x in a]

def main():
    p = Params(sigma_ai=SIGMA_AI)
    assert p.mesh_cells == 1000 and p.beta_a == 1000.0 and p.beta_f == 500.0 and p.gas_damage_split == 0.0
    dif = {k: v for k, v in p.to_dict().items() if v != Params().to_dict()[k]}
    assert dif == {"sigma_ai": SIGMA_AI}, dif
    m = Model(p)
    t0, am, per = time.time(), [], {k: [] for k in CAMPOS}
    for pv in alvos():
        m.advance_to_pvi(pv)
        o = m.observables()
        am.append({**{k: float(o[k]) for k in CHAVES}, "passos": m.n_steps})
        pr = m.profile(*CAMPOS)
        for k in CAMPOS:
            per[k].append(pr[k])
        if len(am) % 20 == 0:
            print("pvi", pv, "passos", m.n_steps, "cortes", m.n_cuts, "t", round(time.time() - t0), "s", o["skin_k"], o["skin_ap"], flush=True)
    np.savez_compressed(f"{c8.RES}/TCB_sai004.npz", x=pr["x"], amostra_t=np.array([a["t"] for a in am]),
                        **{f"p_{k}": np.array(v) for k, v in per.items()})
    c8.grava("TCB_sai004.json", {"id": "TCB_sai004", "params": p.to_dict(), "difere_de_Params": dif, "saltfines": c8.git_rev(),
                                 "passos": m.n_steps, "cortes": m.n_cuts, "tempo_s": time.time() - t0, "amostras": am})

if __name__ == "__main__":
    main()
