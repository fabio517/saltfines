# -*- coding: utf-8 -*-
"""V02 (revisao 1) - (1) conferencia independente do estado bifasico congelado e dos portadores psi_l, psi_g
(Brooks-Corey em numpy, sem usar o Model) e (2) previsao de primeira ordem da deriva de fundo causada pelo
traçador P (ocupacao de poro q = 1 - A - P), para classificar as reprovacoes com G_P = 1e-3.

Uso:  python3 confere_estado_bifasico.py
Entradas: resultados/estados_bifasicos.json e sf_b*_.json. Saida: resultados/confere_estado_bifasico.json.
Sem rodadas Firedrake (so importa Params para ler os valores padrao).

(1) Estado: S_g dado, P = A = 0 (q = 1), z = c_g + a S_g, s_hat = S_g, krg/krw de Brooks-Corey, f = lam_g/(lam_g + lam_l),
    psi_l = (1 - f)/S_l, psi_g = f/S_g, F_C = f (1 - w_g) + (1 - f) chi (state.py, phase_state).
(2) Linearizacao. Equacoes (equations.py): phi dC/dt + u dF_C/dx = 0 e phi dP/dt + u d(psi_g P)/dx = 0. Com um degrau de P
    de amplitude P0 = G_P/psi_g que avanca a v_g = u psi_g/phi, q = 1 - P e z = C/q: dz = dC + z0 P. Linearizando F_C em z0,
    dC_t + w dC_x = - w z0 P_x com w = u F_C'(z0)/phi. Para um degrau, dC = w z0 P0/(v_g - w) atras da frente;
    dz = z0 P0 v_g/(v_g - w); dS_l = - dz/a - (1 - s) P0 (S_l = (1 - s_hat) q, s_hat = (z - c_g)/a).
    A condicao de entrada (fluxo F_C fixo, dz = 0 em x = 0) impoe dC = - z0 P0 atras da caracteristica de C (x < w t); entre w t e
    v_g t vale o platô acima. O maior desvio de C e max(|dC_plato|, z0 P0); o de S_l soma os dois termos no platô. E o limite de
    frente abrupta (dx -> 0): a malha e o Courant suavizam o degrau e a deriva observada fica abaixo e cresce com N.
"""
import glob
import json
import os

import numpy as np

import v02_util as U

P_ = None


def params():
    from saltfines import Params
    return Params.legado()


def estado(p, z, q=1.0):
    a = 1.0 - p.c_g - p.c_w
    s = float(np.clip((z - p.c_g) / a, 0.0, 1.0))
    span = 1.0 - p.s_gr - p.s_wr
    krg = min(p.krg_max, p.krg_max * max(0.0, (s - p.s_gr) / span) ** p.n_g)
    krw = min(p.krw_max, p.krw_max * max(0.0, (1.0 - s - p.s_wr) / span) ** p.n_w)
    lg, ll = krg / p.visc_gas, krw / p.visc_water
    f = lg / (lg + ll)
    Sg, Sl = s * q, (1.0 - s) * q
    chi, wg = min(z, p.c_g), min(p.c_w, 1.0 - z)
    return {"s": s, "f": f, "S_g": Sg, "S_l": Sl, "psi_g": f / Sg, "psi_l": (1.0 - f) / Sl, "F_C": f * (1.0 - wg) + (1.0 - f) * chi,
            "krg": krg, "krw": krw}


def main():
    p = params()
    a = 1.0 - p.c_g - p.c_w
    est = U.estados_bifasicos()
    out = {"conferencia": {}, "previsao": {}}
    for Sg in U.SG_B:
        chave = f"{Sg:.2f}"
        z0 = p.c_g + a * Sg
        e = estado(p, z0)
        m = est[chave]
        out["conferencia"][chave] = {k: {"independente": e[k], "modelo": m[k], "dif_rel": abs(e[k] - m[k]) / abs(m[k])}
                                     for k in ("f", "psi_l", "psi_g", "F_C", "S_l", "S_g")}
        out["conferencia"][chave]["z0_independente"] = z0
        out["conferencia"][chave]["z0_modelo"] = m["z"]
        # --- previsao
        h = 1.0e-6
        Fp = (estado(p, z0 + h)["F_C"] - estado(p, z0 - h)["F_C"]) / (2 * h)
        vg = U.U * e["psi_g"] / p.porosidade
        w = U.U * Fp / p.porosidade
        P0 = 1.0 / e["psi_g"]                       # por unidade de G_P
        dC_plato = w * P0 / (vg - w)                 # relativo a C0 = z0, por unidade de G_P
        dC = max(abs(dC_plato), P0)                  # o platô e a regiao atras da caracteristica de C (dC/C0 = - P0)
        dz = z0 * P0 * vg / (vg - w)
        dSl = dz / a + (1.0 - e["s"]) * P0
        out["previsao"][chave] = {"z0": z0, "dF_C_dz": Fp, "v_g": vg, "w_C": w, "P0_por_G_P": P0,
                                  "dC_plato_relativo_por_G_P": dC_plato, "deriva_C_relativa_por_G_P": dC, "deriva_Sl_por_G_P": dSl,
                                  "limite_estacionario_C_por_G_P": P0}
        # --- medido
        med = {}
        for fam in ("bl", "bs", "b", "bs5"):
            for f in sorted(glob.glob(os.path.join(U.RES, f"sf_{fam}_{U.tag_sg(Sg)}_N*_Cr*.json"))):
                d = json.load(open(f))["dados"]
                if d["pin"] <= 0:
                    continue
                med[os.path.basename(f)[3:-5]] = {"G_P": d["pin"], "n_steps": d["n_steps"], "deriva_C_por_G_P": d["drift_C"] / d["pin"],
                                                 "deriva_Sl_por_G_P": d["drift_Sl"] / d["pin"]}
        out["previsao"][chave]["medido"] = med
    cam = os.path.join(U.RES, "confere_estado_bifasico.json")
    U.vc.grava(U.TESTE, "confere_estado_bifasico", out, patches=[], csv=False)
    for chave in out["conferencia"]:
        c = out["conferencia"][chave]
        print(chave, "dif_rel max estado:", max(v["dif_rel"] for v in c.values() if isinstance(v, dict)))
        pr = out["previsao"][chave]
        print("  previsto C/G_P = %.4f, S_l/G_P = %.4f (frente abrupta)" % (pr["deriva_C_relativa_por_G_P"], pr["deriva_Sl_por_G_P"]))


if __name__ == "__main__":
    main()
