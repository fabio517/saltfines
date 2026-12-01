# -*- coding: utf-8 -*-
"""Efeito da pressao capilar (bo_cap.m): conferencia contra Kelly e Mathias (2018) e varredura em numero capilar no caso base.

Familias de rodadas (resultados/<familia>_<Ca>.mat):
  km    cenario da Tabela 2 daquele artigo (1000 m): la, C30 a Ca = 0,2 e "quase o dobro" e a Ca = 0,1 "cerca de dez vezes" o de Ca = 1,7
  ot    o mesmo cenario com as permeabilidades relativas Otway (Tabela 4; Fig. 7)
  base  caso base do artigo (dano do sal com beta_s ajustado)

C30 e a fracao do volume de poros ocupada pelo sal na regiao seca. Aqui: local = sigma_s/phi_0 nas celulas secas da metade
externa (em ln r) da regiao seca; acumulado = sal solido total / volume poroso das celulas secas.

Uso: python3 compara_cap.py [pvi]
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
FAM = {"km": ("inf", "1p7", "0p5", "0p3", "0p2", "0p15", "0p1"), "ot": ("inf", "2p35", "1", "0p5", "0p3", "0p2", "0p15", "0p1"),
       "vk": ("inf", "2p35", "1", "0p5", "0p3"), "base": ("inf", "10", "2p35", "1", "0p5", "0p3", "0p2", "0p1")}
num = lambda s: math.inf if s == "inf" else float(s.replace("p", "."))


def le(nome, pvi=None):
    f = RES / f"{nome}.mat"
    if not f.exists():
        return None
    o = sio.loadmat(f, squeeze_me=True, struct_as_record=False)
    h, P = o["hist"], o["P"]
    i = len(o["pvi"]) - 1 if pvi is None else int(np.argmin(np.abs(o["pvi"] - pvi)))
    j = int(np.argmin(np.abs(h[:, 0] - o["pvi"][i])))
    r, Sl, sig = o["r"], o["S_l"][i], o["sigma_s"][i]
    phi0, rw, rref, Lx = float(P.porosidade), float(P.r_w), float(P.r_ref), float(P.domain_length)
    seco = Sl < 1e-9
    k = int(np.argmax(~seco)) if (~seco).any() else len(r)          # primeira celula nao seca
    rD = math.sqrt(rw ** 2 + (rref ** 2 - rw ** 2) * h[j, 7] / Lx)
    ext = seco & (np.log(r / rw) > 0.5 * math.log(max(r[max(k - 1, 0)], rw * 1.0001) / rw))
    kf = int(np.argmax(Sl > 0.30))
    b = o["bal"]
    return {"Ca": float(P.Ca), "Pc0_kPa": float(P.Pc0) / 1e3, "pvi": float(o["pvi"][i]), "celulas": int(o["N"]), "passos": int(o["passos"]),
            "cortes": int(o["cortes"]), "tempo_s": float(o["tempo_s"]), "x_D": float(h[j, 7]), "r_D": rD, "celulas_secas": int(seco.sum()),
            "C30_local": float(np.median(sig[ext]) / phi0) if ext.sum() > 3 else float("nan"),
            "C30_acumulado": float(h[j, 9] / max(h[j, 10], 1e-300)), "sigma_max_sobre_phi": float(sig.max() / phi0), "r_sigma_max": float(r[int(np.argmax(sig))]),
            "S_l_a_frente": float(Sl[min(kf + 4, len(r) - 1)]), "s": float(h[j, 3]), "s_ap_pressao": float(h[j, 4]), "s_ap_formula": float(h[j, 5]),
            "s_ap_sem_dano": float(h[j, 6]), "co2_erro": float(np.abs((b[:, 3] - (b[:, 1] - b[:, 2])) / b[:, 1]).max()), "sal_erro": float(np.abs(b[:, 4]).max()),
            "_perfil": (r, Sl, sig / phi0)}


def main():
    pvi = float(sys.argv[1]) if len(sys.argv) > 1 else None
    R = {}
    for fam, cas in FAM.items():
        ref = None
        for c in cas:
            for suf in ("", "_N2000", "_N500", "_r100", "_pcd8"):
                nome = f"{fam}_{c}{suf}"
                q = le(nome, pvi)
                if q is None:
                    continue
                if c == "inf" and suf == "":
                    ref = q
                if ref is not None:
                    q["C30_local_sobre_inf"] = q["C30_local"] / ref["C30_local"]
                    q["C30_acum_sobre_inf"] = q["C30_acumulado"] / ref["C30_acumulado"]
                    q["r_D_sobre_inf"] = q["r_D"] / ref["r_D"]
                    q["s_sobre_inf"] = q["s"] / ref["s"] if ref["s"] > 0 else float("nan")
                R[nome] = q
    print(f"{'rodada':16s} {'Ca':>5s} {'pvi':>5s} {'x_D':>7s} {'r_D':>6s} {'C30 loc':>8s} {'C30 ac':>8s} {'loc/inf':>7s} {'ac/inf':>7s} {'rD/inf':>6s} {'max/phi':>7s} {'s':>7s} {'s/inf':>6s} {'s_ap(p)':>8s} {'s_ap0':>8s} {'cortes':>6s} {'t(s)':>6s}")
    for n, q in R.items():
        print(f"{n:16s} {q['Ca']:5.3g} {q['pvi']:5.2f} {q['x_D']:7.4f} {q['r_D']:6.3f} {q['C30_local']:8.5f} {q['C30_acumulado']:8.5f} "
              f"{q.get('C30_local_sobre_inf', float('nan')):7.3f} {q.get('C30_acum_sobre_inf', float('nan')):7.3f} {q.get('r_D_sobre_inf', float('nan')):6.3f} "
              f"{q['sigma_max_sobre_phi']:7.4f} {q['s']:7.4f} {q.get('s_sobre_inf', float('nan')):6.3f} {q['s_ap_pressao']:8.4f} {q['s_ap_sem_dano']:8.4f} {q['cortes']:6d} {q['tempo_s']:6.0f}")
    (RES / "compara_cap.json").write_text(json.dumps({k: {a: b for a, b in v.items() if not a.startswith("_")} for k, v in R.items()}, indent=1), encoding="utf-8")
    return R


if __name__ == "__main__":
    main()
