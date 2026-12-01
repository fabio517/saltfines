# -*- coding: utf-8 -*-
"""Teste de malha das rodadas com pressao capilar: razao do skin do sal (e da posicao da frente) para o caso sem pressao
capilar, com 1000 e com 2000 celulas entre 0,1 e 1000 m, nos mesmos volumes porosos (0,5; 1 e 1,5).

Rodadas de 2000 celulas: base_{inf,2p35,1,0p5,0p3}_N2000 (roda_cap com N = 2000, passo 1/1500, ate 1,5 VP), com a mesma
regra das de 1000 celulas (pressao de secagem de Webb proporcional a pressao de entrada, caso_cap.m).
O teste anterior, com a pressao de secagem fixa em 1e9 Pa e so Ca = 2,35 e 1, esta em resultados/pcd_fixo/
(compara_cap_malha.json e os registros das rodadas de 2000 celulas, que foram interrompidas sem gravar .mat).

Grava resultados/compara_cap_malha.json.  Uso: python3 compara_cap_malha.py
"""
import json
from pathlib import Path

import numpy as np
import scipy.io as sio

RES = Path(__file__).resolve().parent / "resultados"
CAS = ("2p35", "1", "0p5", "0p3")


def do_mat(nome, pvi):
    o = sio.loadmat(RES / f"{nome}.mat", squeeze_me=True, struct_as_record=False)
    h = o["hist"]
    j = int(np.argmin(np.abs(h[:, 0] - pvi)))
    assert abs(h[j, 0] - pvi) < 1e-6, (nome, pvi)
    i = int(np.argmin(np.abs(o["pvi"] - pvi)))
    return float(h[j, 3]), float(h[j, 7]), float(o["sigma_s"][i][0] / float(o["P"].porosidade)), float(o["r_bordas"][1] - o["r_bordas"][0])


def main():
    R = {}
    for pvi in (0.5, 1.0, 1.5):
        b1, b2 = do_mat("base_inf", pvi), do_mat("base_inf_N2000", pvi)
        for ca in CAS:
            if not (RES / f"base_{ca}_N2000.mat").exists():
                continue
            a1, a2 = do_mat(f"base_{ca}", pvi), do_mat(f"base_{ca}_N2000", pvi)
            R[f"pvi_{pvi}_Ca_{ca}"] = {"s_sobre_inf_N1000": a1[0] / b1[0], "s_sobre_inf_N2000": a2[0] / b2[0],
                                      "xD_sobre_inf_N1000": a1[1] / b1[1], "xD_sobre_inf_N2000": a2[1] / b2[1],
                                      "sal_primeira_celula_N1000": a1[2], "sal_primeira_celula_N2000": a2[2],
                                      "largura_primeira_celula_mm_N1000": 1e3 * a1[3], "largura_primeira_celula_mm_N2000": 1e3 * a2[3]}
    (RES / "compara_cap_malha.json").write_text(json.dumps(R, indent=1), encoding="utf-8")
    for k, v in R.items():
        print(k, {a: round(b, 4) for a, b in v.items()})
    for ca in CAS:
        d = [abs(v["s_sobre_inf_N2000"] / v["s_sobre_inf_N1000"] - 1) for k, v in R.items() if k.endswith("_Ca_" + ca)]
        if d:
            print(f"Ca {ca}: maior diferenca entre as razoes de skin das duas malhas: {100 * max(d):.2f} %")


if __name__ == "__main__":
    main()
