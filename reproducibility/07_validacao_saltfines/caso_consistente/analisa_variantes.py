# -*- coding: utf-8 -*-
"""Comparacao das variantes de roda_variantes.py (CG-0: c_g = 0; CE-0: c_e = 0) com o TC-B (CP-vazao).

Usa as metricas de analisa_umidade.py (zona seca, sal, finos, skins, com as mesmas conferencias de
balanco e de reconstrucao do skin) e acrescenta o que distingue as variantes:

    chegada      primeiro PVI amostrado com gas na ultima celula
    D            poro aberto pela dissolucao, integral de D dx
    M            mineral dissolvido em solucao, integral de phi M dx
    omega_50     salinidade da salmoura em x = 50 (regiao bifasica)
    sal_por_x    sal retido por unidade de comprimento seco
    k_seco       media harmonica de k/k0 na zona seca do TC-B (x < 3.2); k_bif, em 5 < x < 20

Uso:
    PY=python3
    $PY analisa_variantes.py
"""
import json

import numpy as np

from analisa_umidade import RES, confere, metricas, na

RODADAS = ("CP-vazao", "CE-0", "CG-0")
PVIS = (0.25, 1.0, 3.0, 10.0)


def extras(rid):
    j = json.load(open(RES / f"{rid}.json", encoding="utf-8"))
    p = j["params"]
    P = dict(np.load(RES / f"{rid}.npz"))
    x, dx = P["x"], p["domain_length"] / p["mesh_cells"]
    gas_fim = P["p_S_g"][:, -1] > 1e-6
    pvi = np.array([a["pvi"] for a in j["amostras"]])[1:]
    harm = lambda k, m: m.sum() / (1 / k[:, m]).sum(axis=1)      # noqa: E731
    return {
        "chegada": float(pvi[np.argmax(gas_fim)]) if gas_fim.any() else None,
        "D": P["p_D"].sum(axis=1) * dx,
        "M": (P["p_phi"] * P["p_M"]).sum(axis=1) * dx,
        "omega_50": P["p_omega"][:, int(np.argmin(np.abs(x - 50.0)))],
        "k_seco": harm(P["p_kappa"], x < 3.2),
        "k_bif": harm(P["p_kappa"], (x > 5) & (x < 20)),
    }


def main():
    R = {rid: metricas(rid) for rid in RODADAS}
    confere(R)
    E = {rid: extras(rid) for rid in RODADAS}
    resumo = {}
    for rid in RODADAS:
        M, X = R[rid]["M"], E[rid]
        print(f"\n{rid}: chegada do gas PVI {X['chegada']}, {R[rid]['passos']} passos, "
              f"{R[rid]['cortes']} cortes, {R[rid]['tempo_s'] / 60:.1f} min")
        resumo[rid] = {"chegada": X["chegada"], "pvi": {}}
        for pv in PVIS:
            k = na(M, pv)
            linha = {"x_D": M["x_D"][k], "sal_ret": M["sal_ret"][k], "finos_ret": M["finos_ret"][k],
                     "finos_ader": M["finos_ader"][k], "skin_k": M["skin_k"][k], "s_sem_sal": M["s_sem_sal"][k],
                     "skin_ap": M["skin_ap"][k], "RD_ap": M["RD_ap"][k], "k_glob": M["k_glob"][k],
                     "D": X["D"][k], "M": X["M"][k], "omega_50": X["omega_50"][k], "k_seco": X["k_seco"][k],
                     "k_bif": X["k_bif"][k],
                     "sal_por_x": M["sal_ret"][k] / M["x_D"][k] if M["x_D"][k] > 0 else None}
            resumo[rid]["pvi"][f"{pv:g}"] = {c: (None if v is None else float(v)) for c, v in linha.items()}
            print(f"  PVI {pv:5.2f} | x_D {linha['x_D']:5.2f} sal {1e3 * linha['sal_ret']:6.2f}e-3 "
                  f"finos ret {linha['finos_ret']:.3f} ader {linha['finos_ader']:.3f} D {linha['D']:.3f} "
                  f"M {linha['M']:.4f} w50 {linha['omega_50']:.4f} | s {linha['skin_k']:6.2f} "
                  f"(sem sal {linha['s_sem_sal']:6.2f}) s_ap {linha['skin_ap']:6.3f} RD_ap {linha['RD_ap']:.3f} "
                  f"Kg {linha['k_glob']:.4f} k_seco {linha['k_seco']:.4f} k_bif {linha['k_bif']:.4f}")
    (RES / "variantes-resumo.json").write_text(json.dumps(resumo, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
