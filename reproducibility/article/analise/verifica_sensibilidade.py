# -*- coding: utf-8 -*-
"""Verificacao e sensibilidade do caso base do artigo, a partir das rodadas de 09_revisao_artigo (revisao cega, rodada 1).

Caso base do artigo: rodada VISC (TC-B com sigma_ai = 0,004 e as viscosidades da rodada de calibracao, 0,060 e
0,798 mPa s, que sao as do estado de 50 C e 15 MPa). Variacoes de um parametro em torno dele: rodadas "v...".

Para cada rodada, em PVI = 10:
  frente de evaporacao x_D (S_l = 0,30) e sua velocidade (ajuste em PVI 7 a 10 e em 1 a 4);
  estado quatro celulas a frente da frente e a velocidade de Rankine-Hugoniot do CO2 com esse estado;
  patamar de sal retido e o valor que o balanco de sal atraves da frente da (sal da salmoura a frente);
  pico de finos retidos, porosidade minima, fracao dos finos retidos dentro da regiao seca;
  skin, parcelas e skin aparente do conjunto ajustado nos dois mapas; defeito do balanco de agua.
No deslocamento (PVI 0,04 a 0,24): posicao do choque (S_g = metade do valor atras dele) e sua velocidade, comparada com a
tangente de Welge do fluxo fracionario do modelo; altura do pulso de finos suspensos.

Saida: resultados/verificacao_sensibilidade.json.  Uso: python verifica_sensibilidade.py
"""
import math
import numpy as np
import comum_an as ca

AJ = ca.json.load(open(ca.R08 / "ajuste.json", encoding="utf-8"))
BS, BF = AJ["beta_a"]["valor"], AJ["beta_f"]["valor"]
import sys
BASE = sys.argv[1] if len(sys.argv) > 1 else "VISC"
ORDEM = ("VISC", "vN500", "vN2000", "vDT001", "vDT0005", "vG500", "vG1000", "vG2000", "vG1000DT001", "vG1000TS002", "vX050", "vX000", "vB173", "vLF01", "vLF25", "vBL00", "vBL20",
         "vTM002", "vTM05", "vTS002", "vSA001", "vSA002", "vSA008", "vSA040", "vCE0", "B0")


def cheio(d, pvi):
    i = int(np.argmin(np.abs(d["cheio_pvi"] - pvi)))
    assert abs(d["cheio_pvi"][i] - pvi) < 1e-9
    return {k[2:]: d[k][i] for k in d.files if k.startswith("c_")}


def welge(p):
    """Choque de Buckley-Leverett do modelo (fluxo de CO2 contra CO2 total, q = 1): tangente a partir do estado inicial."""
    S = np.linspace(1e-4, 1 - p["s_wr"], 200001)                 # saturacao de gas normalizada, regiao bifasica movel
    Se = np.clip((S - p["s_gr"]) / (1 - p["s_gr"] - p["s_wr"]), 0, 1)
    krg, krw = p["krg_max"] * Se ** p["n_g"], p["krw_max"] * (1 - Se) ** p["n_w"]
    f = (krg / p["visc_gas"]) / (krg / p["visc_gas"] + krw / p["visc_water"])
    C = S * (1 - p["c_w"]) + (1 - S) * p["c_g"]
    F = f * (1 - p["c_w"]) + (1 - f) * p["c_g"]
    i = int(np.argmax(F / C))
    return {"S_g_choque": float(S[i]), "f_choque": float(f[i]), "velocidade_por_PVI": float(F[i] / C[i] * p["domain_length"]),
            "chegada_PVI": float(C[i] / F[i])}


def frente_tangente(p):
    """Frente de evaporacao analitica: choque entre o estado seco (so gas e sal retido) e o estado bifasico em que a
    velocidade do choque, dada pelo balanco de CO2 com o sal contado no volume de cristal, e minima (tangencia).
    v = (1 - F) / [S_l (1 - c_g - omega) + (1 - S_l) c_w], com F o fluxo de CO2 e omega a salinidade bifasica."""
    cw, cg = p["c_w"], p["c_g"]
    om = p["omega_0"] * (1 - cw - cg) / (1 - cw)
    Sl = np.linspace(p["s_wr"] * 0.9, 0.80, 400001)
    Se = np.clip((1 - Sl - p["s_gr"]) / (1 - p["s_gr"] - p["s_wr"]), 0, 1)
    krg, krw = p["krg_max"] * Se ** p["n_g"], p["krw_max"] * (1 - Se) ** p["n_w"]
    f = (krg / p["visc_gas"]) / (krg / p["visc_gas"] + krw / p["visc_water"])
    F = f * (1 - cw) + (1 - f) * cg
    v = (1 - F) / (Sl * (1 - cg - om) + (1 - Sl) * cw)
    i = int(np.argmin(v))
    # sal retido atras da frente: balanco de sal atraves do choque, com a salmoura a frente ainda movel (auditoria da
    # versao final, item 1): v (S_l om - sigma_s/phi_0) = (1 - f) om
    return {"S_l": float(Sl[i]), "v_D_por_PVI": float(v[i] * p["domain_length"]),
            "sigma_s": float(p["porosidade"] * om * (Sl[i] - (1 - f[i]) / v[i])),
            "sigma_s_sem_fluxo_de_salmoura": float(p["porosidade"] * Sl[i] * om), "um_menos_f": float(1 - f[i]),
            "omega_bifasica": float(om)}


def analisa(rid):
    d, p, am, j = ca.carrega(ca.R09 / rid)
    x, L, phi0 = d["x"], p["domain_length"], p["porosidade"]
    dx = ca.larguras(x, p)                                        # largura de cada celula (malha uniforme ou graduada)
    pv = np.array([a["pvi"] for a in am])
    xD = np.array([ca.x_frente(x, d["p_S_l"][i]) for i in range(len(am))])
    aj = lambda a, b: float(np.polyfit(pv[(pv >= a - 1e-9) & (pv <= b + 1e-9)], xD[(pv >= a - 1e-9) & (pv <= b + 1e-9)], 1)[0])
    c = cheio(d, 10.0)
    Sl = c["S_l"]
    i0 = int(np.argmax(Sl >= 0.30))
    ka = min(i0 + 4, len(x) - 1)                                  # estado a frente (como analisa_tc.estado_a_frente)
    kb = max(i0 - 6, 1)                                           # celula seca atras da frente
    seco = Sl < 1e-9
    F_a = c["f"][ka] * (1 - c["w_g"][ka]) + (1 - c["f"][ka]) * c["chi"][ka]
    F_b = c["f"][kb] * (1 - c["w_g"][kb]) + (1 - c["f"][kb]) * c["chi"][kb]
    v_rh = phi0 * L * (F_b - F_a) / (c["phi"][kb] * c["C"][kb] - c["phi"][ka] * c["C"][ka])
    plato = float(np.median(c["Sa"][seco][1:])) if seco.sum() > 2 else float("nan")
    r = {"id": rid, "difere_do_centro": j.get("difere_do_centro", j.get("difere_de_B0")), "celulas": int(len(x)), "dt_max": p["dt_max"],
         "passos": j["passos"], "cortes": j["cortes"], "tempo_s": j["tempo_s"],
         "x_D": float(xD[-1]), "v_D_7a10": aj(7, 10), "v_D_1a4": aj(1, 4), "v_D_media": float(xD[-1] / 10),
         "estado_a_frente": {k: float(c[k][ka]) for k in ("S_l", "S_g", "Y", "A", "omega", "phi", "C", "f", "psi_l", "Sf", "P", "N", "D")},
         "x_estado_a_frente": float(x[ka]), "v_RH_CO2": float(v_rh),
         "sigma_s_patamar": plato, "sigma_s_primeira_celula": float(c["Sa"][0]),
         "sigma_s_RH": float(c["phi"][ka] * (c["Y"][ka] + c["A"][ka]) + c["Sa"][ka]),
         "teto_celula_fechada": phi0 * p["s_wr"] * p["omega_0"] * (1 - p["c_g"]),
         "omega_sobre_cs_a_frente": float(c["omega"][ka] / p["c_s"]), "omega_bifasica_referencia_sobre_cs": p["omega_0"] * (1 - p["c_w"] - p["c_g"]) / (1 - p["c_w"]) / p["c_s"],
         "sigma_f_max": float(c["Sf"].max()), "x_sigma_f_max": float(x[int(np.argmax(c["Sf"]))]), "sigma_f_longe": float(np.median(c["Sf"][x > 0.5 * L])),
         "sigma_f_medio_regiao_seca": float(c["Sf"][seco].mean()) if seco.any() else float("nan"),
         "finos_retidos_total": float((c["Sf"] * dx).sum()), "fracao_dos_finos_retidos_na_regiao_seca": float((c["Sf"] * dx)[seco].sum() / (c["Sf"] * dx).sum()) if c["Sf"].sum() > 0 else float("nan"),
         "inventario_total_de_finos_max": float((c["Sf"] + c["N"] + c["phi"] * c["P"]).max()),
         "phi_min": float(c["phi"].min()), "x_phi_min": float(x[int(np.argmin(c["phi"]))]), "Delta_max": float(c["D"].max()),
         "captura_de_finos_em_celulas_com_sal": float((c["Sf"] * dx)[c["Sa"] > 1e-12].sum() / (c["Sf"] * dx).sum()) if c["Sf"].sum() > 0 else float("nan"),
         "cristais_suspensos_max": float(max(d["c_A"].max(), 0.0)),
         "S_l_no_inicio_da_cristalizacao": None,
         "water_err": am[-1]["water_err"], "salt_err": am[-1]["salt_err"], "fines_err": am[-1]["fines_err"],
         "welge": welge(p), "frente_tangente": frente_tangente(p), "malha": "uniforme em x" if ca.bordas(x, p) is None else "uniforme em ln r (mapa de volume)",
         "dx_min": float(dx.min()), "dx_max": float(dx.max()),
         "peso_primeira_celula_volume": float(ca.pesos(x, p, "volume")[0] / math.log(p["r_skin"] / p["r_w"]))}
    cc = cheio(d, 0.24)                                           # finos retidos atras do pulso, no fim do deslocamento
    meio = (x > 20.0) & (x < 60.0)
    r["sigma_f_atras_do_pulso_pvi024"] = [float(cc["Sf"][meio].min()), float(cc["Sf"][meio].max())]
    # parcelas do defeito de agua: poro aberto pela dissolucao (+) e volume dos finos que deixaram a parede (-), sobre a agua inicial
    W0 = phi0 * L * (1 - p["omega_0"])                           # agua inicial, a mesma do water_err: a salmoura inicial tem omega_0 de sal em volume e nenhum CO2
    r["defeito_parcelas"] = {"poro_aberto": float((c["D"] * dx).sum() / W0),
                             "finos_destacados": -float(((p["sigma_ai"] - c["N"]) * dx).sum() / W0),
                             "finos_gerados_pela_dissolucao_em_suspensao_ou_retidos": -float((((c["Sf"] + c["phi"] * c["P"]) - (p["sigma_ai"] - c["N"])) * dx).sum() / W0)}
    # skin do conjunto ajustado nos dois mapas
    i = len(am) - 1
    for mapa in ca.MAPAS:
        q = ca.indicadores(x, d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], d["p_lam_t"][i], p, BS, BF, mapa)
        e = ca.indicadores(x, d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], ca.lam_estendida(d["p_lam_t"][i], d["p_S_l"][i], p), p, BS, BF, mapa)
        r[mapa] = {k: q[k] for k in ("s", "s_sal", "s_finos", "s_kc_dissolucao", "s_ap", "s_ap_sem_dano", "dano_em_s_ap", "J_linear", "J_linear_sem_dano")}
        r[mapa]["s_sem_dissolucao"] = ca.indicadores(x, d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], d["p_lam_t"][i], p, BS, BF, mapa, sem_dissolucao=True)["s"]
        r[mapa]["s_ap_krg_estendido"] = e["s_ap"]
    # deslocamento: choque e pulso de finos
    des = []
    for pvi in (0.04, 0.08, 0.12, 0.16, 0.20, 0.24):
        cc = cheio(d, pvi)
        Sg = cc["S_g"]
        meio = 0.5 * r["welge"]["S_g_choque"]                 # metade da saturacao do choque de Welge
        acima = np.nonzero(Sg >= meio)[0]
        k = int(acima[-1]) + 1 if acima.size else 0            # primeira celula a frente do choque
        xf = float(x[k - 1] + (meio - Sg[k - 1]) * (x[k] - x[k - 1]) / (Sg[k] - Sg[k - 1])) if 0 < k < len(x) else float("nan")
        des.append({"pvi": pvi, "x_choque": xf, "c_f_max": float(cc["P"].max()), "sigma_f_max": float(cc["Sf"].max()), "S_g_atras_do_choque": float(Sg[max(k - 5, 0)])})
    r["deslocamento"] = des
    xs, ps = np.array([q["x_choque"] for q in des]), np.array([q["pvi"] for q in des])
    ok = np.isfinite(xs)
    r["v_choque_simulada"] = float(np.polyfit(ps[ok], xs[ok], 1)[0]) if ok.sum() >= 3 else float("nan")
    r["c_f_pulso"] = float(np.median([q["c_f_max"] for q in des]))
    return r


def main():
    feitas = [r for r in ORDEM if (ca.R09 / f"{r}.json").exists()]
    faltam = [r for r in ORDEM if r not in feitas]
    R = {rid: analisa(rid) for rid in feitas}
    ca.grava("verificacao_sensibilidade.json", {"beta_s": BS, "beta_f": BF, "base": BASE, "faltam": faltam, "rodadas": R})
    print("faltam:", faltam)
    print(f"{'id':8s} {'muda':34s} {'x_D':>6s} {'v7-10':>6s} {'v_RH':>6s} {'sig_s':>7s} {'s_RH':>7s} {'sf_max':>7s} {'x_sf':>5s} {'phi_min':>7s} {'agua%':>6s} | {'s_lin':>6s} {'s_vol':>6s} {'sal_v':>6s} {'fin_v':>6s} {'dis_v':>6s} | {'sap_l':>6s} {'sap0_l':>6s} {'dano_l':>6s} | choque {'sim':>6s} {'Welge':>6s} cf")
    for rid, r in R.items():
        l, v = r["linear"], r["volume"]
        print(f"{rid:8s} {str(r['difere_do_centro'])[:34]:34s} {r['x_D']:6.3f} {r['v_D_7a10']:6.4f} {r['v_RH_CO2']:6.4f} {r['sigma_s_patamar']:7.5f} {r['sigma_s_RH']:7.5f} "
              f"{r['sigma_f_max']:7.5f} {r['x_sigma_f_max']:5.2f} {r['phi_min']:7.4f} {100 * r['water_err']:6.2f} | {l['s']:6.3f} {v['s']:6.3f} {v['s_sal']:6.3f} {v['s_finos']:6.3f} {v['s_kc_dissolucao']:6.3f} | "
              f"{l['s_ap']:6.3f} {l['s_ap_sem_dano']:6.3f} {l['dano_em_s_ap']:6.3f} | {r['v_choque_simulada']:6.1f} {r['welge']['velocidade_por_PVI']:6.1f} {r['c_f_pulso']:.4f}")


if __name__ == "__main__":
    main()
