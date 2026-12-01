"""Consequencia dos beta ajustados no caso base TC-B (1000 celulas, 10 PVI), calculada a posteriori.

Os beta nao realimentam o escoamento (gas_damage_split = 0), entao o skin, o skin aparente, K_glob, RD e RD_ap de
qualquer par (beta_s, beta_f) saem dos perfis salvos de sigma_s, sigma_f, D e lambda_t. Duas rodadas de origem:

  sigma_ai = 0,04   07_validacao_saltfines/caso_consistente/resultados/CP-vazao.{npz,json}   (TC-B da tese)
  sigma_ai = 0,004  resultados/TCB_sai004.{npz,json}  (06_roda_caso_base.py: TC-B com o inventario de finos que o
                    ponto de 0 ppm de Yusof admite; so sigma_ai muda)

Em cada rodada o script primeiro reproduz, com assercao, as series gravadas pelo proprio modelo com beta_s = 1000 e
beta_f = 500 (na da tese: s = 78,86 e s_ap = 3,219 em PVI 10). So depois troca os beta.

Reparticao do skin (exata, soma s):
  s = [KC so sal] + [KC so finos] + [KC so dissolucao] + [nao aditividade do KC] + [bloqueio sal] + [bloqueio finos]
  KC so X = int (1/KC(phi0 - sigma_X) - 1) w dr;  bloqueio X = int beta_X sigma_X / KC(phi) w dr.
  "sal total" = KC so sal + bloqueio sal;  "finos total" = KC so finos + bloqueio finos.

Uso: python 04_caso_base.py   ->  resultados/caso_base_beta.json   (formato descrito no LEIAME.md)
"""
import json, math
import numpy as np
import comum8 as c8

TOL = 2e-5      # quadratura do peso radial: o modelo integra numericamente, aqui o peso e exato por celula
ORIGENS = {"TCB": c8.PASTA07 + "/caso_consistente/resultados/CP-vazao", "TCB_sai004": c8.RES + "/TCB_sai004"}
SERIES = ("s", "s_ap", "K_glob", "RD", "RD_ap", "s_kc_sal", "s_kc_finos", "s_kc_dissolucao", "s_kc_nao_aditivo",
          "s_bloqueio_sal", "s_bloqueio_finos", "s_kozeny_carman", "s_sal_total", "s_finos_total")

def indicadores(x, Sa, Sf, D, lam_t, p, ba, bf):
    """Mesmas expressoes de saltfines/observables.py, em DG0 (soma de celulas)."""
    phi0, L = p["porosidade"], p["domain_length"]
    dx = L / len(x)
    kcf = lambda phi: (np.maximum(phi, p["phi_min_ratio"] * phi0) / phi0) ** p["n_kc"] * ((1 - phi0) / (1 - np.maximum(phi, p["phi_min_ratio"] * phi0))) ** 2
    phi = np.maximum(phi0 + D - Sa - Sf, p["phi_min_ratio"] * phi0)
    kc = kcf(phi)
    kappa = kc / (1.0 + ba * Sa + bf * Sf)
    incl = (p["r_skin"] - p["r_w"]) / L
    # peso radial integrado em cada celula (exato): int w_r dx = ln[(r_w + incl x_d)/(r_w + incl x_e)]
    w = np.log((p["r_w"] + incl * (x + dx / 2)) / (p["r_w"] + incl * (x - dx / 2))) / dx
    I = lambda f: float(np.sum(f * w) * dx)
    lam0 = p["krw_max"] / p["visc_water"]
    geo = math.log(p["r_e"] / p["r_w"]) - 0.75
    r = {"s": I(1 / kappa - 1), "s_ap": I(lam0 / (kappa * lam_t) - 1), "K_glob": float(len(x) / np.sum(1 / kappa)),
         "s_kozeny_carman": I(1 / kc - 1), "s_kc_sal": I(1 / kcf(phi0 - Sa) - 1), "s_kc_finos": I(1 / kcf(phi0 - Sf) - 1),
         "s_kc_dissolucao": I(1 / kcf(phi0 + D) - 1), "s_bloqueio_sal": I(ba * Sa / kc), "s_bloqueio_finos": I(bf * Sf / kc)}
    r["s_kc_nao_aditivo"] = r["s_kozeny_carman"] - r["s_kc_sal"] - r["s_kc_finos"] - r["s_kc_dissolucao"]
    r["s_sal_total"] = r["s_kc_sal"] + r["s_bloqueio_sal"]
    r["s_finos_total"] = r["s_kc_finos"] + r["s_bloqueio_finos"]
    r["RD"], r["RD_ap"] = 1 + r["s"] / geo, 1 + r["s_ap"] / geo
    assert abs(r["s_sal_total"] + r["s_finos_total"] + r["s_kc_dissolucao"] + r["s_kc_nao_aditivo"] - r["s"]) < 1e-9 * max(1.0, abs(r["s"]))
    r["phi"], r["kappa"] = phi, kappa
    return r

def processa(origem, conjuntos, saida):
    d = np.load(ORIGENS[origem] + ".npz")
    j = json.load(open(ORIGENS[origem] + ".json"))
    p = j["params"]
    am = [a for a in j["amostras"] if a["t"] > 0]          # CP-vazao.json traz tambem a amostra t = 0; o .npz, nao
    x = d["x"]
    assert len(am) == d["p_Sa"].shape[0] == 210 and p["mesh_cells"] == 1000
    assert np.allclose([a["t"] for a in am], d["amostra_t"], rtol=0, atol=1e-9)
    assert p["beta_a"] == 1000.0 and p["beta_f"] == 500.0 and p["gas_damage_split"] == 0.0
    saida["origens"][origem] = {"campos": ORIGENS[origem] + ".npz", "series_do_modelo": ORIGENS[origem] + ".json",
                                "sigma_ai": p["sigma_ai"], "saltfines": j.get("saltfines"), "params": p}
    # reproduz as series gravadas pelo modelo (beta_s = 1000, beta_f = 500) antes de trocar os beta
    for i, a in enumerate(am):
        r = indicadores(x, d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], d["p_lam_t"][i], p, 1000.0, 500.0)
        assert abs(r["s"] - a["skin_k"]) < TOL * max(1, abs(a["skin_k"])), (origem, i, r["s"], a["skin_k"])
        assert abs(r["s_ap"] - a["skin_ap"]) < TOL * max(1, abs(a["skin_ap"])), (origem, i, r["s_ap"], a["skin_ap"])
        assert abs(r["K_glob"] / a["k_glob"] - 1) < 1e-6
    saida["assercoes"][f"serie_reproduzida_{origem}"] = {"obtido_s_pvi10": r["s"], "modelo_s_pvi10": am[-1]["skin_k"],
        "obtido_s_ap_pvi10": r["s_ap"], "modelo_s_ap_pvi10": am[-1]["skin_ap"],
        "nota": "skin_k e skin_ap das 210 amostras a 2e-5 e k_glob a 1e-6, com beta_s = 1000 e beta_f = 500"}
    for nome, b in conjuntos.items():
        ser = {k: [] for k in ("pvi",) + SERIES}
        for i, a in enumerate(am):
            r = indicadores(x, d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], d["p_lam_t"][i], p, b["beta_a"], b["beta_f"])
            ser["pvi"].append(a["pvi"])
            for k in SERIES:
                ser[k].append(r[k])
        assert abs(ser["pvi"][-1] - 10.0) < 1e-9
        saida["conjuntos"][nome] = {**b, "sigma_ai": p["sigma_ai"], "origem": origem, "series": ser,
            "pvi10": {k: ser[k][-1] for k in SERIES},
            "perfis_pvi10": {"x": x.tolist(), "phi": r["phi"].tolist(), "sigma_s": d["p_Sa"][-1].tolist(),
                             "sigma_f": d["p_Sf"][-1].tolist(), "k_k0": r["kappa"].tolist()}}

def main():
    aj = c8.le("ajuste.json")
    bs, inc = aj["beta_a"]["valor"], aj["beta_a"]["incerteza"]
    bf, bf_hi = aj["beta_f"]["valor"], aj["beta_f"]["faixa"][1]
    assert abs(aj["beta_f"]["sigma_ai_usado"] - 0.004) < 1e-12
    saida = {"formato": "ver LEIAME.md, secao 9", "origens": {}, "conjuntos": {}, "assercoes": {}}
    processa("TCB", {
        "tese": {"beta_a": 1000.0, "beta_f": 500.0, "nota": "sigma_ai = 0,04. Valores provisorios da tese (ordens de grandeza)"},
        "ajustado": {"beta_a": bs, "beta_f": 0.0,
                     "nota": "sigma_ai = 0,04. beta_s ajustado ao composto de Rostami; beta_f = 0 e um PISO, nao um ajuste: com este "
                             "inventario o dano so por Kozeny-Carman ja excede o ponto de 0 ppm de Yusof. Inventario rejeitado pelo dado"},
        "nulo": {"beta_a": 0.0, "beta_f": 0.0, "nota": "sigma_ai = 0,04. Modelo nulo: so Kozeny-Carman"},
        "ajustado_p97.5": {"beta_a": inc["p97.5"], "beta_f": 0.0, "nota": "sigma_ai = 0,04. Extremo superior (97,5 %) de beta_s"},
        "beta_s_ajustado_beta_f_tese": {"beta_a": bs, "beta_f": 500.0, "nota": "sigma_ai = 0,04. So o beta_s trocado: isola o efeito do sal"},
        "beta_s_ajustado_beta_f_inventario_reduzido": {"beta_a": bs, "beta_f": bf,
                     "nota": "sigma_ai = 0,04 com beta_f obtido para sigma_ai = 0,004: INCONSISTENTE, mantido so para rastreio. "
                             "Use `consistente`"},
    }, saida)
    processa("TCB_sai004", {
        "consistente": {"beta_a": bs, "beta_f": bf,
                        "nota": "sigma_ai = 0,004. Par ajustado com o mesmo inventario: beta_s do composto de Rostami e beta_f do ponto "
                                "de 0 ppm de Yusof (obtido com sigma_ai = 0,004)"},
        "consistente_p97.5": {"beta_a": inc["p97.5"], "beta_f": bf_hi,
                              "nota": "sigma_ai = 0,004. Extremos superiores: beta_s a 97,5 % e beta_f para RIC + 2 pontos"},
        "nulo_inventario_reduzido": {"beta_a": 0.0, "beta_f": 0.0, "nota": "sigma_ai = 0,004. Modelo nulo: so Kozeny-Carman"},
        "tese_inventario_reduzido": {"beta_a": 1000.0, "beta_f": 500.0, "nota": "sigma_ai = 0,004 com os beta da tese; so para comparacao"},
    }, saida)
    C = saida["conjuntos"]
    t, a, c = C["tese"]["pvi10"], C["ajustado"]["pvi10"], C["consistente"]["pvi10"]
    # numeros da tese no caso base (PVI 10): s = 78,86 e s_ap = 3,219
    assert abs(t["s"] - 78.86) < 0.005, t["s"]
    assert abs(t["s_ap"] - 3.219) < 0.0005, t["s_ap"]
    saida["assercoes"].update({
        "s_tese_pvi10": {"esperado": 78.86, "obtido": t["s"], "tol": 0.005},
        "s_ap_tese_pvi10": {"esperado": 3.219, "obtido": t["s_ap"], "tol": 0.0005,
                            "nota": "CP-vazao (Secao 3.3 da tese): 3,219; a tabela de convergencia traz 3,220 na rodada CV-N1000"}})
    # numeros que vao ao artigo
    def confere(nome, valor, esperado, tol):
        assert abs(valor - esperado) <= tol, f"{nome}: {valor!r} fora de {esperado} +- {tol}"
        saida["assercoes"][nome] = {"esperado": esperado, "obtido": valor, "tol": tol}
    confere("ajustado_s", a["s"], 1.46, 0.01)
    confere("ajustado_s_ap", a["s_ap"], -3.98, 0.01)
    confere("ajustado_fracao_do_sal_em_s", a["s_sal_total"] / a["s"], FR_SAL_AJ, 0.01)
    confere("consistente_s", c["s"], S_CONS, 0.01)
    confere("consistente_s_ap", c["s_ap"], SAP_CONS, 0.01)
    confere("consistente_sal_total", c["s_sal_total"], SAL_CONS, 0.01)
    confere("consistente_finos_total", c["s_finos_total"], FIN_CONS, 0.01)
    c8.grava("caso_base_beta.json", saida)
    print(f"{'conjunto':44s} sig_ai  b_s    b_f     s      s_ap    Kglob  RD     RD_ap | KCsal KCfin KCdis naoad blSal blFin | salTot finTot")
    for n, cj in C.items():
        q = cj["pvi10"]
        print(f"{n:44s} {cj['sigma_ai']:<6g} {cj['beta_a']:<6.4g} {cj['beta_f']:<6.4g} {q['s']:7.3f} {q['s_ap']:7.3f} {q['K_glob']:.4f} {q['RD']:6.3f} {q['RD_ap']:.4f} | "
              f"{q['s_kc_sal']:.3f} {q['s_kc_finos']:.3f} {q['s_kc_dissolucao']:+.3f} {q['s_kc_nao_aditivo']:+.3f} {q['s_bloqueio_sal']:.3f} {q['s_bloqueio_finos']:.3f} | "
              f"{q['s_sal_total']:.3f} {q['s_finos_total']:.3f}")

# valores esperados das assercoes (LEIAME, secao 9)
FR_SAL_AJ, S_CONS, SAP_CONS, SAL_CONS, FIN_CONS = 0.31, 0.45, -4.06, 0.37, 0.33

if __name__ == "__main__":
    main()
