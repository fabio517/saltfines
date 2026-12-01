# -*- coding: utf-8 -*-
"""Reanalise do skin do caso base pedida pelos revisores cegos (rodada 1): pos-processamento, sem rodada nova.

Responde a quatro pontos dos pareceres:
  (1) mapa linear -> radial: a convencao da tese preserva distancias, nao o volume varrido. Aqui o skin e dado tambem
      no mapa que preserva o volume de poros (r^2 - r_w^2 proporcional a x);
  (2) referencia do skin aparente: alem da formacao saturada de salmoura, a mesma injecao sem dano (k = k0);
  (3) credito da dissolucao mineral: skin com e sem o poro aberto Delta;
  (4) k_rg abaixo de S_wr: o modelo o mantem em k_rg^max; aqui tambem com k_rg subindo linearmente ate 1 na rocha seca.

Caso base do artigo: R09/VISC (TC-B com sigma_ai = 0,004 e viscosidades de 0,060 e 0,798 mPa s). O argumento opcional da
linha de comando troca a rodada (por exemplo B0, o mesmo caso com as viscosidades da tese: 0,014 e 0,55).
Conferencias de consistencia: B0 reproduz R08/TCB_sai004, e o pos-processamento de B0 reproduz os numeros do draft v0.2
(0,45; -4,06; 0,37; 0,33; -0,25; 0,76). Coeficientes da literatura com o inventario de 0,04: R09/vSA040 (e R07/CP-vazao,
com as viscosidades da tese, para os numeros da tese: 78,86 e 3,219).
Saida: resultados/skin.json.  Uso: python3 skin_reanalise.py
"""
import math
import numpy as np
import comum_an as ca

AJ = ca.json.load(open(ca.R08 / "ajuste.json", encoding="utf-8"))
BS, BS_SUP = AJ["beta_a"]["valor"], AJ["beta_a"]["incerteza"]["p97.5"]
BF, BF_SUP = AJ["beta_f"]["valor"], AJ["beta_f"]["faixa"][1]
CONJ = {"ajustado": (BS, BF), "ajustado_limite_superior": (BS_SUP, BF_SUP), "so_kozeny_carman": (0.0, 0.0),
        "literatura": (1000.0, 1000.0)}       # Kamyabi et al. (2026, Table 1): 1000 para os finos e para o sal


def campos(d, i):
    return d["p_Sa"][i], d["p_Sf"][i], d["p_D"][i], d["p_lam_t"][i], d["p_S_l"][i]


def quadro(d, p, i, bs, bf):
    """Indicadores nos dois mapas, com e sem dissolucao, e com k_rg estendido."""
    x = d["x"]
    Sa, Sf, D, lt, Sl = campos(d, i)
    q = {}
    for mapa in ca.MAPAS:
        r = ca.indicadores(x, Sa, Sf, D, lt, p, bs, bf, mapa)
        r["s_sem_dissolucao"] = ca.indicadores(x, Sa, Sf, D, lt, p, bs, bf, mapa, sem_dissolucao=True)["s"]
        e = ca.indicadores(x, Sa, Sf, D, ca.lam_estendida(lt, Sl, p), p, bs, bf, mapa)
        r.update({"s_ap_krg_estendido": e["s_ap"], "s_ap_sem_dano_krg_estendido": e["s_ap_sem_dano"],
                  "dano_em_s_ap_krg_estendido": e["dano_em_s_ap"]})
        q[mapa] = r
    return q


def confere_B0(saida):
    """B0 (viscosidades da tese) = TCB_sai004 da pasta 08, e reproduz os numeros do draft v0.2."""
    d, p, am, _ = ca.carrega(ca.R09 / "B0")
    d8, p8, am8, _ = ca.carrega(ca.R08 / "TCB_sai004")
    dif = max(abs(a["skin_k"] - b["skin_k"]) for a, b in zip(am, am8))
    dif_ap = max(abs(a["skin_ap"] - b["skin_ap"]) for a, b in zip(am, am8))
    assert dif < 1e-6 and dif_ap < 1e-6, (dif, dif_ap)
    saida["assercoes"]["B0_igual_a_TCB_sai004"] = {"max_dif_s": dif, "max_dif_s_ap": dif_ap}
    c = quadro(d, p, -1, BS, BF)
    sup = quadro(d, p, -1, BS_SUP, BF_SUP)
    for nome, obt, esp, tol in (("s", c["linear"]["s"], 0.4519, 5e-4), ("s_ap", c["linear"]["s_ap"], -4.0611, 5e-4),
                                ("s_sal", c["linear"]["s_sal"], 0.3746, 5e-4), ("s_finos", c["linear"]["s_finos"], 0.3333, 5e-4),
                                ("s_dissolucao", c["linear"]["s_kc_dissolucao"], -0.2516, 5e-4),
                                ("s_limite_superior", sup["linear"]["s"], 0.7610, 5e-4)):
        assert abs(obt - esp) < tol, (nome, obt, esp)
        saida["assercoes"]["B0_linear_" + nome] = {"esperado": esp, "obtido": obt}
    saida["B0_viscosidades_da_tese_pvi10"] = {"ajustado": c, "ajustado_limite_superior": sup}


def main():
    import sys
    base = sys.argv[1] if len(sys.argv) > 1 else "VISC"
    d, p, am, _ = ca.carrega(ca.R09 / base)
    assert p["sigma_ai"] == 0.004 and p["mesh_cells"] == 1000 and abs(am[-1]["pvi"] - 10.0) < 1e-9
    x = d["x"]
    saida = {"origem_caso_base": str(ca.R09 / base), "viscosidades": {"gas": p["visc_gas"], "salmoura": p["visc_water"]},
             "coeficientes": {k: {"beta_s": v[0], "beta_f": v[1]} for k, v in CONJ.items()},
             "r_w": p["r_w"], "r_s": p["r_skin"], "assercoes": {}}
    if (ca.R09 / "B0.json").exists() and ca.bordas(x, p) is None:
        confere_B0(saida)
    # o pos-processamento reproduz as series gravadas pelo modelo (beta = 1000 e 500, mapa linear)
    for i, a in enumerate(am):
        r = ca.indicadores(x, *campos(d, i)[:4], p, 1000.0, 500.0, "linear")
        tol = 2e-5 if ca.bordas(x, p) is None else 5e-4       # malha graduada: a quadratura do pacote nas celulas largas do fim
        assert abs(r["s"] - a["skin_k"]) < tol * max(1, abs(a["skin_k"])) and abs(r["s_ap"] - a["skin_ap"]) < tol * max(1, abs(a["skin_ap"])), (i, r["s"], a["skin_k"], r["s_ap"], a["skin_ap"])
    # --- quadro em PVI = 10 --------------------------------------------------------------------------------------
    saida["pvi10"] = {nome: quadro(d, p, -1, *b) for nome, b in CONJ.items()}
    c = saida["pvi10"]["ajustado"]
    # --- frente de evaporacao e forma fechada do skin do sal -----------------------------------------------------
    Sa, Sf, D, lt, Sl = campos(d, -1)
    xD = ca.x_frente(x, Sl)
    seco = Sl < 1e-9
    plato = float(np.median(Sa[seco][1:]))             # patamar de sigma_s na regiao seca (sem a primeira celula)
    kap = float(ca.kc(np.array([p["porosidade"] - plato]), p)[0] / (1 + BS * plato))
    ff = {"x_D": xD, "celulas_secas": int(seco.sum()), "sigma_s_patamar": plato, "sigma_s_primeira_celula": float(Sa[0]),
          "k_k0_regiao_seca": kap, "k0_k_menos_1": 1 / kap - 1}
    for mapa in ca.MAPAS:
        rD = float(ca.raio(xD, p, mapa))
        ff[mapa] = {"r_D": rD, "r_D_sobre_r_w": rD / p["r_w"], "ln_rD_rw": math.log(rD / p["r_w"]),
                    "s_sal_forma_fechada": (1 / kap - 1) * math.log(rD / p["r_w"]), "s_sal_simulado": c[mapa]["s_sal"],
                    "peso_da_primeira_celula": float(ca.pesos(x, p, mapa)[0] / math.log(p["r_skin"] / p["r_w"])),
                    "s_sal_dominio_todo_seco": (1 / kap - 1) * math.log(p["r_skin"] / p["r_w"])}
    saida["frente_e_forma_fechada"] = ff
    # mobilidades de referencia
    lam0 = p["krw_max"] / p["visc_water"]
    saida["mobilidades"] = {"lam0": lam0, "lam_seca_modelo": p["krg_max"] / p["visc_gas"], "lam_seca_krg_1": 1 / p["visc_gas"],
                            "lam0_sobre_lam_seca_modelo": lam0 * p["visc_gas"] / p["krg_max"],
                            "lam0_sobre_lam_media": float(np.sum(lam0 / lt * ca.larguras(x, p)) / p["domain_length"]), "lam_t_saida": float(lt[-1]),
                            "lam0_sobre_lam_na_frente": float(lam0 / lt[int(np.argmax(Sl >= 0.30)) + 5])}
    # --- series no tempo (conjunto ajustado e limites) -------------------------------------------------------------
    ser = {"pvi": [a["pvi"] for a in am], "x_D": []}
    chaves = ("s", "s_sal", "s_finos", "s_kc_dissolucao", "s_ap", "s_ap_sem_dano", "dano_em_s_ap", "J_linear", "J_linear_sem_dano")
    for nome in ("ajustado", "ajustado_limite_superior", "so_kozeny_carman", "literatura"):
        for mapa in ca.MAPAS:
            for k in chaves:
                ser[f"{nome}|{mapa}|{k}"] = []
    for mapa in ca.MAPAS:
        ser[f"ajustado|{mapa}|s_ap_krg_estendido"], ser[f"ajustado|{mapa}|s_ap_sem_dano_krg_estendido"] = [], []
    for i in range(len(am)):
        Sa, Sf, D, lt, Sl = campos(d, i)
        ser["x_D"].append(ca.x_frente(x, Sl))
        for mapa in ca.MAPAS:
            e = ca.indicadores(x, Sa, Sf, D, ca.lam_estendida(lt, Sl, p), p, *CONJ["ajustado"], mapa)
            ser[f"ajustado|{mapa}|s_ap_krg_estendido"].append(e["s_ap"])
            ser[f"ajustado|{mapa}|s_ap_sem_dano_krg_estendido"].append(e["s_ap_sem_dano"])
        for nome in ("ajustado", "ajustado_limite_superior", "so_kozeny_carman", "literatura"):
            for mapa in ca.MAPAS:
                r = ca.indicadores(x, Sa, Sf, D, lt, p, *CONJ[nome], mapa)
                for k in chaves:
                    ser[f"{nome}|{mapa}|{k}"].append(r[k])
    saida["series"] = ser
    # velocidade da frente (ajuste linear em PVI 7 a 10, como a tese) e posicao
    pv, xd = np.array(ser["pvi"]), np.array(ser["x_D"])
    sel = pv >= 7.0 - 1e-9
    saida["frente_e_forma_fechada"]["v_D_por_PVI_7a10"] = float(np.polyfit(pv[sel], xd[sel], 1)[0])
    sel = (pv >= 1.0 - 1e-9) & (pv <= 4.0 + 1e-9)
    saida["frente_e_forma_fechada"]["v_D_por_PVI_1a4"] = float(np.polyfit(pv[sel], xd[sel], 1)[0])
    saida["frente_e_forma_fechada"]["v_D_media_0a10"] = xD / 10.0
    # --- coeficientes da literatura com o inventario de 0,04 -------------------------------------------------------
    d7, p7, am7, _ = ca.carrega(ca.R07 / "CP-vazao")           # viscosidades da tese: reproduz 78,86 e 3,219
    assert p7["sigma_ai"] == 0.04
    tese = quadro(d7, p7, -1, 1000.0, 500.0)
    assert abs(tese["linear"]["s"] - 78.857) < 5e-3 and abs(tese["linear"]["s_ap"] - 3.2189) < 5e-4
    saida["tese_sigma_ai_004_literatura_pvi10"] = tese
    if (ca.R09 / "vSA040.json").exists() and base == "VISC":
        d4, p4, am4, _ = ca.carrega(ca.R09 / "vSA040")
        assert p4["sigma_ai"] == 0.04 and p4["visc_gas"] == p["visc_gas"]
        saida["sigma_ai_004_literatura_pvi10"] = quadro(d4, p4, -1, *CONJ["literatura"])
        saida["sigma_ai_004_ajustado_pvi10"] = quadro(d4, p4, -1, BS, BF)
        ser4 = {"pvi": [a["pvi"] for a in am4]}
        for mapa in ca.MAPAS:
            for k in ("s", "s_ap", "s_ap_sem_dano"):
                ser4[f"literatura|{mapa}|{k}"] = [ca.indicadores(d4["x"], *campos(d4, i)[:4], p4, *CONJ["literatura"], mapa)[k] for i in range(len(am4))]
        saida["series_sigma_ai_004"] = ser4
        saida["x_D_sigma_ai_004"] = ca.x_frente(d4["x"], d4["p_S_l"][-1])
    saida["malha"] = "uniforme em x" if ca.bordas(x, p) is None else "uniforme em ln r (mapa de volume)"
    ca.grava("skin.json" if ca.bordas(x, p) is None else "skin_graduada.json", saida)
    # resumo no terminal
    print(f"x_D = {xD:.3f}; patamar sigma_s = {plato:.5f}; k/k0 seco = {kap:.4f}; v_D(7-10) = {saida['frente_e_forma_fechada']['v_D_por_PVI_7a10']:.4f}")
    for mapa in ca.MAPAS:
        f = ff[mapa]
        print(f"  {mapa:6s} r_D/r_w = {f['r_D_sobre_r_w']:.2f}  s_sal fechado = {f['s_sal_forma_fechada']:.3f}  simulado = {f['s_sal_simulado']:.3f}  "
              f"1a celula = {100 * f['peso_da_primeira_celula']:.1f} % do peso; todo seco: {f['s_sal_dominio_todo_seco']:.2f}")
    print(f"{'conjunto':26s} mapa    s      sal    finos  diss   s/ diss | s_ap    sem dano  dano   | krg est: s_ap  sem dano  dano | J_lin  J_lin0")
    for nome in CONJ:
        for mapa in ca.MAPAS:
            r = saida["pvi10"][nome][mapa]
            print(f"{nome:26s} {mapa:6s} {r['s']:6.3f} {r['s_sal']:6.3f} {r['s_finos']:6.3f} {r['s_kc_dissolucao']:+.3f} {r['s_sem_dissolucao']:6.3f} | "
                  f"{r['s_ap']:7.3f} {r['s_ap_sem_dano']:7.3f} {r['dano_em_s_ap']:6.3f} | {r['s_ap_krg_estendido']:7.3f} {r['s_ap_sem_dano_krg_estendido']:7.3f} "
                  f"{r['dano_em_s_ap_krg_estendido']:6.3f} | {r['J_linear']:.4f} {r['J_linear_sem_dano']:.4f}")
    r = saida["pvi10"]["ajustado"]["linear"]
    print(f"forma afim (linear): s_ap = {r['ap_a']:.4f} + {r['ap_b_s']:.5f} beta_s + {r['ap_b_f']:.5f} beta_f ; s = {r['s_kc']:.4f} + {r['s_b_s']:.5f} beta_s + {r['s_b_f']:.5f} beta_f")
    r = saida["pvi10"]["ajustado"]["volume"]
    print(f"forma afim (volume): s_ap = {r['ap_a']:.4f} + {r['ap_b_s']:.5f} beta_s + {r['ap_b_f']:.5f} beta_f ; s = {r['s_kc']:.4f} + {r['s_b_s']:.5f} beta_s + {r['s_b_f']:.5f} beta_f")
    for nome in ("sigma_ai_004_literatura_pvi10", "tese_sigma_ai_004_literatura_pvi10"):
        if nome in saida:
            for mapa in ca.MAPAS:
                r = saida[nome][mapa]
                print(f"{nome:36s} {mapa:6s} s = {r['s']:.2f} (sal {r['s_sal']:.2f}, finos {r['s_finos']:.2f}) s_ap = {r['s_ap']:.3f} sem dano {r['s_ap_sem_dano']:.3f} dano {r['dano_em_s_ap']:.3f}")


if __name__ == "__main__":
    main()
