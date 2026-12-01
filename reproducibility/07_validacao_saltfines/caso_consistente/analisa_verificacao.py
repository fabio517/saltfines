# -*- coding: utf-8 -*-
"""Verificacao do caso base consistente (TC-B) para a Secao 3.2 da dissertacao.

Le as rodadas de resultados/ (roda_tc.py; rodadas VK, VR e VT de lanca_tc.sh) e grava
resultados/verificacao_tc.json e resultados/verificacao_tc.md. Rodadas ausentes sao puladas,
de modo que o script pode ser rodado enquanto as mais longas terminam.

  1. identidade do flash com as constantes do caso padrao (funcao do pacote)
  2. balancos de sal, finos e agua do TC-B (1000 celulas, 10 PVI) em todas as amostras, e a
     variacao liquida de poro contra o defeito de agua
  3. limite tau_s -> 0 em 10 PVI: VK-tau{2,0.5,0.1,0.02} e o proprio TC-B (tau_s = 0,2)
  4. refino conjunto a Courant constante: VR-base e VR-lento (150/300/600 celulas, dt = 8/N) e o
     caso base (1000/2000/4000 celulas, dt = 20/N), K_glob e skin em 10 PVI e em 1, 3 e 5 PVI
  5. teto do passo de tempo: VT-dt{0.08,0.04,0.02,0.01}, 200 celulas

Uso:
    OMP_NUM_THREADS=1 python3 analisa_verificacao.py
"""
import json
import math
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
sys.path.insert(0, os.path.dirname(AQUI))
PVI_FIM = 10.0
INSTANTES = (1.0, 3.0, 5.0, 10.0)


def carrega(rid):
    pj, pz = os.path.join(RES, rid + ".json"), os.path.join(RES, rid + ".npz")
    if not (os.path.exists(pj) and os.path.exists(pz)):
        return None
    j = json.load(open(pj))
    if abs(j["pvi_fim_100"] - PVI_FIM) > 1e-9 or abs(j["t_fim"] - PVI_FIM * 30.0) > 1e-6:
        return None                                   # rodada incompleta
    z = np.load(pz)
    return j, {k: z[k] for k in z.files}


def indice(j, pvi):
    a = np.array([s["pvi_100"] for s in j["amostras"]])
    i = int(np.argmin(np.abs(a - pvi)))
    assert abs(a[i] - pvi) < 1e-9, (a[i], pvi)
    return i


def perfil(d, i):
    return {n[2:]: d[n][i] for n in d if n.startswith("p_")}


def x_D(x, Sl, nivel=0.30):
    """Cruzamento de S_l = 0,30 a partir da entrada (criterio da tese); 0 se nao ha zona seca."""
    abaixo = Sl < nivel
    if not abaixo[0]:
        return 0.0
    k = int(np.argmax(~abaixo))
    return float(x[k - 1] + (nivel - Sl[k - 1]) * (x[k] - x[k - 1]) / (Sl[k] - Sl[k - 1]))


def ordem(f):
    """Ordem observada por tres niveis de razao dois; extrapolacao de Richardson se a ordem e positiva."""
    d1, d2 = f[1] - f[0], f[2] - f[1]
    p = math.log2(abs(d1 / d2)) if abs(d2) > 0 else float("nan")
    monot = d1 * d2 > 0 and abs(d2) < abs(d1)
    ext = f[2] + d2 / (2.0 ** p - 1.0) if monot else float("nan")
    return dict(d1=d1, d2=d2, ordem=p, monotona=bool(monot), extrapolado=ext,
                incerteza_nivel1=(f[0] - ext) / ext if monot else float("nan"),
                incerteza_nivel3=(f[2] - ext) / ext if monot else float("nan"))


# ---------------------------------------------------------------------------------------------------------------
def flash():
    from saltfines import Params
    from saltfines.verification import flash_identity_error
    return dict(padrao=flash_identity_error(p=Params()), legado=flash_identity_error(p=Params.legado()))


def balancos(j, d):
    x, dx, phi0 = d["x"], j["dx"], j["params"]["porosidade"]
    inv0 = abs(j["inv_water0"])
    linhas = []
    for i, s in enumerate(j["amostras"]):
        P = perfil(d, i)
        D_, Sf_, Sa_ = (float(P[n].sum()) * dx for n in ("D", "Sf", "Sa"))
        cf_ = float((P["phi"] * P["P"]).sum()) * dx
        liq = float((P["phi"] - phi0).sum()) * dx
        # CO2 que as celulas secas nao expulsam: phi (C - q)_+, q = 1 - A - c_f (Secao 3.4.7)
        exc = float(np.maximum(P["phi"] * (P["C"] - (1.0 - P["A"] - P["P"])), 0.0).sum()) * dx
        linhas.append(dict(pvi=s["pvi_100"], salt_err=s["salt_err"], fines_err=s["fines_err"],
                           water_err=s["water_err"], poro_liquido=liq / inv0, poro_D=D_ / inv0,
                           poro_Sf=Sf_ / inv0, poro_Sa=Sa_ / inv0, finos_suspensos=cf_ / inv0,
                           co2_excesso=exc / inv0,
                           # o defeito e D - finos soltos (retidos e suspensos) + CO2 em excesso; o sal nao entra
                           resto_decomposicao=s["water_err"] - (D_ - Sf_ - cf_ + exc) / inv0,
                           fecho_phi=float(np.max(np.abs(P["phi"] - (phi0 + P["D"] - P["Sf"] - P["Sa"]))))))
    return linhas


def limite_cinetico(rodadas):
    out = []
    for tau, rid in rodadas:
        r = carrega(rid)
        if r is None:
            out.append(dict(tau=tau, id=rid, ausente=True))
            continue
        j, d = r
        i = indice(j, PVI_FIM)
        P, x, dx = perfil(d, i), d["x"], j["dx"]
        susp, ret = P["phi"] * P["A"], P["Sa"]
        sol = susp + ret
        massa = float(sol.sum()) * dx
        xd = x_D(x, P["S_l"])
        centro = float((sol * x).sum() / sol.sum())
        o = j["amostras"][i]
        out.append(dict(tau=tau, id=rid, solido=massa, fracao_suspensa=float(susp.sum()) / float(sol.sum()),
                        centroide=centro, x_D=xd, centroide_menos_xD=centro - xd,
                        ell_cry=j["params"]["u_darcy"] * tau / j["params"]["porosidade"],
                        skin=o["skin_k"], k_glob=o["k_glob"], skin_ap=o["skin_ap"],
                        fantasma_int=j["fantasma_int"], A_max=float(P["A"].max()),
                        n_steps=j["n_steps"], n_cuts=j["n_cuts"]))
    return out


def serie(niveis):
    """niveis: [(N, dt, id)] -> valores em cada instante e ordens."""
    dados = []
    for N, dt, rid in niveis:
        r = carrega(rid)
        if r is None:
            dados.append(dict(N=N, dt=dt, id=rid, ausente=True))
            continue
        j, d = r
        e = dict(N=N, dt=dt, id=rid, n_steps=j["n_steps"], n_cuts=j["n_cuts"], tempo_min=j["tempo_s"] / 60.0,
                 its_media=j["its_media"], valores={})
        for pvi in INSTANTES:
            i = indice(j, pvi)
            o = j["amostras"][i]
            P = perfil(d, i)
            e["valores"][f"{pvi:g}"] = dict(k_glob=o["k_glob"], skin=o["skin_k"], skin_ap=o["skin_ap"],
                                           x_D=x_D(d["x"], P["S_l"]))
        dados.append(e)
    ordens = {}
    if all("ausente" not in e for e in dados):
        for pvi in INSTANTES:
            k = f"{pvi:g}"
            ordens[k] = {q: ordem([e["valores"][k][q] for e in dados]) for q in ("k_glob", "skin", "skin_ap", "x_D")}
    return dict(niveis=dados, ordens=ordens)


def passo_de_tempo(niveis):
    out = []
    for dt, rid in niveis:
        r = carrega(rid)
        if r is None:
            out.append(dict(dt=dt, id=rid, ausente=True))
            continue
        j, d = r
        o = j["amostras"][indice(j, PVI_FIM)]
        out.append(dict(dt=dt, id=rid, k_glob=o["k_glob"], skin=o["skin_k"], skin_ap=o["skin_ap"],
                        x_D=x_D(d["x"], perfil(d, indice(j, PVI_FIM))["S_l"]),
                        n_steps=j["n_steps"], n_cuts=j["n_cuts"], its_media=j["its_media"],
                        its_total=int(np.sum(d["its"])), tempo_min=j["tempo_s"] / 60.0))
    return out


# ---------------------------------------------------------------------------------------------------------------
def relatorio(V):
    L = ["# Verificacao do caso base consistente (TC-B)", "",
         "Gerado por `analisa_verificacao.py` a partir de `resultados/`. Instante de referencia: 10 PVI.", ""]
    f = V["flash"]
    L += ["## 1. Identidade do flash", "",
          f"Erro maximo em 2·10^4 estados: {f['padrao']:.2e} (constantes do caso padrao); {f['legado']:.2e} (legado).", ""]
    b = V["balancos"]
    L += ["## 2. Balancos do TC-B (1000 celulas)", "",
          "| PVI | erro de sal | erro de finos | defeito de agua | poro liquido | D | sigma_f | phi c_f | sigma_s | CO2 em excesso | resto |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for s in b:
        if np.isclose(s["pvi"], [0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 7.5, 10.0]).any():
            L.append(f"| {s['pvi']:g} | {s['salt_err']:.2e} | {s['fines_err']:.2e} | {100 * s['water_err']:+.3f} % | "
                     f"{100 * s['poro_liquido']:+.3f} % | {100 * s['poro_D']:+.3f} % | {100 * s['poro_Sf']:.3f} % | "
                     f"{100 * s['finos_suspensos']:.4f} % | {100 * s['poro_Sa']:.3f} % | {100 * s['co2_excesso']:.4f} % | "
                     f"{s['resto_decomposicao']:.1e} |")
    L += ["", f"Maximo |erro de sal| nas amostras: {max(abs(s['salt_err']) for s in b):.2e}; "
          f"|erro de finos|: {max(abs(s['fines_err']) for s in b):.2e}; "
          f"fecho phi = phi0 + D - sigma_f - sigma_s: {max(s['fecho_phi'] for s in b):.1e}; "
          f"maximo |defeito - (D - sigma_f - phi c_f + CO2 em excesso)|: {max(abs(s['resto_decomposicao']) for s in b):.1e}.", ""]
    L += ["## 3. Limite tau_s -> 0 (10 PVI)", "",
          "| tau_s | l_cry | solido | fracao suspensa | centroide - x_D | x_D | skin | K_glob | A max | passos |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for k in V["limite_cinetico"]:
        if k.get("ausente"):
            L.append(f"| {k['tau']:g} | (ausente: {k['id']}) |||||||||")
            continue
        L.append(f"| {k['tau']:g} | {k['ell_cry']:.3f} | {k['solido']:.5f} | {k['fracao_suspensa']:.2e} | "
                 f"{k['centroide_menos_xD']:+.3f} | {k['x_D']:.3f} | {k['skin']:.2f} | {k['k_glob']:.5f} | "
                 f"{k['A_max']:.2e} | {k['n_steps']} |")
    L.append("")
    for nome, s in V["refino"].items():
        L += [f"## 4. Refino conjunto: {nome}", "",
              "| celulas | dt | " + " | ".join(f"K {p:g} | s {p:g}" for p in INSTANTES) + " | passos | min |",
              "|---|---|" + "---|---|" * len(INSTANTES) + "---|---|"]
        for e in s["niveis"]:
            if e.get("ausente"):
                L.append(f"| {e['N']} | {e['dt']:.4g} | (ausente) |")
                continue
            vals = " | ".join(f"{e['valores'][f'{p:g}']['k_glob']:.5f} | {e['valores'][f'{p:g}']['skin']:.3f}"
                              for p in INSTANTES)
            L.append(f"| {e['N']} | {e['dt']:.4g} | {vals} | {e['n_steps']} | {e['tempo_min']:.1f} |")
        for p, o in s["ordens"].items():
            L.append(f"- PVI {p}: K ordem {o['k_glob']['ordem']:.3f} (monotona {o['k_glob']['monotona']}, "
                     f"extrap. {o['k_glob']['extrapolado']:.5f}, incerteza do nivel 1 {100 * o['k_glob']['incerteza_nivel1']:+.2f} %); "
                     f"s ordem {o['skin']['ordem']:.3f} (monotona {o['skin']['monotona']}, extrap. {o['skin']['extrapolado']:.3f}, "
                     f"incerteza do nivel 1 {100 * o['skin']['incerteza_nivel1']:+.2f} %); "
                     f"s_ap ordem {o['skin_ap']['ordem']:.3f}; x_D ordem {o['x_D']['ordem']:.3f}")
        L.append("")
    L += ["## 5. Teto do passo de tempo (200 celulas, 10 PVI)", "",
          "| dt_max | K_glob | skin | s_ap | x_D | passos | cortes | its/passo | its total | min |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for e in V["passo"]:
        if e.get("ausente"):
            L.append(f"| {e['dt']:g} | (ausente) |")
            continue
        L.append(f"| {e['dt']:g} | {e['k_glob']:.5f} | {e['skin']:.3f} | {e['skin_ap']:.4f} | {e['x_D']:.3f} | "
                 f"{e['n_steps']} | {e['n_cuts']} | {e['its_media']:.2f} | {e['its_total']} | {e['tempo_min']:.1f} |")
    ok = [e for e in V["passo"] if not e.get("ausente")]
    if len(ok) >= 2:
        kk, ss = [e["k_glob"] for e in ok], [e["skin"] for e in ok]
        L += ["", f"Variacao entre os extremos: K_glob {100 * (max(kk) - min(kk)) / ok[-1]['k_glob']:.3f} %, "
              f"skin {100 * (max(ss) - min(ss)) / ok[-1]['skin']:.3f} % (relativas ao menor teto)."]
    return "\n".join(L) + "\n"


def main():
    V = {}
    V["flash"] = flash()
    j, d = carrega("TC-B")
    V["balancos"] = balancos(j, d)
    V["limite_cinetico"] = limite_cinetico([(2.0, "VK-tau2"), (0.5, "VK-tau0.5"), (0.2, "TC-B"),
                                            (0.1, "VK-tau0.1"), (0.02, "VK-tau0.02")])
    V["refino"] = {
        "cinetica base, dt = 8/N": serie([(150, 8 / 150, "VR-base_N150"), (300, 8 / 300, "VR-base_N300"),
                                          (600, 8 / 600, "VR-base_N600")]),
        "cinetica lenta, dt = 8/N": serie([(150, 8 / 150, "VR-lento_N150"), (300, 8 / 300, "VR-lento_N300"),
                                           (600, 8 / 600, "VR-lento_N600")]),
        "caso base, dt = 20/N": serie([(1000, 0.02, "TC-B"), (2000, 0.01, "VR-bc_N2000"),
                                       (4000, 0.005, "VR-bc_N4000")]),
    }
    V["passo"] = passo_de_tempo([(0.08, "VT-dt0.08"), (0.04, "VT-dt0.04"), (0.02, "VT-dt0.02"),
                                 (0.01, "VT-dt0.01")])
    with open(os.path.join(RES, "verificacao_tc.json"), "w") as fh:
        json.dump(V, fh, indent=1)
    texto = relatorio(V)
    with open(os.path.join(RES, "verificacao_tc.md"), "w") as fh:
        fh.write(texto)
    print(texto)


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()
