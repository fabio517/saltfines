# -*- coding: utf-8 -*-
"""Estudo de convergencia do caso base (TC-B) em malhas aninhadas, para a Secao 3.2 da dissertacao.

Refaz, com o caso base atual, o estudo do artigo do EMC 2027 (feito com o caso legado em PVI 0,30):
N = 125 * 2^m celulas (125 a 8000), dt_max = 20/N, rodadas CV-N* de roda_tc.py. A solucao mais fina e a
referencia; como as malhas sao aninhadas, a media da referencia numa celula grossa e exatamente a media das
celulas finas que ela contem, e o erro L1 nao tem erro de interpolacao:

    e_h(X) = (1/L) sum_i |K_i| |X_h,i - Xref_i|,     p = log2(e_h / e_{h/2}).

Dois instantes: PVI 0,20 (deslocamento: choque de Buckley-Leverett e pulso de finos) e PVI 10 (instante dos
indicadores da tese). Grava resultados/convergencia_tc.json e resultados/convergencia_tc.md.

Uso:
    OMP_NUM_THREADS=1 python3 analisa_convergencia.py [--ref N]
"""
import argparse
import json
import math
import os

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
MALHAS = [125 * 2 ** m for m in range(7)]
INSTANTES = (0.2, 1.0, 3.0, 10.0)
CAMPOS = {"S_g": "S_g", "S_l": "S_l", "Sa": "sigma_s", "Sf": "sigma_f", "kappa": "k_k0", "P": "c_f"}
REGIOES = {"entrada": (0.0, 1.0), "zona seca e frente": (1.0, 5.0), "bifasica": (5.0, 100.0)}


def carrega(N):
    rid = f"CV-N{N}"
    pj, pz = os.path.join(RES, rid + ".json"), os.path.join(RES, rid + ".npz")
    if not (os.path.exists(pj) and os.path.exists(pz)):
        return None
    j = json.load(open(pj))
    z = np.load(pz)
    return j, {k: z[k] for k in z.files}


def indice(d, pvi):
    a = d["amostra_t"] / 30.0
    i = int(np.argmin(np.abs(a - pvi)))
    assert abs(a[i] - pvi) < 1e-9, (a[i], pvi)
    return i


def x_D(x, Sl):
    """Cruzamento de S_l = 0,30 a partir da entrada; 0 sem zona seca."""
    if Sl[0] >= 0.30:
        return 0.0
    k = int(np.argmax(Sl >= 0.30))
    return float(x[k - 1] + (0.30 - Sl[k - 1]) * (x[k] - x[k - 1]) / (Sl[k] - Sl[k - 1]))


def x_F(x, Sg, nivel=0.10):
    """Posicao do choque: ultimo cruzamento de S_g = 0,10 (meia altura do choque), interpolado."""
    acima = np.flatnonzero(Sg >= nivel)
    if acima.size == 0 or acima[-1] == len(x) - 1:
        return float("nan")
    k = acima[-1]
    return float(x[k] + (Sg[k] - nivel) * (x[k + 1] - x[k]) / (Sg[k] - Sg[k + 1]))


def media_grossa(fino, N):
    r = fino.size // N
    assert r * N == fino.size
    return fino.reshape(N, r).mean(axis=1)


def ordem(a, b):
    return math.log2(a / b) if (a > 0 and b > 0) else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", type=int, default=None, help="malha de referencia (padrao: a mais fina disponivel)")
    a = ap.parse_args()
    dados = {N: carrega(N) for N in MALHAS}
    disp = [N for N in MALHAS if dados[N] is not None]
    Nref = a.ref or max(disp)
    jr, dr = dados[Nref]
    L = jr["params"]["domain_length"]
    out = dict(referencia=Nref, malhas=[N for N in disp if N < Nref], instantes={}, newton={}, regioes={})

    for pvi in INSTANTES:
        ir = indice(dr, pvi)
        ref = {c: dr["p_" + c][ir] for c in CAMPOS}
        oref = jr["amostras"][ir]
        xr = dr["x"]
        Qref = dict(K=oref["k_glob"], s=oref["skin_k"], s_ap=oref["skin_ap"],
                    x_D=x_D(xr, ref["S_l"]), x_F=x_F(xr, ref["S_g"]))
        linhas = []
        for N in disp:
            j, d = dados[N]
            i = indice(d, pvi)
            o = j["amostras"][i]
            x = d["x"]
            Q = dict(K=o["k_glob"], s=o["skin_k"], s_ap=o["skin_ap"], x_D=x_D(x, d["p_S_l"][i]),
                     x_F=x_F(x, d["p_S_g"][i]))
            e = {}
            if N < Nref:
                dx = L / N
                for c in CAMPOS:
                    e[c] = float(np.sum(np.abs(d["p_" + c][i] - media_grossa(ref[c], N))) * dx / L)
                if pvi == 10.0:
                    for nome, (x0, x1) in REGIOES.items():
                        m = (x >= x0) & (x < x1)
                        out["regioes"].setdefault(nome, {})[N] = {
                            c: float(np.sum(np.abs(d["p_" + c][i][m] - media_grossa(ref[c], N)[m])) * dx / L)
                            for c in ("S_l", "Sa", "Sf", "kappa")}
            rel = {q: (abs(Q[q] - Qref[q]) / abs(Qref[q]) if (N < Nref and Qref[q] and np.isfinite(Q[q])
                                                               and np.isfinite(Qref[q])) else float("nan"))
                   for q in Q}
            linhas.append(dict(N=N, dx=L / N, Q=Q, rel=rel, L1=e))
        # ordens entre malhas sucessivas (contra a referencia) e sem referencia (diferencas sucessivas)
        for k in range(len(linhas) - 1):
            a_, b_ = linhas[k], linhas[k + 1]
            if b_["N"] < Nref:
                a_["ordem_L1"] = {c: ordem(a_["L1"][c], b_["L1"][c]) for c in CAMPOS}
                a_["ordem_rel"] = {q: ordem(a_["rel"][q], b_["rel"][q]) for q in a_["Q"]}
        dif = {}
        for q in Qref:
            v = [l["Q"][q] for l in linhas]
            dN = [abs(v[k + 1] - v[k]) for k in range(len(v) - 1)]
            dif[q] = dict(d=dN, ordem=[ordem(dN[k], dN[k + 1]) for k in range(len(dN) - 1)])
        out["instantes"][f"{pvi:g}"] = dict(Qref=Qref, linhas=linhas, diferencas=dif)

    pr = np.array([a_["pvi_100"] for a_ in jr["amostras"]])
    janela = pr >= 7.5 - 1e-9
    out["janela_7.5_10"] = {}
    for N in disp:
        j, _ = dados[N]
        if N >= Nref:
            continue
        e = {}
        for q, ch in (("K", "k_glob"), ("s", "skin_k"), ("s_ap", "skin_ap")):
            v = np.array([a_[ch] for a_ in j["amostras"]])
            vr = np.array([a_[ch] for a_ in jr["amostras"]])
            r = (v - vr) / vr
            e[q] = dict(media=float(r[janela].mean()), media_abs=float(np.abs(r[janela]).mean()),
                        max_abs=float(np.abs(r[janela]).max()))
        out["janela_7.5_10"][N] = e

    for N in disp:
        j, d = dados[N]
        its, t = d["its"], d["t"] / 30.0
        bordas = np.array([0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10.0001])
        b = np.digitize(t, bordas) - 1
        media_bin = [float(its[b == k].mean()) if (b == k).any() else float("nan") for k in range(len(bordas) - 1)]
        nw = dict(passos=j["n_steps"], cortes=j["n_cuts"], its_media=float(its.mean()), its_max=int(its.max()),
                  minutos=j["tempo_s"] / 60.0, bordas=bordas.tolist(), its_bin=media_bin,
                  erros_sal_max=float(max(abs(a["salt_err"]) for a in j["amostras"])),
                  erros_finos_max=float(max(abs(a["fines_err"]) for a in j["amostras"])),
                  defeito_agua_10=float(j["amostras"][-1]["water_err"]))
        if "res_norma" in d:
            r, tent, tac = d["res_norma"], d["res_tentativa"], d["tentativa"]

            def passo(k):
                return dict(passo=int(k) + 1, pvi=float(t[k]), its=int(its[k]), normas=r[tent == tac[k]].tolist())

            def tipico(m):
                idx = np.flatnonzero(m)
                med = int(np.median(its[idx]))
                return int(idx[np.argmin(np.abs(its[idx] - med))])

            seco = t > 1.0
            desl = (t > 0.02) & (t < 0.2)
            nw["residuo_passo_tipico"] = passo(tipico(seco))                 # secagem
            nw["residuo_passo_deslocamento"] = passo(tipico(desl))           # choque e pulso de finos
            k_dif = int(np.argmax(np.where(np.arange(its.size) >= 5, its, -1)))   # fora da partida
            nw["residuo_passo_dificil"] = passo(k_dif)
            ks = int(np.flatnonzero(t > 0.5)[np.argmax(its[t > 0.5])])
            nw["residuo_passo_dificil_secagem"] = passo(ks)                   # em geral, a secagem de uma celula
            nw["passos_secagem_6its"] = int((its[t > 0.5] >= 6).sum())
            nw["its_partida"] = its[:5].tolist()
            nw["its_media_deslocamento"] = float(its[t < 0.25].mean())
            nw["its_media_secagem"] = float(its[t > 0.5].mean())
            nw["tentativas_rejeitadas"] = int(tent.max() - len(its))
        out["newton"][N] = nw

    with open(os.path.join(RES, "convergencia_tc.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    md = relatorio(out)
    with open(os.path.join(RES, "convergencia_tc.md"), "w") as fh:
        fh.write(md)
    with open(os.path.join(RES, "convergencia_tabela.tex"), "w") as fh:
        fh.write(tabela_tex(out))
    print(md)


def _sci(v, ordem=None):
    """1.23e-04 -> $1.2\\times10^{-4}$, com a ordem observada entre parenteses."""
    if not np.isfinite(v):
        return "--"
    m, e = f"{v:.1e}".split("e")
    t = f"${m}\\times10^{{{int(e)}}}$"
    if ordem is not None and np.isfinite(ordem):
        t += f" (${ordem:.2f}$)"
    return t


def tabela_tex(o):
    """Linhas da Tabela de convergencia da tese (PVI 10 e, para o choque, PVI 0,2)."""
    I10 = {l["N"]: l for l in o["instantes"]["10"]["linhas"]}
    I02 = {l["N"]: l for l in o["instantes"]["0.2"]["linhas"]}
    Nref = o["referencia"]
    linhas = []
    Ns = sorted(I10)
    for k, N in enumerate(Ns):
        a, b = I10[N], I02[N]
        nw = o["newton"][N] if N in o["newton"] else o["newton"][str(N)]
        # como no artigo: a ordem na linha de N e a do par (N/2, N)
        oa = I10[Ns[k - 1]].get("ordem_L1", {}) if k > 0 else {}
        ob = I02[Ns[k - 1]].get("ordem_L1", {}) if k > 0 else {}
        jan = o["janela_7.5_10"].get(N) or o["janela_7.5_10"].get(str(N))
        if N < Nref:
            erros = (f"${100 * a['rel']['s']:.2f}\\%$ & ${100 * jan['s']['media']:.2f}\\%$ & "
                     + " & ".join(_sci(a["L1"][c], oa.get(c)) for c in ("S_g", "Sf", "kappa"))
                     + f" & ${b['Q']['x_F']:.2f}$")
        else:
            erros = f"ref. & ref. & ref. & ref. & ref. & ${b['Q']['x_F']:.2f}$"
        linhas.append(f"    ${N}$ & ${a['Q']['K']:.5f}$ & ${a['Q']['s']:.2f}$ & ${a['Q']['x_D']:.3f}$ & {erros} & "
                      f"${nw['its_media_deslocamento']:.1f}$/${nw['its_media_secagem']:.2f}$ \\\\")
    return "\n".join(linhas) + "\n"


def relatorio(o):
    L = [f"# Convergência do caso base em malhas aninhadas (referência: {o['referencia']} células)", ""]
    for pvi, I in o["instantes"].items():
        L += [f"## PVI {pvi}", "", "Referência: " + ", ".join(f"{k} {v:.6g}" for k, v in I["Qref"].items()), "",
              "| células | K | s | s_ap | x_D | x_F | e_K | e_s | e_x_D | e_x_F | L1 S_g | L1 S_l | L1 σ_s | L1 σ_f | L1 k/k0 | L1 c_f |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for l in I["linhas"]:
            Q, r, e, oL = l["Q"], l["rel"], l["L1"], l.get("ordem_L1", {})
            f = lambda c: (f"{e[c]:.2e}" + (f" ({oL[c]:.2f})" if c in oL else "")) if c in e else "ref."
            L.append(f"| {l['N']} | {Q['K']:.5f} | {Q['s']:.3f} | {Q['s_ap']:.4f} | {Q['x_D']:.4f} | {Q['x_F']:.3f} | "
                     f"{r['K']:.2e} | {r['s']:.2e} | {r['x_D']:.2e} | {r['x_F']:.2e} | "
                     + " | ".join(f(c) for c in CAMPOS) + " |")
        L.append("")
        L.append("Diferenças sucessivas d_N = |Q_N - Q_2N| e ordens sem referência: " + "; ".join(
            f"{q}: d = " + ", ".join(f"{v:.3g}" for v in D["d"]) + " | p = " + ", ".join(f"{p:.2f}" for p in D["ordem"])
            for q, D in I["diferencas"].items()))
        L.append("")
    L += ["## Erro L1 por região em PVI 10", "", "| região | células | S_l | σ_s | σ_f | k/k0 |", "|---|---|---|---|---|---|"]
    for nome, por in o["regioes"].items():
        for N, e in sorted(por.items(), key=lambda t: int(t[0])):
            L.append(f"| {nome} | {N} | {e['S_l']:.2e} | {e['Sa']:.2e} | {e['Sf']:.2e} | {e['kappa']:.2e} |")
    L += ["", "## Newton", "", "| células | passos | cortes | tentativas rejeitadas | its/passo | its máx | min | erro sal máx | erro finos máx | defeito de água (10) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for N, nw in sorted(o["newton"].items(), key=lambda t: int(t[0])):
        L.append(f"| {N} | {nw['passos']} | {nw['cortes']} | {nw.get('tentativas_rejeitadas', '')} | {nw['its_media']:.2f} | "
                 f"{nw['its_max']} | {nw['minutos']:.1f} | {nw['erros_sal_max']:.1e} | {nw['erros_finos_max']:.1e} | "
                 f"{100 * nw['defeito_agua_10']:+.3f} % |")
    for N, nw in sorted(o["newton"].items(), key=lambda t: int(t[0])):
        if "residuo_passo_dificil" in nw:
            rd, rt, rs = nw["residuo_passo_dificil"], nw["residuo_passo_tipico"], nw["residuo_passo_deslocamento"]
            L.append(f"- {N} células: its/passo {nw['its_media_deslocamento']:.1f} no deslocamento e "
                     f"{nw['its_media_secagem']:.2f} na secagem; partida {nw['its_partida']}; típico da secagem "
                     f"{rt['passo']} (PVI {rt['pvi']:.3f}, {rt['its']} its), típico do deslocamento {rs['passo']} "
                     f"(PVI {rs['pvi']:.3f}, {rs['its']} its), mais difícil fora da partida {rd['passo']} "
                     f"(PVI {rd['pvi']:.3f}, {rd['its']} its), mais difícil da secagem "
                     f"{nw['residuo_passo_dificil_secagem']['passo']} (PVI {nw['residuo_passo_dificil_secagem']['pvi']:.3f}, "
                     f"{nw['residuo_passo_dificil_secagem']['its']} its); passos da secagem com 6 its ou mais: "
                     f"{nw['passos_secagem_6its']}")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
