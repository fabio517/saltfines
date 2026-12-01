# -*- coding: utf-8 -*-
"""Curvas das Figs. 6 e 7 de Kelly e Mathias (2018, J. Fluid Mech. 852, 398-421) tiradas do tracado vetorial do PDF.

O PDF do artigo traz as figuras como vetores. `pdftocairo -svg` converte a pagina e este script le os caminhos coloridos e
a moldura do grafico (primeiro caminho preto em "L", com a sua matriz de transformacao), que calibra os eixos:
  Fig. 6 (p. 417, pagina 20 do PDF): C30/X32 contra Ca, x de 1e-1 a 1e1 (log), y de 0 a 3; curva continua vermelha = 150 ppt, 1000 m;
  Fig. 7 (p. 418, pagina 21 do PDF): C30 contra Ca, x de 1e-2 a 1e2 (log), y de 0 a 0,18; uma cor por conjunto da Tabela 4.
Grava resultados/km2018_digitalizado.json com as mesmas chaves da digitalizacao por pixel que substitui (a versao por
pixel fica em resultados/km2018_digitalizado_pixel.json): patamar em Ca alto, valores e razoes em alguns Ca, o Ca em que a
curva dobra e a curva amostrada. Na Fig. 6 a digitalizacao por pixel tomava a borda superior do traco e saia cerca de 1 %
alta; na Fig. 7 as duas concordam a 0,3 %.

Uso: python3 km2018_vetor.py [caminho do PDF]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
PDF = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(str(RP.KM2018_PDF))


def caminhos(svg):
    """(cor, tracejado?, X, Y) de cada <path> com traco, ja na coordenada da pagina. Curvas de Bezier amostradas."""
    out = []
    for m in re.finditer(r"<path ([^>]*)/?>", open(svg, encoding="utf-8").read()):
        at = m.group(1)
        cor = re.search(r'stroke="rgb\(([^)]*)\)"', at)
        d = re.search(r' d="([^"]*)"', at)
        if not cor or not d:
            continue
        tr = re.search(r'transform="matrix\(([^)]*)\)"', at)
        a, b, c, dd, e, f = map(float, tr.group(1).split(",")) if tr else (1, 0, 0, 1, 0, 0)
        toks = re.findall(r"[MLCZ]|-?[\d.]+(?:e-?\d+)?", d.group(1))
        pts, i, cur, cmd = [], 0, None, None
        while i < len(toks):
            t = toks[i]
            if t in "MLCZ":
                cmd = t; i += 1; continue
            if cmd in ("M", "L"):
                cur = (float(toks[i]), float(toks[i + 1])); i += 2; pts.append(cur)
            elif cmd == "C":
                x1, y1, x2, y2, x, y = map(float, toks[i:i + 6]); i += 6
                x0, y0 = cur
                for s in np.linspace(0.1, 1, 10):
                    pts.append(((1 - s) ** 3 * x0 + 3 * (1 - s) ** 2 * s * x1 + 3 * (1 - s) * s ** 2 * x2 + s ** 3 * x,
                                (1 - s) ** 3 * y0 + 3 * (1 - s) ** 2 * s * y1 + 3 * (1 - s) * s ** 2 * y2 + s ** 3 * y))
                cur = (x, y)
            else:
                i += 1
        if not pts:
            continue
        P = np.array(pts)
        out.append((cor.group(1), "stroke-dasharray" in at, a * P[:, 0] + c * P[:, 1] + e, b * P[:, 0] + dd * P[:, 1] + f, d.group(1)))
    return out


def moldura(C):
    """Canto inferior esquerdo e superior direito do grafico: primeiro caminho preto com tres pontos em L (base e lado direito)."""
    for cor, _, X, Y, d in C:
        if cor == "0%, 0%, 0%" and len(X) == 3 and "C" not in d and abs(Y[0] - Y[1]) < 1e-6 and abs(X[1] - X[2]) < 1e-6 \
                and X[1] - X[0] > 100 and abs(Y[2] - Y[1]) > 100:
            return X[0], X[1], Y[0], Y[2]
    raise RuntimeError("moldura nao encontrada")


def curva(C, cor, lx0, lx1, ly1, tracejado=False, minpts=30):
    x0, x1, y0, y1 = moldura(C)
    cand = [(X, Y) for c, tj, X, Y, _ in C if c == cor and tj == tracejado and len(X) >= minpts]
    assert len(cand) == 1, (cor, tracejado, len(cand))
    X, Y = cand[0]
    ca = 10 ** (lx0 + (X - x0) / (x1 - x0) * (lx1 - lx0))
    v = (Y - y0) / (y1 - y0) * ly1
    o = np.argsort(ca)
    return ca[o], v[o]


def resumo(ca, v, cas, ca_patamar):
    pat = float(v[ca > ca_patamar].mean())
    val = {c: float(np.interp(math.log(c), np.log(ca), v)) for c in cas if ca.min() <= c <= ca.max()}
    dob = None
    for j in range(len(ca) - 1, 0, -1):                       # do Ca alto para o baixo: primeiro cruzamento de 2 x patamar
        if (v[j] - 2 * pat) * (v[j - 1] - 2 * pat) <= 0 and v[j - 1] != v[j]:
            t = (2 * pat - v[j]) / (v[j - 1] - v[j])
            dob = float(math.exp(math.log(ca[j]) + t * (math.log(ca[j - 1]) - math.log(ca[j]))))
            break
    k = np.unique(np.r_[np.arange(0, len(ca), max(1, len(ca) // 400)), len(ca) - 1])
    return pat, val, dob, ca[k].tolist(), v[k].tolist()


def main():
    antigo = AQUI / "resultados" / "km2018_digitalizado.json"
    pixel = AQUI / "resultados" / "km2018_digitalizado_pixel.json"
    if antigo.exists() and not pixel.exists() and "vetorial" not in antigo.read_text(encoding="utf-8")[:400]:
        pixel.write_text(antigo.read_text(encoding="utf-8"), encoding="utf-8")       # guarda a digitalizacao por pixel
    out = {"nota": "Curvas de Kelly e Mathias (2018, J. Fluid Mech. 852), Figs. 6 e 7, extraidas do tracado vetorial do PDF "
                   "(pdftocairo -svg; km2018_vetor.py); eixos calibrados pela moldura do grafico. Metodo: vetorial."}
    with tempfile.TemporaryDirectory() as tmp:
        for pag in (20, 21):
            subprocess.run(["pdftocairo", "-svg", "-f", str(pag), "-l", str(pag), str(PDF), f"{tmp}/p{pag}.svg"], check=True)
        C6, C7 = caminhos(f"{tmp}/p20.svg"), caminhos(f"{tmp}/p21.svg")
    cores = {"vermelha (legenda: Otway)": "100%, 0%, 0%", "ciano (legenda: Viking no. 1)": "0%, 74.902344%, 74.902344%",
             "magenta (legenda: Paaratte)": "74.902344%, 0%, 74.902344%", "verde (legenda: Basal Cambrian)": "0%, 50.196838%, 0%",
             "azul (legenda: Cardium no. 1)": "0%, 0%, 100%", "oliva (legenda: Tuscaloosa)": "74.902344%, 74.902344%, 0%"}
    for nome, cor in cores.items():
        ca, v = curva(C7, cor, -2, 2, 0.18)
        pat, val, dob, cs, vs = resumo(ca, v, (0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.35, 10.0), 50)
        out["fig7 " + nome] = {"patamar": pat, "C30": val, "razao": {str(c): x / pat for c, x in val.items()}, "Ca_do_dobro": dob,
                               "ca": cs, "c30": vs}
        print(f"Fig. 7 {nome:34s} patamar {pat:.5f}  dobra em Ca = {dob if dob is None else round(dob, 3)}  razoes",
              {c: round(x / pat, 3) for c, x in val.items()})
    ca, v = curva(C6, "100%, 0%, 0%", -1, 1, 3.0)
    pat, val, dob, cs, vs = resumo(ca, v, (0.11, 0.15, 0.2, 0.3, 0.5, 1.0, 1.7), 5)
    # mesma chave da versao por pixel (que tomava a envoltoria superior das curvas vermelhas); aqui e a curva continua
    out["fig6 vermelha, envoltoria superior (150 ppt, 1000 m)"] = {"patamar": pat, "C30_sobre_X32": val,
                                                                 "razao": {str(c): x / pat for c, x in val.items()},
                                                                 "Ca_do_dobro": dob, "ca": cs, "v": vs,
                                                                 "curva": "continua vermelha (150 ppt, 1000 m), tracado vetorial"}
    print(f"Fig. 6 continua vermelha: patamar C30/X32 {pat:.4f}  dobra em Ca = {round(dob, 3)}  razoes", {c: round(x / pat, 3) for c, x in val.items()})
    antigo.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
