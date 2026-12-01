# -*- coding: utf-8 -*-
"""V07 - refaz o veredito inteiro com as series do Newton apertado no lugar das armazenadas (sem tocar em resultados/).

Copia scripts e resultados/ (sem solver_tight/) para uma pasta de trabalho, troca resultados/series/<id>.{csv.gz,json} pelas
series de resultados/solver_tight/L12 (ou L12b, onde L12 falhou) nas 108 rodadas do conjunto principal, redireciona vcomum para
a copia e roda compara.py ali. Compara o veredito novo com o armazenado e grava resultados/solver_tight/replay_veredito.json.
Responde: alguma linha do veredito muda de passou/falhou ou de classe, e quanto mudam os valores?

Uso: python replay_veredito_tight.py [pasta_de_trabalho]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import shutil
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
AQUI = os.path.dirname(os.path.abspath(__file__))
TRAB = sys.argv[1] if len(sys.argv) > 1 else str(RP.OUTPUT / "scratch" / "replay_v07")


def prepara():
    if os.path.exists(TRAB):
        shutil.rmtree(TRAB)
    os.makedirs(TRAB)
    for f in ("casos.py", "metricas.py", "compara.py"):
        shutil.copy(os.path.join(AQUI, f), TRAB)
    shutil.copytree(os.path.join(AQUI, "resultados"), os.path.join(TRAB, "resultados"),
                    ignore=shutil.ignore_patterns("solver_tight", "auditoria_*", "figuras"))
    os.makedirs(os.path.join(TRAB, "figuras"), exist_ok=True)
    ST = os.path.join(AQUI, "resultados", "solver_tight")
    n = 0
    trocadas = {}
    for nivel in ("L12b", "L12"):          # L12 por ultimo: prevalece onde completou; L12b so onde L12 falhou
        d = os.path.join(ST, nivel)
        if not os.path.isdir(d):
            continue
        for f in sorted(os.listdir(d)):
            if f.endswith(".newton.json"):
                cid = f[:-len(".newton.json")]
                for ext in (".csv.gz", ".json"):
                    shutil.copy(os.path.join(d, cid + ext), os.path.join(TRAB, "resultados", "series", cid + ext))
                if cid not in trocadas:
                    n += 1
                trocadas[cid] = nivel
    return trocadas


def roda():
    sys.path.insert(0, TRAB)
    sys.path.insert(0, RAIZ)
    from comum import vcomum as vc
    vc._resultados = lambda teste: os.path.join(TRAB, "resultados")
    import compara                                     # noqa: E402 (a copia em TRAB)
    assert os.path.dirname(os.path.abspath(compara.__file__)) == TRAB
    compara.main()


def compara_vereditos(trocadas):
    arm = json.load(open(os.path.join(AQUI, "resultados", "veredito.json")))
    novo = json.load(open(os.path.join(TRAB, "resultados", "veredito.json")))
    ka = {(l["metrica"], l.get("conjunto")): l for l in arm}
    kn = {(l["metrica"], l.get("conjunto")): l for l in novo}
    out = {"series_trocadas": len(trocadas), "niveis": {k: sum(1 for v in trocadas.values() if v == k) for k in set(trocadas.values())},
           "linhas_armazenado": len(arm), "linhas_novo": len(novo), "mudou_passou_ou_classe": [], "valores": []}
    for k, a in ka.items():
        n = kn.get(k)
        if n is None:
            out["mudou_passou_ou_classe"].append({"metrica": k[0], "novo": None})
            continue
        if a.get("passou") != n.get("passou") or a.get("classe") != n.get("classe"):
            out["mudou_passou_ou_classe"].append({"metrica": k[0], "passou": [a.get("passou"), n.get("passou")],
                                                   "classe": [a.get("classe"), n.get("classe")], "valor": [a.get("valor"), n.get("valor")]})
        va, vn = a.get("valor"), n.get("valor")
        if isinstance(va, (int, float)) and isinstance(vn, (int, float)) and not isinstance(va, bool) and va != vn:
            den = max(abs(va), 1e-300)
            out["valores"].append({"metrica": k[0], "armazenado": va, "novo": vn, "dif_rel": abs(vn - va) / den})
        elif isinstance(va, list) and isinstance(vn, list) and len(va) == len(vn) and va != vn:
            try:
                dd = max(abs(x - y) / max(abs(x), 1e-300) for x, y in zip(va, vn))
                out["valores"].append({"metrica": k[0], "armazenado": va, "novo": vn, "dif_rel": dd})
            except TypeError:
                pass
    out["novas_linhas"] = [k[0] for k in kn if k not in ka]
    out["valores"].sort(key=lambda d: -d["dif_rel"])
    return out


if __name__ == "__main__":
    tr = prepara()
    print(len(tr), "series trocadas")
    roda()
    res = compara_vereditos(tr)
    json.dump(res, open(os.path.join(AQUI, "resultados", "solver_tight", "replay_veredito.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in res.items() if k != "valores"}, indent=1, default=float)[:3000])
    for d in res["valores"][:25]:
        print(f"{d['dif_rel']:.2e}  {d['metrica'][:110]}")
