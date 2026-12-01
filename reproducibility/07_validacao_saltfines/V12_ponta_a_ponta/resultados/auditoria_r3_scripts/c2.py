import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r3: veredito.json atual contra a copia da r2 (scratchpad/resultados_r2/veredito.json) e contra o B_S3 antigo.
import json, sys
V = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados/")
r2 = json.load(open(sys.argv[1])); r3 = json.load(open(V + "veredito.json"))
def lst(v): return v if isinstance(v, list) else v.get("linhas", v.get("rows", v))
r2, r3 = lst(r2), lst(r3)
print("linhas r2", len(r2), "r3", len(r3))
def cnt(v):
    return sum(1 for x in v if x.get("passou") is True), sum(1 for x in v if x.get("passou") is False), sum(1 for x in v if x.get("passou") is None)
print("contagens r2", cnt(r2), "r3", cnt(r3))
print("chaves", list(r3[0].keys()))
def key(x): return (x["metrica"], str(x.get("conjunto")), str(x.get("malha")))
d2 = {}; d3 = {}
for x in r2: d2.setdefault(key(x), []).append(x)
for x in r3: d3.setdefault(key(x), []).append(x)
print("chaves duplicadas r3", [k for k, v in d3.items() if len(v) > 1][:5])
# criterios (passou nao None) da r2: devem estar iguais na r3
for k, v in d2.items():
    for x in v:
        if x.get("passou") is None: continue
        y = d3.get(k)
        if not y: print("SUMIU", k); continue
        y = y[0]
        if y["valor"] != x["valor"] or y["passou"] != x["passou"] or y.get("referencia") != x.get("referencia") or y.get("classe") != x.get("classe"):
            print("MUDOU criterio", k, x["valor"], y["valor"], x["passou"], y["passou"])
# linhas registradas que mudaram de valor
mud = []
for k, v in d2.items():
    y = d3.get(k)
    if not y: print("linha r2 ausente na r3:", k); continue
    if json.dumps(v[0]["valor"]) != json.dumps(y[0]["valor"]): mud.append((k, v[0]["valor"], y[0]["valor"]))
print("registradas com valor mudado:", len(mud))
for m in mud: print("  ", m)
novas = [k for k in d3 if k not in d2]
print("novas", len(novas))
for k in novas: print("  +", k, d3[k][0]["passou"], d3[k][0].get("classe"))
# linhas renomeadas: mesmo valor
for (m, a, b) in [("observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]", "S3 (experimental)", "S3A (sensibilidade)"),
                  ("observaveis_pvi0.35 [skin_k, skin_ap, k_glob, kappa_min]", "so_ceA (experimental)", "so_ceA (sensibilidade)"),
                  ("fator_sal_plato_N800", "so_ceA (experimental)", "so_ceA (sensibilidade)"),
                  ("fator_sal_integral_pred_vC_N800", "so_ceA (experimental)", "so_ceA (sensibilidade)")]:
    x = d2[(m, a, "800")][0]; y = d3[(m, b, "800")][0]
    print("renomeada", m[:30], a, "->", b, "valor igual:", x["valor"] == y["valor"], x["referencia"] == y["referencia"])
# B_S3 antigo (copia) contra B_S3A
if len(sys.argv) > 2:
    old = json.load(open(sys.argv[2])); new = json.load(open(V + "saltfines/B_S3A.json"))
    dif = [k for k in set(old) | set(new) if json.dumps(old.get(k), sort_keys=True) != json.dumps(new.get(k), sort_keys=True)]
    print("B_S3 antigo x B_S3A: campos diferentes", dif, "| tag", old.get("tag"), "->", new.get("tag"), "| conjunto", old.get("conjunto"), "->", new.get("conjunto"))
