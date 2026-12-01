"""Roda todos os .pqi de ../pqi com o PHREEQC 3.8.6 (CLI) e le os .sel em ../saida."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import glob, os, subprocess, sys, json
AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "..", "pqi"); SAIDA = os.path.join(AQUI, "..", "saida")


def ler_sel(path):
    L = [l.rstrip("\n").split("\t") for l in open(path)]
    head = [h.strip() for h in L[0]]
    return [{h: float(v) for h, v in zip(head, l) if v.strip()} for l in L[1:]]


def rodar(nome):
    pqi = os.path.join(PQI, nome + ".pqi")
    pqo = os.path.join(SAIDA, nome + ".pqo")
    r = subprocess.run([RP.PHREEQC, pqi, pqo], cwd=SAIDA, capture_output=True, text=True)
    txt = open(pqo, errors="replace").read()
    if "ERROR" in txt:
        raise RuntimeError(f"{nome}: " + txt[txt.index("ERROR"):][:400])
    return ler_sel(os.path.join(SAIDA, nome + ".sel"))


if __name__ == "__main__":
    out = {}
    for f in sorted(glob.glob(os.path.join(PQI, "m3_*.pqi"))):
        n = os.path.basename(f)[:-4]
        out[n] = rodar(n)
        print(n, len(out[n]), "linhas")
    json.dump(out, open(os.path.join(SAIDA, "m3_pqi_resultados.json"), "w"), indent=1)
