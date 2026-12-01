"""Backend por CLI do PHREEQC 3.8.6 para o pacote saltfines.chemistry.

Substitui, EM TEMPO DE EXECUCAO, `saltfines.chemistry.phreeqc._run` e
`phreeqc.available` por versoes que chamam `$PHREEQC`. Nada do
pacote saltfines e editado. Permite rodar `build_path`, `benchmarks.*` e
reproduzir a tabela versionada com o PHREEQC 3.8.6 (o phreeqpy 0.6.0 embarca o
IPhreeqc 3.7.3, que NAO le o pitzer.dat 3.8.6 instalado: ver M3_*.md).

Uso:
    import pqcli; pqcli.install()      # depois, usar saltfines.chemistry normalmente
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os
import subprocess
import tempfile

PHREEQC = RP.PHREEQC
DB_DIR = RP.PHREEQC_DATABASE_DIR


def run_text(inp: str, database: str = "pitzer.dat", keep=None):
    """Roda uma entrada; devolve (linhas_do_selected_output, texto_do_pqo)."""
    db = database if os.path.isabs(database) else os.path.join(DB_DIR, database)
    with tempfile.TemporaryDirectory() as d:
        pqi, pqo, sel = (os.path.join(d, n) for n in ("i.pqi", "o.pqo", "s.sel"))
        inp = inp.replace("SELECTED_OUTPUT\n", f"SELECTED_OUTPUT 1\n -file {sel}\n", 1) \
            if "-file" not in inp else inp
        with open(pqi, "w") as fh:
            fh.write(inp)
        subprocess.run([PHREEQC, pqi, pqo, db], check=True, capture_output=True, cwd=d)
        txt = open(pqo, errors="replace").read()
        if "ERROR" in txt:
            raise RuntimeError("PHREEQC: " + txt[txt.index("ERROR"):][:600])
        rows = []
        if os.path.exists(sel):
            lines = [l.rstrip("\n").split("\t") for l in open(sel)]
            head = [h.strip() for h in lines[0]]
            for l in lines[1:]:
                rows.append({h: float(v) for h, v in zip(head, l) if v.strip() != ""})
        if keep:
            open(keep, "w").write(txt)
        return rows, txt


def _run(conditions, molalities, gas_phase=False):
    from saltfines.chemistry import phreeqc as P
    inp = P.build_input(conditions, molalities, gas_phase)
    rows, _ = run_text(inp, conditions.database)
    if len(rows) != 2 * len(molalities):
        raise RuntimeError(f"esperava {2 * len(molalities)} linhas, veio {len(rows)}")
    out = []
    for i, m in enumerate(molalities):
        def conv(r):
            # nomes do USER_PUNCH: mu, aw, rho, vol, si_halite, c_tot, ph
            return {"mu": r["mu"], "aw": r["aw"], "rho": r["rho"], "vol": r["vol"],
                    "si_halite": r["si_halite"], "c_tot": r["c_tot"], "ph": r["ph"]}
        out.append({"molality": m, "seca": conv(rows[2 * i]), "co2": conv(rows[2 * i + 1])})
    return out


def install():
    from saltfines.chemistry import phreeqc as P
    P._run = _run
    P.available = lambda: True
    P.require = lambda: None
    # provenance chama phreeqpython: neutraliza
    P._provenance_orig = P._provenance

    def _prov(conditions, grade):
        return {"iphreeqc": "CLI phreeqc 3.8.6", "database": conditions.database,
                "log10_p_co2_bar": conditions.log_p_co2,
                "fugacidade_co2_bar": conditions.fugacity_co2,
                "n_pontos": len(grade), "m_max": max(grade)}
    P._provenance = _prov
