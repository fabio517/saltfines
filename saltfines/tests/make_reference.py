"""Regenerates the references of the regression tests.

    python -m saltfines.tests.make_reference                 # legacy case
    python -m saltfines.tests.make_reference --caso padrao   # default case
    python -m saltfines.tests.make_reference --check         # compare only, do not write

Regenerating a reference is a decision, not a routine: it only makes sense
after a DELIBERATE change in the physics, and the commit that regenerates it
must say which one. The regression tests in `test_model.py` explain what each
previous regeneration meant.

Two references, the same short profile (200 cells, PVI 0.1):

    reference_v3.json      LEGACY case (`Params.legado()`), the default case
                           until 16/10/2026; guards the implementation since
                           the refactor
    reference_padrao.json  DEFAULT case (`Params()`), thermodynamically
                           consistent; generated on 20/10/2026, in the first
                           run of the case. At PVI 0.1 there is still no salt
                           in the default case: it locks the flow, the fines
                           and the equilibrium constants, not the salt deposit
"""

import argparse
import json
from pathlib import Path

REFERENCIAS = {
    "legado": Path(__file__).with_name("reference_v3.json"),
    "padrao": Path(__file__).with_name("reference_padrao.json"),
}
CAMPOS = ("S_g", "S_l", "A", "Sa", "P", "Sf", "N", "phi", "kappa")


def caso(nome: str):
    """`Params` of the short profile of each reference."""
    from saltfines import Params

    return (Params.legado(mesh_cells=200) if nome == "legado"
            else Params(mesh_cells=200))


def compute(nome: str = "legado") -> dict:
    from saltfines import Model
    from saltfines.verification import flash_identity_error

    p = caso(nome)
    m = Model(p)
    m.advance_to_pvi(0.1)
    ref = {k: float(v) for k, v in m.observables().items()}
    ref["n_steps"] = m.n_steps
    ref["flash_err"] = flash_identity_error(p=p)
    for nome_campo in CAMPOS:
        campo = m.field(nome_campo)
        ref["max_" + nome_campo] = float(campo.max())
        ref["sum_" + nome_campo] = float(campo.sum())
    return ref


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--caso", choices=tuple(REFERENCIAS), default="legado",
                    help="which reference (default: the legacy case one)")
    ap.add_argument("--check", action="store_true",
                    help="compare with the existing file instead of writing")
    args = ap.parse_args(argv)

    destino = REFERENCIAS[args.caso]
    novo = compute(args.caso)
    if args.check:
        antigo = json.loads(destino.read_text(encoding="utf-8"))
        for chave in sorted(novo):
            a, b = antigo.get(chave), novo[chave]
            marca = "" if a == b else "   <-- differs"
            print(f"{chave:12s} {a!r:>26} {b!r:>26}{marca}")
        return
    destino.write_text(json.dumps(novo, indent=1, sort_keys=True) + "\n",
                       encoding="utf-8")
    print(f"[reference] written to {destino} ({novo['n_steps']} steps, "
          f"skin_k = {novo['skin_k']:.6f}, k_glob = {novo['k_glob']:.6f})")


if __name__ == "__main__":
    main()
