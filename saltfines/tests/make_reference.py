"""Regenera as referencias dos testes de regressao.

    python -m saltfines.tests.make_reference                 # caso legado
    python -m saltfines.tests.make_reference --caso padrao   # caso padrao
    python -m saltfines.tests.make_reference --check         # so compara, nao grava

Regenerar uma referencia e uma decisao, nao uma rotina: so faz sentido depois
de uma mudanca DELIBERADA na fisica, e o commit que a regenera deve dizer qual
foi. Os testes de regressao de `test_model.py` explicam o que cada
regeneracao anterior significou.

Duas referencias, o mesmo perfil curto (200 celulas, PVI 0.1):

    reference_v3.json      caso LEGADO (`Params.legado()`), o caso padrao ate
                           16/10/2026; guarda a implementacao desde o refactor
    reference_padrao.json  caso PADRAO (`Params()`), termodinamicamente
                           consistente; gerada em 20/10/2026, na primeira
                           rodada do caso. Em PVI 0.1 ainda nao ha sal no caso
                           padrao: ela trava o escoamento, os finos e as
                           constantes de equilibrio, nao o deposito de sal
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
    """`Params` do perfil curto de cada referencia."""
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
                    help="qual referencia (padrao: a do caso legado)")
    ap.add_argument("--check", action="store_true",
                    help="compara com o arquivo existente em vez de gravar")
    args = ap.parse_args(argv)

    destino = REFERENCIAS[args.caso]
    novo = compute(args.caso)
    if args.check:
        antigo = json.loads(destino.read_text(encoding="utf-8"))
        for chave in sorted(novo):
            a, b = antigo.get(chave), novo[chave]
            marca = "" if a == b else "   <-- difere"
            print(f"{chave:12s} {a!r:>26} {b!r:>26}{marca}")
        return
    destino.write_text(json.dumps(novo, indent=1, sort_keys=True) + "\n",
                       encoding="utf-8")
    print(f"[referencia] gravada em {destino} ({novo['n_steps']} passos, "
          f"skin_k = {novo['skin_k']:.6f}, k_glob = {novo['k_glob']:.6f})")


if __name__ == "__main__":
    main()
