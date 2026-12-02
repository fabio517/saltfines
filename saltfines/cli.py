"""Command line.

All text printed by the package originates here. The physics and
verification modules return data; formatting is a presentation decision and
must not be mixed with them.

    python -m saltfines run                      # default case, 10 PVI
    python -m saltfines run --set tau_salt=0.5 --set beta_a=2000
    python -m saltfines run --params saltfines/exemplos/caso_legado.json \
        --pvi 0.35 --sample 0.02                 # the previous case
    python -m saltfines fivespot --mesh fivespot.msh --pvi 0.2 \
        --params saltfines/exemplos/caso_legado.json    # 2D on the legacy case
    python -m saltfines verify --quick
    python -m saltfines resolution --cells 300
    python -m saltfines params

Black box for sensitivity analysis (see SENSIBILIDADE.md):

    python -m saltfines template caso.json
    python -m saltfines evaluate caso.json
    python -m saltfines campaign caso.json matriz.txt --out resultados.csv

Catalogue of physics, scenarios and chemistry:

    python -m saltfines physics [--mechanism NAME]
    python -m saltfines cases [--case NAME]
    python -m saltfines batch --quick --group escada
    python -m saltfines chemistry [--calibration FILE.json]
"""

import argparse
import csv
import json
import math
import textwrap
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any, Dict, Sequence

from .parameters import AMOSTRAGEM_PADRAO, PVI_PADRAO, Params

# The modules that import Firedrake (model, outputs, fivespot, verification)
# are imported inside the commands that use them, so that `saltfines
# template`, `campaign --check`, `physics`, `cases` and `chemistry` work on a
# machine without it.

REGUA = "=" * 74


# ---------------------------------------------------------------------------
# Argument utilities
# ---------------------------------------------------------------------------
def parse_overrides(pares: Sequence[str]) -> Dict[str, Any]:
    """Convert `--set name=value` using the type declared in `Params`.

    The conversion is the same as for JSON cases: a decimal comma is accepted,
    and a switch only accepts true/false (and synonyms); anything else is
    rejected instead of silently becoming False.
    """
    from .blackbox import _CAMPOS, _coerce

    saida: Dict[str, Any] = {}
    for par in pares or ():
        if "=" not in par:
            raise SystemExit(f"--set expects name=value, got {par!r}")
        nome, _, bruto = par.partition("=")
        nome = nome.strip()
        if nome not in _CAMPOS:
            disponiveis = ", ".join(sorted(_CAMPOS))
            raise SystemExit(f"unknown parameter: {nome!r}\n"
                             f"available: {disponiveis}")
        try:
            saida[nome] = _coerce(nome, bruto)
        except ValueError as exc:
            raise SystemExit(f"--set {par!r}: {exc}") from None
    return saida


def build_params(args) -> Params:
    over = parse_overrides(getattr(args, "set", None))
    if getattr(args, "cells", None):
        over["mesh_cells"] = args.cells
    if getattr(args, "params", None):
        return Params.from_json(args.params, **over)
    return Params(**over)


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------
def print_resolution(m, min_cells: float = 5.0) -> None:
    """Kinetic length scales against the cell size."""
    limitante = m.limiting_scale()
    print(f"[mesh  ] dx = {m.p.dx:g} ({m.p.mesh_cells} cells); "
          "physical scales of the kinetics:")
    for s in m.length_scales():
        if s.name == limitante.name:
            marca = "  <-- limiting"
        else:
            marca = f"  ({s.note})" if s.note else ""
        print(f"         {s.name:30s} = {s.length:7.3f}  "
              f"({s.cells:6.1f} cells){marca}")
    if limitante.cells < min_cells:
        print(f"[WARNING] the limiting scale spans only {limitante.cells:.1f} "
              f"cells; use >= {m.cells_recommended(min_cells)} cells for the "
              "observables to converge monotonically.")


def run_case(p: Params, t_end_pvi: float = PVI_PADRAO,
             sample_pvi: float = AMOSTRAGEM_PADRAO,
             outdir="resultados_padrao", prefix: str = "padrao",
             echo: bool = True):
    """Run a case, write the outputs and return the model.

    This is the routine used both by the `run` subcommand and by external
    scripts, so that both produce exactly the same set of files.

    The default directory is NO longer `resultados_v3`: that one holds the
    stored run of the legacy case, which the validation against PHREEQC reads,
    and the `Recorder` writes `<prefix>_params.json` as soon as it opens. To
    write there, pass it on purpose.
    """
    from .blackbox import sample_count
    from .model import Model
    from .outputs import Recorder

    m = Model(p)
    if echo:
        print(f"[case  ] L = {p.domain_length:g} | {p.mesh_cells} cells | "
              f"phi0 = {p.porosidade:g} | omega_0 = {p.omega_0:g} | "
              f"tau_salt = {p.tau_salt:g} | up to {t_end_pvi:g} PVI")
        if p.use_pressure_control:
            print(f"[inject ] rate limited by the well pressure: ceiling "
                  f"{p.pressure_ceiling:g} times the initial overpressure")
        print_resolution(m)

    rec = Recorder(m, outdir, prefix=prefix)
    obs = rec.sample()
    # Sampling by index: comparing accumulated floats would produce a
    # degenerate last interval or a loop that never ends. The count is the
    # same as in `blackbox.evaluate`, so that both reach the same PVI.
    n_amostras = sample_count(t_end_pvi, sample_pvi)
    for i in range(1, n_amostras + 1):
        m.advance_to_pvi(min(i * sample_pvi, t_end_pvi))
        obs = rec.sample()
        if echo:
            # with pressure control, the relative rate and overpressure, and
            # the time, which is no longer proportional to PVI
            controle = (f"u/u0 {obs['u_ratio']:6.3f} | p/p0 {obs['p_ratio']:6.3f}"
                        f" | t {m.t:9.3f} | " if p.use_pressure_control else "")
            print(f"  PVI {obs['pvi']:7.4f} | K_glob/k0 {obs['k_glob']:8.5f} | "
                  f"J {obs['J']:7.3f} | s {obs['skin_k']:9.3f} | "
                  f"RD {obs['RD']:7.3f} | FD {obs['FD']:6.3f} | "
                  f"{controle}steps {m.n_steps:6d}")

    caminhos = rec.close()
    if echo:
        print(f"\n[balance] salt {obs['salt_err']:+.2e} | "
              f"fines {obs['fines_err']:+.2e} | "
              f"water {obs['water_err']:+.2e} (measures the uniform-u "
              "hypothesis)")
        print(f"[skin   ] s = {obs['skin_k']:.3f} | apparent s = "
              f"{obs['skin_ap']:.3f} | RD = {obs['RD']:.3f} | "
              f"IP/IP_0 = {obs['IP_ratio']:.4f} | FD = {obs['FD']:.4f}")
        for nome, caminho in caminhos.items():
            print(f"[output ] {nome:7s} {caminho}")
    return m


def cmd_run(args) -> None:
    run_case(build_params(args), t_end_pvi=args.pvi, sample_pvi=args.sample,
             outdir=args.outdir, prefix=args.prefix)


def cmd_fivespot(args) -> None:
    """2D quarter five-spot: the same physics with coupled mixed Darcy.

    The mesh comes from a file (`exemplos/fivespot.msh`, made by the generator
    `exemplos/fivespot_mesh_generator.py`), with the
    markers 1 = injector, 2 = producer, 3 = wall. `--cells` does not exist
    here, but `--set` and `--params` apply, because the physics parameters are
    the same as in 1D.
    """
    from . import fivespot as fs

    malha = Path(args.mesh)
    if not malha.is_file():
        raise SystemExit(f"mesh not found: {malha}")
    fs.run(build_params(args), malha,
           t_end_pvi=args.pvi, sample_pvi=args.sample,
           outdir=args.outdir, prefix=args.prefix,
           rate=args.rate, well_radius=args.well_radius,
           inlet_center=tuple(args.inlet_center),
           pressure_every=args.pressure_every,
           reference_skin=not args.no_skin_ref)


def cmd_resolution(args) -> None:
    from .model import Model

    print_resolution(Model(build_params(args)))


def cmd_params(args) -> None:
    from .campaign import factor_defaults

    p = build_params(args)
    if args.json:
        p.to_json(args.json)
        print(f"[params ] written to {args.json}")
        return
    print(json.dumps(p.to_dict(), indent=2, sort_keys=True, ensure_ascii=False))
    print("\ntypical campaign factors:")
    for nome, valor in factor_defaults().items():
        print(f"  {nome:16s} {valor:g}")


def cmd_verify(args) -> None:
    from . import verification as ver
    from .model import Model

    rapido = args.quick
    print(REGUA)
    print("VERIFICATION" + ("  (quick mode)" if rapido else ""))
    print(REGUA)

    err = ver.flash_identity_error()
    print(f"[1] flash identity: maximum error = {err:.3e} "
          f"({'OK' if err < 1e-12 else 'FAILED'})")

    print("    (studies [2], [4] and [5] on the legacy case, which forms the "
          "dry zone\n     within fractions of a PVI; see verification.py)")
    print("[2] kinetic limit tau_salt -> 0 (degenerates to the instantaneous "
          "flash):")
    print("      tau_s | solid salt | suspended frac. | centroid - dry front")
    taus = (0.5, 0.05) if rapido else (2.0, 0.5, 0.1, 0.02)
    celulas = 100 if rapido else 200
    pvi = 0.1 if rapido else 0.2
    for pt in ver.kinetic_limit(pvi=pvi, taus=taus, cells=celulas):
        print(f"      {pt.tau:5.2f} | {pt.solid:10.5f} | "
              f"{pt.suspended_fraction:15.4e} | {pt.deposit_offset:10.3f}")

    print("[3] length scales on the default mesh:")
    print_resolution(Model(Params()))

    if not rapido:
        print("[4] joint dt~dx refinement at constant Courant (PVI 0.3):")
        niveis = ver.grid_refinement()
        for n in niveis:
            print(f"      {n.cells:5d} cells, dt {n.dt:6.4f} | "
                  f"K_glob/k0 = {n.k_glob:.6f} | s = {n.skin:9.3f}")
        ordem_k = ver.observed_order([n.k_glob for n in niveis])
        ordem_s = ver.observed_order([n.skin for n in niveis])
        print(f"      observed order: K_glob {ordem_k:.2f} | "
              f"skin {ordem_s:.2f}")
        print(LEITURA_ORDEM)

    print(f"[5] mass balances (PVI {pvi:g}):")
    for nome, erro in ver.mass_balance(pvi=pvi,
                                       cells=200 if rapido else 400).items():
        esperado = "OK" if abs(erro) < 1e-8 else "CHECK"
        rotulo = {"salt_err": "salt", "fines_err": "fines",
                  "water_err": "water"}.get(nome, nome)
        if rotulo == "water":
            print(f"      {rotulo:6s} = {erro:+.3e} "
                  "(expected defect: measures hypothesis H3)")
        else:
            print(f"      {rotulo:6s} = {erro:+.3e} ({esperado})")
    print(REGUA)


LEITURA_ORDEM = """      READING. Two separate things limit the order.
      (i) The three levels above (dx from 0.67 to 0.17) do NOT resolve the
          crystallization length of the base case (0.67, or 1 to 4 cells).
          With the scale under-resolved the increments GROW with refinement
          and the order comes out negative, which is not an order. Once the
          scales are resolved (larger tau_salt, or the default 1000-cell mesh)
          convergence becomes monotone again.
      (ii) Even then the order stays around 0.5 rather than 1. This is not an
          implementation defect: it is the Kuznetsov limit for first-order
          monotone schemes on solutions with shocks, and the observables
          depend on the position of two discontinuities (the Buckley-Leverett
          shock and the drying front). Second order would require DG1 with a
          slope limiter, which the residual already admits without
          rewriting."""


# ---------------------------------------------------------------------------
# Black box: one case in JSON, one campaign over a run matrix
# ---------------------------------------------------------------------------
def cmd_template(args) -> None:
    from .blackbox import CaseFile

    destino = Path(args.arquivo)
    if destino.exists() and not args.force:
        raise SystemExit(f"{destino} already exists; use --force to overwrite")
    over = parse_overrides(args.set)
    if args.cells:
        over["mesh_cells"] = args.cells
    CaseFile.template(**over).save(destino)
    print(f"[case   ] written to {destino}")
    print(f"          edit the values and run: python -m saltfines evaluate "
          f"{destino}")


def _load_case(args):
    """Read the case from the command line; apply --pvi, --cells and --set."""
    from .blackbox import CaseFile

    # The --set options first: a typo shows up before the case is read.
    over = parse_overrides(getattr(args, "set", None))
    caso = CaseFile.load(args.caso)
    if getattr(args, "cells", None):
        over["mesh_cells"] = args.cells
    if getattr(args, "pvi", None) is not None:
        caso = replace(caso, pvi=args.pvi,
                       amostragem_pvi=min(caso.amostragem_pvi, args.pvi))
    return caso, over


def cmd_evaluate(args) -> None:
    from . import blackbox as bb

    caso, over = _load_case(args)
    p = caso.params(**over)
    if args.out:
        # Fail on an invalid path BEFORE simulating for minutes.
        saida = Path(args.out)
        saida.parent.mkdir(parents=True, exist_ok=True)
        with open(saida, "a", encoding="utf-8"):
            pass
    print(f"[case   ] {args.caso} | response {caso.resposta} | up to "
          f"{caso.pvi:g} PVI | {p.mesh_cells} cells")

    def amostra(pvi, valor, passos):
        print(f"\r  PVI {pvi:7.4f} | {caso.resposta} {valor:12.6g} | "
              f"steps {passos:6d}", end="", flush=True)

    ev = bb.evaluate(caso, over, on_sample=amostra,
                     on_fail="raise" if args.raise_ else "nan")
    print()
    if ev.ok:
        o = ev.observaveis
        print(f"[skin   ] s = {o['skin_k']:.3f} | apparent s = "
              f"{o['skin_ap']:.3f} | RD = {o['RD']:.3f} | "
              f"IP/IP_0 = {o['IP_ratio']:.4f} | FD = {o['FD']:.4f}")
        print(f"[balance] salt {o['salt_err']:+.2e} | fines "
              f"{o['fines_err']:+.2e} | water {o['water_err']:+.2e}")
        print(f"[time   ] {ev.tempo_s:.1f} s | {ev.passos} steps | "
              f"{ev.cortes} cut(s)")
        print(f"\n{caso.resposta} = {ev.resposta:.6g}")
    else:
        print(f"[FAILURE] {ev.erro}")
    if args.out:
        Path(args.out).write_text(
            json.dumps(ev.to_dict(), indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n",
            encoding="utf-8")
        print(f"[output ] {args.out}")
    if not ev.ok:
        raise SystemExit(1)


def cmd_campaign(args) -> None:
    from . import blackbox as bb

    caso, over = _load_case(args)

    if args.check:
        # Run by run, what is going to be simulated: validates case and matrix
        # without running anything. This is what one does before leaving a
        # campaign running for hours.
        c, ensaios, planos = bb.plan_campaign(caso, args.matriz, over)
        print(f"[check  ] valid case | response {c.resposta} | up to "
              f"{c.pvi:g} PVI | {c.params().mesh_cells} cells | "
              f"{len(ensaios)} runs | {len(c.fatores)} factor(s)")
        for e in ensaios:
            valores = ", ".join(
                f"{k}={v:g}" if isinstance(v, float) else f"{k}={v}"
                for k, v in planos[e.std_order].items())
            print(f"  StdOrder {e.std_order:4d} (RunOrder {e.run_order:4d}): "
                  f"{valores}")
        print("[check  ] nothing was simulated; remove --check to run")
        return

    def evento(tipo, d):
        if tipo == "inicio":
            print(f"[campaign] {d['total']} runs | {d['pendentes']} "
                  f"pending | {d['recuperados']} recovered | "
                  f"{d['workers']} process(es)")
            print(f"[campaign] table: {d['csv']}")
            print(f"[campaign] resolved case: {d['caso']}", flush=True)
        elif tipo == "ensaio_inicio" and args.workers <= 1:
            e = d["ensaio"]
            print(f"--- StdOrder {e.std_order} (RunOrder {e.run_order}) ---",
                  flush=True)
        elif tipo == "ensaio_fim":
            e, ev = d["ensaio"], d["avaliacao"]
            eta = ("" if math.isnan(d["eta_s"])
                   else f" | ETA {d['eta_s'] / 3600:.2f} h")
            marca = "" if ev.ok else f"   [!] FAILED: {ev.erro[:90]}"
            print(f"[{d['feitos']:4d}/{d['total']}] StdOrder "
                  f"{e.std_order:4d} | {caso.resposta} = {ev.resposta:12.6g} "
                  f"| {ev.tempo_s / 60:5.1f} min{eta}{marca}", flush=True)
        elif tipo == "fim":
            r = d["resumo"]
            print(f"[campaign] finished: {r.concluidos}/{r.total} runs, "
                  f"{r.falhas} failure(s), {r.tempo_s / 3600:.2f} h in this "
                  "session")
            print(f"[output ] {r.csv}")

    resumo = bb.run_campaign(caso, args.matriz, args.out, overrides=over,
                             workers=args.workers, resume=not args.no_resume,
                             formato=args.formato, on_event=evento,
                             fail_fast=0 if args.no_fail_fast else 3)
    if resumo.falhas:
        # The table is complete and written; exit code 2 tells a script
        # that some runs failed.
        raise SystemExit(2)


# ---------------------------------------------------------------------------
# Catalogue of physics, scenarios and chemistry
# ---------------------------------------------------------------------------
def cmd_physics(args) -> None:
    from . import physics

    if args.mechanism:
        m = physics.get(args.mechanism)
        print(f"{m.name}: {m.title}\n")
        print(textwrap.fill(m.doc, 74))
        print(f"\n  law      {m.law}")
        print(f"  where    {m.where}")
        print(f"  knobs    {', '.join(m.knobs)}")
        if m.switchable:
            desliga = ", ".join(f"{k}={v}" for k, v in m.off.items())
            print(f"  off      {desliga}")
        else:
            print("  off      (not switchable)")
        if m.silences:
            print(f"  zeroes   {', '.join(m.silences)}")
        if m.needs:
            print(f"  needs    {', '.join(m.needs)}")
        if m.note:
            print("  note     " + textwrap.fill(m.note, 74,
                                               subsequent_indent=" " * 11))
        return
    print(f"{'mechanism':28s} {'switched off with':34s} zeroes")
    for m in physics.catalogue():
        if m.switchable:
            desliga = ", ".join(f"{k}={v}" for k, v in m.off.items())
        else:
            desliga = "(not switchable)"
        print(f"{m.name:28s} {desliga:34s} {', '.join(m.silences) or '-'}")
    print("\ndetails of a mechanism: python -m saltfines physics "
          "--mechanism NAME")


def cmd_cases(args) -> None:
    from . import cases

    if args.case:
        c = cases.get(args.case)
        print(f"{c.name} [{c.group}]\n")
        print(textwrap.fill(c.doc, 74))
        print(f"\n  off        {', '.join(c.off) or '-'}")
        if c.overrides:
            print(f"  overrides  {dict(c.overrides)}")
        print(f"  pvi        {c.pvi:g}")
        print("  invariants:")
        for chk in c.checks:
            print("    - " + textwrap.fill(chk.doc, 68,
                                          subsequent_indent=" " * 6))
        return
    print("catalogue on the legacy case (Params.legado()); the default case is "
          "the one in caso_base.json\n")
    for grupo in ("escada", "isolamento", "referencia"):
        print(f"[{grupo}]")
        for nome in cases.names():
            try:
                c = cases.get(nome)
            except Exception as exc:                          # noqa: BLE001
                print(f"  {nome:18s} (unavailable: {exc})")
                continue
            if c.group == grupo:
                print(f"  {c.name:18s} {textwrap.shorten(c.doc, 54)}")
    print("\ndetails of a scenario: python -m saltfines cases --case NAME")


def cmd_batch(args) -> None:
    from . import cases

    alvo = None
    if args.case:
        alvo = [cases.get(n) for n in args.case]
    elif args.group:
        alvo = [c for c in cases.all_cases() if c.group == args.group]
        if not alvo:
            raise SystemExit(f"unknown group: {args.group!r}")
    linhas = []

    def echo(c, r):
        falhas = r.failures()
        s = r.summary()
        estado = "OK" if not falhas else "FAILED: " + "; ".join(falhas)
        print(f"  {c.name:18s} skin {s['skin']:9.3f} | k_glob "
              f"{s['k_glob']:.5f} | Sa {s['Sa']:.5f} | Sf {s['Sf']:.5f} | "
              f"{estado}", flush=True)
        linhas.append({"caso": c.name, **s, "falhas": len(falhas)})

    print(f"[batch  ] profile {'quick' if args.quick else 'full'} | "
          "base: legacy case (Params.legado(); see cases.py)")
    resultados = cases.run_batch(alvo, quick=args.quick, echo=echo)
    cruz = cases.cross_failures(resultados)
    if cruz:
        print("[cross  ] failed:")
        for doc in cruz:
            print("  - " + textwrap.fill(doc, 70, subsequent_indent=" " * 4))
    else:
        print("[cross  ] all comparisons between cases passed")
    if args.csv and linhas:
        destino = Path(args.csv)
        destino.parent.mkdir(parents=True, exist_ok=True)
        with open(destino, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(linhas[0]))
            w.writeheader()
            w.writerows(linhas)
        print(f"[output ] {destino}")


def cmd_chemistry(args) -> None:
    from .chemistry import unit_audit, write_calibration

    a = unit_audit()
    d = a.to_dict()
    c = d["conditions"]
    print(f"[chem   ] {c['temperature_c']:g} C, {c['pressure_bar']:g} bar, "
          f"database {c['database']}; basis declared by the model source: "
          f"{d['documented_basis']}")
    print("[chem   ] audited constants: those of the LEGACY case "
          "(Params.legado()). The default\n          case is already on volume "
          "bases, with c_s in the CO2-saturated brine\n          (see the "
          "Params docstring).")

    def num(v):
        return f"{v:10.5f}" if v == v else f"{'-':>10s}"

    print(f"\n{'parameter':10s} {'declared':>10s} {'mass':>10s} "
          f"{'app.vol.':>10s} {'crystal':>10s} {'target':>8s} {'decl/targ':>10s}  "
          "inferred basis evidence")
    for f in a.findings:
        rt = f.ratio_target
        razao = f"{rt:9.3f}x" if rt == rt else f"{'-':>10s}"
        print(f"{f.name:10s} {num(f.declared)} {num(f.mass_basis)} "
              f"{num(f.volume_basis)} {num(f.crystal_basis)} {f.target:>8s} "
              f"{razao}  {f.inferred_basis:14s} {f.evidence}")
    print(f"\n[chem   ] factor on the deposited salt: "
          f"{a.salt_inventory_factor:.3f}")
    print(f"[chem   ] corrections (crystal basis): "
          f"{ {k: round(v, 5) for k, v in a.corrections().items()} }")
    if args.calibration:
        print(f"[chem   ] calibration written to "
              f"{write_calibration(a, args.calibration)}")
        print("[WARNING] the corrections apply to the LEGACY case. Read with "
              "--params, they complete\n          the default case, which "
              "already has other constants, and switch c_s to the\n          "
              "CO2-free basis (the crystallization onset is off by 2.4 %). For "
              "the `calibrado`\n          scenario, use `saltfines batch "
              "--case calibrado`.")
    if args.refresh or args.benchmarks:
        from .chemistry import benchmarks, phreeqc

        phreeqc.require()
        if args.refresh:
            phreeqc.refresh()
            print("[chem   ] table regenerated by PHREEQC")
        if args.benchmarks:
            for nome, fn in (("fugacity convention",
                              benchmarks.fugacity_convention),
                             ("pitzer vs phreeqc.dat",
                              benchmarks.database_comparison),
                             ("CO2 in pure water", benchmarks.co2_solubility_check),
                             ("halite", benchmarks.halite_solubility_check),
                             ("Peng-Robinson", benchmarks.peng_robinson_check)):
                r = fn()
                itens = r if isinstance(r, tuple) else (r,)
                print(f"\n[{nome}]")
                for item in itens:
                    for chave, valor in asdict(item).items():
                        print(f"  {chave:28s} {valor}")


# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="saltfines",
        description="CO2 injection into a saline aquifer with kinetic salt "
                    "precipitation and fines migration.")
    sub = ap.add_subparsers(dest="comando", required=True)

    def comuns(sp, cells: bool = True):
        if cells:
            sp.add_argument("--cells", type=int, default=None,
                            help="number of cells (overrides the base case)")
        sp.add_argument("--set", action="append", metavar="NAME=VALUE",
                        help="overrides any parameter; repeatable")
        sp.add_argument("--params", metavar="FILE.json",
                        help="reads the case from a JSON file before the --set")

    sp = sub.add_parser("run", help="runs a case and writes outputs")
    comuns(sp)
    sp.add_argument("--pvi", type=float, default=PVI_PADRAO,
                    help=f"final PVI (default {PVI_PADRAO:g}, the default "
                         "case's)")
    sp.add_argument("--sample", type=float, default=AMOSTRAGEM_PADRAO,
                    help="sampling interval in PVI (default "
                         f"{AMOSTRAGEM_PADRAO:g}, the same as caso_base.json)")
    sp.add_argument("--outdir", default="resultados_padrao",
                    help="output directory (resultados_v3 holds the run "
                         "of the legacy case; do not use it for the default "
                         "case)")
    sp.add_argument("--prefix", default="padrao", help="file name prefix")
    sp.set_defaults(func=cmd_run)

    sp = sub.add_parser("fivespot",
                        help="runs a 2D quarter five-spot (coupled Darcy)")
    comuns(sp, cells=False)
    sp.add_argument("--mesh", required=True, metavar="FILE.msh",
                    help="mesh with the markers 1=injector 2=producer "
                         "3=wall")
    sp.add_argument("--pvi", type=float, default=0.2, help="final PVI")
    sp.add_argument("--sample", type=float, default=0.02,
                    help="sampling interval in PVI")
    sp.add_argument("--outdir", default="resultados_fivespot",
                    help="output directory")
    sp.add_argument("--prefix", default="fivespot",
                    help="file name prefix")
    sp.add_argument("--rate", type=float, default=1.0,
                    help="injected rate Q, which sets the PVI scale")
    sp.add_argument("--well-radius", type=float, default=0.1,
                    help="well radius in the radial field of the injector")
    sp.add_argument("--inlet-center", type=float, nargs=2, default=(0.0, 0.0),
                    metavar=("X", "Y"),
                    help="injector centre; must match the mesh")
    sp.add_argument("--pressure-every", type=int, default=1,
                    help="transport steps between pressure solves "
                         "(IMPES; 1 solves at every step)")
    sp.add_argument("--no-skin-ref", action="store_true",
                    help="skips the undamaged reference solver; saves half "
                         "of the Darcy solves, but there is no "
                         "skin_k/skin_mob")
    sp.set_defaults(func=cmd_fivespot)

    sp = sub.add_parser("verify", help="runs the verification")
    sp.add_argument("--quick", action="store_true",
                    help="skips the grid refinement (seconds, not minutes)")
    sp.set_defaults(func=cmd_verify)

    sp = sub.add_parser("resolution",
                        help="kinetic scales against the cell size")
    comuns(sp)
    sp.set_defaults(func=cmd_resolution)

    sp = sub.add_parser("params", help="shows or writes the base case")
    comuns(sp)
    sp.add_argument("--json", metavar="FILE.json",
                    help="writes instead of displaying")
    sp.set_defaults(func=cmd_params)

    # --- black box -----------------------------------------------------
    sp = sub.add_parser("template",
                        help="writes a base case in JSON for editing")
    sp.add_argument("arquivo", nargs="?", default="caso_base.json",
                    metavar="CASO.json")
    sp.add_argument("--cells", type=int, default=None,
                    help="number of cells written to the case")
    sp.add_argument("--set", action="append", metavar="NAME=VALUE",
                    help="value written to the case; repeatable")
    sp.add_argument("--force", action="store_true",
                    help="overwrites if the file exists")
    sp.set_defaults(func=cmd_template)

    def caso_args(sp):
        sp.add_argument("caso", metavar="CASO.json",
                        help="case generated by `template` and edited")
        sp.add_argument("--pvi", type=float, default=None,
                        help="horizon in PVI (overrides the case's)")
        sp.add_argument("--cells", type=int, default=None,
                        help="number of cells (overrides the case's)")
        sp.add_argument("--set", action="append", metavar="NAME=VALUE",
                        help="overrides any parameter; repeatable")

    sp = sub.add_parser("evaluate",
                        help="runs a case and returns the response (skin)")
    caso_args(sp)
    sp.add_argument("--out", metavar="FILE.json",
                    help="writes the full evaluation in JSON")
    sp.add_argument("--raise", dest="raise_", action="store_true",
                    help="propagates exceptions instead of reporting the "
                         "failure")
    sp.set_defaults(func=cmd_evaluate)

    sp = sub.add_parser("campaign",
                        help="executes a run matrix and writes the table")
    caso_args(sp)
    sp.add_argument("matriz", metavar="MATRIZ",
                    help="run matrix (Design-Expert .txt or .csv)")
    sp.add_argument("--out", required=True, metavar="FILE.csv",
                    help="results table; resumed if it exists")
    sp.add_argument("--workers", type=int, default=1,
                    help="parallel processes (one Firedrake per process)")
    sp.add_argument("--formato", choices=("br", "en"), default="br",
                    help="CSV: br = ';' and decimal ',' (Excel/Minitab "
                         "pt-BR); en = ',' and '.'")
    sp.add_argument("--no-resume", action="store_true",
                    help="ignores previous results and redoes everything")
    sp.add_argument("--no-fail-fast", action="store_true",
                    help="does not abort after 3 consecutive instantaneous "
                         "failures")
    sp.add_argument("--check", action="store_true",
                    help="only validates the case and the matrix and lists "
                         "the values of each run; does not simulate")
    sp.set_defaults(func=cmd_campaign)

    # --- catalogue, scenarios and chemistry ------------------------------
    sp = sub.add_parser("physics", help="catalogue of physical mechanisms")
    sp.add_argument("--mechanism", metavar="NAME",
                    help="shows details of one mechanism")
    sp.set_defaults(func=cmd_physics)

    sp = sub.add_parser("cases", help="ready-made scenarios and their "
                                      "invariants")
    sp.add_argument("--case", metavar="NAME",
                    help="shows details of one scenario")
    sp.set_defaults(func=cmd_cases)

    sp = sub.add_parser("batch", help="runs the batch of scenarios")
    sp.add_argument("--quick", action="store_true",
                    help="quick profile (smaller domain and horizon)")
    sp.add_argument("--group", choices=("escada", "isolamento", "referencia"),
                    help="only one group of scenarios")
    sp.add_argument("--case", action="append", metavar="NAME",
                    help="only this scenario; repeatable")
    sp.add_argument("--csv", metavar="FILE.csv", help="writes the summary")
    sp.set_defaults(func=cmd_batch)

    sp = sub.add_parser("chemistry",
                        help="unit audit of the equilibrium constants "
                             "(PHREEQC offline)")
    sp.add_argument("--calibration", metavar="FILE.json",
                    help="writes the converted constants")
    sp.add_argument("--benchmarks", action="store_true",
                    help="runs the test cases (requires phreeqpython)")
    sp.add_argument("--refresh", action="store_true",
                    help="regenerates the table (requires phreeqpython)")
    sp.set_defaults(func=cmd_chemistry)
    return ap


def main(argv=None) -> None:
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except (ValueError, FileNotFoundError, KeyError, PermissionError,
            RuntimeError) as exc:
        # Usage errors (malformed case, wrong matrix, missing file, refused
        # resume) exit as a single line, not as a traceback. Programming
        # errors still show the traceback.
        raise SystemExit(f"error: {exc}") from None
