"""Linha de comando.

Todo o texto impresso pelo pacote nasce aqui. Os modulos de fisica e de
verificacao devolvem dados; a formatacao e uma decisao de apresentacao e nao
deve estar misturada com eles.

    python -m saltfines run                      # caso padrao, 10 PVI
    python -m saltfines run --set tau_salt=0.5 --set beta_a=2000
    python -m saltfines run --params saltfines/exemplos/caso_legado.json \
        --pvi 0.35 --sample 0.02                 # o caso anterior
    python -m saltfines fivespot --mesh fivespot.msh --pvi 0.2 \
        --params saltfines/exemplos/caso_legado.json    # o 2D no legado
    python -m saltfines verify --quick
    python -m saltfines resolution --cells 300
    python -m saltfines params

Caixa preta para analise de sensibilidade (ver SENSIBILIDADE.md):

    python -m saltfines template caso.json
    python -m saltfines evaluate caso.json
    python -m saltfines campaign caso.json matriz.txt --out resultados.csv

Catalogo de fisicas, cenarios e quimica:

    python -m saltfines physics [--mechanism NOME]
    python -m saltfines cases [--case NOME]
    python -m saltfines batch --quick --group escada
    python -m saltfines chemistry [--calibration ARQ.json]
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

# Os modulos que importam o Firedrake (model, outputs, fivespot, verification)
# sao importados dentro dos comandos que os usam, para que `saltfines
# template`, `campaign --check`, `physics`, `cases` e `chemistry` funcionem
# numa maquina sem ele.

REGUA = "=" * 74


# ---------------------------------------------------------------------------
# Utilitarios de argumento
# ---------------------------------------------------------------------------
def parse_overrides(pares: Sequence[str]) -> Dict[str, Any]:
    """Converte `--set nome=valor` usando o tipo declarado em `Params`.

    A conversao e a mesma dos casos em JSON: virgula decimal e aceita, e um
    interruptor so aceita true/false (e sinonimos); qualquer outra coisa e
    recusada, em vez de virar False em silencio.
    """
    from .blackbox import _CAMPOS, _coerce

    saida: Dict[str, Any] = {}
    for par in pares or ():
        if "=" not in par:
            raise SystemExit(f"--set espera nome=valor, recebeu {par!r}")
        nome, _, bruto = par.partition("=")
        nome = nome.strip()
        if nome not in _CAMPOS:
            disponiveis = ", ".join(sorted(_CAMPOS))
            raise SystemExit(f"parametro desconhecido: {nome!r}\n"
                             f"disponiveis: {disponiveis}")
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
# Relatorios
# ---------------------------------------------------------------------------
def print_resolution(m, min_cells: float = 5.0) -> None:
    """Escalas de comprimento da cinetica contra o tamanho de celula."""
    limitante = m.limiting_scale()
    print(f"[malha ] dx = {m.p.dx:g} ({m.p.mesh_cells} celulas); "
          "escalas fisicas da cinetica:")
    for s in m.length_scales():
        if s.name == limitante.name:
            marca = "  <-- limitante"
        else:
            marca = f"  ({s.note})" if s.note else ""
        print(f"         {s.name:30s} = {s.length:7.3f}  "
              f"({s.cells:6.1f} celulas){marca}")
    if limitante.cells < min_cells:
        print(f"[AVISO ] a escala limitante tem so {limitante.cells:.1f} "
              f"celulas; use >= {m.cells_recommended(min_cells)} celulas para "
              "os observaveis convergirem de forma monotona.")


def run_case(p: Params, t_end_pvi: float = PVI_PADRAO,
             sample_pvi: float = AMOSTRAGEM_PADRAO,
             outdir="resultados_padrao", prefix: str = "padrao",
             echo: bool = True):
    """Roda um caso, grava as saidas e devolve o modelo.

    E a rotina usada tanto pelo subcomando `run` quanto por scripts externos,
    para que os dois produzam exatamente o mesmo conjunto de arquivos.

    O diretorio padrao NAO e mais `resultados_v3`: la esta a rodada armazenada
    do caso legado, que a validacao contra o PHREEQC le, e o `Recorder` grava
    `<prefixo>_params.json` ja ao abrir. Para escrever ali, passe-o de
    proposito.
    """
    from .blackbox import sample_count
    from .model import Model
    from .outputs import Recorder

    m = Model(p)
    if echo:
        print(f"[caso  ] L = {p.domain_length:g} | {p.mesh_cells} celulas | "
              f"phi0 = {p.porosidade:g} | omega_0 = {p.omega_0:g} | "
              f"tau_salt = {p.tau_salt:g} | ate {t_end_pvi:g} PVI")
        if p.use_pressure_control:
            print(f"[injecao] vazao limitada pela pressao no poco: teto "
                  f"{p.pressure_ceiling:g} vezes a sobrepressao inicial")
        print_resolution(m)

    rec = Recorder(m, outdir, prefix=prefix)
    obs = rec.sample()
    # Amostragem por indice: comparar floats acumulados geraria um ultimo
    # intervalo degenerado ou um laco que nao termina. A contagem e a mesma
    # de `blackbox.evaluate`, para que os dois cheguem ao mesmo PVI.
    n_amostras = sample_count(t_end_pvi, sample_pvi)
    for i in range(1, n_amostras + 1):
        m.advance_to_pvi(min(i * sample_pvi, t_end_pvi))
        obs = rec.sample()
        if echo:
            # com controle por pressao, a vazao e a sobrepressao relativas e o
            # tempo, que deixa de ser proporcional ao PVI
            controle = (f"u/u0 {obs['u_ratio']:6.3f} | p/p0 {obs['p_ratio']:6.3f}"
                        f" | t {m.t:9.3f} | " if p.use_pressure_control else "")
            print(f"  PVI {obs['pvi']:7.4f} | K_glob/k0 {obs['k_glob']:8.5f} | "
                  f"J {obs['J']:7.3f} | s {obs['skin_k']:9.3f} | "
                  f"RD {obs['RD']:7.3f} | FD {obs['FD']:6.3f} | "
                  f"{controle}passos {m.n_steps:6d}")

    caminhos = rec.close()
    if echo:
        print(f"\n[balanco] sal {obs['salt_err']:+.2e} | "
              f"finos {obs['fines_err']:+.2e} | "
              f"agua {obs['water_err']:+.2e} (mede a hipotese de u uniforme)")
        print(f"[skin   ] s = {obs['skin_k']:.3f} | s aparente = "
              f"{obs['skin_ap']:.3f} | RD = {obs['RD']:.3f} | "
              f"IP/IP_0 = {obs['IP_ratio']:.4f} | FD = {obs['FD']:.4f}")
        for nome, caminho in caminhos.items():
            print(f"[saida  ] {nome:7s} {caminho}")
    return m


def cmd_run(args) -> None:
    run_case(build_params(args), t_end_pvi=args.pvi, sample_pvi=args.sample,
             outdir=args.outdir, prefix=args.prefix)


def cmd_fivespot(args) -> None:
    """Quarto de five-spot 2D: a mesma fisica com Darcy misto acoplado.

    A malha vem de arquivo (`exemplos/fivespot.msh`, feita pelo gerador
    `exemplos/fivespot_mesh_generator.py`), com os
    marcadores 1 = injetor, 2 = produtor, 3 = parede. `--cells` nao existe
    aqui, mas `--set` e `--params` valem, porque os parametros de fisica sao
    os mesmos do 1D.
    """
    from . import fivespot as fs

    malha = Path(args.mesh)
    if not malha.is_file():
        raise SystemExit(f"malha nao encontrada: {malha}")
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
        print(f"[params ] gravado em {args.json}")
        return
    print(json.dumps(p.to_dict(), indent=2, sort_keys=True, ensure_ascii=False))
    print("\nfatores tipicos de campanha:")
    for nome, valor in factor_defaults().items():
        print(f"  {nome:16s} {valor:g}")


def cmd_verify(args) -> None:
    from . import verification as ver
    from .model import Model

    rapido = args.quick
    print(REGUA)
    print("VERIFICACAO" + ("  (modo rapido)" if rapido else ""))
    print(REGUA)

    err = ver.flash_identity_error()
    print(f"[1] identidade do flash: erro maximo = {err:.3e} "
          f"({'OK' if err < 1e-12 else 'FALHOU'})")

    print("    (estudos [2], [4] e [5] sobre o caso legado, que forma a zona "
          "seca em\n     fracoes de PVI; ver verification.py)")
    print("[2] limite cinetico tau_salt -> 0 (degenera no flash instantaneo):")
    print("      tau_s | sal solido | fracao suspensa | centroide - frente seca")
    taus = (0.5, 0.05) if rapido else (2.0, 0.5, 0.1, 0.02)
    celulas = 100 if rapido else 200
    pvi = 0.1 if rapido else 0.2
    for pt in ver.kinetic_limit(pvi=pvi, taus=taus, cells=celulas):
        print(f"      {pt.tau:5.2f} | {pt.solid:10.5f} | "
              f"{pt.suspended_fraction:15.4e} | {pt.deposit_offset:10.3f}")

    print("[3] escalas de comprimento na malha padrao:")
    print_resolution(Model(Params()))

    if not rapido:
        print("[4] refinamento conjunto dt~dx a Courant constante (PVI 0.3):")
        niveis = ver.grid_refinement()
        for n in niveis:
            print(f"      {n.cells:5d} celulas, dt {n.dt:6.4f} | "
                  f"K_glob/k0 = {n.k_glob:.6f} | s = {n.skin:9.3f}")
        ordem_k = ver.observed_order([n.k_glob for n in niveis])
        ordem_s = ver.observed_order([n.skin for n in niveis])
        print(f"      ordem observada: K_glob {ordem_k:.2f} | "
              f"skin {ordem_s:.2f}")
        print(LEITURA_ORDEM)

    print(f"[5] balancos de massa (PVI {pvi:g}):")
    for nome, erro in ver.mass_balance(pvi=pvi,
                                       cells=200 if rapido else 400).items():
        esperado = "OK" if abs(erro) < 1e-8 else "VERIFICAR"
        rotulo = {"salt_err": "sal", "fines_err": "finos",
                  "water_err": "agua"}.get(nome, nome)
        if rotulo == "agua":
            print(f"      {rotulo:6s} = {erro:+.3e} "
                  "(defeito esperado: mede a hipotese H3)")
        else:
            print(f"      {rotulo:6s} = {erro:+.3e} ({esperado})")
    print(REGUA)


LEITURA_ORDEM = """      LEITURA. Duas coisas limitam a ordem, e vale separa-las.
      (i) Os tres niveis acima (dx de 0.67 a 0.17) NAO resolvem o comprimento
          de cristalizacao do caso base (0.67, ou 1 a 4 celulas). Com a escala
          sub-resolvida os incrementos CRESCEM com o refino e a ordem sai
          negativa, o que nao e uma ordem. Resolvendo as escalas (tau_salt
          maior, ou a malha padrao de 1000 celulas) a convergencia volta a ser
          monotona.
      (ii) Mesmo entao a ordem fica em torno de 0.5 e nao de 1. Isso nao e
          defeito de implementacao: e o limite de Kuznetsov para esquemas
          monotonos de primeira ordem em solucoes com choque, e os observaveis
          dependem da posicao de duas descontinuidades (o choque de
          Buckley-Leverett e a frente de secagem). Para segunda ordem seria
          preciso DG1 com limitador de inclinacao, que o residuo ja admite sem
          reescrita."""


# ---------------------------------------------------------------------------
# Caixa preta: um caso em JSON, uma campanha sobre uma matriz de ensaios
# ---------------------------------------------------------------------------
def cmd_template(args) -> None:
    from .blackbox import CaseFile

    destino = Path(args.arquivo)
    if destino.exists() and not args.force:
        raise SystemExit(f"{destino} ja existe; use --force para sobrescrever")
    over = parse_overrides(args.set)
    if args.cells:
        over["mesh_cells"] = args.cells
    CaseFile.template(**over).save(destino)
    print(f"[caso   ] gravado em {destino}")
    print(f"          edite os valores e rode: python -m saltfines evaluate "
          f"{destino}")


def _load_case(args):
    """Le o caso da linha de comando e aplica --pvi, --cells e --set."""
    from .blackbox import CaseFile

    # Os --set primeiro: um erro de digitacao aparece antes de ler o caso.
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
        # Falhar por um caminho invalido ANTES de simular por minutos.
        saida = Path(args.out)
        saida.parent.mkdir(parents=True, exist_ok=True)
        with open(saida, "a", encoding="utf-8"):
            pass
    print(f"[caso   ] {args.caso} | resposta {caso.resposta} | ate "
          f"{caso.pvi:g} PVI | {p.mesh_cells} celulas")

    def amostra(pvi, valor, passos):
        print(f"\r  PVI {pvi:7.4f} | {caso.resposta} {valor:12.6g} | "
              f"passos {passos:6d}", end="", flush=True)

    ev = bb.evaluate(caso, over, on_sample=amostra,
                     on_fail="raise" if args.raise_ else "nan")
    print()
    if ev.ok:
        o = ev.observaveis
        print(f"[skin   ] s = {o['skin_k']:.3f} | s aparente = "
              f"{o['skin_ap']:.3f} | RD = {o['RD']:.3f} | "
              f"IP/IP_0 = {o['IP_ratio']:.4f} | FD = {o['FD']:.4f}")
        print(f"[balanco] sal {o['salt_err']:+.2e} | finos "
              f"{o['fines_err']:+.2e} | agua {o['water_err']:+.2e}")
        print(f"[tempo  ] {ev.tempo_s:.1f} s | {ev.passos} passos | "
              f"{ev.cortes} corte(s)")
        print(f"\n{caso.resposta} = {ev.resposta:.6g}")
    else:
        print(f"[FALHA  ] {ev.erro}")
    if args.out:
        Path(args.out).write_text(
            json.dumps(ev.to_dict(), indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n",
            encoding="utf-8")
        print(f"[saida  ] {args.out}")
    if not ev.ok:
        raise SystemExit(1)


def cmd_campaign(args) -> None:
    from . import blackbox as bb

    caso, over = _load_case(args)

    if args.check:
        # Ensaio a ensaio, o que vai ser simulado: valida caso e matriz sem
        # rodar nada. E o que se faz antes de deixar uma campanha de horas.
        c, ensaios, planos = bb.plan_campaign(caso, args.matriz, over)
        print(f"[check  ] caso valido | resposta {c.resposta} | ate "
              f"{c.pvi:g} PVI | {c.params().mesh_cells} celulas | "
              f"{len(ensaios)} ensaios | {len(c.fatores)} fator(es)")
        for e in ensaios:
            valores = ", ".join(
                f"{k}={v:g}" if isinstance(v, float) else f"{k}={v}"
                for k, v in planos[e.std_order].items())
            print(f"  StdOrder {e.std_order:4d} (RunOrder {e.run_order:4d}): "
                  f"{valores}")
        print("[check  ] nada foi simulado; remova --check para rodar")
        return

    def evento(tipo, d):
        if tipo == "inicio":
            print(f"[campanha] {d['total']} ensaios | {d['pendentes']} "
                  f"pendentes | {d['recuperados']} recuperados | "
                  f"{d['workers']} processo(s)")
            print(f"[campanha] tabela: {d['csv']}")
            print(f"[campanha] caso resolvido: {d['caso']}", flush=True)
        elif tipo == "ensaio_inicio" and args.workers <= 1:
            e = d["ensaio"]
            print(f"--- StdOrder {e.std_order} (RunOrder {e.run_order}) ---",
                  flush=True)
        elif tipo == "ensaio_fim":
            e, ev = d["ensaio"], d["avaliacao"]
            eta = ("" if math.isnan(d["eta_s"])
                   else f" | ETA {d['eta_s'] / 3600:.2f} h")
            marca = "" if ev.ok else f"   [!] FALHOU: {ev.erro[:90]}"
            print(f"[{d['feitos']:4d}/{d['total']}] StdOrder "
                  f"{e.std_order:4d} | {caso.resposta} = {ev.resposta:12.6g} "
                  f"| {ev.tempo_s / 60:5.1f} min{eta}{marca}", flush=True)
        elif tipo == "fim":
            r = d["resumo"]
            print(f"[campanha] concluida: {r.concluidos}/{r.total} ensaios, "
                  f"{r.falhas} falha(s), {r.tempo_s / 3600:.2f} h nesta "
                  "sessao")
            print(f"[saida  ] {r.csv}")

    resumo = bb.run_campaign(caso, args.matriz, args.out, overrides=over,
                             workers=args.workers, resume=not args.no_resume,
                             formato=args.formato, on_event=evento,
                             fail_fast=0 if args.no_fail_fast else 3)
    if resumo.falhas:
        # A tabela esta completa e gravada; o codigo de saida 2 avisa um
        # script que houve ensaios com falha.
        raise SystemExit(2)


# ---------------------------------------------------------------------------
# Catalogo de fisicas, cenarios e quimica
# ---------------------------------------------------------------------------
def cmd_physics(args) -> None:
    from . import physics

    if args.mechanism:
        m = physics.get(args.mechanism)
        print(f"{m.name}: {m.title}\n")
        print(textwrap.fill(m.doc, 74))
        print(f"\n  lei      {m.law}")
        print(f"  onde     {m.where}")
        print(f"  knobs    {', '.join(m.knobs)}")
        if m.switchable:
            desliga = ", ".join(f"{k}={v}" for k, v in m.off.items())
            print(f"  desliga  {desliga}")
        else:
            print("  desliga  (nao desligavel)")
        if m.silences:
            print(f"  zera     {', '.join(m.silences)}")
        if m.needs:
            print(f"  precisa  {', '.join(m.needs)}")
        if m.note:
            print("  nota     " + textwrap.fill(m.note, 74,
                                               subsequent_indent=" " * 11))
        return
    print(f"{'mecanismo':28s} {'desliga com':34s} zera")
    for m in physics.catalogue():
        if m.switchable:
            desliga = ", ".join(f"{k}={v}" for k, v in m.off.items())
        else:
            desliga = "(nao desligavel)"
        print(f"{m.name:28s} {desliga:34s} {', '.join(m.silences) or '-'}")
    print("\ndetalhe de um mecanismo: python -m saltfines physics "
          "--mechanism NOME")


def cmd_cases(args) -> None:
    from . import cases

    if args.case:
        c = cases.get(args.case)
        print(f"{c.name} [{c.group}]\n")
        print(textwrap.fill(c.doc, 74))
        print(f"\n  desliga    {', '.join(c.off) or '-'}")
        if c.overrides:
            print(f"  overrides  {dict(c.overrides)}")
        print(f"  pvi        {c.pvi:g}")
        print("  invariantes:")
        for chk in c.checks:
            print("    - " + textwrap.fill(chk.doc, 68,
                                          subsequent_indent=" " * 6))
        return
    print("catalogo sobre o caso legado (Params.legado()); o caso padrao e o "
          "de caso_base.json\n")
    for grupo in ("escada", "isolamento", "referencia"):
        print(f"[{grupo}]")
        for nome in cases.names():
            try:
                c = cases.get(nome)
            except Exception as exc:                          # noqa: BLE001
                print(f"  {nome:18s} (indisponivel: {exc})")
                continue
            if c.group == grupo:
                print(f"  {c.name:18s} {textwrap.shorten(c.doc, 54)}")
    print("\ndetalhe de um cenario: python -m saltfines cases --case NOME")


def cmd_batch(args) -> None:
    from . import cases

    alvo = None
    if args.case:
        alvo = [cases.get(n) for n in args.case]
    elif args.group:
        alvo = [c for c in cases.all_cases() if c.group == args.group]
        if not alvo:
            raise SystemExit(f"grupo desconhecido: {args.group!r}")
    linhas = []

    def echo(c, r):
        falhas = r.failures()
        s = r.summary()
        estado = "OK" if not falhas else "FALHOU: " + "; ".join(falhas)
        print(f"  {c.name:18s} skin {s['skin']:9.3f} | k_glob "
              f"{s['k_glob']:.5f} | Sa {s['Sa']:.5f} | Sf {s['Sf']:.5f} | "
              f"{estado}", flush=True)
        linhas.append({"caso": c.name, **s, "falhas": len(falhas)})

    print(f"[lote   ] perfil {'rapido' if args.quick else 'completo'} | "
          "base: caso legado (Params.legado(); ver cases.py)")
    resultados = cases.run_batch(alvo, quick=args.quick, echo=echo)
    cruz = cases.cross_failures(resultados)
    if cruz:
        print("[cruzadas] falharam:")
        for doc in cruz:
            print("  - " + textwrap.fill(doc, 70, subsequent_indent=" " * 4))
    else:
        print("[cruzadas] todas as comparacoes entre casos passaram")
    if args.csv and linhas:
        destino = Path(args.csv)
        destino.parent.mkdir(parents=True, exist_ok=True)
        with open(destino, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(linhas[0]))
            w.writeheader()
            w.writerows(linhas)
        print(f"[saida  ] {destino}")


def cmd_chemistry(args) -> None:
    from .chemistry import unit_audit, write_calibration

    a = unit_audit()
    d = a.to_dict()
    c = d["conditions"]
    print(f"[quimica] {c['temperature_c']:g} C, {c['pressure_bar']:g} bar, "
          f"base {c['database']}; base declarada pela fonte do modelo: "
          f"{d['documented_basis']}")
    print("[quimica] constantes auditadas: as do caso LEGADO "
          "(Params.legado()). O caso\n          padrao ja esta nas bases de "
          "volume, com c_s na salmoura saturada em CO2\n          (ver o "
          "docstring de Params).")

    def num(v):
        return f"{v:10.5f}" if v == v else f"{'-':>10s}"

    print(f"\n{'parametro':10s} {'declarado':>10s} {'massico':>10s} "
          f"{'vol.ap.':>10s} {'cristal':>10s} {'alvo':>8s} {'decl/alvo':>10s}  "
          "base inferida  evidencia")
    for f in a.findings:
        rt = f.ratio_target
        razao = f"{rt:9.3f}x" if rt == rt else f"{'-':>10s}"
        print(f"{f.name:10s} {num(f.declared)} {num(f.mass_basis)} "
              f"{num(f.volume_basis)} {num(f.crystal_basis)} {f.target:>8s} "
              f"{razao}  {f.inferred_basis:14s} {f.evidence}")
    print(f"\n[quimica] fator sobre o sal depositado: "
          f"{a.salt_inventory_factor:.3f}")
    print(f"[quimica] correcoes (base de cristal): "
          f"{ {k: round(v, 5) for k, v in a.corrections().items()} }")
    if args.calibration:
        print(f"[quimica] calibracao gravada em "
              f"{write_calibration(a, args.calibration)}")
        print("[AVISO  ] as correcoes valem sobre o caso LEGADO. Lidas com "
              "--params, completam o\n          caso padrao, que ja tem "
              "outras constantes, e trocam c_s para a base sem\n          CO2 "
              "(o inicio da cristalizacao erra 2,4 %). Para o cenario "
              "`calibrado`,\n          use `saltfines batch --case calibrado`.")
    if args.refresh or args.benchmarks:
        from .chemistry import benchmarks, phreeqc

        phreeqc.require()
        if args.refresh:
            phreeqc.refresh()
            print("[quimica] tabela regenerada pelo PHREEQC")
        if args.benchmarks:
            for nome, fn in (("convencao de fugacidade",
                              benchmarks.fugacity_convention),
                             ("pitzer x phreeqc.dat",
                              benchmarks.database_comparison),
                             ("CO2 em agua pura", benchmarks.co2_solubility_check),
                             ("halita", benchmarks.halite_solubility_check),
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
        description="Injecao de CO2 em aquifero salino com precipitacao "
                    "cinetica de sal e migracao de finos.")
    sub = ap.add_subparsers(dest="comando", required=True)

    def comuns(sp, cells: bool = True):
        if cells:
            sp.add_argument("--cells", type=int, default=None,
                            help="numero de celulas (sobrepoe o caso base)")
        sp.add_argument("--set", action="append", metavar="NOME=VALOR",
                        help="sobrepoe qualquer parametro; repetivel")
        sp.add_argument("--params", metavar="ARQ.json",
                        help="le o caso de um JSON antes dos --set")

    sp = sub.add_parser("run", help="roda um caso e grava saidas")
    comuns(sp)
    sp.add_argument("--pvi", type=float, default=PVI_PADRAO,
                    help=f"PVI final (padrao {PVI_PADRAO:g}, o do caso padrao)")
    sp.add_argument("--sample", type=float, default=AMOSTRAGEM_PADRAO,
                    help="intervalo de amostragem em PVI (padrao "
                         f"{AMOSTRAGEM_PADRAO:g}, o mesmo de caso_base.json)")
    sp.add_argument("--outdir", default="resultados_padrao",
                    help="diretorio de saida (resultados_v3 guarda a rodada "
                         "do caso legado; nao o use para o caso padrao)")
    sp.add_argument("--prefix", default="padrao", help="prefixo dos arquivos")
    sp.set_defaults(func=cmd_run)

    sp = sub.add_parser("fivespot",
                        help="roda um quarto de five-spot 2D (Darcy acoplado)")
    comuns(sp, cells=False)
    sp.add_argument("--mesh", required=True, metavar="ARQ.msh",
                    help="malha com os marcadores 1=injetor 2=produtor "
                         "3=parede")
    sp.add_argument("--pvi", type=float, default=0.2, help="PVI final")
    sp.add_argument("--sample", type=float, default=0.02,
                    help="intervalo de amostragem em PVI")
    sp.add_argument("--outdir", default="resultados_fivespot",
                    help="diretorio de saida")
    sp.add_argument("--prefix", default="fivespot",
                    help="prefixo dos arquivos")
    sp.add_argument("--rate", type=float, default=1.0,
                    help="vazao injetada Q, que fixa a escala de PVI")
    sp.add_argument("--well-radius", type=float, default=0.1,
                    help="raio do poco no campo radial do injetor")
    sp.add_argument("--inlet-center", type=float, nargs=2, default=(0.0, 0.0),
                    metavar=("X", "Y"),
                    help="centro do injetor; precisa casar com a malha")
    sp.add_argument("--pressure-every", type=int, default=1,
                    help="passos de transporte entre solucoes de pressao "
                         "(IMPES; 1 resolve a cada passo)")
    sp.add_argument("--no-skin-ref", action="store_true",
                    help="omite o solver de referencia sem dano; poupa metade "
                         "das solucoes de Darcy, mas nao ha skin_k/skin_mob")
    sp.set_defaults(func=cmd_fivespot)

    sp = sub.add_parser("verify", help="roda a verificacao")
    sp.add_argument("--quick", action="store_true",
                    help="omite o refinamento de malha (segundos, nao minutos)")
    sp.set_defaults(func=cmd_verify)

    sp = sub.add_parser("resolution",
                        help="escalas da cinetica contra o tamanho de celula")
    comuns(sp)
    sp.set_defaults(func=cmd_resolution)

    sp = sub.add_parser("params", help="mostra ou grava o caso base")
    comuns(sp)
    sp.add_argument("--json", metavar="ARQ.json", help="grava em vez de exibir")
    sp.set_defaults(func=cmd_params)

    # --- caixa preta ---------------------------------------------------
    sp = sub.add_parser("template",
                        help="grava um caso base em JSON para editar")
    sp.add_argument("arquivo", nargs="?", default="caso_base.json",
                    metavar="CASO.json")
    sp.add_argument("--cells", type=int, default=None,
                    help="numero de celulas gravado no caso")
    sp.add_argument("--set", action="append", metavar="NOME=VALOR",
                    help="valor gravado no caso; repetivel")
    sp.add_argument("--force", action="store_true",
                    help="sobrescreve se o arquivo existir")
    sp.set_defaults(func=cmd_template)

    def caso_args(sp):
        sp.add_argument("caso", metavar="CASO.json",
                        help="caso gerado por `template` e editado")
        sp.add_argument("--pvi", type=float, default=None,
                        help="horizonte em PVI (sobrepoe o do caso)")
        sp.add_argument("--cells", type=int, default=None,
                        help="numero de celulas (sobrepoe o do caso)")
        sp.add_argument("--set", action="append", metavar="NOME=VALOR",
                        help="sobrepoe qualquer parametro; repetivel")

    sp = sub.add_parser("evaluate",
                        help="roda um caso e devolve a resposta (skin)")
    caso_args(sp)
    sp.add_argument("--out", metavar="ARQ.json",
                    help="grava a avaliacao completa em JSON")
    sp.add_argument("--raise", dest="raise_", action="store_true",
                    help="propaga excecoes em vez de relatar a falha")
    sp.set_defaults(func=cmd_evaluate)

    sp = sub.add_parser("campaign",
                        help="roda uma matriz de ensaios e grava a tabela")
    caso_args(sp)
    sp.add_argument("matriz", metavar="MATRIZ",
                    help="matriz de ensaios (Design-Expert .txt ou .csv)")
    sp.add_argument("--out", required=True, metavar="ARQ.csv",
                    help="tabela de resultados; e retomada se existir")
    sp.add_argument("--workers", type=int, default=1,
                    help="processos em paralelo (um Firedrake por processo)")
    sp.add_argument("--formato", choices=("br", "en"), default="br",
                    help="CSV: br = ';' e decimal ',' (Excel/Minitab pt-BR); "
                         "en = ',' e '.'")
    sp.add_argument("--no-resume", action="store_true",
                    help="ignora resultados anteriores e refaz tudo")
    sp.add_argument("--no-fail-fast", action="store_true",
                    help="nao aborta apos 3 falhas instantaneas seguidas")
    sp.add_argument("--check", action="store_true",
                    help="so valida o caso e a matriz e lista os valores de "
                         "cada ensaio; nao simula")
    sp.set_defaults(func=cmd_campaign)

    # --- catalogo, cenarios e quimica -----------------------------------
    sp = sub.add_parser("physics", help="catalogo de mecanismos fisicos")
    sp.add_argument("--mechanism", metavar="NOME", help="detalha um mecanismo")
    sp.set_defaults(func=cmd_physics)

    sp = sub.add_parser("cases", help="cenarios prontos e suas invariantes")
    sp.add_argument("--case", metavar="NOME", help="detalha um cenario")
    sp.set_defaults(func=cmd_cases)

    sp = sub.add_parser("batch", help="roda o lote de cenarios")
    sp.add_argument("--quick", action="store_true",
                    help="perfil rapido (dominio e horizonte menores)")
    sp.add_argument("--group", choices=("escada", "isolamento", "referencia"),
                    help="so um grupo de cenarios")
    sp.add_argument("--case", action="append", metavar="NOME",
                    help="so este cenario; repetivel")
    sp.add_argument("--csv", metavar="ARQ.csv", help="grava o resumo")
    sp.set_defaults(func=cmd_batch)

    sp = sub.add_parser("chemistry",
                        help="auditoria de unidades das constantes de "
                             "equilibrio (PHREEQC offline)")
    sp.add_argument("--calibration", metavar="ARQ.json",
                    help="grava as constantes convertidas")
    sp.add_argument("--benchmarks", action="store_true",
                    help="roda os casos-teste (requer phreeqpython)")
    sp.add_argument("--refresh", action="store_true",
                    help="regenera a tabela (requer phreeqpython)")
    sp.set_defaults(func=cmd_chemistry)
    return ap


def main(argv=None) -> None:
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except (ValueError, FileNotFoundError, KeyError, PermissionError,
            RuntimeError) as exc:
        # Erros de uso (caso mal formado, matriz errada, arquivo ausente,
        # retomada recusada) saem como uma linha, nao como traceback. Erros
        # de programacao continuam mostrando o traceback.
        raise SystemExit(f"erro: {exc}") from None
