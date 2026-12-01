# -*- coding: utf-8 -*-
"""V09 - gerador do D3 a 50 C / 150 atm, sem PhreeqcRM (porta de 04_dryout_1D_mecanismos/D3_gera_adveccao_gas.py).

O que faz
---------
Emula o CO2 seco atravessando N celulas de salmoura residual imovel (1 kgw por celula, NaCl 2,5568 mol/kgw,
saturada em CO2 a 150 atm, pitzer.dat, 50 C, `Halite 0 0`). A cada pacote k, dn mol de CO2 seco entram na
primeira celula ainda molhada (GAS_PHASE nova + REACTION CO2) e o gas umido que sai da celula i
(SAVE gas_phase 100+i) entra na celula seguinte (USE gas_phase). Celula com W < `wret` e aposentada.

Diferenca em relacao ao original: o original escolhe dn com a agua W devolvida pelo PhreeqcRM
(dn = min(dnmax, frac * W1 / (M_w y/(1-y))), y = y_H2O do pacote anterior na 1a celula molhada). Como o RM nao existe
nesta maquina, o mesmo laco roda no CLI: cada trecho de 1 a 5 pacotes e uma execucao do CLI que le o estado
(solucoes e fases de equilibrio) de um arquivo DUMP da execucao anterior e grava o novo estado. Depois de escolhida
a sequencia inteira de dn, o gerador escreve UM .pqi autocontido (sem DUMP) com todos os pacotes; roda_phreeqc.py
roda esse arquivo de uma vez e confere que reproduz as linhas do laco (a saida oficial vem do .pqi unico).

Parada: quando `ndry` celulas foram aposentadas (padrao 7, "cerca de 7 celulas").

Uso:
    python3 gera_d3_50C.py [--tag base] [--ncel 10] [--dnmax 200]
        [--frac 0.2] [--wret 2e-3] [--ndry 7]
Grava: pqi/v09_D3_50C_150atm[_<tag>].pqi (o padrao `base` nao leva sufixo) e
       resultados/pq_laco_<tag>.csv (linhas do laco, uma por pacote e celula).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time

AQUI = os.path.dirname(os.path.abspath(__file__))
DB = (RP.PHREEQC_DATABASE_DIR + "/pitzer.dat")
PHREEQC = RP.PHREEQC
MW = 0.0180153            # kg/mol
T_C, P_ATM, M_NACL = 50.0, 150.0, 2.5568
LOGP = math.log10(P_ATM)
HEADS = ("pacote CO2_acum_mol dn_mol celula W_kgw Na_molal halita_mol CO2_aq_molal pH aw yH2O_saida "
         "nH2O_gas nCO2_gas SI_CO2g")


def bloco_inicial(n):
    L = ["PRINT", " -reset false", " -user_print true",
         "KNOBS   # mais iteracoes e passo maior: ajuda a convergencia perto da secagem",
         " -iterations 800", " -step_size 10", " -diagonal_scale true",
         f"SOLUTION 1-{n}  salmoura residual (W0 = 1 kgw por celula)", " units mol/kgw", f" temp {T_C:g}",
         f" pressure {P_ATM:g}   # atm", " pH 7 charge", f" Na {M_NACL}", f" Cl {M_NACL}", " C(4) 0.001", "END"]
    for i in range(1, n + 1):
        L += [f"USE solution {i}", f"EQUILIBRIUM_PHASES {200 + i}",
              f" CO2(g) {LOGP:.5f} 10   # salmoura residual saturada em CO2 a {P_ATM:g} atm",
              f"SAVE solution {i}", "END"]
    L += [f"EQUILIBRIUM_PHASES 1-{n}", " Halite 0 0", "END"]
    return L


def bloco_saida(arq):
    # SELECTED_OUTPUT e USER_PUNCH (so cabecalhos) definidos juntos, antes dos pacotes (convencao do checar_pqi)
    return ["SELECTED_OUTPUT 1", f" -file {arq}", " -reset false",
            "USER_PUNCH 1   # so os cabecalhos (cada simulacao abaixo redefine o programa)",
            " -headings " + HEADS, " -start", " 10 REM", " -end", "END"]


def pacote(i, k, q_acum, dn, primeira, gas_ant):
    L = [f"USE solution {i}", f"USE equilibrium_phases {i}"]
    if primeira:
        L += ["GAS_PHASE 101   # CO2 seco novo (vazio; os mols vem da REACTION)", " -fixed_pressure",
              f" -pressure {P_ATM:g}", " CO2(g) 0", " H2O(g) 0", "REACTION 101", " CO2 1", f" {dn:.6g} moles"]
    else:
        L += [f"USE gas_phase {gas_ant}"]
    L += ["USER_PUNCH 1", " -headings " + HEADS, " -start",
          f" 10 PUNCH {k}, {q_acum:.6g}, {dn:.6g}, {i}",
          ' 20 ng = GAS("CO2(g)") + GAS("H2O(g)")', " 30 y = 0",
          ' 40 IF ng > 0 THEN y = GAS("H2O(g)") / ng',
          ' 50 PUNCH TOT("water"), TOT("Na"), EQUI("Halite"), TOT("C(4)"), -LA("H+"), ACT("H2O"), y',
          ' 60 PUNCH GAS("H2O(g)"), GAS("CO2(g)"), SI("CO2(g)")', " -end",
          f"SAVE solution {i}", f"SAVE equilibrium_phases {i}", f"SAVE gas_phase {100 + i}", "END"]
    return L


def roda_cli(texto, sel_nome="trecho.sel"):
    """Roda o texto no CLI num diretorio temporario. Devolve (linhas, dump, pqo)."""
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "e.pqi"), "w").write(texto)
        subprocess.run([PHREEQC, "e.pqi", "e.pqo", DB], cwd=d, capture_output=True)
        pqo = open(os.path.join(d, "e.pqo"), errors="replace").read()
        rows = []
        sel = os.path.join(d, sel_nome)
        if os.path.exists(sel):
            ls = [l.rstrip("\n").split("\t") for l in open(sel)]
            h = [x.strip() for x in ls[0]]
            for l in ls[1:]:
                if len(l) >= len(h) and l[0].strip():
                    rows.append({a: float(b) for a, b in zip(h, l) if b.strip() != ""})
        dump = os.path.join(d, "estado.dmp")
        dump_txt = open(dump).read() if os.path.exists(dump) else ""
    return rows, dump_txt, pqo


def constroi(a, fatores):
    """Laco de geracao (trechos de 1 a 5 pacotes, estado por DUMP). `fatores` = {pacote: fator} aplicado a dn."""
    n = a.ncel
    ini = bloco_inicial(n)
    dump_cmd = ["DUMP", " -file estado.dmp", f" -solution 1-{n}", f" -equilibrium_phases 1-{n}", "END"]
    rows, dump_txt, pqo = roda_cli("\n".join(["DATABASE " + DB] + ini + dump_cmd) + "\n")
    if "ERROR" in pqo or not dump_txt:
        sys.exit("falha no bloco inicial:\n" + pqo[pqo.find("ERROR"):][:600])
    corpo, todas, sims = [], [], []
    ativo = list(range(1, n + 1))
    W = {i: 1.0 for i in ativo}
    y_est = 0.0070
    q, k, falhas = 0.0, 0, 0
    retir = {}
    dn_fator = 1.0
    t0 = time.time()
    while len(retir) < a.ndry:
        w1 = W[ativo[0]]
        npac = a.trecho if w1 > 0.3 else 1
        if any((k + 1 + j) in fatores for j in range(npac)):
            npac = 1
        for tent in range(8):
            txt, qq, kk = [], q, k
            for j in range(npac):
                dn = min(a.dnmax, a.frac * w1 / (MW * y_est / (1 - y_est))) * dn_fator * fatores.get(kk + 1, 1.0)
                dn = float(f"{dn:.4g}")
                kk += 1
                qq += dn
                gas_ant = None
                for jj, i in enumerate(ativo):
                    txt += pacote(i, kk, qq, dn, jj == 0, gas_ant)
                    gas_ant = 100 + i
            trecho = (["DATABASE " + DB] + ["KNOBS", " -iterations 800", " -step_size 10", " -diagonal_scale true"]
                      + [dump_txt, "END"] + bloco_saida("trecho.sel") + txt
                      + ["DUMP", " -file estado.dmp", f" -solution 1-{n}", f" -equilibrium_phases 1-{n}", "END"])
            rows, novo_dump, pqo = roda_cli("\n".join(trecho) + "\n")
            if "ERROR" not in pqo and len(rows) == npac * len(ativo) and novo_dump:
                break
            falhas += 1
            npac = 1
            dn_fator *= 0.5
        else:
            sys.exit(f"FALHA definitiva a partir do pacote {k + 1}")
        dn_fator = 1.0
        dump_txt = novo_dump
        for j in range(kk - k):
            sims.append(len(ativo))
        corpo += txt
        todas += rows
        k, q = kk, qq
        for r in rows:
            W[int(r["celula"])] = r["W_kgw"]
        ult = [r for r in rows if int(r["pacote"]) == k]
        y_est = max(ult[0]["yH2O_saida"], 1e-4)
        for i in list(ativo):
            if W[i] < a.wret:
                ativo.remove(i)
                retir[i] = (k, q)
    return ini, corpo, todas, sims, retir, k, q, falhas


def sel_nome_de(a):
    """[revisao 1] nome do .sel distinto por variante (antes as tres variantes gravavam o mesmo nome)."""
    return "v09_D3_50C_150atm" + ("" if a.tag == "base" else "_" + a.tag) + ".sel"


def escreve_pqi(a, ini, corpo, k, q, fatores):
    n = a.ncel
    cab = ["# ---------------------------------------------------------------------------------------------",
           f"# V09 - D3 a 50 C / 150 atm: CO2 seco atravessando {n} celulas de salmoura residual imovel.",
           "# GERADO por gera_d3_50C.py (nao editar a mao). Porta do D3 da bateria",
           "#   (04_dryout_1D_mecanismos/D3_gera_adveccao_gas.py) para o CLI do PHREEQC 3.8.6, sem PhreeqcRM.",
           f"# Cenario: {T_C:g} C, {P_ATM:g} atm, NaCl {M_NACL} mol/kgw saturada em CO2, pitzer.dat, 1 kgw por celula,",
           "#   Halite 0 0 (sem halita inicial).",
           f"# Sequencia de pacotes: dn = min({a.dnmax:g} mol; {a.frac:g} W1/(M_w y/(1-y))), W1 = agua da 1a celula",
           f"#   molhada, y = y_H2O do pacote anterior na 1a celula; celula aposentada com W < {a.wret * 1000:g} g;",
           f"#   parada quando {a.ndry} celulas foram aposentadas ({k} pacotes, CO2 total {q:.1f} mol).",
           "# A sequencia de dn foi fixada por um laco que roda o CLI trecho a trecho (estado passado por DUMP);",
           "#   este arquivo reproduz toda a cadeia de uma vez, sem DUMP.",
           f"# Pacotes com dn reduzido a metade (ou menos) por nao-convergencia na rodada continua: "
           f"{json.dumps({str(i): v for i, v in sorted(fatores.items())})}",
           "# ---------------------------------------------------------------------------------------------"]
    final = (["DATABASE " + DB, "TITLE V09 D3 50C 150atm"] + cab + ini + bloco_saida(sel_nome_de(a)) + corpo)
    txt = "\n".join(final) + "\n"
    txt.encode("ascii")
    return txt, len(final)


def valida(txt, sel_nome="v09_D3_50C_150atm.sel"):
    """Roda o .pqi inteiro de uma vez. Devolve (ok, numero_da_simulacao_que_falhou, n_linhas)."""
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "e.pqi"), "w").write(txt)
        subprocess.run([PHREEQC, "e.pqi", "e.pqo", DB], cwd=d, capture_output=True)
        pqo = open(os.path.join(d, "e.pqo"), errors="replace").read()
        sel = os.path.join(d, sel_nome)
        n = sum(1 for _ in open(sel)) - 1 if os.path.exists(sel) else 0
    if "ERROR" not in pqo:
        return True, None, n
    ms = re.findall(r"Reading input data for simulation (\d+)\.", pqo)
    return False, (int(ms[-1]) if ms else None), n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="base")
    ap.add_argument("--ncel", type=int, default=10)
    ap.add_argument("--dnmax", type=float, default=200.0)
    ap.add_argument("--frac", type=float, default=0.2)
    ap.add_argument("--wret", type=float, default=2e-3)
    ap.add_argument("--ndry", type=int, default=7)
    ap.add_argument("--trecho", type=int, default=5, help="pacotes por execucao enquanto W1 > 0,3 kg")
    a = ap.parse_args()
    n = a.ncel
    t0 = time.time()
    fatores = {}
    n_ini = n + 3          # simulacoes antes do 1o pacote: SOLUTION, n saturacoes, EQUILIBRIUM_PHASES, SELECTED_OUTPUT
    for it in range(60):
        ini, corpo, todas, sims, retir, k, q, falhas = constroi(a, fatores)
        txt, nlin = escreve_pqi(a, ini, corpo, k, q, fatores)
        ok, simfalha, nlinhas = valida(txt, sel_nome_de(a))
        print(f"iteracao {it}: {k} pacotes, {len(todas)} simulacoes; rodada continua "
              f"{'OK' if ok else 'falhou'}; reparos {len(fatores)}; {time.time() - t0:.0f} s", flush=True)
        if ok:
            break
        # a linha i de SELECTED_OUTPUT corresponde a i-esima simulacao de pacote: a que falhou tem indice nlinhas
        acum, pac = 0, None
        for j, ns in enumerate(sims):
            if nlinhas < acum + ns:
                pac = j + 1
                break
            acum += ns
        if pac is None:
            sys.exit("simulacao fora da cadeia")
        print(f"   falha apos {nlinhas} linhas de saida: pacote {pac}", flush=True)
        fatores[pac] = fatores.get(pac, 1.0) * 0.5
    else:
        sys.exit("reparos nao convergiram")
    sufixo = "" if a.tag == "base" else "_" + a.tag
    pqi = os.path.join(AQUI, "pqi", f"v09_D3_50C_150atm{sufixo}.pqi")
    open(pqi, "w", newline="").write(txt)
    print("gerado", pqi, f"({nlin} linhas, {k} pacotes, {len(todas)} simulacoes, {falhas} falhas no ultimo laco)")
    campos = list(todas[0].keys())
    os.makedirs(os.path.join(AQUI, "resultados"), exist_ok=True)
    with open(os.path.join(AQUI, "resultados", f"pq_laco_{a.tag}.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos)
        w.writeheader()
        w.writerows(todas)
    json.dump(dict(tag=a.tag, args=vars(a), fatores_dn={str(i): v for i, v in sorted(fatores.items())},
                   iteracoes=it + 1, retiradas={str(i): list(v) for i, v in retir.items()}),
              open(os.path.join(AQUI, "resultados", f"pq_geracao_{a.tag}.json"), "w"), indent=1)
    print("retiradas:", {i: (kq[0], round(kq[1], 2)) for i, kq in retir.items()}, f"tempo {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
