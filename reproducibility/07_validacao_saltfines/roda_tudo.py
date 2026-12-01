# -*- coding: utf-8 -*-
"""Reexecuta a bateria de validacao do saltfines contra o PHREEQC (V01 a V12) na ordem de dependencia.

Ordem (MATRIZ_VALIDACAO.md, secoes 2.7 e 8):
    V01  ->  V02, V03, V04, V05, V06, V07, V08, V09, V10  ->  V11 (depois de V10)
                                                          ->  V12 (depois de V07, V09 e V10)
e, no fim, comum/aplica_decisoes.py, comum/gera_tabela_mestra.py, comum/tabelas_relatorio.py, comum/gera_painel.py,
comum/termo_dados.py e comum/figuras_termo.py (figuras de aplicabilidade termodinamica, secao 4.4 do relatorio)
(sintese em resultados_gerais/; tabelas_relatorio.py le a tabela mestra e gera as tabelas da secao 5 do relatorio).
As decisoes do autor de 13/10/2026 (00_mapas/DECISAO_AUTOR_escada.md: classe S do piso do solver, pH informativo no
V01) sao aplicadas a cada linha por comum.vcomum.veredito, de modo que todo compara.py ja grava a classificacao
decidida; comum/aplica_decisoes.py, o primeiro passo da sintese, e a rede de seguranca idempotente.

Os comandos de cada teste sao os da secao "Como reproduzir" do respectivo LEIAME.md (a secao e indicada em --lista).
Diferencas de forma, sem mudar o que roda: (i) os lancamentos em segundo plano dos LEIAME ("nohup ... &", "&" e
"wait") viram passos em primeiro plano ou grupos de comandos simultaneos que o script espera terminar; (ii) as
repeticoes com o Newton apertado (patch P3) do V07 e do V12 sao escritas por extenso, nivel a nivel, com as rodadas
que existem em Vxx/resultados/solver_tight/ (os LEIAME so dao exemplos); (iii) no V12 o diagnostico P3 roda antes
de compara.py, que le resultados/solver_tight/ (tabela K).

Uso (sempre com OMP_NUM_THREADS=1, que o script impoe aos filhos):
    python roda_tudo.py --lista                 # plano: testes, dependencias, passos e comandos
    python roda_tudo.py --dry-run               # o que seria executado, em ordem, sem executar nada
    python roda_tudo.py                         # bateria inteira, um teste por vez
    python roda_tudo.py --paralelo 4            # ate 4 testes simultaneos (cada um usa ate 2 processos Firedrake)
    python roda_tudo.py --so V07 --so V12       # so os testes indicados (as dependencias devem estar prontas)
    python roda_tudo.py --sem-diagnostico       # pula as repeticoes P3 (V07, V12), que levam horas de CPU
    python roda_tudo.py --com-opcionais         # inclui os passos marcados como opcionais nos LEIAME
    python roda_tudo.py --sem-sintese           # nao roda aplica_decisoes.py, gera_tabela_mestra.py, tabelas_relatorio.py, gera_painel.py, termo_dados.py nem figuras_termo.py

Logs: resultados_gerais/logs_roda_tudo/<data-hora>/<Vxx>.log (um por teste, com cabecalho, comando, tempo e codigo
de saida de cada passo), <Vxx>_<passo>_<k>.log para os comandos simultaneos, e resumo.json no fim.
A matriz (secao 2.3) limita a 16 processos simultaneos: com --paralelo N use N <= 8.

ATENCAO: rodar sem --lista/--dry-run regrava as saidas armazenadas dos testes (resultados/, figuras/, LEIAME.md
gerados por compara.py). Nenhum comando altera o pacote saltfines nem a bateria PHREEQC.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import argparse
import concurrent.futures as cf
import datetime
import json
import os
import shlex
import subprocess
import sys
import threading
import time

RAIZ = os.path.dirname(os.path.abspath(__file__))
PY = RP.PYTHON

# rodadas repetidas com o Newton apertado (patch P3), por nivel (conferidas em Vxx/resultados/solver_tight/<nivel>/)
V07_PIORES3 = ["S0_cgS_omr_cwdecl_tau0.2_d0", "S1_cgS_omr_cwdecl_tau0.2_d2", "S0_cg0_om0_cwdecl_tau0.0125_d2"]
V12_TAGS = ["A_S0_N500", "A_so_cs_N2000", "B_S0", "B_S1", "B_S3", "B_so_ceA", "L_S0_N400", "L_S2_N400"]
V12_NIVEIS = {"L9": V12_TAGS, "L10": ["L_S2_N400"],
              "L11": ["A_S0_N500", "A_so_cs_N2000", "B_S3", "B_so_ceA", "L_S0_N400", "L_S2_N400"],
              "L12": V12_TAGS, "L12b": V12_TAGS, "L13": V12_TAGS}


def P(nome, cmd=None, paralelo=None, opcional=False, diagnostico=False, tolera_falha=False, nota=""):
    """Passo de um teste: um comando (cmd) ou varios simultaneos (paralelo), executados com cwd = pasta do teste."""
    return {"nome": nome, "cmds": [cmd] if cmd else list(paralelo), "paralelo": bool(paralelo),
            "opcional": opcional, "diagnostico": diagnostico, "tolera_falha": tolera_falha, "nota": nota}


def v12_nivel(nivel):
    tags = " ".join(V12_NIVEIS[nivel])
    return ("falhas=''; for t in " + tags + "; do {PY} roda_solver_tight.py --nivel " + nivel +
            " --tag $t || falhas=\"$falhas $t\"; done; echo \"falhas em " + nivel + ":${falhas:- nenhuma}\"")


TESTES = {
    "V01": {"pasta": "V01_ancoras", "deps": [], "leiame": "secao 6", "passos": [
        P("pqi", "{PY} gera_pqi.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines (autoteste do harness)", "{PY} roda_saltfines.py"),
        P("compara", "{PY} compara.py"),
        P("autoteste do modulo comum", "cd .. && {PY} -m comum.vcomum"),
    ]},
    "V02": {"pasta": "V02_tracador", "deps": ["V01"], "leiame": "secao 5", "passos": [
        P("pqi", "{PY} gera_c1.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines (2 processos internos)", "{PY} roda_saltfines.py --tudo > resultados/roda_saltfines.log 2>&1"),
        P("saltfines, revisao 1", "{PY} roda_saltfines.py --tudo --prefixos byl,bs5 > resultados/roda_saltfines_4a_rodada_r1.log 2>&1"),
        P("diagnostico do Newton (leitura)", "{PY} diagnostico_newton.py"),
        P("estado bifasico independente", "{PY} confere_estado_bifasico.py"),
        P("compara", "{PY} compara.py"),
    ]},
    "V03": {"pasta": "V03_damkohler", "deps": ["V01"], "leiame": "secao 6", "passos": [
        P("pqi", "{PY} gera_c3.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("lista de trabalhos", "{PY} roda_saltfines.py lista"),
        P("saltfines, 2 trabalhadores", paralelo=["{PY} roda_saltfines.py worker", "{PY} roda_saltfines.py worker"]),
        P("reator fechado", "{PY} roda_saltfines.py fechado"),
        P("compara", "{PY} compara.py"),
    ]},
    "V04": {"pasta": "V04_filtracao", "deps": ["V01"], "leiame": "secao 5", "passos": [
        P("pqi", "{PY} gera_f3.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines, blocos a e b", paralelo=["{PY} roda_saltfines.py --bloco a", "{PY} roda_saltfines.py --bloco b"]),
        P("compara", "{PY} compara.py"),
    ]},
    "V05": {"pasta": "V05_redissolucao", "deps": ["V01"], "leiame": "secao 5", "passos": [
        P("pqi", "{PY} gera_pqi.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines, 2 trabalhadores", paralelo=["{PY} roda_saltfines.py --nworkers 2 --worker 0",
                                                  "{PY} roda_saltfines.py --nworkers 2 --worker 1"]),
        P("compara", "{PY} compara.py"),
    ]},
    "V06": {"pasta": "V06_dissolucao_mineral", "deps": ["V01"], "leiame": "secao 6", "passos": [
        P("pqi", "{PY} gera_pqi.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines (2 processos internos)", "{PY} roda_saltfines.py all"),
        P("anomalia das duas simulacoes", "{PY} diag_2sims.py", opcional=True, nota="opcional no LEIAME"),
        P("compara", "{PY} compara.py"),
        P("pqi do adendo W", "{PY} gera_pqi_W.py"),
        P("phreeqc do adendo W", "{PY} roda_phreeqc_W.py"),
        P("saltfines do adendo W", "{PY} roda_W.py all"),
        P("compara do adendo W", "{PY} compara_W.py"),
    ]},
    "V07": {"pasta": "V07_celula0D", "deps": ["V01"], "leiame": "secao 5 (diagnostico P3: secao 6.6)", "passos": [
        P("pqi B1/D1", "{PY} gera_pqi.py"),
        P("pqi B3", "{PY} gera_b3_50C.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines, 108 rodadas", "{PY} roda_saltfines.py --workers 2 > resultados/roda_saltfines.log 2>&1"),
        P("identidade 2 x 20 celulas", "{PY} roda_saltfines.py --identidade"),
        P("controle de alinhamento", "{PY} roda_saltfines.py --extra --workers 2"),
        P("varredura em eps", "{PY} roda_onset_eps.py --workers 2"),
        P("P3 L9 (14 selecionadas)", "{PY} roda_solver_tight.py --nivel L9 --ids-file resultados/solver_tight/selecionados.txt", diagnostico=True),
        P("P3 L10 (3 piores)", "{PY} roda_solver_tight.py --nivel L10 " + " ".join("--id " + i for i in V07_PIORES3), diagnostico=True),
        P("P3 L11 (14 selecionadas)", "{PY} roda_solver_tight.py --nivel L11 --ids-file resultados/solver_tight/selecionados.txt", diagnostico=True),
        P("P3 L12b (14 selecionadas)", "{PY} roda_solver_tight.py --nivel L12b --ids-file resultados/solver_tight/selecionados.txt", diagnostico=True),
        P("P3 L13 (14 selecionadas)", "{PY} roda_solver_tight.py --nivel L13 --ids-file resultados/solver_tight/selecionados.txt", diagnostico=True,
          nota="2 das 14 esgotam o Newton (falha registrada pelo proprio script)"),
        P("lista das 108 rodadas", "{PY} -c \"import casos; print(chr(10).join(c['id'] for c in casos.lista_casos()))\" > {LOGDIR}/V07_ids_108.txt",
          diagnostico=True),
        P("P3 L12 (108 rodadas)", "{PY} roda_solver_tight.py --nivel L12 --ids-file {LOGDIR}/V07_ids_108.txt", diagnostico=True,
          nota="1 das 108 esgota o Newton (S1co2_cg0_om0_cwaq_tau0.003_d0)"),
        P("P3 L12b (108 rodadas)", "{PY} roda_solver_tight.py --nivel L12b --ids-file {LOGDIR}/V07_ids_108.txt", diagnostico=True),
        P("P3 resumo", "{PY} analisa_solver_tight.py", diagnostico=True),
        P("P3 piso de arredondamento e criterio de parada", "{PY} piso_residuo.py && {PY} criterio_parada.py", diagnostico=True),
        P("P3 replay do veredito", "{PY} replay_veredito_tight.py", diagnostico=True),
        P("compara", "{PY} compara.py"),
        P("LEIAME", "{PY} monta_leiame.py"),
    ]},
    "V08": {"pasta": "V08_cimento_secagem", "deps": ["V01"], "leiame": "secao 6", "passos": [
        P("pqi", "{PY} gera_pqi.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("reator, 80 rodadas", paralelo=["{PY} roda_saltfines.py reator 0 2", "{PY} roda_saltfines.py reator 1 2"]),
        P("1D truncado, 8 rodadas", paralelo=["{PY} roda_saltfines.py 1d 0 2", "{PY} roda_saltfines.py 1d 1 2"]),
        P("tolerancia do Newton, 20 rodadas", paralelo=["{PY} roda_saltfines.py tol 0 2", "{PY} roda_saltfines.py tol 1 2"],
          nota="as rodadas que o Newton nao resolve ficam em *.falha.json"),
        P("conferencia numpy x UFL", "{PY} roda_saltfines.py replica"),
        P("compara", "{PY} compara.py"),
    ]},
    "V09": {"pasta": "V09_frente_seca_residual", "deps": ["V01"], "leiame": "secao 5", "passos": [
        P("phreeqc (gera, roda e extrai)", "{PY} roda_phreeqc.py"),
        P("truncamento L = 4 x L = 8", "{PY} roda_saltfines.py --truncamento"),
        P("saltfines, 64 rodadas", "{PY} roda_saltfines.py --grupo principal S0 dt ddt tau fino --jobs 2"),
        P("saltfines, revisao 1", "{PY} roda_saltfines.py --grupo dteff ddt2 --jobs 2"),
        P("checagem de M1", "{PY} checa_M1.py"),
        P("compara", "{PY} compara.py"),
    ]},
    "V10": {"pasta": "V10_deposito_sal", "deps": ["V01"], "leiame": "secao 5", "passos": [
        P("pqi", "python3 gera_pqi.py"),
        P("phreeqc", "{PY} roda_phreeqc.py"),
        P("saltfines, series a-f", "bash roda_tudo.sh > resultados/saltfines/roda_tudo.log 2>&1"),
        P("saltfines, r2 (4000 celulas)", "bash roda_r2.sh > resultados/saltfines/roda_r2.log 2>&1"),
        P("saltfines, r2 (dx = l_cry/20)", "bash roda_r2b.sh > resultados/saltfines/roda_r2b.log 2>&1"),
        P("saltfines, r4 (controles g1, g2)", "bash roda_r4.sh > resultados/saltfines/roda_r4.log 2>&1"),
        P("compara", "{PY} compara.py"),
    ]},
    "V11": {"pasta": "V11_captura_amplificada", "deps": ["V01", "V10"], "leiame": "secao 5", "passos": [
        P("perfis de Sa (V10 e v3)", "{PY} extrai_perfis.py"),
        P("pqi", "{PY} gera_f3amp.py"),
        P("saltfines, 106 rodadas", "bash roda_tudo.sh > resultados/roda_tudo.log 2>&1"),
        P("phreeqc, 104 entradas", paralelo=["{PY} roda_phreeqc.py > resultados/roda_phreeqc.log 2>&1",
                                            "{PY} roda_phreeqc.py --rev > resultados/roda_phreeqc_rev.log 2>&1"]),
        P("referencia independente", "{PY} ref_dg0_sa.py"),
        P("F4 refeito", "{PY} roda_f4.py"),
        P("compara e LEIAME", "{PY} compara.py && python3 atualiza_leiame.py"),
    ]},
    "V12": {"pasta": "V12_ponta_a_ponta", "deps": ["V01", "V07", "V09", "V10"], "leiame": "secao 5 (diagnostico P3: secao 6.7)", "passos": [
        P("lista das rodadas", "{PY} lanca_v12.py lista"),
        P("saltfines, 52 rodadas", "bash roda_tudo.sh > resultados/saltfines/roda_tudo.log 2>&1"),
    ] + [P(f"P3 {n}", v12_nivel(n), diagnostico=True,
           nota=("B_S3 esgota o Newton neste nivel (V12 LEIAME 6.7)" if n in ("L12", "L13") else ""))
         for n in ("L9", "L10", "L11", "L12", "L12b", "L13")] + [
        P("P3 resumo", "{PY} analisa_solver_tight.py", diagnostico=True),
        P("P3 piso de B_S3", "{PY} diagnostico_piso_tight.py", diagnostico=True),
        P("compara (veredito, tabelas, figuras, LEIAME)", "{PY} compara.py"),
    ]},
}

SINTESE = [P("decisoes do autor (13/10/2026)", "{PY} comum/aplica_decisoes.py"),
           P("tabela mestra", "{PY} comum/gera_tabela_mestra.py"),
           P("tabelas do relatorio", "{PY} comum/tabelas_relatorio.py"),  # le tabela_mestra.csv: depois da tabela mestra
           P("painel", "{PY} comum/gera_painel.py"),
           P("dados termodinamicos (varreduras PHREEQC em T x P e da calcita)", "{PY} comum/termo_dados.py"),
           P("figuras termodinamicas (PNG do relatorio; --tese '' nao grava na tese)",
             "{PY} comum/figuras_termo.py --tese ''")]


def ondas(selecionados):
    """Ondas topologicas do grafo de dependencias restrito aos testes selecionados."""
    feitos, out, resto = set(), [], [t for t in TESTES if t in selecionados]
    while resto:
        onda = [t for t in resto if all(d in feitos or d not in selecionados for d in TESTES[t]["deps"])]
        if not onda:
            raise RuntimeError("ciclo de dependencias")
        out.append(onda)
        feitos |= set(onda)
        resto = [t for t in resto if t not in feitos]
    return out


def passos_ativos(t, a):
    return [p for p in TESTES[t]["passos"]
            if (a.com_opcionais or not p["opcional"]) and (not a.sem_diagnostico or not p["diagnostico"])]


def expande(cmd, logdir):
    return cmd.replace("{PY}", PY).replace("{LOGDIR}", logdir)


def script_existe(t, cmd):
    """Confere se o primeiro script .py/.sh citado no comando existe (para --dry-run)."""
    pasta = RAIZ if t == "SINTESE" else os.path.join(RAIZ, TESTES[t]["pasta"])
    for tok in shlex.split(cmd.replace("&&", " ").replace(";", " "), posix=True):
        if tok.endswith((".py", ".sh")) and not tok.startswith("-"):
            base = os.path.dirname(pasta) if cmd.strip().startswith("cd ..") else pasta
            return os.path.exists(os.path.join(base, tok)), tok
    return True, ""


def marca(p):
    m = []
    if p["paralelo"]:
        m.append(f"{len(p['cmds'])} simultaneos")
    if p["opcional"]:
        m.append("opcional")
    if p["diagnostico"]:
        m.append("diagnostico P3")
    if p["tolera_falha"]:
        m.append("tolera falha")
    return (" [" + ", ".join(m) + "]") if m else ""


def lista(a, selecionados):
    print("Plano de reexecucao da validacao saltfines x PHREEQC (comandos dos LEIAME, cwd = pasta do teste)\n")
    for i, onda in enumerate(ondas(selecionados), 1):
        print(f"Onda {i}: {', '.join(onda)}")
    print()
    for t in TESTES:
        if t not in selecionados:
            continue
        T = TESTES[t]
        print(f"{t}  {T['pasta']}/   depende de: {', '.join(T['deps']) or '-'}   (LEIAME, {T['leiame']})")
        for k, p in enumerate(TESTES[t]["passos"], 1):
            excl = ""
            if (p["opcional"] and not a.com_opcionais) or (p["diagnostico"] and a.sem_diagnostico):
                excl = "   (pulado com as opcoes atuais)"
            print(f"  {k:2d}. {p['nome']}{marca(p)}{excl}")
            for c in p["cmds"]:
                print(f"        $ {c}")
            if p["nota"]:
                print(f"        nota: {p['nota']}")
        print()
    if not a.sem_sintese:
        print("Sintese (cwd = raiz da validacao), depois de todos os testes:")
        for p in SINTESE:
            print(f"        $ {p['cmds'][0]}")
    print(f"\n{{PY}} = {PY}; OMP_NUM_THREADS=1; {{LOGDIR}} = resultados_gerais/logs_roda_tudo/<data-hora>")


def dry_run(a, selecionados):
    logdir = os.path.join(RAIZ, "resultados_gerais", "logs_roda_tudo", "<data-hora>")
    print(f"DRY-RUN: nada sera executado. Ate {a.paralelo} teste(s) simultaneo(s); OMP_NUM_THREADS=1.\n")
    faltando = []
    ordem = 0
    for i, onda in enumerate(ondas(selecionados), 1):
        print(f"=== onda {i}: {', '.join(onda)} (testes da mesma onda podem rodar juntos, ate {a.paralelo})")
        for t in onda:
            pasta = os.path.join(RAIZ, TESTES[t]["pasta"])
            print(f"--- {t}: cd {pasta}")
            for p in passos_ativos(t, a):
                ordem += 1
                pref = "    & " if p["paralelo"] else "    $ "
                for c in p["cmds"]:
                    ok, tok = script_existe(t, c)
                    if not ok:
                        faltando.append((t, tok))
                    print(f"{pref}{expande(c, logdir)}{'' if ok else '   <-- SCRIPT AUSENTE: ' + tok}")
                if p["paralelo"]:
                    print("    (espera os comandos simultaneos terminarem)")
        print()
    if not a.sem_sintese:
        print(f"=== sintese: cd {RAIZ}")
        for p in SINTESE:
            ok, tok = script_existe("SINTESE", p["cmds"][0])
            if not ok:
                faltando.append(("SINTESE", tok))
            print(f"    $ {expande(p['cmds'][0], logdir)}")
    print(f"\n{ordem} passos de teste; scripts ausentes: {faltando or 'nenhum'}")
    return 1 if faltando else 0


class Execucao:
    def __init__(self, a, logdir):
        self.a, self.logdir = a, logdir
        self.lock = threading.Lock()
        self.env = dict(os.environ, OMP_NUM_THREADS="1", PY=PY)

    def roda_passo(self, t, k, p, cwd, log):
        cmds = [expande(c, self.logdir) for c in p["cmds"]]
        t0 = time.time()
        log.write(f"\n### passo {k}: {p['nome']}{marca(p)}  ({datetime.datetime.now().isoformat(timespec='seconds')})\n")
        for c in cmds:
            log.write(f"$ {c}\n")
        log.flush()
        if p["paralelo"]:
            procs, arqs = [], []
            for j, c in enumerate(cmds):
                f = open(os.path.join(self.logdir, f"{t}_p{k:02d}_{j}.log"), "w")
                arqs.append(f)
                procs.append(subprocess.Popen(["bash", "-c", c], cwd=cwd, env=self.env, stdout=f, stderr=subprocess.STDOUT))
            rcs = [pr.wait() for pr in procs]
            for f in arqs:
                f.close()
        else:
            rcs = [subprocess.run(["bash", "-c", cmds[0]], cwd=cwd, env=self.env, stdout=log, stderr=subprocess.STDOUT).returncode]
        dt = time.time() - t0
        log.write(f"### fim do passo {k}: codigos {rcs}, {dt:.1f} s\n")
        log.flush()
        return all(rc == 0 for rc in rcs) or p["tolera_falha"], dt

    def roda_teste(self, t):
        cwd = os.path.join(RAIZ, TESTES[t]["pasta"])
        res = {"teste": t, "inicio": datetime.datetime.now().isoformat(timespec="seconds"), "passos": []}
        with open(os.path.join(self.logdir, f"{t}.log"), "w") as log:
            log.write(f"{t} ({TESTES[t]['pasta']}), comandos do LEIAME ({TESTES[t]['leiame']}); cwd = {cwd}\n")
            ok = True
            for k, p in enumerate(passos_ativos(t, self.a), 1):
                sucesso, dt = self.roda_passo(t, k, p, cwd, log)
                res["passos"].append({"passo": p["nome"], "ok": sucesso, "s": round(dt, 1)})
                if not sucesso:
                    log.write(f"### PARADA: o passo {k} falhou; os passos seguintes de {t} nao foram executados\n")
                    ok = False
                    break
        res["ok"] = ok
        res["fim"] = datetime.datetime.now().isoformat(timespec="seconds")
        with self.lock:
            print(f"[{res['fim']}] {t}: {'concluido' if ok else 'FALHOU'} (log {os.path.relpath(self.logdir, RAIZ)}/{t}.log)", flush=True)
        return res


def executa(a, selecionados):
    carimbo = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    logdir = os.path.join(RAIZ, "resultados_gerais", "logs_roda_tudo", carimbo)
    os.makedirs(logdir, exist_ok=True)
    ex = Execucao(a, logdir)
    feitos, falhos, resultados = set(), set(), {}
    pendentes = [t for t in TESTES if t in selecionados]
    print(f"logs em {os.path.relpath(logdir, RAIZ)}; ate {a.paralelo} teste(s) simultaneo(s)", flush=True)
    with cf.ThreadPoolExecutor(max_workers=a.paralelo) as pool:
        rodando = {}
        while pendentes or rodando:
            for t in list(pendentes):
                deps = [d for d in TESTES[t]["deps"] if d in selecionados]
                if any(d in falhos for d in deps):
                    pendentes.remove(t)
                    falhos.add(t)
                    resultados[t] = {"teste": t, "ok": False, "nota": "nao executado: dependencia falhou"}
                    print(f"{t}: nao executado (dependencia falhou)", flush=True)
                elif all(d in feitos for d in deps) and len(rodando) < a.paralelo:
                    pendentes.remove(t)
                    rodando[pool.submit(ex.roda_teste, t)] = t
            if not rodando:
                continue
            pronto, _ = cf.wait(list(rodando), return_when=cf.FIRST_COMPLETED)
            for f in pronto:
                t = rodando.pop(f)
                r = f.result()
                resultados[t] = r
                (feitos if r["ok"] else falhos).add(t)
    if not a.sem_sintese:
        with open(os.path.join(logdir, "SINTESE.log"), "w") as log:
            for k, p in enumerate(SINTESE, 1):
                ok, dt = ex.roda_passo("SINTESE", k, p, RAIZ, log)
                resultados[f"sintese:{p['nome']}"] = {"ok": ok, "s": round(dt, 1)}
                print(f"sintese, {p['nome']}: {'ok' if ok else 'FALHOU'}", flush=True)
    with open(os.path.join(logdir, "resumo.json"), "w", encoding="utf-8") as fh:
        json.dump(resultados, fh, indent=1, ensure_ascii=False)
    return 0 if not falhos else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lista", action="store_true", help="mostra o plano e sai")
    ap.add_argument("--dry-run", action="store_true", help="mostra o que seria executado, sem executar")
    ap.add_argument("--so", action="append", default=[], help="Vxx (repetivel ou separado por virgula)")
    ap.add_argument("--paralelo", type=int, default=1, help="testes simultaneos (padrao 1; use <= 8)")
    ap.add_argument("--sem-diagnostico", action="store_true", help="pula as repeticoes com o Newton apertado (P3)")
    ap.add_argument("--com-opcionais", action="store_true", help="inclui os passos opcionais dos LEIAME")
    ap.add_argument("--sem-sintese", action="store_true", help="nao roda aplica_decisoes.py, gera_tabela_mestra.py, tabelas_relatorio.py, gera_painel.py, termo_dados.py e figuras_termo.py")
    a = ap.parse_args()
    sel = set()
    for s in a.so:
        sel |= {x.strip().upper() for x in s.split(",") if x.strip()}
    desconhecidos = sel - set(TESTES)
    if desconhecidos:
        ap.error(f"teste(s) desconhecido(s): {sorted(desconhecidos)}")
    selecionados = sel or set(TESTES)
    if a.paralelo < 1:
        ap.error("--paralelo deve ser >= 1")
    if sel:
        faltam = sorted({d for t in sel for d in TESTES[t]["deps"]} - sel)
        if faltam:
            print(f"aviso: com --so, as dependencias {faltam} nao sao reexecutadas; suas saidas armazenadas sao usadas.\n")
    if a.lista:
        lista(a, selecionados)
        return 0
    if a.dry_run:
        return dry_run(a, selecionados)
    return executa(a, selecionados)


if __name__ == "__main__":
    sys.exit(main())
