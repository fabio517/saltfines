# -*- coding: utf-8 -*-
"""vcomum: funcoes compartilhadas pelos testes V01-V12 (validacao saltfines x PHREEQC).

Criado pelo teste V01 (07_validacao_saltfines/V01_ancoras). Somente biblioteca
padrao no nivel do modulo; numpy, matplotlib, vtk e saltfines sao importados
apenas dentro das funcoes que precisam deles, de modo que o modulo importa em
qualquer Python 3 (o venv do Firedrake e o recomendado).

Importacao nos testes
---------------------
    import sys
    sys.path.insert(0, "$SALTFINES_REPRO_ROOT/07_validacao_saltfines")
    from comum import vcomum as vc

API estavel (nao mudar assinaturas; acrescentar apenas argumentos opcionais)
---------------------------------------------------------------------------
Constantes
    PY, PHREEQC, DB_DIR, DB_PITZER, DB_PHREEQC, RAIZ, BATERIA, CHECAR_PQI,
    SALTFINES_REPO, V3_DIR, CONJUNTOS_JSON, OKABE_ITO

pasta_teste(teste) -> str
    "V01" ou "V01_ancoras" ou caminho -> pasta absoluta do teste.

md5(caminho) -> str

run_pqi(caminho, db=DB_PITZER, destino=None, timeout=900) -> dict
    Copia o .pqi para um diretorio temporario (o CLI grava phreeqc.log no
    cwd), troca a linha DATABASE pelo banco `db` (nome em DB_DIR ou caminho
    absoluto), roda `phreeqc entrada saida banco`, le todos os arquivos de
    SELECTED_OUTPUT produzidos e devolve
        {"tabela": linhas do 1o SELECTED_OUTPUT (lista de dicts),
         "tabelas": {arquivo: linhas},
         "meta": {"pqi", "pqi_md5", "phreeqc", "versao", "db", "db_md5",
                  "n_error", "n_warning", "avisos", "tempo_s", "data"}}
    (o aviso "Database file from DATABASE keyword is used; command line argument
    ignored" e esperado: o banco vai na linha DATABASE e tambem no comando)
    Valores numericos viram float; celulas vazias viram None. Com `destino`,
    copia o .pqo e os arquivos de SELECTED_OUTPUT para essa pasta. Levanta
    RuntimeError se o .pqo tiver linha iniciada por "ERROR".

versao_phreeqc() -> str          (ex.: "3.8.6", lido da tela do CLI)

checa_ascii(caminho, levantar=True) -> (ok, texto)
    Chama CCS_Injetividade/00_ferramentas/checar_pqi.py (ASCII, DATABASE
    absoluto existente, ';' em linha Basic, ...). ok = (codigo de saida 0).

conjuntos(nome=None) -> dict
    Le V01_ancoras/resultados/conjuntos.json. Sem `nome`, devolve o dict
    inteiro {"conjuntos": {...}, "tabela_conversao": {...}, ...}; com `nome`
    ("S0", "S1", "S1co2", "S1g", "S2", "S3", "S3A"), devolve a entrada do
    conjunto (chaves "overrides", "descricao", "status", ...). S3 = S2 + c_e fisico
    com gamma_diss = 0.042 (leitura confirmada pelo autor, 09/10/2026); S3A =
    antiga S3 (gamma_diss = 1, leitura A), sensibilidade rotulada.

params_conjunto(nome, experimental_ok=False, **extra) -> saltfines.Params
    Params.legado() com os overrides do conjunto e os `extra`. Recusa conjuntos com
    status "experimental" ou "sensibilidade" (S3A) a menos que experimental_ok=True.

le_v3(i) -> dict
    Snapshot i (0..18) de resultados_v3/v3_campos com
    vtk.vtkXMLUnstructuredGridReader (nunca meshio), reaproveitando
    00_mapas/existentes/m4_extrai_v3.py (pvd_entries, le_vtu). Devolve
    {"i", "t", "pvi", "arquivo", "x", "dx", "campos": {S_g, S_l, omega, A,
    Sa, P, Sf, N, M, phi, kappa}} com arrays numpy por celula.

grava(teste, nome, dados, params=None, patches=(), dx=None, dt=None,
      n_steps=None, n_cuts=None, meta=None, csv=True) -> dict de caminhos
    Grava resultados/<nome>.json = {"meta": ..., "dados": dados} e, se
    `dados` for tabular (lista de dicts ou dict de listas de mesmo tamanho),
    resultados/<nome>.csv. Metadados: data, script, host, versoes (python,
    numpy, firedrake, ... os que estiverem importados), revisao git do
    saltfines (leitura apenas), versao do PHREEQC, Params completos, patches,
    dx, dt, n_steps, n_cuts e o dict `meta` do chamador. NaN/inf -> null.

veredito(teste, metrica, valor, referencia, tolerancia, passou, classe,
         malha=None, dt=None, nota="", criterio=None, conjunto=None, grupo=None) -> dict
    Acrescenta a resultados/veredito.json a linha {metrica, valor,
    referencia, tolerancia, passou, classe, malha, dt, nota, criterio,
    conjunto, data}. passou: True, False ou None (registrado, nao avaliado).
    classe: "D", "M", "C", "E", "S" ou "none". A linha passa por
    comum/aplica_decisoes.py (decisoes do autor de 13/10/2026: classe S para o piso do
    solver, dpH informativo no V01), de modo que rodar um compara.py de novo reproduz a
    classificacao; o campo `decisao` guarda a classe e o `passou` anteriores. Uma linha com a mesma `metrica` (e
    o mesmo `conjunto`) e substituida, para que rodar o compara.py de novo
    nao duplique o veredito. `grupo` (opcional, ex. "ferramenta") rotula o
    grupo de criterios da matriz (secao 2.7: falha de ferramenta interrompe a
    escada); a coluna Classe da tabela mostra "none [ferramenta]".

limpa_veredito(teste) -> None      (zera resultados/veredito.json)

tabela_veredito_md(teste) -> str
    Tabela Markdown (metrica, valor, referencia, criterio, passou, classe,
    nota) gerada de resultados/veredito.json, para colar no LEIAME.md.

estilo() -> list
    rcParams do matplotlib: fundo branco (figure/axes/savefig), 200 dpi,
    grade leve, ciclo de cores Okabe-Ito (seguro para daltonismo). Devolve
    a paleta. Rotulos de eixo sao responsabilidade do chamador (em ingles).

Autoteste:  python3 -m comum.vcomum
            (a partir de 07_validacao_saltfines/) ou  python comum/vcomum.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv as _csv
import datetime as _dt
import glob as _glob
import hashlib as _hashlib
import importlib.util as _ilu
import json as _json
import math as _math
import os as _os
import platform as _platform
import re as _re
import shutil as _shutil
import subprocess as _sp
import sys as _sys
import tempfile as _tempfile
import time as _time

# ---------------------------------------------------------------------------
# Constantes
# ---------------------------------------------------------------------------
PY = RP.PYTHON
PHREEQC = RP.PHREEQC
DB_DIR = RP.PHREEQC_DATABASE_DIR
DB_PITZER = DB_DIR + "/pitzer.dat"
DB_PHREEQC = DB_DIR + "/phreeqc.dat"          # apenas sensibilidade rotulada
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
BATERIA = RP.CCS_STR
CHECAR_PQI = BATERIA + "/00_ferramentas/checar_pqi.py"
SALTFINES_REPO = RP.SALTFINES_PKG_STR
V3_DIR = RP.V3_DIR_STR
M4_EXTRAI = RAIZ + "/00_mapas/existentes/m4_extrai_v3.py"
CONJUNTOS_JSON = RAIZ + "/V01_ancoras/resultados/conjuntos.json"
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"]

_VERSAO_PHREEQC = None


# ---------------------------------------------------------------------------
# Utilitarios
# ---------------------------------------------------------------------------
def pasta_teste(teste):
    """'V01', 'V01_ancoras' ou caminho -> pasta absoluta do teste (precisa existir)."""
    if _os.path.isabs(str(teste)) and _os.path.isdir(teste):
        return _os.path.abspath(teste)
    cand = _os.path.join(RAIZ, str(teste))
    if _os.path.isdir(cand):
        return cand
    achados = sorted(_glob.glob(_os.path.join(RAIZ, f"{teste}_*")))
    achados = [a for a in achados if _os.path.isdir(a)]
    if len(achados) != 1:
        raise FileNotFoundError(f"pasta do teste {teste!r} nao encontrada (ou ambigua): {achados}")
    return achados[0]


def _resultados(teste):
    d = _os.path.join(pasta_teste(teste), "resultados")
    _os.makedirs(d, exist_ok=True)
    return d


def md5(caminho):
    h = _hashlib.md5()
    with open(caminho, "rb") as fh:
        for bloco in iter(lambda: fh.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def _limpa(o):
    """Converte numpy/NaN/inf em tipos JSON validos (NaN e inf -> None)."""
    if isinstance(o, dict):
        return {str(k): _limpa(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_limpa(v) for v in o]
    if hasattr(o, "tolist") and not isinstance(o, (str, bytes)):
        return _limpa(o.tolist())
    if isinstance(o, bool) or o is None or isinstance(o, str):
        return o
    if isinstance(o, int):
        return o
    if isinstance(o, float):
        return o if _math.isfinite(o) else None
    try:
        f = float(o)
        return f if _math.isfinite(f) else None
    except (TypeError, ValueError):
        return str(o)


def _num(s):
    s = s.strip()
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return s


def _le_tabela(caminho):
    linhas = [l.rstrip("\r\n").split("\t") for l in open(caminho, errors="replace")]
    linhas = [l for l in linhas if any(c.strip() for c in l)]
    if not linhas:
        return []
    cab = [c.strip() for c in linhas[0]]
    out = []
    for l in linhas[1:]:
        out.append({h: _num(v) for h, v in zip(cab, l) if h})
    return out


# ---------------------------------------------------------------------------
# PHREEQC
# ---------------------------------------------------------------------------
def versao_phreeqc():
    """Versao do CLI, lida do cabecalho que ele imprime na tela (ex.: '3.8.6')."""
    global _VERSAO_PHREEQC
    if _VERSAO_PHREEQC is None:
        with _tempfile.TemporaryDirectory() as d:
            p = _os.path.join(d, "v.pqi")
            open(p, "w").write(f"DATABASE {DB_PITZER}\nSOLUTION 1\nEND\n")
            r = _sp.run([PHREEQC, "v.pqi", "v.pqo", DB_PITZER], cwd=d, capture_output=True, text=True,
                        errors="replace")
            m = _re.search(r"PHREEQC-(\d+\.\d+\.\d+)", r.stdout + r.stderr)
            _VERSAO_PHREEQC = m.group(1) if m else "desconhecida"
    return _VERSAO_PHREEQC


def _db_abs(db):
    return db if _os.path.isabs(db) else _os.path.join(DB_DIR, db)


def run_pqi(caminho, db=DB_PITZER, destino=None, timeout=900):
    """Roda um .pqi no CLI em diretorio temporario com DATABASE trocado; ver docstring do modulo."""
    db = _db_abs(db)
    if not _os.path.exists(db):
        raise FileNotFoundError(db)
    caminho = _os.path.abspath(caminho)
    nome = _os.path.basename(caminho)
    base = nome[:-4] if nome.lower().endswith(".pqi") else nome
    texto = open(caminho, encoding="ascii").read().replace("\r\n", "\n")
    linhas, trocou = [], False
    for l in texto.split("\n"):
        if not trocou and l.strip().upper().startswith("DATABASE"):
            linhas.append("DATABASE " + db)
            trocou = True
        else:
            linhas.append(l)
    if not trocou:
        linhas.insert(0, "DATABASE " + db)
    t0 = _time.time()
    with _tempfile.TemporaryDirectory(prefix="vcomum_pqi_") as d:
        ent = _os.path.join(d, base + ".pqi")
        sai = base + ".pqo"
        open(ent, "w", newline="\n").write("\n".join(linhas))
        r = _sp.run([PHREEQC, base + ".pqi", sai, db], cwd=d, capture_output=True, text=True,
                    errors="replace", timeout=timeout)
        pqo = open(_os.path.join(d, sai), errors="replace").read() if _os.path.exists(_os.path.join(d, sai)) else ""
        n_err = len(_re.findall(r"^ERROR", pqo, flags=_re.M))
        avisos = sorted(set(_re.findall(r"^WARNING:?\s*(.*)$", pqo, flags=_re.M)))
        n_warn = len(_re.findall(r"^WARNING", pqo, flags=_re.M))
        if r.returncode != 0 or n_err:
            i = pqo.find("ERROR")
            raise RuntimeError(f"PHREEQC falhou em {nome} (rc={r.returncode}): "
                               + (pqo[i:i + 800] if i >= 0 else r.stderr[-800:]))
        ignora = {base + ".pqi", sai, "phreeqc.log"}
        tabelas = {}
        for f in sorted(_os.listdir(d)):
            if f in ignora or _os.path.isdir(_os.path.join(d, f)):
                continue
            tabelas[f] = _le_tabela(_os.path.join(d, f))
        if destino:
            _os.makedirs(destino, exist_ok=True)
            _shutil.copy2(_os.path.join(d, sai), _os.path.join(destino, sai))
            for f in tabelas:
                _shutil.copy2(_os.path.join(d, f), _os.path.join(destino, f))
    m = _re.search(r"PHREEQC-(\d+\.\d+\.\d+)", r.stdout + r.stderr)
    meta = {"pqi": caminho, "pqi_md5": md5(caminho), "phreeqc": PHREEQC,
            "versao": m.group(1) if m else versao_phreeqc(), "db": db, "db_md5": md5(db),
            "n_error": n_err, "n_warning": n_warn, "avisos": avisos[:20], "tempo_s": round(_time.time() - t0, 4),
            "data": _dt.datetime.now().isoformat(timespec="seconds")}
    primeira = next(iter(tabelas.values())) if tabelas else []
    return {"tabela": primeira, "tabelas": tabelas, "meta": meta}


def checa_ascii(caminho, levantar=True):
    """Roda 00_ferramentas/checar_pqi.py no arquivo; devolve (ok, texto da checagem)."""
    r = _sp.run([_sys.executable, CHECAR_PQI, _os.path.abspath(caminho)], capture_output=True, text=True)
    ok = r.returncode == 0
    if levantar and not ok:
        raise RuntimeError(f"checar_pqi reprovou {caminho}:\n{r.stdout}{r.stderr}")
    return ok, (r.stdout + r.stderr).strip()


# ---------------------------------------------------------------------------
# Conjuntos de parametros (definidos em V01)
# ---------------------------------------------------------------------------
def conjuntos(nome=None):
    d = _json.load(open(CONJUNTOS_JSON))
    if nome is None:
        return d
    if nome not in d["conjuntos"]:
        raise KeyError(f"conjunto {nome!r} inexistente; ha {sorted(d['conjuntos'])}")
    return d["conjuntos"][nome]


def params_conjunto(nome, experimental_ok=False, **extra):
    from saltfines import Params
    c = conjuntos(nome)
    if c.get("status") in ("experimental", "sensibilidade") and not experimental_ok:
        raise RuntimeError(f"conjunto {nome} e {c.get('status')} ({c.get('pendencia', '')}); "
                           "passe experimental_ok=True para usa-lo")
    kw = dict(c["overrides"])
    kw.update(extra)
    return Params.legado().replace(**kw)


# ---------------------------------------------------------------------------
# Resultados armazenados do caso base v3
# ---------------------------------------------------------------------------
_M4 = None


def _m4():
    global _M4
    if _M4 is None:
        spec = _ilu.spec_from_file_location("m4_extrai_v3", M4_EXTRAI)
        mod = _ilu.module_from_spec(spec)
        spec.loader.exec_module(mod)          # so le v3_params.json e v3_historico.csv
        _M4 = mod
    return _M4


def le_v3(i):
    """Snapshot i dos VTU do v3 (vtk, nunca meshio), via m4_extrai_v3.le_vtu."""
    m4 = _m4()
    entradas = m4.pvd_entries()
    t, caminho = entradas[int(i)]
    xc, dx, campos = m4.le_vtu(caminho)
    return {"i": int(i), "t": t, "pvi": t * m4.PVI_SCALE, "arquivo": caminho, "x": xc, "dx": dx,
            "campos": campos, "n_snapshots": len(entradas)}


# ---------------------------------------------------------------------------
# Gravacao com metadados
# ---------------------------------------------------------------------------
def _git_rev(repo):
    try:
        rev = _sp.run(["git", "-C", repo, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                      timeout=10).stdout.strip()
        sujo = _sp.run(["git", "-C", repo, "status", "--porcelain", "--", "."], capture_output=True, text=True,
                       timeout=10).stdout.strip()
        return {"rev": rev or "desconhecida", "alteracoes_locais": bool(sujo)}
    except Exception as exc:              # noqa: BLE001
        return {"rev": "desconhecida", "erro": str(exc)}


def _versoes():
    v = {"python": _platform.python_version()}
    for mod in ("numpy", "scipy", "matplotlib", "firedrake", "vtk", "petsc4py"):
        if mod in _sys.modules:
            m = _sys.modules[mod]
            v[mod] = getattr(m, "__version__", None) or (
                m.vtkVersion.GetVTKVersion() if mod == "vtk" and hasattr(m, "vtkVersion") else "importado")
    return v


def _params_dict(params):
    if params is None:
        return None
    if isinstance(params, dict):
        return dict(params)
    import dataclasses
    if dataclasses.is_dataclass(params):
        return dataclasses.asdict(params)
    return str(params)


def _tabular(dados):
    if isinstance(dados, list) and dados and all(isinstance(r, dict) for r in dados):
        cols = []
        for r in dados:
            for k in r:
                if k not in cols:
                    cols.append(k)
        return cols, dados
    if isinstance(dados, dict) and dados and all(isinstance(v, (list, tuple)) or hasattr(v, "tolist")
                                                 for v in dados.values()):
        cols = list(dados)
        ns = {len(list(dados[c])) for c in cols}
        if len(ns) == 1:
            n = ns.pop()
            return cols, [{c: list(dados[c])[j] for c in cols} for j in range(n)]
    return None, None


def grava(teste, nome, dados, params=None, patches=(), dx=None, dt=None, n_steps=None, n_cuts=None,
          meta=None, csv=True):
    """Grava resultados/<nome>.json (+ .csv se tabular) com metadados completos."""
    pasta = _resultados(teste)
    md = {"teste": _os.path.basename(pasta_teste(teste)), "nome": nome,
          "data": _dt.datetime.now().isoformat(timespec="seconds"),
          "script": _os.path.abspath(_sys.argv[0]) if _sys.argv and _sys.argv[0] else None,
          "host": _platform.node(), "versoes": _versoes(),
          "saltfines_git": _git_rev(SALTFINES_REPO), "phreeqc_versao": versao_phreeqc(),
          "params": _params_dict(params), "patches": list(patches), "dx": dx, "dt": dt,
          "n_steps": n_steps, "n_cuts": n_cuts}
    if meta:
        md.update(meta)
    pj = _os.path.join(pasta, nome + ".json")
    with open(pj, "w") as fh:
        _json.dump(_limpa({"meta": md, "dados": dados}), fh, indent=1, ensure_ascii=False)
    out = {"json": pj}
    if csv:
        cols, linhas = _tabular(dados)
        if cols:
            pc = _os.path.join(pasta, nome + ".csv")
            with open(pc, "w", newline="") as fh:
                w = _csv.DictWriter(fh, fieldnames=cols)
                w.writeheader()
                for r in linhas:
                    w.writerow({k: ("" if _limpa(r.get(k)) is None else
                                    (repr(float(r[k])) if isinstance(_limpa(r.get(k)), float) else r.get(k)))
                                for k in cols})
            out["csv"] = pc
    return out


# ---------------------------------------------------------------------------
# Veredito
# ---------------------------------------------------------------------------
def _vpath(teste):
    return _os.path.join(_resultados(teste), "veredito.json")


def limpa_veredito(teste):
    with open(_vpath(teste), "w") as fh:
        _json.dump([], fh)


def _decisoes():
    """Modulo comum/aplica_decisoes.py (decisoes do autor de 13/10/2026), carregado pelo caminho para funcionar
    tanto com `from comum import vcomum` quanto com `python comum/vcomum.py`."""
    spec = _ilu.spec_from_file_location("aplica_decisoes", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)),
                                                                         "aplica_decisoes.py"))
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def veredito(teste, metrica, valor, referencia, tolerancia, passou, classe, malha=None, dt=None, nota="",
             criterio=None, conjunto=None, grupo=None):
    if classe not in ("D", "M", "C", "E", "S", "none"):
        raise ValueError("classe deve ser D, M, C, E, S ou none")
    if passou not in (True, False, None):
        passou = bool(passou)
    p = _vpath(teste)
    linhas = _json.load(open(p)) if _os.path.exists(p) else []
    nova = _limpa({"metrica": metrica, "valor": valor, "referencia": referencia, "tolerancia": tolerancia,
                   "passou": passou, "classe": classe, "malha": malha, "dt": dt, "nota": nota,
                   "criterio": criterio, "conjunto": conjunto, "grupo": grupo,
                   "data": _dt.datetime.now().isoformat(timespec="seconds")})
    nova = _decisoes().aplica_linha(_os.path.basename(pasta_teste(teste)), nova)   # decisoes do autor, 13/10/2026
    linhas = [l for l in linhas if not (l.get("metrica") == metrica and l.get("conjunto") == conjunto)]
    linhas.append(nova)
    with open(p, "w") as fh:
        _json.dump(linhas, fh, indent=1, ensure_ascii=False)
    return nova


def _fmt(v):
    if v is None:
        return "-"
    if isinstance(v, bool):
        return "sim" if v else "nao"
    if isinstance(v, float):
        if v == 0.0:
            return "0"
        a = abs(v)
        return f"{v:.3e}" if (a < 1e-3 or a >= 1e5) else f"{v:.5g}"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(_fmt(x) for x in v) + "]"
    return str(v)


def tabela_veredito_md(teste):
    linhas = _json.load(open(_vpath(teste)))
    cab = "| Métrica | Valor | Referência | Critério | Passou | Classe | Nota |\n|---|---|---|---|---|---|---|\n"
    corpo = []
    for l in linhas:
        pas = {True: "sim", False: "**não**", None: "registrado"}[l.get("passou")]
        crit = l.get("criterio") or _fmt(l.get("tolerancia"))
        corpo.append(f"| `{l['metrica']}` | {_fmt(l.get('valor'))} | {_fmt(l.get('referencia'))} | {crit} | "
                     f"{pas} | {l.get('classe')}{' [' + l['grupo'] + ']' if l.get('grupo') else ''} | {l.get('nota') or ''} |")
    return cab + "\n".join(corpo) + "\n"


# ---------------------------------------------------------------------------
# Figuras
# ---------------------------------------------------------------------------
def estilo():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from cycler import cycler
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.edgecolor": "white", "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight",
        "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.6, "font.size": 10,
        "axes.titlesize": 10, "legend.fontsize": 8, "legend.frameon": False,
        "axes.prop_cycle": cycler(color=OKABE_ITO), "lines.linewidth": 1.5,
    })
    return list(OKABE_ITO)


# ---------------------------------------------------------------------------
# Autoteste
# ---------------------------------------------------------------------------
def _autoteste():
    print("vcomum: autoteste")
    v = versao_phreeqc()
    assert v == "3.8.6", v
    with _tempfile.TemporaryDirectory() as d:
        # pasta de teste ficticia dentro de RAIZ nao e criada: usa caminho absoluto
        pt = _os.path.join(d, "VXX_autoteste")
        _os.makedirs(pt)
        pqi = _os.path.join(pt, "agua.pqi")
        open(pqi, "w").write(
            f"DATABASE {DB_PITZER}\nSELECTED_OUTPUT 1\n -file agua.sel\n -reset false\n -high_precision true\n"
            "USER_PUNCH 1\n -headings rho vol aw\n 10 PUNCH RHO, SOLN_VOL, ACT(\"H2O\")\nEND\n"
            "SOLUTION 1\n units mol/kgw\n temp 50\n pressure 150\nEND\n")
        ok, txt = checa_ascii(pqi)
        assert ok, txt
        r = run_pqi(pqi, DB_PITZER, destino=_os.path.join(pt, "saida"))
        rho = r["tabela"][0]["rho"]
        assert abs(rho - 0.994443) < 1e-5, rho          # agua pura, 50 C, 150 atm (M3: 0.994443)
        assert r["meta"]["versao"] == "3.8.6" and len(r["meta"]["db_md5"]) == 32
        assert _os.path.exists(_os.path.join(pt, "saida", "agua.sel"))
        r2 = run_pqi(pqi, "phreeqc.dat")
        assert r2["meta"]["db"].endswith("phreeqc.dat")
        g = grava(pt, "autoteste", [{"a": 1.0, "b": float("nan")}, {"a": 2.0, "b": 3}], patches=["nenhum"])
        dd = _json.load(open(g["json"]))
        assert dd["dados"][0]["b"] is None and dd["meta"]["patches"] == ["nenhum"]
        assert open(g["csv"]).read().splitlines()[0] == "a,b"
        limpa_veredito(pt)
        veredito(pt, "x", 1.0, 1.0, 0.1, True, "none", nota="a")
        veredito(pt, "x", 1.5, 1.0, 0.1, False, "C", nota="b")     # substitui a linha anterior
        vv = _json.load(open(_os.path.join(pt, "resultados", "veredito.json")))
        assert len(vv) == 1 and vv[0]["valor"] == 1.5 and vv[0]["classe"] == "C"
        assert "| `x` |" in tabela_veredito_md(pt)
    pal = estilo()
    import matplotlib.pyplot as plt
    assert plt.rcParams["savefig.dpi"] == 200 and plt.rcParams["axes.facecolor"] == "white" and len(pal) == 8
    if _os.path.exists(CONJUNTOS_JSON):
        c = conjuntos()
        for k in ("S0", "S1", "S1co2", "S1g", "S2", "S3", "S3A"):
            assert k in c["conjuntos"], k
        assert c["conjuntos"]["S3"]["status"] == "ativo" and abs(c["conjuntos"]["S3"]["overrides"]["gamma_diss"] - 0.042) < 1e-12
        assert c["conjuntos"]["S3A"]["status"] == "sensibilidade" and c["conjuntos"]["S3A"]["overrides"]["gamma_diss"] == 1.0
        o3, o3a = c["conjuntos"]["S3"]["overrides"], c["conjuntos"]["S3A"]["overrides"]
        assert all(o3[k] == o3a[k] for k in o3 if k != "gamma_diss") and set(o3) == set(o3a)
        try:
            p1 = params_conjunto("S1")
            assert abs(p1.c_s - 0.14866) < 1e-4
            assert abs(params_conjunto("S3").gamma_diss - 0.042) < 1e-12
            try:
                params_conjunto("S3A")
                raise AssertionError("S3A deveria ser recusado sem experimental_ok")
            except RuntimeError:
                pass
            assert params_conjunto("S3A", experimental_ok=True).gamma_diss == 1.0
        except ImportError:
            print("  (saltfines indisponivel neste Python: params_conjunto nao testado)")
    else:
        print("  (conjuntos.json ainda nao existe: conjuntos() nao testado)")
    try:
        s = le_v3(0)
        assert s["n_snapshots"] == 19 and len(s["x"]) == 800 and abs(s["dx"] - 0.125) < 1e-12   # v3: 800 celulas
        assert abs(s["campos"]["S_l"].min() - 1.0) < 1e-12        # t = 0: so salmoura
        s = le_v3(18)
        assert abs(s["pvi"] - 0.35) < 1e-6, s["pvi"]
    except ImportError as exc:
        print("  (vtk/numpy indisponivel: le_v3 nao testado)", exc)
    print("vcomum: autoteste OK (PHREEQC", v + ")")


if __name__ == "__main__":
    _autoteste()
