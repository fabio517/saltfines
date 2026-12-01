# -*- coding: utf-8 -*-
"""Tabela mestra da validacao do saltfines contra o PHREEQC (V01 a V12).

Le, sem alterar, os arquivos de cada teste:

  Vxx_*/resultados/veredito.json         linhas do veredito (uma por metrica)
  Vxx_*/resultados/auditoria_r*.md       auditorias adversariais (a ultima que cobre o teste e a vinculante)
  00_mapas/MATRIZ_VALIDACAO.md           secao 1 (nivel da escada de cada teste)
  V07_celula0D/resultados/solver_tight/  e V12_ponta_a_ponta/resultados/solver_tight/ (tempos do diagnostico P3)

e grava em resultados_gerais/:

  tabela_mestra.csv                todas as linhas de todos os veredito.json, com status e classe normalizados
  tabela_resumo.md                 resumo por teste (contagens, reprovacoes por classe, auditorias)
  auditorias.csv                   uma linha por auditoria (teste coberto, rodada, data, veredito)
  tempos_diagnostico_solver.csv    soma dos campos tempo_s das repeticoes com o Newton apertado (patch P3)

Normalizacao (nenhum valor, criterio ou classe dos testes e alterado; so a leitura e uniformizada):

  status       "aprovado" (passou = true), "reprovado" (passou = false), "registrado" (passou = null: sem criterio
               de aprovacao, ou classe E reportada e nao reprovada, ou desvio de especificacao); aceita tambem as
               variantes de texto "sim"/"nao"/"registrado" e as chaves "aprovado"/"pass".
  classe       D, S, M, C, E, "spec" (desvio de especificacao, usado no V03) ou "" (campo "none", vazio ou ausente);
               aceita rotulos com colchetes ("S [solver]") e as chaves "class"/"classe". S e a classe do piso do
               solver (matriz, secao 9; decisao D3 do autor, 13/10/2026).
  classe_falha so nas reprovadas: D, S, M, C, E ou "sem classe" (com o grupo do veredito entre parenteses quando
               houver: especificacao, H3, ponte, ...).
  origem_solver  marca descritiva, com a fonte, das reprovacoes cuja causa documentada e o Newton do pacote
               (tolerancia de parada ou jacobiano degenerado); a lista e explicita abaixo (ORIGEM_SOLVER).
  decisao_autor, evidencia_S, fonte_decisao  lidos do campo `decisao` que comum/aplica_decisoes.py grava nas linhas
               reclassificadas pelas decisoes do autor de 13/10/2026 (D1: pH informativo; D3: classe S, achado de
               modelo); evidencia_S e "demonstrada" (patch P3 ou auditoria/estudo com a tolerancia apertada) ou
               "atribuida".
  aciona_regra_2_7  nas reprovadas: "sim" so para falha de classe M de codigo ou modelo (regra 2.7 aplicada como
               decidido em D3); "nao" para S, D, C, E, sem classe e para o achado de modelo M (H3) do V09.

Roda depois de comum/aplica_decisoes.py (roda_tudo.py faz nessa ordem; a classificacao ja vem gravada nos veredito.json).

Uso:  python comum/gera_tabela_mestra.py      (qualquer Python 3; so biblioteca padrao)
"""
import csv
import datetime
import glob
import json
import os
import re
import sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAIDA = os.path.join(RAIZ, "resultados_gerais")

TESTES = ["V01_ancoras", "V02_tracador", "V03_damkohler", "V04_filtracao", "V05_redissolucao",
          "V06_dissolucao_mineral", "V07_celula0D", "V08_cimento_secagem", "V09_frente_seca_residual",
          "V10_deposito_sal", "V11_captura_amplificada", "V12_ponta_a_ponta"]

# Reprovacoes cuja causa, documentada no proprio teste ou na auditoria vinculante, e o Newton do pacote.
# (teste, metrica) -> descricao com a fonte. Marca descritiva: nao muda status nem classe.
ORIGEM_SOLVER = {
    ("V02_tracador", "balancos_a_Y"): "tolerancia do Newton: passos aceitos com 0 iteracoes (snes_atol 1e-11); V02 LEIAME 6.5",
    ("V02_tracador", "balancos_a_C"): "tolerancia do Newton: passos aceitos com 0 iteracoes (snes_atol 1e-11); V02 LEIAME 6.5",
    ("V02_tracador", "balancos_b"): "tolerancia do Newton (hipotese, nao medida em b); V02 LEIAME 6.5",
    ("V02_tracador", "E_ref_a_C"): "jacobiano degenerado em C = 0 (uma celula virgem por iteracao); V02 LEIAME 6.5",
    ("V02_tracador", "n_cuts_a_C"): "jacobiano degenerado em C = 0 com snes_max_it = 40; V02 LEIAME 6.5 e auditoria r2",
    ("V04_filtracao", "fines_err_in"): "tolerancia do Newton (snes_atol sobre residuo escalado, piso _ESCALA_MIN); V04 LEIAME 9.3",
    ("V05_redissolucao", "salt_err_in_max"): "tolerancia do Newton; confirmada com SNES apertado na auditoria r3, secao 7",
    ("V07_celula0D", "salt_err (Model.balance_errors, global) maximo"): "tolerancia do Newton (snes_rtol 1e-9), demonstrada com o patch P3; V07 LEIAME 6.6",
    ("V08_cimento_secagem", "orcamento_finos_dominio_menos_1_max"): "tolerancia do Newton (estudo de tolerancia); V08 LEIAME 7.2",
    ("V08_cimento_secagem", "orcamento_finos_celula0_menos_1_max"): "tolerancia do Newton (estudo de tolerancia); V08 LEIAME 7.2",
    ("V10_deposito_sal", "salt_err_max"): "tolerancia de parada do Newton (snes_rtol 1e-9, snes_atol 1e-11), atribuida por analogia com V07; V10 LEIAME 6.6",
    ("V10_deposito_sal", "salt_err_max_L100"): "tolerancia de parada do Newton (snes_rtol 1e-9, snes_atol 1e-11), atribuida por analogia com V07; V10 LEIAME 6.6",
    ("V11_captura_amplificada", "orcamento_finos_P0_1e-5"): "tolerancia do Newton (snes_atol, piso _ESCALA_MIN da equacao de P); V11 LEIAME 6.1",
    ("V12_ponta_a_ponta", "salt_err_max_todas"): "tolerancia do Newton, demonstrada com o patch P3; V12 LEIAME 6.7",
    ("V12_ponta_a_ponta", "fines_err_max_todas"): "tolerancia do Newton, demonstrada com o patch P3; V12 LEIAME 6.7",
}


def rel(caminho):
    return os.path.relpath(caminho, RAIZ)


def niveis_da_matriz():
    """Nivel da escada de cada teste, lido da tabela da secao 1 de 00_mapas/MATRIZ_VALIDACAO.md."""
    out = {}
    caminho = os.path.join(RAIZ, "00_mapas", "MATRIZ_VALIDACAO.md")
    with open(caminho, encoding="utf-8") as fh:
        for linha in fh:
            m = re.match(r"\|\s*(V\d\d)\s*\|\s*([^|]+?)\s*\|", linha)
            if m and m.group(1) not in out:
                out[m.group(1)] = m.group(2)
    return out


def _primeiro(r, *chaves, padrao=None):
    for k in chaves:
        if k in r:
            return r[k]
    return padrao


def norm_status(passou):
    if passou is True:
        return "aprovado"
    if passou is False:
        return "reprovado"
    if passou is None:
        return "registrado"
    s = str(passou).strip().lower()
    if s in ("true", "sim", "yes", "passou", "aprovado", "pass"):
        return "aprovado"
    if s in ("false", "nao", "não", "no", "reprovado", "fail", "falhou"):
        return "reprovado"
    return "registrado"


def norm_classe(classe):
    if classe is None:
        return ""
    s = str(classe).strip()
    if s.lower() in ("", "none", "null", "-", "n/a"):
        return ""
    if s.lower().startswith("spec"):
        return "spec"
    m = re.match(r"([DSMCE])\b", s)
    return m.group(1) if m else s


def fmt(v):
    """Valor curto para leitura (4 algarismos significativos; listas elemento a elemento)."""
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, (int, float)):
        if v == 0:
            return "0"
        if isinstance(v, int) and abs(v) < 1e6:
            return str(v)
        return f"{v:.4g}"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(fmt(x) for x in v) + "]"
    if v is None:
        return ""
    return str(v)


def le_vereditos():
    linhas = []
    for teste in TESTES:
        caminho = os.path.join(RAIZ, teste, "resultados", "veredito.json")
        with open(caminho, encoding="utf-8") as fh:
            dados = json.load(fh)
        if isinstance(dados, dict):          # variante: {"linhas": [...]} ou {"veredito": [...]}
            dados = _primeiro(dados, "linhas", "veredito", "metricas", padrao=[])
        for i, r in enumerate(dados):
            metrica = _primeiro(r, "metrica", "metric", "nome", padrao="")
            passou = _primeiro(r, "passou", "aprovado", "pass")
            classe_b = _primeiro(r, "classe", "class")
            grupo = _primeiro(r, "grupo", "group") or ""
            status = norm_status(passou)
            classe = norm_classe(classe_b)
            classe_falha = ""
            if status == "reprovado":
                if classe in ("D", "S", "M", "C", "E"):
                    classe_falha = classe
                else:
                    classe_falha = "sem classe" + (f" ({grupo})" if grupo else "")
            dec = r.get("decisao") or {}
            decisao = ""
            if dec:
                decisao = f"{dec.get('id', '')}: {dec.get('acao', '')}; era {dec.get('classe_anterior')}" + \
                          (f" [{dec['grupo_anterior']}]" if dec.get("grupo_anterior") else "") + \
                          f", passou {json.dumps(dec.get('passou_anterior'))}"
            aciona = ""
            if status == "reprovado":
                aciona = "sim" if (classe_falha == "M" and "achado de modelo" not in dec.get("acao", "")) else "nao"
            rotulo = (classe or "none") + (f" [{grupo}]" if grupo else "")
            valor = _primeiro(r, "valor", "value")
            linhas.append({
                "teste": teste[:3],
                "pasta": teste,
                "linha": i,
                "metrica": metrica,
                "conjunto": _primeiro(r, "conjunto", padrao="") or "",
                "malha": fmt(_primeiro(r, "malha", "mesh")),
                "dt": fmt(_primeiro(r, "dt")),
                "valor": fmt(valor),
                "valor_json": json.dumps(valor, ensure_ascii=False),
                "referencia": fmt(_primeiro(r, "referencia", "reference")),
                "tolerancia": fmt(_primeiro(r, "tolerancia", "tolerance")),
                "criterio": _primeiro(r, "criterio", "criterion", padrao="") or "",
                "passou_bruto": json.dumps(passou),
                "status": status,
                "classe_bruta": "" if classe_b is None else str(classe_b),
                "grupo": grupo,
                "classe": classe,
                "rotulo_classe": rotulo,
                "classe_falha": classe_falha,
                "origem_solver": ORIGEM_SOLVER.get((teste, metrica), "") if status == "reprovado" else "",
                "decisao_autor": decisao,
                "evidencia_S": dec.get("evidencia", ""),
                "fonte_decisao": dec.get("fonte", ""),
                "aciona_regra_2_7": aciona,
                "nota": _primeiro(r, "nota", "note", padrao="") or "",
                "fonte": rel(caminho),
            })
    return linhas


RE_VEREDITO = re.compile(r"Veredito[^:*\n]*:\s*\**\s*`?([^`*.\n]+)")


def le_auditorias():
    auds = []
    for caminho in sorted(glob.glob(os.path.join(RAIZ, "V*", "resultados", "auditoria_r*.md"))):
        with open(caminho, encoding="utf-8") as fh:
            texto = fh.read()
        titulo = texto.splitlines()[0]
        cabeca = re.split(r"[:—]", titulo, maxsplit=1)[0]
        cobre = sorted(set(re.findall(r"V\d\d", cabeca)))
        rodada = int(re.search(r"auditoria_r(\d+)\.md$", caminho).group(1))
        data = re.search(r"Data:\s*(\d{4}-\d{2}-\d{2})", texto)
        m = RE_VEREDITO.search(texto)
        frase = m.group(1).strip() if m else ""
        f = frase.lower()
        if "issues" in f:
            veredito = "issues"
        elif "confirm" in f:
            veredito = "confirmado" + (" com ressalvas menores" if "ressalva" in f else "")
        else:
            veredito = "?"
        auds.append({"arquivo": rel(caminho), "pasta": caminho.split(os.sep)[-3], "cobre": "+".join(cobre),
                     "rodada": rodada, "data": data.group(1) if data else "",
                     "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(caminho)).isoformat(timespec="seconds"),
                     "veredito": veredito, "frase": frase})
    return auds


def tempos_solver():
    """Soma de tempo_s das repeticoes com o Newton apertado (patch P3), por teste e nivel."""
    out = []
    for teste in ("V07_celula0D", "V12_ponta_a_ponta"):
        base = os.path.join(RAIZ, teste, "resultados", "solver_tight")
        for nivel in sorted(d for d in os.listdir(base) if os.path.isdir(os.path.join(base, d))):
            n, soma = 0, 0.0
            for f in glob.glob(os.path.join(base, nivel, "*.json")):
                if f.endswith(".newton.json"):
                    continue
                with open(f, encoding="utf-8") as fh:
                    d = json.load(fh)
                t = d.get("tempo_s")
                if isinstance(t, (int, float)):
                    n += 1
                    soma += t
            out.append({"teste": teste[:3], "nivel": nivel, "rodadas_com_tempo": n, "soma_tempo_s": round(soma, 1),
                        "soma_tempo_min": round(soma / 60.0, 1), "fonte": rel(os.path.join(base, nivel)) + "/*.json"})
        tot = [r for r in out if r["teste"] == teste[:3]]
        s_tot = sum(r["soma_tempo_s"] for r in tot)
        out.append({"teste": teste[:3], "nivel": "TOTAL", "rodadas_com_tempo": sum(r["rodadas_com_tempo"] for r in tot),
                    "soma_tempo_s": round(s_tot, 1), "soma_tempo_min": round(s_tot / 60.0, 1),
                    "fonte": rel(base) + "/L*/*.json"})
    return out


def grava_csv(caminho, linhas, campos):
    with open(caminho, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=campos)
        w.writeheader()
        for r in linhas:
            w.writerow({k: r.get(k, "") for k in campos})


def resumo_md(linhas, auds, niveis):
    cls_cols = ["D", "S", "M", "C", "E", "sem classe"]
    por_teste = {}
    for t in TESTES:
        L = [r for r in linhas if r["pasta"] == t]
        rep = [r for r in L if r["status"] == "reprovado"]
        cont = {c: 0 for c in cls_cols}
        for r in rep:
            cf = r["classe_falha"]
            cont["sem classe" if cf.startswith("sem classe") else cf] += 1
        reg_cls = {}
        for r in L:
            if r["status"] == "registrado" and r["classe"]:
                reg_cls[r["classe"]] = reg_cls.get(r["classe"], 0) + 1
        a = sorted([x for x in auds if t[:3] in x["cobre"].split("+")], key=lambda x: (x["mtime"], x["rodada"]))
        leiame = os.path.join(RAIZ, t, "LEIAME.md")
        leiame_mtime = datetime.datetime.fromtimestamp(os.path.getmtime(leiame)).isoformat(timespec="seconds")
        por_teste[t] = {
            "n": len(L), "ap": sum(r["status"] == "aprovado" for r in L), "rp": len(rep),
            "rg": sum(r["status"] == "registrado" for r in L), "cls": cont, "reg_cls": reg_cls,
            "s_dem": sum(1 for r in rep if r["classe_falha"] == "S" and r["evidencia_S"] == "demonstrada"),
            "s_atr": sum(1 for r in rep if r["classe_falha"] == "S" and r["evidencia_S"] == "atribuida"),
            "aciona": sum(1 for r in rep if r["aciona_regra_2_7"] == "sim"),
            "achado": sum(1 for r in rep if r["classe_falha"] == "M" and r["aciona_regra_2_7"] == "nao"),
            "auds": a, "leiame_depois": bool(a) and leiame_mtime > a[-1]["mtime"], "leiame_mtime": leiame_mtime,
        }
    agora = datetime.datetime.now().isoformat(timespec="seconds")
    out = []
    out.append("# Tabela-resumo da validação (gerada)\n")
    out.append(f"Gerada por `comum/gera_tabela_mestra.py` em {agora}, a partir de `Vxx_*/resultados/veredito.json` e "
               "`Vxx_*/resultados/auditoria_r*.md`, já com as decisões do autor de 13/10/2026 "
               "(`00_mapas/DECISAO_AUTOR_escada.md`, aplicadas por `comum/aplica_decisoes.py`). Não editar à mão: rodar o "
               "script de novo. A tabela completa, com uma linha por métrica, está em `resultados_gerais/tabela_mestra.csv`.\n")
    out.append("## 1. Contagens por teste\n")
    out.append("| Teste | Nível | Linhas | Aprovadas | Reprovadas | Registradas | Reprovadas por classe: D / S¹ / M / C / E / sem classe² | S: demonstradas / atribuídas³ | M que aciona a regra 2.7⁴ | Registradas com classe |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    tot = {"n": 0, "ap": 0, "rp": 0, "rg": 0, "s_dem": 0, "s_atr": 0, "aciona": 0, "achado": 0, "cls": {c: 0 for c in cls_cols}}
    for t in TESTES:
        p = por_teste[t]
        cl = " / ".join(str(p["cls"][c]) for c in cls_cols)
        rc = ", ".join(f"{k} {v}" for k, v in sorted(p["reg_cls"].items())) or "–"
        sv = f"{p['s_dem']} / {p['s_atr']}" if (p["s_dem"] or p["s_atr"]) else "–"
        ac = f"{p['aciona']}" + (f" (+{p['achado']} achado de modelo)" if p["achado"] else "")
        out.append(f"| {t[:3]} | {niveis.get(t[:3], '')} | {p['n']} | {p['ap']} | {p['rp']} | {p['rg']} | {cl} | {sv} | {ac} | {rc} |")
        for k in ("n", "ap", "rp", "rg", "s_dem", "s_atr", "aciona", "achado"):
            tot[k] += p[k]
        for c in cls_cols:
            tot["cls"][c] += p["cls"][c]
    out.append(f"| **Total** | | **{tot['n']}** | **{tot['ap']}** | **{tot['rp']}** | **{tot['rg']}** | "
               f"**{' / '.join(str(tot['cls'][c]) for c in cls_cols)}** | **{tot['s_dem']} / {tot['s_atr']}** | "
               f"**{tot['aciona']}** (+{tot['achado']} achado de modelo) | |")
    out.append("")
    out.append("¹ S: solver, tolerância da iteração não linear (classe nova da seção 9 da matriz; decisão D3 do autor, "
               "13/10/2026): erro que cai com `snes_rtol` e `snes_atol` do Newton, sem mudar a física, e que não cai com dx, dt ou τ. "
               "Uma reprovação S ou D não reprova o teste para a regra 2.7.  ")
    out.append("² Sem classe: reprovações que o teste não classifica em D, S, M, C ou E (desvio de especificação, H3, ponte de "
               "banco, ferramenta); o grupo de cada uma está na coluna `classe_falha` da tabela mestra.  ")
    out.append("³ Evidência de cada reprovação S (campo `evidencia_S` da tabela mestra): demonstrada pelo patch P3 ou por "
               "auditoria ou estudo que mostrou o erro cair com a tolerância do Newton; atribuída, quando a causa está "
               "documentada mas não houve repetição com a tolerância apertada. A origem de cada uma está na coluna "
               "`origem_solver` (lista explícita `ORIGEM_SOLVER` deste script).  ")
    out.append("⁴ Reprovações de classe M de código ou modelo, as únicas que acionam a regra 2.7 (decisão D3). O achado de modelo β_f "
               "do V09 continua M, mas é achado de modelo (hipótese H3), não defeito de implementação, e não aciona a regra.\n")
    out.append("## 2. Auditorias\n")
    out.append("| Teste | Rodadas | Vereditos em ordem | Auditoria vinculante (a última que cobre o teste) | Veredito vinculante | LEIAME alterado depois dela⁵ |")
    out.append("|---|---|---|---|---|---|")
    for t in TESTES:
        p = por_teste[t]
        a = p["auds"]
        seq = " → ".join(f"r{x['rodada']}{'*' if x['pasta'] != t else ''} {x['veredito']}" for x in a)
        ult = a[-1] if a else None
        out.append(f"| {t[:3]} | {len(a)} | {seq} | `{ult['arquivo'] if ult else ''}` | {ult['veredito'] if ult else ''} | "
                   f"{'sim (' + p['leiame_mtime'] + ')' if p['leiame_depois'] else 'não'} |")
    out.append("")
    out.append("\\* Auditoria conjunta guardada na pasta de outro teste (`V07_celula0D/resultados/auditoria_r5.md` e "
               "`auditoria_r6.md` cobrem V07 e V12).  ")
    out.append("⁵ Data de modificação do `LEIAME.md` posterior à da auditoria vinculante (texto revisado e ainda não "
               "auditado; desde 13/10/2026 isso inclui as revisões \"Decisões do autor\", que não foram reauditadas). "
               "Um veredito \"confirmado\" confirma o relatório do executor (números, mapeamentos e classes); "
               "não significa que o teste foi aprovado.\n")
    out.append("## 3. Linhas reclassificadas pelas decisões do autor (13/10/2026)\n")
    out.append("Gerada do campo `decisao` dos `veredito.json`. Nenhum valor mudou; só a classe (D3) ou, no caso do pH (D1), "
               "a condição de critério de aprovação. A classe e o `passou` anteriores ficam no campo `decisao` do `veredito.json` e na "
               "coluna `decisao_autor` da tabela mestra; as colunas `classe_bruta` e `passou_bruto` já trazem o valor depois da decisão.\n")
    out.append("| Teste | Métrica | Conjunto | Antes | Depois | Evidência | Fonte |")
    out.append("|---|---|---|---|---|---|---|")
    for r in linhas:
        if not r["decisao_autor"]:
            continue
        dep = ("registrado (informativo)" if r["decisao_autor"].startswith("D1") else
               (r["classe"] + (f" [{r['grupo']}]" if r["grupo"] else "") + ("" if r["status"] != "reprovado" else " (reprovada)")))
        antes = r["decisao_autor"].split("era ", 1)[1]
        m = r["metrica"].replace("|", "\\|")
        m = m if len(m) <= 70 else m[:69] + "…"
        out.append(f"| {r['teste']} | `{m}` | {r['conjunto']} | {antes} | {dep} | {r['evidencia_S'] or '–'} | "
                   f"{r['fonte_decisao'].replace('|', chr(92) + '|')} |")
    out.append("")
    return "\n".join(out) + "\n"


def main():
    os.makedirs(SAIDA, exist_ok=True)
    niveis = niveis_da_matriz()
    linhas = le_vereditos()
    for r in linhas:
        r["nivel"] = niveis.get(r["teste"], "")
    campos = ["teste", "nivel", "linha", "metrica", "conjunto", "malha", "dt", "valor", "referencia", "tolerancia",
              "criterio", "status", "classe", "grupo", "rotulo_classe", "classe_falha", "aciona_regra_2_7",
              "origem_solver", "decisao_autor", "evidencia_S", "fonte_decisao", "passou_bruto", "classe_bruta", "valor_json", "nota", "fonte"]
    grava_csv(os.path.join(SAIDA, "tabela_mestra.csv"), linhas, campos)
    auds = le_auditorias()
    grava_csv(os.path.join(SAIDA, "auditorias.csv"), auds,
              ["arquivo", "pasta", "cobre", "rodada", "data", "mtime", "veredito", "frase"])
    grava_csv(os.path.join(SAIDA, "tempos_diagnostico_solver.csv"), tempos_solver(),
              ["teste", "nivel", "rodadas_com_tempo", "soma_tempo_s", "soma_tempo_min", "fonte"])
    with open(os.path.join(SAIDA, "tabela_resumo.md"), "w", encoding="utf-8") as fh:
        fh.write(resumo_md(linhas, auds, niveis))
    # conferencia: nenhum teste sem auditoria e nenhuma chave desconhecida em passou
    sem_aud = [t for t in TESTES if not any(t[:3] in a["cobre"].split("+") for a in auds)]
    print(f"{len(linhas)} linhas de veredito em {len(TESTES)} testes; {len(auds)} auditorias; "
          f"testes sem auditoria: {sem_aud or 'nenhum'}")
    print("saidas:", ", ".join(rel(os.path.join(SAIDA, n)) for n in
                                ("tabela_mestra.csv", "tabela_resumo.md", "auditorias.csv", "tempos_diagnostico_solver.csv")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
