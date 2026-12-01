# -*- coding: utf-8 -*-
"""Decisoes do autor de 13/10/2026 (00_mapas/DECISAO_AUTOR_escada.md) aplicadas aos veredito.json.

O autor tomou as tres decisoes que estavam pendentes (D1 a D3) depois do relatorio de validacao. Este modulo e a
unica fonte da reclassificacao de linhas que elas ditam; nenhum valor, criterio numerico ou resultado de
aprovacao/reprovacao medido e alterado (a unica excecao e a que a propria D1 manda: `dpH_max_caminho` deixa de ter
criterio de aprovacao e vira "registrado"). Cada linha tocada recebe o campo `decisao` (decisao, classe e `passou`
anteriores, evidencia) e uma frase no fim de `nota`; os campos originais ficam preservados em `decisao`.

Decisoes aplicadas
  D1  pH da tabela de salmoura (V01): `dpH_max_caminho` vira grandeza informativa (passou: false -> null; o valor
      4,15e-3 contra 2e-3 continua registrado). O V01 deixa de interromper a escada.
  D3  classe S (solver: tolerancia da iteracao nao linear; matriz, secao 9). Recebem S as reprovacoes de balanco de sal
      e de finos que se demonstrou, ou se atribuiu com evidencia, virem do residuo remanescente do Newton, e as do V02
      que vem do comportamento do Newton em meio virgem; os rotulos provisorios "D [solver]" de V07 e V12 viram S.
      Evidencia registrada em cada linha: "demonstrada" (patch P3, ou auditoria/estudo que mostrou o erro cair com a
      tolerancia) ou "atribuida" (causa documentada, sem repeticao com a tolerancia apertada).
      Uma reprovacao S ou D nao reprova o teste para a regra 2.7; so reprova uma falha M de codigo ou modelo.
      O achado de modelo beta_f do V09 continua M, anotado como achado de modelo (H3) que nao aciona a regra 2.7.
  D2  nao muda linhas; muda a leitura (comparacoes de frente com as ressalvas de V02, V03 e V06).

Uso como modulo: `aplica_linha(pasta, linha)` e chamada por `comum.vcomum.veredito` a cada linha gravada, de modo
que rodar de novo qualquer `compara.py` reproduz a classificacao. Uso como script (rede de seguranca, idempotente;
roda_tudo.py o executa antes de gera_tabela_mestra.py):

    python comum/aplica_decisoes.py              # aplica a todos os Vxx_*/resultados/veredito.json
    python comum/aplica_decisoes.py --verifica   # so confere (codigo de saida 1 se alguma linha ainda precisa de decisao)

Somente biblioteca padrao.
"""
import copy
import json
import os
import sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = "13/10/2026"
ARQUIVO_DECISAO = "00_mapas/DECISAO_AUTOR_escada.md"
TESTES = ["V01_ancoras", "V02_tracador", "V03_damkohler", "V04_filtracao", "V05_redissolucao",
          "V06_dissolucao_mineral", "V07_celula0D", "V08_cimento_secagem", "V09_frente_seca_residual",
          "V10_deposito_sal", "V11_captura_amplificada", "V12_ponta_a_ponta"]

DEMONSTRADA, ATRIBUIDA = "demonstrada", "atribuida"


def _regra(teste, acao, evidencia="", fonte="", metrica=None, prefixo=None, conjunto=None, qualquer_estado=False):
    return {"teste": teste, "acao": acao, "metrica": metrica, "prefixo": prefixo, "conjunto": conjunto,
            "evidencia": evidencia, "fonte": fonte, "qualquer_estado": qualquer_estado}


REGRAS = [
    # ---- D1 ---------------------------------------------------------------------------------------------------
    _regra("V01", "informativa", metrica="dpH_max_caminho",
           fonte="D1: o pH nao entra em nenhuma equacao do saltfines; densidade, a_w, CO2, omega e m_sat concordam a 1e-5 "
                 "(V01 LEIAME, secao 8)"),
    # ---- D3, V02 (bateria de balancos e Newton em meio virgem) -----------------------------------------------------
    _regra("V02", "S", DEMONSTRADA, "auditoria r1 repetiu N = 200 com tolerancias mais estritas: salt_err_in 2,3e-16 (V02 LEIAME 6.5)",
           metrica="balancos_a_Y"),
    _regra("V02", "S", DEMONSTRADA, "mesma rodada e mesmo balanco de sal de balancos_a_Y (auditoria r1; V02 LEIAME 6.5)",
           metrica="balancos_a_C"),
    _regra("V02", "S", DEMONSTRADA, "diagnostico_newton.py (iteracoes por celula virgem) e auditoria r1 (rtol 1e-13, atol 1e-15, "
                                    "max_it 60: E_ref cai a 2,27e-13); V02 LEIAME 6.5",
           metrica="E_ref_a_C"),
    _regra("V02", "S", DEMONSTRADA, "diagnostico_newton.py (29 iteracoes com Cr = 1; ~51 previstas com Cr = 2 contra snes_max_it = 40) "
                                    "e auditoria r2 (tentativa com Cr = 2: 40 iteracoes, SNES_DIVERGED_MAX_IT); V02 LEIAME 6.5",
           metrica="n_cuts_a_C"),
    _regra("V02", "S", ATRIBUIDA, "mesma assinatura de balancos_a_Y, hipotese nao medida no grupo b (V02 LEIAME 6.5)",
           metrica="balancos_b"),
    # ---- D3, demais testes -----------------------------------------------------------------------------------------
    _regra("V04", "S", ATRIBUIDA, "desvio reproduzido a 6,0e-14 pelo residuo de Newton acumulado (fines_err_in_menos_residuo_Newton); "
                                  "sem repeticao com a tolerancia apertada (V04 LEIAME 9.3)",
           metrica="fines_err_in"),
    _regra("V05", "S", DEMONSTRADA, "auditoria r3, secao 7: com setTolerances(1e-14, 1e-15) o salt_err_in cai de 1,5e-11 a 2,1e-16",
           metrica="salt_err_in_max"),
    _regra("V07", "S", DEMONSTRADA, "patch P3: com snes_rtol 1e-12 e snes_atol 1e-13 o maximo nas 108 rodadas cai a 2,69e-13; "
                                    "identidade do balanco por passo a 1,6e-15 (V07 LEIAME 6.6)",
           prefixo="salt_err (Model.balance_errors, global) maximo"),
    _regra("V07", "S", DEMONSTRADA, "patch P3 (V07 LEIAME 6.6): o erro cai com a tolerancia do Newton e nao com dt",
           prefixo="salt_err: rodadas com |sal da celula/sal inicial - 1|", qualquer_estado=True),
    _regra("V08", "S", DEMONSTRADA, "estudo de tolerancia do Newton (resultados/orcamento_tolerancia.json): o orcamento cai de 3,8e-10 "
                                    "a 1,7e-11 com (rtol 1e-10, atol 1e-12); V08 LEIAME 7.2",
           metrica="orcamento_finos_dominio_menos_1_max"),
    _regra("V08", "S", DEMONSTRADA, "estudo de tolerancia do Newton (resultados/orcamento_tolerancia.json): o orcamento da celula 0 cai de "
                                    "4,0e-10 a 1,7e-11 com (rtol 1e-10, atol 1e-12); V08 LEIAME 7.2",
           metrica="orcamento_finos_celula0_menos_1_max"),
    _regra("V10", "S", ATRIBUIDA, "tolerancia de parada do Newton por analogia com V07; V10 nao repetiu rodadas com o Newton apertado "
                                  "(V10 LEIAME 6.6)",
           metrica="salt_err_max"),
    _regra("V10", "S", ATRIBUIDA, "tolerancia de parada do Newton por analogia com V07; V10 nao repetiu rodadas com o Newton apertado "
                                  "(V10 LEIAME 6.6)",
           metrica="salt_err_max_L100"),
    _regra("V11", "S", ATRIBUIDA, "desvio reproduzido a 1,1e-14 pelo residuo de Newton acumulado (orcamento_finos_menos_residuo_de_Newton); "
                                  "sem repeticao com a tolerancia apertada (V11 LEIAME 6.1; V04 achado 3)",
           metrica="orcamento_finos_P0_1e-5"),
    _regra("V12", "S", DEMONSTRADA, "patch P3: com snes_rtol = snes_atol = 1e-12 as rodadas acima passam (salt_err_max_Newton_apertado "
                                    "9,4e-15; V12 LEIAME 6.7)",
           metrica="salt_err_max_todas"),
    _regra("V12", "S", DEMONSTRADA, "patch P3: com snes_rtol = snes_atol = 1e-12 a rodada acima passa (fines_err_max_Newton_apertado "
                                    "1,2e-15; V12 LEIAME 6.7)",
           metrica="fines_err_max_todas"),
    # ---- D3, achado de modelo (classe M mantida) -------------------------------------------------------------------
    _regra("V09", "achado_modelo",
           fonte="achado de modelo (hipotese H3, sal fantasma e defeito de agua), nao defeito de implementacao; "
                 "a regra 2.7 trata dos testes que verificam o codigo (V09 LEIAME 6.4)",
           prefixo="ACHADO: beta_f", conjunto="*"),
]


def _casa(regra, pasta, linha):
    if not pasta.startswith(regra["teste"]):
        return False
    m = linha.get("metrica", "")
    if regra["metrica"] is not None and m != regra["metrica"]:
        return False
    if regra["prefixo"] is not None and not m.startswith(regra["prefixo"]):
        return False
    return regra["conjunto"] == "*" or (linha.get("conjunto") or None) == regra["conjunto"]


def _rotulo(d):
    c = d.get("classe")
    g = d.get("grupo")
    return f"{c}{' [' + g + ']' if g else ''}"


def aplica_linha(pasta, linha):
    """Devolve `linha` (a mesma, alterada) com a decisao aplicada; nao faz nada se nao houver regra ou se ja foi aplicada."""
    if "decisao" in linha:
        return linha
    pasta = os.path.basename(str(pasta).rstrip("/"))
    for r in REGRAS:
        if not _casa(r, pasta, linha):
            continue
        antes = {"classe": linha.get("classe"), "grupo": linha.get("grupo"), "passou": linha.get("passou")}
        nota = (linha.get("nota") or "").rstrip()
        if r["acao"] == "S":
            if not (linha.get("passou") is False or r["qualquer_estado"]):
                return linha
            linha["classe"] = "S"
            frase = (f"Decisao do autor D3 ({DATA}): classe S (solver, tolerancia da iteracao nao linear); era {_rotulo(antes)}. "
                     f"Evidencia {r['evidencia']}: {r['fonte']}. Uma reprovacao S nao reprova o teste para a regra 2.7.")
            linha["decisao"] = {"id": "D3", "data": DATA, "acao": "classe S", "classe_anterior": antes["classe"],
                                "grupo_anterior": antes["grupo"], "passou_anterior": antes["passou"],
                                "evidencia": r["evidencia"], "fonte": r["fonte"], "arquivo": ARQUIVO_DECISAO}
        elif r["acao"] == "informativa":
            if linha.get("passou") is not False:
                return linha
            linha["passou"] = None
            crit = linha.get("criterio") or ""
            linha["criterio"] = "registrado (informativo, sem criterio de aprovacao)" + (f"; criterio anterior: {crit}" if crit else "")
            frase = (f"Decisao do autor D1 ({DATA}): grandeza informativa, sem criterio de aprovacao (era reprovada contra {fmt_tol(linha)}); "
                     f"{r['fonte']}. O V01 deixa de interromper a escada.")
            linha["decisao"] = {"id": "D1", "data": DATA, "acao": "informativa", "classe_anterior": antes["classe"],
                                "grupo_anterior": antes["grupo"], "passou_anterior": antes["passou"],
                                "evidencia": "", "fonte": r["fonte"], "arquivo": ARQUIVO_DECISAO}
        elif r["acao"] == "achado_modelo":
            if not (linha.get("passou") is False and linha.get("classe") == "M"):
                return linha
            frase = f"Decisao do autor D3 ({DATA}): classe M mantida, como {r['fonte']}."
            linha["decisao"] = {"id": "D3", "data": DATA, "acao": "achado de modelo (classe M mantida)",
                                "classe_anterior": antes["classe"], "grupo_anterior": antes["grupo"],
                                "passou_anterior": antes["passou"], "evidencia": "", "fonte": r["fonte"],
                                "arquivo": ARQUIVO_DECISAO}
        else:
            raise ValueError(r["acao"])
        linha["nota"] = (nota + " " if nota else "") + frase
        return linha
    return linha


def fmt_tol(linha):
    t = linha.get("tolerancia")
    return f"{t:g}" if isinstance(t, (int, float)) else str(t)


def aplica_arquivo(caminho):
    """Aplica as regras a um veredito.json; regrava so se algo mudou. Devolve (n_linhas_alteradas, n_linhas)."""
    pasta = os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(caminho))))
    with open(caminho, encoding="utf-8") as fh:
        linhas = json.load(fh)
    n = 0
    for l in linhas:
        antes = copy.deepcopy(l)
        aplica_linha(pasta, l)
        if l != antes:
            n += 1
    if n:
        with open(caminho, "w", encoding="utf-8") as fh:
            json.dump(linhas, fh, indent=1, ensure_ascii=False)
    return n, len(linhas)


def pendencias():
    """Linhas reprovadas de grupo solver com classe D ou M, ou com rotulo provisorio, sem decisao registrada."""
    out = []
    for t in TESTES:
        with open(os.path.join(RAIZ, t, "resultados", "veredito.json"), encoding="utf-8") as fh:
            for l in json.load(fh):
                if "decisao" in l:
                    continue
                if l.get("grupo") == "solver" and l.get("classe") in ("D", "M") and l.get("passou") is not True:
                    out.append((t, l.get("metrica")))
                if l.get("metrica") == "dpH_max_caminho" and l.get("passou") is False:
                    out.append((t, l.get("metrica")))
    return out


def main(argv):
    verifica = "--verifica" in argv
    tot = 0
    for t in TESTES:
        caminho = os.path.join(RAIZ, t, "resultados", "veredito.json")
        if verifica:
            continue
        n, total = aplica_arquivo(caminho)
        tot += n
        print(f"{t}: {n} linha(s) alterada(s) de {total}" if n else f"{t}: sem alteracao ({total} linhas)")
    pend = pendencias()
    print(f"decisoes de {ARQUIVO_DECISAO} ({DATA}): {tot} linha(s) alterada(s); pendencias: {pend or 'nenhuma'}")
    return 1 if pend else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
