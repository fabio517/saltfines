"""Black box: JSON cases, run matrices, tables and resumption.

Most of it does not simulate: it reads, validates and writes files in
milliseconds. The few tests that simulate use a tiny profile (domain 12, 120
cells, PVI 0.2, a few seconds each) on the LEGACY case, to close the loop end
to end: evaluate, campaign, resumption and abort on a systemic error. The
legacy case guarantees deposited salt and fines already at PVI 0.2; with the
physical c_w of the default case the dry zone would not exist yet. The
parallel-process one is slow and only runs with --runslow.
"""

import csv
import json
import math
from dataclasses import fields

import pytest

from pathlib import Path

from saltfines import LEGADO, Params
from saltfines import blackbox as bb

MINUSCULO = {"domain_length": 12.0, "mesh_cells": 120, **LEGADO}
PVI_MIN = 0.2
PACOTE = Path(__file__).resolve().parents[1]


# ------------------------------------------------------------- the case
def test_grupos_cobrem_todos_os_parametros_uma_vez():
    campos = {f.name for f in fields(Params)}
    agrupados = [n for g in bb.GROUPS.values() for n in g]
    assert set(agrupados) == campos, set(agrupados) ^ campos
    assert len(agrupados) == len(set(agrupados))


def test_template_reproduz_o_caso_base_e_faz_ida_e_volta(tmp_path):
    t = bb.CaseFile.template()
    assert t.params() == Params()
    arquivo = t.save(tmp_path / "caso.json")
    t2 = bb.CaseFile.load(arquivo)
    assert t2.params() == Params()
    assert t2.fatores == t.fatores
    dados = json.loads(arquivo.read_text(encoding="utf-8"))
    assert set(dados["parametros"]) == set(bb.GROUPS)
    for f in t2.fatores.values():
        assert f.baixo is not None and f.alto is not None
        assert f.baixo < f.alto


def test_caso_base_versionado_e_o_template_do_caso_padrao():
    """`caso_base.json` is what `saltfines template` writes: the default case."""
    versionado = bb.CaseFile.load(PACOTE / "caso_base.json")
    t = bb.CaseFile.template()
    assert versionado.params() == t.params() == Params()
    assert (versionado.pvi, versionado.amostragem_pvi) == (t.pvi,
                                                           t.amostragem_pvi)
    assert versionado.fatores == t.fatores
    assert versionado.resposta == t.resposta == "skin_k"


def test_caso_legado_versionado_reproduz_o_caso_anterior():
    """`exemplos/caso_legado.json` is the default case until 16/10/2026, in full."""
    legado = bb.CaseFile.load(PACOTE / "exemplos" / "caso_legado.json")
    assert legado.params() == Params.legado()
    assert (legado.pvi, legado.amostragem_pvi) == (0.35, 0.02)
    for nome, valor in LEGADO.items():
        assert getattr(legado.params(), nome) == valor, nome


def test_niveis_do_template_produzem_params_validos():
    """A level violating `Params` would surface only hours later, mid-campaign."""
    t = bb.CaseFile.template()
    for letra in t.fatores:
        for nivel in (-1.0, 0.0, 1.0):
            t.params(**t.values_for({letra: nivel}))


def test_regra_multiplicativa_e_niveis_explicitos():
    c = bb.CaseFile(fatores={"A": bb.Factor("porosidade"),
                             "B": bb.Factor("beta_a", baixo=100.0, alto=300.0)},
                    variacao=0.5)
    assert c.level_values("A") == pytest.approx((0.15, 0.45))
    v = c.values_for({"A": -1, "B": 0})
    assert v["porosidade"] == pytest.approx(0.15)
    assert v["beta_a"] == pytest.approx(200.0)        # centre point
    assert c.values_for({"B": 1})["beta_a"] == pytest.approx(300.0)


@pytest.mark.parametrize("dados", [
    {"resposta": "skin"},                                    # does not exist
    {"pvi": -1.0},
    {"amostragem_pvi": 1.0, "pvi": 0.5},
    {"parametros": {"porosidad": 0.3}},                      # typo
    {"parametros": {"a": {"porosidade": 0.3}, "b": {"porosidade": 0.2}}},
    {"fatores": {"A": {"parametro": "porosidade"},
                 "B": {"parametro": "porosidade"}}},
    {"fatores": {"A": {"parametro": "porosidade", "teto": 1.0}}},
    {"fatores": {"A": {"baixo": 0.1}}},
    {"fatores": {"1A": {"parametro": "porosidade"}}},
    {"chave_estranha": 1},
    {"versao": 99},
    {"parametros": {"omega_0": 0.9}},                        # invalid in Params
])
def test_caso_mal_formado_falha_ao_carregar(dados):
    with pytest.raises(ValueError):
        bb.CaseFile.from_dict(dados)


def test_chaves_com_sublinhado_sao_comentarios():
    c = bb.CaseFile.from_dict({
        "_nota": "x",
        "parametros": {"_doc": "y", "grupo": {"_doc": "z", "porosidade": 0.25}}})
    assert c.params().porosidade == 0.25


def test_fator_pode_ser_so_o_nome_do_parametro():
    c = bb.CaseFile.from_dict({"fatores": {"A": "porosidade"}})
    assert c.fatores["A"] == bb.Factor("porosidade")


def test_coercao_de_tipos():
    c = bb.CaseFile.from_dict({"parametros": {"mesh_cells": 200.0,
                                              "use_meniscus": "false",
                                              "beta_a": 1}})
    p = c.params()
    assert p.mesh_cells == 200 and isinstance(p.mesh_cells, int)
    assert p.use_meniscus is False
    assert p.beta_a == 1.0
    with pytest.raises(ValueError):
        bb.CaseFile.from_dict({"parametros": {"mesh_cells": 200.5}})


def test_json_invalido_da_mensagem_com_o_caminho(tmp_path):
    arquivo = tmp_path / "quebrado.json"
    arquivo.write_text("{'parametros': }", encoding="utf-8")
    with pytest.raises(ValueError, match="quebrado.json"):
        bb.CaseFile.load(arquivo)


# ----------------------------------------------------------- the matrix
CASO2 = bb.CaseFile(fatores={"A": bb.Factor("porosidade"),
                             "B": bb.Factor("beta_a")})


def _escreve(tmp_path, nome, texto):
    arquivo = tmp_path / nome
    arquivo.write_text(texto, encoding="utf-8")
    return arquivo


def test_matriz_design_expert_sem_cabecalho(tmp_path):
    """Tabs, CRLF, trailing tab and shuffled RunOrder, as Design-Expert
    exports them."""
    m = _escreve(tmp_path, "m.txt",
                 "3\t1\t-1\t1\t\r\n1\t2\t-1\t-1\t\r\n4\t3\t1\t1\r\n2\t4\t1\t-1")
    ens = bb.read_matrix(m, CASO2)
    assert [e.std_order for e in ens] == [3, 1, 4, 2]
    assert ens[0].run_order == 1
    assert ens[0].levels == {"A": -1.0, "B": 1.0}
    assert ens[0].coded
    over = bb.trial_overrides(CASO2, ens[1])
    assert over["porosidade"] == pytest.approx(0.15)
    assert over["beta_a"] == pytest.approx(500.0)


def test_matriz_com_cabecalho_codificada_e_de_valores(tmp_path):
    m = _escreve(tmp_path, "c.csv", "Std;Run;A;B\n1;1;-1;-1\n2;2;+1;-1\n")
    ens = bb.read_matrix(m, CASO2)
    assert ens[1].levels == {"A": 1.0, "B": -1.0} and ens[1].coded
    v = _escreve(tmp_path, "v.csv",
                 "StdOrder;porosidade;beta_a\n1;0,25;1500\n2;0,35;800\n")
    ens = bb.read_matrix(v, CASO2)
    assert not ens[0].coded
    assert ens[0].levels == {"porosidade": 0.25, "beta_a": 1500.0}
    assert ens[1].run_order == 2
    assert bb.trial_overrides(CASO2, ens[1]) == {"porosidade": 0.35,
                                                 "beta_a": 800.0}


def test_matriz_so_com_fatores_recebe_ordem_sequencial(tmp_path):
    m = _escreve(tmp_path, "s.csv", "A,B\n-1,-1\n1,1\n")
    ens = bb.read_matrix(m, CASO2)
    assert [(e.std_order, e.run_order) for e in ens] == [(1, 1), (2, 2)]


@pytest.mark.parametrize("texto,trecho", [
    ("1\t1\t-1\t1\t1\n", "declares 2 factor"),
    ("Std,Run,A,Z\n1,1,-1,1\n", "column 'Z'"),
    ("Std,Run,A,porosidade\n1,1,-1,0.3\n", "mixes"),
    ("1\t1\t-1\tx\n", "not a number"),
    ("1\t1\t-1\t1\n1\t2\t1\t1\n", "repeated"),
    ("1\t1\t-1\n", "declares 2 factor"),
    ("", "empty"),
    ("Std,Run\n1,1\n", "no factor column"),
])
def test_matriz_mal_formada_falha_antes_de_simular(tmp_path, texto, trecho):
    with pytest.raises(ValueError, match=trecho):
        bb.read_matrix(_escreve(tmp_path, "m.txt", texto), CASO2)


def test_nivel_que_viola_params_e_apontado_pelo_stdorder(tmp_path):
    caso = bb.CaseFile(fatores={"A": bb.Factor("omega_0", alto=0.9)})
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n7\t2\t1\n")
    with pytest.raises(ValueError, match="StdOrder 7"):
        bb.read_matrix(m, caso)


# ----------------------------------------------------------- the table
def _avaliacao(valor, status="ok"):
    return bb.Evaluation(
        resposta=valor, resposta_nome="skin_k",
        observaveis={"skin_k": valor, "k_glob": 0.5, "pvi": 0.35},
        parametros={}, pvi_final=0.35, passos=10, cortes=0, tempo_s=1.5,
        status=status, erro="" if status == "ok" else "x")


def test_tabela_br_e_en_e_o_que_a_retomada_recupera(tmp_path):
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\t-1\n2\t2\t1\t-1\n3\t3\t-1\t1\n")
    ens = bb.read_matrix(m, CASO2)
    res = {1: _avaliacao(10.5), 3: _avaliacao(float("nan"), "falhou")}
    p = bb.write_results(tmp_path / "r.csv", ens, res, "br")
    texto = p.read_text(encoding="utf-8")
    assert texto.splitlines()[0].startswith("StdOrder;RunOrder;A;B;resposta;")
    assert ";10,5;" in texto and "falhou" in texto
    assert len(texto.splitlines()) == 4          # the pending one appears empty
    rec = bb._recover(bb.read_results(p), ens, "skin_k")
    assert set(rec) == {1}                       # the failed one is redone
    assert rec[1].resposta == 10.5 and rec[1].observaveis["k_glob"] == 0.5
    p2 = bb.write_results(tmp_path / "r_en.csv", ens, res, "en")
    assert ",10.5," in p2.read_text(encoding="utf-8")
    assert set(bb._recover(bb.read_results(p2), ens, "skin_k")) == {1}


def test_tabela_de_outro_formato_nao_e_confundida_com_resultados(tmp_path):
    outra = _escreve(tmp_path, "x.csv", "a;b\n1;2\n")
    assert bb.read_results(outra) == {}


# ------------------------------------------------------ end to end
@pytest.fixture(scope="module")
def caso_minusculo():
    return bb.CaseFile(parametros=MINUSCULO, pvi=PVI_MIN,
                       amostragem_pvi=PVI_MIN / 2,
                       fatores={"A": bb.Factor("beta_a")})


def test_evaluate_devolve_resposta_e_observaveis(caso_minusculo):
    ev = bb.evaluate(caso_minusculo, on_fail="raise")
    assert ev.ok and math.isfinite(ev.resposta) and ev.resposta > 0.0
    assert ev.resposta == ev.observaveis["skin_k"]
    assert ev.pvi_final == pytest.approx(PVI_MIN, rel=1e-6)
    assert len(ev.historico) == 2 and ev.passos > 0
    assert ev.parametros["mesh_cells"] == 120
    assert abs(ev.observaveis["salt_err"]) < 1.0e-9
    d = ev.to_dict()
    assert bb.Evaluation.from_dict(d) == ev
    json.dumps(d)                                # serializable


def test_evaluate_aceita_caminho_dict_e_overrides(tmp_path, caso_minusculo):
    arquivo = caso_minusculo.save(tmp_path / "c.json")
    ev = bb.evaluate(str(arquivo), {"beta_a": 0.0, "beta_f": 0.0,
                                    "use_kozeny_carman": False})
    assert ev.ok and abs(ev.resposta) < 1.0e-9   # no damage, zero skin
    with pytest.raises(ValueError, match="unknown"):
        bb.evaluate(caso_minusculo, {"beta_x": 1.0})


def test_falha_vira_nan_em_vez_de_excecao(caso_minusculo, monkeypatch):
    from saltfines import model as mod

    def explode(self, *a, **k):
        raise RuntimeError("Newton failed (simulated)")

    monkeypatch.setattr(mod.Model, "advance_to_pvi", explode)
    ev = bb.evaluate(caso_minusculo)
    assert ev.status == "falhou" and math.isnan(ev.resposta)
    assert "simulated" in ev.erro
    with pytest.raises(RuntimeError):
        bb.evaluate(caso_minusculo, on_fail="raise")


def test_campanha_ponta_a_ponta_com_retomada(tmp_path, caso_minusculo):
    m = _escreve(tmp_path, "m.txt", "2\t1\t1\n1\t2\t-1\n")
    eventos = []
    r = bb.run_campaign(caso_minusculo, m, tmp_path / "res.csv",
                        on_event=lambda tipo, d: eventos.append(tipo))
    assert (r.concluidos, r.falhas, r.recuperados) == (2, 0, 0)
    assert eventos[0] == "inicio" and eventos[-1] == "fim"
    assert eventos.count("ensaio_fim") == 2
    assert (tmp_path / "res.caso.json").is_file()
    salvo = bb.CaseFile.load(tmp_path / "res.caso.json")   # complete
    assert set(salvo.parametros) == {f.name for f in fields(Params)}
    assert salvo.params() == caso_minusculo.params()
    with open(tmp_path / "res.csv", encoding="utf-8", newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter=";"))
    assert [l["StdOrder"] for l in linhas] == ["1", "2"]     # by StdOrder
    assert all(l["status"] == "ok" for l in linhas)
    baixo = float(linhas[0]["resposta"].replace(",", "."))
    alto = float(linhas[1]["resposta"].replace(",", "."))
    assert alto > baixo                       # more beta_a, more skin

    r2 = bb.run_campaign(caso_minusculo, m, tmp_path / "res.csv")
    assert (r2.recuperados, r2.concluidos) == (2, 2)
    assert r2.tempo_s < 1.0                   # nothing was simulated
    r3 = bb.run_campaign(caso_minusculo, m, tmp_path / "res.csv",
                         resume=False)
    assert (r3.recuperados, r3.concluidos) == (0, 2)


def test_overrides_da_campanha_valem_para_todos_os_ensaios(tmp_path,
                                                          caso_minusculo):
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n")
    bb.run_campaign(caso_minusculo, m, tmp_path / "r.csv",
                    overrides={"mesh_cells": 60})
    caso = json.loads((tmp_path / "r.caso.json").read_text(encoding="utf-8"))
    assert caso["parametros"]["dominio_e_numerica"]["mesh_cells"] == 60


def test_fail_fast_aborta_erro_sistemico_mas_registra_na_tabela(
        tmp_path, caso_minusculo, monkeypatch):
    from saltfines import model as mod

    def quebrado(self, *a, **k):
        raise RuntimeError("systemic")

    monkeypatch.setattr(mod.Model, "__init__", quebrado)
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n2\t2\t1\n3\t3\t-1\n4\t4\t1\n")
    with pytest.raises(RuntimeError, match="systemic"):
        bb.run_campaign(caso_minusculo, m, tmp_path / "res.csv", fail_fast=3)
    with open(tmp_path / "res.csv", encoding="utf-8", newline="") as fh:
        linhas = list(csv.DictReader(fh, delimiter=";"))
    assert sum(l["status"] == "falhou" for l in linhas) == 3
    assert linhas[3]["status"] == ""          # the fourth was not even attempted


@pytest.mark.slow
def test_campanha_em_processos_paralelos_da_o_mesmo_resultado(tmp_path,
                                                             caso_minusculo):
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n2\t2\t1\n")
    bb.run_campaign(caso_minusculo, m, tmp_path / "seq.csv")
    par = bb.run_campaign(caso_minusculo, m, tmp_path / "par.csv", workers=2)
    assert par.concluidos == 2 and par.falhas == 0

    def respostas(nome):
        with open(tmp_path / nome, encoding="utf-8", newline="") as fh:
            return [l["resposta"] for l in csv.DictReader(fh, delimiter=";")]

    assert respostas("seq.csv") == respostas("par.csv")


# ------------------------------------------------ robustness (review)
def test_fator_booleano_tem_niveis_false_e_true():
    c = bb.CaseFile(fatores={"A": bb.Factor("use_meniscus")})
    assert c.level_values("A") == (False, True)
    assert c.params(**c.values_for({"A": -1})).use_meniscus is False
    assert c.params(**c.values_for({"A": 1})).use_meniscus is True
    with pytest.raises(ValueError, match="switch"):
        c.values_for({"A": 0})
    c2 = bb.CaseFile.from_dict({"fatores": {"A": {"parametro": "use_stranding",
                                                  "baixo": "false",
                                                  "alto": "true"}}})
    assert c2.level_values("A") == (False, True)


def test_fator_com_base_zero_ou_niveis_iguais_e_recusado():
    with pytest.raises(ValueError, match="levels coincide"):
        bb.CaseFile(fatores={"A": bb.Factor("chi_gas_salt")})
    with pytest.raises(ValueError, match="levels coincide"):
        bb.CaseFile(fatores={"A": bb.Factor("beta_a", baixo=5.0, alto=5.0)})
    with pytest.raises(ValueError, match="greater than"):
        bb.CaseFile(fatores={"A": bb.Factor("beta_a", baixo=9.0, alto=5.0)})
    with pytest.raises(ValueError, match="coincides with a model parameter"):
        bb.CaseFile(fatores={"porosidade": bb.Factor("beta_a")})


def test_fator_inteiro_exige_niveis_inteiros():
    c = bb.CaseFile(fatores={"A": bb.Factor("mesh_cells", baixo=500,
                                            alto=1000)})
    assert c.values_for({"A": 0}) == {"mesh_cells": 750}
    assert isinstance(c.values_for({"A": 1})["mesh_cells"], int)
    with pytest.raises(ValueError, match="integer"):
        c.values_for({"A": 0.001})              # 750.25 cells does not exist


@pytest.mark.parametrize("valor", [None, "Ture", "0,3x", float("nan"), [1],
                                   {"a": 1}])
def test_valores_invalidos_dao_valueerror_com_o_nome(valor):
    with pytest.raises(ValueError, match="porosidade"):
        bb.CaseFile.from_dict({"parametros": {"porosidade": valor}})


def test_virgula_decimal_e_grafias_de_booleano_sao_aceitas():
    c = bb.CaseFile.from_dict({"parametros": {"porosidade": "0,25",
                                              "use_meniscus": "nao"}})
    assert c.params().porosidade == 0.25
    assert c.params().use_meniscus is False
    with pytest.raises(ValueError, match="true or false"):
        bb.CaseFile.from_dict({"parametros": {"use_meniscus": 0.5}})
    with pytest.raises(ValueError, match="true or false"):
        bb.CaseFile.from_dict({"parametros": {"use_meniscus": "Ture"}})


def test_amostragem_omitida_cabe_no_horizonte():
    """Without `amostragem_pvi`, a short horizon remains valid."""
    assert bb.CaseFile().amostragem_pvi == 0.25
    assert bb.CaseFile(pvi=0.1).amostragem_pvi == 0.1
    assert bb.CaseFile.from_dict({"pvi": 0.2}).amostragem_pvi == 0.2
    assert bb.CaseFile.from_dict({"pvi": 0.35,
                                  "amostragem_pvi": 0.02}).amostragem_pvi == 0.02
    with pytest.raises(ValueError, match="amostragem_pvi"):
        bb.CaseFile(pvi=0.1, amostragem_pvi=0.25)


def test_retomada_recusa_caso_gravado_parcial(tmp_path):
    """A case saved with partial parameters depended on the default case.

    It is what a campaign saved before 16/10/2026 from a partial JSON. The
    refusal happens before anything is simulated.
    """
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n2\t2\t1\n")
    caso = bb.CaseFile(parametros=MINUSCULO, pvi=PVI_MIN,
                       fatores={"A": bb.Factor("beta_a")})
    ens = bb.read_matrix(m, caso)
    bb.write_results(tmp_path / "r.csv", ens, {1: _avaliacao(10.5)}, "br")
    caso.save(tmp_path / "r.caso.json")
    with pytest.raises(ValueError, match="does not contain all the parameters"):
        bb.run_campaign(caso, m, tmp_path / "r.csv")


def test_numero_de_amostras_chega_ao_pvi():
    assert bb.sample_count(10.0, 0.25) == 40       # the default case
    assert bb.sample_count(0.35, 0.02) == 18       # the legacy case, unchanged
    assert bb.sample_count(0.25, 0.1) == 3
    assert bb.sample_count(0.05, 0.02) == 3
    assert bb.sample_count(0.2, 0.2) == 1
    assert bb.sample_count(0.21, 0.02) == 11


def test_avaliacao_falha_serializa_como_json_valido():
    ev = _avaliacao(float("nan"), "falhou")
    texto = json.dumps(ev.to_dict(), allow_nan=False)
    volta = bb.Evaluation.from_dict(json.loads(texto))
    assert volta.status == "falhou" and math.isnan(volta.resposta)


def test_matriz_em_utf16_e_cp1252(tmp_path):
    p = tmp_path / "m16.txt"
    p.write_bytes("1\t1\t-1\t1\r\n2\t2\t1\t-1\r\n".encode("utf-16"))
    assert len(bb.read_matrix(p, CASO2)) == 2
    q = tmp_path / "mcp.csv"
    q.write_bytes("Std;Run;A;B\n1;1;-1;1\n".encode("cp1252"))
    assert len(bb.read_matrix(q, CASO2)) == 1


def test_params_from_json_le_um_caso_da_caixa_preta(tmp_path):
    arquivo = bb.CaseFile.template(mesh_cells=333).save(tmp_path / "c.json")
    assert Params.from_json(arquivo).mesh_cells == 333
    assert Params.from_json(arquivo, mesh_cells=44).mesh_cells == 44


def test_nivel_alterado_na_matriz_refaz_o_ensaio(tmp_path):
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\t-1\n2\t2\t1\t-1\n")
    ens = bb.read_matrix(m, CASO2)
    res = {1: _avaliacao(10.5), 2: _avaliacao(20.5)}
    p = bb.write_results(tmp_path / "r.csv", ens, res, "br")
    m2 = _escreve(tmp_path, "m2.txt", "1\t1\t-1\t-1\n2\t2\t1\t1\n")
    rec = bb._recover(bb.read_results(p), bb.read_matrix(m2, CASO2), "skin_k")
    assert set(rec) == {1}                    # run 2 changed level: redo


def test_out_que_nao_e_tabela_nao_e_sobrescrito(tmp_path, caso_minusculo):
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n")
    alheio = _escreve(tmp_path, "dados.csv", "a;b\n1;2\n")
    with pytest.raises(ValueError, match="is not a saltfines table"):
        bb.run_campaign(caso_minusculo, m, alheio)
    assert alheio.read_text(encoding="utf-8") == "a;b\n1;2\n"


def test_tranca_impede_duas_sessoes(tmp_path, caso_minusculo):
    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n")
    (tmp_path / "r.csv.lock").write_text("123\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="another session"):
        bb.run_campaign(caso_minusculo, m, tmp_path / "r.csv")


def test_retomada_recusa_tabela_de_outro_caso_ou_matriz(tmp_path,
                                                       caso_minusculo):
    from dataclasses import replace

    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n2\t2\t1\n")
    bb.run_campaign(caso_minusculo, m, tmp_path / "r.csv")
    assert not (tmp_path / "r.csv.lock").exists()        # lock released
    outro = replace(caso_minusculo, pvi=PVI_MIN / 2,
                    amostragem_pvi=PVI_MIN / 4)
    with pytest.raises(ValueError, match="another case"):
        bb.run_campaign(outro, m, tmp_path / "r.csv")
    with pytest.raises(ValueError, match="another case"):
        bb.run_campaign(caso_minusculo, m, tmp_path / "r.csv",
                        overrides={"mesh_cells": 60})
    m2 = _escreve(tmp_path, "m2.txt", "1\t1\t-1\n")      # StdOrder 2 is gone
    with pytest.raises(ValueError, match="matrix changed"):
        bb.run_campaign(caso_minusculo, m2, tmp_path / "r.csv")
    (tmp_path / "r.caso.json").unlink()
    with pytest.raises(ValueError, match="caso.json"):
        bb.run_campaign(caso_minusculo, m, tmp_path / "r.csv")


def test_cli_campaign_check_nao_simula(tmp_path, capsys):
    from saltfines import cli

    m = _escreve(tmp_path, "m.txt", "1\t1\t-1\n2\t2\t1\n")
    caso = bb.CaseFile(fatores={"A": bb.Factor("beta_a")}).save(
        tmp_path / "c.json")
    cli.main(["campaign", str(caso), str(m), "--out", str(tmp_path / "r.csv"),
              "--check"])
    saida = capsys.readouterr().out
    assert "2 runs" in saida and "beta_a=500" in saida
    assert not (tmp_path / "r.csv").exists()


def test_cli_erro_de_uso_sai_como_uma_linha(tmp_path, capsys):
    from saltfines import cli

    with pytest.raises(SystemExit) as info:
        cli.main(["evaluate", str(tmp_path / "nao_existe.json")])
    assert "error:" in str(info.value) and "not found" in str(info.value)
    with pytest.raises(SystemExit, match="true or false"):
        cli.main(["evaluate", "x.json", "--set", "use_meniscus=Ture"])


def test_pacote_importa_sem_firedrake():
    """The black box, Params, the catalogue, the scenarios and the chemical
    audit do not depend on Firedrake; the names that do are loaded on demand
    and fail only when used."""
    import subprocess
    import sys

    codigo = (
        "import sys\n"
        "class Bloqueio:\n"
        "    def find_spec(self, nome, *a, **k):\n"
        "        if nome == 'firedrake' or nome.startswith('firedrake.'):\n"
        "            raise ModuleNotFoundError('firedrake blocked')\n"
        "sys.meta_path.insert(0, Bloqueio())\n"
        "import saltfines\n"
        "from saltfines import CaseFile, Params, physics, cases, cli\n"
        "from saltfines.chemistry import unit_audit\n"
        "c = CaseFile.template(); print(len(c.fatores), Params().mesh_cells)\n"
        "print(len(physics.MECHANISMS), len(cases.names()))\n"
        "try:\n"
        "    saltfines.Model\n"
        "except ModuleNotFoundError:\n"
        "    print('lazy ok')\n"
    )
    out = subprocess.run([sys.executable, "-c", codigo], capture_output=True,
                         text=True, timeout=180)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "16 1000" in out.stdout and "lazy ok" in out.stdout
