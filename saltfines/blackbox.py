"""Caixa preta para analise de sensibilidade.

Visto de fora, o modelo e uma funcao: recebe um conjunto de parametros e
devolve UM numero, por padrao o skin de dano de formacao. Este modulo
implementa exatamente essa visao, em tres pecas:

    CaseFile      um caso descrito num arquivo JSON: os parametros, o horizonte
                  em volumes porosos injetados, qual observavel e a resposta e,
                  para campanhas, os fatores (letra -> parametro -> niveis)
    evaluate      roda um caso e devolve a resposta e os demais observaveis
    run_campaign  roda todos os ensaios de uma matriz de planejamento e grava
                  uma tabela CSV, uma linha por ensaio, retomavel

A matriz de ensaios e a que o Design-Expert exporta e que o grupo ja usa: uma
linha por ensaio, sem cabecalho, colunas StdOrder, RunOrder e uma por fator,
com os niveis codificados -1/+1. O bloco `fatores` do caso converte os niveis
em valores fisicos. Uma matriz com cabecalho e nomes de parametros nas colunas
(valores fisicos diretos) tambem e aceita.

Nada aqui imprime. O progresso sai por um callback e a formatacao fica em
`cli.py`, como no resto do pacote. Este modulo nao importa o Firedrake: ler,
validar e converter casos e matrizes funciona em qualquer maquina, e so
`evaluate` (que importa `model` sob demanda) precisa dele.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import statistics
import time
from dataclasses import asdict, dataclass, field, fields, replace
from pathlib import Path
from typing import (Any, Callable, Dict, Iterable, List, Mapping, Optional,
                    Sequence, Tuple)

from .parameters import AMOSTRAGEM_PADRAO, PVI_PADRAO, Params

VERSAO_DO_CASO = 1

# Observaveis que podem ser a resposta de uma campanha: os que
# `Model.observables()` devolve e que nao sao erros de balanco. `campaign.py`
# importa daqui, para que a lista exista sem o Firedrake.
RESPONSES: Tuple[str, ...] = ("k_glob", "J", "skin_k", "skin_ap", "RD",
                              "RD_ap", "RP", "FD", "IP_ratio")

# Erros de balanco, gravados em toda tabela para que um caso mal resolvido
# nao passe despercebido.
BALANCES: Tuple[str, ...] = ("salt_err", "fines_err", "water_err")

# Os parametros de `Params`, agrupados para que o JSON seja legivel por quem
# nao conhece o codigo. A cobertura e testada: todo campo de `Params` esta em
# exatamente um grupo.
GROUPS: Mapping[str, Tuple[str, ...]] = {
    "dominio_e_numerica": ("domain_length", "mesh_cells", "dt_init", "dt_min",
                           "dt_max"),
    "petrofisica_e_fluidos": ("porosidade", "visc_gas", "visc_water",
                              "u_darcy"),
    "equilibrio": ("c_g", "c_w", "c_s", "omega_0"),
    "brooks_corey": ("s_gr", "s_wr", "n_g", "n_w", "krg_max", "krw_max"),
    "cinetica_do_sal": ("tau_salt", "lambda_salt", "tau_strand", "sl_film",
                        "chi_gas_salt", "use_stranding"),
    "finos": ("sigma_ai", "b_mrf", "tau_men", "use_meniscus", "lambda_fines",
              "b_lambda", "chi_gas_fines"),
    "dissolucao_mineral": ("c_e", "gamma_diss", "alpha_diss", "eps_diss",
                           "phi_max_ratio", "phi_min_ratio"),
    "dano": ("beta_a", "beta_f", "n_kc", "use_kozeny_carman",
             "gas_damage_split"),
    "geometria_do_skin": ("r_w", "r_skin", "r_e"),
    "injecao": ("c_inlet", "use_pressure_control", "pressure_ceiling"),
    "salvaguardas_numericas": ("s_min", "q_floor", "tiny"),
}

_TIPOS: Dict[str, Any] = {f.name: f.type for f in fields(Params)}
_CAMPOS: Tuple[str, ...] = tuple(_TIPOS)

# Campos acrescentados a `Params` depois que ja havia campanhas gravadas, com
# o valor que reproduz o comportamento anterior. O `.caso.json` de uma tabela
# antiga nao os traz; ao retomar, ele e completado com estes valores antes da
# comparacao, e so a falta de OUTROS campos indica um caso gravado parcial.
CAMPOS_POSTERIORES: Mapping[str, Any] = {
    "use_pressure_control": False,                       # 04/11/2026
    "pressure_ceiling": Params().pressure_ceiling,       # 04/11/2026
}

_VERDADEIRO = ("1", "true", "sim", "yes", "verdadeiro", "on")
_FALSO = ("0", "false", "nao", "não", "no", "falso", "off")


def is_bool_parameter(nome: str) -> bool:
    tipo = _TIPOS[nome]
    return tipo is bool or tipo == "bool"


def is_int_parameter(nome: str) -> bool:
    tipo = _TIPOS[nome]
    return tipo is int or tipo == "int"


# ---------------------------------------------------------------------------
# Fatores e o caso
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Factor:
    """Um fator de campanha: a que parametro corresponde e os seus niveis.

    `baixo` e `alto` sao os valores fisicos dos niveis codificados -1 e +1.
    Quando um deles e None, o nivel sai da regra multiplicativa do caso
    (`variacao`): baixo = base (1 - variacao), alto = base (1 + variacao).
    Para um interruptor (parametro booleano) os niveis sao false e true.
    """

    parametro: str
    baixo: Optional[Any] = None
    alto: Optional[Any] = None
    descricao: str = ""


# Fatores tipicos de uma campanha. Os niveis explicitos aparecem onde a regra
# multiplicativa daria um valor sem sentido fisico (uma fracao acima de um).
DEFAULT_FACTORS: Tuple[Tuple[str, Factor], ...] = (
    ("A", Factor("porosidade", descricao="porosidade inicial phi0")),
    ("B", Factor("visc_gas", descricao="viscosidade do CO2")),
    ("C", Factor("visc_water", descricao="viscosidade da salmoura")),
    ("D", Factor("omega_0", descricao="salinidade inicial do aquifero")),
    ("E", Factor("tau_salt",
                 descricao="tempo de relaxacao da cristalizacao do sal")),
    ("F", Factor("lambda_salt",
                 descricao="coeficiente de filtracao dos cristais")),
    ("G", Factor("sigma_ai",
                 descricao="inventario inicial de finos aderidos")),
    ("H", Factor("lambda_fines",
                 descricao="coeficiente de filtracao dos finos")),
    ("I", Factor("b_lambda",
                 descricao="amplificacao da filtracao pelo solido retido")),
    ("J", Factor("chi_gas_fines", baixo=0.5, alto=1.0,
                 descricao="fracao dos finos que viaja no gas (0 a 1)")),
    ("K", Factor("c_e",
                 descricao="solubilidade do mineral em salmoura acidificada")),
    ("L", Factor("gamma_diss",
                 descricao="soluto por volume de rocha dissolvida")),
    ("M", Factor("alpha_diss",
                 descricao="finos liberados por volume de rocha dissolvida")),
    ("N", Factor("eps_diss",
                 descricao="tempo caracteristico da dissolucao mineral")),
    ("O", Factor("beta_a", descricao="coeficiente de dano do sal retido")),
    ("P", Factor("beta_f", descricao="coeficiente de dano dos finos retidos")),
)

_LEIA_ME = (
    "Caso do modelo saltfines para analise de sensibilidade.",
    "Edite os valores em 'parametros' (os grupos sao apenas organizacao) e, "
    "para uma campanha, os niveis em 'fatores'.",
    "'resposta' e o observavel devolvido: skin_k (skin pela permeabilidade "
    "absoluta, o padrao), skin_ap (skin aparente), RD, RD_ap, RP, FD, k_glob, "
    "IP_ratio ou J.",
    "'pvi' e o horizonte em volumes porosos injetados. No caso padrao "
    "(10 PVI, 1000 celulas) sao 15 000 passos de tempo, cerca de 22 min por "
    "caso; com 400 celulas, cerca de 18 min. O caso legado "
    "(exemplos/caso_legado.json, 0,35 PVI) leva cerca de 2,5 min.",
    "Em 'fatores', 'baixo' e 'alto' sao os valores fisicos dos niveis -1 e "
    "+1; null usa a regra base*(1 -/+ variacao). Um interruptor (use_*) tem "
    "niveis false e true.",
    "Rode: saltfines evaluate caso.json  |  "
    "saltfines campaign caso.json matriz.txt --out resultados.csv",
)


def _coerce(nome: str, valor: Any) -> Any:
    """Converte para o tipo declarado em `Params`, com mensagem util.

    Aceita numeros, strings numericas (inclusive com virgula decimal) e, para
    os interruptores, true/false em varias grafias. Recusa nulos, valores nao
    finitos e qualquer coisa ambigua: num caso que vai rodar por horas, a
    duvida tem de aparecer antes de comecar.
    """
    if valor is None:
        raise ValueError(f"{nome}: valor nulo; remova a chave para usar o "
                         "padrao ou de um valor")
    if isinstance(valor, str):
        valor = valor.strip()
    if is_bool_parameter(nome):
        if isinstance(valor, bool):
            return valor
        if isinstance(valor, str):
            if valor.lower() in _VERDADEIRO:
                return True
            if valor.lower() in _FALSO:
                return False
        elif isinstance(valor, (int, float)) and valor in (0, 1):
            return bool(valor)
        raise ValueError(f"{nome}: esperado true ou false, recebeu {valor!r}")
    if isinstance(valor, bool):
        raise ValueError(f"{nome}: esperado numero, recebeu {valor!r}")
    if isinstance(valor, str):
        try:
            numero = float(valor.replace(",", "."))
        except ValueError:
            raise ValueError(f"{nome}: esperado numero, recebeu {valor!r}") \
                from None
    elif isinstance(valor, (int, float)):
        numero = float(valor)
    else:
        raise ValueError(f"{nome}: esperado numero, recebeu {valor!r}")
    if not math.isfinite(numero):
        raise ValueError(f"{nome}: valor nao finito {valor!r}")
    if is_int_parameter(nome):
        if not numero.is_integer():
            raise ValueError(f"{nome}: esperado inteiro, recebeu {valor!r}")
        return int(numero)
    return numero


def _check_names(nomes: Iterable[str], contexto: str) -> None:
    ruins = sorted(set(nomes) - set(_CAMPOS))
    if ruins:
        raise ValueError(
            f"{contexto}: parametro(s) desconhecido(s) {ruins}\n"
            f"disponiveis: {', '.join(_CAMPOS)}")


def flatten_parameters(bloco: Mapping[str, Any]) -> Dict[str, Any]:
    """Achata o bloco `parametros` do JSON: grupos sao apenas organizacao.

    Aceita tanto `{"grupo": {"nome": valor}}` quanto `{"nome": valor}`, e a
    mistura dos dois. Um nome repetido em dois grupos e erro, porque nao
    haveria como saber qual valor vale. Chaves iniciadas por `_` sao
    comentarios e sao ignoradas.
    """
    if not isinstance(bloco, Mapping):
        raise ValueError("'parametros' deve ser um objeto JSON {nome: valor}")
    saida: Dict[str, Any] = {}
    origem: Dict[str, str] = {}
    for chave, valor in bloco.items():
        if chave.startswith("_"):
            continue
        if isinstance(valor, Mapping):
            itens, grupo = valor.items(), chave
        else:
            itens, grupo = ((chave, valor),), "(raiz)"
        for nome, v in itens:
            if nome.startswith("_"):
                continue
            if isinstance(v, (Mapping, list)):
                raise ValueError(f"parametro {nome!r} (em {grupo!r}): esperado "
                                 "um valor, nao um grupo ou uma lista")
            if nome in saida:
                raise ValueError(f"parametro {nome!r} repetido: aparece em "
                                 f"{origem[nome]!r} e em {grupo!r}")
            saida[nome] = v
            origem[nome] = grupo
    _check_names(saida, "parametros")
    return {n: _coerce(n, v) for n, v in saida.items()}


def group_parameters(flat: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    """O inverso de `flatten_parameters`, na ordem dos grupos."""
    saida: Dict[str, Dict[str, Any]] = {}
    for grupo, nomes in GROUPS.items():
        presentes = {n: flat[n] for n in nomes if n in flat}
        if presentes:
            saida[grupo] = presentes
    return saida


@dataclass(frozen=True)
class CaseFile:
    """Um caso: o que o JSON descreve, ja validado.

    parametros      sobreposicoes ao caso base de `Params` (achatadas)
    pvi             horizonte, em volumes porosos injetados
    amostragem_pvi  intervalo entre amostras da resposta; e a mesma cadencia
                    com que `saltfines run` marcha, de modo que os dois
                    produzem exatamente os mesmos numeros. Omitido (None),
                    vale min(AMOSTRAGEM_PADRAO, pvi), para que um horizonte
                    curto continue valido sem que se diga a amostragem
    resposta        observavel devolvido como "o" resultado
    fatores         letra -> Factor, para campanhas
    variacao        meia-amplitude relativa da regra multiplicativa de niveis
    """

    parametros: Dict[str, Any] = field(default_factory=dict)
    pvi: float = PVI_PADRAO
    amostragem_pvi: Optional[float] = None
    resposta: str = "skin_k"
    fatores: Dict[str, Factor] = field(default_factory=dict)
    variacao: float = 0.5
    descricao: str = ""
    origem: Optional[str] = None

    def __post_init__(self):
        if self.resposta not in RESPONSES:
            raise ValueError(f"resposta desconhecida: {self.resposta!r}; "
                             f"use uma de {RESPONSES}")
        if not (isinstance(self.pvi, (int, float)) and math.isfinite(self.pvi)
                and self.pvi > 0.0):
            raise ValueError("pvi deve ser um numero positivo")
        if self.amostragem_pvi is None:
            object.__setattr__(self, "amostragem_pvi",
                               min(AMOSTRAGEM_PADRAO, float(self.pvi)))
        if not (math.isfinite(self.amostragem_pvi)
                and 0.0 < self.amostragem_pvi <= self.pvi):
            raise ValueError("amostragem_pvi deve estar em (0, pvi]")
        if not 0.0 < self.variacao < 1.0:
            raise ValueError("variacao deve estar em (0, 1)")
        _check_names(self.parametros, "parametros")
        _check_names((f.parametro for f in self.fatores.values()), "fatores")
        for letra in self.fatores:
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", letra):
                raise ValueError(f"nome de fator invalido: {letra!r}")
            if letra in _CAMPOS:
                raise ValueError(
                    f"nome de fator {letra!r} coincide com um parametro do "
                    "modelo; use uma letra ou outro rotulo")
        vistos: Dict[str, str] = {}
        for letra, f in self.fatores.items():
            if f.parametro in vistos:
                raise ValueError(
                    f"fatores {vistos[f.parametro]!r} e {letra!r} apontam para "
                    f"o mesmo parametro {f.parametro!r}")
            vistos[f.parametro] = letra
        self.params()          # o caso base do arquivo tem de ser valido
        # Os niveis de cada fator tem de ser dois valores distintos e em
        # ordem. Um fator sem efeito (base zero com a regra multiplicativa,
        # ou baixo == alto) so apareceria como "nao significativo" na ANOVA,
        # depois de horas de simulacao.
        for letra, f in self.fatores.items():
            baixo, alto = self.level_values(letra)
            if baixo == alto:
                raise ValueError(
                    f"fator {letra!r} ({f.parametro}): os niveis coincidem "
                    f"({baixo!r}); com base zero e preciso dar 'baixo' e "
                    "'alto' explicitos")
            if not is_bool_parameter(f.parametro) and baixo > alto:
                raise ValueError(
                    f"fator {letra!r} ({f.parametro}): 'baixo' ({baixo}) e "
                    f"maior que 'alto' ({alto}); o nivel -1 e o menor valor")

    # ----------------------------------------------------------- Params
    def params(self, **overrides: Any) -> Params:
        """`Params` do caso; `overrides` tem a ultima palavra."""
        _check_names(overrides, "overrides")
        valores = dict(self.parametros)
        valores.update({n: _coerce(n, v) for n, v in overrides.items()})
        return Params(**valores)

    def level_values(self, letra: str) -> Tuple[Any, Any]:
        """Valores fisicos dos niveis -1 e +1 de um fator.

        Interruptores (parametros booleanos) tem niveis false e true por
        padrao; os demais seguem a regra multiplicativa quando o nivel nao e
        dado.
        """
        f = self.fatores[letra]
        if is_bool_parameter(f.parametro):
            baixo = False if f.baixo is None else _coerce(f.parametro, f.baixo)
            alto = True if f.alto is None else _coerce(f.parametro, f.alto)
            return baixo, alto
        base = float(getattr(self.params(), f.parametro))
        baixo = (base * (1.0 - self.variacao) if f.baixo is None
                 else _coerce(f.parametro, f.baixo))
        alto = (base * (1.0 + self.variacao) if f.alto is None
                else _coerce(f.parametro, f.alto))
        return float(baixo), float(alto)

    def values_for(self, coded: Mapping[str, float]) -> Dict[str, Any]:
        """Converte niveis codificados (letra -> nivel) em parametro -> valor.

        O nivel e linear entre `baixo` (-1) e `alto` (+1), o que cobre pontos
        centrais (0) e axiais de um planejamento composto. Um interruptor so
        aceita -1 e +1.
        """
        saida: Dict[str, Any] = {}
        for letra, nivel in coded.items():
            if letra not in self.fatores:
                raise ValueError(
                    f"fator {letra!r} nao esta em 'fatores'; declarados: "
                    f"{', '.join(self.fatores) or '(nenhum)'}")
            nome = self.fatores[letra].parametro
            baixo, alto = self.level_values(letra)
            nivel = float(nivel)
            if is_bool_parameter(nome):
                if nivel not in (-1.0, 1.0):
                    raise ValueError(
                        f"fator {letra!r} ({nome}) e um interruptor: so os "
                        f"niveis -1 e +1 fazem sentido, recebeu {nivel:g}")
                saida[nome] = alto if nivel > 0 else baixo
                continue
            centro, meio = 0.5 * (alto + baixo), 0.5 * (alto - baixo)
            valor = centro + nivel * meio
            # Um parametro inteiro (mesh_cells) tem de continuar inteiro; um
            # nivel que cai fora dos inteiros e erro, apontado antes de rodar.
            saida[nome] = _coerce(nome, valor) if is_int_parameter(nome) \
                else valor
        return saida

    # ------------------------------------------------------------- JSON
    def to_dict(self) -> Dict[str, Any]:
        return {
            "_leia_me": list(_LEIA_ME),
            "versao": VERSAO_DO_CASO,
            "descricao": self.descricao,
            "resposta": self.resposta,
            "pvi": self.pvi,
            "amostragem_pvi": self.amostragem_pvi,
            "parametros": group_parameters(self.parametros),
            "variacao": self.variacao,
            "fatores": {
                letra: {"parametro": f.parametro, "baixo": f.baixo,
                        "alto": f.alto, "descricao": f.descricao}
                for letra, f in self.fatores.items()},
        }

    def fingerprint(self) -> str:
        """Identidade do caso resolvido: o que muda o resultado.

        Ignora descricao, leia-me e origem. Serve para recusar a retomada de
        uma tabela gerada por outro caso.
        """
        d = self.to_dict()
        d.pop("_leia_me", None)
        d.pop("descricao", None)
        texto = json.dumps(d, sort_keys=True, ensure_ascii=False)
        return hashlib.sha256(texto.encode("utf-8")).hexdigest()[:16]

    def save(self, path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict(), indent=2,
                                   ensure_ascii=False) + "\n",
                        encoding="utf-8")
        return path

    @classmethod
    def from_dict(cls, dados: Mapping[str, Any],
                  origem: Optional[str] = None) -> "CaseFile":
        if not isinstance(dados, Mapping):
            raise ValueError("o caso deve ser um objeto JSON")
        conhecidas = {"_leia_me", "versao", "descricao", "resposta", "pvi",
                      "amostragem_pvi", "parametros", "variacao", "fatores"}
        estranhas = sorted(k for k in dados
                           if k not in conhecidas and not k.startswith("_"))
        if estranhas:
            raise ValueError(
                f"chave(s) desconhecida(s) no caso: {estranhas}; conhecidas: "
                f"{sorted(conhecidas - {'_leia_me'})}")
        versao = dados.get("versao", VERSAO_DO_CASO)
        if versao != VERSAO_DO_CASO:
            raise ValueError(f"versao de caso {versao!r} nao suportada "
                             f"(esta versao le {VERSAO_DO_CASO})")
        bruto_fatores = dados.get("fatores") or {}
        if not isinstance(bruto_fatores, Mapping):
            raise ValueError("'fatores' deve ser um objeto JSON "
                             "{letra: {parametro, baixo, alto}}")
        fatores: Dict[str, Factor] = {}
        for letra, bruto in bruto_fatores.items():
            if isinstance(bruto, str):              # atalho: "A": "porosidade"
                fatores[letra] = Factor(bruto)
                continue
            if not isinstance(bruto, Mapping):
                raise ValueError(f"fator {letra!r}: esperado um objeto com "
                                 "'parametro', 'baixo' e 'alto'")
            extras = set(bruto) - {"parametro", "baixo", "alto", "descricao"}
            if extras:
                raise ValueError(f"fator {letra!r}: chave(s) desconhecida(s) "
                                 f"{sorted(extras)}")
            if "parametro" not in bruto:
                raise ValueError(f"fator {letra!r}: falta 'parametro'")
            fatores[letra] = Factor(
                parametro=str(bruto["parametro"]),
                baixo=bruto.get("baixo"),
                alto=bruto.get("alto"),
                descricao=str(bruto.get("descricao", "")))

        def numero(chave: str, padrao: float) -> float:
            v = dados.get(chave, padrao)
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ValueError(f"{chave!r} deve ser um numero, recebeu {v!r}")
            return float(v)

        return cls(
            parametros=flatten_parameters(dados.get("parametros") or {}),
            pvi=numero("pvi", PVI_PADRAO),
            amostragem_pvi=(None if dados.get("amostragem_pvi") is None
                            else numero("amostragem_pvi", 0.0)),
            resposta=str(dados.get("resposta", "skin_k")),
            fatores=fatores,
            variacao=numero("variacao", 0.5),
            descricao=str(dados.get("descricao", "")),
            origem=origem,
        )

    @classmethod
    def load(cls, path) -> "CaseFile":
        path = Path(path)
        if not path.is_file():
            raise FileNotFoundError(f"caso nao encontrado: {path}")
        try:
            dados = json.loads(_read_text(path))
        except json.JSONDecodeError as exc:
            raise ValueError(f"{path}: JSON invalido ({exc})") from None
        if not isinstance(dados, Mapping):
            raise ValueError(f"{path}: o caso deve ser um objeto JSON")
        try:
            return cls.from_dict(dados, origem=str(path))
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from None

    @classmethod
    def template(cls, **overrides: Any) -> "CaseFile":
        """O caso base, completo, com os fatores tipicos e niveis explicitos.

        Todos os parametros aparecem, para que o arquivo seja autossuficiente
        e reproduzivel; os niveis dos fatores sao escritos como numeros, e nao
        como regra, para que quem edita veja o que vai ser simulado.
        """
        p = Params(**overrides)
        base = cls(parametros=p.to_dict(), fatores=dict(DEFAULT_FACTORS),
                   descricao="Caso padrao do saltfines, termodinamicamente "
                             "consistente (PHREEQC 3.8.6, pitzer.dat, 50 C, "
                             "150 atm, NaCl 2,5568 mol/kgw). O caso anterior "
                             "esta em exemplos/caso_legado.json.")
        explicitos = {}
        for letra, f in base.fatores.items():
            baixo, alto = base.level_values(letra)
            explicitos[letra] = replace(f, baixo=baixo, alto=alto)
        return replace(base, fatores=explicitos)


def coerce_case(caso: Any) -> CaseFile:
    """Aceita um `CaseFile`, um caminho ou um dicionario."""
    if isinstance(caso, CaseFile):
        return caso
    if isinstance(caso, (str, os.PathLike)):
        return CaseFile.load(caso)
    if isinstance(caso, Mapping):
        return CaseFile.from_dict(caso)
    raise TypeError(f"caso deve ser CaseFile, caminho ou dict; recebeu "
                    f"{type(caso).__name__}")


def _read_text(path) -> str:
    """Le um arquivo de texto aceitando as codificacoes que o Excel produz.

    UTF-8 (com ou sem BOM) e o normal; "Texto Unicode" do Excel e UTF-16;
    um CSV salvo pelo Excel em portugues e cp1252.
    """
    dados = Path(path).read_bytes()
    for codificacao in ("utf-8-sig", "utf-16", "cp1252"):
        try:
            return dados.decode(codificacao)
        except UnicodeDecodeError:
            continue
    raise ValueError(f"{path}: codificacao de texto nao reconhecida")


# ---------------------------------------------------------------------------
# Um caso
# ---------------------------------------------------------------------------
def _sem_nan(valor: Any) -> Any:
    """NaN -> None, recursivamente, para que o JSON seja valido."""
    if isinstance(valor, float) and math.isnan(valor):
        return None
    if isinstance(valor, dict):
        return {k: _sem_nan(v) for k, v in valor.items()}
    if isinstance(valor, (list, tuple)):
        return [_sem_nan(v) for v in valor]
    return valor


@dataclass(frozen=True)
class Evaluation:
    """O que um caso produziu. Dados, nunca texto.

    Num caso que falhou, `resposta` e NaN, `observaveis` fica vazio e
    `historico` guarda as amostras que chegaram a ser calculadas.
    """

    resposta: float
    resposta_nome: str
    observaveis: Dict[str, float]
    parametros: Dict[str, Any]
    pvi_final: float
    passos: int
    cortes: int
    tempo_s: float
    status: str                        # "ok" ou "falhou"
    erro: str = ""
    historico: Tuple[Tuple[float, float], ...] = ()   # (pvi, resposta)

    @property
    def ok(self) -> bool:
        return self.status == "ok"

    def to_dict(self) -> Dict[str, Any]:
        """Dicionario serializavel como JSON valido (NaN vira null)."""
        d = asdict(self)
        d["historico"] = [list(par) for par in self.historico]
        return _sem_nan(d)

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "Evaluation":
        d = dict(d)
        d["resposta"] = float("nan") if d["resposta"] is None else d["resposta"]
        d["historico"] = tuple((float(a), float(b)) for a, b in d["historico"])
        return cls(**d)


def sample_count(pvi: float, amostragem_pvi: float) -> int:
    """Numero de amostras para chegar a `pvi` com passos de `amostragem_pvi`.

    Arredondar para cima garante que a ultima amostra e o proprio `pvi`
    (a marcha satura o ultimo alvo em `pvi`), qualquer que seja a razao entre
    os dois; a tolerancia evita que 0.35/0.02 vire 18 numa maquina e 19 em
    outra por causa de arredondamento.
    """
    return max(1, math.ceil(pvi / amostragem_pvi - 1.0e-9))


def evaluate(caso: Any, overrides: Optional[Mapping[str, Any]] = None,
             on_sample: Optional[Callable[[float, float, int], None]] = None,
             on_fail: str = "nan") -> Evaluation:
    """Roda um caso e devolve a resposta.

    `overrides` sobrepoe os parametros do caso (por exemplo `mesh_cells`).
    `on_sample(pvi, resposta, passos)` e chamado a cada amostra.
    `on_fail="nan"` converte qualquer excecao numa `Evaluation` com status
    "falhou" e resposta NaN, o comportamento certo numa campanha;
    `on_fail="raise"` propaga, o certo ao depurar um caso.
    """
    c = coerce_case(caso)
    p = c.params(**(overrides or {}))
    t0 = time.perf_counter()
    historico: List[Tuple[float, float]] = []
    obs: Dict[str, float] = {}
    passos = cortes = 0
    try:
        from .model import Model

        m = Model(p)
        # Amostragem por indice, e nao por acumulacao de floats: e a mesma
        # cadencia de `cli.run_case`, de modo que os resultados coincidem.
        n_amostras = sample_count(c.pvi, c.amostragem_pvi)
        for i in range(1, n_amostras + 1):
            m.advance_to_pvi(min(i * c.amostragem_pvi, c.pvi))
            obs = {k: float(v) for k, v in m.observables().items()}
            historico.append((obs["pvi"], obs[c.resposta]))
            if on_sample is not None:
                on_sample(obs["pvi"], obs[c.resposta], m.n_steps)
        passos, cortes = m.n_steps, m.n_cuts
        status, erro = "ok", ""
        valor = obs[c.resposta]
    except Exception as exc:                                  # noqa: BLE001
        if on_fail == "raise":
            raise
        status, valor, obs = "falhou", float("nan"), {}
        erro = f"{type(exc).__name__}: {exc}"[:400].replace("\n", " ")
    pvi_final = historico[-1][0] if historico else 0.0
    return Evaluation(
        resposta=float(valor), resposta_nome=c.resposta, observaveis=obs,
        parametros=p.to_dict(), pvi_final=pvi_final, passos=passos,
        cortes=cortes, tempo_s=time.perf_counter() - t0, status=status,
        erro=erro, historico=tuple(historico))


# ---------------------------------------------------------------------------
# A matriz de ensaios
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Trial:
    """Um ensaio da matriz.

    `levels` e letra -> nivel codificado (matriz codificada) ou
    parametro -> valor fisico (matriz de valores); `coded` diz qual.
    """

    std_order: int
    run_order: int
    levels: Dict[str, float]
    coded: bool = True


_ORDEM = {"stdorder": "std", "std": "std", "std_order": "std",
          "runorder": "run", "run": "run", "run_order": "run"}


def _split_lines(texto: str) -> List[List[str]]:
    """Divide o texto em campos, descobrindo o separador.

    Ordem de preferencia: tabulacao, ponto e virgula, virgula, espacos. A
    virgula so e separador se nao parecer decimal (um digito de cada lado, e
    sem outro separador presente), que e a convencao brasileira do Excel e do
    Minitab.
    """
    linhas = [ln.strip() for ln in texto.splitlines()
              if ln.strip() and not ln.lstrip().startswith("#")]
    if not linhas:
        raise ValueError("matriz vazia")
    amostra = "\n".join(linhas)
    if "\t" in amostra:
        sep: Optional[str] = "\t"
    elif ";" in amostra:
        sep = ";"
    elif "," in amostra and not re.search(r"\d,\d", amostra):
        sep = ","
    elif "," in amostra and not re.search(r"[ \t]", amostra):
        sep = ","
    else:
        sep = None                       # espacos
    campos = []
    for ln in linhas:
        partes = ln.split(sep) if sep else ln.split()
        partes = [p.strip() for p in partes]
        while partes and partes[-1] == "":
            partes.pop()                 # tabulacao final do Design-Expert
        campos.append(partes)
    return campos


def _numero(token: str) -> float:
    return float(token.replace(",", "."))


def _e_numero(token: str) -> bool:
    try:
        _numero(token)
        return True
    except ValueError:
        return False


def read_matrix(path, caso: CaseFile) -> Tuple[Trial, ...]:
    """Le a matriz de ensaios e valida cada linha contra o caso.

    Sem cabecalho (formato do Design-Expert): colunas StdOrder, RunOrder e
    depois os fatores na ordem em que o caso os declara. Com cabecalho: as
    colunas sao identificadas pelo nome; letras de fator dao uma matriz
    codificada, nomes de parametro dao uma matriz de valores fisicos.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"matriz nao encontrada: {path}")
    campos = _split_lines(_read_text(path))
    # Cabecalho so quando a primeira linha e toda de nomes. Uma linha de dados
    # com um valor errado no meio cai na validacao celula a celula, abaixo,
    # que aponta a linha e a coluna.
    tem_cabecalho = all(not _e_numero(t) for t in campos[0])
    if tem_cabecalho:
        cabecalho, corpo = campos[0], campos[1:]
    else:
        n_fatores = len(campos[0]) - 2
        letras = list(caso.fatores)
        if n_fatores != len(letras):
            raise ValueError(
                f"a matriz tem {n_fatores} coluna(s) de fator alem de StdOrder "
                f"e RunOrder, mas o caso declara {len(letras)} fator(es) "
                f"({', '.join(letras) or 'nenhum'}). Acrescente um cabecalho "
                "a matriz ou ajuste 'fatores' no caso.")
        cabecalho, corpo = ["StdOrder", "RunOrder"] + letras, campos
    if not corpo:
        raise ValueError("matriz sem ensaios")

    papel: List[Tuple[str, str]] = []          # (tipo, chave) por coluna
    for nome in cabecalho:
        chave = nome.strip()
        if chave.lower() in _ORDEM:
            papel.append((_ORDEM[chave.lower()], chave))
        elif chave in caso.fatores:
            papel.append(("fator", chave))
        elif chave in _CAMPOS:
            papel.append(("parametro", chave))
        else:
            raise ValueError(
                f"coluna {chave!r} da matriz nao e StdOrder/RunOrder, nem um "
                f"fator do caso ({', '.join(caso.fatores) or 'nenhum'}), nem "
                "um parametro do modelo")
    tipos = {t for t, _ in papel}
    if "fator" in tipos and "parametro" in tipos:
        raise ValueError("a matriz mistura fatores codificados e parametros "
                         "com valores; use um dos dois")
    codificada = "fator" in tipos
    if not codificada and "parametro" not in tipos:
        raise ValueError("a matriz nao tem nenhuma coluna de fator")

    ensaios: List[Trial] = []
    vistos: set = set()
    for k, linha in enumerate(corpo, start=1):
        if len(linha) != len(papel):
            raise ValueError(f"linha {k} da matriz tem {len(linha)} campos, "
                             f"esperados {len(papel)}")
        std = run = None
        niveis: Dict[str, float] = {}
        for (tipo, chave), token in zip(papel, linha):
            if not _e_numero(token):
                raise ValueError(f"linha {k}, coluna {chave!r}: {token!r} nao "
                                 "e numero")
            valor = _numero(token)
            if tipo == "std":
                std = int(round(valor))
            elif tipo == "run":
                run = int(round(valor))
            else:
                niveis[chave] = valor
        std = k if std is None else std
        run = std if run is None else run
        if std in vistos:
            raise ValueError(f"StdOrder {std} repetido na matriz")
        vistos.add(std)
        ensaios.append(Trial(std, run, niveis, coded=codificada))

    # Toda linha tem de dar um Params valido ANTES de qualquer simulacao.
    for e in ensaios:
        try:
            caso.params(**trial_overrides(caso, e))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"StdOrder {e.std_order}: {exc}") from None
    return tuple(ensaios)


def trial_overrides(caso: CaseFile, ensaio: Trial) -> Dict[str, Any]:
    """Os overrides de `Params` de um ensaio."""
    if ensaio.coded:
        return caso.values_for(ensaio.levels)
    return {n: _coerce(n, v) for n, v in ensaio.levels.items()}


# ---------------------------------------------------------------------------
# A campanha
# ---------------------------------------------------------------------------
FORMATS: Mapping[str, Tuple[str, str]] = {"br": (";", ","), "en": (",", ".")}

FIXED_COLUMNS_HEAD = ("StdOrder", "RunOrder")
RESULT_COLUMNS: Tuple[str, ...] = (
    ("resposta",) + RESPONSES + BALANCES
    + ("pvi_final", "passos", "cortes", "tempo_s", "status", "erro"))


@dataclass(frozen=True)
class CampaignSummary:
    """O que uma campanha produziu, alem do CSV."""

    csv: Path
    caso: Path
    total: int
    concluidos: int
    falhas: int
    recuperados: int
    tempo_s: float


def _fmt(valor: Any, decimal: str) -> str:
    if isinstance(valor, bool):
        return "true" if valor else "false"
    if isinstance(valor, float):
        if math.isnan(valor):
            return ""
        return repr(valor).replace(".", decimal)
    return str(valor)


def _columns(ensaios: Sequence[Trial]) -> Tuple[str, ...]:
    chaves: List[str] = []
    for e in ensaios:
        for k in e.levels:
            if k not in chaves:
                chaves.append(k)
    return FIXED_COLUMNS_HEAD + tuple(chaves) + RESULT_COLUMNS


def _row(ensaio: Trial, ev: Optional[Evaluation], colunas: Sequence[str],
         decimal: str) -> List[str]:
    linha: Dict[str, Any] = {"StdOrder": ensaio.std_order,
                             "RunOrder": ensaio.run_order}
    # Niveis inteiros (-1, 0, +1) saem como inteiros, como na matriz de
    # entrada; valores fisicos continuam como numeros reais.
    linha.update({k: int(v) if float(v).is_integer() else v
                  for k, v in ensaio.levels.items()})
    if ev is not None:
        linha["resposta"] = ev.resposta
        for k in RESPONSES + BALANCES:
            linha[k] = float(ev.observaveis.get(k, float("nan")))
        linha.update(pvi_final=ev.pvi_final, passos=ev.passos,
                     cortes=ev.cortes, tempo_s=round(ev.tempo_s, 2),
                     status=ev.status, erro=ev.erro)
    return [_fmt(linha.get(c, ""), decimal) for c in colunas]


def write_results(path, ensaios: Sequence[Trial],
                  resultados: Mapping[int, Evaluation], formato: str) -> Path:
    """Grava a tabela inteira, ordenada por StdOrder.

    Escreve num temporario e troca no fim, para nunca deixar um CSV pela
    metade. Se o arquivo estiver aberto no Excel (Windows recusa a troca),
    tenta de novo por alguns segundos antes de desistir com uma mensagem
    clara; o resultado nao se perde, porque quem chama guarda tudo em memoria.
    """
    sep, decimal = FORMATS[formato]
    colunas = _columns(ensaios)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter=sep)
        w.writerow(colunas)
        for e in sorted(ensaios, key=lambda e: e.std_order):
            w.writerow(_row(e, resultados.get(e.std_order), colunas, decimal))
    for tentativa in range(10):
        try:
            os.replace(tmp, path)
            return path
        except PermissionError:
            if tentativa == 9:
                raise PermissionError(
                    f"nao foi possivel gravar {path}: o arquivo esta aberto em "
                    "outro programa (Excel?). Feche-o e rode de novo; a "
                    "campanha retoma de onde parou.") from None
            time.sleep(1.0)
    return path


def is_results_table(path) -> bool:
    """O arquivo e uma tabela gravada por `write_results`?"""
    path = Path(path)
    if not path.is_file():
        return False
    try:
        primeira = _read_text(path).splitlines()[0]
    except (ValueError, IndexError):
        return False
    return primeira.startswith(("StdOrder;RunOrder;", "StdOrder,RunOrder,"))


def read_results(path) -> Dict[int, Dict[str, str]]:
    """Le uma tabela anterior; devolve StdOrder -> linha (strings)."""
    texto = _read_text(path)
    primeira = texto.splitlines()[0] if texto.strip() else ""
    sep = ";" if ";" in primeira else ","
    linhas = list(csv.reader(texto.splitlines(), delimiter=sep))
    if not linhas:
        return {}
    cab = [c.strip() for c in linhas[0]]
    if "StdOrder" not in cab or "resposta" not in cab:
        return {}
    saida: Dict[int, Dict[str, str]] = {}
    for partes in linhas[1:]:
        if not partes or len(partes) != len(cab):
            continue
        d = dict(zip(cab, partes))
        try:
            saida[int(float(d["StdOrder"].replace(",", ".")))] = d
        except ValueError:
            continue
    return saida


def _recover(existentes: Mapping[int, Mapping[str, str]],
             ensaios: Sequence[Trial], resposta: str) -> Dict[int, Evaluation]:
    """Reconstroi as avaliacoes ja concluidas de uma tabela anterior.

    So os ensaios com status "ok", resposta numerica e os MESMOS niveis da
    matriz atual sao recuperados; os que falharam sao refeitos, porque a
    causa pode ter sido corrigida, e um ensaio cujos niveis mudaram e refeito
    porque e outro ensaio.
    """
    saida: Dict[int, Evaluation] = {}
    por_std = {e.std_order: e for e in ensaios}
    for std, d in existentes.items():
        if std not in por_std or d.get("status") != "ok":
            continue
        try:
            valor = _numero(d["resposta"])
        except (KeyError, ValueError):
            continue
        if math.isnan(valor):
            continue
        try:
            iguais = all(abs(_numero(d[k]) - float(v)) < 1.0e-9
                         for k, v in por_std[std].levels.items())
        except (KeyError, ValueError):
            iguais = False
        if not iguais:
            continue
        obs: Dict[str, float] = {}
        for k in RESPONSES + BALANCES:
            if d.get(k):
                try:
                    obs[k] = _numero(d[k])
                except ValueError:
                    pass
        pvi_final = _numero(d.get("pvi_final") or "nan")
        obs.setdefault("pvi", pvi_final)
        saida[std] = Evaluation(
            resposta=valor, resposta_nome=resposta, observaveis=obs,
            parametros={}, pvi_final=pvi_final,
            passos=int(float(d.get("passos") or 0)),
            cortes=int(float(d.get("cortes") or 0)),
            tempo_s=_numero(d.get("tempo_s") or "0"), status="ok")
    return saida


def _evaluate_worker(caso_dict: Mapping[str, Any],
                     overrides: Mapping[str, Any]) -> Dict[str, Any]:
    """Alvo dos processos trabalhadores: tudo serializavel."""
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    return evaluate(CaseFile.from_dict(caso_dict), overrides).to_dict()


class _Lock:
    """Tranca por arquivo, para duas sessoes nao gravarem a mesma tabela."""

    def __init__(self, alvo: Path):
        self.path = alvo.with_suffix(alvo.suffix + ".lock")

    def __enter__(self):
        try:
            fd = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            raise RuntimeError(
                f"outra sessao parece estar gravando nesta tabela ({self.path} "
                "existe). Se nao houver outra sessao, apague esse arquivo e "
                "rode de novo.") from None
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(f"{os.getpid()}\n")
        return self

    def __exit__(self, *exc):
        try:
            os.remove(self.path)
        except OSError:
            pass


def _resolve_case(caso: Any, overrides) -> CaseFile:
    c = coerce_case(caso)
    if overrides:
        _check_names(overrides, "overrides")
        c = replace(c, parametros={**c.parametros,
                                   **{n: _coerce(n, v)
                                      for n, v in overrides.items()}})
    return c


def plan_campaign(caso: Any, matriz, overrides=None
                  ) -> Tuple[CaseFile, Tuple[Trial, ...],
                             Dict[int, Dict[str, Any]]]:
    """Resolve o caso e a matriz sem simular: o que cada ensaio vai usar.

    E o que `campaign --check` mostra, e a primeira metade de
    `run_campaign`.
    """
    c = _resolve_case(caso, overrides)
    ensaios = read_matrix(matriz, c)
    return c, ensaios, {e.std_order: trial_overrides(c, e) for e in ensaios}


def run_campaign(caso: Any, matriz, out_csv, *, overrides=None,
                 workers: int = 1, resume: bool = True, formato: str = "br",
                 on_event: Optional[Callable[[str, Dict[str, Any]], None]] = None,
                 fail_fast: int = 3) -> CampaignSummary:
    """Roda todos os ensaios da matriz e grava a tabela de resultados.

    A tabela e reescrita, ordenada por StdOrder, a cada ensaio concluido, e o
    caso resolvido, com todos os parametros, e gravado ao lado
    (`<saida>.caso.json`) para que o
    resultado seja reproduzivel. Com `resume`, ensaios ja concluidos numa
    tabela anterior nao sao refeitos; a retomada e recusada se a tabela foi
    gerada por outro caso ou outra matriz, porque misturar resultados de dois
    casos numa tabela so e uma forma silenciosa de corromper a analise.

    `workers > 1` roda ensaios em processos separados (um Firedrake por
    processo). `fail_fast` aborta depois desse numero de falhas seguidas que
    tenham levado menos de cinco segundos, o sintoma de um erro sistemico e
    nao de um ponto ruim do planejamento.

    `on_event(tipo, dados)` recebe "inicio", "ensaio_inicio", "ensaio_fim" e
    "fim". A formatacao fica com quem chama.
    """
    if formato not in FORMATS:
        raise ValueError(f"formato deve ser um de {tuple(FORMATS)}")
    if workers < 1:
        raise ValueError("workers deve ser >= 1")
    c, ensaios, _ = plan_campaign(caso, matriz, overrides)
    # O caso gravado ao lado da tabela traz TODOS os parametros, ja resolvidos
    # contra o caso padrao. Um JSON parcial depende do padrao do pacote, que
    # mudou em 16/10/2026; sem isso, retomar uma tabela antiga misturaria
    # ensaios com constantes diferentes sem que nada acusasse.
    resolvido = replace(c, parametros=c.params().to_dict())
    out_csv = Path(out_csv)
    caso_path = out_csv.with_suffix(".caso.json")
    evento = on_event or (lambda tipo, dados: None)

    if out_csv.exists() and not is_results_table(out_csv):
        raise ValueError(
            f"{out_csv} existe e nao e uma tabela do saltfines; escolha outro "
            "--out para nao sobrescrever um arquivo alheio")

    resultados: Dict[int, Evaluation] = {}
    if resume and out_csv.is_file():
        if not caso_path.is_file():
            raise ValueError(
                f"{out_csv} existe mas {caso_path.name} nao: sem ele nao da "
                "para confirmar que a tabela e deste caso. Use --no-resume "
                "para refazer tudo ou outro --out.")
        anterior = CaseFile.load(caso_path)
        posteriores = set(_CAMPOS) - set(anterior.parametros)
        if posteriores and posteriores <= set(CAMPOS_POSTERIORES):
            anterior = replace(anterior, parametros={
                **{n: CAMPOS_POSTERIORES[n] for n in posteriores},
                **anterior.parametros})
        if set(anterior.parametros) != set(_CAMPOS):
            raise ValueError(
                f"{caso_path.name} nao traz todos os parametros: foi gravado "
                "a partir de um caso parcial, que dependia do caso padrao do "
                "pacote, e o caso padrao mudou em 16/10/2026. Nao da para "
                "confirmar que os ensaios ja feitos usaram os mesmos valores. "
                "Use --no-resume para refazer tudo ou outro --out.")
        if anterior.fingerprint() != resolvido.fingerprint():
            raise ValueError(
                f"{out_csv} foi gerada por outro caso (parametros, pvi, "
                "resposta ou niveis diferentes). Use --no-resume para refazer "
                "tudo ou outro --out.")
        existentes = read_results(out_csv)
        fora = sorted(set(existentes) - {e.std_order for e in ensaios})
        if fora:
            raise ValueError(
                f"{out_csv} tem ensaios que nao estao na matriz atual "
                f"(StdOrder {fora[:8]}{'...' if len(fora) > 8 else ''}): a "
                "matriz mudou. Use --no-resume ou outro --out.")
        resultados = _recover(existentes, ensaios, c.resposta)
    recuperados = len(resultados)
    pendentes = [e for e in ensaios if e.std_order not in resultados]

    with _Lock(out_csv):
        resolvido.save(caso_path)
        write_results(out_csv, ensaios, resultados, formato)
        t0 = time.perf_counter()
        tempos: List[float] = []
        falhas = 0
        falhas_seguidas = 0
        evento("inicio", {"total": len(ensaios), "pendentes": len(pendentes),
                          "recuperados": recuperados, "workers": workers,
                          "csv": out_csv, "caso": caso_path})

        def registrar(e: Trial, ev: Evaluation) -> None:
            nonlocal falhas, falhas_seguidas
            resultados[e.std_order] = ev
            write_results(out_csv, ensaios, resultados, formato)
            if ev.ok:
                tempos.append(ev.tempo_s)
                falhas_seguidas = 0
            else:
                falhas += 1
                falhas_seguidas = (falhas_seguidas + 1 if ev.tempo_s < 5.0
                                   else 0)
            restantes = len(ensaios) - len(resultados)
            mediana = statistics.median(tempos) if tempos else float("nan")
            eta = ((mediana * restantes / max(1, workers)) if tempos
                   else float("nan"))
            evento("ensaio_fim", {"ensaio": e, "avaliacao": ev,
                                  "feitos": len(resultados),
                                  "total": len(ensaios),
                                  "mediana_s": mediana, "eta_s": eta})
            if fail_fast and falhas_seguidas >= fail_fast:
                raise RuntimeError(
                    f"{falhas_seguidas} falhas seguidas em menos de cinco "
                    "segundos cada: erro sistemico, nao um ponto ruim do "
                    f"planejamento. Ultimo erro: {ev.erro}")

        if workers <= 1:
            for e in pendentes:
                over = trial_overrides(c, e)
                evento("ensaio_inicio", {"ensaio": e, "overrides": over})
                registrar(e, evaluate(c, over))
        else:
            _run_parallel(c, pendentes, workers, evento, registrar)

    resumo = CampaignSummary(csv=out_csv, caso=caso_path, total=len(ensaios),
                             concluidos=len(resultados), falhas=falhas,
                             recuperados=recuperados,
                             tempo_s=time.perf_counter() - t0)
    evento("fim", {"resumo": resumo})
    return resumo


def _run_parallel(c: CaseFile, pendentes: Sequence[Trial], workers: int,
                  evento, registrar) -> None:
    """Ensaios em processos separados, no maximo `workers` em voo.

    Submeter aos poucos, e nao todos de uma vez, e o que permite abortar de
    imediato quando `registrar` decide que o erro e sistemico: os ensaios que
    ainda nao comecaram sao cancelados e o que ja terminou fica gravado.
    """
    import multiprocessing
    from concurrent.futures import (FIRST_COMPLETED, ProcessPoolExecutor,
                                    wait)

    caso_dict = c.to_dict()
    ctx = multiprocessing.get_context("spawn")
    fila = list(pendentes)
    em_voo: Dict[Any, Trial] = {}
    pool = ProcessPoolExecutor(max_workers=workers, mp_context=ctx)
    try:
        while fila or em_voo:
            while fila and len(em_voo) < workers:
                e = fila.pop(0)
                over = trial_overrides(c, e)
                evento("ensaio_inicio", {"ensaio": e, "overrides": over})
                em_voo[pool.submit(_evaluate_worker, caso_dict, over)] = e
            prontos, _ = wait(list(em_voo), return_when=FIRST_COMPLETED)
            for fut in prontos:
                e = em_voo.pop(fut)
                try:
                    ev = Evaluation.from_dict(fut.result())
                except Exception as exc:                          # noqa: BLE001
                    ev = Evaluation(
                        resposta=float("nan"), resposta_nome=c.resposta,
                        observaveis={}, parametros={}, pvi_final=0.0,
                        passos=0, cortes=0, tempo_s=0.0, status="falhou",
                        erro=f"{type(exc).__name__}: {exc}"[:400])
                registrar(e, ev)
    except BaseException:
        pool.shutdown(wait=False, cancel_futures=True)
        raise
    pool.shutdown(wait=True)
