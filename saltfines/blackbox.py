"""Black box for sensitivity analysis.

Seen from outside, the model is a function: it takes a set of parameters and
returns ONE number, by default the formation-damage skin. This module
implements exactly that view, in three pieces:

    CaseFile      a case described in a JSON file: the parameters, the horizon
                  in injected pore volumes, which observable is the response
                  and, for campaigns, the factors (letter -> parameter ->
                  levels)
    evaluate      runs a case and returns the response and the other
                  observables
    run_campaign  runs all the runs of a design matrix and writes a CSV
                  table, one row per run, resumable

The run matrix is the one Design-Expert exports and that the group already
uses: one row per run, no header, columns StdOrder, RunOrder and one per
factor, with the levels coded -1/+1. The `fatores` block of the case converts
the levels into physical values. A matrix with a header and parameter names
in the columns (direct physical values) is also accepted.

Nothing here prints. Progress goes out through a callback and the formatting
lives in `cli.py`, as in the rest of the package. This module does not import
Firedrake: reading, validating and converting cases and matrices works on any
machine, and only `evaluate` (which imports `model` on demand) needs it.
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

# Observables that can be the response of a campaign: those that
# `Model.observables()` returns and that are not balance errors. `campaign.py`
# imports from here, so that the list exists without Firedrake.
RESPONSES: Tuple[str, ...] = ("k_glob", "J", "skin_k", "skin_ap", "RD",
                              "RD_ap", "RP", "FD", "IP_ratio")

# Balance errors, written to every table so that a poorly resolved case does
# not go unnoticed.
BALANCES: Tuple[str, ...] = ("salt_err", "fines_err", "water_err")

# The parameters of `Params`, grouped so that the JSON is readable by someone
# who does not know the code. The coverage is tested: every field of `Params`
# is in exactly one group.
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

# Fields added to `Params` after campaigns had already been saved, with the
# value that reproduces the previous behaviour. The `.caso.json` of an old
# table does not contain them; on resuming, it is completed with these values
# before the comparison, and only the absence of OTHER fields indicates a
# partially saved case.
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
# Factors and the case
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Factor:
    """A campaign factor: which parameter it corresponds to and its levels.

    `baixo` and `alto` are the physical values of the coded levels -1 and +1.
    When one of them is None, the level comes from the case's multiplicative
    rule (`variacao`): baixo = base (1 - variacao), alto = base
    (1 + variacao). For a switch (boolean parameter) the levels are false and
    true.
    """

    parametro: str
    baixo: Optional[Any] = None
    alto: Optional[Any] = None
    descricao: str = ""


# Typical factors of a campaign. Explicit levels appear where the
# multiplicative rule would give a value without physical meaning (a fraction
# above one).
DEFAULT_FACTORS: Tuple[Tuple[str, Factor], ...] = (
    ("A", Factor("porosidade", descricao="initial porosity phi0")),
    ("B", Factor("visc_gas", descricao="CO2 viscosity")),
    ("C", Factor("visc_water", descricao="brine viscosity")),
    ("D", Factor("omega_0", descricao="initial aquifer salinity")),
    ("E", Factor("tau_salt",
                 descricao="relaxation time of salt crystallization")),
    ("F", Factor("lambda_salt",
                 descricao="filtration coefficient of the crystals")),
    ("G", Factor("sigma_ai",
                 descricao="initial inventory of attached fines")),
    ("H", Factor("lambda_fines",
                 descricao="filtration coefficient of the fines")),
    ("I", Factor("b_lambda",
                 descricao="filtration amplification by retained solid")),
    ("J", Factor("chi_gas_fines", baixo=0.5, alto=1.0,
                 descricao="fraction of fines that travels in the gas (0 to 1)")),
    ("K", Factor("c_e",
                 descricao="mineral solubility in acidified brine")),
    ("L", Factor("gamma_diss",
                 descricao="solute per volume of dissolved rock")),
    ("M", Factor("alpha_diss",
                 descricao="fines released per volume of dissolved rock")),
    ("N", Factor("eps_diss",
                 descricao="characteristic time of mineral dissolution")),
    ("O", Factor("beta_a", descricao="damage coefficient of retained salt")),
    ("P", Factor("beta_f", descricao="damage coefficient of retained fines")),
)

_LEIA_ME = (
    "saltfines model case for sensitivity analysis.",
    "Edit the values in 'parametros' (the groups are only for organization) "
    "and, for a campaign, the levels in 'fatores'.",
    "'resposta' is the returned observable: skin_k (skin from the absolute "
    "permeability, the default), skin_ap (apparent skin), RD, RD_ap, RP, FD, "
    "k_glob, IP_ratio or J.",
    "'pvi' is the horizon in injected pore volumes. In the default case "
    "(10 PVI, 1000 cells) it takes 15 000 time steps, about 22 min per "
    "case; with 400 cells, about 18 min. The legacy case "
    "(exemplos/caso_legado.json, 0.35 PVI) takes about 2.5 min.",
    "In 'fatores', 'baixo' and 'alto' are the physical values of levels -1 "
    "and +1; null uses the rule base*(1 -/+ variacao). A switch (use_*) has "
    "levels false and true.",
    "Run: saltfines evaluate caso.json  |  "
    "saltfines campaign caso.json matriz.txt --out resultados.csv",
)


def _coerce(nome: str, valor: Any) -> Any:
    """Convert to the type declared in `Params`, with a helpful message.

    Accepts numbers, numeric strings (including with a decimal comma) and, for
    switches, true/false in several spellings. Rejects nulls, non-finite
    values and anything ambiguous: in a case that will run for hours, any
    doubt has to surface before it starts.
    """
    if valor is None:
        raise ValueError(f"{nome}: null value; remove the key to use the "
                         "default or give a value")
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
        raise ValueError(f"{nome}: expected true or false, got {valor!r}")
    if isinstance(valor, bool):
        raise ValueError(f"{nome}: expected a number, got {valor!r}")
    if isinstance(valor, str):
        try:
            numero = float(valor.replace(",", "."))
        except ValueError:
            raise ValueError(f"{nome}: expected a number, got {valor!r}") \
                from None
    elif isinstance(valor, (int, float)):
        numero = float(valor)
    else:
        raise ValueError(f"{nome}: expected a number, got {valor!r}")
    if not math.isfinite(numero):
        raise ValueError(f"{nome}: non-finite value {valor!r}")
    if is_int_parameter(nome):
        if not numero.is_integer():
            raise ValueError(f"{nome}: expected an integer, got {valor!r}")
        return int(numero)
    return numero


def _check_names(nomes: Iterable[str], contexto: str) -> None:
    ruins = sorted(set(nomes) - set(_CAMPOS))
    if ruins:
        raise ValueError(
            f"{contexto}: unknown parameter(s) {ruins}\n"
            f"available: {', '.join(_CAMPOS)}")


def flatten_parameters(bloco: Mapping[str, Any]) -> Dict[str, Any]:
    """Flatten the JSON `parametros` block: groups are only organization.

    Accepts both `{"grupo": {"nome": valor}}` and `{"nome": valor}`, and a mix
    of the two. A name repeated in two groups is an error, because there would
    be no way to know which value applies. Keys starting with `_` are comments
    and are ignored.
    """
    if not isinstance(bloco, Mapping):
        raise ValueError("'parametros' must be a JSON object {name: value}")
    saida: Dict[str, Any] = {}
    origem: Dict[str, str] = {}
    for chave, valor in bloco.items():
        if chave.startswith("_"):
            continue
        if isinstance(valor, Mapping):
            itens, grupo = valor.items(), chave
        else:
            itens, grupo = ((chave, valor),), "(root)"
        for nome, v in itens:
            if nome.startswith("_"):
                continue
            if isinstance(v, (Mapping, list)):
                raise ValueError(f"parameter {nome!r} (in {grupo!r}): expected "
                                 "a value, not a group or a list")
            if nome in saida:
                raise ValueError(f"parameter {nome!r} repeated: it appears in "
                                 f"{origem[nome]!r} and in {grupo!r}")
            saida[nome] = v
            origem[nome] = grupo
    _check_names(saida, "parametros")
    return {n: _coerce(n, v) for n, v in saida.items()}


def group_parameters(flat: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    """The inverse of `flatten_parameters`, in group order."""
    saida: Dict[str, Dict[str, Any]] = {}
    for grupo, nomes in GROUPS.items():
        presentes = {n: flat[n] for n in nomes if n in flat}
        if presentes:
            saida[grupo] = presentes
    return saida


@dataclass(frozen=True)
class CaseFile:
    """A case: what the JSON describes, already validated.

    parametros      overrides of the `Params` base case (flattened)
    pvi             horizon, in injected pore volumes
    amostragem_pvi  interval between response samples; it is the same cadence
                    at which `saltfines run` marches, so that both produce
                    exactly the same numbers. When omitted (None), it is
                    min(AMOSTRAGEM_PADRAO, pvi), so that a short horizon
                    remains valid without the sampling being stated
    resposta        observable returned as "the" result
    fatores         letter -> Factor, for campaigns
    variacao        relative half-range of the multiplicative level rule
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
            raise ValueError(f"unknown response: {self.resposta!r}; "
                             f"use one of {RESPONSES}")
        if not (isinstance(self.pvi, (int, float)) and math.isfinite(self.pvi)
                and self.pvi > 0.0):
            raise ValueError("pvi must be a positive number")
        if self.amostragem_pvi is None:
            object.__setattr__(self, "amostragem_pvi",
                               min(AMOSTRAGEM_PADRAO, float(self.pvi)))
        if not (math.isfinite(self.amostragem_pvi)
                and 0.0 < self.amostragem_pvi <= self.pvi):
            raise ValueError("amostragem_pvi must be in (0, pvi]")
        if not 0.0 < self.variacao < 1.0:
            raise ValueError("variacao must be in (0, 1)")
        _check_names(self.parametros, "parametros")
        _check_names((f.parametro for f in self.fatores.values()), "fatores")
        for letra in self.fatores:
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", letra):
                raise ValueError(f"invalid factor name: {letra!r}")
            if letra in _CAMPOS:
                raise ValueError(
                    f"factor name {letra!r} coincides with a model "
                    "parameter; use a letter or another label")
        vistos: Dict[str, str] = {}
        for letra, f in self.fatores.items():
            if f.parametro in vistos:
                raise ValueError(
                    f"factors {vistos[f.parametro]!r} and {letra!r} point to "
                    f"the same parameter {f.parametro!r}")
            vistos[f.parametro] = letra
        self.params()          # the file's base case has to be valid
        # The levels of each factor have to be two distinct values, in
        # order. A factor without effect (zero base with the multiplicative
        # rule, or baixo == alto) would only show up as "not significant" in
        # the ANOVA, after hours of simulation.
        for letra, f in self.fatores.items():
            baixo, alto = self.level_values(letra)
            if baixo == alto:
                raise ValueError(
                    f"factor {letra!r} ({f.parametro}): the levels coincide "
                    f"({baixo!r}); with a zero base, explicit 'baixo' and "
                    "'alto' must be given")
            if not is_bool_parameter(f.parametro) and baixo > alto:
                raise ValueError(
                    f"factor {letra!r} ({f.parametro}): 'baixo' ({baixo}) is "
                    f"greater than 'alto' ({alto}); level -1 is the smaller "
                    "value")

    # ----------------------------------------------------------- Params
    def params(self, **overrides: Any) -> Params:
        """`Params` of the case; `overrides` has the last say."""
        _check_names(overrides, "overrides")
        valores = dict(self.parametros)
        valores.update({n: _coerce(n, v) for n, v in overrides.items()})
        return Params(**valores)

    def level_values(self, letra: str) -> Tuple[Any, Any]:
        """Physical values of levels -1 and +1 of a factor.

        Switches (boolean parameters) have levels false and true by default;
        the others follow the multiplicative rule when the level is not
        given.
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
        """Convert coded levels (letter -> level) into parameter -> value.

        The level is linear between `baixo` (-1) and `alto` (+1), which covers
        centre points (0) and axial points of a composite design. A switch
        only accepts -1 and +1.
        """
        saida: Dict[str, Any] = {}
        for letra, nivel in coded.items():
            if letra not in self.fatores:
                raise ValueError(
                    f"factor {letra!r} is not in 'fatores'; declared: "
                    f"{', '.join(self.fatores) or '(none)'}")
            nome = self.fatores[letra].parametro
            baixo, alto = self.level_values(letra)
            nivel = float(nivel)
            if is_bool_parameter(nome):
                if nivel not in (-1.0, 1.0):
                    raise ValueError(
                        f"factor {letra!r} ({nome}) is a switch: only levels "
                        f"-1 and +1 make sense, got {nivel:g}")
                saida[nome] = alto if nivel > 0 else baixo
                continue
            centro, meio = 0.5 * (alto + baixo), 0.5 * (alto - baixo)
            valor = centro + nivel * meio
            # An integer parameter (mesh_cells) has to stay an integer; a
            # level that falls off the integers is an error, flagged before
            # running.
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
        """Identity of the resolved case: what changes the result.

        Ignores descricao, leia-me and origem. Used to refuse resuming a table
        generated by another case.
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
            raise ValueError("the case must be a JSON object")
        conhecidas = {"_leia_me", "versao", "descricao", "resposta", "pvi",
                      "amostragem_pvi", "parametros", "variacao", "fatores"}
        estranhas = sorted(k for k in dados
                           if k not in conhecidas and not k.startswith("_"))
        if estranhas:
            raise ValueError(
                f"unknown key(s) in the case: {estranhas}; known: "
                f"{sorted(conhecidas - {'_leia_me'})}")
        versao = dados.get("versao", VERSAO_DO_CASO)
        if versao != VERSAO_DO_CASO:
            raise ValueError(f"case version {versao!r} not supported "
                             f"(this version reads {VERSAO_DO_CASO})")
        bruto_fatores = dados.get("fatores") or {}
        if not isinstance(bruto_fatores, Mapping):
            raise ValueError("'fatores' must be a JSON object "
                             "{letter: {parametro, baixo, alto}}")
        fatores: Dict[str, Factor] = {}
        for letra, bruto in bruto_fatores.items():
            if isinstance(bruto, str):              # shortcut: "A": "porosidade"
                fatores[letra] = Factor(bruto)
                continue
            if not isinstance(bruto, Mapping):
                raise ValueError(f"factor {letra!r}: expected an object with "
                                 "'parametro', 'baixo' and 'alto'")
            extras = set(bruto) - {"parametro", "baixo", "alto", "descricao"}
            if extras:
                raise ValueError(f"factor {letra!r}: unknown key(s) "
                                 f"{sorted(extras)}")
            if "parametro" not in bruto:
                raise ValueError(f"factor {letra!r}: 'parametro' is missing")
            fatores[letra] = Factor(
                parametro=str(bruto["parametro"]),
                baixo=bruto.get("baixo"),
                alto=bruto.get("alto"),
                descricao=str(bruto.get("descricao", "")))

        def numero(chave: str, padrao: float) -> float:
            v = dados.get(chave, padrao)
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ValueError(f"{chave!r} must be a number, got {v!r}")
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
            raise FileNotFoundError(f"case not found: {path}")
        try:
            dados = json.loads(_read_text(path))
        except json.JSONDecodeError as exc:
            raise ValueError(f"{path}: invalid JSON ({exc})") from None
        if not isinstance(dados, Mapping):
            raise ValueError(f"{path}: the case must be a JSON object")
        try:
            return cls.from_dict(dados, origem=str(path))
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from None

    @classmethod
    def template(cls, **overrides: Any) -> "CaseFile":
        """The full base case, with the typical factors and explicit levels.

        All parameters appear, so that the file is self-contained and
        reproducible; the factor levels are written as numbers, not as a rule,
        so that whoever edits it sees what is going to be simulated.
        """
        p = Params(**overrides)
        base = cls(parametros=p.to_dict(), fatores=dict(DEFAULT_FACTORS),
                   descricao="Default saltfines case, thermodynamically "
                             "consistent (PHREEQC 3.8.6, pitzer.dat, 50 C, "
                             "150 atm, NaCl 2.5568 mol/kgw). The previous case "
                             "is in exemplos/caso_legado.json.")
        explicitos = {}
        for letra, f in base.fatores.items():
            baixo, alto = base.level_values(letra)
            explicitos[letra] = replace(f, baixo=baixo, alto=alto)
        return replace(base, fatores=explicitos)


def coerce_case(caso: Any) -> CaseFile:
    """Accept a `CaseFile`, a path or a dictionary."""
    if isinstance(caso, CaseFile):
        return caso
    if isinstance(caso, (str, os.PathLike)):
        return CaseFile.load(caso)
    if isinstance(caso, Mapping):
        return CaseFile.from_dict(caso)
    raise TypeError(f"case must be a CaseFile, a path or a dict; got "
                    f"{type(caso).__name__}")


def _read_text(path) -> str:
    """Read a text file, accepting the encodings that Excel produces.

    UTF-8 (with or without BOM) is the normal one; Excel's "Unicode Text"
    ("Texto Unicode") is UTF-16; a CSV saved by Portuguese-language Excel is
    cp1252.
    """
    dados = Path(path).read_bytes()
    for codificacao in ("utf-8-sig", "utf-16", "cp1252"):
        try:
            return dados.decode(codificacao)
        except UnicodeDecodeError:
            continue
    raise ValueError(f"{path}: text encoding not recognized")


# ---------------------------------------------------------------------------
# One case
# ---------------------------------------------------------------------------
def _sem_nan(valor: Any) -> Any:
    """NaN -> None, recursively, so that the JSON is valid."""
    if isinstance(valor, float) and math.isnan(valor):
        return None
    if isinstance(valor, dict):
        return {k: _sem_nan(v) for k, v in valor.items()}
    if isinstance(valor, (list, tuple)):
        return [_sem_nan(v) for v in valor]
    return valor


@dataclass(frozen=True)
class Evaluation:
    """What a case produced. Data, never text.

    In a case that failed, `resposta` is NaN, `observaveis` is empty and
    `historico` keeps the samples that did get computed.
    """

    resposta: float
    resposta_nome: str
    observaveis: Dict[str, float]
    parametros: Dict[str, Any]
    pvi_final: float
    passos: int
    cortes: int
    tempo_s: float
    status: str                        # "ok" or "falhou" (failed)
    erro: str = ""
    historico: Tuple[Tuple[float, float], ...] = ()   # (pvi, resposta)

    @property
    def ok(self) -> bool:
        return self.status == "ok"

    def to_dict(self) -> Dict[str, Any]:
        """Dictionary serializable as valid JSON (NaN becomes null)."""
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
    """Number of samples to reach `pvi` in steps of `amostragem_pvi`.

    Rounding up guarantees that the last sample is `pvi` itself (the march
    clamps the last target at `pvi`), whatever the ratio between the two; the
    tolerance prevents 0.35/0.02 from becoming 18 on one machine and 19 on
    another because of round-off.
    """
    return max(1, math.ceil(pvi / amostragem_pvi - 1.0e-9))


def evaluate(caso: Any, overrides: Optional[Mapping[str, Any]] = None,
             on_sample: Optional[Callable[[float, float, int], None]] = None,
             on_fail: str = "nan") -> Evaluation:
    """Run a case and return the response.

    `overrides` overrides the case parameters (for example `mesh_cells`).
    `on_sample(pvi, resposta, passos)` is called at every sample.
    `on_fail="nan"` turns any exception into an `Evaluation` with status
    "falhou" and a NaN response, the right behaviour in a campaign;
    `on_fail="raise"` propagates it, the right one when debugging a case.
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
        # Sampling by index, not by accumulating floats: it is the same
        # cadence as `cli.run_case`, so that the results coincide.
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
# The run matrix
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Trial:
    """One run of the matrix.

    `levels` is letter -> coded level (coded matrix) or
    parameter -> physical value (matrix of values); `coded` says which.
    """

    std_order: int
    run_order: int
    levels: Dict[str, float]
    coded: bool = True


_ORDEM = {"stdorder": "std", "std": "std", "std_order": "std",
          "runorder": "run", "run": "run", "run_order": "run"}


def _split_lines(texto: str) -> List[List[str]]:
    """Split the text into fields, detecting the separator.

    Order of preference: tab, semicolon, comma, spaces. The comma is only a
    separator if it does not look like a decimal comma (a digit on each side,
    and no other separator present), which is the Brazilian convention of
    Excel and Minitab.
    """
    linhas = [ln.strip() for ln in texto.splitlines()
              if ln.strip() and not ln.lstrip().startswith("#")]
    if not linhas:
        raise ValueError("empty matrix")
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
        sep = None                       # spaces
    campos = []
    for ln in linhas:
        partes = ln.split(sep) if sep else ln.split()
        partes = [p.strip() for p in partes]
        while partes and partes[-1] == "":
            partes.pop()                 # Design-Expert trailing tab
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
    """Read the run matrix and validate each row against the case.

    Without a header (Design-Expert format): columns StdOrder, RunOrder and
    then the factors in the order in which the case declares them. With a
    header: the columns are identified by name; factor letters give a coded
    matrix, parameter names give a matrix of physical values.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"matrix not found: {path}")
    campos = _split_lines(_read_text(path))
    # A header only when the first row is made entirely of names. A data row
    # with a wrong value in the middle falls into the cell-by-cell validation
    # below, which points to the row and the column.
    tem_cabecalho = all(not _e_numero(t) for t in campos[0])
    if tem_cabecalho:
        cabecalho, corpo = campos[0], campos[1:]
    else:
        n_fatores = len(campos[0]) - 2
        letras = list(caso.fatores)
        if n_fatores != len(letras):
            raise ValueError(
                f"the matrix has {n_fatores} factor column(s) besides StdOrder "
                f"and RunOrder, but the case declares {len(letras)} factor(s) "
                f"({', '.join(letras) or 'none'}). Add a header to the "
                "matrix or adjust 'fatores' in the case.")
        cabecalho, corpo = ["StdOrder", "RunOrder"] + letras, campos
    if not corpo:
        raise ValueError("matrix without runs")

    papel: List[Tuple[str, str]] = []          # (kind, key) per column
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
                f"matrix column {chave!r} is neither StdOrder/RunOrder, nor a "
                f"factor of the case ({', '.join(caso.fatores) or 'none'}), "
                "nor a model parameter")
    tipos = {t for t, _ in papel}
    if "fator" in tipos and "parametro" in tipos:
        raise ValueError("the matrix mixes coded factors and parameters "
                         "with values; use one or the other")
    codificada = "fator" in tipos
    if not codificada and "parametro" not in tipos:
        raise ValueError("the matrix has no factor column")

    ensaios: List[Trial] = []
    vistos: set = set()
    for k, linha in enumerate(corpo, start=1):
        if len(linha) != len(papel):
            raise ValueError(f"matrix row {k} has {len(linha)} fields, "
                             f"expected {len(papel)}")
        std = run = None
        niveis: Dict[str, float] = {}
        for (tipo, chave), token in zip(papel, linha):
            if not _e_numero(token):
                raise ValueError(f"row {k}, column {chave!r}: {token!r} is "
                                 "not a number")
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
            raise ValueError(f"StdOrder {std} repeated in the matrix")
        vistos.add(std)
        ensaios.append(Trial(std, run, niveis, coded=codificada))

    # Every row has to give a valid Params BEFORE any simulation.
    for e in ensaios:
        try:
            caso.params(**trial_overrides(caso, e))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"StdOrder {e.std_order}: {exc}") from None
    return tuple(ensaios)


def trial_overrides(caso: CaseFile, ensaio: Trial) -> Dict[str, Any]:
    """The `Params` overrides of a run."""
    if ensaio.coded:
        return caso.values_for(ensaio.levels)
    return {n: _coerce(n, v) for n, v in ensaio.levels.items()}


# ---------------------------------------------------------------------------
# The campaign
# ---------------------------------------------------------------------------
FORMATS: Mapping[str, Tuple[str, str]] = {"br": (";", ","), "en": (",", ".")}

FIXED_COLUMNS_HEAD = ("StdOrder", "RunOrder")
RESULT_COLUMNS: Tuple[str, ...] = (
    ("resposta",) + RESPONSES + BALANCES
    + ("pvi_final", "passos", "cortes", "tempo_s", "status", "erro"))


@dataclass(frozen=True)
class CampaignSummary:
    """What a campaign produced, besides the CSV."""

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
    # Integer levels (-1, 0, +1) are written as integers, as in the input
    # matrix; physical values remain real numbers.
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
    """Write the whole table, sorted by StdOrder.

    Writes to a temporary file and swaps it in at the end, so as never to
    leave a half-written CSV. If the file is open in Excel (Windows refuses
    the swap), it retries for a few seconds before giving up with a clear
    message; the result is not lost, because the caller keeps everything in
    memory.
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
                    f"could not write {path}: the file is open in another "
                    "program (Excel?). Close it and run again; the campaign "
                    "resumes where it stopped.") from None
            time.sleep(1.0)
    return path


def is_results_table(path) -> bool:
    """Is the file a table written by `write_results`?"""
    path = Path(path)
    if not path.is_file():
        return False
    try:
        primeira = _read_text(path).splitlines()[0]
    except (ValueError, IndexError):
        return False
    return primeira.startswith(("StdOrder;RunOrder;", "StdOrder,RunOrder,"))


def read_results(path) -> Dict[int, Dict[str, str]]:
    """Read a previous table; return StdOrder -> row (strings)."""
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
    """Rebuild the already completed evaluations from a previous table.

    Only runs with status "ok", a numeric response and the SAME levels as the
    current matrix are recovered; those that failed are redone, because the
    cause may have been fixed, and a run whose levels changed is redone
    because it is a different run.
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
    """Target of the worker processes: everything serializable."""
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    return evaluate(CaseFile.from_dict(caso_dict), overrides).to_dict()


class _Lock:
    """File lock, so that two sessions do not write the same table."""

    def __init__(self, alvo: Path):
        self.path = alvo.with_suffix(alvo.suffix + ".lock")

    def __enter__(self):
        try:
            fd = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            raise RuntimeError(
                f"another session seems to be writing to this table "
                f"({self.path} exists). If there is no other session, delete "
                "that file and run again.") from None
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
    """Resolve the case and the matrix without simulating: what each run
    will use.

    It is what `campaign --check` shows, and the first half of
    `run_campaign`.
    """
    c = _resolve_case(caso, overrides)
    ensaios = read_matrix(matriz, c)
    return c, ensaios, {e.std_order: trial_overrides(c, e) for e in ensaios}


def run_campaign(caso: Any, matriz, out_csv, *, overrides=None,
                 workers: int = 1, resume: bool = True, formato: str = "br",
                 on_event: Optional[Callable[[str, Dict[str, Any]], None]] = None,
                 fail_fast: int = 3) -> CampaignSummary:
    """Run all the runs of the matrix and write the results table.

    The table is rewritten, sorted by StdOrder, after every completed run,
    and the resolved case, with all parameters, is saved alongside it
    (`<output>.caso.json`) so that the result is reproducible. With
    `resume`, runs already completed in a previous table are not redone;
    resuming is refused if the table was generated by another case or another
    matrix, because mixing results of two cases in one table is a silent way
    of corrupting the analysis.

    `workers > 1` runs the runs in separate processes (one Firedrake per
    process). `fail_fast` aborts after that number of consecutive failures
    that each took less than five seconds, the symptom of a systemic error
    and not of a bad point of the design.

    `on_event(tipo, dados)` receives "inicio" (start), "ensaio_inicio" (run
    start), "ensaio_fim" (run end) and "fim" (end). Formatting is left to the
    caller.
    """
    if formato not in FORMATS:
        raise ValueError(f"formato must be one of {tuple(FORMATS)}")
    if workers < 1:
        raise ValueError("workers must be >= 1")
    c, ensaios, _ = plan_campaign(caso, matriz, overrides)
    # The case saved next to the table carries ALL the parameters, already
    # resolved against the default case. A partial JSON depends on the
    # package default, which changed on 16/10/2026; without this, resuming an
    # old table would mix runs with different constants without anything
    # flagging it.
    resolvido = replace(c, parametros=c.params().to_dict())
    out_csv = Path(out_csv)
    caso_path = out_csv.with_suffix(".caso.json")
    evento = on_event or (lambda tipo, dados: None)

    if out_csv.exists() and not is_results_table(out_csv):
        raise ValueError(
            f"{out_csv} exists and is not a saltfines table; choose another "
            "--out so as not to overwrite an unrelated file")

    resultados: Dict[int, Evaluation] = {}
    if resume and out_csv.is_file():
        if not caso_path.is_file():
            raise ValueError(
                f"{out_csv} exists but {caso_path.name} does not: without it "
                "there is no way to confirm that the table belongs to this "
                "case. Use --no-resume to redo everything, or another --out.")
        anterior = CaseFile.load(caso_path)
        posteriores = set(_CAMPOS) - set(anterior.parametros)
        if posteriores and posteriores <= set(CAMPOS_POSTERIORES):
            anterior = replace(anterior, parametros={
                **{n: CAMPOS_POSTERIORES[n] for n in posteriores},
                **anterior.parametros})
        if set(anterior.parametros) != set(_CAMPOS):
            raise ValueError(
                f"{caso_path.name} does not contain all the parameters: it was "
                "saved from a partial case, which depended on the package's "
                "default case, and the default case changed on 16/10/2026. "
                "There is no way to confirm that the runs already done used "
                "the same values. Use --no-resume to redo everything, or "
                "another --out.")
        if anterior.fingerprint() != resolvido.fingerprint():
            raise ValueError(
                f"{out_csv} was generated by another case (different parameters, "
                "pvi, response or levels). Use --no-resume to redo everything "
                "or another --out.")
        existentes = read_results(out_csv)
        fora = sorted(set(existentes) - {e.std_order for e in ensaios})
        if fora:
            raise ValueError(
                f"{out_csv} has runs that are not in the current matrix "
                f"(StdOrder {fora[:8]}{'...' if len(fora) > 8 else ''}): the "
                "matrix changed. Use --no-resume or another --out.")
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
                    f"{falhas_seguidas} consecutive failures in under five "
                    "seconds each: a systemic error, not a bad point of the "
                    f"design. Last error: {ev.erro}")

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
    """Runs in separate processes, at most `workers` in flight.

    Submitting gradually, rather than all at once, is what allows aborting
    immediately when `registrar` decides that the error is systemic: the runs
    that have not started yet are cancelled and what has already finished
    stays recorded.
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
