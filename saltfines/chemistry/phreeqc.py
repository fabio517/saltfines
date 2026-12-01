"""Geracao da tabela de salmoura pelo PHREEQC.

Este e o UNICO modulo do pacote que importa o PHREEQC, e ele nunca e chamado
durante uma simulacao. Roda offline, grava a tabela versionada de `brine.py` e
sai de cena. O `phreeqpython` fica, portanto, como dependencia opcional: quem
so quer rodar o modelo nao precisa dele.

Escolhas de modelagem, e por que
--------------------------------
BASE DE DADOS. `pitzer.dat` por padrao. Nordstrom e Campbell (2014), secao
7.2.5, reproduzem a comparacao de Grenthe et al. (1997), cuja conclusao (v) e
que o formalismo de Pitzer e o preferido para salmouras de forca ionica alta. A
nossa vai a 6 molal, muito alem da validade de Debye-Huckel estendida. A
`phreeqc.dat` fica disponivel para o caso-teste que MEDE essa diferenca.

FUGACIDADE. A 50 C e 150 bar o coeficiente de fugacidade do CO2 e da ordem de
0.48, ou seja, tratar o CO2 como gas ideal erraria a solubilidade por um fator
de dois. Rosenqvist et al. (2012), citados na secao 7.2.8.9, atribuem a essa
correcao a melhora na concordancia entre codigos. O ponto delicado e que o
PHREEQC 3 JA aplica essa correcao: o alvo de `EQUILIBRIUM_PHASES CO2(g)` e o
log10 da PRESSAO PARCIAL, nao da fugacidade. Passar a fugacidade corrigida
subestima a solubilidade em cerca de 40%. Foi exatamente o erro que a primeira
versao deste modulo cometeu, e o caso-teste `benchmarks.fugacity_convention` e
o que o prende.

UMA CHAMADA, NAO SETENTA. O caminho inteiro e montado como um unico arquivo de
entrada com um `USER_PUNCH`, o que evita o custo de reinicializar o interpretador
a cada ponto.

O QUE O PHREEQC NAO RESOLVE. O teor de agua da fase rica em CO2 (`c_w` no
modelo) exige um modelo de solubilidade mutua com equacao de estado para a fase
nao aquosa, que o PHREEQC nao possui. Esse valor entra na auditoria marcado
como externo, com a referencia explicita, em vez de ser fabricado aqui.
"""

import datetime
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .brine import (BrinePath, BrinePoint, Conditions, default_molality_grid)
from .units import M_NACL, SoluteVolume

# Colunas do USER_PUNCH, na ordem em que sao impressas.
COLUNAS = ("mu", "aw", "rho", "vol", "si_halite", "c_tot", "ph")


def available() -> bool:
    """O PHREEQC esta instalado?"""
    try:
        import phreeqpython  # noqa: F401
    except ImportError:
        return False
    return True


def require() -> None:
    if not available():
        raise ImportError(
            "phreeqpython nao encontrado. Ele e opcional e so e preciso para "
            "REGENERAR as tabelas de referencia.\n"
            "    pip install phreeqpython")


# ---------------------------------------------------------------------------
# Montagem da entrada
# ---------------------------------------------------------------------------
_CABECALHO = """SELECTED_OUTPUT
 -reset          false
 -high_precision true
USER_PUNCH
 -headings {cabecalho}
 10 PUNCH MU
 20 PUNCH ACT("H2O")
 30 PUNCH RHO
 40 PUNCH SOLN_VOL
 50 PUNCH SI("Halite")
 60 PUNCH TOT("C")
 70 PUNCH -LA("H+")
END
"""

_BLOCO = """SOLUTION 1
 units     mol/kgw
 temp      {t:g}
 pressure  {p:g}
 pH        7.0
{sais}END
USE SOLUTION 1
EQUILIBRIUM_PHASES 1
 CO2(g)   {logp:.6f}
END
"""

# Mesma coisa por GAS_PHASE a pressao fixa. Nao e usado na producao; existe
# para o caso-teste que confere a convencao de fugacidade.
_BLOCO_GAS = """SOLUTION 1
 units     mol/kgw
 temp      {t:g}
 pressure  {p:g}
 pH        7.0
{sais}END
USE SOLUTION 1
GAS_PHASE 1
 -fixed_pressure
 -pressure    {p:g}
 -temperature {t:g}
 CO2(g)   {p:g}
END
"""


def build_input(conditions: Conditions, molalities: Sequence[float],
                gas_phase: bool = False) -> str:
    """Arquivo de entrada que percorre o caminho inteiro.

    Cada molalidade produz DOIS blocos e portanto duas linhas de saida: a
    salmoura sozinha e a mesma salmoura equilibrada com CO2. A separacao e
    deliberada. A fracao volumetrica do sal e uma propriedade da salmoura, e
    misturar o volume do CO2 dissolvido nela tornaria `omega` dependente da
    saturacao de gas.

    `gas_phase` troca `EQUILIBRIUM_PHASES` por um `GAS_PHASE` a pressao fixa.
    As duas formulacoes devem coincidir; ver o caso-teste da convencao.
    """
    modelo = _BLOCO_GAS if gas_phase else _BLOCO
    partes = [_CABECALHO.format(cabecalho="  ".join(COLUNAS))]
    for m in molalities:
        sais = "" if m <= 0.0 else f" Na        {m:.6f}\n Cl        {m:.6f}\n"
        partes.append(modelo.format(t=conditions.temperature_c,
                                    p=conditions.pressure_bar,
                                    sais=sais, logp=conditions.log_p_co2))
    return "".join(partes)


def _run(conditions: Conditions, molalities: Sequence[float],
         gas_phase: bool = False) -> List[Dict[str, float]]:
    """Roda o caminho e devolve uma lista de dicionarios por molalidade."""
    require()
    import phreeqpython

    pp = phreeqpython.PhreeqPython(database=conditions.database)
    pp.ip.run_string(build_input(conditions, molalities, gas_phase))
    erro = pp.ip.get_error_string()
    if erro.strip():
        raise RuntimeError(f"PHREEQC: {erro.strip()[:500]}")
    bruto = pp.ip.get_selected_output_array()
    linhas = bruto[1:]                       # a primeira e o cabecalho
    esperado = 2 * len(molalities)
    if len(linhas) != esperado:
        raise RuntimeError(f"PHREEQC devolveu {len(linhas)} linhas, "
                           f"esperava {esperado}")

    saida = []
    for i, m in enumerate(molalities):
        seca = dict(zip(COLUNAS, linhas[2 * i]))
        com_co2 = dict(zip(COLUNAS, linhas[2 * i + 1]))
        saida.append({"molality": m, "seca": seca, "co2": com_co2})
    return saida


def co2_solubility(conditions: Conditions, molalities: Sequence[float],
                   gas_phase: bool = False) -> Tuple[float, ...]:
    """Solubilidade do CO2 em mol/kgw nas molalidades de NaCl pedidas."""
    return tuple(reg["co2"]["c_tot"]
                 for reg in _run(conditions, tuple(molalities), gas_phase))


# ---------------------------------------------------------------------------
# Construcao da tabela
# ---------------------------------------------------------------------------
def build_path(conditions: Optional[Conditions] = None,
               molalities: Optional[Sequence[float]] = None) -> BrinePath:
    """Percorre o caminho de evaporacao e devolve a tabela completa."""
    c = conditions or Conditions()
    grade = tuple(molalities) if molalities else default_molality_grid()
    if grade[0] != 0.0:
        raise ValueError("a grade precisa comecar em agua pura (m = 0)")

    cru = _run(c, grade)
    solvente = cru[0]["seca"]
    v_solvente = solvente["vol"] * 1000.0        # L -> cm3, por kg de agua

    pontos = tuple(_ponto(reg, v_solvente) for reg in cru)
    saturacao = _saturation_point(c, pontos)

    proveniencia = _provenance(c, grade)
    return BrinePath(conditions=c, solvent_density=solvente["rho"],
                     solvent_volume=v_solvente, points=pontos,
                     saturation=saturacao, provenance=proveniencia)


def _ponto(registro: Dict[str, Any], v_solvente: float) -> BrinePoint:
    """Converte um par de linhas do PHREEQC num ponto do caminho."""
    m = registro["molality"]
    seca, com_co2 = registro["seca"], registro["co2"]

    vol = SoluteVolume(molality=m, molar_mass=M_NACL,
                       solution_density=seca["rho"],
                       solvent_volume=v_solvente)
    # o CO2 entra como INCREMENTO de volume sobre a mesma salmoura, o que da
    # o volume molar aparente do CO2(aq) pelo proprio modelo do PHREEQC
    dv = (com_co2["vol"] - seca["vol"]) * 1000.0
    return BrinePoint(
        molality=m,
        mass_fraction=vol.mass_fraction,
        volume_fraction=vol.volume_fraction if m > 0.0 else 0.0,
        density=seca["rho"],
        apparent_molar_volume=vol.apparent_molar_volume,
        water_activity=seca["aw"],
        si_halite=seca["si_halite"],
        co2_molality=com_co2["c_tot"],
        co2_volume_fraction=dv / (com_co2["vol"] * 1000.0),
        ph=com_co2["ph"],
    )


def _saturation_point(conditions: Conditions,
                      pontos: Sequence[BrinePoint]) -> BrinePoint:
    """Molalidade em que SI(halita) = 0, por bissecao no proprio PHREEQC.

    Interpolar o SI da grade daria quase o mesmo numero, mas este ponto e o
    que fixa `c_s` e vale resolve-lo diretamente.
    """
    saturados = [p for p in pontos if p.si_halite > 0.0]
    if not saturados:
        raise RuntimeError("a grade de molalidades nao alcanca a saturacao; "
                           "aumente m_max")
    lo = max(p.molality for p in pontos if p.si_halite <= 0.0)
    hi = min(p.molality for p in saturados)

    for _ in range(40):
        meio = 0.5 * (lo + hi)
        si = _run(conditions, (0.0, meio))[1]["seca"]["si_halite"]
        if abs(hi - lo) < 1.0e-6:
            break
        if si < 0.0:
            lo = meio
        else:
            hi = meio

    m_sat = 0.5 * (lo + hi)
    cru = _run(conditions, (0.0, m_sat))
    v_solvente = cru[0]["seca"]["vol"] * 1000.0
    return _ponto(cru[1], v_solvente)


def _provenance(conditions: Conditions,
                grade: Sequence[float]) -> Dict[str, Any]:
    import phreeqpython

    try:
        versao_ip = phreeqpython.PhreeqPython(
            database=conditions.database).ip.get_version_string()
    except Exception:                                     # pragma: no cover
        versao_ip = "desconhecida"
    return {
        "gerado_em": datetime.datetime.now().isoformat(timespec="seconds"),
        "comando": "python -m saltfines chemistry --refresh",
        "iphreeqc": versao_ip,
        "phreeqpython": getattr(phreeqpython, "__version__", "desconhecida"),
        "database": conditions.database,
        "log10_p_co2_bar": conditions.log_p_co2,
        "fugacidade_co2_bar": conditions.fugacity_co2,
        "fugacidade": "aplicada internamente pelo PHREEQC 3 (Peng-Robinson); "
                      "o alvo informado e a pressao parcial",
        "n_pontos": len(grade),
        "m_max": max(grade),
    }


def refresh(conditions: Optional[Conditions] = None,
            molalities: Optional[Sequence[float]] = None) -> Tuple[BrinePath, str]:
    """Regenera a tabela versionada e devolve (tabela, caminho gravado)."""
    c = conditions or Conditions()
    caminho = BrinePath.reference_path(c)
    tabela = build_path(c, molalities)
    tabela.to_json(caminho)
    return tabela, str(caminho)
