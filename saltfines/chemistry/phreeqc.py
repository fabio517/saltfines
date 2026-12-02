"""Generation of the brine table by PHREEQC.

This is the ONLY module of the package that imports PHREEQC, and it is never
called during a simulation. It runs offline, writes the versioned table of
`brine.py` and leaves the stage. `phreeqpython` is therefore an optional
dependency: whoever only wants to run the model does not need it.

Modelling choices, and why
--------------------------
DATABASE. `pitzer.dat` by default. Nordstrom and Campbell (2014), section
7.2.5, reproduce the comparison by Grenthe et al. (1997), whose conclusion (v)
is that the Pitzer formalism is preferred for brines of high ionic strength.
Ours goes up to 6 molal, far beyond the validity of extended Debye-Huckel.
`phreeqc.dat` remains available for the test case that MEASURES this
difference.

FUGACITY. At 50 C and 150 bar the CO2 fugacity coefficient is of order 0.48,
i.e. treating CO2 as an ideal gas would get the solubility wrong by a factor
of two. Rosenqvist et al. (2012), cited in section 7.2.8.9, attribute the
improved agreement between codes to this correction. The delicate point is
that PHREEQC 3 ALREADY applies this correction: the target of
`EQUILIBRIUM_PHASES CO2(g)` is the log10 of the PARTIAL PRESSURE, not of the
fugacity. Passing the corrected fugacity underestimates the solubility by
about 40%. That was exactly the error the first version of this module made,
and the test case `benchmarks.fugacity_convention` is what catches it.

ONE CALL, NOT SEVENTY. The whole path is assembled as a single input file
with a `USER_PUNCH`, which avoids the cost of reinitializing the interpreter
at each point.

WHAT PHREEQC DOES NOT SOLVE. The water content of the CO2-rich phase (`c_w`
in the model) requires a mutual-solubility model with an equation of state
for the non-aqueous phase, which PHREEQC does not have. That value enters the
audit marked as external, with the reference stated explicitly, instead of
being fabricated here.
"""

import datetime
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .brine import (BrinePath, BrinePoint, Conditions, default_molality_grid)
from .units import M_NACL, SoluteVolume

# USER_PUNCH columns, in the order they are printed.
COLUNAS = ("mu", "aw", "rho", "vol", "si_halite", "c_tot", "ph")


def available() -> bool:
    """Is PHREEQC installed?"""
    try:
        import phreeqpython  # noqa: F401
    except ImportError:
        return False
    return True


def require() -> None:
    if not available():
        raise ImportError(
            "phreeqpython not found. It is optional and only needed to "
            "REGENERATE the reference tables.\n"
            "    pip install phreeqpython")


# ---------------------------------------------------------------------------
# Input assembly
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

# Same thing via GAS_PHASE at fixed pressure. It is not used in production; it
# exists for the test case that checks the fugacity convention.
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
    """Input file that traverses the whole path.

    Each molality produces TWO blocks and therefore two output rows: the brine
    alone and the same brine equilibrated with CO2. The separation is
    deliberate. The salt volume fraction is a property of the brine, and
    mixing the volume of dissolved CO2 into it would make `omega` depend on
    the gas saturation.

    `gas_phase` replaces `EQUILIBRIUM_PHASES` with a `GAS_PHASE` at fixed
    pressure. The two formulations must coincide; see the convention test
    case.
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
    """Runs the path and returns a list of dictionaries, one per molality."""
    require()
    import phreeqpython

    pp = phreeqpython.PhreeqPython(database=conditions.database)
    pp.ip.run_string(build_input(conditions, molalities, gas_phase))
    erro = pp.ip.get_error_string()
    if erro.strip():
        raise RuntimeError(f"PHREEQC: {erro.strip()[:500]}")
    bruto = pp.ip.get_selected_output_array()
    linhas = bruto[1:]                       # the first one is the header
    esperado = 2 * len(molalities)
    if len(linhas) != esperado:
        raise RuntimeError(f"PHREEQC returned {len(linhas)} rows, "
                           f"expected {esperado}")

    saida = []
    for i, m in enumerate(molalities):
        seca = dict(zip(COLUNAS, linhas[2 * i]))
        com_co2 = dict(zip(COLUNAS, linhas[2 * i + 1]))
        saida.append({"molality": m, "seca": seca, "co2": com_co2})
    return saida


def co2_solubility(conditions: Conditions, molalities: Sequence[float],
                   gas_phase: bool = False) -> Tuple[float, ...]:
    """CO2 solubility in mol/kgw at the requested NaCl molalities."""
    return tuple(reg["co2"]["c_tot"]
                 for reg in _run(conditions, tuple(molalities), gas_phase))


# ---------------------------------------------------------------------------
# Table construction
# ---------------------------------------------------------------------------
def build_path(conditions: Optional[Conditions] = None,
               molalities: Optional[Sequence[float]] = None) -> BrinePath:
    """Traverses the evaporation path and returns the complete table."""
    c = conditions or Conditions()
    grade = tuple(molalities) if molalities else default_molality_grid()
    if grade[0] != 0.0:
        raise ValueError("the grid must start at pure water (m = 0)")

    cru = _run(c, grade)
    solvente = cru[0]["seca"]
    v_solvente = solvente["vol"] * 1000.0        # L -> cm3, per kg of water

    pontos = tuple(_ponto(reg, v_solvente) for reg in cru)
    saturacao = _saturation_point(c, pontos)

    proveniencia = _provenance(c, grade)
    return BrinePath(conditions=c, solvent_density=solvente["rho"],
                     solvent_volume=v_solvente, points=pontos,
                     saturation=saturacao, provenance=proveniencia)


def _ponto(registro: Dict[str, Any], v_solvente: float) -> BrinePoint:
    """Converts a pair of PHREEQC rows into a point of the path."""
    m = registro["molality"]
    seca, com_co2 = registro["seca"], registro["co2"]

    vol = SoluteVolume(molality=m, molar_mass=M_NACL,
                       solution_density=seca["rho"],
                       solvent_volume=v_solvente)
    # CO2 enters as a volume INCREMENT over the same brine, which gives the
    # apparent molar volume of CO2(aq) from PHREEQC's own model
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
    """Molality at which SI(halite) = 0, by bisection in PHREEQC itself.

    Interpolating the SI of the grid would give almost the same number, but
    this point is what fixes `c_s` and it is worth solving it directly.
    """
    saturados = [p for p in pontos if p.si_halite > 0.0]
    if not saturados:
        raise RuntimeError("the molality grid does not reach saturation; "
                           "increase m_max")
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
    """Regenerates the versioned table and returns (table, written path)."""
    c = conditions or Conditions()
    caminho = BrinePath.reference_path(c)
    tabela = build_path(c, molalities)
    tabela.to_json(caminho)
    return tabela, str(caminho)
