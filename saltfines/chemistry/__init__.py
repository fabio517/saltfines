"""Calibracao hidrogeoquimica das constantes de equilibrio do modelo.

Arquitetura: tabela offline, nao PHREEQC no laco
------------------------------------------------
O PHREEQC roda UMA vez, offline, e grava uma tabela versionada. O modelo de
transporte le constantes dessa tabela e nunca chama o PHREEQC. A alternativa
(acoplar por passo de tempo, como faz o PHAST) quebraria o Newton semisuave
monolitico e a conservacao na precisao da maquina que os testes garantem, em
troca de uma generalidade que este problema nao usa: ha uma unica salmoura
inicial, e a evaporacao e um caminho de um parametro.

Organizacao
-----------
    units       conversao massa / molalidade / volume, e Peng-Robinson
    brine       o caminho de evaporacao tabelado, com proveniencia
    phreeqc     backend opcional que GERA a tabela (nao usado em producao)
    audit       auditoria de unidades das constantes de `Params`
    benchmarks  casos-teste da calibracao

Uso
---
    from saltfines.chemistry import unit_audit

    a = unit_audit()
    a.by_name("c_s").inferred_basis          # 'massica'
    a.salt_inventory_factor                  # 2.12
    a.corrected_params()                     # Params na convencao declarada

Ou pela linha de comando:

    python -m saltfines chemistry
    python -m saltfines chemistry --calibration calib.json
    python -m saltfines chemistry --refresh        # requer phreeqpython
    python -m saltfines chemistry --benchmarks     # requer phreeqpython

Dependencia opcional
--------------------
Somente `phreeqc.py` e `benchmarks.py` importam o `phreeqpython`, e so para
REGENERAR a tabela ou rodar os casos-teste. A auditoria, os testes e o modelo
funcionam a partir do JSON versionado, sem o PHREEQC instalado.

    pip install phreeqpython

Referencias
-----------
Nordstrom e Campbell (2014), Modeling Low-Temperature Geochemical Processes,
    Treatise on Geochemistry 2a ed., vol. 7, pp. 27-68. Da a divisao entre o
    que assumir em equilibrio e o que tratar como cinetico (Fig. 4), a escolha
    de Pitzer para salmoura (sec. 7.2.5) e a insistencia em casos-teste
    (sec. 7.2.8.9).
Appelo, Parkhurst e Post (2014), Geochim. Cosmochim. Acta 125, 49-67. Reacoes
    com minerais e gases como o CO2 a alta pressao e temperatura, que e o que
    torna o PHREEQC 3 utilizavel nas condicoes de armazenamento.
Appelo (2015), Applied Geochemistry 55, 62-71. Modelo de volume e densidade
    das solucoes salinas, base da conversao massa-volume.
"""

from .audit import Finding, UnitAudit, unit_audit, write_calibration
from .brine import BrinePath, BrinePoint, Conditions
from .units import (M_CO2, M_H2O, M_NACL, RHO_HALITA, SoluteVolume, V_HALITA,
                    crystal_volume_ratio, log10_fugacity_co2,
                    mass_fraction_from_molality, molality_from_mass_fraction,
                    peng_robinson_fugacity_coefficient)

__all__ = [
    "unit_audit", "UnitAudit", "Finding", "write_calibration",
    "BrinePath", "BrinePoint", "Conditions",
    "SoluteVolume", "crystal_volume_ratio",
    "molality_from_mass_fraction", "mass_fraction_from_molality",
    "peng_robinson_fugacity_coefficient", "log10_fugacity_co2",
    "M_NACL", "M_H2O", "M_CO2", "RHO_HALITA", "V_HALITA",
]
