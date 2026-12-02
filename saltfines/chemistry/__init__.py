"""Hydrogeochemical calibration of the model's equilibrium constants.

Architecture: offline table, not PHREEQC in the loop
----------------------------------------------------
PHREEQC runs ONCE, offline, and writes a versioned table. The transport model
reads constants from that table and never calls PHREEQC. The alternative
(coupling per time step, as PHAST does) would break the monolithic semismooth
Newton and the machine-precision conservation that the tests guarantee, in
exchange for a generality this problem does not use: there is a single initial
brine, and evaporation is a one-parameter path.

Organization
------------
    units       mass / molality / volume conversion, and Peng-Robinson
    brine       the tabulated evaporation path, with provenance
    phreeqc     optional backend that GENERATES the table (not used in production)
    audit       unit audit of the `Params` constants
    benchmarks  test cases of the calibration

Usage
-----
    from saltfines.chemistry import unit_audit

    a = unit_audit()
    a.by_name("c_s").inferred_basis          # 'massica'
    a.salt_inventory_factor                  # 2.12
    a.corrected_params()                     # Params in the declared convention

Or from the command line:

    python -m saltfines chemistry
    python -m saltfines chemistry --calibration calib.json
    python -m saltfines chemistry --refresh        # requires phreeqpython
    python -m saltfines chemistry --benchmarks     # requires phreeqpython

Optional dependency
-------------------
Only `phreeqc.py` and `benchmarks.py` import `phreeqpython`, and only to
REGENERATE the table or run the test cases. The audit, the tests and the model
work from the versioned JSON, without PHREEQC installed.

    pip install phreeqpython

References
----------
Nordstrom and Campbell (2014), Modeling Low-Temperature Geochemical Processes,
    Treatise on Geochemistry 2nd ed., vol. 7, pp. 27-68. Gives the division
    between what to assume at equilibrium and what to treat as kinetic
    (Fig. 4), the choice of Pitzer for brine (sec. 7.2.5) and the insistence
    on test cases (sec. 7.2.8.9).
Appelo, Parkhurst and Post (2014), Geochim. Cosmochim. Acta 125, 49-67.
    Reactions with minerals and gases such as CO2 at high pressure and
    temperature, which is what makes PHREEQC 3 usable at storage conditions.
Appelo (2015), Applied Geochemistry 55, 62-71. Volume and density model of
    saline solutions, the basis of the mass-volume conversion.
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
