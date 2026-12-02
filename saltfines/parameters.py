"""Model parameters.

A single immutable dataclass gathers everything that describes a case. It is
the boundary between the user and the model: nothing else is configurable,
and no physical constant is hard-coded in the other modules.

`__post_init__` validates the combinations that would produce an ill-posed
problem (equilibrium fractions summing to more than one, porosity outside
(0,1), zero relaxation times). Failing at construction is far cheaper than
discovering the error after hours of an ANOVA campaign.
"""

import json
from dataclasses import asdict, dataclass, fields, replace
from types import MappingProxyType
from typing import Any, Dict, Mapping

# Equilibrium constants of the previous default case (until 16/10/2026):
# Table 1 of the CILAMCE paper and base case of the dissertation
# (resultados_v3). `omega_0` and `c_s` are MASS fractions (26 wt% for `c_s`)
# where the equations require volume, and `c_g`, `c_w` and `c_e` are lumped
# values, 6, 51 and 13 times the PHREEQC ones. The other fields did not change
# in the switch, so `Params.legado()` reconstructs the previous case exactly
# (`exemplos/caso_legado.json`).
LEGADO: Mapping[str, float] = MappingProxyType({
    "c_g": 0.16,
    "c_w": 0.08,
    "c_s": 0.26,
    "omega_0": 0.13,
    "c_e": 0.015,
})

# Horizon and sampling interval of the default case, in pore volumes injected.
# With the physical `c_w` the dry zone only develops after a few PVI (see the
# `Params` docstring). The legacy case used 0.35 and 0.02.
PVI_PADRAO = 10.0
AMOSTRAGEM_PADRAO = 0.25


@dataclass(frozen=True)
class Params:
    """Default case, thermodynamically consistent (since 16/10/2026).

    The five equilibrium constants come from PHREEQC 3.8.6 (`pitzer.dat`) at
    a single state, 50 C, 150 atm and NaCl 2.5568 mol/kgw (13 % by mass), and
    each one is on the volume basis in which the equations use it:

    * `omega_0`: halite CRYSTAL volume per volume of CO2-FREE brine, the
      aquifer before injection;
    * `c_s`: crystal volume per volume of CO2-SATURATED brine, at the halite
      saturation point (m_sat = 6.191 mol/kgw with CO2). The mixed basis is
      deliberate: the model dilutes the salinity by
      (1 - c_w - c_g)/(1 - c_w) when CO2 dissolves, and halite precipitates
      where the brine is already saturated with CO2. With the mixed pair, the
      onset of crystallization matches PHREEQC to 2e-5; with a CO2-free
      `c_s`, it is off by 2.4 %;
    * `c_g`: dissolved CO2, as an apparent swelling of the brine;
    * `c_w`: water in the gas, y_H2O V_w / V_m relative to the aquifer brine;
    * `c_e`: excess Ca from calcite over the formation water,
      (Ca_eq - Ca_form) V_cal / V_b, in mineral volume per brine volume, with
      `gamma_diss` read as the carbonate fraction of the rock (author's
      decision of 09/10/2026).

    The values are those of test V01 of the validation against PHREEQC
    (`V01_ancoras/resultados/ancoras.json`, pitzer set at 150 atm); the
    rationale for the case is in `caso_consistente/PROPOSTA.md`, in the
    validation material. What is not thermodynamic (relative permeabilities,
    kinetics, fines and damage) was kept as in the previous case, and the
    `beta_*` remain provisional.

    With the physical `c_w` drying is slow: the dry front advances about 0.3
    length units (0.3 % of the domain) per pore volume injected, against
    about 14 in the previous case. That is why the horizon of the default
    case (`caso_base.json`, `saltfines run`) is 10 PVI, and no longer 0.35:
    the dry zone reaches x ~ 3, or 30 cells.

    The previous case is still available, exactly, as `Params.legado()`.

    Unit conventions, valid throughout the package:

    * the equations treat all fractions as VOLUMETRIC, including `omega_0`
      and `c_s`. In the legacy case they came from the source as MASS
      fractions, which inflates the deposited salt by a factor of about two;
      `python -m saltfines chemistry` audits those constants;
    * `sigma_*` and `beta_*` refer to the TOTAL (bulk) rock volume, not the
      pore volume;
    * lengths, times and velocity are dimensionless and mutually consistent
      (`u_darcy = 1`, `domain_length = 100`), so that one time unit
      corresponds to `u/(phi0 L) = 1/30` pore volumes injected.
    """

    # ---- domain and discretization -----------------------------------------
    domain_length: float = 100.0    # L
    mesh_cells: int = 1000          # dx = 0.1
    dt_init: float = 5.0e-3         # initial step; the controller adjusts it
    dt_min: float = 1.0e-7
    dt_max: float = 2.0e-2          # CFL ~0.7 with 1000 cells. Larger caps
                                    #   are not cheaper: Newton spends in
                                    #   iterations what is saved in steps.

    # ---- petrophysics and fluids -------------------------------------------
    porosidade: float = 0.30        # phi0
    visc_gas: float = 0.014         # mu_g
    visc_water: float = 0.55        # mu_l
    u_darcy: float = 1.0            # u, constant and in the +x direction

    # ---- gas-brine equilibrium (PHREEQC, 50 C, 150 atm; see docstring) -----
    # Full V01 values (`ancoras.json`, keys in parentheses), not rounded, so
    # that each one is traceable, bit for bit, to PHREEQC. The agreement of
    # the crystallization onset (2e-5) does not depend on this.
    c_g: float = 0.02630219901331243        # dissolved CO2, apparent (c_g_ap)
    c_w: float = 0.0015587918200960975      # water in the gas (c_w_vol_m0)
    c_s: float = 0.1441043664854804         # solubility, with CO2 (c_s_cr_co2)
    omega_0: float = 0.06513456988788671    # aquifer, CO2-free (omega0_cr)

    # ---- Brooks-Corey (Kamyabi et al., Tab. 1) -----------------------------
    s_gr: float = 0.0
    s_wr: float = 0.558
    n_g: float = 3.2
    n_w: float = 2.9
    krg_max: float = 0.3319
    krw_max: float = 1.0

    # ---- salt kinetics -----------------------------------------------------
    tau_salt: float = 0.2           # crystallization/redissolution relaxation
    lambda_salt: float = 0.5        # filtration coefficient of crystals [1/L]
    tau_strand: float = 0.05        # suspended crystals strand at dry-out
    sl_film: float = 0.02           # S_l below which no liquid carrier is left
    chi_gas_salt: float = 0.0       # crystal drag by the gas (0 = water only)
    use_stranding: bool = True      # suspended crystals strand at dry-out

    # ---- fines -------------------------------------------------------------
    sigma_ai: float = 0.04          # inventory of attached fines, N(0)
    b_mrf: float = 1.0              # MRF exponent: N_eq = sigma_ai (1 - s^B)
    tau_men: float = 0.1            # meniscus detachment
    use_meniscus: bool = True
    lambda_fines: float = 0.5       # filtration coefficient of fines [1/L]
    b_lambda: float = 5.0           # amplification of lambda by retained solid
    chi_gas_fines: float = 1.0      # fines drag by the gas (Amir et al.)

    # ---- mineral dissolution (Wang et al., 2022) ---------------------------
    c_e: float = 0.0011719917970174425      # dissolved mineral per brine
                                            #   volume (c_e_dCa_calcite_si-1.0)
    gamma_diss: float = 0.042       # solute per volume of dissolved rock
                                    #   (carbonate fraction of the rock)
    alpha_diss: float = 0.075       # fines per volume of dissolved rock
    eps_diss: float = 15.0          # characteristic reaction time
    phi_max_ratio: float = 1.05     # phi_max = ratio * phi0
    phi_min_ratio: float = 0.20     # phi_min = ratio * phi0

    # ---- damage (provisional values, pending core-flood) ------------------
    beta_a: float = 1000.0          # damage by retained salt
    beta_f: float = 500.0           # damage by retained fines
    n_kc: float = 3.0               # Kozeny-Carman exponent
    use_kozeny_carman: bool = True  # damage by porosity loss (KC)
    gas_damage_split: float = 0.0   # chi_d: GAS-SELECTIVE damage fraction.
                                    #   0 = all in the absolute permeability
                                    #       (deep-bed filtration closure)
                                    #   1 = all in krg (Kamyabi)
                                    #   The exponents sum to 1, so the
                                    #   resistance seen by the gas does not
                                    #   depend on chi_d: no double counting.

    # ---- skin geometry (Rosa et al., section 3.5) --------------------------
    r_w: float = 0.1                # well radius
    r_skin: float = 10.0            # radius represented by the 1D domain
    r_e: float = 500.0              # drainage radius

    # ---- injection --------------------------------------------------------
    c_inlet: float = 1.0            # pure, dry CO2
    use_pressure_control: bool = False  # rate limited by well pressure:
                                    #   u(t) = min(u_darcy, u_darcy Pi / RD_ap)
                                    #   (see `Model._update_flow`). When off,
                                    #   the rate is imposed, as it always was.
    pressure_ceiling: float = 2.0   # Pi: ceiling of the well overpressure,
                                    #   in multiples of the initial
                                    #   overpressure at the nominal rate
                                    #   u_darcy. Site dependent: (alfa p_frac
                                    #   - p_med) / (p_w - p_med) at the start
                                    #   of injection. Only read when the
                                    #   switch is on.

    # ---- numerical safeguards ----------------------------------------------
    s_min: float = 1.0e-3           # saturation floor in the carriers
    q_floor: float = 1.0e-3         # floor of fluid-filled pore fraction
    tiny: float = 1.0e-12

    # ------------------------------------------------------------ validation
    def __post_init__(self):
        def exigir(cond: bool, msg: str):
            if not cond:
                raise ValueError(f"invalid Params: {msg}")

        exigir(0.0 < self.porosidade < 1.0, "porosidade outside (0, 1)")
        exigir(self.mesh_cells >= 2, "mesh_cells < 2")
        exigir(self.domain_length > 0.0, "domain_length <= 0")
        exigir(0.0 < self.dt_min <= self.dt_max, "empty dt range")
        exigir(self.c_g + self.c_w < 1.0,
               "c_g + c_w >= 1: no volume left for the two-phase flash")
        exigir(0.0 <= self.omega_0 <= self.c_s,
               "initial salinity above solubility")
        exigir(self.s_gr + self.s_wr < 1.0, "residual saturations sum to >= 1")
        exigir(min(self.tau_salt, self.tau_strand, self.tau_men,
                   self.eps_diss) > 0.0, "non-positive relaxation time")
        exigir(0.0 <= self.gas_damage_split <= 1.0,
               "gas_damage_split outside [0, 1]")
        exigir(0.0 < self.phi_min_ratio < 1.0 < self.phi_max_ratio,
               "phi_min_ratio < 1 < phi_max_ratio not satisfied")
        exigir(self.pressure_ceiling > 0.0, "pressure_ceiling <= 0")
        exigir(not self.use_pressure_control or self.u_darcy > 0.0,
               "use_pressure_control requires u_darcy > 0 (nominal rate)")

    # --------------------------------------------------------- conveniences
    @property
    def phi_max(self) -> float:
        """Porosity ceiling of dissolution."""
        return self.phi_max_ratio * self.porosidade

    @property
    def phi_min(self) -> float:
        """Porosity floor of pore closure."""
        return self.phi_min_ratio * self.porosidade

    @property
    def pvi_scale(self) -> float:
        """Conversion factor time -> pore volumes injected.

        It is the factor at the NOMINAL rate `u_darcy`. With
        `use_pressure_control` the rate varies in time and the PVI is no
        longer proportional to t: use `Model.pvi`, which accumulates the
        integral of u dt.
        """
        return self.u_darcy / (self.porosidade * self.domain_length)

    @property
    def dx(self) -> float:
        return self.domain_length / self.mesh_cells

    def replace(self, **overrides) -> "Params":
        """Copy with changes (revalidated)."""
        return replace(self, **overrides)

    @classmethod
    def legado(cls, **overrides) -> "Params":
        """The previous default case, with `overrides` on top.

        It reproduces the published results (CILAMCE paper, dissertation,
        `resultados_v3`) and is the basis of the scenario catalogue, of the
        numerical verification and of the tests that run simulations: with
        `c_w = 0.08` the dry zone forms within fractions of a PVI, and each
        mechanism shows up in seconds.
        """
        return cls(**{**LEGADO, **overrides})

    # ------------------------------------------------------ serialization
    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    def to_json(self, path) -> None:
        """Save the case next to the results: no reproduction without it."""
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, indent=2, ensure_ascii=False,
                      sort_keys=True)

    @classmethod
    def from_json(cls, path, **overrides) -> "Params":
        """Read a subset of parameters and return the updated base case.

        Accepts three file forms: a full dump from `to_json`; an offline
        PHREEQC calibration (`saltfines chemistry --calibration`, which
        carries only omega_0, c_s and c_g, converted from the legacy case:
        on top of the default case it yields a hybrid, with c_s on the
        CO2-free basis); and a black-box case (`saltfines template`),
        recognized by the `parametros` key, whose groups are flattened.
        Whatever the file does not carry comes from the default case. Outside
        the black-box case, unknown keys are deliberately ignored.
        """
        with open(path, encoding="utf-8-sig") as fh:
            data = json.load(fh)
        if isinstance(data, dict) and isinstance(data.get("parametros"), dict):
            from .blackbox import flatten_parameters   # avoids an import cycle

            data = flatten_parameters(data["parametros"])
        conhecidos = {f.name for f in fields(cls)}
        return cls(**{k: v for k, v in {**data, **overrides}.items()
                      if k in conhecidos})


def default_constants() -> Dict[str, Any]:
    """Base values in UPPERCASE.

    The ANOVA drivers read the base case via `getattr(modulo, "POROSIDADE")`.
    This function exists so that this convention remains valid without
    scattering module constants across the package.
    """
    return {f.name.upper(): f.default for f in fields(Params)}
