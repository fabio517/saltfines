"""Analise M3: pontos-chave do cenario saltfines com PHREEQC 3.8.6 e fechamentos fisicos.

Le ../saida/m3_pqi_resultados.json (gerado por rodar_pqi_m3.py) e o JSON versionado
do saltfines. Imprime a aritmetica e grava ../saida/m3_analise.json.
"""
import json, math, os
from saltfines.chemistry.brine import BrinePath, Conditions
from saltfines.chemistry.units import (M_NACL, M_H2O, M_CO2, V_HALITA, RHO_HALITA,
                                       molality_from_mass_fraction, mass_fraction_from_molality,
                                       peng_robinson_fugacity_coefficient, R_GAS)

AQUI = os.path.dirname(os.path.abspath(__file__))
S = os.path.join(AQUI, "..", "saida")
R = json.load(open(os.path.join(S, "m3_pqi_resultados.json")))
OUT = {}
M0, MS = 2.5568, 6.3179


def rel(a, b):
    return (a - b) / b


def par(nome, i):                     # (seca, molhada) da i-esima molalidade
    return R[nome][2 * i], R[nome][2 * i + 1]


# ---------- 1. caminho CO2 / volume / a_w, cenario saltfines ------------------------------
pt = {}
for db in ("pitzer", "phreeqc"):
    for ptag in ("150p00", "148p04"):
        n = f"m3_01_co2_{db}_50C_{ptag}atm"
        d = {}
        v_solv = par(n, 0)[0]["vol"] * 1000.0            # cm3 por kgw de agua pura
        for i, m in enumerate((0.0, M0, MS)):
            sec, mol = par(n, i)
            v_sec, v_mol = sec["vol"] * 1000.0, mol["vol"] * 1000.0
            w = m * M_NACL / (1000 + m * M_NACL)
            vap = (v_sec - v_solv) / m if m > 0 else float("nan")
            d[str(m)] = dict(
                m=m, w=w, aw_seca=sec["aw"], aw_co2=mol["aw"], rho_seca=sec["rho"], rho_co2=mol["rho"],
                vol_seca_cm3_kgw=v_sec, vol_co2_cm3_kgw=v_mol, V_ap_NaCl=vap,
                co2_mol_kgw=mol["c4"], ph=mol["ph"], si_halite_co2=mol["si_halite"],
                dV_co2_cm3_kgw=v_mol - v_sec,
                Vap_CO2=(v_mol - v_sec) / mol["c4"],
                c_g_app_vol_co2=(v_mol - v_sec) / v_mol,       # convencao do audit (aparente)
                c_g_app_vol_seca=(v_mol - v_sec) / v_sec,
                c_g_massa=mol["c4"] * M_CO2 / (1000 + mol["c4"] * M_CO2),
                omega_cristal_seca=m * V_HALITA / v_sec if m > 0 else 0.0,
                omega_cristal_co2=m * V_HALITA / v_mol if m > 0 else 0.0,
                omega_aparente_seca=m * vap / v_sec if m > 0 else 0.0,
            )
        pt[f"{db}_{ptag}"] = d
OUT["caminho"] = pt

# ---------- 2. JSON versionado vs CLI (pontos-chave, pitzer 150 atm) -----------------------
tab = BrinePath.load()
cmp = {}
for m in (0.0, M0, MS):
    j = tab.at_molality(m)
    c = pt["pitzer_150p00"][str(m)]
    cmp[str(m)] = dict(
        co2=(c["co2_mol_kgw"], j.co2_molality, rel(c["co2_mol_kgw"], j.co2_molality)),
        aw=(c["aw_seca"], j.water_activity, rel(c["aw_seca"], j.water_activity)),
        rho=(c["rho_seca"], j.density, rel(c["rho_seca"], j.density)),
        c_g=(c["c_g_app_vol_co2"], j.co2_volume_fraction, rel(c["c_g_app_vol_co2"], j.co2_volume_fraction)),
        omega_ap=(c["omega_aparente_seca"], j.volume_fraction, rel(c["omega_aparente_seca"], j.volume_fraction) if j.volume_fraction else None),
        ph=(c["ph"], j.ph, c["ph"] - j.ph),
    )
OUT["cli_vs_json"] = cmp
sat = tab.saturation
OUT["json_saturacao"] = dict(m=sat.molality, w=sat.mass_fraction, omega_ap=sat.volume_fraction,
                             omega_cristal=sat.crystal_fraction, rho=sat.density, Vap=sat.apparent_molar_volume,
                             aw=sat.water_activity, co2=sat.co2_molality, c_g=sat.co2_volume_fraction, ph=sat.ph)
ini = tab.at_mass_fraction(0.13)
OUT["json_inicial"] = dict(m=ini.molality, w=0.13, omega_ap=ini.volume_fraction,
                           omega_cristal=ini.crystal_fraction, rho=ini.density, Vap=ini.apparent_molar_volume,
                           aw=ini.water_activity, co2=ini.co2_molality, c_g=ini.co2_volume_fraction, ph=ini.ph)

# ---------- 3. halita -------------------------------------------------------------------------
hal = {}
for f in R:
    if f.startswith("m3_02_"):
        r = R[f][1]
        m = r["na"]
        w = m * M_NACL / (1000 + m * M_NACL)
        v = r["vol"] * 1000.0
        hal[f[6:]] = dict(m_sat=m, w_sat=w, aw=r["aw"], rho=r["rho"], vol_cm3_kgw=v,
                          c_s_cristal=m * V_HALITA / v, c_s_cristal_Vm27p1=m * 27.1 / v,
                          c4=r["c4"], ph=r["ph"], mw=r["mw"])
OUT["halita"] = hal

# ---------- 4. fase gas umida -------------------------------------------------------------------
gas = {}
for db in ("pitzer", "phreeqc"):
    for ptag in ("150p00", "148p04"):
        n = f"m3_03_gas_umido_{db}_50C_{ptag}atm"
        for i, m in enumerate((0.0, M0, MS)):
            r = par(n, i)[1]
            y = r["n_h2og"] / (r["n_h2og"] + r["n_co2g"])
            vm = r["gas_vm"]
            Vw_liq = M_H2O / par(n, 0)[0]["rho"]       # cm3/mol da agua liquida, rho do PHREEQC a T,P
            gas[f"{db}_{ptag}_m{m}"] = dict(
                m=m, y_H2O=y, g_H2O_por_kg_CO2=1000 * y * M_H2O / ((1 - y) * M_CO2),
                w_H2O_massa=y * M_H2O / (y * M_H2O + (1 - y) * M_CO2),
                gas_Vm_cm3_mol=vm, rho_gas_g_cm3=(y * M_H2O + (1 - y) * M_CO2) / vm,
                c_w_vol=y * Vw_liq / vm, V_agua_liq_cm3_mol=Vw_liq,
                co2_aq_gas_umido=r["mco2aq"], vol_brine=r["vol"],
                c_g_gasEq=r["mco2aq"] * vm / (1 - y) / (r["vol"] * 1000.0),   # Vm por mol de CO2 = vm/(1-y)
            )
OUT["gas"] = gas

# Peng-Robinson de saltfines (rho do CO2 puro) como conferencia da PR do PHREEQC
for P_atm in (150.0, 148.0431):
    Pb = P_atm * 1.01325
    phi = peng_robinson_fugacity_coefficient(50.0, Pb)
    # Z por PR do saltfines (reusa a funcao interna: Z via fugacidade nao e exposto; refaz)
    from saltfines.chemistry import units as U
    t = 323.15; tr = t / U.CO2_TC; k = 0.37464 + 1.54226 * U.CO2_OMEGA - 0.26992 * U.CO2_OMEGA ** 2
    al = (1 + k * (1 - math.sqrt(tr))) ** 2
    a = 0.45724 * U.R_GAS ** 2 * U.CO2_TC ** 2 / U.CO2_PC * al; b = 0.07780 * U.R_GAS * U.CO2_TC / U.CO2_PC
    A = a * Pb / (U.R_GAS * t) ** 2; B = b * Pb / (U.R_GAS * t)
    z = U._largest_real_root(1.0, -(1 - B), A - 3 * B ** 2 - 2 * B, -(A * B - B ** 2 - B ** 3))
    OUT.setdefault("PR_saltfines", {})[str(P_atm)] = dict(phi=phi, Z=z, Vm=z * U.R_GAS * t / Pb,
                                                         rho=M_CO2 / (z * U.R_GAS * t / Pb))

# ---------- 5. minerais ------------------------------------------------------------------------
minr = {}
for f in R:
    if f.startswith("m3_04_"):
        _, _, mineral, db, *_ = f.split("_")
        Vm = {"calcite": 36.9, "dolomite": 64.5}[mineral]
        ms = (0.0, 0.17, 0.51, 1.03) if "wang" in f else (0.0, M0, MS)
        for i, m in enumerate(ms):
            sec, mol = par(f, i)
            n_diss = mol["ca"]                           # 1 mol de calcita ou de dolomita por mol de Ca
            V_br = mol["vol"] * 1000.0
            minr[f"{f}_m{m}"] = dict(m=m, mineral=mineral, db=db, Ca=mol["ca"], Mg=mol["mg"], C4=mol["c4"],
                                     ph=mol["ph"], vol_cm3_kgw=V_br, Vm_mineral=Vm,
                                     c_e_vol_por_brine=n_diss * Vm / V_br,
                                     c_e_vol_por_brine_seca=n_diss * Vm / sec["vol"] / 1000.0,
                                     c_e_massa=n_diss * (100.09 if mineral == "calcite" else 184.40)
                                     / (1000 * mol["mw"] + n_diss * 100.0 + m * M_NACL + mol["c4"] * M_CO2))
OUT["minerais"] = minr
# calcita vs pCO2
pc = []
for i, pcv in enumerate((0.1, 1.0, 5.0, 20.0, 50.0, 100.0, 148.0431)):
    sec, mol = par("m3_05_calcita_vs_pco2_pitzer_50C_m2.5568", i)
    pc.append(dict(pCO2_atm=pcv, Ca=mol["ca"], C4=mol["c4"], ph=mol["ph"], vol=mol["vol"]))
OUT["calcita_vs_pco2"] = pc
json.dump(OUT, open(os.path.join(S, "m3_analise.json"), "w"), indent=1)
print(json.dumps({k: OUT[k] for k in ("json_inicial", "json_saturacao", "PR_saltfines")}, indent=1))
