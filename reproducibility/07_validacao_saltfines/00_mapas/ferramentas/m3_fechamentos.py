"""Fechamentos fisicos do saltfines no cenario 50 C / 150 atm (pitzer.dat 3.8.6) e tabela de conversao w -> omega.

Le ../saida/m3_analise.json. Imprime a aritmetica e grava m3_fechamentos.json + CSV de conversao.
"""
import csv, json, math, os
from saltfines import Params
from saltfines.chemistry.brine import BrinePath, Conditions
from saltfines.chemistry.units import M_NACL, V_HALITA

AQUI = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(AQUI, "..", "saida")
A = json.load(open(os.path.join(S, "m3_analise.json"))); p = Params.legado()
pit = A["caminho"]["pitzer_150p00"]; i0 = pit["2.5568"]; iS = pit["6.3179"]; i00 = pit["0.0"]
hal = A["halita"]; gas = A["gas"]; mi = A["minerais"]
F = {}

# c_s
c_s_mass = hal["halita_pitzer_50C_150p00atm_sem_co2"]["w_sat"]
c_s_cr = hal["halita_pitzer_50C_150p00atm_sem_co2"]["c_s_cristal"]
c_s_cr_co2 = hal["halita_pitzer_50C_150p00atm_co2"]["c_s_cristal"]
c_s_ap = 6.31791 * 22.4185 / 1147.225
F["c_s"] = dict(decl=p.c_s, massa=c_s_mass, vol_aparente=iS["omega_aparente_seca"], vol_cristal=c_s_cr,
                vol_cristal_com_co2=c_s_cr_co2,
                razao_cristal=p.c_s / c_s_cr, razao_cristal_co2=p.c_s / c_s_cr_co2, razao_massa=p.c_s / c_s_mass,
                m_sat_sem_co2=hal["halita_pitzer_50C_150p00atm_sem_co2"]["m_sat"],
                m_sat_com_co2=hal["halita_pitzer_50C_150p00atm_co2"]["m_sat"])
# omega_0
F["omega_0"] = dict(decl=p.omega_0, massa_se_lido_como_massa=0.13, m=i0["m"], vol_aparente=i0["omega_aparente_seca"],
                    vol_cristal=i0["omega_cristal_seca"], vol_cristal_com_co2=i0["omega_cristal_co2"],
                    razao_cristal=p.omega_0 / i0["omega_cristal_seca"], razao_cristal_co2=p.omega_0 / i0["omega_cristal_co2"])
# razoes e frente de secagem
F["razoes"] = dict(
    omega0_sobre_cs_declarado=p.omega_0 / p.c_s,
    omega0_sobre_cs_cristal=i0["omega_cristal_seca"] / c_s_cr,
    omega0_sobre_cs_massa=0.13 / c_s_mass,
    omega0_sobre_cs_molalidade=i0["m"] / 6.31791,
    f_star_V_declarado=1 - p.omega_0 / p.c_s,
    f_star_V_fisico=1 - i0["omega_cristal_seca"] / c_s_cr,
    f_star_massa_agua_fisico=1 - i0["m"] / 6.31791,
    f_star_massa_agua_com_co2=1 - i0["m"] / hal["halita_pitzer_50C_150p00atm_co2"]["m_sat"],
    sal_depositado_por_volume_salmoura_inicial_decl=p.omega_0,
    sal_depositado_por_volume_salmoura_inicial_fisico=i0["omega_cristal_seca"],
    fator_sal=p.omega_0 / i0["omega_cristal_seca"])
# c_g
y = gas["pitzer_150p00_m2.5568"]
F["c_g"] = dict(decl=p.c_g, massa=i0["c_g_massa"], vol_aparente=i0["c_g_app_vol_co2"],
                vol_aparente_sobre_salmoura_seca=i0["c_g_app_vol_seca"],
                vol_equivalente_gas_PR=y["c_g_gasEq"], vol_equivalente_gas_SW_aprox=y["c_g_gasEq"] / 1.06,
                co2_mol_kgw_ep=i0["co2_mol_kgw"], co2_mol_kgw_gas_umido=y["co2_aq_gas_umido"],
                Vap_CO2=i0["Vap_CO2"],
                razao_vol_aparente=p.c_g / i0["c_g_app_vol_co2"], razao_vol_gas_PR=p.c_g / y["c_g_gasEq"],
                razao_massa=p.c_g / i0["c_g_massa"], sat_vol_aparente=iS["c_g_app_vol_co2"])
# c_w
F["c_w"] = dict(decl=p.c_w, y_H2O=y["y_H2O"], y_H2O_agua_pura=gas["pitzer_150p00_m0.0"]["y_H2O"],
                y_H2O_sat=gas["pitzer_150p00_m6.3179"]["y_H2O"], w_massa=y["w_H2O_massa"],
                c_w_vol=y["c_w_vol"], c_w_vol_SW_aprox=y["c_w_vol"] * 1.06,
                razao_vol=p.c_w / y["c_w_vol"], razao_massa=p.c_w / y["w_H2O_massa"],
                gas_Vm=y["gas_Vm_cm3_mol"], rho_gas=y["rho_gas_g_cm3"], g_H2O_por_kg_CO2=y["g_H2O_por_kg_CO2"],
                janela_bifasica_decl=1 - p.c_w - p.c_g, janela_bifasica_fisica_aparente=1 - y["c_w_vol"] - i0["c_g_app_vol_co2"],
                janela_bifasica_fisica_gas=1 - y["c_w_vol"] - y["c_g_gasEq"])
# c_e
ce = {k: v for k, v in mi.items()}
def g(f, m): return mi[f"m3_04_{f}_m{m}"]
F["c_e"] = dict(decl=p.c_e,
                calcita_pitzer=g("calcite_pitzer_50C_150p00atm", 2.5568), calcita_phreeqcdat=g("calcite_phreeqc_50C_150p00atm", 2.5568),
                dolomita_pitzer=g("dolomite_pitzer_50C_150p00atm", 2.5568), dolomita_phreeqcdat=g("dolomite_phreeqc_50C_150p00atm", 2.5568),
                razao_calcita_pitzer=p.c_e / g("calcite_pitzer_50C_150p00atm", 2.5568)["c_e_vol_por_brine"],
                razao_calcita_phreeqcdat=p.c_e / g("calcite_phreeqc_50C_150p00atm", 2.5568)["c_e_vol_por_brine"],
                razao_dolomita_pitzer=p.c_e / g("dolomite_pitzer_50C_150p00atm", 2.5568)["c_e_vol_por_brine"],
                razao_dolomita_phreeqcdat=p.c_e / g("dolomite_phreeqc_50C_150p00atm", 2.5568)["c_e_vol_por_brine"])
wang_ce = {0.0: 0.0034, 0.17: 0.0053, 0.51: 0.0062, 1.03: 0.0063}
F["wang_ce"] = {str(m): dict(wang=v,
                              dolomita_phreeqcdat=mi[f"m3_04_dolomite_phreeqc_50C_98p69atm_wang2022_m{m}"]["c_e_vol_por_brine"],
                              razao=v / mi[f"m3_04_dolomite_phreeqc_50C_98p69atm_wang2022_m{m}"]["c_e_vol_por_brine"])
                for m, v in wang_ce.items()}
# gamma_diss: fracao volumetrica do carbonato no solido
def gamma_de_wt(w, rho_c=2.71, rho_m=2.65): return (w / rho_c) / (w / rho_c + (1 - w) / rho_m)
w_gamma = 0.042 * 2.65 / (0.042 * 2.65 + 0.958 * 2.71 ) if False else None
# resolve w tal que gamma(w)=0.042 (calcita 2.71 em matriz de 2.65 g/cm3)
lo, hi = 0.0, 0.5
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if gamma_de_wt(mid) < p.gamma_diss: lo = mid
    else: hi = mid
F["gamma_diss"] = dict(decl=p.gamma_diss, wt_calcita_equivalente=mid,
                       bateria_BASE=0.05 / (1 - 0.20), wang_tab4=0.028,
                       calcita_Vm=36.9, calcita_M=100.09, calcita_rho=2.71,
                       porosidade_saltfines=p.porosidade)
json.dump(F, open(os.path.join(S, "m3_fechamentos.json"), "w"), indent=1)
for k, v in F.items():
    print("==", k)
    for a, b in v.items(): print("  ", a, b if not isinstance(b, float) else round(b, 6))

# ---- tabela de conversao w -> omega (pitzer, 50 C, 150 atm; JSON versionado, validada acima a 1e-5)
tab = BrinePath.load()
with open(os.path.join(S, "m3_conversao_w_omega.csv"), "w", newline="") as fh:
    wr = csv.writer(fh)
    wr.writerow(["w_NaCl_massa", "m_mol_kgw", "omega_vol_cristal_por_brine", "omega_vol_aparente", "rho_g_cm3",
                 "Vap_cm3_mol", "a_w", "CO2_mol_kgw", "c_g_vol_aparente"])
    for w in (0.01, 0.02, 0.05, 0.08, 0.10, 0.13, 0.15, 0.18, 0.20, 0.22, 0.24, 0.26, 0.26967):
        q = tab.at_mass_fraction(w)
        wr.writerow([f"{w:.5f}", f"{q.molality:.4f}", f"{q.crystal_fraction:.5f}", f"{q.volume_fraction:.5f}",
                     f"{q.density:.5f}", f"{q.apparent_molar_volume:.3f}", f"{q.water_activity:.5f}",
                     f"{q.co2_molality:.5f}", f"{q.co2_volume_fraction:.5f}"])
print(open(os.path.join(S, "m3_conversao_w_omega.csv")).read())
