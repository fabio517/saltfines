"""Conversoes saltfines <-> PHREEQC no cenario 50 C / 150 atm / pitzer.dat (convencao de CRISTAL).

Usa a tabela versionada do pacote (reproduzida com o PHREEQC 3.8.6 a 1e-5, ver M3_*.md).
Nao altera o pacote. Importar:  sys.path.insert(0, <esta pasta>);  import m3_conversoes as cv

Convencoes (todas por volume de SALMOURA, a menos que dito):
  omega     volume de NaCl como CRISTAL (halita, 26.99 cm3/mol) por volume de salmoura seca
  chi       volume APARENTE do CO2 dissolvido por volume de salmoura com CO2 (V_ap = 35.47 cm3/mol)
  M         volume de mineral (calcita, 36.9 cm3/mol) dissolvido por volume de salmoura
  Sa, Sf    volume de solido por volume TOTAL de rocha
"""
import math
from saltfines.chemistry.brine import BrinePath
from saltfines.chemistry.units import (M_NACL, M_CO2, V_HALITA, molality_from_mass_fraction,
                                       mass_fraction_from_molality)

_TAB = BrinePath.load()                 # pitzer.dat, 50 C, 150 (atm), versionada
V_AP_CO2 = 35.47                        # cm3/mol, PHREEQC 3.8.6 pitzer.dat (constante a 0.1% em toda a faixa)
VM_CALCITA = 36.9                       # cm3/mol (pitzer.dat e phreeqc.dat)
VM_DOLOMITA = 64.5


def w_to_m(w):  return molality_from_mass_fraction(w)
def m_to_w(m):  return mass_fraction_from_molality(m)
def m_to_omega(m):  return _TAB.at_molality(m).crystal_fraction
def w_to_omega(w):  return _TAB.at_mass_fraction(w).crystal_fraction


def omega_to_m(omega, tol=1e-10):
    lo, hi = 0.0, _TAB.saturation.molality * 1.0000001
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if m_to_omega(mid) < omega: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def omega_to_w(omega):  return m_to_w(omega_to_m(omega))
def volume_brine_seca_cm3_kgw(m):  return (1000.0 + m * M_NACL) / _TAB.at_molality(m).density


def sal_mol_por_m3_total(Sa):
    """mol de NaCl cristalino por m3 de rocha (Sa = volume de halita / volume total)."""
    return Sa * 1.0e6 / V_HALITA


def chi_to_co2_molal(chi, m):
    """mol de CO2 por kgw dado chi (convencao aparente) e a molalidade de NaCl."""
    v_dry = volume_brine_seca_cm3_kgw(m)
    return chi * v_dry / (V_AP_CO2 * (1.0 - chi))


def M_to_mineral_molal(M, m, vm=VM_CALCITA):
    """mol de mineral dissolvido por kgw dado M (vol. de mineral por vol. de salmoura)."""
    return M * volume_brine_seca_cm3_kgw(m) / vm


def fracao_evaporada_volume_ate_cristalizar(omega0, c_s):
    """1 - omega0/c_s: fracao do volume de salmoura que evapora antes de cristalizar."""
    return 1.0 - omega0 / c_s


if __name__ == "__main__":
    for w in (0.05, 0.13, 0.2, 0.26967):
        om = w_to_omega(w)
        print(f"w={w:.5f}  m={w_to_m(w):.4f}  omega_cristal={om:.5f}  volta: w={omega_to_w(om):.5f}")
    print("Sa=0.01 ->", sal_mol_por_m3_total(0.01), "mol/m3 total")
    print("chi=0.0263 em m=2.5568 ->", chi_to_co2_molal(0.0263, 2.5568), "mol/kgw (PHREEQC 0.8070)")
    print("M=0.00135 em m=2.5568 ->", M_to_mineral_molal(0.00135, 2.5568), "mol/kgw (PHREEQC calcita pitzer 0.0398)")
