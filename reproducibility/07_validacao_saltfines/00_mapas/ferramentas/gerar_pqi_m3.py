"""Gera os .pqi do mapa M3 em ../pqi (ASCII puro, DATABASE absoluto).

Cada .pqi escreve um SELECTED_OUTPUT em ../saida/<nome>.sel (caminho relativo ao cwd
de execucao, que e ../saida). Rodar: python rodar_pqi_m3.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import math
import os

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "..", "pqi")
DBDIR = RP.PHREEQC_DATABASE_DIR
M_INI = 2.5568   # 13 wt% NaCl em mol/kgw (saltfines omega_0 = 0.13 lido como massa)
M_SAT = 6.3179   # SI(halita) = 0 a 50 C, 150 atm, pitzer.dat (JSON versionado: 6.317911)
P_LIT = 150.0    # atm: o que saltfines.chemistry passa ao PHREEQC (rotulado "bar" no pacote)
P_BAR = 148.0431  # 150 bar em atm

COLS = ("mu aw rho vol si_halite c4 ph na ca mg mw")
PUNCH = """USER_PUNCH 1
 -headings {c}
 10 PUNCH MU
 20 PUNCH ACT("H2O")
 30 PUNCH RHO
 40 PUNCH SOLN_VOL
 50 PUNCH SI("Halite")
 60 PUNCH TOT("C(4)")
 70 PUNCH -LA("H+")
 80 PUNCH TOT("Na")
 90 PUNCH TOT("Ca")
 100 PUNCH TOT("Mg")
 110 PUNCH TOT("water")
"""


def cab(nome, titulo, db):
    return (f"# {titulo}\n# Gerado por ferramentas/gerar_pqi_m3.py (nao editar a mao)\n"
            f"DATABASE {DBDIR}/{db}\n"
            f"SELECTED_OUTPUT 1\n -file {nome}.sel\n -reset false\n -high_precision true\n"
            + PUNCH.format(c=COLS.replace(" ", "  ")) + "END\n")


def sol(i, m, t, p):
    sais = "" if m <= 0 else f" Na {m:.6f}\n Cl {m:.6f}\n"
    return (f"SOLUTION {i}\n units mol/kgw\n temp {t:g}\n pressure {p:g}\n pH 7.0\n{sais}END\n")


def gerar(nome, titulo, db, corpo):
    txt = cab(nome, titulo, db) + corpo
    assert all(ord(c) < 128 for c in txt) and ";" not in txt.replace("; -delta", "")
    with open(os.path.join(PQI, nome + ".pqi"), "w", newline="\n") as fh:
        fh.write(txt)
    return nome


def co2_sol(db, p, t=50.0, ms=(0.0, M_INI, M_SAT), tag=""):
    """Caminho de salinidade: par de blocos (salmoura seca, salmoura + CO2) por molalidade."""
    logp = math.log10(p)
    c = ""
    for i, m in enumerate(ms, 1):
        c += sol(i, m, t, p)
        c += f"USE SOLUTION {i}\nEND\n"                       # linha da salmoura sozinha
        c += (f"USE SOLUTION {i}\nEQUILIBRIUM_PHASES 1\n CO2(g) {logp:.6f}\nEND\n")
    ptag = f"{p:.2f}".replace(".", "p")
    n = f"m3_01_co2_{db[:-4]}_{t:g}C_{ptag}atm{tag}"
    return gerar(n, f"M3.1 CO2 na salmoura (EQUILIBRIUM_PHASES), {t:g} C, {p:g} atm, {db}", db, c)


def halita(db, p, t, com_co2):
    logp = math.log10(p)
    c = sol(1, 0.0, t, p)
    c += "USE SOLUTION 1\nEQUILIBRIUM_PHASES 1\n Halite 0 20\n"
    if com_co2:
        c += f" CO2(g) {logp:.6f}\n"
    c += "END\n"
    ptag = f"{p:.2f}".replace(".", "p")
    n = f"m3_02_halita_{db[:-4]}_{t:g}C_{ptag}atm_{'co2' if com_co2 else 'sem_co2'}"
    return gerar(n, f"M3.2 Solubilidade da halita, {t:g} C, {p:g} atm, {'com' if com_co2 else 'sem'} CO2, {db}", db, c)


def mineral(db, p, t, mineral_nome, ms=(0.0, M_INI, M_SAT), tag=""):
    logp = math.log10(p)
    c = ""
    for i, m in enumerate(ms, 1):
        c += sol(i, m, t, p)
        c += (f"USE SOLUTION {i}\nEQUILIBRIUM_PHASES 1\n CO2(g) {logp:.6f}\n {mineral_nome} 0 10\nEND\n")
    ptag = f"{p:.2f}".replace(".", "p")
    n = f"m3_04_{mineral_nome.lower()}_{db[:-4]}_{t:g}C_{ptag}atm{tag}"
    return gerar(n, f"M3.4 Capacidade de dissolucao de {mineral_nome} em salmoura saturada de CO2, {t:g} C, {p:g} atm, {db}", db, c)


def gas_umido(db, p, t=50.0, ms=(0.0, M_INI, M_SAT), tag=""):
    corpo = ""
    for i, m in enumerate(ms, 1):
        corpo += sol(i, m, t, p)
        corpo += (f"USE SOLUTION {i}\nGAS_PHASE 1\n -fixed_pressure\n -pressure {p:g}\n -volume 2\n"
                  f" -temperature {t:g}\n CO2(g) {p:g}\n H2O(g) 0\nEND\n")
    ptag = f"{p:.2f}".replace(".", "p")
    n = f"m3_03_gas_umido_{db[:-4]}_{t:g}C_{ptag}atm{tag}"
    txt = (f"# M3.3 Fase CO2 umida (GAS_PHASE CO2(g)+H2O(g), pressao fixa), {t:g} C, {p:g} atm, {db}\n"
           f"# Gerado por ferramentas/gerar_pqi_m3.py (nao editar a mao)\n"
           f"DATABASE {DBDIR}/{db}\nSELECTED_OUTPUT 1\n -file {n}.sel\n -reset false\n -high_precision true\n"
           "USER_PUNCH 1\n -headings  gas_p  n_co2g  n_h2og  gas_vm  mco2aq  mw  aw  rho  vol  ph  na\n"
           " 10 PUNCH GAS_P\n 20 PUNCH GAS(\"CO2(g)\")\n 30 PUNCH GAS(\"H2O(g)\")\n 40 PUNCH GAS_VM*1000\n"
           " 50 PUNCH TOT(\"C(4)\")\n 60 PUNCH TOT(\"water\")\n 70 PUNCH ACT(\"H2O\")\n 80 PUNCH RHO\n"
           " 90 PUNCH SOLN_VOL\n 100 PUNCH -LA(\"H+\")\n 110 PUNCH TOT(\"Na\")\nEND\n" + corpo)
    assert all(ord(c) < 128 for c in txt)
    with open(os.path.join(PQI, n + ".pqi"), "w", newline="\n") as fh:
        fh.write(txt)
    return n


def calcita_vs_pco2(db, m=M_INI, t=50.0, p_tot=P_BAR, pcos=(0.1, 1.0, 5.0, 20.0, 50.0, 100.0, 148.0431)):
    """Ca em equilibrio com calcita em funcao da pressao parcial de CO2 (testa a linearidade c_eq ~ chi)."""
    c = ""
    for i, pc in enumerate(pcos, 1):
        c += sol(i, m, t, p_tot)
        c += f"USE SOLUTION {i}\nEQUILIBRIUM_PHASES 1\n CO2(g) {math.log10(pc):.6f}\n Calcite 0 10\nEND\n"
    n = f"m3_05_calcita_vs_pco2_{db[:-4]}_{t:g}C_m{m:g}"
    return gerar(n, f"M3.5 Calcita em equilibrio vs pCO2, {t:g} C, NaCl {m:g} m, {db}", db, c)


def todos():
    nomes = []
    for db in ("pitzer.dat", "phreeqc.dat"):
        for p in (P_LIT, P_BAR):
            nomes.append(co2_sol(db, p))
            nomes.append(gas_umido(db, p))
            nomes.append(halita(db, p, 50.0, False))
            nomes.append(halita(db, p, 50.0, True))
            nomes.append(mineral(db, p, 50.0, "Calcite"))
            nomes.append(mineral(db, p, 50.0, "Dolomite"))
        nomes.append(halita(db, 1.0, 25.0, False))
    nomes.append(calcita_vs_pco2("pitzer.dat"))
    # ponte com a bateria (BASE: 60 C, 150 bar = 148.04 atm, NaCl 2 m)
    for db in ("pitzer.dat", "phreeqc.dat"):
        nomes.append(co2_sol(db, P_BAR, 60.0, (2.0,), "_ponte_bateria"))
        nomes.append(gas_umido(db, P_BAR, 60.0, (2.0,), "_ponte_bateria"))
    # condicao do ensaio de Wang et al. (2022): 323 K, 10 MPa, NaCl 0 / 0.17 / 0.51 / 1.03 M
    for mn in ("Dolomite", "Calcite"):
        nomes.append(mineral("phreeqc.dat", 98.692, 50.0, mn, (0.0, 0.17, 0.51, 1.03), "_wang2022"))
    return nomes


if __name__ == "__main__":
    for n in todos():
        print(n)
