"""Etapa 1: constantes termodinamicas do saltfines no estado de cada ensaio, pelo PHREEQC 3.8.6 (pitzer.dat).

Procedimento de 07_validacao_saltfines/caso_consistente/PROPOSTA.md e V01_ancoras/compara.py (`deriva`):
base mista (omega_0 sem CO2, c_s com CO2), c_g aparente, c_w = y V_w / V_m, c_e = dCa V_cal / v_eq.
Nada e ajustado. O estado do TC-B e recalculado e comparado, com assercao, aos valores de `Params()`.

Uso: python 01_phreeqc.py   ->  resultados/constantes_phreeqc.json, pqi/*.pqi, resultados/constantes_phreeqc.md
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import math, os, subprocess, tempfile, shutil
import comum8 as c8
from saltfines.parameters import Params

PHREEQC = RP.PHREEQC
DB = (RP.PHREEQC_DATABASE_DIR + "/pitzer.dat")
M_NACL, M_H2O, M_CO2 = 58.4428, 18.0153, 44.0095
V_HAL = M_NACL / 2.165          # cm3/mol, como saltfines.chemistry.units.V_HALITA
V_CAL = 36.9                    # cm3/mol
ATM_POR_BAR = 1.0 / 1.01325

def molal_de_fracao_massica(w):
    return 1000.0 * w / (M_NACL * (1.0 - w))

# estado: (T C, P atm, m NaCl mol/kgw, origem)
ESTADOS = {
    "TCB": (50.0, 150.0, 2.5568, "tese, caso base TC-B (50 C, 150 atm, 13 % em massa)"),
    "rostami_NaCl_eq": (50.0, 160.0 * ATM_POR_BAR, molal_de_fracao_massica(0.1663),
                        "Rostami 2025, 160 bar, 50 C, NaCl equivalente 16,63 % em massa (Tab. 2, p. 4)"),
    # so o NaCl da Tab. 2: 150,327 g/L com densidade 1,124 g/mL -> fracao massica 0,13374
    "rostami_so_NaCl": (50.0, 160.0 * ATM_POR_BAR, molal_de_fracao_massica(150.327 / 1124.0),
                        "Rostami 2025, so o NaCl da Tab. 2 (150,327 g/L; 1,124 g/mL)"),
}
for ppm in (0, 6000, 30000, 100000):
    ESTADOS[f"yusof_{ppm}ppm"] = (60.0, 12.4 / 0.101325, molal_de_fracao_massica(ppm * 1e-6),
                                  f"Yusof 2021/2022b, 60 C, 12,4 MPa (pressao de injecao, p. 4), NaCl {ppm} ppm em massa")

CAB = """DATABASE {db}
SELECTED_OUTPUT 1
 -file out.sel
 -reset false
 -simulation true
 -state true
 -high_precision true
USER_PUNCH 1
 -headings aw rho vol mw na ca c4 ph gas_vm n_co2g n_h2og
 10 PUNCH ACT("H2O"), RHO, SOLN_VOL, TOT("water"), TOT("Na"), TOT("Ca"), TOT("C(4)"), -LA("H+")
 20 PUNCH GAS_VM, GAS("CO2(g)"), GAS("H2O(g)")
END
"""

def sol(T, P, m):
    s = f"SOLUTION 1\n units mol/kgw\n temp {T}\n pressure {P:.4f}\n pH 7.0\n"
    if m > 0:
        s += f" Na {m:.6f}\n Cl {m:.6f}\n"
    return s

def pqi(T, P, m):
    lp = math.log10(P)
    b = CAB.format(db=DB)
    b += sol(T, P, 0.0) + "END\n"                                                        # 1 agua pura
    b += sol(T, P, m) + f"EQUILIBRIUM_PHASES 1\n CO2(g) {lp:.6f} 50\nEND\n"              # 2 salmoura m0 (+CO2)
    b += sol(T, P, 0.0) + f"EQUILIBRIUM_PHASES 1\n Halite 0 10\n CO2(g) {lp:.6f} 50\nEND\n"   # 3 saturada, com CO2
    b += sol(T, P, m) + (f"GAS_PHASE 1\n -fixed_pressure\n -pressure {P:.4f}\n -volume 2\n -temperature {T}\n"
                         f" CO2(g) {P:.4f}\n H2O(g) 0\nEND\n")                           # 4 gas umido sobre m0
    b += sol(T, P, m) + "EQUILIBRIUM_PHASES 1\n Calcite 0 10\n CO2(g) -1.00 10\nSAVE solution 20\nEND\n"  # 5 formacao
    b += f"USE solution 20\nEQUILIBRIUM_PHASES 1\n Calcite 0 10\n CO2(g) {lp:.6f} 50\nEND\n"              # 6 com CO2
    return b

def roda(nome, texto):
    os.makedirs(os.path.join(c8.AQUI, "pqi"), exist_ok=True)
    open(os.path.join(c8.AQUI, "pqi", nome + ".pqi"), "w").write(texto)
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "a.pqi"), "w").write(texto)
        r = subprocess.run([PHREEQC, "a.pqi", "a.pqo", DB], cwd=d, capture_output=True, text=True)
        pqo = open(os.path.join(d, "a.pqo"), errors="replace").read()
        assert r.returncode == 0 and "\nERROR" not in pqo, pqo[-600:]
        lin = [l.split() for l in open(os.path.join(d, "out.sel")).read().splitlines() if l.strip()]
    cab, rows = lin[0], []
    for l in lin[1:]:
        rows.append({k: (float(v) if k not in ("state",) else v) for k, v in zip(cab, l)})
    return rows

def R(rows, sim, state="react"):
    o = [r for r in rows if int(r["sim"]) == sim and r["state"] == state]
    assert len(o) == 1, (sim, state, len(o))
    return o[0]

def constantes(nome, T, P, m0):
    rows = roda(nome, pqi(T, P, m0))
    s0 = min(int(r["sim"]) for r in rows)        # numero da 1a simulacao com solucao
    w = R(rows, s0, "i_soln")
    b0, b1 = R(rows, s0 + 1, "i_soln"), R(rows, s0 + 1)
    hc = R(rows, s0 + 2)
    g = R(rows, s0 + 3)
    cf, ce = R(rows, s0 + 4), R(rows, s0 + 5)
    q = {"T_C": T, "P_atm": P, "m0": m0}
    q["V_w"] = M_H2O / w["rho"]
    q["v_b0"] = b0["vol"] * 1000.0 / b0["mw"]
    q["v_bCO2"] = b1["vol"] * 1000.0
    q["rho_b0"], q["aw0"], q["m_CO2"] = b0["rho"], b0["aw"], b1["c4"]
    q["omega_0"] = m0 * V_HAL / q["v_b0"]
    q["c_g"] = (b1["vol"] - b0["vol"]) / b1["vol"]
    q["m_sat_co2"] = hc["na"]
    q["c_s"] = hc["na"] * V_HAL / (hc["vol"] * 1000.0 / hc["mw"])
    y = g["n_h2og"] / (g["n_h2og"] + g["n_co2g"])
    vm = g["gas_vm"] * 1000.0
    q["y_H2O"], q["Vm_gas"] = y, vm
    q["rho_CO2_PR"] = M_CO2 / (vm / (1.0 - y)) * 1000.0     # kg/m3, Peng-Robinson do PHREEQC
    q["c_w"] = y * q["V_w"] / vm
    q["g_H2O_por_L_gas"] = y * M_H2O / vm * 1000.0           # g de agua por litro de gas umido, no estado
    q["c_e"] = (ce["ca"] - cf["ca"]) * V_CAL / (ce["vol"] * 1000.0 / ce["mw"])
    q["fracao_massica_NaCl"] = m0 * M_NACL / (1000.0 + m0 * M_NACL)
    return q

def main():
    saida = {"meta": {"phreeqc": PHREEQC, "db": DB, "V_hal": V_HAL, "V_cal": V_CAL,
                      "procedimento": "07_validacao_saltfines/caso_consistente/PROPOSTA.md; V01_ancoras/compara.py:deriva"},
             "estados": {}}
    for nome, (T, P, m0, origem) in ESTADOS.items():
        q = constantes(nome, T, P, m0)
        q["origem"] = origem
        saida["estados"][nome] = q
    # --- assercao: o estado do TC-B reproduz Params() ---
    p, t = Params(), saida["estados"]["TCB"]
    for k in ("omega_0", "c_s", "c_g", "c_w", "c_e"):
        rel = abs(t[k] / getattr(p, k) - 1.0)
        assert rel < 2e-4, (k, t[k], getattr(p, k), rel)
        t[f"{k}_rel_Params"] = rel
    c8.grava("constantes_phreeqc.json", saida)
    L = ["| Estado | T (C) | P (atm) | m (mol/kgw) | omega_0 | c_s | c_g | c_w | c_e | y_H2O | g H2O/L gas |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n, q in saida["estados"].items():
        L.append(f"| {n} | {q['T_C']:.0f} | {q['P_atm']:.1f} | {q['m0']:.4f} | {q['omega_0']:.5f} | {q['c_s']:.5f} | {q['c_g']:.5f} | "
                 f"{q['c_w']:.6f} | {q['c_e']:.6f} | {q['y_H2O']:.5f} | {q['g_H2O_por_L_gas']:.3f} |")
    open(os.path.join(c8.RES, "constantes_phreeqc.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))

if __name__ == "__main__":
    main()
