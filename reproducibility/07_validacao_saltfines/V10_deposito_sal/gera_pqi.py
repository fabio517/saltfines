# -*- coding: utf-8 -*-
"""V10 - gera pqi/v10_teto_50C.pqi (ASCII puro) e pqi/manifesto_pqi.json.

Uso:  python3 gera_pqi.py        (nao depende de Firedrake)

Conteudo do arquivo (pitzer.dat, 50 C, 150 atm, NaCl 2.5568 mol/kgw):
  (i)  volumes de referencia da salmoura de 1 kgw sem CO2 (v_b0) e saturada em CO2 (v_bCO2);
  (ii) teto de celula fechada: para cada fracao de salmoura S_w,ef em {0.558, 0.60, 0.66, 0.70, 1.0},
       sem e com CO2, uma celula de 1 L de rocha (phi0 = 0.30) cujo poro tem a fracao S_w,ef ocupada pela
       salmoura. A massa de agua e phi0*S_w,ef/(v_b/1000) kgw (v_b em L/kgw, de V01_ancoras/resultados/
       ancoras.json: pitzer_150atm), a salmoura e levada a secura com REACTION H2O (resta a fracao
       F_RES de agua) e EQUILIBRIUM_PHASES Halite 0 0; a halita final e EQUI("Halite");
  (iii) convergencia da halita final com a agua restante (S_w,ef = 1, sem e com CO2).
O volume de salmoura de cada celula usa v_b do mesmo sistema (base SOLN_VOL): sem CO2 v_b0,
com CO2 v_bCO2.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
ANC = json.load(open(RAIZ + "/V01_ancoras/resultados/ancoras.json"))["dados"]["pitzer_150atm"]
DB = (RP.PHREEQC_DATABASE_DIR + "/pitzer.dat")
M0 = 2.5568
P_ATM = 150.0
T_C = 50.0
LOG_PCO2 = 2.176091           # log10(150)
PHI0 = 0.30
SW_EF = [0.558, 0.60, 0.66, 0.70, 1.0]
F_RES = 1.0e-5                # fracao de agua que resta na celula "seca" (ultimo passo do caminho)
# fracoes de agua restante nos passos do caminho de secagem (REACTION com quantidades cumulativas);
# a halita final de cada celula e a do ultimo passo
F_PATH = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4,
          5e-5, 2e-5, 1e-5]
F_CONV_MAX = [5e-6, 2e-6, 1e-6]   # passos adicionais, so no caminho (iii)
MOL_H2O_KG = 1000.0 / 18.016          # mol de H2O por kg (gfw da agua no PHREEQC: 18.016, conferido contra TOT("water"))
VB = {"semCO2": ANC["v_b0"] / 1000.0, "comCO2": ANC["v_bCO2"] / 1000.0}   # L/kgw


def cab(nome):
    return f"""# V10 teto de celula fechada e diluicao, NaCl m0 = {M0}, {T_C:g} C, {P_ATM:g} atm, pitzer.dat
# Gerado por V10_deposito_sal/gera_pqi.py (nao editar a mao)
DATABASE {DB}
SELECTED_OUTPUT 1
 -file {nome}.sel
 -reset false
 -simulation true
 -state true
 -solution true
 -step true
 -high_precision true
USER_PUNCH 1
 -headings vol_L mw_kg aw na cl c4 si_hal hal_mol d_hal ph
 10 PUNCH SOLN_VOL, TOT("water"), ACT("H2O"), TOT("Na"), TOT("Cl")
 20 PUNCH TOT("C(4)"), SI("Halite"), EQUI("Halite"), EQUI_DELTA("Halite"), -LA("H+")
END
"""


def bloco_solucao(kgw=None):
    s = "SOLUTION 1\n units mol/kgw\n temp %g\n pressure %.4f\n pH 7.0\n Na %.6f\n Cl %.6f\n" % (T_C, P_ATM, M0, M0)
    if kgw is not None:
        s += " -water %.10f\n" % kgw
    return s


def bloco(kgw, fracoes, co2):
    """Caminho de secagem: um passo por fracao de agua restante (quantidades cumulativas de H2O removida)."""
    s = bloco_solucao(kgw)
    s += "EQUILIBRIUM_PHASES 1\n Halite 0 0\n"
    if co2:
        s += " CO2(g) %.6f 50\n" % LOG_PCO2
    mol_agua = (kgw if kgw is not None else 1.0) * MOL_H2O_KG
    s += "REACTION 1\n H2O -1.0\n"
    qs = ["%.10f" % (mol_agua * (1.0 - f)) for f in fracoes]
    for i in range(0, len(qs), 6):
        s += " " + " ".join(qs[i:i + 6]) + (" moles" if i + 6 >= len(qs) else "") + "\n"
    s += "END\n"
    return s


def main():
    manifesto = {}
    out = cab("v10_teto_50C")
    sim = 1                      # PHREEQC numera as simulacoes por END; o USER_PUNCH inicial termina em END (sim 1)
    # (i) volumes de referencia: sem CO2 e com CO2 (1 kgw, sem halita)
    sim += 1
    out += bloco_solucao() + "END\n"
    manifesto[str(sim)] = {"bloco": "i_ref_semCO2", "kgw": 1.0, "co2": False}
    sim += 1
    out += bloco_solucao() + "EQUILIBRIUM_PHASES 1\n CO2(g) %.6f 50\nEND\n" % LOG_PCO2
    manifesto[str(sim)] = {"bloco": "i_ref_comCO2", "kgw": 1.0, "co2": True}
    # (ii) teto de celula fechada
    for co2 in (False, True):
        rot = "comCO2" if co2 else "semCO2"
        for sw in SW_EF:
            kgw = PHI0 * sw / VB[rot]
            sim += 1
            out += bloco(kgw, F_PATH, co2)
            manifesto[str(sim)] = {"bloco": f"ii_teto_{rot}_sw{sw:g}", "kgw": kgw, "co2": co2, "sw_ef": sw,
                                   "f_path": F_PATH, "v_b_L_kgw": VB[rot]}
    # (iii) convergencia da halita com a agua restante (celula de 1 kgw), ate 1e-6
    for co2 in (False, True):
        rot = "comCO2" if co2 else "semCO2"
        sim += 1
        out += bloco(None, F_PATH + F_CONV_MAX, co2)
        manifesto[str(sim)] = {"bloco": f"iii_conv_{rot}", "kgw": 1.0, "co2": co2, "f_path": F_PATH + F_CONV_MAX}
    nome = "v10_teto_50C"
    os.makedirs(AQUI + "/pqi", exist_ok=True)
    with open(f"{AQUI}/pqi/{nome}.pqi", "w", newline="\n") as fh:
        fh.write(out)
    json.dump({nome: {"db": "pitzer.dat", "P_atm": P_ATM, "T_C": T_C, "m0": M0, "phi0": PHI0, "sim": manifesto,
                      "v_b_L_kgw": VB, "fonte_vb": "V01_ancoras/resultados/ancoras.json[pitzer_150atm]"}},
              open(AQUI + "/pqi/manifesto_pqi.json", "w"), indent=1)
    print("escrito", f"{AQUI}/pqi/{nome}.pqi", len(manifesto), "simulacoes")


if __name__ == "__main__":
    main()
