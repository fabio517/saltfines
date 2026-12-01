# -*- coding: utf-8 -*-
"""V07 - gera os pacotes de CO2 seco (B3) a 50 C / 150 atm, sem PhreeqcRM (porta de B3_gera_pacotes_CO2.py).

Montagem (igual a B3 da bateria, com a salmoura pre-saturada em CO2):
  sim A: 1 kgw de NaCl 2.5568 mol/kgw + EQUILIBRIUM_PHASES CO2(g) log10(150) 50 (salmoura saturada em CO2);
         SAVE solution 1.
  sim B: USE solution 1 + EQUILIBRIUM_PHASES 2 (Halite 0 0); SAVE solution 1, SAVE equilibrium_phases 2.
  pacotes k = 1..N: USE solution 1, USE equilibrium_phases 2, GAS_PHASE nova (-fixed_pressure 150,
         CO2(g) 0, H2O(g) 0), REACTION CO2 dn_k, SAVE. O gas umido e descartado a cada pacote.
Tamanho dos pacotes (cronograma): dn <= DN_MAX mol e <= C_FRAC da agua restante por pacote, com a agua
evaporada por pacote estimada por dn y/(1-y), y = y0 a_w(f)/a_w0 (fechamento da bateria), y0 e a_w(f)
da pre-rodada (pqi/v07_B3_prerun_50C.pqi). Se a rodada real termina abaixo de 99.5 % da agua, acrescenta
pacotes a partir do estado real (como o original).

Saidas em pqi/: v07_B3_prerun_50C.pqi, v07_B3_pacotes_50C.pqi (DN_MAX = 200, C_FRAC = 8 %),
v07_B3_pacotes_50C_dnmeio.pqi (DN_MAX = 100, C_FRAC = 4 %: refino), v07_ponte_B3_BASE_60C.pqi (copia da
bateria; so a linha DATABASE muda) e pqi/b3_cronogramas.json.
Uso:  python3 gera_b3_50C.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import os
import sys

sys.path.insert(0, (RP.CCS_STR + "/07_validacao_saltfines"))
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
T, P, M0 = 50.0, 150.0, 2.5568
LOGP = math.log10(P)
MOL_H2O = 1.0 / 0.01801528
F_ALVO = 0.995
DB = vc.DB_PITZER
BATERIA_B3 = vc.BATERIA + "/02_secagem_e_sal/B3_pacotes_CO2_BASE.pqi"

SOL = (f"SOLUTION 1\n units mol/kgw\n temp {T:g}\n pressure {P:.4f}\n pH 7.0 charge\n"
       f" Na {M0:.6f}\n Cl {M0:.6f}\n C(4) 0.001\n")

PUNCH_PRE = """KNOBS
 -iterations 800
 -step_size 10
 -diagonal_scale true
SELECTED_OUTPUT 1
 -file {sel}
 -reset false
 -high_precision true
USER_PUNCH 1
 -headings cel f aw y
 10 ng = GAS("CO2(g)") + GAS("H2O(g)")
 20 y = 0
 30 IF ng > 0 THEN y = GAS("H2O(g)") / ng
 40 IF STEP_NO < 1 THEN GOTO 90
 50 PUNCH CELL_NO, RXN * 0.01801528, ACT("H2O"), y
 90 REM
END
"""


def pre_rodada():
    """y0 (fracao molar de H2O no gas sobre a salmoura com CO2), a_w0 e o caminho a_w(f)."""
    fr = [0.005 * i for i in range(199)]                    # 0 a 0.99
    txt = (f"# V07 B3: pre-rodada (y0, a_w(f)) - gerado por gera_b3_50C.py\nDATABASE {DB}\n"
           + PUNCH_PRE.format(sel="v07_B3_prerun_50C.sel")
           + SOL.replace("SOLUTION 1", "SOLUTION 1") +
           f"GAS_PHASE 1\n -fixed_pressure\n -pressure {P:.4f}\n -temperature {T:g}\n CO2(g) 0\n H2O(g) 0\n"
           "REACTION 1\n CO2 1\n 20 moles\nEND\n"
           + SOL.replace("SOLUTION 1", "SOLUTION 2") +
           f"EQUILIBRIUM_PHASES 2\n CO2(g) {LOGP:.6f} 50\n Halite 0 0\n"
           "REACTION 2\n H2O -1\n " + " ".join(f"{f * MOL_H2O:.4f}" for f in fr) + " moles\nEND\n")
    # a 1a simulacao (SOLUTION 1 + gas) imprime 1 linha; a 2a, 199
    pth = os.path.join(PQI, "v07_B3_prerun_50C.pqi")
    open(pth, "w", newline="\n").write(txt)
    r = vc.run_pqi(pth, DB)
    t = r["tabela"]
    g = [x for x in t if x["cel"] == 1][-1]
    cam = [(x["f"], x["aw"]) for x in t if x["cel"] == 2]
    return g["y"], g["aw"], cam


def aw_de_f(cam, f):
    for (f0, a0), (f1, a1) in zip(cam, cam[1:]):
        if f0 <= f <= f1:
            return a0 + (a1 - a0) * (f - f0) / (f1 - f0) if f1 > f0 else a0
    return cam[-1][1]


def cronograma(yfun, dn_max, c_frac, f_ini=0.0, nw_ini=MOL_H2O):
    dns, nw, f = [], nw_ini, f_ini
    while f < F_ALVO and len(dns) < 3000:
        y = yfun(f)
        r = y / (1 - y)
        dn = float(f"{min(dn_max, c_frac * nw / r):.4g}")
        dns.append(dn)
        nw -= dn * r
        f = 1 - nw / MOL_H2O
    return dns


PUNCH_B3 = """KNOBS
 -iterations 800
 -step_size 10
 -diagonal_scale true
SELECTED_OUTPUT 1
 -file {sel}
 -reset false
 -high_precision true
USER_PUNCH 1
 -headings pacote dn_mol CO2_acum_mol W_kgw H2O_evap_acum_mol yH2O halita_mol mNa aw pH mCO2 SI_CO2g P_gas_atm gas_vm_cm3 vol_soln_L rho_kgL
 -start
 10 ng = GAS("CO2(g)") + GAS("H2O(g)")
 20 IF ng <= 0 THEN GOTO 900
 30 PUT(GET(1000 + SIM_NO - 1) + RXN, 1000 + SIM_NO)
 40 PUT(GET(2000 + SIM_NO - 1) + GAS("H2O(g)"), 2000 + SIM_NO)
 50 PUT(GET(3000 + SIM_NO - 1) + 1, 3000 + SIM_NO)
 60 y = GAS("H2O(g)") / ng
 90 PUNCH GET(3000 + SIM_NO), RXN, GET(1000 + SIM_NO), TOT("water"), GET(2000 + SIM_NO)
 100 PUNCH y, EQUI("Halite"), TOT("Na"), ACT("H2O"), -LA("H+")
 110 PUNCH TOT("C(4)"), SI("CO2(g)"), GAS_P, GAS_VM, SOLN_VOL, RHO
 900 REM fim
 -end
END
"""


def monta(dns, nome, titulo):
    L = [f"# {titulo}", "# Gerado por V07_celula0D/gera_b3_50C.py (nao editar a mao)",
         f"# {len(dns)} pacotes; GAS_PHASE nova e descartada a cada pacote; CO2 seco (REACTION CO2 dn).",
         f"DATABASE {DB}", PUNCH_B3.format(sel=nome + ".sel").rstrip("\n"),
         "# ---------- simulacao A: salmoura 1 kgw saturada em CO2 ----------",
         SOL.rstrip("\n"),
         f"EQUILIBRIUM_PHASES 1\n CO2(g) {LOGP:.6f} 50\n Halite 0 0\nSAVE solution 1\nEND",
         "# ---------- simulacao B: define as fases (halita) ----------",
         "USE solution 1\nEQUILIBRIUM_PHASES 2\n Halite 0 0\nSAVE solution 1\nSAVE equilibrium_phases 2\nEND"]
    for k, dn in enumerate(dns, start=1):
        L.append(f"# pacote {k}\nUSE solution 1\nUSE equilibrium_phases 2\nGAS_PHASE 1\n -fixed_pressure\n"
                 f" -pressure {P:.4f}\n -temperature {T:g}\n CO2(g) 0\n H2O(g) 0\nREACTION 1\n CO2 1\n {dn:g} moles\n"
                 "SAVE solution 1\nSAVE equilibrium_phases 2\nEND")
    return "\n".join(L) + "\n"


def gera(nome, dn_max, c_frac, y0, aw0, cam):
    dns = cronograma(lambda f: y0 * aw_de_f(cam, f) / aw0, dn_max, c_frac)
    pth = os.path.join(PQI, nome + ".pqi")
    for it in range(8):
        open(pth, "w", newline="\n").write(monta(dns, nome, f"V07 B3: pacotes de CO2 seco, NaCl {M0} m, {T:g} C, {P:g} atm, "
                                                 f"pitzer.dat (dn <= {dn_max:g} mol, <= {c_frac:.0%} da agua restante)"))
        r = vc.run_pqi(pth, DB)
        t = r["tabela"]
        w0 = None
        W = t[-1]["W_kgw"]
        # agua inicial = agua da salmoura saturada (soma da agua evaporada acumulada + W)
        w0 = W + t[-1]["H2O_evap_acum_mol"] * 0.01801528
        f_fim = 1 - W / w0
        if f_fim >= F_ALVO - 1e-3:
            break
        dns = dns + cronograma(lambda f: t[-1]["yH2O"], dn_max, c_frac, f_ini=f_fim, nw_ini=W / 0.01801528)
    assert all(ord(c) < 128 for c in open(pth).read())
    return dns, r, f_fim


def main():
    y0, aw0, cam = pre_rodada()
    print(f"pre-rodada: y0 = {y0:.6f}, a_w0 = {aw0:.6f}")
    cron = {"y0_pre": y0, "aw0_pre": aw0}
    for nome, dn_max, c_frac in (("v07_B3_pacotes_50C", 200.0, 0.08), ("v07_B3_pacotes_50C_dnmeio", 100.0, 0.04)):
        dns, r, f_fim = gera(nome, dn_max, c_frac, y0, aw0, cam)
        cron[nome] = {"dn_max": dn_max, "c_frac": c_frac, "n_pacotes": len(dns), "f_final": f_fim,
                      "dn": dns, "n_warning": r["meta"]["n_warning"]}
        print(f"{nome}: {len(dns)} pacotes, f final = {f_fim:.5f}, WARNING = {r['meta']['n_warning']}")
    # ponte: pacotes B3 BASE da bateria (60 C / 148.04 atm / 2 m), so a linha DATABASE muda
    txt = open(BATERIA_B3, newline="").read().replace("\r\n", "\n").split("\n")
    assert txt[0].startswith("DATABASE")
    txt[0] = f"DATABASE {DB}"
    open(os.path.join(PQI, "v07_ponte_B3_BASE_60C.pqi"), "w", newline="\n").write("\n".join(txt))
    json.dump(cron, open(os.path.join(PQI, "b3_cronogramas.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
