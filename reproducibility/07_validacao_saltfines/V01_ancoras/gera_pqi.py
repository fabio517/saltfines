# -*- coding: utf-8 -*-
"""V01 - gera as entradas PHREEQC (ASCII puro) em V01_ancoras/pqi/.

Arquivos gerados (nao editar a mao; rodar de novo este script):
  v01_ancoras_50C_150atm.pqi                 pitzer.dat, 150 atm   (arquivo principal do teste)
  v01_ancoras_50C_148p04atm.pqi              pitzer.dat, 148.04 atm (= 150 bar; sensibilidade)
  v01_ancoras_phreeqcdat_50C_150atm.pqi      phreeqc.dat, 150 atm  (sensibilidade rotulada)
  v01_ancoras_phreeqcdat_50C_148p04atm.pqi   phreeqc.dat, 148.04 atm
  v01_caminho_dm0p100.pqi                    caminho de evaporacao, grade uniforme em m, passo 0.1 mol/kgw
  v01_caminho_dm0p025.pqi                    idem, passo 0.025 mol/kgw (refino)
  v01_caminho_101passos.pqi                  idem, REACTION H2O -x "in 101 steps" (agua retirada uniforme)
  manifesto_pqi.json                         numero de simulacao (SIM) -> rotulo de cada bloco

Copias da bateria (so a linha DATABASE muda; nenhuma outra alteracao):
  A1_solubilidade_CO2_60C.pqi, A2_solubilidade_halita.pqi   (01_equilibrio_CO2_salmoura/)
Copias de M3 (00_mapas/pqi, ja com DATABASE absoluto local; copiadas sem alteracao):
  m3_01_co2_pitzer_60C_148p04atm_ponte_bateria.pqi, m3_03_gas_umido_pitzer_60C_148p04atm_ponte_bateria.pqi

Blocos de v01_ancoras_* (cada bloco e uma simulacao; linha 'i_soln' = solucao inicial,
'react' = depois das fases/gas/reacao):
  (i)   salmoura m0 = 2.5568 mol/kgw sem CO2 (i_soln) e com EQUILIBRIUM_PHASES CO2(g) log10(P) (react);
        idem para agua pura (m = 0): volume do solvente, V_w, V_ap(NaCl), c_g em agua pura
  (ii)  agua pura + Halite 0 10 (sem e com CO2(g)): m_sat, SOLN_VOL; a salmoura saturada sem CO2 e
        gravada (SAVE solution 10) e depois equilibrada com CO2 sem halita (c_g na saturacao)
  (iii) GAS_PHASE -fixed_pressure P com CO2(g)+H2O(g) sobre agua pura, salmoura m0 e salmoura saturada:
        y_H2O, GAS_VM; GAS_PHASE so com CO2(g): V_m do CO2 puro e seco
  (iv)  salmoura de formacao: m0 + Calcite + CO2(g) SI -1.0 (sensibilidades -2.0 e -3.5): Ca_form, ALK0;
        depois Calcite + CO2(g) log10(P): Ca_eq; idem com Dolomite; Calcite + CO2 na salmoura de NaCl puro
        (Ca absoluto, convencao de M3) em m0 e na salmoura saturada
  (vi)  volume molar da agua pura = 18.0153/RHO (bloco i, m = 0)
O caminho (v) esta nos arquivos v01_caminho_*.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import os
import shutil
import sys

sys.path.insert(0, (RP.CCS_STR + "/07_validacao_saltfines"))
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
M0 = 2.5568            # 13 wt% NaCl (omega_0 = 0.13 lido como fracao massica): 1000*0.13/(58.4428*0.87)
P_PAC = 150.0          # atm: o que saltfines.chemistry passa ao PHREEQC (rotulado "bar")
P_BAR = 148.0431       # 150 bar em atm (sensibilidade)
T = 50.0
M_FIM = 6.6            # fim do caminho (acima de m_sat sem CO2 = 6.318): garante pontos apos o inicio da halita
SI_FORM = (-1.0, -2.0, -3.5)

PUNCH = """SELECTED_OUTPUT 1
 -file {sel}
 -reset false
 -simulation true
 -state true
 -solution true
 -step true
 -high_precision true
USER_PUNCH 1
 -headings mu aw rho vol mw na cl ca mg c4 ph alk si_hal si_cal si_dol si_co2 gas_p gas_vm n_co2g n_h2og phi_co2 hal d_hal
 10 PUNCH MU, ACT("H2O"), RHO, SOLN_VOL, TOT("water"), TOT("Na"), TOT("Cl"), TOT("Ca"), TOT("Mg")
 20 PUNCH TOT("C(4)"), -LA("H+"), ALK, SI("Halite"), SI("Calcite"), SI("Dolomite"), SI("CO2(g)")
 30 PUNCH GAS_P, GAS_VM, GAS("CO2(g)"), GAS("H2O(g)"), PR_PHI("CO2(g)"), EQUI("Halite"), EQUI_DELTA("Halite")
END
"""


def sol(n, m, p, extra=""):
    sais = "" if m <= 0 else f" Na {m:.6f}\n Cl {m:.6f}\n"
    return f"SOLUTION {n}\n units mol/kgw\n temp {T:g}\n pressure {p:.4f}\n pH 7.0\n{sais}{extra}"


class Arquivo:
    def __init__(self, nome, titulo, db):
        self.nome, self.db = nome, db
        self.txt = (f"# {titulo}\n# Gerado por V01_ancoras/gera_pqi.py (nao editar a mao)\n"
                    f"DATABASE {vc.DB_DIR}/{db}\n" + PUNCH.format(sel=nome + ".sel"))
        self.sim = 1                      # a 1a simulacao so define SELECTED_OUTPUT/USER_PUNCH
        self.mapa = {}

    def bloco(self, rotulo, corpo):
        self.sim += 1
        self.mapa[self.sim] = rotulo
        self.txt += corpo + ("" if corpo.endswith("\n") else "\n") + "END\n"

    def grava(self):
        assert all(ord(c) < 128 for c in self.txt)
        caminho = os.path.join(PQI, self.nome + ".pqi")
        with open(caminho, "w", newline="\n") as fh:
            fh.write(self.txt)
        return caminho


def gas(p, so_co2=False):
    h2o = "" if so_co2 else " H2O(g) 0\n"
    return (f"GAS_PHASE 1\n -fixed_pressure\n -pressure {p:.4f}\n -volume 2\n -temperature {T:g}\n"
            f" CO2(g) {p:.4f}\n{h2o}")


def ancoras(db, p, nome):
    logp = math.log10(p)
    a = Arquivo(nome, f"V01 ancoras termodinamicas, NaCl, {T:g} C, {p:g} atm, {db}", db)
    # (i) agua pura e salmoura m0, seca (i_soln) e com CO2 (react)
    a.bloco("i_agua_pura", sol(1, 0.0, p) + f"EQUILIBRIUM_PHASES 1\n CO2(g) {logp:.6f} 50\n")
    a.bloco("i_salmoura_m0", sol(1, M0, p) + f"EQUILIBRIUM_PHASES 1\n CO2(g) {logp:.6f} 50\n")
    # (ii) saturacao em halita, sem e com CO2
    a.bloco("ii_halita_sem_co2", sol(1, 0.0, p) + "EQUILIBRIUM_PHASES 1\n Halite 0 10\nSAVE solution 10\n")
    a.bloco("ii_halita_com_co2", sol(1, 0.0, p) + f"EQUILIBRIUM_PHASES 1\n Halite 0 10\n CO2(g) {logp:.6f} 50\n")
    a.bloco("ii_saturada_mais_co2_sem_halita", f"USE solution 10\nEQUILIBRIUM_PHASES 1\n CO2(g) {logp:.6f} 50\n")
    # (iii) fase CO2 umida e CO2 puro seco
    a.bloco("iii_gas_umido_agua_pura", sol(1, 0.0, p) + gas(p))
    a.bloco("iii_gas_umido_m0", sol(1, M0, p) + gas(p))
    a.bloco("iii_gas_umido_saturada", "USE solution 10\n" + gas(p))
    a.bloco("iii_co2_puro_seco_m0", sol(1, M0, p) + gas(p, so_co2=True))
    # (iv) salmoura de formacao com calcita/dolomita a pCO2 baixo, depois CO2 a P
    for k, si in enumerate(SI_FORM):
        for mn, n in (("Calcite", 20), ("Dolomite", 30)):
            ns = n + k
            a.bloco(f"iv_formacao_{mn.lower()}_si{si:+.1f}",
                    sol(1, M0, p) + f"EQUILIBRIUM_PHASES 1\n {mn} 0 10\n CO2(g) {si:.2f} 10\nSAVE solution {ns}\n")
            a.bloco(f"iv_eq_{mn.lower()}_si{si:+.1f}",
                    f"USE solution {ns}\nEQUILIBRIUM_PHASES 1\n {mn} 0 10\n CO2(g) {logp:.6f} 50\n")
    for mn in ("Calcite", "Dolomite"):
        a.bloco(f"iv_absoluto_{mn.lower()}_m0", sol(1, M0, p) + f"EQUILIBRIUM_PHASES 1\n {mn} 0 10\n CO2(g) {logp:.6f} 50\n")
        a.bloco(f"iv_absoluto_{mn.lower()}_saturada",
                f"USE solution 10\nEQUILIBRIUM_PHASES 1\n {mn} 0 10\n CO2(g) {logp:.6f} 50\n")
    return a


def caminho(nome, modo, dm=None, n_passos=101, p=P_PAC):
    """Evaporacao de 1 kgw de salmoura m0 por REACTION H2O -x, com Halite 0 0, sem e com CO2."""
    logp = math.log10(p)
    a = Arquivo(nome, f"V01 caminho de evaporacao NaCl m0 = {M0} ({modo}), {T:g} C, {p:g} atm, pitzer.dat",
                "pitzer.dat")
    if modo == "grade_m":
        ms, k = [], 1
        while M0 + k * dm <= M_FIM + 1e-9:
            ms.append(M0 + k * dm)
            k += 1
        n_h2o = [(1.0 - M0 / m) * 1000.0 / 18.0153 for m in ms]     # mol de H2O retirados (cumulativo)
        linhas = []
        for j in range(0, len(n_h2o), 6):
            linhas.append(" " + " ".join(f"{v:.8f}" for v in n_h2o[j:j + 6]))
        reac = "REACTION 1\n H2O -1.0\n" + "\n".join(linhas) + " moles\n"
        grade = {"m_nominal": ms, "n_h2o_retirado": n_h2o}
    else:
        tot = (1.0 - M0 / M_FIM) * 1000.0 / 18.0153
        reac = f"REACTION 1\n H2O -1.0\n {tot:.8f} moles in {n_passos} steps\n"
        grade = {"n_h2o_total": tot, "n_passos": n_passos}
    a.bloco("v_inicial", sol(1, M0, p) + "SAVE solution 1\n")
    a.bloco("v_caminho_sem_co2", "USE solution 1\nEQUILIBRIUM_PHASES 1\n Halite 0 0\n" + reac)
    a.bloco("v_caminho_com_co2", f"USE solution 1\nEQUILIBRIUM_PHASES 1\n Halite 0 0\n CO2(g) {logp:.6f} 50\n" + reac)
    return a, grade


def copia_bateria(origem, destino_nome):
    linhas = open(origem, encoding="ascii").read().replace("\r\n", "\n").split("\n")
    out, feito = [], False
    for l in linhas:
        if not feito and l.strip().upper().startswith("DATABASE"):
            banco = l.strip().replace("\\", "/").split("/")[-1]
            out.append(f"DATABASE {vc.DB_DIR}/{banco}")
            feito = True
        else:
            out.append(l)
    with open(os.path.join(PQI, destino_nome), "w", newline="\n") as fh:
        fh.write("\n".join(out))


def main():
    os.makedirs(PQI, exist_ok=True)
    manifesto = {}
    for db, rot in (("pitzer.dat", ""), ("phreeqc.dat", "_phreeqcdat")):
        for p, ptag in ((P_PAC, "150atm"), (P_BAR, "148p04atm")):
            nome = f"v01_ancoras{rot}_50C_{ptag}"
            a = ancoras(db, p, nome)
            a.grava()
            manifesto[nome] = {"db": db, "P_atm": p, "T_C": T, "m0": M0, "sim": a.mapa}
    for nome, modo, dm in (("v01_caminho_dm0p100", "grade_m", 0.1), ("v01_caminho_dm0p025", "grade_m", 0.025),
                           ("v01_caminho_101passos", "passos", None)):
        a, grade = caminho(nome, modo, dm)
        a.grava()
        manifesto[nome] = {"db": "pitzer.dat", "P_atm": P_PAC, "T_C": T, "m0": M0, "sim": a.mapa,
                           "modo": modo, "dm": dm, "grade": grade, "m_fim": M_FIM}
    bat = os.path.join(vc.BATERIA, "01_equilibrio_CO2_salmoura")
    for f in ("A1_solubilidade_CO2_60C.pqi", "A2_solubilidade_halita.pqi"):
        copia_bateria(os.path.join(bat, f), f)
        manifesto[f[:-4]] = {"origem": os.path.join(bat, f), "alteracao": "somente a linha DATABASE"}
    for f in ("m3_01_co2_pitzer_60C_148p04atm_ponte_bateria.pqi", "m3_03_gas_umido_pitzer_60C_148p04atm_ponte_bateria.pqi"):
        shutil.copy2(os.path.join(vc.RAIZ, "00_mapas", "pqi", f), os.path.join(PQI, f))
        manifesto[f[:-4]] = {"origem": os.path.join(vc.RAIZ, "00_mapas", "pqi", f), "alteracao": "nenhuma"}
    with open(os.path.join(PQI, "manifesto_pqi.json"), "w") as fh:
        json.dump(manifesto, fh, indent=1)
    for f in sorted(os.listdir(PQI)):
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(PQI, f))
            print(txt.splitlines()[0])


if __name__ == "__main__":
    main()
