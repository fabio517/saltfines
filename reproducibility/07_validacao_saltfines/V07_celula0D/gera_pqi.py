# -*- coding: utf-8 -*-
"""V07 - gera as entradas PHREEQC (ASCII puro) de B1 e D1 a 50 C / 150 atm em V07_celula0D/pqi/.

Arquivos gerados (nao editar a mao; rodar de novo este script):
  v07_B1_evap_50C.pqi       adaptado de 02_secagem_e_sal/B1_evap_NaCl_pitzer.pqi: NaCl 2.5568 mol/kgw,
                            50 C, 150 atm, REACTION H2O -1 de 0 a 99 % da agua em 101 pontos (f = 0 a 0.99,
                            passo 0.0099). Quatro blocos de evaporacao: (a) sem CO2, com Halite 0 0;
                            (b) com CO2(g) log10(150) e Halite 0 0; (c) sem CO2 e sem halita (trajetoria
                            supersaturada ate f = 0.66, para o cruzamento SI(halita) = 0); (d) com CO2 e sem halita.
  v07_B1_evap_50C_401.pqi   idem com 401 pontos (passo 0.002475): estudo de refino do lado PHREEQC.
  v07_D1_50C.pqi            adaptado de 04_dryout_1D_mecanismos/D1_salmoura_imovel_secando.pqi: W0 = 1 kgw,
                            TRANSPORT diffusion_only com cinetica Evap (dW/dt = -k (W - W_min)),
                            halita(W) = max(0, n0 - m_sat W). Muda: T = 50 C, P = 150 atm, NaCl 2.5568 m,
                            CO2(g) log10(150) = 2.176091. Nada mais.
  manifesto_pqi.json        numero de simulacao -> rotulo de cada bloco.
  (v07_B3_pacotes_50C*.pqi e v07_ponte_B3_BASE_60C.pqi: ver gera_b3_50C.py)

Mudancas em relacao aos originais da bateria (60 C / 148.04 atm / 2 m): temperatura, pressao,
molalidade, banco (linha DATABASE, trocada em tempo de execucao por comum.vcomum.run_pqi para
$PHREEQC_DATABASE_DIR/pitzer.dat) e a grade da reacao. O 'pressure 150' e o
valor em atm que o pacote saltfines passa ao PHREEQC (rotulado 'bar'; ver MATRIZ 2.4).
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
MOL_H2O = 1.0 / 0.01801528            # mol de H2O por kg
F_MAX = 0.99
DB = vc.DB_PITZER

PUNCH = """KNOBS
 -iterations 800
 -step_size 10
 -diagonal_scale true
SELECTED_OUTPUT 1
 -file {sel}
 -reset false
 -simulation true
 -state true
 -solution true
 -step true
 -high_precision true
USER_PUNCH 1
 -headings rxn_mol w_kg vol_L na_mol_kgw aw si_hal hal_mol c4_mol_kgw rho_kgL ph co2g_mol
 10 PUNCH RXN, TOT("water"), SOLN_VOL, TOT("Na"), ACT("H2O"), SI("Halite"), EQUI("Halite")
 20 PUNCH TOT("C(4)"), RHO, -LA("H+"), EQUI("CO2(g)")
END
"""


def solucao():
    return (f"SOLUTION 1\n units mol/kgw\n temp {T:g}\n pressure {P:.4f}\n pH 7.0 charge\n"
            f" Na {M0:.6f}\n Cl {M0:.6f}\n C(4) 0.001\n")


F_SUPER = 0.66          # fim das trajetorias sem halita (m = 7.5 mol/kgw > m_sat; alem disso o Pitzer nao converge)


def lista_reacao(n, fmax=F_MAX):
    """Pontos de 0 a fmax da agua com o passo de n pontos em 0.99 (n-1 intervalos): moles de H2O removidos."""
    quant = [F_MAX * MOL_H2O * k / (n - 1) for k in range(n) if F_MAX * k / (n - 1) <= fmax + 1e-12]
    linhas, atual = [], ""
    for q in quant:
        item = f"{q:.6f} "
        if len(atual) + len(item) > 200:
            linhas.append(atual.rstrip())
            atual = ""
        atual += item
    linhas.append(atual.rstrip())
    return "REACTION 1\n H2O -1\n " + "\n ".join(linhas) + " moles\n"


class Arq:
    def __init__(self, nome, titulo):
        self.nome = nome
        self.txt = (f"# {titulo}\n# Gerado por V07_celula0D/gera_pqi.py (nao editar a mao)\n"
                    f"DATABASE {DB}\n" + PUNCH.format(sel=nome + ".sel"))
        self.sim = 1
        self.mapa = {}

    def bloco(self, rot, corpo):
        self.sim += 1
        self.mapa[str(self.sim)] = rot
        self.txt += corpo + ("" if corpo.endswith("\n") else "\n") + "END\n"

    def grava(self):
        assert all(ord(c) < 128 for c in self.txt)
        p = os.path.join(PQI, self.nome + ".pqi")
        with open(p, "w", newline="\n") as fh:
            fh.write(self.txt)
        return p


def b1(n, nome):
    a = Arq(nome, f"V07 B1: evaporacao de NaCl {M0} mol/kgw, {T:g} C, {P:g} atm, pitzer.dat, {n} pontos de 0 a 99 %")
    # (a) sem CO2, com halita; (b) com CO2 e halita; (c) sem CO2 e sem halita; (d) com CO2 e sem halita
    a.bloco("a_sem_co2_halita", solucao() + "EQUILIBRIUM_PHASES 1\n Halite 0 0\n" + lista_reacao(n))
    a.bloco("b_co2_halita", solucao() + f"EQUILIBRIUM_PHASES 1\n CO2(g) {LOGP:.6f} 50\n Halite 0 0\n" + lista_reacao(n))
    a.bloco("c_sem_co2_sem_halita", solucao() + lista_reacao(n, F_SUPER))
    a.bloco("d_co2_sem_halita", solucao() + f"EQUILIBRIUM_PHASES 1\n CO2(g) {LOGP:.6f} 50\n" + lista_reacao(n, F_SUPER))
    return a


D1_TXT = f"""# V07 D1: salmoura residual imovel secando (sistema fechado), {T:g} C, {P:g} atm, NaCl {M0} m, pitzer.dat
# Gerado por V07_celula0D/gera_pqi.py (nao editar a mao). Adaptado de
# 04_dryout_1D_mecanismos/D1_salmoura_imovel_secando.pqi; muda so T, P, molalidade e CO2(g).
# TRANSPORT diffusion_only com 2 celulas identicas (com 1 celula o PHREEQC nao roda a quimica);
# so a celula 1 vai para a saida. KINETICS Evap: dW/dt = -k (W - W_min), k = 2e-6 1/s, W_min = 1e-3 kg.
DATABASE {DB}
PRINT
 -reset false
 -user_print true
SOLUTION 100  referencia para m_sat
 units mol/kgw
 temp {T:g}
 pressure {P:.4f}
 pH 7 charge
 Na {M0:.6f}
 Cl {M0:.6f}
 C(4) 0.001
EQUILIBRIUM_PHASES 100
 Halite 0 10
 CO2(g) {LOGP:.6f} 10
USER_PRINT
 -start
 10 PUT(TOT("Na"), 1)
 20 PRINT "D1: m_sat halita com CO2 (mol/kgw) =", TOT("Na"), " CO2 =", TOT("C(4)")
 -end
END
USER_PRINT
 -start
 10 REM sem impressao extra
 -end
END
SOLUTION 1-2  salmoura residual, W0 = 1 kg (celula 2 = copia da celula 1)
 units mol/kgw
 temp {T:g}
 pressure {P:.4f}
 pH 7 charge
 Na {M0:.6f}
 Cl {M0:.6f}
 C(4) 0.001
EQUILIBRIUM_PHASES 1-2
 Halite 0 0
 CO2(g) {LOGP:.6f} 10
RATES
Evap
 -start
 10 k = PARM(1)
 20 wmin = PARM(2)
 30 w = TOT("water")
 40 r = 0
 50 IF w > wmin THEN r = k * (w - wmin) / 0.0180153
 60 SAVE r * TIME
 -end
KINETICS 1-2
 Evap
 -formula H2O -1
 -m 1000
 -m0 1000
 -parms 2e-6 1e-3
 -tol 1e-10
END
SELECTED_OUTPUT 1
 -file v07_D1_50C.sel
 -reset false
 -high_precision true
USER_PUNCH 1
 -headings t_d W_kgw Na_molal halita_mol halita_analit_mol erro_halita_mol W_analit_kgw SI_halita CO2_molal pH aw vol_L m_sat
 -start
 10 IF STEP_NO > 0 THEN GOTO 40
 20 PUT(TOT("water"), 2)
 40 t = TOTAL_TIME
 50 w0 = GET(2)
 60 wan = 1e-3 + (w0 - 1e-3) * EXP(-2e-6 * t)
 70 han = {M0:.6f} - GET(1) * TOT("water")
 80 IF han < 0 THEN han = 0
 90 hal = EQUI("Halite")
 110 PUNCH t / 86400, TOT("water"), TOT("Na"), hal, han, hal - han, wan, SI("Halite")
 120 PUNCH TOT("C(4)"), -LA("H+"), ACT("H2O"), SOLN_VOL, GET(1)
 -end
TRANSPORT
 -cells 2
 -shifts 40
 -time_step 86400
 -flow_direction diffusion_only
 -boundary_conditions closed closed
 -lengths 2*1.0
 -dispersivities 2*0
 -diffusion_coefficient 1e-15
 -punch_cells 1
 -punch_frequency 1
 -print_cells 1
 -print_frequency 1
END
"""


def main():
    os.makedirs(PQI, exist_ok=True)
    man = {}
    for n, nome in ((101, "v07_B1_evap_50C"), (401, "v07_B1_evap_50C_401")):
        a = b1(n, nome)
        p = a.grava()
        man[nome] = {"sim": a.mapa, "n_pontos": n, "db": "pitzer.dat"}
        print("gerado", p)
    p = os.path.join(PQI, "v07_D1_50C.pqi")
    assert all(ord(c) < 128 for c in D1_TXT)
    open(p, "w", newline="\n").write(D1_TXT)
    man["v07_D1_50C"] = {"db": "pitzer.dat", "nota": "TRANSPORT 2 celulas, 40 dias, 1 linha por dia (celula 1)"}
    print("gerado", p)
    json.dump(man, open(os.path.join(PQI, "manifesto_b1_d1.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
