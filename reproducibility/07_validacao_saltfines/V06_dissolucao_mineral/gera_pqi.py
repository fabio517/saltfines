# -*- coding: utf-8 -*-
"""V06 - gera as entradas PHREEQC (ASCII puro) em V06_dissolucao_mineral/pqi/.

Arquivos gerados (nao editar a mao; rodar de novo este script):
  v06_C2_50C_N050.pqi, v06_C2_50C_N100.pqi, v06_C2_50C_N200.pqi
        frente de calcita em equilibrio a 50 C, 150 atm, NaCl 2.5568 mol/kgw, pitzer.dat.
        Duas simulacoes por arquivo: dispersividade 0 e alpha_num(N, Cr=1) = dx.
  v06_C2_50C_lin25_N100.pqi
        igual, com o influente contendo 25 % do CO2 total dissolvido (MIX salmoura saturada em CO2
        x salmoura sem CO2), so alpha = 0.
  v06_batch_linearidade.pqi
        Ca em sistema FECHADO (calcita em equilibrio com o influente sem CO2(g) fixo), em funcao da
        fracao f do CO2 total dissolvido (0.07, 0.25, 0.5, 1); confere o patamar das colunas.
Copias da bateria (so a linha DATABASE muda: caminho absoluto local do pitzer.dat; 3.9 -> CLI 3.8.6):
  C2_frente_calcita_eq.pqi, C2_frente_calcita_eq_acelerada.pqi   (03_transporte_reativo_1D/)

Convencao de unidades da coluna (L = 5, mesmos numeros do saltfines):
  comprimento da celula dx = 5/N (m); velocidade v = u/phi0 = 1/0.3 por unidade de tempo;
  um deslocamento (shift) por passo do saltfines: -time_step = phi0*dx/u = 0.3*dx (s), de modo que
  TOTAL_TIME = t do saltfines; alpha_num do DG0 implicito com Cr = 1 e dx(1+Cr)/2 = dx.
Horizonte: t = 20.1 (multiplo da frequencia de saida; a matriz pede t = 20).
Calcita: n_cal = n_vol * v_b0 / V_cal, n_vol = 0.05/0.30 (5 % do volume total, phi0 = 0.30),
  v_b0 = volume da salmoura m0 sem CO2 por kgw (V01, pitzer 150 atm), V_cal = 36.9 cm3/mol.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import shutil
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
BAT = vc.BATERIA + "/03_transporte_reativo_1D"

T = 50.0
P = 150.0
M0 = 2.5568
LOGP = 2.176091                     # log10(150)
PHI0 = 0.30
U = 1.0
L = 5.0
V_CAL = 36.9
N_VOL = 0.05 / 0.30
T_END = 20.1
CASOS_N = (50, 100, 200)


def v_b0():
    d = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]
    return d["pitzer_150atm"]["v_b0"]


def n_cal():
    return N_VOL * v_b0() / V_CAL


def cabecalho(titulo):
    return (f"# {titulo}\n# Gerado por V06_dissolucao_mineral/gera_pqi.py (nao editar a mao)\n"
            f"DATABASE {vc.DB_PITZER}\n")


def m_co2_sat():
    d = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]
    return d["pitzer_150atm"]["m_CO2"]


def blocos_agua(frac_co2):
    """Agua de formacao (solution 102) e influente (solution 0)."""
    t = (f"SOLUTION 100 NaCl {M0}\n units mol/kgw\n temp {T}\n pressure {P}\n pH 7.0\n"
         f" Na {M0}\n Cl {M0}\nEND\n")
    # agua de formacao: calcita + CO2(g) SI -1 (mesmo procedimento de V01)
    t += ("USE solution 100\nEQUILIBRIUM_PHASES 101\n Calcite 0 10\n CO2(g) -1.00 10\n"
          "SAVE solution 102\nEND\n")
    if frac_co2 >= 1.0:
        # influente saturado em CO2 a 150 atm, sem Ca
        t += (f"USE solution 100\nEQUILIBRIUM_PHASES 100\n CO2(g) {LOGP:.6f} 50\nSAVE solution 0\nEND\n")
    else:
        # influente com a fracao frac_co2 do CO2 total da salmoura saturada (m_CO2 de V01), sem Ca.
        # ATENCAO: o numero da REACTION (1000) fica acima do numero de celulas; um bloco REACTION 1 persiste
        # entre simulacoes e o TRANSPORT o aplicaria a celula 1 a cada shift (erro encontrado na 1a versao)
        t += (f"# CO2 total = {frac_co2:.4f} x {m_co2_sat():.6f} mol/kgw\n"
              f"USE solution 100\nUSE reaction 1000\nREACTION 1000\n CO2 1\n {frac_co2 * m_co2_sat():.8f} moles\n"
              "SAVE solution 0\nEND\n")
    t += "PRINT\n -reset false\n -user_print true\nEND\n"
    return t


CAB_PUNCH = ("SELECTED_OUTPUT 1\n -file {arq}\n -reset false\n -high_precision true\n")
HEAD = (" -headings sim alpha_m shift cell x_m t_s pH Ca_mol/kgw C4_mol/kgw calcita_mol/kgw SI_calcita\n")


def sim(k, N, alpha, shifts, freq, ncal, primeira, arq):
    dx = L / N
    dt = PHI0 * dx / U
    t = f"COPY solution 102 1-{N}\nEQUILIBRIUM_PHASES 1-{N}\n Calcite 0 {ncal:.6f}\nREACTION_PRESSURE 1-{N}\n {P}\nEND\n"
    if primeira:
        t += CAB_PUNCH.format(arq=arq)
    t += "USER_PUNCH 1\n" + HEAD + " -start\n"
    t += f" 10 alpha = {alpha:.8f}\n"
    t += (' 20 PUNCH SIM_NO, alpha, STEP_NO, CELL_NO, DIST, TOTAL_TIME, -LA("H+"), TOT("Ca"), TOT("C(4)"),'
          ' EQUI("Calcite"), SI("Calcite")\n -end\n')
    t += (f"TRANSPORT\n -cells {N}\n -lengths {N}*{dx:.8f}\n -shifts {shifts}\n -time_step {dt:.8f}\n"
          f" -initial_time 0\n -dispersivities {N}*{alpha:.8f}\n -diffusion_coefficient 0\n"
          f" -boundary_conditions flux flux\n -correct_disp false\n -punch_cells 1-{N}\n"
          f" -punch_frequency {freq}\n -print_cells 1\n -print_frequency {shifts}\nEND\n")
    return t


def shifts_freq(N):
    freq = N // 5
    dt = PHI0 * (L / N) / U
    sh = int(round(T_END / dt / freq)) * freq
    return sh, freq


def gera_coluna(N, frac_co2, alphas, nome, pasta=None):
    nc = n_cal()
    sh, freq = shifts_freq(N)
    arq = nome + ".sel"
    txt = cabecalho(f"V06 frente de calcita em equilibrio, 50 C, 150 atm, NaCl {M0} m, N = {N}, "
                    f"CO2 influente = {frac_co2:.2f} do total saturado")
    txt += (f"# n_cal = {nc:.6f} mol/kgw; shifts = {sh} (t = {sh * PHI0 * (L / N) / U:.3f}); "
            f"alphas = {alphas}\n")
    txt += blocos_agua(frac_co2)
    for k, a in enumerate(alphas):
        txt += f"# ---------------- sim {k + 1}: alpha = {a:.6f} m\n"
        txt += sim(k, N, a, sh, freq, nc, k == 0, arq)
    open(os.path.join(pasta or PQI, nome + ".pqi"), "w", newline="\n").write(txt)
    return nome


def gera_batch():
    """Ca fechado em funcao da fracao de CO2 total (sem CO2(g) fixo durante a dissolucao).
    Cada simulacao 'USE solution 100 + REACTION CO2 + EQUILIBRIUM_PHASES Calcite' gera as linhas
    i_soln (antes) e react (depois de adicionar o CO2 e equilibrar a calcita)."""
    txt = cabecalho("V06 linearidade: Ca em sistema fechado (calcita) contra a fracao do CO2 total dissolvido")
    txt += (f"SOLUTION 100\n units mol/kgw\n temp {T}\n pressure {P}\n pH 7.0\n Na {M0}\n Cl {M0}\nEND\n")
    sel = ("SELECTED_OUTPUT 1\n -file v06_batch_linearidade.sel\n -reset false\n -high_precision true\n"
           " -simulation true\n -state true\n")
    for k, f in enumerate((0.07, 0.25, 0.5, 1.0)):
        txt += f"# fracao {f} do CO2 total saturado ({f * m_co2_sat():.8f} mol/kgw)\n"
        txt += "USE solution 100\n"
        txt += f"REACTION 1\n CO2 1\n {f * m_co2_sat():.8f} moles\n"
        txt += "EQUILIBRIUM_PHASES 1\n Calcite 0 10\n"
        txt += (sel if k == 0 else "") + ("USER_PUNCH 1\n -headings frac c4 ca ph rho vol aw\n -start\n"
                f' 10 PUNCH {f:.6f}, TOT("C(4)"), TOT("Ca"), -LA("H+"), RHO, SOLN_VOL, ACT("H2O")\n -end\n')
        txt += "END\n"
    open(os.path.join(PQI, "v06_batch_linearidade.pqi"), "w", newline="\n").write(txt)


def copia_bateria(nome):
    txt = open(os.path.join(BAT, nome), encoding="ascii", errors="strict").read().replace("\r\n", "\n")
    linhas = txt.split("\n")
    assert linhas[0].startswith("DATABASE")
    linhas[0] = "DATABASE " + vc.DB_PITZER
    open(os.path.join(PQI, nome), "w", newline="\n").write("\n".join(linhas))


def main():
    os.makedirs(PQI, exist_ok=True)
    out = []
    # uma simulacao TRANSPORT por arquivo (duas no mesmo arquivo deram dispersao inativa em N = 200:
    # ver LEIAME, secao de achados); o arquivo de duas simulacoes de N = 200 fica em pqi/diagnostico/
    for N in CASOS_N:
        out.append(gera_coluna(N, 1.0, [0.0], f"v06_C2_50C_N{N:03d}_a0"))
        out.append(gera_coluna(N, 1.0, [L / N], f"v06_C2_50C_N{N:03d}_adx"))
    out.append(gera_coluna(100, 0.25, [0.0], "v06_C2_50C_lin25_N100_a0"))
    os.makedirs(os.path.join(PQI, "diagnostico"), exist_ok=True)
    gera_coluna(200, 1.0, [0.0, L / 200], "v06_C2_50C_N200_2sims", pasta=os.path.join(PQI, "diagnostico"))
    # diagnosticos da anomalia (auditoria r1, item menor 7): ordem trocada e mesma dispersividade duas vezes
    gera_coluna(200, 1.0, [L / 200, 0.0], "v06_C2_50C_N200_2sims_troca", pasta=os.path.join(PQI, "diagnostico"))
    gera_coluna(200, 1.0, [L / 200, L / 200], "v06_C2_50C_N200_2sims_igual", pasta=os.path.join(PQI, "diagnostico"))
    gera_batch()
    out.append("v06_batch_linearidade")
    for n in ("C2_frente_calcita_eq.pqi", "C2_frente_calcita_eq_acelerada.pqi"):
        copia_bateria(n)
        out.append(n[:-4])
    json.dump({"n_cal": n_cal(), "v_b0": v_b0(), "T_end": T_END, "arquivos": out,
               "shifts": {str(N): shifts_freq(N) for N in CASOS_N}},
              open(os.path.join(PQI, "manifesto_pqi.json"), "w"), indent=1)
    print("gerados:", out, " n_cal =", n_cal())


if __name__ == "__main__":
    main()
