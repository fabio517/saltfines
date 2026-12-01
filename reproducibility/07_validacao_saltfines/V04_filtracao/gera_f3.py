# -*- coding: utf-8 -*-
"""V04 - gerador das entradas PHREEQC da filtracao profunda de finos (F3 e variante amplificada).

Uso:
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V04_filtracao
    python3 gera_f3.py

Escreve em pqi/ (ASCII puro; so a linha DATABASE do arquivo da bateria e trocada na copia fiel):
  F3_bateria_copia.pqi        copia fiel de 05_finos_e_troca_ionica/F3_filtracao_profunda.pqi com a
                              linha DATABASE trocada para o pitzer.dat do CLI 3.8.6 (ponte com a bateria).
  v04a_F3_N{40,80,160,320}.pqi  F3 linear, cenario do saltfines (50 C, 150 atm, NaCl 2,5568 mol/kgw),
                              L = 2 m, lambda = 2 1/m (lambda L = 4), v = 1 m/d, c0 = 0,1 g/kgw,
                              dx = L/N, 2N shifts (2 PV).
  v04b_filtracao_amplificada_N{40,80,160,320}.pqi
                              como acima, mas com a taxa -lam*vel*c*(1 + B*M)*TOT("water")*TIME,
                              M = reagente retido por kgw (KINETICS), B = 500, c0 = 1e-4 g/kgw.

Diferencas em relacao ao F3 da bateria (listadas tambem no LEIAME.md):
  1. malha N = 40/80/160/320 (a bateria tem N = 40); lengths, time_step e shifts escalam com dx;
  2. cenario 50 C / 150 atm / NaCl 2,5568 mol/kgw (a bateria: 60 C / 148,04 atm / 2 m); o pseudo-soluto
     Fn nao tem quimica, logo o cenario so entra por TOT("water") (verificado: resultados identicos);
  3. sem a segunda simulacao (V2, dispersividade 0,05 m) e sem USER_GRAPH;
  4. USER_PUNCH imprime colunas brutas (shift, celula, DIST, TOT(Fn), KIN, TOT(water)) com
     -high_precision true; as comparacoes sao feitas em compara.py;
  5. -punch_frequency N/10 (saida a cada 0,1 PV) e impressao de celulas desligada (o .pqo de N = 320 com
     -print_frequency 1 teria dezenas de milhoes de linhas);
  6. COPY cell/kinetics de armazenamento removidos (so serviam a segunda simulacao);
  7. -tol da cinetica: 1e-10 no linear (como na bateria); a variante amplificada usa o valor de TOL_B (1e-12);
     v04b_sens_tol{1e-10,1e-14}_N{40,160}.pqi repetem a variante amplificada com outros -tol (sensibilidade).
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os
import re
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
ORIG = os.path.join(vc.BATERIA, "05_finos_e_troca_ionica", "F3_filtracao_profunda.pqi")

L_M = 2.0                      # m
LAM = 2.0                      # 1/m
VEL = 1.0 / 86400.0            # m/s  (1 m/d)
C0_A = 0.1                     # g/kgw
C0_B = 1.0e-4                  # g/kgw
B_AMP = 500.0
NS = (40, 80, 160, 320)
TOL_A = "1e-10"
TOL_B = "1e-12"
NACL = 2.5568                  # mol/kgw (13 %p)


def cabecalho(titulo, nota):
    return (f"DATABASE {vc.DB_PITZER}\nTITLE {titulo}\n"
            f"# V04 (validacao saltfines x PHREEQC). {nota}\n"
            "# Gerado por gera_f3.py. Pseudo-elemento Fn (gfw = 1): 1 mol de Fn = 1 g de finos.\n")


def pqi(N, variante, tol=None):
    dx = L_M / N
    dt_s = dx / VEL
    c0 = C0_A if variante == "a" else C0_B
    tol = tol or (TOL_A if variante == "a" else TOL_B)
    amp = variante == "b"
    t = cabecalho(
        f"V04 {'F3 linear' if not amp else 'F3 amplificado (1 + B M)'}, N = {N}",
        "dc/dt + v dc/dx = -lam v c (1 + B M), dM/dt = lam v c (1 + B M); c(0,t) = c0; "
        + ("B = 0." if not amp else f"B = {B_AMP:g}."))
    t += "PRINT\n -reset false\n -user_print true\n"
    t += "SOLUTION_MASTER_SPECIES\n Fn Fn 0 Fn 1.0\nSOLUTION_SPECIES\n Fn = Fn\n log_k 0\n"
    t += "RATES\nFines_ret\n -start\n 10 lam = PARM(1)\n 20 vel = PARM(2)\n 30 c = TOT(\"Fn\")\n"
    if amp:
        t += (" 40 IF c <= 0 THEN GOTO 90\n 50 mret = M / TOT(\"water\")\n"
              " 60 SAVE -lam * vel * c * (1 + PARM(3) * mret) * TOT(\"water\") * TIME\n 70 END\n 90 SAVE 0\n")
    else:
        t += (" 40 IF c <= 0 THEN GOTO 70\n 50 SAVE -lam * vel * c * TOT(\"water\") * TIME\n 60 END\n"
              " 70 SAVE 0\n")
    t += " -end\nEND\n"
    base = (f" units mol/kgw\n temp 50\n pressure 150\n pH 7 charge\n Na {NACL}\n Cl {NACL}\n")
    t += "SOLUTION 0 Influente_com_finos\n" + base + f" Fn {c0:g}\n"
    t += f"SOLUTION 1-{N} Salmoura_sem_finos\n" + base + "END\n"
    t += (f"KINETICS 1-{N}\n Fines_ret\n  -formula Fn 1\n  -m 0\n  -parms {LAM:g} {VEL:.14e} "
          f"{B_AMP if amp else 0.0:g}\n  -tol {tol}\nEND\n")
    t += ("SELECTED_OUTPUT 1\n -file sel.out\n -reset false\n -high_precision true\n"
          "USER_PUNCH 1\n -headings shift cell dist_m c_Fn kin_Fn water_kg\n -start\n"
          " 10 IF DIST <= 0 THEN GOTO 1000\n"
          " 20 PUNCH STEP_NO, CELL_NO, DIST, TOT(\"Fn\"), KIN(\"Fines_ret\"), TOT(\"water\")\n"
          " 1000 REM fim\n -end\n")
    t += (f"TRANSPORT\n -cells {N}\n -lengths {N}*{dx:.10g}\n -shifts {2 * N}\n -time_step {dt_s:.10g}\n"
          " -flow_direction forward\n -boundary_conditions flux flux\n"
          f" -dispersivities {N}*0\n -correct_disp false\n -diffusion_coefficient 0\n"
          f" -punch_cells 1-{N}\n -punch_frequency {N // 10}\n -print_cells 1\n -print_frequency {2 * N}\nEND\n")
    return t


def copia_fiel():
    txt = open(ORIG, encoding="ascii", errors="strict", newline="").read().replace("\r\n", "\n")
    linhas = txt.split("\n")
    linhas[0] = f"DATABASE {vc.DB_PITZER}"
    assert linhas[0].startswith("DATABASE")
    return "\n".join(linhas)


def main():
    os.makedirs(PQI, exist_ok=True)
    arqs = []
    p = os.path.join(PQI, "F3_bateria_copia.pqi")
    open(p, "w", newline="\n").write(copia_fiel())
    arqs.append(p)
    for N in NS:
        for v, nome in (("a", f"v04a_F3_N{N}.pqi"), ("b", f"v04b_filtracao_amplificada_N{N}.pqi")):
            p = os.path.join(PQI, nome)
            open(p, "w", newline="\n").write(pqi(N, v))
            arqs.append(p)
    # sensibilidade da variante amplificada a tolerancia da cinetica do PHREEQC (-tol)
    for N in (40, 160):
        for tol in ("1e-10", "1e-14"):
            p = os.path.join(PQI, f"v04b_sens_tol{tol}_N{N}.pqi")
            open(p, "w", newline="\n").write(pqi(N, "b", tol=tol))
            arqs.append(p)
    for p in arqs:
        ok, txt = vc.checa_ascii(p, levantar=False)
        print(("OK  " if ok else "FALHA ") + os.path.basename(p))
        if not ok:
            print(txt)
            sys.exit(1)


if __name__ == "__main__":
    main()
