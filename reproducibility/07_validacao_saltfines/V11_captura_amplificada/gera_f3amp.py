# -*- coding: utf-8 -*-
"""V11 - gerador das entradas PHREEQC da filtracao de finos amplificada pelo sal (F3 amplificado, tendencias do F4).

Uso:
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V11_captura_amplificada
    python3 extrai_perfis.py     # perfis de Sa (uma vez)
    python3 gera_f3amp.py

Escreve em pqi/ (ASCII puro, conferido por 00_ferramentas/checar_pqi.py) uma entrada por
(perfil, variante, lambda, b, N, c0) e pqi/manifesto_pqi.json. Nome:
    v11_F3amp_<perfil>_<variante>_l<lambda>_b<b>_N<N>_c<c0>.pqi
Variantes:
    sal   amplificacao so pelo sal (F4): taxa = lam g lam_amp vel c W, g = (phi0 - sa - phiR)/(phi0 - phiR),
          lam_amp = 1 + b sa/phi0 ; SEM o termo em M (captura de coeficiente congelado). N + 5 shifts
          (o regime permanente do PHREEQC e uma translacao exata: a frente chega na celula i no shift i).
          c0 = 1 mol/kgw (a lei e linear sem o termo em M; o PHREEQC resolve Fn com erro absoluto ~3e-14,
          de modo que c0 grande preserva a precisao relativa nas caudas, E ~ 1e-8).
    full  com a realimentacao por Sf: g = (phi0 - sa - phi0 M - phiR)/(phi0 - phiR) e
          lam_amp = 1 + b sa/phi0 + b M, M = retido por kgw (= Sf/phi0 do saltfines). 3 transitos = 3N shifts.

Derivado de 05_finos_e_troca_ionica/F3_filtracao_profunda.pqi (as mesmas SOLUTION_MASTER_SPECIES/SOLUTION_SPECIES,
a mesma estrutura RATES/KINETICS/TRANSPORT). Diferencas em relacao ao F3 da bateria (tambem no LEIAME.md):
  1. malha N celulas de dx = L/N, L = 8 (unidades do modelo lidas como m e como s no tempo); sa_i por celula em
     -parms (perfil congelado do saltfines, amostrado em (i - 1/2) dx); celulas contiguas com os mesmos parametros
     dividem um bloco KINETICS;
  2. velocidade intersticial vel = u/phi0 = 1/0,3 e -time_step = dx/vel = phi0 dx/u (o dt do saltfines com Cr = 1);
  3. taxa Fines_ret = lam g (1 + b sa/phi0 [+ b M]) vel c W, com g e M como acima (PARM(7) = 1 liga o termo em M);
  4. cenario 50 C / 150 atm / NaCl 2,5568 mol/kgw (a bateria: 60 C / 148,04 atm / 2 m); Fn nao tem quimica;
  5. sem V2 (dispersao), sem COPY, sem USER_GRAPH; USER_PUNCH imprime colunas brutas; -tol 1e-12;
  6. saida (-punch_frequency) em N, 2N, 3N shifts na variante full e uma vez (N + 5) na variante sal.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import itertools
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.join(RAIZ, "V11_captura_amplificada"))
from comum import vcomum as vc  # noqa: E402
import v11_comum as V  # noqa: E402

PQI = os.path.join(V.AQUI, "pqi")
NACL = 2.5568
VEL = V.U / V.PHI0
TOL = "1e-12"
NS = (80, 160, 320, 640)
LB = [(0.5, 0.0), (0.5, 5.0), (0.5, 20.0), (2.5, 0.0), (2.5, 5.0), (2.5, 20.0)]


def nome(perfil, var, lam, b, N, c0):
    return f"v11_F3amp_{perfil}_{var}_l{lam:g}_b{b:g}_N{N}_c{c0:g}"


def texto(perfil, var, lam, b, N, c0):
    dx = V.L / N
    dt = dx / VEL
    xc = [(i + 0.5) * dx for i in range(N)]
    sa = V.sa_em(perfil, xc)
    full = var == "full"
    shifts = 3 * N if full else N + 5
    freq = N if full else shifts
    t = (f"DATABASE {vc.DB_PITZER}\nTITLE V11 F3 amplificado pelo sal ({var}), {perfil}, lambda = {lam:g}, b = {b:g}, N = {N}\n"
         "# V11 (validacao saltfines x PHREEQC). Gerado por gera_f3amp.py. Pseudo-elemento Fn (gfw = 1).\n"
         "# dc/dt + v dc/dx = -lam g lam_amp v c ; dM/dt = lam g lam_amp v c ; c(0,t) = c0 ; sa_i = Sa congelado por celula.\n"
         "# g = (phi0 - sa - phi0 M - phiR)/(phi0 - phiR) ; lam_amp = 1 + b sa/phi0 + b M (M = 0 na variante sal).\n")
    t += "PRINT\n -reset false\n -user_print true\n"
    t += "SOLUTION_MASTER_SPECIES\n Fn Fn 0 Fn 1.0\nSOLUTION_SPECIES\n Fn = Fn\n log_k 0\n"
    t += ("RATES\nFines_ret\n -start\n"
          " 10 lam = PARM(1)\n 20 vel = PARM(2)\n 30 bb = PARM(3)\n 40 sa = PARM(4)\n 50 phi0 = PARM(5)\n"
          " 60 phir = PARM(6)\n 70 fb = PARM(7)\n 80 c = TOT(\"Fn\")\n 90 IF c <= 0 THEN GOTO 200\n"
          " 100 mret = fb * M / TOT(\"water\")\n"
          " 110 g = (phi0 - sa - phi0 * mret - phir) / (phi0 - phir)\n"
          " 120 IF g < 0 THEN g = 0\n 130 IF g > 1 THEN g = 1\n"
          " 140 amp = 1 + bb * sa / phi0 + bb * mret\n"
          " 150 SAVE -lam * g * amp * vel * c * TOT(\"water\") * TIME\n 160 END\n 200 SAVE 0\n -end\nEND\n")
    base = f" units mol/kgw\n temp 50\n pressure 150\n pH 7 charge\n Na {NACL}\n Cl {NACL}\n"
    t += "SOLUTION 0 Influente_com_finos\n" + base + f" Fn {c0:g}\n"
    t += f"SOLUTION 1-{N} Salmoura_sem_finos\n" + base + "END\n"
    # blocos KINETICS: celulas contiguas com o mesmo sa
    i0 = 1
    for s, grp in itertools.groupby(sa):
        n = len(list(grp))
        i1 = i0 + n - 1
        rng = f"{i0}" if n == 1 else f"{i0}-{i1}"
        t += (f"KINETICS {rng}\n Fines_ret\n  -formula Fn 1\n  -m 0\n  -parms {lam:.16g} {VEL:.16e} {b:.16g} "
              f"{s:.16e} {V.PHI0:.16g} {V.PHI_MIN:.16e} {1 if full else 0}\n  -tol {TOL}\n")
        i0 = i1 + 1
    t += "END\n"
    t += ("SELECTED_OUTPUT 1\n -file sel.out\n -reset false\n -high_precision true\n"
          "USER_PUNCH 1\n -headings shift cell dist_m c_Fn kin_Fn water_kg\n -start\n"
          " 10 IF DIST <= 0 THEN GOTO 1000\n"
          " 20 PUNCH STEP_NO, CELL_NO, DIST, TOT(\"Fn\"), KIN(\"Fines_ret\"), TOT(\"water\")\n"
          " 1000 REM fim\n -end\n")
    t += (f"TRANSPORT\n -cells {N}\n -lengths {N}*{dx:.16g}\n -shifts {shifts}\n -time_step {dt:.16g}\n"
          " -flow_direction forward\n -boundary_conditions flux flux\n"
          f" -dispersivities {N}*0\n -correct_disp false\n -diffusion_coefficient 0\n"
          f" -punch_cells 1-{N}\n -punch_frequency {freq}\n -print_cells 1\n -print_frequency {shifts}\nEND\n")
    return t


def combos():
    out = []
    for perfil in ("v3", "S1"):
        for lam, b in LB:
            for N in NS:
                out.append((perfil, "sal", lam, b, N, 1.0))
    for lam, b in LB:
        for N in NS:
            for c0 in (1e-5, 1e-3):
                out.append(("v3", "full", lam, b, N, c0))
    for lam, b in ((0.5, 5.0), (2.5, 20.0)):
        for N in NS:
            out.append(("S1", "full", lam, b, N, 1e-5))
    return out


def main():
    os.makedirs(PQI, exist_ok=True)
    man = []
    for c in combos():
        nm = nome(*c)
        p = os.path.join(PQI, nm + ".pqi")
        open(p, "w", newline="\n").write(texto(*c))
        ok, txt = vc.checa_ascii(p, levantar=False)
        if not ok:
            print("FALHA", nm)
            print(txt)
            sys.exit(1)
        perfil, var, lam, b, N, c0 = c
        man.append({"arquivo": nm + ".pqi", "perfil": perfil, "variante": var, "lambda": lam, "b": b, "N": N,
                    "c0": c0, "dx": V.L / N, "dt": V.L / N / VEL, "shifts": (3 * N if var == "full" else N + 5)})
    json.dump(man, open(os.path.join(PQI, "manifesto_pqi.json"), "w"), indent=1)
    print(len(man), "entradas escritas e conferidas (ASCII)")


if __name__ == "__main__":
    main()
