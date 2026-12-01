# -*- coding: utf-8 -*-
"""V02 - gerador das entradas PHREEQC (copias parametrizadas de 03_transporte_reativo_1D/C1_tracador_degrau.pqi).

Uso:
    export OMP_NUM_THREADS=1
    cd .../07_validacao_saltfines/V02_tracador
    python3 gera_c1.py

Escreve em pqi/:
  c1_bateria_degrau.pqi        copia do C1_tracador_degrau.pqi da bateria (so a linha DATABASE muda)
  c1_salmoura_N{N}_{efl|perf}.pqi   N = 50, 100, 200, 400; portador da salmoura do saltfines
                                     (v_l = u/phi0), sims A-D: alpha = 0 e alpha_num(Cr = 0,5; 1; 2)
  c1_gas_Sg{020|035}_N{N}_{efl|perf}.pqi   N = 100, 200, 400; portador do gas (v_g do estado
                                     bifasico congelado), sims A-D com alpha_num,g(Cr_g)
  manifesto_pqi.json           parametros de cada arquivo
`efl` = celula N a cada shift (efluente); `perf` = celulas 1..N a cada N/5 shifts (perfis).

Mapeamento (MATRIZ_VALIDACAO, V02): celula = dx_sf = L/N, -time_step = dx_sf/v_X (Cr = 1 no PHREEQC),
-dispersivities = alpha_num,X = dx_sf (1 + Cr_X)/2, -diffusion_coefficient 0,
-boundary_conditions flux flux, -correct_disp false, 2 PV (2N shifts). Cenario do saltfines:
50 C, 150 atm, NaCl 2,5568 mol/kgw, pitzer.dat; tracador Br 1e-3 mol/kgw (conservativo).
"""
import json
import os
import shutil

import v02_util as U
from v02_util import vc

M0 = 2.5568
BR = 1.0e-3
CAB = """DATABASE {db}
TITLE V02 - tracador conservativo (degrau), {titulo}
# Gerado por V02_tracador/gera_c1.py (nao editar a mao).
# Numeros de SOLUTION 1000/1001 (a bateria usa 100/101 com 50 celulas: com N >= 100 o COPY 1-N
# sobrescreveria a solucao 100).
# Copia parametrizada de 03_transporte_reativo_1D/C1_tracador_degrau.pqi (bateria).
# Cenario: 50 C, 150 atm, NaCl {m0} mol/kgw; tracador Br {br} mol/kgw; pitzer.dat.
# Coluna: {n} celulas de dx = {dx:.10g} (unidades do modelo, L = 100), v = {v:.12g}, -time_step = dx/v = {dtp:.12g}
# Portador: {portador}. Simulacoes A-D: alpha = 0 e alpha_num = dx (1 + Cr)/2 para Cr = {crs}
# Modo {modo}: {desc}
# Colunas: sim, alpha, shift, cell, x, t, c (= Br/Br_influente)
SOLUTION 1000 influente com tracador (Br)
 units mol/kgw
 temp 50
 pressure 150
 pH 7 charge
 Na {m0}
 Cl {m0}
 Br {br}
SOLUTION 1001 salmoura de fundo (sem tracador)
 units mol/kgw
 temp 50
 pressure 150
 pH 7 charge
 Na {m0}
 Cl {m0}
END
PRINT
 -reset false
END
"""


def bloco(k, alpha, n, dx, dtp, modo, arquivo):
    letra = "ABCD"[k]
    t = f"# ---------------- sim {letra}: alpha = {alpha:.10g}\n"
    t += f"COPY solution 1001 1-{n}\nCOPY solution 1000 0\nEND\n"
    if k == 0:
        t += f"SELECTED_OUTPUT 1\n -file {arquivo}\n -reset false\n -high_precision true\n"
    t += "USER_PUNCH 1\n -headings sim alpha shift cell x t c\n -start\n"
    t += f" 10 alpha = {alpha:.12g}\n"
    t += ' 20 PUNCH SIM_NO, alpha, STEP_NO, CELL_NO, DIST, TOTAL_TIME, TOT("Br") / %g\n' % BR
    t += " -end\n"
    if modo == "efl":
        cel, freq = str(n), 1
    else:
        cel, freq = f"1-{n}", n // 5
    t += (f"TRANSPORT\n -shifts {2 * n}\n -initial_time 0\n -cells {n}\n -lengths {n}*{dx:.12g}\n"
          f" -time_step {dtp:.12g}\n -dispersivities {n}*{alpha:.12g}\n -diffusion_coefficient 0\n"
          f" -boundary_conditions flux flux\n -correct_disp false\n -punch_cells {cel}\n"
          f" -punch_frequency {freq}\n -print_cells 1\n -print_frequency {10 * n}\nEND\n")
    return t


def gera(nome, n, v, crs, portador, titulo, modo, man):
    dx = U.L / n
    dtp = dx / v
    alphas = [0.0] + [U.alpha_num(dx, c) for c in crs]
    desc = ("celula N a cada shift (efluente)" if modo == "efl"
            else f"celulas 1..N a cada {n // 5} shifts (perfis)")
    arquivo = f"{nome}_{modo}.sel"
    txt = CAB.format(db=vc.DB_PITZER, titulo=titulo, m0=M0, br=BR, n=n, dx=dx, v=v, dtp=dtp,
                     portador=portador, crs=", ".join(f"{c:g}" for c in crs), modo=modo, desc=desc)
    for k, a in enumerate(alphas):
        txt += bloco(k, a, n, dx, dtp, modo, arquivo)
    assert all(ord(ch) < 128 for ch in txt)
    caminho = os.path.join(U.PQI, f"{nome}_{modo}.pqi")
    with open(caminho, "w", newline="\n") as fh:
        fh.write(txt)
    man[f"{nome}_{modo}"] = {"N": n, "dx": dx, "v": v, "time_step": dtp, "alphas": alphas, "crs": list(crs),
                             "portador": portador, "modo": modo, "arquivo_sel": arquivo}


def main():
    os.makedirs(U.PQI, exist_ok=True)
    man = {}
    # copia da bateria, so a linha DATABASE muda
    src = open(U.C1_PQI, encoding="ascii", errors="replace").read().replace("\r\n", "\n").split("\n")
    out = []
    for l in src:
        out.append("DATABASE " + vc.DB_PITZER if l.strip().upper().startswith("DATABASE") else l)
    with open(os.path.join(U.PQI, "c1_bateria_degrau.pqi"), "w", newline="\n") as fh:
        fh.write("\n".join(out))
    man["c1_bateria_degrau"] = {"origem": U.C1_PQI, "nota": "cenario da bateria (60 C, 148,04 atm, 2 m); so DATABASE trocada"}

    v_l = U.U / U.PHI0
    for n in U.NS_A:
        for modo in ("efl", "perf"):
            gera(f"c1_salmoura_N{n}", n, v_l, U.CRS, "salmoura, psi_l = 1 (v_l = u/phi0)", "portador da salmoura",
                 modo, man)
    est = U.estados_bifasicos(refazer=True)
    for Sg in U.SG_B:
        e = est[f"{Sg:.2f}"]
        for n in U.NS_B:
            for modo in ("efl", "perf"):
                gera(f"c1_gas_{U.tag_sg(Sg)}_N{n}", n, e["v_g"], U.CRS,
                     f"gas, psi_g = f/S_g (S_g = {Sg:.2f}, v_g = {e['v_g']:.6f})", f"portador do gas, S_g = {Sg:.2f}",
                     modo, man)
    with open(os.path.join(U.PQI, "manifesto_pqi.json"), "w") as fh:
        json.dump(man, fh, indent=1)
    print(len(man) - 1, "arquivos gerados em", U.PQI)


if __name__ == "__main__":
    main()
