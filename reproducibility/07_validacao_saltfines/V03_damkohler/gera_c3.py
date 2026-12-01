# -*- coding: utf-8 -*-
"""V03 - gera as entradas PHREEQC (ASCII puro) em V03_damkohler/pqi/.

Arquivos gerados (nao editar a mao; rodar de novo este script):
  C3_taxa_linear_bateria.pqi   copia de 03_transporte_reativo_1D/C3_taxa_linear.pqi; so a linha DATABASE
                               muda (pitzer.dat local do CLI 3.8.6). 50 celulas, Da = 0.1 / 1 / 10.
  c3_N050.pqi ... c3_N400.pqi  mesma coluna fisica (L = 1 m, v = 1e-4 m/s, k = 5e-4 / 5e-3 / 5e-2 1/s,
                               Calcite_lin, Ca_eq = 0.036053 mol/kgw) com N = 50, 100, 200, 400 celulas.
                               dx = 1/N m, time_step = dx/v (Courant 1, deslocamento exato), shifts = N + 10
                               (o perfil estacionario se forma em N shifts; N = 50 reproduz os 60 shifts da
                               bateria). Da por celula = k dx/v = 0.1 / 1 / 10 em N = 50 e cai a metade a cada
                               dobra de N. Diferencas em relacao a C3_taxa_linear.pqi (alem do tamanho):
                               sem USER_GRAPH (nao existe no CLI), SELECTED_OUTPUT com -high_precision true e
                               gravado so no ultimo shift (-punch_frequency = shifts), sem impressao de
                               celulas no .pqo, e colunas Da, ya, face calculadas com N e dx do arquivo.
  manifesto_pqi.json           numero de simulacao -> (N, Da por celula, k, nominal)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os

RAIZ = RP.CCS_STR
AQUI = os.path.dirname(os.path.abspath(__file__))
DB = (RP.PHREEQC_DATABASE_DIR + "/pitzer.dat")
BAT = os.path.join(RAIZ, "03_transporte_reativo_1D", "C3_taxa_linear.pqi")

L, V = 1.0, 1.0e-4
CAEQ = 0.036053
KS = [(0.1, 5.0e-4), (1.0, 5.0e-3), (10.0, 5.0e-2)]      # (Da nominal em N = 50, k em 1/s)
NS = [50, 100, 200, 400]

CABECALHO = """DATABASE {db}
TITLE V03 - C3 taxa linear no deficit, N = {n} celulas (Da por celula {das})
# Gerado por V03_damkohler/gera_c3.py a partir de 03_transporte_reativo_1D/C3_taxa_linear.pqi.
# Coluna fisica fixa: L = 1 m, v = 1e-4 m/s, k = 5e-4 / 5e-3 / 5e-2 1/s, Ca_eq = 0.036053 mol/kgw.
# dx = {dx} m; time_step = dx/v = {dt} s; shifts = {sh} (estacionario em N shifts).
# Da por celula = k dx/v; face de saida da celula i em x = i dx; solucao analitica Ca_eq (1 - exp(-Da i)).
RATES
Calcite_lin
 -start
 1 REM taxa linear no deficit de Ca (so para teste com solucao analitica)
 2 REM PARM(1) = k (1/s), PARM(2) = Ca_eq (mol/kgw)
 10 rate = PARM(1) * (PARM(2) - TOT("Ca")) * TOT("water")
 20 SAVE rate * TIME
 -end
END
SOLUTION 1000 salmoura de formacao NaCl 2 m (base)
 units mol/kgw
 temp 60
 pressure 148.04   # atm = 150 bar
 pH 7 charge
 Na 2.0
 Cl 2.0
 C(4) 1e-3
END
USE solution 1000
EQUILIBRIUM_PHASES 1000   # influente saturado em CO2 a 150 bar (numero 1000 > celulas)
 CO2(g) 2.1704 50         # log10(148.04 atm)
SAVE solution 0
END
USE solution 1000
EQUILIBRIUM_PHASES 1001   # agua inicial: calcita + CO2(g) 0.1 atm (antes da injecao)
 CO2(g) -1.0 10
 Calcite 0 10
SAVE solution 1002
END
PRINT
 -reset false
 -user_print true
END
"""

SIM = """# ---------------- sim {sim}: Da = {da:g} por celula (k = {k:g} 1/s), N = {n}
COPY solution 0 1-{n}
KINETICS 1-{n}
Calcite_lin
 -formula CaCO3 1
 -m0 1000   # mol/kgw (7.13 na bateria); a lei linear nao depende de M, mas 7.13 se esgota na celula 1 apos ~276 shifts
 -parms {k:g} {caeq:g}   # k (1/s), Ca_eq (mol/kgw)
REACTION_PRESSURE 1-{n}
 148.04   # atm = 150 bar
END
SELECTED_OUTPUT 1
 -file c3_N{n:03d}_sim{sim}.sel
 -reset false
 -high_precision true
USER_PUNCH 1
 -headings sim Da shift cell x_face_m t_s Ca_mol/kgw Ca_analit_linear
 -start
 10 Da = {da:.12g}
 20 xf = CELL_NO * {dx:.12g}
 30 ya = {caeq:g} * (1 - EXP(-Da * CELL_NO))
 40 PUNCH SIM_NO, Da, STEP_NO, CELL_NO, xf, TOTAL_TIME, TOT("Ca"), ya
 -end
TRANSPORT
 -cells {n}
 -lengths {n}*{dx:.12g}
 -shifts {sh}
 -time_step {dt:.12g}   # s = dx/v
 -initial_time 0
 -dispersivities {n}*0
 -diffusion_coefficient 0
 -boundary_conditions flux flux
 -correct_disp false
 -punch_cells 1-{n}
 -punch_frequency {sh}
 -print_cells 1
 -print_frequency {sh}
END
"""


def gera(n):
    dx, dt, sh = L / n, L / n / V, n + 10
    das = [da * 50.0 / n for da, _ in KS]
    txt = CABECALHO.format(db=DB, n=n, das="/".join(f"{d:g}" for d in das), dx=f"{dx:g}", dt=f"{dt:g}", sh=sh)
    man = {}
    for j, (da50, k) in enumerate(KS, start=1):
        da = k * dx / V
        assert abs(da - da50 * 50.0 / n) < 1e-12
        # a partir da 2a simulacao o SELECTED_OUTPUT e redefinido (arquivo novo por simulacao)
        txt += SIM.format(sim=j, da=da, k=k, n=n, dx=dx, dt=dt, sh=sh, caeq=CAEQ)
        man[j] = {"N": n, "Da": da, "k": k, "Da_nominal_N50": da50, "dx_m": dx, "dt_s": dt, "shifts": sh,
                  "arquivo_sel": f"c3_N{n:03d}_sim{j}.sel"}
    return txt, man


def main():
    os.makedirs(os.path.join(AQUI, "pqi"), exist_ok=True)
    bat = open(BAT, "rb").read().decode("ascii").replace("\r\n", "\n").split("\n")
    assert bat[0].startswith("DATABASE")
    bat[0] = "DATABASE " + DB
    with open(os.path.join(AQUI, "pqi", "C3_taxa_linear_bateria.pqi"), "w", newline="\n") as fh:
        fh.write("\n".join(bat))
    manifesto = {"C3_taxa_linear_bateria": {"descricao": "copia da bateria; so a linha DATABASE muda"}}
    for n in NS:
        txt, man = gera(n)
        nome = f"c3_N{n:03d}"
        open(os.path.join(AQUI, "pqi", nome + ".pqi"), "w", newline="\n").write(txt)
        manifesto[nome] = man
    json.dump(manifesto, open(os.path.join(AQUI, "pqi", "manifesto_pqi.json"), "w"), indent=1)
    print("pqi gerados:", sorted(os.listdir(os.path.join(AQUI, "pqi"))))


if __name__ == "__main__":
    main()
