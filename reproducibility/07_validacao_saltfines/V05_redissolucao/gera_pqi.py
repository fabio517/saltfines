# -*- coding: utf-8 -*-
"""V05 - gera os .pqi de pqi/ (ASCII) e confere cada um com 00_ferramentas/checar_pqi.py.

Arquivos:
  v05_B5b_50C.pqi / v05_B5c_50C.pqi      arquivos canonicos pedidos pela matriz (n = 1.6029 mol/kgw, N = 80)
  v05_<infl>_50C_<tag>_N<N>.pqi          familia parametrica (n, N); <infl> = B5b (salmoura 2.5568 m) ou B5c (0.001 m)
  v05_<infl>_50C_<tag>_co2_N40.pqi       sensibilidade com CO2(g) (log10 P = 2.176091, 1 mol residual por celula)
  B5b_frente_halita_salmoura_bateria60C.pqi, B5c_frente_halita_agua_doce_bateria60C.pqi
                                          copias dos .pqi da bateria (02_secagem_e_sal/); SO a linha DATABASE muda
Adaptacoes em relacao a bateria (B5b/B5c): 50 C e 150 atm (pressure 150, pitzer, sem CO2); influente 2.5568 m / 0.001 m;
celula inicial = 1 kgw de agua em equilibrio com halita (m_sat do pitzer) com Halite 0 n; N celulas de 1/N m;
saida de TODAS as celulas a CADA shift (punch_frequency 1); -dispersivities 0, -diffusion_coefficient 0, flux flux.
"""
import os
import sys

import casos as cs
from comum import vcomum as vc

PQI = os.path.join(cs.AQUI, "pqi")
FRAC_FRENTE = 0.92             # shifts suficientes para a frente alcancar 0.92 N (a metrica usa 0.2-0.8 N)


def n_shifts(N, n, dm):
    return int(-(-FRAC_FRENTE * N * (n + dm) / dm // 1)) + 2


def texto(infl, n, N, co2=False, nome=""):
    dm = cs.M_SAT - cs.M_IN[infl]
    S = n_shifts(N, n, dm)
    m_in = cs.M_IN[infl]
    arq = nome.replace(".pqi", "") + ".sel"
    gas = " CO2(g) 2.176091 50\n" if co2 else ""
    L = []
    a = L.append
    a(f"DATABASE {vc.DB_PITZER}")
    a(f"TITLE V05 {infl}: frente de redissolucao da halita, 50 C, 150 atm, pitzer, N={N}, n={n:.6f} mol/kgw"
      + (", com CO2(g)" if co2 else ""))
    a("# Gerado por V05_redissolucao/gera_pqi.py (nao editar a mao).")
    a(f"# Adaptado de 02_secagem_e_sal/{'B5b_frente_halita_salmoura' if infl == 'B5b' else 'B5c_frente_halita_agua_doce'}.pqi:")
    a("#   50 C / 150 atm; influente NaCl %s mol/kgw; celula = 1 kgw de salmoura saturada em halita%s + Halite 0 n."
      % (m_in, " e em CO2(g)" if co2 else " (sem CO2)"))
    a("#   n = %.6f mol de halita por kgw de agua de poro; N = %d celulas de %.6g m; %d shifts; adveccao pura (shift exato)."
      % (n, N, 1.0 / N, S))
    a("#   Analitico: v_f/v = Dm/(n + Dm), Dm = m_sat - m_in; posicao de massa x_f = sum_i (n - halita_i)/n (em celulas).")
    a("KNOBS")
    a(" -iterations 800")
    a(" -step_size 10")
    a(" -diagonal_scale true")
    a("SELECTED_OUTPUT 1")
    a(f" -file {arq}")
    a(" -reset false")
    a(" -high_precision true")
    a("USER_PUNCH 1")
    a(" -headings shift cell x_m halita_molkgw mNa_molkgw mCl_molkgw si_halita vol_cm3 mu")
    a(" -start")
    a(f" 10 IF CELL_NO < 1 OR CELL_NO > {N} THEN GOTO 900")
    a(' 20 PUNCH STEP_NO, CELL_NO, DIST, EQUI("Halite"), TOT("Na"), TOT("Cl"), SI("Halite"), SOLN_VOL, MU')
    a(" 900 REM fim")
    a(" -end")
    a("# ---------- influente (solucao 0) ----------")
    a("SOLUTION %d influente" % (1000 if co2 else 0))
    a(" units mol/kgw")
    a(" temp 50")
    a(" pressure 150")
    a(" pH 7.0")
    a(f" Na {m_in}")
    a(f" Cl {m_in}")
    if co2:
        a("EQUILIBRIUM_PHASES 1000")
        a(gas.rstrip("\n"))
    if co2:
        a("SAVE solution 0")
    a("END")
    a("# ---------- agua de poro inicial: saturada em halita%s ----------" % (" e em CO2" if co2 else ""))
    a("SOLUTION 1001 residuo_saturado")
    a(" units mol/kgw")
    a(" temp 50")
    a(" pressure 150")
    a(" pH 7.0")
    a("EQUILIBRIUM_PHASES 1001")
    a(" Halite 0 10")
    if co2:
        a(gas.rstrip("\n"))
    a("SAVE solution 1001")
    a("END")
    a(f"COPY solution 1001 1-{N}")
    a(f"EQUILIBRIUM_PHASES 1-{N}")
    a(f" Halite 0 {n:.8f}   # mol de halita por kgw de agua de poro")
    if co2:
        a(" CO2(g) 2.176091 1.0   # CO2 residual preso nos poros (1 mol por celula, como na bateria)")
    a("END")
    a("TRANSPORT")
    a(f" -cells {N}")
    a(f" -shifts {S}")
    a(f" -lengths {N}*{1.0 / N:.10g}")
    a(" -time_step 3600")
    a(" -flow_direction forward")
    a(" -boundary_conditions flux flux")
    a(f" -dispersivities {N}*0")
    a(" -diffusion_coefficient 0")
    a(f" -punch_cells 1-{N}")
    a(" -punch_frequency 1")
    a(" -print_cells 1")
    a(f" -print_frequency {S}")
    a("END")
    return "\n".join(L) + "\n", S


def escreve(nome, txt):
    p = os.path.join(PQI, nome)
    with open(p, "w", newline="\n", encoding="ascii") as fh:
        fh.write(txt)
    vc.checa_ascii(p)
    return p


def main():
    os.makedirs(PQI, exist_ok=True)
    manifesto = []
    for c in cs.casos_pq():
        for N in c["Ns"]:
            nome = cs.nome_pqi(c, N)
            txt, S = texto(c["infl"], c["n"], N, c["co2"], nome)
            escreve(nome, txt)
            manifesto.append({"arquivo": nome, "id": c["id"], "infl": c["infl"], "m_in": cs.M_IN[c["infl"]],
                              "n": c["n"], "N": N, "shifts": S, "co2": c["co2"]})
    # arquivos canonicos pedidos pela matriz (n = 1.6029, N = 80)
    for infl in ("B5b", "B5c"):
        nome = f"v05_{infl}_50C.pqi"
        txt, S = texto(infl, cs.N_FIS_S1, 80, False, nome)
        escreve(nome, txt)
        manifesto.append({"arquivo": nome, "id": f"{infl}_canonico", "infl": infl, "m_in": cs.M_IN[infl],
                          "n": cs.N_FIS_S1, "N": 80, "shifts": S, "co2": False})
    # copias da bateria: so a linha DATABASE muda
    for f in ("B5b_frente_halita_salmoura", "B5c_frente_halita_agua_doce"):
        src = os.path.join(vc.BATERIA, "02_secagem_e_sal", f + ".pqi")
        t = open(src, "rb").read().decode("ascii", errors="replace").replace("\r\n", "\n")
        linhas = t.split("\n")
        assert linhas[0].startswith("DATABASE"), linhas[0]
        linhas[0] = f"DATABASE {vc.DB_PITZER}"
        nome = f + "_bateria60C.pqi"
        # o nome do arquivo de saida (.xls) permanece o da bateria; run_pqi le qualquer arquivo gerado
        escreve(nome, "\n".join(linhas))
        manifesto.append({"arquivo": nome, "id": f.split("_")[0] + "_bateria60C", "origem": src, "alteracao": "linha DATABASE"})
    import json
    json.dump(manifesto, open(os.path.join(PQI, "manifesto_pqi.json"), "w"), indent=1)
    print(len(manifesto), "arquivos .pqi gerados e conferidos (ASCII)")


if __name__ == "__main__":
    main()
