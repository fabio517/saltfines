# -*- coding: utf-8 -*-
"""V03 - vies do DG0 no comprimento de cristalizacao do caso base armazenado (auditoria r1, item 1).

Entradas (Params.legado(), o padrao do pacote ate 16/10/2026): domain_length = 100, caso armazenado com 800 celulas, u_darcy = 1,
porosidade = 0.30, tau_salt = 0.2, c_s = 0.26. Nada e simulado: calculo analitico a partir da lei verificada em V03(b),
valida em salmoura monofasica (f = 0):

    d_i = prod_k (1 + Da_k)^-1,  Da = phi S_l dx/(u tau) = S_l dx/(v tau),  L_DG0/L_cont = Da/ln(1 + Da).

Escreve resultados/vies_caso_base.json. Uso: python3 vies_caso_base.py
"""
import json
import math
import os

AQUI = os.path.dirname(os.path.abspath(__file__))
L, N, U, PHI0, TAU, CS = 100.0, 800, 1.0, 0.30, 0.2, 0.26
dx = L / N
v = U / PHI0
ASAT = (1.02 * CS - CS) / (1.0 + 1.02 * CS - CS)        # A_eq com 2 % de supersaturacao (V03)


def vies(da):
    return da / math.log1p(da) - 1.0


Da_S1 = dx / (v * TAU)                                   # S_l = 1 (limite inferior de A)
Da_Sl = (1.0 - ASAT) * dx / (v * TAU)                    # S_l = 1 - A_eq do ensaio V03 (0.9948)
Da_mat = (1.0 - CS) * dx / (v * TAU)                     # forma da matriz (reator fechado)
out = dict(
    entradas=dict(L=L, N=N, dx=dx, u=U, phi0=PHI0, v=v, tau_salt=TAU, c_s=CS),
    aviso=("Valido para salmoura monofasica (f = 0, S_l ~ 1), que e o que V03(b) mediu. No caso base bifasico o Da local "
           "e phi S_l dx/(u (1 - f) tau) (portador psi_l = (1 - f)/S_l) e nao foi medido em V03."),
    Da_Sl1=Da_S1, vies_Sl1_forma_exata=vies(Da_S1), vies_Sl1_aprox_Da_sobre_2=Da_S1 / 2,
    Da_Sl_0p9948=Da_Sl, vies_Sl_0p9948=vies(Da_Sl),
    A_eq_V03=ASAT,
    matriz_Da_1mcs=Da_mat, matriz_vies_forma_exata=vies(Da_mat),
    razao_Da_matriz_sobre_Sl1=Da_mat / Da_S1,
)
json.dump(out, open(os.path.join(AQUI, "resultados", "vies_caso_base.json"), "w"), indent=1)
for k, x in out.items():
    print(k, x)
