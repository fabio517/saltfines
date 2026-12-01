# -*- coding: utf-8 -*-
"""V06, adendo "Leitura do autor (Wang)" - gera as entradas PHREEQC da configuracao W em pqi/.

Decisao do autor: 00_mapas/DECISAO_AUTOR_gamma_diss.md, item 4. Na leitura do autor o inventario de carbonato
disponivel e gamma*D_max (por volume total), com D_max = (phi_max_ratio - 1) phi0; em volume de mineral por volume
de poro, n = gamma*D_max/phi0. Com os padroes (phi_max_ratio = 1.05, gamma = 0.042): n = 0.0021.
A coluna PHREEQC comparavel e a de v06_C2_50C (mesma agua de formacao, mesmo influente, mesmo transporte) com o
inventario de calcita

    n_cal_W = n * V_b / V_cal   [mol/kgw],   V_b = 1089.8379 cm3/kgw (a base de volume de c_e: V01, v_eq_calcite_si-1.0),
                                              V_cal = 36.9 cm3/mol,

e nao os 5 %vol de cimento da bateria (n_cal = 4.786 mol/kgw). Como em V06, uma simulacao TRANSPORT por arquivo
(aviso do LEIAME, secao 9 item 4), dispersividade 0 (a0) e alpha_num = dx(1 + Cr)/2 = dx com Cr = 1 (adx).

Horizonte da configuracao W: t = 3.3 (shifts = t/(phi0 dx/u) = 110, 220, 440 para N = 50, 100, 200); a frente
prevista anda a v_f/v ~ 0.36 -> x_f(3.3) ~ 3.96 de L = 5 (79 %), isto e, bem dentro do dominio. Saida a cada N/10 shifts.

Arquivos: pqi/v06_W_N{050,100,200}_a0.pqi e _adx.pqi ; manifesto em pqi/manifesto_pqi_W.json.

Rodada 4 (auditoria r3):
  * o inventario de calcita entra no .pqi com 12 casas (antes 6: 0.062023 contra n_cal = 0.0620233, desvio relativo
    de -4.7e-6 que a linha W_inventario_n_igual nao via, por ser tautologica); a linha agora le a calcita inicial do .sel.
  * colunas de DIAGNOSTICO v06_W_N{050,100,200}_form_a0.pqi: iguais a a0, mas o influente e a PROPRIA agua de formacao
    (solution 102, Ca_form) saturada em CO2(g) a log10(150), sem calcita (Ca = Ca_form), em vez da salmoura de NaCl sem Ca.
    Serve para a pergunta "com que influente o c_e por Delta Ca (S3) e coerente com a frente?" (LEIAME, 13.4).
Uso: python3 gera_pqi_W.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import gera_pqi as g  # noqa: E402  (so funcoes; o main() de gera_pqi nao e chamado)

T_END_W = 3.3
CASOS_N = (50, 100, 200)
PHI_MAX_RATIO = 1.05          # padrao do pacote (D_max = 0.015)
GAMMA = 0.042


def parametros_W():
    """n e n_cal da configuracao W, lidos de V01 (nada digitado a mao)."""
    s3 = vc.conjuntos("S3")["overrides"]
    anc = json.load(open(os.path.join(RAIZ, "V01_ancoras", "resultados", "ancoras.json")))["dados"]["pitzer_150atm"]
    gam = s3["gamma_diss"]
    assert abs(gam - GAMMA) < 1e-15
    dmax = (PHI_MAX_RATIO - 1.0) * g.PHI0
    n = gam * dmax / g.PHI0
    v_b = anc["v_eq_calcite_si-1.0"]
    n_cal = n * v_b / g.V_CAL
    return dict(gamma_diss=gam, phi_max_ratio=PHI_MAX_RATIO, D_max=dmax, n=n, V_b=v_b, V_cal=g.V_CAL, n_cal=n_cal,
                c_e_S3=s3["c_e"], v_b0=anc["v_b0"], n_cal_se_base_v_b0=n * anc["v_b0"] / g.V_CAL)


def shifts_freq_W(N):
    freq = N // 10
    dt = g.PHI0 * (g.L / N) / g.U
    sh = int(round(T_END_W / dt / freq)) * freq
    return sh, freq


def influente_formacao(txt):
    """Troca o influente (solution 0): da salmoura de NaCl (solution 100, sem Ca) para a agua de formacao
    (solution 102), ambas saturadas em CO2(g) a 150 atm, sem calcita no EQUILIBRIUM_PHASES do influente."""
    velho = f"USE solution 100\nEQUILIBRIUM_PHASES 100\n CO2(g) {g.LOGP:.6f} 50\nSAVE solution 0\nEND\n"
    novo = velho.replace("USE solution 100", "USE solution 102")
    assert txt.count(velho) == 1
    return txt.replace(velho, novo)


def gera_coluna_W(N, alpha, nome, formacao=False):
    pw = parametros_W()
    sh, freq = shifts_freq_W(N)
    arq = nome + ".sel"
    txt = g.cabecalho(f"V06 adendo W (leitura do autor): frente de calcita, 50 C, 150 atm, NaCl {g.M0} m, N = {N}")
    txt = txt.replace("gera_pqi.py", "gera_pqi_W.py")
    txt += (f"# n_cal_W = n V_b / V_cal = {pw['n']:.6f} * {pw['V_b']:.4f} / {g.V_CAL} = {pw['n_cal']:.8f} mol/kgw; "
            f"shifts = {sh} (t = {sh * g.PHI0 * (g.L / N) / g.U:.3f}); alpha = {alpha}\n")
    blocos = g.blocos_agua(1.0)
    if formacao:
        txt += "# DIAGNOSTICO (auditoria r3): influente = agua de formacao saturada em CO2(g), com Ca_form\n"
        blocos = influente_formacao(blocos)
    txt += blocos
    txt += f"# ---------------- sim 1: alpha = {alpha:.6f} m\n"
    sim = g.sim(0, N, alpha, sh, freq, pw["n_cal"], True, arq)
    velho = f"Calcite 0 {pw['n_cal']:.6f}\n"
    assert sim.count(velho) == 1
    txt += sim.replace(velho, f"Calcite 0 {pw['n_cal']:.12f}\n")     # 12 casas: o rounding de 6 casas dava -4.7e-6
    open(os.path.join(g.PQI, nome + ".pqi"), "w", newline="\n").write(txt)
    return nome


def main():
    out = []
    for N in CASOS_N:
        out.append(gera_coluna_W(N, 0.0, f"v06_W_N{N:03d}_a0"))
        out.append(gera_coluna_W(N, g.L / N, f"v06_W_N{N:03d}_adx"))
    forms = [gera_coluna_W(N, 0.0, f"v06_W_N{N:03d}_form_a0", formacao=True) for N in CASOS_N]
    pw = parametros_W()
    json.dump({**pw, "T_end": T_END_W, "arquivos": out, "arquivos_formacao": forms, "shifts": {str(N): shifts_freq_W(N) for N in CASOS_N}},
              open(os.path.join(g.PQI, "manifesto_pqi_W.json"), "w"), indent=1)
    print("gerados:", out + forms, " n_cal_W =", pw["n_cal"])


if __name__ == "__main__":
    main()
