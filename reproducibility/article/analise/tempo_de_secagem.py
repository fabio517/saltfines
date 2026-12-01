# -*- coding: utf-8 -*-
"""Escala de tempo da secagem: fracao volumetrica de agua no gas, c_w, em varios estados, pelo mesmo procedimento do
PHREEQC que da as constantes do caso base (08_ajuste_experimental/01_phreeqc.py, funcao `constantes`, sem alteracao: o
modulo e importado e so a pasta dos arquivos .pqi e redirecionada para ca.OUT/pqi).

Estados:
  TCB           caso base: 50 C, 150 atm, NaCl 2,5568 mol/kgw
  KM_1000/1500/2000  Kelly e Mathias (2018), Table 3 (p. 413): 40 C e 15 MPa; 60 C e 20 MPa; 80 C e 25 MPa; 150 ppt de NaCl.
                Eles dao a fracao volumetrica de CO2 na fase rica em CO2, c11 = 0,999; 0,998; 0,996 (agua = 1 - c11), pela
                EOS de Spycher e Pruess: e uma conferencia independente do c_w do PHREEQC na mesma base
  prempeh       estado do exemplo de Prempeh et al. (2026, p. 9): 120 C, 400 bar, agua doce (a salinidade nao e dada);
                o artigo usa c_w = 0,09 e c_g = 0,03
  keykhosravi   ensaios de Keykhosravi et al. (2025): 22 C, contrapressao de 300 psi, NaCl 0,6 M, CO2 gasoso
  rostami       50 C, 160 bar, NaCl equivalente 16,63 % (ja calculado na pasta 08; refeito aqui)

Volumes de poros de gas para secar uma regiao com saturacao de salmoura S (salmoura imovel, gas saindo saturado):
  N = [S (1 - c_g) + (1 - S) c_w] / c_w      (condicao de salto do CO2 atraves da frente, Eq. do artigo)

Saida: resultados/tempo_de_secagem.json.  Uso: python tempo_de_secagem.py
"""
import importlib.util
import sys
import comum_an as ca

P8 = ca.CCS / "08_ajuste_experimental"
sys.path.insert(0, str(P8))
spec = importlib.util.spec_from_file_location("phreeqc08", P8 / "01_phreeqc.py")
ph = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ph)
ph.c8.AQUI = str(ca.OUT)                      # os .pqi vao para analise/resultados/pqi, nao para a pasta 08

ATM = 1.0 / 1.01325                            # atm por bar
PSI = 0.0689476                                # bar por psi
m_de_w = ph.molal_de_fracao_massica
ESTADOS = {
    "TCB": (50.0, 150.0, 2.5568),
    "KM_1000m_40C_15MPa": (40.0, 150.0 * ATM, m_de_w(0.150)),
    "KM_1500m_60C_20MPa": (60.0, 200.0 * ATM, m_de_w(0.150)),
    "KM_2000m_80C_25MPa": (80.0, 250.0 * ATM, m_de_w(0.150)),
    "prempeh_120C_400bar": (120.0, 400.0 * ATM, 0.0),
    "keykhosravi_22C_300psi": (22.0, (300.0 * PSI + 1.01325) * ATM, 0.6 / (1.0 - 0.6 * 0.0584428 / 1.0) * 1.0 / 1.0 if False else 0.6077),
    "rostami_50C_160bar": (50.0, 160.0 * ATM, m_de_w(0.1663)),
}
REF = {"KM_1000m_40C_15MPa": {"agua_no_gas": 0.001, "c12": 0.041, "rho_CO2": 754, "mu_CO2_cP": 0.064, "mu_salmoura_cP": 0.963},
       "KM_1500m_60C_20MPa": {"agua_no_gas": 0.002, "c12": 0.043, "rho_CO2": 704, "mu_CO2_cP": 0.057, "mu_salmoura_cP": 0.730},
       "KM_2000m_80C_25MPa": {"agua_no_gas": 0.004, "c12": 0.045, "rho_CO2": 673, "mu_CO2_cP": 0.054, "mu_salmoura_cP": 0.573},
       "prempeh_120C_400bar": {"c_w_do_artigo": 0.09, "c_g_do_artigo": 0.03, "periodo_de_evaporacao_PVI": [5.8, 6.8]}}
S_RES = 0.558                                  # salmoura residual do caso base


def n_secar(S, cw, cg):
    return (S * (1 - cg) + (1 - S) * cw) / cw


def main():
    saida = {"estados": {}, "referencias": REF, "nota_keykhosravi": "0,6 M tomado como 0,6077 mol/kgw (densidade 1,023 kg/L); contrapressao de 300 psi lida como manometrica"}
    for nome, (T, P, m) in ESTADOS.items():
        q = ph.constantes("artigo_" + nome, T, P, m)
        q["N_secar_S_0558"] = n_secar(S_RES, q["c_w"], q["c_g"])
        q["N_secar_S_065"] = n_secar(0.65, q["c_w"], q["c_g"])
        q["c_g_base_densidade_do_gas"] = q["m_CO2"] * ph.M_CO2 / q["rho_CO2_PR"] / (q["v_bCO2"]) * 1000.0 if "v_bCO2" in q else None
        saida["estados"][nome] = q
    t = saida["estados"]["TCB"]
    assert abs(t["c_w"] - 0.0015588) < 2e-6 and abs(t["c_g"] - 0.026302) < 5e-5, (t["c_w"], t["c_g"])
    # exemplos das solucoes exatas: periodo de evaporacao impresso e o c_w que o produz
    saida["solucoes_exatas"] = {
        "kamyabi": {"D1": 0.092, "periodo_PVI": [10.87, 11.76], "pagina": 7, "C_w_inferido": 0.050,
                    "nota": "C_w nao e impresso; inferido de F = (1 - C_w) f + C_g (1 - f) com F2 = 0,948, f2 = 0,998, F3 = 0,643, f3 = 0,660 (p. 7)"},
        "prempeh": {"c_w": 0.09, "c_g": 0.03, "periodo_PVI": [5.8, 6.8], "paginas": [9, 14]}}
    saida["razoes"] = {"kamyabi_sobre_TCB": 0.050 / t["c_w"], "prempeh_sobre_PHREEQC_no_estado_dele": 0.09 / saida["estados"]["prempeh_120C_400bar"]["c_w"],
                       "prempeh_sobre_TCB": 0.09 / t["c_w"]}
    ca.grava("tempo_de_secagem.json", saida)
    print(f"{'estado':26s} {'T':>5s} {'P atm':>7s} {'m':>6s} {'y_H2O':>8s} {'Vm gas':>7s} {'rho_PR':>7s} {'c_w':>9s} {'c_g':>8s} {'c_g(rho gas)':>12s} {'N(0,558)':>9s} {'N(0,65)':>9s}  referencia")
    for n, q in saida["estados"].items():
        print(f"{n:26s} {q['T_C']:5.0f} {q['P_atm']:7.1f} {q['m0']:6.3f} {q['y_H2O']:8.5f} {q['Vm_gas']:7.2f} {q['rho_CO2_PR']:7.1f} {q['c_w']:9.6f} {q['c_g']:8.5f} "
              f"{q['c_g_base_densidade_do_gas']:12.5f} {q['N_secar_S_0558']:9.0f} {q['N_secar_S_065']:9.0f}  {REF.get(n, '')}")
    print("razoes:", {k: round(v, 1) for k, v in saida["razoes"].items()})


if __name__ == "__main__":
    main()
