# -*- coding: utf-8 -*-
"""Auditoria r2 do V07: recalculo independente do lado PHREEQC e das razoes entre codigos.

Le os .sel/.xls de resultados/saida_phreeqc (nao usa roda_phreeqc.py nem compara.py), as constantes de V01
(ancoras/conjuntos via phreeqc_derivados.json -> entradas_V01, conferidas contra V01) e o a2_runs.json
(G_99 do saltfines recalculado por a2_saltfines.py). Saida: a2_phreeqc.out.
"""
import csv
import json
import os

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "..")
SP = os.path.join(RES, "saida_phreeqc")
V01 = os.path.join(RES, "..", "..", "V01_ancoras", "resultados")
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def le_sel(nome):
    L = [l.split() for l in open(os.path.join(SP, nome)) if l.strip()]
    cab = L[0]
    rows = []
    for l in L[1:]:
        if len(l) != len(cab):
            continue
        def cv(x):
            try:
                return float(x)
            except ValueError:
                return x
        rows.append([cv(x) for x in l])
    return cab, rows


def cruza(x, y, alvo=0.0):
    x, y = np.asarray(x), np.asarray(y)
    s = np.sign(y - alvo)
    i = np.where(s[1:] != s[:-1])[0][0]
    return x[i] + (alvo - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])


E = json.load(open(os.path.join(RES, "phreeqc_derivados.json")))["dados"]["entradas_V01"]
anc = json.load(open(os.path.join(V01, "ancoras.json")))
conj = json.load(open(os.path.join(V01, "conjuntos.json")))["conjuntos"]
V_hal, V_w, Vm, V0 = E["V_hal"], E["V_w"], E["Vm_CO2_seco_PR"], E["V0_cm3_kgw"]
P("constantes V01 usadas: V_hal %.5f V_w %.5f Vm_seco %.5f V0 %.4f y0 %.7f" % (V_hal, V_w, Vm, V0, E["y_m0_V01"]))
# conferencia das constantes contra o V01 (busca textual em ancoras.json)
s = json.dumps(anc)
for k, v in (("V_hal", V_hal), ("Vm", Vm), ("V0", V0)):
    P(f"  {k} presente em ancoras.json com 10 algarismos:", ("%.10g" % v)[:9] in s)

# ---------------- B1 ----------------
cab, rows = le_sel("v07_B1_evap_50C.sel")
ix = {k: i for i, k in enumerate(cab)}
bl = {}
for r in rows:
    if r[ix["state"]] == "react":
        bl.setdefault(int(r[ix["sim"]]), []).append(r)
P("\nB1: blocos", {k: len(v) for k, v in bl.items()})
res = {}
for sim, nome in ((2, "a_semCO2_hal"), (3, "b_CO2_hal"), (4, "c_semCO2_semhal"), (5, "d_CO2_semhal")):
    R = np.array([[r[ix[c]] for c in ("rxn_mol", "w_kg", "vol_L", "si_hal", "hal_mol", "aw", "na_mol_kgw")] for r in bl[sim]])
    res[nome] = R
for par, (bh, bs) in (("sem CO2", ("a_semCO2_hal", "c_semCO2_semhal")), ("com CO2", ("b_CO2_hal", "d_CO2_semhal"))):
    Rh, Rs = res[bh], res[bs]
    W0, Vv0 = Rs[0, 1], Rs[0, 2]
    fV = 1 - Rs[:, 2] / Vv0
    fW = 1 - Rs[:, 1] / W0
    fsV = cruza(fV, Rs[:, 3])
    fsW = cruza(fW, Rs[:, 3])
    # ramo: blocos com halita, X = hal V_hal / V0, contra V/V0 depois do inicio
    W0h, V0h = Rh[0, 1], Rh[0, 2]
    X = Rh[:, 4] * V_hal / (V0h * 1000)
    Vr = Rh[:, 2] / V0h
    sel = Rh[:, 4] > 0
    sl = -np.polyfit(Vr[sel][2:], X[sel][2:], 1)[0]
    teto = 2.5568 * W0h * V_hal / (V0h * 1000)
    msat = Rh[sel][-1, 6] if True else None
    res[par] = dict(fsV=fsV, fsW=fsW, slope=sl, teto=teto, W0=W0h, V0=V0h)
    P(f"B1 {par}: W0={W0:.10f} V0={Vv0:.10f} L  f*_V={fsV:.6f} f*_W={fsW:.6f} ramo -dX/d(V/V0)={sl:.6f} teto={teto:.7f}")
cs1, om1, cg1 = (conj["S1"]["overrides"][k] for k in ("c_s", "omega_0", "c_g"))
cs2, om2 = conj["S1co2"]["overrides"]["c_s"], conj["S1co2"]["overrides"]["omega_0"]
fs_sf_co2 = 1 - om2 / cs2
fs_sf_s1 = 1 - om1 / cs1
fs_sf_mix = 1 - om1 * (1 - cg1) / cs1
P("d_fstar_PQ S1co2 (omega_r=omega_0) = %.4e" % (fs_sf_co2 - res["com CO2"]["fsV"]))
P("d_fstar_PQ S1 sem CO2 = %.4e" % (fs_sf_s1 - res["sem CO2"]["fsV"]))
P("d_fstar_PQ S1 omega_0(1-c_g) vs com CO2 = %.5f" % (fs_sf_mix - res["com CO2"]["fsV"]))
P("d_fstar_PQ S0 (0.5) vs com CO2 = %.6f" % (0.5 - res["com CO2"]["fsV"]))
P("teto S1 omega_0(1-c_g) vs X_teto PHREEQC com CO2: %.4e" % (om1 * (1 - cg1) / res["com CO2"]["teto"] - 1))
P("ramo PHREEQC com CO2 / c_s(S1co2) - 1: %.3e ; sem CO2 / c_s(S1) - 1: %.3e" % (res["com CO2"]["slope"] / cs2 - 1, res["sem CO2"]["slope"] / cs1 - 1))
cab4, rows4 = le_sel("v07_B1_evap_50C_401.sel")
ix4 = {k: i for i, k in enumerate(cab4)}
b4 = [r for r in rows4 if r[ix4["state"]] == "react" and int(r[ix4["sim"]]) == 5]
R4 = np.array([[r[ix4[c]] for c in ("w_kg", "vol_L", "si_hal")] for r in b4])
fs401 = cruza(1 - R4[:, 1] / R4[0, 1], R4[:, 2])
P("f*_V com CO2, 401 pontos: %.6f ; diferenca 101 x 401: %.3e" % (fs401, fs401 - res["com CO2"]["fsV"]))
P("   S1co2 contra 401 pontos: %.3e" % (fs_sf_co2 - fs401))

# ---------------- B3 ----------------
def b3(nome):
    cab, rows = le_sel(nome)
    ix = {k: i for i, k in enumerate(cab)}
    R = np.array([[r[ix[c]] for c in ("pacote", "dn_mol", "CO2_acum_mol", "W_kgw", "H2O_evap_acum_mol", "yH2O", "halita_mol")]
                  for r in rows if isinstance(r[0], float)])
    MW = 0.01801528
    W0s = R[:, 3] + R[:, 4] * MW
    W0 = np.median(W0s)
    fW = np.r_[0.0, 1 - R[:, 3] / W0]
    n = np.r_[0.0, R[:, 2]]
    n99 = cruza(n, fW, 0.99)
    hal = np.r_[0.0, R[:, 6]]
    k = int(np.argmax(hal > 0))
    # inicio: extrapolacao linear da halita (dois primeiros pacotes com halita) ate 0
    n_on_ext = n[k] - hal[k] * (n[k + 1] - n[k]) / (hal[k + 1] - hal[k])
    f_on_ext = fW[k] - hal[k] * (fW[k + 1] - fW[k]) / (hal[k + 1] - hal[k])
    n_on_f = cruza(n, fW, res["com CO2"]["fsW"])
    return dict(W0=W0, W0_spread=float(W0s.max() - W0s.min()), n99=n99, n_on_ext=n_on_ext, f_on_ext=f_on_ext, n_on_f=n_on_f,
                npac=len(R), f_fim=fW[-1], y1=R[0, 5], dnmax=R[:, 1].max(), dn_frac=float(np.max(R[:, 1] * R[:, 5] / (1 - R[:, 5]) * MW / np.r_[W0, R[:-1, 3]])))


B = b3("v07_B3_pacotes_50C.sel")
Bh = b3("v07_B3_pacotes_50C_dnmeio.sel")
for nome, b in (("dn<=200", B), ("dn<=100", Bh)):
    P(f"\nB3 {nome}: pacotes {b['npac']} W0 {b['W0']:.10f} (dispersao {b['W0_spread']:.1e}) f_fim {b['f_fim']:.6f} n_99 {b['n99']:.3f} "
      f"n_on(extrap. halita) {b['n_on_ext']:.2f} f_on {b['f_on_ext']:.6f} n_on(f*_W do B1) {b['n_on_f']:.2f} dn max {b['dnmax']} "
      f"agua removida por pacote / agua restante, max {b['dn_frac']:.4f}")
P("refino dn: n_99 %.4e  n_on %.4e" % (abs(Bh["n99"] / B["n99"] - 1), abs(Bh["n_on_ext"] / B["n_on_ext"] - 1)))
G99 = B["n99"] * Vm / V0
Ws = B["W0"] / 0.01801528
y0 = E["y_m0_V01"]
n99_y0 = 0.99 * Ws * (1 - y0) / y0
fat = B["n99"] / n99_y0
cw_ef = 0.99 * Ws * V_w / (B["n99"] * Vm)
P("G_99,PQ = %.4f ; G_on = %.4f ; fator_aw (y0 V01) = %.5f ; com y do 1o pacote: %.5f ; c_w,ef = %.6e"
  % (G99, B["n_on_ext"] * Vm / V0, fat, B["n99"] / (0.99 * Ws * (1 - B["y1"]) / B["y1"]), cw_ef))
P("Gamma_99 = %.3f kg/kgw" % (B["n99"] * 44.0095e-3 / B["W0"]))
runs = json.load(open(os.path.join(AQUI, "a2_runs.json")))


def g99(k):
    v = [r["G_99"] for kk, r in runs.items() if kk.startswith(k)]
    return float(np.mean(v)), (max(v) - min(v)) / np.mean(v)


for conjn, om_t in (("S1_cgS_omr", "r"), ("S1co2_cgS_om0", "0")):
    ef, aq, de = g99(conjn + "_cwef")[0], g99(conjn + "_cwaq")[0], g99(conjn + "_cwdecl")[0]
    if conjn.startswith("S1co2"):
        om_r = conj["S1co2"]["overrides"]["omega_0"]
    else:
        om_r = om1 * (1 - cg1)
    prev = (1 - om_r - cg1) / (Ws * V_w / V0)
    r_ef, r_aq, r_de = ef / G99, aq / G99, de / G99
    P(f"\n{conjn}: G_99 ef {ef:.4f} aq {aq:.4f} decl {de:.5f}")
    P(f"  r_ef {r_ef:.5f} previsto {prev:.5f} desvio {r_ef/prev-1:+.4%}")
    P(f"  r_aq {r_aq:.5f} r_ef/fator {r_ef/fat:.5f} desvio {r_aq/(r_ef/fat)-1:+.4%}")
    P(f"  r_aq/r_ef = {r_aq/r_ef:.5f} ; c_w,ef/c_w,aq = {cw_ef/conj['S2']['overrides']['c_w']:.5f} ; (Vm_umido/Vm_seco)/fator = {(E['Vm_CO2_umido_m0_V01']/Vm)/fat:.5f}")
    P(f"  r_decl {r_de:.6f} 1/r_decl {1/r_de:.3f} desvio de 1/51 {r_de*51-1:+.4f}")
    # decomposicao: G_sf,aq/G_sf,decl e G_PQ/G_sf,aq
    P(f"  1/r_decl = (G_PQ/G_aq) {G99/aq:.4f} x (G_aq/G_decl) {aq/de:.3f} ; razao dos c_w {0.08/conj['S2']['overrides']['c_w']:.3f}")
# G_eq(S2) e G_PQ com y constante
cwS2 = conj["S2"]["overrides"]["c_w"]
om_r = om1 * (1 - cg1)
P("\nG_eq(S2, omega_r=omega_0(1-c_g)) = %.3f ; G_PQ(y0 constante) = %.3f" % (((1 - cwS2) * (1 - om_r) - cg1) / cwS2, n99_y0 * Vm / V0))

# ---------------- ponte 60 C ----------------
x = [l.split('\t') for l in open(os.path.join(SP, "B3_pacotes_CO2_BASE.xls")) if l.strip()]
cab = [c.strip() for c in x[0]]
ix = {k: i for i, k in enumerate(cab)}
R = []
for l in x[1:]:
    try:
        R.append([float(l[ix[c]]) for c in ("CO2_acum_kg_kgw0", "f_evap", "halita_mol")])
    except (ValueError, IndexError):
        pass
R = np.array(R)
kg99 = cruza(np.r_[0, R[:, 0]], np.r_[0, R[:, 1]], 0.99)
k = int(np.argmax(R[:, 2] > 0))
kg_on = R[k, 0] - R[k, 2] * (R[k + 1, 0] - R[k, 0]) / (R[k + 1, 2] - R[k, 2])
ref = list(csv.DictReader(open(os.path.join(RES, "..", "..", "..", "02_secagem_e_sal", "resultados", "B3_resumo.csv"))))
ref = [r for r in ref if r["cenario"] == "BASE"][0]
P("\nponte 60 C: kg_99 %.3f (bateria %s, %.2e) ; kg_on %.3f (bateria %s, %.2e)" % (
    kg99, ref["kgCO2_kgw_99"], kg99 / float(ref["kgCO2_kgw_99"]) - 1, kg_on, ref["kgCO2_kgw_inicio_halita"],
    kg_on / float(ref["kgCO2_kgw_inicio_halita"]) - 1))
open(os.path.join(AQUI, "a2_phreeqc.out"), "w").write("\n".join(OUT) + "\n")
