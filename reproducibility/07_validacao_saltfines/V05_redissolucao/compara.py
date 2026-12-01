# -*- coding: utf-8 -*-
"""V05 - metricas, criterios, veredito e figuras. Le resultados/ (phreeqc_*.json, sf_*.json) e grava
resultados/metricas_saltfines.csv, metricas_cruzadas.csv, metricas_phreeqc.csv, veredito.json e figuras/*.png.

Definicoes (ver LEIAME.md):
  x_f(t)       = L - sum(Sa) dx / Sa0                        (frente de massa de Sa; saltfines)
  x_f(s)       = sum_i (n - halita_i(s)) / n   [celulas]     (PHREEQC)
  v            = u/phi0                                       (velocidade intersticial atras da frente)
  vf_RH        = v / (1 + G_sf),  G_sf = (Sa0/phi0)(1-c_s)/(c_s - omega_in)
  v_spec       = inclinacao do ajuste linear de x_f(t) com 0.2 L <= x_f <= 0.8 L   (janela da matriz)
  v_dev        = idem com 0.6 L <= x_f <= 0.8 L  (onda desenvolvida; janela acrescentada, ver LEIAME)
  vf_code      = v_med / vf_RH - 1
  rel_P        = (v_f/v)_sf / (v_f/v)_PQ - 1                  (modo casado; (v_f/v)_PQ = Dm/(n+Dm), analitico)
  delta_estr   = [G_sf,med / G_PQ] / [(1-Sa0/phi0)(1-c_s) Dm V_hal/(v_sat Dc)] - 1,  G_sf,med = 1/(v_f/v)_med - 1
  x_meia       = x onde Sa = Sa0/2 (interp. linear) ; offset = x_meia - x_f(massa) no perfil em x_f = 0.7 L
  largura 10-90 = x(Sa = 0.1 Sa0) - x(Sa = 0.9 Sa0) no perfil em x_f = 0.7 L
  onda progressiva (onda_progressiva.py): largura e offset do modelo continuo, referencia da forma da frente (revisao r1)
"""
import csv
import glob
import json
import os
import sys

import numpy as np

import casos as cs
import onda_progressiva as tw
from comum import vcomum as vc

RES = os.path.join(cs.AQUI, "resultados")
FIG = os.path.join(cs.AQUI, "figuras")
T = cs.TESTE
V = cs.U / cs.PHI0
L = cs.L
TOL_V = 0.005            # vf_code e independencia de tau / N (matriz)
TOL_RELP = 0.01          # modo casado (matriz)
TOL_DELTA = 0.01         # produto estrutural (matriz)
TOL_ERR = 1e-12          # salt_err_in (matriz)
ORDEM_LO, ORDEM_HI = 0.7, 1.3    # "ordem 1": faixa bilateral fixada a priori (restaurada na revisao r1; ver LEIAME, desvios)
TOL_FORMA = 0.05         # largura / offset extrapolados contra a onda progressiva (fixada na revisao r1, depois de ver os dados em tau = 0,2)


def carrega(nome):
    return json.load(open(os.path.join(RES, nome + ".json")))["dados"]


def fit(t, x, lo, hi, L=L):
    s = (x >= lo * L) & (x <= hi * L)
    return float(np.polyfit(t[s], x[s], 1)[0]), int(s.sum())


def cruza(x, y, nivel):
    """x onde y (crescente em x) cruza `nivel`, interpolacao linear no primeiro cruzamento."""
    ymax = np.maximum.accumulate(y)
    i = int(np.searchsorted(ymax, nivel))
    if i <= 0 or i >= len(x):
        return float("nan")
    return float(x[i - 1] + (nivel - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1]))


def perfil(id_, frac):
    linhas = [r for r in csv.DictReader(open(os.path.join(RES, f"sf_{id_}_perfis.csv"))) if abs(float(r["frac"]) - frac) < 1e-9]
    if not linhas:
        return None
    return {k: np.array([float(r[k]) for r in linhas]) for k in ("x", "Sa", "Y", "phi", "r_dis_ret")}, float(linhas[0]["t"])


def analisa(id_):
    s = carrega(f"sf_{id_}")
    L = s["tarefa"].get("L", 10.0)
    ser = carrega(f"sf_{id_}_serie")
    t = np.array(ser["t"]); xf = np.array(ser["x_f"])
    sa0, N = s["Sa0"], s["tarefa"]["N"]
    dx = s["dx"]
    r = {"id": id_, "L": L, "conj": s["tarefa"]["conj"], "infl": s["tarefa"]["infl"], "carga": s["tarefa"]["carga"], "N": N,
         "tau": s["tarefa"]["tau"], "cr": s["tarefa"]["cr"], "dx": dx, "dt": s["dt"], "Sa0": sa0,
         "vf_RH_rel": s["vf_RH_rel"], "Da_dis": dx / (V * s["tarefa"]["tau"]), "Da_dis_vf": s["Da_dis"], "n_cuts": s["n_cuts"], "salt_err_in": s["salt_err_in"],
         "x_f_max_L": float(xf.max() / L), "Ymax_menos_cs": s["Ymax"] - s["c_s"], "Ymin_menos_omega_in": s["Ymin"] - s["omega_in"],
         "Amax": s["Amax"], "Sa_min": s["Sa_min"]}
    vs, ns = fit(t, xf, 0.2, 0.8, L)
    vd, nd = fit(t, xf, 0.6, 0.8, L)
    r["v_spec_rel"] = vs / V; r["v_dev_rel"] = vd / V
    r["vf_code_spec"] = vs / V / s["vf_RH_rel"] - 1
    r["vf_code_dev"] = vd / V / s["vf_RH_rel"] - 1
    r["n_pts_spec"] = ns; r["n_pts_dev"] = nd
    vlocal = []
    for lo, hi in ((0.2, 0.4), (0.4, 0.6), (0.6, 0.8)):
        a, _ = fit(t, xf, lo, hi, L)
        vlocal.append(a / V / s["vf_RH_rel"] - 1)
    r["vf_local_0p2_0p4"], r["vf_local_0p4_0p6"], r["vf_local_0p6_0p8"] = vlocal
    for frac in (0.5, 0.7):
        pf = perfil(id_, frac)
        if pf is None:
            continue
        p, tp = pf
        xmass = L - p["Sa"].sum() * dx / sa0
        xh = cruza(p["x"], p["Sa"] / sa0, 0.5)
        x10 = cruza(p["x"], p["Sa"] / sa0, 0.1); x90 = cruza(p["x"], p["Sa"] / sa0, 0.9)
        k = str(frac).replace(".", "p")
        r[f"x_massa_{k}"] = xmass; r[f"x_meia_{k}"] = xh; r[f"offset_{k}"] = xh - xmass
        r[f"largura1090_{k}"] = x90 - x10
        r[f"t_{k}"] = tp
    # onda progressiva analitica do mesmo caso
    o = tw.onda(s["c_s"], s["omega_in"], sa0, s["tarefa"]["tau"])
    r["largura_TW"] = o["largura"]; r["offset_TW"] = o["offset"]
    r["cauda_vf_tau"] = o["comprimento_cauda"]; r["cabeca_lambda"] = o["comprimento_cabeca"]
    r["Da_vf"] = dx / o["comprimento_cauda"]
    return r


def ordem3(w1, w2, w3):
    """ordem observada de uma sequencia w(h), w(h/2), w(h/4): p = log2((w1-w2)/(w2-w3))"""
    d1, d2 = w1 - w2, w2 - w3
    if d1 == 0 or d2 == 0 or d1 * d2 < 0:
        return float("nan")
    return float(np.log2(d1 / d2))


def main():
    os.makedirs(FIG, exist_ok=True)
    vc.limpa_veredito(T)
    pq = {(r["id"], r["N"]): r for r in carrega("phreeqc_resumo")}
    ids = sorted(os.path.basename(f)[3:-5] for f in glob.glob(os.path.join(RES, "sf_*.json"))
                 if not (f.endswith("_serie.json") or f.endswith("_perfis.json")))
    M = {i: analisa(i) for i in ids}
    # ------------------------------------------------------------------ tabela de metricas por rodada
    cols = list(next(iter(M.values())).keys())
    cols = sorted(set(sum([list(m.keys()) for m in M.values()], [])), key=lambda k: (k not in cols, cols.index(k) if k in cols else 0))
    with open(os.path.join(RES, "metricas_saltfines.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for m in M.values():
            w.writerow({k: m.get(k, "") for k in cols})

    def pega(conj, infl, carga, N, tau, cr=1.0, Lx=None):
        i = f"{conj}_{infl}_{carga}_N{N}_tau{tau:g}" + ("" if cr == 1.0 else f"_Cr{cr:g}") + ("" if Lx is None else f"_L{Lx:g}")
        return M[i]

    inf_nome = {"B5b": "brine", "B5c": "fresh"}

    def diag(m):
        """rodada de diagnostico (L = 40, N = 1600, dx = 0,025) do mesmo caso, se existir"""
        return M.get(f"{m['conj']}_{m['infl']}_{m['carga']}_N1600_tau0.2_L40")

    def classe_transitorio(falhas):
        """D se TODA rodada que falhou tem diagnostico L = 40 (mesmo caso, dx = 0,025) com |vf_code| <= 0,5 % na janela 0,2-0,8L
        (pre-assintotico: a velocidade assintotica e a RH); M caso contrario"""
        ok = len(falhas) > 0 and all(diag(m) is not None and abs(diag(m)["vf_code_spec"]) <= TOL_V for m in falhas)
        return "D" if ok else "M"
    # ------------------------------------------------------------------ 1. velocidade de RH do proprio saltfines
    for infl in ("B5b", "B5c"):
        m = pega("S1", infl, "LS1", 800, 0.2)
        vc.veredito(T, f"vf_code_spec_{inf_nome[infl]}_S1_N800", m["vf_code_spec"], 0.0, TOL_V, abs(m["vf_code_spec"]) <= TOL_V,
                    "D" if abs(m["vf_code_spec"]) > TOL_V else "none", malha="N=800", dt=m["dt"],
                    criterio="abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2)",
                    nota=f"velocidade RH {m['vf_RH_rel']:.5f} v; inclinacao local em 0,2-0,4L / 0,4-0,6L / 0,6-0,8L: "
                         f"{m['vf_local_0p2_0p4']*100:+.3f} / {m['vf_local_0p4_0p6']*100:+.3f} / {m['vf_local_0p6_0p8']*100:+.4f} %. "
                         f"Pre-assintotico (transitorio de formacao da onda em L = 10): a amplitude depende de dx, de tau e de L e NAO esta convergida em malha a N = 800 "
                         f"(vf_malha_estendida_*: N = 100 ... "
                         + ", ".join(f"{pega('S1', infl, 'LS1', N, 0.2)['vf_code_spec']*100:+.3f}" for N in (100, 200, 400, 800, 1600, 3200)) + " %); "
                         f"a velocidade assintotica e a RH (diagnostico L = 40)")
        vc.veredito(T, f"vf_code_dev_{inf_nome[infl]}_S1_N800", m["vf_code_dev"], 0.0, TOL_V, abs(m["vf_code_dev"]) <= TOL_V,
                    "none" if abs(m["vf_code_dev"]) <= TOL_V else "M", malha="N=800", dt=m["dt"],
                    criterio="abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L)",
                    nota="diagnostico acrescentado pelo executor (nao e criterio da matriz, que fixa 0,2L-0,8L); a escolha de 0,6-0,8L nao tem registro anterior aos resultados")
    # maximo sobre todas as rodadas de 800 celulas com tau = 0,2 e dt de referencia
    c800 = [m for m in M.values() if m["N"] == 800 and m["tau"] == 0.2 and m["cr"] == 1.0 and m["L"] == cs.L]
    mx_dev = max(c800, key=lambda m: abs(m["vf_code_dev"]))
    mx_spec = max(c800, key=lambda m: abs(m["vf_code_spec"]))
    falhas_dev = [m for m in c800 if abs(m["vf_code_dev"]) > TOL_V]
    vc.veredito(T, "vf_code_dev_max_todas_N800", mx_dev["vf_code_dev"], 0.0, TOL_V, abs(mx_dev["vf_code_dev"]) <= TOL_V,
                "none" if not falhas_dev else classe_transitorio(falhas_dev), malha="N=800", dt=mx_dev["dt"],
                criterio="max abs(vf_code) (janela 0,6-0,8L) sobre as " + str(len(c800)) + " rodadas de 800 celulas, tau = 0,2",
                nota=f"pior caso: {mx_dev['id']}; rodadas acima de 0,5 %: " + (", ".join(f"{m['id']} ({m['vf_code_dev']*100:+.2f} %)" for m in falhas_dev) or "nenhuma"))
    for m in c800:
        d = diag(m)
        if d is not None:
            vc.veredito(T, f"vf_code_dev_diagL40_{m['conj']}_{inf_nome[m['infl']]}_{m['carga']}", d["vf_code_dev"], 0.0, TOL_V, abs(d["vf_code_dev"]) <= TOL_V,
                        "none" if abs(d["vf_code_dev"]) <= TOL_V else "M", malha="N=1600, L=40", dt=d["dt"],
                        criterio="abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio",
                        nota=f"mesmo caso em L=10, N=800: {m['vf_code_dev']*100:+.3f} % (janela 0,6-0,8L), {m['vf_code_spec']*100:+.3f} % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: {d['vf_code_spec']*100:+.4f} %")
    falhas_spec = [m for m in c800 if abs(m["vf_code_spec"]) > TOL_V]
    com_diag = [m for m in falhas_spec if diag(m) is not None]
    ok_diag = [m for m in com_diag if abs(diag(m)["vf_code_spec"]) <= TOL_V]
    vc.veredito(T, "vf_code_spec_max_todas_N800", mx_spec["vf_code_spec"], 0.0, TOL_V, abs(mx_spec["vf_code_spec"]) <= TOL_V,
                "D" if abs(mx_spec["vf_code_spec"]) > TOL_V else "none", malha="N=800", dt=mx_spec["dt"],
                criterio="max abs(vf_code) (janela 0,2-0,8L) sobre as " + str(len(c800)) + " rodadas de 800 celulas, tau = 0,2",
                nota=f"pior caso: {mx_spec['id']}; rodadas acima de 0,5 %: {len(falhas_spec)} de {len(c800)}, das quais {len(com_diag)} tem diagnostico L = 40 e {len(ok_diag)} delas o cumprem na mesma janela; "
                     f"a classe D das demais e extrapolacao do mesmo mecanismo (sem diagnostico proprio)")
    # ------------------------------------------------------------------ 2. independencia de tau
    for infl in ("B5b", "B5c"):
        ms = [pega("S1", infl, "LS1", 800, tau) for tau in (0.2, 0.05, 0.0125)]
        for jan, key in (("spec", "v_spec_rel"), ("dev", "v_dev_rel")):
            vals = np.array([m[key] for m in ms])
            spread = float((vals.max() - vals.min()) / vals.mean())
            ok = spread <= TOL_V
            ordem = [ordem3(*[abs(m[f"vf_code_{jan}"]) for m in ms])]
            vc.veredito(T, f"vf_indep_tau_{jan}_{inf_nome[infl]}", spread, 0.0, TOL_V, ok,
                        "none" if ok else "D", malha="N=800", dt=ms[0]["dt"],
                        criterio=f"(max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela {'0,2-0,8L' if jan == 'spec' else '0,6-0,8L'})",
                        nota="vf_code por tau: " + "; ".join(f"{m['vf_code_' + jan]*100:+.4f} %" for m in ms))
    # ------------------------------------------------------------------ 2b. refino de malha alem de N = 800 (r2, auditoria r2)
    for conj in ("S1", "S0"):
        for infl in ("B5b", "B5c"):
            Ns = sorted(m["N"] for m in M.values() if m["conj"] == conj and m["infl"] == infl and m["carga"] == "LS1" and m["tau"] == 0.2 and m["cr"] == 1.0 and m["L"] == cs.L)
            ms = [pega(conj, infl, "LS1", N, 0.2) for N in Ns]
            for jan, key, lab in (("spec", "v_spec_rel", "0,2-0,8L"), ("dev", "v_dev_rel", "0,6-0,8L")):
                vals = np.array([m[key] for m in ms]); spread = float((vals.max() - vals.min()) / vals.mean()); ok = spread <= TOL_V
                vcs = [m[f"vf_code_{jan}"] * 100 for m in ms]
                difs = [vcs[i] - vcs[i - 1] for i in range(1, len(vcs))]
                nf = len(vcs)
                ordem = ordem3(*[abs(v_) for v_ in vcs[-3:]]) if nf >= 3 else float("nan")
                vc.veredito(T, f"vf_malha_estendida_{jan}_{inf_nome[infl]}_{conj}", spread, 0.0, TOL_V, ok, "none" if ok else "D", malha=f"N={Ns[0]}-{Ns[-1]}", conjunto=conj,
                            criterio=f"(max-min)/media de v_f/v para N = {Ns[0]}-{Ns[-1]} (extensao da matriz, que fixa 100-800) <= 0,5 % (janela {lab}), constantes {conj}, carga LS1, tau = 0,2, L = 10"
                                     + ("" if jan == "spec" else "; diagnostico (janela fora da matriz)"),
                            nota="vf_code por N (" + ", ".join(str(N) for N in Ns) + "): " + "; ".join(f"{v_:+.3f} %" for v_ in vcs)
                                 + ". Variacao a cada duplicacao de N (pontos percentuais): " + ", ".join(f"{d_:+.3f}" for d_ in difs)
                                 + f". Ordem observada nos tres niveis mais finos (de |vf_code|): {ordem:.2f}")

    # ------------------------------------------------------------------ 2c. invariancia de escala (tau, L) e transitorio
    for infl in ("B5b", "B5c"):
        a = M[f"S1_{infl}_LS1_N800_tau0.05"]; b = M[f"S1_{infl}_LS1_N800_tau0.0125_L2.5"]
        sa_, sb_ = carrega(f"sf_{a['id']}_serie"), carrega(f"sf_{b['id']}_serie")
        ta_, xa_, tb_, xb_ = np.array(sa_["t"]), np.array(sa_["x_f"]), np.array(sb_["t"]), np.array(sb_["x_f"])
        nn = min(len(ta_), len(tb_))
        ex = float(np.max(np.abs(xa_[:nn] / 4.0 - xb_[:nn]))); et = float(np.max(np.abs(ta_[:nn] / 4.0 - tb_[:nn])))
        vc.veredito(T, f"invariancia_escala_tau_L_{inf_nome[infl]}", ex, 0.0, 1e-6, ex <= 1e-6, "none", malha="N=800",
                    criterio="max abs(x_f(t) com tau = 0,05, L = 10 dividido por 4 - x_f(t/4) com tau = 0,0125, L = 2,5) <= 1e-6 (mesmo N, S1, LS1): invariancia de escala (x, t, tau) -> (x, t, tau)/4",
                    nota=f"max |t/4 - t'| = {et:.1e}; largura {a['largura1090_0p7'] / b['largura1090_0p7']:.6f} e offset {a['offset_0p7'] / b['offset_0p7']:.6f} em razao (esperado 4). "
                         f"Consequencia: variar tau e variar L/(v_f tau) a dx/(v_f tau) fixo sao a mesma familia; a queda do erro com tau nao e evidencia independente da queda com L")

    # ------------------------------------------------------------------ 2d. forma da frente em L = 40 contra L = 10, mesmo dx (auditoria r2, ressalva menor)
    for conj, infl in (("S1", "B5c"), ("S1", "B5b"), ("S0", "B5b"), ("S0", "B5c")):
        a = pega(conj, infl, "LS1", 400, 0.2); bid = f"{conj}_{infl}_LS1_N1600_tau0.2_L40"
        if bid not in M:
            continue
        b = M[bid]
        vc.veredito(T, f"forma_L10_vs_L40_{conj}_{inf_nome[infl]}", b["largura1090_0p7"] / a["largura1090_0p7"] - 1, 0.0, None, None, "none", malha="dx = 0,025",
                    criterio="registrado: largura 10-90 % no perfil em x_f = 0,7 L, L = 40 (x_f = 28) contra L = 10 (x_f = 7), mesmo dx e tau = 0,2; o perfil de L = 10 ainda nao e o da onda desenvolvida",
                    nota=f"largura {a['largura1090_0p7']:.4f} (L=10) contra {b['largura1090_0p7']:.4f} (L=40); offset {a['offset_0p7']:+.5f} contra {b['offset_0p7']:+.5f} ({(b['offset_0p7'] / a['offset_0p7'] - 1) * 100:+.2f} %); "
                         f"onda progressiva {a['largura_TW']:.4f} e {a['offset_TW']:+.5f}")

    # ------------------------------------------------------------------ 3. independencia de malha, largura e forma contra a onda progressiva
    def extrap(v1, v2, v3, p):
        """Richardson: v(h), v(h/2), v(h/4) com ordem observada p -> valor em h -> 0"""
        return v3 + (v3 - v2) / (2.0 ** p - 1.0)

    def serie_forma(ms, chave, ref_chave):
        """ordem observada em dx e valor extrapolado contra a onda progressiva, para os tres niveis mais finos de ms"""
        v = [m[chave] for m in ms[-3:]]
        p = ordem3(*v)
        ext = extrap(*v, p) if p == p else float("nan")
        ref = ms[-1][ref_chave]
        return v, p, ext, ref

    for infl in ("B5b", "B5c"):
        ms = [pega("S1", infl, "LS1", N, 0.2) for N in (100, 200, 400, 800)]
        for jan, key in (("spec", "v_spec_rel"), ("dev", "v_dev_rel")):
            vals = np.array([m[key] for m in ms])
            spread = float((vals.max() - vals.min()) / vals.mean())
            ok = spread <= TOL_V
            vc.veredito(T, f"vf_indep_malha_{jan}_{inf_nome[infl]}", spread, 0.0, TOL_V, ok, "none" if ok else "D", malha="N=100-800",
                        dt=None, criterio=f"(max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela {'0,2-0,8L' if jan == 'spec' else '0,6-0,8L'})",
                        nota="vf_code por N: " + "; ".join(f"{m['vf_code_' + jan]*100:+.3f} %" for m in ms)
                             + ("" if jan == "spec" else "; diagnostico acrescentado (janela fora da matriz)"))
        w, p2, wext, wref = serie_forma(ms, "largura1090_0p7", "largura_TW")
        p1 = ordem3(*[m["largura1090_0p7"] for m in ms[:3]])
        ok = ORDEM_LO <= p2 <= ORDEM_HI
        vc.veredito(T, f"largura_ordem_dx_{inf_nome[infl]}", p2, 1.0, [ORDEM_LO, ORDEM_HI], ok, "none" if ok else "D", malha="N=100-800",
                    criterio="ordem observada da largura 10-90 % em dx (N = 200, 400, 800) na faixa bilateral 0,7-1,3 (fixada a priori)",
                    nota=f"larguras (N=100,200,400,800) = {', '.join(f'{x:.4f}' for x in [m['largura1090_0p7'] for m in ms])}; ordem (100,200,400) = {p1:.3f}; Da_dis = "
                         + ", ".join(f"{m['Da_dis']:.3f}" for m in ms))
        err = wext / wref - 1
        ok2 = abs(err) <= TOL_FORMA
        vc.veredito(T, f"largura_vs_onda_progressiva_{inf_nome[infl]}", err, 0.0, TOL_FORMA, ok2, "none" if ok2 else "M", malha="N=200-800",
                    criterio="largura 10-90 % extrapolada (Richardson, ordem observada, N = 200, 400, 800) contra a onda progressiva analitica do modelo continuo, tolerancia 5 % (fixada na revisao r1)",
                    nota=f"onda progressiva {wref:.4f} (= {wref/ms[-1]['cauda_vf_tau']:.2f} v_f tau = {wref/(V*0.2):.2f} v tau); extrapolada {wext:.4f}; N=800 medida {w[-1]:.4f} ({(w[-1]/wref-1)*100:+.1f} %); "
                         f"comprimentos: cauda v_f tau = {ms[-1]['cauda_vf_tau']:.4f}, cabeca lambda = {ms[-1]['cabeca_lambda']:.4f}; "
                         f"a referencia alpha_num + v tau = {ms[-1]['dx']*1.0 + V*0.2:.4f} da matriz nao e a largura da onda (registrada, ver LEIAME)")
        # a mesma verificacao em tau pequeno (0,0125, L = 2,5): refino de dx
        mt = [pega("S1", infl, "LS1", N, 0.0125, Lx=2.5) for N in (400, 800, 1600, 3200)]
        wt, pt, wte, wtr = serie_forma(mt, "largura1090_0p7", "largura_TW")
        okt = ORDEM_LO <= pt <= ORDEM_HI and abs(wte / wtr - 1) <= TOL_FORMA
        vc.veredito(T, f"largura_vs_onda_progressiva_tau0p0125_{inf_nome[infl]}", wte / wtr - 1, 0.0, TOL_FORMA, okt, "none" if okt else "D", malha="N=400-3200 (L=2,5)",
                    criterio="idem com tau = 0,0125, L = 2,5 (extrapolacao com os tres niveis mais finos, N = 800, 1600, 3200; dx/(v_f tau) = 0,25; 0,125; 0,0625) e ordem em 0,7-1,3",
                    nota=f"onda progressiva {wtr:.5f}; extrapolada {wte:.5f}; medidas {', '.join(f'{x:.5f}' for x in wt)}; ordem {pt:.3f}")
        # referencia da matriz (registrada)
        m8 = ms[-1]
        alpha_num = m8["dx"] * (1 + 1.0) / 2
        vc.veredito(T, f"largura_vs_alpha_mais_vtau_{inf_nome[infl]}", m8["largura1090_0p7"], alpha_num + V * 0.2, None, None, "none", malha="N=800",
                    dt=m8["dt"], criterio="registrado (referencia da matriz, nao e a largura da onda): largura 10-90 % contra alpha_num + v tau (v = u/phi0, Cr = 1)",
                    nota=f"alpha_num = {alpha_num:.4f}; v tau = {V*0.2:.4f}; v_f tau = {m8['vf_RH_rel']*V*0.2:.4f}; onda progressiva = {m8['largura_TW']:.4f}")
    # ---- refino de malha e de tau tambem com S0 (carga LS1) -- acrescentado na revisao r1
    for infl in ("B5b", "B5c"):
        msN = [pega("S0", infl, "LS1", N, 0.2) for N in (100, 200, 400, 800)]
        msT = [pega("S0", infl, "LS1", 800, tau) for tau in (0.2, 0.05, 0.0125)]
        # classe D se o erro desaparece com tau -> tau/4 (transitorio de formacao da onda)
        for jan, key, lab in (("spec", "v_spec_rel", "0,2-0,8L"), ("dev", "v_dev_rel", "0,6-0,8L")):
            vals = np.array([m[key] for m in msN]); spread = float((vals.max() - vals.min()) / vals.mean()); ok = spread <= TOL_V
            ok_tau = abs(msT[1][f"vf_code_{jan}"]) <= TOL_V
            vc.veredito(T, f"vf_indep_malha_{jan}_{inf_nome[infl]}_S0", spread, 0.0, TOL_V, ok, "none" if ok else ("D" if ok_tau else "M"), malha="N=100-800", conjunto="S0",
                        criterio=f"(max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela {lab}), constantes S0, carga LS1",
                        nota="vf_code por N: " + "; ".join(f"{m['vf_code_' + jan]*100:+.3f} %" for m in msN))
            vals = np.array([m[key] for m in msT]); spread = float((vals.max() - vals.min()) / vals.mean()); ok = spread <= TOL_V
            vc.veredito(T, f"vf_indep_tau_{jan}_{inf_nome[infl]}_S0", spread, 0.0, TOL_V, ok, "none" if ok else ("D" if ok_tau else "M"), malha="N=800", conjunto="S0",
                        criterio=f"(max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela {lab}), constantes S0, carga LS1",
                        nota="vf_code por tau: " + "; ".join(f"{m['vf_code_' + jan]*100:+.4f} %" for m in msT))
    # ------------------------------------------------------------------ 4. deslocamento da meia altura (offset)
    for infl in ("B5b", "B5c"):
        ms = [pega("S1", infl, "LS1", 800, tau) for tau in (0.2, 0.05, 0.0125)]
        off = [m["offset_0p7"] for m in ms]
        pa = float(np.log(off[0] / off[1]) / np.log(4)) if off[0] * off[1] > 0 else float("nan")
        pb = float(np.log(off[1] / off[2]) / np.log(4)) if off[1] * off[2] > 0 else float("nan")
        ok = (pa == pa) and (pb == pb) and ORDEM_LO <= pa <= ORDEM_HI and ORDEM_LO <= pb <= ORDEM_HI
        vc.veredito(T, f"offset_ordem_tau_{inf_nome[infl]}", [pa, pb], 1.0, [ORDEM_LO, ORDEM_HI], ok, "none" if ok else "D", malha="N=800",
                    criterio="ordem observada de abs(offset) em tau a N = 800 (0,2 -> 0,05 -> 0,0125), ambas na faixa bilateral 0,7-1,3 (faixa fixada a priori, restaurada na revisao r1)",
                    nota="offset (x_meia - x_massa) = " + ", ".join(f"{o:.5f}" for o in off) + "; offset da onda progressiva = "
                         + ", ".join(f"{m['offset_TW']:.5f}" for m in ms) + " (proporcional a tau); medido/onda = "
                         + ", ".join(f"{o/m['offset_TW']:.3f}" for o, m in zip(off, ms)) + "; Da_dis (dx/(v_f tau)) = "
                         + ", ".join(f"{m['Da_dis_vf']:.3f}" for m in ms) + ": a ordem superlinear vem da perda de resolucao em tau pequeno (N fixo), nao da fisica")
        # offset contra a onda progressiva, com refino de dx (tau = 0,2: N = 200-800; tau = 0,0125, L = 2,5: N = 400-1600)
        for lab, msd, tagn in (("tau0p2", [pega("S1", infl, "LS1", N, 0.2) for N in (100, 200, 400, 800)], "tau = 0,2, L = 10, N = 200, 400, 800"),
                               ("tau0p0125", [pega("S1", infl, "LS1", N, 0.0125, Lx=2.5) for N in (400, 800, 1600, 3200)], "tau = 0,0125, L = 2,5, N = 800, 1600, 3200 (nivel 400 so registrado)")):
            o3, po, oext, oref = serie_forma(msd, "offset_0p7", "offset_TW")
            err = oext / oref - 1
            okd = ORDEM_LO <= po <= ORDEM_HI and abs(err) <= TOL_FORMA
            vc.veredito(T, f"offset_vs_onda_progressiva_{lab}_{inf_nome[infl]}", err, 0.0, TOL_FORMA, okd, "none" if okd else "D", malha=tagn,
                        criterio=f"offset extrapolado (Richardson, {tagn}) contra o offset da onda progressiva, tolerancia 5 % (fixada na revisao r1), com ordem em dx na faixa 0,7-1,3",
                        nota=f"onda progressiva {oref:+.5f}; extrapolado {oext:+.5f}; medidos {', '.join(f'{x:+.5f}' for x in [m['offset_0p7'] for m in msd])}; ordem {po:.3f}; "
                             f"medido/onda no nivel mais fino {msd[-1]['offset_0p7']/oref:.3f}")
    # colapso do offset em Da_dis: offset/onda depende de dx/(v_f tau), nao de tau separadamente
    colapso = {}
    for infl in ("B5b", "B5c"):
        pts = [(m["Da_dis_vf"], m["offset_0p7"] / m["offset_TW"], m["id"]) for m in M.values()
               if m["conj"] == "S1" and m["carga"] == "LS1" and m["infl"] == infl and m["cr"] == 1.0 and not m["id"].endswith("_L40")]
        pts.sort()
        grupos = []
        for p_ in pts:
            if grupos and abs(p_[0] / grupos[-1][0][0] - 1) < 0.02:
                grupos[-1].append(p_)
            else:
                grupos.append([p_])
        gr = [g for g in grupos if len(g) > 1]
        spread = max((max(x[1] for x in g) - min(x[1] for x in g)) / np.mean([x[1] for x in g]) for g in gr) if gr else float("nan")
        colapso[infl] = pts
        vc.veredito(T, f"offset_colapso_Da_{inf_nome[infl]}", spread, 0.0, None, None, "none", malha="varias",
                    criterio="registrado: maxima dispersao relativa de offset/offset_onda entre rodadas com o mesmo dx/(v_f tau) e tau, L e N diferentes (invariancia de escala)",
                    nota="grupos (Da, medido/onda): " + " | ".join("; ".join(f"{x[0]:.4f}, {x[1]:.4f}" for x in g) for g in gr))
    # ------------------------------------------------------------------ 5. dt/2
    for infl in ("B5b", "B5c"):
        a = pega("S1", infl, "LS1", 400, 0.2); b = pega("S1", infl, "LS1", 400, 0.2, 0.5)
        dv = abs(b["v_dev_rel"] / a["v_dev_rel"] - 1)
        dv_s = abs(b["v_spec_rel"] / a["v_spec_rel"] - 1)
        ok = dv <= TOL_V and dv_s <= TOL_V
        vc.veredito(T, f"dt_meio_velocidade_{inf_nome[infl]}", max(dv, dv_s), 0.0, TOL_V, ok, "none" if ok else "D", malha="N=400", dt=[a["dt"], b["dt"]],
                    criterio="abs(v(dt/2)/v(dt) - 1) <= 0,5 % nas duas janelas (N = 400)",
                    nota=f"janela dev {dv*100:.4f} %; janela spec {dv_s*100:.4f} %; largura {a['largura1090_0p7']:.4f} -> {b['largura1090_0p7']:.4f}; "
                         f"offset {a['offset_0p7']:.4f} -> {b['offset_0p7']:.4f}")
    # ------------------------------------------------------------------ 6. balanco de sal com influxo
    pior = max(M.values(), key=lambda m: abs(m["salt_err_in"]))
    ok = abs(pior["salt_err_in"]) <= TOL_ERR
    ser_N = [pega("S1", "B5b", "LS1", N, 0.2)["salt_err_in"] for N in (100, 200, 400, 800)]
    vc.veredito(T, "salt_err_in_max", pior["salt_err_in"], 0.0, TOL_ERR, ok, "none", malha=f"N={pior['N']}", dt=pior["dt"],
                criterio="max abs(salt_err_in) <= 1e-12 sobre todas as rodadas (balances_with_inflow); criterio da matriz mantido e reprovado",
                nota=f"pior caso {pior['id']}; {sum(abs(m['salt_err_in']) > TOL_ERR for m in M.values())} de {len(M)} rodadas acima do limite. "
                     f"Desvio de especificacao, nao classe D/M/C/E: o criterio de 1e-12 e mais estrito que o criterio de parada do Newton do pacote (snes_atol = 1e-11, residuo absoluto), "
                     f"e o erro nao e monotono em N (S1/salmoura, N = 100-800: " + ", ".join(f"{x:.1e}" for x in ser_N) + "); "
                     f"nao foi testado com snes_atol menor porque isso exigiria alterar o resolvedor do pacote alem de P1/P2")
    vc.veredito(T, "n_cuts_total", int(sum(m["n_cuts"] for m in M.values())), 0, 0, all(m["n_cuts"] == 0 for m in M.values()), "none",
                criterio="n_cuts == 0 em todas as rodadas (dt fixo)")
    inv_y = max(m["Ymax_menos_cs"] for m in M.values()); inv_a = max(m["Amax"] for m in M.values()); inv_s = max(-min(m["Sa_min"], 0) for m in M.values())
    vc.veredito(T, "invariantes_Y_A_Sa", float(max(inv_y, inv_a, inv_s)), 0.0, 1e-9,
                max(inv_y, inv_a, inv_s) <= 1e-9, "none",
                criterio="Y <= c_s, A = 0, Sa >= 0 (sem sobre-oscilacao) em todas as rodadas, tolerancia 1e-9",
                nota=f"max(Y - c_s) = {inv_y:.2e}; max A = {inv_a:.2e}; max(-Sa) = {inv_s:.2e} (cada um sobre todas as rodadas)")
    # ------------------------------------------------------------------ 7. PHREEQC
    pq_cases = [r for r in pq.values() if not r["co2"] and not r["bateria60C"] and r["N"] in cs.N_PQ_ESPEC]
    dmax = max(r["desvio_max_cel"] for r in pq_cases)
    pior_pq = max(pq_cases, key=lambda r: r["desvio_max_cel"])
    vc.veredito(T, "phreeqc_discretude_shift", dmax, 1.0, 1.0, dmax < 1.0, "none", malha="N=20,40,80",
                criterio="max abs(x_f(PHREEQC) - x_f(analitico)) < 1 celula (todos os casos sem CO2, N = 20, 40, 80)",
                nota=f"{len(pq_cases)} corridas; pior {pior_pq['arquivo']}")
    r160 = [r for r in pq.values() if r["N"] == 160 and not r["co2"]]
    e160 = max(abs(r["vf_v_medido"] / r["vf_v_analitico"] - 1) for r in r160)
    e80 = max(abs(r["vf_v_medido"] / r["vf_v_analitico"] - 1) for r in pq.values() if r["N"] == 80 and not r["co2"] and not r["bateria60C"])
    e40 = max(abs(r["vf_v_medido"] / r["vf_v_analitico"] - 1) for r in pq.values() if r["N"] == 40 and not r["co2"] and not r["bateria60C"])
    e20 = max(abs(r["vf_v_medido"] / r["vf_v_analitico"] - 1) for r in pq.values() if r["N"] == 20 and not r["co2"] and not r["bateria60C"])
    vc.veredito(T, "phreeqc_inclinacao_N160", e160, 0.0, 0.005, e160 <= 0.005, "none", malha="N=160",
                criterio="abs(v_f/v medido (ajuste 0,2-0,8N) / analitico - 1) <= 0,5 % em N = 160 (extensao da matriz)",
                nota=f"maximo sobre os casos, ajuste com os pontos de borda 0,2N e 0,8N: N=20 {e20*100:.2f} %, N=40 {e40*100:.2f} %, N=80 {e80*100:.2f} %, N=160 {e160*100:.3f} %; "
                     f"sem os pontos de borda: " + ", ".join(f"N={N_} {max(abs(r['vf_v_medido_sem_borda']/r['vf_v_analitico']-1) for r in pq.values() if r['N']==N_ and not r['co2'] and not r['bateria60C'])*100:.3f} %" for N_ in cs.N_PQ)
                     + " (a escada do PHREEQC tem pontos exatamente em 0,2N e 0,8N; a inclinacao depende de incluir ou nao esses pontos; a referencia usada nas comparacoes e a analitica)")
    # ponte com a bateria
    ponte = {r["infl"]: r for r in pq.values() if r["bateria60C"]}
    ref_bat = {"B5b": 0.51659, "B5c": 0.61031}
    for infl, r in ponte.items():
        d = r["vf_v_analitico"] / ref_bat[infl] - 1
        vc.veredito(T, f"ponte_bateria60C_{infl}", r["vf_v_analitico"], ref_bat[infl], 5e-4, abs(d) <= 5e-4, "none", malha="N=20",
                    criterio="v_f/v analitico local (pitzer 3.8.6, 60 C, 148,04 atm, n = 4) dentro de 5e-4 do valor da bateria (M2)",
                    nota=f"diferenca {d:+.2e}; m_sat = {r['m_sat']:.4f}; inclinacao medida {r['vf_v_medido']:.5f}; desvio max. de posicao {r['desvio_max_cel']:.3f} celula")
    # CO2 (sensibilidade)
    for infl in ("B5b", "B5c"):
        for tag in ("nS1fis", "n4p0"):
            a = pq[(f"{infl}_{tag}", 40)]; b = pq[(f"{infl}_{tag}_co2", 40)]
            vc.veredito(T, f"sens_CO2g_{infl}_{tag}", b["vf_v_analitico"] / a["vf_v_analitico"] - 1, None, None, None, "none", malha="N=40",
                        criterio="registrado: efeito de CO2(g) (2,176091 log10 atm) em v_f/v do PHREEQC",
                        nota=f"v_f/v {a['vf_v_analitico']:.5f} -> {b['vf_v_analitico']:.5f}; m_sat {a['m_sat']:.4f} -> {b['m_sat']:.4f}")
    # ------------------------------------------------------------------ 8. cruzado: modo casado (i) e fisico (ii)
    # r2: criterios julgados na janela da matriz (spec, 0,2-0,8L); a janela dev (0,6-0,8L) fica como diagnostico (_dev).
    # A classe de uma falha e D se o diagnostico L = 40 (mesmo caso, dx = 0,025) cumpre o criterio na mesma janela; M caso contrario.
    cruz = []

    def pq_an(idc):
        return pq[(idc, 160)]["vf_v_analitico"]

    def campos_L40(c_, m):
        d = diag(m)
        c_["vf_sf_spec_L40"] = d["v_spec_rel"] if d else ""
        c_["vf_sf_dev_L40"] = d["v_dev_rel"] if d else ""
        c_["rel_P_spec_L40"] = d["v_spec_rel"] / c_["vf_PQ_analitico"] - 1 if d else ""
        c_["rel_P_dev_L40"] = d["v_dev_rel"] / c_["vf_PQ_analitico"] - 1 if d else ""
        return c_

    # modo casado (i), n do PHREEQC -> Sa0 do saltfines
    casados = [m for m in M.values() if m["carga"] in ("n1p6029", "n3p324", "n4p0") and m["N"] == 800 and m["tau"] == 0.2 and m["cr"] == 1.0]
    tagmap = {"n1p6029": "nS1fis", "n3p324": "nS0fis", "n4p0": "n4p0"}
    for m in casados:
        idc = f"{m['infl']}_{tagmap[m['carga']]}"
        ref = pq_an(idc)
        cruz.append(campos_L40({"modo": "i_n_PHREEQC", "id": m["id"], "conj": m["conj"], "infl": m["infl"], "carga": m["carga"], "Sa0": m["Sa0"],
                                "n": pq[(idc, 160)]["n"], "dm": pq[(idc, 160)]["dm"], "vf_PQ_analitico": ref,
                                "vf_PQ_medido_N160": pq[(idc, 160)]["vf_v_medido"], "vf_sf_dev": m["v_dev_rel"], "vf_sf_spec": m["v_spec_rel"],
                                "rel_P_dev": m["v_dev_rel"] / ref - 1, "rel_P_spec": m["v_spec_rel"] / ref - 1}, m))
    # modo casado pelo n casado: carga fisica do saltfines, n do PHREEQC que iguala os grupos
    for m in M.values():
        if m["carga"] in ("LS1", "LS0") and m["N"] == 800 and m["tau"] == 0.2 and m["cr"] == 1.0:
            idc = f"{m['infl']}_nm{m['conj']}L{m['carga'][1:]}"
            ref = pq_an(idc)
            cruz.append(campos_L40({"modo": "i_n_casado", "id": m["id"], "conj": m["conj"], "infl": m["infl"], "carga": m["carga"], "Sa0": m["Sa0"],
                                    "n": pq[(idc, 160)]["n"], "dm": pq[(idc, 160)]["dm"], "vf_PQ_analitico": ref,
                                    "vf_PQ_medido_N160": pq[(idc, 160)]["vf_v_medido"], "vf_sf_dev": m["v_dev_rel"], "vf_sf_spec": m["v_spec_rel"],
                                    "rel_P_dev": m["v_dev_rel"] / ref - 1, "rel_P_spec": m["v_spec_rel"] / ref - 1}, m))
    c_i = [c for c in cruz if c["modo"].startswith("i_")]

    def classe_L40_relP(falh):
        """D se toda falha tem diagnostico L = 40 que cumpre o criterio na janela spec; M caso contrario"""
        ok = len(falh) > 0 and all(c["rel_P_spec_L40"] != "" and abs(c["rel_P_spec_L40"]) <= TOL_RELP for c in falh)
        return "D" if ok else "M"

    for jan, lab in (("spec", "0,2-0,8L"), ("dev", "0,6-0,8L")):
        pior_c = max(c_i, key=lambda c: abs(c[f"rel_P_{jan}"]))
        ok = abs(pior_c[f"rel_P_{jan}"]) <= TOL_RELP
        falh = [c for c in c_i if abs(c[f"rel_P_{jan}"]) > TOL_RELP]
        diagn = "" if jan == "spec" else "diagnostico (janela fora da matriz); "
        vc.veredito(T, f"rel_P_max_{jan}", pior_c[f"rel_P_{jan}"], 0.0, TOL_RELP, ok,
                    "none" if ok else classe_L40_relP(falh), malha="N=800", dt=None,
                    criterio=f"{diagn}max abs(rel_P) <= 1 % sobre {len(c_i)} casos de modo casado (janela {lab})",
                    nota=f"pior caso {pior_c['id']} ({pior_c['modo']}); casos acima de 1 %: {len(falh)} de {len(c_i)}"
                         + ("; diagnostico L = 40 (janela 0,2-0,8L) cumpre 1 % em " + f"{sum(1 for c in falh if c['rel_P_spec_L40'] != '' and abs(c['rel_P_spec_L40']) <= TOL_RELP)} dessas {len(falh)}"))
    sel_n = [c for c in c_i if c["modo"] == "i_n_PHREEQC"]
    for jan, lab in (("spec", "janela da matriz 0,2-0,8L"), ("dev", "janela 0,6-0,8L, diagnostico")):
        pn = max(sel_n, key=lambda c: abs(c[f"rel_P_{jan}"])); falh_n = [c for c in sel_n if abs(c[f"rel_P_{jan}"]) > TOL_RELP]
        okn = abs(pn[f"rel_P_{jan}"]) <= TOL_RELP
        vc.veredito(T, f"rel_P_max_{jan}_n_PHREEQC", pn[f"rel_P_{jan}"], 0.0, TOL_RELP, okn, "none" if okn else classe_L40_relP(falh_n),
                    malha="N=800", criterio=f"max abs(rel_P) <= 1 % nos 12 casos de modo casado com n da lista do PHREEQC (1,6029; 3,324; 4,0), {lab}",
                    nota=f"pior caso {pn['id']}; acima de 1 %: {len(falh_n)} de {len(sel_n)}"
                         + ("" if not falh_n else " (" + ", ".join(f"{c['id']} {c[f'rel_P_{jan}']*100:+.2f} % (L=40: {c['rel_P_spec_L40']*100:+.3f} %)" for c in falh_n) + ")"))
    for c_ in c_i:
        if c_["rel_P_spec_L40"] != "":
            rp = c_["rel_P_spec_L40"]
            vc.veredito(T, f"rel_P_diagL40_{c_['conj']}_{inf_nome[c_['infl']]}_{c_['carga']}", rp, 0.0, TOL_RELP, abs(rp) <= TOL_RELP, "none" if abs(rp) <= TOL_RELP else "M",
                        malha="N=1600, L=40", criterio="abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio",
                        nota=f"em L=10: {c_['rel_P_spec']*100:+.2f} % (janela 0,2-0,8L), {c_['rel_P_dev']*100:+.2f} % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: {c_['rel_P_dev_L40']*100:+.4f} %")
    # modo fisico (ii)
    FIS = []
    for m in M.values():
        if m["carga"] not in ("LS1", "LS0") or m["N"] != 800 or m["tau"] != 0.2 or m["cr"] != 1.0:
            continue
        c = cs.conj(m["conj"])
        om_in = c["omega_0"] if m["infl"] == "B5b" else 0.0
        dc = c["c_s"] - om_in
        idc = f"{m['infl']}_nS{m['carga'][2:]}fis"
        q = pq[(idc, 160)]
        n, dm = q["n"], q["dm"]
        f1 = 1 - m["Sa0"] / cs.PHI0; f2 = 1 - c["c_s"]; f3 = dm * cs.V_HAL / (cs.V_SAT * dc)
        prod = f1 * f2 * f3
        G_pq = n / dm
        for jan in ("dev", "spec"):
            G_sf = 1.0 / m[f"v_{jan}_rel"] - 1.0
            m[f"G_ratio_{jan}"] = G_sf / G_pq
        pred_vsf = 1.0 / (1.0 + prod * G_pq)
        f = {"id": m["id"], "conj": m["conj"], "infl": m["infl"], "carga": m["carga"], "Sa0": m["Sa0"], "n": n, "dm": dm,
             "f_poro_ocupado": f1, "f_poro_liberado": f2, "f_base_volume_dc": f3, "produto_previsto": prod,
             "razao_G_medida_dev": m["G_ratio_dev"], "razao_G_medida_spec": m["G_ratio_spec"],
             "delta_estr_dev": m["G_ratio_dev"] / prod - 1, "delta_estr_spec": m["G_ratio_spec"] / prod - 1,
             "vf_PQ": q["vf_v_analitico"], "vf_sf_previsto": pred_vsf, "vf_sf_dev": m["v_dev_rel"], "vf_sf_spec": m["v_spec_rel"], "vf_sf_RH": m["vf_RH_rel"],
             "desvio_fisico_previsto": pred_vsf / q["vf_v_analitico"] - 1, "desvio_fisico_medido_dev": m["v_dev_rel"] / q["vf_v_analitico"] - 1,
             "desvio_fisico_medido_spec": m["v_spec_rel"] / q["vf_v_analitico"] - 1}
        d = diag(m)
        if d is not None:
            f["delta_estr_diagL40"] = (1.0 / d["v_spec_rel"] - 1.0) / G_pq / prod - 1
            f["delta_estr_diagL40_dev"] = (1.0 / d["v_dev_rel"] - 1.0) / G_pq / prod - 1
            f["desvio_fisico_diagL40_spec"] = d["v_spec_rel"] / q["vf_v_analitico"] - 1
        FIS.append(f)
    for f in FIS:
        cruz.append({"modo": "ii_fisico", **{k: f[k] for k in f}})

    def classe_L40_delta(falh):
        """delta_estr e funcao da velocidade medida (G = 1/(v_f/v) - 1 amplifica o erro de velocidade por 1/(1 - v_f/v), ate ~14 vezes
        no caso mais lento); a classe segue o diagnostico de velocidade em L = 40 (|vf_code| <= 0,5 % na janela 0,2-0,8L), nao o valor
        de delta_estr em L = 40, que pode continuar acima de 1 % por essa amplificacao (registrado na linha diagL40 correspondente)."""
        ok = len(falh) > 0 and all(diag(M[f["id"]]) is not None and abs(diag(M[f["id"]])["vf_code_spec"]) <= TOL_V for f in falh)
        return "D" if ok else "M"
    # delta_estr agregado por conjunto: janela da matriz (criterio) e janela dev (diagnostico)
    for cj in ("S1", "S0"):
        sel = [f for f in FIS if f["conj"] == cj]
        for jan, lab, pref in (("spec", "0,2-0,8L", ""), ("dev", "0,6-0,8L", "diagnostico (janela fora da matriz); ")):
            pior_f = max(sel, key=lambda f: abs(f[f"delta_estr_{jan}"]))
            ok = abs(pior_f[f"delta_estr_{jan}"]) <= TOL_DELTA
            falh = [f for f in sel if abs(f[f"delta_estr_{jan}"]) > TOL_DELTA]
            nome = f"delta_estr_max_{cj}" if jan == "spec" else f"delta_estr_dev_max_{cj}"
            vc.veredito(T, nome, pior_f[f"delta_estr_{jan}"], 0.0, TOL_DELTA, ok, "none" if ok else classe_L40_delta(falh), malha="N=800",
                        criterio=f"{pref}max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto {cj}, 2 influentes x 2 cargas, janela {lab})",
                        nota="; ".join(f"{f['infl']}/{f['carga']}: {f[f'delta_estr_{jan}']*100:+.3f} % (L=40: {f['delta_estr_diagL40']*100:+.3f} %)" if f.get("delta_estr_diagL40") is not None
                                       else f"{f['infl']}/{f['carga']}: {f[f'delta_estr_{jan}']*100:+.3f} %" for f in sel))
    for f in FIS:
        if f.get("delta_estr_diagL40") is not None:
            rd = f["delta_estr_diagL40"]
            vc.veredito(T, f"delta_estr_diagL40_{f['conj']}_{inf_nome[f['infl']]}_{f['carga']}", rd, 0.0, TOL_DELTA, abs(rd) <= TOL_DELTA, "none" if abs(rd) <= TOL_DELTA else classe_L40_delta([f]),
                        malha="N=1600, L=40", criterio="abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade)",
                        nota=f"em L=10: {f['delta_estr_spec']*100:+.2f} % (janela 0,2-0,8L), {f['delta_estr_dev']*100:+.2f} % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: {f['delta_estr_diagL40_dev']*100:+.4f} %")
    # desvio fisico contra o PHREEQC (registrado e classificado): janela da matriz e janela dev (diagnostico)
    for f in FIS:
        classe = "E" if f["conj"] == "S1" else "C"
        pred = f["desvio_fisico_previsto"]
        extra = ""
        if "desvio_fisico_diagL40_spec" in f:
            extra = f"; com a velocidade de L=40 (janela 0,2-0,8L): {f['desvio_fisico_diagL40_spec'] * 100:+.3f} %"
        base = (f"fatores poro ocupado {f['f_poro_ocupado']:.4f} x poro liberado {f['f_poro_liberado']:.4f} x base de volume {f['f_base_volume_dc']:.4f} = {f['produto_previsto']:.4f}; "
                f"v_f/v PQ {f['vf_PQ']:.4f}; n = {f['n']:.4f}")
        vc.veredito(T, f"desvio_fisico_{f['conj']}_{inf_nome[f['infl']]}_{f['carga']}", f["desvio_fisico_medido_spec"], pred, TOL_DELTA, None, classe, malha="N=800",
                    criterio="registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; "
                             "a diferenca para a previsao e o transitorio de formacao da onda (D)",
                    nota=f"v_f/v sf {f['vf_sf_spec']:.4f} (RH {f['vf_sf_RH']:.4f}); excesso sobre a previsao {(f['desvio_fisico_medido_spec'] - pred) * 100:+.2f} pontos percentuais; " + base + extra)
        vc.veredito(T, f"desvio_fisico_dev_{f['conj']}_{inf_nome[f['infl']]}_{f['carga']}", f["desvio_fisico_medido_dev"], pred, TOL_DELTA, None, classe, malha="N=800",
                    criterio="diagnostico (janela 0,6-0,8L, fora da matriz): idem",
                    nota=f"v_f/v sf {f['vf_sf_dev']:.4f} (RH {f['vf_sf_RH']:.4f}); " + base)
    # S0 contra S1 com a mesma carga fisica
    for infl in ("B5b", "B5c"):
        for ld in ("LS1", "LS0"):
            a = pega("S1", infl, ld, 800, 0.2); b = pega("S0", infl, ld, 800, 0.2)
            da, db = diag(a), diag(b)
            pred = b["vf_RH_rel"] / a["vf_RH_rel"]
            med_L40 = (db["v_spec_rel"] / da["v_spec_rel"]) if (da is not None and db is not None) else None
            for jan, lab, nome, pref in (("spec", "0,2-0,8L", "S0_vs_S1", ""), ("dev", "0,6-0,8L", "S0_vs_S1_dev", "diagnostico (janela fora da matriz); ")):
                med = b[f"v_{jan}_rel"] / a[f"v_{jan}_rel"]
                ok = abs(med / pred - 1) <= TOL_DELTA
                cl = "none" if ok else ("D" if (med_L40 is not None and abs(med_L40 / pred - 1) <= TOL_DELTA) else "M")
                vc.veredito(T, f"{nome}_{inf_nome[infl]}_{ld}", med, pred, TOL_DELTA, ok, cl, malha="N=800",
                            criterio=f"{pref}razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela {lab})",
                            nota=f"v_f/v S0 = {b[f'v_{jan}_rel']:.4f} (RH {b['vf_RH_rel']:.4f}); S1 = {a[f'v_{jan}_rel']:.4f} (RH {a['vf_RH_rel']:.4f}); desvio da razao {(med / pred - 1) * 100:+.2f} %"
                                 + (f"; em L=40 (janela 0,2-0,8L) {med_L40:.4f}, {(med_L40 / pred - 1) * 100:+.3f} %" if med_L40 is not None else ""))
            if med_L40 is not None:
                vc.veredito(T, f"S0_vs_S1_diagL40_{inf_nome[infl]}_{ld}", med_L40, pred, TOL_DELTA, abs(med_L40 / pred - 1) <= TOL_DELTA,
                            "none" if abs(med_L40 / pred - 1) <= TOL_DELTA else "M", malha="N=1600, L=40",
                            criterio="como S0_vs_S1, com S0 e S1 em L = 40 (janela 0,2-0,8L)", nota="S0 e S1 em L=40")
    # tau-scan do caso mais lento (S0, agua doce, carga S1)
    base = pega("S0", "B5c", "LS1", 800, 0.2)
    if "S0_B5c_LS1_N800_tau0.05" in M:
        m5 = M["S0_B5c_LS1_N800_tau0.05"]
        vc.veredito(T, "diag_tau_S0_fresh_LS1", m5["vf_code_dev"], base["vf_code_dev"], TOL_V, abs(m5["vf_code_dev"]) <= TOL_V, "none" if abs(m5["vf_code_dev"]) <= TOL_V else "M",
                    malha="N=800", criterio="vf_code (janela 0,6-0,8L) do pior caso com tau = 0,05; referencia = valor com tau = 0,2",
                    nota=f"janela 0,2-0,8L: {base['vf_code_spec']*100:+.3f} % (tau 0,2) -> {m5['vf_code_spec']*100:+.3f} % (tau 0,05)")
    # ------------------------------------------------------------------ transitorio de partida nao e efeito de saida (auditoria r1)
    a = pega("S1", "B5c", "LS1", 400, 0.2); b = M["S1_B5c_LS1_N1600_tau0.2_L40"]
    sa_ = carrega(f"sf_{a['id']}_serie"); sb_ = carrega(f"sf_{b['id']}_serie")
    ta, xa = np.array(sa_["t"]), np.array(sa_["x_f"]); tb, xb = np.array(sb_["t"]), np.array(sb_["x_f"])
    nn = min(len(ta), len(tb)); sel = xa[:nn] <= 7.0
    dmax = float(np.max(np.abs(xa[:nn][sel] - xb[:nn][sel]))); dtmax = float(np.max(np.abs(ta[:nn] - tb[:nn])))
    vrh_abs = carrega(f"sf_{a['id']}")["vf_RH_abs"]
    sl = {}
    for rot, (t_, x_) in (("L=10", (ta, xa)), ("L=40", (tb, xb))):
        s_ = (x_ >= 6.0) & (x_ <= 8.0); sl[rot] = float(np.polyfit(t_[s_], x_[s_], 1)[0] / vrh_abs - 1)
    vc.veredito(T, "transitorio_L10_vs_L40_mesmo_dx", dmax, 0.0, 1e-5, dmax <= 1e-5, "none", malha="N=400 (L=10) e N=1600 (L=40), dx = 0,025",
                dt=float(a["dt"]),
                criterio="max abs(x_f(t) em L=10 - x_f(t) em L=40) <= 1e-5 enquanto x_f <= 7 (mesmo dx e mesmo dt, S1, agua doce, LS1). Verificacao de consistencia: com upwind e u > 0 nenhuma celula recebe informacao de jusante, logo a igualdade vale por construcao; confirma que nao ha efeito do contorno de saida e nada alem disso",
                nota=f"max |dt| entre as series {dtmax:.1e}; inclinacao local em x_f 6-8 contra RH: L=10 {sl['L=10']*100:+.3f} %, L=40 {sl['L=40']*100:+.3f} %")
    # ------------------------------------------------------------------ desvio fisico S1 contra o piso de tolerancia de V01 (banda de c_s e omega_0)
    bandas = {b_["constante"]: b_ for b_ in json.load(open(os.path.join(vc.RAIZ, "V01_ancoras", "resultados", "bandas.json")))["dados"]}

    def desvio_fis(c_s_, om0_, infl):
        sa0_ = cs.PHI0 * cs.S_WR * om0_
        n_ = cs.n_fisico(sa0_)
        om_in_ = om0_ if infl == "B5b" else 0.0
        g_ = (sa0_ / cs.PHI0) * (1.0 - c_s_) / (c_s_ - om_in_)
        dm_ = cs.delta_m(infl)
        return (1.0 / (1.0 + g_)) / (dm_ / (n_ + dm_)) - 1.0
    bc, bo = bandas["c_s"], bandas["omega_0"]
    for infl in ("B5b", "B5c"):
        cen = desvio_fis(bc["central"], bo["central"], infl)
        vals = [desvio_fis(c_, o_, infl) for c_ in (bc["min"], bc["central"], bc["max"]) for o_ in (bo["min"], bo["central"])]
        vc.veredito(T, f"desvio_fisico_S1_LS1_banda_V01_{inf_nome[infl]}", cen, [min(vals), max(vals)], None, None, "E", malha="algebrico",
                    criterio="registrado: desvio fisico previsto (S1, carga LS1) no valor central e nos extremos da banda de V01 (c_s em [%.5f, %.5f], omega_0 em [%.5f, %.5f]; "
                             "piso de tolerancia de V05-V12 = %.2f %% para c_s, %.2f %% para omega_0)" % (bc["min"], bc["max"], bo["min"], bo["max"], bc["largura_rel"] * 100, bo["largura_rel"] * 100),
                    nota=f"central {cen*100:+.2f} %; extremos da banda {min(vals)*100:+.2f} % a {max(vals)*100:+.2f} %; "
                         "a atribuicao E (produto de fatores) e algebrica e vale para os valores centrais")
    # ------------------------------------------------------------------ gravacao
    for nome, linhas in (("metricas_cruzadas", cruz),):
        cols = []
        for r in linhas:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with open(os.path.join(RES, nome + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
            for r in linhas:
                w.writerow({k: r.get(k, "") for k in cols})
    with open(os.path.join(RES, "metricas_forma_frente.csv"), "w", newline="") as fh:
        cols = ["id", "conj", "infl", "carga", "L", "N", "tau", "Sa0", "Da_dis_vf", "vf_RH_rel", "largura1090_0p7", "largura_TW", "largura_sobre_TW",
                "largura_sobre_vf_tau", "largura_sobre_v_tau", "cauda_vf_tau", "cabeca_lambda", "offset_0p7", "offset_TW", "offset_sobre_TW"]
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for m in sorted(M.values(), key=lambda m: (m["conj"], m["infl"], m["carga"], m["tau"], m["L"], m["N"])):
            if "largura1090_0p7" not in m or m["cr"] != 1.0:
                continue
            w.writerow({"id": m["id"], "conj": m["conj"], "infl": m["infl"], "carga": m["carga"], "L": m["L"], "N": m["N"], "tau": m["tau"], "Sa0": m["Sa0"],
                        "Da_dis_vf": m["Da_dis_vf"], "vf_RH_rel": m["vf_RH_rel"], "largura1090_0p7": m["largura1090_0p7"], "largura_TW": m["largura_TW"],
                        "largura_sobre_TW": m["largura1090_0p7"] / m["largura_TW"], "largura_sobre_vf_tau": m["largura1090_0p7"] / m["cauda_vf_tau"],
                        "largura_sobre_v_tau": m["largura1090_0p7"] / (V * m["tau"]), "cauda_vf_tau": m["cauda_vf_tau"], "cabeca_lambda": m["cabeca_lambda"],
                        "offset_0p7": m["offset_0p7"], "offset_TW": m["offset_TW"], "offset_sobre_TW": m["offset_0p7"] / m["offset_TW"]})
    with open(os.path.join(RES, "metricas_phreeqc.csv"), "w", newline="") as fh:
        cols = ["arquivo", "id", "infl", "n", "N", "m_in", "co2", "bateria60C", "m_sat", "dm", "vf_v_analitico", "vf_v_medido", "desvio_max_cel", "desvio_min_cel"]
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for r in pq.values():
            w.writerow({k: r.get(k, "") for k in cols})
    json.dump({"fisico": FIS, "casado": [c for c in cruz if c["modo"].startswith("i_")]}, open(os.path.join(RES, "metricas_cruzadas.json"), "w"), indent=1)
    tabelas_md(M, pq, FIS, cruz)
    figuras(M, pq, FIS, cruz)
    figura6(M)
    print(vc.tabela_veredito_md(T))


def tabelas_md(M, pq, FIS, cruz):
    out = []

    def diag(m):
        return M.get(f"{m['conj']}_{m['infl']}_{m['carga']}_N1600_tau0.2_L40")

    # T1: refino S1 / carga S1
    out.append("**T1. Refino (conjunto S1, carga Sa0 = 0,010903).** v_f/v_RH: salmoura 0,72969, agua doce 0,82772. `vf_code` em %.\n")
    out.append("| Influente | N | tau | Cr | Da_dis | vf_code 0,2-0,8L | vf_code 0,6-0,8L | largura 10-90 % | offset | salt_err_in |\n|---|---|---|---|---|---|---|---|---|---|")
    ordem = sorted([m for m in M.values() if m["conj"] == "S1" and m["carga"] == "LS1" and m["L"] == cs.L],
                   key=lambda m: (m["infl"], -m["tau"], m["N"], -m["cr"]))
    for m in ordem:
        out.append(f"| {m['infl']} | {m['N']} | {m['tau']:g} | {m['cr']*1.0:g} | {m['Da_dis']:.3f} | {m['vf_code_spec']*100:+.3f} | {m['vf_code_dev']*100:+.4f} | "
                   f"{m['largura1090_0p7']:.4f} | {m['offset_0p7']:.5f} | {m['salt_err_in']:.2e} |")
    out.append("")
    out.append("**T2. Diagnostico do transitorio (dominio L = 40, N = 1600, dx = 0,025, tau = 0,2).** `vf_code` em %.\n")
    out.append("| Caso | vf_code L=10 (0,2-0,8L) | vf_code L=10 (0,6-0,8L) | vf_code L=40 (0,2-0,8L) | vf_code L=40 (0,6-0,8L) |\n|---|---|---|---|---|")
    for m in M.values():
        if m["id"].endswith("_L40"):
            base = M[m["id"].replace("N1600", "N800").replace("_L40", "")]
            out.append(f"| {base['conj']} {base['infl']} {base['carga']} | {base['vf_code_spec']*100:+.3f} | {base['vf_code_dev']*100:+.3f} | {m['vf_code_spec']*100:+.4f} | {m['vf_code_dev']*100:+.5f} |")
    out.append("")
    out.append("**T3. Modo casado (i).** v_f/v adimensional; rel_P em %, janela da matriz 0,2-0,8L (criterio), com a janela 0,6-0,8L (diagnostico) entre parenteses e, quando existe, rel_P do diagnostico L = 40 (janela 0,2-0,8L) na ultima coluna.\n")
    out.append("| Origem | Conjunto | Influente | Carga | Sa0 | n (mol/kgw) | (v_f/v) PHREEQC analitico | (v_f/v) PHREEQC medido N=160 | (v_f/v) saltfines (0,2-0,8L) | rel_P 0,2-0,8L (0,6-0,8L) | rel_P L=40 |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for c_ in cruz:
        if c_["modo"].startswith("i_"):
            l40 = f"{c_['rel_P_spec_L40']*100:+.3f}" if c_["rel_P_spec_L40"] != "" else "-"
            out.append(f"| {c_['modo']} | {c_['conj']} | {c_['infl']} | {c_['carga']} | {c_['Sa0']:.6f} | {c_['n']:.4f} | {c_['vf_PQ_analitico']:.5f} | {c_['vf_PQ_medido_N160']:.5f} | {c_['vf_sf_spec']:.5f} | {c_['rel_P_spec']*100:+.2f} ({c_['rel_P_dev']*100:+.3f}) | {l40} |")
    out.append("")
    out.append("**T4. Modo fisico (ii).** Fatores: poro ocupado (1 - Sa0/phi0), poro liberado (1 - c_s), base de volume de Dc. delta_estr e desvio fisico na janela da matriz 0,2-0,8L (criterio) e na janela 0,6-0,8L (diagnostico, entre parenteses); a ultima coluna e delta_estr com a velocidade de L = 40 (janela 0,2-0,8L).\n")
    out.append("| Conjunto | Influente | Carga | n | f_ocupado | f_liberado | f_base | produto | v_f/v PHREEQC | v_f/v sf previsto | v_f/v sf medido 0,2-0,8L (0,6-0,8L) | G_sf/G_PQ medida 0,2-0,8L | delta_estr 0,2-0,8L (0,6-0,8L) | desvio fisico previsto | desvio fisico medido 0,2-0,8L (0,6-0,8L) | delta_estr L=40 |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for f in FIS:
        l40 = f"{f['delta_estr_diagL40']*100:+.3f} %" if f.get("delta_estr_diagL40") is not None else "-"
        out.append(f"| {f['conj']} | {f['infl']} | {f['carga']} | {f['n']:.4f} | {f['f_poro_ocupado']:.4f} | {f['f_poro_liberado']:.4f} | {f['f_base_volume_dc']:.4f} | {f['produto_previsto']:.4f} | "
                   f"{f['vf_PQ']:.5f} | {f['vf_sf_previsto']:.5f} | {f['vf_sf_spec']:.5f} ({f['vf_sf_dev']:.5f}) | {f['razao_G_medida_spec']:.4f} | {f['delta_estr_spec']*100:+.2f} % ({f['delta_estr_dev']*100:+.3f} %) | "
                   f"{f['desvio_fisico_previsto']*100:+.2f} % | {f['desvio_fisico_medido_spec']*100:+.2f} % ({f['desvio_fisico_medido_dev']*100:+.2f} %) | {l40} |")
    out.append("")
    out.append("**T5. PHREEQC: inclinacao medida e desvio de posicao (casos sem CO2).** A escada tem pontos exatamente em 0,2 N e 0,8 N; a coluna 3 exclui esses pontos do ajuste.\n")
    out.append("| N | max abs(inclinacao/analitico - 1) (%), com pontos de borda | idem, sem pontos de borda | max desvio de posicao (celulas) |\n|---|---|---|---|")
    for N in cs.N_PQ:
        rr = [r for r in pq.values() if r["N"] == N and not r["co2"] and not r["bateria60C"]]
        out.append(f"| {N} | {max(abs(r['vf_v_medido']/r['vf_v_analitico']-1) for r in rr)*100:.3f} | {max(abs(r['vf_v_medido_sem_borda']/r['vf_v_analitico']-1) for r in rr)*100:.3f} | {max(r['desvio_max_cel'] for r in rr):.3f} |")
    out.append("")
    out.append("**T6. Forma da frente contra a onda progressiva analitica (S1, carga LS1, perfil em x_f = 0,7 L).** Da = dx/(v_f tau). Razoes medido/onda.\n")
    out.append("| Influente | tau | L | N | Da | largura medida | largura onda | razao | largura/(v_f tau) | largura/(v tau) | offset medido | offset onda | razao |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for m in sorted([m for m in M.values() if m["conj"] == "S1" and m["carga"] == "LS1" and m["cr"] == 1.0 and not m["id"].endswith("_L40")],
                    key=lambda m: (m["infl"], -m["tau"], m["N"])):
        out.append(f"| {m['infl']} | {m['tau']:g} | {m['L']:g} | {m['N']} | {m['Da_dis_vf']:.4f} | {m['largura1090_0p7']:.5f} | {m['largura_TW']:.5f} | {m['largura1090_0p7']/m['largura_TW']:.3f} | "
                   f"{m['largura1090_0p7']/m['cauda_vf_tau']:.3f} | {m['largura1090_0p7']/(V*m['tau']):.3f} | {m['offset_0p7']:+.5f} | {m['offset_TW']:+.5f} | {m['offset_0p7']/m['offset_TW']:.3f} |")
    out.append("")
    out.append("**T7. Largura e offset em 800 celulas (L = 10, tau = 0,2) para os casos de carga e constantes diferentes, contra a onda progressiva.**\n")
    out.append("| Conjunto | Influente | Carga | v_f/v | largura medida | largura onda | razao | largura/(v_f tau) | largura/(v tau) | cauda v_f tau | cabeca lambda | offset medido | offset onda |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for m in sorted([m for m in M.values() if m["N"] == 800 and m["tau"] == 0.2 and m["cr"] == 1.0 and m["L"] == cs.L], key=lambda m: (m["conj"], m["infl"], m["carga"])):
        out.append(f"| {m['conj']} | {m['infl']} | {m['carga']} | {m['vf_RH_rel']:.4f} | {m['largura1090_0p7']:.4f} | {m['largura_TW']:.4f} | {m['largura1090_0p7']/m['largura_TW']:.3f} | "
                   f"{m['largura1090_0p7']/m['cauda_vf_tau']:.2f} | {m['largura1090_0p7']/(V*m['tau']):.2f} | {m['cauda_vf_tau']:.4f} | {m['cabeca_lambda']:.4f} | {m['offset_0p7']:+.4f} | {m['offset_TW']:+.4f} |")
    out.append("")
    out.append("**T8. Refino com as constantes S0 (carga LS1).** `vf_code` em %, janelas 0,2-0,8L / 0,6-0,8L.\n")
    out.append("| Influente | N | tau | vf_code spec | vf_code dev | largura | offset |\n|---|---|---|---|---|---|---|")
    for m in sorted([m for m in M.values() if m["conj"] == "S0" and m["carga"] == "LS1" and m["L"] == cs.L and m["cr"] == 1.0], key=lambda m: (m["infl"], -m["tau"], m["N"])):
        out.append(f"| {m['infl']} | {m['N']} | {m['tau']:g} | {m['vf_code_spec']*100:+.3f} | {m['vf_code_dev']*100:+.4f} | {m['largura1090_0p7']:.4f} | {m['offset_0p7']:+.5f} |")
    out.append("")
    out.append("**T9. Refino de malha alem de N = 800 (L = 10, tau = 0,2, carga LS1).** `vf_code` em %, janelas 0,2-0,8L / 0,6-0,8L; as colunas finais repetem o diagnostico L = 40 (N = 1600, dx = 0,025) quando existe.\n")
    out.append("| Conjunto | Influente | N | dx | vf_code 0,2-0,8L | vf_code 0,6-0,8L |\n|---|---|---|---|---|---|")
    for conj in ("S1", "S0"):
        for infl in ("B5b", "B5c"):
            for m in sorted([m for m in M.values() if m["conj"] == conj and m["infl"] == infl and m["carga"] == "LS1" and m["tau"] == 0.2 and m["cr"] == 1.0 and m["L"] == cs.L], key=lambda m: m["N"]):
                out.append(f"| {conj} | {infl} | {m['N']} | {m['dx']:.5f} | {m['vf_code_spec']*100:+.3f} | {m['vf_code_dev']*100:+.4f} |")
            d = M.get(f"{conj}_{infl}_LS1_N1600_tau0.2_L40")
            if d is not None:
                out.append(f"| {conj} | {infl} | 1600 (L=40) | {d['dx']:.5f} | {d['vf_code_spec']*100:+.4f} | {d['vf_code_dev']*100:+.5f} |")
    out.append("")
    out.append("**T10. Razao (v_f/v)_S0/(v_f/v)_S1 na mesma carga fisica (N = 800, tau = 0,2).** Janela da matriz 0,2-0,8L (criterio), janela 0,6-0,8L (diagnostico) e L = 40 (janela 0,2-0,8L).\n")
    out.append("| Influente | Carga | RH | 0,2-0,8L | desvio | 0,6-0,8L | desvio | L=40 | desvio |\n|---|---|---|---|---|---|---|---|---|")
    for infl in ("B5b", "B5c"):
        for ld in ("LS1", "LS0"):
            a_ = M[f"S1_{infl}_{ld}_N800_tau0.2"]; b_ = M[f"S0_{infl}_{ld}_N800_tau0.2"]
            pred = b_["vf_RH_rel"] / a_["vf_RH_rel"]
            ms_ = b_["v_spec_rel"] / a_["v_spec_rel"]; md_ = b_["v_dev_rel"] / a_["v_dev_rel"]
            da_, db_ = diag(a_), diag(b_)
            ml = db_["v_spec_rel"] / da_["v_spec_rel"] if (da_ is not None and db_ is not None) else None
            out.append(f"| {infl} | {ld} | {pred:.4f} | {ms_:.4f} | {(ms_/pred-1)*100:+.2f} % | {md_:.4f} | {(md_/pred-1)*100:+.2f} % | " + (f"{ml:.4f} | {(ml/pred-1)*100:+.3f} % |" if ml is not None else "- | - |"))
    out.append("")
    open(os.path.join(RES, "tabelas_leiame.md"), "w").write("\n".join(out) + "\n")


def figuras(M, pq, FIS, cruz):
    vc.estilo()
    import matplotlib.pyplot as plt
    pal = vc.OKABE_ITO
    nomeinf = {"B5b": "brine inflow ($\\omega_{in}=\\omega_0$)", "B5c": "fresh-water inflow ($\\omega_{in}=0$)"}

    def run(conj, infl, carga, N, tau, cr=1.0):
        return f"{conj}_{infl}_{carga}_N{N}_tau{tau:g}" + ("" if cr == 1.0 else f"_Cr{cr:g}")

    # ---- Fig 1: x_f(t) e atraso em relacao a RH
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.5))
    for j, infl in enumerate(("B5b", "B5c")):
        for k, (N, tau) in enumerate(((100, 0.2), (400, 0.2), (800, 0.2), (800, 0.0125))):
            i = run("S1", infl, "LS1", N, tau)
            s = carrega(f"sf_{i}"); ser = carrega(f"sf_{i}_serie")
            t = np.array(ser["t"]); x = np.array(ser["x_f"])
            vrh = s["vf_RH_abs"]
            ax[0, j].plot(t * V / L, x / L, color=pal[k], label=f"N={N}, $\\tau$={tau:g}")
            ax[1, j].plot(x / L, (vrh * t - x), color=pal[k], label=f"N={N}, $\\tau$={tau:g}")
        ax[0, j].set_title(nomeinf[infl]); ax[0, j].set_xlabel("$v\\,t/L$ (pore volumes of initial pore)"); ax[0, j].set_ylabel("$x_f/L$ (mass front)")
        ax[1, j].set_xlabel("$x_f/L$"); ax[1, j].set_ylabel("lag $v_{f,RH}\\,t - x_f$")
        ax[1, j].axvspan(0.2, 0.8, color="0.9", zorder=0); ax[1, j].axvspan(0.6, 0.8, color="0.8", zorder=0)
        ax[0, j].legend(); ax[1, j].set_xlim(0, 0.95)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig1_posicao_e_atraso.png")); plt.close(fig)

    # ---- Fig 2: perfis de Sa (malha e tau)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for k, N in enumerate((100, 200, 400, 800)):
        i = run("S1", "B5b", "LS1", N, 0.2); p, tp = perfil(i, 0.7)
        s = carrega(f"sf_{i}")
        xm = L - p["Sa"].sum() * s["dx"] / s["Sa0"]
        ax[0].plot(p["x"] - xm, p["Sa"] / s["Sa0"], color=pal[k], label=f"N={N}")
    s8 = carrega("sf_" + run("S1", "B5b", "LS1", 800, 0.2))
    o8 = tw.onda(s8["c_s"], s8["omega_in"], s8["Sa0"], 0.2)
    ax[0].plot(o8["perfil_x"], o8["perfil_Sa_sobre_Sa0"], "k--", lw=1.0, label="traveling wave (continuous model)")
    ax[0].set_xlim(-2.0, 2.0); ax[0].set_xlabel("$x - x_f$ (mass front)"); ax[0].set_ylabel("$S_a/S_{a0}$"); ax[0].legend(fontsize=7); ax[0].set_title("mesh refinement, $\\tau$=0.2")
    for k, tau in enumerate((0.2, 0.05, 0.0125)):
        i = run("S1", "B5b", "LS1", 800, tau); p, tp = perfil(i, 0.7)
        s = carrega(f"sf_{i}")
        xm = L - p["Sa"].sum() * s["dx"] / s["Sa0"]
        ax[1].plot(p["x"] - xm, p["Sa"] / s["Sa0"], color=pal[k], label=f"$\\tau$={tau:g}")
        ot = tw.onda(s["c_s"], s["omega_in"], s["Sa0"], tau)
        ax[1].plot(ot["perfil_x"], ot["perfil_Sa_sobre_Sa0"], "k--", lw=0.8)
        ax[2].plot(p["x"] - xm, p["Y"], color=pal[k], label=f"$\\tau$={tau:g}")
    ax[1].set_xlim(-2.0, 2.0); ax[1].set_xlabel("$x - x_f$ (mass front)"); ax[1].set_ylabel("$S_a/S_{a0}$"); ax[1].legend(); ax[1].set_title("N=800, $\\tau$ refinement")
    ax[2].set_xlim(-2.0, 2.0); ax[2].set_xlabel("$x - x_f$ (mass front)"); ax[2].set_ylabel("$Y$ (dissolved salt per pore volume)"); ax[2].legend(); ax[2].set_title("N=800, dissolved salt")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig2_perfis_frente.png")); plt.close(fig)

    # ---- Fig 3: refino (velocidade, largura, offset)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    for j, infl in enumerate(("B5b", "B5c")):
        Nall = sorted(m["N"] for m in M.values() if m["conj"] == "S1" and m["infl"] == infl and m["carga"] == "LS1" and m["tau"] == 0.2 and m["cr"] == 1.0 and m["L"] == cs.L)
        ms = [M[run("S1", infl, "LS1", N, 0.2)] for N in Nall]
        dxs = [m["dx"] for m in ms]
        ax[0].plot(dxs, [m["vf_code_spec"] * 100 for m in ms], "o-", color=pal[j], label=f"{infl}, window 0.2-0.8L")
        ax[0].plot(dxs, [m["vf_code_dev"] * 100 for m in ms], "s--", color=pal[j + 2], label=f"{infl}, window 0.6-0.8L")
        ms = [m for m in ms if m["N"] <= 800]
        dxs = [m["dx"] for m in ms]
        ax[1].plot(dxs, [m["largura1090_0p7"] for m in ms], "o-", color=pal[j], label=f"{infl}, $\\tau$=0.2")
        ax[1].axhline(ms[-1]["largura_TW"], color=pal[j], ls="--", lw=0.9)
        pts = sorted([(m["Da_dis_vf"], m["offset_0p7"] / m["offset_TW"], m["tau"]) for m in M.values()
                      if m["conj"] == "S1" and m["carga"] == "LS1" and m["infl"] == infl and m["cr"] == 1.0 and m["L"] != 40.0])
        for tau_, mk in ((0.2, "o"), (0.05, "s"), (0.0125, "^")):
            q = [(a_, b_) for a_, b_, t_ in pts if t_ == tau_]
            ax[2].plot([a_ for a_, _ in q], [b_ for _, b_ in q], mk, color=pal[j], mfc="none" if tau_ != 0.2 else pal[j], label=f"{infl}, $\\tau$={tau_:g}")
    ax[0].axhspan(-0.5, 0.5, color="0.9", zorder=0)
    from matplotlib.ticker import NullFormatter
    ax[0].set_xscale("log"); ax[0].xaxis.set_minor_formatter(NullFormatter()); ax[0].set_xlabel("$\\Delta x$"); ax[0].set_ylabel("$v_{f,meas}/v_{f,RH}-1$  (%)"); ax[0].legend(fontsize=7)
    ax[1].set_xscale("log"); ax[1].xaxis.set_minor_formatter(NullFormatter()); ax[1].set_xlabel("$\\Delta x$"); ax[1].set_ylabel("10-90 % width of $S_a$ front"); ax[1].legend(fontsize=7, title="dashed: traveling wave", title_fontsize=7)
    ax[2].axhline(1.0, color="k", lw=0.8, ls="--")
    ax[2].set_xscale("log"); ax[2].set_xlabel("$\\Delta x/(v_f\\tau)$"); ax[2].set_ylabel("offset / offset of traveling wave"); ax[2].legend(fontsize=6, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig3_refino.png")); plt.close(fig)

    # ---- Fig 4: v_f/v comparacao entre codigos
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    c_i = [c for c in cruz if c["modo"].startswith("i_")]
    for k, modo in enumerate(("i_n_PHREEQC", "i_n_casado")):
        sel = [c for c in c_i if c["modo"] == modo]
        nm_ = {"i_n_PHREEQC": "n from PHREEQC list (1.60, 3.32, 4.0)", "i_n_casado": "physical $S_{a0}$, matched n"}[modo]
        ax[0].plot([c["vf_PQ_analitico"] for c in sel], [c["vf_sf_spec"] for c in sel], "o", color=pal[k], label=nm_ + ", window 0.2-0.8L")
        ax[0].plot([c["vf_PQ_analitico"] for c in sel], [c["vf_sf_dev"] for c in sel], "x", color=pal[k], label=nm_ + ", window 0.6-0.8L (diagnostic)")
    xx = np.linspace(0.45, 0.95, 10); ax[0].plot(xx, xx, "k-", lw=0.8); ax[0].plot(xx, xx * 1.01, "k:", lw=0.6); ax[0].plot(xx, xx / 1.01, "k:", lw=0.6)
    ax[0].set_xlabel("$(v_f/v)_{PHREEQC}$ (analytical, Δm/(n+Δm))"); ax[0].set_ylabel("$(v_f/v)_{saltfines}$ (measured)"); ax[0].set_title("group-matched mode (i), $\\pm$1 % band"); ax[0].legend(fontsize=6)
    lab = []
    for k, f in enumerate(FIS):
        ax[1].bar(k - 0.2, f["vf_PQ"], 0.4, color=pal[0]); ax[1].bar(k + 0.2, f["vf_sf_spec"], 0.4, color=pal[1])
        ax[1].plot([k + 0.2], [f["vf_sf_dev"]], "kD", ms=4, mfc="white")
        ax[1].plot([k + 0.0], [f["vf_sf_previsto"]], "k_", ms=14)
        lab.append(f"{f['conj']}\n{inf_short(f['infl'])}\nload {f['carga'][1:]}")
    ax[1].set_xticks(range(len(FIS))); ax[1].set_xticklabels(lab, fontsize=7)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax[1].legend(handles=[Patch(color=pal[0], label="PHREEQC (analytical, physical n)"), Patch(color=pal[1], label="saltfines (measured, window 0.2-0.8L)"),
                          Line2D([], [], color="k", marker="D", mfc="white", ls="", ms=4, label="saltfines, window 0.6-0.8L (diagnostic)"),
                          Line2D([], [], color="k", marker="_", ls="", ms=14, label="structural prediction (developed wave)")], fontsize=7)
    ax[1].set_ylabel("$v_f/v$"); ax[1].set_ylim(0.4, 1.0)
    ax[1].set_title("physical mode (ii): constants set / inflow / load set")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig4_velocidade_entre_codigos.png")); plt.close(fig)

    # ---- Fig 5: PHREEQC (discretude e perfis) contra saltfines
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 3.9))
    for k, N in enumerate((20, 40, 80, 160)):
        d = carrega(f"phreeqc_v05_B5b_50C_nS1fis_N{N}")
        s = np.array(d["shift"]); dv = np.array(d["desvio_cel"])
        ok = np.array(d["xf_cel"]) <= 0.95 * N
        ax[0].plot(s[ok] * 0 + np.array(d["xf_cel"])[ok] / N, dv[ok], color=pal[k], label=f"N={N}")
    ax[0].axhline(1, color="k", lw=0.6); ax[0].axhline(0, color="k", lw=0.6)
    ax[0].set_xlabel("$x_f/L$"); ax[0].set_ylabel("PHREEQC front − analytical (cells)"); ax[0].legend(); ax[0].set_title("PHREEQC shift discreteness, brine, n=1.60")
    # halita por celula (N=80, nS1fis) em shift ~ 0,5 N/ v contra Sa saltfines em x_f = 0.5L (mesma carga relativa)
    from matplotlib.ticker import NullFormatter
    pqi = os.path.join(cs.AQUI, "pqi", "v05_B5b_50C_nmS1LS1_N160.pqi")
    r = vc.run_pqi(pqi)
    tab = [x for x in r["tabela"] if 1 <= x["cell"] <= 160]
    n = pq[("B5b_nmS1LS1", 160)]["n"]; ana = pq[("B5b_nmS1LS1", 160)]["vf_v_analitico"]
    sh = int(round(0.7 * 160 / ana))
    hp = np.array([x["halita_molkgw"] for x in tab if x["shift"] == sh]); xc = (np.arange(160) + 0.5) / 160
    ax[1].step(xc * L, hp / n, where="mid", color=pal[0], label=f"PHREEQC (N=160, shift {sh})")
    pf, tp = perfil(run("S1", "B5b", "LS1", 800, 0.2), 0.7)
    s = carrega("sf_" + run("S1", "B5b", "LS1", 800, 0.2))
    ax[1].plot(pf["x"], pf["Sa"] / s["Sa0"], color=pal[1], label="saltfines (N=800, $\\tau$=0.2)")
    ax[1].set_xlabel("x"); ax[1].set_ylabel("$S_a/S_{a0}$ and halite/n"); ax[1].legend(); ax[1].set_title("front shape at $x_f \\approx 0.7L$ (matched load)")
    ax[1].set_xlim(5, 9)
    for k, (N, e) in enumerate(((20, None), (40, None), (80, None), (160, None))):
        rr = [r for (idc, NN), r in pq.items() if NN == N and not r["co2"] and not r["bateria60C"]]
        ax[2].plot([N] * len(rr), [abs(r["vf_v_medido"] / r["vf_v_analitico"] - 1) * 100 for r in rr], "o", color=pal[0], alpha=0.5)
    ax[2].set_yscale("log"); ax[2].set_xscale("log"); ax[2].xaxis.set_minor_formatter(NullFormatter()); ax[2].set_xticks([20, 40, 80, 160]); ax[2].set_xticklabels(["20", "40", "80", "160"]); ax[2].set_xlabel("PHREEQC cells N"); ax[2].set_ylabel("|slope/analytical − 1| (%)"); ax[2].set_title("PHREEQC measured slope, all non-CO$_2$ cases")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig5_phreeqc.png")); plt.close(fig)


def figura6(M):
    """transitorio de formacao da onda: erro de velocidade contra dx (L = 10, tau = 0,2) e diagnostico L = 40"""
    vc.estilo()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullFormatter
    pal = vc.OKABE_ITO
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=False)
    k = 0
    for conj in ("S1", "S0"):
        for infl in ("B5b", "B5c"):
            ms = sorted([m for m in M.values() if m["conj"] == conj and m["infl"] == infl and m["carga"] == "LS1" and m["tau"] == 0.2 and m["cr"] == 1.0 and m["L"] == cs.L], key=lambda m: m["N"])
            lab = f"{conj}, {'brine' if infl == 'B5b' else 'fresh'}"
            for j, (key, jan) in enumerate((("vf_code_spec", "window 0.2-0.8L"), ("vf_code_dev", "window 0.6-0.8L"))):
                ax[j].plot([m["dx"] for m in ms], [m[key] * 100 for m in ms], "o-", color=pal[k], label=lab)
                d = M.get(f"{conj}_{infl}_LS1_N1600_tau0.2_L40")
                if d is not None:
                    ax[j].plot([d["dx"]], [d[key] * 100], "*", color=pal[k], ms=11, mec="k")
                ax[j].set_title(jan + ", $L=10$, $\\tau$=0.2 (star: $L=40$, same $\\Delta x$)")
            k += 1
    for j in range(2):
        ax[j].axhspan(-0.5, 0.5, color="0.9", zorder=0)
        ax[j].set_xscale("log"); ax[j].xaxis.set_minor_formatter(NullFormatter())
        ax[j].set_xlabel("$\\Delta x$"); ax[j].set_ylabel("$v_{f,meas}/v_{f,RH}-1$  (%)")
        ax[j].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig6_transitorio_refino_malha.png")); plt.close(fig)


def inf_short(i):
    return "brine" if i == "B5b" else "fresh"


if __name__ == "__main__":
    main()
