# -*- coding: utf-8 -*-
"""Auditoria r4: inicio da cristalizacao recalculado das series brutas (108 + 14) e dos JSON da varredura (56),
sem importar compara.py, metricas.py nem casos.py. Constantes lidas dos Params gravados em cada series/<id>.json."""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import glob, gzip, json, math, os
import numpy as np
R = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
out = []
for fj in sorted(glob.glob(R + "/series/*.json")):
    cid = os.path.basename(fj)[:-5]
    if "20celulas" in cid:
        continue
    meta = json.load(open(fj)); pp = meta["params"]; c = meta["caso"]
    d = np.genfromtxt(gzip.open(fj[:-5] + ".csv.gz", "rt"), delimiter=",", names=True)
    cs, cg, cw, om, tau = pp["c_s"], pp["c_g"], pp["c_w"], c["omega_r"], pp["tau_salt"]
    phi0, swr, u = pp["porosidade"], pp["s_wr"], pp["u_darcy"]; dx = meta["dx"]; dt = meta["dt"]
    a = 1 - cw - cg
    Sl0 = d["S_l"][0]
    fV = 1 - d["S_l"] / Sl0
    fs = 1 - om / cs
    h = dt * cw * u / (a * phi0 * dx * Sl0)
    # passo medido antes do inicio
    ion = int(np.argmax(d["cry"] > 1e-12))
    hm = np.diff(fV[:ion])
    q = fs / h
    k = math.floor(q + 1e-9)
    eps = q - k
    if eps < 1e-9: eps = 0.0
    K = a / (a - cs * (1 - cw)); r = dt / tau
    R0 = K * (1 + r) / (K + r)
    razao = abs(fV[ion] - fs) / h
    cortes = int(np.sum(d["dt"][1:ion + 1] < dt * (1 - 1e-9)))
    out.append(dict(id=cid, x=cid.endswith("x"), conj=c["conjunto"], r=r, K=K, R0=R0, eps=eps, razao=razao,
                    pred=(1 - eps) * R0, dev=abs(razao / ((1 - eps) * R0) - 1), ion=ion, prev=k + 1,
                    hdev=float(np.max(np.abs(hm / h - 1))) if hm.size else 0.0, cortes=cortes, ncuts=meta["n_cuts"],
                    nsteps=meta["n_steps"]))
M = [o for o in out if not o["x"]]; X = [o for o in out if o["x"]]
print("n principal", len(M), "controle", len(X))
for nome, S in (("principal", M), ("controle", X)):
    w = max(S, key=lambda o: o["razao"])
    print(f"[{nome}] razao max {w['razao']:.6f} ({w['id']}, r={w['r']:.3f}, eps={w['eps']:.4f}); dev max {max(o['dev'] for o in S):.3e}; "
          f"inicio errado {sum(o['ion'] != o['prev'] for o in S)}; cortes ate inicio {sum(o['cortes'] for o in S)}; passo pre-inicio desvio max {max(o['hdev'] for o in S):.2e}; "
          f"razao/K max {max(o['razao']/o['K'] for o in S):.5f}; K [{min(o['K'] for o in S):.4f}, {max(o['K'] for o in S):.4f}]")
on = [o for o in M if o["eps"] == 0.0]; off = [o for o in M if o["eps"] > 0]
print("sobre o no:", len(on), {o["conj"] for o in on}, "razao max", max(o["razao"] for o in on), "acima de 1:", sum(o["razao"] > 1 for o in on))
w = max(off, key=lambda o: o["razao"])
print("fora:", len(off), {o["conj"] for o in off}, "razao max", w["razao"], w["id"], w["eps"], "acima de 1:", sum(o["razao"] > 1 for o in off))
rr = [o for o in off if o["r"] <= 0.1]; print("fora com r<=0.1:", len(rr), max(o["razao"] for o in rr))
rr = [o for o in M if o["r"] <= 0.1]; w = max(rr, key=lambda o: o["razao"]); print("todas r<=0.1:", len(rr), w["razao"], w["id"])
from collections import Counter
print("eps fora:", sorted(Counter(round(o["eps"], 3) for o in off).items()))
ec = [1 - 1 / o["R0"] for o in off]; print("eps critico fora: [%.3e, %.4f]" % (min(ec), max(ec)))
print("controle: razao [%.4f, %.4f], eps [%.3f, %.3f], com n_cuts>0: %d, cortes %d, passos %d" % (min(o["razao"] for o in X), max(o["razao"] for o in X),
      min(o["eps"] for o in X), max(o["eps"] for o in X), sum(o["ncuts"] > 0 for o in X), sum(o["ncuts"] for o in X), sum(o["nsteps"] for o in X)))
print("controle n_cuts:", sorted(o["ncuts"] for o in X))
# varredura
E = [json.load(open(f)) for f in sorted(glob.glob(R + "/onset_eps/*.json"))]
ref = {o["id"]: o for o in M}
Ev = []
for e in E:
    meta = json.load(open(R + "/series/" + e["ref"] + ".json")); pp = meta["params"]; c = meta["caso"]
    cs, cg, cw, om, tau = pp["c_s"], pp["c_g"], pp["c_w"], c["omega_r"], pp["tau_salt"]
    a = 1 - cw - cg; dt = e["dt"]
    h = dt * cw * pp["u_darcy"] / (a * pp["porosidade"] * meta["dx"] * pp["s_wr"])
    fs = 1 - om / cs; q = fs / h; k = math.floor(q); eps = q - k
    K = a / (a - cs * (1 - cw)); r = dt / tau; R0 = K * (1 + r) / (K + r)
    raz = abs(e["f_V_on"] - fs) / h
    Ev.append(dict(ref=e["ref"], ep=e["eps_pedido"], eps=eps, r=r, K=K, R0=R0, razao=raz, pred=(1 - eps) * R0, dev=abs(raz / ((1 - eps) * R0) - 1),
                   on_ok=e["n_on"] == k + 1, cut=e["cortes_nesta_rodada"], hdev=abs(h / e["passo_fV"] - 1), rdev=abs(raz / e["razao"] - 1)))
S = [x for x in Ev if x["cut"] == 0]; C = [x for x in Ev if x["cut"] > 0]
w = max(S, key=lambda x: x["razao"])
print(f"varredura: {len(Ev)} rodadas, {len(S)} sem corte; razao max {w['razao']:.6f} ({w['ref']}, eps={w['eps']:.4f}); >1: {sum(x['razao'] > 1 for x in S)}; "
      f"eps<=0.05: {len([x for x in S if x['ep'] <= 0.05])}, >1 entre elas {sum(x['razao'] > 1 for x in S if x['ep'] <= 0.05)}; dev max {max(x['dev'] for x in S):.3e}; "
      f"inicio errado {sum(not x['on_ok'] for x in Ev)}; |h/h_exec - 1| max {max(x['hdev'] for x in Ev):.1e}; |razao/razao_exec - 1| max {max(x['rdev'] for x in Ev):.1e}; razao/K max {max(x['razao']/x['K'] for x in S):.5f}")
for x in C: print("  corte:", x["ref"], x["ep"], round(x["razao"], 4), "pred", round(x["pred"], 4), "eps", round(x["eps"], 4))
for x in S:
    if x["ep"] in (0.1, 0.05, 0.01) and x["razao"] > 1: print("  ", x["ref"], x["ep"], round(x["razao"], 4), "r=%.3f" % x["r"])
alld = [o["dev"] for o in M] + [o["dev"] for o in X] + [x["dev"] for x in S]
print("dev max total (%d rodadas): %.3e" % (len(alld), max(alld)))
allK = [o["razao"] / o["K"] for o in M + X] + [x["razao"] / x["K"] for x in S]
print("razao/K max (%d rodadas): %.5f; K max %.4f" % (len(allK), max(allK), max(o["K"] for o in M + X)))
print("R0-1 por referencia:", sorted({(x["ref"], round(x["r"], 3), round(x["R0"], 4), round(1 - 1 / x["R0"], 5)) for x in S if x["ep"] == 0.5}))
json.dump({"series": out, "varredura": Ev}, open(os.path.dirname(os.path.abspath(__file__)) + "/a4_onset.json", "w"), indent=0)
