"""Auditoria r4 de V10: recalculo independente do teste da RH do sal no instante de passagem.
Le apenas resultados/saltfines/*.npz e *.json. Nao importa compara.py.
x_dry(t) e recalculado do perfil S_l (primeiro cruzamento ascendente de 0,3 por interpolacao linear entre centros)
e comparado com o x_dry gravado no json da rodada.
"""
import json, os, sys
import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "saltfines")
U = 1.0
OUT = {}


def xcross(x, s, thr=0.30):
    i = int(np.argmax(s >= thr))
    if i == 0:
        return x[0]
    return x[i - 1] + (thr - s[i - 1]) * (x[i] - x[i - 1]) / (s[i] - s[i - 1])


def analisa(tag, dks=(2, 4, 8), meia=0.25, xd_src="json", vmode="central"):
    z = np.load(os.path.join(D, tag + ".npz"))
    j = json.load(open(os.path.join(D, tag + ".json")))
    t, x = z["t"], z["x"]
    n = len(t)
    xd_json = np.array([a["x_dry"] for a in j["amostras"]])
    xd_me = np.array([xcross(x, z["S_l"][k]) for k in range(n)])
    xd = xd_json if xd_src == "json" else xd_me
    T = z["phi"] * (z["Y"] + z["A"]) + z["Sa"]
    F = U * z["psi_l"] * (z["Y"] + z["A"])
    idry = [int(np.argmax(z["S_l"][k] >= 0.30)) for k in range(n)]
    sel = t >= 3.0 - 1e-9
    v_fim = np.polyfit(t[sel], xd[sel], 1)[0]
    jan = (x >= 1.0) & (x <= xd[-1] - 1.0)
    plat = np.median(z["Sa"][-1][jan])
    ks = [k for k in range(1, n - 1) if t[k] >= 3.0 - 1e-9 and 1.0 <= xd[k] <= xd[-1] - 1.0]
    if vmode == "central":
        vl = {k: (xd[k + 1] - xd[k - 1]) / (t[k + 1] - t[k - 1]) for k in ks}
    elif vmode == "back":
        vl = {k: (xd[k] - xd[k - 1]) / (t[k] - t[k - 1]) for k in ks}
    else:  # global fit
        vl = {k: v_fim for k in ks}
    dep = {k: z["Sa"][-1][(x >= xd[k] - meia) & (x <= xd[k] + meia)].mean() for k in ks}
    res = {"tag": tag, "ks": ks, "t": [float(t[k]) for k in ks], "max_dxd_json_me": float(np.max(np.abs(xd_json - xd_me))),
           "plat": float(plat), "v_fim": float(v_fim)}
    for dk in dks:
        Tk = np.array([T[k][idry[k] + dk] for k in ks])
        Fv = np.array([F[k][idry[k] + dk] / vl[k] for k in ks])
        pred = Tk - Fv
        d = np.array([dep[k] for k in ks])
        i_f = idry[-1] + dk
        Spf = T[-1][i_f] - F[-1][i_f] / v_fim
        r = {"LR_t": float((d / pred).mean()), "LR_t_min": float((d / pred).min()), "LR_t_max": float((d / pred).max()),
             "frac": float(((Tk - d) / Fv).mean()), "F_vT": float((Fv / Tk).mean()), "F_vT_min": float((Fv / Tk).min()),
             "F_vT_max": float((Fv / Tk).max()), "dep_T": float((d / Tk).mean()),
             "LR_final": float(plat / Spf), "excesso": float((plat / Spf) / (d / pred).mean() - 1),
             "deriva_Sa_prev": float(pred.mean() / Spf - 1), "deriva_Ta": float(Tk.mean() / T[-1][i_f] - 1),
             "Ta_fim_sobre_prim": float(T[-1][i_f] / Tk[0] - 1), "F_vT_final": float(F[-1][i_f] / v_fim / T[-1][i_f]),
             "F_vT_prim": float(Fv[0] / Tk[0]),
             # identidade: excesso exato = plat/(Spf*mean(d/pred)) - 1; com d = plat constante -> media harmonica(pred)/Spf - 1
             "harm_pred_sobre_Spf": float(1.0 / np.mean(1.0 / pred) / Spf - 1),
             "dep_cv": float(d.std() / d.mean())}
        res[dk] = r
    i0, i1 = idry[ks[0]] + 4, idry[-1] + 4
    q = lambda f: float(z[f][-1][i1] / z[f][ks[0]][i0] - 1)
    res["decomp"] = {"phi": q("phi"), "S_l": q("S_l"), "omega": float((z["Y"][-1][i1] / z["S_l"][-1][i1]) / (z["Y"][ks[0]][i0] / z["S_l"][ks[0]][i0]) - 1),
                     "psi_l": q("psi_l"), "T": float(T[-1][i1] / T[ks[0]][i0] - 1), "Sa_a_prim": float(z["Sa"][ks[0]][i0]),
                     "Sa_a_fim": float(z["Sa"][-1][i1]), "A_a_fim": float(z["A"][-1][i1])}
    return res


def main():
    tags = []
    for s in ("a", "f"):
        for c in ("S0", "S1", "S1g"):
            for N in (500, 1000, 2000, 4000):
                tags.append(f"{s}_{c}_N{N}")
    for s in ("g1", "g2"):
        for c in ("S0", "S1"):
            for N in (500, 1000):
                tags.append(f"{s}_{c}_N{N}")
    for tg in tags:
        if not os.path.exists(os.path.join(D, tg + ".npz")):
            print("falta", tg); continue
        r = analisa(tg)
        OUT[tg] = r
        r4, r2, r8 = r[4], r[2], r[8]
        print(f"{tg:14s} nks={len(r['ks'])} t={r['t'][0]:.1f}-{r['t'][-1]:.1f} |xd_json-xd_me|={r['max_dxd_json_me']:.1e} "
              f"LR_t4={r4['LR_t']:.5f} [{r4['LR_t_min']:.4f},{r4['LR_t_max']:.4f}] fr4={r4['frac']:.3f} fr2={r2['frac']:.3f} fr8={r8['frac']:.3f} "
              f"F/vT4={r4['F_vT']*100:.2f}% [{r4['F_vT_min']*100:.2f},{r4['F_vT_max']*100:.2f}] dep/T={r4['dep_T']:.4f} "
              f"Tadrift={r4['Ta_fim_sobre_prim']*100:+.2f}% LRfin4={r4['LR_final']:.5f} exc={r4['excesso']*100:+.3f}% "
              f"dSaprev={r4['deriva_Sa_prev']*100:+.3f}% harm={r4['harm_pred_sobre_Spf']*100:+.3f}% dTa={r4['deriva_Ta']*100:+.3f}% "
              f"F/vT_prim={r4['F_vT_prim']*100:.2f}% F/vT_fin={r4['F_vT_final']*100:.2f}% depcv={r4['dep_cv']*100:.2f}%")
        d = r["decomp"]
        print(f"     decomp dk4: phi {d['phi']*100:+.2f}% S_l {d['S_l']*100:+.2f}% omega {d['omega']*100:+.2f}% psi_l {d['psi_l']*100:+.1f}% "
              f"T {d['T']*100:+.2f}%  Sa_a {d['Sa_a_prim']:.2e}->{d['Sa_a_fim']:.2e} A_a {d['A_a_fim']:.1e}")
    # sensibilidades: x_dry proprio, v_local recuada e global, janela +-0.5, em 4000 celulas
    print("\nSensibilidades (dk = 4, 4000 celulas):")
    for c in ("S0", "S1", "S1g"):
        for s in ("a", "f"):
            tg = f"{s}_{c}_N4000"
            for lab, kw in (("xd_me", dict(xd_src="me")), ("v_back", dict(vmode="back")), ("v_fit", dict(vmode="fit")),
                            ("meia0.5", dict(meia=0.5)), ("meia0.1", dict(meia=0.1))):
                r = analisa(tg, dks=(4,), **kw)[4]
                print(f"  {tg:13s} {lab:8s} LR_t={r['LR_t']:.5f} frac={r['frac']:.3f}")
    # ordem observada e Richardson de LR_t(dk=4)
    print("\nOrdem observada e Richardson de LR_t - 1 (dk=4):")
    for s in ("a", "f"):
        for c in ("S0", "S1", "S1g"):
            e = [OUT[f"{s}_{c}_N{N}"][4]["LR_t"] for N in (500, 1000, 2000, 4000)]
            p = [np.log2((e[i] - e[i + 1]) / (e[i + 1] - e[i + 2])) if (e[i] - e[i + 1]) * (e[i + 1] - e[i + 2]) > 0 else float('nan') for i in range(2)]
            rich = e[3] - (e[2] - e[3]) / (2 ** p[1] - 1) if np.isfinite(p[1]) else float('nan')
            rich1 = 2 * e[3] - e[2]
            print(f"  {s}_{c}: LR {['%.5f' % v for v in e]} p(500-1000-2000)={p[0]:.2f} p(1000-2000-4000)={p[1]:.2f} Rich(p obs)={rich:.5f} Rich(p=1)={rich1:.5f}")
    json.dump({k: {kk: (vv if not isinstance(kk, int) else vv) for kk, vv in v.items()} for k, v in OUT.items()},
              open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "recalc_r4.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
