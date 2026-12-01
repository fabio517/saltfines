# -*- coding: utf-8 -*-
"""V11 - figuras (fundo branco, rotulos em ingles, 200 dpi). Chamado por compara.py; tambem roda sozinho:
    python3 figuras_v11.py
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.join(RAIZ, "V11_captura_amplificada"))
from comum import vcomum as vc  # noqa: E402
import v11_comum as V  # noqa: E402
import compara as C  # noqa: E402


def make():
    pal = vc.estilo()
    import matplotlib.pyplot as plt
    FIG = C.FIG
    col = {0.0: pal[7], 5.0: pal[0], 20.0: pal[1]}
    lab = {0.0: "b = 0", 5.0: "b = 5", 20.0: "b = 20"}

    # ------------------------------------------------------------------ fig 1: perfis de Sa e k
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for nome, c, l in (("v3", pal[0], "stored v3 case (S0), PVI 0.35"), ("S1", pal[2], "V10(b), set S1, PVI 0.35")):
        x, s = V.le_perfil_csv(nome)
        ax[0].plot(x, s, "o-", ms=3, color=c, label=l)
    ax[0].axvline(5.5, color="grey", ls=":")
    ax[0].set_xlabel("x"); ax[0].set_ylabel("Retained salt Sa (per total volume)"); ax[0].legend(); ax[0].set_title("(a) frozen salt profiles, x < 8")
    xx = np.linspace(0, 8, 4001)
    for b in C.BS:
        ax[1].plot(xx, V.k_cell(V.sa_em("v3", xx), 0.5, b), color=col[b], label=lab[b])
        ax[2].plot(xx, V.k_cell(V.sa_em("v3", xx), 2.5, b), color=col[b], label=lab[b])
    ax[1].set_title("(b) capture coefficient k = g lambda lam_amp, lambda = 0.5")
    ax[2].set_title("(c) same, lambda = 2.5")
    for a in ax[1:]:
        a.set_xlabel("x"); a.set_ylabel("k (1/length)"); a.legend(); a.axvline(5.5, color="grey", ls=":")
    ax[2].axvline(1.5, color="grey", ls="--")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig1_perfis_Sa_e_k.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 2: perfis de G
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    N = 640
    xc, dx = V.centros(N)
    for j, (lam, xmax) in enumerate(((0.5, 8.0), (2.5, 3.0))):
        for b in C.BS:
            s = C.sf("v3", "brine", lam, b, N, 1e-5)
            if not s:
                continue
            ax[j].semilogy(xc, s["c"]["G"] / 1e-5, color=col[b], label=f"saltfines {lab[b]}")
            xs = np.linspace(0, xmax, 801)
            nc = np.array([V.Nc_continuo("v3", lam, b, x_fim=max(x, 1e-9), n=4001) if x > 0 else 0.0 for x in xs])
            ax[j].semilogy(xs, np.exp(-nc), "--", color=col[b], lw=1, label=f"exp(-Nc(x)) {lab[b]}" if b == 5.0 else None)
            p = C.ph("v3", "sal", lam, b, N, 1.0)
            if p:
                xp, cp = p["final"]["x"], p["final"]["c"]
                ax[j].semilogy(xp[1::24], cp[1::24], "s", ms=3.5, mfc="none", color=col[b], label="PHREEQC (faces)" if b == 5.0 else None)
        ax[j].set_xlim(0, xmax); ax[j].set_ylim(1e-8 if lam == 2.5 else 1e-3, 1.5)
        ax[j].set_xlabel("x"); ax[j].set_ylabel("G(x)/G0 (steady state, 3 transits)")
        ax[j].set_title(f"({'ab'[j]}) lambda = {lam:g}, N = {N}"); ax[j].legend(fontsize=7)
        ax[j].axvline(C.xE(lam), color="grey", ls=":")
    # vies do DG0 ao longo de x, lambda = 0.5, b = 5
    for Nn, c in zip(C.NS, (pal[5], pal[2], pal[0], pal[1])):
        s = C.sf("v3", "brine", 0.5, 5.0, Nn, 1e-5)
        if not s:
            continue
        xcn, dxn = V.centros(Nn)
        nc = np.array([V.Nc_continuo("v3", 0.5, 5.0, x_fim=x + dxn / 2, n=2001) for x in xcn[::max(1, Nn // 80)]])
        ax[2].plot(xcn[::max(1, Nn // 80)], s["c"]["G"][::max(1, Nn // 80)] / 1e-5 / np.exp(-nc) - 1, "-o", ms=2.5, color=c, label=f"N = {Nn}")
    ax[2].set_xlabel("x"); ax[2].set_ylabel("G_saltfines / exp(-Nc(x_face)) - 1"); ax[2].set_title("(c) DG0 bias along the column, lambda = 0.5, b = 5")
    ax[2].legend()
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig2_perfis_G.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 3: convergencia de E
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    T = {(r["perfil"], r["lambda"], r["b"], r["N"]): r for r in json.load(open(os.path.join(C.RES, "tabela_E.json")))["dados"]}
    for j, lam in enumerate(C.LAMS):
        for b in C.BS:
            dxs = [V.L / N for N in C.NS]
            esf = [abs(T[("v3", lam, b, N)]["E_sf_P1e-05"] / T[("v3", lam, b, N)]["E_exp_cont"] - 1) for N in C.NS]
            eph = [abs((T[("v3", lam, b, N)]["E_ph_sal"] or np.nan) / T[("v3", lam, b, N)]["E_exp_cont"] - 1) for N in C.NS]
            edg = [abs(T[("v3", lam, b, N)]["E_DG0_congelado"] / T[("v3", lam, b, N)]["E_exp_cont"] - 1) for N in C.NS]
            ax[j].loglog(dxs, esf, "o-", color=col[b], label=f"saltfines {lab[b]}")
            ax[j].loglog(dxs, edg, "x", color=col[b], ms=6, label="DG0 closed form (frozen k)" if b == 5.0 else None)
            ax[j].loglog(dxs, np.maximum(eph, 1e-12), "s--", color=col[b], mfc="none", ms=4, label="PHREEQC" if b == 5.0 else None)
        d0 = np.array([V.L / C.NS[0], V.L / C.NS[-1]])
        ax[j].loglog(d0, 0.1 * d0 / d0[0] * (3 if lam == 2.5 else 1) , "k:", lw=1, label="slope 1")
        ax[j].set_xlabel("dx"); ax[j].set_ylabel("|E / exp(-Nc) - 1|"); ax[j].set_title(f"({'ab'[j]}) lambda = {lam:g}, x_E = {C.xE(lam):g}"); ax[j].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig3_convergencia_E.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 4: razao de amplificacao
    A = json.load(open(os.path.join(C.RES, "tabela_amplificacao.json")))["dados"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for j, lam in enumerate(C.LAMS):
        bb = np.linspace(0, 20, 41)
        ax[j].plot(bb, [V.razao_amplificacao_prevista("v3", b, x_fim=C.xE(lam)) for b in bb], "k-", label="1 + b <g Sa>/(phi0 <g>)")
        for N, mk in zip(C.NS, ("v", "^", "s", "o")):
            pts = [a for a in A if a["perfil"] == "v3" and a["lambda"] == lam and a["P0"] == 1e-5 and a["N"] == N and a["saltfines"]]
            ax[j].plot([1.0] + [a["b"] for a in pts], [1.0] + [a["saltfines"] for a in pts], mk, ms=5, mfc="none", color=pal[0], label=f"saltfines N = {N}")
        pts = [a for a in A if a["perfil"] == "v3" and a["lambda"] == lam and a["P0"] == 1e-5 and a["N"] == 640 and a.get("PHREEQC_sal")]
        ax[j].plot([a["b"] for a in pts], [a["PHREEQC_sal"] for a in pts], "D", color=pal[1], ms=5, label="PHREEQC N = 640")
        ax[j].set_xlabel("b"); ax[j].set_ylabel("ln E(b) / ln E(0)"); ax[j].set_title(f"({'ab'[j]}) lambda = {lam:g}, x_E = {C.xE(lam):g}"); ax[j].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig4_razao_amplificacao.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 5: lacuna e vies DG0
    Lc = json.load(open(os.path.join(C.RES, "tabela_lacuna.json")))["dados"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for j, lam in enumerate(C.LAMS):
        for b in C.BS:
            sel = [x for x in Lc if x["lambda"] == lam and x["b"] == b]
            dxs = [V.L / x["N"] for x in sel]
            ax[j].loglog(dxs, [x["gap_sf_ph_full"] for x in sel], "o", color=col[b], label=f"saltfines/PHREEQC - 1, {lab[b]}")
            ax[j].loglog(dxs, [x["vies_DG0_previsto"] for x in sel], "-", color=col[b], lw=1, label="E_DG0/E_exp - 1" if b == 5.0 else None)
        d0 = np.array([V.L / C.NS[0], V.L / C.NS[-1]])
        ax[j].loglog(d0, [0.3 * (3 if lam == 2.5 else 1), 0.3 * (3 if lam == 2.5 else 1) * d0[1] / d0[0]], "k:", lw=1, label="slope 1")
        ax[j].set_xlabel("dx"); ax[j].set_ylabel("relative gap"); ax[j].set_title(f"({'ab'[j]}) lambda = {lam:g}"); ax[j].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig5_lacuna_vies_DG0.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 6: Sf
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for j, P0 in enumerate(C.P0S):
        for b in C.BS:
            s = C.sf("v3", "brine", 0.5, b, 640, P0)
            p = C.ph("v3", "full", 0.5, b, 640, P0)
            if not s:
                continue
            ax[j].semilogy(s["c"]["x"], s["c"]["Sf"], color=col[b], label=f"saltfines {lab[b]}")
            if p:
                ax[j].semilogy(p["final"]["x"][1::16], V.PHI0 * p["final"]["M"][1::16], "s", ms=3, mfc="none", color=col[b],
                               label="PHREEQC phi0 M" if b == 5.0 else None)
        ax[j].set_xlabel("x"); ax[j].set_ylabel("Retained fines Sf (per total volume)"); ax[j].set_ylim(1e-9, None)
        ax[j].set_title(f"({'ab'[j]}) P0 = {P0:g}, lambda = 0.5, N = 640, 3 transits"); ax[j].legend(fontsize=7)
        ax[j].axvline(5.5, color="grey", ls=":")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig6_Sf_perfis.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 7: P0 (realimentacao e identidade)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    z = {}
    for P0 in (1e-7, 1e-5, 1e-4, 1e-3):
        s = C.sf("v3", "brine", 0.5, 5.0, 160, P0)
        if s:
            G, k = s["c"]["G"], s["c"]["k"]
            lim = G[1:] / P0 >= C.FLOOR
            z[P0] = (float(np.abs(G[1:] / G[:-1] - 1 / (1 + k[1:] * 0.05))[lim].max()), float(G[C.iE(160, 5.5)] / P0))
    if z:
        ps = sorted(z)
        ax[0].loglog(ps, [z[p][0] for p in ps], "o-", color=pal[0], label="max |G_i/G_(i-1) - 1/(1 + k dx)|")
        ax[0].loglog(ps, [0.0657 * p for p in ps], "k:", label="0.0657 P0")
        ax[0].axhline(1e-8, color=pal[1], ls="--", label="criterion 1e-8")
        ax[0].set_xlabel("P0 (injected fines flux)"); ax[0].set_ylabel("literal steady-state identity"); ax[0].legend(fontsize=7)
        ax[0].set_title("(a) lambda = 0.5, b = 5, N = 160")
        e0 = z[1e-7][1] if 1e-7 in z else z[ps[0]][1]
        ax[1].semilogx(ps, [z[p][1] / e0 - 1 for p in ps], "o-", color=pal[0], label="saltfines")
        T2 = {(r["perfil"], r["lambda"], r["b"], r["N"]): r for r in json.load(open(os.path.join(C.RES, "tabela_E.json")))["dados"]}
        t160 = T2[("v3", 0.5, 5.0, 160)]
        ph_pts = [(1e-5, t160["E_ph_full_c1e-05"]), (1e-3, t160["E_ph_full_c0.001"])]
        if all(v for _, v in ph_pts) and t160["E_ph_sal"]:
            ax[1].semilogx([p for p, _ in ph_pts], [v / t160["E_ph_sal"] - 1 for _, v in ph_pts], "s", color=pal[1], mfc="none", label="PHREEQC full (rel. to frozen)")
        ax[1].set_xlabel("P0 = c0"); ax[1].set_ylabel("E / E(P0 = 1e-7) - 1  (PHREEQC: E / E_frozen - 1)"); ax[1].legend(fontsize=7)
        ax[1].set_title("(b) Sf feedback on E, lambda = 0.5, b = 5, N = 160")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig7_P0_identidade_e_realimentacao.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 8: tendencia F4
    f4 = json.load(open(os.path.join(C.RES, "f4_varredura_local.json")))["dados"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for (l, r), mk in (((2.0, 100.0), "o"), ((10.0, 100.0), "s")):
        rr = sorted([x for x in f4 if x["lambda_1_m"] == l and x["r_fc_g_mol"] == r], key=lambda x: x["beta"])
        e = np.array([x["fracao_saida_poco"] for x in rr])
        ax[0].semilogy([x["beta"] for x in rr], e, mk + "-", color=pal[1] if l == 2.0 else pal[3], label=f"F4 (PHREEQC), lambda = {l:g}")
        ax[1].plot([x["beta"] for x in rr], np.log(e) / np.log(e[0]), mk + "-", color=pal[1] if l == 2.0 else pal[3], label=f"F4, lambda = {l:g}")
    T3 = {(r["perfil"], r["lambda"], r["b"], r["N"]): r for r in json.load(open(os.path.join(C.RES, "tabela_E.json")))["dados"]}
    bb = np.linspace(0, 20, 41)
    ax[2].plot(bb, [V.razao_amplificacao_prevista("v3", b, x_fim=5.5) for b in bb], "k-", label="1 + b <g Sa>/(phi0 <g>), x_E = 5.5")
    for lam, c, mk in ((0.5, pal[0], "^"), (2.5, pal[2], "v")):
        e = np.array([T3[("v3", lam, b, 640)]["E_sf_P1e-05"] for b in C.BS])
        ax[2].plot(C.BS, np.log(e) / np.log(e[0]), mk, color=c, ms=7, label=f"saltfines N = 640, lambda = {lam:g}, x_E = {C.xE(lam):g}")
    ax[0].set_xlabel("F4 beta"); ax[0].set_ylabel("fraction of released fines escaping at the well"); ax[0].legend(fontsize=7)
    ax[0].set_title("(a) F4 trend (battery scenario, local re-run)")
    ax[1].set_xlabel("F4 beta"); ax[1].set_ylabel("ln E / ln E(0)"); ax[1].set_title("(b) F4 capture-number ratio"); ax[1].legend(fontsize=7)
    ax[2].set_xlabel("saltfines b_lambda"); ax[2].set_ylabel("ln E / ln E(0)"); ax[2].set_title("(c) saltfines capture-number ratio (b = 196 ~ F4 beta = 5)")
    ax[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig8_tendencia_F4.png")); plt.close(fig)

    # ------------------------------------------------------------------ fig 9: erros de codigo
    ident = json.load(open(os.path.join(C.RES, "tabela_identidade.json")))["dados"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for P0, mk in ((1e-5, "o"), (1e-3, "s")):
        for key, c, nm in (("ident_literal", pal[1], "literal identity"), ("ident_com_acumulacao", pal[0], "with d(phi P)/dt term"),
                           ("e_passo_P_t_ge_1T", pal[2], "full P equation per step"), ("e_passo_Sf_t_ge_1T", pal[3], "full Sf equation per step")):
            ys = [max(r[key] for r in ident if r["P0"] == P0 and r["N"] == N) for N in C.NS]
            ax[0 if P0 == 1e-5 else 1].semilogy(C.NS, ys, mk + "-", color=c, label=nm)
    for a, P0 in zip(ax, (1e-5, 1e-3)):
        a.axhline(1e-8, color="grey", ls="--"); a.set_xscale("log", base=2)
        a.set_xlabel("N"); a.set_ylabel("max over lambda, b"); a.set_title(f"P0 = {P0:g}"); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig9_erros_de_codigo.png")); plt.close(fig)
    # ------------------------------------------------------------------ fig 10: diferenca de realimentacao saltfines - PHREEQC
    fbl = json.load(open(os.path.join(C.RES, "tabela_realimentacao_ln.json")))["dados"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    cc = {(0.5, 0.0): pal[7], (0.5, 5.0): pal[0], (0.5, 20.0): pal[1], (2.5, 0.0): pal[2], (2.5, 5.0): pal[3], (2.5, 20.0): pal[4]}
    for (lam, b), c in cc.items():
        s = sorted([x for x in fbl if (x["lambda"], x["b"]) == (lam, b)], key=lambda x: x["N"])
        Ns = [x["N"] for x in s]
        ax[0].semilogx(Ns, [x["dlnE_sf"] for x in s], "o-", color=c, label=f"saltfines, lambda = {lam:g}, b = {b:g}")
        ax[0].semilogx(Ns, [x["dlnE_ph"] for x in s], "--", color=c)
        ax[1].loglog(Ns, [abs(x["dif_sf_menos_ph"]) for x in s], "o-", color=c, label=f"lambda = {lam:g}, b = {b:g}")
        ax[2].semilogx(Ns, [x["dlnE_sf"] / x["dlnE_ph"] for x in s], "o-", color=c)
        ax[2].semilogx(Ns, [x["w_DG0"] for x in s], ":", color=c)
    n_ = np.array([80, 640.0])
    ax[1].loglog(n_, 0.25 * (80.0 / n_), "k:", label="first order (80/N)")
    ax[0].set_xlabel("N"); ax[0].set_ylabel("ln[E(P0 = 1e-3)/E(P0 = 1e-5)]"); ax[0].set_title("(a) Sf feedback: saltfines (markers) and PHREEQC (dashed)")
    ax[0].legend(fontsize=6)
    ax[1].set_xlabel("N"); ax[1].set_ylabel("|saltfines - PHREEQC| (ln units)"); ax[1].set_title("(b) feedback difference vs mesh"); ax[1].legend(fontsize=6)
    ax[2].set_xlabel("N"); ax[2].set_ylabel("ratio saltfines / PHREEQC"); ax[2].set_title("(c) ratio (markers) and DG0 factor w ~ 1/(1 + k dx) (dotted)")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig10_diferenca_realimentacao.png")); plt.close(fig)
    print("figuras escritas em", FIG)


if __name__ == "__main__":
    make()
