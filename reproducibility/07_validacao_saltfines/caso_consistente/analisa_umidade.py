# -*- coding: utf-8 -*-
"""Numeros e figura das rodadas de umidade (roda_umidade.py) contra o caso base seco (CP-vazao).

Em cada amostra, a partir dos perfis do .npz:

    x_D          extensao da zona seca: maior x com S_l < 2 sl_film (convencao de cases.run e roda_tc.py)
    sal_ret      sal cristalizado retido, integral de Sa dx
    sal_susp     cristais em suspensao, integral de phi A dx
    finos_ret    finos retidos, integral de Sf dx
    finos_ader   finos ainda aderidos, integral de N dx (a queda mede o destacamento)
    s_sem_sal    skin de formacao recalculado com Sa = 0 no mesmo estado (contrafactual: quanto do skin
                 se deve ao sal retido; o dano e multiplicativo, entao a diferenca nao e uma parcela aditiva)
    S_l0, krg0, kappa0   salmoura, permeabilidade relativa ao gas e k/k0 na celula da entrada

e, das amostras do .json, skin_k, skin_ap, RD_ap e o balanco de agua com a entrada descontada.
O skin recalculado dos perfis (com Sa) reproduz o skin_k do Model; a funcao `confere` mede a diferenca.

Uso:
    PY=python3
    $PY analisa_umidade.py               # resumo em resultados/UM-resumo.json e figura em resultados/
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
TESE = Path(str(RP.THESIS))

RODADAS = ("CP-vazao", "UM-h0.25", "UM-h0.50", "UM-h0.75", "UM-h0.90", "UM-h1.00", "UM-l2cw", "UM-l1pc")
PVI_TABELA = (0.25, 1.0, 3.0, 5.0, 10.0)


def carrega(rid):
    j = json.load(open(RES / f"{rid}.json", encoding="utf-8"))
    A = {k: np.array([a[k] for a in j["amostras"]]) for k in j["amostras"][0]}
    P = dict(np.load(RES / f"{rid}.npz"))
    return j, A, P


def pesos_radiais(p, x):
    """Integral exata de dr/r sobre cada celula, com o dominio 1D lido sobre o anel r_w..r_skin."""
    incl = (p["r_skin"] - p["r_w"]) / p["domain_length"]
    dx = p["domain_length"] / p["mesh_cells"]
    return np.log((p["r_w"] + incl * (x + dx / 2)) / (p["r_w"] + incl * (x - dx / 2)))


def kappa(p, Sa, Sf, D):
    """k/k0 de observables.permeability_ratio (Kozeny-Carman ligado, chi_d qualquer)."""
    phi0 = p["porosidade"]
    phi = np.maximum(phi0 + D - Sa - Sf, p["phi_min_ratio"] * phi0)
    kc = (phi / phi0) ** p["n_kc"] * ((1 - phi0) / (1 - phi)) ** 2
    R = 1 + p["beta_a"] * Sa + p["beta_f"] * Sf
    return kc / R ** (1 - p["gas_damage_split"])


def metricas(rid):
    j, A, P = carrega(rid)
    p = j["params"]
    assert p["use_kozeny_carman"], "kappa() supoe Kozeny-Carman ligado"
    x, dx = P["x"], p["domain_length"] / p["mesh_cells"]
    w = pesos_radiais(p, x)
    Sa, Sf, D, S_l = P["p_Sa"], P["p_Sf"], P["p_D"], P["p_S_l"]
    seco = S_l < 2 * p["sl_film"]
    x_D = np.where(seco.any(axis=1), np.where(seco, x, 0.0).max(axis=1), 0.0)
    kap = kappa(p, Sa, Sf, D)
    kap0 = kappa(p, np.zeros_like(Sa), Sf, D)
    h = (1 - p["c_inlet"]) / p["c_w"]
    entrada_agua = (1 - p["c_inlet"]) * p["u_darcy"] * A["t"][1:]
    M = {
        "pvi": A["pvi"][1:], "t": A["t"][1:],
        "skin_k": A["skin_k"][1:], "skin_ap": A["skin_ap"][1:], "RD_ap": A["RD_ap"][1:],
        "k_glob": A["k_glob"][1:],
        "x_D": x_D,
        "sal_ret": Sa.sum(axis=1) * dx,
        "sal_susp": (P["p_phi"] * P["p_A"]).sum(axis=1) * dx,
        "finos_ret": Sf.sum(axis=1) * dx,
        "finos_ader": P["p_N"].sum(axis=1) * dx,
        "s_perfil": ((1 / kap - 1) * w).sum(axis=1),
        "s_sem_sal": ((1 / kap0 - 1) * w).sum(axis=1),
        "S_l0": S_l[:, 0], "krg0": P["p_krg"][:, 0], "kappa0": P["p_kappa"][:, 0],
        "kappa_rec_err": np.abs(kap / P["p_kappa"] - 1).max(axis=1),
        "salt_err": A["salt_err"][1:], "fines_err": A["fines_err"][1:],
        "water_err": A["water_err"][1:] - entrada_agua / j.get("inv0_water", np.inf),
    }
    return {"id": rid, "h": h, "c_inlet": p["c_inlet"], "tempo_s": j["tempo_s"], "passos": j["passos"],
            "cortes": j["cortes"], "x": x, "perfil_fim": {k: P[k][-1] for k in P if k.startswith("p_")},
            "M": M}


def na(M, pvi):
    k = int(np.argmin(np.abs(M["pvi"] - pvi)))
    assert abs(M["pvi"][k] - pvi) < 1e-6, (pvi, M["pvi"][k])
    return k


def confere(R):
    """O que tem de valer antes de usar os numeros."""
    for rid, r in R.items():
        M = r["M"]
        assert M["kappa_rec_err"].max() < 1e-10, (rid, M["kappa_rec_err"].max())
        dif = np.abs(M["s_perfil"] / np.maximum(M["skin_k"], 1e-30) - 1)[M["skin_k"] > 1]
        assert dif.max() < 2e-3, (rid, "skin recalculado", dif.max())
        assert np.abs(M["salt_err"]).max() < 1e-10 and np.abs(M["fines_err"]).max() < 1e-10, rid
        assert abs(M["pvi"][-1] - 10.0) < 1e-6, rid


def resumo(R):
    S = {}
    for rid, r in R.items():
        M = r["M"]
        linhas = {}
        for pv in PVI_TABELA:
            k = na(M, pv)
            linhas[f"{pv:g}"] = {c: float(M[c][k]) for c in (
                "x_D", "sal_ret", "sal_susp", "finos_ret", "finos_ader", "skin_k", "s_sem_sal",
                "skin_ap", "RD_ap", "k_glob", "S_l0", "krg0", "kappa0")}
        tarde = M["pvi"] > 0.5
        S[rid] = {
            "h": r["h"], "c_inlet": r["c_inlet"], "agua_vol_pct": 100 * (1 - r["c_inlet"]),
            "tempo_s": r["tempo_s"], "passos": r["passos"], "cortes": r["cortes"],
            "RD_ap_max": float(M["RD_ap"].max()), "pvi_RD_ap_max": float(M["pvi"][np.argmax(M["RD_ap"])]),
            "RD_ap_min_tarde": float(M["RD_ap"][tarde].min()),
            "pvi_RD_ap_min_tarde": float(M["pvi"][tarde][np.argmin(M["RD_ap"][tarde])]),
            "pvi_primeira_secagem": (float(M["pvi"][np.argmax(M["x_D"] > 0)]) if (M["x_D"] > 0).any()
                                     else None),
            "v_D_5a10": float((M["x_D"][na(M, 10.0)] - M["x_D"][na(M, 5.0)]) / 5.0),
            "erro_agua_max": float(np.abs(M["water_err"]).max()),
            "pvi": linhas,
        }
    return S


def imprime(S):
    print(f"{'rodada':10s} {'h':>5s} {'agua%':>6s} | {'x_D':>6s} {'sal_ret':>8s} {'s':>7s} {'s(Sa=0)':>8s} "
          f"{'s_ap':>6s} {'RD_ap':>6s} {'S_l0':>6s} {'krg0':>6s} {'k0/k0':>7s} | {'v_D':>6s} {'min':>5s}")
    for rid, s in S.items():
        d = s["pvi"]["10"]
        print(f"{rid:10s} {s['h']:5.2f} {s['agua_vol_pct']:6.3f} | {d['x_D']:6.2f} {d['sal_ret']:8.5f} "
              f"{d['skin_k']:7.2f} {d['s_sem_sal']:8.2f} {d['skin_ap']:6.3f} {d['RD_ap']:6.3f} "
              f"{d['S_l0']:6.3f} {d['krg0']:6.3f} {d['kappa0']:7.4f} | {s['v_D_5a10']:6.3f} "
              f"{s['tempo_s'] / 60:5.1f}")


def figura(R):
    """Quatro paineis contra o PVI, no estilo das figuras do Cap. 3 (thesis/visuals/plots/base_case.py).

    A umidade e uma grandeza ordenada: rampa azul de um so matiz, do claro (pouca agua) ao escuro
    (saturado), com o caso seco em tinta; as duas rodadas com agua liquida vao tracejadas.
    """
    spec = importlib.util.spec_from_file_location("base_case", TESE / "visuals" / "plots" / "base_case.py")
    bc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bc)
    plt = bc.estilo()
    rampa = {"UM-h0.25": "#86b6ef", "UM-h0.50": "#5598e7", "UM-h0.75": "#2a78d6",
             "UM-h0.90": "#1c5cab", "UM-h1.00": "#104281"}
    estilos = {"CP-vazao": dict(color=bc.INK, lw=1.3),
               **{k: dict(color=c, lw=1.1) for k, c in rampa.items()},
               "UM-l2cw": dict(color="#6250d6", lw=1.1, ls=(0, (5, 1.6))),
               "UM-l1pc": dict(color="#6250d6", lw=1.1, ls=(0, (1.2, 1.4)))}
    nomes = {"CP-vazao": r"dry CO$_2$, $h = 0$", "UM-h0.25": r"$h = 0.25$", "UM-h0.50": r"$h = 0.5$",
             "UM-h0.75": r"$h = 0.75$", "UM-h0.90": r"$h = 0.9$", "UM-h1.00": r"$h = 1$ (saturated)",
             "UM-l2cw": "saturated + liquid, 0.31 vol% water", "UM-l1pc": "1 vol% water"}
    fig, axs = plt.subplots(2, 2, figsize=(bc.LARGURA, 4.6),
                            gridspec_kw={"wspace": 0.28, "hspace": 0.42, "left": 0.08, "right": 0.985,
                                         "top": 0.93, "bottom": 0.2})
    (a, b), (c, d) = axs
    for rid, r in R.items():
        M = r["M"]
        kw = estilos[rid]
        a.plot(M["pvi"], M["x_D"], label=nomes[rid], **kw)
        b.plot(M["pvi"], 1e3 * (M["sal_ret"] + M["sal_susp"]), **kw)
        c.plot(M["pvi"], M["skin_k"], **kw)
        d.plot(M["pvi"], M["skin_ap"], **kw)
    a.set_ylabel(r"dry-zone extent $x_D$")
    b.set_ylabel(r"halite, $\int(\sigma_s + \phi A)\,dx \times 10^{3}$")
    c.set_ylabel(r"formation-damage skin $s$")
    d.set_ylabel(r"apparent skin $s_{\mathrm{ap}}$")
    for ax, titulo in zip((a, b, c, d), ("(a) Dry zone", "(b) Precipitated salt", "(c) Formation damage",
                                         "(d) Pressure at the well")):
        ax.set_title(titulo, loc="left", fontweight="bold")
        ax.set_xlim(0, 10)
        # o s_ap do gas saturado fica negativo no fim: o poco injeta com menos sobrepressao que no inicio
        ax.set_ylim(bottom=-0.4 if ax is d else 0)
        ax.set_xlabel("pore volumes injected (PVI)")
        ax.grid(color=bc.GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.legend(*a.get_legend_handles_labels(), loc="lower center", ncol=4, handlelength=2.4,
               bbox_to_anchor=(0.5, 0.0), columnspacing=1.4)
    saida = RES / "umidade-tc.png"
    fig.savefig(saida, dpi=220)
    fig.savefig(RES / "umidade-tc.pdf")
    plt.close(fig)
    return saida


def main(ids):
    R = {rid: metricas(rid) for rid in ids if (RES / f"{rid}.json").exists()}
    confere(R)
    S = resumo(R)
    imprime(S)
    (RES / "UM-resumo.json").write_text(json.dumps(S, indent=1), encoding="utf-8")
    print("figura:", figura(R))
    return R, S


if __name__ == "__main__":
    main(sys.argv[1:] or RODADAS)
