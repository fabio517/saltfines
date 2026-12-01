# -*- coding: utf-8 -*-
"""V08 - pos-processamento do caso base v3 armazenado (item (b)) e recalculo offline do skin (item (c)).

Somente leitura de resultados_v3 (via vcomum.le_v3, vtk). Nao importa o Firedrake.
Reconstrucao: D = phi - phi0 + Sa + Sf (campos Porosidade, Sal_retido, Finos_retidos; sem recorte porque phi > phi_min).
Formulas de observables.py (Kozeny-Carman, R_dmg, skin_k de Hawkins) reescritas aqui em numpy e conferidas
contra k_sobre_k0 e skin_k de v3_historico.csv.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import csv
import json
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

PARAMS = json.load(open(os.path.join(vc.V3_DIR, "v3_params.json")))
PHI0 = PARAMS["porosidade"]
PHI_MIN = PARAMS["phi_min_ratio"] * PHI0
EPS = PARAMS["eps_diss"]
GAMMA = PARAMS["gamma_diss"]
ALPHA = PARAMS["alpha_diss"]
TAU = PARAMS["tau_salt"]
CS = PARAMS["c_s"]
U = PARAMS["u_darcy"]
L_DOM = PARAMS["domain_length"]
L_CRY = abs(U) * TAU / (PHI0 * (1.0 - CS))       # item 9 da secao 5 da matriz: 0,9009
SL_SECO = 1e-6


def carrega():
    snaps = [vc.le_v3(i) for i in range(19)]
    x = snaps[0]["x"]
    dx = snaps[0]["dx"]
    t = np.array([s["t"] for s in snaps])
    F = {k: np.array([s["campos"][k] for s in snaps]) for k in snaps[0]["campos"]}
    F["D"] = F["phi"] - PHI0 + F["Sa"] + F["Sf"]
    return {"x": x, "dx": dx, "t": t, "pvi": np.array([s["pvi"] for s in snaps]), "F": F}


def g_pore(phi):
    return np.clip((phi - PHI_MIN) / (PHI0 - PHI_MIN), 0.0, 1.0)


def analise(v):
    """Metricas do item (b)."""
    x, dx, t, F = v["x"], v["dx"], v["t"], v["F"]
    Sl, D, M, phi = F["S_l"], F["D"], F["M"], F["phi"]
    nt, nx = Sl.shape
    seco = Sl < SL_SECO
    # primeiro snapshot seco por celula (os secos permanecem secos: conferido abaixo)
    kd = np.where(seco.any(axis=0), seco.argmax(axis=0), -1)
    # frente seca: borda direita da maior celula seca; se nao ha, 0
    xf = np.array([x[seco[j]].max() + 0.5 * dx if seco[j].any() else 0.0 for j in range(nt)])
    ressecou = bool(np.any(seco[:-1] & ~seco[1:]))
    out = {"dx": dx, "l_cry": L_CRY, "x_frente_seca": xf.tolist(), "t": t.tolist(), "pvi": v["pvi"].tolist(),
           "celulas_secas_voltam_a_molhar": ressecou}
    # --- D_bruto por celula (r3, corrige a r2).
    # Definicao da matriz: D_bruto = max D(t) ate o primeiro passo com S_l < 1e-6, inclusive. Aqui so ha 19 snapshots
    # (espacados de 0,6), entao o pico verdadeiro pode cair entre dois snapshots. Tres estimativas:
    #   D_bruto_molhado: max D nos snapshots estritamente molhados (limite superior frouxo de R_liq; ignora o ultimo molhado->seco)
    #   D_bruto_snap   : max D nos snapshots ate o primeiro seco, inclusive (leitura literal da matriz sobre os snapshots)
    #   D_bruto_rec    : D(t_kd) retroextrapolado ate t_seca pela lei do proprio modelo (invariante phi M - gamma D da celula seca)
    #   D_bruto        : max(D_bruto_rec, D_bruto_snap)  -> a estimativa usada em R_liq
    Dg_mol = np.full(nx, np.nan)
    Dg = np.full(nx, np.nan)
    for i in range(nx):
        if kd[i] > 0:
            Dg_mol[i] = D[:kd[i], i].max()
            Dg[i] = D[:kd[i] + 1, i].max()
    out["D_bruto_molhado"] = Dg_mol.tolist()
    out["D_bruto_snap"] = Dg.tolist()
    # t_seca(x): instante em que a frente seca passa pela borda direita da celula, por interpolacao linear da
    # POSICAO da frente xf(t) entre o ultimo snapshot molhado e o primeiro seco. (Na r2 interpolava-se S_l, o que da
    # fr ~ 1 e t_seca ~ t_kd, e a "reconstrucao" nao corrigia nada; t_seca_Sl guarda esse valor so para comparacao.)
    t_seca = np.full(nx, np.nan)
    t_seca_Sl = np.full(nx, np.nan)
    for i in range(nx):
        if kd[i] > 0:
            j = kd[i]
            borda = x[i] + 0.5 * dx
            a_, b_ = xf[j - 1], xf[j]
            fr = float(np.clip((borda - a_) / (b_ - a_), 0.0, 1.0)) if b_ > a_ else 1.0
            t_seca[i] = t[j - 1] + fr * (t[j] - t[j - 1])
            s0, s1 = Sl[j - 1, i], Sl[j, i]
            fr_s = (s0 - SL_SECO) / (s0 - s1) if s0 > s1 else 1.0
            t_seca_Sl[i] = t[j - 1] + fr_s * (t[j] - t[j - 1])
    Dg_rec = np.full(nx, np.nan)
    for i in range(nx):
        if kd[i] > 0:
            j = kd[i]
            gi = g_pore(phi[j, i])
            # invariante da celula seca: phi M - gamma D constante; phi M decai como exp(-g t/eps)
            Dg_rec[i] = D[j, i] + (phi[j, i] * M[j, i] / GAMMA) * (np.exp(gi * (t[j] - t_seca[i]) / EPS) - 1.0)
    Dg_fim = np.fmax(Dg_rec, Dg)
    out["D_bruto_rec"] = Dg_rec.tolist()
    out["D_bruto"] = Dg_fim.tolist()
    out["t_seca"] = t_seca.tolist()
    out["t_seca_Sl_r2"] = t_seca_Sl.tolist()
    # --- R_liq uma l_cry atras da frente, por snapshot
    linhas = []
    for j in range(nt):
        if xf[j] <= L_CRY + dx:
            continue
        xs = xf[j] - L_CRY
        i = int(np.argmin(np.abs(x - xs)))
        if kd[i] < 0 or kd[i] >= j:
            continue
        r = {"snapshot": j, "t": t[j], "pvi": float(v["pvi"][j]), "x_frente": xf[j], "x_alvo": x[i],
             "D": D[j, i], "D_bruto": Dg_fim[i], "D_bruto_snap": Dg[i], "D_bruto_rec": Dg_rec[i], "D_bruto_molhado": Dg_mol[i],
             "dt_desde_seca": t[j] - t_seca[i],
             # R_liq = D / D_bruto (D_bruto = max(rec, snap)); R_snap, R_rec, R_molhado: as outras estimativas de D_bruto
             "R_liq": D[j, i] / Dg_fim[i] if Dg_fim[i] > 0 else np.nan,
             "R_snap": D[j, i] / Dg[i] if Dg[i] > 0 else np.nan,
             "R_rec": D[j, i] / Dg_rec[i] if Dg_rec[i] > 0 else np.nan,
             "R_molhado": D[j, i] / Dg_mol[i] if Dg_mol[i] > 0 else np.nan,
             # parcela de D que nao e recuperavel por reprecipitacao: D - phi M/gamma (M saiu da celula antes da secagem)
             "D_irrecuperavel": D[j, i] - phi[j, i] * M[j, i] / GAMMA,
             "R_irrecuperavel": (D[j, i] - phi[j, i] * M[j, i] / GAMMA) / Dg_fim[i] if Dg_fim[i] > 0 else np.nan,
             "M": M[j, i], "S_l": Sl[j, i]}
        linhas.append(r)
    out["R_uma_lcry_atras"] = linhas
    # --- R_liq no fim (ultimo snapshot), perfil em x das celulas secas ha >= 2 snapshots
    j = nt - 1
    sel = [i for i in range(nx) if 0 <= kd[i] <= j - 2]
    out["R_fim_perfil"] = {"x": x[sel].tolist(), "D": D[j, sel].tolist(), "R_snap": np.where(Dg[sel] > 0, D[j, sel] / np.where(Dg[sel] > 0, Dg[sel], 1.0), np.nan).tolist(),
                           "R_rec": (D[j, sel] / Dg_rec[sel]).tolist(), "R_liq": (D[j, sel] / Dg_fim[sel]).tolist(),
                           "R_molhado": (D[j, sel] / Dg_mol[sel]).tolist(), "dt_desde_seca": (t[j] - t_seca[sel]).tolist(),
                           "M": M[j, sel].tolist(), "phi": phi[j, sel].tolist()}
    # --- lei de decaimento (em phi M) e invariante phi M - gamma D entre snapshots consecutivos, ambos secos.
    # Em D a lei e exp(-g t/eps) so se a celula for fechada (phi M = gamma D); numa celula de 1D, M pode ter saido
    # com a salmoura movel antes da secagem e D tende a D - phi M/gamma > 0. Por isso a lei e testada em phi M.
    erros_M, erros_D, drift, pred_l, med_l, xs_lei, rel_drift = [], [], [], [], [], [], []
    for jj in range(1, nt - 1):
        for i in range(nx):
            if 0 <= kd[i] <= jj and seco[jj, i] and seco[jj + 1, i] and D[jj, i] > 1e-6 and M[jj, i] > 0:
                gm = 0.5 * (g_pore(phi[jj, i]) + g_pore(phi[jj + 1, i]))
                pred = np.exp(-gm * (t[jj + 1] - t[jj]) / EPS)
                medM = phi[jj + 1, i] * M[jj + 1, i] / (phi[jj, i] * M[jj, i])
                erros_M.append(medM - pred)
                erros_D.append(D[jj + 1, i] / D[jj, i] - pred)
                inv0 = phi[jj, i] * M[jj, i] - GAMMA * D[jj, i]
                inv1 = phi[jj + 1, i] * M[jj + 1, i] - GAMMA * D[jj + 1, i]
                drift.append(inv1 - inv0)
                rel_drift.append((inv1 - inv0) / (GAMMA * D[jj, i]))
                pred_l.append(pred)
                med_l.append(medM)
                xs_lei.append(x[i])
    erros_M, erros_D, drift = np.array(erros_M), np.array(erros_D), np.array(drift)
    out["lei_decaimento"] = {
        "n": int(erros_M.size),
        "erro_max_abs_phiM": float(np.max(np.abs(erros_M))), "erro_rms_phiM": float(np.sqrt(np.mean(erros_M ** 2))),
        "x_do_erro_max_phiM": float(xs_lei[int(np.argmax(np.abs(erros_M)))]),
        "razao_medida_media_phiM": float(np.mean(med_l)), "razao_prevista_media": float(np.mean(pred_l)),
        "erro_max_abs_D": float(np.max(np.abs(erros_D))), "erro_medio_D": float(np.mean(erros_D)),
        "deriva_max_abs_invariante": float(np.max(np.abs(drift))),
        "deriva_max_relativa_a_gammaD": float(np.max(np.abs(rel_drift)))}
    # --- x = 0,5 e celulas secas (D, M, S_l) ao longo do tempo
    i05 = np.argsort(np.abs(x - 0.5))[:2]
    i05 = np.sort(i05)
    w = (x[i05[1]] - 0.5) / (x[i05[1]] - x[i05[0]])
    def interp05(a):
        return (w * a[:, i05[0]] + (1 - w) * a[:, i05[1]])
    out["x05"] = {"celulas": x[i05].tolist(), "t": t.tolist(), "D": interp05(D).tolist(), "M": interp05(M).tolist(),
                  "S_l": interp05(Sl).tolist(), "phi": interp05(phi).tolist()}
    # --- M_seco / c_e nas celulas secas (c_e do v3 = 0,015)
    ce = PARAMS["c_e"]
    m_seco = [float(np.max(M[j][seco[j]]) / ce) if seco[j].any() else None for j in range(nt)]
    out["M_seco_sobre_ce_max_por_snapshot"] = m_seco
    out["M_seco_sobre_ce_fim_med"] = float(np.median(M[-1][seco[-1]]) / ce)
    # --- relacoes de M4 por snapshot: integral(phi M) = gamma integral(D); finos
    rel = []
    for j in range(nt):
        iphiM = float(np.sum(phi[j] * M[j]) * dx)
        iD = float(np.sum(D[j]) * dx)
        iDpos = float(np.sum(np.maximum(D[j], 0)) * dx)
        fin = float(np.sum(phi[j] * F["P"][j] + F["Sf"][j] + F["N"][j]) * dx)
        rel.append({"pvi": float(v["pvi"][j]), "int_phi_M": iphiM, "gamma_int_D": GAMMA * iD,
                    "razao": iphiM / (GAMMA * iD) if iD > 0 else None, "int_D": iD, "finos_total": fin,
                    "finos_menos_4": fin - PARAMS["sigma_ai"] * L_DOM, "alpha_int_D": ALPHA * iD})
    out["relacoes_M4"] = rel
    return out


# ---------------------------------------------------------------------------
# skin offline (item (c))
# ---------------------------------------------------------------------------
def kappa_de(phi, Sa, Sf):
    Rd = 1.0 + PARAMS["beta_a"] * Sa + PARAMS["beta_f"] * Sf
    kc = (phi / PHI0) ** PARAMS["n_kc"] * ((1.0 - PHI0) / (1.0 - phi)) ** 2
    return kc / Rd ** (1.0 - PARAMS["gas_damage_split"])


def skin_de(x, dx, kappa, L=L_DOM):
    s = (PARAMS["r_skin"] - PARAMS["r_w"]) / L
    # integral exata de w_r sobre cada celula DG0 (kappa constante na celula): ln((rw + s x1)/(rw + s x0))
    x0, x1 = x - 0.5 * dx, x + 0.5 * dx
    peso = np.log((PARAMS["r_w"] + s * x1) / (PARAMS["r_w"] + s * x0))
    return float(np.sum((1.0 / kappa - 1.0) * peso)), peso


def skin_vies(v, idx=18):
    """Skin do perfil armazenado e com D := 0 nas celulas com S_l < 1e-6, no instante idx (padrao PVI 0,35)."""
    x, dx, F = v["x"], v["dx"], v["F"]
    phi, Sa, Sf, D, Sl = F["phi"][idx], F["Sa"][idx], F["Sf"][idx], F["D"][idx], F["S_l"][idx]
    seco = Sl < SL_SECO
    phi_novo = np.where(seco, np.maximum(phi - D, PHI_MIN), phi)          # D := 0  =>  phi = phi0 - Sa - Sf
    kap_arm = kappa_de(phi, Sa, Sf)
    kap_novo = kappa_de(phi_novo, Sa, Sf)
    sk_arm, peso = skin_de(x, dx, kap_arm)
    sk_novo, _ = skin_de(x, dx, kap_novo)
    # conferencia contra os valores armazenados
    hist = list(csv.DictReader(open(os.path.join(vc.V3_DIR, "v3_historico.csv"))))
    h = min(hist, key=lambda r: abs(float(r["t"]) - v["t"][idx]))
    k_arm_vtu = F["kappa"][idx]
    kglob = lambda kap: float(len(kap) * 1.0 / np.sum(1.0 / kap))
    # contribuicao da zona seca
    contrib_seco = float(np.sum(((1.0 / kap_arm - 1.0) * peso)[seco]))
    contrib_seco_novo = float(np.sum(((1.0 / kap_novo - 1.0) * peso)[seco]))
    return {"idx": idx, "t": float(v["t"][idx]), "pvi": float(v["pvi"][idx]),
            "skin_k_armazenado_recalculado": sk_arm, "skin_k_historico": float(h["skin_k"]), "skin_k_D0_secas": sk_novo,
            "vies_skin_k": sk_arm - sk_novo, "vies_relativo": (sk_arm - sk_novo) / sk_arm,
            "k_glob_armazenado_recalculado": kglob(kap_arm), "k_glob_historico": float(h["k_glob"]),
            "k_glob_D0_secas": kglob(kap_novo),
            "erro_max_kappa_recalculado_vs_vtu": float(np.max(np.abs(kap_arm / k_arm_vtu - 1.0))),
            "n_celulas_secas": int(seco.sum()), "x_seco": float(x[seco].max() + 0.5 * dx),
            "D_medio_secas": float(D[seco].mean()), "D_max_secas": float(D[seco].max()),
            "phi_secas_medio": float(phi[seco].mean()), "phi_secas_D0_medio": float(phi_novo[seco].mean()),
            "kappa_secas_medio": float(kap_arm[seco].mean()), "kappa_secas_D0_medio": float(kap_novo[seco].mean()),
            "contribuicao_zona_seca_skin": contrib_seco, "contribuicao_zona_seca_skin_D0": contrib_seco_novo,
            "peso_radial_zona_seca": float(peso[seco].sum()), "peso_radial_total": float(peso.sum()),
            "skin_x_menor_8": float(np.sum(((1.0 / kap_arm - 1.0) * peso)[x < 8.0])),
            "skin_x_menor_8_D0_secas": float(np.sum(((1.0 / kap_novo - 1.0) * peso)[x < 8.0])),
            "L_peso": L_DOM}


if __name__ == "__main__":
    v = carrega()
    a = analise(v)
    sk = skin_vies(v)
    print(json.dumps({k: a[k] for k in ("lei_decaimento", "M_seco_sobre_ce_fim_med")}, indent=1))
    for r in a["R_uma_lcry_atras"]:
        print({k: (round(x, 5) if isinstance(x, float) else x) for k, x in r.items()})
    print(json.dumps(sk, indent=1))
    print(a["x05"]["D"], a["x05"]["M"], a["x05"]["S_l"])
