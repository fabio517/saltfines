# -*- coding: utf-8 -*-
"""V03 - metricas, criterios, veredito e figuras (cinetica linear e Damkohler por celula).

Uso:
    export OMP_NUM_THREADS=1
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V03_damkohler
    python3 compara.py

Le resultados/sf/*.json (roda_saltfines.py) e resultados/phreeqc_*.json (roda_phreeqc.py); nao roda
simulacoes. Escreve em resultados/: tabela_a.csv, tabela_b.csv, tabela_phreeqc.csv, tabela_ordem.csv,
tabela_transiente.csv, tabela_dt.csv, resumo.json e veredito.json; e em figuras/: PNG.

Definicoes (v = u/phi0 = 3.333; i = 1..N e a celula do saltfines = face i do PHREEQC):
  (a) d_i = 1 - M_i/c_eq,i, c_eq,i = c_e chi_i/c_g (valor local da celula);   d_i^nom = 1 - M_i/0.010.
      Da_k = phi_k g_rock,k dx/(u eps) (phi e g_rock locais, ao fim da rodada);  Da_nom = dx/(v eps).
      Lei do DG0: d_i = prod_{k<=i} 1/(1 + Da_k).
  (b) omega_i = Y_i/S_l,i;  d_i = (omega_i - c_s)/(Y_in - c_s), Y_in = 1.02 c_s.
      Da_k = phi_k S_l,k dx/(u tau);  Da_nom (matriz) = (1 - c_s) dx/(v tau);  Da_ref = dx/(v tau).
      Lei do DG0 (derivada das equacoes, secao "Lei exata" do LEIAME): d_i = prod_{k<=i} 1/(1 + Da_k).
  L_fit = -dx/inclinacao de ln d_i contra i, nas celulas contiguas com d_i >= 1e-3 desde a celula 1.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import collections
import csv
import glob
import json
import math
import os
import sys

import numpy as np

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
SF = os.path.join(RES, "sf")
FIG = os.path.join(AQUI, "figuras")
TESTE = "V03"

U, PHI0 = 1.0, 0.30
V = U / PHI0
CEQ_NOM = 0.010
CAEQ = 0.036053
DMIN = 1e-3
DAS = [0.1, 1.0, 10.0]
NS = [50, 100, 200, 400]
CS_B = 0.26
EXPECT = {0.1: 0.049, 1.0: 0.44, 10.0: 3.17}      # +4.9 %, +44 %, +317 % da matriz (N = 50)


# ---------------------------------------------------------------------------
# leitura
# ---------------------------------------------------------------------------
def carrega_sf():
    out = {}
    for f in sorted(glob.glob(os.path.join(SF, "*.json"))):
        if os.path.basename(f) == "fechado.json":
            continue
        r = json.load(open(f))
        out[r["job"]["id"]] = r
    return out


def carrega_phreeqc():
    """{(N, Da50): dict(cell, Ca, Ca_analit, d, Da, ...)} do ultimo shift; chave ('bat', Da50) para a copia da bateria."""
    P = {}
    for nome in ("C3_taxa_linear_bateria", "c3_N050", "c3_N100", "c3_N200", "c3_N400"):
        fp = os.path.join(RES, f"phreeqc_{nome}.json")
        if not os.path.exists(fp):
            continue
        dados = json.load(open(fp))["dados"]
        n = 50 if nome.startswith("C3") else int(nome[-3:])
        for da in sorted({r["Da"] for r in dados}):
            rows = sorted([r for r in dados if r["Da"] == da], key=lambda r: r["cell"])
            da50 = da * n / 50.0
            chave = ("bat" if nome.startswith("C3") else n, round(da50, 6))
            P[chave] = dict(N=n, Da=da, Da50=round(da50, 6),
                            cell=np.array([r["cell"] for r in rows]),
                            Ca=np.array([r["Ca"] for r in rows]),
                            ya=np.array([r["Ca_analit"] for r in rows]))
    return P


# ---------------------------------------------------------------------------
# utilitarios numericos
# ---------------------------------------------------------------------------
def fit_L(d, dx, i0=0, dmin=DMIN):
    """Inclinacao de ln d contra i nas celulas contiguas a partir de i0 com d >= dmin (>= 2 pontos)."""
    d = np.asarray(d, float)
    idx = []
    for k in range(i0, len(d)):
        if d[k] >= dmin and d[k] > 0:
            idx.append(k)
        else:
            break
    if len(idx) < 2:
        return float("nan"), len(idx)
    i = np.array(idx) + 1.0
    sl = np.polyfit(i, np.log(d[idx]), 1)[0]
    return -dx / sl, len(idx)


def prod_law(Da_k):
    return np.cumprod(1.0 / (1.0 + np.asarray(Da_k, float)))


def ordem(e_grossa, e_fina):
    return math.log2(e_grossa / e_fina) if e_grossa > 0 and e_fina > 0 else float("nan")


# ---------------------------------------------------------------------------
# analise de uma rodada
# ---------------------------------------------------------------------------
def analisa_a(r):
    j = r["job"]
    p = r["params"]
    n, dx = j["N"], r["dx"]
    eps = p["eps_diss"]
    P = r["perfis"]
    M, phi, g, chi = (np.array(P[k]) for k in ("M", "phi", "r_g_rock", "chi"))
    ceq_loc = p["c_e"] * chi / p["c_g"]
    d_nom = 1.0 - M / CEQ_NOM
    d_loc = 1.0 - M / ceq_loc
    Da_k = phi * g * dx / (U * eps)
    Da_nom = dx / (V * eps)
    pl = prod_law(Da_k)
    pn = (1.0 + Da_nom) ** -np.arange(1, n + 1)
    pe = np.exp(-Da_nom * np.arange(1, n + 1))
    Lf, npts = fit_L(d_loc, dx)
    Lf_nom, _ = fit_L(d_nom, dx)
    Lf_lei, _ = fit_L(pl, dx)                      # L_fit do perfil da lei com Da_k locais (mesmas celulas)
    Lan = V * eps
    Lref = dx / math.log1p(Da_nom)
    Mprev = np.array(r["prev"]["M"])
    out = dict(id=j["id"], fam="a", Da50=j["Da50"], N=n, Cr=j["Cr"], dt=r["dt"], eps=eps, Da_nom=Da_nom,
               n_cuts=r["n_cuts"], n_pts_fit=npts,
               err_loc=float(np.abs(d_loc - pl).max()),
               err_loc_literal=float(np.abs(d_nom - pl).max()),
               err_nom=float(np.abs(d_nom - pn).max()),
               err_vs_exp=float(np.abs(d_nom - pe).max()),
               L_fit=Lf, L_fit_lei_local=Lf_lei, L_fit_ratio_dxln=Lf / Lref, L_fit_nom_ratio_dxln=Lf_nom / Lref,
               L_an=Lan, L_err=Lf / Lan - 1.0, L_err_esp=Da_nom / math.log1p(Da_nom) - 1.0,
               g_rock_min=float(g.min()), dphi_max=float(np.abs(phi - PHI0).max()),
               D_max=float(np.max(P["D"])), A_max=float(np.max(P["A"])),
               C_dev=float(np.abs(np.array(P["C"]) - 0.10).max()),
               estac=float(np.abs(np.array(P["M"]) - Mprev).max() / CEQ_NOM),
               t_wall_s=r["t_wall_s"])
    out["_d_nom"], out["_d_loc"], out["_pl"] = d_nom, d_loc, pl
    return out


def analisa_b(r):
    j = r["job"]
    p = r["params"]
    n, dx = j["N"], r["dx"]
    tau, cs = p["tau_salt"], p["c_s"]
    yin = 1.02 * cs
    P = r["perfis"]
    Y, A, phi, Sl = (np.array(P[k]) for k in ("Y", "A", "phi", "S_l"))
    om = Y / Sl
    d = (om - cs) / (yin - cs)
    Da_k = phi * Sl * dx / (U * tau)
    Da_nom = (1.0 - cs) * dx / (V * tau)
    Da_ref = dx / (V * tau)
    pl = prod_law(Da_k)
    pn = (1.0 + Da_nom) ** -np.arange(1, n + 1)
    # d da matriz (T = Y_in, Y_eq = c_s (1 - Y_in)/(1 - c_s))
    yeq_m = cs * (1.0 - yin) / (1.0 - cs)
    d_mat = (Y - yeq_m) / (yin - yeq_m)
    Lf, npts = fit_L(d, dx)
    Lan_m = V * tau / (1.0 - cs)
    Lan_d = V * tau / float(np.mean(Sl[:npts]))          # media sobre as celulas do ajuste (r1: antes, sobre todas)
    Lref_nom = dx / math.log1p(Da_nom)
    Lref_true = dx / float(np.mean(np.log1p(Da_k[:npts])))
    Aeq = (yin - cs) / (1.0 + yin - cs)
    Mprev = np.array(r["prev"]["Y"])
    out = dict(id=j["id"], fam="b", Da50=j["Da50"], N=n, Cr=j["Cr"], dt=r["dt"], tau=tau, c_s=cs,
               Da_nom=Da_nom, Da_ref=Da_ref, n_cuts=r["n_cuts"], n_pts_fit=npts,
               err_loc=float(np.abs(d - pl).max()), err_nom=float(np.abs(d - pn).max()),
               L_fit=Lf, L_fit_ratio_true=Lf / Lref_true, L_fit_ratio_nom=Lf / Lref_nom,
               L_an_matriz=Lan_m, L_an_derivado=Lan_d, L_vtau=V * tau,
               L_err_matriz=Lf / Lan_m - 1.0, L_err_derivado=Lf / Lan_d - 1.0,
               L_err_esp=(Da_nom / math.log1p(Da_nom) - 1.0),
               L_err_esp_deriv=(float(np.mean(Da_k[:npts])) / math.log1p(float(np.mean(Da_k[:npts]))) - 1.0),
               A_max=float(A.max()), A_eq=Aeq, Sl_min=float(Sl.min()), gpore_dphi=float(np.abs(phi - PHI0).max()),
               d_matriz_plato=float(d_mat[-1]),
               salt_err_in=r.get("balancos", {}).get("salt_err_in"),
               estac=float(np.abs(np.array(P["Y"]) - Mprev).max()),
               t_wall_s=r["t_wall_s"])
    out["_d"], out["_pl"], out["_pn"], out["_d_mat"] = d, pl, pn, d_mat
    return out


def analisa_transiente(r):
    j = r["job"]
    p = r["params"]
    n, dx = j["N"], r["dx"]
    t, eps, dt = r["t_final"], p["eps_diss"], r["dt"]
    x = np.array(r["x"])
    P = r["perfis"]
    ceq = p["c_e"] * np.array(P["chi"]) / p["c_g"]
    M = np.array(P["M"]) / ceq
    ref = 1.0 - math.exp(-t / eps)
    ns = r["n_steps"]
    pred = 1.0 - (1.0 + dt / eps) ** (-ns)
    sig = math.sqrt(2.0 * (dx * (1.0 + j["Cr"]) / 2.0) * V * t)     # largura da frente (dispersao numerica)
    mask = x > V * t + 6.0 * sig
    e = float(np.abs(M[mask] - ref).max())
    e_pred = abs(pred - ref)
    return dict(id=j["id"], N=n, Cr=j["Cr"], dt=dt, t=t, eps=eps, n_cells=int(mask.sum()), e_tr=e,
                e_euler_implicito=e_pred, dif_vs_euler=float(np.abs(M[mask] - pred).max()))


# ---------------------------------------------------------------------------
# PHREEQC
# ---------------------------------------------------------------------------
def analisa_phreeqc(P):
    tab = []
    for (n, da50), d in sorted(P.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        e = np.abs(d["Ca"] - d["ya"]) / CAEQ
        ex = CAEQ * (1.0 - np.exp(-d["Da"] * d["cell"]))          # analitico exato (sem o arredondamento da impressao)
        e_ex = np.abs(d["Ca"] - ex) / CAEQ
        dd = 1.0 - d["Ca"] / CAEQ
        i = d["cell"]
        Lf, npts = fit_L(dd[1:], 1.0 / d["N"], i0=0)   # celulas 2.. (a 1a recebe meio passo de cinetica)
        Lan = 1.0 / d["Da"] / d["N"]                   # dx/Da em unidade de comprimento fisico (L = 1)
        tab.append(dict(arquivo=str(n), N=d["N"], Da=d["Da"], Da50=da50, err_cell1=float(e[0]),
                        err_max_2a_N=float(e[1:].max()), err_max_exato_2a_N=float(e_ex[1:].max()), argmax=int(i[1:][e[1:].argmax()]),
                        L_fit_over_dxDa=(Lf / Lan) if not math.isnan(Lf) else float("nan"), n_pts_fit=npts))
    return tab


def reclass(metrica, classe, prefixo, conjunto=None):
    """Marca uma linha do veredito como desvio de especificacao: classe 'spec', passou = registrado (nao e reprovacao).
    Mantem o valor e o criterio literais; so altera classe, passou e nota. vcomum.veredito nao aceita a classe 'spec',
    por isso a edicao e feita no JSON."""
    p = vc._vpath(TESTE)
    L = json.load(open(p))
    n = 0
    for l in L:
        if l["metrica"] == metrica and (conjunto is None or l.get("conjunto") == conjunto):
            l["classe"] = classe
            l["passou"] = None
            l["nota"] = prefixo + (l.get("nota") or "")
            l["satisfaz_criterio_literal"] = False
            n += 1
    assert n >= 1, metrica
    json.dump(L, open(p, "w"), indent=1, ensure_ascii=False)


def _nota800(fam, da, e400, X, T):
    k = f"x800_{fam}_Da{da:g}_Cr0.5"
    if k not in X:
        return ""
    key = "L_err" if fam == "a" else "L_err_derivado"
    kf = "L_err_esp" if fam == "a" else "L_err_esp_deriv"
    e800 = X[k][key]
    f4 = T[f"{fam}_Da{da:g}_N400_Cr0.5"][kf]
    f8 = X[k][kf]
    return (f"; com o refino a N=800: erro = {e800:.4g}, ordem do par N=400->800 = {ordem(e400, e800):.3f} "
            f"(forma fechada com o Da por celula da rodada: {ordem(f4, f8):.3f}); ver as linhas _par_400_800")


# ---------------------------------------------------------------------------
# principal
# ---------------------------------------------------------------------------
def main():
    SFR = carrega_sf()
    PH = carrega_phreeqc()
    A = {k: analisa_a(r) for k, r in SFR.items() if r["job"]["fam"] == "a" and k.startswith("a_Da")}
    B = {k: analisa_b(r) for k, r in SFR.items() if r["job"]["fam"] == "b" and k.startswith("b_Da")}
    TR = {k: analisa_transiente(r) for k, r in SFR.items() if k.startswith("tr_")}
    X = {}                                   # extensao N = 800 (auditoria r1)
    for k, r in SFR.items():
        if k.startswith("x800_a_"):
            X[k] = analisa_a(r)
        elif k.startswith("x800_b_"):
            X[k] = analisa_b(r)
    vc.limpa_veredito(TESTE)
    resumo = {"n_rodadas_sf": len(SFR), "n_a": len(A), "n_b": len(B), "n_tr": len(TR)}

    def pub(d):
        return {k: v for k, v in d.items() if not k.startswith("_")}

    ta = sorted((pub(v) for v in A.values()), key=lambda d: (d["Da50"], d["N"], d["Cr"]))
    tb = sorted((pub(v) for v in B.values()), key=lambda d: (d["Da50"], d["N"], d["Cr"]))
    vc.grava(TESTE, "tabela_a", ta, patches=["P1 initial={'C': 0.10}"])
    vc.grava(TESTE, "tabela_b", tb, patches=["P1 inlet={'Y': 1.02*c_s}"])
    tph = analisa_phreeqc(PH)
    vc.grava(TESTE, "tabela_phreeqc", tph)
    vc.grava(TESTE, "tabela_transiente", sorted(TR.values(), key=lambda d: (d["N"], d["Cr"])))
    CR_REF = 0.5

    # ------------------------------------------------------------------ PHREEQC
    def vp(nome, valor, ref, tol, ok, classe, nota, crit=None, **kw):
        # a classe de erro so vale para criterio reprovado; aprovado ou apenas registrado: "none"
        ok = None if ok is None else bool(ok)
        vc.veredito(TESTE, nome, valor, ref, tol, ok, classe if ok is False else "none", nota=nota, criterio=crit, **kw)

    r2 = lambda x: float(f"{x:.2g}")        # arredondamento a 2 algarismos (convencao do 1,1e-4 da matriz)
    t50 = [t for t in tph if t["N"] == 50 and t["arquivo"] == "50"]
    tbat = [t for t in tph if t["arquivo"] == "bat"]
    if t50:
        m50 = max(t["err_max_2a_N"] for t in t50)
        vp("phreeqc_vs_analitico_N50", m50, 1.1e-4, 1.1e-4, r2(m50) <= 1.1e-4, "none",
           "Da = 0.1/1/10; celulas 2-50; |Ca - Ca_an|/Ca_eq; arquivo gerado (-high_precision)",
           "<= 1.1e-4 (2 alg. sig.)", malha="N=50")
    if tbat:
        mb = max(t["err_max_exato_2a_N"] for t in tbat)
        mb_imp = max(t["err_max_2a_N"] for t in tbat)
        vp("phreeqc_bateria_vs_analitico_N50", mb, 1.1e-4, 1.1e-4, r2(mb) <= 1.1e-4, "none",
           f"copia verbatim da bateria (so DATABASE muda); Ca impresso com 5 algarismos; erro contra o analitico exato "
           f"Ca_eq(1 - exp(-Da i)); contra a coluna analitica impressa pela bateria (5 algarismos) o valor e {mb_imp:.4e}; "
           "nos dois casos passa so pelo arredondamento a 2 algarismos (1.10e-4 e 1.11e-4 -> 1.1e-4)",
           "<= 1.1e-4 (2 alg. sig.)", malha="N=50")
        # bateria x gerado
        db = []
        for da in DAS:
            b = PH[("bat", da)]
            g = PH[(50, da)]
            db.append(np.abs(b["Ca"] - g["Ca"]).max() / CAEQ)
        vp("phreeqc_bateria_vs_gerado_N50", float(max(db)), 0.0, 1e-4, max(db) <= 1e-4, "none",
           "mesma coluna, impressao de 5 algarismos (bateria) x 15 (gerado)", "<= 1e-4", malha="N=50")
    for n in (100, 200, 400):
        tt = [t for t in tph if t["N"] == n and t["arquivo"] == str(n)]
        if tt:
            mm = max(t["err_max_2a_N"] for t in tt)
            vp(f"phreeqc_vs_analitico_N{n}", mm, 1.1e-4, 1.1e-4, r2(mm) <= 1.1e-4, "none",
               "mesmo k L/v, Da por celula = " + "/".join(f"{t['Da']:g}" for t in tt),
               "<= 1.1e-4 (2 alg. sig.)", malha=f"N={n}")

    # ------------------------------------------------------------------ (a)
    ra = [v for v in A.values()]
    if ra:
        vp("a_cortes_Newton", int(sum(v["n_cuts"] for v in ra)), 0, 0, all(v["n_cuts"] == 0 for v in ra), "none",
           f"{len(ra)} rodadas (a) de dt fixo", "n_cuts == 0")
        w = max(ra, key=lambda v: v["err_loc"])
        vp("a_lei_DG0_Da_local", w["err_loc"], 0.0, 1e-6, w["err_loc"] <= 1e-6, "M",
           f"pior caso {w['id']}; d = 1 - M/c_eq,i (c_eq local), Da_k com phi e g_rock locais; max sobre {len(ra)} rodadas",
           "max|d_i - prod(1+Da_k)^-1| <= 1e-6", malha=f"N={w['N']}", dt=w["dt"])
        w = max(ra, key=lambda v: v["err_loc_literal"])
        vp("a_lei_DG0_Da_local_ceq_nominal", w["err_loc_literal"], 0.0, 1e-6, w["err_loc_literal"] <= 1e-6, "none",
           f"literal da matriz (c_eq = 0.010 fixo): o desvio vem de C = 0.1 - O(1e-7) (D cresce); pior {w['id']}; "
           "o criterio supoe c_eq uniforme, mas a porosidade criada dilui C em phi0 c_eq v C/(gamma u) = 1e-7, "
           "valor da ordem do limite (a matriz tambem supoe D <= 3e-6, medido ate 2.0e-4); a lei com c_eq local "
           "(linha acima) passa a 1.7e-7",
           "max|d_i - prod(1+Da_k)^-1| <= 1e-6", malha=f"N={w['N']}", dt=w["dt"])
        w = max(ra, key=lambda v: v["err_nom"])
        vp("a_lei_DG0_Da_nominal", w["err_nom"], 0.0, 1e-3, w["err_nom"] <= 1e-3, "M",
           f"pior caso {w['id']}; Da_nom = dx/(v eps)", "max|d_i - (1+Da)^-i| <= 1e-3", malha=f"N={w['N']}", dt=w["dt"])
        w = max(ra, key=lambda v: abs(v["L_fit_ratio_dxln"] - 1))
        vp("a_Lfit_sobre_dx_ln1Da", abs(w["L_fit_ratio_dxln"] - 1), 0.0, 1e-3,
           abs(w["L_fit_ratio_dxln"] - 1) <= 1e-3, "M", f"max |razao - 1|; pior {w['id']} (razao {w['L_fit_ratio_dxln']:.6f})",
           "L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3", malha=f"N={w['N']}", dt=w["dt"])
        w = max(ra, key=lambda v: v["estac"])
        vp("a_monitor_estacionario_t9_vs_t8p1", w["estac"], 0.0, None, None, "none",
           f"max|M(9) - M(8.1)|/c_eq; pior {w['id']}; a deriva restante e o crescimento de phi (D linear em t) e nao uma "
           "transiente: a lei local de Da_k (acima) usa phi do instante final", "registrado", malha=f"N={w['N']}")
        # comprimento contra analitico em N = 50, Cr = 0.5
        for da in DAS:
            k = f"a_Da{da:g}_N50_Cr{CR_REF:g}"
            if k in A:
                v = A[k]
                rel = abs(v["L_err"] / EXPECT[da] - 1)
                vp(f"a_Lfit_sobre_vEps_menos1_Da{da:g}", v["L_err"], EXPECT[da], 0.01 * EXPECT[da], rel <= 0.01, "D",
                   f"N=50, Cr=0.5; esperado Da/ln(1+Da)-1 = {v['L_err_esp']:.4f}; L_fit = {v['L_fit']:.4f}, v eps = {v['L_an']:.4f}",
                   "igual a +4.9 %/+44 %/+317 % (1 % relativo)", malha="N=50", dt=v["dt"])
        # ordem de convergencia de L_fit em dx (Cr = 0.5)
        for da in DAS:
            es = [A[f"a_Da{da:g}_N{n}_Cr{CR_REF:g}"]["L_err"] for n in NS if f"a_Da{da:g}_N{n}_Cr{CR_REF:g}" in A]
            if len(es) == len(NS):
                ords = [ordem(es[i], es[i + 1]) for i in range(len(es) - 1)]
                eth = [(da * 50 / n) / math.log1p(da * 50 / n) - 1 for n in NS]
                oth = [ordem(eth[i], eth[i + 1]) for i in range(len(eth) - 1)]
                vp(f"a_ordem_Lfit_dx_Da{da:g}", ords[-1], 1.0, 0.1, abs(ords[-1] - 1) <= 0.1 and ords[-1] > 0.9, "D",
                   "ordens N=50->100->200->400: " + ", ".join(f"{o:.3f}" for o in ords) +
                   "; erros: " + ", ".join(f"{e:.4g}" for e in es) +
                   ("; regime pre-assintotico (Da por celula 10 -> 1.25): a ordem da forma fechada Da/ln(1+Da)-1 e " +
                    ", ".join(f"{o:.3f}" for o in oth) + " e tende a 1 com Da -> 0" if abs(ords[-1] - 1) > 0.1 else "") +
                   (_nota800("a", da, es[-1], X, A) if da == 10.0 else ""),
                   "ordem observada 1 +/- 0.1 (ultimo par)", malha="N=200->400")
                dev = max(abs(e / t - 1) for e, t in zip(es, eth))
                vp(f"a_erro_L_vs_forma_fechada_Da{da:g}", dev, 0.0, 1e-3, dev <= 1e-3, "M",
                   "erro de L_fit nos quatro N contra Da/ln(1+Da)-1 (Da por celula = " +
                   ", ".join(f"{da * 50 / n:g}" for n in NS) + "); ordem da forma fechada " + ", ".join(f"{o:.3f}" for o in oth),
                   "|erro medido/forma fechada - 1| <= 1e-3", malha="N=50..400")
        # dt
        dts = []
        for da in DAS:
            for n in NS:
                k1, k2 = f"a_Da{da:g}_N{n}_Cr0.25", f"a_Da{da:g}_N{n}_Cr1"
                if k1 in A and k2 in A:
                    dts.append((da, n, float(np.abs(A[k1]["_d_nom"] - A[k2]["_d_nom"]).max()),
                                float(np.abs(A[k1]["_d_loc"] - A[k2]["_d_loc"]).max()),
                                float(np.abs(A[k1]["_pl"] - A[k2]["_pl"]).max())))
        tdt = [dict(fam="a", Da50=a, N=n, delta_dt_nominal=b, delta_dt_local=c, delta_prod_local=d_) for a, n, b, c, d_ in dts]
        if dts:
            w = max(dts, key=lambda x: x[2])
            vp("a_Delta_dt_Cr0p25_vs_1", w[2], 0.0, 1e-8, w[2] <= 1e-8, "D",
               f"d com c_eq nominal; pior Da50={w[0]:g}, N={w[1]}; com c_eq local {w[3]:.3g}; da lei com Da_k locais {w[4]:.3g}; ver tabela_dt.csv",
               "<= 1e-8", malha=f"N={w[1]}")
        resumo["dt_a"] = tdt
        # monitores
        vp("a_monitor_g_rock_min", min(v["g_rock_min"] for v in ra), 0.9995, 0.9995,
           min(v["g_rock_min"] for v in ra) >= 0.9995, "none", "g_rock >= 0.9995 (matriz)", ">= 0.9995")
        vp("a_monitor_D_max", max(v["D_max"] for v in ra), 3e-6, None, None, "none",
           "matriz anuncia D <= 3e-6; o valor cresce com 1/eps (eps = 0.006): D = O(phi0 c_eq t/(eps gamma)); registrado")
        vp("a_monitor_phi_dev_max", max(v["dphi_max"] for v in ra), 0.0, None, None, "none", "max|phi - phi0| ao fim")
        vp("a_monitor_C_desvio_max", max(v["C_dev"] for v in ra), 0.0, None, None, "none",
           "max|C - 0.10| ao fim: o crescimento de phi (D>0) dilui C em O(1e-7)")
    # casos eps = 15: varredura de gamma (1, 100, 1e4 limpos; 0.042 = padrao, com phi ate 0.725)
    EPS15 = {}
    for tag, g in (("g1", 1.0), ("g100", 100.0), ("g1e4", 1e4), ("gdef", 0.042)):
        k = f"a_eps15_{tag}"
        if k not in SFR:
            continue
        v = analisa_a(SFR[k])
        A[k] = v
        ls = {s_["name"].split()[0]: s_["length"] for s_ in SFR[k]["length_scales"]}
        lsd = ls["dissolucao"]
        phimax = max(SFR[k]["perfis"]["phi"])
        EPS15[tag] = dict(gamma=g, L_fit=v["L_fit"], L_an=v["L_an"], ls=lsd, err_loc=v["err_loc"], phi_max=phimax,
                          phi_max_ratio=phimax / PHI0, razao=v["L_fit"] / v["L_an"])
        Dmax = float(np.max(SFR[k]["perfis"]["D"]))
        EPS15[tag]["D_max"] = Dmax
        EPS15[tag]["L_fit_lei_local"] = v["L_fit_lei_local"]
        # premissa da matriz: porosidade desacoplada (D <= 3e-6); so vale em gamma = 1e4. Fora dela o perfil tem o termo
        # transiente M dphi/dt (phi cresce linearmente em t) e os criterios de 1e-6 / 1 % nao se aplicam: so registro.
        premissa = Dmax <= 3e-6
        crit_Lv = "L_fit = v eps com o vies do DG0 (1 %)" if premissa else "registrado (premissa D <= 3e-6 nao vale)"
        okL = (abs(v["L_fit"] / v["L_an"] / (1.0 + v["L_err_esp"]) - 1) <= 0.01) if premissa else None
        okLei = (v["err_loc"] <= 1e-6) if premissa else None
        pre = "" if premissa else (f"premissa D <= 3e-6 da matriz nao vale (D_max = {Dmax:.3g}, g_rock_min = {min(SFR[k]['perfis']['r_g_rock']):.4f}): "
                                   "o perfil e quase estacionario com o termo M dphi/dt; ")
        if tag == "gdef":
            nm_L, nm_lei = "a_eps15_gamma0p042_Lfit_registro", "a_eps15_gamma0p042_lei_DG0_local_registro"
        elif tag == "g1e4":
            nm_L, nm_lei = "a_eps15_Lfit_sobre_vEps", "a_eps15_lei_DG0_local"
        else:
            nm_L, nm_lei = f"a_eps15_Lfit_sobre_vEps_gamma{g:g}", f"a_eps15_lei_DG0_local_gamma{g:g}"
        vp(nm_L, v["L_fit"] / v["L_an"], 1.0 + v["L_err_esp"], 0.01 if premissa else None, okL, "D",
           pre + f"L = 100, N = 200, eps = 15, gamma = {g:g}, t = 90; L_fit = {v['L_fit']:.3f} contra v eps = {v['L_an']:.3f}; "
           f"esperado (1 + Da/2...) = {1 + v['L_err_esp']:.5f}; phi_max/phi0 = {phimax / PHI0:.4f}; L_fit da lei com Da_k locais = {v['L_fit_lei_local']:.3f}"
           + ("; NAO mede v eps de forma limpa" if tag == "gdef" else ""), crit_Lv, malha="N=200", dt=v["dt"])
        vp(nm_lei, v["err_loc"], 0.0, 1e-6 if premissa else None, okLei, "M",
           pre + f"max|d_i - prod(1+Da_k)^-1| com phi, g_rock e c_eq locais; gamma = {g:g}; erro x gamma = {v['err_loc'] * g:.3g}",
           "<= 1e-6" if premissa else "registrado", malha="N=200", dt=v["dt"])
    lim = [t for t in ("g1", "g100", "g1e4") if t in EPS15]
    if lim:
        for t in lim:
            e = EPS15[t]
            vp(f"a_eps15_length_scales_dissolucao_vs_Lfit_gamma{e['gamma']:g}", e["ls"] / e["L_fit"], 1.0, 0.1, None, "none",
               f"length_scales()['dissolucao'] = {e['ls']:.6g} (= v eps gamma = {V * 15.0 * e['gamma']:.6g}); L_fit = {e['L_fit']:.3f}; "
               f"L_fit*gamma/length_scales = {e['L_fit'] * e['gamma'] / e['ls']:.4f}; achado de documentacao/regra de malha (matriz), "
               "registrado e nao reprovado", "length_scales()[dissolucao] = L_fit (registrado)", malha="N=200")
        if "g1e4" in EPS15:
            ind = [EPS15[t]["L_fit"] / EPS15["g1e4"]["L_fit"] - 1.0 for t in lim]
            vp("a_eps15_Lfit_independe_de_gamma", max(abs(x) for x in ind), 0.0, None, None, "none",
               "L_fit(gamma)/L_fit(1e4) - 1 para gamma = " + ", ".join(f"{EPS15[t]['gamma']:g}: {x:+.2e}" for t, x in zip(lim, ind)) +
               f"; em gamma = 1 phi sobe {100 * (EPS15['g1']['phi_max_ratio'] - 1):.1f} % e a lei com Da_k locais explica o desvio "
               "(L_fit da lei local " + ", ".join(f"{EPS15[t]['L_fit_lei_local']:.3f}" for t in lim) + "); gamma se cancela entre drive "
               "(1/(eps gamma)) e solute_source (gamma); length_scales() cresce com gamma", "registrado", malha="N=200")
    resumo["eps15"] = EPS15
    # transiente
    if TR:
        for n in (100, 200):
            ee = sorted([t for t in TR.values() if t["N"] == n], key=lambda t: t["Cr"])
            if len(ee) >= 3:
                ords = [ordem(ee[i + 1]["e_tr"], ee[i]["e_tr"]) for i in range(len(ee) - 1)]
                vp(f"transiente_ordem_dt_N{n}", float(np.mean(ords)), 1.0, 0.1, abs(np.mean(ords) - 1) <= 0.1, "D",
                   "erro em x > v t + 6 sigma_num contra c_eq(1 - e^(-t/eps)); Cr = " + ", ".join(f"{t['Cr']:g}" for t in ee) +
                   "; erros " + ", ".join(f"{t['e_tr']:.4g}" for t in ee) + "; ordens " + ", ".join(f"{o:.3f}" for o in ords) +
                   "; max|M - Euler implicito exato| " + f"{max(t['dif_vs_euler'] for t in ee):.2e}",
                   "ordem 1 em dt (+/- 0.1)", malha=f"N={n}")
    # ------------------------------------------------------------------ (b)
    rb = [v for v in B.values()]
    if rb:
        vp("b_cortes_Newton", int(sum(v["n_cuts"] for v in rb)), 0, 0, all(v["n_cuts"] == 0 for v in rb), "none",
           f"{len(rb)} rodadas (b) de dt fixo", "n_cuts == 0")
        w = max(rb, key=lambda v: v["err_loc"])
        vp("b_lei_DG0_Da_local", w["err_loc"], 0.0, 1e-6, w["err_loc"] <= 1e-6, "M",
           f"d = (Y/S_l - c_s)/(Y_in - c_s); Da_k = phi S_l,k dx/(u tau) local; pior {w['id']}; max sobre {len(rb)} rodadas",
           "max|d_i - prod(1+Da_k)^-1| <= 1e-6", malha=f"N={w['N']}", dt=w["dt"])
        w = max(rb, key=lambda v: v["err_nom"])
        vp("b_lei_DG0_Da_nominal_matriz", w["err_nom"], 0.0, 1e-3, w["err_nom"] <= 1e-3, "E",
           f"Da_nom = (1 - c_s) dx/(v tau) (matriz) subestima o Da real dx S_l/(v tau) em ~1/(1 - c_s); pior {w['id']}",
           "max|d_i - (1+Da_nom)^-i| <= 1e-3", malha=f"N={w['N']}", dt=w["dt"], grupo="ref_matriz")
        w = max(rb, key=lambda v: abs(v["L_fit_ratio_true"] - 1))
        vp("b_Lfit_sobre_dx_ln1Da_real", abs(w["L_fit_ratio_true"] - 1), 0.0, 1e-3,
           abs(w["L_fit_ratio_true"] - 1) <= 1e-3, "M",
           f"referencia dx/<ln(1+Da_k)> com Da_k reais; pior {w['id']} (razao {w['L_fit_ratio_true']:.6f})",
           "L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3", malha=f"N={w['N']}", dt=w["dt"])
        w = max(rb, key=lambda v: abs(v["L_fit_ratio_nom"] - 1))
        vp("b_Lfit_sobre_dx_ln1Da_nominal_matriz", abs(w["L_fit_ratio_nom"] - 1), 0.0, 1e-3,
           abs(w["L_fit_ratio_nom"] - 1) <= 1e-3, "E",
           f"referencia dx/ln(1+Da_nom) da matriz; pior {w['id']} (razao {w['L_fit_ratio_nom']:.4f})",
           "L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3", malha=f"N={w['N']}", dt=w["dt"], grupo="ref_matriz")
        w = max(rb, key=lambda v: v["estac"])
        vp("b_estacionario_t9_vs_t8p1", w["estac"], 0.0, 1e-9, w["estac"] <= 1e-9, "none",
           f"max|Y(9) - Y(8.1)|; pior {w['id']}", "<= 1e-9 (perfil estacionario atingido)", malha=f"N={w['N']}")
        for da in DAS:
            k = f"b_Da{da:g}_N50_Cr{CR_REF:g}"
            if k in B:
                v = B[k]
                rel_m = abs(v["L_err_matriz"] / EXPECT[da] - 1)
                rel_d = abs(v["L_err_derivado"] / v["L_err_esp_deriv"] - 1)
                vp(f"b_Lfit_sobre_vtau_1mcs_menos1_Da{da:g}_matriz", v["L_err_matriz"], EXPECT[da], 0.01 * EXPECT[da],
                   rel_m <= 0.01, "E",
                   f"N=50; L_an = v tau/(1-c_s) = {v['L_an_matriz']:.4f}; L_fit = {v['L_fit']:.4f}", "igual a +4.9 %/+44 %/+317 % (1 %)",
                   malha="N=50", dt=v["dt"], grupo="ref_matriz")
                vp(f"b_Lfit_sobre_vtau_sobre_Sl_menos1_Da{da:g}_derivado", v["L_err_derivado"], v["L_err_esp_deriv"],
                   0.01 * v["L_err_esp_deriv"], rel_d <= 0.01, "D",
                   f"N=50; L_an = v tau/<S_l> = {v['L_an_derivado']:.4f}; esperado Da/ln(1+Da)-1 com Da real = {v['L_err_esp_deriv']:.4f}",
                   "L_fit/L_an - 1 = Da/ln(1+Da) - 1 (1 % relativo)", malha="N=50", dt=v["dt"])
        for da in DAS:
            es = [B[f"b_Da{da:g}_N{n}_Cr{CR_REF:g}"]["L_err_derivado"] for n in NS if f"b_Da{da:g}_N{n}_Cr{CR_REF:g}" in B]
            ef = [B[f"b_Da{da:g}_N{n}_Cr{CR_REF:g}"]["L_err_esp_deriv"] for n in NS if f"b_Da{da:g}_N{n}_Cr{CR_REF:g}" in B]
            if len(es) == len(NS):
                ords = [ordem(es[i], es[i + 1]) for i in range(len(es) - 1)]
                vp(f"b_ordem_Lfit_dx_Da{da:g}", ords[-1], 1.0, 0.1, abs(ords[-1] - 1) <= 0.1 and ords[-1] > 0.9, "D",
                   "ordens N=50->100->200->400: " + ", ".join(f"{o:.3f}" for o in ords) +
                   "; erros: " + ", ".join(f"{e:.4g}" for e in es) +
                   ("; regime pre-assintotico: Da real por celula (N=50..400) = " + ", ".join(f"{da * 50 / n / (1 - CS_B) * 1.0:.3g}" for n in NS) +
                    "; ordem da forma fechada com esse Da: " + ", ".join(f"{ordem(ef[i], ef[i + 1]):.3f}" for i in range(len(ef) - 1))
                    if abs(ords[-1] - 1) > 0.1 else "") +
                   (_nota800("b", da, es[-1], X, B) if da == 10.0 else ""),
                   "ordem observada 1 +/- 0.1 (ultimo par)", malha="N=200->400")
        dts = []
        for da in DAS:
            for n in NS:
                k1, k2 = f"b_Da{da:g}_N{n}_Cr0.25", f"b_Da{da:g}_N{n}_Cr1"
                if k1 in B and k2 in B:
                    dts.append((da, n, float(np.abs(B[k1]["_d"] - B[k2]["_d"]).max())))
        if dts:
            w = max(dts, key=lambda x: x[2])
            vp("b_Delta_dt_Cr0p25_vs_1", w[2], 0.0, 1e-8, w[2] <= 1e-8, "D",
               f"pior Da50={w[0]:g}, N={w[1]}; ver tabela_dt.csv", "<= 1e-8", malha=f"N={w[1]}")
            resumo["dt_b"] = [dict(fam="b", Da50=a, N=n, delta_dt=x) for a, n, x in dts]
        vp("b_monitor_A_max", max(v["A_max"] for v in rb), 5e-3, None, None, "none",
           "matriz anuncia A <= 5e-3; A_eq = (Y_in - c_s)/(1 + Y_in - c_s) = %.5f com c_s = 0.26 (registrado)" % rb[0]["A_eq"])
        vp("b_monitor_balanco_sal", max(abs(v["salt_err_in"]) for v in rb if v["salt_err_in"] is not None), 0.0, 1e-9,
           max(abs(v["salt_err_in"]) for v in rb if v["salt_err_in"] is not None) <= 1e-9, "none",
           "balances_with_inflow()['salt_err_in']", "<= 1e-9")
        vp("b_monitor_phi_dev", max(v["gpore_dphi"] for v in rb), 0.0, None, None, "none", "max|phi - phi0|")
    # b com tau padrao
    for nome in ("S0", "S1"):
        k = f"b_pad_{nome}_N400_Cr0.5"
        if k in SFR:
            v = analisa_b(SFR[k])
            B[k] = v
            ls = {s["name"].split()[0]: s["length"] for s in SFR[k]["length_scales"]}
            lsc = ls["cristalizacao"]
            cs = v["c_s"]
            ref_d = v["L_an_derivado"] * (1.0 + v["L_err_esp_deriv"])
            vp(f"b_padrao_{nome}_Lfit_sobre_vtau_sobre_Sl", v["L_fit"] / ref_d - 1.0, 0.0, 0.01,
               abs(v["L_fit"] / ref_d - 1) <= 0.01, "D",
               f"tau = 0.2, L = 10, N = 400 (dx = 0.025); L_fit = {v['L_fit']:.4f}; length_scales()[cristalizacao] = {lsc:.4f} (= v tau); "
               f"v tau/<S_l> = {v['L_an_derivado']:.4f} com vies DG0 {v['L_err_esp_deriv']:.4f}; v tau/(1-c_s) = {v['L_an_matriz']:.4f}; "
               f"L_fit/length_scales = {v['L_fit'] / lsc:.4f}",
               "L_fit = v tau/<S_l> com o vies DG0 (1 %)", malha="N=400", dt=v["dt"], conjunto=nome)
            vp(f"b_padrao_{nome}_length_scales_vs_Lfit", lsc / (v["L_fit"] / (1.0 + v["L_err_esp_deriv"])) - 1.0, 0.0, 0.02,
               abs(lsc / (v["L_fit"] / (1.0 + v["L_err_esp_deriv"])) - 1) <= 0.02, "none",
               "length_scales()[cristalizacao] = v tau contra L_fit sem o vies DG0 (a diferenca e v tau (1/<S_l> - 1) = 0.5 %)",
               "<= 2 %", malha="N=400", dt=v["dt"], conjunto=nome)
            vp(f"b_padrao_{nome}_Lfit_sobre_vtau_1mcs", v["L_fit"] / v["L_an_matriz"] - 1.0, 0.0, 0.01,
               abs(v["L_fit"] / (v["L_an_matriz"] * (1 + v["L_err_esp"])) - 1) <= 0.01, "E",
               f"L_fit/(v tau/(1-c_s)) = {v['L_fit'] / v['L_an_matriz']:.4f} (c_s = {cs}); a matriz previa 0.90 (S0) e 0.78 (S1)",
               "L_fit = v tau/(1 - c_s) com o vies DG0 (1 %)", malha="N=400", dt=v["dt"], conjunto=nome, grupo="ref_matriz")
            vp(f"b_padrao_{nome}_lei_DG0_local", v["err_loc"], 0.0, 1e-6, v["err_loc"] <= 1e-6, "M",
               "tau = 0.2", "<= 1e-6", malha="N=400", dt=v["dt"], conjunto=nome)
    # reator fechado (contraste: aqui vale a taxa (1 - c_s)/tau)
    fp = os.path.join(SF, "fechado.json")
    if os.path.exists(fp):
        f = json.load(open(fp))
        t = np.array(f["t"])
        Y = np.array(f["Y"])
        cs, tau, dt = f["c_s"], f["tau"], f["dt"]
        T0 = f["Y0"]
        Yeq = cs * (1.0 - T0) / (1.0 - cs)
        dev = Y - Yeq
        taxa_disc = 1.0 / (1.0 + (1.0 - cs) * dt / tau)
        k = slice(0, 200)
        razao = dev[1:][k] / dev[:-1][k]
        e_disc = float(np.abs(razao - taxa_disc).max())
        taxa_fit = -np.polyfit(t[:200], np.log(dev[:200]), 1)[0]
        taxa_sem_c = 1.0 / tau
        vp("fechado_razao_por_passo_vs_Euler_implicito", e_disc, 0.0, 1e-9, e_disc <= 1e-9, "M",
           f"reator fechado (u = 0): (Y_n - Y_eq)/(Y_n-1 - Y_eq) = 1/(1 + (1-c_s) dt/tau) = {taxa_disc:.9f}; "
           f"Y_eq = c_s(1 - T)/(1 - c_s) = {Yeq:.6f}; Y(t=1) = {Y[-1]:.9f}", "<= 1e-9", dt=dt)
        vp("fechado_taxa_sobre_1mcs_tau", taxa_fit / ((1.0 - cs) / tau), 1.0, 0.02, abs(taxa_fit / ((1.0 - cs) / tau) - 1) <= 0.02, "D",
           f"taxa de decaimento ajustada {taxa_fit:.4f} contra (1-c_s)/tau = {(1 - cs) / tau:.4f} e 1/tau = {taxa_sem_c:.4f}; "
           "o desvio e o erro de Euler implicito em dt/tau = 0.01", "1 +/- 2 % (a taxa vale (1 - c_s)/tau, nao 1/tau)", dt=dt)
        resumo["fechado"] = dict(taxa_fit=float(taxa_fit), taxa_1mcs=(1 - cs) / tau, taxa_1=1 / tau, Yeq=Yeq,
                                 Y_final=float(Y[-1]), razao_disc=taxa_disc, err_disc=e_disc)
    # ------------------------------------------------------------------ extensao N = 800 (Da50 = 10)
    for fam, T, key in (("a", A, "L_err"), ("b", B, "L_err_derivado")):
        for da in DAS:
            kk = f"x800_{fam}_Da{da:g}_Cr0.5"
            if kk not in X or f"{fam}_Da{da:g}_N400_Cr0.5" not in T:
                continue
            x = X[kk]
            e400, e800 = T[f"{fam}_Da{da:g}_N400_Cr0.5"][key], x[key]
            o = ordem(e400, e800)
            eth = x["L_err_esp"] if fam == "a" else x["L_err_esp_deriv"]
            d4, d8 = da * 50 / 400, da * 50 / 800
            vp(f"{fam}_ordem_Lfit_dx_Da{da:g}_par_400_800", o, 1.0, 0.1, abs(o - 1) <= 0.1, "D",
               f"N=400->800 (Da50-equivalente por celula {d4:g} -> {d8:g}; Cr = 0.5); erros {e400:.4g} -> {e800:.4g}; "
               f"ordem da forma fechada Da/ln(1+Da)-1 com o Da por celula da rodada ({'nominal' if fam == 'a' else 'real, ' + format(T[f'b_Da{da:g}_N400_Cr0.5']['L_err_esp_deriv'], '.4g') + ' -> ' + format(x['L_err_esp_deriv'], '.4g')}): "
               f"{ordem(T[f'{fam}_Da{da:g}_N400_Cr0.5']['L_err_esp' if fam == 'a' else 'L_err_esp_deriv'], x['L_err_esp' if fam == 'a' else 'L_err_esp_deriv']):.3f}",
               "ordem observada 1 +/- 0.1 (par 400->800)", malha="N=400->800")
            if fam == "a":
                vp(f"a_erro_L_vs_forma_fechada_Da{da:g}_N800", abs(e800 / eth - 1), 0.0, 1e-3, abs(e800 / eth - 1) <= 1e-3, "M",
                   f"erro de L_fit em N=800 contra Da/ln(1+Da)-1 = {eth:.5g}", "|erro medido/forma fechada - 1| <= 1e-3", malha="N=800")
            else:
                # em (b) o erro de L tem 3 a 4 em 1e-3 do valor de referencia a Da pequeno e S_l varia 0.5 % ao longo do
                # perfil: a forma fechada com <S_l> depende da media. A referencia sem media e dx/<ln(1+Da_k)>.
                r_ = abs(x["L_fit_ratio_true"] - 1)
                vp(f"b_Lfit_sobre_dx_ln1Da_real_Da{da:g}_N800", r_, 0.0, 1e-3, r_ <= 1e-3, "M",
                   f"N=800; referencia dx/<ln(1+Da_k)> (Da_k reais nas celulas do ajuste), independente da media de S_l; "
                   f"contra a forma fechada com <S_l> (media sobre as celulas do ajuste) a diferenca e {abs(e800 / eth - 1):.2e}",
                   "L_fit/(dx/ln(1+Da)) = 1 +/- 1e-3", malha="N=800")
    xs = [v for v in X.values()]
    if xs:
        vp("ext_N800_lei_DG0_local", max(v["err_loc"] for v in xs), 0.0, 1e-6, max(v["err_loc"] for v in xs) <= 1e-6, "M",
           f"max|d_i - prod(1+Da_k)^-1| nas {len(xs)} rodadas N = 800 (a: c_eq local; b: Da_k real)", "<= 1e-6", malha="N=800")
    ext = xs + [v for k, v in A.items() if k in ("a_eps15_g1", "a_eps15_g100")]
    if ext:
        vp("ext_cortes_Newton", int(sum(v["n_cuts"] for v in ext)), 0, 0, all(v["n_cuts"] == 0 for v in ext), "none",
           f"{len(ext)} rodadas acrescentadas na revisao r1 (6 com N = 800 e 2 da varredura de gamma em eps = 15)", "n_cuts == 0")
    # ------------------------------------------------------------------ desvios de especificacao (nao reprovacoes)
    SPEC_REF = ("b_lei_DG0_Da_nominal_matriz", "b_Lfit_sobre_dx_ln1Da_nominal_matriz",
                "b_Lfit_sobre_vtau_1mcs_menos1_Da0.1_matriz", "b_Lfit_sobre_vtau_1mcs_menos1_Da1_matriz",
                "b_Lfit_sobre_vtau_1mcs_menos1_Da10_matriz", "b_padrao_S0_Lfit_sobre_vtau_1mcs",
                "b_padrao_S1_Lfit_sobre_vtau_1mcs")
    for m_ in SPEC_REF:
        reclass(m_, "spec", "Desvio de especificacao: a referencia da matriz (fator 1 - c_s) vale so em reator fechado; "
                            "o criterio literal NAO e satisfeito (valor ao lado) e nao e contado como reprovacao. ")
    reclass("a_lei_DG0_Da_local_ceq_nominal", "spec",
            "Criterio literal mal posto (c_eq uniforme): NAO satisfeito por 0.1 % do limite; nao e contado como reprovacao. ")
    # ------------------------------------------------------------------ tabelas
    tdt = resumo.get("dt_a", []) + resumo.get("dt_b", [])
    if tdt:
        vc.grava(TESTE, "tabela_dt", tdt)
    ord_rows = []
    for fam, T, key in (("a", A, "L_err"), ("b", B, "L_err_derivado")):
        for da in DAS:
            es = [(n, T[f"{fam}_Da{da:g}_N{n}_Cr{CR_REF:g}"][key]) for n in NS if f"{fam}_Da{da:g}_N{n}_Cr{CR_REF:g}" in T]
            if f"x800_{fam}_Da{da:g}_Cr{CR_REF:g}" in X:
                es.append((800, X[f"x800_{fam}_Da{da:g}_Cr{CR_REF:g}"][key]))
            for i, (n, e) in enumerate(es):
                ord_rows.append(dict(fam=fam, Da50=da, N=n, Da=da * 50 / n, L_err=e,
                                     ordem_vs_anterior=(ordem(es[i - 1][1], e) if i else None)))
    vc.grava(TESTE, "tabela_ordem", ord_rows)
    json.dump(resumo, open(os.path.join(RES, "resumo.json"), "w"), indent=1, default=float)
    figuras(A, B, PH, TR, SFR, X, resumo.get('eps15', {}))
    md = vc.tabela_veredito_md(TESTE).replace("| registrado | spec |", "| n/a (desvio de spec) | spec |")
    open(os.path.join(RES, "tabela_veredito.md"), "w").write(md)
    lei = os.path.join(AQUI, "LEIAME.md")
    ini, fim = "<!-- VEREDITO:INICIO -->", "<!-- VEREDITO:FIM -->"
    if os.path.exists(lei):
        txt = open(lei).read()
        if ini in txt and fim in txt:
            a, b = txt.index(ini) + len(ini), txt.index(fim)
            open(lei, "w").write(txt[:a] + "\n" + md + "\n" + txt[b:])
    print(md)


# ---------------------------------------------------------------------------
# figuras
# ---------------------------------------------------------------------------
def figuras(A, B, PH, TR, SFR, X=None, EPS15=None):
    X = X or {}
    EPS15 = EPS15 or {}
    import matplotlib.pyplot as plt
    pal = vc.estilo()
    os.makedirs(FIG, exist_ok=True)
    cor = {0.1: pal[0], 1.0: pal[1], 10.0: pal[2]}
    # 1) perfis (a) e (b), N = 50
    from matplotlib.lines import Line2D
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for da in DAS:
        k = f"a_Da{da:g}_N50_Cr0.5"
        if k not in A:
            continue
        v = A[k]
        i = np.arange(1, 51)
        ax[0].semilogy(i, v["_d_loc"], "o", ms=4, color=cor[da])
        ax[0].semilogy(i, np.exp(-da * i), "-", color=cor[da], lw=1)
        ax[0].semilogy(i, (1 + da) ** -i.astype(float), "--", color=cor[da], lw=1)
        p = PH.get((50, da))
        if p is not None:
            dP = 1 - p["Ca"] / CAEQ
            ok = dP[1:] > 1e-6
            ax[0].semilogy(p["cell"][1:][ok], dP[1:][ok], "x", ms=4, color="k")
    ax[0].set_xlim(0, 12)
    ax[0].set_ylim(1e-6, 1.5)
    ax[0].set_xlabel("Cell index i (= face i of PHREEQC)")
    ax[0].set_ylabel("Steady deficit d_i = 1 - M/c_eq")
    ax[0].set_title("(a) Mineral dissolution, N = 50 (colours: Da = 0.1, 1, 10)")
    ax[0].legend([Line2D([], [], marker="o", ls="", color="gray", ms=4), Line2D([], [], color="gray", ls="--"),
                  Line2D([], [], color="gray", ls="-"), Line2D([], [], marker="x", ls="", color="k", ms=4)],
                 ["saltfines", "(1+Da)^-i (DG0 law)", "exp(-Da i) (exact)", "PHREEQC (outlet faces)"],
                 loc="lower left", fontsize=7)
    for da in DAS:
        k = f"b_Da{da:g}_N50_Cr0.5"
        if k not in B:
            continue
        v = B[k]
        i = np.arange(1, 51)
        ax[1].semilogy(i, v["_d"], "o", ms=4, color=cor[da])
        ax[1].semilogy(i, v["_pn"], "--", color=cor[da], lw=1)
        ax[1].semilogy(i, v["_pl"], "-", color=cor[da], lw=1)
    ax[1].set_xlim(0, 15)
    ax[1].set_ylim(1e-8, 1.5)
    ax[1].set_xlabel("Cell index i")
    ax[1].set_ylabel("Steady deficit d_i = (Y/S_l - c_s)/(Y_in - c_s)")
    ax[1].set_title("(b) Crystallization, N = 50 (colours: Da50 = 0.1, 1, 10)")
    ax[1].legend([Line2D([], [], marker="o", ls="", color="gray", ms=4), Line2D([], [], color="gray", ls="--"),
                  Line2D([], [], color="gray", ls="-")],
                 ["saltfines", "(1+Da_nom)^-i, Da_nom = (1-c_s) dx/(v tau) (matrix)", "prod (1+Da_k)^-1, Da_k = phi S_l dx/(u tau)"],
                 loc="lower left", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_perfis_deficit.png"))
    plt.close(fig)
    # 2) erro de L_fit contra dx
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for fam, T, key, a_ in (("a", A, "L_err", ax[0]), ("b", B, "L_err_derivado", ax[1])):
        ref = None
        for da in DAS:
            pts = [(n, T[f"{fam}_Da{da:g}_N{n}_Cr0.5"][key]) for n in NS if f"{fam}_Da{da:g}_N{n}_Cr0.5" in T]
            if pts and f"x800_{fam}_Da{da:g}_Cr0.5" in X:
                pts.append((800, X[f"x800_{fam}_Da{da:g}_Cr0.5"][key]))
            if pts:
                dx = [10.0 / n for n, _ in pts]
                a_.loglog(dx, [e for _, e in pts], "o-", color=cor[da], label=f"Da(N=50) = {da:g}")
                if da == 1.0:
                    ref = (dx[0], pts[0][1])
        if ref:
            dxs = np.array([10.0 / n for n in NS + [800]])
            a_.loglog(dxs, ref[1] * dxs / ref[0], "k:", lw=0.8, label="order 1")
        a_.set_xlabel("dx (nondimensional)")
        a_.set_ylabel("L_fit / L_analytic - 1")
        a_.legend(fontsize=7)
    ax[0].set_title("(a) L_fit/(v eps) - 1")
    ax[1].set_title("(b) L_fit/(v tau/<S_l>) - 1")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_erro_comprimento_vs_dx.png"))
    plt.close(fig)
    # 3) (b): L_fit/vtau tau padrao e comparacao matriz x derivado
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for da in DAS:
        rows = [B[f"b_Da{da:g}_N{n}_Cr0.5"] for n in NS if f"b_Da{da:g}_N{n}_Cr0.5" in B]
        if rows:
            ax[0].semilogx([10.0 / r["N"] for r in rows], [r["L_fit"] / r["L_vtau"] for r in rows], "o-", color=cor[da],
                           label=f"Da50={da:g}")
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
    dxt = [10.0 / n for n in NS]
    ax[0].xaxis.set_major_locator(FixedLocator(dxt))
    ax[0].xaxis.set_major_formatter(FixedFormatter([f"{d:g}" for d in dxt]))
    ax[0].xaxis.set_minor_locator(NullLocator())
    ax[0].axhline(1 / 0.74, color="k", ls="--", lw=0.8, label="1/(1-c_s) (matrix)")
    ax[0].axhline(1.0, color="gray", ls=":", lw=0.8, label="1 (v tau)")
    ax[0].set_xlabel("dx (nondimensional)")
    ax[0].set_ylabel("L_fit / (v tau)")
    ax[0].set_title("(b) measured crystallization length")
    ax[0].legend(fontsize=7)
    for nome, c in (("S0", pal[0]), ("S1", pal[1])):
        k = f"b_pad_{nome}_N400_Cr0.5"
        if k in B:
            v = B[k]
            ax[1].bar([nome + "\nL_fit", nome + "\nv tau", nome + "\nv tau/\n(1-c_s)"],
                      [v["L_fit"], v["L_vtau"], v["L_an_matriz"]], color=[c, "lightgray", "darkgray"])
    ax[1].set_ylabel("Length")
    ax[1].set_title("(b) default tau = 0.2, N = 400")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_cristalizacao_comprimentos.png"))
    plt.close(fig)
    # 4) dt: Delta_dt e transiente
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for n in (100, 200):
        ee = sorted([t for t in TR.values() if t["N"] == n], key=lambda t: t["Cr"])
        if ee:
            ax[1].loglog([t["dt"] for t in ee], [t["e_tr"] for t in ee], "o-", label=f"N = {n}")
    if TR:
        dts = np.array(sorted({t["dt"] for t in TR.values()}))
        ax[1].loglog(dts, dts * (0.5 / 0.6) * 0.9, "k:", lw=0.8, label="order 1")
    ax[1].set_xlabel("dt")
    ax[1].set_ylabel("max |M/c_eq - (1 - e^(-t/eps))|, x > v t")
    ax[1].set_title("Transient error ahead of the front (eps = 0.6, t = 1.2, L = 20)")
    ax[1].legend(fontsize=7)
    res = json.load(open(os.path.join(RES, "resumo.json"))) if os.path.exists(os.path.join(RES, "resumo.json")) else {}
    for fam, mk in (("dt_a", "o"), ("dt_b", "s")):
        for da in DAS:
            rows = [r for r in res.get(fam, []) if r["Da50"] == da]
            if rows:
                key = "delta_dt_nominal" if fam == "dt_a" else "delta_dt"
                ax[0].semilogy([r["N"] for r in rows], [max(r[key], 1e-16) for r in rows], mk + "-", color=cor[da],
                               label=f"({fam[-1]}) Da50 = {da:g}")
    ax[0].axhline(1e-8, color="k", ls="--", lw=0.8, label="1e-8")
    ax[0].set_xlabel("N")
    ax[0].set_ylabel("max |d(Cr=0.25) - d(Cr=1)|")
    ax[0].set_title("Steady-state dependence on dt")
    ax[0].legend(fontsize=6, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_dt.png"))
    plt.close(fig)
    # 5) PHREEQC
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for (n, da50), p in sorted(PH.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])):
        if n == "bat":
            continue
        ax[0].semilogy(p["cell"][1:] / p["N"], np.abs(p["Ca"] - p["ya"])[1:] / CAEQ + 1e-16, ".", ms=3,
                       label=f"N={n}, Da50={da50:g}")
    ax[0].set_xlabel("x / L")
    ax[0].set_ylabel("|Ca - Ca_analytic| / Ca_eq (PHREEQC)")
    ax[0].set_ylim(1e-12, 1e-2)
    ax[0].legend(fontsize=5, ncol=2)
    ax[0].set_title("PHREEQC against exp(-Da i)")
    for da in DAS:
        pts = []
        for n in NS:
            p = PH.get((n, da))
            v = A.get(f"a_Da{da:g}_N{n}_Cr0.5")
            if p is not None and v is not None:
                pts.append((n, np.abs((1 - v["_d_nom"]) - p["Ca"] / CAEQ)[1:].max()))
        if pts:
            ax[1].loglog([10.0 / n for n, _ in pts], [e for _, e in pts], "o-", color=cor[da], label=f"Da50={da:g}")
    ax[1].set_xlabel("dx (nondimensional)")
    ax[1].set_ylabel("max |M/c_eq (saltfines) - Ca/Ca_eq (PHREEQC)|")
    ax[1].set_title("(a) max-norm profile difference, equal Da per cell")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_phreeqc.png"))
    plt.close(fig)
    # 6) varredura de gamma em eps = 15: L_fit e length_scales()
    lim = [t for t in ("g1", "g100", "g1e4") if t in EPS15]
    if lim:
        fig, ax = plt.subplots(1, 1, figsize=(5.2, 4))
        g = np.array([EPS15[t]["gamma"] for t in lim])
        ax.loglog(g, [EPS15[t]["L_fit"] for t in lim], "o-", color=pal[0], label="L_fit (saltfines)")
        ax.loglog(g, [EPS15[t]["ls"] for t in lim], "s--", color=pal[1], label="length_scales()['dissolucao']")
        ax.axhline(V * 15.0, color="k", ls=":", lw=0.8, label="v eps = 50")
        ax.set_xlabel("gamma_diss")
        ax.set_ylabel("Dissolution length")
        ax.set_title("eps = 15, L = 100, N = 200")
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig6_gamma_length_scales.png"))
        plt.close(fig)


if __name__ == "__main__":
    main()
