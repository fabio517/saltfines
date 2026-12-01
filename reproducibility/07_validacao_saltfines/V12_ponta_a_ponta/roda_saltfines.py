# -*- coding: utf-8 -*-
"""V12 - lado saltfines: consequencias ponta a ponta dos conjuntos calibrados (S0 armazenado contra S1, S1g, S2,
um de cada vez, rodadas longas com c_w fisico).

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake simultaneos):

    export OMP_NUM_THREADS=1
    PY=python3
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V12_ponta_a_ponta
    $PY lanca_v12.py lista                 # imprime todas as rodadas (tags)
    $PY lanca_v12.py B_S1                  # uma rodada pelo tag
    bash roda_tudo.sh                      # todas, 2 por vez (nohup; pula as prontas)

Todas as rodadas partem de resultados_v3/v3_params.json (Params do caso base v3) com os overrides do conjunto
(V01_ancoras/resultados/conjuntos.json, via vcomum.conjuntos) e os do protocolo. Nenhum arquivo do pacote
saltfines, da bateria ou dos resultados armazenados e editado.

Params alterados em relacao a v3_params.json
--------------------------------------------
Conjuntos (CONJ abaixo; valores de conjuntos.json):
  S0      : nenhum (c_s 0.26, omega_0 0.13, c_g 0.16, c_w 0.08, c_e 0.015, gamma_diss 0.042)
  S1      : c_s 0.14866117705079387, omega_0 0.06513405589264168, c_g 0.026302484367808097
  S1g     : c_s, omega_0 de S1; c_g 0.048649227736172106
  S2      : S1 + c_w 0.0015587918200960975
  S3      : S2 + c_e 0.0011719917970174425, gamma_diss 0.042 mantido (leitura do autor, 09/10/2026:
            00_mapas/DECISAO_AUTOR_gamma_diss.md; deixa de ser experimental). Revisao r3: S3 redefinida; as rodadas
            B_S3 da r1/r2 (gamma_diss 1) foram renomeadas B_S3A, sem alterar o conteudo.
  S3A     : S2 + c_e 0.0011719917970174425, gamma_diss 1.0   (SENSIBILIDADE: antiga S3, leitura A de V06; nao e o modelo
            pretendido pelo autor)
  S3cemin, S3cemax : S3 com c_e nos extremos de banda_c_e de V01 (0.0011631609394553433; 0.001554756254666376), para a
            parcela de c_e da banda de fechamento (revisao r3)
  S3g, S3cwlo, S3cwhi : S3 com c_g = 0.048649227736172106; c_w = 0.94 c_w,ef; c_w = 1.06 c_w,aq (as mesmas variacoes de S2g,
            S2cwlo, S2cwhi), para a banda de fechamento centrada em S3 (revisao r3)
  so_cs   : so c_s e omega_0 de S1 (demais S0)
  so_cg1  : so c_g = 0.026302484367808097
  so_cg2  : so c_g = 0.048649227736172106
  so_cw   : so c_w = 0.0015587918200960975
  so_ce   : so c_e = 0.0011719917970174425 (gamma_diss 0.042 mantido; leitura do autor). O valor de c_e e o da S3 redefinida
            (V01 conjuntos.json), igual ao ja rodado na r1: as rodadas B_so_ce e A_so_ce_N* nao foram refeitas na r3.
  so_ceA  : c_e = 0.0011719917970174425 e gamma_diss = 1.0 (SENSIBILIDADE, leitura A de V06)
  S2g     : S2 com c_g = 0.048649227736172106 (banda de c_g sobre S2)
  S2cwlo  : S2 com c_w = 0.94 c_w,ef = 0.94 x 0.00137465968673492 (V07) = 0.0012921801055308248
  S2cwhi  : S2 com c_w = 1.06 c_w,aq = 1.06 x 0.0015587918200960975 = 0.0016523193293018634
  cw02    : so c_w = 0.02 ; cw005: so c_w = 0.005 (demais S0)
Protocolos:
  v3      : mesh_cells 800, dt_max 0.02 (os do v3_params.json); m.advance_to_pvi nas amostras 0.02 k (k = 1..17),
            0.35 (como o historico armazenado) e depois 0.36, 0.38, 0.40, 0.42 (chegada do CO2 em x = L)
  malha   : mesh_cells = N, dt_max = 20/N (protocolo de m4_confere_conv_study.py); amostras 0.02 k ate PVI 0.30
  longa   : mesh_cells = N (400 ou 800), dt_max = 0.1 (Params); marcha propria m.step(min(m.dt_next, teto(t), resto))
            com teto 0.02 ate PVI 0.5 e teto_L (0.1, ou 0.05 na repeticao) depois; amostras a cada 0.02 PVI ate 0.5 e a
            cada 0.1 PVI ate PVI 10 (t = 300). O fechamento de cada amostra repete a regra de Model.advance_to
            (resto <= 1.05 dt: um passo; resto < 2 dt: meio resto). n_cuts registrado (cortes sao permitidos).

Patches de tempo de execucao
----------------------------
  Nenhum P1 (inlet/initial padrao: C = 1 na entrada, Y = omega_0, N = sigma_ai e C = 0 iniciais) e nenhum P2
  (sem set_state). build_model(p) sem argumentos extras.
  `m.step` da INSTANCIA e envolvido por uma funcao que, depois de cada passo aceito, le S_l (x_dry pelos tres
  criterios) e integra o fluxo de CO2 em x = L com a forma de harness_saltfines.Probe (u F_C ds(2), estado novo,
  mesma regra do Model). Isso nao altera o modelo nem a sequencia de passos.

Saidas (resultados/saltfines/<tag>.npz e <tag>.json)
  npz : x; perfis (n_amostras, n_celulas) de CAMPOS; pvi, t das amostras; registro por passo p_t, p_dt, p_xd30,
        p_xd04, p_xd0, p_FCL (fluxo de CO2 em x = L), p_cuts
  json: tag, conjunto, protocolo, overrides, Params completos, amostras (observables, balance_errors, x_dry nos tres
        criterios, n_steps, n_cuts), n_steps, n_cuts, tempo_s, patches
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
SAIDA = os.path.join(AQUI, "resultados", "saltfines")
V3_PARAMS = vc.V3_DIR + "/v3_params.json"
CAMPOS = ("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N", "S_l", "S_g", "phi", "kappa", "lam_t",
          "psi_l", "f", "chi", "w_g", "z")
PATCHES = ["nenhum P1/P2; m.step da instancia envolvido para registro por passo (x_dry e fluxo de CO2 em x = L)"]

CE_BANDA = tuple(json.load(open(vc.CONJUNTOS_JSON))["conjuntos"]["S3"]["banda_c_e"][k] for k in ("min", "max"))
C_W_EF_V07 = 0.00137465968673492          # V07_celula0D/resultados/phreeqc_derivados.json (B3/c_w_ef)


def _ov(nome):
    return dict(vc.conjuntos(nome)["overrides"])


def conjunto(nome):
    """overrides (relativos ao v3_params.json) e rotulo experimental."""
    S1, S1g, S2, S3, S3A = _ov("S1"), _ov("S1g"), _ov("S2"), _ov("S3"), _ov("S3A")
    tab = {
        "S0": {}, "S1": S1, "S1g": S1g, "S2": S2, "S3": S3, "S3A": S3A,
        "so_cs": {"c_s": S1["c_s"], "omega_0": S1["omega_0"]},
        "so_cg1": {"c_g": S1["c_g"]},
        "so_cg2": {"c_g": S1g["c_g"]},
        "so_cw": {"c_w": S2["c_w"]},
        "so_ce": {"c_e": S3["c_e"]},
        "so_ceA": {"c_e": S3A["c_e"], "gamma_diss": S3A["gamma_diss"]},
        "S3cemin": dict(S3, c_e=CE_BANDA[0]),
        "S3cemax": dict(S3, c_e=CE_BANDA[1]),
        "S3g": dict(S3, c_g=S1g["c_g"]),
        "S3cwlo": dict(S3, c_w=0.94 * C_W_EF_V07),
        "S3cwhi": dict(S3, c_w=1.06 * S2["c_w"]),
        "S2g": dict(S2, c_g=S1g["c_g"]),
        "S2cwlo": dict(S2, c_w=0.94 * C_W_EF_V07),
        "S2cwhi": dict(S2, c_w=1.06 * S2["c_w"]),
        "cw02": {"c_w": 0.02},
        "cw005": {"c_w": 0.005},
    }
    exp = nome in ("S3A", "so_ceA")          # sensibilidades rotuladas (a S3 redefinida nao e experimental)
    return tab[nome], exp


def catalogo():
    """tag -> (conjunto, protocolo, N, teto_L)"""
    cat = {}
    for c in ("S0", "S1", "S1g", "so_cs", "so_cg1", "so_cg2", "so_cw", "so_ce", "S2", "S2g", "S2cwlo", "S2cwhi",
              "S3", "S3A", "so_ceA", "S3cemin", "S3cemax", "S3g", "S3cwlo", "S3cwhi"):
        cat[f"B_{c}"] = (c, "v3", 800, None)
    for c in ("S0", "S1", "S1g", "so_cs", "so_cg1", "so_cg2", "so_cw", "so_ce"):
        for N in (1000, 2000):
            cat[f"A_{c}_N{N}"] = (c, "malha", N, None)
    for N in (500, 1000, 2000):                                  # revisao r3: S3 redefinida, serie de malha ate PVI 0.30
        cat[f"A_S3_N{N}"] = ("S3", "malha", N, None)
    for c in ("S0", "S1", "S1g"):
        cat[f"A_{c}_N500"] = (c, "malha", 500, None)
    for c in ("S0", "S2", "cw02", "cw005"):
        cat[f"L_{c}_N400"] = (c, "longa", 400, 0.1)
    cat["L_S2_N400_teto0.05"] = ("S2", "longa", 400, 0.05)
    for c in ("S2g", "S2cwlo", "S2cwhi"):                       # revisao r2: banda de skin com a zona seca formada (PVI 10)
        cat[f"L_{c}_N400"] = (c, "longa", 400, 0.1)
    cat["L_cw02_N800"] = ("cw02", "longa", 800, 0.1)
    cat["L_S1_N400_pvi0.5"] = ("S1", "longa", 400, 0.1)        # acrescimo: S1 na malha de 400 para a equivalencia de tempo
    return cat


def params_base(extra):
    from saltfines import Params
    P = json.load(open(V3_PARAMS))
    P.update(extra)
    return Params.legado(**P)


def ja_feito(tag):
    if os.path.exists(os.path.join(SAIDA, tag + ".npz")) and os.path.exists(os.path.join(SAIDA, tag + ".json")):
        print(f"{tag}: ja existe, nada a fazer", flush=True)
        return True
    return False


def _cross_up(x, y, thr):
    """primeiro cruzamento ascendente (interpolacao linear), vetorizado; nan se nao ha."""
    i = np.nonzero((y[:-1] < thr) & (y[1:] >= thr))[0]
    if i.size == 0:
        return float("nan")
    i = int(i[0])
    return float(x[i] + (thr - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))


def x_dry3(x, S_l, dx):
    """(cruzamento S_l = 0.30, cruzamento S_l = 0.04 = 2 sl_film, face direita da ultima celula contigua com S_l <= 1e-9)"""
    nao = np.nonzero(S_l > 1e-9)[0]
    if nao.size == 0:
        x0 = float(x[-1] + dx / 2)
    elif nao[0] == 0:
        x0 = 0.0
    else:
        x0 = float(x[nao[0] - 1] + dx / 2)
    return _cross_up(x, S_l, 0.30), _cross_up(x, S_l, 0.04), x0


def roda(tag):
    import firedrake as fd
    from harness_saltfines import build_model, snapshot, Probe

    conj, prot, N, tetoL = catalogo()[tag]
    if ja_feito(tag):
        return
    ov, exp = conjunto(conj)
    extra = dict(ov)
    if prot == "v3":
        alvos = [0.02 * k for k in range(1, 18)] + [0.35, 0.36, 0.38, 0.40, 0.42]
    elif prot == "malha":
        extra.update(mesh_cells=N, dt_max=20.0 / N)
        alvos = [0.02 * k for k in range(1, 16)]
    else:
        extra.update(mesh_cells=N, dt_max=0.1)
        pvi_fim = 0.5 if tag.endswith("pvi0.5") else 10.0
        alvos = [0.02 * k for k in range(1, 26)]
        if pvi_fim > 0.5:
            alvos += [0.1 * k for k in range(6, int(round(pvi_fim / 0.1)) + 1)]
    p = params_base(extra)
    t0 = time.time()
    m = build_model(p)
    pr = Probe(m)                     # so a forma de C e usada (u F_C ds(2))
    forma_C = pr.forms["C"]
    xo = m.x[m.order]
    dx = float(p.dx)
    reg = {k: [] for k in ("p_t", "p_dt", "p_xd30", "p_xd04", "p_xd0", "p_FCL", "p_cuts")}
    orig = m.step

    def passo(dt=None):
        got = orig(dt)
        S_l = m.field("S_l")[m.order]
        a, b, c = x_dry3(xo, S_l, dx)
        reg["p_t"].append(float(m.t)); reg["p_dt"].append(float(got))
        reg["p_xd30"].append(a); reg["p_xd04"].append(b); reg["p_xd0"].append(c)
        reg["p_FCL"].append(float(fd.assemble(forma_C)))
        reg["p_cuts"].append(int(m.n_cuts))
        return got

    m.step = passo
    store = {k: [] for k in CAMPOS}
    linhas = []

    def teto(t):
        return 0.02 if t * p.pvi_scale < 0.5 - 1e-12 else tetoL

    for alvo in alvos:
        t_alvo = alvo / p.pvi_scale
        if prot in ("v3", "malha"):
            m.advance_to_pvi(alvo)
        else:
            eps = max(p.dt_min, 1e-12 * max(1.0, t_alvo))
            while t_alvo - m.t > eps:
                dt = min(m.dt_next, teto(m.t))
                resto = t_alvo - m.t
                if resto <= 1.05 * dt:
                    dt = resto
                elif resto < 2.0 * dt:
                    dt = 0.5 * resto
                m.step(dt)
        s = snapshot(m, extra_rates=False)
        for k in CAMPOS:
            store[k].append(np.asarray(s[k], dtype=float))
        o = m.observables()
        a, b, c = x_dry3(s["x"], s["S_l"], dx)
        lin = {"pvi": alvo, "t": float(m.t), "x_dry30": a, "x_dry04": b, "x_dry0": c,
               "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts), "tempo_s": time.time() - t0}
        lin.update({k: float(v) for k, v in o.items() if k not in ("t", "pvi")})
        linhas.append(lin)
        print(f"{tag} pvi {alvo:.3f} t {m.t:.3f} skin_k {lin['skin_k']:.4f} x_dry {a:.4f} cuts {m.n_cuts} "
              f"salt_err {lin['salt_err']:.2e} ({time.time() - t0:.0f} s)", flush=True)
    m.step = orig
    arrs = {"x": xo}
    for k in CAMPOS:
        arrs[k] = np.vstack(store[k])
    arrs["pvi"] = np.array([l["pvi"] for l in linhas])
    arrs["t"] = np.array([l["t"] for l in linhas])
    for k, v in reg.items():
        arrs[k] = np.array(v)
    os.makedirs(SAIDA, exist_ok=True)
    np.savez_compressed(os.path.join(SAIDA, tag + ".npz"), **arrs)
    meta = {"tag": tag, "conjunto": conj, "experimental": exp, "protocolo": prot, "N": N, "teto_L": tetoL,
            "overrides": extra, "amostras": linhas, "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts),
            "tempo_s": time.time() - t0, "patches": PATCHES,
            "params": {k: getattr(p, k) for k in p.__dataclass_fields__}}
    json.dump(meta, open(os.path.join(SAIDA, tag + ".json"), "w"), indent=1)
    print(f"{tag}: concluido, {m.n_steps} passos, {m.n_cuts} cortes, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    if sys.argv[1] == "lista":
        for k, v in catalogo().items():
            print(k, *v)
    else:
        for tag in sys.argv[1:]:
            roda(tag)
