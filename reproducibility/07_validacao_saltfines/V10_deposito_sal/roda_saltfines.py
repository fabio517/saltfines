# -*- coding: utf-8 -*-
"""V10 - lado saltfines: deposito de sal na zona seca com salmoura movel.

Uso (sempre com OMP_NUM_THREADS=1; no maximo 2 processos Firedrake simultaneos):

    export OMP_NUM_THREADS=1
    PY=python3
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V10_deposito_sal
    $PY roda_saltfines.py a  S1  1000        # serie (a): conjunto, numero de celulas
    $PY roda_saltfines.py b  S1g             # serie (b): 800 celulas, ate PVI 0.35
    $PY roda_saltfines.py c  S0  0.05  5     # serie (c): conjunto, tau_salt, divisor (dx = l_cry/div)
    $PY roda_saltfines.py d  S0  1600        # serie (d): celula 0 passo a passo (PVI 0.10)
    $PY roda_saltfines.py e  S0              # serie (e): celula 0 como reator autonomo (varredura de dx e dt)
    $PY roda_saltfines.py f  S1  1000        # serie (f): controle com phi constante (c_e = 0, sigma_ai = 0)
    $PY roda_saltfines.py g1 S1  1000        # serie (g1): controle so com c_e = 0 (finos ativos)
    $PY roda_saltfines.py g2 S1  1000        # serie (g2): controle so com sigma_ai = 0 (dissolucao mineral ativa)
    $PY roda_saltfines.py trunc              # conferencia do truncamento L = 6 contra L = 12
    bash roda_tudo.sh                        # todas as rodadas, 2 processos por vez (nohup)

Todas as rodadas partem de resultados_v3/v3_params.json (Params do caso base v3) com as
sobrescritas abaixo; os conjuntos S0, S1, S1g vem de V01_ancoras/resultados/conjuntos.json
(vcomum.conjuntos). Nenhum arquivo do pacote saltfines, da bateria ou dos resultados
armazenados e editado.

Params alterados em relacao a v3_params.json
--------------------------------------------
  conjunto S0   : nenhum (c_s 0.26, omega_0 0.13, c_g 0.16)
  conjunto S1   : c_s 0.14866117705079387, omega_0 0.06513405589264168, c_g 0.026302484367808097
  conjunto S1g  : c_s e omega_0 de S1, c_g 0.048649227736172106
  serie a       : mesh_cells = N (500, 1000, 2000); dt_max = 20/N; domain_length = 100
                  (protocolo de 00_mapas/existentes/m4_confere_conv_study.py)
  serie b       : mesh_cells = 800, dt_max = 0.02 (os do v3_params.json), sem outra mudanca
  serie c       : domain_length = 6; tau_salt = tau; tau_strand = 0.25 tau; mesh_cells = 6/dx
                  com dx = l_cry/div, l_cry = u tau/phi0; dt_max = dx/5; dt_init = min(0.005, dt_max)
  serie d       : mesh_cells = N (400, 800, 1600); dt_max = 0.02; domain_length = 100
  serie e       : mesh_cells = 2, domain_length = 2 dx (dx de 0.5 a 0.015625), dt_init = dt_max = dt fixo (0.02 a 0.00125)
  serie f       : como a serie a (mesh_cells = N, dt_max = 20/N) com c_e = 0 (sem dissolucao mineral: M = D = 0)
                  e sigma_ai = 0 (sem finos: N = P = Sf = 0 e sem menisco); phi = phi0 em todo o dominio fora da zona
                  seca. Controle acrescentado na revisao r1 (auditoria_r1.md, pontos 5.1 e 5.2); so Params, nenhum patch.
  serie g1, g2  : como a serie f, mas desligando so c_e (g1) ou so sigma_ai (g2), para separar a origem da variacao de phi
  trunc         : serie c com tau = 0.2, div = 5, em L = 6 (45 celulas) e L = 12 (90 celulas)

Patches de tempo de execucao
----------------------------
  Nenhum P1 (inlet/initial padrao: C = 1 na entrada, Y = omega_0 e C = 0 iniciais) e nenhum P2
  (sem set_state). build_model() e usado sem argumentos extras.
  Registro passo a passo (serie d): `m.step` da INSTANCIA e envolvido por uma funcao que le
  o estado depois de cada passo (receita da secao 3.d de M1); isso nao altera o modelo.

Amostragem (protocolo do v3): as series a, b e d avancam com m.advance_to_pvi(0.02 k); a serie c
com m.advance_to(0.6 k) (t = 9 equivale a PVI 0.30 do caso L = 100). O controlador de dt
recomeca a rampa a cada amostra (efeito medido em M4, secao 7, item 1).

Saidas (resultados/saltfines/<tag>.npz e <tag>.json)
  npz: x, pvi, t e, para cada campo, matriz (n_amostras, n_celulas) dos perfis;
  json: Params completos, amostras (pvi, t, x_dry, salt_err), n_steps, n_cuts, tempo.
Serie d acrescenta <tag>_passos.npz com o historico passo a passo das celulas 0 a 10.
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
from harness_saltfines import build_model, snapshot, cell_values  # noqa: E402
from comum import vcomum as vc  # noqa: E402
from saltfines import Params  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
SAIDA = os.path.join(AQUI, "resultados", "saltfines")
V3_PARAMS = vc.V3_DIR + "/v3_params.json"
CAMPOS = ("S_l", "S_g", "Y", "A", "Sa", "phi", "C", "psi_l", "psi_salt", "f", "z", "chi", "w_g", "omega")
PATCHES = []          # nenhum P1 / P2


def cross(x, y, thr, rising=True):
    """Cruzamento linear de thr (mesma funcao de 00_mapas/existentes/m4_extrai_v3.py)."""
    for i in range(len(y) - 1):
        if (rising and y[i] < thr <= y[i + 1]) or ((not rising) and y[i] >= thr > y[i + 1]):
            return float(x[i] + (thr - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))
    return float("nan")


def params_base(conj, **extra):
    P = json.load(open(V3_PARAMS))
    P.update(vc.conjuntos(conj)["overrides"])
    P.update(extra)
    return Params.legado(**P)


def amostra(m, store):
    s = snapshot(m, extra_rates=False)
    store["x"] = s["x"]
    for k in CAMPOS:
        store.setdefault(k, []).append(np.asarray(s[k], dtype=float))
    return s


def fecha(m, store, linhas, meta, tag, t0):
    arrs = {"x": store["x"]}
    for k in CAMPOS:
        arrs[k] = np.vstack(store[k])
    arrs["pvi"] = np.array([l["pvi"] for l in linhas])
    arrs["t"] = np.array([l["t"] for l in linhas])
    os.makedirs(SAIDA, exist_ok=True)
    np.savez_compressed(os.path.join(SAIDA, tag + ".npz"), **arrs)
    meta = dict(meta)
    meta.update({"amostras": linhas, "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts),
                 "tempo_s": time.time() - t0, "patches": PATCHES,
                 "params": {k: getattr(m.p, k) for k in m.p.__dataclass_fields__}})
    json.dump(meta, open(os.path.join(SAIDA, tag + ".json"), "w"), indent=1)
    print(f"{tag}: {meta['n_steps']} passos, {meta['n_cuts']} cortes, {meta['tempo_s']:.0f} s, "
          f"x_dry final {linhas[-1]['x_dry']:.4f}, salt_err {linhas[-1]['salt_err']:.2e}", flush=True)


def ja_feito(tag):
    """Rodada concluida (npz gravado): nao refaz; apague resultados/saltfines/<tag>.* para repetir."""
    if os.path.exists(os.path.join(SAIDA, tag + ".npz")) and os.path.exists(os.path.join(SAIDA, tag + ".json")):
        print(f"{tag}: ja existe, nada a fazer", flush=True)
        return True
    return False


def corre_pvi(p, tag, pvi_fim, meta, passos=None):
    """Serie a/b/d: amostras a cada 0.02 PVI ate pvi_fim."""
    if ja_feito(tag):
        return None
    t0 = time.time()
    m = build_model(p)
    store, linhas = {}, []
    k_fim = int(np.floor(pvi_fim / 0.02 + 1e-9))
    alvos = [0.02 * k for k in range(1, k_fim + 1)]
    if pvi_fim - alvos[-1] > 1e-9:          # o historico do v3 termina em PVI 0.35 (nao multiplo de 0.02)
        alvos.append(pvi_fim)
    for alvo in alvos:
        m.advance_to_pvi(alvo)
        s = amostra(m, store)
        be = m.balance_errors()
        linhas.append({"pvi": alvo, "t": float(m.t), "x_dry": cross(s["x"], s["S_l"], 0.30, True),
                       "salt_err": float(be["salt_err"]), "water_err": float(be["water_err"]),
                       "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts)})
    fecha(m, store, linhas, meta, tag, t0)
    return m


def serie_a(conj, N):
    p = params_base(conj, mesh_cells=N, dt_max=20.0 / N)
    corre_pvi(p, f"a_{conj}_N{N}", 0.30, {"serie": "a", "conjunto": conj, "N": N, "dt_max": 20.0 / N})


def serie_f(conj, N, variante="f"):
    """Controles da revisao r1: protocolo da serie (a) com a variacao de phi desligada (f), so a dissolucao mineral
    desligada (g1) ou so os finos desligados (g2). Apenas Params; nenhum patch P1/P2."""
    extra = {"f": {"c_e": 0.0, "sigma_ai": 0.0}, "g1": {"c_e": 0.0}, "g2": {"sigma_ai": 0.0}}[variante]
    p = params_base(conj, mesh_cells=N, dt_max=20.0 / N, **extra)
    corre_pvi(p, f"{variante}_{conj}_N{N}", 0.30, {"serie": variante, "conjunto": conj, "N": N, "dt_max": 20.0 / N, "extra": extra})


def serie_b(conj):
    p = params_base(conj)                      # 800 celulas, dt_max 0.02 (v3_params.json)
    corre_pvi(p, f"b_{conj}_N800", 0.35, {"serie": "b", "conjunto": conj, "N": 800, "dt_max": p.dt_max})


def serie_c(conj, tau, div, L=6.0, tag=None, t_fim=9.0):
    base = params_base(conj)
    l_cry = base.u_darcy * tau / base.porosidade
    dx = l_cry / div
    N = int(round(L / dx))
    assert abs(N * dx - L) < 1e-9 * L, (N, dx, L)
    dt_max = dx / 5.0
    p = params_base(conj, domain_length=L, mesh_cells=N, tau_salt=tau, tau_strand=0.25 * tau,
                    dt_max=dt_max, dt_init=min(0.005, dt_max))
    tag = tag or f"c_{conj}_tau{tau:g}_div{div}"
    if ja_feito(tag):
        return None
    t0 = time.time()
    m = build_model(p)
    store, linhas = {}, []
    for k in range(1, int(round(t_fim / 0.6)) + 1):
        m.advance_to(0.6 * k)
        s = amostra(m, store)
        be = m.balance_errors()
        linhas.append({"pvi": 0.6 * k / 30.0, "t": float(m.t), "x_dry": cross(s["x"], s["S_l"], 0.30, True),
                       "salt_err": float(be["salt_err"]), "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts)})
    fecha(m, store, linhas, {"serie": "c", "conjunto": conj, "tau_salt": tau, "tau_strand": 0.25 * tau,
                             "div": div, "l_cry": l_cry, "dx": dx, "N": N, "L": L, "dt_max": dt_max}, tag, t0)
    return m


def serie_d(conj, N, pvi_fim=0.10):
    """Celula 0 passo a passo: Y, S_l, A, Sa, C, psi_l, psi_salt das celulas 0..10."""
    p = params_base(conj, mesh_cells=N)        # dt_max = 0.02 (v3_params.json)
    tag = f"d_{conj}_N{N}"
    if ja_feito(tag):
        return
    t0 = time.time()
    m = build_model(p)
    K = 11
    hist = {k: [] for k in ("t", "dt", "Y", "A", "Sa", "S_l", "C", "psi_l", "psi_salt", "phi")}
    orig = m.step

    def passo(dt=None):
        got = orig(dt)
        hist["t"].append(float(m.t))
        hist["dt"].append(float(got))
        ordem = m.order
        for nome in ("Y", "A", "Sa", "C"):
            hist[nome].append(np.array(m.field(nome)[ordem][:K], dtype=float))
        hist["S_l"].append(np.array(m.field("S_l")[ordem][:K], dtype=float))
        hist["phi"].append(np.array(m.field("phi")[ordem][:K], dtype=float))
        hist["psi_l"].append(cell_values(m, m.state.psi_l)[:K])
        hist["psi_salt"].append(cell_values(m, m.state.psi_salt)[:K])
        return got

    m.step = passo
    store, linhas = {}, []
    for k in range(1, int(round(pvi_fim / 0.02)) + 1):
        m.advance_to_pvi(0.02 * k)
        s = amostra(m, store)
        be = m.balance_errors()
        linhas.append({"pvi": 0.02 * k, "t": float(m.t), "x_dry": cross(s["x"], s["S_l"], 0.30, True),
                       "salt_err": float(be["salt_err"]), "water_err": float(be["water_err"]),
                       "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts)})
    m.step = orig
    fecha(m, store, linhas, {"serie": "d", "conjunto": conj, "N": N, "dt_max": p.dt_max}, tag, t0)
    arr = {k: np.array(v) for k, v in hist.items()}
    arr["x"] = (np.arange(K) + 0.5) * p.dx
    np.savez_compressed(os.path.join(SAIDA, tag + "_passos.npz"), **arr)


def serie_e(conj):
    """Celula 0 como reator autonomo: 2 celulas de largura dx (a celula 0 so depende de si mesma, M1 3.e), dt fixo.
    Varre dx e dt para separar o erro de passo de tempo da dependencia de dx. Inclui a conferencia de autonomia
    (mesmo protocolo de amostragem e rampa de dt da serie d, 2 celulas contra 800 e 1600)."""
    from harness_saltfines import fixed_dt_params, run_fixed
    tag = f"e_{conj}"
    caminho = os.path.join(SAIDA, tag + ".json")
    if os.path.exists(caminho):
        print(f"{tag}: ja existe, nada a fazer", flush=True)
        return
    t0 = time.time()

    def estado0(m):
        o = m.order
        d = {n: float(m.field(n)[o][0]) for n in ("Y", "A", "Sa", "S_l", "phi")}
        d["psi_l"] = float(cell_values(m, m.state.psi_l)[0])
        return d

    linhas = []
    for dx in (0.5, 0.125, 0.0625, 0.03125, 0.015625):
        for dt in (0.02, 0.01, 0.005, 0.0025, 0.00125):
            p = fixed_dt_params(params_base(conj, domain_length=2 * dx, mesh_cells=2), dt)
            m = build_model(p)
            t_fim = 1.0 + 3.0 * dx
            n = int(round(t_fim / dt))
            imm = None
            def reg(mm, got):
                nonlocal imm
                if imm is None:
                    e = estado0(mm)
                    if e["psi_l"] < 1e-9:
                        imm = dict(e, t=float(mm.t), I=e["phi"] * (e["Y"] + e["A"]) + e["Sa"])
            run_fixed(m, n, dt, on_step=reg)
            fim = estado0(m)
            linhas.append({"dx": dx, "dt": dt, "n_steps": n, "n_cuts": int(m.n_cuts), "t_fim": float(m.t), "Sa0_final": fim["Sa"],
                           "A_final": fim["A"], "Y_final": fim["Y"], "phi_final": fim["phi"],
                           "I_final": fim["phi"] * (fim["Y"] + fim["A"]) + fim["Sa"],      # inventario: limite de Sa(0) quando Y + A terminam de precipitar (r1)
                           "t_imovel": imm["t"] if imm else None, "S_l_imovel": imm["S_l"] if imm else None,
                           "omega_imovel": (imm["Y"] / imm["S_l"]) if imm else None, "I_imovel": imm["I"] if imm else None,
                           "Y_imovel": imm["Y"] if imm else None, "A_imovel": imm["A"] if imm else None})
            print(f"{tag} dx={dx} dt={dt}: Sa0 {fim['Sa']:.8f}, cortes {m.n_cuts}", flush=True)
    # autonomia: protocolo da serie d (rampa de dt a partir de dt_init, amostras a cada 0.6 em t)
    aut = []
    for dx in (0.125, 0.0625):
        p = params_base(conj, domain_length=2 * dx, mesh_cells=2)
        m = build_model(p)
        for k in range(1, 6):
            m.advance_to(0.6 * k)
        f = estado0(m)
        aut.append({"dx": dx, "t": float(m.t), "n_steps": int(m.n_steps), "n_cuts": int(m.n_cuts), **f})
    json.dump({"conjunto": conj, "linhas": linhas, "autonomia": aut, "tempo_s": time.time() - t0, "patches": PATCHES,
               "params": {k: getattr(params_base(conj), k) for k in params_base(conj).__dataclass_fields__}},
              open(caminho, "w"), indent=1)
    print(f"{tag}: concluido em {time.time() - t0:.0f} s", flush=True)


def trunc():
    """Truncamento: mesma discretizacao (dx = 0.1333, dt_max = 0.0267) em L = 6 e L = 12."""
    tau, div, conj = 0.2, 5, "S0"
    resultados = {}
    campos = {}
    for L in (6.0, 12.0):
        m = serie_c(conj, tau, div, L=L, tag=f"trunc_L{L:g}")
        if m is None:
            return
        campos[L] = np.array([np.asarray(m.Z.subfunctions[i].dat.data_ro)[m.order] for i in range(9)])
    n = campos[6.0].shape[1]
    dif = np.abs(campos[6.0] - campos[12.0][:, :n])
    resultados = {"max_abs_dif_por_campo": {nm: float(dif[i].max()) for i, nm in
                                            enumerate(("C", "Y", "A", "M", "P", "Sa", "Sf", "D", "N"))},
                  "max_abs_dif": float(dif.max()), "n_celulas_comparadas": int(n)}
    json.dump(resultados, open(os.path.join(SAIDA, "trunc_dif.json"), "w"), indent=1)
    print("truncamento: max |dZ| =", resultados["max_abs_dif"], flush=True)


if __name__ == "__main__":
    modo = sys.argv[1]
    if modo == "a":
        serie_a(sys.argv[2], int(sys.argv[3]))
    elif modo == "b":
        serie_b(sys.argv[2])
    elif modo == "c":
        serie_c(sys.argv[2], float(sys.argv[3]), int(sys.argv[4]))
    elif modo == "d":
        serie_d(sys.argv[2], int(sys.argv[3]))
    elif modo == "e":
        serie_e(sys.argv[2])
    elif modo in ("f", "g1", "g2"):
        serie_f(sys.argv[2], int(sys.argv[3]), modo)
    elif modo == "trunc":
        trunc()
    else:
        raise SystemExit(__doc__)
