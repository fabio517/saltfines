# -*- coding: utf-8 -*-
"""V07 - metricas, criterios de aceitacao, veredito e figuras (le resultados/series e phreeqc_derivados.json).

Uso (depois de roda_phreeqc.py e roda_saltfines.py):
    cd $SALTFINES_REPRO_ROOT/07_validacao_saltfines/V07_celula0D
    python3 compara.py

Saidas: resultados/saltfines_metricas.csv/.json (uma linha por rodada), resultados/comparacao_*.csv/.json,
resultados/veredito.json (vc.veredito), figuras/*.png (200 dpi, fundo branco, rotulos em ingles).
Sem Firedrake. Definicoes exatas das metricas por rodada: metricas.py.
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
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
from comum import vcomum as vc  # noqa: E402
import casos as CS  # noqa: E402
import metricas as MT  # noqa: E402

TESTE = "V07"
RES = CS.RES
FIG = os.path.join(AQUI, "figuras")
M_H2O, M_CO2 = 0.01801528, 0.0440095


def r_(k):
    return CS.PHI0


def tabela_metricas():
    out = []
    for c in CS.lista_casos():
        if not os.path.exists(os.path.join(MT.SERIES, c["id"] + ".json")):
            continue
        meta, D = MT.carrega(c["id"])
        if not meta["completo"]:
            continue
        out.append(MT.metricas(c, meta, D))
    return out


def tabela_extra():
    """Rodadas do controle de alinhamento (dt0 = t_seca,est/1000.7), se existirem."""
    out = []
    for c in CS.lista_extra():
        if not os.path.exists(os.path.join(MT.SERIES, c["id"] + ".json")):
            continue
        meta, D = MT.carrega(c["id"])
        if not meta["completo"]:
            continue
        out.append(MT.metricas(c, meta, D))
    return out


def fV_estrela_halita(tabela, sim):
    """f*_V do PHREEQC por extrapolacao linear da halita (dois primeiros pontos com halita) ate halita = 0, no bloco `sim` de B1 (2: sem CO2; 3: com CO2).
    Nao depende da interpolacao do cruzamento de SI(halita) = 0 (auditoria r3, menor 2)."""
    a = [r for r in tabela if int(r["sim"]) == sim and r["state"] == "react"]
    v0 = a[0]["vol_L"]
    hal = np.array([r["hal_mol"] for r in a])
    fV = np.array([1.0 - r["vol_L"] / v0 for r in a])
    pos = np.where(hal > 1e-9)[0]
    p1, p2 = pos[0], pos[1]
    sl = (hal[p2] - hal[p1]) / (fV[p2] - fV[p1])
    return float(fV[p1] - hal[p1] / sl)


def tabela_eps():
    """Rodadas curtas da varredura em eps (roda_onset_eps.py; resultados/onset_eps/*.json), se existirem."""
    d = os.path.join(RES, "onset_eps")
    out = []
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            if f.endswith(".json"):
                out.append(json.load(open(os.path.join(d, f))))
    return out


def solver_resumo():
    """resultados/solver_tight/resumo.json (analisa_solver_tight.py: repeticoes com o Newton apertado, patch P3), se existir."""
    f = os.path.join(RES, "solver_tight", "resumo.json")
    return json.load(open(f)) if os.path.exists(f) else None


def sel(M, **kw):
    r = [m for m in M if all(m.get(k) == v for k, v in kw.items())]
    return r


def um(M, **kw):
    r = sel(M, **kw)
    return r[0] if r else None


def finest(M, conj, cgt, omt, cwn, tau):
    """Rodada de menor dt disponivel para a combinacao."""
    r = sel(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=tau)
    return min(r, key=lambda m: m["dt"]) if r else None


def pior(M, chave, f=max):
    cand = [m for m in M if m.get(chave) is not None and not (isinstance(m[chave], float) and math.isnan(m[chave]))]
    if not cand:
        return None, None
    m = f(cand, key=lambda x: x[chave])
    return m[chave], m["id"]


def slope_loglog(x, y):
    x, y = np.array(x, float), np.array(y, float)
    if np.any(y <= 0):
        return float("nan")
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


def ordem(a0, a1, a2):
    d1, d2 = a0 - a1, a1 - a2
    if d1 == 0 or d2 == 0 or d1 / d2 <= 0:
        return float("nan")
    return float(math.log2(d1 / d2))


def main():
    os.makedirs(FIG, exist_ok=True)
    der = json.load(open(os.path.join(RES, "phreeqc_derivados.json")))["dados"]
    M = tabela_metricas()
    vc.grava(TESTE, "saltfines_metricas", M, patches=["P2 set_state(residual_brine_state(omega_r))"])
    print(len(M), "rodadas completas de", len(CS.lista_casos()))
    vc.limpa_veredito(TESTE)
    V = lambda *a, **k: vc.veredito(TESTE, *a, **k)            # noqa: E731
    falhas = [c["id"] for c in CS.lista_casos() if not os.path.exists(os.path.join(MT.SERIES, c["id"] + ".json"))]
    com_corte = [m["id"] for m in M if m["n_cuts"] > 0]

    # ------------------------------------------------------------------ CODIGO (classe M)
    # (1) inicio da cristalizacao
    # Revisao da rodada 3 (auditoria r3, 2.1): a razao d/(|df_V/dt| dt) obedece a  razao = (1 - eps) R0(dt/tau),  com
    # eps = posicao de f* dentro do passo (0 sobre um no da grade) e R0 = K (1 + r)/(K + r), r = dt/tau, K = a/(a - c_s (1 - c_w)):
    # o passo que contem f* avanca (1 - eps) Delta f_V sem cristal e a cristalizacao dentro do passo (Euler implicito) o multiplica por R0.
    # A razao excede 1 sempre que eps < 1 - 1/R0, sobre a grade ou fora dela. A dicotomia 'sobre a grade / fora da grade' das rodadas
    # 2 e 3 do LEIAME era uma amostra de eps (S0: eps = 0; S1: eps de 0,39 a 0,89).
    rat, rid = pior(M, "d_over_bound")
    exc = {}
    for nv in (0, 1, 2):
        rs = [m["d_over_bound"] - 1 for m in sel(M, nivel_dt=nv) if m.get("d_over_bound") is not None
              and m["id"].rsplit("_d", 1)[0] in [x["id"].rsplit("_d", 1)[0] for x in sel(M, nivel_dt=2)]]
        exc[nv] = max(rs) if rs else None
    on_grade = [m for m in M if m.get("d_over_bound") is not None and m["f_star_na_grade"]]
    fora_grade = [m for m in M if m.get("d_over_bound") is not None and not m["f_star_na_grade"]]
    conj_grade = sorted({m["conjunto"] for m in on_grade})
    EX = tabela_extra()
    EPtodas = tabela_eps()
    # duas rodadas curtas da varredura tiveram um corte de passo (Newton) no proprio passo do inicio: o passo nao e inteiro e a relacao
    # razao = (1 - eps) R0 nao se aplica; ficam registradas e fora das estatisticas da relacao
    EP = [e for e in EPtodas if e["cortes_nesta_rodada"] == 0]
    EPc = [e for e in EPtodas if e["cortes_nesta_rodada"] > 0]
    comR = [m for m in M if m.get("d_over_bound") is not None]
    passa = rat is not None and rat <= 1.0
    classe = "none"
    nota = f"pior rodada: {rid}"
    if not passa:
        if exc.get(2) is not None and exc.get(0) is not None and exc[2] < exc[0]:
            classe = "D"
            ecrit = [1.0 - 1.0 / m["R0_fechado"] for m in comR]
            nota += (f"; razao = (1 - eps) R0(dt/tau), R0 = K (1 + dt/tau)/(K + dt/tau) (verificada em {len(comR)} + {len(EX)} + {len(EP)} rodadas, "
                     "linha seguinte), e a razao excede 1 sempre que eps < 1 - 1/R0, sobre a grade ou fora dela; "
                     f"{sum(m['d_over_bound'] > 1 for m in comR)} das {len(comR)} rodadas estao acima de 1 (todas as {len(on_grade)} sobre a grade, eps = 0, conjuntos: "
                     f"{', '.join(conj_grade)}; nenhuma das {len(fora_grade)} fora da grade, porque o eps delas e alto, de {min(m['eps_fstar'] for m in fora_grade):.2f} "
                     f"a {max(m['eps_fstar'] for m in fora_grade):.2f}: o limite eps < 1 - 1/R0 vale de {min(1.0 - 1.0 / m['R0_fechado'] for m in fora_grade):.3f} "
                     f"a {max(1.0 - 1.0 / m['R0_fechado'] for m in fora_grade):.3f} nelas). R0 - 1 = (K - 1) r/(K + r) e proporcional a dt/tau: "
                     f"o excesso cai com dt, mas sobre o no a razao tende a 1 por cima e nunca fica <= 1. Excesso (razao - 1) nas combinacoes com refino: "
                     f"dt0 {exc[0]:.2e}, dt0/2 {exc.get(1, float('nan')):.2e}, dt0/4 {exc[2]:.2e} (todas do S0_cg0_om0_cwdecl, sobre a grade). "
                     "O inicio esta no passo certo em todas as rodadas: a classe D rotula so o excesso, nao um erro de posicao do inicio no codigo")
        else:
            classe = "M"
    V("onset_d_fstar_code/(abs(df_V/dt) dt) maximo", rat, 1.0, 1.0, passa, classe,
      criterio="d_fstar_code <= abs(df_V/dt) dt (razao <= 1), todas as rodadas (criterio como escrito; inatingivel sobre a grade e com eps < 1 - 1/R0)",
      nota=nota, grupo="codigo")
    if fora_grade:
        w_ = max(fora_grade, key=lambda m: m["d_over_bound"])
        rr_ = [m for m in fora_grade if m["dt_sobre_tau"] <= 0.1]
        w2_ = max(rr_, key=lambda m: m["d_over_bound"]) if rr_ else None
        eps_fg = sorted({round(m["eps_fstar"], 3) for m in fora_grade})
        V("onset: razao maxima nas rodadas com f* fora da grade de passos (S1 e S1co2); REGISTRADA, amostra de eps favoravel", w_["d_over_bound"], 1.0, None,
          None, "none", criterio="registrado: nao e evidencia de aprovacao (a razao e (1 - eps) R0; ver a varredura em eps)",
          nota=(f"{len(fora_grade)} rodadas; pior: {w_['id']} (dt/tau = {w_['dt_sobre_tau']:.0f}, eps = {w_['eps_fstar']:.3f}); {sum(m['d_over_bound'] > 1 for m in fora_grade)} acima de 1 "
                f"porque o f* do S1 cai no meio ou no fim do passo (eps = {', '.join(f'{e:g}' for e in eps_fg)}); com dt/tau <= 0.1: {len(rr_)} rodadas, maximo "
                f"{w2_['d_over_bound']:.3f} ({w2_['id']}). Com eps pequeno essas mesmas rodadas falhariam (linha da varredura em eps)"),
          grupo="codigo")
    if EP:
        wmax = max(EP, key=lambda e: e["razao"])
        acima = [e for e in EP if e["razao"] > 1.0]
        pequeno = [e for e in EP if e["eps_pedido"] <= 0.05]
        refs_ = sorted({e["ref"] for e in EP})
        txt = []
        for rf_ in refs_:
            ee = sorted([e for e in EP if e["ref"] == rf_], key=lambda e: e["eps_real"])
            R0_ = ee[0]["R0_fechado"]
            txt.append(f"{rf_} (dt/tau = {ee[0]['dt_sobre_tau']:.3g}, R0 = {R0_:.4f}, eps critico 1 - 1/R0 = {1 - 1 / R0_:.4f}): razao > 1 em "
                       f"{sum(e['razao'] > 1 for e in ee)} de {len(ee)} valores de eps")
        V("onset: razao maxima nas rodadas curtas com f* fora da grade e eps pequeno (varredura em eps)", wmax["razao"], 1.0, 1.0, wmax["razao"] <= 1.0,
          "none" if wmax["razao"] <= 1.0 else "D",
          criterio="razao <= 1 (criterio como escrito) com f* fora da grade; eps de 0,001 a 0,95 e dt/tau de 0,005 a 20",
          nota=(f"{len(EP)} rodadas curtas novas sem corte de passo (Firedrake, P2, passo fixo, ate 2 passos depois do inicio; resultados/onset_eps/; mais {len(EPc)} com um corte "
                f"no proprio passo do inicio, registradas a parte), nenhuma sobre a grade; "
                f"pior: {wmax['ref']} com eps = {wmax['eps_real']:.3f} (razao {wmax['razao']:.4f}); {len(acima)} de {len(EP)} acima de 1, "
                f"{sum(e['razao'] > 1 for e in pequeno)} de {len(pequeno)} com eps <= 0,05. " + "; ".join(txt) +
                ". Falha como o criterio escrito, mesma classe D do excesso (R0 - 1 proporcional a dt/tau)"), grupo="codigo")
    # relacao exata razao = (1 - eps) R0 (consistencia do esquema; nao e validacao contra o PHREEQC)
    devs = [(m["razao_fechada_dev"], m["id"]) for m in comR] + [(m["razao_fechada_dev"], m["id"]) for m in EX if m.get("razao_fechada_dev") is not None] + \
           [(abs(e["razao"] / e["razao_fechada"] - 1.0), e["ref"] + f"@eps={e['eps_real']:.3g}") for e in EP]
    if devs:
        dmax, did = max(devs)
        V("onset: razao medida contra (1 - eps) R0(dt/tau), R0 = K (1 + r)/(K + r), desvio relativo maximo", float(dmax), 0.0, 1e-6, dmax <= 1e-6,
          "none" if dmax <= 1e-6 else "M", criterio="<= 1e-6 (limite fixado pelo executor depois de ver os dados; o resultado esta ao nivel do snes_rtol = 1e-9)",
          nota=(f"{len(comR)} rodadas do conjunto principal + {len([m for m in EX if m.get('razao_fechada_dev') is not None])} do controle de alinhamento + {len(EP)} da varredura; "
                f"pior: {did}. Deducao: no passo do inicio Psi_novo = Psi_sem_cristal/(1 + r/K), com Psi_sem_cristal proporcional a (1 - eps) Delta f_V; K = a/(a - c_s (1 - c_w)) "
                "e o limite de equilibrio dentro do passo. Identidade do esquema (flash linear por partes), nao validacao contra o PHREEQC"), grupo="identidade")
    todasR = [m["razao_sobre_K"] for m in comR] + [m["razao_sobre_K"] for m in EX if m.get("razao_sobre_K") is not None] + \
             [e["razao"] / e["K"] for e in EP]
    V("onset: razao/K maxima, cota proposta K |df_V/dt| dt (K = a/(a - c_s (1 - c_w)))", float(max(todasR)), 1.0, None, None, "none",
      criterio="registrado: cota proposta pela auditoria r3 para a matriz; nao e o criterio da matriz",
      nota=(f"{len(todasR)} rodadas; como razao = (1 - eps) R0 e R0 < K para r finito, a cota nunca e atingida. A alternativa |delta| <= 2 |df_V/dt| dt "
            f"so vale porque K <= {max(m['K_aceleracao'] for m in comR):.3f} nestes conjuntos"), grupo="codigo")
    V("onset: rodadas com f* sobre um no da grade de passos (razao maxima nelas)", len(on_grade), 0, None, None, "none",
      nota=(f"registrado; conjuntos: {', '.join(conj_grade)}; {sum(1 for m in M if m['conjunto'] == 'S0')} rodadas no S0, todas sobre a grade "
            f"(f* = 0.5 ou 0.58 e passo de f_V = 1/(1000 2^nivel), eps = 0); razao maxima nelas {max(m['d_over_bound'] for m in on_grade):.4f} = R0; "
            "o limite de equilibrio dentro do passo, K = a/(a - c_s (1 - c_w)), e 1.448 para S0, c_g = 0.16 e c_w,ef"), grupo="codigo")
    esperado = [(m["id"], m["i_on"], int(math.floor(m["f_star_em_passos"] + 1e-6)) + 1) for m in M if m["i_on"] > 0]
    erra = [e for e in esperado if e[1] != e[2]]
    erraX = [x["id"] for x in EX if x["i_on"] > 0 and x["i_on"] != int(math.floor(x["f_star_em_passos"] + 1e-6)) + 1]
    erraE = [e["ref"] + f"@{e['eps_pedido']:g}" for e in EPtodas if e["n_on"] != e["n_previsto"]]
    nerr = len(erra) + len(erraX) + len(erraE)
    V("onset: rodadas em que o passo do inicio difere de floor(f*/passo_fV) + 1", nerr, 0, 0, nerr == 0,
      "none" if nerr == 0 else "M", criterio="0 (inicio no passo certo em todas as rodadas)",
      nota=(f"{len(esperado)} rodadas do conjunto principal + {len(EX)} do controle + {len(EPtodas)} da varredura em eps; i_on = primeiro passo com cry > 1e-12; "
            "passo_fV = dt c_w u/(a phi0 dx S_l0) (exato antes do inicio); " +
            ("diferentes: " + ", ".join([e[0] for e in erra[:6]] + erraX[:3] + erraE[:3]) if nerr else "todas coincidem")),
      grupo="codigo")
    cp = [sum(m.get("cortes_antes_inicio", 0) for m in M), sum(m.get("cortes_antes_inicio", 0) for m in EX), sum(e["cortes_nesta_rodada"] for e in EPtodas)]
    V("onset: cortes de passo ate o passo do inicio [conjunto principal, controle, varredura]", [int(x) for x in cp], [0, 0, 0], None, None, "none",
      criterio="registrado: precondicao da relacao (o avanco de f_V por passo antes do inicio e exatamente o passo_fV e o passo do inicio e inteiro)",
      nota=(f"{len(M)} + {len(EX)} + {len(EPtodas)} rodadas; passo registrado menor que o dt fixo conta como corte. Na varredura, {len(EPc)} rodadas tiveram um corte do controlador "
            "no proprio passo do inicio (o Newton falha no ponto de nao suavidade de Psi, como nos cortes do ramo, secao 6.4): " +
            ", ".join(f"{e['ref']} com eps = {e['eps_real']:.2f} (razao {e['razao']:.3f} contra (1 - eps) R0 = {e['razao_fechada']:.3f}, passo cortado)" for e in EPc) +
            ". Ficam fora da estatistica da relacao e dos quadros; o passo do inicio continua o esperado"), grupo="ferramenta")
    rr = [m for m in M if m.get("d_over_bound") is not None and m["dt_sobre_tau"] <= 0.1]
    if rr:
        w_ = max(rr, key=lambda m: m["d_over_bound"])
        V("onset_d_fstar_code/(abs(df_V/dt) dt) maximo, so rodadas com dt/tau <= 0.1", w_["d_over_bound"], 1.0, None, None, "none",
          nota=f"registrado; {len(rr)} rodadas; pior: {w_['id']} (f* sobre a grade: {w_['f_star_na_grade']}, eps = {w_['eps_fstar']:.3g}). O excesso sobre 1 e R0 - 1 = (K - 1) r/(K + r) "
               "~ (K - 1) r/K, a cristalizacao dentro do 1o passo de onset (S_l cai um pouco mais que a evaporacao pura)", grupo="codigo")
    v, i_ = pior(M, "d_fstar_code")
    V("onset_d_fstar_code maximo (absoluto)", v, 0.0, None, None, "none", nota=f"rodada {i_}", grupo="codigo")
    dif_on = sorted(m["id"] for m in M if m["i_on"] != m["i_on_cry0"])
    combos_on = sorted({m["id"].rsplit("_tau", 1)[0] for m in M if m["i_on"] != m["i_on_cry0"]})
    V("rodadas em que o inicio por cry > 0 e por cry > 1e-12 caem em passos diferentes", len(dif_on), 0, None, None, "none",
      nota=("registrado; combinacoes: " + ", ".join(combos_on) + "; f* esta sobre a grade em todas as rodadas do S0, e nessas 12 o sinal de "
            "Psi ~ +-1e-17 (arredondamento em f_V(n*) = f*) faz cry > 0 e cry > 1e-12 discordarem; com o criterio literal cry > 0 a razao "
            "dessas 12 e ~1e-10 (auditoria r2). O maximo da razao nao muda"), grupo="codigo")
    if EX:
        pares = []
        for x in EX:
            ref = um(M, conjunto=x["conjunto"], cg_tipo=x["cg_tipo"], om_tipo=x["om_tipo"], cw_nome=x["cw_nome"], tau=x["tau"], nivel_dt=x["nivel_dt"])
            if ref:
                pares.append((x["id"], ref["d_over_bound"], x["d_over_bound"]))
        wx = max(EX, key=lambda m: m["d_over_bound"])
        epsx = sorted({round(m["eps_fstar"], 3) for m in EX})
        V("onset: controle de alinhamento, S0 com dt0 = t_seca,est/1000.7 (f* fora da grade), razao maxima; REGISTRADO, eps entre 0,35 e 0,62", wx["d_over_bound"], 1.0, None,
          None, "none", criterio="registrado: o controle poe f* em eps entre 0,35 e 0,62 em todas as 14 rodadas, e nao testa a hipotese (eps pequeno)",
          nota=(f"{len(EX)} rodadas extras (3 combinacoes S0 com c_w = 0.08, tau 0.05 e 0.003, niveis 0 e 2, mais S0_cgS_omr_cwef com tau 0.2 "
                f"e 0.003); eps = {', '.join(f'{e:g}' for e in epsx)}; f* na grade em {sum(m['f_star_na_grade'] for m in EX)} delas; pior: {wx['id']} "
                f"(dt/tau = {wx['dt_sobre_tau']:.2f}); as {len(pares)} que tem par no conjunto original davam razao entre "
                f"{min(p[1] for p in pares):.4f} e {max(p[1] for p in pares):.4f}, todas > 1, e agora {min(p[2] for p in pares):.4f} a {max(p[2] for p in pares):.4f} = (1 - eps) R0. "
                f"Cortes de passo: {sum(m['n_cuts'] > 0 for m in EX)} das {len(EX)} rodadas tem n_cuts > 0 ({min(m['n_cuts'] for m in EX if m['n_cuts'] > 0) if any(m['n_cuts'] > 0 for m in EX) else 0} a "
                f"{max(m['n_cuts'] for m in EX)} cortes), nenhum antes do inicio. As rodadas extras nao entram nas demais metricas"), grupo="codigo")
        vc.grava(TESTE, "comparacao_controle_alinhamento", [{"id": a, "razao_dt0": b, "razao_dt0_deslocado": c,
                                                              "eps": um(EX, id=a)["eps_fstar"], "razao_fechada": um(EX, id=a)["razao_fechada"]} for a, b, c in pares])
    if EPtodas:
        vc.grava(TESTE, "comparacao_onset_eps", [{k: e[k] for k in ("ref", "eps_pedido", "eps_real", "dt_sobre_tau", "K", "R0_fechado", "razao", "razao_fechada",
                                                                   "n_on", "n_previsto", "cortes_nesta_rodada")} for e in sorted(EPtodas, key=lambda e: (e["ref"], e["eps_real"]))])

    # (2) teto e conservacao de sal
    v, i_ = pior([dict(m, a=abs(m["ceil_dev"])) for m in M], "a")
    V("teto abs(Sa_final/(phi0 s_wr omega_r) - 1) maximo", v, 0.0, 1e-9, v is not None and v <= 1e-9, "none" if v <= 1e-9 else "M",
      criterio="<= 1e-9, horizonte S_l<1e-9 + max(30 tau, 3)", nota=f"pior: {i_}", grupo="codigo")
    v5, i5 = pior([dict(m, a=abs(m.get("ceil5tau_dev", 0.0))) for m in M], "a")
    V("teto a 5 tau depois da secagem abs(Sa/teto - 1) maximo", v5, 0.0, None, None, "none",
      nota=f"horizonte literal da matriz (5 tau): a relaxacao ainda nao terminou; pior: {i5}", grupo="codigo")
    v, i_ = pior([dict(m, a=abs(m["salt_err_modelo"])) for m in M], "a")
    vcell, icell = pior(M, "salt_err_celula_max")
    pas = v <= 1e-12
    v50, i50 = pior([dict(m, a=abs(m["salt_err_modelo"])) for m in M if m["tau"] <= 0.05], "a")
    sm = lambda k: sum(m[k] for m in M)                                      # noqa: E731
    mp = max(M, key=lambda m: m["salt_deriva_passo_max"])
    # --- diagnostico da origem (revisao da rodada 5): repeticoes com o Newton apertado (patch P3) ---
    ST = solver_resumo()
    REFN = ST["tight_todas"]["nivel"] if ST else "L12"          # nivel de referencia (L12b onde L12 nao completa)
    ok_tight = False
    if ST:
        Tt = ST["tight_todas"]
        ok_tight = (Tt["n_rodadas"] >= len(M) and Tt["erros_max_tight"]["salt_err_modelo"][0] <= 1e-12
                    and ST["identidade_balanco"]["max_abs_diff_por_passo_rel"] <= 1e-14)
    cl_salt = "none" if pas else ("D" if ok_tight else "M")
    V("salt_err (Model.balance_errors, global) maximo", v, 0.0, 1e-12, pas, cl_salt,
      criterio="<= 1e-12, Newton do pacote (snes_rtol 1e-9, snes_atol 1e-11)",
      nota=(f"pior: {i_}; balanco de sal da celula 0 (phi(Y+A)+Sa): {vcell:.2e} ({icell}); tau <= 0.05: {v50:.2e} ({i50}). "
            "Origem: tolerancia de parada do Newton do pacote (snes_rtol = 1e-9, relativo ao residuo inicial do passo): o erro de balanco de cada "
            "passo e o residuo remanescente do Newton, dt soma(F_Y, F_A, F_Sa), identidade exata a 1e-16 (linha da identidade); com o patch P3 "
            "(snes_rtol 1e-12, snes_atol 1e-13) o maximo nas 108 rodadas fica abaixo de 1e-12 (linha seguinte). "
            + ("Causa: tolerancia do Newton, nao do esquema (a conservacao e exata para o esquema). A classe nao e D (o salt_err nao cai com dt) nem M (a conservacao do esquema e exata): e S, solver (tolerancia da iteracao nao linear), pela decisao D3 do autor de 13/10/2026 (comum/aplica_decisoes.py; LEIAME secao 8, desvio 12). O pacote como distribuido segue falhando este criterio. " if ok_tight else
               "Origem nao demonstrada nas 108 rodadas: mantida M. ") +
            f"Deriva relativa por passo somada sobre as 108 rodadas: antes da secagem +{sm('salt_deriva_pos_antes'):.2e} e "
            f"{sm('salt_deriva_neg_antes'):.2e} (os dois sinais); depois da secagem +{sm('salt_deriva_pos_depois'):.2e} e "
            f"{sm('salt_deriva_neg_depois'):.2e} (quase so positiva, passos de encalhe com dt_pos); maior passo "
            f"{mp['salt_deriva_passo_max']:.2e} em {mp['id']}, dt = {mp['salt_deriva_dt_passo_max']:.3g}"), grupo="solver")
    if ST:
        Tt = ST["tight_todas"]
        Eg, Ea = Tt["erros_max_tight"], Tt["erros_max_armazenado"]
        vt, it_ = Eg["salt_err_modelo"]
        usados = Tt["niveis_usados"]
        V("salt_err com o Newton apertado (P3: snes_rtol 1e-12, snes_atol 1e-13; 1e-12 onde 1e-13 nao e atingivel), maximo", vt, 0.0, 1e-12, vt <= 1e-12, "none" if vt <= 1e-12 else "M",
          criterio="<= 1e-12 (o mesmo criterio; so a tolerancia do Newton muda)",
          nota=(f"{Tt['n_rodadas']} das {len(M)} rodadas repetidas com o protocolo de dt identico ({usados.get('L12', 0)} com atol 1e-13 e {usados.get('L12b', 0)} com atol 1e-12, "
                f"onde o Newton nao atinge 1e-13: {', '.join(k for k, v in json.load(open(os.path.join(RES, 'solver_tight', 'falhas_newton.json'))).items() if 'L12' in v)}); pior: {it_}; balanco de sal da celula 0: "
                f"{Eg['salt_err_celula_max'][0]:.2e} ({Eg['salt_err_celula_max'][1]}); com o padrao: {Ea['salt_err_modelo'][0]:.2e} e "
                f"{Ea['salt_err_celula_max'][0]:.2e}. Teto: abs(Sa_final/teto - 1) = {Eg['ceil_dev'][0]:.2e} (padrao {Ea['ceil_dev'][0]:.2e}); "
                f"balanco de CO2 {Eg['bal_CO2_max'][0]:.2e} (padrao {Ea['bal_CO2_max'][0]:.2e})"), grupo="solver")
        T2 = ST["L12b_todas"]
        V("salt_err com atol = rtol = 1e-12 (P3, nivel L12b) em todas as 108 rodadas, maximo", T2["erros_max_tight"]["salt_err_modelo"][0], 0.0, 1e-12, None, "none",
          criterio="registrado: o par (1e-12, 1e-12) completa as 108 rodadas, mas o atol de 1e-12 deixa o pior caso 1,5 vez acima do criterio",
          nota=(f"pior: {T2['erros_max_tight']['salt_err_modelo'][1]}; balanco de sal da celula 0: {T2['erros_max_tight']['salt_err_celula_max'][0]:.2e}; padrao: {Ea['salt_err_modelo'][0]:.2e}. "
                "Com atol 1e-13 (L12) o mesmo caso fica em " + f"{abs(ST['por_caso'][ST['selecionados'][0]]['L12']['salt_err_modelo']):.2e}"), grupo="solver")
        esc = ST["escala_rtol"]
        if esc:
            e0 = esc[0]
            niv_ = ("L9", "L10", "L11", "L12", "L12b", "L13")
            V("salt_err contra a tolerancia do Newton, pior rodada (rtol/atol: 1e-9/1e-11, 1e-10/1e-12, 1e-11/1e-13, 1e-12/1e-13, 1e-12/1e-12, 1e-13/1e-13)",
              [abs(e0[n]) if n in e0 else None for n in niv_], None, None, None, "none",
              criterio="registrado: o erro cai com a tolerancia do Newton",
              nota="; ".join(f"{e['id']}: " + ", ".join((f"{abs(e[n]):.2e}" if n in e else "-") for n in niv_) for e in esc), grupo="solver")
        idb = ST["identidade_balanco"]
        V("identidade do balanco discreto de sal: max por passo de |dt soma(F_Y,F_A,F_Sa) - (variacao do inventario + dt saida)|/inv0",
          idb["max_abs_diff_por_passo_rel"], 0.0, 1e-14, idb["max_abs_diff_por_passo_rel"] <= 1e-14, "none",
          criterio="<= 1e-14", nota=f"todas as rodadas e niveis de tolerancia (pior: {idb['onde']}): a deriva de sal de cada passo e o residuo "
          "remanescente do Newton e nada mais; nao ha erro de esquema no balanco de sal", grupo="solver")
        rp = ST["reproducao_L9"]
        V("reproducao da bateria pelo padrao do pacote (L9 com instrumentacao): diferenca relativa maxima do salt_err", rp["max_dif_rel_salt_err"] or 0.0, 0.0, 1e-9,
          (rp["max_dif_rel_salt_err"] or 0.0) <= 1e-9 and rp["todos_passos_e_cortes_iguais"], "none",
          criterio="<= 1e-9 e mesmos passos e cortes", nota=f"{rp['n']} rodadas selecionadas repetidas com snes_rtol 1e-9, snes_atol 1e-11", grupo="ferramenta")
        mx = {k: v_ for k, v_ in Tt["max_desvio_rel_fisicas_contra_armazenado"].items() if k in ST["primarias"]}
        km = max(mx, key=mx.get)
        outros = {k: v_ for k, v_ in Tt["max_desvio_rel_fisicas_contra_armazenado"].items() if k not in ST["primarias"]}
        ko = max(outros, key=outros.get) if outros else None
        V("metricas fisicas com o Newton apertado, rodadas com a mesma sequencia de passos e cortes: desvio relativo maximo contra a bateria armazenada",
          mx[km], 0.0, 1e-7, mx[km] <= 1e-7, "none" if mx[km] <= 1e-7 else "M",
          criterio="<= 1e-7 (100 vezes o snes_rtol do padrao); limite do executor, fixado antes da analise das 108 rodadas",
          nota=(f"{Tt['n_rodadas'] - len(Tt['casos_com_mudanca_inteira'])} das {Tt['n_rodadas']} rodadas; metricas: " + ", ".join(ST["primarias"])
                + f"; pior: {km} em {Tt['pior_caso'][km]}. "
                + (f"Demais metricas (A_seca, Y_fantasma, fantasma_vol etc.): {outros[ko]:.2e} ({ko})" if ko else "")), grupo="solver")
        mc = Tt["casos_com_mudanca_inteira"]
        if mc:
            dgm = max(mc, key=lambda c: c["dG_sobre_Geq"] or 0.0)
            V("rodadas em que a sequencia de cortes de passo muda com a tolerancia do Newton: numero e maior mudanca de G_seco/G_eq - 1",
              [len(mc), max((c["dG_sobre_Geq"] or 0.0) for c in mc)], None, None, None, "none",
              criterio="registrado: o corte de passo acontece no ponto de nao suavidade de Psi (inicio da cristalizacao) e na cauda; com outra tolerancia o Newton falha em outros passos",
              nota=(f"de {Tt['n_rodadas']} rodadas; tau: " + ", ".join(f"{t:g} ({sum(1 for c in mc if c['tau'] == t)})" for t in sorted({c['tau'] for c in mc}, reverse=True))
                    + f"; cortes totais {Tt['cortes_armazenado']} (padrao) contra {Tt['cortes_tight']}; passos totais {Tt['passos_armazenado']} contra {Tt['passos_tight']}. "
                    f"Maior mudanca de G_seco/G_eq - 1: {dgm['dG_sobre_Geq']:.2e} ({dgm['id']}, dt = {dgm['dt']:.3g}), de ordem de um passo; "
                    "o beta de tau pequeno e quantizado pelo passo e muda em termos relativos (ate " +
                    f"{max((c['max_desvio_primarias'] or 0.0) for c in mc):.2g}), sem mudar o resultado de nenhum criterio (replay do veredito, linha seguinte)"), grupo="solver")
        rp_ = os.path.join(RES, "solver_tight", "replay_veredito.json")
        if os.path.exists(rp_):
            RV = json.load(open(rp_))
            mud = [d["metrica"] for d in RV["mudou_passou_ou_classe"]]
            V("replay do veredito inteiro com as series do Newton apertado no lugar das armazenadas: linhas que mudam de passou/falhou ou de classe",
              len(mud), None, None, None, "none",
              criterio="registrado (compara.py rodado sobre uma copia, com as series de L12 em 107 rodadas e de L12b na restante; nada em resultados/ foi trocado)",
              nota=(("; ".join(mud) if mud else "nenhuma") + f". {RV['series_trocadas']} series trocadas ({', '.join(f'{k}: {v}' for k, v in RV['niveis'].items())}), {RV['linhas_novo']} linhas. "
                    "As linhas de erro de balanco (salt_err, teto, balanco de CO2, identidade da agua liquida) caem ao piso do Newton; entre as demais as que mais mudam sao "
                    + "; ".join(f"{d['metrica'][:60]} ({d['armazenado'] if not isinstance(d['armazenado'], list) else 'ver replay_veredito.json'} -> {d['novo'] if not isinstance(d['novo'], list) else 'ver replay_veredito.json'})"
                                for d in RV["valores"] if d["metrica"].startswith("G_seco/G_eq - 1 em tau = 0.003"))
                    + ", e a inclinacao de beta(tau) (3a casa); nenhuma muda de passou/falhou")[:900], grupo="solver")
        cs = ST["custo_selecionados"]
        c9, c12 = cs["L9"], cs[REFN]
        rz = ST["razao_its_por_caso"][REFN]
        V("custo do Newton apertado: iteracoes de Newton por solve (padrao, 1e-11/1e-13, 1e-12/1e-13)", [cs[n]["its_por_solve"] for n in ("L9", "L11", REFN)], None, None, None, "none",
          criterio="registrado", nota=(f"{c9['n_casos']} rodadas selecionadas, {c9['solves']} solves com o padrao; 1e-12/1e-13 sobre o padrao: {c12['its'] / c9['its']:.3f} em iteracoes totais "
          f"(por rodada {rz['min']:.3f} a {rz['max']:.3f}); falhas de Newton (cortes): {c9['fails']} com o padrao, {c12['fails']} apertado"), grupo="ferramenta")

    # robustez da falha ao horizonte pos-secagem e ao refino em dt (auditoria r2, menor 1)
    n_dry = sum(abs(m["salt_seca_rel"]) > 1e-12 for m in M)
    n_5t = sum(abs(m["salt_5tau_rel"]) > 1e-12 for m in M)
    mx_dry = max(M, key=lambda m: abs(m["salt_seca_rel"]))
    ref_s = {}
    for (conj, cgt, omt, cwn) in CS.REFINO_DT:
        rs_ = [um(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=0.2, nivel_dt=n) for n in (0, 1, 2)]
        if all(rs_):
            ref_s[f"{conj}_cg{cgt}_om{omt}_cw{cwn}"] = [abs(x["salt_err_modelo"]) for x in rs_]
    V("salt_err: rodadas com |sal da celula/sal inicial - 1| > 1e-12 no passo da secagem e em t_seca + 5 tau (horizonte literal da matriz)",
      [int(n_dry), int(n_5t)], 0, None, None, "D" if ok_tight else "M",
      criterio="registrado: a falha do salt_err nao depende da cauda de 30 tau escolhida pelo executor",
      nota=(f"de {len(M)} rodadas; maximo no passo da secagem {abs(mx_dry['salt_seca_rel']):.3e} ({mx_dry['id']}). salt_err do modelo, "
            "tau = 0.2, dt0 / dt0/2 / dt0/4: " +
            "; ".join(f"{k}: " + ", ".join(f"{x:.2e}" for x in v) for k, v in ref_s.items()) +
            ". Nao cai com dt (sobrevive ao refino) porque o residuo remanescente do Newton e fixado pela tolerancia, relativa ao residuo inicial do passo, e nao por dt; "
            "cai com a tolerancia do Newton (linhas acima)" + ("; tolerancia do Newton (classe S pela decisao D3 do autor de 13/10/2026, LEIAME secao 8, desvio 12)" if ok_tight else "; classe M")), grupo="solver")

    # (3) banda de G_seco
    bmin, imin = pior(M, "beta", min)
    bmax, imax = pior(M, "beta", max)
    pas = bmin >= 0.0 and bmax <= 1.0
    V("G_seco em [G_eq, G_fant]: beta minimo e maximo", [bmin, bmax], [0.0, 1.0], None, pas, "none" if pas else "M",
      criterio="0 <= beta <= 1 em todas as rodadas", nota=f"beta min {imin}; beta max {imax}", grupo="codigo")

    # (4) beta linear em tau, G_seco a 0.5 % de G_eq em tau <= 0.01, ramo a 1 % de c_s em tau = 0.003
    taus3 = (0.05, 0.0125, 0.003)
    sl_tab = []
    for (conj, cgt, omt, cwn) in [(x[0], x[1], x[2], "decl") for x in CS.COMBOS]:
        bs = []
        for tau in taus3:
            m = finest(M, conj, cgt, omt, cwn, tau)
            bs.append(None if m is None else (m["beta_interp"], m["nivel_dt"]))
        if all(b is not None for b in bs):
            sl_tab.append({"combo": f"{conj}_cg{cgt}_om{omt}_cwdecl", "nivel_dt": [b[1] for b in bs],
                           "beta_interp": [b[0] for b in bs], "inclinacao_loglog": slope_loglog(taus3, [b[0] for b in bs])})
    vc.grava(TESTE, "comparacao_beta_tau", sl_tab)
    prim = [s for s in sl_tab if s["combo"] in ("S0_cg0_om0_cwdecl", "S1_cgS_omr_cwdecl")]
    if prim:
        sl = [s["inclinacao_loglog"] for s in prim]
        pas = all(0.85 <= x <= 1.15 for x in sl)
        V("beta(tau) inclinacao log-log, tau = 0.05, 0.0125, 0.003 (combinacoes com refino em dt)", sl, 1.0, 0.15, pas,
          "none" if pas else "D", criterio="inclinacao em [0.85, 1.15] (beta linear em tau), beta pelo cruzamento "
          "interpolado, dt0/4", nota="; ".join(f"{s['combo']}: {s['inclinacao_loglog']:.3f}" for s in sl_tab), grupo="codigo")
    slq = []
    for (conj, cgt, omt, cwn) in [(x[0], x[1], x[2], "decl") for x in CS.COMBOS]:
        bq = [finest(M, conj, cgt, omt, cwn, tau) for tau in taus3]
        if all(b is not None for b in bq):
            slq.append((f"{conj}_cg{cgt}_om{omt}", slope_loglog(taus3, [b["beta"] for b in bq])))
    if slq:
        pq = [x[1] for x in slq if x[0] in ("S0_cg0_om0", "S1_cgS_omr")]
        V("beta(tau) inclinacao log-log com G_seco quantizado (sem interpolar o cruzamento): refino (S0, S1) e as 9 combinacoes",
          [pq, [min(x[1] for x in slq), max(x[1] for x in slq)]], 1.0, None, None, "none",
          nota=("registrado: o criterio [0.85, 1.15] foi fixado depois de ver os dados e aplicado ao beta interpolado, porque o G_seco "
                "quantizado tem viés de ate um passo (Delta beta ~ 2e-3 contra beta ~ 8e-3 em tau = 0.003); com o quantizado as "
                "inclinacoes seriam " + ", ".join(f"{k}: {v:.3f}" for k, v in slq)), grupo="codigo")
    sl_all = [s["inclinacao_loglog"] for s in sl_tab]
    V("beta(tau) inclinacao log-log, as 9 combinacoes em c_w = 0.08 (dt0 ou menor)", sl_all, 1.0, None, None, "none",
      nota="registrado (nas combinacoes sem refino o dt0 limita beta em tau = 0.003)", grupo="codigo")
    # G_seco a 0.5 %
    cand = []
    for (conj, cgt, omt) in CS.COMBOS:
        for cwn in ("decl", "aq", "ef"):
            m = finest(M, conj, cgt, omt, cwn, 0.003)
            if m:
                cand.append(m)
    if cand:
        v, i_ = pior([dict(m, a=m["dG_rel_Geq"]) for m in cand], "a")
        pas = v <= 0.005
        V("G_seco/G_eq - 1 em tau = 0.003, maximo das combinacoes", v, 0.0, 0.005, pas, "none" if pas else "M",
          criterio="<= 0.5 % (tau <= 0.01), G_seco = primeiro passo com S_l < 1e-9", nota=f"pior: {i_}", grupo="codigo")
        v, i_ = pior([dict(m, a=abs(m["slope_ramo_rel_cs"])) for m in cand if "slope_ramo_rel_cs" in m], "a")
        pas = v <= 0.01
        V("inclinacao do ramo / c_s - 1 em tau = 0.003, maximo das combinacoes", v, 0.0, 0.01, pas, "none" if pas else "M",
          criterio="<= 1 % de c_s", nota=f"janela V/V0 de 0.2 a 0.8 de omega_r/c_s; pior: {i_}", grupo="codigo")

    # (5) ordem 1 em dt
    ord_tab = []
    for (conj, cgt, omt, cwn) in CS.REFINO_DT:
        for tau in CS.TAUS:
            ms = [um(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=tau, nivel_dt=n) for n in (0, 1, 2)]
            if all(ms):
                ord_tab.append({"combo": f"{conj}_cg{cgt}_om{omt}_cw{cwn}", "tau": tau, "dt0_sobre_tau": ms[0]["dt0_sobre_tau"],
                                "n_cuts": [x["n_cuts"] for x in ms],
                                "G_seco": [x["G_seco"] for x in ms], "G_seco_interp": [x["G_seco_interp"] for x in ms],
                                "p_interp": ordem(*[x["G_seco_interp"] for x in ms]),
                                "p_quantizado": ordem(*[x["G_seco"] for x in ms]),
                                "X_t800": [x["X_t800"] for x in ms],
                                "p_estado": ordem(*[x["X_t800"] for x in ms]),
                                "d_over_bound": [x.get("d_over_bound") for x in ms],
                                "d_fstar_code": [x.get("d_fstar_code") for x in ms]})
    vc.grava(TESTE, "comparacao_ordem_dt", ord_tab)
    if ord_tab:
        dom = [o for o in ord_tab if o["dt0_sobre_tau"] <= 1.0]
        ps = [o["p_estado"] for o in dom if not math.isnan(o["p_estado"])]
        pas = len(ps) == len(dom) and all(0.8 <= p <= 1.3 for p in ps)
        V("ordem observada em dt do estado X(t* = t_on + tau), minimo e maximo (dt0/tau <= 1)", [min(ps), max(ps)] if ps else None,
          1.0, None, pas if ps else None, "none" if pas else "D",
          criterio="p em [0.8, 1.3] (Richardson, 3 niveis de dt, tempo fixo comum), nas combinacoes com dt0/tau <= 1",
          nota=(f"{len(ps)} de {len(ord_tab)} combinacoes (3 combinacoes x 4 tau) estao no dominio; fora dele (dt0 > tau) a ordem "
                "assintotica nao vale: p = " + ", ".join(f"{o['p_estado']:.2f}" for o in ord_tab if o["dt0_sobre_tau"] > 1.0)),
          grupo="codigo")
        pq_ = [o["p_quantizado"] for o in dom if not math.isnan(o["p_quantizado"])]
        pi_ = [o["p_interp"] for o in dom if not math.isnan(o["p_interp"])]
        V("ordem observada em dt de G_seco (dt0/tau <= 1): quantizado (1o passo com S_l < 1e-9) e interpolado, [min, max]",
          [[min(pq_), max(pq_)] if pq_ else None, [min(pi_), max(pi_)] if pi_ else None], 1.0, None, None, "none",
          nota="registrado: o valor quantizado tem dente de serra de ate um passo; o interpolado tem ruido de cortes de passo",
          grupo="codigo")
        # ordem em dt do deslocamento do inicio delta (observavel pedido pela matriz; auditoria r2, menor 3)
        pdel = {}
        for o in ord_tab:
            dd = o["d_fstar_code"]
            if all(x is not None for x in dd):
                pdel.setdefault(o["combo"].split("_")[0], []).append(ordem(*dd))
        pdel = {k: [x for x in v if not math.isnan(x)] for k, v in pdel.items()}
        V("ordem observada em dt do deslocamento do inicio delta = |f_on - f*| (tres niveis), por conjunto, [min, max]",
          {k: [min(v), max(v)] for k, v in pdel.items() if v}, 1.0, None, None, "none",
          nota=("registrado, NAO verifica a ordem 1 pedida pela matriz: no S0 (f* sobre a grade) delta e um passo inteiro e a ordem 1 e "
                "so a proporcionalidade de dt; no S1 (f* fora da grade) a posicao de f* dentro do passo muda com dt e a ordem aparente "
                "nao tem significado. X(t*) substitui o observavel da matriz"), grupo="codigo")

    # (6) agua
    cands = [m for m in M if m["tau"] <= 0.01]
    if cands:
        v, i_ = pior([dict(m, a=abs(m["water_err_fim"])) for m in cands], "a")
        pas = v <= 1e-3
        V("water_err da celula no fim, tau = 0.003, maximo", v, 0.0, 1e-3, pas, "none" if pas else "M",
          criterio="<= 1e-3 em tau <= 0.01", nota=f"pior: {i_}", grupo="codigo")
    cands = [m for m in M if m["tau"] > 0.01 and m.get("fantasma_vol")]
    if cands:
        dev = [abs(m["water_err_fim"] - m["fantasma_vol"]) / m["fantasma_vol"] for m in cands]
        j = int(np.argmax(dev))
        # (a) previsao da matriz: water_err = volume fantasma phi Y/w0. Em 0D e identidade algebrica enquanto z < 1: erro de
        #     especificacao (criterio inaplicavel), nao classe E (nao ha efeito do PHREEQC envolvido)
        V("water_err da celula no fim vs volume fantasma previsto pela matriz (phi Y/w0), desvio relativo minimo e maximo",
          [float(min(dev)), float(max(dev))], 0.0, 0.05, None, "none",
          criterio="matriz: abs(water_err - phi Y(S_l=0)/w_agua0) <= 5 % do fantasma, tau > 0.01. INAPLICAVEL na 0D (erro de especificacao)",
          nota=("a previsao da matriz esta errada para a celula 0D: inv_w = phi(1 - A - C - Y), e com os balancos de CO2 e de sal "
                "water_err = 0 enquanto z < 1; o volume fantasma nao aparece como defeito de agua. H3 (defeito de agua = volume "
                f"fantasma) respondida negativamente na 0D. {len(cands)} rodadas com tau > 0.01; pior desvio: {cands[j]['id']}. "
                "Nao e classe E (nenhum efeito do PHREEQC entra)"), grupo="codigo")
        # (b) defeito medido: achado do modelo (classe M), sem criterio na matriz
        w_ = max(cands, key=lambda m: abs(m["water_err_fim"]))
        refin = {}
        for (conj, cgt, omt, cwn) in CS.REFINO_DT:
            rs_ = [um(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=0.2, nivel_dt=n) for n in (0, 1, 2)]
            if all(rs_):
                refin[f"{conj}_cg{cgt}_om{omt}_cw{cwn}"] = [x["water_err_fim"] for x in rs_]
        s0 = [abs(m["water_err_fim"]) for m in M if m["tau"] == 0.2 and m["cw_nome"] == "decl" and m["conjunto"] == "S0"]
        s1 = [abs(m["water_err_fim"]) for m in M if m["tau"] == 0.2 and m["cw_nome"] == "decl" and m["conjunto"] in ("S1", "S1co2")]
        pc = [abs(m["water_err_fim"]) for m in M if m["tau"] > 0.01 and m["cw_nome"] != "decl"]
        p05 = [abs(m["water_err_fim"]) for m in M if 0.01 < m["tau"] <= 0.05]
        C_ = [m["C_fim"] for m in M if m["tau"] == 0.2 and m["cw_nome"] == "decl"]
        V("defeito de agua final da celula (|water_err|, tau > 0.01): maximo", abs(w_["water_err_fim"]), 0.0, None, None, "M",
          nota=(f"ACHADO DO MODELO sem criterio na matriz; pior: {w_['id']}. tau = 0.2, c_w = 0.08: S0 {min(s0):.2e} a {max(s0):.2e}, "
                f"S1/S1co2 {min(s1):.2e} a {max(s1):.2e}; c_w fisico (aquifero, efetivo): {min(pc):.1e} a {max(pc):.1e}; "
                f"tau = 0.05: ate {max(p05):.1e}. C_fim = {min(C_):.5f} a {max(C_):.5f} (> 1: CO2 comprimido, recorte z = min(C/q, 1)). "
                "Sobrevive ao refino em dt (tau = 0.2, dt0, dt0/2, dt0/4): " +
                "; ".join(f"{k}: " + ", ".join(f"{x:.4e}" for x in v) for k, v in refin.items()) +
                ". Nao cai com dt; some para tau <= 0.05"), grupo="codigo")
        idn = max(abs(m["water_err_fim"] - m["water_err_identidade"]) for m in cands)
        V("identidade de consistencia: water_err final = phi_fim (C_fim - 1)/w0, diferenca maxima", float(idn), 0.0, 1e-9,
          idn <= 1e-9, "none" if idn <= 1e-9 else "M", criterio="<= 1e-9",
          nota="identidade algebrica do esquema (flash + balancos); verifica a reconstrucao e o mecanismo do defeito, nao e validacao independente",
          grupo="identidade")
    def desv_exc(m):
        return abs(m["G_excesso_medido_interp"] / m["G_excesso_previsto_interp"] - 1)
    def desv_quant(m):
        return abs(m["G_excesso_medido"] / m["G_excesso_previsto_quant"] - 1)
    todas = [m for m in M if m["tau"] > 0.01 and m.get("G_excesso_previsto_interp")]
    cd = [m for m in todas if m["dt_sobre_tau"] <= 0.1]
    if cd:
        ge = [desv_exc(m) for m in cd]
        gq = [desv_quant(m) for m in cd]
        jj = int(np.argmax(ge))
        jq = int(np.argmax(gq))
        # identidade de consistencia: G_seco - G_eq = (1 - c_w)(phi/phi0) Y/(c_w S_l0) em z = 1 - c_w, consequencia dos balancos
        # de CO2 e de sal (auditoria r1); o desvio medido e so o erro do estimador (interpolacao do cruzamento)
        V("identidade de consistencia: excesso de gas G_seco - G_eq vs (1 - c_w)(phi/phi0) Y/(c_w S_l0), desvio maximo, estimador interpolado (tau > 0.01, dt/tau <= 0.1)",
          float(max(ge)), 0.0, None, None, "none",
          criterio="registrado: identidade algebrica (balancos de CO2 e de sal em z = 1 - c_w), nao previsao independente",
          nota=(f"{len(cd)} rodadas; pior: {cd[jj]['id']}. O desvio e o erro da interpolacao linear do cruzamento: com G_seco quantizado "
                f"e o estado do primeiro passo seco, sem interpolar, o desvio maximo e {max(gq):.3f} ({cd[jq]['id']}). O dominio "
                "dt/tau <= 0.1 foi fixado depois de ver os dados. Nao substitui o criterio de agua da matriz"), grupo="identidade")
        ge2 = [desv_exc(m) for m in todas]
        j2 = int(np.argmax(ge2))
        V("identidade de consistencia: mesmo desvio em todas as rodadas com tau > 0.01 (inclui dt/tau > 0.1)", float(max(ge2)),
          0.0, None, None, "none", criterio="registrado (erro do estimador)",
          nota=(f"{len(todas)} rodadas; pior: {todas[j2]['id']} (dt/tau = {todas[j2]['dt_sobre_tau']:.2f}); cresce com dt/tau: "
                "erro do estimador interpolado em passos grandes, nao do modelo"), grupo="identidade")
    # (terceiro efeito) contribuicao cinetica ao G_99: variacao de G_99 entre tau e dt para a mesma combinacao
    grp = {}
    for m in M:
        grp.setdefault((m["conjunto"], m["cg_tipo"], m["om_tipo"], m["cw_nome"]), []).append(m["G_99"])
    var = {k: (max(v) - min(v)) / min(v) for k, v in grp.items()}
    v_fis = max(x for k, x in var.items() if k[3] in ("aq", "ef"))
    v_cg0 = max(x for k, x in var.items() if k[1] == "0")
    v_dec = {k: x for k, x in var.items() if k[3] == "decl" and k[1] != "0"}
    kdec = max(v_dec, key=v_dec.get)
    V("G_99 (f_W = 0.99): variacao relativa maxima entre os 4 tau e os 3 niveis de dt, c_w fisico (aquifero e efetivo)", v_fis, 0.0, None, None, "none",
      nota=("registrado; terceiro efeito da pergunta (fracao fantasma cinetica) no G_99: nulo ate este valor. Com c_g = 0 (qualquer "
            f"c_w): {v_cg0:.1e}; c_w = 0.08 com c_g > 0: ate {v_dec[kdec]:.2e} ({kdec[0]}, c_g {kdec[1]}, omega_r {kdec[2]}). "
            "O fantasma aparece so em G_seco (S_l = 0), nao em G_99; a decomposicao reduz-se a r_ef x fator_aw"), grupo="entre codigos")
    gi, ig_ = pior(M, "g99_ident_err")
    V("identidade da agua liquida w_liq = phi0 (1 - Y0) - phi C (1 + c_w/a) + (c_w c_g/a)(phi0 (1 - Y0) + phi Y), diferenca maxima (z <= 1 - c_w)",
      gi, 0.0, 1e-9, gi <= 1e-9, "none" if gi <= 1e-9 else "M", criterio="<= 1e-9",
      nota=(f"108 rodadas; pior: {ig_}. Identidade algebrica (balancos de CO2 e de sal e flash), nao validacao independente; o ultimo "
            "termo e a agua no gas retido e depende do sal dissolvido Y se c_g > 0"), grupo="identidade")
    dl = []
    for (conj, cgt, omt, cwn) in {(m["conjunto"], m["cg_tipo"], m["om_tipo"], m["cw_nome"]) for m in M if m["cg_tipo"] == "S"}:
        a_ = um(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=0.2, nivel_dt=0)
        b_ = um(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=0.003, nivel_dt=0)
        if a_ and b_ and "g99_termo_gas" in a_ and "g99_termo_gas" in b_:
            dg = (a_["G_99"] - b_["G_99"]) / b_["G_99"]
            dtm = a_["g99_termo_gas"] - b_["g99_termo_gas"]
            dtq = a_["g99_termo_gas_quant"] - b_["g99_termo_gas_quant"]
            dl.append({"combo": f"{conj}_cg{cgt}_om{omt}_cw{cwn}", "cw_nome": cwn, "dG99_rel": dg, "dtermo": dtm,
                       "razao": dg / dtm if dtm else float("nan"),
                       "dtermo_quant": dtq, "razao_quant": dg / dtq if dtq else float("nan")})
    vc.grava(TESTE, "comparacao_g99_termo_gas", dl)
    if dl:
        wd = max(dl, key=lambda x: abs(x["dG99_rel"]))
        rz = [x["razao"] for x in dl]
        rzq = [x["razao_quant"] for x in dl]
        rz_f = [x["razao"] for x in dl if x["cw_nome"] != "decl"]
        rz_d = [x["razao"] for x in dl if x["cw_nome"] == "decl"]
        V("G_99: variacao relativa tau = 0.2 contra 0.003 contra a variacao do termo (c_w c_g/a) phi Y/w0 interpolado em f_W = 0.99 (c_g > 0, dt0)",
          [wd["dG99_rel"], wd["dtermo"]], None, None, None, "none",
          criterio="registrado: explica o residuo de G_99 com c_g > 0 (mecanismo isolado na auditoria r2; estimador interpolado na revisao da rodada 3)",
          nota=("pior combinacao " + wd["combo"] + ": razao dG99/dtermo = " + f"{wd['razao']:.4f}" + f"; as {len(dl)} combinacoes com c_g > 0 dao razao de {min(rz):.4f} a {max(rz):.4f} "
                f"(c_w = 0.08: {min(rz_d):.4f} a {max(rz_d):.4f}; c_w fisico: {min(rz_f):.5f} a {max(rz_f):.5f}, ~ 1/0.99 = 1.0101 porque w_liq(G_99) = 0.01 w0 e phi C (1 + c_w/a) ~ 0.99 w0). "
                f"O termo foi avaliado em f_W = 0.99 interpolando phi Y entre os dois passos que cercam o cruzamento, como o G_99; avaliado no primeiro passo com f_W >= 0.99, sem interpolar, "
                f"o estimador da rodada 2 dava razao de {min(rzq):.3f} a {max(rzq):.3f} (artefato do estimador, corrigido). Todas: " +
                "; ".join(f"{x['combo']} dG99 {x['dG99_rel']:.2e}, dtermo {x['dtermo']:.2e}" for x in dl) +
                ". O residuo e a agua no gas retido (c_w c_g/a) phi Y, que depende do sal ainda dissolvido; com c_g = 0 e nulo; com c_w "
                "fisico e ~1e-6"), grupo="entre codigos")
    v, i_ = pior(M, "bal_CO2_total_max")
    V("balanco de CO2 da celula (phi C - phi0 C0 - u/dx soma dt w_g), maximo na rodada inteira", v, 0.0, 1e-9,
      v <= 1e-9, "none" if v <= 1e-9 else "M", criterio="<= 1e-9", nota=f"pior: {i_}", grupo="codigo")
    v, i_ = pior(M, "checagem_snapshot_max")
    V("reconstrucao numpy x harness.snapshot, erro absoluto maximo", v, 0.0, 1e-9, v <= 1e-9,
      "none" if v <= 1e-9 else "M", criterio="<= 1e-9", nota=f"pior: {i_}", grupo="ferramenta")
    EXc = tabela_extra()
    cx = [m for m in EXc if m["n_cuts"] > 0]
    V("rodadas com corte de passo (n_cuts > 0)", len(com_corte), 0, None, None, "none",
      nota=(", ".join(com_corte[:10]) if com_corte else "nenhuma: todas as rodadas com dt fixo") +
      (f"; rodadas nao concluidas: {len(falhas)}" if falhas else "") +
      (f". Controle de alinhamento (14 rodadas fora das 108): {len(cx)} de {len(EXc)} com n_cuts > 0 ({min(m['n_cuts'] for m in cx)} a "
       f"{max(m['n_cuts'] for m in cx)} cortes, {sum(m['n_cuts'] for m in cx)} no total em {sum(m['n_steps'] for m in EXc)} passos), nenhum antes do inicio: "
       + ", ".join(f"{m['id']} ({m['n_cuts']})" for m in cx) if cx else ""), grupo="ferramenta")

    # (7) kin_dev
    kd = []
    for (conj, cgt, omt) in CS.COMBOS:
        ys = []
        for tau in taus3:
            m = finest(M, conj, cgt, omt, "decl", tau)
            ys.append(None if m is None else m["kin_dev"])
        if all(y is not None for y in ys):
            kd.append({"combo": f"{conj}_cg{cgt}_om{omt}_cwdecl", "kin_dev": ys, "inclinacao_loglog": slope_loglog(taus3, ys)})
    vc.grava(TESTE, "comparacao_kin_dev", kd)
    if kd:
        V("kin_dev(tau) = max_t abs(X_sf - X(tau -> 0)) inclinacao log-log (as 9 combinacoes)", [k["inclinacao_loglog"] for k in kd],
          1.0, None, None, "none", nota="registrado; referencia analitica tau -> 0 em metricas.x_equilibrio", grupo="codigo")

    # ------------------------------------------------------------------ CADEIA DE CALIBRACAO
    b1c, b1n = der["B1"]["com_co2"], der["B1"]["sem_co2"]
    cj = CS.conjuntos()
    s1c = cj["S1co2"]
    f_sf_co2 = 1 - s1c["omega_0"] / s1c["c_s"]
    d = f_sf_co2 - b1c["f_V_estrela"]
    V("d_fstar_PQ, S1co2 (omega_r = omega_0) contra PHREEQC com CO2", d, 0.0, 0.003, abs(d) <= 0.003,
      "none" if abs(d) <= 0.003 else "C", criterio="abs(d) <= 0.003", conjunto="S1co2",
      nota=(f"f*_V sf = {f_sf_co2:.6f}; PHREEQC (cruzamento SI(halita) = 0, grade de 101 pontos) = {b1c['f_V_estrela']:.6f}. Os 3.6e-5 sao em boa parte erro do estimador "
            "por cruzamento de SI (interpolacao linear), nao do PHREEQC: ver a linha seguinte"), grupo="cadeia")
    tab101 = json.load(open(os.path.join(RES, "phreeqc_v07_B1_evap_50C.json")))["dados"]
    tab401 = json.load(open(os.path.join(RES, "phreeqc_v07_B1_evap_50C_401.json")))["dados"]
    fx101, fx401 = fV_estrela_halita(tab101, 3), fV_estrela_halita(tab401, 3)
    fxn101, fxn401 = fV_estrela_halita(tab101, 2), fV_estrela_halita(tab401, 2)
    dx_ = f_sf_co2 - fx101
    V("d_fstar_PQ, S1co2 contra PHREEQC com CO2, f*_V por extrapolacao da halita (estimador sem cruzamento de SI)", dx_, 0.0, 0.003, abs(dx_) <= 0.003,
      "none" if abs(dx_) <= 0.003 else "C", criterio="abs(d) <= 0.003 (mesmo limite; verificacao cruzada do estimador)", conjunto="S1co2",
      nota=(f"f*_V PHREEQC = {fx101:.7f} (101 pontos) e {fx401:.7f} (401 pontos), diferenca {abs(fx101 - fx401):.1e}; sem CO2: {fxn101:.7f} e {fxn401:.7f}, "
            f"e a diferenca do S1 (omega_0) contra o PHREEQC sem CO2 vira {1 - cj['S1']['omega_0'] / cj['S1']['c_s'] - fxn101:.2e} ({1 - cj['S1']['omega_0'] / cj['S1']['c_s'] - b1n['f_V_estrela']:.2e} pelo cruzamento de SI). "
            "A linha de criterio acima continua sendo a do cruzamento de SI"), grupo="cadeia")
    s1 = cj["S1"]
    f_sf_n = 1 - s1["omega_0"] / s1["c_s"]
    d2 = f_sf_n - b1n["f_V_estrela"]
    V("d_fstar_PQ, S1 (omega_r = omega_0) contra PHREEQC sem CO2", d2, 0.0, 0.003, abs(d2) <= 0.003,
      "none" if abs(d2) <= 0.003 else "C", criterio="abs(d) <= 0.003", conjunto="S1",
      nota=f"f*_V sf = {f_sf_n:.6f}; PHREEQC = {b1n['f_V_estrela']:.6f}", grupo="cadeia")
    d3 = (1 - s1["omega_0"] * (1 - s1["c_g"]) / s1["c_s"]) - b1c["f_V_estrela"]
    V("d_fstar_PQ, S1 com omega_r = omega_0 (1 - c_g) contra PHREEQC com CO2", d3, 0.0, 0.003, None, "C",
      conjunto="S1 (omega_r)", nota="registrado: c_s do S1 esta na base sem CO2; a mistura de bases desloca f* (classe C, "
      "some com S1co2)", grupo="cadeia")
    d4 = 0.5 - b1c["f_V_estrela"]
    V("d_fstar_PQ, S0 declarado (c_g = 0.16 nao altera f*) contra PHREEQC com CO2", d4, 0.0, 0.003, None, "C",
      conjunto="S0", nota="registrado: f* = 1 - 0.13/0.26 = 0.5 contra 0.56 (conversao massa -> volume)", grupo="cadeia")
    # teto do PHREEQC com CO2 (X em f = 0.99 e n0 V_hal/V0)
    teto_pq = CS.PHI0 * CS.S_WR * b1c["X_teto_n0"]
    teto_sf = CS.PHI0 * CS.S_WR * s1["omega_0"] * (1 - s1["c_g"])
    V("teto S1 (omega_r = omega_0 (1 - c_g)) contra PHREEQC com CO2: phi0 s_wr X_PQ", teto_sf / teto_pq - 1, 0.0, 1e-3,
      abs(teto_sf / teto_pq - 1) <= 1e-3, "none" if abs(teto_sf / teto_pq - 1) <= 1e-3 else "C",
      criterio="<= 1e-3", conjunto="S1", nota=f"sf {teto_sf:.6f}; PHREEQC {teto_pq:.6f} (0.010616 na matriz)", grupo="cadeia")
    V("inclinacao do ramo no PHREEQC com CO2 contra c_s (S1co2)", b1c["inclinacao_ramo_PQ"] / s1c["c_s"] - 1, 0.0, 1e-3,
      abs(b1c["inclinacao_ramo_PQ"] / s1c["c_s"] - 1) <= 1e-3, "none", criterio="<= 1e-3",
      conjunto="S1co2", nota="coincidencia algebrica (m_sat, V_hal e SOLN_VOL das mesmas tabelas): consistencia da cadeia, "
      "nao validacao independente", grupo="cadeia")

    # refino PHREEQC
    rf = der["refino_phreeqc"]
    V("PHREEQC: f*_V com 101 e 401 passos de evaporacao (com CO2), estimador por cruzamento de SI(halita) = 0", rf["dif_f_V_estrela_com_co2"], 0.0, 1e-4,
      rf["dif_f_V_estrela_com_co2"] <= 1e-4, "none" if rf["dif_f_V_estrela_com_co2"] <= 1e-4 else "D",
      criterio="< 1e-4", nota=(f"sem CO2: {rf['dif_f_V_estrela_sem_co2']:.2e}. Esta linha testa o estimador (interpolacao linear do cruzamento de SI numa grade de passos), "
                              "nao o PHREEQC: com a extrapolacao da halita a diferenca 101/401 e " + f"{abs(fx101 - fx401):.1e} (linha seguinte)"), grupo="phreeqc")
    V("PHREEQC: f*_V com 101 e 401 passos (com CO2), estimador por extrapolacao da halita", abs(fx101 - fx401), 0.0, 1e-4, abs(fx101 - fx401) <= 1e-4,
      "none" if abs(fx101 - fx401) <= 1e-4 else "D", criterio="< 1e-4",
      nota=f"f*_V = {fx101:.7f} (101) e {fx401:.7f} (401); sem CO2: {abs(fxn101 - fxn401):.1e}", grupo="phreeqc")
    V("PHREEQC: n_99 com dn e dn/2 por pacote", rf["dif_rel_n_99"], 0.0, 2e-3, rf["dif_rel_n_99"] <= 2e-3,
      "none" if rf["dif_rel_n_99"] <= 2e-3 else "D", criterio="< 0.2 %",
      nota=f"n_on: {rf['dif_rel_n_on']:.2e}; f_on: {rf['dif_f_on']:.1e}", grupo="phreeqc")
    pb = der["ponte_B3_BASE_60C"]
    ref_kg = (255.831, 390.666, 1.12326)       # B3_resumo.csv da bateria (kgCO2_kgw_inicio_halita, kgCO2_kgw_99, fator_aw)
    dpb = max(abs(pb["kg_on"] / ref_kg[0] - 1), abs(pb["kg_99"] / ref_kg[1] - 1), abs(pb["fator_aw"] / ref_kg[2] - 1))
    V("ponte B3 BASE (60 C): kg CO2/kgw ate a halita e ate 99 %, desvio relativo maximo contra B3_resumo.csv", dpb, 0.0, 2e-3,
      dpb <= 2e-3, "none", criterio="<= 0.2 % (offset conhecido local x bateria: +0.4 a +0.6 % no CO2 dissolvido)",
      nota=f"CLI 3.8.6: {pb['kg_on']:.2f} e {pb['kg_99']:.2f} kg/kgw; fator_aw {pb['fator_aw']:.4f}", grupo="phreeqc")
    d1 = der["D1"]
    V("D1: erro da halita contra max(0, n0 - m_sat W), mol", d1["erro_halita_max_mol"], 0.0, 1e-6,
      d1["erro_halita_max_mol"] <= 1e-6, "none", criterio="<= 1e-6 mol", nota=f"f_W* D1 {d1['f_W_estrela']:.5f}; "
      f"B1 {b1c['f_W_estrela']:.5f}", grupo="phreeqc")
    V("B3 (pacotes): f_W no inicio da halita contra B1", abs(der["B3"]["f_on"] - b1c["f_W_estrela"]), 0.0, 1e-3,
      abs(der["B3"]["f_on"] - b1c["f_W_estrela"]) <= 1e-3, "none", criterio="<= 1e-3",
      nota=f"B3 {der['B3']['f_on']:.5f}; B1 {b1c['f_W_estrela']:.5f}", grupo="phreeqc")

    # ------------------------------------------------------------------ ENTRE CODIGOS
    B3 = der["B3"]
    V0 = der["entradas_V01"]["V0_cm3_kgw"]
    Vw = der["entradas_V01"]["V_w"]
    Nw0 = B3["W0_kg"] / M_H2O
    y0 = der["entradas_V01"]["y_m0_V01"]
    n99c = 0.99 * Nw0 * (1 - y0) / y0
    fa = B3["n_99_mol"] / n99c
    V("fator_aw = G_99,PQ / G_99,PQ(y constante = y0)", fa, 1.12, None, None, "E",
      nota=f"n_99 {B3['n_99_mol']:.1f} mol; y constante {n99c:.1f} mol; ponte 60 C: {pb['fator_aw']:.4f} (1.12 na matriz)",
      grupo="entre codigos")
    G99 = B3["G_99"]
    resum = {"G_99_PQ": G99, "fator_aw": fa, "c_w_ef": der["c_w_ef"]["valor"], "c_w_aq": der["entradas_V01"]["c_w_S2"]}
    for tag, prim in (("S1", CS.PRIMARIO_S1), ("S1co2", CS.PRIMARIO_CADEIA)):
        conj, cgt, omt = prim
        mef = finest(M, conj, cgt, omt, "ef", 0.003)
        maq = finest(M, conj, cgt, omt, "aq", 0.003)
        mdc = finest(M, conj, cgt, omt, "decl", 0.003)
        if not (mef and maq and mdc):
            continue
        om, cg = mef["omega_r"], mef["c_g"]
        base = (1 - om - cg) / (Nw0 * Vw / V0)
        r_ef = mef["G_99"] / G99
        r_aq = maq["G_99"] / G99
        r_dc = mdc["G_99"] / G99
        pas = abs(r_ef / base - 1) <= 0.01
        resum[tag] = {"omega_r": om, "c_g": cg, "fator_base_previsto": base, "r_ef": r_ef, "r_aq": r_aq, "r_decl": r_dc,
                      "G99_sf_ef": mef["G_99"], "G99_sf_aq": maq["G_99"], "G99_sf_decl": mdc["G_99"],
                      "dt_ef": mef["dt"], "dt_aq": maq["dt"], "dt_decl": mdc["dt"]}
        V(f"r_ef = G_99,sf(c_w,ef)/G_99,PQ contra o fator de base da agua previsto, formula aproximada ({tag})", r_ef, base, 0.01, pas,
          "none" if pas else "C", criterio="abs(r_ef/previsto - 1) <= 1 %, tau = 0.003", conjunto=tag,
          nota=f"previsto (aproximado: ignora os termos (1 - c_w) e a variacao de phi no encalhe) (1 - omega_r - c_g)/(N_w0 V_w/V0) = {base:.5f}; c_w,ef = {der['c_w_ef']['valor']:.6e}; "
               f"rodada {mef['id']}", grupo="entre codigos")
        pred = r_ef / fa
        pas = abs(r_aq / pred - 1) <= 0.01
        V(f"r_aq = G_99,sf(c_w,aq)/G_99,PQ contra r_ef/fator_aw ({tag})", r_aq, pred, 0.01, pas, "none" if pas else "E",
          criterio="abs(r_aq/(r_ef/fator_aw) - 1) <= 1 %", conjunto=tag,
          nota=(f"o desvio de {abs(r_aq / pred - 1) * 100:.2f} % vem quase todo da base de V_m do c_w,aq do V01 (classe C, linha seguinte); "
                f"o efeito de a_w do PHREEQC (classe E) entra em r_aq e em fator_aw, e nao no desvio; rodada {maq['id']}"), grupo="entre codigos")
        Vmu, Vms = der["entradas_V01"]["Vm_CO2_umido_m0_V01"], der["entradas_V01"]["Vm_CO2_seco_PR"]
        pred_b = r_ef / fa * (Vmu / Vms)
        V(f"r_aq: parcela de base de V_m (V_m umido do c_w,aq do V01 contra V_m seco de G e c_w,ef) e desvio restante ({tag})",
          [Vmu / Vms - 1.0, r_aq / pred_b - 1.0], None, None, None, "C",
          criterio="registrado: inconsistencia de mapeamento herdada do V01 (c_w/(1 - c_w) = [y/(1 - y)] V_w/V_m,umido); consome mais da metade da tolerancia de 1 %",
          conjunto=tag,
          nota=(f"V_m umido/seco - 1 = {Vmu / Vms - 1.0:.5f}; com r_ef/fator_aw corrigido por V_m,umido/V_m,seco o previsto e {pred_b:.5f} contra "
                f"{r_aq:.5f} medido: desvio {r_aq / pred_b - 1.0:.2e}. Sem a base mista o desvio de r_aq seria desta ordem; o restante do desvio de "
                "0.58 % de r_aq contra r_ef/fator_aw e a base de V_m do c_w,aq (classe C)"), grupo="entre codigos")
        alvo = 1.0 / 51.0
        cwaq = der["entradas_V01"]["c_w_S2"]
        f_cw = mdc["c_w"] / cwaq                                  # razao dos c_w
        f_gaq = (maq["G_99"] / mdc["G_99"]) / f_cw                # termos (1 - c_w) e demais
        f_aq = 1.0 / r_aq
        resum[tag]["decomposicao_1_sobre_r_decl"] = {"razao_cw": f_cw, "termos_1_menos_cw": f_gaq, "1_sobre_r_aq": f_aq,
                                                    "produto": f_cw * f_gaq * f_aq}
        V(f"r_decl = G_99,sf(c_w = 0.08)/G_99,PQ contra 1/51 ({tag})", r_dc, alvo, None, None, "C",
          criterio="registrado (a matriz diz apenas 'perto de 1/51'; o limite de 20 % fixado pelo executor antes de rodar deixa de ser criterio)",
          conjunto=tag,
          nota=(f"1/r = {1 / r_dc:.1f}, desvio de {(r_dc / alvo - 1) * 100:.1f} % de 1/51, previsto pela decomposicao: {f_cw:.2f} (razao dos c_w) x "
                f"{f_gaq:.3f} (termos (1 - c_w)) x {f_aq:.3f} (1/r_aq, efeito de a_w, classe E) = {f_cw * f_gaq * f_aq:.2f}; classe C: some com "
                f"c_w fisico; rodada {mdc['id']}"), grupo="entre codigos")
    vc.grava(TESTE, "comparacao_entre_codigos", resum, csv=False)

    # ------------------------------------------------------------------ identidade 2 x 20 celulas
    p20 = os.path.join(MT.SERIES, "S0_cg0_om0_cwdecl_tau0.05_d0__20celulas.json")
    if os.path.exists(p20):
        c0 = [x for x in CS.lista_casos() if x["id"] == "S0_cg0_om0_cwdecl_tau0.05_d0"][0]
        _, Da = MT.carrega(c0["id"])
        _, Db = MT.carrega(c0["id"], "__20celulas")
        n = min(len(Da["t"]), len(Db["t"]))
        dtt = np.abs(Da["t"][:n] - Db["t"][:n])
        k = int(np.argmax(dtt > 1e-12)) if np.any(dtt > 1e-12) else n      # ate o 1o corte de passo de uma das rodadas
        dif = max(float(np.max(np.abs(Da[kk][:k] - Db[kk][:k]))) for kk in ("S_l", "Y", "A", "Sa", "C", "phi"))
        V("identidade celula 0: 2 contra 20 celulas (dx igual), diferenca maxima", dif, 0.0, 1e-9, dif <= 1e-9,
          "none" if dif <= 1e-9 else "M", criterio="<= 1e-9 (tolerancia do Newton)",
          nota=(f"{k} de {n} passos comparados (a rodada de 20 celulas teve 1 corte de passo no passo {k}, quando Y, A ~ 1e-26 "
                f"e a grade de tempo deixa de coincidir); rodada {c0['id']}"), grupo="codigo")

    tabelas(M, der, resum)
    figuras(M, der, resum)
    print(vc.tabela_veredito_md(TESTE))
    return M


def fmt(x, n=5):
    if x is None:
        return "-"
    if isinstance(x, (list, tuple)):
        return "[" + ", ".join(fmt(v, n) for v in x) + "]"
    if isinstance(x, float):
        if math.isnan(x):
            return "-"
        a = abs(x)
        return f"{x:.3e}" if (a != 0 and (a < 1e-3 or a >= 1e5)) else f"{x:.{n}g}"
    return str(x)


def tabelas(M, der, resum):
    """Tabelas em Markdown para o LEIAME (resultados/tabelas_leiame.md)."""
    L = []
    B3, b1c, b1n = der["B3"], der["B1"]["com_co2"], der["B1"]["sem_co2"]
    L.append("### TAB_PQ\n")
    L.append("| Grandeza (PHREEQC 3.8.6, pitzer.dat, 50 C, 150 atm, NaCl 2,5568 m) | Sem CO2 | Com CO2 |\n|---|---|---|")
    for nome, k in (("f*_V (cruzamento SI(halita) = 0)", "f_V_estrela"), ("f*_W", "f_W_estrela"),
                    ("f*_W por extrapolacao da halita", "f_W_estrela_halita_extrap"),
                    ("f*_W analitico 1 - m0/m_sat", "f_W_estrela_analitico"), ("m_sat (mol/kgw)", "m_sat"),
                    ("inclinacao do ramo -dX/d(V/V0)", "inclinacao_ramo_PQ"), ("teto X = n0 V_hal/V0", "X_teto_n0"),
                    ("X em f_W = 0,99", "X_final_f099"), ("a_w no inicio", "aw_inicio"), ("a_w em f_W = 0,99", "aw_final")):
        L.append(f"| {nome} | {fmt(float(b1n[k]), 6)} | {fmt(float(b1c[k]), 6)} |")
        if k == "f_V_estrela":
            t101 = json.load(open(os.path.join(RES, "phreeqc_v07_B1_evap_50C.json")))["dados"]
            L.append(f"| f*_V por extrapolacao da halita (dois primeiros pontos com halita; 101 pontos) | {fmt(fV_estrela_halita(t101, 2), 7)} | {fmt(fV_estrela_halita(t101, 3), 7)} |")
    L.append("\n### TAB_B3\n")
    L.append("| Grandeza (pacotes de CO2 seco) | dn <= 200 mol | dn <= 100 mol |\n|---|---|---|")
    B3m = der["B3_dnmeio"]
    for nome, k in (("pacotes", "n_pacotes"), ("f_W final", "f_final"), ("f_W no inicio da halita", "f_on"),
                    ("n_on (mol CO2 por kgw)", "n_on_mol"), ("n_99 (mol CO2 por kgw)", "n_99_mol"),
                    ("Gamma_on (kg CO2/kgw)", "Gamma_on_kg_kgw"), ("Gamma_99 (kg CO2/kgw)", "Gamma_99_kg_kgw"),
                    ("G_on (volumes de gas seco por volume de salmoura)", "G_on"), ("G_99", "G_99"),
                    ("y_H2O do 1o pacote", "y0"), ("y_H2O do ultimo pacote", "y_fim"),
                    ("n_99 com y constante (mol)", "n_99_y_constante_mol"), ("fator a_w (n_99/n_99(y constante), y do pacote 1)", "fator_aw"),
                    ("c_w,ef", "c_w_ef")):
        L.append(f"| {nome} | {fmt(float(B3[k]), 6)} | {fmt(float(B3m[k]), 6)} |")
    L.append("\n### TAB_BETA\n")
    L.append("| Conjunto | c_g | omega_r | tau | dt | G_seco | G_eq | G_fant | beta | beta (interp.) | G_seco/G_eq - 1 |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for (conj, cgt, omt) in CS.COMBOS:
        for tau in CS.TAUS:
            m = finest(M, conj, cgt, omt, "decl", tau)
            if m:
                L.append(f"| {conj} | {fmt(m['c_g'], 4)} | {fmt(m['omega_r'], 5)} | {tau:g} | {fmt(m['dt'], 3)} | {fmt(m['G_seco'], 6)} | "
                         f"{fmt(m['G_eq'], 6)} | {fmt(m['G_fant'], 6)} | {fmt(m['beta'], 4)} | {fmt(m['beta_interp'], 4)} | {fmt(m['dG_rel_Geq'], 3)} |")
    L.append("\n### TAB_FIS\n")
    L.append("| Conjunto | c_g | omega_r | c_w | tau | dt | G_seco | G_eq | G_seco/G_eq - 1 | beta |\n|---|---|---|---|---|---|---|---|---|---|")
    for cwn in ("aq", "ef"):
        for (conj, cgt, omt) in CS.COMBOS_FISICO:
            for tau in CS.TAUS:
                m = finest(M, conj, cgt, omt, cwn, tau)
                if m:
                    L.append(f"| {conj} | {fmt(m['c_g'], 4)} | {fmt(m['omega_r'], 5)} | {cwn} = {fmt(m['c_w'], 5)} | {tau:g} | {fmt(m['dt'], 3)} | "
                             f"{fmt(m['G_seco'], 6)} | {fmt(m['G_eq'], 6)} | {fmt(m['dG_rel_Geq'], 3)} | {fmt(m['beta'], 3)} |")
    L.append("\n### TAB_ORDEM\n")
    L.append("| Combinacao | tau | G_seco (dt0, dt0/2, dt0/4) | G_seco interp. (dt0, dt0/2, dt0/4) | p (interp.) | p (quantizado) | X(t*) | p (estado) | d/(abs(df_V/dt) dt) |\n|---|---|---|---|---|---|---|---|---|---|")
    for o in json.load(open(os.path.join(RES, "comparacao_ordem_dt.json")))["dados"]:
        L.append(f"| {o['combo']} | {o['tau']:g} | {fmt(o['G_seco'], 6)} | {fmt(o['G_seco_interp'], 6)} | {fmt(o['p_interp'], 3)} | "
                 f"{fmt(o['p_quantizado'], 3)} | {fmt(o['X_t800'], 7)} | {fmt(o['p_estado'], 3)} | {fmt(o['d_over_bound'], 3)} |")
    L.append("\n### TAB_FANTASMA\n")
    L.append("| Conjunto | c_g | omega_r | tau | dt | Y no cruzamento S_l = 0 | phi Y/(agua inicial) | water_err (fim) | G_seco - G_eq (interp.) | identidade (1-c_w)(phi/phi0) Y/(c_w S_l0) |\n|---|---|---|---|---|---|---|---|---|---|")
    for (conj, cgt, omt) in CS.COMBOS:
        for tau in CS.TAUS:
            m = finest(M, conj, cgt, omt, "decl", tau)
            if m:
                L.append(f"| {conj} | {fmt(m['c_g'], 4)} | {fmt(m['omega_r'], 5)} | {tau:g} | {fmt(m['dt'], 3)} | {fmt(m['Y_x'], 4)} | "
                         f"{fmt(m['fantasma_vol'], 4)} | {fmt(m['water_err_fim'], 3)} | {fmt(m['G_excesso_medido_interp'], 4)} | {fmt(m['G_excesso_previsto_interp'], 4)} |")
    L.append("\n### TAB_KIN\n")
    L.append("| Combinacao (c_w = 0,08) | kin_dev(tau = 0,05) | kin_dev(0,0125) | kin_dev(0,003) | inclinacao log-log |\n|---|---|---|---|---|")
    for k in json.load(open(os.path.join(RES, "comparacao_kin_dev.json")))["dados"]:
        L.append(f"| {k['combo']} | {fmt(k['kin_dev'][0], 4)} | {fmt(k['kin_dev'][1], 4)} | {fmt(k['kin_dev'][2], 4)} | {fmt(k['inclinacao_loglog'], 4)} |")
    L.append("\n### TAB_BETA_TAU\n")
    L.append("| Combinacao (c_w = 0,08) | niveis de dt usados | beta(0,05) | beta(0,0125) | beta(0,003) | inclinacao log-log |\n|---|---|---|---|---|---|")
    for s_ in json.load(open(os.path.join(RES, "comparacao_beta_tau.json")))["dados"]:
        L.append(f"| {s_['combo']} | {fmt(s_['nivel_dt'])} | {fmt(s_['beta_interp'][0], 4)} | {fmt(s_['beta_interp'][1], 4)} | {fmt(s_['beta_interp'][2], 4)} | {fmt(s_['inclinacao_loglog'], 4)} |")
    L.append("\n### TAB_AGUA_FIM\n")
    L.append("| Conjunto | c_g | omega_r | c_w | tau | C no fim | water_err (fim) | phi_fim (C_fim - 1)/w0 |\n|---|---|---|---|---|---|---|---|")
    for (conj, cgt, omt) in CS.COMBOS_FISICO:
        for cwn in ("decl", "ef"):
            for tau in (0.2, 0.05):
                m = finest(M, conj, cgt, omt, cwn, tau)
                if m:
                    L.append(f"| {conj} | {fmt(m['c_g'], 4)} | {fmt(m['omega_r'], 5)} | {cwn} = {fmt(m['c_w'], 5)} | {tau:g} | {fmt(m['C_fim'], 8)} | "
                             f"{fmt(m['water_err_fim'], 3)} | {fmt(m['water_err_identidade'], 3)} |")
    L.append("\n### TAB_ENTRE\n")
    L.append("| Conjunto | omega_r | c_g | fator de base previsto | r_ef | r_aq | r_aq previsto = r_ef/fator_aw | r_decl | 1/r_decl |\n|---|---|---|---|---|---|---|---|---|")
    for tag in ("S1", "S1co2"):
        r = resum.get(tag)
        if r:
            L.append(f"| {tag} | {fmt(r['omega_r'], 5)} | {fmt(r['c_g'], 4)} | {fmt(r['fator_base_previsto'], 5)} | {fmt(r['r_ef'], 5)} | "
                     f"{fmt(r['r_aq'], 5)} | {fmt(r['r_ef'] / resum['fator_aw'], 5)} | {fmt(r['r_decl'], 4)} | {fmt(1 / r['r_decl'], 4)} |")
    EX = tabela_extra()
    L.append("\n### TAB_ALINHAMENTO\n")
    L.append("| Rodada deslocada (dt0 = t_seca,est/1000.7) | dt/tau | f*/passo | eps | Razao do inicio, dt0 = t_seca,est/1000 (f* na grade) | Razao do inicio, deslocada | (1 - eps) R0 | n_cuts |\n|---|---|---|---|---|---|---|---|")
    for x in sorted(EX, key=lambda m: m["id"]):
        ref = um(M, conjunto=x["conjunto"], cg_tipo=x["cg_tipo"], om_tipo=x["om_tipo"], cw_nome=x["cw_nome"], tau=x["tau"], nivel_dt=x["nivel_dt"])
        L.append(f"| `{x['id']}` | {fmt(x['dt_sobre_tau'], 3)} | {fmt(x['f_star_em_passos'], 6)} | {fmt(x['eps_fstar'], 3)} | {fmt(ref['d_over_bound'], 4) if ref else '-'} | "
                 f"{fmt(x['d_over_bound'], 4)} | {fmt(x['razao_fechada'], 4)} | {x['n_cuts']} |")
    EP = tabela_eps()
    if EP:
        epsv = sorted({e["eps_pedido"] for e in EP})
        L.append("\n### TAB_EPS\n")
        L.append("| Referencia | dt/tau | K | R0 = K (1 + r)/(K + r) | 1 - 1/R0 | " + " | ".join(f"eps = {e:g}" for e in epsv) + " |\n|---|---|---|---|---|" + "---|" * len(epsv))
        for rf_ in sorted({e["ref"] for e in EP}, key=lambda r: -[e for e in EP if e["ref"] == r][0]["dt_sobre_tau"]):
            ee = {e["eps_pedido"]: e for e in EP if e["ref"] == rf_}
            e0 = next(iter(ee.values()))
            cel_ = " | ".join(((f"{ee[v]['razao']:.4f} (corte)" if ee[v]["cortes_nesta_rodada"] > 0 else
                                f"**{ee[v]['razao']:.4f}**" if ee[v]["razao"] > 1.0 else f"{ee[v]['razao']:.4f}") if v in ee else "-") for v in epsv)
            L.append(f"| `{rf_}` | {fmt(e0['dt_sobre_tau'], 3)} | {fmt(e0['K'], 4)} | {fmt(e0['R0_fechado'], 5)} | {fmt(1 - 1 / e0['R0_fechado'], 4)} | {cel_} |")
    ST = solver_resumo()
    if ST:
        PC = ST["por_caso"]
        L.append("\n### TAB_SOLVER_CASOS\n")
        L.append("| Rodada (selecionadas) | salt_err, padrao armazenado (rtol 1e-9, atol 1e-11) | 1e-10 / 1e-12 | 1e-11 / 1e-13 | 1e-12 / 1e-13 | 1e-12 / 1e-12 | 1e-13 / 1e-13 | sal da celula 0, padrao | sal da celula 0, 1e-12 / 1e-13 | cortes (padrao / 1e-12 / 1e-13) | iteracoes por solve (padrao / 1e-12 / 1e-13) |\n|---|---|---|---|---|---|---|---|---|---|---|")
        for cid in ST["selecionados"]:
            e = PC.get(cid)
            if not e or "L9" not in e or ST["tight_todas"]["nivel"] not in e:
                continue
            RF = ST["tight_todas"]["nivel"]
            FL_ = json.load(open(os.path.join(RES, "solver_tight", "falhas_newton.json"))).get(cid, {})
            fm = lambda n: fmt(e[n]["salt_err_modelo"], 3) if n in e else ("falhou" if n in FL_ else "-")          # noqa: E731
            L.append(f"| `{cid}` | {fmt(e['armazenado']['salt_err_modelo'], 3)} | {fm('L10')} | {fm('L11')} | {fm('L12')} | {fm('L12b')} | {fm('L13')} | "
                     f"{fmt(e['armazenado']['salt_err_celula_max'], 3)} | {fmt(e[RF]['salt_err_celula_max'], 3)} | {e['L9']['n_cuts']} / {e[RF]['n_cuts']} | "
                     f"{e['L9']['its_por_solve']:.3f} / {e[RF]['its_por_solve']:.3f} |")
        Tt = ST["tight_todas"]
        L.append("\n### TAB_SOLVER_FIS\n")
        L.append(f"| Metrica | desvio relativo maximo, 14 selecionadas, 1e-11 / 1e-13 contra o padrao | 1e-12 / 1e-13 | 1e-13 / 1e-13 | desvio maximo, {Tt['n_rodadas']} rodadas, 1e-12 / 1e-13 (1e-12 / 1e-12 onde 1e-13 falha) contra o armazenado | rodada do maximo |\n|---|---|---|---|---|---|")
        dv = ST["desvio_fisicas_contra_L9"]
        for k in ST["primarias"]:
            g = lambda n: fmt(dv[n]["max_desvio_rel"].get(k), 2) if k in dv.get(n, {}).get("max_desvio_rel", {}) else "-"          # noqa: E731
            L.append(f"| `{k}` | {g('L11')} | {g(Tt['nivel'])} | {g('L13')} | {fmt(Tt['max_desvio_rel_fisicas_contra_armazenado'].get(k), 2)} | `{Tt['pior_caso'].get(k, '-')}` |")
        L.append("\n### TAB_SOLVER_ERROS\n")
        L.append("| Metrica de erro (maximo sobre as rodadas) | padrao armazenado | rtol 1e-12, atol 1e-13 (1e-12 onde 1e-13 falha); rodada do maximo | todas com atol 1e-12 (L12b) |\n|---|---|---|---|")
        for k in ("salt_err_modelo", "salt_err_celula_max", "ceil_dev", "ceil5tau_dev", "salt_seca_rel", "salt_5tau_rel", "bal_CO2_max", "water_err_max", "g99_ident_err", "water_err_identidade", "water_err_modelo_global"):
            a_, b_ = Tt["erros_max_armazenado"].get(k), Tt["erros_max_tight"].get(k)
            c_ = ST["L12b_todas"]["erros_max_tight"].get(k)
            if a_ and b_:
                L.append(f"| `{k}` | {fmt(a_[0], 3)} | {fmt(b_[0], 3)} (`{b_[1]}`) | {fmt(c_[0], 3) if c_ else '-'} |")
    open(os.path.join(RES, "tabelas_leiame.md"), "w").write("\n".join(L) + "\n")


def figuras(M, der, resum):
    sty = vc.estilo()
    import matplotlib.pyplot as plt
    cor = {0.2: sty[0], 0.05: sty[1], 0.0125: sty[2], 0.003: sty[3]}
    # --- Fig 1: ramo X contra f_V, S1co2 (omega_r = omega_0), c_w = 0.08, quatro tau, contra PHREEQC e forma fechada
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    s1c = CS.conjuntos()["S1co2"]
    pq = der["B1"]["com_co2"]["curva"]
    for tau in CS.TAUS:
        m = finest(M, "S1co2", "S", "0", "decl", tau)
        if not m:
            continue
        meta, D = MT.carrega(m["id"])
        S0l = D["S_l"][0]
        fV = 1 - D["S_l"] / S0l
        X = (D["phi"] * D["A"] + D["Sa"]) / (CS.PHI0 * S0l)
        ax[0].plot(fV, X, color=cor[tau], label=f"saltfines, $\\tau$ = {tau:g}")
    fs = np.linspace(0, 1, 200)
    ax[0].plot(fs, np.maximum(0, s1c["omega_0"] - s1c["c_s"] * (1 - fs)), "k--", lw=1, label="closed form ($\\tau\\to0$)")
    ax[0].plot(pq["f_V"], pq["X"], "o", ms=2.5, color="gray", label="PHREEQC (CO$_2$, B1)")
    ax[0].set_xlabel("Brine volume fraction evaporated, $f_V$ (-)")
    ax[0].set_ylabel("Crystal volume per initial brine volume, $X$ (-)")
    ax[0].set_xlim(0.45, 1.0)
    ax[0].set_title("Salt branch, S1co2, $c_w$ = 0.08", fontsize=9)
    ax[0].legend(fontsize=7)
    for tau in CS.TAUS:
        m = finest(M, "S1co2", "S", "0", "decl", tau)
        if not m:
            continue
        meta, D = MT.carrega(m["id"])
        G = CS.U * D["t"] / (CS.PHI0 * CS.DX * D["S_l"][0])
        ax[1].plot(G, D["Y"], color=cor[tau], label=f"$\\tau$ = {tau:g}")
    ax[1].axvline(m["G_eq"], color="k", ls="--", lw=1)
    ax[1].text(m["G_eq"], 0.02, " $G_{eq}$", fontsize=8)
    ax[1].set_xlabel("Dry CO$_2$ per initial brine volume, $G$ (-)")
    ax[1].set_ylabel("Dissolved salt, $Y$ (-)")
    ax[1].set_xlim(0, 12)
    ax[1].set_title("Dissolved salt remaining at $S_l = 0$ (phantom)", fontsize=9)
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_ramo_sal.png"))
    plt.close(fig)
    # --- Fig 2: beta contra tau
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    for k, (conj, cgt, omt) in enumerate(CS.COMBOS):
        bs = [finest(M, conj, cgt, omt, "decl", tau) for tau in CS.TAUS]
        if all(bs):
            ax[0].loglog(CS.TAUS, [b["beta_interp"] for b in bs], "o-", ms=3, lw=1, label=f"{conj}, $c_g$:{cgt}, $\\omega_r$:{omt}")
    xs = np.array([0.003, 0.2])
    ax[0].loglog(xs, 0.6 * xs / 0.2 * 0.7, "k--", lw=1, label="slope 1")
    ax[0].set_xlabel("$\\tau_{salt}$"); ax[0].set_ylabel("$\\beta = (G_{dry} - G_{eq})/(G_{ph} - G_{eq})$")
    ax[0].set_title("Position in the closed-form band ($c_w$ = 0.08)", fontsize=9)
    ax[0].legend(fontsize=6)
    for cwn, st in (("decl", "-"), ("aq", "--"), ("ef", ":")):
        bs = [finest(M, "S1", "S", "r", cwn, tau) for tau in CS.TAUS]
        if all(bs):
            ax[1].loglog(CS.TAUS, [max(b["beta_interp"], 1e-9) for b in bs], "o" + st, ms=3, label=f"S1, $c_w$: {cwn}")
    ax[1].set_xlabel("$\\tau_{salt}$"); ax[1].set_ylabel("$\\beta$")
    ax[1].set_title("S1: declared, aquifer and effective $c_w$", fontsize=9)
    ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig2_beta_tau.png")); plt.close(fig)
    # --- Fig 3: CO2 por agua: PHREEQC B3 contra saltfines (S1) com c_w,aq e c_w,ef
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    B3 = der["B3"]
    V0, Vm = der["entradas_V01"]["V0_cm3_kgw"], der["entradas_V01"]["Vm_CO2_seco_PR"]
    Gpq = np.array(B3["curva"]["n"]) * Vm / V0
    ax[0].plot(Gpq, B3["curva"]["f_W"], "k-", lw=2, label="PHREEQC B3 (dry CO$_2$ packets)")
    for cwn, sty_ in (("aq", "--"), ("ef", "-")):
        m = finest(M, "S1", "S", "r", cwn, 0.003)
        if m:
            meta, D = MT.carrega(m["id"])
            G = CS.U * D["t"] / (CS.PHI0 * CS.DX * D["S_l"][0])
            fW = 1 - D["w_liq"] / D["w_liq"][0]
            ax[0].plot(G, fW, sty_, color=sty[1 if cwn == "aq" else 2], label=f"saltfines S1, $c_w$ {cwn} = {m['c_w']:.5f}")
    ax[0].set_xlabel("Dry CO$_2$ per initial brine volume, $G$ (-)"); ax[0].set_ylabel("Water fraction removed, $f_W$ (-)")
    ax[0].set_xlim(0, 700); ax[0].set_ylim(0, 1.02)
    ax[0].legend(fontsize=7)
    ax[0].set_title("Drying throughput", fontsize=9)
    ax[1].plot(B3["curva"]["f_W"], B3["curva"]["y"], "k-", label="PHREEQC $y_{H_2O}$ per packet")
    ax[1].axhline(der["entradas_V01"]["y_m0_V01"], color="gray", ls="--", label="$y_0$ (constant closure)")
    ax[1].set_xlabel("Water fraction removed, $f_W$ (-)"); ax[1].set_ylabel("Water mole fraction in the gas, $y_{H_2O}$")
    ax[1].legend(fontsize=7); ax[1].set_title("The $a_w$ effect (not in saltfines)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig3_vazao_secagem.png")); plt.close(fig)
    # --- Fig 4: ordem em dt e fantasma
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    for (conj, cgt, omt, cwn), ls in zip([x for x in CS.REFINO_DT if x[3] == "decl"], ("-", "--")):
        for tau, mk in zip(CS.TAUS, "osd^"):
            ms = [um(M, conjunto=conj, cg_tipo=cgt, om_tipo=omt, cw_nome=cwn, tau=tau, nivel_dt=n) for n in (0, 1, 2)]
            if all(ms):
                xref = 2.0 * ms[2]["X_t800"] - ms[1]["X_t800"]          # Richardson de ordem 1
                ax[0].loglog([x["dt"] for x in ms], [abs(x["X_t800"] - xref) + 1e-14 for x in ms], mk + ls, ms=3, lw=0.7,
                             color=cor[tau], label=(f"$\\tau$ = {tau:g}" if conj == "S0" else None))
    xs = np.array([2e-4, 1e-3])
    ax[0].loglog(xs, 4e-5 * xs / 1e-3, "k:", lw=1, label="slope 1")
    ax[0].set_xlabel("dt"); ax[0].set_ylabel("$|X(t^*; dt) - X_{ref}(t^*)|$, $X_{ref} = 2X(dt_0/4) - X(dt_0/2)$")
    ax[0].set_title("Time-step convergence, $c_w$ = 0.08 (S0 solid, S1 dashed)", fontsize=9)
    ax[0].legend(fontsize=7)
    sub = [m for m in M if m["tau"] > 0.01 and m.get("G_excesso_previsto_interp") and m["dt_sobre_tau"] <= 0.1]
    if sub:
        xp = [m["G_excesso_previsto_interp"] for m in sub]
        ym = [m["G_excesso_medido_interp"] for m in sub]
        ax[1].loglog(xp, ym, "o", ms=3)
        lim = [min(xp) * 0.7, max(xp) * 1.3]
        ax[1].loglog(lim, lim, "k--", lw=1)
    ax[1].set_xlabel("Predicted $(1 - c_w)\\,\\phi_x Y_x/(c_w \\phi_0 S_{l0})$"); ax[1].set_ylabel("Measured $G_{dry} - G_{eq}$")
    ax[1].set_title("Excess gas vs balance identity ($\\tau$ > 0.01, dt/$\\tau$ $\\leq$ 0.1)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig4_ordem_dt_fantasma.png")); plt.close(fig)
    # --- Fig 5: series da celula (S1co2, tau 0.05 e 0.003) e erro de agua
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    for tau, ls in ((0.05, "-"), (0.003, "--")):
        m = finest(M, "S1co2", "S", "0", "decl", tau)
        if not m:
            continue
        meta, D = MT.carrega(m["id"])
        G = CS.U * D["t"] / (CS.PHI0 * CS.DX * D["S_l"][0])
        for k, (nm, col) in enumerate((("S_l", sty[0]), ("Y", sty[1]), ("A", sty[2]), ("Sa", sty[3]))):
            ax[0].plot(G, D[nm], ls, color=col, label=(f"{nm}" if tau == 0.05 else None), lw=1.2)
        inv0 = meta["inv_w0_celula"]
        ax[1].plot(G, D["w_liq"] / D["w_liq"][0], ls, color=sty[0], label=f"liquid water $w/w_0$, $\\tau$ = {tau:g}")
    ax[0].set_xlabel("$G$ (-)"); ax[0].set_ylabel("Field value (-)"); ax[0].set_xlim(0, 12)
    ax[0].set_title("S1co2, $c_w$ = 0.08 ($\\tau$ = 0.05 solid, 0.003 dashed)", fontsize=9); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("$G$ (-)"); ax[1].set_ylabel("$w/w_0$ (-)"); ax[1].set_xlim(9.5, 11.5); ax[1].set_ylim(-0.1, 0.15)
    ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set_title("Liquid water goes negative at $S_l = 0$", fontsize=9); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig5_series_celula.png")); plt.close(fig)
    # --- Fig 6: razao do inicio contra eps (varredura), (1 - eps) R0 e as rodadas dos conjuntos principal e de controle
    EP = [e for e in tabela_eps() if e["cortes_nesta_rodada"] == 0]
    if EP:
        fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
        refs_ = sorted({e["ref"] for e in EP}, key=lambda r: -[e for e in EP if e["ref"] == r][0]["dt_sobre_tau"])
        ee = np.linspace(0, 1, 50)
        for k, rf_ in enumerate(refs_):
            L_ = sorted([e for e in EP if e["ref"] == rf_], key=lambda e: e["eps_real"])
            R0_ = L_[0]["R0_fechado"]
            col = sty[k % len(sty)]
            ax[0].plot(ee, (1 - ee) * R0_, "-", color=col, lw=0.9)
            ax[0].plot([e["eps_real"] for e in L_], [e["razao"] for e in L_], "o", ms=3.5, color=col,
                       label=f"{rf_.split('_cw')[0]} {rf_.split('_cw')[1].split('_')[0]}, dt/$\\tau$ = {L_[0]['dt_sobre_tau']:.3g}")
        ax[0].axhline(1.0, color="k", ls="--", lw=1)
        ax[0].set_xlabel("Position of $f^*_V$ inside the step, $\\varepsilon$ (-)")
        ax[0].set_ylabel("$\\delta/(|df_V/dt|\\,dt)$ (-)")
        ax[0].set_title("Onset ratio: points = new short runs, lines = $(1-\\varepsilon)R_0$", fontsize=9)
        ax[0].legend(fontsize=5.5)
        xs_ = [m["eps_fstar"] for m in M if m.get("d_over_bound") is not None]
        ys_ = [m["d_over_bound"] / m["R0_fechado"] for m in M if m.get("d_over_bound") is not None]
        ax[1].plot(xs_, ys_, "o", ms=3, color=sty[0], label="108 main runs")
        xe_ = [m["eps_fstar"] for m in tabela_extra()]
        ye_ = [m["d_over_bound"] / m["R0_fechado"] for m in tabela_extra()]
        ax[1].plot(xe_, ye_, "s", ms=3, color=sty[1], label="14 alignment-control runs")
        ax[1].plot(ee, 1 - ee, "k-", lw=1, label="$1-\\varepsilon$")
        ax[1].set_xlabel("$\\varepsilon$ (-)"); ax[1].set_ylabel("ratio / $R_0(dt/\\tau)$ (-)")
        ax[1].set_title("All stored runs collapse on $1-\\varepsilon$", fontsize=9)
        ax[1].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig6_inicio_eps.png")); plt.close(fig)

    # --- Fig 7: origem do piso de salt_err (patch P3, Newton apertado)
    ST = solver_resumo()
    if ST and ST["selecionados"]:
        PC = ST["por_caso"]
        niv = (("L9", 1e-9), ("L10", 1e-10), ("L11", 1e-11), ("L12", 1e-12), ("L13", 1e-13))
        fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.9))
        for cid in ST["selecionados"]:
            e = PC.get(cid)
            if not e:
                continue
            xs_ = [r for n, r in niv if n in e]
            ys_ = [max(abs(e[n]["salt_err_modelo"]), 1e-17) for n, r in niv if n in e]
            ax[0].loglog(xs_, ys_, "-o", ms=3, lw=0.8, color=sty[0], alpha=0.55)
            if "L12b" in e:
                ax[0].loglog([1e-12], [max(abs(e["L12b"]["salt_err_modelo"]), 1e-17)], "s", ms=4, mfc="none", color=sty[1], alpha=0.8,
                             label="L12b (atol $10^{-12}$)" if cid == ST["selecionados"][0] else None)
        ax[0].axhline(1e-12, color="k", ls="--", lw=1, label="matrix criterion $10^{-12}$")
        ax[0].set_xlabel("SNES (rtol, atol) per level: L9 ($10^{-9}$, $10^{-11}$; default), L10 ($10^{-10}$, $10^{-12}$),\nL11 ($10^{-11}$, $10^{-13}$), L12 ($10^{-12}$, $10^{-13}$), L13 ($10^{-13}$, $10^{-13}$)", fontsize=7)
        ax[0].set_ylabel("|salt_err| (-)")
        ax[0].invert_xaxis(); ax[0].legend(fontsize=7)
        ax[0].set_title("Salt-balance error vs Newton tolerance (selected runs)", fontsize=9)
        wid = ST["selecionados"][0]
        f9 = os.path.join(RES, "solver_tight", "L9", wid + ".newton.npz")
        if os.path.exists(f9):
            z = np.load(f9)
            inv0 = ST["por_caso"][wid]["L9"]  # noqa: F841
            nj = json.load(open(os.path.join(RES, "solver_tight", "L9", wid + ".newton.json")))
            i0 = nj["inv_salt0_global"]
            xr, yr = z["drf_salt"] / i0, z["res_salt"] / i0
            ax[1].plot(xr, yr, ".", ms=2.5, color=sty[1])
            lim = max(np.abs(xr).max(), np.abs(yr).max()) * 1.1
            ax[1].plot([-lim, lim], [-lim, lim], "k-", lw=0.8)
            ax[1].set_xlabel("$[\\Delta\\mathrm{inv} + dt\\,\\mathrm{out}]/\\mathrm{inv}_0$ per step"); ax[1].set_ylabel("$dt\\,\\sum F_{Y,A,Sa}/\\mathrm{inv}_0$ per step")
            ax[1].set_title(f"Per-step drift = Newton residual ({wid.split('_cwdecl')[0]}, default solver)", fontsize=8)
        fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig7_solver_tight.png")); plt.close(fig)


if __name__ == "__main__":
    main()
