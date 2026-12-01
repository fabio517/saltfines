# -*- coding: utf-8 -*-
"""Utilidades das reanalises da revisao cega (rodada 1, 2026-11-19).

Tudo aqui e pos-processamento de campos ja gravados: sigma_s (Sa), sigma_f (Sf), poro aberto (D), mobilidade total
(lam_t) e saturacao de salmoura (S_l). Os coeficientes de dano nao realimentam o escoamento (gas_damage_split = 0 e
velocidade uniforme), entao skin e skin aparente de qualquer par (beta_s, beta_f) saem desses perfis. As expressoes sao
as de saltfines/observables.py, como em 08_ajuste_experimental/04_caso_base.py, com duas extensoes:

  mapa "linear"  r(x) = r_w + (r_s - r_w) x/L              (convencao da tese: preserva distancias)
  mapa "volume"  r(x)^2 = r_w^2 + (r_s^2 - r_w^2) x/L      (preserva o volume de poros varrido: e a coordenada em que o
                                                            problema radial hiperbolico equivale ao linear)

Fontes dos campos (fora deste repositorio, so leitura):
  R07  07_validacao_saltfines/caso_consistente/resultados   (TC-B da tese, sigma_ai = 0,04: CP-vazao; malhas CV-N*)
  R08  08_ajuste_experimental/resultados                    (TCB_sai004; run_R_* de Rostami; ajuste.json)
  R09  09_revisao_artigo/resultados                         (rodadas da revisao cega: B0 e sensibilidades)
  R10  10_verificacao_mrst/resultados                       (MRST: comparacao entre codigos e pressao capilar; versao 0.4)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
from pathlib import Path

import numpy as np

CCS = Path(RP.CCS_STR)
R07 = CCS / "07_validacao_saltfines/caso_consistente/resultados"
R08 = CCS / "08_ajuste_experimental/resultados"
R09 = CCS / "09_revisao_artigo/resultados"
R10 = CCS / "10_verificacao_mrst/resultados"
AQUI = Path(__file__).resolve().parent
OUT = RP.ANALISE_OUT                 # regenerated here; the stored copies stay in analise/resultados
OUT.mkdir(parents=True, exist_ok=True)
MAPAS = ("linear", "volume")


def carrega(base):
    """(npz, params, amostras com t > 0) de uma rodada gravada no leiaute de CP-vazao / TCB_sai004 / 09."""
    base = str(base)
    d = np.load(base + ".npz")
    j = json.load(open(base + ".json", encoding="utf-8"))
    am = [a for a in j["amostras"] if a["t"] > 0]
    assert len(am) == d["p_Sa"].shape[0], (base, len(am), d["p_Sa"].shape)
    return d, j["params"], am, j


def raio(x, p, mapa):
    """Raio que corresponde a posicao x do dominio linear, no mapa escolhido."""
    rw, rs, L = p["r_w"], p["r_skin"], p["domain_length"]
    if mapa == "linear":
        return rw + (rs - rw) * np.asarray(x) / L
    return np.sqrt(rw ** 2 + (rs ** 2 - rw ** 2) * np.asarray(x) / L)


def bordas(x, p):
    """Bordas das celulas, ou None se a malha e uniforme em x (o caso de todas as rodadas ate a rodada 2 da revisao).

    A unica malha nao uniforme e a de 09_revisao_artigo/roda_graduada.py, uniforme em ln r no mapa de volume:
    r_i = r_w (r_s/r_w)^(i/N), x_i = L (r_i^2 - r_w^2)/(r_s^2 - r_w^2). As bordas saem da formula e sao conferidas contra
    os centros gravados."""
    L, n = p["domain_length"], len(x)
    x = np.asarray(x)
    if np.max(np.abs(np.diff(x) - L / n)) < 1e-9 * L / n:
        return None
    rw, rs = p["r_w"], p["r_skin"]
    r = rw * (rs / rw) ** (np.arange(n + 1) / n)
    e = L * (r ** 2 - rw ** 2) / (rs ** 2 - rw ** 2)
    assert np.max(np.abs(0.5 * (e[1:] + e[:-1]) - x)) < 1e-9 * L, "malha nao uniforme que nao e a de roda_graduada.py"
    return e


def larguras(x, p):
    """Largura de cada celula."""
    e = bordas(x, p)
    return np.full(len(x), p["domain_length"] / len(x)) if e is None else np.diff(e)


def pesos(x, p, mapa):
    """Integral exata de dr/r em cada celula; a soma e ln(r_s/r_w) nos dois mapas."""
    e = bordas(x, p)
    if e is None:
        dx = p["domain_length"] / len(x)
        w = np.log(raio(x + dx / 2, p, mapa) / raio(x - dx / 2, p, mapa))
    else:
        w = np.log(raio(e[1:], p, mapa) / raio(e[:-1], p, mapa))
    assert abs(w.sum() - math.log(p["r_skin"] / p["r_w"])) < 1e-11
    return w


def kc(phi, p):
    phi0 = p["porosidade"]
    ph = np.maximum(phi, p["phi_min_ratio"] * phi0)
    return (ph / phi0) ** p["n_kc"] * ((1 - phi0) / (1 - ph)) ** 2


def lam_estendida(lam_t, S_l, p):
    """Mobilidade total com k_rg subindo linearmente de k_rg^max (em S_l = S_wr) ate 1 (em S_l = 0).

    No modelo, k_rg fica em k_rg^max abaixo de S_wr (S_e limitado a 1). Onde a salmoura e imovel, f = 1 para qualquer
    k_rg > 0, entao esta troca nao altera o transporte: so a mobilidade usada no skin aparente. So mexe nas celulas em
    que lam_t = k_rg^max / mu_g (S_e = 1)."""
    topo = p["krg_max"] / p["visc_gas"]
    sat = np.abs(lam_t - topo) <= 1e-9 * topo
    krg = p["krg_max"] + (1.0 - p["krg_max"]) * np.clip(1.0 - S_l / p["s_wr"], 0.0, 1.0)
    return np.where(sat, krg / p["visc_gas"], lam_t)


def indicadores(x, Sa, Sf, D, lam_t, p, bs, bf, mapa, sem_dissolucao=False):
    """Skin, skin aparente e suas parcelas para um par (beta_s, beta_f), num mapa."""
    phi0 = p["porosidade"]
    Dd = np.zeros_like(D) if sem_dissolucao else D
    k = kc(phi0 + Dd - Sa - Sf, p)
    kap = k / (1.0 + bs * Sa + bf * Sf)
    w = pesos(x, p, mapa)
    I = lambda f: float(np.sum(f * w))
    if bordas(x, p) is None:
        med = lambda f: float(np.mean(f))                      # media em x (malha uniforme: como sempre foi)
    else:
        lx = larguras(x, p)
        med = lambda f: float(np.sum(f * lx) / p["domain_length"])
    lam0 = p["krw_max"] / p["visc_water"]
    r = {"s": I(1 / kap - 1), "s_ap": I(lam0 / (kap * lam_t) - 1),
         "s_ap_sem_dano": I(lam0 / lam_t - 1),                 # mesma mobilidade, k = k0
         "dano_em_s_ap": I(lam0 / lam_t * (1 / kap - 1)),      # s_ap - s_ap_sem_dano
         "s_kc_sal": I(1 / kc(phi0 - Sa, p) - 1), "s_kc_finos": I(1 / kc(phi0 - Sf, p) - 1),
         "s_kc_dissolucao": I(1 / kc(phi0 + Dd, p) - 1), "s_kc": I(1 / k - 1),
         "s_bloqueio_sal": I(bs * Sa / k), "s_bloqueio_finos": I(bf * Sf / k),
         # coeficientes da forma afim s_ap = a + beta_s b_s + beta_f b_f (e o mesmo para s)
         "ap_a": I(lam0 / (lam_t * k) - 1), "ap_b_s": I(lam0 * Sa / (lam_t * k)), "ap_b_f": I(lam0 * Sf / (lam_t * k)),
         "s_b_s": I(Sa / k), "s_b_f": I(Sf / k),
         # impedancia do dominio linear (queda de pressao sobre a inicial), que nao depende de mapa
         "J_linear": med(lam0 / (kap * lam_t)), "J_linear_sem_dano": med(lam0 / lam_t),
         "k_harmonico": 1.0 / med(1 / kap)}
    r["s_sal"] = r["s_kc_sal"] + r["s_bloqueio_sal"]
    r["s_finos"] = r["s_kc_finos"] + r["s_bloqueio_finos"]
    r["s_nao_aditivo"] = r["s_kc"] - r["s_kc_sal"] - r["s_kc_finos"] - r["s_kc_dissolucao"]
    assert abs(r["s_sal"] + r["s_finos"] + r["s_kc_dissolucao"] + r["s_nao_aditivo"] - r["s"]) < 1e-9 * max(1, abs(r["s"]))
    assert abs(r["s_ap_sem_dano"] + r["dano_em_s_ap"] - r["s_ap"]) < 1e-9 * max(1, abs(r["s_ap"]))
    assert abs(r["ap_a"] + bs * r["ap_b_s"] + bf * r["ap_b_f"] - r["s_ap"]) < 1e-9 * max(1, abs(r["s_ap"]))
    return r


def x_frente(x, Sl, nivel=0.30):
    """Cruzamento de S_l = nivel a partir da entrada (criterio da tese, analisa_verificacao.x_D); 0 sem zona seca."""
    abaixo = Sl < nivel
    if not abaixo[0]:
        return 0.0
    k = int(np.argmax(~abaixo))
    return float(x[k - 1] + (nivel - Sl[k - 1]) * (x[k] - x[k - 1]) / (Sl[k] - Sl[k - 1]))


def grava(nome, obj):
    OUT.mkdir(exist_ok=True)
    with open(OUT / nome, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, ensure_ascii=False, sort_keys=True)
    print("gravado", OUT / nome)
