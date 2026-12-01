"""Cineticas de liberacao, reacao e captura.

Todas as taxas estao em volume por volume TOTAL de rocha por unidade de tempo,
o que as torna diretamente somaveis nas leis de conservacao de `equations.py`.
A estequiometria e absorvida aqui (`solute_source`, `fines_release`), de modo
que as fontes na tabela de equacoes sejam somas de taxas nomeadas e possam ser
lidas ao lado das equacoes do texto.
"""

from dataclasses import dataclass
from typing import Any, Mapping

import firedrake as fd

from .parameters import Params
from .state import Constants, State
from .uflutils import clip, power


@dataclass(frozen=True)
class Rates:
    """Taxas do modelo (expressoes UFL)."""

    # sal: cristalizacao reversivel
    cry: Any            # nucleacao e crescimento a partir da supersaturacao
    dis_susp: Any       # redissolucao dos cristais SUSPENSOS
    dis_ret: Any        # redissolucao dos cristais RETIDOS
    # captura
    ret_salt: Any       # filtracao + encalhe dos cristais
    ret_fines: Any      # filtracao + encalhe dos finos
    # dissolucao mineral (sinal duplo: dissolve e re-precipita)
    dissolution: Any    # r_d, volume de rocha dissolvida
    solute_source: Any  # gamma r_d
    fines_release: Any  # alpha r_d^+
    # destacamento por menisco
    detach: Any         # r_men
    # portas de capacidade, expostas para diagnostico
    g_pore: Any
    g_rock: Any
    theta_dry: Any


def compute_rates(fields: Mapping[str, Any], st: State, p: Params,
                  k: Constants, speed=None) -> Rates:
    """Monta todas as taxas a partir do estado local.

    `speed` e o modulo da velocidade de Darcy, que entra na lei de filtracao.
    No caso 1D e a constante prescrita; num escoamento 2D varia no espaco e a
    captura fica naturalmente mais intensa perto do poco, onde a velocidade e
    maior. Omitido, cai no valor uniforme de `Params`.
    """
    A, P = fields["A"], fields["P"]
    Y, M, N = fields["Y"], fields["M"], fields["N"]
    sigma_s, sigma_f = fields["Sa"], fields["Sf"]
    one, phi, S_l = k.one, st.phi, st.S_l

    # -- portas de capacidade de poro, as unicas do modelo -------------------
    # Tudo o que FECHA poro (retencao, re-precipitacao) passa por g_pore;
    # tudo o que ABRE poro (dissolucao) passa por g_rock.
    g_pore = clip((phi - k.phi_min) / (k.phi0 - k.phi_min))
    g_rock = clip((k.phi_max - phi) / (k.phi_max - k.phi0))

    # -- (a) cristalizacao e redissolucao do sal ----------------------------
    # Psi e o excesso de sal dissolvido sobre a solubilidade, medido por volume
    # total. E LINEAR nas incognitas: nao ha divisao por S_l, e quando a
    # salmoura seca (S_l -> 0) todo o sal dissolvido precipita, sem
    # singularidade. A redissolucao consome primeiro o estoque suspenso e
    # depois o retido, cada parcela limitada pelo que existe.
    tau_s = fd.Constant(p.tau_salt)
    Psi = phi * (Y - k.c_s * S_l)
    deficit = fd.max_value(-Psi, 0.0)
    cry = fd.max_value(Psi, 0.0) / tau_s
    dis_susp = fd.min_value(deficit, phi * A) / tau_s
    dis_ret = fd.min_value(fd.max_value(-Psi - phi * A, 0.0), sigma_s) / tau_s

    # -- (b) captura: filtracao profunda + encalhe na secagem ---------------
    # O primeiro termo e a lei classica dsigma/dt = lambda x (fluxo de
    # particulas). O segundo deposita o que restou suspenso quando o portador
    # liquido evapora; sem ele, cristais ficariam suspensos numa fase que ja
    # nao existe.
    # lam_amp e o acoplamento entre os dois canais: o solido ja retido estreita
    # as gargantas e aumenta a probabilidade de captura do que vem depois.
    lam_amp = one + fd.Constant(p.b_lambda) * (sigma_s + sigma_f) / k.phi0
    theta_dry = clip(one - S_l / fd.Constant(p.sl_film))
    u_mag = fd.Constant(abs(p.u_darcy)) if speed is None else speed
    tau_st = fd.Constant(p.tau_strand)

    def captura(lam0: float, psi, X, chi):
        # O encalhe e deposicao por desaparecimento do PORTADOR, e quem
        # desaparece na secagem e a salmoura. So a fracao (1 - chi) do
        # inventario viaja nela, entao so ela encalha; o que o gas carrega
        # continua em suspensao, porque o gas nao some. Com chi_salt = 0 o
        # termo age integralmente sobre os cristais e com chi_fines = 1 nao
        # age sobre os finos, que e o que o texto do Cap. 2 sempre afirmou.
        # O interruptor e um ramo de Python, nao um Constant no grafo: com o
        # padrao (ligado) a expressao e identica a de antes dele existir.
        filtracao = fd.Constant(lam0) * lam_amp * u_mag * psi * X
        if not p.use_stranding:
            return g_pore * filtracao
        return g_pore * (filtracao + (one - chi) * phi * X * theta_dry / tau_st)

    ret_salt = captura(p.lambda_salt, st.psi_salt, A, k.chi_salt)
    ret_fines = captura(p.lambda_fines, st.psi_fines, P, k.chi_fines)

    # -- (c) dissolucao mineral dirigida pela acidificacao ------------------
    # A solubilidade do mineral cresce com o CO2 dissolvido na salmoura. Um
    # unico termo com sinal cobre os tres comportamentos: dissolve onde a
    # salmoura esta acidificada e subsaturada, re-precipita onde ela seca
    # (S_l -> 0) e re-precipita onde o soluto e levado para agua nao
    # acidificada. Isso dispensa os indicadores de zona reativa e as portas de
    # dry-out que uma formulacao com precipitacao instantanea exige.
    # Com c_g = 0 (CO2 nao dissolve) nao ha acidificacao e c_eq e zero; a
    # divisao daria 0/0. Ramo de Python: para todo c_g > 0 a expressao e a de
    # sempre, sem nenhum no a mais no grafo.
    c_eq = k.c_e * st.chi / k.c_g if p.c_g > 0.0 else fd.Constant(0.0)
    drive = phi * (c_eq * S_l - M) / fd.Constant(p.eps_diss * p.gamma_diss)
    r_d = (fd.max_value(drive, 0.0) * g_rock
           + fd.min_value(drive, 0.0) * g_pore)

    # -- (d) destacamento por menisco (MRF de Kamyabi) ----------------------
    # N e o inventario de finos ainda ADERIDOS. O avanco da drenagem reduz a
    # retencao maxima admissivel e o excedente e destacado de forma
    # irreversivel. Como o inventario e uma incognita conservada, nenhum
    # caminho de s_hat consegue liberar mais do que sigma_ai.
    N_eq = k.sigma_ai * (one - power(st.s_hat, p.b_mrf))
    detach = (fd.max_value(N - N_eq, 0.0) / fd.Constant(p.tau_men)
              if p.use_meniscus else fd.Constant(0.0))

    return Rates(
        cry=cry, dis_susp=dis_susp, dis_ret=dis_ret,
        ret_salt=ret_salt, ret_fines=ret_fines,
        dissolution=r_d,
        solute_source=fd.Constant(p.gamma_diss) * r_d,
        # a re-precipitacao nao reabsorve finos ja suspensos: so a parte
        # positiva da taxa libera particulas
        fines_release=fd.Constant(p.alpha_diss) * fd.max_value(r_d, 0.0),
        detach=detach,
        g_pore=g_pore, g_rock=g_rock, theta_dry=theta_dry,
    )
