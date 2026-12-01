"""Estado local: flash gas-salmoura, mobilidades e portadores.

Este modulo converte as variaveis CONSERVADAS em tudo o que os fechamentos e o
residuo precisam saber sobre um ponto do dominio. Nao ha nenhum `conditional`
aqui: os tres regimes (salmoura, bifasico, dry-out) saem de min/max.

    z     = C/q                                fracao de CO2 no fluido
    s_hat = clip((z - c_g)/a, 0, 1)            saturacao de gas normalizada
    chi   = min(z, c_g)                        CO2 dissolvido na salmoura
    w_g   = min(c_w, 1 - z)                    agua no gas

A identidade  S_g (1 - w_g) + S_l chi == C  vale nos tres regimes (verificada
em `verification.flash_identity_error`), o que e o que permite eliminar os
quatro ramos aninhados que o flash com sal instantaneo exigia.
"""

from dataclasses import dataclass
from typing import Any, Mapping

import firedrake as fd

from . import relperm as relperm_mod
from .parameters import Params
from .uflutils import clip, power


@dataclass(frozen=True)
class Constants:
    """Constantes UFL do caso, montadas uma unica vez por modelo.

    Sao objetos `fd.Constant` e nao numeros para que possam ser reatribuidos
    sem recompilar o formulario, e ficam num dataclass em vez de num dicionario
    para que um nome errado falhe na hora, e nao com um `KeyError` no meio da
    montagem.
    """

    one: Any
    tiny: Any
    phi0: Any
    phi_min: Any
    phi_max: Any
    q_floor: Any
    s_min: Any
    c_g: Any
    c_w: Any
    c_s: Any
    c_e: Any
    a_flash: Any          # 1 - c_w - c_g: largura da janela bifasica
    mu_g: Any
    mu_l: Any
    beta_a: Any
    beta_f: Any
    chi_salt: Any         # arraste dos cristais pelo gas
    chi_fines: Any        # arraste dos finos pelo gas
    sigma_ai: Any
    split: float          # chi_d, expoente puro (nao entra como Constant)
    relperm: Any

    @classmethod
    def from_params(cls, p: Params) -> "Constants":
        c = fd.Constant
        return cls(
            one=c(1.0), tiny=c(p.tiny),
            phi0=c(p.porosidade), phi_min=c(p.phi_min), phi_max=c(p.phi_max),
            q_floor=c(p.q_floor), s_min=c(p.s_min),
            c_g=c(p.c_g), c_w=c(p.c_w), c_s=c(p.c_s), c_e=c(p.c_e),
            a_flash=c(1.0 - p.c_w - p.c_g),
            mu_g=c(p.visc_gas), mu_l=c(p.visc_water),
            beta_a=c(p.beta_a), beta_f=c(p.beta_f),
            chi_salt=c(p.chi_gas_salt), chi_fines=c(p.chi_gas_fines),
            sigma_ai=c(p.sigma_ai),
            split=float(p.gas_damage_split),
            relperm=relperm_mod.from_params(p),
        )


@dataclass(frozen=True)
class State:
    """Estado algebrico num ponto (todos os campos sao expressoes UFL)."""

    phi: Any        # porosidade aberta ao fluido, por volume total
    q: Any          # fracao do poro ocupada por gas + salmoura
    z: Any          # fracao de CO2 no fluido
    s_hat: Any      # saturacao de gas normalizada por q
    S_g: Any
    S_l: Any
    chi: Any        # CO2 dissolvido na salmoura
    w_g: Any        # agua no gas
    krg: Any
    krw: Any
    f: Any          # fluxo fracionario do gas
    lam_t: Any      # mobilidade total
    R_dmg: Any      # 1 + beta_a sigma_s + beta_f sigma_f
    psi_l: Any      # portador dos solutos: (1 - f)/S_l
    psi_g: Any      # portador do gas: f/S_g
    psi_salt: Any   # portador dos cristais
    psi_fines: Any  # portador dos finos
    F_C: Any        # fluxo fracionario do componente CO2
    omega: Any      # salinidade da salmoura (diagnostico)


def phase_state(fields: Mapping[str, Any], k: Constants) -> State:
    """Estado local a partir das variaveis conservadas.

    `fields` mapeia nome -> expressao UFL, seja o valor de celula, seja o valor
    ja restrito a montante de uma faceta. Aceitar um mapa em vez de uma tupla
    posicional evita o acoplamento com a ordem dos campos no espaco misto.
    """
    C, Y, A, P = fields["C"], fields["Y"], fields["A"], fields["P"]
    sigma_s, sigma_f, delta = fields["Sa"], fields["Sf"], fields["D"]
    one = k.one

    # --- particao do volume -------------------------------------------------
    phi = fd.max_value(k.phi0 + delta - sigma_s - sigma_f, k.phi_min)
    q = fd.max_value(one - A - P, k.q_floor)
    z = clip(C / q)

    # --- flash gas-salmoura, sem ramos --------------------------------------
    s_hat = clip((z - k.c_g) / k.a_flash)
    S_g, S_l = s_hat * q, (one - s_hat) * q
    chi = fd.min_value(z, k.c_g)
    w_g = fd.min_value(k.c_w, one - z)

    # --- mobilidades --------------------------------------------------------
    krg, krw = k.relperm(s_hat, one - s_hat)
    R_dmg = one + k.beta_a * sigma_s + k.beta_f * sigma_f
    krg_eff = krg / power(R_dmg, k.split)      # parcela seletiva ao gas
    lam_g, lam_l = krg_eff / k.mu_g, krw / k.mu_l
    lam_t = fd.max_value(lam_g + lam_l, k.tiny)
    f = lam_g / lam_t

    # --- portadores (velocidade intersticial dividida por u) ----------------
    # Na zona seca krw = 0, entao psi_l -> 0 e tudo o que viaja so na agua
    # para junto com ela. Os finos continuam porque o gas os arrasta.
    psi_l = (one - f) / fd.max_value(S_l, k.s_min)
    psi_g = f / fd.max_value(S_g, k.s_min)

    return State(
        phi=phi, q=q, z=z, s_hat=s_hat, S_g=S_g, S_l=S_l, chi=chi, w_g=w_g,
        krg=krg, krw=krw, f=f, lam_t=lam_t, R_dmg=R_dmg,
        psi_l=psi_l, psi_g=psi_g,
        # Particao CONVEXA, nao soma. chi e a fracao do inventario suspenso
        # que viaja no gas, e (1 - chi) a que viaja na salmoura: o portador e
        # a media ponderada das duas velocidades intersticiais e fica sempre
        # ENTRE elas. Somar as duas daria a cada particula a velocidade da
        # agua MAIS a do gas, e no caso base isso punha os finos acima da
        # fase mais rapida em 699 de 700 celulas do banco bifasico.
        psi_salt=(one - k.chi_salt) * psi_l + k.chi_salt * psi_g,
        psi_fines=(one - k.chi_fines) * psi_l + k.chi_fines * psi_g,
        F_C=f * (one - w_g) + (one - f) * chi,
        # Diagnostico apenas. Numa celula praticamente seca o quociente perde
        # sentido e e saturado em 1, valor maximo de uma fracao volumetrica.
        omega=fd.min_value(Y / fd.max_value(S_l, k.s_min), one),
    )


def porosity_of(fields: Mapping[str, Any], k: Constants):
    """Porosidade sem montar o estado inteiro.

    O nivel de tempo anterior entra na acumulacao apenas por `phi`; avaliar o
    flash completo so para obter esse numero acrescentaria cerca de um terco ao
    grafo de expressoes construido a cada passo.
    """
    return fd.max_value(k.phi0 + fields["D"] - fields["Sa"] - fields["Sf"],
                        k.phi_min)
