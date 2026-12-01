# -*- coding: utf-8 -*-
"""V05 - onda progressiva do modelo continuo de redissolucao (referencia analitica da forma da frente).

Modelo continuo (A = 0, S_l = 1, fluxo u constante, phi = phi0 - Sa):
    d(phi Y + Sa)/dt + u dY/dx = 0                       (sal total)
    dSa/dt = -r,   r = min(phi (c_s - Y), Sa) / tau      (dis_ret do pacote com A = 0; dis_susp = 0)
Em xi = x - v_f t, com v_f a velocidade de Rankine-Hugoniot (atras da frente: Y = omega_in, Sa = 0, phi = phi0),
o sal total integra-se uma vez:
    u Y - v_f (phi Y + Sa) = (u - v_f phi0) omega_in
    => Y(Sa) = [(u - v_f phi0) omega_in + v_f Sa] / (u - v_f phi),   delta = c_s - Y = v_f (1 - c_s) (Sa0 - Sa) / (u - v_f phi).
A taxa ao longo da onda e r(Sa) e dSa/dxi = r / v_f, de modo que
    dxi/dSa = v_f tau / min(phi delta, Sa).
Dois regimes: cauda (Sa < phi delta, limitada por Sa): Sa ~ exp(xi/(v_f tau)), comprimento v_f tau;
cabeca (phi delta < Sa, limitada pelo deficit): Sa0 - Sa ~ exp(-xi/lambda), lambda = tau (u - v_f phi_f)/[phi_f (1 - c_s)],
phi_f = phi0 - Sa0. A onda escala com tau: largura e offset sao proporcionais a tau (para c_s, omega_in, Sa0 fixos).

Metricas (as mesmas de compara.py, medidas no perfil de Sa):
    largura 10-90 % = xi(Sa = 0,9 Sa0) - xi(Sa = 0,1 Sa0)
    offset = xi(Sa = Sa0/2) - xi_massa,  xi_massa = b - int_a^b (Sa/Sa0) dxi  (posicao de massa, como L - int Sa dx/Sa0)
Sem dependencia de saltfines; so numpy.
"""
import numpy as np

PHI0 = 0.30
U = 1.0


def vf_rh(c_s, om_in, sa0, phi0=PHI0, u=U):
    dc = c_s - om_in
    g = (sa0 / phi0) * (1.0 - c_s) / dc
    return (u / phi0) / (1.0 + g)


def onda(c_s, om_in, sa0, tau, phi0=PHI0, u=U, zmax=32.0, n=400001):
    """Retorna dict com v_f, largura 10-90, offset, comprimentos de cauda e de cabeca, e o perfil xi(Sa/Sa0)."""
    vf = vf_rh(c_s, om_in, sa0, phi0, u)
    z = np.linspace(-zmax, zmax, n)
    r = 1.0 / (1.0 + np.exp(-z))                    # Sa/Sa0, adensada nas duas pontas
    sa = sa0 * r
    phi = phi0 - sa
    delta = vf * (1.0 - c_s) * (sa0 - sa) / (u - vf * phi)
    taxa = np.minimum(phi * delta, sa)               # tau * r_dis_ret
    dxi_dz = vf * tau / taxa * sa0 * r * (1.0 - r)   # dxi/dz = (dxi/dSa) Sa0 dr/dz
    xi = np.concatenate([[0.0], np.cumsum(0.5 * (dxi_dz[1:] + dxi_dz[:-1]) * np.diff(z))])

    def f(nivel):
        return float(np.interp(nivel, r, xi))
    largura = f(0.9) - f(0.1)
    meia = f(0.5)
    xi_massa = xi[-1] - float(np.trapezoid(r, xi))
    phi_f = phi0 - sa0
    lam = tau * (u - vf * phi_f) / (phi_f * (1.0 - c_s))
    # pondera cada trecho: fracao da largura 10-90 que cai em cada regime (Sa-limitado: cauda)
    lim_sa = (sa <= phi * delta)
    m = (r >= 0.1) & (r <= 0.9)
    frac_cauda = float((np.diff(xi)[m[1:]] * lim_sa[1:][m[1:]]).sum() / max(np.diff(xi)[m[1:]].sum(), 1e-300))
    k = slice(None, None, 400)                       # perfil decimado (para figuras): xi relativo a posicao de massa
    return {"perfil_x": (xi[k] - xi_massa).tolist(), "perfil_Sa_sobre_Sa0": r[k].tolist(),
            "v_f": vf, "largura": largura, "offset": meia - xi_massa, "comprimento_cauda": vf * tau,
            "comprimento_cabeca": lam, "frac_largura_na_cauda": frac_cauda,
            "largura_sobre_vf_tau": largura / (vf * tau), "largura_sobre_v_tau": largura / ((u / phi0) * tau),
            "offset_sobre_tau": (meia - xi_massa) / tau, "largura_sobre_tau": largura / tau}


if __name__ == "__main__":
    S1 = (0.14866140345743481, 0.06513456988788671)
    sa0 = PHI0 * 0.558 * S1[1]
    for nome, om in (("S1 salmoura", S1[1]), ("S1 agua doce", 0.0)):
        for tau in (0.2, 0.05, 0.0125):
            o = onda(S1[0], om, sa0, tau)
            print(f"{nome:14s} tau={tau:7.4f} v_f/v={o['v_f']/(U/PHI0):.5f} largura={o['largura']:.5f} offset={o['offset']:+.5f} "
                  f"cauda={o['comprimento_cauda']:.4f} cabeca={o['comprimento_cabeca']:.4f}")
