"""Permeabilidades relativas.

O modelo so precisa de um objeto que devolva (krg, krw) a partir da saturacao
de gas normalizada. Manter esse contrato explicito deixa o fechamento
substituivel (van Genuchten, Corey modificado, tabelas medidas) sem tocar no
residuo.
"""

from typing import Protocol, Tuple

import ufl


class RelativePermeability(Protocol):
    """Contrato minimo esperado pelo modelo."""

    def __call__(self, s_g, s_w) -> Tuple:
        """Devolve (krg, krw) para saturacoes ja normalizadas, s_g + s_w = 1."""
        ...


class BrooksCorey:
    """Brooks e Corey (1964), com saturacoes residuais e pontos finais.

    Reproduz `permeability_models.brooks_corey`, usado nas versoes anteriores
    do modelo, incluindo o recorte em zero das saturacoes efetivas negativas e
    o teto nos valores de ponto final. E mantida aqui para que o pacote seja
    autocontido.
    """

    def __init__(self, s_gr: float, s_wr: float, n_g: float, n_w: float,
                 krg_max: float, krw_max: float):
        if s_gr + s_wr >= 1.0:
            raise ValueError("saturacoes residuais somam >= 1")
        self.s_gr, self.s_wr = s_gr, s_wr
        self.n_g, self.n_w = n_g, n_w
        self.krg_max, self.krw_max = krg_max, krw_max
        self._span = 1.0 - s_gr - s_wr

    def __call__(self, s_g, s_w):
        eg = ufl.max_value(0.0, (s_g - self.s_gr) / self._span)
        ew = ufl.max_value(0.0, (s_w - self.s_wr) / self._span)
        krg = ufl.min_value(self.krg_max, self.krg_max * eg ** self.n_g)
        krw = ufl.min_value(self.krw_max, self.krw_max * ew ** self.n_w)
        return krg, krw


def from_params(p) -> RelativePermeability:
    """Constroi o fechamento a partir de `Params`."""
    return BrooksCorey(p.s_gr, p.s_wr, p.n_g, p.n_w, p.krg_max, p.krw_max)
