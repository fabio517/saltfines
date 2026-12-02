"""Relative permeabilities.

The model only needs an object that returns (krg, krw) from the normalized
gas saturation. Keeping this contract explicit makes the closure replaceable
(van Genuchten, modified Corey, measured tables) without touching the
residual.
"""

from typing import Protocol, Tuple

import ufl


class RelativePermeability(Protocol):
    """Minimal contract expected by the model."""

    def __call__(self, s_g, s_w) -> Tuple:
        """Return (krg, krw) for normalized saturations, s_g + s_w = 1."""
        ...


class BrooksCorey:
    """Brooks and Corey (1964), with residual saturations and end points.

    Reproduces `permeability_models.brooks_corey`, used in previous versions
    of the model, including the clipping of negative effective saturations at
    zero and the cap at the end-point values. It is kept here so that the
    package is self-contained.
    """

    def __init__(self, s_gr: float, s_wr: float, n_g: float, n_w: float,
                 krg_max: float, krw_max: float):
        if s_gr + s_wr >= 1.0:
            raise ValueError("residual saturations sum to >= 1")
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
    """Build the closure from `Params`."""
    return BrooksCorey(p.s_gr, p.s_wr, p.n_g, p.n_w, p.krg_max, p.krw_max)
