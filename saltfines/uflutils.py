"""Small UFL utilities shared by the closures and the residual."""

import firedrake as fd


def clip(x, lo=0.0, hi=1.0):
    """Clamp an expression to the interval [lo, hi].

    Using min/max instead of `conditional` keeps the residual SEMISMOOTH
    rather than discontinuous: the Jacobian assembled by UFL is then an
    element of the generalized derivative and the damped Newton converges as
    a semismooth Newton.
    """
    return fd.min_value(fd.max_value(x, lo), hi)


def power(base, expo: float):
    """`base**expo` avoiding the trivial powers.

    Exponents 0 and 1 are common in the closures (for example `b_mrf = 1` or
    `gas_damage_split = 0`) and generating `x**1.0` in the graph costs one
    extra derivative per cell and per Newton iteration, without changing the
    result.
    """
    if expo == 0.0:
        return 1.0
    return base if expo == 1.0 else base ** expo


def upwind(expr, selector):
    """Upstream value of `expr` on an interior facet.

    `selector` is 1 when the '+' side is the upstream one and 0 otherwise.
    """
    return selector * expr("+") + (1.0 - selector) * expr("-")


def upwind_selector(un):
    """1.0 if the '+' side of the facet is the upstream one, 0.0 otherwise."""
    return fd.conditional(un("+") >= 0, 1.0, 0.0)


def geometric_dimension(mesh) -> int:
    """Geometric dimension of the mesh, with or without parentheses.

    Up to Firedrake 2024 this was a method; in current versions it is an
    integer attribute. Calling `mesh.geometric_dimension()` in the new version
    raises `TypeError: 'int' object is not callable`, so the access is
    isolated here.
    """
    gd = mesh.geometric_dimension
    return gd() if callable(gd) else gd
