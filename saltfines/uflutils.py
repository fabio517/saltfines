"""Pequenos utilitarios de UFL compartilhados pelos fechamentos e pelo residuo."""

import firedrake as fd


def clip(x, lo=0.0, hi=1.0):
    """Satura uma expressao no intervalo [lo, hi].

    Usar min/max em vez de `conditional` mantem o residuo SEMISUAVE em vez de
    descontinuo: o jacobiano montado pelo UFL e entao um elemento da derivada
    generalizada e o Newton amortecido converge como um Newton semisuave.
    """
    return fd.min_value(fd.max_value(x, lo), hi)


def power(base, expo: float):
    """`base**expo` evitando as potencias triviais.

    Expoentes 0 e 1 sao comuns nos fechamentos (por exemplo `b_mrf = 1` ou
    `gas_damage_split = 0`) e gerar `x**1.0` no grafo custa uma derivada a mais
    por celula e por iteracao de Newton, sem alterar o resultado.
    """
    if expo == 0.0:
        return 1.0
    return base if expo == 1.0 else base ** expo


def upwind(expr, selector):
    """Valor a montante de `expr` numa faceta interior.

    `selector` vale 1 quando o lado '+' e o de montante e 0 caso contrario.
    """
    return selector * expr("+") + (1.0 - selector) * expr("-")


def upwind_selector(un):
    """1.0 se o lado '+' da faceta e o de montante, 0.0 caso contrario."""
    return fd.conditional(un("+") >= 0, 1.0, 0.0)


def geometric_dimension(mesh) -> int:
    """Dimensao geometrica da malha, com ou sem parenteses.

    Ate o Firedrake 2024 isto era um metodo; nas versoes atuais e um atributo
    inteiro. Chamar `mesh.geometric_dimension()` na versao nova levanta
    `TypeError: 'int' object is not callable`, entao o acesso fica isolado aqui.
    """
    gd = mesh.geometric_dimension
    return gd() if callable(gd) else gd
