"""Exact algebra of the positive arc, relative primitives and the pole example."""

from fractions import Fraction as Q
from math import prod

from sympy import Matrix, Poly, diff, expand, symbols


def moment(a, b):
    # Common gamma factors cancel on each string of fixed residues.
    return prod((Q(i + 1, 4) for n in (a, b) for i in range(n % 4, n, 4)), start=Q(1))


def strings():
    cases = broad = 0
    for j in range(65):
        for rho in range(min(j, 3) + 1):
            sigma = (j - rho) % 4
            powers = [(a, j - a) for a in range(rho, j + 1, 4)]
            # L(X^(u+1)Y^(v+1)) on each successive pair.
            mat = Matrix.zeros(len(powers), len(powers) - 1)
            for i in range(len(powers) - 1):
                u = powers[i][0]
                v = powers[i + 1][1]
                mat[i, i] = 4 * (u + 1)
                mat[i + 1, i] = -4 * (v + 1)
            moments = Matrix([[moment(a, b) for a, b in powers]])
            assert mat.rank() == len(powers) - 1
            assert (moments * mat).is_zero_matrix
            assert all(c > 0 for c in moments)
            cases += 1
            broad += rho == 3 or sigma == 3
    print("relative period kernels", cases, "including broad residue", broad)


def forms():
    x, y, t, h, tau = symbols("x y t h tau")

    def divergence(P, Q):
        return expand(diff(P, x) + diff(Q, y))

    w = x**4 + y**4
    L = Matrix([diff(w, y), -diff(w, x)])

    def along(U, f):
        return expand(U[0] * diff(f, x) + U[1] * diff(f, y))

    A = Matrix([-(x**2) / 2, x * y])
    B = Matrix([-x * y, y**2 / 2])
    assert (B.jacobian([x, y]) * A - A.jacobian([x, y]) * B - y * A - x * B).applyfunc(
        expand
    ) == Matrix.zeros(2, 1)
    U = x * y * L / 4
    assert along(U, w) == 0 and divergence(*U) == y**4 - x**4
    assert diff((x * y**5 - x**5 * y) / 5, x, y) == divergence(*U)
    # The potential-preserving deformation and the normalization flow.
    P = t**4 * x * y / 4 + t**5 * x**2 * y + t**4 * h * x * y**2 + t**8 * x**5 * y
    D = 1 + t * x + h * y + tau * along(L, P)
    V = -P * L / D
    assert along(V, w) == 0 and expand(diff(D, tau) + divergence(*(D * V))) == 0
    # Quadratic numerators at infinity, modulo 1+lambda^4.
    lam = symbols("lam")
    basis = [1, lam, lam**2]
    assert Matrix([[Poly(f, lam).nth(i) for f in basis] for i in range(4)]).rank() == 3
    print("bracket, order-four variation, fiberwise flow, quadratic residues verified")


if __name__ == "__main__":
    strings()
    forms()
