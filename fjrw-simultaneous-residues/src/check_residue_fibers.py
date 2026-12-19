"""Independent sample fibers of the residue maps, using Sage.
Run sage -python src/check_residue_fibers.py 6 from fjrw-simultaneous-residues.
These samples do not enter the degree proof.
"""

import sys

from sage.all import GF, PolynomialRing, prod


def fiber(a, b, p):
    # Two marked points at 0 and 1. Remove every partial diagonal.
    k = GF(p)
    R = PolynomialRing(k, "z", a + b - 2, order="degrevlex")
    z = [R.zero(), R.one()] + list(R.gens())
    disc = prod(x - y for i, x in enumerate(z) for y in z[:i])
    equations = []
    targets = iter([13, 29, 43, 79, 101, 131])
    X, Y = z[:a], z[a:]
    for U, V in [(X, Y), (Y, X)]:
        for i, x in enumerate(U):
            num = prod((x - y) ** 2 for y in V)
            den = prod((x - y) for j, y in enumerate(U) if i != j)
            if i == 0:
                n0, d0 = num, den
            else:
                equations.append(num * d0 - k(next(targets)) * n0 * den)
    return length(R, disc, equations)


def length(R, disc, equations):
    J = R.ideal(equations)
    I = J.saturation(R.ideal([disc]))[0]
    if I == R.ideal(1):
        return 0
    assert I.dimension() == 0
    from sage.all import matrix

    jac = matrix(R, [[f.derivative(v) for v in R.gens()] for f in equations]).det()
    assert I + R.ideal([jac]) == R.ideal(1)
    return I.vector_space_dimension()


def weighted(a, b, i, j, p):
    F = GF(p)
    R = PolynomialRing(F, "z", a + b, order="degrevlex")
    z = list(R.gens())
    disc = prod(z) * prod(x - y for k, x in enumerate(z) for y in z[:k])
    h, k = i - 2 * j, 2 * i - j
    eq = []
    targets = iter([13, 29, 43, 79])
    for U, V, exp in [(z[:a], z[a:], -h), (z[a:], z[:a], k)]:
        for l, x in enumerate(U):
            num = x ** max(exp, 0) * prod((x - y) ** 2 for y in V)
            den = x ** max(-exp, 0) * prod(x - y for r, y in enumerate(U) if r != l)
            eq.append(num - F(next(targets)) * den)
    return length(R, disc, eq)


def single(s, B, p):
    F = GF(p)
    n = len(B)
    R = PolynomialRing(F, "z", n, order="degrevlex")
    z = list(R.gens())
    disc = prod(z) * prod(x - y for k, x in enumerate(z) for y in z[:k])
    power = s + sum(B) + n - 1
    eq = []
    targets = iter([13, 29, 43, 79])
    twist = prod(x**b for x, b in zip(z, B))
    for l, x in enumerate(z):
        den = twist * prod(x - y for r, y in enumerate(z) if r != l)
        eq.append(x**power - F(next(targets)) * den)
    return length(R, disc, eq)


def fused(s, B, p=10007):
    # The first two labels share a double pole x; all other poles are simple.
    R = PolynomialRing(GF(p), "z", len(B) - 1, order="degrevlex")
    z = list(R.gens())
    x = z[0]
    disc = prod(z) * prod(x - y for k, x in enumerate(z) for y in z[:k])
    power = s + sum(B) + len(B) - 1
    F = prod(u**b for u, b in zip([x] + z, B))
    G = prod((x - y) for y in z[1:]) if len(z) > 1 else R.one()
    num = x ** (power - 1) * (power * G - x * G.derivative(x))
    eq = [num - 13 * F * G**2]
    for u, c in zip(z[1:], (29, 43, 79)):
        eq.append(
            u**power - c * F * (u - x) ** 2 * prod((u - y) for y in z[1:] if y != u)
        )
    return length(R, disc, eq)


def cyclic(t, M, n, p=10007):
    R = PolynomialRing(GF(p), "z", n, order="degrevlex")
    z = list(R.gens())
    disc = prod(z) * prod(x**t - y**t for k, x in enumerate(z) for y in z[:k])
    eq = [
        u ** (M + t * (n - 1)) - c * prod(u**t - y**t for y in z if y != u)
        for u, c in zip(z, (13, 29, 43, 79))
    ]
    return length(R, disc, eq)


if __name__ == "__main__":
    for p in (1009, 10007):
        for a, b, expected in [
            (2, 1, 2),
            (3, 1, 2),
            (4, 1, 0),
            (2, 2, 8),
            (3, 2, 48),
            (4, 2, 96),
            (3, 3, 240),
        ]:
            if a + b > int(sys.argv[1] if len(sys.argv) > 1 else 5):
                continue
            n = fiber(a, b, p)
            print("prime", p, "bidegree", a, b, "reduced fiber degree", n, flush=True)
            assert n == expected

    for a, b, i, j, expected in [
        (1, 1, 1, -3, 49),
        (2, 0, 1, -2, 30),
        (0, 2, 1, -4, 30),
        (2, 1, 1, -3, 504),
    ]:
        count = weighted(a, b, i, j, 10007)
        print("weighted", a, b, i, j, "reduced fiber degree", count, flush=True)
        assert count == expected
    for s, B, expected in [(4, (0, 1), 24), (3, (0, 0, 1), 90), (4, (1, 1, 0), 224)]:
        count = single(s, B, 10007)
        print("single differential", s, B, "reduced fiber degree", count, flush=True)
        assert count == expected

    for s, B, expected in [(4, (0, 0, 0, 0), 168), (3, (1, 0, 0), 18), (6, (1, 2), 6)]:
        count = fused(s, B)
        print("double pole", s, B, "reduced fiber degree", count, flush=True)
        assert count == expected
    for t, M, n in [(4, 1, 3), (4, 2, 2), (4, 5, 2), (3, 3, 2), (6, 2, 2), (3, 1, 3)]:
        count = cyclic(t, M, n)
        print("cyclic", t, M, n, "reduced fiber degree", count, flush=True)
        assert count == prod(M + t * j for j in range(n))
