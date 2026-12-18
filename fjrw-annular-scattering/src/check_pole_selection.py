"""Exact checks for the mixed generating function and terminal orders.
Construct both potentials from the two Hamiltonians, perform Hamiltonian
elimination, then test the chamber equations separately. Ordinary series.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb
from math import factorial as fac


def construct(d, maximum):
    # At the minimum start with y=Y(1+Tx+SY/2) and at maximum exchange x,y.
    w = defaultdict(Q)
    w[0, 0, 4, 0] = w[0, 0, 0, 4] = Q(1)
    for size in range(1, d + 1):
        for p in range(size + 1):
            q = size - p
            a = (
                Q(4 * (-1) ** size, (4 + q) * 2**q)
                * comb(3 + 2 * q, q)
                * comb(3 + 2 * q + p, p)
            )
            w[(q, p, 4 + q, p) if maximum else (p, q, p, 4 + q)] = a
    return w


def substitution(d):
    """Check M, in the two ordinary variables T*x, S*y, through degree d."""
    one = {(0, 0): Q(1)}

    def product(a, b):
        c = defaultdict(Q)
        for (i, j), u in a.items():
            for (k, l), v in b.items():
                if i + j + k + l <= d:
                    c[i + k, j + l] += u * v
        return {k: v for k, v in c.items() if v}

    def add(*terms):
        c = defaultdict(Q)
        for a in terms:
            for k, v in a.items():
                c[k] += v
        return {k: v for k, v in c.items() if v}

    def powers(f):
        p = [one]
        for _ in range(d + 4):
            p.append(product(p[-1], f))
        return p

    # Mx = x*A, My = y*B. Lagrange inversion for the quadratic root.
    A = {
        (p, q): Q((-1) ** (p + q) * comb(2 * p, p) * comb(2 * p + q, q), (p + 1) * 2**p)
        for p in range(d + 1)
        for q in range(d + 1 - p)
    }
    B = add(one, product({(1, 0): Q(1)}, A), {(0, 1): Q(1, 2)})
    assert product(A, add(one, product({(1, 0): Q(1, 2)}, A), {(0, 1): Q(1)})) == one
    assert A[1, 1] == Q(3, 2) and A[2, 0] == Q(1, 2)
    Ax = {(p, q): (p + 1) * v for (p, q), v in A.items()}
    Ay = {(p, q): q * v for (p, q), v in A.items()}
    Bx = {(p, q): -p * v for (p, q), v in B.items()}
    By = {(p, q): (q + 1) * v for (p, q), v in B.items()}
    assert add(product(Ax, By), product(Ay, Bx)) == one
    # Under M, the x^4 part gives exactly the plus expression.
    # All positive orders of the y^4 part must cancel separately.
    U, V = powers(A), powers(B)
    assert U[4] == {
        (p, q): v for (p, q, x, y), v in construct(d, True).items() if x >= 4
    }
    pieces = [
        product({(p, q): v}, product(U[p], V[4 + q]))
        for (p, q, x, y), v in construct(d, False).items()
        if y >= 4
    ]
    assert add(*pieces) == one
    print(
        "mixed substitution, unit Jacobian and both coordinate series through degree", d
    )


def flow(w, d, p, q, u, v, c):
    out = defaultdict(Q, w)
    for (i, j, x, y), a in w.items():
        for n in range(1, (d - i - j) // (p + q) + 1):
            a *= c * ((v + 1) * x - (u + 1) * y) / n
            if not a:
                break
            i, j, x, y = i + p, j + q, x + u, y + v
            out[i, j, x, y] += a
    return out


def normal(w, d, maximum):
    for size in range(1, d + 1):
        for p in range(size + 1):
            q = size - p
            for j in range(1 + p // 4 + q // 4):
                x = p % 4 + 4 * j if maximum else p + 4 + 4 * (q // 4) - 4 * j
                y = size + 4 - x
                a = w.get((p, q, x, y), 0)
                if not a:
                    continue
                if maximum:
                    w = flow(w, d, p, q, x, y - 4, a / (4 * (x + 1)))
                else:
                    w = flow(w, d, p, q, x - 4, y, -a / (4 * (y + 1)))
                assert w[p, q, x, y] == 0
    for (p, q, x, y), v in w.items():
        if v and p + q:
            assert (y if maximum else x) < 4
            assert x + y == 4 + p + q and x % 4 == p % 4 and y % 4 == q % 4
    return {k: v for k, v in w.items() if v}


def check(w, d):
    # Euler's identity for the exponential of - (W-W0).
    terms = [(k, v) for k, v in w.items() if k[0] + k[1]]
    e = {(0, 0): {(0, 0): Q(1)}}

    def moment(k):
        return Q(1) if k < 4 else Q(k - 3, 4) * moment(k - 4)

    for m in range(1, d + 1):
        for i in range(m + 1):
            j = m - i
            t = e[i, j] = defaultdict(Q)
            for (p, q, a, b), v in terms:
                if i >= p and j >= q:
                    for (x, y), c in e[i - p, j - q].items():
                        t[x + a, y + b] -= c * v * Q(p + q, m)
            assert sum(moment(a) * moment(b) * v for (a, b), v in t.items()) == int(
                m == 1
            )


def cuts():
    # v is a row. Forward means inverse edge pullback on functions.
    K = ((-1, 2), (-10, 19))

    def rev(M):
        return ((M[1][1], -M[0][1]), (-M[1][0], M[0][0]))

    def mono(v, M):
        return tuple(sum(v[j] * M[j][i] for j in (0, 1)) for i in (0, 1))

    def edge(v, V, s):
        u, n = [
            ((3, 1), (1, -3)),
            ((1, -1), (-1, -1)),
            ((-5, -3), (-3, 5)),
            ((-1, -3), (-3, 1)),
        ][V]
        t = max(0, sum(i * j for i, j in zip(v, u)))
        return tuple(i + s * t * j for i, j in zip(v, n))

    assert edge((0, -1), 3, 1) == (-9, 2)
    assert edge((0, -1), 1, 1) == (-1, -2)
    seen = {(0, -1)}
    for step in range(6):
        for v in seen.copy():
            for s in (-1, 1):
                seen.add(mono(v, K if s == 1 else rev(K)))
                for k in range(4):
                    z = edge(v, k, s)
                    assert edge(z, k, -s) == v
                    seen.add(z)
    assert all((a + b) % 2 and a != b for a, b in seen)
    print("distinct valuation vectors tested:", len(seen))


if __name__ == "__main__":
    d = 12
    substitution(d)
    for choice in (False, True):
        v = construct(d, choice)
        check(v, d)
        lo, hi = normal(v, d, False), normal(v, d, True)
        if not choice:
            wmin, wmax = lo, hi
        assert lo == wmin and hi == wmax
        check(lo, d)
        check(hi, d)
    assert lo[1, 1, 1, 5] == hi[1, 1, 5, 1] == 12
    assert 2 * lo[2, 0, 2, 4] == 20 and 2 * hi[2, 0, 6, 0] == 7
    print("all", d * (d + 3) // 2, "nonconstant bidegrees agree at both endpoints")
    for p, q in [(1, 1), (2, 0), (4, 0), (4, 1), (4, 4), (8, 4)]:
        print(
            (p, q),
            [
                [
                    (x, y, v * fac(p) * fac(q))
                    for (i, j, x, y), v in W.items()
                    if (i, j) == (p, q)
                ]
                for W in (lo, hi)
            ],
        )
    cuts()
