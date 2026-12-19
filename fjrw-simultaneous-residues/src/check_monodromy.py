"""Exact checks of the geometry. No floating point comparisons."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

from sympy import Matrix as M
from sympy import Rational, eye


def integral(matrix):
    return all(x.is_Integer for x in matrix)


def sextic():
    F = M([[Rational(1, 3), -Rational(1, 3)], [0, -Rational(1, 2)]])
    polygon = [M([-1, -1]), M([-1, 1]), M([2, -1])]
    tables = []
    for i, p in enumerate(polygon):

        def toward(j, p=p):
            v = polygon[j % 3] - p
            return v / gcd(*v)

        left = M.diag(-1, 1) * M.hstack(toward(i - 1), -p).inv()
        right = M.hstack(toward(i + 1), -p).inv()
        T = (right.inv() * left).T
        u = M([-p[1], p[0]])
        assert T == eye(2) + [1, 3, 2][i] * u * p.T
        tables.append(T)
    A, B, C = tables
    assert A * B * C == M([[1, 0], [-6, 1]])
    widths = []
    for i in range(6):
        assert all(integral(F.inv() * A ** (j - i) * F) == (i == j) for j in range(6))
        G = A ** (-i) * F
        widths.append(gcd(*(G.inv() * A * B * C * G - eye(2))))
        for T, shift in zip(tables, (1, 3, 2)):
            assert integral(G.inv() * T * A ** (-((i + shift) % 6)) * F)
            assert all(x % 6 == 0 for x in T - A**shift)
    assert widths == [4, 1, 36, 1, 4, 9]
    print("boundary widths", widths)
    rows = []
    for p, T, e, w in zip(polygon, tables, (6, 2, 3), (1, 3, 2)):
        for i in range(6 // e):
            G = A ** (-i) * F
            U = G.inv() * M([-p[1], p[0]])
            P = p.T * G
            d = next(j for j in range(1, 7) if integral(j * P))
            H = G.inv() * T**e * G
            assert gcd(*(d * P)) == 1 and P.dot(U) == 0
            assert H == eye(2) + e * w * U * P and H.det() == 1
            rows.append((tuple(U), tuple(d * P), d, gcd(*(H - eye(2))), d // gcd(d, e)))
    assert rows == [
        ((5, 2), (-2, 5), 6, 1, 1),
        ((-1, 2), (-2, -1), 6, 1, 3),
        ((9, 6), (-2, 3), 2, 9, 1),
        ((19, 10), (-10, 19), 6, 1, 3),
        ((-1, -4), (4, -1), 6, 1, 2),
        ((-16, -10), (5, -8), 3, 4, 1),
    ]
    print("sextic U, dP, denominator, shear width, Kummer degree", *rows, sep="\n")
    assert int((polygon[0].T * F * M(rows[1][0]))[0]) * 6 == 12
    for q in (M([2, 1]), M([1, 2]), M([1, 1])):
        d = -F.inv().T * q
        print("sextic support", tuple(q), tuple(d))
        assert d[1] > 0 and d[0] < 0 and d[1] + d[0] >= 0
    for r, s in [(3, 6), (4, 4)]:
        base = {
            (0, 0, r, 0): 1,
            (0, 0, 0, s): 1,
            (1, 0, 1, s): -s,
            (0, 1, 0, s + 1): Q(-s, 2),
            (1, 1, 1, s + 1): Q(s * (s + 2), 2),
        }

        def step(poly, i, j, c):
            out = defaultdict(Q, poly)
            for (p, q, x, y), b in poly.items():
                if p + i < 2 and q + j < 2:
                    out[p + i, q + j, x + i, y + j] += (
                        b * c * ((j + 1) * x - (i + 1) * y)
                    )
            return {k: v for k, v in out.items() if v}

        def upper(c, base=base):
            return step(step(step(base, 1, 0, Q(-1, 2)), 1, 1, c), 0, 1, Q(-1, 2))

        lower = step(step(base, 0, 1, Q(-1, 2)), 1, 0, Q(-1, 2))
        assert upper(Q(-3, 4)) == lower
        result = step(lower, 1, 1, Q(1))
        assert result == upper(Q(1, 4))
        assert result == {
            (0, 0, r, 0): 1,
            (0, 0, 0, s): 1,
            (1, 0, r + 1, 0): Q(-r, 2),
            (0, 1, r, 1): -r,
            (1, 1, r + 1, 1): Q(r * (r + 2), 2),
        }
        print(
            "minimal, transported and corrected mixed terms",
            r,
            s,
            [
                {(a, b): str(c) for (i, j, a, b), c in f.items() if i * j}
                for f in (base, lower, result)
            ],
        )


def multiply(K, m):
    return tuple(a * m[0] + b * m[1] for a, b in K)


def add(m, n):
    return m[0] + n[0], m[1] + n[1]


def height(m):
    return m[1] - 2 * m[0]


def orbit(K, seed, n):
    inv = ((K[1][1], -2), (-K[1][0], -1))
    out = {0: seed}
    for j in range(1, n + 1):
        out[j] = multiply(K, out[j - 1])
        out[-j] = multiply(inv, out[1 - j])
    return out


def theta(N):
    K = ((-1, 2), (-N, 2 * N - 1))
    print("Testing trace", 2 * N - 2)
    # Compute the orbit product independently by convolution and diagonal grouping.
    for m, n in [
        ((0, 1), (0, 1)),
        ((0, 1), (1, N)),
        ((-1, 0), (2, 2 * N + 2)),
        ((1, N + 2), (-1, 1)),
    ]:
        cutoff = 100000
        left, right = orbit(K, m, 12), orbit(K, n, 12)
        for seq in (left, right):
            assert all(sum(seq[i]) < sum(seq[i + 1]) for i in range(-12, 12))
            assert min(height(seq[-12]), height(seq[12])) > cutoff
        a = Counter(
            add(x, y)
            for x in left.values()
            for y in right.values()
            if height(add(x, y)) <= cutoff
        )
        b = Counter()
        for t in orbit(K, n, 24).values():
            for z in orbit(K, add(m, t), 12).values():
                if height(z) <= cutoff:
                    b[z] += 1
        assert a == b
        print(
            "theta product",
            m,
            n,
            "height <=",
            cutoff,
            "terms",
            sum(a.values()),
            "distinct",
            len(a),
        )
    # Direct backwards tracing with exact polygon intersections.
    # Inverse factors on the upper route are B^{-1}, Z_{3/4}, A^{-1}.
    walls = [(3, 4, 1, 0, Q(1, 2)), (3, 2, 0, 1, Q(1, 2)), (1, 1, 1, 1, Q(3, 4))]

    e, f = 1, 2
    if N == 20:
        walls = [(1, 1, 1, 0, Q(1, 2)), (2, 1, 0, 1, Q(1, 2)), (4, 3, 1, 1, Q(3, 4))]
        e, f = 2, 3

    def count(m, point, p, q, stretch):
        x, y = point
        u = stretch * (height(m) + p + q)
        v = m[0] + p
        assert u > 0 and 8 * abs(v) <= u
        t = (1 - e * x - f * y) / (e * u + f * v)
        chosen = None
        for a, b, i, j, c in walls:
            z = -(a * x + b * y) / (u * a + v * b)
            if 0 < z < t and (i + j == 1 or y + v * z > 0):
                chosen = (i, j, c)
                t = z
        x, y = x + t * u, y + t * v
        assert abs(y) < Q(1, 4) and x < Q(3, 2)
        if not chosen:
            assert e * x + f * y == 1 and all(a * x + b * y > 0 for a, b, *_ in walls)
            return int(p + q == 0)
        assert (x, y) != (0, 0)
        i, j, c = chosen
        value = count(m, (x, y), p, q, stretch)
        if i <= p and j <= q:
            value += (
                c
                * ((j + 1) * (m[0] + p - i) - (i + 1) * (m[1] + q - j))
                * count(m, (x, y), p - i, q - j, stretch)
            )
        return value

    cases = 0
    for m in orbit(K, (0, 1), 3).values():
        a, b = m
        for stretch in (8, 9, 16, 27):
            for x, y in [
                (-25, 13),
                (-25, -13),
                (-23, 21),
                (-21, 23),
                (-10, 21),
                (20, 7),
                (12, -10),
                (7, -12),
            ]:
                pt = (Q(x, 1000), Q(y, 1000))
                # Straight transport, calculated by applying the crossed walls.
                assert all(u * x + v * y != 0 for u, v, *_ in walls)
                ref = {(0, 0): Q(1)}
                for k in [1, 2, 0] if y > 0 else [0, 1]:
                    u, v, i, j, c = walls[k]
                    if u * x + v * y > 0:
                        continue
                    for (p, q), coef in list(ref.items()):
                        if p + i <= 1 and q + j <= 1:
                            key = (p + i, q + j)
                            ref[key] = ref.get(key, Q(0)) + c * coef * (
                                (j + 1) * (a + p) - (i + 1) * (b + q)
                            )
                for p, q in product((0, 1), repeat=2):
                    assert count(m, pt, p, q, stretch) == ref.get((p, q), 0)
                    cases += 1
    print("broken-line coefficients vs straight transport", cases)


def cycles(N):
    A = M([[-1, 2], [-N, 2 * N - 1]]).T
    rays = [M([j + 1 - N, 1]) for j in range(N - 1)]
    assert A * rays[0] == rays[-1]
    for j in range(1, N - 1):
        assert M.hstack(rays[j - 1], rays[j]).det() == -1
        after = rays[j + 1] if j < N - 2 else A * rays[1]
        assert rays[j - 1] + after == (4 if j == N - 2 else 2) * rays[j]
    intersection = M.diag(-4, *([-2] * (N - 3)))
    for i in range(N - 2):
        intersection[i, (i + 1) % (N - 2)] = intersection[(i + 1) % (N - 2), i] = 1
    assert intersection.det() == 2 * N - 4
    print("cycle length and determinant", N - 2, intersection.det())


def groups():
    A = M([[0, -1], [1, 2]])
    C = M([[5, -2], [8, -3]])
    F = M([[Rational(1, 3), -Rational(1, 3)], [0, -Rational(1, 2)]])
    B = M([[4, -3], [3, -2]])
    F4 = M([[1, -1], [0, -2]]) / 4
    C4 = M([[4, -1], [9, -2]])
    assert F4.inv() * C4 * A.inv() * F4 == M([[-1, 2], [-10, 19]])
    loops = [F.inv() * A**i * C * A ** (-i - 2) * F for i in range(4)]
    assert loops[0] == M([[-1, 2], [-20, 39]]) and loops[1] == M(
        [[-113, 237], [-72, 151]]
    )
    # Full returning products, with the multiplier placed at the target.
    for V, d in [(A, 1), (B, 3), (C, 2)]:
        for start in range(d):
            Q0 = eye(2)
            e = 6 // d
            for i in range(start, 6, d):
                j = (i + d) % 6
                Q0 = Q0 * F.inv() * A**i * V * A ** (-j) * F
            assert Q0 == F.inv() * A**start * V**e * A ** (-start) * F
    for i, j in combinations(range(4), 2):
        P, R = loops[i], loops[j]
        delta = (P * R - R * P).det()
        c = (P * R).trace()
        assert P.trace() == R.trace() == 38
        assert c == [1118, 146, -1474][j - i - 1]
        assert delta == [361584, 186624, -4304016][j - i - 1]
        assert (c - 2) * (38**2 - 2 - c) == delta
        for k in range(1, 11):
            X, Y = P**k, R**k
            Z = X * Y * X.inv() * Y.inv() if delta > 0 else X * Y
            assert Z.trace() < -2 and Z.det() == 1
            assert Z**2 - Z.trace() * Z + eye(2) == M.zeros(2)
        print("sextic pair", i, j, "product trace", c, "determinant", delta)


if __name__ == "__main__":
    sextic()
    groups()
    for parameter in (10, 20):
        theta(parameter)
        cycles(parameter)
