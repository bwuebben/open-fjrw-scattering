"""Exact checks of §§2–4. Run python3 -B src/check_degrees.py from fjrw-simultaneous-residues.

The last test uses the separate moment solver distributed with Paper III.
All other checks use only the standard library and this file.
"""

import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
from pathlib import Path

X, Y = (2, 1), (1, 2)


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def shift(u):
    return u[0] - 1, u[1] - 1


@cache
def sort_word(contacts):
    word = [(u, 1 << i, 1) for i, u in enumerate(contacts)]
    word.sort(key=lambda s: Q(s[0][1], s[0][0]))
    i = 0
    while i + 1 < len(word):
        l, r = word[i : i + 2]
        u, h, c = l
        v, k, d = r
        f = det(u, v)
        if f <= 0:
            i += 1
            continue
        new = [] if h & k else [((u[0] + v[0] - 1, u[1] + v[1] - 1), h | k, c * d * f)]
        word[i : i + 2] = [r] + new + [l]
        i = max(0, i - 1)
    return tuple(word)


def degree(contacts):
    return sum(
        w
        for _, mask, w in sort_word(tuple(sorted(contacts)))
        if mask == (1 << len(contacts)) - 1
    )


def triple(u, v, w):
    # Normalize marks to 0,1,z. Eliminate both torus constants by the
    # cofactor vector. Its gcd is the torus kernel size, already included.
    A, B, C = det(v, w), det(w, u), det(u, v)
    x = A * det(u, shift(w)) + C * det(w, shift(u))
    y = B * det(v, shift(w)) + C * det(w, shift(v))
    return max(abs(x), abs(y), abs(x + y))


def partitions(items):
    if not items:
        yield ()
        return
    i = items[0]
    for p in partitions(items[1:]):
        yield ((i,),) + p
        for j in range(len(p)):
            yield p[:j] + ((i,) + p[j],) + p[j + 1 :]


def open_coefficients(reverse):
    # Recover each ray logarithm directly by exponentiating the lower
    # terms on both coordinates of the quartic substitution of III §8.
    def mx(a, b):
        return Q((-1) ** (a + b) * comb(2 * a, a) * comb(2 * a + b, b) * 2**b, a + 1)

    def my(a, b):
        return 2 * mx(a - 1, b) if a else Q(b == 1)

    coeff = {}
    for d in range(1, 7):
        both = []
        for m, exact in [((1, 0), mx), ((0, 1), my)]:
            f = {(0, 0): Q(1)}
            for a, b in sorted(
                coeff, key=lambda k: Q(k[1] + 1, k[0] + 1), reverse=reverse
            ):
                stage = f.copy()
                for l in range(1, d // (a + b) + 1):
                    nxt = defaultdict(Q)
                    for (i, j), v in stage.items():
                        if i + j + a + b <= d:
                            nxt[i + a, j + b] += (
                                v
                                * coeff[a, b]
                                * det((m[0] + i, m[1] + j), (a + 1, b + 1))
                                / l
                            )
                    for k, v in nxt.items():
                        f[k] = f.get(k, 0) + v
                    stage = nxt
            layer = {}
            for b in range(d + 1):
                a = d - b
                if max(a, b) <= 3:
                    layer[a, b] = (exact(a, b) - f.get((a, b), 0)) / det(
                        m, (a + 1, b + 1)
                    )
            both.append(layer)
        assert both[0] == both[1]
        coeff.update(both[0])
    return {(a, b): v * factorial(a) * factorial(b) for (a, b), v in coeff.items()}


def reversal():
    r, g = open_coefficients(True), open_coefficients(False)
    assert (r[1, 1], r[2, 1], g[1, 1], g[2, 1]) == (4, -24, 1, -4)
    for source, target, s in [(r, g, -1), (g, r, 1)]:
        for (a, b), value in target.items():
            total = 0
            for p in partitions(tuple(range(a + b))):
                blocks = [(sum(i < a for i in B), sum(i >= a for i in B)) for B in p]
                N = degree([(i + 1, j + 1) for i, j in blocks])
                total += s ** (len(p) - 1) * N * prod(source[B] for B in blocks)
            assert total == value
    print(
        "Both coordinates in both orders, 15 quartic bidegrees and both partition formulas OK"
    )


@cache
def trees(mask):
    # Each tuple lists the internal clusters, root first.
    if mask.bit_count() == 1:
        return ((),)
    out = []
    sub = (mask - 1) & mask
    while sub:
        if sub & (mask & -mask):
            for l, r in product(trees(sub), trees(mask ^ sub)):
                out.append((mask,) + l + r)
        sub = (sub - 1) & mask
    return tuple(out)


def inverse_times_det(M):
    # Fraction-free elimination on an augmented matrix.
    n = len(M)
    A = [row + [int(i == j) for j in range(n)] for i, row in enumerate(M)]
    prev = 1
    for j in range(n):
        p = next((i for i in range(j, n) if A[i][j]), None)
        if p is None:
            return None
        A[j], A[p] = A[p], A[j]
        pivot = A[j][j]
        for i in range(n):
            if i != j:
                row = [pivot * x - A[i][j] * y for x, y in zip(A[i], A[j])]
                assert all(x % prev == 0 for x in row)
                A[i] = [x // prev for x in row]
        prev = pivot
    return abs(prev), [[x * (1 if prev > 0 else -1) for x in row[n:]] for row in A]


def chamber(a, b, m, p):
    # Cross the negative rays in decreasing slope, or the positive
    # singletons in order X,Y, according to the quadrant of p.
    leaves = (X,) * a + (Y,) * b
    word = (
        sort_word(leaves)
        if p[0] < 0
        else [(v, 1 << i, 1) for i, v in enumerate(leaves)]
    )
    values = {0: 1}
    for u, I, weight in word:
        if det(u, p) <= 0:
            continue
        for J, count in list(values.items()):
            if I & J:
                continue
            dx = (J & ((1 << a) - 1)).bit_count()
            dy = J.bit_count() - dx
            w = det((m[0] + dx, m[1] + dy), u) * weight
            values[I | J] = values.get(I | J, 0) + w * count
    return values.get((1 << (a + b)) - 1, 0)


def weighted(a, b, m, points):
    # Read the powers of every scale from the actual weighted residues.
    # The bit above the ordinary labels is the fixed mark at zero.
    n = a + b
    h, k = m[0] - 2 * m[1], 2 * m[0] - m[1]
    xmask = (1 << a) - 1
    ymask = ((1 << b) - 1) << a

    def entry(i, I):
        if not (I >> i) & 1:
            return 0
        x, y = (I & xmask).bit_count(), (I & ymask).bit_count()
        return 1 - x + 2 * y - h * (I >> n) if i < a else 1 - y + 2 * x + k * (I >> n)

    C = 10 ** (8 * n + 4)
    rhs = [
        [
            100003**i - C * det(X, p) if i < a else -(100003**i) + C * det(Y, p)
            for i in range(n)
        ]
        for p in points
    ]
    full = [0] * len(points)
    local = full.copy()
    for tree in trees((1 << (n + 1)) - 1):
        out = inverse_times_det([[entry(i, I) for I in tree] for i in range(n)])
        if not out:
            continue
        weight, adj = out
        for j, t in enumerate(rhs):
            scales = [sum(x * y for x, y in zip(row, t)) for row in adj]
            assert all(scales)
            if all(x > 0 for x in scales[1:]):
                full[j] += weight
                if scales[0] > 0:
                    local[j] += weight
    west = prod(h + i for i in range(a)) * prod(k + 2 * a - j for j in range(b))
    assert full == [west] * len(points)
    assert local == [chamber(a, b, m, p) for p in points]
    return full, local


def D(t, M, l):
    return prod(M + t * i for i in range(l))


def signed(r, s, labels):
    # Independent recursion on unordered children with integer weights only.
    n = len(labels)

    @cache
    def data(I):
        a, b, d = (sum(labels[i][k] for i in I) for k in range(3))
        return a, b, 1 + a // r + b // s + d - len(I)

    @cache
    def visit(I):
        a, b, N = data(I)
        if N < 0:
            return 0
        if len(I) == 1:
            return (-1) ** (1 + labels[I[0]][2])
        value = 0
        for P in partitions(I):
            if len(P) > 1:
                k = sum(data(B)[0] % r for B in P) // r
                value -= (
                    prod(visit(B) for B in P)
                    * D(r, 1 + a % r, k)
                    * D(s, 1 + b % s + s * N, len(P) - 1 - k)
                )
        return value

    J = tuple(range(n))
    K = data(J)[0] // r
    W = prod(Q(D(s, 1 + b, d), s**d) for _, b, d in labels)
    num = -visit(J)
    if min(d for _, _, d in labels) > 0 and K <= 1:

        def gt(I, double=0):
            B = sum(labels[i][1] + s * (labels[i][2] - 1) for i in I)
            return B, factorial(s + B + len(I) - 1) // factorial(s + B + double)

        direct = gt(J, K)[1] * (1 + K * (data(J)[0] % r))
        if K:
            for mask in range(1, (1 << n) - 1):
                S = tuple(i for i in J if mask >> i & 1)
                if data(S)[0] >= r:
                    T = tuple(i for i in J if i not in S)
                    B, G = gt(T)
                    direct += G * (
                        (1 + data(S)[0] % r) * (s + B) * gt(S, 1)[1]
                        - data(T)[0] * gt(S)[1]
                    )
        assert num == (-1) ** sum(x[2] for x in labels) * direct
    return num / (r**K * s ** (n - 1 - K) * W)


def open_tests():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "fjrw-annular-scattering" / "src"))
    from reduced import coefficients

    count = primary = multiple = 0
    for r, s in [(3, 6), (4, 4), (5, 3)]:
        types = sorted(
            {
                (0, 0, 0),
                (r - 2, s - 2, 0),
                (r - 2, 0, 1),
                (0, s - 2, 1),
                (1, 1, 2),
                (r - 2, 1, 3),
            }
        )
        for n in range(1, 6):
            for lab in combinations_with_replacement(types, n):
                for flip in [True, False]:
                    L = tuple((b, a, d) for a, b, d in lab) if flip else lab
                    u, v = (s, r) if flip else (r, s)
                    calc = signed(u, v, L)
                    expected = coefficients(r, s, lab, maximum=flip).labelled
                    assert calc == expected, (r, s, lab, flip, calc, expected)
                    count += 1
                    primary += any(not d for _, _, d in L)
                    multiple += sum(i for i, _, _ in L) >= 2 * u
    print(
        count,
        "extremal comparisons OK, including",
        primary,
        "with primary insertions and",
        multiple,
        "with two or more carries",
    )


if __name__ == "__main__":
    contacts = list(product(range(1, 6), repeat=2))
    for uvw in product(contacts, repeat=3):
        assert degree(uvw) == triple(*uvw)
    print(len(contacts) ** 3, "triple checks against direct torus elimination OK")
    for a, b, d in [
        (1, 1, 1),
        (2, 1, 2),
        (3, 1, 2),
        (4, 1, 0),
        (2, 2, 8),
        (3, 2, 48),
        (3, 3, 240),
        (4, 4, 16128),
    ]:
        assert degree([X] * a + [Y] * b) == 3 * d
    print("Projective degrees through the displayed (4,4) example OK")
    reversal()
    assert weighted(1, 1, (1, -3), [(-3, -2)]) == ([49], [24])
    assert weighted(1, 1, (2, -3), [(-3, -2)]) == ([72], [30])
    assert weighted(1, 1, (1, -4), [(-3, -2)]) == ([72], [30])
    value = chamber(1, 1, (0, 1), (-3, -2))
    assert value == 24 - (30 - 24) - 4 * (30 - 24) == -6
    print("Specializing counts 24, 30, 30 give theta coefficient", Q(value, 4))
    points = [(-5, -1), (-29, -17), (-11, -13), (-8, -15), (-1, -3), (3, 2)]
    count = 0
    for d in range(1, 6):
        for a in range(d + 1):
            b = d - a
            for m in [(1, -b - 2), (7, -b - 3)]:
                weighted(a, b, m, points)
                count += len(points)
    print(
        "24 of 49 and",
        count,
        "weighted scale matrix comparisons through degree five OK",
    )
    open_tests()
