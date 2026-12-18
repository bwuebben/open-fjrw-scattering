"""Compare the new expressions with Hamiltonian elimination and direct moments."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial, prod
from random import Random

from check_pole_selection import construct, normal
from check_positive_descendents import moment
from reduced import coefficients


def rise(x, n):
    assert n >= 0
    return prod((x + i for i in range(n)), start=Q(1))


@cache
def partitions(S):
    if not S:
        return ((),)
    first = S & -S
    out = []
    for part in partitions(S ^ first):
        out.append((first,) + part)
        for i, block in enumerate(part):
            out.append(part[:i] + (block | first,) + part[i + 1 :])
    return tuple(out)


def check(r, s, labels, determinant=False):
    n = len(labels)
    full = 2**n - 1
    a, b, N, R, B, C = {}, {}, {}, {}, {}, {}
    beta, good = {}, set()

    def moment_pair(u, v):
        return Q(moment(u, r)) * moment(v, s)

    positive = all(d >= 1 for x, y, d in labels)
    for S in range(full + 1):
        L = [x for i, x in enumerate(labels) if S >> i & 1]
        a[S], b[S] = sum(x for x, y, d in L), sum(y for x, y, d in L)
        N[S] = 1 + a[S] // r + b[S] // s + sum(d - 1 for x, y, d in L)
        if S and N[S] >= 0:
            good.add(S)
            beta[S] = (a[S] % r, b[S] % s + s * N[S])
        if positive:
            shifts = [(y + s * (d - 1), d) for x, y, d in L]
            B[S] = sum(z for z, d in shifts)
            R[S] = (
                (
                    s
                    * rise(s + B[S] + 1, len(L) - 1)
                    * prod(Q((-1) ** d, z + 1) / moment(z, s) for z, d in shifts)
                )
                if S
                else Q(1)
            )

    @cache
    def trees(S):
        if S & (S - 1) == 0:
            d = labels[S.bit_length() - 1][2]
            return (-1) ** (d + 1) / rise(Q(1 + b[S], s), d)
        alpha, delta = Q(1 + a[S] % r, r), Q(1 + b[S] % s, s)
        v = Q(0)
        for part in partitions(S):
            if len(part) == 1 or not good.issuperset(part):
                continue
            k = sum(a[D] % r for D in part) // r
            v -= (
                rise(alpha, k)
                * rise(delta + N[S], len(part) - 1 - k)
                * prod(trees(D) for D in part)
            )
        return v

    def weight(row, col):
        if not all(any(D & H == D for H in row) for D in col):
            return Q(0)
        w = Q(1)
        for H in row:
            u, v = map(sum, zip(*(beta[D] for D in col if D & H)))
            w *= moment_pair(u, v) / moment_pair(*beta[H])
        return w

    if determinant and full in good:
        import sympy

        parts = sorted(
            (p for p in partitions(full) if good.issuperset(p)), key=len, reverse=True
        )
        m = sympy.Matrix([[weight(p, t) for t in parts[:-1]] for p in parts[1:]])
        v = (
            Q(str(m.det(method="domain-ge")))
            * (-1) ** len(parts)
            * prod(trees(1 << i) for i in range(n))
        )
        assert v == -trees(full)
        stats["minors"] += 1
    # Evaluate exp(-(W-W0)) by extraction in the square-zero algebra.
    exponential = {0: {(0, 0): Q(1)}}
    for S in range(1, full + 1):
        poly = exponential[S] = defaultdict(Q)
        D = S
        while D:
            if D in good and D & (S & -S):
                x, y = beta[D]
                for (u, v), c in exponential[S ^ D].items():
                    poly[u + x, v + y] += c * trees(D)
            D = (D - 1) & S
        if S not in good:
            stats["excluded supports"] += 1
            continue
        C[S] = -trees(S)
        expected = (
            (-1) ** (labels[S.bit_length() - 1][2] + 1) if S.bit_count() == 1 else 0
        )
        assert sum(c * moment_pair(*uv) for uv, c in poly.items()) == expected
        stats["moments"] += 1
        if positive and a[S] < 2 * r:
            if a[S] < r:
                assert R[S] == C[S]
                stats["no carry"] += 1
            else:
                v = Q(0)
                for D in range(1, S + 1):
                    if S & D == D and a[D] >= r:
                        E = S ^ D
                        v += (
                            R[D]
                            * R[E]
                            * (Q((a[D] - r + 1) * (s + B[E]), s + B[D] + 1) - a[E])
                            / r
                        )
                assert v == C[S]
                stats["first carry"] += 1
    return C.get(full, Q(0))


stats = defaultdict(int)
rng = Random(1789)
for r, s in product(range(2, 9), repeat=2):
    for d0 in (0, 1):
        L = [
            (rng.randrange(r - 1), rng.randrange(s - 1), rng.randrange(d0, 4))
            for i in range(6)
        ]
        L[0] = (r - 2, s - 2, d0)
        L[1] = (r - 2, s - 2, 1)
        L[2] = (0, 0, d0)
        for R, S, D in [(r, s, L), (s, r, [(y, x, d) for x, y, d in L])]:
            value = check(R, S, D)
            direct = coefficients(R, S, D)
            swapped = coefficients(S, R, [(b, a, d) for a, b, d in D], maximum=True)
            assert direct.labelled == swapped.labelled == value
            if direct.profile is not None:
                assert direct.profile == swapped.profile[::-1]
            stats["calculator comparisons"] += 2
            check(R, S, D[:4], True)
for maximum in (True, False):
    W = normal(construct(7, maximum), 7, maximum)
    for k in range(1, 8):
        for p in range(k + 1):
            q = k - p
            i, j = (q, p) if maximum else (p, q)
            u, v = i % 4, 4 + j + 4 * (i // 4)
            if maximum:
                u, v = v, u
            asc = check(4, 4, [(1, 0, 1)] * i + [(0, 1, 1)] * j)
            assert asc == W.get((p, q, u, v), 0) * factorial(p) * factorial(q)
            stats["Hamiltonian comparisons"] += 1
for i, j in [(4, 0), (4, 1), (6, 1)]:
    print(
        "quartic minimum",
        (i, j),
        "ordinary",
        check(4, 4, [(1, 0, 1)] * i + [(0, 1, 1)] * j) / factorial(i) / factorial(j),
    )
for mx in (False, True):
    W = normal(construct(12, mx), 12, mx)
    for i in range(13):
        for j in range(13 - i):
            if i + j:
                c = coefficients(4, 4, [(1, 0, 1)] * i + [(0, 1, 1)] * j, maximum=mx)
                assert c.ordinary == W.get((i, j, *c.profile), 0)
                stats["calculator vs Hamiltonian"] += 1
print("Exact comparisons", dict(stats))
