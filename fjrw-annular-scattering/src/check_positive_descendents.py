"""General positive-descendent coefficients. Compare inversion, the implicit
equation, both Hamiltonian eliminations and the labelled chamber relations.
All series use bit masks with disjoint-support multiplication.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import chain
from math import prod


def moment(a, r):
    return prod(Q(i + 1, r) for i in range(a % r, a, r))


def subsets(j):
    k = j
    while k:
        yield k
        k = (k - 1) & j


def check(r, s, labels):
    assert all(0 <= x <= r - 2 and 0 <= y <= s - 2 and d > 0 for x, y, d in labels)
    n = len(labels)
    blocks = range(1, 1 << n)

    def raw(r, s, L):
        a = [0] * len(L)
        h = []
        for i, (x, y, d) in enumerate(L):
            a[i] = x + (d - 1) * r
            h.append(Q((-1) ** (d + 1), y + 1) / moment(a[i], r))

        def power(j, f):
            if j == 0:
                return Q(1)
            ix = [i for i in range(n) if j >> i & 1]
            b = sum(L[i][1] for i in ix)
            return f * prod(range(f + b + 1, f + b + len(ix))) * prod(-h[i] for i in ix)

        w = {(0, r, 0): Q(1), (0, 0, s): Q(1)}
        for j in blocks:
            ix = [i for i in range(n) if j >> i & 1]
            # Verify Y + sum h_i t_i X^a_i Y^(b_i+1) = y.
            assert (
                power(j, 1) + sum(h[i] * power(j ^ (1 << i), L[i][1] + 1) for i in ix)
                == 0
            )
            for f in {s} | {L[i][1] + 1 for i in range(n)}:
                assert power(j, f) == sum(
                    power(t, 1) * power(j ^ t, f - 1) for t in chain([0], subsets(j))
                )
            w[j, sum(a[i] for i in ix), s + sum(L[i][1] for i in ix)] = power(j, s)
        return w

    def normalize(w, maximum):
        W = defaultdict(Q, w)
        for j in blocks:
            vals = sorted([(x, y) for k, x, y in W if k == j], reverse=not maximum)
            for x, y in vals:
                if not W[j, x, y]:
                    continue
                assert x >= r or y >= s
            while True:
                bad = sorted(
                    [
                        (x, y)
                        for (k, x, y), v in W.items()
                        if k == j and v and (y >= s if maximum else x >= r)
                    ],
                    reverse=not maximum,
                )
                if not bad:
                    break
                x, y = bad[0]
                u, v = (x, y - s) if maximum else (x - r, y)
                c = W[j, x, y] / (s * (u + 1) if maximum else -r * (v + 1))
                for (k, X, Y), value in list(W.items()):
                    if k & j == 0 and value:
                        W[k | j, X + u, Y + v] += (
                            c * value * ((v + 1) * X - (u + 1) * Y)
                        )
                assert W[j, x, y] == 0
        return {k: v for k, v in W.items() if v}

    def equations(W):
        coeff = defaultdict(list)
        for (k, x, y), v in W.items():
            if k:
                coeff[k].append((x, y, v))
        e = {0: {(0, 0): Q(1)}}
        for j in blocks:
            t = e[j] = defaultdict(Q)
            # Pick the block containing the first label of j.
            for k in subsets(j):
                if not k & (j & -j):
                    continue
                for x, y, v in coeff[k]:
                    for (a, b), u in e[j ^ k].items():
                        t[x + a, y + b] -= u * v
            value = sum(moment(a, r) * moment(b, s) * u for (a, b), u in t.items())
            assert value == (
                (-1) ** (labels[j.bit_length() - 1][2] + 1) if j.bit_count() == 1 else 0
            )

    left = raw(r, s, labels)
    right = {
        (k, y, x): a
        for (k, x, y), a in raw(s, r, [(y, x, d) for x, y, d in labels]).items()
    }
    equations(left)
    equations(right)
    for mx in (False, True):
        A = normalize(left, mx)
        assert A == normalize(right, mx)
        equations(A)


if __name__ == "__main__":
    cases = 0
    broad = 0
    for r in range(2, 9):
        for s in range(2, 9):
            for shift in range(3):
                L = [
                    (0, 0, 1),
                    (r - 2, s - 2, 1),
                    (r - 2, s - 2, 2),
                    (min(1, r - 2), 0, 3),
                    (0, min(1, s - 2), 1),
                    (shift % (r - 1), (2 * shift) % (s - 1), shift + 1),
                ]
                check(r, s, L)
                cases += 1
                for j in range(1, 64):
                    x, y = (
                        sum(label[i] for k, label in enumerate(L) if j >> k & 1)
                        for i in (0, 1)
                    )
                    broad += x % r == r - 1 or y % s == s - 1
    assert broad
    print(broad, "supports have at least one broad residue.")
    print(
        cases,
        "label systems,",
        63 * cases,
        "supports. Both endpoints coincide across the two constructions.",
    )
