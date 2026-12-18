"""Simultaneous orders on 11, 23 (and by restriction 22) labels."""

from collections import Counter
from itertools import combinations
from math import comb

from check_homogeneous_orders import data


def certify(N, a, qs):
    n = a * len(data[a])
    mult = sorted({i * i % N for i in range(1, N)}) if N == 23 else [1]
    group = [tuple((u * x + b) % N for x in range(N)) for u in mult for b in range(N)]

    def orbit(A):
        return {tuple(sorted(g[i] for i in A)) for g in group}

    assert len(group) == comb(N, n) == len(orbit(range(n)))
    # Orbit sizes on small sets, by the possible cycle lengths of
    # translations and nontranslations (one fixed point, two 11-cycles).
    assert (N, a) in [(11, 2), (23, 3)]
    m = n // a
    val = data[a][-1]
    for i, q in enumerate(qs, 1):
        k = i * a
        w = comb(N - k, N - n)
        f, r = divmod(q, w)
        assert k < N and (N == 11 or k not in {1, 11, 12, 22})
        assert f + 1 <= comb(N, k) // len(group)
        # Interleave the orbit of [0,k) with some large-size orbits.
        # Use the complements of the large sets as compact representatives.
        fixed = tuple(range(k))
        assert len(orbit(fixed)) == len(group)
        hits = Counter(
            min(orbit(fixed + tail)) for tail in combinations(range(k, N), N - n)
        )
        assert sum(hits.values()) == w
        sub = {0: []}
        for key, num in sorted(hits.items()):
            for t, taken in list(sub.items()):
                if t + num <= r:
                    sub.setdefault(t + num, taken + [key])
        assert r in sub
        assert f * w + sum(hits[b] for b in sub[r]) == q
        print(
            "N,k,full,partial",
            N,
            k,
            f,
            r,
            "orbit weights",
            sorted(Counter(hits.values()).items()),
        )
        val += (m - 2 * i) * data[a][i - 1] * data[a][m - i - 1] * q
    assert val == 0
    print("simultaneous cancellation verified on all", comb(N, n), "subsets")


def uniform_ten():
    # (3,10) with all maximal twists, not the mixed witness.
    from fractions import Fraction as Q

    assert -Q(21, 6250) + 90 * Q(7, 187500) == 0
    assert Q(1393, 18750) / abs(4 * Q(1, 50) * Q(3, 625)) == Q(6965, 36)
    for i in range(1, 5):
        for j in range(1, 6):
            q = sum(
                comb(i + j - 1, l) * comb(10 - i - j, 4 - l)
                for l in range(i, min(4, i + j - 1) + 1)
            )
            assert q not in {36, 90}
    G = [
        tuple((s * s * x + b) % 11 for x in range(11))
        for s in range(1, 6)
        for b in range(11)
    ]

    def orbit(A):
        return {tuple(sorted(g[i] for i in A)) for g in G}

    assert len(orbit(range(9))) == 55
    assert all(len(orbit(c)) == 55 for c in combinations(range(11), 4))
    hits = Counter(
        min(orbit(tuple(range(4)) + t)) for t in combinations(range(4, 11), 2)
    )
    print("N=11, k=4, (3,10) partial weights", sorted(Counter(hits.values()).items()))
    possible = {0}
    for d in hits.values():
        possible |= {x + d for x in possible}
    assert 6 in possible and 4 * 21 + 6 == 90


if __name__ == "__main__":
    certify(11, 2, [28, 174])
    certify(23, 3, [504, 17079, 293455])
    uniform_ten()
