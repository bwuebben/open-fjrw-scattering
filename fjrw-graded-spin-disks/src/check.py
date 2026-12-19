"""Exact finite checks for the spin disk counts. Run python3 -B check.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "fjrw-annular-scattering/src"), str(ROOT / "fjrw-simultaneous-residues/src")]
from reduced import coefficients
from check_degrees import weighted, chamber, det


def check_minimum():
    count = Counter()
    for r, s in ((3, 3), (3, 6), (4, 4), (5, 3), (6, 4), (7, 5)):
        alphabet = sorted(
            {(1, 0, 1), (r - 2, 0, 1), (0, 1, 1), (0, 0, 2),
             (1, s - 2, 1), (r - 2, 1, 2), (0, s - 2, 3)}
        )
        for n in range(1, 6):
            for rows in combinations_with_replacement(alphabet, n):
                A = sum(a for a, b, d in rows)
                if A - min(a for a, b, d in rows) >= r:
                    continue
                K, rho = divmod(A, r)
                B = sum(b + s * (d - 1) for a, b, d in rows)
                D = sum(d for a, b, d in rows)
                j = B + s * K
                if rho + j < 2:
                    continue
                H = prod(
                    (b + 1) * prod(h + Q(1 + b, s) for h in range(1, d))
                    for _, b, d in rows
                )
                w = Q(1, s * (1 + rho) if not K else r) / H
                assert 0 < w <= 1
                covers = s * factorial(s + B + n - 1) // factorial(s + B + K)
                delta = (-1) ** (n + j + 1 + D) * w * covers
                log = (-1) ** (n + j) * delta
                first, second = -s * (rho + 1) * log, r * (j + 1) * log
                direct = coefficients(r, s, rows)
                assert direct.profile == (rho, s + j)
                assert first == direct.labelled
                if (r, s, rows) == (4, 4, ((1, 0, 1),) * 4):
                    assert (covers, delta, first, second) == (168, -42, 168, -840)
                    print("Quartic four-label fiber, signed count and jumps:", covers,
                          *map(str, (delta, first, second)))
                count[K] += 1
    print("Moment solver comparisons (no carry, minimal first carry):", count[0], count[1])


def prefix(word):
    i = j = 0
    for letter in word:
        yield i, j, letter
        i += letter == "H"
        j += letter == "V"


def counts(word):
    return (word.count("H"), word.count("V"))


def crossings(A, B):
    # Lift bases to (0,0) and (alpha,beta) with 0 < alpha,beta < 1.
    # n is the ACTUAL difference at the two interior step parameters.
    for i, (x, y, l) in enumerate(prefix(A)):
        for j, (z, w, m) in enumerate(prefix(B)):
            if l == m:
                continue
            sign = 1 if l == "H" else -1
            nu = x - z - (l == "V"), y - w - (l == "H")
            word = A[i + 1:] + A[:i] + B[j + 1:] + B[:j]
            yield sign, nu, word


def check_classes():
    total = pairs = 0
    words = ["".join(w) for n in range(1, 7) for w in product("HV", repeat=n)]
    for A, B in product(words, repeat=2):
        u, v = counts(A), counts(B)
        d = det(u, v)
        if d < 0:
            continue
        hits = Counter()
        signs = 0
        for sign, nu, word in crossings(A, B):
            signs += sign
            assert counts(word) == tuple(x + y - 1 for x, y in zip(u, v))
            if d:
                # Inverse of the two-column matrix modulo Z^2, times d.
                hits[det(nu, v) % d, det(u, nu) % d] += sign
        assert signs == d
        assert len(hits) == d and all(value == 1 for value in hits.values())
        total += len(hits)
        pairs += 1
    print("Word pairs and individual lattice classes checked:", pairs, total)


def check_examples():
    raw = list(crossings("HHV", "HVV"))
    assert [(s, sum(v) % 3) for s, v, _ in raw] == [
        (1, 1), (1, 0), (1, 2), (1, 1), (-1, 1)
    ]
    for A, pos, neg in (("V", 2, 8), ("HHHH", 32, 8)):
        c = Counter(s * t for s, _, w in raw for t, _, _ in crossings(A, w))
        assert (c[1], c[-1]) == (pos, neg)
        value = chamber(1, 1, counts(A), (-3, -2))
        assert pos - neg == value
        print("Input, positive, negative, weighted:", counts(A), pos, neg, Q(value, 4))
    assert weighted(1, 1, (4, 0), [(-3, -2)]) == ([40], [24])


def check_order():
    # Expand normals by the two local orientation rules and count inversions
    # against right-to-left gaps followed by the odd leaves in planar order.
    def generate(i, j, balanced):
        if j - i == 1:
            yield ([] if balanced else [i]), 1
            return
        for k in range(i + 1, j):
            for L, a in generate(i, k, balanced):
                for R, b in generate(k, j, False):
                    # omit delta and the separately additive K2 signs
                    yield [-k] + L + R, a * b * (1 if balanced else -1)

    ntree = 0
    for n in range(2, 10):
        for balanced in [False, True]:
            for seq, sign in generate(0, n, balanced):
                inversions = sum(x > y for j, y in enumerate(seq) for x in seq[:j])
                assert sign * (-1) ** inversions == (1 if balanced else (-1) ** (n - 1))
                ntree += 1
    print("Planar normal-order tests:", ntree)


def check_positive_inputs():
    # Paper IV computes the two sides from independent scale matrices
    # and square-zero chamber transport, including both western routes.
    points = [(-5, -1), (-29, -17), (-11, -13), (-8, -15), (-1, -3), (3, 2)]
    ntests = 0
    for n in range(1, 6):
        for a in range(n + 1):
            b = n - a
            for j in (0, 1, 3):
                for gap in (0, 5):
                    m = (2 * (j + b + 1) + gap, j)
                    weighted(a, b, m, points)
                    ntests += len(points)
    print("Positive-input scale matrices vs. chamber transport:", ntests)


if __name__ == "__main__":
    check_minimum()
    check_classes()
    check_examples()
    check_order()
    check_positive_inputs()
