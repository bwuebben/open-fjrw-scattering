"""Solve the valuation equations for the path from the free leaf.
Check interpolation against signed labelled transport in two chambers.
"""

from fractions import Fraction as Q
from math import factorial, comb
from curves import det, trees
from common import build


def counts(rec, mask, p, m):
    # Parent position p, remaining ordinary leaves mask. Each possible
    # right child gives a line and an independent constrained subtree.
    if not mask:
        return 1
    w = rec[mask][0]
    out = m[0] + w[0], m[1] + w[1]
    value = 0
    j = mask
    while j:
        v, lines = rec[j]
        D = det(out, v)
        assert D > 0
        for (level, end), weight in lines.items():
            length = (det(v, p) - level) / D
            if length <= 0:
                continue
            hit = (p[0] + length * out[0], p[1] + length * out[1])
            assert det(v, hit) == level
            if end is not None and hit[0] >= end:
                continue
            value += D * weight * counts(rec, mask ^ j, hit, m)
        j = (j - 1) & mask
    return value


def choose(t, k):
    return comb(t, k) if t >= 0 else (-1) ** k * comb(k - t - 1, k)


def interp(vals, t):
    value = 0
    for k in range(len(vals)):
        value += choose(t, k) * vals[0]
        vals = [b - a for a, b in zip(vals, vals[1:])]
    return value


if __name__ == "__main__":
    samples = checks = 0
    for d in range(1, 6):
        for a in range(d + 1):
            b = d - a
            rec, _ = build(a, b, [100003**i for i in range(d)])
            scale = 2**d * factorial(a) * factorial(b)
            for cut in (Q(1, 5), Q(13, 11)):
                R = 10 ** (d * 8 + 2)
                p = -Q(R), -cut * R
                L = 10000
                grid = []
                for i in range(d + 1):
                    row = []
                    for j in range(d + 1):
                        m = L + i, -L + j
                        n = counts(rec, (1 << d) - 1, p, m)
                        assert n == scale * trees(a, b, m, cut), (d, m, n)
                        row.append(n)
                        samples += 1
                    grid.append(row)
                for x, y in [(0, 1), (-1, 1), (1, 10), (-3, -1)]:
                    num = interp([interp(row, y + L) for row in grid], x - L)
                    assert num == scale * trees(a, b, (x, y), cut)
                    checks += 1
    print(
        samples,
        "positive incidence comparisons and",
        checks,
        "integral interpolation checks OK",
    )
