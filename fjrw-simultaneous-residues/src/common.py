"""Reconstruct binary trees with fixed incoming evaluation orders.
Independent of factor sorting. Endpoints and lengths are exact rationals.
"""

from collections import Counter
from fractions import Fraction as Q
from math import factorial, lcm
from curves import X, Y, det, merge


def build(a, b, orders, track=False):
    leaves = [X] * a + [Y] * b
    n = a + b
    # Each line has det(w,p)=h and is defined for p_x <= stop.
    # Collect identical lines with multiplicities by summing their weights.
    rec = {}
    scales = 1
    weights = {}
    for i, w in enumerate(leaves):
        weights[1 << i, (orders[i], None)] = [1]
        rec[1 << i] = (w, Counter({(orders[i], None): 1}))
    for I in range(1, 2**n):
        if I in rec:
            continue
        sols = Counter()
        w = (1 + (I & ((1 << a) - 1)).bit_count(), 1 + (I >> a).bit_count())
        J = (I - 1) & I
        while J:
            K = I ^ J
            first = J
            u, L = rec[J]
            v, R = rec[K]
            d = det(u, v)
            J = (J - 1) & I
            if d <= 0:
                continue
            assert merge(u, v) == w
            for (c, l), s in L.items():
                for (e, r), t in R.items():
                    x = Q(c * v[0] - e * u[0], d)
                    y = Q(c * v[1] - e * u[1], d)
                    assert det(u, (x, y)) == c and det(v, (x, y)) == e
                    assert x != l and x != r, (a, b, I, c, e)
                    if (l is not None and x > l) or (r is not None and x > r):
                        continue
                    scales = lcm(scales, x.denominator, y.denominator)
                    for z, q in [(l, u), (r, v)]:
                        if z is not None:
                            scales = lcm(scales, ((z - x) / q[0]).denominator)
                    key = det(w, (x, y)), x
                    sols[key] += s * t * d
                    if track:
                        weights.setdefault((I, key), []).extend(
                            i * j * d
                            for i in weights[first, (c, l)]
                            for j in weights[K, (e, r)]
                        )
        rec[I] = (w, sols)
    if track:
        return Counter(
            t for (mask, _), vals in weights.items() if mask == 2**n - 1 for t in vals
        ), scales
    return rec, scales


def evaluate(a, b, base):
    n = a + b
    rec, scales = build(a, b, [base**i for i in range(n)])
    return sum(rec[2**n - 1][1].values()), scales


if __name__ == "__main__":
    from curves import coeff

    orders = [1260 * x for x in [2059, 167, 1626, 1812, 3708, -4271, -1960, -3374]]
    weights, factor = build(4, 4, orders, True)
    print("printed example", weights, "all lengths denominator", factor)
    assert weights == Counter({1296: 6, 2592: 9, 4320: 2, 8640: 1}) and factor == 1
    for n in range(2, 11):
        vals = []
        for b in range(1, n // 2 + 1):
            a = n - b
            total, s = evaluate(a, b, 100003)
            other, t = evaluate(a, b, -100019)
            assert total == other == 2**n * factorial(a) * factorial(b) * coeff(a, b)
            vals.append(total)
        print(
            "degree",
            n,
            "fixed incidence counts for two sets of orders",
            vals,
            flush=True,
        )
