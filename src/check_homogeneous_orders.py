"""Ramsey obstruction for one time per support at the first two-ray degree.

No external packages unless --derive is passed.  Use the faithful restriction
of X_{0,i} to y, where it acts as -y^{i+1} d/dy.
"""

import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, prod
from math import factorial as fac

data = {
    2: (Q(1, 20), -Q(1, 200), Q(21, 2000), -Q(969, 40000), Q(693, 6250)),
    3: (
        Q(1, 49),
        -Q(20, 7203),
        Q(3520, 352947),
        -Q(3724640, 51883209),
        Q(9795404800, 7626831723),
        -Q(16127575628800, 373714754427),
        Q(47834815049984000, 18312022966923),
    ),
}


@lru_cache(None)
def compositions(n):
    if not n:
        return [()]
    return [(i,) + s for i in range(1, n + 1) for s in compositions(n - i)]


def profiles(a, low):
    # Each size in a tied block has an order statistic. Reversing all
    # comparisons is already included by reflecting ranks within the block.
    if low == 0:
        yield ()
        return
    for prior in profiles(a, low - 1):
        b = max([c for c, r in prior] + [-1]) + 1
        for p in range(b + 1):
            yield tuple((c + (c >= p), r) for c, r in prior) + ((p, 0),)
        for p in range(b):
            j = next(i for i, (c, _) in enumerate(prior) if c == p)
            for t in [prior[j][1]] if prior[j][1] else range(1, a * (j + 1) + 1):
                old = prior[:j] + ((p, t),) + prior[j + 1 :]
                for u in range(1, a * low + 1):
                    yield old + ((p, u),)


def solve(a, P):
    m = len(data[a])
    h = m // 2

    # Use either F_P or Q. An obstruction mod P is sufficient.
    def red(x):
        return x % P if P else x

    def div(x, y):
        return red(x * pow(y, -1, P)) if P else Q(x, y)

    # For a sequence of blocks of a*i labels, integrate the product of the
    # probability densities of their selected order statistics over the
    # time-ordered simplex.
    @lru_cache(None)
    def primitive(word):
        if not word:
            return (1,)
        prev = primitive(word[:-1])
        i, k = word[-1]
        n = a * i
        coeff = [0] * (len(prev) + n)
        for j, t in enumerate(prev):
            if t:
                for l in range(n - k + 1):
                    coeff[j + k + l] += t * (-1) ** l * comb(n - k, l)
        v = k * comb(n, k)
        return tuple([0] + [div(c * v, d) for d, c in enumerate(coeff[1:], 1)])

    @lru_cache(None)
    def shuffles(word):
        # Independent integer count by inserting the final block. Index by
        # the position of its distinguished entry in the merged sorted word.
        if not word:
            return (1,)
        prior = shuffles(word[:-1])
        i, k = word[-1]
        n = a * i
        out = [0] * (len(prior) + n)
        prefix = 0
        for h, v in enumerate(prior):
            prefix += v
            t = h + k
            out[t] = prefix * comb(t - 1, k - 1) * comb(len(out) - 1 - t, n - k)
        return tuple(out)

    @lru_cache(None)
    def simplex(word):
        if not word:
            return 1
        length = sum(a * i for i, k in word)
        ways = fac(length) // prod(fac(a * i) for i, k in word)
        shuffle_prob = div(sum(shuffles(word)), ways)
        if not P:
            assert sum(primitive(word)) == shuffle_prob
        return shuffle_prob

    def prob(seq, profile):
        ans = 1
        word = []
        last = -1
        for i in seq:
            cl, k = profile[i - 1]
            if cl < last:
                return 0
            if cl > last:
                ans = red(ans * simplex(tuple(word)))
                word = []
                last = cl
            word.append((i, k or 1))
        return red(ans * simplex(tuple(word)))

    # In chronological order a factor differentiates the previous result.
    @lru_cache(None)
    def weight(seq):
        return prod(1 + sum(seq[:j]) for j in range(1, len(seq)))

    static = tuple((i, 0) for i in range(m))
    c = [0] + [
        div(-x.numerator, x.denominator * fac(a * i)) for i, x in enumerate(data[a], 1)
    ]

    def value(z, p, words):
        return red(sum(weight(s) * prod(z[j] for j in s) * prob(s, p) for s in words))

    target = [0] + [value(c, static, compositions(i)) for i in range(1, m + 1)]
    # Split terms by a distinguished large size j>m/2, if any.
    small = {i: [s for s in compositions(i) if max(s) <= h] for i in range(1, m + 1)}
    large = {
        (i, j): [s for s in compositions(i) if max(s) == j]
        for i in range(h + 1, m + 1)
        for j in range(h + 1, i)
    }

    @lru_cache(None)
    def contributions(j, profile, zsmall):
        # One large field acting between the fixed low-degree factors.
        # zsmall only needs sizes <=m-j.
        poss = {}
        blocks = sorted({c for c, r in profile})
        for k in range(2 * len(blocks) + 1):
            classes = [(2 * blocks.index(c) + 1, r) for c, r in profile]
            tied = k % 2
            for t in range(1, a * j + 1) if tied else [0]:
                if tied:
                    r = next(r for b, r in classes if b == k)
                for u in (
                    range(
                        1,
                        1
                        + a * next(i for i, (b, _) in enumerate(classes, 1) if b == k),
                    )
                    if tied and not r
                    else [None]
                ):
                    p = tuple((b, u if b == k and u else rr) for b, rr in classes)
                    p += ((0, 0),) * (j - len(p) - 1) + ((k, t),)
                    z = list(zsmall) + [0] * (j - len(zsmall)) + [1]
                    vec = tuple(value(z, p, large[i, j]) for i in range(j + 1, m + 1))
                    poss[vec] = (k, t, u)
        return poss

    count = 0
    tested = 0
    for low in profiles(a, h):
        count += 1
        z = [0]
        for i in range(1, h + 1):
            assert small[i][-1] == (i,)
            z.append(red(target[i] - value(z, low, small[i][:-1])))
        residual = [
            red(target[i] - value(z, low, small[i])) for i in range(h + 1, m + 1)
        ]
        if low == tuple((i, 0) for i in range(h)):
            assert z == c[: h + 1]
        options = {
            j: contributions(j, low[: m - j], tuple(z[: m - j + 1]))
            for j in range(h + 1, m)
        }

        def rec(j, v, options):
            nonlocal tested
            if j == m - 1:
                tested += len(options[j])
                if v[0]:
                    if (div(v[1], v[0]),) not in options[j]:
                        return None
                elif v[1]:
                    return None
                return [next(x for x in options[j] if red(v[1] - v[0] * x[0]) == 0)]
            for coeff in options[j]:
                sol = rec(
                    j + 1, [red(x - y * v[0]) for x, y in zip(v[1:], coeff)], options
                )
                if sol is not None:
                    return [coeff] + sol

        cand = rec(h + 1, residual, options)
        if cand:
            print(
                "candidate",
                a,
                P,
                low,
                [options[j][s] for j, s in enumerate(cand, h + 1)],
            )
            return False
    assert (count, tested) == {2: (10, 1972), 3: (366, 41323464)}[a]
    print(
        "spacing",
        a,
        "field",
        P or "Q",
        "low profiles",
        count,
        "response combinations",
        tested,
        "no cancellation",
    )
    return True


if __name__ == "__main__":
    if "--derive" in sys.argv:
        from check_first_ordered_obstruction import factors

        for a, r, s, n in ((2, 4, 5, 10), (3, 3, 7, 21)):
            terms = factors(r, s, n)
            assert tuple(Q(c) for _, x, y, c in terms if x == 0) == data[a]
            other = [Q(c) for _, x, y, c in terms if y == 0]
            if a == 2:
                assert other == [Q(9, 1000), -Q(5589, 500000)]
            else:
                assert other == [
                    Q(80, 50421),
                    -Q(8890880, 2542277241),
                    Q(7072489472000, 6104007655641),
                ]
                assert other[-1] / abs(other[0] * other[1]) == Q(725206440, 3473)
        assert [
            (i, x, y, Q(c)) for i, x, y, c in factors(3, 10, 9) if i in (3, 4, 5, 6, 9)
        ] == [
            (3, 0, 4, Q(1, 50)),
            (4, 1, 2, Q(1, 150)),
            (5, 2, 0, Q(1, 1250)),
            (6, 0, 8, -Q(3, 625)),
            (9, 0, 12, Q(1393, 18750)),
            (9, 3, 2, -Q(21, 6250)),
        ]
    for a in (2, 3):
        if not solve(a, 1000000007):
            raise RuntimeError("check modular survivor")
        if "--exact" in sys.argv and not solve(a, 0):
            raise RuntimeError("exact survivor")
